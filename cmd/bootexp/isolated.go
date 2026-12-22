package main

import (
	"encoding/csv"
	"encoding/json"
	"fmt"
	bt "github.com/tuneinsight/lattigo/v6/circuits/ckks/bootstrapping"
	lt "github.com/tuneinsight/lattigo/v6/circuits/common/lintrans"
	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
	"math/rand"
	"os"
	"runtime"
	"runtime/debug"
	"strconv"
	"syscall"
	"time"
)

func evalR1InplaceEarlyTCtS(e *bt.Evaluator, x *rlwe.Ciphertext, cfg layoutCfg) *rlwe.Ciphertext {
	orig := e.C2SDFTMatrix.Matrices
	must(e.DFTEvaluator.LTEvaluator.Evaluate(x, orig[0], x))
	must(e.Rescale(x, x))
	must(e.DFTEvaluator.LTEvaluator.Evaluate(x, orig[1], x))
	must(e.Rescale(x, x))
	x = applyTailT(e, x, cfg.n)
	return x
}

func maxRSSBytes() int64 {
	var ru syscall.Rusage
	must(syscall.Getrusage(syscall.RUSAGE_SELF, &ru))
	// Linux reports KiB. Darwin reports bytes.
	if runtime.GOOS == "linux" {
		return int64(ru.Maxrss) * 1024
	}
	return int64(ru.Maxrss)
}

func runIsolated(armName string, keySeed int, numTrials int, warmup int, outCSVPath string, metaPath string) {
	cfg := newLayoutCfg(15, 12, 6, 6)
	p, bp, litD, _ := makeBootstrapParams(12)
	q := bp.BootstrappingParameters

	var candTbl *tables
	var mults, bodyAutos, decomps int
	plan, control := controls[armName]
	switch armName {
	case "R1_stock", "R1_inplace", "R1_lateT":
		mults, bodyAutos, decomps = 191, 36, 18
	case "W_opt29":
		ms := genIdealStages(q, litD, cfg)
		wShaped := shapeDualCopy(cfg, newDualCopyStages(ms, cfg), q, 1e-4)
		t := encodeDualCopy(q, cfg, wShaped, [2]int{2, 2})
		candTbl = &t
		mults, bodyAutos, decomps = 128, 29, 19
	case "W_keyopt", "dual16_16":
		ms := genIdealStages(q, litD, cfg)
		wShaped := shapeDualCopy(cfg, newDualCopyStages(ms, cfg), q, 1e-4)
		ratio := 2
		if armName == "dual16_16" {
			ratio = 4
		}
		t := encodeDualCopy(q, cfg, wShaped, [2]int{ratio, 4})
		candTbl = &t
		mults, bodyAutos, decomps = 0, 1, 3
		for _, m := range t {
			_, g, b := m.BSGSIndex()
			mults += len(m.Vec)
			bodyAutos += len(g) + len(b) - 2
			decomps += len(g)
		}
		req(t[1].N1 == 16 && t[0].N1 == 256*ratio)
	default:
		if !control {
			panic("unknown arm: " + armName)
		}
		var t tables
		t, mults, bodyAutos, decomps = standardControl(q, litD, plan)
		candTbl = &t
	}

	// Independent key generation
	sk := rlwe.NewKeyGenerator(p).GenSecretKeyNew()
	enc := rlwe.NewEncryptor(p, sk)
	dec := rlwe.NewDecryptor(p, sk)
	coder := ckks.NewEncoder(p)
	pg := rlwe.NewKeyGenerator(p)
	gks := pg.GenGaloisKeysNew(rlwe.GaloisElementsForTrace(p, 10), sk)
	tk := int64(0)
	for _, k := range gks {
		tk += int64(k.BinarySize())
	}
	post := ckks.NewEvaluator(p, rlwe.NewMemEvaluationKeySet(pg.GenRelinearizationKeyNew(sk), gks...))
	shifts := rlwe.GenXPow2NTT(p.RingQ(), p.LogN(), true)

	ks, _, highKeys, totalKeys, keyBytes := buildKeySetForArm(p, bp, sk, candTbl, cfg)
	boot, err := bt.NewEvaluator(bp, ks)
	must(err)

	var tblBytes int64
	if candTbl == nil {
		origT := tables{lt.LinearTransformation(boot.C2SDFTMatrix.Matrices[0]), lt.LinearTransformation(boot.C2SDFTMatrix.Matrices[1])}
		tblBytes = tableBytes(origT)
	} else {
		// Release unused stock C2SDFTMatrix when running W so RSS reflects true deployment memory!
		boot.C2SDFTMatrix = bt.Evaluator{}.C2SDFTMatrix
		tblBytes = tableBytes(*candTbl)
		if control {
			boot.C2SDFTMatrix.Matrices = useStandard(candTbl)
		}
	}
	runtime.GC()
	debug.FreeOSMemory()

	var memAfterSetup runtime.MemStats
	runtime.ReadMemStats(&memAfterSetup)

	makeFreshBatch := func(seed int64) ([]rlwe.Ciphertext, []vec) {
		r := rand.New(rand.NewSource(seed))
		cts := make([]rlwe.Ciphertext, 4)
		wants := make([]vec, 4)
		for j := range cts {
			v := make(vec, 1024)
			for i := range v {
				v[i] = complex(2*r.Float64()-1, 2*r.Float64()-1)
			}
			wants[j] = v
			pt := ckks.NewPlaintext(p, 0)
			pt.LogDimensions.Cols = 10
			must(coder.Encode(v, pt))
			ct, e := enc.EncryptNew(pt)
			must(e)
			cts[j] = *ct
		}
		return cts, wants
	}

	runOne := func(cts []rlwe.Ciphertext, wants []vec) (float64, float64, float64, float64, float64, float64, float64, float64, float64, float64) {
		copyIn := make([]rlwe.Ciphertext, len(cts))
		for j := range cts {
			copyIn[j] = *cts[j].CopyNew()
		}
		runtime.GC()
		prevGC := debug.SetGCPercent(-1)

		t0 := time.Now()
		packed, _, _, err := boot.PackAndSwitchN1ToN2(copyIn)
		must(err)
		t1 := time.Now()
		up, _, err := boot.ScaleDown(&packed[0])
		must(err)
		up, err = boot.ModUp(up)
		must(err)
		t2 := time.Now()
		var ct *rlwe.Ciphertext
		switch armName {
		case "R1_stock":
			u, _, err := boot.CoeffsToSlots(up)
			must(err)
			ct = u
		case "R1_inplace":
			ct = evalR1InplaceEarlyTCtS(boot, up, cfg)
		case "R1_lateT", "std66_16_16", "std75_16_8", "std75_16_16":
			ct = evalR1LateTCtS(boot, up, cfg)
		default:
			ct = evalDualCopyCtS(boot, up, *candTbl, cfg, true)
		}
		t3 := time.Now()
		uEM, err := boot.EvalMod(ct)
		must(err)
		t4 := time.Now()
		root, err := boot.SlotsToCoeffs(uEM, nil)
		must(err)
		root.Scale = p.DefaultScale()
		t5 := time.Now()
		outs := partialExpand(p, post, root, 10, 12, shifts)
		t6 := time.Now()

		debug.SetGCPercent(prevGC)

		var gotRef, wantRef, gotSq, wantSq vec
		for j := range outs {
			v := make(vec, 1024)
			must(coder.Decode(dec.DecryptNew(&outs[j]), v))
			gotRef = append(gotRef, v...)
			wantRef = append(wantRef, wants[j]...)
			sq, err := post.MulRelinNew(&outs[j], &outs[j])
			must(err)
			must(post.Rescale(sq, sq))
			vs := make(vec, 1024)
			must(coder.Decode(dec.DecryptNew(sq), vs))
			gotSq = append(gotSq, vs...)
			for i := range wants[j] {
				wantSq = append(wantSq, wants[j][i]*wants[j][i])
			}
		}
		rmR, mxR := diffVec(gotRef, wantRef)
		_, mxS := diffVec(gotSq, wantSq)
		msOf := func(d time.Duration) float64 { return float64(d.Nanoseconds()) / 1e6 }
		return msOf(t1.Sub(t0)), msOf(t2.Sub(t1)), msOf(t3.Sub(t2)), msOf(t4.Sub(t3)), msOf(t5.Sub(t4)), msOf(t6.Sub(t5)), msOf(t6.Sub(t0)), rmR, mxR, mxS
	}

	// Warmup
	for w := 0; w < warmup; w++ {
		wCts, wWants := makeFreshBatch(int64(9000 + keySeed*10 + w))
		runOne(wCts, wWants)
	}

	// Append rows to outCSVPath (create header if new)
	needHeader := false
	if _, err := os.Stat(outCSVPath); os.IsNotExist(err) {
		needHeader = true
	}
	f, err := os.OpenFile(outCSVPath, os.O_CREATE|os.O_WRONLY|os.O_APPEND, 0644)
	must(err)
	defer f.Close()
	cw := csv.NewWriter(f)
	if needHeader {
		must(cw.Write([]string{
			"procs", "key", "trial", "arm",
			"pack_ms", "sd_modup_ms", "cts_ms", "evalmod_ms", "stc_ms", "expand_ms", "total_ms",
			"refresh_rmse", "refresh_max", "square_max",
		}))
	}

	procs := runtime.GOMAXPROCS(0)
	for tr := 0; tr < numTrials; tr++ {
		cts, wants := makeFreshBatch(int64(4100 + keySeed*100 + tr))
		pMs, sdMs, ctsMs, emMs, stcMs, expMs, totMs, rmR, mxR, mxS := runOne(cts, wants)
		must(cw.Write([]string{
			strconv.Itoa(procs), strconv.Itoa(keySeed), strconv.Itoa(tr), armName,
			fmt.Sprintf("%.4f", pMs), fmt.Sprintf("%.4f", sdMs), fmt.Sprintf("%.4f", ctsMs),
			fmt.Sprintf("%.4f", emMs), fmt.Sprintf("%.4f", stcMs), fmt.Sprintf("%.4f", expMs),
			fmt.Sprintf("%.4f", totMs),
			fmt.Sprintf("%.10g", rmR), fmt.Sprintf("%.10g", mxR), fmt.Sprintf("%.10g", mxS),
		}))
	}
	cw.Flush()

	var memEnd runtime.MemStats
	runtime.ReadMemStats(&memEnd)
	rss := maxRSSBytes()

	meta := map[string]interface{}{
		"procs":            procs,
		"key":              keySeed,
		"arm":              armName,
		"mults":            mults,
		"body_autos":       bodyAutos,
		"decomps_with_T":   decomps,
		"high_keys":        highKeys,
		"total_keys":       totalKeys,
		"key_bytes":        keyBytes + tk,
		"table_bytes":      tblBytes,
		"setup_heap_alloc": memAfterSetup.HeapAlloc,
		"setup_heap_inuse": memAfterSetup.HeapInuse,
		"end_heap_alloc":   memEnd.HeapAlloc,
		"end_heap_inuse":   memEnd.HeapInuse,
		"max_rss_bytes":    rss,
		"max_rss_MiB":      float64(rss) / (1024 * 1024),
	}
	if metaPath != "" {
		b, err := json.MarshalIndent(meta, "", "  ")
		must(err)
		must(os.WriteFile(metaPath, b, 0644))
	}
	fmt.Printf("[ISOLATED procs=%d key=%d %-10s] max_rss=%.1f MiB heap_inuse=%.1f MiB keys=%.2f GB tables=%.2f MiB\n",
		procs, keySeed, armName, float64(rss)/(1024*1024), float64(memAfterSetup.HeapInuse)/(1024*1024),
		float64(keyBytes+tk)/1e9, float64(tblBytes)/(1024*1024))
}
