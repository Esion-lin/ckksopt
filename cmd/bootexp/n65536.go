package main

import (
	"encoding/csv"
	"encoding/json"
	"fmt"
	bt "github.com/tuneinsight/lattigo/v6/circuits/ckks/bootstrapping"
	"github.com/tuneinsight/lattigo/v6/circuits/ckks/dft"
	"github.com/tuneinsight/lattigo/v6/circuits/ckks/mod1"
	lt "github.com/tuneinsight/lattigo/v6/circuits/common/lintrans"
	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/ring"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
	"math"
	"math/big"
	"math/rand"
	"os"
	"runtime"
	"runtime/debug"
	"strconv"
	"time"
)

// Second ring dimension & sparse secret of weight 192.
// N = 65536 (LogN = 16, S = 32768), LogSlots = 12 (n = 4096 = 64 * 64, S = 8n, 4x1024 sparse packing),
// 2-stage CoeffsToSlots ({{56}, {56}}) with 4n-periodic tiled dual-copy tables (LogDimensions.Cols = 14).
func makeN65536Params() (ckks.Parameters, bt.Parameters, dft.MatrixLiteral, float64) {
	cfg := bt.N16QP1546H192H32
	input, e := ckks.NewParametersFromLiteral(cfg.SchemeParams)
	must(e)
	lit := cfg.BootstrappingParams
	logN := 16
	logSlots := 12
	lit.LogN = &logN
	lit.LogSlots = &logSlots
	lit.Xs = cfg.SchemeParams.Xs
	lit.LogP = cfg.SchemeParams.LogP
	lit.CoeffsToSlotsFactorizationDepthAndLogScales = [][]int{{56}, {56}}
	bp, e := bt.NewParametersFromLiteral(input, lit)
	must(e)
	bp.CoeffsToSlotsParameters.LogBSGSRatio = 2
	bp.SlotsToCoeffsParameters.LogBSGSRatio = 2
	q := bp.BootstrappingParameters
	m1, e := mod1.NewParametersFromLiteral(q, bp.Mod1ParametersLiteral)
	must(e)
	div := math.Min(1, m1.ScalingFactor().Float64()/math.Exp2(math.Round(math.Log2(float64(q.Q()[0])))))
	sc := div / (m1.K * m1.QDiff)
	litD := bp.CoeffsToSlotsParameters
	litD.Scaling = big.NewFloat(sc)
	return input, bp, litD, sc
}

// 4n-periodic dual-copy encoding on N=65536 (S=32768, 4n=16384 -> LogDimensions.Cols=14!)
func encodeDualCopyDynamic(q ckks.Parameters, ms stages, logCols int, logBSGS [2]int) tables {
	enc := ckks.NewEncoder(q)
	maxLQ := q.MaxLevel()
	maxLP := q.MaxLevelP()
	out := tables{}
	for i, m := range ms {
		// Slice diagonals to period 1<<logCols (since 4n-periodic!)
		dim := 1 << logCols
		mCompact := mat{}
		for k, v := range m {
			mCompact[k] = v[:dim]
		}
		u := lt.NewLinearTransformation(q, lt.Parameters{
			DiagonalsIndexList:        sortedKeys(mCompact),
			LevelQ:                    maxLQ,
			LevelP:                    maxLP,
			Scale:                     rlwe.NewScale(q.Q()[maxLQ-i]),
			LogDimensions:             ring.Dimensions{Cols: logCols},
			LogBabyStepGiantStepRatio: logBSGS[i],
		})
		must(lt.Encode(enc, mCompact, u))
		out[i] = u
	}
	return out
}

func shapeDualCopyDynamic(cfg layoutCfg, ms stages, q ckks.Parameters, lambda float64) stages {
	// Since S = 8n and ms is 4n-periodic (4n = 16384), shaping in 4n-slot space is exact!
	enc := ckks.NewEncoder(q)
	maxLQ := q.MaxLevel()
	subCfg := cfg
	subCfg.S = 4 * cfg.n
	subCfg.logS = 14 // log2(4 * 4096) = 14
	subMs := stages{mat{}, mat{}}
	for l := 0; l < 2; l++ {
		for k, v := range ms[l] {
			subMs[l][k] = v[:subCfg.S]
		}
	}
	s0 := shapeStageGen(subCfg, subMs[0], 0, complex(float64(q.Q()[maxLQ]), 0), enc, lambda)
	s1 := shapeStageGen(subCfg, subMs[1], 1, complex(float64(q.Q()[maxLQ-1]), 0), enc, lambda)
	// Tile back to cfg.S for consistency if needed
	out := stages{mat{}, mat{}}
	for l, st := range []mat{s0, s1} {
		for k, v := range st {
			fullV := make(vec, cfg.S)
			for i := range fullV {
				fullV[i] = v[i%subCfg.S]
			}
			out[l][k] = fullV
		}
	}
	return out
}

func runN65536(armName string, keySeed int, numTrials int, warmup int, outCSVPath string, metaPath string) {
	cfg := newLayoutCfg(16, 12, 6, 6) // N=65536, S=32768, n=4096, a=b=64, D=8256
	p, bp, litD, _ := makeN65536Params()
	q := bp.BootstrappingParameters

	var candTbl *tables
	var mults, bodyAutos, decomps int
	switch armName {
	case "R1_stock", "R1_inplace", "R1_lateT":
		mults, bodyAutos, decomps = 191, 36, 18
	case "W_opt29":
		ms := genIdealStages(q, litD, cfg)
		wShaped := shapeDualCopyDynamic(cfg, newDualCopyStages(ms, cfg), q, 1e-4)
		t := encodeDualCopyDynamic(q, wShaped, 14, [2]int{2, 2})
		candTbl = &t
		mults, bodyAutos, decomps = 128, 29, 19
	case "W_keyopt":
		ms := genIdealStages(q, litD, cfg)
		wShaped := shapeDualCopyDynamic(cfg, newDualCopyStages(ms, cfg), q, 1e-4)
		t := encodeDualCopyDynamic(q, wShaped, 14, [2]int{2, 4})
		candTbl = &t
		mults, bodyAutos, decomps = 128, 33, 15
	default:
		panic("unknown arm: " + armName)
	}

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

	ks, skQ, highKeys, totalKeys, keyBytes := buildKeySetForArm(p, bp, sk, candTbl, cfg)
	// For W arms, temporarily stub unused R1-only CtS keys solely to pass Lattigo's NewEvaluator key check,
	// then immediately delete them so any accidental use panics and RSS/key_bytes reflect only true W keys.
	var stubbed []uint64
	if candTbl != nil {
		for _, id := range bp.GaloisElements(q) {
			if ks.GaloisKeys[id] == nil {
				ks.GaloisKeys[id] = &rlwe.GaloisKey{}
				stubbed = append(stubbed, id)
			}
		}
	}
	boot, err := bt.NewEvaluator(bp, ks)
	must(err)
	for _, id := range stubbed {
		delete(ks.GaloisKeys, id)
	}

	// Reference ideal stages for CtS precision measurement
	msIdeal := genIdealStages(q, litD, cfg)
	qcoder := ckks.NewEncoder(q)
	qdec := rlwe.NewDecryptor(q, skQ)

	var tblBytes int64
	if candTbl == nil {
		origT := tables{lt.LinearTransformation(boot.C2SDFTMatrix.Matrices[0]), lt.LinearTransformation(boot.C2SDFTMatrix.Matrices[1])}
		tblBytes = tableBytes(origT)
	} else {
		boot.C2SDFTMatrix = bt.Evaluator{}.C2SDFTMatrix
		tblBytes = tableBytes(*candTbl)
	}
	runtime.GC()
	debug.FreeOSMemory()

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

	runOne := func(cts []rlwe.Ciphertext, wants []vec, measureCtS bool) (float64, float64, float64, float64, float64, float64, float64, float64) {
		copyIn := make([]rlwe.Ciphertext, len(cts))
		for j := range cts {
			copyIn[j] = *cts[j].CopyNew()
		}
		runtime.GC()
		prevGC := debug.SetGCPercent(-1)

		t0 := time.Now()
		packed, _, _, err := boot.PackAndSwitchN1ToN2(copyIn)
		must(err)
		up, _, err := boot.ScaleDown(&packed[0])
		must(err)
		up, err = boot.ModUp(up)
		must(err)

		var xModUp vec
		if measureCtS {
			xModUp = decodeAllSlots(qdec, qcoder, up, cfg.logS)
		}

		t2 := time.Now()
		var ct *rlwe.Ciphertext
		switch armName {
		case "R1_stock":
			u, _, err := boot.CoeffsToSlots(up)
			must(err)
			ct = u
		case "R1_inplace":
			ct = evalR1InplaceEarlyTCtS(boot, up, cfg)
		case "R1_lateT":
			ct = evalR1LateTCtS(boot, up, cfg)
		default:
			ct = evalDualCopyCtS(boot, up, *candTbl, cfg, true)
		}
		t3 := time.Now()

		var ctsRmse float64
		if measureCtS {
			vCtS := decodeAllSlots(qdec, qcoder, ct, cfg.logS)
			refCtS := applyChain(msIdeal, xModUp, cfg, false)
			ctsRmse, _ = diffVec(vCtS, refCtS)
		}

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

		var gotRef, wantRef vec
		for j := range outs {
			v := make(vec, 1024)
			must(coder.Decode(dec.DecryptNew(&outs[j]), v))
			gotRef = append(gotRef, v...)
			wantRef = append(wantRef, wants[j]...)
		}
		rmR, mxR := diffVec(gotRef, wantRef)
		msOf := func(d time.Duration) float64 { return float64(d.Nanoseconds()) / 1e6 }
		// Subtract CtS-check decode time from total if measureCtS was true by summing pure stages!
		pureTotal := msOf(t2.Sub(t0)) + msOf(t3.Sub(t2)) + msOf(t6.Sub(t3))
		if measureCtS {
			// Recompute pure total cleanly without decode overhead (we only enable measureCtS on warmup/trial 0 or compute via stages)
			pureTotal = msOf(t3.Sub(t2)) + msOf(t4.Sub(t3)) + msOf(t5.Sub(t4)) + msOf(t6.Sub(t5))
		}
		return msOf(t3.Sub(t2)), msOf(t4.Sub(t3)), msOf(t5.Sub(t4)), pureTotal, ctsRmse, rmR, mxR, -math.Log2(rmR)
	}

	// Warmup (measure CtS precision on warmup 0, then pure timing on timed trials!)
	var sampleCtsRmse float64
	for w := 0; w < warmup; w++ {
		wCts, wWants := makeFreshBatch(int64(9600 + keySeed*10 + w))
		_, _, _, _, cR, _, _, _ := runOne(wCts, wWants, w == 0)
		if w == 0 {
			sampleCtsRmse = cR
		}
	}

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
			"cts_ms", "evalmod_ms", "stc_ms", "total_ms",
			"cts_rmse_sample", "refresh_rmse", "refresh_max", "refresh_bits",
		}))
	}

	procs := runtime.GOMAXPROCS(0)
	for tr := 0; tr < numTrials; tr++ {
		cts, wants := makeFreshBatch(int64(6100 + keySeed*100 + tr))
		ctsMs, emMs, stcMs, totMs, _, rmR, mxR, bits := runOne(cts, wants, false)
		must(cw.Write([]string{
			strconv.Itoa(procs), strconv.Itoa(keySeed), strconv.Itoa(tr), armName,
			fmt.Sprintf("%.4f", ctsMs), fmt.Sprintf("%.4f", emMs), fmt.Sprintf("%.4f", stcMs), fmt.Sprintf("%.4f", totMs),
			fmt.Sprintf("%.10g", sampleCtsRmse), fmt.Sprintf("%.10g", rmR), fmt.Sprintf("%.10g", mxR), fmt.Sprintf("%.4f", bits),
		}))
	}
	cw.Flush()

	rss := maxRSSBytes()
	meta := map[string]interface{}{
		"N": 65536, "H": 192, "n": 4096, "procs": procs, "key": keySeed, "arm": armName,
		"Q_count": len(q.Q()), "P_count": len(q.P()), "logQP": q.LogQP(),
		"mults": mults, "body_autos": bodyAutos, "decomps_with_T": decomps,
		"high_keys": highKeys, "total_keys": totalKeys,
		"key_bytes": keyBytes + tk, "table_bytes": tblBytes,
		"max_rss_bytes": rss, "max_rss_MiB": float64(rss) / (1024 * 1024),
		"cts_rmse_sample": sampleCtsRmse,
	}
	if metaPath != "" {
		b, err := json.MarshalIndent(meta, "", "  ")
		must(err)
		must(os.WriteFile(metaPath, b, 0644))
	}
	fmt.Printf("[N=65536 H=192 procs=%d key=%d %-10s] logQP=%.1f max_rss=%.1f MiB keys=%.2f GB tables=%.2f MiB cts_rmse=%.3e\n",
		procs, keySeed, armName, q.LogQP(), float64(rss)/(1024*1024),
		float64(keyBytes+tk)/1e9, float64(tblBytes)/(1024*1024), sampleCtsRmse)
}
