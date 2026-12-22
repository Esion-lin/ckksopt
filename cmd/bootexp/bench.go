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
	"time"
)

type benchArm struct {
	name      string
	boot      *bt.Evaluator
	tbl       *tables
	mode      string // "R1_stock", "R1_lateT", "W_opt29", "W_keyopt"
	highKeys  int
	totalKeys int
	keyBytes  int64
	tblBytes  int64
	mults     int
	bodyAutos int
	decomps   int
}

func runBench(numKeys, numTrials int) {
	cfg := newLayoutCfg(15, 12, 6, 6)
	p, bp, litD, _ := makeBootstrapParams(12)
	q := bp.BootstrappingParameters
	ms := genIdealStages(q, litD, cfg)
	wIdeal := newDualCopyStages(ms, cfg)
	wShaped := shapeDualCopy(cfg, wIdeal, q, 1e-4)

	fmt.Printf("\n=== GC-Controlled End-to-End Benchmark (keys=%d, trials/key=%d, GOMAXPROCS=%d) ===\n",
		numKeys, numTrials, runtime.GOMAXPROCS(0))

	// Encode two BSGS variants of W:
	//   W_opt29:  stage0 step=512 (8x8), stage1 step=8  (8x8) -> 128 mults (-32.98%), 29 body autos (-19.44%), 19 decomps (with T)
	//   W_keyopt: stage0 step=512 (8x8), stage1 step=16 (16x4)-> 128 mults (-32.98%), 33 body autos (-8.33%), 15 decomps (with T), ZERO extra keys & 4 fewer high-level keys!
	tW29 := encodeDualCopy(q, cfg, wShaped, [2]int{2, 2})
	tWKeyOpt := encodeDualCopy(q, cfg, wShaped, [2]int{2, 4})

	for name, t := range map[string]tables{"W_opt29": tW29, "W_keyopt": tWKeyOpt} {
		for i, m := range t {
			_, g, b := m.BSGSIndex()
			fmt.Printf("  %s stage %d: step=%d giant=%v baby=%v\n", name, i, m.N1, g, b)
		}
	}

	outCSV, err := os.Create(resultPath("bench_timing.csv"))
	must(err)
	defer outCSV.Close()
	cw := csv.NewWriter(outCSV)
	must(cw.Write([]string{
		"key", "trial", "order_pos", "arm",
		"pack_ms", "sd_modup_ms", "cts_ms", "evalmod_ms", "stc_ms", "expand_ms", "total_ms",
		"refresh_rmse", "refresh_max", "square_max",
	}))

	var costMeta []map[string]interface{}

	for keyIdx := 1; keyIdx <= numKeys; keyIdx++ {
		fmt.Printf("\n--- Benchmark Key %d/%d ---\n", keyIdx, numKeys)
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

		// Build isolated evaluators & exact minimal key sets per arm
		ksR1, _, hR1, kR1, bR1 := buildKeySetForArm(p, bp, sk, nil, cfg)
		bootR1, err := bt.NewEvaluator(bp, ksR1)
		must(err)
		bootR1Late, err := bt.NewEvaluator(bp, ksR1)
		must(err)

		ksW29, _, hW29, kW29, bW29 := buildKeySetForArm(p, bp, sk, &tW29, cfg)
		bootW29, err := bt.NewEvaluator(bp, ksW29)
		must(err)

		ksWK, _, hWK, kWK, bWK := buildKeySetForArm(p, bp, sk, &tWKeyOpt, cfg)
		bootWK, err := bt.NewEvaluator(bp, ksWK)
		must(err)

		origT := tables{lt.LinearTransformation(bootR1.C2SDFTMatrix.Matrices[0]), lt.LinearTransformation(bootR1.C2SDFTMatrix.Matrices[1])}
		r1TblB := tableBytes(origT)
		w29TblB := tableBytes(tW29)
		wkTblB := tableBytes(tWKeyOpt)

		arms := []benchArm{
			{name: "R1_stock", boot: bootR1, tbl: nil, mode: "R1_stock", highKeys: hR1, totalKeys: kR1, keyBytes: bR1 + tk, tblBytes: r1TblB, mults: 191, bodyAutos: 36, decomps: 18},
			{name: "R1_lateT", boot: bootR1Late, tbl: nil, mode: "R1_lateT", highKeys: hR1, totalKeys: kR1, keyBytes: bR1 + tk, tblBytes: r1TblB, mults: 191, bodyAutos: 36, decomps: 18},
			{name: "W_opt29", boot: bootW29, tbl: &tW29, mode: "W_opt29", highKeys: hW29, totalKeys: kW29, keyBytes: bW29 + tk, tblBytes: w29TblB, mults: 128, bodyAutos: 29, decomps: 19},
			{name: "W_keyopt", boot: bootWK, tbl: &tWKeyOpt, mode: "W_keyopt", highKeys: hWK, totalKeys: kWK, keyBytes: bWK + tk, tblBytes: wkTblB, mults: 128, bodyAutos: 33, decomps: 15},
		}

		if keyIdx == 1 {
			for _, a := range arms {
				fmt.Printf("  [COST] %-10s mults=%3d body_autos=%2d decomps=%2d high_keys=%2d total_keys=%2d key_bytes=%d table_MiB=%.2f\n",
					a.name, a.mults, a.bodyAutos, a.decomps, a.highKeys, a.totalKeys, a.keyBytes, float64(a.tblBytes)/(1024*1024))
				costMeta = append(costMeta, map[string]interface{}{
					"arm": a.name, "mults": a.mults, "body_autos": a.bodyAutos, "decomps_with_T": a.decomps,
					"high_keys": a.highKeys, "total_keys": a.totalKeys,
					"key_bytes": a.keyBytes, "table_bytes": a.tblBytes,
					"table_MiB": float64(a.tblBytes) / (1024 * 1024),
				})
			}
		}

		// Warmup (2 full cycles, untimed)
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

		runOne := func(a benchArm, cts []rlwe.Ciphertext, wants []vec) (float64, float64, float64, float64, float64, float64, float64, float64, float64, float64) {
			copyIn := make([]rlwe.Ciphertext, len(cts))
			for j := range cts {
				copyIn[j] = *cts[j].CopyNew()
			}
			// Isolate GC completely out of the timed window!
			runtime.GC()
			prevGC := debug.SetGCPercent(-1)

			t0 := time.Now()
			packed, _, _, err := a.boot.PackAndSwitchN1ToN2(copyIn)
			must(err)
			t1 := time.Now()
			up, _, err := a.boot.ScaleDown(&packed[0])
			must(err)
			up, err = a.boot.ModUp(up)
			must(err)
			t2 := time.Now()
			var ct *rlwe.Ciphertext
			switch a.mode {
			case "R1_stock":
				u, _, err := a.boot.CoeffsToSlots(up)
				must(err)
				ct = u
			case "R1_lateT":
				ct = evalR1LateTCtS(a.boot, up, cfg)
			default:
				ct = evalDualCopyCtS(a.boot, up, *a.tbl, cfg, true)
			}
			t3 := time.Now()
			uEM, err := a.boot.EvalMod(ct)
			must(err)
			t4 := time.Now()
			root, err := a.boot.SlotsToCoeffs(uEM, nil)
			must(err)
			root.Scale = p.DefaultScale()
			t5 := time.Now()
			outs := partialExpand(p, post, root, 10, 12, shifts)
			t6 := time.Now()

			debug.SetGCPercent(prevGC)

			// Verify full accuracy on every single timed trial!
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
		wCts, wWants := makeFreshBatch(9999 + int64(keyIdx))
		for _, a := range arms {
			runOne(a, wCts, wWants)
		}
		fmt.Printf("  key=%d warmup done\n", keyIdx)

		// Latin-square interleaved trials (rotating starting arm each trial!)
		for trial := 0; trial < numTrials; trial++ {
			cts, wants := makeFreshBatch(int64(3100 + keyIdx*100 + trial))
			for pos := 0; pos < len(arms); pos++ {
				armIdx := (trial + pos) % len(arms)
				a := arms[armIdx]
				pMs, sdMs, ctsMs, emMs, stcMs, expMs, totMs, rmR, mxR, mxS := runOne(a, cts, wants)
				must(cw.Write([]string{
					strconv.Itoa(keyIdx), strconv.Itoa(trial), strconv.Itoa(pos), a.name,
					fmt.Sprintf("%.4f", pMs), fmt.Sprintf("%.4f", sdMs), fmt.Sprintf("%.4f", ctsMs),
					fmt.Sprintf("%.4f", emMs), fmt.Sprintf("%.4f", stcMs), fmt.Sprintf("%.4f", expMs),
					fmt.Sprintf("%.4f", totMs),
					fmt.Sprintf("%.10g", rmR), fmt.Sprintf("%.10g", mxR), fmt.Sprintf("%.10g", mxS),
				}))
			}
			cw.Flush()
			if (trial+1)%4 == 0 || trial == numTrials-1 {
				fmt.Printf("  key=%d trial %d/%d done\n", keyIdx, trial+1, numTrials)
			}
		}
	}

	cmBytes, err := json.MarshalIndent(costMeta, "", "  ")
	must(err)
	must(os.WriteFile(resultPath("bench_cost.json"), cmBytes, 0644))
	fmt.Println("Benchmark complete -> " + resultPath("bench_timing.csv") + " & bench_cost.json")
}
