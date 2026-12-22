package main

import (
	"encoding/csv"
	"fmt"
	bt "github.com/tuneinsight/lattigo/v6/circuits/ckks/bootstrapping"
	lt "github.com/tuneinsight/lattigo/v6/circuits/common/lintrans"
	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
	"math"
	"math/cmplx"
	"math/rand"
	"os"
	"runtime"
	"strconv"
)

type armSpec struct {
	name   string
	isW    bool
	isToep bool
	lateT  bool
	tbl    *tables
	dec    stages
}

func runAblation(numKeys, firstLogRatio, secondLogRatio int) {
	req(secondLogRatio == 2 || secondLogRatio == 4)
	cfg := newLayoutCfg(15, 12, 6, 6)
	p, bp, litD, _ := makeBootstrapParams(12)
	q := bp.BootstrappingParameters
	ms := genIdealStages(q, litD, cfg)
	wIdeal := newDualCopyStages(ms, cfg)
	wShaped := shapeDualCopy(cfg, wIdeal, q, 1e-4)

	fmt.Printf("LogBSGSRatios=%d,%d\n", firstLogRatio, secondLogRatio)
	fmt.Println("=== Encoding 6-arm ablation tables (N=32768, n=4096, a=b=64) ===")
	tNaive := encodeDualCopy(q, cfg, wIdeal, [2]int{firstLogRatio, secondLogRatio})
	tToep := encodeDualCopy(q, cfg, wShaped, [2]int{firstLogRatio, secondLogRatio})
	decNaive := decodeTables(q, cfg, tNaive, wIdeal, "")
	decToep := decodeTables(q, cfg, tToep, wShaped, "")

	outCSV, err := os.Create(resultPath("ablation_6arm.csv"))
	must(err)
	defer outCSV.Close()
	cw := csv.NewWriter(outCSV)
	must(cw.Write([]string{
		"key", "trial", "scenario", "arm", "stage", "count",
		"rmse", "max_err", "ratio_rmse_vs_R1stock", "ratio_max_vs_R1stock",
	}))

	diagCSV, err := os.Create(resultPath("consumed_diagnosis.csv"))
	must(err)
	defer diagCSV.Close()
	dw := csv.NewWriter(diagCSV)
	must(dw.Write([]string{"key", "variant", "stage", "level", "scale", "rmse", "max_err", "amp_max"}))

	scenarios := []string{
		"seed1701", "seed1702", "seed1703",
		"high_same", "half_same", "high_reverse",
		"mixed_amplitude", "consumed_real_square", "consumed_rescaled_matched",
	}

	var tuned *tables
	if firstLogRatio == 4 {
		t, _, _, _ := standardControl(q, litD, controls["std66_16_16"])
		tuned = &t
		// Archive only the public tables, allowing exact cross-schedule checks.
		decodeTables(q, cfg, t, ms, resultPath("R"))
		decodeTables(q, cfg, tToep, wShaped, resultPath("W"))
	}
	for keyIdx := 1; keyIdx <= numKeys; keyIdx++ {
		fmt.Printf("\n--- Ablation Key %d/%d ---\n", keyIdx, numKeys)
		sk := rlwe.NewKeyGenerator(p).GenSecretKeyNew()
		enc := rlwe.NewEncryptor(p, sk)
		dec := rlwe.NewDecryptor(p, sk)
		coder := ckks.NewEncoder(p)
		pg := rlwe.NewKeyGenerator(p)
		gks := pg.GenGaloisKeysNew(rlwe.GaloisElementsForTrace(p, 10), sk)
		post := ckks.NewEvaluator(p, rlwe.NewMemEvaluationKeySet(pg.GenRelinearizationKeyNew(sk), gks...))
		shifts := rlwe.GenXPow2NTT(p.RingQ(), p.LogN(), true)

		// Build unified key set covering both R1 and both W schedules so both run on identical sk/skQ!
		stock, skQ, e := bp.GenEvaluationKeys(sk)
		must(e)
		kg := rlwe.NewKeyGenerator(q)
		rel := bp.Mod1ParametersLiteral.LevelQ
		rlk := kg.GenRelinearizationKeyNew(skQ, rlwe.EvaluationKeyParameters{LevelQ: &rel})
		ks := *stock
		ks.MemEvaluationKeySet = rlwe.NewMemEvaluationKeySet(rlk)
		for id, k := range stock.GaloisKeys {
			ks.GaloisKeys[id] = k
		}
		rotations := []int{24, 40, 56, cfg.n, cfg.d}
		if tuned != nil {
			for _, ts := range []tables{*tuned, tToep} {
				for _, m := range ts {
					_, g, b := m.BSGSIndex()
					rotations = append(rotations, g...)
					rotations = append(rotations, b...)
				}
			}
		}
		for _, j := range rotations {
			if j == 0 {
				continue
			}
			id := q.GaloisElement(j)
			if ks.GaloisKeys[id] == nil {
				ks.GaloisKeys[id] = kg.GenGaloisKeyNew(id, skQ)
			}
		}
		stock = nil
		runtime.GC()

		boot, e := bt.NewEvaluator(bp, &ks)
		must(e)
		if tuned != nil {
			boot.C2SDFTMatrix.Matrices = useStandard(tuned)
			runtime.GC()
		}
		orig := boot.C2SDFTMatrix.Matrices
		decR1 := decodeTables(q, cfg, tables{lt.LinearTransformation(orig[0]), lt.LinearTransformation(orig[1])}, ms, "")
		qcoder := ckks.NewEncoder(q)
		qdec := rlwe.NewDecryptor(q, skQ)

		arms := []armSpec{
			{name: "R1_stock", isW: false, isToep: false, lateT: false, tbl: nil, dec: decR1},
			{name: "R1_lateT", isW: false, isToep: false, lateT: true, tbl: nil, dec: decR1},
			{name: "W_naive_earlyT", isW: true, isToep: false, lateT: false, tbl: &tNaive, dec: decNaive},
			{name: "W_naive_lateT", isW: true, isToep: false, lateT: true, tbl: &tNaive, dec: decNaive},
			{name: "W_toep_earlyT", isW: true, isToep: true, lateT: false, tbl: &tToep, dec: decToep},
			{name: "W_toep_lateT", isW: true, isToep: true, lateT: true, tbl: &tToep, dec: decToep},
		}

		for trial, scen := range scenarios {
			r := rand.New(rand.NewSource(int64(1701 + trial)))
			if trial == 8 {
				// Use exact same seed 1708 as trial 7, but match scale/level cleanly!
				r = rand.New(rand.NewSource(int64(1708)))
			}
			cts := make([]rlwe.Ciphertext, 4)
			wants := make([]vec, 4)
			for j := range cts {
				v := make(vec, 1024)
				for i := range v {
					v[i] = complex(2*r.Float64()-1, 2*r.Float64()-1)
				}
				if trial >= 3 && trial <= 5 {
					for i := range v {
						a := 1.0
						if trial == 4 {
							a = 0.5
						}
						if i%2 == 1 {
							a = -a
						}
						if trial == 5 && j%2 == 1 {
							a = -a
						}
						v[i] = complex(a, a)
					}
				}
				if trial == 6 {
					for i := range v {
						v[i] *= complex([]float64{1, 0.5, 0.125, 0.75}[(i+j)%4], 0)
					}
				}
				if trial == 7 || trial == 8 {
					for i := range v {
						v[i] = complex(real(v[i]), 0)
					}
				}
				wants[j] = append(vec(nil), v...)
				lev := 0
				if trial == 7 || trial == 8 {
					lev = 1
				}
				pt := ckks.NewPlaintext(p, lev)
				pt.LogDimensions.Cols = 10
				must(coder.Encode(v, pt))
				ct, e := enc.EncryptNew(pt)
				must(e)
				if trial == 7 || trial == 8 {
					ct, e = post.MulRelinNew(ct, ct)
					must(e)
					must(post.Rescale(ct, ct))
					for i := range wants[j] {
						wants[j][i] *= wants[j][i]
					}
					if trial == 8 {
						// Root-cause fix for Lattigo level-0 ModUp scalar rounding:
						// level-0 ModUp requires exact power-of-two scale (2^31) so scalar = 32768 (not 32766).
						ct.Scale = p.DefaultScale()
					}
				}
				cts[j] = *ct
			}

			// Pack, ScaleDown, ModUp ONCE to share identical ModUp ciphertext across all 6 arms!
			copyIn := make([]rlwe.Ciphertext, len(cts))
			for j := range cts {
				copyIn[j] = *cts[j].CopyNew()
			}
			packed, _, _, err := boot.PackAndSwitchN1ToN2(copyIn)
			must(err)
			if trial == 7 || trial == 8 {
				// Diagnose exact values after Pack, after ScaleDown, after ModUp!
				vPre := make(vec, 1024)
				must(coder.Decode(dec.DecryptNew(&cts[0]), vPre))
				rm, mx := diffVec(vPre, wants[0])
				amp := 0.
				for _, z := range vPre {
					amp = math.Max(amp, cmplx.Abs(z))
				}
				must(dw.Write([]string{strconv.Itoa(keyIdx), scen, "pre_pack_ct0", strconv.Itoa(cts[0].Level()), fmt.Sprintf("%.12g", cts[0].Scale.Float64()), fmt.Sprintf("%.12g", rm), fmt.Sprintf("%.12g", mx), fmt.Sprintf("%.12g", amp)}))
			}
			up, errScale, err := boot.ScaleDown(&packed[0])
			must(err)
			if trial == 7 || trial == 8 {
				fmt.Printf("  [DIAG %s] after ScaleDown: level=%d scale=%.12g errScale=%.12g\n", scen, up.Level(), up.Scale.Float64(), errScale.Float64())
				// Check polynomial coefficients of up!
				ptSD := qdec.DecryptNew(up)
				ptSD.LogDimensions.Cols = 12
				vSD := make(vec, 4096)
				must(qcoder.Decode(ptSD, vSD))
				ampSD := 0.
				for _, z := range vSD {
					ampSD = math.Max(ampSD, cmplx.Abs(z))
				}
				must(dw.Write([]string{strconv.Itoa(keyIdx), scen, "post_scaledown", strconv.Itoa(up.Level()), fmt.Sprintf("%.12g", up.Scale.Float64()), fmt.Sprintf("%.12g", errScale.Float64()), "0", fmt.Sprintf("%.12g", ampSD)}))
			}
			up, err = boot.ModUp(up)
			must(err)
			xModUp := decodeAllSlots(qdec, qcoder, up, cfg.logS)
			refCtS := applyChain(ms, xModUp, cfg, false)

			// Compute ideal EvalMod target on ideal CtS (exact modular reduction mod Q0/targetScale):
			// Even cleaner: we also record EvalMod output for each arm and compare both:
			//   (a) EvalMod output vs ideal post-EvalMod (obtained by applying ideal CtS -> ideal mod1)
			//   (b) StC output vs true packed message (from wants)
			//   (c) Pairwise diff EvalMod(arm) - EvalMod(R1_stock) to measure noise divergence!
			var baseRmse = map[string]float64{}
			var baseMax = map[string]float64{}
			var r1EvalModVec vec

			for _, arm := range arms {
				var ct *rlwe.Ciphertext
				if !arm.isW && !arm.lateT {
					if tuned != nil {
						ct = evalR1InplaceEarlyTCtS(boot, up.CopyNew(), cfg)
					} else {
						u, _, err := boot.CoeffsToSlots(up.CopyNew())
						must(err)
						ct = u
					}
				} else if !arm.isW && arm.lateT {
					ct = evalR1LateTCtS(boot, up.CopyNew(), cfg)
				} else {
					ct = evalDualCopyCtS(boot, up.CopyNew(), *arm.tbl, cfg, arm.lateT)
				}
				req(ct.Level() == 13 && ct.Scale.Equal(up.Scale))
				vCtS := decodeAllSlots(qdec, qcoder, ct, cfg.logS)
				modelCtS := applyChain(arm.dec, xModUp, cfg, arm.isW)

				// Stage metrics: table, execution, cts
				recStage := func(st string, cnt int, rm, mx float64) {
					if arm.name == "R1_stock" {
						baseRmse[st] = rm
						baseMax[st] = mx
					}
					rr := rm / baseRmse[st]
					rmx := mx / baseMax[st]
					if baseRmse[st] == 0 {
						rr = 0
					}
					if baseMax[st] == 0 {
						rmx = 0
					}
					must(cw.Write([]string{
						strconv.Itoa(keyIdx), strconv.Itoa(trial), scen, arm.name, st, strconv.Itoa(cnt),
						fmt.Sprintf("%.15g", rm), fmt.Sprintf("%.15g", mx),
						fmt.Sprintf("%.8f", rr), fmt.Sprintf("%.8f", rmx),
					}))
				}

				rmT, mxT := diffVec(modelCtS, refCtS)
				recStage("table", cfg.S, rmT, mxT)
				rmE, mxE := diffVec(vCtS, modelCtS)
				recStage("execution", cfg.S, rmE, mxE)
				rmC, mxC := diffVec(vCtS, refCtS)
				recStage("cts", cfg.S, rmC, mxC)

				// EvalMod
				uEM, err := boot.EvalMod(ct)
				must(err)
				vEM := decodeAllSlots(qdec, qcoder, uEM, cfg.logS)
				if arm.name == "R1_stock" {
					r1EvalModVec = vEM
				}
				rmEMdiff, mxEMdiff := diffVec(vEM, r1EvalModVec)
				recStage("evalmod_diff_vs_R1", cfg.S, rmEMdiff, mxEMdiff)

				// StC
				root, err := boot.SlotsToCoeffs(uEM, nil)
				must(err)
				root.Scale = p.DefaultScale()
				outs := partialExpand(p, post, root, 10, 12, shifts)

				// Measure refresh, square, cross, mixed, chain
				type seq struct{ got, want vec }
				scores := map[string]*seq{}
				addScore := func(key string, c *rlwe.Ciphertext, fn func(int) complex128) {
					v := make(vec, 1024)
					must(coder.Decode(dec.DecryptNew(c), v))
					if scores[key] == nil {
						scores[key] = &seq{}
					}
					scores[key].got = append(scores[key].got, v...)
					for i := range v {
						scores[key].want = append(scores[key].want, fn(i))
					}
				}
				prod := func(a, b *rlwe.Ciphertext) *rlwe.Ciphertext {
					c, err := post.MulRelinNew(a, b)
					must(err)
					must(post.Rescale(c, c))
					return c
				}
				for j := range outs {
					o := &outs[j]
					addScore("refresh", o, func(i int) complex128 { return wants[j][i] })
					addScore("square", prod(o, o), func(i int) complex128 { return wants[j][i] * wants[j][i] })
					for b := j + 1; b < 4; b++ {
						u := prod(o, &outs[b])
						addScore("cross", u, func(i int) complex128 { return wants[j][i] * wants[b][i] })
						if j == 0 && b == 1 {
							addScore("chain", prod(u, u), func(i int) complex128 { w := wants[j][i] * wants[b][i]; return w * w })
						}
					}
				}
				sa, err := post.AddNew(&outs[0], &outs[1])
				must(err)
				sb, err := post.SubNew(&outs[2], &outs[3])
				must(err)
				addScore("mixed", prod(sa, sb), func(i int) complex128 { return (wants[0][i] + wants[1][i]) * (wants[2][i] - wants[3][i]) })

				for _, k := range []string{"refresh", "square", "cross", "mixed", "chain"} {
					rm, mx := diffVec(scores[k].got, scores[k].want)
					recStage(k, len(scores[k].got), rm, mx)
				}
				if arm.name == "R1_stock" && (trial == 7 || trial == 8) {
					rm, mx := diffVec(scores["refresh"].got, scores["refresh"].want)
					fmt.Printf("  [DIAG %s] R1_stock refresh: rmse=%.6g max=%.6g (sample got[0]=%.4v want[0]=%.4v)\n",
						scen, rm, mx, scores["refresh"].got[0], scores["refresh"].want[0])
				}
			}
			cw.Flush()
			dw.Flush()
			must(cw.Error())
			must(dw.Error())
			fmt.Printf("  key=%d trial=%d (%s) done\n", keyIdx, trial, scen)
		}
	}
	cw.Flush()
	dw.Flush()
	fmt.Println("Ablation complete -> " + resultPath("ablation_6arm.csv"))
}
