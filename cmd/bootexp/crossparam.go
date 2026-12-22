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
	"strconv"
)

// Second independent parameter set instantiation:
// N = 32768 (S = 16384), LogSlots = 10 -> n = 1024 = 32 * 32 (4 ciphertexts x 256 slots),
// D = 2n + b = 2048 + 32 = 2080, baseline mults = 32 + 63 = 95, optimal mults = 32 + 32 = 64 (-32.63%).
func runCrossParam() {
	cfg := newLayoutCfg(15, 10, 5, 5)
	p, bp, litD, sc := makeBootstrapParams(10)
	q := bp.BootstrappingParameters
	ms := genIdealStages(q, litD, cfg)
	wIdeal := newDualCopyStages(ms, cfg)
	wShaped := shapeDualCopy(cfg, wIdeal, q, 1e-4)

	fmt.Printf("\n=== Cross-Parameter Verification: N=%d, n=%d (a=%d, b=%d, D=%d) ===\n", cfg.N, cfg.n, cfg.a, cfg.b, cfg.D)
	fmt.Printf("Baseline mults = %d + %d = %d | Optimal W mults = %d + %d = %d (-%.2f%%)\n",
		len(ms[0]), len(ms[1]), len(ms[0])+len(ms[1]),
		len(wShaped[0]), len(wShaped[1]), len(wShaped[0])+len(wShaped[1]),
		100.0*float64(len(ms[0])+len(ms[1])-len(wShaped[0])-len(wShaped[1]))/float64(len(ms[0])+len(ms[1])))

	tW := encodeDualCopy(q, cfg, wShaped, [2]int{2, 2})
	tWNaive := encodeDualCopy(q, cfg, wIdeal, [2]int{2, 2})

	sk := rlwe.NewKeyGenerator(p).GenSecretKeyNew()
	enc := rlwe.NewEncryptor(p, sk)
	dec := rlwe.NewDecryptor(p, sk)
	coder := ckks.NewEncoder(p)
	pg := rlwe.NewKeyGenerator(p)
	gks := pg.GenGaloisKeysNew(rlwe.GaloisElementsForTrace(p, 8), sk)
	post := ckks.NewEvaluator(p, rlwe.NewMemEvaluationKeySet(pg.GenRelinearizationKeyNew(sk), gks...))
	shifts := rlwe.GenXPow2NTT(p.RingQ(), p.LogN(), true)

	// Unified key set covering R1 + W for n=1024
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
	// Ensure all W BSGS & tail keys exist
	for _, m := range tW {
		_, gi, ba := m.BSGSIndex()
		for _, j := range append(gi, ba...) {
			if j != 0 {
				id := q.GaloisElement(j)
				if ks.GaloisKeys[id] == nil {
					ks.GaloisKeys[id] = kg.GenGaloisKeyNew(id, skQ)
				}
			}
		}
	}
	for _, j := range []int{cfg.n, cfg.d} {
		id := q.GaloisElement(j)
		if ks.GaloisKeys[id] == nil {
			ks.GaloisKeys[id] = kg.GenGaloisKeyNew(id, skQ)
		}
	}
	stock = nil
	runtime.GC()

	boot, e := bt.NewEvaluator(bp, &ks)
	must(e)
	orig := boot.C2SDFTMatrix.Matrices
	origTables := tables{lt.LinearTransformation(orig[0]), lt.LinearTransformation(orig[1])}

	// Dump raw integer tables for n=1024 so Python can run independent cross-parameter certificate verification!
	dumpDir := resultPath("n1024_tables") + string(os.PathSeparator)
	must(os.MkdirAll(dumpDir, 0755))
	decR1 := decodeTables(q, cfg, origTables, ms, dumpDir+"R")
	decW := decodeTables(q, cfg, tW, wShaped, dumpDir+"W")
	decWNaive := decodeTables(q, cfg, tWNaive, wIdeal, dumpDir+"WN")

	// Count exact BSGS automorphisms
	countAutos := func(t tables, extra int) (int, int, int) {
		baby, giant := 0, 0
		for _, m := range t {
			_, g, b := m.BSGSIndex()
			for _, x := range b {
				if x != 0 {
					baby++
				}
			}
			for _, x := range g {
				if x != 0 {
					giant++
				}
			}
		}
		return baby, giant, baby + giant + extra
	}
	rB, rG, rAuto := countAutos(origTables, 0)
	wB, wG, wAuto := countAutos(tW, 1) // +1 for C = I + R_{2n}

	meta := map[string]interface{}{
		"N": cfg.N, "S": cfg.S, "n": cfg.n, "a": cfg.a, "b": cfg.b, "D": cfg.D,
		"Q15": q.Q()[15], "Q14": q.Q()[14], "sc": sc,
		"R1_mults": len(ms[0]) + len(ms[1]), "W_mults": len(wShaped[0]) + len(wShaped[1]),
		"R1_body_autos": rAuto, "R1_baby": rB, "R1_giant": rG,
		"W_body_autos": wAuto, "W_baby": wB, "W_giant": wG,
		"R1_table_bytes": tableBytes(origTables), "W_table_bytes": tableBytes(tW),
	}
	mb, err := json.MarshalIndent(meta, "", "  ")
	must(err)
	must(os.WriteFile(dumpDir+"meta.json", mb, 0644))
	fmt.Printf("n=1024 autos: R1=%d (baby=%d, giant=%d) -> W=%d (baby=%d, giant=%d, +1 fold) [-%.2f%%]\n",
		rAuto, rB, rG, wAuto, wB, wG, 100.0*float64(rAuto-wAuto)/float64(rAuto))

	// Run 6 ciphertext trials comparing R1_stock, W_naive_lateT, W_toep_lateT
	qcoder := ckks.NewEncoder(q)
	qdec := rlwe.NewDecryptor(q, skQ)
	outCSV, err := os.Create(resultPath("crossparam_n1024.csv"))
	must(err)
	defer outCSV.Close()
	cw := csv.NewWriter(outCSV)
	must(cw.Write([]string{"trial", "arm", "stage", "rmse", "max_err"}))

	for trial := 0; trial < 4; trial++ {
		r := rand.New(rand.NewSource(int64(2701 + trial)))
		cts := make([]rlwe.Ciphertext, 4)
		wants := make([]vec, 4)
		for j := range cts {
			v := make(vec, 256)
			for i := range v {
				v[i] = complex(2*r.Float64()-1, 2*r.Float64()-1)
			}
			wants[j] = append(vec(nil), v...)
			pt := ckks.NewPlaintext(p, 0)
			pt.LogDimensions.Cols = 8
			must(coder.Encode(v, pt))
			ct, e := enc.EncryptNew(pt)
			must(e)
			cts[j] = *ct
		}
		copyIn := make([]rlwe.Ciphertext, len(cts))
		for j := range cts {
			copyIn[j] = *cts[j].CopyNew()
		}
		packed, _, _, err := boot.PackAndSwitchN1ToN2(copyIn)
		must(err)
		up, _, err := boot.ScaleDown(&packed[0])
		must(err)
		up, err = boot.ModUp(up)
		must(err)
		xModUp := decodeAllSlots(qdec, qcoder, up, cfg.logS)
		refCtS := applyChain(ms, xModUp, cfg, false)

		runArm := func(name string, ct *rlwe.Ciphertext, decSt stages, fold bool) {
			vCtS := decodeAllSlots(qdec, qcoder, ct, cfg.logS)
			model := applyChain(decSt, xModUp, cfg, fold)
			rmT, mxT := diffVec(model, refCtS)
			rmE, mxE := diffVec(vCtS, model)
			rmC, mxC := diffVec(vCtS, refCtS)
			uEM, err := boot.EvalMod(ct)
			must(err)
			root, err := boot.SlotsToCoeffs(uEM, nil)
			must(err)
			root.Scale = p.DefaultScale()
			outs := partialExpand(p, post, root, 8, 10, shifts)
			var gotRef, wantRef, gotSq, wantSq vec
			for j := range outs {
				v := make(vec, 256)
				must(coder.Decode(dec.DecryptNew(&outs[j]), v))
				gotRef = append(gotRef, v...)
				wantRef = append(wantRef, wants[j]...)
				sq, err := post.MulRelinNew(&outs[j], &outs[j])
				must(err)
				must(post.Rescale(sq, sq))
				vs := make(vec, 256)
				must(coder.Decode(dec.DecryptNew(sq), vs))
				gotSq = append(gotSq, vs...)
				for i := range wants[j] {
					wantSq = append(wantSq, wants[j][i]*wants[j][i])
				}
			}
			rmR, mxR := diffVec(gotRef, wantRef)
			rmS, mxS := diffVec(gotSq, wantSq)
			for _, row := range [][]string{
				{strconv.Itoa(trial), name, "table", fmt.Sprintf("%.15g", rmT), fmt.Sprintf("%.15g", mxT)},
				{strconv.Itoa(trial), name, "execution", fmt.Sprintf("%.15g", rmE), fmt.Sprintf("%.15g", mxE)},
				{strconv.Itoa(trial), name, "cts", fmt.Sprintf("%.15g", rmC), fmt.Sprintf("%.15g", mxC)},
				{strconv.Itoa(trial), name, "refresh", fmt.Sprintf("%.15g", rmR), fmt.Sprintf("%.15g", mxR)},
				{strconv.Itoa(trial), name, "square", fmt.Sprintf("%.15g", rmS), fmt.Sprintf("%.15g", mxS)},
			} {
				must(cw.Write(row))
			}
		}

		uR1, _, err := boot.CoeffsToSlots(up.CopyNew())
		must(err)
		runArm("R1_stock", uR1, decR1, false)
		runArm("W_naive_lateT", evalDualCopyCtS(boot, up.CopyNew(), tWNaive, cfg, true), decWNaive, true)
		runArm("W_toep_lateT", evalDualCopyCtS(boot, up.CopyNew(), tW, cfg, true), decW, true)
		cw.Flush()
		fmt.Printf("  n=1024 trial %d complete\n", trial)
	}
	fmt.Println("Cross-parameter experiment complete -> " + resultPath("crossparam_n1024.csv"))
}
