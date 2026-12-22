package main

import (
	"fmt"
	"github.com/tuneinsight/lattigo/v6/circuits/ckks/dft"
	cl "github.com/tuneinsight/lattigo/v6/circuits/ckks/lintrans"
	lt "github.com/tuneinsight/lattigo/v6/circuits/common/lintrans"
	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/ring"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
	"math"
	"math/bits"
	"math/cmplx"
	"runtime"
)

// Standard-layout controls. All use the same two rescalings and early repacking.
type splitPlan struct{ logA, baby0, baby1 int }

var controls = map[string]splitPlan{
	"std66_16_16": {6, 16, 16},
	"std75_16_8":  {7, 16, 8},
	"std75_16_16": {7, 16, 16},
}

// The standard mask has a zero second half in stage two. Read indices for
// negative offsets wrap at n, not 2n. Use the same normalization as GenMatrices.
func splitDiagonals(c layoutCfg, scale float64) stages {
	alpha := math.Sqrt(scale / float64(2*c.n))
	var ms stages
	for i := 0; i < 2; i++ {
		stride, size, lo := c.b, c.a, 0
		if i == 1 {
			stride, size, lo = 1, c.b, 1-c.b
		}
		m := mat{}
		order := 4 * size * stride
		roots := make(vec, order)
		for j := range roots {
			roots[j] = cmplx.Rect(alpha, 2*math.Pi*float64(j)/float64(order))
		}
		for k := lo; k < size; k++ {
			off := (k*stride + c.n) % c.n
			w := make(vec, c.d)
			p := int(ring.ModExp(5, uint64(off), uint64(order)))
			for r := range w {
				u := r / stride % size
				if i == 0 || (r < c.n && u+k >= 0 && u+k < size) {
					rev := int(bits.Reverse64(uint64(u)) >> (64 - bits.TrailingZeros(uint(size))))
					w[r] = roots[(-rev*p)&(order-1)]
				}
				p = (p * 5) & (order - 1)
			}
			m[off] = w
		}
		ms[i] = m
	}
	return ms
}

func standardControl(q ckks.Parameters, lit dft.MatrixLiteral, p splitPlan) (tables, int, int, int) {
	cfg := newLayoutCfg(15, 12, p.logA, 12-p.logA)
	scale, _ := lit.Scaling.Float64()
	var ms stages
	if p.logA == 6 {
		ms = genIdealStages(q, lit, cfg)
	} else {
		ms = splitDiagonals(cfg, scale)
	}
	enc := ckks.NewEncoder(q)
	var result tables
	rot, dec, prod := 0, 2, 0
	for i, m := range ms {
		ids := sortedKeys(m)
		target := []int{p.baby0 * cfg.b, p.baby1}[i]
		ratio := 0
		for ratio < 10 && lt.FindBestBSGSRatio(ids, cfg.d, ratio) != target {
			ratio++
		}
		if ratio == 10 {
			panic(fmt.Sprintf("unsupported step %d", target))
		}
		u := lt.NewLinearTransformation(q, lt.Parameters{DiagonalsIndexList: ids, LevelQ: 15, LevelP: 1, Scale: rlwe.NewScale(q.Q()[15-i]), LogDimensions: ring.Dimensions{Cols: 13}, LogBabyStepGiantStepRatio: ratio})
		must(lt.Encode(enc, m, u))
		_, g, b := u.BSGSIndex()
		req(u.N1 == target)
		prod += len(u.Vec)
		rot += len(g) + len(b) - 2
		dec += len(g)
		result[i] = u
	}
	return result, prod, rot, dec
}

// Export only public integer polynomials after undoing the BSGS pre-rotation.
// Check every NTT block of the original reference before counting compressed bytes.
func exportPublic() {
	_, bp, l, _ := makeBootstrapParams(12)
	q := bp.BootstrappingParameters
	c := newLayoutCfg(15, 12, 6, 6)
	ms := genIdealStages(q, l, c)
	{
		stock, err := dft.NewMatrixFromLiteral(q, l, ckks.NewEncoder(q))
		must(err)
		ref := tables{lt.LinearTransformation(stock.Matrices[0]), lt.LinearTransformation(stock.Matrices[1])}
		var bytes int64
		for i, t := range ref {
			width := 4 >> i
			for _, d := range t.Vec {
				for _, limbs := range [][][]uint64{d.Q.Coeffs, d.P.Coeffs} {
					for _, v := range limbs {
						for j, x := range v {
							req(x == v[j-j%width])
						}
						bytes += int64(len(v)/width) * 8
					}
				}
			}
		}
		fmt.Printf("reference_bytes=%d compressed_bytes=%d\n", tableBytes(ref), bytes)
		req(bytes == 375128064)
		decodeTables(q, c, ref, ms, resultPath("R"))
	}
	runtime.GC()
	w := shapeDualCopy(c, newDualCopyStages(ms, c), q, 1e-4)
	for _, r := range []int{2, 4} {
		t := encodeDualCopy(q, c, w, [2]int{2, r})
		fmt.Printf("baby=%d,%d\n", t[0].N1/c.b, t[1].N1)
		decodeTables(q, c, t, w, resultPath(fmt.Sprintf("W%d_", t[1].N1)))
		runtime.GC()
	}
	// Also regenerate the measured (16,16) numerator and denominator.
	tuned, _, _, _ := standardControl(q, l, controls["std66_16_16"])
	decodeTables(q, c, tuned, ms, resultPath("TR"))
	tunedW := encodeDualCopy(q, c, w, [2]int{4, 4})
	req(tunedW[0].N1 == 16*c.b && tunedW[1].N1 == 16)
	decodeTables(q, c, tunedW, w, resultPath("TW"))
}

func useStandard(t *tables) []cl.LinearTransformation {
	return []cl.LinearTransformation{cl.LinearTransformation(t[0]), cl.LinearTransformation(t[1])}
}
