// Round 30. Parameters and table diagnostics.
package main

import (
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
	"math/bits"
	"math/cmplx"
	"os"
	"runtime"
	"sort"
)

const n = 4096
const d = 8192
const full = 16384

type vec = []complex128
type mat = lt.Diagonals[complex128]

func must(e error) {
	if e != nil {
		panic(e)
	}
}
func req(b bool) {
	if !b {
		panic("check failed")
	}
}
func keys(m mat) []int { k := m.DiagonalsIndexList(); sort.Ints(k); return k }
func phase(s, j int) complex128 {
	order := 256 * s
	return cmplx.Rect(1, -2*math.Pi*float64(ring.ModExp(5, uint64(j), uint64(order)))/float64(order))
}
func makeStage(q ckks.Parameters, p dft.MatrixLiteral, alpha float64) [2]mat {
	raw := p.GenMatrices(q.LogN(), q.EncodingPrecision())
	var ms [2]mat
	for l, m := range raw {
		s := []int{64, 1}[l]
		order := 256 * s
		u := mat{}
		emax := 0.
		count := 0
		for r, v := range m {
			req(len(v) == d && r%s == 0 && r < n)
			z := make(vec, d)
			for i, vi := range v {
				a := i / s % 64
				b := (i + r) / s % 64
				expected := complex(0., 0.)
				if l == 0 || (i < n && ((b-a)*s&(n-1)) == r) {
					rev := int(bits.Reverse8(uint8(a)) >> 2)
					exp := (-rev * int(ring.ModExp(5, uint64(i+r), uint64(order)))) & (order - 1)
					expected = cmplx.Rect(alpha, 2*math.Pi*float64(exp)/float64(order))
					count++
				}
				z[i] = vi.Complex128()
				if expected == 0 {
					req(z[i] == 0)
				}
				emax = math.Max(emax, cmplx.Abs(z[i]-expected))
			}
			u[r] = z
		}
		req(len(m) == []int{64, 127}[l] && count == n*64*(2-l) && emax < 1e-16)
		fmt.Printf("GenMatrices G%d cells=%d nz=%d max_closed_gap=%.12g\n", l, len(m)*d, count, emax)
		ms[l] = u
	}
	return ms
}
func keyref(bp bt.Parameters, q ckks.Parameters) {
	idx := map[uint64]int{}
	for i := 0; i < full; i++ {
		idx[q.GaloisElement(i)] = i
	}
	for i, gal := range [][]uint64{bp.CoeffsToSlotsParameters.GaloisElements(q), bp.SlotsToCoeffsParameters.GaloisElements(q), rlwe.GaloisElementsForTrace(q, 12)} {
		a := []int{}
		for _, g := range gal {
			k, ok := idx[g]
			req(ok)
			a = append(a, k)
		}
		sort.Ints(a)
		fmt.Printf("rotation_set %s %v\n", []string{"CtS", "StC", "Trace"}[i], a)
	}
}
func main() {
	cfg := bt.N15QP880H16384H32
	input, e := ckks.NewParametersFromLiteral(cfg.SchemeParams)
	must(e)
	lit := cfg.BootstrappingParams
	logC := 12
	lit.LogN = &cfg.SchemeParams.LogN
	lit.LogSlots = &logC
	lit.Xs = cfg.SchemeParams.Xs
	lit.LogP = cfg.SchemeParams.LogP
	bp, e := bt.NewParametersFromLiteral(input, lit)
	must(e)
	bp.CoeffsToSlotsParameters.LogBSGSRatio = 2
	bp.SlotsToCoeffsParameters.LogBSGSRatio = 2
	q := bp.BootstrappingParameters

	fmt.Printf("%s %s/%s GOMAXPROCS=%d workers=1 N=%d Q=%v P=%v\n", runtime.Version(), runtime.GOOS, runtime.GOARCH, runtime.GOMAXPROCS(0), q.N(), q.Q(), q.P())
	fmt.Printf("INPUT_DEFAULT_SCALE=%.17g Xs=%v Xe=%v\n", input.DefaultScale().Float64(), q.Xs(), q.Xe())
	m1, e := mod1.NewParametersFromLiteral(q, bp.Mod1ParametersLiteral)
	must(e)
	div := math.Min(1, m1.ScalingFactor().Float64()/math.Exp2(math.Round(math.Log2(float64(q.Q()[0])))))
	sc := div / (m1.K * m1.QDiff)
	litD := bp.CoeffsToSlotsParameters
	req(litD.Scaling == nil)
	litD.Scaling = big.NewFloat(sc)
	alpha := math.Sqrt(sc / d)
	fmt.Printf("CtS=%+v sc=%.17g alpha=%.17g prec=%d\n", litD, sc, alpha, q.EncodingPrecision())
	req(q.N() == 32768 && q.LevelsConsumedPerRescaling() == 1 && litD.LevelQ == 15 && litD.LevelP == 1 && !litD.BitReversed && litD.Format == dft.RepackImagAsReal && litD.Type == dft.HomomorphicEncode && litD.Levels[0] == 1 && litD.Levels[1] == 1 && len(litD.Levels) == 2)
	keyref(bp, q)
	ms := makeStage(q, litD, alpha)
	for l, m := range ms {
		step := lt.FindBestBSGSRatio(keys(m), d, 2)
		idx, g, b := lt.BSGSIndex(keys(m), d, step)
		zeros := 0
		for _, bs := range idx {
			for _, k := range bs {
				if k == 0 {
					zeros++
				}
			}
		}
		fmt.Printf("R1_%d products=%d scale=%d step=%d giant=%v baby=%v zeros=%d\n", l, len(m), q.Q()[15-l], step, g, b, zeros)
	}
	if os.Getenv("MODE") == "predict" {
		for l := 0; l < 2; l++ {
			for _, v := range []float64{0.01, 0.0001, 0.000001, 1e-8} {
				makePredictor(weights(l, 0), v, ckks.NewEncoder(q))
			}
		}
		return
	}
	experiment(input, bp, litD, ms)
}
