package main

import (
	"crypto/sha256"
	"encoding/binary"
	"fmt"
	bt "github.com/tuneinsight/lattigo/v6/circuits/ckks/bootstrapping"
	"github.com/tuneinsight/lattigo/v6/circuits/ckks/dft"
	cl "github.com/tuneinsight/lattigo/v6/circuits/ckks/lintrans"
	"github.com/tuneinsight/lattigo/v6/circuits/ckks/mod1"
	lt "github.com/tuneinsight/lattigo/v6/circuits/common/lintrans"
	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/ring"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
	"io"
	"math"
	"math/big"
	"math/cmplx"
	"os"
	"sort"
)

type vec = []complex128
type mat = lt.Diagonals[complex128]
type stages = [2]mat
type tables = [2]lt.LinearTransformation

type layoutCfg struct {
	N, S, n, d, a, b, D int
	logS, logN          int
}

func newLayoutCfg(logN, logSlots, logA, logB int) layoutCfg {
	N := 1 << logN
	S := N / 2
	n := 1 << logSlots
	a := 1 << logA
	b := 1 << logB
	req(a*b == n && S >= 4*n)
	return layoutCfg{
		N: N, S: S, n: n, d: 2 * n, a: a, b: b, D: 2*n + b,
		logS: logN - 1, logN: logN,
	}
}

func must(e error) {
	if e != nil {
		panic(e)
	}
}

func req(b bool) {
	if !b {
		panic("assertion failed")
	}
}

func sortedKeys(m mat) []int {
	k := m.DiagonalsIndexList()
	sort.Ints(k)
	return k
}

func makeBootstrapParams(logSlots int) (ckks.Parameters, bt.Parameters, dft.MatrixLiteral, float64) {
	cfg := bt.N15QP880H16384H32
	input, e := ckks.NewParametersFromLiteral(cfg.SchemeParams)
	must(e)
	lit := cfg.BootstrappingParams
	lit.LogN = &cfg.SchemeParams.LogN
	lit.LogSlots = &logSlots
	lit.Xs = cfg.SchemeParams.Xs
	lit.LogP = cfg.SchemeParams.LogP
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

func genIdealStages(q ckks.Parameters, lit dft.MatrixLiteral, cfg layoutCfg) stages {
	raw := lit.GenMatrices(q.LogN(), q.EncodingPrecision())
	req(len(raw) == 2)
	var ms stages
	for l, m := range raw {
		u := mat{}
		for r, v := range m {
			z := make(vec, len(v))
			for i, vi := range v {
				z[i] = vi.Complex128()
			}
			u[r] = z
		}
		ms[l] = u
	}
	req(len(ms[0]) == cfg.a && len(ms[1]) == 2*cfg.b-1)
	return ms
}

// Generalized Theorem 1 Dual-Copy construction for arbitrary n = a * b, S = 4*m*n >= 4n.
// Repeats the 4n-slot dual-copy pattern with period 4n so C = I + R_{2n} yields a full 2n-periodic output across all S slots.
func newDualCopyStages(ms stages, cfg layoutCfg) stages {
	out := stages{mat{}, mat{}}
	blk := 4 * cfg.n
	for k := 0; k < cfg.a; k++ {
		aDiag := make(vec, cfg.S)
		kNext := (k + 1) % cfg.a
		for base := 0; base < cfg.S; base += blk {
			for r := 0; r < cfg.n; r++ {
				aDiag[base+r] = ms[0][cfg.b*k][r%len(ms[0][cfg.b*k])]
				aDiag[base+r+cfg.D] = ms[0][cfg.b*kNext][r%len(ms[0][cfg.b*kNext])]
			}
		}
		out[0][cfg.b*k] = aDiag
	}
	for j := 0; j < cfg.b; j++ {
		bDiag := make(vec, cfg.S)
		for base := 0; base < cfg.S; base += blk {
			for r := 0; r < cfg.n; r++ {
				bDiag[base+r] = ms[1][j][r%len(ms[1][j])]
				if j != 0 {
					negOff := cfg.n + j - cfg.b
					bDiag[base+r+cfg.d] = ms[1][negOff][r%len(ms[1][negOff])]
				}
			}
		}
		out[1][j] = bDiag
	}
	return out
}

func weightsAtGen(cfg layoutCfg, stage, k, r int) float64 {
	blk := 4 * cfg.n
	if stage == 0 {
		rm := r % blk
		if rm < cfg.n {
			return float64(1+rm%cfg.b) / float64(cfg.b)
		}
		if rm >= cfg.D && rm < cfg.D+cfg.n {
			return float64(cfg.b-1-rm%cfg.b) / float64(cfg.b)
		}
	} else {
		a := ((r + k) % cfg.S) % blk
		if a < cfg.n || (a >= cfg.D && a < cfg.D+cfg.n) {
			return 1
		}
	}
	return 0
}

func weightsGen(cfg layoutCfg, stage, k int) []float64 {
	w := make([]float64, cfg.S)
	for r := 0; r < cfg.S; r++ {
		w[r] = weightsAtGen(cfg, stage, k, r)
	}
	return w
}

type predictor struct {
	coef, reflection vec
	diag             []float64
}

func energyGen(e vec, w []float64, enc *ckks.Encoder, logS int) (vec, float64) {
	u := append(vec(nil), e...)
	must(enc.FFT(u, logS))
	f := 0.
	for i, z := range u {
		f += w[i] * (real(z)*real(z) + imag(z)*imag(z))
		u[i] *= complex(w[i], 0)
	}
	must(enc.IFFT(u, logS))
	return u, f / float64(len(e))
}

func makePredictorGen(w []float64, lambda float64, enc *ckks.Encoder, logS int) predictor {
	S := len(w)
	h := make(vec, S)
	for j := range h {
		h[j] = complex(w[j]+lambda, 0)
	}
	must(enc.IFFT(h, logS))
	p := predictor{make(vec, S), make(vec, S), make([]float64, S)}
	c, tmp := p.coef, make(vec, S)
	c[0] = 1
	p.diag[0] = real(h[0])
	for j := 1; j < S; j++ {
		v := complex(0, 0)
		for k := 0; k < j; k++ {
			v += c[k] * h[j-k]
		}
		g := -v / complex(p.diag[j-1], 0)
		p.reflection[j] = g
		p.diag[j] = p.diag[j-1] * (1 - real(g*cmplx.Conj(g)))
		req(p.diag[j] > 0)
		tmp[0] = 1
		for k := 1; k <= j; k++ {
			tmp[k] = c[k] + g*cmplx.Conj(c[j-k])
		}
		tmp, c = c, tmp
	}
	p.coef = c
	return p
}

func power5Mod(k, mod int) int {
	v := 1
	for i := 0; i < k; i++ {
		v = (v * 5) % mod
	}
	return v
}

func shapeStageGen(cfg layoutCfg, m mat, stage int, sc complex128, enc *ckks.Encoder, lambda float64) mat {
	w := weightsGen(cfg, stage, 0)
	p := makePredictorGen(w, lambda, enc, cfg.logS)
	order := sortedKeys(m)
	targets := make([]vec, len(order))
	errors := make([]vec, len(order))
	for i, k := range order {
		v := make(vec, cfg.S)
		g := k * stage
		for r := range v {
			v[r] = m[k][(r-g+cfg.S)%cfg.S]
		}
		must(enc.IFFT(v, cfg.logS))
		for j := range v {
			v[j] *= sc
		}
		targets[i] = v
		errors[i] = make(vec, cfg.S)
	}
	c, tmp := p.coef, make(vec, cfg.S)
	for j := 0; j < cfg.S; j++ {
		t := cfg.S - 1 - j
		for i, u := range errors {
			z := targets[i][j] + u[j]
			res := complex(math.Round(real(z))-real(z), math.Round(imag(z))-imag(z))
			tail := u[j:]
			for a, y := range c[:t+1] {
				tail[a] += res * y
			}
		}
		if t > 0 {
			g := p.reflection[t]
			v := complex(p.diag[t-1]/p.diag[t], 0)
			tmp[0] = 1
			for k := 1; k < t; k++ {
				tmp[k] = v * (c[k] - g*cmplx.Conj(c[t-k]))
			}
			tmp, c = c, tmp
		}
	}
	out := mat{}
	for i, k := range order {
		v := targets[i]
		u := errors[i]
		for j, z := range v {
			s := z + u[j]
			r := complex(math.Round(real(s)), math.Round(imag(s)))
			req(cmplx.Abs(s-r) < 1e-4)
			v[j] = r / sc
		}
		z := make(vec, cfg.S)
		e := power5Mod(k*stage, 4*cfg.S)
		for j, y := range v {
			a := (j * e) % (4 * cfg.S)
			z[a%cfg.S] = y * []complex128{1, 1i, -1, -1i}[a/cfg.S]
		}
		must(enc.FFT(z, cfg.logS))
		out[k] = z
	}
	return out
}

func shapeDualCopy(cfg layoutCfg, ms stages, q ckks.Parameters, lambda float64) stages {
	enc := ckks.NewEncoder(q)
	return stages{
		shapeStageGen(cfg, ms[0], 0, complex(float64(q.Q()[15]), 0), enc, lambda),
		shapeStageGen(cfg, ms[1], 1, complex(float64(q.Q()[14]), 0), enc, lambda),
	}
}

// Encode two stages with configurable LogBSGSRatio per stage (e.g. [2, 2] for 8x8 -> 29 autos,
// or [2, 4] for 16x4 -> 33 autos, 15 decomps, 0 extra Galois keys!).
func encodeDualCopy(q ckks.Parameters, cfg layoutCfg, ms stages, logBSGS [2]int) tables {
	enc := ckks.NewEncoder(q)
	out := tables{}
	for i, m := range ms {
		u := lt.NewLinearTransformation(q, lt.Parameters{
			DiagonalsIndexList:        sortedKeys(m),
			LevelQ:                    15,
			LevelP:                    1,
			Scale:                     rlwe.NewScale(q.Q()[15-i]),
			LogDimensions:             ring.Dimensions{Cols: cfg.logS},
			LogBabyStepGiantStepRatio: logBSGS[i],
		})
		must(lt.Encode(enc, m, u))
		out[i] = u
	}
	return out
}

func decodeTables(q ckks.Parameters, cfg layoutCfg, t tables, ms stages, dumpPrefix string) stages {
	enc := ckks.NewEncoder(q)
	out := stages{mat{}, mat{}}
	for i, m := range t {
		hash := sha256.New()
		var writer io.Writer = hash
		if dumpPrefix != "" {
			f, err := os.Create(fmt.Sprintf("%s%d.bin", dumpPrefix, i))
			must(err)
			defer f.Close()
			writer = io.MultiWriter(f, hash)
		}
		isR := (m.LogDimensions.Cols < cfg.logS)
		for _, k := range sortedKeys(ms[i]) {
			pt := ckks.NewPlaintext(q, 15)
			pt.Scale = m.Scale
			pt.LogDimensions = m.LogDimensions
			a := m.Vec[k]
			q.RingQ().IMForm(a.Q, pt.Value)
			if dumpPrefix != "" {
				qp := q.RingQP()
				c := qp.NewPoly()
				r := qp.NewPoly()
				qp.AutomorphismNTT(a, q.GaloisElement(k/m.N1*m.N1), r)
				qp.INTT(r, c)
				qp.IMForm(c, c)
				qp.Reduce(c, c)
				mod := append(q.Q(), q.P()...)
				parts := append(c.Q.Coeffs, c.P.Coeffs...)
				stride := 1
				if isR {
					stride = 1 << (cfg.logS - m.LogDimensions.Cols)
					if cfg.n == 4096 && i == 0 {
						stride *= 2
					}
				}
				coeff := make([]int64, 1+q.N()/stride)
				coeff[0] = int64(k)
				for j, x := range c.Q.Coeffs[5] {
					z := int64(x)
					if x > mod[5]/2 {
						z -= int64(mod[5])
					}
					if j%stride == 0 {
						coeff[1+j/stride] = z
					} else {
						req(z == 0)
					}
					for l, pr := range parts {
						y := z % int64(mod[l])
						if y < 0 {
							y += int64(mod[l])
						}
						req(uint64(y) == pr[j])
					}
				}
				must(binary.Write(writer, binary.LittleEndian, coeff))
			}
			w := make(vec, 1<<m.LogDimensions.Cols)
			must(enc.Decode(pt, w))
			v := make(vec, cfg.S)
			g := k / m.N1 * m.N1
			for j := range v {
				v[j] = w[(j+g)%len(w)]
			}
			out[i][k] = v
		}
	}
	return out
}

func applyMat(m mat, x vec, S int) vec {
	y := make(vec, S)
	for _, r := range sortedKeys(m) {
		v := m[r]
		lv := len(v)
		for i := range y {
			y[i] += v[i%lv] * x[(i+r)%S]
		}
	}
	return y
}

func applyChain(m stages, x vec, cfg layoutCfg, fold bool) vec {
	a := applyMat(m[0], x, cfg.S)
	z := applyMat(m[1], a, cfg.S)
	if fold {
		z2 := make(vec, cfg.S)
		for r := 0; r < cfg.S; r++ {
			z2[r] = z[r] + z[(r+cfg.d)%cfg.S]
		}
		z = z2
	}
	y := make(vec, cfg.S)
	for r := range y {
		y[r] = complex(2*(real(z[r])+imag(z[(r+cfg.n)%cfg.S])), 0)
	}
	return y
}

func diffVec(a, b vec) (float64, float64) {
	ss, mx := 0., 0.
	req(len(a) == len(b))
	for i, x := range a {
		v := cmplx.Abs(x - b[i])
		if v > mx {
			mx = v
		}
		ss += v * v
	}
	return math.Sqrt(ss / float64(len(a))), mx
}

func decodeAllSlots(dec *rlwe.Decryptor, enc *ckks.Encoder, ct *rlwe.Ciphertext, logS int) vec {
	pt := dec.DecryptNew(ct)
	pt.LogDimensions.Cols = logS
	v := make(vec, 1<<logS)
	must(enc.Decode(pt, v))
	return v
}

func applyTailC(e *bt.Evaluator, z *rlwe.Ciphertext, d int) *rlwe.Ciphertext {
	tmp, err := e.RotateNew(z, d)
	must(err)
	must(e.Add(z, tmp, z))
	return z
}

func applyTailT(e *bt.Evaluator, z *rlwe.Ciphertext, n int) *rlwe.Ciphertext {
	v, err := e.ConjugateNew(z)
	must(err)
	tmp, err := e.SubNew(z, v)
	must(err)
	must(e.Mul(tmp, -1i, tmp))
	must(e.Add(v, z, v))
	must(e.Rotate(tmp, n, tmp))
	must(e.Add(v, tmp, v))
	return v
}

// Evaluate dual-copy W with either lateT (C+T BEFORE second Rescale) or earlyT (Rescale BEFORE C+T).
func evalDualCopyCtS(e *bt.Evaluator, x *rlwe.Ciphertext, ms tables, cfg layoutCfg, lateT bool) *rlwe.Ciphertext {
	// Stage 0
	must(e.DFTEvaluator.LTEvaluator.Evaluate(x, cl.LinearTransformation(ms[0]), x))
	must(e.Rescale(x, x))
	// Stage 1
	must(e.DFTEvaluator.LTEvaluator.Evaluate(x, cl.LinearTransformation(ms[1]), x))
	if lateT {
		x = applyTailC(e, x, cfg.d)
		x = applyTailT(e, x, cfg.n)
		must(e.Rescale(x, x))
	} else {
		must(e.Rescale(x, x))
		x = applyTailC(e, x, cfg.d)
		x = applyTailT(e, x, cfg.n)
	}
	return x
}

// Evaluate stock R1 matrices with lateT (T BEFORE second Rescale) to isolate rescale-order effect!
func evalR1LateTCtS(e *bt.Evaluator, x *rlwe.Ciphertext, cfg layoutCfg) *rlwe.Ciphertext {
	orig := e.C2SDFTMatrix.Matrices
	// Stage 0
	must(e.DFTEvaluator.LTEvaluator.Evaluate(x, orig[0], x))
	must(e.Rescale(x, x))
	// Stage 1
	must(e.DFTEvaluator.LTEvaluator.Evaluate(x, orig[1], x))
	// Apply T BEFORE second Rescale!
	x = applyTailT(e, x, cfg.n)
	must(e.Rescale(x, x))
	return x
}

func partialExpand(p ckks.Parameters, ev *ckks.Evaluator, root *rlwe.Ciphertext, logInput, logCap int, shifts []ring.Poly) []rlwe.Ciphertext {
	steps := p.LogMaxSlots() - logInput
	skip := p.LogMaxSlots() - logCap
	req(root.IsNTT && root.Degree() == 1 && skip >= 0 && steps > skip && logInput >= 1)
	rq := p.RingQ().AtLevel(root.Level())
	denom := big.NewInt(1 << steps)
	inv := new(big.Int).ModInverse(denom, rq.ModulusAtLevel[root.Level()])
	a := root.CopyNew()
	for k := 0; k < 2; k++ {
		rq.MulScalarBigint(a.Value[k], inv, a.Value[k])
	}
	curr := []*rlwe.Ciphertext{a}
	tmp := a.CopyNew()
	for i := 0; i < steps; i++ {
		gal := p.GaloisElement(1 << (p.LogMaxSlots() - 1 - i))
		next := make([]*rlwe.Ciphertext, 0, len(curr)*2)
		for _, u := range curr {
			must(ev.Automorphism(u, gal, tmp))
			next = append(next, u)
			if i >= skip {
				odd := u.CopyNew()
				for k := 0; k < 2; k++ {
					rq.Sub(u.Value[k], tmp.Value[k], odd.Value[k])
					rq.MulCoeffsMontgomery(odd.Value[k], shifts[i], odd.Value[k])
				}
				next = append(next, odd)
			}
			for k := 0; k < 2; k++ {
				rq.Add(u.Value[k], tmp.Value[k], u.Value[k])
			}
		}
		curr = next
	}
	out := make([]rlwe.Ciphertext, len(curr))
	for j, c := range curr {
		c.LogDimensions.Cols = logInput
		out[j] = *c
	}
	return out
}

func tableBytes(t tables) int64 {
	var total int64
	for _, m := range t {
		for _, p := range m.Vec {
			for _, c := range p.Q.Coeffs {
				total += int64(len(c)) * 8
			}
			for _, c := range p.P.Coeffs {
				total += int64(len(c)) * 8
			}
		}
	}
	return total
}

func buildKeySetForArm(p ckks.Parameters, bp bt.Parameters, sk *rlwe.SecretKey, cand *tables, cfg layoutCfg) (*bt.EvaluationKeys, *rlwe.SecretKey, int, int, int64) {
	q := bp.BootstrappingParameters
	stock, skQ, e := bp.GenEvaluationKeys(sk)
	must(e)
	kg := rlwe.NewKeyGenerator(q)
	cache := map[string]*rlwe.GaloisKey{}
	for id, k := range stock.GaloisKeys {
		cache[fmt.Sprintf("%d/%d", id, q.MaxLevel())] = k
	}
	rel := bp.Mod1ParametersLiteral.LevelQ
	rlk := kg.GenRelinearizationKeyNew(skQ, rlwe.EvaluationKeyParameters{LevelQ: &rel})
	high := map[uint64]bool{q.GaloisElementForComplexConjugation(): true}
	for _, id := range rlwe.GaloisElementsForTrace(q, bp.LogMaxSlots()) {
		high[id] = true
	}
	if cand == nil {
		for _, id := range bp.CoeffsToSlotsParameters.GaloisElements(q) {
			high[id] = true
		}
	} else {
		high[q.GaloisElement(cfg.n)] = true
		high[q.GaloisElement(cfg.d)] = true
		for _, m := range *cand {
			_, gi, ba := m.BSGSIndex()
			for _, j := range append(gi, ba...) {
				if j != 0 {
					high[q.GaloisElement(j)] = true
				}
			}
		}
	}
	allIDs := map[uint64]bool{}
	for id := range high {
		allIDs[id] = true
	}
	for _, id := range bp.SlotsToCoeffsParameters.GaloisElements(q) {
		allIDs[id] = true
	}
	ks := *stock
	ks.MemEvaluationKeySet = rlwe.NewMemEvaluationKeySet(rlk)
	for id := range allIDs {
		lev := q.MaxLevel()
		if !high[id] {
			lev = bp.SlotsToCoeffsParameters.LevelQ
		}
		k := cache[fmt.Sprintf("%d/%d", id, lev)]
		if k == nil {
			k = kg.GenGaloisKeyNew(id, skQ, rlwe.EvaluationKeyParameters{LevelQ: &lev})
		}
		ks.GaloisKeys[id] = k
	}
	return &ks, skQ, len(high), len(ks.GaloisKeys), int64(ks.BinarySize())
}
