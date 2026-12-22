package main

import (
	"crypto/sha256"
	"encoding/binary"
	"fmt"
	bt "github.com/tuneinsight/lattigo/v6/circuits/ckks/bootstrapping"
	"github.com/tuneinsight/lattigo/v6/circuits/ckks/dft"
	lt "github.com/tuneinsight/lattigo/v6/circuits/common/lintrans"
	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/ring"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
	"io"
	"math"

	"math/cmplx"
	"math/rand"
	"os"
)

type stages = [2]mat
type tables = [2]lt.LinearTransformation

func newStages(ms stages) stages {
	out := stages{mat{}, mat{}}
	h := complex(1/math.Sqrt2, 0)
	for k := 0; k < 64; k++ {
		a, b := make(vec, full), make(vec, full)
		for u := 0; u < n+63; u++ {
			x := ms[0][64*k][u%n]
			y := ms[0][64*((k+1)%64)][(u+n-64)%n]
			l, r := gain(u)
			x *= complex(l, 0)
			y *= complex(r, 0)
			if l*r == 0 {
				a[u] = x + y
			} else {
				a[u], a[d+u] = h*(x+y), h*(x-y)
			}
		}
		out[0][64*k] = a
		out[1][k] = b
	}
	for k := 64; k < 72; k++ {
		out[1][k] = make(vec, full)
	}
	for r := 0; r < n; r++ {
		put := func(k, i int, g complex128) {
			x, y := gain(r + k)
			b := out[1][k]
			value := []float64{x, y}[i]
			req(value > 0 && b[r] == 0)
			g /= complex(value, 0)
			if x*y == 0 {
				b[r] = g
				return
			}
			b[r] = g * h
			if i == 0 {
				b[d+r] = b[r]
			} else {
				b[d+r] = -b[r]
			}
		}
		for k := 0; k < 64; k++ {
			if r%64+k >= 64 {
				put(k, 1, ms[1][n+k-64][r])
				continue
			}
			g := ms[1][k][r]
			if k < 8 && r%64+k < 63 {
				w := share(r%64 + k)
				if w < 16 {
					put(k, 0, g*complex(float64(16-w)/16, 0))
				}
				put(64+k, 1, g*complex(float64(w)/16, 0))
			} else {
				put(k, 0, g)
			}
		}
	}
	return out
}
func encode(q ckks.Parameters, ms stages) tables {
	enc := ckks.NewEncoder(q)
	out := tables{}
	for i, m := range ms {
		if m == nil {
			continue
		}
		u := lt.NewLinearTransformation(q, lt.Parameters{DiagonalsIndexList: keys(m), LevelQ: 15, LevelP: 1, Scale: rlwe.NewScale(q.Q()[15-i]), LogDimensions: ring.Dimensions{Cols: 14}, LogBabyStepGiantStepRatio: 2})
		must(lt.Encode(enc, m, u))
		_, g, b := u.BSGSIndex()
		fmt.Printf("stage %d scale=%s step=%d giant=%v baby=%v\n", i, u.Scale.Value.Text('g', 40), u.N1, g, b)
		req(len(g) == []int{8, 5}[i] && len(b) == []int{8, 16}[i])
		out[i] = u
	}
	return out
}

// Decode the actual BSGS table and undo pre-rotation. Check integer Q/P lifts if requested.
func decoded(q ckks.Parameters, t tables, ms stages, strict bool) stages {
	enc := ckks.NewEncoder(q)
	out := stages{mat{}, mat{}}
	for i, m := range t {
		if ms[i] == nil {
			continue
		}
		row := make([]float64, full)
		hash := sha256.New()
		var writer io.Writer = hash
		tag := "R"
		if m.LogDimensions.Cols == 14 {
			tag = "W"
		}
		if os.Getenv("MODE") == "cert" {
			f, err := os.Create(fmt.Sprintf("%s/%s%d.bin", folder(tag), tag, i))
			must(err)
			defer f.Close()
			writer = io.MultiWriter(f, hash)
		}
		peak := 0.
		checked := 0
		for _, k := range keys(ms[i]) {
			pt := ckks.NewPlaintext(q, 15)
			pt.Scale = m.Scale
			pt.LogDimensions = m.LogDimensions
			a := m.Vec[k]
			q.RingQ().IMForm(a.Q, pt.Value)
			if strict {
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
				if tag == "R" {
					stride = 4 >> i
				}
				coeff := make([]int64, 1+q.N()/stride)
				coeff[0] = int64(k)
				for j, x := range c.Q.Coeffs[5] {
					z := int64(x)
					if x > mod[5]/2 {
						z -= int64(mod[5])
					}
					if m.LogDimensions.Cols == 14 && len(chosen[i]) != 0 {
						u := chosen[i][k][j%full]
						y := real(u)
						if j >= full {
							y = imag(u)
						}
						req(int64(math.Round(y*m.Scale.Float64())) == z)
					}
					if j%stride == 0 {
						coeff[1+j/stride] = z
					} else {
						req(z == 0)
					}
					req(z < 1<<49 && z > -(1<<49))
					for l, r := range parts {
						y := z % int64(mod[l])
						if y < 0 {
							y += int64(mod[l])
						}
						req(uint64(y) == r[j])
						checked++
					}
				}
				must(binary.Write(writer, binary.LittleEndian, coeff))
			}
			w := make(vec, 1<<m.LogDimensions.Cols)
			must(enc.Decode(pt, w))
			v := make(vec, full)
			g := k / m.N1 * m.N1
			for j := range v {
				v[j] = w[(j+g)%len(w)]
				row[j] += cmplx.Abs(v[j] - ms[i][k][j%len(ms[i][k])])
				peak = math.Max(peak, row[j])
			}
			out[i][k] = v
		}
		if strict {
			fmt.Printf("integers tag=%s stage=%d sha256=%x dir=%s\n", tag, i, hash.Sum(nil), folder(tag))
		}
		req(peak < 1e-8)
		fmt.Printf("decode stage=%d diagonals=%d checked_words=%d max_row_l1=%.12g\n", i, len(m.Vec), checked, peak)
	}
	return out
}
func apply(m mat, x vec) vec {
	y := make(vec, full)
	for _, r := range keys(m) {
		v := m[r]
		for i := range y {
			y[i] += v[i%len(v)] * x[(i+r)%full]
		}
	}
	return y
}
func chain(m stages, x vec, shift bool) vec {
	a := apply(m[0], x)
	z := apply(m[1], a)
	if shift {
		for r := 0; r < d; r++ {
			v := z[r] + z[r+d]
			z[r] = v
			z[r+d] = v
		}
	}
	y := make(vec, full)
	for r := range y {
		y[r] = complex(2*(real(z[r])+imag(z[(r+n)%full])), 0)
	}
	return y
}
func diff(a, b vec) (float64, float64) {
	ss, m := 0., 0.
	req(len(a) == len(b))
	for i, x := range a {
		v := cmplx.Abs(x - b[i])
		m = math.Max(m, v)
		ss += v * v
	}
	return math.Sqrt(ss / float64(len(a))), m
}
func experiment(p ckks.Parameters, bp bt.Parameters, lit dft.MatrixLiteral, ms stages) {
	q := bp.BootstrappingParameters
	rng := rand.New(rand.NewSource(2501))
	x := make(vec, full)
	for i := 0; i < full; i++ {
		if i < n {
			x[i] = complex(30000*rng.NormFloat64(), 30000*rng.NormFloat64())
		} else {
			x[i] = x[i%n]
		}
	}
	ref := chain(ms, x, false)
	orig, e := dft.NewMatrixFromLiteral(q, lit, ckks.NewEncoder(q))
	must(e)
	ot := tables{lt.LinearTransformation(orig.Matrices[0]), lt.LinearTransformation(orig.Matrices[1])}
	r := decoded(q, ot, ms, true)
	cert := os.Getenv("MODE") == "cert"
	if cert {
		witness(q, ot, false)
	}
	s, m := diff(chain(r, x, false), ref)
	fmt.Printf("R1 encoded rms %.12g max %.12g\n", s, m)

	if revised {
		dir += "/revision"
		fmt.Print("routing")
		for l := 0; l < 63; l++ {
			fmt.Printf(" %d", share(l))
		}
		fmt.Println()
	}
	a := newStages(ms)
	b0 := improve(a, q)
	tt := encode(q, b0)
	b := decoded(q, tt, a, true)
	if cert {
		witness(q, tt, true)
	}
	z, mx := diff(chain(a, x, true), ref)
	req(mx < 1e-11)
	fmt.Printf("ideal %.12g %.12g\n", z, mx)
	for i, c := range []stages{{b[0], a[1]}, {a[0], b[1]}, b} {
		z, m := diff(chain(c, x, true), ref)
		fmt.Printf("encoded %d %.12g %.12g ratio %.7f\n", i, z, m, z/s)
	}
	for _, v := range []complex128{1, 1i} {
		for i := range x {
			x[i] = v
		}
		w := chain(ms, x, false)
		u, m := diff(chain(r, x, false), w)
		v1, m1 := diff(chain(b, x, true), w)
		fmt.Printf("constant %v R1 %.12g %.12g candidate %.12g %.12g ratio %.7f\n", v, u, m, v1, m1, v1/u)
	}
}

var dir = "."

func folder(tag string) string {
	if tag == "W" {
		return dir
	}
	return "."
}
