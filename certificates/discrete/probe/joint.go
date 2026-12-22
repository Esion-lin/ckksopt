package main

import (
	"fmt"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
	"math"
	"math/cmplx"
)

func pairRows(raw mat, k, u int) [2]complex128 {
	x, y := raw[k][u], raw[k][u+d]
	return [2]complex128{(x + y) / math.Sqrt2, (x - y) / math.Sqrt2}
}
func square(z complex128) float64 { return real(z)*real(z) + imag(z)*imag(z) }

// For each read address, project the composition error onto the actual two rows.
// All divisions below are on public constants before encoding.
func retarget(original stages, a mat) mat {
	out := mat{}
	for k := 0; k < 64; k++ {
		out[k] = make(vec, full)
	}
	var before, after, largest float64
	for u := 0; u < n+63; u++ {
		var rows, err [64][2]complex128
		var g00, g11 float64
		var g01 complex128
		for j := 0; j < 64; j++ {
			rows[j] = pairRows(a, 64*j, u)
			ref := pairRows(original[0], 64*j, u)
			for t := 0; t < 2; t++ {
				err[j][t] = ref[t] - rows[j][t]
			}
			g00 += square(rows[j][0])
			g11 += square(rows[j][1])
			g01 += rows[j][0] * cmplx.Conj(rows[j][1])
		}
		s, t := gain(u)
		for k := 0; k < 64; k++ {
			r := u - k
			if r < 0 || r >= n {
				continue
			}
			b := pairRows(original[1], k, r)
			var h0, h1 complex128
			var e [64]complex128
			for j := 0; j < 64; j++ {
				e[j] = err[j][0]*b[0] + err[j][1]*b[1]
				h0 += e[j] * cmplx.Conj(rows[j][0])
				h1 += e[j] * cmplx.Conj(rows[j][1])
				before += square(e[j])
			}
			var x, y complex128
			if s*t == 0 {
				if s != 0 {
					x = h0 / complex(g00, 0)
				} else {
					y = h1 / complex(g11, 0)
				}
			} else {
				det := complex(g00*g11-square(g01), 0)
				req(real(det) > 1e-8)
				x = (h0*complex(g11, 0) - h1*cmplx.Conj(g01)) / det
				y = (h1*complex(g00, 0) - h0*g01) / det
			}
			largest = math.Max(largest, math.Max(cmplx.Abs(x), cmplx.Abs(y)))
			for j := 0; j < 64; j++ {
				after += square(e[j] - x*rows[j][0] - y*rows[j][1])
			}
			out[k][r] = original[1][k][r] + (x+y)/math.Sqrt2
			out[k][r+d] = original[1][k][r+d] + (x-y)/math.Sqrt2
		}
	}
	req(after <= before)
	fmt.Printf("continuous local model before=%.12g after=%.12g ratio=%.10g correction=%.12g\n", before, after, math.Sqrt(after/before), largest)
	return out
}
func passA(planes []vec, q ckks.Parameters, enc *ckks.Encoder) mat {
	a := mat{}
	for j := 0; j < 64; j++ {
		v := append(vec(nil), planes[j]...)
		for k, z := range v {
			v[k] = complex(math.Round(real(z)), math.Round(imag(z))) / complex(float64(q.Q()[15]), 0)
		}
		must(enc.FFT(v, 14))
		a[64*j] = v
	}
	return a
}
