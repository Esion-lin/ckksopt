package main

import "math"
import "os"
import "github.com/tuneinsight/lattigo/v6/schemes/ckks"

var revised = os.Getenv("VARIANT") == "norm"

func gain(u int) (float64, float64) {
	l := u % 64
	x, y := 0., 0.
	if u < n {
		x = math.Sqrt(math.Sqrt(float64(l+1) / 64))
	}
	if u >= 64 {
		y = math.Sqrt(math.Sqrt(float64(63-l) / 64))
	}
	if variant == "33" || variant == "34" || variant == "35" {
		if x*y != 0 {
			x = math.Sqrt(1 / math.Sqrt2)
			y = x
		} else if x > 0 {
			x = 1
		} else if y > 0 {
			y = 1
		}
	}
	return x, y
}
func weightsAt(l, k, r int) float64 {
	u := (r + k*l) % d
	if u >= n+63 {
		return 0
	}
	if revised {
		x, y := gain(u)
		if x*y == 0 {
			if (r+k*l)%full >= d {
				return 0
			}
			return x*x + y*y
		}
		return (x*x + y*y) / 2
	}
	if l == 1 {
		return 1
	}
	return float64(min(64, u+1, n+63-u)) / 128
}
func weights(l, k int) []float64 {
	w := make([]float64, full)
	for r := range w {
		w[r] = weightsAt(l, k, r)
	}
	return w
}
func energy(e vec, w []float64, enc *ckks.Encoder) (vec, float64) {
	u := append(vec(nil), e...)
	must(enc.FFT(u, 14))
	f := 0.
	for i, z := range u {
		f += w[i] * (real(z)*real(z) + imag(z)*imag(z))
		u[i] *= complex(w[i], 0)
	}
	must(enc.IFFT(u, 14))
	return u, f / full
}

var chosen = [2]mat{mat{}, mat{}}

func improve(ms stages, q ckks.Parameters) stages {
	if variant != "31" {
		return halfShape(ms, q)
	}
	enc := ckks.NewEncoder(q)
	var t stages
	for l := 0; l < 2; l++ {
		t[l] = shape(ms[l], l, complex(float64(q.Q()[15-l]), 0), enc, 1e-4, 0)
	}
	return t
}
