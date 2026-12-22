package main

import "math"
import "os"
import "github.com/tuneinsight/lattigo/v6/schemes/ckks"

var revised = os.Getenv("VARIANT") == "route"

func share(l int) int {
	if !revised || l == 63 {
		return 8
	}
	a, b := math.Sqrt(float64(max(l-7, 0))), math.Sqrt(float64(63-l))
	return int(math.Round(16 * b / (a + b)))
}

func gain(u int) (float64, float64) {
	l := u % 64
	t := min(l+1, 8)
	if l == 63 {
		t = 0
	}
	x, y := 0., 0.
	w := share(l)
	if u < n {
		x = math.Sqrt(math.Sqrt(float64(256*(l+1-t)+t*(16-w)*(16-w)) / 16384))
	}
	if u >= 64 {
		y = math.Sqrt(math.Sqrt(float64(256*(63-l)+t*w*w) / 16384))
	}
	return x, y
}
func weightsAt(l, k, r int) float64 {
	u := (r + k*l) % d
	if u >= n+63 {
		return 0
	}
	x, y := gain(u)
	if x*y == 0 {
		if (r+k*l)%full >= d {
			return 0
		}
		return x*x + y*y
	}
	return (x*x + y*y) / 2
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
	enc := ckks.NewEncoder(q)
	var t stages
	for l := 0; l < 2; l++ {
		t[l] = shape(ms[l], l, complex(float64(q.Q()[15-l]), 0), enc, 1e-4, 0)
	}
	return t
}
