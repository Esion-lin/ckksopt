package main

import (
	"fmt"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
	"math"
	"math/cmplx"
	"os"
	"strconv"
)

// In read coordinates, the parity-p coefficients form a polynomial in X^2.
// Predictor for its d independent Gaussian integers.
func halfPredict(w []float64, lam float64, enc *ckks.Encoder) predictor {
	h := make(vec, d)
	for j := range h {
		h[j] = complex(w[j]+lam, 0)
	}
	must(enc.IFFT(h, 13))
	p := predictor{make(vec, d), make(vec, d), make([]float64, d)}
	c, tmp := p.coef, make(vec, d)
	c[0] = 1
	p.diag[0] = real(h[0])
	sum := p.diag[0]
	for j := 1; j < d; j++ {
		var v complex128
		for k := 0; k < j; k++ {
			v += c[k] * h[j-k]
		}
		g := -v / complex(p.diag[j-1], 0)
		p.reflection[j] = g
		p.diag[j] = p.diag[j-1] * (1 - real(g*cmplx.Conj(g)))
		req(p.diag[j] > 0)
		sum += p.diag[j]
		tmp[0] = 1
		for k := 1; k <= j; k++ {
			tmp[k] = c[k] + g*cmplx.Conj(c[j-k])
		}
		tmp, c = c, tmp
	}
	p.coef = c
	fmt.Printf("parity lambda=%.6g mean=%.9g\n", lam, sum/d)
	return p
}

func halfSolve(p predictor, lines []vec, parity int) {
	c, tmp := append(vec(nil), p.coef...), make(vec, d)
	for j := 0; j < d; j++ {
		t := d - 1 - j
		for _, v := range lines {
			k := 2*j + parity
			z := v[k]
			diff := complex(math.Round(real(z))-real(z), math.Round(imag(z))-imag(z))
			for a, y := range c[:t+1] {
				v[k+2*a] += diff * y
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
}
func halfWeights(p int) []float64 {
	w := make([]float64, d)
	for u := 0; u < n+63; u++ {
		a, b := gain(u)
		if p == 1 {
			a = b
		}
		w[u] = a * a
	}
	return w
}
func halfShape(ms stages, q ckks.Parameters) stages {
	enc := ckks.NewEncoder(q)
	var planes []vec
	tags := [2][]int{keys(ms[0]), keys(ms[1])}
	for l := 0; l < 2; l++ {
		sc := complex(float64(q.Q()[15-l]), 0)
		for _, k := range tags[l] {
			v := make(vec, full)
			for r := range v {
				v[r] = ms[l][k][(r-k*l+full)%full]
			}
			must(enc.IFFT(v, 14))
			for j := range v {
				v[j] *= sc
			}
			planes = append(planes, v)
		}
	}
	var pred [2]predictor
	for p := 0; p < 2; p++ {
		pred[p] = halfPredict(halfWeights(p), 1e-4, enc)
		halfSolve(pred[p], planes[:64], p)
	}
	if variant == "34" || variant == "35" {
		b := retarget(ms, passA(planes, q, enc))
		for k := 0; k < 64; k++ {
			v := planes[64+k]
			for r := range v {
				v[r] = b[k][(r-k+full)%full]
			}
			must(enc.IFFT(v, 14))
			for j := range v {
				v[j] *= complex(float64(q.Q()[14]), 0)
			}
		}
	}
	offset := 0
	if variant == "35" {
		var err error
		offset, err = strconv.Atoi(os.Getenv("OFFSET"))
		must(err)
		req(offset >= 0 && offset < full && offset%2 == 0)
		fmt.Println("B feedback starts at", offset)
		for i := 64; i < 128; i++ {
			planes[i] = shift(planes[i], -offset)
		}
	}
	for p := 0; p < 2; p++ {
		halfSolve(pred[p], planes[64:], p)
	}
	if offset != 0 {
		for i := 64; i < 128; i++ {
			planes[i] = shift(planes[i], offset)
		}
	}
	out := stages{mat{}, mat{}}
	for l := 0; l < 2; l++ {
		sc := complex(float64(q.Q()[15-l]), 0)
		peak := 0.
		for _, k := range tags[l] {
			v := planes[0]
			planes = planes[1:]
			z := make(vec, full)
			e := int(power5(k * l))
			for j, t := range v {
				u := complex(math.Round(real(t)), math.Round(imag(t)))
				req(cmplx.Abs(t-u) < 1e-5)
				a := j * e % (4 * full)
				z[a%full] = u / sc * []complex128{1, 1i, -1, -1i}[a/full]
			}
			chosen[l][k] = append(vec(nil), z...)
			must(enc.FFT(z, 14))
			for j, a := range z {
				peak = math.Max(peak, cmplx.Abs(a-ms[l][k][j]))
			}
			out[l][k] = z
		}
		fmt.Printf("layer %d max discrepancy %.9g\n", l, peak)
	}
	return out
}
