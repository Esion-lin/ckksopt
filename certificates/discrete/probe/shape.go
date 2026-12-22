package main

import (
	"fmt"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
	"math"
	"math/cmplx"
)

// Low-degree polynomial with first coefficient 1 and least weighted power.
type predictor struct {
	coef, reflection vec
	diag             []float64
}

func makePredictor(w []float64, lambda float64, enc *ckks.Encoder) predictor {
	h := make(vec, full)
	for j := range h {
		h[j] = complex(w[j]+lambda, 0)
	}
	must(enc.IFFT(h, 14))
	p := predictor{make(vec, full), make(vec, full), make([]float64, full)}
	c, tmp := p.coef, make(vec, full)
	c[0] = 1
	p.diag[0] = real(h[0])
	mean := p.diag[0]
	for j := 1; j < full; j++ {
		v := complex(0, 0)
		for k := 0; k < j; k++ {
			v += c[k] * h[j-k]
		}
		g := -v / complex(p.diag[j-1], 0)
		p.reflection[j] = g
		p.diag[j] = p.diag[j-1] * (1 - real(g*cmplx.Conj(g)))
		req(p.diag[j] > 0)
		mean += p.diag[j]
		tmp[0] = 1
		for k := 1; k <= j; k++ {
			tmp[k] = c[k] + g*cmplx.Conj(c[j-k])
		}
		tmp, c = c, tmp
	}
	p.coef = c
	u, en := energy(c, w, enc)
	err := 0.
	for i := 1; i < full; i++ {
		err = math.Max(err, cmplx.Abs(u[i]+complex(lambda, 0)*c[i]))
	}
	req(err < 1e-8)
	fmt.Printf("predictor lambda=%g mean=%.9g partial=%v last_mask_energy=%g orthogonality=%.4g\n", lambda, mean/full, []float64{p.diag[0], p.diag[n], p.diag[2*n], p.diag[3*n], p.diag[full-1]}, en, err)
	return p
}

// Coordinate k is fixed permanently after step k. All columns use the same recursion.
func shape(m mat, l int, sc complex128, enc *ckks.Encoder, lambda float64, offset int) mat {
	w := weights(l, 0)
	p := makePredictor(w, lambda, enc)
	order := keys(m)
	targets := make([]vec, len(order))
	errors := make([]vec, len(order))
	for i, k := range order {
		v := make(vec, full)
		g := k * l
		for r := range v {
			v[r] = m[k][(r-g+full)%full]
			req(w[r] == weightsAt(l, k, (r-g+full)%full))
		}
		must(enc.IFFT(v, 14))
		for j := range v {
			v[j] *= sc
		}
		targets[i] = shift(v, -offset)
		errors[i] = make(vec, full)
	}
	c, tmp := p.coef, make(vec, full)
	expected := 0.
	for j := 0; j < full; j++ {
		t := full - 1 - j
		for i, u := range errors {
			z := targets[i][j] + u[j]
			res := complex(math.Round(real(z))-real(z), math.Round(imag(z))-imag(z))
			expected += p.diag[t] * real(res*cmplx.Conj(res))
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
	after, norm, peak, leak, active := 0., 0., 0., 0., 0.
	for i, k := range order {
		v := targets[i]
		u := errors[i]
		for j, z := range v {
			s := z + u[j]
			r := complex(math.Round(real(s)), math.Round(imag(s)))
			req(cmplx.Abs(s-r) < 1e-5)
			u[j] = r - z
			norm += real(u[j] * cmplx.Conj(u[j]))
			peak = math.Max(peak, cmplx.Abs(u[j]))
			v[j] = r / sc
		}
		_, cost := energy(u, w, enc)
		after += cost
		// Undo R_{-k} as a signed coefficient permutation.
		z := make(vec, full)
		e := int(power5(k * l))
		for j, y := range shift(v, offset) {
			a := (j * e) % (4 * full)
			z[a%full] = y * []complex128{1, 1i, -1, -1i}[a/full]
		}
		chosen[l][k] = append(vec(nil), z...)
		must(enc.FFT(z, 14))
		for r, y := range z {
			err := cmplx.Abs(y - m[k][r])
			leak = math.Max(leak, err)
			if weightsAt(l, k, r) > 0 {
				active = math.Max(active, err)
			}
		}
		out[k] = z
	}
	fmt.Printf("shaping stage=%d energy=%.10g predicted=%.10g total=%.10g norm=%.10g peak=%.10g max_delta=%.12g active_max=%.12g\n", l, after, expected, after+lambda*norm, norm, peak, leak, active)
	req(math.Abs(expected-(after+lambda*norm)) < expected*1e-6)
	return out
}
func power5(k int) int {
	v := 1
	for ; k > 0; k-- {
		v = v * 5 % (4 * full)
	}
	return v
}
func shift(v vec, m int) vec {
	z := make(vec, full)
	for j, y := range v {
		a := (j + m + 4*full) % (4 * full)
		z[a%full] = y * []complex128{1, 1i, -1, -1i}[a/full]
	}
	return z
}
