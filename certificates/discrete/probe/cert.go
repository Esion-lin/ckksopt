package main

import (
	"bufio"
	"fmt"
	"github.com/tuneinsight/lattigo/v6/ring"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
	"math/big"
	"os"
)

// No encryption. Compute the integer numerator for the decoded table composition on both components of the constant and mode one.
func witness(q ckks.Parameters, t tables, shift bool) {
	R := q.RingQ().AtLevel(5)
	req(R.ModulusAtLevel[5].BitLen() > 145)
	auto := func(a ring.Poly, g uint64) ring.Poly { b := R.NewPoly(); R.AutomorphismNTT(a, g, b); return b }
	rot := func(a ring.Poly, k int) ring.Poly { return auto(a, q.GaloisElement(k)) }
	add := func(a, b ring.Poly) ring.Poly { c := R.NewPoly(); R.Add(a, b, c); return c }
	unit := func(a ring.Poly) ring.Poly {
		c := R.NewPoly()
		R.INTT(a, c)
		v := R.NewPoly()
		R.MultByMonomial(c, full, v)
		R.NTT(v, v)
		return v
	}
	mul := func(a ring.Poly, l int) ring.Poly {
		b := R.NewPoly()
		for k, v := range t[l].Vec {
			p := rot(v.Q, k/t[l].N1*t[l].N1)
			R.MulCoeffsMontgomeryThenAdd(p, rot(a, k), b)
		}
		return b
	}
	for _, mode := range []int{0, 1} {
		a := R.NewPoly()
		for _, limb := range a.Coeffs {
			limb[4*mode] = 1
		}
		R.NTT(a, a)
		y := mul(a, 0)
		for j := 0; j < 2; j++ {
			h := y
			if j != 0 {
				h = unit(y)
			}
			z := mul(h, 1)
			if shift {
				z = add(z, rot(z, d))
			}
			c := auto(z, q.GaloisElementForComplexConjugation())
			v := R.NewPoly()
			R.Sub(c, z, v)
			out := add(add(c, z), rot(unit(v), n))
			R.INTT(out, out)
			R.Reduce(out, out)
			a := make([]*big.Int, q.N())
			for i := range a {
				a[i] = new(big.Int)
			}
			R.PolyToBigintCentered(out, 1, a)
			tag := map[bool]string{true: "W", false: "R"}[shift]
			name := fmt.Sprintf("%s/m%d_%s%d.txt", folder(tag), mode, tag, j)
			f, e := os.Create(name)
			must(e)
			w := bufio.NewWriter(f)
			peak := 0
			for i, x := range a {
				req(i%2 == 0 || x.Sign() == 0)
				if i > 0 {
					req(x.Cmp(new(big.Int).Neg(a[q.N()-i])) == 0)
				}
				if x.BitLen() > peak {
					peak = x.BitLen()
				}
				if i%2 == 0 && i < full {
					fmt.Fprintln(w, x)
				}
			}
			must(w.Flush())
			must(f.Close())
			fmt.Printf("witness file=%s CRTbits=%d maxbits=%d real=true d_period=true\n", name, R.ModulusAtLevel[5].BitLen(), peak)
		}
	}
}
