package main

import (
	"math"
	"math/cmplx"
	"os"
)

var variant = os.Getenv("V")

func phaseAt(u, i int) complex128 {
	if variant == "33" || variant == "34" || variant == "35" {
		return cmplx.Rect(1, 2*math.Pi*float64((u*u+3*u+7*i*u+17*i)%257)/257)
	}
	// A pair of address-dependent fourth roots, inverse on the second table
	if variant == "31" {
		return []complex128{1, 1i, -1, -1i}[(u*(u/64+1)+i*(2*u/64+1))%4]
	}
	return 1
}
