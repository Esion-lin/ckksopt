package main

import (
	"math/cmplx"
	"math/rand"
	"path/filepath"
	"testing"
)

// Use arbitrary within-block coefficients so a misplaced wrap cannot be
// hidden by the symmetries of a Fourier matrix.
func TestDualCopyLayout(t *testing.T) {
	random := rand.New(rand.NewSource(19))
	sample := func() complex128 { return complex(random.Float64(), random.Float64()) }
	for _, dims := range [][4]int{{7, 4, 2, 2}, {9, 5, 2, 3}, {9, 5, 3, 2}} {
		c := newLayoutCfg(dims[0], dims[1], dims[2], dims[3])
		ref := stages{mat{}, mat{}}
		for i := 0; i < c.a; i++ {
			v := make(vec, c.n)
			for r := range v {
				v[r] = sample()
			}
			ref[0][i*c.b] = v
		}
		for h := 1 - c.b; h < c.b; h++ {
			v := make(vec, c.d)
			for r := 0; r < c.n; r++ {
				if col := r%c.b + h; col >= 0 && col < c.b {
					v[r] = sample()
				}
			}
			ref[1][(c.n+h)%c.n] = v
		}
		x := make(vec, c.S)
		for r := range x {
			if r < c.n {
				x[r] = sample()
			} else {
				x[r] = x[r%c.n]
			}
		}
		dual := newDualCopyStages(ref, c)
		if len(dual[0]) != c.a || len(dual[1]) != c.b {
			t.Fatalf("wrong diagonal count for %v", dims)
		}
		want, got := applyChain(ref, x, c, false), applyChain(dual, x, c, true)
		for i := range want {
			if d := cmplx.Abs(want[i] - got[i]); d > 1e-11 {
				t.Fatalf("%v slot %d error %g", dims, i, d)
			}
		}
	}
}

func TestResultPath(t *testing.T) {
	dir := t.TempDir()
	t.Setenv("CKKSOPT_RESULTS", dir)
	if resultPath("a.csv") != filepath.Join(dir, "a.csv") {
		t.Fatal("output directory ignored")
	}
}

// Check the alternative split on a periodic input against Lattigo's 6+6 DFT.
func TestSplit(t *testing.T) {
	_, bp, l, s := makeBootstrapParams(12)
	c := newLayoutCfg(15, 12, 6, 6)
	ref := genIdealStages(bp.BootstrappingParameters, l, c)
	random := rand.New(rand.NewSource(2027))
	x := make(vec, c.S)
	for i := range x {
		if i < c.n {
			x[i] = complex(random.NormFloat64(), random.NormFloat64())
		} else {
			x[i] = x[i%c.n]
		}
	}
	want := applyChain(ref, x, c, false)
	for _, a := range []int{6, 7} {
		alt := newLayoutCfg(15, 12, a, 12-a)
		m := splitDiagonals(alt, s)
		if len(m[0])+len(m[1]) != 191 {
			t.Fatal("unexpected diagonal count")
		}
		got := applyChain(m, x, c, false)
		for j := range got {
			if cmplx.Abs(got[j]-want[j]) > 1e-13 {
				t.Fatalf("log a=%d slot %d: %v, want %v", a, j, got[j], want[j])
			}
		}
	}
}
