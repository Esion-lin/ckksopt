"""Outward scalar bounds for the full column-space relaxation. All decisions rational."""
import sys,csv,json
from math import isqrt
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parents[2]/'evidence'/'affine'
def up(a):return F(isqrt(a.numerator*10**28//a.denominator)+1,10**14)
def down(a):return F(isqrt(a.numerator*10**28//a.denominator),10**14)
lam=F(3,16)
h2,r2,rz2=[F(int(s.split(': ')[1]),2**b) for s,b in zip((here/'reference.txt').read_text().splitlines(),(60,91,89))]
assert h2<144**2
rx=F(1,2**25)
ry=rx+up(r2)*F(64,2**31)+up(F(8192))*F(1,2**23)
R=up((up(rz2)+12*ry)**2+lam*(up(r2)+rx)**2)
assert R<F(637,1000)
