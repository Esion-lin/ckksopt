from fractions import Fraction
from math import isqrt
from functools import lru_cache
from pathlib import Path
import json
here=Path(__file__).resolve().parent
B=1<<224
N=32768
d=8192
eta=Fraction(17592165072905,281474976710656)
Q=4503599628353537*4503599627763713
@lru_cache(None)
def cosine(k):
    # enclose B cos(pi k/N)
    k%=2*N
    if k>N:return cosine(2*N-k)
    if not k:return B,B
    if k==N//2:return 0,0
    if k>N//2:
        a,b=cosine(N-k)
        return -b,-a
    a,b=cosine(2*k)
    return isqrt((B+a)*(B//2)),min(B,isqrt((B+b)*(B//2))+1)
def rev(j):
    return int(f"{j:012b}"[::-1],2)
indices=[(j,t) for j in [0,1] for t in range(2)]
def poly(a,r):
    lo=hi=a[0]*B
    g=pow(5,r,2*N)
    for j,x in enumerate(a[1:],1):
        u,v=cosine(2*j*g)
        lo+=2*min(x*u,x*v)
        hi+=2*max(x*u,x*v)
    return lo,hi
# Upper and lower integer matrices are in units of 10^-42.
def gram(tag,path):
    rows=[list(map(int,(path/f'm{j}_{tag}{t}.txt').read_text().splitlines())) for j,t in indices]
    assert all(len(a)==8192 for a in rows)
    slots=[rev(j)+t*4096 for j,t in indices]
    assert len(set(slots))==len(rows)
    val=[[poly(a,r) for r in slots] for a in rows]
    def dot(i,j):
        a,b=rows[i],rows[j]
        v=Fraction(2*sum(x*y for x,y in zip(a,b))-a[0]*b[0],Q*Q)
        if i==j:v+=eta*eta/d
        w=[v-eta*Fraction(val[i][j][k]+val[j][i][k],B*Q*d) for k in [1,0]]
        l,h=(x*10**42 for x in w)
        r=[l//1,-(-h//1)]
        assert r[1]-r[0]<=2
        return r
    return [[dot(i,j) for j in range(len(rows))] for i in range(len(rows))]
def solve():
    import sys
    assert sys.argv[1:] in ([],['first'])
    path=here/'first' if sys.argv[1:] else here
    R,W=gram("R",here),gram("W",path)
    for i,(j,t) in enumerate(indices):
        a,b=R[i][i],W[i][i]
        assert b[0]>a[1] if path!=here else b[1]<a[0]
        print(j,t,a,b,"rmse_ratio",float(Fraction(b[1],a[0]))**.5, 'worse',b[0]>a[1])
    (path/'interval.json').write_text(json.dumps(dict(labels=indices,scale=10**42,R=R,W=W),indent=1)+'\n')
if __name__=='__main__':solve()
