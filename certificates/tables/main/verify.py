from pathlib import Path
import csv,json,math
from fractions import Fraction as F
import sys
D=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
def rows(label):
    with open(D/(label+'.csv')) as f:
        return [list(map(int,x.values())) for x in csv.DictReader(f)]
G=rows('grams')
assert [r[0] for r in G]==list(range(4096))
def check(c):
    for i,a,b,g,x,y,z in G:
        m=(10000+c)*2**59
        l=c*a-10000*x-m;h=c*g-10000*z-m
        if min(l,h)<=0 or l*h<=(c*b-10000*y)**2:return False
    return True
c=next(c for c in range(0,10001,1) if check(c))
assert c<=7317
print("plane bound",c,"/10000",math.sqrt(c/10000))
bd=json.loads((D/'bound.json').read_text())
for j,k in [(1,'R'),(4,'W')]:
    v=sum(r[j]+r[j+2] for r in G)
    l,h=bd[k+'_1e18']
    assert l*l*2**177<10**36*(v-8192*2**58)<10**36*(v+8192*2**58)<h*h*2**177
    print(k, 'independent total', math.sqrt(v/2**177))
sel=rows('selection')
assert len(set((i,t) for _,i,t,*_ in sel))==len(sel)
count,i,t,s,a,b=sel[-1];e=count**2*2**58
assert b-e>a+e
print('signed witness',count,'ratio >',math.isqrt((b-e)*10**12//(a+e))/1e6)
for prefix in ('',):
    vals=rows(prefix+'blocks')
    wit=rows(prefix+'witness')
    assert len(wit)==len(vals)==(64 if prefix=='proj-' else 128)
    for (s,b,h,l),(u,v,c,a,g,rad,*q) in zip(vals,wit):
        assert (s,b,l)==(u,v,c) and c<h and len(q)==128 and max(map(abs,q))==32767
        assert rad==sum(map(abs,q))**2*(1+2**(22 if prefix else 20))
        assert 1000*(g-rad)>c*(a+rad)
    for s in [1,64]:
        data=[r for r in vals if r[0]==s]
        if not data:continue
        assert sorted(b for _,b,h,l in data)==list(range(64))
        print(prefix or 'W',s,"min lower, max lower, max upper",min(r[3] for r in data),max(r[3] for r in data), max(r[2] for r in data))
        if not prefix and s==64:assert min(r[3] for r in data)>1000
        else:assert max(r[2] for r in data)<1000

print("Verified the 128-product block tests.")
