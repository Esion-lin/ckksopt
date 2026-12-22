"""Independent direct multiplication of the two decoded tables at two input axes.
No path linearization, no access to the packed error columns."""
from bound import tabs,here,n,U,ideal,alpha,root,rev
import bound, csv
from fractions import Fraction as F
from math import isqrt
ids=[1563,7420]
def mul(a,b):return (a[0]*b[0]-a[1]*b[1])>>120,(a[0]*b[1]+a[1]*b[0])>>120
def direct(tag,work):
    bound.work=work
    y=[[None]*(4*n) for i in ids]
    for k,a in tabs(tag,0):
        for z,i in zip(y,ids):
            for p in range((i//2-k)%n,4*n,n):
                assert z[p] is None
                s,t=a[p%len(a)]
                z[p]=(-t,s) if i%2 else (s,t)
    o=[[0]*(4*n) for i in ids];q=[[0]*(4*n) for i in ids]
    for k,b in tabs(tag,1):
        for j,i in enumerate(ids):
            for p in range((i//2-k)%64,4*n,64):
                a=y[j][(p+k)%(4*n)]
                assert a is not None
                s,t=mul(a,b[p%len(b)])
                o[j][p]+=s;q[j][p]+=t
    results=[]
    for re,im,i in zip(o,q,ids):
        if tag=='W':
            re=[v+re[(k+2*n)%(4*n)] for k,v in enumerate(re)]
            im=[v+im[(k+2*n)%(4*n)] for k,v in enumerate(im)]
        errs=[]
        for k,v in enumerate(re):
            r=k%n
            h=(rev(r//64)+64*rev(r%64))
            e=-4*h*pow(5,i//2,16384)+16384*(i%2-k//n%2)
            val=(root(e%65536)[0]*17592165072905)>>165
            errs.append(2*(v+im[(k+n)%(4*n)]-val))
        assert errs[:2*n]==errs[2*n:]
        peak=max(map(abs,errs));pos=list(map(abs,errs)).index(peak)
        results.append((pos,peak,sum(v*v for v in errs)))
    return results
res=direct('R',here)
rows=[]
for name in ['','revision']:
    work=here/name; cand=direct('W',work)
    cols=list(csv.DictReader((work/'axes.csv').open()))
    for i,(r,p,t),(s,q,u) in zip(ids,res,cand):
        a=cols[i];assert int(a['axis'])==i
        for peak,v,h,z in [(p,t,'rmax','r2'),(q,u,'wmax','w2')]:
            assert abs(peak-(int(a[h])<<33))<1<<40
            assert abs(isqrt(v)-(isqrt(int(a[z])*8)<<32))<1<<48
        ep=1<<24
        lo=F(q-ep,p+ep);hi=F(q+ep,p-ep)
        elo=F(isqrt(u)-128*ep,isqrt(t)+1+128*ep)
        ehi=F(isqrt(u)+1+128*ep,isqrt(t)-128*ep)
        row=[name or 'half',i,r,p,t,s,q,u,str(lo),str(hi),str(elo),str(ehi)]
        rows.append(row)
        print(row[0],i,'peak',r,p/U,s,q/U,'peak ratio',float(lo),float(hi),'rms ratio',float(elo),float(ehi))
with (here/'single.csv').open('w') as f:
    w=csv.writer(f)
    w.writerow('graph axis rpos rpeak r2 wpos wpeak w2 peak_lo peak_hi rmse_lo rmse_hi'.split());w.writerows(rows)
