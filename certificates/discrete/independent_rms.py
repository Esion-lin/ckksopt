"""Recompute a fixed rational RMSE witness without loading C++ or BLAS."""
from common_math import *
import csv
L=60
a=[list(map(int,t.split())) for t in (p/'rms-60.txt').read_text().splitlines()]
assert [j for j,v in a]==[2*(64*k+L)+s for k in range(64) for s in range(2)]
assert max(abs(t) for j,t in a)<=2**20
v=[(0,0)]*n
for k in range(64):v[64*k+L]=(a[2*k][1],a[2*k+1][1])
# Independent closed form for the ideal product; no intermediate rounding.
def rev(k):return int(format(k,'06b')[::-1],2)
terms=[(pow(5,j,16384),z) for j,z in enumerate(v) if z!=(0,0)]
target=[]
for r in range(n):
    g=rev(r//64)+64*rev(r%64);z=(0,0)
    for t,(x,y) in terms:
        c,b=roots[(-4*g*t)&65535]
        z=add(z,(x*c-y*b,x*b+y*c))
    target.append(div(times(z,17592165072905),1<<61))
@lru_cache(None)
def orbit(N,c):
    size=N//64
    base=pow(5,c,4*N)
    order=[((pow(5,r,4*N)-base)%(4*N))//256 for r in range(c,N,64)]
    assert sorted(order)==list(range(size))
    assert all((pow(5,r,4*N)-base)%256==0 for r in range(c,N,64))
    return base*S//N,order
def restricted(raw,c,q):
    N=len(raw)//2;m=N//64
    revs,steps,_=plan(m)
    b,order=orbit(N,c)
    x=[0]*m;y=[0]*m
    for j in range(N):
        h,t=roots[(j*b)&65535]
        k=revs[j%m];u,w=raw[j],raw[j+N]
        x[k]+=u*h-w*t
        y[k]+=u*t+w*h
    for phase in steps:
        w=len(phase)
        for i in range(0,m,2*w):
            for k,(u,z) in enumerate(phase):
                t=i+k;h=t+w
                dx=(x[h]*u-y[h]*z)>>bits;dy=(x[h]*z+y[h]*u)>>bits
                x[h]=x[t]-dx;y[h]=y[t]-dy;x[t]+=dx;y[t]+=dy
    return {c+64*r:(x[k]//q,y[k]//q) for r,k in enumerate(order)}
def first(tag):
    N=S if tag=='W' else n
    V={r:(0,0) for r in range(L,N,64)}
    for k,raw in entries(p,tag,0):
        for r,f in restricted(raw,L,Q[0]).items():
            x,y=v[(r+k)%n]
            V[r]=add(V[r],(f[0]*x-f[1]*y,f[0]*y+f[1]*x))
    return V
def energies(tag,source,A):
    M=S if tag=='W' else n
    z=[(0,0)]*(S if tag=='W' else d)
    for k,raw in entries(source,tag,1):
        for r,f in restricted(raw,(L-k)%64,Q[1]).items():
            z[r]=add(z[r],mul(f,A[(r+k)%M]))
    if tag=='W':z=[add(z[j],z[j+d]) for j in range(d)]
    E=[[0,0] for k in range(64)]
    for r in range(n):
        gap=sub((z[r][0]+z[r+n][1],z[r][1]+z[r+n][0]),target[r])
        k=(L-r)%64
        for val in gap:
            E[k][0]+=max(0,abs(val)-(1<<80))**2
            E[k][1]+=(abs(val)+(1<<80))**2
    return E
R=energies('R',p,first('R'))
A=first('W')
SSE=[]
for path in paths:
    ee=energies('W',path,A)
    print(path,'unnormalized ratio',math.sqrt(sum(t[0] for t in ee)/sum(t[1] for t in R)),flush=True)
    SSE.append(ee)
m=sum(min(SSE[t][k][0] for t in range(8)) for k in range(64))
M=sum(r[1] for r in R)
chosen=[int(r['option']) for r in csv.DictReader((p/'choice.csv').open())]
actual=sum(SSE[t][k][0] for k,t in enumerate(chosen))
floor=math.isqrt(10**12*m//M)
assert floor>1150000
print("common RMSE lower bound",floor/1e6,"selected",math.sqrt(actual/M))
(p/'independent-rms.json').write_text(json.dumps(dict(residue=L,scale=2**21,bits=bits,pad=1<<80,baseline=R,options=SSE,lower_sse=m,upper_base=M,ratio_floor_1e6=floor),indent=1)+'\n')
