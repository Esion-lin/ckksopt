"""Common fixed-point operations for the witness checks.
No C++ evaluator or generated twiddle files are needed.
"""
from pathlib import Path
from public_tables import getfile
import sys,struct,hashlib,json,math
from fractions import Fraction as Fr
from functools import lru_cache
p=Path('iterations/35')
paths=[Path('iterations/33'),Path('iterations/34')]+[p/('s'+str(i*2048)) for i in range(1,7)]
n=4096;d=8192;S=16384
Q=(4503599628353537,4503599627763713)
bits=152; U=1<<bits
T=1<<240
def atan(k):
    return sum((-1)**i*(T//((2*i+1)*k**(2*i+1))) for i in range(64))
pi=16*atan(5)-4*atan(239)
a=Fr(pi,32768*T)
def ts(start):
    w=sum((-1)**j*a**(2*j+start)/math.factorial(2*j+start) for j in range(16))
    return (w*T).__floor__()
c,s=ts(0),ts(1)
roots=[]
x,y=T,0
for k in range(65536):
    roots.append((x>>(240-bits),y>>(240-bits)))
    x,y=(c*x-s*y)>>240,(s*x+c*y)>>240
assert max(abs(x-T),abs(y))<1<<35
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def mul(a,b):return (a[0]*b[0]-a[1]*b[1])>>bits,(a[0]*b[1]+a[1]*b[0])>>bits
def div(a,b):return a[0]//b,a[1]//b
def times(a,b):return a[0]*b,a[1]*b
def entries(path,tag,l):
    N=S if tag=='W' else n<<l
    name=f'{tag}{l}.bin'
    dat=getfile(path,tag,l)
    rec=struct.Struct('<'+'q'*(2*N+1))
    assert len(dat)==rec.size*(127 if tag=='R' and l else 64)
    for t,z in enumerate(rec.iter_unpack(dat)):
        k=z[0];v=z[1:]
        assert k==(64*t if not l else (t if t<64 else t+3969))
        assert sum(map(abs,v))<1<<58
        yield k,v
@lru_cache(None)
def plan(N):
    rev=[int(f'{i:0{N.bit_length()-1}b}'[::-1],2) for i in range(N)]
    steps=[[roots[j*32768//m] for j in range(m)] for m in [1<<i for i in range(N.bit_length()-1)]]
    return rev,steps,[(pow(5,t,4*N)-1)//4 for t in range(N)]
def fft(v,q):
    N=len(v)//2
    rev,steps,perm=plan(N)
    x=[0]*N;y=[0]*N
    for j,t in enumerate(rev):
        a,b=roots[j*S//N];x[t]=v[j]*a-v[j+N]*b;y[t]=v[j]*b+v[j+N]*a
    for stage in steps:
        m=len(stage)
        for i in range(0,N,2*m):
            for j,(a,b) in enumerate(stage):
                t=i+j;u=t+m
                r=(a*x[u]-b*y[u])>>bits;z=(a*y[u]+b*x[u])>>bits
                x[u]=x[t]-r;y[u]=y[t]-z;x[t]+=r;y[t]+=z
    return [(x[t]//q,y[t]//q) for t in perm]
def eval_one(v,r,q):
    # Direct evaluation of all coefficients in Z[X]/(X^32768+1).
    z=pow(5,r,65536)
    x=y=0
    for j,b in enumerate(v):
        a,c=roots[(j*z)&65535]
        x+=a*b;y+=c*b
    return x//q,y//q
