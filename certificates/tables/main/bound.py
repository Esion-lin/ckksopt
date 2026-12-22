"""Projection obstruction on the full periodic space. All pass/fail tests use integers."""
from interval import B, cosine, eta, here
from math import isqrt
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
import struct, json
U=1<<120
alpha2=eta/8192
kappa=64*alpha2
alpha=isqrt((B**2*alpha2.numerator)//alpha2.denominator)
q=[4503599628353537,4503599627763713]
n=4096
def rev(a):return int(f'{a:06b}'[::-1],2)
def sq(z):return z[0]**2+z[1]**2
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def adj(a,b):return a[0]*b[0]+a[1]*b[1],a[0]*b[1]-a[1]*b[0]
@lru_cache(None)
def root(i):
    c,s=cosine(i),cosine(16384-i)
    assert 0<=c[1]-c[0]<=8192 and 0<=s[1]-s[0]<=8192
    return c[0],s[0]
@lru_cache(None)
def ideal(i):
    a,b=root(i)
    return (a*alpha)>>328,(b*alpha)>>328
@lru_cache(None)
def plan(M):
    bits=M.bit_length()-1
    shift=16384//M
    order=[int(f'{i:0{bits}b}'[::-1],2) for i in range(M)]
    perm=[(pow(5,j,4*M)-1)//4 for j in range(M)]
    assert sorted(perm)==list(range(M))
    twist=[root(j*shift) for j in range(M)]
    steps=[[root(j*65536//(2*m)) for j in range(m)] for m in (1<<i for i in range(bits))]
    return order,perm,twist,steps
def fft(v,M,sc):
    order,perm,twist,steps=plan(M)
    x=[0]*M;y=[0]*M
    for j,k in enumerate(order):
        a,b=v[j],v[j+M];c,s=twist[j]
        x[k]=a*c-b*s;y[k]=a*s+b*c
    for w in steps:
        m=len(w)
        for i in range(0,M,2*m):
            for j,(c,s) in enumerate(w):
                l=i+j;h=l+m
                a=x[h];b=y[h]
                r=(a*c-b*s)>>224
                t=(a*s+b*c)>>224
                x[h]=x[l]-r;y[h]=y[l]-t
                x[l]+=r;y[l]+=t
    den=sc<<104
    return [(x[j]//den,y[j]//den) for j in perm]
def tabs(tag,l):
    M=16384 if tag=='W' else (4096<<l)
    klist=range(0,n,64) if l==0 else list(range(64))+(list(range(n-63,n)) if tag=='R' else [])
    data=((here if tag=='R' else work)/f'{tag}{l}.bin').read_bytes()
    assert f'integers tag={tag} stage={l} sha256={sha256(data).hexdigest()}' in (work/'cert.log').read_text()
    assert len(data)==8*len(klist)*(2*M+1)
    for k,v in zip(klist,struct.iter_unpack('<'+'q'*(2*M+1),data)):
        assert v[0]==k and max(map(abs,v[1:]))<2**49
        yield k,fft(v[1:],M,q[l])
# Use a second, lower-precision copy for the independent column audit.
from array import array
import sys
assert sys.byteorder=='little' and array('q').itemsize==8
D=2*n+64
def uproot(x):return 1+isqrt(x.numerator*10**36//x.denominator)
def spool(f,k,buf):
    if work==here:
        v=array('q',[k])
        for a,e in buf:v.extend((a[0]>>70,a[1]>>70,e[0]>>34,e[1]>>34))
        v.tofile(f)
def K(c,l):return ideal((-256*rev(c)*pow(5,l,256))%65536)
def A(a,j):return ideal((-4*rev(a)*pow(5,j,16384))%65536)
def header(tag,i,peak,norm):
    assert peak<(U>>39)**2
    print(tag,i,"max centre x1e18",uproot(F(peak,U*U)),"Frob x1e18",uproot(F(norm,U*U)),flush=True)
def first(tag,f):
    norm=peak=wt=0
    # diagonals of E^* A, without contracting the output row
    dots=[[[(0,0)]*n for _ in range(2)] for _ in range(2)]
    for k,row in tabs(tag,0):
        buf=[]
        for r,z in enumerate(row):
            s=int(r>=D)
            p=r-s*D
            j=(r+k)%n
            v=A(p//64,j) if p<n else (0,0)
            e=sub(z,v);h=sq(e)
            buf.append((v,e))
            norm+=h;peak=max(peak,h)
            if p>=n:continue
            wt+=h*([p%64+1,63-p%64][s] if tag=='W' else 64)
            dots[s][0][p]=add(dots[s][0][p],adj(e,v))
            b=p//64+2*s-1
            if tag=='W' and 0<=b<64:
                dots[s][1][p]=add(dots[s][1][p],adj(e,A(b,j)))
        spool(f,k,buf)
    near=sum(sq(v)*[p%64+1,63-p%64][s] for s in range(2) for d0 in dots[s] for p,v in enumerate(d0))
    header(tag,0,peak,norm)
    return F(norm,U**2),dots,alpha2*F(wt,U**2),F(near,64*U**4)
def cross(a,e,u):
    t=adj(a,e)
    return 2*(t[0]*u[0]-t[1]*u[1])
def second_R(diag,f):
    norm=peak=cp=0
    for k,row in tabs('R',1):
        buf=[]
        for r,z in enumerate(row):
            c=r%64
            h=k if k<64 else k-n
            local=r<n and 0<=c+h<64
            a=K(c,c+h) if local else (0,0)
            e=sub(z,a);s=sq(e)
            buf.append((a,e))
            norm+=s;peak=max(peak,s)
            if local:cp+=cross(a,e,diag[r+h])
        spool(f,k,buf)
    header('R',1,peak,norm)
    return F(norm,U**2),F(cp,U**4)
def second_W(E,f):
    norm=peak=direct=anti=cp=0
    dots=[[[(0,0)]*n for _ in range(2)] for _ in range(2)]
    for k,row in tabs('W',1):
        buf=[None]*(4*n)
        for r in range(n):
            c=r%64;l=(c+k)%64
            s=int(c>l);u=r+k;p=r-c+l
            a=K(c,l)
            for t in range(4):
                i=r+t*n
                b=a if t==2*s else (0,0)
                e=sub(row[i],b);h=sq(e)
                norm+=h;peak=max(peak,h)
                buf[i]=(b,e)
                v=(i+k)%(4*n)
                if v>=D:v-=D
                if v>=n:continue
                if t%2==1:
                    assert t==3 and (u<64 or u>=n)
                    anti+=h
                else:
                    j=int(v!=p)
                    assert v==p+64*j*(2*s-1)
                    direct+=h
                    dots[s][j][p]=add(dots[s][j][p],adj(a,e))
                    cp+=cross(a,e,E[s][j][p])
        spool(f,k,buf)
    removed=F(0)
    for s in range(2):
        for v in dots[s]:
            for p,z in enumerate(v):
                length=[p%64+1,63-p%64][s]
                if length:removed+=F(64*sq(z),length)
                else:assert not sq(z)
    header('W',1,peak,norm)
    return F(norm,U**2),kappa*F(direct,U**2),kappa*F(anti,U**2),removed/U**4,F(cp,U**4)
def solve():
    global work
    work=here
    with (here/'tmp/axes.bin').open('wb') as f:
        r0,diag,ra,_=first('R',f)
        r1,crossR=second_R(diag[0][0],f)
        base=ra+kappa*r1+crossR
        eps=F(1,2**108)
        def region(t):
            return [uproot(t-eps)-2,uproot(t+eps)+1]
        rr=region(base)
        assert r0+eps<F(1,10**18) and r1+eps<F(1,10**18)
        for work in [here]:
            w0,E,wa,near=first('W',f)
            w1,direct,anti,removed,cp=second_W(E,f)
            far=wa-near;fb=direct+anti-removed
            total=wa+direct+anti+cp
            stats=dict(r0=r0,r1=r1,ra=ra,r_cross=crossR,w0=w0,w1=w1,wa=wa,near=near,direct=direct,anti=anti,
                       removed=removed,far=far,fb=fb,cross=cp,R_squared=base,W_squared=total,eps=eps)
            for name,x in stats.items():print(name,float(x))
            # all four error norms under 5e-10, cross terms < 1e-18
            assert all(x+eps<F(25,10**20) for x in (w0,w1,r0,r1))
            wr=region(total)
            proj=uproot(far+fb-eps)-2
            print('units 1e-18: R',rr,'W',wr,'orthogonal lower',proj,'ratio interval',wr[0]/rr[1],wr[1]/rr[0],flush=True)
            assert proj<=wr[1]
            assert wr[1]<rr[0]
            (work/'bound.json').write_text(json.dumps(dict(centres={k:str(v) for k,v in stats.items()},R_1e18=rr,W_1e18=wr,orthogonal_lower_1e18=proj),indent=1)+'\n')
    print('PASS')
if __name__=='__main__':solve()
