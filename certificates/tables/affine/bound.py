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
    klist=range(0,n,64) if l==0 else list(range(64))+(list(range(n-63,n)) if tag=='R' else list(range(64,72)))
    data=((here if tag=='R' else work)/f'{tag}{l}.bin').read_bytes()
    assert f'integers tag={tag} stage={l} sha256={sha256(data).hexdigest()}' in (work/'cert.log').read_text()
    assert len(data)==8*len(klist)*(2*M+1)
    for k,v in zip(klist,struct.iter_unpack('<'+'q'*(2*M+1),data)):
        assert v[0]==k and max(map(abs,v[1:]))<2**49
        yield k,fft(v[1:],M,q[l])
from array import array
import sys
assert sys.byteorder=='little' and array('q').itemsize==8
def K(c,l):return ideal((-256*rev(c)*pow(5,l,256))%65536)
def A(a,j):return ideal((-4*rev(a)*pow(5,j,16384))%65536)
def R(l,k,r):
    if not l:return A(r//64,(r+k)%n)
    c=r%64
    h=k if k<64 else k-n
    return K(c,c+h) if r<n and 0<=c+h<64 else (0,0)
invsqrt=isqrt(B*B//2)
def scale(a):return tuple((v*invsqrt)>>224 for v in a)
@lru_cache(None)
def gain(h):
    return isqrt(isqrt(h*(1<<896)//16384))
def rmul(x,v):return tuple((a*v)>>224 for a in x)
def rdiv(x,v):return tuple((a<<224)//v for a in x)
def share(v,route):
    if not route or v==63:return 8
    # w >= j+1 iff 16 sqrt(b)/(sqrt(a)+sqrt(b)) >= j+0.5
    return sum((31-2*j)**2*(63-v)>=(2*j+1)**2*max(v-7,0) for j in range(16))
def mass(v,route):
    w=share(v,route)
    t=min(8,1+v) if v<63 else 0
    return 256*(v+1-t)+t*(16-w)**2,256*(63-v)+t*w*w
def W(l,k,r):
    u=r%(2*n)+l*k;s=int(r>=2*n)
    if u>=n+63 or l and r%(2*n)>=n:return (0,0)
    v=u%64
    z,h=mass(v,work!=here)
    x=gain(z*int(u<n));y=gain(h*int(u>=64))
    if not l:
        j=(u+k)%n
        a=rmul(A(u%n//64,j),x)
        b=rmul(A((u-64)%n//64,j),y)
    else:
        c=r%64
        split=k%64<8 and c+k%64<63
        if k>=64 and not split:return (0,0)
        g=K(c,v)
        if split:
            w=share(v,work!=here)
            if k<64 and w==16:return (0,0)
            g=tuple(z*(w if k>=64 else 16-w)//16 for z in g)
        a,b=(rdiv(g,x),(0,0)) if k<64 and v>=c else ((0,0),rdiv(g,y))
    if x*y==0:return add(a,b) if s==0 else (0,0)
    return scale(sub(a,b) if s else add(a,b))
def save(tag,l,f,fn):
    norm=peak=0
    for k,row in tabs(tag,l):
        v=array('q',[k])
        for r,z in enumerate(row):
            a=fn(l,k,r);e=sub(z,a);t=sq(e)
            norm+=t;peak=max(peak,t)
            v.extend((a[0]>>70,a[1]>>70,e[0]>>34,e[1]>>34))
        v.tofile(f)
    assert peak<(U>>39)**2
    print(tag,l,'max x1e18',1+isqrt(peak*10**36)//U,'Frob x1e18',1+isqrt(norm*10**36)//U,flush=True)
    return dict(peak=peak,norm=norm)
if __name__=='__main__':
    work=here
    if sys.argv[1:]==['revision']:work=here/'revision'
    assert sys.argv[1:] in ([],['revision'])
    if work!=here:assert 'routing '+' '.join(str(share(v,True)) for v in range(63))+'\n' in (work/'cert.log').read_text()
    stats={}
    if work==here:
        with (here/'tmp/base.bin').open('wb') as f:
            for l in [0,1]: stats['R'+str(l)]=save('R',l,f,R)
    with (work/'tmp/test.bin').open('wb') as f:
        for l in [0,1]: stats['W'+str(l)]=save('W',l,f,W)
    (work/'norms.json').write_text(json.dumps(stats,indent=2)+'\n')
