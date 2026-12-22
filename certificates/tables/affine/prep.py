"""Direct-sum relaxation over the actual two columns per component, no condition on A."""
import struct,sys
from bound import mass
from math import isqrt
from pathlib import Path
from array import array
base=Path(__file__).resolve().parent
n=4096
assert sys.argv[1:] in ([],['revision'])
name=sys.argv[1] if sys.argv[1:] else ''
root=base/name
data=(root/'tmp/test.bin').read_bytes()
assert len(data)==(8+n*4*32)*136
pos=(8+n*4*32)*64
T=[]
for k in range(64):
    assert struct.unpack_from('<q',data,pos)[0]==k
    T.append(memoryview(data)[pos+8:pos+8+32*4*n].cast('q'))
    pos+=8+32*4*n
def conjdot(x,y):
    s=t=0
    for (a,b),(c,d) in zip(x,y):
        s+=a*c+b*d;t+=a*d-b*c
    return s,t
def norm(v):return sum(a*a+b*b for a,b in v)
def add(a,b,h=1):return a[0]+b[0]*h,a[1]+b[1]*h
def shift(a,h):return a[0]>>h,a[1]>>h
def corr(v,w):
    # Any Gaussian multiplier p/2^30 of v can be subtracted.
    a,b=conjdot(v,w);s=norm(v)
    c=(a<<30)//s;d=(b<<30)//s
    assert c*c+d*d<16<<60
    out=[]
    for (r,t),(x,y) in zip(v,w):
        out.append((x-((c*r-d*t)>>30),y-((c*t+d*r)>>30)))
    return out
eta=17592165072905
# gamma = 2^49 sqrt(kappa/2) for the sum/difference target
def group(u):
    vec=[[] for _ in range(6)]
    l=u%64; t=min(l+1,8)
    L=mass(l,name=="revision")
    for k in range(64):
        r=u-k
        def term(t):
            j=4*(r+n*t)
            a,b,c,d=T[k][j:j+4]
            if t%2:assert not (a or b)
            return (a,b),(c,d)
        (a,e),(b,f)=term(0),term(2)
        for i in (0,1):
            v=add(a,b,1-2*i)
            g=add(e,f,1-2*i)
            if l<8 and name=="revision":
                if k>=8:assert b==(0,0)
                col=shift(f,15) if not i else shift(a,14)
                g=(0,0) if not i else e
            elif not i and l<8:
                if k>=8:assert all(z in (0,-1) for z in v)
                col=shift(g,16)
            else:col=shift(v,14)
            vec[i].append(col if k>=8 else (0,0))
            scale=isqrt(isqrt((eta**2<<(86 if l<8 and name=="revision" else 84))*L[i]//16384))
            vec[2+i].append(shift(tuple(x*scale for x in g),55) if k>=8 else (0,0))
            _,(x,y)=term(1+2*i)
            vec[4+i].append(shift((x,-y),15) if k>=8 else (0,0))
    for j in [2,3]:
        for i in [0,1]:
            if i==0 and l<8:continue
            vec[j]=corr(vec[i],vec[j])
    return vec
def det(x,y):
    a,b=conjdot(x,y)
    p=norm(x);q=norm(y)
    return p*q-a*a-b*b,p+q
bound=[1.,1.];peak=0
n2=0;cnt=0;skip=0
with (root/'tmp/vectors.bin').open('wb') as f:
    for u in range(n+63):
        if u<64 or u>=n or u%64==63:
            f.write(b'\0');continue
        vec=group(u)
        for i in (0,1):
            v,t=det(*vec[4*i:4*i+2])
            assert t>0 and v>=0
            if v*(1<<20)<t*(1<<62):break
        else:
            cnt+=1;f.write(b'\1')
            for i in (0,1):
                v,t=det(*vec[4*i:4*i+2])
                bound[i]=min(bound[i],v/(t*(1<<62)))
            n2+=norm(vec[2])+norm(vec[3])
            a=array('q',(x for k in range(64) for z in vec for x in z[k]))
            peak=max(peak,max(map(abs,a)));assert peak<1<<32
            a.tofile(f);continue
        skip+=1;f.write(b'\0')
print('certified groups',cnt,'extra free',skip,'min det/trace',bound,'peak',peak,'U2',n2/2**74)
assert cnt+skip==3969
