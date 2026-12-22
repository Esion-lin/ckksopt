from proof import F,up,down,here,r2,rx,rz2,ry,csv,json,sys
from itertools import permutations
import gzip
perm=[(p,(-1)**sum(y<x for i,x in enumerate(p) for y in p[i+1:])) for p in permutations(range(4))]
def read(v):
    a=[[None]*4 for _ in range(4)]
    for i in range(4):
        for j in range(i+1):
            x,y=next(v),next(v)
            assert i!=j or y==0
            a[i][j]=(x,y);a[j][i]=(x,-y)
    return a
def det(a,b):
    # coefficient of h in det(A+hB)
    r=s=u=v=0
    for p,h in perm:
        c,d=h,0;e=f=0
        for j,k in enumerate(p):
            x,y=a[j][k];z,w=b[j][k]
            e,f=e*x-f*y+c*z-d*w,e*y+f*x+c*w+d*z
            c,d=c*x-d*y,c*y+d*x
        r+=c;s+=d;u+=e;v+=f
    assert s==v==0 and r>0 and u>=0
    return r,u
I=[[(int(i==j),0) for j in range(4)] for i in range(4)]
lam=F(1,64)
def cert(name):
    root=here/name
    st={k:int(v) for k,v in map(str.split,(root/'lift.txt').read_text().splitlines())}
    u2=F(st['U2'],2**64);p=F(st['P'],2**68)
    assert abs(4*(st['P']-st['unreg'])-st['U2'])<2**46
    g2=F(st['G2'],2**72);free=F(st['free2'],2**72)
    fee=F(st['fee'],2**91)
    assert 0<fee<1 and 0<u2<1 and 0<g2<4 and st['ng']==3969
    seen=set();s=0;mineig=1
    for row in csv.reader(gzip.open(root/'lift.csv.gz','rt')):
        assert len(row)==41
        x=iter(map(int,row));u=next(x)
        assert 64<=u<4096 and u%64<63 and u not in seen
        seen.add(u)
        a,b=read(x),read(x)
        d,r=det(a,I);z,t=det(a,b)
        assert z==d
        mineig=min(mineig,F(d,r*2**62))
        s+=1+t*2**60//(1024*d)
    assert len(seen)==3969 and mineig>F(1,16384)
    q=free+F(s,2**60)
    eg=F(1,2**21);ep=F(1,2**15)
    edot=F(128*32,2**29)
    qhi=(up(q)+ep+eg+edot)**2
    pmin=p-eg
    eu=F(1,2**20)
    R=up((up(rz2)+12*ry)**2+lam*(up(r2)+rx)**2)
    lo=down(pmin-fee-qhi/lam)-13*eu
    out=dict(u2=u2,p=p,fee=fee,gnorm2=g2,free=free,q=q,mineig=mineig,eg=eg,ep=ep,edot=edot,eu=eu,qhi=qhi,pmin=pmin,Rmax=R,minnorm=lo,ratio=lo/R)
    print(name or 'sumdiff')
    for k,v in out.items():print(k,float(v))
    assert json.loads((root/'lift.json').read_text()) == {k:str(v) for k,v in out.items()}
    assert lo>R
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    for name in ['.', 'revision']:cert(name)
