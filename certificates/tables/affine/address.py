"""First-table support alternatives with B fixed. Public real and imaginary axes."""
from lift import here,det,I,F
from bound import root,rev
import csv,struct,json
def dot(a,b):
    x=y=0
    for (r,i),(s,j) in zip(a,b):x+=r*s+i*j;y+=r*j-i*s
    return x,y
def gram(x,y):return [[dot(a,b) for b in y] for a in x]
def pair(z,w):return (z[0]*w[0]+z[1]*w[1],z[1]*w[0]-z[0]*w[1])
def get(path,u):
    with open(path/'tmp/vectors.bin','rb') as f:
        for j in range(u+1):
            v=f.read(1)
            if v==b'\0':continue
            assert v==b'\1'
            a=list(struct.iter_unpack('<12q',f.read(64*96)))
        assert v==b'\1'
        return [[row[i:i+2] for row in a] for i in [0,2,8,10]]
u=132
with (here/'address.csv').open('w') as o:
    writer=csv.writer(o);writer.writerow(['name','h','j','distance_squared_lower_q40'])
    import sys
    for name in sys.argv[1:] or ['']:
        cols=[v[24:48] for v in get(here/name,u)]
        G=gram(cols,cols)
        d,dd=det(G,I)
        assert d*16384>dd*2**62
        lo=[]
        for h in range(1,4096):
            if h%64==0:continue
            j=(u+h)%4096
            x=[]
            for k in range(24,48):
                r=u-k
                a,b=root((-4*(rev(r//64)+64*rev(r%64))*pow(5,j,16384))%65536)
                x.append((a>>193,b>>193))
            y=[dot(z,x) for z in cols]
            _,s=det(G,[[pair(i,t) for t in y] for i in y])
            q=F(dot(x,x)[0]*d-s,d*2**62)
            v=q*2**40//1
            assert v>9*2**40 and dot(x,x)[0]<81*2**62
            writer.writerow([name or 'sumdiff',h,j,v]);lo.append(v)
        print(name or 'sumdiff',len(lo),'min dist^2',min(lo)/2**40,'at shift',[i for i in range(4096) if i%64][lo.index(min(lo))])
