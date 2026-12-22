from proof import F,up,down,here,json
from math import log2
import sys
for name in sys.argv[1:] or ['']:
    root=here/name
    f=(root/'witness.txt').open()
    l1=int(f.readline().split()[1])
    values=[tuple(map(int,r.split())) for r in (root/'x.txt').read_text().splitlines()]
    assert l1==sum(abs(a) for j,a in values)
    cols=sorted({(j//2)%64 for j,a in values})
    assert all(0<=j<8192 and 0<abs(a)<=32767 for j,a in values)
    rho=l1*2**14
    result={}
    for label in ['R','W']:
        j0,p=map(int,f.readline().split())
        z=[int(f.readline()) for i in range(8192)]
        assert abs(z[j0])==p==max(map(abs,z))
        t=sum(a*a for a in z)
        result[label]=dict(sumsq=t,peak=p,peak_row=j0)
    assert not f.read()
    for field in ('sumsq','peak'):
        def bound(t,sign):
            w=result[t][field]
            y=(up(w) if sign==1 else down(w)) if field=='sumsq' else F(w)
            return y+sign*rho
        lo=bound('W',-1)/bound('R',1)
        hi=bound('W',1)/bound('R',-1)
        assert 0<lo<=hi
        assert bound('R',-1)>0
        for key in ('R','W'):
            # Physical RMSE = sqrt(2/n)||Y||_2 and max = 2||Y_R||_infty
            g=F(1,2048) if field=='sumsq' else F(4)
            a=down(g)*bound(key,-1)/2**88
            b=up(g)*bound(key,1)/2**88
            result[key][field+'_abs']=[str(a),str(b)]
            print(key,field,'bounds',float(a),float(b))
        result[field]=dict(lo=str(lo),hi=str(hi))
        print(name or 'sumdiff',field,len(values),cols,'ratio',float(lo),float(hi),'bit',-log2(float(hi)))
    result['rho']=rho
    (root/'witness.json').write_text(json.dumps(result,indent=1)+'\n')
