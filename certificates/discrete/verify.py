"""Recompute the row-separation bound and the finite menu obstruction."""
import csv,json,sys,math
from pathlib import Path
from collections import Counter
from fractions import Fraction as Q
def rows(p):return list(csv.DictReader(p.open()))
def sep(path):
    S=rows(path/'separation.csv')
    assert len(S)==8192 and [int(s['row']) for s in S]==list(range(8192))
    # Round every summand DOWN to 1e-6 units.
    lower=upper=0
    gap=[]
    for line in S:
        a,l,m=(int(line[k]) for k in ['xx','l1','ref_peak'])
        assert a>0 and l*l<=8192*a
        z=max(a-m-2*l,0)
        lower+=10**6*z*z//a
        upper+=a+2*l+8192
        gap.append(Q(a-l,m+l))
    radius=math.isqrt(lower*10**10//upper)
    assert Q(radius,10**8)**2 <= Q(lower,upper*10**6)
    print(path, 'Frobenius relative movement lower bound',radius/10**8,'row witnesses',sum(x>1 for x in gap),'peak ratios min/max',float(min(gap)),float(max(gap)))
    (path/'separation.json').write_text(json.dumps(dict(radius_floor_1e8=radius,lower_num=lower,upper=upper,probes=len(S),separated=sum(x>1 for x in gap),max_ratio_row=gap.index(max(gap)),max_ratio_bound=str(max(gap))),indent=2)+'\n')
for arg in sys.argv[1:]:
    p=Path("iterations")/arg
    if (p/'separation.csv').exists():sep(p)
    x=rows(p/'axes.csv')
    assert len(x)==8192
    print('Frob, worse axes, worst, worst index',math.sqrt(sum(float(z['wnorm'])**2 for z in x)/sum(float(z['rnorm'])**2 for z in x)),sum(float(z['wpeak'])>float(z['rpeak']) for z in x),max((float(z['wpeak'])/float(z['rpeak']),z['index']) for z in x))
    if arg=='35':
        Y=rows(p/'envelope.csv')
        chosen=rows(p/'choice.csv');assert len(Y)==512 and len(chosen)==64
        best=[min(float(z['worst_ratio']) for z in Y if int(z['k'])==k) for k in range(64)]
        assert abs(max(best)-max(float(z['wpeak'])/float(z['rpeak']) for z in x))<1e-10
        print('menu',max(best),best.index(max(best)),sum(x>1 for x in best),Counter(z['option'] for z in chosen))
