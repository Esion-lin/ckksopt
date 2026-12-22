"""Quick standard-library verification of rational inequalities and table selection."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
from csv import DictReader
from hashlib import sha256
import json
p=Path('iterations/35')
s=json.loads((p/'independent.json').read_text())
r=json.loads((p/'independent-rms.json').read_text())
opts=s['one_sided_contributions']
assert len(opts)==8 and all(len(x)==64 for x in opts)
e=s['envelope']
m=sum(map(min,zip(*opts)))-s['ideal']
a=F(m-e,s['baseline']+e)
assert m==s['worst_choice_signed_margin'] and a>F(95782,10000)
q=r['options']
assert len(q)==8 and all(len(x)==64 for x in q)
m=sum(min(z[0] for z in c) for c in zip(*q))
b=sum(t[1] for t in r['baseline'])
assert m==r['lower_sse'] and b==r['upper_base'] and F(m,b)>F(11577,10000)**2
print('uniform peak ratio >=', a.numerator*10**6//a.denominator/1e6)
print('uniform RMSE ratio >=',isqrt(10**12*m//b)/1e6)
ch=[int(row['option']) for row in DictReader((p/'choice.csv').open())]
assert len(ch)==64 and set(ch)==set(range(8))
assert sum(opts[h][k] for k,h in enumerate(ch))-s['ideal']==s['selected_margin']
print('number of possible selections',8**64)
for rnd in range(31,36):
    root=Path('iterations')/str(rnd)
    data=list(DictReader((root/'axes.csv').open()))
    assert len(data)==8192
    print(rnd,'axis peak regressions',sum(float(row['rpeak'])<float(row['wpeak']) for row in data))
print('All stored result checks passed. To rebuild them from the public coefficients, run independent.py and independent_rms.py.')
