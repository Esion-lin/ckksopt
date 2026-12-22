from common_math import *
pairs=[list(map(int,t.split())) for t in (p/'family-input.txt').read_text().splitlines()]
assert [i for i,v in pairs]==list(range(d))
vals=[v for i,v in pairs]
assert max(map(abs,vals))<=1024
v=list(zip(vals[::2],vals[1::2]))
row=3072
# Direct twelve ideal butterfly levels (no closed form).
z=[times(a,U) for a in v]
for j in range(12):
    m=n>>j
    for off in range(0,n,m):
        for b in range(m//2):
            u=off+b;t=u+m//2
            w=roots[(-pow(5,b,4*m)*(S//m))%65536]
            z[u],z[t]=add(z[u],z[t]),mul(w,sub(z[u],z[t]))
target=[div(times(a,17592165072905),1<<61) for a in z]
print('butterflies completed',flush=True)
def apply(l,v):
    N=n<<l
    out=[(0,0)]*N
    for k,raw in entries(p,'R',l):
        h=fft(raw,Q[l])
        for r,a in enumerate(h):out[r]=add(out[r],mul(a,v[(r+k)%n]))
    return out
u=apply(1,apply(0,[times(a,U) for a in v]))
err=[(u[i][0]+u[i+n][1]-target[i][0],u[i][1]+u[i+n][0]-target[i][1]) for i in range(n)]
ref=max(abs(t) for xy in err for t in xy)
print('R1 peak (T/2, unscaled input)',ref/U,flush=True)
# Only four rows before the fold are needed for a single monitored output.
points=[row+t*n for t in range(4)]
A={r+k:(0,0) for r in points for k in range(64)}
for k,raw in entries(p,'W',0):
    h=fft(raw,Q[0])
    for i in A:A[i]=add(A[i],mul(h[i],times(v[(i+k)%n],U)))
print('A ready',flush=True)
contrib=[]
for path in paths:
    col=[]
    for k,raw in entries(path,'W',1):
        col.append(sum(mul(eval_one(raw,i,Q[1]),A[i+k])[t%2] for t,i in enumerate(points)))
    contrib.append(col)
    print(path,'fixed-output signed excess',(sum(col)-target[row][0])/U,flush=True)
from csv import DictReader
choice=[int(r['option']) for r in DictReader((p/'choice.csv').open())]
sel=sum(contrib[h][k] for k,h in enumerate(choice))-target[row][0]
mins=[min(x) for x in zip(*contrib)]
low=sum(mins)-target[row][0]
# A deliberately loose envelope per output coordinate.
pad=1<<(bits-80)
floor6=(low-pad)*1000000//(ref+pad)
assert floor6>9500000
report=dict(row=row,bits=bits,denominator=U,common_bound_floor_1e6=floor6,
   baseline=ref,worst_choice_signed_margin=low,selected_margin=sel,ideal=target[row][0],
   envelope=pad,input_scale=2048,one_sided_contributions=contrib)
(p/'independent.json').write_text(json.dumps(report,indent=1)+'\n')
print('bound',floor6/1e6,'selected row / baseline peak',sel/ref,'full normalized reference peak',ref/U/1024,'common signed error',low/U/1024,flush=True)
