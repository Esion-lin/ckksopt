from decimal import Decimal as D, getcontext
from pathlib import Path
getcontext().prec=83
pi=D("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034")
a=pi/32768
def trig(start):
 x=start
 y=x
 for j in range(2 if start==1 else 3,33,2):
  x=-x*a*a/(j*(j-1))
  y+=x
 return y
c,s=trig(D(1)),trig(a)
x,y=D(1),D(0)
with Path('tmp/twiddle.bin').open('wb') as f:
 for i in range(65536):
  for u in [x,y]:
   f.write(int((u*(1<<104)).to_integral_value()).to_bytes(16,'little',signed=True))
  x,y=c*x-s*y,c*y+s*x
assert abs(x-1)+abs(y)<D("1e-73")
for q in (4503599628353537,4503599627763713):
 print((1<<156)//q)
