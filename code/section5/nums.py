from fractions import Fraction as F
from math import comb, factorial, lgamma, log, exp
import mpmath as mp
mp.mp.dps=40
def q(j): return F(6,factorial(3+j))
def Zs(n,smax):
    # Z_t for t=0..smax via power of generating poly
    poly=[q(j) for j in range(smax+1)]
    res=[F(1)]+[F(0)]*smax
    for _ in range(n):
        new=[F(0)]*(smax+1)
        for i,a in enumerate(res):
            if a==0: continue
            for j in range(smax+1-i):
                new[i+j]+=a*poly[j]
        res=new
    return res
mx=0
for n,s in [(40,6),(60,10),(80,9),(100,12)]:
    Z=Zs(n,s)
    Zm=Zs(n-1,s)
    rz=[ (Z[t-1]/Z[t])/F(4*t,n-t+1) for t in range(1,s+1)]
    for h in range(1,5):
        P=sum(q(j)*Zm[s-j] for j in range(h,s+1))/Z[s]
        r=P/F(s,n-s+1)**h
        mx=max(mx,float(r))
    print(n,s,'max Zratio frac',float(max(rz)),'tail max so far',mx)
# (6,2) exact simplicity
Z2=6*q(2)+15*q(1)**2
df=1
for i in range(19,0,-2): df*=i
Psimple=F(537*6**6,1)/(Z2*df)
print('(6,2) P(simple) target',float(Psimple), 'MC',58259/2e6)
print('--- Zratio per t')
for n,s in [(40,6),(60,10),(80,9),(100,12)]:
    Z=Zs(n,s)
    print(n,s,[round(float((Z[t-1]/Z[t])/F(4*t,n-t+1)),3) for t in range(1,s+1)])
