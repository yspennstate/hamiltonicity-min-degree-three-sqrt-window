from functools import lru_cache
from itertools import combinations
from math import factorial
@lru_cache(None)
def g(d):  # labelled simple graphs with degree seq d (tuple sorted desc)
    d=list(d)
    while d and d[-1]==0: d.pop()
    if not d: return 1
    d0=d[0]; rest=d[1:]
    if d0>len(rest): return 0
    tot=0
    for S in combinations(range(len(rest)),d0):
        r=list(rest)
        ok=True
        for i in S:
            r[i]-=1
            if r[i]<0: ok=False;break
        if ok: tot+=g(tuple(sorted(r,reverse=True)))
    return tot
grand=0; prof=0
for N,smax in [(8,3),(10,4),(12,4)]:
    for s in range(0,smax+1):
        n=N-s
        for k in range(0,s//2+1):
            b=s-2*k
            deg=[5]*k+[4]*b+[3]*(n-s+k)
            # number of labelled graphs on [n] with this multiset of degrees
            from math import comb
            Om=g(tuple(deg))*factorial(n)//(factorial(k)*factorial(b)*factorial(n-s+k))
            if Om==0: continue
            prof+=1
            inst=Om*factorial(N)*6**b*30**k//factorial(n)
            grand+=inst
            print(N,s,k,Om,inst)
print('profiles',prof,'total',grand)
