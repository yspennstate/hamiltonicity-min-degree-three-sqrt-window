import numpy as np
from math import factorial,log
def Zpoly(n,d,th):
    base=np.array([6/factorial(3+j)*th**j if j<150 else 0.0 for j in range(d+1)])
    res=np.zeros(d+1); res[0]=1; lr=0.0; lb=0.0
    e=n
    while e:
        if e&1:
            res=np.convolve(res,base)[:d+1]; lr+=lb; m=res.max(); res/=m; lr+=log(m)
        e>>=1
        if e:
            base=np.convolve(base,base)[:d+1]; lb*=2; m=base.max(); base/=m; lb+=log(m)
    return res,lr
def tm(n,s):
    th=4*s/n
    a,la=Zpoly(n,s,th); b,lb=Zpoly(n-1,s,th)
    return n*(6/120*th**2)*np.exp(lb-la)*b[s-2]/a[s]
for n,s in [(16384,128),(16385,257),(1048576,1024)]: print(n,s,tm(n,s))
