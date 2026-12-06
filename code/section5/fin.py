import mpmath as mp
from math import comb
mp.mp.dps=30
def lff(v,r): # log falling factorial
    return mp.loggamma(v+1)-mp.loggamma(v-r+1)
def quot(n,s):
    N=n+s; L=2*s
    lp0=sum(mp.log(1-mp.mpf(i)/N)-mp.log(1-mp.mpf(i)/(3*N)) for i in range(L))
    terms=[]
    for k in range(0,s//2+1):
        lt=lp0+k*mp.log(mp.mpf(2)/3)+lff(s,2*k)-mp.loggamma(k+1)-lff(n-s+k,k)
        terms.append(lt)
    m=max(terms); w=[mp.e**(t-m) for t in terms]
    S=sum(w)
    return mp.e**m*S, sum(k*w[k] for k in range(len(w)))/S
def pk(N,L,k):
    return mp.e**(lff(N,L-k)+(L-k)*mp.log(3)-mp.loggamma(k+1)-mp.loggamma(L-2*k+1)-mp.log(mp.binomial(3*N,L)))
print('pk(2000,60)',[mp.nstr(pk(2000,60,k),5) for k in range(4)])
for n,s in [(16384,128),(16385,257),(1048576,1024),(67108864,12*8192)]:
    P,mean=quot(n,s); print('quot',n,s,mp.nstr(P,10),mp.nstr(mean,8))
def polymul(a,b,d):
    c=[mp.mpf(0)]*(d+1)
    for i,x in enumerate(a):
        if x==0: continue
        for j in range(0,d+1-i):
            c[i+j]+=x*b[j]
    return c
def Zpoly(n,d,theta):
    base=[mp.mpf(6)/mp.factorial(3+j)*theta**j for j in range(d+1)]
    res=[mp.mpf(1)]+[mp.mpf(0)]*d
    e=n
    while e:
        if e&1: res=polymul(res,base,d)
        e>>=1
        if e: base=polymul(base,base,d)
    return res
def target_mean(n,s):
    th=mp.mpf(4*s)/n
    Zn=Zpoly(n,s,th); Zn1=Zpoly(n-1,s,th)
    return n*(mp.mpf(6)/120*th**2)*Zn1[s-2]/Zn[s]
for n,s in [(16384,128),(16385,257)]:
    print('target',n,s,mp.nstr(target_mean(n,s),8))
