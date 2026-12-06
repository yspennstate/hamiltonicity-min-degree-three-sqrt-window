import sys
sys.path.insert(0,'.')
from isoclasses import classes, aut
from math import factorial
tot=0
rows=[]
for N,smax in [(8,3),(10,4),(12,4)]:
    for s in range(smax+1):
        n=N-s
        for k in range(s//2+1):
            b=s-2*k
            deg=[5]*k+[4]*b+[3]*(n-s+k)
            cl=classes(deg)
            if not cl: continue
            lab=sum(factorial(n)//aut(G) for G in cl)
            tot+=len(cl); rows.append((N,s,k,len(cl),lab))
            print(N,s,k,'classes',len(cl),'labelled',lab,flush=True)
print('profiles',len(rows),'total classes',tot)
print('total excluding s=0',sum(r[3] for r in rows if r[1]>0))
