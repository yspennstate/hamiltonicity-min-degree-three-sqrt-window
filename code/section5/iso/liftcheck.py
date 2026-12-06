# Per-isomorphism-class lift multiplicity check.
# Observed: weighted count of (C, marks) in E whose quotient has invariant I (from marksq C program).
# Expected: sum over quotient classes Q with invariant I of N! 6^b 30^k / |Aut Q|.
import sys, subprocess, collections, pickle, os
sys.path.insert(0,'.')
from isoclasses import classes, aut
from math import factorial
def inv_str(G):
    n=G.number_of_nodes(); nodes=list(G.nodes()); idx={v:i for i,v in enumerate(nodes)}
    A=[[0]*n for _ in range(n)]
    for a,b in G.edges(): A[idx[a]][idx[b]]=A[idx[b]][idx[a]]=1
    dg=[sum(r) for r in A]
    tr=[sum(1 for j in range(n) if A[i][j] for l in range(j+1,n) if A[i][l] and A[j][l]) for i in range(n)]
    out=[]
    for v in range(n):
        nb=[u for u in range(n) if A[v][u]]
        nd=sorted(dg[u] for u in nb); nt=sorted(tr[u] for u in nb)
        dist=[-1]*n; dist[v]=0; q=[v]
        for x in q:
            for u in range(n):
                if A[x][u] and dist[u]<0: dist[u]=dist[x]+1; q.append(u)
        lay=[0]*(n+1)
        for d in dist:
            if d>=0: lay[d]+=1
        out.append(f"{dg[v]},{tr[v]},[{''.join(f'{x}.' for x in nd)}],[{''.join(f'{x}.' for x in lay)}],[{''.join(f'{x}.' for x in nt)}]")
    return ''.join(s+';' for s in sorted(out))
obs=collections.Counter()
for N,smax in [(8,3),(10,4),(12,4)]:
    p=subprocess.Popen(f"python3 dump.py {N} | ./marksq {smax} q",shell=True,stdout=subprocess.PIPE,text=True)
    for line in p.stdout:
        if not line.startswith('Q '): continue
        _,n_,s,k,w,inv=line.rstrip('\n').split(' ',5)
        obs[(int(n_),int(s),int(k),inv)]+=int(w)
    p.wait()
print('observed buckets',len(obs),flush=True)
exp=collections.Counter(); ncls=collections.Counter(); totcls=0
for N,smax in [(8,3),(10,4),(12,4)]:
    for s in range(smax+1):
        n=N-s
        for k in range(s//2+1):
            b=s-2*k
            cl=classes([5]*k+[4]*b+[3]*(n-s+k))
            totcls+=len(cl)
            for G in cl:
                key=(N,s,k,inv_str(G))
                exp[key]+=factorial(N)*6**b*30**k//aut(G); ncls[key]+=1
print('total quotient classes',totcls,'buckets',len(exp),'singleton buckets',sum(1 for v in ncls.values() if v==1))
bad=[k for k in set(obs)|set(exp) if obs[k]!=exp[k]]
print('mismatched buckets',len(bad))
for k in bad[:10]: print(k[:3],obs[k],exp[k],ncls[k])
print('sum observed',sum(obs.values()),'sum expected',sum(exp.values()))
