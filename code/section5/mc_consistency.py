# Internal-consistency check of the paper's Monte Carlo figures (Sec. 5, Table 2), using only reported numbers
# plus exact finite predictions computed in fin.py/tgt.py. Poisson approximation Var(K5) ~ mean.
from math import exp, sqrt
def janson(n,s,k): L=1+(2*s+k)/(3*n+s); return exp(-L-L*L)
print("Janson finite rate (16384,128), k~0.78/0.65:", round(janson(16384,128,0.78),5), round(janson(16384,128,0.65),5), "reported 0.1331 / 0.1348")
rows=[ # n,s,ens,pre_mean,pre_se,simple,post_mean,post_se, accepted_known
 (16384,128,'T',0.7841,0.0043,5667,0.7965,0.0117,None),
 (16384,128,'Q',0.6550,0.0049,3579,0.6505,0.0131,26553),
 (16385,257,'T',3.0948,0.0113,3015,3.1254,0.0319,None),
 (16385,257,'Q',2.6571,0.0275,445,2.5798,0.0742,None)]
for n,s,e,pm,pse,S,qm,qse,acc in rows:
    if acc is None: acc=S/janson(n,s,pm)
    print(f"{n} {s} {e}: accepted~{acc:.0f}  pre SE pred {sqrt(pm/acc):.4f} (rep {pse})  post SE pred {sqrt(qm/S):.4f} (rep {qse})")
print("2^20 target SE pred", round(sqrt(0.79923/225100),5), "rep 0.00188;  quotient", round(sqrt(0.66452/141452),5), "rep 0.00217")
print("26553/51750 =", round(26553/51750,5), "exact 0.513166, z =", round((26553/51750-0.513166)/sqrt(0.513166*(1-0.513166)/51750),2))
print("IS z =", round((2.0001221-1.9998514)/0.0001230,2))
