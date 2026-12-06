# Enumerate all simple graphs with a given degree multiset up to isomorphism, via 2-switch BFS
# (all realizations of a degree sequence are connected under 2-switches), with |Aut|.
import networkx as nx, itertools, sys, json
from networkx.algorithms.isomorphism import GraphMatcher
from math import factorial
def havel_hakimi(deg):
    return nx.havel_hakimi_graph(deg)
def inv(G):
    # strong-ish invariant: per-vertex (deg, triangles, sorted nbr degs, BFS layer sizes)
    tri=nx.triangles(G)
    per=[]
    for v in G:
        L=nx.single_source_shortest_path_length(G,v)
        layers=[0]*(len(G)+1)
        for d in L.values(): layers[d]+=1
        per.append((G.degree(v),tri[v],tuple(sorted(G.degree(u) for u in G[v])),tuple(layers),
                    tuple(sorted(tri[u] for u in G[v]))))
    return tuple(sorted(per))
def nm(a,b): return a['d']==b['d']
def classes(deg):
    if not nx.is_graphical(deg): return []
    G0=havel_hakimi(deg)
    if G0 is None: return []
    reps={}  # inv -> list of graphs
    out=[]
    def add(G):
        key=inv(G)
        for H in reps.get(key,[]):
            if nx.is_isomorphic(G,H): return False
        reps.setdefault(key,[]).append(G); out.append(G); return True
    add(G0); i=0
    while i<len(out):
        G=out[i]; i+=1
        E=list(G.edges())
        for (a,b),(c,d) in itertools.combinations(E,2):
            if len({a,b,c,d})<4: continue
            for (x,y),(z,w) in (((a,c),(b,d)),((a,d),(b,c))):
                if G.has_edge(x,y) or G.has_edge(z,w): continue
                H=G.copy(); H.remove_edge(a,b); H.remove_edge(c,d); H.add_edge(x,y); H.add_edge(z,w)
                add(H)
    return out
def aut(G):
    return sum(1 for _ in GraphMatcher(G,G).isomorphisms_iter())
if __name__=='__main__':
    res={}
    for N in (8,10,12):
        cl=classes([3]*N)
        tot=0; data=[]
        for G in cl:
            a=aut(G); tot+=factorial(N)//a
            data.append({'edges':[list(e) for e in G.edges()],'aut':a})
        print(N,'classes',len(cl),'labelled total',tot,flush=True)
        res[N]=data
    json.dump(res,open('cubic_reps.json','w'))
