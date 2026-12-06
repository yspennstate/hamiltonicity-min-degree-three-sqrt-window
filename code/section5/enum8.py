import itertools, sys
N=8
def cubic_graphs(N):
    out=[]
    deg=[0]*N; edges=[]
    adj=[set() for _ in range(N)]
    def rec():
        # find first vertex with deg<3
        v=next((i for i in range(N) if deg[i]<3),None)
        if v is None: out.append(frozenset(edges)); return
        lo=max([u for u in adj[v] if u>v],default=v)
        for u in range(v+1,N):
            if deg[u]<3 and u not in adj[v] and u>lo:
                deg[v]+=1;deg[u]+=1;adj[v].add(u);adj[u].add(v);edges.append((v,u))
                rec()
                edges.pop();adj[v].discard(u);adj[u].discard(v);deg[v]-=1;deg[u]-=1
    rec(); return out
G=cubic_graphs(N); print('cubic graphs',len(G))
def ham_respect(E,arcs):
    # directed Ham cycle containing arcs (u->v) in direction
    adj={i:set() for i in range(N)}
    for (a,b) in E: adj[a].add(b); adj[b].add(a)
    forced_next={u:v for u,v in arcs}; forced_prev={v:u for u,v in arcs}
    def ok(u,v): # step u->v allowed
        if u in forced_next and forced_next[u]!=v: return False
        if v in forced_prev and forced_prev[v]!=u: return False
        return True
    path=[0]; used={0}
    def rec():
        u=path[-1]
        if len(path)==N: return 0 in adj[u] and ok(u,0)
        for v in adj[u]:
            if v not in used and ok(u,v):
                used.add(v); path.append(v)
                if rec(): return True
                path.pop(); used.discard(v)
        return False
    return rec()
def ham_undirected(n,E):
    adj={i:set() for i in range(n)}
    for (a,b) in E: adj[a].add(b); adj[b].add(a)
    path=[0]; used={0}
    def rec():
        u=path[-1]
        if len(path)==n: return 0 in adj[u]
        for v in adj[u]:
            if v not in used:
                used.add(v); path.append(v)
                if rec(): return True
                path.pop(); used.discard(v)
        return False
    return rec()
shapes={'one edge':[[0,1]],'two disjoint':[[0,1],[2,3]],'2-path':[[0,1,2]]}
for name,paths in shapes.items():
    comp={}; c=0
    inpath=set(x for p in paths for x in p)
    for p in paths:
        for x in p: comp[x]=c
        c+=1
    for v in range(N):
        if v not in inpath: comp[v]=c; c+=1
    n=c
    marked=set()
    arcs=[]
    for p in paths:
        for a,b in zip(p,p[1:]): marked.add((min(a,b),max(a,b))); arcs.append((a,b))
    lifts=0; quots={}; hamlifts=0; bad=0
    for E in G:
        if not marked<=E: continue
        free=[e for e in E if e not in marked]
        qe=[]; okk=True
        for a,b in free:
            ca,cb=comp[a],comp[b]
            if ca==cb: okk=False;break
            qe.append((min(ca,cb),max(ca,cb)))
        if not okk or len(set(qe))<len(qe): continue
        lifts+=1; key=frozenset(qe); quots[key]=quots.get(key,0)+1
        h=ham_respect(E,arcs)
        if h:
            hamlifts+=1
            if not ham_undirected(n,list(key)): bad+=1
    print(name,'lifts',lifts,'quotients',len(quots),'mult',set(quots.values()),'ham lifts',hamlifts,'violations',bad)
