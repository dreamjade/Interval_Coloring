"""Deterministic constructive algorithm for the manuscript. Python 3, standard library.
The fast path uses indexed arrays and O(g^2) aggregate GL operations.
"""
from array import array
from collections import deque
import argparse, csv, json, sys, time
def L2(i):
 if i<=1:return 0
 k=(i-1).bit_length()
 return (k+1)*i-(1<<k)
def profile(g,C):
 q=(g-1).bit_length();P=1<<(q-2);D=q+(g>3*P)
 H=[max(L2(i),2*(D*i-C)+L2(g-i)) for i in range(g+1)]
 Q=[x//2 for x in H];ell=[None]+[Q[i]-Q[i-1] for i in range(1,g+1)];r=[0]+[1+ell[i]-ell[i+1] for i in range(1,g)]
 return D,H,ell,r

def audit(g,C):
 D,H,e,r=profile(g,C)
 assert e[1]==0 and e[g]==D,(g,C,'P1')
 assert all(v in (0,1,2) for v in r),(g,C,'P2')
 assert r[1:4]==r[-3:]==[0,1,0],(g,C,'P3',r)
 cuts=[i for i in range(1,g) if r[i]]
 assert all(j-i>=max(r[i],r[j]) for i,j in zip(cuts,cuts[1:])),(g,C,'P4')
 pts=[0]
 for c in cuts:
  while c-pts[-1]>2:pts.append(pts[-1]+1)
  pts.append(c)
 for s,t in zip(pts,pts[1:]):
  if s==0:continue
  if t-s==1:
   c=2*t-1
   if c<g and r[c]:assert e[c]>=e[t]+1,(g,C,'M1',s,t,c,e,r)
  elif t-s==2:
   c=2*s+1
   if any(r[i] for i in range(c,min(c+3,g))):assert e[c]>=e[t] and (e[c]>e[t] or r[c]<=1),(g,C,'M2',s,t,c,e,r)
 return r


def deficit(g):
    q=(g-1).bit_length()
    return q+int(4*g>3*(1<<q) and g<(1<<q))


def capacity(g,x,y):
    return 2 if x+y<g-1 else int(x+y==g-1)


def block_gl(g,r,fast=True):
    """Return block endpoints, colored edge occurrences, and operation counts.
    Edges are [cut, block-start, block-start]. Internal edges are encoded as loops.
    The slow path is the identical greedy rule with a backwards linear scan.
    """
    cuts=[c for c in range(1,g) if r[c]]
    pts=[0]
    for c in cuts:
        while c-pts[-1]>2: pts.append(pts[-1]+1)
        pts.append(c)
    sizes=[t-s for s,t in zip(pts,pts[1:])]; K=len(sizes)
    C=[[0]*K for _ in cuts]; edges=[]
    probes=visits=pushes=pops=0; first=0
    for k,b in enumerate(sizes):
        s,t=pts[k:k+2]
        inside=capacity(g,s,s+1) if b==2 else 0
        rem=[sum(capacity(g,x,y) for x in range(pts[p],pts[p+1]) for y in range(s,t)) for p in range(k)]
        # Stack represents nonexhausted columns with start <= current a(c).
        stack=[]; frontier=0
        while first<len(cuts) and cuts[first]<=s: first+=1
        for j in range(first,len(cuts)):
            c=cuts[j]; R=r[c]; row=C[j]; visits+=1
            dm=R*(max(0,c-2*s)-max(0,c-2*t))
            d=min(inside,R*b,dm,2*R*b-dm); inside-=d
            need=2*R*b-dm-d; u=dm-d
            assert need>=0 and 0<=u<=2*R*b
            edges.extend([c,s,s] for _ in range(d))
            if fast:
                a=min(s,c-s)
                while frontier<k and pts[frontier]<=a:
                    if rem[frontier]: stack.append(frontier); pushes+=1
                    frontier+=1
                skipped=[]
                while need and stack:
                    p=stack[-1]; probes+=1
                    x=min(need,rem[p],row[p])
                    if x:
                        row[p]-=x; rem[p]-=x; need-=x
                        edges.extend([c,pts[p],s] for _ in range(x))
                    if not rem[p]: stack.pop(); pops+=1
                    elif need:  # row[p]==0; only this color cannot use p
                        skipped.append(stack.pop()); pops+=1
                while skipped: stack.append(skipped.pop()); pushes+=1
            else:
                for p in range(k-1,-1,-1):
                    if not need: break
                    probes+=1
                    x=min(need,rem[p],row[p]); row[p]-=x; rem[p]-=x; need-=x
                    edges.extend([c,pts[p],s] for _ in range(x))
            assert not need,(g,c,s,'greedy')
            row[k]=u
            if c==t: assert u==0
    return pts,edges,dict(visits=visits,probes=probes,pushes=pushes,pops=pops)


def pair_and_color(edges, incidences, colors, neighbors, force=-1):
    """Two disjoint pairings on local half-edge indices; alternate on paths/cycles.
    colors/neighbors are integer bucket keys. force is a local index forced to 0.
    """
    m=len(incidences); A=[-1]*m; B=[-1]*m
    for keys, pairs in ((colors,A),(neighbors,B)):
        pending=[-1]*(max(keys,default=-1)+1)
        for i,key in enumerate(keys):
            j=pending[key]
            if j<0: pending[key]=i
            else: pairs[i]=j; pairs[j]=i; pending[key]=-1
        if pairs is A: assert all(v==-1 for v in pending)
    labels=[-1]*m
    def run(i):
        if labels[i]>=0:return
        labels[i]=0; todo=[i]
        while todo:
            v=todo.pop()
            for w in (A[v],B[v]):
                if w<0:continue
                if labels[w]<0:labels[w]=1-labels[v];todo.append(w)
                else:assert labels[w]!=labels[v]
    if force>=0:run(force)
    for i in range(m):run(i)
    return labels


def split_gl(g,pts,edges):
    # Internal loops are already fixed between the two distinct block members.
    # Keep all ordinary halfedge IDs; index 2*e+slot, slot 0 or 1 maps to edge[1:3].
    sizes=[0]*g
    for s,t in zip(pts,pts[1:]):sizes[s]=t-s
    inc=[[] for _ in range(g)]; special=[[] for _ in range(g)]; pairs=[]
    special_flag=[False]*len(edges)
    for i,(c,x,y) in enumerate(edges):
        if x==y:
            assert sizes[x]==2;edges[i][2]=x+1;continue
        inc[x].append(2*i);inc[y].append(2*i+1)
        if sizes[x]==sizes[y]==2 and x+y==g-2:
            special_flag[i]=True;special[x].append(i);special[y].append(i)
            pairs.append((x,y,i))
    for s in pts[:-1]:
        if sizes[s]==1:continue
        hs=inc[s]; cs=[]; ns=[]; force=-1
        for j,h in enumerate(hs):
            i,slot=divmod(h,2);e=edges[i];cs.append(e[0]);ns.append(g if special_flag[i] else e[2-slot])
            if special_flag[i] and len(special[s])==1:force=j
        labels=pair_and_color(edges,hs,cs,ns,force)
        for h,z in zip(hs,labels):i,slot=divmod(h,2);edges[i][1+slot]=s+z
    for s in pts[:-1]:
        ids=special[s]
        assert len(ids)<=2
        if len(ids)==2:
            i,j=ids
            if edges[i][1]<s:continue # process at smaller original block only
            assert edges[i][0]==edges[j][0]
            if any(capacity(g,edges[v][1],edges[v][2])==0 for v in ids):
                edges[i][2],edges[j][2]=edges[j][2],edges[i][2]
    return edges


def verify_side(g,r,edges):
    deg=[array('I',[0])*g for _ in range(g)]
    used=[array('I',[0])*g for _ in range(g)]
    for c,x,y in edges:
        assert 0<=x<y<c and r[c]
        deg[c][x]+=1;deg[c][y]+=1;used[x][y]+=1
        assert used[x][y]<=capacity(g,x,y)
    for c in range(1,g):
        assert all(v==2*r[c] for v in deg[c][:c])
        assert not any(deg[c][c:])


def regular_factors(g,edges,d):
    """Decompose a 2d-regular multigraph via Euler orientation and bipartite HK.
    Edges are (x,y), loops and parallel occurrences permitted.
    """
    if not d:assert not edges;return []
    assert len(edges)==g*d
    if d==1:return [edges]
    inc=[[] for _ in range(g)]
    for i,(x,y) in enumerate(edges):inc[x].append(i);inc[y].append(i)
    seen=bytearray(len(edges)); adj=[[] for _ in range(g)]; target=[0]*len(edges)
    for root in range(g):
        v=root
        while True:
            while inc[v] and seen[inc[v][-1]]:inc[v].pop()
            if not inc[v]:break
            e=inc[v].pop();seen[e]=1;x,y=edges[e];w=y if v==x else x
            adj[v].append(e);target[e]=w;v=w
        assert v==root
    assert all(len(a)==d for a in adj)
    if d==2:
        # Pair each two-edge star at both bipartite endpoints, then alternate
        # on the resulting cycles. This is linear, rather than a general HK call.
        source=[0]*len(edges)
        for x,ids in enumerate(adj):
            for e in ids:source[e]=x
        labels=pair_and_color(edges,range(len(edges)),source,target)
        result=[[],[]]
        for e,z in enumerate(labels):result[z].append(edges[e])
        assert all(len(F)==g for F in result)
        return result
    live=bytearray(b'\x01')*len(edges); result=[]
    sys.setrecursionlimit(max(sys.getrecursionlimit(),2*g+100))
    for _ in range(d):
        mate=[-1]*g; rev=[-1]*g; dist=[0]*g; INF=g+1
        def bfs():
            queue=deque(); end=INF
            for x in range(g):
                dist[x]=0 if mate[x]<0 else INF
                if mate[x]<0:queue.append(x)
            while queue:
                x=queue.popleft()
                if dist[x]>=end:continue
                for e in adj[x]:
                    if not live[e]:continue
                    y=target[e];z=rev[y]
                    if z<0:end=dist[x]+1
                    elif dist[z]==INF:dist[z]=dist[x]+1;queue.append(z)
            return end
        count=0
        while count<g:
            end=bfs();assert end<INF
            ptr=[0]*g
            def dfs(x):
                while ptr[x]<len(adj[x]):
                    e=adj[x][ptr[x]];ptr[x]+=1
                    if not live[e]:continue
                    y=target[e];z=rev[y]
                    if (z<0 and dist[x]+1==end) or (z>=0 and dist[z]==dist[x]+1 and dfs(z)):
                        mate[x]=e;rev[y]=x;return True
                dist[x]=INF;return False
            for x in range(g):
                if mate[x]<0 and dfs(x):count+=1
        factor=[]
        for e in mate:assert live[e];live[e]=0;factor.append(edges[e])
        result.append(factor)
    return result


def odd_packing(g,fast=True,check=True):
    if g<=3:return [],dict(visits=0,probes=0,pushes=0,pops=0)
    if g==5:return [(2,[(0,1),(0,1),(2,3),(3,4),(2,4)])],dict(visits=0,probes=0,pushes=0,pops=0)
    D=deficit(g); sides=[]; stats=dict(visits=0,probes=0,pushes=0,pops=0)
    for C in (g*D//2,(g*D+1)//2):
        r=audit(g,C) if check else profile(g,C)[-1]
        pts,E,counters=block_gl(g,r,fast)
        for key in stats:stats[key]+=counters[key]
        split_gl(g,pts,E)
        if check:verify_side(g,r,E)
        sides.append((r,E))
    buckets=[[] for _ in range(g)]
    for c,x,y in sides[0][1]:buckets[c].append((x,y))
    for c,x,y in sides[1][1]:buckets[g-c].append((g-1-y,g-1-x))
    result=[]
    for c in range(1,g):
        r=sides[0][0][c]
        if r:
            result.extend((c,F) for F in regular_factors(g,buckets[c],r))
    assert len(result)==g-1-D
    return result,stats


def packing(g,fast=True,check=True):
    u=g; k=0
    while u%2==0:u//=2;k+=1
    factors,stats=odd_packing(u,fast,check)
    h=u
    for _ in range(k):
        factors=[(2*c,[(2*x+b,2*y+b) for x,y in F for b in (0,1)]) for c,F in factors]
        for c in range(1,h):
            factors.append((2*c,[(2*z,2*((c-1-z)%h)+1) for z in range(h) for _ in range(2)]))
        h*=2
    assert len(factors)==g-1-deficit(g)
    return factors,stats


def construct(n,fast=True,check=True):
    """Return (maximum span, explicit symmetric edge-color matrix, counters)."""
    if n<2 or n%2:raise ValueError('n must be positive and even')
    g=n//2; D=deficit(g); factors,stats=packing(g,fast,check)
    # Each unordered group pair has two unused occurrences before extra packing.
    left=[bytearray([2])*g for _ in range(g)]
    for c,F in factors:
        for x,y in F:
            if x>y:x,y=y,x
            assert x<y and left[x][y];left[x][y]-=1
    remain=[(x,y) for x in range(g) for y in range(x+1,g) for _ in range(left[x][y])]
    for k in range(g):
        F=[]
        for z in range(g):
            w=(k-z)%g
            if z==w:F.append((z,z))
            elif z<w:F.extend([(z,w),(z,w)])
        factors.append((k+1 if k<g-1 else 0,F))
    factors.extend((0,F) for F in regular_factors(g,remain,D))
    assert len(factors)==n-1
    # Split factors first by increasing cut. Non-split factors follow.
    factors.sort(key=lambda t:t[0] if t[0] else g)
    R=2*g-2-D
    cuts=[c for c,F in factors];assert sum(bool(c) for c in cuts)==R
    E=[]; inc=[[] for _ in range(g)]
    for f,(c,F) in enumerate(factors):
        for x,y in F:
            i=len(E);E.append([f,2*x,2*y]);inc[x].append(2*i);inc[y].append(2*i+1)
    # Sequential complete-graph detachment. Each color and neighbor bucket even.
    for v in range(g):
        hs=inc[v];cs=[];ns=[]
        for h in hs:
            i,b=divmod(h,2);cs.append(E[i][0]);ns.append(E[i][2-b])
        labels=pair_and_color(E,hs,cs,ns)
        for h,z in zip(hs,labels):i,b=divmod(h,2);E[i][1+b]=2*v+z
    colors=[array('I',[0])*n for _ in range(n)]
    for f,x,y in E:
        c=cuts[f];col=f+1
        if c:
            assert (x<2*c)==(y<2*c)
            if x>=2*c:col+=n-1
        assert x!=y and not colors[x][y];colors[x][y]=colors[y][x]=col
    W=n-1+R
    if check:verify_coloring(colors,W)
    return W,colors,stats


def verify_coloring(colors,W):
    n=len(colors);stamp=[-1]*(W+1);used=bytearray(W+1)
    for i,row in enumerate(colors):
        lo=W+1;hi=0
        for j,c in enumerate(row):
            if i==j:assert c==0;continue
            assert 1<=c<=W and c==colors[j][i] and stamp[c]!=i,(n,i,j,c)
            stamp[c]=i;used[c]=1;lo=min(lo,c);hi=max(hi,c)
        assert hi-lo==n-2,(n,i,lo,hi)
    assert all(used[1:]);assert W==2*n-3-deficit(n//2)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('n',type=int);p.add_argument('--output',help='CSV of u,v,color (0-based vertices)');p.add_argument('--slow',action='store_true');args=p.parse_args()
    t=time.perf_counter();W,A,S=construct(args.n,not args.slow);elapsed=time.perf_counter()-t
    if args.output:
        with open(args.output,'w',newline='') as f:
            out=csv.writer(f);out.writerow(['u','v','color']);out.writerows((i,j,A[i][j]) for i in range(args.n) for j in range(i+1,args.n))
    print(json.dumps(dict(n=args.n,W=W,seconds=elapsed,verified=True,**S)))
