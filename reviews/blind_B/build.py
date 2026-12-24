# FCC lattice coordinates (u,v,w) = uX+vF+wZ ; |.|^2 = u^2+v^2+w^2+uv+vw ; all exact integers
import math, random, sys
def N(a): u,v,w=a; return u*u+v*v+w*w+u*v+v*w
NN=[(a,b,c) for a in range(-2,3) for b in range(-2,3) for c in range(-2,3) if N((a,b,c))==1]
assert len(NN)==12
add=lambda p,d:(p[0]+d[0],p[1]+d[1],p[2]+d[2]); sub=lambda p,d:(p[0]-d[0],p[1]-d[1],p[2]-d[2])
def nbrs(S,p): return [add(p,d) for d in NN if add(p,d) in S]
def contacts(S): return sum(len(nbrs(S,p)) for p in S)//2
def cross0(a,b): return a[1]*b[2]==a[2]*b[1] and a[0]*b[2]==a[2]*b[0] and a[0]*b[1]==a[1]*b[0]
def noncol(L):
    for i in range(2,len(L)):
        if not cross0(sub(L[1],L[0]),sub(L[i],L[0])): return True
    return False
def certified(S,seed=None): return len(pinned(S,seed))==len(S)
def pinned(S,seed=None):
    """rule T: ball touching 3 non-collinear pinned balls is pinned.
       seed: a regular octahedron of 6 balls (12 contacts, infinitesimally rigid). rule L: balls of a straight run of contacts between two pinned balls are pinned."""
    if seed is None:
        for p in S:
            hit=None
            for d in NN:               # antipode p+d1+d2 with d1 perpendicular d2 : regular octahedron
                for e in NN:
                    if N(add(d,e))!=2: continue
                    q=add(p,add(d,e))
                    if q not in S: continue
                    eq=[r for r in nbrs(S,p) if N(sub(r,q))==1]
                    if len(eq)==4: hit=[p,q]+eq;break
                if hit: break
            if hit: seed=hit;break
        else: return set()
    P=set(seed); stack=list(seed)
    while stack:
        p=stack.pop()
        for d in NN:
            q=add(p,d)
            if q not in S: continue
            if q not in P:
                L=[r for r in nbrs(S,q) if r in P]
                if len(L)>=3 and noncol(L): P.add(q);stack.append(q);continue
                run=[];r=q
                while r in S and r not in P: run.append(r); r=add(r,d)
                if r in S:
                    for z in run: P.add(z);stack.append(z)
    return P
def info(S):
    deg={p:len(nbrs(S,p)) for p in S}
    B={p for p in S if deg[p]>=3}; comps=[];seen=set()
    for p in B:
        if p in seen: continue
        c=0;st=[p];seen.add(p)
        while st:
            q=st.pop();c+=1
            for r in nbrs(S,q):
                if r in B and r not in seen: seen.add(r);st.append(r)
        comps.append(c)
    s1=all(not(deg[p]==2) or add(*(lambda L:(L[0],L[1]))(nbrs(S,p)))==tuple(2*t for t in p) for p in S)
    return min(deg.values()),s1,sorted(comps,reverse=True)
def rod(S,rows,d,a,b):
    for r in rows:
        for t in range(a,b+1): S.add((r[0]+t*d[0],r[1]+t*d[1],r[2]+t*d[2]))
def family(M,l,k,extra=0):
    """two C-shaped plates (planes w=0,l), one spine of length l, strings along X in the plates, k strings along Z"""
    S=set(); X=(1,0,0);F=(0,1,0);Z=(0,0,1)
    for w in (0,l):
        rod(S,[(0,0,w),(-1,0,w),(-1,1,w-1),(-2,1,w-1)],F,0,M)
        rod(S,[(M,0,w),(M+1,0,w),(M+1,-1,w+1),(M+2,-1,w+1)],F,0,M)
        rod(S,[(0,0,w),(0,0,w-1),(0,-1,w),(0,-1,w-1)],X,-3,M+3)
    S.add((5,1,-1))   # completes one octahedron on the lower X-rod (start of the certificate)
    rod(S,[(1,0,0),(0,0,0),(1,-1,0),(0,-1,0)],Z,-1,l)
    pos=[(u,v) for v in range(4,M+1,2) for u in range(2,M-1,2)]
    if k>len(pos): raise ValueError
    frame=len(S)
    vs=sorted({v for u,v in pos[:k]})
    for v in vs:
        for w in (0,l): rod(S,[(0,v,w)],X,1,M-1)
    for u,v in pos[:k]: rod(S,[(u,v,0)],Z,1,l-1)
    return S,frame
if __name__=="__main__":
    print("n contacts x  certified  mindeg S1ok  #comps  frame  x/sqrt(n)  4n<=9x^2+2x+1")
    for n0 in (300,3000,30000,300000):
        l=round(math.sqrt(n0/8)); k=round(math.sqrt(8*n0)); M=2*math.ceil(math.sqrt(k))+4
        S,fr=family(M,l,k); n=len(S);c=contacts(S);x=c-n
        md,s1,co=info(S)
        print(M,l,k,"|",n,c,x,certified(S),md,s1,len(co),co[:2],fr,round(x/math.sqrt(n),3),4*n<=9*x*x+2*x+1,flush=True)
