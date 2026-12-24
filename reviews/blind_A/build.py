# Blind study 1: explicit rigid clusters with n + O(sqrt n) contacts (FCC sites).
# Coordinates: integer triple (X,Y,Z)=(2s,2t,z), all three of equal parity.
# Euclidean position = (X/2, Y/2, Z/sqrt2).  4*dist^2 = dX^2+dY^2+2dZ^2 (>=4 for distinct sites).
import itertools, math, sys
import numpy as np
NB=[(2,0,0),(-2,0,0),(0,2,0),(0,-2,0)]+[(a,b,c) for a in(1,-1) for b in(1,-1) for c in(1,-1)]
def P(s,t,z): return (int(round(2*s)),int(round(2*t)),int(z))
def valid(p): return (p[0]-p[2])%2==0 and (p[1]-p[2])%2==0
def build(M,c,h,ext=0):
    S=2*c+4; F=[]
    def add(L,s,t,z):
        p=P(s,t,z); assert valid(p),p; L.append(p)
    for t in range(-1,M+2):
        for s in (0,-1): add(F,s,t,0)
    for k in range(0,M+2):
        for s in (-0.5,-1.5): add(F,s,k-0.5,-1)
    for bottom in (True,False):
        for s in range(-1,S+1):
            for t in ((0,-1) if bottom else (M,M+1)): add(F,s,t,0)
        for k in range(0,S+1):
            for t in ((-0.5,-1.5) if bottom else (M+0.5,M+1.5)): add(F,k-0.5,t,-1)
    add(F,-0.5,-0.5,1); add(F,-0.5,M+0.5,1)
    for i in range(1,h+1):
        for (ss,tt) in (((-0.5,0.5),(-0.5,-1.5)),((S-0.5,S+0.5),(-0.5,-1.5)),((-0.5,0.5),(M+0.5,M+1.5)),((S-0.5,S+0.5),(M+0.5,M+1.5))):
            for s in ss:
                for t in tt: add(F,s,t,2*i-1)
        for (ss,tt) in (((0,1),(0,-1)),((S-1,S),(0,-1)),((0,1),(M,M+1)),((S-1,S),(M,M+1))):
            for s in ss:
                for t in tt: add(F,s,t,2*i)
    Fd=dict.fromkeys(F); k=M+1; added=0
    while added<ext:
        for (s,t,z) in ((-0.5,k+0.5,-1),(-1.5,k+0.5,-1),(-1,k+1,0),(0,k+1,0)):
            p=P(s,t,z)
            if p not in Fd and added<ext: Fd[p]=None; added+=1
        k+=1
    R=[]; C=[]
    for i in range(1,h+1):
        for s in range(2,S-1):
            add(R,s,0,2*i); add(R,s,M,2*i)
    for i in range(0,h+1):
        for s in range(3,2*c+2,2):
            for t in range(1,M): add(C,s,t,2*i)
    return list(Fd),R,C,S
def det3(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]))
def analyze(M,c,h,ext=0,svd=False,verbose=True):
    F,R,C,S=build(M,c,h,ext)
    allp=F+R+C; idx={p:i for i,p in enumerate(allp)}
    assert len(idx)==len(allp),"duplicate site"
    n=len(allp); nF=len(F)
    adj=[[] for _ in range(n)]
    for p,i in idx.items():
        for d in NB:
            j=idx.get((p[0]+d[0],p[1]+d[1],p[2]+d[2]))
            if j is not None: adj[i].append(j)
    deg=[len(a) for a in adj]; e=sum(deg)//2; x=e-n
    # --- frame infinitesimal rigidity certificate: rigid octahedron seed + 3-valent additions
    seed=[idx[P(*q)] for q in [(0,0,0),(-1,0,0),(0,-1,0),(-1,-1,0),(-.5,-.5,-1),(-.5,-.5,1)]]
    se=[(i,j) for i in seed for j in adj[i] if j in seed and i<j]
    Rm=np.zeros((len(se),18)); pos={v:k for k,v in enumerate(seed)}
    for r,(i,j) in enumerate(se):
        d=[allp[i][0]-allp[j][0],allp[i][1]-allp[j][1],2*(allp[i][2]-allp[j][2])]
        Rm[r,3*pos[i]:3*pos[i]+3]=d; Rm[r,3*pos[j]:3*pos[j]+3]=[-u for u in d]
    seed_ok=(len(se)==12 and np.linalg.matrix_rank(Rm)==12)
    done=set(seed); stack=list(seed)
    def try_add(i):
        nb=[j for j in adj[i] if j in done]
        if len(nb)<3: return False
        vs=[tuple(allp[j][k]-allp[i][k] for k in range(3)) for j in nb]
        return any(det3(*t)!=0 for t in itertools.combinations(vs,3))
    while stack:
        a=stack.pop()
        for b in adj[a]:
            if b<nF and b not in done and try_add(b): done.add(b); stack.append(b)
    frame_ok=seed_ok and len(done)==nF
    svd_ok=None
    if svd:
        fe=[(i,j) for i in range(nF) for j in adj[i] if j<nF and i<j]
        Rm=np.zeros((len(fe),3*nF))
        for r,(i,j) in enumerate(fe):
            d=[allp[i][0]-allp[j][0],allp[i][1]-allp[j][1],2*(allp[i][2]-allp[j][2])]
            Rm[r,3*i:3*i+3]=d; Rm[r,3*j:3*j+3]=[-u for u in d]
        sv=np.linalg.svd(Rm,compute_uv=False); rk=int((sv>1e-8).sum()); svd_ok=(rk==3*nF-6, rk, 3*nF-6, len(fe))
    # --- taut-line closure certificate
    fixed=set(range(nF)); stack=list(range(nF))
    while stack:
        a=stack.pop(); pa=allp[a]
        for b in adj[a]:
            if b in fixed: continue
            d=tuple(allp[b][k]-pa[k] for k in range(3)); path=[b]; cur=allp[b]
            while True:
                cur=(cur[0]+d[0],cur[1]+d[1],cur[2]+d[2]); j=idx.get(cur)
                if j is None: path=None; break
                if j in fixed: break
                path.append(j)
            if path:
                for q in path: fixed.add(q); stack.append(q)
    closure_ok=(len(fixed)==n)
    # --- statements checks
    s1_ok=all(all(allp[adj[i][0]][k]+allp[adj[i][1]][k]==2*allp[i][k] for k in range(3)) for i in range(n) if deg[i]==2)
    mindeg=min(deg)
    V3=[i for i in range(n) if deg[i]>=3]; v=len(V3); inV=set(V3); comp={}; r=0; single=0
    for i in V3:
        if i in comp: continue
        r+=1; comp[i]=r; st=[i]; sz=1
        while st:
            a=st.pop()
            for b in adj[a]:
                if b in inV and b not in comp: comp[b]=r; st.append(b); sz+=1
        if sz==1: single+=1
    diam=None
    if v<=6000:
        A=np.array([[allp[i][0]/2,allp[i][1]/2,allp[i][2]/math.sqrt(2)] for i in V3]); dm=0
        for k0 in range(0,v,500):
            D=((A[k0:k0+500,None,:]-A[None,:,:])**2).sum(-1); dm=max(dm,D.max())
        diam=math.sqrt(dm)
    s3=(4*n<=9*x*x+2*x+1)
    nonframe_deg={}
    for i in range(nF,n): nonframe_deg[deg[i]]=nonframe_deg.get(deg[i],0)+1
    res=dict(M=M,c=c,h=h,ext=ext,n=n,e=e,x=x,nF=nF,ratio=x/math.sqrt(n),frame_ok=frame_ok,svd=svd_ok,closure_ok=closure_ok,
             s1_ok=s1_ok,mindeg=mindeg,v=v,r=r,singletons=single,diam=diam,vr=v-r,s3=s3,nonframe_deg=nonframe_deg,lb=(math.sqrt(36*n-8)-1)/9)
    if verbose: print(res)
    return res
out=[]
print("== instances ==")
for args in [(4,1,1,0,True),(6,2,0,0,True),(12,3,1,0,True),(12,3,2,5,True),(40,6,2,0,False),(40,6,2,7,False),(60,30,15,0,False),(300,18,8,0,False)]:
    out.append(analyze(*args))
print("== fit of exact counts (h>=1, ext=0) ==")
rows=[];xs=[];ns=[]
for M in (5,8,13):
    for c in (1,2,5):
        for h in (1,2,4):
            r_=analyze(M,c,h,verbose=False); assert r_['frame_ok'] and r_['closure_ok']
            rows.append([1,M,c,h,c*M,c*h,M*h,c*M*h]); xs.append(r_['x']); ns.append(r_['n'])
A=np.array(rows,float); cx=np.linalg.lstsq(A,np.array(xs,float),rcond=None)[0]; cn=np.linalg.lstsq(A,np.array(ns,float),rcond=None)[0]
print("basis [1,M,c,h,cM,ch,Mh,cMh]"); print("x coef",np.round(cx,6)); print("n coef",np.round(cn,6))
print("max resid x",np.abs(A@cx-xs).max(),"n",np.abs(A@cn-ns).max())
for (M,c,h) in [(20,3,3),(33,7,5)]:
    r_=analyze(M,c,h,verbose=False); b=np.array([1,M,c,h,c*M,c*h,M*h,c*M*h],float)
    print("holdout",(M,c,h),"x",r_['x'],"pred",round(float(b@cx),6),"n",r_['n'],"pred",round(float(b@cn),6))
print("== asymptotic ratio x/sqrt(n) from the fitted exact formula ==")
for M in (10**2,10**3,10**4,10**5,10**6,10**8):
    best=None
    for c in sorted(set(int(round(10**(k/20))) for k in range(0,200))):
        for h in sorted(set(int(round(10**(k/20))) for k in range(0,200))):
            b=np.array([1,M,c,h,c*M,c*h,M*h,c*M*h],float); xx=b@cx; nn=b@cn
            q=xx/math.sqrt(nn)
            if best is None or q<best[0]: best=(q,c,h,nn,xx)
    print("M",M,"best ratio %.4f c=%d h=%d n=%.3e x=%.3e"%best)
print("== Boerdijk-Coxeter helix check (rigid cluster for every n>=4, 3n-6 contacts) ==")
r0=3*math.sqrt(3)/10; th=math.acos(-2/3); hh=1/math.sqrt(10)
pk=np.array([[r0*math.cos(k*th),r0*math.sin(k*th),k*hh] for k in range(400)])
D=np.sqrt(((pk[:,None,:]-pk[None,:,:])**2).sum(-1))
print("j=1,2,3 dists",[float(np.round(D[0,j],12)) for j in (1,2,3)],"min dist for j>=4",float(min(D[i,j] for i in range(400) for j in range(i+4,400))))
