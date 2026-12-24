# a cluster with EXACTLY n balls, for every large n
from build import *
def exact(n,cap=None):
    l=int(math.sqrt(n/8)); M=2*math.ceil(math.sqrt(math.sqrt(8*n)))+8
    S,_=family(M,l,0); 
    for v in range(4,M+1,2):
        for w in (0,l): rod(S,[(0,v,w)],(1,0,0),1,M-1)
    rows=len(range(4,M+1,2)); pos=[(2,4),(8,4)]+[(u,v) for v in range(6,M+1,2) for u in range(2,M-1,2)]
    base=len(S); k=(n-base)//(l-1); r=(n-base)-k*(l-1)
    assert 2<=k<=len(pos)
    for u,v in pos[:k]: rod(S,[(u,v,0)],(0,0,1),1,l-1)
    extra=0
    if r>=6:
        h=l+4-r; assert 2<=h<=l-2
        rod(S,[(0,4,h)],(1,0,0),3,7); rod(S,[(5,4,0)],(0,0,1),h+1,l-1); extra=2
    else:
        # lengthen the free end of the lower X-rod, balls in the order C,D?,.. chosen so each has 3 contacts
        for _ in range(r):
            c=[p for u in range(M+3,M+7) for p in [(u,0,0),(u,0,-1),(u,-1,0),(u,-1,-1)] if p not in S and len(nbrs(S,p))==3 and noncol(nbrs(S,p))]
            S.add(min(c)); extra+=2
    return S,l,M,rows,k,extra
bad=0;seen=set()
for n in list(range(6000,6090))+[20011,100003]:
    S,l,M,rows,k,ex=exact(n); x=contacts(S)-len(S)
    f=8*l+k+48*M+6*rows+127+ex; seen.add(x-f)
    if len(S)!=n or not certified(S): bad+=1; print("BAD",n,len(S))
print("bad",bad,"x minus formula 8l+k+48M+6rows+127+extra:",seen, "last n,x",n,x)
import numpy as np
A=np.array(eval(open("s4_cluster.txt").read()),float)@(np.array([[1,-1,0],[1,0,1],[1,1,0]])/math.sqrt(2))
d=np.linalg.norm(A[:,None]-A[None],axis=2)[np.triu_indices(len(A),1)]
print("S4 cluster Euclid: n",len(A),"min",d.min(),"contacts",(abs(d-1)<1e-9).sum(),"next distance",d[d>1+1e-9].min())
S=set(eval(open("s4_cluster.txt").read())); print(certified(S),info(S),nbrs(S,(0,0,0)),[len(nbrs(S,p)) for p in nbrs(S,(0,0,0))])
i=np.arange(200);th=math.acos(-2/3);r=3*math.sqrt(3)/10
B=np.c_[r*np.cos(i*th),r*np.sin(i*th),i/math.sqrt(10)];d=np.linalg.norm(B[:,None]-B[None],axis=2)[np.triu_indices(200,1)]
print("helix n=200: min",d.min(),"contacts",(abs(d-1)<1e-9).sum(),"3n-6 =",594)
