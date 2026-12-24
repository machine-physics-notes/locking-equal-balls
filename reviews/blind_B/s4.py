import random
from build import *
# centre O, string -2a..2a and string O..2b ; a=X=(1,0,0), b=Z=(0,0,1) (perpendicular)
best=None
special={(0,0,0),(1,0,0),(-1,0,0),(0,0,1)}; ends={(2,0,0),(-2,0,0),(0,0,2)}
base={(u,v,w) for u in range(-6,7) for v in range(-6,7) for w in range(-6,7) if N((u,v,w))<=9}
base={p for p in base if p in special or p in ends or not any(N(sub(p,q))==1 for q in special)}
print("start",len(base),certified(base))
def ok(S): 
    return certified(S)
import time
t=time.time();rng=random.Random(1)
while time.time()-t<25:
    S=set(base); L=[p for p in S if p not in special|ends]
    rng.shuffle(L); L.sort(key=lambda p:-N(p)+rng.random()*rng.choice([2,6,12]))
    for p in L:
        S.discard(p)
        if not ok(S): S.add(p)
    if best is None or len(S)<len(best): best=S; print(len(S),contacts(S),info(S),flush=True)
open("s4_cluster.txt","w").write(repr(sorted(best))); print("n",len(best),"contacts",contacts(best),certified(best),info(best))
