# predicted unordered mean per degree configuration: S * q^(e1+e2+e3-2n) * perms/6, m=max e, 2n<=3m<=3n-3
import itertools, sys
from math import ceil
S = {5:1.8097, 7:1.274, 11:1.4459, 13:0.0766, 17:1.2945, 19:3.9746}
def perms(e): return {3:6,2:3,1:1}[len(set(e))]
def pred(q,n):
    out={}
    for m in range(ceil(2*n/3), n):
        for e in itertools.combinations_with_replacement(range(m,-1,-1),3):
            e=tuple(sorted(e,reverse=True))
            if e[0]!=m: continue
            out[e]=S[q]*q**(sum(e)-2*n)*perms(e)/6
    return out
obs = {}
for line in open(sys.argv[1]):
    w=line.split()
    if w[0].startswith('q='): key=(int(w[0][2:]),int(w[1][2:])); obs[key]={}
    if w[0]=='cfg': obs[key][(int(w[1]),int(w[2]),int(w[3]))]=float(w[5])
for (q,n),o in obs.items():
    P=pred(q,n); tp=sum(P.values()); to=sum(o.values())
    print(f"q={q} n={n}: total obs {to:.3f} pred {tp:.3f} ratio {to/tp:.3f}")
    for e in sorted(P,key=lambda e:-P[e]):
        if P[e]>0.01 or e in o: print(f"   {e}: obs {o.get(e,0):.4f} pred {P[e]:.4f}" + (f" ratio {o.get(e,0)/P[e]:.2f}" if P[e]>0.02 else ""))
