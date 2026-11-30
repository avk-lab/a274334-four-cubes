import sys, ast, collections
from fractions import Fraction
from math import factorial
for fn in sys.argv[1:]:
    rows=[]
    for line in open(fn):
        if line.startswith('time'): continue
        w=line.split(None,4)
        r=ast.literal_eval(w[4]) if w[4].strip()!='None' else None
        rows.append((w[3],r))
    ok=[(ir,r) for ir,r in rows if r and r[1] is not None]
    n=len(ok); fp=[r[1].count(1) for _,r in ok]
    print(fn,"samples",len(rows),"etale",n)
    print("  P(no fixed point on 90) =",round(sum(1 for f in fp if f==0)/n,4),"  mean fixed pts =",round(sum(fp)/n,3))
    for tag in ('irr','red'):
        sub=[r[1].count(1) for ir,r in ok if ir==tag]
        if sub: print("  ",tag,len(sub),"P(none)=",round(sum(1 for f in sub if f==0)/len(sub),4),"mean",round(sum(sub)/len(sub),3))
    blocks=[r[2] for _,r in ok if r[2]]
    nb=len(blocks)
    fb=[b.count(1) for b in blocks]
    print("  blocks: mean fixed blocks",round(sum(fb)/nb,3),"P(15-cycle)",round(sum(1 for b in blocks if b==[15])/nb,4),"(S15: 0.0667)")
    # sign of block permutation
    odd=sum(1 for b in blocks if sum(l-1 for l in b)%2)/nb
    print("  P(odd on blocks)",round(odd,3))
    # lift orders for fixed blocks: number of 90-cycles of length 1,2,3 vs fixed blocks count
    c=collections.Counter()
    for _,r in ok:
        c90=r[1]; c15=r[2]
        if not c15: continue
        if c15.count(2)==0:   # then 2-cycles on 90 come only from fixed blocks with order-2 product
            k=c15.count(1); o1=c90.count(1)//6; o2=c90.count(2)//3; o3=c90.count(3)//2 if c15.count(3)==0 else None
            if o3 is not None and o1+o2+o3==k: c['1']+=o1; c['2']+=o2; c['3']+=o3
    tot=sum(c.values()); print("  fixed-block products (trivial/order2/order3):",{k:round(v/tot,3) for k,v in c.items()},"(uniform S3: 0.167/0.5/0.333)")
# exact derangement proportion for S3 wr S15
def D(n): return sum((-1)**i*Fraction(factorial(n),factorial(i)) for i in range(n+1))
N=15; tot=Fraction(0)
from math import comb
for k in range(N+1):
    pk=Fraction(comb(N,k)*D(N-k),factorial(N))
    tot+=pk*Fraction(5,6)**k
print("S3 wr S15: P(derangement on 90) =",float(tot))
