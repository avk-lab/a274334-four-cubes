F=GF(7); R.<t>=F[]; pi0=t^2-3
polys=[R(list(v)) for v in F^3]
cub={}
for a in polys: cub.setdefault(a^3,[]).append(a)
def nontriv(xs,p):
    if any(x==0 for x in xs): return False
    if any(x^3==p^3 for x in xs): return False
    return not any(xs[i]^3+xs[j]^3==0 for i in range(4) for j in range(i+1,4))
pairs={}
for a in polys:
    for b in polys: pairs.setdefault(a^3+b^3,(a,b))
sol=None
for c in polys:
    for d in polys:
        k=pi0^3-c^3-d^3
        if k in pairs:
            a,b=pairs[k]
            if nontriv([a,b,c,d],pi0): sol=[a,b,c,d]; break
    if sol: break
print("n=2 solution for t^2-3:",sol)
S.<U,V>=F[]
X=[S(sum(x[i]*U^i*V^(2-i) for i in range(3))) for x in sol]; P=U^2-3*V^2
assert sum(x^3 for x in X)==P^3
K.<w>=GF(49); RK.<T>=K[]; s3=K(3).sqrt()
import random
for n in (4,6,8,10):
    ok=0
    for trial in range(20):
        p=R.random_element(n).monic()
        while not p.is_irreducible() or p.degree()!=n: p=R.random_element(n).monic()
        g=RK(p).factor()[0][0]   # degree n/2 factor over F_49
        # p = c*N(g) ; write g = A + s3*B  with A,B in F_7[t]
        A=R([ (c+c.frobenius())/2 for c in g.list()]); B=R([ (c-c.frobenius())/(2*s3) for c in g.list()])
        N=A^2-3*B^2; assert N.degree()==n and p%N==0; c=F(p.leading_coefficient()/N.leading_coefficient()); assert p==c*N
        xs=[c*x(A,B) for x in X]
        assert sum(x^3 for x in xs)==p^3 and max(x.degree() for x in xs)<=n and nontriv(xs,p)
        ok+=1
    print("n=",n,"verified",ok,"random irreducible pi")
