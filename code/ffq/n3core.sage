import time, sys
def setup(ell):
    global F,R,Tf,u,S,L
    F=GF(ell); R=PolynomialRing(F,'a2,a3,b2,b3',order='degrevlex')
    Tf=PolynomialRing(F,'u'); u=Tf.gen(); S=PolynomialRing(F,'w')
    set_random_seed(7); L=[F.random_element() for _ in range(4)]
def fibre(pi):
    G=(pi^3-(pi-1)^3).list()+[0]*8; g=lambda k:R(G[k])
    a2,a3,b2,b3=R.gens()
    T=PolynomialRing(R,'t'); t=T.gen()
    a4=g(5)/3-a2-a3
    x2=t^2+a2*t+b2; x3=t^2+a3*t+b3; y=t^2+a4*t
    b4=(g(4)-(x2^3+x3^3+y^3).list()[4])/3; x4=y+b4
    E=(x2^3+x3^3+x4^3).list()
    return R.ideal([E[k]-g(k) for k in range(4)]),(a4,b4)
def cycles(pi):
    I,(a4,b4)=fibre(pi); J=R.ideal(I.groebner_basis())
    if J.dimension()!=0: return None
    nb=J.normal_basis(); idx={m:i for i,m in enumerate(nb)}; N=len(nb)
    a2,a3,b2,b3=R.gens()
    res=[]
    for f in (sum(l*x for l,x in zip(L,R.gens())), a2*a3*a4+5*(b2*b3*b4)+3*(a2*b2+a3*b3+a4*b4)):
        M=matrix(F,N,N)
        for i,m in enumerate(nb):
            r=J.reduce(f*m)
            for c,mon in zip(r.coefficients(),r.monomials()): M[idx[mon],i]=c
        res.append(S(M.charpoly()))
    P,Q=res
    if not P.is_squarefree(): return (N,None,None)
    c90=sorted(f.degree() for f,e in P.factor())
    c15=sorted(f.degree() for f,e in Q.factor() for _ in range(e//6)) if all(e%6==0 for f,e in Q.factor()) else None
    return (N,c90,c15)
