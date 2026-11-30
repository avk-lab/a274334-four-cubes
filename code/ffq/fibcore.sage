import time
ell=2003; F=GF(ell)
Tf.<u>=PolynomialRing(F)
PI=u^4+5*u^2+7*u+11
R=PolynomialRing(F,'a2,a3,b2,b3,c2,c3',order='degrevlex'); A2,A3,B2,B3,C2,C3=R.gens()
S.<w>=PolynomialRing(F)
def fibre_ideal(a, pi):
    G=(pi^3-(pi-u+a)^3).list()+[0]*10
    g=lambda k:R(G[k])
    a2,a3,b2,b3,c2,c3=R.gens()
    a4=g(8)/3-a2-a3; b4=(g(7)-3*(a2^2+a3^2+a4^2))/3-b2-b3
    T.<t>=PolynomialRing(R)
    x2=t^3+a2*t^2+b2*t+c2; x3=t^3+a3*t^2+b3*t+c3; y=t^3+a4*t^2+b4*t
    c4=(g(6)-(x2^3+x3^3+y^3).list()[6])/3; x4=y+c4
    E=(x2^3+x3^3+x4^3).list()
    return R.ideal([E[k]-g(k) for k in range(6)]), (a4,b4,c4)
def charpolys(a, pi=None, forms=None):
    """GB (giac), then charpolys of multiplication by each form in the quotient algebra."""
    pi = PI if pi is None else pi
    I,(a4,b4,c4)=fibre_ideal(a,pi)
    B=I.groebner_basis(algorithm='giac:gbasis')
    J=R.ideal(B)
    nb=J.normal_basis(); idx={m:i for i,m in enumerate(nb)}; N=len(nb)
    out=[]
    for f in forms(R.gens(),a4,b4,c4):
        M=matrix(F,N,N)
        for i,m in enumerate(nb):
            r=J.reduce(f*m)
            for c,mon in zip(r.coefficients(),r.monomials()): M[idx[mon],i]=c
        out.append(S(M.charpoly('w')))
    return N,out
