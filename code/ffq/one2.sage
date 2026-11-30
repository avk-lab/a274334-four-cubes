import sys
load('fibcore.sage')
a=F(int(sys.argv[1])); coeffs=[int(c) for c in sys.argv[2].split(',')]   # c0,c1,c2,c3 of pi = u^4 + c3 u^3 + ...
pi=u^4+sum(F(c)*u^i for i,c in enumerate(coeffs))
set_random_seed(5); L=[F.random_element() for _ in range(6)]
def forms(v,a4,b4,c4):
    a2,a3,b2,b3,c2,c3=v
    return [sum(l*x for l,x in zip(L,v)), a2*a3*a4 + 7*(c2*c3*c4) + 11*(a2*b2+a3*b3+a4*b4)]
N,(P,Q)=charpolys(a,pi=pi,forms=forms)
print("pi",pi,"a",a,"N",N,"Psqfree",P.is_squarefree(),"cyc1680",sorted(f.degree() for f,e in P.factor()),"blocks",sorted((f.degree(),e) for f,e in Q.factor()),flush=True)
