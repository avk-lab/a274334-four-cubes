# m=4 zero fibre, linear weight-1..4 equations eliminated (8 vars), giac Groebner basis
import time
F=GF(10007)
R=PolynomialRing(F,'a2,a3,b2,b3,c2,c3,d2,d3',order='degrevlex'); a2,a3,b2,b3,c2,c3,d2,d3=R.gens()
T.<t>=PolynomialRing(R)
x2=t^4+a2*t^3+b2*t^2+c2*t+d2; x3=t^4+a3*t^3+b3*t^2+c3*t+d3
a4=-a2-a3
def cub(y): return (x2^3+x3^3+y^3).list()
y=t^4+a4*t^3; b4=-(cub(y)[10])/3          # weight-2: coefficient of t^10
y=t^4+a4*t^3+b4*t^2; c4=-(cub(y)[9])/3
y=t^4+a4*t^3+b4*t^2+c4*t; d4=-(cub(y)[8])/3
y=y+d4; E=cub(y)
assert all(E[k]==0 for k in (8,9,10,11))
I=R.ideal(E[:8]); t0=time.time()
B=I.groebner_basis(algorithm='giac:gbasis'); J=R.ideal(B)
print("dim",J.dimension(),"vdim",J.vector_space_dimension(),"expected 34650",round(time.time()-t0,1),flush=True)
