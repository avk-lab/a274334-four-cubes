# Is Phi_m : (monic deg-m)^3 -> sum of cubes finite (Phi^{-1}(lead) = point)?  degree = (3m)!/(m!)^3 if so
for m in [2,3]:
    F = GF(10007)
    R = PolynomialRing(F, ['c%d_%d'%(i,j) for i in range(3) for j in range(m)])
    g = R.gens()
    T.<t> = PolynomialRing(R)
    xs = [t^m + sum(g[i*m+j]*t^j for j in range(m)) for i in range(3)]
    E = sum(x^3 for x in xs) - 3*t^(3*m)
    I = R.ideal(E.coefficients(sparse=False)[:3*m])
    print(m, "dim", I.dimension(), "vdim", I.vector_space_dimension() if I.dimension()==0 else None, "expected", factorial(3*m)/factorial(m)^3)
