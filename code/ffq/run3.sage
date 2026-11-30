load('n3core.sage')
ell=int(sys.argv[1]); cnt=int(sys.argv[2]); setup(ell)
set_random_seed(int(sys.argv[3]) if len(sys.argv)>3 else 1)
t0=time.time()
for i in range(cnt):
    b,c=F.random_element(),F.random_element()
    pi=u^3+b*u+c
    r=cycles(pi)
    print(ell,b,c,"irr" if pi.is_irreducible() else "red",r,flush=True)
print("time",time.time()-t0)
