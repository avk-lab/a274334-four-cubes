# local density at a place of degree d: N_Q(1)/Q^3, Q=q^d, N_Q(1)=#{x in F_Q^4 : sum x_i^3 = 1}
def sigma(Q):
    F=GF(Q,'g'); cnt={}
    for x in F: c=x^3; cnt[c]=cnt.get(c,0)+1
    # convolve 4 times
    from collections import Counter
    two=Counter()
    for a,ma in cnt.items():
        for b,mb in cnt.items(): two[a+b]+=ma*mb
    N=sum(two[s]*two[F(1)-s] for s in two)
    return N/Q^3
def irr(q,d): return sum(moebius(d//e)*q^e for e in divisors(d))//d
for q in (5,7,11,13,17,19):
    S=1.0; parts=[]
    for d in (1,2,3):
        Q=q^d
        if Q>2500: break
        s=sigma(Q); S*=float(s)^irr(q,d); parts.append((d,float(s)))
    print(q, 'sigma_d:',[(d,round(s,4)) for d,s in parts], ' S~',round(S,4),' S/6~',round(S/6,4))
