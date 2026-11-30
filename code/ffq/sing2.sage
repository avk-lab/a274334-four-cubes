# sigma_d = N_Q(1)/Q^3 for Q=q^d, via A(s)=#{x^3+y^3=s} and the cubic character (log table)
import time
def sigmaQ(Q):
    if Q % 3 == 2: return QQ(1)
    F = GF(Q,'g'); g = F.multiplicative_generator()
    cls = {}; x = F(1)
    for e in range(Q-1):
        cls[x] = e % 3; x *= g
    K.<w> = CyclotomicField(3)
    chi = lambda a: w^cls[a]
    j = sum(chi(a)*chi(1-a) for a in F if a != 0 and a != 1)
    Acl = [ZZ(Q - 2 + w^(2*k)*j + w^k*j.conjugate()) for k in range(3)]  # A(s) by class of s
    A = lambda s: 3*Q-2 if s == 0 else Acl[cls[s]]
    N = sum(A(s)*A(1-s) for s in F)
    return QQ(N)/Q^3
# brute check on small Q against direct convolution
def brute(Q):
    F=GF(Q,'g'); from collections import Counter
    c=Counter(x^3 for x in F); two=Counter()
    for a,ma in c.items():
        for b,mb in c.items(): two[a+b]+=ma*mb
    return QQ(sum(two[s]*two[F(1)-s] for s in two))/Q^3
for Q in (7,13,25,49):
    assert sigmaQ(Q)==brute(Q), Q
print("formula ok")
def irr(q,d): return sum(moebius(d//e)*q^e for e in divisors(d))//d
LIM = 400000
for q in (5,7,11,13,17,19):
    S = 1.0; row = []
    d = 1
    while q^d <= LIM:
        s = float(sigmaQ(q^d)); S *= s^irr(q,d); row.append((d, round(s,6), round(S,4))); d += 1
    print(q, row, flush=True)
