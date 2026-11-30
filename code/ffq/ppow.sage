# symmetric identity (a t+b)^3+(a t-b)^3+(c t+1)^3+(c t-1)^3 = t^3 over GF(q): need 2(a^3+c^3)=1, a b^2 + c = 0, a,c,b != 0
for q in (25,49,121,125,169):
    F=GF(q,'g'); sols=0; ex=None
    for a in F:
        if a==0: continue
        for c in F:
            if c==0 or 2*(a^3+c^3)!=1: continue
            r=-c/a
            if r.is_square(): sols+=1; ex=ex or (a,c,r.sqrt())
    print(q, 'solutions (a,c):', sols, 'example', ex)
