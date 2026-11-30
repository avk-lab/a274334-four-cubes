# Run inside data/ffq/cert-n4: block transitivity of the monodromy for pi_0 = t^4+5t^2+7t+11 over F_2003.
import sys, ast, glob
def sums(c):
    s={0}
    for x in c: s|={y+x for y in s}
    return s
els=[]
for f in sorted(glob.glob('fib_*.txt')):
    t=open(f).read()
    if 'blocks' not in t: continue
    b=ast.literal_eval(t.split('blocks')[1].strip())
    els.append([d for d,e in b])
    print(f, els[-1])
common=set(range(0,281))
for c in els: common&=sums(c)
print("possible proper orbit sizes:", sorted(x for x in common if 0<x<280))
