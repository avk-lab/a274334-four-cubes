# Conic lists for fast.c.
#   python3 mkconics.py verify > conics_verify.txt : conics_ranked.txt, then every other definite conic of height <= HMAX
#   python3 mkconics.py height > conics_def.txt    : every definite conic of height <= HMAX, by height
# A conic (n, s, c) is definite when 4n^3 < s^3 + 4c^3.  HMAX = 80 by default (third argument).
import sys, math
mode = sys.argv[1]; HMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 80
seen = set()
if mode == 'verify':
    for line in open('conics_ranked.txt'):
        t = tuple(map(int, line.split())); seen.add(t); print(*t)
for h in range(1, HMAX + 1):
    for n in range(1, h + 1):
        for s in range(1, h + 1):
            for c in range(1, h + 1):
                if max(n, s, c) == h and math.gcd(math.gcd(n, s), c) == 1 and 4*n**3 - s**3 - 4*c**3 < 0 and (n, s, c) not in seen:
                    print(n, s, c)
