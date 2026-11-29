import glob, sys
pat, lo0, hi0, expect = sys.argv[1], int(float(sys.argv[2])), int(float(sys.argv[3])), int(sys.argv[4])
rows = []; unres = []
for fn in glob.glob(pat):
    for line in open(fn):
        t = line.split()
        if t[0] == 'UNRESOLVED': unres.append(int(t[1])); continue
        rows.append((int(t[2]), int(t[4]), int(t[6]), int(t[8]), float(t[10]), int(t[12]), int(t[14]), int(t[16]), int(t[18]), int(t[20]), line))
rows.sort()
ok = rows and rows[0][0] == lo0 and rows[-1][1] == hi0 and all(rows[i][1] == rows[i + 1][0] for i in range(len(rows) - 1))
P = sum(r[2] for r in rows); R = sum(r[3] for r in rows)
print('blocks', len(rows), 'contiguous from', lo0, 'to', hi0, ':', bool(ok))
print('primes', P, 'resolved', R, 'expected', expect, 'match', P == expect, 'unresolved', unres[:10])
print('mean rank %.2f' % (sum(r[4] * r[3] for r in rows) / max(R, 1)))
print('largest heights:', [(r[7], r[8]) for r in sorted(rows, key=lambda r: -r[7])[:6]])
open(sys.argv[5], 'w').write(''.join(r[10] for r in rows) + ''.join('UNRESOLVED %d\n' % u for u in unres))
