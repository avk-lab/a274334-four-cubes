# Check a certificate file: one line per prime, "p x1 x2 x3 x4 ..." (further columns: conic data, ignored).
# Verifies that each line has positive x_i with x1^3 + x2^3 + x3^3 + x4^3 = p^3, and that the primes listed are
# exactly the primes of [lo, hi).
#   python3 check_certificates.py ../data/certificates-73-1e6.txt.gz 73 1000000
#   python3 check_certificates.py ../data/certificates-1e6-1e7.txt.gz 1000000 10000000
import gzip, sys
fn, lo, hi = sys.argv[1], int(float(sys.argv[2])), int(float(sys.argv[3]))
sieve = bytearray([1]) * hi; sieve[0:2] = b'\x00\x00'
for i in range(2, int(hi ** 0.5) + 1):
    if sieve[i]: sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
expected = [p for p in range(lo, hi) if sieve[p]]
seen = []
with gzip.open(fn, 'rt') as f:
    for line in f:
        t = list(map(int, line.split()[:5])); p, xs = t[0], t[1:]
        assert all(x > 0 for x in xs) and sum(x ** 3 for x in xs) == p ** 3, line
        seen.append(p)
assert seen == expected, 'the primes listed are not exactly the primes of the range'
print('OK:', len(seen), 'primes in [%d, %d), each with a verified solution' % (lo, hi))
