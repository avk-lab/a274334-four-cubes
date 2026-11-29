// Fast search for w^3+x^3+y^3+z^3 = p^3 (p prime) on the DEFINITE conics (n:s:c):
//   x1 = p - n w, x2 + x3 = s w, x4 = c w, d = x2 - x3,  G = 4n^3 - s^3 - 4c^3 < 0, E = s^3 + 4c^3 - n^3,
//   X = G w - 6 n^2 p,   X^2 + |D| d^2 = 12 n E p^2,   D = 3 s G = D0 f^2.
// For p split in Q(sqrt D0): R^2 = D0 (mod p^2); the solutions with p not dividing d lie in the lattice
// X = r d (mod p^2), r = f R, on which X^2 + |D| d^2 = p^2 q(i,j), q = (p^2, 2r, (r^2 - D)/p^2) of discriminant 4D.
// Reduce q, list the representations of M = 12 n E, map back, test integrality and positivity.
// Cost per conic: O(log p) instead of O(p).  Every solution found is re-checked in exact 128-bit arithmetic.
// usage: fast lo hi conics.txt mode    mode v: verify (first hit)   a: count all hits per conic
//                                      k: histogram of heights (file sorted by height)   c: print certificates
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef unsigned long long u64; typedef long long i64; typedef __int128 i128; typedef unsigned __int128 u128;
typedef struct { i64 n, s, c, G, E, D, M, f; int h, fld; } Conic;
static Conic *cn; static int K; static i64 *fD0; static int NF;
static inline u64 mulmod(u64 a, u64 b, u64 m) { return (u64)((u128)a * b % m); }
static u64 powmod(u64 a, u64 e, u64 m) { u64 r = 1; a %= m; while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; } return r; }
static int jacobi(u64 a, u64 n) {
  int t = 1; a %= n;
  while (a) {
    while (!(a & 1)) { a >>= 1; u64 r = n & 7; if (r == 3 || r == 5) t = -t; }
    u64 tmp = a; a = n; n = tmp;
    if ((a & 3) == 3 && (n & 3) == 3) t = -t;
    a %= n;
  }
  return n == 1 ? t : 0;
}
static u64 ts_z, ts_p;   // Tonelli-Shanks non-residue cache
static u64 sqrtmod(u64 a, u64 p) {
  if ((p & 3) == 3) return powmod(a, (p + 1) / 4, p);
  u64 q = p - 1; int s = 0; while (!(q & 1)) { q >>= 1; s++; }
  if (ts_p != p) { u64 z = 2; while (jacobi(z, p) != -1) z++; ts_z = powmod(z, q, p); ts_p = p; }
  u64 c = ts_z, r = powmod(a, (q + 1) / 2, p), t = powmod(a, q, p); int m = s;
  while (t != 1) {
    int i = 0; u64 tt = t; while (tt != 1) { tt = mulmod(tt, tt, p); i++; }
    u64 b = c; for (int j = 0; j < m - i - 1; j++) b = mulmod(b, b, p);
    r = mulmod(r, b, p); c = mulmod(b, b, p); t = mulmod(t, c, p); m = i;
  }
  return r;
}
static u64 invmod(u64 a, u64 p) { i64 t = 0, nt = 1; i64 r = (i64)p, nr = (i64)(a % p);
  while (nr) { i64 q = r / nr; i64 x = t - q * nt; t = nt; nt = x; x = r - q * nr; r = nr; nr = x; }
  return (u64)(t < 0 ? t + (i64)p : t); }
static inline i128 fdiv(i128 a, i128 b) { i128 q = a / b; if ((a % b != 0) && ((a < 0) != (b < 0))) q--; return q; }
static i64 isqrt64(i64 x) { i64 r = (i64)sqrt((double)x); while (r * r > x) r--; while ((r + 1) * (r + 1) <= x) r++; return r; }
// returns number of positive solutions found on conic for p; fills sol with the first
static int try_conic(const Conic *q, u64 p, u128 R, u64 sol[4], int all) {
  u128 p2 = (u128)p * p;
  u128 r = (u128)q->f * R % p2;
  u64 rh = (u64)(r / p), rl = (u64)(r % p);
  u128 absD = (u128)(-q->D);
  u128 num = (u128)2 * rh * rl + ((u128)rl * rl + absD) / p;      // (2 rh rl p + rl^2 + |D|)/p ; second part exact
  if (((u128)rl * rl + absD) % p != 0 || num % p != 0) { fprintf(stderr, "BUG root p=%llu\n", p); exit(1); }
  i128 A = (i128)p2, B = 2 * (i128)r, C = (i128)rh * rh + (i128)(num / p);
  i128 m11 = 1, m12 = 0, m21 = 0, m22 = 1; i128 D4 = 4 * (i128)absD;
  for (;;) {
    if (B > A || B <= -A) {
      i128 k = fdiv(B + A - 1, 2 * A);
      i128 Bo = B; B -= 2 * k * A; C -= k * ((Bo + B) / 2);     // exact, and no overflow: |k Bo| is about Bo^2/(2A) <= 2C
      m12 -= k * m11; m22 -= k * m21;
    }
    if (A > C) { i128 t = A; A = C; C = t; B = -B; t = m11; m11 = m12; m12 = -t; t = m21; m21 = m22; m22 = -t; continue; }
    break;
  }
  if (A > ((i128)1 << 40) || B * B - 4 * A * C != -D4) { fprintf(stderr, "BUG reduction p=%llu\n", p); exit(1); }
  i64 a = (i64)A, b = (i64)B; i64 M = q->M, aD = -q->D; int found = 0;
  for (i64 j = 0;; j++) {
    i64 t = a * M - aD * j * j; if (t < 0) break;
    i64 y = isqrt64(t); if (y * y != t) continue;
    for (int sg = -1; sg <= 1; sg += 2) {
      if (y == 0 && sg == 1) continue;
      i64 nu = sg * 2 * y - b * j; if (nu % (2 * a)) continue;
      i64 i = nu / (2 * a);
      i128 I = m11 * i + m12 * j, J = m21 * i + m22 * j;
      i128 X = I * (i128)p2 + J * (i128)r, d = J;
      for (int s2 = -1; s2 <= 1; s2 += 2) {
        i128 Xs = s2 * X; i128 dd = d < 0 ? -d : d;
        i128 tt = Xs + (i128)6 * q->n * q->n * p;
        if (tt % q->G) continue;
        i128 w = tt / q->G;
        if (w < 1 || (i128)q->n * w >= p) continue;
        if (dd >= q->s * w || ((q->s * w - dd) & 1)) continue;
        u64 x1 = p - (u64)(q->n * w), x2 = (u64)((q->s * w + dd) / 2), x3 = (u64)((q->s * w - dd) / 2), x4 = (u64)(q->c * w);
        if (x3 < 1) continue;
        u128 S = (u128)x1 * x1 * x1 + (u128)x2 * x2 * x2 + (u128)x3 * x3 * x3 + (u128)x4 * x4 * x4;
        if (S != (u128)p * p * p) { fprintf(stderr, "BUG sum p=%llu\n", p); exit(1); }
        if (!found) { sol[0] = x1; sol[1] = x2; sol[2] = x3; sol[3] = x4; }
        found++; if (!all) return 1;
      }
    }
  }
  return found;
}
int main(int argc, char **argv) {
  u64 lo = strtoull(argv[1], 0, 10), hi = strtoull(argv[2], 0, 10); char mode = argv[4][0];
  FILE *f = fopen(argv[3], "r"); int cap = 1 << 19; cn = malloc(cap * sizeof(Conic)); fD0 = malloc(cap * sizeof(i64));
  long n, s, c; int *htab = malloc((1 << 21) * sizeof(int)); for (int i = 0; i < (1 << 21); i++) htab[i] = -1;
  while (fscanf(f, "%ld %ld %ld", &n, &s, &c) == 3) {
    Conic *q = &cn[K]; q->n = n; q->s = s; q->c = c; q->G = 4*n*n*n - s*s*s - 4*c*c*c; q->E = s*s*s + 4*c*c*c - n*n*n;
    if (q->G >= 0) continue;
    q->D = 3 * s * q->G; q->M = 12 * n * q->E; q->h = n > s ? (n > c ? n : c) : (s > c ? s : c);
    i64 d0 = -q->D, ff = 1; for (i64 t = 2; t * t * t <= d0; t++) while (d0 % (t * t) == 0) { d0 /= t * t; ff *= t; }
    // a remaining square factor g^2 has g^3 > d0, so d0 = g^2 m with m < g: try the small cofactors m
    for (i64 m = 1; m * m * m < d0; m++) if (d0 % m == 0) { i64 g = isqrt64(d0 / m); if (g > 1 && g * g == d0 / m) { ff *= g; d0 = m; break; } }
    q->f = ff; { u64 hsh = ((u64)d0 * 0x9E3779B97F4A7C15ULL) >> 43; while (htab[hsh] >= 0 && fD0[htab[hsh]] != d0) hsh = (hsh + 1) & 0x1FFFFF;
      if (htab[hsh] < 0) { htab[hsh] = NF; fD0[NF++] = d0; } q->fld = htab[hsh]; } K++;
  }
  fclose(f);
  u64 *stamp = calloc(NF, sizeof(u64)); char *split = malloc(NF); u128 *Rt = malloc(NF * sizeof(u128));
  long *hits = calloc(K, sizeof(long)); long hist[512] = {0};
  // segmented sieve
  u64 sq = 1; while (sq * sq < hi) sq++; char *small = calloc(sq + 2, 1); u64 *pr = malloc((sq / 2 + 10) * sizeof(u64)); size_t np = 0;
  for (u64 i = 2; i <= sq; i++) { if (!small[i]) { pr[np++] = i; for (u64 j = i * i; j <= sq; j += i) small[j] = 1; } }
  const u64 SEG = 1 << 20; char *seg = malloc(SEG);
  u64 nprimes = 0, nres = 0, sumrank = 0, chk = 0, maxrank = 0, maxp = 0, pid = 0; int maxh = 0; u64 maxhp = 0;
  for (u64 base = lo; base < hi; base += SEG) {
    u64 top = base + SEG < hi ? base + SEG : hi; memset(seg, 0, SEG);
    for (size_t i = 0; i < np; i++) { u64 q = pr[i]; u64 st = (base + q - 1) / q * q; if (st < q * q) st = q * q; for (u64 j = st; j < top; j += q) seg[j - base] = 1; }
    for (u64 p = base; p < top; p++) {
      if (seg[p - base] || p < 73 || !(p & 1)) continue;
      nprimes++; pid++; int done = 0; u64 sol[4];
      for (int i = 0; i < K; i++) {
        const Conic *q = &cn[i]; int fl = q->fld;
        if (stamp[fl] != pid) {
          stamp[fl] = pid; u64 a = (u64)(fD0[fl] % (i64)p); a = a ? p - a : 0;
          if (a == 0 || jacobi(a, p) != 1) split[fl] = 0;
          else {
            u64 R0 = sqrtmod(a, p); u128 e = ((u128)R0 * R0 + (u128)fD0[fl]) / p;
            u64 t = mulmod((p - (u64)(e % p)) % p, invmod(2 * R0 % p, p), p);
            Rt[fl] = (u128)R0 + (u128)p * t; split[fl] = 1;
          }
        }
        if (!split[fl]) continue;
        int r = try_conic(q, p, Rt[fl], sol, mode == 'a');
        if (r) {
          if (mode == 'a') { hits[i] += 1; continue; }
          done = 1; nres++; sumrank += i; chk += sol[0] + 3 * sol[1] + 5 * sol[2] + 7 * sol[3];
          if ((u64)i > maxrank) { maxrank = i; maxp = p; }
          if (q->h > maxh) { maxh = q->h; maxhp = p; }
          hist[q->h < 511 ? q->h : 511]++;
          if (mode == 'c') printf("%llu %llu %llu %llu %llu %lld %lld %lld\n", p, sol[0], sol[1], sol[2], sol[3], q->n, q->s, q->c);
          break;
        }
      }
      if (mode != 'a' && !done) printf("UNRESOLVED %llu\n", p);
    }
  }
  if (mode == 'a') { printf("PRIMES %llu\n", nprimes); for (int i = 0; i < K; i++) if (hits[i]) printf("%lld %lld %lld %ld\n", cn[i].n, cn[i].s, cn[i].c, hits[i]); }
  else {
    printf("SUMMARY lo %llu hi %llu primes %llu resolved %llu meanrank %.2f maxrank %llu at %llu maxheight %d at %llu checksum %llu\n",
           lo, hi, nprimes, nres, nres ? (double)sumrank / nres : 0.0, maxrank, maxp, maxh, maxhp, chk);
    if (mode == 'k') { printf("HIST"); for (int h = 1; h < 512; h++) if (hist[h]) printf(" %d:%ld", h, hist[h]); printf("\n"); }
  }
  return 0;
}
