// R(p): representations of p^3 as a sum of four positive cubes, for primes 73 <= p < PMAX.
// Meet in the middle: sorted list of a^3 + b^3 (1 <= a <= b < PMAX), two pointers for each p.
// Output per prime: p, Rord (ordered quadruples), Rpair (pairs of unordered pairs, every pairing counted),
// mincoord, npairs with min coordinate <= p^(5/12), has a solution with w + x = p, smallest max coordinate.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef struct { uint64_t s; uint16_t a, b; } E;
static int cmp(const void *x, const void *y) {
  const E *u = x, *v = y;
  if (u->s < v->s) return -1; if (u->s > v->s) return 1;
  return (int)u->a - (int)v->a;
}
int main(int argc, char **argv) {
  int PMAX = argc > 1 ? atoi(argv[1]) : 3000;
  size_t n = 0, cap = (size_t)PMAX * PMAX / 2 + PMAX;
  E *e = malloc(cap * sizeof(E));
  for (uint64_t a = 1; a < (uint64_t)PMAX; a++)
    for (uint64_t b = a; b < (uint64_t)PMAX; b++) { e[n].s = a*a*a + b*b*b; e[n].a = a; e[n].b = b; n++; }
  qsort(e, n, sizeof(E), cmp);
  char *comp = calloc(PMAX, 1);
  for (int i = 2; i < PMAX; i++) if (!comp[i]) for (int j = 2*i; j < PMAX; j += i) comp[j] = 1;
  printf("p,Rord,Rpair,mincoord,nsmall,hasUp,minmax\n");
  for (int p = 73; p < PMAX; p++) {
    if (comp[p]) continue;
    uint64_t N = (uint64_t)p * p * p;
    double bound = pow(p, 5.0/12.0);
    // hi = last index with s < N
    size_t lo = 0, hi; { size_t L = 0, R = n; while (L < R) { size_t M = (L+R)/2; if (e[M].s < N) L = M+1; else R = M; } hi = L; }
    if (hi == 0) continue; hi--;
    uint64_t Rord = 0, Rpair = 0, nsmall = 0; int minc = 1 << 30, hasUp = 0, minmax = 1 << 30;
    while (lo <= hi) {
      uint64_t t = e[lo].s + e[hi].s;
      if (t < N) { lo++; continue; }
      if (t > N) { if (hi == 0) break; hi--; continue; }
      size_t l2 = lo, h2 = hi;
      while (l2 + 1 <= hi && e[l2+1].s == e[lo].s) l2++;
      while (h2 >= 1 && h2 - 1 >= lo && e[h2-1].s == e[hi].s) h2--;
      int same = (e[lo].s == e[hi].s);
      uint64_t c1 = 0, c2 = 0;
      for (size_t i = lo; i <= l2; i++) c1 += (e[i].a == e[i].b) ? 1 : 2;
      for (size_t j = h2; j <= hi; j++) c2 += (e[j].a == e[j].b) ? 1 : 2;
      Rord += same ? c1 * c1 : 2 * c1 * c2;
      for (size_t i = lo; i <= l2; i++)
        for (size_t j = (same ? i : h2); j <= hi; j++) {
          Rpair++;
          int m = e[i].a < e[j].a ? e[i].a : e[j].a;
          int M = e[i].b > e[j].b ? e[i].b : e[j].b;
          if (m < minc) minc = m;
          if (M < minmax) minmax = M;
          if (m <= bound) nsmall++;
          if (e[i].a + e[i].b == p || e[j].a + e[j].b == p) hasUp = 1;
        }
      if (same) break;
      lo = l2 + 1; if (h2 == 0) break; hi = h2 - 1;
    }
    printf("%d,%llu,%llu,%d,%llu,%d,%d\n", p, (unsigned long long)Rord, (unsigned long long)Rpair,
           Rpair ? minc : 0, (unsigned long long)nsmall, hasUp, Rpair ? minmax : 0);
    fflush(stdout);
  }
  return 0;
}
