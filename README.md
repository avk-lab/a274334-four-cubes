# Cubes of primes as sums of four positive cubes (OEIS A274334)

**Alain Van Kerckhoven** (GitHub: avk-lab), worked out with Claude Code (models claude-fable-5-2 and claude-opus-5-5). November 2026.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24890485.svg)](https://doi.org/10.5281/zenodo.24890485)

**How to cite.** Van Kerckhoven, A. (2026). *Cubes of primes as sums of four positive cubes (OEIS A274334): a density-one theorem, exact identities, and a verification up to 10^11*. Zenodo. https://doi.org/10.5281/zenodo.24890485

A positive integer *k* is a term of [OEIS A274334](https://oeis.org/A274334) if *k*³ is a sum of four positive cubes.
The entry records the conjecture that every *k* ≥ 72 is a term. It is equivalent to:

> **H1.** Every prime *p* ≥ 73 is a term.

The paper [`paper/a274334-four-cubes.pdf`](paper/a274334-four-cubes.pdf) (18 pages) collects what we obtained on H1.
**H1 itself is neither proved nor refuted.**

## Main results

| | Result | Status |
|---|---|---|
| 1 | The primes that are terms have natural density 1; the non-terms up to *x* number O(*x*/(log *x*)^(1−ε)) | complete proof written, **not refereed** |
| 2 | H1 holds for every prime 73 ≤ *p* < 10¹¹, so every integer 72 ≤ *k* < 10¹¹ is a term | computation (4 118 054 793 primes) |
| 3 | A solver testing one prime on one conic of the cubic threefold in O(log *p*) operations | validated against exhaustive search |
| 4 | Exact polynomial identities, including a family meeting infinitely many quadratic fields | proved in Lean 4 |
| 5 | The solutions of a prime distribute over quadratic fields like independent trials | observed; partly proved |
| 6 | Impossibility results for polynomial families (lines, ternary quadratic identities, unit orbits, square discriminants) | proved |
| 7 | Corrections of statements made in earlier notes on the Left to Solve project | – |

The hardest prime below 10¹¹ is the one that needs the conic of largest height (74):

    87932684933³ = 78235168566³ + 54181421621³ + 11056415757³ + 34382103483³

## Companion note: the function-field analogue

The note [`notes/a274334-ffq.pdf`](notes/a274334-ffq.pdf) (7 pages) studies the analogue of H1 over F_q[t], where
"positive" becomes "monic". In that setting more can be computed and proved:
- without the monic condition, an identity solves the problem for every polynomial;
- with it, the variety of solutions is finite and flat of known degree, for degrees n ≤ 5;
- for quartics, the exceptions form a proportion O(1/q);
- for cubics, the proportion of exceptions tends to 0.846481… as q → ∞;
- a circle-method heuristic matches exhaustive counts to within 1–7 % for n ≥ 5.

H1 over F_q[t] stays open, as over the integers. Two of the theorems rest on computer certificates over finite fields
(programs in `code/ffq/`, data in `data/ffq/`). The note has not been refereed.

## How this was produced

The mathematics, the programs and the computations were produced with an AI assistant (Claude Code), which also checked
them numerically. The author directed the work. Nothing here has been peer reviewed. Every result in the paper is
labelled *proved*, *Lean*, *outline*, *computed* or *observed*, and Section 13 lists what a referee should check first.
Comments and corrections are welcome (issues on this repository).

## Contents

```
paper/   a274334-four-cubes.tex, a274334-four-cubes.pdf
notes/   a274334-ffq.tex, a274334-ffq.pdf   companion note: the analogue over F_q[t]
lean/    A274334.lean        self-contained Lean 4 file (Mathlib only): identities, family, examples
code/    fast.c              the O(log p) solver (Section 9.2)
         mkconics.py         builds the ordered list of conics from conics_ranked.txt
         conics_ranked.txt   3429 definite conics, ranked by success rate near 10^8
         sum10.py            checks and merges the block summaries of a run
         rp.c                counts all solutions of p^3 = w^3 + x^3 + y^3 + z^3 for small p
         check_certificates.py  checks the stored solutions below 10^7
         ffq/                programs of the F_q[t] note (C, Python, SageMath; list in its Section 8)
data/    certificates-73-1e6.txt.gz, certificates-1e6-1e7.txt.gz
                             one solution for every prime 73 <= p < 10^7 ("p x1 x2 x3 x4", then conic data)
         verify_1e6_1e9_summary.txt, verify_1e9_1e10_summary.txt, verify_1e10_1e11_summary.txt
                             block summaries with checksums of the runs up to 10^11
         r10000.csv          number of solutions R(p) for every prime p < 10^4
         ffq/                data of the F_q[t] note: monodromy certificates (cert-n4/, n3/), counts
```

## Reproducing

**Lean.** Inside any Lean 4 project depending on Mathlib (tested with Lean v4.33.1):

```bash
lake env lean lean/A274334.lean
```

It prints the axioms used: `propext`, `Classical.choice`, `Quot.sound` (no `sorry`).

**Stored solutions below 10⁷** (a few seconds):

```bash
cd code
python3 check_certificates.py ../data/certificates-73-1e6.txt.gz 73 1000000
python3 check_certificates.py ../data/certificates-1e6-1e7.txt.gz 1000000 10000000
```

**Verification with the fast solver.** `fast lo hi conics.txt v` tries the conics of the list in order for each prime of
`[lo, hi)`, re-checks every solution by exact cubing in 128-bit integers, and prints `UNRESOLVED p` for any prime
without a solution, followed by a summary line.

```bash
cd code
cc -O2 -o fast fast.c -lm
python3 mkconics.py verify 80  > conics_verify.txt      # 254 795 conics (height <= 80)
python3 mkconics.py verify 100 > conics_verify100.txt   # 496 379 conics (height <= 100)
./fast 1000000000 1050000000 conics_verify.txt v        # one block of the range [10^9, 10^10)
./fast 87932684933 87932684934 conics_verify.txt c      # prints the solution above
```

The run of [10¹⁰, 10¹¹) used 180 blocks of 5·10⁸ with `conics_verify100.txt`, in parallel on 8 cores (about 3 hours):

```bash
seq 0 179 | xargs -P 8 -I{} sh -c 'lo=$((10000000000 + {} * 500000000)); ./fast $lo $((lo + 500000000)) conics_verify100.txt v > v11_{}.txt'
python3 sum10.py 'v11_*.txt' 1e10 1e11 3663002302 summary.txt
```

`sum10.py` checks that the blocks are contiguous, that the number of primes equals π(10¹¹) − π(10¹⁰) = 3 663 002 302,
and that no prime is unresolved. The checksums of each block can be compared with `data/verify_1e10_1e11_summary.txt`.

## Citation

> A. Van Kerckhoven, *Cubes of primes as sums of four positive cubes (OEIS A274334): a density-one theorem, exact
> identities, and a verification up to 10¹¹*, 2026, https://github.com/avk-lab/a274334-four-cubes.

## License

Paper, README and data: [CC BY 4.0](LICENSE-paper-and-data.md). Programs and Lean file: [MIT](LICENSE).
