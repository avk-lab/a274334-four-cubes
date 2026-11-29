import Mathlib

/-!
# Cubes of primes as sums of four positive cubes (OEIS A274334): exact identities

Companion file to the paper `paper/a274334-four-cubes.pdf`. Self-contained: it depends on Mathlib only.

A positive integer `k` is a *term* if `k ^ 3` is a sum of four positive cubes. This file proves the
exact identities of Section 3 and the family used in Section 4 of the paper, with their positivity criteria.

Author: Alain Van Kerckhoven (GitHub: avk-lab), worked out with Claude Code.
-/

namespace A274334

/-- `k` is a term of A274334: `k ^ 3` is the sum of four positive cubes. -/
def IsTerm (k : ℕ) : Prop :=
  ∃ w x y z : ℕ, 0 < w ∧ 0 < x ∧ 0 < y ∧ 0 < z ∧ k ^ 3 = w ^ 3 + x ^ 3 + y ^ 3 + z ^ 3

/-- Multiples of terms are terms. -/
theorem IsTerm.mul {k : ℕ} (h : IsTerm k) (m : ℕ) (hm : 0 < m) : IsTerm (m * k) := by
  obtain ⟨w, x, y, z, hw, hx, hy, hz, e⟩ := h
  exact ⟨m * w, m * x, m * y, m * z, Nat.mul_pos hm hw, Nat.mul_pos hm hx, Nat.mul_pos hm hy,
    Nat.mul_pos hm hz, by rw [mul_pow, e]; ring⟩

/-! ## The Eisenstein identity (equation (4) of the paper) -/

theorem cube_identity (a b : ℤ) :
    (a ^ 2 + a * b + b ^ 2) ^ 3 =
      (a ^ 2 + 7 * b ^ 2 - 5 * a * b) ^ 3 + (5 * a * b - (a ^ 2 + b ^ 2)) ^ 3 +
        (a ^ 2 + a * b - 5 * b ^ 2) ^ 3 + (6 * b * (a - b)) ^ 3 := by
  ring

/-- If `a^2 + b^2 < 5ab` and `5b^2 < a^2 + ab`, then `a^2 + ab + b^2` is a term. -/
theorem isTerm_of_window (a b : ℕ) (h1 : a ^ 2 + b ^ 2 < 5 * a * b)
    (h2 : 5 * b ^ 2 < a ^ 2 + a * b) : IsTerm (a ^ 2 + a * b + b ^ 2) := by
  have hb : 0 < b := by
    rcases Nat.eq_zero_or_pos b with rfl | h
    · simp at h1
    · exact h
  have hab : b < a := by
    by_contra h
    push Not at h
    nlinarith [Nat.mul_le_mul h h, Nat.mul_le_mul_right b h]
  have h3 : 5 * a * b < a ^ 2 + 7 * b ^ 2 := by
    zify
    nlinarith [sq_nonneg (2 * (a : ℤ) - 5 * b), sq_pos_of_pos (Int.natCast_pos.mpr hb)]
  refine ⟨a ^ 2 + 7 * b ^ 2 - 5 * a * b, 5 * a * b - (a ^ 2 + b ^ 2), a ^ 2 + a * b - 5 * b ^ 2,
    6 * b * (a - b), Nat.sub_pos_of_lt h3, Nat.sub_pos_of_lt h1, Nat.sub_pos_of_lt h2,
    Nat.mul_pos (by omega) (Nat.sub_pos_of_lt hab), ?_⟩
  zify [h3.le, h1.le, h2.le, hab.le]
  exact cube_identity a b

/-- `79 = 7^2 + 7*3 + 3^2` and `79^3 = 7^3 + 47^3 + 25^3 + 72^3`. -/
theorem isTerm_79 : IsTerm 79 := isTerm_of_window 7 3 (by norm_num) (by norm_num)

/-! ## The toric family (Lemma 3.1 of the paper) -/

theorem toric_identity (A B C t a b : ℤ) (h : A * C * B = 9 * t ^ 3) :
    (A * a ^ 2 + B * a * b + C * b ^ 2) ^ 3 =
      (A * a ^ 2 + C * b ^ 2 - B * a * b) ^ 3 + (B * a * b + C * b ^ 2 - A * a ^ 2) ^ 3 +
        (A * a ^ 2 + B * a * b - C * b ^ 2) ^ 3 + (6 * t * a * b) ^ 3 := by
  linear_combination 24 * a ^ 3 * b ^ 3 * h

/-- If the three triangle inequalities hold, `A a^2 + B a b + C b^2` is a term. -/
theorem isTerm_of_toric (A B C t a b : ℕ) (h : A * C * B = 9 * t ^ 3) (ht : 0 < t) (ha : 0 < a)
    (hb : 0 < b) (h1 : B * a * b < A * a ^ 2 + C * b ^ 2) (h2 : A * a ^ 2 < B * a * b + C * b ^ 2)
    (h3 : C * b ^ 2 < A * a ^ 2 + B * a * b) : IsTerm (A * a ^ 2 + B * a * b + C * b ^ 2) := by
  refine ⟨A * a ^ 2 + C * b ^ 2 - B * a * b, B * a * b + C * b ^ 2 - A * a ^ 2,
    A * a ^ 2 + B * a * b - C * b ^ 2, 6 * t * a * b, Nat.sub_pos_of_lt h1, Nat.sub_pos_of_lt h2,
    Nat.sub_pos_of_lt h3, by positivity, ?_⟩
  zify [h1.le, h2.le, h3.le]
  exact toric_identity A B C t a b (by exact_mod_cast h)

/-- `1607 = 8*7^2 + 9*7*9 + 8*9^2` (a prime `≡ 2 mod 3`), and `1607^3 = 473^3 + 823^3 + 311^3 + 1512^3`. -/
theorem isTerm_1607 : IsTerm 1607 := isTerm_of_toric 8 9 8 4 7 9 (by norm_num) (by norm_num)
  (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

/-- `773 = 3*10^2 + 10*11 + 3*11^2` (a prime `≡ 2 mod 3`), and `773^3 = 553^3 + 173^3 + 47^3 + 660^3`. -/
theorem isTerm_773 : IsTerm 773 := isTerm_of_toric 3 1 3 1 10 11 (by norm_num) (by norm_num)
  (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

/-! ## The two-parameter family of the density-one theorem (Section 4 of the paper) -/

/-- `(A, B, C, t) = (1, 9 v^3, w^3, v w)`: discriminant `81 v^6 - 4 w^3`, infinitely many fields. -/
theorem isTerm_of_family (v w a b : ℕ) (hv : 0 < v) (hw : 0 < w) (ha : 0 < a) (hb : 0 < b)
    (h1 : 9 * v ^ 3 * a * b < a ^ 2 + w ^ 3 * b ^ 2) (h2 : a ^ 2 < 9 * v ^ 3 * a * b + w ^ 3 * b ^ 2)
    (h3 : w ^ 3 * b ^ 2 < a ^ 2 + 9 * v ^ 3 * a * b) :
    IsTerm (a ^ 2 + 9 * v ^ 3 * a * b + w ^ 3 * b ^ 2) := by
  have h := isTerm_of_toric 1 (9 * v ^ 3) (w ^ 3) (v * w) a b (by ring) (by positivity) ha hb
    (by simpa using h1) (by simpa using h2) (by simpa using h3)
  simpa using h

/-- `v = 1`, `w = 5` (discriminant `-419`): `287 = 9^2 + 9*9 + 125` is a term. -/
theorem isTerm_family_example : IsTerm (9 ^ 2 + 9 * 1 ^ 3 * 9 * 1 + 5 ^ 3 * 1 ^ 2) :=
  isTerm_of_family 1 5 9 1 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num)

/-! ## Identities over `ℤ[ω]` (Section 3.3 of the paper) -/

/-- The conic `n = c = 4`, `s = 1`. -/
theorem cube_identity_n4 (u v : ℤ) :
    (u ^ 2 - u * v + v ^ 2) ^ 3 =
      (601 * u ^ 2 - 1153 * u * v + 553 * v ^ 2) ^ 3 + (-600 * u ^ 2 + 1152 * u * v - 552 * v ^ 2) ^ 3 +
        (-52 * u ^ 2 + 148 * u * v - 94 * v ^ 2) ^ 3 + (-98 * u ^ 2 + 140 * u * v - 44 * v ^ 2) ^ 3 := by
  ring

/-- The conic `n = c = 9`, `s = 1`. -/
theorem cube_identity_n9 (u v : ℤ) :
    (u ^ 2 - u * v + v ^ 2) ^ 3 =
      (6643 * u ^ 2 - 13123 * u * v + 6481 * v ^ 2) ^ 3 + (-6642 * u ^ 2 + 13122 * u * v - 6480 * v ^ 2) ^ 3 +
        (-249 * u ^ 2 + 735 * u * v - 483 * v ^ 2) ^ 3 + (-489 * u ^ 2 + 723 * u * v - 237 * v ^ 2) ^ 3 := by
  ring

theorem isTerm_601 : IsTerm 601 :=
  ⟨1, 52, 98, 600, by norm_num, by norm_num, by norm_num, by norm_num, by norm_num⟩

theorem isTerm_2503 : IsTerm 2503 :=
  ⟨7, 118, 506, 2496, by norm_num, by norm_num, by norm_num, by norm_num, by norm_num⟩

/-! ## The hardest prime below `10^11` (Section 9.3 of the paper) -/

theorem isTerm_87932684933 : IsTerm 87932684933 :=
  ⟨78235168566, 54181421621, 11056415757, 34382103483,
    by norm_num, by norm_num, by norm_num, by norm_num, by norm_num⟩

end A274334

#print axioms A274334.isTerm_of_family
#print axioms A274334.isTerm_87932684933
