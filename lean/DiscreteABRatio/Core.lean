import Mathlib

namespace DiscreteABRatio

/-- Step 2a (Interior contact exclusion): if `f : ℕ → ℝ` satisfies `f 0 = 0`,
`f j ≤ 0` for `j ≤ i`, and strict discrete concavity `f (j - 1) + f (j + 1) < 2 * f j`
for all `0 < j < i` with `1 < i`, then `f i < 0` strictly. -/
theorem noInteriorContact (f : ℕ → ℝ) (i : ℕ) (hi : 1 < i)
    (h0 : f 0 = 0) (hne : ∀ j ≤ i, f j ≤ 0)
    (hc : ∀ j, 0 < j → j < i → f (j - 1) + f (j + 1) < 2 * f j) :
    f i < 0 := by
  have hstep : ∀ k, 1 ≤ k → k ≤ i →
      f k - f (k - 1) ≤ 0 ∧ (2 ≤ k → f k - f (k - 1) < 0 ∧ f k < 0) := by
    intro k hk1 hki
    induction k with
    | zero => omega
    | succ m ih =>
      by_cases hm0 : m = 0
      · subst hm0
        refine ⟨?_, fun h2 => by omega⟩
        have h1 : f 1 ≤ 0 := hne 1 hki
        linarith [h0]
      · have hm1 : 1 ≤ m := Nat.one_le_iff_ne_zero.mpr hm0
        have hmi : m ≤ i := Nat.le_of_succ_le hki
        obtain ⟨hdiff_m, _⟩ := ih hm1 hmi
        have hcm : f (m - 1) + f (m + 1) < 2 * f m := hc m hm1 (Nat.lt_of_succ_le hki)
        have hdiff_succ : f (m + 1) - f m < 0 := by linarith
        have hm_le : f m ≤ 0 := hne m hmi
        refine ⟨le_of_lt hdiff_succ, fun _ => ⟨hdiff_succ, ?_⟩⟩
        linarith
  exact (hstep i (by omega) le_rfl).2 hi |>.2

/-- Step 2b (Constant shift drop): adding a positive constant `b > 0` to a pair
of eigenvalues `0 < lam1 < lam2` strictly decreases their ratio. -/
theorem shiftRatioDrop (lam1 lam2 b : ℝ)
    (h1 : 0 < lam1) (h12 : lam1 < lam2) (hb : 0 < b) :
    (lam2 + b) / (lam1 + b) < lam2 / lam1 := by
  have h1b : 0 < lam1 + b := by linarith
  rw [div_lt_div_iff₀ h1b h1]
  nlinarith

/-- Step 3a (First-moment envelope): if `K > 0` and `M` satisfies the discrete
Cauchy-Schwarz moment lower bound `n - K * (n^3 - n) / 6 ≤ M` for every `n : ℕ`,
then `8 ≤ 9 * K * M^2`. -/
theorem momentEnvelope (M K : ℝ) (hK : 0 < K)
    (h : ∀ n : ℕ, (n : ℝ) - K * ((n : ℝ) ^ 3 - (n : ℝ)) / 6 ≤ M) :
    8 ≤ 9 * K * M ^ 2 := by
  set x : ℝ := Real.sqrt (2 / K)
  have hx_pos : 0 < x := Real.sqrt_pos.mpr (div_pos two_pos hK)
  have hx_sq : x ^ 2 = 2 / K := Real.sq_sqrt (le_of_lt (div_pos two_pos hK))
  set m : ℕ := Nat.floor x
  set s : ℝ := x - (m : ℝ)
  have hs0 : 0 ≤ s := sub_nonneg.mpr (Nat.floor_le (le_of_lt hx_pos))
  have hs1 : s ≤ 1 := by
    have hlt : x < (m : ℝ) + 1 := Nat.lt_floor_add_one x
    linarith
  have hm := h m
  have hm1 := h (m + 1)
  push_cast at hm1
  have hcomb : (1 - s) * ((m : ℝ) - K * ((m : ℝ) ^ 3 - (m : ℝ)) / 6) +
      s * (((m : ℝ) + 1) - K * (((m : ℝ) + 1) ^ 3 - ((m : ℝ) + 1)) / 6) ≤ M := by
    have h1s : 0 ≤ 1 - s := sub_nonneg.mpr hs1
    nlinarith
  have hlin : (1 - s) * (m : ℝ) + s * ((m : ℝ) + 1) = x := by
    dsimp [s]
    ring
  have hcub_gap : x ^ 3 - ((1 - s) * ((m : ℝ) ^ 3 - (m : ℝ)) +
      s * (((m : ℝ) + 1) ^ 3 - ((m : ℝ) + 1))) =
      (m : ℝ) * (3 * (s - 1 / 2) ^ 2 + 1 / 4) + s ^ 3 := by
    dsimp [s]
    ring
  have hcub_nonneg : 0 ≤ (m : ℝ) * (3 * (s - 1 / 2) ^ 2 + 1 / 4) + s ^ 3 := by
    positivity
  have hcub_le : (1 - s) * ((m : ℝ) ^ 3 - (m : ℝ)) +
      s * (((m : ℝ) + 1) ^ 3 - ((m : ℝ) + 1)) ≤ x ^ 3 := by
    linarith
  have hx_bound : x - K * x ^ 3 / 6 ≤ M := by
    have hK6 : 0 ≤ K / 6 := by linarith
    have hmul : K / 6 * ((1 - s) * ((m : ℝ) ^ 3 - (m : ℝ)) +
        s * (((m : ℝ) + 1) ^ 3 - ((m : ℝ) + 1))) ≤ K / 6 * x ^ 3 :=
      mul_le_mul_of_nonneg_left hcub_le hK6
    linarith
  have hx_simp : x - K * x ^ 3 / 6 = 2 / 3 * x := by
    have hKx2 : K * x ^ 2 = 2 := by
      rw [hx_sq]
      field_simp [ne_of_gt hK]
    calc
      x - K * x ^ 3 / 6 = x - (K * x ^ 2) * x / 6 := by ring
      _ = x - 2 * x / 6 := by rw [hKx2]
      _ = 2 / 3 * x := by ring
  have hM_lb : 2 / 3 * x ≤ M := by linarith
  have hM_sq : (2 / 3 * x) ^ 2 ≤ M ^ 2 := by
    nlinarith [hx_pos]
  have h49 : 4 / 9 * (2 / K) ≤ M ^ 2 := by
    have hsq_eq : (2 / 3 * x) ^ 2 = 4 / 9 * (2 / K) := by
      calc
        (2 / 3 * x) ^ 2 = 4 / 9 * x ^ 2 := by ring
        _ = 4 / 9 * (2 / K) := by rw [hx_sq]
    linarith
  have h9K : 0 < 9 * K := by linarith
  have := mul_le_mul_of_nonneg_left h49 (le_of_lt h9K)
  have hlhs : 9 * K * (4 / 9 * (2 / K)) = 8 := by
    field_simp [ne_of_gt hK]
    ring
  linarith

/-- Step 3b (Short-subpath strict bound): for `R ≥ 18/5`, `M > 0`, `t ≥ 0`,
`8 ≤ 9 * K * M^2`, `a ≤ R * M < a + 1`, and `b * (a + 1)^2 ≤ 40`, we have
`b + t * a < R * (K + t * M)`. -/
theorem shortPathStrict (R M K t a b : ℝ)
    (hR : 18 / 5 ≤ R) (hM : 0 < M) (ht : 0 ≤ t)
    (hK : 8 ≤ 9 * K * M ^ 2) (ha : a ≤ R * M) (hb : R * M < a + 1)
    (hkin : b * (a + 1) ^ 2 ≤ 40) :
    b + t * a < R * (K + t * M) := by
  have hR_pos : 0 < R := by linarith
  have hK_pos : 0 < K := by
    rcases le_or_gt K 0 with hKle | hKgt
    · have hM2 : 0 ≤ M ^ 2 := sq_nonneg M
      have : 9 * K * M ^ 2 ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (by linarith) hM2
      linarith
    · exact hKgt
  have hta : t * a ≤ R * (t * M) := by nlinarith
  have hkin_strict : b < R * K := by
    rcases le_or_gt b 0 with hb0 | hb0
    · exact lt_of_le_of_lt hb0 (mul_pos hR_pos hK_pos)
    · have hRM_pos : 0 < R * M := mul_pos hR_pos hM
      have hRM_sq : (R * M) ^ 2 < (a + 1) ^ 2 := by nlinarith
      have hb_sq : b * (R * M) ^ 2 < 40 := by
        have : b * (R * M) ^ 2 < b * (a + 1) ^ 2 := mul_lt_mul_of_pos_left hRM_sq hb0
        linarith
      have hR2 : (18 / 5 : ℝ) ^ 2 ≤ R ^ 2 := by nlinarith
      have hR3 : (18 / 5 : ℝ) ^ 3 ≤ R ^ 3 := by nlinarith
      have h360 : (360 : ℝ) < 8 * R ^ 3 := by
        linarith [show (360 : ℝ) < 8 * (18 / 5 : ℝ) ^ 3 by norm_num]
      have hKM2 : 8 * R ^ 3 ≤ R ^ 3 * (9 * K * M ^ 2) := by
        have hR3_nonneg : 0 ≤ R ^ 3 := by positivity
        linarith [mul_le_mul_of_nonneg_left hK hR3_nonneg]
      have hfinal : 9 * b * R ^ 2 * M ^ 2 < 9 * (R * K) * R ^ 2 * M ^ 2 := by
        have h9b : 9 * b * R ^ 2 * M ^ 2 = 9 * (b * (R * M) ^ 2) := by ring
        have hrhs : 9 * (R * K) * R ^ 2 * M ^ 2 = R ^ 3 * (9 * K * M ^ 2) := by ring
        linarith
      have hfac : 0 < 9 * R ^ 2 * M ^ 2 := by positivity
      have hmul_eq : 9 * b * R ^ 2 * M ^ 2 = b * (9 * R ^ 2 * M ^ 2) := by ring
      have hmul_eq2 : 9 * (R * K) * R ^ 2 * M ^ 2 = (R * K) * (9 * R ^ 2 * M ^ 2) := by ring
      have hdiv : b * (9 * R ^ 2 * M ^ 2) < (R * K) * (9 * R ^ 2 * M ^ 2) := by linarith
      exact lt_of_mul_lt_mul_right hdiv (le_of_lt hfac)
  linarith

end DiscreteABRatio
