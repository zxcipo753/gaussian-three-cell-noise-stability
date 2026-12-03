import Mathlib.Tactic

namespace HalfCorrelation

/-- Truncated-square correction in the self-overlap of a centered arc. -/
def edge (h p : ℝ) := (max (h - p) 0)^2 + (max (h - (1-p)) 0)^2

private theorem rescale (h p : ℝ) (hh : 0 ≤ h) (hb : h ≤ 1/3) (hp : 0 ≤ p) :
    (max (h-p) 0)^2 ≤ 9*h^2*(max (1/3-p) 0)^2 := by
  have bound : max (h-p) 0 ≤ 3*h*max (1/3-p) 0 := by
    apply max_le
    · have hl := le_max_left (1/3-p) (0:ℝ)
      nlinarith [mul_nonneg hp (show 0 ≤ 1-3*h by linarith),
                 mul_nonneg hh (sub_nonneg.mpr hl)]
    · positivity
  nlinarith [sq_le_sq' (show -(3*h*max (1/3-p) 0) ≤ max (h-p) 0 by
                            have hn : 0 ≤ 3*h*max (1/3-p) 0 := by positivity
                            have hm := le_max_right (h-p) (0:ℝ)
                            linarith) bound]

private theorem at_third {a b c : ℝ} (ha : 0 ≤ a) (hab : a ≤ b)
    (hbc : b ≤ c) (hs : a+b+c=1) :
    3*(edge (1/3) a+edge (1/3) b+edge (1/3) c) ≤
    2*((a-1/3)^2+(b-1/3)^2+(c-1/3)^2) := by
  have ha' : a ≤ 1/3 := by linarith
  have hc' : 1/3 ≤ c := by linarith
  have hb' : b ≤ 2/3 := by linarith
  unfold edge
  rw [max_eq_left (by linarith : 0 ≤ 1/3-a),
      max_eq_right (by linarith : 1/3-(1-a) ≤ 0),
      max_eq_right (by linarith : 1/3-(1-b) ≤ 0),
      max_eq_right (by linarith : 1/3-c ≤ 0)]
  by_cases h : b ≤ 1/3
  · rw [max_eq_left (by linarith : 0 ≤ 1/3-b)]
    have hc1 : c ≤ 1 := by linarith
    have t := max_le (show 1/3-(1-c) ≤ (c-1/3)/2 by linarith)
                     (show 0 ≤ (c-1/3)/2 by linarith)
    have t2 := sq_le_sq' (show -((c-1/3)/2) ≤ max (1/3-(1-c)) 0 by
      have := le_max_right (1/3-(1-c)) (0:ℝ)
      linarith) t
    have repl : c = 1-a-b := by linarith
    rw [repl] at t2 ⊢
    nlinarith [mul_nonneg (sub_nonneg.mpr ha') (sub_nonneg.mpr h),
               sq_nonneg (1-a-b-(1:ℝ)/3)]
  · rw [max_eq_right (by linarith : 1/3-b ≤ 0),
        max_eq_right (by linarith : 1/3-(1-c) ≤ 0)]
    have repl : a = 1-b-c := by linarith
    rw [repl]
    nlinarith [sq_nonneg (b-c)]

/-- Sorting the three colors costs nothing, since both sides are symmetric. -/
theorem small_bandwidth_bound {a b c h : ℝ} (ha : 0 ≤ a) (hab : a ≤ b)
    (hbc : b ≤ c) (hs : a+b+c=1) (hh : 0 ≤ h) (hh' : h ≤ 1/3) :
    edge h a+edge h b+edge h c ≤ 6*h^2*((a-1/3)^2+(b-1/3)^2+(c-1/3)^2) := by
  have term (p : ℝ) (p₀ : 0 ≤ p) (p₁ : p ≤ 1) : edge h p ≤ 9*h^2*edge (1/3) p := by
    unfold edge
    nlinarith [rescale h p hh hh' p₀, rescale h (1-p) hh hh' (by linarith)]
  have ht := at_third ha hab hbc hs
  nlinarith [term a ha (by linarith), term b (by linarith) (by linarith),
             term c (by linarith) (by linarith),
             mul_nonneg (sq_nonneg h) (sub_nonneg.mpr ht)]

/-- Nonconstant part of the self-interaction of an arc for a uniform angular band. -/
noncomputable def bandValue (h p : ℝ) := p*(1-p)-h/2+edge h p/(2*h)

private theorem large_band_envelope (p h : ℝ) (hpos : 0 < h) (hhalf : h ≤ 1/2) :
    bandValue h p ≤ (1/(2*h)-1)*p^2 := by
  have correction : edge h p ≤ (h-p)^2 := by
    unfold edge
    by_cases hp : p ≤ h
    · rw [max_eq_left (by linarith : 0 ≤ h-p),
          max_eq_right (by linarith : h-(1-p) ≤ 0)]
      ring_nf
      exact le_rfl
    · rw [max_eq_right (by linarith : h-p ≤ 0)]
      have hu : max (h-(1-p)) 0 ≤ p-h := max_le (by linarith) (by linarith)
      have hl : -(p-h) ≤ max (h-(1-p)) 0 := by
        have := le_max_right (h-(1-p)) (0:ℝ)
        linarith
      nlinarith [sq_le_sq' hl hu]
  unfold bandValue
  field_simp
  nlinarith

theorem finite_band_comparison {a b c h : ℝ} (ha : 0 ≤ a) (hab : a ≤ b)
    (hbc : b ≤ c) (hs : a+b+c=1) (hh : 0 < h) (hh' : h ≤ 1/2) :
    (if h ≤ 1/3 then 1-3*h else 1-1/(2*h)) *
      ((a-1/3)^2+(b-1/3)^2+(c-1/3)^2) ≤
      3*bandValue h (1/3)-bandValue h a-bandValue h b-bandValue h c := by
  let norm := (a-1/3)^2+(b-1/3)^2+(c-1/3)^2
  have hnorm : norm = a^2+b^2+c^2-1/3 := by
    dsimp [norm]
    linear_combination -(2/3:ℝ)*hs
  by_cases small : h ≤ 1/3
  · rw [if_pos small]
    have eb : edge h (1/3) = 0 := by
      unfold edge
      rw [max_eq_right (by linarith : h-1/3 ≤ 0),
          max_eq_right (by linarith : h-(1-1/3) ≤ 0)]
      norm_num
    have hsml := small_bandwidth_bound ha hab hbc hs hh.le small
    change edge h a+edge h b+edge h c ≤ 6*h^2*norm at hsml
    change (1-3*h)*norm ≤ _
    simp only [bandValue, eb, zero_div, add_zero]
    field_simp
    rw [hnorm] at hsml ⊢
    nlinarith [mul_eq_zero_of_left (sub_eq_zero.mpr hs) h]
  · rw [if_neg small]
    have eb : edge h (1/3) = (h-1/3)^2 := by
      unfold edge
      rw [max_eq_left (by linarith : 0 ≤ h-1/3),
          max_eq_right (by linarith : h-(1-1/3) ≤ 0)]
      ring
    have eqb : bandValue h (1/3) = (1/(2*h)-1)*(1/3)^2 := by
      unfold bandValue
      rw [eb]
      field_simp
      ring
    have h1 := large_band_envelope a h hh hh'
    have h2 := large_band_envelope b h hh hh'
    have h3 := large_band_envelope c h hh hh'
    rw [eqb]
    change (1-1/(2*h))*norm ≤ _
    rw [hnorm]
    linarith only [h1,h2,h3]

#print axioms small_bandwidth_bound
#print axioms finite_band_comparison
end HalfCorrelation
