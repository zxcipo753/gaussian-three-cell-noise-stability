import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds

namespace CenteredArc

/-- Three angular masses, in coordinates v (a smallest mass) and u
(the nonnegative difference of the other two masses). -/
theorem simplex_trigonometric (v u : ℝ) (hv : 0 ≤ v) (hv' : v ≤ 1/3)
    (hu : 0 ≤ u) (hu' : u ≤ 1) :
    6 * ((v-1/3)^2 + ((1-v+u)/2-1/3)^2 + ((1-v-u)/2-1/3)^2) ≤
    3 + 2 * (Real.cos (2*(Real.pi*v)) + Real.cos (Real.pi*(1-v+u)) +
      Real.cos (Real.pi*(1-v-u))) := by
  have p := Real.pi_pos
  have hz : (0:ℝ) ∈ Set.Icc (-(Real.pi/2)) (Real.pi/2) := by constructor <;> linarith
  have ht : Real.pi/3 ∈ Set.Icc (-(Real.pi/2)) (Real.pi/2) := by constructor <;> linarith
  have ha : 0 ≤ 1-3*v := by linarith
  have hb : 0 ≤ 3*v := by linarith
  have h := strictConcaveOn_cos_Icc.concaveOn.2 hz ht ha hb (by ring)
  simp only [smul_eq_mul, Real.cos_zero, Real.cos_pi_div_three, mul_one,
    mul_zero, zero_add] at h
  rw [show 3*v*(Real.pi/3) = Real.pi*v by ring] at h
  have hc : 1/2 ≤ Real.cos (Real.pi*v) := by linarith
  have hs := Real.le_sin_mul hu hu'
  have hs2 := pow_le_pow_left₀ hu hs 2
  have hd := Real.sin_sq_eq_half_sub (Real.pi/2*u)
  rw [show 2*(Real.pi/2*u) = Real.pi*u by ring] at hd
  have hu2 : 2*u^2 ≤ 1 - Real.cos (Real.pi*u) := by linarith
  have hv2 := pow_le_pow_left₀ (show 0 ≤ 1-3*v by linarith)
    (show 1-3*v ≤ 2*Real.cos (Real.pi*v)-1 by linarith) 2
  have hprod : 4*(1/2:ℝ)*(2*u^2) ≤ 4*Real.cos (Real.pi*v)*(1-Real.cos (Real.pi*u)) :=
    mul_le_mul (by linarith) hu2 (by positivity) (by linarith)
  rw [show Real.pi*(1-v+u)=Real.pi-(Real.pi*v-Real.pi*u) by ring,
      show Real.pi*(1-v-u)=Real.pi-(Real.pi*v+Real.pi*u) by ring,
      Real.cos_pi_sub, Real.cos_pi_sub, Real.cos_add, Real.cos_sub, Real.cos_two_mul]
  nlinarith [sq_nonneg u]

#print axioms simplex_trigonometric
end CenteredArc
