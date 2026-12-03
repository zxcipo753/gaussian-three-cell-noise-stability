import Mathlib.Tactic
import Mathlib.MeasureTheory.Integral.Bochner.Basic

open MeasureTheory
open scoped ENNReal

namespace CenteredArc

/-- Temple's residual upper bound, in its spectral probability measure formulation.
The trial shift need not equal the true Rayleigh quotient. -/
theorem spectral_residual_bound
    (μ : Measure ℝ) [IsProbabilityMeasure μ] (top gap q shift : ℝ)
    (hg : gap < q) (horder : gap ≤ top)
    (hx : Integrable (fun x : ℝ => x) μ)
    (hr : Integrable (fun x : ℝ => (x-shift)^2) μ)
    (hq : (∫ x : ℝ, x ∂μ) = q)
    (hsupport : ∀ᵐ x ∂μ, x ≤ gap ∨ x = top) :
    top ≤ q + (∫ x : ℝ, (x-shift)^2 ∂μ)/(q-gap) := by
  let a : ℝ := top + gap - 2*shift
  let b : ℝ := (top-q)*(q-gap) + (q-shift)^2
  have hdev : Integrable (fun x : ℝ => x-q) μ := hx.sub (integrable_const q)
  have hlin : Integrable (fun x : ℝ => a*(x-q)) μ := hdev.const_mul a
  have hpoint : ∀ᵐ x ∂μ, b + a*(x-q) ≤ (x-shift)^2 := by
    filter_upwards [hsupport] with x h
    dsimp [a,b]
    rcases h with h | rfl
    · nlinarith [mul_nonneg (sub_nonneg.mpr (h.trans horder)) (sub_nonneg.mpr h)]
    · nlinarith
  have hint := integral_mono_ae ((integrable_const b).add hlin) hr hpoint
  have hz : (∫ x : ℝ, x-q ∂μ) = 0 := by
    rw [integral_sub hx (integrable_const q), hq]
    simp
  change (∫ x : ℝ, b + a*(x-q) ∂μ) ≤ (∫ x : ℝ, (x-shift)^2 ∂μ) at hint
  rw [integral_add (integrable_const b) hlin, integral_const_mul, hz] at hint
  simp at hint
  have hprod : (top-q)*(q-gap) ≤ ∫ x : ℝ, (x-shift)^2 ∂μ := by
    dsimp [b] at hint
    nlinarith [sq_nonneg (q-shift)]
  have hdiv := (le_div_iff₀ (sub_pos.mpr hg)).mpr hprod
  linarith

#print axioms spectral_residual_bound
end CenteredArc
