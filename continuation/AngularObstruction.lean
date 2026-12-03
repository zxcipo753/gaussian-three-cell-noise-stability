import Mathlib.Tactic

namespace CenteredArc

/-- Overlap of an arc of normalized length p with a translate at distance t. -/
def overlap (p t : ℝ) := p - min t (min p (1-p))

theorem missing_color_identity (t : ℝ) (ht : 0 ≤ t) (hh : t ≤ 1/2) :
    overlap 0 t + 2 * overlap (1/2) t - 3 * overlap (1/3) t =
      3 * min t (1/3) - 2*t := by
  unfold overlap
  norm_num
  rw [min_eq_right ht, min_eq_left hh]
  ring

theorem missing_color_loss (t : ℝ) (ht : 0 ≤ t) (hh : t ≤ 1/2) :
    0 ≤ 3 * min t (1/3) - 2*t := by
  rcases le_total t (1/3) with h | h
  · rw [min_eq_left h]; linarith
  · rw [min_eq_right h]; linarith

/-- Directional test of every scalar angular majorant at (0,1/2,1/2). -/
theorem diagonal_forces_defect (U W gain : ℝ)
    (test : gain ≤ (U-2*W)*((0-1/3)^2 + (1/2-1/3)^2 + (1/2-1/3)^2)) :
    6*gain ≤ U-2*W := by
  norm_num at test
  linarith

theorem symmetric_energy (U W h g : ℝ) :
    U*h*g-W*(h^2+g^2) =
      ((U-2*W)*(h^2+g^2)-U*(h-g)^2)/2 := by ring

#print axioms missing_color_identity
#print axioms missing_color_loss
#print axioms diagonal_forces_defect
#print axioms symmetric_energy
end CenteredArc
