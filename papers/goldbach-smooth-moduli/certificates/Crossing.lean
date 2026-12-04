import Std

namespace DivisorBands

/-- The earliest true predicate among the indices through a nonempty endpoint. -/
theorem leastHit (P : Nat → Prop) (N : Nat)
    (hex : ∃ i, i ≤ N ∧ P i) :
    ∃ j, j ≤ N ∧ P j ∧ ∀ k, k < j → ¬ P k := by
  classical
  induction N with
  | zero =>
      obtain ⟨i, hi, h⟩ := hex
      have hz : i = 0 := by omega
      subst i
      exact ⟨0, Nat.le_refl _, h, by intro k hk; omega⟩
  | succ n ih =>
      by_cases old : ∃ i, i ≤ n ∧ P i
      · obtain ⟨j, hj, hp, hfirst⟩ := ih old
        exact ⟨j, Nat.le_trans hj (Nat.le_succ n), hp, hfirst⟩
      · obtain ⟨i, hi, hp⟩ := hex
        have hn : ¬ i ≤ n := fun h => old ⟨i, h, hp⟩
        exact ⟨i, hi, hp, by
          intro k hk hpk
          exact old ⟨k, by omega, hpk⟩⟩

/-- At the first crossing an overshoot obeys any bound valid on crossing edges.
The path itself can take values in any type, including real numbers. -/
theorem firstCrossingBound {α : Type} (v : Nat → α) (hit small : α → Prop)
    (N : Nat) (h₀ : ¬ hit (v 0)) (hend : hit (v N))
    (hedge : ∀ i, i < N → ¬ hit (v i) → hit (v (i+1)) → small (v (i+1))) :
    ∃ j, j ≤ N ∧ hit (v j) ∧ small (v j) ∧ ∀ i, i < j → ¬ hit (v i) := by
  obtain ⟨j, hj, hh, hf⟩ := leastHit (fun i => hit (v i)) N ⟨N, Nat.le_refl _, hend⟩
  cases j with
  | zero => exact False.elim (h₀ hh)
  | succ i =>
      have he := hedge i (by omega) (hf i (by omega)) hh
      exact ⟨i+1, hj, hh, he, hf⟩

/-- Concrete signed arithmetic check allowing a zero at the very first crossing. -/
theorem integerCrossing (v : Nat → Int) (N : Nat) (B : Int)
    (h₀ : 0 < v 0) (hend : v N ≤ 0)
    (hstep : ∀ i, i < N → v i - v (i+1) ≤ B) :
    ∃ j, j ≤ N ∧ v j ≤ 0 ∧ -B ≤ v j ∧ ∀ i, i < j → ¬ v i ≤ 0 := by
  apply firstCrossingBound v (fun z => z ≤ 0) (fun z => -B ≤ z) N
  · omega
  · exact hend
  · intro i hi hb _
    have hs := hstep i hi
    omega

#print axioms leastHit
#print axioms firstCrossingBound
#print axioms integerCrossing

end DivisorBands
