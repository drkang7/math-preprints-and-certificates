import Std

namespace ConwayInvariantTriangles

theorem trace_count (triangles a b : Int)
    (trivialCharacter : 7 * a = 114 + 2 * triangles)
    (otherCharacter : 7 * b = 132 - triangles)
    (sameMultiplicity : a = b) :
    triangles = 6 ∧ a = 18 ∧ b = 18 := by
  omega

/-- The row equation at a positive two needs eight units of negative mass.
Counting each negative entry once gives 2*minusTwo+minusOne. The at most
two doubled neighbours contribute at most 2+minusTwo additional units.
The sign-reversed row gives the second inequality. -/
theorem sparse_integral_root (plusTwo minusTwo plusOne minusOne : Nat)
    (squaredNorm : 4 * (plusTwo + minusTwo) + plusOne + minusOne = 14)
    (balanced : 2 * plusTwo + plusOne = 2 * minusTwo + minusOne)
    (positiveRow : plusTwo > 0 →
      8 ≤ (2 * minusTwo + minusOne) + 2 + minusTwo)
    (negativeRow : minusTwo > 0 →
      8 ≤ (2 * plusTwo + plusOne) + 2 + plusTwo) :
    plusTwo ≤ 1 ∧ minusTwo ≤ 1 := by
  omega

theorem exceptional_multiplicity (n0 n1 n2 n3 n4 n5 n6 : Nat)
    (total : n0+n1+n2+n3+n4+n5+n6 = 27)
    (first : n1+2*n2+3*n3+4*n4+5*n5+6*n6 = 72)
    (second : n1+4*n2+9*n3+16*n4+25*n5+36*n6 = 252) :
    n0+n2+n3+n5+n6 = 3*(n0+n5+2*n6) := by
  omega

theorem empty_support_residue (k : Int) (h : k = 1 ∨ k = 4) :
    (22-2*k) % 3 = 2 := by
  omega

end ConwayInvariantTriangles
