import Lean.Data.RBMap

/- Exact finite check of the integer convolution in Theorem 1.1.
   Lean core library, no Mathlib dependency. Tested with Lean 4.8.0.
   All displayed propositions use ordinary kernel reduction.
-/
namespace NonnegativeConvolution
open Lean

def points : List Int :=
  let positive := (List.range 17).map (fun j => Int.ofNat (546 + 34*j + j*j%17))
  positive ++ positive.map (fun x => -x)

def input : List (Int × Int) := (0,11) :: points.map (fun x => (x,1))
def filter : List (Int × Int) := (0,-4) :: points.map (fun x => (x,1))
abbrev Counts := RBMap Int Int compare

def convolution : Counts :=
  filter.foldl (fun counts a =>
    input.foldl (fun acc b =>
      let key := a.1+b.1
      acc.insert key ((acc.find? key).getD 0 + a.2*b.2)) counts)
    (RBMap.empty : Counts)

def outputEnergy : Int := convolution.fold (fun e _ v => e+v*v) 0

set_option maxRecDepth 20000
set_option maxHeartbeats 20000000

theorem nodes : (filter.map Prod.fst).length = 35 ∧
    ((filter.map Prod.fst).eraseDups).length = 35 := by decide

theorem signs : input.all (fun p => decide (0 ≤ p.2)) = true := by decide

theorem exact_input :
    filter.foldl (fun s p => s+p.2) 0 = (30 : Int) ∧
    input.foldl (fun s p => s+p.2*p.2) 0 = (155 : Int) := by decide

theorem exact_output : outputEnergy = 3976 := by decide

theorem failure : 35*outputEnergy < 155*30^2 := by
  rw [exact_output]
  decide

end NonnegativeConvolution

