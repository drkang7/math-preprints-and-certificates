import Mathlib.Combinatorics.SimpleGraph.StronglyRegular
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.NormNum

namespace ConwayHamming

set_option maxRecDepth 100000
set_option maxHeartbeats 5000000

abbrev Word := Fin 27

def dist (a b : Word) : Nat :=
  (if a.val / 9 = b.val / 9 then 0 else 1) +
  (if a.val / 3 % 3 = b.val / 3 % 3 then 0 else 1) +
  (if a.val % 3 = b.val % 3 then 0 else 1)

def mid (a b : Word) : Finset Word :=
  Finset.univ.filter fun c => dist a c = 1 ∧ dist b c = 1

def corner (i : Fin 4) (b : Bool) : Word :=
  let x := 1
  let y := 1 + i.val / 2
  let z := 1 + i.val % 2
  Fin.ofNat 27 (if b then 9 * (3-x) + 3 * (3-y) + (3-z) else 9*x + 3*y + z)

-- The finite geometry is reduced with Lean's decision procedure.
private theorem cube_cases : ∀ a b : Word, a ≠ b → dist a b ≠ 1 →
    (2 ≤ (mid a b).card ∨
       ∃ c : Word, dist a c = 1 ∧ b ≠ c ∧ a ∉ mid b c ∧ 2 ≤ (mid b c).card) := by decide
private theorem corner_far : ∀ (i : Fin 4) (b : Bool), dist 0 (corner i b) ≠ 1 ∧
    (0 : Word) ≠ corner i b ∧ (mid 0 (corner i b)).card = 0 := by decide
private theorem corner_distinct : ∀ i : Fin 4, corner i false ≠ corner i true := by decide
private theorem corner_short : ∀ (i j : Fin 4) (b c : Bool), i ≠ j →
    corner i b ≠ corner j c ∧
    (mid (corner i b) (corner j c)).card =
      (if dist (corner i b) (corner j c) = 1 then 1 else 2) := by decide
private theorem six :
    (Finset.univ.filter fun x : Word => dist 0 x = 1).card = 6 := by decide

variable {V : Type*} [Fintype V] [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj]

def cn (a b : V) : Finset V := G.neighborFinset a ∩ G.neighborFinset b

private theorem mem_cn {a b c : V} : c ∈ cn G a b ↔ G.Adj a c ∧ G.Adj b c := by
  simp [cn, SimpleGraph.mem_neighborFinset]

private theorem card_cn (a b : V) : (cn G a b).card = Fintype.card (G.commonNeighbors a b) := by
  have he : cn G a b = (G.commonNeighbors a b).toFinset := by
    ext z
    rw [mem_cn, Set.mem_toFinset]
    rfl
  rw [he, Set.toFinset_card]

variable {n k : Nat} (srg : G.IsSRGWith n k 1 2)

include srg in
private theorem cn_cap {a b : V} (ne : a ≠ b) : (cn G a b).card ≤ 2 := by
  rw [card_cn]
  by_cases h : G.Adj a b
  · rw [srg.of_adj a b h]
    decide
  · rw [srg.of_not_adj ne h]

variable (f : Word ↪ V) (edge : ∀ a b, dist a b = 1 → G.Adj (f a) (f b))

include edge in
private theorem internal (a b : Word) :
    (mid a b).map f ⊆ cn G (f a) (f b) := by
  intro z hz
  obtain ⟨w, hw, rfl⟩ := Finset.mem_map.mp hz
  obtain ⟨ha,hb⟩ := (Finset.mem_filter.mp hw).2
  exact (mem_cn G).mpr ⟨edge a w ha,edge b w hb⟩

include edge srg in
private theorem induced (a b : Word) : G.Adj (f a) (f b) ↔ dist a b = 1 := by
  refine ⟨?_, edge a b⟩
  intro hab
  by_contra bad
  have ne : a ≠ b := by
    intro eq
    subst b
    exact G.irrefl hab
  rcases cube_cases a b ne bad with many | ⟨c, hac, hbc, hm, many⟩
  · have bound := Finset.card_le_card (internal G f edge a b)
    rw [Finset.card_map, card_cn, srg.of_adj _ _ hab] at bound
    omega
  · have subset : insert (f a) ((mid b c).map f) ⊆ cn G (f b) (f c) := by
      apply Finset.insert_subset
      · exact (mem_cn G).mpr ⟨G.adj_symm hab,G.adj_symm (edge a c hac)⟩
      · exact internal G f edge b c
    have notin : f a ∉ (mid b c).map f := by simpa using hm
    have h := Finset.card_le_card subset
    rw [Finset.card_insert_of_notMem notin, Finset.card_map] at h
    have cap := cn_cap G srg (f.injective.ne hbc)
    omega


private def spec (i : Fin 4) (b : Bool) : Finset V := cn G (f 0) (f (corner i b))

private def bundle (i : Fin 4) : Finset V := spec G f i false ∪ spec G f i true

include srg edge in
private theorem spec_card (i : Fin 4) (b : Bool) : (spec G f i b).card = 2 := by
  rw [spec, card_cn]
  exact srg.of_not_adj (f.injective.ne (corner_far i b).2.1)
    (fun h => (corner_far i b).1 ((induced G srg f edge _ _).mp h))

include srg edge in
private theorem outside (i : Fin 4) (b : Bool) (w : Word) : f w ∉ spec G f i b := by
  intro h
  obtain ⟨a,c⟩ := (mem_cn G).mp h
  have hm : w ∈ mid 0 (corner i b) := Finset.mem_filter.mpr
    ⟨Finset.mem_univ _, (induced G srg f edge _ _).mp a, (induced G srg f edge _ _).mp c⟩
  have emp : mid 0 (corner i b) = ∅ := Finset.card_eq_zero.mp (corner_far i b).2.2
  simp [emp] at hm

include srg edge in
private theorem separate {i j : Fin 4} (hne : i ≠ j) (b c : Bool) :
    Disjoint (spec G f i b) (spec G f j c) := by
  apply Finset.disjoint_left.mpr
  intro z hz hz'
  let u := corner i b
  let v := corner j c
  have hu := (mem_cn G).mp hz
  have hv := (mem_cn G).mp hz'
  have hsize : (cn G (f u) (f v)).card = (mid u v).card := by
    rw [card_cn, (corner_short i j b c hne).2]
    split_ifs with h
    · exact srg.of_adj _ _ (edge _ _ h)
    · exact srg.of_not_adj (f.injective.ne (corner_short i j b c hne).1)
        (fun hh => h ((induced G srg f edge _ _).mp hh))
  have he : (mid u v).map f = cn G (f u) (f v) := Finset.eq_of_subset_of_card_le
    (internal G f edge u v) (by simp [hsize])
  have hzmid : z ∈ (mid u v).map f := he ▸ (mem_cn G).mpr ⟨hu.2, hv.2⟩
  obtain ⟨w, _, rfl⟩ := Finset.mem_map.mp hzmid
  exact outside G srg f edge i b w hz

include srg in
private theorem at_most_one (i : Fin 4) :
    ((spec G f i false) ∩ (spec G f i true)).card ≤ 1 := by
  apply Finset.card_le_one_iff.mpr
  intro x y hx hy
  by_contra neq
  obtain ⟨hx₁,hx₂⟩ := Finset.mem_inter.mp hx
  obtain ⟨hy₁,hy₂⟩ := Finset.mem_inter.mp hy
  have xa := (mem_cn G).mp hx₁
  have xb := (mem_cn G).mp hx₂
  have ya := (mem_cn G).mp hy₁
  have yb := (mem_cn G).mp hy₂
  let three : Finset V := {f 0, f (corner i false), f (corner i true)}
  have hthree : three.card = 3 := by
    have h₁ := f.injective.ne (corner_far i false).2.1
    have h₂ := f.injective.ne (corner_far i true).2.1
    have h₃ := f.injective.ne (corner_distinct i)
    simp [three,h₁,h₂,h₃]
  have sub : three ⊆ cn G x y := by
    intro p hp
    simp only [three, Finset.mem_insert, Finset.mem_singleton] at hp
    rcases hp with rfl | rfl | rfl
    · exact (mem_cn G).mpr ⟨xa.1.symm,ya.1.symm⟩
    · exact (mem_cn G).mpr ⟨xa.2.symm,ya.2.symm⟩
    · exact (mem_cn G).mpr ⟨xb.2.symm,yb.2.symm⟩
  have h := Finset.card_le_card sub
  have cap := cn_cap G srg neq
  omega

include edge srg in
theorem minimum_local_degree : 18 ≤ k := by
  let all : Finset V := Finset.univ.biUnion (bundle G f)
  let known : Finset V := (Finset.univ.filter fun x : Word => dist 0 x = 1).map f
  have hknown : known.card = 6 := by simpa [known] using six
  have allsub : all ⊆ G.neighborFinset (f 0) := by
    intro z hz
    obtain ⟨i, _, hi⟩ := Finset.mem_biUnion.mp hz
    rcases Finset.mem_union.mp hi with h | h
    · exact (G.mem_neighborFinset _ _).mpr ((mem_cn G).mp h).1
    · exact (G.mem_neighborFinset _ _).mpr ((mem_cn G).mp h).1
  have ksub : known ⊆ G.neighborFinset (f 0) := by
    intro z hz
    obtain ⟨w,hw,rfl⟩ := Finset.mem_map.mp hz
    exact (G.mem_neighborFinset _ _).mpr (edge 0 w (Finset.mem_filter.mp hw).2)
  have disjoint : Disjoint all known := by
    apply Finset.disjoint_left.mpr
    intro z hz hz'
    obtain ⟨i,_,hi⟩ := Finset.mem_biUnion.mp hz
    obtain ⟨w,_,rfl⟩ := Finset.mem_map.mp hz'
    rcases Finset.mem_union.mp hi with h | h
    · exact outside G srg f edge i false w h
    · exact outside G srg f edge i true w h
  have hbi : ((Finset.univ : Finset (Fin 4)) : Set (Fin 4)).PairwiseDisjoint (bundle G f) := by
    intro i _ j _ hij
    apply Finset.disjoint_left.mpr
    intro z zi zj
    rcases Finset.mem_union.mp zi with zi | zi <;> rcases Finset.mem_union.mp zj with zj | zj
    · exact Finset.disjoint_left.mp (separate G srg f edge hij false false) zi zj
    · exact Finset.disjoint_left.mp (separate G srg f edge hij false true) zi zj
    · exact Finset.disjoint_left.mp (separate G srg f edge hij true false) zi zj
    · exact Finset.disjoint_left.mp (separate G srg f edge hij true true) zi zj
  have ab : ∀ i : Fin 4, 3 ≤ (bundle G f i).card := by
    intro i
    have h := Finset.card_union_add_card_inter (spec G f i false) (spec G f i true)
    rw [spec_card G srg f edge i false, spec_card G srg f edge i true] at h
    have hm := at_most_one G srg f i
    change 3 ≤ (spec G f i false ∪ spec G f i true).card
    omega
  have hall : 12 ≤ all.card := by
    rw [show all.card = _ from Finset.card_biUnion hbi]
    exact le_trans (by decide : 12 ≤ ∑ _i : Fin 4, 3) (Finset.sum_le_sum fun i _ => ab i)
  have huse := Finset.card_le_card (Finset.union_subset allsub ksub)
  rw [Finset.card_union_of_disjoint disjoint, hknown] at huse
  have deg : (G.neighborFinset (f 0)).card = k := srg.regular.degree_eq _
  omega

include edge srg in
theorem no_conway_cube (hk : k = 14) : False := by
  have h := minimum_local_degree G srg f edge
  omega

#print axioms ConwayHamming.minimum_local_degree
#print axioms ConwayHamming.no_conway_cube

end ConwayHamming
