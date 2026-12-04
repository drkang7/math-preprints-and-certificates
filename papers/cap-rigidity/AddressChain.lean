import Std

namespace CapFiber

def addressCodes : Array Nat := #[27,54,9,18,3,39,66,48,75,6,42,69,51,78,1,37,64,46,73,31,58,13,22,34,61,16,25,2,38,65,47,74,32,59,14,23,35,62,17,26]

def zeroTriple (i j k : Fin 40) : Bool :=
  let a := addressCodes[i.val]!
  let b := addressCodes[j.val]!
  let c := addressCodes[k.val]!
  [1, 3, 9, 27].all (fun p => ((a/p)%3 + (b/p)%3 + (c/p)%3)%3 == 0)

/-- Two functions satisfying the same third-point rule on occupied triples agree
at every address as soon as they agree at these five specified addresses. -/
theorem fiveDetermine {α : Type} (op : α → α → α) (f g : Fin 40 → α)
    (hf : ∀ i j k : Fin 40, i ≠ j → zeroTriple i j k = true → f k = op (f i) (f j))
    (hg : ∀ i j k : Fin 40, i ≠ j → zeroTriple i j k = true → g k = op (g i) (g j))
    (h2 : f 2 = g 2)
    (h5 : f 5 = g 5)
    (h32 : f 32 = g 32)
    (h38 : f 38 = g 38)
    (h39 : f 39 = g 39)
    : f = g := by
  have step (i j k : Fin 40) (hij : i ≠ j) (hz : zeroTriple i j k = true)
      (hi : f i = g i) (hj : f j = g j) : f k = g k := by
    rw [hf i j k hij hz, hg i j k hij hz, hi, hj]
  have h11 := step 2 5 11 (by decide) (by decide) h2 h5
  have h21 := step 2 38 21 (by decide) (by decide) h2 h38
  have h16 := step 5 38 16 (by decide) (by decide) h5 h38
  have h28 := step 2 16 28 (by decide) (by decide) h2 h16
  have h8 := step 21 32 8 (by decide) (by decide) h21 h32
  have h1 := step 8 11 1 (by decide) (by decide) h8 h11
  have h31 := step 1 16 31 (by decide) (by decide) h1 h16
  have h4 := step 5 8 4 (by decide) (by decide) h5 h8
  have h20 := step 4 32 20 (by decide) (by decide) h4 h32
  have h37 := step 1 20 37 (by decide) (by decide) h1 h20
  have h35 := step 4 21 35 (by decide) (by decide) h4 h21
  have h17 := step 8 39 17 (by decide) (by decide) h8 h39
  have h0 := step 17 28 0 (by decide) (by decide) h17 h28
  have h12 := step 0 5 12 (by decide) (by decide) h0 h5
  have h23 := step 0 32 23 (by decide) (by decide) h0 h32
  have h3 := step 8 12 3 (by decide) (by decide) h8 h12
  have h22 := step 3 39 22 (by decide) (by decide) h3 h39
  have h26 := step 3 35 26 (by decide) (by decide) h3 h35
  have h34 := step 4 22 34 (by decide) (by decide) h4 h22
  have h25 := step 2 34 25 (by decide) (by decide) h2 h34
  have h36 := step 5 17 36 (by decide) (by decide) h5 h17
  have h19 := step 0 36 19 (by decide) (by decide) h0 h36
  have h33 := step 4 19 33 (by decide) (by decide) h4 h19
  have h24 := step 1 33 24 (by decide) (by decide) h1 h33
  have h30 := step 5 23 30 (by decide) (by decide) h5 h23
  have h15 := step 0 30 15 (by decide) (by decide) h0 h30
  have h29 := step 2 15 29 (by decide) (by decide) h2 h15
  have h18 := step 1 29 18 (by decide) (by decide) h1 h29
  have h6 := step 15 38 6 (by decide) (by decide) h15 h38
  have h13 := step 1 6 13 (by decide) (by decide) h1 h6
  have h10 := step 2 6 10 (by decide) (by decide) h2 h6
  have h7 := step 0 10 7 (by decide) (by decide) h0 h10
  have h9 := step 10 13 9 (by decide) (by decide) h10 h13
  have h14 := step 15 18 14 (by decide) (by decide) h15 h18
  have h27 := step 28 31 27 (by decide) (by decide) h28 h31
  funext i
  obtain ⟨n, hn⟩ := i
  rcases n with _ | n
  · exact h0
  rcases n with _ | n
  · exact h1
  rcases n with _ | n
  · exact h2
  rcases n with _ | n
  · exact h3
  rcases n with _ | n
  · exact h4
  rcases n with _ | n
  · exact h5
  rcases n with _ | n
  · exact h6
  rcases n with _ | n
  · exact h7
  rcases n with _ | n
  · exact h8
  rcases n with _ | n
  · exact h9
  rcases n with _ | n
  · exact h10
  rcases n with _ | n
  · exact h11
  rcases n with _ | n
  · exact h12
  rcases n with _ | n
  · exact h13
  rcases n with _ | n
  · exact h14
  rcases n with _ | n
  · exact h15
  rcases n with _ | n
  · exact h16
  rcases n with _ | n
  · exact h17
  rcases n with _ | n
  · exact h18
  rcases n with _ | n
  · exact h19
  rcases n with _ | n
  · exact h20
  rcases n with _ | n
  · exact h21
  rcases n with _ | n
  · exact h22
  rcases n with _ | n
  · exact h23
  rcases n with _ | n
  · exact h24
  rcases n with _ | n
  · exact h25
  rcases n with _ | n
  · exact h26
  rcases n with _ | n
  · exact h27
  rcases n with _ | n
  · exact h28
  rcases n with _ | n
  · exact h29
  rcases n with _ | n
  · exact h30
  rcases n with _ | n
  · exact h31
  rcases n with _ | n
  · exact h32
  rcases n with _ | n
  · exact h33
  rcases n with _ | n
  · exact h34
  rcases n with _ | n
  · exact h35
  rcases n with _ | n
  · exact h36
  rcases n with _ | n
  · exact h37
  rcases n with _ | n
  · exact h38
  rcases n with _ | n
  · exact h39
  omega

/-- The triangular step in the signed-support theorem, in one ternary coordinate. -/
theorem zeroTriangle : ∀ a b c : Fin 3, (a.val+b.val)%3=0 →
    (b.val+c.val)%3=0 → (c.val+a.val)%3=0 → a=0 ∧ b=0 ∧ c=0 := by decide

end CapFiber

#print axioms CapFiber.fiveDetermine
#print axioms CapFiber.zeroTriangle
