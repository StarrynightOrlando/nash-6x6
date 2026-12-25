import Std

/- Kernel-checked implications. The geometric inputs below are hypotheses.
   U denotes the unrestricted facet count. T is TWICE the bound for N. -/
namespace NashFour

theorem thresholdResidue (m : Int) :
    (m*(m-4))%4 = if m%2=1 then 1 else 0 := by
  rw [Int.mul_emod]
  have h : m%4=0 ∨ m%4=1 ∨ m%4=2 ∨ m%4=3 := by omega
  have e : (m-4)%4 = m%4 := by omega
  rw [e]
  rcases h with a|a|a|a <;> rw [a] <;> split <;> omega

theorem deletionArithmetic (m U T N s u p d : Int)
    (identity : 2*U = T + m) (count : N + s + u = U)
    (hu : 0 ≤ u) (hdeg : d ≥ m - 1 - s)
    (cost : 2*m-p ≤ 4*u+3*s) (rest : p ≤ 3*s)
    (noTwins : d ≥ 7 → p ≥ s+6 → p ≤ s)
    (size : (m ≥ 13 ∧ m%2 = 1 ∧ T%4 = 1) ∨ (m ≥ 8 ∧ T%4 = 0))
    (even : N%2 = 0) : 2*N ≤ T := by
  omega

theorem sixLabels (N s u : Int) (count : N+s+u=9) (parity : N%2=0)
    (nn : u ≥ 0) (cost : 12 ≤ 4*u + 8*s) : N ≤ 6 := by
  omega

theorem twoAssignments (d B b : Int) (groups : B=d-2) (occupied : b ≤ 2)
    (capacityOfRest : 2*d-4-b ≤ 2*(B-1)) : b=2 := by
  omega

theorem candidateExists (p s candidates failures : Int)
    (hp : s+6 ≤ p) (left : p-5 ≤ candidates) (bad : failures ≤ s) :
    failures < candidates := by omega

/- Pure sign rules. A product has sign +1 or -1. A vanishing sum of
   three nonzero real terms must have both signs. -/
theorem thirdSign (a b c : Int)
    (hb : b=1 ∨ b= -1) (hc : c=1 ∨ c= -1)
    (same : a=b) (mixed : ¬(a=b ∧ b=c)) : c= -a := by omega

/- The product argument needs only strict order preserved by multiplication
   by a positive factor. Here the carrier consists of positive quantities. -/
structure PositiveSystem (α : Type) where
  one : α
  mul : α → α → α
  lt : α → α → Prop
  assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z)
  comm : ∀ x y, mul x y = mul y x
  trans : ∀ {x y z}, lt x y → lt y z → lt x z
  irrefl : ∀ x, ¬ lt x x
  mono : ∀ {x y}, lt x y → ∀ z, lt (mul x z) (mul y z)

variable {α : Type} (P : PositiveSystem α)

def total : List α → α
  | [] => P.one
  | a::as => P.mul a (total as)

theorem sameProduct {a b : List α} (h : a.Perm b) : total P a = total P b := by
  induction h with
  | nil => rfl
  | cons x _ ih => simp only [total, ih]
  | swap x y t =>
    simp only [total]
    rw [← P.assoc, P.comm y x, P.assoc]
  | trans _ _ ih₁ ih₂ => exact ih₁.trans ih₂

def flat : List (α × α) → List α
  | [] => []
  | (a,b)::t => a::b::flat t

inductive Stronger : List (α × α) → List (α × α) → Prop where
  | single {a b c d} (h : P.lt (P.mul a b) (P.mul c d)) : Stronger [(a,b)] [(c,d)]
  | step {a b c d u v} (h : P.lt (P.mul a b) (P.mul c d))
      (tail : Stronger u v) : Stronger ((a,b)::u) ((c,d)::v)

theorem strongerTotal {u v} (h : Stronger P u v) :
    P.lt (total P (flat u)) (total P (flat v)) := by
  induction h with
  | single h =>
    simp only [flat, total, ← P.assoc]
    exact P.mono h P.one
  | @step a b c d u v h _ ih =>
    simp only [flat, total, ← P.assoc]
    apply P.trans (P.mono h (total P (flat u)))
    rw [P.comm (P.mul c d), P.comm (P.mul c d)]
    exact P.mono ih _

theorem noStrictProductCycle {u v} (h : Stronger P u v)
    (cancel : (flat u).Perm (flat v)) : False := by
  have z := strongerTotal P h
  rw [sameProduct P cancel] at z
  exact P.irrefl _ z

#print axioms deletionArithmetic
#print axioms noStrictProductCycle
end NashFour


