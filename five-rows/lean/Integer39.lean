import Std
/- All assertions below are evaluated by Lean's ordinary kernel reduction.
   This checks the finite integer certificates. The mixed-strategy argument
   for transferring them to the real game is given in the accompanying note. -/
namespace FiveRows
set_option maxHeartbeats 4000000
set_option maxRecDepth 8192

abbrev Mat := List (List Nat)
abbrev Play := List Nat × List Nat

def A : Mat := [[0,1,3,6,5,8],[8,0,0,8,0,0],[6,8,1,7,4,1],[3,3,7,0,8,4],[4,2,4,5,7,5]]
def B : Mat := [[0,8,6,5,1,10],[2,0,3,9,8,7],[7,8,6,1,2,0],[0,4,9,8,5,1],[10,7,0,6,8,9]]
def plays : List Play := [
  ([1,0,0,0,0], [0,0,0,0,0,1]),
  ([0,1,0,0,0], [0,0,0,1,0,0]),
  ([0,0,1,0,0], [0,1,0,0,0,0]),
  ([0,0,0,1,0], [0,0,1,0,0,0]),
  ([2,5,0,0,0], [0,0,0,4,0,1]),
  ([4,0,1,0,0], [0,1,0,0,0,1]),
  ([2,0,0,1,0], [0,0,1,0,0,1]),
  ([1,0,0,0,10], [3,0,0,0,0,4]),
  ([0,1,2,0,0], [4,1,0,0,0,0]),
  ([0,5,6,0,0], [2,0,0,0,1,0]),
  ([0,1,1,0,0], [0,0,0,4,1,0]),
  ([0,1,0,0,5], [5,0,0,0,0,4]),
  ([0,0,5,2,0], [0,6,5,0,0,0]),
  ([0,0,0,2,5], [1,0,0,0,1,0]),
  ([0,0,0,6,1], [0,0,5,3,0,0]),
  ([0,0,0,2,3], [0,0,0,1,5,0]),
  ([3,8,9,0,0], [0,1,15,23,0,0]),
  ([23,38,39,0,0], [0,2,0,21,0,5]),
  ([1,21,25,0,0], [0,0,3,7,1,0]),
  ([23,0,2,10,0], [0,18,7,0,0,16]),
  ([1,0,1,0,3], [7,5,0,0,0,11]),
  ([3,0,0,19,49], [1,0,0,0,7,6]),
  ([13,0,0,11,4], [0,0,7,4,0,1]),
  ([5,0,0,22,43], [0,0,0,1,14,9]),
  ([0,13,22,1,0], [53,9,34,0,0,0]),
  ([0,40,49,1,0], [20,0,4,0,9,0]),
  ([0,9,4,0,17], [13,0,0,0,6,2]),
  ([0,0,7,17,25], [9,1,0,0,8,0]),
  ([0,0,23,47,27], [0,9,32,21,0,0]),
  ([0,0,5,13,17], [0,13,0,9,32,0]),
  ([43,381,469,0,17], [7,6,118,152,0,0]),
  ([88,286,309,0,147], [51,10,0,37,0,59]),
  ([4,68,82,0,1], [1,0,13,23,3,0]),
  ([29,103,107,0,56], [12,0,0,29,10,13]),
  ([57,0,47,220,461], [16,43,0,0,26,53]),
  ([271,0,3,230,86], [0,17,36,23,0,10]),
  ([15,0,10,56,109], [0,19,0,4,18,17]),
  ([0,130,187,43,33], [83,13,120,58,0,0]),
  ([0,16,22,4,3], [29,0,7,1,13,0])
]

def transpose (n : Nat) (m : Mat) : Mat :=
  (List.range n).map fun j => m.map fun x => x[j]!

def dot (x y : List Nat) : Nat :=
  (List.zipWith Nat.mul x y).foldl Nat.add 0

def supp (x : List Nat) : List Nat :=
  (List.range x.length).filter (fun k => x[k]! != 0)

def br (p : List Nat) : List Nat :=
  let v := p.foldl Nat.max 0
  (List.range p.length).filter (fun k => p[k]! == v)

def isBest (z : Play) : Bool :=
  z.1.length == 5 && z.2.length == 6 &&
  z.1.foldl Nat.add 0 > 0 && z.2.foldl Nat.add 0 > 0 &&
  supp z.1 == br (A.map (dot z.2)) &&
  supp z.2 == br ((transpose 6 B).map (dot z.1))

def supports : List Play := plays.map (fun z => (supp z.1, supp z.2))

theorem equilibriumChecks : plays.length = 39 ∧ plays.all isBest = true := by decide
theorem distinctChecks : supports.Nodup := by decide

def subsets : Nat → List Nat → List (List Nat)
  | 0, _ => [[]]
  | _+1, [] => []
  | k+1, i :: is => ((subsets k is).map (i :: ·)) ++ subsets (k+1) is

def submatrix (M : Mat) (rs cs : List Nat) : List (List Int) :=
  rs.tail.map fun i => cs.map fun j => (Int.ofNat M[i]![j]! - Int.ofNat M[rs.head!]![j]!)

def determinant : Nat → List (List Int) → Int
  | 0, _ => 1
  | n+1, rows =>
    ((List.range (n+1)).map fun j =>
     let x := rows.head![j]!
     (if j%2==0 then x else -x) * determinant n (rows.tail.map (·.eraseIdx j))
    ).foldl Int.add 0

def allMinors (M : Mat) (k : Nat) : List Int :=
  let columns := subsets k (List.range M.head!.length)
  (subsets (k+1) (List.range M.length)).bind fun rs =>
    columns.map fun cs => determinant k (submatrix M rs cs)

def nonzero (M : Mat) (k count : Nat) : Bool :=
  let a := allMinors M k
  a.length == count && a.all (fun x => x != 0)

def BT := transpose 6 B

theorem a1 : nonzero A 1 60 := by decide
theorem a2 : nonzero A 2 150 := by decide
theorem a3 : nonzero A 3 100 := by decide
theorem a4 : nonzero A 4 15 := by decide
theorem b1 : nonzero BT 1 75 := by decide
theorem b2 : nonzero BT 2 200 := by decide
theorem b3 : nonzero BT 3 150 := by decide
theorem b4 : nonzero BT 4 30 := by decide
theorem b5 : nonzero BT 5 1 := by decide

#print axioms equilibriumChecks
#print axioms distinctChecks
#print axioms a1
#print axioms a2
#print axioms a3
#print axioms a4
#print axioms b1
#print axioms b2
#print axioms b3
#print axioms b4
#print axioms b5
end FiveRows
