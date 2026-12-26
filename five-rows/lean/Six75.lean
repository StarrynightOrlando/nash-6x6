import Std
/- All assertions below are evaluated by Lean's ordinary kernel reduction.
   This checks the finite integer certificates. The mixed-strategy argument
   for transferring them to the real game is given in the accompanying note. -/
namespace SixRows
set_option maxHeartbeats 16000000
set_option maxRecDepth 8192

abbrev Mat := List (List Nat)
abbrev Play := List Nat × List Nat

def A : Mat := [[32340,22176,31185,23760,30492,24640],[31680,23100,30800,24255,30240,24948],[34650,18480,32340,22176,31185,23760],[33264,20790,31680,23100,30800,24255],[41580,0,34650,18480,32340,22176],[36960,13860,33264,20790,31680,23100]]
def B : Mat := [[32340,31680,31185,30800,30492,30240],[22176,23100,23760,24255,24640,24948],[34650,33264,32340,31680,31185,30800],[18480,20790,22176,23100,23760,24255],[41580,36960,34650,33264,32340,31680],[0,13860,18480,20790,22176,23100]]
def plays : List Play := [
  ([0,1,0,0,0,0], [0,0,0,0,0,1]),
  ([0,0,0,0,1,0], [1,0,0,0,0,0]),
  ([7,5,0,0,0,0], [7,5,0,0,0,0]),
  ([4,3,0,0,0,0], [0,5,12,0,0,0]),
  ([9,7,0,0,0,0], [0,0,9,7,0,0]),
  ([5,4,0,0,0,0], [0,0,0,28,55,0]),
  ([11,9,0,0,0,0], [0,0,0,0,11,9]),
  ([7,0,0,2,0,0], [3,2,0,0,0,0]),
  ([14,0,0,5,0,0], [0,5,14,0,0,0]),
  ([12,0,0,5,0,0], [0,0,4,3,0,0]),
  ([15,0,0,7,0,0], [0,0,0,7,15,0]),
  ([55,0,0,28,0,0], [0,0,0,0,5,4]),
  ([0,25,0,0,7,0], [7,0,0,0,0,25]),
  ([0,0,5,3,0,0], [5,3,0,0,0,0]),
  ([0,0,3,2,0,0], [0,2,7,0,0,0]),
  ([0,0,7,5,0,0], [0,0,7,5,0,0]),
  ([0,0,4,3,0,0], [0,0,0,5,12,0]),
  ([0,0,9,7,0,0], [0,0,0,0,9,7]),
  ([0,0,10,0,0,1], [2,1,0,0,0,0]),
  ([0,0,5,0,0,1], [0,1,5,0,0,0]),
  ([0,0,7,0,0,2], [0,0,3,2,0,0]),
  ([0,0,14,0,0,5], [0,0,0,5,14,0]),
  ([0,0,12,0,0,5], [0,0,0,0,4,3]),
  ([0,0,0,0,3,1], [3,1,0,0,0,0]),
  ([0,0,0,0,2,1], [0,1,10,0,0,0]),
  ([0,0,0,0,5,3], [0,0,5,3,0,0]),
  ([0,0,0,0,3,2], [0,0,0,2,7,0]),
  ([0,0,0,0,7,5], [0,0,0,0,7,5]),
  ([162,140,0,0,5,0], [7,0,24,28,0,0]),
  ([27,24,0,0,1,0], [21,0,0,56,55,0]),
  ([165,150,0,0,7,0], [7,0,0,0,165,150]),
  ([18,0,0,15,5,0], [15,0,56,63,0,0]),
  ([15,0,0,14,5,0], [5,0,0,14,15,0]),
  ([55,0,0,56,21,0], [1,0,0,0,27,24]),
  ([0,25,30,8,0,0], [70,27,0,0,0,70]),
  ([0,21,27,8,0,0], [0,3,63,0,0,70]),
  ([0,140,189,60,0,0], [0,0,189,60,0,140]),
  ([0,75,60,0,0,1], [28,9,0,0,0,35]),
  ([0,35,30,0,0,1], [0,1,30,0,0,35]),
  ([0,70,63,0,0,3], [0,0,27,8,0,21]),
  ([0,25,0,0,14,3], [14,3,0,0,0,25]),
  ([0,35,0,0,28,9], [0,1,60,0,0,75]),
  ([0,70,0,0,70,27], [0,0,30,8,0,25]),
  ([0,0,42,45,10,0], [10,0,42,45,0,0]),
  ([0,0,56,63,15,0], [5,0,0,15,18,0]),
  ([0,0,24,28,7,0], [5,0,0,0,162,140]),
  ([42,70,35,5,0,0], [35,5,42,70,0,0]),
  ([315,540,280,42,0,0], [105,18,0,140,66,0]),
  ([385,675,360,56,0,0], [35,9,0,0,198,210]),
  ([308,567,324,56,0,0], [0,1,84,0,132,210]),
  ([165,315,189,35,0,0], [0,0,189,35,165,315]),
  ([756,1050,350,0,0,1], [126,15,180,280,0,0]),
  ([567,810,280,0,0,1], [189,27,0,280,154,0]),
  ([462,675,240,0,0,1], [42,9,0,0,308,315]),
  ([616,945,360,0,0,3], [0,3,360,0,616,945]),
  ([132,210,84,0,0,1], [0,0,324,56,308,567]),
  ([378,350,0,0,25,3], [63,5,120,168,0,0]),
  ([189,180,0,0,15,2], [63,6,0,112,77,0]),
  ([77,75,0,0,7,1], [7,1,0,0,77,75]),
  ([308,315,0,0,42,9], [0,1,240,0,462,675]),
  ([198,210,0,0,35,9], [0,0,360,56,385,675]),
  ([42,0,0,50,25,2], [135,10,280,378,0,0]),
  ([63,0,0,84,45,4], [45,4,0,84,63,0]),
  ([77,0,0,112,63,6], [15,2,0,0,189,180]),
  ([154,0,0,280,189,27], [0,1,280,0,567,810]),
  ([66,0,0,140,105,18], [0,0,280,42,315,540]),
  ([0,350,567,270,35,0], [35,0,567,270,0,350]),
  ([0,0,35,45,15,1], [15,1,35,45,0,0]),
  ([0,0,280,378,135,10], [25,2,0,50,42,0]),
  ([0,0,120,168,63,5], [25,3,0,0,378,350]),
  ([0,0,180,280,126,15], [0,1,350,0,756,1050]),
  ([0,0,42,70,35,5], [0,0,35,5,42,70]),
  ([990,2100,1512,420,35,0], [35,0,1512,420,990,2100]),
  ([0,350,630,360,70,3], [70,3,630,360,0,350]),
  ([462,1050,840,280,35,1], [35,1,840,280,462,1050])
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
  z.1.length == 6 && z.2.length == 6 &&
  z.1.foldl Nat.add 0 > 0 && z.2.foldl Nat.add 0 > 0 &&
  supp z.1 == br (A.map (dot z.2)) &&
  supp z.2 == br ((transpose 6 B).map (dot z.1))

def supports : List Play := plays.map (fun z => (supp z.1, supp z.2))

theorem equilibriumChecks : plays.length = 75 ∧ plays.all isBest = true := by decide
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

theorem a1 : nonzero A 1 90 := by decide
theorem a2 : nonzero A 2 300 := by decide
theorem a3 : nonzero A 3 300 := by decide
theorem a4 : nonzero A 4 90 := by decide
theorem a5 : nonzero A 5 6 := by decide
theorem b1 : nonzero BT 1 90 := by decide
theorem b2 : nonzero BT 2 300 := by decide
theorem b3 : nonzero BT 3 300 := by decide
theorem b4 : nonzero BT 4 90 := by decide
theorem b5 : nonzero BT 5 6 := by decide

#print axioms equilibriumChecks
#print axioms distinctChecks
#print axioms a1
#print axioms a2
#print axioms a3
#print axioms a4
#print axioms a5
#print axioms b1
#print axioms b2
#print axioms b3
#print axioms b4
#print axioms b5
end SixRows
