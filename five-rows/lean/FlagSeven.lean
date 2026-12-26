import Std
/- Seven fixed labels. Kernel-checked exact prefix determinant and
   old-label enumeration checks, independent of any search procedure.
   See proofs/strong.md for the real-algebra and word-count arguments. -/
namespace Seven
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

abbrev Mat := List (List Int)
def K : Mat := [[-4,1,-4,3,0,2],[1,1,0,2,0,0],[1,3,-3,0,0,0],[1,4,3,-1,0,-1],[-1,4,0,-1,-3,0],[-3,3,-2,1,1,0],[-1,5,-3,0,-5,0]]
def G : Mat := [[4,-1,1,-2],[1,1,-2,1],[-1,2,4,3],[-1,-6,1,-6],[2,0,3,1],[-2,2,1,-1],[-5,-2,1,0]]

-- Mask-indexed certificates. Zeros beyond the rank are padding.
def kd : List Int := [1,-4,1,-5,1,-13,2,7,1,-17,3,-27,1,-94,15,-240,-1,-15,5,-20,7,-73,15,-198,8,13,-15,78,-45,156,90,720,-3,-9,6,-14,12,-49,14,-133,15,1,-24,33,-83,106,195,-240,9,-6,-10,-16,-41,1,111,-597,11,-13,-51,177,-87,474,675,-753,-1,-19,6,-9,8,-50,12,-136,9,72,-27,216,-54,112,120,1200,-1,49,-15,134,-18,4,48,582,-27,104,42,258,-36,-444,-90,-402,-12,37,-6,101,16,2,-44,801,-63,80,159,-381,38,-642,-1095,1389,-29,1,79,-357,2,-15,-471,942,61,-279,-264,171,357,-729,-471,0]
def gd : List Int := [1,4,1,5,-1,7,3,37,-1,-25,-5,-50,8,115,7,57,2,2,-2,17,-4,9,25,45,12,-65,-37,-87,76,126,-30,0,-2,6,4,21,2,-15,-17,-149,-14,-45,19,169,-50,-440,-2,0,4,-12,-22,-94,6,-18,-80,0,58,298,92,0,-236,0,0,0,-5,-13,3,-18,12,71,-33,59,-28,-40,48,-52,-116,74,62,0,-4,37,-3,49,-56,-72,80,0,92,2,-122,0,176,0,0,0,14,33,-27,-39,46,262,-160,0,28,-182,182,0,-476,0,0,0,50,170,-80,0,-160,0,0,0,420,0,0,0,0,0,0,0]

def pts := List.range 7

def sets : Nat → List Nat → List (List Nat)
  | 0, _ => [[]]
  | _+1, [] => []
  | k+1, i :: is => ((sets k is).map (i :: ·)) ++ sets (k+1) is

def mask (s : List Nat) : Nat := (s.map (fun x => 2^x)).foldl Nat.add 0

def det : Nat → List (List Int) → Int
  | 0, _ => 1
  | n+1, m =>
    ((List.range (n+1)).map fun j =>
     let x := m.head![j]!
     if x == 0 then 0 else
        (if j%2==0 then x else -x) * det n (m.tail.map (·.eraseIdx j))
    ).foldl Int.add 0

def check (x : Mat) (v : List Int) (a len : Nat) : Bool :=
  let ss := sets a pts
  ss.length == len && ss.all fun s =>
    let k := v[mask s]!
    k != 0 && det a (s.map fun i => x[i]!.take a) == k

theorem k0 : check K kd 0 1 := by decide
theorem k1 : check K kd 1 7 := by decide
theorem k2 : check K kd 2 21 := by decide
theorem k3 : check K kd 3 35 := by decide
theorem k4 : check K kd 4 35 := by decide
theorem k5 : check K kd 5 21 := by decide
theorem k6 : check K kd 6 7 := by decide

theorem g0 : check G gd 0 1 := by decide
theorem g1 : check G gd 1 7 := by decide
theorem g2 : check G gd 2 21 := by decide
theorem g3 : check G gd 3 35 := by decide
theorem g4 : check G gd 4 35 := by decide

def pm (n : Nat) : Int := if n%2==0 then 1 else -1

def common (x : List Int) : Int :=
  if x.all (· > 0) then 1 else if x.all (· < 0) then -1 else 0

def left (s : List Nat) : Int :=
  let w := mask s
  common ((pts.filter (fun j => !(s.contains j))).map fun j =>
    pm ((s.filter (· > j)).length) * kd[w + 2^j]! * kd[w]!)

def right (s : List Nat) : Int :=
  if s.isEmpty then 0 else
  let a := s.length
  let w := mask s
  let pol := if a==5 then 1 else pm a * gd[w]!
  let z := common ((List.range a).map fun i =>
    pm i * gd[w - 2^s[i]!]! * pol)
  if z != 0 && a == 5 then 2 else z

def group (a : Nat) (e g : Int) : List (List Nat) :=
  (sets a pts).filter (fun s => left s == e && right s == g)

def table (a : Nat) : List (List (List Nat)) :=
  [group a 1 1, group a 1 (-1), group a (-1) 1, group a (-1) (-1)]

theorem noEmpty : left [] = 0 := by decide
theorem one : table 1 = [[], [[0],[1]], [], []] := by decide
theorem two : table 2 = [[], [[0,2],[1,2]], [[0,3],[1,3]], []] := by decide
theorem three : table 3 =
  [[], [[0,2,6],[0,3,5],[0,5,6],[1,2,3],[2,3,4],[2,4,6],[3,4,5],[4,5,6]], [], []] := by decide
theorem four : table 4 =
  [[], [[0,1,2,6],[0,1,4,6],[1,2,3,6],[1,3,4,6]], [[0,1,3,5],[1,2,3,5]], []] := by decide
theorem five : (group 5 1 2, group 5 (-1) 2) =
  ([[0,1,2,5,6],[0,1,4,5,6],[1,2,3,5,6],[1,3,4,5,6]], []) := by decide

theorem sumOfCases (t : Int) :
    2*(2*(t*t) - 6*t + 5) + 4*(2*t-3) + 8*(2*t-1) + 6 + 4 - 1
    = (2+2*t)*(2+2*t) + 2*(2+2*t) - 9 := by
  have sq : (2*t)*(2*t) = 4*(t*t) := by
    calc
      (2*t)*(2*t) = 2*(t*(2*t)) := Int.mul_assoc _ _ _
      _ = 2*(t*(t*2)) := by rw [Int.mul_comm 2 t]
      _ = 2*((t*t)*2) := by rw [Int.mul_assoc t t 2]
      _ = 4*(t*t) := by omega
  rw [Int.add_mul, Int.mul_add (2*t), sq]
  omega

#print axioms k0
#print axioms k1
#print axioms k2
#print axioms k3
#print axioms k4
#print axioms k5
#print axioms k6
#print axioms g0
#print axioms g1
#print axioms g2
#print axioms g3
#print axioms g4
#print axioms noEmpty
#print axioms one
#print axioms two
#print axioms three
#print axioms four
#print axioms five
#print axioms sumOfCases
end Seven
