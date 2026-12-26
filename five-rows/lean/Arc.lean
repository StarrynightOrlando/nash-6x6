import FlagSeven
/- Signs for every translated coefficient matrix in the seven-label family.
   Higher powers go first for a sparse expansion. This accounts for the
   factor (-1)^(r*(r-1)/2) in the paper. -/
namespace Seven
set_option maxHeartbeats 15000000
set_option maxRecDepth 8192

def w6 : Mat := [[-1,512,-262144,134217728,-68719476736,35184372088832],[0,1,-1024,786432,-536870912,343597383680],[0,0,-1,1536,-1572864,1342177280],[0,0,0,1,-2048,2621440],[0,0,0,0,-1,2560],[0,0,0,0,0,1]]
def w4 : Mat := [[-1,512,-262144,134217728],[0,1,-1024,786432],[0,0,-1,1536],[0,0,0,1]]

def binom : Nat → Nat → Nat
 | _, 0 => 1
 | 0, _+1 => 0
 | a+1,b+1 => binom a b + binom a (b+1)

def translateTable (d : Nat) : Mat :=
  (List.range d).map fun i => (List.range d).map fun j =>
    pm (j+1) * (Int.ofNat (binom j i)) * ((512 : Int) ^ (j-i))

theorem coeff6 : translateTable 6 = w6 := by decide
theorem coeff4 : translateTable 4 = w4 := by decide

def testMixed (d : Nat) (m w : Mat) (v : List Int) (a : Nat) (h : List Nat) : Bool :=
  let r := d-a
  let z := pm (a*r) * v[mask h]!
  let fixed := h.map (fun x => m[x]!)
  (sets r (List.range d)).all fun p =>
    let rows := (p.reverse.map fun x => w[x]!) ++ fixed
    z * (det d rows) > 0

def checkK (a i count : Nat) : Bool :=
  let hs := ((sets a pts).drop i).take count
  hs.length == count && hs.all (testMixed 6 K w6 kd a)

def checkG (a i count : Nat) : Bool :=
  let hs := ((sets a pts).drop i).take count
  hs.length == count && hs.all (testMixed 4 G w4 gd a)

#print axioms coeff6
#print axioms coeff4
end Seven
