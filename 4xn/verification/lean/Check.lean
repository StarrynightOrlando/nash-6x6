import Std

/- Lean 4.12 executable certificate checker. No solver, FFI, or mathlib.
   Run from the project root with lean --run lean/Check.lean.
   Each signed bracket uses its unordered five-bit mask as its absolute index.
   Positive orientation is the increasing order. -/
def requireOK (b : Bool) (msg : String) : IO Unit := do
  unless b do throw <| IO.userError msg

def vertices (m : Nat) : List Nat :=
  (List.range 11).filter fun i => (m >>> i) % 2 == 1

def bracket (c : Nat) (a : Nat) : Int :=
  let k := ((vertices c).filter (· > a)).length
  let id := Int.ofNat (c + 2^a)
  if k % 2 == 0 then id else -id

def value (s : Array Int) (q : Int) : Int :=
  if q > 0 then s[q.natAbs]! else -s[q.natAbs]!

def parse (l : List String) : IO (List Nat) :=
  l.mapM fun x => match x.toNat? with
    | some k => pure k
    | none => throw (IO.userError "bad integer")

def sides (F : List Nat) : IO (Array Int) := do
  requireOK (F.length ≥ 34 && F.length ≤ 44 && F.eraseDups == F) "bad facets"
  let rows ← F.mapM fun f => do
    requireOK (f < 2048 && (vertices f).length == 4) "bad tetrahedron"
    pure <| ((List.range 11).filter (fun j => (f >>> j) % 2 == 0)).map (bracket f)
  let mut s : Array Int := Array.mkArray 2048 0
  let first := rows.head!.head!
  s := s.set! first.natAbs (if first > 0 then 1 else -1)
  let mut rest := rows
  for _ in [:F.length] do
    if rest.isEmpty then break
    let mut todo := []
    for row in rest do
      let mut a : Int := 0
      for x in row do
        let y := value s x
        if y != 0 then
          requireOK (a == 0 || a == y) "inconsistent initial signs"
          a := y
      if a != 0 then
        for x in row do s := s.set! x.natAbs (if x > 0 then a else -a)
      else todo := row :: todo
    rest := todo.reverse
  requireOK rest.isEmpty "unoriented component"
  return s

def relation (c e : Nat) : IO (Array Int) := do
  requireOK (c < 2048 && e < 2048 && c &&& e == 0 && (vertices c).length == 3) "bad core"
  let [a,b,d,f] := vertices e | throw (IO.userError "bad extras")
  let g := fun (i j : Nat) =>
    let h := bracket (c+2^i) j
    if bracket c i > 0 then h else -h
  return #[g a b, g d f, -(g a d), g b f, g a f, g b d]

def orientedTerms (s g : Array Int) : Array Int :=
  #[0,1,2].map fun i => value s g[2*i]! * value s g[2*i+1]!

def checkTrace (txt : String) (expected : List (List Nat)) : IO Unit := do
  let mut left := expected
  let mut s : Array Int := #[]
  let mut ex : Array Int := #[]
  let mut active := false
  let mut comparing := false
  let mut signs := 0
  let mut counts := 0
  let mut deductions := 0
  let mut products := 0
  for ln in txt.splitOn "\n" do
    if ln.trim.isEmpty then continue
    let tag :: numbers := ln.trim.splitOn " " | throw (IO.userError "empty")
    let a ← parse numbers
    if tag == "F" then
      requireOK (!active && left.contains a) "unknown, duplicated, or unclosed list"
      left := left.erase a
      s ← sides a
      active := true
      comparing := false
      ex := Array.mkArray 2048 0
      continue
    requireOK active "inactive record"
    if tag == "E" then
      requireOK (a.isEmpty && comparing && ex.all (· == 0)) "products did not cancel"
      counts := counts+1
      active := false
      continue
    let c :: e :: more := a | throw (IO.userError "missing masks")
    let g ← relation c e
    let t := orientedTerms s g
    let total := t[0]! + t[1]! + t[2]!
    if tag == "D" then
      requireOK (!comparing && more.isEmpty && total.natAbs == 2) "invalid inference"
      let missing := (List.range 6).filter (fun i => value s g[i]! == 0)
      let [i] := missing | throw (IO.userError "need one unknown")
      let y := (if total > 0 then (-1:Int) else 1) * value s g[i ^^^ 1]!
      let x := g[i]!
      s := s.set! x.natAbs (if x > 0 then y else -y)
      deductions := deductions+1
    else if tag == "Z" then
      requireOK (!comparing && more.isEmpty && total.natAbs == 3) "no contradiction"
      signs := signs+1
      active := false
    else if tag == "P" then
      let [i,j,w] := more | throw (IO.userError "comparison format")
      requireOK (i < 3 && j < 3 && i != j && w > 0) "bad comparison"
      requireOK (t.all (· != 0) && total.natAbs == 1 && t[i]! == -total) "no strict inequality"
      comparing := true
      for h in [:2] do
        let x := g[2*i+h]!.natAbs
        let y := g[2*j+h]!.natAbs
        ex := ex.set! x (ex[x]! + Int.ofNat w)
        ex := ex.set! y (ex[y]! - Int.ofNat w)
      products := products + 1
    else throw (IO.userError "unexpected tag")
  requireOK (!active && left.isEmpty) "incomplete proof"
  IO.println s!"PASS   sign contradictions {signs}, strict-product contradictions {counts}"
  IO.println s!"PASS   forced signs {deductions}, weighted comparisons {products}"

/- Structural checks for the enumeration handoff. The rank-five contradiction
   excludes the whole first side independently of which 34 facets were
   selected. Reading this metadata does not verify the rank-three screen. -/
def parseRow (line : String) : IO (List Nat) := do
  let words := line.trim.splitOn " "
  let [src,id,mask] ← parse (words.take 3) | throw (IO.userError "bad header")
  requireOK ((src == 10 && id < 162004) || (src == 11 && id < 14000)) "bad source"
  let f ← parse ((words.drop 3).take (words.length - 4))
  requireOK (f.length ≥ 34 && f.length ≤ 44) "invalid facet count"
  let chosen := (List.range f.length).filter fun i => (mask >>> i) % 2 == 1
  requireOK (mask < 2^f.length && chosen.length == 34) "invalid selection"
  let sig := words.getLast!
  requireOK (sig.length == 165 && sig.toList.all (fun c => c == '+' || c == '-' || c == '?'))
    "bad sign metadata"
  return f

def mustReject (label expected : String) (action : IO Unit) : IO Unit := do
  let reason ← try
    action
    pure ""
  catch e => pure (toString e)
  requireOK (reason == expected) s!"negative test {label} returned '{reason}'"
  IO.println s!"REJECT {label} ({reason})"

/- Negative controls operate only on in-memory copies. -/
def negativeTests (txt : String) (expected : List (List Nat)) : IO Unit := do
  let lines := ((txt.splitOn "\n").map String.trim).filter (fun x => !x.isEmpty)
  let f :: d :: _ := lines | throw (IO.userError "empty fixture")
  requireOK (f.startsWith "F " && d.startsWith "D ") "unexpected fixture"
  let replay := fun t => checkTrace t expected
  mustReject "truncated trace" "incomplete proof" (replay f)
  mustReject "repeated header" "unknown, duplicated, or unclosed list" (replay (f++"\n"++f))
  mustReject "overlapping masks" "bad core" (replay (f++"\nD 7 15"))
  mustReject "three extras" "bad extras" (replay (f++"\nD 7 56"))
  mustReject "false sign conflict" "no contradiction" (replay (f++"\nZ"++d.drop 1))
  mustReject "duplicate inference" "invalid inference" (replay (f++"\n"++d++"\n"++d))
  let some p := lines.find? (fun x => x.startsWith "P ") | throw (IO.userError "missing P")
  let ["P",c,e,i,j,w] := p.splitOn " " | throw (IO.userError "bad fixture")
  let some weight := w.toNat? | throw (IO.userError "bad weight")
  let before := String.intercalate "\n" (lines.takeWhile (· != p))
  let change := fun z => replay (before++"\n"++z)
  mustReject "zero weight" "bad comparison" (change s!"P {c} {e} {i} {j} 0")
  mustReject "reversed inequality" "no strict inequality" (change s!"P {c} {e} {j} {i} {w}")
  let block := (lines.dropWhile (· != p)).drop 1 |>.takeWhile (· != "E")
  let tailText := String.intercalate "\n" (block ++ ["E"])
  mustReject "changed weight" "products did not cancel"
    (change s!"P {c} {e} {i} {j} {weight+1}\n{tailText}")

def main (args : List String) : IO Unit := do
  requireOK (args.isEmpty || args == ["test"]) "optional flag test"
  let mut expected : List (List Nat) := []
  let mut files := 0
  let mut rows := 0
  for p in ← System.FilePath.readDir "data/screen17" do
    if p.path.extension != some "res" then continue
    files := files+1
    for line in (← IO.FS.readFile p.path).splitOn "\n" do
      if line.trim.isEmpty then continue
      let f ← parseRow line
      unless expected.contains f do expected := f :: expected
      rows := rows+1
  requireOK (files == 42 && rows == 461 && expected.length == 187) "input count mismatch"
  IO.println s!"INPUT  {files} outputs, {rows} records, {expected.length} distinct ordered facet lists"
  let txt ← IO.FS.readFile "lean/trace.txt"
  checkTrace txt expected
  if args == ["test"] then negativeTests txt expected

