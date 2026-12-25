import Std

/- Local-to-global counting in the abstract bipyramid model, Lean 4.12.
   The model takes the existence of the bipyramids, compatibility of their
   sections, and the bound of three restorers as hypotheses. -/
namespace NashFour.Links

variable {V : Type}

theorem countSubset {a b : List V} (nd : a.Nodup) (h : a ⊆ b) :
    a.length ≤ b.length := by
  letI : DecidableEq V := Classical.typeDecidableEq V
  induction a generalizing b with
  | nil => simp
  | cons v t ih =>
    obtain ⟨hv, ht⟩ := List.nodup_cons.mp nd
    obtain ⟨vb, tb⟩ := List.cons_subset.mp h
    have sub : t ⊆ b.erase v := by
      intro x hx
      have ne : x ≠ v := by
        intro e
        exact hv (e ▸ hx)
      exact (List.mem_erase_of_ne ne).mpr (tb hx)
    have le := ih ht sub
    rw [List.length_erase_of_mem vb] at le
    have pos : b.length > 0 := by
      cases b with
      | nil => exact False.elim (List.not_mem_nil _ vb)
      | cons => simp
    simp only [List.length_cons]
    omega

structure Cycle (V : Type) where
  nodes : List V
  distinct : nodes.Nodup
  edge : V → V → Prop
  sym : ∀ {a b}, edge a b → edge b a
  valid : ∀ {a b}, edge a b → a ∈ nodes
  degree : ∀ {a}, a ∈ nodes → ∃ x y, x ≠ y ∧ ∀ z, edge a z ↔ z=x ∨ z=y
  connected : ∀ (P : V → Prop), (∀ a b, P a → edge a b → P b) →
      ∀ {a b}, a ∈ nodes → P a → b ∈ nodes → P b

variable (C : Cycle V)

theorem onlyTwo {a b c z : V} (ab : C.edge a b) (ac : C.edge a c)
    (bc : b ≠ c) (az : C.edge a z) : z=b ∨ z=c := by
  obtain ⟨x,y,_,deg⟩ := C.degree (C.valid ab)
  rcases (deg b).mp ab with bx | by'
  · rcases (deg c).mp ac with cx | cy
    · exact False.elim (bc (bx.trans cx.symm))
    · rw [bx,cy]
      exact (deg z).mp az
  · rcases (deg c).mp ac with cx | cy
    · rw [by',cx,or_comm]
      exact (deg z).mp az
    · exact False.elim (bc (by'.trans cy.symm))

/-- Two distinct vertices with the same two distinct neighbours fill a
    component. Connectedness then forces at most four vertices in total. -/
theorem sharedNeighbors {j k x y : V} (jk : j ≠ k) (xy : x ≠ y)
    (jx : C.edge j x) (jy : C.edge j y) (kx : C.edge k x) (ky : C.edge k y) :
    C.nodes.length ≤ 4 := by
  let P := fun v => v=j ∨ v=k ∨ v=x ∨ v=y
  have closed : ∀ a b, P a → C.edge a b → P b := by
    intro a b h e
    rcases h with rfl | rfl | rfl | rfl
    · exact Or.inr (Or.inr (onlyTwo C jx jy xy e))
    · exact Or.inr (Or.inr (onlyTwo C kx ky xy e))
    · exact (onlyTwo C (C.sym jx) (C.sym kx) jk e).imp_right Or.inl
    · exact (onlyTwo C (C.sym jy) (C.sym ky) jk e).imp_right Or.inl
  have sub : C.nodes ⊆ [j,k,x,y] := by
    intro v hv
    have p := C.connected P closed (C.valid jx) (Or.inl rfl) hv
    simpa only [List.mem_cons, List.not_mem_nil, or_false, P] using p
  exact countSubset C.distinct sub

structure Bipyramid (V : Type) where
  ring : Cycle V
  poles : V × V
  neq : poles.1 ≠ poles.2
  disjoint : ∀ a, a=poles.1 ∨ a=poles.2 → a ∉ ring.nodes

namespace Bipyramid
variable (B : Bipyramid V)

def pole (v : V) : Prop := v=B.poles.1 ∨ v=B.poles.2

/-- Vertices and edges in the link of v in B. -/
def has (v a : V) : Prop :=
  (B.pole v ∧ a ∈ B.ring.nodes) ∨
  (v ∈ B.ring.nodes ∧ (B.pole a ∨ B.ring.edge v a))

def joins (v a b : V) : Prop :=
  (B.pole v ∧ B.ring.edge a b) ∨
  (v ∈ B.ring.nodes ∧ ((B.pole a ∧ B.ring.edge v b) ∨
    (B.ring.edge v a ∧ B.pole b)))

theorem four {v : V} (off : ¬ B.pole v) :
    ∃ u w, ∀ a, B.has v a → a ∈ [B.poles.1,B.poles.2,u,w] := by
  letI : DecidableEq V := Classical.typeDecidableEq V
  by_cases onRing : v ∈ B.ring.nodes
  · obtain ⟨u,w,_,pairs⟩ := B.ring.degree onRing
    refine ⟨u,w,?_⟩
    intro a h
    simp only [List.mem_cons, List.not_mem_nil, or_false]
    rcases h with ⟨p,_⟩ | ⟨_,h'⟩
    · exact False.elim (off p)
    rcases h' with (p|q) | e
    · exact Or.inl p
    · exact Or.inr (Or.inl q)
    · exact Or.inr (Or.inr ((pairs a).mp e))
  · refine ⟨v,v,?_⟩
    intro a h
    rcases h with ⟨p,_⟩ | ⟨q,_⟩
    · exact False.elim (off p)
    · exact False.elim (onRing q)

theorem notJoined {v x y : V} (off : ¬B.pole v)
    (px : B.pole x) (py : B.pole y) : ¬ B.joins v x y := by
  intro e
  rcases e with ⟨p,_⟩ | ⟨_,⟨_,vy⟩ | ⟨vx,_⟩⟩
  · exact off p
  · exact B.disjoint y py (B.ring.valid (B.ring.sym vy))
  · exact B.disjoint x px (B.ring.valid (B.ring.sym vx))
end Bipyramid

/-- The common edge link has the same labeled vertices and edges on both sides. -/
structure Common (A B : Bipyramid V) (i j : V) : Prop where
  verts : ∀ a, A.has j a ↔ B.has i a
  edges : ∀ a b, A.joins j a b ↔ B.joins i a b

theorem compareSections {A B : Bipyramid V} {i j : V}
    (common : Common A B i j) (large : 5 ≤ A.ring.nodes.length)
    (off : ¬B.pole i) (onRing : i ∈ B.ring.nodes)
    (different : A.poles ≠ B.poles)
    (reverse : A.poles ≠ (B.poles.2,B.poles.1)) :
    A.ring.edge j B.poles.1 ∧ A.ring.edge j B.poles.2 := by
  have notApex : ¬ A.pole j := by
    intro aj
    obtain ⟨u,w,bound⟩ := B.four off
    have sub : A.ring.nodes ⊆ [B.poles.1,B.poles.2,u,w] := by
      intro x hx
      exact bound x ((common.verts x).mp (Or.inl ⟨aj,hx⟩))
    have le := countSubset A.ring.distinct sub
    simp only [List.length_cons,List.length_nil] at le
    omega
  have px : B.pole B.poles.1 := Or.inl rfl
  have py : B.pole B.poles.2 := Or.inr rfl
  have ha (z : V) (pz : B.pole z) :
      j ∈ A.ring.nodes ∧ (A.pole z ∨ A.ring.edge j z) := by
    have h := (common.verts z).mpr (Or.inr ⟨onRing,Or.inl pz⟩)
    exact h.resolve_left (fun p => notApex p.1)
  obtain ⟨jr,hx⟩ := ha _ px
  obtain ⟨_,hy⟩ := ha _ py
  have opposite : ¬ A.joins j B.poles.1 B.poles.2 :=
    fun e => B.notJoined off px py ((common.edges _ _).mp e)
  rcases hx with hxp | ex <;> rcases hy with hyp | ey
  · rcases hxp with x1|x2 <;> rcases hyp with y1|y2
    · exact False.elim (B.neq (x1.trans y1.symm))
    · exact False.elim (different (Prod.ext x1.symm y2.symm))
    · exact False.elim (reverse (Prod.ext y1.symm x2.symm))
    · exact False.elim (B.neq (x2.trans y2.symm))
  · exact False.elim (opposite (Or.inr ⟨jr,Or.inl ⟨hxp,ey⟩⟩))
  · exact False.elim (opposite (Or.inr ⟨jr,Or.inr ⟨ex,hyp⟩⟩))
  · exact ⟨ex,ey⟩


/-- Pigeonhole principle with the domain given by a duplicate-free list. -/
theorem collision {W : Type} (h : List V) (e : List W) (f : V → W)
    (nd : h.Nodup) (goes : ∀ v ∈ h, f v ∈ e) (large : e.length < h.length) :
    ∃ j ∈ h, ∃ k ∈ h, j ≠ k ∧ f j = f k := by
  induction h generalizing e with
  | nil => simp at large
  | cons j t ih =>
    letI : DecidableEq W := Classical.typeDecidableEq W
    obtain ⟨jn,tn⟩ := List.nodup_cons.mp nd
    by_cases existsOther : ∃ k ∈ t, f j = f k
    · obtain ⟨k,km,same⟩ := existsOther
      exact ⟨j,by simp,k,List.mem_cons_of_mem _ km,fun eq => jn (eq.symm ▸ km),same⟩
    · have tail : ∀ v ∈ t, f v ∈ e.erase (f j) := by
        intro v hv
        have ne : f v ≠ f j := fun same => existsOther ⟨v,hv,same.symm⟩
        exact (List.mem_erase_of_ne ne).mpr (goes v (List.mem_cons_of_mem _ hv))
      have mem := goes j (by simp)
      have pos : 0 < e.length := by
        cases e with
        | nil => exact False.elim (List.not_mem_nil _ mem)
        | cons => simp
      have short : (e.erase (f j)).length < t.length := by
        rw [List.length_erase_of_mem mem]
        simp only [List.length_cons] at large
        omega
      obtain ⟨a,am,b,bm,ne,eq⟩ := ih _ tn tail short
      exact ⟨a,List.mem_cons_of_mem _ am,b,List.mem_cons_of_mem _ bm,ne,eq⟩

def missing (E : List (V × V)) (a b : V) :=
  (a,b) ∈ E ∨ (b,a) ∈ E

/-- A missing pair pays for at most one failed candidate outside the group.
    The projection chooses its endpoint other than j or k. -/
theorem witness (H : List V) (E : List (V × V)) (G : List V) (x y j k : V)
    (nd : H.Nodup) (group : G.length ≤ 3) (jG : j ∈ G) (kG : k ∈ G)
    (large : E.length + 6 ≤ H.length) :
    ∃ i ∈ H, i ∉ G ∧ i ≠ x ∧ i ≠ y ∧ ¬missing E i j ∧ ¬missing E i k := by
  letI : DecidableEq V := Classical.typeDecidableEq V
  let other := fun (e : V × V) => if e.1=j ∨ e.1=k then e.2 else e.1
  let bad := G ++ [x,y] ++ E.map other
  have outside : ∃ i ∈ H, i ∉ bad := by
    apply Classical.byContradiction
    intro notExists
    have sub : H ⊆ bad := by
      intro i hi
      exact Classical.byContradiction (fun out => notExists ⟨i,hi,out⟩)
    have le := countSubset nd sub
    simp only [bad,List.length_append,List.length_map,List.length_cons,List.length_nil] at le
    omega
  obtain ⟨i,ih,out⟩ := outside
  have ng : i ∉ G := fun ig => out (List.mem_append_left _ (List.mem_append_left _ ig))
  have nx : i ≠ x := fun eq => out (List.mem_append_left _ (List.mem_append_right _ (by simp [eq])))
  have ny : i ≠ y := fun eq => out (List.mem_append_left _ (List.mem_append_right _ (by simp [eq])))
  have ij : i ≠ j := fun eq => ng (eq.symm ▸ jG)
  have ik : i ≠ k := fun eq => ng (eq.symm ▸ kG)
  have noCharge (e : V × V) (mem : e ∈ E) (eq : other e = i) : False :=
    out (List.mem_append_right _ (List.mem_map.mpr ⟨e,mem,eq⟩))
  refine ⟨i,ih,ng,nx,ny,?_,?_⟩
  · rintro (a|b)
    · exact noCharge _ a (by simp [other,ij,ik])
    · exact noCharge _ b (by simp [other])
  · rintro (a|b)
    · exact noCharge _ a (by simp [other,ij,ik])
    · exact noCharge _ b (by simp [other])

/-- Each missing edge has one chosen orientation. Only links at members of H
    are used. The compatibility hypothesis is the link-of-a-link identity
    for a pair of adjacent vertices, together with membership in that link. -/
structure System (V : Type) where
  H : List V
  E : List (V × V)
  link : V → Bipyramid V
  distinct : H.Nodup
  oriented : ∀ e ∈ E, (e.2,e.1) ∉ E
  restores : ∀ i ∈ H, (link i).poles ∈ E
  limit : ∀ e ∈ E, ∃ G : List V, G.length ≤ 3 ∧ ∀ i ∈ H, (link i).poles=e → i ∈ G
  compatible : ∀ i ∈ H, ∀ j ∈ H, i ≠ j → ¬missing E i j →
      ((link j).pole i ∨ i ∈ (link j).ring.nodes) ∧ Common (link i) (link j) i j

theorem noTwins (S : System V)
    (long : ∀ i ∈ S.H, 5 ≤ (S.link i).ring.nodes.length) :
    S.H.length < S.E.length + 6 := by
  apply Nat.lt_of_not_ge
  intro large
  obtain ⟨j,hj,k,hk,jk,eq⟩ := collision S.H S.E (fun i => (S.link i).poles)
    S.distinct S.restores (by omega)
  let e := (S.link j).poles
  have em : e ∈ S.E := S.restores j hj
  obtain ⟨G,len,mem⟩ := S.limit e em
  obtain ⟨i,hi,ng,nx,ny,ij,ik⟩ :=
    witness S.H S.E G e.1 e.2 j k S.distinct len (mem j hj rfl) (mem k hk eq.symm) large
  have ends (v : V) (hv : v ∈ S.H) (eqv : (S.link v).poles=e) (ok : ¬missing S.E i v) :
      (S.link i).ring.edge v e.1 ∧ (S.link i).ring.edge v e.2 := by
    have ne : i ≠ v := fun iv => ng (iv.symm ▸ mem v hv eqv)
    obtain ⟨member,common⟩ := S.compatible i hi v hv ne ok
    have off : ¬(S.link v).pole i := by
      unfold Bipyramid.pole
      rw [eqv]
      exact fun p => p.elim nx ny
    have different : (S.link i).poles ≠ (S.link v).poles :=
      fun equal => ng (mem i hi (equal.trans eqv))
    have rev : (S.link i).poles ≠ ((S.link v).poles.2,(S.link v).poles.1) := by
      rw [eqv]
      exact fun equal => S.oriented e em (equal ▸ S.restores i hi)
    have proof := compareSections common (long i hi) off (member.resolve_left off) different rev
    rw [eqv] at proof
    exact proof
  obtain ⟨jx,jy⟩ := ends j hj rfl ij
  obtain ⟨kx,ky⟩ := ends k hk eq.symm ik
  have le := sharedNeighbors (S.link i).ring jk (S.link j).neq jx jy kx ky
  have ge := long i hi
  omega


theorem restorationBound (S : System V) : S.H.length ≤ 3*S.E.length := by
  have cover : ∀ E : List (V × V), E ⊆ S.E →
      ∃ G : List V, G.length ≤ 3*E.length ∧
        ∀ i ∈ S.H, (S.link i).poles ∈ E → i ∈ G := by
    intro E
    induction E with
    | nil =>
      intro _
      exact ⟨[],by simp, by simp⟩
    | cons e t ih =>
      intro sub
      obtain ⟨he,ht⟩ := List.cons_subset.mp sub
      obtain ⟨A,la,ha⟩ := S.limit e he
      obtain ⟨B,lb,hb⟩ := ih ht
      refine ⟨A ++ B,?_,?_⟩
      · rw [List.length_append,List.length_cons]
        omega
      intro i hi mem
      rcases List.mem_cons.mp mem with p|q
      · exact List.mem_append_left _ (ha i hi p)
      · exact List.mem_append_right _ (hb i hi q)
  obtain ⟨G,lg,hg⟩ := cover S.E (List.Subset.refl _)
  have sub : S.H ⊆ G := fun {_} hi => hg _ hi (S.restores _ hi)
  exact Nat.le_trans (countSubset S.distinct sub) lg

/-- Conditional analytic bound for a real game translated to this interface.
    The numerical cost inequality and bipyramid existence are inputs.
    The bound uses even N, which still includes the artificial pair. -/
theorem analyticUpper (S : System V) (m U N u : Int)
    (identity : 2*U = m*(m-4)+m)
    (count : N + S.E.length + u = U) (hu : 0 ≤ u)
    (lengthBound : ∀ i ∈ S.H, m-3-S.E.length ≤ ((S.link i).ring.nodes.length : Int))
    (cost : 2*m - S.H.length ≤ 4*u + 3*S.E.length)
    (size : m ≥ 13 ∨ (m ≥ 8 ∧ m%2=0))
    (even : N%2=0) : N ≤ 2*((m*(m-4))/4) := by
  have residue : (m*(m-4))%4 = if m%2=1 then 1 else 0 := by
    rw [Int.mul_emod]
    have h : m%4=0 ∨ m%4=1 ∨ m%4=2 ∨ m%4=3 := by omega
    have e : (m-4)%4 = m%4 := by omega
    rw [e]
    rcases h with a|a|a|a <;> rw [a] <;> split <;> omega
  apply Classical.byContradiction
  intro tooMany
  have restoreCount := restorationBound S
  have big : S.E.length + 6 ≤ S.H.length := by split at residue <;> omega
  have long : ∀ i ∈ S.H, 5 ≤ (S.link i).ring.nodes.length := by
    intro i hi
    have le := lengthBound i hi
    split at residue <;> omega
  exact Nat.not_le_of_gt (noTwins S long) big

#print axioms analyticUpper
#print axioms noTwins
#print axioms sharedNeighbors
#print axioms compareSections
end NashFour.Links
