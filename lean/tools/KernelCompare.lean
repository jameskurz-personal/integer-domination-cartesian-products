module

public import Lean
/-! Kernel-term comparator for `PalomarChallenge` against `PalomarSolution` (Lean 4.37.0).
Loads both environments separately with full private data and compares every module-local constant:
names, universe parameters, types, and the values of all definitions. For theorems it also checks
that the challenge proof uses `sorryAx`, that the solution proof does not, and that the solution
axioms are standard. Reads the theorem list from the comparator JSON.
Usage: `lake env lean --run tools/KernelCompare.lean comparator.json`. -/

@[expose] public section
open Lean

def localNames (env : Environment) (m : Name) : IO (Array Name) := do
  let some idx := env.getModuleIdx? m | throw <| IO.userError s!"module {m} not found"
  return env.header.moduleData[idx.toNat]!.constNames

/-- Axioms reachable from any of `roots`, in one shared pass. -/
partial def axiomsOf (env : Environment) (roots : Array Name) : NameSet := Id.run do
  let mut todo := roots; let mut seen : Std.HashSet Name := {}; let mut ax : NameSet := {}
  while todo.size > 0 do
    let n := todo.back!; todo := todo.pop
    if seen.contains n then continue
    seen := seen.insert n
    match env.find? n with
    | none => ax := ax.insert (`MISSING ++ n)
    | some ci =>
      if ci matches .axiomInfo _ then ax := ax.insert n
      let mut used := ci.type.getUsedConstants
      if let some v := ci.value? (allowOpaque := true) then used := used ++ v.getUsedConstants
      for m in used do if !seen.contains m then todo := todo.push m
  return ax

def main (args : List String) : IO Unit := do
  initSearchPath (← findSysroot)
  let j ← IO.ofExcept <| Json.parse (← IO.FS.readFile args.head!)
  let thms ← IO.ofExcept <| j.getObjValAs? (Array String) "theorem_names"
  let perm ← IO.ofExcept <| j.getObjValAs? (Array String) "permitted_axioms"
  let permitted := perm.toList.map String.toName
  let envC ← importModules #[{ module := `PalomarChallenge }] {}
  let envS ← importModules #[{ module := `PalomarSolution }] {}
  let mut bad : Array String := #[]
  for (m, _) in envC.header.moduleNames.zip envC.header.moduleData do
    if m.getRoot == `Vizing || m == `PalomarSolution then bad := bad.push s!"challenge imports {m}"
  if envS.header.moduleNames.contains `PalomarChallenge then bad := bad.push "solution imports the challenge"
  let nC ← localNames envC `PalomarChallenge
  let nS ← localNames envS `PalomarSolution
  let sC : NameSet := nC.foldl (·.insert ·) {}
  let sS : NameSet := nS.foldl (·.insert ·) {}
  let onlyC := nC.filter (!sS.contains ·); let onlyS := nS.filter (!sC.contains ·)
  IO.println s!"local constants: challenge {nC.size}, solution {nS.size}"
  IO.println s!"only in challenge ({onlyC.size}): {onlyC.toList}"
  IO.println s!"only in solution ({onlyS.size}): {onlyS.toList}"
  let listed : NameSet := thms.foldl (fun s t => s.insert t.toName) {}
  let mut nThm := 0; let mut nDef := 0; let mut nAux := 0; let mut nOther := 0
  for n in nC do
    if !sS.contains n then continue
    let some a := envC.find? n | bad := bad.push s!"{n} missing in challenge"
    let some b := envS.find? n | bad := bad.push s!"{n} missing in solution"
    if a.levelParams != b.levelParams then bad := bad.push s!"level parameters differ: {n}"
    if a.type != b.type then bad := bad.push s!"type differs: {n}"
    match a, b with
    | .thmInfo x, .thmInfo y =>
      if listed.contains n then nThm := nThm + 1
      else
        nAux := nAux + 1
        if !n.isInternalDetail then bad := bad.push s!"theorem not listed in JSON: {n}"
        if x.value != y.value then bad := bad.push s!"auxiliary proof differs: {n}"
    | .defnInfo x, .defnInfo y =>
      nDef := nDef + 1
      if x.value != y.value then bad := bad.push s!"definition value differs: {n}"
      if x.safety != y.safety then bad := bad.push s!"definition safety differs: {n}"
    | _, _ =>
      nOther := nOther + 1
      bad := bad.push s!"unexpected constant kind: {n}"
  for t in thms do
    let n := t.toName
    if !(sC.contains n && sS.contains n) then bad := bad.push s!"listed theorem absent: {n}"
    let direct := match envC.find? n with
      | some ci => ((ci.value? (allowOpaque := true)).map Expr.getUsedConstants).getD #[]
      | none => #[]
    if !direct.contains ``sorryAx then bad := bad.push s!"challenge theorem is not a stub: {n}"
  let axS := axiomsOf envS (nS ++ thms.map String.toName)
  for a in axS.toList do
    if !permitted.contains a then bad := bad.push s!"solution uses axiom {a}"
  IO.println s!"solution axioms: {axS.toList}"
  for n in onlyC do bad := bad.push s!"only in challenge: {n}"
  for n in onlyS do bad := bad.push s!"only in solution: {n}"
  IO.println s!"compared: {nThm} flagship theorem types, {nDef} definitions (type and value), {nAux} auxiliary proofs, {nOther} other"
  IO.println s!"JSON theorem names: {thms.size}"
  IO.println s!"TOTAL MISMATCHES: {bad.size}"
  for m in bad do IO.println s!"  MISMATCH: {m}"
  if bad.isEmpty then IO.println "KERNEL COMPARATOR PASSED" else throw <| IO.userError "KERNEL COMPARATOR FAILED"
