-- PARTIAL: degree bound and one 64-branch block only; the full bias theorem is not proved.
-- Fixed general-circuit example from verify.py, Part 3; Lean core only.
set_option maxRecDepth 100000
set_option maxHeartbeats 3000000

def parity (xs : List Bool) : Bool := xs.foldl (fun a b => a != b) false

def gate (linear : Bool) (e j : Nat) (a b : Bool) : Bool :=
  if linear then
    let e1 := e.testBit (2*j)
    let e2 := e.testBit (2*j+1)
    parity [(!e2 && a), (!e1 && b), (!e1 && !e2)]
  else a && b

def outputs (linear : Bool) (x e : Nat) : List Bool := Id.run do
  let x1 := x.testBit 0
  let x2 := x.testBit 1
  let x3 := x.testBit 2
  let x4 := x.testBit 3
  let g0 := gate linear e 0 x2 (parity [x1,x2,x3,x4])
  let g1 := gate linear e 1 (!x1) (!x4)
  let g2 := gate linear e 2 (parity [x1,x4,true]) (parity [x1,x3,x4,true])
  let g3 := gate linear e 3 (parity [x1,x4,g0,g1,true]) (parity [g1,g2,true])
  let g4 := gate linear e 4 (parity [x1,x4,g0,g1,g2]) (parity [x3,g0,true])
  let f1 := parity [g0,g1,g2]
  let f2 := parity [g3,g4]
  return [f1, f2, parity [f1,f2]]

def value (linear : Bool) (k x e : Nat) : Bool := (outputs linear x e).getD k false

def anfCoeff (k mask : Nat) : Bool :=
  parity ((List.range 16).filterMap fun u =>
    if Nat.land u mask == u then some (value false k u 0) else none)

def degreeBound : Prop :=
  (List.range 3).all (fun k => (List.range 16).all (fun m =>
    if ((List.range 4).filter (fun j => m.testBit j)).length > 2
    then !(anfCoeff k m) else true)) = true

def signed (k x e : Nat) : Int :=
  if value false k x 0 == value true k x e then 1 else -1

def total (k : Nat) : Int :=
  (List.range 16).foldl (fun s x =>
    (List.range 1024).foldl (fun t e => t + signed k x e) s) 0


theorem quadratic_outputs : degreeBound := by rfl

def block : Nat → Int
  | 0 => 0
  | n+1 => block n + signed 0 0 n
example : block 64 = 8 := by rfl
#print axioms quadratic_outputs