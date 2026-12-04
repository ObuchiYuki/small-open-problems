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



def block (k x start : Nat) : Nat → Int
  | 0 => 0
  | n+1 => block k x start n + signed k x (start+n)

theorem x0b0 : block 2 0 0 64 = (32 : Int) := by rfl
theorem x0b1 : block 2 0 64 64 = (32 : Int) := by rfl
theorem x0b2 : block 2 0 128 64 = (-8 : Int) := by rfl
theorem x0b3 : block 2 0 192 64 = (32 : Int) := by rfl
theorem x0b4 : block 2 0 256 64 = (16 : Int) := by rfl
theorem x0b5 : block 2 0 320 64 = (16 : Int) := by rfl
theorem x0b6 : block 2 0 384 64 = (-16 : Int) := by rfl
theorem x0b7 : block 2 0 448 64 = (64 : Int) := by rfl
theorem x0b8 : block 2 0 512 64 = (-16 : Int) := by rfl
theorem x0b9 : block 2 0 576 64 = (-16 : Int) := by rfl
theorem x0b10 : block 2 0 640 64 = (64 : Int) := by rfl
theorem x0b11 : block 2 0 704 64 = (-16 : Int) := by rfl
theorem x0b12 : block 2 0 768 64 = (32 : Int) := by rfl
theorem x0b13 : block 2 0 832 64 = (32 : Int) := by rfl
theorem x0b14 : block 2 0 896 64 = (-32 : Int) := by rfl
theorem x0b15 : block 2 0 960 64 = (8 : Int) := by rfl
theorem input0 : block 2 0 0 64 + block 2 0 64 64 + block 2 0 128 64 + block 2 0 192 64 + block 2 0 256 64 + block 2 0 320 64 + block 2 0 384 64 + block 2 0 448 64 + block 2 0 512 64 + block 2 0 576 64 + block 2 0 640 64 + block 2 0 704 64 + block 2 0 768 64 + block 2 0 832 64 + block 2 0 896 64 + block 2 0 960 64 = (224 : Int) := by
  rw [x0b0, x0b1, x0b2, x0b3, x0b4, x0b5, x0b6, x0b7, x0b8, x0b9, x0b10, x0b11, x0b12, x0b13, x0b14, x0b15]
  rfl

theorem x1b0 : block 2 1 0 64 = (32 : Int) := by rfl
theorem x1b1 : block 2 1 64 64 = (32 : Int) := by rfl
theorem x1b2 : block 2 1 128 64 = (-8 : Int) := by rfl
theorem x1b3 : block 2 1 192 64 = (32 : Int) := by rfl
theorem x1b4 : block 2 1 256 64 = (16 : Int) := by rfl
theorem x1b5 : block 2 1 320 64 = (16 : Int) := by rfl
theorem x1b6 : block 2 1 384 64 = (-16 : Int) := by rfl
theorem x1b7 : block 2 1 448 64 = (64 : Int) := by rfl
theorem x1b8 : block 2 1 512 64 = (16 : Int) := by rfl
theorem x1b9 : block 2 1 576 64 = (16 : Int) := by rfl
theorem x1b10 : block 2 1 640 64 = (-64 : Int) := by rfl
theorem x1b11 : block 2 1 704 64 = (16 : Int) := by rfl
theorem x1b12 : block 2 1 768 64 = (-32 : Int) := by rfl
theorem x1b13 : block 2 1 832 64 = (-32 : Int) := by rfl
theorem x1b14 : block 2 1 896 64 = (32 : Int) := by rfl
theorem x1b15 : block 2 1 960 64 = (-8 : Int) := by rfl
theorem input1 : block 2 1 0 64 + block 2 1 64 64 + block 2 1 128 64 + block 2 1 192 64 + block 2 1 256 64 + block 2 1 320 64 + block 2 1 384 64 + block 2 1 448 64 + block 2 1 512 64 + block 2 1 576 64 + block 2 1 640 64 + block 2 1 704 64 + block 2 1 768 64 + block 2 1 832 64 + block 2 1 896 64 + block 2 1 960 64 = (112 : Int) := by
  rw [x1b0, x1b1, x1b2, x1b3, x1b4, x1b5, x1b6, x1b7, x1b8, x1b9, x1b10, x1b11, x1b12, x1b13, x1b14, x1b15]
  rfl

theorem x2b0 : block 2 2 0 64 = (32 : Int) := by rfl
theorem x2b1 : block 2 2 64 64 = (32 : Int) := by rfl
theorem x2b2 : block 2 2 128 64 = (8 : Int) := by rfl
theorem x2b3 : block 2 2 192 64 = (-32 : Int) := by rfl
theorem x2b4 : block 2 2 256 64 = (-16 : Int) := by rfl
theorem x2b5 : block 2 2 320 64 = (-16 : Int) := by rfl
theorem x2b6 : block 2 2 384 64 = (-16 : Int) := by rfl
theorem x2b7 : block 2 2 448 64 = (64 : Int) := by rfl
theorem x2b8 : block 2 2 512 64 = (16 : Int) := by rfl
theorem x2b9 : block 2 2 576 64 = (16 : Int) := by rfl
theorem x2b10 : block 2 2 640 64 = (64 : Int) := by rfl
theorem x2b11 : block 2 2 704 64 = (-16 : Int) := by rfl
theorem x2b12 : block 2 2 768 64 = (32 : Int) := by rfl
theorem x2b13 : block 2 2 832 64 = (32 : Int) := by rfl
theorem x2b14 : block 2 2 896 64 = (32 : Int) := by rfl
theorem x2b15 : block 2 2 960 64 = (-8 : Int) := by rfl
theorem input2 : block 2 2 0 64 + block 2 2 64 64 + block 2 2 128 64 + block 2 2 192 64 + block 2 2 256 64 + block 2 2 320 64 + block 2 2 384 64 + block 2 2 448 64 + block 2 2 512 64 + block 2 2 576 64 + block 2 2 640 64 + block 2 2 704 64 + block 2 2 768 64 + block 2 2 832 64 + block 2 2 896 64 + block 2 2 960 64 = (224 : Int) := by
  rw [x2b0, x2b1, x2b2, x2b3, x2b4, x2b5, x2b6, x2b7, x2b8, x2b9, x2b10, x2b11, x2b12, x2b13, x2b14, x2b15]
  rfl

theorem x3b0 : block 2 3 0 64 = (32 : Int) := by rfl
theorem x3b1 : block 2 3 64 64 = (32 : Int) := by rfl
theorem x3b2 : block 2 3 128 64 = (-8 : Int) := by rfl
theorem x3b3 : block 2 3 192 64 = (32 : Int) := by rfl
theorem x3b4 : block 2 3 256 64 = (16 : Int) := by rfl
theorem x3b5 : block 2 3 320 64 = (16 : Int) := by rfl
theorem x3b6 : block 2 3 384 64 = (-16 : Int) := by rfl
theorem x3b7 : block 2 3 448 64 = (64 : Int) := by rfl
theorem x3b8 : block 2 3 512 64 = (16 : Int) := by rfl
theorem x3b9 : block 2 3 576 64 = (16 : Int) := by rfl
theorem x3b10 : block 2 3 640 64 = (-64 : Int) := by rfl
theorem x3b11 : block 2 3 704 64 = (16 : Int) := by rfl
theorem x3b12 : block 2 3 768 64 = (-32 : Int) := by rfl
theorem x3b13 : block 2 3 832 64 = (-32 : Int) := by rfl
theorem x3b14 : block 2 3 896 64 = (32 : Int) := by rfl
theorem x3b15 : block 2 3 960 64 = (-8 : Int) := by rfl
theorem input3 : block 2 3 0 64 + block 2 3 64 64 + block 2 3 128 64 + block 2 3 192 64 + block 2 3 256 64 + block 2 3 320 64 + block 2 3 384 64 + block 2 3 448 64 + block 2 3 512 64 + block 2 3 576 64 + block 2 3 640 64 + block 2 3 704 64 + block 2 3 768 64 + block 2 3 832 64 + block 2 3 896 64 + block 2 3 960 64 = (112 : Int) := by
  rw [x3b0, x3b1, x3b2, x3b3, x3b4, x3b5, x3b6, x3b7, x3b8, x3b9, x3b10, x3b11, x3b12, x3b13, x3b14, x3b15]
  rfl

theorem x4b0 : block 2 4 0 64 = (-32 : Int) := by rfl
theorem x4b1 : block 2 4 64 64 = (32 : Int) := by rfl
theorem x4b2 : block 2 4 128 64 = (8 : Int) := by rfl
theorem x4b3 : block 2 4 192 64 = (32 : Int) := by rfl
theorem x4b4 : block 2 4 256 64 = (16 : Int) := by rfl
theorem x4b5 : block 2 4 320 64 = (-16 : Int) := by rfl
theorem x4b6 : block 2 4 384 64 = (-16 : Int) := by rfl
theorem x4b7 : block 2 4 448 64 = (-64 : Int) := by rfl
theorem x4b8 : block 2 4 512 64 = (-16 : Int) := by rfl
theorem x4b9 : block 2 4 576 64 = (16 : Int) := by rfl
theorem x4b10 : block 2 4 640 64 = (64 : Int) := by rfl
theorem x4b11 : block 2 4 704 64 = (16 : Int) := by rfl
theorem x4b12 : block 2 4 768 64 = (-32 : Int) := by rfl
theorem x4b13 : block 2 4 832 64 = (32 : Int) := by rfl
theorem x4b14 : block 2 4 896 64 = (32 : Int) := by rfl
theorem x4b15 : block 2 4 960 64 = (8 : Int) := by rfl
theorem input4 : block 2 4 0 64 + block 2 4 64 64 + block 2 4 128 64 + block 2 4 192 64 + block 2 4 256 64 + block 2 4 320 64 + block 2 4 384 64 + block 2 4 448 64 + block 2 4 512 64 + block 2 4 576 64 + block 2 4 640 64 + block 2 4 704 64 + block 2 4 768 64 + block 2 4 832 64 + block 2 4 896 64 + block 2 4 960 64 = (80 : Int) := by
  rw [x4b0, x4b1, x4b2, x4b3, x4b4, x4b5, x4b6, x4b7, x4b8, x4b9, x4b10, x4b11, x4b12, x4b13, x4b14, x4b15]
  rfl

theorem x5b0 : block 2 5 0 64 = (32 : Int) := by rfl
theorem x5b1 : block 2 5 64 64 = (32 : Int) := by rfl
theorem x5b2 : block 2 5 128 64 = (-8 : Int) := by rfl
theorem x5b3 : block 2 5 192 64 = (32 : Int) := by rfl
theorem x5b4 : block 2 5 256 64 = (-16 : Int) := by rfl
theorem x5b5 : block 2 5 320 64 = (-16 : Int) := by rfl
theorem x5b6 : block 2 5 384 64 = (16 : Int) := by rfl
theorem x5b7 : block 2 5 448 64 = (-64 : Int) := by rfl
theorem x5b8 : block 2 5 512 64 = (16 : Int) := by rfl
theorem x5b9 : block 2 5 576 64 = (16 : Int) := by rfl
theorem x5b10 : block 2 5 640 64 = (-64 : Int) := by rfl
theorem x5b11 : block 2 5 704 64 = (16 : Int) := by rfl
theorem x5b12 : block 2 5 768 64 = (32 : Int) := by rfl
theorem x5b13 : block 2 5 832 64 = (32 : Int) := by rfl
theorem x5b14 : block 2 5 896 64 = (-32 : Int) := by rfl
theorem x5b15 : block 2 5 960 64 = (8 : Int) := by rfl
theorem input5 : block 2 5 0 64 + block 2 5 64 64 + block 2 5 128 64 + block 2 5 192 64 + block 2 5 256 64 + block 2 5 320 64 + block 2 5 384 64 + block 2 5 448 64 + block 2 5 512 64 + block 2 5 576 64 + block 2 5 640 64 + block 2 5 704 64 + block 2 5 768 64 + block 2 5 832 64 + block 2 5 896 64 + block 2 5 960 64 = (32 : Int) := by
  rw [x5b0, x5b1, x5b2, x5b3, x5b4, x5b5, x5b6, x5b7, x5b8, x5b9, x5b10, x5b11, x5b12, x5b13, x5b14, x5b15]
  rfl

theorem x6b0 : block 2 6 0 64 = (-32 : Int) := by rfl
theorem x6b1 : block 2 6 64 64 = (32 : Int) := by rfl
theorem x6b2 : block 2 6 128 64 = (8 : Int) := by rfl
theorem x6b3 : block 2 6 192 64 = (32 : Int) := by rfl
theorem x6b4 : block 2 6 256 64 = (16 : Int) := by rfl
theorem x6b5 : block 2 6 320 64 = (-16 : Int) := by rfl
theorem x6b6 : block 2 6 384 64 = (-16 : Int) := by rfl
theorem x6b7 : block 2 6 448 64 = (-64 : Int) := by rfl
theorem x6b8 : block 2 6 512 64 = (-16 : Int) := by rfl
theorem x6b9 : block 2 6 576 64 = (16 : Int) := by rfl
theorem x6b10 : block 2 6 640 64 = (64 : Int) := by rfl
theorem x6b11 : block 2 6 704 64 = (16 : Int) := by rfl
theorem x6b12 : block 2 6 768 64 = (-32 : Int) := by rfl
theorem x6b13 : block 2 6 832 64 = (32 : Int) := by rfl
theorem x6b14 : block 2 6 896 64 = (32 : Int) := by rfl
theorem x6b15 : block 2 6 960 64 = (8 : Int) := by rfl
theorem input6 : block 2 6 0 64 + block 2 6 64 64 + block 2 6 128 64 + block 2 6 192 64 + block 2 6 256 64 + block 2 6 320 64 + block 2 6 384 64 + block 2 6 448 64 + block 2 6 512 64 + block 2 6 576 64 + block 2 6 640 64 + block 2 6 704 64 + block 2 6 768 64 + block 2 6 832 64 + block 2 6 896 64 + block 2 6 960 64 = (80 : Int) := by
  rw [x6b0, x6b1, x6b2, x6b3, x6b4, x6b5, x6b6, x6b7, x6b8, x6b9, x6b10, x6b11, x6b12, x6b13, x6b14, x6b15]
  rfl

theorem x7b0 : block 2 7 0 64 = (32 : Int) := by rfl
theorem x7b1 : block 2 7 64 64 = (32 : Int) := by rfl
theorem x7b2 : block 2 7 128 64 = (8 : Int) := by rfl
theorem x7b3 : block 2 7 192 64 = (-32 : Int) := by rfl
theorem x7b4 : block 2 7 256 64 = (16 : Int) := by rfl
theorem x7b5 : block 2 7 320 64 = (16 : Int) := by rfl
theorem x7b6 : block 2 7 384 64 = (16 : Int) := by rfl
theorem x7b7 : block 2 7 448 64 = (-64 : Int) := by rfl
theorem x7b8 : block 2 7 512 64 = (-16 : Int) := by rfl
theorem x7b9 : block 2 7 576 64 = (-16 : Int) := by rfl
theorem x7b10 : block 2 7 640 64 = (-64 : Int) := by rfl
theorem x7b11 : block 2 7 704 64 = (16 : Int) := by rfl
theorem x7b12 : block 2 7 768 64 = (32 : Int) := by rfl
theorem x7b13 : block 2 7 832 64 = (32 : Int) := by rfl
theorem x7b14 : block 2 7 896 64 = (32 : Int) := by rfl
theorem x7b15 : block 2 7 960 64 = (-8 : Int) := by rfl
theorem input7 : block 2 7 0 64 + block 2 7 64 64 + block 2 7 128 64 + block 2 7 192 64 + block 2 7 256 64 + block 2 7 320 64 + block 2 7 384 64 + block 2 7 448 64 + block 2 7 512 64 + block 2 7 576 64 + block 2 7 640 64 + block 2 7 704 64 + block 2 7 768 64 + block 2 7 832 64 + block 2 7 896 64 + block 2 7 960 64 = (32 : Int) := by
  rw [x7b0, x7b1, x7b2, x7b3, x7b4, x7b5, x7b6, x7b7, x7b8, x7b9, x7b10, x7b11, x7b12, x7b13, x7b14, x7b15]
  rfl

theorem x8b0 : block 2 8 0 64 = (32 : Int) := by rfl
theorem x8b1 : block 2 8 64 64 = (32 : Int) := by rfl
theorem x8b2 : block 2 8 128 64 = (-8 : Int) := by rfl
theorem x8b3 : block 2 8 192 64 = (32 : Int) := by rfl
theorem x8b4 : block 2 8 256 64 = (16 : Int) := by rfl
theorem x8b5 : block 2 8 320 64 = (16 : Int) := by rfl
theorem x8b6 : block 2 8 384 64 = (-16 : Int) := by rfl
theorem x8b7 : block 2 8 448 64 = (64 : Int) := by rfl
theorem x8b8 : block 2 8 512 64 = (16 : Int) := by rfl
theorem x8b9 : block 2 8 576 64 = (16 : Int) := by rfl
theorem x8b10 : block 2 8 640 64 = (-64 : Int) := by rfl
theorem x8b11 : block 2 8 704 64 = (16 : Int) := by rfl
theorem x8b12 : block 2 8 768 64 = (-32 : Int) := by rfl
theorem x8b13 : block 2 8 832 64 = (-32 : Int) := by rfl
theorem x8b14 : block 2 8 896 64 = (32 : Int) := by rfl
theorem x8b15 : block 2 8 960 64 = (-8 : Int) := by rfl
theorem input8 : block 2 8 0 64 + block 2 8 64 64 + block 2 8 128 64 + block 2 8 192 64 + block 2 8 256 64 + block 2 8 320 64 + block 2 8 384 64 + block 2 8 448 64 + block 2 8 512 64 + block 2 8 576 64 + block 2 8 640 64 + block 2 8 704 64 + block 2 8 768 64 + block 2 8 832 64 + block 2 8 896 64 + block 2 8 960 64 = (112 : Int) := by
  rw [x8b0, x8b1, x8b2, x8b3, x8b4, x8b5, x8b6, x8b7, x8b8, x8b9, x8b10, x8b11, x8b12, x8b13, x8b14, x8b15]
  rfl

theorem x9b0 : block 2 9 0 64 = (32 : Int) := by rfl
theorem x9b1 : block 2 9 64 64 = (-32 : Int) := by rfl
theorem x9b2 : block 2 9 128 64 = (8 : Int) := by rfl
theorem x9b3 : block 2 9 192 64 = (32 : Int) := by rfl
theorem x9b4 : block 2 9 256 64 = (16 : Int) := by rfl
theorem x9b5 : block 2 9 320 64 = (-16 : Int) := by rfl
theorem x9b6 : block 2 9 384 64 = (16 : Int) := by rfl
theorem x9b7 : block 2 9 448 64 = (64 : Int) := by rfl
theorem x9b8 : block 2 9 512 64 = (16 : Int) := by rfl
theorem x9b9 : block 2 9 576 64 = (-16 : Int) := by rfl
theorem x9b10 : block 2 9 640 64 = (64 : Int) := by rfl
theorem x9b11 : block 2 9 704 64 = (16 : Int) := by rfl
theorem x9b12 : block 2 9 768 64 = (-32 : Int) := by rfl
theorem x9b13 : block 2 9 832 64 = (32 : Int) := by rfl
theorem x9b14 : block 2 9 896 64 = (-32 : Int) := by rfl
theorem x9b15 : block 2 9 960 64 = (-8 : Int) := by rfl
theorem input9 : block 2 9 0 64 + block 2 9 64 64 + block 2 9 128 64 + block 2 9 192 64 + block 2 9 256 64 + block 2 9 320 64 + block 2 9 384 64 + block 2 9 448 64 + block 2 9 512 64 + block 2 9 576 64 + block 2 9 640 64 + block 2 9 704 64 + block 2 9 768 64 + block 2 9 832 64 + block 2 9 896 64 + block 2 9 960 64 = (160 : Int) := by
  rw [x9b0, x9b1, x9b2, x9b3, x9b4, x9b5, x9b6, x9b7, x9b8, x9b9, x9b10, x9b11, x9b12, x9b13, x9b14, x9b15]
  rfl

theorem x10b0 : block 2 10 0 64 = (32 : Int) := by rfl
theorem x10b1 : block 2 10 64 64 = (32 : Int) := by rfl
theorem x10b2 : block 2 10 128 64 = (-8 : Int) := by rfl
theorem x10b3 : block 2 10 192 64 = (32 : Int) := by rfl
theorem x10b4 : block 2 10 256 64 = (16 : Int) := by rfl
theorem x10b5 : block 2 10 320 64 = (16 : Int) := by rfl
theorem x10b6 : block 2 10 384 64 = (-16 : Int) := by rfl
theorem x10b7 : block 2 10 448 64 = (64 : Int) := by rfl
theorem x10b8 : block 2 10 512 64 = (16 : Int) := by rfl
theorem x10b9 : block 2 10 576 64 = (16 : Int) := by rfl
theorem x10b10 : block 2 10 640 64 = (-64 : Int) := by rfl
theorem x10b11 : block 2 10 704 64 = (16 : Int) := by rfl
theorem x10b12 : block 2 10 768 64 = (-32 : Int) := by rfl
theorem x10b13 : block 2 10 832 64 = (-32 : Int) := by rfl
theorem x10b14 : block 2 10 896 64 = (32 : Int) := by rfl
theorem x10b15 : block 2 10 960 64 = (-8 : Int) := by rfl
theorem input10 : block 2 10 0 64 + block 2 10 64 64 + block 2 10 128 64 + block 2 10 192 64 + block 2 10 256 64 + block 2 10 320 64 + block 2 10 384 64 + block 2 10 448 64 + block 2 10 512 64 + block 2 10 576 64 + block 2 10 640 64 + block 2 10 704 64 + block 2 10 768 64 + block 2 10 832 64 + block 2 10 896 64 + block 2 10 960 64 = (112 : Int) := by
  rw [x10b0, x10b1, x10b2, x10b3, x10b4, x10b5, x10b6, x10b7, x10b8, x10b9, x10b10, x10b11, x10b12, x10b13, x10b14, x10b15]
  rfl

theorem x11b0 : block 2 11 0 64 = (32 : Int) := by rfl
theorem x11b1 : block 2 11 64 64 = (-32 : Int) := by rfl
theorem x11b2 : block 2 11 128 64 = (-8 : Int) := by rfl
theorem x11b3 : block 2 11 192 64 = (-32 : Int) := by rfl
theorem x11b4 : block 2 11 256 64 = (-16 : Int) := by rfl
theorem x11b5 : block 2 11 320 64 = (16 : Int) := by rfl
theorem x11b6 : block 2 11 384 64 = (16 : Int) := by rfl
theorem x11b7 : block 2 11 448 64 = (64 : Int) := by rfl
theorem x11b8 : block 2 11 512 64 = (-16 : Int) := by rfl
theorem x11b9 : block 2 11 576 64 = (16 : Int) := by rfl
theorem x11b10 : block 2 11 640 64 = (64 : Int) := by rfl
theorem x11b11 : block 2 11 704 64 = (16 : Int) := by rfl
theorem x11b12 : block 2 11 768 64 = (-32 : Int) := by rfl
theorem x11b13 : block 2 11 832 64 = (32 : Int) := by rfl
theorem x11b14 : block 2 11 896 64 = (32 : Int) := by rfl
theorem x11b15 : block 2 11 960 64 = (8 : Int) := by rfl
theorem input11 : block 2 11 0 64 + block 2 11 64 64 + block 2 11 128 64 + block 2 11 192 64 + block 2 11 256 64 + block 2 11 320 64 + block 2 11 384 64 + block 2 11 448 64 + block 2 11 512 64 + block 2 11 576 64 + block 2 11 640 64 + block 2 11 704 64 + block 2 11 768 64 + block 2 11 832 64 + block 2 11 896 64 + block 2 11 960 64 = (160 : Int) := by
  rw [x11b0, x11b1, x11b2, x11b3, x11b4, x11b5, x11b6, x11b7, x11b8, x11b9, x11b10, x11b11, x11b12, x11b13, x11b14, x11b15]
  rfl

theorem x12b0 : block 2 12 0 64 = (32 : Int) := by rfl
theorem x12b1 : block 2 12 64 64 = (32 : Int) := by rfl
theorem x12b2 : block 2 12 128 64 = (-8 : Int) := by rfl
theorem x12b3 : block 2 12 192 64 = (32 : Int) := by rfl
theorem x12b4 : block 2 12 256 64 = (-16 : Int) := by rfl
theorem x12b5 : block 2 12 320 64 = (-16 : Int) := by rfl
theorem x12b6 : block 2 12 384 64 = (16 : Int) := by rfl
theorem x12b7 : block 2 12 448 64 = (-64 : Int) := by rfl
theorem x12b8 : block 2 12 512 64 = (16 : Int) := by rfl
theorem x12b9 : block 2 12 576 64 = (16 : Int) := by rfl
theorem x12b10 : block 2 12 640 64 = (-64 : Int) := by rfl
theorem x12b11 : block 2 12 704 64 = (16 : Int) := by rfl
theorem x12b12 : block 2 12 768 64 = (32 : Int) := by rfl
theorem x12b13 : block 2 12 832 64 = (32 : Int) := by rfl
theorem x12b14 : block 2 12 896 64 = (-32 : Int) := by rfl
theorem x12b15 : block 2 12 960 64 = (8 : Int) := by rfl
theorem input12 : block 2 12 0 64 + block 2 12 64 64 + block 2 12 128 64 + block 2 12 192 64 + block 2 12 256 64 + block 2 12 320 64 + block 2 12 384 64 + block 2 12 448 64 + block 2 12 512 64 + block 2 12 576 64 + block 2 12 640 64 + block 2 12 704 64 + block 2 12 768 64 + block 2 12 832 64 + block 2 12 896 64 + block 2 12 960 64 = (32 : Int) := by
  rw [x12b0, x12b1, x12b2, x12b3, x12b4, x12b5, x12b6, x12b7, x12b8, x12b9, x12b10, x12b11, x12b12, x12b13, x12b14, x12b15]
  rfl

theorem x13b0 : block 2 13 0 64 = (-32 : Int) := by rfl
theorem x13b1 : block 2 13 64 64 = (-32 : Int) := by rfl
theorem x13b2 : block 2 13 128 64 = (-8 : Int) := by rfl
theorem x13b3 : block 2 13 192 64 = (32 : Int) := by rfl
theorem x13b4 : block 2 13 256 64 = (16 : Int) := by rfl
theorem x13b5 : block 2 13 320 64 = (16 : Int) := by rfl
theorem x13b6 : block 2 13 384 64 = (16 : Int) := by rfl
theorem x13b7 : block 2 13 448 64 = (-64 : Int) := by rfl
theorem x13b8 : block 2 13 512 64 = (16 : Int) := by rfl
theorem x13b9 : block 2 13 576 64 = (16 : Int) := by rfl
theorem x13b10 : block 2 13 640 64 = (64 : Int) := by rfl
theorem x13b11 : block 2 13 704 64 = (-16 : Int) := by rfl
theorem x13b12 : block 2 13 768 64 = (32 : Int) := by rfl
theorem x13b13 : block 2 13 832 64 = (32 : Int) := by rfl
theorem x13b14 : block 2 13 896 64 = (32 : Int) := by rfl
theorem x13b15 : block 2 13 960 64 = (-8 : Int) := by rfl
theorem input13 : block 2 13 0 64 + block 2 13 64 64 + block 2 13 128 64 + block 2 13 192 64 + block 2 13 256 64 + block 2 13 320 64 + block 2 13 384 64 + block 2 13 448 64 + block 2 13 512 64 + block 2 13 576 64 + block 2 13 640 64 + block 2 13 704 64 + block 2 13 768 64 + block 2 13 832 64 + block 2 13 896 64 + block 2 13 960 64 = (112 : Int) := by
  rw [x13b0, x13b1, x13b2, x13b3, x13b4, x13b5, x13b6, x13b7, x13b8, x13b9, x13b10, x13b11, x13b12, x13b13, x13b14, x13b15]
  rfl

theorem x14b0 : block 2 14 0 64 = (32 : Int) := by rfl
theorem x14b1 : block 2 14 64 64 = (32 : Int) := by rfl
theorem x14b2 : block 2 14 128 64 = (8 : Int) := by rfl
theorem x14b3 : block 2 14 192 64 = (-32 : Int) := by rfl
theorem x14b4 : block 2 14 256 64 = (16 : Int) := by rfl
theorem x14b5 : block 2 14 320 64 = (16 : Int) := by rfl
theorem x14b6 : block 2 14 384 64 = (16 : Int) := by rfl
theorem x14b7 : block 2 14 448 64 = (-64 : Int) := by rfl
theorem x14b8 : block 2 14 512 64 = (-16 : Int) := by rfl
theorem x14b9 : block 2 14 576 64 = (-16 : Int) := by rfl
theorem x14b10 : block 2 14 640 64 = (-64 : Int) := by rfl
theorem x14b11 : block 2 14 704 64 = (16 : Int) := by rfl
theorem x14b12 : block 2 14 768 64 = (32 : Int) := by rfl
theorem x14b13 : block 2 14 832 64 = (32 : Int) := by rfl
theorem x14b14 : block 2 14 896 64 = (32 : Int) := by rfl
theorem x14b15 : block 2 14 960 64 = (-8 : Int) := by rfl
theorem input14 : block 2 14 0 64 + block 2 14 64 64 + block 2 14 128 64 + block 2 14 192 64 + block 2 14 256 64 + block 2 14 320 64 + block 2 14 384 64 + block 2 14 448 64 + block 2 14 512 64 + block 2 14 576 64 + block 2 14 640 64 + block 2 14 704 64 + block 2 14 768 64 + block 2 14 832 64 + block 2 14 896 64 + block 2 14 960 64 = (32 : Int) := by
  rw [x14b0, x14b1, x14b2, x14b3, x14b4, x14b5, x14b6, x14b7, x14b8, x14b9, x14b10, x14b11, x14b12, x14b13, x14b14, x14b15]
  rfl

theorem x15b0 : block 2 15 0 64 = (-32 : Int) := by rfl
theorem x15b1 : block 2 15 64 64 = (-32 : Int) := by rfl
theorem x15b2 : block 2 15 128 64 = (-8 : Int) := by rfl
theorem x15b3 : block 2 15 192 64 = (32 : Int) := by rfl
theorem x15b4 : block 2 15 256 64 = (16 : Int) := by rfl
theorem x15b5 : block 2 15 320 64 = (16 : Int) := by rfl
theorem x15b6 : block 2 15 384 64 = (16 : Int) := by rfl
theorem x15b7 : block 2 15 448 64 = (-64 : Int) := by rfl
theorem x15b8 : block 2 15 512 64 = (16 : Int) := by rfl
theorem x15b9 : block 2 15 576 64 = (16 : Int) := by rfl
theorem x15b10 : block 2 15 640 64 = (64 : Int) := by rfl
theorem x15b11 : block 2 15 704 64 = (-16 : Int) := by rfl
theorem x15b12 : block 2 15 768 64 = (32 : Int) := by rfl
theorem x15b13 : block 2 15 832 64 = (32 : Int) := by rfl
theorem x15b14 : block 2 15 896 64 = (32 : Int) := by rfl
theorem x15b15 : block 2 15 960 64 = (-8 : Int) := by rfl
theorem input15 : block 2 15 0 64 + block 2 15 64 64 + block 2 15 128 64 + block 2 15 192 64 + block 2 15 256 64 + block 2 15 320 64 + block 2 15 384 64 + block 2 15 448 64 + block 2 15 512 64 + block 2 15 576 64 + block 2 15 640 64 + block 2 15 704 64 + block 2 15 768 64 + block 2 15 832 64 + block 2 15 896 64 + block 2 15 960 64 = (112 : Int) := by
  rw [x15b0, x15b1, x15b2, x15b3, x15b4, x15b5, x15b6, x15b7, x15b8, x15b9, x15b10, x15b11, x15b12, x15b13, x15b14, x15b15]
  rfl


-- All x=0..15 and e=0..1023, grouped consecutively into 64-branch blocks.
def fullSum : Int :=
  (block 2 0 0 64 + block 2 0 64 64 + block 2 0 128 64 + block 2 0 192 64 + block 2 0 256 64 + block 2 0 320 64 + block 2 0 384 64 + block 2 0 448 64 + block 2 0 512 64 + block 2 0 576 64 + block 2 0 640 64 + block 2 0 704 64 + block 2 0 768 64 + block 2 0 832 64 + block 2 0 896 64 + block 2 0 960 64) +
  (block 2 1 0 64 + block 2 1 64 64 + block 2 1 128 64 + block 2 1 192 64 + block 2 1 256 64 + block 2 1 320 64 + block 2 1 384 64 + block 2 1 448 64 + block 2 1 512 64 + block 2 1 576 64 + block 2 1 640 64 + block 2 1 704 64 + block 2 1 768 64 + block 2 1 832 64 + block 2 1 896 64 + block 2 1 960 64) +
  (block 2 2 0 64 + block 2 2 64 64 + block 2 2 128 64 + block 2 2 192 64 + block 2 2 256 64 + block 2 2 320 64 + block 2 2 384 64 + block 2 2 448 64 + block 2 2 512 64 + block 2 2 576 64 + block 2 2 640 64 + block 2 2 704 64 + block 2 2 768 64 + block 2 2 832 64 + block 2 2 896 64 + block 2 2 960 64) +
  (block 2 3 0 64 + block 2 3 64 64 + block 2 3 128 64 + block 2 3 192 64 + block 2 3 256 64 + block 2 3 320 64 + block 2 3 384 64 + block 2 3 448 64 + block 2 3 512 64 + block 2 3 576 64 + block 2 3 640 64 + block 2 3 704 64 + block 2 3 768 64 + block 2 3 832 64 + block 2 3 896 64 + block 2 3 960 64) +
  (block 2 4 0 64 + block 2 4 64 64 + block 2 4 128 64 + block 2 4 192 64 + block 2 4 256 64 + block 2 4 320 64 + block 2 4 384 64 + block 2 4 448 64 + block 2 4 512 64 + block 2 4 576 64 + block 2 4 640 64 + block 2 4 704 64 + block 2 4 768 64 + block 2 4 832 64 + block 2 4 896 64 + block 2 4 960 64) +
  (block 2 5 0 64 + block 2 5 64 64 + block 2 5 128 64 + block 2 5 192 64 + block 2 5 256 64 + block 2 5 320 64 + block 2 5 384 64 + block 2 5 448 64 + block 2 5 512 64 + block 2 5 576 64 + block 2 5 640 64 + block 2 5 704 64 + block 2 5 768 64 + block 2 5 832 64 + block 2 5 896 64 + block 2 5 960 64) +
  (block 2 6 0 64 + block 2 6 64 64 + block 2 6 128 64 + block 2 6 192 64 + block 2 6 256 64 + block 2 6 320 64 + block 2 6 384 64 + block 2 6 448 64 + block 2 6 512 64 + block 2 6 576 64 + block 2 6 640 64 + block 2 6 704 64 + block 2 6 768 64 + block 2 6 832 64 + block 2 6 896 64 + block 2 6 960 64) +
  (block 2 7 0 64 + block 2 7 64 64 + block 2 7 128 64 + block 2 7 192 64 + block 2 7 256 64 + block 2 7 320 64 + block 2 7 384 64 + block 2 7 448 64 + block 2 7 512 64 + block 2 7 576 64 + block 2 7 640 64 + block 2 7 704 64 + block 2 7 768 64 + block 2 7 832 64 + block 2 7 896 64 + block 2 7 960 64) +
  (block 2 8 0 64 + block 2 8 64 64 + block 2 8 128 64 + block 2 8 192 64 + block 2 8 256 64 + block 2 8 320 64 + block 2 8 384 64 + block 2 8 448 64 + block 2 8 512 64 + block 2 8 576 64 + block 2 8 640 64 + block 2 8 704 64 + block 2 8 768 64 + block 2 8 832 64 + block 2 8 896 64 + block 2 8 960 64) +
  (block 2 9 0 64 + block 2 9 64 64 + block 2 9 128 64 + block 2 9 192 64 + block 2 9 256 64 + block 2 9 320 64 + block 2 9 384 64 + block 2 9 448 64 + block 2 9 512 64 + block 2 9 576 64 + block 2 9 640 64 + block 2 9 704 64 + block 2 9 768 64 + block 2 9 832 64 + block 2 9 896 64 + block 2 9 960 64) +
  (block 2 10 0 64 + block 2 10 64 64 + block 2 10 128 64 + block 2 10 192 64 + block 2 10 256 64 + block 2 10 320 64 + block 2 10 384 64 + block 2 10 448 64 + block 2 10 512 64 + block 2 10 576 64 + block 2 10 640 64 + block 2 10 704 64 + block 2 10 768 64 + block 2 10 832 64 + block 2 10 896 64 + block 2 10 960 64) +
  (block 2 11 0 64 + block 2 11 64 64 + block 2 11 128 64 + block 2 11 192 64 + block 2 11 256 64 + block 2 11 320 64 + block 2 11 384 64 + block 2 11 448 64 + block 2 11 512 64 + block 2 11 576 64 + block 2 11 640 64 + block 2 11 704 64 + block 2 11 768 64 + block 2 11 832 64 + block 2 11 896 64 + block 2 11 960 64) +
  (block 2 12 0 64 + block 2 12 64 64 + block 2 12 128 64 + block 2 12 192 64 + block 2 12 256 64 + block 2 12 320 64 + block 2 12 384 64 + block 2 12 448 64 + block 2 12 512 64 + block 2 12 576 64 + block 2 12 640 64 + block 2 12 704 64 + block 2 12 768 64 + block 2 12 832 64 + block 2 12 896 64 + block 2 12 960 64) +
  (block 2 13 0 64 + block 2 13 64 64 + block 2 13 128 64 + block 2 13 192 64 + block 2 13 256 64 + block 2 13 320 64 + block 2 13 384 64 + block 2 13 448 64 + block 2 13 512 64 + block 2 13 576 64 + block 2 13 640 64 + block 2 13 704 64 + block 2 13 768 64 + block 2 13 832 64 + block 2 13 896 64 + block 2 13 960 64) +
  (block 2 14 0 64 + block 2 14 64 64 + block 2 14 128 64 + block 2 14 192 64 + block 2 14 256 64 + block 2 14 320 64 + block 2 14 384 64 + block 2 14 448 64 + block 2 14 512 64 + block 2 14 576 64 + block 2 14 640 64 + block 2 14 704 64 + block 2 14 768 64 + block 2 14 832 64 + block 2 14 896 64 + block 2 14 960 64) +
  (block 2 15 0 64 + block 2 15 64 64 + block 2 15 128 64 + block 2 15 192 64 + block 2 15 256 64 + block 2 15 320 64 + block 2 15 384 64 + block 2 15 448 64 + block 2 15 512 64 + block 2 15 576 64 + block 2 15 640 64 + block 2 15 704 64 + block 2 15 768 64 + block 2 15 832 64 + block 2 15 896 64 + block 2 15 960 64)

theorem exact_sum : fullSum = (1728 : Int) := by
  unfold fullSum
  rw [input0, input1, input2, input3, input4, input5, input6, input7, input8, input9, input10, input11, input12, input13, input14, input15]
  rfl

#print axioms exact_sum
