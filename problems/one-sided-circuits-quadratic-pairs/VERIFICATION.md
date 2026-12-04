# Verification of the fixed general-circuit example

This AI-assisted verification concerns only the fixed four-variable, five-AND circuit described in Yuki Obuchi's problem README and checked in Part 3 of verify.py at commit `64f6df18da4575d47e88ebd75b8adac3614f2774`.

`independent_check.py` independently evaluates the circuit over all 16 inputs and 4^5 linearization branches using Python standard-library exact arithmetic. When a gate input references an earlier gate, it uses that gate's replacement output in the linearized evaluation; branch bits have the same ordering as in the original verifier. The output ANF degrees are 2, 2, and 1. The signed sums are 2048, 1152, and 1728 out of 16384, giving average biases 1/8, 9/128, and 27/256. Their product is 243/262144 = (243/256) 4^-5 < 4^-5. This is the product of the average biases, not the average of pointwise products. The original verifier checks that all three output degrees are at most 2 and confirms the same average biases and product.

The Lean 4.36.0 core files use no Mathlib. `OneSidedQuadraticPairs.lean` checks the ANF degree bound and a small sample block. `Bias0.lean`, `Bias1.lean`, and `Bias2.lean` separately prove their respective signed sums using 256 consecutive 64-branch blocks, grouped over the 16 inputs. Each file defines its complete sum explicitly in that grouped form. `BiasArithmetic.lean` proves the bias equalities and strict product inequality for the resulting integer constants. The conclusion combines the three separate file theorems by checking agreement of the constants; **the files are not joined by a cross-file Lean theorem**. Their common circuit definitions were checked to match exactly. The checker reported `propext` for the degree and bias theorems and no axioms for the arithmetic theorem; it did not report `sorryAx`. The bias and arithmetic logs are included. The three bias checks took 63.4, 101.8 and 204.8 seconds respectively; the last exceeded three minutes.

This example shows that the average-bias product bound cannot be extended to general circuits. It does not formalize the one-sided theorem and is not a counterexample to Mirwald–Schnorr Theorem 4.6 or to the inequality L(f1)+L(f2)+L(f1 xor f2) <= 2s for general circuits. The latter inequality is not formalized here.

## Reproduction

Place the additional files alongside the original `verify.py`, then run:

```sh
python3 independent_check.py
python3 verify.py
lean OneSidedQuadraticPairs.lean
lean Bias0.lean
lean Bias1.lean
lean Bias2.lean
lean BiasArithmetic.lean
```

The original verifier executes additional checks. The Lean files are checked separately, not imported into one combined proof. The `fullSum` definitions are direct grouped enumerations: x=0..15, with branch indices 0..1023 partitioned consecutively into blocks of 64. No separate theorem equating this grouped definition to an independently defined ungrouped summation is claimed.