# Vector–matrix products over F_2 need exactly nc AND gates: ⟨1,2,4⟩ = 8 and ⟨1,3,3⟩ = 9

## The question

Model: XOR-AND circuits over F_2 (fan-in-2 AND; XOR and the constant 1 free). Every AND input is an affine combination of inputs and earlier AND outputs. The circuit must compute the function exactly at every point. L(F) is the least number of AND gates (the multiplicative complexity). ⟨a, n, c⟩ is the product of an a×n matrix X and an n×c matrix Y.

The public table of matrix-product formats in https://github.com/xennygrimmato/math (file `tools/mc222/README_formats.md`, by V. Tulsyan, last changed 2026-11-28; checked 2026-12-03) lists these as open:

- MC(⟨1,2,4⟩) as "7 or 8";
- MC(⟨1,3,3⟩) as "6 to 9".

Both brackets come from SAT refutations of smaller counts and found circuits.

## Result

Theorem. For all a, n, c ≥ 1, L(⟨a, n, c⟩) ≥ n(a + c − 1).

Corollary. L(⟨1, n, c⟩) = nc for all n, c ≥ 1. The naive circuit attains it. In particular:

- L(⟨1,2,4⟩) = 8;
- L(⟨1,3,3⟩) = 9;
- L(⟨1,2,3⟩) = 6, a value already in the same table.

For n×n matrices the theorem gives 2n² − n. A sharper bound for all a, n, c, namely n(a + c − 1) + min(a, c) − 1, is in the entry `matmul-2x2-and-count-7-hand-proof`.

For rectangular shapes, always also compare with the trivial bound ac: the ac outputs are linearly independent modulo affine functions, so L ≥ ac. The useful form is max(ac, n(a + c − 1)).

## Proof

Lemma (substitution). Split the variables into v = (v_1, …, v_t) and y. Let F be a set of functions of y alone, of any degree. Let f_1, …, f_q have the form f_r = Σ_j v_j ℓ_{r,j}(y) + ψ_r(y) + (an affine function of v), where:

- the ℓ_{r,j} are homogeneous linear forms;
- the coefficient vectors (ℓ_{1,j}, …, ℓ_{q,j}), j = 1..t, are linearly independent.

Then L(F ∪ {f_1, …, f_q}) ≥ L(F) + t.

Proof. Induction on t. In an optimal circuit, some AND gate has a v-variable in an input. If no gate did, every f_r would be (function of y) + (affine in v). Then f_r(v + e_1, y) − f_r(v, y) = ℓ_{r,1}(y) would be constant for every r, which contradicts independence.

Take the first such gate. Its input reads v_1 + Σ_{j≥2} a_j v_j + φ(y), after renaming, where φ depends only on y and earlier, v-free gates. Substitute v_1 := Σ a_j v_j + φ(y). This kills the gate and leaves the functions in F unchanged. Each f_r keeps the required shape:

- the new coefficient vectors are the old ones plus a_j times the first, so they are still independent;
- φ ℓ_{r,1} is absorbed into ψ_r.

Induction finishes the proof.

Theorem. The outputs are (XY)_ik = Σ_j x_ij y_jk. Add the outputs in two stages, as follows.

1. For k = 1, …, c, add (XY)_1k. Substitute the n variables y_1k, …, y_nk of column k of Y. They do not occur in the outputs added so far. Their coefficients x_11, …, x_1n are distinct variables, hence independent. No product of two substituted variables occurs. Each step gives +n, for nc in total.
2. For i = 2, …, a, add the c outputs of row i together, (XY)_i1, …, (XY)_ic. Substitute the n variables x_i1, …, x_in of row i of X. They do not occur in earlier outputs. The coefficient vector of x_ij is (y_j1, …, y_jc), and these are independent for j = 1..n because they use disjoint variables. Each step gives +n.

Total: nc + n(a − 1) = n(a + c − 1). For a = 1, the naive circuit uses exactly nc AND gates. ∎

Ceiling. Each substitution removes one variable. So this argument never gives more than the number of inputs, n(a + c).

## Verification

`python3 verify.py` (standard library, under 1 s) checks:

- every hypothesis of the lemma along the chain above, for all 1 ≤ a, n, c ≤ 5;
- the naive circuits for ⟨1,2,4⟩ and ⟨1,3,3⟩ on all inputs.

The proof itself needs no computer. Output: `verify.out`.

## Prior and related work

- In the bilinear model, the rank of ⟨1, n, c⟩ is nc (classical). The bilinear model is restricted. The unrestricted circuit model here allows products of arbitrary affine combinations, reuse of nonlinear values, and x² = x. In this model the two values above were listed as open in the xennygrimmato/math table, which computed ⟨1,2,3⟩ = 6 by computer search.
- The method is classical gate elimination by substitution, as used by Mirwald and Schnorr (TCS 102, 1992) for quadratic forms. An expert would see this argument at once. The interest here is only that it settles two entries of a public table.
- Search: on 2026-12-03 we ran web searches for public terms (multiplicative complexity, matrix multiplication, GF(2), AND gates, vector-matrix, unrestricted). We also read the commit history of the table, whose last change to these files was 2026-11-28. In this search we found no earlier statement of these exact values in the unrestricted model. This is not a claim of priority.

## Check status

Checked by AI models of two different families (same-family adversarial check and cross-family check); not peer-reviewed; no human has reviewed it.
