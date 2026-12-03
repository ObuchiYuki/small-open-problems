# A computer-free proof that 2×2 matrix multiplication over F_2 needs 7 AND gates

## The question

Model: XOR-AND circuits over F_2 (fan-in-2 AND; XOR and the constant 1 free). Every AND input is an affine combination of inputs and earlier AND outputs. The circuit must compute the function exactly at every point. Write L(F) for the least number of AND gates for F (the multiplicative complexity).

The value L(2×2 matrix multiplication over F_2) = 7 was first published by Vaibhav Tulsyan:

- "The multiplicative complexity of 2×2 matrix multiplication over F_2 is seven", note dated 26 November 2026, in the public repository https://github.com/xennygrimmato/math (`docs/mc222-note.pdf`; tools in `tools/mc222/`).

Tulsyan's proof reduces the problem to a finite case analysis using hand lemmas. It then closes that case analysis by exhaustive search, SAT (with LRAT certificates) and Lean. The note asks, as an open question (`research/mm/paper-mc222/main.tex`, line 357):

> "Is there a human-readable proof of Theorem [main] …?"

This entry gives such a proof. It is short and uses no computer. Before Tulsyan's note, the value was listed as open ("6 or 7") on Slop Dealer Research, MF-149 and MF-180: https://slopdealer.com/research/papers/mf-149/ , https://slopdealer.com/research/papers/mf-180/ .

## Result

Theorem. Every XOR-AND circuit over F_2 that computes the product XY of two 2×2 matrices (8 input bits, 4 output bits) has at least 7 AND gates. Strassen's algorithm, read over F_2, uses 7. So L = 7.

More generally, the same method gives the following lower bound for the product of an a×n and an n×c matrix, for all a, n, c ≥ 1:

L(⟨a, n, c⟩) ≥ n(a + c − 1) + min(a, c) − 1.

For n×n matrices this is 2n² − 1. The bound fails if a dimension is 0.

## Proof

Notation. For a 2×2 matrix C, let f_C(X, Y) = Σ_{i,k} C_ik (XY)_ik. For a subspace K of matrices, F_K = (f_C)_{C ∈ K}. Computing F_K means computing f_C for a basis of K.

Lemma 1 (substitution). Split the input variables into v = (v_1, …, v_t) and y. Let F be a set of functions of y alone, of any degree. Let f = Σ_j v_j ℓ_j(y) + ψ(y) + (an affine function of v), where ℓ_1, …, ℓ_t are linearly independent homogeneous linear forms in y and ψ is arbitrary. Then L(F ∪ {f}) ≥ L(F) + t. The same holds for several functions f_1, …, f_q of this shape, provided the coefficient vectors (ℓ_{1,j}, …, ℓ_{q,j}), j = 1..t, are linearly independent.

Proof. Induction on t. Take an optimal circuit. Some AND gate has a v-variable in one of its inputs. If none did, every gate would be a function of y alone. Then f(v + e_1, y) + f(v, y) = ℓ_1(y) would be constant, which contradicts independence.

Take the first such gate in topological order. One of its inputs has the form v_1 + (a combination of other v_j) + φ(y), after renaming. Here φ involves only y and earlier gates, which depend on y alone. Substitute v_1 := Σ a_j v_j + φ(y) everywhere. This makes that input 0, so the gate disappears and t − 1 v-variables remain.

The substituted f still has the required shape:
- φ(y)ℓ_1(y) is absorbed into ψ;
- the new coefficients ℓ_j + a_j ℓ_1 are still independent;
- F is unchanged.

So the circuit for the restricted functions has one fewer AND gate, and induction gives the claim.

Lemma 2 (last gate). Suppose a circuit with s ≥ 1 AND gates computes 4 output functions. Then for some nonzero 2×2 matrix D, the 3 outputs f_C with C ∈ K = D^⊥ = {C : Σ C_ik D_ik = 0} can be computed with s − 1 AND gates.

Proof. The last AND gate feeds only output XORs. Its coefficients in the 4 outputs give a linear functional D on output combinations. The combinations in ker D do not use this gate. If D = 0, take any hyperplane.

Lemma 3 (change of basis). Replacing X by P^T X and Y by Y R^T, with P and R invertible, is free (XOR only). It turns f_C into f_{PCR}. So K = D^⊥ may be replaced by the corresponding space for P^{−T} D R^{−T}. Hence one may assume D = E_11 (rank 1) or D = I (rank 2).

Main argument. Let s be the minimum. Lemma 2 gives a 3-dimensional K = D^⊥ whose outputs are computed with s − 1 gates. It remains to show that these 3 outputs need at least 6 AND gates.

Case D = E_11. Then K = span{E_12, E_21, E_22}. Write (XY)_ik = x_i1 y_1k + x_i2 y_2k.

- (XY)_22 = x_21 y_12 + x_22 y_22. Apply Lemma 1 with v = (x_21, x_22) and coefficients y_12, y_22, which are independent. This gives ≥ 2.
- Add (XY)_12 = x_11 y_12 + x_12 y_22. Take v = (x_11, x_12), which do not occur in (XY)_22, with coefficients y_12, y_22. This adds 2, for a total of ≥ 4.
- Add (XY)_21 = x_21 y_11 + x_22 y_21. Take v = (y_11, y_21), which do not occur before, with coefficients x_21, x_22. This adds 2, for a total of ≥ 6.

Case D = I. Then K = span{E_12, E_21, E_11 + E_22}.

- (XY)_12 alone needs ≥ 2, as above.
- Add the trace (XY)_11 + (XY)_22 = x_21 y_12 + x_22 y_22 + x_11 y_11 + x_12 y_21. Take v = (x_21, x_22, y_11, y_21), the second row of X and the first column of Y. None of these occurs in (XY)_12 = x_11 y_12 + x_12 y_22. No product of two v-variables appears, because the cross term (XY)_21 has coefficient 0 in the trace. The coefficients y_12, y_22, x_11, x_12 are distinct variables, so they are independent. This adds 4, for a total of ≥ 6.

In both cases s − 1 ≥ 6, so s ≥ 7. ∎

Upper bound. Strassen's seven products work over any ring. Over F_2, all signs disappear.

General bound (same method).

Lemma 2' (last t gates). If s gates compute r outputs and 0 ≤ t ≤ min(r, s), then some codimension-t space of output combinations is computed with s − t gates. The proof is to take the left kernel of the coefficient matrix of the last t gates.

Claim. If K ⊂ F_2^{a×c} has codimension t < min(a, c), then L(F_K) ≥ n(a + c − 1).

Proof of the claim. Let π be the quotient map onto Q = F_2^{a×c}/K. Build subspaces U ⊂ F_2^a and V ⊂ F_2^c such that F_{K ∩ (U⊗V)} needs ≥ n(dim U + dim V − 1) gates.

- Start. The map v ↦ π(u_0⊗v) has a kernel of dimension ≥ c − t ≥ 1, so some u_0⊗v_0 lies in K. This is an inner product of length n, so it needs ≥ n.
- Single step. Suppose that for some u ∉ U and c_0 ∈ V∖0, the element u⊗c_0 lies in K modulo U⊗V. Change basis so that u is a new row. Lemma 1, applied to the n variables of that row of X, gives +n. Columns are handled symmetrically.
- Simultaneous step. If no single step exists, then U ≠ F_2^a and V ≠ F_2^c (otherwise a kernel-dimension count gives a single step). Fix u ∉ U and b_0 ∈ U∖0. The maps c' ↦ π(u⊗c') on V and v ↦ π(b_0⊗v) on F_2^c/V are injective into Q/π(U⊗V), with images of dimensions dim V and c − dim V. These images meet, because c > t. This gives an element u⊗c_0 + b_0⊗v + C_0 in K whose cross term u⊗v has coefficient 0. Lemma 1, applied to one row of X and one column of Y together (2n variables, distinct-variable coefficients), gives +2n.
- End. The steps continue until U⊗V is the whole space.

Lemma 2' with t = min(a, c) − 1, applied to an optimal circuit (s ≥ ac > t), then gives L(⟨a, n, c⟩) ≥ n(a + c − 1) + min(a, c) − 1.

## Verification

`python3 verify.py` (standard library, under 1 s) checks:

- Strassen over F_2 on all 256 inputs;
- that the 15 nonzero D fall into the two orbits used in Lemma 3;
- for both cases, every hypothesis of Lemma 1 in each step, and the total of 6;
- by brute force, that the length-2 inner product has no 1-AND circuit (the base case).

The proof itself needs no computer. Output: `verify.out`.

## Prior and related work

- Tulsyan (above) first published the value 7, on 2026-11-26, by a computer-assisted proof. Credit for the value belongs there. This entry provides only a computer-free proof, answering the question stated in that note.
- Hopcroft and Kerr (1971) proved 7 multiplications in the bilinear (noncommutative) model. That is a restricted model: AND gates of linear forms in X times linear forms in Y. The unrestricted circuit model here allows products of arbitrary affine combinations, reuse of nonlinear values, and x² = x.
- Lemma 1 is the classical gate-elimination by substitution, in the form used by Mirwald and Schnorr (TCS 102, 1992) for quadratic forms. Lemma 2 is standard.
- Search: on 2026-12-03 we searched the web for public terms (multiplicative complexity, 2×2 matrix multiplication, GF(2), AND gates, unrestricted, human-readable proof). We read the xennygrimmato/math commit history: its last change to the matrix-multiplication files was 2026-11-28, and the open question is still there. We also checked OpenAlex-indexed Zenodo/arXiv deposits. In this search we found no earlier computer-free proof. This is not a claim of priority.

## Check status

Checked by AI models of two different families (same-family adversarial check and cross-family check); not peer-reviewed; no human has reviewed it.
