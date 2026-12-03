# 2×2 by 2×c matrix multiplication over F_2 needs exactly 3c + 1 AND gates (so ⟨2,2,3⟩ = 10, below its bilinear rank 11)

## The question

Model: XOR-AND circuits over F_2 (fan-in-2 AND; XOR and the constant 1 free). Every AND input is an affine combination of inputs and earlier AND outputs. The circuit must compute the function exactly at every point. L(F) is the least number of AND gates (the multiplicative complexity). ⟨a, n, c⟩ is the product of an a×n and an n×c matrix.

The public table of matrix-product formats in https://github.com/xennygrimmato/math (file `tools/mc222/README_formats.md`, by V. Tulsyan, last changed 2026-11-28; checked 2026-12-03) states two things:

- it lists MC(⟨2,2,3⟩) as "8 to 11", with the open question whether it is 11;
- it remarks: "No format has MC strictly below its bilinear rank."

It also asks, as an open question, whether MC equals bilinear rank for all small matrix formats.

## Result

Theorem. For every c ≥ 1, L(⟨2, 2, c⟩) = L(⟨c, 2, 2⟩) = 3c + 1. For c = 3, 4, 5, 6 this gives 10, 13, 16, 19.

The bilinear rank of ⟨2, 2, c⟩ over F_2 is ⌈7c/2⌉ for c ≥ 2 (Hopcroft–Kerr; 11 for c = 3). So for every c ≥ 3, the AND count is strictly below the bilinear rank, by exactly ⌈c/2⌉ − 1. The value is the same in three models: commutative quadratic algorithms, quadratic circuits computing the function, and general XOR-AND circuits.

More generally, for all c, n ≥ 1, L(⟨2, n, c⟩) ≥ (c + 1)n + c − 1. The same holds for ⟨c, n, 2⟩, by transposition.

## Proof

Upper bound (from the literature). A. Rosowski, "Fast Commutative Matrix Algorithm", arXiv:1904.07683v2, Theorem 2, gives a division-free commutative algorithm over any commutative ring. With inner dimension 2 it reads:

- c_i1 = a_i1(b_11 + a_i2) + a_i2(b_21 − a_i1);
- for j ≥ 2, c_ij = (a_i1 + b_2j)(a_i2 + b_11 + b_1j) − a_i1(b_11 + a_i2) − b_2j(b_11 + b_1j).

The distinct products number 2 + 2 + (c − 1) + 2(c − 1) = 3c + 1. Over F_2 each product is one AND gate.

Lower bound. Notation:

- f_C(X, Y) = Σ_{i,k} C_ik (XY)_ik for C ∈ F_2^{2×c};
- F_K = (f_C)_{C ∈ K};
- K = W^⊥ under ⟨C, D⟩ = Σ C_ik D_ik.

Call W "clean" if there is no ψ ≠ 0 with F_2^2 ⊗ ψ ⊂ W. Equivalently, no nonzero ψ satisfies Cψ = 0 for every C ∈ K.

Lemma S (substitution, several outputs). Split the variables into v = (v_1, …, v_m) and y. Let F be functions of y alone. Let g_q = Σ_i v_i ℓ_{q,i}(y) + ψ_q(y), where the ℓ are homogeneous linear forms and the vectors (ℓ_{1,i}, …, ℓ_{r,i}), i = 1..m, are linearly independent. Then L(F ∪ {g_q}) ≥ L(F) + m.

Proof. Take the first AND gate in which a v-variable occurs. Solve its v-input for one v_i and substitute; the gate disappears. The shape of the g_q and the independence are preserved. Induct on m.

Lemma D (last gate). If K ≠ 0 and n ≥ 1, there is a hyperplane K′ of K with L(F_K) ≥ 1 + L(F_{K′}).

Proof. The last AND gate feeds only outputs. Its coefficient is a linear functional on K, and its kernel is computed without the gate. K′ is determined by the circuit, not chosen by us.

Change of basis. f_{PCR}(X, Y) = f_C(P^T X, Y R^T), and invertible linear changes of the inputs are free.

Theorem G. Let c, n ≥ 1, 0 ≤ t ≤ c − 1, and let W ⊂ F_2^{2×c} be clean of dimension t. Then L(F_{W^⊥}) ≥ G(c, t) := (c + 1)n + c − 1 − t.

The case t = 0 is the general lower bound above. With n = 2 it gives 3c + 1.

Proof. Induction on c, and for fixed c downward on t. Write K = W^⊥.

Step M (adding a block of columns). Let Ψ ⊂ F_2^c be an e-dimensional subspace with no nonzero ψ ∈ Ψ killed by all of K. Choose a basis of F_2^c whose first e vectors span Ψ, and substitute the n·e variables of Y in those columns. Then L(F_K) ≥ L(F_{K ∩ M_Ψ}) + en, where M_Ψ = {C : CΨ = 0}.

This follows from Lemma S:
- the functions in K ∩ M_Ψ do not involve the substituted variables;
- the coefficients x_j^T C β_k are homogeneous linear forms in X;
- the coefficients are independent, because a dependency would produce ψ ∈ Ψ with Kψ = 0.

c = 1. Then t = 0, and the two outputs are inner products on disjoint X-rows. Their coefficient vectors are independent, so L ≥ 2n = G(1, 0).

Case (a): W contains a rank-1 element uψ^T. Since W is clean, W ∩ (F_2^2 ⊗ ψ) is 1-dimensional. Set:

- W⁺ = W + F_2^2 ⊗ ψ, of dimension t + 1;
- Ψ = {ψ′ : F_2^2 ⊗ ψ′ ⊂ W⁺}, which contains ψ and has dimension e with 2e ≤ t + 1.

Restricting to the remaining c − e columns turns K ∩ M_Ψ = (W⁺)^⊥ into the family for a clean space of dimension t + 1 − 2e ≤ (c − e) − 1 in F_2^{2×(c−e)}. Cleanness holds by the maximality of Ψ. Step M and the induction hypothesis give:

en + G(c − e, t + 1 − 2e) = G(c, t) + (e − 1) ≥ G(c, t).

Case (b): no rank-1 element, and t ≤ c − 2. Lemma D gives some D ∉ W with L(F_K) ≥ 1 + L(F_{(W + ⟨D⟩)^⊥}). The space W + ⟨D⟩ is clean, whatever D is. Otherwise a 2-dimensional F_2^2 ⊗ ψ would meet the hyperplane W nontrivially, which would put a rank-1 element in W. Since dim(W + ⟨D⟩) = t + 1 ≤ c − 1, induction gives 1 + G(c, t + 1) = G(c, t).

Case (c): no rank-1 element, and t = c − 1 (c ≥ 2). For u ∈ F_2^2∖0, the map D ↦ u^T D is injective on W, so the space (u^T W)^⊥ is spanned by a single vector a_u. If two of the three a_u coincide, then all three coincide. Two subcases:

- All equal (a). Then F_2^2 ⊗ a ⊂ K. The two outputs f_{e_1 a^T} and f_{e_2 a^T} give 2n. Step M with Ψ = a^⊥ adds (c − 1)n. The total is (c + 1)n = G(c, c − 1).
- Pairwise distinct. Solving a linear system gives v ≠ 0 with v ∉ ⟨a_1⟩ and C_1 = u_2 a_1^T + u_1 v^T ∈ K. After a change of basis, E_11 ∈ K and E_21 + E_12 ∈ K. Then:
  - f_{E_11} gives n;
  - adding f_{E_21+E_12} = Σ_j (x_2j y_j1 + x_1j y_j2) with substituted variables (x_2j, y_j2)_j gives +2n. There is no product of two substituted variables, because the coefficient of E_22 is 0, and the coefficients y_j1, x_1j are distinct variables;
  - Step M on the remaining c − 2 columns adds (c − 2)n.

  The total is (c + 1)n = G(c, c − 1).

The cases are exhaustive. ∎

The condition t ≤ c − 1 is needed. For c = 2 and W = ⟨E_11, E_22⟩, K consists of two disjoint inner products with L = 2n < G(2, 2) = 3n − 1 when n ≥ 2.

## Verification

`python3 verify.py` (standard library, about 60 s) checks:

- Rosowski's 3c + 1-gate circuits over F_2 on all inputs, for c = 1..6;
- for c ≤ 4, over every clean W of dimension ≤ c − 1, the structural facts that the case analysis uses:
  - the bounds on e in case (a);
  - cleanness of W + ⟨D⟩ for every D in case (b);
  - existence of the required elements of K in both subcases of (c).

  For c = 3 the "all equal" subcase occurs for exactly 14 spaces. This is the configuration where a naive one-direction-at-a-time argument fails, and the proof handles it with Step M.

The proof itself needs no computer. Output: `verify.out`.

## Prior and related work

- Upper bound: Rosowski (arXiv:1904.07683, Theorem 2, division-free). In characteristic ≠ 2, Waksman (1970) gave 3c + 1 with division by 2, and Winograd gave 3c + 2.
- Lower bounds in restricted models: Ja'Ja' (STOC 1979, DOI 10.1145/800135.804413, Theorem 3.1) proves 3c multiplications for 2×2 by 2×c in the commutative model. We did not confirm whether his proof covers characteristic 2. Hopcroft–Kerr give the bilinear rank ⌈7c/2⌉. Alekseev–Nazarov (2019, DOI 10.3103/s0278641919040022) give bilinear-rank bounds over finite fields.
- Over F_2, a commutative quadratic algorithm is a special case of an XOR-AND circuit. So the lower bound here also gives 3c + 1 in the F_2 commutative model, one more than Ja'Ja''s 3c, and it closes the gap to Rosowski's upper bound. It says nothing about other fields.
- That some format has AND count below bilinear rank follows from Rosowski's algorithm and the Hopcroft–Kerr rank alone. The new part is the matching lower bound, which gives the exact value.
- Search: on 2026-12-03 we ran web searches for public terms (multiplicative complexity, commutative complexity, 2×2 by 2×n, AND gates, GF(2), lower bound 3n+1, Waksman optimal). We also looked at the OpenAlex and Semantic Scholar citers of Ja'Ja' 1979 and of Rosowski, by title, and read the xennygrimmato/math table and its history. In this search we found no earlier lower bound or exact value for this family in the XOR-AND circuit model. Not read: the 2023 follow-up of Alekseev–Nazarov (DOI 10.3103/S0278641923040155) and the book chapter "Commutative Matrix Multiplication Algorithms" (DOI 10.1007/978-3-031-76930-6_2). This is not a claim of priority.

## Check status

Checked by AI models of two different families (same-family adversarial check and cross-family check); not peer-reviewed; no human has reviewed it.
