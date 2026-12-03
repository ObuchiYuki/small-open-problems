# Quadratic maps over F_2 whose AND complexity is below their one-level complexity: MC 7 < qMC 8 with no rank-2 element, and qMC(F5 ⊕ F5) = 14 against MC ≤ 12

## The question

For a map whose coordinates are quadratic over F_2, is a one-level circuit (every AND multiplies two affine functions of the inputs) always optimal among all XOR-AND circuits? Mirwald and Schnorr (TCS 102 (1992) 307–328) proved this for one quadratic form, stated it for pairs, and left larger families open (their Section 5). Boyar and Find ([arXiv:1407.6169](https://arxiv.org/abs/1407.6169), TCS 2018, Section 4) repeat it as open: "It is still not known whether this is true for (n,m)-functions in general."

An earlier note by the same author ([Six AND Gates Beat Seven](https://doi.org/10.5281/zenodo.24525440), repository [ObuchiYuki/quadratic-mc-gap](https://github.com/ObuchiYuki/quadratic-mc-gap)) gave a 6-variable, 5-output map F5 with MC(F5) = 6 < 7 = qMC(F5). This entry extends that example in two directions:

- the gap survives a natural extra hypothesis (the output span has no nonzero element of rank ≤ 2), which rules out the mechanism used by F5;
- for two disjoint copies of F5, the gap is at least 2, and for three copies at least 1 with a larger one-level cost.

## Definitions

All arithmetic is over F_2; "+" is XOR.

- XOR-AND circuit: inputs x_1, …, x_n and the constant 1. Each AND gate has fan-in 2; each of its inputs is an XOR of variables, the constant 1 and outputs of earlier AND gates. XOR is free. Outputs are XORs of variables, constants and AND gates. The circuit must compute the map as a function on all 2^n points. Depth and degree are unrestricted.
- MC(F): the least number of AND gates of an XOR-AND circuit computing F.
- qMC(F), for F with coordinates of degree ≤ 2: the least number of AND gates of a one-level circuit (each AND multiplies two affine functions of the variables; outputs are XORs of these products and affine functions). In Mirwald–Schnorr's notation, for quadratic forms, L = MC and L_1 = qMC.
- For f of degree ≤ 2, its class modulo affine functions is its alternating (polar) form B_f. rk(f) is the rank of B_f (always even). A product of two affine functions has rk 0 or 2, and every class of rk 2 is the class of a product ("product class"). There are (2^n − 1)(2^n − 2)/6 product classes in n variables: 651 for n = 6 and 10,795 for n = 8.
- W(F): the span of the coordinates of F modulo affine functions; D = dim W(F).
- Fact Q (standard). qMC(F) is the least m such that W(F) lies in the span of m product classes. Equivalently, it is the least dimension of a space U ⊇ W(F) that is spanned by the product classes it contains.

## The objects

F5 (6 variables, 5 outputs):

    g1 = (x2+x3+x4)(x1+x2+x3+x4),   g2 = (x1+x4)(x3+x4),   g3 = (x1+x2+x4)(x1+x3+x4)
    a  = g1+g2+x2+x3+x5,            b  = g3+1+x1+x2+x6
    g4 = a·b,   g5 = (a+1+x2+x4)(b+x1+x3+x4),   g6 = (a+1+x4)(b+1+x1+x2+x4)
    F5 = (g1, g2, g3, g4+g5, g4+g6).

The gates g4, g5, g6 have degree 3, but f4 = g4 + g5 and f5 = g4 + g6 have degree 2:

    f4 = 1+x1+x2+x3+x1x3+x2x3+x4+x1x4+x3x4+x1x5+x3x5+x4x5+x6+x2x6+x4x6,
    f5 = x1+x1x3+x2x3+x1x4+x5+x1x5+x2x5+x4x5+x6+x4x6.

The quadratic part of F5 is the map Q of the earlier note; the outputs differ from it only by affine functions, which change neither MC nor qMC.

F′ (8 variables x1..x6, y1, y2): F′ = (g1 + y1y2, g2 + y1y2, g3 + y1y2, f4, f5).

F5 ⊕ F5: two copies of F5 on disjoint sets of variables (12 variables, 10 outputs).

## Result

Lemma R. If W(F) contains no nonzero element of rank ≤ 2, then MC(F) ≥ min(qMC(F), D + 2). The hypothesis is needed: F5 has D = 5 and MC(F5) = 6 < 7 = min(qMC(F5), D + 2).

Theorem 1. For F′:
(i) W(F′) has dimension 5 and no nonzero element of rank ≤ 2. Its 31 nonzero elements have ranks 4, 6 and 8, with multiplicities 12, 13 and 6.
(ii) MC(F′) = 7.
(iii) qMC(F′) = 8.

So F′ satisfies the hypothesis of Lemma R and still has MC < qMC.

Theorem 2. qMC(F5 ⊕ F5) = 14, while MC(F5 ⊕ F5) ≤ 12. Hence qMC − MC ≥ 2 for F5 ⊕ F5. The exact value of MC(F5 ⊕ F5) is not determined; if it is below 12, the gap is larger than 2.

Theorem 3 (general form). Let W_1, W_2 be spaces of quadratic classes on disjoint sets of variables, of dimensions D_1, D_2. Suppose qMC(W_i) ≥ D_i + 2, and the span T_i of the elements of rank ≤ 2 of W_i has codimension ≥ 2 in W_i. Then qMC(W_1 ⊕ W_2) ≥ D_1 + D_2 + 4. Consequence: three disjoint copies of F5 have qMC ≥ 19 > 18 ≥ MC.

Facts about F5 used above (all recomputed by `verify.py`): qMC(F5) = 7; MC(F5) ≤ 6 (the circuit above); the nonzero elements of W(F5) have ranks 2, 4, 6 with multiplicities 3, 16, 12; the three rank-2 elements are exactly g1, g2, g3, so T = ⟨g1, g2, g3⟩ has dimension 3 and codimension 2 (fact F2). MC(F5) = 6 exactly also follows: five gates would have to span W(F5), all would be quadratic, and Lemma F below would give qMC(F5) ≤ 5.

What is not claimed:

- the exact value of MC(F5 ⊕ F5);
- any gap for four or more copies. Applying Theorem 3 to three copies and a fourth gives only qMC ≥ 24 and MC ≤ 24;
- Lemma R does not force a gap. It only says that if qMC is larger than D + 2, then MC is at least D + 2.

## Proof

### Lemma F (circuits whose gates all have degree ≤ 2)

Product lemma. If a, b and ab all have degree ≤ 2, then ab ∈ span(a, b) + (one product class) + Aff.
Proof: put A = ab, B = a + ab, C = b + ab. All three have degree ≤ 2, and their pairwise products are 0 (for example A·B = ab + ab = 0), so their supports are disjoint. A function of degree ≤ 2 whose rank is 2h ≥ 4 has weight at least 2^{n−1} − 2^{n−h−1} ≥ 3·2^{n−3}: in a symplectic basis it is Σ_{i ≤ h} x_i y_i plus an affine function, whose character sum has absolute value at most 2^{n−h}. If A, B and C all had rank ≥ 4, their supports would total at least 9·2^{n−3} > 2^n. So one of them has rank ≤ 2, which is the claim.

Lemma F. If every AND gate of a circuit with c ANDs computes a function of degree ≤ 2, then there are products p_1, …, p_c with every gate in span(p_1, …, p_c) + Aff. Hence the outputs have a one-level circuit with c ANDs. Proof: induction on the gates. The inputs of gate k lie in span(p_1, …, p_{k−1}) + Aff, and the product lemma adds one product class.

### Proof of Lemma R

Let C compute F with t ANDs, gates g_1, …, g_t in topological order. Let G be the span of the gates modulo Aff and G_2 its subspace of classes of degree ≤ 2. Outputs are XORs of gates and affine functions, so W ⊆ G_2 and dim G ≤ t.

- If every gate has degree ≤ 2, then t ≥ qMC(F) by Lemma F.
- Otherwise, let g_{k0} be the first gate that is not affine. Its inputs are affine, because all earlier gates are. So g_{k0} is a product of rank exactly 2, and its class lies in G_2 but, by hypothesis, not in W. So dim G_2 ≥ D + 1. Some later gate has degree ≥ 3; it lies in G but outside G_2, so dim G ≥ D + 2 and t ≥ D + 2. ∎

(The gate of degree ≥ 3 and the rank-2 gate are different gates: the first non-affine gate always has degree 2.)

### Proof of Theorem 1

(i) A general element of W(F′) is w + φ(w)·y1y2, with w ∈ W(F5) and φ the linear functional with φ(g1) = φ(g2) = φ(g3) = 1, φ(f4) = φ(f5) = 0. The alternating form is block-diagonal, so the rank is rk(w) + 2φ(w). The rank-2 elements of W(F5) are exactly g1, g2, g3 (fact F2), where φ = 1, so they become rank 4. All other nonzero elements already have rank ≥ 4. Direct computation gives the distribution {4: 12, 6: 13, 8: 6}.

(ii) Upper bound: the 6-gate circuit for F5 plus the gate g7 = y1·y2, with outputs g1+g7, g2+g7, g3+g7, g4+g5, g4+g6. Lower bound: setting y = 0 maps product classes to product classes or to 0, and maps W(F′) onto W(F5), so qMC(F′) ≥ qMC(F5) = 7. Lemma R then gives MC(F′) ≥ min(qMC(F′), 7) = 7.

(iii) Upper bound: a 7-product cover of F5 plus y1y2. One such cover is

    (x1)(x2+x3+x4), (x1+x3)(x1+x4), (x2+x3)(x1+x2+x4), (x1)(x2), (x2+x5)(x2+x6), (x4+x5)(x1+x2+x3+x4+x6), (x5)(x3+x6).

Lower bound: by Fact Q we must exclude every space U ⊇ W′ = W(F′) with dim U ≤ 7 that is spanned by product classes. Sort the 10,795 product classes of 8 variables into cosets of W′ inside the 28-dimensional space of alternating forms. No product lies in W′. The nonempty cosets contain 1, 2, 3 or 4 products, for 10,590, 87, 9 and 1 cosets respectively.

- dim U = 5: U = W′, which contains no product.
- dim U = 6: U = W′ ⊕ ⟨c⟩. All products in U lie in the single coset c + W′, which holds at most 4 products. Four vectors cannot span 6 dimensions.
- dim U = 7: U/W′ has 3 nonzero cosets, which together must hold at least 7 products. So one of them holds at least 3 ("heavy"; there are 10 such cosets). For every heavy coset h and every other nonempty coset c, the products in h, c and h + c span at most 6 dimensions (computed). ∎

### Proof of Theorem 2 (the lower bound qMC(F5 ⊕ F5) ≥ 14)

The upper bound 14 is two disjoint 7-product covers, and MC ≤ 12 is two copies of the 6-gate circuit.

Notation. The variables split as V_1 (6) ⊔ V_2 (6). An alternating form on 12 variables is a triple (A, B, M): A on V_1, B on V_2, and M a 6×6 matrix (rows V_1, columns V_2). W = W_1 ⊕ W_2 = {(w_1, w_2, 0)}. T_i = span of the elements of rank ≤ 2 of W_i = ⟨g1, g2, g3⟩ (3-dimensional, by fact F2), and T = T_1 ⊕ T_2. A product a∧b with a = (a_1, a_2), b = (b_1, b_2) has (A, B, M) = (a_1∧b_1, a_2∧b_2, a_1b_2ᵀ + b_1a_2ᵀ). For M, write C for its column space and R for its row space; for a form, supp is the row space of its matrix.

Lemma 1 (products). (a) If M = 0, the product is (A, 0, 0) or (0, B, 0) ("pure"). (b) rk M ≤ 2. If rk M = 2, exactly one product has that M, and it has A ≠ 0, B ≠ 0, supp A = C, supp B = R. (c) If rk M = 1, say M = uvᵀ, the product is (u∧s, 0, M) (type 1) or (0, t∧v, M) (type 2); A and B are never both nonzero. (d) A ≠ 0 implies C ⊆ supp A, and B ≠ 0 implies R ⊆ supp B.
Proof: M = [a_1 b_1][b_2 a_2]ᵀ. If both 2-column matrices have rank 2, then rk M = 2 with C = ⟨a_1, b_1⟩ and R = ⟨a_2, b_2⟩. Another product with the same M can be rebased by GL_2(F_2), which preserves the wedge, to a′_1 = a_1, b′_1 = b_1; independence of a_1, b_1 then forces a′_2 = a_2, b′_2 = b_2. If [a_1 b_1] has rank ≤ 1, rebase to b_1 = 0: the product is (0, a_2∧b_2, a_1b_2ᵀ), of type 2 or pure. The other case is symmetric, and (d) follows. ∎

Setup. Suppose 13 products span a space containing W. Adding products if needed, take U spanned by products, U ⊇ W, dim U = 13. (The product classes span all alternating forms, so a smaller such U extends to one of dimension 13.) Let μ(A, B, M) = M, m = dim μ(U) and K = U ∩ ker μ ⊇ W. Then dim K = 13 − m ≥ 10, so m ≤ 3. Let U_1 = {A : (A, 0, 0) ∈ U} ⊇ W_1 and similarly U_2. Then U_1 ⊕ U_2 ⊆ K, u_i = dim U_i ≥ 5, and d = dim K − u_1 − u_2 ≥ 0. Let τ_i be the span of the elements of rank ≤ 2 of U_i, t_i = dim τ_i, and τ = τ_1 ⊕ τ_2. Let P_M be the set of products in U with μ = M. Pure products lie in τ, so U = τ + span(∪_M P_M).

Lemma 2. Modulo τ, P_M gives at most 1 class if rk M = 2, at most 2 classes if rk M = 1, and at most 1 class if rk M = 1 and d = 0. Hence dim U ≤ t_1 + t_2 + Σ_M c(M), where c(M) is that number.
Proof: rank 2 is Lemma 1(b). Two type-1 products with the same M differ by (u∧(s+s′), 0, 0) ∈ U, an element of rank ≤ 2 of U_1, hence in τ_1; likewise for type 2. If d = 0 then K = U_1 ⊕ U_2, and a type-1 product minus a type-2 product with the same M is (u∧s, t∧v, 0) ∈ K. So u∧s ∈ U_1 and t∧v ∈ U_2, both of rank ≤ 2, and the difference lies in τ. ∎

Lemma 3. If τ_i ⊇ W_i then t_i ≥ 7; if τ_i plus one product contains W_i then t_i ≥ 6. (Both follow from qMC(F5) ≥ 7 and Fact Q.)

Cases.

- m = 0: U = τ_1 ⊕ τ_2 ⊇ W, so W_i ⊆ τ_i and 13 ≥ 7 + 7. Contradiction.
- m = 1 (one nonzero M, dim K = 12). If rk M = 2: 13 ≤ t_1 + t_2 + 1, so τ = K ⊇ W, and again t_1 + t_2 ≥ 14 > 12. If rk M = 1: 13 ≤ t_1 + t_2 + 2. The value t_1 + t_2 = 12 is excluded as before. The value t_1 + t_2 = 11 forces a type-1 product q_1 = (u∧s, 0, M) and a type-2 product q_2 = (0, t∧v, M) with U = τ ⊕ ⟨q_1, q_2⟩ and K = τ ⊕ ⟨(u∧s, t∧v, 0)⟩. Then W_1 ⊆ τ_1 + ⟨u∧s⟩ gives t_1 ≥ 6, likewise t_2 ≥ 6, and 12 > 11. Contradiction.
- m = 2 (3 nonzero M's, dim K = 11 = u_1 + u_2 + d). Since u_i ≥ 5, the only possibilities are (u_1, u_2, d) = (5, 5, 1), (6, 5, 0), (5, 6, 0). For (5, 5, 1): U_i = W_i, t_i = 3, and dim U ≤ 3 + 3 + 2·3 = 12. For the other two, d = 0, so c(M) ≤ 1 and dim U ≤ 6 + 3 + 3 = 12. Contradiction.
- m = 3: dim K = 10, so K = W, U_i = W_i, τ = T (6-dimensional) and d = 0. Then dim U ≤ 6 + 7 = 13 with equality. So each of the 7 nonzero matrices M_x (x ∈ F_2^3 \ 0, with M_x linear in x) carries exactly one product p_x, and the 13 vectors (a basis of T and the p_x) are independent. Let E = {ε ∈ F_2^7 : Σ ε_x M_x = 0}; this is the [7, 4] Hamming code. For ε ∈ E, Σ ε_x p_x ∈ K = W, which defines a linear map ρ: E → W/T = W_1/T_1 ⊕ W_2/T_2 (2 + 2 dimensions). Independence makes ρ injective, hence bijective. So ker ρ_1 ∩ ker ρ_2 = 0, each ker ρ_i has dimension exactly 2, and their union has 6 nonzero elements. The 7 codewords of weight 3 (the lines {x, y, z} of the Fano plane) are 7 distinct nonzero elements of E.

Key lemma: for each line L, ρ_1(L) = 0 or ρ_2(L) = 0. Then all 7 lines lie in ker ρ_1 ∪ ker ρ_2, which has only 6 nonzero elements. Contradiction.

Proof of the key lemma. Write p_x = (α_x, β_x, M_x) and σ_1 = α_x + α_y + α_z ∈ W_1.
(i) If ρ_1(L) ≠ 0, then σ_1 ∉ T_1, so rk σ_1 ≥ 4 (every element of rank ≤ 2 of W_1 lies in T_1).
(ii) Sublemma: if three forms of rank ≤ 2 sum to a form of rank ≥ 4, then two of them are nonzero with supports meeting only in 0. Indeed, if all pairwise supports of the nonzero ones meet, either all contain a common vector u (and the sum is u∧(…), of rank ≤ 2), or they are ⟨u, v⟩, ⟨u, w⟩, ⟨v, w⟩ inside a 3-dimensional space, whose sum has rank 2.
(iii) So two points, say x and y, have α_x, α_y ≠ 0 and supp α_x ∩ supp α_y = 0. By Lemma 1(d), C_x ∩ C_y = 0. Since M_z = M_x + M_y, any functional vanishing on C_y gives φᵀM_z = φᵀM_x, and such functionals cover the row space of M_x because C_x ∩ C_y = 0. So R_x ⊆ R_z, and likewise R_y ⊆ R_z.
(iv) Transposing: if ρ_2(L) ≠ 0, there are two points x′, y′ with β ≠ 0 and R_{x′} ∩ R_{y′} = 0.
(v) Suppose both hold. If {x′, y′} = {x, y}, then R_x ∩ R_y = 0 and R_x + R_y ⊆ R_z, which has dimension ≤ 2. So R_x is 1-dimensional and M_x has rank 1 with α_x ≠ 0 and β_x ≠ 0, contradicting Lemma 1(c). Otherwise {x′, y′} contains z, say {x, z}. Then R_x ∩ R_z = 0 contradicts 0 ≠ R_x ⊆ R_z. ∎

### Proof of Theorem 3

Replace 5, 7, 13 and the codimension 2 by D_i, qMC(W_i) ≥ D_i + 2, N = D_1 + D_2 + 3 and codim(T_i, W_i) ≥ 2, and run the same argument on a product-spanned U of dimension N. The cases m = 0, 1, 2 give dimension at most D_1 + D_2 + 2 < N, or require t_1 + t_2 larger than allowed. In the case m = 3, dim τ ≤ D_1 + D_2 − 4, so dim U ≤ N with equality only when both codimensions are exactly 2 and the seven products are independent. Then W/T is 4-dimensional, ρ is a bijection from the Hamming code, and the key lemma applies unchanged: it uses only that elements of W_i outside T_i have rank ≥ 4, which is the definition of T_i.

Three copies. Take W_1 = W(F5 ⊕ F5) and W_2 = W(F5). Then D_1 = 10 and qMC(W_1) = 14 ≥ 12. A class (w_1, w_2, 0) has rank rk(w_1) + rk(w_2), so its elements of rank ≤ 2 are the pure ones, and T_1 = T ⊕ T has dimension 6 and codimension 4. The hypotheses hold, so qMC ≥ 10 + 5 + 4 = 19, while three copies of the 6-gate circuit give MC ≤ 18. ∎

## Verification

    python3 verify.py        # about 1 minute on the machine used; output in verify.out

The script uses only the Python standard library. It checks:

1. F5: the closed forms of f4 and f5, the degrees, the rank distribution of W(F5), that the rank-2 elements are exactly g1, g2, g3, and qMC(F5) = 7 (no 6-dimensional product-spanned space contains W(F5); an explicit 7-cover).
2. F′: degrees, dimension, rank distribution {4: 12, 6: 13, 8: 6}, the coset statistics, qMC(F′) > 7 by the exhaustive case split of Theorem 1(iii), qMC(F′) ≤ 8, and a control (the same search returns qMC = 7 for F5 placed in 8 variables).
3. The tools: the minimum weight by rank for n = 4, 5, 6 (rank ≥ 4 gives at least 3·2^{n−3}); the product lemma for every pair of degree-≤2 functions in 3 and 4 variables (8,320 and 194,560 ordered pairs with deg(ab) ≤ 2, no failure); the sublemma for every triple of rank-≤2 forms in 4 and 5 variables; Lemma 1 for every product in 4 + 4 variables (70 pure products for M = 0, 15 products for each of the 225 rank-1 matrices, exactly one for each of the 7,350 rank-2 matrices, and the support inclusions).
4. The key lemma's finite shadow in 4 + 4 variables, exhaustively: for every unordered pair of the 10,795 products and every third product whose mixed part completes the sum to 0 (48,254,745 triples), σ_1 and σ_2 never both have rank 4. The proof of the key lemma does not depend on the number of variables; the 4 + 4 run is a check, not part of the proof.
5. The direct sums: the 14-product cover of F5 ⊕ F5, and that W(F5 ⊕ F5) has exactly 6 nonzero elements of rank ≤ 2, spanning dimension 6.

## Prior and related work

- Mirwald–Schnorr (TCS 102, 1992) proved MC = qMC for one quadratic form and stated it for pairs; see also the companion entry [`mirwald-schnorr-pairs-theorems`](../mirwald-schnorr-pairs-theorems/). Boyar–Find (arXiv:1407.6169, Section 4) leave general (n, m)-functions open.
- The 6-variable map F5 with MC = 6 < 7 = qMC is the author's own earlier note (Zenodo [10.5281/zenodo.24525440](https://doi.org/10.5281/zenodo.24525440)). This entry builds on it.
- The 2026 preprint [arXiv:2608.30238](https://arxiv.org/abs/2608.30238) proves MC = qMC = 9 for four-term binary polynomial multiplication and still calls the general question open. It contains neither F5, F′ nor the direct sum.
- Slop Dealer Research ([MF-165](https://slopdealer.com/research/papers/mf-165/), not peer-reviewed) reports MC = qMC for every 3-dimensional space of quadratic forms in at most 5 variables. This is consistent with the results here: F5 and F′ are 5-dimensional, on 6 and 8 variables.
- The independent referee found no earlier publication of the 8-variable gap MC(F′) = 7 < 8 = qMC(F′), of qMC(F5 ⊕ F5) = 14, or of the three-copy bound. This is a negative search result, not a proof of absence. We make no claim to priority.

## Check status

Developed with AI assistance (Claude by Anthropic). Checked by an adversarial review from the same model family and by an independent referee from a different family (ChatGPT, OpenAI), who re-ran and re-implemented the computations; not peer-reviewed; no human has reviewed it. The referee found every claim to hold. They corrected one phrasing: for F5 ⊕ F5 the proved statement is that the gap is at least 2 (qMC = 14, MC ≤ 12), not that it equals 2.
