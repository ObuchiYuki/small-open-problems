# Pairs of quadratic forms over F_2: Mirwald–Schnorr's Theorem 4.5 fails for n ≡ 2 (mod 4), and the proof of Theorem 4.6 has a gap

## The question

R. Mirwald and C. P. Schnorr, "The multiplicative complexity of quadratic boolean forms", Theoretical Computer Science 102 (1992) 307–328, [doi:10.1016/0304-3975(92)90235-8](https://doi.org/10.1016/0304-3975(92)90235-8) (conference version: FOCS 1987). Section 4 of that paper treats pairs of quadratic forms and states two theorems:

- Theorem 4.5 (p. 322): for every n, the maximum of L_1(f_1, f_2) over all pairs of quadratic forms in n variables equals ⌊3n/4⌋.
- Theorem 4.6 (p. 323): L(f_1, f_2) = L_1(f_1, f_2) for all pairs of quadratic forms.

Later work cites the pairs result without restriction, for example J. Boyar and M. G. Find, "Multiplicative complexity of vector valued Boolean functions" ([arXiv:1407.6169](https://arxiv.org/abs/1407.6169), TCS 2018), and the 2026 preprint [arXiv:2608.30238](https://arxiv.org/abs/2608.30238). This entry is a correction to a published theorem and a precise statement of what the published proof of the other theorem covers. There is no external open-problem source; the question is whether the two published theorems are correct as stated.

## Definitions (as in the paper)

- The model is the XOR-AND circuit over F_2: fan-in-2 AND gates; XOR gates and the constant 1 are free; the circuit must be correct on every input in {0,1}^n.
- L(f_1, …, f_r) is the minimum number of AND gates in a circuit that computes all of f_1, …, f_r.
- A quadratic form is a homogeneous degree-2 polynomial over F_2 (a sum of monomials z_i z_j, i < j). Its alternating matrix B has B_ij = B_ji = 1 exactly when z_i z_j occurs. D(f) is the row space of B, a space of linear forms. For one form, L(f) = rank(B)/2 (Mirwald–Schnorr, Theorem 3.6).
- The level-one complexity L_1(f_1, …, f_r) is the least t for which there are linear forms u_i, v_i (i ≤ t) such that every f_k lies in span(u_1v_1, …, u_tv_t, z_1, …, z_n). This is the paper's definition (2.3). Clearly L ≤ L_1.
- The pencil of a pair is the 2-dimensional space ⟨f_1, f_2⟩. Its three nonzero elements are f_1, f_2 and f_1 ⊕ f_2. Both L and L_1 depend only on the pencil.

## Result

(a) Theorem 4.5 is false for every n ≡ 2 (mod 4) with n ≥ 6. For each m ≥ 2 there is a pair on 2m variables whose three nonzero elements all have rank 2m, and every such pair has L_1 ≥ ⌈3m/2⌉. For odd m (n = 2m = 4k + 2), ⌈3m/2⌉ = 3k + 2 > 3k + 1 = ⌊3n/4⌋. The smallest counterexample, on 6 variables, is

    f_1 = z1 z4 ⊕ z2 z5 ⊕ z3 z6,
    f_2 = z1 z6 ⊕ z2 z4 ⊕ z2 z6 ⊕ z3 z5,

with L_1(f_1, f_2) = 5, while the theorem claims a maximum of ⌊18/4⌋ = 4. The step of the proof that fails is on pp. 322–323. It asserts that the linear forms x_i, y_i, u_j, v_j, w_k are jointly linearly independent, so that n ≥ 2r + 2s + t. In the 6-variable example the optimal decomposition has r = 1 and s = t = 2, which gives 2r + 2s + t = 8 > 6.

(b) The proof of Theorem 4.6 (pp. 323–324) covers only some pencils. The proof substitutes v_i := w ⊕ h and needs f_1 to stay unchanged, giving as its reason that "neither f_1 ⊕ g nor g depend on v_i" (p. 324). Coordinates in which this holds exist if and only if

    (★)  D(f_1) ∩ D(f_2 ⊕ g) = D(f_1 ⊕ g) ∩ D(f_2 ⊕ g).

Here g is the form supplied by the paper's Theorem 4.1. The proof therefore establishes L = L_1 exactly for pairs whose pencil has some ordered basis (f_1, f_2) and some such g satisfying (★). The proof may be applied to any of the three bases and to either role, because L and L_1 depend only on the pencil. It does not cover a pencil for which (★) fails for every basis, role and g. That includes:

- every pencil whose three nonzero elements are all nondegenerate on D(f_1) + D(f_2) (proof below);
- some pencils that contain degenerate elements. Two explicit examples are pencil A on 8 variables (f_1 = p_1 ⊕ z7 z8, f_2 = p_2, ranks (8, 6, 8)) and pencil B on 7 variables (f_1 = p_1 ⊕ z7 z4, f_2 = p_2, ranks (6, 6, 6)), where p_1, p_2 are the two forms of part (a).

Do not read this as "degenerate pencils are covered" or as "they are not covered". The paper's own 4-variable example on p. 322 contains a degenerate element and is covered: (★) holds with g = 0 in the bases that contain f_1 ⊕ f_2. Pencils A and B are not covered.

(c) The statement of Theorem 4.6 is still open. No counterexample is known. The checks described below established it in these ranges: (i) every pair whose pencil satisfies (★) for some basis and g (the original proof); (ii) every pair with L_1 ≤ 4, for any number of variables; (iii) every pencil whose nonzero elements all have rank ≥ 6 and which has L_1 = 5, for any number of variables (this includes pencil B, so L = L_1 = 5 there); (iv) every pair on at most 6 variables. Items (ii)–(iv) rely on finite circuit enumerations made during the checks. This repository does not reproduce them, so treat them as reported, not as proved here. The smallest open case is a pencil with L_1 ≥ 7 for which (★) fails in every basis, for example three forms of rank 10 on 10 variables, where L_1 ≥ 8.

## Proof

Lower bound for L_1 by counting (this is the paper's own Theorem 5.3 with r = 2). Let f_1, f_2 ∈ span(u_1v_1, …, u_tv_t) modulo linear forms. Every element f of the pencil is then a sum, modulo linear forms, of the products u_iv_i with i in some set S_f. The coefficient map f ↦ [i ∈ S_f] is linear on the pencil, so each index i lies in S_f for at most 2 of the 3 nonzero f. A single product u_iv_i has an alternating matrix of rank ≤ 2, and rank is subadditive, so rank(f) ≤ 2|S_f|. Summing over the three nonzero f gives

    rank(f_1) + rank(f_2) + rank(f_1 ⊕ f_2) ≤ 2 · Σ_f |S_f| ≤ 4t,

that is, L_1 ≥ ⌈(L(f_1) + L(f_2) + L(f_1 ⊕ f_2))/2⌉.

The family in (a). Over F_2 the companion matrices of x² + x + 1 and of x³ + x + 1 have neither 0 nor 1 as an eigenvalue. Write m = 2a + 3b and let M be block-diagonal with a blocks of the first kind and b blocks of the second. Then M and I + M are both invertible. On variables x = (x_1..x_m), y = (y_1..y_m) put f_1 = Σ x_i y_i and f_2 = Σ_{i,j} M_ij x_i y_j. A bilinear form xᵀAy, read as a quadratic form in 2m variables, has rank 2·rank(A). So f_1, f_2 and f_1 ⊕ f_2 (matrices I, M, I + M) all have rank 2m, and the counting bound gives L_1 ≥ ⌈3m/2⌉. For odd m this exceeds ⌊3n/4⌋. For m = 3 one choice of M gives exactly the displayed 6-variable pair.

The value 5 for the 6-variable pair. The lower bound is the count ⌈(3 + 3 + 3)/2⌉ = 5. For the upper bound, with q = z1 z4:

    f_1 = z1 z4 ⊕ z2 z5 ⊕ z3 z6,
    f_2 = z1 z4 ⊕ (z1 ⊕ z2)(z4 ⊕ z6) ⊕ z3 z5   (mod linear forms),

which uses five products in all.

Theorem 4.6, the gap. This follows the paper's notation. Put b = f_2 ⊕ g and U = D(f_1 ⊕ g) ∩ D(b). The proof writes b = Σ_{i≤r} u_i v_i ⊕ (further products of v's) with ⟨u⟩ = U and ⟨u, v⟩ = D(b). It then takes u, v as coordinates and substitutes for the v-variables one at a time. The substitution leaves f_1 unchanged only if f_1 does not involve the substituted v-variables, that is, only if D(f_1) ∩ ⟨v⟩ = 0. Since dim(D(f_1) ∩ D(b) ∩ ⟨v⟩) ≥ dim(D(f_1) ∩ D(b)) − r, a suitable choice of v exists exactly when D(f_1) ∩ D(b) = U, which is (★). The paper only uses D(g) ∩ D(b) = 0 and D(f_1 ⊕ g) ∩ D(b) = U, and these do not imply (★). Adding linear terms to f_1 does not help, because the obstruction lies in the quadratic part.

All-nondegenerate pencils are never covered. Assume without loss of generality that D(f_1) + D(f_2) is the whole space and that f_1, f_2 and f_1 ⊕ f_2 are nondegenerate. Take any ordered basis (f_a, f_b) of the pencil. Its elements are two distinct nondegenerate forms, so D(f_a) is the whole space. Let g be as in Theorem 4.1 and suppose (★) holds. Then D(b) = D(f_a) ∩ D(b) = U. The proof also assumes that b is "linear on U" in the paper's sense: there are no u, v ∈ U with L(b ⊕ uv) = L(b) − 1. If b ≠ 0, take any symplectic pair u, v in D(b) = U; then L(b ⊕ uv) = L(b) − 1, a contradiction. Hence b = 0, so f_b = g. Theorem 4.1's property L(f_a) = L(f_a ⊕ g) + L(g) then reads rank(f_a) = rank(f_a ⊕ f_b) + rank(f_b), that is, n = n + n. This is impossible. The same argument applies with the roles swapped and to every basis.

Pencils A and B: the verifier enumerates every g allowed by Theorem 4.1 in every ordered basis and finds (★) false each time. (For pencil A the checks used a separate enumeration of nondegenerate subspaces, which is not included here; see below.)

## Verification

    python3 verify.py        # about 5 seconds; output in verify.out

What the script checks:

1. The 6-variable pair: ranks (6, 6, 6), the counting bound 5, and an explicit 5-product level-one representation, checked both as alternating matrices and as truth tables modulo affine functions.
2. The family for every m from 2 to 25 (n = 4 to 50): M and I + M are invertible, all three ranks equal 2m, and for odd m the bound ⌈3m/2⌉ exceeds ⌊3n/4⌋.
3. Condition (★) for the 6-variable pair and for pencil B. The script enumerates every g satisfying the three properties of Theorem 4.1 (L(f_a) = L(f_a ⊕ g) + L(g), the same for f_b, and L(f_a ⊕ g) + L(f_b ⊕ g) + L(g) = L_1) in all 6 ordered bases. Any g with the first property has D(g) ⊆ D(f_a), by additivity of rank, so it suffices to enumerate forms on D(f_a) ∩ D(f_b); the enumeration is therefore exhaustive. Counts: 1,008 g for the 6-variable pair and 240 for pencil B; (★) holds for none of them. Control: the paper's own p. 322 example has (★) in the 4 bases that contain f_1 ⊕ f_2.

The condition "b is linear on U" is not imposed in step 3. Dropping it can only enlarge the set of g, so a count of 0 remains valid.

**Lean formalization (external contribution).** [ANIMA Research](https://github.com/animaresearch) contributed the AI-assisted Lean 4 formalization of the six-variable example in [PR #1](https://github.com/ObuchiYuki/small-open-problems/pull/1). See [PencilSix.lean](PencilSix.lean) and [VERIFICATION.md](VERIFICATION.md) for the exact level-one lower and upper bounds and the contributor's reported kernel output. Independent finite checks reproduced the derivative digest and the five-product witness. This formalization concerns part (a)'s six-variable example only, not the infinite family or Theorem 4.6.

## Prior and related work

- The theorems corrected here: Mirwald–Schnorr 1992, Theorems 4.5 and 4.6. The paragraph after Corollary 5.4, at the end of the paper, repeats the claim that (3/4)n is the maximum. Their Theorem 5.3 (p. 327) gives the counting bound used above, so the paper is internally inconsistent at n = 6.
- Where we searched for an erratum or a later correction: web searches on 2026-12-03 with the title and authors together with erratum, correction or counterexample; the bibliographic index of TCS volume 102; and the citing papers we had at hand (Boyar–Find; Çalık–Sönmez Turan–Peralta and related NIST papers; arXiv:2608.30238). In that search we found no erratum and no published counterexample. Later papers we saw cite the pairs result without restriction. We did not see the FOCS 1987 version or the authors' theses, which are where a correction would most likely appear.
- Nothing here contradicts the true value of the maximum for small n. The checks found that the formula ⌊3n/4⌋ gives the correct maximum for n ≤ 5 and n = 7 (values 1, 2, 3, 3, 5), and that the true value at n = 6 is 5. Those values are not reproduced by this script.
- We make no claim to priority.

## Acknowledgments

We thank [ANIMA Research (@animaresearch)](https://github.com/animaresearch) for independently formalizing both bounds for the six-variable counterexample in Lean 4 ([PR #1](https://github.com/ObuchiYuki/small-open-problems/pull/1)). We particularly appreciate their rank-free directional-derivative proof of the lower bound and their verification of the five-product construction. This contribution concerns the exact level-one complexity of the six-variable example in part (a).

## Check status

Checked by AI models of two different families (same-family adversarial check and cross-family check); not peer-reviewed; no human has reviewed it. The checkers read the original pages as page images (pp. 313–314 and 322–324, plus p. 327 for Theorem 5.3). Pencil A (8 variables) was verified by two independent implementations during the checks and is not re-verified by this script.
