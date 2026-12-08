# Parity decision tree depth under XOR of disjoint functions: not additive in general (ratio 3/4 + o(1) with cubic polynomials), exactly additive when one side has degree at most 2

## The question

A parity decision tree queries F_2-linear forms of the input. For a function f, D_⊕(f) is the least worst-case depth of a parity decision tree computing f. For two functions on disjoint sets of variables, the XOR (f ⊕ g)(x, y) = f(x) + g(y) can be computed by solving f and then g, so

    D_⊕(f ⊕ g) ≤ D_⊕(f) + D_⊕(g) − 1      (f, g non-constant).

Is this tight? For ordinary decision trees the analogous identity DT(f ⊕ g) = DT(f) + DT(g) holds. For parity decision trees, direct-sum questions are actively studied: T. Besselman, M. Göös, S. Guo, G. Maystre and W. Yuan ("Direct Sums for Parity Decision Trees", CCC 2025; [ECCC TR24-203](https://eccc.weizmann.ac.il/report/2024/203/), [arXiv:2412.06552](https://arxiv.org/abs/2412.06552)) prove direct-sum theorems for randomized parity decision trees and, in their Section 1.4, leave open whether a perfect direct-sum theorem holds for deterministic parity decision trees. Their question is about the full direct sum f^k(x^1, …, x^k) = (f(x^1), …, f(x^k)), with all outputs; this entry is about the one-bit XOR f ⊕ g, a different (and easier to save on) target. Nothing here answers their question.

The closest earlier observation is in R. O'Donnell, J. Wright, Y. Zhao, X. Sun and L.-Y. Tan, "A composition theorem for parity kill number" (CCC 2014; [arXiv:1312.2143](https://arxiv.org/abs/1312.2143)), Section 6: for g an affine disperser, setting y^(1)_i = y^(2)_i in g(y^(1)) + g(y^(2)) makes it constant, so the parity kill number (the least codimension of an affine subspace on which the function is constant, a shallowest-certificate measure) of g ⊕ g is about half of what composition would predict. The same section leaves the composition question for parity decision tree depth open. This entry carries the same two-copy mechanism over to the worst-case depth, by using cubic polynomials, and proves the matching positive statement for degree at most 2.

## Definitions

- A parity decision tree on a nonempty affine subspace B ⊆ F_2^N queries a linear form at each internal node. The inputs reaching a node form an affine subspace (possibly empty).
- D_⊕(φ): the least worst-case depth of a parity decision tree on B such that φ is constant on every reachable leaf.
- D_aff(φ): the same with "constant" replaced by "affine" at the leaves.
- For f : F_2^n → F_2 and g : F_2^m → F_2 on disjoint variables, (f ⊕ g)(x, y) = f(x) + g(y).
- ar(φ), for φ on B: the least t ≥ 0 such that φ = r∘p + ℓ for an affine surjection p : B → F_2^t, a function r : F_2^t → F_2 and an affine function ℓ on B.
- Γ(g) := min over nonempty affine subspaces B ⊆ F_2^m of [codim(B) + ar(g|_B) − D_aff(g|_B)].
- c_aff(g): the least codimension of an affine subspace on which g is affine.

## Result

Statement 1 (constant vs affine leaves). For every n ≥ 1 and every non-constant f : F_2^n → F_2, D_⊕(f) = D_aff(f) + 1. Hence for non-constant f, g on disjoint variables, D_⊕(f ⊕ g) ≤ D_⊕(f) + D_⊕(g) − 1 always, with equality if and only if D_aff(f ⊕ g) = D_aff(f) + D_aff(g). (For constant f, D_⊕(f) = D_aff(f) = 0.)

### Part I: no additivity in general

Statement 2 (upper bound for two copies of a cubic). For every k ≥ 1 and every polynomial h : F_2^k → F_2 of degree at most 3,

    D_aff(h ⊕ h) ≤ k + ⌊(k − 1)/2⌋.

Statement 3 (a cubic that is far from affine). Let k = 68. A uniformly random polynomial h of degree at most 3 on F_2^68 is, with probability at least 1 − 2^{−17}, non-affine on every affine subspace of dimension 18; in particular D_aff(h) ≥ 51. Fix such an h, and put f(x) = h(x), g(y) = h(y) on 68 + 68 disjoint variables. Then f and g are non-constant and

    D_⊕(f ⊕ g) ≤ 102 < 103 ≤ D_⊕(f) + D_⊕(g) − 1,

equivalently D_aff(f ⊕ g) ≤ 101 < 102 ≤ D_aff(f) + D_aff(g). So the identity D_⊕(f ⊕ g) = D_⊕(f) + D_⊕(g) − 1 fails for some non-constant f, g on disjoint variables.

Statement 4 (ratio). For every k ≥ 8 there is a polynomial h : F_2^k → F_2 of degree at most 3 with D_aff(h) > k − √(6k) > 0, and for it

    D_aff(h ⊕ h) / (D_aff(h) + D_aff(h)) ≤ 3 / (4(1 − √(6/k))) = 3/4 + O(1/√k).

Statement 5 (a ceiling for additive lower-bound measures). Let μ be any function-measure with μ ≤ D_aff and μ(f ⊕ g) = μ(f) + μ(g) for disjoint variables (for example the granularity of the Fourier spectrum, or −log₂ max|f̂|). Then for every k ≥ 1 and every h : F_2^k → F_2 of degree at most 3, μ(h) ≤ (k + ⌊(k − 1)/2⌋)/2 < 3k/4.

The existence in Statements 3 and 4 comes from a union bound; no explicit cubic is given. The number 68 is the least k at which this count closes, not the least size of a counterexample. The constant 3/4 is only an upper bound on the worst ratio (from below we only know 1/2). Statement 2 uses degree ≤ 3; Statement 5 needs the degree hypothesis (for a monomial of degree k, granularity is k − 1).

### Part II: additivity when one side has degree at most 2

Theorem 6. For all n, m ≥ 0 and all f : F_2^n → F_2, g : F_2^m → F_2 on disjoint variables,

    max(D_aff(f) + Γ(g), D_aff(g) + Γ(f)) ≤ D_aff(f ⊕ g) ≤ D_aff(f) + D_aff(g),

and 0 ≤ Γ(g) ≤ c_aff(g) ≤ D_aff(g).

Corollary 7. If g is not affine then Γ(g) ≥ 1, so D_aff(f ⊕ g) ≥ D_aff(f) + 1.

Corollary 8. If g has algebraic degree at most 2, then Γ(g) = D_aff(g), so for every f

    D_aff(f ⊕ g) = D_aff(f) + D_aff(g).

With constant leaves: if deg(g) ≤ 2 and neither f nor g is constant, D_⊕(f ⊕ g) = D_⊕(f) + D_⊕(g) − 1; if at least one of f, g is constant, D_⊕(f ⊕ g) = D_⊕(f) + D_⊕(g). (The "−1" form fails for g = 0, f = x_1.)

Corollary 9. The saving D_aff(f) + D_aff(g) − D_aff(f ⊕ g) is at most min(D_aff(f) − Γ(f), D_aff(g) − Γ(g)). In particular a saving requires deg(f) ≥ 3 and deg(g) ≥ 3, and Part I shows that degree 3 on both sides is enough.

When both f and g have degree at most 2, Corollary 8 is immediate from ranks (D_aff of a quadratic is half the rank of its polar form, and the ranks add). The content of Corollary 8 is that one side may be arbitrary.

What is not claimed:

- Nothing about the full direct sum (f(x), g(y)) or f^k, the setting of the Besselman–Göös–Guo–Maystre–Yuan question. In fact, for the h of Statement 3 every parity decision tree that outputs both h(x) and h(y) needs depth at least 102 on every leaf (the cubic cancellation h(x) + h(x + b) is not available when h(x) itself is needed).
- No explicit counterexample, no least number of variables for a saving (for each side having at most 4 effective variables there is none; see Verification), and no determination of the best ratio between 1/2 and 3/4.
- Γ is not claimed to measure the true saving for functions of degree ≥ 3 (for all cubic and quartic functions on 3 and 4 variables Γ = 1, while the actual saving at those sizes is 0).
- A parity decision tree bound does not bound the circuit complexity of h ⊕ h: the tree chooses different linear queries on different branches.

## Proof

### Statement 1

Given a depth-d tree with affine leaves, at each leaf where f = ⟨a, z⟩ + c is non-constant, query ⟨a, z⟩ once; the children are constant. So D_⊕ ≤ D_aff + 1. Conversely let D = D_⊕(f) ≥ 1 (f non-constant) and take an optimal tree. Every node v at depth D − 1 has two leaf children where f is constant, c_0 and c_1, so f = c_0 + (c_0 + c_1)·ℓ_v on the subspace of v, which is affine. Cutting all those children gives affine leaves at depth D − 1. Disjoint non-constant f, g give a non-constant f ⊕ g, which yields the equivalence. ∎

### Statement 2

Query x_i + y_i for i = 1, …, k. Each query is non-constant on the current subspace. The branch with answers b ∈ F_2^k is A_b = {(x, x + b)}, on which h ⊕ h equals q_b(x) = h(x) + h(x + b).

- For b = 0, q_0 = 0.
- For b ≠ 0: since deg h ≤ 3, the top-degree terms cancel and deg q_b ≤ 2. Moreover q_b(x + b) = q_b(x). After a linear change of coordinates with b as the last basis vector, q_b does not depend on the last coordinate, so it is a quadratic in k − 1 variables. Such a quadratic can be written as ξ_1η_1 + … + ξ_rη_r + (affine) with r ≤ ⌊(k − 1)/2⌋ independent linear forms ξ_s, η_s (Dickson normal form, via z_1z_2 + z_1ℓ_1 + z_2ℓ_2 = (z_1 + ℓ_2)(z_2 + ℓ_1) + ℓ_1ℓ_2). Querying ξ_1, …, ξ_r (as forms in x) leaves an affine function.

The depth is k + r ≤ k + ⌊(k − 1)/2⌋. ∎

### Statement 3

If D_aff(h) ≤ 50, the leaf reached by 0 is a subspace of dimension ≥ 68 − 50 = 18 on which h is affine. So it suffices to show that with probability ≥ 1 − 2^{−17}, h is affine on no 18-dimensional affine subspace.

Fix an affine subspace A of dimension d and an affine bijection ι : F_2^d → A. Restriction h ↦ h∘ι maps the polynomials of degree ≤ 3 on F_2^k onto those on F_2^d (it has a right inverse by composing with an affine left inverse of ι). Hence h∘ι is uniform, and

    Pr[h is affine on A] = 2^{−C(d,2) − C(d,3)} = 2^{−C(d+1,3)}.

The number of d-dimensional affine subspaces of F_2^k is N_aff(k, d) = 2^{k−d}·[k choose d]_2. Euler's pentagonal identity gives Π_{i≥1}(1 − 2^{−i}) > 35/128 > 1/4, so N_aff(k, d) < 2^{(d+1)(k−d)+2}. For k = 68, d = 18 this is < 2^{952}, while C(19, 3) = 969. The union bound gives probability < 2^{−17}. (The exact value is 2^{−17.208…}; `verify.py` checks 2^{−18} < N_aff(68, 18)·2^{−969} < 2^{−17} in exact integers.)

The displayed inequality follows from Statements 1 and 2: D_⊕(f ⊕ g) = D_aff(h ⊕ h) + 1 ≤ 68 + 33 + 1 = 102, and D_⊕(f) + D_⊕(g) − 1 = 2·D_aff(h) + 1 ≥ 103. ∎

### Statement 4

For k ≥ 8 put d = ⌈√(6k)⌉. Then 7 ≤ d ≤ k, d² ≥ 6k, and (d + 1)(k − d) + 2 ≤ (d + 1)(d²/6 − d) + 2 < C(d + 1, 3), because 5(d + 1)d > 12. So the union bound is below 1 and some cubic h has D_aff(h) ≥ k − d + 1 > k − √(6k). With Statement 2, the ratio is at most (3k/2)/(2(k − √(6k))) = 3/(4(1 − √(6/k))). ∎

### Statement 5

2μ(h) = μ(h ⊕ h) ≤ D_aff(h ⊕ h) ≤ k + ⌊(k − 1)/2⌋ by Statement 2. ∎

### Theorem 6

Notation. Let T be a parity decision tree on X × Y = F_2^n × F_2^m. We may assume every query is linearly independent of the earlier queries on its path (a dependent query has one unreachable branch and can be removed). At a node, let Q be the span of the queries on the path and V ≠ ∅ the reached affine subspace, so codim V = dim Q. Let Q_X = Q ∩ X^∨ (the forms depending only on x) and Q_Y likewise, c_X = dim Q_X, c_Y = dim Q_Y, and χ = dim Q − c_X − c_Y. Then A := π_X(V) has codimension exactly c_X (a form a on X is constant on A if and only if (a, 0) is constant on V, if and only if (a, 0) ∈ Q), B := π_Y(V) has codimension c_Y, and χ = dim A + dim B − dim V.

Lemma 6a. For an affine surjection p : A → U, any r : U → F_2 and any affine ℓ on A, D_aff(r∘p + ℓ) = D_aff(r). (≤: pull back a tree for r along p. ≥: restrict a tree for r∘p + ℓ to the image of an affine section s of p, which turns it into a tree for r + ℓ∘s, and adding an affine function does not change D_aff.)

Lemma 6b (leaf structure). If f ⊕ g is affine on a nonempty affine subspace V ⊆ X × Y, with A, B, χ as above, then there are affine surjections p_X : A → F_2^χ, p_Y : B → F_2^χ and r : F_2^χ → F_2 with V = {(x, y) ∈ A × B : p_X(x) = p_Y(y)}, f|_A = r∘p_X + (affine) and g|_B = r∘p_Y + (affine). Consequently D_aff(f|_A) = D_aff(r) = D_aff(g|_B), ar(f|_A) ≤ χ and ar(g|_B) ≤ χ.

Proof. Let W be the direction of V, W_X = {x : (x, 0) ∈ W} and W_Y = {y : (0, y) ∈ W}. By Goursat's lemma, the projections induce an isomorphism dir(A)/W_X ≅ dir(B)/W_Y, both of dimension χ, and V is the set of pairs whose classes correspond; this defines p_X and p_Y. An affine function on V extends to X × Y and so has the form α(x) + β(y) + c. Put f̃ = f + α + c on A and g̃ = g + β on B; then f̃(x) = g̃(y) whenever p_X(x) = p_Y(y). Since the fibers p_X^{−1}(u) × p_Y^{−1}(u) lie in V, f̃ and g̃ are constant on fibers, equal to a common r∘p_X and r∘p_Y. The rest follows from Lemma 6a. ∎

Lemma 6c (one-sided adversary). Every parity decision tree on X × Y has a reachable leaf λ with D_aff(f|_{A_λ}) + c_X(λ) ≥ D_aff(f).

Proof. Walk down the tree keeping Φ = D_aff(f|_A) + c_X, which equals D_aff(f) at the root. At an (independent) query q, let Q′ = Q + F_2q.
- If Q′ ∩ X^∨ = Q_X, then both children are nonempty, their x-projections are contained in A and have the same codimension, so they equal A. Answer arbitrarily; Φ is unchanged.
- Otherwise Q′ ∩ X^∨ contains a new form a = q + q_0 with q_0 ∈ Q, and q_0 takes a constant value b_0 on V. On V, q = b if and only if a(x) = b + b_0, a condition on x alone, so the child reached by answer b has x-projection A ∩ {a = b + b_0}. Since a is not constant on A, D_aff(f|_A) ≤ 1 + max_v D_aff(f|_{A ∩ {a = v}}). Answer so that v attains the max; Φ does not decrease. Earlier answers only shift b_0 and never restrict this choice.
At the leaf, Φ ≥ D_aff(f). ∎

Proof of Theorem 6. Take the leaf λ of Lemma 6c in an optimal tree for f ⊕ g; f ⊕ g is affine on V_λ. By Lemma 6b, with A = π_X(V_λ) and B = π_Y(V_λ),

    depth(λ) ≥ dim Q = c_X + c_Y + χ ≥ c_X + c_Y + ar(g|_B)
             ≥ (D_aff(f) − D_aff(f|_A)) + c_Y + ar(g|_B)
             = D_aff(f) + [codim B + ar(g|_B) − D_aff(g|_B)] ≥ D_aff(f) + Γ(g).

By symmetry the same holds with f and g exchanged. The upper bound solves f with x-queries and then g on each leaf. For the bounds on Γ: B = Y gives a term ≥ 0 since D_aff ≤ ar (query the t coordinates of p); every term is ≥ 0 for the same reason; and B of least codimension on which g is affine gives the term c_aff(g) ≤ D_aff(g). ∎

Corollary 7. If g|_B is affine, the term is codim B ≥ 1 (B ≠ Y). If not, r is a non-affine function of t = ar(g|_B) variables, and t − 1 independent queries reduce to lines, on which every function is affine, so D_aff(g|_B) = D_aff(r) ≤ t − 1 and the term is ≥ 1. ∎

Corollary 8. Let g have degree ≤ 2 with polar form of rank 2h. For a quadratic φ with polar rank ρ: D_aff(φ) = ρ/2 (Dickson normal form gives ≤; on a subspace of codimension d the polar rank drops by at most 2d, and φ is affine exactly where the restricted rank is 0), and ar(φ) = ρ (if φ = r∘p + affine, the kernel of the linear part of p lies in the radical). On B of codimension c the restricted polar rank is ρ ≥ 2h − 2c, so the term is c + ρ − ρ/2 ≥ h, with equality at B = Y. Hence Γ(g) = h = D_aff(g), and Theorem 6 gives additivity. The constant-leaf version follows from Statement 1, which needs both f and g non-constant; if one of them is constant, D_⊕ and D_aff of it are 0 and no −1 appears. ∎

Corollary 9 follows from Theorem 6 and its symmetric form, with Corollary 8.

## Verification

    python3 verify.py        # about 1 minute; output in verify.out

1. Statement 1 for all non-constant functions on 1, 2, 3 variables, by exact search over affine subspaces.
2. Statement 2: for random cubic h with k = 1, …, 8, the script builds the tree of the proof explicitly (the polar form of each q_b, the radical condition on b, a maximal isotropic subspace, the queries ξ_s) and checks on every point that every leaf is affine and that the depth is at most k + ⌊(k − 1)/2⌋.
3. Statement 3 and 4 arithmetic in exact integers: 2^{−18} < N_aff(68, 18)·2^{−969} < 2^{−17}; among k ≤ 79 the count closes exactly at k = 68 and 72, …, 79; and N_aff(k, ⌈√(6k)⌉) < 2^{C(d+1,3)} for every 8 ≤ k ≤ 3000.
4. Theorem 6 and Corollary 8 by exact computation of D_aff and Γ: Γ = D_aff for all functions of degree ≤ 2 and Γ ≥ 1 for all non-affine functions on 2 and 3 variables; Theorem 6 and exact additivity for all pairs (up to affine terms) with 2 + 2, 2 + 3 and 3 + 2 variables; ten pairs with 3 + 3 variables; the D_⊕ form for all 196 pairs of non-constant functions on 2 + 2 variables, and the boundary example g = 0, f = x_1.

Larger exhaustive checks were run by the checks, not by this script: all pairs with 3 + 3 and 3 + 4 variables, all pairs of degree ≤ 3 with 4 + 4 variables, and all affine-equivalence classes with 4 + 4 variables (no violation of Theorem 6; no saving at all at these sizes); and all cubic polynomials with k ≤ 6, for which D_aff(h ⊕ h) = 2·D_aff(h).

## Prior and related work

- O'Donnell–Wright–Zhao–Sun–Tan (CCC 2014), Section 6: the two-copy construction for parity kill number with g an affine disperser (one branch b = 0, factor about 1/2). Part I uses the same mechanism; the difference is that with a cubic h every branch b ≠ 0 also collapses to a quadratic of rank ≤ k − 1, which controls the worst-case depth. The same section leaves composition for parity decision tree depth open.
- Besselman–Göös–Guo–Maystre–Yuan (CCC 2025): direct-sum theorems for randomized parity decision trees, an XOR lemma for discrepancy (Lemma 7), and the open deterministic perfect direct-sum question for the full direct sum (Section 1.4). Our results are consistent with their bounds and do not address that question.
- A. Chistopolskaya and V. V. Podolskii ([arXiv:1810.08668](https://arxiv.org/abs/1810.08668)): D_⊕(f) ≥ granularity(f) + 1. Granularity is additive under XOR and at most D_aff, so it is one of the measures covered by Statement 5.
- In a different model, Mirwald and Schnorr (TCS 1992) proved additivity of multiplicative complexity for direct sums of quadratic forms; Corollary 8 is an analogue for parity decision trees in which only one side needs to be quadratic.
- Where we searched: the three papers above (full text), and web searches on 2026-12-08 for parity decision tree depth together with XOR, direct sum, sum of functions on disjoint variables, additivity, degree 2 / quadratic, and composition. We also read recent related papers that came up (e.g. parity decision trees for low-degree functions, [arXiv:2611.03452](https://arxiv.org/abs/2611.03452)); they do not state these results. In our search we found no earlier statement of the worst-case non-additivity in Part I or of Theorem 6 / Corollary 8. The arguments are elementary and experts may consider them close to known facts; we make no claim to priority.

## Check status

Checked by AI models of two different families (same-family adversarial check and cross-family check, for each of Part I and Part II); not peer-reviewed; no human has reviewed it. All checks rederived the proofs without seeing the original write-up first and found no mathematical error. The cross-family checks added the hypotheses k ≥ 1 in Statement 2 and "neither f nor g constant" in the D_⊕ form of Corollary 8, both stated above.

What was left out: a slightly smaller variable count (64 + 64) via a count over linear subspaces only, suggested by one check; further statements from the same source about trees with block-local queries, products of functions, and an analogue of Theorem 6 for the conjunction of the two outputs, which were checked by one family only; an application of Theorem 6's lower bound to the cubic family of Part I.
