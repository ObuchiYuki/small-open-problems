# Cancellation as a resource: circuits whose single-point responses form a rectangle-free matrix satisfy (s + m)(1 + d̄) > |A|/e

## The question

For a 0/1 matrix A without a 2 × 2 all-ones submatrix ("rectangle-free"), every OR circuit (and every SUM circuit) computing y = Ax needs at least |A| − m gates, where |A| is the number of ones and m the number of rows (Nechiporuk; see S. Jukna and I. Sergeev, "Complexity of linear Boolean operators", Foundations and Trends in Theoretical Computer Science 9(1) (2013), Theorem 3.9). For the incidence matrix of a projective plane this is Ω(n^{3/2}). Over XOR the picture changes completely: the same incidence matrix, numbered by a cyclic difference set, is a circulant, so x ↦ Ax over F_2 is a cyclic convolution and has XOR circuits of size O(n log n log log n) (Schönhage; Jukna–Sergeev, Theorem 5.9). The gap is due to cancellation (x ⊕ x = 0), and no superlinear lower bound for explicit XOR circuits of unbounded depth is known.

Between the two extremes there are cancellation-free circuits (J. Boyar and M. G. Find, [arXiv:1207.5321](https://arxiv.org/abs/1207.5321)) and the k-cancellative circuits of Sengupta and Venkateswaran (TCS 2000). A natural question is whether one can measure the amount of cancellation a circuit uses and trade it, quantitatively, against size. This entry gives such a trade-off. It is stated for arbitrary 1- and 2-input Boolean gates, but it only looks at the values of the circuit at the n + 1 points 0, e_1, …, e_n.

## Definitions

- C is a circuit on inputs x_1, …, x_n with s gates, each an arbitrary Boolean function of 1 or 2 earlier nodes (a DAG, unrestricted fan-out; constants are allowed and need not be counted), s_2 ≤ s of them 2-input gates, and m designated outputs o_1, …, o_m.
- For a node v computing f_v, its single-point support is S_v = {j : f_v(e_j) ≠ f_v(0)}. One always has S_v ⊆ S_u ∪ S_w for a 2-input gate v with parents u, w; its dropped set is D_v = (S_u ∪ S_w) ∖ S_v.
- The single-point response matrix of C is A ∈ {0, 1}^{m × n} with A_ij = 1 iff j ∈ S_{o_i}. For a linear (XOR) circuit computing x ↦ Mx, A = M.
- A live path for A_ij = 1 is a directed path from x_j to o_i all of whose nodes v satisfy j ∈ S_v; one always exists. The exposure d_ij is the least size of the union of the dropped sets D_v of the 2-input gates on a live path, minimized over live paths. For |A| ≥ 1, d̄ is the average of d_ij over the ones of A.
- For T ⊆ [n], A_T is the 0/1 matrix with (i, j) = 1 iff j ∈ T and some live path from x_j to o_i has D_v ∩ T = ∅ at every 2-input gate on it.

In an OR circuit (or any cancellation-free circuit) every D_v is empty, so d̄ = 0. The quantity d_ij counts the distinct inputs that are cancelled along the cheapest route by which x_j reaches o_i.

## Result

Theorem. Suppose A is rectangle-free. Then:

(i) (per-mask form) for every T ⊆ [n],  s_2 ≥ Σ_i max(|row_i(A_T)| − 1, 0) ≥ |A_T| − m;

(ii) (trade-off) for every p ∈ [0, 1], with 0^0 = 1,

    s + m ≥ s_2 + m ≥ p · Σ_{A_ij = 1} (1 − p)^{d_ij};

(iii) (average form) if |A| ≥ 1,

    (s + m)(1 + d̄) ≥ (s_2 + m)(1 + d̄) > |A|/e,    and s_2 + m ≥ |A| when d̄ = 0.

Corollary 1 (projective planes). Let q be a prime power and A the incidence matrix of PG(2, q) (m = n = q² + q + 1, |A| = n(q + 1) > n^{3/2}). Every circuit whose single-point response matrix is A has s ≥ n and

    s ≥ n(q + 1)/(2e(1 + d̄))   and   s ≥ n(q + 1)/(e(1 + d̄)) − n.

So if d̄ = O(n^δ) for a fixed δ ≥ 0, then s = Ω(n^{3/2 − δ}); this is superlinear for 0 ≤ δ < 1/2.

Corollary 2 (fast circuits must have large exposure). With the cyclic-difference-set numbering, A has XOR circuits of size O(n log n log log n), and every circuit of that size whose single-point response matrix is A has d̄ = Ω(√n/(log n log log n)).

What is not claimed:

- This is not a lower bound for XOR circuits or for general Boolean circuits: it bounds only circuits with small average exposure, and Corollary 2 shows that the known small circuits for PG(2, q) all have large exposure. No superlinear lower bound for explicit XOR circuits follows.
- "Arbitrary gates" does not mean the result uses the global structure of the computed functions: only the values at the n + 1 points of Hamming weight ≤ 1 enter.
- The exposure is not the number of cancelling gates, the "cancellation depth", or the maximum number of inputs dropped at a single gate; with those replacements the argument breaks.
- We do not claim that small-exposure circuits are genuinely stronger than OR circuits, that the inequality is close to tight, or that circuits of size near n log n with exposure near √n exist.
- For small sizes (n up to 73 in the checks' experiments) the inequality does not constrain the cancelling circuits that were tried; it has content only when s + n < n(q + 1)/e, that is, for circuits clearly smaller than n^{3/2}. The small cases in `verify.py` check the lemmas, not the exponent.
- Corollary 1 needs δ ≥ 0 (for δ < 0 the naive OR circuit with d̄ = 0 is a counterexample to the stated rate).

## Proof

Fix T ⊆ [n]. Define sets U_v ⊆ T in topological order: U_{x_k} = {k} ∩ T; U_v = ∅ for constants; for a 1-input gate, U_v = U_u if S_v = S_u and ∅ otherwise (the latter happens only when v is constant at the n + 1 points); for a 2-input gate, U_v = U_u ∪ U_w if D_v ∩ T = ∅ ("v survives") and U_v = ∅ otherwise. Let G_T be the subgraph keeping the in-edges of surviving gates (and of 1-input gates with S_v = S_u). Along G_T the sets U only grow.

Lemma A (soundness). U_v ⊆ S_v ∩ T for every v. For a surviving 2-input gate, U_u ∪ U_w ⊆ (S_u ∪ S_w) ∩ T = (S_v ∩ T) ∪ (D_v ∩ T) = S_v ∩ T.

Lemma B (live paths survive). If A_ij = 1, P is a live path attaining d_ij with union K_ij of dropped sets (|K_ij| = d_ij and j ∉ K_ij), and j ∈ T, K_ij ∩ T = ∅, then j ∈ U_{o_i}. Induction along P: every 2-input gate on P has D_v ⊆ K_ij, so it survives and keeps j. More generally, j ∈ U_{o_i} whenever (i, j) is a one of A_T.

Lemma C (rectangle-free union counting). Let B_ij = [j ∈ U_{o_i}]. By Lemma A, B ≤ A entrywise, so B is rectangle-free and |U_{o_i} ∩ U_{o_k}| ≤ 1 for i ≠ k. For each output with |U_{o_i}| ≥ 2 let W_i be the set of surviving 2-input gates z with |U_z| ≥ 2 that reach o_i in G_T. The W_i are pairwise disjoint (a common z would give |U_{o_i} ∩ U_{o_k}| ≥ |U_z| ≥ 2). Inside one output, process the G_T-ancestors of o_i in topological order and maintain a graph on the vertex set U_{o_i} in which each processed U_z lies in one connected component; only a surviving 2-input gate with two nonempty parent sets needs to add an edge, and it adds at most one. At the end U_{o_i} is connected, so |U_{o_i}| − 1 ≤ |W_i|. Summing over outputs, Σ_i max(|U_{o_i}| − 1, 0) ≤ Σ_i |W_i| ≤ s_2, and hence |B| ≤ s_2 + m. By Lemma B, row i of A_T is contained in U_{o_i}, which gives (i).

Probability. Put each j into T independently with probability p. For A_ij = 1, the events j ∈ T and K_ij ∩ T = ∅ are independent, so Pr[B_ij = 1] ≥ p(1 − p)^{d_ij}. Taking expectations in |B| ≤ s_2 + m gives (ii).

Average form. If d̄ = 0, take p = 1. Otherwise, by convexity of x ↦ (1 − p)^x (Jensen), (ii) gives s_2 + m ≥ |A|·p(1 − p)^{d̄}; with p = 1/(1 + d̄) this is (s_2 + m)(1 + d̄) ≥ |A|·(1 + 1/d̄)^{−d̄} > |A|/e, since (1 + 1/x)^x < e. ∎

Corollary 1. Two lines of PG(2, q) meet in one point, so A is rectangle-free; |A| = n(q + 1) and (q + 1)² > n. For q ≥ 2 the rows have weight q + 1 ≥ 3 and are distinct, so the outputs are distinct gates (inputs and constants have |S| ≤ 1) and s ≥ n, hence 2s ≥ s + n. Apply (iii) with m = n.

Corollary 2. By Singer's theorem A is, after permuting points and lines (which changes neither s nor d̄), a circulant; multiplication by a fixed polynomial in F_2[X]/(X^n − 1) has XOR circuits of size O(n log n log log n) (Schönhage; Jukna–Sergeev, Theorem 5.9). For any circuit of that size, (iii) gives 1 + d̄ ≥ n(q + 1)/(e(s + n)) = Ω(√n/(log n log log n)). ∎

## Verification

    python3 verify.py        # about 5 seconds; output in verify.out

The script evaluates each circuit at the n + 1 points 0, e_1, …, e_n, computes S_v and D_v, computes every exposure d_ij exactly (minimal unions over live paths by a Pareto search), and checks (ii) for p = 0, 1/40, …, 1 in exact rational arithmetic, (iii), and the per-mask form (i). It checks:

1. The incidence facts of Corollary 1 for q = 2, 3, 5, 7, and the naive OR circuits for PG(2, 2) and PG(2, 3), where (ii) holds with equality at p = 1 (all 2^n masks T checked).
2. A 13-gate XOR circuit for the Fano plane that uses cancellation (s + m = 20 < |A| = 21, below the bound that holds when d̄ = 0); all inequalities hold (d̄ = 25/21, max_p of the right side of (ii) = 12), for all 128 masks.
3. 1,500 random circuits on 4 to 8 inputs over all 1- and 2-input gates (XOR-biased, with same-wire gates and constant gates), with outputs chosen greedily so that the response matrix is rectangle-free; (i) is checked for all masks when n ≤ 6.
4. That the rectangle-free hypothesis is needed: for J_n − I_n computed by 2n − 1 XOR gates (d_ij = 1), (ii) at p = 1/2 fails for n = 13 and both (ii) and (iii) fail for n = 17.

## Prior and related work

- The base inequality is Nechiporuk's lower bound for rectangle-free matrices (Jukna–Sergeev 2013, Theorem 3.9); the case d̄ = 0 is essentially a restatement of it, extended to circuits whose single-point behaviour is cancellation-free. The fast XOR circuits are Schönhage's (Jukna–Sergeev, Theorem 5.9, and their discussion around (5.3), which already shows that no cancellation-free lower bound can transfer to XOR circuits without loss).
- Looking at a circuit's values on unit vectors is Jukna's representation by unit vectors (S. Jukna, 2010; Jukna–Sergeev, Section 7).
- Cancellation-free circuits: Boyar–Find ([arXiv:1207.5321](https://arxiv.org/abs/1207.5321)); M. G. Find, M. Göös, M. Järvisalo, P. Kaski, M. Koivisto and J. H. Korhonen, "Separating OR, SUM, and XOR circuits" ([arXiv:1304.0513](https://arxiv.org/abs/1304.0513)).
- R. Sengupta and H. Venkateswaran (TCS 2000) define k-cancellative De Morgan circuits and prove lower bounds in terms of k. Their k and our d̄ are incomparable in both directions (for x_1 ⊕ ⋯ ⊕ x_n there are circuits with (k, d̄) = (0, n − 1) and with (n, 0)), and the theorem here does not follow from their results together with the OR bound. With the total number of dropped inputs over the whole circuit, k_dom, one has d̄ ≤ max d_ij ≤ k_dom, but not conversely.
- Tools: random restriction of the input set in the style of color-coding, Nechiporuk's counting, and Jensen's inequality, all standard.
- Where we searched: the full texts of Sengupta–Venkateswaran, Boyar–Find, Find et al., Jukna–Sergeev and Jukna 2010; and web searches on 2026-12-08 for cancellation in linear circuits together with rectangle-free matrices, Nechiporuk, trade-offs with circuit size, and unit-vector / single-point behaviour of circuits computing projective-plane incidence matrices. We did not read Boyar–Peralta and Boyar–Matthews–Peralta in full, Gashkov–Sergeev (2011), or Chapter 13 of Jukna's book "Boolean Function Complexity" (2012). In our search we found no earlier statement of a size-versus-cancellation trade-off of this form. All the ingredients are standard and it may be known; we make no claim to priority.

## Check status

Checked by AI models of two different families (two same-family adversarial checks and a cross-family check); not peer-reviewed; no human has reviewed it. All three rederived the proof without errors and ran independent implementations (circuits for PG(2, 2) and PG(2, 3), random XOR and mixed circuits; one check also ran mutation tests to confirm that its implementation detects errors). The cross-family check added the explicit conventions |A| ≥ 1, 0^0 = 1 and δ ≥ 0, which are stated above.

What was left out: a version with the maximum exposure K in place of the average, which turns any circuit into an OR circuit at a cost of a factor about e(K + 1) ln|A| (checked by one family only); a reformulation in terms of set operations on singletons; and experimental data on the exposure of divide-and-conquer circuits.
