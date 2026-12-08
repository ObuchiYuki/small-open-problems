# The k-controlled NOT needs 2k − 3 Toffoli gates in reversible circuits, with any number of ancillas

## The question

The k-controlled NOT (C^k NOT, also called the k-bit Toffoli or multi-controlled Toffoli) flips a target bit y exactly when all k controls are 1. In fault-tolerant compilation it is built from ordinary Toffoli gates, and the number of Toffoli gates is the main cost.

- T. Khattar and C. Gidney, "Rise of conditionally clean ancillae for efficient quantum circuit constructions", [arXiv:2407.17966](https://arxiv.org/abs/2407.17966) (v2), Quantum (2025). Section 5.2 builds C^k NOT from 2k − 3 Toffoli gates with one clean ancilla, and Section 5.3 does the same with two clean ancillas in logarithmic depth. The introduction and Section 2 call 2k − 3 the "optimal Toffoli count". In the text we read (the arXiv HTML of v2 and the journal version, searched for "optimal" and "lower bound"), we found no proof of, or reference for, a matching lower bound.

The count 2k − 3 is the classical one: compute the k − 2 partial products on clean ancillas, hit the target with one more Toffoli, and uncompute. The question is whether any reversible circuit can do better, for example by using more ancillas or borrowed (dirty) lines.

This entry proves that, in the classical reversible model where NOT, CNOT and SWAP are free and Toffoli gates are counted, nothing can do better: every circuit for C^k NOT that returns all its ancillas uses at least 2k − 3 Toffoli gates, however many ancillas it has.

## Definitions

- Lines. A circuit acts on r = n + w bit lines: n data lines and w clean ancillas. It is a word in NOT, CNOT and SWAP (free; together they generate the affine group AGL(r, 2)) and the Toffoli gate (a, b, c) ↦ (a, b, c ⊕ ab) on any three lines (cost 1 each). The circuit is classical: no measurement, no Hadamard, phase or T gates.
- Clean ancillas start at 0 and must be 0 again at the end, for every input. Dirty (borrowed) ancillas start in an arbitrary state and must be returned to it, for every state. A dirty ancilla is the same thing as a data line on which the target permutation acts as the identity, so dirty ancillas are covered by allowing n > k + 1.
- No garbage: at the end the data lines hold π(z) and all ancillas are restored.
- T_w(π) is the least number of Toffoli gates in a circuit P on n + w lines with P(z, 0^w) = (π(z), 0^w) for every z ∈ F_2^n (∞ if there is none).
- C^k NOT on n ≥ k + 1 data lines: y = x_{k+1} becomes y ⊕ x_1 x_2 ⋯ x_k; all other lines are unchanged.
- c_∧(S), for a set S of Boolean functions, is the multiplicative complexity: the least number of fan-in-2 AND gates in a circuit with free XOR gates and constants that computes all functions in S. deg f is the degree of the algebraic normal form (ANF).

## Result

Theorem. For every k ≥ 2, every n ≥ k + 1 and every number w ≥ 0 of clean ancillas (and any number of dirty ancillas),

    T_w(C^k NOT) ≥ 2k − 3.

Matching upper bounds (all known; listed to locate the theorem):

- k − 2 clean ancillas: the ladder above uses 2k − 3 Toffoli gates. So T_∞(C^k NOT) := min_w T_w(C^k NOT) = 2k − 3 exactly, with no external input.
- one clean ancilla: Khattar–Gidney, Section 5.2, use 2k − 3 Toffoli gates. With their construction, T_w(C^k NOT) = 2k − 3 for every w ≥ 1. (verify.py checks a 5-Toffoli circuit with one ancilla for k = 4; it does not re-implement the general construction.)
- k = 2: T_w = 1 for every w.
- no ancilla and n = k + 1, k ≥ 3: T_0 = ∞. C^k NOT is a single transposition of F_2^{k+1}, while NOT, CNOT, SWAP and Toffoli are even permutations on four or more lines. With spare data lines (n ≥ k + 2, w = 0) the value is not determined here, except T_0 = 4 for k = 3, n = 5. Known circuits with borrowed lines use 4(k − 2) Toffolis (Barenco et al. 1995, Lemma 7.2).

So, in this model, the count 2k − 3 that Khattar–Gidney call optimal is a lower bound for every number of clean and dirty ancillas.

The hypotheses are needed:

- Garbage. If the ancillas need not be restored, k − 1 Toffoli gates suffice (compute the ladder, hit the target, stop). Then k − 1 < 2k − 3 for k ≥ 3.
- Measurement. With measurement and classical feed-forward, the uncomputation of a temporary logical AND needs no Toffoli gate (Gidney 2018), and k − 1 Toffolis suffice. The theorem says nothing about that model.
- Quantum gates. Circuits with Hadamard, phase or T gates are outside the proof, because then the line contents are no longer Boolean functions. We do not know whether the bound holds there.

What is not claimed:

- Nothing about the T-count (2k − 3 Toffolis, each 7 T gates, is not claimed T-optimal).
- Nothing about general Boolean circuit size. The bound is twice the multiplicative complexity k − 1 of the target function. The argument that gives the first k − 1 is the classical degree bound; the factor 2 comes from the obligation to uncompute.

## Proof

Lemma 1 (degree bound; Schnorr). If f ≢ 0 then c_∧(f) ≥ deg f − 1.

Proof. We use induction on c = c_∧(f). If c = 0, f is affine. Let c ≥ 1, and let g_1 = ℓ_1 ℓ_2 be the first AND gate; ℓ_1 and ℓ_2 are affine. If ℓ_1 is constant, g_1 is affine and f has a circuit with c − 1 ANDs. Otherwise change coordinates affinely (this preserves degree and c_∧) so that ℓ_1 = x_1, and write f = x_1 F_1 ⊕ F_0 with F_0, F_1 not depending on x_1. Let d = deg f ≥ 2. Then there is b ∈ {0, 1} with deg f|_{x_1 = b} ≥ d − 1:

- if deg F_0 = d, take b = 0;
- otherwise deg F_1 = d − 1; take b = 0 if deg F_0 = d − 1, and b = 1 if deg F_0 < d − 1 (then F_0 ⊕ F_1 has degree d − 1).

On x_1 = b, gate g_1 = b·ℓ_2 is affine, so f|_{x_1=b} has a circuit with c − 1 ANDs, and induction gives d − 1 ≤ c. ∎

Step 0 (reduction to n = k + 1, no dirty ancillas). Fix the data lines x_{k+2}, …, x_n, and any dirty ancillas, to 0. They are returned unchanged, so they become clean ancillas. This gives a circuit for C^k NOT on k + 1 data lines with w′ = w + (n − k − 1) + (number of dirty lines) clean ancillas and the same Toffoli count. The rest of the proof never uses the number of ancillas. From now on, functions are functions of (x, y) = (x_1, …, x_k, y) ∈ F_2^{k+1}, and π = C^k NOT, π(x, y) = (x, y ⊕ m(x)) with m = x_1 ⋯ x_k. Note that π ∘ π = id.

States. Take a circuit P with T Toffoli gates and P(z, 0) = (π(z), 0). For 0 ≤ t ≤ T let L_t: F_2^{k+1} → F_2^{r} be the contents of the lines, as functions of the input z with the ancillas set to 0, just after the t-th Toffoli gate (L_0 = the input (z, 0)). Let W_t = span(1, coordinates of L_t), a subspace of functions on F_2^{k+1}. Free gates are affine maps on the lines, so they do not change the span. Hence:

- W_0 = A := span(1, x_1, …, x_k, y);
- W_T = span(1, coordinates of (π(z), 0)) = span(1, x_1, …, x_k, y ⊕ m) = A ∘ π.

Fact 1 (one Toffoli). If the t-th Toffoli acts on lines (a, b, c), put H_t = span(1, all line contents except line c), v_t = content of line c, and h_1, h_2 = contents of lines a and b (all taken before the gate). Then W_{t−1} = H_t + ⟨v_t⟩, h_1, h_2 ∈ H_t, and W_t = H_t + ⟨v_t ⊕ h_1 h_2⟩. (Immediate. H_t may equal W_{t−1}.)

Step 1 (cost of a state). W_t ⊆ A + span(g_1, …, g_t), where g_i is the product h_1h_2 of the i-th Toffoli. Hence c_∧(S) ≤ t for every S ⊆ W_t.
Proof: by induction, the two factors of g_t lie in W_{t−1} ⊆ A + span(g_1, …, g_{t−1}). So g_t is one AND of two functions available after t − 1 ANDs, and W_t ⊆ W_{t−1} + ⟨g_t⟩.

Step 2 (running the circuit backwards). Let P^{−1} be the reversed circuit (each gate is its own inverse). Then P^{−1}(π(z), 0) = (z, 0) for all z, so P^{−1} also computes π^{−1} = π and returns its ancillas. Run P^{−1} on input (z′, 0). After it has undone the Toffoli gates T, T − 1, …, s + 1 (that is, T − s Toffolis), its lines hold L_s(π^{−1}(z′)) = L_s(π(z′)), up to the free gates that P applies between its Toffolis s and s + 1; those are affine and do not change spans. So the state of P^{−1} after T − s Toffolis is W_s ∘ π = {f ∘ π : f ∈ W_s}. Step 1 applied to P^{−1} gives

    c_∧(S ∘ π) ≤ T − s  for every S ⊆ W_s.

Step 3 (the first appearance of the top monomial). Let μ(f) be the ANF coefficient of x_1 ⋯ x_k in f. This is a linear functional. Since k ≥ 2, μ vanishes on A, while μ(y ⊕ m) = 1 with y ⊕ m ∈ W_T. Let s be the least index with μ(W_s) ≠ 0, and use Fact 1 for the s-th Toffoli: H_s ⊆ W_{s−1}, v_s ∈ W_{s−1}, so μ vanishes on H_s and on v_s. Since W_s = H_s + ⟨v_s ⊕ h_1h_2⟩, we get μ(h_1 h_2) = 1, where h_1, h_2 ∈ H_s ⊆ W_{s−1} ∩ W_s.

Step 4 (the computing half: s ≥ k − 1). Put Q = {h_1, h_2}. By Step 1, c_∧(Q) ≤ s − 1. Since μ(h_1h_2) = 1, deg(h_1h_2) ≥ k, so c_∧(h_1 h_2) ≥ k − 1 by Lemma 1. Also c_∧(h_1h_2) ≤ c_∧(Q) + 1. Hence c_∧(Q) ≥ k − 2 and s ≥ k − 1.

Step 5 (the uncomputing half: T − s ≥ k − 2). Q ⊆ W_s, so by Step 2, c_∧(Q ∘ π) ≤ T − s. Write h_i = a_i(x) ⊕ y·b_i(x). Then h_i ∘ π = h_i ⊕ m·b_i. Because x_j m = m for every j ≤ k, we have m·b_i = ε_i m with ε_i = b_i(1, …, 1) ∈ F_2.

- If ε_1 = ε_2 = 0, then Q ∘ π = Q and c_∧(Q ∘ π) ≥ k − 2 by Step 4.
- If ε_i = 1, then μ(h_i ∘ π) = μ(h_i) ⊕ 1 = 1. So deg(h_i ∘ π) ≥ k and c_∧(Q ∘ π) ≥ c_∧(h_i ∘ π) ≥ k − 1.

Either way T − s ≥ k − 2.

Step 6. T = s + (T − s) ≥ (k − 1) + (k − 2) = 2k − 3. ∎

Remarks.

- Where each hypothesis is used. "No garbage" is used in W_T = A ∘ π, which makes the reversed circuit start from A in Step 2. "π is an involution" is used in Step 2. The number of ancillas and the dimension of the states are never used.
- The first half (T ≥ k − 1) is the standard observation that each Toffoli adds one product, combined with the degree bound. The second half (another k − 2) is the cost of uncomputing.
- The states and moves of Fact 1 form a graph on subspaces of functions. Step 2 is the statement that this graph, read with the inverse moves, is symmetric under f ↦ f ∘ π. verify.py searches this graph for k = 2, 3.

## Verification

    python3 verify.py        # under a second; output in verify.out

1. Upper bounds: the ladder (k − 2 clean ancillas, 2k − 3 Toffolis) for k = 2, …, 10, and a 5-Toffoli circuit with one clean ancilla for k = 4. Both are simulated on every input, including the check that ancillas return to 0.
2. Hypotheses: with garbage allowed, k − 1 Toffolis compute the target for k = 3, …, 8 (and leave the ancillas dirty). With no ancilla and k + 1 = r lines (r = 4, 5, 6), all free gates and the Toffoli are even permutations while C^k NOT is odd.
3. The proof's state graph, searched exhaustively. States are subspaces of functions of (x, y) containing 1. Moves are those of Fact 1 with no bound on the dimension: H of codimension 0 or 1 in W with W = H + ⟨v⟩, h_1, h_2 ∈ H, W′ = H + ⟨v ⊕ h_1h_2⟩. This relaxation contains the moves of every circuit with any number of ancillas. Each move can be undone by a move, and f ↦ f ∘ π maps moves to moves. So the states at distance ≤ 1 from the target are the images under π of those at distance ≤ 1 from A. For k = 2 the target is one move from A. For k = 3, the 141 states within one move of A and their 141 images under π are disjoint, and the target is not among them. So the distance is at least 3 = 2k − 3, for every number of ancillas at once.

The searches are small cases; the theorem for all k rests on the proof.

## Prior and related work

- Upper bounds. The ladder with k − 2 clean ancillas is textbook. Khattar–Gidney (arXiv:2407.17966, Sections 5.2–5.3) reach 2k − 3 with one or two clean ancillas. They also list constructions with dirty ancillas (4k − 8). Barenco et al., "Elementary gates for quantum computation", Phys. Rev. A 52 (1995), Lemma 7.2, give 4(m − 2) Toffolis with borrowed lines.
- The word "optimal". Khattar–Gidney call 2k − 3 the optimal Toffoli count. We found no proof or citation for it in their text, and the paper does not say which gate set the optimality refers to. The theorem above covers the classical reversible gate set without measurement. It does not settle the question for circuits that also contain Hadamard, phase or T gates.
- Other models. With measurement and Clifford gates free, Beverland, Campbell, Howard and Kliuchnikov, "Lower bounds on the non-Clifford resources for quantum computations", [arXiv:1904.01124](https://arxiv.org/abs/1904.01124), prove lower bounds for C^{k}Z of about k/3 CCZ states in general, and k − 1 in a restricted measurement model (their Lemma 6.6); in that model k − 1 is attained. Dutta et al., [arXiv:2502.01433](https://arxiv.org/abs/2502.01433), bound the Toffoli depth (⌈log₂ k⌉), not the count. A. R. Mazumder, [arXiv:2610.38189](https://arxiv.org/abs/2610.38189), studies the T-count of multi-controlled Toffoli gates in Clifford+T; according to its abstract, the leading constant of that T-count is open. We read only the abstract.
- The model with free affine gates and counted Toffolis is the one of D. Maslov, "Optimal and asymptotically optimal NCT reversible circuits by the gate types", Quantum Inf. Comput. 16 (2016). His Lemma 3 (line contents are affine functions plus combinations of the Toffoli products) is the same observation as Step 1. His results are counting bounds for worst-case functions, not bounds for C^k NOT.
- The degree bound (Lemma 1) is due to Schnorr (1988).
- Where we searched: web searches in December 2026 (Toffoli count lower bound; multi-controlled NOT; 2n − 3 optimal; clean and dirty ancillas; uncomputation), the papers above, and the citing literature of Khattar–Gidney that we could reach. In our search we found no earlier proof of a lower bound of 2k − 3, or of anything above k − 1, for this model. The proof is short and elementary, and it may be known informally. We make no claim to priority.

## What was left out

- Exact values for w = 0 with spare data lines (n ≥ k + 2), apart from k = 3.
- Our own one-ancilla circuits for 5 ≤ k ≤ 7 and a construction with ⌈(k − 2)/2⌉ clean ancillas. They are not needed for the statement, and the first was checked by only one family. The one-ancilla upper bound is cited from Khattar–Gidney.
- An earlier write-up phrased the proof as a walk on subspaces with a looser definition of a move. That definition allows moves that no circuit makes, and under it Step 2 fails (for k ≥ 5 it admits walks of length k + 1). The cross-family check found this. The proof above works directly with circuits.

## Check status

Checked by AI models of two different families (a same-family adversarial check and a cross-family check by Gemini); not peer-reviewed; no human has reviewed it. The cross-family check found two errors in the first write-up: the move definition mentioned above, and the number of ancillas after the reduction in Step 0. Both are corrected here. It also replaced a citation of the degree bound with the elementary proof given as Lemma 1. Its independent exhaustive searches over actual circuits gave exactly 2k − 3 for k = 2, 3, 4 with one clean ancilla (k = 4: all states up to radius 2 from both ends, about 2.2 million), and ∞ with no ancilla and n = k + 1.
