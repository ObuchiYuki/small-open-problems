# A padding theorem for multiplicative complexity: c_∧(f ⊕ 1_{x*}·y_1⋯y_m) ≥ c_∧(f) + m

## The question

For a single-output Boolean function on n variables, the only known lower bound for explicit functions is the degree bound c_∧(f) ≥ deg(f) − 1, which never exceeds n − 1. Two published remarks:

- J. Boyar and M. G. Find, "Multiplicative complexity of vector valued Boolean functions", Theoretical Computer Science (2018), [doi:10.1016/j.tcs.2018.02.023](https://doi.org/10.1016/j.tcs.2018.02.023), [arXiv:1407.6169](https://arxiv.org/abs/1407.6169). In arXiv v3 (22 Feb 2018), the first paragraph of Section 3 ("Multiplicative Complexity of an Explicit Vector Valued Function") says that "there is no value of n where a concrete (n, 1)-function has been exhibited" with a proof that more than n − 1 AND gates are needed. The abstract makes the same point.
- Ç. Çalık, M. Sönmez Turan and R. Peralta, "The multiplicative complexity of 6-variable Boolean functions", Cryptography and Communications 11 (2019) 93–107 ([ePrint 2018/002](https://eprint.iacr.org/2018/002)). They report, from a computer enumeration, specific 6-variable functions with c_∧ = 6. In Section 5 they note that even the natural statement c_∧(x_7·f) = 7, for such an f, has no proof yet.

Kojevnikov and Kulikov (CiE 2010) also wrote that no function with multiplicative complexity at least n was known. So the remark that no concrete function above n − 1 is known has been listed as open in several places. This entry gives a padding theorem that carries an excess over n − 1 from a seed function to all larger n. As a result:

- unconditionally, there is a polynomial-time computable family with c_∧ ≥ N + 3;
- conditionally on the computed value of Çalık–Sönmez Turan–Peralta, there is an explicit formula family with c_∧ ≥ N for all N ≥ 6.

## Definitions

- The model is the XOR-AND circuit over F_2: fan-in-2 AND gates; XOR gates and the constant 1 are free; the circuit must be correct on every input.
- c_∧(f) is the minimum number of AND gates in such a circuit. M(n) is the maximum of c_∧ over all functions of n variables.
- For a point x* ∈ F_2^n, 1_{x*} is the indicator function of x* (value 1 at x*, 0 elsewhere).

## Result

Theorem A. For all n ≥ 1 and m ≥ 1, every f: F_2^n → F_2 and every point x* ∈ F_2^n,

    c_∧(f) + m ≤ c_∧( f(x) ⊕ 1_{x*}(x)·y_1 y_2 ⋯ y_m ) ≤ c_∧(f) + n + m − 1,

where y_1, …, y_m are new variables. The same inequality holds for a multi-output tuple when the term is added to one of its components.

All three hypotheses are needed:

- n ≥ 1: for n = 0 and f constant, c_∧(y_1y_2) = 1 < 2.
- m ≥ 1: for f = x_1x_2 and x* = (1, 1), f ⊕ 1_{x*} = 0.
- the coefficient must be the indicator of one point: c_∧(x_1x_2 ⊕ x_1·y) = 1.

Corollaries (unconditional):

1. Propagation. Suppose some g on n_0 ≥ 1 variables has c_∧(g) ≥ n_0 + e. Put F_N(x, y) := g(x) ⊕ x_1⋯x_{n_0}·y_1⋯y_{N−n_0}. Then c_∧(F_N) ≥ N + e for every N ≥ n_0. In particular, M(n + 1) ≥ M(n) + 1 for every n ≥ 1.
2. Direct sums with new variables. c_∧(f ⊕ y z) = c_∧(f) + 1; c_∧(f ⊕ ⊕_{i≤r} y_i z_i) = c_∧(f) + r; and c_∧(f ⊕ y_1⋯y_m) = c_∧(f) + m − 1 for m ≥ 1.
3. A P-computable family with c_∧ ≥ N + 3. Let g* be the first 8-variable function, ordering truth tables as integers, with c_∧(g*) ≥ 11. One exists by counting (see the proof). For N ≥ 9 put F_N := g*(x_1, …, x_8) ⊕ x_1 x_2 ⋯ x_N. Then

       N + 3 ≤ c_∧(F_N) ≤ N + 25.

   g* is a fixed finite object found by exhaustive search. So F_N(x) can be evaluated in time linear in N, and the language {x : F_{|x|}(x) = 1} is in P unconditionally. F_N is a P-computable family, not a function given by a formula. Seeds of growing size (m = ⌊log₂log₂N⌋ variables, for N ≥ 2^256) give excess at least √(log₂N)/2 − 2·log₂log₂N, still computable in polynomial time.

Conditional corollary (depends on a computer enumeration that has not been independently re-run). Let h be the 6-variable function f_2 listed by Çalık–Sönmez Turan–Peralta (Section 4.3, p. 15):

    h = x4x5 ⊕ x3x4x5 ⊕ x2x5 ⊕ x2x4 ⊕ x2x4x6 ⊕ x1x5x6 ⊕ x1x4 ⊕ x1x3 ⊕ x1x2x4x5 ⊕ x1x2x3x6.

Put F_6 := h and, for N ≥ 7, F_N := h(x) ⊕ x_1⋯x_6·y_1⋯y_{N−6}. If c_∧(h) = 6, as reported from their computation, then N ≤ c_∧(F_N) ≤ N + 5 for every N ≥ 6. This statement is conditional. The value 6 comes from their enumeration (38,422 core hours). It is not proved by hand, and neither we nor the checks reproduced it. Without that value, the formula family is only known to satisfy the degree bound.

What is not claimed:

- This entry does not give an unconditional explicit formula with c_∧ ≥ N.
- It does not determine c_∧(F_N) exactly.
- It does not give any growth of the form (1 + ε)N. Theorem A only carries the seed's excess forward.
- It says nothing about the product form c_∧(x_7·f) that Çalık–Sönmez Turan–Peralta ask about; that is a different function.

## Proof

Lemma S+ (removing one gate). Let C have k AND gates, inputs (x, y_1, …, y_m), and compute Φ(x, y). Suppose some AND gate has an input form, a formal XOR of 1, variables and earlier gates, with a nonzero coefficient on some y_j. Let gate i be the first such gate in topological order. Write the y-touching input of gate i as P + λ(y), where:

- P is an XOR of 1, x-variables and gates before i, so P(x) is a function of x alone (every gate before i is y-free);
- λ = Σ λ_j y_j ≠ 0, and after renumbering λ_1 = 1. Put λ′ = λ − y_1.

Then for each c ∈ {0, 1} there is a circuit with k − 1 AND gates on inputs (x, y_2, …, y_m) computing Φ(x, P(x) ⊕ λ′(y′) ⊕ c, y′).

Proof. Substitute the formal expression P ⊕ λ′ ⊕ c for y_1 everywhere. This keeps topological order: the expression uses only gates before i, and y_1 occurs only in gate i or later or in the outputs. The new circuit computes Φ with y_1 replaced, by induction over the gates. The chosen input of gate i becomes the constant c, so gate i is c·(its other input), an XOR of earlier things. Inline it and delete the gate. ∎

Theorem A, lower bound. We use induction on m, with the claim: if some circuit with k ANDs computes Φ = f ⊕ 1_{x*}·y_1⋯y_m, then c_∧(f) ≤ k − m.

- Some gate touches y. Otherwise Φ = Φ_0(x) ⊕ Σ ε_j y_j. For m ≥ 2 this contradicts the degree-m monomial at x = x*. For m = 1, Φ(x, 1) ⊕ Φ(x, 0) = 1_{x*}(x) would be constant, which is false since n ≥ 1.
- Apply Lemma S+. Φ is symmetric in y, so renumbering is harmless. The new circuit has k − 1 gates and computes f ⊕ 1_{x*}(x)·(P(x) ⊕ λ′(y′) ⊕ c)·y_2⋯y_m. The product 1_{x*}·y_2⋯y_m is nonzero only at the single point (x*, 1, …, 1), and there the middle factor is the constant P(x*) ⊕ λ′(1, …, 1) ⊕ c. Choose c to make it 1 when m ≥ 2, and 0 when m = 1. The new circuit then computes f ⊕ 1_{x*}·y_2⋯y_m (or f itself when m = 1), and induction finishes.

Upper bound. Combine a circuit for f with the product of the n + m literals (x_i ⊕ x*_i ⊕ 1) and y_j, which uses n + m − 1 ANDs. ∎

Corollary 1. Apply Theorem A with x* = (1, …, 1). For M(n + 1) ≥ M(n) + 1, take m = 1 and f of maximal complexity.

Corollary 2. This uses the same argument. In the first case, (x, z) plays the role of x; after the substitution, set z := 0, which is free. The third case keeps track of a coefficient U(x) ≢ 0, choosing c so that U·(P ⊕ c′) ≢ 0.

Corollary 3. A circuit with k ANDs on n variables is determined by choosing, for each gate i, a 2-dimensional subspace of a space of dimension n + i − 1, together with an output combination. So at most Π_{i=1}^{k} (2^{n+i−1} − 1)(2^{n+i−1} − 2)/6 · 2^{n+1+k} functions have c_∧ ≤ k. For n = 8 and k = 10 this number is below 2^{244} < 2^{256}, so some 8-variable function has c_∧ ≥ 11. (The cruder bound 2^{k²+2kn+2k+n+1} of Boyar–Peralta–Pochuev 2000, Lemma 15, is not enough here.) Theorem A with f = g*, x* = (1, …, 1) and m = N − 8 gives c_∧(F_N) ≥ 11 + N − 8. For the upper bound, M(8) ≤ 2^4 − 1 + 2^4 − 4 − 1 = 26 (the same value as Boyar–Peralta–Pochuev 2000, Theorem 6), plus N − 1 ANDs for the product.

Conditional corollary. Corollary 1 with n_0 = 6 and e = 0, given c_∧(h) = 6. The upper bound is 6 + (N − 1).

## Verification

    python3 verify.py        # about 2 seconds; output in verify.out

1. The proof run as an algorithm. The script builds 1,000 random circuits computing f ⊕ 1_{x*}·y_1⋯y_m, with 1–4 x-variables, 1–3 y-variables and up to 3 extra gates for f. Each circuit has the product built in random order, redundant y-touching gates, and cancelling gate terms. The script then performs the m elimination steps of the proof (first y-touching gate, Lemma S+, the choice of c). After every step it checks by full truth table that the circuit computes f ⊕ 1_{x*}·(remaining y's), and at the end that a circuit for f with exactly k − m ANDs remains. This tests the procedure; it is not a substitute for the proof.
2. The integer inequality for the counting bound at n = 8, k = 10; the value 26; and the excess values for the growing seeds.
3. The seed h has degree 4 and depends on all 6 variables. So the degree bound alone gives only 3. The value 6 is not checked; see the conditional statement.

## Prior and related work

- The question comes from Boyar–Find (TCS 2018; arXiv v3, Section 3, first paragraph, and the abstract), Kojevnikov–Kulikov (CiE 2010, Section 1) and Çalık–Sönmez Turan–Peralta (2019, Sections 1 and 5).
- Çalık–Sönmez Turan–Peralta were the first to report a specific n-variable function with c_∧ > n − 1, at n = 6. Their result is computational. The conditional family above extends their seed to every N ≥ 6; the credit for the seed is theirs.
- Existence of n-variable functions with c_∧ ≥ n for n ≥ 7 by counting is due to Codish et al. (2015), and the counting bound to Boyar–Peralta–Pochuev (2000). Corollary 3 only adds Theorem A to make the family uniform.
- The degree bound is due to Schnorr (1989). Mirwald–Schnorr (1992) have additivity of direct sums for quadratic forms.
- Where we searched for this lemma or these consequences: web searches on 2026-12-03 (explicit functions with multiplicative complexity above n − 1); Boyar–Peralta–Pochuev 2000, Boyar–Find, Çalık–Sönmez Turan–Peralta (2019, 2020), Sönmez Turan–Peralta (2015, 2021), Sönmez Turan (2022, 2024) and Kojevnikov–Kulikov 2010; and the citing papers we had at hand. In our search we found no earlier statement of Theorem A or of M(n + 1) ≥ M(n) + 1, and no newer explicit family. The most recent status statement we saw (Sönmez Turan, ePrint 2024/133) says the distribution is known only up to 6 variables. We make no claim to priority.

## Check status

Checked by AI models of two different families (same-family adversarial check and cross-family check); not peer-reviewed; no human has reviewed it. The cross-family check rederived the proofs independently and ran exhaustive checks over all functions with n + m ≤ 5 (no violation). It compared the seed formula with the original PDF page and added the edge hypotheses n_0 ≥ 1 and m ≥ 1 stated above. The seed value c_∧(h) = 6 was not independently reproduced by either check.
