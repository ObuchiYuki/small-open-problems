# One-sided XOR-AND circuits for a pair of quadratic functions: L(f_1) + L(f_2) + L(f_1 ⊕ f_2) ≤ 2s

## The question

R. Mirwald and C. P. Schnorr (TCS 102 (1992) 307–328, Theorem 4.6) state that, for pairs of quadratic forms over F_2, the AND complexity L equals the level-one complexity L_1. The published proof covers only some pairs. In particular, it never covers a pencil whose three nonzero elements are all nondegenerate (see the companion entry [`mirwald-schnorr-pairs-theorems`](../mirwald-schnorr-pairs-theorems/)). So for those pencils the statement is still open.

This entry settles the analogous statement inside a restricted but natural circuit class: one-sided circuits, the F_2 analogue of skew circuits. On infinite families that the published proof does not cover, the minimum number of ANDs in a one-sided circuit equals L_1. No external source poses this question; it is a natural question.

## Definitions

- Model: XOR-AND circuits over F_2 (fan-in-2 AND gates; XOR gates and constants are free; correct on every input).
- One-sided circuit: in every AND gate A_j · B_j, the input B_j is an affine form in the input variables only. The other input A_j is arbitrary: an affine form in the variables XORed with earlier gate outputs, of any degree. Level-one circuits are one-sided.
- For a function f of degree ≤ 2, L(f) is half the rank of the alternating matrix of its quadratic part. This is the AND complexity of f alone (Mirwald–Schnorr, Theorem 3.6).
- For several outputs F = (f_1, …, f_r) and c ∈ F_2^r, write c·F = ⊕ c_i f_i.

## Result

Theorem. Suppose a one-sided circuit with s AND gates computes f_1, f_2, both of degree ≤ 2 (as functions on the whole cube). Then

    L(f_1) + L(f_2) + L(f_1 ⊕ f_2) ≤ 2s.

More generally, if it computes F = (f_1, …, f_r) with every c·F of degree ≤ 2, then

    Σ_{c ∈ F_2^r, c ≠ 0} L(c·F) ≤ 2^{r−1} s.

The sum runs over coefficient vectors, so the statement also holds when the outputs are linearly dependent.

Corollary. Consider a pencil whose three nonzero elements are all nondegenerate and whose L_1 equals ⌈(L(f_1) + L(f_2) + L(f_1 ⊕ f_2))/2⌉. For such a pencil, the minimum number of ANDs over one-sided circuits equals L_1. Examples:

- B_2^{⊕j}: j disjoint copies of the two coordinates of multiplication in F_4. These have 4j variables, all three nonzero elements of rank 4j, and L_1 = 3j.
- B_3 ⊕ B_2^{⊕j}: here B_3 is a 6-variable pair whose three elements all have rank 6, and L_1 = 3j + 5.

The original proof of Theorem 4.6 covers none of these pencils.

What is not claimed:

- This is not a lower bound for general circuits. For B_2^{⊕j} the true general-circuit L is not determined here.
- The r-output form does not give "one-sided = level-one" for three or more outputs. It gives only the counting bound.
- The key pointwise inequality of the proof is false for general circuits (see below). So the method does not extend as it stands.

## Proof

Fix a one-sided circuit with gates g_1, …, g_s. Let output f_c = (affine) ⊕ Σ_j ℓ_{c,j} g_j.

Linearisation. For bits α, β and a branch e = (e_1, e_2) ∈ F_2², put ζ = (e_2 ⊕ 1)α ⊕ (e_1 ⊕ 1)β ⊕ (e_1 ⊕ 1)(e_2 ⊕ 1). Then αβ ⊕ ζ = 1 exactly when (α, β) = (e_1, e_2). Choose a branch e_j for every gate independently and uniformly at random. Evaluate the circuit with each AND replaced by this ζ, where the inputs α_j^e, β_j^e of gate j are computed from the earlier ζ's. Every ζ_j^e is then an affine function of x, and so is every output a_c^e. Set Δ_c(x, e) = f_c(x) ⊕ a_c^e(x) and b_c(x) = E_e (−1)^{Δ_c(x,e)}.

Noise. Fix x. Let η_j = [(α_j^e(x), β_j^e(x)) = (e_{j,1}, e_{j,2})]. The pair (α_j^e, β_j^e) is determined by e_{<j}, and e_j is uniform and independent of e_{<j}. So the η_j are independent Bernoulli(1/4).

Let w_j = g_j(x) ⊕ ζ_j^e(x). In a one-sided circuit β_j^e = B_j(x) is exact, and α_j differs from α_j^e by δA_j = Σ_{i<j} a_{ji} w_i. Hence w_j = η_j ⊕ B_j(x)·δA_j. This means w = T(x) η, where T(x) is unit lower triangular. Therefore Δ_c = u_c(x)·η with u_c = T(x)ᵀ ℓ_c, which is linear in c, and

    b_c(x) = (1/2)^{|u_c(x)|} > 0.

Pointwise bound. Each coordinate j lies in the support of u_c for exactly 2^{r−1} of the 2^r − 1 nonzero c, or for none of them. Hence Π_{c≠0} b_c(x) ≥ 2^{−2^{r−1} s}. For r = 2 this reads b_1 b_2 b_3 ≥ 4^{−s}.

Bias bound. For each fixed branch e, a_c^e is affine. If f_c has degree ≤ 2, then |E_x (−1)^{f_c ⊕ affine}| ≤ 2^{−L(f_c)} (a quadratic form of rank 2h has every Walsh coefficient of absolute value 0 or 2^{−h}). Averaging over e gives 0 < E_x b_c ≤ 2^{−L(f_c)}.

Hölder. Put m = 2^r − 1. Then

    2^{−2^{r−1}s/m} ≤ E_x (Π_c b_c)^{1/m} ≤ Π_c (E_x b_c)^{1/m} ≤ 2^{−Σ_c L(c·F)/m},

and the theorem follows. ∎

Corollary. Every level-one circuit is one-sided, so the minimum over one-sided circuits is at most L_1. The theorem gives at least ⌈Φ⌉, where Φ = (L(f_1) + L(f_2) + L(f_1 ⊕ f_2))/2. Now take B_2^{⊕j}. F_4 multiplication gives c_0 = a_0b_0 ⊕ a_1b_1 and c_1 = a_0b_1 ⊕ a_1b_0 ⊕ a_1b_1. The bilinear matrices of c_0, c_1 and c_0 ⊕ c_1 are invertible, so all three forms have rank 4j and Φ = 3j. Karatsuba's three products per block give L_1 ≤ 3j. All three elements are nondegenerate, so the published proof does not cover this pencil.

The method stops at general circuits. If both inputs of a gate may contain earlier gates, then w_j gains a quadratic term in η, and the pointwise bound can fail. Here is an explicit example: a 4-variable, depth-2 circuit with 5 ANDs.

    g0 = x2 (x1+x2+x3+x4)
    g1 = (x1+1)(x4+1)
    g2 = (x1+x4+1)(x1+x3+x4+1)
    g3 = (x1+x4+g0+g1+1)(g1+g2+1)
    g4 = (x1+x4+g0+g1+g2)(x3+g0+1)

The three outputs g0+g1+g2, g3+g4 and their sum all have degree ≤ 2, and their average biases are 1/8, 9/128 and 27/256. Their product, (243/256)·4^{−5}, is below 4^{−5}. This circuit still satisfies ΣL ≤ 2s, so it is not a counterexample to the inequality itself. Whether L(f_1) + L(f_2) + L(f_1 ⊕ f_2) ≤ 2s holds for all circuits is open. It is implied by the statement of Mirwald–Schnorr's Theorem 4.6 and is weaker than it.

## Verification

    python3 verify.py        # about 10 seconds; output in verify.out

The script:

1. Builds 60 random one-sided circuits (3–5 variables, 2–5 ANDs). It computes b_c(x) exactly by enumerating all 4^s branches, at every point and for every output combination. It checks four things: every b_c(x) is a power 2^{−k}; the pointwise product bound holds; the bias bound holds; and ΣL ≤ 2s holds on every triple of degree ≤ 2 (459 triples, maximum ΣL − 2s = 0).
2. Checks the equality case ΣL = 2s for Karatsuba circuits for B_2^{⊕j} with j = 1, 2, 3.
3. Recomputes the general-circuit example above with exact rational arithmetic.

Random testing is not a proof; the proof is the argument above.

## Prior and related work

- In algebraic complexity, skew circuits (every product has an input as one factor) are standard. The class here is the F_2, functional, XOR-free version.
- Lower bounds for several quadratic forms through the counting bound L_1 ≥ 2^{1−r} Σ L(f) are Mirwald–Schnorr's Theorem 5.3 for level-one circuits. The theorem above extends that bound from level-one circuits to one-sided circuits. In our search we found no earlier statement of this extension. We searched the web on 2026-12-03 (Mirwald–Schnorr together with pairs, level-one and multiplicative complexity of quadratic forms) and the citing papers we had at hand. This was a short search and we make no claim to priority.

## Check status

Checked by AI models of two different families (same-family adversarial check and cross-family check); not peer-reviewed; no human has reviewed it. The cross-family check rederived every step independently. It made one notational correction: the r-output sum runs over coefficient vectors. It also supplied the 5-gate example above, which `verify.py` reproduces exactly.
