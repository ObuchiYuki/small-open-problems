# Inner product mod 2 needs 2^{Omega(sqrt n)} threshold gates in an exact linear combination (conditional on OpenAI's Fourier rigidity theorem)

## The question

A SUM o THR circuit computes f : {0,1}^m -> {0,1} as an exact real linear combination f = alpha_0 + sum_{i=1}^{s} alpha_i g_i of linear threshold gates g_i(z) = [w.z >= t] (arbitrary real weights); SUM o ETHR uses exact threshold gates [w.z = t]. Finding an explicit (efficiently computable) function that needs superpolynomially many gates has been open since Roychowdhury, Orlitsky and Siu (1994) noted that no interesting lower bounds were known; see R. Williams, CCC 2018, arXiv:1802.09121 (stated there as an explicit Problem); R. Williams, ECCC TR24-142 / FOCS 2024 ("For over 30 years, it has been a notorious open problem ..."); J. Alman and B. Li, arXiv:2509.14489 (2025) ("a major open problem for decades"). The best known unconditional results are for functions in NP (any n^k; Williams 2018); under the Orthogonal Vectors Conjecture IP2 needs 2^{Omega(n)} SUM o ETHR gates (Williams 2024).

In matrix language, a SUM o ETHR circuit of size s for f(x, y) gives an expression of the communication matrix as a combination of s "blocky" (equality) matrices, so it lower-bounds the blocky rank (equality rank). Hambardzumyan, Myasnikov, Riazanov, Shirley and Shraibman ("Spiky rank and its applications to rigidity and circuits", ECCC TR26-030, arXiv:2602.23503, ICALP 2026) ask in Open Problem 1.5 for an explicit real N x N matrix with spiky rank omega((log N)^{5/2}); spiky rank is at most blocky rank and plays the same role for SUM o ReLU circuits that blocky rank plays for SUM o THR. The result below is the blocky-rank / SUM o THR analogue at the level 2^{Omega(sqrt(log N))}; it does not, as stated here, give a spiky-rank bound.

## Result (conditional)

Assume Theorem 1.2 ("Robust lower bound") of OpenAI, "The logarithmic exponent of finite Fourier transforms" (November 24, 2026), and let beta, eta > 0 be its absolute constants. Let n >= 1, N = 2^n, IP2_n(x, y) = x.y mod 2 for x, y in {0,1}^n. If real (or complex) alpha_0, alpha_1, ..., alpha_s and gates g_1, ..., g_s on the 2n input bits, each an ETHR or a THR gate with arbitrary real weights and threshold (types may be mixed, and each gate may read both x and y), satisfy

  IP2_n(x, y) = alpha_0 + sum_{i=1}^{s} alpha_i g_i(x, y)   for all (x, y),

then

  s > min( beta N/2 - 1, sqrt(beta eta / 2) * 2^{sqrt(n)/16} ).

In particular s = 2^{Omega(sqrt n)}. Equivalently, the equality rank (blocky rank) of the Walsh-Hadamard matrix H_n is 2^{Omega(sqrt n)}.

What this is not: it is not unconditional; it is not a 2^{Omega(n)} or N^{Omega(1)} bound; it says nothing about THR o THR, ETHR o ETHR, MAJ o THR, sign or approximate representations, or general Boolean circuits; it does not hold over F_2 (IP2 is a sum of n products there). The constants are astronomically small, so the bound only becomes nontrivial for very large n.

## The assumed theorem

OpenAI's Theorem 1.2 (with one transform, J = 1, G = (Z/2)^n, K = R, no circuit states) gives the rigidity statement the paper itself spells out in its Section 1.2: reducing the rank of the N x N Walsh-Hadamard matrix to beta N requires changing more than eta N 2^{sqrt(n)/8} entries. Formally: if H_n = B + Z with rank B <= beta N, then |supp Z| > eta N 2^{sqrt(n)/8}. This is the only input we use. OpenAI reports a Lean formalization of its results; we have not built it or checked which statement it covers, so we state the result as conditional on the published theorem.

## Proof

Write P for the N x N 0/1 matrix of IP2_n (rows x, columns y) and J for the all-ones matrix; then H_n = J - 2P.

Lemma L. Let E be the N x N matrix of an ETHR gate or a THR gate (as a function of (x, y)). For every integer 1 <= q <= N, E = L + S with rank L <= q and |supp S| <= N^2/q.

Proof. Write the gate's linear form as u(x) - v(y) (u(x) = a.x, v(y) = t - b.y).
(i) ETHR: E[x, y] = [u(x) = v(y)]. Grouping rows by the value of u and columns by the value of v, E is a disjoint union of all-ones rectangles R_j x C_j with pairwise disjoint row sets and column sets. At most q rectangles have |C_j| >= N/q; put them in L (rank <= q). The rest have |C_j| < N/q, so they contain fewer than (N/q) sum_j |R_j| <= N^2/q ones.
(ii) THR: E[x, y] = [u(x) >= v(y)]. Order the columns by v; each row's support is an initial segment. Cut the columns into q consecutive blocks of size at most ceil(N/q). Let L keep, in each row, the blocks entirely inside the row's support. Each row of L is one of at most q nonzero vectors (a union of an initial run of blocks), so rank L <= q, and each row of S = E - L has at most ceil(N/q) - 1 ones, so |supp S| <= N^2/q. QED.

Now suppose IP2_n = alpha_0 + sum alpha_i g_i with s gates, and let E_i be the matrix of g_i. Then P = alpha_0 J + sum alpha_i E_i, so for every q

  H_n = B + Z,  B := (1 - 2 alpha_0) J - 2 sum alpha_i L_i,  Z := -2 sum alpha_i S_i,
  rank B <= s q + 1,  |supp Z| <= s N^2 / q.

If s <= beta N/2 - 1, take q = floor((beta N - 1)/s) >= beta N/(2s); then rank B <= beta N, so the assumed theorem gives s N^2/q > eta N 2^{sqrt(n)/8}, hence s N / q > eta 2^{sqrt(n)/8} and, using q >= beta N/(2 s), 2 s^2 / beta > eta 2^{sqrt(n)/8}, i.e. s > sqrt(beta eta / 2) 2^{sqrt(n)/16}. Otherwise s > beta N/2 - 1. QED.

The same bound follows (with slightly different constants) by a second route: an exact SUM o ETHR representation of size s gives a depth-2 linear circuit for H_n with at most 2sN + 2N wires (Williams 2024, Theorem 2; Alman-Li, Proposition 3.1), and Pudlak's theorem turns the rigidity statement into a lower bound of about floor(beta N) sqrt(eta) 2^{sqrt(n)/16} wires for depth-2 linear circuits for H_n.

## Verification

    python3 verify.py      (under a second)

The theorem is asymptotic and conditional, so the script checks the elementary parts exactly over Q: H_n = J - 2P for n = 1..5; Lemma L for 840 (gate, q) pairs (random real-weight ETHR and THR gates, n = 2..4, all q), with exact rational ranks; and the combined decomposition bound rank B <= sq + 1, |supp Z| <= sN^2/q on a small exact representation. Output in `verify.out`.

## Prior and related work

- OpenAI's Fourier paper (November 24, 2026) does not state this consequence: we searched its text for threshold, ETHR, ReLU, depth-2, blocky, spiky, equality rank and neural, and found none of these in this sense. Its Section 1.2 states the rigidity of the Walsh-Hadamard matrix that we use.
- The implication "depth-2 linear circuit lower bounds for H_n imply SUM o ETHR lower bounds for IP2" is in Alman-Li (Theorem 1.6, Theorem D.4) in the form "no N^{1+o(1)} circuit implies no 2^{o(n)} SUM o ETHR circuit". OpenAI's rigidity gives only N 2^{Theta(sqrt n)} = N^{1+o(1)}, so Theorem 1.6 does not apply as stated; we use the quantitative step inside its proof (equality rank bounds depth-2 circuit size, Williams 2024 Theorem 2 / Alman-Li Proposition 3.1), or Lemma L directly.
- The spiky-rank paper proves the opposite direction (large spiky rank implies rigidity, its Theorem 1.1); Lemma L is the direction "rigidity implies large blocky rank". We did not find Lemma L stated as such in the papers above, but it is elementary.
- Experts aware of both OpenAI's rigidity theorem and Alman-Li would see this consequence immediately; it is a corollary, recorded here because it answers, conditionally, an explicitly stated long-standing question.
- Search (December 2026): the papers above and their citing papers (OpenAlex / Semantic Scholar) up to November 2026, and a web search for SUM o THR / blocky rank lower bounds. In our search we found no earlier statement of a 2^{Omega(sqrt n)} SUM o THR lower bound for IP2, conditional or not.

## Check status

Checked by AI models of two different families (same-family adversarial check and cross-family check); not peer-reviewed; no human has reviewed it. The assumed OpenAI theorem was not checked by us.
