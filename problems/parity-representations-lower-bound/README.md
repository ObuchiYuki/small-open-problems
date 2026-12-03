# t-parity representations need dimension 2^{(0.618...-o(1))t} (Hrubes's Problem 1 has answer "no"; conditional on OpenAI's Corollary 6.2)

## The question

Let F be a field with char F != 2, and use the bilinear product <u, v> = sum_i u_i v_i (no conjugation). Let Even_t be the set of even-size subsets of [t]. A map xi: Even_t -> F^D is a t-parity representation of dimension D if, for all A, B in Even_t,

    <xi(A), xi(A)> = 1,   and   <xi(A), xi(B)> = 0 whenever A != B and |A cap B| is even.

Let D_F(t) be the least such D. P. Hrubes, "A subquadratic upper bound on sum-of-squares composition formulas" (CCC 2024; ECCC TR24-099, Section 7), introduces these objects, proves 2^{floor(t/2)} <= D(t) <= 2^{(H(1/4)+o(1))t} < 2^{0.82t} (H the binary entropy; his Lemma 9), and asks as Problem 1, over C: is there a t-parity representation of dimension 2^{(0.5+o(1))t}? He notes that a positive answer would give sum-of-squares formulas with sigma_C(n, n) <= n^{1.5+o(1)} and sigma_C(n, n^2) <= n^{2+o(1)}. (The LIPIcs version of the paper numbers the same statements differently: Section 6, Lemma 7.)

## Premise

This entry is conditional on one published theorem, which we did not check:

Premise (OpenAI, "Euclidean geometry in the asymptotic spectrum of tensors", 2026-11-24, Corollary 6.2, Section 6.1, with the wire dimensions of its Theorem 4.1 at delta = 0). Fix tau, upsilon > 0. There are integers d_X(N), d_Y(N) with log2 d_X(N) = N tau + o(N) and log2 d_Y(N) = N upsilon + o(N) such that, if R_N is the least R for which the two-wire tensor [x = v][y = u] (x, v in [d_X], y, u in [d_Y]) is a sum A + B with A of flattening rank <= R across {x, y} | {u, v} and B of flattening rank <= R across {x, u} | {y, v}, then over every field lim_{N -> infinity} (log2 R_N)/N = sqrt(tau^2 + upsilon^2).

## Result (conditional on the premise)

For every field F with char F != 2,

    liminf_{t -> infinity} (log2 D_F(t)) / t >= (sqrt5 - 1)/2 = 0.6180339...

Equivalently, for every eps > 0, D_F(t) >= 2^{((sqrt5 - 1)/2 - eps) t} for all sufficiently large t (not only for infinitely many t).

Consequently the answer to Hrubes's Problem 1 is "no": over C (and over every field of characteristic != 2) there is no t-parity representation of dimension 2^{(0.5+o(1))t}, even along a subsequence of t.

Together with Hrubes's upper bound (stated by him over C), for F = C every accumulation point of (log2 D_F(t))/t lies between (sqrt5 - 1)/2 = 0.61803... and H(1/4) = 0.81127...:

    (sqrt5 - 1)/2 <= liminf (log2 D_C(t))/t   and   limsup (log2 D_C(t))/t <= H(1/4).

(The upper bound is Hrubes's. We do not claim that the limit exists, and we do not claim the constant (sqrt5 - 1)/2 is tight: the method cannot do better, and the gap up to H(1/4) is open.)

The lower bound also applies to the weaker objects defined only on sets of size divisible by 4 (see Lemma 3). Problem 2 of Hrubes (an upper bound O(2^{(1-eps)t}) over R) is not addressed.

## Proof

Write R_F(n, m) for the least R such that T_{n,m}(x, y, u, v) = [x = v][y = u] (x, v in [n]; y, u in [m]) is A + B with A of flattening rank <= R across {x, y} | {u, v} and B of flattening rank <= R across {x, u} | {y, v}. Under x = X+, v = X-, y = Y+, u = Y- these are exactly the premise's cuts X+Y+ | X-Y- and X+Y- | X-Y+, so R_N = R_F(d_X(N), d_Y(N)).

Lemma 1 (monotonicity). If n' <= n and m' <= m then R_F(n', m') <= R_F(n, m). Restrict all four indices to initial segments: T_{n,m} restricts to T_{n',m'}, and flattenings of a restriction are submatrices.

Lemma 2 (formula gives decomposition). Let char F != 2. If (sum_p a_p^2)(sum_q b_q^2) = sum_{l <= s} z_l^2 with bilinear z_l = sum_{p,q} c^l_{pq} a_p b_q, then R_F(n, m) <= s. Put G(p, q, p', q') = sum_l c^l_{pq} c^l_{p'q'} and G^beta(p, q, p', q') = G(p, q', p', q). Comparing coefficients: a_p^2 b_q^2 gives G(p, q, p, q) = 1; a_p^2 b_q b_{q'} (q != q') gives 2G(p, q, p, q') = 0, and symmetrically for p != p', q = q'; a_p a_{p'} b_q b_{q'} (p != p', q != q') gives 2G(p, q, p', q') + 2G(p, q', p', q) = 0. Hence 2G + 2G^beta = 4[p = p'][q = q']. G has rank <= s across {p, q} | {p', q'} and G^beta has the same rank across {p, q'} | {p', q}; divide by 4. With x = p, y = q, u = q', v = p' these are the two cuts.

Lemma 3 (parity representation gives formula). Let char F != 2, let xi be a t-parity representation of dimension D, let Z_0(t) = {A subset of [t] : |A| = 0 mod 4}, and let n = 2^r with r = ceil((t+1)/2). By Hurwitz-Radon (rho(2^r) >= 2r >= t + 1; see also Hrubes, Lemma 6) there are t integer n x n matrices e_1, ..., e_t that are skew-symmetric, orthogonal and pairwise anticommuting; integer matrices work over every field. Then sigma_F(n, |Z_0(t)|) <= nD. For A in Z_0(t) let e_A be the product of the e_i, i in A, in increasing order, and H_A = e_A (x) xi(A) (an n x nD matrix). For x in F^n, y in F^{Z_0(t)} put z = sum_A y_A x H_A. Then H_A H_B^T = <xi(A), xi(B)> e_A e_B^T, and

- e_A^T = (-1)^{|A|(|A|+1)/2} e_A = e_A for |A| = 0 mod 4, so H_A H_A^T = e_A^2 = I;
- e_A e_B = (-1)^{|A||B| - |A cap B|} e_B e_A = (-1)^{|A cap B|} e_B e_A when |A|, |B| = 0 mod 4, so for A != B, H_A H_B^T + H_B H_A^T = <xi(A), xi(B)> (1 + (-1)^{|A cap B|}) e_A e_B = 0 (the bracket vanishes for odd intersections, the inner product for even ones).

So z z^T = (x x^T)(y y^T), a formula [n, |Z_0(t)|, nD]. Only the restriction of xi to Z_0(t) is used. Restricting to one class mod 4 matters: if sizes 0 and 2 mod 4 are mixed and some odd-intersection product is nonzero, the identity fails (the script has a minimal example). Finally |Z_0(t)| = 2^{t-2} + 2^{t/2-1} cos(pi t/4) >= 2^{t-3} for t >= 3.

Proof of the result. Let D = D_F(t). Lemmas 3 and 2 give R_F(n, m) <= nD with n = 2^r, log2 n <= t/2 + 1, and m = |Z_0(t)| >= 2^{t-3}. Apply the premise with (tau, upsilon) = (1, 2). Fix eta in (0, 1) and put N = floor((1 - eta) t/2). Then log2 d_X(N) = N + o(N) <= (1 - eta/2) t/2 <= r and log2 d_Y(N) = 2N + o(N) <= (1 - eta/2) t <= t - 3 for all large t (the gaps eta t/4 and eta t/2 are linear in t and absorb the o(N) terms), so d_X(N) <= n and d_Y(N) <= m. By Lemma 1,

    log2 n + log2 D >= log2 R_F(n, m) >= log2 R_N = sqrt5 N - o(N).

Hence log2 D >= (sqrt5/2)(1 - eta) t - t/2 - o(t) for all large t, so liminf (log2 D)/t >= (sqrt5/2)(1 - eta) - 1/2 for every fixed eta; let eta -> 0. A representation of dimension 2^{(0.5+o(1))t} along any infinite set of t would contradict this, since (sqrt5 - 1)/2 > 1/2.

## Verification

    python3 verify.py      (about 3 seconds)

The theorem is asymptotic and conditional, so the script checks the elementary parts exactly (standard library, integers and rationals): the seven octonion matrices; the two sign rules on all 128 subsets of a 7-set (16384 ordered pairs); the formula for |Z_0(t)| and the bound >= 2^{t-3} for t = 3..30, and rho(2^r) >= 2r; Lemma 3 at t = 7, n = 8 for a parity representation on Z_0(7) with 17 odd-intersection pairs of product 3/5, as the exact matrix identities H_A H_A^T = I and H_A H_B^T + H_B H_A^T = 0 (so the formula [8, 36, 288] holds identically), and the failing control with sets of sizes 2 and 4 mixed; Lemma 2 on that [8, 36, 288] formula (2G + 2G^beta = 4 times the wire, for all index tuples); and the two constants. Output in `verify.out`.

## Prior and related work

- The premise is OpenAI's theorem. Its paper does not mention parity representations, Hurwitz, or sums of squares (keyword scan of the text).
- S. Sra, "Euclidean tensor prices and sharp multiquadratic composition bounds" (2026-11-25, hexagon:2611.01066), Theorem 1.1 (assuming the Euclidean price theorem of the same OpenAI paper and Khoruzhii's integral crossing lemma) gives sum-of-squares exponents n^{||beta||_2 + o(1)} for block sizes n^{beta_i} when -1 is a sum of squares; its case beta = (1, 2) is sigma_C(n, n^2) = n^{sqrt5 + o(1)}. That equality is Sra's, not ours. Combined with Hrubes's remark that a positive answer to Problem 1 would give sigma_C(n, n^2) <= n^{2+o(1)}, it already implies the answer "no" to Problem 1 (since sqrt5 > 2). What this entry adds is the explicit exponent (sqrt5 - 1)/2 for D_F(t) itself, over every field of characteristic != 2, via Lemma 3. Sra's text does not contain the word "parity".
- Khoruzhii's crossing note and the anonymous "Eurekist" note (2026-11-08) give upper bounds for sigma_C(n, n); the Eurekist note treats Problem 1 as open. Neither gives a lower bound on D(t).
- Lemma 2 is the standard dictionary between sum-of-squares formulas and two-term crossing decompositions, in the spirit of Hrubes-Wigderson-Yehudayoff, "Non-commutative circuits and the sum-of-squares problem" (J. AMS 2011); we prove the form we use directly. The sign rule of Lemma 3 is Hrubes's Lemma 8.
- Not read in full: Hrubes-Iyer, ECCC TR26-151 (2026-08-21), "Sparse polynomials and orthogonal representations of combinatorial graphs" (download failed; its abstract concerns real orthogonal representations, a different inner product). Whether it contains an equivalent statement is unchecked.
- Search (December 2026): the papers above, Hrubes's problem statements, and a web search for a published answer to Problem 1. In our search we found no earlier statement of the exponent (sqrt5 - 1)/2 for D_F(t). This is a short corollary of the premise; we make no priority claim.

## Check status

Developed with AI assistance (Claude by Anthropic). Checked by an adversarial review from the same model family and by an independent referee from a different family (ChatGPT, OpenAI), who re-ran and re-implemented the computations; not peer-reviewed; no human has reviewed it. The premise (OpenAI's Corollary 6.2) was not checked by us or by the referee; the referee checked our quotation of it against the paper.

What was left out: a finite form of the bound (with an explicit -O(sqrt t) error term), which depends on further internal statements of the OpenAI paper and was not audited; and the equality sigma_C(n, n^2) = n^{sqrt5 + o(1)}, which is Sra's Theorem 1.1 and is not claimed here.
