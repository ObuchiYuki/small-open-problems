# Border rank can increase under reduction mod 2: an explicit 94 x 94 x 94 integer tensor

## The question

For a matrix with integer entries, the rank of its reduction mod p is at most its rank over Q. Krishna and Makam showed that this fails for the rank of 3-tensors: the 3 x 3 permanent tensor per_3 has rank 4 in characteristic 0 and rank 5 in characteristic 2 (S. Krishna, V. Makam, "On the tensor rank of the 3 x 3 permanent and determinant", Electronic Journal of Linear Algebra 37 (2021); arXiv:1801.00496, https://arxiv.org/abs/1801.00496). They also ask about border rank:

- Problem 3.7 of the journal version (Problem 3.5 in the arXiv version): what is the border rank of det_3 (= per_3 in characteristic 2) over an algebraically closed field of characteristic 2? It is known to be 4 or 5. If it is 5, per_3 would be an example where border rank grows under reduction mod 2.
- Problem 6.6: is the ratio of the rank in characteristic p to the rank in characteristic 0 bounded, for binary tensors?

The natural border-rank analogue of their observation is: can the border rank of the reduction mod p of an integer tensor be larger than its rank (or border rank) over Q? We found this posed only implicitly (through Problem 3.7, and in the setting of commutative algebras by B. Poonen, "The moduli space of commutative algebras of finite rank", J. Eur. Math. Soc. 10 (2008), Warning 6.8, arXiv:math/0608491). So: no external source states exactly this question; it is the border-rank version of the phenomenon Krishna and Makam exhibit for rank.

## Result

Let k be an algebraic closure of F_2. Let a_l, b_l, c_l (l = 1, ..., 94) be the integer vectors in `tensor_data.json` (rows of the 94 x 94 matrices LA, LB, LC; entries 0, 1, 2), and

  T := (1/2) * sum_{l=1}^{94} a_l (x) b_l (x) c_l  in Z^{94 x 94 x 94}.

Then:

1. T has integer entries, and its rank over Q is exactly 94 (equivalently over C, since the flattenings have rank 94).
2. The reduction T-bar := T mod 2, viewed over k, has border rank at least 95.

So the border rank of the reduction mod 2 of an integer tensor can exceed its rank over Q. (The gap is 1 here; we do not determine brk(T-bar) exactly.)

This does not answer Krishna-Makam Problem 3.7 (det_3) or Problem 6.6 (a ratio question for binary tensors; T is not binary, its entries go up to 9). It gives an explicit instance of the border-rank version of the phenomenon they describe.

The lower bound does not come from equations. Any polynomial with integer coefficients that vanishes on all tensors of border rank at most 94 over Q vanishes at the integer tensor T, hence (mod 2) at T-bar. So no equation obtained by reducing such integer equations mod 2 (flattenings, Koszul flattenings, and so on, written over Z) can see the jump. For instance, in our computations the Koszul flattening of T-bar gives only the bound 48 (this number is not reproduced by `verify.py`). The proof instead classifies degenerations directly.

## Where the tensor comes from

The columns of the three 16 x 94 matrices `GA_mm`, `GB_mm`, `GC_mm` in `tensor_data.json` are 4 x 4 matrices over F_2. Columns 0-46 are the rank-47 decomposition D of the 4 x 4 matrix multiplication tensor <4,4,4> over F_2 found by AlphaTensor (A. Fawzi et al., Nature 610 (2022); public data `factorizations_f2.npz`). Columns 47-93 are gD for a fixed symmetry g of <4,4,4> (X, Y, Z) -> (PXQ^-1, QYR^-1, RZP^-1), P, Q, R in GL_4(F_2). So the 94 rank-one tensors x_l = alpha_l (x) beta_l (x) gamma_l sum to 0 mod 2 ("zero-sum configuration"). Kauers and Moosbauer report that such rank-47 schemes do not lift to Z/4 (arXiv:2212.01175, "Flip graphs for matrix multiplication"); the obstruction to lifting the configuration to Z/4 is what T-bar records. The integer vectors a_l are 0/1 lifts of alpha_l in the first 16 coordinates and 2 x (0/1) in the remaining 78 coordinates.

## Notation and the structure of T-bar

Write r = 94. In each of the three factors k^94 split the coordinates as x = (u, z), u in k^16 (coordinates 0..15), z in k^78 (coordinates 16..93). Let alpha_l(u) := sum_{i<16} LA[l,i] u_i mod 2 and mu_A(z)_l := sum_q (LA[l,16+q]/2) z_q mod 2; similarly beta_l, mu_B, gamma_l, mu_C. Put W_A := {(alpha_l(u))_l : u in k^16} in k^r (a 16-dimensional code), and W_B, W_C similarly. For vectors s, t in k^r write s o t for the coordinatewise product.

Facts checked by `verify.py` (items 1-3):

- (zero sum) sum_l alpha_l (x) beta_l (x) gamma_l = 0. Hence v o w lies in W_A^perp for v in W_B, w in W_C (and cyclically).
- (lattice basis) (u, z) -> alpha(u) + mu_A(z) is a bijection k^94 -> k^r, so mu_A identifies Q_A := k^78 with k^r / W_A; same for B, C.
- (shape) T-bar = kappa + T_eq, where
  T_eq((u,z),(v,z'),(w,z'')) = <z, v o w> + <z', u o w> + <z'', u o v>
  (pairing k^r/W_A with W_A^perp; here u stands for alpha(u), etc.), and kappa(u,v,w) = (1/2) sum_l alpha~_l(u) beta~_l(v) gamma~_l(w) mod 2 is a trilinear form on W_A x W_B x W_C (0/1 lifts). Expanding (1/2) prod (u~ + 2z)(v~ + 2z')(w~ + 2z'') gives exactly this.

Let delta : (+)_X Hom(W_X, k^r/W_X) -> (W_A (x) W_B (x) W_C)^* be delta(zeta)(u,v,w) = <zeta_A u, v o w> + <zeta_B v, u o w> + <zeta_C w, u o v>. Changing the complement of W (the substitution z -> z + zeta(u)) shows T_eq + c is isomorphic to T_eq + c + delta(zeta) for every trilinear c (no extra terms appear because T_eq is linear in z).

## Hypotheses checked by the script

(H1) every coordinate l lies in the support of all three codes; the only d in k^r with d o W_X in W_X for X = A, B, C are the scalars; T-bar is concise (flattening ranks 94, 94, 94).
(H2) the 111-algebra of T-bar, {(X, Y, Z) in gl_94^3 : T-bar(X., ., .) = T-bar(., Y., .) = T-bar(., ., Z.)}, has dimension 94. It contains 1 and, for each e in k^r, the operator (u, z) -> (0, [e o u]) on each factor (since T-bar(e.x, y, w) = sum_l e_l alpha_l beta_l gamma_l is symmetric); by (H1) these span a 94-dimensional algebra k.1 (+) I with I^2 = 0. So the 111-algebra equals k.1 (+) I.
(Span) the 94 tensors x_l span a space of dimension 93 (the only relation is sum x_l = 0).
(Distinct) the columns of each generator matrix are pairwise distinct.
(Tangent) for every l, the tangent space of the Segre cone at x_l meets span{x_m} only in k.x_l.
(R_A) the only rank-one elements of M_A := span{beta_l (x) gamma_l} (over k, not only over F_2) are the multiples of the beta_l (x) gamma_l. (R_B) the same for span{alpha_l (x) gamma_l}.
  Certificate: let I be the ideal generated by the 178 bilinear forms beta^T C gamma cutting out M_A. In bidegree (3,1), dim S/I = 94 = the rank of evaluation at the 94 known points, so I_(3,1) is exactly the space of (3,1)-forms vanishing at those points; in particular every b_i b_j (b_i + b_j) g_k lies in I (all 1920 checked). Hence any point (beta, gamma) of V(I) over k satisfies beta_i beta_j (beta_i + beta_j) = 0 for all i, j, so beta is a multiple of an F_2-rational vector. An exhaustive search over all 65535 nonzero beta in F_2^16 finds a nonzero gamma-solution only for the 94 known beta_l, each with a one-dimensional gamma-space.
(Smooth) the zero-sum scheme Z = {(G_A, G_B, G_C) in (k^{16 x 94})^3 : sum_l G_A[:,l] (x) G_B[:,l] (x) G_C[:,l] = 0} is smooth at our point: its Zariski tangent space has dimension 999, and the orbit of the point under GL_16^3, the coordinate scalings (s^A_l s^B_l s^C_l = 1), and the symmetry group of <4,4,4> acting on the first 47 columns only (these act on Z because each half sums to <4,4,4>) has tangent directions spanning 999 dimensions. So dim(orbit) >= 999 >= dim of Z at the point, and Z is smooth there. (Computed in matrix coordinates `G*_mm`, whose codes equal W_A, W_B, W_C.)
(Stab) dim Lie Stab(T-bar) = 233 and dim Lie Stab(T_eq) = 234, where Lie Stab(S) = {(X, Y, Z) : X.S + Y.S + Z.S = 0}. In particular T-bar is not isomorphic to T_eq.
Also checked: [kappa] is not in im(delta) (the configuration does not lift to Z/4). This is an equivalent second route to the last step; see the remark there.

All of these except (R_A), (R_B) are statements of linear algebra over F_2, so they hold over k with the same dimensions.

## Proof

Part 1. By construction T is (1/2) times a sum of 94 integer rank-one tensors, and the script checks all entries of that sum are even, so T is an integer tensor of rank at most 94 over Q. Its flattenings mod 2 have rank 94, so some 94 x 94 minor of each integer flattening is odd, hence nonzero; so the rank over Q (and over C) is at least 94.

Part 2. Suppose, for contradiction, that T_0 := T-bar has border rank at most r = 94 over k.

(S1) Then there are a = k[[e]], K = k((e)), and g(e) in GL_r(K)^3 with g(e).<r> integral and with reduction T_0 at e = 0 (<r> is the unit tensor). Indeed, the set of border rank at most r is the closure of the orbit GL_r^3.<r>; take an irreducible curve through T_0 meeting the orbit, lift it to a curve in GL_r^3, and complete at the point over T_0. Equivalently: there are lattices Lambda_X in K^r (X = A, B, C) on which F := sum_m x_m y_m z_m is integral and reduces to T_0.

(S2) Let pr_m(Lambda_A) = e^{a_m} a, and let alpha^(m) : Lambda_A/e -> k be the leading coefficient of the m-th coordinate (nonzero); same for b_m, c_m, beta^(m), gamma^(m). Put n_m := -(a_m + b_m + c_m).

(S3) Let g be minimal with e^g iota_m in Lambda_A (iota_m the m-th coordinate idempotent) and y_m := [e^g iota_m] != 0. Integrality gives g + b_m + c_m >= 0 and T_0(y_m, ., .) = [g + b_m + c_m = 0] beta^(m) (x) gamma^(m). Since T_0 is concise, g = n_m + a_m and T_0(y_m, ., .) = beta^(m) (x) gamma^(m) has rank 1.

(S4) From the shape of T-bar: if T_0(x, ., .) has rank 1 then x lies in the Q_A-part (if the W-part u of x is nonzero, the blocks Q_B x W_C and W_B x Q_C of the bilinear form are both nonzero, because u o W_C != 0 by (H1) and k^r/W_B pairs perfectly with W_B^perp, while the block Q_B x Q_C is zero; a rank-one form f (x) g with that zero block would kill one of the two other blocks). Hence beta^(m) (x) gamma^(m) is in M_A. Likewise alpha^(m) (x) gamma^(m) is in M_B.

(S5) By (R_A), (R_B), (Distinct) there is pi(m) = l with (alpha^(m), beta^(m), gamma^(m)) a coordinatewise multiple of (alpha_l, beta_l, gamma_l): p^(m) := alpha^(m) (x) beta^(m) (x) gamma^(m) = lambda_m x_{pi(m)}, lambda_m != 0.

(S6) Let R := {E in K^r : E Lambda_X in Lambda_X for X = A, B, C}, an a-order of rank r. R/eR embeds into the 111-algebra of T_0 (an E whose actions on the three reductions all vanish lies in eR), which by (H2) is 94-dimensional, so R/eR is isomorphic to k.1 (+) I, a local algebra. Therefore R is in a.1 + e a^r. From (S3), e^{n_m} iota_m is in R, so n_m >= 1. For E in R with E in e a^r, its class [E] in I acts by T_0([E]x, y, w) = (sum_l [E]_l x_l)(u, v, w).

(S7) pi is injective. If pi(m) = pi(m') = l with m != m', the saturated rank-2 submodule R_{mm'} = R cap (K iota_m + K iota_m') has a 2-dimensional image in I. For E = E_m iota_m + E_m' iota_m', F(Ex, y, z) = E_m e^{-n_m} P_m + E_m' e^{-n_m'} P_m' with P_m a rank-one form over a, P_m(0) = lambda_m x_l. Integrality forces either no negative powers (then the reduction lies in k x_l), or equal orders d > 0 with u P_m == u' P_m' mod e^d (u, u' units). Two arcs on the Segre cone that agree mod e^d have e^d-coefficient difference in the Zariski tangent space at the base point (Taylor expansion of the 2 x 2 minors). So in all cases sum_l [E]_l x_l lies in T_{x_l}(Segre cone) cap span{x_m}, which is k x_l by (Tangent). By (Span), e -> sum e_l x_l is injective on I, so [E] is in k e_l: a 2-dimensional space maps injectively into a 1-dimensional one, a contradiction.

(S8) So pi is a bijection, and R = a.1 + sum_m a e^{n_m} iota_m.

(S9) Let N := max n_m. Integrality of F = sum_m e^{-n_m} P_m gives sum_{n_m = N} lambda_m x_{pi(m)} = 0; by (Span) all n_m = N and all lambda_m equal a common lambda.

(S10) By Nakayama, Lambda_A = (span of lifts of a basis of W_A) + sum_m a e^{N + a_m} iota_m. After rescaling coordinates by e^{-a_m} etc., Lambda_A = W~_A + e^N a^r and F = e^{-N} sum_m x_m y_m z_m; the triple (W~_A, W~_B, W~_C) mod e^N is a k[e]/e^N-point of the zero-sum scheme lying over W' := (W_A, W_B, W_C) transformed by a monomial map (the permutation pi and coordinate scalings with s^A_m s^B_m s^C_m = lambda). Expanding F in the coordinates (u, z) <-> u~ + e^N z gives T_0 isomorphic to T_eq(W') + c', where c' is the e^N-coefficient of sum_m u~_m v~_m w~_m divided by e^N. The monomial map is an automorphism of the zero-sum scheme (it multiplies the equations by lambda), so by (Smooth) the scheme is smooth at W' and the k[e]/e^N-point lifts to k[e]/e^{N+1}. Writing the lift as G~ + e^N Delta, the zero-sum equations at order e^N say c' = delta(Delta-bar). Hence T_0 is isomorphic to T_eq(W'), which is isomorphic to T_eq(W) (rescale the z-coordinates to absorb the scalings).

(S11) So T-bar is isomorphic to T_eq. But isomorphic tensors have conjugate Lie stabilisers, and (Stab) gives dimensions 233 and 234. Contradiction. Hence brk_k(T-bar) >= 95.

Remark (second route to S11). An isomorphism psi from T-bar to T_eq preserves the radical filtration of the 111-algebras, so psi_A(u, z) = (g_A u, zeta_A u + h_A z); comparing components of type (z, v, w) and (u, v, w) gives kappa = delta(zeta') for some zeta', i.e. [kappa] = 0, contradicting the checked fact that kappa is not in im(delta). (This route also needs the 111-algebra of T_eq to be 94-dimensional, which the script does not check; the Lie-stabiliser route above needs nothing else.)

## Verification

    python3 verify.py

Standard library only. Runtime about 1.5 minutes (81 s and 96 s measured on an Apple-silicon Mac mini). It reads `tensor_data.json` and checks, in order: evenness and conciseness (Part 1); the lattice-basis and shape facts; (H1), maximality of the codes; (Span), (Distinct), (Tangent); the (R_A), (R_B) certificates including the 2 x 65535-case exhaustive search; [kappa] not in im(delta) and the tangent-space dimension 999; smoothness via the orbit directions; the 111-algebra dimension 94; and the Lie stabiliser dimensions 233 and 234 (a 26,508-unknown linear system over F_2). Output is in `verify.out`.

## Prior and related work

- Rank (not border rank) can grow under reduction mod p: Krishna and Makam (above), per_3 in characteristic 2. Other characteristic-dependent ranks: Houston, Goucher, Johnston (arXiv:2301.06586; det_4 over F_2 has rank 12).
- Krishna-Makam Problem 3.7 (border rank of det_3 in characteristic 2) is the closest stated question. We did not find it answered.
- Poonen 2008, Warning 6.8: for commutative algebras, the closure over Z of the etale locus might have special fibre strictly larger than the characteristic-p closure. Our example is a statement of the same type for the secant varieties of the Segre variety (the special fibre of the flat closure over Z_(2) of the 94th secant cone is strictly larger than the 94th secant cone over k). It does not settle Poonen's warning for algebras.
- A weak form (ranks of families of matrices over a domain versus over its fraction field can differ) is older: Grigoriev (1981), citing Kleiner (1977). Those do not compare the rank over Q with the border rank of the reduction.
- Kauers and Moosbauer (arXiv:2212.01175) observed that the rank-47 F_2 schemes for <4,4,4> do not lift to Z/4; this non-liftability is the input of our construction.

Searches: arXiv (title/abstract queries on border rank, secant varieties over Z, reduction mod p, semicontinuity, mixed characteristic), OpenAlex citation tracking of Krishna-Makam, Derksen-Makam and Poonen 2008, MathOverflow, and a general web search (December 2026). We did not search Google Scholar, zbMATH or MathSciNet. In our search we found no earlier example of an integer tensor whose reduction mod p has border rank larger than its rank over Q.

## Check status

Checked by AI models of two different families (same-family adversarial check and cross-family check); not peer-reviewed; no human has reviewed it.
