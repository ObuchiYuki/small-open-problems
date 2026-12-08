# Few AND gates force correlation with a quadratic polynomial: corr_2(f) ≥ (3/4)^{MC(f)}, and ≥ (3/4)^{MC(f) − 1} for non-affine f

## The question

The multiplicative complexity MC(f) of a Boolean function is the least number of AND gates in a circuit over {AND, XOR, 1}. Boyar, Find and Peralta ("On various nonlinearity measures for Boolean functions", Cryptography and Communications 8(3) (2016) 313–330, [doi:10.1007/s12095-015-0150-9](https://doi.org/10.1007/s12095-015-0150-9); conference version CIAC 2013) relate it to the first-order nonlinearity. Their Corollary 1 says that a function with multiplicative complexity M has nonlinearity at most 2^{n−1} − 2^{n−M−1}, that is, correlation at least 2^{−M} with some affine function, and that inner product attains this. The base 1/2 is the right one for affine approximation.

The natural next question is the same relation one degree up: how much must a function with few AND gates correlate with some polynomial of degree at most 2 (equivalently, how large can its second-order nonlinearity be)? We did not find this relation stated in the literature we searched (see Prior and related work). This entry proves it with base 3/4 and shows that 3/4 cannot be improved in the refined form.

## Definitions

- Circuits: general B_2 circuits computing f : F_2^n → F_2 (any 2-input Boolean gate, a general DAG, unrestricted fan-out, one output, correct on all 2^n inputs). A 2-input gate g(u, v) = c11·uv + c10·u + c01·v + c00 is non-affine if c11 = 1; these are the 8 gates (u + α)(v + β) + γ (AND, NAND, OR, NOR and the four implications or their negations). A gate whose two inputs are the same wire is a function of one wire and is counted as affine.
- a = the number of non-affine gates of a circuit. The least a over all circuits for f is MC(f); it equals the least number of AND gates over the basis {AND, XOR, 1}.
- a_top = the number of non-affine gates that have no directed path (through any gates) to a different non-affine gate. If a ≥ 1 then a_top ≥ 1 (the last non-affine gate in topological order is one).
- corr_2(f) = max over polynomials q ∈ F_2[x_1, …, x_n] of degree at most 2 of |E_x (−1)^{f(x) + q(x)}|. Equivalently corr_2(f) = 1 − 2·nl_2(f)/2^n, where nl_2 is the second-order nonlinearity (distance to the Reed–Muller code RM(2, n)).

## Result

Lemma (*). If a B_2 circuit with a ≥ 0 non-affine gates computes f : F_2^n → F_2, then there are affine functions ℓ, U_1, V_1, …, U_a, V_a and bits p_1, q_1, …, p_a, q_a such that, with C_t := {x : U_t(x) = p_t, V_t(x) = q_t} and D_t := F_2^n ∖ (C_1 ∪ … ∪ C_t) (D_0 = F_2^n), we have |D_t| ≥ (3/4)·|D_{t−1}| for every t, hence |D_a| ≥ (3/4)^a·2^n, and f = ℓ on D_a.

Theorem Q. For every f : F_2^n → F_2,

    corr_2(f) ≥ (3/4)^{MC(f)},   equivalently   MC(f) ≥ log_{4/3}(1/corr_2(f)).

Refinement Q′. For every B_2 circuit computing f, corr_2(f) ≥ (3/4)^{a − a_top}. In particular, if f is not affine (MC(f) ≥ 1), then

    corr_2(f) ≥ (3/4)^{MC(f) − 1},   equivalently   MC(f) ≥ 1 + log_{4/3}(1/corr_2(f)).

The hypothesis "f not affine" is needed for the second form: for affine f it would read corr_2 ≥ 4/3.

Equality. The refined bound is attained, and its base cannot be raised:

| f | MC(f) | circuit: a, a_top | corr_2(f) |
| :--- | :---: | :---: | :---: |
| x1x2x3 | 2 | 2, 1 | 3/4 = (3/4)^{MC − 1} |
| (x1x2 + x3)(x4x5 + x6) | 3 | 3, 1 | 9/16 = (3/4)^{MC − 1} |
| x1x2x3 + x4x5 | (circuit with a = 3) | 3, 2 | 3/4 = (3/4)^{a − a_top} |
| x1x2 + x3x4 | 2 | 2, 2 | 1 = (3/4)^{a − a_top} |

MC(x1x2x3) = 2 and MC((x1x2 + x3)(x4x5 + x6)) = 3 follow from the degree bound MC ≥ deg − 1 and the obvious circuits. So for any β > 3/4, corr_2(f) ≥ β^{MC(f) − 1} fails for x1x2x3. The value corr_2(x1x2x3) = 3/4 does not depend on the number of variables (checked for n = 3 and n = 6 by `verify.py`).

What is not claimed:

- No new lower bound for an explicit function. By Parseval, corr_2(f) ≥ 2^{−n/2} for every f, so the method can never give more than log_{4/3} 2^{n/2} + 1 ≈ 1.204n + 1. The smallest explicitly known quadratic correlation we found is 2^{1−n/3} − 2^{−2n/3}, for the cubic Maiorana–McFarland functions of Kolokotronis and Limniotis (exact value; see below). Substituting it gives only MC ≥ about 0.80n − 1.4, below the degree bound n − 1. The explicit record for single-output functions (n − 1) and the general B_2 circuit size records are not changed.
- We do not know the best base for Theorem Q with exponent MC(f) (as opposed to the refined exponent).
- We do not claim the base 1/2 → 3/4 improvement is new beyond our search (see Prior and related work).

## Proof

Gate normal form. Every 2-input gate is affine in its inputs or equal to (u + α)(v + β) + γ. For any functions U, V, the product UV agrees with an affine combination of U and V outside each one of the four cells {U = p, V = q}: outside (1, 1) it equals 0, outside (1, 0) it equals U, outside (0, 1) it equals V, and outside (0, 0) it equals U + V + 1.

Lemma (*). List the non-affine gates in topological order g_1, …, g_a. Suppose that on D_{t−1} every earlier non-affine gate g_i equals an affine function ℓ_i. The inputs of g_t are XORs (and affine gates) of input variables, constants and earlier gates, so on D_{t−1} they equal affine functions U_t + α, V_t + β (substitute ℓ_i for g_i). The four cells {U_t + α = p, V_t + β = q} partition D_{t−1} (some may be empty), so one of them, C_t, holds at most a quarter of D_{t−1}. Remove it: |D_t| ≥ (3/4)|D_{t−1}|, and on D_t the gate g_t equals an affine function ℓ_t by the normal form. Fan-out costs nothing, because D_t ⊆ D_i for t ≥ i and the agreement g_i = ℓ_i holds on all of D_i at once. At the end, f is an affine combination of inputs and gates, so f = ℓ on D_a. ∎

Theorem Q. Put Ũ_t = U_t + p_t + 1 and Ṽ_t = V_t + q_t + 1, so that x ∈ C_t if and only if Ũ_t(x)Ṽ_t(x) = 1. Then 1 − 1_{C_t} = (1 + (−1)^{Ũ_tṼ_t})/2, and

    1_{D_a}(x) = Π_t (1 − 1_{C_t}(x)) = 2^{−a} Σ_{T ⊆ [a]} (−1)^{Q_T(x)},   Q_T := Σ_{t ∈ T} Ũ_tṼ_t,

where every Q_T has degree at most 2. Since f = ℓ on D_a,

    |D_a|/2^n = E_x[1_{D_a}(x)(−1)^{f(x) + ℓ(x)}] = 2^{−a} Σ_T E_x[(−1)^{f(x) + ℓ(x) + Q_T(x)}] ≤ corr_2(f),

because each ℓ + Q_T has degree at most 2. With |D_a| ≥ (3/4)^a 2^n and a = MC(f) this is Theorem Q. ∎

Refinement Q′. Let A_top be the set of non-affine gates with no directed path to another non-affine gate, and A_mid the other a − a_top non-affine gates.

1. No gate of A_mid receives a directed path from a gate of A_top (otherwise that A_top gate would reach a non-affine gate). So the walk of Lemma (*) can be run over the gates of A_mid alone, in topological order: it gives a set D with |D| ≥ (3/4)^{a − a_top} 2^n on which every gate of A_mid equals an affine function.
2. Likewise, the inputs of each gate of A_top are affine combinations of input variables and A_mid gates only. So on D every A_top gate equals (affine)·(affine) + constant, a polynomial of degree at most 2.
3. The output is an affine combination of inputs and gates, so on D it equals a polynomial P of degree at most 2.
4. Repeat the computation of Theorem Q with ℓ replaced by P: deg(P + Q_T) ≤ 2, so corr_2(f) ≥ |D|/2^n ≥ (3/4)^{a − a_top}.

If a ≥ 1 then a_top ≥ 1, which gives corr_2(f) ≥ (3/4)^{a − 1}; minimizing over circuits gives the MC form. ∎

Equality examples. For x1x2x3: RM(2, 3) consists of the even-weight words of length 8, and x1x2x3 has weight 1, so every quadratic disagrees with it in at least one point of each 3-dimensional fiber; hence corr_2 ≤ 6/8, and Q′ gives ≥ 3/4. The value 9/16 for (x1x2 + x3)(x4x5 + x6) is computed exactly by `verify.py` (over all 2^15 quadratic forms and all affine functions; attained by q = x3x6).

## Verification

    python3 verify.py        # about 2 seconds; output in verify.out

1. Exact corr_2 (enumerating every polynomial of degree at most 2) of the four equality examples above, the circuits for them, and a and a_top computed from the DAG.
2. The proof run as an algorithm on 950 random circuits with n = 3, …, 6 variables and up to 10 gates, drawn from all 16 two-input gates (including same-wire gates, dead gates, negated outputs). For each circuit the script performs the walk of Lemma (*) over all non-affine gates and the walk of Q′ over the non-top gates, checks after each step by truth table that every wire agrees with its affine (or quadratic) representative on the current set, that no step loses more than a quarter, and that the final representative has degree at most 1 (respectively 2). It then checks corr_2(f) ≥ |D|/2^n ≥ (3/4)^{a − a_top} against the exact corr_2. This tests the procedure; it is not a substitute for the proof.
3. That β = 3/4 + 10^{−6} in place of 3/4 fails on the first two examples.

## Prior and related work

- The first-order version, corr_1(f) ≥ 2^{−MC(f)} with equality for inner product, is Corollary 1 of Boyar–Find–Peralta (Cryptography and Communications 2016; CIAC 2013). Their Lemma 1 (a function with multiplicative complexity M depends, after a linear change of variables and up to linear terms, on at most 2M variables) is the standard tool there. The present Lemma (*) instead removes, for each AND gate, one quarter-cell of the current domain, and the indicator of the remaining set is an average of quadratic phases.
- Explicit second-order nonlinearity: the best explicit bound we found is for the cubic Maiorana–McFarland functions f(x, y) = F(x)·y with F a quadratic perfect nonlinear map, where nl_2 = 2^{n−1}(1 − 2^{−k})(1 − 2^{−m}) exactly (K. Kolokotronis and K. Limniotis, IACR ePrint 2011/212, Theorem 1 and Corollaries 1–2); with k = m = n/3 this is corr_2 = 2^{1−n/3} − 2^{−2n/3}. S. Gao, H. Kan, Y. Li, J. Xu and Y. Wang ([arXiv:2309.11229](https://arxiv.org/abs/2309.11229), 2023) still call it the best explicit second-order nonlinearity lower bound. Carlet's derivative method (IEEE Trans. Inform. Theory 54(3), 2008) and the squaring method in E. Viola's survey "Correlation bounds against polynomials" (2022) give weaker exponents for explicit functions.
- The single-output explicit record MC ≥ n − 1 (degree bound, Schnorr 1989) and the remark that nothing larger is known for explicit families appear in Boyar–Find ([arXiv:1407.6169](https://arxiv.org/abs/1407.6169), TCS 2018), Kojevnikov–Kulikov (CiE 2010), and Çalık–Sönmez Turan–Peralta (2019). Theorem Q does not change it.
- Boyar–Find (arXiv:1407.6169) relate multi-output first-order nonlinearity to the AND count of quadratic circuits via codes; that is a different statement.
- Where we searched: Boyar–Find–Peralta (journal and conference versions), Boyar–Find (arXiv v1 and v3), Kolokotronis–Limniotis, Carlet (ePrint 2006/459 and the public draft of his book "Boolean Functions for Cryptography and Coding Theory"), Gao–Kan–Li–Xu–Wang, Viola's survey, Ivanov–Pavlovic–Viola (CCC 2023), Golovnev–Kulikov (ITCS 2016), Kojevnikov–Kulikov, the citing papers of Boyar–Find–Peralta and of Boyar–Peralta–Pochuev (2000) by title, and web searches on 2026-12-08 for multiplicative complexity together with second-order / higher-order nonlinearity and correlation with quadratic polynomials. We did not obtain the full text of M. G. Find's PhD thesis (SDU 2015). In our search we found no earlier statement of Theorem Q or Q′ with a base above 1/2. The argument is short and elementary, and it may be known; we make no claim to priority.

## Check status

Checked by AI models of two different families (same-family adversarial check and cross-family check); not peer-reviewed; no human has reviewed it. Both checks rederived Lemma (*), Theorem Q and Q′ independently and found no error. The cross-family check computed MC and corr_2 exactly for all 65,536 functions of 4 variables and tested random B_2 circuits with 5 and 6 variables (no violation). The same-family check additionally tested the Kolokotronis–Limniotis functions and all cubic classes of Turan–Peralta without finding a counterexample.

What was left out: a sharper statement in terms of the number of "walked" AND gates with equality for x1x2x3 + x4x5x6, an asymptotic analysis of the best possible base, and a two-line base-1/2 derivation from Boyar–Find–Peralta's Lemma 1 and the covering radius of RM(2, n). These were examined by only one check (or not checked) and are not included.
