# A "shortcut truncation" measure of De Morgan formulas is not bounded by C sqrt(n s)

## The question

Formulas. F is a formula over {AND, OR} with fan-in 2 whose s leaves are literals x_j or not x_j over n variables (a De Morgan formula with negations at the leaves); variables may repeat.

Folding. Fix an input x in {0,1}^n and a tagging sigma that gives every leaf a tag P or N.
- A P-leaf whose literal is false under x is replaced by the constant 0.
- An N-leaf whose literal is true under x is replaced by the constant 1.
- Every other leaf stays a symbolic leaf, even though its value is known.
- Then simplify bottom-up using only 0 AND a = 0, 1 AND a = a, 1 OR a = 1, 0 OR a = a.

L_sigma(F; x) is the number of symbolic leaves left (0 if F folds to a constant). Define Lambda_sigma(F) = max_x L_sigma(F; x) and Lambda(F) = min_sigma Lambda_sigma(F). For a distribution D on inputs let v_D(F) = min_sigma E_{x ~ D}[L_sigma(F; x)]; clearly Lambda(F) >= v_D(F).

Easy fact: for a read-once formula Lambda = s, so Lambda <= sqrt(n s) there (as s <= n).

Origin. The following question arose as our own working conjecture while studying amplification arguments for De Morgan formula size; it is not from the literature, and we know of no external source. Stated on its own:

U''. Is there an absolute constant C such that every fan-in-2 {AND, OR} formula F with literal leaves (s leaves, n variables, repetitions allowed) satisfies Lambda(F) <= C sqrt(n s)?

## Result

U'' is false. Explicit family: let T_d be the read-once complete binary formula of depth 2d on 4^d distinct positive variables, with AND gates just above the leaves, alternating, and OR at the root. For k >= 1 let

    F_{d,k} = G(Q_1, ..., Q_k),   Q_i = (T_d(x) AND y_i) OR y'_i,

where all k blocks use the same copy of the variables x of T_d, the y_i, y'_i are 2k fresh variables (each occurring once), and G is any fan-in-2 {AND, OR} tree on k inputs. Then n = 4^d + 2k and s = k(4^d + 2), and with phi = (sqrt5 - 1)/2:

1. Lambda(F_{d,k}) >= k ((1 - phi)(4 phi)^d + 1) for all d, k >= 1.
2. For k = 4^d, Lambda^2/(n s) >= ((1 - phi)(4 phi)^d + 1)^2 / (3(4^d + 2)), which tends to infinity (4 phi^2 = 6 - 2 sqrt5 > 1). So no constant C works.
3. For k >= 4^d, Lambda(F_{d,k}) >= ((3 - sqrt5)/6) n^{eps_0} s^{1 - eps_0} with eps_0 = log_4((1 + sqrt5)/2) = 0.3471...
4. (Sharper, computer-assisted.) For d >= 3 and k >= 4^d, Lambda(F_{d,k}) >= (5841/36000) n^{eps_1} s^{1 - eps_1} with eps_1 = log_4(10/7) = 0.2572.... So no bound of the form C n^alpha s^{1 - alpha} with alpha > eps_1 holds for all formulas (alpha = 1/2 is U'').

Concrete witness (from item 4): d = 3, k = 930 gives n = 1924, s = 61380, Lambda >= 10868, and 10868^2 = 118113424 > n s = 118095120. From item 1 alone, the first violation of C = 1 is at d = 7, k = 19016.

What stays open. F_{d,k} is far from a minimum formula for the function it computes: for monotone G, F_{d,k} computes (T_d(x) AND G(y_1 OR y'_1, ..., y_k OR y'_k)) OR G(y'_1, ..., y'_k), which has a formula with 4^d + 3k leaves. So the refutation says nothing about the variant "Lambda(F) <= C sqrt(n s) for minimum-size formulas F of the function", which remains open, as does any bound C n^alpha s^{1-alpha} with alpha <= eps_1.

## Proof

Lemma 1 (isolation). Let P_1, ..., P_k be formulas over x, D any distribution on x, Q_i = (P_i AND y_i) OR y'_i with fresh single-occurrence variables, and F any fan-in-2 tree on Q_1, ..., Q_k. Then Lambda(F) >= sum_i (v_D(P_i) + 1).
Proof. Fix sigma. Choose each y_i, y'_i (from sigma alone) so that its leaf stays symbolic (value 1 for a P-leaf, 0 for an N-leaf, since the literals are positive). For any x: if P_i folds to 0, Q_i becomes y'_i (1 leaf); if P_i folds to 1, Q_i becomes y_i OR y'_i (2 leaves); otherwise Q_i keeps L(P_i) + 2 leaves. So no Q_i is constant, nothing in the top tree simplifies, and L_sigma(F; x, y) >= sum_i (L_{sigma_i}(P_i; x) + 1) pointwise in x. Taking E over x ~ D and then max_x >= E_x gives Lambda_sigma(F) >= sum_i (v_D(P_i) + 1) for every sigma.

Lemma 2. Let D_phi make the x_j independent with Pr[x_j = 1] = phi. Then v_{D_phi}(T_d) = (1 - phi)(4 phi)^d, attained by tagging all leaves N.
Proof. For a subformula under a fixed tagging let (z, o, e) = (Pr[folds to 0], Pr[folds to 1], E[L]). Disjoint subtrees are independent, so: an N-leaf gives (0, phi, 1 - phi), a P-leaf (1 - phi, 0, phi); AND gives z = 1 - (1 - z_a)(1 - z_b), o = o_a o_b, e = e_a(1 - z_b) + e_b(1 - z_a); OR gives z = z_a z_b, o = 1 - (1 - o_a)(1 - o_b), e = e_a(1 - o_b) + e_b(1 - o_a). Order triples by (z, o, e) <= (z', o', e') iff z <= z', o <= o', e >= e'; both gate maps are monotone in this order. By induction every tagging of T_j gives a triple below N_j = (0, phi, a_j) or below P_j = (1 - phi, 0, a_j/phi), where a_j = (1 - phi)(4 phi)^j. Base: the leaf triples ((1 - phi)/phi = phi). Step (a = a_j): AND level: (N, N) -> X_1 = (0, phi^2, 2a), (P, P) -> X_2 = (phi, 0, 2a), (N, P) -> (1 - phi, 0, sqrt5 a), which is below X_2. OR level: (X_1, X_1) -> (0, phi, 4 phi a) = N_{j+1}, (X_2, X_2) -> (1 - phi, 0, 4a) = P_{j+1}, (X_1, X_2) -> (0, phi^2, 2a(1 + phi)), which is below N_{j+1}. So E[L] >= a_d for every tagging, with equality for all-N.

Items 1-3. Item 1 is Lemmas 1 and 2. For item 2, put H = 4^d = k: then n s = 3H * H(H + 2) = 3H^2(H + 2), so Lambda^2/(n s) >= H^2 (a_d + 1)^2 / (3H^2(H + 2)) = (a_d + 1)^2/(3(H + 2)), and a_d^2/H = (1 - phi)^2 (4 phi^2)^d -> infinity. For item 3 (k >= H): n <= 3k, s <= 2kH and H^{1 - eps_0} = (4 phi)^d, so Lambda >= (1 - phi) k H^{1 - eps_0} = (1 - phi) k^{eps_0} (kH)^{1 - eps_0} >= (1 - phi)(n/3)^{eps_0} (s/2)^{1 - eps_0} >= ((1 - phi)/3) n^{eps_0} s^{1 - eps_0}.

Item 4 (grid certificate). Let mu_d be the distribution on inputs of T_d generated top-down: the root has value 1 with probability 1/2; an OR gate of value 1 gives its children (1,1) with probability 1/2 and (1,0), (0,1) with probability 1/4 each, an OR gate of value 0 gives (0,0); dually, an AND gate of value 0 gives (0,0) with probability 1/2 and (0,1), (1,0) with probability 1/4 each, an AND gate of value 1 gives (1,1). Under mu_d a node can fold only to its own value, so a subtree is described by zeta = Pr[folds to 0 | value 0], omega = Pr[folds to 1 | value 1], e^0 = E[L | value 0], e^1 = E[L | value 1]. For AND:

    omega = omega_1 omega_2,   e^1 = e^1_1 + e^1_2,   zeta = (3/4)(zeta_1 + zeta_2) - (1/2) zeta_1 zeta_2,
    e^0 = (1/2)(e^0_1 (1 - zeta_2) + e^0_2 (1 - zeta_1)) + (1/4)(e^0_1 + e^1_2 (1 - zeta_1)) + (1/4)(e^0_2 + e^1_1 (1 - zeta_2)),

and OR is the dual (swap zeta with omega and e^0 with e^1). These maps are monotone for the order "zeta, omega larger and e^0, e^1 smaller is worse", and v_{mu_d}(T_d) = min over taggings of (e^0 + e^1)/2 at the root.

The certificate computes sets S_t of "worse" tuples after t double levels, on a grid, with e rescaled by (5/14)^t. Units: zeta, omega in multiples of 1/60, e^0, e^1 in multiples of 1/6000. Start from S_0 = {N-leaf (0, 1, 1, 0), P-leaf (1, 0, 0, 1)}. One double level, in this order:
1. AND level: apply the AND map to all pairs from S; round zeta, omega up to the grid and e^0 down to the grid (e^1 stays on the grid); keep the Pareto front of worse tuples.
2. OR level: the same with the OR map on pairs from step 1; round in the same directions; keep the front.
3. Rescale: multiply e^0, e^1 by 5/14 and round down to the grid; keep the front. This is S_{t+1}.
Rounding moves every coordinate in the worse direction and the maps are monotone, so every true (rescaled) tuple of T_t is dominated by some element of S_t. The fronts have sizes 6, 57, 440, 2078 for t = 1..4, with minimum e^0 + e^1 equal to 5089, 5451, 5841, 6191 (units 1/6000). Every element of S_4 is dominated by an element of S_3; by monotonicity of the rounded map, S_t is then dominated by S_3 for every t >= 3, so v_{mu_d}(T_d) >= (5841/12000)(14/5)^d for d >= 3. (A different but equally valid rounding order, computing the OR-level expectations and rescaling them before a single floor, gives fronts 438 and 2071 at t = 3, 4 and the same minima and the same invariance.) The hypothesis d >= 3 is needed: exact values are v_{mu_d}(T_d) = 19/16, 57/16, 171/16 for d = 1, 2, 3, and the bound fails at d = 1, 2. Item 4 then follows from Lemma 1 as in item 3, with 4^{1 - eps_1} = 14/5 and an extra factor 1/2.

## Verification

    python3 verify.py      (about 5 seconds)

Standard library only. The script computes Lambda exactly by brute force over all taggings and inputs for F_{1,1} and F_{1,2} (values 6, 8, 8); checks the induction step and base of Lemma 2 exactly in Q(sqrt5), and the minimum of E[L] over all taggings of T_1 and T_2 exactly, plus the recurrence against a direct sum over inputs; checks the counterexample numbers of items 1-4 exactly; computes v_{mu} for d = 1, 2 exactly (19/16, 57/16); and runs the grid certificate in the order above (fronts 6, 57, 440, 2078; minima 5089, 5451, 5841, 6191; S_4 dominated by S_3). Output in `verify.out`.

## Prior and related work

- Lambda and v_D are ad hoc; we found no named quantity equal to them, and no statement of U''. Absence from our search does not show they are unpublished.
- The bias phi = (sqrt5 - 1)/2 is classical: it is the fixed point of the 4-leaf alternating gate in Valiant's construction of short monotone formulas for majority (J. Algorithms 1984), with Boppana's matching analysis (FOCS 1985). Lemma 2 uses this bias, but its quantity (symbolic leaves left by one-sided folding) is not Valiant's amplification quantity.
- The growth factor 4 phi per double level is not the Saks-Wigderson constant for randomized evaluation of AND/OR (NAND) trees (FOCS 1986; branching factor (1 + sqrt33)/4). The value-conditioned law mu_d resembles the hard distributions used for game trees, but the bounded quantity is different.
- Ordinary formula shrinkage under random restrictions (Subbotovskaya, Andreev, Hastad) kills a leaf whenever its variable is fixed; here a leaf dies only on one side and a live leaf stays symbolic, so this is not the shrinkage exponent.
- This is an elementary computation on one explicit family; it refutes the inequality as stated for all formulas, not anything about formula size of functions.

## Check status

Developed with AI assistance (Claude by Anthropic). Checked by an adversarial review from the same model family and by an independent referee from a different family (ChatGPT, OpenAI), who re-ran and re-implemented the computations; not peer-reviewed; no human has reviewed it.

What was left out: nothing of the refutation. The minimum-formula variant is not addressed (the referee could not decide it, and neither can we). The exact value 171/16 for d = 3 is from the referee's independent exact computation and is not recomputed by `verify.py`.
