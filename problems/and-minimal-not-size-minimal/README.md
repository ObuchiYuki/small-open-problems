# AND-minimal circuits need not be size-minimal: a 4-variable example and a quadratic family

## The question

Minimizing the number of AND gates first and then the number of XOR gates (the "two-step" method) is the standard way to build small circuits for cryptographic functions. Its originators state that it is a hypothesis:

- J. Boyar and R. Peralta, IACR ePrint 2009/191, Section 2 (repeated in Boyar–Matthews–Peralta, J. Cryptology 26 (2013) 280–312, Section 1.1): a two-step process that first reduces multiplicative complexity and then optimizes the linear part plausibly leads to small circuits; they write that they have no way of proving this hypothesis, and that their experiments support it.
- N. Courtois, D. Hulme and T. Mourouzis, IACR ePrint 2011/475, Section 7: the heuristic is unlikely to be always the best method, and better optimizations are likely to use a few more non-linear gates. They give no explicit function with a proof.
- K. Stoffelen, FSE 2016, Section 4: a circuit optimized for multiplicative complexity may contain more XOR gates than desired.

None of these claims that the method is always optimal. The natural sharp question is whether some function has no size-minimal circuit among its AND-minimal circuits. This entry gives explicit single-output examples with proofs: a 4-variable function, and an infinite family of quadratic forms where the gap grows linearly.

## Definitions

- Circuits are single-output, with fan-in-2 gates over F_2 and unlimited fan-out, and must be correct on every input.
- Model P (the default here). An AND-type gate computes (a + α)(b + β) + γ (8 kinds: AND, OR, NAND, NOR and the variants with one input negated). An XOR-type gate computes a + b + γ (2 kinds). Each gate costs 1; negations and constants are free. c(C) is the number of AND-type gates and x(C) the number of XOR-type gates. The size is c + x. For functions of degree ≥ 2, the least size s(f) equals the usual circuit size over the full binary basis B_2.
- MC(f) is the least c(C) (the multiplicative complexity).
- X(f, c) = min{x(C) : C computes f and c(C) ≤ c}, for c ≥ MC(f).
- The ideal two-step value is S_∧(f) = MC(f) + X(f, MC(f)): the least size among all circuits with the least number of AND-type gates. This is the best any two-step method can return, assuming both steps are solved exactly and the AND structure is not fixed in advance. "The two-step method is not optimal for f" means S_∧(f) > s(f).
- For a quadratic f, B_f is its alternating bilinear form, R its radical (as a subspace of F_2^n), and 2m its rank. R^⊥ is the space of linear forms vanishing on R.
- Formal values. In a circuit, give the j-th AND-type gate a formal symbol G_j. The formal value of a node is its value written as (a linear form in x) + (a combination of the G_j), ignoring constants. Inputs have value x_i, AND-type gates have value G_j, and an XOR-type gate has the sum of the values of its inputs.

## Result

Theorem 1 (a 4-variable example). In model P, let f_D(a, b, c, d) = abd + ac + b + c. Then:

- MC(f_D) = 2 and X(f_D, 2) = 3, so S_∧(f_D) = 5;
- X(f_D, 3) = 1 and s(f_D) = 4.

So S_∧(f_D) = 5 > 4 = s(f_D): every circuit with 2 AND-type gates has at least 5 gates, while 4 gates suffice with 3 AND-type gates:

    2 ANDs, 3 XORs:  G1 = b ∧ d,  N = c ⊕ G1,  G2 = a ∧ N,  f_D = (G2 ⊕ b) ⊕ c
    3 AND-type, 1 XOR:  f_D = (¬a ∧ c) ⊕ (b ∧ ¬(a ∧ d))

The strict inequality uses only the hand proof of X(f_D, 2) ≥ 3 and the second circuit. The value s(f_D) = 4 (no circuit of size 3) is a finite computation.

Basis matters. If NOT gates are counted, as XOR with the constant 1, then f_D is not an example.

Small cases (computational). No function of 3 variables, and no function of 4 variables with s(f) ≤ 3, has S_∧(f) > s(f). So among 4-variable functions, examples first appear at size 4, and f_D is one of them.

Theorem 2 (a family with a linear gap). For p ≥ 3 let n = 2p, with variables z_1, …, z_p, e_1, …, e_p and indices mod p, and

    f_p = Σ_{j=1}^{p} z_j (e_j + e_{j+1}).

In model P:

1. MC(f_p) = p − 1 and X(f_p, p − 1) = 3p − 4 exactly, so S_∧(f_p) = 4p − 5.
2. X(f_p, p) ≤ 2p − 1, and 2p − 1 ≤ s(f_p) ≤ 3p − 1.
3. Hence p − 4 ≤ S_∧(f_p) − s(f_p) ≤ 2p − 4 and S_∧(f_p)/s(f_p) ≥ (4p − 5)/(3p − 1). For every p ≥ 5 (n ≥ 10 variables), S_∧(f_p) > s(f_p).
4. X(f_p, p − 1) − X(f_p, p) ≥ p − 3: one extra AND-type gate saves at least p − 3 XOR gates. So "on quadratic functions one more AND saves at most one XOR" is false from n = 10 on.

For p = 3, 4 the sign of S_∧ − s is not decided here, because s(f_3) and s(f_4) are not known. The ratio S_∧/s stays below 2 (since s ≥ 2p − 1). So the family does not show that the two-step method is far from optimal; it shows that it is not optimal, by an additive amount that grows linearly.

What is not claimed:

- This does not refute the Boyar–Peralta hypothesis, which says the method leads to small circuits, not to optimal ones. It is a proved, explicit, single-output witness for the remark of Courtois–Hulme–Mourouzis.
- Nothing about multi-output functions (S-boxes), about heuristics whose first step does not reach MC, about fixing the AND structure before the second step, or about depth.
- 4p − 5 is not a circuit-size lower bound for f_p, 3p − 1 is not claimed to be s(f_p), and 4/3 is not claimed to be the best constant.

## Proof

We use one known theorem.

K1 (Mirwald–Schnorr 1992, Theorems 3.4 and 3.6). For a quadratic f, MC(f) is half the rank of B_f.

Theorem Q (rigidity; this is Mirwald–Schnorr 1992, Theorem 3.5 and Lemma 3.1, re-proved in model P). Let m ≥ 1, let f have degree ≤ 2 and rank(B_f) = 2m, and let C compute f with exactly m AND-type gates. Then:

- no AND-type gate of C has an input whose formal value contains a G;
- the linear parts of the 2m AND inputs are linearly independent and form a basis of R^⊥;
- the formal value of the output is (linear part of ℓ) + G_1 + ⋯ + G_m, where f = ℓ + Σ_j a_j b_j, ℓ is affine, and (a_j, b_j) are the inputs of gate j.

Proof. Use induction on m. For m = 1 the single AND gate has affine inputs, so the claim holds. Let m ≥ 2, and let g_1 = a_1 b_1 be the first AND-type gate (constants absorbed); its inputs are affine. If their linear parts A, B were dependent, g_1 would be affine and C would give a circuit with m − 1 ANDs, contradicting K1. So take u = A, v = B as coordinates.

(i) On each of the six affine hyperplanes a_1 = 0 or 1, b_1 = 0 or 1, a_1 + b_1 = 0 or 1, the gate g_1 is affine. So C restricted to the hyperplane computes f restricted to it with m − 1 ANDs. Restriction to a hyperplane lowers the rank by at most 2, so the restricted rank is exactly 2m − 2. By induction, for k ≥ 2 the inputs a_k, b_k of gate k are affine on each of these hyperplanes.

(ii) A function that is affine on u = 0 and on u = 1 has the form (affine) + u·(r v + λ(z)). Affinity on v = 0 forces λ = 0. Since uv = g_1 + (affine), we get a_k = α_k + r_k g_1 and b_k = β_k + r′_k g_1 as functions, with α_k, β_k affine.

(iii) Using g_1² = g_1, g_k = α_k β_k + g_1 μ_k with μ_k = r′_k α_k + r_k β_k + r_k r′_k. Hence f = ℓ + Σ_{k≥2} γ_k α_k β_k + g_1 M with M = γ_1 + Σ_{k≥2} γ_k μ_k.

(iv) Since deg f ≤ 2, the linear part of M lies in span(A, B). In all four cases g_1 M = δ g_1, because a_1b_1(a_1 + c) = (1 + c)a_1b_1 and a_1b_1(a_1 + b_1 + c) = c·a_1b_1. Hence f = ℓ + δ g_1 + Σ_{k≥2} γ_k α_k β_k is a sum of at most m products. Rank 2m forces δ = 1 and all γ_k = 1, and the 2m linear parts A, B, ᾱ_k, β̄_k are independent and span R^⊥.

(v) The linear part of M, Σ_{k≥2} (r′_k ᾱ_k + r_k β̄_k), lies in span(A, B). By independence, all r_k = r′_k = 0. So all AND inputs are affine as functions. Since g_1, …, g_m are independent modulo affine functions (they are products of independent forms), the formal values of the AND inputs contain no G, and the G-part of the output is G_1 + ⋯ + G_m. ∎

Proof of Theorem 1. MC(f_D) ≥ 2 because deg f_D = 3, and the first circuit has 2 ANDs. The two circuits give X(f_D, 2) ≤ 3 and X(f_D, 3) ≤ 1. Now let C compute f_D with two AND-type gates. We show x(C) ≥ 3.

1. The first AND gate is g_1 = a_1 b_1 with affine inputs. The inputs of the second gate are affine combinations of x and g_1. At least one of them contains g_1, since otherwise deg f_D ≤ 2. Using xy = x(x + y + 1), in every case g_2 = N·β with N = α + g_1 and α, β affine. The two input nodes of gate 2 are, up to constants, two of {N, β, N + β}. The output is f_D = ℓ + γ_1 g_1 + g_2 with ℓ affine.
2. Put β′ = β + γ_1 and ℓ′ = ℓ + γ_1 α. Then f_D = ℓ′ + N β′, and β′ is not constant (otherwise deg f_D ≤ 2). So f_D is affine on the hyperplane {β′ = 0}.
3. The only affine hyperplane on which f_D is affine is {a = 0}. Write f_D = c(a + 1) + b + abd. If the hyperplane's linear form involves c, eliminating c leaves the term abd, of degree 3. If the form lies in span(a, b, d) but is not a, then a is not constant on the hyperplane and the coefficient a + 1 of c survives, so the degree is ≥ 2. On a = 1, f_D = bd + b. On a = 0, f_D = b + c. Hence β′ = a, and ℓ′ = b + c + εa for some ε ∈ F_2.
4. On a = 1, N = f_D + ℓ′ = bd + c + ε. Since deg N ≤ 2, N = bd + c + ε + (a + 1)ψ(b, c, d) with ψ affine. N is an affine function plus the product g_1, so its form has rank 2. If ψ involved c, the quadratic part would contain bd + ac and have rank 4. So the linear part of ψ lies in span(b, d). Then the quadratic part of N, and hence of g_1, lives on S = span(a, b, d). So the linear parts of a_1 and b_1 lie in S, and α = N + g_1 has linear part c + (an element of S).
5. Let N_1 be an input node of gate 2 whose formal value contains G_1. Its formal value is G_1 + c + (an element of S), since β has linear part a ∈ S. So N_1 is an XOR-type gate.
6. The output's formal value is G_2 + (b + c + εa) if γ_1 = 0, and G_2 + G_1 + (an element of S) if γ_1 = 1. So the output o is an XOR-type gate, different from N_1 (N_1 lies before gate 2). If two XOR-type gates contain G_2, then together with N_1 there are three. Otherwise o = g_2 ⊕ P for a node P whose formal value does not contain G_2.
   - (a) γ_1 = 0. P has value b + c + εa, a linear form of weight ≥ 2. So P is an XOR-type gate, and P ≠ N_1 because N_1 contains G_1. That makes three.
   - (b) γ_1 = 1 and P is the gate g_1 itself. Then ℓ has linear part 0, so α has linear part b + c + εa. The x-part of N_1 is then b + c + (const)·a, of weight ≥ 2. Some input of N_1 has G_1 in its formal value. If that input is the node g_1, the other input has a pure linear value of weight ≥ 2 and is an XOR-type gate. Otherwise that input is a node other than g_1 whose value contains G_1, so it is an XOR-type gate. Either way there is a third XOR-type gate (it lies before gate 2, so it is not o).
   - (c) γ_1 = 1 and P ≠ g_1. P has value G_1 + (an element of S), so it is an XOR-type gate. P ≠ N_1, because N_1 involves c. That makes three.

So X(f_D, 2) = 3 and S_∧(f_D) = 5. X(f_D, 3) ≥ 1 because no circuit of size 3 computes f_D, which is part of s(f_D) = 4 (checked by exhaustive search). ∎

Proof of Theorem 2. Put b_j = e_j + e_{j+1}. Then Σ_j b_j = 0, so f_p = Σ_{j<p} (z_j + z_p) b_j. The 2(p − 1) forms z_j + z_p and b_j (j < p) are independent, so rank(B_{f_p}) = 2(p − 1) and MC(f_p) = p − 1 by K1. The radical is R = span(1_z, 1_e), the all-ones vectors on the z- and e-coordinates. So R^⊥ consists of the linear forms of even z-weight and even e-weight, and it contains no single coordinate x_i.

Lower bound X(f_p, p − 1) ≥ 3p − 4. Let C compute f_p with p − 1 AND-type gates. By Theorem Q, the 2(p − 1) AND inputs have G-free formal values whose linear parts are independent and lie in R^⊥. So they are 2(p − 1) distinct nodes, none an input variable (no coordinate lies in R^⊥) and none an AND-type gate (no G). Hence they form a set F of 2(p − 1) XOR-type gates.

Next, let D be the set of XOR-type gates whose formal value has a nonzero G-part and which can be reached from the output by a path through such gates. The G-part of the output is G_1 + ⋯ + G_{p−1}, which has at least two terms since p ≥ 3. So the output is in D. The G-part of a node in D is the sum, over the AND-type gates g_j reached from it, of G_j times the parity of the number of paths. So every g_j is an input of some node of D. Consider the graph on D ∪ {g_1, …, g_{p−1}} with an edge from each node of D to each of its inputs in this set. It is connected, has at most 2|D| edges and has |D| + (p − 1) vertices. So 2|D| ≥ |D| + p − 2, that is, |D| ≥ p − 2. Nodes of F have zero G-part, so D ∩ F = ∅. Hence x(C) ≥ 2(p − 1) + (p − 2) = 3p − 4.

Upper bounds. Computing the forms z_j + z_p and b_j for j < p (2p − 2 XORs), the p − 1 products, and their sum (p − 2 XORs) gives AND p − 1, XOR 3p − 4. The defining formula gives AND p, XOR 2p − 1 (p forms b_j, p products, p − 1 XORs to add). Any circuit for a function that depends on all 2p variables has at least 2p − 1 gates. Items 3 and 4 are arithmetic on these values. ∎

## Verification

    python3 verify.py        # about 30 seconds; output in verify.out

1. f_D. Both circuits are checked on all 16 inputs, and deg f_D = 3 is checked. An exhaustive search over all model-P circuits with at most 4 gates (node values taken up to complement, since negation is free) finds no circuit of size ≤ 3 for f_D, and no circuit with ≤ 2 AND-type and ≤ 2 XOR-type gates. This re-checks s(f_D) = 4 and X(f_D, 2) = 3 independently of the hand proof.
2. Small cases. For every function of 3 variables, and every function of 4 variables with s ≤ 3 (1500 classes up to complement, trivial ones included), some size-minimal circuit has exactly MC(f) AND-type gates. MC(f) is certified by the degree or rank lower bound, which that circuit attains.
3. The family. For p = 3, …, 9, both circuits for f_p are checked on all inputs. The rank of the form is checked to be 2(p − 1) for p ≤ 6.

The lower bound X(f_p, p − 1) ≥ 3p − 4 for general p rests on the proof.

## Prior and related work

- The two-step method and its status as a hypothesis: Boyar–Peralta (ePrint 2009/191), Boyar–Matthews–Peralta (J. Cryptology 2013), with the remarks of Courtois–Hulme–Mourouzis (ePrint 2011/475) and Stoffelen (FSE 2016) quoted above. The examples we found in that literature are multi-output S-boxes, and none is a proved instance of the phenomenon here. In the 25-gate versus 14-gate PRESENT S-box circuits of Courtois et al., both circuits have the same number (4) of non-linear gates. The AES S-box circuit of Boyar–Peralta (ePrint 2011/332) uses 7 instead of 5 ANDs to reduce depth, and its size grows from 16 to 17.
- R. Peralta's page "Circuit minimization work" defines the classes C_n[A, X] of functions with multiplicative complexity A whose AND-optimal circuits need exactly X XOR gates. It states that for 4 variables at most 3 AND and 7 XOR gates are needed, and notes that many of its posted circuits are likely suboptimal. It does not compare with circuits that use more ANDs. Turan–Peralta (LightSec 2014) give the distribution of multiplicative complexity for 4 and 5 variables.
- Theorem Q and K1 are Mirwald–Schnorr, "The multiplicative complexity of quadratic boolean forms", TCS 102 (1992) 307–328, Theorems 3.4–3.6 and Lemma 3.1. Two other entries of this collection are about the same paper ([mirwald-schnorr-pairs-theorems](../mirwald-schnorr-pairs-theorems/), [quadratic-maps-and-count-below-one-level](../quadratic-maps-and-count-below-one-level/)). The bound in Theorem 2 is a short count on top of their rigidity theorem.
- The opposite trade-off (adding gates to reduce the number of XORs) is studied in exact synthesis, for example Fišer et al. (DSD 2017).
- Where we searched: the papers above; Soeken (arXiv:2005.01778); Testa et al. (DAC 2019); Turan (ePrint 2024/133); web searches in December 2026 (AND-minimal versus size-minimal; two-step heuristic; multiplicative complexity and circuit size trade-off). In our search we found no earlier explicit single-output function with a proof that S_∧ > s. We make no claim to priority. The phenomenon was expected by practitioners, and small examples may well appear in unpublished exhaustive tables.

## What was left out

Each of these was checked by only one family, so it is not part of the result:

- The family f_p in the model where NOT gates are counted (as XOR with 1). The upper-bound circuits use only AND and XOR, so we expect the same values, but this was not cross-checked.
- A 4-variable example in that model, c + d·MAJ(a, b, c) (S_∧ = 6 > 5 = s), found by computation only.
- The number of 4-variable functions with S_∧ > s at size 4.
- A weighted version (cost w·c + x).

## Check status

Checked by AI models of two different families (a same-family adversarial check and a cross-family check by Gemini); not peer-reviewed; no human has reviewed it. The cross-family check rederived Theorem Q, the hand proof of Theorem 1 (all cases of step 6) and Theorem 2. It also re-ran exhaustive searches in two models (negation free, and the full B_2 basis), confirming MC(f_D) = 2, X(f_D, 2) = 3, X(f_D, 3) = 1 and s(f_D) = 4. Its corrections are included: the output of Theorem Q is stated with the linear part of ℓ, and the count in Theorem 2 is written so that it accounts for shared subcircuits (path parities).
