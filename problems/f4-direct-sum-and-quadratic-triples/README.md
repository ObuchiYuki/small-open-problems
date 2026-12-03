# Two copies of F_4 multiplication need 6 AND gates, and triples of quadratic forms in at most 6 variables have one-level complexity at most 6

## The question

Mirwald and Schnorr (TCS 102 (1992) 307–328) proved that for one quadratic form over F_2, one-level circuits are optimal (L = L_1). They stated the same for pairs and left three or more forms open (their Section 5). Boyar and Find ([arXiv:1407.6169](https://arxiv.org/abs/1407.6169), TCS 2018, Section 4) repeat the question as open for m ≥ 3 outputs.

This entry settles two small cases around that question:

- the exact AND complexity of two disjoint copies of multiplication in F_4, for unrestricted circuits;
- the one-level half of the question for triples of quadratic forms in at most 6 variables: L_1 ≤ 6 always.

The other half, L = L_1 for those triples, is left open here (see "What was left out").

## Definitions

Over F_2; "+" is XOR.

- XOR-AND circuit: inputs x_1, …, x_n and the constant 1. AND gates have fan-in 2; their inputs are XORs of variables, constants and earlier AND gates. XOR is free. The circuit must compute the map as a function on all of F_2^n. No restriction on depth or degree.
- L(F) (the multiplicative complexity): the least number of AND gates computing F.
- L_1(F), for F with quadratic coordinates: the least number of ANDs in a one-level circuit (each AND multiplies two affine functions of the variables; outputs are XORs of these products and affine functions). Clearly L ≤ L_1.
- For f of degree ≤ 2, its class modulo affine functions is its alternating form B_f, and rk(f) = rank B_f (even). Products of two affine forms have rank 0 or 2 ("product classes"). L_1(F) is the least m such that the span of F modulo affine functions lies in the span of m product classes. For one form, L_1(f) = rk(f)/2.
- F_4 multiplication: with w² = w + 1, (a_0 + a_1w)(b_0 + b_1w) = (a_0b_0 + a_1b_1) + (a_0b_1 + a_1b_0 + a_1b_1)w, a map F_2^4 → F_2^2. F_4 ⊕ F_4 is two copies on disjoint variables (8 inputs, 4 outputs).

## Result

Theorem D. L(F_4 ⊕ F_4) = 6 = L_1(F_4 ⊕ F_4).

Theorem E1. For every triple (f_1, f_2, f_3) of quadratic forms in at most 6 variables, L_1(f_1, f_2, f_3) ≤ 6.

Along the way: every pair of quadratic forms in 6 variables has L_1 ≤ 5, and 5 is attained. This corrects the value ⌊3·6/4⌋ = 4 given by Mirwald–Schnorr's Theorem 4.5, which is false for n ≡ 2 (mod 4), n ≥ 6 (see the companion entry [`mirwald-schnorr-pairs-theorems`](../mirwald-schnorr-pairs-theorems/)).

## What was left out

The version of these results sent to the independent referee also stated, for the same triples, that L = L_1 (no circuit beats the one-level optimum). That statement rested on a large exhaustive circuit enumeration (all circuits with at most 5 ANDs, about 2.5·10^13 cases) that had a single implementation, was not included, and relied on two normalisation steps that were not written out. The independent referee could not decide it, so it is dropped. It remains open here. (A public, non-peer-reviewed note by V. Tulsyan asserts it by a different method; see Prior work.)

That version's proof of E1 cited Mirwald–Schnorr's Theorem 4.5 at n = 6, which is false. The proof below replaces that step and does not use it.

## Proof of Theorem D

Upper bound. Karatsuba uses 3 ANDs per copy: p = a_0b_0, q = a_1b_1, r = (a_0 + a_1)(b_0 + b_1), with outputs p + q and r + p. Two copies give L ≤ L_1 ≤ 6.

Product lemma. If a, b and ab have degree ≤ 2, then the class of ab lies in span(a, b) + (one class of rank ≤ 2). Proof: ab, a + ab and b + ab have degree ≤ 2 and pairwise disjoint supports. A degree-≤2 function of rank ≥ 4 has weight ≥ 3·2^{n−3} (in a symplectic basis it is Σ_{i≤h} x_iy_i plus an affine function, h ≥ 2). Three such functions would weigh more than 2^n, so one of the three has rank ≤ 2.

Lemma F. If every AND gate of a circuit with c ANDs has degree ≤ 2, then all gates lie in span(p_1, …, p_c) + Aff for some product classes p_i, so L_1 ≤ c. (Induction over the gates with the product lemma.)

Lower bound. Let W be the span of the four outputs modulo affine functions; dim W = 4. Its 15 nonzero elements have rank 4 (the six nonzero elements of one copy: multiplication by a nonzero field element is a nondegenerate pairing) or rank 8 (the nine mixed elements, sums over disjoint variables). Let C be an optimal circuit with t ≤ 6 ANDs.

Step 1. Some AND g_1 = α·β depends on no earlier AND, so α and β are affine. Neither is constant, or the gate would be affine and removable. On the affine hyperplane H = {α = 0}, g_1 ≡ 0, so F restricted to H is computed with t − 1 ANDs.

Step 2. Restricting a quadratic function to an affine hyperplane restricts its alternating form to a codimension-1 subspace, so its rank drops by 0 or 2. So the restriction of W to H still has dimension 4, with six elements of rank ≥ 2 and nine of rank ≥ 6. Each AND raises the dimension of the gate span modulo affine functions by at most 1, so t − 1 ≥ 4.

Step 3. Suppose t = 5. The restricted circuit has 4 ANDs, and its gate span (dimension ≤ 4 modulo Aff) contains the restricted W (dimension 4). So the two are equal and every gate has degree ≤ 2. By Lemma F, the restricted W is spanned by 4 product classes P_1, …, P_4, which form a basis. Each nonzero element is a sum of a nonempty subset of the P_i, and each P_i occurs in exactly 8 of the 15 nonzero elements. Rank is subadditive, so the sum of the 15 ranks is at most 8·(4·2) = 64. But it is at least 6·2 + 9·6 = 66. Contradiction, so t = 6. ∎

The argument never searches circuits, and it applies to unrestricted XOR-AND circuits (gates may feed later gates), not only to bilinear ones.

## Proof of Theorem E1

All three tools below are invariant under an invertible linear change of variables, and an alternating form's orbit under GL_6(F_2) is determined by its rank. A triple in fewer than 6 variables is also a triple in 6 variables, so it suffices to treat 6 variables. If the triple spans a space of dimension ≤ 2, it is a pair, covered by the pair bound below. So let T be the 3-dimensional span.

Pair bound (6 variables): L_1 ≤ 5. If a pair contains a nonzero element of rank ≤ 4, that element costs ≤ 2 products and a complementary element costs ≤ 3, so L_1 ≤ 5. Otherwise all three nonzero elements have rank 6. Move the first to f = z1z2 + z3z4 + z5z6. Every coset of the 3-dimensional space span(z1z2, z3z4, z5z6) contains a form of rank ≤ 4 (checked on all 4,096 cosets), so the second form is a sum of an element of that span and at most two products. Total ≤ 3 + 2 = 5. The bound is attained by the pair

    z1z4 + z2z5 + z3z6,   z1z6 + z2z4 + z2z6 + z3z5,

whose three nonzero elements all have rank 6: counting gives L_1 ≥ ⌈(3 + 3 + 3)/2⌉ = 5 (each product contributes to at most two of the three elements).

Case 1: T contains a nonzero element of rank 2. That element is one product, and a complementary pair costs at most 5. Total ≤ 6.

Case 2: T contains an element of rank 4 (and possibly elements of rank 6). Move it to F = z1z2 + z3z4. There are exactly 10 ways to write F = p + q with p, q product classes. Fix one, with S = span(p, q). A nonzero element of T/⟨F⟩ is "good" for S if it lies in S + (a sum of at most two product classes). If two of the three nonzero elements of T/⟨F⟩ are good, then T lies in the span of p, q and four further products: six in all. For the first decomposition, 864 of the 16,383 nonzero vectors of V/⟨F⟩ are not good. A space T that this decomposition does not certify has at least two such vectors among its three. All C(864, 2) = 372,816 pairs of them were tested against the other nine decompositions, and each of the resulting spaces is certified by one of them. (V/⟨F⟩ is parametrised by the forms whose z1z2 coefficient is 0, which is a linear section; the reduction modulo S is the linear echelon reduction.)

Case 3: all seven nonzero elements of T have rank 6. Move one to f = z1z2 + z3z4 + z5z6. The 3-spaces through f correspond to the 2-dimensional subspaces of a fixed 14-dimensional complement; there are [14 choose 2]_2 = 44,731,051 of them, enumerated once each by reduced echelon form, and exactly 222,720 have all seven nonzero elements of rank 6. f has 1,120 decompositions f = p_a + p_b + p_c into product classes. For a decomposition, every nonzero vector of the 12-dimensional quotient by S′ = span(p_a, p_b, p_c) is a sum of at most two product images. A space T is certified when the 2-dimensional image of T in that quotient lies in the span of three product images: then T lies in the span of six products. The test used is sufficient: some generator g of the image is q_1 (+ q_2), and the other generator lies in span(q_1, q_2), or in span(q_1, q_2) plus one more product image. Running the first seven decompositions in turn leaves 27,456, 5,712, 1,656, 864, 288, 288 and finally 0 spaces uncertified.

In Case 3, L_1 ≥ ⌈7·3/4⌉ = 6 by the same counting (each product contributes to at most 4 of the 7 nonzero elements), so the cover is optimal there. ∎

## Verification

    python3 verify.py        # about 6 seconds on the machine used; output in verify.out

The script uses only the Python standard library. It checks:

1. Theorem D: Karatsuba on all 16 inputs; the ranks {4: 6, 8: 9} of the 15 nonzero output combinations; for all 255 hyperplane directions and all 15 forms, the rank drops (only 0 or 2: 1,440 and 2,385 times); the inequality 66 > 64; and, as an extra check, that no product-spanned space of dimension ≤ 5 contains the output span, so L_1 = 6 directly.
2. The pair bound: the rank census {0: 1, 2: 651, 4: 18,228, 6: 13,888} of all forms in 6 variables; the coset property for span(z1z2, z3z4, z5z6); the 5-product cover of the displayed pair.
3. Case 2 exactly as described: 10 decompositions, 864 bad vectors, 0 uncovered spaces.
4. Case 3 exactly as described: 1,120 decompositions, 44,731,051 spaces through f, 222,720 all-rank-6 ones, and 0 left after seven decompositions.

The enumerations in steps 3 and 4 are exhaustive over the spaces through a fixed element of each rank, which suffices by the GL_6(F_2)-transitivity above.

## Prior and related work

- Mirwald–Schnorr (TCS 102, 1992), Sections 4–5, and Boyar–Find (arXiv:1407.6169, Section 4) are the sources of the question. The floor formula ⌊3n/4⌋ of Mirwald–Schnorr's Theorem 4.5 fails at n = 6; see [`mirwald-schnorr-pairs-theorems`](../mirwald-schnorr-pairs-theorems/).
- L(F_4 multiplication) = 3 is classical. Bilinear direct-sum theorems do not give Theorem D, because an unrestricted circuit may feed an AND into a later AND. The independent referee found no published unrestricted proof that L(F_4 ⊕ F_4) = 6; this is a negative search result.
- V. Tulsyan, public repository [xennygrimmato/math](https://github.com/xennygrimmato/math), file `research/mm/quadratic-question.md` (commit fd384d8, 2026-11-28), Theorem 6, asserts that MC = L_1 for every 3-dimensional space of quadratic forms in six variables, by a census plus SAT. That is the statement we dropped above; Tulsyan's note covers it by a different method. The note is not peer-reviewed, its own Section 9 says the list of 6-variable orbit representatives was not independently checked, and we have not re-run its LRAT proofs.
- Slop Dealer Research ([MF-165](https://slopdealer.com/research/papers/mf-165/), not peer-reviewed) reports MC = L_1 for 3-dimensional families in at most 5 variables.
- A family with L < L_1 exists in 6 variables with 5 outputs (the author's earlier note, Zenodo [10.5281/zenodo.24525440](https://doi.org/10.5281/zenodo.24525440)); see also [`quadratic-maps-and-count-below-one-level`](../quadratic-maps-and-count-below-one-level/).
- We make no claim to priority.

## Check status

Developed with AI assistance (Claude by Anthropic). Checked by an adversarial review from the same model family and by an independent referee from a different family (ChatGPT, OpenAI), who re-ran and re-implemented the computations; not peer-reviewed; no human has reviewed it. The referee confirmed Theorem D. For E1, the original proof cited the false Theorem 4.5; the proof above is the referee's replacement, and `verify.py` re-implements it. The statement L = L_1 for these triples could not be decided and is not claimed.
