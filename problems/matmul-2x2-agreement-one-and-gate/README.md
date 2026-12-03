# 2×2 matrix multiplication over F_2: best agreement 58/256 with affine maps and 63/256 with one-AND circuits

## The question

How well can a circuit with very few AND gates approximate 2×2 matrix multiplication over F_2? "Approximate" here means that all four output bits are correct at once, on a uniformly random input. For zero AND gates (affine maps) and for one AND gate, this entry gives the exact answer.

No external source poses this question; it is a natural question. It is the smallest case of the quantity agr_{C_k}(F) defined below, which feeds the standard "peeling" lower bound for multiplicative complexity.

## Definitions

- Model: XOR-AND circuits over F_2. AND gates have fan-in 2; their inputs are XORs of variables, the constant 1 and outputs of earlier AND gates. XOR and constants are free. Outputs are XORs of gates, variables and constants. Depth and degree are unrestricted.
- C_k: the set of all maps F_2^N → F_2^r computed by XOR-AND circuits with at most k AND gates. C_0 is the set of affine maps.
- For a target F, agr_{C_k}(F) = max over G ∈ C_k of Pr_x[G(x) = F(x)]. Here x is uniform on F_2^N, and equality means that all r outputs agree simultaneously.
- MM_2: F_2^8 → F_2^4, (X, Y) ↦ XY, with X = [[x11, x12], [x21, x22]] and Y = [[y11, y12], [y21, y22]].
- For f of degree ≤ 2, L(f) is half the rank of the alternating (polar) form of its quadratic part. Every such f satisfies |E_x (−1)^{f(x)}| ≤ 2^{−L(f)}.

## Result

Theorem 1. agr_{C_0}(MM_2) = 58/256. The zero map attains it.

Theorem 2. agr_{C_1}(MM_2) = 63/256. The maximum is over every one-AND circuit. The single AND may multiply any two affine functions of the eight variables, not only an x-form times a y-form, and any affine map may be added to the outputs. It is attained by G = (x11·y11, 0, 0, 0).

Peeling inequality. For every F, every k ≥ 0 and every set S of inputs, each G ∈ C_{k+1} agrees on at least 3/4 of S with some G′ ∈ C_k. Hence agr_{C_k}(F) ≥ (3/4)·agr_{C_{k+1}}(F). If F has a circuit with s AND gates, then

    agr_{C_1}(F) ≥ (3/4)^{max(s−1, 0)}.

(The exponent max(s − 1, 0) matters: for s = 0 the expression (3/4)^{s−1} = 4/3 is larger than 1.)

Consequence. Since (3/4)^4 = 81/256 > 63/256, every XOR-AND circuit for MM_2 has at least 6 AND gates. Theorem 1 alone already gives the same 6, because (3/4)^5 = 243/1024 > 232/1024 = 58/256. Neither value excludes 6: (3/4)^5 < 63/256 and (3/4)^6 < 58/256.

What is not claimed:

- This entry does not prove that MM_2 needs 7 AND gates. That value was first published by V. Tulsyan, and a computer-free proof is in the companion entry [`matmul-2x2-and-count-7-hand-proof`](../matmul-2x2-and-count-7-hand-proof/). The "at least 6" above is weaker and is included only as an illustration of the peeling inequality.
- Nothing is claimed for agr_{C_k}(MM_2) with k ≥ 2. Peeling only gives agr_{C_2} ≤ (4/3)·(63/256) = 84/256.
- The number 216 in the verification is the number of (plane, U) pairs whose Fourier cap equals 63/256. It is not a count of circuits that attain 63.

## Proof

Theorem 1. Lower bound: XY = 0 exactly when both columns of Y lie in ker X. That gives |ker X|² = 4^{2 − rank X} matrices Y for each X. Over F_2 there are 1, 9 and 6 matrices X of rank 0, 1 and 2, so the count is 16 + 36 + 6 = 58.

Upper bound: fix an affine A. The number of inputs with MM_2 = A is

    N(A) = 2^{−4} Σ_{c ∈ F_2^4} Σ_x (−1)^{c·(MM_2(x) + A(x))}.

Write C for the 2×2 matrix of c. Then c·MM_2 = tr(CᵀXY), and its polar form has rank 4·rank C. Indeed, the radical is {(X, Y) : CᵀX = 0, CYᵀ = 0}, which has dimension 4(2 − rank C). Adding the affine function c·A does not change the polar form, so each inner sum has absolute value at most 2^{8 − 2·rank C}. There are 9 matrices C of rank 1 and 6 of rank 2, so

    N(A) ≤ (256 + 9·64 + 6·16)/16 = 58.

Theorem 2. A circuit with one AND has no earlier AND, so both inputs a, b of that AND are affine in the variables. Hence every G ∈ C_1 has the form G = A + U·ab, with A affine and U ∈ F_2^4. If U = 0, or if the linear parts of a and b are dependent, then ab is affine (a·a = a, a·(a+1) = 0, or a factor is constant) and N(G) ≤ 58. Otherwise the quadratic part of ab is the wedge a ∧ b of a 2-plane E of linear forms. Constants and linear terms inside a, b only add an affine map, which is absorbed into A. As above,

    N(G) ≤ Ψ(E, U) := 2^{−4} Σ_c 2^{8 − L(c·MM_2 + (c·U)(a∧b))}.

Ψ depends only on (E, U). There are 10,795 planes E in 8 variables (the Gaussian binomial [8 choose 2]_2) and 15 nonzero U. Evaluating Ψ on all 161,925 pairs gives maximum 63/256, attained at E = span{x11, y11}, U = output (XY)_11. The next values are 61/256 (432 pairs) and 59/256 (1,368 pairs). The witness G = (x11·y11, 0, 0, 0) agrees with MM_2 exactly when (XY)_12 = (XY)_21 = (XY)_22 = 0 and x12·y21 = 0, which happens on 63 of the 256 inputs. ∎

Peeling inequality. If G already lies in C_k, take G′ = G. Otherwise take a circuit for G with k + 1 ANDs and its first AND α·β; α and β are affine. If their linear parts are dependent, α·β is affine; replacing it gives G′ = G in C_k. Otherwise the four sets {α = e_1, β = e_2} partition the cube; choose (e_1, e_2) so that the set contains at most |S|/4 points of S. On the other three sets

    α·β = ζ := (e_2 + 1)α + (e_1 + 1)β + (e_1 + 1)(e_2 + 1),

which is affine. Replacing the gate by ζ gives G′ ∈ C_k agreeing with G on at least 3/4 of S. Apply this with S the agreement set of a best G ∈ C_{k+1}. For the iterated form, start from an exact circuit (agreement 1) and peel s − 1 gates; when s = 0 the map is already in C_1 and the bound is 1. ∎

## Verification

    python3 verify.py        # about 6 seconds on the machine used; output in verify.out

The script uses integer arithmetic only. It

1. counts #{XY = 0} = 58 and the agreement 63 of the witness directly on all 256 inputs;
2. computes the polar ranks of the 15 forms c·MM_2, and checks with a Walsh–Hadamard transform that each bias bound 2^{8 − rank/2} is attained, so the Fourier cap for affine maps is exactly 58;
3. enumerates all 10,795 product classes and all 15 nonzero U, evaluates Ψ, and checks the maximum 63 and the top of the histogram (63: 216, 61: 432, 59: 1,368, 58: 198);
4. checks the bias bound against the Walsh maximum on sampled forms from the search, and checks 300 random one-AND circuits by brute force;
5. checks the identity for ζ in all 16 cases and the arithmetic of the consequence.

The enumeration in step 3 is exhaustive: every one-AND map that is not affine has the form A + U·ab with a 2-plane of linear forms, and all planes and all U are enumerated.

## Prior and related work

- The model is the standard multiplicative-complexity model (Schnorr; Boyar–Peralta and coauthors).
- The independent referee searched for the fractions 58/256 and 63/256 and for one-AND agreement with matrix multiplication, and found no earlier statement. The count 58 of pairs with XY = 0 is an elementary matrix count; the content of Theorem 1 is that no affine map does better.
- The value 7 for MM_2 in this model: Strassen's algorithm gives the upper bound. Hopcroft–Kerr (1971) and Winograd (1971) prove 7 in algebraic models, which do not by themselves bound circuits that only need to be correct as functions on F_2^8. For the Boolean value, see the companion entry [`matmul-2x2-and-count-7-hand-proof`](../matmul-2x2-and-count-7-hand-proof/), which credits Tulsyan's first publication.
- Unrefereed pages on Slop Dealer Research ([MF-149](https://slopdealer.com/research/papers/mf-149/), [MF-180](https://slopdealer.com/research/papers/mf-180/)) give a Boolean lower bound of 6 by a different argument. They do not state 58/256 or 63/256.
- Gola, Shinkar and Singh ([arXiv:2404.08085](https://arxiv.org/abs/2404.08085)) study a different notion of agreement: the fraction of matching entries of a large matrix product. Their results are not about one-AND circuits for the 2×2 function.
- We make no claim to priority.

## Check status

Developed with AI assistance (Claude by Anthropic). Checked by an adversarial review from the same model family and by an independent referee from a different family (ChatGPT, OpenAI), who re-ran and re-implemented the computations; not peer-reviewed; no human has reviewed it. The referee confirmed both exact values. They required one fix: the exponent in the iterated peeling bound must be max(s − 1, 0). They also noted that "the true value is 7" is not proved by this argument.
