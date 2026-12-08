# Small Results in Circuit Complexity and Tensor Rank

A collection of small, self-contained results (23 entries). Each one settles a well-defined question: an exact value, a counterexample, an optimality proof, or a correction to the literature. Every entry has its own page with the question and its source, the result, a complete proof, related work, and a standalone `verify.py`.

[![verify](https://github.com/ObuchiYuki/small-open-problems/actions/workflows/verify.yml/badge.svg)](https://github.com/ObuchiYuki/small-open-problems/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24781429.svg)](https://doi.org/10.5281/zenodo.24781429)

**Author:** Yuki Obuchi  
**First published:** 2026-12-03  
**DOI:** [10.5281/zenodo.24781429](https://doi.org/10.5281/zenodo.24781429) (all versions; per-version DOIs are listed on Zenodo)  
**Status:** research notes (not peer-reviewed). See [How these were checked](#how-these-were-checked).

## Multiplicative complexity over F_2 (number of AND gates; XOR free)

| Entry | Result | Question it answers |
| :--- | :--- | :--- |
| [gf16-multiplication-and-count-9](problems/gf16-multiplication-and-count-9/) | Multiplication in GF(16) needs exactly **9** AND gates | Open bracket [8, 9] in Slop Dealer Research ML-076, MF-147, MF-167 |
| [matmul-2x2-and-count-7-hand-proof](problems/matmul-2x2-and-count-7-hand-proof/) | A **computer-free proof** that 2×2 matrix multiplication needs 7 (the value is due to V. Tulsyan) | Tulsyan's open question asking for a human-readable proof |
| [vector-matrix-product-and-count](problems/vector-matrix-product-and-count/) | L(⟨a,n,c⟩) ≥ n(a+c−1); hence ⟨1,n,c⟩ = nc, so **⟨1,2,4⟩ = 8** and **⟨1,3,3⟩ = 9** | Open entries "7 or 8" and "6 to 9" in the public matrix-format table of xennygrimmato/math |
| [matmul-2x2-by-2xc-and-count](problems/matmul-2x2-by-2xc-and-count/) | ⟨2,2,c⟩ = **3c+1** for every c, so ⟨2,2,3⟩ = 10, **below its bilinear rank 11** | Entry "8 to 11" in the same table, and its remark that no format is known with MC below bilinear rank |
| [matmul-2x2-agreement-one-and-gate](problems/matmul-2x2-agreement-one-and-gate/) | Best agreement of 2×2 matrix multiplication over F_2: **58/256** with affine maps, **63/256** with one-AND circuits | A natural question (no external source found) |
| [mc-padding-point-indicator](problems/mc-padding-point-indicator/) | Padding theorem c_∧(f ⊕ 1_{x*}·y_1⋯y_m) ≥ c_∧(f) + m; an explicit polynomial-time family with MC ≥ N + 3 | Remarks (Boyar–Find; Kojevnikov–Kulikov) that no concrete function with MC above n − 1 is known |
| [and-minimal-not-size-minimal](problems/and-minimal-not-size-minimal/) | f = abd+ac+b+c: every circuit with 2 AND gates has ≥ 5 gates, while 4 gates suffice with 3 ANDs; a quadratic family with gap ≥ p − 4 | The Boyar–Peralta two-step (AND-first) hypothesis; remark of Courtois–Hulme–Mourouzis |
| [multiplicative-complexity-quadratic-correlation](problems/multiplicative-complexity-quadratic-correlation/) | corr_2(f) ≥ (3/4)^{MC(f)}, and (3/4)^{MC(f)−1} for non-affine f, tight | Quadratic analogue of Boyar–Find–Peralta, Corollary 1 |

## Quadratic forms over F_2

| Entry | Result | Question it answers |
| :--- | :--- | :--- |
| [mirwald-schnorr-pairs-theorems](problems/mirwald-schnorr-pairs-theorems/) | Theorem 4.5 of Mirwald–Schnorr (TCS 1992) **fails** for every n ≡ 2 (mod 4), n ≥ 6 (explicit 6-variable counterexample); the proof of their Theorem 4.6 covers only some pairs | Correction to a published theorem |
| [one-sided-circuits-quadratic-pairs](problems/one-sided-circuits-quadratic-pairs/) | In one-sided XOR-AND circuits, L(f_1) + L(f_2) + L(f_1⊕f_2) ≤ 2s; the one-sided optimum equals the level-one complexity on families the published proof does not cover | A restricted case of the open part of the pairs theorem |
| [quadratic-maps-and-count-below-one-level](problems/quadratic-maps-and-count-below-one-level/) | An 8-variable quadratic map with no rank-2 element and **MC 7 < qMC 8**; **qMC(F5 ⊕ F5) = 14** while MC ≤ 12 (gap at least 2) | Mirwald–Schnorr §5 and Boyar–Find §4: are one-level circuits optimal for quadratic maps? |
| [f4-direct-sum-and-quadratic-triples](problems/f4-direct-sum-and-quadratic-triples/) | **L(F_4 ⊕ F_4) = 6**; **L_1 ≤ 6** for every triple of quadratic forms in ≤ 6 variables (L_1 ≤ 5 for pairs, sharp) | The three-output case of the same question (the one-level half; L = L_1 for these triples is left open) |

## Tensors, ranks, formulas, and threshold circuits

| Entry | Result | Question it answers |
| :--- | :--- | :--- |
| [border-rank-jumps-mod-2](problems/border-rank-jumps-mod-2/) | An explicit 94×94×94 integer tensor with rank 94 over Q whose reduction mod 2 has **border rank ≥ 95** | The border-rank analogue of the rank jump of Krishna–Makam |
| [minrank-conjecture-false](problems/minrank-conjecture-false/) | The Jukna–Schnitger Min-Rank Conjecture is **false as stated**, so Problem 7.19 of the Jukna–Sergeev survey has answer "no" (a direct consequence of Lubetzky–Stav 2007) | Jukna–Schnitger Conjecture 2; Jukna–Sergeev Problem 7.19 |
| [ip2-sum-of-threshold-gates](problems/ip2-sum-of-threshold-gates/) | Conditional on OpenAI's Fourier rigidity theorem: inner product mod 2 needs 2^{Ω(√n)} threshold gates in an exact linear combination, and blocky rank 2^{Ω(√n)} | Lower bounds for SUM∘THR / SUM∘ETHR (Roychowdhury–Orlitsky–Siu 1994; spiky-rank paper, Open Problem 1.5) |
| [swap-minus-low-schmidt-rank](problems/swap-minus-low-schmidt-rank/) | Over any field, rank(F − X) ≥ Σ_{i=1}^{Q} max(0, Q − s·i) for X of operator-Schmidt rank ≤ s; equality at s = 1 | A natural question (no external source found) |
| [det-border-rank-char-2](problems/det-border-rank-char-2/) | In characteristic 2, brk(det_n) ≤ 2^{n−1}; brk(det_3) = **4**, brk(det_4) = **8**, 15 ≤ brk(det_5) ≤ 16, 29 ≤ brk(det_6) ≤ 32 | Krishna–Makam (ELA 2021) Problem 3.7 |
| [binary-rank-kronecker-square-24](problems/binary-rank-kronecker-square-24/) | br(A5 ⊗ A5) = **24** for the 5×5 Watson–Shitov matrix (lower bound by SAT with checked DRAT proofs; upper bound Shitov's) | Exact value left open by Shitov's upper bound 24 |
| [parity-representations-lower-bound](problems/parity-representations-lower-bound/) | Conditional on OpenAI's Corollary 6.2: liminf log2 D_F(t)/t ≥ (√5−1)/2 in every characteristic ≠ 2 | Hrubeš (CCC 2024) Problem 1: answer "no" |
| [de-morgan-truncation-conjecture-false](problems/de-morgan-truncation-conjecture-false/) | An explicit family refutes Λ(F) ≤ C√(n·s) for De Morgan formulas | Our own working conjecture, stated as a standalone question |

## Reversible circuits, decision trees, and cancellation

| Entry | Result | Question it answers |
| :--- | :--- | :--- |
| [toffoli-count-multi-controlled-not](problems/toffoli-count-multi-controlled-not/) | C^k NOT needs **2k − 3** Toffoli gates with any number of clean or dirty ancillas (NOT/CNOT/SWAP free, no measurement), matching known constructions | Khattar–Gidney's "optimal Toffoli count (2n − 3)", stated without proof |
| [parity-decision-tree-xor-additivity](problems/parity-decision-tree-xor-additivity/) | Parity decision tree depth of f ⊕ g can be about 3/4 of D_⊕(f) + D_⊕(g) (cubics); it is exactly additive if one side has degree ≤ 2 | Worst-case analogue of O'Donnell–Wright–Zhao–Sun–Tan 2014, Section 6; related to Besselman et al. (CCC 2025), Section 1.4 (not answered) |
| [rectangle-free-single-point-circuits](problems/rectangle-free-single-point-circuits/) | (s + m)(1 + d̄) > \|A\|/e for circuits with single-point responses of a rectangle-free matrix A (d̄ = average exposure); PG(2,q): s = Ω(n^{3/2−δ}) if d̄ = O(n^δ) | Quantifying cancellation between OR and XOR circuits (no external source found) |

## How these were checked

- The derivations were developed with AI assistance (Claude by Anthropic).
- Each result was checked by AI models of two different families: an adversarial check by a model of the same family, and a cross-family check by Gemini (Google).
- Entries added in v1.1 (the seven listed in the release notes) were checked instead by an independent referee from a third family, ChatGPT (OpenAI), who re-ran and re-implemented the computations; each entry page states its own check.
- Entries added in v1.2 (the five listed in the release notes) were checked by a same-family adversarial check and a cross-family check by Gemini, as stated on each page.
- Parts that passed only one family were left out; each entry says what was dropped.
- No human has reviewed any of it, and none of it is peer-reviewed.
- Each entry gives the source of the question it answers. Where someone published part of a result first, the entry says so. In our searches we found no earlier statement of the results presented as new here, but we do not claim priority.

## Reproduce

Each entry has a standalone checker that uses only the Python standard library (3.10+). Every checker runs in at most a few minutes.

```sh
for d in problems/*/; do (cd "$d" && python3 verify.py) || echo "FAILED: $d"; done
```

Some entries have a longer exhaustive mode behind `--full`, described on their pages. For GF(16), the exhaustive search is a small C program that `verify.py --full` compiles and runs, in about 3 minutes.

## Acknowledgments

We gratefully acknowledge [ANIMA Research (@animaresearch)](https://github.com/animaresearch) for contributing an AI-assisted Lean 4 formalization of the exact level-one complexity of the six-variable quadratic pair in the [Mirwald–Schnorr entry](problems/mirwald-schnorr-pairs-theorems/). Their directional-derivative proof of the lower bound and verification of the five-product construction provide an independent formal treatment of this counterexample ([PR #1](https://github.com/ObuchiYuki/small-open-problems/pull/1)).

## How to cite

Use GitHub's "Cite this repository" button, or see [CITATION.cff](CITATION.cff). Please name the entry you use.

> Yuki Obuchi. *Small Results in Circuit Complexity and Tensor Rank.* Research notes, 2026. Zenodo. https://doi.org/10.5281/zenodo.24781429

## License

Code: [MIT](LICENSE). Text: [CC BY 4.0](LICENSE-docs).
