# Small Results in Circuit Complexity and Tensor Rank

A collection of small, self-contained results. Each one settles a well-defined question: an exact value, a counterexample, an optimality proof, or a correction to the literature. Every entry has its own page with the question and its source, the result, a complete proof, related work, and a standalone `verify.py`.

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
| [mc-padding-point-indicator](problems/mc-padding-point-indicator/) | Padding theorem c_∧(f ⊕ 1_{x*}·y_1⋯y_m) ≥ c_∧(f) + m; an explicit polynomial-time family with MC ≥ N + 3 | Remarks (Boyar–Find; Kojevnikov–Kulikov) that no concrete function with MC above n − 1 is known |

## Quadratic forms over F_2

| Entry | Result | Question it answers |
| :--- | :--- | :--- |
| [mirwald-schnorr-pairs-theorems](problems/mirwald-schnorr-pairs-theorems/) | Theorem 4.5 of Mirwald–Schnorr (TCS 1992) **fails** for every n ≡ 2 (mod 4), n ≥ 6 (explicit 6-variable counterexample); the proof of their Theorem 4.6 covers only some pairs | Correction to a published theorem |
| [one-sided-circuits-quadratic-pairs](problems/one-sided-circuits-quadratic-pairs/) | In one-sided XOR-AND circuits, L(f_1) + L(f_2) + L(f_1⊕f_2) ≤ 2s; the one-sided optimum equals the level-one complexity on families the published proof does not cover | A restricted case of the open part of the pairs theorem |

## Tensors, ranks, and threshold circuits

| Entry | Result | Question it answers |
| :--- | :--- | :--- |
| [border-rank-jumps-mod-2](problems/border-rank-jumps-mod-2/) | An explicit 94×94×94 integer tensor with rank 94 over Q whose reduction mod 2 has **border rank ≥ 95** | The border-rank analogue of the rank jump of Krishna–Makam |
| [minrank-conjecture-false](problems/minrank-conjecture-false/) | The Jukna–Schnitger Min-Rank Conjecture is **false as stated**, so Problem 7.19 of the Jukna–Sergeev survey has answer "no" (a direct consequence of Lubetzky–Stav 2007) | Jukna–Schnitger Conjecture 2; Jukna–Sergeev Problem 7.19 |
| [ip2-sum-of-threshold-gates](problems/ip2-sum-of-threshold-gates/) | Conditional on OpenAI's Fourier rigidity theorem: inner product mod 2 needs 2^{Ω(√n)} threshold gates in an exact linear combination, and blocky rank 2^{Ω(√n)} | Lower bounds for SUM∘THR / SUM∘ETHR (Roychowdhury–Orlitsky–Siu 1994; spiky-rank paper, Open Problem 1.5) |
| [swap-minus-low-schmidt-rank](problems/swap-minus-low-schmidt-rank/) | Over any field, rank(F − X) ≥ Σ_{i=1}^{Q} max(0, Q − s·i) for X of operator-Schmidt rank ≤ s; equality at s = 1 | A natural question (no external source found) |

## How these were checked

- The derivations were developed with AI assistance (Claude by Anthropic).
- Each result was checked by AI models of two different families: an adversarial check by a model of the same family, and a cross-family check by Gemini (Google).
- Parts that passed only one family were left out; each entry says what was dropped.
- No human has reviewed any of it, and none of it is peer-reviewed.
- Each entry gives the source of the question it answers. Where someone published part of a result first, the entry says so. In our searches we found no earlier statement of the results presented as new here, but we do not claim priority.

## Reproduce

Each entry has a standalone checker that uses only the Python standard library (3.10+). Every checker runs in at most a few minutes.

```sh
for d in problems/*/; do (cd "$d" && python3 verify.py) || echo "FAILED: $d"; done
```

Some entries have a longer exhaustive mode behind `--full`, described on their pages. For GF(16), the exhaustive search is a small C program that `verify.py --full` compiles and runs, in about 3 minutes.

## How to cite

Use GitHub's "Cite this repository" button, or see [CITATION.cff](CITATION.cff). Please name the entry you use.

> Yuki Obuchi. *Small Results in Circuit Complexity and Tensor Rank.* Research notes, 2026. Zenodo. https://doi.org/10.5281/zenodo.24781429

## License

Code: [MIT](LICENSE). Text: [CC BY 4.0](LICENSE-docs).
