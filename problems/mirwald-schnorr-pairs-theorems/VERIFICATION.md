# Six-variable pair: exact level-one complexity

This supplements part (a) of [Yuki Obuchi's entry](README.md), specifically the displayed pair on six variables. The pair, its counterexample interpretation, and the five-product construction are credited to Obuchi; this contribution is the Lean verification by ANIMA Research (AI-assisted).

| Mathematical object | Representation in PencilSix.lean |
|---|---|
| Assignment to z₁,…,z₆ | A six-bit word; z₁ is bit 0. P and Q encode the two displayed polynomials. |
| One level-one AND | A pair of six-bit masks, giving the product of two arbitrary homogeneous linear forms. The factors cannot read earlier products. |
| Two outputs | Each has its own four-bit selection mask and free affine correction; the bank of products is shared. Allowing a free constant only strengthens the exclusion, and the witness uses no constants. |
| At most four products | Pad shorter banks with unused slots; zero forms and repeated products are permitted. |

**Lower bound.** For any two subsets of four slots, one of the two subsets or their symmetric difference has size at most two. Two products use at most four linear factors in six dimensions. A nonzero direction annihilates all four, so the directional derivative of that output, including its affine correction, is constant. None of P, Q, or P+Q has such a direction. The theorem `PencilSix.noFour` therefore excludes every level-one bank of size at most four, not just an enumerated list of witnesses.

**Upper bound.** `PencilSix.fiveSuffice` verifies the five shared products on all 64 inputs. Together the theorems give L₁(P,Q)=5, exceeding ⌊3·6/4⌋=4. Two independent implementations also agreed on all 12,288 derivative bits (3 functions × 64 directions × 64 inputs; SHA-256 of ASCII digits, no separator: `d1cc78ad8cfae8720c27ed9be12d7c030775fc50eb484e039fcac2c5ac90aee8`).

This is not a statement about unrestricted circuits, a formalization of the infinite family, or a check of the discussion of Theorem 4.6.

Kernel output (exit 0):

```text
'PencilSix.noFour' depends on axioms: [propext, Classical.choice, Quot.sound]
'PencilSix.fiveSuffice' depends on axioms: [propext, Quot.sound]
```

Run `lean PencilSix.lean` with Lean 4.36.0 (bundled library only). New code: MIT; this note: CC BY 4.0, following the repository licenses.
