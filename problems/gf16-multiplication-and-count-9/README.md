# Multiplication in GF(16) needs exactly 9 AND gates over F_2

## The question

Model: circuits over F_2 with fan-in-2 AND gates, where XOR gates and the constant 1 are free (XOR-AND circuits, "XAGs"). The circuit must compute the function exactly, at every point of the cube. The multiplicative complexity MC(F) of a map F: F_2^N -> F_2^m is the least number of AND gates in such a circuit. AND inputs may be any affine combination of inputs and earlier AND outputs (so nonlinear intermediate values may be reused).

The map here is multiplication in GF(16) = F_2[t]/(t^4 + t + 1), written in the polynomial basis: F: F_2^8 -> F_2^4, (x, y) -> x*y. Karatsuba gives 9 AND gates.

The bracket MC(GF(2^4) multiplication) in [8, 9] in the unrestricted model is listed as an open question by Slop Dealer Research:

- ML-076, "Multiplicative complexity bracket for GF(2^4) multiplication", published 2026-09-04, marked "OPEN QUESTION": https://slopdealer.com/research/papers/ml-076/ (checked 2026-12-03: still open, no change since publication).
- MF-147, "Basis-free lower bound on the multiplicative complexity of GF(2^k) multiplication", published 2026-09-04: https://slopdealer.com/research/papers/mf-147/ . It proves MC >= 8 at k = 4. It says its proof technique cannot exceed 8 at k = 4, so the bracket [8, 9] stays open.
- MF-167 on the same site lists "unrestricted MC(GF(16) mult) in [8,9]": https://slopdealer.com/research/papers/mf-167/

## Result

Theorem. MC(GF(16) multiplication) = 9 in the unrestricted XOR-AND model.

The lower bound comes from this finite fact. Let C_2 be the set of maps F_2^8 -> F_2^4 computable with at most 2 AND gates. These maps may have any degree, and the second gate may use the first. Every map in C_2 agrees with F (on all 4 output bits at once) on at most 45 of the 256 points.

The value 45 is attained, for example by two bilinear products. Only "at most 45" is needed for the theorem.

## Proof

Write agr_k(F) for the largest fraction of points z at which some map in C_k agrees with F(z) on every output.

Step 1 (peeling one gate). Let G be computed with k+1 AND gates, and let S be any set of points. Then some G' in C_k agrees with G on at least 3|S|/4 points of S.

Proof. Take the last AND gate in topological order, with inputs a and b. Its output feeds no other AND gate, only output XORs. Split S into 4 classes by the value of (a, b). Drop the smallest class, which has at most |S|/4 points. Every function on 3 points of F_2^2 is affine, so on the remaining points ab = λa + μb + ν for suitable constants. Replace the gate by this affine expression. The new circuit has k AND gates and agrees with G on the remaining points.

Step 2 (consequence). Suppose some circuit with s AND gates computes F. Applying step 1 s - k times, starting from S = all points, gives agr_k(F) >= (3/4)^(s-k). Take s = 8 and k = 2: agr_2(F) >= (3/4)^6 = 729/4096 = 45.5625/256. So some map in C_2 would agree with F on at least 46 points. Steps 3 to 6 show that none does. Hence MC(F) >= 9.

Step 3 (shape of C_2). A map in C_2 has the form G = A + u_1 g_1 + u_2 g_2. Here A is an affine map, u_1 and u_2 are in F_2^4, g_1 = l·l' is a product of affine forms, and g_2 = a·b with a = α + ε g_1, b = β + δ g_1, where α and β are affine and ε, δ ∈ {0, 1}.

Step 4 (reduction to one gate). Suppose G agrees with F on a set S with |S| = m >= 46. Pick the class (a_0, b_0) of (a, b) with the fewest points in S. On F_2^2 we have ab = λa + μb + ν + [a = a_0][b = b_0] for suitable constants. So G = G' + u_2·E everywhere, where:

- G' = A'' + v g_1 for some affine map A'' and some v ∈ F_2^4. This is a "one-product" map.
- E is the indicator of {a = a_0, b = b_0}.

G' agrees with F on at least ⌈3m/4⌉ >= 35 points. If v = 0, G' is affine, and affine maps agree with F on at most 31 points (a Walsh bound: every nonzero output combination of F is a bilinear form of full rank 4). So v ≠ 0.

The set E is of one of two kinds:

- If ε = δ = 0, E is an intersection of two affine hyperplanes (or a larger set).
- Otherwise, E = H ∩ {g_1 = γ}, where H is an affine hyperplane (or everything) and γ is affine.

Step 5 (normalisations). Each normalisation below is a bijection that preserves agreement counts.

- (i) WLOG g_1 = (a·z)(b·z) with linear forms a and b. Affine corrections are absorbed into A'' and into the family of sets E.
- (ii) The group of 1800 maps (x, y) -> (λ x^(2^j), μ y^(2^j)), together with the swap (x, y) -> (y, x), satisfies F∘g = σ∘F with σ linear and invertible. So only one 2-dimensional space span{a, b} per orbit is needed: 15 orbits of the 10795 spaces. Within an orbit, only one v per orbit of the stabiliser is needed.
- (iii) Translating by w in the common kernel of a and b fixes g_1 and adds a linear map to F. This lets one fix 6 bits of A''.

Step 6 (exhaustive search). The program search_c2.c enumerates, for every orbit representative and every v:

1. all one-product maps A'' + v g_1 that agree with F on >= 35 points. Candidates are pruned exactly with the Walsh bound 16·#agree <= 256 + Σ_c |W_c|, and the agreement is then computed exactly.
2. for each of them, every u_2 ≠ 0 and every set E of the two kinds in step 4. The new agreement is #agree(G') - |E ∩ {F = G'}| + |E ∩ {F + G' = u_2}|.

The only pruning in part 2 is the exact necessary condition that both sets defining E contain at least 46 - #agree(G') points of {F + G' = u_2}. Result: 11 of the 15 orbits have one-product maps with >= 35 agreements, and in no case does the extension reach 46. This completes the proof.

Upper bound. Two-level Karatsuba multiplies two 4-term binary polynomials with 9 AND gates. Reduction mod t^4 + t + 1 is linear, so it is free. verify.py builds this circuit and checks it on all 256 inputs.

## Verification

- `python3 verify.py` (pure Python, about 5 s) checks:
  - the 9-AND circuit;
  - the numbers in step 2;
  - the identity in step 4;
  - the affine bound 31;
  - the 1800 symmetries;
  - the orbit decomposition 10795 = 60+10+225+1800+900+450+450+900+1800+900+900+1800+450+75+75.
- `python3 verify.py --full` also compiles and runs `search_c2.c`, the exhaustive part of step 6. This needs a C compiler, because a pure-Python run of this search would take many hours. It took about 3.5 minutes (201 s, single-threaded, machine under other load) on an Apple-silicon Mac mini. The output is in `verify.out`.

The exhaustive part was done by three independent implementations. Two of them are not included here. All three gave the same counts: 422,865 one-product maps with >= 35 agreements per active space (338,835 / 67,824 / 16,206 with 35 / 36 / 37 agreements), and none reaching 46.

## Prior and related work

- The upper bound 9 (Karatsuba) and the lower bound 8 (MF-147, above) were known. The open bracket [8, 9] is stated in ML-076, MF-147 and MF-167.
- G. Morse (arXiv:2608.30238, 2026) reports that multiplying two 4-term binary polynomials (8 inputs, 7 outputs) needs 9 AND gates in the unrestricted model. GF(16) multiplication is a linear image of that map. So this transfers only the upper bound 9 to GF(16), not the lower bound.
- J. Boyar and M. G. Find (arXiv:1407.6169) ask whether quadratic circuits are optimal for systems of quadratic forms. Here the optimum 9 is attained by a quadratic circuit, but this single case does not answer their question.
- Step 1 is the standard "drop the last gate on the smallest quarter" argument. Its use with a class of 2-gate maps and an exhaustive search is what gives the extra unit at k = 4.
- Search: on 2026-12-03 we ran web searches for public terms ("multiplicative complexity", "GF(16)" / "GF(2^4) multiplication", "unrestricted", "XAG", "exact", "lower bound"). We also read the three Slop Dealer pages above and looked at OpenAlex/Semantic Scholar citers of MF-147 (it has no DOI and no indexed citers). In this search we found no earlier statement that 9 is optimal. This is not a claim of priority.

## Check status

Checked by AI models of two different families (same-family adversarial check and cross-family check); not peer-reviewed; no human has reviewed it.
