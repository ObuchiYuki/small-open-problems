# In characteristic 2 the border rank of det_3 is 4 and of det_4 is 8 (brk(det_n) <= 2^{n-1})

## The question

Let K be an algebraically closed field and V = K^n with basis e_1, ..., e_n. The determinant and permanent tensors in V^{(x)n} are

    det_n = sum_{sigma in S_n} sgn(sigma) e_{sigma(1)} (x) ... (x) e_{sigma(n)},    per_n = sum_{sigma in S_n} e_{sigma(1)} (x) ... (x) e_{sigma(n)}.

The border rank brk(T) is the least r such that T is in the Zariski closure of the tensors of rank <= r; equivalently, there are vectors a_{j,l}(t) in K[t]^n and h >= 0 with sum_{l=1}^{r} a_{1,l}(t) (x) ... (x) a_{n,l}(t) = t^h T + t^{h+1}(polynomial tensor).

C. Krishna and V. Makam, "On the tensor rank of 3 x 3 permanent and determinant", Electronic Journal of Linear Algebra 37 (2021), 425-433 (arXiv:1801.00496), prove that the tensor rank of det_3 is 5 over every field, observe that in characteristic 2 their method gives only 4 <= brk(det_3) <= 5, and pose as Problem 3.7: determine the border rank of det_3 over an algebraically closed field of characteristic 2. (In the arXiv version the corresponding question is numbered 3.5.)

## Result

Let K be algebraically closed of characteristic 2 (so sgn = 1 and det_n = per_n).

1. For every n >= 2, brk(det_n) = brk(per_n) <= 2^{n-1}. Explicitly, over F_2[t], with v_c = e_1 + sum_{i=2}^{n} c_i e_i,

       sum_{c in {1, 1+t}^{n-1}} v_c^{(x)n} = t^{n-1} per_n + t^n Q,

   where Q is a 0/1 tensor. (The identity holds over every ring of characteristic 2; the bound is on the geometric border rank, i.e. after passing to an algebraic closure.)
2. brk(det_3) = 4. This answers Krishna-Makam's Problem 3.7.
3. brk(det_4) = 8.
4. 15 <= brk(det_5) <= 16 and 29 <= brk(det_6) <= 32.

The lower bounds in 2-4 are not new in substance (see Prior work); the new ingredient for the equalities is the characteristic-2 upper bound 2^{n-1}.

## Proof

Upper bound. Put c_1 := 1. The coefficient of e_{i_1} (x) ... (x) e_{i_n} in the sum is sum_c prod_j c_{i_j}, which factors over coordinates as prod_{i=2}^{n} (1 + (1+t)^{m_i}), where m_i is the number of j with i_j = i. If some m_i = 0 (i >= 2), the factor is 1 + 1 = 0. Otherwise all m_i >= 1 for i >= 2 and sum_{i>=1} m_i = n, so either m_1 = 1 and every m_i = 1 (the index tuple is a permutation), or m_1 = 0 and exactly one m_i = 2, the others 1. In characteristic 2, 1 + (1+t) = t and 1 + (1+t)^2 = t^2. So a permutation has coefficient exactly t^{n-1} and the other surviving tuples have coefficient exactly t^n. Hence the sum of the 2^{n-1} rank-one tensors v_c^{(x)n} is t^{n-1} per_n + t^n Q. Divide by t^{n-1} and let t -> 0.

This is Glynn's formula for the permanent with the signs +-1 (which need a division by 2^{n-1}) replaced by 1 and 1+t.

Lower bound (recursive Koszul flattening, the method of Han-Ju-Kim, arXiv:2503.12032, Proposition 3.2, with p = (1, 2, ..., n-2)). For T in V_1 (x) ... (x) V_n define the linear map

    F(T): Lambda^{1}V_1 (x) Lambda^{2}V_2 (x) ... (x) Lambda^{n-2}V_{n-2} (x) V_{n-1}^*  ->  Lambda^{2}V_1 (x) ... (x) Lambda^{n-1}V_{n-2} (x) V_n

by linearity from F(a_1 (x) ... (x) a_n): s_1 (x) ... (x) s_{n-2} (x) alpha -> alpha(a_{n-1}) (a_1 ^ s_1) (x) ... (x) (a_{n-2} ^ s_{n-2}) (x) a_n.

- Rank-one tensors. For a != 0, a ^ (.): Lambda^p K^n -> Lambda^{p+1} K^n has rank C(n-1, p) over any field (change basis so that a = e_1; the image is spanned by the distinct basis vectors e_1 ^ e_S, 1 not in S). F(a_1 (x) ... (x) a_n) is the tensor product of these maps and the rank-one map alpha -> alpha(a_{n-1}) a_n, so its rank is rho_n = prod_{p=1}^{n-2} C(n-1, p), or 0 if some a_j = 0. Values: rho_3 = 2, rho_4 = 9, rho_5 = 96, rho_6 = 2500.
- Semicontinuity. F is linear in T, so rank F(sum of r rank-one tensors) <= r rho_n, and {T : rank F(T) <= r rho_n} is Zariski closed (minors). Hence brk(T) >= ceil(rank F(T) / rho_n).
- Computation. For T = per_n the matrix of F(T) is a 0/1 matrix (wedge signs disappear mod 2), so its rank over K equals its rank over F_2. The ranks are 8, 70, 1426, 70692 for n = 3, 4, 5, 6 (matrix sizes 9, 96, 2500, 162000), giving brk >= 4, 8, 15, 29.

Combining the two bounds gives items 2-4. There is no contradiction with the known tensor ranks (5 for det_3 by Krishna-Makam, 12 for det_4 over F_2 by Houston-Goucher-Johnston): border rank can be strictly smaller than rank, and the degeneration does not specialize to a decomposition over F_2 because the error term t^n Q does not vanish at any value of t in F_2.

## Verification

    python3 verify.py      (about 25 seconds)

Standard library only. The script checks the degeneration identity coefficient by coefficient over F_2[t] for n = 2..6; computes the flattening rank of per_n over F_2 twice for n = 3, 4, 5 (direct Gaussian elimination on the full matrix, and an independent construction that splits the matrix into weight blocks: each permutation term uses every coordinate once, so a source of weight w maps into output weight w + (1, ..., 1)); computes the n = 6 rank 70692 with the weight-block method; and checks on random F_2-rational rank-one tensors that the flattening rank is rho_n (a sanity check; the proof is the change-of-basis argument). Output in `verify.out`.

## Prior and related work

- n = 3 lower bound: Derksen-Makam (Linear and Multilinear Algebra 67 (2019), arXiv:1709.06131), Lemma 1.13, give brk(perm_3) >= 4 with no characteristic hypothesis; in characteristic 2, perm_3 = det_3. Krishna-Makam record 4 <= brk(det_3) <= 5 in characteristic 2. Only the upper bound 4 is new for n = 3.
- n = 4, 5 lower bounds: Han-Ju-Kim, Theorem 5.7, state brk(perm_4) = 8 and brk(perm_5) >= 15 for characteristic != 2, but their proof uses minors of determinant +-1, which are nonzero over every field; with det_n = per_n this already gives brk(det_4) >= 8 and brk(det_5) >= 15 in characteristic 2. The rank 70692 for n = 6 is in their Theorem 5.6 in characteristic 0; we recomputed it over F_2.
- Upper bounds in characteristic 2: Glynn's formula (Glynn, European J. Combin. 31 (2010)) gives 2^{n-1} only when 2 is invertible. Houston-Goucher-Johnston (Combin. Probab. Comput. 33 (2024), arXiv:2301.06586) give tensor rank <= 2^n - n in characteristic 2 (Corollary 13) and rank 12 for n = 4 over F_2 (Theorem 17).
- Y. Liu, "The border rank of the five-row permanent" (Hexagon preprint hexagon:2611.01116v1, 26 November 2026) gives, for n = 5, a 16-point evaluation degeneration valid over every field (a related construction: evaluations on {0, t}^4), and states that brk(per_5) = 16 in characteristic 0 and in characteristic 2, hence brk(det_5) = 16 in characteristic 2, with a computer certificate for the lower bound. We did not check that certificate, so this entry states only 15 <= brk(det_5) <= 16. Liu's paper treats n = 5 only.
- Not answered here: Han-Ju-Kim's Question 4.8 (whether brk(det_4) = 12) concerns characteristic != 2, where det_4 is a different tensor from per_4; it was answered (12) over subfields of C in arXiv:2510.11051. The characteristic-2 value 8 says nothing about it.
- In the sources opened (citation tracking of Krishna-Makam through Semantic Scholar and OpenAlex, arXiv searches, the papers above) we found no earlier determination of brk(det_3) = 4 or brk(det_4) = 8 in characteristic 2. MathSciNet and zbMATH were not searched. The upper bound is a one-line modification of Glynn's formula, and an expert may well consider it immediate. We make no priority claim.

## Check status

Developed with AI assistance (Claude by Anthropic). Checked by an adversarial review from the same model family and by an independent referee from a different family (ChatGPT, OpenAI), who re-ran and re-implemented the computations; not peer-reviewed; no human has reviewed it. The referee reproduced the n = 6 rank independently.

What was left out: an earlier draft described brk(det_4) = 8 as a negative answer to Han-Ju-Kim's Question 4.8; the referee rejected that reading and it is dropped. The exact value of brk(det_5) (15 or 16) is not decided here.
