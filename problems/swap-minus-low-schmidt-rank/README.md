# How far is the swap operator from operators of small operator-Schmidt rank, in rank?

## The question

No external source; a natural question. Let K be any field, V = K^Q, and F the swap operator on V (x) V, F(u (x) v) = v (x) u. F has full rank Q^2 and full operator-Schmidt (Kronecker) rank Q^2. If we subtract an operator X = sum_{t=1}^{s} M_t (x) N_t of operator-Schmidt rank at most s, how small can rank(F - X) be? Equivalently: in a splitting F = X + Y, how do the operator-Schmidt rank of X and the ordinary rank of Y trade off? (The realignment map exchanges ordinary rank and operator-Schmidt rank and fixes F, so the question is symmetric.) We did not find this trade-off posed in the literature; see below.

## Result

For every field K, every Q >= 1, every s >= 0 and all Q x Q matrices M_1, N_1, ..., M_s, N_s over K,

  rank(F - sum_{t=1}^{s} M_t (x) N_t) >= sum_{i=1}^{Q} max(0, Q - s*i).

For s = 1 the bound is Q(Q-1)/2 and it is attained by X = I (x) I, in every characteristic (including 2). So

  min over M, N of rank(F - M (x) N) = Q(Q-1)/2   over every field.

(The sum is written as a finite sum from i = 1 to Q so that the case s = 0 reads rank(F) >= Q^2.) For s >= 2 we do not claim the bound is optimal; for example, for Q <= s < Q^2 the bound is 0 while rank(F - X) >= 1 because F has operator-Schmidt rank Q^2 > s.

## Proof

Fix any basis u_1, ..., u_Q of V, let U_i = span(u_1, ..., u_i) and L_i = sum_t M_t(U_i), so dim L_i <= min(Q, s*i). For each i choose a subspace V_i with V_i cap L_i = 0 and dim V_i = Q - dim L_i, and put W = (+)_i u_i (x) V_i, a subspace of dimension sum_i (Q - dim L_i) >= sum_i max(0, Q - s i).

Claim: F - X is injective on W. Suppose w = sum_i u_i (x) v_i with v_i in V_i, w != 0, and (F - X)w = 0, i.e.

  sum_i v_i (x) u_i = sum_i sum_t (M_t u_i) (x) (N_t v_i).

Let i0 be the largest index with v_{i0} != 0, and apply to the second tensor factor the linear functional lambda with lambda(u_j) = [j = i0] (dual basis). The left side becomes v_{i0}. On the right only i <= i0 occur, and the result sum_{i <= i0} sum_t lambda(N_t v_i) M_t u_i lies in L_{i0}. So v_{i0} lies in V_{i0} cap L_{i0} = 0, a contradiction. Hence rank(F - X) >= dim W, which gives the bound. No division and no eigenvalue argument is used, so the proof works over every field.

Equality for s = 1: (F - I (x) I)(e_a (x) e_b) = e_b (x) e_a - e_a (x) e_b. This is 0 for a = b; the vectors for a < b are supported on disjoint pairs of basis vectors, hence independent (in characteristic 2 too), and the vector for (b, a) is minus the one for (a, b). So rank(F - I (x) I) = Q(Q-1)/2.

## Verification

    python3 verify.py      (about 30 seconds)

Standard library only. It (1) computes min rank(F - M (x) N) exhaustively over all pairs (M, N) for F_2 with Q = 2, 3 and F_3 with Q = 2, and finds Q(Q-1)/2; (2) checks rank(F - I (x) I) = Q(Q-1)/2 over F_2, F_3, F_5, F_7 for Q = 2, ..., 6; (3) for 324 random (and partly structured) X over F_2, F_3, F_5 with Q = 2, ..., 6 and s = 1, ..., 4, builds the subspace W of the proof and checks dim W >= bound and that F - X is injective on W. Output in `verify.out`.

## Prior and related work

- Operator-Schmidt rank of the swap (it is Q^2) and its role as a measure of non-locality are standard in quantum information; see e.g. lecture notes bounding communication by the operator Schmidt number (arXiv:quant-ph/0011036) and recent work on operator Schmidt rank (arXiv:2610.09794). These concern the Schmidt rank itself, not the rank distance studied here.
- The trade-off "rank versus Kronecker rank" for the swap is a matrix-rigidity-type question (rank of F after subtracting a structured low-complexity operator). We did not find this specific question or bound stated anywhere.
- Search (December 2026): general web search on swap operator, operator Schmidt rank, rank distance, low Kronecker rank approximation; a limited arXiv search earlier. Quantum-information literature on gate decompositions was only skimmed. In our search we found no earlier statement of this bound; it is elementary and may well be folklore.

## Check status

Checked by AI models of two different families (same-family adversarial check and cross-family check); not peer-reviewed; no human has reviewed it.
