# The Jukna-Schnitger Min-Rank Conjecture is false as stated (a consequence of Lubetzky-Stav 2007)

## The question

S. Jukna and G. Schnitger, "Min-rank conjecture for log-depth circuits", J. Comput. System Sci. 77(6) (2011); arXiv:1005.1009 (https://arxiv.org/abs/1005.1009). For an m x n matrix A with entries in {0, 1, *}:

- a completion is a 0/1 matrix obtained by replacing each * by 0 or 1; mr(A) is the minimum GF(2)-rank of a completion;
- an operator G = (g_1, ..., g_m) is consistent with A if g_i depends only on the variables x_j with a_ij = *;
- L in {0,1}^n is a solution if for some completion M and some consistent G, Mx = G(x) for all x in L; opt(A) is the largest size of a solution (the largest linear solution has size lin(A) = 2^{n - mr(A)}).

Conjecture 2 (Min-Rank Conjecture) of that paper: there is a constant eps > 0 such that opt(A) <= 2^{n - eps * mr(A)} for every (0,1,*)-matrix A. It is restated as Problem 7.19 in the survey S. Jukna, I. Sergeev, "Complexity of linear Boolean operators", Foundations and Trends in Theoretical Computer Science 9(1) (2013): "Is s(A) <= 2^{n - eps R(A)} for some constant eps > 0?", with the remark that a positive answer would give a negative solution to Problem 7.18.

## Result

The conjecture, as written, is false, so the answer to Problem 7.19 as written is "no". This follows directly from a 2007 theorem of Lubetzky and Stav; the only work is matching definitions.

Statement. For an undirected graph G on [n], let A_G be the n x n (0,1,*)-matrix with 1 on the diagonal, * at (i, j) and (j, i) for every edge ij, and 0 elsewhere. Then mr(A_G) = minrk_2(G) and opt(A_G) >= 2^{n - l(G)}, where minrk_2 and l (the optimal index-code length) are as in Lubetzky-Stav. Consequently, for every constant eps_0 > 0 and all sufficiently large n there is a square (0,1,*)-matrix A_G with

  opt(A_G) > 2^{n - eps_0 * mr(A_G)}.

Scope. This refutes only the combinatorial conjecture (Conjecture 2 / Problem 7.19). It says nothing about the linearization conjecture (Conjecture 1 of Jukna-Schnitger) or about Problem 7.18 of the survey: the survey's implication "7.19 true => 7.18 negative" has a false premise and gives no information about 7.18. Those remain open as far as we know. The matrices A_G used here encode the identity operator, which has trivial linear circuits.

## Proof

Lubetzky-Stav (E. Lubetzky, U. Stav, "Non-linear index coding outperforming the linear optimum", FOCS 2007; IEEE Trans. Inform. Theory 55 (2009); arXiv:0806.1919), Theorem 1.1: for every eps > 0 and all sufficiently large n there is an explicit undirected n-vertex graph G with minrk_2(G) >= n^{1-eps} and l(G) <= n^{eps}. Here a binary matrix fits G if it has 1s on the diagonal and 0 at every non-edge i != j, minrk_2(G) is the least GF(2)-rank of a matrix fitting G, and an index code of length l is a map E : {0,1}^n -> {0,1}^l with decoders D_i such that D_i(E(x), x restricted to N(i)) = x_i for all i and x.

Step 1: mr(A_G) = minrk_2(G). The completions of A_G are exactly the 0/1 matrices with 1 on the diagonal and 0 at non-edges, i.e. the matrices fitting G.

Step 2: opt(A_G) >= 2^{n - l(G)}. Take an optimal index code (E, D_1, ..., D_n). By pigeonhole some codeword c has |E^{-1}(c)| >= 2^n / 2^{l}. On L := E^{-1}(c) we have x_i = D_i(c, x|_{N(i)}) =: g_i(x), and g_i depends only on the variables in N(i), i.e. on the * positions of row i. With the completion M = I (all * set to 0), Mx = G(x) on L, so L is a solution.

Step 3. Apply Theorem 1.1 with eps = 1/4: mr(A_G) >= n^{3/4} and opt(A_G) >= 2^{n - n^{1/4}}. Given eps_0 > 0, once n^{1/2} > 1/eps_0 we get n^{1/4} < eps_0 n^{3/4} <= eps_0 mr(A_G), so opt(A_G) > 2^{n - eps_0 mr(A_G)}. Since eps_0 is arbitrary, no constant eps works. A_G is square, so the survey's square formulation is covered too.

Remark (circuit form). The index code gives a depth-2 circuit for the identity operator (width l(G) <= n^eps, direct wires along the edges of G), while any linear depth-2 circuit with the same direct-wire pattern needs width >= mr(A_G) >= n^{1-eps} (Jukna-Schnitger's Lemma 2.1 relating linear circuits and mr). So linearization that keeps the direct wires fixed can cost a polynomial factor in width. Conjecture 1 allows rewiring and is not affected.

## Verification

    python3 verify.py      (under a second)

The refutation is asymptotic, so the script only checks the dictionary on small cases: for the 5-cycle C5 it computes mr(A_G) = 3 (all 1024 completions), lin = 4 and opt(A_G) = 5 (independence number of the confusion graph on {0,1}^5, Jukna-Schnitger Theorem 5.2), checks an explicit solution of size 5 against the definition, and checks opt >= lin on all labelled 4-vertex graphs. C5 is not a counterexample by itself (the conjecture allows a constant eps); it is the smallest illustration of a non-linear solution beating the linear optimum.

## Prior and related work

- The whole content is Lubetzky-Stav's theorem; we only observe that their matrices are instances of the Jukna-Schnitger setting. Experts in index coding may well consider this immediate.
- Jukna-Schnitger themselves (Section 9, Examples 9.1-9.2) refute generalized versions of the conjecture and state that those examples do not refute the conjecture as such. Their paper does not cite index coding, Bar-Yossef et al., Riis, or Lubetzky-Stav.
- Closely related earlier work linking non-linear "guessing" strategies to Valiant's circuit questions: S. Riis, "Information flows, graphs and their guessing numbers", Electronic J. Combin. 14 (2007) R44, which shows that some of Valiant's conjectures on linear circuits fail. Golovnev, Regev and Weinstein ("The minrank of random graphs", arXiv:1607.04842) cite Jukna-Schnitger and Lubetzky-Stav in separate paragraphs, without connecting them to Conjecture 2.
- Search (December 2026): arXiv title/abstract/metadata queries ("min-rank conjecture", Jukna together with index coding, guessing number together with min-rank), the citing papers of Jukna-Schnitger (OpenAlex), the texts of Golovnev-Regev-Weinstein, Dvir-Golovnev-Weinstein, Ko, Natarajan Ramamoorthy-Rashtchian, and general web searches combining "min-rank conjecture" with counterexample/refuted/index coding/guessing number. In our search we found no earlier written statement that Conjecture 2 / Problem 7.19 is refuted by Lubetzky-Stav. We did not check Jukna's 2012 book "Boolean Function Complexity" chapter on this topic, nor his web errata, and the observation may well be known informally; we make no priority claim.

## Check status

Checked by AI models of two different families (same-family adversarial check and cross-family check); not peer-reviewed; no human has reviewed it.
