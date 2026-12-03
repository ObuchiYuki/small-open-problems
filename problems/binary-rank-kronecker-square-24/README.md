# The Kronecker square of the 5 x 5 Watson-Shitov matrix has binary rank exactly 24

## The question

The binary rank br(T) of a 0/1 matrix T is the least number of all-ones combinatorial rectangles R x C that partition the 1-entries of T (every 1-entry in exactly one rectangle, no 0-entry in any). It is invariant under transposition and under row and column permutations.

Watson's matrix (T. Watson, "Nonnegative rank vs. binary rank", Chicago J. Theoret. Comput. Sci. 2016; arXiv:1603.07779, Theorem 2(2)) is the 5 x 6 matrix M whose columns are indexed by the edges 12, 13, 14, 23, 24, 34 of K_4, whose rows 1-4 are the vertex-edge incidences and whose row 5 is all ones:

    111000
    100110
    010101
    001011
    111111

Watson shows br(M) = 5 while its nonnegative rank is 4, notes that deleting any column gives another such example, and conjectures (Conjecture 1) that br(M^{(x)k}) = 5^k for all k; he mentions k = 2 as a possible computer check. Let A5 be M with one column deleted (all choices are equivalent under row and column permutations; below, edge 34 is deleted). Up to row and column permutations this is the 5 x 5 matrix B studied by Y. Shitov, "Factoring Kronecker squares of nonnegative matrices with GPT-5.6 Sol" (2026, DOI 10.13140/RG.2.2.26449.90723), Theorem 1 and Section 3, which proves br(B) = 5 and gives a displayed partition showing br(B (x) B) <= 24. A lower bound matching 24 is not established there.

## Result

    br(A5 (x) A5) = 24.

The upper bound is Shitov's (we give our own explicit partition into 24 rectangles, checked directly). The new part is the lower bound br(A5 (x) A5) >= 24, which is computer-assisted: a SAT encoding, split into 8 cases, each refuted by Kissat 4.0.4 with a DRAT proof accepted by the independent proof checker drat-trim.

Context (not claimed here). For Watson's 5 x 6 matrix itself, br(M (x) M) = 25. This is already known: Nishida, arXiv:2612.00585v1, Theorem 3, with an independently checked DRAT proof. Combining the two, the Kronecker squares of M and of A5 have different binary ranks (25 versus 24), although M and A5 both have binary rank 5 and nonnegative rank 4. The strict inequality br(A5 (x) A5) < br(M (x) M) needs only the 24-rectangle partition together with Nishida's theorem. Nothing here is claimed about k >= 3.

Relation to our earlier note: [watson-binary-rank](https://github.com/ObuchiYuki/watson-binary-rank) (DOI 10.5281/zenodo.24586599) shows br(M^{(x)k}) = 4^{k+o(k)}, so Watson's conjecture fails for large k; this entry settles the exact value of the second Kronecker power for the 5 x 5 variant A5.

## Proof

Working orientation. We use the transpose: rows of A5 (x) A5 are ordered pairs of edges (from 12, 13, 14, 23, 24), columns are ordered pairs over {0, 1, 2, 3, 4} (0 stands for the all-ones row), and an entry is 1 iff each coordinate is 0 or an endpoint of the corresponding edge. This is a 25 x 25 matrix with 15^2 = 225 ones.

Upper bound. `verify.py` lists 24 rectangles and checks that they are nonempty, lie inside the matrix, contain only 1-entries, and cover every 1-entry exactly once.

Fooling set. In the transpose of M the four 1-entries (edge 12, vertex 1), (13, 3), (14, 4), (23, 2) are pairwise fooling (for i != j, T[r_i, c_j] T[r_j, c_i] = 0). Their Kronecker square is a fooling set of 16 entries in A5 (x) A5 (two distinct product pairs differ in some coordinate, and a zero cross-entry there is a zero cross-entry of the product). No edge 34 is used, so all 16 survive the deletion. All 16 lie in "full" columns (both coordinates nonzero). So any partition puts them in 16 distinct rectangles.

The CNF Phi_z (K rectangle slots t = 0..K-1). Variables R[t][i], C[t][j] (row i / column j in slot t), Z[t][n] for each 1-entry n = (i, j) in a fixed order, and auxiliaries U[t][n]. Clauses:

1. Z[t][n] <-> R[t][i] and C[t][j].
2. For every 0-entry (i, j) and every t: not R[t][i] or not C[t][j].
3. Every 1-entry is covered by exactly one slot (one at-least-one clause and all pairwise exclusions).
4. The 16 fooling entries are placed in slots 0..15.
5. U[t][0] -> Z[t][0], and U[t][n] -> U[t][n-1] or Z[t][n] (so U[t][n] true forces slot t to cover some entry of index <= n; only these forward implications are imposed).
6. Case split (in Phi_z only): slots 16..K-z-1 select at least one full column; slots K-z..K-1 select no full column.
7. Symmetry breaking inside each group of free slots: for consecutive slots t-1, t in the same group, not Z[t][0], and Z[t][n] -> U[t-1][n-1] for n >= 1.

Soundness (no partition is lost). Take a partition into m <= K nonempty rectangles. Put the rectangles containing the 16 fooling entries into slots 0..15. Let f be the number of the other rectangles that contain a full column and set z = K - 16 - f, so 0 <= z <= K - 16. Put those f rectangles into slots 16..16+f-1 in increasing order of the first 1-entry they cover, and the remaining nonempty rectangles followed by K - m empty slots (no rows, no columns) into slots K-z..K-1, again in order of first covered entry with the empty slots last. Give U[t][n] its intended meaning (slot t covers some entry of index <= n). Clauses 1-5 hold because this is a partition; clause 6 holds by construction (an empty slot selects no column); for clause 7, two nonempty rectangles cannot share their first covered entry since they are disjoint, so in each sorted group a slot covering entry n has a predecessor whose first covered entry has index < n. Hence some Phi_z is satisfiable. Conversely, any satisfying assignment of any Phi_z gives a partition into at most K rectangles (drop the slots with empty cross product). So br <= K iff some Phi_z, z = 0..K-16, is satisfiable.

Lower bound. For K = 23 the eight formulas Phi_0, ..., Phi_7 (11,500 variables, 88,213 to 88,528 clauses each) are unsatisfiable. Each was refuted by Kissat 4.0.4, which wrote a DRAT proof, and each proof was accepted by drat-trim (revision 2e3b2dc0ecf938addbd779d42877b6ed69d9a985) with "s VERIFIED"; checking times were 68, 213, 477, 380, 183, 55, 8 and 1 seconds. Hence br(A5 (x) A5) >= 24.

## Verification

    python3 verify.py      (about 2 seconds)

The script (standard library only):
- checks the 24-rectangle partition exactly (including that every listed cell is inside the matrix);
- checks the 16-entry fooling set;
- as a positive control, writes the K = 24 CNFs and checks that the explicit partition, placed as in the soundness proof, satisfies every clause (unsplit, and in its own case z = 5);
- regenerates the eight K = 23 CNFs and checks that their SHA-256 digests equal those of the eight files whose DRAT proofs were verified.

Output is in `verify.out`.

Reproducing the UNSAT side (needs a SAT solver and a DRAT checker; not standard library):

    for z in 0 1 2 3 4 5 6 7; do
      python3 verify.py cnf A5 23 A5-23-$z.cnf $z
      kissat A5-23-$z.cnf A5-23-$z.drat        # Kissat 4.0.4; expect "s UNSATISFIABLE" (exit code 20)
      drat-trim A5-23-$z.cnf A5-23-$z.drat     # expect "s VERIFIED"
    done

The proofs are large (the eight DRAT files together with one further CNF/DRAT pair come to about 0.6 GB compressed) and are not included here. Solver time per case was minutes on a desktop machine. The unsplit K = 23 formula (`python3 verify.py cnf A5 23 A5-23.cnf`) is also valid, but was not solved within about 4.5 minutes by Kissat.

## Prior and related work

- Watson (2016): the matrix M, br(M) = 5 > 4 = nonnegative rank, the remark that deleting a column gives another example, and Conjecture 1.
- Shitov (2026, DOI 10.13140/RG.2.2.26449.90723), Theorem 1: br(B) = 5 and the upper bound br(B (x) B) <= 24 for the 5 x 5 matrix B, which is A5 up to row and column permutations. The upper bound in this entry is his.
- Nishida, arXiv:2612.00585v1: Theorem 3 proves br(M (x) M) = 25 with a checked DRAT proof (and credits an earlier solver-only computation of that value to us); Theorem 2 sharpens the failure of Watson's conjecture from our k >= 33 to k >= 27. Neither theorem gives the exact rank of A5 (x) A5.
- Poindexter (DOI 10.5281/zenodo.21669565) proves an exact value 24 for a different 5 x 5 matrix (14 ones rather than 15); it does not bear on A5.
- In the sources above and a targeted follow-up search we found no earlier proof of br(A5 (x) A5) >= 24. This is not a priority claim.

## Check status

Developed with AI assistance (Claude by Anthropic). Checked by an adversarial review from the same model family and by an independent referee from a different family (ChatGPT, OpenAI), who re-ran and re-implemented the computations; not peer-reviewed; no human has reviewed it. The referee re-derived the CNF sizes, wrote a second encoding, re-solved all eight cases, and generated and checked the DRAT proofs.

What was left out: the value br(M (x) M) = 25 is stated only as context, credited to Nishida (our own computation of it is not presented as a result). Nothing is claimed for k >= 3.
