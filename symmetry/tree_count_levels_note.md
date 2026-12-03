# Which level decides the tree count on tiered topologies (2026-11-26)

Question (Nameer): x is a logical load (the rate on each ordered rank pair, e.g. of Φ(μ) for an RLP_H optimum), and τ(x) is the least number of pairs in an exact cover Σ_i w_i 1_{P_i} = x. The pairs may be arbitrary, symmetric or not, and by T24 every exact cover is an optimal packing. Is τ easier to determine when the network is tiered, and is it decided by one level?

**Answer.** Yes, and it is the top level. Every tree has to cross the top level, and a pair's rate is at most the load of any logical link it uses. So τ(x) ≥ W / (load of a top-level logical link), where W is the value. For level-uniform loads (§2) this is the best bound any cut can give, the other lower bounds in the write-up (T31, T50 at a tight level) are within a factor 2 of it, and it is attained exactly when all loads are whole multiples of the top-level load. When the top level is the bottleneck, every optimum that is symmetric under the full symmetry group needs ≥ n·n_{L−1}/2 = n²/(2k_L) pairs (fat-tree: n²/(2k)), and the hierarchical one needs exactly that many. T51 is the special case L = 2. The large count comes from symmetrizing, not from the optimum itself: the n shifts of the same hierarchical tree cover their own load with exactly n pairs. **Open:** whether τ = O(W/c_L) also holds when the loads are not whole multiples.

Notation. Model PS, tiered network with digits k_1..k_L ≥ 2 (T43), n_j = k_1⋯k_j (the size of a level-j unit), n = n_L. The level of a rank pair is its highest differing digit. E_j = n(n_j − n_{j−1})/2 is the number of level-j logical links, W = Σ_a x_a / (2(n−1)) is the value (as in T50), and a pair P = (S_in, S_out) consists of two spanning trees with 1_P counting its arcs. R_j = n − n/n_j, and D_j = (n/n_j)(k_j − 1) is the number of level-j links of a hierarchical tree.

## 1. Two facts for any network

**(A) Bottleneck bound.** Let β(x) = max over spanning trees S of min_{{u,v}∈S} max(x_uv, x_vu), which equals the min over partitions of the ranks of the largest load on a crossing arc. Then every exact cover of x has ≥ W/β(x) pairs.

*Proof.* If Σ w_i 1_{P_i} = x with w_i > 0, then w_i ≤ x_a for every arc a of P_i. The in-arborescence of P_i uses every link of its tree S in one direction, so w_i ≤ min_{{u,v}∈S} max(x_uv, x_vu) ≤ β. Summing gives W = Σ w_i ≤ |I|·β. For the two forms of β: a tree crosses every partition, and the links whose larger direction carries more than β form a disconnected graph (otherwise they would contain a tree with minimum above β), whose components are a partition with every crossing arc ≤ β. ∎

This is the weight version of T50 and needs no tight cut. It gives T51(b) in one line: W = εn²/(2p), and every crossing arc carries ≤ ε, so ≥ n²/(2p) pairs. It also gives T51(c) on a wider range. c_τ has W = (1−τ)εn²/(2p) + τn/2 and crossing arcs (1−τ)ε + τ, so it needs ≥ n²/(4p) pairs whenever τ ≤ ε/(1+ε), not only for τ ≤ ε/(4p).

**(B) Whole multiples are exact.** Let x be direction-symmetric (x_uv = x_vu =: x_e) and coverable, with value W. If some u > 0 divides every x_e and W, then x = Σ_{j=1}^{W/u} u·1_{P(T_j)} for spanning trees T_j. In particular, if β(x) divides every x_e and W, then τ(x) = W/β(x).

*Proof.* Let M be the multigraph with x_e/u parallel copies of each link e. Take a partition into r parts. Every pair of a cover contributes two spanning trees, each with ≥ r−1 crossing links, so Σ_{crossing} 2x_e ≥ 2(r−1)W. Hence M has ≥ (r−1)·W/u crossing edges. By Nash-Williams–Tutte, M contains W/u edge-disjoint spanning trees. Together they have (n−1)W/u edges, and that is exactly |E(M)| = Σ_a x_a/(2u). So they use every edge of M, and weight u on each covers x. For u = β the count matches (A). ∎

## 2. Level-uniform loads: the top level decides

x is *level-uniform* if x_uv = c_j whenever (u,v) has level j. This holds for the logical load of Φ(μ), for every RLP_H optimum μ (Lemma 20), whenever H makes all ordered rank pairs of a level one class. That is the case, for example, when H contains the iterated wreath product that permutes the copies inside every unit independently at every level. That product consists of automorphisms when every connector is a switch (or a layer of switches) joined alike to all copies, or a clique of equal links: single switch, leaf–spine, fat-tree, T51's network. It does not hold for rail-optimized networks, tori or hypercubes. In any cover, ȳ_j := E_j c_j / W is the average number of level-j links per tree (each pair counts as its two trees, at the pair's weight). ȳ satisfies ȳ ≥ 0, Σ_{i≤j} ȳ_i ≤ R_j and Σ_i ȳ_i = n−1.

**Theorem.** Let x ≠ 0 be level-uniform. Then:

(a) β(x) = c_L, so τ(x) ≥ W/c_L = E_L/ȳ_L, the number of top-level logical links divided by the average number of top-level links per tree. This is always between n(n − n_{L−1})/(2(n−1)) ≥ n/4 and n·n_{L−1}/2.

(b) The other bounds do not do much better. By (a), no other partition improves (A). The counting bound T31 gives ≤ n/2 ≤ 2W/c_L. T50 with zero slack on the partition into level-j units gives n·n_j/2 ≤ 2W/c_L, with equality to W/c_L at j = L−1.

(c) If c_j/c_L and W/c_L are integers, then τ(x) = W/c_L, attained by symmetric pairs of weight c_L.

(d) The *hierarchical load* (ȳ = D, i.e. the class of a hierarchical tree) has c_j/c_L = n·n_{L−1}/(n_j n_{j−1}), which is an integer. So τ = n·n_{L−1}/2 = n²/(2k_L) whenever n·n_{L−1} is even, and ⌈n·n_{L−1}/2⌉ ≤ τ ≤ n·n_{L−1} otherwise. Examples: single switch n/2 (n even); k-ary fat-tree n²/(2k); leaf–spine with s leaves n²/(2s); T51's x* exactly n²/4 for even n, so T51(b) is tight there.

*Proof.* (a) The level-(L−1) units form a partition whose crossing arcs are exactly the top-level arcs, so β ≤ c_L. Conversely, every partition has a top-level crossing pair. Otherwise, for a rank u in one part, all ranks in other parts lie in u's level-(L−1) unit U, and then all ranks of u's part lie in U too, which is impossible since k_L ≥ 2. So every partition's largest crossing load is ≥ c_L. The range comes from k_L − 1 ≤ ȳ_L ≤ n−1, because each tree joins the k_L level-(L−1) units, and from n_{L−1} ≤ n/2.
(b) T31's bound is L_x/(2(n−1)) ≤ n/2. For T50 with level j: r = n/n_j parts and ≤ n(n − n_j) crossing arcs, so the bound is ≤ n·n_j/2. Zero slack forces every tree to have exactly r − 1 links above level j, so ȳ_L ≤ n/n_j − 1 and W/c_L ≥ n·n_j(n − n_{L−1})/(2(n − n_j)) ≥ n·n_j/4.
(c) This is (B) with u = c_L = β.
(d) D_j/E_j = 2/(n_j n_{j−1}) and c_j = W ȳ_j/E_j. If n·n_{L−1} is odd, use u = c_L/2 in (B). ∎

## 3. If the top level is the bottleneck, every fully symmetric optimum needs n·n_{L−1}/2 pairs

**Theorem.** Tiered network, PS. Let B be a set of links of common capacity C_B that is invariant under the shifts (a union of link classes of A), such that Σ_{e∈B} L_e(δ) = ℓ > 0 for every top-level offset δ and = 0 for every other offset. So B carries only top-level traffic, and carries it evenly. Suppose OPT = n|B|C_B / (2(k_L−1)ℓ), i.e. a hierarchical tree is optimal with B saturated (for example T48(b) with its bottleneck in B). Then:

(a) in every optimal packing, both trees of every pair have exactly k_L − 1 top-level links;
(b) if x is the logical load of an optimal packing and A_top of its top-level arcs carry load, then τ(x) ≥ A_top/(2(k_L−1));
(c) if H is transitive on the top-level arcs (for example H ⊇ the wreath product of §2, so the full automorphism group of a single switch, leaf–spine or fat-tree, or H' of T51), then for **every** optimum μ of RLP_H, every exact cover of the logical load of Φ(μ) has ≥ n·n_{L−1}/2 = n²/(2k_L) pairs. By §2(d) the hierarchical optimum attains this when n·n_{L−1} is even.

*Proof.* (a) B is shift-invariant, so Σ_{e∈B} p_e(u, u+δ) does not depend on u and equals (1/n)Σ_{e∈B} L_e(δ). A pair P therefore puts total load (ℓ/n)·t(P) on B, where t(P) = y_L(S_in) + y_L(S_out) ≥ 2(k_L−1). For an optimal λ this gives Σ_P λ_P (ℓ/n) t(P) ≤ |B|C_B = OPT·2(k_L−1)ℓ/n with Σλ_P = OPT, so Σ_P λ_P (t(P) − 2(k_L−1)) ≤ 0 with every term ≥ 0.
(b) Every exact cover is an optimal packing (T24). By (a), each of its pairs has exactly 2(k_L−1) arcs across the level-(L−1) units, and each loaded top-level arc lies in some pair.
(c) x is constant on top-level arcs (Lemma 20) and positive there, so A_top = 2E_L, and 2E_L/(2(k_L−1)) = n·n_{L−1}/2. ∎

T51(b) for H' is the case L = 2, k_1 = n/p, k_2 = p, with B = the links between cosets (ℓ = n, C_B = ε). For a k-ary fat-tree, B = the up-links into the core (ℓ = n, |B| = n), and the hypothesis says that the core is the binding tier in T48's closed form. Then every optimum of RLP_Aut needs ≥ n²/(2k) = Θ(n^{5/3}) pairs, for every exact cover.

**Shifts instead.** Take the same hierarchical tree T, and suppose its k_L − 1 top-level links have offsets in distinct classes {δ, −δ}, none with 2δ = 0. This is possible whenever k_L − 1 ≤ n_{L−1} and k_L ≥ 3, e.g. the fat-tree with k ≥ 4. Then its n shifts at rate W/n each give a load whose top-level arcs carry ≤ W/n. So β ≤ W/n and τ = n exactly. on_trees_note's ≤ r·n trees are of this kind. So the count n²/(2k_L) is the price of symmetrizing over the full automorphism group. For a small count, symmetrize over A (or another regular group).

## 4. Open: loads that are not whole multiples

Conjecture: τ(x) ≤ C·W/c_L for every level-uniform x and some absolute C. What is known: ≥ W/c_L always, with equality for whole multiples. If the ratios c_j/c_L and W/c_L have common denominator q, then τ ≤ q·W/c_L, which is useless as q grows. The obstacles are these:
(i) the bound is not always attained. On n = 4, k = (2,2), the "flat" load (no level-1 links, so uniform on the 4-cycle of top links) has W/c_L = 4/3 but needs 4 symmetric pairs. Single switch, n = 5, uniform: W/c = 5/2, while symmetric pairs need 4.
(ii) For the flat load on the complete multipartite graph of top links, W/c_L ≈ n/2. An O(n) cover would follow from a Hamiltonian-cycle decomposition of that graph plus a T49-style chain argument, but I have not checked either for multipartite graphs.
For circulant loads (H = A only), (A) and (B) still hold. But β can then come from the cosets of any subgroup of A, and need not be set by the units. For example, the cosets of {0}×Z_3 in Z_2×Z_3 have the level-1 offset among their crossing offsets.

## 5. Evidence (`code/tree_count_levels_experiment.py`, results `code/tree_count_levels_results.txt`)

The script runs an exact MILP for the least number of symmetric pairs P(T) covering x, over all spanning trees of K_n (n ≤ 8). Symmetric pairs give an upper bound on τ. Where that bound meets W/β it is τ itself.
- Whole-multiple level-uniform loads gave τ = W/c_L in all 8 cases: (2,3) hierarchical 6, (3,2) hierarchical 9, (3,2) and (2,3) uniform 3, (2,2,2) hierarchical 16, (2,4) hierarchical 8, (4,2) hierarchical 16.
- Shift expansion of a hierarchical tree on (2,3): τ = 6 = n.
- Loads that are not whole multiples, as counts of symmetric pairs (upper bounds on τ): on (2,2), profiles (2,1) and (1,2) gave 4 and 2 (= W/c_L), while (0,3), (3/2,3/2) and (1/2,5/2) gave 4, 5 and 5 against W/c_L = 1.33, 2.67 and 1.6. On (2,3), (5/2,5/2) gave between 6 and 8 (time limit) against W/c_L = 4.8. The single switch with n = 5 gave 4 against 5/2.

Not added to truths.md. If useful, it would be T52 (A and B) and T53 (§2 and §3, with T51(b) as a special case).
