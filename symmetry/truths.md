# Truths: Symmetric DualColl

Statuses: **Approved** = approved by Nameer; **Pending approval** = proven in `symmetric_dualcoll.tex`, awaiting review; **In progress** = open (P-IDs). If a claim turns out false, its negation replaces it (same ID).
Default model: DualColl's scheduler-routed AllReduce model ([DC]: full-duplex `G=(V∪S,E)`, `C_e=C_ē>0`, ranks `R`, `n=|R|≥2`, `N=|V∪S|`, route separability), with `H` a group of automorphisms (preserving `R`, links, capacities) given by `g` generators, admissible paths `H`-invariant. Terminology: objects are *symmetric* if some h∈H maps one to the other; a *class* is a maximal set of mutually symmetric objects (link class, rank class, tree class H·T, logical-link class); `m_H` = number of link classes, `r_H` = number of rank classes; `RLP_H` = class-reduced LP (one constraint per link class), `Φ` = spreading each representative evenly over its tree class.

## Approved

**T5. Invariance.** For all σ∈H: σT is a routed tree and A_{σe,σT}=A_{e,T}; under hop-count local equal next-hop spraying, p_{σe}(σF)=p_e(F), so A_{σe,σP}=A_{e,P} for pairs.

**T6. Symmetric optimum.** The H-average of any optimal packing is optimal and H-invariant.

**T10. Symmetric DualColl guarantee.** GK on RLP_H with the oracle of T8 returns μ̂ with Σμ̂ ≥ (1−ε)²·OPT in at most m_H⌈ε⁻¹(1+log_{1+ε}m_H)⌉ iterations, and Φ(μ̂) is a feasible packing of the same value (SR and PS). Uses T2, T7, T8, T9.

**T16. Arc-transitive closed form.** If H is transitive on E, OPT = |E|C/MST_hop (MST of the metric h(u,v)+h(v,u) on R); with no switches and R=V this is |E|C/(2(n−1)): ring nC/(n−1), k×k torus (k≥3) 2nC/(n−1), d-cube dnC/(2(n−1)). Corollary of T15.

**T18. Single-class max-min exactness.** If RLP_H has an optimum on one representative T* (e.g. under T15), instantiating each distinct tree of H·T* once gives, under tree-coupled max-min fairness, exactly OPT/|H·T*| per tree and exactly OPT in total (no duplication, no ε loss); same for PS pairs. Uses T3, T7.

**T20. Symmetric packings need many trees.** If H is transitive on R, every nonzero H-invariant packing uses ≥ n/2 distinct trees (≥ n if every support tree has a central vertex).

**T21. Two trees suffice on a star.** On one switch with n≥4 even ranks, a Hamiltonian path (rate C(n−2)/(2(n−1))) plus the double star on its two ends (rate C/(n−1)) is optimal, and no single tree is; so by T20 a rank-transitive symmetric optimum can use ≥ n/4 times more trees than necessary.

**T22. Only counts matter.** For a routed tree T, Ā_{o,T}=Σ_c ν_c(T)·a_o(c), where ν_c(T) is the number of T's routed logical links in logical-link class c and a_o(c) is the load one link of class c puts on link class o; so T's column in RLP_H depends only on its count vector ν(T).

**T24. Exact repacking.** Any trees T_i with weights w_i≥0 and Σ_i w_i·1_{T_i}=x (over routed logical links) form a feasible packing with the same value and the same physical load on every link as Φ(μ); such a decomposition exists with at most L_x trees, where L_x is the number of routed logical links that carry load (x_ρ>0), i.e. the total size of the logical-link classes the representatives use; this bound does not depend on |H|.

**T33. Few link classes imply few rank classes.** r_H ≤ m_H, because the class of a link determines the class of its starting rank and every rank has an outgoing link.

## Pending approval

**T1. [DC] Oracle correctness.** Projection plus MST returns a minimum-dual-cost routed tree (SR); per-root min in/out-arborescences return a minimum-cost pair (PS).

**T2. [DC] GK guarantee.** Algorithm 1 with an exact minimum-cost column oracle returns a feasible packing of value ≥ (1−ε)²·OPT (Garg–Könemann 2007, as cited by [DC]).

**T3. [DC] Max-min lower bound.** If a feasible allocation gives every instantiated tree copy rate ≥ X, tree-coupled max-min fairness gives every copy ≥ X.

**T4. [DC] Duplication.** Algorithm 3 with scale y gives copies in [yk, yk+k−1] and ratio Σa_i/(ykX*) ≤ 1+(k−1)/(yk).

**T29. Symmetric trees load symmetric links evenly.** Spreading one unit of rate evenly over the class of trees symmetric to T puts load exactly Ā_{o,T}/|o| on every link of each link class o (a single tree need not).

**T7. Class reduction is exact.** OPT(RLP_H)=OPT; every feasible λ is RLP_H-feasible, and for feasible μ, Φ(μ) is feasible with the same value and loads each arc e by exactly Σ_T μ_T Ā_{o(e),T}/|o(e)|. The first direction needs no symmetry; the second uses T29. Holds for the PS pair LP too.

**T8. Reduced oracle.** With class-tied prices y_e=η_{o(e)}, Σ_o η_o Ā_{o,T}=Σ_e y_e A_{e,T}, so DualColl's unchanged oracle (T1) is an exact oracle for RLP_H.

**T9. GK iteration count.** Algorithm 1 on any packing LP with m rows runs at least 1 and at most m⌈ε⁻¹(1+log_{1+ε} m)⌉ iterations. ([DC]'s displayed m⌈ε⁻¹log_{1+ε}m⌉ drops the "1+" and equals 0 at m=1.)

**T11. Projection with r_H sweeps.** With class-tied prices, all SR projected weights come from r_H Dijkstra runs plus O(n²) look-ups (d_y(u,v)=d_y(u_i, π_u⁻¹v)), and all PS weights from r_H destination DP sweeps plus O(n²) look-ups; class-load vectors cost O(N·m_H) per sweep; one-time preprocessing O(n²+gn) for transversal tables and O(g(N+|E|)α) for classes.

**T12. Root-indexed oracles with r_H roots.** With H-invariant projected weights, the PS pair oracle needs only r_H roots, O(r_H n²) instead of O(n³), and the AllGather/ReduceScatter tuple oracle costs O(r_H n² + n²) instead of O(n³) (using the O(n²) dense Chu–Liu/Edmonds bound cited by [DC]).

**T13. Total runtime.** SR symmetric DualColl reaches (1−ε)²·OPT in O((m_H(1+log m_H)/ε²)·[r_H((|E|+N)log N + N·m_H) + n²]) plus preprocessing, versus O((|E|log|E|/ε²)·[n(|E|+N)log N + n²]) for DualColl; in PS the bracket is r_H(N+|E|+n²)+n².

**T14. Sparsification.** Any feasible μ for RLP_H can be converted, within its support and without changing loads or lowering value, to one with ≤ m_H representatives, in O(|supp μ|·m_H³) operations; the expansion then has ≤ m_H·|H| distinct trees.

**T15. Simultaneous minimizer.** With ℓ_o=min_T Ā_{o,T}, OPT ≤ min_{o: ℓ_o>0} |o|C_o/ℓ_o; if one routed tree T* attains every ℓ_o simultaneously, equality holds and the single class H·T* is optimal.

**T17. Fat-tree and star closed forms.** For the k-ary fat-tree (k≥4 even, hosts as ranks, n=k³/4, tier capacities C_h, C_ea, C_ac): OPT = (n/2)·min{C_h/(n−1), C_ea/(k²/2−1), C_ac/(k−1)}. For one switch with n ranks: OPT = nC/(2(n−1)). Corollary of T15.

**T19. Sharper duplication for symmetric allocations.** If the explicit allocation is H-symmetric with r tree classes all of size s, [DC]'s Algorithm 3 achieves ratio ≤ 1+(r−1)/(yr) (instead of 1+(rs−1)/(yrs)) with ≤ s(yr+r−1) copies; exact for r=1, y=1. Uses T4.

**T23. Logical load of the symmetric expansion.** Φ(μ) puts rate x_ρ=Σ_T μ_T ν_{c(ρ)}(T)/|c(ρ)| on each routed logical link ρ; x is constant on each logical-link class.

**T25. Limits of exact repacking.** Any decomposition in T24 needs ≥ L_x/(n−1) trees; on a single switch with H = all rank permutations it needs ≥ n/2 for every μ, and with H = rotations and a Hamiltonian-path representative it needs exactly n, whereas matching physical loads only needs 2 (T21).

**T26. Class-by-class Kruskal.** With class-tied prices, sort the pair classes by their common weight W_c; some MST uses exactly ν_c = κ_before − κ_after pairs of class c (κ = number of connected components of the graph on R formed by all pairs in the classes scanned so far), so the oracle's column Ā_o = Σ_c ν_c a_o(c) needs one weight and one route per pair class plus component counts, never the n² projected graph. The counts κ can always be maintained by union–find over the pairs of each scanned class (O(n²α) worst case, stopping once κ=1); T27 computes them faster when the rank symmetry is regular.

**T27. Near-linear oracle for regular rank symmetry.** If H acts on the ranks through a group A of size n acting regularly, then all pair weights come from one Dijkstra (W_a = d(e,a)+d(e,a⁻¹)), κ = n/|⟨classes used so far⟩|, at most log₂ n classes get ν_c>0, and one oracle call costs O((|E|+N)log N + N log n + n log² n) (n log n abelian) instead of O((|E|+N)log N + n²).

**T28. Total runtime with the fast oracle.** Under T27, symmetric DualColl reaches (1−ε)²·OPT in O((m_H(1+log m_H)/ε²)·[(|E|+N)log N + n log² n]); for the k-ary fat-tree (A = Z_k×Z_{k/2}², m_H=6) this is O(n log² n/ε²) versus DualColl's O(n³ log² n/ε²). Uses T10, T26, T27.

**T30. PS tree classes have at most |H_R| members.** Under packet spraying a pair is fixed by every symmetry that fixes all ranks, so each class of symmetric pairs has ≤ |H_R| members (H_R = the permutation group H induces on the ranks); with T14, any RLP_H solution is realized by ≤ m_H·|H_R| pairs without loss, i.e. ≤ m_H·n when H_R is regular (fat-tree ≤ 6n, torus with translations ≤ 4n).

**T31. Counting lower bound.** Any exact cover of x by pairs uses ≥ L_x/(2(n−1)) ≤ n/2 pairs, so counting alone never forces more than n/2.

**T32. Weak symmetry can force Θ(n²) trees.** On the complete graph of n≥4 ranks with direct links, for almost every H-invariant capacity vector near uniform, every optimal packing (PS or SR) uses ≥ d_H trees, d_H = number of classes of symmetric undirected links: n(n−1)/2 for no symmetry, (n²−1)/4 for the reflection u↦−u (n odd), ⌊n/2⌋ for rotations.

**T34. What m_H = O(1) buys.** With O(1) link classes: O(1/ε²) GK iterations; O((|E|+N)log N + n²) per oracle call, and O((|E|+N)log N + n log² n) when the rank symmetry is regular; O(1) representative trees; under packet spraying a lossless realization with ≤ m_H·|H_R| pairs (O(n) when regular), while any symmetric realization needs ≥ n/2 when rank-transitive; duplication loss ≤ 1+(m_H−1)/(y·m_H) for equal-size tree classes. Uses T10, T11, T14, T19, T20, T27, T30, T33.

**T35. Rank-transitive symmetry of K_n has at most n−1 link classes.** If H is transitive on the n ranks of the complete graph, the number d_H of classes of symmetric undirected links is ≤ n−1 (every class contains a link at rank 0); so the genericity/dimension argument of T32 can never force more than n−1 trees under rank-transitive symmetry.

**T36. Near-uniform circulant loads are covered by 7n−10 pairs.** Complete graph on n≥4 ranks, PS. There is an explicit family F_n of ≤ 7n−10 spanning trees (n stars, 4(n−2) stars with one leaf re-hung, ≤ 2(n−1) chord trees: each chord graph D_δ minus one link per cycle, joined through rank 0, plus a matching star) and an η_n>0 such that every logical load x that is constant on chord classes and equal in both directions, with |c_d − c̄| ≤ η_n c̄ for all chord lengths d, equals Σ_T w_T·1_{P(T)} with w_T ≥ 0, P(T) = (T,T) the pair with both arborescences on T. Proof: every chord-class indicator lies in span F_n, the uniform load J = Σ β_T 1_T with all β_T ≥ 1/(16(n−2)) > 0, and a perturbation argument. Hence in P6's test case (K_n, H ⊇ rotations, generic circulant C near uniform, where x = C is forced by T32) every optimum's logical load is covered by O(n) asymmetric pairs, which by T24 form an optimal packing with the same physical loads; the Θ(n²) alternative is ruled out there. (Numerical check n=4..14: all members are trees, span and positivity hold, η_n ≥ 0.07…0.0057.)

**T37. What colour refinement guarantees.** (a) Any bijection preserving links, capacities and initial colours preserves the colours of every refinement round. (b) Pair colours c_x(y) (colour of y after individualizing rank x, all ranks refined jointly) satisfy c_{τx}(τy)=c_x(y) for every automorphism τ, so symmetric ordered rank pairs have equal pair colours. (c) Run colour refinement on two copies of G with x_i (copy 1) and y_i (copy 2) individualized alike: every automorphism with σx_i=y_i maps each node to a node of the same colour; and if every colour occurs exactly once in each copy, matching equal colours IS an automorphism with σx_i=y_i. So one-sidedness of colour refinement can cost dead ends but never a wrong output.

**T38. Even sets of symmetries.** A list Σ of q automorphisms (each preserving every class of a link partition 𝒫) is *even on 𝒫* if for all e,f in one class o exactly q/|o| members map f to e. Spreading a tree's rate evenly over its images under an even list loads every link of o by exactly Ā_{o,T}/|o|, so every solution of the class-reduced LP of 𝒫 expands feasibly with the same value (SR and PS). A group is even on its own link classes. One arbitrary symmetry v0→u per rank u need not be even: on the n-ring, identity plus the reflections x→u−x expand the Hamiltonian path to n trees that all contain link {0,1}, delivering only C = ((n−1)/n)·OPT.

**T39. The classes must be those of the expanding group.** For groups A ≤ H: m_A ≥ m_H, both reduced LPs have optimum OPT, and expansion over A is feasible for RLP_A solutions, but can be infeasible for RLP_H solutions: on the k×k torus (k≥3) with H = all automorphisms (one link class) and A = translations (4 classes), the comb tree (all rows + one column) at rate OPT is RLP_H-optimal while its expansion over A loads row links by 2kC/(k+1) > C (delivers (k+1)/(2k)·OPT after scaling). So GK must use the link classes of the constructed group, not the coarser colour-refinement classes.

**T40. Extension lemma.** Let A be a group of automorphisms free on the ranks (only elements fixing all ranks fix a rank) and σ an automorphism with (N) σaσ⁻¹ agrees on the ranks with an element of A for every a∈A, (F) all cycles of σ on the rank classes of A have the same length k, (P) σ^k agrees on the ranks with an element of A. Then ⟨A,σ⟩ is free on the ranks, has k·|A_R| elements on the ranks (the products σ^j a, j<k), and its rank class of v0 is the union of the k classes σ^j(A v0).

**T41. The rules lose no abelian group, and reach every solvable one.** (a) If A* is regular and commutative on the ranks, A ≤ A*, and u is any rank outside A·v0, then the σ∈A* with σv0=u commutes with A (C), moves every rank x to a rank with pair colour c_x(σx)=c_{v0}(u) (D), moves every rank out of its A-class (F), and passes T40's test; so a successful branch exists at every stage for every target, with ≤ log₂ n generators. (b) If A* is regular and solvable on the ranks, there is a chain 1=A_0<…<A_t=A*_R, t ≤ log₂ n, A_i=⟨A_{i−1},σ_i⟩, each σ_i passing T40's test. Uses T37, T40.

**T42. Soundness of the group-finding procedure.** Whatever colour refinement does, every table the procedure of §"Finding the symmetry group from the topology" returns is a group A of automorphisms free on the ranks with |A_R| = Π k_i; if |A_R| = n it is regular on the ranks, and with H:=A and A's own link classes T7, T10, T27 apply and PS representatives expand without loss into ≤ m_A·n pairs (T30); if |A_R| < n everything holds with r_A = n/|A_R| rank classes and ≤ m_A·|A_R| pairs. Uses T37, T40. (Evidence: prototype found verified regular groups with no cross-generator dead end on rings, tori, hypercubes, single switch, leaf-spine, fat-trees k=4..16 with m_A=6, HyperX; non-commutative ones on cube-connected cycles and a 6-rank dragonfly; fat-tree k=16, n=1024: 1113 refinements, 25 s in pure Python.)

**T43. The group of a tiered network.** Definition (tiered, adopted 2026-11-23): a level-0 unit is a rank; a level-ℓ unit is k_ℓ copies of a level-(ℓ−1) unit plus a connector (new switches and links of any kind) such that (T1) shifting the copies and (T2) applying any automorphism from the unit's set in every copy at once extend to automorphisms; a tiered network is a level-L unit. Then (a) the group generated acts on the ranks as A = Z_{k_1}×…×Z_{k_L} by digit-wise addition without carry, commutative, regular on the ranks, every element induced by an automorphism; (b) level-j units = classes u+B_j with B_j = first j factors, and the level of (u, u+δ) is max{ℓ: δ_ℓ ≠ 0}; (c) digits read off in O(nL); (d) if additionally the odometer's lower part applied in one copy only extends at every level (fat-tree, leaf-spine, single switch; not rail-optimized, torus, hypercube), the odometer h is induced too and its powers (≅ Z_n) form a second regular group with the same units. Examples: single switch, leaf-spine, fat-tree, rail-optimized (incl. with spines), torus, hypercube, HyperX; not dragonfly with consecutive global links.

**T44. Rank-only reduced LP (PS).** A finite commutative group A, ranks identified with A (no symmetry assumed), offset off(u,v) = v−u, L_e(δ) = Σ_u p_e(u, u+δ), ν_δ(P) = number of flows of P with offset δ; LP_A = max Σμ_P s.t. (1/n)Σ_P μ_P Σ_δ ν_δ(P) L_e(δ) ≤ C_e. (a) Always sound: spreading each μ_P evenly over the shifts P+a loads e by exactly the row's left side, so feasibility is equivalent and OPT(LP_A) ≤ OPT. (b) If every shift is induced by an automorphism (tiered networks, T43), OPT(LP_A) = OPT. (c) Links with equal capacity and equal vector L_e have identical rows (load classes, m_A of them), unions of link classes of any group of automorphisms inducing shifts or fixing all ranks, so m_A ≤ m_H. No action on switches is needed. (Fat-tree: 3 load classes vs 6 link classes.) A = Z_n gives the powers of any n-cycle, e.g. the odometer.

**T45. Reversal for layer-uniform DAGs.** If in the hop-shortest DAG from u to v all nodes at the same distance from u have the same out-degree and the same in-degree within the DAG, every link between consecutive layers carries one over the number of links between those layers, and p_ē(v,u) = p_e(u,v) for every link e. Fails without the hypothesis (torus).

**T46. Tiered oracle: one spanning tree, found from subgroup sizes.** Property (R): C_ē = C_e and L_ē(δ) = L_e(−δ) (follows from T45's conclusion). Under (R), LP_A has the same optimum as LP_A^± (with M_e(δ) = (L_e(δ)+L_e(−δ))/2): μ feasible for LP_A^± iff (μ+μ^rev)/2 feasible for LP_A. Its pair cost is Σ W(off) with W even, so a minimum-cost pair is (T,T) for one MST T; sorting offset pairs ±δ_1, ±δ_2, … by W, some MST uses n/|S_{j−1}| − n/|S_j| links of offset ±δ_j, S_j = ⟨δ_1..δ_j⟩ (gcds when A = Z_n), ≤ log₂ n offsets; one oracle call costs O(mn + n log n). Without (R): one root, O(mn + n²) (T12). Uses T26, T27.

**T47. Runtime on tiered topologies.** Tiered network, m classes: GK on the class-reduced LP_h returns (1−ε)²·OPT in ≤ m⌈ε⁻¹(1+log_{1+ε} m)⌉ iterations of cost O(mn + n²), or O(mn + n log n) under (R); the expansion has ≤ n pairs per representative; the table costs O(n(N+|E|)) and the output O(n²) per representative. For m = O(1), |E|+N = O(n): O(n²/ε²) in general and O(n log n/ε²) + O(n²) under (R), excluding the computation of the classes (exact: all n² flows; or random fingerprints in O(n(N+|E|)); or from a switch extension). The final loads can always be computed exactly in O(n(N+|E|)) and the rates rescaled, so wrong classes or a non-symmetric h cost only rate, never feasibility. Uses T2, T9, T44, T46.

**T48. Single-row certificate; level-monotone bottlenecks.** Setting: A a commutative group of permutations of the ranks acting regularly, every element induced by an automorphism (the odometer's powers, or a digit-wise product Z_{k_1}×…×Z_{k_L}), with a subgroup chain 1=B_0<…<B_L=A; level-j units = classes B_j u; level of offset δ = min{j: δ∈B_j}; hierarchical tree = ν*_j = q_j(k_j−1) links of level j. For any spanning tree T*, let μ* = min_e C_e/c_e(T*,T*) with bottleneck e0. (a) If (T*,T*) has the least coefficient in row e0 among all pairs (checked by one oracle call with all price on e0), then OPT = μ*, the images a(T*,T*) at equal rates are optimal (≤ n distinct pairs), and max-min delivers exactly OPT. (b) If row e0 is level-monotone (L_{e0}(δ) depends only on the level and is nondecreasing), every hierarchical tree passes (a) on that row: if a hierarchical tree's bottleneck is level-monotone it is optimal and OPT = n·C_{e0}/(2Σ_j ν*_j ℓ_{e0}(j)). (c) If every row is level-monotone (the earlier T48), every hierarchical tree is optimal. Schedule in O(n²). Example (Remark): S servers of g ranks, NIC to a shared outside switch, clique or NVLink switch inside; star-in-server hierarchical tree is optimal iff C_nv ≥ S/(S−1)·C_net (clique) or ≥ S(g−1)/(S−1)·C_net (switch); below, OPT = n(C_net+(g−1)C_nv)/(2(n−1)) resp. n(C_net+C_nv)/(2(n−1)) by mixing with a tree with no in-server links. Uses T3, T44 (extended to commutative A, Remark), T46. (Evidence: exact on S=g=4 for both, and the certificate held on rail-optimized 4×4 and 2×3×4 with fast NVLink, where (R) fails.)

## In progress

**P1. Exact solution for m_H=2.** RLP_H with m_H=2 can be solved exactly with polynomially many oracle calls via concave 1-D maximization of f(η)=min_T η·Ā_{·,T} on {b·η=1}.

**P2. Desymmetrized tree count on the torus.** On the k×k torus (k≥3), some optimal packing uses O(1) trees. (At least 3 are necessary; symmetric optima need ≥ n/2 by T20.)

**P3. Sub-quadratic oracle beyond regular actions.** For non-regular (transitive or intransitive) rank symmetry, the component counts of T26 can be computed in o(n²) per oracle call. (Regular case settled by T27.)

**P4. Near-symmetric topologies.** After a few link failures in an H-symmetric topology, the symmetric solution can be repaired with loss bounded in terms of the number of affected arcs.

**P5. Choosing representatives for repacking.** Among optimal solutions of RLP_H there is always one whose logical load x decomposes exactly into O(m_H + number of used logical-link classes) trees (or else some symmetric topology forces Ω(n) for every choice). (Exact MILP over all 1296 spanning trees of a 6-rank single switch with H = rotations: the best rotation-symmetric logical load needs exactly 3 trees, vs 6 for the Hamiltonian-path representative and 2 when matching physical loads only.)

**P6. Few trees for the logical load under rank-transitive symmetry.** PS, H transitive on the ranks, m_H possibly large. For an RLP_H optimum μ, its logical load x (T23, rate per ordered rank pair) can be decomposed exactly, Σ w_i·1_{P_i} = x, into O(n) (or o(n²)) pairs P_i that need NOT be symmetric under H or anything else; by T24 any such decomposition is an optimal packing. (Weaker: for some optimum μ.) Not the question: the size of a symmetric realization (≥ n/2 by T20; T30's m_H·|H_R| bounds that). Test case: complete graph, rotations, generic near-uniform circulant capacities, where x = C is forced; bounds were ⌊n/2⌋ (T31, T32) vs ≈n²/2 (T30); now settled at Θ(n) by T36 (≤ 7n−10 pairs for every optimum), and T35 shows T32's dimension argument cannot exceed n−1 under rank-transitive symmetry of K_n. Still open: circulant loads far from uniform and direction-asymmetric loads under rotations alone; other rank-transitive H on K_n (the method needs O(n) trees whose span contains all d_H ≤ n−1 link-class indicators and whose cone has the uniform load in its relative interior); general networks with switches. Exact MILP on 6 ranks, 2 random circulant capacity vectors: best covers found use 8 trees vs L_x=15, solver lower bound 5, not solved to optimality in 400 s.

**P7. The best regular group.** Among groups regular on the ranks, find one minimizing m_A (or a group minimizing m_H·|H_R|). On the 4×4 HyperX with 4 hosts per switch the procedure returns a commutative group with m_A=8 (colour refinement sees 3 link colours); any group commutative on the switches has m_A ≥ 8 there; whether a non-commutative regular group does better is open.

**P8. No dead ends.** If a group regular and commutative on the ranks exists, every generator accepted under rules (C), (D), (F) extends to some group regular on the ranks, so the procedure never backtracks across generators and is polynomial. (T41 only gives existence of a good branch; no cross-generator dead end occurred on any commutative test case.) Same question for solvable groups with a suitable target order.

**P9. Recognizing tiered networks.** Given only the graph, decide whether it is tiered (T43's definition) and find the copies and digits in polynomial time. Hop distances do not suffice (rail-optimized: same-server and same-rail GPUs are both 2 hops apart, and the groupings cross). LP_A is sound for any identification (T44(a)) and claimed digits can be verified by colour refinement with all rank images individualized, so a heuristic recognizer suffices in practice. Also: conditions for a level-monotone bottleneck (T48(b)); deterministic load classes in O(n(N+|E|)).
