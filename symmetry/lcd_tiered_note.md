# How many trees LCD repacking uses on tiered networks (2026-12-02)

Question (Nameer): does LCD repacking achieve the optimal tree count on tiered topologies, or provably something away from it?

**Answer.** It depends on what LCD is compared with. Let x be the logical load of the symmetric optimum that LCD repacks.

1. **Against other covers of x** (same link loads, any rates): optimal for even n when the symmetric optimum is the class of the hierarchical tree with a star in every unit (in T48's setting every hierarchical tree is optimal, so this is a choice). LCD then uses n/2 pairs and no cover of x uses fewer. For odd n it uses n, at most twice the fewest. Under the digit shifts no class does better than n/2, and a badly chosen hierarchical tree (a path in every unit) costs n (§1).
2. **Against optimal packings with equal rates** (what max-min delivers, T54(e)): LCD is the fewest on single switches, full-bisection leaf–spine and fat-trees, rings and tori, where saturated links force a multiple of LCD's count (§2, §3). Not always: S GPU servers behind one switch with the NICs binding need only n/gcd(n, 2(S−1)) equal-rate pairs, up to S−1 times fewer than LCD (3 instead of 6 for 3 servers of 4 GPUs, 5 instead of 20 for 5 servers of 8) (§4).
3. **Against all optimal packings** (any rates): no constant factor. On a single switch and on every full-bisection leaf–spine and fat-tree with n even, 2 pairs are optimal (T21's path and double star survive spraying), so LCD uses n/4 times the fewest: 8 vs 2 on the 4-ary fat-tree, 4096 vs 2 on the 32-ary one (§3). On the GPU servers LCD is within a factor S−1 (§4). In general the gap is at most a factor n on every tiered network: averaging an optimal packing with the fewest pairs over the digit shifts gives a symmetric optimum with at most that many classes, and LCD covers each class with at most n pairs (Proposition 1(d)). It is at most n − 1 pairs *more* only when a single class is optimal (T48's case); on full-bisection networks the difference is n/2 − 2.

So the n/2 is the price of keeping the symmetric optimum's logical load, not of LCD's construction: every cover of that load needs it.

**Scope.** Propositions 1(b), 3 and 4 are about a single-class optimum under the digit shifts, which is T48's case (a hierarchical tree's class is optimal). Not every tiered network has one. T51's network (cliques on the cosets of pZ_n joined by weak links; tiered with digits (n/p, p); for p = 2 two halves joined by weak links) needs ≥ n²/(2p) pairs in every optimal packing (T51(b)), so no class of ≤ n pairs is optimal and the symmetric optimum under the digit shifts has many classes. There LCD does well with the coset-preserving permutations H': the optimum is one H'-class, and LCD uses n²/4 pairs for even n, exactly the fewest, and n²/p, twice the bound, for odd n (T55(d)). Under the digit shifts alone LCD's count depends on which symmetric optimum it repacks; Proposition 1(d) bounds the best one.

**Setting.** PS (hop-count local equal next-hop spraying), pairs P = (in-arborescence, out-arborescence) with a common root, symmetric pairs (T,T) as in T48. Tiered network with digits k_1..k_L (T43), n_j = k_1⋯k_j (size of a level-j unit), n = n_L, A = the digit shifts (regular and commutative; the odometer behaves the same). LCD repacks a single-class optimum P* (T48) into D_{P*} equal-rate pairs (T54, T56(c)). Three counts to compare with:
- τ(x): fewest pairs in an exact cover of x, any rates (as in `tree_count_levels_note.md`);
- N_eq: fewest pairs in an optimal packing whose pairs all have the same rate;
- N_any: fewest pairs in any optimal packing.

LCD's pairs are an equal-rate exact cover of x, and every exact cover is optimal (T24), so D_{P*} ≥ τ(x) ≥ N_any and D_{P*} ≥ N_eq ≥ N_any.

## 1. LCD's count under a regular group

**Proposition 1.** (a) For every pair P, D_P = n/gcd(n, g_P), where g_P is the gcd of the numbers ν_δ(P) of arcs of P with offset δ. Hence n/gcd(n,2) divides D_P and D_P divides n: D_P ∈ {n/2, n} for even n, and D_P = n for odd n.
(b) Let T★ be the hierarchical tree with a star in every unit: inside every level-j unit, the root of sub-unit t (all digits below j equal to 0, digit j equal to t) is joined to the root of sub-unit 0, for t = 1..k_j−1. Then D_{(T★,T★)} = n/gcd(n,2), and every exact cover of its class load, with any rates, has ≥ n/2 pairs. So for even n LCD from T★ uses exactly τ(x) = n/2 pairs, and for odd n it uses n ≤ 2τ(x).
(c) The representative matters: with a path in every unit (root of sub-unit t−1 joined to root of sub-unit t) D = n on digits (4,4), (2,2,4), (4,2,4), (8,4), (4,3), (8,5), (2,2,6); on the 4-ary fat-tree that is 16 pairs instead of 8.
(d) On every network with a regular group A of automorphisms (every tiered network with its digit shifts), some symmetric optimum is repacked by LCD into ≤ n·N_any pairs. If the symmetric optimum is a single class, LCD uses ≤ n pairs, so ≤ N_any + n − 1; in general it uses ≤ n pairs per class.

*Proof.* (a) A is regular, so the class of an arc (u, u+δ) is C_δ = {(v, v+δ)}, of size n, and y_δ = ν_δ/n. The least common denominator is lcm_δ n/gcd(n, ν_δ) = n/gcd(n, g_P). The ν_δ add up to the 2(n−1) arcs of P, so g_P divides 2(n−1), and gcd(n, g_P) divides gcd(n, 2(n−1)) = gcd(n, 2).
(b) In each of the n/n_j level-j units, the arcs of offset t·e_j are root_0 → root_t and root_{k_j−t} → root_0, two per unit (for t = k_j/2 they are the two arcs of one link). So ν_δ = 2n/n_j for every offset T★ uses, and g = 2 because the top level has a single unit. For the lower bound use the bottleneck bound ((A) in `tree_count_levels_note.md`; T55(d)): every exact cover has ≥ W/β pairs, where W = 1 is the value and β is the largest m such that the links carrying ≥ m in some direction connect all ranks. The loads are 2/n_j ≥ 2/n, and every connected spanning set of links has a link between two level-(L−1) units, where every load is 2/n. So β = 2/n.
(c) Computed (section 1 of the script).
(d) Take an optimal packing with N_any pairs. Its A-average is optimal (T6) and its classes are the A-classes of those pairs, so there are ≤ N_any of them. LCD covers the class of P with D_P equal-rate pairs when that suffices, and always with D^±_P (T56(b)); both divide |A·P| ≤ n. ∎

(a)'s bounds also hold for routed trees in the SR model: under a rank-transitive group every rank has class degree 2(n−1)/n, so l·2(n−1)/n must be an integer for every equal-rate cover by l trees, and D_T divides |A·T| ≤ n (T54(c)).

## 2. Equal rates: a floor from saturated links

**Lemma 2.** Let e be a link that every optimal packing saturates, and suppose every flow of an optimal packing crosses e wholly or not at all (p_e ∈ {0,1}, e.g. the link from a rank to its switch or NIC). Then the number of pairs of every equal-rate optimal packing is a multiple of den(C_e/OPT), the denominator of C_e/OPT in lowest terms. In particular den(C_e/OPT) divides D_{P*} for every single-class optimum P*.

*Proof.* N pairs at rate OPT/N put (OPT/N)·κ on e, where κ, the number of their flows crossing e, is an integer. Saturation gives κ = N·C_e/OPT. LCD's cover is such a packing. ∎

**When every optimum saturates a link.** In T48's setting with the certificate on row e0, the A-average of an optimal packing is optimal (T6); its load on e0 is the average of the loads on the links of A·e0, and by the certificate it is ≥ C_{e0}. So every optimal packing puts exactly C_{e0} on every link of A·e0. With T48(b)'s closed form, C_{e0}/OPT = 2M/n with M = Σ_j ν*_j ℓ_{e0}(j). If e0 carries whole flows, every equal-rate optimum therefore has a multiple of n/gcd(n, 2M) pairs, and if T★'s class is optimal (T48(b), (c)), LCD from T★ (n/gcd(n,2) pairs) is the fewest whenever gcd(n, 2M) = gcd(n, 2), that is, whenever M is coprime to n/2 (n even) or to n (n odd).

**Examples where LCD meets the floor.**
- Host links of a single switch or a full-bisection network: M = n−1, always coprime (§3).
- Ring: OPT = nC/(n−1) (T16); optimal pairs use only neighbouring ranks (any longer flow exceeds the total capacity), so every link is saturated by whole flows; den(C/OPT) = n, which is LCD's count for the Hamiltonian-path class (T25(c)). With trees or symmetric pairs N_any = n as well: each tree misses exactly one link, and every link must be missed with weight OPT − C > 0.
- k×k torus: OPT = 2nC/(n−1) (T16), again neighbouring ranks only, and den((n−1)/(2n)) = n for odd k and 2n for even k. LCD gives n for odd k (one class with as many links in each dimension) and 2n for even k (two classes at equal weight under the translations, or one class under the full group, T55(d)).

## 3. Full-bisection networks: two pairs suffice, LCD needs n/2

**Proposition 3.** PS with hop-count spraying on (i) a single switch, (ii) a leaf–spine with h hosts per leaf, s spines and s·C_up ≥ h·C_h, or (iii) a k-ary fat-tree with C_ea, C_ac ≥ C_h. Then:
(a) a packing is feasible iff every host link carries ≤ C_h in each direction. So OPT = nC_h/(2(n−1)) (T17), and the optimal packings are exactly those of a single switch with n ranks;
(b) every optimal packing saturates every host link, so every equal-rate optimum has a multiple of n/gcd(n,2) pairs, and LCD from T★ (or from any pair whose arc counts ν_δ are all even, Proposition 1(a)) is the fewest;
(c) for even n ≥ 4, N_any = 2: T21's Hamiltonian path at rate (n−2)C_h/(2(n−1)) plus the double star on its two ends at rate C_h/(n−1), as symmetric pairs. One pair is never enough, since every rank would have to send 2(n−1)/n arcs. So LCD/N_any = n/4. For odd n two pairs are never enough either (T21's degree equations force n even).

*Proof.* (a) Spraying splits every flow equally over the next hops on shortest paths. Leaf–spine: a leaf sends 1/s of everything leaving it over each spine, at most h·C_h/s ≤ C_up, and a spine delivers 1/s of everything entering a leaf, with the same bound. Fat-tree (k/2 hosts per edge switch, k/2 aggregation switches per pod, (k/2)² core switches): an edge switch sends 2/k of everything leaving it up each up-link, at most (2/k)(k/2)C_h = C_h; an aggregation switch carries 2/k of everything leaving its pod and sends a further 2/k of that to each of its core switches, at most (4/k²)(k²/4)C_h = C_h. Downwards, a core switch carries 4/k² of everything entering a pod from outside, and an aggregation switch hands an edge switch 2/k of everything entering that edge switch, both at most C_h. With C_ea, C_ac ≥ C_h every switch link is within capacity. The value: every flow leaves its source over the source's host link, so 2(n−1)·OPT ≤ nC_h, and T★'s class attains it by (a).
(b) Every optimum meets that bound with equality, so every host link is saturated, by whole flows; C_h/OPT = 2(n−1)/n has denominator n/gcd(n,2); apply Lemma 2.
(c) T21 and (a). For odd n: every rank sends at least one arc in every pair, and two pairs with weights a + b = 1 must give every rank a·out_1 + b·out_2 = 2(n−1)/n, so at every rank one of out_1, out_2 is 1 and the other is ≥ 2; since each pair sends 2(n−1) arcs in total, the other is 2 at the ranks of one kind and n/2 at the rest, which needs n even. ∎

Checked numerically with exact arithmetic, 6 rank orders each: single switch n = 6, 10; leaf–spine 4 leaves × 4 hosts with 4 spines, and 3 × 4 with 2 spines of capacity 2; fat-tree k = 4 (n = 16) and k = 6 (n = 54). T21's two pairs reach n/(2(n−1)) with every host link saturated and no link over capacity.

## 4. GPU servers: LCD can be S−1 times too many even with equal rates

Setting of T48's Remark: S ≥ 2 servers of g GPUs, an NVLink switch in every server (capacity C_nv per GPU link), and every GPU linked through its own NIC node to one outside switch (capacity C_net on both links; the NIC hop keeps traffic inside a server on NVLink). Digits (g, S), n = gS.

**Proposition 4.** If C_nv ≥ n·C_net/(S−1), then OPT = n·C_net/(2(S−1)) and:
(a) every equal-rate optimum has a multiple of N* = n/gcd(n, 2(S−1)) pairs, and N* equal-rate pairs are optimal, so N_eq = N*;
(b) N_any ≥ ⌈n/(2(S−1))⌉, with equality when 2(S−1) divides n (then N_any = N_eq = N*);
(c) LCD from T★ (a star in every server plus a star of servers, optimal by T48's Remark) uses n/gcd(n,2) pairs. That is N_eq iff gcd(n, 2(S−1)) = gcd(n, 2); otherwise it is gcd(n, 2(S−1))/gcd(n, 2) times N_eq, up to S−1. Always LCD ≤ (S−1)·N_any for even n (≤ 2(S−1)·N_any for odd n), with equality when 2(S−1) divides n.

Examples (checked with exact arithmetic): S = 3, g = 4: N_eq = N_any = 3, LCD 6; S = 3, g = 8: 6 vs 12; S = 4, g = 6: 4 vs 12; S = 5, g = 8: 5 vs 20; S = 4, g = 4: N_eq = 8 = LCD (N_any between 3 and 8); S = 2, g = 4: 4 = 4.

*Proof.* Each arborescence crosses between servers ≥ S−1 times, and each crossing arc leaves its source GPU over that GPU's NIC link, so 2(S−1)·OPT ≤ n·C_net. T★'s class attains this (T48's Remark needs only C_nv ≥ S(g−1)C_net/(S−1), which is less than n·C_net/(S−1)). So every optimum saturates every NIC link, and every pair has exactly 2(S−1) crossing arcs.
(a) Lemma 2 with C_net/OPT = 2(S−1)/n gives the multiple. Construction for N = N*: c = 2N(S−1)/n is an integer, and S divides 2N because gcd(S, S−1) = 1. Take N spanning trees of K_S (on the servers) in which every server has total degree 2N(S−1)/S = g·c: if S divides N, N/S rounds of the S stars; otherwise S is even and N/(S/2) is odd, and N/(S/2) rounds of the S/2 zigzag Hamiltonian paths that decompose K_S (every server is an end of exactly one of them, so it has degree S−1 per round). Realize every server-level link by a link between two GPUs, handing out each server's g·c link ends so that every GPU gets exactly c (a GPU may serve two links of one tree), and give every tree a Hamiltonian path inside every server. These are spanning trees. At rate OPT/N each, every NIC link carries c·OPT/N = C_net in each direction, and every NVLink link at most 2·OPT = n·C_net/(S−1) ≤ C_nv, because inside a server every rank has degree ≤ 2.
(b) Each pair loads at most 2(S−1) of the n NIC links, and every one of them must carry load.
(c) Proposition 1(b), and n/2 = (S−1)·n/(2(S−1)). ∎

The condition on C_nv is only used to fit the in-server paths. Between T48's threshold and it, N_eq may be larger than N*; I did not check.

## 5. Summary

| network (PS) | LCD (best symmetric optimum) | fewest, equal rates | fewest, any rates |
|---|---|---|---|
| single switch, full-bisection leaf–spine or fat-tree, n even | n/2 | n/2 | 2 |
| same, n odd | n | n | ≥ 3 |
| ring | n | n | n (trees or symmetric pairs) |
| k×k torus | n (k odd), 2n (k even) | the same | open, ≥ 3 (P2) |
| S servers × g GPUs, NICs binding, n even | n/2 | n/gcd(n, 2(S−1)) | ≥ ⌈n/(2(S−1))⌉, equal to it when 2(S−1) \| n |
| two cliques of n/2 joined by weak links (T51, p = 2), n even | n²/4 (one class under H'; many under the digit shifts) | n²/4 | n²/4 |

Open: the any-rate count on tori (P2), on rail-optimized networks, and on the GPU servers when 2(S−1) does not divide n; whether 3 pairs suffice on a single switch with n odd.

## 6. Evidence (`code/lcd_tiered.py`, results `code/lcd_tiered_results.txt`)

Exact arithmetic. Section 1: D_P and 1/β of T★ on 19 digit tuples (always n/gcd(n,2) and n/2), the path-in-every-unit tree for contrast, and 300 random pairs on each of 7 digit tuples (D_P always n/2 or n). Section 2: §3's networks. Section 3: §4's construction for (S, g) = (3,4), (4,4), (3,8), (5,8), (2,4), (4,6) with C_nv = n·C_net/(S−1): every NIC link exactly saturated, nothing over capacity.

Not added to truths.md. If useful, it would be T59 (Lemma 2 and Propositions 1, 3, 4).

Correction (2026-12-02, after Nameer's question): an earlier version said LCD never uses more than n pairs on tiered networks and so is at most n − 1 pairs above the fewest. That needs a single-class optimum; T51's network is tiered and has none. The bound that holds on every tiered network is the factor n of Proposition 1(d).
