---
abstract: |
  We study how a group $H$ of automorphisms of the physical network can be exploited by DualColl, the Garg–Könemann (GK) fractional tree-packing algorithm for bandwidth-bound AllReduce. Let $m_H$ be the number of classes of symmetric links (directed physical edges) and $r_H$ the number of classes of symmetric ranks. (i) *Runtime.* The tree-packing LP has the same optimum as a class-reduced LP with only $m_H$ constraints, whose minimum-cost column is found by DualColl’s unchanged oracle under class-tied prices (Theorems <a href="#thm:reduced" data-reference-type="ref" data-reference="thm:reduced">[thm:reduced]</a>, <a href="#thm:reduced-oracle" data-reference-type="ref" data-reference="thm:reduced-oracle">[thm:reduced-oracle]</a>). Running GK on it keeps the $(1-\epsilon)^2$ guarantee with $m_H\lceil\epsilon^{-1}(1+\log_{1+\epsilon}m_H)\rceil$ iterations instead of $O(|E|\log|E|/\epsilon^2)$, and each oracle call needs only $r_H$ shortest-path (or packet-spraying DP) sweeps instead of $n$ (Theorems <a href="#thm:sym-gk" data-reference-type="ref" data-reference="thm:sym-gk">[thm:sym-gk]</a>–<a href="#thm:runtime" data-reference-type="ref" data-reference="thm:runtime">[thm:runtime]</a>). (ii) *Accuracy.* When one tree simultaneously minimizes its load on every link class, the optimum has a closed form and is attained by a single tree class (Theorem <a href="#thm:simul" data-reference-type="ref" data-reference="thm:simul">[thm:simul]</a>); this gives exact optima for arc-transitive networks (rings, tori, hypercubes) and for $k$-ary fat-trees with arbitrary per-tier capacities (Corollaries <a href="#cor:arc-transitive" data-reference-type="ref" data-reference="cor:arc-transitive">[cor:arc-transitive]</a>, <a href="#cor:fattree" data-reference-type="ref" data-reference="cor:fattree">[cor:fattree]</a>). In that case instantiating the class once under tree-coupled max-min fairness delivers exactly $\mathrm{OPT}$, with no duplication and no $\epsilon$ loss (Theorem <a href="#thm:mmf-exact" data-reference-type="ref" data-reference="thm:mmf-exact">[thm:mmf-exact]</a>). (iii) *Tree count.* The reduced optimum needs at most $m_H$ representative trees, and any GK output can be sparsified to that many without loss (Theorem <a href="#thm:sparsify" data-reference-type="ref" data-reference="thm:sparsify">[thm:sparsify]</a>); the duplication bound sharpens from $1+(k-1)/(yk)$ to $1+(r-1)/(yr)$ with $r$ the number of tree classes (Theorem <a href="#thm:sym-dup" data-reference-type="ref" data-reference="thm:sym-dup">[thm:sym-dup]</a>). Conversely, symmetrization can *hurt* the expanded tree count: if $H$ is transitive on ranks, every $H$-invariant packing uses at least $n/2$ trees (Theorem <a href="#thm:tree-lb" data-reference-type="ref" data-reference="thm:tree-lb">[thm:tree-lb]</a>), while on a single-switch star two trees are optimal (Proposition <a href="#prop:star2" data-reference-type="ref" data-reference="prop:star2">[prop:star2]</a>). Grouping logical links into classes as well, a tree’s column depends only on how many logical links it uses from each class (Lemma <a href="#lem:counts" data-reference-type="ref" data-reference="lem:counts">[lem:counts]</a>), and the symmetric solution can be repacked exactly, with identical physical loads, into at most $L_x$ trees ($L_x$ = number of logical links carrying load), a bound independent of $|H|$ (Theorem <a href="#thm:repack" data-reference-type="ref" data-reference="thm:repack">[thm:repack]</a>); exact repacking can still need $\Omega(n)$ trees (Proposition <a href="#prop:repack-lb" data-reference-type="ref" data-reference="prop:repack-lb">[prop:repack-lb]</a>). For the complete graph with circulant capacities near uniform, where symmetric realizations need $\approx n^2/2$ pairs, an explicit asymmetric family of at most $7n-10$ trees covers the logical load of every optimum exactly (Theorem <a href="#thm:circ-cover" data-reference-type="ref" data-reference="thm:circ-cover">[thm:circ-cover]</a>). Far from uniform the answer depends on $n$: for prime $n$ every circulant load is covered by at most $2n-3$ pairs (Theorem <a href="#thm:coprime-cover" data-reference-type="ref" data-reference="thm:coprime-cover">[thm:coprime-cover]</a>), while for composite $n$ a tight cut between the cosets of a subgroup forces every optimal packing to use at least $n^2/(2p)$ pairs, $p$ the smallest prime factor of $n$, so $\Theta(n^2)$ for even $n$, even with only two link classes (Theorem <a href="#thm:coset-lb" data-reference-type="ref" data-reference="thm:coset-lb">[thm:coset-lb]</a>). Covering one tree class at a time by trees of equal rate, the fewest trees is the least common denominator $D_T$ of the class’s fractions $\nu_c(T)/|c|$: it is always attained, by one spanning-tree packing that needs only the logical-link classes, it divides the size of the class, and it is the number of copies with which tree-coupled max-min fairness delivers a single-class optimum exactly (LCD repacking, Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">[thm:lcd]</a>); on the coset network with $n$ even it gives exactly $n^2/4$ trees, so the bound above is attained (Remark <a href="#rem:lcd-examples" data-reference-type="ref" data-reference="rem:lcd-examples">[rem:lcd-examples]</a>). Under packet spraying the analogous denominator $D_P$ of a pair class is necessary but not always enough, even when the symmetries act regularly on the ranks: a pair class on $6$ ranks has $D_P=1$ yet needs an even number of pairs, under $A_4$ acting regularly on $12$ ranks a pair class has $D_P=6$ yet needs $12$ pairs, and deciding whether a load splits into pairs is NP-hard (Propositions <a href="#prop:pair-split" data-reference-type="ref" data-reference="prop:pair-split">[prop:pair-split]</a> and <a href="#prop:regular-gap" data-reference-type="ref" data-reference="prop:regular-gap">[prop:regular-gap]</a>). We also correct the constant in DualColl’s displayed GK iteration count (Lemma <a href="#lem:gk-iter" data-reference-type="ref" data-reference="lem:gk-iter">[lem:gk-iter]</a>). (iv) *Finding the group.* When only the topology is given, Section <a href="#sec:find" data-reference-type="ref" data-reference="sec:find">[sec:find]</a> constructs a group of automorphisms acting regularly on the ranks by individualization and colour refinement, growing it one generator at a time under rules that keep the generators coherent (Lemma <a href="#lem:extend" data-reference-type="ref" data-reference="lem:extend">[lem:extend]</a>, Theorems <a href="#thm:reach" data-reference-type="ref" data-reference="thm:reach">[thm:reach]</a>, <a href="#thm:find-sound" data-reference-type="ref" data-reference="thm:find-sound">[thm:find-sound]</a>); the output is always a valid group, and the expansion needs exactly such a group or another even set of symmetries (Propositions <a href="#prop:even-set" data-reference-type="ref" data-reference="prop:even-set">[prop:even-set]</a>, <a href="#prop:classes-match" data-reference-type="ref" data-reference="prop:classes-match">[prop:classes-match]</a>). (v) *Tiered topologies.* For networks built recursively from identical copies of a unit, joined by a connector that is symmetric under shifting the copies and under applying the unit’s own symmetries to all copies at once (fat-trees, leaf–spine and rail-optimized networks, tori, hypercubes, HyperX), a commutative group acting regularly on the ranks is written down directly (Lemma <a href="#lem:tiered-group" data-reference-type="ref" data-reference="lem:tiered-group">[lem:tiered-group]</a>), and under packet spraying the link classes are defined from the ranks alone (Theorem <a href="#thm:rank-only" data-reference-type="ref" data-reference="thm:rank-only">[thm:rank-only]</a>). The oracle becomes one spanning tree found from subgroup sizes (Theorem <a href="#thm:tiered-oracle" data-reference-type="ref" data-reference="thm:tiered-oracle">[thm:tiered-oracle]</a>); when the bottleneck link’s load grows with the level, or more generally passes a one-oracle-call certificate, the optimum has a closed form attained exactly by $n$ pairs, written down in $O(n^2)$ time (Theorem <a href="#thm:tiered-closed" data-reference-type="ref" data-reference="thm:tiered-closed">[thm:tiered-closed]</a>). (vi) *Several AllReduce sets.* When several AllReduce collectives run at once on rank sets that the symmetries map onto each other (for example one per rail), averaging over the symmetries makes any packing fair without changing its total. So the slowest set gets exactly the optimal total divided by the number $K$ of sets, and one symmetric optimum maximizes the total, the slowest set and every concave symmetric objective (Theorem <a href="#thm:multi-obj" data-reference-type="ref" data-reference="thm:multi-obj">[thm:multi-obj]</a>). The class-reduced LP needs routed trees on one set only, with the same $m_H$ rows and DualColl’s unchanged oracle; each representative stands for trees on every set (Theorem <a href="#thm:multi-rlp" data-reference-type="ref" data-reference="thm:multi-rlp">[thm:multi-rlp]</a>). LCD repacking carries over by giving every set an equal part of each class: $KD^1_T$ trees, the images on the $K$ sets of $D^1_T$ trees on one set, where $D^1_T$ is the LCD number under the symmetries that map that set to itself (Theorem <a href="#thm:multi-lcd" data-reference-type="ref" data-reference="thm:multi-lcd">[thm:multi-lcd]</a>).
author:
- Working draft
title: |
  Symmetric DualColl: exploiting topology automorphisms  
  in fractional tree packing for AllReduce
---

# Model and notation

We follow the DualColl paper (henceforth \[DC\]) exactly. The physical network is a directed graph $G=(V\cup S,E)$ with ranks $V$, switches $S$, capacities $C_e>0$, and full-duplex links with $C_e=C_{\bar e}$. The participating ranks are $R\subseteq V$, $n=|R|\ge 2$, $N=|V\cup S|$. A *routed tree* $T$ is a logical spanning tree on $R$ together with, for every logical edge $\{u,v\}$, an admissible directed path $P_{u,v}$ and an admissible directed path $P_{v,u}$. $A_{e,T}$ is the number of these $2(n-1)$ paths that traverse $e$ (with multiplicity), $\mathcal S$ is the set of all routed trees, and $$\label{eq:lp}
\mathrm{OPT}=\max\Bigl\{\textstyle\sum_{T}\lambda_T:\ \sum_T A_{e,T}\lambda_T\le C_e\ \forall e\in E,\ \lambda\ge 0\Bigr\}.$$ Unless stated otherwise we are in \[DC\]’s scheduler-routed (SR) model with route separability. In the packet-sprayed (PS) model of \[DC, §4\], columns are pairs $P=(R_{\mathrm{in}},D_{\mathrm{out}})$ of an in- and an out-arborescence sharing a root, with $A_{e,P}=\sum_{F}p_e(F)$ over the flows of both phases, and $p_e(F)$ given by local equal next-hop spraying on hop-count shortest-path DAGs.

<div id="def:aut" class="definition">

**Definition 1** (Automorphisms, classes). An *automorphism* is a bijection $\sigma$ of $V\cup S$ with $\sigma(R)=R$, $(u,v)\in E\iff(\sigma u,\sigma v)\in E$, and $C_{\sigma e}=C_e$, where $\sigma(u,v)=(\sigma u,\sigma v)$. Fix a group $H$ of automorphisms, given by $g$ generators. $\mathcal O_H=E/H$ is the set of link classes, $m_H=|\mathcal O_H|$, $o(e)$ the class of $e$, and $C_o$ the common capacity on $o$. $r_H=|R/H|$. $H$ acts on paths and routed trees in the obvious way: $\sigma T$ has logical edges $\{\sigma u,\sigma v\}$ and paths $\sigma P_{u,v}$.

*Terminology.* Two objects (links, ranks, trees, logical links) are *symmetric* if some $\sigma\in H$ maps one to the other. A *class* is a maximal set of mutually symmetric objects (in group theory: an $H$-orbit). So a *link class* is a set of symmetric links, a *tree class* a set of symmetric trees ($H\cdot T$), a *rank class* a set of symmetric ranks. A *representative* is one chosen member of a class. “Orbit–stabilizer” below is the standard counting fact $|H\cdot x|\cdot|\{h:hx=x\}|=|H|$.

</div>

<div id="ass:adm" class="assumption">

**Assumption 1** (Invariant admissibility). If $P$ is an admissible $u\to v$ path then $\sigma P$ is an admissible $\sigma u\to\sigma v$ path, for every $\sigma\in H$. This holds when all directed paths are admissible, and when admissible means hop-shortest.

</div>

# Baseline results used from \[DC\]

We use, without re-proving, the following results of \[DC\] (truths T1–T4): the oracle theorem (projection + MST returns a minimum-cost routed tree; in PS, per-root in/out arborescences return a minimum-cost pair), the $(1-\epsilon)^2$ GK guarantee (which \[DC\] imports from Garg and Könemann, SIAM J. Comput. 2007), the max-min lower bound lemma (if a feasible allocation gives every instantiated copy rate $\ge X$, then tree-coupled max-min fairness gives every copy $\ge X$), and the tree-duplication theorem (ratio $\le 1+(k-1)/(yk)$).

# Invariance and the class-reduced LP

<div id="lem:invariance" class="lemma">

**Lemma 1** (T5. Invariance). *Under Assumption <a href="#ass:adm" data-reference-type="ref" data-reference="ass:adm">1</a>, for all $\sigma\in H$, $T\in\mathcal S$, $e\in E$: $\sigma T\in\mathcal S$ and $A_{\sigma e,\sigma T}=A_{e,T}$. In the PS model, $p_{\sigma e}(\sigma F)=p_e(F)$ for every flow $F$, hence $A_{\sigma e,\sigma P}=A_{e,P}$ for every pair $P$.*

</div>

<div class="proof">

*Proof.* SR: $\sigma T$ is a spanning tree on $\sigma(R)=R$ with admissible paths, and $\sigma$ maps the $2(n-1)$ paths of $T$ bijectively to those of $\sigma T$, mapping traversals of $e$ to traversals of $\sigma e$. PS: $\sigma$ preserves hop distances, so $\sigma\Gamma_v(c)=\Gamma_{\sigma v}(\sigma c)$ and $|\Gamma_v(c)|=|\Gamma_{\sigma v}(\sigma c)|$. The mass propagation of \[DC, §4.1\] for $F=(u,v)$ and for $\sigma F$ then satisfies $\phi_{\sigma F}(\sigma c)=\phi_F(c)$ by induction along the topological order, hence $p_{\sigma e}(\sigma F)=p_e(F)$. ◻

</div>

<div id="cor:sym-opt" class="corollary">

**Corollary 2** (T6. Symmetric optimum). *If $\lambda$ is optimal for <a href="#eq:lp" data-reference-type="eqref" data-reference="eq:lp">[eq:lp]</a> then so is $\bar\lambda=\frac1{|H|}\sum_{h\in H}h\lambda$, where $(h\lambda)_{hT}=\lambda_T$; $\bar\lambda$ is $H$-invariant.*

</div>

<div class="proof">

*Proof.* By Lemma <a href="#lem:invariance" data-reference-type="ref" data-reference="lem:invariance">1</a>, $h\lambda$ is feasible with the same value; the feasible set is convex. ◻

</div>

<div id="def:rlp" class="definition">

**Definition 2** (Class-reduced LP). For $o\in\mathcal O_H$ let $\bar A_{o,T}=\sum_{e\in o}A_{e,T}$ and $b_o=|o|\,C_o$. The class-reduced LP is $$\mathrm{RLP}_H:\quad \max\Bigl\{\textstyle\sum_T\mu_T:\ \sum_T\bar A_{o,T}\mu_T\le b_o\ \forall o\in\mathcal O_H,\ \mu\ge0\Bigr\}.$$ The *expansion* of $\mu$ is $\Phi(\mu)=\sum_T\mu_T\cdot\frac1{|H|}\sum_{h\in H}\delta_{hT}$.

</div>

<div id="lem:even" class="lemma">

**Lemma 3** (T29. Symmetric trees load symmetric links evenly). *Let $T$ be a routed tree and let $\Phi(\delta_T)=\frac1{|H|}\sum_{h\in H}\delta_{hT}$ spread one unit of rate evenly over the class of trees symmetric to $T$. Then for every link class $o$ and every link $e\in o$, the load of $\Phi(\delta_T)$ on $e$ is $\bar A_{o,T}/|o|$: the same on all links of the class. A single tree need not load its class evenly; only the evenly weighted class of symmetric trees does.*

</div>

<div class="proof">

*Proof.* *Step 1 (move the link instead of the tree).* Applying $h^{-1}$ to both tree and link gives $A_{e,hT}=A_{h^{-1}e,T}$ (Lemma <a href="#lem:invariance" data-reference-type="ref" data-reference="lem:invariance">1</a>). So the load on $e$ is $\frac1{|H|}\sum_hA_{e,hT}=\frac1{|H|}\sum_hA_{h^{-1}e,T}$: instead of averaging many trees on one link, we average one tree over many links.

*Step 2 (each symmetric link is visited equally often).* As $h$ runs over $H$, $h^{-1}e$ lands only in $o$, and every $e'\in o$ is reached. Fix $h_0$ with $h_0^{-1}e=e'$. Then $h^{-1}e=e'=h_0^{-1}e$ iff $h_0h^{-1}$ fixes $e$, i.e. iff $h=sh_0$ with $s\in\mathrm{Stab}_H(e)$ (the symmetries fixing $e$). So every $e'\in o$ is reached by exactly $|\mathrm{Stab}_H(e)|$ symmetries, and counting all of $H$ gives $|H|=|o|\cdot|\mathrm{Stab}_H(e)|$ (this is the orbit–stabilizer count).

*Step 3.* Hence the load on $e$ is $\frac{|\mathrm{Stab}_H(e)|}{|H|}\sum_{e'\in o}A_{e',T}=\frac1{|o|}\sum_{e'\in o}A_{e',T}=\bar A_{o,T}/|o|$. ◻

</div>

<div class="remark">

**Remark 1** (Example). Ring of $n=4$ ranks, $H$ = its 8 rotations and reflections, so all 8 directed links form one class. The path $T=0\text{--}1\text{--}2\text{--}3$ loads 6 links by 1 and the two links between 3 and 0 by 0, so $\bar A_{o,T}=6$. Its class consists of the 4 paths obtained by deleting one ring link. Giving each rate $\mu/4$, every directed link is missed by exactly one path and gets $\frac34\mu=\frac68\mu=\bar A_{o,T}\mu/|o|$. The class constraint $6\mu\le 8C$ is therefore exactly the per-link constraint $\frac34\mu\le C$, giving $\mu\le\frac43C=\frac{nC}{n-1}$.

</div>

<div id="thm:reduced" class="theorem">

**Theorem 4** (T7. Class reduction is exact). *$\mathrm{OPT}(\mathrm{RLP}_H)=\mathrm{OPT}$. More precisely: every feasible $\lambda$ of <a href="#eq:lp" data-reference-type="eqref" data-reference="eq:lp">[eq:lp]</a> is feasible for $\mathrm{RLP}_H$; and for every feasible $\mu$ of $\mathrm{RLP}_H$, $\Phi(\mu)$ is feasible for <a href="#eq:lp" data-reference-type="eqref" data-reference="eq:lp">[eq:lp]</a>, has the same value, and loads each arc $e$ by exactly $\sum_T\mu_T\bar A_{o(e),T}/|o(e)|$. The same holds verbatim for the PS pair LP.*

</div>

<div class="proof">

*Proof.* Summing the constraints of <a href="#eq:lp" data-reference-type="eqref" data-reference="eq:lp">[eq:lp]</a> over $e\in o$ gives the constraint of $o$, so the first claim holds. For the second, $\Phi(\mu)=\sum_T\mu_T\Phi(\delta_T)$, so by Lemma <a href="#lem:even" data-reference-type="ref" data-reference="lem:even">3</a> its load on $e$ is $\sum_T\mu_T\bar A_{o(e),T}/|o(e)|\le b_{o(e)}/|o(e)|=C_e$, using that all links of a class have the same capacity. Values agree because $\Phi$ distributes total weight $\mu_T$ for each $T$. ◻

</div>

<div id="thm:reduced-oracle" class="theorem">

**Theorem 5** (T8. Reduced oracle). *For class prices $\eta\in\mathbb R^{\mathcal O_H}_{>0}$, set $y_e=\eta_{o(e)}$. Then $\sum_o\eta_o\bar A_{o,T}=\sum_ey_eA_{e,T}$ for every $T$, so DualColl’s unchanged oracle run with prices $y$ returns a minimum-cost column of $\mathrm{RLP}_H$ (SR: projection + MST; PS: pair oracle).*

</div>

<div class="proof">

*Proof.* Regroup the sum over $e$ by classes; then apply \[DC\]’s oracle theorems. ◻

</div>

# Runtime

<div id="lem:gk-iter" class="lemma">

**Lemma 6** (T9. GK iteration count). *Algorithm 1 of \[DC\] applied to any packing LP with $m$ rows (initial prices $\gamma/C_e$, $\gamma=(1+\epsilon)((1+\epsilon)m)^{-1/\epsilon}$, bottleneck augmentation, stop at $D(y)\ge 1$) performs at least one and at most $m\lceil\epsilon^{-1}(1+\log_{1+\epsilon}m)\rceil$ iterations.*

</div>

<div class="proof">

*Proof.* Initially $D=m\gamma=((1+\epsilon)m)^{1-1/\epsilon}<1$, so at least one iteration runs. In every iteration some row $e$ attains the bottleneck, i.e. $A_{e,T^\star}\Delta/C_e=1$, so its price is multiplied by exactly $1+\epsilon$; no price ever decreases. Every iteration starts with $D(y)<1$, hence $C_ey_e<1$ for all $e$. If row $e$ is a bottleneck $t_e$ times, then just before its last such iteration $\gamma(1+\epsilon)^{t_e-1}\le C_ey_e<1$, so $t_e<1+\log_{1+\epsilon}(1/\gamma)=\epsilon^{-1}\log_{1+\epsilon}((1+\epsilon)m)=\epsilon^{-1}(1+\log_{1+\epsilon}m)$. Summing over rows gives the bound. ◻

</div>

<div class="remark">

**Remark 2** (DC). displays $N_{\mathrm{iter}}=|E|\lceil\epsilon^{-1}\log_{1+\epsilon}|E|\rceil$, which drops the “$1+$”. The $O(|E|\log|E|/\epsilon^2)$ bound is unaffected, but the displayed expression is not a valid bound in general: for $m=1$ it equals $0$, while at least one iteration always runs. (Numerically, on the reduced LPs of a ring and a $3\times3$ torus, $m_H=1$, $\epsilon=0.2$: 4–5 iterations.)

</div>

<div id="thm:sym-gk" class="theorem">

**Theorem 7** (T10. Symmetric DualColl guarantee). *Run Algorithm 1 of \[DC\] on $\mathrm{RLP}_H$ (rows $\mathcal O_H$, capacities $b_o$, coefficients $\bar A$) with the oracle of Theorem <a href="#thm:reduced-oracle" data-reference-type="ref" data-reference="thm:reduced-oracle">5</a>. It returns $\hat\mu$ feasible for $\mathrm{RLP}_H$ with $\sum\hat\mu\ge(1-\epsilon)^2\mathrm{OPT}$ after at most $m_H\lceil\epsilon^{-1}(1+\log_{1+\epsilon}m_H)\rceil=O(m_H(1+\log m_H)/\epsilon^2)$ iterations, and $\Phi(\hat\mu)$ is a feasible packing for <a href="#eq:lp" data-reference-type="eqref" data-reference="eq:lp">[eq:lp]</a> of the same value. Same in PS.*

</div>

<div class="proof">

*Proof.* $\mathrm{RLP}_H$ is a packing LP with nonnegative coefficients and an exact minimum-cost column oracle (Theorem <a href="#thm:reduced-oracle" data-reference-type="ref" data-reference="thm:reduced-oracle">5</a>), so the GK guarantee used by \[DC\] applies and gives $(1-\epsilon)^2\mathrm{OPT}(\mathrm{RLP}_H)=(1-\epsilon)^2\mathrm{OPT}$ (Theorem <a href="#thm:reduced" data-reference-type="ref" data-reference="thm:reduced">4</a>). The iteration bound is Lemma <a href="#lem:gk-iter" data-reference-type="ref" data-reference="lem:gk-iter">6</a> with $m=m_H$, and feasibility of $\Phi(\hat\mu)$ is Theorem <a href="#thm:reduced" data-reference-type="ref" data-reference="thm:reduced">4</a>. ◻

</div>

<div id="thm:proj" class="theorem">

**Theorem 8** (T11. Projection with $r_H$ sweeps). *Let $y$ be class-tied. Fix representatives $u_1,\dots,u_{r_H}$ of $R/H$ and, for each rank $u$, some $\pi_u\in H$ with $\pi_u(u_{i(u)})=u$. (a) SR: $d_y(u,v)=d_y(u_{i(u)},\pi_u^{-1}v)$, so all projected weights $W_{\{u,v\}}$ follow from $r_H$ Dijkstra runs plus $O(n^2)$ look-ups. (b) PS: $D_{hv}(hc)=D_v(c)$, so all directed weights $W_{u,v}=D_v(u)$ follow from $r_H$ destination-rooted DP sweeps plus $O(n^2)$ look-ups. (c) The class-load vector $(\bar A_{o,T})_o$ of the returned tree is obtained from per-representative class-count vectors computed along the same sweeps in $O(Nm_H)$ per sweep, and $O(m_H)$ per logical edge. The tables $\pi_u^{-1}|_R$ cost $O(n^2+gn)$ once, and the classes $O(g(N+|E|)\alpha(N+|E|))$ once (union–find).*

</div>

<div class="proof">

*Proof.* (a) Each $h\in H$ maps $u\to v$ admissible paths bijectively onto $hu\to hv$ admissible paths (Assumption <a href="#ass:adm" data-reference-type="ref" data-reference="ass:adm">1</a>) preserving $y$-cost, since $y_{he}=y_e$. Hence $d_y(hu,hv)=d_y(u,v)$; take $h=\pi_u^{-1}$. (b) Induction on distance to $v$ in the DP of \[DC, §4.3\], using $\sigma\Gamma_v(c)=\Gamma_{\sigma v}(\sigma c)$ and $y_{\sigma e}=y_e$. (c) Link classes are $H$-invariant, so the class-count vector of $\pi_u(P)$ equals that of $P$; along a shortest-path tree (SR) or the DP (PS, with expectations) these vectors satisfy the same recurrence as the distances. The $\pi_u^{-1}|_R$ tables come from a breadth-first search on the *generator graph* on $R$ (often called the Schreier graph): its vertices are the ranks, with an arc $w\to h(w)$ for every rank $w$ and every generator $h$. Start at each representative $u_i$ with $\pi_{u_i}=\mathrm{id}$; when the search first reaches $u=h(w)$ from $w$, set $\pi_u=h\circ\pi_w$, which maps $u_i$ to $u$, and store $\pi_u^{-1}=\pi_w^{-1}\circ h^{-1}$ on $R$, $O(n)$ per rank. ◻

</div>

<div id="thm:roots" class="theorem">

**Theorem 9** (T12. Root-indexed oracles with $r_H$ roots). *If the projected weights are $H$-invariant ($W_{hu,hv}=W_{u,v}$), then $h$ maps spanning in-/out-arborescences rooted at $r$ bijectively and weight-preservingly onto those rooted at $hr$. Consequently: the PS pair oracle needs only the $r_H$ representative roots, $O(r_Hn^2)$ instead of $O(n^3)$; the AllGather/ReduceScatter tuple oracle computes $r_H$ arborescences and maps them by $\pi_r$, $O(r_Hn^2+n^2)$ instead of $O(n^3)$ (using the $O(n^2)$ dense Chu–Liu/Edmonds bound cited by \[DC\]).*

</div>

<div class="proof">

*Proof.* Immediate from invariance: the minimum pair cost is constant on rank classes, and $\pi_r$ applied to a minimum arborescence at $u_{i(r)}$ is a minimum arborescence at $r$. ◻

</div>

<div id="thm:runtime" class="theorem">

**Theorem 10** (T13. Total runtime, SR AllReduce). *Symmetric DualColl computes an implicit (representatives $+H$) packing of value $\ge(1-\epsilon)^2\mathrm{OPT}$ in time $$O\!\left(\frac{m_H(1+\log m_H)}{\epsilon^2}\Bigl[r_H\bigl((|E|+N)\log N+Nm_H\bigr)+n^2\Bigr]\right)$$ plus $O(n^2+g(N+|E|)\alpha)$ preprocessing, versus $O\!\left(\frac{|E|\log|E|}{\epsilon^2}\bigl[n(|E|+N)\log N+n^2\bigr]\right)$ for DualColl. In PS the bracket becomes $r_H(N+|E|+n^2)+n^2$ (the class-count vectors of PS flows depend only on the topology and are precomputed once).*

</div>

<div class="proof">

*Proof.* Theorems <a href="#thm:sym-gk" data-reference-type="ref" data-reference="thm:sym-gk">7</a>, <a href="#thm:proj" data-reference-type="ref" data-reference="thm:proj">8</a>, <a href="#thm:roots" data-reference-type="ref" data-reference="thm:roots">9</a>, plus $O(n^2)$ for the dense MST and $O(m_H)$ for the price update per iteration. ◻

</div>

<div class="remark">

**Remark 3** (Example: $k$-ary fat-tree). With hosts as ranks and the cyclic product group of Corollary <a href="#cor:fattree" data-reference-type="ref" data-reference="cor:fattree">13</a>, $m_H=6$, $r_H=1$, so the iteration count is $O(1/\epsilon^2)$ independent of size and the per-iteration cost is $O((|E|+N)\log N+n^2)$. For a trivial group ($H=\{1\}$) everything reduces to DualColl.

</div>

# Exact optima and exact max-min realization

<div id="thm:simul" class="theorem">

**Theorem 11** (T15. Simultaneous minimizer). *Let $\ell_o=\min_{T\in\mathcal S}\bar A_{o,T}$. Then $\mathrm{OPT}\le\min_{o:\ell_o>0}b_o/\ell_o$. If some $T^\star$ attains $\bar A_{o,T^\star}=\ell_o$ for every $o$ simultaneously, equality holds and $\Phi(\mu^\star\delta_{T^\star})$ with $\mu^\star=\min_o b_o/\ell_o$ is optimal: one tree class suffices.*

</div>

<div class="proof">

*Proof.* By Theorem <a href="#thm:reduced" data-reference-type="ref" data-reference="thm:reduced">4</a>, any feasible $\mu$ satisfies $\ell_o\sum\mu\le\sum_T\bar A_{o,T}\mu_T\le b_o$. Conversely $\mu^\star\delta_{T^\star}$ is $\mathrm{RLP}_H$-feasible; expand by Theorem <a href="#thm:reduced" data-reference-type="ref" data-reference="thm:reduced">4</a>. Some $\ell_o>0$ since $n\ge2$. ◻

</div>

<div id="cor:arc-transitive" class="corollary">

**Corollary 12** (T16. Arc-transitive networks). *If $H$ is transitive on $E$ (so all $C_e=C$), then $\mathrm{OPT}=|E|C/\mathrm{MST}_{\mathrm{hop}}$, where $\mathrm{MST}_{\mathrm{hop}}$ is the minimum over spanning trees on $R$ of $\sum_{\{u,v\}}(h(u,v)+h(v,u))$, $h$ the hop distance. If $S=\emptyset$ and $R=V$, $\mathrm{OPT}=|E|C/(2(n-1))$: bidirectional ring $nC/(n-1)$; $k\times k$ torus ($k\ge3$) $2nC/(n-1)$; $d$-cube $dnC/(2(n-1))$.*

</div>

<div class="proof">

*Proof.* With one class, every minimizer of $\bar A_{E,T}=\sum_eA_{e,T}$ is a simultaneous minimizer, and $\min_T\sum_eA_{e,T}=\mathrm{MST}_{\mathrm{hop}}$ by \[DC\]’s oracle with unit prices. Without switches every spanning tree of $G$ routed on its own links achieves $2(n-1)$, and every logical edge needs $\ge1$ hop each way. Ring, torus ($k\ge3$) and hypercube are arc-transitive via their dihedral/translation–rotation–reflection/cube groups. ◻

</div>

<div id="cor:fattree" class="corollary">

**Corollary 13** (T17. Fat-tree and star). *(a) $k$-ary fat-tree, $k\ge4$ even, ranks $=$ the $n=k^3/4$ hosts, capacities $C_h$ (host–edge), $C_{ea}$ (edge–agg), $C_{ac}$ (agg–core): $$\mathrm{OPT}=\frac n2\min\Bigl\{\frac{C_h}{n-1},\ \frac{C_{ea}}{k^2/2-1},\ \frac{C_{ac}}{k-1}\Bigr\}.$$ (b) Single switch with $n$ ranks, capacity $C$: $\mathrm{OPT}=nC/(2(n-1))$.*

</div>

<div class="proof">

*Proof.* (a) Let $$H=\mathbb Z_k^{\text{pod}}\times\mathbb Z_{k/2}^{\text{edge}}\times\mathbb Z_{k/2}^{\text{host}}\times\mathbb Z_{k/2}^{\text{agg}}\times\mathbb Z_{k/2}^{\text{core}},$$ acting by cyclic shifts of the pod index, the edge-switch index within a pod, the host index under an edge switch, the agg index (shifting the core groups with it), and the core index within a core group. It is transitive on each of the six arc tiers (host$\to$edge, edge$\to$host, edge$\to$agg, agg$\to$edge, agg$\to$core, core$\to$agg); each has $n$ arcs. Lower bounds: every directed logical edge leaves its source host by its unique up-arc and enters its destination by a down-arc, so $\ell_{h\uparrow}=\ell_{h\downarrow}\ge2(n-1)$. A directed logical edge between different edge-switch groups (an edge switch with its hosts) must use an edge$\to$agg arc to leave and an agg$\to$edge arc to enter, and a spanning tree has at least $k^2/2-1$ logical edges between the $k^2/2$ groups, so $\ell_{ea\uparrow},\ell_{ea\downarrow}\ge2(k^2/2-1)$; likewise across the $k$ pods via core arcs, $\ell_{ac\uparrow},\ell_{ac\downarrow}\ge2(k-1)$. The hierarchical tree $T^\star$ (a path inside each group; $k/2-1$ edges joining groups inside each pod, routed edge–agg–edge; $k-1$ edges joining pods, routed through one core; all shortest) meets all six bounds, since it has $k(k/2-1)+(k-1)=k^2/2-1$ inter-group logical edges. Apply Theorem <a href="#thm:simul" data-reference-type="ref" data-reference="thm:simul">11</a> with $b_o=nC_o$. (b) Same argument with the two classes (up, down) under $\mathbb Z_n$; every routed tree has load exactly $2(n-1)$ on each. ◻

</div>

<div id="thm:mmf-exact" class="theorem">

**Theorem 14** (T18. Single-class max-min exactness). *Suppose $\mathrm{RLP}_H$ has an optimal solution supported on a single representative $T^\star$ (e.g. under Theorem <a href="#thm:simul" data-reference-type="ref" data-reference="thm:simul">11</a>). Instantiate every distinct routed tree of $\mathcal O=H\cdot T^\star$ exactly once and let the network allocate by tree-coupled max-min fairness. Then every tree receives exactly $\mathrm{OPT}/|\mathcal O|$ and the aggregate is exactly $\mathrm{OPT}$: no duplication is needed and nothing is lost (compare $(1-\epsilon)^3\mathrm{OPT}$ in \[DC\]’s end-to-end theorem). The same holds for PS pairs.*

</div>

<div class="proof">

*Proof.* In $\Phi(\mathrm{OPT}\,\delta_{T^\star})$ each distinct image appears for $|\mathrm{Stab}_H(T^\star)|$ group elements, hence has rate $X=\mathrm{OPT}/|\mathcal O|$, and this allocation is feasible (Theorem <a href="#thm:reduced" data-reference-type="ref" data-reference="thm:reduced">4</a>). By \[DC\]’s max-min lower bound lemma every instantiated tree gets $\ge X$, so the aggregate is $\ge\mathrm{OPT}$; the max-min allocation is feasible, so the aggregate is $\le\mathrm{OPT}$. Hence every tree gets exactly $X$. ◻

</div>

# Tree count

<div id="thm:sparsify" class="theorem">

**Theorem 15** (T14. Sparsification to $m_H$ representatives). *Let $\mu\ge0$ be feasible for $\mathrm{RLP}_H$ with support $\Sigma$. There is $\mu'$ with support $\subseteq\Sigma$ of size $\le m_H$, $\bar A\mu'=\bar A\mu$ and $\sum\mu'\ge\sum\mu$, computable in $O(|\Sigma|m_H^3)$ arithmetic operations. Hence $\Phi(\mu')$ is feasible, no worse, and has at most $\sum_{T\in\mathrm{supp}\mu'}|H\cdot T|\le m_H|H|$ distinct trees.*

</div>

<div class="proof">

*Proof.* If $|\Sigma|>m_H$, the columns $\bar A_{\cdot,T}$, $T\in\Sigma$, are dependent: pick $d\ne0$ supported on $\Sigma$ with $\bar Ad=0$, and $\mathbf 1^\top d\ge0$ (replace $d$ by $-d$ if needed). Each column is nonnegative and nonzero (every tree uses some arc), so $\bar Ad=0$ forces $d$ to have a negative entry. Move to $\mu+td$ with the largest $t>0$ keeping $\mu+td\ge0$; one support entry vanishes, loads are unchanged and the value does not decrease. Repeat; each step is one $m_H\times(m_H+1)$ null-space computation if we keep at most $m_H+1$ active columns. ◻

</div>

<div id="thm:sym-dup" class="theorem">

**Theorem 16** (T19. Sharper duplication for symmetric allocations). *Let the explicit allocation be $H$-symmetric with $r$ classes of distinct trees, all of size $s$ ($k=rs$ trees), per-tree rate $\alpha_i$ on class $i$. \[DC\]’s Algorithm 3 with scale $y$ yields guaranteed aggregate bandwidth within a factor $1+(r-1)/(yr)$ of $\sum a$, instead of $1+(k-1)/(yk)$, using at most $s(yr+r-1)$ copies. For $r=1$ it is exact with $y=1$.*

</div>

<div class="proof">

*Proof.* $\sum_{\text{trees}}\lfloor a/X\rfloor\ge yk$ iff $\sum_{i\le r}\lfloor\alpha_i/X\rfloor\ge yr$, so $X^\star$ coincides with the $X^\star$ of the $r$-value instance $(\alpha_i)$. \[DC\]’s duplication theorem for that instance gives $\sum_i\alpha_i\le X^\star(yr+r-1)$ and $\sum_i\lfloor\alpha_i/X^\star\rfloor\le yr+r-1$. Multiply by $s$; the guaranteed bandwidth is $X^\star\cdot\#\text{copies}\ge X^\star yrs$. ◻

</div>

<div id="thm:tree-lb" class="theorem">

**Theorem 17** (T20. Symmetric packings need many trees). *If $H$ is transitive on $R$, every nonzero $H$-invariant packing uses at least $n/2$ distinct routed trees, and at least $n$ if every tree in its support has a central vertex (not a central edge).*

</div>

<div class="proof">

*Proof.* The support is $H$-invariant, hence a union of classes. If $hT=T$, then $h|_R$ is an automorphism of the logical tree, so it fixes the tree’s center (automorphisms map leaves to leaves, hence commute with deleting all leaves; iterate). If the center is a vertex $c$, $\mathrm{Stab}_H(T)\le\mathrm{Stab}_H(c)$ and $|HT|\ge|Hc|=n$. If it is an edge $\{a,b\}$, $\mathrm{Stab}_H(\{a,b\})$ contains $\mathrm{Stab}_H(a)\cap\mathrm{Stab}_H(b)$ with index $\le2$, so $|\mathrm{Stab}_H(T)|\le2|H|/n$ and $|HT|\ge n/2$. ◻

</div>

<div id="prop:star2" class="proposition">

**Proposition 18** (T21. Two trees suffice on a star). *On a single switch with $n\ge4$ even ranks and capacity $C$, let $P$ be a Hamiltonian path with ends $a,b$ and $D$ the double star with centers $a,b$ (edge $ab$, each center adjacent to $n/2-1$ of the other ranks). Rates $\lambda_P=\frac{C(n-2)}{2(n-1)}$, $\lambda_D=\frac{C}{n-1}$ give $\mathrm{OPT}=\frac{nC}{2(n-1)}$. No single tree is optimal. Hence, by Theorem <a href="#thm:tree-lb" data-reference-type="ref" data-reference="thm:tree-lb">17</a>, any rank-transitive symmetric optimum uses at least $n/4$ times as many trees as necessary.*

</div>

<div class="proof">

*Proof.* A routed tree loads rank $u$’s up- and down-arc by $\deg_T(u)$ per unit rate. Rank loads: $a,b$: $\lambda_P+\frac n2\lambda_D=C$; others: $2\lambda_P+\lambda_D=C$. The value is $\frac{nC}{2(n-1)}$, optimal by Corollary <a href="#cor:fattree" data-reference-type="ref" data-reference="cor:fattree">13</a>(b). At $\mathrm{OPT}$ the total up-load is $2(n-1)\mathrm{OPT}=nC$, so every up-arc is saturated; one tree would need all degrees equal, impossible for $n\ge3$. ◻

</div>

# Logical-link classes and exact repacking

A *routed logical link* is $\rho=(\{u,v\},P_{u,v},P_{v,u})$; its physical load is $a_e(\rho)$, the number of times $e$ occurs on its two paths, so $A_{e,T}=\sum_{\rho\in T}a_e(\rho)$. $H$ acts on routed logical links; their classes are the *logical-link classes* $\mathcal L_H$. The route must be part of the object: in a fat-tree, shifting the core index fixes two hosts in different pods but moves the core their route uses. (In PS the route is determined by the ordered pair, so the classes are classes of ordered rank pairs.) For $c\in\mathcal L_H$ and a link class $o$, $a_o(c)=\sum_{e\in o}a_e(\rho)$ is the same for all $\rho\in c$ (Lemma <a href="#lem:invariance" data-reference-type="ref" data-reference="lem:invariance">1</a>). The *count vector* of $T$ is $\nu_c(T)=|\{\rho\in T:\rho\in c\}|$.

<div id="lem:counts" class="lemma">

**Lemma 19** (T22. Only counts matter). *$\bar A_{o,T}=\sum_{c\in\mathcal L_H}\nu_c(T)\,a_o(c)$. Hence the column of $T$ in $\mathrm{RLP}_H$ depends only on $\nu(T)$: trees with the same count vector are interchangeable.*

</div>

<div class="proof">

*Proof.* $\bar A_{o,T}=\sum_{e\in o}\sum_{\rho\in T}a_e(\rho)=\sum_{\rho\in T}a_o(c(\rho))$; group by class. ◻

</div>

<div id="lem:xload" class="lemma">

**Lemma 20** (T23. Logical load of the symmetric expansion). *$\Phi(\mu)$ places on every routed logical link $\rho$ the rate $x_\rho=\sum_T\mu_T\,\nu_{c(\rho)}(T)/|c(\rho)|$; in particular $x$ is constant on every logical-link class.*

</div>

<div class="proof">

*Proof.* As in Theorem <a href="#thm:reduced" data-reference-type="ref" data-reference="thm:reduced">4</a>: the rate on $\rho$ is $\sum_T\mu_T\frac1{|H|}\sum_h[h^{-1}\rho\in T]$, and $h^{-1}\rho$ hits each member of $c(\rho)$ exactly $|H|/|c(\rho)|$ times. ◻

</div>

<div id="thm:repack" class="theorem">

**Theorem 21** (T24. Exact repacking). *Let $\mu$ be feasible for $\mathrm{RLP}_H$ and $x$ as in Lemma <a href="#lem:xload" data-reference-type="ref" data-reference="lem:xload">20</a>. If routed trees $T_1,\dots,T_t$ and weights $w_i\ge0$ satisfy $\sum_iw_i\mathbf 1_{T_i}=x$ (as vectors indexed by routed logical links), then $\{(T_i,w_i)\}$ is a feasible packing with the same value $\sum\mu$ and exactly the same physical load on every link as $\Phi(\mu)$. Such a decomposition exists with $t\le L_x$, where $L_x=|\{\rho:x_\rho>0\}|=\sum_{c:\,N_c>0}|c|$ is the number of routed logical links that carry load, and $N_c=\sum_T\mu_T\nu_c(T)$; this bound does not depend on $|H|$.*

</div>

<div class="proof">

*Proof.* Physical loads are linear in the logical load: $\sum_iw_iA_{e,T_i}=\sum_\rho x_\rho a_e(\rho)$, which is the load of $\Phi(\mu)$. Each tree has $n-1$ logical links, so $\sum_iw_i=\sum_\rho x_\rho/(n-1)$, which equals the value of $\Phi(\mu)$ by the same identity. Existence: the trees of $\Phi(\mu)$ already give a nonnegative solution of the linear system $\sum_Tw_T\mathbf 1_T=x$ over routed trees supported on $\{\rho:x_\rho>0\}$, a system with $L_x$ equations; a basic nonnegative solution has at most that many nonzeros. ◻

</div>

<div class="remark">

**Remark 4**. A basic decomposition can be found by column generation for the LP $\{w\ge0:\sum_Tw_T\mathbf 1_T=x\}$ with \[DC\]’s MST oracle as pricing. A polynomial-time guarantee needs a cited result (ellipsoid with the MST oracle, or a matroid-base-polytope decomposition algorithm); I have not checked those here.

</div>

<div id="prop:repack-lb" class="proposition">

**Proposition 22** (T25. Limits of exact repacking). *(a) Every decomposition in Theorem <a href="#thm:repack" data-reference-type="ref" data-reference="thm:repack">21</a> has $t\ge L_x/(n-1)$. (b) On a single switch with $H$ the full symmetric group on the ranks, there is one logical-link class (all pairs), so for every $\mu$ the target $x$ is uniform on all $\binom n2$ pairs and $t\ge n/2$. (c) On a single switch with $H=\mathbb Z_n$ (rotations) and a Hamiltonian path $0\text{--}1\text{--}\cdots\text{--}(n-1)$ as the only representative, $x$ is uniform on the $n$ pairs $\{i,i+1\}$ and exactly $n$ trees are needed. By contrast, Proposition <a href="#prop:star2" data-reference-type="ref" data-reference="prop:star2">18</a> reaches $\mathrm{OPT}$ with 2 trees by matching physical loads only.*

</div>

<div class="proof">

*Proof.* (a) Each tree covers $n-1$ links of $\{\rho:x_\rho>0\}$, and every link of the support must be covered. (b) Apply (a). (c) Trees inside the $n$-cycle are the cycle minus one link; the link $\{i,i+1\}$ receives $\sum_jw_j-w_i$, so equal coverage forces all $n$ weights equal and positive. ◻

</div>

## Fewest equal-rate trees per class: LCD repacking

Theorem <a href="#thm:repack" data-reference-type="ref" data-reference="thm:repack">21</a> lets any exact cover of the logical load replace $\Phi(\mu)$. Here the load of one tree class is covered at a time, by trees of *equal* rate, with as few trees as possible. For a routed tree $T$ let $y^T$ be the logical load of its class per unit rate, $y^T_\rho=\nu_{c(\rho)}(T)/|c(\rho)|$ (Lemma <a href="#lem:xload" data-reference-type="ref" data-reference="lem:xload">20</a> with $\mu=\delta_T$), so a representative with rate $\mu_T$ puts $\mu_Ty^T$ on the routed logical links. An *equal-rate cover of the class of $T$ by $l$ trees* is a list of routed trees $T_1,\dots,T_l$, repetitions allowed, with $\frac1l\sum_j\mathbf 1_{T_j}=y^T$; giving each the rate $\mu_T/l$ reproduces $\mu_Ty^T$. The *LCD number* of $T$ is the least common denominator of the fractions $\nu_c(T)/|c|$, $$D_T=\operatorname{lcm}\Bigl\{\frac{|c|}{\gcd(\nu_c(T),|c|)}:\ c\in\mathcal L_H,\ \nu_c(T)>0\Bigr\},$$ $M_T$ is the multigraph on $R$ with $D_Ty^T_\rho$ parallel copies of each routed logical link $\rho$, and $L_T=\sum_{c:\,\nu_c(T)>0}|c|$ is the number of routed logical links the class uses.

<div id="thm:lcd" class="theorem">

**Theorem 23** (T54. LCD repacking). *Let $T$ be a routed tree. (a) The class of $T$ has an equal-rate cover by $l$ trees if and only if $D_T$ divides $l$. (b) Every family of $D_T$ edge-disjoint spanning trees of $M_T$ is an equal-rate cover by $D_T$ trees, and it uses every edge of $M_T$ exactly once; such a family exists. The same holds for every $l$ with $ly^T$ integral, in place of $D_T$. (c) $D_T$ divides $|H\cdot T|$ and $\operatorname{lcm}\{|c|:\nu_c(T)>0\}$. (d) For $\mu$ feasible for $\mathrm{RLP}_H$, covering each class of $\operatorname{supp}\mu$ by $D_T$ trees of rate $\mu_T/D_T$ gives a feasible packing with value $\sum\mu$ and exactly the physical loads of $\Phi(\mu)$, with $\sum_TD_T$ trees counted with repetition. (e) If $\mathrm{RLP}_H$ has an optimum on one representative $T^\star$, then instantiating the $D_{T^\star}$ trees of an equal-rate cover once each (a repeated tree as separate copies) gives, under tree-coupled max-min fairness, exactly $\mathrm{OPT}/D_{T^\star}$ per copy and $\mathrm{OPT}$ in total, with $D_{T^\star}\le|H\cdot T^\star|$ copies instead of the $|H\cdot T^\star|$ of Theorem <a href="#thm:mmf-exact" data-reference-type="ref" data-reference="thm:mmf-exact">14</a>. (f) $D_T$ needs only $\nu(T)$ and the sizes of the logical-link classes. The cover needs the members of the classes $T$ uses and one packing of $D_T$ edge-disjoint spanning trees in a multigraph with $n$ vertices and $D_T(n-1)$ edges: $O(D_T^2n^2)$ time by Roskind and Tarjan’s algorithm, or $O(D_Tn^2\log D_T)$ by Gabow and Westermann’s (bounds as tabulated by Arkhipov and Kolmogorov, arXiv:2409.20314). The group elements and the trees of the class are never needed.*

</div>

<div class="proof">

*Proof.* In $\Phi(\delta_T)=\frac1{|H|}\sum_h\delta_{hT}$ each distinct member of $H\cdot T$ occurs $|\mathrm{Stab}_H(T)|$ times, so with weight $1/|H\cdot T|$, and by Lemma <a href="#lem:xload" data-reference-type="ref" data-reference="lem:xload">20</a> the logical load is $y^T$. Hence (i) $y^T$ is the average of $\mathbf 1_{T'}$ over the members $T'$ of the class, so the class itself is an equal-rate cover by $|H\cdot T|$ trees, and (ii) $\sum_\rho y^T_\rho=\sum_c\nu_c(T)=n-1$. For every $l\ge1$ with $ly^T$ integral, let $M_l$ be the multigraph on $R$ with $ly^T_\rho$ copies of each routed logical link $\rho$: the load of the class counted in units of $1/l$, the rate of each tree in a cover by $l$ trees. So $M_T=M_{D_T}$, and by (ii) $M_l$ has $l(n-1)$ edges.

\(a\) If $\frac1l\sum_j\mathbf 1_{T_j}=y^T$, then $ly^T_\rho$ is the number of $j$ with $\rho\in T_j$, an integer. $y^T$ takes the value $\nu_c(T)/|c|$ on every member of each class $c$ with $\nu_c(T)>0$, so $l$ is a common denominator of these fractions, that is, a multiple of $D_T$. Conversely, if $D_T\mid l$, then $ly^T$ is integral, and (b) gives a cover by $l$ trees.

\(b\) A spanning tree of $M_l$ contains at most one routed logical link per rank pair (two would form a cycle), so it is a routed tree, with admissible routes since all of them come from members of the class. $l$ edge-disjoint spanning trees of $M_l$ have $l(n-1)$ edges, so they use every edge of $M_l$ exactly once: $\sum_j\mathbf 1_{T_j}=ly^T$, and they form an equal-rate cover by $l$ trees.

It remains to show that $M_l$ contains $l$ edge-disjoint spanning trees. By the Nash-Williams–Tutte theorem, a multigraph contains $l$ edge-disjoint spanning trees if and only if, for every partition of its vertices into $r$ parts, at least $l(r-1)$ of its edges join different parts. Start from any cover that is already known, by $l'$ trees, for instance the class itself ($l'=|H\cdot T|$, by (i)). Its trees are $l'$ edge-disjoint spanning trees of $M_{l'}$, and each of them has at least $r-1$ edges joining different parts, so $M_{l'}$ has at least $l'(r-1)$ such edges. Since $M_l$ and $M_{l'}$ are the multiples $ly^T$ and $l'y^T$ of the same load, $M_l$ has exactly $l/l'$ times as many edges joining different parts as $M_{l'}$, hence at least $\frac l{l'}\cdot l'(r-1)=l(r-1)$, which is the condition for $l$ trees. The ratio $l/l'$ need not be an integer.

\(c\) By (i) the class itself is an equal-rate cover by $|H\cdot T|$ trees, so (a) gives $D_T\mid|H\cdot T|$. Each reduced denominator divides its $|c|$.

\(d\) Summing the covers gives the logical load $\sum_T\frac{\mu_T}{D_T}\sum_j\mathbf 1_{T_j}=\sum_T\mu_Ty^T$, which is that of $\Phi(\mu)$ (Lemma <a href="#lem:xload" data-reference-type="ref" data-reference="lem:xload">20</a>); apply Theorem <a href="#thm:repack" data-reference-type="ref" data-reference="thm:repack">21</a>.

\(e\) By (d) the allocation giving each copy $\mathrm{OPT}/D_{T^\star}$ is feasible. By \[DC\]’s max-min lower bound lemma (T3), tree-coupled max-min fairness gives every copy at least that much, so at least $\mathrm{OPT}$ in total; the max-min allocation is feasible, so the total is at most $\mathrm{OPT}$. Hence every copy gets exactly $\mathrm{OPT}/D_{T^\star}$. The bound on the copies is (c).

\(f\) $\nu(T)$ has at most $n-1$ nonzero entries, so $D_T$ is an lcm of at most $n-1$ numbers. The classes of the links of $T$ can be listed by union–find under the generators of $H$ (in the tiered setting they are offset classes). The packing is the cited problem with $k=D_T$ trees and $m=D_T(n-1)$ edges. ◻

</div>

<div id="rem:lcd-search" class="remark">

**Remark 5** (The search over $l$). Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">23</a> answers the following proposal. For a representative $T$ of rate $\mu_T$ and a candidate $l$: (i) check that every logical load of the class, divided by the per-tree rate $\mu_T/l$, is an integer; (ii) check whether $l$ trees can be packed into these integer loads; and binary-search the least $l$ passing both. The saturation claim is right: $l$ packed trees use all $l(n-1)$ units of load, so they cover it exactly (part (b)). Check (ii) never fails once (i) holds (part (b)), so it can be dropped. The values of $l$ that pass are exactly the multiples of $D_T$ (part (a)), which is not monotone in $l$: with $D_T=4$, the values $4,8,12$ pass and $5,6,7$ fail, and a binary search on $[1,12]$ tests $6$, $9$, $11$ and returns $12$. No search is needed, because the least value that passes is $D_T$ itself. As the proposal argued, some $l$ always passes, namely $|H\cdot T|$ (the class itself), and $D_T$ divides it (part (c)). Only the logical-link classes are needed, and they must be those of the group whose link classes define $\mathrm{RLP}_H$: spreading counts over coarser sets can leave the spanning-tree polytope or overload single links (the analogue of Proposition <a href="#prop:classes-match" data-reference-type="ref" data-reference="prop:classes-match">46</a>).

</div>

<div id="rem:lcd-examples" class="remark">

**Remark 6** (Examples). $D_T$ is often far below $|H\cdot T|$, and it depends on the group. (i) On a single switch with $H=S_n$ all rank pairs form one class, so every tree has $y^T=\frac2n$ on every pair and $D_T=n/\gcd(n,2)$, while $|H\cdot T|$ is $n$ for a star and $n!/2$ for a Hamiltonian path ($D_T=4$ against $20160$ for $n=8$). (ii) If $H$ is regular on the ranks, $D_T$ divides $|H\cdot T|$, which divides $n$. On the $k\times k$ torus ($k\ge3$) under the translations every spanning tree has $D_T=k^2$: the horizontal and the vertical links form two classes of size $k^2$, and since $\nu_{\mathrm h}+\nu_{\mathrm v}=k^2-1$ is prime to $k$, no prime dividing $k$ divides both counts. Write the ranks of the $4$-ary fat-tree ($n=16$) as digit vectors $(d_1,d_2,d_3)\in\mathbb Z_2\times\mathbb Z_2\times\mathbb Z_4$ (host within its edge switch, edge switch within its pod, pod), let $H$ be the digit shifts, and let $T^\star$ be the hierarchical tree that joins every rank to the rank with its lowest nonzero digit set to $0$ (a star inside every unit). Its links of levels $1,2,3$ have $y^{T^\star}=1,\frac12,\frac18$, so $D_{T^\star}=8$, and every spanning tree of the support has a link of level $3$, so $\omega_{T^\star}=\frac18$ in Proposition <a href="#prop:lcd-distinct" data-reference-type="ref" data-reference="prop:lcd-distinct">24</a>(d); the same holds on leaf–spine with $4$ leaves of $4$ hosts ($y^{T^\star}=\frac12,\frac18$). If $T^\star$ satisfies the certificate of Theorem <a href="#thm:tiered-closed" data-reference-type="ref" data-reference="thm:tiered-closed">55</a>(a), then $8$ symmetric pairs (Proposition <a href="#prop:lcd-ps" data-reference-type="ref" data-reference="prop:lcd-ps">25</a>(c)) instantiated once each deliver $\mathrm{OPT}$ under tree-coupled max-min fairness (as in Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">23</a>(e)) instead of the $16$ shifted pairs, and no exact cover by trees or symmetric pairs has fewer. (iii) A larger group can raise $D_T$. Under the full symmetry group of the torus all $2k^2$ links form one class with $\nu=k^2-1$, so every spanning tree has $D_T=2k^2/\gcd(k^2-1,2)$: $k^2$ for odd $k$, but $2k^2$ for even $k$ ($32$ instead of $16$ on the $4\times4$ torus). The binomial tree of the $3$-cube has $D_T=4$ under the translations and $12$ under the full group. In the tiered setting, let $s_j=|B_j|$ and suppose $H$ permutes the level-$(j-1)$ units inside every level-$j$ unit arbitrarily, at every level (the full wreath product, which the fat-tree and leaf–spine networks have). Then the pairs of level $j$ form one class, of size $ns_{j-1}(k_j-1)/2$, and a hierarchical tree has $q_j(k_j-1)$ of them, so $y^T=2/(s_{j-1}s_j)$ on level $j$. The reduced denominators divide the one of level $L$, so $D_T=n^2/(2k_L)$ when some $k_j$ is even, and $\omega_T=2k_L/n^2$ because every spanning tree has a link of level $L$: no exact cover with any rates has fewer than $D_T$ trees. This is $32$ on both networks of (ii), $9>n$ for $(k_1,k_2)=(3,2)$, and $128>n$ for $(k_1,k_2,k_3)=(4,2,4)$ ($n=32$). (iv) The optimum in the proof of Theorem <a href="#thm:coset-lb" data-reference-type="ref" data-reference="thm:coset-lb">41</a>(a) is the $H'$-class of a tree $T_0$ made of a spanning tree inside each coset and $p-1$ crossing links; $y^{T_0}$ is $2p/n^2$ on the crossing links and $2p/n$ on the links inside cosets. Writing $n=pm$, these are $2/(pm^2)$ and $2/m$, so $D_{T_0}=n^2/(2p)$ when $n$ is even (then $p=2$) and $n^2/p$ when $n$ is odd. For even $n$, LCD repacking therefore covers this optimum with exactly $n^2/4$ trees, or symmetric pairs (Proposition <a href="#prop:lcd-ps" data-reference-type="ref" data-reference="prop:lcd-ps">25</a>(c)), so the bound $n^2/(2p)$ of Theorem <a href="#thm:coset-lb" data-reference-type="ref" data-reference="thm:coset-lb">41</a>(b) is attained; here $\omega_{T_0}=4/n^2$, since every spanning tree has a crossing link. For odd $n$ it uses $n^2/p$, twice the bound.

</div>

<div id="prop:lcd-distinct" class="proposition">

**Proposition 24** (T55. Copies versus distinct trees). *An equal-rate cover may repeat trees; merging the repeats leaves at most $D_T$ distinct trees, with rates in $\frac{\mu_T}{D_T}\mathbb Z$. (a) Some equal-rate cover by $D_T$ trees has at most $\min(D_T,L_T)$ distinct trees. (b) $D_T$ can be exponentially larger than the number of distinct trees needed. Let ranks $u_0,\dots,u_k$ form a chain in which $u_{i-1}$ and $u_i$ are joined through $p_i$ switches (each linked to both, capacity $C$), with $p_1,\dots,p_k$ distinct primes, and let $H=\mathbb Z_{p_1}\times\dots\times
\mathbb Z_{p_k}$ rotate the switches of each bundle. The path $T^\star=u_0\text{--}u_1\text{--}\cdots\text{--}u_k$, routed through the first switch of each bundle in both directions, is an optimal single representative, $D_{T^\star}=\prod_ip_i=|H\cdot T^\star|$, and an equal-rate cover by $D_{T^\star}$ trees with at most $1+\sum_i(p_i-1)$ distinct trees exists. (c) On a single switch with $n=5$ and $H=S_5$, $D_T=5$ for every tree $T$; the cover $T_1,T_1,T_2,T_3,T_4$ with $T_1=\{01,03,14,24\}$, $T_2=\{02,04,12,23\}$, $T_3=\{02,12,13,34\}$, $T_4=\{04,13,23,34\}$ has $4$ distinct trees, and no exact cover with any rates has fewer. (d) Let $\omega_T$ be the largest value of $\min_{\rho\in S}y^T_\rho$ over the spanning trees $S$ made of routed logical links with $y^T_\rho>0$ (a maximum spanning tree attains it). Every exact cover of $y^T$, with any rates, has at least $1/\omega_T$ distinct trees. So $D_T$ is the least number of distinct trees of any exact cover when $D_T\omega_T=1$: on a single switch with $H=S_n$ and $n$ even ($D_T=n/2$); on the $d$-cube under the translations, for the binomial tree and for the Gray-code path ($D_T=2^{d-1}$); for the hierarchical trees of Remark <a href="#rem:lcd-examples" data-reference-type="ref" data-reference="rem:lcd-examples">6</a>(ii),(iii); and for the optimum of Theorem <a href="#thm:coset-lb" data-reference-type="ref" data-reference="thm:coset-lb">41</a>(a) with $n$ even ($D_T=n^2/4$, Remark <a href="#rem:lcd-examples" data-reference-type="ref" data-reference="rem:lcd-examples">6</a>(iv)). It is also the least number for the Hamiltonian path under $H=\mathbb Z_n$ ($D_T=n$), although there $1/\omega_T<2$.*

</div>

<div class="proof">

*Proof.* (a) Gijswijt and Regts (arXiv:1004.4552) show that matroid base polytopes have the integer Carathéodory property: every integer point of $kP$ is $\sum_in_ix_i$ with affinely independent integer points $x_i\in P$ and integers $n_i\ge1$, $\sum_in_i=k$. Apply this to the spanning-tree polytope $P$ of the graph of routed logical links with $y^T_\rho>0$ (the base polytope of its graphic matroid), with $k=D_T$ and the point $D_Ty^T\in D_TP$ (proof of Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">23</a>, (i)). The $x_i$ are spanning trees; there are at most $\dim P+1\le L_T$ of them, and at most $\sum_in_i=D_T$.

\(b\) Every spanning tree crosses each of the $k$ cuts between $\{u_0,\dots,u_{i-1}\}$ and the rest, and a routed logical link crossing cut $i$ goes through a switch of bundle $i$ in each direction, so it loads each of the four link classes of bundle $i$ (into a switch from $u_{i-1}$, out of a switch to $u_i$, and the reverses) by at least $1$. $T^\star$ crosses each cut once and attains these minima, so it is optimal by Theorem <a href="#thm:simul" data-reference-type="ref" data-reference="thm:simul">11</a>. Its class consists of the $\prod_ip_i$ paths that choose one switch per bundle; each routed logical link of bundle $i$ through a single switch lies in a class of size $p_i$ with $\nu=1$, so $y=1/p_i$ there and $D_{T^\star}=\prod_ip_i$. For the small cover, cut $[0,1)$ at the points $j/p_i$ ($1\le j<p_i$, all $i$) into at most $1+\sum_i(p_i-1)$ intervals. For an interval $I$ let $T_I$ route bundle $i$ through switch $\lfloor p_it\rfloor$, $t\in I$ (constant on $I$), and give it rate $|I|$. Switch $j$ of bundle $i$ is used by the intervals inside $[j/p_i,(j+1)/p_i)$, of total length $1/p_i$. All lengths are multiples of $1/\prod_ip_i$, so this is an equal-rate cover by $D_{T^\star}$ trees with repetitions.

\(c\) There is one logical-link class (all $10$ pairs) and $\nu=4$, so $y=2/5$ on every pair and $D_T=5$. With rates $\frac25,\frac15,\frac15,\frac15$ every pair lies in trees of total rate $\frac25$ (direct check). Fewer than $4$ trees cannot work: two trees have $8<10$ link slots, and three have $12$, so at most two pairs lie in two of them; then each of the three has a pair lying in it alone, whose load $\frac25$ is its rate, and the rates add up to $\frac65$ instead of $\sum_\rho y_\rho/(n-1)=1$.

\(d\) If $\sum_iw_i\mathbf 1_{T_i}=y^T$ with all $w_i>0$, every $T_i$ is a spanning tree made of links with $y^T_\rho>0$, so $w_i\le\min_{\rho\in T_i}y^T_\rho\le\omega_T$, while $(n-1)\sum_iw_i=\sum_\rho y^T_\rho=n-1$; so there are at least $1/\omega_T$ trees. On a single switch with $S_n$, $y^T=2/n$ on every pair. On the $d$-cube the link classes of the translations are the $d$ directions, of $2^{d-1}$ links each. Both trees have $2^{d-1-b}$ links in direction $b$ (the binomial tree joins each $x\ne0$ to $x$ with its lowest set bit cleared, and step $i$ of the Gray-code path flips the lowest set bit of $i$), so $y^T=2^{-b}$ in direction $b$ and $D_T=2^{d-1}$; every spanning tree has a link in direction $d-1$, so $\omega_T=2^{1-d}$. For the Hamiltonian path, $y^T=(n-1)/n$ on the $n$ cycle links, so $D_T=n$, and Proposition <a href="#prop:repack-lb" data-reference-type="ref" data-reference="prop:repack-lb">22</a>(c) gives at least $n$ trees. ◻

</div>

<div id="rem:lcd-peel" class="remark">

**Remark 7** (Fewer distinct trees by peeling). A packing algorithm returns some cover by $D_T$ trees, not necessarily one with few distinct trees. A simple refinement: in the current multigraph $M$, with $l$ trees still to place, take a spanning tree $S$ of maximum bottleneck multiplicity and the largest $t$ such that $M-t\mathbf 1_S$ still contains $l-t$ edge-disjoint spanning trees; record $S$ with rate $t\mu_T/D_T$ and repeat until $l=0$. The test is monotone in $t$ (if $t$ passes, so does $t-1$: add $S$ back), so here binary search is valid. On the examples it gave $4$ distinct trees for $n=5$ (optimal by (c)), $6$ instead of $9$ for the comb on the $3\times3$ torus under translations (optimal by an exact MILP), $5$ instead of $7$ for $n=7$ under $S_7$, and $13$ for the chain with $p=2,3,5,7$ ($D_{T^\star}=210$). This is a heuristic: I have no bound for it beyond Proposition <a href="#prop:lcd-distinct" data-reference-type="ref" data-reference="prop:lcd-distinct">24</a>(a).

</div>

<div id="prop:lcd-ps" class="proposition">

**Proposition 25** (T56. LCD repacking under packet spraying). *PS model. For a pair $P=(R,D)$ (in- and out-arborescence with a common root) and an ordered rank pair $a$, let $y^{\mathrm{in}}_a=\nu^{\mathrm{in}}_{c(a)}(P)/|c(a)|$ and $y^{\mathrm{out}}_a=\nu^{\mathrm{out}}_{c(a)}(P)/|c(a)|$, where $\nu^{\mathrm{in}}_c(P)$ and $\nu^{\mathrm{out}}_c(P)$ count the arcs of $R$, resp. $D$, in the class $c$ of ordered rank pairs; $y^P=y^{\mathrm{in}}+y^{\mathrm{out}}$ is the logical load of the class of $P$ per unit rate. Let $D_P$ be the least common denominator of the values of $y^P$, and $D^\pm_P$ that of the values of $y^{\mathrm{in}}$ and $y^{\mathrm{out}}$ together; then $D_P\mid D^\pm_P\mid|H\cdot P|$. (a) Every equal-rate cover of the class of $P$ by $l$ pairs has $D_P\mid l$. (b) There is an equal-rate cover by $D^\pm_P$ pairs whose in-arborescences cover $D^\pm_Py^{\mathrm{in}}$ and whose out-arborescences cover $D^\pm_Py^{\mathrm{out}}$; it is found by packing arborescences, and every equal-rate cover that splits the load this way has $D^\pm_P\mid l$. (c) If $y^P$ is direction-symmetric ($y^P_{(u,v)}=y^P_{(v,u)}$), for example when both arborescences of $P$ lie on the same tree (the oracle’s output under property (R), Theorem <a href="#thm:tiered-oracle" data-reference-type="ref" data-reference="thm:tiered-oracle">53</a>), there is an equal-rate cover by $D_P$ symmetric pairs $P(T_j)=(T_j,T_j)$.*

</div>

<div class="proof">

*Proof.* As in Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">23</a>, $y^{\mathrm{in}}$ and $y^{\mathrm{out}}$ are the averages of $\mathbf 1_{R'}$ and $\mathbf 1_{D'}$ over the members $(R',D')$ of the class. So $|H\cdot P|\,y^{\mathrm{in}}$ and $|H\cdot P|\,y^{\mathrm{out}}$ are integral, which gives $D^\pm_P\mid|H\cdot P|$; the denominators of $y^P$ divide $D^\pm_P$; and (a) is proved as Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">23</a>(a).

\(b\) Let $k=D^\pm_P$ and let $\varrho(v)$ be the fraction of the class rooted at $v$. Every out-arborescence enters each non-root vertex once, so $\varrho(v)=1-y^{\mathrm{out}}(\delta^{\mathrm{in}}(v))$ and $k\varrho$ is integral. Edmonds’ branching theorem: a multi-digraph contains $k$ arc-disjoint spanning out-arborescences with prescribed roots $r_1,\dots,r_k$ if and only if every nonempty $X\subseteq R$ is entered by at least $|\{j:r_j\notin X\}|$ arcs. Take $ky^{\mathrm{out}}_a$ copies of each arc $a$ and the roots $v$, each $k\varrho(v)$ times. Every out-arborescence of the class whose root is outside $X$ enters $X$, so $y^{\mathrm{out}}(\delta^{\mathrm{in}}(X))\ge\varrho(R\setminus X)$, and the condition follows by multiplying with $k$. The $k$ arborescences have $k(n-1)$ arcs, which are all of them. Reversing all arcs gives $k$ in-arborescences covering $ky^{\mathrm{in}}$ with the same roots ($\varrho(v)=1-y^{\mathrm{in}}(\delta^{\mathrm{out}}(v))$). Pair them root by root. The divisibility is (a) applied to each half.

\(c\) Let $\bar y_{\{u,v\}}=y^P_{(u,v)}=y^P_{(v,u)}$. It is the class average of $\frac12(\mathbf 1_{\bar R'}+\mathbf 1_{\bar D'})$, $\bar R',\bar D'$ the spanning trees underlying $R',D'$, so $2|H\cdot P|\,\bar y$ is the sum of the $2|H\cdot P|$ spanning trees $\bar R',\bar D'$ over the class, the entries of $\bar y$ sum to $n-1$, and $D_P\bar y$ is integral. The proof of Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">23</a>(b), started from these $l'=2|H\cdot P|$ trees, gives $D_P$ spanning trees $T_j$ with $\sum_j\mathbf 1_{T_j}=D_P\bar y$, and $\sum_j\mathbf 1_{P(T_j)}=D_Py^P$ because $P(T_j)$ uses each link of $T_j$ once in each direction. ◻

</div>

<div id="prop:pair-split" class="proposition">

**Proposition 26** (T57. Splitting a load into pairs). *PS model. Let $z\ge0$ be an integer load on the ordered rank pairs, $l\ge1$, and write $z^{\mathrm{in}}(v)$, $z^{\mathrm{out}}(v)$ for the load entering and leaving rank $v$. (a) *Undirected form.* $z$ is the load of $l$ pairs if and only if its arc copies split into two parts $F$ and $B$ such that the undirected multigraphs underlying $F$ and $B$ are each the union of $l$ edge-disjoint spanning trees, and every rank $v$ has $F^{\mathrm{in}}(v)\le l$ and $\deg_F(v)=z^{\mathrm{out}}(v)$, where $\deg_F(v)$ counts the arcs of $F$ at $v$ in either direction. Then $F$ is the union of the out-arborescences, $B$ that of the in-arborescences, and $l-F^{\mathrm{in}}(v)$ of the pairs are rooted at $v$. Without the conditions at the ranks only an undirected question remains: whether the multigraph underlying $z$, which has $2l(n-1)$ edges, is the union of $2l$ edge-disjoint spanning trees (Nash-Williams–Tutte; matroid partition decides it). (b) *$D_P$ is not always enough.* Take $n=6$ ranks $a,a',b,b',c,c'$, $H=\{1,h\}$ with $h$ exchanging $a\leftrightarrow a'$, $b\leftrightarrow b'$, $c\leftrightarrow c'$, and the pair $P=(R,D)$ rooted at $c$ with $R=\{ab,a'b,bc,b'a',c'a'\}$ and $D=\{ca,ab,ab',b'a',b'c'\}$ (the arc $uv$ goes from $u$ to $v$). Then $y^P$ is the $0/1$ vector of the ten arcs $ab,ab',a'b,a'b',ba,bc,b'a',b'c',ca,c'a'$, so $D_P=1$ and $D^\pm_P=2$, but an equal-rate cover of the class of $P$ by $l$ pairs exists if and only if $l$ is even. The multigraph underlying $y^P$ is two edge-disjoint spanning trees, so for odd $l$ it is the conditions at the ranks in (a) that fail. In general the fewest equal-rate pairs is the least multiple $l$ of $D_P$ for which $ly^P$ is the load of $l$ pairs, and it is at most $D^\pm_P$. (c) *Hardness.* Deciding whether a $0/1$ load with $2(n-1)$ arcs is the load of one pair is NP-hard (under polynomial-time Turing reductions).*

</div>

<div class="proof">

*Proof.* (a) If $z$ is the load of $l$ pairs, let $F$ be the union of the out-arborescences, $B$ that of the in-arborescences, and $\rho(v)$ the number of pairs rooted at $v$. Every out-arborescence enters each non-root rank once and every in-arborescence leaves it once, so $F^{\mathrm{in}}(v)=B^{\mathrm{out}}(v)=l-\rho(v)\le l$ and $\deg_F(v)=F^{\mathrm{out}}(v)+B^{\mathrm{out}}(v)=z^{\mathrm{out}}(v)$. Conversely let $\rho(v)=l-F^{\mathrm{in}}(v)\ge0$; then $\sum_v\rho(v)=l$ because $F$ has $l(n-1)$ arcs. For nonempty $X\subseteq R$, $F^{\mathrm{in}}(X)$ is the number of arcs of $F$ inside $X$ plus $F(\delta^{\mathrm{in}}(X))$, so Edmonds’ condition $F(\delta^{\mathrm{in}}(X))\ge\rho(R\setminus X)=l-\rho(X)$ (proof of Proposition <a href="#prop:lcd-ps" data-reference-type="ref" data-reference="prop:lcd-ps">25</a>(b)) says exactly that at most $l(|X|-1)$ arcs of $F$ lie inside $X$, which holds because each of the $l$ spanning trees has at most $|X|-1$ edges inside $X$. Hence $F$ is the union of $l$ out-arborescences with roots $\rho$. The degree condition gives $B^{\mathrm{out}}(v)=z^{\mathrm{out}}(v)-F^{\mathrm{out}}(v)=F^{\mathrm{in}}(v)=l-\rho(v)$, and the same argument on the reversed arcs of $B$ makes $B$ the union of $l$ in-arborescences with roots $\rho$; pair them root by root. Without the conditions at the ranks, a split exists if and only if the multigraph underlying $z$ is the union of $2l$ edge-disjoint spanning trees.

\(b\) The pair $hP$ is rooted at $c'$, with $hR=\{a'b',ab',b'c',ba,ca\}$ and $hD=\{c'a',a'b',a'b,ba,bc\}$. Each of the ten arcs lies in exactly two of $R,D,hR,hD$, and $R\cap hR=\emptyset$, so $y^P=\frac12(\mathbf 1_P+\mathbf 1_{hP})$ is the stated $0/1$ vector and $y^{\mathrm{in}}$ takes the value $\frac12$. Take an equal-rate cover by $l$ pairs, so that the pairs have total load $ly^P$, and let $\rho(v)$ be the number of them rooted at $v$. At each rank $v$ the in-arborescences use $l-\rho(v)$ arcs leaving $v$, and the out-arborescences $l-\rho(v)$ arcs entering $v$. The only arc leaving $c$ is $ca$ and the only one entering $c$ is $bc$, so the out-arborescences use $ca$ exactly $\rho(c)$ times and the in-arborescences use $bc$ exactly $\rho(c)$ times. The arcs entering $a$ are $ba$ and $ca$, so the out-arborescences use $ba$ exactly $l-\rho(a)-\rho(c)$ times and the in-arborescences $\rho(a)+\rho(c)$ times. The arcs leaving $b$ are $ba$ and $bc$, so $\rho(a)+2\rho(c)=l-\rho(b)$. The same argument at $c',a',b'$ (the load is invariant under $h$) gives $\rho(a')+2\rho(c')=l-\rho(b')$. Adding the two and subtracting $\sum_v\rho(v)=l$ gives $\rho(c)+\rho(c')=l$, so $\rho(a)=\rho(a')=\rho(b)=\rho(b')=0$ and $l=2\rho(c)$ is even. Conversely, for even $l$ the pairs $P$ and $hP$, each taken $l/2$ times, form a cover. The multigraph underlying $y^P$ is the union of the spanning trees $\{ab,ab',a'b',bc,b'c'\}$ and $\{ba,a'b,b'a',ca,c'a'\}$. The last statement follows from Proposition <a href="#prop:lcd-ps" data-reference-type="ref" data-reference="prop:lcd-ps">25</a>(a) and (b).

\(c\) Bang-Jensen and Simonsen (arXiv:1203.4705, Theorem 3.1) prove that it is NP-complete to decide whether a digraph with all in- and out-degrees $2$ has an out-branching and an in-branching, both rooted at one given vertex $r$, that share no arc. Such branchings use $2n-2$ of the $2n$ arcs, so trying the $O(n^2)$ choices of the two unused arcs reduces this to deciding whether a $0/1$ load with $2n-2$ arcs is the load of one pair rooted at $r$. To free the root, add ranks $w_1,w_2$ and arcs $rw_1,w_1w_2,w_2r,w_2w_1$. A pair with the new load is rooted at $w_1$ or $w_2$: otherwise $w_1$ needs its only outgoing arc $w_1w_2$ in the in-arborescence and $w_2$ needs the same arc, its only incoming one, in the out-arborescence. With root $w_1$, the arcs at $w_1$ put $rw_1,w_2w_1$ into the in-arborescence and $w_1w_2$ into the out-arborescence, and then $w_2r$ goes to the out-arborescence ($w_2$ already leaves through $w_2w_1$); with root $w_2$, the arcs at $w_2$ put $w_2r,w_2w_1$ into the out-arborescence and $w_1w_2$ into the in-arborescence, and then $rw_1$ goes to the in-arborescence ($w_1$ is already entered through $w_2w_1$). Either way $r$ leaves through $rw_1$ in the in-arborescence and is entered through $w_2r$ in the out-arborescence, so the old arcs form a pair rooted at $r$; conversely such a pair, with $rw_1,w_2w_1$ added to its in-arborescence and $w_1w_2,w_2r$ to its out-arborescence, is a pair rooted at $w_1$. ◻

</div>

<div id="prop:regular-gap" class="proposition">

**Proposition 27** (T58. $D_P$ is not enough under regular symmetry). *PS model. Let $H$ act regularly on the $n$ ranks, and name the ranks by the elements of $H$ (as after Theorem <a href="#thm:regular" data-reference-type="ref" data-reference="thm:regular">32</a>), so that $h\in H$ acts by $u\mapsto hu$. The class of the ordered rank pair $(u,v)$ is then determined by $u^{-1}v$: the classes are $C_g=\{(u,ug):u\in H\}$ for $g\ne1$, each with $n$ members. Suppose that $4\mid n$ and that $H$ is generated by an involution $a$ and an element $b$ of odd order. Call the sets $\{u,ua\}$ *rungs*. (a) There are pairs $P=(R,D)$ in which $R$ and $D$ each consist of $n/2$ arcs of $C_a$ and $n/2-1$ arcs of $C_b$. Every such pair has $y^P=1$ on $C_a$ and $y^P=(n-2)/n$ on $C_b$, so $D_P=n/2$ and $D^\pm_P=n$. (b) Every equal-rate cover of the class of such a pair has a multiple of $n$ pairs, so the fewest is $D^\pm_P=n$, twice $D_P$. The smallest case is $H=A_4$ on $n=12$ ranks, with $a=(12)(34)$ and $b=(123)$: $D_P=6$, but $12$ pairs are needed. So $D_P$ is not enough for every regular, hence not for every transitive, rank symmetry, which P10 asked. $S_4$ on $24$ ranks, with $a=(12)$ and $b=(234)$, is another case. No commutative $H$ qualifies: there an involution and an element of odd order $k$ generate $\mathbb Z_2\times\mathbb Z_k$, whose order $2k$ is not divisible by $4$.*

</div>

<div class="proof">

*Proof.* (a) Consider the digraph on the rungs with an arc from the rung of $x$ to the rung of $xb$ for every rank $x$. It is strongly connected, because every rank is $x$ times a word in $a$ and $b$, multiplying by $a$ stays in the rung and multiplying by $b$ follows an arc. Take a spanning in-arborescence of it rooted at the rung of a rank $r$. In every other rung let $x$ be the rank whose arc it uses, let $x$ point to $xb$ (class $b$) and $xa$ point to $x$ (class $a$, since $(xa)^{-1}x=a$), and let $ra$ point to $r$. Every rank then reaches $r$, so this is an in-arborescence $R$ rooted at $r$ with one arc of class $a$ in each of the $n/2$ rungs and $n/2-1$ arcs of class $b$. Likewise a spanning out-arborescence of the rung digraph rooted at the rung of $r$ gives, in every other rung, the rank $y$ that its arc enters; let $yb^{-1}$ point to $y$, $y$ point to $ya$, and $r$ point to $ra$; this is an out-arborescence $D$ rooted at $r$ with the same counts. For any such pair, $C_a$ holds $n$ of its arcs and $C_b$ holds $n-2$, so $y^P$ is $1$ on $C_a$ and $(n-2)/n$ on $C_b$, and $D_P=n/2$ because $\gcd(n-2,n)=2$. On $C_b$, $y^{\mathrm{in}}=(n/2-1)/n$ in lowest terms, since $n/2-1$ is odd and $\gcd(n/2-1,n)$ divides $\gcd(n/2-1,2)=1$; so $D^\pm_P=n$.

\(b\) Take an equal-rate cover by $l$ pairs. By Proposition <a href="#prop:lcd-ps" data-reference-type="ref" data-reference="prop:lcd-ps">25</a>(a), $l=jn/2$ for an integer $j$, and the pairs have total load $ly^P$: $l$ on every arc of $C_a$, $j(n/2-1)$ on every arc of $C_b$, and nothing elsewhere. In an in-arborescence using only arcs of $C_a$ and $C_b$, the two ranks of a rung not containing the root cannot both leave by their arcs of class $a$, which form a $2$-cycle, so one of them leaves by its arc of class $b$; in an out-arborescence, likewise, one of them is entered by its arc of class $b$. So each of the $2l$ arborescences has at least $n/2-1$ arcs of class $b$, while these arcs carry the total load $n\cdot j(n/2-1)=2l(n/2-1)$. Hence each has exactly $n/2-1$: an in-arborescence rooted at $r$ has in every other rung exactly one rank $x$ (its *exit*) leaving by class $b$, the partner $xa$ points to $x$, and $ra$ points to $r$; an out-arborescence rooted at $r$ has in every other rung exactly one rank $y$ (its *entry*) entered by class $b$, $y$ points to $ya$, and $r$ points to $ra$. Let $\rho(x)$, $\beta(x)$ and $\varepsilon(x)$ be the numbers of pairs of the cover rooted at $x$, of its in-arborescences with exit $x$, and of its out-arborescences with entry $x$. For a rung $\{x,x'\}$, $\beta(x)+\beta(x')=l-\rho(x)-\rho(x')$, since every in-arborescence not rooted in the rung has one exit there. The arc $(x,x')$ of class $a$ is used by the in-arborescences rooted at $x'$ or with exit $x'$, and by the out-arborescences rooted at $x$ or with entry $x$, so $\rho(x')+\beta(x')+\rho(x)+\varepsilon(x)=l$; therefore $\varepsilon(x)=\beta(x)$ at every rank. The arc $(x,xb)$ of class $b$ is used by the in-arborescences with exit $x$ and the out-arborescences with entry $xb$, so $\beta(x)+\beta(xb)=j(n/2-1)$. Along $x,xb,xb^2,\dots$ the value of $\beta$ therefore alternates between $\beta(x)$ and $j(n/2-1)-\beta(x)$, and since the order of $b$ is odd, returning to $x$ gives $2\beta(x)=j(n/2-1)$. As $n/2-1$ is odd, $j$ is even, that is, $n\mid l$. Conversely the $n$ members of the class form a cover (Proposition <a href="#prop:lcd-ps" data-reference-type="ref" data-reference="prop:lcd-ps">25</a>(b)). Finally, $(12)(34)$ and $(123)$ generate $A_4$, and $(12)$ and $(234)$ generate $S_4$. ◻

</div>

# Several symmetric AllReduce sets

Several AllReduce collectives often run at once, for example one per rail (data-parallel groups) or one per server. Let $R_1,\dots,R_K\subseteq V$ ($K\ge2$) be their rank sets, which may overlap; each set reduces its own data. A column is now a pair $(i,T)$ of an index $i$ and a routed tree $T$ on $R_i$ (in PS, a pair on $R_i$), with $A_{e,(i,T)}=A_{e,T}$. A packing $\lambda\ge0$ is feasible if $\sum_{(i,T)}A_{e,T}\lambda_{(i,T)}\le C_e$ for every link $e$, and it gives set $i$ the throughput $\lambda_i=\sum_T\lambda_{(i,T)}$. Let $\mathrm{OPT}_{\mathrm{sum}}=\max\sum_i\lambda_i$ (the total) and $\mathrm{OPT}_{\min}=\max\min_i\lambda_i$ (the slowest set), both over feasible packings.

*Symmetry.* $H$ is now a group of automorphisms (Definition <a href="#def:aut" data-reference-type="ref" data-reference="def:aut">1</a> with $R=\bigcup_iR_i$) that also acts on the indices, $i\mapsto h\cdot i$, with $h(R_i)=R_{h\cdot i}$; when the sets are distinct this action is determined by $h$. It acts on columns by $h(i,T)=(h\cdot i,hT)$, and Lemma <a href="#lem:invariance" data-reference-type="ref" data-reference="lem:invariance">1</a> gives $A_{he,h(i,T)}=A_{e,(i,T)}$. The sets are *symmetric* if $H$ is transitive on the indices: every set is mapped onto every other set by some symmetry. Then $H_1=\{h\in H:h\cdot1=1\}$, the symmetries that map $R_1$ to itself, has $|H|/|H_1|=K$ (orbit–stabilizer) and acts on the routed trees and the logical links of $R_1$; $\mathcal L_{H_1}$ is the set of classes of routed logical links of $R_1$ under $H_1$. Since each set reduces its own data, the logical load of a packing is now indexed by the pairs $(i,\rho)$ of an index and a routed logical link $\rho$ on $R_i$: two sets that share a logical link have separate loads on it. An *equal-rate cover* of a class of columns by $l$ columns is defined as before Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">23</a>, with these pairs in place of the routed logical links.

<div id="thm:multi-obj" class="theorem">

**Theorem 28** (T60. Symmetric sets: one optimum for every objective). *Let the sets be symmetric. (a) For every feasible $\lambda$, $\bar\lambda=\frac1{|H|}\sum_{h\in H}h\lambda$ is feasible, $H$-invariant, has the same total, and gives every set exactly $\frac1K\sum_i\lambda_i$. (b) $\mathrm{OPT}_{\min}=\mathrm{OPT}_{\mathrm{sum}}/K$. Every packing that maximizes the slowest set also maximizes the total and gives every set $\mathrm{OPT}_{\mathrm{sum}}/K$; for every packing $\lambda$ that maximizes the total, $\bar\lambda$ maximizes the slowest set. (A total-maximizing packing itself need not be fair.) (c) More generally, let $f:\mathbb R^K_{\ge0}\to\mathbb R\cup\{-\infty\}$ be concave, nondecreasing in every coordinate, and invariant under the permutations of the indices induced by $H$. Then the largest value of $f(\lambda_1,\dots,\lambda_K)$ over feasible packings is $f(\mathrm{OPT}_{\mathrm{sum}}/K,\dots,\mathrm{OPT}_{\mathrm{sum}}/K)$, attained by $\bar\lambda$ for every total-maximizing $\lambda$. Examples: the total, the slowest set, $\sum_i\log\lambda_i$, and, for equal data $B$ per set and an allocation that does not change with time, the completion time of the slowest set, $\max_iB/\lambda_i$, and the total completion time, $\sum_iB/\lambda_i$ (both minimized, that is, their negatives maximized). (d) Among allocations that change with time, the slowest set still finishes no earlier than $B/\mathrm{OPT}_{\min}$, which $\bar\lambda$ attains. The total completion time can be smaller than $KB/\mathrm{OPT}_{\min}$: if one set alone reaches $\mathrm{OPT}_{\mathrm{sum}}$, running the sets one after another gives $\frac{K(K+1)}2B/\mathrm{OPT}_{\mathrm{sum}}<K^2B/\mathrm{OPT}_{\mathrm{sum}}=KB/\mathrm{OPT}_{\min}$.*

</div>

<div class="proof">

*Proof.* (a) By Lemma <a href="#lem:invariance" data-reference-type="ref" data-reference="lem:invariance">1</a> every $h\lambda$ is feasible with the same total, and the feasible set is convex. In $h\lambda$, set $j$ receives what set $h^{-1}\cdot j$ receives in $\lambda$. As $h$ runs over $H$, $h^{-1}\cdot j$ takes every index exactly $|H|/K$ times (orbit–stabilizer), so $\bar\lambda_j=\frac1K\sum_i\lambda_i$. Invariance is as in Corollary <a href="#cor:sym-opt" data-reference-type="ref" data-reference="cor:sym-opt">2</a>.

\(b\) Every feasible $\lambda$ has $\min_i\lambda_i\le\frac1K\sum_i\lambda_i\le\mathrm{OPT}_{\mathrm{sum}}/K$, and by (a) $\bar\lambda$ attains this when $\lambda$ maximizes the total. If $\lambda$ maximizes the slowest set, then $\sum_i\lambda_i\ge K\,\mathrm{OPT}_{\min}=\mathrm{OPT}_{\mathrm{sum}}$, so it maximizes the total; every $\lambda_i\ge\mathrm{OPT}_{\mathrm{sum}}/K$ while they add up to at most $\mathrm{OPT}_{\mathrm{sum}}$, so all are equal.

\(c\) Write $\pi_h$ for the permutation of coordinates induced by $h$. The throughput vector of $\bar\lambda$ is $\frac1{|H|}\sum_h\pi_h(\lambda_1,\dots,\lambda_K)$, so by concavity and invariance $f(\bar\lambda)\ge\frac1{|H|}\sum_hf(\pi_h\lambda)=f(\lambda)$. By (a) every coordinate of $\bar\lambda$ is $\frac1K\sum_i\lambda_i\le\mathrm{OPT}_{\mathrm{sum}}/K$, and $f$ is nondecreasing, so $f(\lambda)\le f(\mathrm{OPT}_{\mathrm{sum}}/K,\dots,\mathrm{OPT}_{\mathrm{sum}}/K)$, with equality for $\bar\lambda$ when $\lambda$ maximizes the total. The examples are concave because $\lambda\mapsto B/\lambda$ is convex for $\lambda>0$ and a maximum or a sum of convex functions is convex.

\(d\) If every set finishes by time $\tau$, the average of the allocation over $[0,\tau]$ is a feasible packing (convexity) in which every set gets at least $B/\tau$, so $B/\tau\le\mathrm{OPT}_{\min}$. If set $1$ alone reaches $\mathrm{OPT}_{\mathrm{sum}}$, so does every set (apply $h_i$), and running them one at a time they finish at $jB/\mathrm{OPT}_{\mathrm{sum}}$, $j=1,\dots,K$, which add up as stated; the inequality is $K+1<2K$. ◻

</div>

<div id="thm:multi-rlp" class="theorem">

**Theorem 29** (T61. Class-reduced LP for symmetric sets). *Let the sets be symmetric, and let $\mathrm{RLP}^K_H$ be $\mathrm{RLP}_H$ (Definition <a href="#def:rlp" data-reference-type="ref" data-reference="def:rlp">2</a>) with the routed trees on $R_1$ alone as columns and the link classes $\mathcal O_H$ of $H$ as rows: maximize $\sum_T\mu_T$ subject to $\sum_T\bar A_{o,T}\mu_T\le|o|C_o$ for every $o$. Its expansion $\Phi(\mu)=\sum_T\mu_T\frac1{|H|}\sum_{h\in H}\delta_{h(1,T)}$ puts trees on every set. (a) $\mathrm{OPT}(\mathrm{RLP}^K_H)=\mathrm{OPT}_{\mathrm{sum}}$. For feasible $\mu$, $\Phi(\mu)$ is a feasible packing with total $\sum_T\mu_T$, it loads every link $e$ by exactly $\sum_T\mu_T\bar A_{o(e),T}/|o(e)|$, and it gives every set exactly $\frac1K\sum_T\mu_T$. So an optimum of $\mathrm{RLP}^K_H$ gives every set $\mathrm{OPT}_{\min}$ and is optimal for every objective of Theorem <a href="#thm:multi-obj" data-reference-type="ref" data-reference="thm:multi-obj">28</a>(c). (b) Algorithm 1 of \[DC\] on $\mathrm{RLP}^K_H$ runs at most $m_H\lceil\epsilon^{-1}(1+\log_{1+\epsilon}m_H)\rceil$ iterations and returns $\hat\mu$ such that $\Phi(\hat\mu)$ is feasible and gives every set at least $(1-\epsilon)^2\mathrm{OPT}_{\min}$. Its oracle is DualColl’s unchanged oracle with participating ranks $R_1$ and prices $y_e=\eta_{o(e)}$ on all links. So each iteration returns one representative tree on $R_1$, which stands for its symmetric trees on $R_1$ and on every other set; neither the number of rows nor the oracle grows with $K$. (c) The same holds for PS pairs.*

</div>

<div class="proof">

*Proof.* (a) For a column $x=(i,T)$ and $h\in H$, $\bar A_{o,hx}=\sum_{e\in o}A_{h^{-1}e,x}=\bar A_{o,x}$ because $h^{-1}$ permutes $o$, and $\Phi(\delta_{hx})=\Phi(\delta_x)$ because $h'\mapsto h'h$ permutes $H$. Summing the constraints of a feasible packing $\lambda$ over the links of each class gives $\sum_x\bar A_{o,x}\lambda_x\le|o|C_o$; moving every column $(i,T)$ to $h(i,T)=(1,hT)$ for some $h$ with $h\cdot i=1$ changes neither the coefficients nor the total, so $\mathrm{RLP}^K_H$ has a feasible point of value $\sum_i\lambda_i$, and $\mathrm{OPT}(\mathrm{RLP}^K_H)\ge\mathrm{OPT}_{\mathrm{sum}}$. Conversely, the proof of Lemma <a href="#lem:even" data-reference-type="ref" data-reference="lem:even">3</a> uses only $A_{e,hx}=A_{h^{-1}e,x}$, so $\Phi(\delta_{(1,T)})$ loads every $e\in o$ by $\bar A_{o,T}/|o|$, and $\Phi(\mu)$ is feasible with total $\sum_T\mu_T$ as in Theorem <a href="#thm:reduced" data-reference-type="ref" data-reference="thm:reduced">4</a>. In $\Phi(\delta_{(1,T)})$ set $i$ receives $|\{h:h\cdot1=i\}|/|H|=1/K$. The last sentence is Theorem <a href="#thm:multi-obj" data-reference-type="ref" data-reference="thm:multi-obj">28</a>.

\(b\) $\mathrm{RLP}^K_H$ is a packing LP with $m_H$ rows. Regrouping as in Theorem <a href="#thm:reduced-oracle" data-reference-type="ref" data-reference="thm:reduced-oracle">5</a>, $\sum_o\eta_o\bar A_{o,T}=\sum_ey_eA_{e,T}$, which \[DC\]’s oracle minimizes over the routed trees on $R_1$, so the argument of Theorem <a href="#thm:sym-gk" data-reference-type="ref" data-reference="thm:sym-gk">7</a> applies, and by (a) every set receives $\frac1K\sum_T\hat\mu_T\ge(1-\epsilon)^2\mathrm{OPT}_{\mathrm{sum}}/K$.

\(c\) Lemma <a href="#lem:invariance" data-reference-type="ref" data-reference="lem:invariance">1</a> covers pairs, and the rest is unchanged. ◻

</div>

<div id="thm:multi-lcd" class="theorem">

**Theorem 30** (T62. LCD repacking for symmetric sets). *Let the sets be symmetric, let $T$ be a routed tree on $R_1$, and give its class the rate $\mu$, that is, take $\Phi(\mu\delta_T)$. For every set $i$ fix $h_i\in H$ with $h_i\cdot1=i$. (a) *Equal parts.* Every set receives exactly $\mu/K$. The part on $R_1$ is $\frac\mu K\cdot\frac1{|H_1|}\sum_{g\in H_1}\delta_{gT}$, the single-set expansion of $T$ under $H_1$, with logical load $\frac\mu Ky^{T,1}$, where $y^{T,1}_\rho=\nu_{d(\rho)}(T)/|d(\rho)|$ over the classes $d\in\mathcal L_{H_1}$. The part on $R_i$ is the image of the part on $R_1$ under $h_i$. (b) Let $D^1_T$ be the least common denominator of the fractions $\nu_d(T)/|d|$, $d\in\mathcal L_{H_1}$ (the LCD number of Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">23</a> for $T$ under $H_1$). The class of $(1,T)$ has an equal-rate cover by $l$ columns if and only if $l=Km$ with $D^1_T\mid m$; then every set has exactly $m$ of them. A cover by $KD^1_T$ trees: pack $D^1_T$ edge-disjoint spanning trees $T_1,\dots,T_{D^1_T}$ of the multigraph on $R_1$ with $D^1_Ty^{T,1}_\rho$ copies of each $\rho$ (Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">23</a>(b)), give set $i$ the trees $h_iT_1,\dots,h_iT_{D^1_T}$, and give all of them the rate $\mu/(KD^1_T)$. It has exactly the physical loads of $\Phi(\mu\delta_T)$, and $D^1_T$ divides $|H_1\cdot T|=|H\cdot(1,T)|/K$. (c) If $\mathrm{RLP}^K_H$ has an optimum on one representative $T^\star$, then instantiating these $KD^1_{T^\star}$ trees once each (a repeated tree as separate copies) gives, under tree-coupled max-min fairness, exactly $\mathrm{OPT}_{\mathrm{sum}}/(KD^1_{T^\star})$ per tree and exactly $\mathrm{OPT}_{\min}$ to every set. (d) Under PS the same holds for a pair $P$ on $R_1$, with the denominators $D^1_P\mid D^{\pm,1}_P$ of Proposition <a href="#prop:lcd-ps" data-reference-type="ref" data-reference="prop:lcd-ps">25</a> under $H_1$: an equal-rate cover of the class of $(1,P)$ has the same number $m$ of pairs on every set, and $D^1_P\mid m$; $m=D^{\pm,1}_P$ always works, and so does $m=D^1_P$ when $y^P$ is direction-symmetric (symmetric pairs). In general the fewest $m$ is the least multiple of $D^1_P$ for which the load of the part on $R_1$ splits into $m$ pairs, which can exceed $D^1_P$ (Propositions <a href="#prop:pair-split" data-reference-type="ref" data-reference="prop:pair-split">26</a>(b) and <a href="#prop:regular-gap" data-reference-type="ref" data-reference="prop:regular-gap">27</a>, on two copies of their networks joined by one link, one set on each copy).*

</div>

<div class="proof">

*Proof.* (a) $h(1,T)$ lies on set $h\cdot1$, and $\{h:h\cdot1=i\}=h_iH_1$ has $|H_1|=|H|/K$ elements. So the part of $\Phi(\mu\delta_T)=\frac\mu{|H|}\sum_h\delta_{h(1,T)}$ on set $i$ is $\frac\mu{|H|}\sum_{g\in H_1}\delta_{h_ig(1,T)}$: it has total $\mu/K$, it is the image under $h_i$ of the part on set $1$, and for $i=1$ it equals $\frac\mu K\cdot\frac1{|H_1|}\sum_{g\in H_1}\delta_{gT}$, whose logical load is $\frac\mu Ky^{T,1}$ by Lemma <a href="#lem:xload" data-reference-type="ref" data-reference="lem:xload">20</a> for $H_1$ on $R_1$.

\(b\) Give the $l$ columns of an equal-rate cover the rate $\mu/l$. Only the columns on set $i$ load the pairs $(i,\rho)$, so they alone reproduce the part on set $i$. Every tree on $R_i$ has $|R_i|-1=|R_1|-1$ logical links, and the part on set $i$ has total logical load $\frac\mu K(|R_1|-1)$ (by (a), as $\sum_\rho y^{T,1}_\rho=|R_1|-1$), so every set has $m=l/K$ columns. Those on $R_1$ satisfy $\frac\mu l\sum_j\mathbf 1_{T_j}=\frac\mu Ky^{T,1}$, that is, $\frac1m\sum_j\mathbf 1_{T_j}=y^{T,1}$: they form an equal-rate cover of the class of $T$ under $H_1$ by $m$ trees, so $D^1_T\mid m$ by Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">23</a>(a). Conversely, by Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">23</a>(b) the trees $T_j$ use every edge of the multigraph once, so $\sum_j\mathbf 1_{T_j}=D^1_Ty^{T,1}$, and at rate $\mu/(KD^1_T)$ they reproduce the logical load of the part on $R_1$; by Lemma <a href="#lem:invariance" data-reference-type="ref" data-reference="lem:invariance">1</a> the trees $h_iT_j$ reproduce the part on set $i$. The physical load is the sum over all sets and routed logical links of rate times the route’s use of the link, so it is the same as that of $\Phi(\mu\delta_T)$. For larger multiples of $D^1_T$ repeat the trees. Divisibility is Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">23</a>(c) for $H_1$, and $|H\cdot(1,T)|=K|H_1\cdot T|$ by (a).

\(c\) As in Theorem <a href="#thm:mmf-exact" data-reference-type="ref" data-reference="thm:mmf-exact">14</a>: the equal allocation is feasible by (b), so by \[DC\]’s max-min lower bound lemma every tree gets at least $\mathrm{OPT}_{\mathrm{sum}}/(KD^1_{T^\star})$; the total of a feasible allocation is at most $\mathrm{OPT}_{\mathrm{sum}}$, so every tree gets exactly that, and the $D^1_{T^\star}$ trees of each set give it $\mathrm{OPT}_{\mathrm{sum}}/K=\mathrm{OPT}_{\min}$.

\(d\) Parts (a) and (b) use only Lemma <a href="#lem:invariance" data-reference-type="ref" data-reference="lem:invariance">1</a>, which covers pairs, and Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">23</a> for $H_1$ on $R_1$; replace the latter by Proposition <a href="#prop:lcd-ps" data-reference-type="ref" data-reference="prop:lcd-ps">25</a> and Proposition <a href="#prop:pair-split" data-reference-type="ref" data-reference="prop:pair-split">26</a>(b) for $H_1$ on $R_1$, and map the pairs to the other sets by the $h_i$. ◻

</div>

<div id="rem:multi" class="remark">

**Remark 8** (What the repacking needs; an example). LCD repacking for $K$ symmetric sets needs the counts $\nu_d(T)$ over the classes of logical links of $R_1$ under $H_1$ (these are the classes of the pairs $(1,\rho)$ under $H$), one packing of $D^1_T$ spanning trees on $R_1$, and one symmetry $h_i$ per set. The classes of logical links under all of $H$, ignoring the sets, can be coarser when the sets overlap: on a single switch with the $6$ cyclic windows $\{j,j+1,j+2,j+3\}$ of $6$ ranks under the dihedral group and $R_1=\{0,1,2,3\}$, the logical links $\{0,1\}$ and $\{1,2\}$ are symmetric, but $H_1=\{1,\ x\mapsto3-x\}$ keeps them apart; and coarser classes can overload links (Remark <a href="#rem:lcd-search" data-reference-type="ref" data-reference="rem:lcd-search">5</a>). Example: $S$ servers of $g$ GPUs, an NVLink switch in every server, one uplink of capacity $C_{\mathrm{up}}$ from every NVLink switch to a core switch, and the $g$ rails (GPU $j$ of every server) as the sets; $H$ rotates the GPU index and the servers, so $H_1$ rotates the servers. Every logical link of a rail crosses two uplinks in each direction, so $\mathrm{OPT}_{\mathrm{sum}}=SC_{\mathrm{up}}/(2(S-1))$ when the NVLink links are fast, and every rail gets $\mathrm{OPT}_{\mathrm{sum}}/g$. A star on one rail has $D^1_T=S/\gcd(S,2)$, so for even $S$ LCD uses $gS/2$ trees, $S/2$ per rail, instead of the $gS$ trees of the class. One rail alone can saturate every uplink, so a total-maximizing packing may give everything to one rail, and Theorem <a href="#thm:multi-obj" data-reference-type="ref" data-reference="thm:multi-obj">28</a>(d) applies: with $S=g=4$, running the rails one after another finishes them in $15B$ in total instead of $24B$, where $B$ is the data per rail and $C_{\mathrm{up}}=1$.

</div>

<div class="remark">

**Remark 9** (Sets that are not all symmetric). If the sets fall into several classes, Theorem <a href="#thm:multi-obj" data-reference-type="ref" data-reference="thm:multi-obj">28</a> fails. On the path $a\text{--}b\text{--}c$ of three ranks with links of capacity $1$ and the sets $\{a,b\}$, $\{b,c\}$, $\{a,c\}$, the links $ab$ and $bc$ give $\lambda_{ab}+\lambda_{ac}\le1$ and $\lambda_{bc}+\lambda_{ac}\le1$, so the only packing that maximizes the total (value $2$) gives $\{a,c\}$ nothing, while the slowest set gets at most $\frac12$ (total $\frac32$). The reduction of Theorem <a href="#thm:multi-rlp" data-reference-type="ref" data-reference="thm:multi-rlp">29</a> then needs one reference set per class of sets, and the total and the slowest set are different LPs; we have not worked this case out.

</div>

# A faster oracle from class counts

Under class-tied prices every rank pair has a minimum-cost route, and symmetric pairs have equal minimum cost. Let $\mathcal C_H$ be the set of *pair classes* (classes of unordered rank pairs), $p_H=|\mathcal C_H|$. For $c\in\mathcal C_H$ let $W_c$ be the common projected weight of its pairs, fix a minimum-cost route of one representative pair, route every other pair of $c$ along an image of it (images of a minimum-cost route are minimum-cost by Theorem <a href="#thm:proj" data-reference-type="ref" data-reference="thm:proj">8</a>), and let $a_o(c)$ be the class-load vector of these routes (the same for all of them, Lemma <a href="#lem:counts" data-reference-type="ref" data-reference="lem:counts">19</a>). If several minimum-cost routes tie, any fixed choice works. For a set $\mathcal S$ of pair classes, $\kappa(\mathcal S)$ is the number of connected components of the graph on $R$ whose edges are all pairs in the classes of $\mathcal S$.

<div id="thm:class-kruskal" class="theorem">

**Theorem 31** (T26. Class-by-class Kruskal). *Order the pair classes $c_1,\dots,c_{p_H}$ by nondecreasing $W_c$ (ties arbitrary) and let $\kappa_j=\kappa(\{c_1,\dots,c_j\})$, $\kappa_0=n$. Then some minimum spanning tree of the projected graph uses exactly $\nu_{c_j}=\kappa_{j-1}-\kappa_j$ pairs of class $c_j$, its cost is $\sum_j\nu_{c_j}W_{c_j}$, and its column in $\mathrm{RLP}_H$ is $\bar A_o=\sum_j\nu_{c_j}a_o(c_j)$. Hence the oracle for $\mathrm{RLP}_H$ needs only one weight and one route per pair class and the component counts $\kappa_j$; it never builds the $n^2$ projected graph or an explicit tree. The counts $\kappa_j$ can always be maintained by union–find, adding all pairs of each scanned class ($O(n^2\alpha(n))$ in the worst case, stopping once $\kappa_j=1$); Theorem <a href="#thm:regular" data-reference-type="ref" data-reference="thm:regular">32</a> computes them much faster when the rank symmetry is regular.*

</div>

<div class="proof">

*Proof.* Run Kruskal with the pairs listed class by class in the order above. Kruskal returns a minimum spanning tree for any tie order. A pair is added iff it joins two components, so while scanning class $c_j$ the number of added pairs equals the drop in the number of components; after the scan the components are exactly those of the graph of all pairs in $c_1,\dots,c_j$, i.e. $\kappa_j$. The cost and the column follow from Lemma <a href="#lem:counts" data-reference-type="ref" data-reference="lem:counts">19</a>, routing each added pair along an image of its class’s minimum-cost route. ◻

</div>

<div id="thm:regular" class="theorem">

**Theorem 32** (T27. Near-linear oracle for regular rank symmetry). *Suppose $H$ acts on $R$ through a group $A$ with $|A|=n$ acting regularly (identify rank $x\cdot u_0$ with $x\in A$). Then: (a) the pair classes are $\{a,a^{-1}\}$, $a\ne e$, and $W_a=d_y(e,a)+d_y(e,a^{-1})$, so one Dijkstra (or PS sweep) from $u_0$ gives all $W_c$; (b) after adding classes $a_1,\dots,a_j$ the components are the left cosets of $\langle a_1,\dots,a_j\rangle$, so $\kappa_j=n/|\langle a_1,\dots,a_j\rangle|$; (c) at most $\log_2n$ classes have $\nu_c>0$; (d) one oracle call costs $O((|E|+N)\log N+N\log n+n\log^2n)$ group operations ($O(n\log n)$ for the last term when $A$ is abelian), instead of $O((|E|+N)\log N+n^2)$ (T11) and DualColl’s $O(n(|E|+N)\log N+n^2)$.*

</div>

<div class="proof">

*Proof.* (a) The class of $\{e,a\}$ is $\{\{x,xa\}:x\in A\}$, which contains $\{a,e\}=\{a,a\cdot a^{-1}\}$, so $a$ and $a^{-1}$ give the same class and nothing else does. $d_y(a,e)=d_y(a^{-1}a,a^{-1})=d_y(e,a^{-1})$ by invariance (Theorem <a href="#thm:proj" data-reference-type="ref" data-reference="thm:proj">8</a>). (b) The graph with edges $\{x,xa_i\}$ connects $x$ exactly to $x\langle a_1,\dots,a_j\rangle$. (c) $\nu_{c_j}>0$ iff the subgroup grows, and by Lagrange it then at least doubles. (d) Sorting $p_H\le n-1$ classes costs $O(n\log n)$. Keep the current subgroup as a bitmap: testing $a_j\in S$ is $O(1)$; when it fails, compute $\langle S,a_j\rangle$ by breadth-first closure under the at most $\log_2n+1$ generators collected so far, $O(n\log n)$ (abelian: union of the cosets $S+ia_j$, $O(n)$), and this happens at most $\log_2 n$ times. Reading the routes of the $\le\log_2n$ used classes costs $O(N\log n)$. Stop as soon as $\kappa_j=1$. ◻

</div>

<div class="remark">

**Remark 10** (T27 in plain terms). *Symmetries form a group.* Doing one symmetry after another is a symmetry, undoing a symmetry is a symmetry, and “do nothing” is one. That is all “group” means here.

*Acting regularly on the ranks* means: for any two ranks $u,v$ there is exactly one symmetry (as a permutation of the ranks) taking $u$ to $v$. Then we can name each rank by that unique symmetry from a fixed rank $u_0$, and every symmetry becomes a “shift” of these names. Ring with rotations: rank $u$ is “rotate by $u$”, names are $\mathbb Z_n$, and symmetries are $x\mapsto x+s$. Torus with translations: names $(i,j)\in\mathbb Z_k^2$. Hypercube: bit strings, symmetries $x\mapsto x\oplus s$. Fat-tree: (pod, edge index, host index) with cyclic shifts. Not regular: the ring with rotations *and* reflections, since both a rotation and a reflection take $0$ to $3$.

*Pair classes are differences.* The class of the pair $\{0,a\}$ is everything a shift can turn it into, $\{x,x+a\}$ for all $x$: all pairs at “difference” $\pm a$.

*Components are cosets.* After adding the classes $\pm a_1,\dots,\pm a_j$, rank $x$ is joined to $x\pm a_i$, hence by paths to $x+s$ for every $s$ that is a sum of $\pm a_i$’s. These sums form the *subgroup generated* by $a_1,\dots,a_j$, written $\langle a_1,\dots,a_j\rangle$ (closed under adding and negating). So the component of $x$ is $x+\langle a_1,\dots,a_j\rangle$, a *coset*. All cosets have the same size $|\langle a_1,\dots,a_j\rangle|$ and split the $n$ ranks, so there are $\kappa_j=n/|\langle a_1,\dots,a_j\rangle|$ components.

*Example* ($n=12$ ring, rotations). Add $\pm4$: $\langle4\rangle=\{0,4,8\}$, so the components are $\{0,4,8\}$, $\{1,5,9\}$, $\{2,6,10\}$, $\{3,7,11\}$ and $\kappa=12/3=4$, so the MST takes $12-4=8$ links of class $\pm4$. Add $\pm6$: $\langle4,6\rangle=\{0,2,\dots,10\}$, $\kappa=2$ (evens, odds), 2 more links. Add $\pm3$: $\langle4,6,3\rangle=\mathbb Z_{12}$, $\kappa=1$, 1 more link; total $8+2+1=11=n-1$. Any further class adds nothing.

*Why at most $\log_2n$ classes are used.* A class contributes links only if it enlarges the subgroup; subgroup sizes divide $n$ (Lagrange), so each enlargement at least doubles the size.

</div>

<div id="cor:fast-total" class="corollary">

**Corollary 33** (T28. Total runtime with the fast oracle). *Under the hypothesis of Theorem <a href="#thm:regular" data-reference-type="ref" data-reference="thm:regular">32</a>, symmetric DualColl reaches $(1-\epsilon)^2\mathrm{OPT}$ in $O\!\left(\frac{m_H(1+\log m_H)}{\epsilon^2}\bigl[(|E|+N)\log N+n\log^2n\bigr]\right)$, returning representatives as count vectors (realized as explicit trees, or repacked by Theorem <a href="#thm:repack" data-reference-type="ref" data-reference="thm:repack">21</a>, only once at the end). Examples with regular rank symmetry: rings ($\mathbb Z_n$), tori ($\mathbb Z_k^2$), hypercubes ($\mathbb Z_2^d$), single switch ($\mathbb Z_n$), $k$-ary fat-tree ($\mathbb Z_k\times\mathbb Z_{k/2}^2$ on hosts). For the fat-tree, $m_H=6$ and $|E|,N=\Theta(n)$, so this is $O(n\log^2n/\epsilon^2)$ versus DualColl’s $O(n^3\log^2 n/\epsilon^2)$.*

</div>

<div class="proof">

*Proof.* Theorem <a href="#thm:sym-gk" data-reference-type="ref" data-reference="thm:sym-gk">7</a> with the oracle of Theorems <a href="#thm:class-kruskal" data-reference-type="ref" data-reference="thm:class-kruskal">31</a> and <a href="#thm:regular" data-reference-type="ref" data-reference="thm:regular">32</a>; the price update touches $m_H$ classes and the column has $\le\log_2n$ nonzero terms, both within the bracket since $m_H\le|E|$. For the fat-tree, DualColl’s bound is $\frac{|E|\log|E|}{\epsilon^2}\cdot n(|E|+N)\log N=\Theta(n\log n)\cdot\Theta(n^2\log n)/\epsilon^2$. ◻

</div>

# How many trees are needed under packet spraying?

In the PS model a column is a pair $P=(R_{\mathrm{in}},D_{\mathrm{out}})$ determined by its directed logical links, i.e. by ordered rank pairs: the routing fractions $p_e(F)$ are fixed by the topology. Let $H_R$ be the permutation group that $H$ induces on the ranks, and $K$ the symmetries that fix every rank (so $|H_R|=|H|/|K|$). The question is whether the logical load $x$ of an RLP solution can be covered exactly by far fewer than $L_x$ pairs ($L_x$ can be $\Theta(n^2)$).

<div id="thm:ps-class" class="theorem">

**Theorem 34** (T30. PS tree classes have at most $|H_R|$ members). *In the PS model, $kP=P$ for every $k\in K$, so every class of symmetric pairs has at most $|H_R|$ members. Combined with Theorem <a href="#thm:sparsify" data-reference-type="ref" data-reference="thm:sparsify">15</a>, any solution of $\mathrm{RLP}_H$ (in particular the GK output of Theorem <a href="#thm:sym-gk" data-reference-type="ref" data-reference="thm:sym-gk">7</a>) can be realized with at most $m_H\cdot|H_R|$ pairs, without loss. If $H_R$ acts regularly on the ranks ($|H_R|=n$) this is at most $m_H\,n$: for the $k$-ary fat-tree ($m_H=6$) at most $6n$; for the torus with translations ($m_H=4$) at most $4n$.*

</div>

<div class="proof">

*Proof.* $k$ fixes every rank, so it maps each directed logical link $(u,v)$ to itself, hence fixes $R_{\mathrm{in}}$ and $D_{\mathrm{out}}$. The class $H\cdot P$ is therefore the image of $H_R$ acting on $P$, of size at most $|H_R|$. Sparsify to at most $m_H$ representatives (Theorem <a href="#thm:sparsify" data-reference-type="ref" data-reference="thm:sparsify">15</a>) and expand each. ◻

</div>

<div id="lem:ps-count" class="lemma">

**Lemma 35** (T31. Counting lower bound). *Any exact cover of $x$ by pairs uses at least $L_x/(2(n-1))\le n/2$ pairs. So counting alone never forces more than $n/2$; a $\Theta(n^2)$ lower bound must come from somewhere else.*

</div>

<div class="proof">

*Proof.* A pair has $2(n-1)$ directed logical links, every loaded link must be in some pair, and $L_x\le n(n-1)$. ◻

</div>

<div id="thm:ps-lb" class="theorem">

**Theorem 36** (T32. Weak symmetry can force $\Theta(n^2)$ trees). *Let the physical network be the complete graph on $n\ge4$ ranks (no switches, every pair joined by a full-duplex link), so every logical link is routed on its direct link in both models. Let $H$ be any group of rank permutations, and let $d_H$ be the number of classes of symmetric undirected links. For almost every choice of $H$-invariant capacities in a neighbourhood of the uniform capacities, *every* optimal packing (PS pairs or SR trees) uses at least $d_H$ trees. In particular:*

- *$H=\{\mathrm{id}\}$: $d_H=n(n-1)/2$;*

- *$H=\{\mathrm{id},\ u\mapsto-u \bmod n\}$ ($n$ odd, a nontrivial symmetry): $d_H=(n^2-1)/4$;*

- *$H=\mathbb Z_n$ (rotations): $d_H=\lfloor n/2\rfloor$, so only a linear bound.*

*Hence the hypothesis “symmetry always allows $o(n^2)$ trees” is false for weak symmetry; any $o(n^2)$ statement must assume enough symmetry (e.g. few link classes).*

</div>

<div class="proof">

*Proof.* *All links saturated.* A PS pair uses exactly $2(n-1)$ arcs (an SR tree likewise, $n-1$ links in each direction), so summing the capacity constraints gives $\mathrm{OPT}\le\Lambda:=\sum_eC_e/(2(n-1))$, with equality iff every arc is saturated, i.e. iff the optimal packing satisfies $\sum_P\lambda_Pv_P=C$, where $v_P=\mathbf 1_{R_{\mathrm{in}}}+\mathbf 1_{D_{\mathrm{out}}}$. This is attainable iff $C/\Lambda\in Q:=\mathrm{conv}\{v_P\}$.

*$Q$ contains a neighbourhood of the uniform vector.* All $v_P$ have coordinate sum $2(n-1)$. Start from the pair of stars at root $r$ ($u\to r$ and $r\to u$ for all $u$). Re-hanging one out-arc $r\to v$ as $w\to v$ changes $v_P$ by $e_{(w,v)}-e_{(r,v)}$; re-hanging one in-arc $u\to r$ as $u\to w$ changes it by $e_{(u,w)}-e_{(u,r)}$. Chaining such moves (possible for $n\ge4$) gives $e_a-e_b$ for any two arcs, so the affine hull of $Q$ is the whole hyperplane of coordinate sum $2(n-1)$. The average of all vertices of $Q$ is invariant under all rank permutations, which are transitive on arcs, so it is the uniform vector $\bar u$; the average of all vertices lies in the relative interior. Hence there is a neighbourhood $U$ of $\bar u$ in that hyperplane with $U\subseteq Q$, and for capacities $C$ with $C/\Lambda\in U$ every optimal packing satisfies $\sum_P\lambda_Pv_P=C$ exactly. (SR: the same argument with spanning-tree vectors on undirected links.)

*Genericity.* Let $F$ be the space of capacity vectors that are $H$-invariant and equal in both directions; $\dim F=d_H$. If $C=\sum_{P\in S}\lambda_Pv_P$ with $|S|<d_H$, then $C$ lies in $\mathrm{span}\{v_P:P\in S\}\cap F$, a subspace of dimension $<d_H$. There are finitely many sets $S$, so these $C$ form a measure-zero subset of $F$. Every other $C\in F$ with $C/\Lambda\in U$ needs at least $d_H$ pairs.

*Counting $d_H$.* Trivial group: all $\binom n2$ links. Reflection with $n$ odd: it fixes the $(n-1)/2$ links $\{u,-u\}$ and pairs up the remaining $\binom n2-\frac{n-1}2$ links, giving $\frac{(n-1)^2}{4}+\frac{n-1}{2}=\frac{n^2-1}{4}$ classes. Rotations: links are classified by chord length, $\lfloor n/2\rfloor$ classes. ◻

</div>

<div class="remark">

**Remark 11**. Theorems <a href="#thm:ps-class" data-reference-type="ref" data-reference="thm:ps-class">34</a> and <a href="#thm:ps-lb" data-reference-type="ref" data-reference="thm:ps-lb">36</a> bracket the answer by the amount of symmetry. With rich symmetry (rank-regular, few link classes) $O(m_Hn)$ pairs suffice, far below $L_x$. With weak symmetry, $\Theta(n^2)$ can be unavoidable. The open middle case is rank-regular symmetry with many link classes, e.g. the complete graph with circulant capacities: there T30 gives $\lfloor n/2\rfloor\cdot n\approx n^2/2$ while T32 gives only $\lfloor n/2\rfloor$. Theorems <a href="#thm:circ-cover" data-reference-type="ref" data-reference="thm:circ-cover">38</a>–<a href="#thm:coset-lb" data-reference-type="ref" data-reference="thm:coset-lb">41</a> below settle this case: near-uniform circulant loads are covered by at most $7n-10$ pairs for every $n$; for prime $n$ every circulant load is covered by at most $2n-3$ pairs; for composite $n$ a tight cut between cosets forces at least $n^2/(2p)$ pairs ($p$ the smallest prime factor), $\Theta(n^2)$ for even $n$. So rank-regular symmetry alone does not give $o(n^2)$.

</div>

## Near-uniform circulant loads need only $O(n)$ pairs

The test case of P6 is the complete graph with $H\supseteq\mathbb Z_n$ (rotations $u\mapsto u+1$) and generic near-uniform circulant capacities, where every optimal packing has logical load $x=C$ (proof of Theorem <a href="#thm:ps-lb" data-reference-type="ref" data-reference="thm:ps-lb">36</a>). Here the logical-link classes are the *chord classes* $D_d=\{\{u,u+d\}:u\in\mathbb Z_n\}$, $d=1,\dots,\lfloor n/2\rfloor$, so $x$ is constant on each $D_d$ in both directions. Theorem <a href="#thm:circ-cover" data-reference-type="ref" data-reference="thm:circ-cover">38</a> shows that every such $x$ near the uniform load is covered exactly by at most $7n-10$ pairs, none of them symmetric. Hence in this family the $\Theta(n^2)$ alternative of P6 is ruled out, and Lemma <a href="#lem:dH" data-reference-type="ref" data-reference="lem:dH">37</a> shows that the saturation-plus-dimension argument of Theorem <a href="#thm:ps-lb" data-reference-type="ref" data-reference="thm:ps-lb">36</a> can never give more than $n-1$ for any rank-transitive symmetry of the complete graph.

Throughout this subsection the physical network is the complete graph on $R=\mathbb Z_n$ with direct links, $n\ge4$, so a routed logical link is an unordered pair $\{u,v\}$ with its two direct arcs, and we identify a spanning tree $T$ with its indicator $\mathbf 1_T\in\mathbb R^{\binom n2}$. For a spanning tree $T$ let $P(T)$ be the PS pair whose in- and out-arborescence are both $T$ (any root): it loads every arc of $T$ once in each direction and no other arc, so $\mathbf 1_{P(T)}$ is $\mathbf 1_T$ in both directions.

<div id="lem:dH" class="lemma">

**Lemma 37** (T35. Rank-transitive symmetry of $K_n$ has at most $n-1$ link classes). *If $H$ acts transitively on the $n$ ranks of the complete graph, then the number $d_H$ of classes of symmetric undirected links is at most $n-1$. Consequently the genericity argument of Theorem <a href="#thm:ps-lb" data-reference-type="ref" data-reference="thm:ps-lb">36</a> (“the load lies in a $d_H$-dimensional space, so generic loads need $\ge d_H$ trees”) cannot force more than $n-1$ trees under rank-transitive symmetry.*

</div>

<div class="proof">

*Proof.* Every undirected link $\{u,v\}$ is symmetric to a link at rank $0$: pick $h\in H$ with $h(u)=0$. So every class contains one of the $n-1$ links at $0$. ◻

</div>

<div id="thm:circ-cover" class="theorem">

**Theorem 38** (T36. Near-uniform circulant loads are covered by $7n-10$ pairs). *Let $n\ge4$. There is an explicit family $\mathcal F_n$ of at most $7n-10$ spanning trees of $K_n$ and a number $\eta_n>0$ with the following property. Let $x$ be any logical load that is constant on each chord class and in both directions, $x_{(u,v)}=x_{(v,u)}=c_{d(u,v)}$ with $d(u,v)=\min(v-u,u-v)\bmod n$, and let $\bar c$ be the average of the $c_d$ over the $\binom n2$ links. If $|c_d-\bar c|\le\eta_n\bar c$ for all $d$, then there are weights $w_T\ge0$, $T\in\mathcal F_n$, with $$\sum_{T\in\mathcal F_n}w_T\,\mathbf 1_{P(T)}=x .$$ In particular, in the PS test case of P6 (complete graph, $H\supseteq\mathbb Z_n$, $H$-invariant capacities $C$ in the neighbourhood of uniform where Theorem <a href="#thm:ps-lb" data-reference-type="ref" data-reference="thm:ps-lb">36</a> forces $x=C$, intersected with the neighbourhood $|C_d-\bar C|\le\eta_n\bar C$), *every* optimal packing’s logical load is covered by at most $7n-10=O(n)$ pairs, which by Theorem <a href="#thm:repack" data-reference-type="ref" data-reference="thm:repack">21</a> form an optimal packing with the same physical loads.*

</div>

<div class="proof">

*Proof.* Write $e_{uv}$ for the unit vector of link $\{u,v\}$ (indices mod $n$), $s_r=\mathbf 1_{\mathrm{star}(r)}=\sum_{u\ne r}e_{ru}$, $J=\sum_{d}\mathbf 1_{D_d}$ the all-ones vector, and $h=\lfloor n/2\rfloor$. We exhibit $\mathcal F_n$, prove that (i) every $\mathbf 1_{D_d}$ lies in $\mathrm{span}\{\mathbf 1_T:T\in\mathcal F_n\}$ and (ii) $J=\sum_{T\in\mathcal F_n}\beta_T\mathbf 1_T$ with every $\beta_T>0$, and then conclude by perturbation.

*The family.* It has three parts.

- *Stars:* $\mathrm{star}(r)$, $r\in\mathbb Z_n$ ($n$ trees).

- *Exchange trees:* for $v=1,\dots,n-2$, $$\begin{aligned}
  t_v&=\mathrm{star}(0)-\{0,v{+}1\}+\{v,v{+}1\}, &
  b'_v&=\mathrm{star}(v)-\{v,v{+}1\}+\{0,v{+}1\},\\
  t'_v&=\mathrm{star}(0)-\{0,v\}+\{v,v{+}1\}, &
  b_v&=\mathrm{star}(v{+}1)-\{v,v{+}1\}+\{0,v\}.
  \end{aligned}$$ Each is a star with one leaf re-hung to another leaf, hence a spanning tree ($4(n-2)$ trees). They satisfy $$\label{eq:exch}
  t_v+b'_v=s_0+s_v,\qquad t'_v+b_v=s_0+s_{v+1},\qquad
  t'_v-t_v=e_{0v}-e_{0,v+1}.$$

- *Chord trees:* for each $\delta\in\{1,\dots,n-1\}$ with $2\delta\ne n$ let $g=\gcd(\delta,n)$. The chord graph $D_\delta$ ($=D_{n-\delta}$) is the disjoint union of the $g$ cycles $Z_j=(j,j+\delta,j+2\delta,\dots)$, $j=0,\dots,g-1$, each of length $n/g\ge3$. Put $$\begin{aligned}
  O_\delta&=D_\delta-\{0,\delta\}-\{\{j,j{+}\delta\}:1\le j<g\}+\{\{0,j\}:1\le j<g\},\\
  S_\delta&=\mathrm{star}(0)-\{\{0,j\}:1\le j<g\}+\{\{j,j{+}\delta\}:1\le j<g\}.
  \end{aligned}$$ $O_\delta$ removes one link from each cycle $Z_j$, leaving $g$ vertex-disjoint paths that together cover $\mathbb Z_n$, and joins the path through $0$ to the path through $j$ ($1\le j<g$) by $\{0,j\}$, a link not in $D_\delta$ (since $j\equiv\pm\delta$ would give $g\mid j$); it has $n-g+(g-1)=n-1$ links and is connected, hence a spanning tree. $S_\delta$ is $\mathrm{star}(0)$ with the leaves $1,\dots,g-1$ re-hung to $1+\delta,\dots,g-1+\delta$. These targets are distinct, and none of them is $0$ or one of the detached leaves: $j+\delta\equiv k\pmod n$ with $0\le k<g$ would give $g\mid(k-j)$ (as $g$ divides $\delta$ and $n$), hence $k=j$ and $\delta\equiv0$, impossible. So each detached leaf is re-attached to a vertex still joined to $0$, and $S_\delta$ is a spanning tree; for $g=1$ it is $\mathrm{star}(0)$ itself. If $n$ is even we also need the perfect matching $D_h$ ($2h=n$): put $$O_h=D_h+\{\{0,j\}:h<j<n\},\qquad O'_h=D_h+\{\{0,j\}:0<j<h\}.$$ $O_h$ joins $0$ to one endpoint of every matching link other than its own $\{0,h\}$ (the links $\{j,j+h\}$, $0<j<h$, have exactly one endpoint in $\{h{+}1,\dots,n{-}1\}$), so it is a spanning tree with $h+(h-1)=n-1$ links; likewise $O'_h$. This part has at most $2(n-1)$ trees.

In total $|\mathcal F_n|\le n+4(n-2)+2(n-1)=7n-10$. The chord trees satisfy $$\label{eq:chord}
\mathbf 1_{O_\delta}+\mathbf 1_{S_\delta}=\mathbf 1_{D_\delta}+s_0-e_{0\delta}\quad(2\delta\ne n),\qquad
\mathbf 1_{O_h}+\mathbf 1_{O'_h}=2\cdot\mathbf 1_{D_h}+s_0-e_{0h}\quad(n\text{ even}).$$ Summing <a href="#eq:chord" data-reference-type="eqref" data-reference="eq:chord">[eq:chord]</a> over all $\delta\in\{1,\dots,n-1\}$ (each chord class $D_d$ with $2d\ne n$ appears twice, as $\delta=d$ and $\delta=n-d$, and $\sum_{\delta=1}^{n-1}e_{0\delta}=s_0$) gives $$\label{eq:sumchord}
\sum_{\text{chord trees }T}\mathbf 1_T=2J+(n-2)\,s_0 .$$ (For $n$ odd there are $n-1$ terms $s_0$ and the $e_{0\delta}$ sum to $s_0$; for $n$ even there are $n-2$ terms $s_0$ from $2\delta\ne n$ plus one from $O_h+O'_h$, and again the $e_{0\delta}$ sum to $s_0$.)

*(i) Span.* By <a href="#eq:exch" data-reference-type="eqref" data-reference="eq:exch">[eq:exch]</a>, $e_{0v}-e_{0,v+1}\in\mathrm{span}\,\mathcal F_n$ for $1\le v\le n-2$, hence $e_{0j}-e_{0k}$ for all $j,k\ne0$, hence $e_{0j}=\frac1{n-1}\bigl(s_0+\sum_{k\ne0}(e_{0j}-e_{0k})\bigr)\in\mathrm{span}\,\mathcal F_n$ for every $j$. Then $\sum_{1\le j<g}e_{j,j+\delta}=\mathbf 1_{S_\delta}-s_0+\sum_{1\le j<g}e_{0j}\in\mathrm{span}\,\mathcal F_n$, and so $$\mathbf 1_{D_\delta}=\mathbf 1_{O_\delta}+e_{0\delta}+\sum_{1\le j<g}e_{j,j+\delta}-\sum_{1\le j<g}e_{0j}\in\mathrm{span}\,\mathcal F_n$$ for $2\delta\ne n$, and $\mathbf 1_{D_h}=\mathbf 1_{O_h}-\sum_{h<j<n}e_{0j}\in\mathrm{span}\,\mathcal F_n$ for $n$ even. Thus every chord-class indicator is in the span: fix one representation $\mathbf 1_{D_d}=\sum_T\alpha_{d,T}\mathbf 1_T$ for each $d$.

*(ii) Strictly positive decomposition of $J$.* Since every link lies in exactly two stars, $\sum_rs_r=2J$. With $\theta=\frac1{2(n-1)}$ and <a href="#eq:sumchord" data-reference-type="eqref" data-reference="eq:sumchord">[eq:sumchord]</a>, $$2J=(1-\theta)\sum_{r}s_r+\theta\Bigl(\sum_{\text{chord }T}\mathbf 1_T-(n-2)s_0\Bigr)
=(1-\theta)\sum_{r\ne0}s_r+\tfrac12\,s_0+\theta\sum_{\text{chord }T}\mathbf 1_T ,$$ because $1-\theta-\theta(n-2)=1-\theta(n-1)=\frac12$. Now add, with $\epsilon=\frac1{8(n-2)}$, the zero vector $\epsilon\sum_{v=1}^{n-2}\bigl[(t_v+b'_v-s_0-s_v)+(t'_v+b_v-s_0-s_{v+1})\bigr]$ from <a href="#eq:exch" data-reference-type="eqref" data-reference="eq:exch">[eq:exch]</a>. The coefficient of $s_0$ becomes $\frac12-2(n-2)\epsilon=\frac14$; each $s_r$, $r\ne0$, loses at most $2\epsilon$ and keeps coefficient $\ge1-\frac1{2(n-1)}-\frac1{4(n-2)}>0$ for $n\ge4$; every exchange tree has coefficient $\epsilon$ and every chord tree $\theta$ (a tree occurring twice in the family, such as $S_\delta=\mathrm{star}(0)$ when $\gcd(\delta,n)=1$, simply accumulates both coefficients). Dividing by $2$ gives $J=\sum_T\beta_T\mathbf 1_T$ with every $\beta_T>0$; explicitly $\beta_T\ge\min\{\frac18,\frac1{16(n-2)},\frac1{4(n-1)}\}=\frac1{16(n-2)}$.

*Perturbation.* Let $x$ be as in the statement and write its undirected version as $\bar c\,J+\sum_d(c_d-\bar c)\mathbf 1_{D_d}$ (this is the identity $\sum_dc_d\mathbf 1_{D_d}$ rearranged, using $J=\sum_d\mathbf 1_{D_d}$). Put $$w_T=\bar c\,\beta_T+\sum_d(c_d-\bar c)\,\alpha_{d,T},\qquad
\eta_n=\frac{\min_T\beta_T}{\max_T\sum_d|\alpha_{d,T}|}>0 .$$ Then $\sum_Tw_T\mathbf 1_T=\bar cJ+\sum_d(c_d-\bar c)\mathbf 1_{D_d}$ is the undirected load, and if $|c_d-\bar c|\le\eta_n\bar c$ for all $d$ then $w_T\ge\bar c\bigl(\beta_T-\eta_n\sum_d|\alpha_{d,T}|\bigr)\ge0$. Since $\mathbf 1_{P(T)}$ equals $\mathbf 1_T$ in both directions, $\sum_Tw_T\mathbf 1_{P(T)}=x$.

*The test case.* In Theorem <a href="#thm:ps-lb" data-reference-type="ref" data-reference="thm:ps-lb">36</a> the optimal packings for $C/\Lambda\in U$ satisfy $\sum_P\lambda_P\mathbf 1_P=C$ exactly, i.e. the logical load of every optimal packing (in particular of $\Phi(\mu)$ for every optimum $\mu$ of $\mathrm{RLP}_H$, by Theorem <a href="#thm:reduced" data-reference-type="ref" data-reference="thm:reduced">4</a>) is $x=C$, which is constant on chord classes when $H\supseteq\mathbb Z_n$. For $C$ in the open set $\{C/\Lambda\in U\}\cap\{|C_d-\bar C|\le\eta_n\bar C\}$, which contains all $H$-invariant capacities close enough to uniform, the first part applies to $x=C$. ◻

</div>

<div class="remark">

**Remark 12**. (a) The constant: $\eta_n$ is explicit from the representations above but shrinks with $n$ (the numerical values of the bound $\min\beta/\max\sum|\alpha|$ are $0.07,0.048,0.020,\dots,0.0057$ for $n=4,\dots,14$, Appendix <a href="#app:evidence" data-reference-type="ref" data-reference="app:evidence">15</a>); we claim only that the neighbourhood is nonempty and open for each $n$, like the neighbourhood $U$ of Theorem <a href="#thm:ps-lb" data-reference-type="ref" data-reference="thm:ps-lb">36</a>. (b) The $7n-10$ pairs compare with $L_x=n(n-1)$ loaded directed logical links (Theorem <a href="#thm:repack" data-reference-type="ref" data-reference="thm:repack">21</a>), with $\lfloor n/2\rfloor\cdot n$ for a symmetric realization (Theorem <a href="#thm:ps-class" data-reference-type="ref" data-reference="thm:ps-class">34</a>), and with the lower bounds $\lfloor n/2\rfloor$ (Lemma <a href="#lem:ps-count" data-reference-type="ref" data-reference="lem:ps-count">35</a>, Theorem <a href="#thm:ps-lb" data-reference-type="ref" data-reference="thm:ps-lb">36</a>). The $6$-rank MILP covers with $8$ trees in Appendix <a href="#app:evidence" data-reference-type="ref" data-reference="app:evidence">15</a> are consistent (there $7n-10=32$ is only an upper bound on the family size, not a lower bound on the cover). (c) The hypothesis that $x$ is equal in both directions holds for $x=C$ (full duplex) and, for every $x$, whenever $H$ contains the reflection $u\mapsto-u$; under rotations alone an $\mathrm{RLP}_H$ optimum could in principle have $x_{(u,v)}\ne x_{(v,u)}$ for $2(v-u)\not\equiv0$, and such loads, as well as circulant loads far from uniform, are not covered by Theorem <a href="#thm:circ-cover" data-reference-type="ref" data-reference="thm:circ-cover">38</a>; for the latter see Theorems <a href="#thm:coprime-cover" data-reference-type="ref" data-reference="thm:coprime-cover">39</a> and <a href="#thm:coset-lb" data-reference-type="ref" data-reference="thm:coset-lb">41</a>. (d) What the argument uses from symmetry is exactly that $x$ lies in the $\lfloor n/2\rfloor$-dimensional space spanned by chord-class indicators; the trees themselves break the symmetry. The same perturbation argument works on any network and any $H$ as soon as one has $O(n)$ trees whose span contains all logical-link-class indicators and whose cone contains the uniform load in its relative interior; the construction of such trees is what is specific to circulants here.

</div>

## All circulant loads: prime versus composite $n$

Theorem <a href="#thm:circ-cover" data-reference-type="ref" data-reference="thm:circ-cover">38</a> covers circulant loads near the uniform one. On the whole circulant part of the tree cone the answer depends on the arithmetic of $n$. If $n$ is prime, every direction-symmetric circulant load is covered by at most $2n-3$ pairs, with no proximity condition (Theorem <a href="#thm:coprime-cover" data-reference-type="ref" data-reference="thm:coprime-cover">39</a>). If $n$ is composite, a nearly tight cut between the cosets of a subgroup of $\mathbb Z_n$ forces many pairs (Lemma <a href="#lem:cut-count" data-reference-type="ref" data-reference="lem:cut-count">40</a>), and for the capacities of Theorem <a href="#thm:coset-lb" data-reference-type="ref" data-reference="thm:coset-lb">41</a> that cut is tight at every optimum: every optimal packing, symmetric or not, then needs at least $n^2/(2p)$ pairs, $p$ the smallest prime factor of $n$, so $\Theta(n^2)$ for even $n$, and the bound persists at loads in the interior of the cone. This answers P6 negatively in general.

We keep the setting of the previous subsection: the complete graph on $R=\mathbb Z_n$ with direct links, chord classes $D_d$, and pairs $P(T)$. For a spanning tree $T$ let $\pi_d(T)=|T\cap D_d|$ (its *profile*). A logical load $x$ is *circulant* if it is constant on each set of arcs $\{(u,u+\delta):u\in\mathbb Z_n\}$ and *direction-symmetric* if $x_{(u,v)}=x_{(v,u)}$; then $x=\sum_dc_d\mathbf 1_{D_d}$ in both directions with $c_d\ge0$, and its *support* is $\{d:c_d>0\}$.

<div id="thm:coprime-cover" class="theorem">

**Theorem 39** (T49. Circulant loads on coprime chord lengths: at most $n+2k-2$ pairs, $2n-3$ for prime $n$). *Let $n\ge3$ and let $x\ne0$ be a direction-symmetric circulant load whose support consists of $k$ chord lengths, all coprime to $n$. Then there are spanning trees $T_1,\dots,T_t$ with $t\le n+2k-2$, using only chord lengths of the support, and weights $w_i>0$ with $\sum_iw_i\mathbf 1_{P(T_i)}=x$. In particular, if $n$ is prime, *every* direction-symmetric circulant load (every point of the circulant part of the tree cone, boundary included) is covered by at most $2n-3$ pairs. Consequently, for prime $n$, $H\supseteq\mathbb Z_n$ and any $H$-invariant capacities, the logical load of $\Phi(\mu)$ is covered by at most $2n-3$ pairs, which form an optimal packing (Theorem <a href="#thm:repack" data-reference-type="ref" data-reference="thm:repack">21</a>), for every optimum $\mu$ of $\mathrm{RLP}_H$ if $H$ contains the reflection $u\mapsto-u$, and for a suitable optimum otherwise.*

</div>

<div class="proof">

*Proof.* List the support as $d_1,\dots,d_k$. Since $\gcd(d_j,n)=1$, each $D_{d_j}$ is a Hamiltonian cycle, so for every link $f$ of length $d(f)=d_j$ the graph $Q_f=D_{d(f)}-f$ is a Hamiltonian path, a spanning tree.

*Step 1: an identity.* For every spanning tree $S$ whose lengths are in the support, $$\label{eq:path-identity}
\mathbf 1_S+\sum_{f\in S}\mathbf 1_{Q_f}=\sum_{f\in S}\mathbf 1_{D_{d(f)}}=\sum_d\pi_d(S)\,\mathbf 1_{D_d},$$ because $\mathbf 1_{Q_f}=\mathbf 1_{D_{d(f)}}-e_f$. If $S_1,\dots,S_q$ are such trees with weights $s_i\ge0$, $U=\bigcup_iS_i$ and $\sigma(f)=\sum_is_i\,[f\in S_i]$, then summing <a href="#eq:path-identity" data-reference-type="eqref" data-reference="eq:path-identity">[eq:path-identity]</a> with weights $s_i$ and collecting equal paths gives $$\label{eq:chain-identity}
\sum_is_i\mathbf 1_{S_i}+\sum_{f\in U}\sigma(f)\,\mathbf 1_{Q_f}=\sum_d\Bigl(\sum_is_i\,\pi_d(S_i)\Bigr)\mathbf 1_{D_d},$$ a cover by at most $q+|U|$ trees. So it suffices to find trees whose weighted profiles add up to $(c_d)_d$ and which share most of their links.

*Step 2: profiles and swaps.* (i) Every vector $(k_d)$ of nonnegative integers on the support with sum $n-1$ is the profile of a spanning tree with lengths in the support: grow a tree from rank $0$, adding for each required length $d$ a link of $D_d$ that leaves the current vertex set $A$; one exists because $A$ is proper and nonempty and $D_d$ is connected. (ii) If $S$ is such a tree, $f\in S$ has length $d'$ and $d$ is in the support, then $S-f$ has two components and the connected graph $D_d$ has a link $e$ joining them, so $S-f+e$ is a spanning tree with profile $\pi(S)-\delta_{d'}+\delta_d$ that has exactly one link not in $S$.

*Step 3: rounding the profile.* Let $C=\sum_dc_d>0$, $N=n-1$, $y_j=Nc_{d_j}/C$ and $z_j=y_1+\dots+y_j$, so $z_0=0$ and $z_k=N$. For $t\in[0,1)$ let $k(t)_j=\lfloor z_j+t\rfloor-\lfloor z_{j-1}+t\rfloor$, a vector of nonnegative integers with sum $N$. Since $\int_0^1\lfloor z+t\rfloor\,dt=z$ for every real $z$, $\int_0^1k(t)\,dt=y$. On $[0,1)$ each $\lfloor z_j+t\rfloor$ with $1\le j\le k-1$ increases at most once (at $t=1-\{z_j\}$, if $z_j\notin\mathbb Z$) and $\lfloor z_0+t\rfloor$, $\lfloor z_k+t\rfloor$ are constant. So $k(t)$ takes values $k^{(1)},\dots,k^{(q)}$, $q\le k$, on consecutive intervals of lengths $\mu_1,\dots,\mu_q>0$, and $\sum_i\mu_ik^{(i)}=y$. Passing from $k^{(i)}$ to $k^{(i+1)}$ increases $\lfloor z_j+t\rfloor$ for $j$ in a set $J_i$, which adds $\sum_{j\in J_i}(\delta_j-\delta_{j+1})$ to the profile, and each $j$ lies in at most one $J_i$.

*Step 4: a chain of trees.* Take $S_1$ with profile $k^{(1)}$ by (i). Given $S_i$ with profile $k^{(i)}$, perform for $j\in J_i$, in decreasing order of $j$, a swap (ii) that removes a link of length $d_{j+1}$ and adds one of length $d_j$. When the move for $j$ is made, only the move for $j+1$ has changed the number of links of length $d_{j+1}$, so that number is $k^{(i)}_{j+1}+[j+1\in J_i]=k^{(i+1)}_{j+1}+1\ge1$ and the swap exists. The result $S_{i+1}$ has profile $k^{(i+1)}$. There are at most $k-1$ swaps in all, each adding one link, so $|U|\le(n-1)+(k-1)$.

*Step 5: weights.* With $s_i=(C/N)\mu_i>0$ we get $\sum_is_i\pi(S_i)=(C/N)\,y=(c_d)_d$, so by <a href="#eq:chain-identity" data-reference-type="eqref" data-reference="eq:chain-identity">[eq:chain-identity]</a> the trees $S_i$ (weights $s_i$) and $Q_f$, $f\in U$ (weights $\sigma(f)>0$) cover $\sum_dc_d\mathbf 1_{D_d}$. There are at most $q+|U|\le k+(n-1)+(k-1)=n+2k-2$ of them, all with lengths in the support, and since $\mathbf 1_{P(T)}$ is $\mathbf 1_T$ in both directions the pairs $P(\cdot)$ cover $x$.

*Prime $n$ and optima.* For prime $n$ every length is coprime to $n$ and $k\le(n-1)/2$, so $t\le2n-3$; every nonnegative direction-symmetric circulant load is a nonnegative combination of the Hamiltonian cycles $D_d$, hence in the tree cone, and all of them are covered. For $H\supseteq\mathbb Z_n$ the logical load of $\Phi(\mu)$ is constant on classes of arcs (Lemma <a href="#lem:xload" data-reference-type="ref" data-reference="lem:xload">20</a>), hence circulant. If $H$ contains $u\mapsto-u$, which maps the arc $(u,u+\delta)$ to $(-u,-u-\delta)$, an arc of offset $-\delta$, the load is also direction-symmetric. Otherwise reverse every pair: $(R_{\mathrm{in}},D_{\mathrm{out}})\mapsto
(D_{\mathrm{out}}^{\mathrm{rev}},R_{\mathrm{in}}^{\mathrm{rev}})$ is again a pair with the same root. With direct links $A_{e,P^{\mathrm{rev}}}=A_{\bar e,P}$, reversal maps link classes to link classes ($h\bar e=\overline{he}$) and $C_{\bar e}=C_e$, so $\mu\mapsto\mu^{\mathrm{rev}}$ preserves feasibility for $\mathrm{RLP}_H$ and the value, commutes with $\Phi$, and reverses the logical load. For any optimum $\mu$, $(\mu+\mu^{\mathrm{rev}})/2$ is an optimum whose logical load $(x+x^{\mathrm{rev}})/2$ is direction-symmetric. ◻

</div>

<div id="lem:cut-count" class="lemma">

**Lemma 40** (T50. A nearly tight cut forces many pairs). *Any network, PS. Let $\sum_{i\in I}w_i\mathbf 1_{P_i}=x$ with all $w_i>0$ be an exact cover of a logical load $x$ by pairs, and let $\mathcal P$ be a partition of the ranks into $r\ge2$ parts. Call an ordered rank pair *crossing* if its two ranks lie in different parts. Let $X$ be the total load of $x$ on crossing pairs, $W=\sum_ax_a/(2(n-1))$ the value, and $s=X-2(r-1)W$ the *slack* of $\mathcal P$. If $A$ crossing pairs each carry load at least $\epsilon_{\min}>0$, then $s\ge0$ and $$|I|\ \ge\ \frac{A-(2r-1)\,s/\epsilon_{\min}}{2(r-1)} .$$ In particular, if $s=0$ then every $P_i$ contains exactly $2(r-1)$ crossing pairs (with multiplicity) and $|I|\ge A/(2(r-1))$. For SR trees the same holds with crossing links, $s=X-(r-1)W$ and $|I|\ge(A-r\,s/\epsilon_{\min})/(r-1)$.*

</div>

<div class="proof">

*Proof.* Every pair has $2(n-1)$ ordered rank pairs (with multiplicity), so $\sum_iw_i=W$. Let $a_i$ be the number of crossing pairs of $P_i$. Its in-arborescence connects all $r$ parts, so it contains at least $r-1$ crossing pairs, and so does its out-arborescence; hence $a_i\ge2(r-1)$ and, as $\sum_iw_ia_i=X$, $s=\sum_iw_i(a_i-2(r-1))\ge0$. Let $I_0=\{i:a_i=2(r-1)\}$. For $i\notin I_0$ we have $a_i\ge2r-1$, hence $a_i\le(2r-1)(a_i-2(r-1))$ (the difference is $(2r-2)(a_i-2r+1)\ge0$), so the pairs outside $I_0$ carry crossing load $\sum_{i\notin I_0}w_ia_i\le(2r-1)s$. A crossing pair with load at least $\epsilon_{\min}$ that lies in no $P_i$ with $i\in I_0$ gets all its load from pairs outside $I_0$, so there are at most $(2r-1)s/\epsilon_{\min}$ such crossing pairs. Each of the other at least $A-(2r-1)s/\epsilon_{\min}$ lies in some $P_i$ with $i\in I_0$, and each such $P_i$ contains at most $2(r-1)$ distinct crossing pairs. Hence $|I|\ge|I_0|\ge(A-(2r-1)s/\epsilon_{\min})/(2(r-1))$; if $s=0$ then $I_0=I$. For SR trees replace $2(r-1)$ by $r-1$ and use $a\le r(a-(r-1))$ for $a\ge r$. ◻

</div>

<div id="thm:coset-lb" class="theorem">

**Theorem 41** (T51. A tight coset cut forces $n^2/(2p)$ pairs). *Let $n$ be composite, $p$ its smallest prime factor and $0<\epsilon\le1/n$. Let the physical network be the complete graph on $R=\mathbb Z_n$ with direct links of capacity $1$ between ranks in the same coset of $p\mathbb Z_n$ and capacity $\epsilon$ between ranks in different cosets. The rotations $H=\mathbb Z_n$ (regular on the ranks, $m_H=n-1$) and the group $H'$ of all rank permutations that map cosets to cosets (transitive on the ranks, $m_{H'}=2$) are groups of automorphisms. Then:*

- *$\mathrm{OPT}=\epsilon n^2/(2p)$, in the PS and in the SR model.*

- *Every optimal packing has at least $n^2/(2p)$ pairs (trees). In particular, for every optimum $\mu$ of $\mathrm{RLP}_H$ or of $\mathrm{RLP}_{H'}$, every exact cover of the logical load of $\Phi(\mu)$ (Theorem <a href="#thm:repack" data-reference-type="ref" data-reference="thm:repack">21</a>) has at least $n^2/(2p)$ members: $n^2/4$ for even $n$, which is $\Theta(n^2)$ as $L_x\le n(n-1)$, and at least $n^{3/2}/2$ for every composite $n$, as $p\le\sqrt n$.*

- *The bound persists in the interior. Let $x^*$ be the direction-symmetric circulant load equal to $\epsilon n$ on arcs inside a coset and $\epsilon$ on arcs between cosets, and $\mathbf 1$ the all-ones load. For $0<\tau\le\epsilon/(4p)$ the load $c_\tau=(1-\tau)x^*+\tau\mathbf 1$ lies in the interior of the cone of pair loads (so in the relative interior of its circulant part), and every exact cover of $c_\tau$ by pairs has at least $n^2/(4p)$ members.*

</div>

<div class="proof">

*Proof.* Let $\mathcal P$ be the partition into the $p$ cosets, each of size $n/p$. There are $A=n(n-n/p)=n^2(p-1)/p$ crossing arcs, i.e. $n^2(p-1)/(2p)$ crossing links, and $n(n-p)/(2p)$ links inside cosets. Both groups preserve the links and the capacities. $H'$ is transitive on ordered pairs of distinct cosets and, within a coset, on ordered pairs of distinct ranks ($n/p\ge2$), so it has one class of arcs inside cosets and one class of crossing arcs.

\(a\) Upper bound: by the proof of Lemma <a href="#lem:cut-count" data-reference-type="ref" data-reference="lem:cut-count">40</a> every pair has at least $2(p-1)$ crossing arcs, and the crossing arcs have total capacity $\epsilon A$, so $2(p-1)\sum_P\lambda_P\le\epsilon A$, i.e. $\sum_P\lambda_P\le\epsilon n^2/(2p)=:\kappa$; the same holds for SR trees with $p-1$ crossing links. Lower bound: let $T_0$ consist of a spanning tree inside each coset and $p-1$ crossing links joining the cosets, and give each of the trees $hT_0$, $h\in H'$, the rate $\kappa/|H'|$ (as the pair $P(hT_0)$ in PS). Since $H'$ is transitive on crossing links and on links inside cosets, the average of $\mathbf 1_{hT_0}$ over $h\in H'$ is $p-1$ divided by the number of crossing links on every crossing link and $n-p$ divided by the number of inside links on every inside link, i.e. $2p/n^2$ and $2p/n$. So every crossing arc carries $\kappa\cdot2p/n^2=\epsilon$ and every inside arc $\kappa\cdot2p/n=\epsilon n\le1$: the packing is feasible, has value $\kappa$, and its logical load is $x^*$.

\(b\) Let $\lambda$ be an optimal packing with logical load $x$. By (a), $W=\kappa$ and $X\le\epsilon A=2(p-1)\kappa$, while $s=X-2(p-1)W\ge0$; so $s=0$ and every crossing arc carries exactly $\epsilon$. Lemma <a href="#lem:cut-count" data-reference-type="ref" data-reference="lem:cut-count">40</a> with $r=p$ and $\epsilon_{\min}=\epsilon$ gives at least $A/(2(p-1))=n^2/(2p)$ pairs, and in SR at least $(A/2)/(p-1)=n^2/(2p)$ trees. For every optimum $\mu$ of either reduced LP, $\Phi(\mu)$ is optimal (Theorem <a href="#thm:reduced" data-reference-type="ref" data-reference="thm:reduced">4</a>), and every exact cover of its logical load is an optimal packing (Theorem <a href="#thm:repack" data-reference-type="ref" data-reference="thm:repack">21</a>).

\(c\) $\mathbf 1$ is a positive multiple of the uniform vector, which lies in the interior of the cone of pair loads (proof of Theorem <a href="#thm:ps-lb" data-reference-type="ref" data-reference="thm:ps-lb">36</a>: $Q$ contains a neighbourhood of it in the hyperplane of coordinate sum $2(n-1)$), and $x^*$ lies in the cone by (a); hence $c_\tau$ lies in the interior for every $\tau\in(0,1]$, and it is circulant and direction-symmetric. $X$ and $W$ are linear in the load, $s(x^*)=0$ by (b), and $s(\mathbf 1)=A-2(p-1)\cdot\frac n2=(p-1)n(n-p)/p$; so $s(c_\tau)=\tau(p-1)n(n-p)/p$. Every crossing arc carries $(1-\tau)\epsilon+\tau\ge\epsilon$. Lemma <a href="#lem:cut-count" data-reference-type="ref" data-reference="lem:cut-count">40</a> gives at least $$\frac{n^2(p-1)/p-(2p-1)\,\tau(p-1)n(n-p)/(p\epsilon)}{2(p-1)}
=\frac{n^2}{2p}-\frac{(2p-1)\,\tau\,n(n-p)}{2p\,\epsilon}
\ \ge\ \frac{n^2}{2p}-\frac{\tau n^2}{\epsilon}\ \ge\ \frac{n^2}{4p}$$ pairs. ◻

</div>

<div class="remark">

**Remark 13**. (a) *Why primes.* The obstruction of Theorem <a href="#thm:coset-lb" data-reference-type="ref" data-reference="thm:coset-lb">41</a> is a partition into the cosets of a proper nontrivial subgroup of $\mathbb Z_n$, which exists exactly when $n$ is composite. For prime $n$ every chord graph is a Hamiltonian cycle and Theorem <a href="#thm:coprime-cover" data-reference-type="ref" data-reference="thm:coprime-cover">39</a> applies to every circulant load; the proof never uses proximity to the uniform load. (b) *What the obstruction needs.* Lemma <a href="#lem:cut-count" data-reference-type="ref" data-reference="lem:cut-count">40</a> counts crossing logical links that carry load. Here every ordered rank pair has its own physical link, so a tight cut forces load on all $n^2(p-1)/p$ crossing pairs. In switched networks crossing logical links share physical links, and with a regular rank symmetry and few link classes T30 still gives at most $m_Hn$ pairs. With $H'$ ($m_{H'}=2$, transitive but not regular), Theorem <a href="#thm:coset-lb" data-reference-type="ref" data-reference="thm:coset-lb">41</a> shows that the regularity assumption behind the $O(n)$ of T30 and T34(d) cannot be dropped. (c) *What remains for composite $n$.* Known: $O(n)$ pairs near the uniform load (Theorem <a href="#thm:circ-cover" data-reference-type="ref" data-reference="thm:circ-cover">38</a>) and for loads supported on lengths coprime to $n$ (Theorem <a href="#thm:coprime-cover" data-reference-type="ref" data-reference="thm:coprime-cover">39</a>); at least Lemma <a href="#lem:cut-count" data-reference-type="ref" data-reference="lem:cut-count">40</a>’s bound near tight coset cuts. Whether nearly tight coset cuts are the only obstruction is P6 (revised). Direction-asymmetric circulant loads on a prime number of ranks under rotations alone are not covered by Theorem <a href="#thm:coprime-cover" data-reference-type="ref" data-reference="thm:coprime-cover">39</a>, which handles a suitable optimum only.

</div>

# Networks with $O(1)$ link classes

<div id="lem:rH-mH" class="lemma">

**Lemma 42** (T33. Few link classes imply few rank classes). *$r_H\le m_H$.*

</div>

<div class="proof">

*Proof.* If a symmetry $h$ maps link $(u,v)$ to $(u',v')$, then $h(u)=u'$, so the class of a link determines the class of its start. Every rank has an outgoing link ($G$ is connected and $n\ge2$), so every rank class is hit and there are at most $m_H$ of them. ◻

</div>

<div id="cor:const" class="corollary">

**Corollary 43** (T34. What $m_H=O(1)$ buys). *Suppose $m_H=O(1)$. Then: (a) symmetric DualColl needs $O(1/\epsilon^2)$ iterations, independent of the network size (T10); (b) one oracle call costs $O((|E|+N)\log N+n^2)$ (T11, T33), and $O((|E|+N)\log N+n\log^2n)$ if the symmetries act regularly on the ranks (T27); the total is that times $O(1/\epsilon^2)$ (T13, T28); (c) the solution is described by $O(1)$ representative trees (T14); (d) under packet spraying it is realized without loss by at most $m_H|H_R|$ pairs, which is $O(n)$ when the action on ranks is regular (T30); if the action is transitive, any symmetric realization needs at least $n/2$ (T20), so for symmetric realizations $\Theta(n)$ is the right order; (e) if the $O(1)$ tree classes have equal size, max-min duplication loses at most a factor $1+(m_H-1)/(ym_H)$ (T19); with $m_H=1$ the problem has the closed form of T16 and max-min fairness on one tree class is exact (T18).*

</div>

<div class="proof">

*Proof.* (a) Lemma <a href="#lem:gk-iter" data-reference-type="ref" data-reference="lem:gk-iter">6</a> with $m=m_H$. (b) Substitute $r_H\le m_H=O(1)$. (c)–(e) As cited; for (e) the number of representatives is $r\le m_H$ by T14. ◻

</div>

# Finding the symmetry group from the topology

Everything above assumes a group $H$ is *given*. In practice only the topology is known. This section shows how to construct, from the topology alone, a group $A$ of automorphisms that acts regularly on the ranks, together with its link classes, so that T7, T10, T27 and T30 apply with $H:=A$ and the representatives expand into at most $m_A\,n$ trees. Let $\mathrm{Aut}$ denote the group of all automorphisms in the sense of Definition <a href="#def:aut" data-reference-type="ref" data-reference="def:aut">1</a>.

#### Colour refinement.

A *colouring* assigns a colour to every node. *Colour refinement* (the 1-dimensional Weisfeiler–Leman algorithm) starts from an initial colouring and repeats the following round until the partition into colour classes stops changing: the new colour of a node $v$ is the pair (old colour of $v$, multiset of pairs (capacity of the link $\{v,w\}$, old colour of $w$) over the neighbours $w$ of $v$). The final colouring is *stable*: two nodes of the same colour have, for every capacity and every colour, the same number of neighbours of that colour over links of that capacity. A stable colouring is reached after at most $N$ rounds and can be computed in $O((|E|+N)\log N)$ time (Cardon–Crochemore; Paige–Tarjan; Berkholz, Bonsma and Grohe, *Theory Comput. Syst.* 2017). Our initial colouring always separates ranks from switches. To *individualize* a node is to give it an initial colour that no other node has. Individualization followed by refinement, with backtracking over the choice of the node to individualize, is the basis of all practical symmetry-detection programs (nauty, Traces, bliss; McKay and Piperno, *J. Symbolic Comput.* 2014).

Colour refinement is one-sided: symmetric nodes always receive the same colour (Lemma <a href="#lem:cr" data-reference-type="ref" data-reference="lem:cr">44</a>(a)), but nodes of the same colour need not be symmetric (on a graph in which every node has the same degree and all capacities are equal, all nodes keep one colour whether or not they are symmetric).

To compare colours of different runs we use the standard device of refining several copies at once. For ranks $x$ and $y$, the *pair colour* $c_x(y)$ is the colour of $y$ in copy $x$ when colour refinement is run on the disjoint union of $n$ copies of $G$, one copy for each rank $x$, with $x$ individualized in its own copy by one common special colour.

<div id="lem:cr" class="lemma">

**Lemma 44** (T37. What colour refinement guarantees). *(a) *Invariance.* If $\pi$ is a bijection of the nodes of a coloured graph that preserves links, capacities and initial colours, then $\pi$ preserves the colours of every round, hence the stable colours.*

*(b) *Pair colours.* If $\tau\in\mathrm{Aut}$ then $c_{\tau x}(\tau y)=c_x(y)$ for all ranks $x,y$. So ordered rank pairs that are symmetric under any group of automorphisms have equal pair colours.*

*(c) *Soundness of a discrete matching.* Take two copies $G^1,G^2$ of $G$ and nodes $x_1,\dots,x_q$, $y_1,\dots,y_q$. Give $x_i$ in $G^1$ and $y_i$ in $G^2$ the special initial colour $i$, and run colour refinement on the disjoint union. Every $\sigma\in\mathrm{Aut}$ with $\sigma x_i=y_i$ for all $i$ maps every node $x$ of $G^1$ to a node of $G^2$ of the same stable colour. Conversely, if every stable colour occurs exactly once in $G^1$ and exactly once in $G^2$, then the map $\sigma$ sending each node of $G^1$ to the node of $G^2$ with the same colour is an automorphism with $\sigma x_i=y_i$.*

</div>

<div class="proof">

*Proof.* (a) Induction on rounds: if $\pi$ preserves the colours of round $t$, then the multiset that defines the round-$(t+1)$ colour of $\pi v$ is the image of the one for $v$, with equal capacities and equal old colours. (b) Apply (a) to the bijection of the disjoint union that maps copy $x$ onto copy $\tau x$ by $\tau$ and every other copy $z$ onto copy $\tau z$ by $\tau$ as well; it preserves links, capacities, the rank/switch colours and the special colour. (c) First claim: apply (a) to the bijection that maps $G^1$ onto $G^2$ by $\sigma$ and $G^2$ onto $G^1$ by $\sigma^{-1}$. Second claim: $\sigma$ is a bijection and preserves the rank/switch colour because refinement never merges colours. Let $x$ have colour $\gamma$ and let $w$ be a neighbour of $x$ over a link of capacity $C$. By stability, $\sigma x$ (the other node of colour $\gamma$) has equally many neighbours of the colour of $w$ over links of capacity $C$ as $x$ has, namely one; that neighbour lies in $G^2$ and has the colour of $w$, so it is $\sigma w$. Hence $\sigma$ maps links to links with equal capacity, and since it is a bijection of a finite graph onto a copy with the same number of links, non-links go to non-links. ◻

</div>

Part (c) is what makes the one-sidedness harmless here: colours are only used to *propose* images; a proposal is accepted only when the matching has become discrete, and then it is a genuine automorphism. A wrong proposal costs a dead end, never a wrong output.

## What the expansion needs from the $n$ permutations

<div id="prop:even-set" class="proposition">

**Proposition 45** (T38. Even sets of symmetries). *Let $\mathcal P$ be a partition of $E$ into classes of constant capacity, and $\Sigma=(\sigma_1,\dots,\sigma_q)$ a list of automorphisms each mapping every class of $\mathcal P$ onto itself. Call $\Sigma$ *even on $\mathcal P$* if for every class $o$ and all $e,f\in o$ exactly $q/|o|$ of the $\sigma_i$ map $f$ to $e$.*

*(a) If $\Sigma$ is even on $\mathcal P$, then spreading one unit of rate evenly over $\sigma_1T,\dots,\sigma_qT$ loads every link of every class $o$ by exactly $\bar A_{o,T}/|o|$. Hence for every $\mu$ feasible for the class-reduced LP of $\mathcal P$ (constraints $\sum_T\bar A_{o,T}\mu_T\le|o|C_o$), spreading each $\mu_T$ evenly over $\sigma_1T,\dots,\sigma_qT$ is a feasible packing of the same value. The same holds for PS pairs.*

*(b) A finite group $H$, listed once, is even on its own link classes.*

*(c) A list that contains one symmetry $v_0\mapsto u$ for every rank $u$ need not be even, and then the conclusion of (a) can fail. On the ring with $n\ge3$ ranks and capacity $C$, with $\mathcal P$ the single class of all links, $T$ the Hamiltonian path $0,1,\dots,n-1$ and $\Sigma=\{\mathrm{id}\}\cup\{x\mapsto u-x:\ u=1,\dots,n-1\}$, the weight $\mu_T=nC/(n-1)=\mathrm{OPT}$ is feasible for the class-reduced LP, but the $n$ images of $T$ all contain the link between $0$ and $1$, so they carry at most $C$ in total, a factor $(n-1)/n$ below the optimum, which the rotations attain.*

</div>

<div class="proof">

*Proof.* (a) By Lemma <a href="#lem:invariance" data-reference-type="ref" data-reference="lem:invariance">1</a>, $A_{e,\sigma T}=A_{\sigma^{-1}e,T}$, so the load on $e\in o$ is $\frac1q\sum_iA_{\sigma_i^{-1}e,T}=\frac1q\sum_{f\in o}A_{f,T}\cdot|\{i:\sigma_if=e\}|
=\bar A_{o,T}/|o|$. Summing over $T$ with weights $\mu_T$ gives load $\sum_T\mu_T\bar A_{o,T}/|o|\le C_o$. (b) For $e,f$ in one class the set $\{h:hf=e\}$ is a coset of the subgroup fixing $f$, of size $|H|/|o|$ (this is Lemma <a href="#lem:even" data-reference-type="ref" data-reference="lem:even">3</a>). (c) The path misses only the link $\{n-1,0\}$, and $x\mapsto u-x$ maps that link to $\{u+1,u\}$. So the missed links are $\{n-1,0\}$ (for the identity) and $\{u,u+1\}$ for $u=1,\dots,n-1$; the link $\{0,1\}$ is never missed. All $n$ trees load both of its arcs, so the sum of their rates is at most $C$. The rotations form a group whose images of $T$ are the $n$ paths, each link missed exactly once, giving $nC/(n-1)$. ◻

</div>

So the requirement on the $n$ permutations is evenness on the link classes that the LP was reduced with. A group has it automatically, and a group regular on the ranks is the smallest one that still makes all ranks symmetric. Building the permutation $v_0\mapsto u$ separately for each $u$, with arbitrary choices, yields valid automorphisms (Lemma <a href="#lem:cr" data-reference-type="ref" data-reference="lem:cr">44</a>(c)) but in general neither a group nor an even set.

<div id="prop:classes-match" class="proposition">

**Proposition 46** (T39. The classes must be those of the expanding group). *Let $A\le H$ be groups of automorphisms. Every link class of $A$ lies inside a link class of $H$, so $m_A\ge m_H$; both reduced LPs have optimum $\mathrm{OPT}$; and expansion over $A$ is feasible for every solution of $\mathrm{RLP}_A$ (T7). But the expansion over $A$ of a solution of $\mathrm{RLP}_H$ can be infeasible. On the $k\times k$ torus ($k\ge3$, capacity $C$) with $H=\mathrm{Aut}$ (one link class) and $A$ the $n=k^2$ translations ($4$ link classes), let $T$ be the comb: all $k$ row paths plus one column path, each logical link routed over its physical link. Then $\mu_T=\mathrm{OPT}=2nC/(n-1)$ is optimal for $\mathrm{RLP}_H$, while its expansion over $A$ loads every row link by $2kC/(k+1)>C$; scaled to feasibility it delivers only $\frac{k+1}{2k}\mathrm{OPT}$.*

</div>

<div class="proof">

*Proof.* The first sentence is immediate from $A\le H$ and Theorem <a href="#thm:reduced" data-reference-type="ref" data-reference="thm:reduced">4</a>. On the torus, $|E|=4n$ and every routed tree has $\bar A_{E,T}\ge2(n-1)$ with equality for the comb, so $\mu_T=4nC/(2(n-1))$ is optimal for $\mathrm{RLP}_H$ (T16). Under translations the links in the $+x$ direction form one class of $n$ links; the comb uses $k(k-1)$ of them once each, so by Lemma <a href="#lem:even" data-reference-type="ref" data-reference="lem:even">3</a> each receives $\mu_Tk(k-1)/n=2kC/(k+1)$. ◻

</div>

Consequently, once $A$ has been constructed, the link classes used by GK should be the classes of $A$ (computed from the generators of $A$ by union–find, T11), not the possibly coarser colour classes of colour refinement. Colour refinement is used to *find* $A$, not to define the classes. The price is $m_A\ge m_{\mathrm{Aut}}$ ($4$ instead of $1$ on the torus, $d$ instead of $1$ on the $d$-cube, $6$ in both cases on the fat-tree); the alternative of expanding over a larger group keeps $m$ small but multiplies the number of trees by the size of that group on the ranks (T30).

## Growing a group that is regular on the ranks

A group $A$ of automorphisms is *free on the ranks* if every element of $A$ that fixes some rank fixes all ranks. Then all rank classes of $A$ have the same size $|A_R|$, where $A_R$ is the permutation group $A$ induces on the ranks, and $A$ is regular on the ranks iff in addition there is one rank class ($|A_R|=n$).

<div id="lem:extend" class="lemma">

**Lemma 47** (T40. Extension lemma). *Let $A$ be a group of automorphisms that is free on the ranks, and $\sigma$ an automorphism such that*

- *for every $a\in A$ there is $a'\in A$ with $\sigma a\sigma^{-1}=a'$ on the ranks (then $\sigma$ maps rank classes of $A$ to rank classes of $A$);*

- *all cycles of $\sigma$ on the set of rank classes of $A$ have the same length $k$;*

- *$\sigma^k$ agrees on the ranks with some element of $A$.*

*Then $B=\langle A,\sigma\rangle$ is free on the ranks, $B_R=\bigsqcup_{j=0}^{k-1}\sigma^jA_R$, $|B_R|=k|A_R|$, and the rank class of $v_0$ under $B$ is the union of the $k$ rank classes $\sigma^j(A v_0)$, $j<k$.*

</div>

<div class="proof">

*Proof.* All statements are about permutations of the ranks, so write $A,\sigma$ for their restrictions. Conjugation by $\sigma$ is an injective map of the finite group $A$ into itself by (N), hence onto, so $\sigma A=A\sigma$ and $\sigma^{-1}A=A\sigma^{-1}$. Let $D=\bigcup_{j=0}^{k-1}\sigma^jA$. It contains the identity, $aD=D$ for $a\in A$ (as $a\sigma^j=\sigma^ja''$), and $\sigma D=D$ because $\sigma\cdot\sigma^{k-1}A=\sigma^kA=A$ by (P). A finite set of permutations that contains the identity and is closed under multiplication by the generators $A\cup\{\sigma\}$ is the group they generate, so $D=B_R$. Suppose $\sigma^ja$ fixes a rank $x$, $0\le j<k$, $a\in A$. Then $\sigma^j$ maps the rank class of $ax$, which is the class of $x$, to itself, so $j$ is a multiple of the cycle length $k$ of that class by (F), i.e. $j=0$; then $ax=x$ and $a$ is the identity because $A$ is free. So only the identity fixes a rank; in particular the $k|A|$ products $\sigma^ja$ are distinct (if $\sigma^ja=\sigma^ia'$ with $i<j$ then $\sigma^{j-i}aa'^{-1}$ fixes every rank). The last claim follows from $B_Rv_0=\bigcup_j\sigma^jAv_0$. ◻

</div>

#### The procedure.

Fix a rank $v_0$. Maintain a group $A$ free on the ranks as a table holding, for every rank $x$ in the class of $v_0$, the element $a_x$ with $a_xv_0=x$ (as a permutation of all nodes). Start with $A=\{\mathrm{id}\}$.

1.  *Target.* If the class of $v_0$ is all of $R$, stop. Otherwise pick a rank $u$ outside it (nearest to $v_0$ first; one candidate per pair colour $c_{v_0}(u)$).

2.  *Search for a generator $\sigma$ with $\sigma v_0=u$* by individualization and refinement on two copies of $G$ (Lemma <a href="#lem:cr" data-reference-type="ref" data-reference="lem:cr">44</a>(c)). The search keeps a list of forced pairs $w\mapsto y$, starting with $v_0\mapsto u$. After refining, if the colour classes of the two copies do not match in size, the branch is dead. If the matching is discrete, $\sigma$ is read off and tested (step 3). Otherwise pick a node $w$ whose colour is not yet unique (the image of the last chosen node first, so that the cycle through $v_0$ is followed outward; then the nearest rank; switches last), choose an image $y$ of the same colour, and recurse. The choices are restricted by three rules:

    - *Commute.* Whenever $w\mapsto y$ is added, add $aw\mapsto ay$ for every $a$ in the table. (General form: $aw\mapsto\phi(a)y$ for a candidate conjugation map $\phi$ of $A$; $\phi$ is the identity in the commuting case, and is otherwise fixed by choosing the images $\sigma(gv_0)\in Au$ of the generators $g$ of $A$ among ranks with $c_u(\sigma gv_0)=c_{v_0}(gv_0)$.)

    - *Direction.* A rank $x$ may only be mapped to a rank $y$ with $c_x(y)=c_{v_0}(u)$: every rank moves to a rank that looks, from where it stands, the way $u$ looks from $v_0$.

    - *Free.* A rank is never mapped into its own current rank class.

3.  *Test.* Accept $\sigma$ if it satisfies (N), (F), (P) of Lemma <a href="#lem:extend" data-reference-type="ref" data-reference="lem:extend">47</a> (cost $O(gn+kn)$ for $g$ generators); replace the table by $\{\sigma^ja\}$, $j<k$. Otherwise the branch is dead.

4.  *Backtrack* over the choices in step 2, then over rules (first (C)+(D); then (C) alone; then general $\phi$), then over $u$, then over earlier generators. Keep the largest group found.

The link classes of $A$ are then obtained from the generators by union–find.

<div id="thm:reach" class="theorem">

**Theorem 48** (T41. The rules lose no abelian group, and reach every solvable one). *(a) Let $A^*$ be a group of automorphisms that is regular on the ranks and commutative on the ranks. Let $A\le A^*$ and let $u$ be any rank outside the rank class of $v_0$ under $A$. Then the element $\sigma\in A^*$ with $\sigma v_0=u$ obeys rules <span class="upright">(C)</span>, <span class="upright">(D)</span>, <span class="upright">(F)</span> on the ranks and passes the test of Lemma <a href="#lem:extend" data-reference-type="ref" data-reference="lem:extend">47</a>. So from any stage inside $A^*$, for any choice of $u$, some branch of step 2 succeeds, and at most $\log_2n$ generators are needed.*

*(b) Let $A^*$ be regular on the ranks and solvable on the ranks. Then there are $1=A_0<A_1<\dots<A_t=A^*_R$, $t\le\log_2n$, with $A_i=\langle A_{i-1},\sigma_i\rangle$ and each $\sigma_i$ passing the test of Lemma <a href="#lem:extend" data-reference-type="ref" data-reference="lem:extend">47</a> for $A_{i-1}$.*

</div>

<div class="proof">

*Proof.* Identify each rank $x$ with the unique element of $A^*_R$ that maps $v_0$ to $x$; then $A^*_R$ acts by left multiplication and the rank classes of a subgroup $A$ are its right cosets $Ag$.

\(a\) (C) holds because $A^*_R$ is commutative. (D): for a rank $x$ let $\tau\in A^*$ map $v_0$ to $x$; then $\tau(v_0,\sigma v_0)=(x,\tau\sigma v_0)=(x,\sigma\tau v_0)=(x,\sigma x)$, so $c_x(\sigma x)=c_{v_0}(u)$ by Lemma <a href="#lem:cr" data-reference-type="ref" data-reference="lem:cr">44</a>(b). (N) follows from (C). $\sigma$ maps the coset $Ag$ to $\sigma Ag=A\sigma g$, and $A\sigma^jg=Ag$ iff $\sigma^j\in A$; so every cycle has length $k=\min\{j\ge1:\sigma^j\in A\}$, which gives (F) and (P), and $k\ge2$ since $u\notin Av_0$ (in particular no rank stays in its class). Each extension at least doubles the group.

\(b\) A finite solvable group has a chain of subgroups, each normal in the next with cyclic quotient of prime order. Take $\sigma_i\in A_i\setminus A_{i-1}$. (N) is normality. As in (a), $\sigma_i$ maps $A_{i-1}g$ to $\sigma_iA_{i-1}g=A_{i-1}\sigma_ig$ (normality), with cycle length $\min\{j:\sigma_i^j\in A_{i-1}\}$ for every coset, giving (F) and (P). ◻

</div>

<div id="thm:find-sound" class="theorem">

**Theorem 49** (T42. Soundness, and what the result gives). *Whatever colour refinement does, every table produced by the procedure is a group $A$ of automorphisms that is free on the ranks, with $|A_R|=\prod_ik_i$ over the accepted generators. If $|A_R|=n$, then $A$ is regular on the ranks, and with $H:=A$ and the link classes of $A$: $\mathrm{RLP}_A$ has optimum $\mathrm{OPT}$ (T7), GK needs $m_A\lceil\epsilon^{-1}(1+\log_{1+\epsilon}m_A)\rceil$ iterations (T10), the oracle of T27 applies, and under packet spraying the representatives expand without loss into at most $m_A\,n$ pairs (T30), the image of a pair under the element $a_x$ being read off the table. If the procedure stops with $|A_R|<n$, all results still hold for $A$, with $r_A=n/|A_R|$ rank classes and at most $m_A|A_R|$ pairs.*

</div>

<div class="proof">

*Proof.* An accepted $\sigma$ is an automorphism by Lemma <a href="#lem:cr" data-reference-type="ref" data-reference="lem:cr">44</a>(c) (and is re-checked directly), and satisfies (N), (F), (P), so Lemma <a href="#lem:extend" data-reference-type="ref" data-reference="lem:extend">47</a> applies inductively, starting from the trivial group. The rest is the cited theorems with $H=A$. ◻

</div>

<div class="remark">

**Remark 14** (Cost, and what is heuristic). The pair colours cost $n$ refinements. In step 2 each individualization costs one refinement, $O((|E|+N)\log N)$ with a proper implementation. Rule (C) fixes a whole rank class of $A$ per individualization, so later generators need few; in the experiments the total number of refinements was between $2$ and about $1.7\,n$ (the larger values on switch networks, where the hosts of one switch are interchangeable and colours cannot tell them apart). This is a one-time preprocessing cost of the order of one unreduced DualColl oracle call. What is *not* guaranteed is the absence of dead ends: the search may accept a generator that lies in no regular group, and is then forced to backtrack (P8). Rule (D) is what prevents this in the examples: on the ring it rejects the reflection $x\mapsto1-x$ as a generator for $0\mapsto1$, because the reflection moves rank $5$ to rank $-4$, which does not look from $5$ the way $1$ looks from $0$. The prototype imposes (C) on switches as well as ranks, which is stronger than Lemma <a href="#lem:extend" data-reference-type="ref" data-reference="lem:extend">47</a> needs. Groups that are not solvable on the ranks are out of reach of the procedure, and a regular group need not exist at all even when all ranks are symmetric (the Petersen graph; a graph has a group of automorphisms regular on its nodes iff it is a Cayley graph, Sabidussi 1958).

</div>

<div id="rem:nogroup" class="remark">

**Remark 15** (Alternatives that need no group). (i) *One arbitrary symmetry per rank.* Valid automorphisms, but not an even set (Proposition <a href="#prop:even-set" data-reference-type="ref" data-reference="prop:even-set">45</a>(c)); the expansion is then only approximately even, and \[DC\]’s max-min step recovers a feasible but suboptimal packing. (ii) *Random symmetries.* Individualization with uniformly random choices samples automorphisms; the loads become even only in expectation, and many more than $n$ trees per representative are needed to get close (Appendix <a href="#app:evidence" data-reference-type="ref" data-reference="app:evidence">15</a>). (iii) *Exact repacking* (T24) needs only the logical-link classes, which colour refinement supplies, and no group at all, but its tree count is $L_x$ in general and the $O(n)$ question is P6. The regular group is the only one of these that is exact with $m_A\,n$ trees.

</div>

# Tiered topologies: an explicit regular group

The search of Section <a href="#sec:find" data-reference-type="ref" data-reference="sec:find">12</a> has no polynomial bound (P8). For networks built from identical copies of a unit, which are themselves built from identical copies of a smaller unit, a regular group can be written down directly, and under packet spraying the switches never have to be touched. Throughout this section the model is PS. For a pair $P=(R_{\mathrm{in}},D_{\mathrm{out}})$ let $F(P)$ be its set of $2(n-1)$ flows (ordered rank pairs): $(u,\mathrm{parent}(u))$ for the in-arborescence and $(\mathrm{parent}(u),u)$ for the out-arborescence, so $A_{e,P}=\sum_{(u,v)\in F(P)}p_e(u,v)$. For a bijection $\pi$ of the ranks, $\pi P$ is the pair with flows $(\pi u,\pi v)$; it is again a pair.

<div id="def:tiered" class="definition">

**Definition 3** (Tiered network). A *level-$0$ unit* is a single rank. For $\ell\ge1$ and $k_\ell\ge2$, a *level-$\ell$ unit* consists of $k_\ell$ disjoint copies $U\times\{0\},\dots,U\times\{k_\ell-1\}$ of a level-$(\ell-1)$ unit $U$, with the same capacities, together with a *connector*: new switches and new links of any kind (between new switches, from a new switch to a node of a copy, or directly between nodes of different copies). Every unit comes with a set of its automorphisms, the empty set for a level-$0$ unit. The connector must satisfy:

- *Shift.* The map $(x,j)\mapsto(x,j+1\bmod k_\ell)$ on the nodes of the copies extends, by some permutation of the new switches, to an automorphism $\sigma_\ell$ of the level-$\ell$ unit.

- *Diagonal.* For every automorphism $g$ in the set of $U$, the map $(x,j)\mapsto(gx,j)$, which applies $g$ in every copy at once, extends to an automorphism $g'$ of the level-$\ell$ unit.

The set of the level-$\ell$ unit is $\{\sigma_\ell\}\cup\{g':g$ in the set of $U\}$. A network is *tiered* if it is a level-$L$ unit for some $L\ge1$; its ranks are the level-$0$ units, and $n=k_1\cdots k_L$.

</div>

A rank of a tiered network is named by its digits $x=(x_1,\dots,x_L)$, where $x_\ell$ is the index of the level-$\ell$ copy that contains it. The *level-$j$ units* are the sets of ranks that agree in $x_{j+1},\dots,x_L$; there are $q_j=k_{j+1}\cdots k_L$ of them ($q_L=1$).

#### Examples.

A single switch: $L=1$, the connector is one switch linked to every rank. Leaf–spine and the $k$-ary fat-tree: the hosts of one edge (leaf) switch with that switch form a level-$1$ unit; edge units with the aggregation switches of a pod form a level-$2$ unit; pods with the core switches form the network; each connector is linked to switches of the copies. Rail-optimized networks: a server (its GPUs and an NVLink switch, or a clique) is a level-$1$ unit; $S$ servers and $g$ rail switches form a level-$2$ unit, rail switch $i$ linked to GPU $i$ of every server; such units with spine switches linked to every rail switch form a level-$3$ unit. (T2) holds there because rotating the GPU index in every server at once permutes the rails, although rotating it in one server alone is not a symmetry. The $k_1\times k_2$ torus: a ring is $k_1$ copies of a rank joined by direct links, and the torus is $k_2$ rings with node $x$ of ring $j$ linked to node $x$ of ring $j+1$; the $d$-cube ($k_\ell=2$, the connector a matching of corresponding nodes) and HyperX are built the same way. Not tiered: the dragonfly with consecutive global links, where rotating the routers of every group at once changes the group each global link reaches, so (T2) fails. All of these were checked numerically (Appendix <a href="#app:evidence" data-reference-type="ref" data-reference="app:evidence">15</a>).

<div id="lem:tiered-group" class="lemma">

**Lemma 50** (T43. The group of a tiered network). *Let the network be tiered.*

*(a) On the ranks, $\sigma_\ell$ adds one to the digit $x_\ell$ (mod $k_\ell$) and fixes the other digits. The group generated by the set of the network acts on the ranks as $A=\mathbb Z_{k_1}\times\dots\times\mathbb
Z_{k_L}$ by digit-wise addition without carry, $u\mapsto u+\delta$. It is commutative, acts regularly on the ranks, and every element is induced by an automorphism of the network.*

*(b) Let $B_j=\{\delta:\delta_{j+1}=\dots=\delta_L=0\}$. The classes $u+B_j$ are the level-$j$ units. The *level* of a pair $(u,u+\delta)$, the least $j$ such that one level-$j$ unit contains both, is $\lambda(\delta)=\max\{\ell:\delta_\ell\ne0\}$, independent of $u$, and $\lambda(-\delta)=\lambda(\delta)$.*

*(c) The digits and the action on the ranks are read off the construction in $O(nL)$ time.*

*(d) *Odometer.* Let $P_0$ be the identity of a rank and $P_\ell$ the permutation of the ranks of a level-$\ell$ unit that moves copy $j$ to copy $j+1$ for $j<k_\ell-1$, and copy $k_\ell-1$ to copy $0$ with $P_{\ell-1}$ applied. Then $h=P_L$ adds one to $x_L$ and carries downward; it is a single $n$-cycle, its powers form a second group, isomorphic to $\mathbb Z_n$ and regular on the ranks, with the same units, and the level of $(u,h^du)$ is $\min\{\ell:q_\ell\mid d\}$. If for every $\ell$, applying $P_{\ell-1}$ in one copy only, and the identity in the others, extends to an automorphism of the level-$\ell$ unit, then $h$ is induced by an automorphism of the network. This holds when each connector is attached only at nodes that some extension of $P_{\ell-1}$ fixes (fat-tree, leaf–spine, single switch). It fails for rail-optimized networks, where $h$ is induced by no automorphism in either order of the digits, and for tori and hypercubes.*

</div>

<div class="proof">

*Proof.* (a) By induction on $\ell$, the set of a level-$\ell$ unit generates, on its ranks, the digit-wise action of $\mathbb Z_{k_1}\times\dots\times\mathbb
Z_{k_\ell}$: $\sigma_\ell$ shifts $x_\ell$ and keeps $x_1,\dots,x_{\ell-1}$, and $g'$ acts as $g$ on $x_1,\dots,x_{\ell-1}$ and keeps $x_\ell$. Digit-wise addition is commutative and regular on digit vectors. Each member of the set of a level-$\ell$ unit is an automorphism of that unit, and (T2) at the levels $\ell+1,\dots,L$ lifts it to an automorphism of the network that acts the same way on the ranks; products of automorphisms are automorphisms. (b) $u+\delta$ agrees with $u$ exactly in the digits where $\delta_\ell=0$. (c) Immediate. (d) The map $\iota(x)=x_L+k_Lx_{L-1}+k_Lk_{L-1}x_{L-2}+\dots$ is a bijection of the ranks onto $\{0,\dots,n-1\}$ with $\iota(hx)=\iota(x)+1\bmod n$. The digits $x_L,\dots,x_{\ell+1}$ are the residue of $\iota(x)$ modulo $q_\ell$, so $h$ permutes the level-$\ell$ units and $h^d$ fixes one iff $q_\ell\mid d$. On a level-$\ell$ unit, $P_\ell$ is $\sigma_\ell$ composed with $P_{\ell-1}$ applied in copy $k_\ell-1$ only, so by induction on $\ell$ it extends to an automorphism of the level-$\ell$ unit; at $\ell=L$ this is $h$. The failures are recorded in Appendix <a href="#app:evidence" data-reference-type="ref" data-reference="app:evidence">15</a>. ◻

</div>

Given claimed digits, (T1) and (T2) can be verified by Lemma <a href="#lem:cr" data-reference-type="ref" data-reference="lem:cr">44</a>(c) with the image of every rank individualized, so that only switches are searched.

## Link classes from the ranks alone

In this subsection and the next, $A$ is a finite commutative group, written additively, and the ranks are identified with $A$; on a tiered network these are the digit vectors and the group of Lemma <a href="#lem:tiered-group" data-reference-type="ref" data-reference="lem:tiered-group">50</a>(a). No symmetry is assumed until (b) of the theorem. The *offset* of $(u,v)$ is $\mathrm{off}(u,v)=v-u$. For a link $e$ and $\delta\in A\setminus\{0\}$ let $$L_e(\delta)=\sum_{u\in R}p_e(u,u+\delta),$$ the total load on $e$ of the $n$ flows of offset $\delta$. For a pair $P$ let $\nu_\delta(P)$ be the number of flows of $P$ with offset $\delta$, let $P+a$ be the pair with flows $(u+a,v+a)$, and let $\Phi_A(\mu)$ be the packing that spreads each $\mu_P$ evenly over the $n$ pairs $P+a$, $a\in A$.

<div id="thm:rank-only" class="theorem">

**Theorem 51** (T44. Rank-only reduced LP). *Let $$\mathrm{LP}_A:\quad\max\Bigl\{\textstyle\sum_P\mu_P:\ \frac1n\sum_P\mu_P\sum_{\delta}\nu_\delta(P)L_e(\delta)\le C_e\ \forall e\in E,\ \mu\ge0\Bigr\}.$$ (a) *Always sound.* $\Phi_A(\mu)$ loads every link $e$ by exactly the left-hand side of its row. So $\mu$ is feasible for $\mathrm{LP}_A$ iff $\Phi_A(\mu)$ is a feasible packing, of the same value, and $\mathrm{OPT}(\mathrm{LP}_A)\le\mathrm{OPT}$.*

*(b) *Exact under symmetry.* If every shift $u\mapsto u+a$ is induced by an automorphism (on a tiered network, Lemma <a href="#lem:tiered-group" data-reference-type="ref" data-reference="lem:tiered-group">50</a>(a)), then $\mathrm{OPT}(\mathrm{LP}_A)=\mathrm{OPT}$.*

*(c) *Load classes.* Two links with the same capacity and the same vector $(L_e(\delta))_\delta$ have identical rows; keep one row per such *load class*, and let $m_A$ be their number (links with $L_e\equiv0$ need no row). If $\sigma$ is an automorphism inducing a shift, or fixing every rank, then $L_{\sigma e}=L_e$; hence every load class is a union of link classes of any group $H$ of such automorphisms, and $m_A\le m_H$.*

*(d) The column of $P$ depends only on the counts $\nu_\delta(P)$.*

</div>

<div class="proof">

*Proof.* (a) The load of $P+a$ on $e$ is $\sum_{(u,v)\in F(P)}p_e(u+a,v+a)$. A flow of offset $\delta$ gives $(w,w+\delta)$ with $w=u+a$, which runs over all ranks once as $a$ runs over $A$, so the sum over $a$ is $L_e(\delta)$. (b) Let $\sigma_a$ induce $u\mapsto u+a$ and let $\lambda$ be an optimal packing. A PS pair is determined by its flows, so $\sigma_aP=P+a$, and $A_{\sigma_ae,P+a}=A_{e,P}$ (Lemma <a href="#lem:invariance" data-reference-type="ref" data-reference="lem:invariance">1</a>). Hence $\lambda^a$, defined by $\lambda^a_{P+a}=\lambda_P$, is feasible, and so is the average $\bar\lambda=\frac1n\sum_a\lambda^a$, which has value $\mathrm{OPT}$ and is invariant under the shifts. Then $\Phi_A(\bar\lambda)=\bar\lambda$, so $\bar\lambda$ is feasible for $\mathrm{LP}_A$ by (a). (c) If $\sigma$ induces $u\mapsto u+b$ then $L_{\sigma e}(\delta)=\sum_up_{\sigma e}(u,u+\delta)=\sum_up_e(u-b,u-b+\delta)=L_e(\delta)$ by Lemma <a href="#lem:invariance" data-reference-type="ref" data-reference="lem:invariance">1</a>, and $C_{\sigma e}=C_e$; if $\sigma$ fixes every rank, $p_{\sigma e}(u,v)=p_e(u,v)$. (d) is the form of the row. ◻

</div>

So under packet spraying the group only has to be specified on the ranks: the rows of $\mathrm{LP}_A$ are the true constraints of the expanded packing, whatever the switches do. The load classes are at least as coarse as the link classes of any extension of the shifts to the switches, including all symmetries that fix every rank. Defining classes from the shortest-path DAG of a *single* flow (same depth, same share) is not enough: two links can agree in one flow and differ in the totals $L_e$, and merging them would repeat the failure of Proposition <a href="#prop:classes-match" data-reference-type="ref" data-reference="prop:classes-match">46</a>.

<div id="rem:abelian-A" class="remark">

**Remark 16** (Which group). On a tiered network the product group of Lemma <a href="#lem:tiered-group" data-reference-type="ref" data-reference="lem:tiered-group">50</a>(a) is always available. When the odometer is induced by an automorphism as well (Lemma <a href="#lem:tiered-group" data-reference-type="ref" data-reference="lem:tiered-group">50</a>(d)), $A=\mathbb Z_n$ with $h(u)=u+1$ can be used instead: it has the same units, everything below holds for it, and the subgroup computations of Theorem <a href="#thm:tiered-oracle" data-reference-type="ref" data-reference="thm:tiered-oracle">53</a>(c) become gcds.

</div>

## Reversal and the oracle

<div id="lem:reversal" class="lemma">

**Lemma 52** (T45. Reversal for layer-uniform DAGs). *Let $D$ be the hop-shortest-path DAG from $u$ to $v$ and $V_j$ its nodes at distance $j$ from $u$. Suppose that for every $j$ all nodes of $V_j$ have the same number $a_j$ of out-neighbours in $D$ and the same number $b_j$ of in-neighbours in $D$. Then every link of $D$ from $V_j$ to $V_{j+1}$ carries $1/(|V_j|a_j)$ of the flow $(u,v)$, and its reverse carries the same share of the flow $(v,u)$: $p_{\bar e}(v,u)=p_e(u,v)$ for all $e$. Without the hypothesis this can fail (Appendix <a href="#app:evidence" data-reference-type="ref" data-reference="app:evidence">15</a> records failures on the $5\times5$ torus and on rail-optimized networks).*

</div>

<div class="proof">

*Proof.* By induction all nodes of $V_j$ carry the same amount $1/|V_j|$: each node of $V_j$ sends $1/(|V_j|a_j)$ on each of its $a_j$ out-links, so each node of $V_{j+1}$ receives $b_{j+1}/(|V_j|a_j)$, the same for all, and the total is conserved. The links between $V_j$ and $V_{j+1}$ number $|V_j|a_j$ and share the flow equally. The DAG of $(v,u)$ is the reverse of $D$ (links are full-duplex), with the roles of $a_j$ and $b_j$ exchanged, so by the same argument each reversed link carries one over the number of links between the two layers, the same share. ◻

</div>

Call <span class="upright">(R)</span> the property $C_{\bar e}=C_e$ and $L_{\bar e}(\delta)=L_e(-\delta)$ for all $e,\delta$; it follows from $p_{\bar e}(v,u)=p_e(u,v)$. Let $M_e(\delta)=\frac12(L_e(\delta)+L_e(-\delta))$, which is even in $\delta$, and let $\mathrm{LP}^\pm_A$ be $\mathrm{LP}_A$ with $M_e$ in place of $L_e$. For a pair $P$ let $P^{\mathrm{rev}}$ be the pair with all flows reversed, and $\mu^{\mathrm{rev}}_{P^{\mathrm{rev}}}=\mu_P$.

<div id="thm:tiered-oracle" class="theorem">

**Theorem 53** (T46. The oracle is one spanning tree, found from subgroup sizes). *(a) Under <span class="upright">(R)</span>, $\mu$ is feasible for $\mathrm{LP}^\pm_A$ iff $\frac12(\mu+\mu^{\mathrm{rev}})$ is feasible for $\mathrm{LP}_A$; so both have the same optimum, and rows of $\mathrm{LP}^\pm_A$ with equal capacity and equal $M_e$ merge into classes (at most as many as load classes).*

*(b) For prices $y_e\ge0$, the cost of a pair in $\mathrm{LP}^\pm_A$ is $\sum_{(u,v)\in F(P)}W(\mathrm{off}(u,v))$ with $W(\delta)=\frac1n\sum_ey_eM_e(\delta)=W(-\delta)$. A minimum-cost pair is $(T,T)$, both arborescences on one minimum spanning tree $T$ for the weights $W(\mathrm{off}(u,v))$ on unordered rank pairs.*

*(c) Sort the offset pairs $\{\delta,-\delta\}$ by $W$ as $\delta_1,\delta_2,\dots$ and let $S_j=\langle\delta_1,\dots,\delta_j\rangle$, $S_0=\{0\}$. Some minimum spanning tree uses exactly $n/|S_{j-1}|-n/|S_j|$ links of offset $\pm\delta_j$; at most $\log_2n$ offsets are used. For $A=\mathbb Z_n$, $|S_j|=n/g_j$ with $g_j=\gcd(n,\delta_1,\dots,\delta_j)$. With the table $\bar a_o(\delta)=\frac1n\sum_{e\in o}M_e(\delta)$ over the $m$ classes, one oracle call costs $O(mn+n\log n)$.*

*(d) Without <span class="upright">(R)</span> the weights $W(\delta)=\frac1n\sum_ey_eL_e(\delta)$ of $\mathrm{LP}_A$ need not be even, and a minimum-cost pair is found from one root in $O(mn+n^2)$ (T12 with $r_H=1$).*

</div>

<div class="proof">

*Proof.* (a) Write $\rho_e(\mu)$ for the left-hand side of row $e$ of $\mathrm{LP}_A$. The flows of $P^{\mathrm{rev}}$ have the negated offsets, so by <span class="upright">(R)</span> $\rho_e(\mu^{\mathrm{rev}})=\rho_{\bar e}(\mu)$, and the row of $\mathrm{LP}^\pm_A$ is $\frac12(\rho_e(\mu)+\rho_{\bar e}(\mu))
=\rho_e(\frac12(\mu+\mu^{\mathrm{rev}}))$. If this is at most $C_e$ for all $e$, then $\frac12(\mu+\mu^{\mathrm{rev}})$ is feasible for $\mathrm{LP}_A$; conversely if $\mu$ is feasible for $\mathrm{LP}_A$ then the average of two rows is at most $C_e=C_{\bar e}$. (b) The weights are symmetric. The links of an in-arborescence, with directions forgotten, form a spanning tree of the same cost, so its cost is at least that of $T$, and $T$ directed toward the root attains it; likewise for the out-arborescence. (c) Theorems <a href="#thm:class-kruskal" data-reference-type="ref" data-reference="thm:class-kruskal">31</a> and <a href="#thm:regular" data-reference-type="ref" data-reference="thm:regular">32</a>: after the pairs of offsets $\pm\delta_1,\dots,\pm\delta_j$ are added, the components are the cosets of $S_j$. Computing all $W(\delta)$ from the table costs $O(mn)$, and $S_j$ is maintained as in Theorem <a href="#thm:regular" data-reference-type="ref" data-reference="thm:regular">32</a>, $O(n)$ per enlargement for a commutative group, at most $\log_2n$ enlargements. (d) The weights depend only on the offset, so they are invariant under the shifts. ◻

</div>

<div id="thm:tiered-runtime" class="theorem">

**Theorem 54** (T47. Runtime on tiered topologies). *Let the network be tiered, with $m$ classes. GK on the class-reduced $\mathrm{LP}_A$ returns $\mu$ with $\sum\mu\ge(1-\epsilon)^2\mathrm{OPT}$ in at most $m\lceil\epsilon^{-1}(1+\log_{1+\epsilon}m)\rceil$ iterations, each costing $O(mn+n^2)$, or $O(mn+n\log n)$ under <span class="upright">(R)</span>; $\Phi_A(\mu)$ is a feasible packing of that value, with at most $n$ pairs per representative. The table $\bar a_o(\delta)$ costs $O(n(N+|E|))$, and writing out the packing costs $O(n^2)$ per representative. For $m=O(1)$, $|E|+N=O(n)$ and fixed $\epsilon$ the total, excluding the computation of the classes, is $O(n^2/\epsilon^2)$, and under <span class="upright">(R)</span> $O(n\log n/\epsilon^2)$ plus $O(n^2)$ for the table and the output.*

</div>

<div class="proof">

*Proof.* Theorems <a href="#thm:rank-only" data-reference-type="ref" data-reference="thm:rank-only">51</a> and <a href="#thm:tiered-oracle" data-reference-type="ref" data-reference="thm:tiered-oracle">53</a> with T2 and T9; under <span class="upright">(R)</span> the columns are pairs $(T,T)$, which equal their own reversal, so $\frac12(\mu+\mu^{\mathrm{rev}})=\mu$. Table: let $\sigma_a$ induce $u\mapsto u+a$; classes are $\sigma_a$-invariant (Theorem <a href="#thm:rank-only" data-reference-type="ref" data-reference="thm:rank-only">51</a>(c)), so $\sum_{e\in o}p_e(u_0+a,u_0+a+\delta)=\sum_{e\in o}p_{\sigma_a^{-1}e}(u_0,u_0+\delta)$ is the same for all $a$, and $\sum_{e\in o}L_e(\delta)=n\sum_{e\in o}p_e(u_0,u_0+\delta)$: one flow per offset, each computed in $O(N+|E|)$. ◻

</div>

<div id="rem:classes" class="remark">

**Remark 17** (Computing the classes, and a safety net). The load classes can be obtained (i) exactly from all $n(n-1)$ flows, in $O(n^2D)$ where $D$ bounds the size of a shortest-path DAG; (ii) from random fingerprints $S_e(z)=\sum_\delta z_\delta L_e(\delta)$: for each destination $v$, inject $z_{\mathrm{off}(u,v)}$ at every rank $u$ and spray toward $v$ in one pass, $O(n(N+|E|))$ in total, links with different vectors colliding with negligible probability; or (iii) as the link classes of extensions of the shifts to the switches together with symmetries that fix every rank, by union–find. Whatever classes are used, the exact loads of the final packing are $\sum_\delta x_\delta L_e(\delta)$ with $x_\delta=\frac1n\sum_P\mu_P\nu_\delta(P)$, computable by the same $n$ passes with $z=x$; dividing all rates by $\max(1,\max_e\mathrm{load}_e/C_e)$ makes the output feasible unconditionally. Wrong classes, or shifts that are not symmetries, can therefore only cost rate, never feasibility.

</div>

## Closed form: no GK at all

#### Setting.

As above, $A$ is commutative, the ranks are identified with $A$, and every shift is induced by an automorphism; fix a chain of subgroups $0=B_0<B_1<\dots<B_L=A$. The *level-$j$ units* are the classes $u+B_j$; there are $q_j=n/|B_j|$ of them, and each level-$j$ unit consists of $k_j=|B_j|/|B_{j-1}|$ level-$(j-1)$ units. The *level* of an offset is $\lambda(\delta)=\min\{j:\delta\in B_j\}$; $u$ and $u+\delta$ lie in one level-$j$ unit iff $\delta\in B_j$, so the level of the pair $(u,u+\delta)$ is $\lambda(\delta)$ for every $u$, and $\lambda(-\delta)=\lambda(\delta)$. On a tiered network the $B_j$ of Lemma <a href="#lem:tiered-group" data-reference-type="ref" data-reference="lem:tiered-group">50</a>(b) give the units of the construction; for the odometer’s $\mathbb Z_n$, $B_j=q_j\mathbb Z_n$ (Lemma <a href="#lem:tiered-group" data-reference-type="ref" data-reference="lem:tiered-group">50</a>(d)). A *hierarchical tree* is a spanning tree on the ranks with exactly $\nu^\star_j=q_j(k_j-1)$ links of level $j$ for every $j$ (a spanning tree inside each level-$1$ unit, then $k_2-1$ links joining the level-$1$ units inside each level-$2$ unit, and so on). For a pair $P$ let $c_e(P)=\frac1n\sum_{(u,v)\in F(P)}L_e(\mathrm{off}(u,v))$, its coefficient in row $e$ of $\mathrm{LP}_A$. Row $e$ is *level-monotone* if $L_e(\delta)=\ell_e(\lambda(\delta))$ depends on $\delta$ only through the level and $\ell_e$ is nondecreasing ($\ell_e(0)=0$).

<div id="thm:tiered-closed" class="theorem">

**Theorem 55** (T48. Single-row certificate; level-monotone bottlenecks). *Let $T^\star$ be a spanning tree on the ranks, $c^\star_e=c_e((T^\star,T^\star))$, $\mu^\star=\min\{C_e/c^\star_e:c^\star_e>0\}$, and let $e_0$ be a link attaining the minimum (a *bottleneck* of $T^\star$).*

*(a) *Certificate.* If $(T^\star,T^\star)$ has the least coefficient in row $e_0$ among all pairs, then $\mathrm{OPT}=\mu^\star$. The shifted pairs $(T^\star,T^\star)+a$, $a\in A$, at equal rates of total $\mu^\star$, are an optimal packing (at most $n$ distinct pairs), and instantiated once each under tree-coupled max-min fairness they deliver exactly $\mathrm{OPT}$. The condition is one oracle call with all price on $e_0$: a minimum in- plus out-arborescence for the weights $L_{e_0}(\mathrm{off}(u,v))$ from one root (Theorem <a href="#thm:tiered-oracle" data-reference-type="ref" data-reference="thm:tiered-oracle">53</a>(d)), or one minimum spanning tree under <span class="upright">(R)</span>.*

*(b) *Level-monotone bottleneck.* If row $e_0$ is level-monotone, every hierarchical tree satisfies the condition of (a) on row $e_0$. So if a hierarchical tree $T^\star$ has a level-monotone bottleneck, it is optimal and $\mathrm{OPT}=nC_{e_0}/\bigl(2\sum_j\nu^\star_j\ell_{e_0}(j)\bigr)$.*

*(c) If every row is level-monotone (the earlier form of this theorem), every hierarchical tree is optimal and $\mathrm{OPT}=\min_e nC_e/\bigl(2\sum_j\nu^\star_j\ell_e(j)\bigr)$.*

*The schedule is written down in $O(n^2)$ time, its size. $\mu^\star$ needs the loads of one expansion, $n$ passes as in Remark <a href="#rem:classes" data-reference-type="ref" data-reference="rem:classes">17</a>, and the check in (a) one oracle call.*

</div>

<div class="proof">

*Proof.* (a) Every pair $P$ has $c_{e_0}(P)\ge c^\star_{e_0}$, so every $\mu$ feasible for $\mathrm{LP}_A$ has $c^\star_{e_0}\sum_P\mu_P\le\sum_P\mu_Pc_{e_0}(P)\le
C_{e_0}$, i.e. $\mathrm{OPT}(\mathrm{LP}_A)\le\mu^\star$, and $\mathrm{OPT}(\mathrm{LP}_A)=\mathrm{OPT}$ by Theorem <a href="#thm:rank-only" data-reference-type="ref" data-reference="thm:rank-only">51</a>(b). Conversely, $\mu^\star$ on the single column $(T^\star,T^\star)$ is feasible for $\mathrm{LP}_A$ by the choice of $\mu^\star$, and its expansion is a feasible packing of the same value by Theorem <a href="#thm:rank-only" data-reference-type="ref" data-reference="thm:rank-only">51</a>(a). Each distinct shifted pair $(T^\star,T^\star)+a$ comes from the same number of elements $a$ (a coset of the stabilizer), so the distinct images carry equal rates; that allocation is feasible, so by T3 max-min fairness gives every instantiated pair at least as much, and the total cannot exceed $\mathrm{OPT}$. The pricing statement is Theorem <a href="#thm:tiered-oracle" data-reference-type="ref" data-reference="thm:tiered-oracle">53</a>(b),(d) with $y=\mathbf 1_{e_0}$.

\(b\) For a spanning tree $S$ let $N_{\ge j}(S)$ be its number of links of level at least $j$. Contracting every level-$(j-1)$ unit shows $N_{\ge j}(S)\ge q_{j-1}-1$, and for a hierarchical tree $N_{\ge j}(T^\star)=\sum_{i\ge j}(q_{i-1}-q_i)=q_{j-1}-1$. For a pair $P$ whose arborescences have underlying trees $S_1,S_2$, a level-monotone row gives $c_{e_0}(P)=\frac1n\sum_{j\ge1}\bigl(N_{\ge j}(S_1)+N_{\ge j}(S_2)\bigr)\bigl(\ell_{e_0}(j)-\ell_{e_0}(j-1)\bigr)
\ge\frac2n\sum_{j\ge1}(q_{j-1}-1)\bigl(\ell_{e_0}(j)-\ell_{e_0}(j-1)\bigr)=c^\star_{e_0}$, since every increment is nonnegative, and $c^\star_{e_0}=\frac2n\sum_j\nu^\star_j\ell_{e_0}(j)$. Apply (a).

\(c\) By (b) applied to every row, $(T^\star,T^\star)$ minimizes every row; in particular its bottleneck row. ◻

</div>

<div id="rem:fast-inside" class="remark">

**Remark 18** (Choosing $T^\star$; fast links inside servers). Links inside a server are loaded by sends within the server and not by sends between servers, so their rows are not level-monotone; only the bottleneck row has to be. The rows that are not level-monotone still depend on the shape of $T^\star$ within a level, which moves the bottleneck. Example: $S$ servers of $g$ ranks, each rank linked through its own NIC to one shared outside switch (capacity $C_{\mathrm{net}}$), and inside every server either a clique (capacity $C_{\mathrm{nv}}$ per link) or an NVLink switch (capacity $C_{\mathrm{nv}}$ per rank–switch link), with $A=\mathbb Z_g\times\mathbb Z_S$ or the odometer. Take $T^\star$ to be a star in every server plus a star of servers. The outside rows have $\ell=(0,1)$ and are level-monotone with $c^\star=2(S-1)/n$; the inside rows have $c^\star=2/g$ (clique) and $c^\star=2(g-1)/g$ (switch), whereas a path inside a clique server puts $(g-1)/g$ on the links joining neighbours, a factor $(g-1)/2$ more. By (b) the hierarchical tree is optimal, with $\mathrm{OPT}=nC_{\mathrm{net}}/(2(S-1))$, iff $$C_{\mathrm{nv}}\ \ge\ \frac{S}{S-1}\,C_{\mathrm{net}}\ \ \text{(clique)},\qquad
C_{\mathrm{nv}}\ \ge\ \frac{S(g-1)}{S-1}\,C_{\mathrm{net}}\ \ \text{(switch)}.$$ Below these thresholds $\mathrm{OPT}=n\bigl(C_{\mathrm{net}}+(g-1)C_{\mathrm{nv}}\bigr)/(2(n-1))$ (clique) and $n(C_{\mathrm{net}}+C_{\mathrm{nv}})/(2(n-1))$ (switch). Upper bound: every flow uses exactly one link leaving its source, an outside link or an inside one, so $2(n-1)\sum\mu$ is at most the total capacity of the links leaving ranks, $nC_{\mathrm{net}}+n(g-1)C_{\mathrm{nv}}$ resp. $nC_{\mathrm{net}}+nC_{\mathrm{nv}}$. It is attained by putting weight $r$ on $T^\star$ and $1-r$ on a tree with no links inside servers, where $r$ is chosen so that both kinds of rows reach capacity together. With an NVLink switch, the NIC hop matters: if a rank reaches the outside switch in one hop, its server peers are two hops away both through NVLink and through the outside, and hop-count spraying sends half of the traffic inside a server over the NICs. On rail-optimized networks, where (R) fails, the certificate of (a) still held for the servers-first hierarchical tree when NVLink was fast (Appendix <a href="#app:evidence" data-reference-type="ref" data-reference="app:evidence">15</a>).

</div>

For the $k$-ary fat-tree, (c) reproduces Corollary <a href="#cor:fattree" data-reference-type="ref" data-reference="cor:fattree">13</a>(a), now with a group on the ranks that is written down rather than given, and with a schedule of exactly $n$ pairs.

# Open problems

<div class="conjecture">

**Open problem 1** (P1, exact solution for small $m_H$). For $m_H=2$, $\mathrm{RLP}_H$ can be solved exactly with polynomially many oracle calls by maximizing the concave piecewise-linear function $f(\eta)=\min_T\eta^\top\bar A_{\cdot,T}$ on the segment $\{\eta\ge0:b^\top\eta=1\}$ ($\mathrm{OPT}=1/\max f$).

</div>

<div class="conjecture">

**Open problem 2** (P2, desymmetrized tree count). On the $k\times k$ torus ($k\ge3$), is there an optimal packing with $O(1)$ trees? Any optimum saturates all $4n$ arcs with trees of load exactly $2(n-1)$, so at least $3$ trees are needed; symmetric optima need $\ge n/2$ (Theorem <a href="#thm:tree-lb" data-reference-type="ref" data-reference="thm:tree-lb">17</a>).

</div>

<div class="conjecture">

**Open problem 3** (P3, sub-quadratic oracle beyond regular actions). Theorem <a href="#thm:regular" data-reference-type="ref" data-reference="thm:regular">32</a> gives an $o(n^2)$ oracle when $H$ acts regularly on $R$. For general transitive (or intransitive) actions, can the component counts $\kappa_j$ of Theorem <a href="#thm:class-kruskal" data-reference-type="ref" data-reference="thm:class-kruskal">31</a> be computed in $o(n^2)$ (e.g. via indices of subgroups generated by a point stabilizer and pair-class elements)?

</div>

<div class="conjecture">

**Open problem 4** (P4, near-symmetric topologies). If a few links of an $H$-symmetric topology fail or degrade, can the symmetric solution be repaired with a provable loss bound in terms of the number of affected arcs?

</div>

<div class="conjecture">

**Open problem 5** (P5, choosing representatives for repacking). Among the optimal solutions of $\mathrm{RLP}_H$, is there always one whose logical load $x$ decomposes exactly into $O(m_H+|\{c:N_c>0\}|)$ trees, or does some symmetric topology force $\Omega(n)$ for every choice?

</div>

<div class="conjecture">

**Open problem 6** (P6, which logical loads need few pairs under rank-transitive symmetry). PS model, $H$ transitive on the ranks, $m_H$ possibly large. Let $\mu$ be an optimum of $\mathrm{RLP}_H$ and $x$ the logical load of $\Phi(\mu)$ (Lemma <a href="#lem:xload" data-reference-type="ref" data-reference="lem:xload">20</a>): the rate on each ordered rank pair, constant on logical-link classes. By Theorem <a href="#thm:repack" data-reference-type="ref" data-reference="thm:repack">21</a>, *any* pairs $P_i$ with weights $w_i\ge0$ and $\sum_i w_i\mathbf 1_{P_i}=x$ form an optimal packing with the same physical loads, whether or not the $P_i$ are symmetric under $H$ or under any other symmetry.

*Original question, now answered.* Does $x$ always have such a decomposition with $O(n)$, or at least $o(n^2)$, pairs, for every optimum or for a suitable one? No: on the complete graph with a composite number $n$ of ranks, capacity $1$ inside the cosets of $p\mathbb Z_n$ and $\epsilon\le1/n$ between them, every optimal packing needs at least $n^2/(2p)$ pairs, $n^2/4$ for even $n$, both for $H$ the rotations (regular, $m_H=n-1$) and for $H$ the coset-preserving permutations ($m_H=2$) (Theorem <a href="#thm:coset-lb" data-reference-type="ref" data-reference="thm:coset-lb">41</a>). The obstruction is a tight cut (Lemma <a href="#lem:cut-count" data-reference-type="ref" data-reference="lem:cut-count">40</a>), not dimension: the argument of T32 gives at most $n-1$ here (Lemma <a href="#lem:dH" data-reference-type="ref" data-reference="lem:dH">37</a>).

*Known positive cases.* At most $m_Hn$ pairs when $H$ is regular on the ranks (T30); at most $7n-10$ pairs for near-uniform circulant loads on the complete graph (Theorem <a href="#thm:circ-cover" data-reference-type="ref" data-reference="thm:circ-cover">38</a>); at most $2n-3$ pairs for every direction-symmetric circulant load on the complete graph with $n$ prime, and $n+2k-2$ for loads on $k$ chord lengths coprime to $n$ (Theorem <a href="#thm:coprime-cover" data-reference-type="ref" data-reference="thm:coprime-cover">39</a>).

*Still open.* (a) Complete graph, composite $n$: are nearly tight coset cuts the only obstruction? For instance, if for every proper nontrivial subgroup of $\mathbb Z_n$ the slack $s$ of its coset partition (Lemma <a href="#lem:cut-count" data-reference-type="ref" data-reference="lem:cut-count">40</a>) is at least $\theta X$, is the load covered by $O_\theta(n)$ pairs? (b) Direction-asymmetric circulant loads on a prime number of ranks under rotations alone. (c) Networks with switches, where crossing logical links share physical links: when does a regular rank symmetry with many link classes still give $o(m_Hn)$ pairs?

*Not the question:* how many trees a *symmetric* realization of $\mu$ needs (at least $n/2$ by T20; T30’s bound $m_H|H_R|$ concerns it).

</div>

<div class="conjecture">

**Open problem 7** (P7, the best regular group). A topology can have many groups that are regular on the ranks, with different numbers of link classes. Find one that minimizes $m_A$ (hence GK iterations and the tree bound $m_A\,n$), or more generally a group minimizing $m_H\,|H_R|$. Example: on the $4\times4$ HyperX with $4$ hosts per switch the procedure of Section <a href="#sec:find" data-reference-type="ref" data-reference="sec:find">12</a> returns a commutative group with $m_A=8$, while colour refinement sees $3$ link colours; any group that is commutative on all nodes has $m_A\ge8$ there, and whether a non-commutative regular group does better is open.

</div>

<div class="conjecture">

**Open problem 8** (P8, no dead ends). If some group regular and commutative on the ranks exists, does every generator accepted under rules (C), (D), (F) of Section <a href="#sec:find" data-reference-type="ref" data-reference="sec:find">12</a> extend to a group regular on the ranks (possibly a different one), so that the procedure never backtracks across generators and runs in polynomial time? (Theorem <a href="#thm:reach" data-reference-type="ref" data-reference="thm:reach">48</a> only says that a good branch always exists. No dead end across generators occurred on any commutative test case.) Same question for the solvable case with a suitable order of targets.

</div>

<div class="conjecture">

**Open problem 9** (P9, recognizing tiered networks). Given only the graph, decide whether it is tiered (Definition <a href="#def:tiered" data-reference-type="ref" data-reference="def:tiered">3</a>) and find the copies and digits, in polynomial time. Hop distances do not suffice: on rail-optimized networks the GPUs of one server and of one rail are both two hops apart, and the two groupings cross. Since $\mathrm{LP}_A$ is sound for any identification of the ranks with $A$ (Theorem <a href="#thm:rank-only" data-reference-type="ref" data-reference="thm:rank-only">51</a>(a)) and claimed digits can be verified (the remark after Lemma <a href="#lem:tiered-group" data-reference-type="ref" data-reference="lem:tiered-group">50</a>), a heuristic recognizer suffices in practice. Also: conditions under which the bottleneck of a hierarchical tree is level-monotone (Theorem <a href="#thm:tiered-closed" data-reference-type="ref" data-reference="thm:tiered-closed">55</a>(b)), and computing the load classes of Theorem <a href="#thm:rank-only" data-reference-type="ref" data-reference="thm:rank-only">51</a> deterministically in $O(n(N+|E|))$.

</div>

<div class="conjecture">

**Open problem 10** (P10, equal-rate pair covers under commutative regular symmetry). Under packet spraying the necessary count $D_P$ of Proposition <a href="#prop:lcd-ps" data-reference-type="ref" data-reference="prop:lcd-ps">25</a>(a) is not always enough, not even when $H$ acts regularly on the ranks (Propositions <a href="#prop:pair-split" data-reference-type="ref" data-reference="prop:pair-split">26</a>(b) and <a href="#prop:regular-gap" data-reference-type="ref" data-reference="prop:regular-gap">27</a>). Is it enough when $H$ is commutative and acts regularly, as for rings and tori under rotations and translations? In the regular case every class of ordered rank pairs has $n$ members, so $D^\pm_P=n$ (the counts $\nu^{\mathrm{in}}_c(P)$ sum to $n-1$, which is prime to $n$) and $D_P$ is $n$ or $n/2$ (the numbers $s_c$ of arcs of $P$ in the classes $c$ sum to $2(n-1)$), the latter exactly when $n$ is even and every $s_c$ is even. The question is then whether the load $s_c/2$ on every ordered rank pair of class $c$ is the load of $n/2$ pairs. Another pair with the same class load does not help there, since it also has $D^\pm=n$, whereas for other groups Proposition <a href="#prop:lcd-ps" data-reference-type="ref" data-reference="prop:lcd-ps">25</a>(b) applies to every pair $P'$ with $y^{P'}=y^P$. The obstruction of Proposition <a href="#prop:regular-gap" data-reference-type="ref" data-reference="prop:regular-gap">27</a> needs an involution and an element of odd order that generate a group of order divisible by $4$, which a commutative group never has. Also: for which other transitive groups is $D_P$ enough, and how fast can a class load be split? (For arbitrary loads the question is NP-hard, Proposition <a href="#prop:pair-split" data-reference-type="ref" data-reference="prop:pair-split">26</a>(c).) Evidence in Appendix <a href="#app:evidence" data-reference-type="ref" data-reference="app:evidence">15</a>: yes for every class load under $\mathbb Z_4$, $\mathbb Z_2^2$, $\mathbb Z_6$, $\mathbb Z_8$, $\mathbb Z_2\times\mathbb Z_4$, $\mathbb Z_2^3$ and for sampled ones under $\mathbb Z_{10}$, $\mathbb Z_{12}$, $\mathbb Z_2\times\mathbb Z_6$; up to order $8$ a cover is always formed by the $n/2$ translates of one pair by the elements of a subgroup of index $2$. Among other groups, yes under $S_3$, $D_4$, $Q_8$ (all class loads), under $D_5$, $D_6$ and the dicyclic group of order $12$ (sampled), and for the transitive groups tested on $6$, $7$ and $8$ ranks.

</div>

# Computational evidence (not proof)

Exact LPs by column generation with \[DC\]’s MST pricing (scipy/HiGHS):

- $\mathrm{OPT}=\mathrm{OPT}(\mathrm{RLP}_H)$ on 8 named instances (rings $n=6,7$; tori $3\times3$, $4\times4$; stars $n=6,7$; 4-ary fat-tree uniform and tapered $(1,0.25,0.1)$) and 65 random connected cyclic $\mathbb Z_k$-lifts ($k\in\{2,3,4\}$, 3–7 base nodes, capacities in $\{1,2,3\}$, $|E|\le 56$); no mismatch.

- Closed forms of Corollaries <a href="#cor:arc-transitive" data-reference-type="ref" data-reference="cor:arc-transitive">12</a>–<a href="#cor:fattree" data-reference-type="ref" data-reference="cor:fattree">13</a> matched all 8 named instances (e.g. tapered fat-tree $0.26667=\frac{16\cdot0.1}{6}$).

- Theorem <a href="#thm:mmf-exact" data-reference-type="ref" data-reference="thm:mmf-exact">14</a>: tree-coupled max-min on one class gave exactly OPT on torus $3\times3$ (18 trees), ring 5, star 5, fat-tree $k=4$ uniform and tapered (64 trees).

- Theorems <a href="#thm:class-kruskal" data-reference-type="ref" data-reference="thm:class-kruskal">31</a>–<a href="#thm:regular" data-reference-type="ref" data-reference="thm:regular">32</a>: class-by-class Kruskal vs. the full projection + MST oracle, random class-tied prices, 377 price vectors on rings ($n=7,8,9,12$), tori $3$–$5$ (full group and translations only), 4-cube, fat-trees $k=4,6$ (uniform and tapered), and 25 random cyclic lifts with one base rank; MST costs agreed in all cases, and at most $\log_2 n$ classes were ever used.

- P6: exact MILP over all $1296$ spanning trees of $K_6$ with two random circulant capacity vectors near uniform: best exact covers found use $8$ trees (vs. $L_x=15$); the solver’s lower bound was $5$ after 400 s, so optimality is not established.

- Theorem <a href="#thm:circ-cover" data-reference-type="ref" data-reference="thm:circ-cover">38</a>: for $n=4,\dots,14$ the family $\mathcal F_n$ was built explicitly; all members are spanning trees, $|\mathcal F_n|=7n-10$ (before merging duplicates), every chord-class indicator lies in the span of the family (rank test), the explicit $\beta$ of the proof satisfies $M\beta=J$ to $10^{-15}$ with all entries positive, and the bound $\eta_n\ge\min\beta/\max\sum_d|\alpha_{d,\cdot}|$ with least-norm $\alpha$ was $0.070, 0.048, 0.020, 0.022, 0.014, 0.012,
  0.0097, 0.0098, 0.0074, 0.0068, 0.0057$.

- Theorem <a href="#thm:coprime-cover" data-reference-type="ref" data-reference="thm:coprime-cover">39</a>: the construction run in exact rational arithmetic for $n\in\{3,5,7,11,13,17,19,23\}$ (all chord lengths) and composite $n\in\{8,9,12,15,16,21,25,30,32\}$ (lengths coprime to $n$), 40 random loads each with about a quarter of the lengths set to zero: every member is a spanning tree, the cover is exact, and the number of distinct trees never exceeded $n+2k-2$ (and reached it).

- Theorem <a href="#thm:coset-lb" data-reference-type="ref" data-reference="thm:coset-lb">41</a>: LP by column generation (SR) for $n\in\{4,6,8,9,10,12,15\}$ with $\epsilon=1/(2n)$: $\mathrm{OPT}$ equals $\epsilon n^2/(2p)$, every tree of the LP optimum has exactly $p-1$ crossing links, every crossing link is saturated, and the basic optimum used $4,9,16,21,28,43,61$ trees ($\ge n^2/(2p)$).

- P5: exact MILP over all $1296$ spanning trees on a single switch with $n=6$, $H=\mathbb Z_6$: the minimum number of trees whose weighted sum is rotation-invariant is exactly $3$ (vs. $6$ for the Hamiltonian-path representative, Proposition <a href="#prop:repack-lb" data-reference-type="ref" data-reference="prop:repack-lb">22</a>(c), and $2$ when matching physical loads only).

- Theorem <a href="#thm:lcd" data-reference-type="ref" data-reference="thm:lcd">23</a>, Propositions <a href="#prop:lcd-distinct" data-reference-type="ref" data-reference="prop:lcd-distinct">24</a> and <a href="#prop:lcd-ps" data-reference-type="ref" data-reference="prop:lcd-ps">25</a>, Remark <a href="#rem:lcd-examples" data-reference-type="ref" data-reference="rem:lcd-examples">6</a> and P10 (scripts `lcd_repacking_experiment.py`, `lcd_ps_experiment.py` and `lcd_pair_idp_exhaustive.py` in `code/`; class loads in exact rational arithmetic, covers checked as integer identities). On $143$ cases (a single switch with $n=4,\dots,9$ under $S_n$, $D_n$ and $\mathbb Z_n$, with a Hamiltonian path, a star and the double star of Proposition <a href="#prop:star2" data-reference-type="ref" data-reference="prop:star2">18</a>; rings; tori $3\times3$ to $6\times6$ and hypercubes $d=3,4,5$ under the translations and the full group, with combs, snakes, binomial trees, Gray-code paths and random spanning trees; the $4$-ary fat-tree, leaf–spine $4\times4$ and tiered networks with digits $(2,3)$, $(3,2)$, $(2,2,2)$, $(4,2,4)$ under the digit shifts and the full wreath product; the coset network of Theorem <a href="#thm:coset-lb" data-reference-type="ref" data-reference="thm:coset-lb">41</a> with the tree $T_0$ of Remark <a href="#rem:lcd-examples" data-reference-type="ref" data-reference="rem:lcd-examples">6</a>(iv), where $D_{T_0}=9,16,27,36$ under $H'$ for $n=6,8,9,12$) $D_T$ was computed, and in the $141$ with $D_T\le300$ matroid partition found $D_T$ edge-disjoint spanning trees of $M_T$, which covered $D_Ty^T$ exactly, every time (the other two, random trees under the wreath product with digits $(4,2,4)$, have $D_T=384$, too many for the pure-Python packing). $D_T$ divided $|H\cdot T|$ in all $136$ cases where the class was enumerated (up to $181440$ trees) and was smaller in $62$ of them; the bound $1/\omega_T$ of Proposition <a href="#prop:lcd-distinct" data-reference-type="ref" data-reference="prop:lcd-distinct">24</a>(d) equalled $D_T$ in $51$ cases. An exact MILP over all spanning trees of the support ($n\le7$, the $3\times3$ torus, the $3$-cube) found the least number of distinct trees with any rates in $47$ cases: it equalled $D_T$ in $36$ and was smaller in $11$ (e.g. $4$ vs. $5$ for $n=5$, $4$ vs. $6$ for the double star with $n=6$, $6$ vs. $9$ on the $3\times3$ torus under the translations). The proposed search over $l$ ($D_T=3,4,6$): only multiples of $D_T$ passed, the packing check never failed once the divisibility check passed, and a plain binary search on $[1,3D_T]$ returned $3D_T$. Distinct trees, plain packing vs. peeling: $5,7,9$ vs. $4,5,6$ under $S_5,S_7,S_9$; $9$ vs. $6$ for the comb on the $3\times3$ torus; $4,8,14$ vs. $4,8,13$ for chains with $p=(2,3),(2,3,5),(2,3,5,7)$ ($D_{T^\star}=6,30,210$). PS: for $216$ random pairs with the two arborescences on different trees ($n=4,\dots,8$, $H=\mathbb Z_n,D_n,S_n,\mathbb Z_2^d$), $D_P<D^\pm_P$ in $62$, and $D_Py^P$ always split into $D_P$ pairs (exact integer test of the split system). For the pair polytope $\Pi=\mathrm{conv}\{\mathbf 1_R+\mathbf 1_D\}$ (common root), every integer point of $l\Pi$ is a sum of $l$ pairs for $n=3$, $l\le4$, and $n=4$, $l\le3$ (exhaustive; for $n=4$, $l=3$, $1\,277\,316$ integer points pass the cut tests, and the $134\,580$ that are not sums of $3$ pairs all lie outside $3\Pi$ by LP), and at all $7\,703$ integer points of $l\Pi$ visited by random walks ($n=5,6,7$, $l=2,3$).

- Proposition <a href="#prop:pair-split" data-reference-type="ref" data-reference="prop:pair-split">26</a> and P10 (script `lcd_ps_p10.py` in `code/`): for the pair of (b), all $96$ pairs inside the support of $y^P$ differ from $y^P$, and the exact split test finds covers by $l=2,4,6$ pairs and none by $l=1,3,5$. No example with fewer ranks has $D_P=1$: every integer point of $\Pi$ is one pair for $n\le5$ ($64\,635$ integer points pass the cut tests for $n=5$). For $n=6$ and $H$ generated by one involution $h$: if $h$ fixes no rank, all $600$ invariant integer points of $\Pi$ are class loads with $D_P=1$ and $96$ of them are not one pair; if $h$ fixes $2$ or $4$ ranks, none of the $258$ resp. $13\,972$ fails. Regular groups: every class load with $D_P=n/2$ splits into $n/2$ pairs under $\mathbb Z_4,\mathbb Z_2^2$ ($9$, $7$ class loads), $\mathbb Z_6,S_3$ ($115$, $105$) and $\mathbb Z_8,\mathbb Z_2\times\mathbb Z_4,\mathbb Z_2^3,D_4,Q_8$ ($1658$, $1554$, $1394$, $1510$, $1598$), each enumerated through all in- and out-arborescences, and at $500$, $100$, $100$ sampled class loads under $\mathbb Z_{10}$, $\mathbb Z_2\times\mathbb Z_6$, $\mathbb Z_{12}$. Transitive groups $S_3\times\mathbb Z_2$ and $A_4$ on $6$ ranks: all $5$ invariant integer points of $3\Pi$ split into $3$ pairs. The reduction in (c) agreed with brute force on $950$ random loads ($n=3,4,5$).

- Proposition <a href="#prop:regular-gap" data-reference-type="ref" data-reference="prop:regular-gap">27</a> and P10 (script `lcd_ps_p10b.py` in `code/`): for $A_4$ on $12$ ranks the pair of (a) rooted at the identity has $D_P=6$ and $D^\pm_P=12$; the $192$ in- and $192$ out-arborescences with one arc of class $b$ in every rung but the root’s give an exact cover by $l=12$ pairs and none by $l=6$ or $18$, and the general split test of Proposition <a href="#prop:pair-split" data-reference-type="ref" data-reference="prop:pair-split">26</a> (all cut conditions, nothing else assumed) puts the load in $6\Pi$ but finds no $6$ pairs; for $S_4$ on $24$ ranks ($9216$ arborescences of each kind) there is a cover by $24$ pairs and none by $12$. The example was found by sampling class loads concentrated on $2$ or $3$ classes: $4$ of $120$ such loads under $A_4$ do not split into $6$ pairs, all of the type of Proposition <a href="#prop:regular-gap" data-reference-type="ref" data-reference="prop:regular-gap">27</a> ($6$ on a class of order $2$ and $5$ on a class of order $3$), while all $150$ random class loads under $A_4$ split, as do $120$ concentrated and $150$ random ones under each of $D_5$, $D_6$ and the dicyclic group of order $12$, and $120$ concentrated ones under each of $\mathbb Z_{10}$, $\mathbb Z_{12}$, $\mathbb Z_2\times\mathbb Z_6$. Order $8$: every class load is covered by the $4$ translates $kQ$, $k\in K$, of one pair $Q$ rooted at the identity, for some subgroup $K$ of index $2$ (for $\mathbb Z_8$ by its only one; for $\mathbb Z_2\times\mathbb Z_4$, $\mathbb Z_2^3$, $D_4$ and $Q_8$ each single $K$ misses $40$ to $100$ class loads). Transitive groups that are not regular and have a class not closed under reversal (sampled pairs, exact split test of every class load whose $D_P$ is below every sampled $D^\pm$): $3$ groups on $6$ ranks and $5$ on $8$ ranks with $7$ to $41$ such loads each, no failure (the group of order $21$ found on $7$ ranks had none).

- Theorems <a href="#thm:multi-obj" data-reference-type="ref" data-reference="thm:multi-obj">28</a>–<a href="#thm:multi-lcd" data-reference-type="ref" data-reference="thm:multi-lcd">30</a> (script `multi_ar.py` in `code/`; PS, with the symmetric pairs $(T,T)$ of all spanning trees $T$ of every set as columns, an $H$-invariant family for which the proofs are the same; LPs with scipy/HiGHS, covers checked in exact rational arithmetic). On $7$ networks (rails of $4$ servers with $3$ and $4$ GPUs, one uplink of capacity $1$ per server and NVLink links of capacity $4$, under the rotations of the servers and of the GPU index, and with $3$ GPUs also under all permutations of both, $|H|=144$; the $4$-ary fat-tree with core links of capacity $\frac14$ and $1$, the sets being the hosts in the same position of every pod, under the digit shifts; a single switch with the overlapping cyclic windows of $4$ of $6$ and of $3$ of $7$ ranks under the dihedral group) $K\,\mathrm{OPT}_{\min}=\mathrm{OPT}_{\mathrm{sum}}=\mathrm{OPT}(\mathrm{RLP}^K_H)$, the expansion gave every set $\mathrm{OPT}_{\mathrm{sum}}/K$ with no link overloaded, and for every representative whose class alone is optimal ($16$ in each of the first six networks, $3$ in the last) the cover by $KD^1_T$ symmetric pairs of Theorem <a href="#thm:multi-lcd" data-reference-type="ref" data-reference="thm:multi-lcd">30</a>(b),(d) reproduced the physical and the per-set logical loads exactly; $D^1_T\in\{1,2,4\}$, against class sizes $|H\cdot(1,T)|$ up to $36$. The solver’s own total-maximizing optimum was unfair in $6$ of the $7$ networks, for example $(\frac23,0,0,0)$ on the rails with $4$ GPUs.

- Proposition <a href="#prop:star2" data-reference-type="ref" data-reference="prop:star2">18</a>: LP over $\{P,D\}$ equals OPT for $n=4,6,8,10$.

- Section <a href="#sec:find" data-reference-type="ref" data-reference="sec:find">12</a>: a pure-Python prototype (`code/find_regular_group.py`) was run on 24 topologies; every returned table was re-verified (automorphisms, closure under the generators on the ranks, no element fixing a rank). A group regular on the ranks was found, with no dead end across generators, on rings ($n=12,15$), tori ($4\times4$, $5\times5$, $4\times6$, $6\times6$ with two capacities, $4\times4\times4$, $16\times16$, $8\times8\times8$), hypercubes ($d=3,4,6,9$), single switches ($n=8,30$), leaf–spine networks, fat-trees ($k=4,6,8,12,16$; $m_A=6$ in all), and HyperX ($3\times4$, $4\times4$); all of these groups are commutative and were found under rules (C)+(D). Fat-tree $k=16$ ($n=1024$, $N=1344$): 1113 refinements, no dead end, 25 s. Non-commutative regular groups were found with the general conjugation map on cube-connected cycles ($d=3$: $n=24$; $d=4$: $n=64$) and on a 6-rank dragonfly. On the Petersen graph (no regular group exists) the procedure returned a group of size $5$; on a 72-rank dragonfly ($a=4,h=2,p=2$, consecutive global links) it returned a free group of size $36$ within its budget ($r_A=2$); whether that topology has a regular group was not determined.

- Propositions <a href="#prop:even-set" data-reference-type="ref" data-reference="prop:even-set">45</a>–<a href="#prop:classes-match" data-reference-type="ref" data-reference="prop:classes-match">46</a> (`code/expansion_experiment.py`), ratio of delivered rate to OPT with equal rates: ring $n=8,16$ with identity plus reflections $0.875$, $0.938$ ($=(n-1)/n$), rotations $1$; torus $k=5,6,8$, comb expanded over the translations found by the procedure $0.600,0.583,0.562$ ($=(k+1)/(2k)$), comb and its transpose over the same group $1.000$; comb and transpose over one arbitrary symmetry $v_0\mapsto u$ per rank $u$ ($2n$ trees) $0.923, 0.897,
  0.926$; comb over $n$, $4n$, $16n$ uniformly random symmetries (mean of 5): $k=5$: $0.72,0.86,0.89$; $k=6$: $0.76,0.85,0.93$; $k=8$: $0.77,0.89,0.94$.

- Section <a href="#sec:tiered" data-reference-type="ref" data-reference="sec:tiered">13</a> (`code/odometer_experiment.py`, `code/tiered_experiment.py`), exact rational arithmetic. Fat-trees $k=4,6$ and leaf–spine ($4\times3$, $6\times8$ hosts): the odometer is one $n$-cycle and extends to an automorphism; link classes under one extended generator $14$, $26$ (fat-tree) and $6$ (leaf–spine), with symmetries fixing all ranks added $6$, $6$, $4$, load classes of Theorem <a href="#thm:rank-only" data-reference-type="ref" data-reference="thm:rank-only">51</a> $3$, $3$, $2$; $p_{\bar e}(v,u)=p_e(u,v)$ held for every flow and link, and failed on $1200$ of $3300$ (flow, link) incidences of the $5\times5$ torus. The level of $(u,h^du)$ depended only on $d$; $L_e(d)$ depended only on the level and was nondecreasing, for every link; the $n$ pairs $h^i(T^\star,T^\star)$ were distinct and delivered exactly the value of Theorem <a href="#thm:tiered-closed" data-reference-type="ref" data-reference="thm:tiered-closed">55</a>, equal to Corollary <a href="#cor:fattree" data-reference-type="ref" data-reference="cor:fattree">13</a>(a): $8/15$ ($k=4$), $4/15$ ($k=4$, capacities $1,\frac14,\frac1{10}$), $27/53$ ($k=6$), $54/53$ ($k=6$, capacities $2,1,\frac12$); leaf–spine $6/11$ and $24/47$. Kruskal by gcd (Theorem <a href="#thm:tiered-oracle" data-reference-type="ref" data-reference="thm:tiered-oracle">53</a>(c)) agreed with ordinary Kruskal on $320$ random even weight vectors, $n\in\{6,\dots,64\}$.

- Theorem <a href="#thm:tiered-closed" data-reference-type="ref" data-reference="thm:tiered-closed">55</a> and Remark <a href="#rem:fast-inside" data-reference-type="ref" data-reference="rem:fast-inside">18</a> (scripts `intra_server_experiment*.py`, `rail_t48_experiment.py`, `tiered_definition_check.py` in `code/`), exact arithmetic, minimum over all pairs by Chu–Liu/Edmonds (checked against brute force on 300 random digraphs). Two-level, $S=g=4$, shared outside switch: clique servers with $C_{\mathrm{nv}}=4,\frac12,\frac14$ ($C_{\mathrm{net}}=1$, threshold $\frac43$): hierarchical $2.667,1.000,0.500$, best mixture $2.667,1.333,0.933$, closed forms $2.667,1.333,0.933$; NVLink switch with NIC hop, $C_{\mathrm{nv}}=18,3,1$ (threshold $4$): hierarchical $2.667,2.000,0.667$, mixture $2.667,2.133,1.067$, closed forms $2.667,2.133,1.067$; without the NIC hop half of the traffic inside servers went over the outside switch (hierarchical $0.889$ instead of $2.667$ at $C_{\mathrm{nv}}=18$). Rail-optimized ($4\times4$, and $2$ units $\times3$ servers $\times4$ GPUs with $2$ spines): the odometer is induced by no automorphism in either digit order, the digit-wise product group is; (R) fails ($1152$ incidences on $4\times4$); with $C_{\mathrm{nv}}=8$ the servers-first hierarchical tree passed the certificate of Theorem <a href="#thm:tiered-closed" data-reference-type="ref" data-reference="thm:tiered-closed">55</a>(a) (values $2.667$ and $2.400$, bottleneck on the GPU–leaf links), the rails-first tree failed it, and with $C_{\mathrm{nv}}=\frac12$ both failed (bottleneck inside servers, where GK is needed).

- Definition <a href="#def:tiered" data-reference-type="ref" data-reference="def:tiered">3</a> (`code/tiered_definition_check.py`): (T1) and (T2) held at every level for the fat-tree $k=4$, rail-optimized ($2$ units $\times3$ servers $\times4$ GPUs, $2$ spines), the $4\times4$ torus, the $3$-cube, HyperX $3\times4$ with $2$ hosts per switch, leaf–spine and a single switch; (T2) failed at level $1$ for the dragonfly $a=2,h=1,p=1$. Applying a generator in one copy only (the condition of Lemma <a href="#lem:tiered-group" data-reference-type="ref" data-reference="lem:tiered-group">50</a>(d)) held at every level for the fat-tree and leaf–spine, and failed at level $1$ for rail-optimized, the torus and the cube, and at level $2$ for the cube and HyperX.

- GK at $\epsilon=0.2$: reduced vs. full iterations: fat-tree tapered 47 vs. 601, torus $3\times3$ 4 vs. 186, star 6: 20 vs. 167; all values $\ge(1-\epsilon)^2\mathrm{OPT}$.
