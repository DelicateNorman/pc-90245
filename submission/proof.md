# Weak damping erases endpoint conditional information

**PC-90245: Xinglang Zhang and Zhiqing Cui**

## 1. Statement and plan

We prove **yes** for the [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2418). On $n$ even qubits initially zero, layer $t$ has independent fresh Haar gates on bonds of parity $t$ (bond $j$ joins $j,j+1$). The ends are idle when unmatched. Each layer is followed everywhere by amplitude damping with operators
$\operatorname{diag}(1,\sqrt{1-g}),\sqrt g\,|0\rangle\langle1|$.
Use all computational outputs, write $X=X_1$, and take information in bits at **fixed gates**, averaging afterwards. With $g=\lambda/(n\ln n)$, we show
$$
 \lim_{\lambda\to\infty}\limsup_{n\to\infty,\ n\ {\rm even}}
 \sup_{d\ge1}\mathbb E I(X:X_n\mid X_2,\ldots,X_{n-1})=0 .
$$

We use the shallow and deep estimates of our proposal [1] only **outside** the critical range. For fixed $\lambda$ the supremum below $(\ln n)/4$ tends to zero; above $6\ln n$ its limsup is at most $\log_2(1+\exp(-\lambda/20))$. These follow from results 2 and 3 there with $c=1/4,\eta=1$. Its small-budget lower bound is compatible with the result here.

Inside that band put
$$
 u=4/5,\qquad \kappa=u^{d-1},\qquad r=n\kappa .
$$
At fixed budget take subsequences with $r\to R\in[0,\infty]$. There are two lengths: $1/\kappa$ from propagation of a swap boundary across the circuit, and order $n/\lambda$ from damping. Our arguments use them as follows.

* A clean measured interval of length $L/\kappa$ decouples its two sides for large fixed $L$. The key is a **signed** weight estimate proved below. With bounded noise cost per interval we transfer this estimate to noisy circuits by inverting a randomization of gates and summing information increments.
* For larger noise cost, condition on a suffix first. In the remaining triangular circuit the first bit becomes nearly unbiased even given all the other prefix bits. We use a collision bound that allows **arbitrary entangled side input**.

Here and below TV is half the $\ell^1$ distance. For binary $X$, changing the joint law by TV $v$ changes $H(X\mid V)$ by at most $f(v)=v+h_2(v)$, by splitting off the common mass and paying the mixing entropy. Thus a CMI costs at most $2f(v)$. For a distribution of distances we can use Jensen. We also use
$$
 \Delta(X;Y\mid P)=\operatorname{TV}(p_{XPY},p_{XP}p_{Y|P}),\qquad
 2\Delta^2/\ln 2\le I(X:Y\mid P)\le f(\Delta)
$$
by Pinsker and the same entropy estimate. The binary discrepancy is at most $1/2$ (average the conditional deviations of a probability from its mean). Deleting $s$ damping locations costs TV at most $3sg/2$ by expanding the no-jump term and using trace norm contraction [1]. We delete end damping and the final layer of damping throughout the band at cost $o(1)$ for fixed $\lambda$. This does not change the gates.

## 2. Positive swap weights

On $N$ wires write $D=2^N$ and $S_T$ for swap of the two copies at sites in $T$. Starting with a basis state, the averaged clean two-copy state after $j$ layers is
$$
 D^{-2}\sum_T c_T S_T,\qquad c_T=c_{T^c}\ge0,\qquad
 \sum_T c_T 2^{-|T|}=1 .
$$
We use this also in reverse time, starting at the measurement. We follow the domain-wall method [2] and the open-end calculation in [1]. A first block of dimension $b$ contributes $(I+S)/[b(b+1)]$. For an idle site on the first layer, insert a one-site Haar absorbed into its next gate by invariance. Thus initially all allowed swap strings have equal weight. On subsequent pairs equal bits stay fixed; unequal bits give $00$ and $11$ with weight $2/5$ each, by the two trace tests against identity and pair swap. The displayed normalization is the ordinary trace.

A change between adjacent bits is called a wall. It moves one bond in either direction on the next update, with weight $2/5$ per direction. Coincident arrivals annihilate, and a path leaving the chain disappears. Indeed the old adjacent bits at the bond between two updated pairs agree, so a mismatch requires exactly one change there. This includes the obvious one-sided rule at an idle end.

For a prescribed final string with $k$ walls,
$$
 c_T\le (u^{j-1})^k c_{\varnothing}\le (u^{j-1})^k.
 \tag{1}
$$
Trace every surviving wall back (unique in a given history). Delete it by flipping all bits to its right at every slice. At a crossed pair the new input agrees and is unchanged, while all other pair rules persist. This operation preserves the initial coefficient; the deleted paths and residual history recover the original. Each specified end bond admits at most $2^{j-1}$ reverse paths at cost $(2/5)^{j-1}$ each. Delete all survivors to reach a constant final string. This proves (1), and in particular
$\sum c_T\le2\exp(Nu^{j-1})$.
The sum at the end is the expected normalized clean collision $D\sum_x p_x^2$ since a doubled basis vector tests each swap as one.

## 3. The minus run

Let a clean even chain have $N\kappa\to L\in(0,\infty)$ as $d\to\infty$, starting with odd pairs. Simultaneously measure the local swap signs $s_i\in\{+1,-1\}$ in the two-copy state. Write $\sigma_i=s_1\cdots s_i$, so $\sigma_0=\sigma_N=1$. The reference law $\pi$ is independent signs $s_i$ with probabilities $3/4,1/4$, conditioned on product positive. This comes from the local symmetric and antisymmetric dimensions 3 and 1. The actual law $\mu$ has density
$$
 \frac{d\mu}{d\pi}=\sum_{S\subseteq H} a_S \sigma_S,\qquad
 \sigma_S=\prod_{i\in S}\sigma_i,\quad
 a_S=(1+2^{-N})c_T\le 2\kappa^{|S|},
 \tag{2}
$$
where $H$ is the set of bonds not paired in the last layer and $T$ is either pattern with walls $S$. Indeed on product-positive signs the two complementary swap eigenvalues both equal $\sigma_S$; the conditioning probability is $(1+2^{-N})/2$.

We will prove
$$
 \sum_{|S|=k}a_S\longrightarrow \frac{(3L/10)^k}{k!}
 \quad(k\ge0).
 \tag{3}
$$
For this, there is a second description, a local stochastic evolution. Start with all signs positive. Each gate refreshes the pair signs conditional on their product with the dimension weights: equal signs become $++$ or $--$ in ratio $9:1$; unequal signs are equally split. The Haar twirl projects onto the two pair-swap sectors and is uniform within each sector, giving this update even in the presence of spectators. Thus only $\sigma_i$ at a refreshed bond changes, independently given the old slice, with mean $2(\sigma_{i-1}+\sigma_{i+1})/5$. In particular the mean on $H$ away from the ends is $\kappa$: at layer one the untouched bonds are still positive and each subsequent refresh multiplies the bulk mean by $u$. Widely separated spins have disjoint update cones and are independent.

More explicitly the newly updated bonds at step $t$ in the bulk have mean $u^t$ by induction; the ones in $H$ were last updated at $d-1$. Fix $k$. Take $h=d^2$ and sum $\mathbb E_\mu\sigma_J$ over $k$-subsets $J$ of $H$ separated from each other and both ends by more than $8h$. By the evolution each expectation is $\kappa^k$, and there are $(1+o(1))(N/2)^k/k!$ such sets. The sum thus tends to $(L/2)^k/k!$. By (2) it equals
$$
 \sum_S a_S\sum_J\mathbb E_\pi\sigma_{J\triangle S}.
 \tag{4}
$$
Here are details of the asymptotic evaluation, including the empty-set case.

For any bond set $B$ the reference expectation is
$(2^{-b}+2^{-(N-b)})/(1+2^{-N})$, where $b$ counts sites in either of the two bit strings with changes $B$. This follows by expanding the product-positive indicator. If a point of $B$ is farther than $h$ from its neighbors and the ends, both lengths are at least $h$. All such terms in (4) together are negligible by $2N^k 2^{-h}\sum_S a_S=o(1)$.

It follows that each point of $J$ needs a partner of $S$ within $h$ (coincidence allowed). Restrict first to $S$ with points farther than $12h$ from one another and the ends. For these sets, all remaining terms require a bijective match. For the exceptional $S$, (2) gives total mass $O_L(N h\kappa^2+h\kappa)$, by prescribing a close pair or one near-end point and summing the rest. The same bound with constant depending also on $k$ holds with a factor $(1+|S|)^k$ in the sum, by the exponential series. This suffices since the number of partnered $J$ is at most $(2h+1)^k(1+|S|)^k$ and $h$ is polynomial in $d$.

For each nonexceptional $S$ of size $k$ the partners vary freely within $h$ on the same parity lattice. One of the two lengths in the reference expectation is the sum of the absolute displacements. The other is at least $N-kh$. Thus the inner sum restricted to matches tends uniformly to
$(\sum_{j\in\mathbb Z}2^{-2|j|})^k=(5/3)^k$.
This proves (3). By the bound $2(N\kappa)^k/k!$ we may sum with alternating signs. Consequently on configurations with $\sigma_i=-1$ on every internal bond except for a specified set of $O(d)$ free positions,
$$
 \frac{d\mu}{d\pi}=\exp(-3L/10)+o(1)
 \tag{5}
$$
uniformly: terms meeting the free positions have total mass $O_L(d\kappa)$.

## 4. A clean measured interval

Let $Y$ be an interior block of $m$ output bits, $m\kappa\to L$, with room for $2d+2$ wires on both sides. Suppose the circuit is clean in the backward cone of the block. We keep the other outputs, partitioned to its left and right. They may include arbitrary local noise with pure dilations, outside that cone. We claim that for any previously measured prefix $P$ on the left excluding $X$, and any classical outputs $Z$ on the right,
$$
 \limsup\ \mathbb E I(X:Z\mid P,Y)\le e(L),\qquad
 \lim_{L\to\infty}e(L)=0 .
 \tag{6}
$$

Order the cone first in the circuit. All remaining gates and environments act separately on its left and right after these measurements, so cannot increase the distance to a product approximation. Equivalently complete the cone to a clean even chain of length $N=m+O(d)$, retaining bond parity and adding product inputs on either side. Gates in this completion outside the cone are local isometries on the two sides and leave the conditional nonzero Schmidt spectrum unchanged. Indeed a gate not ancestral to $Y$ cannot connect its two sides, since the entire interval is ancestral at each layer. Thus we can calculate the spectrum in the clean chain.

Let $p_y$ be the probability of $y$ in the block, and $\ell_y=1-\operatorname{Tr}(\rho_{\rm left|y}^2)$ the linear entropy of the conditional pure bipartite state, set to zero for null outcomes. If $b$ sites precede the block, then
$$
 2^m\mathbb E\sum_y p_y^2\ell_y
 =2(4/3)^m\,\mu(\sigma_b=\cdots=\sigma_{b+m}=-1)
 \le 4\exp(-3L/10)+o(1).
 \tag{7}
$$
Indeed the test is identity minus the left swap, giving twice the indicator $\sigma_b=-1$. On each measured site the equality projector for the two outcomes has trace two in the symmetric sector and zero in the antisymmetric one. The averaged state is scalar on local sign sectors, hence each such test requires positive sign and contributes $2/3$. Under $\pi$ all $m$ local signs there are positive with probability at most $2(3/4)^m$; apply (5).

By Cauchy–Schwarz the physical mean $\mathbb E\sum p_y\ell_y$ is bounded by the square root of (7). The largest squared Schmidt coefficient is at least $1-\ell_y$, so a pure product approximation costs trace distance at most $\sqrt{\ell_y}$. Use this product separately for each $y$, keeping its original weight. After the left and right operations the approximating CMI is zero even given $P$. The average TV cost is at most $(4\exp(-3L/10)+o(1))^{1/4}$ by Jensen. Hence for sufficiently large $L$ we can take $e(L)=2f((4\exp(-3L/10))^{1/4})$. Only large fixed $L$ will be needed.

## 5. Reducing the damping

If $R=\infty$, take just one block as in §4, with $L$ fixed. Deleting all noise in its cone costs $O(gd(m+2d))=o(1)$. With $P$ all intervening bits on the left and $Z$ the whole right output, the desired CMI is at most that in (6) by the chain rule, placing the last bit last. Now send $L$ to infinity. This settles that case.

For $R<\infty$ we replace each remaining damping by its **unital part**, the Pauli channel with diagonal multipliers
$$
 (1,\sqrt{1-g},\sqrt{1-g},1-g).
$$
It has identity probability $(1+\sqrt{1-g})^2/4\ge 1-g$, $Z$ probability $(1-\sqrt{1-g})^2/4$, and $X,Y$ probabilities $g/4$ each (here $X,Y,Z$ denote Pauli matrices). The actual channel additionally sends identity to $I+gZ$. We justify the replacement at the level of the **same-gate output laws**.

For Pauli strings $Q$ let $v_Q=|\operatorname{Tr}(Q\rho)|^2$. A fresh Haar pair averages the 15 nonidentity entries at fixed spectator, leaving pair identity alone. This follows from sign invariance, equality of diagonal moments and preservation of the norm. It holds also for cross products of coefficients for two circuits sharing the gate. Distinct resulting pair labels have zero mixed moment by invariance under Pauli signs. Consequently, in averaged squares the damping step consists of the squared diagonal multipliers plus a transition $I\to Z$ of weight $g^2$, tensorized over sites. Indeed all remaining noisy sites are freshly matched, so every off-diagonal cross term differs on a fresh pair. In the mixed product of the actual and unital circuits **no** such source transition survives; its profile equals the all-unital square profile by induction. This uses real coefficients of Hermitian states. The idle ends have no noise after our deletions. See also the Pauli calculations of Chen [3] and [1].

By Fourier orthogonality, normalized squared output distance is the sum of squared coefficient differences on the $I,Z$ strings. Thus its expectation counts exactly the nonnegative paths using at least one source. Bound all diagonal weights above by one. For any prescribed set of source locations this leaves at most $g^{2s}$ times the clean collision for $s$ sources: going backwards, the clean diagonal-output indicator is nonincreasing under replacing any identity by a nonidentity, and Haar averaging preserves this property. Thus each required source can be bounded by $g^2$ times the unmodified clean test at that point, inductively by positivity. With $p,p'$ the two output laws,
$$
 \mathbb E\,2^n\sum_x(p_x-p'_x)^2
 \le ((1+g^2)^{nd}-1)\,2\exp(r)=o(1)
$$
by (1). Cauchy–Schwarz gives vanishing mean TV. This is an inner-limit statement at fixed budget and finite $R$; there is no uniform assertion for diverging $r$, nor a replacement of quantum channels in diamond norm.

## 6. Many intervals at bounded cost each

Consider outer sequences $\lambda\to\infty$ with $R<\infty$ and $R\ge c\lambda$ for fixed $c>0$. Fix a large $L$, and fix an integer $K$. Eventually we have room for $K$ contiguous blocks of length $m=\lfloor L/\kappa\rfloor$, away from both ends by more than $2d+2$ (for instance start near $n/4$). We work in the unital circuit. Remove noise within $2d+2$ sites of **all** block edges for all layers at cost $O(Kd^2g)=o(1)$; the same telescoping estimate applies to the Pauli mixture. Call the remaining noisy gates inside the current block its core, indexing each single-site channel separately.

At any one step write $P$ for all previous bits except the first, $Y$ for this block and $Z$ for all bits to its right. Define gate averages
$$
 A=\mathbb E I(X:YZ\mid P),\quad
 G=\mathbb E I(X:Y\mid P),\quad
 A'=\mathbb E I(X:Z\mid P,Y)=A-G.
$$
Write subscript $0$ for the circuit with the core also erased, so the full backward cone of $Y$ is clean. The marginal of $X,P$ at fixed gates is unchanged by any core changes by locality. Give the observer the **entire** core Pauli error pattern as extra data for the joint output $YZ$. It is independent of $(X,P)$, and every fixed pattern is absorbed by left multiplication of the fresh gates there, preserving their joint Haar law. Therefore
$$
 A\le A_0=G_0+A'_0 .
$$
The inequality is for information before conditioning on $Y$; we do not assert it for $A'$. By (6), $\limsup A'_0\le e(L)$.

To compare $G_0$ to $G$, at fixed gates $U$ use the signed array
$$
 B(U)_{xpy}=p_{XPY}(x,p,y)-p_{X|P}(x|p)p_{PY}(p,y).
$$
Use a fixed convention on null prefixes. For each core location let $T_i$ be the operator on functions of the gates that averages the corresponding Pauli left translation on the preceding pair. These translations never affect $(X,P)$, even inside the averaging operation, so
$B=(\prod_i T_i) B_0$ exactly. Each translation is an isometry in integrated $\ell^1$ (sum absolute array entries, integrate in Haar gates). Since $\|T_i-I\|\le2g$, the geometric inverse has norm at most $(1-2g)^{-1}$. This is an inverse on functions, not a physical inverse noise channel. Hence
$$
 \mathbb E\Delta_0 \le (1-2g)^{-md}\mathbb E\Delta
 \le C_{L,c}\sqrt{G\ln 2/2}.
$$
Here $mdg\le 6L\lambda/r$ is eventually bounded by $12L/c$; for instance take $C_{L,c}=\exp(48L/c)$.

Summing the physical gains $G$ over the blocks telescopes to at most one. Choose a block with $G\le1/K$; the desired information is at most its $A$ by the chain rule. Taking the size limsup first (the estimates hold for all $K$ fixed blocks) gives for sufficiently large $K$
$$
 e(L)+f(C_{L,c}\sqrt{\ln 2/(2K)})
$$
as an upper bound. For each fixed $L,K$ this holds eventually on the outer sequence. Send $K$ and then $L$ to infinity after taking the outer limsup. This handles every sequence with the asserted lower bound on $R/\lambda$.

## 7. Conditioning on a suffix

It remains to handle $R<\infty$ and $R/\lambda\to0$ in the outer limit. Continue using the unital law of §5. Choose
$$
 m=\min(n,\lfloor1/\kappa\rfloor)
$$
decreased by one if necessary so $(m-1,m)$ is paired in layer $d$. Then $m\kappa\le1$, $m$ grows proportionally to $n$ in each inner limit, and
$$
 gmd\ge\frac{\lambda}{4}\frac{m}{n},
 \qquad m/n\to1/\max(1,R).
 \tag{8}
$$

Measure the suffix strictly beyond $m$ first, putting its entire backward cone first in the gate order. Its outcome probabilities involve none of the remaining gates. Conditional on all cone gates and a non-null outcome, the remaining input is zero on the left and an arbitrary state on at most $d$ right wires. To see the geometry, going backwards the first surviving layer uses all pairs within $[1,m]$ since there is no crossing. The preceding layer loses site $m$ to the crossing gate, the next loses site $m-1$, and so on. Thus when the suffix is present, the reverse active widths are
$m,m-1,\ldots,m-d+1$,
always paired at their right edge. Wires as they leave the reverse active interval are side inputs in forward time. They can be entangled with one another. The left sites outside the cone start in the original product state. Assign local noise to the same side of this ordering as its preceding gate. If the suffix is empty the whole rectangle remains. In either case the remaining gates are fresh independent Haar, also under the outcome weighting.

At fixed conditioning let $p$ be the output law on these $m$ sites. It suffices to bound the average of
$$
 B_1(p)=\sum_{\substack{Q\in\{I,Z\}^m\\Q_1=Z}}
 |\operatorname{Tr}(Q\rho_{\rm out})|^2.
$$
Indeed the TV distance to a fresh fair first bit times the other marginal is at most $\sqrt{B_1(p)}/2$ by Fourier orthogonality. Averaging these conditional distances gives the full-law distance after adding back the suffix. In the comparison law the CMI is zero.

### 7.1. Reverse weights with a receding edge

Run the clean swap calculation of §2 from the measured end. At reverse slice $j$ use $c^{(j)}_T$ on **all** $m$ sites including sites no longer updated. In the shrinking case, reverse layer $i\ge2$ ends with pair $(m-i,m-i+1)$. A wall on bond $m-i+1$ at that slice is now frozen and has had $i-1$ moves. For instance the first possible frozen wall is on $m-1$ after layer two. Previously frozen walls stay put. All other surviving walls have moved at every step since slice one.

The same deletion proof works, continuing the flip to the right of a frozen bond on all later slices (no gate straddles it). Thus the weight per string is bounded by the product over walls of $u^{j-1}$ for a live wall or $u^{i-1}$ for one frozen at $i$. This includes the rectangular case with no frozen walls. In particular
$$
 \sum_T c^{(j)}_T\le 2\exp(4+m u^{j-1}),\qquad
 \sum_T c^{(d)}_T\le 2e^5 .
 \tag{9}
$$
Here $\sum_{i\ge2}u^{i-1}=4$. At $j=d$ the total weight of strings with a wall on any one of the first $b<m-d$ bonds is at most $2e^5 b\kappa$ by fixing such a live wall.

### 7.2. Pauli paths and sparse slices

Use the nonnegative Pauli paths of §5 on the remaining circuit. Each paired step redistributes nonidentity pair labels uniformly among the fifteen; unrelated sites are unchanged. With no sources the identity stays identity locally until reached by a nonidentity. The input weights are $v_Q$ of the conditional state. For the clean full diagonal test at the output, the backward test at reverse slice $j$ on label $Q$ is
$$
 F_j(Q)=\sum_T c^{(j)}_T 2^{-|T|}
 \mathbf1_{\{\operatorname{supp}Q\subseteq T\}}.
 \tag{10}
$$
Indeed $2^m$ times the sum of the doubled measurement projectors equals $\sum_{Q\in\{I,Z\}^m} Q\otimes Q$; after the reverse Haar gates use the Pauli expansion of each swap. If the first reverse layer leaves site 1 idle, include a fresh output rotation there, absorbed in its last gate without crossing noise. This preserves the gate average, and in the restricted test still selects only nonidentity at site 1. For the full test, a rotated single-site dephasing axis averages the three traceless labels equally. All paths and comparisons may use this convention.

Pairing (10) at the bottom with the input costs at most one per unit $c_T^{(d)}$: the factor is precisely
$2^{-|T|}\sum_{\operatorname{supp}Q\subseteq T}v_Q=\operatorname{Tr}(\rho_T^2)$.
Thus the full clean path mass is at most $2e^5$, uniformly over side inputs. Paths contributing to the restricted test must have a nonidentity among the **first $d+1$ input sites** by finite propagation. Keep just this input condition and enlarge to the full output test.

Fix $0<\delta<1/8$. At any reverse slice $d/3\le j\le2d/3$, we claim that the clean mass subject to this input condition and having weight (number of nonidentities) at most $\epsilon m$ there is
$$
 \le C\delta+o(1)
 \tag{11}
$$
for an absolute $C$ and some fixed $\epsilon=\epsilon(\delta)>0$. Write $B$ for the subset in (10) at this slice.

* For $|B|\ge\delta m$ drop the input condition. The clean forward averaged profile has every entry at most one. Thus this part is at most
$$
 2\exp(4+m u^{j-1})\,2^{-\delta m}
 \sum_{w\le\epsilon m}\binom mw3^w=o(1)
$$
by choosing $h_2(\epsilon)+\epsilon\log_2 3<\delta/2$.

* For smaller $B$ drop the weight restriction, keeping the input condition. The part with more than $m/d^2$ walls at this slice is negligible. To justify this, the sum of the wall bounds weighted by $2^{\#\text{walls}}$ is at most $2\exp(8+2m u^{j-1})$ by the product calculation of (9). Multiply by $2^{-m/d^2}$, using $d^2u^{j-1}=o(1)$. Each unit of swap weight contributes at most one by the purity bound, applied to the forward state at that slice.
* For the remaining $B$, continue each swap term backwards to the input. This is legitimate after dropping the slice restriction on the Pauli label: both the Pauli and swap updates represent the same twirl, and the bottom condition is a nonnegative coordinate mask there. Wall count never increases and at most one site per moving wall changes in a step. Thus every resulting input subset $T$ has $|T|\le\delta m+m/d\le2\delta m$. Its weight is part of $c_T^{(d)}$. By (10) it can contribute only if it hits $[1,d+1]$, and even then costs at most its weight. Such a $T$ must have a wall among the first $\lceil2\delta m\rceil+d+1$ bonds. The final observation in §7.1 gives (11), since $m\kappa\le1$.

These bounds are uniform in the central slice and side input for each fixed budget and finite $R$. The two restrictions were relaxed in different directions; no joint positive probability model for swap and Pauli histories is assumed.

### 7.3. Attenuation and the limit

The unital calculation multiplies the same paths by squared diagonal multipliers. Every nonidentity in a central slice contributes at most $1-g$ unless it is on a deleted end or a wire not acted on at that step, at most $d+2$ exceptions. These slices are interfaces just after forward damping at layer $d-j$; no final-layer exception arises. On paths light in at least half the central slices the total clean mass is at most $2C\delta+o(1)$ by averaging (11). Otherwise at least $d/8$ slices eventually have at least $\epsilon m/2$ damped nonidentities each. Hence
$$
 \mathbb E B_1(p)
 \le 2C\delta+o(1)+2e^5\exp(-\epsilon gmd/16).
$$
This holds after averaging the conditioning as well. By (8) the exponential vanishes in the ordered limits when $R/\lambda\to0$. Then let $\delta$ go to zero. The TV and entropy comparisons at the beginning of §7 give the assertion in this regime.

## 8. Quantifiers

If the asserted limit failed, nonnegativity would give an unbounded sequence of fixed budgets with the inner limsups bounded below by some positive constant. Discard the two outside ranges by §1. For each remaining budget choose arbitrarily large even sizes and deterministic depths in the band with a common positive lower bound, passing to a subsequence so $r\to R$ in the extended half-line. The case $R=\infty$ was ruled out in §5. Across budgets, pass to a further subsequence with either $R/\lambda\to0$ or $R/\lambda$ bounded below by a positive constant. Sections 7 and 6, respectively, give contradictions. There is no exchange of the size and budget limits, and no use of monotonicity in depth or noise.

## References and dependencies

1. X. Zhang and Z. Cui, [proposal #2418](https://github.com/OpenRSI-Foundation/physics-commons/issues/2418), [weak-noise CMI, revision 4d8be4e](https://github.com/DelicateNorman/weak-noise-cmi/tree/4d8be4e0d3af7822b83c1eb4cad927955bda1046). We invoke the exterior depth bounds in results.md, proved in shallow.md, deep.md, walls.md and collision.md. The swap and Pauli methods there are starting points here.
2. A. M. Dalzell, N. Hunter-Jones and F. G. S. L. Brandão, [Random quantum circuits anti-concentrate in log depth](https://arxiv.org/abs/2011.12277v2), Appendix D (domain walls in a ring).
3. B. Chen, [PC-90222, #2320](https://github.com/OpenRSI-Foundation/physics-commons/issues/2320), [proof §§5–6](https://github.com/bochencs/pc90222-amplitude-damped-cmi-decay/blob/775cc0d43c2e20e76b6c244282044b3c2085f07e/PROOF.md); [our review #2411](https://github.com/OpenRSI-Foundation/physics-commons/issues/2411). These concern the fixed-rate problem. No rate-uniform conclusion from that theorem is used.
