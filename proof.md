# Finite replacement on polygon boundaries with finitely many interior sites

Xinglang Zhang and Zhiqing Cui

## 1. Statement

Consider [PC-90184](https://github.com/OpenRSI-Foundation/physics-commons/issues/1965), Aznagulov's finite realizability problem [1, Definition 8.2]. Put $D=\operatorname{diag}(1,\rho)$, $\rho>1$, $F(x)=Dx$, and let $P$ be a compact convex polygon containing $0$ in its interior. A finite model has positive probabilities on distinct sites in $P$ and symmetric finite conductances $J_{xy}\ge0$ with
$$
 \sum_{y\ne x}J_{xy}(x-y)=p_x F(x).
$$
The objective is to maximize the smaller of the two coordinate second moments. Reducible models are allowed.

**Theorem.** Let $H$ be any finite subset of the interior of $P$, possibly empty. Let $\mu$ be a probability carried by $K=\partial P\cup H$ and suppose
$$
 \int F(x)\cdot U(x)\,d\mu(x)\ \ge 0                         \tag{1}
$$
for every Lipschitz monotone field on the plane. For any finite list of continuous real functions on $P$, there is a finite model **on the support of $\mu$** integrating them exactly. We may always include the first and second moments.

Here monotonicity means $(U(x)-U(y))\cdot(x-y)\ge0$. Condition (1) holds automatically for any weak limit of finite models, by summing over unordered edges and passing to the limit. The approximating sites need not lie in $K$.

**Consequences.** The unrestricted optimum is attained if even one maximizing weak limit has only finitely many support points in the interior. In particular the version with all sites constrained to $\partial P\cup H$ has a maximum (there are feasible models, for example a two-point axis model). For the original problem, failure of attainment would require infinitely many interior support points in **every** maximizing limit. The theorem can also be applied using a smaller polygon containing the support and having the origin in its interior. Section 9 proves finite attainment whenever a finite piecewise rigid monotone certificate is exact, dropping both contact assumptions of [1, Theorem D.3]. The remaining general interior-support question is open here.

The proposal [2] gave a two-supporting-line result. We use its one-inequality replacement principle and give a proof. To handle many sides we first construct a noncrossing representation with bounded total off-side force, including at corners. We then partition its incidences into finitely many ordered groups. A local sign argument replaces the two-line hypothesis: even where both tangential budgets vanish, the only exceptional noncollapsed limiting chord is axial, and the sum of the transverse forces resolves that case. This also allows fixed interior sites. No hypothesis on a dual optimizer or on a dictionary of sites is required.

## 2. From monotone work to boundary loads on a mesh

Use maximal straight sides. For a side $E$ choose a unit tangent $e_E$ and the outward unit normal $n_E$. A **load** is a vector measure. An edge of conductance $J$ contributes $J(x-y)$ at $x$ and its opposite at $y$. Its tension is $J|x-y|$. We begin with loads approximating $F\mu$; the intermediate loads need not have the form $Dx$ times a positive mass.

As in [1, Lemma 6.1], (1) holds for Lipschitz monotone fields on $K$. Indeed add $\epsilon x$ to such a field to get $V$; the squared-distance formula makes $I-\delta V$ nonexpansive for sufficiently small $\delta>0$. Extend this map to the plane by Kirszbraun, subtract from the identity and divide by $\delta$. The result is Lipschitz monotone, and we can let $\epsilon$ tend to zero in the integral.

Subdivide each side into $N$ equal intervals and include $H$ in the node set. Every node off $E$ has distance at least $c/N$ to its line, for one $c>0$ independent of $N$: the slack is affine along each side, and there are finitely many vertices and fixed interior sites. Given a monotone assignment $U$ on the nodes, extend it as follows. For $x=(1-t)a+tb$ in a mesh interval on $E$ of length $l$, oriented from $a$ to $b$, put
$$
 V(x)=(1-t)U(a)+tU(b)+\frac{N}{c}\,d_x n_E,\qquad
 d_x=t(1-t)(b-a)\cdot(U(b)-U(a))\ge0.                        \tag{2}
$$
Keep nodal values and set $d_x=0$ there. The extension is Lipschitz on $K$ for each assignment, by finite piecewise smoothness, agreement at vertices, positive corner angles and isolation of $H$.

Here are details verifying monotonicity. On a common side only the tangential component matters, and it is nondecreasing. Otherwise round $x,y$ independently to their bracketing nodes $X,Y$ with the displayed barycentric weights, leaving nodes fixed. The work of the two linear interpolants equals
$$
 \mathbb E[(X-Y)\cdot(U(X)-U(Y))]-d_x-d_y.
$$
For nonnodal $x$ on $E$, the normal correction at $x$ contributes at least $d_x\Pr(Y\notin E)$ by the mesh bound. Conditional on $Y$ being a particular node of $E$, expected nodal work over $X$ is at least $d_x$: the interpolated tangential work against that node is nonnegative. This pays the remaining $d_x\Pr(Y\in E)$. The same reasoning pays for $y$. When both are nonnodal on different sides, the two events charging the expected work overlap only if both rounded nodes are the same shared vertex, where work is zero. Uncharged work is nonnegative. This proves the assertion also when one or both points are nodes.

Thus $\int V\cdot F\,d\mu\ge0$. As a functional of $U$ this is work against a finite nodal load $L_N$. It is the barycentrically rounded load plus, for each mesh interval, the dipole
$$
 \frac{N}{c}(b-a)\left[\int_{(a,b)} t(1-t)n_E\cdot F\,d\mu\right]
 (\delta_b-\delta_a).
$$
The total variations are bounded independently of $N$ since $N|b-a|$ is a side length. On continuous tests the dipoles tend to zero by uniform continuity, so $L_N\to F\mu$ weakly. The cone of edge loads on a finite set is finitely generated and closed; its dual is exactly the monotone assignments. Separation now represents each $L_N$ by nonnegative conductances.

## 3. Noncrossing representation

Minimize $\sum J_{xy}|x-y|^4$ over representations on that mesh. A minimum exists by compact sublevels. There are no transverse crossings in the relative interiors of two positive edges. Indeed, take coefficients $b_i$ from the two strict convex combinations giving the intersection, positive on the first pair, negative on the second. Then $\sum b_i=0$ and $\sum b_i x_i=0$. Subtracting a sufficiently small positive multiple of $b_i b_j$ from $J_{ij}$ for $i\ne j$ preserves all loads and nonnegativity, and strictly decreases the cost since
$$
 \sum_{i<j} b_i b_j |x_i-x_j|^4
 =\left(\sum b_i|x_i|^2\right)^2+
   2\left\|\sum b_i x_i x_i^T\right\|_F^2>0.
$$
After translation to the intersection the matrix is the difference of two nonzero rank-one matrices in different directions. The same argument for a node strictly inside an edge uses its single negative coefficient and eliminates that edge.

Separate edges lying on a single side from all other edges, called chords. The total **chord tension** is uniformly bounded. First,
$$
 \sum J_{xy}|x-y|^2=\int x\cdot dL_N
$$
bounds the sum of tensions at lengths bounded below. The only chords that can be arbitrarily short join relative interiors of adjacent sides near a common vertex. At any open-side node $x$, every incident edge contributes nonnegatively to $n_E\cdot L_N(\{x\})$. For adjacent sides the two outward normal contributions of their chord sum to $J$ times the sine of the corner angle times the sum of distances from its endpoints to the corner. This controls its tension. Summing and using the variation bound proves the assertion.

Represent the chords by the finite positive measure of their tensions on ordered endpoint pairs (use any single orientation per edge), adjoining the unit direction $d=(x-y)/|x-y|$ as a compact extra coordinate. Pass to a weakly converging subsequence. A point $(x,y,d)$ with weight $d\tau$ contributes $d\,d\tau$ at $x$ and $-d\,d\tau$ at $y$; this operation is weakly continuous even on the diagonal, whose contribution cancels. Discard the diagonal. Move all limiting pairs on a common side to that side. Denote the remaining chord measure by $\tau$, reversing orientations as convenient. Its support away from degeneracies has no proper transverse crossings: such a crossing persists in two open neighborhoods, both of which would eventually have positive measure on the same mesh.

The residual loads on the closed sides have the form $e_E\,dr_E$ with finite signed scalar measures $r_E$, measured along increasing $e_E$. To see compactness before moving the limiting side pairs, subtract the chord loads at each mesh. On open sides each residual has only one tangential component; at each vertex the two incident tangents are independent, so the two separate endpoint coefficients are bounded by a fixed multiple of the resultant norm. This bounds the sum of variations. Pass to further weak limits on the individual closed sides. Each $r_E$ has total zero and every initial interval, closed or open at the cut, has nonpositive sum. This follows on the mesh by the signs of side edges, and in the limit by testing continuous nondecreasing functions and approximating tail indicators. Moving additional limiting side pairs onto the sides preserves these conditions.

In particular we have exactly
$$
 F\mu=\text{chord loads of }\tau+\sum_E e_E r_E .              \tag{3}
$$
The order condition is independent of orientation when the tangent and the sign of the scalar measure are reversed together. A finite such residual is realized between successive distinct sites on that side: put conductance equal to minus the cumulative scalar load through the earlier site divided by the gap. The resulting loads telescope. We will keep the vertex terms of $r_E$ and the masses at vertices and at $H$ unchanged.

## 4. Splitting the incidence at a site

Call the vertices and $H$ fixed sites; retain chords between fixed sites unchanged. At an endpoint $x$ on an open side $E$ put $g_E(x)=n_E\cdot F(x)$. For a chord from $x$ to $y$ take $d=(x-y)/|x-y|$, so $n_E\cdot d>0$. Projecting (3) onto the normal on the open side shows that $g_E\ge0$ almost everywhere for $\mu$ there, and $g_E>0$ almost everywhere for chord incidences. The function cannot vanish identically on $E$: its zero line passes through the origin. An atom at its possible single zero has no chord incidence; retain this mass with its purely tangential load as a separate event.

For all other incidences take per unit tension
$$
 m_x=\frac{n_E\cdot d}{g_E(x)},\qquad
 R_x=e_E\cdot(m_x F(x)-d).                                    \tag{4}
$$
These are the allocated mass and tangential residual. At the other end on an open side use $-d$ in place of $d$. The normal projection identity says that these masses integrate exactly to the given law away from the exceptions. Thus masses and absolute residuals are integrable, regardless of whether total conductance is finite. We restrict throughout to a full-measure set of chords satisfying these conditions with open-side endpoints in the support of $\mu$. The latter restriction follows from strict positivity of the allocated mass. At fixed endpoints simply record the two components of chord load.

At each open-side point carrying a mass atom, incidences may be processed in order of nondecreasing
$$
 \frac{R_x}{m_x}=e_E\cdot F(x)-g_E(x)\frac{e_E\cdot d}{n_E\cdot d}.
                                                                    \tag{5}
$$
The cumulative residual at any partial cut of that atom is at most the interpolation, in mass, between its two endpoint levels. Both levels are nonpositive, so this order is legitimate. We next specify an ordering that makes the two ends of each continuum of chords compatible.

## 5. Finite grouping

Orient a side $E$ counterclockwise around the polygon. The opposite boundary arc is traversed in reverse boundary order, from the start of $E$ around to its end. For boundary chords from distinct ordered points of the open side, their destinations must be in this same order, allowing ties. Otherwise four alternating endpoints give a proper crossing. This remains true at destination vertices: neither chord lies on a side. At equal source coordinate, sort by that same destination order. In coordinates with $E$ horizontal and the polygon above it, (5) increases with $(y_1-x_1)/y_2$ (take the side at height zero). This slope increases in the indicated order, since rays from an open-side point through the interior hit the opposite boundary once. Hence the tie rule agrees with Section 4. For a pair of open sides use the forward orientation on one and reverse on the other: the two coordinates are then ordered together, and the tie rule works at **both** ends.

We describe a finite subdivision; points of subdivision will be handled as singletons. All references to incidences may be made on the full-measure noncrossing set above.

* On each side mark the possible zero of $g_E$. For each destination type on the opposite boundary (open side or vertex) mark the infimum and supremum of its nonempty source set. By the preceding order, the open intervals between marks meet at most one such type.
* For each $a\in H$ mark the infimum and supremum of the sites of this side sending chords to $a$, if any. Strictly between these extrema a boundary chord must pass through $a$. Indeed there are sites to its left and right joined to $a$, and the chord divides the polygon into two parts; if $a$ is off its line, one such connection crosses it properly. There is at most one such boundary chord through $a$ from that open side: two different ones cross at $a$ (a given line through $a$ meets the side in at most one point). Mark its source as well, if present.

Consequently every remaining open interval with incidences is either used only for interior destinations, or only for boundary destinations of one type. Interior destinations in the first case can all be processed together, with one scalar side condition. For a marked source point keep its **total** allocated mass and residual unchanged in the replacement; we need no prefix condition inside a singleton. This is why a continuum of directions from the same marked point causes no ordering problem.

For chords between two open sides $E,G$, divide their ordered list by the finitely many source and destination intervals and singletons just described. The intersections are consecutive blocks, since both coordinates are nondecreasing. Equivalently group by the product of the two subdivisions. For a varying interval on one side the blocks follow each other in its coordinate order, with ties as in (5); a subdivision at the other side can split an atom only in that order. Chords to a polygon vertex are a single-destination case. All blocks thus require at most two simultaneous cumulative conditions, one per varying open interval. Singletons, including fixed endpoints, require only totals. Preserve separately in each block all allocated mass and residual totals at marked endpoints and the vector totals at fixed endpoints.

For precision, parametrize a positive-tension two-interval block by Lebesgue measure on $(0,L)$, $L$ its tension. Sort by the sum of the two oriented arclength coordinates and take its increasing quantile. On the ordered set that sum determines both coordinates, each a nondecreasing 1-Lipschitz function of the sum. Extend to the closure as needed. This recovers the original measure, with constant intervals for atoms. The same construction works for a varying interval opposite a singleton. A one-sided group going to several interior sites may be ordered by the source coordinate, with ties ordered by (5); for example take the source quantile and split atomic plateaux according to the incident tensions. At nonatomic coordinates one may use the conditional **average** of the finite alternatives there, recording all their data: disintegrate by taking the Radon–Nikodym derivatives of the finitely many source marginals against their sum. A selected parameter then represents finitely many weighted chords from that coordinate. Alternatively take these conditional averages also at atoms, thus interpolating the whole jump linearly. Blocks with no varying endpoint are already finite.

The starting and ending levels of each varying coordinate include the unchanged contributions preceding and following it on its side (using its chosen orientation). Its cumulative level is nonpositive throughout by (3) and the tie argument. For partial cuts within a tie shared by consecutive blocks, use (5) on the entire tie. When the orientation is reversed the reversed tie order has precisely the required reversed residual signs. Preserving totals block by block therefore allows us to enforce the internal inequalities separately.

## 6. A finite selection principle

We give the needed variant of [2, replacement]. For a finite interval with Lebesgue measure let $G$ be any finite integrable data vector, including the increments $R_i$ in use. A level means
$$
 C_i(t)=c_i+\int_0^t R_i(z)\,dz\le0 .
$$
We want positive finite quadrature on ordinary parameter points, preserving the integrals and keeping levels nonpositive at each ordered prefix. Any prescribed null set of parameters can be avoided.

**One level.** Add an artificial first and last point of weight one, increments $C(0)$ and $-C(L)$ respectively. The augmented increment now starts from level zero, stays nonpositive in cumulative sum, and ends at zero. Couple its negative and positive parts (as positive measures including the weights) by increasing quantiles. The negative point precedes the positive one almost surely by cumulative order and mutual singularity. A unit of matched increment gives an elementary measure with weights $1/|R(x)|$ and $1/R(y)$ at the negative and positive points. The mixture recovers the augmented measure off the zero set; include the zero set by mixing individual point masses. Each elementary measure separately obeys every prefix constraint.

Normalize each elementary measure to a probability and absorb its mass into the mixing measure, whose total is now the finite augmented mass. Include the two artificial point indicators in the data, extending the ordinary data by zero. These averages are integrable by the same decomposition applied to absolute values. In finite dimensions a barycentre of an integrable vector is in the convex hull of its values on any full-measure set: it lies in the closed hull by separation, in the relative interior one can approximate the vertices of a small enclosing simplex, and on a supporting hyperplane reduce dimension since equality holds almost surely. Thus a finite mixture suffices. Removing the two artificial atoms, whose weights were preserved, gives the result. Interlacing of selected pairs does not matter since their prefix conditions add.

**Two levels.** Suppose at each parameter of $[0,L]$, on each available side separately, either a level is strictly negative at the parameter or one increment has fixed weak sign almost everywhere in some one-sided neighborhood. Then finite selection is possible. Indeed on a sufficiently short interval next to a point of strict slack the integral of the absolute value of the slack increment is smaller than the slack. Include both absolute increments in the data and enforce the other condition by the one-level argument. The slack condition survives even if measured backwards from the right endpoint. For a fixed-sign increment its levels lie between the preserved endpoint levels, so again enforce just the other one.

These local intervals give a finite partition: take a finite subcover of the corresponding open neighborhoods of their central points in $[0,L]$, include those centers as cuts, and refine to mesh smaller than a Lebesgue number. For the slack argument, on a subinterval of such a neighborhood on one side of its center, the original variation between the center and the nearer endpoint plus the preserved variation on the subinterval is still below the original central slack. Choose points away from the finitely many cuts. Concatenation preserves levels there by the data constraints.

## 7. Why two varying endpoints meet the selection hypothesis

Take any parameter and one available side of it in a two-interval block. Monotonicity gives one-sided limits $x_*,y_*$ of the two site coordinates. Only the case when **both** levels are zero at the parameter requires analysis. From (4), $m_xF(x)-d=e_E R_x$, so
$$
 R_x=-\frac{\det(F(x),d)}{\det(F(x),e_E)} .                   \tag{6}
$$
The denominator has constant nonzero sign at admissible points. Use the corresponding formula at $y$.

If the limits are distinct, a nonzero limiting numerator gives fixed sign on that side. If both limiting numerators vanish, $Dx_*$ and $Dy_*$ are parallel to $x_*-y_*$. Since $D$ is invertible, the two points lie on a line through zero, and since its eigenvalues are distinct this is a coordinate axis. The two points are the opposite boundary endpoints of that axis, since $0$ is interior. Let $n$ be the unit perpendicular to this axis chosen so $n\cdot e_E>0$. Then $n\cdot e_G>0$ as well: the chord crosses the support lines transversely, and the two side orientations were chosen opposite around the polygon. This remains true for one-sided limits at vertices since a supporting line cannot contain the origin.

With $\lambda>0$ the eigenvalue in direction $n$, add the two residual vectors and project:
$$
 (n\cdot e_E)R_x+(n\cdot e_G)R_y
   =\lambda(m_x n\cdot x+m_y n\cdot y).                      \tag{7}
$$
To the right of the cut both transverse coordinates are nonnegative by the ordered approach from zero. Integrating from the cut, the left side has nonpositive integral by the two zero starting levels. Thus both coordinates vanish almost everywhere there, by positive masses. To the left the transverse coordinates are nonpositive, whereas the integral up to the cut is nonnegative. The same conclusion follows. Where both are zero the sites are the limiting pair and both residuals vanish by (6). This argument works also for a one-sided jump, using only the limit on the side being checked.

If $x_*=y_*$, the sides are adjacent and the common point is their vertex $v$. Let $a,b$ be their independent unit directions from $v$ along $E,G$. Write $x=v+s a$, $y=v+t b$, $s,t>0$. In this basis $F(v)$ has both components nonpositive: these are the two limiting inequalities $g_E,g_G\ge0$, since the polygon is on the inward side of each line. At least one component is negative as $v\ne0$. If the $a$ component is strictly negative, $F(x)$ has negative $a$ component nearby and negative $b$ component by $g_E(x)>0$. Its determinant with $s a-t b$ has fixed strict sign. If the $b$ component is strictly negative, use $F(y)$ and $t b-s a$ instead. This proves the required one-sided sign even when the two distances to the vertex have very different sizes.

## 8. Assembly

Apply Section 6 on each block. Besides the specified totals and increments, record the mass-weighted values of every requested function, the mass itself, and the absolute increments. These data are integrable by (4) and boundedness of the functions. No sample at a limiting or exceptional point is necessary. A retained chord of tension $w>0$ between distinct sites is installed with conductance $w/|x-y|$. Its open-side masses are $w$ times (4); in a conditional mixture use the corresponding fraction of the selected weight for each chord. Merge equal sites and add back all fixed masses and the exceptional pure tangential masses.

By construction the total mass is one. Every fixed site retains its chord load, and each vertex its two side terms. At every selected open-side point the normal balance is exact and the tangential remainder is the sum of its allocated increments. On every closed side these remainders have zero total and nonpositive prefixes, by Sections 4–7; merging ties only removes intermediate prefix tests. Supply them by successive side edges as in Section 3. This proves all vector equations with nonnegative conductances.

One may still have zero-mass nodes among the fixed points. Delete isolated such nodes. Otherwise a zero-mass node $h$ with $S=\sum_j J_{hj}>0$ satisfies $h=\sum_j J_{hj}x_j/S$. Delete it and add $J_{ih}J_{hj}/S$ between every pair of its distinct neighbors. Direct substitution preserves their loads. Iterating leaves only positive masses in the support of $\mu$, as claimed.

The argument gives no uniform state bound. Compactness of the probability laws on $P$ and continuity of the moments give the assertions about maximizing sequences in Section 1. The proof does not force the hypothesis on their interior supports.

## 9. Application: removing both contact assumptions from [1, Theorem D.3]

Write $q(u,v)=\alpha u^2+(1-\alpha)v^2$, $0\le\alpha\le1$, and denote the optimum supremum by $s$. It is positive: mix the two axis models. Assume an exact monotone certificate in the following sense. On the interiors of the cells of a finite polygonal subdivision of $P$ there is a bounded field $U$ monotone across all such points, with continuous traces $U_K$ on the closed cells, and
$$
 B_K(x)=q(x)+Dx\cdot U_K(x)\le s\qquad(x\in K).
$$
Refine into convex cells with matching edges if necessary. The bound extends from open cells by continuity. One can assign any incident trace at the exceptional points and keep monotonicity, by taking pairwise limits.

**All-trace assertion.** For any maximizing weak limit $\mu$, $\mu$-almost every point saturates **every** incident trace. This is an almost-everywhere statement, not a claim at arbitrary accumulation points.

Here is the measure argument. Fix a cell $K$ and a point $z$ in its interior. For $0<\epsilon<1$, the field $U(Tx)$ with $Tx=(1-\epsilon)x+\epsilon z$ is monotone on $P$. The homothety has positive scalar linear part. Test the finite models $\mu_j$ converging to $\mu$ with this field. Since $s-q(Tx)-D(Tx)\cdot U(Tx)$ is nonnegative everywhere, its integral is between zero and
$$
 s-\int q(x)\,d\mu_j(x)+O(\epsilon),
$$
uniformly in $j$, by boundedness and monotone work. The first two terms have limsup at most zero since $q$ averages at least the smaller variance. The inverse image of the open cell contains the entire closed cell $K$. Multiply the nonnegative gap by a continuous cutoff between zero and one supported in this inverse image and equal to one on $K$. This gives a continuous test. Pass to the weak limit at fixed $\epsilon$, then restrict the integral to $K$, obtaining
$$
 \int_K (s-B_K(Tx))\,d\mu(x)\le O(\epsilon).
$$
Let $\epsilon$ decrease to zero and use the finitely many cells. This proves the assertion without assuming continuity of the certificate across cuts. For finite optimizers compare [1, Appendix I]. The high-rate manuscript [3, final section] also mentions earlier all-trace investigations in separate archives; we make no priority claim for this observation in isolation.

**Corollary.** An exact certificate with $U_K=c_K+\omega_K Jx$ on each cell, $J(u,v)=(-v,u)$, implies finite attainment. In particular, neither exclusion of interior upper-trace contacts nor exclusion of flat saturated boundary pieces in [1, Theorem D.3] is required.

Indeed $\Delta B_K=2$, so no open cell contains a contact. On an internal edge with unit normal $n$, the difference of the two traces is parallel to $n$. To see this take the two traces at points separated by a small tangential displacement in either direction and apply monotonicity, then let the displacement tend to zero. If the traces are identical along the edge the two rigid fields agree everywhere (their difference vanishes at two distinct points). The common quadratic then cannot attain a local maximum at a relative interior point of the edge.

Otherwise the jump is $b(x)n$ with a nonzero affine restriction $b$ on the edge. If both trace quadratics were identically $s$ there, then $b(x)n\cdot Dx$ would vanish identically. This forces the edge line to be the line $n\cdot Dx=0$ through the origin. But the polynomial identity $B_K=s$ on that line would give $0=s$ at the origin, impossible. Thus there are at most two common contacts per such edge. Together with subdivision vertices we obtain only finitely many possible interior points, modulo a $\mu$-null set. Their union with $\partial P$ is closed, so it carries the support. Apply Section 1.

The argument also works for affine pieces $c_K+M_K x$ if at every internal edge where the two formulas agree along the edge but are different as affine maps, at least one trace polynomial is not identically $s$ there. Monotonicity gives $\operatorname{sym} M_K\succeq0$ and hence $\Delta B_K=2+2\operatorname{tr}(DM_K)\ge2$. The extra condition concerns continuous changes of affine formula, which do not occur for distinct rigid pieces. We have not proved existence of an exact finite piecewise rigid certificate; arbitrarily accurate upper certificates are insufficient for this argument.

## References

1. M. Aznagulov, [How many states does an exact relaxation model need? Sharp state complexity and geometric obstructions for reversible chains](https://arxiv.org/pdf/2611.27406v1), especially Lemma 6.1, Theorem 7.1, Definition 8.2 and Appendix A. We use the finite-cone idea, not continuum stress density.
2. X. Zhang and Z. Cui, [proposal and earlier two-line argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/1965), especially [finite replacement](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/51cc476ade3569d3a8e544f947a5b4c6a81cf5fb/relax/replacement.md). The one-level selection proof is included for completeness.
3. [Sharp high-rate compression in polygonal reversible two-mode designs](https://github.com/Logic1311/reversible-high-rate-compression/blob/8f2713ec7fde25343775a94fe7b6b31831c9e7ff/manuscript.tex), research manuscript, 26 November 2026. See also the [repository description](https://github.com/Logic1311/reversible-high-rate-compression/blob/8f2713ec7fde25343775a94fe7b6b31831c9e7ff/README.md). Comparison only; authorship not verified.
