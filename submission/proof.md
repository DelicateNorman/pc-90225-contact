# A three-contact test for Lennard–Jones clusters

**Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)**  
PC-90225 | partial result | 18 December 2026

## 1. Results

**Theorem.** For every $N\ge2$ and every global minimizer in free three-dimensional space of
$$
 \sum_{1\le i<j\le N} V(|x_i-x_j|),\qquad V(r)=r^{-12}-r^{-6},
$$
the shortest pair distance satisfies **$d>22/25$**. The finite zero of the potential is one.

This computer-assisted bound strengthens our $7/8$ result [4]. The strict bound of one asked for in [1,2] remains open here. Lee and Lim [3] describe in their abstract the move of a surviving endpoint toward a vacancy and reinsertion with two contacts. We use that idea and the force and packing method from [4]. The main change is a geometric alternative: either we can reinsert with **three** contacts, or a stronger packing constraint holds on the other particles. This must be tested **after** the displacement. We give separate certificates, including a radial one that only needs rational polynomial signs. The earlier $7/8$ computation is not required.

## 2. A geometric alternative

Let $S$ be a finite set in $\mathbb R^3$ with separation at least $\delta>0$, and let $\rho\ge\delta$. Call a point a free triple if all centers in $S$ are at distance at least $\rho$ from it and at least three are at distance exactly $\rho$.

**Lemma.** If there is no free triple, every subset of diameter strictly less than $\sqrt3\,\delta$ has at most two members.

**Proof.** Consider spheres of radius $\rho$ centered at the points. Call a center active if some point on its sphere is strictly farther than $\rho$ from every other center. A pair at distance in $(0,2\rho)$ is called visible if some point on the intersection circle is strictly farther than $\rho$ from every other center. On a visible circle all points have this property: the strictly free part is open, and is closed relative to the circle because a limit with another equality would give a free triple. Both centers are active since the spheres meet transversely.

On the sphere of an active center $i$, each other center $j$ at distance $x<2\rho$ cuts out an open cap, of directions closer than $\rho$ to $j$. Its angular radius is $\alpha(x)=\arccos(x/(2\rho))$. A boundary point of the union of open caps is on at least one cap rim by finiteness and has no other equality, by the hypothesis. Thus it lies on a visible circle. Conversely the entire rim of a visible cap is on this boundary. Centers at distance $2\rho$ give no open cap; equality there on a rim would count as a third contact.


The closed visible caps on this sphere are pairwise disjoint: no rim point belongs to any other closed cap, and the caps have radii below $\pi/2$. **Every open cap lies in one visible cap.** Indeed the complement of the finitely many disjoint closed visible caps is connected (a path can detour around slightly enlarged disjoint disks). It contains a strictly free point and meets no boundary of the union of open caps. So it is outside that union. The visible rims are outside the union too, and each open cap is connected.

If a cap for $k$ at distance $L$ lies in a visible cap for $j\ne k$ at distance $x$, we have $x\le L$ and the angle $\theta$ of the two directions satisfies
$$
 \theta\le\alpha(x)-\alpha(L),\qquad
 \cos\theta\ge x/L,\qquad |j-k|^2\le L^2-x^2. \tag{1}
$$
Here we identify a center with its position. The cosine inequality follows by expanding the difference, since
$\sqrt{1-u^2}\sqrt{1-v^2}\ge u(1-v^2)/v$ for $0<u=x/(2\rho)\le v=L/(2\rho)<1$.

In fact **all centers are active**. In each component for edges shorter than $2\rho$, an extreme center in a generic direction has a strictly free forward point (avoid the finitely many tangency directions to outside centers). If an inactive center exists, take a closest active-inactive pair $i,k$; by connectivity within the mixed component, the minimum across the two classes is below $2\rho$. Its cap at $i$ cannot be visible. By (1) the active center $j$ is closer to $k$, impossible.


By (1) every edge shorter than $\sqrt2\,\delta$ is visible. Suppose some edge $ik$ of length $L<\sqrt3\,\delta$ is not visible. Then (1) gives $j$ with $x=|i-j|$, $y=|j-k|$ and $x^2+y^2\le L^2$. Thus $x,y<\sqrt2\,\delta$, so $ji,jk$ are visible. At $j$ their directions are separated by at least $\alpha(x)+\alpha(y)$, since the visible caps are disjoint. The cosine rule gives
$$
 L\ \ge\ 2\rho\sin\left(\arcsin\frac{x}{2\rho}+\arcsin\frac{y}{2\rho}\right)
 \ \ge\ 2\delta\sqrt{1-\delta^2/(4\rho^2)}
 \ \ge\ \sqrt3\,\delta .
$$
The first expression is the opposite side at angle $\alpha(x)+\alpha(y)$, by expansion; the arcsines are each less than $\pi/4$, so their sum is in the increasing range. This contradiction proves visibility for all lengths below $\sqrt3\,\delta$.

Three centers with all lengths below this threshold would therefore have angles all strictly greater than $\pi/3$ (each visible cap has angular radius greater than $\pi/6$). This is impossible, including for a collinear triple. This proves the lemma.

## 3. Two displacements and the common inequality

The pair minimum is $-1/4$ at $m=2^{1/6}$. This deals with $N=2$. Suppose henceforth $N\ge3$ and $d\le22/25$. Select any shortest pair and set $\tau=9/64$. Remove one of its endpoints, then shift the other by $\tau d$ **toward** the removed point. Since $\tau<1$ there is no collision.

We can now reinsert the removed particle for an energy cost at most $-1/2$. To verify this, join all points of the original configuration at distances at most $b=(22/5)^{1/6}$. This graph is connected: otherwise translating one component rigidly has a positive semidefinite energy Hessian at zero by minimality, but its trace is the sum over crossing pairs of $132r^{-14}-30r^{-8}<0$.

If any edge survives deletion, its length after the shift is at most $b+\tau d<2m$. Otherwise all remaining points had edges to the deleted one, so the shifted endpoint and a third point are at most $(1-\tau)d+b<2m$ apart. Both comparisons follow from $b<1.3$ and $m>1.1$.

In the shifted configuration, take a nontrivial component of the graph of distances **strictly** below $2m$, and an extreme center in a generic direction within this component. On the sphere of radius $m$ about it, the forward pole lies strictly outside the radius-$m$ balls of the other centers in the component. Some point of the sphere is strictly inside another such ball by adjacency. Along a continuous path between these points, the distance to the nearest other center in the component therefore attains $m$. Centers outside the component are at least $m$ from every point on the sphere. Thus at the selected point there are two contacts at $m$ and all additional distances are at least $m$. This proves the cost assertion.

Rescale positions by dividing by $d$ and energies by multiplying by $d^{12}$. Use
$$
 q=d^6,\quad Q=(22/25)^6,\quad u_q(r)=r^{-12}-q r^{-6},\qquad
 p_e=(0,0,e/2),\quad e=\pm1 .
$$
For each external point $x=(x_1,x_2,z)$ and each endpoint, set
$$
 r_e=|x-p_e|,\quad \xi_e=ez-1/2,\quad
 t_e=|x-(1-2\tau)p_e|,\qquad t_e^2=r_e^2+2\tau\xi_e+\tau^2.
$$
Here $r_e\ge1$, and $t_e^2=(1-\tau)r_e^2+\tau r_{-e}^2-\tau(1-\tau)\ge1-\tau+\tau^2$.

We apply the lemma to each configuration **after deletion and motion but before reinsertion**. In scaled coordinates the radius is $\rho=m/d>1$, the shifted centers have separation at least $\delta=\sqrt{1-\tau+\tau^2}$, and the external points are common to both comparisons.

* If both configurations have a free triple, in each we may reinsert at cost at most $-3/4$ in original units. Put $\gamma=3/4$ and take $\ell\in[17/128,19/128]$ as certified in §5.
* Otherwise put $\gamma=1/2$ and $\ell=1/8$. The preceding two-contact argument applies to **both** configurations. By the lemma for **one** of them, every ball of radius $a=81/100$ in scaled units contains at most two of the common external points, since $4a^2<3(1-\tau+\tau^2)$. We do not need this property for the original pair plus those points.

For the comparison keeping endpoint $e$, the total change is nonnegative by minimality and at most
$$
 -(1-q)-\gamma q^2+\sum_x\left[u_q(t_e)-u_q(r_e)-u_q(r_{-e})\right].
$$
The first term removes the pair once; the second accounts for reinsertion. On the other hand, in the **original** configuration move just endpoint $e$ outwards at unit speed in the scaled coordinates. Its external energy derivative is the sum of
$$
 D_e(x;q)=\xi_e(12r_e^{-14}-6q r_e^{-8}).
$$
The mutual derivative is $-12+6q$, whence $\sum_x D_e=12-6q$.

Add the two comparison inequalities and the two derivative identities with multiplier $\ell$ in the indicated range. This gives
$$
 \sum_x\sum_{e=\pm1} F_e(x;q)\ \ge\ 2 B(q),\tag{2}
$$
where
$$
 F_e=u_q(t_e)-2u_q(r_e)+\ell D_e(x;q),\qquad
 B(q)=1-q+\gamma q^2+\ell(12-6q).
$$
In particular the factor two on $u_q(r_e)$ is needed even though only **one** particle is removed per comparison.

**Reduction to one threshold.**

Holding the rescaled points fixed,
$$
 r_e^6\partial_q F_e=2-(r_e/t_e)^6-6\ell\xi_e/r_e^2>0 .
$$
Indeed if $\xi_e\ge0$ use $t_e\ge r_e$ and $\xi_e\le r_e$ to bound this below by $1-6\ell$. Otherwise $t_e^2\ge(1-\tau)r_e^2$ and $(1-\tau)^3>1/2$. Since $B'(q)<0$ on $[0,Q]$, inequality (2) holds also at $Q$. This rules out a possible gap in testing just the upper threshold.



## 4. The case with a packing restriction

Here $\ell=1/8$ and $\gamma=1/2$. We rule out (2) at $Q$ using the radius-$a$ balls alone. For **each** endpoint, take it as origin and distribute the following nonnegative measure:

* uniform mass $w$ on each sphere of radius $h$, with $(100h,1000w)$ given by
  $$
   (85,330),\quad (100,128),\quad (120,110),\quad (140,74),\quad (160,74),\quad (180,5);
  $$
* volume density $3\mu s^{-6}/(4\pi a^3)$ at radii $s\ge2$, with $\mu=23Q/20$.

Let $S(r)$ be its mass in a radius-$a$ ball centered a distance $r\ge1$ from this endpoint. Its sum over all external points is at most twice the whole measure, since multiplicity of coverage is at most two everywhere. The exact comparison is
$$
 2\left(\sum w+\frac{\mu}{8a^3}\right)< B(Q)
$$
with slack greater than $0.1$. We show $F_e(x;Q)\le S(r_e)$, contradicting (2) after summation.


For $r\ge2+a$, the volume part alone supplies $\mu/(r^2-a^2)^3$ by angular integration, hence at least $\mu/r^6$. To see that this suffices, use the radial and transverse second derivatives of $u_Q$ at distance $s\ge r-\tau$: the former $156s^{-14}-42Qs^{-8}$ is negative, and the latter is at most $6Q(r-\tau)^{-8}$. Taylor along the inward shift and $|D_e|\le6Qr^{-7}$ give
$$
 F_e\le Qr^{-6}\left(1+\frac{6|\ell-\tau|}{r}
   +\frac{3\tau^2}{r^2}(1-\tau/r)^{-8}\right)\le \mu r^{-6},
$$
using the worst value $r=2+a$ in the parentheses.

For smaller radii the spherical cap fraction at radius $s>0$ is
$[a^2-(s-r)^2]_+/(4sr)$. Integration gives for $1\le r\le2+a$
$$
 S(r)=\sum w\frac{[a^2-(h-r)^2]_+}{4hr}
 +\frac{3\mu}{4a^3 r}\,\mathbf 1_{\{r+a\ge2\}}
 \big[I(r+a)-I(2)\big],
$$
$$
 I(s)=\frac{r^2-a^2}{4s^4}-\frac{2r}{3s^3}+\frac{1}{2s^2}.
$$
Indeed $I'(s)=(a^2-(s-r)^2)/s^5$; beyond $2+a$ the lower endpoint becomes $r-a$, giving the full-ball formula above.

The script [sparse.py](sparse.py) uses exact rational arithmetic. Partition at $1,2-a,2,2+a$ and all $h\pm a$ in the range, and bisect each resulting interval. These 18 closed intervals suffice since the mass formula is continuous across all cuts. The admissible axial variable $\xi_e$ ranges from $b=\max(-r,-r^2/2)$ to $r$ by the other endpoint's distance constraint. Set $\xi_e=b+(r-b)u$, $0\le u\le1$. With $y=t_e^2$ the program forms the polynomial
$$
 r^{14} y^6(r+a)^4\big[S(r)-F_e(x;Q)\big].
$$
The clearing factor is strictly positive. On each rectangle $[l,h']\times[0,1]$ it substitutes $r=(l+h'X)/(1+X)$ and $u=Y/(1+Y)$, multiplying by powers of $1+X$ and $1+Y$ at the respective polynomial degrees. The binomial theorem gives the two coefficient transformations. Every coefficient is strictly positive, which proves the claim on the closed rectangle, using leading coefficients at infinite parameters.

**Alternative check.** Under unit inversion the exterior density becomes constant on the ball of radius $1/2$. The test ball maps to one of radius $a/(r^2-a^2)$ at distance $r/(r^2-a^2)$. The optional [inversion.py](inversion.py) uses the volume of the intersection instead of the radial primitive. The polynomial above has bidegree at most $(31,7)$: the supply after multiplication by $r(r+a)^4$ has degree at most six, and $y$ has bidegree at most $(2,1)$. In particular the term $\xi_e y^6$ can have angular degree seven. With both axes reversed, interpolation on $32$ by $8$ nodes gives all Bernstein coefficients exactly. They are strictly positive on all 18 rectangles.

## 5. The case of three contacts in both comparisons

Here $\gamma=3/4$. We adapt the meridian bound of [4], now with a new table of 206 ring pairs, a different threshold and outward rounding of that threshold. In this section $a$ in a ring is its height.

Set $\eta=1/64$. We claim for $r=r_e\ge13/4$ that
$$
 F_e(x;Q)\le Q(r^{-6}+6\eta r^{-7}).\tag{3}
$$
For clarity write $u=u_Q$, $D=D_e(x;Q)$. Throughout the straight segment of length $\tau$ toward the vacancy the distance $s$ to $x$ satisfies $s\ge r-\tau>3$. The radial and transverse eigenvalues of the Hessian of $u$ are
$$
 156s^{-14}-42Qs^{-8}<0,\qquad
 -12s^{-14}+6Qs^{-8}\le6Q(r-\tau)^{-8}.
$$
Taylor's formula in this direction gives
$$
 u(t_e)-u(r)\le -\tau D+3Q\tau^2(r-\tau)^{-8}.
$$
Here $|D|\le6Qr^{-7}$ since $Qr^6>2$. Use $-u(r)\le Qr^{-6}$ for the other copy. The net coefficient in units of $6Qr^{-7}$ is at most
$$
 |\ell-\tau|+\frac{\tau^2}{2r}(1-\tau/r)^{-8}
 \le\frac1{128}+\frac{\tau^2}{2(13/4)}(1-4\tau/13)^{-8}<\eta
$$
by rational arithmetic. This proves (3). It is $\eta$, **not** the multiplier $\ell$, that will be used in the exterior density.



### Local inequality

For squared distance $v\ge0$ let
$$
 f(v)=2(1/2-v)_++2(1/6-v)_+-4(1/12-v)_+ .
$$
Here $x_+=\max(x,0)$. Equivalently this is the maximum of
$0,1-2v,\min(1,4/3-4v)$; it is nonincreasing.

For any one-separated set and any center $y$,
$\sum_x f(|x-y|^2)\le1$. Translate $y$ to zero and keep just the
points with norm below $1/\sqrt2$. With the simpler weight $1-2v$
this follows immediately: the sum of squared norms of $n$ points
is at least $(n-1)/2$, by the pairwise variance identity.

The improved part can apply to only one point, of norm
$t<1/\sqrt6<1/2$. With no others the result is clear. Let the other
$k\ge1$ points have centroid $c$ and mean squared deviation $V$;
$V\ge(k-1)/(2k)$ by the same identity. By separation from the special
point $x_0$,
$V+|c-x_0|^2\ge1$. Thus their mean squared norm is at least
$$
 V+(\sqrt{1-V}-t)_+^2
 \ \ge\ \frac{k-1}{2k}+
 \left(\sqrt{\frac{k+1}{2k}}-t\right)^2 ,
$$
using $V<1/2$ and monotonicity of the first expression in $V$.
Their total weight is at most
$1-2(\sqrt{(k+1)/2}-\sqrt k\,t)^2\le1-2(1-t)^2$:
the bracket increases for real $k\ge1$ since $t<1/2$.
Finally $4/3-4t^2\le2(1-t)^2$ by completing the square.
This proves the inequality including the plateau where the special
weight is one.

### Rings and tail

At a center $y$, deduct the two endpoint weights from one to bound the
sum available to external particles. Average this inequality over the
azimuth of the circle of radius $h$ and height $a$ about the pair axis.
Write the resulting weight at $x$ as $K_{h,a}(x)$. A row $(h,a,w)$
of [the certificate](rings.txt) uses two circles at $\pm a$, even if
they coincide. Its cost **per endpoint** is
$$
 w\left(1-\sum_{e=\pm1} f(h^2+(a-e/2)^2)\right).
$$
Its contribution to the majorant for the **sum** of the two endpoint functions is
$w(K_{h,a}(x)+K_{h,-a}(x))$.

For the exterior, use $R=5/2$. Put
$$
 H(t)=\int_{t^2}^\infty f(v)\,dv
 =\sum_{(w,c)} w(c-t^2)_+^2,\qquad
 M=\int_{\mathbb R}H(t)\,dt=\frac{16}{15}\sum_{(w,c)} w c^{5/2},
$$
with pairs $(1,1/2),(1,1/6),(-2,1/12)$ in these sums.
The spatial integral of $f(|y|^2)$ is $\pi M$ by slicing.
For each $p_e$ integrate the local inequality in $dy$ at centers
$|y-p_e|=s\ge R$ against the density
$$
 g(s)=\frac{Q}{\pi M}(s^{-6}+6\eta s^{-7}).
$$
Ignoring any deduction for endpoints here, its cost per endpoint is
$4Q/(3MR^3)+6\eta Q/(MR^4)$ by radial integration.

The resulting weight of an external particle at distance $r\ge1$
from this endpoint is
$$
 C(r)=\frac{\pi}{r}\int_R^\infty s\,g(s)H(s-r)\,ds .
$$
Indeed the polar angle integral changes variable to squared distance
from the external point, with upper endpoint $(s+r)^2>1/2$.
For any $1\le r_0\le r\le r_1$, put
$$
 A=\int_{R-r_0}^\infty H(t)\,dt,\qquad
 D=\int_{R-r_0}^\infty t H(t)\,dt,\qquad
 T=(r_1+D/A)^{-1}.
$$
Then
$$
 C(r)\ \ge\ \frac{Q A}{M r_1}T^5(1+6\eta T)
$$
(take zero if $A=0$). To see this use $t=s-r$, discard the range
below $R-r_0$, increase $r$ to $r_1$ in all remaining denominators,
then apply Jensen to the convex powers $-5,-6$ under density $H/A$
on that restricted interval. $D\ge0$ by symmetry of $H$.
For $r\ge13/4>R+1/\sqrt2$ take $r_0=r_1=r$; then $A=M,D=0$.
This gives $C(r)\ge Qr^{-6}+6\eta Qr^{-7}\ge F_e(x;Q)$ by (3).

### Finite target

It suffices to check the total cost per endpoint (rings plus exterior) is below $B(Q)$ and
$$
 \sum_{e=\pm1}(F_e(x;Q)-C(r_e))
 \ \le\ \sum_{(h,a,w)} w(K_{h,a}(x)+K_{h,-a}(x))
$$
whenever $r_+,r_-\ge1$. Outside the two balls of radius $13/4$ this
is automatic. The integer cover below proves the rest for the supplied table
with $\ell=9394610392/2^{36}$. Summing over external particles and
applying the local packing inequalities then gives a strict upper
bound below $2B(Q)$ in contradiction to (2) at $Q$. This proves the
theorem subject to the finite checks that follow.

## 6. Verification of the ring inequalities

For this branch the trusted inputs are the
two checker sources and their stated toolchain. The text certificate is
checked, not trusted. Use [verify.py](verify.py) as the entry point:
the C++ half alone neither computes the budget nor validates the provenance
of the auxiliary tables.

### Scales and total cost

Let $U=2^{20}$, $P=2^{36}$. The first line in [rings.txt](rings.txt)
must encode $22/25,5/2$ in ten-thousandths and $\ell$ in units of $1/P$ in the interval $[17/128,19/128]$.
The remaining lines encode $h,a$ in units of $1/U$ and positive weights
in units of $1/P$. [verify.py](verify.py) uses rational arithmetic for
the ring costs and 144-bit Arb balls for the mass and total cost. It
requires a strictly positive lower bound on the slack. The supplied
certificate has slack greater than 0.02442 per endpoint.

### Meridian

By rotation and reflection we need only positions $(s,0,z)$ with
$s,z\ge0$. The nearer endpoint is at height $1/2$.
If either $s$ or $z$ exceeds four, both endpoints satisfy the exterior
test. [cover.cpp](cover.cpp) covers the closed square $[0,4]^2$ by
recursive quartering, retaining boundaries. A box is discarded if
the largest possible squared distance to the nearer endpoint is below
one, or the smallest is at least $(13/4)^2$. Otherwise clamp each
lower squared distance to one. The bounds for a squared coordinate
use both endpoints and, for the minimum, zero if the range straddles it.
Every nondiscarded box must satisfy the majorization inequality or
split into four. An unresolved square at side $1/U$ fails the check.

In function 'site', for one endpoint let $x=r_e^{-2}$.
With lower and upper bounds $a,b$ for $x$, the energy part is at most
$2(Q b^3-a^6)+d_1^6-Qc_1^3$, where $[c_1,d_1]$ bounds $t_e^{-2}$. For the latter, shift the interval for $\xi_e$ by $+\tau$ before squaring and clamp the lower bound for $t_e^2$ to at least $1-\tau+\tau^2$. The factor multiplying $\ell\xi_e$ lies between
$12a^7-6Q b^4$ and $12b^7-6Q a^4$. Use all four signed products
with the endpoints of the range of $\xi_e$. Subtract the lower bound
on $C$ below. Alternatively if the entire radial interval is exterior,
return zero for this endpoint, since $F_e-C\le0$.

### Tail tables

Take $r_0$ by rounding the minimum distance down to a multiple of
$1/4096$ and $r_1$ by rounding the maximum distance strictly up in
units $1/U$. For each pair $(w,c)$ in $H$ clamp $R-r_0$ to
$[-\sqrt c,\sqrt c]$, calling the result $v$. Integration gives
contributions to $A,D$ respectively
$$
 w\left(\frac8{15}c^{5/2}-c^2v+\frac23cv^3-\frac15 v^5\right),
 \qquad w(c-v^2)^3/6 .
$$
Arb certifies a lower bound on $A/M$ and upper bound on $D/A$ in
units $1/P$. For a vanishing or unresolved small cap use the trivial
zero lower bound for its whole contribution. The program evaluates the
Jensen expression with $6\eta=6/64$ by rounding down all positive multiplications and
divisions after increasing the denominator in $T$.

### Azimuthal averages

With ring height $a$ (either sign), squared distance to a ring point is
$v+b(1-\cos\theta)$ where $v=(s-h)^2+(z-a)^2$ and $b=2sh$.
Use separate maxima for $v$ and $b$ on the box: since $f$ is
nonincreasing this gives a lower bound on the average. A ring with
minimum $v\ge1/2$ contributes zero everywhere on this box and its
descendants. Other rings are nonnegative so one may stop as soon
as the sum suffices.

For each hinge put $m=c-v$. Its positive-part average is
$$
 \frac1\pi\int_0^\pi(m-b+b\cos\theta)_+\,d\theta
 =\max_{0\le y\le1}\left((m-b)y+\frac b\pi\sin(\pi y)\right)
$$
since the integrand before truncation is decreasing. The answer is zero
for $m\le0$, and $m-b$ for $m\ge2b$. Otherwise sample this concave
function at $y=j/N$, $N=2048$, using a certified floor of
$P\sin(\pi j/N)/\pi$ from Arb (the endpoints are zero).
The integer sequence of floors is checked to have nonincreasing
differences, so binary search finds the exact maximum of the rounded
samples. This is a lower bound. For an upper bound add
$b(1/P+1/(2N^2))$: flooring loses at most $b/P$ and linear interpolation
on a mesh interval costs at most $\pi b/(8N^2)$ by the second derivative.
Use lower bounds for the two positive hinges and an upper bound for
the negative hinge, combine with coefficients $2,2,-4$, and clamp
below at zero. The common denominator $12 U^2$ makes all three
thresholds exact.

### Integer audit

The quantity and coordinate scales above are separate. Products of
quantities are divided by $P$ with floor or ceiling for nonnegative
operands. The final signed force multiplication truncates toward
zero then adds one unit for an upper bound. Integer square root
uses a floating estimate but corrects it in both directions by
integer comparisons. The candidate list is restricted to at most
256 rows, $0\le h,a\le4$ and weights at most one before reflection.

Coordinates and differences have magnitude at most $8U$, and
$12v$ in coordinate square units is at most $12\cdot128U^2$.
The signed product with an axial coordinate is bounded by
$4.5U\cdot 13P<2^{63}$ since $0\le a,b\le1$ in the reciprocal
bounds, $Q<0.47$ and the force factor is in $[-3,12]$ up to rounding.
The displaced reciprocal squared distance is at most $1/(1-\tau+\tau^2)<1.14$ before rounding; its outward-rounded powers through the sixth are below three. For $Q=113379904/244140625$ the code uses the floor of $PQ$ and that floor plus one as lower and upper fixed-point endpoints, respectively. In products with nonnegative powers use the upper endpoint for positive terms of an upper bound, the lower for negative ones; the lower also suffices in the tail majorant's supply. The accumulated weights fit even at $512\cdot 2P$. Larger intermediate
products (angle scaling, powers, ratios and signed multiplication by
the force multiplier) use signed 128-bit arithmetic; even the largest
distance-scale product times $P$ is below $2^{90}$. The build requests
signed overflow traps. An interrupted or incomplete run is not acceptance.

On the supplied list the checker visits 6,146,933 squares, with maximum depth 17 and no unresolved squares. See [the guide](../README.md) for the commands and [recorded output](../check_output.txt) for the individual tests. The analytic comparisons above and the finite calculation are both required. No optimality of the search or inference from samples is used.

## References

1. M. K.-H. Kiessling and D. J. Wales, [A note on the minimal pairwise distance in optimal Lennard-Jones N-body clusters](https://arxiv.org/pdf/2511.15008v1), abstract, §2.3 and §4. The text in the abstract and conclusion is strict; (12) is non-strict.
2. X. Zhang and Z. Cui, [proposal #2349](https://github.com/OpenRSI-Foundation/physics-commons/issues/2349), [earlier 17/20 argument, packing lemma and code](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/e20bd5316ba112721e71975191e7c6f58f6e4e2a/spacing).
3. S. H. Lee and J. Lim, [Moving both ends of a closest pair: a uniform 0.8467 $\sigma$ separation bound for finite Lennard–Jones ground states](https://doi.org/10.26434/chemrxiv.15014042/v1), [Crossref abstract](https://api.crossref.org/works/10.26434/chemrxiv.15014042/v1) only.
4. X. Zhang and Z. Cui, [PC-90225 solution #2595](https://github.com/OpenRSI-Foundation/physics-commons/issues/2595), [earlier proof and checker](https://github.com/DelicateNorman/pc-90225/tree/f07c1f638a74edc88c21857b90b086a593183dcd). Sections 3, 5 and 6 here and the ring verification programs adapt that work.
