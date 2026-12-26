# A robust disk model for positive area entropy and the elliptic class of symplectic surface maps

Solution to OpenPhysics Commons problem PC-008378 (PC-8378).

**Theorem.** There is a nonempty open set of smooth area-preserving embeddings of the closed unit disk into the plane such that every embedding in this set has a compact invariant subset of the open disk with positive maximal Lyapunov exponent on a set of positive area.

Consequently, on every compact symplectic surface the smooth area-preserving maps with positive area entropy contain an open dense subset of the open class with a nondegenerate elliptic periodic orbit as specified in PC-008378. The answer to the Baire-genericity question in that class is affirmative. The proof gives the same conclusion in the larger class admitting an elliptic orbit with nonreal multipliers.

The second conclusion uses the published universality theorem of [Gelfreich and Turaev, Theorem 1](https://www.ma.imperial.ac.uk/~dturaev/mypapers/rcd10.pdf). The earlier approximation theorems of [Berger and Turaev](https://arxiv.org/abs/1704.02473) and their [family version, Theorem B](https://arxiv.org/abs/2507.11375) do not assert this open density. Our model allows general smooth area-preserving perturbations, with no prescribed connections between saddles. It leaves open the behavior of general weakly stable maps in [Berger's Question 2.19](https://arxiv.org/pdf/2510.12929), PC-002422.

We adapt methods of the recent [OpenAI standard-map preprint](https://github.com/openai/math/tree/main/preprints/Positive-Metric-Entropy-for-the-Standard-Map-at-Large-Parameters-September-23-2026), especially its matched expansion scales and limiting balance. See also [Slijepčević](https://arxiv.org/abs/2611.09361) for a quantitative alternative in that family. We include the full estimates and balance used here. The new model alternates three different rigid rotations with strong latitude twists on the round sphere. Using different rotations prevents an identity between the two profiles that would otherwise permit near-total cancellations. Transversality fails at some longitudes, so we use a weighted comparison that tolerates discarding a small fraction of a curve. Finally an elliptic point and an invariant circle let us exclude a small cap.

All openness assertions use the smooth topology. The construction of the open disk condition in fact requires only finitely many derivatives.

## 1. A criterion for asymptotically full expansion

This section adapts the compactness and capped-loss argument of [OpenAI, *Positive Metric Entropy for the Standard Map at Large Parameters*, September 2026, §§6–8](https://github.com/openai/math/tree/main/preprints/Positive-Metric-Entropy-for-the-Standard-Map-at-Large-Parameters-September-23-2026). We give the argument because our comparison across a fast segment is weaker and the underlying maps are different.

Consider a family of stationary, invertible, two-dimensional, determinant-one linear cocycles over probability spaces, in oriented Euclidean fibers. Let \(M\to\infty\) bound each step's operator norm. Write \(T_{a,b}\) for a product from integer time \(a\) to integer time \(b\) and
\[
 d(a,b)=\log_M\|T_{a,b}\|,\qquad h[a,b]=1-d(a,b)/|a-b|
 \quad(a\ne b).
\]
An observation is a Lipschitz function of finitely many such \(h\)'s, with bounds on their number, the Lipschitz constant and the absolute value of the function. All probabilities and expectations refer to the stationary law.

**Criterion.** Suppose the following hold uniformly.

1. For each fixed positive integer \(n\), \(\mathbb E h[0,n]\to0\).
2. There are positive constants \(\delta,C,\gamma\) such that
\[
 \Pr\{\min(d(-n,0),d(0,n))\ge(1-\delta)n,\quad d(-n,n)\le\delta n\}
 \le Ce^{-\gamma n}.
 \tag{1.1}
\]
3. Fix constants \(c_b<1,\ \kappa,\sigma>0\). Suppose that for any fixed observation bounds and \(t,\eta>0\), all sufficiently large \(M,n=b-a\) have the following property. Let \(W\ge0,H\) be observations, one using only indices within \(\kappa n\) of \(a\), the other within \(\kappa n\) of \(b\), in either order. Then
\[
 \mathbb E[{\bf1}_{d(a,b)\ge c_b n}\,W{\bf1}_{H>t}]
 \le \bigl(\eta+C_\eta\Pr(H>t/2)\bigr)\mathbb E W
        +C_\eta M^{-\sigma n}.
 \tag{1.2}
\]
The constants on the right may also depend on \(t\) and the observation bounds.

Then the integrated top Lyapunov exponent divided by \(\log M\) tends to one.

### 1.1. Distances and scales

The product distances are restrictions of distances in the hyperbolic plane scaled by \(1/(2\log M)\). Indeed, in oriented orthonormal frames take the points \(T_{0,j}^{-1}\sqrt{-1}\) in the upper half-plane. The distance formula follows by singular value decomposition. Join consecutive points by constant-speed geodesics. Shift all time arguments by one common uniform variable in \([0,1]\), independent of the cocycle. Denote these new random distances by \(D\). They are stationary under real translations and are bounded by time differences. Integer shifts of the unshifted path preserve its distance law, including interpolation. The hyperbolic plane four-point inequality, in product form, gives
\[
 B_v(x,z)\ge\min\{B_v(x,y),B_v(y,z)\}-C_0,\qquad
 B_v(x,y)=D(v,x)+D(v,y)-D(x,y)
 \tag{1.3}
\]
with an absolute \(C_0\) for \(M\ge2\). We use only the standard uniform hyperbolicity of the hyperbolic plane here.

Integer-time estimates apply to \(D\) with endpoint errors at most two. In particular (1.1) holds for arbitrary real centers and real lengths \(n\ge1\), with \(\delta\) decreased by a fixed factor and the other constants adjusted. Round the center and length to nearest integers for large \(n\). Similarly, in a test on intervals whose endpoints are fixed real multiples of \(n\), changing to integer times changes each normalized loss by \(O(1/n)\). We can increase \(c_b\) slightly and decrease \(\kappa\) so the strict comparisons used with (1.2) survive rounding. Only finitely many nonzero interval lengths occur in each such test. The replacement of a bounded Lipschitz weight costs \(O(1/n)\), and a strict positive threshold can be halved.

Let \(e(n)=\mathbb E(1-D(0,n)/n)\). For fixed positive integer \(n\), the first hypothesis gives \(e(n)\to0\). Indeed the interpolated segment is contained in the unshifted segment of length \(n+1\), with no larger absolute loss by the triangle inequality. At fixed parameter the large-time limit of \(1-e(n)\) is the normalized integrated exponent, by the subadditive ergodic theorem and boundedness.

Here are two useful consequences of (1.3). For a symmetric interval of radius \(n\), translate its center to zero. Put
\[
 A=n-\min\{D(-n,0),D(0,n)\},\qquad L=B_0(-n,n).
\]
For \(0<s\le n\),
\[
 B_0(-s,s)\ge \min\{L,2s-2A\}-2C_0.                     \tag{1.4}
\]
In fact the product at zero of two points of either wing at times of magnitude \(s,n\) is at least \(2s-2A\). Apply (1.3) twice. If \(L>C_1(1+A)\) with \(C_1\) sufficiently large, \(s=\lfloor L/2\rfloor\) has both wings of length in distance at least \(s-A\) and \(D(-s,s)\le 2A+2C_0\). By (1.1), the expectation of \(L\) on this case is at most \(\sum_{s\ge1}C(2s+2)e^{-\gamma s}\). Since \(\mathbb E A\le 2ne(n)\) and \(e(2n)-e(n)=\mathbb E L/(2n)\),
\[
 e(n)\le e(2n)\le C_2 e(n)+C_2/n.                         \tag{1.5}
\]

Suppose some sequence has normalized integrated exponent bounded away from one. Choose powers of two \(n_0\to\infty\) slowly enough that \(e(n_0)\to0\). Let \(N\) be the first dyadic doubling scale at least \(n_0\) with \(e(N)>\sqrt{e(n_0)+1/n_0}\). For \(\epsilon=e(N)\), (1.5) gives
\[
 \epsilon\to0,\quad n_0\epsilon\to\infty,\quad
 e(2^j n_0)=o(\epsilon),\quad e(2^j N)=O_j(\epsilon)
 \tag{1.6}
\]
for each fixed integer \(j\).

### 1.2. Measures on continuous distance functions

Use the compact space \(X\) of continuous pseudometrics on \(\mathbb R\) bounded by \(|s-t|\), with local uniform convergence. Compactness follows from the triangle inequality and Arzelà–Ascoli. Delete the compact set of functions \(w|s-t|\), \(0\le w\le1\), to obtain \(U\). Put \(D_n(s,t)=D(ns,nt)/n\), with law \(P_n\). Define
\[
 \mu_M=\epsilon^{-1}\sum_{n_0\le n<N}P_n,\qquad
 \nu_M=\epsilon^{-1} P_N,\qquad \xi_M=\epsilon^{-1}P_{n_0},
 \tag{1.7}
\]
summing only powers of two.

For a nontrivial interval \(I\) and a pseudometric \(d\in X\), use \(h(I)=1-d(I)/|I|\) with \(d(I)\) its endpoint distance. For its two halves let the losses be \(a,b\), and set \(J(I)=h(I)-(a+b)/2,\ V(I)=(a-b)^2\). These are nonnegative. For fixed \(|I|=p\) a power of two,
\[
 \int (J(I)+V(I))\,d\mu_M=O_p(1),\quad
 \int h(I)\,d\nu_M=O_p(1),\quad \int h(I)\,d\xi_M=o(1).
 \tag{1.8}
\]
The first estimate for \(J\) telescopes since \(\mathbb E J(I)(D_n)=e(pn)-e(pn/2)\). For \(V\) use \(V/4\le(a^2+b^2)/2-h(I)^2+2J\) and telescope the squares. The other estimates follow from (1.6).

The tests \(J+V\) over intervals with dyadic endpoints and power-of-two lengths separate every point of \(U\) from the deleted set. Vanishing on all subdivisions forces all adjacent subintervals to have the same speed, and additivity gives that speed between any two subdivision points. Exhaust the line by nested such intervals. Thus finitely many tests have sum bounded below on each compact subset of \(U\). Since \(J+V\le5h\), a subsequence of the three measures converges vaguely there to locally finite \(\mu,\nu,0\). All limits are translation invariant. They are supported on the exact inequality (1.3) with zero error by rescaling. Estimate (1.8) for nonnegative tests passes to the limits by compact exhaustion.

The homeomorphism \(S d(s,t)=d(2s,2t)/2\) on \(X\) fixes the deleted set pointwise and preserves \(U\) in both directions. Telescoping gives \(S_*\mu=\mu+\nu\) on \(U\). Therefore
\[
 \mu=\mu_\infty+\sum_{j\ge1}(S^{-j})_*\nu,\qquad
 S_*\mu_\infty=\mu_\infty.                                  \tag{1.9}
\]
Indeed all finite partial sums are dominated by \(\mu\). Subtract their limit locally to get a nonnegative remainder, invariant also under translations since dilation conjugates translations to translations.

### 1.3. Shape of the limit

Almost surely for these measures, no triple \(x-s,x,x+s\) has both wing distances \(>(1-\delta)s\) and full distance \(<\delta s\). The rescaled probability of each such open condition with fixed rational \(x\) and rational \(s>0\) tends to zero by summing (1.1) and using (1.6). Use continuity and (1.9) to include every center and the measure \(\nu\).

For a given limit distance let \(P\) be the closed set of points with no neighborhood of constant speed, and \(Q\supset P\) the analogous set for unit speed. Here a speed on a neighborhood refers to every pair in it. We claim
\[
 d(u,v)\le c_b |u-v|\qquad(u\in P,\ v\in Q).                \tag{1.10}
\]
In fact for a fixed segment between distinct dyadic endpoints, choose any test \(W=J(I)+V(I)\) near one endpoint and \(H=h(I')\) near the other, with both test intervals as in (1.8) and within the windows of (1.2). For fixed \(t>0\), the \(W\mu_M\)-mass of the open condition of speed \(>c_b\) on the segment and \(H>t\) tends to zero. To see this, the probabilities of \(H>t/4\) are \(O(\epsilon)\) at every scale of (1.7) by (1.5) and (1.6). Sum (1.2), including the rounding errors, and divide by \(\epsilon\). The result is bounded by
\[
 (\eta+C_\eta O(\epsilon))O(1)+O_\eta((n_0\epsilon)^{-1}).
\]
Let \(\eta\downarrow0\) after taking the limit. This conclusion also holds for any weak limit on \(X\) of the finite weighted measures \(W\mu_M\).

A violation of (1.10) therefore has zero \(\mu\)-measure. Indeed approximate its two points by dyadic endpoints retaining strict speed. The windows can include neighborhoods of the original points. In the first neighborhood some \(J+V\) is positive by the subdivision argument. In the other, any small test interval containing \(v\) in its interior has positive loss. A countable collection of tests and rational thresholds suffices. Again dilation transfers the claim to \(\nu\).

On a component of the complement of \(P\) the common local speed is the speed on the whole component. For positive speed this follows by subdividing a compact subinterval into pieces whose consecutive pairs lie in constant-speed neighborhoods. Additivity propagates along the subdivision. At the newest junction, the product there of the preceding point and next point is zero, whereas the product of the preceding point and the initial point is positive by previous additivity. Apply (1.3) with zero error. The case of zero speed is immediate.

Since we deleted globally constant speeds, any component of speed \(>c_b\) has an endpoint in \(P\). Its speed must equal one by (1.10) applied to that endpoint and interior points if the speed were less than one. It cannot have two finite endpoints by (1.10). Hence there are at most two exterior unit rays. The closed complementary interval, half-line or line has all speeds at most \(c_b\). To see this, for any secant in the complement use the first and last points of \(P\) between the endpoints, if any, and apply (1.10) and the triangle inequality.

If there are two exterior rays separated by \([a,b]\) of length \(\ell\), then for some fixed \(C_3\)
\[
 \ell>0,\qquad h(I)\le C_3\ell/|I|.                        \tag{1.11}
\]
For a full crossing let \(x=a-u,\ y=b+v,\ D_0=d(a,b)\le\ell\). Put \(s=(u+v-D_0-d(x,y))/2\). If positive then \(s\le\min(u,v)\) by the reverse triangle inequality. At base \(a\) the products for successive pairs in the list \(a-s,x,y,b+s\) are at least \(2s,2s,2s-2D_0\), respectively. Thus (1.3) implies \(d(a-s,b+s)\le3D_0\). At the time midpoint of the slow interval both wing distances are at least \(s-\ell/2\). The forbidden triple gives \(s\le3\ell/\delta\), taking \(\delta<1\). Hence the full loss in distance is at most \((2+6/\delta)\ell\). For a partial crossing use the reverse triangle inequality on the unit ray. If \(\ell=0\), all distances have unit speed, excluded on \(U\).

### 1.4. Closing the estimate

Take a smooth nondecreasing cap \(\Phi\) on \([0,1]\) with \(\Phi(u)=\alpha u\) near zero, \(\Phi(u)=1\) in a neighborhood of \([1-c_b,1]\), and \(0<2C_3\alpha<1\). Its ratio to \(u\) is bounded above and below by positive constants. Let
\[
 F_t(z)=\Phi(h[z,z+t]),\qquad
 G=F_2(0)-\tfrac12(F_1(0)+F_1(1)).
\]
Taylor's formula gives \(|G|\le C(J+V)\), using \(I=[0,2]\). By stationarity and telescoping,
\[
 \int G\,d\mu_M=\int F_1(0)\,d(\nu_M-\xi_M)\to H_*>0           \tag{1.12}
\]
on a further subsequence, by (1.6) and comparability. Extract weak limits on all of \(X\) of \(G\mu_M,\ J\mu_M,\ (J+V)\mu_M\). The signed limit has no mass on the deleted constant-speed set, as follows.

* At speeds at most \(c_b\), the cap is constant on the relevant three arguments throughout an open neighborhood.
* At speeds strictly between \(c_b\) and one, use the weighted version of (1.10) proved above, with \(W=J+V\), a fixed long bridge \([0,R]\) with \(\kappa R>2\), and \(H=h[R,R+1]\). The open conditions of fast bridge and \(H>t\) for positive rational \(t\) cover these speeds.
* Near unit speed \(G=\alpha J\). For fixed \(q=2^{-j}\), \(j>0\), apply (1.4) at center \(n\), with \(s=qn\). On the open neighborhood \(2q>2A/n+L/n\) of unit speed, expressed in the scaled distances, this gives
\[
 J([0,2])\le qJ([1-q,1+q])+C_0/n .
\]
The integral over \(\mu_M\) of the first term on the right over all \(X\) is at most \(q\), since the unweighted expectation difference telescopes to \(e(qN)-e(qn_0)\le\epsilon\). The errors sum to \(o(1)\). The open-set inequality for \(J\mu_M\) gives limiting mass at most \(q\) at unit speed. Send \(q\) to zero.

Thus \(\int G\,d\mu=H_*\). Decompose the integral by (1.9), with absolute convergence from (1.8). For the terminal series let \(A_j=\int F_{2^{-j}}(0)\,d\nu\). We have \(A_0\le H_*\) by compact exhaustion and (1.12). Also \(\int h[0,1]\,d\nu\le1\). Translation invariance and subdivision give the same upper bound for the integrated uncapped loss on \([0,2^{-j}]\), so every \(A_j\) is finite. The series contributes
\[
 \sum_{j\ge1}(A_{j-1}-A_j)<H_* .
\]
If \(\nu=0\), strictness follows from \(H_*>0\). Otherwise every shape has an open slow interval containing some rational point. By translation invariance, the time origin lies inside such an interval on a set of positive \(\nu\)-measure. There \(F_{2^{-j}}(0)\) is eventually one. Fatou proves strictness.

We finish by showing \(\int G\,d\mu_\infty\le0\). Entirely slow shapes contribute zero. For shapes with one unit ray the intensity of its endpoint on bounded intervals is finite. Two fixed secants to the left and right of the range have different speeds separated by \(1-c_b\), placing these shapes in a compact subset of \(U\). The endpoint measure is translation invariant and unchanged under halving, hence zero. Endpoints are measurable by testing rational intervals for unit speed.

For two rays restrict \(\mu_\infty\) to \(1\le\ell<2\), writing \(\lambda\) for that restriction. The left endpoint \(a\) has locally finite intensity \(I_0\,da\) by translation invariance. For finiteness split a bounded range of \(a\) into bins of length \(1/4\). In each bin choose one secant in the common slow interval and another in the left unit ray. This again gives a compact subset of \(U\). Scaling decomposes the two-ray integral into
\[
 \sum_{j\in\mathbb Z}(B_{j+1}-B_j),\qquad
 B_j=\int F_{2^j}(0)\,d\lambda.
\]
The sum converges absolutely. Each \(B_j\) is finite since only \(-2\le a\le2^j\) contributes. As \(j\to-\infty\), \(\liminf B_j\ge I_0\) by considering \(-1<a<0\). For \(j\to+\infty\), (1.11) puts all losses in the linear part of the cap and gives \(\limsup B_j\le2C_3\alpha I_0\). This proves the asserted sign.

Together the two contributions are strictly less than \(H_*\), contradicting (1.12) for \(\mu\). The criterion follows.

## 2. Three rotations and latitude twists

Use the round sphere of radius one with area \(d\phi\wedge dt\), where \(t\) is height and \(\phi\) is longitude in radians. Write \(\rho(t)=\sqrt{1-t^2}\). Choose three distinct \(\beta_i\) in \((0,\pi/2)\), indexed modulo three. Put \(a_i=\sin\beta_i,\ b_i=\cos\beta_i\) and
\[
 A_i(x,y,t)=(-b_i x+a_i t,-y,a_i x+b_i t),\qquad
 L_i(\phi,t)=(\phi+K t+\alpha_i,t).
\]
The \(A_i\)'s are isometric involutions of determinant one. The angles \(\alpha_i\) are arbitrary. We allow steps
\[
 f_i=L_i B_i,\qquad B_i\text{ area preserving},\quad
 \|B_i-A_i\|_{C^8}\le M^{-20},\qquad M=10K.                  \tag{2.1}
\]
The maps are smooth. The \(C^8\) norms can be taken in any fixed finite regular atlas. In particular all inverse \(B_i^{-1}\) are \(O(M^{-20})\)-close to \(A_i\). Take \(K\) positive and large.

**Sphere theorem.** Uniformly in (2.1), the area entropy of \(f_2 f_1 f_0\), with area normalized to mass one, is \((3-o(1))\log M\).

We apply §1 to the derivative of the map \((i,z)\mapsto(i+1,f_i z)\), using equal weights on the three phases and normalized area. It suffices to prove the three hypotheses. Indeed all three return maps are smoothly conjugate, and the exponent for a three-step product is three times the one-step exponent. Pesin's entropy formula then gives the conclusion.

Starting at time \(i\), the forward path uses \(f_i,f_{i+1},\ldots\). For the backward path use the states \(B_{i-j}z_{i-j}\) at distance \(j\) into the past. The step to the next such state is
\[
 L_{i-j-1}^{-1}B_{i-j}^{-1}.                                \tag{2.2}
\]
Thus both paths use an almost isometry followed by a twist of magnitude \(K\), with a possible minus sign. The starting changes of coordinates are bounded in \(C^8\). For either path write \(B\) for the intervening almost isometry, and \((\Theta,R)\) for its longitude and height. At the exact rotations
\[
 R(\phi,t)=a_i\rho(t)\cos\phi+b_i t,\qquad
 \frac{R_t}{R_\phi}=
 \frac{A+B'\cos\phi}{\sin\phi},\quad
 A=-\frac{b_i/a_i}{\rho(t)},\quad B'=\frac{t}{1-t^2}.
 \tag{2.3}
\]
Here and below a ratio at a pole is used only by a limiting argument.

In the round metric each step and inverse has norm \(\le M\), since \(\|DL_i\|\le1+K\rho(t)^2\). Its derivatives of orders \(m\le7\) in regular charts are \(O_m(M^m)\), by the ambient rotation formula. Away from the poles in both charts a step has coordinate expression
\[
 (\Theta\pm K R+\text{constant},R).
 \tag{2.4}
\]
Angular charts at points with \(\rho=M^{-o(1)}\) have coordinate and inverse derivatives of each bounded order at most \(M^{o(1)}\), on neighborhoods of radii \(M^{-o(1)}\). These statements follow directly from the formulas for height and longitude. In (2.4) the twist is affine. Its linear part disappears on multiplying the second and higher derivatives on the left by the inverse first derivative. This cancellation will also control distortion of long products.

At any fixed number of successive steps, with probability tending to one, all relevant \(\rho\)'s and \(|R_\phi|\)'s exceed \(M^{-\zeta}\) for fixed \(\zeta>0\), by the uniform area marginals and (2.3). For small \(\zeta\), iteration of a horizontal tangent in (2.4) gives growth at least \((K M^{-\zeta}/2)^n\) in its angular component with height-to-angle ratio \(O(1/K)\) after each step. Indeed the term from \(\Theta\) has size \(O(M^{2\zeta})\) times the input angular component and \(R_t=O(M^\zeta)\). The final metric comparison loses at most \(M^\zeta\). Sending \(\zeta\) to zero proves hypothesis 1.

## 3. Cancellation of two fast segments

We prove (1.1). We give details because the leading profile here is a ratio of two derivatives of a rotation. It differs from the reciprocal cosine in the standard-map argument. We use the method of matching two outward derivative scales and estimating a boundary slope from [OpenAI, §§3–4](https://github.com/openai/math/tree/main/preprints/Positive-Metric-Entropy-for-the-Standard-Map-at-Large-Parameters-September-23-2026).

### 3.1. Coordinates, tangent fields and selected indices

Work on a finite collection of compact central area-coordinate rectangles, each inside a larger chart of the same type. Use coordinates \(s,u\) in one of the two orders, with a sign chosen to keep area \(ds\wedge du\). In these coordinates the two outward paths start at the same point. For (2.2) transport the starting chart by \(B_i\).

If the event in (1.1) holds, there is a unit vector at the middle whose images at both endpoints have norms at most \(M^{-(1-2\delta)n}\). Take the most contracted vector for the product to the past. Its image there has norm at most \(M^{-(1-\delta)n}\), and the full product of length \(2n\) has norm at most \(M^{\delta n}\). Choose the chart order and normalize this vector as
\[
 w_0-q v_0,\qquad v_0=\partial_s,\quad w_0=\partial_u,\qquad |q|\le1 .
\]
Both endpoints still have norm at most \(C M^{-(1-2\delta)n}\) in the two path conventions. Denote the transported vectors on either path by \(v_l,w_l\), and \(b_l^*=w_l-qv_l\). All determinants \(\det(v_l,w_l)=1\) use area.

For a path let \(\tau_l=\log_M\|v_l\|\), \(\upsilon_l=\log_M\|b_l^*\|\), with the round metric. The increments of both have absolute value at most one. The sums of \(1-\Delta\tau_l\) and \(1+\Delta\upsilon_l\) are each at most \(2\delta n+O(1)\), by the endpoint estimate and determinant one. Fix the integer \(m_*=100\). For \(c<1\) near one call \(j\) eligible if
\[
 \begin{split}
 m_*+3\le j\le n-2,\quad&
 \tau_j-\tau_l\ge c(j-l)\quad(0\le l<j),\\
 &\Delta\tau_l\ge c,\quad -\Delta\upsilon_l\ge c
       \quad(j-m_*-1\le l\le j+1).
 \end{split}                                                 \tag{3.1}
\]
Here \(\Delta\tau_l=\tau_{l+1}-\tau_l\). The number of ineligible indices is at most \(C_{m_*}(\delta n+1)/(1-c)\). For the prefix comparison take the rightmost offending index, remove a witnessing interval ending there, and continue to the left. The removed disjoint intervals have total length bounded by the sum of shortfalls divided by \(1-c\). For the other comparisons use the individual one-step losses.

We need many pairs of eligible indices \(j,k\), one on each path, with
\[
 |\tau_j^+-\tau_k^-|\le0.55,\qquad i+j\not\equiv i-k\pmod 3.
 \tag{3.2}
\]
The second condition selects different rotations for the steps *out of* the two selected sites. We detail the matching because of this restriction. Use the forward indices \(j\) in \([0.4n,0.6n]\), and find the first backward index with \(\tau^-_k\ge\tau^+_j\), choosing it or its predecessor according to which is closer. At each eligible forward index the relevant level is a strict record, and any two such levels are separated by at least \(c\) times the difference of their forward indices. The backward first-crossing indices \(k_0(j)\) are nondecreasing on these forward indices and obey \(|k_0(j)-j|\le 4\delta n+O(1)\). A backward index or its predecessor is inspected at most a bounded number of times, since one crossing covers levels in a unit interval. Discard pairs with either inspected backward index ineligible. Choose the nearer of the two. The error is at most \(1/2\).

To ensure the congruence condition, start a block at every eighth forward index and use that index and the next three. Retain blocks with all four forward sites eligible and all backward sites within distance ten of the first crossing for the block eligible. The number of rejected blocks is \(O_{m_*}((\delta n+1)/(1-c))\), by bounded multiplicity. On a retained block use the first rounded backward index and then the next three consecutive backward indices. The change in matching error is at most \(3(1-c)\), so (3.2) holds in size. At least two of the four positions satisfy the congruence condition because the index sum advances by two modulo three. Retain one such pair. Across retained blocks the backward indices increase strictly. Indeed the initial forward levels of two blocks are separated by at least \(8c\). The rounded first backward sites are in increasing order and differ by at least \(8c-1>6\), since one step gains at most one. With \(\delta\) sufficiently small and \(n\) sufficiently large after fixing \(c\), this gives at least \(c_1 n\) ordered pairs with \(c_1>0\) absolute. The number of possible patterns is at most \(4^n\) by choosing subsets of the two lists.

### 3.2. Derivative estimates at one selected scale

In this subsection limits are taken along arbitrary sequences \(M\to\infty,\ c\uparrow1\), uniformly in eligible indices, starting points and lengths. Thus a statement \(M^{o(1)}\) permits losses with exponent tending to zero along every such sequence. The final argument selects one fixed \(c<1\) by contradiction. In an exponent \(o(1)d\) the coefficient of \(d\) tends to zero uniformly, even for unbounded integer \(d\).

At an eligible site \(j\), take longitude and height charts for the sites \(j-m_*,\ldots,j+2\), and ordinary uniformly bounded area charts earlier. The chart choices are valid since the previous step's expansion and \(C(1+K\rho^2)\) force \(\rho\ge M^{-o(1)}\) at every one of these sites. At \(j\) write \(V_j=\partial_s\phi_j,\ L_j=|V_j|\) and set
\[
 C_j=\frac{\partial_u\phi_j}{\partial_s\phi_j}.
\]
By (3.1), the height component of \(v_j\) is at most \(C\|v_{j-1}\|\le M^{-1+o(1)}\|v_j\|\). Consequently \(L_j=M^{o(1)}\|v_j\|\) in the two-sided sense, and the next expansion step in (2.4) requires \(|R_\phi|\ge M^{-o(1)}\). Also \(\|b_j^*\|\le M^{o(1)}/L_j\). In fact the direction of this vector is contracted by the next step by a factor \(M^{-1+o(1)}\), so its unit normalization is within \(M^{-1+o(1)}\) of the kernel of \(dR\), by the height output. This kernel makes sine angle at least \(M^{-o(1)}\) with \(v_j\). Now use their determinant.

The determinant gives the exact slope increment
\[
 C_{j+1}-C_j=\frac{\Theta_t\pm K R_t}{V_j V_{j+1}}.
\]
Moreover \(|C_{j+1}-q|\le M^{-2+o(1)}/L_j^2\) by (3.1) and the bound on \(b_j^*\). Dividing \(V_{j+1}\) by \(V_j\) using (2.4) therefore yields
\[
 q=C_j+V_j^{-2}\left(\frac{A+B'\cos\phi_j}{\sin\phi_j}
                 +O(M^{-1+o(1)})\right).                    \tag{3.3}
\]
The coefficients are those of the corresponding rotation in (2.3), evaluated at the height at site \(j\). In this formula the \(O(M^{-20})\) perturbation costs at most \(M^{-20+o(1)}\) in the angular charts.

We next establish estimates on the whole window \(|h|\le1\) obtained by varying \(s\) to \(s+h/L_j\) at fixed \(u\). Derivatives below denoted by a superscript in parentheses are with respect to \(h\). They need not preserve eligibility. The claims are
\[
 \begin{split}
 \phi_j(h)&=\phi_j(0)+\operatorname{sgn}(V_j(0))h+
                       O_{C^4}(M^{-1+o(1)}),\\
 t_j(h)&=t_j(0)+O_{C^4}(M^{-1+o(1)}),\\
 |V_j(h)|&\ge L_j/2,\qquad
 L_j^2 |C_j^{(4)}(h)|\le M^{-1.6}.                            \tag{3.4}
 \end{split}
\]

Write \(Y_l\) for the variable coordinate pair, \(d_l=j-l\), and \(P_l\) for the derivative matrix of the path step \(F_l\) at \(Y_l\). Products of \(k\) such matrices and their inverses are bounded by \(M^{k+o(1)}\). Only the two endpoint chart changes occur in the bound. The one-step derivatives of order \(a\) cost \(M^{a+o(1)}\), improved to \(M^{1+o(1)}\) for \(1\le d_l\le m_*\) by (2.4).

At the base parameter \(\|Y_l'(0)\|\le M^{-c d_l+o(1)}\) by (3.1). Taylor expansion about the base trajectory and linear propagation give
\[
 |Y_l(h)-Y_l(0)|\le M^{-c d_l+o(1)},\qquad
 |Y_l'(h)|\le M^{-c d_l+o(1)}.                               \tag{3.5}
\]
Here is the induction in detail. Denote by \(M^\epsilon\) a common subpower bound for all fixed chart factors, with \(\epsilon\to0\). Increase this bound to include constants in the linear term. Under bootstrap bounds \(2M^\epsilon M^{-c d_p}\) at earlier sites, the quadratic remainder propagated to \(l\) is bounded by a subpower factor times
\[
 \sum_{d>d_l} M^{d-1-d_l+\omega_2(d)-2cd},\qquad
 \omega_a(d)=
 \begin{cases}1&d\le m_*,\\ a&d>m_*.\end{cases}
\]
This is \(o(M^{-c d_l})\), by geometric summation, with a fixed negative power to absorb the subpower factors. Differentiating once and comparing to the base derivative gives the same bound, using the displacement estimate. All changes at sites before \(j\) are small enough to stay in their charts. At the last step use a real lift of the angle. The input to that step stays in the chart where the height output avoids the poles, independently of the output longitude. This justifies the induction by continuity.

For \(2\le a\le5\), differentiating and propagating by the varied product gives
\[
 |Y_l^{(a)}|\le M^{-ac d_l+o(1)},\qquad
 |Y_j^{(a)}|\le M^{1-ac+o(1)}.
 \tag{3.6}
\]
Indeed the forcing from order \(a\) is estimated by induction on \(a\). The differentiated factors have orders adding to \(a\), and the resulting sum is the preceding geometric sum with \(\omega_a(d)-ac d\) in place of \(\omega_2(d)-2cd\). For \(d>d_l\), the worst exponent relative to \(-ac d_l\) is at most \(a(1-c)\), and for \(d_l=0\) it is \(1-ac\). The height output at the last step gains the missing factor \(K\) compared with the angle for the first derivative. Equations (3.5)–(3.6) give the first three assertions in (3.4), as well as \(C^4\) bounds on \(L_j/V_j(h)\).

We prove the final assertion using the linear boundary problem. For all \(h\) put
\[
 U_l=w_l-C_j v_l,\qquad U_j=(0,1/V_j).
\]
Here \(v_l,w_l\) are the columns of the derivative with respect to the original \(s,u\) at the varied parameter. Thus
\[
 \|U_l\|\le L_j^{-1} M^{d_l+o(1)},\qquad
 \|v_l\|\le L_j M^{-c d_l+o(1)},\qquad \det(v_l,U_l)=1.
 \tag{3.7}
\]
The first bound follows by backward propagation and the second from (3.5). Put \(E_{l,a}=P_l^{-1}P_l^{(a)}\) for \(1\le a\le4\). We have, eventually,
\[
 \|E_{l,a}\|\le M^{-0.94 a d_l}\quad(l<j).
 \tag{3.8}
\]
At the last \(m_*\) sites the affine twist cancels in this expression, so (3.5)–(3.6) and the chain rule give \(M^{-ac d_l+o(1)}\). At earlier sites the bound is \(M^{a+2-ac d_l+o(1)}\), which suffices because \(d_l>100\).

For clarity, the inhomogeneous problem \(Z_{l+1}=P_l(Z_l+e_l)\) with \(Z_0\) horizontal and \(Z_j\) vertical has the following solution. Write \(e_p=\alpha_p v_p+\gamma_p U_p\). Then
\[
 Z_l=-v_l\sum_{p\ge l}\alpha_p+U_l\sum_{p<l}\gamma_p.
\]
Here \(\alpha_p=\det(e_p,U_p)\) and \(\gamma_p=\det(v_p,e_p)\). Thus its kernel \(G_{l,p}\) is bounded by
\[
 \|G_{l,p}\|\le M^{\min(d_l,d_p)-c\max(d_l,d_p)+o(1)}.
 \tag{3.9}
\]
Apply this formula to \(Z_l=U_l^{(a)}\) with
\(e_l=\sum_{r=1}^a\binom ar E_{l,r} U_l^{(a-r)}\).
The endpoint conditions follow by differentiating the fixed initial transverse component and fixed zero terminal angle component. At the initial end \(Z_0=-C_j^{(a)}v_0\), so for the outermost kernel one uses \(\|U_p\|\) as the coefficient on \(e_p\).

Iterating to order four, each summand in \(L_j^2 |C_j^{(4)}|\) is bounded by a fixed factor times \(M\) to the exponent
\[
 d_1+d_s+\sum_{i<s}\{\min(d_i,d_{i+1})-c\max(d_i,d_{i+1})\}
       -0.94\sum_i r_i d_i+o(1).
\]
Here the positive orders \(r_i\) sum to four and all depths \(d_i\ge1\) are summed independently. The total variation of the depths is at least \(d_1+d_s-2\min d_i\). The sum of adjacent maxima is at most \(2\sum_i r_i d_i\). Hence the exponent is at most \(-(0.44-2(1-c))\sum_i r_i d_i+o(1)\). Geometric summation proves (3.4).

### 3.3. Comparing the two angular profiles

Fix one eligible pair satisfying (3.2) and one successful base point. A point in its window is called successful if the same two sites satisfy (3.1)–(3.2) there for some common \(q\), allowed to change with the point. Set \(L=\max(L_j^+,L_k^-)\) at the base point. We use the common parameter \(h\in[-1,1]\) varying \(s\) by \(h/L\). Label the faster site first. The ratio \(\lambda\) of the smaller to the larger angular derivative magnitude at the base satisfies \(M^{-0.6}\le\lambda\le1\) by (3.2). The two base affine phases are
\[
 x=x_0\pm h,\qquad y=y_0\pm\lambda h,
\]
with independent signs. For either rotation and its base height define
\[
 G_m(z)= (A_m+B_m'\cos z)/\sin z
\]
as in (2.3), \(m=1,2\). The coefficients are subpower bounded and \(|A_m|\) is bounded below.

**Local assertion.** Along \(M\to\infty,\ c\uparrow1\), every Hausdorff limit of the closures of successful sets in this window has length zero.

Suppose such a limit \(E\) has positive length. Passing to subsequences fix signs and rotation indices and assume all phases modulo \(2\pi\), heights and \(\lambda\) converge. At every successful point the sines of the two actual selected phases have magnitude at least \(M^{-o(1)}\), by (2.3) and the output expansion. The same holds for their affine phases by (3.4). Subtract (3.3) on the two paths and multiply by \(L^2\). By the last bound in (3.4), the two \(C\) terms together are a polynomial of degree at most three in \(h\) up to \(O(M^{-1.6})\). The slow path gains a factor \(\lambda^4\) on four differentiations and costs \(\lambda^{-2}\) in normalization. The error terms in (3.3) have additional structure for a very slow second path, as made explicit below.

If \(\lambda\ge M^{-1/4}\), estimates (3.3)–(3.4) immediately give on the successful set
\[
 G_1(x)-\lambda^{-2}G_2(y)=P(h)+O(M^{-1/2+o(1)}),
 \quad \deg P\le3.                                         \tag{3.10}
\]
All derivatives of the elementary ratios used in replacing the phases, heights and the normalized \(V\)'s by the base data cost at most subpower factors there.

If \(\lambda<M^{-1/4}\), do not approximate the slow slope increment by a profile. Use instead the exact increment \(C_{k+1}-C_k\) in the proof of (3.3), with \(k\) here denoting the slow site. The resulting normalized remainder from \(C_{k+1}-q\) is \(O(\lambda^{-2}M^{-2+o(1)})=o(1)\). In the slow site's own variable \(h'=\lambda h\), the normalized exact increment is
\[
 L_k^2(C_{k+1}-C_k)=
 \left(\frac{L_k}{V_k}\right)^2
 \frac{R_t\pm\Theta_t/K}
 {R_\phi\pm\Theta_\phi/K+
       (R_t\pm\Theta_t/K)\,\partial_s t_k/V_k}.
\]
On \(|h'|\le\lambda\) the denominator is bounded below in magnitude by \(M^{-o(1)}\) because it is so at the base and all changes are \(O(\lambda M^{o(1)})\). This uses (3.4)–(3.6) and the fact that the output of \(B\) stays off the poles on this short interval. The full expression has four derivatives in \(h'\) bounded by \(M^{o(1)}\). After multiplication by \(\lambda^{-2}\), its cubic Taylor error in \(h\) is \(O(\lambda^2 M^{o(1)})=o(1)\). Hence \(G_1(x)=P(h)+o(1)\) on the successful set. Divide by \(\max(|A_1|,|B_1'|)\), which is bounded below, and pass to a limit. Evaluating at four distinct points of \(E\) off the limiting poles using approximating successful points bounds all coefficients of the normalized polynomial by the Vandermonde formula. The limit identity holds on \(E\) off the poles. Clearing the denominator then gives a real-analytic identity. A nonzero combination of cosecant and cotangent has a pole at some integer multiple of \(\pi\), so it cannot be a polynomial.

We now address (3.10) in all remaining cases.

**Small limiting slope.** Suppose \(\lambda\to0\). Multiply (3.10) by \(\sin x\sin y\) and divide by
\[
 D_*=\max(|A_1|,|B_1'|)\|\sin y\|_{C^0[-1,1]}.
\]
This is at least \(M^{-o(1)}\) by success at the base. The resulting expression has the form \(f_0+f_c\cos x+f_s\sin x=o(1)\). The first two coefficients are \(A_1\sin y/D_*,B_1'\sin y/D_*\) with maximum supremum norm one. Each of the three functions solves
\[
 \partial_h^4(\partial_h^2+\lambda^2)^4 f=0
\]
since it is a combination of constants, small-frequency sines or cosines and polynomial multiples of those functions of degree at most three. Divide all three by the largest of their supremum norms. A subsequence converges uniformly to polynomials of degree at most eleven with at least one nonzero. Indeed solutions of the monic constant-coefficient equation with bounded initial jets are precompact by the matrix exponential formula. Unbounded initial jets after normalization would, on dividing by their norms, give a zero limit function with nonzero initial jet. The limiting identity on \(E\) is impossible since \(1,\cos x,\sin x\) are linearly independent over polynomials. This follows for example by testing the entire identity along both imaginary ends of the complex plane.

**Nonzero limiting slope with bounded coefficients.** Write \(\lambda_0>0\) for the limit. As above, evaluate off the finite pole sets and pass to a meromorphic identity with a polynomial difference. Each ratio is bounded at imaginary infinity, hence the polynomial is constant. Each ratio with \(A_m\ne0\) has least positive real period \(2\pi\). A period must move a real pole to a real pole and hence be an integer multiple of \(\pi\). Translation by \(\pi\) changes the nonzero cosecant term. Thus \(\lambda_0=1\). Alignment of at least one pole forces \(y=\pm x+n\pi\) in the limit, and the difference is odd in \(x\). Both coefficient magnitudes must agree. The function \(|t|/(1-t^2)\) strictly increases with \(|t|\), so the absolute heights agree. Then \(b_i/a_i\) must agree for the two rotations, excluded by (3.2).

**Unbounded coefficients.** Write \(B_m'\) as \(D_m\) here. The only way coefficients diverge is that a height tends to a pole, with
\[
 |D_m|\to\infty,\qquad A_m/\sqrt{|D_m|}\to-b_i/a_i .
\]
Divide by the larger \(|D_m|\). A limiting polynomial difference between cotangents forces both cotangent terms to be present. By the same period and pole argument, \(\lambda_0=1\) and the limiting phases agree up to sign and integer multiples of \(\pi\). Choose lifts so
\[
 y=\sigma(x+p(h))+n\pi,\qquad \sigma=\pm1,\quad
 p(h)=p_0+p_1 h\longrightarrow0.
\]
Then \(\sigma D_2/D_1\to1\). Set
\[
 R_*=\max\{\sqrt{|D_1|},\ |D_1-\sigma\lambda^{-2}D_2|,\
                      |D_1|(|p_0|+|p_1|)\}.
\]
Off the limiting poles, (3.10) divided by \(R_*\) is a polynomial up to \(o(1)\) and equals, up to the same error,
\[
 \frac{(D_1-\sigma\lambda^{-2}D_2)\cot x+
 (A_1-\sigma(-1)^n\lambda^{-2} A_2)\csc x+
 \sigma\lambda^{-2}D_2 p(h)\csc^2 x}{R_*}.
\]
Taylor's formula justifies this on every compact interval avoiding the limiting poles. After passage to a subsequence the three coefficients, counting the affine polynomial as one, are not all zero. This follows directly from the maximum unless its first entry controls the normalization. In that case distinct positive \(b_i/a_i\) give a nonzero normalized cosecant coefficient. A polynomial identity is impossible. At every multiple of \(\pi\) the double pole forces the affine coefficient to vanish there. The remaining simple poles force both constants to vanish. This proves the local assertion.

### 3.4. Summing over scales

For any prescribed \(\eta_0>0\) we can fix \(c<1\), sufficiently close to one, a width \(\eta'>0\), and a threshold \(M_0\) such that the \(\eta'\)-neighborhood of every successful set has length at most \(\eta_0\) whenever \(M\ge M_0\). Otherwise take \(c\uparrow1,\ M\to\infty,\ \eta'\downarrow0\) and a convergent subsequence of compact closures. Their limit must have length at least \(\eta_0\). This is the negation of the local assertion. We may insist on any fixed lower bound sufficiently close to one for \(c\).

Choose \(\delta\) and the minimum \(n\) so the matching conclusion holds for this \(c\). Fix the central chart, the transverse coordinate \(u\), and one increasing pattern of \(r=\lceil c_1 n\rceil\) pairs, reducing \(c_1\) if necessary. Let \(E_0\) be the possible \(s\)'s with all these pairs and a common normalized \(q\). The defining inequalities are closed and \(|q|\le1\), so this is measurable. For each \(s\in E_0\) write \(s_m=1/L_m\) for the inverse of the larger angular derivative at pair \(m\). Each is positive and bounded below for fixed \(M,n\). Moreover \(s_{m+1}\le M^{-0.9}s_m\). Indeed the later eligibility gives round growth by at least \(M^c\), and at a selected time the longitude derivative magnitude is comparable to the round norm up to \(C M^{(1-c)/2}\), by the preceding expansion and \(\rho^2\ge C^{-1}M^{c-1}\). The same observations give \(s_1\le M^{-0.9}\). All windows thus lie in the chart extensions.

At level \(m\) form the union of intervals of radii \(s_m/10\) centered at \(E_0\). Select pairwise disjoint ones successively with radius at least half the remaining supremum, discarding those they meet. This finishes in finitely many steps by the positive lower bound on radii. All centers discarded at a selected interval of scale \(s_m=s_*\) lie within \(3s_*/10\) of its center. Their next-level intervals (including that of the selected center) are inside the local successful neighborhood after rescaling by \(s_*\), by the uniform shrinking and \(M^{-0.9}/5<\eta'\). Their total union length is at most \(\eta_0 s_*\). Thus each new level has length at most \(5\eta_0\) times the preceding one. We obtain a bound \(C(5\eta_0)^{r-1}\) for \(|E_0|\). Choose \(\eta_0\) initially so small that \(4(5\eta_0)^{c_1}<1\). Summing over patterns, integrating in \(u\), and summing over the finitely many charts and phases proves (1.1), enlarging its constant for small \(n\).

## 4. Comparing the ends of a fast segment

We prove (1.2). The method of using level curves of distant coordinates comes from [OpenAI, §5](https://github.com/openai/math/tree/main/preprints/Positive-Metric-Entropy-for-the-Standard-Map-at-Large-Parameters-September-23-2026). The level curves here may be tangent. We handle this using the first weight and the freedom to choose the middle time.

### 4.1. Curves with small endpoint variation

Consider either outward path of §2 with starting state \(z\), and \(N>200\). Suppose
\[
 \|D(z\mapsto z_l)\|\ge \tfrac14 M^{c l},\qquad 1\le l\le N.       \tag{4.1}
\]
Choose \(c<1\) sufficiently near one. Write \((\psi,p)\) for the angular and height coordinates after the first almost isometry but before the first twist. We take \(\rho(p)\ge M^{-(1-c)}\). There is an arc through the state, graphed as \(p=p(\psi)\) on angular distances at most \(1/4\), with the following properties.

* The graph has slope at most \(2/K\). On the arc the endpoint varies in round distance by at most \(C M^{-0.8N}\).
* It is a regular level of one coordinate \(Q\) of the endpoint in a chart from a fixed finite atlas. Along it \(Q_p\) is nonzero with absolute ratios between \(1/2\) and \(2\). The choice can be made by a closed rule allowing ties, and arcs depend continuously on the starting point for each eligible chart and row.

Here \(Q\) means the endpoint coordinate as a function of the initial variables. We prove the claims uniformly. As in §3.2 it suffices to consider arbitrary sequences with \(M\to\infty,\ c\uparrow1\). Indeed failure of a common threshold for \(c\) near one and \(M\) large would supply a sequence contradicting the estimates below.

Use \(Y_0=(\psi,p)\) as input and angular charts at times \(1,\ldots,m_*+1\). These work since (4.1) and the norm bound \(C(1+K\rho_l^2)\) at the last step of each such prefix give \(\rho_l\ge M^{-o(1)}\). Use regular area charts thereafter, with a fixed margin in the chart covering the endpoint. Write \(P_l\) for the coordinate derivative of the step at time \(l\), with \(P_0\) the affine shear. Let \(D_l=\|P_{l-1}\cdots P_0\|\), so \(M^{cl-o(1)}\le D_l\le M^{l+o(1)}\). All coordinate products are in area coordinates.

For the most contracted input lines of successive products the sine of their angle is bounded by
\[
 \frac{\|P_l^{-1}\|}{D_lD_{l+1}}\le M^{1-c(2l+1)+o(1)}.
\]
Indeed a unit vector contracted maximally through \(l+1\) has image of norm at most \(\|P_l^{-1}\|/D_{l+1}\) through \(l\). Summing the angles from \(l\) on controls the difference from the final most contracted input line. A unit vector on that final line therefore has prefix norms at most
\(M^{-cl+o(1)}+M^{l+1-c(2l+1)+o(1)}\).
In particular it is almost horizontal at input, by the first shear. Choose the row \(Q\) with largest norm at the endpoint product. This gives \(|Q_p|\ge D_N/3\) since the largest row has norm at least \(D_N/\sqrt2\) and projects to at most \(1/D_N\) on the most contracted line.

Let \(U_0=(1,-Q_\psi/Q_p)\), \(v_0=(0,1)\), and transport them forward. The line of \(U_0\) differs from the final most contracted line by \(O(D_N^{-2})\) and \(\|U_0\|\le2\). Consequently, eventually,
\[
 |U_l|\le M^{-0.95l}\ (l\ge1),\qquad
 |v_l|\le M^{l+o(1)},\qquad \det(U_l,v_l)=1.
 \tag{4.2}
\]
Indeed the extra error in each prefix is \(O(M^{l+o(1)}D_N^{-2})\). The linear boundary problem with zero initial angle variation and zero terminal \(Q\)-variation has a Green kernel as in (3.9) with roles exchanged, now bounded by
\[
 C M^{\min(l,j)-0.95\max(l,j)+o(1)}
\]
for a source inserted at \(j\) before multiplication by \(P_j\).

For an initial angle change \(r\), \(|r|\le1/4\), solve for the trajectory changes \(Z_l\). The linear contribution is \(r U_l\). At each time \(j=1,\ldots,N-1\) insert the source
\[
 e_j=P_j^{-1}\bigl(F_j(Y_j+Z_j)-F_j(Y_j)-P_j Z_j\bigr).
\]
The first step has no source. For \(j\le m_*\) the quadratic bound on \(e_j\) costs \(M^{o(1)}\) by affine cancellation in (2.4), and for \(j>m_*\) it costs at most \(M^{3+o(1)}\). The same factors bound the first derivative in \(Z_j\) times \(1/|Z_j|\). These estimates hold in a fixed ball of radius two in the norm \(\max_l M^{0.8 l}|Z_l|\). The small changes at \(j\ge1\) and the chart margins permit the Taylor bounds. For example at \(j=1\) the angle output can be lifted freely and the height depends only on the bounded almost isometry. At later sites the full change is already small using the crude derivative bound. At the first step we use the affine shear on the lifted plane throughout the fixed-point calculation.

After applying the Green kernel, the factor in the weighted bound for each quadratic term (and the Lipschitz estimate) apart from its quadratic constant is at most
\[
 C M^{\min(l,j)-0.95\max(l,j)+0.8l-1.6j+o(1)}
 \le C M^{-0.75 j+o(1)} .
\]
The sum tends to zero uniformly in \(N\), even including the cost at \(j>100\). Hence the linear contribution plus the Green kernel applied to the sources is a contraction on this ball. Its solution depends smoothly on \(r\), with \(|\partial_r Z_l|\le C M^{-0.8l}\). The first shear gives \(p(r)-p(0)=O(K^{-1})\) and \(|p'(r)|\le2/K\), so the solution lies in the actual input chart. The endpoint coordinate is fixed as desired. Invertibility of the linearized fixed-point equation shows \(Q_p\ne0\) along the graph. Otherwise a nonzero tangent solution with both homogeneous boundary conditions would lie in its kernel.

For distortion, along the graph transport \(U_0=(1,p'(r))\) and \(v_0=(0,1)\) using the varied derivatives \(P_j\). Then \(U_l=\partial_r Z_l\), and \(v_l\) still satisfies its crude bound in (4.2). The row \(Q\) kills \(U_N\), and \(\det(U_N,v_N)=1\). Differentiating the final variation \(v_N\) and pulling back each term by area preservation gives
\[
 \frac{d}{dr}\log|Q_p|=
 \sum_{j=1}^{N-1}\det\bigl(U_j,P_j^{-1}D^2 F_j(U_j,v_j)\bigr).
\]
Each term is bounded by \(CM^{-0.6j+o(1)}\), with an extra \(M^3\) permitted for \(j>100\). This sums to \(o(1)\), proving the ratios. Choose endpoints from compact subsets of the regular charts covering the sphere, and rows by the non-strict largest-row condition. The fixed-point argument and implicit continuation give continuous dependence for each such choice. Intermediate chart choices do not affect the arc by local uniqueness of the regular level continued from its starting point.

### 4.2. Choice of middle time and transport of the tests

For the event \(d(a,b)\ge c_b n,\ n=b-a\), transport a unit vector realizing that norm. The log-base-\(M\) increments of its norms are at most one. The total shortfall is at most \((1-c_b)n\). The same disjoint-interval count used in (3.1), in both time orders, shows that all but \(O((1-c_b)n/(1-c))\) middle indices have every forward and every backward subproduct from there to either end satisfying the lower bound \(M^{cl}\) at length \(l\). For backward products use equality of forward and inverse norms. Thus (4.1) applies in the forward and in the changed backward conventions, the latter with the factor \(1/4\) allowed for \(B_i\).

At middle state \(z_i\) the backward graph uses the ordinary longitude and height of \(z_i\) as \((\psi,p)\), and the forward graph uses those of \(B_i z_i\). The two input heights are therefore \(t_i,t_{i+1}\), respectively. Select the height belonging to the graph carrying \(W\), with \(W\) at either end. We may impose \(\rho\ge\rho_0>0\) for this height at a fixed positive proportion of indices in the middle third. Two consecutive heights cannot both have \(\rho<\rho_0\) for sufficiently small fixed \(\rho_0\). This follows from the fact that \(A_i\) sends each pole to a latitude bounded away from both poles. Choose \(c_b<1\) sufficiently close to one so that the prefix exclusions remove less than \(n/20\) indices. Averaging over the usable middle indices now costs only a constant.

At any fixed usable middle index the graph for an end makes the corresponding observation vary by at most \(\Delta_n=M^{-\sigma n}\), with some fixed \(\kappa,\sigma>0\). Indeed the endpoint is within \(CM^{-0.8(n/3-1)}\) along the graph, including the bounded coordinate change for the backward endpoint. Each map and its inverse is \(M\)-Lipschitz. The derivative can be represented on \(\mathbb R^3\) by sending the normal unit vector to the image normal and acting by the tangent derivative on its orthogonal complement. The resulting products have exactly the tangent product norms, since these are at least one. These matrix fields have Lipschitz bounds \(CM^2\). A telescoping expansion of each product in the window therefore costs at most \(C n M^{3\kappa n+O(1)}\) times the endpoint displacement. Logs have the same error bound up to a constant. Choose \(3\kappa+\sigma<0.8/3\), and use the fixed observation bounds. This proof applies to every point of each graph, whether eligible there or not.

### 4.3. Comparing areas even in the presence of tangencies

Fix a phase and the end assignments. Write \((\phi,t)\) for the coordinates of the \(W\)-graph, \((\psi,p)\) for those of the \(H\)-graph. Their transition map is \(B_i\) or \(B_i^{-1}\), so
\[
 p=a_i\rho(t)\cos\phi+b_i t+O_{C^1}(M^{-20})
 \quad\text{on }\rho(t)\ge\rho_0/2.
 \tag{4.3}
\]
Take \(M\) large for the fixed \(\rho_0\). The following area comparison will be used separately for each endpoint chart and row, of which there are a bounded number.

In a small coordinate box every eligible \(W\)-graph through that box crosses a common longitude interval of fixed positive length with room to spare. It is determined there by its intercept \(u\) on one fixed meridian. Distinct intercepts give disjoint graphs: intersection gives the same value of the distant coordinate, and implicit uniqueness propagates agreement over the common interval. Writing the graphs as \(t=T(u,\phi)\), implicit differentiation gives \(1/2\le |T_u|\le2\) by the distortion bound. Thus integral estimates in graph coordinates and area coordinates differ by bounded factors. All statements also apply to the \(H\)-graphs in their own coordinates where their height is away from poles.

For precision, compact eligibility conditions give compact sets of intercepts. Each regular arc has a smooth extension in its intercept near the compact interval used. To obtain it continue the same endpoint-coordinate equation, with level value determined at the intercept, in finitely many overlapping implicit-function charts. All nearby eligible arcs agree with that continuation, by the same uniqueness. An endpoint chart has a fixed margin and the graph endpoints vary by \(o(1)\). Hence on restricted sets these area substitutions are restrictions of local smooth changes of variables. One may disjointly partition by a countable cover of such neighborhoods and apply ordinary change of variables, using the injectivity just proved. We can enlarge strict eligibility inequalities in the construction to non-strict ones for the upper bounds.

First cover the \(W\)-region by finitely many fixed boxes using \(\rho(t)\ge\rho_0\). On each eligible \(W\)-arc the longitudes with \(|\sin\phi|\le\tau\) have length \(O(\tau)\), \(0<\tau<1/10\). Since \(W\) varies by at most \(\Delta_n\), its integral over these longitudes is bounded by \(C\tau\) times its integral over the full common interval plus \(C\tau\Delta_n\). Integrating in intercepts bounds this whole contribution by
\[
 C\tau(\mathbb E W+\Delta_n)
\]
with \(C\) independent of \(\tau\). A conditional phase integral is bounded by three times the full expectation for nonnegative functions.

For the remainder, \(|p_\phi|\ge c_0\tau\) by (4.3), with \(c_0>0\) fixed. This keeps \(\rho(p)\) bounded below in terms of \(\tau\) since \(|dp|\le C\rho(p)\) intrinsically. Use finitely many smaller boxes depending on \(\tau\), with slightly enlarged boxes on which \(p_\phi\) has constant sign and magnitude bounded below. Both angular charts are regular there. Each \(H\)-arc in its chart crosses a common longitude interval. The set of its intercepts \(v\) for arcs carrying \(H\ge t_*\), where \(t_*>0\) is the test threshold, has length bounded by \(C_\tau\Pr(H>t_*/2)\). In fact the entire arc on the common interval satisfies the lower threshold for large \(n\); integrate area and use the distortion bound.

Fix a \(W\)-arc. As its points move along longitude, the eligible \(H\)-intercept map on the box has derivative bounded away from zero in absolute value. Indeed write the \(H\)-arcs as \(p=P(v,\psi)\). On the \(W\)-arc,
\[
 P_v\,v'=p_\phi+p_t T_\phi-P_\psi(\psi_\phi+\psi_t T_\phi).
\]
The slopes \(T_\phi,P_\psi\) are \(O(1/K)\) and \(|P_v|\le2\). Each fixed \(H\)-arc meets the \(W\)-arc at most once in the box since the derivative on the right has fixed sign for fixed \(v\). Here the boxes can be chosen with a margin so the whole intervening \(W\)-subarc lies in the enlarged box and the common longitude interval of the \(H\)-arcs covers all its \(\psi\)'s. It follows that the length of eligible longitudes carrying \(H>t_*\) on the \(W\)-arc is at most \(C_\tau\Pr(H>t_*/2)\). Use the same restricted change of variables as before. Integrating \(W\) with its variation bound along the arcs, then integrating over \(W\)-intercepts, gives
\[
 C_\tau\Pr(H>t_*/2)(\mathbb E W+\Delta_n).
\]
Finally sum the bounded chart choices and average the usable middle times. Choose \(\tau\) sufficiently small for the prescribed \(\eta\). This proves (1.2), and hence the sphere theorem.

## 5. From the sphere to a disk

### 5.1. Arranging a nonresonant elliptic point

Take three distinct positive \(\beta_i\) sufficiently close to \(\pi/3\). Fix \(K\) so large that the sphere theorem ensures the integrated exponent is \(>2\log M\) for every allowed three-step return in (2.1). Initially take \(B_i=A_i\). At a point of colatitude \(u\in(0,\pi)\) on the zero-longitude meridian the rotation \(A_i\) sends \(u\) to \(\beta_i-u\) when this is positive. The three equations
\[
 u_{i+1}=\beta_i-u_i
\]
have a cyclic solution with \(u_0=(\beta_2-\beta_1+\beta_0)/2\), all close to \(\pi/6\).

Prescribe instead the three longitudes \(\theta,0,0\). Solve for the three heights so their images under the successive rotations are the next heights. This is possible smoothly near \(\theta=0\), since the return derivative on heights is \(-1\) there. The heights have zero first derivative in \(\theta\) by (2.3). Set each \(\alpha_i\) so the twist takes the rotation output to the prescribed next longitude. We now have an exact three-step closed orbit.

At \(\theta=0\), writing \(\rho_i=\sin u_i\), the one-step derivative matrices in angle and height are
\[
 \begin{pmatrix}-\rho_i/\rho_{i+1}&-K\rho_{i+1}/\rho_i\\
           0&-\rho_{i+1}/\rho_i\end{pmatrix}.
\]
Their product has trace \(-2\). Only the first step contributes to its derivative with respect to \(\theta\). At that step
\[
 R_\phi'=-a_0\rho_0,\qquad R_t'=0,\qquad
 \Theta_\phi'=0,\qquad \Theta_t'=O(1).
\]
The last two facts use reflection about the meridian, taking the longitude lift vanishing there. The product of the last two matrices has positive diagonal and strictly positive upper right entry. Differentiating the trace therefore gives
\[
 -a_0\rho_0\bigl(K(Df_2 Df_1)_{11}+(Df_2 Df_1)_{12}\bigr)<0 .
\]
A small negative \(\theta\) gives an elliptic fixed point of the return \(F=f_2 f_1 f_0\), and we can choose its angle to be an irrational multiple of \(2\pi\).

Every sufficiently small area-preserving \(C^8\) perturbation \(F'\) of this return still satisfies the uniform entropy lower bound and the derivative bound \(\|DF'\|\le M^3\). Keep the first two steps unchanged and replace \(B_2\) by \(L_2^{-1} F'(f_1 f_0)^{-1}\). With \(K\) now fixed this is continuous in \(C^8\) and the original \(B_2\) is the center of the allowed ball.

### 5.2. A persistent circle

Use local area coordinates at the elliptic point. By the finite Birkhoff normal form, in such coordinates the return agrees through degree twelve with an integrable rotation
\[
 J(z)=e^{i\omega(|z|^2)}z
\]
for a real polynomial \(\omega\). We may make the coefficient \(\omega'(0)\) nonzero by an arbitrarily small smooth area-preserving perturbation. Indeed in these same coordinates compose with a rotation by \(\epsilon |z|^2\) near zero, using a smooth cutoff in the squared radius for a compactly supported map. This preserves the stated order of agreement.

We can arrange equality with \(J\) on a small disk by a further arbitrarily small \(C^8\) area-preserving perturbation. Here are details of the cutoff used here and below. For a planar area-preserving map \(h\) close to the identity, write a pair \((z,h(z))\) by its midpoint \(m\) and difference \(\Delta=h(z)-z\). The midpoint map is a local diffeomorphism, injective on convex boxes where the derivative is sufficiently close to the identity. The one-form \(\Omega(\Delta,dm)\) is closed since its differential pulls back to \(h^*\Omega-\Omega\), where \(\Omega\) is the constant area form. On disks take a primitive, multiply it by a prescribed cutoff supported inside the midpoint domain, and recover the new difference by the same formula from its differential. Smallness in \(C^1\) of the new difference makes both \(m\mapsto m\pm\Delta/2\) diffeomorphisms after extension by zero, and the resulting map preserves area. Apply this to \(J^{-1}F\). Its difference vanishes to order at least thirteen, so on a ball of radius \(r\) the primitive vanishing at zero and its derivatives of order \(j\le9\) are \(O(r^{14-j})\). A cutoff on scale \(r\) retains these bounds. Compose \(F\) on the right with the inverse of the localized map that agrees with \(J^{-1}F\) near zero. This costs \(O(r^5)\) in \(C^8\) and makes the return exactly \(J\) on a smaller disk.

Denote the resulting sphere map by \(F_*\). All perturbations above are chosen inside the \(C^8\) neighborhood with room to spare. Choose a closed annulus of small positive radii inside the integrable disk, its outer disk having normalized area \(<1/4\). In angle and action coordinates the return has strictly monotone twist there. The local invariant curve theorem of Moser, applied to one fixed interior Diophantine rotation number, gives an essential invariant circle inside this annulus for every sufficiently smooth sufficiently small area-preserving perturbation on the sphere. We use the standard smooth version for an intersection-preserving twist map, see [Moser, *Selected Chapters in the Calculus of Variations*, Theorem 3.1.6](https://abel.math.harvard.edu/~knill/books/MoserCalcVar.pdf#page=98). Use the inverse if the twist has negative sign. The intersection condition holds for curves in this annulus because the disk they bound on the small side has the same area as its image. Disjoint curves of this type would strictly nest their disks for maps close enough to the twist. Equivalently one may cut off the perturbation on a slightly larger annulus before using the compact-annulus theorem. Its local flux vanishes since the perturbation extends over the inner disk. For the maps used below only existence of the invariant circle in this fixed annulus is needed.

Its complementary closed disk on the large side is invariant because the sides have different areas. The small side contributes at most \(\tfrac14\,3\log M\) to the integral of the top exponent by the derivative bound. Hence on the large side that exponent is positive on a set of positive area, uniformly in the sense of a positive lower bound on the integral there.

### 5.3. Localization and universality

Remove the elliptic point \(p_*\) from the sphere and identify the complement by an equal-area chart with a round open planar disk. For example, after rotating \(p_*\) to the north pole use radius \(\sqrt{2(1+t)}\) and angle \(-\phi\), smooth at the south pole. Take a closed concentric disk \(D\) so large that its omitted cap lies strictly inside the inner boundary of the chosen annulus. The restriction of \(F_*\) gives an area-preserving embedding of \(D\) into the plane since it fixes \(p_*\). Conjugate by a constant dilation to get a unit disk embedding.

For a nearby smooth area-preserving embedding undo the dilation and write it as \(F_* h\) on \(D\). The image stays in the chart and \(h\) is close to the identity. Choose two nested smaller concentric disks inside \(D\), both still containing the whole large side of every circle in the annulus and the annulus itself in their interiors. By the fixed-scale midpoint cutoff above extend \(h\) from the larger of these two disks to a small global area-preserving perturbation of the identity supported inside \(D\). The midpoint domain contains any fixed compactly contained smaller disk once the perturbation is small enough. The extension is small in every required finite norm. Thus the corresponding sphere map satisfies the preceding entropy and invariant-circle conclusions. Its invariant large disk lies inside the smaller chosen disk and its iterates there are exactly those of the given embedding. This proves the robust disk assertion with a fixed margin inside the unit disk.

Finally [Gelfreich and Turaev, Theorem 1](https://www.ma.imperial.ac.uk/~dturaev/mypapers/rcd10.pdf#page=2) give generic universality among smooth area-preserving surface maps having an elliptic periodic point. See also [Berger and Turaev, Theorem C and the definition preceding it](https://arxiv.org/pdf/2507.11375#page=2). In particular some finite iterate in smooth conformally area-preserving coordinates approximates the disk embedding above as closely as desired. On the invariant compact set given by the disk condition, all forward iterates of this return stay in the coordinate disk. The coordinate change and its inverse have bounded derivatives there and preserve positive area up to a constant factor. Thus the original surface map has a positive top exponent on a set of positive area, dividing the return exponent by the return time. Its area entropy is positive by Pesin's formula.

The condition persists on a smooth open neighborhood of each such realization. In the definition of Gelfreich and Turaev the return chart is defined on an open neighborhood containing both the closed disk and its return image. With this chart and the iterate fixed, sufficiently close surface maps still give embeddings in the same open disk condition by compactness. Consequently positive entropy contains an open dense subset in the elliptic class, and hence also in its open subclass in PC-008378.

