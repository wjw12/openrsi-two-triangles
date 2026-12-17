# Beyond the rate for continuous Gaussian spin fields

## Statement

Use the six-site problem in problem.md. In this note only, let $B$ be standard six-dimensional Brownian motion, $f=\sqrt U B$, and apply the diagonal field cumulatively. For any continuous f starting at zero let $D_\pm=\operatorname{diag}(e^{\pm f_i})$, $X_\pm=D_\pm Y_\pm$, $Y_\pm'=-D_\pm^{-1}KD_\pm Y_\pm$, $Y_\pm(0)=1$. Set
$$
W(f)=c_2(X_+(3))c_4(X_-(3)),\quad
\mathcal L(U)=\log\frac{\mathbb E|W(f)|}{\mathbb E W(f)} .
$$
This is the Gaussian spin decomposition with both fixed counts projected before the modulus. Averaging the finite Fock-space Stratonovich evolution adds the drift $U\sum_i(n_{i+}-n_{i-})^2/2$, yielding the onsite Hubbard generator up to a constant.

**Claim.** There exist a positive constant A, rational $p$ and nonnegative integer $m$ such that
$$
\mathcal L(U)\sim A U^p(\log(1/U))^m e^{-I_G/U}\qquad(U\downarrow0).
$$
No nondegeneracy of the time-translation orbit, uniqueness, or single-sector crossing hypothesis is required. The exponents are characterized by finite-dimensional analytic sublevel integrals below. Their values for this cluster are unknown. The result excludes oscillations of the leading normalized factor. It does not justify fitting a constant prefactor to data at moderate U. It concerns neither a fixed time grid nor Poisson jumps.

The proof combines finite-sector sign arguments from our earlier work with a reduction of the nonsmooth integral to finite-dimensional analytic data. The distinction between a single zero and two tangent zero surfaces is important.

## 1. Nearest zeros

Use the continuous-path space E with supremum norm and its Cameron–Martin space H of absolutely continuous paths of squared norm $\int|f'|^2$. The trace factors are real analytic on E by the diagonal gauge and locally normally convergent ordered series. Complementing the second spin replaces its trace up to a strictly positive factor by the two-particle trace with kinetic generator $+K$ and the same positive field coupling as the first. This follows from $c_4(X)=\det X\,c_2(X^{-T})$. Write F and G for the two traces on the exterior square. The positive scalar factor is retained in all amplitudes.

Minimize $\|f\|_H^2/2$ on the union of the two zero sets. The minimum I is finite by the negative witness and interpolation, strictly positive by continuity at zero and attained by compactness of H-balls in E. Each active trace at any minimizer has a nonzero derivative. Indeed its first nonzero variation in velocity has finite order k by analyticity on the line back to zero. The symmetric ordered kernel is a trace with k occupation insertions. It is continuous through ties since number projections commute. For $k>1$ it vanishes on repeated site-time arguments by idempotence and vanishing of the lower orders. Choose k points giving a nonzero kernel. On point masses there the leading polynomial is a multiple of the product of amplitudes. Fixed narrow bounded pulses preserve strict signs for all sign choices with negative leading value. Those choices average to zero when $k>1$. One such direction has nonpositive H pairing with f, and an arbitrarily small move of the direction towards $-f$ makes it negative while preserving the leading sign. A nearby negative trace at smaller norm gives an earlier zero on the segment from the origin, impossible.

By the multiplier rule each active derivative in H is a strictly negative multiple of the radial functional $\langle f,\cdot\rangle_H$, since all smaller radii are positive. Its velocity kernel is continuously differentiable. Indeed the derivative of a time-shifted insertion contains the commutator with the kinetic operator only, as the diagonal field commutes with the insertion. The evolution is continuous even for integrable velocity. Thus projection on the unit radial vector is a continuous linear functional on E by integration by parts.

### Why the two local graphs cannot coincide

At a double minimum both traces are regular. Suppose their local zero graphs coincide. Pick an interior time (an irrational fraction of the interval length, possible by continuity) and site with nonzero first insertion for F. Put m equally spaced kicks around the time circle including this time, with independent positive site multipliers per slice. For each fixed m, replacing log kicks by rectangular pulses of width η gives analytic functions converging with derivatives to the kick traces, locally uniformly in kick parameters. This follows by removing the applied diagonal pulse on its interval, where the remaining generator has integrated norm tending to zero, uniformly on bounded complex parameter sets. Thus the implicit zero graph in the distinguished multiplier exists on one small connected parameter box uniformly as η tends to zero. The two finite-width traces agree in their zero graph on some neighborhood of the unperturbed point, possibly shrinking with η. Analytic continuation of the second trace restricted to the first graph extends its vanishing throughout the box. Passing to the limit gives a shared graph for the two kick polynomials.

These polynomials are multiaffine, homogeneous of degree two per slice. Each assignment of occupied pairs across slices has coefficient the cyclic product of the corresponding interslice matrix entries. For large m both polynomials are irreducible over the reals. Every variable occurs by constant-configuration paths. Factors must use disjoint variables by multiaffinity and be separately homogeneous in every slice by comparing minimum and maximum degrees. A slice cannot split since every pair occurs. Two adjacent slices cannot separate either. Fix all other slices at a configuration X and vary the adjacent two over X and a neighbor Y joined by a hop. The resulting two-by-two coefficient table has full rank. It is the near-identity middle transition minor rescaled by nonzero neighboring transitions and diagonal factors. Indeed for interval length d, diagonal entries tend uniformly to one, and an off-diagonal hop is d times its kinetic entry plus $o(d)$ by expansion in hops with diagonal flows treated exactly.

Eliminating the distinguished variable between two affine polynomials sharing a graph gives an identically zero resultant, so irreducibility forces proportionality. This fails for large m. Compare a path staying at one configuration with a path taking three consecutive hops around a triangle while the second particle sits on the other triangle. The ratio of coefficients divided by $d^3$ tends to opposite nonzero values because the generators have opposite hopping signs. Thus the two analytic graphs differ as germs. In particular the negative set between them approaches the minimizer in H, by density of the projected H in the projected E and analyticity along lines. A single regular zero already has this property. Hence $I=I_G$ including the strict sign convention.

## 2. Gaussian localization and the normal integral

Write $\delta=\sqrt U$. It suffices to study $N=\mathbb E[(-W(\delta B))_+]$. In the original two-spin representation all positive integer even moments of W are bounded uniformly as $U\downarrow0$. Replicate the same finite trace an even number of times and average. The generator is the sum of kinetic generators plus $U/2$ times the sum of squares of the replicated field couplings. Also $\mathbb E W\to W(0)>0$ and $\mathcal L=\log(1+2N/\mathbb E W)$. By Schilder's theorem on E and Hölder with a sufficiently high moment, outside any open neighborhood of the compact minimizing set the negative contribution is $O(e^{-(I+\epsilon)/U})$ for some $\epsilon>0$. Indeed the closed nonpositive set outside it has strictly larger infimum by compactness.

Fix a minimizer $r e$ with $\|e\|_H=1$, $r=\sqrt{2I}$. Write a path as $t e+w$ using the continuous radial projection, so the Gaussian t is independent of w, with variance U. On a small box about $(r,0)$, each active trace vanishes on an analytic graph $t=b_i(w)>0$, $b_i(0)=r$, $Db_i(0)=0$. Division by the linear root factor leaves an analytic unit. Write $s=t^2/2$ and $B_i=b_i^2/2$. In the single case the negative weight times dt becomes $(s-B_1)_+ k(s,w)ds$. In the double case it becomes $[(s-B_{\min})(B_{\max}-s)]_+ k(s,w)ds$, with $B_{\min},B_{\max}$ the smaller and larger graph values. In both formulas k is analytic, bounded and strictly positive on the local box. This includes the Jacobian. The Gaussian exponential and its normalization are still to be applied.

We work locally with a nonnegative bounded Lipschitz cutoff $\chi$ supported inside the box. A finite such partition summing to one near the minimizing set exists by distance cutoffs. We will also use unweighted subboxes for lower bounds. For the normal integral freeze $k\chi$ at $s=B_{\min}(w)$, writing its value as $a(w)$, and extend the single integral to infinity. The result, including the normal Gaussian normalization, is
$$
 \frac{\delta^{2l-1}}{\sqrt{2\pi}}\,a(w)
 \sum_i e^{-B_i(w)/\delta^2}\,P(w,\delta),
$$
where $l=2, P=1$ for one active trace. For two, $l=3$ and
$$
 P=\Phi(|B_1-B_2|/\delta^2),\qquad
 \Phi(z)=z-2\tanh(z/2).
$$
Indeed $\int_0^z e^{-u}u(z-u)du=z-2+(z+2)e^{-z}$. Thus $\Phi$ is comparable on $[0,\infty)$ to $M(z)=z^3/(1+z^2)$, with ratio limits $1/12$ and 1 at zero and infinity respectively. The freezing error is bounded by a constant times $\delta^2$ times this formula with a replaced by one. This follows from the first moment of the normal displacement. In scaled coordinates the mean displacement is at most two since $e^{-u}u$ is multiplied by the decreasing factor $(z-u)_+$. The same estimate applies to the unweighted normal subbox whose endpoints are a fixed distance from the graphs.

## 3. A finite-dimensional reduction

Choose a finite-dimensional tangential subspace L with orthonormal H basis giving continuous projections on E. Let x be its coordinates, dimension d, and let Z be the residual standard Gaussian path independent of t and x. Write J for its Cameron–Martin space and $E_J$ for its support. Thus $w=x+\delta Z$, identifying x with its path. We require two properties.

* The embedding $J\to E$ has arbitrarily small norm and $\mathbb E\exp(C\|Z\|_E^2)<\infty$ for any prescribed finite C fixed before choosing L. We use C exceeding 100 times a common bound for 1 and the second derivatives of the graph costs on a sufficiently small common graph box chosen before the splitting. To arrange this, include evaluations on a fine grid as representers before taking the complement, along with e. The residual coordinate variances are uniformly small by comparison with Brownian bridges. Equivalently, the largest deviation of a unit J path is small. The Gaussian supremum concentration inequality applied to signed evaluations gives the exponential moment. The expected supremum is finite by continuity and Fernique's theorem.
* In the double case $D=B_1-B_2$ is not identically zero on J. Indeed some first homogeneous term of D on the tangent space is nonzero by Section 1. Take a unit vector in J giving a continuous linear projection (available by projecting kernel representers). Tilt the finite basis by an arbitrarily small orthogonal rotation in the tangent space so this vector becomes a direction where that polynomial is nonzero. Such directions are dense even among vectors with continuous projection, by density and polynomiality. The embedding bound persists by continuity of the rotation in H. The Gaussian residual remains a continuous finite-rank subtraction from Brownian motion, with small maximal variance. Denote the degree of the nonzero term by k.

For each i separately solve, for x near zero,
$$
 h_i(x)=-\nabla_J B_i(x+h_i(x)),\qquad h_i(0)=0 .
$$
The J gradient uses the restriction to J. The derivative of the fixed point map has norm below 1/2 by the embedding bound. The analytic implicit function theorem gives an analytic solution in J. Choose a closed x-box Q centered at zero strictly within this domain. Localize Z to a fixed open norm ball for the unscaled tail $\delta Z$, with each $h_i(x)$ well inside it. Choose both boxes small enough to stay within the graph neighborhood. Such local rectangles in the original coordinates can be used for the finite cover above. Put
$$
 w_i=x+h_i(x),\qquad
 \psi_i(x)=|x|^2/2+\|h_i(x)\|_H^2/2+B_i(w_i)-I .
$$
This is analytic, nonnegative and zero at x=0, because the corresponding graph consists of trace zeros.

Translate the residual Gaussian by $h_i$ via the Cameron–Martin formula. The density's linear term cancels $DB_i(w_i)[Z]/\delta$ in the exponent since the continuous functional has J representer $-h_i$. After extracting
$$
 e^{-I/U}(2\pi)^{-(d+1)/2}\delta^{2l-1-d}
$$
the ith local integral is
$$
 \int_Q e^{-\psi_i(x)/\delta^2}
 \mathbb E\left[\mathbf1_{\rm box}e^{-R_i} a(w_i+\delta Z) P(w_i+\delta Z,\delta)\right] dx ,
$$
up to the freezing error, where
$$
 R_i=\frac{B_i(w_i+\delta Z)-B_i(w_i)-\delta DB_i(w_i)[Z]}{\delta^2}.
$$
On the box $|R_i|\le C\|Z\|_E^2/100$ and $R_i$ approaches $D^2 B_i(w_i)[Z,Z]/2$ uniformly in x for each fixed Z. The indicator tends to one uniformly in x for each Z. In the single case the expectation therefore tends uniformly to a continuous function, strictly positive if the cutoff is omitted.

## 4. Uniform control of two close graphs

Use only this section for the double case. At $w_i(x)$ expand the difference D to degree k in the tail, and let
$$
 T(x,\delta)(z)=\sum_{j=0}^k \delta^j T_j(x)(z),\qquad
 T_j(x)(z)=D^{(j)}(w_i(x))[z,\ldots,z]/j!,\qquad
 r_*(x,\delta)=\|T(x,\delta)(Z)\|_{L^2}.
$$
The tuple of terms is real analytic into the direct sum of the Banach spaces of continuous homogeneous polynomials on $E_J$ with the unit-ball norms. Denote this direct sum by V. Evaluation of the sum on Z is a continuous **injection** from V into $L^2$ by Gaussian moments, full support and separation of homogeneous terms by scaling. In particular $r_*^2$ is real analytic. Shrink Q so $T_k(x)$ stays bounded away from zero in its polynomial norm. Then $r_*>0$ for $\delta>0$.

We need a uniform bound on the polynomial coefficients after normalization, which does not follow from equivalence of norms on an infinite-dimensional space. In fact the tuples $T/r_*$ for $x\in Q$, $0<\delta\le\delta_0$ have compact closure in V. Apply finite-dimensional real analytic resolution to the scalar $r_*^2$ in a neighborhood of the compact parameter box, extending to both signs of $\delta$. On the resolution it is locally a positive analytic unit times an even monomial, by nonnegativity. Write its square root as $|u^\alpha|$ times a positive analytic unit in local coordinates u. The pulled-back V-valued analytic T is divisible by $u^\alpha$. For each coordinate, all coefficients below its indicated order vanish on the coordinate hyperplane after evaluation in $L^2$, by the norm bound there and nearby. They therefore vanish in V by injectivity. The convergent power series gives simultaneous divisibility. On each closed orthant the normalized tuple extends continuously using the sign for that orthant. Properness supplies finitely many relatively compact charts over the box. This proves the compactness assertion, and every limiting tuple still has evaluation norm one. In particular for fixed x,
$$
 r_*(x,\delta)\ge c\delta^k,\qquad
 r_*(x,\delta)\le C' r_*(x,\eta)\quad(0<\delta\le\eta\le\delta_0).
$$
The first inequality uses the kth coefficient bound after normalization. The second follows by shrinking each homogeneous term of the bounded tuple at $\eta$ by $(\delta/\eta)^j$ and evaluating in $L^2$.

Set $y=r_*/\delta^2$, $m_*=M(y)$ and $q=T/r_*$. On the translated box,
$$
 D(w_i+\delta Z)/r_*=q(Z)+O(\delta\|Z\|_E^{k+1})
$$
uniformly by Taylor's formula. For $0<y<\infty$ define $H_y(v)=\Phi(y|v|)/M(y)$. This extends continuously in $(y/(1+y),v)$ with endpoint values $|v|^3/12$ and $|v|$, and is bounded by a constant times $|v|^3+|v|$ by comparison with M. Thus the expectation in Section 3 divided by $m_*$ is, uniformly in x, within $o(1)$ of
$$
 a(w_i)\,\mathbb E\!\left[\exp(-B_i^{(2)}(w_i)[Z,Z]/2)\, H_y(q(Z))\right].
$$
Indeed one can take convergent subsequences of $(x,y/(1+y),q)$ and use dominated convergence with a polynomial in the path norm times the exponential moment of Section 3. The displayed expression is continuous on the compact closure of these parameters. Without a cutoff it has a strictly positive minimum, since every q evaluates to a variable of norm one. This also controls the absolute freezing error by $O(\delta^2)m_*$ after the translation.

## 5. Existence of an equivalent

For one graph take $m_*=1$ and omit y and q. For either case and each chart and branch put
$$
 A_i(\delta)=\int_{Q\cap\{\psi_i\le\delta^2\}} m_*(x,\delta)\,dx.
$$
This is bounded below by a positive power of $\delta$ times a positive constant, by analyticity at zero and the lower bound for $r_*$. It is at most $O(\delta^{-2})$. All scalar data here are globally subanalytic on the restricted boxes for $\delta>0$, including the weight, since the analytic functions extend past the boxes and the remaining operations are algebraic. By the integration theorem of [Cluckers and Miller, Theorem 1.3](https://arxiv.org/abs/0911.4373) the volume is constructible. Consequently
$$
 A_i(\delta)\sim C_i\delta^{\nu_i}(\log(1/\delta))^{m_i},\qquad
 C_i>0,\quad \nu_i\in\mathbb Q,\quad m_i\in\mathbb Z_{\ge0}.
$$
Indeed in one variable every subanalytic factor is locally a convergent Laurent–Puiseux series on the positive side. The logarithm of a positive factor adds a multiple of $\log\delta$ and an analytic series in a fractional power. Collect the first nonzero power and its highest log term.

The integral in Section 3 divided by $A_i$ has a finite limit. To see this, first truncate to $\psi_i\le R\delta^2$ for fixed $R\ge1$. The exponential on this truncated range is restricted analytic in its argument. Approximate the continuous limiting amplitude of Section 4 uniformly on the compact parameter closure by polynomials in x, $y/(1+y)$ and finitely many continuous linear functionals of q, by Stone–Weierstrass. Each such functional is a quotient of a restricted analytic numerator by $r_*$, so each truncated integral with polynomial amplitude is constructible too. The same reasoning uses polynomials in x alone for a single trace.

For clarity, the uniform bound needed to pass from these approximations to the full limit is
$$
 \int_{Q\cap\{\psi_i\le R\delta^2\}} m_*(x,\delta)\,dx
 \le C''(1+R)^b A_i(\delta)
$$
for some fixed b. For $\sqrt R\delta\le\delta_0$, compare with $A_i(\sqrt R\delta)$ using Section 4 and $M(az)\le a^3M(z)$ for $a\ge1$. The ratio of the two A values is polynomially bounded in R by the equivalent above, shrinking $\delta_0<1$ if needed. For larger R the crude polynomial bounds suffice since $1/\delta<\sqrt R/\delta_0$. Summing in unit slabs against $e^{-R}$ now controls the tail uniformly. Every truncated polynomial integral divided by $A_i$ is bounded, so has a limit by the one-variable expansions. Uniform approximation, removal of truncation and the uniform error estimates prove the assertion. The limit is strictly positive on an unweighted local box by restricting to the defining sublevel set of $A_i$.

After factoring out $e^{-I/U}$ the largest among the finitely many scales $\delta^{2l-1-d}A_i$ therefore yields a finite limit for N divided by that full scale. The limit is positive even if a partition cutoff vanishes there. The unweighted box of the corresponding chart is itself bounded above in contribution by N, and has a positive lower bound on that scale. Finally $\mathcal L\sim 2N/W(0)$ and $\delta=\sqrt U$, proving the claim.

### A testable consequence

If every minimizer has just one active sector and the second variation of the action restricted to its zero surface has kernel only along a smooth one-dimensional orbit of minimizers, then $p=1$, $m=0$. The high block is coercive by Section 3. Eliminating it by stationary substitution preserves the nullity by the Schur complement. The orbit projects immersively to x since a vertical null vector is impossible. In sufficiently small boxes $\psi_i$ is therefore quadratic to leading order transverse to a one-dimensional zero manifold, giving $A_i$ of order $\delta^{d-1}$ and the claimed powers. A candidate orbit comes from cyclic time shifts of the velocity under the trace. No constant velocity gives a zero since the propagator would be positive definite.

Even without those hypotheses, the three-point ratio
$$
 \frac{\mathcal L(4U/3)^2}{\mathcal L(U)\mathcal L(2U)}
 \longrightarrow (8/9)^p
$$
cancels both the exponential rate and the leading logarithm. This is a prediction in the asymptotic regime only. A finite grid or unverified extrapolation cannot certify the exponent.

### Mathematical inputs

We use the standard Cameron–Martin translation formula, Schilder's Brownian large deviation principle in the uniform topology, Fernique integrability and the Borell–TIS supremum inequality. For the finite-dimensional real analytic normal-crossings theorem see [Feehan, Theorem 4.5](https://arxiv.org/abs/1708.09775). Only scalar functions on finite-dimensional parameter boxes are resolved. For related work on precise Wiener asymptotics see [Precise asymptotics of certain Wiener functionals, bibliographic record only](https://doi.org/10.1016/0022-1236(91)90051-6). We make no claim of priority for general Laplace methods.
