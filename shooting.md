# An exact finite-dimensional reduction of both optima

Every optimum on the boundary can be found by solving an autonomous shooting problem with **36 real initial parameters per sector**. This reduces the dimensionality independently of time resolution. The parameters can be ill-conditioned. No numerical root enumeration is claimed.

Take $A=-K$ or $+K$ for the up or complemented down sector. Use a traceless real $6\times6$ matrix $R_0$ (35 parameters, no symmetry imposed) and a real $\lambda>0$. Let $\phi(p)=p$ for the Gaussian cost and $\phi(p)=\sinh p$ for the jump cost. Use the diagonal entries to set $v_i=\phi(R_{ii})$ and integrate
$$
 R'=[A+\operatorname{diag}v,R],\quad X'=(A+\operatorname{diag}v)X,\quad
 (R,X)(0)=(R_0,I).
$$
Retain solutions existing through time 3 with $M=X(3)$ and
$$
 c_2(M)=0,\qquad
 R_0=-\lambda\{(\operatorname{tr} M)M-M^2\}.
$$
The minimum integrated cost over these roots and the two sectors equals the strict sign infimum. Every root gives a real analytic periodic control obeying $\sum_i l'(v_i)=0$ at every time. A time shift is free. Any of the six diagonal derivatives can be set to zero at the starting time by shifting to an extremum. This last condition alone does not fix a unique phase.

## Proof

By the [zero-set argument](rates.md) the minimum on the union of trace zeros is attained and equals the infimum for negative sign. Each active constraint at a minimizer is regular with strictly negative radial derivative. For any velocity variation b the first variation of the trace $c_2(M)$ is
$$
 \int_0^3\sum_i b_i(t) g_i(t)\,dt,\qquad
 g_i(t)=\left[(\operatorname{tr} M) M_t-M_t^2\right]_{ii},
 \quad M_t=X(t) M X(t)^{-1}.
$$
This follows by variation of constants and differentiation of $c_2(M)=((\operatorname{tr}M)^2-\operatorname{tr}(M^2))/2$. For each bounded b, vary the velocity by $s b$ and correct by a small multiple of v to stay on this trace zero. The implicit function theorem and the cost derivatives in the zero-set argument give
$$
 l'(v)=-\lambda g,\qquad
 \lambda=-\frac{\int l'(v)\cdot v}{\int g\cdot v}>0.
$$
The identity holds almost everywhere by testing all bounded b. This supplies the asserted initial matrix by conjugating it with X. Its trace is $-2\lambda c_2(M)=0$. The continuous right side for $l'(v)$ first gives a continuous representative of v, and substitution gives the analytic system. The endpoint condition implies $R(3)=R_0$ by commutation, so R extends periodically. Conversely every shooting root is a trace zero, whose cost is at least the infimum by the zero-set result. At least one minimizing root exists. A nonminimal root need not be a sign-changing history.

## Nullity test and a bound on the Gaussian exponent

For a Gaussian minimizer on an active trace, the nullity n of the Hessian restricted to this trace zero surface is between 1 and 35. Indeed a null vector b is tangent ($\int g\cdot b=0$), and the constrained second variation gives
$$
 b+\lambda g'[b]+\mu g=0
$$
for a unique scalar $\mu$. These are exactly the linearized shooting equations. Differentiate the conjugation formula for R, using b as the variation of v and $\mu$ as the variation of $\lambda$. The displayed equation says $b_i=\dot R_{ii}$ where the dot here denotes variation. The initial variation is traceless by tangency. It determines the whole linearized flow by uniqueness, so the map from b to this initial variation is injective into a 35-dimensional space. Conversely a linearized shooting solution gives this Hessian equation and tangency by differentiating the endpoint conditions. A solution with $b=0$ necessarily has $\mu=0$ since g is nonzero. At least one direction comes from time translation, since a constant real symmetric generator cannot have zero $c_2$.

This gives an unconditional constraint $p\ge-16$ in [the Gaussian asymptotic](prefactor.md). Indeed the reduced phase in each branch has the same nullity n by the invertible high block. In sufficiently small boxes it is uniformly strictly convex on each slice transverse to its Hessian kernel at the center. Since the phase is nonnegative, the diameter of the sublevel $\psi_i\le\delta^2$ along any such slice is $O(\delta)$ by the midpoint inequality. Its volume in d dimensions is therefore $O(\delta^{d-n})$. In the double case use $m_*=O(\delta^{-2})$. With the normal powers this bounds each contribution after removing the exponential by $O(\delta^{3-n})$. If even one minimizer has a single active sector, then also $p\le1$. On that branch a segment of the projected orbit has a radius-$c\delta$ tube inside this sublevel by bounded second derivatives, giving volume at least a constant times $\delta^{d-1}$. The unweighted box gives a lower bound for the whole integral. The orbit projects immersively because its tangent belongs to the kernel, which has no vertical vector by high-block coercivity. The bounds leave the actual exponent undetermined.

## Diagnostic on the supplied controls

Run `python stationary.py` using NumPy. For the complemented down sector the script uses forward and backward products to evaluate $M_t$ at cell midpoints. It fits the one scalar multiplier by least squares and reports the norm of $l'(v)+\lambda g$ divided by that of $l'(v)$. It also coarsens the 256-step inputs by averaging in consecutive groups. The [recorded test](stationary.txt) passes the registered 256-step threshold of 0.001 and a factor of two decrease on each doubling. Neither coarsening preserves negativity. This is a test of the first variation sampled on a given profile. It gives no bound on the continuum Hessian.

[refine.py](refine.py) interpolates those velocities with periodic cubic splines through the cell centers, adjusts a single scale to target a slightly negative complemented trace and rounds to integer multiples of $10^{-10}$. Use it in a scratch copy as it writes the fine controls. The [residuals](refine.txt) level off near $2$–$3\times10^{-5}$. This rules out assuming continued convergence from the coarsening test. The fine controls are used as piecewise constants and checked separately by [integer arithmetic](verified.txt), with no reliance on the root finder, interpolant or first variation for their certified bounds.
