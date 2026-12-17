# How far apart are the two sign losses?

Consider the exact continuous-time field laws in the README. Denote the two losses by $\mathcal L_j=\log(\mathbb E_j |W|/\mathbb E_j W)$, $j=G,P$. Use the diagonal gauge in [the Gaussian note](prefactor.md), also for right-continuous jump fields. At every jump the original evolution gets the corresponding diagonal exponential on the left. Then
$$
 \lim_{U\downarrow0} U\log\frac{\mathcal L_P(U)}{\mathcal L_G(U)}
 =I_G-I_P\ \ge\ L-18\,l_P\!\left(\sqrt{L/9}\right)>0.205,\qquad L=1.027\,\pi^2/2 .
$$
In particular the ratio diverges exponentially in inverse coupling on this finite graph even though both losses go to zero. This compares projected sign losses, with no inference of a wall-time speedup or a thermodynamic result.

## A lower bound on the separation

The function $F(s)=l_P(\sqrt{2s})$ starts at zero, with derivative $\operatorname{arsinh}(\sqrt{2s})/\sqrt{2s}$ strictly between zero and one for positive s and decreasing. Jensen on the site-time measure of mass 18 and a minimizing Gaussian sequence give $I_P\le18 F(I_G/18)$. Now $x-18F(x/18)$ increases, so [the time reflection estimate](frequency/reflection.md) gives the stated bound. For a rational check use $\pi>3.14159$ and the first eight terms of the alternating series for asinh integrated from 0, plus the next positive term for an upper bound. Run [gap.py](gap.py).

## Why the actions give the rates

Here are details so that use of the two action functionals for this observable is independently checkable. They adapt the finite-system argument from our earlier work. The Gaussian case also follows from the stronger asymptotic in the Gaussian note.

On a time interval of length h the scaled log moment generating function of a field increment, at argument $p/U$ and multiplied by U, equals $h\sum_i H_U(p_i)$. Here
$$
 H_U(p)=p^2/2\quad(G),\qquad
 H_U(p)=\frac{U^2}{2(\cosh U-1)}(\cosh p-1)\quad(P).
$$
The limits H are smooth on the whole line, with derivatives onto the line and conjugates $l_G,l_P$. For a fixed dyadic subdivision the increment vector therefore has the usual speed $1/U$ large-deviation bounds with rate $\sum h l(\Delta f_i/h)$. Directly, exponential Markov bounds give the local upper bound optimized over p and exponential tightness by coordinate tails. Tilting each increment by the optimizing p makes it converge to its target since its tilted variance is $U h H_U''(p)$ and its mean is $h H_U'(p)$. Undoing the tilt on a small open box gives the lower bound.

The polygon interpolant at this subdivision differs from the field by more than $\epsilon$ in the maximum coordinate norm only if a within-cell fluctuation exceeds $\epsilon/2$. The exponential martingale in each signed coordinate bounds this probability by
$$
 (36/h)\exp\{(-p\epsilon/2+hH_U(p))/U\}
$$
for any fixed $p>0$. The scaled log bound goes to minus infinity by taking the small-U limit first, then h to zero, then p to infinity. The rate for polygons is exactly their integrated velocity cost. Bounded cost implies uniform integrability of the velocities by superlinearity, hence uniform compactness of their primitives starting at zero and lower semicontinuity by weak $L^1$ compactness and convexity. Conversely dyadic interpolation of a finite-cost path converges uniformly and has no greater cost by Jensen. Thus the closed-event upper bound follows by applying the polygon bound to closed $\epsilon$-neighborhoods and using compactness as $\epsilon$ goes to zero. The open-event lower bound follows by taking a small ball about the interpolant of any finite-cost interior path and subtracting the superexponentially small approximation probability for a sufficiently fine fixed mesh. These arguments only require measurable events here. In particular W is continuous for the uniform norm on bounded paths by the integral equation, and the polygon error is a measurable supremum on a countable dense set including endpoints.

The infimum for $W\le0$ agrees with that for $W<0$. For either action the minimum on the union of trace zeros is attained by compactness. It equals the closed-event infimum by radial interpolation. The regularity argument of Section 1 of the Gaussian note works for either action. For clarity, in the jump case the derivative of cost at an integrable finite-cost velocity v along a bounded pulse b is $\int\operatorname{arsinh}(v)\cdot b$. For $k>1$ the negative sign patterns in that argument average to zero, so choose a direction with nonpositive cost derivative. If necessary add an arbitrarily small multiple of $-v$ to make it strictly negative. Differentiation in this direction is justified by integrability of $|v|\log(2+|v|)$ componentwise. This contradicts minimality exactly as in the Gaussian argument.

For the jump case one can work on the Banach space of integrable velocities for the trace graphs. The derivative of each active trace is nonzero there and on bounded pulses by density. Its radial derivative must be strictly negative. Indeed it cannot be positive by interpolation, and if zero, a negative-trace derivative direction given by a bounded pulse combined with a sufficiently large multiple of $-v$ would decrease both trace and cost. Thus the two active graphs use a common radial coordinate at a double minimum. The pulse-polynomial proof in the Gaussian note uses only integrable baseline velocities. It excludes coincidence of the germs on this space too. Choose one bounded transverse direction on which the first unequal homogeneous coefficient is nonzero. Such a direction exists by density, correcting approximants into the tangent hyperplane with a fixed bounded pulse. Along this direction the graphs separate for sufficiently small nonzero steps. Between the two radial corrections, costs converge by dominated convergence. This proves equality of the two infima for the jump cost as well.

Finally every fixed even moment of W is uniformly bounded for small U. In the replicated trace the bounded commuting site insertions $S_i$ are the sums of spin-count differences across the replicas. The added jump generator is
$$
 \sum_i\frac{U}{2(\cosh U-1)}(\cosh(U S_i)-1)=O(U),
$$
and the Gaussian one is $U\sum_i S_i^2/2$. This also gives $\mathbb E_j W\to W(0)>0$. For the negative part use the closed-event bound and Hölder with arbitrarily high even moments, and the open-event lower bound on $W<-\epsilon$ followed by $\epsilon\downarrow0$. Its expectation thus has scaled log limit $-I_j$, as does the loss by the logarithm identity in the Gaussian note. Subtraction proves the comparison.
