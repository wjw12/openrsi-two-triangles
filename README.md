# Coupled triangles

## Bounds and replay

| Action | Lower bound | Upper bound from a strictly negative history |
|---|---:|---:|
| Gaussian | $1.027\,\pi^2/2$ | 17.197963863 |
| Symmetric jumps | 4.1536 | 13.963960258 |

From this directory use Python 3.12, NumPy and SciPy with assertions enabled.

    python frequency/check.py
    python frequency/parity.py
    python frequency/reflection.py
    python gap.py
    python witness.py
    python stationary.py

The [temporal frequency argument](frequency/frequency.md) covers arbitrary integrable controls. [Time reflection](frequency/reflection.md) strengthens the Gaussian floor. The [even and odd series](frequency/parity.md) sharpen the jump floor. See the [integer witness results](verified.txt) for the upper bounds. Only the inequalities in the proofs and the verified signs and costs enter these brackets.

The [rate comparison](rates.md) gives an exponential separation of the two sign losses in inverse coupling. The [Gaussian asymptotic](prefactor.md) gives the form of the leading factor even at degenerate minima. Its exponents remain unknown. The [shooting equations](shooting.md) give a finite-dimensional search and a test for extra null directions. None of the simulations certify the global minimum.

## Field laws

The problem statement fixes the Hamiltonian and the two costs. The letters G and P refer to continuous Gaussian spin fields of variance rate U and Poisson spin fields with independent equiprobable kicks ±U at total rate $U/[2(\cosh U-1)]$ per site. The cumulant rate at argument $s=0,\pm1$ equals $Us^2/2$ for both, implementing the repulsive onsite interaction up to a fixed-count scalar. In the weak-noise scaling, multiplying each cumulant at argument $p/U$ by U and taking U to zero gives $p^2/2$ and $\cosh p-1$ respectively. Their Legendre transforms are the two stated costs. This motivates the variational problem. It requires no claim that a finite-coupling slope equals an action.

## A lower bound for arbitrary time dependence

In a fixed exterior degree $j=2$ or $4$, the scalar trace in the question equals the trace of the induced evolution with generator $A+B(t)$, where A is the symmetric free many-particle generator. B is diagonal in the occupation basis with entries the signed sums of the occupied controls. Subtract the scalar midpoint between the largest and smallest entries at each time. This rescales the endpoint by a positive factor. Write B for the centered matrix. For both degrees its norm is
$$
r(t)=(v_{(6)}+v_{(5)}-v_{(2)}-v_{(1)})/2,
$$
where entries are sorted in increasing order. Put $R=\int r(t)dt$.

Expand the endpoint trace in B and divide by $Z=\mathrm{Tr}\exp(3A)$. In each ordered term the free factors span total time 3. Schatten Hölder with index $3/\Delta t$ on each free factor and infinity on each B gives absolute order-k contribution at most $R^k/k!$. This already ensures positivity for $R<\log2$.

A stronger estimate uses the first two orders. In a real eigenbasis of A let $a_i$ be its eigenvalues, $p_i=e^{3a_i}/Z$, $b_i=\int B_{ii}(t)dt$. The linear term is $m=\sum p_i b_i$. Diagonal paths at second order give $\sum p_i b_i^2/2\ge m^2/2$. Each off-diagonal pair contributes half the quadratic form on the time circle of length 3 applied to the real scalar function $B_{ij}(t)$, with periodic kernel
$$
p_i e^{-d\tau}+p_j e^{d\tau},\qquad d=a_i-a_j,\quad 0\le\tau\le3.
$$
This follows by summing both orders of the two eigenstate indices in the time-ordered product. For $d\ne0$ the Fourier coefficients are $2d(p_i-p_j)/(3(d^2+(2\pi k/3)^2))\ge0$ and absolutely summable. The degenerate case is a positive constant kernel. Thus this term is nonnegative even for integrable B. The normalized trace is at least
$$
1+m+m^2/2-\big(e^R-1-R-R^2/2\big)>0\qquad (R\le 5/4).
$$
The strict inequality follows by minimizing the quadratic in m. For example the exponential at 5/4 is below 3.5 by summing through degree six and bounding the rest geometrically.

For a negative product one trace must be negative, forcing $R>5/4$. For either even convex cost the four extremal entries have total absolute value at least $2r$. Jensen over those entries and then over time gives action at least $12l(R/6)$. No mesh smoothness or bound on the peak field is used.

## Upper witnesses and replay

Use Python 3.12, NumPy, SciPy and a C++17 compiler. Keep assertions enabled. From the materials directory run

    python witness.py
    mkdir replay
    tar xzf blocks.tar.gz -C replay
    python evaluate.py replay

The four NPZ files contain integer arrays w of 256 rows for the base profiles and 4096 for the fine profiles, in chronological order. Divide entries by $10^{10}$ for velocities. Each slice lasts 3 divided by the row count. The integer checker prints the cost rounded **up**, followed by approximate trace and enclosure radius for counts two and four. The trace signs are decided by integer comparisons before display. The controls and arithmetic checker are adapted from earlier private experiments.

In witness.py, a matrix pair (a,e) encloses the true matrix within e/S of a/S in maximum row-sum norm, $S=10^{130}$. Each rounded matrix product adds at most dimension/S plus the two linear error terms and their product. In the exponential each scaled generator has norm at most 1/8. The degree-62 Horner rounding errors sum to at most twice dimension/S, and the remaining series is below $2/(8^{63}63!)\le1/S$. Iterating $B_0=I$, $c_j=\mathrm{Tr}(XB_{j-1})/j$, $B_j=c_j I-X B_{j-1}$ recovers determinant coefficients by differentiating the determinant. The Poisson cost uses an integer square-root lower bound in the subtracted term and a rounded-up positive atanh series with a geometric tail for asinh. The original G2 and P2 give 17.198901701 and 13.964617021. They certify feasible histories, not global minima. Independent 60-digit principal-minor checks agreed on these base profiles. The fine profiles use the same integer checker.

## New, independent-seed numerical comparison

The archived block sums from 96 chains are in blocks.tar.gz. To resample in a **fresh** directory run

    OPENBLAS_NUM_THREADS=1 python experiment.py fresh 2
    python evaluate.py fresh

The last argument is parallelism. Seeds and the original sampler are supplied. Compilers and random distributions may differ across systems. Source files run.py, analyse.py and sample.cpp derive from the same prior project, so this is a fresh-data comparison using an existing sampler.

The sampler weights each bare field history by the absolute canonical trace after both projections. For either path, down-spin complementation uses $c_4(A)=\det(A)c_2(A^{-T})$. Thus the product is the exponential of minus the total field times two second coefficients using the same field and opposite free generators. Proposals refresh successive windows using a tilt determined by the complement, with the density ratio in the acceptance test. A cyclic-segment site swap also preserves the input field law. See sample.cpp. The continuous jump process has no Trotter grid. Gaussian data use a 96-step product and cannot certify continuum behavior.

| Law | Total loss at 1.6 | Total loss at 2 | Local slope and simultaneous interval | Decision |
|---|---:|---:|---:|---|
| Jumps | 0.00067882 | 0.00445227 | 15.05 [13.28,16.97] | Unresolved |
| Gaussian mesh | 0.00018535 | 0.00194920 | 18.82 [16.26,21.82] | Unresolved |

The [registered diagnostics](CHECK.md) passed in all arms. The family intervals depend on equilibration and estimated errors. Both slope intervals overlap but extend outside the target bands. The total loss is minus log mean sign. Neither projected sign nor the infimum establishes computational cost for a physical observable.

## Stronger lower bound using a complex coupling

Normalize the trace of the evolution with generator $A+zB(t)$ by Z as above, but here take **uncentered** B. Call this entire function f. Integrability of B suffices by the ordered expansion. Put $b=\int_0^3\lambda_{\max}(B(t))dt$. For $\Re z\ge0$ the function $g(z)=e^{-bz} f(z)$ has modulus at most one. Indeed for step controls apply product splitting into infinitesimal free and diagonal factors. Hölder bounds the product trace by Z times the product of the diagonal operator norms, exactly $Z\exp(b\Re z)$. Pass to the splitting limit and approximate general controls in $L^1$, using continuity of the evolution and of b.

In the negative sector $g(0)=1$, $g(1)<0$. Thus a real zero $a\in(0,1)$ exists. Map the open right half-plane onto the disk by $z\mapsto(z-a)/(z+a)$ and apply Schwarz's lemma. For $0<x<a$, $g(x)\le(a-x)/(a+x)$. Taking the right derivative at zero gives
$$
b-f'(0)\ge2/a>2.
$$
Cyclicity makes $f'(0)$ the integrated free Gibbs expectation of B. Write $\rho$ for the vector of free one-site occupations in this sector. At each time choose a maximizing occupation vector $s$ for B and put $q=\pm(s-\rho)$ with the sign of the coupling. Then $\int q\cdot v>2$. The standalone command

    python occupation.py

checks $\|q\|_2^2<1.407$ for all allowed configurations in both sectors using exact rationals. It forms the 15-dimensional exterior generator by hopping across occupied orbitals, scales $3A=M/10$, and encloses $\exp(M/10)$ using 110 terms beyond the constant. With maximum absolute row sum R of M/10, the norm tail is bounded by $R^{111}/111!$ divided by $1-R/112$. Integer Horner evaluation uses the common denominator $10^{110}110!$. Positive diagonal intervals give rational occupation brackets. The checks concern exact inequalities, while displayed decimals are for convenience.

Cauchy–Schwarz yields $I_G\ge 4/(6\cdot1.407)>0.473$. For jumps the convex conjugate is $\cosh p-1$. Since the same exact check gives $|q_i|<0.685$, the positive Taylor series gives $\cosh(0.47 q_i)-1\le0.1115 q_i^2$ (sum through sixth degree and bound the remaining terms geometrically). Fenchel's inequality therefore gives $I_P\ge0.94-3\cdot0.1115\cdot1.407>0.469$. Both lower bounds apply to arbitrary integrable paths in the stated question. The large residual gap to the witnesses is a limitation of the bounds.

## A comparison independent of the minimizers

It is possible to order the two optima even without proving either witness optimal. The common measure space of sites and times has mass 18. For $s\ge0$ put $F(s)=l_P(\sqrt{2s})$. Its derivative away from zero is $\operatorname{arsinh}(\sqrt{2s})/\sqrt{2s}$, strictly decreasing from 1 because asinh is strictly concave on the positive axis. Therefore the jump action of each Gaussian-admissible history of quadratic cost A is at most $18F(A/18)$ by Jensen. Applying this to a minimizing sequence and using the positive Gaussian floor gives
$$
 I_P\le18F(I_G/18)< I_G,\qquad
 I_G-I_P\ge0.473-18F(0.473/18)>0.
$$
This uses the same sign test for both actions. The comparison supplies no claim about which representation is faster for observables.

[Problem statement and sources](problem.md) · [Work log](log.md) · [Selected Codex tool records](trace/excerpts.txt)
