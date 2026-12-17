# What is the least action for a canonical fermion sign change on two coupled triangles?

## Statement

On six sites label two triangles (1,2,3) and (4,5,6). Set the real symmetric hopping $K$ to −1 on each triangle edge and −0.7, −0.4, −0.2 on the bridges (1,4), (2,5), (3,6), respectively. Other entries, including the diagonal, are zero. Set $\beta=3$ in hopping units. For a real integrable six-vector $v(t)$ on $[0,3]$, solve
$$
 X_\pm'=(-K\pm\operatorname{diag}v)X_\pm,\quad X_\pm(0)=I.
$$
Let $c_j(A)=[z^j]\det(I+zA)$ and require $c_2(X_+(3))c_4(X_-(3))<0$. Use this **strict** condition after both spin counts are fixed. For each of
$$
 l_G(x)=x^2/2,\qquad l_P(x)=x\operatorname{arsinh}x-\sqrt{1+x^2}+1
$$
determine the infimum $I_l$ of $\int_0^3\sum_{i=1}^6 l(v_i(t))\,dt$ over those controls with finite action, to a proved bracket of width at most 0.10. No fixed mesh, symmetry or harmonic restriction. The two optimizations are independent. A bracket for either alone is useful partial progress.

## Best known result

We obtain $1.027\,\pi^2/2\le I_G\le17.197963863$ and $4.1536<I_P\le13.963960258$, with $I_G-I_P>0.205$. The lower bounds use a crossing of the imaginary axis and a frequency split, with an extra reflection argument for Gaussian controls. Integer enclosures verify strict signs and costs of the upper witnesses. Each boundary minimum occurs among the roots of a 36-parameter shooting problem per sector.

## What has been tried

The exact shooting equations exclude irregular minimizing controls, but we have no global enumeration of roots. Periodic interpolation and rescaling provide feasible 4096-step histories. Their small first-variation residuals level off on refinement. Fresh finite-coupling simulations left the proposed slope comparison unresolved. The materials also derive a power and log prefactor form for the Gaussian loss without identifying its exponents.

## Why it matters

Gaussian spin fields of variance rate $U$ and symmetric jumps of size $U$ at total rate $U/[2(\cosh U-1)]$ per site represent the same signed Hubbard interaction. For the two projected sign losses (minus log mean sign), the limit of $U$ times the log of their jump-to-Gaussian ratio as $U\downarrow0$ is $I_G-I_P$. Sharp actions would quantify this representation dependence on a frustrated graph.

## How an answer can be checked

For each upper endpoint give a verified admissible control and its cost, or a rigorous approximating sequence. Prove the lower endpoint for all controls, including possible short pulses. One route would combine an enclosure for the effect of temporal averaging on the propagators with a global reachability certificate for the discretized problem. Include all numerical error budgets. A zero determinant alone cannot establish the upper endpoint without a crossing argument.

## Sources

[Loh et al., sign problem in many-electron simulation](https://doi.org/10.1103/PhysRevB.41.9301), [Iglovikov, Khatami and Scalettar, geometry dependence](https://doi.org/10.1103/PhysRevB.92.045110), [Rombouts, Heyde and Jachowicz, continuous-time fermion Monte Carlo](https://doi.org/10.1103/PhysRevLett.82.4155). These give context. The specified continuous optimal-control problem comes from our own research.
