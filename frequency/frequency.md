# Frequency bounds for reaching a negative projected trace

## Problem and claim

On six sites put $K_{ij}=K_{ji}=-1$ for each edge of (1,2,3) and (4,5,6), and $-0.7,-0.4,-0.2$ on (1,4), (2,5), (3,6), respectively. All remaining entries vanish. At $T=3$ take real integrable controls $v_i$ and define

$$
 X_\pm'=(-K\pm\mathrm{diag}\,v)X_\pm,\qquad X_\pm(0)=I,\qquad
 c_j(X)=[z^j]\det(I+zX).
$$

We bound the infimum of $\int_0^T\sum_i l(v_i(t))\,dt$ subject to $c_2(X_+(T))c_4(X_-(T))<0$ for $l_G(x)=x^2/2$ and $l_P(x)=x\,\mathrm{arsinh}(x)-\sqrt{1+x^2}+1$. Our conclusions are

$$
 I_G\ \ge\ \pi^2/2>4.9348,\qquad I_P>3.603.
$$

These bounds use only the constant real symmetric drift and diagonal controls. They cover short pulses and involve no time mesh. They leave an appreciable gap to the original feasible costs 17.198901701 and 13.964617021 in this problem.

## From a sign change to one scalar test

It suffices to prove uniform bounds for bounded controls. Truncate each component symmetrically at height $M$. The truncated controls converge in $L^1$, so the endpoint matrices converge by the integral equation and Grönwall's inequality. Strict negativity persists for sufficiently large $M$ and truncation can only decrease the two costs.

The determinant of each evolution is positive by the trace formula for the determinant. By complementation,

$$
 c_4(X_-)=\det(X_-)\,c_2(X_-^{-T}).
$$

Here $X_-^{-T}$ has generator $K+\mathrm{diag}\,v$. Thus the product test requires negative $c_2$ for one generator $A+\mathrm{diag}\,v$, $A=\pm K$. A real matrix whose eigenvalues all have nonnegative real parts has nonnegative determinant-polynomial coefficients. Indeed its conjugate pairs contribute quadratic factors with nonnegative coefficients and the real eigenvalues give nonnegative linear factors. This argument counts algebraic multiplicities and needs no diagonalizability.

Scale $v$ from zero to its full value. Initially all multipliers (endpoint eigenvalues) are strictly positive. Their minimum real part varies continuously as a function of scale. At some scale $0<s<1$ an eigenvalue is purely imaginary, and none can be zero. Complex conjugation allows the choice $i r$, $r>0$. Put

$$
 u=sv,\qquad c(t)=(\max_j u_j+\min_j u_j)/2,\qquad w_i=u_i-c.
$$

Removing $cI$ from the generator rescales all multipliers by the same positive factor. If $iR$ is the resulting imaginary multiplier, evolve an eigenvector and multiply the solution at time $t$ by $\exp[-t\log R/T]$. This produces a nonzero complex solution

$$
 y'=(C+\mathrm{diag}\,w)y,\quad C=A-I(\log R)/T,\quad y(T)=i y(0).
$$

The matrix $C$ is constant and Hermitian. At almost every time and for **any** index $i$, both costs satisfy

$$
 \sum_j l(v_j)\ge \sum_j l(u_j)\ge 2l((\max u-\min u)/2)\ge 2l(w_i).
 \tag{1}
$$

The second inequality uses the two extremal entries, evenness and convexity. When all entries agree the right side is zero.

Use $z=\exp(2\pi i t/T)$, with fractional powers taken along this time interval. Write $\alpha=1/4$ and $\gamma=1-\alpha=3/4$. Split the quasiperiodic Fourier expansion

$$
 y=y_++y_-,\qquad
 y_{+,j}=\sum_{n\ge0}a_{jn} z^{n+\alpha},\qquad
 y_{-,j}=\sum_{n\ge0}b_{jn} z^{-n-\gamma}.
$$

After removing $z^\alpha$, the bounded-control solution is periodic in $H^1$. The coefficients have finite second frequency moments and are absolutely summable by Cauchy–Schwarz. Set $P_j^2=\sum_n(n+\alpha)|a_{jn}|^2$ and $Q_j^2=\sum_n(n+\gamma)|b_{jn}|^2$. Integrate $y_+^*y'$ and $y_-^*y'$ and take imaginary parts. Each same-sign term on the right of the evolution is real by Hermiticity. The constant $C$ has no cross term by Fourier orthogonality. The two remaining cross terms are conjugates. Therefore

$$
 2\pi\sum_j P_j^2
 =2\pi\sum_j Q_j^2
 =\sum_j\int_0^T w_j\,\Im(\overline{y_{+,j}} y_{-,j})\,dt .
$$

Both sums of squares are positive. Since $\sum P_j Q_j\le\sum P_j^2$, for some fixed $j$ with $P_j Q_j>0$ the integral for that index is at least $2\pi P_j Q_j$. Consequently

$$
 \int_0^T w_j(t)\,g(t)\,dt\ \ge\ 2\pi,\qquad
 g(t)=\Re h(z),\qquad h(z)=z a(z)b(z),
 \tag{2}
$$

where the analytic factors $a(z)=\sum a_n z^n$ and $b(z)=\sum b_n z^n$ have coefficients $a_n=i a_{jn}/P_j$ and $b_n=\overline{b_{jn}}/Q_j$. In particular

$$
 \sum_{n\ge0}(n+\alpha)|a_n|^2=\sum_{n\ge0}(n+\gamma)|b_n|^2=1 .
$$

## A coefficient majorant

Let $F_\delta(z)=\sum_{n\ge0}z^n/(n+\delta)$ and $F=z F_\alpha F_\gamma$. For a series $f$ write $[k]f=[z^k]f$. Define $D=z(\sum(n+\alpha)|a_n|^2z^n)(\sum(n+\gamma)|b_n|^2z^n)$. Thus $D$ has nonnegative coefficients of total mass 1. Applying Cauchy–Schwarz to all index tuples of total degree $k$ in $h^m$, with weights the products of the $n+\delta$ factors, gives

$$
 |[k]h^m|^2\le ([k]F^m)([k]D^m).
 \tag{3}
$$

For $k\ge1$ the coefficients satisfy

$$
 [k]F=\frac1k\sum_{n=0}^{k-1}
 \left(\frac1{n+\alpha}+\frac1{n+\gamma}\right)
 \le\frac{16/3+2H_{k-1}}{k},
$$

with $H_j=\sum_{n=1}^j1/n$. The equality follows by splitting the product of denominators whose sum is $k$. In particular $[k]F\le16/3$ as the coefficients are averages of decreasing values. Write $\preceq$ for coefficientwise comparison and $L=-\log(1-z)$. The displayed upper bound is exactly $[k](L^2+2d L)$ for $d=8/3$. Hence $F\preceq L^2+2d L$.

## Gaussian cost

Let $\langle\cdot\rangle$ denote the time average. Since $h$ has only positive frequencies, Parseval and (3) imply

$$
 \langle g^2\rangle=\tfrac12\langle |h|^2\rangle\le 8/3 .
$$

Equations (1) and (2) with Cauchy–Schwarz imply $I_G\ge (2\pi)^2/(8T/3)=\pi^2/2$ at $T=3$.

## Jump cost

Set $H(x)=2e^{-d}\cosh\sqrt{d^2+x}=\sum_{m\ge0}c_m x^m$. All coefficients are positive. The majorant gives

$$
 H(F)\preceq H(L^2+2d L)
 =\frac1{1-z}+e^{-2d}(1-z).
$$

In particular $\sum_{m\ge1}c_m [k]F^m\le1$ for $k\ge1$. For real $p$ with $|p|<1$, use (3), then Cauchy–Schwarz in $m$ separately at each positive frequency. This gives

$$
 \left|[k]\exp(p h/2)\right|^2
 \le
 \left(\sum_{m\ge1} c_m [k]F^m\right)
 \left(\sum_{m\ge1}\frac{(p/2)^{2m}}{m!^2 c_m}\,[k]D^m\right).
$$

Sum in $k$ and include the constant coefficient 1. The mass of $D^m$ is 1 and $\exp(p g)=|\exp(p h/2)|^2$. Parseval, applied with both signs of $p$, now yields

$$
 \langle\cosh(p g)-1\rangle\le B(p)=\sum_{m\ge1}\frac{(p/2)^{2m}}{m!^2 c_m}.
$$

The series converges because $c_m\ge 2 e^{-d}/(2m)!$. The convex conjugate of $l_P$ is $\cosh x-1$ by differentiating. Equations (1) and (2) with Fenchel's inequality therefore imply for $0<p<1$

$$
 I_P\ge 4\pi p-2T B(p).
$$

For $p=47/100$ this exceeds $3.603$. The attached pure Python check uses exact rationals. For $1\le m\le6$ it keeps the terms $0\le j\le14$ in

$$
 c_m=2e^{-d}\sum_{j\ge0}\binom{m+j}{m}\frac{d^{2j}}{(2m+2j)!}
$$

and for $m\ge7$ uses $\binom{2m}{m}\le4^m$ to majorize the remaining sum in $B$ by $e^d p^{14}/(2(1-p^2))$. It bounds $e^d$ by a positive Taylor sum and geometric tail and uses the alternating arctangent series in Machin's formula to bound $\pi$ below. The proof and the check require neither a choice of time slices nor a bound on the original controls.

## Replay and context

Run **python check.py** with assertions enabled. The checker uses only the standard library. The two signs and controls refer to a finite projected trace. No conclusion about sign decay at a fixed physical coupling, sampling efficiency or a different projection follows.

For physical context see [Loh et al., Phys. Rev. B 41, 9301 (1990)](https://doi.org/10.1103/PhysRevB.41.9301) and [Iglovikov et al., Phys. Rev. B 92, 045110 (2015)](https://doi.org/10.1103/PhysRevB.92.045110). A related geometric method for cyclic complex trajectories appears in [Hörnedal and Sönnerborn, Physica Scripta 98 (2023)](https://doi.org/10.1088/1402-4896/acf8a2). The frequency and exponential-moment argument above is self-contained.
