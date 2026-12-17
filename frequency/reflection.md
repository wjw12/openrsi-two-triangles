# A Gaussian improvement from time reflection

The basic [frequency test](frequency.md) loses information about the time asymmetry of the fields. Near equality the controls would have to concentrate in a single first harmonic, almost even about a common origin. The same solution cannot then pass a second test using time reflection. In the notation of that proof,

$$
 I_G\ge 1.027\,\pi^2/2>5.068 .
$$

## Setup and a concentration estimate

Take a control of Gaussian action at most $(1+\delta)\pi^2/2$ where $\delta=27/1000$. If it gives a negative product, scale down to an imaginary multiplier as in the frequency proof. Use $\tau=2\pi t/T$, $T=3$, and denote the scaled control in this coordinate by $V=Tu/(2\pi)$. Write $V_k$ for its vector Fourier coefficients on $[0,2\pi]$, normalized by the interval length. With $\alpha=1/4$ and $\kappa=\alpha(1-\alpha)=3/16$, Parseval gives

$$
 \sum_{k\ge1}|V_k|^2/(2\kappa)\le 1+\delta.
 \tag{1}
$$

Indeed the cost of $u$ is $(2\pi^2/T)(|V_0|^2+2\sum_{k\ge1}|V_k|^2)$. Choose the time origin to make $\Re V_1$ and $\Im V_1$ orthogonal with the former at least as long. This just diagonalizes their real two-by-two Gram matrix. Cyclic shifts preserve the multipliers by conjugacy for periodically extended integrable generators. Set

$$
 s=|\Re V_1|^2/(2\kappa),\quad
 o=|\Im V_1|^2/(2\kappa),\quad
 h=\sum_{k\ge2}|V_k|^2/(2\kappa).
$$

For any real scalar $L^2$ gauge $c(\tau)$ put $w=V-c\mathbf1$. As in the frequency proof the shifted system has a solution

$$
 y'=(C+\mathrm{diag}\,w)y,\qquad y(2\pi)=i y(0),
$$

with $C$ a constant Hermitian matrix. Both $C$ and $y$ may change with the gauge. The solution is bounded by integrability of the generator, so its derivative belongs to $L^2$. Decompose $y=\sum_{n\in\mathbb Z}y_n e^{i(n+\alpha)\tau}$ and put $d_n=|n+\alpha|$, $z_n=\sqrt{d_n} y_n$. As in the imaginary-part test of the frequency proof the two sums $\sum_{n\ge0}|z_n|^2$ and $\sum_{n<0}|z_n|^2$ agree. Normalize each to one. On site $i$ set $p_n=z_{n,i}$, $q_m=z_{-1-m,i}$ for $n,m\ge0$, suppressing i. The sum over sites of the absolute values of the following cross terms is at least one:

$$
 \sum_{n,m\ge0}\frac{\overline{p_n}q_m\, w_{n+m+1,i}}{\sqrt{(n+\alpha)(m+1-\alpha)}} .
$$

For any site let $a_i=|w_{1,i}|^2/\kappa$ and $b_i=\sum_{k\ge2}|w_{k,i}|^2/\kappa$. By the coefficient formula for $[k]F$ in the frequency proof, $\kappa [1]F=1$ and $\kappa [k]F\le\eta=22/35$ for $k\ge2$ (its value at 2). By Cauchy–Schwarz over all entries except $(0,0)$ the absolute cross term is at most

$$
 \sqrt{a_i}\,|p_0 q_0|+\sqrt{\eta b_i}
 \sqrt{\|p\|^2\|q\|^2-|p_0 q_0|^2}.
 \tag{2}
$$

All manipulations follow by Fourier truncation in $H^1$ and the displayed square-sum bound.

## First gauge, bounding the odd and higher harmonics

At $k=1$ choose $c_1$ to be the center of the smallest disk enclosing the six complex entries of $V_1$. Its squared radius is at most $\kappa(s+o/3)$. To see this, the center lies in the convex hull of the boundary points, since otherwise moving it toward their hull reduces the radius. Thus there are probability weights $\mu$ supported on at most three such points with this barycenter, by planar convexity. The radius squared is the weighted variance. For $L=\mathrm{diag}(\mu)-\mu\mu^t$, one has $L\ge0$, $\mathrm{tr}(L)=1-|\mu|^2\le2/3$ and $\|L\|\le1/2$ since the variance of any real unit vector is bounded by its squared range divided by four. Use unit vectors in the directions of the real and imaginary columns (complete any zero column orthogonally). The weighted variance is thus bounded by $2\kappa((s-o)/2+2o/3)$.

At every $k\ge2$ center real and imaginary parts separately at the midpoints of their ranges over sites. This gives $b_i\le h$ since a squared half-range is at most half the sum of squares. In both gauges take conjugate negative frequencies and zero constant coefficient. These choices define real $L^2$ scalar functions by (1). Apply Cauchy–Schwarz to (2) and sum over sites to get $1\le\sqrt{s+o/3+\eta h}$. Consequently

$$
 \frac23 o+\frac{13}{35}h\le\delta,\qquad
 o+h\le\frac{35}{13}\delta<r^2,\quad r=27/100 .
 \tag{3}
$$

## Second gauge, bounding the high modes of the solution

Use separate midpoints also at frequency one. Then $a_i+b_i\le1+\delta$ and $\sum_{k\ge1}|\Im w_{k,i}|^2\le\kappa(o+h)$, with the first imaginary coefficient alone bounded in square by $\kappa o$. Applying Cauchy–Schwarz to (2) with first vector $(\sqrt{a_i},\sqrt{b_i})$ gives the site bound

$$
 \sqrt{1+\delta}\,\|q\|\sqrt{|p_0|^2+\eta\sum_{n\ge1}|p_n|^2}.
$$

Summing across sites by Cauchy–Schwarz shows $\sum_{n\ge1}|z_n|^2\le\delta/((1+\delta)(1-\eta))<r^2$. Exchanging the roles of $p,q$ gives $\sum_{n\le-2}|z_n|^2<r^2$ as well.

## The reflected equation

Define the unitary involution $R$ by $(Ry)_n=y_{-n}$ on quasiperiodic coefficients. It reflects the periodic part after dephasing by $e^{-i\alpha\tau}$. Test the equation against $Ry$ in the averaged complex inner product, taking imaginary parts. The derivative term equals

$$
 \Re\sum_n(n+\alpha)y_{-n}^*y_n=\alpha\sum_n y_{-n}^* y_n
 \ge 1-r^2-\frac{2r}{\sqrt{15}}>0.787 .
$$

Indeed the paired nonzero indices have $d_n d_{-n}\ge15/16$ and the positive-index part with $n\ge1$ has squared z-norm below $r^2$. The constant matrix and the even part of each real control commute with R, so their terms vanish. For each site the remaining term is bounded by the absolute quadratic form on the z coefficients of a real symmetric matrix with entries, up to an overall sign,

$$
 U_{mn}=\frac{\Im w_{-m-n,i}}{\sqrt{d_m d_n}} .
$$

This follows directly from convolution and taking the imaginary part, because the coefficient array is symmetric in $m,n$.

Split indices into low $\{0,-1\}$ and high (all others). The total low-low contribution in absolute value is at most

$$
 2\sqrt{o}+\sqrt{h/3}
 \le\sqrt{\delta(6+35/39)}<0.432 .
$$

The $00$ entry vanishes. Use the first imaginary coefficient for the off-diagonal, the second for the other diagonal and (3) for the last inequality.

For each site the low-high block has squared Hilbert–Schmidt norm at most $o+h$. In the sum of its entry squares the coefficient of $|\Im w_{k,i}|^2$ for each $k\ge1$, including both frequency signs, is at most

$$
 4(1/1.75+1/2.25)+(1/0.75)(1/1.75+1/4.25)<1/\kappa .
$$

Indeed in row 0 the maximum occurs at $k=2$ (at 1 only $n=1$ remains), and in row $-1$ at $k=3$ (at 1 and 2 only $n=2$ and 3 respectively remain). For the high-high block, fixing $-m-n=\pm k$ and applying Cauchy–Schwarz gives a coefficient at most

$$
 2\sum_{n\ {\rm high}}d_n^{-2}
 \le 2(1/1.25^2+1/1.25+1/1.75^2+1/1.75)<1/\kappa ,
$$

by integral comparison. Hence both block operator norms are below $r$, uniformly over the sites. The direct sum over sites has the same bounds. The low and high z-norms are at most $\sqrt2$ and $\sqrt2 r$, respectively. The entire right side is therefore bounded by

$$
 0.432+4r^2+2r^3<0.764 ,
$$

contradicting the derivative term. This excludes all negative histories of the assumed action. The constants use only rational operations and elementary comparisons by squaring, with $\pi>3.14159$ for the final display.
