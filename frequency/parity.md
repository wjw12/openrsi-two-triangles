# A stronger jump bound by separating even and odd powers

This refines the jump estimate in [the frequency proof](frequency.md). It keeps contributions of opposite parity apart in an analytic Fourier series and uses the same coefficient distribution in every power. The strengthened bound is

$$
 I_P>4.1536 .
$$

Use (1)–(3), $d=8/3$, $F$, $D$, $H$ and $c_m$ of the frequency proof. Let $p=565/1000$. For $m\ge1$ let

$$
 u_m=\begin{cases}
 R_m/(2m)!,& m\le6,\\
 M c_m,& m\ge7,
 \end{cases}\qquad
 M=.240,\qquad R=(.455,.550,.645,.605,.390,.415).
$$

These finite decimals are exact. For parity $j=0,1$ define

$$
 B_j(k)=\sum_{\substack{1\le m\le k\\m\equiv j\ (2)}}u_m[k]F^m,
 \qquad w_m=\frac{(p/2)^{2m}}{m!^2}.
$$

Pointwise $\cosh(p\Re h)=|\cosh(p h/2)|^2+|\sinh(p h/2)|^2$. Repeat the Cauchy–Schwarz step of the frequency proof at each positive coefficient of each of these two analytic functions, using the respective parity and weights $u_m$. Summing by Parseval yields

$$
 \big\langle\cosh(p g)-1\big\rangle
 \le \sum_{m\ge1}\frac{w_m}{u_m}\sum_{k\ge m}B_{m\bmod 2}(k)\,[k]D^m.
 \tag{4}
$$

The coefficients of $D^m$ sum to one. Put $t=[1]D\in[0,1]$. The mass at $k=m$ is exactly $t^m$ since $D$ starts in degree one. Let $A_m$ bound $B_{m\bmod 2}(m)$ above for $m\le6$, and $C_j$ bound $B_j(k)$ above for all $k\ge2$. The inner sum for $m\le6$ is at most

$$
 C_{m\bmod 2}+(A_m-C_{m\bmod 2})t^m .
$$

For $m\ge7$ use $\max(C_0,C_1)$. This treatment avoids maximizing every power at an unrelated frequency.

## Verifying the coefficients through infinity

The attached [parity.py](parity.py) uses the standard library and [check.py](check.py). Here are the details of its finite checks and tail proof. For $0\le a,b\le6$ write

$$
 T_{ab}(n)=[n]F_{1/4}^a F_{3/4}^b,\qquad
 S_{ab}(n)=\sum_{i=0}^n T_{ab}(i).
$$

Use $T_{00}(n)={\bf1}_{n=0}$. Applying $z\,d/dz$ and $(z\,d/dz+\delta)F_\delta=1/(1-z)$ gives, for $a+b>0$,

$$
 (n+(a+3b)/4)T_{ab}(n)=a S_{a-1,b}(n)+b S_{a,b-1}(n).
 \tag{5}
$$

An index below zero contributes zero. The checker forms successive terms with inclusive prefix sums, storing lower and upper integers in units of $10^{-24}$. All multipliers are nonnegative. Rounding the lower numerator division down and the upper one up propagates the bounds. For $k\ge m$ use $[k]F^m=T_{mm}(k-m)$.

With $N=65536$ the code verifies for every nonconstant table that $T_{ab}(n)\le T_{ab}(n-1)$ at $n=N-6$. Each table then stays nonincreasing. Indeed subtracting (5) at consecutive indices writes $T_{ab}(n)$ as a weighted average of its previous value and

$$
 aT_{a-1,b}(n)+bT_{a,b-1}(n)
$$

with respective weights $n-1+(a+3b)/4$ and 1. Once the average is no larger than the previous value, the second entry lies below or at the average. It will stay there if the second entry is nonincreasing, which follows by induction on $a+b$. Thus all six required powers have coefficients for $k>N$ bounded above by their respective coefficients at $N$.

For $1\le k\le6$ use the exact finite definition of $B_j$ with the table upper bounds for both parities. For $7\le k\le N$, since $[k]H(F)\le1$, use

$$
 B_j(k)\le M+\sum_{m=1}^6\left(
 {\bf1}_{m\equiv j\ (2)}u_m-M\underline c_m
 \right)T_{mm}(k-m).
$$

Here $\underline c_m$ is the same positive lower bound as in check.py, obtained by keeping fifteen terms in the series for $c_m$ and bounding $e^d$ above. The subtraction removes all six low powers from the tail allowance, irrespective of parity. Use the table's lower endpoint for a negative multiplier and upper endpoint otherwise. For $k>N$ allow the full $M$ for high powers, then add the same-parity low powers at $N$. The checker takes the maximum over all three ranges, excluding $k=1$ for $C_j$.

## Final scalar bound

For $7\le m\le14$ use $u_m\ge M\underline c_m$. For $m\ge15$ the sum of $w_m/u_m$ is at most $e^d p^{30}/(2M(1-p^2))$ by the central binomial bound of the frequency proof. For $m\le6$ subdivide $[0,1]$ for $t$ into 2048 equal intervals and use the larger endpoint for each positive coefficient of $t^m$ and the smaller for each negative one. The maximum of the 2048 resulting bounds plus the tail encloses (4) from above.

Running **python parity.py** with assertions enabled gives an upper estimate about $0.4910552835$ for (4) and a lower bound about $4.1536676959$ from $4\pi p-6\langle\cosh(pg)-1\rangle$. The assertion checks the stated $4.1536$ using rationals. Printed decimals only report the check. No cutoff of admissible controls, time resolution or maximal Fourier index is implicit in the result.
