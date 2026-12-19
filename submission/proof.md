# A rotated Fourier splitting for the Gaussian action and the gap

For [Physics Commons PC-90235](https://github.com/OpenRSI-Foundation/physics-commons/issues/2385), we prove
$$
                I_G\ \ge\ \frac{36}{5}=7.20,
       \qquad I_G-I_P\ \ge\ \frac{13}{20}=0.65 .
$$
These improve the bounds $7\pi^2/12$ and $0.501789$ of [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/2510). Neither action is bracketed to width 0.10 here.

The idea is to change the Fourier splitting itself. Mixing modes $+1$ and $-1$ of the periodic part of the solution leaves an orthogonal splitting. The derivative still has opposite definite compressions to the two subspaces. This yields a single weighted norm test that can penalize one direction of the first harmonic less than the other. A choice from four rotations suffices for the Gaussian bound. A fifth rotation and a different treatment of the contacts give the gap.

## 1. From a strict negative history to an imaginary multiplier

We recall [Wang's reduction](https://github.com/wjw12/openrsi-two-triangles/blob/b9b6244bb91f04a35ecc4ff9ab052bc39b0d3dbb/frequency/frequency.md). Use the real symmetric matrix $K$ with $-1$ on the edges of triangles $123,456$, entries $-.7,-.4,-.2$ on $14,25,36$, and zeros elsewhere. For real controls $v$ on $[0,3]$ let
$$
 X_\pm'=(-K\pm\operatorname{diag}v)X_\pm,\qquad X_\pm(0)=I,
 \qquad c_j(X)=[z^j]\det(I+zX).
$$
The infima are over integrable controls giving $c_2(X_+(3))c_4(X_-(3))<0$ and finite respective action
$$
 A_l(v)=\int_0^3\sum_i l(v_i)\,dt,
 \qquad l_G(x)=x^2/2,\quad l_P(x)=x\operatorname{arsinh}x-\sqrt{1+x^2}+1.
$$
For both claims it suffices to work with any strict history of finite Gaussian action. The existence of such histories is supplied by the [proposal's witnesses](https://github.com/wjw12/openrsi-two-triangles/blob/b9b6244bb91f04a35ecc4ff9ab052bc39b0d3dbb/README.md).

Complementation gives $c_4(X_-)=\det(X_-)c_2(X_-^{-T})$, with positive determinant and generator $K+\operatorname{diag}v$ for $X_-^{-T}$. Thus one evolution with constant real symmetric drift $\pm K$ and control $\operatorname{diag}v$ has negative $c_2$. It has an eigenvalue with negative real part at the endpoint, since otherwise all the real linear and conjugate quadratic factors of the determinant polynomial have nonnegative coefficients. Scale the control from zero, where all eigenvalues are positive. By continuity of the endpoint and its eigenvalue multiset and invertibility, there is an eigenvalue $iR$, $R>0$, at some scale $0<\sigma<1$.

Set $\tau=2\pi t/3$, $V=3\sigma v/(2\pi)$ and take normalized Fourier coefficients in $\tau$. Define
$$
 \kappa=3/16,\qquad b_{ik}=\widehat V_{ik}/\sqrt\kappa\quad(k\ge1),\qquad
 E(b_i)=\sum_{k\ge1}|b_{ik}|^2 .
$$
Time translation of the periodic control preserves multipliers by conjugation. We can also subtract any common real scalar $L^2$ field from $V$ since this rescales the multiplier by a positive factor. Write $w$ for the field after subtraction. Removing the new log modulus per unit angle from the constant drift gives a nonzero solution
$$
 y'=(C+\operatorname{diag}w)y,\qquad y(2\pi)=iy(0),
$$
where $C$ is constant Hermitian. In particular the positive-frequency sequences $a_i=\widehat w_{i,k}/\sqrt\kappa$ may be $b_i-b_*$ for any common square-summable complex sequence $b_*$. Negative frequencies are fixed by reality.

## 2. Rotation and weighted norm test

Write $y=\sum_n y_n e^{i(n+1/4)\tau}$ and let $D$ be diagonal with entries $n+1/4$. A solution is bounded and hence in $H^1$. Fix a parameter $t_0$ and let
$$
 c=\frac{1-t_0^2}{1+t_0^2},\quad s=\frac{2t_0}{1+t_0^2},\quad
 p=c e_1+s e_{-1},\qquad q=-s e_1+c e_{-1},
$$
where $e_n$ denotes the $n$th Fourier basis element. Split into the orthogonal subspaces with respective bases
$$
 \mathcal P=(e_0,p,e_2,e_3,\ldots),\qquad \mathcal Q=(q,e_{-2},e_{-3},\ldots).
$$
The compression $D_P$ of $D$ to $\mathcal P$ and the compression $D_Q$ of $-D$ to $\mathcal Q$ are positive diagonal, with entries $A=5/4-2s^2$ at $p$ and $B=3/4-2s^2$ at $q$ in all choices below.

Let $J$ be $+1$ on $\mathcal P$ and $-1$ on $\mathcal Q$. Take imaginary parts after testing the equation against $Jy$, using conjugation in the first argument. The derivative contributes the quadratic form of $(JD+DJ)/2$, precisely $D_P\oplus D_Q$. The constant matrix commutes with $J$. For a site with multiplication operator $W$ by $w_i$, only the cross terms contribute, bounded by
$$
 2\|D_P^{1/2}y_P\|\,\|D_Q^{1/2}y_Q\|\,
 \|D_P^{-1/2} W_{PQ}D_Q^{-1/2}\| .
$$
Consequently at least one site must have the last norm at least one. This reasoning is valid by Fourier truncation in $H^1$, which gives uniform convergence and hence $L^2$ convergence after multiplication. The following Hilbert–Schmidt estimate gives the bounded extension of the weighted block.

Suppress the site index. Write $a_k$ for its centered positive coefficients in units of $\sqrt\kappa$. For positive numbers $r,w_0$ put $r_1=r$ and $r_k=w_0$ for $k\ge2$. Define
$$
 D(k)=\kappa\left[\frac1{A(k+3/4)}+\frac1{B(k+5/4)}\right],\qquad
 T(k)=\frac3{4k-1}+\sum_{j=2}^{k-2}\frac3{(4j+1)(4k-4j-1)} .
$$
The squared Hilbert–Schmidt norm is bounded by
$$
 L(\Re a_1)^2+U(\Im a_1)^2+\sum_{k\ge2} H_k |a_k|^2,                  \tag{1}
$$
where
$$
\begin{aligned}
 L,U&=\tfrac{3}{4B}(c\mp s)^2+(1+1/r)s^2 D(1),\\
 H_2&=T(2)+\kappa/(AB)+(1+1/w_0)s^2 D(2),\\
 H_k&=T(k)+(1+r_{k-2})c^2D(k-2)+(1+1/w_0)s^2D(k)\quad(k\ge3).
\end{aligned}
$$

To verify this, the $e_0,q$ entry uses $c a_1-s\bar a_1$. The $p,q$ entry uses $c^2 a_2-s^2\bar a_2$, bounded by $|a_2|$. In both statements we suppressed the common factor $\sqrt\kappa$ and the derivative denominators. The remaining unrotated entries $e_0,e_{-j}$ and $e_i,e_{-j}$ for $i,j\ge2$ give $T(k)$ at frequency $k$. For $p,e_{-k-1}$ and $e_{k+1},q$ the numerators are $c a_{k+2}\pm s a_k$ with the same convention. Bound their squares by
$$
 (1+r_k)c^2|a_{k+2}|^2+(1+1/r_k)s^2|a_k|^2 .
$$
The sum of the two squared prefactors is $D(k)$. This accounts for the full block.

In particular $H_k\le H_4$ for $k\ge4$. Indeed $D(k)$ decreases. For $k\ge3$,
$$
 k T(k)/\kappa=4k/(k-1/4)+
 \sum_{j=2}^{k-2}\left(\frac1{j+1/4}+\frac1{j-1/4}\right).
$$
The increment to the next index is at most $2/(k-1-1/4)<4/(k-1/4)\le T(k)/\kappa$, proving decrease. At $t_0=0$ we may directly use $L=U=1$ and the exact squared coefficients
$$
 F_k=\frac{\kappa}k\sum_{j=0}^{k-1}\left(\frac1{j+1/4}+\frac1{j+3/4}\right)
$$
by summing the unrotated block. These decrease with $k$.

## 3. Four rotations prove the Gaussian bound

Choose a time origin making $(\Re b_{i1})_i$ and $(\Im b_{i1})_i$ orthogonal real vectors, in decreasing order of lengths, by diagonalizing their Gram matrix. Denote their squared lengths by $X,Y$, and set $Z=\sum_i\sum_{k\ge2}|b_{ik}|^2$.

The first coefficients in the plane with coordinates multiplied by $\sqrt L,\sqrt U$ fit in a disk of squared radius at most
$$
 \tfrac12\max(LX,UY)+\tfrac16\min(LX,UY).
$$
Indeed the center of the minimum enclosing disk is in the convex hull of the contacts, by moving it toward that hull if necessary. It is a convex combination of at most three contacts by planar convexity. For the resulting probability vector $\mu$, the squared radius is the sum of the two coordinate variances. The matrix $\operatorname{diag}(\mu)-\mu\mu^t$ is positive with trace at most $2/3$ and norm at most $1/2$, since the squared range of a unit vector is at most two and its variance at most one quarter the squared range. Apply these two bounds to the orthogonal coordinate vectors. Zero coordinates pose no problem. For higher harmonics center each real and imaginary part at its midrange. Each centered square is at most half the sum of the original squares over sites. These choices give one legitimate common scalar subtraction.

Thus, with $M=.6853$, it suffices to have $H_2,H_3,H_4\le M$ and
$$
 \max\{L(1-z)+Uz/3,\ Uz+L(1-z)/3\}\le M,
 \qquad z=Y/(X+Y) .
$$
When $X+Y=0$ use $z=0$. In (1) every site is then bounded by $M(X+Y+Z)/2$. Set $r=17/20$, $w_0=33/20$.

| interval for $z$ | $1000t_0$ |
|---|---:|
| $[0,.31]$ |108|
| $[.31,.39]$ |65|
| $[.39,.45]$ |35|
| $[.45,.50]$ |10|

These rational inequalities follow by substitution, checking only the endpoints for each affine function. At least one site must reach one, so $X+Y+Z\ge 2/M$. Parseval gives
$$
 A_G(v)\ge A_G(\sigma v)\ge (\pi^2/4)(X+Y+Z)\ge\pi^2/(2M)>7.20.      \tag{2}
$$

## 4. Two affine site estimates for the action gap

Use the Hilbert norm
$$
 \|b_i\|_*^2=|b_{i1}|^2+.75|b_{i2}|^2+.60|b_{i3}|^2+.48\sum_{k\ge4}|b_{ik}|^2 .
$$
On site $i$ let $f=\sigma v_i$ in physical field units as a function of angle. Write $\langle\cdot\rangle$ for the period average. Put $g(x)=x-l_P(\sqrt{2x})$ on $x\ge0$. Then
$$
 g'(x)=1-\frac{\operatorname{arsinh}\sqrt{2x}}{\sqrt{2x}},\qquad
 g''(x)=\int_0^1\frac{t^2\,dt}{(1+2xt^2)^{3/2}} .
$$
Thus $g$ is nonnegative and increasing, and its positive second derivative is decreasing. We prove
$$
 3\langle g(f^2/2)\rangle\ge
 \max\{P\|b_i\|_*^2-Q,\ R\|b_i\|_*^2-S\},
 \qquad (P,Q,R,S)=(.461,.204,.303,.077).                            \tag{3}
$$
This refines the second-harmonic tangent in [Zhang and Cui, Section 6](https://github.com/DelicateNorman/pc-90235/blob/40a4268da2e5c7d1330af0aa804cc83b9dc06caa/submission/proof.md).

Use the two rows below, independently shifting this site's Fourier expansion to make the first coefficient real. This shift is only for proving the site inequality and does not change its two sides.

| $a$ | $b$ | $\lambda$ | $x_0$ | $y$ | $m$ |
|---:|---:|---:|---:|---:|---:|
|.175|.035|.187|.88|1.2|.10|
|.115|.023|.123|.48|.64|.15|

Let $q=a+b\cos 2\tau$. Since $g''(y)\ge m$ and $g'(y)>a+b$, Taylor's inequality on $[0,y]$ and completion of a square give, for every $x\ge0$,
$$
 g(x)\ge q x +g(x_0)-q x_0-(q-g'(x_0))^2/(2m).
$$
For $x>y$ the difference $g(x)-q x$ is increasing. The averaged penalty multiplied by three is therefore at most
$$
 3\left[a x_0-g(x_0)+\frac{(a-g'(x_0))^2+b^2/2}{2m}\right],
$$
bounded by $Q,S$ in the two rows respectively.

Write $u_0=\widehat f_0/\sqrt2$, $u_j=\widehat f_j$ for $j\ge1$. The quadratic term equals
$$
 \langle q f^2/2\rangle =
 a\sum_{j\ge0}|u_j|^2+
 b\left(\frac{u_1^2}{2}+\sqrt2\,u_0\Re u_2+
 \sum_{j\ge1}\Re(\bar u_j u_{j+2})\right).
$$
By Parseval and Cauchy–Schwarz this formula holds for $L^2$ histories. Subtract $\lambda$ times the weighted sum of squares of the positive coefficients with weights $1,.75,.60,.48,\ldots$. For the edges $j,j+2$ with $j\ge4$, use $2|u_j u_{j+2}|\le |u_j|^2+|u_{j+2}|^2$. Write
$$
 D=a-.48\lambda-b/2,\quad
 B_3=a-.60\lambda-b^2/(4D),\quad
 B_2=a-.75\lambda-b^2/(4D)-b^2/(2a).
$$
The remaining coefficients on 4 and 5 are at least $D$, those on higher indices are at least $D-b/2\ge0$. Completing squares in $u_4,u_5,u_0$ leaves lower diagonal bounds $B_2\ge0$ and $B_3>0$ on 2 and 3. Finally complete the square in $u_3$, leaving $a+b/2-\lambda-b^2/(4B_3)\ge0$ on 1. All these comparisons are rational. Since $u_j=(2\pi/3)\sqrt\kappa\,b_{ij}$ up to the time shift, the lower bound for $3\langle q f^2/2\rangle$ is $(\pi^2\lambda/4)\|b_i\|_*^2$. Its coefficient is at least $P,R$ respectively. This proves (3).

## 5. A third site or a large pair

Use the minimum enclosing ball of the six histories $b_i$ in the real Hilbert geometry of $\|\cdot\|_*$, as in [the contact method](https://github.com/OpenRSI-Foundation/physics-commons/issues/2510) but with the weights of Section 4. Its squared radius $E$ is at least one by the unrotated test. Indeed $F_1=1$, $F_2\le.75$, $F_k\le.48$ for $k\ge3$ by the formula in Section 2, and the center can be subtracted. Let $z$ be the norm of the center $b_*$. Existence follows by working in the finite-dimensional affine span. Choose a minimal set of contacts expressing that center as a convex combination. Each positive coefficient is at most $1/2$ since the contact vectors from the center have equal length and their weighted sum vanishes. Thus there are at least two contacts. The two largest squared norms among them have average at least $E+z^2$, the weighted average. They contribute at least $2P(E+z^2)-2Q$ to the gap by (3). This uses monotonicity of $g$ since the original controls were scaled down by $\sigma$.

Set $L_0=.864$, $U_0=1.188$. If $E\ge1/L_0$ the two contacts already contribute more than .65. Suppose $1\le E<1/L_0$ and write $x=E-1$. We show that a third site has norm at least
$$
       \min\{d,(a-b x-z)_+\},\qquad
        d=.917,\quad a=.981,\quad b=.427 .                            \tag{4}
$$
With three or more chosen contacts this follows from the triangle inequality $\|b_i\|_*\ge\sqrt E-z$ for every contact, and nonnegativity. For two chosen contacts they are antipodal. Shift the common time origin to make the first harmonic of their difference real. The ball geometry is unchanged.

Use (1) with $t_0=.04$, $r=w_0=.18$. Its upper weights for the real first component, imaginary first component, and harmonics 2, 3 and 4+ are respectively
$$
 L_0,\quad U_0,\quad .75L_0,\quad .60L_0,\quad .48L_0.
$$
Here each stated weight bounds the corresponding one from above. Call the norm with these coefficients of the squares $\|\cdot\|_\circ$. It satisfies $\|v\|_\circ\le\sqrt{U_0}\|v\|_*$, with the stronger factor $\sqrt{L_0}$ when the first coefficient is real. At the old center both chosen contacts thus have new distance at most $\sqrt{L_0 E}<1$.

Move the center along the segment toward zero a distance in the old norm up to
$$
 \min\{z,\ (1-\sqrt{L_0 E})/\sqrt{U_0}\}.
$$
For distances strictly below the second entry the chosen pair remains strictly within the new unit ball, so by the rotated test another site must have new distance at least one. When $z=0$ just use distance zero. Taking limits at the endpoint using finiteness, some third site must have old norm at least
$$
 \max\left\{0,\min\left\{1/\sqrt{U_0},\ 
          (2-\sqrt{L_0 E})/\sqrt{U_0}-z\right\}\right\}.
$$
Equation (4) follows from $\sqrt{1+x}\le1+x/2$ and the rational comparisons in the replay.

Thus the gap on this history is at least
$$
 2P(1+x+z^2)-2Q+R\min\{d^2,(a-bx-z)_+^2\}-S .
$$
With $d^2$ selected this exceeds .65 even at $x=z=0$. With the other term selected the expression using that term is nondecreasing in $x\ge0$ because $2P\ge2Rba$. At $x=0$ its minimum over $z\ge0$ is $2P-2Q-S+2PRa^2/(2P+R)>.65$. All other sites have nonnegative gap.

For every strict control of finite Gaussian action the jump action is finite because $l_P\le l_G$, and is at least $I_P$. Taking a Gaussian minimizing sequence gives the claimed separation. No restriction on controls entering the jump infimum is needed.

## 6. Exact arithmetic

Run from the root of the materials with assertions enabled.

~~~sh
python3 -IBS submission/verify.py
~~~

The [recorded output](../check_output.txt) gives coefficient upper bounds in millionths. The comparisons use exact fractions throughout. The lower bound $\pi>3.14159$ follows from the alternating arctangent series in Machin's formula. To check the two tangent rows, bracket each square root to width $10^{-14}$ using integer square root. For $v=\sqrt{2x}$ use
$$
 \operatorname{arsinh}v=2\operatorname{artanh}h,\qquad
 h=v/(1+\sqrt{1+2x}).
$$
Evaluate positive terms through degree 39 on both bracket endpoints and add $2h^{41}/(41(1-h^2))$ on the upper one. Use $g''(x)=(\operatorname{arsinh}v-v/\sqrt{1+2x})/v^3$ for positive $x$. The calculation also verifies the affine slopes, center shift and final minimum. The proof takes no temporal cutoff, amplitude bound, or sampling approximation.
