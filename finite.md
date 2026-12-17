# A shape-independent bound at finite transition temperature

Use the assumptions and notation of the [angular calculation](README.md). This estimate uses the full zero-temperature equations at finite $x=T_c/P>0$. Here $x$ denotes the temperature ratio and $u$ the dimensionless gap, with $\eta$ used for the spectral angle. The [final test](#eliminating-the-gap-relaxation-rate) uses only $R/T_c$ and the normalized stiffness. It is uniform in the scattering shape and allows the shape to change along the approach to the edge. No rate of convergence uniform in shape is assumed.

## Formula

Measure energies in units of $P$. Write $u=\Psi/P>0$ for the root-mean-square gap, $r=R/P$ and
$$
d(x)=\psi(1/2+1/(2\pi x))-\log(1/(2\pi x)),\quad
B(z)=\frac{11z^2}{24\sqrt{1-2z^2}}+
\frac{\sqrt2}{4}\left(\frac58+\frac{155\pi}{256}\right)
\frac{z^3}{1-2z^2}.
$$
Let $z$ solve $B(z)=\min\{d(x),B(1/3)\}$ on $[0,1/3]$. The right side is positive by strict Jensen for the integral of $1/t$ on each interval centered at a half-integer with positive offset, or equivalently by the standard digamma series. $B$ is strictly increasing. Put
$$
H(z)= z^2(1-z)^2 [F(1/4+\sqrt2 z)+F(9/4+\sqrt2 z)],\qquad
K=\frac4{81}[F(1+\sqrt2/3)+F(9/4+\sqrt2/3)].
$$
Then
$$
\boxed{\quad G(R/T_c)^2 \ \ge\ \frac{\min\{H(z),K\}}{32x^2}.\quad}
$$
The right hand side is strictly positive. As $x\to0$, $d(x)\sim\pi^2 x^2/6$ and $z^2/x^2\to4\pi^2/11$. Thus its limit is the same sharp $\pi^2 [F(1/4)+F(9/4)]/88$. The finite-$x$ bound need not be sharp. The fixed-shape examples in the angular calculation establish sharpness of the limiting constant.

## Frequency-by-frequency estimate

For $t=\omega/P>0$ let $A=t+C$ in these units, so $C_2=1$. Write $\|v\|_A^2=\langle v,Av\rangle$, $f=\sin\eta$, $g=\cos\eta>0$, $h=1-g$, $f_0=u\phi/(1+t)$ and $e=f_0-f$. The physical Born equation is stationarity of
$$
\mathcal E=t\langle1-g\rangle-u\langle\phi f\rangle+
\tfrac12(\langle f,Cf\rangle+\langle g,Cg\rangle)
=\tfrac12(\|e\|_A^2+\|h\|_A^2-\|f_0\|_A^2).
$$
This stationary point minimizes the functional at the prescribed gap. Indeed the pair cost $1-ff'-gg'$ as a function of $f,f'$ has diagonal Hessian entries $g'/g^3,g/g'^3$ and determinant $[1-(gg'+ff')^2]/(gg')^2\ge0$. The $t$ term is strictly convex. The solution thus inherits reflection symmetry and changes sign in $f$ under $\pi/2$ rotation. The angular Hessian $J$ is positive and invertible at each $t>0$ since $g>0$ and the frequency term in the $f$ Hessian contributes at least $t$ in angular variables.

To see convergence of the response at small $t$, put $m=\min W>0$ in scaled units. The Born equation implies $g\ge [1+((\sqrt2 u+\langle W\rangle)/t)^2]^{-1/2}$, sufficient at each positive $t$. On perturbations $v$ odd under a rotation by $\pi$, the $f$-coordinate Hessian conjugated by $g$ gives
$$
\langle v,Jv\rangle\ge\left\langle v^2(t+m\langle g\rangle)/g\right\rangle.
$$
Indeed the part $W-m$ contributes a nonnegative form by convexity. The constant part has vanishing cross terms since $\langle gv\rangle=\langle fv\rangle=0$. The transformation of the Hessian uses stationarity of the full energy. The response numerator at each frequency is thus at most $v_F^2\langle g\rangle/(t+m\langle g\rangle)\le v_F^2/m$. This convergence argument is shape dependent. At high frequency $J\ge t$ and $f=O(t^{-1})$ suffice.

Where $\sqrt2 u<1+t$, compare with the trial $f=f_0$, $h_0=1-\sqrt{1-f_0^2}$. Put $D=\|f_0^2\|_A^2=u^4(3t/2+a/2)/(1+t)^4$, using $\phi^2=1+\cos4\theta$. Since $C$ has a nonnegative difference kernel, the Lipschitz constant for $y\mapsto1-\sqrt{1-y}$ on $[0,2u^2/(1+t)^2]$ bounds both the frequency and collision terms. Consequently
$$
\|e\|_A^2+\|h\|_A^2\le\|h_0\|_A^2
\le \frac{D}{4(1-2u^2/(1+t)^2)}.
$$

## The gap cannot be arbitrarily small at a given x

It suffices to consider $u\le1/3$. Vary the angle by $\delta\eta=f_0$. Stationarity gives
$$
\langle f_0,A e\rangle
=\langle f_0 h,A e\rangle+\langle f_0^2,A h\rangle-\langle f_0 e,A h\rangle .
$$
Multiplication by $f_0$ has operator norm on this energy space at most
$M=\sqrt2 u(1+t^{-1/2})/(1+t)$.
Indeed, split a difference of a product into the bounded factor times the difference of the test function and the test function times the difference of the factor. Use the triangle inequality on the direct sum of the frequency and difference spaces. In the second term use $|\phi(\theta)-\phi(\theta')|^2\le4(1-\cos(2(\theta-\theta')))$ and $C_2=1$. Its squared contribution is at most $2u^2\|v\|_2^2/(1+t)^2$, with $t\|v\|_2^2\le\|v\|_A^2$.

The subtracted gap equation therefore gives
$$
d(x)=\int_0^\infty\frac{\langle f_0,A e\rangle}{u^2}\,dt
\le \int_0^\infty \frac{D}{u^2}\left(
\frac1{2\sqrt{1-2u^2}}+\frac{M}{4(1-2u^2)}\right)dt
\le B(u).
$$
Here $2\|h\|_A\|e\|_A\le\|h_0\|_A^2$, $a\le4$, and the integrals of $(3t/2+2)/(1+t)^4$ and $(3t/2+2)(1+t^{-1/2})/(1+t)^5$ equal $11/12$ and $5/8+155\pi/256$. The low-frequency factor is integrable even when an angular mode relaxes arbitrarily slowly. We obtain $u\ge z$, also automatic if $u>1/3$.

## Current bound

The Hessian obeys $0<J\le A+\sqrt2 u$ as a form by $g\le1$, $|\phi f|\le\sqrt2$ and $\cos(\eta-\eta')\le1$. Invert the inequality and keep only the first and third cosine harmonics in the current formula. Both receive only the second harmonic of $f$ by the preceding symmetries. Normalizing by the average squared velocity gives
$$
G\ge\frac12\int_0^\infty\langle\phi f\rangle^2
\left[\frac1{t+r+\sqrt2 u}+\frac1{t+s+\sqrt2 u}\right]dt.
$$
Whenever $u/(1+t)\le1/3$, we have $|\langle\phi e\rangle|\le\|e\|_A/\sqrt{1+t}\le u^2/(1+t)^2$ by the trial estimate and $a\le4$. Thus $\langle\phi f\rangle\ge u[1-u/(1+t)]/(1+t)$ there.

Multiply by $r^2$. Replace $s$ by $r+2$ and then $r$ by $1/4$ for a lower bound, using monotonicity of $r^2/(t+r+b)$ for $b\ge0$. Restrict to $1+t\ge L=\max(1,3u)$ and substitute $1+t=L(1+y)$. With $w=u/L$ this gives
$$
r^2G\ge\frac{w^2(1-w)^2}{32}\left[
F(1-3/(4L)+\sqrt2 w)+F(1+5/(4L)+\sqrt2 w)\right].
$$
If $L>1$, bound the two arguments above by $1+\sqrt2/3$ and $9/4+\sqrt2/3$ to obtain $K/32$. Otherwise the bound is $H(u)/32$. For each $b>0$ and $y\ge0$, $w^2(1-w)^2/(y+b+\sqrt2 w)$ is increasing up to $1/3$ by its logarithmic derivative. Thus $H(u)\ge H(z)$ in the second case. Division by $x^2$ proves the bound.

## Eliminating the gap relaxation rate

Only $A_0=R/T_c$ is needed for a more conservative test. In this section $x=T_c/P$ remains unknown, $r=A_0 x$, and $x\ge 1/(4A_0)$. Let $b=B(1/3)$, $c=2\pi\exp[\psi(1/2)-b]$, and let $x_c$ be the unique positive solution of $d(x_c)=b$. The function $d$ increases strictly from zero to infinity. Indeed for $y>0$, $\psi'(y+1/2)=\sum_{k\ge0}(y+k+1/2)^{-2}<1/y$ by the midpoint inequality for a strictly convex function.

For every solution with $u\ge1/3$ we have
$$
d(x)\le\log L+b,\quad L=3u,\qquad L\ge c x.
$$
To prove this, first note $\langle\phi f\rangle\ge0$ by minimizing the angular functional against the reflected trial $-f$. Hence frequencies $0<t<L-1$ contribute at most $\log L$ to the gap subtraction. On the rest, repeat the trial and stationarity proof with $u/(1+t)\le1/3$. With $1+t=L(1+y)$, the factor $D\,dt/u^2$ is bounded by
$$
\frac19\frac{3y/2+2}{(1+y)^4}\,dy,
$$
since $3t/2+2=3L(1+y)/2+1/2$. The multiplier bound $M$ is at most $\sqrt2(1+y^{-1/2})/[3(1+y)]$. The same two integrals now give $b$. The lower bound on $L$ follows from $\psi(1/2+1/(2\pi x))\ge\psi(1/2)$.

Return to the current estimate just before minimizing over $r$. Replace $s$ by $r+2$ and scale by $L$ as above, keeping $A_0$ fixed. Then
$$
G A_0^2\ge\frac{A_0^2 w^2(1-w)^2}{2}
\left[F(1+(r-1)/L+\sqrt2 w)+F(1+(r+1)/L+\sqrt2 w)\right].
$$
When $u\ge1/3$, $w=1/3$ and both arguments are at most $2+\sqrt2/3+A_0/c$. A lower bound in this case is therefore
$$
Q_\infty=\frac{4A_0^2}{81}F(2+\sqrt2/3+A_0/c).
$$

Otherwise $L=1$ and $x\le x_c$. Cover $[1/(4A_0),x_c]$ by any finite partition, omitting this case when the interval is empty. For each closed cell $[p,q]$ use the lower gap bound $z_p=B^{-1}(d(p))\le u$ and $r\le A_0 q$. The same monotonicity in the gap as in the current proof yields
$$
Q_{p,q}=\frac{A_0^2 z_p^2(1-z_p)^2}{2}
\left[F(A_0 q+\sqrt2 z_p)+F(A_0 q+2+\sqrt2 z_p)\right].
$$
Use a singleton cell for an interval of zero length. **The minimum of $Q_\infty$ and all $Q_{p,q}$ bounds $G A_0^2$ from below.** No pair relaxation rate or clean pairing temperature enters this prescription.

The bound tends to the same sharp constant when $A_0\to\infty$ if the maximum $q/p$ tends to one. Indeed $Q_\infty$ grows linearly, as does the lower estimate for cells whose left endpoints stay bounded away from zero, by $F(t)\sim1/t$. For $p\to0$, $z_p/p\to2\pi/\sqrt{11}$. If $A_0 p\to\infty$ the cell value again diverges. Along a subsequence with $A_0 p\to r_*<\infty$, the limit is $2\pi^2r_*^2[F(r_*)+F(r_*+2)]/11$, minimized at $r_*=1/4$. The leftmost cell realizes that limit. Actual solutions approach it by first taking the edge at fixed wrapped-normal shape and then narrowing the angular width. This proves asymptotic sharpness for a test requiring only the normalized stiffness and the elastic transport width divided by the transition temperature.

## Using measurement intervals

Suppose independent bounds for a sample give $0<R/T_c\le A_{\rm hi}$ and $G\le G_{\rm hi}$. Compute $Q$ as the partition minimum at $A_{\rm hi}$. Then a necessary condition is
$$
G_{\rm hi}\ge Q/A_{\rm hi}^2 .
$$
To see this, use the same cells covering $[1/(4A_{\rm hi}),x_c]$, which include the entire small-gap range for any smaller ratio. In the inequality for $G$, replace $r$ by $A_{\rm hi}x$ before bounding each argument of $F$ from above. The large-gap argument also increases upon using $A_{\rm hi}$. This handles correlated errors as long as both upper bounds hold simultaneously.

For an elastic single Drude channel, $G=1/(\mu_0\lambda^2\sigma_0\Gamma_{\rm tr})$ in SI units by $\sigma_0=\epsilon_0\omega_p^2/\Gamma_{\rm tr}$. This alternative to the plasma frequency needs the extrapolated normal elastic conductivity of those carriers. A residual resistance ratio alone gives neither the elastic linewidth nor this normalized stiffness. An exclusion requires uncertainties in normalization, linewidth, transition, measurement model and numerics to fit within the observed discrepancy.

[finite.py](finite.py) implements the two formulas. The printed numbers in [finite.txt](finite.txt) are floating-point illustrations, without interval arithmetic. The last table evaluates the partition at two resolutions. The symbol X in that file denotes the finite product, not a limit. The first column of the first table is $T_c/P$, while the argument of transport_floor is $R/T_c$. For instance at $R/T_c=10$ the coarse partition gives approximately $0.119325$ for the product or $0.00119325$ for $G$. The modest size of the latter number limits the experimental power of a lower-bound test.
