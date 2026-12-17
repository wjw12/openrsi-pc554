# The weak transport scattering limit

Under the [same assumptions](README.md), there is a second lower bound useful when $A_0=R/T_c$ is small. It tends to **one for $G$ itself** as $A_0\to0$, uniformly even if the deflection law changes. No bound on $\langle W\rangle/R$ is required. Together with the [integrated upper bound](upper.md), this proves uniform convergence.

## Formula

Use $b,c,x_c$ from the [gap estimate](finite.md#eliminating-the-gap-relaxation-rate). For $0<A_0<1/(4x_c)$ put $\alpha=3A_0/c$. For any $z>0$ define
$$
D(z)=\left\langle(z^2+\phi^2)^{-1/2}\right\rangle,\qquad
G\ \ge\ \frac{z}{z+\alpha}\left[1-zD(z)-
\sqrt{\frac{4\alpha D(z)}{z\sqrt{z^2+2}}}\right].
$$
Use zero if the expression is negative or the stated condition on $A_0$ fails. Take the larger of this bound and $Q(A_0)/A_0^2$ from [the partition argument](finite.md). Choose $z=\alpha^{1/3}$ for the limit. The first subtraction tends to zero by dominated convergence and the second by $D(z)\le1/z$. The expression approaches one. For a quantitative version take $z=(\alpha/\log(1/\alpha))^{1/3}$ at sufficiently small $\alpha$. Since the nodes are simple, $D(z)=O(1+|\log z|)$ by direct integration near them. Thus $0\le1-G=O(\alpha^{1/3}\log(1/\alpha)^{2/3})$ uniformly in shape. No optimality is claimed for this rate.

## A response estimate from a frequency derivative

Return to dimensional positive frequency $\omega$ and the angle $\eta$ at fixed gap amplitude $\Psi$. Write $w=-\partial_\omega\eta$ and $\bar g=\langle g\rangle$. Differentiating the stationary equation gives
$$
Jw=f,\qquad \bar g'=\langle f w\rangle=\langle w,Jw\rangle\ge\omega\langle w^2\rangle.
$$
For rigor at each positive frequency the stationary angle is continuous by the Born equation and smoothing by convolution. The linearization is multiplication by the strictly positive local norm of $(\omega+W*g,\Psi\phi+W*f)$ minus a compact integral operator on continuous functions. The $L^2$ lower bound on $J$ from [convexity](finite.md#frequency-by-frequency-estimate) rules out a kernel, so the inverse exists there too by Fredholm theory. This justifies implicit differentiation. In particular $\bar g$ increases and tends to one at infinity.

Use $v=v_F\cos\theta$. Both $f,w$ change sign under a quarter turn, so $\langle v^2 f w\rangle=\langle v^2\rangle\bar g'$. The difference between two quadratic forms is exactly
$$
\langle vw,J(vw)\rangle-\langle v^2w,Jw\rangle
=\frac12\iint W(\theta-\theta')\cos(\eta-\eta') w(\theta)w(\theta')
(v(\theta)-v(\theta'))^2\,d\mu\,d\mu',
$$
where $d\mu=d\theta/(2\pi)$. Bound the product in absolute value by the mean of the two squares. By symmetry one may keep just $w(\theta)^2$. Averaging the velocity difference squared over the four simultaneous quarter turns gives $v_F^2(1-\cos(\theta-\theta'))$. This bounds the right hand side above by $R\langle v^2\rangle\langle w^2\rangle$. Use Cauchy–Schwarz with $J$ and its inverse, testing the current source $vf$ against $vw$. Then
$$
\frac{\langle vf,J^{-1}(vf)\rangle}{\langle v^2\rangle}
\ \ge\ \frac{\bar g'}{1+R/\omega},\qquad
G\ \ge\ \frac{z}{z+R/\Psi}\left[1-\bar g(z\Psi)\right].
$$
For the second inequality simply integrate over $\omega\ge z\Psi$. The first holds at every frequency.

## Controlling the missing low frequencies

At $\omega=z\Psi$ take the clean trial vector $n_0=(\phi,z)/\sqrt{z^2+\phi^2}$ and the solution $n=(f,g)$. Divide the angular functional by $\Psi$. The clean energy difference is $\langle\sqrt{z^2+\phi^2}|n-n_0|^2\rangle/2$. The collision term is nonnegative. Comparing the minimum to this trial gives
$$
\tfrac12\left\langle\sqrt{z^2+\phi^2}|n-n_0|^2\right\rangle
\ \le\ \frac{\langle n_0,C n_0\rangle}{2\Psi}
\ \le\ \frac{R}{2\Psi}\left\langle|\partial_\theta n_0|^2\right\rangle
=\frac{2R}{\Psi z\sqrt{z^2+2}} .
$$
Here $C$ acts on each component. The middle inequality follows from $C_j\le j^2 R$ by $|\sin(jt)|\le |j\sin t|$ and Parseval. For the integral, $|\partial_\theta n_0|^2=4z^2(2-\phi^2)/(z^2+\phi^2)^2$. Use $\langle (z^2+\phi^2)^{-1}\rangle=1/(z\sqrt{z^2+2})$ by a tangent substitution and differentiate it with respect to $z^2$. Weighted Cauchy–Schwarz now yields
$$
\bar g(z\Psi)\le zD(z)+\sqrt{\frac{4(R/\Psi)D(z)}{z\sqrt{z^2+2}}}.
$$
Finally $x=T_c/P\ge1/(4A_0)>x_c$. The small-gap case of the finite proof is impossible, and the large-gap estimate gives $3\Psi/P\ge cT_c/P$. Thus $R/\Psi\le\alpha$. For a positive bracket one can replace both occurrences of the unknown ratio by $\alpha$, proving the formula.

The same reasoning works with an upper bound on $A_0$ in its validity range. It uses only the stiffness normalization and the measured transport rate and transition. It does not guarantee that this is the best bound at a finite rate.

## Isotropic check of the weak limit

For constant scattering density $W=P=R$, the angular anomalous average vanishes by a quarter turn. Let $z$ be renormalized positive frequency in units of $\Psi$. Put $\rho=P/\Psi$, $g_0(z)=zD(z)$ and $A(z)=\langle\phi^2/\sqrt{z^2+\phi^2}\rangle$. The positive-frequency branch starts at $z_0>0$ where $D(z_0)=1/\rho$ and has
$$
\omega/\Psi=z-\rho g_0(z).
$$
This map increases strictly for $z\ge z_0$ by $D'<0$. In the odd current sector the isotropic convolution of any odd perturbation vanishes. Thus the current response before changing frequency variables is $g_0'(z)/\Psi$ by the fourfold symmetry. The gap subtraction and normalized stiffness become
$$
\begin{aligned}
d(T_c/P)&=-\log\rho-\left(\tfrac32\log2-\tfrac12\right)+
\int_0^{z_0} A(z)\,dz+\rho\int_{z_0}^\infty g_0'(z)A(z)\,dz,\\
G&=1-g_0(z_0)-\rho\int_{z_0}^\infty g_0'(z)^2\,dz .
\end{aligned}
$$
The constant follows by integrating $A$ to $Z$ and subtracting $\log Z$. The limit is $\log2-\langle\phi^2\log|\phi|\rangle$, using $\langle\phi^2\log|\phi|\rangle=(1-\log2)/2$ by differentiation of the cosine power integral. Near zero $g_0'$ grows at most logarithmically, by comparison to $D$, and $A$ is bounded. At infinity $g_0'=O(z^{-3})$. Thus as $z_0\downarrow0$, $\rho\to0$ gives $T_c/P\to\infty$ and $G\to1$. This supplies an actual approaching sequence.

[isotropic.py](isotropic.py) uses the complete elliptic integrals $K,E$ with parameter $m=2/(z^2+2)$. Then $D=2K(m)/(\pi\sqrt{z^2+2})$, $g_0'=2[K(m)-E(m)]/(\pi\sqrt{z^2+2})$ and $A=2\sqrt{z^2+2}\,E(m)/\pi-z^2D$. For $z<10^{-7}$ the code uses $D\simeq(\sqrt2/\pi)\log(4\sqrt2/z)$ to avoid underflow in the complementary parameter. For $z_0\le10^{-14}$ the integral below $z_0$ is neglected, with error at most $\sqrt2 z_0$. [The table](isotropic.txt) compares direct quadrature with a logarithmic low-frequency variable truncated below $\exp(-55)$ and a reciprocal high-frequency variable. Both share the angular formulas. This is a quadrature check only.

[clean.py](clean.py) maximizes the lower estimate over $z=\alpha^{1/3}2^{i/8}$ for $-42\le i\le42$, including the value used in the proof. [Examples](clean.txt) give the bound on $G$ itself. The estimate is conservative even for weak scattering. The original fifteen nonlinear comparisons lie outside the effective range of this particular lower estimate. The isotropic table includes a case in which it is active.
