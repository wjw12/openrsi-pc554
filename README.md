# A lower bound on d-wave stiffness from the elastic transport width

Jiewen Wang · Independent researcher

[Physics Commons, problem PC-554](https://openrsi.foundation/openrsi-physics/#commons/p/PC-554) asks how to separate pair breaking from loss of phase coherence. A lower limit on stiffness at given transition temperature and measured transport width would test whether pair breaking by itself suffices. Here is one such limit for a restricted homogeneous model. No sample is identified as violating it.

## Result

Let $G=\rho_s(0)/\rho_{\rm clean}$, the zero-temperature stiffness divided by its clean value for the same band. Let $2R$ denote the full normal-state elastic current relaxation rate in energy units. Use $\hbar=k_B=1$. Consider a single circular Fermi surface, constant speed, a weak separable $d_{x^2-y^2}$ pairing interaction, and nonmagnetic, elastic, self-consistent Born scattering. The angular scattering density is smooth, strictly positive, even and depends only on deflection. Include the response of the impurity self-energy in the current. Work in the wide-cutoff quasiclassical limit without localization, inelastic scattering, additional current renormalization, inhomogeneity or phase fluctuations. The measured transition is assumed to be the uniform mean-field instability.

**Observable consequence.** Put $A_0=R/T_c$. The results below give a shape-independent function $L$ with
$$
0<L(A_0)\le G\le1,\qquad
L(A_0)\to1\quad(A_0\to0),\qquad
A_0^2 L(A_0)\to0.1583841182\ldots\quad(A_0\to\infty).
$$
Use the larger of the [finite transport bound](finite.md#eliminating-the-gap-relaxation-rate) divided by $A_0^2$ and the [weak scattering bound](clean.md). The [integrated upper estimate](upper.md) uses the same self-consistent vertex. The [implementation](clean.py) gives a conservative numerical value at a specified ratio. The hypotheses allow the entire angular distribution of scattering to vary along a sequence.

Consequently, **if the normalized stiffness tends to zero**, then $A_0\to\infty$ and $\liminf A_0\sqrt G\ge\sqrt{0.1583841182\ldots}$. Indeed at any finite upper bound on $A_0$ there is a strictly positive common [floor on $G$](finite.md#using-measurement-intervals). Thus for $G\sim k T_c$ with $0<k<\infty$ at the boundary one needs $\liminf R/\sqrt{T_c}\ge\sqrt{0.1583841182\ldots/k}$. This is a necessary condition on the **elastic** width. The direction of a resistance trend alone cannot check it. The low-temperature limit of the stiffness is taken first for each sample.

## Sharp constant at the pair-breaking edge

At fixed angular shape, follow the continuous small-gap branch to the pair-breaking edge $T_c/P\to0$, where $P$ is the relaxation half-rate in the gap channel. Then

$$
X=\lim_{T_c/P\to0}G(R/T_c)^2
\quad\text{satisfies}\quad
X\ge\frac{\pi^2}{88}[F(1/4)+F(9/4)]
=0.1583841182\ldots,\qquad
F(z)=\frac{z-1-\ln z}{(z-1)^2},\quad F(1)=\tfrac12.
$$

The constant is optimal over shapes. The limiting coefficient $X$ has no finite upper bound over the same class, even fixing $R/P=1$. For isotropic Born scattering $X=2\pi^2/5=3.9478417604\ldots$. Thus the allowed lower edge can fall almost 25-fold below a point-scatterer calculation. We also give sharp bounds conditioned on $R/P$.

**Finite transition temperature.** The [nonlinear bound](finite.md#eliminating-the-gap-relaxation-rate) gives a strictly positive lower bound $Q(A_0)$ on $G A_0^2$ at every $A_0=R/T_c>0$, without measuring $P$, the angular shape or the clean transition temperature. Its limit as $A_0\to\infty$ is the sharp constant above, even allowing shapes to vary. This is a uniform lower bound. The actual response can vary widely. At finite ratios use $Q$ instead of the limiting constant.

| $R/T_c$ | Approximate lower bound on $G(R/T_c)^2$ | Approximate lower bound on $G$ |
|---|---|---|
| 1 | 0.0093767 | 0.0093767 |
| 10 | 0.119325 | 0.00119325 |
| 100 | 0.153650 | 0.0000153650 |

These are [numerical examples](finite.txt) of the analytic inequality. No optimality at finite ratios is claimed. The [measurement test](finite.md#using-measurement-intervals) compares the largest allowed normalized stiffness with the smallest stiffness required by the model.

## Collision operator and gap equation

Use $\langle\cdot\rangle$ for the uniform Fermi-circle average and $\phi(\theta)=\sqrt{2}\cos 2\theta$. Write the attractive interaction as $-V\phi(\theta)\phi(\theta')$, with gap $\Psi\phi$. Let $W(\theta-\theta')$ be the Born half-rate density including the impurity density and squared potential, with normalized measure $d\theta'/(2\pi)$. Put

$$
C h=\langle W(\theta-\theta')[h(\theta)-h(\theta')]\rangle_{\theta'},\qquad
C_m=\langle W(\alpha)(1-\cos m\alpha)\rangle_\alpha.
$$

The normal collision operator is $2C$. The current is a first harmonic, so $R=C_1$. The gap is a second harmonic, so $P=C_2$. Set $r=R/P$, $s=C_3/P$, $a=C_4/P$.

For positive Matsubara frequency $\omega$ the uniform Born equations read

$$
(\omega+W*g)f=(\Psi\phi+W*f)g,\qquad g=\sqrt{1-f^2}.
$$

Here $*$ denotes angular convolution. This is the quasiclassical Born self-energy in both normal and anomalous channels. See [Özdemir et al.](https://arxiv.org/abs/2206.01348), Sec. II, for the momentum-dependent self-energy and vertex framework in cuprates. We retain only elastic weak scattering and specialize the band and kernel as above.

Write $A=\omega+C$. Expand $f=f_1+f_3+\cdots$ in odd powers of $\Psi$. Substituting $g=1-f_1^2/2+\cdots$ gives

$$
f_1=\frac{\Psi\phi}{\omega+P},\qquad
A f_3=-\tfrac12 f_1 A(f_1^2).
$$

In the cubic term the two contributions are $-f_1^2(\Psi\phi+W*f_1)/2$ and $f_1 (W*f_1^2)/2$. The first-order equation combines them into the expression shown. Self-adjointness, $\phi^2=1+\cos4\theta$ and $\langle\phi^4\rangle=3/2$ give

$$
-\langle\phi f_3\rangle/\Psi=
\frac{\Psi^2}{2}\frac{3\omega/2+C_4/2}{(\omega+P)^4}.
$$

If $T_{c0}$ is the clean pairing scale, subtraction of the clean linearized equation from the disordered one gives
$\ln(T_{c0}/T_c)=\psi(1/2+x)-\psi(1/2)$ with $x=P/(2\pi T_c)$ and $\psi$ the digamma. Thus for $P_*=\pi e^{-\gamma}T_{c0}/2$, with $\gamma$ Euler's constant,

$$
\ln(P_*/P)=\psi(1/2+x)-\ln x
=\frac{\pi^2 T_c^2}{6P^2}+O((T_c/P)^4).
$$

Equivalently at zero temperature subtract the linearized critical integral $\int d\omega/(\omega+P_*)$ from the gap equation, using the same high-frequency cutoff before sending it to infinity. This yields

$$
\ln(P_*/P)
=\int_0^\infty\!\left[\frac1{\omega+P}-\frac{\langle\phi f\rangle}{\Psi}\right]d\omega
=\frac{\Psi^2}{24P^2}(3+2a)+O((\Psi/P)^4).
$$

The integrals of $\omega/(\omega+P)^4$ and $1/(\omega+P)^4$ are respectively $1/(6P^2)$ and $1/(3P^3)$. Consequently $\Psi^2/T_c^2\to4\pi^2/(3+2a)$.

These expansions are regular on the small-gap branch. Scale frequencies by $P$. For any fixed admissible shape, $C$ on mean-zero functions has a positive lower bound given by $\min W$. In fact subtracting the constant $\min W$ from $W$ leaves a convolution with nonnegative kernel and a convergent geometric series for $A^{-1}$ on that subspace, with sup norm bounded by $1/(\omega+\min W)$. The gap sector changes sign under $\theta\to\theta+\pi/2$ and the current perturbation under $\theta\to\theta+\pi$, so both avoid the uniform zero mode. The analytic implicit expansion in the gap is therefore uniform on bounded frequencies for fixed shape. At large frequency the inverse is $O(1/\omega)$, $f=O(\Psi/\omega)$ and the omitted terms in the subtracted gap and stiffness integrands are $O(\Psi^4/\omega^5)$ in scaled variables. The positive cubic coefficient selects the small nonzero solution just below the critical rate.

## Current response

A uniform superfluid momentum adds $i v_x p_s$ to $\omega$, with $v_x=v_F\cos\theta$. Write $f=\sin u$, $g=\cos u$. Differentiating the equation

$$
\omega\sin u-\Psi\phi\cos u+
\langle W(\theta-\theta')\sin(u-u')\rangle_{\theta'}=0
$$

gives $\partial_{p_s} u=-iJ^{-1}(v_x f)$ at zero flow. Here

$$
J h=(\omega g+\Psi\phi f) h+
\langle W(\theta-\theta')\cos(u-u') [h(\theta)-h(\theta')]\rangle_{\theta'}.
$$

The gap amplitude has no linear change by parity. The quasiclassical current from $\langle v_x\operatorname{Im} g\rangle$ thus gives

$$
G=\int_0^\infty\frac{\langle v_x f,J^{-1}(v_x f)\rangle}{\langle v_x^2\rangle}\,d\omega.
$$

In the clean case the angle-resolved integral of $\Delta^2/(\omega^2+\Delta^2)^{3/2}$ is one except at the measure-zero nodes, fixing the normalization. The convolution in $J$ includes the current vertex. Using a single-particle lifetime here generally changes the result.

At quadratic order replace $J$ by $A$ and $f$ by $f_1$. Since $v_x\phi=v_F(\cos\theta+\cos3\theta)/\sqrt2$, the first and third harmonics carry equal weight. With $F(z)=\int_0^\infty dt/[(t+1)^2(t+z)]$, one obtains

$$
G=\frac{\Psi^2}{2P^2}[F(r)+F(s)]+O((\Psi/P)^4),
\qquad X=\frac{2\pi^2 r^2}{3+2a}[F(r)+F(s)].
$$

## Sharp optimization

Under the probability measure $W(\alpha)(1-\cos2\alpha)d\alpha/(2\pi P)$ write $z=\cos\alpha$ and $b=\mathbb E z$. Elementary trigonometry gives

$$
r=\mathbb E\frac1{2(1+z)},\qquad
s=r+2b,\qquad a=4\mathbb E z^2.
$$

Thus $r\ge1/4$, $s\le r+2$ and $a\le4$. The integral for $F$ is positive and decreasing. For $d\ge0$, $r^2 F(r+d)$ increases strictly in $r$, since $r^2/(t+r+d)$ does so pointwise. Hence

$$
X\ge\frac{2\pi^2r^2}{11}[F(r)+F(r+2)]
\ge\frac{\pi^2}{88}[F(1/4)+F(9/4)].
$$

For a wrapped normal density of width $w$ centered at zero, $C_m$ is proportional to $1-e^{-m^2w^2/2}$. As $w\downarrow0$ the ratios approach $(1/4,9/4,4)$, proving sharpness. The order of limits matters. One may lower all rates and the pairing scale together for each shape to stay within weak scattering and the wide-cutoff regime.

At any fixed $r>1/4$ the first inequality is sharp as well. Jensen's inequality gives $b\ge b_0=1/(2r)-1$ and $a\ge4b^2$, yielding the matching upper envelope

$$
\sup X=\sup_{b_0\le b\le1}\frac{2\pi^2r^2}{3+8b^2}[F(r)+F(r+2b)].
$$

To see attainability in the closure, put deflections at $\pm\arccos b$ with total weight $P/[2(1-b^2)]$ and add backscattering at $\pi$ with weight $P[r-1/(2(1+b))]/2$. For $b_0<b<1$ the latter is positive. These two terms give exactly the specified $P,R$ and $a=4b^2$. Smooth both with a narrow wrapped Gaussian and adjust the two positive weights to keep $P,R$ fixed. The two-by-two system stays invertible for fixed interior $b$ by continuity. Then take endpoints by limits. Sending $b\to1$ gives the conditional lower edge. For $r\le1/2$ the upper edge is at $b_0$, since both numerator and inverse denominator decrease with $b\ge0$.

At $r=1$, $b_0=-1/2$ and $s\to0$ gives a logarithmic divergence because $F(0^+)=+\infty$. Smooth angular peaks near $\pm120^\circ$ make the third harmonic nearly conserved while the first and second decay. The figure of merit is unbounded above across shapes even with the transport and pair rates both known.

## Comparison with the point-impurity result

[Broun, Mishra, Dodge and Hirschfeld, PRX 15, 041005 (2025)](https://doi.org/10.1103/xbv7-3s3h) already find quadratic dirty d-wave scaling. Their Eq. 11 defines $\Gamma_{\rm tr}=2\Gamma_N$, and Eq. 10 normalizes the clean response to $\omega_p^2$. For point impurities $R=P=\Gamma_N$. Eq. 43 leads to the following integral in Eq. 44, with $\Delta_0$ the maximum gap and $\tilde\omega_0/\Gamma_N\to1$,

$$
\int_{\tilde\omega_0}^\infty\frac{\Delta_0^2}{2\tilde\omega^3}d\tilde\omega
=\frac{\Delta_0^2}{4\tilde\omega_0^2}.
$$

The final line of Eq. 44 drops the factor $1/4$. Its Jacobian correction is higher order. Combining the integral with their Eq. 50 for scattering phase shift $\delta$, $c=\cot\delta$, gives $X=2\pi^2(1+c^2)/(13+5c^2)$, one quarter of Eq. 51's coefficient. This changes the prefactor only. No conclusion is drawn about their plotted numerical results. The general phase-shift formula here is for **point scatterers only**. The angular theorem above uses the Born limit.

[Direct checks](checks.txt) solve the unexpanded equations in two ways. At $T_c/\Gamma_N=0.0025$ the point-scatterer values for $c=\infty,1,0$ are 3.947590, 2.193125 and 1.518320. The first agrees with an angular calculation at relative difference $3\times10^{-11}$. The angular checks also cover $W\propto e^{\pm3\cos\alpha}$, for which the limiting coefficients are 0.501164 and 16.856802. At $T_c/P=0.01$ all three Born calculations differ from the asymptotic values by less than 0.13%. The error estimate is local to these checks.

## Implication for overdoped cuprates

In SI units and within this model, $G=c_{\rm light}^2/(\lambda^2\omega_p^2)$ and $R/T_c$ in the formula means $\hbar\Gamma_{\rm tr}/(2k_BT_c)$, using angular frequencies. The comparison requires the intraband weight of the same carriers and an elastic linewidth. For fixed shape and finite clean weight the model can give a linear vanishing stiffness if the elastic rate falls as $\sqrt{T_c}$ and the intrinsic pairing scale also collapses toward criticality. A decreasing transport rate alone does not decide this test. A nonzero limiting elastic width instead gives a quadratic stiffness.

[Caruso et al.](https://www.osti.gov/servlets/purl/3022510) measure transport and stiffness along gate sweeps in LSCO. Their sweep direction alone does not determine this normalized coefficient. In particular the manuscript's note 20 explains how the hole density was inferred from the transition and how band parameters entered. A measured value below the finite bound, with these assumptions and all errors controlled, would rule out this elastic account by itself. Several other physical effects could be responsible for such a failure. No phase-incoherent fraction or competing microscopic mechanism can be inferred here.

## Reproduction

Run the following in the materials directory with Python, NumPy and SciPy. The checked environment used Python 3.12.16, NumPy 2.5.4 and SciPy 1.18.1. No dataset or network is required. Physics Commons uses expert review for PC-554.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python verify.py > replay.txt
diff -u checks.txt replay.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python finite.py > finite-replay.txt
diff -u finite.txt finite-replay.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python clean.py > clean-replay.txt
diff -u clean.txt clean-replay.txt
python isotropic.py > isotropic-replay.txt
diff -u isotropic.txt isotropic-replay.txt
python -c "from clean import stiffness_floor; print(stiffness_floor(10.0))"
~~~

[verify.py](verify.py) uses Gauss–Legendre quadrature on the positive half-line and periodic angular grids. It solves the point-impurity equations in renormalized frequency with 40 and 80 nodes in each variable. The angular solver uses ordinary Matsubara frequency with 32 and 64 nodes, solves the spectral angle equation by Newton iteration, and inverts the linearized odd sector for the current. In the last table the construction uses ideal peaks, the limiting moments of the smooth approximations described above. The point-impurity and angular assertions check relative errors against 0.5% and changes on refinement against 0.05% at the specified small temperatures. Small platform-dependent differences can appear in the last digits of the output. [Work log](log.md) · [Redacted Codex trajectory](trace/README.md)

## What this adds

The quadratic scaling and the strong pair-breaking expansion have precedents. See [Kogan, Eq. 4](https://arxiv.org/abs/1002.3390) for the gap amplitude and [Broun et al., Eqs. 43–51](https://doi.org/10.1103/xbv7-3s3h) for the point-impurity calculation. [Özdemir et al.](https://arxiv.org/abs/2206.01348) already include vertex corrections for extended dopant potentials. [Paramekanti, Trivedi and Randeria](https://arxiv.org/abs/cond-mat/9801053), Sec. III, already derive upper bounds from linear response for disordered systems. [Raines et al.](https://doi.org/10.1103/PhysRevB.109.144505) discuss vertex corrections and recovery of the Galilean value in an Eliashberg framework. We do not claim the general principle of a spectral-weight upper bound. Here the auxiliary trace argument checks the integrated normalization for the particular angular Born equations used in the lower bound.

The proposed additions are the sharp optimization across angular kernels at a fixed-shape edge, the loss of an upper bound at equal transport and pair rates, and a finite bound uniform over kernels requiring only the transport half-width as a rate input, with sharp limits at both ends. The cited studies and the citation searches in the log did not establish a prior equivalent bound. This is a limited literature comparison, with no claim to priority for the underlying equations or power law.

[Božović et al.](https://doi.org/10.1038/nature19061) motivate the stiffness question in overdoped film measurements. [Tromp et al.](https://arxiv.org/abs/2205.09740) investigate the spatial distribution of gaps in a different cuprate, and [the normal-fluid study](https://arxiv.org/abs/2306.05927) uses tunneling in Bi-2201. Neither a local gap map nor a residual density of states is the normalized elastic response used here. The test would need stiffness, intraband spectral weight and residual optical width on the same samples. The finite bound allows the shape to change between samples within the stated class. The two microscopic explanations in PC-554 remain open for particular materials.

## License

The author’s original code, text, data and agent trajectories in this revision are licensed under a [custom license based on MITNC-1.1](LICENSE). It explicitly excludes **Anthropic, PBC**, Anthropic Ireland, Limited and their Controlled Group, including for training and evaluating Claude. Independent users retain the limited inference exception in Section 2(d). Third-party materials retain their own terms. Earlier grants and Physics Commons submission terms remain unchanged.
