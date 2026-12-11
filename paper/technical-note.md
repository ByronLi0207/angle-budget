# Angle budgets for minimum-norm prediction risk

ByronLi0207

For a fixed training design, rotating the leading test covariance directions can increase prediction variance while preserving the fitted estimator and the test covariance spectrum. This note gives the exact maximum over a principal-angle ball centered at the strongest retained training directions, a risk-to-angle inverse, and computable bounds for a ball centered at an arbitrary reference subspace.

## Conditional prediction variance

Fix a training design $X\in\mathbb R^{n\times p}$ with retained singular vectors $U,V$ and singular values $s_1\ge\cdots\ge s_r>0$. Write $\mathcal H=\operatorname{span}(v_1,\ldots,v_r)$, $L=V\operatorname{diag}(s_i^{-1})U^\top$, and

$$
M=LL^\top=V\operatorname{diag}(s_i^{-2})V^\top.
$$

With all positive modes retained, $L=X^+$, so $Ly$ is the minimum-Euclidean-norm least-squares solution even when $X$ is rank deficient. A cutoff that discards positive modes gives the truncated-SVD estimator. The implementation retains $s_i>\tau$, with $\tau=\max(n,p)\,\epsilon_{\rm mach}\,s_1$ by default. Setting the cutoff to zero retains the numerically positive singular values returned by the SVD. The diagnostic describes the fitted operator built from the retained modes. When $X$ has full row rank and all its modes are retained, $XL=I_n$, so the solution interpolates each training response. The same variance calculation applies below interpolation, where the fit is least squares.

Let $y=\varepsilon$, with $\mathbb E[\varepsilon\mid X]=0$ and $\operatorname{Cov}(\varepsilon\mid X)=\sigma^2 I_n$. Let the test covariate $x$ have conditional mean zero and covariance $\Sigma$, independent of $\varepsilon$ given $X$. The risk averages over training noise and a fresh test covariate while holding $X$ fixed.

$$
\begin{aligned}
R(\Sigma)
  &=\mathbb E[(x^\top L\varepsilon)^2\mid X]\\
  &=\sigma^2\mathbb E[x^\top Mx\mid X]\\
  &=\sigma^2\operatorname{tr}(\Sigma M).
\end{aligned}
$$

Only the conditional first two moments of the training noise enter. For noncentered test covariates, replace $\Sigma$ by the second-moment matrix. For $y=X\beta+\varepsilon$, squared prediction error relative to $x^\top\beta$ has the extra bias term $\|(I-P_{\mathcal H})\beta\|_\Sigma^2$, since $LX=P_{\mathcal H}$. Independent mean-zero test label noise adds its variance to total squared error. The angle budget concerns the training-noise component.

For an exactly square, untruncated standard Gaussian design, the across-design mean of the conditional risk diverges when $\ell>0$ and $\sigma^2>0$. With probability one the columns are independent. If $x_j$ is column $j$ and $P_{-j}$ projects onto the other $n-1$ columns, the Schur complement gives $[(X^\top X)^{-1}]_{jj}=[x_j^\top(I-P_{-j})x_j]^{-1}$. Conditional on the other columns the denominator is $\chi^2_1$, whose reciprocal has infinite expectation. Since $\Sigma\succeq\ell I$, the risk dominates $\ell\sigma^2\operatorname{tr}[(X^\top X)^{-1}]$. Finite simulated quantiles describe the design distribution without assuming its mean exists. A numerical or deliberate cutoff changes this statement's premise.

### Numerical calculation

`prediction_noise_risk()` checks the covariance for symmetry and positive semidefiniteness in correlation units. The trace uses a rank-revealing covariance factor. Near the rank boundary it uses binary equilibration and compensated pivoted $LDL^\top$ on the supplied covariance to retain resolved positive pivots and reduce spurious residuals. An untruncated square fit uses a pivoted solve applied to the covariance factor. For a severely ill-conditioned full-rank rectangular fit, a pivoted square minor and compensated residuals preserve weak coordinates in the factored trace. Ordinary and rank-truncated rectangular fits use the retained SVD. The envelopes apply test-covariance and rotation scales before squaring when needed.

## Exact envelope in the retained training space

Fix $1\le k\le r/2$, $0\le\ell\le h$, and $\delta=h-\ell$. For a $k$-dimensional subspace $W\subset\mathcal H$, the test covariance is

$$
\Sigma_W=\ell I_p+\delta P_W.
$$

Its eigenvalues are $h$ repeated $k$ times and $\ell$ repeated $p-k$ times, including when the two values coincide. Its trace is $kh+(p-k)\ell$. The width sweep fixes mean test variance at one by setting $h=[p-(p-k)\ell]/k$ for $0\le\ell\le1$. Changing the angle at a given width holds the complete test spectrum fixed. The isotropic reference $\Sigma=I_p$ has the same trace and risk $\sigma^2\operatorname{tr} M$. Its spectrum belongs to this family only when $h=\ell=1$.

Let $W_0=\operatorname{span}(v_1,\ldots,v_k)$, and write $m_i=s_i^{-2}$, so $m_1\le\cdots\le m_r$. Define

$$
\begin{aligned}
S_{\rm strong}&=\sum_{i=1}^k m_i,&
S_{\rm weak}&=\sum_{i=r-k+1}^r m_i,\\
R_0&=\sigma^2(\ell\operatorname{tr} M+\delta S_{\rm strong}),&
G&=\sigma^2\delta(S_{\rm weak}-S_{\rm strong}).
\end{aligned}
$$

The principal angles of two $k$-planes are the inverse cosines of the singular values of the cross-product of their orthonormal basis matrices. For $0\le\theta\le\pi/2$, the exact range over the planes with largest principal angle from $W_0$ at most $\theta$ is

$$
\boxed{\quad R_0\le R(\Sigma_W)\le R_0+G\sin^2\theta.\quad}
$$

**Proof.** Take orthonormal principal vectors $a_i\in W_0$ and $w_i\in W$ such that $a_i^\top w_j=\mathbf{1}_{i=j}\cos\theta_i$. They are obtained by applying the left and right orthogonal factors of the basis cross-product SVD to the respective bases. The vectors $w_i-a_i\cos\theta_i$ belong to $\mathcal H\cap W_0^\perp$, and their Gram matrix is diagonal with entries $\sin^2\theta_i$. For $\theta_i>0$, divide each residual by $\sin\theta_i$ to obtain $b_i$. This gives $b_i=w_i$ if $\theta_i=\pi/2$. If $\theta_i=0$, the residual vanishes and $b_i$ can be chosen by orthonormal completion, since $r-k\ge k$. Thus $w_i=a_i\cos\theta_i+b_i\sin\theta_i$, with both families orthonormal.

The reference and its orthogonal complement within $\mathcal H$ are $M$-invariant, so $a_i^\top Mb_i=0$. Every unit vector in the complement has Rayleigh quotient at least $m_{k+1}\ge m_k$, while each $a_i^\top Ma_i\le m_k$. Using $R-R_0=\sigma^2\delta[\operatorname{tr}(P_W M)-\operatorname{tr}(P_{W_0}M)]$, we obtain

$$
\begin{aligned}
0\le \operatorname{tr}(P_W M)-S_{\rm strong}
&=\sum_{i=1}^k\sin^2\theta_i(b_i^\top Mb_i-a_i^\top Ma_i)\\
&\le\sin^2\theta\left(\sum_{i=1}^k b_i^\top Mb_i-S_{\rm strong}\right).
\end{aligned}
$$

The Ky Fan trace principle bounds the remaining sum by $S_{\rm weak}$. Indeed, writing $d_j=\sum_i|v_j^\top b_i|^2$, the sum is $\sum_j m_jd_j$ with $0\le d_j\le1$ and $\sum_jd_j=k$. Moving weight to the largest $m_j$ maximizes this weighted sum, and the $k$ corresponding eigenvectors realize that choice.

The lower bound is attained by $W=W_0$. The upper bound is attained by the span of

$$
w_i(t)=v_i\cos t+v_{r+1-i}\sin t,\qquad i=1,\ldots,k,
$$

at $t=\theta$. The paired vectors use disjoint orthonormal families and have cross-product $(\cos t)I_k$ with the original basis. All principal angles are therefore $t$, and the construction has risk $R_0+G\sin^2 t$. Taking $t\in[0,\theta]$ attains the entire interval. Every orthonormal singular-vector choice within a tied eigenvalue gives the same endpoint values, with possible nonuniqueness of the subspaces and extremizers. The formula also accounts for a collapsed interval.

The constraint $W\subset\mathcal H$ matters. Directions in the null space of $M$ carry zero training-noise variance and could undercut the retained-space minimum. If $H$ is a general ambient subspace that contains $W_0$ and $W$, formulas for $\operatorname{tr}(P_W M)$ use the compression of $M$ to $H$. The term $\ell\operatorname{tr} M$ still uses the trace over the original $p$ dimensions.

## Inverse risk threshold

Let $B_{\max}\in[0,\pi/2]$ be the largest budget under consideration and $T$ the target risk. The smallest budget at which **some** admissible rotation reaches at least $T$ is

$$
\theta_T=
\begin{cases}
0, & T\le R_0,\\
\arcsin\sqrt{(T-R_0)/G}, & 0<T-R_0\le G\sin^2 B_{\max},\\
\text{unreachable}, & T>R_0+G\sin^2 B_{\max}.
\end{cases}
$$

In the middle case $G>0$. Equality at the maximum is reachable at $B_{\max}$, including at a right angle. If $G=0$, the risk is constant, and only the first and last cases apply. For a ceiling formulated as a guarantee $R\le T$ for **all** admissible rotations, the qualifying budget set is empty if $T<R_0$, and includes every displayed budget if $T\ge R_0+G\sin^2 B_{\max}$. Between these cases, the formula gives the largest qualifying budget. Angles in the formulas are radians.

For $R_0>0$, doubling corresponds to $T=2R_0$. If $\delta>0$, any reachable doubling angle obeys $\sin^2\theta_{2R_0}=R_0/G\ge\ell/\delta$, since $R_0\ge\sigma^2\ell\operatorname{tr} M$ and $G\le\sigma^2\delta\operatorname{tr} M$. This gives the lower bound $\arcsin\sqrt{\ell/\delta}$ at fixed test spectrum whenever doubling is reachable. When $\ell/\delta\ge1$ and $\sigma^2>0$, doubling is impossible because $S_{\rm weak}-S_{\rm strong}<\operatorname{tr} M$. The angular floor is zero at $\ell=0$. When $R_0=0$, a multiplicative risk ratio is undefined.

## A certificate around an arbitrary reference plane

Keep the same covariance family and choose any orthonormal basis $B\in\mathbb R^{p\times k}$ inside an ambient subspace $H$ of dimension at least $2k$. Let $C$ be an orthonormal basis of the complement of $\operatorname{col}B$ within $H$, and set

$$
\begin{aligned}
A&=B^\top MB,& D&=C^\top MC,& E&=C^\top MB,\\
\Delta&=\lambda_{\max}(M|_H)-\lambda_{\min}(M|_H),&&&
N&=\|E\|_*.
\end{aligned}
$$

Here $M|_H$ denotes the compression to $H$ and $\|E\|_*$ is the sum of singular values. For budget $\theta$, put $q=\min(\theta,\pi/4)$ and $R_B=\sigma^2(\ell\operatorname{tr} M+\delta\operatorname{tr} A)$. Let $F_B(\theta)$ be the worst risk over the angle ball about $\operatorname{col}B$ in $H$. If $E=U_E\Lambda_EV_E^\top$ is a thin SVD with $k$ orthonormal columns in $U_E$ and $V_E$, the isometry $Q=U_EV_E^\top$ gives the feasible basis $B\cos q+CQ\sin q$. With $\delta_\sigma=\sigma^2\delta$, the upper bound and a feasible lower bound are

$$
\begin{aligned}
F_B(\theta)&\le R_B+\delta_\sigma[N\sin(2q)+k\Delta\sin^2\theta],\\
F_B(\theta)&\ge R_B+\delta_\sigma\max\{0,\,N\sin(2q)+\sin^2 q[\operatorname{tr}(Q^\top DQ)-\operatorname{tr} A]\}.
\end{aligned}
$$

**Proof.** Apply the earlier principal-vector construction with reference $\operatorname{col} B$ and ambient $H$. Write the principal bases as $a_i=Bu_i$ and $b_i=Cv_i$, where the $u_i$ form an orthonormal basis and the $v_i$ an orthonormal family. The change in the projector trace is

$$
\sum_i \sin^2\theta_i(v_i^\top Dv_i-u_i^\top Au_i)
 + \sum_i \sin(2\theta_i) v_i^\top E u_i.
$$

Each difference of Rayleigh quotients is at most $\Delta$, giving the quadratic term in the upper bound. The cross term is the matrix inner product of $E$ with $J=\sum_i\sin(2\theta_i)v_i u_i^\top$. The principal bases are orthonormal, so $\|J\|_{\rm op}\le\sin(2q)$. Expanding $E$ in its singular vector pairs gives $\langle J,E\rangle\le\|J\|_{\rm op}N$, proving the upper bound. For the candidate, the basis cross-product with $B$ is $(\cos q)I_k$ and $\operatorname{tr}(Q^\top E)=N$, including the rank-deficient case by orthonormal completion of the thin SVD. Expanding its projector trace gives the stated lower bound, with the reference itself also feasible.

For $0\le\theta\le\pi/4$, the gap between the bounds is at most $2\delta_\sigma k\Delta\sin^2\theta$. Thus the right derivative of the worst risk at zero is exactly $2\delta_\sigma N$ per radian. Cross-block coupling can produce a first-order rise when the reference is estimated in a target domain. If $E=0$, the linear term vanishes. For the strongest training plane the previous theorem gives the exact quadratic-in-angle behavior and its sharp finite-angle coefficient.

A finite-angle comparison follows from the projector difference itself. On each principal two-plane, $P_W-P_B$ has eigenvalues $\pm\sin\theta_i$, with zeros on the shared directions. The difference has trace zero. Centering the compression of $M$ to $H$ at the midpoint of its extreme eigenvalues gives an operator of norm $\Delta/2$. Trace duality then bounds the absolute change in projector trace by $\Delta\sum_i\sin\theta_i\le k\Delta\sin\theta$. A second comparison follows from the global Ky Fan maximum for a $k$-plane in $H$. These yield two additional upper bounds on $F_B(\theta)$.

$$
\begin{aligned}
F_B(\theta)&\le R_B+\delta_\sigma k\Delta\sin\theta,\\
F_B(\theta)&\le \sigma^2\ell\operatorname{tr} M+
  \delta_\sigma\sum_{i=1}^k\lambda_i^\downarrow(M|_H).
\end{aligned}
$$

Taking the minimum of the three upper bounds keeps the local cross-block refinement while also enforcing the global spectral ceiling. Massey, Stojanoff and Zárate's Theorem 3.3 gives Ritz-value bounds for a pair of non-invariant planes. In their equation (3.3), summing the majorization and capping the tangent gives an upper bound involving nuclear norms of the residuals of both planes projected into their joint span. This bound can use information about a specified candidate and requires the largest angle to be below a right angle. The bounds here use the reference and the ambient compression alone to certify the entire angle ball. First-order residual dependence is already present in the mixed Ritz bounds. The polar construction supplies a feasible witness and gives the exact local slope for this risk functional. [Majorization Bounds for Ritz Values of Self-Adjoint Matrices, Theorem 3.3](https://arxiv.org/pdf/1905.06998#page=5)

A measured target covariance $\Sigma_{\rm tar}$ can depart from the two-level model $\Sigma_2$. At fixed $X$, the discrepancy in variance risk obeys

$$
|R(\Sigma_{\rm tar})-R(\Sigma_2)|
\le \sigma^2\|\Sigma_{\rm tar}-\Sigma_2\|_{\rm op}\operatorname{tr} M,
$$

because $M\succeq0$ and each of its eigenvectors has a covariance residual Rayleigh quotient bounded in absolute value by the residual operator norm. If $\Sigma_2$ shares the leading eigenspace of $\Sigma_{\rm tar}$, this norm is the largest absolute discrepancy between the associated eigenvalues. An estimate of the direction or covariance residual from finite data has sampling uncertainty. A bound using estimated inputs is conditional on those inputs.

The sourceable R function reference_envelope() applies these bounds to an orthonormal matrix $B$ in the retained training space. It reports a feasible candidate and its risk, the best of the three upper bounds, and the right derivative in risk units per radian. Its input budget is in degrees. The measured-covariate study applies the interface to red- and white-wine principal planes held at a common spectrum.

## A Gaussian target screen with a spectral allowance

Suppose $\Sigma_{\rm tar}=\ell I+\delta P_W+E$ with $\delta>0$, and that an operator-norm bound $\|E\|_{\rm op}\le\eta$ is specified independently of the target sample. This is a model assumption. Let $C$ be a basis of the orthogonal complement of the aligned plane in $H$, of dimension $d$. The squared sine of the largest angle equals $\lambda_{\max}(C^\top P_W C)$ from the principal residual decomposition. The spectral discrepancy gives

$$
\delta\sin^2\theta
 \le \lambda_{\max}(C^\top\Sigma_{\rm tar}C)-\ell+\eta.
$$

This projection identity requires $W\subset H$. For example, with $H=\operatorname{span}(e_1,e_2)$, aligned direction $e_1$ and candidate $W=\operatorname{span}(e_3)$, the angle is a right angle but $C^\top P_WC=0$ for $C=e_2$. The diagnostic makes no geometric certification over such candidates.

For $N$ independent Gaussian target features with known mean zero, let $S_C$ be the uncentered sample second moment in the fixed complement and write $\Sigma_C=C^\top\Sigma_{\rm tar}C$. Fix a population top unit eigenvector $u$ of $\Sigma_C$ with eigenvalue $\lambda_*$. If $\lambda_*>0$, then $N u^\top S_Cu/\lambda_*$ has a $\chi^2_N$ distribution. The population direction can be unknown because it is fixed before sampling. Since $u^\top S_Cu\le\lambda_{\max}(S_C)$ for every sample, an upper limit with coverage at least $1-\alpha$ is

$$
U_C=\frac{N\lambda_{\max}(S_C)}{q_{\chi^2_N}(\alpha)}.
$$

If $\lambda_*=0$, the inequality is automatic. This one-sided bound controls the top eigenvalue needed by the angle calculation. For comparison, the Gaussian singular-value bound controls the whole compressed matrix: use $U_C=\lambda_{\max}(S_C)/\rho^2$ when $\rho=1-\sqrt{d/N}-\sqrt{2\log(2/\alpha)/N}>0$. Write the sample matrix as a standard Gaussian matrix times the population square root and apply the lower singular-value inequality. When $\rho\le0$, this comparison uses the full right-angle limit. [Vershynin, Corollary 5.35](https://arxiv.org/pdf/1011.3027#page=21)

Thus the target risk has the following upper limit on the same probability event, with the squared-sine term clipped to $[0,1]$.

$$
R(\Sigma_{\rm tar})\le R_0+
  G\min\!\left(1,\max\!\left(0,\frac{U_C-\ell+\eta}{\delta}\right)\right)
  +\sigma^2\eta\operatorname{tr}M.
$$

The complement, the two nominal levels and the tolerance are fixed before calibration. The screen can leave a case unresolved when the ceiling exceeds the risk limit. Bootstrap summaries of the estimated target angle measure variability and carry no role in the probability guarantee. The near-threshold study compares the two angle limits with a direct trace limit, using the same sample and error allowance for each method.

For the independent holdout, let $b_j$ be columns of a fixed coefficient map and $Z_i$ the held-out Gaussian feature vectors. Each $\sum_i (Z_i^\top b_j)^2/(b_j^\top\Sigma_{\rm tar}b_j)$ has a chi-square distribution with the number of held-out draws as degrees of freedom when its denominator is positive. A zero-variance component contributes zero. Invert both tails for every column with a Bonferroni allocation, then sum the component bounds to get a confidence interval for the variance risk at unit noise variance. The component projections may be dependent. Union-bounding the calibration and holdout errors gives simultaneous validity for decisions made by the two-stage zero-signal rule.

For a one-sided direct risk limit at error probability $\alpha$, use the lower $\chi^2_N$ quantile at probability $\alpha/m$ in each of the $m$ fixed coefficient-map directions and sum their upper limits. The union bound gives coverage at least $1-\alpha$ at unit noise variance. This comparison allows any Gaussian target covariance and does not require an angular or two-level model. The angular limit instead provides the geometric implication and a rotation budget.

The second direct limit uses the trace energy from raw projected features. For iid centered Gaussian rows $z_i$ and a fixed risk factor $F$, put $R=\operatorname{tr}(F^\top\Sigma_{\rm tar}F)$ and $Q=\sum_i\|F^\top z_i\|^2$. Here $F=L$ at unit training-noise variance and $F=\sigma L$ in general. For $R>0$, diagonalize the population covariance of $F^\top z_i$. Then $Q/R$ is a weighted sum of independent $\chi^2_N$ variables, with nonnegative weights summing to one. The rank-one weights $(1,0,\ldots)$ majorize this vector. For $N>2$ and a threshold $q<N-2$, the lower-tail gamma comparison gives $\Pr(Q/R<q)\le\Pr(\chi^2_N<q)$. Thus $Q/q$ has at least $1-\alpha$ coverage when $q$ is the lower chi-square quantile at $\alpha$, capped strictly below $N-2$. The implementation uses Bonferroni if $N\le2$. If $R=0$ the bound is automatic. The direct computation projects each raw row before squaring, avoiding cancellation in a separately formed feature-space second moment. [Roosta-Khorasani and Székely, Theorem 1](https://arxiv.org/pdf/1601.04731#page=3)

For a fixed linear estimator with coefficient map $L_\lambda$ and a nonzero signal $\beta$, add the squared target prediction bias $\| (L_\lambda X-I)\beta\|_{\Sigma_{\rm tar}}^2$ to $\sigma^2\operatorname{tr}(\Sigma_{\rm tar} L_\lambda L_\lambda^\top)$. The angular certificate above concerns the noise variance. The signal example compares fixed estimators on total excess risk and shows how shrinkage bias can change their ordering.

### Estimating the spectral allowance on a separate sample

Suppose the nominal high and low levels are fixed. In this comparison the nominal projector is onto the leading population eigenspace of $\Sigma_{\rm tar}$. Let its ordered eigenvalues be $\lambda_i$, the corresponding nominal levels be $\lambda_i^0$, and the sample eigenvalues on an independent residual batch be $\widehat\lambda_i$. Then the residual is $\max_i |\lambda_i-\lambda_i^0|$ because the two matrices share an eigenbasis.

For $N_e$ Gaussian rows of dimension $p$ with known mean zero and error budget $\alpha_e$, set

$$
b=\sqrt{p/N_e}+\sqrt{2\log(2/\alpha_e)/N_e}.
$$

When $b<1$, apply the two-sided Gaussian singular-value bounds to the $N_e$ by $p$ standard normal matrix before multiplying by the covariance square root. By congruence, the sample second moment lies between $(1-b)^2\Sigma_{\rm tar}$ and $(1+b)^2\Sigma_{\rm tar}$ in the positive semidefinite order, with probability at least $1-\alpha_e$. The eigenvalue min–max principle yields simultaneous bounds $L_i=\widehat\lambda_i/(1+b)^2$ and $U_i=\widehat\lambda_i/(1-b)^2$. [Vershynin, Corollary 5.35](https://arxiv.org/pdf/1011.3027#page=21)

Use the residual allowance $\widehat\eta=\max_i\max(|L_i-\lambda_i^0|,|U_i-\lambda_i^0|)$ on the independent angle sample. Conditional on the residual sample and on its coverage event, the angle guarantee holds at its allocated error level $\alpha_a$. The union bound gives overall coverage at least $1-\alpha_e-\alpha_a$. The power study uses an equal split of the error budget and shows the effect of this simultaneous interval on clearance. The measured-predictor experiment instead uses an empirical residual on a disjoint subset and makes no population coverage claim. [Power study](../validation/README.md#calibration-power-across-spectra)

## Scope and precedents

The angular envelope is a conditional stress test and an existence statement about the most adverse allowed direction. The choice and frequency of across-design or target-domain shifts depend on the sampling model. The isotropic curve provides a risk scale across widths. Small singular values make the risk and threshold sensitive to design perturbations and to whether a numerical cutoff drops weak directions.

Knyazev and Argentati's Theorem 2.2 and equation (2.4) imply the invariant-reference trace bound. Apply their result to $-M$ on $\mathcal H$, sum the Ritz value differences, cap every squared sine by $\sin^2\theta$, and use interlacing to bound the compressed spectral spread by the corresponding full retained spectral gaps. The paired rotation supplies an explicit extremizer. Their Theorem 2.1 also treats general references. [Rayleigh–Ritz Majorization Error Bounds with Applications to FEM](https://doi.org/10.1137/08072574X), [open preprint](https://arxiv.org/pdf/math/0701784#page=5)

Mel's equations (10)–(11) and Figure 1 express the label-noise increase through train–test overlaps and demonstrate isospectral rotation. The conditional risk here corresponds to the ridge-free limit with its own squared-error normalization. The angle-constrained maximization and its inverse give a finite-design diagnostic. [Beyond Spectra](https://proceedings.iclr.cc/paper_files/paper/2026/file/ea888178abdb6fc233226d12321d754f-Paper-Conference.pdf#page=5)

Eyre et al. characterize shifted least-squares risk spectrally and propose a target adaptation method. Mallinar et al. give nonasymptotic transfer-risk bounds under benign-overfitting conditions. Schaeffer et al. relate the interpolation peak to test projection onto weak singular directions. [Out of the Ordinary](https://proceedings.mlr.press/v235/eyre24a.html), [Minimum-Norm Interpolation Under Covariate Shift](https://proceedings.mlr.press/v235/mallinar24a.html), [Double Descent Demystified](https://arxiv.org/abs/2303.14151)
