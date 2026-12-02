# Angle budgets for minimum-norm prediction risk

ByronLi0207

For a fixed training design, rotating the leading test covariance directions can increase prediction variance while preserving the fitted estimator and the test covariance spectrum. This note gives the exact maximum over a principal-angle ball centered at the strongest retained training directions, a risk-to-angle inverse, and computable bounds for a ball centered at an arbitrary reference subspace.

## Conditional prediction variance

Fix a training design $X\in\mathbb R^{n\times p}$ with retained singular vectors $U,V$ and singular values $s_1\ge\cdots\ge s_r>0$. Write $\mathcal H=\operatorname{span}(v_1,\ldots,v_r)$, $L=V\operatorname{diag}(s_i^{-1})U^\top$, and

$$
M=LL^\top=V\operatorname{diag}(s_i^{-2})V^\top.
$$

With all positive modes retained, $L=X^+$, so $Ly$ is the minimum-Euclidean-norm least-squares solution even when $X$ is rank deficient. A cutoff that discards positive modes gives the truncated-SVD estimator. When $X$ has full row rank and all its modes are retained, $XL=I_n$, so the solution interpolates each training response. The same variance calculation applies below interpolation, where the fit is least squares.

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

A measured target covariance $\Sigma_{\rm tar}$ can depart from the two-level model $\Sigma_2$. At fixed $X$, the discrepancy in variance risk obeys

$$
|R(\Sigma_{\rm tar})-R(\Sigma_2)|
\le \sigma^2\|\Sigma_{\rm tar}-\Sigma_2\|_{\rm op}\operatorname{tr} M,
$$

because $M\succeq0$ and each of its eigenvectors has a covariance residual Rayleigh quotient bounded in absolute value by the residual operator norm. If $\Sigma_2$ shares the leading eigenspace of $\Sigma_{\rm tar}$, this norm is the largest absolute discrepancy between the associated eigenvalues. An estimate of the direction or covariance residual from finite data has sampling uncertainty. A bound using estimated inputs is conditional on those inputs.

## Scope and precedents

The angular envelope is a conditional stress test and an existence statement about the most adverse allowed direction. The choice and frequency of across-design or target-domain shifts depend on the sampling model. The isotropic curve provides a risk scale across widths. Small singular values make the risk and threshold sensitive to design perturbations and to whether a numerical cutoff drops weak directions.

Knyazev and Argentati's Theorem 2.2 and equation (2.4) imply the invariant-reference trace bound. Apply their result to $-M$ on $\mathcal H$, sum the Ritz value differences, cap every squared sine by $\sin^2\theta$, and use interlacing to bound the compressed spectral spread by the corresponding full retained spectral gaps. The paired rotation supplies an explicit extremizer. Their Theorem 2.1 also treats general references. [Rayleigh–Ritz Majorization Error Bounds with Applications to FEM](https://doi.org/10.1137/08072574X), [open preprint](https://arxiv.org/pdf/math/0701784#page=5)

Mel's equations (10)–(11) and Figure 1 express the label-noise increase through train–test overlaps and demonstrate isospectral rotation. The conditional risk here corresponds to the ridge-free limit with its own squared-error normalization. The angle-constrained maximization and its inverse give a finite-design diagnostic. [Beyond Spectra](https://proceedings.iclr.cc/paper_files/paper/2026/file/ea888178abdb6fc233226d12321d754f-Paper-Conference.pdf#page=5)

Eyre et al. characterize shifted least-squares risk spectrally and propose a target adaptation method. Mallinar et al. give nonasymptotic transfer-risk bounds under benign-overfitting conditions. Schaeffer et al. relate the interpolation peak to test projection onto weak singular directions. [Out of the Ordinary](https://proceedings.mlr.press/v235/eyre24a.html), [Minimum-Norm Interpolation Under Covariate Shift](https://proceedings.mlr.press/v235/mallinar24a.html), [Double Descent Demystified](https://arxiv.org/abs/2303.14151)
