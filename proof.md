# How much power can one binary hide under angular-power limits?

Fix one frequency bin. Normalize the intrinsic, nonnegative, incoherently added intensity on the sphere to a probability measure $\mu$. A point source at $n$ contributes a fraction $p\le\mu(\{n\})$. Use orthonormal spherical harmonics and $C_\ell=(2\ell+1)^{-1}\sum_m|\int Y_{\ell m}\,d\mu|^2$. Put $r_\ell=C_\ell/C_0$. The following is a worst-case result over all possible arrangements of the remaining intensity.

## Exact bound

For simultaneous intrinsic bounds $r_\ell\le q^2$ at **all** degrees $1\le\ell\le L$, $0\le q\le1$, the largest possible point-source fraction is
$$
\boxed{p_{\max}=\alpha_L+(1-\alpha_L)q,\qquad
\alpha_L=\frac{1}{(\lfloor L/2\rfloor+1)(\lceil L/2\rceil+1)}.}
$$
A finite collection of positive point sources attains this value with $r_\ell=q^2$ at every constrained degree. Equivalently, a source of fraction $p$ forces at least one of these ratios to reach $[(p-\alpha_L)_+/(1-\alpha_L)]^2$.

For example, **hypothetical joint** bounds of 0.2 from degree 1 through 4 still allow a majority source (0.50863). Extending them through degree 5 would exclude one (0.49328). Five frequency bins are different from five angular degrees in one bin. A simultaneous upper limit of 0.01 through degree 6 would cap any source at 0.15625.

This says how strong bounds must be to exclude a source without assumptions on the directions of other sources. It supplies no detection and no new observational limit. Figure 5 of the [NANOGrav 15-year anisotropy search](https://arxiv.org/pdf/2306.16221) reports marginal limits and discusses prior effects. Those numbers cannot simply be substituted as a simultaneous confidence set on the intrinsic sky. [Zaldarriaga and Sato-Polito, Sec. IV](https://arxiv.org/pdf/2608.22164) relate dipole excursions to the brightest source using a population distribution. The worst-case optimization here allows highly coordinated directions that could be rare in such a distribution.

## Upper certificate

Let $P_j(1)=1$ denote the Legendre normalization. The addition theorem gives
$$
r_j=\iint P_j(x\cdot y)\,d\mu(x)d\mu(y),\qquad
\left|\int P_j(n\cdot x)\,d\mu(x)\right|\le\sqrt{r_j}.
$$
Indeed $P_j(x\cdot y)$ is the inner product of the real harmonic vectors at $x,y$ normalized to unit length. For a polynomial $F=\sum_{j=0}^L c_jP_j$ nonnegative on $[-1,1]$ with $F(1)=1$, integration along $n$ bounds the atom by $c_0+\sum_{j=1}^L|c_j|\sqrt{r_j}$.

Use the classical spherical-design polynomials underlying the Fisher bounds of [Delsarte, Goethals and Seidel, Theorems 5.11 and 5.12](https://doi.org/10.1007/BF03187604). Set $k=\lfloor L/2\rfloor$ and take
$$
\begin{array}{lll}
L=2k: & K(x)=\sum_{j=0}^k(2j+1)P_j(x),&
 F(x)=K(x)^2/K(1)^2,\\
L=2k+1: & K(x)=\sum_{0\le j\le k,\ k-j\ {\rm even}}(2j+1)P_j(x),&
 F(x)=(1+x)K(x)^2/(2K(1)^2).
\end{array}
$$
Each $c_j\ge0$. To see this, each factor defines a positive semidefinite kernel at $x\cdot y$ by the harmonic-vector representation. Products preserve this property by tensoring the vectors. Testing the resulting kernel against any degree-$j$ harmonic shows that its eigenvalue, a positive multiple of $c_j$, is nonnegative. Also $\sum c_j=1$. With $d\nu=dx/2$, orthogonality gives $\int K^2d\nu=K(1)$. In the odd case $\int xK^2d\nu=0$ by parity. Thus $c_0=\int Fd\nu=\alpha_L$, proving the claimed upper bound.

## A sky saturating every degree

For even $L$ use latitude coordinates $x$ at 1 and all zeros of $K$. For odd $L$ use both endpoints and all zeros of $K$. These give positive quadrature rules for $\nu$ exact through degree $L$, as follows.

In the even case $\int K h\,d\nu=h(1)$ for $\deg h\le k$. Thus $K$ is orthogonal to polynomials of degree below $k$ with weight $1-x$. In the odd case $\int K h\,d\nu=[h(1)+(-1)^k h(-1)]/2$ through degree $k+1$, because the extra $P_{k+1}$ term has opposite parity. Hence the corresponding weight is $1-x^2$. In either case $K$ has $k$ simple interior zeros, since otherwise multiplying by the product of its interior sign-change factors contradicts orthogonality.

Interpolate on the stated nodes and integrate the interpolant. Division by the product of the node factors leaves a quotient of degree at most $k-1$ for every input of degree at most $L$. Orthogonality therefore makes the quadrature exact. For even $L$ the squared cardinal polynomials give positive weights. For odd $L$ use $(1-x^2)[K(x)/(x-x_i)]^2$ at each interior zero $x_i$, and $(1\pm x)K^2$ at the endpoints. These test polynomials vanish at every other node and have positive integrals. Since $F$ is one at the north pole and zero at all other nodes, its quadrature weight there is $\alpha_L$.

Use these weights on the corresponding latitudes about $n$, splitting each nonpolar weight equally among $L+1$ equally spaced azimuths. All harmonics with $0<|m|\le L$ average to zero. The remaining harmonics through degree $L$ integrate exactly by quadrature. Call this discrete sky $\mu_0$. Then $(1-q)\mu_0+q\delta_n$ realizes the proposed optimum, including the nonzero allowance $q$. This construction concerns positive weighted skies and does not require equality in a cardinality bound for equal-weight designs.

## Unequal limits and an uneven array

For simultaneous limits $\sqrt{r_j}\le q_j$ an exact replacement is the infimum of $c_0+\sum_{j=1}^L q_j|c_j|$ over the same nonnegative polynomials with $F(1)=1$. Rotation averaging about the trial direction preserves the atom and cannot increase any harmonic norm. For the averaged sky the constraints reduce to $|\int P_j(x)d\mu|\le q_j$ on latitude. The duality proof below applies with response $(P_1,\ldots,P_L)$ and a rectangular data set.

More generally, let $b(x)$ be a continuous vector of **normalized** linear responses to a direction, e.g. expected pulsar-pair correlations for a fixed monopole and waveform convention. Let $D$ be a nonempty compact convex joint uncertainty set for $\int b\,d\mu$, consistent with at least one sky. Put $h_D(u)=\max_{z\in D}u\cdot z$. The sharp upper bound for the fraction at a specified $n$ is
$$
\inf_{a,u}\ \{a+h_D(u):\ a+u\cdot b(x)\ge0\ \forall x,\quad a+u\cdot b(n)=1\}.
$$
An ellipsoid $D=\{z_0+Av:\|v\|_2\le s\}$ contributes $u\cdot z_0+s\|A^\top u\|_2$. This can carry correlated errors and nonuniform sky coverage, if the response and confidence set have actually been calibrated.

Integration proves the upper bound. For sharpness let $B$ be the compact convex hull of the response image. If a fraction at least $p\le1$ is impossible, $p b(n)+(1-p)B$ is disjoint from $D$. Strict separation yields $h_D(u)<p\,u\cdot b(n)+(1-p)m$ with $m=\min_x u\cdot b(x)$. Since $D$ meets $B$, $h_D(u)\ge m$. Normalize $(u\cdot b(x)-m)/(u\cdot b(n)-m)$ to obtain a certificate below $p$. If the optimum is one, the constant certificate suffices.

For unknown location maximize the directional bound over $n$. Marginal posteriors, a smoothed map, or incomplete harmonics require their own joint response treatment. The isotropic formula makes no assumption that the true intensity is band limited.
