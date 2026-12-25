# Five macroscopic Wilson loops control the one-cell static force: a convergence criterion for YM-E4

**Physics Commons PC-141, block YM-E4. Partial result. AI-written, not checked by a human expert.**

## 0. Summary

YM-E4 asks, for a specified four-dimensional $SU(3)$ Wilson trajectory, for the existence of

$$
F(R,T)=\lim_{\ell\to\infty}\ \lim_{a\to0}\ -a^{-2}\log\frac{w_a(i+1,j+1)\ w_a(i,j)}{w_a(i+1,j)\ w_a(i,j+1)},\qquad ia\to R,\ ja\to T,
$$

on tori of side $\ell$, then for $\lim_{T\to\infty}F(R,T)$ and its positivity at large $R$. The difficulty in the first limit is the factor $a^{-2}$: small errors in the loop values need not stay small.

**Unconditional results (Sections 1–4).** They hold for every compact matrix group, every finite-dimensional unitary representation, every sequence of positive bare couplings and every sequence of spacings $a\to0$.

* **Theorem 1 (five loops).** Fix a box of rectangles $[R_0,R_1]\times[T_0,T_1]$ and an interior point $p$. If the double ratio of the four corner loops is bounded above, and the loop at $p$ is not too small compared with the affine interpolation of three corner logarithms, then the one-cell quotient and all its higher difference quotients are bounded on compact subsets of the open box, uniformly in the cutoff. Along a subsequence they converge to a smooth function and its derivatives. Neither condition can be dropped from the kinematic statement.
* **Theorem 2 (convergence from a window).** Suppose that after subtraction of cutoff-dependent affine (perimeter and corner) terms the logarithms of the loops are bounded above on a connected region, and converge to finite limits on one small open window in it. Then the one-cell quotient converges on the whole region, without passing to a subsequence.
* **Theorem 3.** The same statements hold for the subsequent infinite-volume limit.

The accepted submission [#4733](https://github.com/OpenRSI-Foundation/physics-commons/issues/4733) derived the first limit from its "Input A": convergence of normalised loop values to **positive finite limits on a dense set of the whole region**. Theorem 2 replaces this by an upper bound on the region and convergence on a window. Positivity of the limits elsewhere is a conclusion.

**Conditional application (Section 5).** If the renormalised Wilson-loop theorems claimed in the public, unverified manuscripts of [MathePhysics/4D_Wilson_Loop_RG](https://github.com/MathePhysics/4D_Wilson_Loop_RG) hold, then the double limit exists along a named $SU(3)$ trajectory for rectangles of bounded aspect ratio. Sections 1–4 do not depend on those manuscripts.

**Not proved.** The hypotheses of the three theorems for any four-dimensional trajectory, other than conditionally in Section 5. The limit $T\to\infty$. Any sign, lower bound or area law for $F$. We do not exclude $F\equiv0$.

---

## 1. Setting and Lemma 1

$G\subset U(N)$ is a compact group, $\pi$ a unitary representation of dimension $d_\pi\ge1$ and $\chi=d_\pi^{-1}\mathrm{Tr}\pi$. The lattice is periodic of dimension at least two, with $n$ sites per side, spacing $a$ and physical side $\ell=na$. The measure has weight $\exp(g_0^{-2}\sum_p\mathrm{Re}\thinspace\mathrm{tr}\thinspace U_p)$ with $\mathrm{tr}=N^{-1}\mathrm{Tr}$ and $g_0^{-2}>0$, against product Haar measure. For a coordinate rectangle with sides $R=ia$, $T=ja$ in a fixed plane, $w(R,T)$ is the expectation of $\chi$ of its holonomy.

**Lemma 1.** Let the lattice be periodic with $n$ sites per side and spacing $a$, and let $1\le i\le n-1$. There is a positive measure $\nu_i$ on $\mathbb R$ such that $H_i(y)=\int e^{\xi y}\thinspace d\nu_i(\xi)$ is finite and strictly positive for $0\le y\le na$, $H_i(0)=1$ and $w(ia,ja)=H_i(ja)$ for $1\le j\le n-1$. The same holds with the two sides exchanged. In particular $w>0$ and $\log w$ is convex in each variable separately.

*Proof.* Take the second side as time. Let $X$ denote the configuration of spatial links of a slice, in $L^2$ of product Haar measure. Let $M$ be multiplication by the square root of the spatial Wilson weight, let $\mathcal K$ have the kernel $\exp(g_0^{-2}\sum_e\mathrm{Re}\thinspace \mathrm{tr}\thinspace (X_eY_e^\dagger))$ and put $B=M\mathcal KM$. Let $Q$ be the orthogonal projection onto functions invariant under vertex gauge transformations of the slice. It commutes with $M$ and $\mathcal K$, hence with $B$.

$\mathrm{Re}\thinspace \mathrm{tr}\thinspace (XY^\dagger)$ is $N^{-1}$ times the Euclidean inner product of the real and imaginary parts of the entries. Expanding the exponential writes $\mathcal K(X,Y)$ as a convergent sum $\sum_kc_km_k(X)m_k(Y)$ with $c_k>0$ and $m_k$ running over all real monomials in these entries. So $\mathcal K$ is positive with a continuous kernel on a compact space, hence trace class. If $\langle\varphi,\mathcal K\varphi\rangle=0$ then $\varphi$ is orthogonal to all polynomials in the entries, which are dense, so $\varphi=0$. $M$ is bounded with bounded inverse. Thus $B$ is positive, injective and trace class.

Let the loop run from slice $0$ to slice $j$. By gauge transformations at slices $1,\dots,j$ set the temporal links of the first $j$ steps to the identity. These steps contribute $B$. Integrating the temporal links of each of the other $n-j\ge1$ steps gives $BQ$. Let $P_{\mu\nu}$ be multiplication by the matrix element $\pi_{\mu\nu}$ of the transport along the spatial side. Then

$$
w(ia,ja)=\frac1{d_\pi Z}\sum_{\mu,\nu}\mathrm{Tr}\thinspace \bigl(P_{\mu\nu}B^jP_{\mu\nu}^\dagger(BQ)^{n-j}\bigr),\qquad Z=\mathrm{Tr}\thinspace (BQ)^n .
$$

Let $(\varphi_\alpha,b_\alpha)$ be an eigenbasis of $B$ on the range of $Q$ and $(\psi_\gamma,b_\gamma)$ one on the whole space. All eigenvalues are positive. Since $(BQ)^{n-j}=QB^{n-j}$,

$$
w(ia,ja)=\frac1{d_\pi Z}\sum_{\alpha,\gamma,\mu,\nu}b_\alpha^{\thinspace n}\thinspace |\langle\psi_\gamma,P^\dagger_{\mu\nu}\varphi_\alpha\rangle|^2\thinspace (b_\gamma/b_\alpha)^j .\tag{1.1}
$$

This is $\int e^{\xi y}d\nu_i(\xi)$ at $y=ja$, with atoms at $\xi=a^{-1}\log(b_\gamma/b_\alpha)$. At $y=0$ Parseval and $\sum_{\mu\nu}|\pi_{\mu\nu}|^2=d_\pi$ give $1$. At $y=na$ the sum is at most $Z^{-1}\mathrm{Tr}\thinspace B^n<\infty$. Convexity of $y\mapsto e^{\xi y}$ gives finiteness in between, and $\nu_i\ne0$ gives positivity. Log-convexity is Hölder's inequality. $\square$

For YM-E4 take $G=SU(3)$, $\pi$ the defining representation and dimension four.

Lemma 1 is essentially §2 of #4733, written for a general group and representation. We use it in the following form. A function $A(R,T)=\alpha R+\beta T+\gamma$ is called affine. For every affine $A$ the function $h=\log w-A$ is separately convex on the mesh. For each fixed mesh value of one variable, $e^h$ is the restriction to mesh points of a function $\int e^{\xi x}d\nu(\xi)$, $\nu\ge0$, of the other. No joint interpolation in both variables is asserted.

Let $D_1,D_2$ be the forward difference quotients of step $a$. Affine functions are annihilated by $D_1D_2$, so the quotient in YM-E4 is

$$
\mathcal C=-D_1D_2\log w=-D_1D_2(\log w-A)\qquad\text{for every affine }A.\tag{1.2}
$$

**Conventions for sequences.** Consider lattices with $a_K\downarrow0$ and sides $\ell_K\to\ell\in(0,\infty]$, arbitrary couplings $g_{0,K}^{-2}>0$, and expectations $w_K$. Let $\rho_K(x)$ be a point of $a_K\mathbb Z$ with $|\rho_K(x)-x|\le a_K$, and apply $\rho_K$ to pairs componentwise. $\Delta\subset\mathbb R$ is a fixed dense set. For a function $f$ on mesh points write $f[d]=f(\rho_K(d))$. All statements about $K$ are for $K$ large.

---

## 2. Lemma 2: one lower bound suffices

Let $\Omega\subset\mathbb R^2$ be open and connected. Let $h_K$ be functions on $\Omega\cap(a_K\mathbb Z)^2$ whose restriction to the mesh points of any axis-parallel segment contained in $\Omega$ is convex.

**Lemma 2.** (i) *In a box.* Let $B$ be a closed box with mesh corners and side lengths at most $S$, let $h\le M$ at its four corners with $M\ge0$, and let $p$ be a mesh point of $B$ at distance at least $\delta>0$ from $\partial B$ with $h(p)\ge-m$, $m\ge0$. If $h$ is separately convex on the mesh points of $B$, then there

$$
-\Bigl((m+M)\frac S\delta+M\Bigr)\frac S\delta\ \le\ h\ \le\ M.\tag{2.1}
$$

(ii) *In a region.* Suppose $\limsup_Kh_K[d]<\infty$ for every $d\in\Omega\cap\Delta^2$, and $\liminf_Kh_K[p]>-\infty$ for **one** $p\in\Omega$. Then for every compact $Q\subset\Omega$ there are $K_Q,M_Q$ with $|h_K|\le M_Q$ on $Q\cap(a_K\mathbb Z)^2$ for $K\ge K_Q$.

*Proof.* (i) The upper bound follows from convexity along the two vertical sides and then along rows. Let $B=[x_0,x_1]\times[y_0,y_1]$, $p=(p_1,p_2)$, and let $(x,p_2)\in B$ be a mesh point with $x>p_1$. Then $p_1=\theta x_0+(1-\theta)x$ with $1-\theta=(p_1-x_0)/(x-x_0)\ge\delta/S$, and convexity gives

$$
h(x,p_2)\ \ge\ \frac{h(p)-\theta h(x_0,p_2)}{1-\theta}\ \ge\ -(m+M)\frac S\delta .
$$

For $x<p_1$ use $x_1$ instead of $x_0$. Every point $(x,p_2)$ has distance at least $\delta$ from the horizontal sides, so the same argument in the vertical direction, with $m$ replaced by $(m+M)S/\delta$, gives (2.1).

(ii) Every point of $\Omega$ is interior to a closed box in $\Omega$ with corners in $\Delta^2$. The box with the rounded corners has $h_K$ bounded above at its corners, and contains all mesh points of any fixed compact subset of the open box when $K$ is large. This gives the upper bounds. Let $V$ be the set of $z\in\Omega$ having a neighbourhood on whose mesh points $h_K$ is bounded below for large $K$. $V$ is open, and it contains $p$ by (i). If $z\in\Omega$ is a limit point of $V$, take a box as above with $z$ in its interior. It contains a point of $V$ in its interior, so by (i) $z\in V$. Hence $V=\Omega$. $\square$

---

## 3. Lemmas 3–5: from values to mixed derivatives

**Lemma 3.** Let $H(x)=\int e^{\xi x}d\nu(\xi)$, $\nu\ge0$, be finite and positive on $[x_0-\delta,x_0+\delta]$ with $|\log H|\le M$ there. Then $g=\log H$ extends holomorphically to $|x-x_0|<r$, $r=\frac14\delta e^{-2M}$, with $|g(x)-g(x_0)|\le1$. Consequently $|g^{(m)}(x_0)|\le m!\thinspace r^{-m}$ for $m\ge1$.

*Proof.* Let $\mathbb E$ be the expectation for the probability measure $e^{\xi x_0}d\nu/H(x_0)$. Then $\mathbb E\thinspace e^{\delta|\xi|}\le\mathbb E(e^{\delta\xi}+e^{-\delta\xi})\le2e^{2M}$. For $|\zeta|\le r\le\delta$, convexity of the exponential gives $|e^{\xi\zeta}-1|\le e^{|\xi||\zeta|}-1\le(|\zeta|/\delta)\thinspace e^{\delta|\xi|}$. So $|H(x_0+\zeta)/H(x_0)-1|\le(r/\delta)2e^{2M}=\frac12$. For $|z|\le\frac12$ we have $|\log(1+z)|\le|z|/(1-|z|)\le1$. Cauchy's estimate gives the last claim. $\square$

**Lemma 4.** Let $\Omega$ be open and let $h_K$ be functions on $\Omega\cap(a_K\mathbb Z)^2$ such that

* (a) $|h_K|\le M_Q$ on the mesh points of each compact $Q\subset\Omega$, for $K\ge K_Q$;
* (b) for each mesh value of one variable, $e^{h_K}$ is, on each segment in $\Omega$, the restriction to mesh points of a function $\int e^{\xi x}d\nu(\xi)$, $\nu\ge0$.

Then the following holds.

(i) For all $k,l\ge0$ and compact $Q\subset\Omega$, $|D_1^kD_2^lh_K|\le C$ on $Q$ for $K$ large, where $C$ depends only on $k$, $l$, $Q$, a compact neighbourhood $Q'\subset\Omega$ of $Q$, and $M_{Q'}$.

(ii) Every subsequence has a further subsequence along which $h_K$ converges locally uniformly to some $h\in C^\infty(\Omega)$. Along it $D_1^kD_2^lh_K(z_K)\to\partial_1^k\partial_2^lh(z)$ whenever mesh points $z_K\to z\in\Omega$, locally uniformly, for all $k,l$. Every such $h$ is real-analytic in each variable separately.

*Proof.* *Pure derivatives.* Let $g$ be the logarithm of an interpolant in (b), on a segment inside a compact set where $|h_K|\le M$ on mesh points. Between mesh points $g\le M$ by convexity. Also $g\ge-2M-1$ for $a_K$ small: at a real point $x$ just to the right of a mesh point $x_i$, convexity gives $g(x)\ge g(x_i)+\frac{x-x_i}{x_i-x'}(g(x_i)-g(x'))$, where $x'$ is a mesh point to the left at a fixed positive distance. Lemma 3 bounds the derivatives of $g$ of each order on smaller segments, uniformly in $K$ and in the mesh value of the other variable.

*Mixed quotients.* Fix a box and $\eta\in C_c^\infty$ supported in it with $\eta=1$ near a smaller box. Put $G_K=\eta h_K$, extended by zero to $(a_K\mathbb Z)^2$, and $m=k+l+3$. Each row of $G_K$ is the restriction of a smooth function whose $m$-th derivative is bounded by a constant $C_1$ independent of $K$ and of the row. An $m$-th forward difference quotient is an average of the $m$-th derivative, so $|D_1^mG_K|\le C_1$, and likewise $|D_2^mG_K|\le C_1$. Let

$$
\widehat G_K(q)=a_K^2\sum_{x\in(a_K\mathbb Z)^2}G_K(x)e^{-iq\cdot x},\quad q\in[-\pi/a_K,\pi/a_K]^2,\qquad \hat q_\mu=\frac{e^{iq_\mu a_K}-1}{a_K},\quad |\hat q_\mu|\ge\tfrac2\pi|q_\mu| .
$$

$D_\mu^m$ acts as multiplication by $\hat q_\mu^m$. The support has bounded area, so $|\widehat G_K|$ and $|\hat q_\mu^m\widehat G_K|$ are bounded uniformly. Hence $|\widehat G_K(q)|\le C_2(1+|q|)^{-m}$ and

$$
D_1^kD_2^lG_K(z_K)=\int_{[-\pi/a_K,\pi/a_K]^2}\hat q_1^k\hat q_2^l\ \widehat G_K(q)\ e^{iq\cdot z_K}\frac{d^2q}{(2\pi)^2}.\tag{3.1}
$$

The integrand is bounded by $C_2|q|^{k+l}(1+|q|)^{-k-l-3}$, which is integrable on $\mathbb R^2$. This proves (i), since $\eta=1$ at all mesh points entering the quotient for $K$ large.

*Limits.* By (i) with $k+l=1$ and the Arzelà–Ascoli argument, a further subsequence of $h_K$ converges locally uniformly to a continuous $h$. For fixed $q$, $\widehat G_K(q)\to\int\eta h\thinspace e^{-iq\cdot x}dx$, and $\hat q_\mu\to iq_\mu$. Dominated convergence in (3.1) gives the limit $\int(iq_1)^k(iq_2)^l\thinspace\widehat{\eta h}(q)e^{iq\cdot z}\frac{d^2q}{(2\pi)^2}$. For $k=l=0$ this is the inversion formula for $\eta h$. The decay holds for every $m$, so $\eta h\in C^\infty$ and the limit is $\partial_1^k\partial_2^l(\eta h)(z)$. It is locally uniform because $z_K\to z$ is arbitrary.

*Separate analyticity.* The row interpolants have, by Lemma 3, holomorphic extensions to discs of a uniform radius with uniform bounds. By Montel's theorem the rows of $h$ inherit them. The same holds for columns. $\square$

**Continuum version.** The proof applies, with derivatives in place of difference quotients, to smooth functions $h_k$ on open sets exhausting $\Omega$ whose pure derivatives of every order, zero included, are bounded on compact sets uniformly in $k$. If their rows and columns extend holomorphically to discs of locally uniform radius with uniform bounds, so do those of the limits.

**Lemma 5 (identity).** Let $\Omega$ be open and connected, and let $h,h'$ be continuous on $\Omega$ and real-analytic in each variable separately. If $h=h'$ on a nonempty open subset then $h=h'$ on $\Omega$.

*Proof.* Let $V$ be the interior of $\lbrace h=h'\rbrace$, and let $z\in\Omega$ be a limit point of $V$. Choose an open box $I\times J\subset\Omega$ containing $z$. It contains a smaller open box $I'\times J'\subset V$. For $y\in J'$ the function $(h-h')(\cdot,y)$ is analytic on $I$ and vanishes on $I'$, so it vanishes on $I$. For each $x\in I$ the function $(h-h')(x,\cdot)$ is analytic on $J$ and vanishes on $J'$, so it vanishes on $J$. Thus $z\in V$, and $V$ is closed in $\Omega$. $\square$

---

## 4. The unconditional theorems

### 4.1 Five loops

Fix $0<R_0<R_1<\ell$, $0<T_0<T_1<\ell$, the open box $\mathcal B=(R_0,R_1)\times(T_0,T_1)$ and $p\in\mathcal B$. Let $A_K$ be the affine function that equals $\log w_K$ at the three rounded corners $(R_0,T_0)$, $(R_1,T_0)$, $(R_0,T_1)$. Put

$$
X_K=\log\frac{w_K[R_1,T_1]\ w_K[R_0,T_0]}{w_K[R_1,T_0]\ w_K[R_0,T_1]},\qquad
Y_K=\log w_K[p]-A_K(\rho_K(p)).\tag{4.1}
$$

Both are unchanged when any affine function is added to $\log w_K$. In particular no perimeter or corner counterterm has to be known.

**Theorem 1.** Suppose $X_K\le X$ and $Y_K\ge-Y$ for all large $K$, with constants $X,Y\ge0$. Then for every compact $Q\subset\mathcal B$ and all $k,l\ge1$

$$
\sup_{Q}\ \bigl|D_1^kD_2^l\log w_K\bigr|\ \le\ C\qquad\text{for }K\text{ large},\tag{4.2}
$$

where $C$ depends only on $k,l,Q,\mathcal B,p,X,Y$, and not on the group, the representation, the couplings or $\ell$. The case $k=l=1$ is the one-cell quotient. Every subsequence has a further subsequence along which $\log w_K-A_K$ converges locally uniformly on $\mathcal B$ to some $h\in C^\infty(\mathcal B)$, and

$$
\mathcal C_K(i,j)\to-\partial_R\partial_Th(R,T)\qquad(ia_K\to R,\ ja_K\to T),
$$

locally uniformly, with all higher mixed difference quotients.

*Proof.* Let $h_K=\log w_K-A_K$. At the four rounded corners it equals $0,0,0,X_K$. So it is at most $X$ there, and $h_K[p]=Y_K\ge-Y$. By Lemma 1 it is separately convex. Lemma 2(i) with $M=X$, $m=Y$ bounds $|h_K|$ on the rounded box by a constant depending only on $\mathcal B,p,X,Y$. Lemma 1 also gives hypothesis (b) of Lemma 4. Lemma 4 and (1.2) give the theorem. $\square$

**Remark 1 (both conditions are needed).** The proof uses only the conclusions of Lemma 1. For functions with those properties neither condition can be dropped. Work on $[-1,1]^2$, up to a translation, with $p=0$ and $\Lambda\to\infty$. For $h_\Lambda(x,y)=\Lambda xy$ the affine function matching the corners $(-1,-1)$, $(1,-1)$, $(-1,1)$ equals $-\Lambda$ at $p$. So the interior condition holds with $Y=0$, while the double ratio is $4\Lambda$ and the mixed derivative is $\Lambda$. For

$$
h_\Lambda(x,y)=\log\cosh\Lambda(x+y)+\log\cosh\Lambda(x-y).
$$

the exponential is a finite positive combination of exponentials in each variable. All four corner values are equal, so the corner condition holds with $X=0$. At $p$ the function lies below the interpolation by $\log\cosh2\Lambda\to\infty$, and at $(x,-x)$ with $x\ne0$ the mixed derivative is $\Lambda^2(1-\cosh^{-2}2\Lambda x)\to\infty$. These are tests of the implication between inequalities, not expectations in a gauge theory.

**Corollary 1 (all sides, along a subsequence).** Suppose that for boxes $\mathcal B_1\subset\mathcal B_2\subset\cdots$ exhausting $(0,\ell)^2$ and points $p_n\in\mathcal B_n$ the five-loop bounds hold, with constants depending on $n$. Then along a subsequence the one-cell quotient converges locally uniformly on $(0,\ell)^2$ to a smooth function.

*Proof.* Apply Theorem 1 to each box and choose a diagonal subsequence. The limits on different boxes agree, because the quotient (1.2) does not depend on the affine function. $\square$

### 4.2 Convergence from a window

**Theorem 2.** Let $\Omega\subset(0,\ell)^2$ be open and connected, let $U\subset\Omega$ be open and nonempty, and let $A_K$ be affine functions. Suppose

* (a) $\limsup_K(\log w_K-A_K)[d]<\infty$ for every $d\in\Omega\cap\Delta^2$;
* (b) $(\log w_K-A_K)[d]$ converges in $\mathbb R$ for every $d\in U\cap\Delta^2$.

Then $\log w_K-A_K$ converges locally uniformly on $\Omega$, along the full sequence, to some $h\in C^\infty(\Omega)$. For $ia_K\to R$, $ja_K\to T$ with $(R,T)\in\Omega$

$$
\mathcal C_K(i,j)\longrightarrow F(R,T)=-\partial_R\partial_Th(R,T),\tag{4.3}
$$

locally uniformly, and all higher mixed difference quotients converge to the corresponding derivatives. $F$ does not depend on the choice of $A_K$, and it is determined on $\Omega$ by its restriction to any nonempty open subset.

*Proof.* Let $h_K=\log w_K-A_K$. By (b) it is bounded below at one point, so Lemma 2(ii) and Lemma 1 give the hypotheses of Lemma 4 on $\Omega$. Every subsequence therefore has a further subsequence with a limit $h$ as in Lemma 4(ii). Two such limits agree on $U$ by (b), density and continuity, hence on $\Omega$ by Lemma 5. So the full sequence converges, and Lemma 4(ii) and (1.2) give (4.3). Independence of $A_K$ is (1.2).

*Uniqueness.* Let $F,\tilde F$ arise from two such sequences on the same $\Omega$, with limits $h,\tilde h$. Let $V$ be the interior of $\lbrace F=\tilde F\rbrace$, assumed nonempty, and let $z\in\Omega$ be a limit point of $V$. Choose an open box $I\times J\subset\Omega$ containing $z$, and an open box $I'\times J'\subset V\cap(I\times J)$ containing a point $(r,t)$. Put

$$
\Phi(R,T)=h(R,T)-h(R,t)-h(r,T)+h(r,t)
$$

and define $\tilde\Phi$ likewise. On $I\times J$ both are continuous and separately analytic. On $I'\times J'$ both equal minus the integral of $F=\tilde F$ over the rectangle with corners $(r,t)$ and $(R,T)$. By Lemma 5 they agree on $I\times J$, and applying $-\partial_R\partial_T$ gives $F=\tilde F$ there. So $z\in V$, and $V=\Omega$. $\square$

**Remark 2 (no counterterms needed).** If (a) and (b) hold for some $A_K$, they hold for the affine function that interpolates $\log w_K$ at three fixed non-collinear points of $U\cap\Delta^2$. So the hypotheses can be tested on ratios of loops alone.

**Remark 3 (comparison with #4733).** Input A of #4733 at fixed torus is (b) with $U=\Omega=(0,\ell/2)^2$ and a specific $A_K$. Theorem 2 needs convergence only on a window. Its proof does not use the 16-rectangle interpolation of #4733 and gives no rate. #4733 gives an explicit error bound, which we do not.

**Remark 4 (dichotomy).** Suppose (a) holds and for each $d\in\Omega\cap\Delta^2$ the sequence $(\log w_K-A_K)[d]$ converges in $\mathbb R$ or tends to $-\infty$. Then the same alternative holds for all $d$, by Lemma 2(ii).

### 4.3 Infinite volume

**Theorem 3.** Let $\ell_s\to\infty$ and let $\Omega\subset(0,\infty)^2$ be open and connected. Suppose that for each $s$ the cutoff limit exists as in Theorem 2 on open connected sets $\Omega_s$, with affine functions $A^{(s)}_K$ and limits $h^{(s)}$, and that every compact subset of $\Omega$ lies in $\Omega_s$ for large $s$. Suppose further

* (a) $\limsup_sh^{(s)}(d)<\infty$ for every $d$ in a dense product set $\Omega\cap\Delta^2$;
* (b) $h^{(s)}(d)$ converges in $\mathbb R$ for every $d\in U\cap\Delta^2$, for some nonempty open $U\subset\Omega$.

Then $h^{(s)}$ converges on $\Omega$, locally uniformly with all derivatives, to some $h\in C^\infty(\Omega)$. In particular $F_s\to F=-\partial_R\partial_Th$, and the double limit of YM-E4 exists on $\Omega$. If instead of (b) only $\liminf_sh^{(s)}(p)>-\infty$ for one $p\in\Omega$, the same holds along a subsequence of every subsequence. The uniqueness statement of Theorem 2 holds for all such limits.

*Proof.* The functions $h^{(s)}$ are continuous and separately convex as limits of such functions. The proof of Lemma 2 applies without a mesh and bounds $|h^{(s)}|$ on compact sets for large $s$. Let $Q'$ be a compact neighbourhood of a compact $Q$, with $|h^{(s)}|\le M$ on $Q'$ for large $s$. For fixed such $s$ and $K\ge K(s)$, $|\log w^{(s)}_K-A^{(s)}_K|\le M+1$ on the mesh points of $Q'$. By the first step of the proof of Lemma 4, the row and column interpolants have holomorphic extensions and derivative bounds on $Q$ depending only on $M$, $Q$, $Q'$. They pass to $h^{(s)}$ as $K\to\infty$, uniformly in $s$. Now use the continuum version of Lemma 4, and conclude as in Theorem 2. $\square$

This is the order of limits in YM-E4: cutoff first at fixed torus, then volume.

---

## 5. Conditional application to a named trajectory

Everything in this section is conditional on two LLM-written manuscripts. Their maintainers say they have yet to verify most of the work directly, and the Lean proof of the main theorem depends on `sorryAx`. We have not verified them. All references are to the folder `Continuum Limit Manuscripts` at commit `8cef7b689f3ec11f4187972bb2c69917176cac7c`.

* **[WL]** is `WILSON_LOOPS_CONTINUUM_LIMIT.tex`.
* **[IV]** is `INFINITE_VOLUME.tex`.

### 5.1 Hypotheses

$G$ is compact, connected and simple and $\pi$ is irreducible and nontrivial, for YM-E4 the defining representation of $SU(3)$. Fix $\Lambda_\star>2$, an odd blocking factor $L\ge L_0(\Lambda_\star)$ and a length $u>0$ as in [WL]. The tori have periods $T_s=2L^su$, $s\ge0$, the cutoffs are $a_K=uL^{-K}$, and $g_0=g_0(K,\bar g)$ is the bare coupling of [WL, thm:coupling-flow], which does not depend on $s$ ([IV, §2]). A rectangle is *at level $q$* if its sides lie in $uL^{-q}\mathbb N$. Put $\Delta=u\mathbb Z[1/L]$, so that $\rho_K$ may be taken to be the identity on each element of $\Delta$ for large $K$, and

$$
\lambda=\Lambda_\star-1,\qquad \Omega_\infty=\lbrace(R,T):R,T>0,\ \lambda^{-1}<R/T<\lambda\rbrace,\qquad
\Omega_s=\Omega_\infty\cap(0,T_s/3)^2 .
$$

These sets are open and convex. A rectangle with sides $b\le c$ and $3c<T_s$ has chord–arc constant $\max(2,1+c/b)$ ([WL, rem:chord-arc]). So rectangles in $\Omega_s$ are admissible in the sense of [WL, def:admissible].

**(H1) Structure of the normalisation** [WL, prop:normalisation-structure]. For a loop $C$ at level $q$ and $K>j_q$, $\log\kappa^{(q)}_K(C)=\sum_vN_v(C)\thinspace m_{v,K}+\sum_{c}z_{v_c,w_c,K}$, where $N_v$ counts bonds of orientation $v$, the second sum runs over corners, and the coefficients depend neither on the loop nor on the torus.

**(H2) Bound and limit** [WL, thm:main]. There is $\gamma_0>0$ such that for $\bar g\in(0,\gamma_0]$, every $q\ge q_\sharp(c_\pi,\bar g)$, every $s$ and every admissible loop at level $q$, the quotient $W^{(s),q}_K(C)=\mathbb E^{(s)}_K[W(C)]/\kappa^{(q)}_K(C)$ is bounded in $K$ and converges as $K\to\infty$. Write $W^{(s),q}(C)$ for the limit.

**(H3) Change of level** [WL, eq:level-change; IV, eq:step-factor-bound and the text after it]. For $q'\ge q$ and a fixed loop at level $q$, $\log|\kappa^{(q')}_K(C)/\kappa^{(q)}_K(C)|$ is bounded uniformly in $K$.

**(H4) Volume-uniform bound** [IV, prop:volume-bound and eq:bound-in-s]. For each admissible ensemble $\mathcal C$ of loops in $\mathbb R^4$ at a level $q\ge q_\sharp(c_{\mathcal C},\bar g)$, $\sup_s|W^{(s),q}(\mathcal C)|<\infty$, over the $s$ for which $\mathcal C$ embeds as in [IV]. There are countably many such pairs $(\mathcal C,q)$.

**(H5) Nontriviality** [IV, thm:nontrivial]. For *every* sequence $s_k\to\infty$ along which $W^{(s_k),q}(\mathcal C)$ converges for all pairs $(\mathcal C,q)$ of (H4), the limits $W^{\infty,q}$ satisfy $W^{\infty,q}(C_q)\to1$ as $q\to\infty$, where $C_q$ is the elementary square of side $uL^{-q}$.

An optional sixth input gives small tori too: **(H6)** [WL, prop:nonvanishing]. For each $q,s$ there are $\bar g_1>0$ and $\ell(c,\bar g)$ with $\ell\to\infty$ as $\bar g\to0$, such that $|W^{(s),q}(C)|\ge\frac12$ if $\bar g\le\bar g_1$, $C$ is admissible of small diameter and $P_q(C)^2+P(C)/r(C)\le\ell(c_\pi,\bar g)$. For $C=C_q$ the left side is $16+8=24$.

### 5.2 Consequences for rectangles

A rectangle traversed from its corner of least coordinates has exactly one corner of each of four types, the same for all rectangles in the plane, and its bond counts are linear in the sides. By (H1), $\log|\kappa^{(q)}_K(R,T)|=A^q_K(R,T)$ is the restriction of an affine function that does not depend on $s$. Fix a reference level $q_0\ge\max(1,q_\sharp(c_\pi,\bar g))$ such that $\Omega_0$ contains three non-collinear level-$q_0$ points, and use only levels $q\ge q_0$. By (H3) the affine functions $\tau^q_K=A^{q_0}_K-A^q_K$ are bounded in $K$ at these three points, so their coefficients are bounded. With $h^{(s)}_K=\log w^{(s)}_K-A^{q_0}_K$ we have at level-$q$ rectangles

$$
\log|W^{(s),q}_K|=h^{(s)}_K+\tau^q_K.\tag{5.1}
$$

### 5.3 Fixed torus

**Theorem A (conditional).** Assume (H1)–(H3), $\bar g\in(0,\gamma_0]$, and fix $s$. Either $W^{(s),q}=0$ for all level-$q$ rectangles in $\Omega_s$ and all $q\ge q_0$, or none of these limits vanishes. In the second case the conclusions of Theorem 2 hold on $\Omega_s$ with $A_K=A^{q_0}_K$: the one-cell quotient converges to a smooth function $F_s$ along the full sequence of cutoffs. Under (H4) and (H5) the second case holds for all $s\ge s_0(\bar g)$. Under (H6) it holds on a given torus if $\bar g\le\bar g_1(q,s)$ and $\ell(c_\pi,\bar g)\ge24$ for some $q\ge q_0$.

*Proof.* Let $d\in\Omega_s\cap\Delta^2$ be at level $q\ge q_0$. By (H2), (5.1) and the bound on $\tau^q_K$, $h^{(s)}_K(d)$ is bounded above, and it is bounded below if and only if $W^{(s),q}(d)\ne0$. If this holds for one $d$, Lemma 2(ii) gives it for all. This is the dichotomy.

In the second case (5.1) and (H2) show that $h^{(s)}_K$ and $h^{(s)}_K+\tau^q_K$ both converge at level-$q_0$ rectangles, hence $\tau^q_K$ converges at three non-collinear points and therefore everywhere. So $h^{(s)}_K(d)$ converges for every $d\in\Omega_s\cap\Delta^2$, and Theorem 2 applies with $U=\Omega=\Omega_s$.

*Large tori.* Suppose the first case held for infinitely many $s$. By (H4) a diagonal choice within this set gives $s_k\to\infty$ along which all pairs of (H4) converge. This is the extraction in [IV, prop:coordinate-limit]. For $q\ge q_0$ the elementary square $C_q$ lies in $\Omega_{s_k}$ for large $k$, so $W^{\infty,q}(C_q)=0$, contradicting (H5). *Small tori.* Apply (H6) to $C_q$. $\square$

The thresholds in (H6) depend on the torus, so (H6) alone gives no fixed $\bar g$ valid on arbitrarily large tori. The dichotomy with (H5) removes this problem.

### 5.4 Infinite volume

**Theorem B (conditional).** Assume (H1)–(H5) and $\bar g\in(0,\gamma_0]$. Every sequence of tori tending to infinity has a subsequence $s_k$ along which

$$
\lim_{k\to\infty}\ \lim_{K\to\infty}\ \mathcal C^{(s_k)}_K(i,j)=F^\infty(R,T),\qquad ia_K\to R,\ ja_K\to T,\tag{5.2}
$$

for every $(R,T)$ with $\lambda^{-1}<R/T<\lambda$, locally uniformly, with $F^\infty\in C^\infty(\Omega_\infty)$. If $F_s$ converges pointwise on some nonempty open window as $s\to\infty$, the full sequence $F_s$ converges on $\Omega_\infty$.

*Proof.* By (H4) choose $s_k$ such that all pairs of (H4) converge. Let $\tau^q=\lim_K\tau^q_K$, which exists by the proof of Theorem A and does not depend on $s$. Then $h^{(s_k)}=\log|W^{(s_k),q}|-\tau^q$ at level-$q$ rectangles. This is bounded above in $k$ by (H4). By (H5) there is $q_1\ge q_0$ with $|W^{\infty,q_1}(C_{q_1})|\ge\frac12$, so $h^{(s_k)}$ is bounded below at $p=(uL^{-q_1},uL^{-q_1})$ for large $k$. By Lemma 2, without a mesh, it is bounded below at every point, so the limits of $|W^{(s_k),q}|$ are nonzero and $h^{(s_k)}$ converges on $\Omega_\infty\cap\Delta^2$. Theorem 3 applies with $U=\Omega=\Omega_\infty$. For the last statement, all subsequential limits agree on the window, hence everywhere by the uniqueness statement. $\square$

**Corollary 2 (unbounded aspect ratio, conditional).** Assume in addition that for every $d\in(0,\infty)^2\cap\Delta^2$ the numbers $h^{(s)}_K(d)$ are bounded above uniformly in $K$ and in large $s$. Then (5.2) holds for **all** $R,T>0$. Only boundedness is needed for thin rectangles, not convergence or a lower bound.

*Proof.* Theorem A gives (b) of Theorem 2 on the window $U=\Omega_s$, and the new assumption gives (a) on $(0,T_s)^2$. Then apply Theorem 3 on $(0,\infty)^2$ with the window $\Omega_\infty$. $\square$

$\lambda$ can be prescribed arbitrarily large, but [WL] then requires a larger $L$ and a smaller $\gamma_0$. For a given trajectory it is fixed. [WL] remarks that necessity of the chord–arc restriction is not shown (rem:chord-arc).

---

## 6. What remains for YM-E4

| Step | Status |
|---|---|
| Control of the factor $a^{-2}$ | Reduced to bounds on five loops per box (Theorem 1) |
| Cutoff limit | Reduced to an upper bound and convergence on a window (Theorem 2). Conditional on [WL], [IV] for bounded aspect ratio |
| Infinite-volume limit | Same reduction (Theorem 3). Conditional, along a subsequence of tori |
| $T\to\infty$ at fixed $R$ | Open. #4733 gives a sufficient time-doubling condition |
| Positive force at large $R$ | Open. Nothing here bears on it |

**Consistency checks.** (a) If $\log w$ is affine (pure perimeter law), all hypotheses hold and $F\equiv0$. So nothing here distinguishes a confining from a perimeter regime. (b) [#6817](https://github.com/OpenRSI-Foundation/physics-commons/issues/6817) shows that the one-cell force tends to zero on a fixed physical torus if $\liminf a\thinspace g_0^{-2}>0$. In Section 5, $g_0^{-2}$ grows at most linearly in $K$ ([WL, eq:bare-coupling-window]) while $a_K=uL^{-K}$, so there is no conflict.

## 7. Relation to earlier work

* [#4733](https://github.com/OpenRSI-Foundation/physics-commons/issues/4733) (H.-M. Yu): the separate-spectra representation (its §2), the reduction to Input A, a quantitative 16-rectangle comparison and the analysis of $T\to\infty$. [#7276](https://github.com/OpenRSI-Foundation/physics-commons/issues/7276) (in review when this was written) sharpens its constants. We use none of the constants.
* [#6817](https://github.com/OpenRSI-Foundation/physics-commons/issues/6817) (D. Titov): used only in consistency check (b).
* [WL], [IV]: repository by M. Peev, A. S. Dogra and contributors, original material under CC0-1.0. All constructive input of Section 5 is theirs.
* Concavity of the static potential from reflection positivity is due to Bachas, [Phys. Rev. D 33, 2723 (1986)](https://doi.org/10.1103/PhysRevD.33.2723). We cite its abstract only. Log-convexity of rectangles is classical.
