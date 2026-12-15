# Can nonlinear spacetimes approach the R2 bound?

[R2 assumptions](../../r2.html) · [Coefficients on a ray](../stability/README.md) · [Русский](README.ru.md)

**Arbitrarily close, with equality excluded.** We construct local solutions of the spherical Einstein equations with a massless scalar and nonzero transverse radiation. Both sharp coefficients survive on the selected ray. The bound concerns the radius of one sphere.

**What failed.** Approaching the limit is incompatible with trapping along a fixed future outgoing interval at radius at least one. Initial convergence of the ingoing light bundle already rules out approaching this limit.

## 1. Precise claim

In units $\Lambda=8\pi G_{\mathrm N}=1$ use $g=-2c\,du\,dv+r^2d\Omega^2$ with $c>0$ and both coordinates increasing to the future. Set $h=\log c$, $R=r^2$. On $v=0$ choose $h=0$, starting at $u=0$ and ending at the sphere $S$ at $u=1$. Write $b=r(S)$ and $K=R_v$. Assume

$$
0<x<1,\quad P=\frac{x}{1-x},\quad r(u,0)>0\quad(-P<u\le1),
$$

$$
0\le\phi_u^2\le G<\infty\quad(0\le u\le1),\quad G>0,\quad
r_u(S)<0,\quad K(0)>0>K(1).
$$

Here $P$ is an available past affine length. Maximality is not required. For $r>0$ a sphere is strictly trapped when both future radial derivatives are negative.

$$
z=1-u,\quad f(z)=r(1-z,0)/b,\quad \nu=f'(0)>0,\quad
a(z)=\phi_u(1-z,0)^2/2,\quad A=G/2 .
$$

Put $d=1-x$, $w=1-dz$, $Q(y)=wy'+dy$. Follow $F=\cos(\sqrt A z)$ up to the first zero of $Q(F)$ on $[0,1]$ while $F>0$. Call the switch $\delta$ and continue linearly as $F(\delta)w/w(\delta)$. If no zero occurs, set $\delta=1$.

$$
m=F(1),\quad I=\int_0^1F^2,\quad D=b^{-2}-I,\quad
E=\int_0^1|a-A\mathbf{1}_{(0,\delta)}| .
$$

**Local theorem.** For smooth solutions in a neighbourhood of the ray at fixed $x,G$, the supremum is $b_*=I^{-1/2}>1$, with $b<b_*$. For $0<E\to0$ we have $\liminf D/E^p\ge C_p$. Sequences realise each limiting coefficient.

$$
\delta<1:\quad C_2=\frac{1}{2A}\int_\delta^1 F^2,\qquad
\delta=1:\quad C_3=\frac{m^2}{3A^2}.
$$

The subscript gives the power $p$. Using the error in $\phi_u^2$ instead of half that quantity divides the coefficients by $2^p$.

## 2. Backreaction and proof

The following system follows from $\operatorname{Ric}=g+d\phi\otimes d\phi$ and $\Box_g\phi=0$. Compare [Costa, § 2, equations (6)–(12)](https://arxiv.org/pdf/2005.03434#page=4) with $\Omega^2=2c$ and $\phi=\sqrt2\,\phi_{\mathrm{Costa}}$.

$$
r_{uv}=\frac{c(R-1)/2-r_u r_v}{r},\qquad
h_{uv}=\frac{c+2r_u r_v}{r^2}-\phi_u\phi_v,\qquad
\phi_{uv}=-\frac{r_u\phi_v+r_v\phi_u}{r}.
$$

$$
C_i=r_{ii}-h_i r_i+r\phi_i^2/2=0\quad(i=u,v),\qquad
(r C_u)_v=(r C_v)_u=0 .
$$

The last identities follow by substituting the mixed equations and propagate the constraints from the initial characteristics. At $v=0$ we have $f''=-af$ and $K'=R-1$ in $u$. Thus $J=\int_0^1R\,du<1$. The [ray identity and estimates, §§ 2–4](../stability/README.md) imply both lower limits and

$$
D\ge\sigma+m^2\nu(2\delta-\delta^2),\qquad
\sigma=b^{-2}-\int_0^1 f^2=(1-J)/b^2>0 .
$$

For the reverse direction take the smooth profiles of § 5 of the same study. Remove a layer of width $\varepsilon$ just before $\delta$. For an interior switch add a layer of width $\ell=\varepsilon+O(\varepsilon^2)$ just after $\delta$, tuned to $Ff'-F'f=\nu$ at one before smoothing. Use $a=A\alpha^2$ with smooth cutoffs of width $\varepsilon^6$, $\nu=\sigma=\varepsilon^4$, $b=(\int f^2+\sigma)^{-1/2}$.

On $v=0$ set $\phi_u=\sqrt{2A}\,\alpha(1-u)$ and $r=bf(1-u)$. Extend the field constantly and the radius linearly to the past. The inequality $Q(f)(1)>0$ ensures positivity back to $-P$. On $u=0$ prescribe $h=0$, $\phi=qv$, matching the corner value. With $r_0=bf(1)$ take

$$
q=1/4,\quad k=q/\sqrt2,\quad d_0=\frac{b^2\sigma}{4r_0},\qquad
r(0,v)=r_0\cos(kv)+d_0\sin(kv)/k.
$$

Both constraints hold, $K(0)=b^2\sigma/2=-K(1)$ and $r_u(S)=-b\nu$. The transverse flux is nonzero.

**Existence on a common strip.** For given $Y=(r,h,\phi)$ in $C^1[0,1]$ the three equations in $u$ for $Z=Y_v$ form a linear inhomogeneous system with given $Z(0,v)$. On bounded sets with $r$ bounded away from zero the coefficients are bounded and Lipschitz in $Y,Y_u$. Integration and Grönwall give a uniform local Lipschitz estimate for $Y\mapsto Z$ in $C^1$, since the equations also bound $Z_u$.

The initial profiles have $r\ge m/2$ for small $\varepsilon$ and uniformly bounded first derivatives independently of smoothing. The Banach space existence theorem for $dY/dv=Z[Y,v]$ gives a common strip $|v|<V$ for $0\le u\le1$. Each further differentiation in $u$ gives a linear estimate in the highest derivative, preserving smoothness. The past segment may require a narrower strip for each profile. The piecewise smooth examples below use the same argument with one-sided derivatives on panels and continuous $Y,Z$.

The full local system thus preserves the specified trace and the values of $D,E$ of both sequences exactly. This proves sharpness in the stated class.

## 3. When trapping is lost

On $u=1$ normalise the affine parameter by $\lambda(v)=\int_0^v c(1,s)\,ds$ and set $\rho(\lambda)=r(1,v)$. This length in a chosen normalisation cannot be read as seconds. The constraint and $R_{uv}=c(R-1)$ give

$$
\rho'(0)=K(1)/(2b)<0,\quad \rho''=-\rho\phi_\lambda^2/2\le0,\quad
R_u(1,v)=-2b^2\nu+\int_0^\lambda(\rho^2-1)\,ds .
$$

Suppose $b>1$, $\rho(\lambda)\ge1$ and the endpoint still has $R_u<0$. A concave function lies above its chord. The integral of the squared chord is $\lambda(b^2+b\rho+\rho^2)/3$. Thus

$$
\lambda<\frac{6b^2\nu}{b^2+b-2}\le
\frac{6b^2D}{(b^2+b-2)m^2(2\delta-\delta^2)} .
$$

If the radius stays positive over a common length $L_0>0$, then $b(1-\lambda/L_0)\le\rho\le b$. Near the limit on a common short segment the integrand is therefore positive and equals $b^2-1+O(\lambda)$. The first zero is unique there and

$$
\lambda_*=\frac{2b^2\nu}{b^2-1}+O(\nu^2).
$$

The geometry can remain regular after one strict sign is lost. The estimate leaves open later retrapping. On the other edge, $u=0$, if $r_v(0,L)>0$ then $r\ge r_0\ge bm$ on $[0,L]$ and the constraint gives another obstruction

$$
\int_0^L\phi_v^2\,dv < \frac{2d_0}{r_0}
=\frac{K(0)}{r_0^2}\le \frac{D}{m^2}.
$$

Finally, if $r_u(0,0)\le0$, concavity gives $b^2\le J<1$, hence $D>1-I>0$. Both bundles initially expand in any approaching sequence. This restriction applies to the chosen starting sphere.

## 4. A freely falling observer

For the smooth sequences of § 2 extend the field constantly beyond $S$ at $v=0$ with $r=b[1-\nu(u-1)]$. The edge cutoffs ensure smoothness. A common future rectangle has $R\ge1+\eta$ for some $\eta>0$, bounded $|\phi_v|$ and $|\phi_u|=O(v)$ by the mixed equation.

For a radial timelike geodesic from $S$ take positive $\dot u(0)=\alpha_0$, $\dot v(0)=\beta_0$, $2\alpha_0\beta_0=1$. Dots denote proper time derivatives. Using $\ddot u=-h_u\dot u^2$, $\ddot v=-h_v\dot v^2$ and $2c\dot u\dot v=1$ gives

$$
\ddot R=R-1+(2r_u^2-R\phi_u^2)\dot u^2+(2r_v^2-R\phi_v^2)\dot v^2.
$$

Choose a small fixed $\beta_0$, then a common short time $T_0$. Bounded first derivatives of $h$ keep speeds between half and twice their initial values. Thus $v\le2\beta_0 T_0$ and the negative terms are bounded by $O(T_0^2+\beta_0^2)$. Hence $\ddot R\ge\kappa>0$. Section 2 gives $0<-\dot R(0)=2b^2\nu\alpha_0-K(1)\beta_0=O(D)$. The first minimum occurs within time $O(D)$ and integration gives

$$
0\le b^2-R_{\min}\le\dot R(0)^2/(2\kappa),\qquad
1/R_{\min}-I=D+O(D^2).
$$

With the original $x,G,E$, both sequences retain the leading coefficients for this local minimum of squared areal radius. The choice of velocity matters. This gives no conclusion about a cosmological bounce or bit transmission.

## 5. Rigorous brackets for 66 examples

Use the [piecewise profiles](../stability/certificates.csv) with $\nu=\sigma=2^{-4n}$, $6\le n\le16$, and the second characteristic of § 2. We have $1.04<b<1.25$, $A\le1$, $1+\nu z\ge f\ge F\ge\cos1>0.54$. The final comparison uses the tangent continuation of the cosine and $\sqrt A\le1$. At $v=0$ we obtain $0.54<r<1.3$, $|r_u|<1.3$ by integrating $f''=-af$.

For $|v|\le1/1024$ assume $1/2\le r\le3/2$, $|r_u|,|\phi_u|\le2$, $|h|\le\log2$. At $u=0$ we have $|r_v|<0.01$. Integrate successively

$$
(rr_v)_u=c(R-1)/2,\qquad(r\phi_v)_u=-r_v\phi_u.
$$

We obtain $|r_v|\le3$, $|\phi_v|\le13$. Substitution gives $|r_{uv}|\le16$, $|\phi_{uv}|\le64$, $|h_{uv}|,|h_v|\le82$. Integrating in $v$ strictly improves the assumed bounds, closing the continuation argument. On $u=1$ we have $|\phi_\lambda|\le26$, $|\rho''|\le507$, $\rho'(0)=-b\nu/4$. Thus

$$
0\le b-\rho\le b\nu\lambda/4+254\lambda^2,\qquad
\lambda_0=\frac{2b^2\nu}{b^2-1},\quad T=2\lambda_0,\quad
B=3(b\nu T/4+254T^2).
$$

Up to $T$ the loss satisfies $b^2-\rho^2\le B$. Substitution in § 3 gives

$$
\lambda_0\le\lambda_*\le\frac{\lambda_0}{1-B/(b^2-1)}<T .
$$

The [rational calculation](enclose.py) takes an upper bound for $T$, checks the strict inequalities and $2T<1/1024$. For $v\le2T$ the bound on $h_v$ gives $1-164T\le c\le1/(1-164T)$. The [table](results/crossing.csv) therefore distinguishes $v$ and $\lambda$. The largest relative affine bracket width is below $8.01\times10^{-8}$. These are analytic estimates from interval inputs. The numerical PDE evolution itself has no interval certification.

## 6. Numerical tests

[Plan](protocol.md) · [Lobatto solver](lobatto.cpp) · [90 rows](results/evolution.csv) · [Summary](results/summary.json) · [Control](results/static.csv) · [Run metadata](results/run.json)

This was an inverse problem. Backward evolution at double resolution supplied data at $v=-1/32$ from the target ray. We restricted the free slopes $h_u,\phi_u$ and the corner slope, solved the constraint for $r$ again and marched forward through $v=0$ to $1/32$ without resetting the data. Picard iteration solved the coupled mixed equations at $3\times3$ Lobatto nodes per cell. Jumps lie on panel edges. Inputs include $x,G$. This tests recovery from specially prepared data.

On the recovered ray use $L=\int_0^1c\,du$, $dt=c\,du/L$, $K=R_v/L$, $a=(L\phi_u/c)^2/2$. Moving the step to the recovered affine coordinate costs at most $A|t(1-\delta)-(1-\delta)|$ in this quadrature. Five parameter sets with $n=6,7,8$ give 15 labels and 12 distinct evolutions per grid. The endpoint and transition cases share their field and geometry data with different past labels.

At $N=32$ one of 15 cases lost the sign $r_u(S)<0$ (half, $n=8$). At $N=64,128,256,512,1024$ all 15 passed the sign checks. On the finest grid the maximum relative discrepancy in $D/(C_p E^p)$ against the finite ray examples was $1.82\times10^{-6}$ rounded up. The ratio itself at $n=8$ was 1.00005 for half and 1.07466 for endpoint. Grid refinement and the limit $E\to0$ test different claims.

On the finest grid the radius error was below $1.9\times10^{-14}$, sampled peak drift below $2.1\times10^{-13}$ and integrated constraint residuals per step length below $3.0\times10^{-12}$. The Einstein static universe control gave errors below $1.42\times10^{-10}$ across grids. Node samples cannot prove a continuous flux bound. At $u=1,v=1/32$ all 15 cases had $r_u>0$, $R_v<0$. The zero had already occurred.

**Attempted falsification.** A [Chebyshev solver](spectral.py) evolved $R,h,r\phi$ starting at $v=0$ for two cases at $n=6$. Six far-corner quantities agree with the main solver to $2.32\times10^{-14}$. Both [numerical roots](spectral.csv) fall inside the coordinate $v$ brackets of § 5. These two spectral results were available before the main method was run.

The [original check](first/spectral.csv) failed the $10^{-8}$ tolerance. Double differentiation of $R$ gave a residual up to $2.97\times10^{-8}$. Differentiating increments and one-sided slopes instead reduced the maximum to $5.30\times10^{-11}$ with the same field values. This is consistent with roundoff amplification. The first check remains a failure. [Plan](protocol.txt) · [Diagnostic change](diagnostics-update.txt) · [Log](run.txt).

## 7. What remains for complete initial data

Transfer to a complete spacelike slice is conditional. We detail the scale separation for the [earlier proposed gluing, §§ 1–4](../review/extension.md) and [domain of dependence argument](../../notes/affine.md), both in Russian. Sections 1–6 do not depend on this step.

First put $\nu=0$. For $\delta<1$ tune $W(1)=\varepsilon^3$, where $W=Ff'-F'f$. From $W'=(a_*-a)fF$ with $a_*=A\mathbf{1}_{(0,\delta)}$ and the Grönwall estimate $f-F=O(\varepsilon)$ in $C^1$ we obtain uniformly for $\varepsilon/2\le\ell\le2\varepsilon$

$$
W(1)=AF(\delta)^2(\varepsilon-\ell)+O(\varepsilon^2).
$$

A sign change relative to the target and continuity give $\ell=\varepsilon+O(\varepsilon^2)$. At $\delta=1$ removal alone yields $W(1)\sim Am^2\varepsilon$. Smoothing over $\varepsilon^6$ preserves $Q(f)(1)>0$ by $FQ(f)-fQ(F)=wW$. Set $\sigma=\varepsilon^4$ and choose $\nu=s^2<\varepsilon^6$ last. On the layers $W=O(\varepsilon)$ and outside $W=O(\varepsilon^3)$, so $f/F-1=O(\varepsilon^2)$. In the ray identity the term with $W(1)$ vanishes at the endpoint. The leading terms are unchanged

$$
D\sim A(\varepsilon^2+\ell^2)\int_\delta^1 F^2\quad(\delta<1),\qquad
D\sim Am^2\varepsilon^3/3\quad(\delta=1).
$$

Writing $p_0=r_u(0,0)$ gives $r_0-Pp_0=bQ(f)(1)/d>0$, $r_0\to m/\sqrt I<1$ and $p_0>0$ for small parameters. The choice of $d_0$ in § 2 gives $2r_0d_0<1-J$ and $r_0^2d_0/P<(1-r_0)^2(2+r_0)/6$. These meet the input inequalities for adjusting the past with an additional pulse and matching a vacuum Kottler region.

Matching to a regular centre and exterior, exact maximal past length and inclusion of the ray in the domain of dependence require separate verification. That construction changes the second characteristic. Neither $q=1/4$ nor a common strip width automatically carries over. General [Cauchy theorems, Ringström, 2.3–2.4](https://people.kth.se/~hansr/mghd.pdf#page=6) do not by themselves establish this gluing.

**Status.** Mathematical argument and computational experiment with three agents of the same AI system. No external peer review. Priority remains open. [Reproduction](../../VERIFICATION.md).
