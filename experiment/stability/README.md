# How the radius constrains focusing near the R2 limit

[R2 assumptions](../../r2.html) · [Русский](README.ru.md) · [Numerical enclosures](certificates.csv)

**One-ray result.** A radius close to the R2 limit forces the focusing to follow a particular profile in integrated absolute error. The least possible penalty is quadratic in that error if the limiting focusing switches off inside the interval. It is cubic if the focusing continues to the end. We determine the sharp leading coefficients at fixed parameters.

This is a necessary condition on a ray satisfying the hypotheses. Sharpness is proved for the two ray equations. Realisation in a complete spacetime is open. Focusing does not determine the sign of the scalar field.

## 1. Assumptions and result

Fix $0<x<1$ and $0<G<\infty$. Write $d=1-x$, $H=1/d$. Use the affine normalisation of R2. Assume smooth data and the following conditions.

$$
r>0,\quad 2r''=-r T,\quad T\ge0 \quad(1-H<t\le1).
$$

$$
T\le G,\quad K'\ge r^2-1 \quad(0\le t\le1),\qquad
r'(1)<0,\quad K(0)>0>K(1).
$$

Set $z=1-t$, $b=r(1)$, $f(z)=r(1-z)/b$ and $v=f'(0)>0$. For functions of $z$ primes now refer to $z$. Put $a(z)=T(1-z)/2$ and $A=G/2$. Then $f''=-af$, $f(0)=1$ and $0\le a\le A$ on the unit interval.

Let $w=1-dz$, $Q(y)=wy'+dy$, $C(z)=\cos(\sqrt{A}z)$. Take the first zero $\delta$ of $Q(C)$ on $[0,1]$ before the first zero of $C$. If none exists set $\delta=1$. Define

$$
F(z)=C(z)\ (z\le\delta),\qquad
F(z)=C(\delta)w(z)/w(\delta)\ (z>\delta),\qquad
a_*(z)=A\,\mathbf{1}_{(0,\delta)}(z).
$$

Then $F''=-a_*F$ almost everywhere, $F$ and $F'$ are continuous and $0<m=F(1)\le F\le1$. Write

$$
I=\int_0^1 F^2,\quad D=b^{-2}-I,\quad
E=\int_0^1 |a-a_*|,\quad \sigma=b^{-2}-\int_0^1 f^2.
$$

**Theorem.** As $D\to0$, necessarily $E\to0$ and $f\to F$ in $C^1[0,1]$. Along every admissible sequence with $0<E\to0$,

$$
\liminf\frac{D}{E^p}\ge c.
$$

$$
\delta<1:\quad p=2,\qquad c=\frac{1}{2A}\int_\delta^1 F^2.
$$

$$
\delta=1:\quad p=3,\qquad c=\frac{m^2}{3A^2}.
$$

For every fixed parameter pair there is a smooth sequence with $D/E^p\to c$, even with $T=(\partial_t\phi)^2$ and $K'=r^2-1$. A small deficit bounds the error from above at order $\sqrt{D}$ for an interior switch and $D^{1/3}$ at the endpoint. The cubic law includes $Q(C)(1)=0$ before the first cosine zero. At fixed $A$ the quadratic constant tends to zero as $\delta\uparrow1$. No positive uniform quadratic constant extends through the transition.

In radius units $b_*=I^{-1/2}$ and $b_*-b\sim D/(2 I^{3/2})$ as $D\to0$. The coefficients above use half the focusing. Measuring error in $T$ itself doubles $E$ and divides the coefficient by $2^p$.

## 2. Exact identity

Set $W=Ff'-F'f$ and $h=f/F-1$. The transverse inequality gives $\sigma\ge (K(0)-K(1))/b^2>0$. Concavity and positivity up to $H$ give $Q(f)(1)\ge0$ by the tangent line. For $\delta<1$ we have $W(1)=F(1)Q(f)(1)/w(1)\ge0$. The Wronskian is nondecreasing from $v$ on the first segment and nonincreasing down to $W(1)$ on the second since

$$
W'=(a_*-a)fF,\qquad h'=W/F^2,\qquad h(0)=0.
$$

Hence $h\ge0$. Define

$$
P(z)=\frac{\int_z^1 F(u)^2\,du}{F(z)^2},\qquad
B(s)=2 F(s)^2\left|\int_\delta^s P(z)\,dz\right|.
$$

Expand $f^2-F^2=F^2(2h+h^2)$ and interchange integrals. The linear part is $2\int_0^1 PW$. Integrate $W'$ forwards from zero on the first segment and backwards from one on the second. A second interchange gives the identity

$$
D=\sigma+\int_0^1 F^2 h^2
 +2v\int_0^\delta P+2W(1)\int_\delta^1 P
 +\int_0^1 B(s)(1+h(s))|a(s)-a_*(s)|\,ds .
$$

All terms are nonnegative. In particular $D\ge\int_0^1 B|a-a_*|$. The only zero of the weight $B$ on the interval is $\delta$.

## 3. A finite error bound

Let $L=\int_0^\delta(A-a)$, $R=\int_\delta^1 a$ and $\tau=1-\delta$. Then $E=L+R$. Since $P(z)\ge m^2(1-z)$,

$$
B(s)\ge m^4\left|(1-s)^2-\tau^2\right|.
$$

This lower weight increases with distance from $\delta$ on each side. With mass $M$ and density bounded by $A$, an increasing weight costs least on a saturated layer of width $M/A$ at distance zero. Indeed, subtract its value at the layer edge from the weight. The actual density minus the layer density has the same sign as the shifted weight and integrates to zero. Apply this to $2\tau u+u^2$ on the left and $2\tau u-u^2$ on the right. Thus

$$
D\ge \sigma+m^2v(2\delta-\delta^2)
+m^4\left[\frac{\tau(L^2+R^2)}{A}+\frac{L^3-R^3}{3A^2}\right].
$$

As $R\le A\tau$, the bracket is at least $\tau E^2/(3A)$. When $\delta=1$ it equals $E^3/(3A^2)$. Hence $D\to0$ implies $v,E\to0$. From $f\le1+vz$ we obtain $0\le W\le v+(1+v)E$. Now $h'=W/F^2$ gives convergence in $C^1$. Also $K(0)$ and $K(1)$ tend to zero. The limiting radius is incompatible with a fixed positive margin in the strict signs.

## 4. Leading coefficient

For $\delta<1$ write $S=\int_\delta^1 F^2$. Locally $B(s)\sim 2S|s-\delta|$. For $\delta=1$ we have $P(z)\sim1-z$, giving $B(s)\sim m^2(1-s)^2$.

It suffices to consider a subsequence with bounded $D/E^p$. Outside any fixed neighbourhood of $\delta$, the weight has a positive minimum. The error mass there is $O(E^p)=o(E)$. In a sufficiently small neighbourhood the weight is bounded below by its leading term times $1-\eta$ for any fixed $0<\eta<1$. Let the remaining mass be $M=E-o(E)$.

At an interior switch the least first absolute moment at density at most $A$ is $M^2/(4A)$ by the layer argument and equal splitting between the two sides. At the endpoint the least second moment is $M^3/(3A^2)$. Multiply by $2S$ or $m^2$ respectively and send $\eta$ to zero to get both lower limits.

## 5. Sharpness

Let $\varepsilon\downarrow0$ and $v=\varepsilon^4$. First use piecewise constant coefficients. Remove focusing on $(\delta-\varepsilon,\delta)$. If $\delta<1$, insert $a=A$ on $(\delta,\delta+\ell)$ with $\varepsilon/2\le\ell\le2\varepsilon$. Elsewhere keep $a=a_*$. For $\delta=1$ there is no insertion.

Solve for $f$ as in § 1. Uniformly in $\ell$, $\|f-F\|_{C^1}=O(\varepsilon)$. Indeed $y=f-F$ solves $y''=-ay+(a_*-a)F$ with $\|a-a_*\|_1=O(\varepsilon)$. Apply Grönwall to $(y,y')$. Thus $f>0$.

**Interior switch.** The formula for $W'$ gives

$$
W(1)-v=A F(\delta)^2(\varepsilon-\ell)+O(\varepsilon^2).
$$

This expression is continuous in $\ell$ by the same dependence estimate. For small $\varepsilon$ its signs at the two bracket endpoints are opposite. Choose $\ell$ with $W(1)=v$. Then $\ell=\varepsilon+O(\varepsilon^2)$ and $Q(f)(1)>0$. Tuning matters. Taking $\ell=2\varepsilon$ would violate the past tangent condition.

Outside the two layers $W=v$ and inside $W=O(\varepsilon)$. Hence $\|h\|_\infty=O(\varepsilon^2)$. Choose $\sigma=\varepsilon^4$. In the identity in § 2 all terms except the weighted integral contribute $O(\varepsilon^4)$. The local expansion in § 4 gives

$$
D=AS(\varepsilon^2+\ell^2)+o(\varepsilon^2),\qquad E=A(\varepsilon+\ell).
$$

**Endpoint or no switch.** Here $W(1)\ge v$ and $Q(F)(1)\ge0$. The identity $FQ(f)-fQ(F)=wW$ gives $Q(f)(1)>0$. Again $\|h\|_\infty=O(\varepsilon^2)$, and the coefficient of $W(1)$ in the identity vanishes. With the same $\sigma$,

$$
D=\frac{Am^2\varepsilon^3}{3}+o(\varepsilon^3),\qquad E=A\varepsilon.
$$

**Smooth data and signs.** On each active interval replace the step by $a=A\alpha^2$ with a smooth cutoff $0\le\alpha\le1$, zero near each endpoint and one outside edge layers of width $\varepsilon^6$. The change in $L^1$ is $O(\varepsilon^6)$. With $v,\sigma$ fixed, the same solution estimate controls the changes in $f$ in $C^1$, and in $E,D,W(1)$, by $O(\varepsilon^6)$. The pre-smoothing margin $W(1)\ge\varepsilon^4$ ensures positivity afterwards. The limits are unchanged.

Continue $f$ linearly from one to $H$. Its tangent value there is $Q(f)(1)/d>0$. To recover the strict signs set

$$
b=\left(\int_0^1 f^2+\sigma\right)^{-1/2},\qquad
r(t)=bf(1-t),\qquad K(0)=b^2\sigma/2,\qquad K'=r^2-1.
$$

Then $K(1)=-K(0)$ and $r'(1)=-bv<0$. A smooth field derivative $\partial_t\phi=\sqrt{2A}\,\alpha(1-t)$, extended by zero, gives the required $T$. Positivity is required up to $H$ without a prescribed endpoint value. If a zero at $H$ is desired, the additional focusing construction on $(1,H)$ in [§ 3 of the R2 proof](../review/ray.md) applies. This completes the proof.

## 6. Checks and limits

**Two counterexamples.** At $\delta=1$ we have $D/E^2\to0$. This rules out a bound $D\ge c_0 E^2$ with any fixed $c_0>0$ in that regime. In both regimes the whole removed layer of width $\varepsilon$ has $|a-a_*|=A$ even after smoothing. Its width shrinks while the pointwise error stays fixed. Thus a near-maximal radius does not ensure uniform closeness of the focusing.

**Computation.** The [protocol](protocol.md) fixes six parameter pairs and eleven widths per pair. The [interval program](check.py) verifies 66 piecewise constant examples and the failure of the past condition for 33 negative controls. Each segment uses exact solutions and integrals with outward rounding. For a harmonic arc of phase less than $\pi$, positive endpoints imply positivity throughout by sine interpolation. The peak is known over each entire interval. Smoothing is justified separately in § 5.

At $\varepsilon=2^{-16}$ all six series give $1<D/(cE^p)<1.00047$. This checks particular examples. A [second integration method](crosscheck.py) uses matrix exponentials at 85 digits with the same widths and a tolerance of $10^{-50}$ against the printed intervals. All 1,287 comparisons agreed. This diagnostic supplies neither independent peer review nor certification of earlier grid data. It does not evolve the two-direction Einstein system.

**Related method.** [Preininger and Vuong, 2018, Lemma 2.3 and Proposition 2.4](https://doi.org/10.1007/s10589-018-9981-6) relate switching-function growth to powers of the control error in optimal control. The exponents 2 and 3 alone carry no novelty claim. For R2 we derived a positive identity directly, computed the coefficients and constructed sequences satisfying strict signs. Priority for this combination is unknown. External review is needed.

In experiment/stability run the first command using Python 3.10 or later. The second requires mpmath 1.3.0.

~~~sh
python3 -B check.py
python3 -B crosscheck.py
~~~
