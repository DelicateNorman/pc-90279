# Stationary onset with a thicker stable region

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90279 / 18 December 2026 / submitted for review

**Answer: no.** Write $D$ for the question's unstable fraction $d$. We prove the stronger separation
$$
  0<R_s(D)<1200 D^{-5},\qquad
  0<R\le 1200D^{-5}\ \Longrightarrow\
  \text{no mode with }\Re\sigma\ge0,\ \Im\sigma\ne0
$$
for $0<D\le1/2$, all horizontal wave numbers $k_0>0$ and all Prandtl numbers $p>0$. Real growing modes above stationary onset are allowed by the second statement. No limiting argument in $p$ or extrapolation in $D$ is used.

The proof is computer assisted. Its finite parts are two integer sign tests and 1,708 integer matrix tests. The key is that even if an energy can grow in one direction, a nonreal growing or neutral mode needs **two** real directions with nonnegative total growth. In a very deep rescaled layer we cancel the coupling below a fixed interface and pay one explicit trace term. Thus the matrix sizes need not diverge as $D\to0$. Section 7 gives reproduction instructions.

## 1. Scaling

Use coordinates in units of a length $\ell$. The coordinate $t$ is either $z/\ell$ or $(1-z)/\ell$; keep the sign of the physical vertical velocity $w$ unchanged. Set
$$
 k=\ell k_0,\quad q=k^2,\quad \lambda=\ell^2\sigma,\quad
 g^2=R\ell^5,\quad b=(z-1+D)/\ell,\quad T=gk\,\theta/\ell^3 .
$$
With $A=-\partial_t^2+q$ the equations become
$$
 A(A+\lambda/p)w=gk T,\qquad
 (A+\lambda)T=gk b w,\qquad
 w=w'=T=0\quad\text{at both ends}.
 \tag{1}
$$
This follows by multiplying the mechanical equation by $\ell^4$ and the thermal one by $\ell^2$ before the temperature substitution. Here $A$ is a differential expression, not a prescription to square the Dirichlet operator.


## 2. A stationary crossing at one trial wave number

Take $\ell=D$, $t=(1-z)/D$, $L=1/D\ge2$, $k=2$ and $\lambda=0$. With $v=Aw$, $Y=gkT$, shoot
$$
 w''=4w-v,\qquad v''=4v-Y,\qquad Y''=4Y+4g^2(t-1)w
$$
in coordinates $(w,w',v,v',Y,Y')$, numbered 0 through 5. Start columns $e_2,e_3,e_5$ at 0. The determinant $\Delta$ of their rows $0,1,4$ at $L$ vanishes precisely for a nontrivial solution, when $g>0$. At $g=0$ the thermal column has last output $\sinh(2L)/2>0$, and the $2$ by $2$ mechanical determinant cannot vanish: a nonzero homogeneous clamped solution of $A^2w=0$ would have $\int |Aw|^2=0$. That determinant is positive for small $L$ (leading term $L^4/12$), hence for every $L>0$.

We show $\Delta<0$ at $g^2=1200$. Let $U$ be the vector of all 20 increasing three-row minors as functions of $t$. The generator $M_0+tM_1$ acts by moving an occupied column-coordinate $j$ to an unoccupied $i$ with the coefficient in row $i$, column $j$ of the first-order system, times $(-1)$ for each occupied index crossed. This is just differentiation of the three-column exterior product. With $u_n=U^{(n)}(0)$,
$$
 u_0=e_{235},\quad u_{-1}=0,\qquad u_{n+1}=M_0 u_n+nM_1u_{n-1}.
$$
Orient the minors by negating rows 2 and 3, i.e. multiplying minor $S$ by $(-1)^{|S\cap\{2,3\}|}$. This preserves both $235$ and $014$.


For the truncation, divide the six coordinates by
$1,7,36,7\cdot36,36^2,7\cdot36^2$ respectively. On $|t|\le8$ the scaled row sums in absolute value are at most $7$, since $4+36\le49$ and $4800\cdot9\le(49-4)36^2$. The exterior row bound is $21$. Along radii the scaled evolution has maximum row-sum norm at most $e^{168}$ by integration. Restoring scales costs at most $36$ (largest triple product divided by that of $235$). Cauchy's bound, summed for degrees above $N=320$ on $|t|\le4$, is therefore
$$
 36(11/4)^{168}2^{-320}<10^{-16}.
$$

The program **stationary.py** computes $N!$ times each oriented Taylor polynomial $P_S$ (here $P_S$ itself is unscaled). It checks:

* $P_S(4)<-10^{-16}$ for every triple.
* All 321 coefficients of
  $(1+y)^N[10^{16}P_{014}(2+2y/(1+y))+1]$ are strictly negative after multiplication by $N!$.

The second test covers $[2,4]$ including its endpoints. Beyond 4 the oriented exterior generator has nonnegative off-diagonal entries: changing the signs of $v,v'$ makes both negative links positive, and the move $0\to5$ has coefficient $4800(t-1)$ and crosses two indices when allowed. All other moves are adjacent. Thus the strict negative cone at 4 persists, e.g. by the nonnegative iterated integral series applied to $-U$ in this orientation (diagonal zero). This proves $\Delta<0$ for all $L\ge2$. Continuity in $g^2$ now gives a stationary root strictly below the asserted cap.

For positivity of $R_s$, in original units take real parts after testing by $w,\theta$ and use Dirichlet Poincaré. With $h=\pi^2+k_0^2$, any mode for $\Re\sigma\ge0$ satisfies
$$
 h^2\|w\|\le R k_0^2\|\theta\|,\qquad
 h\|\theta\|\le(1-D)\|w\| .
 \tag{2}
$$
Neither norm vanishes. The resulting lower bound $h^3/[k_0^2(1-D)]$ has a positive minimum. It also confines the wave numbers of a minimizing stationary sequence to a compact subset of $(0,\infty)$, so continuity of shooting gives attainment.


## 3. A two-direction criterion

We work with real functions and write $(\ ,\ )$ for integration of products on the full scaled interval. Define
$$
 M(w,f)=(w',f')+q(w,f),\quad
 K(w,f)=(w'',f'')+2q(w',f')+q^2(w,f),\quad
 H(T,h)=(T',h')+q(T,h).
$$
Use clamped $H^2$ velocities and $H^1_0$ temperatures. Integration by parts in (1) gives these forms with **no** assumption on $Aw$ at a wall.

Let $L_w,L_T$ be real test maps into the same spaces, self-adjoint for $M$ and the thermal $L^2$ pairing respectively. Put
$$
 U=M(w,L_w w),\qquad V=(T,L_T T),
$$
and define the dissipation on $X=(w,T)$ by
$$
 F=K(w,L_w w)+H(T,L_T T)
   -gk\{(T,L_w w)+(b w,L_T T)\}.
 \tag{3}
$$
Assume $U,V$ are positive definite in their own variables. Suppose for some $\delta>0$ and real linear functional $a$ on pairs that
$$
 F+\delta U>0,\qquad F+\delta V>0,\qquad
 F-\delta(U+V)+a(X)^2>0
 \tag{4}
$$
on nonzero pairs. The maps, $\delta$ and $a$ may depend on the spatial parameters, but do not have to depend on $p$.

**Why this suffices.** The mass inner product is the polarization of $G=U/p+V$. If there were a nonreal mode, its real and imaginary parts span a real plane: dependence would give a real mode vector up to scalar, impossible by the imaginary parts of (1). On that plane define $B$ by taking the real and imaginary parts of $\lambda X_{\mathbb C}$ as the respective images of the two parts of the mode. It has trace $2\Re\lambda$. The two real weak equations imply
$$
 G(BX,X)=-F(X)
$$
for every $X$ in the plane, by taking the same real combination of the two equations and testing with $L_w w,L_T T$.


Take a $G$-orthonormal basis of the plane starting in $\ker a$. Write $\epsilon=\delta\min(1,p)$. On the first unit vector, (4) gives $F>\delta(U+V)\ge\epsilon$. On the second, $F>-\delta\min(U,V)\ge-\epsilon$: use $U\le pG$ when $p\le1$ and $V\le G$ otherwise. Summing gives a strictly negative trace. This excludes even a nonreal tie.

## 4. A unit interval for every thickness

In the rest of the proof assume $0<R\le1200D^{-5}$. We use two coordinate choices for (1). In both, $0\le t\le1$ is the **core**. Write $d$ for the rescaled unstable fraction in core units.

* **Whole layer** ($1/4\le D\le1/2$): $\ell=1$, $t=z$, $d=D$, $b=t-1+d$. By (2), $k<32$ since $32^4>1200\cdot4^5(3/4)$. Set $\delta=(q+9)/2$. The core has both physical walls.
* **Deep layer** ($0<D\le1/4$): $\ell=4D$, $t=(1-z)/\ell$, $d=1/4$, $b=d-t$. The full length $1/\ell$ may be arbitrarily large. Set $\delta=q/2$. We allow free traces $w(1),w'(1),T(1)$ on the core; only $t=0$ is constrained there. No physical wall condition is discarded in the equations.

In both cases $g^2\le1200/d^5$. In the whole layer take a constant thermal weight $\eta>0$ specified below. In the deep case set
$$
 h(t)=\begin{cases}\eta=4/3,&0\le t\le1,\\
 1/(t-d),&1<t\le1/\ell.\end{cases}
$$
Use $h=\eta$ on the whole layer. The test maps will be identity on velocity and multiplication by $h$ on temperature, **plus** finite rank corrections supported on the core. In the deep case the corrections have zero traces at the interface (also zero first derivative for velocity).


### Exact price of the exterior estimate

On $1<t<1/\ell$ the coupling in (3) vanishes since $1+hb=0$. All exterior terms of $K-\delta M$ are nonnegative, including the $q^2/2$ term. On this interval set $S=\sqrt h\,T$ and $r=t-d$. The product rule gives
$$
 \int T'(hT)'=\int\!\left((S')^2-\frac{S^2}{4r^2}\right)
 =\int\!\left(S'-\frac{S}{2r}\right)^2
     -\frac{S(1)^2}{2(1-d)} .
$$
Here $S(1/\ell)=0$. This uses a continuous $h$, so $hT$ is an admissible weak test; no derivative condition is imposed at the join. The remaining exterior thermal term even after the negative shift is at least $(q/2)\int S^2$. Thus for each test in (4) it is sufficient to use the core and subtract
$$
 \frac{\eta}{2(1-d)} T(1)^2=\frac{2\eta}{3}T(1)^2
 \tag{5}
$$
in the deep case. If the core vanishes identically and the pair does not, the exterior's positive $L^2$ terms give strictness. If there is no exterior, $T(1)=0$ physically, and the relaxation still applies.

For $k\ge26$ in the deep case we need no corrections or shifts: $F>0$ suffices by the trace argument. Indeed the core thermal derivative controls (5) since $T(0)=0$. The two remaining mass terms $q^2\|w\|^2+\eta q\|T\|^2$ on the core dominate the coupling strictly by
$$
 0\le 1+\eta b\le4/3,\qquad
 k^4\ge26^4>1200\cdot4^5/3\ge g^2(4/3)^2/(4\eta).
$$
It remains to verify (4) for bounded wave numbers only.


## 5. Constructing and bounding the forms

Let $P_j$ be the Legendre polynomial of degree $j$ on $[-1,1]$ with $P_j(1)=1$, and put $e_j(t)=P_j(2t-1)$. These form an orthogonal basis of $L^2(0,1)$ with squared norms $1/(2j+1)$. Write $If(t)=\int_0^t f(s)\,ds$. Expand the core fields in columns indexed by $i=0,1,\ldots$:
$$
\begin{array}{c|cc}
 &w&T\\ \hline
 \text{whole}& I^2 e_{i+2}&I e_{i+1}\\
 \text{deep}& I^2 e_i&I e_i.
\end{array}
$$
Indeed the endpoint conditions at 1 in the whole layer are precisely orthogonality of $w''$ to constants and linears and of $T'$ to constants. In the deep layer arbitrary second and first derivatives respectively are allowed. Integration from zero therefore gives convergence in the required Sobolev norms. All matrices below represent bilinear forms in these coordinates, not operators in an assumed orthonormal basis.

Use the following core Gram matrices, with test index first:

* $W,C,B$ for the velocity's value, first derivative and second derivative, respectively.
* $T_0,H_0$ for the temperature's value and first derivative. In the deep case subtract $2/3$ from entry $(0,0)$ of $H_0$: only $Ie_0$ has nonzero trace at 1.
* $Y,Z$ pairing the thermal columns with the velocity columns multiplied respectively by $1$ and by $t-1/2$ (whole) or $1/2-t$ (deep). Thus $Z_d=Z+(d-1/2)Y$ pairs with $b$.

In particular the velocity mass is $M=C+qW$. Use two symmetric, finitely supported matrices $P,Q$ from the data, extended by zero. In core coefficients the tests are
$$
 L=I_{\rm id}+P M,\qquad J=\eta I_{\rm id}+Q T_0 ,
$$
where $I_{\rm id}$ is the identity. In the deep case the first two rows of $P$ and first row of $Q$ are zero; their corrections thus extend by zero as required. Combined with the prescribed exterior tests these maps are self-adjoint in the respective full mass pairings, since the correction terms there have matrices $MPM$ and $T_0QT_0$.


Let $\tau=9$ in the whole layer and $0$ in the deep layer. For the three pairs
$$
 (s,t_*)=(1/2,0),\ (0,1/2),\ (-1/2,-1/2)
$$
form the symmetric block matrix
$$
 \mathcal A=\begin{pmatrix}
 {\rm sym}(X L)&E^\top\\ E&{\rm sym}(D_T J)
 \end{pmatrix},
 \qquad {\rm sym}(A)=(A+A^\top)/2 ,
 \tag{6}
$$
where
$$
\begin{aligned}
 X&=B+2q C+q^2 W+s(q+\tau)M,\\
 D_T&=H_0+[q+t_*(q+\tau)]T_0,\\
 E&=-\tfrac12 gk(Y L+J^\top Z_d).
\end{aligned}
$$
These are precisely the lower forms from (3)–(5), before adding $a^2$ for the last test. The correction to $H_0$ interacts only with the constant multiplier $\eta$ since the trace of the test correction vanishes.

**Mass positivity is a consequence, not a numerical assumption.** Once the first two strict tests hold, setting $T=0$ in the second gives $K(w,L_w w)>0$ for $w\ne0$, and setting $w=0$ in the first gives $H(T,L_T T)>0$ for $T\ne0$. On the finite span supporting the respective corrections the test maps preserve that span, are self-adjoint in the mass, and have positive eigenvalues: substitute an eigenvector in the corresponding inequality. On its mass-orthogonal complement the correction vanishes by construction. The uncorrected multipliers are strictly positive and preserve that complement (the thermal multiplier is constant on the support of the finite span). This proves the required positivity of $U,V$. There is no circular use of that property in checking (6).


### Infinite tails

A row of data specifies $N\ge15$. Keep the first $N$ coefficients in each field as the main part. A pure tail has indices $i\ge N$. Write $c_* = 2N+1$ in the whole layer and $2N-3$ in the deep layer. On the tail,
$$
 \|w'\|\le c_*^{-1}\|w''\|,\qquad
 \|w\|\le c_*^{-2}\|w''\|,\qquad
 \|T\|\le c_*^{-1}\|T'\|.
$$
Indeed $Ie_0=(e_0+e_1)/2$ and
$$
 Ie_j=\frac{e_{j+1}-e_{j-1}}{2(2j+1)}\quad(j\ge1).
$$
In orthonormal coordinates the two shifts for input indices $\ge m\ge1$ each have norm at most $1/[2(2m-1)]$ by the norm ratios. Use $m=N+1$ or $m=N-1$ as a common lower bound through the two integrations.


The Gram matrices all have bandwidth at most five (entries vanish for $|i-j|>5$). This follows from the integral formula and the two adjacent shifts of multiplication by $t-1/2$:
$$
 (t-1/2)e_j=\frac{(j+1)e_{j+1}+j e_{j-1}}{2(2j+1)}
$$
with the missing term omitted. For instance in the whole layer the velocity column uses indices from $i$ to $i+4$ and the thermal column $j$ to $j+2$. In the deep layer the respective ranges are $i\pm2$ and $j\pm1$ clipped at zero. Both $P,Q$ have support in the first $N-5$ indices of their fields. Hence the products involving them in (6) have **no** tail rows or columns. Only the first five tail indices in each field can couple to the main part.

Set $A_1=\|w''\|$, $A_2=\sqrt\eta\|T'\|$ on a pure tail. The interface penalty vanishes there. The worst velocity diagonal is bounded below by
$$
 A_1^2-\tfrac92\|w'\|^2-11\|w\|^2
 \ge 0.95 A_1^2,
$$
since $q(q-9)/2\ge-81/8$; the thermal one is at least $(1-9/(2c_*^2)) A_2^2\ge0.95 A_2^2$. Here $c_*\ge27$. For every box with upper wave number $u$, the checker enforces
$$
 u\,g(1+3\eta/4)\le 0.9\sqrt\eta\,c_*^3
 \tag{7}
$$
at the amplitude vertices described below. Since $|b|\le3/4$ on the core, this bounds the absolute cross term by $0.9 A_1 A_2$. Thus the tail block can be replaced from below by $\tfrac12(A_1^2+A_2^2)$.


Consequently it suffices to build (6) with $n=N+5$ columns per field, replace the entire tail-to-tail block by the diagonal of $B/2$ and $\eta H_0/2$ on those indices, and check the resulting finite matrices with the indicated rank correction. Remaining tail indices contribute a strictly positive diagonal form. This comparison is at each actual parameter value, not a claim that a numerical Galerkin spectrum converged.

## 6. Finite certificates for continuous parameters

The files **cert.json** and **far.json** contain respectively 28 whole-layer boxes and 12 deep-layer boxes. Each row is
$$
 [a_0,b_0,x_0,y_0,N,P_{\rm int},Q_{\rm int},v_{\rm int}].
$$
The $d$ interval is $[a_0,b_0]/100$, the $k$ interval $[x_0,y_0]/2$. Both thickness endpoints are 25 in the deep file. Divide the two integer matrices by $10^6$ and the vector by $10^{10}$. The resulting vector $v$ gives $a$ in (4) by dot product with the first $N$ velocity coefficients followed by the first $N$ thermal coefficients; it is padded with zeros on the tails. It is common to the entire box. The checker verifies the cover on every elementary closed grid cell, that the matrices are symmetric and correctly supported, and that the deep corrections satisfy the interface restrictions.

Let $m$ be the midpoint of the box in $d$ units. Take $\eta=1/m$ in the whole layer. At each thickness endpoint $d_i$ use the amplitude $g_i$ rounded **up** to a multiple of $10^{-6}$ from
$$
 \frac{2\sqrt{1200}}{m^{3/2}(5d_i-3m)}.
$$
The denominator is positive. At fixed $k$ the finite forms are affine in $(g,gd)$. All required points are in the convex hull of the origin and the endpoint pairs $(g_i,g_i d_i)$. Indeed, the reciprocal cap $d^{5/2}/\sqrt{1200}$ is convex, with tangent $m^{3/2}(5d-3m)/(2\sqrt{1200})$ at $m$. For $d=\sum \alpha_i d_i$ a convex combination, $\sum g\alpha_i/g_i\le1$ by this tangent bound. These are the weights of the nonzero vertices. The same formula works with one endpoint in the deep case.


At nonzero vertices we test both positive shifts as written and add $vv^\top$ to the negative shift. At $g=0$ the positive shifts follow just by taking diagonal blocks at a nonzero vertex. For the negative shift we check positivity at zero **without** $vv^\top$, which suffices also with it. This handles the sign of the mixed terms in the rank correction under interpolation.

For fixed vertices the finite matrices have degree at most six in $k$. In fact $X$ is quadratic in $q$, $L$ linear in $q$, and $E$ involves just $k$ and $k^3$. On $[l,u]$ replace each $k^j$ by its degree-six Bernstein coefficient of index $i$, namely
$$
 \sum_{\nu=0}^{\min(i,j)}
 \binom{j}{\nu}l^{j-\nu}(u-l)^\nu
 \frac{\binom i\nu}{\binom6\nu},\qquad i=0,\ldots,6.
$$
This follows by expanding $k=l+(u-l)x$ and then multiplying each $x^\nu$ by $(x+1-x)^{6-\nu}$. Positive definiteness of all seven matrix coefficients implies it on the entire closed interval by the nonnegative partition of unity. The analytic tail replacement was made **before** forming these coefficients.

For each symmetric rational coefficient $M_*/b_*$ with integer numerator and positive common denominator, a floating Cholesky calculation merely suggests an integer square matrix $J_*$. With $s_*=10^8$, $c=b_*s_*^2$, the acceptance test is the integer inequality
$$
 \sum_{i,j}[(J_*M_*J_*^\top-cI)_{ij}]^2<c^2 .
$$
Thus the congruence is positive definite by the Frobenius bound on operator norm, $J_*$ necessarily has full rank and $M_*$ is positive definite. Floating errors could cause a failed search, but cannot make an indefinite coefficient pass this test.


There are $28\cdot7(2+2+3)=1372$ tests for the whole layer and $12\cdot7(1+1+2)=336$ for the deep layer. All pass. Equations (4) and the high-wave-number arguments now exclude every nonreal mode in the closed right half-plane up to and including the cap. Section 2 puts the global stationary threshold strictly below that cap. This proves the claim.

## 7. Reproduction and scope

With Python 3.12, NumPy 2.5.5 and python-flint 0.9.0 run from the repository root:

~~~text
OPENBLAS_NUM_THREADS=1 python3 submission/verify.py
~~~

Use normal assertion-enabled Python. The script first runs **stationary.py**. Its remaining inputs are the two small JSON files, entirely integers. The coefficient matrices are constructed over the rationals. In the Gram construction six spare polynomial rows more than accommodate the maximum index $n-1+4+1$ after integration and multiplication. Neither an eigensolver nor a search over sample $p$ or frequency values enters the acceptance inequalities.


For independent diagnostics, **audit.py** shoots the three columns directly using scalar Taylor series at 100 decimal digits and compares 60 oriented minors. It also rebuilds 80 by 80 matrices by Gauss integration on a larger basis without the tail replacement. **controls.py** tests rejection of damaged witnesses, including missing rank corrections and missing parameter cells. **search.py** provides the optional numerical discovery procedure: minimize a sum of squared negative spectral margins on the Bernstein blocks, allowing a common rank-one addition in the third test. Only the resulting rational witnesses, checked independently, are needed for the proof.

### Relation to previous work

The [question and its starting results](https://github.com/OpenRSI-Foundation/physics-commons/issues/2711) are ours. We use the [normalization and compactness estimates](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/cf2d08894cc2103c34238a2a43296be1e2aee697/heatmode/model.md) and adapt the [exterior shooting construction](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/cf2d08894cc2103c34238a2a43296be1e2aee697/heatmode/shooting.md). The previously supplied stationary brackets at isolated fractions and the [unquantified neighborhood](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/cf2d08894cc2103c34238a2a43296be1e2aee697/heatmode/exchange.md) do not enter the proof. The trial-wave-number sign extending to arbitrary length and the two-direction estimates are the new steps here.

For the distinction between steady marginal calculations and exchange of stabilities, see J. M. Straus, [ApJ 209, 179 (1976)](https://articles.adsabs.harvard.edu/pdf/1976ApJ...209..179S), especially p. 181 (free boundaries, steady marginal stability), and D. Goluskin, [Internally heated convection and Rayleigh–Bénard convection](https://arxiv.org/pdf/1506.01656v2), §§2.1.1–2.1.2, especially the discussion following (2.17). We prove a linear normal-mode statement for the specified fixed-temperature rigid plates. We do not infer nonlinear stability, or reality of the damped spectrum.
