---
title: "Two bounds on homodyne input rank at rate five"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90919"
---

# Statement

Use the Fourier transform with phase $-2\pi i(px+qy)$ and the same normalized two-mode pure state for the two tests in [PC-90919](https://openrsi.foundation/openrsi-physics/commons/p/PC-090919/). Write
$$
 T_m(\Psi)=\int_{|x-y|\ge m}|\Psi(x,y)|^2\,dx\,dy
            +\int_{|p-q|\ge m}|\widehat\Psi(p,q)|^2\,dp\,dq .
$$
The input Schmidt rank is the least number of product terms in the original coordinates. Let $r_5(m)$ denote the least such rank for $T_m\le e^{-5m^2}$.

**Theorem.** For all sufficiently large real $m$,
$$
                    m^2/4000< r_5(m)\le \lceil 5m^2/9\rceil .
$$
In particular $C_+=\limsup r_5(m)/m^2\le5/9$, improving the upper bound $15/(4\pi)$ in [1]. We also give the explicit lower bound $C_-=\liminf r_5(m)/m^2>1/4000$ by a quantitative extension of [2]. We do not determine either sharp coefficient or decide whether they agree.

We first construct a finite superposition of complex Gaussian products. The two-dimensional Fourier transform interchanges opposite nodes. At the threshold radius the Gaussian phases alternate, which allows contour estimates with a reciprocal sine. This gives an upper coefficient $5/\pi-1$ by itself. We then exploit a positive operator representation of the superposition to compress it. The trace lost in a suitable subspace bounds the **norm** error of the resulting state. This distinction allows the use of squared interpolation errors.

# A radial construction

For this section fix any $0<A<1$. Let $c=\pi m^2$, $h=2\pi/c$, and take all nodes $z=jh$ with $j\in\mathbb Z$, $|z|<A$. Write
$$
 s_b(z)=\sqrt{b^2-z^2},\qquad a(z)=s_1(z)+iz .
$$
Use principal square roots. On the real node interval $a=e^{i\arcsin z}$ and $a(-z)=1/a(z)$. Set
$$
 \begin{aligned}
 w(z)&=\exp\left(\tfrac c2(s_A(z)+s_1(z)-1-A)\right),\\
 U_m(x,y)&=\sum_z w(z)\,a(z)^{1/2}\exp(-\pi a(z)(x^2+y^2)).
 \end{aligned}                                                        \tag{1}
$$
The sum is over the indicated nodes. The transform of each term is the term at $-z$ by the Gaussian integral. Thus $\widehat U_m=U_m$. Its norm is bounded below by a positive absolute constant. Indeed on $x^2+y^2\le1/8$ every summand has positive real part, since its phase has absolute value at most $\pi/4+\pi/8$. The term at zero is at least $e^{-\pi/8}$ there.

**Tail lemma.** For every $\epsilon>0$ and sufficiently large real $m$,
$$
             T_m(U_m)\le C_{A,\epsilon}
                    \exp\{-c(1+A-\epsilon)\}.                           \tag{2}
$$
Here the same integral definition is used on unnormalized functions.

Both tests are contained in the radial tail $x^2+y^2\ge m^2/2$. Put $v=\pi(x^2+y^2-m^2/2)\ge0$. At this radius (1) becomes
$$
 e^{-c(1+A)/2}\sum_{|jh|<A}(-1)^j\sqrt{a(jh)}
                \exp\{c s_A(jh)/2-v a(jh)\}.                           \tag{3}
$$
It suffices first to use the nodes $-N\le j\le N$, choosing $N$ largest with $x_0=(N+1/2)h<A$. This omits at most the two outermost nodes. At any omitted node $s_A=O_A(\sqrt h)$ and $\Re a\ge\sqrt{1-A^2}$.

On the plane slit along the two real rays from $\pm A$ outward consider
$$
         \frac{\sqrt{a(z)}\exp\{c s_A(z)/2-v a(z)\}}{\sin(cz/2)} .       \tag{4}
$$
The only poles here are real lattice nodes, with residues $2/c$ times the corresponding signed summands in (3) before the common prefactor. In fact $\Re a>0$ on the slit plane. For nonreal $z=x+iy$,
$$
 (\Re s_1(z))^2-y^2=\tfrac12(|1-z^2|+1-|z|^2)>0
$$
by strict triangle inequality when $z^2$ is not real, and directly for purely imaginary $z$. The real case between the slits is immediate.

We give explicit contour choices to handle the cuts and arbitrarily close lattice nodes. Fix large $R>2$ and then small $0<\delta<1$. In the upper half-plane start at $x_0$, go vertically to $x_0+i\delta$, horizontally to $R+i\delta$, and around the three outer sides through $R+iR,-R+iR,-R+i\delta$. Return along the mirror segments to $-x_0$. Complete the contour by reflection in the real axis. Its interior contains exactly the desired poles. On this contour, uniformly as $m\to\infty$,
$$
    \Re s_A(x+iy)\le |y|+\epsilon/2,\quad
    \Re a\ge\gamma>0,\quad |a|\le C .                                 \tag{5}
$$
On the outer sides $s_A(z)=\mp iz+O_A(1/R)$ in the upper and lower halves respectively. On the short vertical and inner horizontal pieces use continuity of the real part of the square root up to each lip, its value zero along the rays, and $x_0\to A$. These give the first inequality by the choices of $R,\delta$ and then $m$. For the others use compactness with these choices fixed. The segments touching the real axis stay near $\pm A$ where $\Re a$ stays strictly positive, and the parts over the cuts are at distance at least $\delta$ from the real axis.

On the short vertical pieces the sine modulus is $\cosh(cy/2)$, and elsewhere it is at least $\sinh(c\delta/2)$ and more precisely at least $\sinh(c|y|/2)$. Hence the reciprocal is bounded by $C e^{-c|y|/2}$ everywhere for large $m$. Integrating (4) and using (5) bounds (3) by
$$
         C(1+c)\exp\{-c(1+A-\epsilon/2)/2-\gamma' v\}
$$
for some $\gamma'>0$, including the omitted terms. Squaring and integrating in $v$ gives (2), absorbing polynomial factors. Taking $A>5/\pi-1$ and then decreasing it to this endpoint proves the preliminary upper coefficient, since the number of nodes is $A m^2+O(1)$.

# A positive representation and compression

Henceforth use the fixed rational
$$
            A=1479/2500=0.5916,\qquad \pi(1+A)>5.
$$
For a real node put
$$
 x_z=\tan(\tfrac12\arcsin z)=\frac{z}{1+s_1(z)},\quad
 G_z(t)=a(z)^{1/4}e^{-\pi a(z)t^2}.
$$
Thus $U_m=\sum_z w(z) G_z\otimes G_z$. All the input factors have the same real Gram representation. Indeed putting $x=x_z,y=x_{z'}$, the Gaussian integral gives
$$
 \langle G_z,G_{z'}\rangle=
 \frac{(1+x^2)^{1/4}(1+y^2)^{1/4}}{\sqrt2\sqrt{1-xy}} .
$$
To check the phases, the argument of $\overline{a(z)}+a(z')$ is half the difference of the two arguments of $a$, since their half sum lies in $(-\pi/2,\pi/2)$. The prefactors cancel that phase after taking the square root.

For real $|x|<1$ define an $\ell^2$ vector
$$
 b(x)=\left(\sqrt{\binom{2n}n/4^n}\,x^n\right)_{n\ge0},\qquad
 v(x)=2^{-1/4}(1+x^2)^{1/4}b(x).
$$
The binomial series gives the same Gram for $v(x_z)$ as for $G_z$. Thus there is an isometry of their spans taking $G_z$ to $v(x_z)$. Under its tensor square $U_m$ becomes the real symmetric positive matrix
$$
                      M=\sum_z w(z) v(x_z)v(x_z)^t .
$$
The Hilbert norm of the tensor is its Hilbert–Schmidt norm. Keeping the largest $n$ eigenvalues gives a tensor of rank at most $n$ in the same two spans, hence a state in the original coordinates. Its norm error is at most the sum of the discarded eigenvalues, which for any rank-at-most-$n$ orthogonal projection $P$ in $\ell^2$ is bounded by
$$
             \operatorname{Tr}((I-P)M)=\sum_z w(z)\|(I-P)v(x_z)\|^2 .     \tag{6}
$$
Indeed the trace captured by $P$ is a weighted sum of eigenvalues with weights in $[0,1]$ summing to at most $n$ over the positive eigenvalues. This argument justifies using projections with ranges outside the finite span to bound the approximation error.

For distinct $t_1,\ldots,t_n\in(-1,1)$ use the projection onto the span of $b(t_i)$. Then
$$
             \|(I-P)b(x)\|\le(1-x^2)^{-1/2}
                     \prod_{i=1}^n \left|\frac{x-t_i}{1-t_i x}\right|.    \tag{7}
$$
In fact the scalar product of a unit vector orthogonal to that span with $b(x)$ extends to an analytic function with sum of squared coefficient moduli at most one, vanishing at the $t_i$. Divide by the finite product of Blaschke factors in (7). The result is analytic and still has sum of squared coefficient moduli at most one, by Parseval on circles tending to the unit circle where the product modulus tends uniformly to one. Cauchy–Schwarz on the coefficients, then taking the supremum over those vectors, proves (7).

# Interpolation distribution

Put $B=3/10$, $r=733/1000$, $s=34/1000$ and let $\mu$ be the law of $t=B\cos\theta$ for
$$
               (1-r\cos(2\theta)-s\cos(4\theta))\,d\theta/\pi,
                          \qquad 0<\theta<\pi .
$$
This is a strictly positive probability density in the angular variable. For $n=\lceil5m^2/9\rceil$ take the midpoint quantiles of this law as $t_i$. Write
$$
 K(x,t)=\log\left|\frac{1-tx}{x-t}\right|,\qquad U(x)=\int K(x,t)\,d\mu(t).
$$
Let $x_A=A/(1+\sqrt{1-A^2})<0.328$. On $[-x_A,x_A]$ one has
$$
                    n^{-1}\sum_i K(x,t_i)\ge U(x)-o(1)                 \tag{8}
$$
uniformly, with $+\infty$ allowed. Indeed the kernel truncated above at any fixed height is continuous on the compact product and the quantile averages converge uniformly by uniform continuity. The omitted integral tends uniformly to zero since $\mu([x-h,x+h])\le C\sqrt h$ by the bounded angular density and the arcsine law. The kernel exceeds height $H$ only when $|x-t|<2e^{-H}$, so integrating this bound over heights suffices.

Define the weight cost
$$
 H(x)=\frac\pi2\left(1+A-\frac{1-x^2}{1+x^2}
       -\sqrt{A^2-\frac{4x^2}{(1+x^2)^2}}\right).
$$
Thus $w(z)=\exp(-m^2 H(x_z))$. We will prove
$$
            H(x)+\tfrac{10}9 U(x)>2.501
                        \qquad (|x|\le x_A).                           \tag{9}
$$
By (6)–(8) the norm error of the rank-$n$ approximation is at most
$$
                 O(m^2)\exp\left(-(2.501-o(1))m^2\right).
$$
The constants in (7) and in $v(x)$ are bounded on the indicated compact interval. The square root of $T_m$ is the norm of the pair of restricted transforms and is bounded on an error vector by $\sqrt2$ times its norm. Equation (2) with $\pi(1+A-\epsilon)>5$, the triangle inequality and the fixed lower bound on $\|U_m\|$ therefore give $T_m\le e^{-5m^2}$ for the normalized approximation for all sufficiently large real $m$. It remains to establish the elementary numerical margin (9).

# Verification of the margin

By symmetry take $x\ge0$. Let $T_j(\cos\theta)=\cos(j\theta)$ denote the Chebyshev polynomials. Put $d=\sqrt{1-B^2x^2}$ and $v=Bx/(1+d)$. Factoring $1-Bx\cos\theta$ as $(1+d)|1-v e^{i\theta}|^2/2$ gives
$$
 \int\log(1-tx)\,d\mu(t)=
              \log((1+d)/2)+r v^2/2+s v^4/4 .
$$
For the denominator, if $x=B\cos\alpha$ use
$$
 |x-B\cos\theta|=\tfrac B2
     |1-e^{i(\theta+\alpha)}||1-e^{i(\theta-\alpha)}| .
$$
If $x>B$, put $w=x/B-\sqrt{(x/B)^2-1}$ and use $x-B\cos\theta=B|1-w e^{i\theta}|^2/(2w)$. Expanding the logarithms gives
$$
 U(x)=\log((1+d)/B)+r v^2/2+s v^4/4+
 \begin{cases}
  -r T_2(x/B)/2-s T_4(x/B)/4,&x\le B,\\
  \log w-r w^2/2-s w^4/4,&x>B .
 \end{cases}                                                         \tag{10}
$$
The expansion uses $\log|1-u e^{i\theta}|=-\sum_{j\ge1}u^j\cos(j\theta)/j$ for $0\le u<1$. For unit modulus take the radial limit in $L^1$, justified by domination near each singularity by a constant plus the absolute log of angular distance, for $u\ge1/2$.

We detail a rational check. The first logarithm exceeds $1.894$ because $d>0.995$ and $e^{1.894}<1.995/B$, the latter by summing through degree 15 and bounding the remaining exponential series geometrically. Drop the two nonnegative powers of $v$. Inside, set $y=x/B$ on $[0,1]$. Outside, use $w\in[3/5,1]$ since $x=B(w+1/w)/2\le0.328$. Use the lower bound
$$
            \log w\ge -2\left(u+\frac{u^3}{3(1-u^2)}\right),
                         \qquad u=(1-w)/(1+w),
$$
by the series for the inverse hyperbolic tangent.

Split each parameter interval into 10,000 equal closed cells. For $H$ use the least $x$ of the cell, replacing $\pi$ by $3.14159$, clamping a negative radicand to zero and rounding the square root up to a multiple of $10^{-12}$. This is valid by monotonicity on the true range. For the inner case use the largest $y$ to evaluate the negative polynomial part of (10), since $r>2s$ makes $r T_2(y)/2+s T_4(y)/4$ nondecreasing on $[0,1]$. For the outer case use the smallest $w$ for the logarithm bound and the largest for the subtracted powers. The minima of the resulting lower estimates for (9), rounded down at six decimals, are $2.502204$ and $2.501668$ respectively.

The supplied **check.py** performs this rational calculation. A separate **replay.py** verifies the same strict margin by clearing denominators and counting polynomial roots on the entire intervals. With $U_0$ denoting the stated lower estimate at the actual parameter and $a=3.14159/2$, it checks positivity of
$$
 D=a\left(A+\frac{2x^2}{1+x^2}\right)+\tfrac{10}9 U_0-2.501,
 \qquad D^2-a^2\left(A^2-\frac{4x^2}{(1+x^2)^2}\right)
$$
after the respective rational substitutions for $x$. Both numerators and denominators are positive at the left endpoints and have no roots on the closed intervals. This finishes the upper bound.

# Opposite shifts and a lower bound

Here we quantify the method of [2]. Two ingredients are useful. First, an exterior power sees the **total** frequency difference of a matching. This retains the small singular values beyond the input rank even after a cutoff has increased that rank. Second, we compare all minor sizes simultaneously with barriers of varying curvature.

Suppose along a sequence tending to infinity that $r=r_5(m)=O(c)$, with $c=\pi m^2$. Choose feasible inputs of rank at most $r$. No attainment of a minimum tail at any prescribed rank is required. Put
$$
 \lambda=\frac{5}{2\pi},\quad a=1.004,\quad b=1.0001,
 \quad \alpha=1/200000,\quad K=500000,\quad \varepsilon=10^{-4}.
$$
For $A(v,w)=m\Psi(mv,mw)$ use the unitary Fourier transform
$$
 L(p,q)=\frac c\pi\iint A(v,w)e^{-2ic(pv+qw)}\,dv\,dw.
$$
Both kernels have norm one, rank at most $r$, and norm at most $e^{-\lambda c}$ outside their respective unit difference bands.

## A finite kernel

We use the band approximation of [2, Sections 3–4]. Here are the details for our constants. Partition the $p$ axis into half-open intervals $I_i$ of width $b-1$ indexed in order by $i\in\mathbb Z$. For each, keep the rectangle $I_i\times J_i$, with $J_i$ obtained by extending $I_i$ one unit to either side. All omitted pairs have $|p-q|\ge1$ and all retained pairs have $|p-q|\le b$. For any one residue of $i$ modulo 20001 the $J_i$ are disjoint. On the product of the two unions for this residue, the direct sum of the blocks differs from the restriction of $L$ by at most $e^{-\lambda c}$ in Hilbert–Schmidt norm, since the cross blocks are omitted pairs. The restriction has rank at most $r$. Retain the largest $r$ singular terms of this direct sum (or all if fewer), choosing them within individual blocks. By best rank approximation the resulting error is at most $e^{-\lambda c}$. Adding over the fixed residues gives $M$ with
$$
 \|M-L\|_2\le C e^{-\lambda c},\quad R=\operatorname{rank}M\le20001r,
 \quad \operatorname{supp}M\subset\{|p-q|\le b\}.
$$
Only $O(c)$ bounded rectangles occur. Subdivide each into pieces of side at most $1/c$. Some piece carries inverse polynomial norm. Translate both frequency variables equally to make its center $(p_0,q_0)$ satisfy $p_0+q_0=0$. This only modulates the physical kernel. After translation $p_0^2+q_0^2\le b^2/2$.

Let $B$ be the inverse transform of $M$ multiplied on the frequency side by
$\exp[-\alpha c((p-p_0)^2+(q-q_0)^2)]$. It is a rank-$R$ sum of entire products with $c^{-C}\le\|B\|_2\le 2$ for large $c$. Its norm on $|v-w|\ge a_0=(1+a)/2$ decays exponentially. Indeed the inverse transform of $M$ has norm $O(e^{-\lambda c})$ outside the unit band, and smoothing convolves it with
$$
 \frac c{\pi\alpha}\exp[-c(v^2+w^2)/\alpha+2ic(p_0v+q_0w)].
$$
Shifts of length at least $(a_0-1)/\sqrt2$ have exponentially small absolute kernel mass. This last decay need not achieve exponent $\lambda$.

As in [2, Section 12], there are $u,t$ real with $|t|\le a_0$ and
$$
 |f(t)|\ge c^{-C'},\qquad f(z)=B(u+z/2,u-z/2).
$$
Indeed, on a square grid of side $a_0$ the sum of squared cell norms on the three central diagonals is at least inverse polynomial. On each diagonal the sum of cell norms is at most $\sqrt R\|B\|_2$, by Cauchy–Schwarz for each Schmidt term followed by summation. Some cell therefore has inverse polynomial norm even after restricting to $|v-w|\le a_0$. Also $|f(x+iy)|\le C\sqrt c\,e^{cb|y|}$ by Cauchy–Schwarz in the inverse transform.

## A high minor at arbitrary height

Use the Fock space of [2, Section 5] with squared norm
$$
 \|g\|^2=\frac{Kc}\pi\int_{\mathbb C}|g(\xi)|^2e^{-Kc|\xi|^2}\,d^2\xi .
$$
For arbitrary real centers with $|v-w|=a$, let
$$
 U(z)(\xi,\eta)=B(v+z+\xi,w+\bar z+\eta),\qquad z=x+iy.
$$
In the tensor product of two such spaces denote the leading singular products of $U(z)$ by $L_k(z)$, with $L_0=1$ and $L_k=0$ for $k>R$. Fix
$$
 \sigma=0.0028,\qquad n=\lceil\sigma c\rceil .
$$
We claim, uniformly for large $c$, that
$$
 \begin{aligned}
 L_1(x)&\le e^{c(-\lambda+\varepsilon)},\\
 L_1(x+iy)&\le e^{c(2b|y|+\varepsilon)},\\
 L_n(x+iy)&\le e^{cn(-\lambda+2b|y|+\varepsilon)+\lambda cr}.
 \end{aligned}                                                       \tag{11}
$$

For the first estimate put $h=(\Re\xi,\Re\eta)$, $l=(\Im\xi,\Im\eta)$ and $d=(a-1)/\sqrt2$. Continue the smoothing convolution to complex arguments. Cauchy–Schwarz on the unit band and its complement gives
$$
 |U(x)(\xi,\eta)|\le C\sqrt c\,
 \left(e^{-\lambda c}+e^{-c(d-|h|)_+^2/\alpha}\right)
 e^{c(\sqrt2 b|l|+|l|^2/\alpha)}.
$$
In the band term we used the $L^2$ norm of the Gaussian kernel outside a disk of radius $(d-|h|)_+$. From the square root of the Fock weight use $0.45 Kc|h|^2$ of real Gaussian decay, leaving $0.05 Kc|h|^2$ for integration. The minimum of $(d-|h|)_+^2/\alpha+0.45K|h|^2$ is
$$
 \frac{d^2}{\alpha+1/(0.45 K)}>\lambda.
$$
Integration in $l$ by completing the square in the radial variable costs at most a polynomial times $\exp[cb^2/(K-2/\alpha)]$ in norm. Here $K>2/\alpha$ and $b^2/(K-2/\alpha)<\varepsilon$. This proves the real boundary estimate.

For the other estimates use the kernel $M_y(p,q)=e^{-2cy(p-q)}M(p,q)$. To form $U(z)$ from it, apply the following maps separately in the two factors. The first has kernel
$$
 (c/\pi)^{1/2}e^{-\alpha c(p-p_0)^2+2icp(v+x+\xi)}
$$
and the second changes $p,p_0,v,\xi$ to $q,q_0,w,\eta$. The squared Hilbert–Schmidt norm of the first equals
$$
 \frac c\pi\int_{\mathbb R} e^{-2\alpha c(p-p_0)^2+4cp^2/K}\,dp
 = C\sqrt c\,e^{4c p_0^2/(K-2/\alpha)}.
$$
Thus the product of the two operator norms is at most $C\sqrt c\,e^{cb^2/(K-2/\alpha)}$. This proves the second bound using $\|M_y\|_2\le 2e^{2cb|y|}$.

For the third bound, the kernel of the $n$th exterior power of $M_y$, on antisymmetric functions with the ambient product measure, is
$$
 \frac1{n!}\exp\left[-2cy\sum_{i=1}^n(p_i-q_i)\right]
             \det[M(p_i,q_j)]_{i,j=1}^n.
$$
This follows by antisymmetrizing the product kernel in its columns. Where the determinant is nonzero some permutation pairs every $p_i$ to a $q_j$ within $b$. Hence the absolute value of the sum difference is at most $nb$, even though individual unmatched differences may be unbounded. The exterior Hilbert–Schmidt norm therefore grows by at most $e^{2cbn|y|}$ from height zero. At zero this norm is bounded by
$$
 2^{R/2}\,2^n\max(1,C)^n e^{-\lambda c(n-r)}
$$
since the exterior singular values are products on $n$-element subsets, and each singular value beyond the first $r$ is at most $C e^{-\lambda c}$ by approximation by $L$. For $r>n$ this bound is just loose. Each of the two factor maps contributes at most its operator norm to the power $n$ by exterior functoriality, with the transpose acting on the second side. Since $R=O(c)$ and $n\sim\sigma c$, all remaining factors have logarithm $o(cn)$ after extracting the stated exponential bounds. This proves (11).

## Simultaneous comparison

We recall the local estimate [2, Sections 7–9]. Write $s_j$ for the singular values of $U(z)$ and set $s_{R+1}=0$. For $1\le k\le R$, if $\tau=s_{k+1}/s_k\le1/2$, then $\log L_k$ has a smooth local lower support $h$ (equal at the given point) with
$$
                   \partial\bar\partial h\ge-\tau kKc .             \tag{12}
$$
Here $\partial\bar\partial=\Delta/4$. The hypotheses hold since all frequency supports are compact at each $c$, and translation preserves linear independence of the entire factors. For clarity, a derivation follows. At the given point take a Schmidt expansion $\sum_j s_j e_j\otimes f_j$ and leading $k$ projections $P,Q$. For $D$ the holomorphic derivative, set $u_i=(1-P)De_i$, $v_i=(1-Q)Df_i$ for $i\le k$. At displacement $t$ use the test families $e_i+t u_i$, $f_i+\bar t v_i$. Take the log modulus of the determinant of their pairings against the displaced tensor, subtracting half the log determinant of each family Gram matrix. This is a lower support by orthonormalization and the exterior norm.

With inner products linear in their second entry, put $X=\sum_i\|u_i\|^2$, $Y=\sum_i\|v_i\|^2$. The mixed derivative of this support at zero is
$$
 \frac{X+Y}{2}+\Re\sum_{i\le k<j}\frac{s_j}{s_i}
 \left(\langle e_i,De_j\rangle\langle f_i,Df_j\rangle
       +\langle u_i,e_j\rangle\langle v_i,f_j\rangle\right).
$$
Indeed the tensor derivatives in $t,\bar t$ differentiate its first and second factors respectively. The mixed terms from differentiating both leading factors cancel against the inverse-matrix derivative in the log determinant. Pairing differentiated tests with those leading derivatives gives $X+Y$ before Gram normalization. The remaining two products come from differentiating either both subordinate factors or both tests. The first array of pairings $\langle e_i,De_j\rangle$ has squared norm at most $X+kKc$ by Bessel applied to $(1-P)D^*e_i$ and $\|D^*g\|^2=\|Dg\|^2+Kc\|g\|^2$ (expand in normalized monomials). The compressed derivative and its adjoint have equal squared matrix norm. The other three arrays have respective bounds $Y+kKc,X,Y$. Cauchy–Schwarz bounds the loss by $\tau(X+Y+kKc)$, proving (12).

For $0\le k\le n$, let
$$
 d_k=\sum_{j=1}^{n-1}\frac{\min(k,j)(n-\max(k,j))}{n}
                                 \log\frac{n}{n-j}.
$$
Then $d_0=d_n=0$, $2d_k-d_{k-1}-d_{k+1}=\log(n/(n-k))$ in the interior, and $d_1\le(n-1)/e$ by maximizing $-s\log s$ on the unit interval. Put $H=27000$ and
$$
 W_k(y)=kc(-\lambda+2b|y|+\varepsilon)
       +\frac{k}{n}\lambda cr+k(n-k)\log(2+H|y|)+d_k.
$$
We claim $\log L_k(x+iy)\le W_k(y)$ simultaneously, taking $\log 0=-\infty$. The cases $k=0,n$ and $y=0$ follow from (11). Any positive maximum of $\log L_k-W_k$ over all variables and sizes is attained with $0<k<n$, $k\le R$, $y\ne0$. Indeed the global $L_1$ bound in (11) and the logarithmic term give decay at vertical infinity for these sizes. On bounded height intervals $\|U(x+iy)\|\to0$ as $|x|\to\infty$ by Riemann–Lebesgue and dominated convergence, uniformly by taking convergent subsequences of heights. Compact frequency support gives an integrable majorant after Fock weighting for fixed $c$.

Comparison to both neighboring sizes at this maximum yields
$$
 \tau=\frac{L_{k-1}L_{k+1}}{L_k^2}
 \le e^{W_{k-1}+W_{k+1}-2W_k}
 =\frac{n-k}{n(2+H|y|)^2}\le\frac14 .
$$
By (12), the lower support minus $W_k$ has a local maximum but
$$
 \partial\bar\partial(h-W_k)
 \ge \frac{k(n-k)}{(2+H|y|)^2}\left(\frac{H^2}{4}-\frac{Kc}{n}\right)>0
$$
since $H^2\sigma>4K$. This proves the claim.

## Returning to the scalar strip

Evaluation at zero on each Fock factor has norm one, so $|U(z)(0,0)|\le L_1(z)$. At the two sides of the strip for $f$ the opposite shifts have size $|y|/2$. We obtain
$$
 \frac1c\log |f(\pm a+iy)|\le -\lambda+\varepsilon+b|y|
 +\frac{\lambda r}{n}+\sigma\left(\log(2+H|y|/2)+1/e\right)
$$
using $(n-1)/c\le\sigma$. Let $G=\sum_{j\ge0}(-1)^j/(2j+1)^2$ and $v_*=8aG/\pi^2$. The harmonic extension of $|y|$ used in [2, Sections 13–14] is
$$
 V(x,y)=\frac2\pi\int_0^\infty
 \left(1-\cos(sy)\frac{\cosh(sx)}{\cosh(sa)}\right)\frac{ds}{s^2}.
$$
It differs from $|y|$ by a bounded amount, equals $|y|$ at the sides and satisfies $V(t,0)\le V(0,0)=v_*$. The first assertions follow by comparison with the same integral with cosh ratio one. Harmonicity follows by differentiation in the interior. The center value is the first absolute moment of the density $(2a)^{-1}\operatorname{sech}(\pi y/(2a))$ with characteristic function $\operatorname{sech}(as)$, by Tonelli. Its moment follows by expanding the hyperbolic secant in exponentials.

Majorize the right side of the side bound by its tangent in $|y|$ at $v_*$, then replace $|y|$ in this affine majorant by $V(x,y)$. Its slope strictly exceeds $b$, so the resulting harmonic function dominates $c^{-1}\log |f|$ on sufficiently high horizontal ends by the global bound for $f$. Applying the maximum principle on the rectangle and using the lower estimate at $t$ gives
$$
 \lambda\le\varepsilon+bv_*+\frac{\lambda r}{n}
        +\sigma\left(\log(2+Hv_*/2)+1/e\right)+o(1).
$$
Consequently
$$
 C_-\ \ge\ \frac{\pi\sigma}{\lambda}\left(
 \lambda-\varepsilon-bv_*-\sigma\left(\log(2+Hv_*/2)+1/e\right)
 \right)>\frac1{4000}.                                               \tag{13}
$$
Indeed apply the estimate along a sequence attaining the liminf, which is finite by the upper bound. For the strict numerical comparison use $3.14159<\pi<3.14160$, $G<0.916$ by the alternating series through $j=100$, $1/e<0.37$ and $\log(2+Hv_*/2)<9.23$ by summing the exponential through degree 30. The script **lower.py** verifies these estimates using rational arithmetic.

# References

1. X. Zhang and Z. Cui, [Physics Commons proposal 3373](https://github.com/OpenRSI-Foundation/physics-commons/issues/3373), [quadratic upper construction](https://github.com/DelicateNorman/homodyne-input-rank/blob/f6ca4f6b627821e8fde9b18f0918dc2440c0d54c/compress.md), [problem card with the rescaling to rate five](https://openrsi.foundation/openrsi-physics/commons/p/PC-090919/).
2. X. Zhang and Z. Cui, [The rank cost of a better tail exponent](https://github.com/DelicateNorman/homodyne-input-rank/blob/3176fbe44a0ce76310b492c3d3d21bbb12b1091d/minors/proof.pdf), [section sources](https://github.com/DelicateNorman/homodyne-input-rank/tree/3176fbe44a0ce76310b492c3d3d21bbb12b1091d/minors).
