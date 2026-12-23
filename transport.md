# The exact one-spin coefficient in chord distance

Let $p\ge2$ be the number of spin components. On the unit sphere in $\mathbb R^p$ let $\mu_b$ have density proportional to $\exp(b\cdot S)$ relative to surface area. Distances are Euclidean **chords**. Write $b=k e_1$, $S=(x,y)\in\mathbb R\times\mathbb R^{p-1}$ after rotation, and define
$$
          m(k)=\mathbb E_{\mu_b} x,\qquad
          f(k)=m(k)/k,\qquad f(0)=1/p .
$$

**Lemma.** For every real function $g$ on the sphere of Lipschitz constant at most one,
$$
       \big|\nabla_b\,\mathbb E_{\mu_b}g\big|\le f(|b|).              \tag{T1}
$$
This is attained by a linear functional in a unit direction perpendicular to $b$. The function $f$ is strictly decreasing for $k>0$. By integration on a line and Kantorovich–Rubinstein duality this gives
$$
 W_1(\mu_b,\mu_{b'})\le |b-b'|\int_0^1 f(|(1-t)b+tb'|)\,dt.          \tag{T2}
$$

For the planar case, [Qian, #5657](https://github.com/QingyunQian/OpenProblemHunter/blob/74bc12d600898c1cc37e5af2da31433ba815ff81/problems/PC-090695-result/proof.md) uses the covariance and a variance estimate on the sphere. We extend each test to the **ball**. There we realize the radial and transverse responses as boundary fluxes of orthogonal vector fields in a weighted integral.

## 1. Scalar bounds

Write $w=e^{kx}$ and let $Z$ be its surface integral. We have
$$
           m'=\operatorname{Var}_{\mu_b}(x)
                   =1-m^2-(p-1)m/k>0 .                             \tag{T3}
$$
Indeed, the divergence theorem applied to $w e_1$ and to $y_j w e_{j+1}$ gives
$$
      \frac1Z\int_{\rm ball} w =m/k=\mathbb E_{\mu_b} y_j^2
                         \qquad(k>0).
$$
Use $|S|^2=1$ for (T3). The derivative identity for the variance and $\partial_v\mathbb E g=\operatorname{Cov}(g,v\cdot S)$ follow from differentiation of the density. Thus the transverse linear test attains (T1) if the bound is proved.

Near zero, (T3) and odd analyticity give
$$
           m=\frac{k}{p}-\frac{k^3}{p^2(p+2)}+O(k^5).
$$
In particular $m'-f=k f'$ starts negative. At a positive zero its derivative is $-2m m'<0$ by (T3), preventing a first zero. So $f$ decreases, with $p f(k)<1$ for $k>0$.

We also need the stronger type of estimate
$$
                    Q(k):=\frac{k^2m'(k)}{m(k)^2}<p\qquad (k>0).    \tag{T4}
$$
Here $Q=p-k^2/(p+2)+O(k^4)$. At a point with $Q=p$, put $r=m/k$, so $m'=pr^2$ and $m^2=1-(p-1)r-pr^2$. Differentiating with (T3) gives
$$
          m Q'=\big((3-p)r-2m^2-2m'\big)Q+(p-1)
                     =(p+1)(pr-1)<0
$$
at such a point. This proves (T4).

## 2. A divergence-free radial response

Assume $k>0$. We seek a vector field on the ball of the form
$$
 V=w(\alpha(x),-B(x)y),\qquad B=(\alpha'+k\alpha)/(p-1).
$$
It is divergence-free. The desired outward normal component on the sphere is $w(x-m)$, so we impose
$$
           (1-x^2)(\alpha'+k\alpha)=(p-1)(m-x+x\alpha).             \tag{T5}
$$
The solution regular at both ends is
$$
 \alpha(x)=
 \frac{(p-1)\int_x^1 (t-m)e^{kt}(1-t^2)^{(p-3)/2}\,dt}
      {e^{kx}(1-x^2)^{(p-1)/2}} .
$$
The numerator vanishes also at $-1$ by the density of $x$ on the sphere. It is positive in the interior, by using the integral from $-1$ with opposite sign if $x<m$. Factoring out the endpoint powers in the integral gives analytic extensions at both ends, with $\alpha(\pm1)=1\mp m$. For instance near $1$ expand the analytic factor multiplying $(1-t)^{(p-3)/2}$ and integrate each term.

We claim $\alpha$ decreases. Differentiating (T5) at the endpoints gives
$$
 \begin{split}
 (p+1)\alpha'(1)&=(p-1)m-2k(1-m)<0,\\
 (p+1)\alpha'(-1)&=(p-1)m-2k(1+m)<0 .
 \end{split}
$$
Use $(p-1)m<k(1-m^2)$ from (T3). Let $x_0\in(0,1)$ be the unique root in $(-1,1)$ of $P(x)=(p-1)x-k(1-x^2)$. We have $x_0>m$, and $\alpha'(x_0)<0$ by (T5). At any interior zero of $\alpha'$ the same equation and its derivative give
$$
       (1-x^2)\alpha''=(p-1)
            \frac{k\big((x-m)^2+m'\big)}{P(x)} .
$$
Thus any zero to the left of $x_0$ would be a strict crossing from positive to negative, impossible given the initial negative sign. Any zero to the right would cross from negative to positive, impossible given the final negative sign. This proves the claim.

## 3. Comparing the two energies

Let $\mathbb E_\lambda$ denote expectation of $x$ for normalized volume density proportional to $w$ in the ball, hence with marginal proportional to $w(1-x^2)^{(p-1)/2}\,dx$. The flux of $xV$ is $w x(x-m)$ on the sphere. Its divergence is $w\alpha$. Consequently
$$
   \mathbb E_\lambda \alpha = k m'/m,\qquad
   \mathbb E_\lambda x=\partial_k\log(Zm/k)=1/m-p/k.               \tag{T6}
$$
Put $u=1-\alpha$. From $(1-x^2)B=m-xu$ and one integration by parts,
$$
 \begin{split}
 (p-1)\mathbb E_\lambda[(1-x^2)B^2]
  &= \mathbb E_\lambda[(m-xu)(\alpha'+k\alpha)]\\
  &= \mathbb E_\lambda[\alpha(u+xu'+(p-1)xB)]\\
  &= \mathbb E_\lambda[\alpha u+kx\alpha^2].
 \end{split}
$$
The boundary terms vanish by the endpoint powers and bounded coefficients. Under ball volume conditioned on $x$ the mean of $|y|^2$ is $(1-x^2)(p-1)/(p+1)$. Thus the squared norm of $V$ with weight $1/w$, divided by the ball integral of $w$, is
$$
  D=\mathbb E_\lambda\left[\alpha^2+\frac{p-1}{p+1}(1-x^2)B^2\right],
   \qquad (p+1)D=\mathbb E_\lambda[\alpha+(p+kx)\alpha^2].
$$
Since $x$ increases and $\alpha^2$ decreases, their covariance is nonpositive by taking two independent copies. Also $(\alpha-1)^2\le m^2$ by the endpoint values. With (T6) this gives
$$
 \begin{split}
 (p+1)D
   &\le \mathbb E_\lambda\alpha+(p+k\mathbb E_\lambda x)\,
                                  \mathbb E_\lambda\alpha^2\\
   &\le k m'/m + (k/m)(2k m'/m-1+m^2)\\
   &=2Q-(p-1)<p+1
 \end{split}
$$
using (T3) and (T4).

## 4. Testing the flux

For a unit direction $(a,v)$ use the vector field $aV+w(0,v)$. It has zero divergence and normal component $w(a(x-m)+v\cdot y)$ on the boundary. The two summands are orthogonal with weight $1/w$ by the odd $y$ integral. Consequently its squared norm with that weight is at most the ball integral of $w$, since $a^2D+|v|^2\le1$.

Extend $g$ to a one-Lipschitz function on Euclidean space by the infimum of $g(s)+|s-\cdot|$ over sphere points $s$. Smooth by convolution, keeping the gradient norm at most one. For each smooth approximant, the divergence theorem and Cauchy–Schwarz bound the absolute integral of the test against the normal component, divided by $Z$, by
$$
    \frac1Z\left(\int_{\rm ball} w\right)^{1/2}
            \left(\int_{\rm ball}|aV+w(0,v)|^2/w\right)^{1/2}
                      \le m/k .
$$
Pass to the uniform limit on the sphere. This bounds precisely the directional derivative of the expectation by the covariance identity. At $k=0$ take the limit, or use constant fields in the ball. This proves (T1) and (T2).
