# Disorder averaging along self-avoiding paths

We use the model of [the main proof](proof.md). The following result uses randomness of the field directions already in estimating the influence of a distant spin.

**Theorem.** Suppose $H>6$ and for some $\alpha$ we have
$$
 \arcsin(6/H)<\alpha<\pi/2,\qquad
                   10(\tan\alpha+\cos\alpha)<\pi H.              \tag{S1}
$$
Then the full correlation satisfies (1) of the main proof for all sufficiently large $\beta$, with constants uniform in that range and in $L\ge3$. The result holds also for the disorder-averaged correlation of ground states. In particular these conclusions hold for every $H\ge7$.

In addition, **at every positive temperature** the full correlation satisfies (1) for $H\ge237/20=11.85$. At fixed such $H$ one can take the constants uniform in temperature.

This strengthens the strong-field conclusions discussed in [PC-90695](https://github.com/OpenRSI-Foundation/physics-commons/issues/5345), including the zero-temperature region of [Feldman](https://arxiv.org/abs/cond-mat/0002109). It does not give a temperature-uniform mixing estimate for worst-case deterministic fields. The distinction matters in light of [Qian's example, #5657](https://github.com/OpenRSI-Foundation/physics-commons/issues/5657).

## 1. One field angle

Write $n_a=(\cos a,\sin a)$ and $v_a=n'_a$. Work first on any subset $V$ of the torus with arbitrary fixed exterior spins. For $i,j\in V$ define
$$
 C_V(i,j;\phi)=\beta\,\operatorname{Cov}_V(S_i,S_j\cdot v_\phi).
$$
This is a two-dimensional vector of thermal covariances for a fixed disorder realization. The angles used as directions of differentiation will be deterministic at each step. Let $a$ be the field angle at $j$, and fix all other disorder for now. Take $S,S'$ independent with the full one-site marginal at $j$, denoted by $\mathbb P_a$. If $S=n_\theta$ let
$$
              f(\theta)=\langle S_i\mid S_j=n_\theta\rangle_V .
$$
For $i=j$ this is $n_\theta$. Otherwise it is the mean in $V\setminus\{j\}$ with the additional fixed spin $n_\theta$ at $j$. Crucially, $f$ does not depend on $a$. It is smooth by the finite-volume Gibbs formula.

We need a uniform bound $\varepsilon$ on the probability that the angle of $S$ is outside distance $\alpha$ from $a$. Under the first inequality of (S1) one can take $\varepsilon\le C_H e^{-c_H\beta}$ for $\beta\ge1$ with constants also depending on $\alpha$. Indeed, condition on all the other spins. The local vector $W=H n_a+\sum_{h\sim j} S_h$ has length at least $H-6$ and direction within $\arcsin(6/H)$ of $a$, by the disk of radius six. The density is proportional to $\exp(\beta W\cdot S)$. On the excluded set the angular distance from $W$ is at least $\alpha-\arcsin(6/H)>0$. Comparing with an arc about $W$ of half that angular radius gives the bound, uniformly in the conditioning. Section 4 makes this quantitative for a specific parameter range.

The independent-copy covariance identity and the fundamental theorem of calculus on the shorter circular arc $I(S,S')$ give
$$
 |C_V(i,j;\phi)|\le \int_0^{2\pi} |f'(\theta)|\,K_a(\theta,\phi)\,d\theta,\qquad
 K_a=\frac\beta2 \mathbb E_a\left[|(S-S')\cdot v_\phi|\,\mathbf1_{\{\theta\in I(S,S')\}}\right].   \tag{S2}
$$
Arc ties and endpoint equalities are null events at finite $\beta$. We claim that for $r=\operatorname{dist}(\theta-\phi,\pi\mathbb Z)\in[0,\pi/2]$ and
$$
 g(r)=\begin{cases}
           \cos r/\cos\alpha & r\le\alpha,\\
           \cos(r-\alpha)& r>\alpha,
       \end{cases}
 \qquad A=\frac{2}{\pi}(\tan\alpha+\cos\alpha),
$$
we have
$$
 \int_0^{2\pi} K_a(\theta,\phi)\,\frac{da}{2\pi}
 \le \frac{g(r)}{2\pi H}
      +\frac{\beta}{2\pi}\int_0^{2\pi}
        \mathbb E_a\!\left[\mathbf1_{\rm bad}
           \big(\mathbf1_{\{\theta\in I(S,S')\}}
                   +g(r)\mathbf1_{\{|a-\theta|_{\rm circ}\le\alpha\}}\big)\right]\,da . \tag{S3}
$$
Here bad means that at least one of the two spins is outside the stated angular bound, so its probability is at most $2\varepsilon$.

To prove this claim, on a good pair the whole short arc lies within $\alpha$ of $a$. When it contains $\theta$, let $b$ be its midpoint angle and $x=|b-a|_{\rm circ}$. Then $|b-\theta|_{\rm circ}\le\alpha-x$. The difference of the spins is parallel to $v_b$, so
$$
 \frac{|(S-S')\cdot v_\phi|}{|(S-S')\cdot v_a|}
   =\frac{|\cos(b-\phi)|}{\cos x}
   \le \frac{\cos((r-\alpha+x)_+)}{\cos x}\le g(r).
$$
For $r\le\alpha$ the last quotient is nondecreasing in $x$ and for $r>\alpha$ it is decreasing, as seen by differentiation on the two smooth pieces. This yields the stated endpoints of the bound.

For $|a-\theta|_{\rm circ}\le\alpha$ define $B_\theta$ to be the half-circle $(\theta,\theta+\pi)$ in angular coordinates. On good pairs both angles lie strictly between $\theta-\pi$ and $\theta+\pi$ on a common lift. The arc contains $\theta$ precisely when the two indicators of $B_\theta$ differ. On the good arc the transverse component in direction $v_a$ increases with angle. Hence
$$
 |(S-S')\cdot v_a|\,\mathbf1_{\{\theta\in I(S,S')\}}
 =(\mathbf1_{B_\theta}(S)-\mathbf1_{B_\theta}(S'))(S-S')\cdot v_a
$$
there. On restoring the bad pairs the signed product on the right is bounded below by $-2$ on those pairs. The expectation of this product over **all** pairs, times $\beta/2$, is exactly
$$
                  H^{-1}\partial_a\mathbb P_a(S\in B_\theta)
$$
by differentiation of the Gibbs density at site $j$. Its integral over $[\theta-\alpha,\theta+\alpha]$ is at most $1/H$. Adding the possible errors from discarding the signed product and from the original bad pairs in (S2) proves (S3).

For iteration we need a **deterministic** majorant independent of every other field and boundary spin. In the first error term use $\mathbf1_{\{\theta\in I\}}\le1$, and in the second retain the angular restriction, in both cases bounding the bad probability by $2\varepsilon$. This gives
$$
       \int_0^{2\pi}K_a(\theta,\phi)\,\frac{da}{2\pi}
         \le w(\theta,\phi):=
         \frac{g(r)}{2\pi H}+2\beta\varepsilon
                      \left(1+\frac{\alpha}{\pi}g(r)\right).
$$
The mean of $g(r)$ in $\theta$ is $A$, from integrating the two cosine pieces. We obtain
$$
  \int_0^{2\pi} w(\theta,\phi)\,d\theta
    \le c:=\frac{A}{H}+2\beta\varepsilon(2\pi+2\alpha A).              \tag{S4}
$$
This avoids taking a supremum over boundary values before the next disorder average.

## 2. Iterating without revisits

Write $D_V(i,j;\phi)=\mathbb E |C_V(i,j;\phi)|$, now averaging all internal disorder. If $i=j$, $|f'|=1$ and (S2)–(S4) give $D_V(i,i;\phi)\le c$. If $i\ne j$ differentiation in the fixed boundary angle at $j$ gives
$$
 f'(\theta)=\sum_{k\in V:\ k\sim j} C_{V\setminus\{j\}}(i,k;\theta)
$$
where the new boundary spin at $j$ is $n_\theta$. Integrate (S2) first in $a$ and then in all other fields. Independence of those fields from $a$ and the deterministic bound give
$$
 D_V(i,j;\phi)
    \le \sum_{k\in V:\ k\sim j}\int_0^{2\pi}
                  w(\theta,\phi) D_{V\setminus\{j\}}(i,k;\theta)\,d\theta .  \tag{S5}
$$
Every boundary angle in this recurrence is fixed at its own integration point, so all bounds apply without any assumption of independence between spin values in the original Gibbs state.

The path starting at $j$ never revisits a vertex because the vertex is removed at each step. The iteration is finite. Each path of length $n$ ending at $i$ contributes at most $c^{n+1}$, and branches not reaching $i$ contribute zero. There are at most $6\cdot 5^{n-1}$ such paths when $n\ge1$. Thus if $q=5c<1$, for a constant $C$ depending on $c$ we have
$$
              D_V(i,j;\phi)\le C q^{\operatorname{dist}(i,j)},    \tag{S6}
$$
where $\operatorname{dist}$ denotes graph distance on the original torus. By (S1) and the exponential bound on $\varepsilon$, one can fix a common $c<1/5$ in (S4) for all sufficiently large $\beta$. For $H\ge7$, (S1) holds by continuity from $\alpha=\arcsin(6/7)$, since
$$
          10\left(6/\sqrt{13}+\sqrt{13}/7\right)<7\pi .
$$

## 3. From responses to the full correlation

Use (S6) on the torus. The thermal covariance contribution to $G$ is bounded in absolute value by $2C q^{\operatorname{dist}(i,j)}/\beta$, using the two coordinate directions. To estimate the rest, set $F_i=\langle S_i\rangle$. Its disorder average is zero by simultaneous rotation invariance. Writing $a_k$ for a field angle, we have
$$
           \partial_{a_k}F_i=H C_V(i,k;a_k).
$$
Here the direction on the right depends on the field. To use (S6), resolve $v_{a_k}$ in the two fixed coordinate directions and use the triangle inequality. If $F_i^{(k)}$ uses an independently resampled angle at $k$, integrate the derivative along the whole circle as a bound for the difference between the two values. After averaging over the other angles this gives
$$
        \mathbb E|F_i-F_i^{(k)}|
                       \le 4\pi H C q^{\operatorname{dist}(i,k)} .
$$

Reveal the fields in any fixed order and let $\Delta_k F_i$ be the martingale difference at $k$. It is the conditional expectation of $F_i-F_i^{(k)}$ given the fields through $k$. Hence its mean norm obeys the last bound, and it is also bounded by two pointwise. By orthogonality,
$$
  |\mathbb E F_i\cdot F_j|
     \le\sum_k |\mathbb E(\Delta_k F_i\cdot\Delta_k F_j)|
     \le 8\pi H C \sum_k
            q^{\max(\operatorname{dist}(i,k),\operatorname{dist}(j,k))}.
$$
The maximum is at least $\operatorname{dist}(i,j)/4+\operatorname{dist}(i,k)/2$. The remaining sum of $q^{\operatorname{dist}(i,k)/2}$ is uniformly bounded by its counterpart on $\mathbb Z^3$ using nearest representatives. This proves (1), uniformly when $H$ is fixed, $\beta$ is bounded below and a common $c<1/5$ works.

The finite-volume ground state is almost surely unique for $H>6$. Indeed the maximum over spins of the negative Hamiltonian is Lipschitz in the field angles. Almost everywhere its partial derivatives exist simultaneously. At such a point each maximizing configuration gives those derivatives by touching the maximum from below. This fixes $H S_i\cdot v_{a_i}$ at every site. Every maximizing spin is parallel and aligned with its local vector, which has strictly positive projection on $n_{a_i}$, so the transverse component determines the spin uniquely. At fixed $L$ compactness and full support of the reference measure imply concentration at that unique configuration as $\beta\to\infty$. Bounded convergence in the disorder average passes (1) to zero temperature.

## 4. Joining the temperature ranges

For $237/20\le H\le12$ and $\beta\ge25/6$ take
$$
          \alpha=\arccos(1/3),\qquad \psi=\pi/6 .
$$
We can take
$$
             \varepsilon=\frac7{2\sqrt\beta}\exp(-21\beta/10).     \tag{S7}
$$
To see this, condition again on every other spin and take $a=0$ by rotation. For $\alpha\le\theta\le\pi$ comparison of the local energy with the direction $\psi$ gives
$$
 \begin{aligned}
 |W|-W\cdot n_\theta
 &\ge H(\cos\psi-\cos\theta)-12\sin((\theta-\psi)/2)\\
 &\ge 21/10+2(\theta-\alpha).
 \end{aligned}
$$
Indeed at $\alpha$ the first right side is at least
$$
 \frac{237}{20}\left(\frac{\sqrt3}{2}-\frac13\right)
          -6\sqrt{2-\frac{\sqrt3+2\sqrt2}{3}} > 21/10 .
$$
For the increment, the mean of $\sin t$ from $\alpha$ to $\theta$ is at least the minimum of $\sin\alpha$ and $(1+\cos\alpha)/(\pi-\alpha)$. It first increases and then decreases, since the integrand increases up to $\pi/2$ and then decreases and can cross its running mean only downwards thereafter. Both lower endpoint estimates exceed $0.68$, using $\alpha>1.2$ (from the cosine series). Thus the increment per unit angle is at least $0.68 H-6>2$. Use $-\psi$ on the negative side.

The integral of $\exp(\beta(W\cdot n_\theta-|W|))$ over the two excluded arcs is therefore at most $\exp(-21\beta/10)/\beta$. The full integral is at least $2 e^{-1/2}/\sqrt{18\beta}$ by integrating within angle $1/\sqrt{18\beta}$ about $W$ and using $|W|\le18$. This proves (S7) since $\sqrt{18e}<7$.

Here $A=2(2\sqrt2+1/3)/\pi$, so $A/H<0.17$ and $2\pi+2\alpha A<2\pi+\pi A<12.62$. The function $\sqrt\beta\exp(-21\beta/10)$ decreases on the range considered, and $\exp(35/4)>6300$ by the series through degree 19. Consequently
$$
                c<0.17+7\cdot 2.05\cdot12.62/6300<1/5 .
$$
All the displayed decimal comparisons follow, for instance, using $3.14<\pi<22/7$, $1.414<\sqrt2<1.4143$, $\sqrt3>1.732$ and $e<2.72$.

For $\beta\le1$ the test $q_0$ in [the main proof](proof.md) is at most $6/(H-6+1/(2\beta))<1$ in this field range. For $1\le\beta\le25/6$, $12-5/(8\beta)\le237/20$, so the strict $q_2$ bound there applies. The bounds stay below one uniformly by continuity on the compact ranges, including the zero limit of $q_0$ as $\beta\downarrow0$. This joins the estimates. For fixed $H>12$ the simpler $q_0\le6/(H-6)$ suffices throughout.
