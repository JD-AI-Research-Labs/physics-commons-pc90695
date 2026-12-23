# Enlarged exponential-decay regions for the random-field XY model

We address part of [PC-90695, #5345](https://github.com/OpenRSI-Foundation/physics-commons/issues/5345). On the periodic cubic lattice of side $L$ use unit spins $S_i\in\mathbb R^2$ with uniform reference law, nearest-neighbor interaction $S_i\cdot S_j$ in the exponent, and field term $H n_i\cdot S_i$, all multiplied by $\beta>0$. The $n_i$ are independent uniform unit vectors. Use the full thermal and disorder correlation
$$
                G_{\beta,H,L}(x)=\mathbb E\langle S_0\cdot S_x\rangle .
$$

**Theorem.** For $H>0$ the bound
$$
          |G_{\beta,H,L}(x)|\le C \exp(-c\,\operatorname{dist}_\infty(0,x))
                                                                    \tag{1}
$$
holds with $c>0$ and $C<\infty$ independent of $L\ge3$ whenever **any** of the following holds:
$$
 \begin{array}{ll}
      \beta\le0.338 &\text{for all }H,\\
      \beta\le0.342 &\text{for }H\le1/2,\\
      \beta\ge1,\quad H\ge12-\dfrac{5}{8\beta},&\\
      6\,m(\beta(H-6))<H-6 &\text{for } H>6.
 \end{array}                                                       \tag{2}
$$
Here $m(k)$ is the mean of $\cos\theta$ in the density proportional to $e^{k\cos\theta}$, or $I_1(k)/I_0(k)$. More generally we give three scalar tests below. In particular (1) holds in the prescribed infinite-volume sense in these regions. We do not decide between the two alternatives of the question at arbitrary parameters.

The earlier [submission by Qian, #5657](https://github.com/QingyunQian/OpenProblemHunter/blob/74bc12d600898c1cc37e5af2da31433ba815ff81/problems/PC-090695-result/proof.md) proves the bound for $H\ge12$ at every positive temperature, and $\beta<\sqrt2/6$ at every field, using a local chord-metric estimate. It also gives the obstruction to lowering 12 for a temperature-uniform worst-field result. We keep the conditional coupling idea, prove the exact chord coefficient, then take advantage of the thermal randomness of the other five neighbors. In the third line of (2) the threshold tends to 12 as $\beta\to\infty$. The separate [path argument](paths.md) gives a temperature-uniform result below 12 by using the disorder law.

## 1. Three contraction tests

Write $f(k)=m(k)/k$, $f(0)=1/2$, and $K=\beta(H+6)$. Define
$$
 \begin{split}
 q_0&=6\beta f(\beta(H-6)_+),\\
 M&=5(1-m(K)^2)+(H-1-5m(K))_+^2,\\
 q_1&=3\beta\left(1-\frac{\beta^2 M}{8+6\beta^2(M+1)}\right).
 \end{split}                                                       \tag{3}
$$
Here the argument of $f$ is $\beta$ times $(H-6)_+$. For $H\ge6$ also put
$$
   a=H-6+\frac{1}{2\beta},\qquad s=1-m(K),\qquad
   q_2=\frac6a\left(1-\frac{5s}{a+5s+m'(K)/s}\right).               \tag{4}
$$
We will prove (1) if any available $q_i$ is strictly less than one.

The conditional spin at site $i$ has the law $\mu_{\beta W}$ in [the transport lemma](transport.md) with $p=2$, where $W=H n_i+\sum_{j\sim i} S_j$. If just one neighbor changes, apply (T2) along the straight chord. The field segment stays at distance at least $(H-6)_+$ from zero. By monotonicity of $f$, the Wasserstein distance between conditional laws is at most $q_0/6$ times the chord length of the change. This coefficient is optimal uniformly in the neighbor spins. When $H\ge6$ take them all equal to $-n_i$ and vary one in a tangent direction, attaining the derivative bound on a transverse linear test. When $H\le6$ take three symmetric pairs summing in total to $-H n_i$ and vary one spin infinitesimally. The derivative at the zero field is isotropic.

For the other tests we bound an average of the same coefficient. At a fixed point $z$ on the chord of the changing neighbor, $|z|\le1$, suppose the other five spins $S_h$ are independent, with distributions $\mu_{b_h}$ for arbitrary $|b_h|\le K$. Write
$$
                      Y=H n_i+z+\sum_h S_h .
$$
We show
$$
              6\beta\,\mathbb E f(\beta|Y|)\le q_j                 \tag{5}
$$
for $j=1$ and, if $H\ge6$, also $j=2$. This auxiliary expectation is only over the five spins.

### 1.1. The test using the second and fourth moments

We first note the planar estimate
$$
                         f(k)\le(4+k^2)^{-1/2}.
$$
By (T3), $k f'=1-2f-k^2 f^2$. The expansion at zero is $f=1/2-k^2/16+k^4/96+O(k^6)$, whereas the upper bound has quartic coefficient $3/256$. At a positive contact with $u=(4+k^2)^{-1/2}$ we have $k(f'-u')=-u(2u-1)^2<0$, preventing a first contact. In particular
$$
         2 f(k)\le 1-\frac{k^2}{8+(3/2)k^2},                       \tag{6}
$$
by $1-1/\sqrt{1+t}=t/(1+t+\sqrt{1+t})$ for $t=k^2/4$.

Put $\xi_h=S_h-\mathbb E S_h$, $v_h=\mathbb E|\xi_h|^2$, $V=\sum_h v_h$, $X=\sum_h\xi_h$ and $\mu=\mathbb E Y$. Then
$$
            M_0=\mathbb E |Y|^2=V+|\mu|^2\ge M
$$
since $|\mathbb E S_h|\le m(K)$. Each covariance matrix has operator norm at most $v_h$ and its radial eigenvalue is $m'(|b_h|)\le v_h/2$ by (T3) and decreasing $f$. At zero field both eigenvalues equal $1/2$. Since $|\xi_h|^2=v_h-2\xi_h\cdot\mathbb E S_h$,
$$
  |\mathbb E(\xi_h|\xi_h|^2)|\le v_h,\qquad
  \mathbb E|\xi_h|^4\le v_h^2+2v_h(1-v_h)\le2v_h.
$$
Expanding the fourth moment of $X$ and using independence, each unordered pair contributes $2v_h v_l+4\mathbb E(\xi_h\cdot\xi_l)^2\le6v_h v_l$. Therefore
$$
 \begin{split}
 \mathbb E |Y|^4
   &\le |\mu|^4+6|\mu|^2 V+4|\mu| V+3V^2+2V\\
   &\le 4 M_0^2+4 V
    \le 4 M_0(M_0+1).
 \end{split}
$$
Here $\mathbb E(X|X|^2)$ is the sum of the individual third moments and $4|\mu|\le 2|\mu|^2+2$. Apply Cauchy–Schwarz to get
$$
 \mathbb E\frac{\beta^2|Y|^2}{8+(3/2)\beta^2|Y|^2}
   \ \ge\ \frac{\beta^2 M_0^2}{8M_0+(3/2)\beta^2\mathbb E|Y|^4}
   \ \ge\ \frac{\beta^2 M}{8+6\beta^2(M+1)}.
$$
We used that the resulting rational bound increases in $M_0$. With (6) this proves (5) for $q_1$.

### 1.2. The test using the longitudinal field

By $1-m^2>m/k$ from (T3), $1/m>\sqrt{1+1/(4k^2)}+1/(2k)$ at $k>0$. In particular $\beta f(\beta u)\le1/(u+1/(2\beta))$ for $u\ge0$. If $H\ge6$ then
$$
                    |Y|\ge n_i\cdot Y\ge H-6+\sum_h(1+n_i\cdot S_h).
$$
Each term in the sum stochastically dominates $1-\cos\theta$ under density proportional to $e^{K\cos\theta}$. Indeed at fixed concentration, the probability of a cap about $-n_i$ is largest when the density is centered on that cap, by integrating its superlevel arcs. In this direction increasing the concentration increases the probability by monotone likelihood ratio in $\cos\theta$. This proves the claimed order, including for uniform spins.

Let $T$ be a sum of five independent copies of this lower variable. We have $\mathbb E T=5s$ and $\mathbb E T^2=25s^2+5m'(K)$. By independence and the stochastic order, then by Cauchy–Schwarz,
$$
 \beta\,\mathbb E f(\beta|Y|)\le \mathbb E\frac1{a+T}
  =\frac1a\left(1-\mathbb E\frac T{a+T}\right)
  \le\frac1a\left(1-\frac{(\mathbb E T)^2}{a\,\mathbb E T+\mathbb E T^2}\right).
$$
This gives (5) for $q_2$.

## 2. Coupling with five freshly sampled neighbors

Work on a finite cubic box with fixed spin assignments outside, with the same deterministic field directions inside the two systems. The box itself is bipartite. Start with the two Gibbs marginals, and resample one color at a time, alternating. Given the previous configurations, use independent pairs of samples at sites of that color, each pair optimally coupled in chord distance for its two conditional distributions. The Gibbs marginals are preserved, since each color has no internal edges. Measurable couplings within arbitrary additive error $\eta>0$ suffice. For instance round the circle to a fixed finite grid of mesh $o(\eta)$, use an optimal discrete transportation matrix, then sample conditionally in the chosen cells. The discrete matrix can be selected measurably by enumerating the finitely many basic solutions and breaking ties in a fixed order.

Suppose $q<1$ is one of the tests. Let $d_i(t)$ be the expected distance of the pair at a site $i$ updated at half-step $t$. At $t\ge2$ if all its neighbors are inside,
$$
                      d_i(t)\le\frac q6\sum_{j\sim i}d_j(t-1)+\eta.  \tag{7}
$$
Indeed, telescope the Wasserstein distance of the two conditional laws by replacing the six neighbor spins in a fixed order. For the term changing neighbor $j$, condition on the configurations just **before** step $t-1$ and on the sampled pair at $j$ in that step. The other five neighbors used by this term, some from one system and some from the other, are now independent spins of the precise type in (5). In particular this conditioning fixes $n_i$ and the whole chord for the change at $j$. Apply (T2) and integrate (5) along this chord. Multiplying by the chord length and averaging proves the termwise estimate. For $q_0$ one may simply use the deterministic bound.

At distance $l\ge1$ from the complement of the box this gives a difference of spin means of norm at most $2q^{l-1}$. Indeed take an update time at the site at least $l$, iterate (7) for $l-1$ levels, bound all remaining distances by two and let $\eta\downarrow0$. This proof does not assume that the full periodic lattice is bipartite.

For $r=\operatorname{dist}_\infty(0,x)\ge2$ on the torus use two boxes of radius $b=\lfloor(r-1)/3\rfloor$ about the sites. Each embeds as an ordinary box, and they have no edges between them. Given all exterior spins, the interior laws factor. As in [#5657](https://github.com/OpenRSI-Foundation/physics-commons/issues/5657), replace each conditional center mean by the mean obtained with independent uniform spins at the boundary, averaging over these boundary assignments. Each costs at most $2q^b$ by the bound just proved. The replacement means depend only on disjoint internal disorder variables and have expectation zero by rotation covariance. Their expected scalar product is therefore zero. Both means have norm at most one, so
$$
                      |G_{\beta,H,L}(x)|\le4 q^{\lfloor(r-1)/3\rfloor}.
$$
Together with the trivial estimate for $r<2$ this proves (1).

## 3. Explicit parameters

For $H>6$ the last line of (2) is exactly $q_0<1$. For $H\ge7$ and $\beta\le0.338$ we have $q_0\le6\beta/\sqrt{4+\beta^2}<1$. For the remaining high-temperature claims use the following upper bounds. In each row $\beta\le b$ and $K\le b(H_{\max}+6)$.

| Field range | $b$ | Upper bound on $m(K)$ | Lower bound on $M$ |
|---|---:|---:|---:|
| $0<H\le6$ | $0.338$ | $7/8$ | $75/64$ |
| $6\le H\le7$ | $0.338$ | $8/9$ | $110/81$ |
| $0<H\le1/2$ | $0.342$ | $37/50$ | $5(1-(37/50)^2)$ |

For the middle row use also $H-1\ge5$. To check the third column at the maximum argument $k$, put $u=k^2/4$ and use
$$
             m(k)=\frac k2
             \frac{\sum_{j\ge0} u^j/(j!(j+1)!)}
                  {\sum_{j\ge0} u^j/(j!)^2}.
$$
These series follow from the exponential series integrated over the circle and differentiation. Keep terms $0$ through $10$ and bound the numerator sum's tail by its first omitted term times $1/(1-u/(12\cdot13))$. Substitution of the fourth column and $\beta=b$ in $q_1$ gives values strictly below one, with all comparisons in [check.py](check.py) using rational arithmetic. The bound at fixed lower value of $M$ is increasing in $\beta$, since the subtracted fraction in (3) is below $1/6$ and its logarithmic derivative with respect to $\log\beta$ is at most two.

Finally let $\beta\ge1$, $H\ge12-5/(8\beta)$. If $a\ge6$ then $q_2<1$. Otherwise $H<12$, $a>5$, $K\ge17\beta$ and $6-a\le1/(8\beta)$. We have
$$
    s\ge\frac1{2K+1}\ge\frac1{37\beta},\qquad
    \frac{m'(K)}s\le\frac{2(2K+1)}{K^2}<\frac14
$$
by §1.2 and (T4) of the transport lemma. Consequently
$$
           (6-a)\left(1+\frac{m'(K)}{a s}\right)
               \le\frac{21}{160\beta}<\frac5{37\beta}\le5s.
$$
This is sufficient for $q_2<1$, proving the third line of (2). For example take $\beta=1$, $H=91/8$. The one-neighbor worst-case coefficient gives $q_0>1$ there, since $6m(43/8)>43/8$. The factor from #5657 at that minimum field is also above one after multiplication by six. Both strict comparisons are checked by the same series in [check.py](check.py), bounding also the denominator tail with ratio $u/144$.
