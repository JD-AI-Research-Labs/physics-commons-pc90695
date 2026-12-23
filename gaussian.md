# Strong Gaussian disorder at all temperatures

This note treats the Gaussian variant in the “Beyond” section of [PC-90695](https://github.com/OpenRSI-Foundation/physics-commons/issues/5345). The strong-disorder question is discussed in [Dario, Harel and Peled, §9](https://arxiv.org/abs/2101.01711). Unlike the fixed-length case treated by [Feldman](https://arxiv.org/abs/cond-mat/0002109) at zero temperature, local fields can be arbitrarily small. We bound responses by integrating one Gaussian vector at each step of the [self-avoiding path argument](paths.md).

On the periodic cubic lattice of side $L\ge3$ in any fixed dimension $d\ge1$ use the same planar spins and nearest-neighbor interaction as in [the main proof](proof.md), with field vectors $H\eta_j$, where the $\eta_j$ are independent $N(0,I_2)$. Define $\mu_d=\limsup_{n\to\infty} a_n^{1/n}$ for the number $a_n$ of $n$-step self-avoiding paths from the origin in $\mathbb Z^d$.

**Theorem.** Suppose
$$
            H>\mu_d B,\qquad
            B=2\sqrt{2/\pi}+\sqrt\pi.                            \tag{G1}
$$
Then the full correlation satisfies
$$
 \left|\mathbb E\langle S_i\cdot S_j\rangle\right|
       \le C e^{-m\,\operatorname{dist}(i,j)}
$$
with positive constants depending only on $H,d$, uniformly in $L$, at every $\beta>0$ and in the ground state. Here $\operatorname{dist}$ is graph distance on the torus. Since $\mu_d\le 2d-1$ by excluding immediate reversals, in dimension three it suffices to have $H>5B$ (in particular $H\ge16.85$). Using [Alm's bound](https://doi.org/10.1017/S0963548300000547) $\mu_3<4.756$ also used in [the fixed-neighbor argument](neighbor.md), $H\ge16.02$ suffices since $4.756 B<16.02$ (use $3.14159<\pi<3.14160$). This is a result for a region of the Gaussian phase diagram.

## 1. Splitting between the two arcs

Use the notation of [the path proof](paths.md), §§1–2. In particular $C_V(i,j;\phi)$ is $\beta$ times the vector covariance of $S_i$ with $S_j\cdot v_\phi$ in a subset $V$ with fixed boundary spins, and $v_\phi=(-\sin\phi,\cos\phi)$. Hold the other fields fixed and take two independent draws $S,S'$ from the one-site marginal at $j$, using the common field realization. Write $\Delta=S-S'$, $l=|\Delta|$, $X=|\Delta\cdot v_\phi|$ and denote this pair expectation by $\mathbf E_\eta$, with $\eta=\eta_j$. The function
$$
                  f(\theta)=\langle S_i\mid S_j=(\cos\theta,\sin\theta)\rangle
$$
does not depend on $\eta$. In the independent-copy covariance identity the integrand in norm is bounded by $X$ times the norm of the difference of $f$ at the two spin angles. This difference is bounded by the integral of $|f'|$ along **either** arc between them.

Let $I$ be the shorter arc. Split the coefficient $X$ between the complementary arc and $I$ using, respectively,
$$
             Y=\min(X/2,a l^2/2),\quad X-Y,\qquad a=1/\sqrt8 .
$$
Thus the bound (S2) holds with
$$
 K_\eta(\theta,\phi)=\frac{\beta}{2}\,\mathbf E_\eta
       \big[Y\,\mathbf1_{\theta\notin I}+(X-Y)\,\mathbf1_{\theta\in I}\big].
$$
As in (S2), ties and endpoints may be ignored. Put
$$
 c=|\cos(\theta-\phi)|,\qquad s=|\sin(\theta-\phi)|,\qquad
 t=\max(a,s-a),\qquad A(S)=\mathbf1_{S\cdot v_\theta>0}.
$$
Pointwise we have
$$
 Y\,\mathbf1_{\theta\notin I}+(X-Y)\,\mathbf1_{\theta\in I}
      \le c(A(S)-A(S'))\Delta\cdot v_\theta+t\,l^2/2 .             \tag{G2}
$$
Indeed the product multiplying $c$ is always nonnegative. Off $I$ the bound follows from $Y\le a l^2/2$. On $I$ the spins are on opposite sides of the diameter through angle $\theta$, so that the product equals $|\Delta\cdot v_\theta|$. Also $\Delta$ is parallel to the tangent at the arc midpoint and the angle from there to $\theta$ is at most the half-length of $I$, whose sine is $l/2$. Hence
$$
                    X\le c|\Delta\cdot v_\theta|+s\,l^2/2 .
$$
If $Y=a l^2/2$ subtract this amount. Otherwise $X-Y=X/2\le a l^2/2$.

## 2. Integrating out a single site

With $\mathbb E_j$ denoting standard Gaussian expectation over $\eta$, differentiation of the Gibbs density followed by Gaussian integration by parts gives
$$
\begin{aligned}
 \frac{\beta}{2}\mathbb E_j\mathbf E_\eta
             [(A(S)-A(S'))\Delta\cdot v_\theta]
   &= H^{-1}\mathbb E_j[(\eta\cdot v_\theta)\langle A(S_j)\rangle]
    \le \frac{1}{H\sqrt{2\pi}},\\
 \frac{\beta}{2}\mathbb E_j\mathbf E_\eta l^2
   &= H^{-1}\mathbb E_j[\eta\cdot\langle S_j\rangle]
    \le \frac{\sqrt{\pi/2}}{H}.
\end{aligned}
$$
For the first line take the derivative of $\langle A(S_j)\rangle$ in direction $v_\theta$. For the second sum the coordinate derivatives of the corresponding spin means. All observables and these first derivatives are bounded at fixed $\beta,H$. The bounds use the mean positive part of a standard normal and the mean length of a standard two-dimensional Gaussian.

Consequently
$$
  \mathbb E_j K_\eta(\theta,\phi)
  \le w(\theta,\phi):=
       \frac1H\left(\frac c{\sqrt{2\pi}}+\frac{t}{2}\sqrt{\pi/2}\right),
 \qquad
  \int_0^{2\pi}w(\theta,\phi)\,d\theta=B/H .                       \tag{G3}
$$
Indeed on $[0,\pi/2]$ in the relative angle, $t$ switches from $a$ to $\sin(\theta-\phi)-a$ at $\pi/4$. The two constant terms integrate to zero together, leaving $1/\sqrt2$ on the quadrant. Using just the shorter arc would give $t=s$ with integral one on the quadrant.

## 3. From responses to correlations

The majorant (G3) is independent of every other field and all fixed exterior spins. Hence (S5) applies with this $w$ and terminal bound $B/H$. A self-avoiding torus path lifts uniquely from a fixed starting representative to a self-avoiding path in $\mathbb Z^d$, including for $L=3$. The terminal bound may also be taken as $\beta$ since the trace of the spin covariance is at most one. For any fixed $q$ strictly between $\mu_d B/H$ and one, the sum over paths therefore gives
$$
                 \mathbb E|C_V(i,j;\phi)|
              \le C \min(\beta,B/H)\,q^{\operatorname{dist}(i,j)} .    \tag{G4}
$$
Indeed $a_n(B/H)^n\le C' q^n$ and summation starts at the distance. Taking the two coordinate directions and dividing by $\beta$ controls the thermal covariance contribution uniformly.

On the full torus write $F_i=\langle S_i\rangle$. Its disorder average is zero by simultaneous rotation invariance. To resample $\eta_k$ independently as $\eta'_k$ interpolate via
$$
                  \eta_k(u)=\cos u\,\eta_k+\sin u\,\eta'_k,
                         \qquad 0\le u\le\pi/2.
$$
At each fixed $u$ the velocity and the interpolated field are independent standard Gaussian vectors, independent also of the other fields. The derivative of $F_i$ is $H$ times the response in the velocity direction multiplied by the speed. Thus (G4) for fixed directions and integration in $u$ give
$$
              \mathbb E|F_i-F_i^{(k)}|\le C' q^{\operatorname{dist}(i,k)}
$$
uniformly in $\beta$, as the speed has finite mean. The martingale difference argument of [the path proof](paths.md), §3, now bounds $|\mathbb E F_i\cdot F_j|$ by a constant times $q^{\operatorname{dist}(i,j)/4}$. The summability used there holds in any fixed $d$.

Finally the maximum of the negative Hamiltonian is Lipschitz in all field coordinates at fixed volume. Almost everywhere its coordinate derivatives exist simultaneously. Every maximizing spin configuration gives these derivatives, which at site $i$ form exactly $H S_i$. This proves almost sure uniqueness for Gaussian disorder. The finite-volume Gibbs measures then concentrate at the ground state as $\beta\to\infty$, and bounded convergence passes the result to zero temperature.
