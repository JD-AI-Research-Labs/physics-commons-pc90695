# Arbitrary spatial tests and a Gaussian-field bound at all temperatures

This addresses the **Gaussian variant** in the “Beyond” part of [PC-90695](https://github.com/OpenRSI-Foundation/physics-commons/issues/5345) and a projected observable in the unit-field model. We use the rotation method of [Dario, Harel and Peled, §8](https://arxiv.org/abs/2101.01711). Their Theorem 4 gives, in particular, a bound of order $R^{-1/10}$ in three dimensions on the first absolute moment of a spatially averaged thermal mean with a supremum over boundary conditions. Here we use fixed periodic volumes, with arbitrary square-summable weights and a second moment **inside** the spin expectation. We give a second estimate for arbitrary boundary assignments at the end.

## 1. Statement

Use the periodic model in [the main proof](proof.md) with arbitrary fixed $\beta,H>0$. Consider either of the following field laws and observables.

* For independent standard Gaussian vectors $\eta_i$ in $\mathbb R^2$ and local fields $H\eta_i$, let $U_i=S_i$.
* For the original independent uniform unit directions $n_i$ and local fields $Hn_i$, put $P_i=I-n_i n_i^\top$ and let $U_i=P_i S_i$.

Let $B$ be a cube of side $R$, $N=R^3$, with $L\ge R$, including $B$ equal to the full torus. For arbitrary deterministic $v_i\in\mathbb R^2$ on $B$ such that $\sum |v_i|^2\le N$,
$$
            \mathbb E\left\langle
                     \left(\frac1N\sum_{i\in B} v_i\cdot U_i\right)^2
                        \right\rangle \le C_{\beta,H} R^{-3/5}.    \tag{A1}
$$
In particular for $C_{x i}=\mathbb E\langle U_x\cdot U_i\rangle$ and any $x$, inside or outside $B$,
$$
                  \left(\frac1N\sum_{i\in B}|C_{x i}|^2\right)^{1/2}
                        \le C_{\beta,H} R^{-3/10}.                 \tag{A2}
$$
Indeed use Cauchy–Schwarz against each component of $U_x$ and test (A1) with arbitrary scalar weights in that direction, then use Euclidean duality. This controls also the box average of the absolute values. A power-law lower bound as in (QLRO) for this correlation would require exponent at least $3/5$. To see this sum all the $C_{x i}$ over pairs in $B$, divide by $N^2$, and use (A1) in the two constant coordinate directions. With $R$ fixed take $\liminf$ in $L$, using translation invariance and nonnegative diagonal terms. The proposed lower bound gives at least a constant times $R^{-c}$ for $R\ge2$ if its exponent is $c$. Now let $R$ increase.

For example take $R=L$. For every grid frequency $k$, including zero, (A1) gives
$$
     \frac1{L^3}\mathbb E\left\langle
          \left|\sum_i e^{ik\cdot i}U_i\right|^2
                          \right\rangle \le C_{\beta,H}L^{12/5},
$$
using the real and imaginary parts and testing each component.

For the Gaussian variant these are statements about the **full spin correlation**. With the unit-field law they only concern the projection at each site. They imply neither a pointwise upper bound nor (A1) for the full spins under the unit-field law.

## 2. Response in a small field

Extend $v$ by zero and put $M=\sum_i v_i\cdot U_i$. Write $F_h$ for $\beta^{-1}$ times the log partition function with $\beta hM$ added in the exponent. The thermal expectation for this perturbation is $\langle\cdot\rangle_h$. Set
$$
      \ell=\lfloor R^{3/5}\rfloor,\qquad t=\ell^{-2}.
$$
It suffices to treat large $R$ with $6\ell<R$. Use periodic distance throughout. Condition on all disorder outside the sup-distance $\ell$ neighborhood of $B$ and denote expectation over the remaining disorder by $E$. We prove uniformly in the conditioning that
$$
             |E\langle M\rangle_h|\le C_H N\ell^{-1/2}
                                       \qquad(|h|\le t).          \tag{A3}
$$

Partition $B$ into boxes $A$ of side at most $\ell$ by consecutive intervals of length $\ell$ in each coordinate, allowing a shorter last interval. Let $A^+$ be the closed sup-distance $\ell$ neighborhood. These neighborhoods have bounded overlap, including when a coordinate wraps around the torus. In each coordinate the enlarged intervals have length at most $3\ell$, and all except potentially the last original interval in that coordinate have length $\ell$. Condition further on just the variables in $A$, keeping the previous exterior conditioning. Denote the resulting conditional expectation of $F_h$ by $P(\omega)$ for the local disorder $\omega$ in $A$. Then
$$
           |P(\omega)-P(-\omega)|
                \le C\left(\ell+t\sum_{i\in A^+}|v_i|\right).     \tag{A4}
$$
Indeed rotate both disorder and spins at $i$ by angles
$\pm\pi(1-\operatorname{dist}_\infty(i,A)/\ell)_+$.
The random field interaction is unchanged. Averaging the two rotated exponents after changing the spin variables, each bond term loses at most $C\beta/\ell^2$, by averaging the opposite relative rotations. Only $O(\ell^3)$ bonds are affected. The extra field costs at most $2\beta t\sum_{i\in A^+}|v_i|$ in either model. Convexity of log partition in the exponent now gives that the average of the two rotated free energies is at least the original one minus the right side of (A4). The disorder in the surrounding region remains independent with the same law, and the fields in $A$ have reversed sign. Taking the conditional expectation gives one side, and starting with $-\omega$ gives the other.

In the Gaussian case, by integration by parts,
$$
   H E\left\langle\sum_{i\in A}v_i\cdot U_i\right\rangle_h
       = E\left[F_h\sum_{i\in A}v_i\cdot\eta_i\right].              \tag{A5}
$$
The finite-volume log partition is smooth with bounded derivatives in the individual field variables. For unit directions write $n_i=(\cos\theta_i,\sin\theta_i)$, $\dot n_i=\partial_{\theta_i} n_i$. Using $\partial_{\theta_i}(v_i\cdot\dot n_i)=-v_i\cdot n_i$ and periodic integration by parts, the analogue of (A5) holds with $\eta_i$ replaced by $n_i$, up to an additive error at most $2t\sum_{i\in A}|v_i|^2$. Indeed $\partial_{\theta_i} F_h=H\dot n_i\cdot\langle S_i\rangle_h+O(2t|v_i|)$, with the error bounded in modulus by $2t|v_i|$ from differentiating $P_i$. Here $\dot n_i\dot n_i^\top=P_i$, which explains the projection.

The random multiplier of $F_h$ on the right of (A5) is an odd function of $\omega$, with second moment at most $V_A=\sum_{i\in A}|v_i|^2$ in either model. Replace $F_h$ there by $(P(\omega)-P(-\omega))/2$. Thus the right side is bounded in absolute value by
$$
                 C\left(\ell+t\sum_{i\in A^+}|v_i|\right)\sqrt{V_A}.
$$
There are at most $C N/\ell^3$ boxes. By Cauchy–Schwarz and bounded overlap, summing gives a bound
$C(N/\sqrt\ell+t\ell^{3/2}N)$, with at most $2tN$ extra in the unit-field case. This proves (A3).

## 3. Second moment

Let $D=F_t-F_0$. By (A3), $|ED|\le C_H t N/\sqrt\ell$. We also have $\operatorname{Var}_E D\le C_H N$. Indeed changing one of the $O(N)$ independent remaining disorder variables to an independent copy changes $D$ by at most $2H|\eta_i-\eta_i'|$ in the Gaussian case, and by at most $4H+2t|v_i|$ in the unit-field case. Sum the expected squares by the Efron–Stein inequality.

In the unperturbed thermal law at fixed disorder,
$$
        \langle e^{\beta t M}\rangle=e^{\beta D}.
$$
Consequently the upper tail of $M-D/t$ at $y\ge0$ is bounded by $e^{-\beta t y}$. Integrating, using $M_+\le D_+/t+(M-D/t)_+$ and then averaging over the disorder gives
$$
        N^{-2} E\langle M_+^2\rangle
                \le C_{\beta,H}\left(\ell^{-1}+\frac1{t^2 N}\right).
$$
Repeat with $-v$. The choice of $\ell$ makes both terms $O(R^{-3/5})$. Removing the exterior conditioning proves (A1).

## 4. A boundary-uniform variant

For a standalone cube of side $R$, let $\tau$ range over arbitrary exterior spin assignments, including also free and periodic boundary conditions as choices. Then for the same two choices of $U$, and the same weight normalization,
$$
        \mathbb E\sup_\tau\left\langle (M/N)^2\right\rangle^\tau
                              \le C_{\beta,H} R^{-2/5}.            \tag{A6}
$$
In particular $\mathbb E\sup_\tau|\langle M/N\rangle^\tau|\le C_{\beta,H}R^{-1/5}$. For the ordinary Gaussian magnetization at zero applied field the first-moment rate $R^{-1/5}$ is already suggested by the step size in [Dario, Harel and Peled, §8.3.2](https://arxiv.org/abs/2101.01711) before the uniform formulation of their theorem. Here we retain arbitrary deterministic tests and the thermal second moment.

To see (A6), work on the periodic reference cube at $\ell=\lfloor R^{2/5}\rfloor$, $t=\ell^{-2}$. The response estimate and the variance calculation still apply with this choice since $6\ell<R$ for large $R$. For each realization and either sign of the test,
$$
          F_t^\tau-F_0^\tau \le F_t^{\rm per}-F_0^{\rm per}+C R^2.
$$
Only $O(R^2)$ bounded bonds change. The upper tail argument in §3 therefore applies simultaneously to all $\tau$ with $D$ replaced by $D^{\rm per}+CR^2$, and the analogous negative test controls the other tail. The supremum is measurable by continuity in the finite set of boundary spins and compactness of their assignment space. This gives
$$
         \mathbb E\sup_\tau\left\langle (M/N)^2\right\rangle^\tau
            \le C_{\beta,H}\left(\ell^{-1}+\frac1{t^2N}
                                      +\frac1{t^2R^2}\right),
$$
proving (A6).
