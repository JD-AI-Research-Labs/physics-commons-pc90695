# Pointwise decorrelation in two dimensions

This addresses the two-dimensional variant raised in [PC-90695](https://github.com/OpenRSI-Foundation/physics-commons/issues/5345). Use the same nearest-neighbor interaction and any $\beta>0$ on a periodic square lattice. Write $S_x=(\cos\theta_x,\sin\theta_x)$. The local fields can have **any** joint distribution invariant under independent sitewise rotations. This covers both the uniform unit directions with strength $H$ and the isotropic Gaussian variant. Even correlated field magnitudes are allowed. The Gibbs measure is normalized for each realization before averaging.

With $r$ the periodic sup distance between $x,y$ and $k$ a nonzero integer, we prove for $r\ge2$
$$
 \left|\mathbb E\langle e^{ik(\theta_x-\theta_y)}\rangle\right|
   \le \frac{\beta}{k^2 \displaystyle\sum_{j=0}^{\lfloor r/2\rfloor-1}(8j+4)^{-1}}
   \le \frac{8\beta}{k^2\log(1+\lfloor r/2\rfloor)}.                 \tag{D1}
$$
In particular this gives a pointwise logarithmic upper bound on the full correlation, uniformly in the field strength and the volume. It does not distinguish algebraic order from short-range order. This elementary rotation estimate can also be used for bounded charged observables, as below.

## A second derivative for the normalized measure

Consider any finite graph with the same interactions and free or periodic boundaries, and a real profile $a$ on its vertices. Write $A=\beta\sum_{ij\in E}(a_i-a_j)^2$. Hold the fields fixed and replace the bond part of the exponent by
$$
          B_t=\beta\sum_{ij\in E}
                   \cos(\theta_i-\theta_j+t(a_i-a_j)).
$$
Let $Z_t$ and $\rho_t$ denote the resulting partition function and density, $u_t=\log Z_t$ and $X_t=B_t'$. A change of angular variables rotates the local fields. Thus $Z_t$ has the same disorder law for every $t$. In particular $\mathbb E u_t''=0$. Even without moments of field magnitudes this follows by applying invariance to bounded truncations of $u_t$ and taking differences from $t=0$. The differences are uniformly bounded by $2\beta |E|$ and both derivatives are bounded by graph-dependent constants from the bond terms.

Differentiating the normalized density twice gives
$$
  \rho_t''=\rho_t\left((X_t-u_t')^2+B_t''+A\right)
                    -\rho_t\left(u_t''+A\right).
$$
Both terms on the right before subtraction are nonnegative, since $B_t''\ge-A$ and $u_t''=\langle B_t''\rangle_t+\operatorname{Var}_t X_t$. Each integrates over spins to $u_t''+A$. The expected value of this integral is exactly $A$, so for every fixed field-independent spin observable $g$ of modulus at most one,
$$
            \left|\frac{d^2}{dt^2}\mathbb E\langle g\rangle_t\right|
                          \le 2A .
$$
If $g(\theta+t a)=e^{i\lambda t}g(\theta)$ then $\mathbb E\langle g\rangle_t=e^{-i\lambda t}\mathbb E\langle g\rangle_0$ by the same change of variables. Consequently $\lambda^2|\mathbb E\langle g\rangle_0|\le2A$. For two sites and $a_x-a_y=1$ this gives a bound by $2\beta/k^2$ times the minimum Dirichlet energy of such a profile, the effective conductance with unit edge conductances.

## An explicit test profile

Take $b=\lfloor r/2\rfloor$ and let $D=\sum_{j=0}^{b-1}1/(8j+4)$. On the square shells about $x$ take values decreasing from $1/2$ at the center to zero at radius $b$, with drops $1/(2D(8j+4))$ from radius $j$ to radius $j+1$. Use the negative of that profile about $y$, and zero elsewhere. The supports have no connecting edge because their radii are $b-1$. There are $8j+4$ outgoing edges from the square of radius $j$ on each side, since $b$ is at most one quarter of the torus side. Hence the total energy is $2D/(4D^2)=1/(2D)$. With $\lambda=k$ this proves the first inequality in (D1). The second follows from $D\ge \sum_{j=1}^b (8j)^{-1}\ge \log(1+b)/8$.

The law of the angular difference after both averages even has a density relative to uniform probability on the circle which differs from one in sup norm by at most $\pi^2\beta/(3D)$. Indeed (D1) makes its Fourier series absolutely convergent, and the sum of $1/k^2$ over all nonzero integers is $\pi^2/3$. Uniqueness of Fourier coefficients identifies the law.

## Conditioning on rotation invariants

In fact let $\mathcal I$ be the information in any collection of Borel functions of the spins and fields invariant under simultaneous rotations of each spin and its local field by $t a_i$ for every $t$. This includes all field lengths, each spin relative to its local field when the latter is nonzero, and relative spin angles on any single level set of $a$. The functions need only be measurable. Take the profile just constructed and multiply the $k$th angular observable by an arbitrary $\mathcal I$-measurable factor of modulus at most one. The second derivative argument still holds since the multiplier is fixed during differentiation of the density and invariant under the change of variables. This can first be done for functions of finitely many invariants and then extended by bounded approximation.

Duality therefore bounds the expected absolute value of each conditional Fourier coefficient by $\beta/(D k^2)$. The expected sum of the absolute values over $k\ne0$ is at most $\pi^2\beta/(3D)$. In particular the sum is finite almost surely. By Fourier inversion the conditional angular law has a continuous density relative to uniform probability almost surely, and the expected sup norm of its difference from one is at most $\pi^2\beta/(3D)$. This is an averaged statement about conditioning and gives no uniform rate for every realized environment.
