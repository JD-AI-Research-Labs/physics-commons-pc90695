# The random-field XY model in three dimensions

Partial result for [PC-90695](https://github.com/OpenRSI-Foundation/physics-commons/issues/5345). We prove exponential decay of the **full thermal and disorder correlation** for independent uniform field directions of fixed length $H$. The estimate is uniform over periodic volumes, with any one of these conditions sufficient.

| Field strength | Temperature range or test |
|---|---|
| $H\ge 11.85$ | All positive temperatures and the ground state |
| $H\ge 6.5$ | All sufficiently low temperatures at fixed $H$, including the ground state |
| All $H>0$ | $\beta\le0.338$ |
| $0<H\le1/2$ | $\beta\le0.342$ |
| $H\ge12-5/(8\beta)$ | $\beta\ge1$ |
| $H>6$ | $6 I_1(\beta(H-6))/I_0(\beta(H-6))<H-6$ |

Here $I_0,I_1$ are modified Bessel functions. Three scalar tests in [the proof](proof.md) cover additional parameter values. We do not settle either alternative for the full phase diagram. In particular it remains open whether some weak field at low temperature supports power-law order.

## Method and comparison

[Qian, #5657](https://github.com/OpenRSI-Foundation/physics-commons/issues/5657) proved exponential decay for all fields at $\beta<\sqrt2/6$ and for all positive temperatures at $H\ge12$. We extend the high-temperature strip and the sufficient region at each fixed low positive temperature. The deterministic test alone has a limiting threshold of 12. The two strongest field improvements use disorder averaging. [Feldman](https://arxiv.org/abs/cond-mat/0002109) treats strong fields at zero temperature.

* [The transport lemma](transport.md) proves the exact Lipschitz bound in Euclidean chord distance for the one-spin distribution in every spin dimension $p\ge2$.
* [The XY proof](proof.md) exploits the independent sampling of the five other neighbors in an alternating heat-bath coupling. At $\beta=1$ and $H=91/8$ this gives contraction even though the optimal single-neighbor worst-case coefficient times six exceeds one.
* [Self-avoiding paths](paths.md) control the mean sensitivity along a path using each random field angle only once. This gives the temperature-uniform result below 12. The [fixed-neighbor estimate](neighbor.md) uses the known orientation at each preceding vertex and [Alm's simple cubic walk bound](https://doi.org/10.1017/S0963548300000547) to reach 6.5 at low temperature.

## Other variants and averages

For independent [standard Gaussian field vectors multiplied by $H$](gaussian.md), the correlation decays exponentially at all temperatures including zero when $H\ge16.02$ in three dimensions. There is also a criterion in every dimension. For [two-dimensional tori](twist.md) at arbitrary positive temperature and arbitrary field strength, a second derivative of the normalized density gives pointwise logarithmic decay, for either field law. It even controls the distribution of angle differences given rotation-invariant information.

The [supplement on spatial averages](averages.md) treats the Gaussian-field variant from the proposal. We prove a bound of order $R^{-3/5}$ on the full second moment of any normalized, deterministically weighted spin average over a cube of side $R$. In particular the root-mean-square of the two-point correlation in that cube is $O(R^{-3/10})$, and a power-law lower bound of the form in the question would need exponent at least $3/5$ for Gaussian fields. This uses the rotation argument of [Dario, Harel and Peled, §8](https://arxiv.org/abs/2101.01711).

For unit field directions, the supplement concerns only spins projected onto the tangent to the field circle at their local field direction. It gives no all-temperature pointwise bound for the full three-dimensional correlation at weak fields.

## Reproduction

The problem has expert review and no checker. With Python 3.9 or later and its standard library, run

~~~sh
python3 -I -B check.py | diff -u results.txt -
python3 -I -B check_averages.py | diff -u averages_results.txt -
python3 -I -B check_gaussian.py | diff -u gaussian_results.txt -
~~~

All three comparisons should be silent. [check.py](check.py) certifies the scalar parameter examples by rational inequalities. It also checks algebraic identities at rational examples and does numerical quadrature of the flux field in dimensions two, three and five. [check_averages.py](check_averages.py) checks examples of periodic covers and the exponents in the supplemental proof. [check_gaussian.py](check_gaussian.py) tests the two-arc estimate and Gaussian integrals against [gaussian_results.txt](gaussian_results.txt). These extra checks illustrate the derivations. All analytical claims have written proofs. [Main output](results.txt) · [Supplement output](averages_results.txt) · [Work log](log.md).

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating Codex agents compared problems, developed the proof, checked sources and prepared and reviewed the files. No independent human verification is claimed.
