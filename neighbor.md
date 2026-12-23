# Using the already fixed neighbor in the path estimate

For the uniform unit directions of [PC-90695](https://github.com/OpenRSI-Foundation/physics-commons/issues/5345) the exponential estimate in [the main proof](proof.md) holds at **every $H\ge 13/2$ for all sufficiently large $\beta$**, uniformly over those temperatures at fixed $H$. It holds also for the averaged ground-state correlation. We sharpen [the self-avoiding path argument](paths.md) by retaining one geometric constraint from the preceding vertex.

## 1. The transfer coefficient after one deletion

Use the notation of (S2)–(S5). After the first step, every derivative at a new vertex has direction $v_\phi$ with a neighbor already fixed to $n_\phi$. This follows directly by differentiating the bond to the deleted vertex. Set $H_0=13/2$. Fix a sufficiently small $\epsilon>0$ and put
$$
 K(s)=\arcsin\!\left(\frac{5+\epsilon+\sin(\min(s,\pi/2))}{H_0}\right)
 \quad(s\ge0),\qquad \alpha=K(\pi/2).
$$
A spin angle $u$ at the new vertex is called good if
$$
 |u-a|_{\rm circ}\le K(\operatorname{dist}(u-\phi,\pi\mathbb Z)).
$$
The exceptional probability is bounded by $C e^{-c\beta}$ for fixed $H\ge H_0$, uniformly in the remaining spins and directions. Indeed the conditional field is $W=Hn_a+n_\phi+z$ with $|z|\le5$. Its direction $u_0$ is in the open forward half-circle about $a$, at distance at most $\arcsin(6/H)$. Its perpendicular equation gives
$$
             H|\sin(u_0-a)|\le 5+|\sin(u_0-\phi)|.
$$
Thus the displayed good condition has strict slack at $u_0$, uniform by compactness, and holds on an angular neighborhood of fixed size. Use $|W|\ge H-6>0$ and the conditional density proportional to $\exp(\beta W\cdot S)$ as in §1 of the path argument.

On a good pair whose short arc crosses $\theta$, let $b$ be its midpoint angle and $h$ its half-length. Use
$$
    r=\operatorname{dist}(\theta-\phi,\pi\mathbb Z),\qquad
    s=\operatorname{dist}(b-\phi,\pi\mathbb Z),\qquad
    x=|b-a|_{\rm circ}.
$$
The farther endpoint from $a$ is at distance $x+h\le\alpha<\pi/2$. Its distance to $\phi$ modulo $\pi$ is at most $s+h$. Since $h\ge |s-r|$ we have
$$
          x\le K(s+h)-h\le K(s+|s-r|)-|s-r| .                    \tag{N1}
$$
In fact $0\le K'<1/2$ on the increasing part. For $z\in[0,1]$ one has $4(1-z^2)+(5+\epsilon+z)^2<H_0^2$ since the left side increases up to $(6+\epsilon)^2$.

Let $r_*=\arcsin((5+\epsilon)/(H_0-1))$, the unique point with $K(r_*)=r_*$. We may replace $g$ in (S3) at these subsequent vertices by
$$
 g_1(r)=
 \begin{cases}
 \cos r/\cos K(r)&0\le r\le r_*,\\
 \cos(r-K(r))&r_*<r\le\pi/2.
 \end{cases}                                                       \tag{N2}
$$
Indeed, the projection ratio in §1 of [paths.md](paths.md) equals $\cos s/\cos x$. If $s\ge r$, the upper bound in (N1) is nonincreasing as $s$ increases and is at most $K(r)$. Thus the ratio is at most $\cos r/\cos K(r)$, which for $r>K(r)$ is bounded by $\cos(r-K(r))$. If $s\le r$, we have $0\le x\le K(r)-r+s$. The quotient $\cos s/\cos(K(r)-r+s)$ increases in $s$ when $K(r)\ge r$ and decreases otherwise by the logarithmic derivative. In the first case use $s=r$, and in the second use $s=r-K(r)$, the least possible $s$ allowed by the inequality. This proves (N2). The half-circle identity and both exceptional-pair estimates in (S3) are unchanged, since all good spins remain within $\alpha$ of $a$.

## 2. Integrating the coefficient and counting paths

The mean $A_1$ of $g_1$ in $\theta$ is bounded above by
$$
 A_1\le \frac2\pi
        \left[H_0(r_*-K(0))+\alpha-r_*+\cos\alpha\right].           \tag{N3}
$$
The first integral uses $H_0 K'(r)=\cos r/\cos K(r)$. On $[r_*,\alpha]$ use one, and on $[\alpha,\pi/2]$ use $\cos(r-\alpha)$.

At $\epsilon=0$ we have $r_*<1.142$, $K(0)>0.877$, $\alpha<1.177$, $\cos\alpha=5/13$. The sine series through degree 9 for upper bounds and 11 for lower bounds on $[0,1.2]$ gives the three angle comparisons. Rearrange the expression in brackets as $(H_0-1)r_*-H_0 K(0)+\alpha+\cos\alpha$. Using $\pi>3.14$ gives
$$
                \frac{4.756}{H_0}\,A_1 < 1 .
$$
The inequality is strict also for sufficiently small positive $\epsilon$ by continuity.

For the first vertex use (S2)–(S4) with the original $g$ and this $\alpha$. Only the lower constraint $\arcsin(6/H)<\alpha<\pi/2$ is needed for a bounded first factor. At all subsequent vertices use (N2). By the same integration as in (S4) the factor is bounded by $A_1/H+O(\beta e^{-c\beta})$. For all sufficiently large $\beta$ this is at most some fixed $c_1<1/4.756$.

A path on the torus lifts uniquely from a chosen origin to a self-avoiding walk on the cubic lattice. Indeed for $L\ge3$ each directed step determines its lift, and any repeated vertex of the lift would repeat modulo $L$. The number of such lattice walks of length $n$ from a fixed vertex is at most $C(4.756)^n$ by [Alm's upper bound on the simple cubic connective constant](https://doi.org/10.1017/S0963548300000547). This is the only external numerical estimate needed here. Consequently the sum in (S5) over paths of length at least the graph distance has a geometric bound with ratio $4.756c_1<1$. This gives (S6). The full correlation and the zero-temperature conclusion follow from §3 of [paths.md](paths.md).
