"""Exact scalar certificates and supplementary checks for the XY proof."""
from fractions import Fraction as Q
from math import cos, exp, factorial, fsum, pi, sin


def require(condition):
    if not condition:
        raise ArithmeticError("check failed")


def m_bounds(k):
    # All numbers here are exact rational numbers. The geometric tails
    # start at j=11, using the ratio from j=11 to j=12.
    u = k*k/4
    num = den = 0
    for j in range(11):
        term = u**j/factorial(j)**2
        den += term
        num += term/(j+1)
    first = u**11/factorial(11)**2
    require(0 < u < 144)
    n_upper = num + (first/12)/(1-u/156)
    d_upper = den + first/(1-u/144)
    return k*num/(2*d_upper), k*n_upper/(2*den)


def regions():
    b = Q(338, 1000)
    require((6*b)**2 < 4+b*b)
    rows = (
        (0, 6, b, Q(7, 8), Q(75, 64)),
        (6, 7, b, Q(8, 9), Q(110, 81)),
        (0, Q(1, 2), Q(342, 1000), Q(37, 50), Q(1131, 500)),
    )
    for low, high, beta, nu, moment in rows:
        k = beta*(high+6)
        _, upper = m_bounds(k)
        require(upper < nu)
        require(moment == 5*(1-nu**2) + max(0, low-1-5*nu)**2)
        q = 3*beta*(1-beta**2*moment/(8+6*beta**2*(moment+1)))
        require(0 < q < 1)
        print("H from", low, "to", high, "beta up to", beta, "q1 at most", q)

    require(Q(2*(2*17+1), 17**2) < Q(1, 4))
    require((1+Q(1, 20))/8 == Q(21, 160) < Q(5, 37))
    k = Q(43, 8)
    lo, hi = m_bounds(k)
    require(6*lo > k)
    require(36*lo*(1-hi**2) > k)
    print("beta=1, H=91/8: q2<1, both deterministic one-step tests exceed 1")


def scalar_identities():
    count = 0
    for p in range(2, 14):
        for j in range(1, 11):
            r = Q(j, 11*p)
            m2 = 1-(p-1)*r-p*r*r
            mp = p*r*r
            slope = ((3-p)*r-2*m2-2*mp)*p+(p-1)
            require(slope == (p+1)*(p*r-1) < 0)
            require(mp/r + (2*mp/r-1+m2)/r == p+1)
            # Critical point identity from T5, clearing the denominator.
            k = Q(j, 3)
            m = Q(j, 13)
            for x in (Q(-3, 5), Q(1, 4), Q(2, 3)):
                polynomial = (p-1)*x-k*(1-x*x)
                derivative = 1-m*m-(p-1)*m/k
                require((2*k*x+p-1)*(x-m)-polynomial
                        == k*((x-m)**2+derivative))
                count += 1
    print("Exact scalar identity samples:", count)


def flux_check(p, k):
    # Independent quadrature for the flux field. This is a numerical
    # consistency check, not an interval proof of T1.
    n = 8192
    step = pi/n
    x = [cos(j*step) for j in range(n+1)]
    y = [sin(j*step) for j in range(n+1)]
    w = [exp(k*t) for t in x]
    mass = [a*b**(p-2) for a, b in zip(w, y)]
    mass[0] /= 2
    mass[-1] /= 2
    m = fsum(a*b for a, b in zip(mass, x))/fsum(mass)
    flux = [(p-1)*a*(b-m)*step for a, b in zip(mass, x)]
    accum = [0.0]*(n+1)
    # Integrate from the nearest endpoint to avoid cancellation.
    for seq, sign in ((range(n//2+1), 1), (range(n, n//2, -1), -1)):
        total = 0.0
        for j in seq:
            accum[j] = sign*(total+flux[j]/2)
            total += flux[j]
    norm = radial = average = second = 0.0
    for j in range(1, n):
        if y[j] < 0.005:
            continue
        alpha = accum[j]/(w[j]*y[j]**(p-1))
        b = (m-x[j]+x[j]*alpha)/y[j]**2
        density = w[j]*y[j]**p
        norm += density
        radial += density*(alpha**2+(p-1)/(p+1)*y[j]**2*b**2)
        average += density*alpha
        second += density*(alpha+(p+k*x[j])*alpha**2)
    require(0 < radial < norm)
    if p == 2 and k == 1:
        require(abs(radial/norm*m - 0.31723) < 1e-5)
        require(abs(m - 0.44639) < 1e-5)
    require(abs(average/norm-k*(1-m*m-(p-1)*m/k)/m) < 2e-5)
    require(abs(((p+1)*radial-second)/norm) < 2e-5)


if __name__ == "__main__":
    regions()
    scalar_identities()
    for dim in (2, 3, 5):
        for strength in (0.25, 1, 3, 6):
            flux_check(dim, strength)
    print("Numerical flux checks: 12 passed")
