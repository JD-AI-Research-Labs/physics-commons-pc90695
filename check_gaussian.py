"""Numerical spot checks of the Gaussian path estimate, not used as proof."""

from math import cos, exp, fsum, pi, sin, sqrt


A = 1 / sqrt(8)


def check_arc_split():
    # By rotation take the point of integration theta to be zero.
    grid = 50
    spins = [(cos(2*pi*(k+.5)/grid), sin(2*pi*(k+.5)/grid))
             for k in range(grid)]
    count = 0
    for i, (x, y) in enumerate(spins):
        for j in range(i):
            if 2*(i-j) == grid:
                continue
            u, v = spins[j]
            dx, dy = x-u, y-v
            square = dx*dx + dy*dy
            on_arc = 2*(i-j) > grid
            for k in range(96):
                phi = 2*pi*k/96
                weight = abs(-sin(phi)*dx + cos(phi)*dy)
                other = min(.5*weight, .5*A*square)
                lhs = weight-other if on_arc else other
                rhs = (abs(cos(phi))*((y > 0) - (v > 0))*dy
                       + .5*max(A, abs(sin(phi))-A)*square)
                assert lhs <= rhs + 1e-14
                count += 1
    print("G2 spin pairs and directions:", count)


def check_integration_by_parts():
    # Arbitrary nonsymmetric one-site base law. Compare the two integrals
    # directly using covariance and Gaussian score, respectively.
    spin = [(cos(t), sin(t), w) for t, w in
            [(.19, .27), (1.7, .07), (3.3, .18), (4.1, .41), (5.7, .07)]]
    beta_h = 1.35
    mesh = [(.05*(j+.5), .05*exp(-(.05*(j+.5))**2/2)/sqrt(2*pi))
            for j in range(-160, 160)]
    sums = [0.]*4
    for x, px in mesh:
        for y, py in mesh:
            weights = [w*exp(beta_h*(x*u + y*v)) for u, v, w in spin]
            total = sum(weights)
            mx = my = ma = mav = 0.
            for (u, v, _), w in zip(spin, weights):
                mx += u*w/total
                my += v*w/total
                if v > 0:
                    ma += w/total
                    mav += v*w/total
            vals = (beta_h*(mav-ma*my), y*ma,
                    beta_h*(1-mx*mx-my*my), x*mx+y*my)
            for k, z in enumerate(vals):
                sums[k] += px*py*z
    assert abs(sums[0]-sums[1]) < 1e-11
    assert abs(sums[2]-sums[3]) < 1e-11
    assert 0 < sums[0] < 1/sqrt(2*pi) and 0 < sums[2] < sqrt(pi/2)
    print("Half-circle and trace integrals:", *(f"{v:.8f}" for v in sums))


def check_kernel():
    n = 1 << 16
    angles = ((j+.5)*2*pi/n for j in range(n))
    numerical = (2*pi/n)*fsum(abs(cos(r))/sqrt(2*pi)
                              + max(A, abs(sin(r))-A)*sqrt(pi/2)/2
                              for r in angles)
    bound = 2*sqrt(2/pi)+sqrt(pi)
    assert abs(numerical-bound) < 2e-9
    assert 5*bound < 16.85
    print(f"B = {bound:.9f}, 5B = {5*bound:.9f}")


if __name__ == "__main__":
    check_arc_split()
    check_integration_by_parts()
    check_kernel()
