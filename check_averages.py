"""Supplementary exact checks for averages.md, using Python's standard library."""
from fractions import Fraction as Q


def require(condition):
    if not condition:
        raise ArithmeticError("check failed")


def covers():
    cases = 0
    maximum = 0
    for side in range(7, 61):
        for length in range(1, (side-1)//6+1):
            for period in (side, side+1, side+length, 2*side):
                counts = [0]*period
                for start in range(0, side, length):
                    end = min(start+length, side)
                    def distance(i):
                        return min(min((i-j) % period, (j-i) % period)
                                   for j in range(start, end))
                    for i in range(period):
                        d = distance(i)
                        require(abs(d-distance((i+1) % period)) <= 1)
                        if d <= length:
                            counts[i] += 1
                require(min(counts[:side]) >= 1)
                maximum = max(maximum, max(counts))
                cases += 1
    print("Cyclic one-coordinate covers:", cases, "maximum overlap:", maximum)


def exponents():
    # Powers of the box side for the normalized second moment.
    periodic = Q(3, 5)
    boundary = Q(2, 5)
    for a in (periodic, boundary):
        require(-a/2 == -2*a + 3*a/2)
        require(4*a-3 <= -a)
    require(4*periodic-3 == -periodic)
    require(4*boundary-2 == -boundary)
    require(3-periodic == Q(12, 5))
    print("Second-moment gains:", periodic, boundary)
    print("RMS correlation gain:", periodic/2)


if __name__ == "__main__":
    covers()
    exponents()
