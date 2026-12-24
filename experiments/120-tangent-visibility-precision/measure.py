"""Measure cancellation for a disk nearly covering a square."""
import csv
import math
from decimal import Decimal, localcontext
from pathlib import Path


def simpson(f, n=128):
    return (f(0) + f(1) + sum((4 if i % 2 else 2) * f(i / n)
                               for i in range(1, n))) / (3 * n)


def exact_area(radius):
    # Decimal arithmetic, including the quadrature nodes.
    r = Decimal.from_float(radius)
    delta = 2 - r * r
    w = delta / (1 + (1 - delta).sqrt())
    n = 128
    def f(i):
        z = w * Decimal(i) / n
        numerator = delta - 2*z + z*z
        return numerator / (1 + (1 - numerator).sqrt())
    return 4*w*(f(0)+f(n)+sum((4 if i % 2 else 2)*f(i)
                              for i in range(1,n)))/(3*n)


def stable_delta(r):
    # Dekker split: retain the low part of the rounded product r*r.
    c = 134217729.0*r
    hi = c-(c-r)
    lo = r-hi
    p = r*r
    error = ((hi*hi-p)+2*hi*lo)+lo*lo
    return (2-p)-error


def areas(r):
    x0 = math.sqrt(r*r-1)
    naive = 4*((1-x0)-r*r/2*(math.asin(1/r)-math.asin(x0/r)))
    def mapped(t):
        z = (1-x0)*t
        return max(0.0, 1-math.sqrt(max(0.0,r*r-(1-z)**2)))
    endpoint = 4*(1-x0)*simpson(mapped)
    delta = stable_delta(r)
    w = delta/(1+math.sqrt(1-delta))
    def stable(t):
        z = w*t
        num = delta-2*z+z*z
        return num/(1+math.sqrt(1-num))
    return naive, endpoint, 4*w*simpson(stable)


def main():
    out = Path(__file__).parent / "results" / "exp120.csv"
    with localcontext() as ctx, out.open("w", newline="", encoding="utf-8") as f:
        ctx.prec = 70
        writer = csv.writer(f)
        writer.writerow(["k","radius","reference","naive","endpoint","stable",
                         "naive_rel_error","endpoint_rel_error","stable_rel_error"])
        for k in range(1, 17):
            r = math.sqrt(2)-10**(-k)
            ref = exact_area(r)
            values = areas(r)
            errors = [(Decimal.from_float(v)-ref)/ref for v in values]
            writer.writerow([k, repr(r), str(ref), *map(repr, values), *map(str, errors)])
            print(k, "area", f"{ref:.5E}", "relative errors",
                  *(f"{e:.3E}" for e in errors))


if __name__ == "__main__":
    main()
