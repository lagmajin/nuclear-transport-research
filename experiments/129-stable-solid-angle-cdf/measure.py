"""Audit marginal solid-angle inversion using corner and triangle areas."""
import csv
import importlib.util
from decimal import Decimal, localcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "precision128", HERE.parent / "128-solid-angle-precision" / "measure.py")
geometry = importlib.util.module_from_spec(spec)
spec.loader.exec_module(geometry)


def invert(rect, p, omega):
    x0,x1,y0,y1,h = rect
    total = omega(rect)
    if total <= 0:
        return None
    lo,hi = x0,x1
    for _ in range(64):
        mid = (lo+hi)/2
        if mid == lo or mid == hi:
            break
        if omega((x0,mid,y0,y1,h)) < p*total:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def main():
    import math
    out = HERE / "results" / "exp129.csv"
    out.parent.mkdir(exist_ok=True)
    triangle = lambda r: geometry.triangles(r, math.sqrt, math.atan2)
    with localcontext() as ctx, out.open("w", newline="", encoding="utf-8") as f:
        ctx.prec = 70
        w = csv.writer(f)
        w.writerow(["offset","width","p","method","x","cdf_error","status"])
        for offset in (0., 1., 100., 1e5, 1e7):
            for width in (1., 1e-2, 1e-4, 1e-6):
                r = (offset,offset+width,0.7*offset,0.7*offset+width,2.)
                exact = tuple(Decimal.from_float(v) for v in r)
                total = geometry.decimal_corner(exact)
                for p in (0.01,0.1,0.5,0.9,0.99):
                    for name,fn in (("corner",geometry.naive),("triangle",triangle)):
                        x = invert(r,p,fn)
                        if x is None:
                            w.writerow([offset,width,p,name,"","","nonpositive_total"])
                            continue
                        partial = geometry.decimal_corner(
                            (exact[0],Decimal.from_float(x),*exact[2:]))
                        error = partial/total-Decimal.from_float(p)
                        w.writerow([offset,width,p,name,repr(x),str(error),"ok"])
        print("Wrote", out)


if __name__ == "__main__":
    main()
