"""Audit binary64 conditional solid-angle inversion against Decimal."""
import csv
import math
from decimal import Decimal, localcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
D = Decimal.from_float


def increment(a, y, dy):
    """v(y+dy)-v(y), retaining dy when the absolute coordinates are close."""
    z = y + dy
    s0, s1 = math.sqrt(a + y*y), math.sqrt(a + z*z)
    if y*z > 0:
        return a*dy*(2*y+dy)/((z*s0+y*s1)*s0*s1)
    return z/s1-y/s0


def local_invert(a, y0, width, u):
    target = u*increment(a, y0, width)
    lo, hi, t = 0.0, 1.0, u
    fallback = 0
    for iteration in range(64):
        v = increment(a, y0, t*width)
        f = v-target
        if abs(f) <= 2e-15*abs(increment(a, y0, width)):
            return t, iteration+1, fallback
        if f < 0:
            lo = t
        else:
            hi = t
        z = y0+t*width
        slope = width*a/(a+z*z)**1.5
        candidate = t-f/slope if slope > 0 else math.nan
        if not lo < candidate < hi:
            candidate = (lo+hi)/2
            fallback += 1
        if candidate == t:
            break
        t = candidate
    return t, iteration+1, fallback


def naive(a, y0, y1, u):
    v0 = y0/math.sqrt(a+y0*y0)
    v1 = y1/math.sqrt(a+y1*y1)
    v = v0+u*(v1-v0)
    if abs(v) >= 1:
        return math.nan
    return math.sqrt(a)*v/math.sqrt(1-v*v)


def main():
    out = HERE/"results"/"exp130.csv"
    out.parent.mkdir(exist_ok=True)
    with localcontext() as ctx, out.open("w", newline="", encoding="utf-8") as f:
        ctx.prec = 90
        w = csv.writer(f)
        w.writerow(["x","y0","requested_width","actual_width","u","method","y",
                    "local_t","cdf_error","local_cdf_error","nearest_coordinate_error",
                    "iterations","fallbacks","status"])
        summaries = {}
        cases = [(x,y,width) for x in (0.,3.,100.,1e5,1e7)
                 for y in (0.,1.,-1.,100.,1e5,1e7)
                 for width in (2.,1e-2,1e-6)]
        cases.append((0.,1e16,1.))
        for x,y0,requested in cases:
            y1 = y0+requested
            width = y1-y0
            if width <= 0:
                w.writerow([x,y0,requested,width,"","","","","","","","","","collapsed"])
                continue
            a = 4.0+x*x
            da, dy0, dy1 = D(4.0)+D(x)*D(x), D(y0), D(y1)
            def v(y):
                return y/(da+y*y).sqrt()
            v0, v1 = v(dy0), v(dy1)
            dv = v1-v0
            def cdf(y):
                return (v(y)-v0)/dv
            for u in (1e-6,0.01,0.1,0.5,0.9,0.99,1-1e-6):
                du = D(u)
                target = v0+du*dv
                exact_y = da.sqrt()*target/(1-target*target).sqrt()
                nearest = float(exact_y)
                neighbors = (nearest, math.nextafter(nearest,-math.inf),
                             math.nextafter(nearest,math.inf))
                floor = min(abs(cdf(D(y))-du) for y in neighbors)
                t, iterations, fallbacks = local_invert(a,y0,width,u)
                local_y = dy0+D(t)*(dy1-dy0)
                for method,y,lt,its,fb in (
                    ("naive",naive(a,y0,y1,u),math.nan,0,0),
                    ("local",y0+t*width,t,iterations,fallbacks)):
                    key = summaries.setdefault(method,{"n":0,"invalid":0,"max":Decimal(0),
                        "localmax":Decimal(0),"floor":Decimal(0),"iterations":0,"fallbacks":0})
                    key["n"] += 1
                    key["iterations"] += its
                    key["fallbacks"] += fb
                    if not math.isfinite(y) or not y0 <= y <= y1:
                        key["invalid"] += 1
                        w.writerow([x,y0,requested,width,u,method,y,lt,"","",str(floor),its,fb,"invalid"])
                        continue
                    error = cdf(D(y))-du
                    local_error = cdf(local_y)-du if method=="local" else None
                    key["max"] = max(key["max"],abs(error))
                    key["floor"] = max(key["floor"],floor)
                    if local_error is not None:
                        key["localmax"] = max(key["localmax"],abs(local_error))
                    w.writerow([x,y0,requested,width,u,method,y,lt,str(error),
                                str(local_error) if local_error is not None else "",
                                str(floor),its,fb,"ok"])
        for method,s in summaries.items():
            print(method, "quantiles",s["n"],"invalid",s["invalid"],
                  "max_coordinate_cdf_error",f'{s["max"]:.4E}',
                  "max_local_cdf_error",f'{s["localmax"]:.4E}',
                  "max_best_coordinate_floor",f'{s["floor"]:.4E}',
                  "mean_iterations",s["iterations"]/s["n"],
                  "fallbacks",s["fallbacks"])
        print("One collapsed binary64 interval recorded. Wrote", out)


if __name__ == "__main__":
    main()
