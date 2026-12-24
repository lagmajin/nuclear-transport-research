"""Compare corner subtraction and spherical triangle solid angles."""
import csv
import math
from decimal import Decimal, localcontext
from pathlib import Path


def atan_positive(x):
    scale = 1
    while x > Decimal("0.05"):
        x = x / (1 + (1 + x*x).sqrt())
        scale *= 2
    term, total, k = x, x, 1
    while True:
        term *= -x*x
        new = total + term/(2*k+1)
        if new == total:
            return scale*total
        total, k = new, k+1


def triangles(rect, sqrt, atan2):
    x0,x1,y0,y1,h = rect
    a,b,c,d = ((x0,y0,h),(x1,y0,h),(x1,y1,h),(x0,y1,h))
    def dot(u,v):
        return sum(x*y for x,y in zip(u,v))
    def tri(u,v,w):
        nu,nv,nw = (sqrt(dot(p,p)) for p in (u,v,w))
        den = nu*nv*nw + dot(u,v)*nw + dot(v,w)*nu + dot(w,u)*nv
        # Both triangles have the same determinant, evaluated in local widths.
        det = h*(x1-x0)*(y1-y0)
        return 2*atan2(det,den)
    return tri(a,b,c)+tri(a,c,d)


def naive(rect):
    x0,x1,y0,y1,h = rect
    def corner(x,y):
        return math.atan2(x*y,h*math.sqrt(h*h+x*x+y*y))
    return corner(x1,y1)-corner(x0,y1)-corner(x1,y0)+corner(x0,y0)


def decimal_corner(rect):
    x0,x1,y0,y1,h = rect
    def corner(x,y):
        return atan_positive(x*y/(h*(h*h+x*x+y*y).sqrt()))
    return corner(x1,y1)-corner(x0,y1)-corner(x1,y0)+corner(x0,y0)


def main():
    out = Path(__file__).parent / "results" / "exp128.csv"
    out.parent.mkdir(exist_ok=True)
    with localcontext() as ctx, out.open("w", newline="", encoding="utf-8") as f:
        ctx.prec = 70
        writer = csv.writer(f)
        writer.writerow(["offset","width","reference","corner","triangles",
                         "corner_relative_error","triangle_relative_error"])
        worst = 0
        for offset in (0,1,10,100,1000,1e5,1e7):
            for width in (1,1e-2,1e-4,1e-6):
                rect = (float(offset),offset+width,0.7*offset,0.7*offset+width,2.0)
                exact = tuple(Decimal.from_float(float(v)) for v in rect)
                ref = decimal_corner(exact)
                a = naive(rect)
                b = triangles(rect,math.sqrt,math.atan2)
                ea,eb = ((Decimal.from_float(v)-ref)/ref for v in (a,b))
                worst = max(worst,abs(eb))
                writer.writerow([offset,width,str(ref),a,b,str(ea),str(eb)])
                print(f"offset={offset:g} width={width:g} corner={ea:.3E} triangles={eb:.3E}")
        print("maximum triangle relative error", f"{worst:.3E}")


if __name__ == "__main__":
    main()
