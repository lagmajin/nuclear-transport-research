#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>
#include <chrono>

constexpr double pi = 3.14159265358979323846;
constexpr double h = 2.0;
struct Rect { double x0, x1, y0, y1; };
// Disk projected from the halfway plane onto the light plane.
struct Disk { double x, y, r; };

struct Stats {
    int n = 0;
    double mean = 0, m2 = 0;
    void add(double x) {
        ++n;
        const double d = x - mean;
        mean += d / n;
        m2 += d * (x - mean);
    }
    double variance() const { return n > 1 ? m2 / (n - 1) : 0; }
};
static double uniform(std::mt19937_64& rng) {
    return (static_cast<double>(rng() >> 12) + 0.5) / 4503599627370496.0;
}
// Integrate h^2 / (pi (h^2+x^2+y^2)^2) in y.
static double primitive(double a, double y) {
    return h * h / pi * (y / (2 * a * (a + y * y)) +
           std::atan(y / std::sqrt(a)) / (2 * a * std::sqrt(a)));
}
static double slice(double x, Rect r, Disk d) {
    const double a = h * h + x * x;
    double v = primitive(a, r.y1) - primitive(a, r.y0);
    const double dx = x - d.x;
    if (d.r > 0 && std::fabs(dx) < d.r) {
        const double dy = std::sqrt(std::max(0.0, d.r * d.r - dx * dx));
        const double lo = std::max(r.y0, d.y - dy), hi = std::min(r.y1, d.y + dy);
        if (hi > lo) v -= primitive(a, hi) - primitive(a, lo);
    }
    return v;
}
static double integrate(Rect r, Disk d, double a, double b, double fa, double fm,
                        double fb, double whole, double tol, int depth) {
    const double m = (a + b) / 2, l = (a + m) / 2, u = (m + b) / 2;
    const double fl = slice(l, r, d), fu = slice(u, r, d);
    const double left = (m - a) * (fa + 4 * fl + fm) / 6;
    const double right = (b - m) * (fm + 4 * fu + fb) / 6;
    const double delta = left + right - whole;
    if (depth == 0 || std::fabs(delta) <= 15 * tol) return left + right + delta / 15;
    return integrate(r, d, a, m, fa, fl, fm, left, tol / 2, depth - 1) +
           integrate(r, d, m, b, fm, fu, fb, right, tol / 2, depth - 1);
}
static double reference(Rect r, Disk d, double tol) {
    std::vector<double> cuts = {r.x0, r.x1};
    auto cut = [&](double x) { if (x > r.x0 && x < r.x1) cuts.push_back(x); };
    if (d.r > 0) {
        cut(d.x - d.r); cut(d.x + d.r);
        for (double y : {r.y0, r.y1}) {
            const double dy = y - d.y;
            if (std::fabs(dy) < d.r) {
                const double dx = std::sqrt(d.r * d.r - dy * dy);
                cut(d.x - dx); cut(d.x + dx);
            }
        }
    }
    std::sort(cuts.begin(), cuts.end());
    double sum = 0;
    for (size_t i = 1; i < cuts.size(); ++i) {
        const double a = cuts[i - 1], b = cuts[i], m = (a + b) / 2;
        const double fa = slice(a, r, d), fm = slice(m, r, d), fb = slice(b, r, d);
        sum += integrate(r, d, a, b, fa, fm, fb, (b - a) * (fa + 4 * fm + fb) / 6,
                         tol / cuts.size(), 24);
    }
    return sum;
}

static double corner(double x, double y) {
    return std::atan2(x*y,h*std::sqrt(h*h+x*x+y*y));
}
static double omega(Rect r) {
    return corner(r.x1,r.y1)-corner(r.x0,r.y1)-corner(r.x1,r.y0)+corner(r.x0,r.y0);
}
static double invertX(Rect r, double target) {
    double lo=r.x0, hi=r.x1;
    for (int i=0;i<44;++i) {
        const double x=(lo+hi)/2;
        if (omega({r.x0,x,r.y0,r.y1})<target) lo=x; else hi=x;
    }
    return (lo+hi)/2;
}
static std::array<double,2> solidSample(Rect r, double om, std::mt19937_64& rng) {
    const double x=invertX(r,uniform(rng)*om), a=h*h+x*x;
    const double v0=r.y0/std::sqrt(a+r.y0*r.y0), v1=r.y1/std::sqrt(a+r.y1*r.y1);
    const double v=v0+uniform(rng)*(v1-v0);
    return {x,std::sqrt(a)*v/std::sqrt(1-v*v)};
}
static double area(Rect r) { return (r.x1-r.x0)*(r.y1-r.y0); }
static double score(Rect r, Disk d, double om, int method, bool solid, std::mt19937_64& rng) {
    double x=0,y=0;
    if (method==0) {
        const double u=uniform(rng), phi=2*pi*uniform(rng);
        const double scale=h*std::sqrt(u/(1-u));
        x=scale*std::cos(phi); y=scale*std::sin(phi);
    } else if (solid) {
        const auto p=solidSample(r,om,rng); x=p[0]; y=p[1];
    } else {
        x=r.x0+uniform(rng)*(r.x1-r.x0); y=r.y0+uniform(rng)*(r.y1-r.y0);
    }
    if (x<r.x0 || x>r.x1 || y<r.y0 || y>r.y1) return 0;
    if ((x-d.x)*(x-d.x)+(y-d.y)*(y-d.y)<d.r*d.r) return 0;
    const double a=h*h+x*x+y*y;
    const double f=h*h/(pi*a*a), qc=f, qa=1/area(r), qs=h/(om*a*std::sqrt(a));
    const double q=method==0 ? qc : method==1 ? qa : method==2 ? qs : (qa+qs)/2;
    return f/q;
}
int main() {
    constexpr std::array<Rect,3> rects={{{-2,2,-2,2},{1,3,-1,1},{-0.5,0.5,-0.5,0.5}}};
    constexpr int trials=100;
    const char* names[]={"cosine","area","solid","mixture","fixed_mis"};
    std::ofstream raw("experiments/124-solid-angle-rectangles/results/exp124-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "scene,shadow,n,method,trial,estimate,variance,reference\n";
    std::cout << std::setprecision(9) << "Exp124 solid angle rectangles\n";
    for (int scene=0;scene<3;++scene) for (int sh=0;sh<3;++sh) {
        const Rect r=rects[scene];
        const double cx=(r.x0+r.x1)/2, cy=(r.y0+r.y1)/2;
        const double scale=(r.x1-r.x0)/2;
        const Disk d{cx+0.2*scale,cy,sh==0 ? 0 : sh==1 ? 0.5*scale : 1.1*scale};
        const double om=omega(r), truth=reference(r,d,1e-12);
        double residual=0;
        for (int i=0;i<1000;++i) {
            const double p=(i+0.5)/1000, x=invertX(r,p*om);
            residual=std::max(residual,std::fabs(omega({r.x0,x,r.y0,r.y1})/om-p));
        }
        std::cout << "scene=" << scene << " shadow=" << sh << " omega=" << om
                  << " reference=" << truth << " ref_diff=" << std::fabs(truth-reference(r,d,1e-9))
                  << " max_cdf_residual=" << residual << "\n";
        for (int n : {128,1024}) for (int method=0;method<5;++method) {
            Stats errors; double avgVar=0, elapsed=0;
            for (int t=0;t<trials;++t) {
                std::mt19937_64 rng(124000000ULL+scene*10000000ULL+sh*1000000ULL+n*100ULL+method*100ULL+t);
                const auto start=std::chrono::steady_clock::now();
                Stats all, a, b;
                for (int i=0;i<n;++i) {
                    const bool solid=method==2 || ((method==3 || method==4) &&
                                       (method==3 ? uniform(rng)<0.5 : i%2!=0));
                    const double v=score(r,d,om,method,solid,rng);
                    all.add(v);
                    if (i%2) a.add(v); else b.add(v);
                }
                elapsed+=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();
                const double v=method==4 ? (a.variance()+b.variance())/(2*n) : all.variance()/n;
                const double e=all.mean-truth;
                errors.add(e); avgVar+=v;
                raw << scene << ',' << sh << ',' << n << ',' << names[method] << ',' << t
                    << ',' << all.mean << ',' << v << ',' << truth << '\n';
            }
            std::cout << "n=" << n << " method=" << names[method] << " bias=" << errors.mean
                      << " rmse=" << std::sqrt(errors.variance()*(trials-1)/trials+errors.mean*errors.mean)
                      << " rms_se=" << std::sqrt(avgVar/trials) << " mean_us=" << elapsed/trials << "\n";
        }
    }
}
