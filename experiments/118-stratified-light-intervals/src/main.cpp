#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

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

struct Interval { double lo, hi; };
static Interval clip(double mean, double radius, double upper) {
    return {std::max(0.0, mean-radius), std::min(upper,mean+radius)};
}
static double cellBound(Rect cell, Rect whole, Disk disk) {
    if (disk.r > 0) {
        bool inside = true;
        for (double x : {cell.x0,cell.x1}) for (double y : {cell.y0,cell.y1})
            inside = inside && (x-disk.x)*(x-disk.x)+(y-disk.y)*(y-disk.y) <= disk.r*disk.r;
        if (inside) return 0;
    }
    const double x = cell.x0 > 0 ? cell.x0 : (cell.x1 < 0 ? cell.x1 : 0);
    const double y = cell.y0 > 0 ? cell.y0 : (cell.y1 < 0 ? cell.y1 : 0);
    const double a = h*h+x*x+y*y;
    return (whole.x1-whole.x0)*(whole.y1-whole.y0)*h*h/(pi*a*a);
}
static double ebRadius(double v, int n, double range, double delta) {
    const double l = std::log(4/delta);
    return std::sqrt(2*v*l/n)+7*range*l/(3*(n-1));
}
static std::array<Interval,3> iidIntervals(const Stats& s, double range, double delta) {
    const double se=std::sqrt(std::max(0.0,s.variance())/s.n);
    return {clip(s.mean,1.959963984540054*se,range),
            clip(s.mean,range*std::sqrt(std::log(2/delta)/(2*s.n)),range),
            clip(s.mean,ebRadius(s.variance(),s.n,range,delta),range)};
}
static Interval stratHoeff(const std::vector<Stats>& st, const std::vector<double>& bound,
                            double delta) {
    const double w=1.0/st.size();
    double mean=0, sum=0, maxMean=0;
    for (size_t j=0;j<st.size();++j) {
        mean+=w*st[j].mean; maxMean+=w*bound[j];
        sum+=w*w*bound[j]*bound[j]/st[j].n;
    }
    return clip(mean,std::sqrt(0.5*std::log(2/delta)*sum),maxMean);
}
static Interval stratEB(const std::vector<Stats>& st, const std::vector<double>& bound,
                        double delta) {
    const double w=1.0/st.size(), perDelta=delta/st.size();
    double lo=0,hi=0;
    for (size_t j=0;j<st.size();++j) {
        if (bound[j] == 0) continue;
        const auto ci=clip(st[j].mean,ebRadius(st[j].variance(),st[j].n,bound[j],perDelta),bound[j]);
        lo+=w*ci.lo; hi+=w*ci.hi;
    }
    return {lo,hi};
}
static Interval stratNormal(const std::vector<Stats>& st, const std::vector<double>& bound) {
    const double w=1.0/st.size();
    double mean=0,var=0,upper=0;
    for (size_t j=0;j<st.size();++j) {
        mean+=w*st[j].mean; var+=w*w*st[j].variance()/st[j].n; upper+=w*bound[j];
    }
    return clip(mean,1.959963984540054*std::sqrt(std::max(0.0,var)),upper);
}
int main() {
    constexpr Rect rect{-1.3,1.3,-1.3,1.3};
    constexpr std::array<Disk,4> disks={{{0,0,0},{0.3,0.1,0.7},{0,0,1.7},{0,0,1.82}}};
    constexpr std::array<int,4> budgets={128,512,2048,8192};
    constexpr int trials=1000;
    constexpr double delta=0.05;
    constexpr double range=(rect.x1-rect.x0)*(rect.y1-rect.y0)/(pi*h*h);
    std::ofstream raw("experiments/118-stratified-light-intervals/results/exp118-trials.csv");
    if (!raw) return 1;
    raw<<std::setprecision(17);
    raw<<"shadow,grid,n,trial,method,lo,hi,reference,visible_hits\n";
    std::cout<<std::setprecision(9)<<"Exp118 stratified bounded intervals\n"
             <<"trials="<<trials<<" delta="<<delta<<" global_bound="<<range<<"\n";
    for (int sh=0;sh<static_cast<int>(disks.size());++sh) {
        const auto disk=disks[sh];
        const double truth=reference(rect,disk,1e-12);
        std::cout<<"\nshadow="<<sh<<" radius="<<disk.r<<" reference="<<truth
                 <<" ref_diff="<<std::fabs(truth-reference(rect,disk,1e-9))<<"\n";
        for (int grid : {1,4,8}) {
            const int J=grid*grid;
            std::vector<Rect> cells;
            std::vector<double> bounds;
            int dark=0;
            for (int y=0;y<grid;++y) for (int x=0;x<grid;++x) {
                const double dx=(rect.x1-rect.x0)/grid,dy=(rect.y1-rect.y0)/grid;
                const Rect cell{rect.x0+x*dx,rect.x0+(x+1)*dx,rect.y0+y*dy,rect.y0+(y+1)*dy};
                cells.push_back(cell);
                bounds.push_back(cellBound(cell,rect,disk));
                dark+=bounds.back()==0;
            }
            std::array<std::array<int,3>,4> coverage{};
            std::array<std::array<double,3>,4> width{};
            std::array<int,4> zero{};
            const char* methods[]={"normal","hoeffding","bernstein"};
            for (int t=0;t<trials;++t) {
                std::mt19937_64 rng(118000000ULL+sh*1000000ULL+grid*10000ULL+t);
                std::vector<Stats> stats(J);
                int hits=0;
                for (int b=0;b<4;++b) {
                    const int n=budgets[b], per=n/J;
                    for (int j=0;j<J;++j) {
                        while (stats[j].n<per) {
                            const auto c=cells[j];
                            const double x=c.x0+(c.x1-c.x0)*uniform(rng);
                            const double y=c.y0+(c.y1-c.y0)*uniform(rng);
                            const double a=h*h+x*x+y*y;
                            const bool visible=(x-disk.x)*(x-disk.x)+(y-disk.y)*(y-disk.y)>=disk.r*disk.r;
                            const double value=visible?(rect.x1-rect.x0)*(rect.y1-rect.y0)*h*h/(pi*a*a):0;
                            stats[j].add(value); hits+=value>0;
                        }
                    }
                    std::array<Interval,3> ci;
                    if (grid==1) ci=iidIntervals(stats[0],range,delta);
                    else ci={stratNormal(stats,bounds),stratHoeff(stats,bounds,delta),stratEB(stats,bounds,delta)};
                    zero[b]+=hits==0;
                    for (int m=0;m<3;++m) {
                        coverage[b][m]+=ci[m].lo<=truth && truth<=ci[m].hi;
                        width[b][m]+=ci[m].hi-ci[m].lo;
                        raw<<sh<<','<<grid<<','<<n<<','<<t<<','<<methods[m]<<','<<ci[m].lo<<','
                           <<ci[m].hi<<','<<truth<<','<<hits<<'\n';
                    }
                }
            }
            std::cout<<"grid="<<grid<<" strata="<<J<<" known_dark="<<dark<<"\n";
            for (int b=0;b<4;++b) {
                std::cout<<" n="<<budgets[b]<<" per_stratum="<<budgets[b]/J<<" zero_hits="<<zero[b];
                for (int m=0;m<3;++m)
                    std::cout<<" "<<methods[m]<<"="<<coverage[b][m]<<"/"<<trials
                             <<",width="<<width[b][m]/trials;
                std::cout<<"\n";
            }
        }
    }
}
