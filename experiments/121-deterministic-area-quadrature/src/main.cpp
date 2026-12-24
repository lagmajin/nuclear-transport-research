#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <queue>
#include <cstdint>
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

static double integrand(Rect r, Disk d, double u, double v) {
    const double x = r.x0 + (r.x1-r.x0)*u, y = r.y0 + (r.y1-r.y0)*v;
    if ((x-d.x)*(x-d.x)+(y-d.y)*(y-d.y) < d.r*d.r) return 0;
    const double a = h*h+x*x+y*y;
    return (r.x1-r.x0)*(r.y1-r.y0)*h*h/(pi*a*a);
}

static std::vector<double> splitPoints(Rect r, Disk d) {
    std::vector<double> cuts={r.x0,r.x1};
    auto cut=[&](double x){ if (x>r.x0 && x<r.x1) cuts.push_back(x); };
    if (d.r>0) {
        cut(d.x-d.r); cut(d.x+d.r);
        for (double y:{r.y0,r.y1}) {
            const double dy=y-d.y;
            if (std::fabs(dy)<d.r) {
                const double dx=std::sqrt(d.r*d.r-dy*dy);
                cut(d.x-dx); cut(d.x+dx);
            }
        }
    }
    std::sort(cuts.begin(),cuts.end());
    cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
    return cuts;
}
struct Result { double value=0.0, error=0.0; int evaluations=0; };
struct Function {
    Rect r; Disk d; int evaluations=0;
    double operator()(double x) { ++evaluations; return slice(x,r,d); }
};
static Result composite(Rect r,Disk d,const std::vector<double>& cuts,int budget,bool transform) {
    Function f{r,d,0};
    const int segments=static_cast<int>(cuts.size())-1;
    const int panels=std::max(2,2*((budget/segments-1)/2));
    double value=0.0;
    for (int j=0;j<segments;++j) {
        const double a=cuts[j],b=cuts[j+1], step=1.0/panels;
        auto g=[&](double t) {
            if (!transform) return (b-a)*f(a+(b-a)*t);
            if (t<=0.0 || t>=1.0) return 0.0;
            const double sn=std::sin(pi*t/2);
            return f(a+(b-a)*sn*sn)*(b-a)*pi*std::sin(pi*t)/2;
        };
        double sum=g(0.0)+g(1.0);
        for (int i=1;i<panels;++i) sum+=(i%2?4.0:2.0)*g(i*step);
        value+=sum*step/3;
    }
    return {value,0.0,f.evaluations};
}
struct Panel {
    double a,b,fa,fm,fb,fl,fr,value,error;
    bool operator<(const Panel& p) const { return error<p.error; }
};
static Panel panel(Function& f,double a,double b,double fa,double fm,double fb) {
    const double m=(a+b)/2,fl=f((a+m)/2),fr=f((m+b)/2);
    const double s=(b-a)*(fa+4*fm+fb)/6;
    const double s2=(m-a)*(fa+4*fl+fm)/6+(b-m)*(fm+4*fr+fb)/6;
    return {a,b,fa,fm,fb,fl,fr,s2+(s2-s)/15,std::fabs(s2-s)/15};
}
static Result adaptive(Rect r,Disk d,const std::vector<double>& cuts,int budget) {
    Function f{r,d,0};
    std::priority_queue<Panel> queue;
    double sum=0.0,err=0.0;
    for (size_t j=1;j<cuts.size();++j) {
        const double a=cuts[j-1],b=cuts[j],m=(a+b)/2;
        const double fa=f(a),fm=f(m),fb=f(b);
        const Panel p=panel(f,a,b,fa,fm,fb);
        queue.push(p); sum+=p.value; err+=p.error;
    }
    while (f.evaluations+4<=budget && err>1e-16 && !queue.empty()) {
        const Panel p=queue.top(); queue.pop();
        const double m=(p.a+p.b)/2;
        if (m==p.a || m==p.b) break;
        const Panel l=panel(f,p.a,m,p.fa,p.fl,p.fm);
        const Panel u=panel(f,m,p.b,p.fm,p.fr,p.fb);
        sum+=l.value+u.value-p.value;
        err=std::max(0.0,err+l.error+u.error-p.error);
        queue.push(l); queue.push(u);
    }
    return {sum,err,f.evaluations};
}
int main() {
    constexpr Rect r{-1.3,1.3,-1.3,1.3};
    constexpr std::array<Disk,3> disks={{{0,0,0},{0.3,0.1,0.7},{0,0,1.7}}};
    constexpr int trials=500;
    const char* names[]={"split_simpson","sin_squared","adaptive_simpson"};
    std::ofstream raw("experiments/121-deterministic-area-quadrature/results/exp121-mc-trials.csv");
    if (!raw) return 1;
    raw<<std::setprecision(17)<<"shadow,budget,method,actual_evaluations,trial,estimate,reference\n";
    std::cout<<std::setprecision(12)<<"Exp121 deterministic area quadrature, MC trials="<<trials<<"\n";
    for (int sh=0;sh<3;++sh) {
        const Disk d=disks[sh];
        const double truth=reference(r,d,1e-14),diff=std::fabs(truth-reference(r,d,1e-12));
        const auto cuts=splitPoints(r,d);
        const Result independent=composite(r,d,cuts,32768,true);
        std::cout<<"shadow="<<sh<<" reference="<<truth<<" reference_difference="<<diff
                 <<" transformed_reference_difference="<<std::fabs(independent.value-truth)
                 <<" segments="<<cuts.size()-1<<"\n";
        for (int budget:{32,128,512,2048}) {
            const std::array<Result,3> results={composite(r,d,cuts,budget,false),
                composite(r,d,cuts,budget,true),adaptive(r,d,cuts,budget)};
            for (int method=0;method<3;++method) {
                const Result q=results[method];
                Stats errors,squares;
                for (int t=0;t<trials;++t) {
                    const std::uint64_t seed=12100000000ULL+sh*1000000ULL+budget*100ULL+method*1000ULL+t;
                    std::mt19937_64 rng(seed);
                    double sum=0.0;
                    for (int i=0;i<q.evaluations;++i) sum+=integrand(r,d,uniform(rng),uniform(rng));
                    const double estimate=sum/q.evaluations, e=estimate-truth;
                    errors.add(e); squares.add(e*e);
                    raw<<sh<<','<<budget<<','<<names[method]<<','<<q.evaluations<<','<<t<<','
                       <<estimate<<','<<truth<<'\n';
                }
                const double mseSe=std::sqrt(squares.variance()/trials);
                std::cout<<"budget="<<budget<<" method="<<names[method]<<" slice_evaluations="<<q.evaluations
                         <<" estimate="<<q.value<<" absolute_error="<<std::fabs(q.value-truth)
                         <<" adaptive_error_estimate="<<q.error<<" mc_rmse="<<std::sqrt(squares.mean)
                         <<" mc_rmse_approx95=["<<std::sqrt(std::max(0.0,squares.mean-1.96*mseSe))
                         <<","<<std::sqrt(squares.mean+1.96*mseSe)<<"] mc_bias="<<errors.mean<<"\n";
            }
        }
    }
}
