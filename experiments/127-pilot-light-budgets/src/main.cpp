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

static double integrand(Rect r, Disk d, double u, double v) {
    const double x = r.x0 + (r.x1-r.x0)*u, y = r.y0 + (r.y1-r.y0)*v;
    if ((x-d.x)*(x-d.x)+(y-d.y)*(y-d.y) < d.r*d.r) return 0;
    const double a = h*h+x*x+y*y;
    return (r.x1-r.x0)*(r.y1-r.y0)*h*h/(pi*a*a);
}


#include <cstdint>
struct Interval { double lo,hi; };
static Interval clip(double mean,double rad,double upper) {
    return {std::max(0.0,mean-rad),std::min(upper,mean+rad)};
}
static double radius(int method,int n,double v,double range,double delta) {
    if (method==0) return 1.959963984540054*std::sqrt(std::max(0.0,v)/n);
    const double l=std::log(4/delta);
    return std::sqrt(2*std::max(0.0,v)*l/n)+7*range*l/(3*(n-1));
}
static std::uint64_t mix(std::uint64_t x) {
    x+=0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
static Stats sample(Rect r,Disk d,int n,std::uint64_t seed) {
    std::mt19937_64 rng(mix(seed));
    Stats s;
    for (int i=0;i<n;++i) s.add(integrand(r,d,uniform(rng),uniform(rng)));
    return s;
}
struct Stopped { int n=0; double mean=0,rad=0; bool forced=false; };
static std::array<Stopped,2> sequential(Rect r,Disk d,double range,double eps,
                                         std::uint64_t seed,int& used) {
    std::mt19937_64 rng(mix(seed));
    Stats s;
    std::array<Stopped,2> out;
    for (int k=0;k<11;++k) {
        const int target=32*(1<<k);
        while (s.n<target) s.add(integrand(r,d,uniform(rng),uniform(rng)));
        for (int m=0;m<2;++m) if (!out[m].n) {
            const double dk=0.05/((k+1.0)*(k+2.0));
            const double rad=radius(m,s.n,s.variance(),range,m==0?0.05:dk);
            if (rad<=eps || target==32768) out[m]={s.n,s.mean,rad,rad>eps};
        }
        if (out[0].n && out[1].n) break;
    }
    used=s.n;
    return out;
}
static int chosenBudget(double v,double eps) {
    const double desired=std::ceil(1.959963984540054*1.959963984540054*std::max(0.0,v)/(eps*eps));
    return static_cast<int>(std::max(32.0,std::min(32768.0,desired)));
}
struct Result {
    int n=0, pilot=0;
    double mean=0,rad=0;
    bool forced=false;
};
struct Summary {
    int covered=0, within=0, narrow=0, forced=0;
    double cost=0, production=0, error=0,error2=0,width=0;
    void add(const Result& r,double truth,double eps,double range) {
        const auto ci=clip(r.mean,r.rad,range);
        covered+=ci.lo<=truth && truth<=ci.hi;
        within+=std::fabs(r.mean-truth)<=eps;
        narrow+=r.rad<=eps; forced+=r.forced;
        const double e=r.mean-truth;
        cost+=r.n+r.pilot; production+=r.n; error+=e; error2+=e*e; width+=ci.hi-ci.lo;
    }
};
int main() {
    constexpr Rect rect{-1.3,1.3,-1.3,1.3};
    constexpr std::array<Disk,4> disks={{{0,0,0},{0.3,0.1,0.7},{0,0,1.7},{0,0,1.82}}};
    constexpr std::array<double,4> epsilons={0.002,0.002,0.002,0.0001};
    constexpr std::array<int,3> pilots={64,512,2048};
    constexpr int trials=1000, calibration=10000;
    constexpr double range=(rect.x1-rect.x0)*(rect.y1-rect.y0)/(pi*h*h);
    std::ofstream raw("experiments/127-pilot-light-budgets/results/exp127-trials.csv");
    if (!raw) return 1;
    raw<<std::setprecision(17);
    raw<<"shadow,trial,method,production_n,pilot_n,mean,radius,lo,hi,reference,forced\n";
    std::cout<<std::setprecision(9)<<"Exp127 independent pilot budgets\n"
             <<"trials="<<trials<<" calibration_trials="<<calibration<<" range="<<range<<"\n";
    for (int sh=0;sh<4;++sh) {
        const auto disk=disks[sh]; const double eps=epsilons[sh];
        const double truth=reference(rect,disk,1e-12);
        std::array<double,5> costSum{};
        double calibrationCost=0;
        const std::uint64_t base=127000000000ULL+static_cast<std::uint64_t>(sh)*1000000000ULL;
        for (int t=0;t<calibration;++t) {
            const std::uint64_t seed=base+static_cast<std::uint64_t>(t)*100ULL;
            int used=0;
            const auto seq=sequential(rect,disk,range,eps,seed,used);
            costSum[0]+=seq[0].n; costSum[1]+=seq[1].n; calibrationCost+=used;
            for (int j=0;j<3;++j) {
                const auto p=sample(rect,disk,pilots[j],seed+10+j);
                const int n=chosenBudget(p.variance(),eps);
                costSum[j+2]+=pilots[j]+n; calibrationCost+=pilots[j];
            }
        }
        std::array<int,5> fixed{};
        for (int j=0;j<5;++j) fixed[j]=static_cast<int>(std::round(costSum[j]/calibration));
        std::cout<<"\nshadow="<<sh<<" radius="<<disk.r<<" epsilon="<<eps<<" reference="<<truth
                 <<" ref_diff="<<std::fabs(truth-reference(rect,disk,1e-9))
                 <<" calibration_evaluations="<<calibrationCost<<" matched_fixed_n=";
        for (int j=0;j<5;++j) std::cout<<(j?"/":"")<<fixed[j];
        std::cout<<"\n";
        const std::array<const char*,18> names={
            "normal_sequential","bernstein_sequential",
            "pilot64_normal","pilot64_bernstein","pilot512_normal","pilot512_bernstein",
            "pilot2048_normal","pilot2048_bernstein",
            "fixed_for_normal_seq_normal","fixed_for_normal_seq_bernstein",
            "fixed_for_bern_seq_normal","fixed_for_bern_seq_bernstein",
            "fixed_for_p64_normal","fixed_for_p64_bernstein",
            "fixed_for_p512_normal","fixed_for_p512_bernstein",
            "fixed_for_p2048_normal","fixed_for_p2048_bernstein"};
        std::array<Summary,18> sums;
        std::array<std::array<int,11>,5> stops{};
        for (int t=0;t<trials;++t) {
            const std::uint64_t seed=base+1000000ULL+static_cast<std::uint64_t>(t)*100ULL;
            int used=0;
            const auto seq=sequential(rect,disk,range,eps,seed,used);
            std::array<Result,18> result{};
            for (int m=0;m<2;++m) result[m]={seq[m].n,0,seq[m].mean,seq[m].rad,seq[m].forced};
            for (int j=0;j<3;++j) {
                const auto p=sample(rect,disk,pilots[j],seed+10+j);
                const int n=chosenBudget(p.variance(),eps);
                const auto prod=sample(rect,disk,n,seed+20+j);
                for (int m=0;m<2;++m) {
                    const double rad=radius(m,n,prod.variance(),range,0.05);
                    result[2+2*j+m]={n,pilots[j],prod.mean,rad,n==32768 && rad>eps};
                }
            }
            // Independent fixed-budget streams. Budgets come only from calibration trials.
            for (int j=0;j<5;++j) {
                const auto prod=sample(rect,disk,fixed[j],seed+30+j);
                for (int m=0;m<2;++m) {
                    const double rad=radius(m,fixed[j],prod.variance(),range,0.05);
                    result[8+2*j+m]={fixed[j],0,prod.mean,rad,false};
                }
            }
            for (int j=0;j<5;++j) {
                const int n=j<2?result[j].n:result[2+2*(j-2)].n;
                const int bin=std::min(10,std::max(0,static_cast<int>(std::floor(std::log2(n)))-5));
                ++stops[j][bin];
            }
            for (int m=0;m<18;++m) {
                const auto& a=result[m]; const auto ci=clip(a.mean,a.rad,range);
                sums[m].add(a,truth,eps,range);
                raw<<sh<<','<<t<<','<<names[m]<<','<<a.n<<','<<a.pilot<<','<<a.mean<<','<<a.rad
                   <<','<<ci.lo<<','<<ci.hi<<','<<truth<<','<<a.forced<<'\n';
            }
        }
        for (int m=0;m<18;++m) {
            const auto& a=sums[m];
            std::cout<<names[m]<<" coverage="<<a.covered<<"/"<<trials
                     <<" mean_cost="<<a.cost/trials<<" mean_production="<<a.production/trials
                     <<" bias="<<a.error/trials<<" rmse="<<std::sqrt(a.error2/trials)
                     <<" mean_width="<<a.width/trials<<" within_eps="<<a.within
                     <<" radius_within_eps="<<a.narrow<<" cap_wide="<<a.forced<<"\n";
        }
        for (int j=0;j<5;++j) {
            std::cout<<"production_bins_"<<j<<"=";
            for (int k=0;k<11;++k) std::cout<<(k?"/":"")<<stops[j][k];
            std::cout<<"\n";
        }
    }
}
