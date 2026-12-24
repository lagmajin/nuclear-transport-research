#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>
#include <chrono>
#include <limits>
#include <numeric>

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
struct Node { double x,w; };
static std::vector<Node> gauss(int n) {
    std::vector<Node> v(n);
    for (int i=0;i<(n+1)/2;++i) {
        double x=std::cos(pi*(i+0.75)/(n+0.5)), deriv=0;
        for (int it=0;it<50;++it) {
            double p0=1,p1=x;
            for (int k=2;k<=n;++k) {
                const double p=((2*k-1)*x*p1-(k-1)*p0)/k;
                p0=p1;p1=p;
            }
            deriv=n*(x*p1-p0)/(x*x-1);
            const double dx=p1/deriv; x-=dx;
            if (std::fabs(dx)<2e-15) break;
        }
        const double w=2/((1-x*x)*deriv*deriv);
        v[i]={-x,w};v[n-1-i]={x,w};
    }
    return v;
}
struct QuadPoint { double weight, f, qa, qs; };
static std::vector<QuadPoint> points(Rect r,Disk d,double om,int n) {
    const auto nodes=gauss(n);
    std::vector<double> cuts={r.x0,r.x1};
    const auto cut=[&](double x) { if (x>r.x0 && x<r.x1) cuts.push_back(x); };
    if (d.r>0) {
        cut(d.x-d.r);cut(d.x+d.r);
        for (double y : {r.y0,r.y1}) if (std::fabs(y-d.y)<d.r) {
            const double dx=std::sqrt(d.r*d.r-(y-d.y)*(y-d.y));
            cut(d.x-dx);cut(d.x+dx);
        }
    }
    std::sort(cuts.begin(),cuts.end());
    std::vector<QuadPoint> out;
    for (size_t k=1;k<cuts.size();++k) for (const Node& nx : nodes) {
        const double angle=pi*(nx.x+1)*0.5;
        const double x=cuts[k-1]+(cuts[k]-cuts[k-1])*(1-std::cos(angle))*0.5;
        const double wx=nx.w*(cuts[k]-cuts[k-1])*pi*0.25*std::sin(angle);
        double lo=r.y0,hi=r.y0;
        if (d.r>0 && std::fabs(x-d.x)<d.r) {
            const double dy=std::sqrt(std::max(0.0,d.r*d.r-(x-d.x)*(x-d.x)));
            lo=std::max(r.y0,d.y-dy); hi=std::min(r.y1,d.y+dy);
        }
        const auto add=[&](double a,double b) {
            if (b<=a) return;
            for (const Node& ny : nodes) {
                const double y=0.5*((b-a)*ny.x+b+a), t=h*h+x*x+y*y;
                out.push_back({wx*ny.w*(b-a)*0.5,h*h/(pi*t*t),1/area(r),h/(om*t*std::sqrt(t))});
            }
        };
        if (hi>lo) { add(r.y0,lo);add(hi,r.y1); }
        else add(r.y0,r.y1);
    }
    return out;
}
struct Allocation { int a=0,s=0,gamma=1; };
static double weight(double qa,double qs,const Allocation& n,bool solid) {
    if (!n.a || !n.s) return 1.0;
    double a=n.a*qa, s=n.s*qs;
    if (n.gamma==2) { a*=a;s*=s; }
    return (solid?s:a)/(a+s);
}
static double predicted(const std::vector<QuadPoint>& q,const Allocation& n) {
    double ma=0,ms=0,sa=0,ss=0;
    for (const auto& p : q) {
        const double wa=weight(p.qa,p.qs,n,false), ws=weight(p.qa,p.qs,n,true);
        ma+=p.weight*wa*p.f; ms+=p.weight*ws*p.f;
        sa+=p.weight*wa*wa*p.f*p.f/p.qa;
        ss+=p.weight*ws*ws*p.f*p.f/p.qs;
    }
    return (n.a ? std::max(0.0,sa-ma*ma)/n.a : 0)
          +(n.s ? std::max(0.0,ss-ms*ms)/n.s : 0);
}
static double draw(Rect r,Disk d,double om,const Allocation& n,bool solid,std::mt19937_64& rng) {
    double x,y;
    if (solid) {
        const auto p=solidSample(r,om,rng); x=p[0];y=p[1];
    } else {
        x=r.x0+uniform(rng)*(r.x1-r.x0);y=r.y0+uniform(rng)*(r.y1-r.y0);
    }
    if ((x-d.x)*(x-d.x)+(y-d.y)*(y-d.y)<d.r*d.r) return 0.0;
    const double t=h*h+x*x+y*y, f=h*h/(pi*t*t);
    if (!n.s) return f*area(r);
    const double qs=h/(om*t*std::sqrt(t));
    if (!n.a) return f/qs;
    const double qa=1/area(r);
    return weight(qa,qs,n,solid)*f/(solid?qs:qa);
}
static double timedCost(Rect r,Disk d,double om,bool solid,bool mis) {
    constexpr int reps=7;
    const int n=solid ? 2048 : 65536;
    std::array<double,reps> times{};
    for (int rep=0;rep<reps;++rep) {
        std::mt19937_64 rng(126000ULL+rep);
        const Allocation alloc=mis?Allocation{1,1,1}:Allocation{solid?0:1,solid?1:0,1};
        const auto t=std::chrono::steady_clock::now();
        Stats st;
        for (int i=0;i<n;++i) st.add(draw(r,d,om,alloc,solid,rng));
        times[rep]=std::chrono::duration<double,std::nano>(std::chrono::steady_clock::now()-t).count()/n;
        if (!std::isfinite(st.mean)) return 0;
    }
    std::sort(times.begin(),times.end());
    return times[reps/2];
}
static double cost(const Allocation& n,double a,double s,double am,double sm) {
    if (!n.s) return n.a*a;
    if (!n.a) return n.s*s;
    return n.a*am+n.s*sm;
}
struct Run { double estimate=0,variance=0; };
static Run run(Rect r,Disk d,double om,const Allocation& n,std::mt19937_64& rng) {
    Stats a,s;
    for (int i=0;i<n.a;++i) a.add(draw(r,d,om,n,false,rng));
    for (int i=0;i<n.s;++i) s.add(draw(r,d,om,n,true,rng));
    return {a.mean+s.mean,(n.a ? a.variance()/n.a : 0)+(n.s ? s.variance()/n.s : 0)};
}
int main() {
    constexpr std::array<Rect,3> rects={{{-2,2,-2,2},{1,3,-1,1},{-0.5,0.5,-0.5,0.5}}};
    constexpr int trials=100;
    constexpr const char* names[]={"area","solid","equal_balance","equal_power","opt_balance","opt_power"};
    std::ofstream raw("experiments/126-cost-aware-solid-mis/results/exp126-trials.csv");
    if (!raw) return 1;
    raw<<std::setprecision(17)<<"scene,shadow,method,trial,n_area,n_solid,gamma,modeled_ns,estimate,se,reference,elapsed_us\n";
    std::cout<<std::setprecision(9)<<"Exp126 cost-aware area/solid MIS\n";
    for (size_t scene=0;scene<rects.size();++scene) for (int sh=0;sh<3;++sh) {
        const Rect r=rects[scene];
        const double cx=(r.x0+r.x1)/2,cy=(r.y0+r.y1)/2,scale=(r.x1-r.x0)/2;
        const Disk d{cx+0.2*scale,cy,sh==0?0:sh==1?0.5*scale:1.1*scale};
        const double om=omega(r), truth=reference(r,d,1e-12);
        const auto calStart=std::chrono::steady_clock::now();
        const double a=timedCost(r,d,om,false,false), s=timedCost(r,d,om,true,false);
        const double amRaw=timedCost(r,d,om,false,true), smRaw=timedCost(r,d,om,true,true);
        // MIS evaluates both PDFs. Constrain noisy timing estimates to be at least
        // the corresponding single-technique cost in the allocation model.
        const double am=std::max(a,amRaw), sm=std::max(s,smRaw);
        const double calUs=std::chrono::duration<double,std::micro>(
            std::chrono::steady_clock::now()-calStart).count();
        if (std::min({a,s,am,sm})<=0.0) return 1;
        const double budget=4096*a;
        const auto oracleStart=std::chrono::steady_clock::now();
        const auto q=points(r,d,om,64), check=points(r,d,om,96);
        std::array<Allocation,6> alloc{};
        alloc[0]={4096,0,1};alloc[1]={0,std::max(2,static_cast<int>(budget/s)),1};
        const int equal=std::max(2,static_cast<int>(budget/(am+sm)));
        alloc[2]={equal,equal,1};alloc[3]={equal,equal,2};
        for (int gamma : {1,2}) {
            Allocation best={alloc[0].a,0,gamma};
            double bestV=predicted(q,best);
            for (int j : {1,gamma+1}) {
                Allocation candidate=alloc[j]; candidate.gamma=gamma;
                const double v=predicted(q,candidate);
                if (v<bestV) { best=candidate;bestV=v; }
            }
            const int maxS=static_cast<int>((budget-2*am)/sm);
            for (int ns=2;ns<=maxS;++ns) {
                const int na=static_cast<int>((budget-ns*sm)/am);
                if (na<2) continue;
                const Allocation candidate{na,ns,gamma};
                const double v=predicted(q,candidate);
                if (v<bestV) { best=candidate;bestV=v; }
            }
            alloc[gamma+3]=best;
        }
        const double oracleUs=std::chrono::duration<double,std::micro>(
            std::chrono::steady_clock::now()-oracleStart).count();
        std::cout<<"\nscene="<<scene<<" shadow="<<sh<<" truth="<<truth
                 <<" costs_ns_area/solid/misA/misS="<<a<<"/"<<s<<"/"<<am<<"/"<<sm
                 <<" raw_mis_cost_ns="<<amRaw<<"/"<<smRaw<<" calibration_us="<<calUs<<" oracle_us="<<oracleUs<<" budget_ns="<<budget<<"\n";
        for (size_t method=0;method<alloc.size();++method) {
            const Allocation n=alloc[method];
            const double v=predicted(q,n), vCheck=predicted(check,n);
            const double work=cost(n,a,s,am,sm);
            Stats errors;double sumVar=0,us=0;int coverage=0;
            for (int trial=0;trial<trials;++trial) {
                std::mt19937_64 rng(126000000ULL+scene*1000000ULL+sh*100000ULL+method*1000ULL+trial);
                const auto start=std::chrono::steady_clock::now();
                const Run result=run(r,d,om,n,rng);
                const double elapsed=std::chrono::duration<double,std::micro>(
                    std::chrono::steady_clock::now()-start).count();
                const double error=result.estimate-truth,se=std::sqrt(result.variance);
                errors.add(error);sumVar+=result.variance;us+=elapsed;
                coverage+=std::fabs(error)<=1.96*se;
                raw<<scene<<','<<sh<<','<<names[method]<<','<<trial<<','<<n.a<<','<<n.s<<','
                   <<n.gamma<<','<<work<<','<<result.estimate<<','<<se<<','<<truth<<','<<elapsed<<'\n';
            }
            std::cout<<names[method]<<" nA/nS="<<n.a<<"/"<<n.s<<" modeled_ns="<<work
                     <<" predicted_rmse="<<std::sqrt(vCheck)
                     <<" quadrature_var_diff="<<std::fabs(v-vCheck)
                     <<" bias="<<errors.mean
                     <<" rmse="<<std::sqrt(errors.variance()*(trials-1)/trials+errors.mean*errors.mean)
                     <<" rms_se="<<std::sqrt(sumVar/trials)
                     <<" coverage="<<coverage<<"/"<<trials<<" mean_us="<<us/trials<<"\n";
        }
    }
}
