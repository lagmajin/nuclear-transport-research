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
struct Interval { double a, b; };
using Disks=std::array<Disk,2>;
static bool visible(const Disks& disks, double x, double y) {
    for (const Disk& d : disks)
        if ((x-d.x)*(x-d.x)+(y-d.y)*(y-d.y)<d.r*d.r) return false;
    return true;
}
static std::vector<double> xCuts(Rect r, const Disks& disks) {
    std::vector<double> cuts={r.x0,r.x1};
    const auto cut=[&](double x) { if (x>r.x0 && x<r.x1) cuts.push_back(x); };
    for (const Disk& d : disks) if (d.r>0.0) {
        cut(d.x-d.r); cut(d.x+d.r);
        for (double y : {r.y0,r.y1}) {
            const double dy=y-d.y;
            if (std::fabs(dy)<d.r) {
                const double dx=std::sqrt(d.r*d.r-dy*dy);
                cut(d.x-dx); cut(d.x+dx);
            }
        }
    }
    const Disk a=disks[0], b=disks[1];
    const double dx=b.x-a.x, dy=b.y-a.y, distance=std::hypot(dx,dy);
    if (a.r>0.0 && b.r>0.0 && distance>0.0 &&
        distance<=a.r+b.r && distance>=std::fabs(a.r-b.r)) {
        const double along=(a.r*a.r-b.r*b.r+distance*distance)/(2.0*distance);
        const double across=std::sqrt(std::max(0.0,a.r*a.r-along*along));
        const double baseX=a.x+along*dx/distance;
        cut(baseX-across*dy/distance); cut(baseX+across*dy/distance);
    }
    std::sort(cuts.begin(),cuts.end());
    cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
    return cuts;
}
struct Slices {
    std::array<Interval,3> intervals{};
    int count=0;
    double width=0.0;
};
static Slices visibleSlices(Rect r, const Disks& disks, double x) {
    std::array<Interval,2> blocked{};
    int n=0;
    for (const Disk& d : disks) {
        const double dx=x-d.x;
        if (d.r<=0.0 || std::fabs(dx)>=d.r) continue;
        const double dy=std::sqrt(std::max(0.0,d.r*d.r-dx*dx));
        const double lo=std::max(r.y0,d.y-dy), hi=std::min(r.y1,d.y+dy);
        if (hi>lo) blocked[n++]={lo,hi};
    }
    if (n==2 && blocked[1].a<blocked[0].a) std::swap(blocked[0],blocked[1]);
    Slices out;
    double cursor=r.y0;
    const auto add=[&](double lo,double hi) {
        if (hi>lo) { out.intervals[out.count++]={lo,hi}; out.width+=hi-lo; }
    };
    for (int i=0; i<n; ++i) {
        add(cursor,blocked[i].a);
        cursor=std::max(cursor,blocked[i].b);
    }
    add(cursor,r.y1);
    return out;
}
struct Mapping {
    Rect rect;
    Disks disks;
    std::vector<Interval> xs;
    double widthX=0.0;
};
static Mapping makeMapping(Rect r, const Disks& disks) {
    Mapping m{r,disks,{},0.0};
    const auto cuts=xCuts(r,disks);
    for (size_t i=1; i<cuts.size(); ++i) {
        const double a=cuts[i-1], b=cuts[i];
        if (visibleSlices(r,disks,0.5*(a+b)).width>0.0) {
            m.xs.push_back({a,b}); m.widthX+=b-a;
        }
    }
    return m;
}
static double kernel(double x,double y) {
    const double a=h*h+x*x+y*y;
    return h*h/(pi*a*a);
}
static double rawValue(const Mapping& m,double u,double v) {
    const Rect r=m.rect;
    const double x=r.x0+(r.x1-r.x0)*u, y=r.y0+(r.y1-r.y0)*v;
    if (!visible(m.disks,x,y)) return 0.0;
    return (r.x1-r.x0)*(r.y1-r.y0)*kernel(x,y);
}
static double mappedValue(const Mapping& m,double u,double v) {
    if (m.widthX<=0.0) return 0.0;
    double t=u*m.widthX, x=m.xs.back().b;
    for (const Interval& span : m.xs) {
        const double w=span.b-span.a;
        if (t<w) { x=span.a+t; break; }
        t-=w;
    }
    const Slices slices=visibleSlices(m.rect,m.disks,x);
    if (slices.width<=0.0) return 0.0;
    double yoffset=v*slices.width, y=m.rect.y1;
    for (int i=0; i<slices.count; ++i) {
        const Interval s=slices.intervals[i];
        if (yoffset<s.b-s.a) { y=s.a+yoffset; break; }
        yoffset-=s.b-s.a;
    }
    return m.widthX*slices.width*kernel(x,y);
}
// Independent vertical reference uses endpoint partition and midpoint visibility tests.
static double referenceSlice(Rect r,const Disks& disks,double x) {
    std::vector<double> ys={r.y0,r.y1};
    for (const Disk& d : disks) {
        const double dx=x-d.x;
        if (d.r<=0.0 || std::fabs(dx)>=d.r) continue;
        const double dy=std::sqrt(std::max(0.0,d.r*d.r-dx*dx));
        for (double y : {d.y-dy,d.y+dy}) if (y>r.y0 && y<r.y1) ys.push_back(y);
    }
    std::sort(ys.begin(),ys.end());
    const double a=h*h+x*x;
    double sum=0.0;
    for (size_t i=1; i<ys.size(); ++i)
        if (visible(disks,x,0.5*(ys[i-1]+ys[i])))
            sum+=primitive(a,ys[i])-primitive(a,ys[i-1]);
    return sum;
}
static double integrate(Rect r,const Disks& disks,double a,double b,double fa,double fm,
                        double fb,double whole,double tol,int depth) {
    const double m=0.5*(a+b), l=0.5*(a+m), u=0.5*(m+b);
    const double fl=referenceSlice(r,disks,l), fu=referenceSlice(r,disks,u);
    const double left=(m-a)*(fa+4.0*fl+fm)/6.0;
    const double right=(b-m)*(fm+4.0*fu+fb)/6.0;
    const double delta=left+right-whole;
    if (depth==0 || std::fabs(delta)<=15.0*tol) return left+right+delta/15.0;
    return integrate(r,disks,a,m,fa,fl,fm,left,tol/2.0,depth-1)
          +integrate(r,disks,m,b,fm,fu,fb,right,tol/2.0,depth-1);
}
static double reference(Rect r,const Disks& disks,double tol) {
    const auto cuts=xCuts(r,disks);
    double sum=0.0;
    for (size_t i=1; i<cuts.size(); ++i) {
        const double a=cuts[i-1], b=cuts[i], m=0.5*(a+b);
        const double fa=referenceSlice(r,disks,a), fm=referenceSlice(r,disks,m),
                     fb=referenceSlice(r,disks,b);
        sum+=integrate(r,disks,a,b,fa,fm,fb,(b-a)*(fa+4.0*fm+fb)/6.0,
                       tol/cuts.size(),24);
    }
    return sum;
}
static double batch(std::mt19937_64& rng,const Mapping& m,int n,int method) {
    const bool mapped=method>=3;
    const int sequence=method%3, side=static_cast<int>(std::sqrt(n));
    const int generator=static_cast<int>(0.6180339887498948*n)|1;
    const double shiftU=uniform(rng), shiftV=uniform(rng);
    double sum=0.0;
    for (int i=0; i<n; ++i) {
        double u=0.0,v=0.0;
        if (sequence==0) { u=uniform(rng); v=uniform(rng); }
        else if (sequence==1) {
            u=(i%side+uniform(rng))/side; v=(i/side+uniform(rng))/side;
        } else {
            u=std::fmod(static_cast<double>(i)/n+shiftU,1.0);
            v=std::fmod(static_cast<double>((i*generator)%n)/n+shiftV,1.0);
        }
        sum+=mapped ? mappedValue(m,u,v) : rawValue(m,u,v);
    }
    return sum/n;
}
int main() {
    constexpr Rect rect{-1.3,1.3,-1.3,1.3};
    const std::array<Disks,4> cases={{{{{-0.7,0,0.45},{0.7,0,0.45}}},
        {{{-0.35,0.1,0.85},{0.35,-0.1,0.85}}},
        {{{-0.35,0,1.4},{0.35,0,1.4}}},
        {{{0,0,0.85},{0.1,0.1,0.35}}}}};
    constexpr int trials=400, groups=8;
    constexpr const char* names[]={"raw_iid","raw_jitter","raw_lattice",
                                   "visible_iid","visible_jitter","visible_lattice"};
    std::ofstream raw("experiments/119-two-disk-visible-quadrature/results/exp119-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "case,n,method,trial,estimate,variance,reference,elapsed_us\n";
    std::cout << std::setprecision(10) << "Exp119 two disk visible quadrature\n";
    const Disk empty{0,0,0};
    const Disks none={empty,empty};
    const Disks first={cases[0][0],empty}, second={cases[0][1],empty};
    const double disjointCheck=reference(rect,cases[0],1e-12)-reference(rect,first,1e-12)
        -reference(rect,second,1e-12)+reference(rect,none,1e-12);
    const Disks outer={cases[3][0],empty};
    const double nestedCheck=reference(rect,cases[3],1e-12)-reference(rect,outer,1e-12);
    std::cout << "disjoint_additivity_error=" << disjointCheck
              << " nested_union_error=" << nestedCheck << "\n";
    for (size_t d=0; d<cases.size(); ++d) {
        const double truth=reference(rect,cases[d],1e-12);
        const double refDiff=std::fabs(truth-reference(rect,cases[d],1e-9));
        const auto start=std::chrono::steady_clock::now();
        const Mapping mapping=makeMapping(rect,cases[d]);
        const double setupUs=std::chrono::duration<double,std::micro>(
            std::chrono::steady_clock::now()-start).count();
        std::cout << "\ncase=" << d << " reference=" << truth << " ref_diff=" << refDiff
                  << " x_width=" << mapping.widthX << " intervals=" << mapping.xs.size()
                  << " setup_us=" << setupUs << "\n";
        for (int n : {128,512,2048}) for (int method=0; method<6; ++method) {
            Stats errors;
            double predicted=0.0, elapsed=0.0;
            int normal=0, student=0;
            for (int trial=0; trial<trials; ++trial) {
                const int sequence=method%3;
                std::mt19937_64 rng(119000000ULL+d*10000000ULL+n*10000ULL+sequence*1000ULL+trial);
                const auto t=std::chrono::steady_clock::now();
                Stats batches;
                for (int b=0; b<groups; ++b) batches.add(batch(rng,mapping,n/groups,method));
                const double us=std::chrono::duration<double,std::micro>(
                    std::chrono::steady_clock::now()-t).count();
                const double variance=batches.variance()/groups, error=batches.mean-truth;
                errors.add(error); predicted+=variance; elapsed+=us;
                normal+=std::fabs(error)<=1.96*std::sqrt(variance);
                student+=std::fabs(error)<=2.364624251*std::sqrt(variance);
                raw << d << ',' << n << ',' << names[method] << ',' << trial << ',' << batches.mean
                    << ',' << variance << ',' << truth << ',' << us << '\n';
            }
            const double rmse=std::sqrt(errors.variance()*(trials-1)/trials+errors.mean*errors.mean);
            std::cout << "n=" << n << " method=" << names[method] << " bias=" << errors.mean
                      << " rmse=" << rmse << " rms_se=" << std::sqrt(predicted/trials)
                      << " coverage_normal=" << normal << "/" << trials
                      << " coverage_t7=" << student << "/" << trials
                      << " mean_us=" << elapsed/trials << "\n";
        }
    }
}
