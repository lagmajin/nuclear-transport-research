#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>

constexpr double PI = 3.14159265358979323846;
struct Vec {
    double x, y, z;
    Vec operator+(Vec b) const { return {x+b.x, y+b.y, z+b.z}; }
    Vec operator*(double s) const { return {x*s, y*s, z*s}; }
};
static double dot(Vec a, Vec b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
static Vec cross(Vec a, Vec b) {
    return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
}
static Vec unit(Vec a) { return a * (1.0 / std::sqrt(dot(a,a))); }
struct Light { double x, y, z, hx, hy; };
struct Scene { Vec reflection; int exponent; Light light; };
static double uniform(std::mt19937_64& rng) { return std::generate_canonical<double, 53>(rng); }
static Vec around(Vec axis, double cosine, double phi) {
    const Vec tangent = unit(cross(std::fabs(axis.z) < 0.9 ? Vec{0,0,1} : Vec{0,1,0}, axis));
    const Vec bitangent = cross(axis, tangent);
    const double sine = std::sqrt(std::max(0.0, 1.0 - cosine*cosine));
    return tangent * (sine*std::cos(phi)) + bitangent * (sine*std::sin(phi)) + axis * cosine;
}
static double lobe(const Scene& s, Vec wi) {
    return std::pow(std::max(0.0, dot(s.reflection, wi)), s.exponent);
}
static double brdf(const Scene& s, Vec wi) {
    return (s.exponent + 2.0) / (2.0 * PI) * lobe(s, wi);
}
static bool hit(const Light& l, Vec wi, double& distance2) {
    if (wi.z <= 0.0) return false;
    const double t = l.z / wi.z;
    const double x = t * wi.x, y = t * wi.y;
    distance2 = t*t;
    return x >= l.x-l.hx && x <= l.x+l.hx && y >= l.y-l.hy && y <= l.y+l.hy;
}
static double areaPdf(const Light& l, Vec wi, double r2) {
    return r2 / (4.0*l.hx*l.hy*wi.z);
}
static double cosinePdf(Vec wi) { return std::max(0.0, wi.z) / PI; }
static double glossyPdf(const Scene& s, Vec wi) {
    return (s.exponent + 1.0) / (2.0*PI) * lobe(s, wi);
}
static Vec sampleDirection(const Scene& s, int technique, std::mt19937_64& rng) {
    if (technique == 0)
        return around({0,0,1}, std::sqrt(uniform(rng)), 2.0*PI*uniform(rng));
    if (technique == 1) {
        const Light& l = s.light;
        return unit({l.x + (2.0*uniform(rng)-1.0)*l.hx,
                     l.y + (2.0*uniform(rng)-1.0)*l.hy, l.z});
    }
    return around(s.reflection, std::pow(uniform(rng), 1.0/(s.exponent+1.0)), 2.0*PI*uniform(rng));
}
struct Sample { double value; bool hit; };
static Sample evaluate(const Scene& s, int method, std::mt19937_64& rng) {
    const int technique = method == 3 ? std::uniform_int_distribution<int>(0,2)(rng) : method;
    const Vec wi = sampleDirection(s, technique, rng);
    double r2 = 0.0;
    if (!hit(s.light, wi, r2)) return {0.0, false};
    const double pc = cosinePdf(wi), pa = areaPdf(s.light, wi, r2), pg = glossyPdf(s, wi);
    const double pdf = method == 0 ? pc : method == 1 ? pa : method == 2 ? pg : (pc+pa+pg)/3.0;
    return {pdf > 0.0 ? brdf(s, wi) * wi.z / pdf : 0.0, true};
}
struct Node { double x, w; };
static std::vector<Node> gaussLegendre(int n) {
    std::vector<Node> nodes(n);
    for (int i = 0; i < (n+1)/2; ++i) {
        double x = std::cos(PI*(i+0.75)/(n+0.5)), derivative = 0.0;
        for (int it = 0; it < 50; ++it) {
            double p0 = 1.0, p1 = x;
            for (int k = 2; k <= n; ++k) {
                const double p = ((2.0*k-1.0)*x*p1-(k-1.0)*p0)/k;
                p0 = p1; p1 = p;
            }
            derivative = n*(x*p1-p0)/(x*x-1.0);
            const double dx = p1/derivative;
            x -= dx;
            if (std::fabs(dx) < 2e-15) break;
        }
        const double w = 2.0/((1.0-x*x)*derivative*derivative);
        nodes[i] = {-x,w}; nodes[n-1-i] = {x,w};
    }
    return nodes;
}
static double quadrature(const Scene& s, const std::vector<Node>& nodes) {
    long double sum = 0.0L;
    const Light& l = s.light;
    for (const auto& a : nodes) for (const auto& b : nodes) {
        const Vec p{l.x+a.x*l.hx, l.y+b.x*l.hy, l.z};
        const double r2 = dot(p,p);
        const Vec wi = p * (1.0/std::sqrt(r2));
        sum += static_cast<long double>(a.w*b.w*brdf(s,wi)*wi.z*wi.z/r2);
    }
    return static_cast<double>(sum*l.hx*l.hy);
}
struct Stats {
    int n = 0, hits = 0;
    double mean = 0.0, m2 = 0.0;
    void add(Sample s) {
        ++n; hits += s.hit;
        const double d = s.value-mean;
        mean += d/n; m2 += d*(s.value-mean);
    }
    double se() const { return std::sqrt(std::max(0.0,m2/(n-1)/n)); }
};
struct Summary {
    double error = 0.0, error2 = 0.0, se = 0.0, hits = 0.0, us = 0.0;
    int coverage = 0;
};
int main() {
    constexpr int roots = 2000, trials = 100;
    constexpr std::array<int,4> exponents = {4,32,128,512};
    constexpr std::array<Light,3> lights = {{{-1.05,0,1.5,0.35,0.25},
        {-0.60,0.20,1.5,0.35,0.25}, {-0.15,0.35,1.5,0.35,0.25}}};
    constexpr const char* names[] = {"cosine","area","glossy","mis"};
    const double angle = 35.0*PI/180.0;
    const Vec reflection{-std::sin(angle),0,std::cos(angle)};
    const auto q16=gaussLegendre(16), q32=gaussLegendre(32), q64=gaussLegendre(64),
               q128=gaussLegendre(128), q256=gaussLegendre(256);
    std::ofstream raw("experiments/105-glossy-area-light-mis/results/exp105-trials.csv");
    if (!raw) return 1;
    raw << std::setprecision(17) << "exponent,light,method,trial,truth,estimate,se,error,hits,elapsed_us\n";
    std::cout << std::setprecision(10) << "Exp105 glossy rectangular direct lighting\n"
              << "roots=" << roots << " trials=" << trials << " view_angle=35deg\n";
    for (int exponent : exponents) for (size_t l = 0; l < lights.size(); ++l) {
        const Scene s{reflection,exponent,lights[l]};
        const double truth=quadrature(s,q256);
        std::cout << "\nexponent=" << exponent << " light=" << l << " truth=" << truth
                  << " quadrature_rel_diffs_16_32_64_128_vs_256=";
        for (const auto* q : {&q16,&q32,&q64,&q128})
            std::cout << " " << (quadrature(s,*q)-truth)/truth;
        std::cout << "\n";
        std::array<Summary,4> sum{};
        for (int trial = 0; trial < trials; ++trial) for (int order=0; order<4; ++order) {
            const int method=(order+trial)%4;
            const std::uint64_t seed=105000000ULL+exponent*10000ULL+l*1000ULL+trial*4ULL+method;
            std::mt19937_64 rng(seed);
            const auto start=std::chrono::steady_clock::now();
            Stats st;
            for (int i=0; i<roots; ++i) st.add(evaluate(s,method,rng));
            const double us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();
            const double error=st.mean-truth, se=st.se();
            auto& a=sum[method];
            a.error+=error; a.error2+=error*error; a.se+=se;
            a.hits+=st.hits; a.us+=us; a.coverage+=std::fabs(error)<=1.96*se;
            raw << exponent << ',' << l << ',' << names[method] << ',' << trial << ',' << truth
                << ',' << st.mean << ',' << se << ',' << error << ',' << st.hits << ',' << us << '\n';
        }
        for (size_t j=0; j<sum.size(); ++j) {
            const auto& a=sum[j];
            std::cout << names[j] << " relative_bias=" << a.error/trials/truth
                      << " relative_rmse=" << std::sqrt(a.error2/trials)/truth
                      << " mean_relative_se=" << a.se/trials/truth
                      << " hit_rate=" << a.hits/(trials*roots)
                      << " coverage=" << a.coverage << "/" << trials
                      << " mean_us=" << a.us/trials << "\n";
        }
    }
}
