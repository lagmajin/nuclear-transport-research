#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>

namespace {
using Clock = std::chrono::steady_clock;
long double second_moment(long double p, long double q, int k) {
    const long double r = p * p / q;
    long double sum = 0, power = 1;
    for (int i = 0; i < k; ++i) {
        sum += power;
        power *= r;
    }
    return (1-p)*(1-p)/(1-q)*sum + power;
}
double draw_weight(double p, double q, int k, std::mt19937_64& rng,
                   std::bernoulli_distribution& advance) {
    double weight = 1;
    for (int i = 0; i < k; ++i) {
        if (!advance(rng)) return weight * (1-p)/(1-q);
        weight *= p/q;
    }
    return weight;
}
void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
double micros(Clock::time_point a, Clock::time_point b) {
    return std::chrono::duration<double, std::micro>(b-a).count();
}
}
int main() {
    try {
        std::cout << std::setprecision(9);
        check(std::abs(second_moment(.9L,.9L,64)-1)<1e-14L, "q=p");
        check(second_moment(.9L,.5L,64)>second_moment(.9L,.5L,32), "growth");
        // A separate, moderate-variance MC check of the capped estimator.
        constexpr double ptest=.6, qtest=.5;
        constexpr int ntest=400000, ktest=12;
        std::mt19937_64 test_rng(4217);
        std::bernoulli_distribution test_advance(qtest);
        long double sum=0, sum2=0;
        for (int i=0; i<ntest; ++i) {
            double w=draw_weight(ptest,qtest,ktest,test_rng,test_advance);
            sum+=w; sum2+=w*w;
        }
        long double mean=sum/ntest, variance=std::max(0.L,sum2/ntest-mean*mean);
        long double z=(mean-1)/std::sqrt(variance/ntest);
        std::cout << "MC p=.6 q=.5 K=12 N=" << ntest << " mean=" << mean
                  << " z=" << z << " exact_m2=" << second_moment(ptest,qtest,ktest) << '\n';
        check(std::abs(z)<=3, "MC mean");
        std::cout << "p,q,K,E_W2,E_steps,H_for_1pct,setup_us,us_per_root,estimated_total_us\n";
        for (double q : {.5,.504,.82,.9}) {
            for (int k : {8,16,32,64}) {
                constexpr double p=.9;
                auto a=Clock::now();
                long double m2=second_moment(p,q,k);
                long double needed=std::max(1.L,std::ceil(std::max(0.L,m2-1)/.0001L-1e-9L));
                auto b=Clock::now();
                constexpr int n=50000;
                std::mt19937_64 rng(987);
                std::bernoulli_distribution advance(q);
                double checksum=0;
                auto c=Clock::now();
                for (int i=0; i<n; ++i) checksum+=draw_weight(p,q,k,rng,advance);
                auto d=Clock::now();
                check(std::isfinite(checksum), "finite sample");
                double root_us=micros(c,d)/n, setup_us=micros(a,b);
                std::cout << p << ',' << q << ',' << k << ',' << m2 << ','
                          << (1-std::pow(q,k))/(1-q) << ',' << needed << ','
                          << setup_us << ',' << root_us << ',' << setup_us+needed*root_us << '\n';
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}