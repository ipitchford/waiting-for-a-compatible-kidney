// Independent event simulation for Definition 2.2 of Akbarpour et al.
// No approximating stationary law or donor-clock process is used.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <vector>
using i64=std::int64_t;
using u64=std::uint64_t;
struct Person { double t; bool cohort; };
struct RNG {
    std::mt19937_64 gen;
    explicit RNG(u64 seed): gen(seed) {}
    double u() { return (double(gen() >> 12)+0.5)*0x1.0p-52; } // strictly inside (0,1)
    size_t index(size_t n) {
        assert(n>0);
        u64 stop=(-u64(n))%n, r;
        do { r=gen(); } while (r<stop);
        return r%n;
    }
};
// Fresh donor's effective probability of >=1 edge within a type.
struct Hit {
    double logq;
    std::vector<double> probability;
    explicit Hit(double p): logq(std::log1p(-p)), probability(1,0.) {}
    bool operator()(RNG &rng, size_t n) {
        while (probability.size()<=n)
            probability.push_back(-std::expm1(logq*probability.size()));
        return n!=0 && rng.u() < probability[n];
    }
};
std::string simulate(int B, int k, i64 scale, i64 minsample, i64 burnfactor) {
    const double p=1./B, pe=.1;
    const u64 seed=20261210000000ULL + u64(B)*10000 + k;
    RNG rng(seed);
    Hit hitH(p),hitE(pe);
    std::vector<Person> H;
    i64 E=0;
    const i64 burn=std::max(20000LL,1LL*B*burnfactor);
    const i64 N=std::max(minsample,scale*B);
    double now=0.,sH=0.,sH2=0.,sE=0.,sFirst=0.,sT=0.,sTH=0.,sWE=0.;
    i64 totalH=0, resolved=0, long1=0,long3=0, sampled=0, immediate=0, follow=0;
    i64 allH=0,allE=0,outH=0,outE=0;
    // Include all hard arrivals from the observation window, even instant matches.
    // Keep the same arrival mechanism active afterwards until the cohort clears.
    for(i64 t=-burn; t<N || resolved<totalH; ++t) {
        const bool observe=t>=0 && t<N;
        double gap=-std::log(rng.u()); // Poisson rate 1
        if(observe){
            double h=H.size();
            sH+=h; sH2+=h*h; sE+=E;
            if(t<N/2) sFirst+=h;
            sT+=gap; sTH+=gap*h;
        }
        now+=gap;
        if(t>=N) ++follow;
        bool hard=rng.u()<.5;
        if(hard) { ++allH; if(observe) ++totalH; } else ++allE;
        if(rng.u() >= (hard ? p : pe)) { // only the new pair can start a chain
            if(hard) H.push_back({now,observe});
            else ++E;
        } else {
            if(hard) {
                ++outH;
                if(observe) { ++immediate; ++resolved; }
            } else ++outE;
            for(;;){
                // Conditional on at least one edge, the uniform tie-break
                // has uniform marginal distribution over all members of that type.
                if(hitH(rng,H.size())) {
                    size_t j=rng.index(H.size());
                    Person x=H[j]; H[j]=H.back(); H.pop_back();
                    ++outH;
                    if(x.cohort){
                        double wait=now-x.t;
                        ++resolved;
                        if(wait>B) ++long1;
                        if(wait>3*B) ++long3;
                        sWE+=wait;
                    }
                } else if(hitE(rng,E)) { --E; ++outE; }
                else break; // the last unused donor becomes the sole bridge
            }
        }
        if(observe) ++sampled;
        assert(allH-outH==i64(H.size()) && allE-outE==E);
    }
    assert(N%2==0 && sampled==N && resolved==totalH && totalH>0);
    assert(long3<=long1 && long1<=totalH-immediate);
    std::ostringstream out;
    out<<std::setprecision(16)<<B<<','<<k<<','<<seed<<','<<burn<<','<<N<<','<<follow<<','
       <<totalH<<','<<resolved<<','<<immediate<<','<<long1<<','<<long3<<','
       <<sH/N<<','<<sH2/N<<','<<sE/N<<','<<sTH/sT<<','<<sWE/totalH<<','
       <<(2*sFirst-sH)*2/N;
    return out.str();
}
int main(int argc, char**argv) {
    int R=argc>1?std::stoi(argv[1]):32;
    i64 scale=argc>2?std::stoll(argv[2]):8000;
    i64 minsample=argc>3?std::stoll(argv[3]):500000;
    i64 burnfactor=argc>4?std::stoll(argv[4]):200;
    assert(R>=3 && R<10000 && scale>0 && minsample>0 && burnfactor>0);
    const int B[]={20,100,500,2000};
    std::vector<std::string> rows(R*4);
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<R*4;++i) rows[i]=simulate(B[i/R],i%R,scale,minsample,burnfactor);
    std::cout<<"inverse_p,replicate,seed,burn_in,observations,follow_up,cohort_H,resolved_H,immediate_H,beyond_B,beyond_3B,mean_H,second_H,mean_E,time_mean_H,cohort_mean_wait_H,first_minus_second_H\n";
    for(const auto &row: rows) std::cout<<row<<'\n';
}
