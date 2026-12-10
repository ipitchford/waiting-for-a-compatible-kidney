// Arrival-based simulation of two mechanisms and two within-hard choices.
// One independent row per combination of parameter pair, run, mechanism, rule.
#include <algorithm>
#include <array>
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
const int cutoff[]={1,3,5,8,10,12};
struct Random {
    std::mt19937_64 generator;
    explicit Random(u64 s):generator(s){}
    double u(){return (double(generator()>>12)+.5)*0x1p-52;}
    size_t rank(size_t n) {
        assert(n>0);
        u64 bound=-u64(n)%n;
        u64 x;
        do { x=generator(); } while(x<bound);
        return x%n;
    }
};
struct Stats {
    i64 exits=0,zero=0;
    i64 tail[6]={};
    double sum=0;
    void record(double scaled){
        ++exits; zero+=(scaled==0); sum+=scaled;
        for(int i=0;i<6 && scaled>cutoff[i];++i) ++tail[i];
    }
};
// Both disciplines have identical counts by construction under shared type hits.
// A negative time stamp flags a non-enrolled patient.
struct Process {
    Random hits,ranks;
    const double logqh;
    std::vector<double> old,uniform;
    Stats st[2];
    i64 e=0,entered=0,nHard=0,nServed=0,nEasy=0,nEasyServed=0;
    double hsum=0,esum=0,hdiff=0;
    explicit Process(u64 seed,int B):hits(seed),ranks(seed+1),logqh(std::log1p(-1./B)) {}
    bool done() const {return st[0].exits==entered && st[1].exits==entered;}
    bool serve(double now,int B) {
        // First success in a scan from oldest to newest, zero based.
        // On success the uniform policy instead draws an independent uniform index.
        size_t j=old.empty()?0:size_t(std::log(hits.u())/logqh);
        if(j<old.size()) {
            ++nServed;
            double t=old[j];
            old.erase(old.begin()+j);
            if(t>0) st[0].record((now-t)/B);
            j=ranks.rank(uniform.size());
            t=uniform[j];
            uniform[j]=uniform.back(); uniform.pop_back();
            if(t>0) st[1].record((now-t)/B);
        } else if(e>0 && hits.u()>=std::ldexp(1.,-int(e))) {
            --e; ++nEasyServed;
        } else return false;
        return true;
    }
    void step(bool chain,bool hard,bool enrol,int half,double now,int B) {
        const i64 before=old.size()+e; // Unpaired also has this many old donors.
        if(enrol) {hsum+=old.size(); esum+=e; hdiff+=half*double(old.size());}
        if(hard) {++nHard; if(enrol) ++entered;} else ++nEasy;
        bool immediate;
        if(chain){
            immediate=hits.u() < (hard ? 1./B : .5);
            if(immediate) while(serve(now,B)) {}
        } else {
            // Test the new patient against all old donors, then the new donor
            // against all old patients; never match a pair to itself.
            immediate=hits.u() >= (hard ? std::exp(before*logqh) : std::ldexp(1.,-int(before)));
            serve(now,B);
        }
        if(hard) {
            if(immediate) {++nServed; if(enrol) for(Stats &s:st) s.record(0.);}
            else {old.push_back(enrol?now:-now); uniform.push_back(enrol?now:-now);}
        } else if(!immediate) ++e; else ++nEasyServed;
        assert(old.size()==uniform.size() && i64(old.size())==nHard-nServed);
        assert(e==nEasy-nEasyServed);
    }
};
std::string simulate(int B,int hardTenth,int k,i64 N){
    const i64 burn=200*B;
    const u64 seed=10122026000000ULL + 1000000ULL*B + 100000ULL*hardTenth + k*10;
    Random arrivals(seed);
    Process chain(seed+1,B),unpaired(seed+3,B);
    double now=0; i64 extra=0;
    for(i64 i=-burn;i<N || !chain.done() || !unpaired.done();++i){
        now-=std::log(arrivals.u());
        bool hard=arrivals.u()<hardTenth*.1;
        bool enrol=i>=0 && i<N;
        int half=i<N/2?1:-1;
        chain.step(true,hard,enrol,half,now,B);
        unpaired.step(false,hard,enrol,half,now,B);
        if(i>=N) ++extra;
    }
    assert(chain.entered==unpaired.entered);
    std::ostringstream os; os<<std::setprecision(16);
    for(auto *p:{&chain,&unpaired}){
        assert(p->st[0].zero==p->st[1].zero);
        for(int j:{0,1}){
            const Stats &s=p->st[j]; assert(s.exits==p->entered);
            os<<hardTenth*.1<<','<<B<<','<<k<<','<<seed<<','<<burn<<','<<N<<','<<extra<<','
              <<(p==&chain?"Chain":"Unpaired")<<','<<(j?"uniform":"oldest")<<','
              <<p->entered<<','<<s.exits<<','<<s.zero<<','<<p->hsum/N<<','<<p->esum/N<<','
              <<2*p->hdiff/N<<','<<s.sum;
            for(i64 n:s.tail) os<<','<<n;
            os<<'\n';
        }
    }
    return os.str();
}
int main(int argc,char**argv){
    const int R=argc>1?std::stoi(argv[1]):24;
    const i64 N=argc>2?std::stoll(argv[2]):3000000;
    assert(R>=3 && R<10000 && N>0 && N%2==0);
    std::vector<std::string> rows(4*R);
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<4*R;++i) rows[i]=simulate((i/R)%2?1000:100,i<2*R?5:8,i%R,N);
    std::cout<<"lambda,B,run,seed,burn,observations,follow_up,mechanism,rule,cohort,resolved,zero,H,E,half_diff_H,scaled_wait_sum";
    for(int t:cutoff) std::cout<<",above_"<<t;
    std::cout<<'\n';
    for(auto &x:rows) std::cout<<x;
}
