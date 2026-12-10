// Direct numerical cross-check, C++17. Run g++ -O3 -std=c++17 check_forward.cpp -o forward && ./forward
// Direct propagation at arrivals, allowing a full chain of fresh donor attempts.
// If a failed bridge test would overfill a coordinate at the cap, reject that arrival.
// Finite caps and convergence tolerance make this a numerical diagnostic only.
#include <vector>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <stdexcept>
using real=long double;
void propagate(int cap){
    const int side=cap+1;
    const real a=0.6L*0.8L,b=0.4L*0.7L;
    std::vector<real> q(side,1),r(side,1),x(side*side),live=x,y=x;
    for(int i=1;i<=cap;++i){q[i]=0.8L*q[i-1];r[i]=0.7L*r[i-1];}
    x[0]=1;
    for(int t=1;t<=5000;++t){
        std::fill(y.begin(),y.end(),0);
        for(int h=0;h<=cap;++h)for(int e=0;e<=cap;++e){
            int k=h*side+e;
            y[h<cap?k+side:k]+=a*x[k]; y[e<cap?k+1:k]+=b*x[k];
            live[k]=(1-a-b)*x[k];
        }
        for(int h=cap;h>=0;--h)for(int e=cap;e>=0;--e){
            int k=h*side+e;
            if(h)live[k-side]+=(1-q[h])*live[k];
            if(e)live[k-1]+=q[h]*(1-r[e])*live[k];
            y[k]+=q[h]*r[e]*live[k];
        }
        real err=0;
        for(int k=0;k<side*side;++k)err+=std::abs(x[k]-y[k]);
        x.swap(y);
        if(err<1e-16L){
            real mass=0,H=0,E=0,HH=0,wall=0;
            for(int h=0;h<=cap;++h)for(int e=0;e<=cap;++e){
                real w=x[h*side+e]; mass+=w; H+=h*w; E+=e*w; HH+=h*h*w;
                if(h==cap || e==cap)wall+=w;
            }
            H/=mass;E/=mass;
            std::cout<<std::setprecision(16)<<cap<<","<<t<<","<<err<<","<<wall<<","<<H<<","<<E<<","<<HH/mass-H*H<<"\n";
            return;
        }
    }
    throw std::runtime_error("Iteration limit");
}
int main(){
    std::cout<<"cap,steps,l1_change,wall_mass,EH,EE,VarH\n";
    for(int cap : {60,120,180})propagate(cap);
}
