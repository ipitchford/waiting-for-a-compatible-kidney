// Paired finite streams on external directed graphs. No patient records.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <random>
#include <vector>
#include <sstream>
#include <zlib.h>
using namespace std;
using U=uint64_t;
using L=int64_t;
#ifdef NDEBUG
#error Assertions required
#endif
struct RNG{
    mt19937_64 g;
    RNG(U s):g(s){}
    U index(U n){assert(n>0);U t=(-n)%n,r;do r=g();while(r<t);return r%n;}
};
int rankpick(U r,int n){assert(n>0);return int(((__uint128_t)r*U(n))>>64);}
struct G{
    int n; vector<int> c; vector<vector<vector<unsigned char>>> donors;
    int bit(int j,int k,int i)const{return (donors[j][k][i>>3]>>(i&7))&1;}
    void load(gzFile file){
        int x=gzgetc(file),y=gzgetc(file);assert(x>=0&&y>=0);n=x+256*y;assert(n>1&&n<4000);
        c.resize(n);donors.resize(n);int w=(n+7)/8;
        for(int j=0;j<n;j++){
            c[j]=gzgetc(file);assert(0<=c[j]&&c[j]<=3);
            int m=gzgetc(file);assert(m>=1);
            donors[j].resize(m);
            for(auto &d:donors[j]){d.resize(w);int got=gzread(file,d.data(),w);assert(got==w);}
        }
    }
};
struct Pool{
    vector<int> P[2],D,exit_at;
    L area=0,age_area=0;
    Pool(int n):exit_at(n,-1){}
    int count()const{return P[0].size()+P[1].size();}
    void step(int t,int typ,int pickD,int group,int pos){
        if(pickD>=0){D.erase(D.begin()+pickD);exit_at[t]=t;}
        if(pos>=0){
            auto &q=P[group];int i=q[pos];assert(i<t&&exit_at[i]==-1);
            exit_at[i]=t;q.erase(q.begin()+pos);
        }
        if(pickD<0)P[typ].push_back(t);
        if(pos<0)D.push_back(t);
        assert(count()==(int)D.size());
        if(t+1<(int)exit_at.size()){
            area+=count();
            for(int h:{0,1})for(int k:P[h])age_area+=2*(t-k)+1;
        }
    }
};
struct Stats{
    L n=0,m=0,sm=0,su=0,e4=0,sq=0,late=0;
    void append(int w,bool ok,int N){
        n++;m+=ok;sm+=ok?w:0;su+=ok?0:w;e4+=max(4*w-N,0);sq+=L(w)*w;late+=4*w>N;
    }
    void write(ostream& os)const{
        os<<','<<n<<','<<m<<','<<sm<<','<<su<<','<<e4<<','<<sq<<','<<late;
    }
};
void run(const G& g,int id,int rep,int variant,ostream& os){
    U seed=202612101700000ULL+id*1024ULL+rep*16;
    RNG shuffle(seed),pairpick(seed+1),couple(seed+2),test(seed+3);
    vector<int> ord,choice(g.n);
    for(int j=0;j<g.n;j++){
        ord.push_back(j); choice[j]=pairpick.index(g.donors[j].size());
        assert(!g.bit(j,choice[j],j));
    }
    for(int i=g.n-1;i>0;--i)swap(ord[i],ord[shuffle.index(i+1)]);
    if(variant==3)ord.erase(remove_if(ord.begin(),ord.end(),[&](int i){return g.donors[i].size()!=1;}),ord.end());
    const bool control=variant==4;const int n=ord.size(),cut=variant==1?1:variant==2?3:2;
    assert(n>=2);
    auto hit=[&](int j,int i){return g.bit(ord[j],choice[ord[j]],ord[i]);};
    vector<int> typ(n);
    U succ[2]={},poss[2]={};
    for(int i=0;i<n;i++){
        typ[i]=g.c[ord[i]]>=cut;
        if(control){poss[typ[i]]+=n-1;for(int j=0;j<n;j++)succ[typ[i]]+=hit(j,i);}
    }
    Pool X[3]={Pool(n),Pool(n),Pool(n)};
    vector<int> eligible;eligible.reserve(n);
    for(int t=0;t<n;t++){
        U dr=couple.g(),pr=couple.g();int h=typ[t];
        int cd=-1,cg=-1,first=-1,last=-1,mid=-1;
        if(control){
            int nd=X[0].D.size();
            eligible.clear();for(int k=0;k<nd;k++)if(test.index(poss[h])<succ[h])eligible.push_back(k);
            if(!eligible.empty())cd=eligible[rankpick(dr,eligible.size())];
            for(int b:{1,0}){
                eligible.clear();
                for(int k=0;k<(int)X[0].P[b].size();k++)if(test.index(poss[b])<succ[b])eligible.push_back(k);
                if(!eligible.empty()){
                    cg=b;first=eligible.front();last=eligible.back();mid=eligible[rankpick(pr,eligible.size())];break;
                }
            }
        }
        for(int mode=0;mode<3;mode++){
            auto& A=X[mode];
            int dd=cd,hh=cg,pp=mode==0?first:mode==1?mid:last;
            if(!control){
                eligible.clear();
                for(int k=0;k<(int)A.D.size();k++)if(hit(A.D[k],t))eligible.push_back(k);
                if(!eligible.empty())dd=eligible[rankpick(dr,eligible.size())];
                for(int b:{1,0}){
                    eligible.clear();
                    for(int k=0;k<(int)A.P[b].size();k++)if(hit(t,A.P[b][k])) eligible.push_back(k);
                    if(!eligible.empty()){
                        hh=b;pp=mode==0?eligible.front():mode==1?eligible[rankpick(pr,eligible.size())]:eligible.back();break;
                    }
                }
            }
            A.step(t,h,dd,hh,pp);
        }
        if(control)for(int b:{0,1})for(int v=0;v<2;v++){
            auto &x=X[v].P[b],&y=X[v+1].P[b];assert(x.size()==y.size());
            for(size_t k=0;k<x.size();k++)assert(x[k]>=y[k]);
        }
    }
    for(int mode=0;mode<3;mode++){
        Stats s[3];auto& A=X[mode];int f=n/2;
        for(int i=0;i<n;i++){
            int e=A.exit_at[i];bool ok=e>=0;int w=(ok?e:n-1)-i;
            assert(w>=0);s[0].append(w,ok,n);if(typ[i])s[1].append(w,ok,n);
            if(i<n-f)s[2].append(min(w,f),ok&&w<=f,n);
        }
        assert(s[0].m+A.count()==n&&s[0].sm+s[0].su==A.area&&s[0].sq==A.age_area);
        os<<id<<','<<rep<<','<<variant<<','<<mode;
        for(auto &st:s)st.write(os);
        os<<'\n';
    }
}
int main(int argc,char **argv){
    gzFile f=gzopen(argc>1?argv[1]:"derived/graphs.gz","rb");assert(f);
    vector<G> g(4480);for(auto &a:g)a.load(f);assert(gzgetc(f)==-1&&gzeof(f));gzclose(f);
    vector<string> rows(g.size());
    #pragma omp parallel for schedule(dynamic)
    for(int j=0;j<(int)g.size();j++){
        ostringstream o;for(int v=0;v<5;v++)for(int k=0;k<(v==0?8:1);k++)run(g[j],j,k,v,o);
        rows[j]=o.str();
    }
    cout<<"id,rep,variant,mode";
    for(string k:{"all","hard","equal"}) for(string t:{"n","m","sm","su","e4","sq","late"})cout<<','<<k<<'_'<<t;
    cout<<'\n';for(auto& line:rows)cout<<line;
}
