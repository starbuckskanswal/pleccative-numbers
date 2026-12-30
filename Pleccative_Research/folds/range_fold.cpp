// Static interval queries for the exact left fold of a three-ray unit word.
// Indices are zero-based. Each occurrence is 0 (plus), 1 (bar) or 2 (minus).
// g++ -O3 -std=c++17 -fopenmp range_fold.cpp -o range_fold
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace std;
using Word=vector<unsigned char>;
using Range=pair<int,int>;
using Clock=chrono::steady_clock;
double since(Clock::time_point t){
    return chrono::duration<double,milli>(Clock::now()-t).count();
}
// Internal output encoding 3*m+s for a nonzero value and 0 for the origin.
int replay(const Word& x,int l,int r){
    int m=0, s=0;
    for(int i=l;i<r;++i){
        if(m==0) s=x[i];
        m+=(x[i]==s?1:-1);
    }
    return m?3*m+s:0;
}
struct Index{
    int n,inf;
    Word x;
    vector<array<int,3>> h;
    vector<int> parent, pos, last, chain;
    vector<vector<int>> jump;
    Index(const Word& word,bool doubling){
        if(word.size()>500000000) throw length_error("word too long for 32-bit encoding");
        n=int(word.size()); inf=n+1; x=word;
        h.resize(n+1); h[0]={0,0,0};
        for(int i=0;i<n;i++){
            if(x[i]>2) throw invalid_argument("invalid ray");
            for(int s=0;s<3;s++) h[i+1][s]=h[i][s]+(x[i]==s?1:-1);
        }
        parent.assign(n+2,inf);
        {
            vector<array<int,3>> next(2*n+1,{inf,inf,inf});
            for(int i=n;i>=0;i--){
                if(i<n) parent[i]=next[n+h[i][x[i]]][x[i]];
                for(int s=0;s<3;s++) next[n+h[i][s]][s]=i;
            }
        }
        if(doubling){
            jump.emplace_back(move(parent));
            for(int step=2;step<=n;step*=2){
                int k=int(jump.size());
                jump.emplace_back(n+2);
                for(int i=0;i<=inf;i++) jump[k][i]=jump[k-1][jump[k-1][i]];
            }
        }else{
            vector<int> size(n+2,1), heavy(n+2,-1);
            for(int i=0;i<=n;i++){
                int p=parent[i]; size[p]+=size[i];
                if(heavy[p]==-1 || size[i]>size[heavy[p]]) heavy[p]=i;
            }
            pos.resize(n+2); last.resize(n+2); chain.reserve(n+2);
            for(int i=0;i<=inf;i++) if(heavy[i]<0){
                int begin=int(chain.size()), v=i;
                for(;;){
                    pos[v]=int(chain.size()); chain.push_back(v);
                    if(v==inf || heavy[parent[v]]!=v) break;
                    v=parent[v];
                }
                for(int j=begin;j<int(chain.size());j++) last[chain[j]]=int(chain.size())-1;
            }
        }
    }
    size_t payload() const {
        size_t bytes=x.size()+sizeof(h[0])*h.size();
        if(jump.empty()) return bytes+sizeof(int)*(parent.size()+pos.size()+last.size()+chain.size());
        return bytes+sizeof(int)*jump.size()*(n+2);
    }
    int query(int l,int r) const{
        if(l<0 || r<l || r>n) throw out_of_range("invalid interval");
        int u=l;
        if(jump.empty()){
            while(true){
                int top=chain[last[u]];
                if(top>r){
                    u=*(upper_bound(chain.begin()+pos[u],chain.begin()+last[u]+1,r)-1);
                    break;
                }
                if(parent[top]>r){u=top;break;}
                u=parent[top];
            }
        }else{
            for(int k=int(jump.size())-1;k>=0;--k){
                int v=jump[k][u]; if(v<=r) u=v;
            }
        }
        if(u==r) return 0;
        int s=x[u]; return 3*(h[r][s]-h[u][s])+s;
    }
};
void check(){
    long long words=0, ranges=0;
    for(int n=0,power=1;n<=10;n++,power*=3){
        for(int code=0;code<power;code++){
            int c=code; Word x(n);
            for(auto& a:x){a=c%3;c/=3;}
            Index a(x,false),b(x,true); words++;
            for(int l=0;l<=n;l++) for(int r=l;r<=n;r++){
                int v=replay(x,l,r);
                if(v!=a.query(l,r)||v!=b.query(l,r)) throw logic_error("mismatch");
                ranges++;
            }
        }
    }
    cout<<"words="<<words<<" intervals="<<ranges<<" both indices match replay\n";
}
double middle(vector<double> t){sort(t.begin(),t.end());return t[t.size()/2];}
void bench(){
    constexpr int n=65536,q=8192,reps=5;
    vector<int> team={1};
#ifdef _OPENMP
    omp_set_dynamic(0);
    int count=0;
    #pragma omp parallel num_threads(4)
    {
        #pragma omp single
        count=omp_get_num_threads();
    }
    if(count==4)team.push_back(4);
#endif
    cout<<fixed<<setprecision(6);
    cout<<"family,unit_length,queries,method,threads,index_bytes,build_ms,batch_ms,t1,t2,t3,t4,t5,checksum\n";
    for(int f=0;f<3;f++){
        string name=vector<string>{"uniform","cyclic","single"}[f];
        Word x(n); mt19937 g(2026);
        for(int i=0;i<n;i++){
            uint32_t z; do{z=g();}while(z==UINT32_MAX);
            x[i]=(f==0?z%3:f==1?i%3:0);
        }
        vector<double> builds[2]; size_t bytes[2]={};
        for(int k=0;k<2;k++)for(int j=-1;j<reps;j++){
            auto t=Clock::now();Index idx(x,k==1);double build=since(t);
            if(j>=0)builds[k].push_back(build);
            bytes[k]=idx.payload();
            if(idx.query(0,n)!=replay(x,0,n)) throw logic_error("build mismatch");
        }
        Index heavy(x,false), lift(x,true);
        for(int len:{16,256,4096,16384}){
            mt19937 offsets(9173+len);vector<Range> ranges(q);vector<int> truth(q), out(q);
            for(int i=0;i<q;i++){
                int l=offsets()%(n-len+1);ranges[i]={l,l+len}; truth[i]=replay(x,l,l+len);
            }
            for(int threads:team){
                vector<double> times[3];
                for(int rep=-1;rep<reps;rep++)for(int a=0;a<3;a++){
                    int k=(rep+1+a)%3;
                    auto t=Clock::now();
                    #pragma omp parallel for schedule(static) num_threads(threads)
                    for(int j=0;j<q;j++){
                        auto [l,r]=ranges[j];
                        out[j]=k==0?replay(x,l,r):k==1?heavy.query(l,r):lift.query(l,r);
                    }
                    double ms=since(t);
                    if(out!=truth) throw logic_error("batch mismatch");
                    if(rep>=0)times[k].push_back(ms);
                }
                uint64_t sum=0;for(int a:truth)sum+=a;
                for(int k=0;k<3;k++){
                    cout<<name<<","<<len<<","<<q<<","<<vector<string>{"replay","paths","doubling"}[k]<<","<<threads<<","
                        <<(k?bytes[k-1]:0)<<","<<(k?middle(builds[k-1]):0)<<","<<middle(times[k]);
                    for(double v:times[k])cout<<","<<v;
                    cout<<","<<sum<<"\n";
                }
            }
        }
    }
}
int main(int argc,char** argv){
    if(argc==1)check();
    else if(argc==2 && string(argv[1])=="--bench")bench();
    else return 2;
}
