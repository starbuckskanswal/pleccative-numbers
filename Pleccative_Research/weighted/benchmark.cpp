#include "fold_index.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <utility>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace plec;
using Clock=std::chrono::steady_clock;
using std::vector;
using std::string;
using U64=std::uint64_t;

double elapsed(Clock::time_point start){
    return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
}
void require(bool ok){
    if(!ok)throw std::logic_error("A native cross-check failed");
}
Word make_word(const string& name,int n,U64 seed){
    std::mt19937_64 rng(seed);
    Word w;w.reserve(n);
    for(int i=0;i<n;++i) {
        int r=int(rng()%3);
        Int x=1;
        if(name=="bounded")x=1+Int(rng()%16);
        else if(name=="mixed")x=1+Int(rng()%1000000000u);
        else if(name=="rising") {
            if(i>0)r=(w.back().ray+1+int(rng()%2))%3;
            x=(Int(1)<<31)+i;
        } else if(name=="sharp") {
            r=i%3; x=Int(1)<<(n-1-i);
        } else throw std::logic_error("Unknown workload");
        w.push_back({r,x});
    }
    return w;
}
vector<Query> make_queries(int n,int count,Int maxmag,U64 seed,bool short_batch){
    std::mt19937_64 rng(seed);
    vector<Query> qs;qs.reserve(count);
    for(int i=0;i<count;++i){
        int a=int(rng()%(n+1)),b=int(rng()%(n+1));
        if(short_batch){a=int(rng()%(n-15));b=a+16;}
        if(a>b)std::swap(a,b);
        Point p{};
        if(i%2)p={int(rng()%3),1+Int(rng()%maxmag)};
        qs.push_back({a,b,p});
    }
    return qs;
}

void check_native(){
    U64 tested=0;
    for(int n=0;n<=5;++n){
        int size=1;
        for(int j=0;j<n;++j)size*=6;
        for(int tag=0;tag<size;++tag){
            Word w;
            int h=tag;
            for(int i=0;i<n;++i,h/=6)w.push_back({(h%6)/2,1+h%2});
            Index tree(w);
            for(int a=0;a<=n;++a)for(int b=a;b<=n;++b)
                for(int k=0;k<10;++k) {
                    Query q{a,b,k?Point{(k-1)%3,(k-1)/3+1}:Point{}};
                    require(tree.query(q)==replay(w,q));++tested;
                }
        }
    }
    for(int n=2;n<=22;++n){
        auto w=make_word("sharp",n,1);
        Index tree(w);
        int a=0,b=1;
        for(int j=0;j<n+4;++j){int t=a+b;a=b;b=t;}
        require(tree.cells()==a-3-n);
        for(const auto& q:make_queries(n,400,w.front().length,313+n,false)){
            require(tree.query(q)==replay(w,q));++tested;
        }
    }
    auto w=make_word("sharp",32,1);
    Index fallback(w,1000);
    require(fallback.fallback());
    for(const auto& q:make_queries(32,500,w.front().length,613,false)){
        require(fallback.query(q)==replay(w,q));++tested;
    }
    for(auto name:{"bounded","mixed","rising"}){
        for(int n:{5,23,100,450}){
            auto v=make_word(name,n,893+n);
            Index ix(v);
            for(const auto& q:make_queries(n,1500,limit,151+n,false)){
                require(ix.query(q)==replay(v,q));++tested;
            }
        }
    }
    Word near={{0,limit-1},{1,1}};
    Index lg(near);
    for(int r=0;r<3;++r){
        Query q{0,2,{r,limit}};
        require(lg.query(q)==replay(near,q));++tested;
    }
    std::cout<<"Native replay checks passed: "<<tested<<"\n";
}

void run(const string& name,int n,bool short_batch,int qcount,int reps,int workers,U64 seed){
    auto word=make_word(name,n,seed);
    Int maxmag=0;
    for(auto x:word)maxmag=std::max(maxmag,x.length);
    auto qs=make_queries(n,qcount,maxmag,seed+541,short_batch);
    U64 letters=0;
    for(auto q:qs)letters+=q.right-q.left;
    vector<Point> reference(qcount),out(qcount);
    for(int j=0;j<qcount;++j)reference[j]=replay(word,qs[j]);
    auto checksum=[&](){
        U64 v=0;
        for(int j=0;j<qcount;++j){
            require(out[j]==reference[j]);
            v+=U64(j+1)*(3*U64(out[j].length)+out[j].ray);
        }
        return v;
    };
    int actual=1;
#ifdef _OPENMP
    omp_set_dynamic(0);
    #pragma omp parallel num_threads(workers)
    {
        #pragma omp single
        actual=omp_get_num_threads();
    }
#else
    (void)workers;
#endif
    for(int rep=0;rep<=reps;++rep){
        auto t=Clock::now();
        Index tree(word,2000000);
        double build=elapsed(t);
        require(!tree.fallback());
        double measure[4]={};
        U64 sum=0;
        for(int k=0;k<4;++k){
            int mode=(k+rep)%4;
            t=Clock::now();
            if(mode==0){
                for(int j=0;j<qcount;++j)out[j]=replay(word,qs[j]);
            }else if(mode==1){
                for(int j=0;j<qcount;++j)out[j]=tree.query(qs[j]);
            }else if(mode==2){
#ifdef _OPENMP
                #pragma omp parallel for num_threads(workers) schedule(static)
#endif
                for(int j=0;j<qcount;++j)out[j]=tree.query(qs[j]);
            }else{
#ifdef _OPENMP
                #pragma omp parallel for num_threads(workers) schedule(static)
#endif
                for(int j=0;j<qcount;++j)out[j]=replay(word,qs[j]);
            }
            measure[mode]=elapsed(t);
            sum=checksum();
        }
        if(rep==0)continue;
        std::cout<<name<<','<<(short_batch?"short":"random")<<','<<n<<','<<qcount<<','<<seed<<','
          <<letters<<','<<tree.cells()<<','<<tree.payload()<<','<<actual<<','<<rep<<','
          <<std::fixed<<std::setprecision(6)<<build<<','<<measure[0]<<','<<measure[1]<<','<<measure[2]<<','<<measure[3]<<','<<sum<<'\n'<<std::flush;
    }
}

int main(int argc,char**argv){
    try {
        if(argc>1 && string(argv[1])=="--check"){check_native();return 0;}
        int threads=argc>1?std::stoi(argv[1]):4;
        int reps=argc>2?std::stoi(argv[2]):5;
        int qs=argc>3?std::stoi(argv[3]):16384;
        if(threads<1 || threads>256 || reps<1 || reps>1000 || qs<1 || qs>100000000)
            throw std::invalid_argument("Use benchmark [threads] [repetitions] [queries]");
        std::cout<<"word,batch,n,queries,seed,letters,cells,payload_bytes,workers,rep,build_ms,replay_ms,index_ms,parallel_ms,parallel_replay_ms,checksum\n";
        run("bounded",32768,false,qs,reps,threads,78231);
        run("bounded",32768,true,qs,reps,threads,78231);
        run("mixed",1536,false,qs,reps,threads,41789);
        run("rising",32768,false,qs,reps,threads,11639);
        run("sharp",24,false,qs,reps,threads,11037);
    } catch(const std::exception& e){
        std::cerr<<e.what()<<'\n';return 1;
    }
    return 0;
}
