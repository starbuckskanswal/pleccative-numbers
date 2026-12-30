#include "run_scan.hpp"
#include "turn_scan.hpp"
#include <chrono>
#include <iostream>
#include <iomanip>
#include <random>
#include <utility>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace plec;
using Clock=std::chrono::steady_clock;

static int actual_workers(int request){
    int out=1;
#ifdef _OPENMP
    omp_set_dynamic(0);
    #pragma omp parallel num_threads(request)
    {
        #pragma omp single
        out=omp_get_num_threads();
    }
#else
    (void)request;
#endif
    return out;
}

// Each run has three letters and total 2^24 + floor(run_number / 2).
static Word input(int runs){
    Word w;
    w.reserve(3*runs);
    std::mt19937_64 gen(51591);
    int ray=0;
    for(int j=0;j<runs;++j){
        if(j)ray=(ray+1+int(gen()%2))%3;
        Int x=(1<<24)+j/2;
        Int a=1+Int(gen()%(x-2));
        Int b=1+Int(gen()%(x-a-1));
        w.push_back({ray,a});
        w.push_back({ray,b});
        w.push_back({ray,x-a-b});
    }
    return w;
}
static std::vector<Point> serial(const Word& w){
    std::vector<Point> out(w.size()+1);
    for(std::size_t i=0;i<w.size();++i)out[i+1]=combine(out[i],w[i]);
    return out;
}
static std::vector<Point> scan(const Word& w,int workers){
    return RunScan(w,workers).all_prefixes(workers);
}
static std::vector<Point> turns(const Word& w,int workers){
    auto x=checked_prefixes(w,workers);
    if(!x.used_scan)throw std::logic_error("unexpected fallback");
    return std::move(x.values);
}
int main(int argc,char** argv){
    int workers=argc>1?std::stoi(argv[1]):4;
    int reps=argc>2?std::stoi(argv[2]):10;
    if(workers<1||workers>256||reps<1||reps>1000)return 1;
    int actual=actual_workers(workers);
    std::cout<<"steps,runs,seed,workers,rep,serial_ms,scan1_ms,scan_p_ms,turn1_ms,turn_p_ms\n";
    for(int runs:{8192,131072}){
        auto w=input(runs);
        auto reference=serial(w);
        for(int rep=0;rep<=reps;++rep){
            double t[5]={};
            for(int k=0;k<5;++k){
                int mode=(rep+k)%5;
                auto start=Clock::now();
                auto p=mode>=3?turns(w,mode==3?1:workers):
                       (mode?scan(w,mode==1?1:workers):serial(w));
                t[mode]=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
                if(p!=reference)throw std::logic_error("scan result mismatch");
            }
            if(rep)std::cout<<w.size()<<','<<runs<<",51591,"<<actual<<','<<rep<<','
                <<std::fixed<<std::setprecision(6)<<t[0]<<','<<t[1]<<','<<t[2]<<','<<t[3]<<','<<t[4]<<'\n'<<std::flush;
        }
    }
}
