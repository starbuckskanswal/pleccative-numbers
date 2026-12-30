#pragma once
// Parallel prefix scans for nondecreasing run totals. Queries start at zero.
// No chunk is reassociated. Consecutive identical rays must form one maximal run.
#include "fold_index.hpp"
namespace plec {
namespace detail {
struct Stats {
    Int total=0;
    int runs=0,begin=0;
    bool invalid=false;
};
inline Stats joined(Stats a,Stats b){
    return {std::min(limit+1,a.total+b.total),a.runs+b.runs,
            std::max(a.begin,b.begin),a.invalid||b.invalid};
}
inline Int joined(Int x,Int y){return x+y;}

// Exclusive scan on padded leaves, followed by an inclusive step at each leaf.
template<class T,class Getter>
std::vector<T> prefix(int n,int workers,Getter get){
    int m=1;
    while(m<n)m<<=1;
    std::vector<T> a(2*m);
    std::vector<T> result(n+1);
#ifndef _OPENMP
    (void)workers;
#endif
#ifdef _OPENMP
    #pragma omp parallel num_threads(workers)
#endif
    {
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for(int j=0;j<n;++j)a[m+j]=get(j);
        for(int k=m/2;k>0;k/=2){
#ifdef _OPENMP
            #pragma omp for schedule(static)
#endif
            for(int j=k;j<2*k;++j)a[j]=joined(a[2*j],a[2*j+1]);
        }
#ifdef _OPENMP
        #pragma omp single
#endif
        {a[1]=T{};}
        for(int k=1;k<m;k*=2){
#ifdef _OPENMP
            #pragma omp for schedule(static)
#endif
            for(int j=k;j<2*k;++j){
                T left=a[2*j];
                a[2*j]=a[j];a[2*j+1]=joined(a[j],left);
            }
        }
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for(int j=0;j<n;++j)result[j+1]=joined(a[m+j],get(j));
    }
    return result;
}
} // detail

class RunScan {
    Word w;
    int n;
    std::vector<detail::Stats> stats;
    std::vector<Int> alt;
public:
    explicit RunScan(const Word& input,int workers=1):w(input),n(0){
        if(w.size()>=(1u<<28) || workers<1 || workers>256)
            throw std::invalid_argument("Word or thread count out of range");
        n=int(w.size());
        stats=detail::prefix<detail::Stats>(n,workers,[&](int i){
            bool fresh=i==0 || w[i-1].ray!=w[i].ray;
            bool bad=w[i].length<=0||w[i].length>limit||w[i].ray<0||w[i].ray>=3;
            return detail::Stats{bad?0:w[i].length,int(fresh),fresh?i:0,bad};
        });
        if(stats.back().invalid||stats.back().total>limit)
            throw std::invalid_argument("Use valid rays, positive steps and total mass <= 2^60");
        int bad=0;
#ifdef _OPENMP
        #pragma omp parallel for num_threads(workers) reduction(|:bad)
#endif
        for(int k=1;k<=n;++k){
            int j=stats[k].begin;
            if(j && (k==n||w[k-1].ray!=w[k].ray)){
                Int now=stats[k].total-stats[j].total;
                Int prev=stats[j].total-stats[stats[j].begin].total;
                if(now<prev)bad=1;
            }
        }
        if(bad)throw std::invalid_argument("Run totals decrease; use the general Index");
        alt=detail::prefix<Int>(n,workers,[&](int i){
            return stats[i+1].runs%2?w[i].length:-w[i].length;
        });
    }
    Point query(int left,int right)const {
        if(left<0||left>right||right>n)throw std::invalid_argument("Bad interval");
        if(left==right)return {};
        int j=stats[right].begin;
        if(j<=left)return {w[right-1].ray,stats[right].total-stats[left].total};
        Int y=alt[j]-alt[left];
        if(!(stats[j].runs%2))y=-y;
        return combine({w[j-1].ray,y},{w[right-1].ray,stats[right].total-stats[j].total});
    }
    std::vector<Point> all_prefixes(int workers=1)const{
        if(workers<1 || workers>256)throw std::invalid_argument("Bad worker count");
        std::vector<Point> results(n+1);
#ifdef _OPENMP
        #pragma omp parallel for num_threads(workers) schedule(static)
#endif
        for(int k=0;k<=n;++k)results[k]=query(0,k);
        return results;
    }
};
} // plec
