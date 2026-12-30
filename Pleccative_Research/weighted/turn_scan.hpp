#pragma once
// Exact all-prefix values with a checked parallel pass and sequential fallback.
// This checks prefixes starting at zero only. It is not an arbitrary-interval test.
#include "fold_index.hpp"
#include <utility>
namespace plec {
struct PrefixReport {bool used_scan; std::vector<Point> values;};

inline PrefixReport checked_prefixes(const Word& w,int workers=1){
    if(w.size()>=(1u<<28)||workers<1||workers>256)
        throw std::invalid_argument("Word or worker count out of range");
    int n=int(w.size());
    struct Transfer {Int mass=0, b=0; int sign=1, prev=-1;};
    std::vector<Transfer> part(workers+1);
    auto cut=[&](int k){return int(Int(k)*n/workers);};
    int invalid=0;
#ifdef _OPENMP
    #pragma omp parallel for num_threads(workers) schedule(static) reduction(|:invalid)
#endif
    for(int k=0;k<workers;++k){
        Transfer p;
        for(int j=cut(k),stop=cut(k+1);j<stop;++j){
            auto v=w[j];
            if(v.ray<0||v.ray>2||v.length<=0||v.length>limit-p.mass){
                invalid=1;break;
            }
            p.mass+=v.length;
            if(j&&v.ray!=w[j-1].ray){
                p.sign=-p.sign;
                p.b=-p.b;
                p.prev=w[j-1].ray;
            }
            p.b+=v.length;
        }
        part[k+1]=p;
    }
    if(invalid)throw std::invalid_argument("Bad ray, length or mass");
    // P is the requested worker count. Compose P summaries serially.
    for(int k=1;k<=workers;++k){
        auto &t=part[k];
        auto &u=part[k-1];
        t.mass+=u.mass;
        if(t.mass>limit)throw std::invalid_argument("Total mass above 2^60");
        t.b+=t.sign*u.b;
        if(t.prev==-1)t.prev=u.prev;
    }
    std::vector<Point> out(n+1);
    int failed=0;
#ifdef _OPENMP
    #pragma omp parallel for num_threads(workers) schedule(static) reduction(|:failed)
#endif
    for(int k=0;k<workers;++k){
        Int z=part[k].b;
        int prev=part[k].prev;
        for(int j=cut(k),stop=cut(k+1);j<stop;++j){
            auto v=w[j];
            if(j&&v.ray!=w[j-1].ray){
                if(z<0&&prev!=v.ray)failed=1;
                z=-z;
                prev=w[j-1].ray;
            }
            z+=v.length;
            out[j+1]=z>0?Point{v.ray,z}:(z<0?Point{prev,-z}:Point{});
        }
    }
    if(failed)for(int j=0;j<n;++j)out[j+1]=combine(out[j],w[j]);
    return {failed==0,std::move(out)};
}
} // plec
