#pragma once
// Static integer index. C++17. Each array of steps is immutable after construction.
// Ray 0 = A (positive), 1 = B (negative), 2 = C (pleccative). Zero has ray 0.
#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>
#include <vector>
#include <limits>
#include <cstddef>

namespace plec {
using Int=std::int64_t;
constexpr Int limit=Int(1)<<60;
struct Point {
    int ray=0;
    Int length=0;
};
inline bool operator==(Point a, Point b) {
    return a.length==b.length && (a.length==0 || a.ray==b.ray);
}
using Word=std::vector<Point>;
struct Query { int left, right; Point initial{}; };
inline Point combine(Point a,Point b) {
    if (a.ray==b.ray) return {a.ray,a.length+b.length};
    if (a.length>b.length) return {a.ray,a.length-b.length};
    if (b.length>a.length) return {b.ray,b.length-a.length};
    return {};
}
inline Point replay(const Word& w,Query q) {
    auto y=q.initial;
    for (int i=q.left;i<q.right;++i) y=combine(y,w[i]);
    return y.length?y:Point{};
}
class Index {
    struct Node {
        Int hi,offset;
        int stamp,parent,sgn;
    };
    int n,base;
    bool direct=false;
    Word w;
    using Triple=std::array<Int,3>;
    std::vector<Triple> H,minimum;
    std::vector<Node> c;
    std::vector<int> start,stop,top,pos,chain;
    struct Budget {};
    int first_below(int ray,int a,int b,Int threshold,int p,int l,int r) const {
        if (r<=a || b<=l || minimum[p][ray]>=threshold) return 0;
        if (r-l==1) return l;
        int m=(l+r)/2;
        int j=first_below(ray,a,b,threshold,2*p,l,m);
        if (j) return j;
        return first_below(ray,a,b,threshold,2*p+1,m,r);
    }
    int locate(int i,Int x,bool strictly_after=false) const {
        int l=start[i],r=stop[i];
        while(l<r){
            int mid=l+(r-l)/2;
            if(c[mid].hi<x || (strictly_after && c[mid].hi==x))l=mid+1;
            else r=mid;
        }
        return l;
    }
    int climb(int u,int right) const {
        while(true) {
            int t=top[u];
            if(c[t].stamp>right) {
                int a=pos[u],b=pos[t];
                while(a+1<b) {
                    int mid=a+(b-a)/2;
                    if(c[chain[mid]].stamp>right)b=mid;
                    else a=mid;
                }
                return chain[a];
            }
            int p=c[t].parent;
            if(!p || c[p].stamp>right)return t;
            u=p;
        }
    }
    void paths() {
        int k=int(c.size())-1;
        std::vector<int> count(k+1,1),heavy(k+1);
        for(int i=k;i>=1;--i){
            int p=c[i].parent;
            if(!p)continue;
            count[p]+=count[i];
            if(!heavy[p] || count[i]>count[heavy[p]])heavy[p]=i;
        }
        top.resize(k+1);pos.resize(k+1);chain.reserve(k);
        for(int i=1;i<=k;++i) if(!heavy[i]){
            int u=i,bottom=int(chain.size());
            while(true){
                pos[u]=int(chain.size());chain.push_back(u);
                int p=c[u].parent;
                if(!p || heavy[p]!=u)break;
                u=p;
            }
            for(int j=bottom;j<int(chain.size());++j) top[chain[j]]=u;
        }
    }
    void build(int max_cells) {
        H.resize(n+1); start.resize(n+1); stop.resize(n+1);
        std::vector<std::array<int,3>> down(n+1);
        for(int i=1;i<=n;++i)for(int r=0;r<3;++r)
            H[i][r]=H[i-1][r]+(r==w[i-1].ray?w[i-1].length:-w[i-1].length);
        for(int r=0;r<3;++r){
            std::vector<int> stack;
            for(int j=n;j>=0;--j){
                while(!stack.empty() && H[stack.back()][r]>=H[j][r])stack.pop_back();
                down[j][r]=stack.empty()?0:stack.back();
                stack.push_back(j);
            }
        }
        c.push_back({0,0,n+1,0,1});
        auto push=[&](int stamp,Int high,int parent,Int D){
            if(int(c.size())>max_cells)throw Budget{};
            int sign=parent ? -c[parent].sgn : 1;
            Int offset=parent ? c[parent].offset+c[parent].sgn*D : 0;
            c.push_back({high,offset,stamp,parent,sign});
        };
        for(int i=n;i>0;--i){
            Int cap=w[i-1].length,L=0;
            int s=w[i-1].ray;
            start[i]=int(c.size());
            for(int j=down[i][s];j && L<cap;j=down[j][s]){
                Int D=H[i][s]-H[j][s],U=std::min(cap,D);
                Int lo=D-U, hi=D-L;
                int a=lo?locate(j,lo,true):start[j],b=a;
                while(c[b].hi<hi)++b;
                for(int p=b;p>=a;--p){
                    Int lower=p==start[j]?0:c[p-1].hi;
                    push(i,std::min(U,D-lower),p,D);
                }
                L=U;
            }
            if(L<cap)push(i,cap,0,0);
            stop[i]=int(c.size());
        }
        paths();
        base=1;
        while(base<n+1)base*=2;
        minimum.resize(2*base,{limit+1,limit+1,limit+1});
        for(int i=0;i<=n;++i)minimum[base+i]=H[i];
        for(int i=base-1;i>0;--i)
            for(int r=0;r<3;++r)
                minimum[i][r]=std::min(minimum[2*i][r],minimum[2*i+1][r]);
    }
    void clear_tables() {
        std::vector<Node>().swap(c);
        std::vector<Triple>().swap(H);std::vector<Triple>().swap(minimum);
        for(auto p:{&top,&pos,&chain,&start,&stop})std::vector<int>().swap(*p);
    }
public:
    explicit Index(const Word& word,int max_cells=1000000):n(0),base(0),w(word) {
        if(word.size()>=(1u<<28) || max_cells<0 || max_cells>=(1<<30))
            throw std::invalid_argument("Index length or cell limit is outside supported range");
        n=int(word.size());
        Int mass=0;
        for(auto step:w){
            if(step.ray<0||step.ray>=3||step.length<=0||step.length>limit-mass)
                throw std::invalid_argument("Use valid rays, positive steps and total mass <= 2^60");
            mass+=step.length;
        }
        try {build(max_cells);}
        catch(const Budget&) {direct=true;clear_tables();}
    }
    bool fallback()const{return direct;}
    int cells()const{return direct?0:int(c.size())-1;}
    // Capacity payload only. This excludes temporaries and allocator metadata.
    std::size_t payload()const {
        return w.capacity()*sizeof(Point)+c.capacity()*sizeof(Node)
          +(minimum.capacity()+H.capacity())*sizeof(Triple)
          +(start.capacity()+stop.capacity()+top.capacity()+pos.capacity()+chain.capacity())*sizeof(int);
    }
    Point query(Query q)const {
        if(q.left<0 || q.left>q.right || q.right>n || q.initial.length<0 ||
           q.initial.length>limit || q.initial.ray<0 || q.initial.ray>2)
            throw std::invalid_argument("Invalid query or incoming value");
        if(q.left==q.right)return q.initial.length?q.initial:Point{};
        if(direct)return replay(w,q);
        int i;
        Int x=q.initial.length;
        if(x==0){
            i=q.left+1;
            x=w[i-1].length;
        } else {
            int r=q.initial.ray;
            Int threshold=H[q.left][r]-x;
            i=first_below(r,q.left+1,q.right+1,threshold,1,0,base);
            if(!i){
                Int y=H[q.right][r]-threshold;
                return y?Point{r,y}:Point{};
            }
            x=threshold-H[i][r];
        }
        int u=locate(i,x);
        int v=climb(u,q.right);
        i=c[v].stamp;
        int r=w[i-1].ray;
        Int y=c[v].sgn*(c[u].sgn*x+c[u].offset-c[v].offset);
        y+=H[q.right][r]-H[i][r];
        return y?Point{r,y}:Point{};
    }
};
} // namespace plec
