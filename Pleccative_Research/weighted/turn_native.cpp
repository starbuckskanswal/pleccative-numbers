#include "turn_scan.hpp"
#include <iostream>
#include <random>
using namespace plec;
static void test(const Word& w,int p){
    // Literal signed proposal, classified by comparison to every true prefix.
    std::vector<Point> expected(w.size()+1);
    bool exact=true;
    int prev=-1,current=-1;
    Int z=0;
    for(std::size_t j=0;j<w.size();++j){
        auto v=w[j];
        expected[j+1]=combine(expected[j],v);
        if(v.ray!=current){
            prev=current;
            current=v.ray;
            z=-z;
        }
        z+=v.length;
        Point guess=z>0?Point{current,z}:(z<0?Point{prev,-z}:Point{});
        if(!(guess==expected[j+1]))exact=false;
    }
    auto r=checked_prefixes(w,p);
    if(r.used_scan!=exact||r.values!=expected)throw std::logic_error("Bad prefix or decision");
}
int main(){
    int cases=0;
    for(int n=0;n<=6;++n){
        int m=1;
        for(int j=0;j<n;++j)m*=6;
        for(int tag=0;tag<m;++tag){
            Word w;
            int t=tag;
            for(int j=0;j<n;++j,t/=6)w.push_back({(t%6)/2,1+t%2});
            test(w,4);
            ++cases;
        }
    }
    std::mt19937_64 rng(4421);
    for(int t=0;t<240;++t){
        Word w;
        int n=1+int(rng()%2000);
        for(int j=0;j<n;++j)w.push_back({int(rng()%(2+t%2)),1+Int(rng()%1000000)});
        for(int p:{1,3,4}){
            test(w,p);
            ++cases;
        }
    }
    std::cout<<"Checked prefix decisions and output vectors: "<<cases<<"\n";
}
