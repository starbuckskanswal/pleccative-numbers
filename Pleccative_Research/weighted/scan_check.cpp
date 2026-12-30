#include "run_scan.hpp"
#include <iostream>
#include <random>
#include <stdexcept>
using namespace plec;
static void require(bool ok){if(!ok)throw std::logic_error("scan mismatch");}
int main(){
    std::mt19937_64 gen(331920);
    long long checks=0;
    for(int trial=0;trial<360;++trial){
        int runs=int(gen()%25);
        Word word;
        Int size=5;
        int last=-1;
        for(int k=0;k<runs;++k){
            int r=(last+1+int(gen()%2))%3;
            last=r;
            size+=Int(gen()%4);
            int terms=1+int(gen()%5);
            Int remaining=size;
            for(int j=terms-1;j>0;--j){
                Int piece=1+Int(gen()%(remaining-j));
                remaining-=piece;
                word.push_back({r,piece});
            }
            word.push_back({r,remaining});
        }
        RunScan table(word,4);
        auto pref=table.all_prefixes(4);
        for(int l=0;l<=int(word.size());++l){
            Point result{};
            for(int r=l;r<=int(word.size());++r){
                if(r>l)result=combine(result,word[r-1]);
                require(table.query(l,r)==result);
                if(l==0)require(pref[r]==result);
                ++checks;
            }
        }
    }
    Word longword;
    for(int j=0;j<100003;++j)longword.push_back({(j/3)%3,(Int(1)<<30)+j});
    // Keep the final run as long as the preceding one.
    longword.back().length*=4;
    auto P=RunScan(longword,4).all_prefixes(4);
    Point s{};
    for(int j=0;j<int(longword.size());++j){
        s=combine(s,longword[j]);
        require(P[j+1]==s);
        ++checks;
    }
    bool rejected=false;
    try{RunScan invalid({{0,3},{0,2},{1,4}},4);}
    catch(const std::invalid_argument&){rejected=true;}
    require(rejected);
    std::cout<<"Run scan checks passed: "<<checks<<"; decreasing totals rejected.\n";
}
