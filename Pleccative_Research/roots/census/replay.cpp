/* Direct verification of the nine-leaf experiment. Standard C++17.
   The Python auditor supplies cases with a checked fixed-point error bound.
   This enumerator does not group by output, recover any tree by backtracking,
   or use the Python tree ordering. The least label goes to the first child. */
#include <iostream>
#include <vector>
#include <array>
#include <cstdint>
#include <algorithm>
#include <cstdlib>
using namespace std;
using I=int64_t;
struct Point { I r; int i; };
int main(){
    const int full=511, N=2027025;
    vector<vector<Point>> tab(full);
    vector<int> count(N,0);
    I error;
    while(cin>>error){
        for(int j=0;j<9;++j){
            I x;
            if(!(cin>>x) || x<0) return 3;
            tab[1<<j]={{x,j%3}};
        }
        int k=0,hits=0;
        for(int m=1;m<=full;++m){
            if(!(m&(m-1)))continue;
            if(m!=full) tab[m].clear();
            for(int b=(m-1)&m;b;b=(b-1)&m){
                if(b&(m&-m))continue;
                for(auto x:tab[m^b])for(auto y:tab[b]){
                    I mag=x.i==y.i? x.r+y.r : abs(x.r-y.r);
                    if(m==full){
                        if(k>=N)return 4;
                        int z=(mag<=error);
                        count[k++]+=z;
                        hits+=z;
                    } else tab[m].push_back({mag,x.r>y.r?x.i:y.i});
                }
            }
        }
        if(k!=N) return 5;
        cout<<hits<<'\n';
    }
    vector<int> hist(*max_element(count.begin(),count.end())+1);
    for(int a:count)++hist[a];
    for(size_t j=0;j<hist.size();++j) if(hist[j])cout<<j<<' '<<hist[j]<<'\n';
}
