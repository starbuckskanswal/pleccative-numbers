/* Independent enumeration for the unrestricted upper bound.
   Compile with g++ -std=c++17 -O3 recheck.cpp -o recheck.
   No subtree histogram compression, no Hamiltonian path optimization.
*/
#include <iostream>
#include <array>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <map>
using namespace std;

struct Node { int l,r,n; };
vector<Node> nodes;
vector<int> levels[10];
int out[64][64],zero_ok[64][64];

void require(bool value){
    if(!value)throw runtime_error("certificate mismatch");
}
void prepare(){
    // Bits 0,1,2 denote positive orientations. Bits 3,4,5 denote negative ones.
    for(int a=1;a<64;a++)for(int b=1;b<64;b++){
        out[a][b]=a&b;
        for(int i=0;i<6;i++)for(int j=0;j<6;j++)
            if((a>>i&1)&&(b>>j&1)&&(i/3!=j/3)&&(i%3!=j%3)){
                out[a][b]|=(1<<i)|(1<<j);
                zero_ok[a][b]=1;
            }
    }
    for(int i=0;i<3;i++){
        levels[1].push_back(i);
        nodes.push_back({-1,-1,1});
    }
    for(int n=2;n<=9;n++)for(int k=1;k<=n/2;k++)
        for(int i:levels[k])for(int j:levels[n-k]){
            if(k==n-k && i>j)continue;
            levels[n].push_back(int(nodes.size()));
            nodes.push_back({i,j,n});
        }
}
int state(int id,int word){
    if(id<3)return 1<<(id+3*(word&1));
    auto r=nodes[id];
    return out[state(r.l,word)][state(r.r,word>>nodes[r.l].n)];
}
int spanning(const vector<int>& words){
    // Kruskal's algorithm on the complete graph of the nine leaf positions.
    vector<array<int,3>> edges;
    for(int i=0;i<9;i++)for(int j=0;j<i;j++){
        int weight=0;
        for(int w:words)weight+=((w>>i)^(w>>j))&1;
        edges.push_back({weight,i,j});
    }
    sort(edges.rbegin(),edges.rend());
    int labels[]={0,1,2,3,4,5,6,7,8};
    int sum=0;
    for(auto e:edges){
        int u=labels[e[1]],v=labels[e[2]];
        if(u==v)continue;
        for(int &c:labels)if(c==v)c=u;
        sum+=e[0];
    }
    return sum;
}
#ifndef PLECCATIVE_GROUPS
int main(){
    prepare();
    int total=0;
    for(int n=2;n<=9;n++){
        map<int,int> freq;
        int top=0,refined=0;
        for(auto id:levels[n]){
            auto r=nodes[id];
            vector<int> words;
            for(int w=0;w<(1<<(n-1));w++){
                // Fix the last sign instead of the first.
                if(zero_ok[state(r.l,w)][state(r.r,w>>nodes[r.l].n)])words.push_back(w);
            }
            int z=int(words.size()),upper=(n-1)*z;
            freq[z]++;
            if(n==9 && z>=26){
                refined++;
                upper=spanning(words);
            }
            top=max(top,upper);
        }
        cout<<"n="<<n<<" trees="<<levels[n].size()<<" max_forms="<<freq.rbegin()->first
            <<" bound="<<top<<" refined="<<refined<<"\n";
        if(n==9){
            require(levels[n].size()==232947 && refined==174 && top==201);
            for(auto kv:freq)cout<<kv.first<<" "<<kv.second<<"\n";
        }
        total=max(total,top);
    }
    require(total==201);
}
#endif
