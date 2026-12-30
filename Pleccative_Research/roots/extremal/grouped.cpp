/* Direct order check. No path optimization or grouped edge matrices.
   g++ -O3 -std=c++17 grouped.cpp -o grouped
   The common six-bit tree generator is in recheck.cpp. */
#define PLECCATIVE_GROUPS
#include "recheck.cpp"
#include <set>
#include <tuple>

struct Entry { int word,erase,fee; };
struct Row { int trees=0, raw=0, high=0, orders=0, bound=0; };
struct Part { int a=-1,b=-1,c=-1,d=-1; };
int colours[9];

void leaves(int id,int offset) {
    if(id<3){ colours[offset]=id; return; }
    Node r=nodes[id];
    leaves(r.l,offset);
    leaves(r.r,offset+nodes[r.l].n);
}
void inspect(int id,int pos,int parent,Part& part) {
    Node r=nodes[id];
    if(r.n<3)return;
    if(r.n==3){
        require(nodes[r.l].n==1 && nodes[r.r].n==2);
        int a=pos+1,b=pos+2;
        if(colours[a]==colours[b] || colours[a]==colours[pos] || colours[b]==colours[pos])return;
        if(parent!=-1 && colours[parent]==colours[b])swap(a,b);
        bool four=(parent!=-1 && colours[a]==colours[parent]);
        if(part.c==-1 || (part.d==-1 && four))part={a,b,pos,four?parent:-1};
        return;
    }
    inspect(r.l,pos,-1,part);
    inspect(r.r,pos+nodes[r.l].n,nodes[r.l].n==1?pos:-1,part);
}

vector<Entry> partition_words(const vector<int>& words,Part p) {
    require(p.c!=-1);
    int a=1<<p.a,b=1<<p.b,c=1<<p.c,d=p.d<0?0:1<<p.d;
    set<int> left;
    for(int w:words){
        if(w&c)w^=511;
        require((w&(a|b))==a || (w&(a|b))==b);
        if(d && !(w&d))require(w&b);
        require(left.insert(w).second);
    }
    vector<Entry> result;
    // Positive d requires negative b. Complete a triple by locating both -d members.
    if(d)for(int w=0;w<512;w++){
        if((w&d) || !left.count(w))continue;
        int x=w^d,y=x^a^b;
        if(left.count(x)&&left.count(y)){
            result.push_back({w,a|b|d,8});
            left.erase(x);left.erase(y);left.erase(w);
        }
    }
    while(!left.empty()){
        int w=*left.begin();
        left.erase(w);
        if(left.erase(w^a^b))result.push_back({w,a|b,4});
        else result.push_back({w,0,0});
    }
    return result;
}

int variations(const array<int,9>& order,const vector<Entry>& eqs) {
    // For each surviving monomial multiply the sign by sign(k-h) for
    // every deleted exponent h. Direct integer computation for each form.
    int total=0;
    for(Entry e:eqs){
        int prev=0,product=1;
        for(int k:order)if(e.erase&(1<<k))product=-product;
        total+=e.fee;
        for(int k:order){
            if(e.erase&(1<<k)){product=-product;continue;}
            int coeff=(e.word&(1<<k))?-product:product;
            if(prev && prev!=coeff)total++;
            prev=coeff;
        }
    }
    return total;
}
#ifndef PLECCATIVE_JOINT
int main(){
    prepare();
    map<int,Row> report;
    map<int,int> spectrum;
    require(levels[9].size()==232947);
    for(int id:levels[9]){
        vector<int> words;
        Node r=nodes[id];
        for(int w=0;w<256;w++)
            if(zero_ok[state(r.l,w)][state(r.r,w>>nodes[r.l].n)])words.push_back(w);
        if(words.size()<21)continue;
        Row& row=report[int(words.size())];
        row.trees++;
        int edge[9][9]={};
        for(int w:words)for(int i=0;i<9;i++)for(int j=0;j<9;j++)
            edge[i][j]+=((w>>i)^(w>>j))&1;
        vector<Entry> eqs;
        array<int,9> perm={0,1,2,3,4,5,6,7,8};
        do{
            if(perm.front()>perm.back())continue;
            int value=0;
            for(int k=1;k<9;k++)value+=edge[perm[k-1]][perm[k]];
            row.raw=max(row.raw,value);
            if(value<=131)continue;
            if(eqs.empty()){
                row.high++;
                Part p;
                leaves(id,0);
                inspect(id,0,-1,p);
                eqs=partition_words(words,p);
            }
            row.orders++;
            int bound=variations(perm,eqs);
            row.bound=max(row.bound,bound);
            require(bound<=141);
            if(bound>131){require(words.size()==34);spectrum[bound]++;}
        }while(next_permutation(perm.begin(),perm.end()));
    }
    cout<<"N trees raw_max selected orders grouped_max\n";
    for(auto v:report){
        Row r=v.second;
        cout<<v.first<<" "<<r.trees<<" "<<r.raw<<" "<<r.high<<" "<<r.orders<<" "<<r.bound<<"\n";
    }
    cout<<"score count_above_131\n";
    for(auto v:spectrum)cout<<v.first<<" "<<v.second<<"\n";
}
#endif
