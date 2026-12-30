/* Independent exhaustive order loop for the screen at 119.
   Build with g++ -std=c++17 -O3 screen119.cpp -o screen119
   Use the bit-mask orientation routines, not Python's path recursion. */
#define PLECCATIVE_JOINT
#include "grouped.cpp"
#include <string>
const int limit=119;
const map<int,string> codes={{34,"ABCABCABC"},{30,"ABCABCBAC"},{29,"ABCACBACB"},{31,"ABCABCACB"},{27,"ABCACBCAB"}};

string code_of(int id){
    for(int j=0;j<8;j++){
        if(nodes[id].l>=3)return "";
        id=nodes[id].r;
    }
    int a=colours[8],b=colours[7],c=colours[6];
    if(b==colours[5])swap(a,b);
    if(a!=colours[5] || a==b || b==c || a==c)return "";
    string s="ABC";
    for(int j=5;j>=0;j--)s+=colours[j]==a?'A':colours[j]==b?'B':'C';
    return s;
}
vector<int> accepted(int id){
    vector<int> words;
    Node r=nodes[id];
    for(int w=0;w<256;w++)
        if(zero_ok[state(r.l,w)][state(r.r,w>>nodes[r.l].n)])words.push_back(w);
    return words;
}
void collect(int id,int pos,int parent,vector<Part>& parts){
    Node r=nodes[id];
    if(r.n<3)return;
    if(r.n==3){
        Part p;
        inspect(id,pos,parent,p);
        if(p.c>=0)parts.push_back(p);
    }else{
        collect(r.l,pos,-1,parts);
        collect(r.r,pos+nodes[r.l].n,r.l<3?pos:-1,parts);
    }
}
vector<Entry> special(int id,const vector<int>& words){
    for(int i=0;i<5;i++){
        require(nodes[id].l<3);
        id=nodes[id].r;
    }
    int m,fee;
    if(nodes[id].l<3){
        set<int> s={colours[6],colours[7],colours[8]};
        require(s.size()==2 && !s.count(colours[5]));
        m=448;fee=7;
    }else{
        require(nodes[nodes[id].l].n==2);
        set<int> s={colours[5],colours[6],colours[7],colours[8]};
        require(s.size()==3);
        m=colours[5]!=colours[6]?96:384;fee=6;
    }
    set<int> remaining;
    for(int w:words)remaining.insert((w&1)?(w^511):w);
    vector<Entry> ans;
    while(!remaining.empty()){
        int w=*remaining.begin();remaining.erase(w);
        if(remaining.erase(w^m))ans.push_back({w,m,fee});
        else ans.push_back({w,0,0});
    }
    return ans;
}
// Compare the three necessary inequalities using integer powers only.
__int128 ipow(int x,int n){
    __int128 r=1;
    for(int i=0;i<n;i++)r*=x;
    return r;
}
int loss(const array<int,9>& p){
    if(p[2]<p[1])return 0;
    int s=p[1]-p[0],q=p[2]-p[1];
    int A=(p[0]-p[3])*(p[0]-p[4]),B=(p[1]-p[3])*(p[1]-p[4]);
    int C=(p[2]-p[3])*(p[2]-p[4]),M=abs(B-A);
    if(A<0 || B<0 || C<0)return 2;
    if(q*M>s*A || (s+q)*M>s*B)return 2;
    return ipow(M,s)*ipow(s+q,s+q)>ipow(C,s)*ipow(s,s)*ipow(q,q)?2:0;
}
map<int,int> comb_histogram(int id,int n){
    // Reindex from the inside to the outside. Normalize the third sign.
    map<int,set<int>> blocks;
    for(int w:accepted(id)){
        int s=0;
        for(int j=0;j<9;j++){
            int k=8-j;
            if(j<2 && colours[7]==colours[5])k=7+j;
            if(((w>>k)^(w>>6))&1)s|=1<<j;
        }
        blocks[s&480].insert(s&31);
    }
    // Negative signs carry set bits, a first. The three common signs
    // are -++-+, +-+-+, +-++-. The extra signs depend on leaf e.
    set<int> basic={9,10,18};
    set<int> large=basic;
    if(codes.at(n)[4]=='B'){large.insert(25);large.insert(26);}
    else large.insert(2);
    set<int> used;
    vector<Entry> eqs;
    int triples=0;
    for(auto kv:blocks)if(kv.second==large){
        int t=kv.first,u=480^t;
        require(blocks.at(u)==basic);
        require(used.insert(t).second && used.insert(u).second);
        eqs.push_back({t,27,8});eqs.push_back({u,27,8});
    }
    int matches=int(used.size())/2;
    require(matches==(n==31?2:3));
    for(auto kv:blocks)if(!used.count(kv.first)){
        int t=kv.first,w=*kv.second.begin();
        if(kv.second.size()==3){
            int z=w&16;
            require((kv.second==set<int>{z+9,z+10,z+2}));
            eqs.push_back({t|w,11,5});triples++;
        }else if(kv.second.size()==2){
            require(kv.second.count(w^3));eqs.push_back({t|w,3,4});
        }else{
            require(kv.second.size()==1);eqs.push_back({t|w,0,0});
        }
    }
    map<int,int> hist;
    array<int,9> p={0,1,2,3,4,5,6,7,8};
    do{
        // p lists exponents, in contrast to the order array.
        if(p[0]>p[1])continue;
        array<int,9> order;
        for(int i=0;i<9;i++)order[p[i]]=i;
        int G=(p[2]>p[1])?2:1;
        int H=codes.at(n)[4]=='C'?2:(p[2]<p[1]?5:(p[2]<p[3]?4:3));
        int v=variations(order,eqs)+triples*G+matches*(2*G+H-loss(p));
        for(Entry e:eqs)if(e.erase==3){
            int w=e.word|3;
            int parity=((w>>order[0])^(w>>order[8]))&1;
            if(variations(order,{e})%2!=parity)v--;
        }
        hist[v]++;
    }while(next_permutation(p.begin(),p.end()));
    require(hist.rbegin()->first<=(n==34?122:120));
    return hist;
}
int bestscore(const array<int,9>& perm,const vector<Entry>& eqs){
    int val=variations(perm,eqs);
    if(val>limit)for(auto e:eqs)if(e.fee==4){
        int w=e.word|e.erase;
        int parity=((w>>perm[0])^(w>>perm[8]))&1;
        val-=(variations(perm,{e})%2!=parity);
    }
    return val;
}
struct Line {int trees=0, raw=0, selected=0, orders=0, first=0, other=0, joint=0, extra=0;};
int main(){
    prepare();
    map<int,Line> report;
    map<string,map<int,int>> hist;
    require(levels[9].size()==232947);
    for(int id:levels[9]){
        auto words=accepted(id);
        int n=words.size();
        if(n<19)continue;
        Line& R=report[n];R.trees++;
        int E[9][9]={};
        for(int w:words)for(int i=0;i<9;i++)for(int j=0;j<9;j++)
            E[i][j]+=((w>>i)^(w>>j))&1;
        vector<vector<Entry>> options;
        string code;
        array<int,9> p={0,1,2,3,4,5,6,7,8};
        do{
            if(p[0]>p[8])continue;
            int v=0;
            for(int j=1;j<9;j++)v+=E[p[j-1]][p[j]];
            R.raw=max(R.raw,v);
            if(v<=limit)continue;
            if(options.empty()){
                R.selected++;leaves(id,0);
                code=code_of(id);
                vector<Part> parts;
                collect(id,0,-1,parts);
                for(int four:{1,0})for(Part q:parts)if((q.d>=0)==four){
                    auto a=partition_words(words,q);
                    for(Entry& e:a)if(e.fee==8)e.fee=7;
                    options.push_back(a);
                }
                if(options.empty())options.push_back(special(id,words));
            }
            R.orders++;
            size_t j=0;
            for(;j<options.size();j++)if(bestscore(p,options[j])<=limit)break;
            if(j==0)R.first++;
            else if(j<options.size())R.other++;
            else{
                if(!codes.count(n) || code!=codes.at(n)){
                    require(n==21 || n==28 || (n==31 && code=="ABCABACBA"));
                    R.extra++;
                    continue;
                }
                R.joint++;
                if(!hist.count(code))hist[code]=comb_histogram(id,n);
            }
        }while(next_permutation(p.begin(),p.end()));
    }
    cout<<"N trees raw selected orders first other joint extra\n";
    for(auto kv:report){
        Line r=kv.second;
        cout<<kv.first<<" "<<r.trees<<" "<<r.raw<<" "<<r.selected<<" "<<r.orders
            <<" "<<r.first<<" "<<r.other<<" "<<r.joint<<" "<<r.extra<<"\n";
    }
    require(hist.size()==5);
    for(auto item:hist){
        cout<<item.first;
        for(auto x:item.second)cout<<" "<<x.first<<"="<<x.second;
        cout<<"\n";
    }
}
