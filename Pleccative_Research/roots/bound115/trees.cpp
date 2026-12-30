// Exhaustive check outside seven separately analyzed folds.
// Build with g++ -O3 -std=c++17 -fopenmp trees.cpp -o trees
// Leaf and ray positions are zero-based. A set bit means a negative sign.
#include <set>
#include <string>
#include <sstream>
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
string describe(int i) {
 if(i<3)return string(1,'A'+i);
 return "("+describe(nodes[i].l)+describe(nodes[i].r)+")";
}
vector<Entry> flips(const vector<int> &words,int mask,int fee) {
 set<int> seen;
 int pivot=(511^mask)&-(511^mask);
 for(int w:words)seen.insert((w&pivot)?511^w:w);
 vector<Entry> v;
 while(seen.size()){
  int w=*seen.begin();seen.erase(w);
  if(seen.erase(w^mask))v.push_back({w,mask,fee});
  else v.push_back({w,0,0});
 }
 return v;
}
void extra(int id,int pos,vector<vector<Entry>>&plans,const vector<int>&words) {
 Node r=nodes[id];
 if(r.n<4)return;
 if(r.n==4){
   if(r.l<3){
    set<int> cs={colours[pos+1],colours[pos+2],colours[pos+3]};
    if(cs.size()==2&&!cs.count(colours[pos]))plans.push_back(flips(words,14<<pos,7));
   }else{
    set<int> cs={colours[pos],colours[pos+1],colours[pos+2],colours[pos+3]};
    if(cs.size()==3 && (colours[pos]==colours[pos+1] || colours[pos+2]==colours[pos+3])){
      plans.push_back(flips(words,(colours[pos]==colours[pos+1]?12:3)<<pos,4));
    }
    if(cs.size()==3 && colours[pos]!=colours[pos+1] && colours[pos+2]!=colours[pos+3]){
      plans.push_back(flips(words,3<<pos,6));
      plans.push_back(flips(words,12<<pos,6));
    }
   }
 }
 extra(r.l,pos,plans,words);
 extra(r.r,pos+nodes[r.l].n,plans,words);
}
struct Strategy{vector<Entry> eq; Part q;int m1=0,m2=0;vector<int>members;};
struct Case{string desc,code; int n; vector<int> W; vector<Strategy> tests;vector<Part> parts;};
int V(const array<int,9>&order,int word,int mask=0){
 int x=0,prev=-1,s=0;
 for(int k:order){
  if(mask>>k&1){s^=1;continue;}
  int y=(word>>k&1)^s;
  if(prev>=0)x+=(prev!=y);
  prev=y;
 }
 return x;
}
int simple(const array<int,9>& o,int w,int m){
 int b=4+V(o,w,m);
 int u=w|m;
 b-=(b^((u>>o[0])^(u>>o[8])))&1;
 return min(b,V(o,w)+V(o,w^m));
}
int score(const Strategy&plan,const array<int,9>&o,const array<int,9>&p) {
 int tot=0;auto q=plan.q;
 int G=(q.d<0?0:1+((p[q.b]<p[q.a])?(p[q.c]<p[q.b]):(p[q.c]>p[q.b])));
 for(auto v:plan.eq){
  int w=v.word,m=v.erase;
  if(!m){tot+=V(o,w);continue;}
  if(v.fee==4 && q.c>=0)tot+=simple(o,w,m);
  else if(q.d>=0&&v.fee==8){
    int dm=1<<q.d,both=m^dm;
    int r=w|dm,l=r^both;
    int ans=5+G+V(o,w,m);
    ans=min(ans,V(o,w)+simple(o,r,both));
    
    ans=min(ans,V(o,l)+1+G+V(o,r,dm));
    tot+=ans;
  }
  else if(v.fee==10){
    int value=10+V(o,w,m);
    for(int s:{plan.m1,plan.m2}){
       int f=0,h=m^s;
       for(int sign:{0,h}){
         int z=w^sign;
         bool l=find(plan.members.begin(),plan.members.end(),z)!=plan.members.end();
         bool r=find(plan.members.begin(),plan.members.end(),z^s)!=plan.members.end();
         // The triple is stored as (third,(first,second)).
         int third=__builtin_ctz(s)-1;
         require(third>=0);
         int oriented=(z>>third&1)?(z^511):z;
         f+=l&&r?simple(o,oriented,s):(l?V(o,z):(r?V(o,z^s):0));
       }
       value=min(value,f);
    }
    tot+=value;
  }
  else tot+=min(v.fee+V(o,w,m),V(o,w)+V(o,w^m));
 }
 return tot;
}
int main(){
 constexpr int threshold=115;
 prepare();require(levels[9].size()==232947);
 for(int n=2;n<=8;n++){
  int highest=0;
  for(int id:levels[n]){
    auto r=nodes[id]; int count=0;
    for(int w=0; w<(1<<(n-1)); ++w)
      count+=zero_ok[state(r.l,w)][state(r.r,w>>nodes[r.l].n)];
    highest=max(highest,count);
  }
  require(highest<=21);
  cout<<"support "<<n<<" trees "<<levels[n].size()<<" max "<<highest<<"\n";
 }
 vector<Case> cases;
 map<int,int> skips;
 for(int id:levels[9]){
  auto W=accepted(id);
  int n=W.size();if(n<18)continue;
  leaves(id,0);
  string code=code_of(id);
  if((codes.count(n)&&codes.at(n)==code)||code=="ABCABCABA"||code=="ABCABACBA"){
   require(code!="ABCABCABA"||n==29);
   require(code!="ABCABACBA"||n==31);
   skips[n]++;continue;
  }
  Case C{describe(id),code,n,W,{},{}};
  collect(id,0,-1,C.parts);
  for(Part q:C.parts)C.tests.push_back({partition_words(W,q),q,0,0,{}});
  vector<vector<Entry>> sp;
  extra(id,0,sp,W);
  for(auto v:sp)C.tests.push_back({v,{},0,0,{}});
  if(C.parts.size()>=2){
    auto u=C.parts[0],v=C.parts[1];
    int m=(1<<u.a)|(1<<u.b)|(1<<v.a)|(1<<v.b);
    set<int> seen;
    for(int x:W)seen.insert(((x>>u.c&1)?x^511:x)&~m);
    vector<Entry> h;
    for(int w:seen)h.push_back({w,m,10});
    int s=(1<<u.a)|(1<<u.b),l=(1<<u.b)|(1<<v.b);
    vector<int> members;for(int x:W){
     int n=((x>>u.c&1)?x^511:x);
     
     // canonical base word has one minus per mixed pair
     members.push_back(n);
    }
    for(auto &e:h)e.word|=l;
    for(int x:members){
      require(((x>>u.a)^(x>>u.b))&1);
      require(((x>>v.a)^(x>>v.b))&1);
    }
    require(min(u.a,u.b)==u.c+1 && min(v.a,v.b)==v.c+1);
    C.tests.push_back({h,{},s,m^s,members});
  }
  cases.push_back(C);
 }
 require(skips==map<int,int>{{27,6},{29,12},{30,6},{31,12},{34,6}});
 for(auto x:skips)cout<<"separate "<<x.first<<" "<<x.second<<"\n";
 vector<string> output(cases.size());
 vector<array<int,5>> logs(cases.size());
 #pragma omp parallel for schedule(dynamic)
 for(int j=0;j<int(cases.size());j++){
  auto &C=cases[j];
  int E[9][9]={};
  for(int w:C.W)for(int u=0;u<9;u++)for(int v=0;v<9;v++)E[u][v]+=((w>>u)^(w>>v))&1;
  array<int,9>o={0,1,2,3,4,5,6,7,8},p;
  int high=0,maxi=0,remain=0,raw=0;
  string worst;
  do{
    if(o[0]>o[8])continue;
    int s=0;
    for(int i=1;i<9;i++)s+=E[o[i-1]][o[i]];
    raw=max(raw,s);
    if(s<=threshold)continue;
    high++;
    for(int i=0;i<9;i++)p[o[i]]=i;
    for(auto &t:C.tests){
      s=min(s,score(t,o,p));
      if(s<=threshold)break;
    }
    if(s>threshold){
      require(s==116 && (C.n==21||C.n==24));
      string t="CASE "+C.desc+" ";
      for(auto u:p)t+=char('0'+u);
      output[j]+=t+"\n";
      remain++;
      if(s>maxi){
        maxi=s;worst="";
        for(int x:p)worst+=char(48+x);
      }
    }
  }while(next_permutation(o.begin(),o.end()));
  logs[j]={C.n,high,remain,maxi,raw};
 }
 map<int,array<long,5>>group;
 for(auto v:logs){
  auto &r=group[v[0]];r[0]++;r[1]+=v[1];r[2]+=v[2];r[3]=max(r[3],long(v[3]));r[4]=max(r[4],long(v[4]));
 }
 long long total=0;
 cout<<"words trees above_115 sent_to_python peak_sent raw_peak\n";
 for(auto kv:group){total+=kv.second[1];cout<<kv.first;for(auto v:kv.second)cout<<" "<<v;cout<<"\n";}
 for(auto z:output)cout<<z;
 
 
 cout<<"All "<<total<<" high scores outside the seven folds screened.\n";
}
