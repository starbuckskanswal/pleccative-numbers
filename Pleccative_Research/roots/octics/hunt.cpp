// Exploratory floating-point scan. Never used for the upper or lower proof.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>
#include <map>
#include <string>
#include <cstdint>
#include <cstdlib>
#include <omp.h>
using namespace std;
struct Term {int ray;double x;};
struct Model {int n,order[9],ray[9],left[17],right[17],shape; double w[9];};
struct Result {int score, count, used[3];};

static int lastscore(int x,int y,int z,int l,int r,int steps){
 if (!steps)return x+y+z;
 int h[3]={x,y,z},best=0;
 for (int t=0;t<3;t++){
   int arr[3]={x,y,z};
   for(int j=0;j<3;j++) if(j!=t)arr[j]+=h[t];
   arr[t]=0;
   if(t!=r)arr[3-t-r]++;
   int cur=lastscore(arr[0],arr[1],arr[2],l,t,steps-1);
   if(cur>best)best=cur;
 }
 return best;
}
static inline Term combine(Term a,Term b){
 if(a.ray==b.ray)return {a.ray,a.x+b.x};
 return a.x>=b.x?Term{a.ray,a.x-b.x}:Term{b.ray,b.x-a.x};
}
struct Walk{
 const Model &p;
 int l,prev=-1,events[3]={};
 int budget=5000;
 void push(int ray){
   if(prev>=0&&prev!=ray)events[3-prev-ray]++;
   prev=ray;
 }
 // Stop when the midpoint radius exceeds the maximal movement bound.
 void scan(double left,double right,int depth){
    if(--budget<0)return;
    double mid=(left+right)*.5;
    double rad=(right-left)*.5;
    double x[9],highest=-1e200;
    int win=0,n=p.n;
    for(int j=0;j<n;j++){
       x[j]=p.w[j]+j*mid;
       if(x[j]>highest)highest=x[j],win=j;
    }
    double bound=0,mass[9];
    Term v[17];
    for(int j=0;j<n;j++){
       mass[j]=exp(x[j]-highest);
       bound+=mass[j]*expm1(abs(win-j)*rad);
    }
    for(int j=0;j<n;j++){int k=p.order[j];v[j]={p.ray[j],mass[k]};}
    for(int j=n;j<2*n-1;j++)v[j]=combine(v[p.left[j]],v[p.right[j]]);
    auto a=v[2*n-2];
    if(a.x>bound||depth>=44||mid==left||mid==right){
       if(a.x>3e-13)push(a.ray);
       return;
    }
    scan(left,mid,depth+1);
    scan(mid,right,depth+1);
 }
};
Result run(const Model&p){
 int n=p.n,c0=-1,c1=-1;
 double l=1e5,r=-1e5;
 for(int j=1;j<n;j++)l=min(l,(p.w[0]-p.w[j])/j);
 for(int j=0;j<n-1;j++)r=max(r,(p.w[j]-p.w[n-1])/(n-1-j));
 for(int i=0;i<n;i++){
    if(!p.order[i])c0=p.ray[i];
    if(p.order[i]==n-1)c1=p.ray[i];
 }
 Walk w{p,0};
 w.push(c0);w.scan(l-1.1,r+1.1,0);w.push(c1);
 int*x=w.events;
 int v=x[0]+x[1]+x[2];
 // All the final tiny terms will be added at the high end or at the low end.
 int score=max(lastscore(x[0],x[1],x[2],c0,c1,9-n),lastscore(x[0],x[1],x[2],c1,c0,9-n));
 return {score,v,{x[0],x[1],x[2]}};
}
int main(int argc,char**argv){
 int reps=argc>1?atoi(argv[1]):10000;
 #pragma omp parallel for schedule(dynamic)
 for(int task=0;task<18;task++){
    int n=4+task%6,mode=task/6;
    mt19937_64 rng(883917+task);
    auto U=[&](){return (rng()>>11)*0x1p-53;};
    map<int,int>counts;
    Model best{};Result br{};
    for(int rep=0;rep<reps;rep++){
       Model p{};p.n=n;p.shape=mode;
       vector<int>ids;
       for(int i=0;i<n;i++){
          p.ray[i]=i%3;p.order[i]=i;
          ids.push_back(i);
       }
       if(mode==1){
           shuffle(p.order,p.order+n,rng);
           for(int j=3;j<n;j++)if(U()<.22)p.ray[j]=(p.ray[j-1]+1+rng()%2)%3;
       }
       if(mode==2)shuffle(p.order,p.order+n,rng);
       for(int i=0;i<n-1;i++){
           auto take=[&](int k){int a=ids[k];ids.erase(ids.begin()+k);return a;};
           p.left[n+i]=take(mode==2?rng()%ids.size():0);
           p.right[n+i]=take(mode==2?rng()%ids.size():0);
           ids.insert(ids.begin(),n+i);
       }
       double slope=0;
       int hole=1+rng()%(n-2);
       for(int k=1;k<n;k++){
           p.w[k]=p.w[k-1]+slope;
           double q=.8+U()*2.2;
           if(U()<.2)q=-2+U()*5;
           if(k==hole)q=rep%2?log(4.)-.000001-U()*.7:U()*3-1.7;
           slope-=q;
       }
       auto res=run(p);
       if(res.score>br.score|| (res.score==br.score&&res.count>br.count)){br=res;best=p;}
       counts[res.score]++;
    }
    #pragma omp critical
    {
       printf("mode %d n %d trials %d best %d observed %d missing %d,%d,%d frequency %d\n",mode,n,reps,br.score,br.count,br.used[0],br.used[1],br.used[2],counts[br.score]);
       printf("P");for(int i=0;i<n;i++)printf(" %d",best.order[i]);
       printf(" R");for(int i=0;i<n;i++)printf(" %d",best.ray[i]);
       printf(" W");for(int i=0;i<n;i++)printf(" %.15g",best.w[i]);
       printf(" Nodes");for(int i=n;i<2*n-1;i++)printf(" %d,%d",best.left[i],best.right[i]);
       puts("");fflush(stdout);
    }
 }
}
