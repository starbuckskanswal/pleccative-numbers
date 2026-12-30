// Exact parallel prefix values. Compile with -O3 -fopenmp -std=c++17.
// The two tree passes implement an exclusive scan of signed increments.
#include <array>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace std;
using Word=vector<unsigned char>;
using Triple=array<int,3>;
vector<int> prefixes(const Word& x,int threads){
    if(x.size()>100000000 || threads<1)throw invalid_argument("unsupported extent");
    for(auto s:x) if(s>2)throw invalid_argument("invalid ray");
    const int n=int(x.size()), none=n+1;
    int base=1,log=0;
    while(base<=n){base*=2;++log;}
    vector<Triple> h(2*base),minimum(2*base);
    vector<vector<int>> jump(log+1,vector<int>(n+2,none));
    vector<int> out(n+1);
    #pragma omp parallel num_threads(threads)
    {
        #pragma omp for schedule(static)
        for(int i=0;i<base;++i)
            for(int s=0;s<3;s++) h[base+i][s]=i<n?(x[i]==s?1:-1):0;
        for(int w=base/2;w>0;w/=2){
            #pragma omp for schedule(static)
            for(int i=w;i<2*w;i++)
                for(int s=0;s<3;s++)h[i][s]=h[2*i][s]+h[2*i+1][s];
        }
        #pragma omp single
        h[1]={0,0,0};
        for(int w=1;w<base;w*=2){
            #pragma omp for schedule(static)
            for(int i=w;i<2*w;i++){
                Triple left=h[2*i];
                h[2*i]=h[i];
                for(int s=0;s<3;s++)h[2*i+1][s]=h[i][s]+left[s];
            }
        }
        #pragma omp for schedule(static)
        for(int i=0;i<base;i++)minimum[base+i]=i<=n?h[base+i]:Triple{none,none,none};
        for(int w=base/2;w>0;w/=2){
            #pragma omp for schedule(static)
            for(int i=w;i<2*w;i++)
                for(int s=0;s<3;s++)minimum[i][s]=min(minimum[2*i][s],minimum[2*i+1][s]);
        }
        #pragma omp for schedule(static)
        for(int i=0;i<n;i++){
            int s=x[i],target=h[base+i][s];
            // Right siblings of ancestors partition the strict suffix in order.
            for(int j=base+i;j>1;j/=2){
                if(j%2==1 || minimum[j+1][s]>target) continue;
                int k=j+1;
                while(k<base){
                    k*=2;
                    if(minimum[k][s]>target) ++k;
                }
                jump[0][i]=k-base;
                break;
            }
        }
        for(int k=1;k<=log;k++){
            #pragma omp for schedule(static)
            for(int i=0;i<=none;i++)jump[k][i]=jump[k-1][jump[k-1][i]];
        }
        #pragma omp for schedule(static)
        for(int r=0;r<=n;r++){
            int u=0;
            for(int k=log;k>=0;k--)if(jump[k][u]<=r)u=jump[k][u];
            if(u==r)out[r]=0;
            else{
                int s=x[u];out[r]=3*(h[base+r][s]-h[base+u][s])+s;
            }
        }
    }
    return out;
}
int main(){
    mt19937 engine(20261227);
    long long checked=0,words=0;
    int workers=1;
#ifdef _OPENMP
    omp_set_dynamic(0);
    #pragma omp parallel num_threads(4)
    {
        #pragma omp single
        workers=omp_get_num_threads();
    }
#endif
    for(int n:{0,1,2,3,7,8,9,31,32,33,127,128,129,1023,1024,1025,65535,65536,65537}){
        for(int family=0;family<5;family++){
            Word x(n);
            for(int i=0;i<n;i++)
                x[i]=family==0?0:family==1?i%3:family==2?(i>=n/2):family==3?(3*i/n):engine()%3;
            vector<int> v(n+1);
            int ray=0,m=0;
            for(int i=0;i<n;i++){
                if(m==0)ray=x[i];
                m+=ray==x[i]?1:-1;
                v[i+1]=m?3*m+ray:0;
            }
            for(int threads:{1,2,4}){
                if(prefixes(x,threads)!=v)throw logic_error("prefix mismatch");
                checked+=n+1;
            }
            words++;
        }
    }
    cout<<"words="<<words<<" prefix_configurations="<<checked<<" largest_team="<<workers<<" all matched\n";
}
