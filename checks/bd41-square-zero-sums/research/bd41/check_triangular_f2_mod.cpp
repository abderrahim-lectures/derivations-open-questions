// Exact check T_n(F2): S+S == J (every strictly upper triangular matrix is
// sum of at most 2 square-zero strictly upper triangular matrices), using
// XOR Walsh-Hadamard transform modulo P=1000000007 (P > |S|, N=2^d invertible).
#include <bits/stdc++.h>
using namespace std;
using int64=long long;
const int MOD=1000000007;
int modpow(int a,int e){ long long r=1,b=a; while(e){ if(e&1) r=r*b%MOD; b=b*b%MOD; e>>=1;} return (int)r; }
int main(int argc,char**argv){
    int n=argc>1?atoi(argv[1]):8;
    vector<pair<int,int>> pairs;
    for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) pairs.push_back({i,j});
    int d=pairs.size();
    if(d>28){ cerr<<"too big d="<<d<<"\n"; return 1; }
    int N=1<<d;
    vector<int> f(N,0);
    long long nS=0;
    // precompute for each entry index b: i,j and combine bit masks row representation
    int pi[32], pj[32]; for(int b=0;b<d;++b){pi[b]=pairs[b].first; pj[b]=pairs[b].second;}
    // enumerate masks; use uint32 row[8]
    for(int x=0;x<N;++x){
        uint32_t row[8]={0};
        int t=x;
        for(int b=0;b<d;++b){ if(t&1) row[pi[b]] |= (1u<<pj[b]); t>>=1; }
        bool ok=true;
        for(int b=0;b<d && ok;++b){
            int i=pi[b], j=pj[b];
            // (x^2)_{ij}=sum_k x_{i,k} x_{k,j}
            uint32_t bits = row[i] & ((1u<<j)-1);
            int par=0;
            while(bits){ int k=__builtin_ctz(bits); bits&=bits-1; if((row[k]>>j)&1) par^=1; }
            if(par) ok=false;
        }
        if(ok){ f[x]=1; ++nS; }
    }
    cerr<<"T"<<n<<"(F2) d="<<d<<" N="<<N<<" |S|="<<nS<<"\n";
    // FWT mod MOD
    for(int len=1; len<N; len<<=1)
      for(int i=0;i<N;i+=len<<1){
        int* a=&f[i]; int* b=&f[i+len];
        for(int j=0;j<len;++j){ int u=a[j],v=b[j]; int s=u+v; if(s>=MOD)s-=MOD; int t=u-v; if(t<0)t+=MOD; a[j]=s; b[j]=t; }
      }
    for(int i=0;i<N;++i){ long long z=(long long)f[i]*f[i]%MOD; f[i]=(int)z; }
    for(int len=1; len<N; len<<=1)
      for(int i=0;i<N;i+=len<<1){
        int* a=&f[i]; int* b=&f[i+len];
        for(int j=0;j<len;++j){ int u=a[j],v=b[j]; int s=u+v; if(s>=MOD)s-=MOD; int t=u-v; if(t<0)t+=MOD; a[j]=s; b[j]=t; }
      }
    int invN=modpow(N,MOD-2);
    long long covered=0, missing=0; int firstmiss=-1;
    for(int i=0;i<N;++i){ int val=(long long)f[i]*invN%MOD; if(val!=0) covered++; else { missing++; if(firstmiss<0)firstmiss=i; } }
    cout<<"T"<<n<<"(F2): |S+S|="<<covered<<" / "<<N<<" missing="<<missing<<" first_missing="<<firstmiss<<"\n";
    return 0;
}
