// Exact check T_n(F3): is every radical element sum of <=2 square-zero?
// Ternary DFT over (Z/3)^d modulo P (P > 3^d, P=1 mod 3); exact zero test.
#include <bits/stdc++.h>
using namespace std;
using int64 = long long;
const int64 P = 1000000009LL;
int64 modpow(int64 a,int64 e){ int64 r=1; while(e){ if(e&1) r=(__int128)r*a%P; a=(__int128)a*a%P; e>>=1;} return r;}

int main(int argc,char**argv){
    int n = argc>1?atoi(argv[1]):6;
    vector<pair<int,int>> pairs;
    int idx[10][10]; memset(idx,-1,sizeof(idx));
    for(int i=0;i<n;++i) for(int j=i+1;j<n;++j){ idx[i][j]=pairs.size(); pairs.push_back({i,j}); }
    int d=pairs.size();
    long long Nll=1; for(int i=0;i<d;++i) Nll*=3;
    if(Nll > 20000000LL){ cerr<<"too big N="<<Nll<<"\n"; return 1; }
    int N=(int)Nll;
    cerr<<"T"<<n<<"(F3): d="<<d<<" N="<<N<<" P="<<P<<"\n";
    int64 omega = modpow(2,(P-1)/3);
    if(omega==1){ cerr<<"bad omega\n"; return 1; }
    int64 omega2 = (__int128)omega*omega%P;
    vector<int> digit(N* d); // too big? N*d=215M ints =860MB; avoid store; decode on fly
    vector<int> f(N,0);
    long long nS=0;
    // decode each mask using base-3 loop
    int coef[15]; // x_{i,j} for pairs index
    for(int x=0;x<N;++x){
        int t=x;
        for(int b=0;b<d;++b){ coef[b]=t%3; t/=3; }
        bool sqz=true;
        // (x^2)_{i,j}=sum_{i<k<j} x_{i,k} x_{k,j}
        for(int i=0;i<n && sqz;++i)
          for(int j=i+1;j<n && sqz;++j){
            int s=0;
            for(int k=i+1;k<j;++k) s += coef[idx[i][k]]*coef[idx[k][j]];
            if(s%3!=0) sqz=false;
          }
        if(sqz){ f[x]=1; nS++; }
    }
    cerr<<"|S|="<<nS<<"\n";
    // ternary DFT in place, digit b has stride 3^b
    vector<int64> a(N);
    for(int i=0;i<N;++i) a[i]=f[i];
    long long stride=1;
    for(int b=0;b<d;++b){
        long long block = stride*3;
        for(long long base=0; base<N; base += block){
            for(long long off=0; off<stride; ++off){
                int64 x0=a[base+off], x1=a[base+stride+off], x2=a[base+2*stride+off];
                int64 y0=(x0+x1+x2)%P;
                int64 y1=(x0 + (__int128)omega*x1 + (__int128)omega2*x2)%P;
                int64 y2=(x0 + (__int128)omega2*x1 + (__int128)omega*x2)%P;
                a[base+off]=y0; a[base+stride+off]=y1; a[base+2*stride+off]=y2;
            }
        }
        stride*=3;
    }
    for(int i=0;i<N;++i) a[i]=(__int128)a[i]*a[i]%P;
    // inverse DFT: use omega2 as root, then divide by N
    int64 inv3 = modpow(3,P-2);
    stride=1;
    for(int b=0;b<d;++b){
        long long block = stride*3;
        for(long long base=0; base<N; base += block){
            for(long long off=0; off<stride; ++off){
                int64 x0=a[base+off], x1=a[base+stride+off], x2=a[base+2*stride+off];
                int64 y0=(x0+x1+x2)%P;
                int64 y1=(x0 + (__int128)omega2*x1 + (__int128)omega*x2)%P*inv3%P;
                int64 y2=(x0 + (__int128)omega*x1 + (__int128)omega2*x2)%P*inv3%P;
                a[base+off]=y0*inv3%P; a[base+stride+off]=y1; a[base+2*stride+off]=y2;
            }
        }
        stride*=3;
    }
    long long covered=0, missing=0; int firstmiss=-1;
    for(int i=0;i<N;++i){ if(a[i]%P!=0) covered++; else { missing++; if(firstmiss<0) firstmiss=i; } }
    cout<<"T"<<n<<"(F3): |S+S|="<<covered<<" / "<<N<<" missing="<<missing<<" first_missing="<<firstmiss<<"\n";
    return 0;
}
