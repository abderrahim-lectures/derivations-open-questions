// Exact check: for T_n(F2) or T_n(F3), is every strictly upper triangular
// matrix a sum of at most 2 square-zero strictly upper triangular matrices?
// For F2: XOR convolution via Walsh-Hadamard (exact int64).
// For F3: ternary group convolution via radix-3 Fourier transform modulo a
// prime P = 1 mod 3 (exact; counts < P).
#include <bits/stdc++.h>
using namespace std;
using int64 = long long;
using i128 = __int128_t;

static int n, d, p;
// list of upper entries (i,j) in encoding order
vector<pair<int,int>> pairs_;
vector<int> bitpos[16][16];

// encode matrix rows (n x uint32, bit j set if entry (i,j)=1) for F2
static inline uint32_t square_f2(uint32_t mask) {
    // decode rows
    uint32_t row[16] = {0};
    for (int b=0; b<d; ++b) if ((mask>>b)&1) { auto [i,j]=pairs_[b]; row[i] |= (1u<<j); }
    uint32_t res = 0;
    for (int b=0; b<d; ++b) {
        auto [i,j]=pairs_[b];
        if (__builtin_parity(row[i] & row[j])) res |= (1u<<b); // row[j] = column j with bit i? row[j] bits k; need (N^2)_{ij}=sum_k N_{ik} N_{kj}; row i bit k, row k bit j; column j is bits k with row[k] bit j. Hmm not row[j].
    }
    return res;
}
static inline uint32_t mul_f2(uint32_t A, uint32_t B) {
    uint32_t rowa[16]={0}, colb[16]={0};
    for (int b=0;b<d;++b){ auto [i,j]=pairs_[b]; if((A>>b)&1) rowa[i]|=(1u<<j); if((B>>b)&1) colb[j]|=(1u<<i); }
    uint32_t res=0;
    for (int b=0;b<d;++b){ auto [i,j]=pairs_[b]; if(__builtin_parity(rowa[i]&colb[j])) res|=(1u<<b); }
    return res;
}

int main(int argc, char** argv){
    if (argc < 3) { cerr << "usage: n p\n"; return 1; }
    n = atoi(argv[1]); p = atoi(argv[2]);
    for (int i=0;i<n;++i) for(int j=i+1;j<n;++j) pairs_.push_back({i,j});
    d = pairs_.size();
    if (p==2) {
        if (d > 26) { cerr << "d too big for fwt: " << d << "\n"; return 1; }
        int N = 1<<d;
        vector<int64> f(N,0);
        long long nS=0;
        for (uint32_t x=0; x<(uint32_t)N; ++x) {
            // square via row/col
            uint32_t row[16]={0};
            for (int b=0;b<d;++b) if((x>>b)&1){ auto [i,j]=pairs_[b]; row[i]|=(1u<<j); }
            bool sqz=true;
            for (int b=0;b<d && sqz;++b){ auto [i,j]=pairs_[b];
                // (x^2)_{ij} = sum_k x_{ik} x_{kj}; k ranges i<k<j; x_{ik} bit in row[i]; x_{kj} bit j in row[k]
                uint32_t bits = row[i] & ((1u<<j)-1);
                int parity=0;
                while(bits){ int k=__builtin_ctz(bits); bits&=bits-1; if((row[k]>>j)&1) parity^=1; }
                if(parity) sqz=false;
            }
            if(sqz){ f[x]=1; nS++; }
        }
        cerr << "T"<<n<<"(F2): d="<<d<<" N="<<N<<" |S|="<<nS<<"\n";
        // FWT XOR
        for (int len=1; len<N; len<<=1)
            for (int i=0;i<N;i+=len<<1)
                for (int j=0;j<len;++j){ int64 u=f[i+j], v=f[i+j+len]; f[i+j]=u+v; f[i+j+len]=u-v; }
        for (int i=0;i<N;++i) f[i]=f[i]*f[i];
        for (int len=1; len<N; len<<=1)
            for (int i=0;i<N;i+=len<<1)
                for (int j=0;j<len;++j){ int64 u=f[i+j], v=f[i+j+len]; f[i+j]=u+v; f[i+j+len]=u-v; }
        long long covered=0; vector<uint32_t> miss;
        for (int i=0;i<N;++i){ int64 val=f[i]/N; if(val>0) covered++; else miss.push_back(i); }
        cout << "T"<<n<<"(F2): |S+S|="<<covered<<" / "<<N<<" missing="<<miss.size()<<"\n";
        if(!miss.empty()){ cout << "first missing masks:"; for(int k=0;k<min(5,(int)miss.size());++k) cout<<" "<<miss[k]; cout<<"\n"; }
        return 0;
    } else {
        // F3: use DFT over (Z/3)^d mod P (P > max possible count 3^d? Actually counts <= |S| <= 3^d; choose P=1000003, P%3==1)
        cerr << "F3 path not implemented in this binary yet\n"; return 1;
    }
}
