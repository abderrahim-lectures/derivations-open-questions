#include <array>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <vector>
#include <algorithm>

#ifndef RANK_MAX
#define RANK_MAX 2
#endif

static int rank3[512];

static int add_basis(std::array<uint16_t,9>& basis, uint16_t v) {
    while (v) {
        int p=__builtin_ctz(v);
        if (basis[p]) v ^= basis[p];
        else { basis[p]=v; break; }
    }
    int d=0; for (auto x:basis) d+=(x!=0); return d;
}

static int rank_rows(std::vector<uint16_t> rows) {
    std::array<uint16_t,9> b{};
    for (auto v:rows) add_basis(b,v);
    int d=0; for (auto x:b) d+=(x!=0); return d;
}

static void init_ranks() {
    for (int t=0;t<512;t++) {
        std::array<uint16_t,9> b{};
        for (int i=0;i<3;i++) add_basis(b,(t>>(3*i))&7);
        int d=0; for (auto x:b) d+=(x!=0); rank3[t]=d;
    }
}

static uint64_t gaussian(int n,int k) {
    if (k<0 || k>n) return 0;
    uint64_t num=1,den=1;
    for (int i=0;i<k;i++) {
        num *= (1u<<(n-i))-1;
        den *= (1u<<(k-i))-1;
    }
    return num/den;
}

struct Failure {
    int z=0, lowdim=0;
    std::vector<uint16_t> H,K;
};

static Failure first_failure;
static uint64_t tested=0, failures=0;
static int min_low=100, max_gap=0;

static void evaluate(const std::vector<uint16_t>& H,
                     const std::vector<int>& piv,
                     int z) {
    const int n=9, kdim=n-z;
    std::vector<int> freecols;
    for (int c=0;c<n;c++)
        if (std::find(piv.begin(),piv.end(),c)==piv.end()) freecols.push_back(c);
    std::vector<uint16_t> kerbasis;
    for (int f:freecols) {
        uint16_t v=1u<<f;
        for (int r=0;r<z;r++) if ((H[r]>>f)&1) v|=1u<<piv[r];
        kerbasis.push_back(v);
    }
    std::vector<uint16_t> K(1,0);
    for (auto b:kerbasis) {
        int old=K.size();
        for (int i=0;i<old;i++) K.push_back(K[i]^b);
    }
    if ((int)K.size()!=(1<<kdim)) { std::fprintf(stderr,"kernel size error\n"); std::exit(2); }
    std::array<uint16_t,9> low{};
    int lowdim=0;
    tested++;
    for (auto t:K) {
        if (rank3[t]<=RANK_MAX) {
            lowdim=add_basis(low,t);
            if (lowdim==kdim) break;  // spanning is proved; no need to scan the rest
        }
    }
    min_low=std::min(min_low,lowdim);
    max_gap=std::max(max_gap,kdim-lowdim);
    if (lowdim<kdim) {
        failures++;
        if (first_failure.z==0) {
            first_failure.z=z; first_failure.lowdim=lowdim;
            first_failure.H=H; first_failure.K=K;
        }
    }
}

static void enumerate_z(int z) {
    tested=failures=0; min_low=100; max_gap=0; first_failure=Failure{};
    std::vector<int> piv(z);
    std::function<void(int,int)> choose = [&](int r,int start) {
        if (r==z) {
            std::vector<std::pair<int,int>> freepos;
            for (int i=0;i<z;i++) {
                for (int c=piv[i]+1;c<9;c++) {
                    if (std::find(piv.begin(),piv.end(),c)==piv.end()) freepos.push_back({i,c});
                }
            }
            uint32_t total=1u<<freepos.size();
            for (uint32_t mask=0;mask<total;mask++) {
                std::vector<uint16_t> H(z,0);
                for (int i=0;i<z;i++) H[i]=1u<<piv[i];
                for (size_t j=0;j<freepos.size();j++) if ((mask>>j)&1) {
                    auto [r,c]=freepos[j]; H[r]|=1u<<c;
                }
                evaluate(H,piv,z);
            }
            return;
        }
        for (int c=start;c<=9-(z-r);c++) {
            piv[r]=c; choose(r+1,c+1);
        }
    };
    if (z==0) {
        evaluate({}, {}, 0);
    } else choose(0,0);
    uint64_t expected=gaussian(9,z);
    std::printf("z=%d tested=%llu expected=%llu failures=%llu min_low=%d max_gap=%d",
                z,(unsigned long long)tested,(unsigned long long)expected,
                (unsigned long long)failures,min_low,max_gap);
    if (tested!=expected) { std::printf(" COUNT_ERROR"); std::exit(3); }
    if (first_failure.z) {
        std::printf(" first_H=");
        for (auto h:first_failure.H) std::printf("%u,",h);
        std::printf(" first_lowdim=%d first_K=",first_failure.lowdim);
        for (auto k:first_failure.K) std::printf("%u,",k);
    }
    std::printf("\n"); std::fflush(stdout);
}

int main() {
    init_ranks();
    std::printf("rank counts:");
    for (int r=0;r<=3;r++) {
        int count=0; for (int t=0;t<512;t++) count+=(rank3[t]==r);
        std::printf(" %d:%d",r,count);
    }
    std::printf("\n");
    for (int z=0;z<=9;z++) enumerate_z(z);
    return 0;
}
