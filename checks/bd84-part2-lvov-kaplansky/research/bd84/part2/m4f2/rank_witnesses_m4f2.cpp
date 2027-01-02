// Deterministic exact single-pair rank certificates for degree-3 cubics on M_4(F_2).
// Word order: 012,021,102,120,201,210. Matrix bits are row-major, bit 4*i+j.
// For a fixed pair (a,b), the 16 output vectors are the columns of c |-> f(a,b,c).
// Rank 15 for a nonzero form in W proves image = sl_4(F_2); rank 16 proves image = M_4(F_2).
#include <array>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

static constexpr int N = 1 << 16;

static inline uint16_t mul(uint16_t a, uint16_t b) {
    unsigned col[4] = {0,0,0,0};
    for (int k=0;k<4;k++) for (int j=0;j<4;j++)
        col[j] |= ((b >> (4*k+j)) & 1U) << k;
    unsigned out=0;
    for (int i=0;i<4;i++) {
        unsigned row=(a >> (4*i)) & 15U;
        for (int j=0;j<4;j++)
            out |= (unsigned)__builtin_parity(row & col[j]) << (4*i+j);
    }
    return (uint16_t)out;
}

// P*E_{r,s}, where k=4*r+s.
static inline uint16_t mul_right_unit(uint16_t p, int k) {
    int r=k/4, s=k%4;
    unsigned out=0;
    for (int i=0;i<4;i++) out |= ((p >> (4*i+r)) & 1U) << (4*i+s);
    return (uint16_t)out;
}

// E_{r,s}*P.
static inline uint16_t mul_left_unit(uint16_t p, int k) {
    int r=k/4, s=k%4;
    unsigned out=0;
    for (int j=0;j<4;j++) out |= ((p >> (4*s+j)) & 1U) << (4*r+j);
    return (uint16_t)out;
}

// a*E_{r,s}*b = (column r of a)(row s of b).
static inline uint16_t unit_middle(uint16_t a, uint16_t b, int k) {
    int r=k/4, s=k%4;
    unsigned out=0;
    for (int i=0;i<4;i++) for (int j=0;j<4;j++)
        out |= (((a >> (4*i+r)) & 1U) & ((b >> (4*s+j)) & 1U)) << (4*i+j);
    return (uint16_t)out;
}

static inline int parity6(int mask) {
    return __builtin_parity((unsigned)mask);
}

static inline int rank16(std::array<uint16_t,16> v, int stop) {
    std::array<uint16_t,16> basis{};
    int rank=0;
    for (int k=0;k<16;k++) {
        uint16_t x=v[k];
        while (x) {
            int p=31-__builtin_clz((unsigned)x);
            if (basis[p]) x ^= basis[p];
            else { basis[p]=x; rank++; break; }
        }
        if (rank>=stop) return rank;
    }
    return rank;
}

static inline int trace4(uint16_t x) {
    return ((x>>0)^(x>>5)^(x>>10)^(x>>15))&1;
}

struct Witness { int a=-1,b=-1,rank=-1; uint64_t pairs=0; };

int main(int argc, char** argv) {
    uint64_t limit = argc>1 ? strtoull(argv[1],nullptr,10) : 1000000;
    std::array<Witness,64> wit;
    int remaining=0;
    for (int mask=1;mask<64;mask++) {
        int S=parity6(mask);
        // S != 0 is already proved by f(x,I,I)=S*x; search only S=0.
        if (!S) { remaining++; }
    }
    std::vector<int> order;
    auto add=[&](int x) {
        x &= 0xffff;
        if (x && std::find(order.begin(),order.end(),x)==order.end()) order.push_back(x);
    };
    add(0x8421); // identity
    for (int k=0;k<16;k++) add(1<<k); // matrix units
    for (int x=0;x<16;x++) { // diagonal matrices
        int a=0; for (int i=0;i<4;i++) if ((x>>i)&1) a|=1<<(4*i+i); add(a);
    }
    std::array<int,4> perm{0,1,2,3}; // permutation matrices
    do { int a=0; for (int i=0;i<4;i++) a|=1<<(4*i+perm[i]); add(a); }
    while (std::next_permutation(perm.begin(),perm.end()));
    for (int x=0;x<16;x++) { // both companion orientations
        int a=0,b=0;
        for (int i=1;i<4;i++) { a|=1<<(4*i+i-1); b|=1<<(4*(i-1)+i); }
        for (int i=0;i<4;i++) if ((x>>i)&1) { a|=1<<(4*i+3); b|=1<<(4*3+i); }
        add(a); add(b);
    }
    auto rev16=[](int x) { int y=0; for (int i=0;i<16;i++) y|=((x>>i)&1)<<(15-i); return y; };
    for (int x=0;x<256;x++) { add(x); add(x<<8); add(rev16(x)); add(rev16(x<<8)); }
    for (int x=0;x<16;x++) add(x*0x1111);
    std::printf("# M_4(F_2), deterministic structured pair order; matrices=%zu\n",order.size());
    std::printf("# mask c0 c1 c2 c3 c4 c5 E O S target_rank a b rank pairs_tested a_hex b_hex\n");
    uint64_t tested=0;
    bool done=false;
    for (int ai=0;ai<(int)order.size() && !done;ai++) for (int bi=0;bi<(int)order.size();bi++) {
        int a=order[ai], b=order[bi];
        if (tested>=limit) { done=true; break; }
        tested++;
        uint16_t p=mul((uint16_t)a,(uint16_t)b), q=mul((uint16_t)b,(uint16_t)a);
        std::array<std::array<uint16_t,16>,6> w;
        for (int k=0;k<16;k++) {
            w[0][k]=mul_right_unit(p,k);       // a b E
            w[1][k]=unit_middle((uint16_t)a,(uint16_t)b,k); // a E b
            w[2][k]=mul_right_unit(q,k);       // b a E
            w[3][k]=unit_middle((uint16_t)b,(uint16_t)a,k); // b E a
            w[4][k]=mul_left_unit(p,k);        // E a b
            w[5][k]=mul_left_unit(q,k);        // E b a
        }
        for (int mask=1;mask<64;mask++) {
            if (wit[mask].a>=0) continue;
            int S=parity6(mask);
            if (S) continue;
            int E=((mask>>0)^(mask>>3)^(mask>>4))&1;
            int O=((mask>>1)^(mask>>2)^(mask>>5))&1;
            int target=(E==0 && O==0)?15:16;
            std::array<uint16_t,16> v{};
            for (int k=0;k<16;k++) for (int j=0;j<6;j++)
                if ((mask>>j)&1) v[k]^=w[j][k];
            int r=rank16(v,target);
            if (r==target) {
                // A W form has all outputs in sl_4; check this independently of rank.
                if (target==15) for (int k=0;k<16;k++) if (trace4(v[k])) {
                    std::fprintf(stderr,"internal trace error mask=%d\n",mask); return 2;
                }
                wit[mask]={a,b,r,tested};
                remaining--;
                int c[6]; for (int j=0;j<6;j++) c[j]=(mask>>j)&1;
                std::printf("%d %d %d %d %d %d %d %d %d %d %d %d %d %d %llu %04x %04x\n",
                    mask,c[0],c[1],c[2],c[3],c[4],c[5],E,O,S,target,a,b,r,
                    (unsigned long long)tested,a,b);
                std::fflush(stdout);
                if (remaining==0) { done=true; break; }
            }
        }
    }
    std::fprintf(stderr,"tested=%llu remaining=%d\n",(unsigned long long)tested,remaining);
    for (int mask=1;mask<64;mask++) if (!parity6(mask) && wit[mask].a<0)
        std::printf("UNRESOLVED %d\n",mask);
    // This is a deterministic witness search, not a completeness assertion.
    // UNRESOLVED forms are handled by the structural proofs in report.md.
    return 0;
}
