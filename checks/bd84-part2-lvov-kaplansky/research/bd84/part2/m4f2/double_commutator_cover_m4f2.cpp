// Exact cover of sl_4(F_2) by double-commutator images ad_A^2.
// In characteristic two ad_A^2(B) = A^2 B + B A^2.
// This certifies the proper cubic orbit represented by mask 30:
// f(A,A,B) = [[A,B],A] = [A,[A,B]].
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <vector>

static constexpr int N=1<<16;
static inline uint16_t mul(uint16_t a,uint16_t b) {
    unsigned col[4]={0,0,0,0};
    for(int k=0;k<4;k++) for(int j=0;j<4;j++) col[j]|=((b>>(4*k+j))&1U)<<k;
    unsigned out=0;
    for(int i=0;i<4;i++) { unsigned row=(a>>(4*i))&15U;
        for(int j=0;j<4;j++) out|=(unsigned)__builtin_parity(row&col[j])<<(4*i+j); }
    return (uint16_t)out;
}
static inline uint16_t right_unit(uint16_t p,int k) {
    int r=k/4,s=k%4; unsigned out=0;
    for(int i=0;i<4;i++) out|=((p>>(4*i+r))&1U)<<(4*i+s);
    return (uint16_t)out;
}
static inline uint16_t left_unit(uint16_t p,int k) {
    int r=k/4,s=k%4; unsigned out=0;
    for(int j=0;j<4;j++) out|=((p>>(4*s+j))&1U)<<(4*r+j);
    return (uint16_t)out;
}
static inline int trace4(uint16_t x) { return ((x>>0)^(x>>5)^(x>>10)^(x>>15))&1; }

static std::array<uint64_t,N/64> image;
static std::array<uint16_t,N> elems;
static int image_count=0;

static int add_image(const std::array<uint16_t,16>& cols,int a) {
    std::array<uint16_t,16> basis{};
    for(uint16_t x:cols) {
        while(x) {
            int p=31-__builtin_clz((unsigned)x);
            if(basis[p]) x^=basis[p];
            else { basis[p]=x; break; }
        }
    }
    int count=1; elems[0]=0;
    for(int p=15;p>=0;p--) if(basis[p]) {
        int old=count;
        for(int i=0;i<old;i++) elems[count++]=elems[i]^basis[p];
    }
    int added=0;
    for(int i=0;i<count;i++) {
        uint16_t x=elems[i];
        if(trace4(x)) { std::fprintf(stderr,"nonzero trace output A=%04x x=%04x\n",a,x); std::exit(2); }
        uint64_t bit=1ULL<<(x&63);
        if(!(image[x>>6]&bit)) { image[x>>6]|=bit; image_count++; added++; }
    }
    return added;
}

int main() {
    int target=0;
    for(int x=0;x<N;x++) if(!trace4(x)) target++;
    if(target!=32768) return 2;
    std::vector<int> cover;
    std::printf("# A rank added total; union of im(B -> [A,[A,B]]) over listed A\n");
    for(int a=0;a<N && image_count<target;a++) {
        uint16_t p=mul((uint16_t)a,(uint16_t)a);
        std::array<uint16_t,16> cols;
        for(int k=0;k<16;k++) cols[k]=right_unit(p,k)^left_unit(p,k);
        // Recompute rank for reporting and add the actual subspace to the union.
        std::array<uint16_t,16> basis{}; int rank=0;
        for(uint16_t x:cols) while(x) { int q=31-__builtin_clz((unsigned)x);
            if(basis[q]) x^=basis[q]; else { basis[q]=x; rank++; break; } }
        int before=image_count;
        int added=add_image(cols,a);
        if(added) {
            cover.push_back(a);
            std::printf("%04x %d %d %d\n",a,rank,added,image_count);
        }
        (void)before;
    }
    std::fprintf(stderr,"target=%d covered=%d listed_A=%zu\n",target,image_count,cover.size());
    std::printf("# FINAL covered=%d target=%d listed_A=%zu\n",image_count,target,cover.size());
    return image_count==target?0:1;
}
