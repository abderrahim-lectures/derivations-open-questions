// Exact exhaustive scan of all 2^24 multilinear degree-4 polynomials on M_2(F_2),
// reduced by the S_4 (variable relabeling) x C_2 (reversal) symmetry of order 48.
// For fixed (a,b,c), f(a,b,c,d) = L_{a,b,c}(d) is linear in d, so image is
// union over 16^3=4096 triples of Im L_{a,b,c}.
#include <bits/stdc++.h>
using namespace std;

static int mul16[16][16];
static inline int matmul(int A,int B){
    int a00=A&1,a01=(A>>1)&1,a10=(A>>2)&1,a11=(A>>3)&1;
    int b00=B&1,b01=(B>>1)&1,b10=(B>>2)&1,b11=(B>>3)&1;
    int c00=(a00&b00)^(a01&b10), c01=(a00&b01)^(a01&b11);
    int c10=(a10&b00)^(a11&b10), c11=(a10&b01)^(a11&b11);
    return c00 | (c01<<1) | (c10<<2) | (c11<<3);
}
static uint16_t spanmask[65536]; // image subspace bitmask of a 4x4 F_2 matrix map
static inline int apply_map(int map, int x){ // not needed
    int out=0; for(int j=0;j<4;j++) if((x>>j)&1) out ^= (map>>(4*j))&15; return out;
}
int main(){
    for(int a=0;a<16;a++)for(int b=0;b<16;b++) mul16[a][b]=matmul(a,b);
    // spanmask: for each 16-bit map (4 images of basis as 4-bit ints)
    for(int M=0;M<65536;M++){
        int mask=1; // {0}
        for(int j=0;j<4;j++){
            int v=(M>>(4*j))&15;
            if(v==0) continue;
            // extend subspace mask: for each x in mask add x^v
            int nm=mask;
            for(int x=0;x<16;x++) if((mask>>x)&1) nm |= 1<<(x^v);
            mask=nm;
        }
        spanmask[M]=(uint16_t)mask;
    }
    // word list: permutations of (0,1,2,3)
    vector<array<int,4>> perms; array<int,4> p={0,1,2,3};
    do{perms.push_back(p);}while(next_permutation(p.begin(),p.end()));
    int W=perms.size(); // 24
    // symmetry generators acting on word positions: relabel variables by transpositions
    // (0 1), (1 2), (2 3), plus reversal.
    vector<array<int,24>> genperm;
    auto word_index=[&](array<int,4> w){ for(int i=0;i<24;i++) if(perms[i]==w) return i; return -1; };
    vector<array<int,4>> varperm = {{{1,0,2,3}},{{0,2,1,3}},{{0,1,3,2}}};
    for(auto &vp:varperm){
        array<int,24> gp;
        for(int i=0;i<24;i++){array<int,4> w; for(int j=0;j<4;j++) w[j]=vp[perms[i][j]]; gp[i]=word_index(w);}
        genperm.push_back(gp);
    }
    { array<int,24> gp; for(int i=0;i<24;i++){array<int,4> w={perms[i][3],perms[i][2],perms[i][1],perms[i][0]}; gp[i]=word_index(w);} genperm.push_back(gp); }
    // build split lookup tables for each generator: input bit position is word index in coefficient mask
    // gen action: new coefficient vector c' where c'_{gp[i]} = c_i  (relabeling maps word i to position gp[i])
    int NG=genperm.size();
    static uint32_t gtab_lo[4][4096], gtab_hi[4][4096];
    for(int g=0;g<NG;g++){
        for(int m=0;m<4096;m++){
            uint32_t out=0;
            for(int i=0;i<12;i++) if((m>>i)&1) out |= 1u<<genperm[g][i];
            gtab_lo[g][m]=out;
        }
        for(int m=0;m<4096;m++){
            uint32_t out=0;
            for(int i=0;i<12;i++) if((m>>i)&1) out |= 1u<<genperm[g][i+12];
            gtab_hi[g][m]=out;
        }
    }
    // enumerate orbits of nonzero masks
    const int TOTAL=1<<24;
    vector<uint8_t> visited(TOTAL/8+1,0);
    auto is_visited=[&](uint32_t x){return (visited[x>>3]>>(x&7))&1;};
    auto set_visited=[&](uint32_t x){visited[x>>3]|=1<<(x&7);};
    vector<pair<uint32_t,int>> reps; reps.reserve(400000);
    vector<uint32_t> queue; queue.reserve(64);
    for(uint32_t v=1; v<TOTAL; v++){
        if(is_visited(v)) continue;
        queue.clear(); queue.push_back(v); set_visited(v);
        for(size_t qi=0;qi<queue.size();qi++){
            uint32_t x=queue[qi];
            for(int g=0;g<NG;g++){
                uint32_t y=gtab_lo[g][x&4095] | gtab_hi[g][x>>12];
                if(!is_visited(y)){set_visited(y); queue.push_back(y);}
            }
        }
        reps.push_back({v,(int)queue.size()});
    }
    fprintf(stderr,"orbits of nonzero masks: %zu (group gen order<=48)\n",reps.size());

    // Precompute triple tables:
    // For each triple t=(a,b,c): for each of 24 words compute 16-bit linear map d -> U d V.
    // Split into first 12 and last 12 words; build XOR tables for 12-bit submasks.
    // Store transposed: A[submask*4096 + t], B[submask*4096 + t].
    const int T=4096;
    vector<uint16_t> A(4096*T), B(4096*T);
    uint16_t smalltab[4096];
    int tidx=0;
    for(int a=0;a<16;a++)for(int b=0;b<16;b++)for(int c=0;c<16;c++,tidx++){
        int arr[3]={a,b,c};
        // all ordered products of subsets of (a,b,c): key mask of used indices in order
        // compute prefix U and suffix V directly per word (length <=3)
        uint16_t wmap[24];
        for(int wi=0;wi<24;wi++){
            int pos=-1; for(int j=0;j<4;j++) if(perms[wi][j]==3) pos=j;
            int U=1, V=1; // identity matrix bits: 1<<0 | 1<<3 = 1|8 = 9
            // wait identity 2x2 over F2 is bits 0 and 3 => 1 | 8 = 9
            U=9; V=9;
            for(int j=0;j<pos;j++) U=mul16[U][arr[perms[wi][j]]];
            for(int j=pos+1;j<4;j++) V=mul16[V][arr[perms[wi][j]]];
            // map d -> U d V encoded as 4 images of basis e0..e3 (e_j = 1<<j)
            uint16_t m=0;
            for(int j=0;j<4;j++){
                int ej=1<<j;
                int val=mul16[mul16[U][ej]][V];
                m |= (uint16_t)(val << (4*j));
            }
            wmap[wi]=m;
        }
        // build XOR tables for words 0..11 and 12..23
        smalltab[0]=0;
        for(int m=1;m<4096;m++){
            int lb=__builtin_ctz(m);
            smalltab[m]=smalltab[m^(1<<lb)] ^ wmap[lb];
        }
        for(int m=0;m<4096;m++) A[m*T+tidx]=smalltab[m];
        smalltab[0]=0;
        for(int m=1;m<4096;m++){
            int lb=__builtin_ctz(m);
            smalltab[m]=smalltab[m^(1<<lb)] ^ wmap[12+lb];
        }
        for(int m=0;m<4096;m++) B[m*T+tidx]=smalltab[m];
    }
    fprintf(stderr,"triple tables built\n");
    long long fails=0;
    map<int,long long> sizeDist, orbitSizeDist, weighted;
    vector<string> examples;
    vector<uint32_t> failreps;
    // also count orbit sizes distribution
    for(size_t ri=0; ri<reps.size(); ri++){
        uint32_t rep=reps[ri].first; int osz=reps[ri].second;
        orbitSizeDist[osz]++;
        int lo=rep&4095, hi=rep>>12;
        const uint16_t *pa=&A[lo*T], *pb=&B[hi*T];
        uint16_t im=0;
        int npairs=0;
        for(int t=0;t<T;t++){
            uint16_t M=pa[t]^pb[t];
            im |= spanmask[M];
            if(im==0xFFFF){break;}
        }
        int sz=__builtin_popcount((unsigned)im);
        sizeDist[sz]++;
        weighted[sz]+=osz;
        // closure check
        bool ok=true; int bu=-1,bv=-1,bs=-1;
        for(int u=0;u<16 && ok;u++) if((im>>u)&1) for(int v=0;v<16;v++) if((im>>v)&1){
            int s=u^v;
            if(!((im>>s)&1)){ok=false;bu=u;bv=v;bs=s;break;}
        }
        // classify nontrivial small images
        if(sz==2){
            // must equal {0, I}; I encoding 2x2 F2 identity = bits 0,3 = 1|8 = 9
            bool iscentral = (((im>>0)&1) && ((im>>9)&1));
            if(!iscentral){ printf("NONCENTRAL size2 rep=%u im=%u\n",rep,(unsigned)im); }
        }
        if(sz==8){
            bool issl=true;
            for(int e=0;e<16;e++){
                bool tz = (((e>>0)&1)^((e>>3)&1))==0;
                bool inb = ((im>>e)&1)!=0;
                if(tz!=inb){issl=false;break;}
            }
            if(!issl){ printf("NONSL size8 rep=%u im=%u\n",rep,(unsigned)im); }
        }
        if(!ok){
            fails++;
            failreps.push_back(rep);
            if(examples.size()<50){
                char buf[512]; snprintf(buf,sizeof buf,"rep=%u (24-bit mask) size=%d u=%d v=%d sum=%d words:",rep,sz,bu,bv,bs);
                string s=buf;
                for(int wi=0;wi<24;wi++) if((rep>>wi)&1){
                    char w[16]; snprintf(w,sizeof w," %d%d%d%d",perms[wi][0],perms[wi][1],perms[wi][2],perms[wi][3]);
                    s+=w;
                }
                examples.push_back(s);
            }
        }
    }
    printf("M_2(F_2) degree 4: nonzero coefficient masks 2^24-1 = %d\n",TOTAL-1);
    printf("orbits under S_4 x reversal (order 48): %zu\n",reps.size());
    printf("closure failures among orbit reps: %lld\n",fails);
    for(auto &s:examples) printf("FAIL %s\n",s.c_str());
    printf("image size distribution over orbits:\n");
    for(auto &kv:sizeDist) printf("  size %d : %lld orbits\n",kv.first,kv.second);
    printf("orbit size distribution:\n");
    for(auto &kv:orbitSizeDist) printf("  orbit size %d : %lld reps\n",kv.first,kv.second);
    printf("polynomial-weighted image size distribution (check sum 16777215):\n");
    long long tot=0; for(auto &kv:weighted){ printf("  size %d : %lld polys\n",kv.first,kv.second); tot+=kv.second; }
    printf("  total nonzero polys: %lld\n",tot);
    // save failing reps if any
    if(!failreps.empty()){
        FILE*f=fopen("results/bd84-m2-f2-deg4-fails.txt","w");
        for(auto r:failreps) fprintf(f,"%u\n",r);
        fclose(f);
    }
    return 0;
}
