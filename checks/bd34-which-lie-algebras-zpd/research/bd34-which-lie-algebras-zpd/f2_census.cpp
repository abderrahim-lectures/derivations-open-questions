#include <cstdio>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <cstring>
using namespace std;
static int pairs[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
inline int getb(uint32_t code,int i,int j){
    if(i==j) return 0;
    if(i>j){int t=i;i=j;j=t;}
    int idx=-1;
    for(int k=0;k<6;k++) if(pairs[k][0]==i&&pairs[k][1]==j){idx=k;break;}
    return (code>>(4*idx))&15;
}
inline bool is_lie(uint32_t code){
    for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)for(int k=j+1;k<4;k++){
        int pr[3][3]={{i,j,k},{k,i,j},{j,k,i}};
        for(int c=0;c<4;c++){
            int val=0;
            for(int t=0;t<3;t++){
                int a=pr[t][0],b=pr[t][1],cc=pr[t][2];
                int vab=getb(code,a,b);
                for(int r=0;r<4;r++) if((vab>>r)&1) val ^= (getb(code,r,cc)>>c)&1;
            }
            if(val) return false;
        }
    }
    return true;
}
struct G { uint8_t L[16]; uint8_t mask[6]; int mat[4]; int inv[4]; };
// mask[q] = 6-bit mask of source wedges p appearing in beta^g(e_qpair) when expressed via g(B_p)
int main(int argc, char** argv){
    const char* outpath = argc > 1 ? argv[1] : ".scratch/bd34/f2_orbits.txt";
    vector<G> gs;
    for(int a=0;a<16;a++)for(int b=0;b<16;b++)for(int c=0;c<16;c++)for(int d=0;d<16;d++){
        int cols[4]={a,b,c,d};
        int basis[4]; int rank=0;
        for(int i=0;i<4;i++){
            int v=cols[i];
            for(int j=0;j<rank;j++){
                int p=31-__builtin_clz(basis[j]);
                if((v>>p)&1) v^=basis[j];
            }
            if(v){ basis[rank++]=v; }
        }
        if(rank!=4) continue;
        G g; memset(&g,0,sizeof(g));
        for(int i=0;i<4;i++) g.mat[i]=cols[i];
        for(int v=0;v<16;v++){
            int out=0;
            for(int i=0;i<4;i++) if((v>>i)&1) out^=g.mat[i];
            g.L[v]=out;
        }
        // invert g: find inv[i] with g(inv[i])=e_i
        for(int i=0;i<4;i++){
            for(int v=0;v<16;v++) if(g.L[v]==(1<<i)){ g.inv[i]=v; break; }
        }
        // for each target wedge pair q=(i,j), compute coefficients of beta(g^{-1}e_i, g^{-1}e_j) in source wedge basis
        for(int q=0;q<6;q++){
            int i=pairs[q][0], j=pairs[q][1];
            int u=g.inv[i], v=g.inv[j];
            int mask=0;
            for(int p=0;p<6;p++){
                int aa=pairs[p][0], bb=pairs[p][1];
                int coeff=((u>>aa)&1)*((v>>bb)&1) ^ ((u>>bb)&1)*((v>>aa)&1);
                if(coeff) mask|=(1<<p);
            }
            g.mask[q]=mask;
        }
        gs.push_back(g);
    }
    fprintf(stderr,"group size %zu\n",gs.size());
    vector<uint32_t> surv;
    surv.reserve(40000);
    for(uint32_t code=0; code<(1u<<24); ++code) if(is_lie(code)) surv.push_back(code);
    fprintf(stderr,"survivors %zu\n",surv.size());
    vector<uint8_t> seen(1u<<24,0);
    struct Orbit { uint32_t rep; uint32_t size; };
    vector<Orbit> orbits;
    for(uint32_t code: surv){
        if(seen[code]) continue;
        uint32_t newcnt=0;
        for(const G &g: gs){
            // compute g·code = beta^g
            int col[6]={0,0,0,0,0,0};
            for(int q=0;q<6;q++){
                int m=g.mask[q];
                int val=0;
                for(int p=0;p<6;p++) if((m>>p)&1){
                    int bp=(code>>(4*p))&15;
                    val ^= g.L[bp];
                }
                col[q]=val;
            }
            uint32_t out=0; for(int q=0;q<6;q++) out|=(uint32_t)col[q]<<(4*q);
            if(!seen[out]){ seen[out]=1; newcnt++; }
            // sanity: identity should reproduce; check out is lie on first few? skip
        }
        orbits.push_back({code,newcnt});
    }
    // check all survivors were marked
    size_t unmarked=0; for(uint32_t code: surv) if(!seen[code]) unmarked++;
    long long sum=0; for(auto&o:orbits) sum+=o.size;
    printf("F2 census: group_size=%zu survivors=%zu orbits=%zu unmarked=%zu sum_orbit_sizes=%lld\n",
           gs.size(), surv.size(), orbits.size(), unmarked, sum);
    FILE* f=fopen(outpath,"w");
    if(!f){ fprintf(stderr,"cannot open %s\n", outpath); return 1; }
    for(auto &o: orbits) fprintf(f,"%u %u\n",o.rep,o.size);
    fclose(f);
    return 0;
}
