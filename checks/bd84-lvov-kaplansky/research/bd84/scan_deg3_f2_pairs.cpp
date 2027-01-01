// Exact scan of all multilinear degree-3 polynomials on M_d(F_2), d=2,3,
// using linearity in the third variable: for fixed (a,b), f(a,b,.) is a
// linear map L_{a,b}: M_d(F_2)->M_d(F_2); image = union over (a,b) of Im L_{a,b}.
// Word order: c0:012, c1:021, c2:102, c3:120, c4:201, c5:210
// (x1x2x3, x1x3x2, x2x1x3, x2x3x1, x3x1x2, x3x2x1).
#include <bits/stdc++.h>
using namespace std;

int D, B, N; // B = d*d, N = 2^B
vector<vector<uint16_t>> mulT;
static inline int vec_mul(int A, int Bm, int d){ // matrix product over F_2, bits d*i+j
    int C=0;
    for(int i=0;i<d;i++)for(int j=0;j<d;j++){
        int s=0;
        for(int k=0;k<d;k++) s ^= ((A>>(d*i+k))&1) & ((Bm>>(d*k+j))&1);
        C |= s<<(d*i+j);
    }
    return C;
}

struct Res { long long fails; map<int,int> sizeDist; vector<string> examples; };

Res scan_all(int d){
    D=d; B=d*d; N=1<<B;
    mulT.assign(N, vector<uint16_t>(N));
    for(int A=0;A<N;A++)for(int Bm=0;Bm<N;Bm++) mulT[A][Bm]=vec_mul(A,Bm,d);
    // precompute the six basis-image tables for every pair (a,b)
    // store: for each pair index p=a*N+b, six arrays of B uint16_t values
    // We'll process pairs on the fly per polynomial? Better store in flat vector.
    vector<array<array<uint16_t,9>,6>> tab(N*N);
    vector<int> basis(B);
    for(int k=0;k<B;k++) basis[k]=1<<k;
    for(int a=0;a<N;a++)for(int b=0;b<N;b++){
        int ab=mulT[a][b], ba=mulT[b][a];
        auto &T=tab[a*N+b];
        for(int k=0;k<B;k++){
            int E=basis[k];
            T[0][k]=mulT[ab][E]; // (ab) E
            T[1][k]=mulT[ba][E]; // (ba) E
            T[2][k]=mulT[mulT[a][E]][b]; // a E b
            T[3][k]=mulT[mulT[b][E]][a]; // b E a
            T[4][k]=mulT[E][ab]; // E (ab)
            T[5][k]=mulT[E][ba]; // E (ba)
        }
    }
    fprintf(stderr,"d=%d: N=%d pairs=%d table built\n",d,N,N*N);
    Res res; res.fails=0;
    // powerset of 6 coefficients; bit k = c_k
    for(int mask=1; mask<64; mask++){
        // accumulate image bitset over N elements: for N<=512 use array<uint64_t,8>
        int words=(N+63)/64;
        vector<uint64_t> im(words,0);
        int fullcount=0;
        for(int a=0;a<N && fullcount<N;a++)for(int b=0;b<N && fullcount<N;b++){
            const auto &T=tab[a*N+b];
            int v[9];
            for(int k=0;k<B;k++){
                int x=0;
                if(mask&1) x^=T[0][k];
                if(mask&2) x^=T[2][k];
                if(mask&4) x^=T[1][k];
                if(mask&8) x^=T[3][k];
                if(mask&16) x^=T[4][k];
                if(mask&32) x^=T[5][k];
                v[k]=x;
            }
            // span of v[0..B-1] over F_2; build reduced basis
            int bvec[9]; int rank=0;
            for(int k=0;k<B;k++){
                int x=v[k];
                for(int r=0;r<rank;r++){
                    int hb=31-__builtin_clz(bvec[r]);
                    if((x>>hb)&1) x^=bvec[r];
                }
                if(x){
                    // insert keeping highest-bit ordering
                    bvec[rank++]=x;
                    // simple sort descending by msb
                    for(int r=rank-1;r>0;r--){
                        int m1=31-__builtin_clz(bvec[r]), m2=31-__builtin_clz(bvec[r-1]);
                        if(m1>m2) swap(bvec[r],bvec[r-1]); else break;
                    }
                }
            }
            // enumerate subspace elements: start {0}, extend
            static int elems[512]; int cnt=1; elems[0]=0;
            for(int r=0;r<rank;r++){
                int base=cnt;
                for(int t=0;t<base;t++) elems[cnt++]=elems[t]^bvec[r];
            }
            for(int t=0;t<cnt;t++){
                int e=elems[t];
                uint64_t bit=1ULL<<(e&63);
                uint64_t &w=im[e>>6];
                if(!(w&bit)){ w|=bit; fullcount++; }
            }
        }
        int sz=fullcount;
        res.sizeDist[sz]++;
        int ev=((mask>>0)&1)^((mask>>3)&1)^((mask>>4)&1);
        int od=((mask>>1)&1)^((mask>>2)&1)^((mask>>5)&1);
        bool inW=(ev==0&&od==0);
        if(d==3 && inW){
            // compare im with trace-zero set (bits 0,4,8 sum mod 2 == 0 for encoding d*i+j)
            bool eq=true;
            for(int e=0;e<N;e++){
                int tr=((e>>0)&1)^((e>>4)&1)^((e>>8)&1);
                bool intz=(tr==0);
                bool inb=((im[e>>6]>>(e&63))&1)!=0;
                if(intz!=inb){eq=false;break;}
            }
            printf("W-mask %d size %d trZeroEquality=%d\n",mask,sz,(int)eq);
        }
        // closure check on im bitset
        vector<int> el; el.reserve(sz);
        for(int e=0;e<N;e++) if((im[e>>6]>>(e&63))&1) el.push_back(e);
        bool ok=true; int bu=0,bv=0,bs=0;
        for(size_t i=0;i<el.size() && ok;i++)for(size_t j=0;j<el.size();j++){
            int s=el[i]^el[j];
            if(!((im[s>>6]>>(s&63))&1)){ok=false;bu=el[i];bv=el[j];bs=s;break;}
        }
        if(!ok){
            res.fails++;
            if(res.examples.size()<30){
                char buf[256]; snprintf(buf,sizeof buf,"mask=%d (bits c0..c5) size=%d u=%d v=%d sum=%d",mask,sz,bu,bv,bs);
                res.examples.push_back(buf);
                // also print words
            }
        }
        // print verbose summary per mask? Only failures and size class for d=2
        if(d==2 || d==3){
            printf("mask %02d W=%d size %d closed %s\n",mask,(int)inW,sz,ok?"yes":"NO");
        }
    }
    return res;
}

int main(int argc,char**argv){
    int d = argc>1?atoi(argv[1]):2;
    Res res=scan_all(d);
    printf("M_%d(F_2) degree 3: nonzero polynomials 63\n",d);
    printf("closure failures: %lld\n",res.fails);
    for(auto &s:res.examples) printf("FAIL %s\n",s.c_str());
    printf("image size distribution:\n");
    for(auto &kv:res.sizeDist) printf("  size %d : %d polys\n",kv.first,kv.second);
    return 0;
}
