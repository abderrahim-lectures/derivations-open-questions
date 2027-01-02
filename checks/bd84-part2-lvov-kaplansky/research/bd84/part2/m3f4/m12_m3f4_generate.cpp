// BD-84 member m12: exact M_3(F_4) cubic image certificate generator.
// F_4 = F_2[w]/(w^2+w+1), elements 0,1,w,w+1 encoded 0,1,2,3.
// Matrices use base-4 digits M[0][0],M[0][1],...,M[2][2].
// Word order: 012,021,102,120,201,210.
//
// The image is invariant under simultaneous conjugation.  For each coefficient
// orbit in the remaining case S=0,u=1 we find an explicit evaluation in every
// conjugacy class of M_3(F_4).  The final certificate is checked by a separate
// program; no pair-orbit enumeration or random search is used.
#include <bits/stdc++.h>
using namespace std;

static constexpr int Q=4, D=3, B=9, N=4096*64; // 4^9 = 262144
static constexpr int WORDS_N=6;
static const array<array<int,3>,6> WORD{{
    {{0,1,2}},{{0,2,1}},{{1,0,2}},{{1,2,0}},{{2,0,1}},{{2,1,0}}
}};
static int MUL[4][4] = {
    {0,0,0,0},{0,1,2,3},{0,2,3,1},{0,3,1,2}
};
static int INV[4] = {0,1,3,2};
static uint8_t dig[N][B];
static uint32_t scaleTab[4][N];
static uint32_t (*rowMul)[N];

static inline int digit(uint32_t x,int k){ return (x>>(2*k))&3; }
static inline uint32_t encode(const array<int,B>& d){
    uint32_t x=0; for(int k=B-1;k>=0;--k)x=x*4+d[k]; return x;
}
static inline uint32_t addMat(uint32_t a,uint32_t b){ return a^b; } // characteristic two
static inline uint32_t smul(int a,uint32_t x){ return scaleTab[a][x]; }

static void initField(){
    for(int x=0;x<N;++x){
        int y=x;
        for(int k=0;k<B;++k){ dig[x][k]=y&3; y>>=2; }
    }
    for(int a=0;a<4;++a) for(int x=0;x<N;++x){
        uint32_t y=0;
        for(int k=0;k<B;++k) y |= uint32_t(MUL[a][dig[x][k]])<<(2*k);
        scaleTab[a][x]=y;
    }
    rowMul = new uint32_t[64][N];
    for(int r=0;r<64;++r){
        int v[3]={r&3,(r>>2)&3,(r>>4)&3};
        for(int x=0;x<N;++x){
            uint32_t out=0;
            for(int j=0;j<3;++j){
                int s=0;
                for(int k=0;k<3;++k)s ^= MUL[v[k]][dig[x][3*k+j]];
                out |= uint32_t(s)<<(2*j);
            }
            rowMul[r][x]=out;
        }
    }
}

static inline uint32_t mulFast(uint32_t a,uint32_t b){
    return rowMul[a&63][b] | (rowMul[(a>>6)&63][b]<<6) | (rowMul[(a>>12)&63][b]<<12);
}

// Deliberately direct arithmetic, also used to audit every generated witness.
static uint32_t mulDirect(uint32_t a,uint32_t b){
    uint32_t out=0;
    for(int i=0;i<3;++i)for(int j=0;j<3;++j){
        int s=0;
        for(int k=0;k<3;++k)s ^= MUL[digit(a,3*i+k)][digit(b,3*k+j)];
        out |= uint32_t(s)<<(2*(3*i+j));
    }
    return out;
}

static uint32_t evalDirect(const array<int,6>& c,uint32_t a,uint32_t b,uint32_t cc){
    uint32_t x[3]={a,b,cc}, out=0;
    for(int w=0;w<6;++w)if(c[w]){
        auto p=WORD[w];
        uint32_t v=mulDirect(mulDirect(x[p[0]],x[p[1]]),x[p[2]]);
        out ^= smul(c[w],v);
    }
    return out;
}

static uint32_t inverseDirect(uint32_t a){
    int m[3][6]{};
    for(int i=0;i<3;++i)for(int j=0;j<3;++j){
        m[i][j]=digit(a,3*i+j); m[i][3+j]=(i==j);
    }
    for(int col=0;col<3;++col){
        int p=col; while(p<3 && m[p][col]==0)++p;
        if(p==3)return UINT32_MAX;
        for(int j=0;j<6;++j)swap(m[col][j],m[p][j]);
        int iv=INV[m[col][col]];
        for(int j=0;j<6;++j)m[col][j]=MUL[iv][m[col][j]];
        for(int r=0;r<3;++r)if(r!=col && m[r][col]){
            int f=m[r][col];
            for(int j=0;j<6;++j)m[r][j] ^= MUL[f][m[col][j]];
        }
    }
    uint32_t out=0;
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)out|=uint32_t(m[i][3+j])<<(2*(3*i+j));
    return out;
}

static int matrixRank(uint32_t a){
    int m[3][3];
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)m[i][j]=digit(a,3*i+j);
    int rank=0;
    for(int col=0;col<3 && rank<3;++col){
        int p=rank; while(p<3 && !m[p][col])++p;
        if(p==3)continue;
        for(int j=0;j<3;++j)swap(m[rank][j],m[p][j]);
        int iv=INV[m[rank][col]];
        for(int j=0;j<3;++j)m[rank][j]=MUL[iv][m[rank][j]];
        for(int r=0;r<3;++r)if(r!=rank && m[r][col]){
            int f=m[r][col];
            for(int j=0;j<3;++j)m[r][j]^=MUL[f][m[rank][j]];
        }
        ++rank;
    }
    return rank;
}

static vector<uint32_t> makeGenerators(){
    vector<uint32_t> g;
    uint32_t I=0; for(int i=0;i<3;++i)I|=1u<<(2*(3*i+i));
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)if(i!=j){
        g.push_back(I|(1u<<(2*(3*i+j))));
    }
    g.push_back((2u<<(2*0))|(1u<<(2*4))|(1u<<(2*8))); // diag(w,1,1)
    g.push_back((1u<<(2*1))|(1u<<(2*3))|(1u<<(2*8))); // swap first two basis vectors
    sort(g.begin(),g.end()); g.erase(unique(g.begin(),g.end()),g.end());
    return g;
}

static vector<int> classId;
static vector<uint32_t> classRep;
static int glOrder=0;

static void buildClasses(){
    auto gens=makeGenerators();
    uint32_t I=0; for(int i=0;i<3;++i)I|=1u<<(2*(3*i+i));
    vector<uint32_t> invs;
    for(auto g:gens){
        uint32_t gi=inverseDirect(g);
        if(gi==UINT32_MAX || mulDirect(g,gi)!=I || mulDirect(gi,g)!=I)
            throw runtime_error("bad generator inverse");
        invs.push_back(gi);
    }
    vector<uint8_t> seen(N,0);
    vector<uint32_t> stack{I}; seen[I]=1;
    while(!stack.empty()){
        uint32_t x=stack.back(); stack.pop_back();
        for(auto g:gens){
            uint32_t y=mulFast(x,g);
            if(!seen[y]){seen[y]=1;stack.push_back(y);}
        }
    }
    glOrder=accumulate(seen.begin(),seen.end(),0);
    if(glOrder!=181440)throw runtime_error("generator closure has wrong order "+to_string(glOrder));
    cerr<<"GL_3(F_4) generator closure verified: "<<glOrder<<"\n";

    vector<uint32_t> cg;
    for(size_t i=0;i<gens.size();++i){ cg.push_back(gens[i]); cg.push_back(invs[i]); }
    classId.assign(N,-1);
    classRep.clear();
    vector<uint32_t> stk;
    for(uint32_t x=0;x<N;++x)if(classId[x]<0){
        int id=classRep.size();
        classRep.push_back(x); classId[x]=id; stk.push_back(x);
        while(!stk.empty()){
            uint32_t y=stk.back(); stk.pop_back();
            for(size_t j=0;j<cg.size();j+=2){
                uint32_t z=mulFast(mulFast(cg[j],y),cg[j+1]);
                if(classId[z]<0){ classId[z]=id; stk.push_back(z); }
            }
        }
    }
    if(classRep.size()==0 || classId[0]!=0)throw runtime_error("class enumeration failed");
    cerr<<"M_3(F_4) conjugacy classes: "<<classRep.size()<<"\n";
}

using Coeff=array<int,6>;
static int coefS(const Coeff& c){
    int s=0; for(int x:c)s^=x; return s;
}
static int coefU(const Coeff& c){ return c[0]^c[3]^c[4]; }
static Coeff decodeCoeff(int code){
    Coeff c{}; for(int i=0;i<6;++i){c[i]=code&3;code>>=2;} return c;
}
static int permIndex(const array<int,3>& p){
    for(int i=0;i<6;++i)if(WORD[i]==p)return i;
    throw runtime_error("bad permutation");
}
static Coeff actPerm(const Coeff& c,const array<int,3>& tau){
    Coeff out{};
    for(int i=0;i<6;++i){
        array<int,3> p{{tau[WORD[i][0]],tau[WORD[i][1]],tau[WORD[i][2]]}};
        out[permIndex(p)]=c[i];
    }
    return out;
}
static Coeff actRev(const Coeff& c){
    Coeff out{};
    for(int i=0;i<6;++i){
        array<int,3> p{{WORD[i][2],WORD[i][1],WORD[i][0]}};
        out[permIndex(p)]=c[i];
    }
    return out;
}
static set<Coeff> coefficientOrbit(const Coeff& c){
    set<Coeff> out;
    for(auto tau:WORD){
        Coeff v=actPerm(c,tau); out.insert(v); out.insert(actRev(v));
    }
    return out;
}
static Coeff canonicalCoeff(const Coeff& c){ return *coefficientOrbit(c).begin(); }

struct PairBasis {
    int rank=0;
    array<uint32_t,9> out{},in{};
    array<int,9> piv{};
};

static PairBasis makePairBasis(uint32_t a,uint32_t b,const Coeff& c){
    PairBasis bas;
    uint32_t P=mulFast(a,b), Q=mulFast(b,a);
    for(int k=0;k<9;++k){
        uint32_t C=1u<<(2*k);
        uint32_t w[6]={
            mulFast(P,C), mulFast(mulFast(a,C),b), mulFast(Q,C),
            mulFast(mulFast(b,C),a), mulFast(C,P), mulFast(C,Q)
        };
        uint32_t out=0;
        for(int j=0;j<6;++j)if(c[j])out^=smul(c[j],w[j]);
        uint32_t in=1u<<(2*k);
        for(int r=0;r<bas.rank;++r){
            int f=digit(out,bas.piv[r]);
            if(f){ out^=smul(f,bas.out[r]); in^=smul(f,bas.in[r]); }
        }
        int p=0; while(p<9 && digit(out,p)==0)++p;
        if(p==9)continue;
        int iv=INV[digit(out,p)];
        out=smul(iv,out); in=smul(iv,in);
        // Keep the basis fully reduced, so later reductions cannot reintroduce a pivot.
        for(int r=0;r<bas.rank;++r){
            int f=digit(bas.out[r],p);
            if(f){ bas.out[r]^=smul(f,out); bas.in[r]^=smul(f,in); }
        }
        int pos=bas.rank;
        while(pos>0 && bas.piv[pos-1]>p){
            bas.out[pos]=bas.out[pos-1]; bas.in[pos]=bas.in[pos-1];
            bas.piv[pos]=bas.piv[pos-1]; --pos;
        }
        bas.out[pos]=out; bas.in[pos]=in; bas.piv[pos]=p; ++bas.rank;
    }
    return bas;
}

struct Witness { uint32_t target=0,a=0,b=0,c=0; };

static vector<Witness> discoverForm(const Coeff& c,const vector<uint32_t>& order,
                                    long long pairCap,long long& pairsUsed,int& maxRank){
    const int NC=classRep.size();
    vector<Witness> wit(NC);
    vector<uint8_t> covered(NC,0);
    int zid=classId[0];
    covered[zid]=1; wit[zid]={0,0,0,0};
    int remaining=NC-1;
    pairsUsed=0; maxRank=0;
    vector<pair<uint32_t,uint32_t>> elems;
    for(uint32_t a:order){
        if(a==0)continue;
        int pairsForA=0;
        for(uint32_t b:order){
            if(b==0)continue;
            if(pairsUsed>=pairCap)throw runtime_error("pair cap reached for a coefficient orbit");
            ++pairsUsed; ++pairsForA;
            PairBasis bas=makePairBasis(a,b,c);
            maxRank=max(maxRank,bas.rank);
            elems.clear(); elems.reserve(size_t(1)<<(2*bas.rank));
            elems.push_back({0,0});
            for(int r=0;r<bas.rank;++r){
                size_t old=elems.size();
                for(size_t i=0;i<old;++i)for(int lam=1;lam<4;++lam){
                    uint32_t x=elems[i].first^smul(lam,bas.out[r]);
                    uint32_t cc=elems[i].second^smul(lam,bas.in[r]);
                    elems.push_back({x,cc});
                }
            }
            for(auto [x,cc]:elems){
                int id=classId[x];
                if(covered[id])continue;
                uint32_t chk=evalDirect(c,a,b,cc);
                if(chk!=x)throw runtime_error("internal linear-combination witness mismatch");
                covered[id]=1; wit[id]={x,a,b,cc}; --remaining;
            }
            if(remaining==0)return wit;
            if(pairsForA>=64)break;
        }
    }
    throw runtime_error("pair list exhausted for a coefficient orbit");
}

int main(int argc,char**argv){
    try{
        if(argc<2){
            cerr<<"usage: "<<argv[0]<<" OUTPUT_CERTIFICATE [PAIR_CAP]\n"; return 2;
        }
        long long pairCap=argc>2?stoll(argv[2]):5000;
        initField();
        buildClasses();

        int zeroCount=0,fullElementary=0,wNonzero=0,hardTotal=0;
        map<Coeff,vector<Coeff>> orbits;
        for(int code=0;code<4096;++code){
            Coeff c=decodeCoeff(code); int S=coefS(c),u=coefU(c);
            if(code==0){++zeroCount;continue;}
            if(S!=0){++fullElementary;continue;}
            if(u==0){++wNonzero;continue;}
            ++hardTotal;
            Coeff norm{}; int iv=INV[u];
            for(int i=0;i<6;++i)norm[i]=MUL[iv][c[i]];
            if(coefU(norm)!=1 || coefS(norm)!=0)throw runtime_error("normalization failed");
            Coeff rep=canonicalCoeff(norm);
            orbits[rep].push_back(norm);
        }
        int normalizedHard=0; for(auto& [rep,members]:orbits){
            sort(members.begin(),members.end());
            members.erase(unique(members.begin(),members.end()),members.end());
            normalizedHard+=members.size();
            for(auto& c:members)if(canonicalCoeff(c)!=rep)throw runtime_error("bad coefficient orbit");
        }
        cerr<<"coefficient classes: zero="<<zeroCount<<" S!=0="<<fullElementary
            <<" W_nonzero="<<wNonzero<<" hard="<<hardTotal
            <<" normalized_hard="<<normalizedHard<<" hard_orbits="<<orbits.size()<<"\n";
        if(zeroCount!=1 || fullElementary!=3072 || wNonzero!=255 || hardTotal!=768 || normalizedHard!=256)
            throw runtime_error("unexpected coefficient counts");

        vector<uint32_t> order(N); iota(order.begin(),order.end(),0);
        vector<int> rk(N),pc(N);
        for(int x=0;x<N;++x){
            rk[x]=matrixRank(x); pc[x]=0;
            for(int k=0;k<9;++k)pc[x]+=(digit(x,k)!=0);
        }
        sort(order.begin(),order.end(),[&](uint32_t a,uint32_t b){
            if(rk[a]!=rk[b])return rk[a]>rk[b];
            if(pc[a]!=pc[b])return pc[a]>pc[b];
            return a<b;
        });
        cerr<<"deterministic dense/full-rank-first pair order prepared\n";

        ofstream out(argv[1]);
        out<<"CERTIFICATE M12_M3F4_V1\n";
        out<<"FIELD F4 0 1 w w+1 MODULUS w2+w+1\n";
        out<<"MATRIX_ENCODING base4_row_major_9_digits\n";
        out<<"WORD_BASIS 012 021 102 120 201 210\n";
        out<<"GL_ORDER "<<glOrder<<"\n";
        out<<"CLASS_COUNT "<<classRep.size()<<"\n";
        out<<"COEFFICIENT_COUNTS zero 1 elementary_full 3072 W_sl 255 hard_full 768\n";
        out<<"NORMALIZED_HARD_FORMS "<<normalizedHard<<"\n";
        out<<"ORBIT_COUNT "<<orbits.size()<<"\n";
        int oi=0; long long totalWit=0,totalPairs=0;
        for(auto& [rep,members]:orbits){
            long long used; int mr;
            cerr<<"discover orbit "<<oi<<" rep";
            for(int x:rep)cerr<<' '<<x;
            cerr<<" members="<<members.size()<<"\n";
            auto wit=discoverForm(rep,order,pairCap,used,mr);
            totalPairs+=used;
            out<<"ORBIT "<<oi<<" "<<members.size()<<" "<<wit.size()<<"";
            for(int x:rep)out<<' '<<x;
            out<<"\n";
            out<<"# pair_search "<<used<<" max_pair_rank "<<mr<<"\n";
            for(auto& c:members){
                out<<"MEMBER"; for(int x:c)out<<' '<<x; out<<"\n";
            }
            for(auto& w:wit){
                if(evalDirect(rep,w.a,w.b,w.c)!=w.target)throw runtime_error("final witness audit failed");
                out<<"WITNESS "<<w.target<<' '<<w.a<<' '<<w.b<<' '<<w.c<<"\n";
            }
            out<<"END_ORBIT\n";
            totalWit+=wit.size(); ++oi;
        }
        out<<"SUMMARY verified_witnesses "<<totalWit<<" deterministic_pairs_searched "<<totalPairs<<"\n";
        out.close();
        cout<<"M12_M3F4_GENERATION_OK orbits="<<orbits.size()
            <<" normalized_forms="<<normalizedHard<<" hard_forms="<<hardTotal
            <<" classes="<<classRep.size()<<" witnesses="<<totalWit
            <<" pairs_searched="<<totalPairs<<"\n";
        cout<<"Expected full classification: full=3840 sl3=255 zero=1 (total=4096).\n";
        delete[] rowMul;
        return 0;
    }catch(const exception& e){
        cerr<<"M12_M3F4_GENERATION_ERROR: "<<e.what()<<"\n"; return 1;
    }
}
