// Independent exact verifier for m12_m3f4_certificate.txt.
// This program intentionally uses direct 3x3 arithmetic and independently
// computes F_4 multiplication from the modulus w^2+w+1.  It does not use the
// generator's row tables, pair ranks, linear solves, or search order.
#include <bits/stdc++.h>
using namespace std;
static constexpr int N=262144, B=9;
static const array<array<int,3>,6> WORD{{
    {{0,1,2}},{{0,2,1}},{{1,0,2}},{{1,2,0}},{{2,0,1}},{{2,1,0}}
}};

static int fmul(int a,int b){
    int p=0;
    for(int i=0;i<2;++i)if((b>>i)&1)p^=a<<i;
    // Products have degree at most two.  w^2 = w+1 in characteristic two.
    if(p&4)p^=7;
    if(p<0 || p>=4)throw runtime_error("F4 reduction failure");
    return p;
}
static int finv(int a){
    if(!a)throw runtime_error("zero inverse");
    for(int b=1;b<4;++b)if(fmul(a,b)==1)return b;
    throw runtime_error("missing inverse");
}
static inline int dig(uint32_t x,int k){return (x>>(2*k))&3;}
static uint32_t mul(uint32_t a,uint32_t b){
    uint32_t out=0;
    for(int i=0;i<3;++i)for(int j=0;j<3;++j){
        int s=0;
        for(int k=0;k<3;++k)s^=fmul(dig(a,3*i+k),dig(b,3*k+j));
        out|=uint32_t(s)<<(2*(3*i+j));
    }
    return out;
}
static uint32_t transpose(uint32_t a){
    uint32_t out=0;
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)out|=uint32_t(dig(a,3*j+i))<<(2*(3*i+j));
    return out;
}
static uint32_t smul(int a,uint32_t x){
    uint32_t out=0;for(int k=0;k<9;++k)out|=uint32_t(fmul(a,dig(x,k)))<<(2*k);return out;
}
static uint32_t identity(){uint32_t I=0;for(int i=0;i<3;++i)I|=1u<<(2*(4*i));return I;}
static uint32_t inverse(uint32_t a){
    int m[3][6]{};
    for(int i=0;i<3;++i)for(int j=0;j<3;++j){m[i][j]=dig(a,3*i+j);m[i][3+j]=(i==j);}
    for(int col=0;col<3;++col){
        int p=col;while(p<3&&!m[p][col])++p;
        if(p==3)throw runtime_error("singular inverse request");
        for(int j=0;j<6;++j)swap(m[p][j],m[col][j]);
        int iv=finv(m[col][col]);for(int j=0;j<6;++j)m[col][j]=fmul(iv,m[col][j]);
        for(int r=0;r<3;++r)if(r!=col&&m[r][col]){
            int f=m[r][col];for(int j=0;j<6;++j)m[r][j]^=fmul(f,m[col][j]);
        }
    }
    uint32_t out=0;for(int i=0;i<3;++i)for(int j=0;j<3;++j)out|=uint32_t(m[i][3+j])<<(2*(3*i+j));
    return out;
}

using Coeff=array<int,6>;
static uint32_t eval(const Coeff& c,const array<uint32_t,3>& x){
    uint32_t out=0;
    for(int w=0;w<6;++w)if(c[w]){
        auto p=WORD[w];
        uint32_t v=mul(mul(x[p[0]],x[p[1]]),x[p[2]]);
        out^=smul(c[w],v);
    }
    return out;
}
static int coefS(const Coeff& c){int s=0;for(int x:c)s^=x;return s;}
static int coefU(const Coeff& c){return c[0]^c[3]^c[4];}
static Coeff decodeCoeff(int code){Coeff c{};for(int i=0;i<6;++i){c[i]=code&3;code>>=2;}return c;}
static int pidx(const array<int,3>& p){for(int i=0;i<6;++i)if(WORD[i]==p)return i;throw runtime_error("permutation");}
static Coeff actPerm(const Coeff& c,const array<int,3>& tau){
    Coeff out{};for(int i=0;i<6;++i){array<int,3> p{{tau[WORD[i][0]],tau[WORD[i][1]],tau[WORD[i][2]]}};out[pidx(p)]=c[i];}return out;
}
static Coeff actRev(const Coeff& c){
    Coeff out{};for(int i=0;i<6;++i){array<int,3> p{{WORD[i][2],WORD[i][1],WORD[i][0]}};out[pidx(p)]=c[i];}return out;
}

struct Witness{uint32_t target,a,b,c;};
struct Orbit{
    int index=0,declaredMembers=0,declaredWitnesses=0;
    Coeff rep{};vector<Coeff> members;vector<Witness> wit;
};
static vector<Orbit> parseCert(const string& path,int& declaredClasses,int& declaredOrbits,int& declaredNormalized){
    ifstream in(path);if(!in)throw runtime_error("cannot open certificate");
    vector<Orbit> orbits;Orbit cur;bool active=false;string line;
    declaredClasses=declaredOrbits=declaredNormalized=-1;
    while(getline(in,line)){
        if(line.empty()||line[0]=='#')continue;
        stringstream ss(line);string tag;ss>>tag;
        if(tag=="ORBIT"){
            if(active)throw runtime_error("nested orbit");
            active=true;cur=Orbit{};
            ss>>cur.index>>cur.declaredMembers>>cur.declaredWitnesses;
            for(int&i:cur.rep)ss>>i;
        }else if(tag=="MEMBER"){
            if(!active)throw runtime_error("member outside orbit");
            Coeff c{};for(int&i:c)ss>>i;cur.members.push_back(c);
        }else if(tag=="WITNESS"){
            if(!active)throw runtime_error("witness outside orbit");
            Witness w{};ss>>w.target>>w.a>>w.b>>w.c;cur.wit.push_back(w);
        }else if(tag=="END_ORBIT"){
            if(!active)throw runtime_error("unmatched end");
            orbits.push_back(cur);active=false;
        }else if(tag=="CLASS_COUNT")ss>>declaredClasses;
        else if(tag=="ORBIT_COUNT")ss>>declaredOrbits;
        else if(tag=="NORMALIZED_HARD_FORMS")ss>>declaredNormalized;
        else if(tag=="CERTIFICATE"||tag=="FIELD"||tag=="MATRIX_ENCODING"||tag=="WORD_BASIS"||
                tag=="GL_ORDER"||tag=="COEFFICIENT_COUNTS"||tag=="SUMMARY"){}
        else throw runtime_error("unknown certificate line: "+tag);
    }
    if(active)throw runtime_error("unterminated orbit");
    return orbits;
}

static vector<int> buildClassIds(int& glOrder,int& classCount){
    uint32_t I=identity();vector<uint32_t> gens;
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)if(i!=j)gens.push_back(I|(1u<<(2*(3*i+j))));
    gens.push_back((2u<<(2*0))|(1u<<(2*4))|(1u<<(2*8)));
    gens.push_back((1u<<(2*1))|(1u<<(2*3))|(1u<<(2*8)));
    sort(gens.begin(),gens.end());gens.erase(unique(gens.begin(),gens.end()),gens.end());
    vector<uint32_t> invs;for(auto g:gens){
        uint32_t gi=inverse(g);invs.push_back(gi);
        if(mul(g,gi)!=I||mul(gi,g)!=I)throw runtime_error("generator inverse check failed");
    }
    vector<uint8_t> seen(N,0);vector<uint32_t> stk{I};seen[I]=1;
    while(!stk.empty()){
        uint32_t x=stk.back();stk.pop_back();for(auto g:gens){uint32_t y=mul(x,g);if(!seen[y]){seen[y]=1;stk.push_back(y);}}
    }
    glOrder=accumulate(seen.begin(),seen.end(),0);
    if(glOrder!=181440)throw runtime_error("wrong GL order");

    vector<int> cid(N,-1);int nc=0;stk.clear();
    vector<uint32_t> cg;for(size_t i=0;i<gens.size();++i){cg.push_back(gens[i]);cg.push_back(invs[i]);}
    for(uint32_t x=0;x<N;++x)if(cid[x]<0){
        cid[x]=nc++;stk.push_back(x);
        while(!stk.empty()){
            uint32_t y=stk.back();stk.pop_back();
            // Use both conjugation directions, making the graph explicitly undirected.
            for(size_t j=0;j<cg.size();j+=2)for(int dir=0;dir<2;++dir){
                uint32_t g=dir?cg[j+1]:cg[j],gi=dir?cg[j]:cg[j+1];
                uint32_t z=mul(mul(g,y),gi);
                if(cid[z]<0){cid[z]=cid[y];stk.push_back(z);}
                else if(cid[z]!=cid[y])throw runtime_error("inconsistent conjugacy partition");
            }
        }
    }
    cerr<<"independent direct-arithmetic classes="<<nc<<" GL_order="<<glOrder<<"\n";
    classCount=nc;
    return cid;
}

int main(int argc,char**argv){
    try{
        if(argc!=2){cerr<<"usage: "<<argv[0]<<" CERTIFICATE\n";return 2;}
        // Primitive-field table audit, independent of the generator's table.
        if(fmul(2,2)!=3||fmul(2,3)!=1||fmul(3,3)!=2)throw runtime_error("F4 table mismatch");
        for(int a=1;a<4;++a)if(fmul(a,finv(a))!=1)throw runtime_error("field inverse mismatch");
        int dc,doCount,dn;auto orbits=parseCert(argv[1],dc,doCount,dn);
        int glOrder,nc;vector<int> cid=buildClassIds(glOrder,nc);
        if(dc!=nc||doCount!=(int)orbits.size())throw runtime_error("certificate metadata mismatch");

        set<Coeff> allMembers;long long directEvaluations=0;
        for(size_t oi=0;oi<orbits.size();++oi){
            auto& o=orbits[oi];
            if(o.index!=(int)oi||coefS(o.rep)!=0||coefU(o.rep)!=1)throw runtime_error("bad orbit rep");
            if(o.declaredMembers!=(int)o.members.size()||o.declaredWitnesses!=(int)o.wit.size())throw runtime_error("orbit counts mismatch");
            if(o.wit.size()!=(size_t)nc)throw runtime_error("wrong witness count");
            vector<uint8_t> repClasses(nc,0);
            for(auto& w:o.wit){
                if(w.target>=N||w.a>=N||w.b>=N||w.c>=N)throw runtime_error("matrix index range");
                array<uint32_t,3> x{{w.a,w.b,w.c}};
                if(eval(o.rep,x)!=w.target)throw runtime_error("representative witness evaluation mismatch");
                int id=cid[w.target];if(repClasses[id])throw runtime_error("duplicate target class");repClasses[id]=1;
                ++directEvaluations;
            }
            if(accumulate(repClasses.begin(),repClasses.end(),0)!=nc)throw runtime_error("representative classes not covered");

            for(auto& member:o.members){
                if(coefS(member)!=0||coefU(member)!=1)throw runtime_error("bad normalized member");
                if(!allMembers.insert(member).second)throw runtime_error("duplicate normalized member");
                bool found=false;array<int,3> useTau{};int useRev=0;
                for(auto tau:WORD){
                    Coeff v=actPerm(o.rep,tau);
                    if(v==member){found=true;useTau=tau;useRev=0;break;}
                    if(actRev(v)==member){found=true;useTau=tau;useRev=1;break;}
                }
                if(!found)throw runtime_error("member outside declared symmetry orbit");
                array<int,3> invTau{};for(int j=0;j<3;++j)invTau[useTau[j]]=j;
                vector<uint8_t> memberClasses(nc,0);
                for(auto& w:o.wit){
                    array<uint32_t,3> original{{w.a,w.b,w.c}},x{};
                    for(int k=0;k<3;++k)x[k]=original[invTau[k]];
                    uint32_t target=w.target;
                    if(useRev){for(auto& v:x)v=transpose(v);target=transpose(target);}
                    if(eval(member,x)!=target)throw runtime_error("transferred member witness mismatch");
                    memberClasses[cid[target]]=1;++directEvaluations;
                }
                if(accumulate(memberClasses.begin(),memberClasses.end(),0)!=nc)
                    throw runtime_error("transferred member does not cover all classes");
            }
        }
        if((int)allMembers.size()!=256||dn!=256)throw runtime_error("normalized form total mismatch");
        int zero=0,elementary=0,wnonzero=0,hard=0,normalized=0;
        for(int code=0;code<4096;++code){
            Coeff c=decodeCoeff(code);int S=coefS(c),u=coefU(c);
            if(code==0){++zero;continue;}
            if(S){++elementary;continue;}
            if(!u){++wnonzero;continue;}
            ++hard;Coeff norm{};int iv=finv(u);for(int i=0;i<6;++i)norm[i]=fmul(iv,c[i]);
            if(coefS(norm)!=0||coefU(norm)!=1||!allMembers.count(norm))throw runtime_error("hard scalar transfer mismatch");
            if(u==1)++normalized;
        }
        if(zero!=1||elementary!=3072||wnonzero!=255||hard!=768||normalized!=256)
            throw runtime_error("coefficient classification counts mismatch");
        cout<<"M12_M3F4_VERIFY_OK field=F4 char=2 d=3 degree=3\n";
        cout<<"GL_order="<<glOrder<<" conjugacy_classes="<<nc<<" coefficient_orbits="<<orbits.size()<<"\n";
        cout<<"normalized_hard_forms="<<allMembers.size()<<" all_hard_forms="<<hard
            <<" direct_witness_evaluations="<<directEvaluations<<"\n";
        cout<<"Certified hard images: all 768 are M_3(F_4). With S!=0 elementary full (3072), nonzero W sl3 (255), zero (1): full=3840 sl3=255 zero=1.\n";
        return 0;
    }catch(const exception& e){cerr<<"M12_M3F4_VERIFY_ERROR: "<<e.what()<<"\n";return 1;}
}
