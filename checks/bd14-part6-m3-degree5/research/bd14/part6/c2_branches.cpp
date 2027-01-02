#include <bits/stdc++.h>
using namespace std;

struct Mask {
    uint64_t lo = 0, hi = 0;
};
static inline Mask bor(Mask a, Mask b){ return {a.lo|b.lo, a.hi|b.hi}; }
static inline Mask band(Mask a, Mask b){ return {a.lo&b.lo, a.hi&b.hi}; }
static inline Mask bnot(Mask a){ return {~a.lo, ~a.hi}; }
static inline Mask abit(int i){ return i<64?Mask{1ULL<<i,0}:Mask{0,1ULL<<(i-64)}; }
static inline bool empty(Mask a){ return !a.lo && !a.hi; }
static inline int popc(Mask a){ return __builtin_popcountll(a.lo)+__builtin_popcountll(a.hi); }
static inline bool has(Mask a,int i){ return i<64?((a.lo>>i)&1):((a.hi>>(i-64))&1); }
static inline int take(Mask& a){ if(a.lo){int i=__builtin_ctzll(a.lo);a.lo&=a.lo-1;return i;} int i=64+__builtin_ctzll(a.hi);a.hi&=a.hi-1;return i; }
static const int N=120;
static Mask adj[N];

struct DSU {
    vector<int> p;
    DSU(int n):p(n){iota(p.begin(),p.end(),0);}
    int find(int x){ while(p[x]!=x){p[x]=p[p[x]];x=p[x];} return x; }
    void unite(int a,int b){a=find(a);b=find(b);if(a!=b)p[b]=a;}
};

int sigtab[5][N];
int main(int argc,char**argv){
    if(argc<3){ cerr<<"usage: c2_branches adjacency46 s1 s2 ...\n"; return 2; }
    ifstream f(argv[1]);
    if(!f){cerr<<"cannot open adjacency\n";return 2;}
    for(int i=0;i<N;i++)for(int j=0;j<N;j++){int x;if(!(f>>x))return 2;if(x)adj[i]=bor(adj[i],abit(j));}
    vector<int> perms;
    vector<int> p={0,1,2,3,4};
    do{ int code=0; for(int x:p)code=code*10+x; perms.push_back(code); }while(next_permutation(p.begin(),p.end()));
    // decode each permutation as 5 digits
    vector<array<int,5>> P(N);
    for(int i=0;i<N;i++){int z=perms[i];for(int k=4;k>=0;k--){P[i][k]=z%10;z/=10;}}
    for(int j=0;j<5;j++){
        map<array<int,4>,int> mp;
        vector<array<int,4>> sigs(N);
        for(int i=0;i<N;i++){array<int,4> s{};int q=0;for(int k=0;k<5;k++)if(P[i][k]!=j)s[q++]=P[i][k];sigs[i]=s;mp[s]=0;}
        int id=0;for(auto& kv:mp)kv.second=id++;
        for(int i=0;i<N;i++)sigtab[j][i]=mp[sigs[i]];
    }
    auto components=[&](Mask S, vector<Mask>& comps){
        comps.clear();Mask rem=S;
        while(!empty(rem)){
            int st=take(rem);Mask comp=abit(st),front=comp;
            while(!empty(front)){Mask u{},s=front;while(!empty(s)){int v=take(s);u=bor(u,adj[v]);}Mask nw=band(u,rem);rem={rem.lo&~nw.lo,rem.hi&~nw.hi};comp=bor(comp,nw);front=nw;}
            comps.push_back(comp);
        }
    };
    for(int ai=2;ai<argc;ai++){
        int s=atoi(argv[ai]);
        long long pairs_used=0,total=0,fails=0;int maxcomps=0;
        map<int,long long> pair_hist,type_count;
        int allowed_ext=120-s;
        for(int a=0;a<N;a++)for(int b=a+1;b<N;b++)if(has(adj[a],b)){
            Mask C=bor(abit(a),abit(b));
            Mask neigh=bor(adj[a],adj[b]);
            Mask extM={neigh.lo&~C.lo,neigh.hi&~C.hi};
            int ext=popc(extM);
            if(ext>allowed_ext)continue;
            pairs_used++;pair_hist[ext]++;
            Mask U={(~0ULL)&~(C.lo|neigh.lo),((1ULL<<56)-1)&~(C.hi|neigh.hi)};
            int usize=popc(U), need=s-2, omit=usize-need;
            if(omit<0)continue;
            vector<int> verts;{Mask t=U;while(!empty(t))verts.push_back(take(t));}
            vector<int> idx(omit);
            function<void(int,int)> rec=[&](int pos,int start){
                if(pos==omit){
                    Mask S=bor(C,U);
                    for(int v:idx)S={S.lo&~(abit(v).lo),S.hi&~(abit(v).hi)};
                    total++;
                    vector<Mask> comps;components(S,comps);int nc=comps.size();maxcomps=max(maxcomps,nc);
                    vector<int> sizes;for(auto c:comps)sizes.push_back(popc(c));sort(sizes.rbegin(),sizes.rend());
                    string key;for(int z:sizes)key+=to_string(z)+"+";type_count[sizes[0]*1000+sizes.size()]++;
                    if(nc<=1)return;
                    int cid[N];fill(cid,cid+N,-1);
                    for(int ci=0;ci<nc;ci++){Mask t=comps[ci];while(!empty(t))cid[take(t)]=ci;}
                    DSU d(nc);
                    for(int j=0;j<5;j++){
                        int cnt[24]={}, owner[24];fill(owner,owner+24,-1);
                        Mask t=S;while(!empty(t)){int v=take(t);int sg=sigtab[j][v];cnt[sg]++;owner[sg]=cid[v];}
                        int first=-1;
                        for(int q=0;q<24;q++)if(cnt[q]==1){
                            if(first<0)first=owner[q];else d.unite(first,owner[q]);
                        }
                    }
                    int root=d.find(0);bool linked=true;for(int ci=1;ci<nc;ci++)if(d.find(ci)!=root)linked=false;
                    if(!linked){fails++;if(fails<=5)cerr<<"link failure s="<<s<<" pair "<<a<<","<<b<<"\n";}
                    return;
                }
                for(int z=start;z<=(int)verts.size()-(omit-pos);z++){idx[pos]=verts[z];rec(pos+1,z+1);}
            };
            if(omit==0){idx.clear();rec(0,0);} else rec(0,0);
        }
        cout<<"size "<<s<<": pairs_used "<<pairs_used<<" ext_hist";
        for(auto& kv:pair_hist)cout<<" "<<kv.first<<":"<<kv.second;
        cout<<" supports "<<total<<" max_components "<<maxcomps<<" linkage_failures "<<fails<<"\n";
        for(auto& kv:type_count)cout<<"  component_signature "<<kv.first<<" count "<<kv.second<<"\n";
        if(fails)return 1;
    }
    return 0;
}
