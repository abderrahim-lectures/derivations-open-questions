#include <bits/stdc++.h>
using namespace std;
struct Mask { uint64_t lo=0, hi=0; };
static inline Mask bor(Mask a,Mask b){return {a.lo|b.lo,a.hi|b.hi};}
static inline Mask band(Mask a,Mask b){return {a.lo&b.lo,a.hi&b.hi};}
static inline Mask andnot(Mask a,Mask b){return {a.lo&~b.lo,a.hi&~b.hi};}
static inline Mask bit(int i){return i<64?Mask{1ULL<<i,0}:Mask{0,1ULL<<(i-64)};}
static inline bool empty(Mask a){return !a.lo&&!a.hi;}
static inline int popc(Mask a){return __builtin_popcountll(a.lo)+__builtin_popcountll(a.hi);}
static inline bool has(Mask a,int i){return i<64?((a.lo>>i)&1ULL):((a.hi>>(i-64))&1ULL);}
static inline int take(Mask &a){ if(a.lo){int i=__builtin_ctzll(a.lo);a.lo&=a.lo-1;return i;} int i=64+__builtin_ctzll(a.hi);a.hi&=a.hi-1;return i; }
static const int N=120;
static Mask adj[N];
static int sigtab[5][N];
static array<int,5> PERMS[N];
static int act[120][N];
struct Dinic{struct E{int to,rev,cap;};int n;vector<vector<E>>g;vector<int>level,it;
Dinic(int n):n(n),g(n),level(n),it(n){}
void add_edge(int s,int t,int cap){E a{t,(int)g[t].size(),cap};E b{s,(int)g[s].size(),0};g[s].push_back(a);g[t].push_back(b);}
bool bfs(int s,int t){fill(level.begin(),level.end(),-1);queue<int>q;q.push(s);level[s]=0;while(!q.empty()){int v=q.front();q.pop();for(auto &e:g[v])if(e.cap>0&&level[e.to]<0){level[e.to]=level[v]+1;q.push(e.to);}}return level[t]>=0;}
int dfs(int v,int t,int up){if(v==t)return up;for(int &i=it[v];i<(int)g[v].size();++i){E &e=g[v][i];if(e.cap<=0||level[e.to]!=level[v]+1)continue;int got=dfs(e.to,t,min(up,e.cap));if(got>0){e.cap-=got;g[e.to][e.rev].cap+=got;return got;}}return 0;}
int flow(int s,int t,int limit){int out=0;while(out<limit&&bfs(s,t)){fill(it.begin(),it.end(),0);while(out<limit){int got=dfs(s,t,limit-out);if(!got)break;out+=got;}}return out;}
};
static vector<int> vertices(Mask m){vector<int>o;Mask t=m;while(!empty(t))o.push_back(take(t));return o;}
static array<int,5> compose(const array<int,5>&g,const array<int,5>&p){array<int,5>q{};for(int k=0;k<5;k++)q[k]=g[p[k]];return q;}
int main(int argc,char**argv){
    string path=argc>1?argv[1]:".scratch/bd14-part7-build/adjacency46.txt";
    ifstream f(path); if(!f){cerr<<"open fail\n";return 2;}
    for(int i=0;i<N;i++)for(int j=0;j<N;j++){int x;if(!(f>>x))return 2;if(x)adj[i]=bor(adj[i],bit(j));}
    array<int,5> p={0,1,2,3,4};int pc=0;do{PERMS[pc++]=p;}while(next_permutation(p.begin(),p.end()));
    map<array<int,5>,int> widx; for(int i=0;i<N;i++)widx[PERMS[i]]=i;
    for(int g=0;g<N;g++)for(int i=0;i<N;i++)act[g][i]=widx[compose(PERMS[g],PERMS[i])];
    for(int j=0;j<5;j++){
        map<array<int,4>,int> mp; vector<array<int,4>> sigs(N);
        for(int i=0;i<N;i++){array<int,4>s{};int q=0;for(int k=0;k<5;k++)if(PERMS[i][k]!=j)s[q++]=PERMS[i][k];sigs[i]=s;mp[s]=0;}
        int id=0;for(auto&kv:mp)kv.second=id++;
        for(int i=0;i<N;i++)sigtab[j][i]=mp[sigs[i]];
    }
    vector<pair<int,int>> edges;for(int a=0;a<N;a++)for(int b=a+1;b<N;b++)if(has(adj[a],b))edges.push_back({a,b});
    map<pair<int,int>,int> edge_pos; for(int i=0;i<(int)edges.size();i++)edge_pos[edges[i]]=i;
    vector<char> done(edges.size(),0);
    struct Rec{int a,b,ext,mult,usize,core;vector<int>J;int kappa;};
    vector<Rec> recs;
    auto ext_of=[&](int a,int b){Mask C=bor(bit(a),bit(b));Mask Nm=band(bor(adj[a],adj[b]),Mask{~C.lo,~C.hi});return popc(Nm);};
    for(auto [a0,b0]:edges){
        int pos=edge_pos[{a0,b0}]; if(done[pos])continue;
        set<pair<int,int>> orb;
        for(int g=0;g<N;g++){int x=act[g][a0],y=act[g][b0];if(x>y)swap(x,y);orb.insert({x,y});}
        int a=orb.begin()->first,b=orb.begin()->second; int ext=ext_of(a,b);
        for(auto [x,y]:orb){int q=edge_pos[{x,y}];if(done[q]){cerr<<"overlap\n";return 1;}done[q]=1;}
        Mask C=bor(bit(a),bit(b)); Mask Nm=andnot(bor(adj[a],adj[b]),C);
        Mask U=andnot(Mask{~0ULL,(1ULL<<56)-1},bor(C,Nm));
        Rec r{};r.a=a;r.b=b;r.ext=ext;r.mult=orb.size();r.usize=popc(U);
        vector<int> J;
        for(int j=0;j<5;j++){
            bool sing=false;
            for(int c:{a,b}){int cnt=0;Mask q=C;while(!empty(q))if(sigtab[j][take(q)]==sigtab[j][c])cnt++;if(cnt==1)sing=true;}
            if(sing)J.push_back(j);
        }
        r.J=J;
        Mask cur=U;
        while(true){
            Mask del{};Mask scan=cur;
            while(!empty(scan)){int v=take(scan);bool forced=false;
                for(int j:J){int cnt=0;Mask t=cur;while(!empty(t))if(sigtab[j][take(t)]==sigtab[j][v])cnt++;if(cnt==1){forced=true;break;}}
                if(forced)del=bor(del,bit(v));
            }
            if(empty(del))break;cur=andnot(cur,del);
        }
        r.core=popc(cur);
        vector<int> vs=vertices(U); int m=vs.size(); int mn=1e9; bool comp=false;
        for(int s=0;s<m;s++)for(int t=s+1;t<m;t++){
            if(has(adj[vs[s]],vs[t]))continue;
            Dinic D(2*m); const int INF=1000;
            for(int i=0;i<m;i++)D.add_edge(2*i,2*i+1,1);
            for(int i=0;i<m;i++)for(int j=0;j<m;j++)if(i!=j&&has(adj[vs[i]],vs[j]))D.add_edge(2*i+1,2*j,INF);
            int fl=D.flow(2*s+1,2*t,m); mn=min(mn,fl); comp=true;
            if(mn==0)break;
        }
        r.kappa=comp?mn:m-1;
        recs.push_back(r);
    }
    sort(recs.begin(),recs.end(),[](auto&x,auto&y){if(x.ext!=y.ext)return x.ext<y.ext;if(x.a!=y.a)return x.a<y.a;return x.b<y.b;});
    for(auto&r:recs){
        cout<<"ORBIT "<<r.a<<" "<<r.b<<" ext "<<r.ext<<" mult "<<r.mult<<" U "<<r.usize<<" J";
        for(int j:r.J)cout<<" "<<j;
        cout<<" core "<<r.core<<" kappa "<<r.kappa<<"\n";
    }
    return 0;
}
