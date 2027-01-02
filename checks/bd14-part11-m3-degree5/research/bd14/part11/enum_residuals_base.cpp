#include <bits/stdc++.h>
using namespace std;
struct M{uint64_t a=0,b=0;};
static inline void setbit(M&m,int v){if(v<64)m.a|=1ULL<<v; else m.b|=1ULL<<(v-64);}
static inline bool has(M m,int v){return v<64?((m.a>>v)&1):((m.b>>(v-64))&1);}
static inline int popc(M m){return __builtin_popcountll(m.a)+__builtin_popcountll(m.b);}
static inline M andnot(M x,M y){return {x.a&~y.a,x.b&~y.b};}
int main(int argc,char**argv){
 if(argc<5){cerr<<"usage core_file J_csv d base_deleted_file\n";return 2;}
 ifstream in(argv[1]); vector<int> core; int x; while(in>>x)core.push_back(x);
 vector<int> J; {stringstream ss(argv[2]);string z;while(getline(ss,z,','))if(!z.empty())J.push_back(stoi(z));}
 int d=stoi(argv[3]); int m=core.size();
 ifstream bf(argv[4]); vector<int> base; while(bf>>x)base.push_back(x);
 vector<char> inbase(120,0); for(int v:base)inbase[v]=1;
 vector<int> cand; for(int v:core)if(!inbase[v])cand.push_back(v);
 vector<array<int,5>> perms; array<int,5> p{0,1,2,3,4}; do{perms.push_back(p);}while(next_permutation(p.begin(),p.end()));
 map<array<int,4>,int> sigmp[5]; int sig[5][120];
 for(int j=0;j<5;j++){int id=0;for(int w=0;w<120;w++){array<int,4>s{};int q=0;for(int k=0;k<5;k++)if(perms[w][k]!=j)s[q++]=perms[w][k];auto it=sigmp[j].find(s);if(it==sigmp[j].end()){sigmp[j][s]=id;sig[j][w]=id++;}else sig[j][w]=it->second;}}
 vector<array<M,120>> fib(5);
 for(int j=0;j<5;j++)for(int i=0;i<m;i++){M fm{};for(int k=0;k<m;k++)if(sig[j][core[i]]==sig[j][core[k]])setbit(fm,k);fib[j][core[i]]=fm;}
 M all{};for(int i=0;i<m;i++)setbit(all,i);
 int loc[120]; for(int i=0;i<m;i++)loc[core[i]]=i;
 M baseMask{};for(int v:core)if(inbase[v])setbit(baseMask,loc[v]);
 long long combos=0,nosing=0; vector<int> idx(d);
 function<void(int,int)> rec=[&](int pos,int start){
  if(pos==d){++combos; M R=baseMask; for(int i=0;i<d;i++)setbit(R,loc[cand[idx[i]]]); M T=andnot(all,R);
   bool ok=true;for(int j:J){for(int i=0;i<m;i++)if(has(T,i)){M q={fib[j][core[i]].a&T.a,fib[j][core[i]].b&T.b};if(popc(q)==1){ok=false;break;}}if(!ok)break;}
   if(ok){++nosing;cout<<"RES";for(int i=0;i<m;i++)if(has(R,i))cout<<" "<<core[i];cout<<"\n";}
   return;}
  for(int i=start;i<= (int)cand.size()-(d-pos);i++){idx[pos]=i;rec(pos+1,i+1);}
 };
 rec(0,0); cerr<<"combos "<<combos<<" nosing "<<nosing<<"\n"; return 0;
}
