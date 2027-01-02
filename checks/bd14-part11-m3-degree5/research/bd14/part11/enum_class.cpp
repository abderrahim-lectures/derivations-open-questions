// Exact enumeration of T subset core with |T|=Tsz, no singleton fibre at any j in J,
// avoiding base words, via fibre-class DFS. Outputs deletion sets R=core\T.
#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 if(argc<5){cerr<<"usage: enum_class core_file J_csv Tsz base_file\n";return 2;}
 ifstream in(argv[1]); vector<int> core; int x; while(in>>x)core.push_back(x); int m=core.size();
 static uint64_t adjL[120]={}, adjH[120]={};
 if(argc>=6){ ifstream af(argv[5]); int a; for(int i=0;i<120;i++)for(int j=0;j<120;j++){af>>a; if(a){if(j<64)adjL[i]|=1ULL<<j; else adjH[i]|=1ULL<<(j-64);}} }
 auto is_connected=[&](const bitset<128>& T)->bool{
   uint64_t lo=0,hi=0; for(int i=0;i<m;i++) if(T.test(i)){int v=core[i]; if(v<64)lo|=1ULL<<v; else hi|=1ULL<<(v-64);}
   if(!lo&&!hi) return false;
   uint64_t rl=0,rh=0; int start=-1; for(int i=0;i<m;i++) if(T.test(i)){start=core[i];break;}
   if(start<0) return false; if(start<64)rl|=1ULL<<start; else rh|=1ULL<<(start-64);
   bool changed=true;
   while(changed){ changed=false; uint64_t nl=rl,nh=rh;
     for(uint64_t t=rl;t;t&=t-1){int v=__builtin_ctzll(t); nl|=adjL[v]&lo; nh|=adjH[v]&hi;}
     for(uint64_t t=rh;t;t&=t-1){int v=64+__builtin_ctzll(t); nl|=adjL[v]&lo; nh|=adjH[v]&hi;}
     if(nl!=rl||nh!=rh){rl=nl;rh=nh;changed=true;}
   }
   return rl==lo && rh==hi;
 };
 vector<int> J; {stringstream ss(argv[2]); string z; while(getline(ss,z,',')) if(!z.empty()) J.push_back(stoi(z));}
 int Tsz=stoi(argv[3]);
 ifstream bf(argv[4]); vector<int> base; while(bf>>x)base.push_back(x);
 vector<char> inbase(m,0); int loc[120]; fill(loc,loc+120,-1);
 for(int i=0;i<m;i++) loc[core[i]]=i;
 for(int v:base){ if(loc[v]>=0) inbase[loc[v]]=1; }
 // permutation signatures
 static int sig[5][120]; vector<array<int,5>> perms; array<int,5> p{0,1,2,3,4}; do{perms.push_back(p);}while(next_permutation(p.begin(),p.end()));
 for(int j=0;j<5;j++){ map<array<int,4>,int> mp; int id=0;
   for(int w=0;w<120;w++){ array<int,4> s{}; int q=0; for(int k=0;k<5;k++) if(perms[w][k]!=j) s[q++]=perms[w][k]; auto it=mp.find(s); if(it==mp.end()){mp[s]=id; sig[j][w]=id++;} else sig[j][w]=it->second; }
 }
 vector<vector<bitset<128>>> fibm(5, vector<bitset<128>>(m));
 for(int j=0;j<5;j++) for(int i=0;i<m;i++) for(int k=0;k<m;k++) if(sig[j][core[i]]==sig[j][core[k]]) fibm[j][i].set(k);
 bitset<128> all; for(int i=0;i<m;i++) if(!inbase[i]) all.set(i);
 long long nodes=0, nosing=0, disc=0;
 vector<int> outR; outR.reserve(m);
 function<void(bitset<128>&,int)> rec=[&](bitset<128>& T,int cnt){
   ++nodes;
   if(cnt==Tsz){ // check other J
     bool ok=true;
     for(int j:J){ for(int i=0;i<m;i++) if(T.test(i)){ if((fibm[j][i]&T).count()==1){ok=false;break;} } if(!ok)break; }
     if(ok){ ++nosing; cout<<"RES"; for(int i=0;i<m;i++) if(!T.test(i)) cout<<" "<<core[i]; cout<<"\n"; }
     return;
   }
   if(Tsz-cnt > (int)all.count()) return;
   // choose next vertex: simple combination order over allowed vertices
   int start=-1; for(int i=0;i<m;i++) if(!T.test(i)&&!inbase[i]){start=i;break;}
   // not efficient; use explicit index recursion instead
 };
 // better: precompute allowed list and recurse by index with subset constraints checking at leaf only
 vector<int> allowed; for(int i=0;i<m;i++) if(!inbase[i]) allowed.push_back(i);
 // For speed if J nonempty, use class DFS on J[0]; else combos over allowed.
 if(!J.empty()){
   int j0=J[0];
   map<int, vector<int>> groups;
   for(int i:allowed) groups[sig[j0][core[i]]].push_back(i);
   vector<vector<int>> G; for(auto &kv:groups) G.push_back(kv.second);
   int nc=G.size();
   vector<vector<vector<int>>> choices(nc);
   for(int c=0;c<nc;c++){
     int g=G[c].size();
     for(int mask=0; mask<(1<<g); mask++){
       int pc=__builtin_popcount(mask); if(pc==1) continue;
       vector<int> ch; for(int z=0;z<g;z++) if((mask>>z)&1) ch.push_back(G[c][z]);
       choices[c].push_back(ch);
     }
   }
   vector<int> suf(nc+1,0); for(int c=nc-1;c>=0;c--) suf[c]=suf[c+1]+(int)G[c].size();
   bitset<128> T;
   function<void(int,int)> dfs=[&](int c,int cnt){
     ++nodes;
     if(cnt>Tsz) return;
     if(cnt+suf[c]<Tsz) return;
     if(c==nc){
       if(cnt!=Tsz) return;
       bool ok=true;
       for(int j:J){ for(int i=0;i<m;i++) if(T.test(i)){ if((fibm[j][i]&T).count()==1){ok=false;break;} } if(!ok)break; }
       if(ok){ if(!is_connected(T)){ ++disc; return; } ++nosing; cout<<"RES"; for(int i=0;i<m;i++) if(!T.test(i)) cout<<" "<<core[i]; cout<<"\n"; }
       return;
     }
     for(auto &ch:choices[c]){
       int sz=ch.size();
       if(cnt+sz>Tsz) continue;
       for(int i:ch) T.set(i);
       dfs(c+1,cnt+sz);
       for(int i:ch) T.reset(i);
     }
   };
   dfs(0,0);
 } else {
   int na=allowed.size();
   bitset<128> T;
   function<void(int,int)> dfs=[&](int pos,int cnt){
     ++nodes;
     if(cnt==Tsz){ if(!is_connected(T)){ ++disc; return; } ++nosing; cout<<"RES"; for(int i=0;i<m;i++) if(!T.test(i)) cout<<" "<<core[i]; cout<<"\n"; return; }
     if(pos==na) return;
     if(cnt+(na-pos)<Tsz) return;
     T.set(allowed[pos]); dfs(pos+1,cnt+1); T.reset(allowed[pos]);
     dfs(pos+1,cnt);
   };
   dfs(0,0);
 }
 cerr<<"nodes "<<nodes<<" nosing "<<nosing<<" disconnected "<<disc<<"\n";
 return 0;
}
