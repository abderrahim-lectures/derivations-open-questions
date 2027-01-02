#include <bits/stdc++.h>
using namespace std;
struct Key{uint64_t a,b; bool operator==(Key const&o)const{return a==o.a&&b==o.b;}};
struct KeyHash{size_t operator()(Key const&k)const{uint64_t x=k.a*11995408973635179863ULL;uint64_t y=k.b+0x9e3779b97f4a7c15ULL+((k.a<<6)+(k.a>>2));return size_t(x^y);}};
static inline Key addv(Key k,int v){return v<64?Key{k.a|(1ULL<<v),k.b}:Key{k.a,k.b|(1ULL<<(v-64))};}
int main(int argc,char**argv){
 if(argc<2){cerr<<"usage adj\n";return 2;} ifstream f(argv[1]); static int adj[120][120];
 for(int i=0;i<120;i++)for(int j=0;j<120;j++)if(!(f>>adj[i][j]))return 2;
 uint64_t lo[120]={},hi[120]={}; for(int i=0;i<120;i++)for(int j=0;j<120;j++)if(adj[i][j]){if(j<64)lo[i]|=1ULL<<j;else hi[i]|=1ULL<<(j-64);}
 auto verts=[&](Key k){vector<int>v;for(uint64_t t=k.a;t;t&=t-1)v.push_back(__builtin_ctzll(t));for(uint64_t t=k.b;t;t&=t-1)v.push_back(64+__builtin_ctzll(t));return v;};
 auto extk=[&](Key k){uint64_t uL=0,uH=0;for(int v:verts(k)){uL|=lo[v];uH|=hi[v];}return __builtin_popcountll(uL&~k.a)+__builtin_popcountll(uH&~k.b);};
 auto extmask=[&](Key k){uint64_t uL=0,uH=0;for(int v:verts(k)){uL|=lo[v];uH|=hi[v];}return Key{uL&~k.a,uH&~k.b};};
 auto conn6=[&](int vs[6]){int seen=1;while(1){int ns=seen;for(int i=0;i<6;i++)if((seen>>i)&1)for(int j=0;j<6;j++)if(adj[vs[i]][vs[j]])ns|=1<<j;if(ns==seen)break;seen=ns;}return seen==63;};
 unordered_set<Key,KeyHash> S6; long long cnt6=0; int vs[6];vs[0]=0; int min6=999;
 for(int a=1;a<120;a++){vs[1]=a;for(int b=a+1;b<120;b++){vs[2]=b;for(int c=b+1;c<120;c++){vs[3]=c;for(int d=c+1;d<120;d++){vs[4]=d;for(int e=d+1;e<120;e++){vs[5]=e;if(!conn6(vs))continue;++cnt6;Key k{0,0};for(int z=0;z<6;z++)k=addv(k,vs[z]);int ex=extk(k);min6=min(min6,ex);if(ex<=84)S6.insert(k);}}}}}
 cerr<<"cnt6 "<<cnt6<<" min6 "<<min6<<" S6<=84 "<<S6.size()<<"\n";
 auto extend_keep=[&](const unordered_set<Key,KeyHash>&src,int cut){unordered_set<Key,KeyHash>dst;dst.reserve(src.size()*8+100);for(Key k:src){Key cd=extmask(k);for(uint64_t t=cd.a;t;t&=t-1){Key k2=addv(k,__builtin_ctzll(t));if(extk(k2)<=cut)dst.insert(k2);}for(uint64_t t=cd.b;t;t&=t-1){Key k2=addv(k,64+__builtin_ctzll(t));if(extk(k2)<=cut)dst.insert(k2);}}return dst;};
 auto S7=extend_keep(S6,83);
 long long s7le80=0; int min7=999;
 for(Key k:S7){int ex=extk(k);min7=min(min7,ex);if(ex<=82){s7le80++;cout<<"LOW7";for(int v:verts(k))cout<<" "<<v;cout<<" ext "<<ex<<"\n";}}
 cerr<<"S7<=83 "<<S7.size()<<" min7 "<<min7<<" S7<=82 "<<s7le80<<"\n";
 auto S8=extend_keep(S7,82);
 long long cnt8=S8.size(); int min8=999;
 for(Key k:S8)min8=min(min8,extk(k));
 cerr<<"S8<=82 "<<cnt8<<" min8 "<<min8<<"\n";
 for(Key k:S8){cout<<"LOW8";for(int v:verts(k))cout<<" "<<v;cout<<" ext "<<extk(k)<<"\n";}
 return 0;
}
