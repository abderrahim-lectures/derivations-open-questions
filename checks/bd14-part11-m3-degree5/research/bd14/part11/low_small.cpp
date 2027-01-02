// Exact connected k-set (k=3,4,5) census containing word 0, printing all
// sets with external boundary <= B. Exact integer bitmasks only.
#include <bits/stdc++.h>
using namespace std;
struct Mask { uint64_t lo=0, hi=0; };
static inline Mask bor(Mask a,Mask b){return {a.lo|b.lo,a.hi|b.hi};}
static inline Mask band(Mask a,Mask b){return {a.lo&b.lo,a.hi&b.hi};}
static inline Mask andnot(Mask a,Mask b){return {a.lo&~b.lo,a.hi&~b.hi};}
static inline Mask bit(int i){return i<64?Mask{1ULL<<i,0}:Mask{0,1ULL<<(i-64)};}
static inline bool empty(Mask a){return !a.lo&&!a.hi;}
static inline int popc(Mask a){return __builtin_popcountll(a.lo)+__builtin_popcountll(a.hi);}
static inline int take(Mask &a){if(a.lo){int i=__builtin_ctzll(a.lo);a.lo&=a.lo-1;return i;}int i=64+__builtin_ctzll(a.hi);a.hi&=a.hi-1;return i;}
static Mask adj[120];
static bool connected(Mask m){ if(empty(m))return false; Mask tmp=m; int s=take(tmp); Mask reached=bit(s); Mask front=reached;
 while(!empty(front)){Mask nb{},f=front;while(!empty(f))nb=bor(nb,adj[take(f)]);Mask nxt=andnot(band(nb,m),reached);reached=bor(reached,nxt);front=nxt;} return popc(reached)==popc(m);}
static int external(Mask m){Mask nb{},t=m;while(!empty(t))nb=bor(nb,adj[take(t)]);return popc(andnot(nb,m));}
int main(int argc,char**argv){
 if(argc<3){cerr<<"usage: low_small adj B\n";return 2;}
 ifstream in(argv[1]); int B=stoi(argv[2]); static int A[120][120];
 for(int i=0;i<120;i++)for(int j=0;j<120;j++){if(!(in>>A[i][j]))return 2; if(A[i][j]) adj[i]=bor(adj[i],bit(j));}
 long long tot3=0,cnt3=0,tot4=0,cnt4=0,tot5=0,cnt5=0;
 for(int a=1;a<120;a++)for(int b=a+1;b<120;b++){Mask m=bor(bor(bit(0),bit(a)),bit(b)); if(!connected(m))continue; ++tot3; int e=external(m); if(e<=B){cnt3++;cout<<"LOW3 0 "<<a<<" "<<b<<" ext "<<e<<"\n";}}
 for(int a=1;a<120;a++)for(int b=a+1;b<120;b++)for(int c=b+1;c<120;c++){Mask m=bor(bor(bit(0),bit(a)),bor(bit(b),bit(c))); if(!connected(m))continue; ++tot4; int e=external(m); if(e<=B){cnt4++;cout<<"LOW4 0 "<<a<<" "<<b<<" "<<c<<" ext "<<e<<"\n";}}
 for(int a=1;a<120;a++)for(int b=a+1;b<120;b++)for(int c=b+1;c<120;c++)for(int d=c+1;d<120;d++){Mask m=bor(bor(bit(0),bit(a)),bor(bor(bit(b),bit(c)),bit(d))); if(!connected(m))continue; ++tot5; int e=external(m); if(e<=B){cnt5++;cout<<"LOW5 0 "<<a<<" "<<b<<" "<<c<<" "<<d<<" ext "<<e<<"\n";}}
 cerr<<"TOT3 "<<tot3<<" LOW3 "<<cnt3<<"\nTOT4 "<<tot4<<" LOW4 "<<cnt4<<"\nTOT5 "<<tot5<<" LOW5 "<<cnt5<<"\n";
 return 0;
}
