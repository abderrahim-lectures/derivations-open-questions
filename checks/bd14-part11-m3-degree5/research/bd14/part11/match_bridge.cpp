#include <bits/stdc++.h>
using namespace std;
struct Mask{uint64_t a=0,b=0; bool operator==(Mask const&o)const{return a==o.a&&b==o.b;}};
struct MaskHash{size_t operator()(Mask const&m)const{return hash<uint64_t>()(m.a)^(hash<uint64_t>()(m.b)*0x9e3779b97f4a7c15ULL);}};
static inline void setb(Mask&m,int v){if(v<64)m.a|=1ULL<<v; else m.b|=1ULL<<(v-64);}
static inline bool getb(Mask m,int v){return v<64?((m.a>>v)&1):((m.b>>(v-64))&1);}
static inline Mask andnot(Mask x,Mask y){return {x.a&~y.a,x.b&~y.b};}
static inline int popc(Mask x){return __builtin_popcountll(x.a)+__builtin_popcountll(x.b);}
static vector<int> parse_ints(const string&s){vector<int>v;if(s.empty())return v;stringstream ss(s);string z;while(getline(ss,z,','))if(!z.empty())v.push_back(stoi(z));return v;}
int main(int argc,char**argv){
 if(argc<4){cerr<<"usage: match_bridge cands residuals base_csv\n";return 2;}
 ifstream cf(argv[1]);
 struct Cand{int idx; Mask req; Mask cbE; int rawidx;};
 vector<Cand> cands; int rawidx=0;
 Mask base;
 for(int v:parse_ints(argv[3])) setb(base,v);
 unordered_map<Mask, vector<int>, MaskHash> byreq; vector<Mask> keys;
 string line;
 while(getline(cf,line)){
   if(line.rfind("CAND ",0)!=0) continue;
   ++rawidx; // index lines in cands file
   // parse tokens key=val
   map<string,string> kv; stringstream ss(line); string tok; ss>>tok;
   while(ss>>tok){auto p=tok.find('=');if(p!=string::npos)kv[tok.substr(0,p)]=tok.substr(p+1);}
   if(!kv.count("E")) continue;
   int E=stoi(kv["E"]);
   Mask req, cbE;
   for(int w:parse_ints(kv["CA"])) setb(req,w);
   if(kv["CB"]!=""){
     stringstream s2(kv["CB"]); string z;
     while(getline(s2,z,',')){
       auto p=z.find(':'); int w=stoi(z.substr(0,p)), u=stoi(z.substr(p+1));
       if(u!=E) setb(req,w); else setb(cbE,w);
     }
   }
   req=andnot(req,base); cbE=andnot(cbE,base);
   if(cbE.a==0&&cbE.b==0) continue;
   int ci=cands.size();
   cands.push_back({ci,req,cbE,rawidx-1});
   auto it=byreq.find(req);
   if(it==byreq.end()){ keys.push_back(req); byreq[req].push_back(ci); }
   else it->second.push_back(ci);
 }
 ifstream rf(argv[2]);
 vector<int> selected; long long total=0, matched=0, unmatched=0;
 while(getline(rf,line)){
   Mask R; stringstream ss(line); int v; while(ss>>v) setb(R,v);
   Mask Rextra=andnot(R,base); // base words are deleted; T words in core\base survive if not in Rextra
   ++total; int found=-1;
   // choose iteration: keys loop vs submask enumeration not needed; keys small
   for(auto &k:keys){
     if((k.a & ~Rextra.a)==0 && (k.b & ~Rextra.b)==0){
       for(int ci: byreq[k]){
         Mask surv=andnot(cands[ci].cbE,Rextra);
         if(popc(surv)==1){ found=ci; break; }
       }
       if(found>=0) break;
     }
   }
   if(found>=0){ ++matched; selected.push_back(found); }
   else { ++unmatched; if(unmatched<=5){ cerr<<"UNMATCHED R:"; for(int i=0;i<120;i++) if(getb(R,i)) cerr<<" "<<i; cerr<<"\n"; } }
 }
 sort(selected.begin(),selected.end()); selected.erase(unique(selected.begin(),selected.end()),selected.end());
 cout<<"TOTAL "<<total<<" MATCHED "<<matched<<" UNMATCHED "<<unmatched<<" CANDIDATES "<<cands.size()<<" KEYS "<<keys.size()<<" USED "<<selected.size()<<"\n";
 for(int ci:selected) cout<<"USED_RAW "<<cands[ci].rawidx<<"\n";
 return unmatched?1:0;
}
