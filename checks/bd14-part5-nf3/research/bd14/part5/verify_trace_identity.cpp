#include <bits/stdc++.h>
using namespace std;
int P=3;
vector<int8_t> ccoef; vector<int8_t> repCoeff; vector<uint16_t> wordClass; vector<int> seenStamp; int stamp=0;
uint64_t encode8(const int* w){ uint64_t x=0; for(int i=0;i<8;i++) x=x*8+w[i]; return x; }
array<int,8> cycminA(const array<int,8>& w){ array<int,8> best=w; for(int s=1;s<8;s++){ array<int,8> r; for(int i=0;i<8;i++) r[i]=w[(i+s)%8]; if(r<best) best=r; } return best; }
int main(){
  ccoef.assign(1<<24,0);
  ifstream in("research/bd14/c_terms.tsv"); string line;
  while(getline(in,line)){ if(line.empty()||line[0]=='#') continue; stringstream ss(line); int a; ss>>a; array<int,8> w; for(int i=0;i<8;i++) ss>>w[i]; int code=encode8(w.data()); ccoef[code]=((a%3)+3)%3; }
  // read gamma file: assign class ids by canonical code
  vector<int8_t> canonCoeff; unordered_map<uint64_t,int> canonId; canonId.reserve(6000);
  ifstream gin("research/bd14/part5/h_trace_char3.tsv");
  while(getline(gin,line)){ if(line.empty()) continue; stringstream ss(line); int a; ss>>a; array<int,8> w; for(int i=0;i<8;i++) ss>>w[i]; uint64_t code=encode8(w.data()); if(!canonId.count(code)){ int id=canonCoeff.size(); canonId[code]=id; canonCoeff.push_back((int8_t)a); } }
  repCoeff=canonCoeff; int NC=canonCoeff.size(); if(NC!=5040){printf("bad class count %d\n",NC); return 2;} seenStamp.assign(NC,0);
  wordClass.assign(1<<24,0);
  array<int,8> p={0,1,2,3,4,5,6,7};
  do{ auto cm=cycminA(p); uint64_t code=encode8(p.data()); uint64_t codeMin=encode8(cm.data()); auto it=canonId.find(codeMin); if(it==canonId.end()){printf("missing class\n"); exit(2);} wordClass[code]=(uint16_t)it->second; }while(next_permutation(p.begin(),p.end()));
  int tail[9], head[9]; for(int e=0;e<9;e++){ tail[e]=e/3; head[e]=e%3; }
  long long total=0, active=0, trails=0;
  int edges[8]; int path[8]; bool used[8];
  vector<int> outv[3];
  bool bad=false; int badtuple[8];
  // loop all 9^8 tuples via odometer
  long long NT=43046721;
  for(long long t=0;t<NT;t++){
    long long x=t; for(int i=0;i<8;i++){ edges[i]=x%9; x/=9; }
    int indeg[3]={0,0,0},outdeg[3]={0,0,0},adj[3]={0,0,0};
    for(int i=0;i<8;i++){ int a=tail[edges[i]],b=head[edges[i]]; outdeg[a]++; indeg[b]++; adj[a]|=1<<b; adj[b]|=1<<a; }
    bool bal=true; for(int v=0;v<3;v++) if(indeg[v]!=outdeg[v]){bal=false;break;}
    if(!bal) continue;
    int activeMask=0; for(int v=0;v<3;v++) if(outdeg[v]) activeMask|=1<<v;
    if(!activeMask) continue;
    int s=__builtin_ctz(activeMask); int vis=0, stack[3], sp=0; stack[sp++]=s; vis=1<<s;
    while(sp){ int v=stack[--sp]; for(int w=0;w<3;w++) if((adj[v]>>w&1)&&!(vis>>w&1)){ vis|=1<<w; stack[sp++]=w; } }
    if((vis&activeMask)!=activeMask) continue;
    active++; stamp++;
    for(int v=0;v<3;v++){ outv[v].clear(); }
    for(int i=0;i<8;i++) outv[tail[edges[i]]].push_back(i);
    for(int v=0;v<3;v++) sort(outv[v].begin(),outv[v].end());
    int M[3]={0,0,0}; int hsum=0;
    long long tcount=0;
    // DFS from each active vertex
    for(int start=0; start<3; start++) if(activeMask>>start&1){
      auto dfs = [&](auto&& self, int v, int mask, int depth) -> void {
        if(depth==8){
          tcount++;
          int code=0; for(int i=0;i<8;i++) code=code*8+path[i];
          M[start]+=ccoef[code]; if(M[start]>=3) M[start]-=3;
          int cid=wordClass[code];
          if(seenStamp[cid]!=stamp){ seenStamp[cid]=stamp; hsum+=repCoeff[cid]; if(hsum>=3) hsum-=3; }
          return;
        }
        for(int e: outv[v]) if(!(mask>>e&1)){ path[depth]=e; self(self,head[edges[e]],mask|(1<<e),depth+1); }
      };
      dfs(dfs,start,0,0);
    }
    trails+=tcount;
    // normalize hsum mod3
    hsum%=3; if(hsum<0) hsum+=3;
    if(M[0]!=M[1] || M[1]!=M[2] || M[0]!=hsum){
      bad=true; for(int i=0;i<8;i++) badtuple[i]=edges[i]; break;
    }
    if((t&0xFFFFFF)==0) { /* progress */ }
  }
  if(!bad){
    printf("EXHAUSTIVE TRACE IDENTITY PASSED over all 9^8 matrix-unit tuples mod 3: active=%lld trails=%lld\n",active,trails);
    printf("c(A)=tr(h(A)) for every matrix-unit tuple mod 3 => formal identity over every char-3 field\n");
    return 0;
  } else {
    printf("MISMATCH tuple edges:"); for(int i=0;i<8;i++) printf(" %d",badtuple[i]); printf("\n");
    return 1;
  }
}
