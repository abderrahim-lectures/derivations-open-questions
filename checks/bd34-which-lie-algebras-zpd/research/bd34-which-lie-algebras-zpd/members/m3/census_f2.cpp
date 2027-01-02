#include <bits/stdc++.h>
using namespace std;
static int idxp[4][4];
static int pa[6]={0,0,0,1,1,2}, pb[6]={1,2,3,2,3,3};
struct G { uint8_t b[4]; uint8_t inv[4]; };
vector<G> gl;
inline int brcode(uint32_t S,int i,int j){
  if(i==j) return 0;
  return (S >> (4*idxp[i][j])) & 15;
}
inline int brvec(uint32_t S,int v,int j){
  int r=0;
  for(int t=0;t<4;t++) if((v>>t)&1) r ^= brcode(S,t,j);
  return r;
}
inline int brbil(uint32_t S,int x,int y){
  int r=0;
  for(int a=0;a<4;a++) if((x>>a)&1) r ^= brvec(S,y,a);
  return r;
}
inline bool jacobi_ok(uint32_t S){
  for(int i=0;i<4;i++) for(int j=i+1;j<4;j++) for(int k=j+1;k<4;k++){
    int a=brcode(S,i,j); int b=brcode(S,j,k); int c=brcode(S,k,i);
    int r = brvec(S,a,k) ^ brvec(S,b,i) ^ brvec(S,c,j);
    if(r) return false;
  }
  return true;
}
inline int parity4(int x){ return __builtin_parity((unsigned)x); }
inline uint32_t transform(uint32_t S,const G& g){
  uint32_t out=0;
  for(int i=0;i<4;i++) for(int j=i+1;j<4;j++){
    int v=brbil(S,g.b[i],g.b[j]);
    int c=0;
    for(int k=0;k<4;k++) if(parity4(g.inv[k]&v)) c |= (1<<k);
    int k=idxp[i][j];
    out |= (uint32_t)c << (4*k);
  }
  return out;
}
int main(){
  for(int i=0;i<4;i++) for(int j=0;j<4;j++) for(int k=0;k<6;k++) if((pa[k]==i&&pb[k]==j)||(pa[k]==j&&pb[k]==i)) idxp[i][j]=k;
  // generate all ordered bases of F2^4
  for(int b0=1;b0<16;b0++){
    for(int b1=1;b1<16;b1++){
      if(b1==b0) continue;
      int span2[4]={0,b0,b1,b0^b1};
      for(int b2=1;b2<16;b2++){
        bool in2=false; for(int z:span2) if(z==b2) in2=true;
        if(in2) continue;
        int span3[8]; int ns=0;
        for(int z:span2){ span3[ns++]=z; span3[ns++]=z^b2; }
        for(int b3=1;b3<16;b3++){
          bool in3=false; for(int z:span3) if(z==b3) in3=true;
          if(in3) continue;
          // basis rows: fb[i] = b_i; build matrix P rows? Columns P[:,i] = b_i? We want b_i old coords of f_i.
          // Matrix with columns b_i; compute inverse (new coords of old basis vectors).
          // P[row r][col c] = bit r of b_c.
          uint8_t P[4]={0,0,0,0};
          int bs[4]={b0,b1,b2,b3};
          for(int c=0;c<4;c++) for(int r=0;r<4;r++) if((bs[c]>>r)&1) P[r] |= (1<<c);
          // invert P over F2: inv*P=I; rows of inv.
          uint8_t inv[4]={0,0,0,0};
          // initialize augmented [P | I], rows P (4-bit each) and I rows
          uint8_t a[4]; for(int r=0;r<4;r++) a[r]=P[r];
          uint8_t id[4]={1,2,4,8};
          for(int col=0;col<4;col++){
            int piv=-1; for(int r=col;r<4;r++) if((a[r]>>col)&1){piv=r;break;}
            if(piv<0){fprintf(stderr,"singular!\n");return 1;}
            swap(a[col],a[piv]); swap(id[col],id[piv]);
            for(int r=0;r<4;r++) if(r!=col && ((a[r]>>col)&1)){ a[r]^=a[col]; id[r]^=id[col]; }
          }
          for(int r=0;r<4;r++) inv[r]=id[r];
          G g; for(int i=0;i<4;i++){g.b[i]=bs[i]; g.inv[i]=inv[i];}
          gl.push_back(g);
        }
      }
    }
  }
  fprintf(stderr,"gl size %zu\n",gl.size());
  const uint32_t N=1u<<24;
  vector<uint8_t> visited(N,0);
  struct Rep{uint32_t S; int orbit;};
  vector<Rep> reps;
  long long valid=0;
  for(uint32_t S=0;S<N;S++){
    if(visited[S]) continue;
    if(!jacobi_ok(S)) continue;
    valid++;
    // mark orbit
    int osize=0;
    for(auto &g:gl){
      uint32_t T=transform(S,g);
      if(!visited[T]){visited[T]=1; osize++;}
    }
    reps.push_back({S,osize});
  }
  // count total valid visited
  long long vv=0; for(uint32_t S=0;S<N;S++) vv+=visited[S];
  printf("orbits=%zu valid=%lld visited_valid=%lld\n", reps.size(), valid, vv);
  // recompute orbit sizes exactly (including duplicates)
  for(auto &r:reps){
    int cnt=0;
    for(auto &g:gl){ uint32_t T=transform(r.S,g); (void)T; cnt++; }
    // actual distinct orbit size: count unique transforms
    vector<uint32_t> ts; ts.reserve(gl.size());
    for(auto &g:gl) ts.push_back(transform(r.S,g));
    sort(ts.begin(),ts.end()); ts.erase(unique(ts.begin(),ts.end()),ts.end());
    r.orbit=ts.size();
  }
  FILE* f=fopen("f2_reps.txt","w");
  for(auto &r:reps) fprintf(f,"%u %d\n", r.S, r.orbit);
  fclose(f);
  long long sum=0; int mn=1e9,mx=0;
  for(auto &r:reps){sum+=r.orbit; mn=min(mn,r.orbit); mx=max(mx,r.orbit);}
  printf("sum orbit sizes=%lld min=%d max=%d\n",sum,mn,mx);
}
