#include <bits/stdc++.h>
using namespace std;
static int q;
static int ordp[9][2]={{0,0},{0,1},{0,2},{1,0},{2,0},{1,1},{1,2},{2,1},{2,2}};
static int pospair[3][3];
static vector<int> check_at[10]; // triple index i*9+j*3+k checked at depth
static int vv[3][3][3];
static vector<vector<array<int,9>>> gls; // each matrix 9 entries row-major M[i][a]
static vector<vector<array<int,9>>> invs;
static unordered_set<uint64_t> seen;
static vector<uint64_t> reps;
static unsigned long long assoc_count=0;
static unsigned long long total_checks=0;

static int modinv(int a){a%=q;if(a<0)a+=q;for(int x=1;x<q;x++)if(a*x%q==1)return x;return 0;}
static bool invert3(const array<int,9>&A,array<int,9>&B){
 int m[3][6];
 for(int i=0;i<3;i++)for(int j=0;j<3;j++){m[i][j]=A[i*3+j];m[i][j+3]=(i==j);}
 for(int c=0;c<3;c++){
  int p=-1;for(int i=c;i<3;i++)if(m[i][c]){p=i;break;} if(p<0)return false;
  if(p!=c)for(int j=0;j<6;j++)swap(m[c][j],m[p][j]);
  int iv=modinv(m[c][c]); for(int j=0;j<6;j++)m[c][j]=m[c][j]*iv%q;
  for(int i=0;i<3;i++)if(i!=c&&m[i][c]){int f=m[i][c];for(int j=0;j<6;j++){m[i][j]=(m[i][j]-f*m[c][j])%q;if(m[i][j]<0)m[i][j]+=q;}}
 }
 for(int i=0;i<3;i++)for(int j=0;j<3;j++)B[i*3+j]=m[i][j+3];
 return true;
}
static void init_gl(){
 vector<int> perm(9); iota(perm.begin(),perm.end(),0);
 long long tot=1; for(int i=0;i<9;i++)tot*=q;
 for(long long code=0;code<tot;code++){
  long long t=code; array<int,9>A;
  for(int i=0;i<9;i++){A[i]=t%q;t/=q;}
  array<int,9>B;
  if(invert3(A,B)){gls.push_back({});invs.push_back({});gls.back().push_back(A);invs.back().push_back(B);}
 }
 fprintf(stderr,"GL3(%d)=%zu\n",q,gls.size());
}
static inline bool assoc_check_triple(int i,int j,int k){
 // (e_i e_j)e_k == e_i(e_j e_k)
 for(int t=0;t<3;t++){
  int L=0,R=0;
  for(int m=0;m<3;m++){
   L += vv[i][j][m]*vv[m][k][t];
   R += vv[j][k][m]*vv[i][m][t];
  }
  if((L-R)%q!=0) return false;
 }
 return true;
}
static uint64_t encode(){
 uint64_t code=0,mul=1;
 for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++){code += (uint64_t)vv[i][j][k]*mul;mul*=q;}
 return code;
}
static void decode(uint64_t code){
 for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++){vv[i][j][k]=code%q;code/=q;}
}
static uint64_t transform(const array<int,9>&M,const array<int,9>&N){
 int old[3][3][3]; memcpy(old,vv,sizeof(vv));
 for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int d=0;d<3;d++){
  int sum=0;
  for(int i=0;i<3;i++)if(M[i*3+a])for(int j=0;j<3;j++)if(M[j*3+b])for(int k=0;k<3;k++)if(old[i][j][k]&&N[d*3+k]){
   sum += M[i*3+a]*M[j*3+b]*old[i][j][k]*N[d*3+k];
  }
  vv[a][b][d]=((sum%q)+q)%q;
 }
 return encode();
}
static void handle_assoc(){
 assoc_count++;
 uint64_t code=encode();
 if(seen.find(code)!=seen.end()) return;
 uint64_t mincode=code;
 unordered_set<uint64_t> orb;
 for(size_t g=0;g<gls.size();g++){
  decode(code);
  uint64_t c2=transform(gls[g][0],invs[g][0]);
  orb.insert(c2);
  if(c2<mincode)mincode=c2;
  // verify associative
  decode(c2);
  for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++)if(!assoc_check_triple(i,j,k)){fprintf(stderr,"ORBIT NONASSOC!\n");exit(2);}
 }
 decode(code);
 for(auto c2:orb) seen.insert(c2);
 reps.push_back(mincode);
 fprintf(stderr,"class %zu code=%llu orbit=%zu total_assoc=%llu\n",reps.size(),(unsigned long long)mincode,orb.size(),assoc_count);
}
static void dfs(int depth){
 if(depth==9){ handle_assoc(); return; }
 int i=ordp[depth][0], j=ordp[depth][1];
 long long nvec=1; for(int t=0;t<3;t++)nvec*=q;
 for(long long c=0;c<nvec;c++){
  long long t=c; for(int k=0;k<3;k++){vv[i][j][k]=t%q;t/=q;}
  bool ok=true;
  for(int tidx: check_at[depth+1]){
   int a=tidx/9,b=(tidx/3)%3,c3=tidx%3;
   if(!assoc_check_triple(a,b,c3)){ok=false;break;}
  }
  if(ok) dfs(depth+1);
 }
}
int main(int argc,char**argv){
 if(argc<2){fprintf(stderr,"usage q\n");return 1;}
 q=atoi(argv[1]);
 for(int i=0;i<9;i++)pospair[ordp[i][0]][ordp[i][1]]=i+1;
 // compute first depth each triple checkable
 for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++){
  int mx=0;
  auto upd=[&](int a,int b){mx=max(mx,pospair[a][b]);};
  upd(i,j);upd(j,k);
  for(int m=0;m<3;m++){upd(m,k);upd(i,m);}
  check_at[mx].push_back(i*9+j*3+k);
 }
 for(int d=1;d<=9;d++){fprintf(stderr,"depth %d checks %zu\n",d,check_at[d].size());}
 init_gl();
 // reserve seen maybe
 seen.reserve(1000000);
 dfs(0);
 fprintf(stderr,"assoc_count=%llu classes=%zu seen=%zu\n",assoc_count,reps.size(),seen.size());
 // print reps sorted
 sort(reps.begin(),reps.end());
 printf("q %d assoc %llu classes %zu\n",q,assoc_count,reps.size());
 for(auto c: reps) printf("REP %llu\n",(unsigned long long)c);
 return 0;
}
