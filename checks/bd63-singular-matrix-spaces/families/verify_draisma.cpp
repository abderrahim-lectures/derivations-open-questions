// Exact modular verifier for Draisma sl_3 representations on Sym^k(K^3).
// Checks: (i) every certificate point has rank N-1 over F_p;
// (ii) the tangent equations at those points span a subspace of codimension 8
//      in the N^2-dimensional matrix space;
// (iii) the image of sl_3 lies in every tangent space.
// Arithmetic is exact over F_p, p=1000003 (prime). No floating point.
#include <bits/stdc++.h>
using namespace std;
using int64=long long;
static const int64 MOD=1000003;
int64 modpow(int64 a,int64 e){int64 r=1;while(e){if(e&1)r=r*a%MOD;a=a*a%MOD;e>>=1;}return r;}
int64 inv(int64 a){return modpow((a%MOD+MOD)%MOD,MOD-2);}

int K,N;
vector<array<int,3>> mons;
int idm[30][30][30];

vector<vector<int64>> make_basis(){
 memset(idm,-1,sizeof(idm));
 mons.clear();
 for(int a=0;a<=K;a++) for(int b=0;b<=K-a;b++){int c=K-a-b; idm[a][b][c]=mons.size(); mons.push_back({a,b,c});}
 N=mons.size();
 vector<vector<int64>> mats(8, vector<int64>(N*N,0));
 auto add=[&](int k,int to,int from,int64 val){ mats[k][to*N+from]=(mats[k][to*N+from]+val)%MOD; };
 for(int idx=0;idx<N;idx++){
   auto [a,b,c]=mons[idx];
   if(b>0) add(0,idm[a+1][b-1][c],idx,b); // E12
   if(c>0) add(1,idm[a+1][b][c-1],idx,c); // E13
   if(a>0) add(2,idm[a-1][b+1][c],idx,a); // E21
   if(c>0) add(3,idm[a][b+1][c-1],idx,c); // E23
   if(a>0) add(4,idm[a-1][b][c+1],idx,a); // E31
   if(b>0) add(5,idm[a][b-1][c+1],idx,b); // E32
   add(6,idx,idx,a-c); // H1
   add(7,idx,idx,b-c); // H2
 }
 for(auto &m:mats)for(auto &v:m){v%=MOD;if(v<0)v+=MOD;}
 return mats;
}

// Return rank; if rank n-1 compute a right kernel vector nullv.
int rref_rank_null(vector<vector<int64>> A, vector<int64>& nullv){
 int n=A.size(); vector<int> piv; int r=0;
 for(int c=0;c<n;c++){
  int pr=-1; for(int i=r;i<n;i++) if(A[i][c]){pr=i;break;}
  if(pr==-1) continue;
  swap(A[r],A[pr]);
  int64 iv=inv(A[r][c]);
  for(int j=c;j<n;j++) A[r][j]=A[r][j]*iv%MOD;
  for(int i=0;i<n;i++) if(i!=r && A[i][c]){
   int64 f=A[i][c];
   for(int j=c;j<n;j++){A[i][j]=(A[i][j]-f*A[r][j])%MOD;if(A[i][j]<0)A[i][j]+=MOD;}
  }
  piv.push_back(c); r++; if(r==n)break;
 }
 if(r!=n-1) return r;
 vector<char> isp(n,0); for(int c:piv)isp[c]=1;
 int freec=-1; for(int c=0;c<n;c++) if(!isp[c]){freec=c;break;}
 nullv.assign(n,0); nullv[freec]=1;
 for(int i=0;i<r;i++) nullv[piv[i]]=(MOD-A[i][freec])%MOD;
 return r;
}

int main(int argc,char**argv){
 if(argc<3){cerr<<"usage: verify_draisma K cert_file\n";return 1;}
 K=atoi(argv[1]);
 ifstream fin(argv[2]);
 if(!fin){cerr<<"cannot open "<<argv[2]<<"\n";return 1;}
 auto Bs=make_basis();
 cerr<<"Draisma Exact Verifier\n";
 cerr<<"degree k="<<K<<", N=dim Sym^k(K^3)="<<N<<", ambient dimension N^2="<<N*N<<"\n";
 int target=N*N-8;
 vector<vector<int64>> ech(N*N); vector<char> has(N*N,0);
 int tangent_rank=0, count=0, rank_errors=0, contain_errors=0;
 string line;
 while(getline(fin,line)){
   if(line.empty()) continue;
   // parse 8 comma-separated integers
   vector<int64> coef(8,0);
   stringstream ss(line); string tok;
   for(int k=0;k<8;k++){ if(!getline(ss,tok,',')){cerr<<"bad line\n";return 1;} coef[k]=stoll(tok)%MOD; }
   count++;
   vector<vector<int64>> A(N,vector<int64>(N,0));
   for(int k=0;k<8;k++) if(coef[k]) for(int i=0;i<N;i++)for(int j=0;j<N;j++)
      A[i][j]=(A[i][j]+coef[k]*Bs[k][i*N+j])%MOD;
   vector<int64> u,phi;
   int ru=rref_rank_null(A,u); if(ru!=N-1) rank_errors++;
   vector<vector<int64>> AT(N,vector<int64>(N));
   for(int i=0;i<N;i++)for(int j=0;j<N;j++)AT[i][j]=A[j][i];
   int rl=rref_rank_null(AT,phi); if(rl!=N-1) rank_errors++;
   if(ru!=N-1 || rl!=N-1) continue;
   // Verify image of sl3 lies in this tangent hyperplane: phi^T B_s u = 0 mod p.
   for(int k=0;k<8;k++){
     int64 val=0;
     for(int i=0;i<N;i++)for(int j=0;j<N;j++) val=(val+phi[i]*Bs[k][i*N+j]%MOD*u[j])%MOD;
     if(val!=0) contain_errors++;
   }
   vector<int64> v(N*N);
   for(int r=0;r<N;r++)for(int s=0;s<N;s++) v[r*N+s]=phi[r]*u[s]%MOD;
   // row-echelon insertion
   for(int c=0;c<N*N;c++){
     if(v[c]==0) continue;
     if(has[c]){
       int64 f=v[c]; auto &b=ech[c];
       for(int j=c;j<N*N;j++){v[j]=(v[j]-f*b[j])%MOD;if(v[j]<0)v[j]+=MOD;}
     } else {
       int64 iv=inv(v[c]); for(int j=c;j<N*N;j++)v[j]=v[j]*iv%MOD;
       ech[c]=v;has[c]=1;tangent_rank++;break;
     }
   }
 }
 // rank of Cartan point diag(1,2,-3) modulo p
 vector<vector<int64>> D(N,vector<int64>(N,0));
 for(int k=0;k<8;k++){
   int64 c=(k==6?1:(k==7?2:0));
   if(k==6) c=1; // careful D=diag(1,2,-3)= combination?
   // H1 acts a-c0coordinate? We use H1=a-c, H2=b-c. Want eigenvalues diag(1,2,-3) for variables:
   // diag(λ1,λ2,λ3) with trace0. H1 diag(1,0,-1), H2 diag(0,1,-1). λ=(1,2,-3)=1*H1+2*H2? sum=(1,2,-3). yes.
 }
 for(int k=0;k<8;k++){
   int64 c=(k==6?1:(k==7?2:0));
   if(c) for(int i=0;i<N;i++)for(int j=0;j<N;j++) D[i][j]=(D[i][j]+c*Bs[k][i*N+j])%MOD;
 }
 vector<int64> dummy; int rankD=rref_rank_null(D,dummy); // returns N-1 if corank1 else rank; if full N returns N
 // Actually rref_rank_null returns r; for rank N it returns N, for corank1 returns N-1.
 cerr<<"certificate points read="<<count<<"\n";
 cerr<<"rank errors (point not corank 1)="<<rank_errors<<"\n";
 cerr<<"violations of A subset tangent (should be 0)="<<contain_errors<<"\n";
 cerr<<"rank of all tangent hyperplanes mod "<<MOD<<" = "<<tangent_rank<<" (maximum = N^2-8 = "<<target<<")\n";
 cerr<<"rank of rho(diag(1,2,-3)) mod "<<MOD<<" = "<<rankD<<" (expected N-1 = "<<N-1<<")\n";

 // Rank of the eight flattened basis matrices over F_p (should be 8)
 vector<vector<int64>> flat(8, vector<int64>(N*N));
 for(int k=0;k<8;k++) for(int i=0;i<N*N;i++) flat[k][i]=Bs[k][i];
 vector<int> pivb; int rb=0;
 for(int c=0;c<N*N && rb<8;c++){
   int pr=-1; for(int i=rb;i<8;i++) if(flat[i][c]){pr=i;break;}
   if(pr<0) continue;
   swap(flat[rb],flat[pr]);
   int64 iv=inv(flat[rb][c]);
   for(int j=c;j<N*N;j++) flat[rb][j]=flat[rb][j]*iv%MOD;
   for(int i=0;i<8;i++) if(i!=rb && flat[i][c]){
     int64 f=flat[i][c];
     for(int j=c;j<N*N;j++){flat[i][j]=(flat[i][j]-f*flat[rb][j])%MOD;if(flat[i][j]<0)flat[i][j]+=MOD;}
   }
   pivb.push_back(c); rb++;
 }
 cerr<<"dimension of span of 8 basis matrices mod "<<MOD<<" = "<<rb<<" (expected 8)\n";

 bool ok=(rb==8 && rank_errors==0 && contain_errors==0 && tangent_rank==target && rankD==N-1);
 cout<<(ok?"RESULT: PASS":"RESULT: FAIL")<<"\n";
 return ok?0:2;
}
