// Exact exhaustive search for noncommuting pairs (A,B) in M_3(F_p)
// satisfying Q(T) = [[T,B],A] nilpotent for every T in M_3(F_p),
// with p = 3 or 5. No floating point and no randomness.
//
// Normalizations (all preserve the condition and base-type):
//  - Adding a scalar to A or to B does not change Q or [A,B].
//  - Similarity of B preserves the condition (conjugate A and T too).
// We therefore reduce B to one representative per orbit of similarity
// combined with scalar shifts (computed from the p^3+p^2+p rational
// canonical classes), and restrict A to a[0][0] = 0 (one per scalar orbit).
//
// For every candidate pair the span W of the nine images Q(E_ij) is computed.
// If all nine images are nilpotent, a basis of W is reduced over F_p and every
// linear combination is checked for nilpotence.  For p >= 5 the nilpotence
// condition on W is a polynomial identity of degree <= 3 in each coefficient,
// so checking the grid {0,1,2,3}^rank suffices; for p = 3 all 3^rank vectors
// are checked because x^3-x vanishes at every point of F_3.
#include <bits/stdc++.h>
using namespace std;
int n = 3, p = 3;
struct M { int a[3][3]; };
inline int modp(int x){ x %= p; if (x < 0) x += p; return x; }
inline M mul(const M&A, const M&B){ M C{}; for(int i=0;i<3;i++)for(int j=0;j<3;j++){int s=0;for(int k=0;k<3;k++)s+=A.a[i][k]*B.a[k][j];C.a[i][j]=s%p;} return C; }
inline M addm(const M&A, const M&B, int c=1){ M C; for(int i=0;i<3;i++)for(int j=0;j<3;j++) C.a[i][j]=modp(A.a[i][j]+c*B.a[i][j]); return C; }
inline M comm(const M&A, const M&B){ return addm(mul(A,B),mul(B,A),-1); }
inline bool zero(const M&A){ for(int i=0;i<3;i++)for(int j=0;j<3;j++) if(A.a[i][j]) return false; return true; }
inline bool nilp(const M&A){ M X=mul(A,A); X=mul(X,A); return zero(X); }
inline bool isScalar(const M&A){ int c=A.a[0][0]; for(int i=0;i<3;i++)for(int j=0;j<3;j++) if(A.a[i][j]!=(i==j?c:0)) return false; return true; }
inline int invp(int x){ x=modp(x); if(!x) return 0; for(int t=1;t<p;t++) if(x*t%p==1) return t; return 0; }
M scalar(int c){ M X{}; for(int i=0;i<3;i++) X.a[i][i]=modp(c); return X; }
bool proportional(const M&X,const M&Y){
  if(zero(Y)) return false;
  for(int i=0;i<3;i++)for(int j=0;j<3;j++) if(modp(Y.a[i][j])){
    int c=modp(X.a[i][j]*invp(Y.a[i][j]));
    if(!c) return false;
    for(int a=0;a<3;a++)for(int b=0;b<3;b++) if(modp(X.a[a][b])!=modp(c*Y.a[a][b])) return false;
    return true;
  }
  return false;
}
// Oriented base type: after scalar shifts, BB^2 = BB*AA = 0 and AA*BB = alpha BB, alpha != 0.
bool baseType(const M&A,const M&B){
  for(int sa=0; sa<p; ++sa) for(int sb=0; sb<p; ++sb){
    M AA=addm(A,scalar(sa)), BB=addm(B,scalar(sb));
    if(zero(BB)) continue;
    if(!zero(mul(BB,BB))) continue;
    if(!zero(mul(BB,AA))) continue;
    if(proportional(mul(AA,BB),BB)) return true;
  }
  return false;
}
void addCompanion(M&X,int off,const vector<int>&co){
  int d=co.size();
  for(int i=0;i<d;i++)for(int j=0;j<d;j++) X.a[off+i][off+j]=0;
  for(int j=0;j<d-1;j++) X.a[off+j+1][off+j]=1;
  for(int i=0;i<d;i++) X.a[off+i][off+d-1]=modp(co[i]);
}
array<int,3> charpoly(const M&A){
  int tr=modp(A.a[0][0]+A.a[1][1]+A.a[2][2]);
  int m01=modp(A.a[0][0]*A.a[1][1]-A.a[0][1]*A.a[1][0]);
  int m02=modp(A.a[0][0]*A.a[2][2]-A.a[0][2]*A.a[2][0]);
  int m12=modp(A.a[1][1]*A.a[2][2]-A.a[1][2]*A.a[2][1]);
  int c1=modp(m01+m02+m12);
  int det=0;
  det += A.a[0][0]*(A.a[1][1]*A.a[2][2]-A.a[1][2]*A.a[2][1]);
  det -= A.a[0][1]*(A.a[1][0]*A.a[2][2]-A.a[1][2]*A.a[2][0]);
  det += A.a[0][2]*(A.a[1][0]*A.a[2][1]-A.a[1][1]*A.a[2][0]);
  return {modp(-tr),c1,modp(-det)};
}
vector<int> minpoly(const M&A){
  if(isScalar(A)) return {modp(-A.a[0][0]),1};
  M A2=mul(A,A);
  for(int b=0;b<p;b++) for(int c=0;c<p;c++){
    M X=A2;
    for(int i=0;i<3;i++)for(int j=0;j<3;j++) X.a[i][j]=modp(X.a[i][j]+b*A.a[i][j]+(i==j?c:0));
    if(zero(X)) return {c,b,1};
  }
  auto cp=charpoly(A); return {cp[2],cp[1],cp[0],1};
}
string key(const M&A){
  auto cp=charpoly(A); auto mp=minpoly(A); string s;
  for(int x:cp) s+=to_string(x)+",";
  s+="|"; for(int x:mp) s+=to_string(x)+",";
  return s;
}
int main(int argc,char**argv){
  if(argc>1) p=atoi(argv[1]);
  if(p!=3 && p!=5){ cerr<<"Use p=3 or p=5\n"; return 2; }
  // all rational canonical classes of 3x3 matrices over F_p
  vector<M> allreps;
  for(int a=0;a<p;a++) allreps.push_back(scalar(a));
  for(int a=0;a<p;a++) for(int b=0;b<p;b++){
    M X{}; X.a[0][0]=a; int tr=(a+b)%p, det=(a*b)%p;
    addCompanion(X,1,{modp(-det),tr}); allreps.push_back(X);
  }
  for(int c0=0;c0<p;c0++)for(int c1=0;c1<p;c1++)for(int c2=0;c2<p;c2++){
    M X{}; addCompanion(X,0,{modp(-c0),modp(-c1),modp(-c2)}); allreps.push_back(X);
  }
  unordered_map<string,int> idx;
  for(size_t i=0;i<allreps.size();i++) idx[key(allreps[i])]=(int)i;
  vector<int> vis(allreps.size(),0), orbit;
  for(size_t i=0;i<allreps.size();i++) if(!vis[i]){
    orbit.push_back((int)i); vis[i]=1;
    for(int mu=1;mu<p;mu++){
      M S=addm(allreps[i],scalar(mu));
      auto it=idx.find(key(S));
      if(it==idx.end()){ cerr<<"internal error: missing similarity class\n"; return 3; }
      vis[it->second]=1;
    }
  }
  cerr<<"p="<<p<<" similarity classes="<<allreps.size()<<" scalar-shift orbits="<<orbit.size()<<"\n";
  int N=1; for(int i=0;i<8;i++) N*=p; // A normalized by a[0][0]=0
  vector<M> Aall; Aall.reserve(N);
  for(int code=0;code<N;code++){
    M A{}; int x=code;
    for(int k=1;k<9;k++){ int i=k/3,j=k%3; A.a[i][j]=x%p; x/=p; }
    Aall.push_back(A);
  }
  vector<M> E;
  for(int i=0;i<3;i++)for(int j=0;j<3;j++){ M X{}; X.a[i][j]=1; E.push_back(X); }
  long long noncomm=0, base=0, nonbase=0;
  for(int oi: orbit){
    M B=allreps[oi];
    if(isScalar(B)) continue;
    for(const M&A: Aall){
      if(zero(A)) continue;                 // A scalar => d=0
      if(isScalar(comm(A,B))) continue;     // commuting inner derivations
      bool allnil=true; vector<unsigned char> W; W.reserve(81);
      for(const M&T: E){
        M X=comm(comm(T,B),A);
        if(!nilp(X)){ allnil=false; break; }
        for(int i=0;i<3;i++)for(int j=0;j<3;j++) W.push_back((unsigned char)X.a[i][j]);
      }
      if(!allnil) continue;
      vector<vector<int>> rows;
      for(int r=0;r<9;r++){ vector<int> v(9); for(int c=0;c<9;c++) v[c]=W[r*9+c]; rows.push_back(v); }
      vector<vector<int>> Bb; vector<int> piv;
      for(auto r: rows){
        for(size_t bi=0;bi<Bb.size();bi++) if(r[piv[bi]]){
          int c=modp(r[piv[bi]]*invp(Bb[bi][piv[bi]]));
          for(int k=0;k<9;k++) r[k]=modp(r[k]-c*Bb[bi][k]);
        }
        int pi=-1; for(int k=0;k<9;k++) if(r[k]){ pi=k; break; }
        if(pi>=0){ Bb.push_back(r); piv.push_back(pi); }
      }
      int rk=Bb.size();
      int grid=(p==3?3:4);
      long long total=1; for(int i=0;i<rk;i++) total*=grid;
      bool ok=true;
      for(long long code2=0; code2<total && ok; ++code2){
        long long x=code2; vector<int> coeff(rk);
        for(int i=0;i<rk;i++){ coeff[i]=(int)(x%grid); x/=grid; }
        M X{}; for(int i=0;i<rk;i++) if(coeff[i])
          for(int k=0;k<9;k++){ int r=k/3,c=k%3; X.a[r][c]=modp(X.a[r][c]+coeff[i]*Bb[i][k]); }
        if(!nilp(X)) ok=false;
      }
      if(!ok) continue;
      ++noncomm;
      if(baseType(A,B)) ++base;
      else { ++nonbase; cout<<"NONBASE B="; for(int i=0;i<3;i++)for(int j=0;j<3;j++)cout<<B.a[i][j]; cout<<" A="; for(int i=0;i<3;i++)for(int j=0;j<3;j++)cout<<A.a[i][j]; cout<<"\n"; }
    }
  }
  cout<<"M_3(F_"<<p<<"): similarity_classes="<<allreps.size()<<" scalar_shift_orbits="<<orbit.size()
      <<" noncommuting_solutions(A normalized)="<<noncomm<<" base="<<base<<" nonbase="<<nonbase<<"\n";
  return nonbase==0 ? 0 : 1;
}
