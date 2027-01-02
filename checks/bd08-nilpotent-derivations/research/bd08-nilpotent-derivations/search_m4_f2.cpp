// Exact exhaustive search for noncommuting pairs (A,B) in M_4(F_2)
// satisfying Q(T) = [[T,B],A] nilpotent for every T in M_4(F_2).
// No floating point and no randomness.
//
// All 34 rational canonical similarity classes of 4x4 matrices over F_2 are
// generated.  Scalar shifts do not change Q or [A,B]; fixing one representative
// per similarity class is enough because every matrix is conjugate to exactly
// one class representative and conjugation preserves the condition.  This
// searches all A in M_4(F_2) for each B representative (2,228,224 pairs),
// which is exhaustive up to conjugation.
#include <bits/stdc++.h>
using namespace std;
const int n = 4, p = 2;
struct M { unsigned char a[4][4]; };
inline M mul(const M&A,const M&B){ M C{}; for(int i=0;i<4;i++)for(int j=0;j<4;j++){int s=0;for(int k=0;k<4;k++)s+=A.a[i][k]&B.a[k][j];C.a[i][j]=s&1;} return C; }
inline M sub(const M&A,const M&B){ M C; for(int i=0;i<4;i++)for(int j=0;j<4;j++) C.a[i][j]=A.a[i][j]^B.a[i][j]; return C; }
inline M comm(const M&A,const M&B){ return sub(mul(A,B),mul(B,A)); }
inline bool zero(const M&A){ for(int i=0;i<4;i++)for(int j=0;j<4;j++) if(A.a[i][j]) return false; return true; }
inline bool nilp(const M&A){ M X=mul(A,A); X=mul(X,X); return zero(X); }
inline bool isScalar(const M&A){ unsigned char c=A.a[0][0]; for(int i=0;i<4;i++)for(int j=0;j<4;j++) if(A.a[i][j]!=(i==j?c:0)) return false; return true; }
M scalar(int c){ M X{}; for(int i=0;i<4;i++) X.a[i][i]=c&1; return X; }
M fromBits(int code){ M A{}; int k=0; for(int i=0;i<4;i++)for(int j=0;j<4;j++){A.a[i][j]=(code>>k)&1;k++;} return A; }
bool prop2(const M&X,const M&Y){
  if(zero(Y)) return false;
  for(int i=0;i<4;i++)for(int j=0;j<4;j++) if(X.a[i][j]!=Y.a[i][j]) return false;
  return true; // over F_2 the only nonzero scalar is 1
}
bool baseType(const M&A,const M&B){
  for(int sa=0;sa<2;sa++) for(int sb=0;sb<2;sb++){
    M AA=A, BB=B;
    if(sa) for(int i=0;i<4;i++) AA.a[i][i]^=1;
    if(sb) for(int i=0;i<4;i++) BB.a[i][i]^=1;
    if(zero(BB)) continue;
    if(!zero(mul(BB,BB))) continue;
    if(!zero(mul(BB,AA))) continue;
    if(prop2(mul(AA,BB),BB)) return true;
  }
  return false;
}
// Put the companion matrix of x^d + c_{d-1}x^{d-1}+...+c_0 at block offset.
void addCompanion(M&X,int off,const vector<int>&co){
  int d=co.size();
  for(int i=0;i<d;i++)for(int j=0;j<d;j++) X.a[off+i][off+j]=0;
  for(int j=0;j<d-1;j++) X.a[off+j+1][off+j]=1;
  for(int i=0;i<d;i++) X.a[off+i][off+d-1]=co[i]&1;
}
int main(){
  const int N=1<<16;
  vector<M> all; all.reserve(N);
  for(int code=0;code<N;code++) all.push_back(fromBits(code));
  vector<M> reps;
  // partition [4]: all 16 monic quartics
  for(int mask=0;mask<16;mask++){
    vector<int> co(4); for(int i=0;i<4;i++) co[i]=(mask>>i)&1;
    M X{}; addCompanion(X,0,co); reps.push_back(X);
  }
  // partition [3,1]: d3=x-a, d4=(x-a)(x^2+q1 x+q0)
  for(int a=0;a<2;a++) for(int mask=0;mask<4;mask++){
    vector<int> q(2); for(int i=0;i<2;i++) q[i]=(mask>>i)&1;
    vector<int> c3(3); c3[0]=(a*q[0])&1; c3[1]=(q[0]+a*q[1])&1; c3[2]=(q[1]+a)&1;
    M X{}; vector<int> c1(1); c1[0]=a;
    addCompanion(X,0,c1); addCompanion(X,1,c3); reps.push_back(X);
  }
  // partition [2,2]: two equal quadratic blocks
  for(int mask=0;mask<4;mask++){
    vector<int> q(2); for(int i=0;i<2;i++) q[i]=(mask>>i)&1;
    M X{}; addCompanion(X,0,q); addCompanion(X,2,q); reps.push_back(X);
  }
  // partition [2,1,1]: linear a, linear a, quadratic (x-a)(x-b)
  for(int a=0;a<2;a++) for(int b=0;b<2;b++){
    vector<int> c1(1); c1[0]=a;
    vector<int> q(2); q[0]=(a*b)&1; q[1]=(a+b)&1;
    M X{}; addCompanion(X,0,c1); addCompanion(X,1,c1); addCompanion(X,2,q); reps.push_back(X);
  }
  // partition [1,1,1,1]: scalars
  for(int a=0;a<2;a++) reps.push_back(scalar(a));
  vector<M> E;
  for(int i=0;i<4;i++)for(int j=0;j<4;j++){ M X{}; X.a[i][j]=1; E.push_back(X); }
  long long noncomm=0, base=0, nonbase=0;
  for(size_t ri=0; ri<reps.size(); ++ri){
    M B=reps[ri];
    if(isScalar(B)) continue;
    for(int code=0;code<N;code++){
      M A=all[code];
      if(isScalar(A)) continue;
      if(isScalar(comm(A,B))) continue;
      bool allnil=true; vector<unsigned short> W; W.reserve(16);
      for(const M&T: E){
        M X=comm(comm(T,B),A);
        if(!nilp(X)){ allnil=false; break; }
        unsigned short r=0; int k=0;
        for(int i=0;i<4;i++)for(int j=0;j<4;j++){ if(X.a[i][j]) r|=(1u<<k); k++; }
        W.push_back(r);
      }
      if(!allnil) continue;
      // Gaussian elimination over F_2 on 16-bit rows to get a basis of W.
      vector<unsigned short> Bb; vector<int> piv;
      for(unsigned short row: W){
        unsigned short r=row;
        for(size_t bi=0;bi<Bb.size();bi++) if((r>>piv[bi])&1) r^=Bb[bi];
        if(r){ piv.push_back(__builtin_ctz((unsigned)r)); Bb.push_back(r); }
      }
      int rk=Bb.size();
      bool ok=true;
      for(unsigned int mask=0; mask<(1u<<rk) && ok; ++mask){
        unsigned short r=0;
        for(int i=0;i<rk;i++) if((mask>>i)&1) r^=Bb[i];
        M X{}; for(int k=0;k<16;k++) if((r>>k)&1) X.a[k/4][k%4]=1;
        if(!nilp(X)) ok=false;
      }
      if(!ok) continue;
      ++noncomm;
      if(baseType(A,B)) ++base;
      else {
        ++nonbase;
        cout<<"NONBASE rep="<<ri<<" A_code="<<code<<"\n";
      }
    }
  }
  cout<<"M_4(F_2): similarity_classes="<<reps.size()<<" noncommuting_solutions(A per class)="
      <<noncomm<<" base="<<base<<" nonbase="<<nonbase<<"\n";
  return nonbase==0 ? 0 : 1;
}
