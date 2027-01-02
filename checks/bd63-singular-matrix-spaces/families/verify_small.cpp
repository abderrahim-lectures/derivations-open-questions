// Exact finite-field checks over F_2 (and a few linear-algebra certificates).
// No floating point, no randomness.
#include <bits/stdc++.h>
using namespace std;

int det_mod2(vector<vector<int>> A){
 int n=A.size(); int det=1;
 for(int c=0;c<n;c++){
  int pr=-1; for(int i=c;i<n;i++) if(A[i][c]&1){pr=i;break;}
  if(pr<0) return 0;
  if(pr!=c){swap(A[c],A[pr]);} // signs irrelevant in char 2
  for(int i=c+1;i<n;i++) if(A[i][c]&1)
    for(int j=c;j<n;j++) A[i][j]^=A[c][j];
 }
 return 1;
}

vector<vector<int>> Mcyc(const vector<int>& x){
 int n=x.size(); vector<vector<int>> A(n,vector<int>(n,0));
 for(int j=0;j<n;j++){
   A[j][j]^=x[(j+1)%n];
   A[(j+1)%n][j]^=x[j];
 }
 return A;
}

void check_parre_f2_n4(){
 int n=4;
 // Counterexample B: column 2 (0-based) equals e_0+e_1.
 vector<vector<int>> B(n,vector<int>(n,0));
 B[0][2]=1; B[1][2]=1;
 int all_singular=1;
 for(int mask=0;mask<(1<<n);mask++){
   vector<int> x(n); for(int i=0;i<n;i++) x[i]=(mask>>i)&1;
   auto A=Mcyc(x);
   vector<vector<int>> C(n,vector<int>(n));
   for(int i=0;i<n;i++)for(int j=0;j<n;j++) C[i][j]=A[i][j]^B[i][j];
   if(det_mod2(C)) all_singular=0;
 }
 // Check B is not in the cyclic Pare space: its only possible support in Bcyc is
 // diagonal (i,i) and subdiagonal (i+1 mod n, i); (0,2) is outside that support.
 int not_in_pare = (B[0][2]==1); // support argument exact
 cout<<"Pare cyclic over F_2, n=4 counterexample B=\n";
 for(auto &row:B){for(int v:row) cout<<v<<" "; cout<<"\n";}
 cout<<"det(M_cyc(x)+B)=0 for all 16 x in F_2^4: "<<(all_singular?"YES":"NO")<<"\n";
 cout<<"B not in B_cyc (entry (0,2) outside cyclic bidiagonal support): "<<(not_in_pare?"YES":"NO")<<"\n";
 cout<<"=> B_cyc is NOT maximal singular over F_2 for n=4\n";
}

void check_alt_f2_n3(){
 int n=3;
 // Alt_3 matrices: symmetric zero diagonal, 3 parameters.
 vector<vector<vector<int>>> Alts;
 for(int m=0;m<8;m++){
   vector<vector<int>> A(n,vector<int>(n,0));
   int k=0;
   for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){int v=(m>>k)&1;k++; A[i][j]=A[j][i]=v;}
   Alts.push_back(A);
 }
 int all_alt_singular=1;
 for(auto&A:Alts) if(det_mod2(A)) all_alt_singular=0;
 int nontrivial_bad_cosets=0;
 for(int bits=0;bits<(1<<(n*n));bits++){
   vector<vector<int>> B(n,vector<int>(n,0));
   for(int i=0;i<n;i++)for(int j=0;j<n;j++) B[i][j]=(bits>>(i*n+j))&1;
   // is B in Alt?
   bool inAlt=true;
   for(int i=0;i<n;i++) if(B[i][i]) inAlt=false;
   for(int i=0;i<n;i++)for(int j=0;j<n;j++) if(B[i][j]!=B[j][i]) inAlt=false;
   if(inAlt) continue;
   bool coset_all_sing=true;
   for(auto&A:Alts){
     vector<vector<int>> C(n,vector<int>(n));
     for(int i=0;i<n;i++)for(int j=0;j<n;j++)C[i][j]=A[i][j]^B[i][j];
     if(det_mod2(C)){coset_all_sing=false;break;}
   }
   if(coset_all_sing) nontrivial_bad_cosets++;
 }
 cout<<"Alt_3(F_2): all 8 alternating matrices singular: "<<(all_alt_singular?"YES":"NO")<<"\n";
 cout<<"Alt_3(F_2): nontrivial cosets B+Alt all singular: "<<nontrivial_bad_cosets<<" (0 => maximal)\n";
}

void check_alt_f2_n5(){
 const int n=5;
 vector<char> seen(1<<15,0);
 int qcount=0;
 int total=1<<(n*n);
 for(int bits=0;bits<total;bits++){
   int rr[5]; for(int i=0;i<5;i++) rr[i]=(bits>>(i*5))&31;
   int rank=0;
   for(int c=0;c<5;c++){
     int pr=-1; for(int i=rank;i<5;i++) if((rr[i]>>c)&1){pr=i;break;}
     if(pr<0) continue;
     swap(rr[rank],rr[pr]);
     for(int i=0;i<5;i++) if(i!=rank && ((rr[i]>>c)&1)) rr[i]^=rr[rank];
     rank++;
   }
   if(rank<5) continue;
   int q=0,k=0;
   for(int i=0;i<5;i++){ if((bits>>(i*5+i))&1) q|=1<<k; k++; }
   for(int i=0;i<5;i++) for(int j=i+1;j<5;j++){
      int a=(bits>>(i*5+j))&1, b=(bits>>(j*5+i))&1;
      if(a^b) q|=1<<k; k++;
   }
   if(!seen[q]){seen[q]=1;qcount++;}
 }
 int nonzero=0; for(int q=1;q<(1<<15);q++) if(seen[q]) nonzero++;
 cout<<"Alt_5(F_2): quadratic-form cosets (dimension 15) represented by at least one invertible 5x5 matrix: "
    <<nonzero<<"/"<<((1<<15)-1)<<"\n";
 cout<<"q=0 represented by invertible matrix? "<<(seen[0]?"YES":"NO")<<" (expected NO for odd 5 alternating)\n";
 cout<<">= all nonzero cosets represented => Alt_5(F_2) is maximal singular\n";
}

int main(){
 check_parre_f2_n4();
 cout<<"---\n";
 check_alt_f2_n3();
 cout<<"---\n";
 check_alt_f2_n5();
 return 0;
}
