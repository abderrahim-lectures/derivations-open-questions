// Exhaustively test maximality over F_2 of the cyclic Pare space
// phi(x)=(A_1 x|...|A_n x), A_i=E_{i,i+1}-E_{i+1,i}, indices cyclic.
// Canonical cosets are zero on pivot coordinates of a row basis of the space.
#include <array>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;
template<int N> int detn(array<uint32_t,N> a){
 int r=0;for(int c=0;c<N;++c){int p=r;while(p<N&&!((a[p]>>c)&1))++p;if(p==N)return 0;swap(a[p],a[r]);for(int i=r+1;i<N;++i)if((a[i]>>c)&1)a[i]^=a[r];++r;}return 1;
}
template<int N> void run(){
 constexpr int NN=N*N;using Rows=array<uint32_t,N>;
 vector<uint32_t> basis;
 for(int i=0;i<N;++i){Rows a{}; // phi(e_i): column c has A_c e_i
  for(int c=0;c<N;++c){int next=(c+1)%N;
   if(i==next)a[c]|=1u<<c;       // +x_{c+1} in row c
   if(i==c)a[next]|=1u<<c;       // -x_c in row c+1 (+ in F_2)
  }
  uint32_t row=0;for(int r=0;r<N;++r)for(int c=0;c<N;++c)if((a[r]>>c)&1)row|=1u<<(r*N+c);basis.push_back(row);
 }
 // RREF of the n-dimensional row space in ambient NN coordinates.
 int rank=0;vector<int> piv;
 for(int c=0;c<NN&&rank<N;++c){int p=rank;while(p<N&&!((basis[p]>>c)&1))++p;if(p==N)continue;swap(basis[p],basis[rank]);for(int i=0;i<N;++i)if(i!=rank&&((basis[i]>>c)&1))basis[i]^=basis[rank];piv.push_back(c);++rank;}
 if(rank!=N){printf("basis rank error n=%d rank=%d\n",N,rank);return;}
 vector<int> freecols;vector<char> isp(NN);for(int c:piv)isp[c]=1;for(int c=0;c<NN;++c)if(!isp[c])freecols.push_back(c);
 vector<uint32_t> space(1u<<N);for(unsigned z=1;z<(1u<<N);++z){int b=__builtin_ctz(z);space[z]=space[z^(1u<<b)]^basis[b];}
 unsigned long long total=1ull<<freecols.size(),tests=0;vector<unsigned long long> exceptions;
 for(unsigned long long mask=1;mask<total;++mask){uint32_t brow=0;for(size_t k=0;k<freecols.size();++k)if((mask>>k)&1)brow|=1u<<freecols[k];
  bool allsing=true;for(uint32_t v:space){uint32_t row=brow^v;Rows a{};for(int r=0;r<N;++r)for(int c=0;c<N;++c)if((row>>(r*N+c))&1)a[r]|=1u<<c;++tests;if(detn<N>(a)){allsing=false;break;}}
  if(allsing)exceptions.push_back(mask);
 }
 printf("cyclic Pare n=%d field=F_2 dimension=%d cosets=%llu determinant_tests=%llu exceptions=%zu\n",N,N,total-1,tests,exceptions.size());
 size_t shown=0;for(auto mask:exceptions){if(shown++>=10){printf("... further exceptions suppressed ...\n");break;}uint32_t row=0;for(size_t k=0;k<freecols.size();++k)if((mask>>k)&1)row|=1u<<freecols[k];printf("exception canonical matrix (rows):\n");for(int r=0;r<N;++r){for(int c=0;c<N;++c)printf("%u%s",(row>>(r*N+c))&1,c==N-1?"\n":" ");}}
}
int main(){run<3>();run<5>();}
