// Exact exhaustive maximality test for Alt_n(F_2), n=3,5.
// A canonical representative of each non-alternating coset has zero strict
// lower triangle. For each B we test every matrix B+A, A alternating.
#include <array>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;
template<int N> int detn(array<uint8_t,N> a){
 int rank=0;for(int col=0;col<N;++col){int p=rank;while(p<N&&!((a[p]>>col)&1))++p;if(p==N)return 0;swap(a[p],a[rank]);for(int i=rank+1;i<N;++i)if((a[i]>>col)&1)a[i]^=a[rank];++rank;}return 1;
}
template<int N> void run(){
 constexpr int NA=N*(N-1)/2, NR=N*(N+1)/2;
 vector<array<uint8_t,N>> alts;
 for(unsigned mask=0;mask<(1u<<NA);++mask){array<uint8_t,N>a{};int k=0;for(int i=0;i<N;++i)for(int j=i+1;j<N;++j,++k)if((mask>>k)&1){a[i]|=1u<<j;a[j]|=1u<<i;}alts.push_back(a);}
 unsigned long long tests=0,exceptions=0;
 for(unsigned mask=1;mask<(1u<<NR);++mask){array<uint8_t,N>b{};int k=0;for(int i=0;i<N;++i)for(int j=i;j<N;++j,++k)if((mask>>k)&1)b[i]|=1u<<j;
  bool all_singular=true;for(auto&a:alts){array<uint8_t,N>c;for(int i=0;i<N;++i)c[i]=a[i]^b[i];++tests;if(detn<N>(c)){all_singular=false;break;}}
  if(all_singular)++exceptions;
 }
 printf("Alt_%d(F_2): nonzero canonical cosets=%u determinant_tests=%llu singular_extensions=%llu\n",N,(1u<<NR)-1,tests,exceptions);
}
int main(){run<3>();run<5>();}
