#include <bits/stdc++.h>
using namespace std;
static int idxp[4][4];
static int pa[6]={0,0,0,1,1,2}, pb[6]={1,2,3,2,3,3};
inline int brcode(uint32_t S,int i,int j){
  if(i==j) return 0;
  return (S >> (4*idxp[i][j])) & 15;
}
inline int brvec(uint32_t S,int v,int j){
  int r=0;
  for(int t=0;t<4;t++) if((v>>t)&1) r ^= brcode(S,t,j);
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
int main(){
  for(int i=0;i<4;i++) for(int j=0;j<4;j++) for(int k=0;k<6;k++) if((pa[k]==i&&pb[k]==j)||(pa[k]==j&&pb[k]==i)) idxp[i][j]=k;
  long long total=0, valid=0;
  for(uint32_t S=0; S<(1u<<24); S++){
    total++;
    if(jacobi_ok(S)) valid++;
  }
  printf("total=%lld valid=%lld\n", total, valid);
}
