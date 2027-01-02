#include <stdio.h>
#include <stdbool.h>
/* R = F_3[t]/(t^2), element a+bt encoded a+3b, a,b in {0,1,2}. */
static int mul(int x,int y){
  int a=x%3,b=x/3,c=y%3,d=y/3;
  int r0=(a*c)%3; int r1=(a*d+b*c)%3;
  return r0+3*r1;
}
int main(void){
  bool rel[9][9];
  for(int x=0;x<9;x++) for(int y=0;y<9;y++)
    rel[x][y]=(mul(x,y)==0); /* char !=2: x circ y=2xy, zero iff xy=0 */
  int p[9]; for(int i=0;i<9;i++) p[i]=i;
  long long cnt=0, total=0;
  do{
    total++;
    bool ok=true;
    for(int x=0;x<9 && ok;x++) for(int y=0;y<9;y++)
      if(rel[x][y] && !rel[p[x]][p[y]]){ ok=false; break; }
    if(ok) cnt++;
  } while( ( {
      int i=7; while(i>=0 && p[i]>=p[i+1]) i--;
      if(i<0) goto done;
      int j=8; while(p[j]<=p[i]) j--;
      int t=p[i]; p[i]=p[j]; p[j]=t;
      for(int l=i+1,r=8;l<r;l++,r--){t=p[l];p[l]=p[r];p[r]=t;}
      1; } ) );
done:
  printf("F_3[t]/(t^2): total permutations=%lld, preserving bijections=%lld\n",total,cnt);
  return 0;
}
