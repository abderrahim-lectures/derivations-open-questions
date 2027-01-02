#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int sing[65536];
int main(){
  for(int c=0;c<65536;c++){
    int rows[4];
    for(int i=0;i<4;i++){
      int r=0; for(int j=0;j<4;j++){ int b=(c>>(15-(4*i+j)))&1; r=(r<<1)|b; }
      rows[i]=r;
    }
    int rk=0;
    for(int col=3;col>=0;col--){
      int p=-1; for(int i=rk;i<4;i++) if((rows[i]>>col)&1){p=i;break;}
      if(p<0) continue;
      int tmp=rows[rk]; rows[rk]=rows[p]; rows[p]=tmp;
      for(int i=0;i<4;i++) if(i!=rk && ((rows[i]>>col)&1)) rows[i]^=rows[rk];
      rk++;
    }
    sing[c]=(rk<4);
  }
  FILE *f=fopen("f2classes.txt","r");
  char line[1000000];
  while(fgets(line,sizeof(line),f)){
    char *colon=strchr(line,':'); if(!colon) continue; *colon=0;
    char name[64]; strcpy(name,line);
    int codes[8192], n=0;
    char *tok=strtok(colon+1,",\n");
    while(tok){ codes[n++]=atoi(tok); tok=strtok(NULL,",\n"); }
    unsigned char inV[65536]; memset(inV,0,sizeof(inV));
    for(int i=0;i<n;i++) inV[codes[i]]=1;
    long ext=0; int sample=-1;
    for(int B=0;B<65536;B++){
      if(inV[B]) continue;
      int ok=1;
      for(int i=0;i<n;i++){ if(!sing[B^codes[i]]){ ok=0; break; } }
      if(ok){ ext++; if(sample<0) sample=B; }
    }
    printf("%s dim=%d extensions=%ld sample=%x\n",name,n,ext,sample);
  }
  return 0;
}
