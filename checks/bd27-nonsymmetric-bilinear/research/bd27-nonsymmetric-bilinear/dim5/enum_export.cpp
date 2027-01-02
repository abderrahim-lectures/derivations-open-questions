#include <bits/stdc++.h>
using namespace std;
int p, m=3;
int T[4][4][4];
long long total=0;
bool assigned[4][4];
int order_i[9]={1,1,1,2,3,2,2,3,3};
int order_j[9]={1,2,3,1,1,2,3,2,3};
static inline int modp(int x){ x%=p; if(x<0)x+=p; return x; }
bool check_constr(int i,int j,int k){
    for(int r=0;r<=m;r++){
        int lhs=0, rhs=0;
        if(r==k) lhs += T[i][j][0];
        for(int l=1;l<=m;l++) lhs += T[i][j][l]*T[l][k][r];
        if(r==i) rhs += T[j][k][0];
        for(int l=1;l<=m;l++) rhs += T[j][k][l]*T[i][l][r];
        if(modp(lhs)!=modp(rhs)) return false;
    }
    return true;
}
bool check_new(){
    bool rowc[4]={false}, colc[4]={false};
    for(int i=1;i<=3;i++){
        rowc[i]=assigned[i][1]&&assigned[i][2]&&assigned[i][3];
        colc[i]=assigned[1][i]&&assigned[2][i]&&assigned[3][i];
    }
    for(int i=1;i<=3;i++) if(rowc[i]) for(int k=1;k<=3;k++) if(colc[k])
        for(int j=1;j<=3;j++) if(!check_constr(i,j,k)) return false;
    return true;
}
void emit(){
    // format: for i=1..3,j=1..3: 4 digits T[i][j][0..3]; space separated pairs; newline per table
    for(int i=1;i<=3;i++) for(int j=1;j<=3;j++){
        for(int k=0;k<=3;k++) cout<<T[i][j][k];
        cout<<' ';
    }
    cout<<'\n';
}
void dfs(int d){
    if(d==9){ total++; emit(); return; }
    int i=order_i[d], j=order_j[d];
    int lim=1; for(int z=0;z<4;z++) lim*=p;
    for(int code=0; code<lim; code++){
        int x=code;
        for(int k=0;k<=3;k++){ T[i][j][k]=x%p; x/=p; }
        assigned[i][j]=true;
        if(check_new()) dfs(d+1);
        assigned[i][j]=false;
    }
}
int main(int argc,char**argv){
    p=argc>1?atoi(argv[1]):2;
    memset(T,0,sizeof(T)); memset(assigned,0,sizeof(assigned));
    dfs(0);
    cerr<<"p="<<p<<" total="<<total<<"\n";
}
