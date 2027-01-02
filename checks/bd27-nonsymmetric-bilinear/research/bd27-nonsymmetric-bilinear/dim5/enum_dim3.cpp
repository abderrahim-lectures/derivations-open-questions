#include <bits/stdc++.h>
using namespace std;
int p,m=2;
int T[3][3][3];
long long total=0,assoc=0;
int main(int argc,char**argv){
    p=argc>1?atoi(argv[1]):3;
    int entries=m*m*(m+1); // 2*2*3=12
    long long N=1; for(int z=0;z<entries;z++) N*=p;
    vector<int> vals(entries);
    for(long long code=0;code<N;code++){
        long long x=code;
        for(int e=0;e<entries;e++){ vals[e]=x%p; x/=p; }
        int pos=0;
        for(int i=1;i<=m;i++) for(int j=1;j<=m;j++) for(int k=0;k<=m;k++) T[i][j][k]=vals[pos++];
        total++;
        bool ok=true;
        for(int i=1;i<=m && ok;i++) for(int j=1;j<=m && ok;j++) for(int k=1;k<=m && ok;k++){
            for(int r=0;r<=m;r++){
                int lhs=(r==k?T[i][j][0]:0), rhs=(r==i?T[j][k][0]:0);
                for(int l=1;l<=m;l++){
                    lhs+=T[i][j][l]*T[l][k][r];
                    rhs+=T[j][k][l]*T[i][l][r];
                }
                if(((lhs-rhs)%p+p)%p){ ok=false; break; }
            }
        }
        if(!ok) continue;
        assoc++;
        for(int i=1;i<=m;i++) for(int j=1;j<=m;j++){
            for(int k=0;k<=m;k++) cout<<T[i][j][k];
            cout<<' ';
        }
        cout<<'\n';
    }
    cerr<<"p="<<p<<" total="<<total<<" assoc="<<assoc<<"\n";
}
