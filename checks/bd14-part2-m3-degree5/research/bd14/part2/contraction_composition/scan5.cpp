#include <bits/stdc++.h>
using namespace std;
int main(int argc, char** argv){
    vector<array<int,5>> P; array<int,5> a={0,1,2,3,4};
    do{P.push_back(a);}while(next_permutation(a.begin(),a.end()));
    if(P.size()!=120) return 2;
    // read deltas from templates tsv arg
    const char* tsv = (argc>1)?argv[1]:"research/bd14/templates_m3_d5.tsv";
    set<array<int,5>> A;
    { ifstream in(tsv); string line; getline(in,line); while(getline(in,line)){ if(line.empty())continue; string ds; stringstream ss(line); ss>>ds; array<int,5> d{}; for(int k=0;k<5;k++) d[k]=ds[k]-'0'; A.insert(d);} }
    for(auto d: vector<array<int,5>>(A.begin(),A.end())){ array<int,5> inv{}; for(int k=0;k<5;k++) inv[d[k]]=k; A.insert(inv);}
    if(A.size()!=42){ cerr<<"A size "<<A.size()<<"\n"; return 3;}
    bool adj[120][120]={};
    for(int i=0;i<120;i++)for(int k=0;k<120;k++) if(i!=k){
        int inv[5]; for(int r=0;r<5;r++) inv[P[i][r]]=r;
        array<int,5> d{}; for(int r=0;r<5;r++) d[r]=inv[P[k][r]];
        if(A.count(d)) adj[i][k]=true;
    }
    int delcode[120][5];
    for(int i=0;i<120;i++)for(int j=0;j<5;j++){
        int code=0; for(int r=0;r<5;r++){int x=P[i][r]; if(x==j)continue; code=code*5+x;} delcode[i][j]=code;
    }
    // pair fibers: 10 pairs
    int pairidx[5][5]; int pc=0; for(int j=0;j<5;j++)for(int k=j+1;k<5;k++) pairidx[j][k]=pairidx[k][j]=pc++;
    int pfiber[10][120];
    for(int j=0;j<5;j++)for(int k=j+1;k<5;k++){
        int pid=pairidx[j][k];
        map<array<int,3>,int> codes; int nxt=0;
        for(int i=0;i<120;i++){
            vector<int> rem; for(int v=0;v<5;v++) if(v!=j&&v!=k) rem.push_back(v);
            int rankv[5]; for(int r=0;r<3;r++) rankv[rem[r]]=r;
            array<int,3> key{}; int t=0;
            for(int r=0;r<5;r++){ int x=P[i][r]; if(x==j||x==k)continue; key[t++]=rankv[x]; }
            auto it=codes.find(key); if(it==codes.end()){ codes[key]=nxt; pfiber[pid][i]=nxt++; } else pfiber[pid][i]=it->second;
        }
    }
    auto connected5=[&](const int S[5], bool useAdj)->bool{
        bool g[5][5]={};
        for(int x=0;x<5;x++)for(int y=0;y<5;y++) if(x!=y){
            if(useAdj) g[x][y]=adj[S[x]][S[y]];
        }
        int seen=1, st[5], top=0; st[top++]=0; bool vis[5]={}; vis[0]=true;
        while(top){ int u=st[--top]; for(int v=0;v<5;v++) if(!vis[v]&&g[u][v]){vis[v]=true; seen++; st[top++]=v;} }
        return seen==5;
    };
    long long total=0, uncovered=0, bad=0;
    vector<array<int,5>> bads;
    int S[5];
    for(int a0=0;a0<116;a0++)
    for(int a1=a0+1;a1<117;a1++)
    for(int a2=a1+1;a2<118;a2++)
    for(int a3=a2+1;a3<119;a3++)
    for(int a4=a3+1;a4<120;a4++){
        S[0]=a0;S[1]=a1;S[2]=a2;S[3]=a3;S[4]=a4; ++total;
        bool cov=false;
        if(connected5(S,true)) cov=true;
        if(!cov){
            for(int j=0;j<5;j++){
                int codes[5]; bool ok=true;
                for(int x=0;x<5;x++) codes[x]=delcode[S[x]][j];
                sort(codes,codes+5); for(int x=1;x<5;x++) if(codes[x]==codes[x-1]) ok=false;
                if(ok){cov=true;break;}
            }
        }
        if(cov) continue;
        ++uncovered;
        // forced graph on 5 indices 0..4
        int fmask[5]={0,0,0,0,0};
        for(int j=0;j<5;j++)for(int k=j+1;k<5;k++){
            int pid=pairidx[j][k]; int cnt[20]={}; bool sing=false;
            for(int x=0;x<5;x++){ int f=pfiber[pid][S[x]]; if(++cnt[f]==1){} }
            for(int f=0;f<20;f++) if(cnt[f]==1){ sing=true; break;}
            if(sing){ fmask[j]|=1<<k; fmask[k]|=1<<j; }
        }
        // connectivity
        int seen=1, q[5], head=0,tail=0; q[tail++]=0; bool vis[5]={}; vis[0]=true;
        while(head<tail){int u=q[head++]; for(int v=0;v<5;v++) if((fmask[u]>>v&1)&&!vis[v]){vis[v]=true;seen++;q[tail++]=v;}}
        if(seen!=5){ ++bad; bads.push_back({a0,a1,a2,a3,a4}); }
    }
    cout<<"total "<<total<<" uncovered "<<uncovered<<" forced_disconnected "<<bad<<"\n";
    ofstream out(".ultramath/smycg3ub8/m5/bad1440.txt");
    for(auto &B:bads){
        for(int x=0;x<5;x++){ for(int r=0;r<5;r++) out<<P[B[x]][r]; out<<(x==4?"\n":" "); }
    }
    return 0;
}
