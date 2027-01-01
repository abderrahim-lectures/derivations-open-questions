#include <bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
    int K = argc>1?atoi(argv[1]):7;
    vector<array<int,5>> P; array<int,5> a={0,1,2,3,4};
    do{P.push_back(a);}while(next_permutation(a.begin(),a.end()));
    // j-neighbors: indices t with del_j(t)=del_j(i)
    vector<vector<int>> nb[120][5];
    int delc[120][5];
    for(int i=0;i<120;i++)for(int j=0;j<5;j++){ int code=0; for(int r=0;r<5;r++){int x=P[i][r]; if(x==j)continue; code=code*5+x;} delc[i][j]=code; }
    static vector<int> partners[120][5];
    for(int j=0;j<5;j++)for(int i=0;i<120;i++)for(int t=0;t<120;t++) if(t!=i && delc[t][j]==delc[i][j]) partners[i][j].push_back(t);
    // verify counts 4
    for(int i=0;i<120;i++)for(int j=0;j<5;j++) if(partners[i][j].size()!=4){cerr<<"bad count\n";return 2;}
    // find identity index
    int id=0; // 01234 is first
    vector<int> S; vector<char> inS(120,false);
    long long nodes=0; bool found=false; vector<int> sol;
    function<void(int)> dfs = [&](int depth){
        nodes++;
        // find first unsatisfied (i,j)
        int bi=-1,bj=-1;
        for(int i: S) for(int j=0;j<5;j++){
            bool ok=false; for(int t: partners[i][j]) if(inS[t]){ok=true;break;}
            if(!ok){ bi=i; bj=j; break; }
        }
        if(bi==-1){ found=true; sol=S; return; }
        if(depth==K) return;
        // branch over partners of bi for bj
        int cand[4]; int nc=0;
        for(int t: partners[bi][bj]) if(!inS[t]) cand[nc++]=t;
        // symmetry: if bi==id maybe no; just sort? no
        for(int x=0;x<nc;x++){
            int t=cand[x]; inS[t]=true; S.push_back(t);
            dfs(depth+1);
            S.pop_back(); inS[t]=false;
            if(found) return;
        }
    };
    // WLOG id in S
    inS[id]=true; S.push_back(id);
    dfs(1);
    cout<<"K="<<K<<" found="<<found<<" nodes="<<nodes;
    if(found){ cout<<" sol="; for(int i:sol){ for(int r=0;r<5;r++) cout<<P[i][r]; cout<<","; } }
    cout<<"\n";
    return 0;
}
