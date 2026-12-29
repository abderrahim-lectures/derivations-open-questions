#include <bits/stdc++.h>
using namespace std;
int matmul(int a,int b){
    int c=0;
    for(int i=0;i<3;i++)for(int k=0;k<3;k++){
        if((a>>(i*3+k))&1){
            for(int j=0;j<3;j++){
                if((b>>(k*3+j))&1) c ^= (1<<(i*3+j));
            }
        }
    }
    return c;
}
int main(){
    int N=512;
    vector<int> mul(N*N);
    for(int a=0;a<N;a++)for(int b=0;b<N;b++) mul[a*N+b]=matmul(a,b);
    auto comm=[&](int a,int b){ return mul[a*N+b]^mul[b*N+a]; };
    vector<char> nil(N,0);
    for(int a=0;a<N;a++){
        int p=a; bool ok=false;
        for(int k=1;k<=3;k++){ if(k==1) p=a; else p=matmul(p,a); if(p==0){ok=true;break;} }
        // if a=0 also nil
        nil[a]=ok;
    }
    // basis bits T = 1<<e
    vector<pair<int,int>> sols;
    for(int A=0;A<N;A++) for(int B=0;B<N;B++){
        // nonzero
        if(A==0||B==0) continue;
        int C=comm(A,B);
        // scalar iff C==0 or C==identity bits 0,4,8 -> 1+16+256=273
        if(C==0||C==273) continue;
        // build image span of 9 basis T
        int bas[9]; int d=0;
        for(int e=0;e<9;e++){
            int T=1<<e;
            int x=comm(comm(T,B),A);
            int v=x;
            for(int k=0;k<d;k++){
                int hb=31-__builtin_clz(bas[k]);
                if((v>>hb)&1) v^=bas[k];
            }
            if(v){
                bas[d++]=v;
                // simple insertion; keep maybe not row-echelon ordered; ensure unique pivot
                // sort/reduce not necessary for span enumeration if we use linear basis below
            }
        }
        // rebuild proper GF2 basis with pivots
        int piv[9]={0}; d=0;
        for(int e=0;e<9;e++){
            int T=1<<e;
            int v=comm(comm(T,B),A);
            for(int hb=8;hb>=0;hb--) if((v>>hb)&1){
                if(piv[hb]) v^=piv[hb];
                else {piv[hb]=v; d++; break;}
            }
        }
        // enumerate span
        vector<int> vecs={0};
        for(int hb=8;hb>=0;hb--) if(piv[hb]){
            int sz=vecs.size();
            for(int i=0;i<sz;i++) vecs.push_back(vecs[i]^piv[hb]);
        }
        bool ok=true;
        for(int x:vecs) if(!nil[x]){ok=false;break;}
        if(ok) sols.push_back({A,B});
    }
    cout << "M_3(F_2): noncommuting nonzero pairs with image all nilpotent: " << sols.size() << "\n";
    ofstream fo("research/p2/m3f2_solutions.txt");
    for(auto [A,B]:sols) fo<<A<<" "<<B<<"\n";
    fo.close();
    // print first 20 pairs as matrices
    for(int idx=0;idx<min<int>(sols.size(),20);idx++){
        int A=sols[idx].first,B=sols[idx].second;
        cout<<"A:"; for(int i=0;i<9;i++) cout<<((A>>i)&1); cout<<" B:"; for(int i=0;i<9;i++) cout<<((B>>i)&1); cout<<"\n";
    }
    return 0;
}
