// Exact scan of all multilinear degree-3 polynomials on M_2(F_3).
// Matrix encoded as 4 base-3 digits: x = a00 + 3*a01 + 9*a10 + 27*a11.
// Permutation word order: all 6 permutations of (0,1,2).
// For each nonzero coefficient vector c in F_3^6, compute image bitset (81 bits)
// over all 81^3 = 531441 tuples, and test additive closure.
#include <bits/stdc++.h>
using namespace std;
static int add4[81][81], mul81[81][81];
static inline int enc(int a00,int a01,int a10,int a11){return a00+3*a01+9*a10+27*a11;}
static inline void dec(int x,int t[4]){for(int i=0;i<4;i++){t[i]=x%3;x/=3;}}
int main(){
    // add table on F_3^4
    for(int x=0;x<81;x++)for(int y=0;y<81;y++){
        int a[4],b[4],c[4];dec(x,a);dec(y,b);
        for(int i=0;i<4;i++)c[i]=(a[i]+b[i])%3;
        add4[x][y]=enc(c[0],c[1],c[2],c[3]);
    }
    // matrix mult table
    for(int A=0;A<81;A++)for(int B=0;B<81;B++){
        int a[4],b[4];dec(A,a);dec(B,b);
        int am[2][2]={{a[0],a[1]},{a[2],a[3]}};
        int bm[2][2]={{b[0],b[1]},{b[2],b[3]}};
        int cm[2][2]={{0,0},{0,0}};
        for(int i=0;i<2;i++)for(int j=0;j<2;j++){
            int s=0; for(int k=0;k<2;k++) s=(s+am[i][k]*bm[k][j])%3;
            cm[i][j]=s;
        }
        mul81[A][B]=enc(cm[0][0],cm[0][1],cm[1][0],cm[1][1]);
    }
    // scalar mult table
    int sm[81][3];
    for(int x=0;x<81;x++){int a[4];dec(x,a);for(int c=0;c<3;c++){int b[4];for(int i=0;i<4;i++)b[i]=a[i]*c%3;sm[x][c]=enc(b[0],b[1],b[2],b[3]);}}
    // permutations of (0,1,2)
    vector<array<int,3>> perms;
    array<int,3> p={0,1,2};
    do{perms.push_back(p);}while(next_permutation(p.begin(),p.end()));
    // store 6 monomial values for every tuple
    const int T=81*81*81;
    vector<array<unsigned char,6>> vals(T);
    int idx=0;
    for(int a=0;a<81;a++)for(int b=0;b<81;b++)for(int c=0;c<81;c++){
        int arr[3]={a,b,c};
        for(int k=0;k<6;k++){
            int w0=perms[k][0],w1=perms[k][1],w2=perms[k][2];
            int t=mul81[mul81[arr[w0]][arr[w1]]][arr[w2]];
            vals[idx][k]=(unsigned char)t;
        }
        idx++;
    }
    fprintf(stderr,"tuple table built (%d)\n",T);
    // loop over nonzero coefficient vectors
    int total_fail=0;
    map<int,int> sizeDist;
    vector<string> fails;
    int poly=0;
    for(int c0=0;c0<3;c0++)for(int c1=0;c1<3;c1++)for(int c2=0;c2<3;c2++)
    for(int c3=0;c3<3;c3++)for(int c4=0;c4<3;c4++)for(int c5=0;c5<3;c5++){
        int cc[6]={c0,c1,c2,c3,c4,c5};
        bool nz=false; for(int k=0;k<6;k++) if(cc[k]) nz=true;
        if(!nz) continue;
        poly++;
        unsigned __int128 im=0; // 81 bits
        // precompute scalar mult pointers
        for(int t=0;t<T;t++){
            const auto &v=vals[t];
            int acc=0; bool first=true;
            for(int k=0;k<6;k++) if(cc[k]){
                int term=sm[v[k]][cc[k]];
                if(first){acc=term;first=false;} else acc=add4[acc][term];
                if(acc==0 && k==5){} // no-op
            }
            im |= ((unsigned __int128)1)<<acc;
        }
        // decode image
        int sz=0; vector<int> el;
        for(int x=0;x<81;x++) if((im>>x)&1){sz++; el.push_back(x);}
        sizeDist[sz]++;
        bool ok=true; int bu=-1,bv=-1,bs=-1;
        for(int i=0;i<(int)el.size() && ok;i++)for(int j=0;j<(int)el.size();j++){
            int s=add4[el[i]][el[j]];
            if(!((im>>s)&1)){ok=false;bu=el[i];bv=el[j];bs=s;break;}
        }
        if(!ok){total_fail++; if(fails.size()<50){char buf[256];snprintf(buf,sizeof buf,"c=(%d,%d,%d,%d,%d,%d) size=%d u=%d v=%d sum=%d",c0,c1,c2,c3,c4,c5,sz,bu,bv,bs);fails.push_back(buf);} }
    }
    printf("M_2(F_3) degree 3: nonzero polynomials %d\n",poly);
    printf("closure failures: %d\n",total_fail);
    for(auto &s:fails) printf("FAIL %s\n",s.c_str());
    printf("image size distribution:\n");
    for(auto &kv:sizeDist) printf("  size %d : %d polys\n",kv.first,kv.second);
    return 0;
}
