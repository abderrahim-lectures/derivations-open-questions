// Exact degree-3 multilinear image scan on M_2(F_q), q in {2,3,4,5},
// using orbit reps under S_3 x reversal x scaling and the pair-map method:
// image = union over (a,b) in A^2 of Im L_{a,b}, L_{a,b}(c)=f(a,b,c).
#include <bits/stdc++.h>
using namespace std;

int main(int argc,char**argv){
    int q = atoi(argv[1]);
    const char* repfile = argv[2];
    int addt[8][8], mult[8][8], inv[8], neg[8];
    if(q==4){
        static int mt[4][4]={{0,0,0,0},{0,1,2,3},{0,2,3,1},{0,3,1,2}};
        for(int a=0;a<4;a++)for(int b=0;b<4;b++){addt[a][b]=a^b;mult[a][b]=mt[a][b];}
        inv[0]=0; inv[1]=1; inv[2]=3; inv[3]=2;
        for(int a=0;a<4;a++) neg[a]=a;
    } else {
        for(int a=0;a<q;a++)for(int b=0;b<q;b++){addt[a][b]=(a+b)%q;mult[a][b]=(a*b)%q;}
        for(int a=1;a<q;a++){inv[a]=1; for(int e=1;e<q-1;e++) inv[a]=mult[inv[a]][a];}
        for(int a=0;a<q;a++) neg[a]=(q-a)%q;
    }
    auto sub=[&](int a,int b){return addt[a][neg[b]];};
    int d=2, B=4;
    int N=1; for(int i=0;i<B;i++) N*=q;
    auto decode=[&](int x,int digs[4]){for(int i=3;i>=0;i--){digs[i]=x%q;x/=q;}};
    auto encode=[&](int digs[4]){int x=0;for(int i=0;i<4;i++)x=x*q+digs[i];return x;};
    vector<uint16_t> addM(N*N), mulM(N*N);
    for(int x=0;x<N;x++)for(int y=0;y<N;y++){
        int a[4],b[4],c[4]; decode(x,a);decode(y,b);
        for(int i=0;i<4;i++)c[i]=addt[a[i]][b[i]];
        addM[x*N+y]=encode(c);
        int am[2][2]={{a[0],a[1]},{a[2],a[3]}};
        int bm[2][2]={{b[0],b[1]},{b[2],b[3]}};
        int cm[2][2]={{0,0},{0,0}};
        for(int i=0;i<2;i++)for(int j=0;j<2;j++){int s=0;for(int k=0;k<2;k++)s=addt[s][mult[am[i][k]][bm[k][j]]];cm[i][j]=s;}
        int cd[4]={cm[0][0],cm[0][1],cm[1][0],cm[1][1]};
        mulM[x*N+y]=encode(cd);
    }
    vector<vector<uint16_t>> scaleM(q, vector<uint16_t>(N));
    for(int c=0;c<q;c++)for(int x=0;x<N;x++){
        int a[4],b[4];decode(x,a);for(int i=0;i<4;i++)b[i]=mult[c][a[i]];scaleM[c][x]=encode(b);
    }
    int basis[4];
    for(int p=0;p<4;p++){basis[p]=1; for(int e=0;e<3-p;e++) basis[p]*=q;}
    long long npairs=1LL*N*N;
    size_t stride=6*B;
    vector<uint16_t> T((size_t)npairs*stride);
    for(int a=0;a<N;a++)for(int b=0;b<N;b++){
        long long pi=(long long)a*N+b; uint16_t* t=&T[(size_t)pi*stride];
        int ab=mulM[a*N+b], ba=mulM[b*N+a];
        for(int k=0;k<B;k++){
            int E=basis[k];
            t[0*B+k]=mulM[ab*N+E];
            t[1*B+k]=mulM[mulM[a*N+E]*N+b];
            t[2*B+k]=mulM[ba*N+E];
            t[3*B+k]=mulM[mulM[b*N+E]*N+a];
            t[4*B+k]=mulM[E*N+ab];
            t[5*B+k]=mulM[E*N+ba];
        }
    }
    fprintf(stderr,"q=%d N=%d pairs=%lld table built\n",q,N,npairs);
    ifstream fin(repfile);
    string line;
    long long aggFail=0; map<pair<int,int>,int> dist;
    map<int,int> classCounts;
    int repno=0;
    while(getline(fin,line)){
        if(line.empty()||line[0]=='#') continue;
        stringstream ss(line); int c[6], inW; for(int i=0;i<6;i++)ss>>c[i]; ss>>inW;
        repno++;
        vector<uint64_t> bits((N+63)/64,0);
        int found=0;
        for(long long pi=0; pi<npairs && found<N; pi++){
            const uint16_t* t=&T[(size_t)pi*stride];
            int mat[4][4];
            for(int k=0;k<B;k++){
                int val=0;
                for(int s=0;s<6;s++) if(c[s]){
                    int term=scaleM[c[s]][t[s*B+k]];
                    val=addM[val*N+term];
                }
                decode(val,mat[k]);
            }
            int rank=0;
            for(int col=0; col<4 && rank<B; col++){
                int pr=-1; for(int r=rank;r<B;r++) if(mat[r][col]){pr=r;break;}
                if(pr<0) continue;
                for(int j=0;j<4;j++) swap(mat[rank][j],mat[pr][j]);
                int pinv=inv[mat[rank][col]];
                for(int j=0;j<4;j++) mat[rank][j]=mult[pinv][mat[rank][j]];
                for(int r=0;r<B;r++) if(r!=rank && mat[r][col]){
                    int f=mat[r][col];
                    for(int j=0;j<4;j++) mat[r][j]=sub(mat[r][j],mult[f][mat[rank][j]]);
                }
                rank++;
            }
            int total=1; for(int r=0;r<rank;r++) total*=q;
            for(int idx=0; idx<total; idx++){
                int tmp=idx; int digs[4]={0,0,0,0};
                for(int r=0;r<rank;r++){
                    int f=tmp%q; tmp/=q;
                    if(f) for(int j=0;j<4;j++) digs[j]=addt[digs[j]][mult[f][mat[r][j]]];
                }
                int e=encode(digs);
                uint64_t b=1ULL<<(e&63);
                if(!(bits[e>>6]&b)){bits[e>>6]|=b;found++;}
            }
        }
        vector<int> el; el.reserve(found);
        for(int e=0;e<N;e++) if((bits[e>>6]>>(e&63))&1) el.push_back(e);
        bool ok=true; int bu=-1,bv=-1,bs=-1;
        for(size_t i=0;i<el.size()&&ok;i++)for(size_t j=0;j<el.size();j++){
            int s=addM[el[i]*N+el[j]];
            if(!((bits[s>>6]>>(s&63))&1)){ok=false;bu=el[i];bv=el[j];bs=s;break;}
        }
        if(!ok){aggFail++; printf("FAIL rep %d W=%d coeffs",repno,inW); for(int i=0;i<6;i++)printf(" %d",c[i]); printf(" size=%d u=%d v=%d sum=%d\n",found,bu,bv,bs);}
        dist[{found,ok?1:0}]++;
        int cls=4;
        if(found==1) cls=0;
        else if(found==q) cls=1;
        else if(found==N) cls=3;
        else if(found==q*q*q){
            bool all=true; for(int e:el){int dg[4];decode(e,dg); if(addt[dg[0]][dg[3]]!=0){all=false;break;}}
            cls= all?2:4;
        }
        classCounts[cls]++;
        if(!ok || repno<=2) printf("rep %d W=%d size=%d closed=%d class=%d\n",repno,inW,found,(int)ok,cls);
    }
    printf("M_2(F_%d) degree 3 orbit scan: reps=%d closure_failures=%lld\n",q,repno,aggFail);
    printf("image size distribution over reps: ");
    for(auto &kv:dist) printf("[size %d closed %d: %d] ",kv.first.first,kv.first.second,kv.second);
    printf("\nclass counts: zero=%d scalar=%d sl2=%d full=%d other=%d\n",classCounts[0],classCounts[1],classCounts[2],classCounts[3],classCounts[4]);
    return 0;
}
