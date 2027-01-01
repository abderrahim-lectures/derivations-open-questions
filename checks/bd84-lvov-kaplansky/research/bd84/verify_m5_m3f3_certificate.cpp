// Independent C++ exact verifier of the attacker-supplied certificate for
// M_3(F_3) degree 3 (results/bd84-m5-m3f3-certificate.json flattened).
// Does not use m5's Python code or pair-orbit reduction.
#include <bits/stdc++.h>
using namespace std;
static const int Q=3, N=19683;
static int digs[N][9];
static inline int enc(const int* d){int x=0;for(int k=8;k>=0;k--)x=x*Q+d[k];return x;}
// matrix encoding: digits at 3*i+j
static inline void matmul(const int A[9], const int B[9], int C[9]){
    for(int i=0;i<3;i++)for(int j=0;j<3;j++){
        int s=0; for(int k=0;k<3;k++) s+=A[3*i+k]*B[3*k+j]; C[3*i+j]=s%Q;
    }
}
struct Mat { int d[9]; };
static inline Mat mul(const Mat& A,const Mat& B){ Mat C; matmul(A.d,B.d,C.d); return C; }
static inline Mat from_int(int x){ Mat A; for(int k=0;k<9;k++) A.d[k]=digs[x][k]; return A; }
static inline int to_int(const Mat& A){ return enc(A.d); }
static inline void add_scaled(int* acc,const int* v,int coeff){
    if(!coeff) return; for(int k=0;k<9;k++){ acc[k]+=coeff*v[k]; acc[k]%=Q; }
}
int main(int argc,char**argv){
    for(int x=0;x<N;x++){int t=x;for(int k=0;k<9;k++){digs[x][k]=t%Q;t/=Q;}}
    ifstream fin(argv[1]);
    int norb; fin>>norb;
    const int WORDS=308;
    vector<uint64_t> full(WORDS,~0ULL), tz(WORDS,0);
    for(int w=0;w<WORDS;w++) full[w]=~0ULL;
    if(N%64) full[WORDS-1]=(1ULL<<(N%64))-1;
    for(int x=0;x<N;x++){
        int tr=(digs[x][0]+digs[x][4]+digs[x][8])%Q;
        if(tr==0) tz[x>>6]|=1ULL<<(x&63);
    }
    long long fails=0; int totalpairs=0;
    for(int oi=0;oi<norb;oi++){
        int c[6], is_tz, npairs; fin>>c[0]>>c[1]>>c[2]>>c[3]>>c[4]>>c[5]>>is_tz>>npairs;
        vector<uint64_t> uni(WORDS,0);
        int target = is_tz?6561:N;
        int count=0;
        for(int pp=0;pp<npairs;pp++){
            int a_int,b_int; fin>>a_int>>b_int;
            totalpairs++;
            if(count==target) continue;
            Mat a=from_int(a_int), b=from_int(b_int);
            Mat P=mul(a,b), Qm=mul(b,a);
            // columns: image of basis C=E_k, k=0..8
            int cols[9][9]; // cols[k] as digits
            for(int k=0;k<9;k++){
                Mat C; for(int j=0;j<9;j++) C.d[j]=0; C.d[k]=1;
                Mat w[6];
                w[0]=mul(P,C);
                w[1]=mul(mul(a,C),b);
                w[2]=mul(Qm,C);
                w[3]=mul(mul(b,C),a);
                w[4]=mul(C,P);
                w[5]=mul(C,Qm);
                int v[9]={0,0,0,0,0,0,0,0,0};
                for(int q=0;q<6;q++) add_scaled(v,w[q].d,c[q]);
                for(int j=0;j<9;j++) cols[k][j]=v[j];
            }
            // Gaussian elimination over F_3 on col vectors (row-space span)
            int basis[9][9]; int rank=0;
            for(int k=0;k<9;k++){
                int v[9]; for(int j=0;j<9;j++) v[j]=cols[k][j];
                for(int r=0;r<rank;r++){
                    // basis[r] pivot col pivotcol[r], normalize
                }
                // insert with pivot search
                // maintain basis rows with pivots increasing
                int pc=-1;
                // reduce by existing basis
                // We'll store basis[r] has pivot at piv[r]
                // need piv array
            }
            // redo clean with piv[]
            int piv[9]; rank=0;
            for(int k=0;k<9;k++){
                int v[9]; for(int j=0;j<9;j++) v[j]=cols[k][j];
                for(int r=0;r<rank;r++){
                    int f=v[piv[r]];
                    if(f) for(int j=0;j<9;j++) v[j]=(v[j]-f*basis[r][j])%Q;
                }
                for(int j=0;j<9;j++) if(v[j]<0) v[j]+=Q; // not needed if normalized below
                int p=-1; for(int j=0;j<9;j++) if(v[j]%Q){p=j;break;}
                if(p<0) continue;
                int pv=v[p]%Q; int inv=(pv==1)?1:2;
                for(int j=0;j<9;j++){ v[j]=((v[j]%Q)*inv)%Q; if(v[j]<0)v[j]+=Q; }
                // ensure pivot order: just insert then sort? We'll insert in found order; reduction works if basis rows independent and reduced against previous; pivot columns may not be ordered but okay if we reduce new v by all existing basis using their pivots.
                for(int j=0;j<9;j++) basis[rank][j]=v[j];
                piv[rank]=p; rank++;
            }
            // enumerate all combinations of basis rows (rank<=9) via recursive/iterative
            // total = 3^rank
            int total=1; for(int r=0;r<rank;r++) total*=3;
            for(int idx=0;idx<total;idx++){
                int tmp=idx; int v[9]={0,0,0,0,0,0,0,0,0};
                for(int r=0;r<rank;r++){
                    int f=tmp%3; tmp/=3;
                    if(f) for(int j=0;j<9;j++){ v[j]=(v[j]+f*basis[r][j])%3; }
                }
                int e=enc(v);
                uint64_t bit=1ULL<<(e&63);
                if(!(uni[e>>6]&bit)){ uni[e>>6]|=bit; count++; }
            }
        }
        bool ok=(count==target);
        if(ok){
            const vector<uint64_t>& tgt = is_tz? tz: full;
            for(int w=0;w<WORDS;w++) if(uni[w]!=tgt[w]){ ok=false; break; }
        }
        if(!ok){ fails++; printf("FAIL orbit %d form %d %d %d %d %d %d tz=%d count=%d target=%d\n",oi,c[0],c[1],c[2],c[3],c[4],c[5],is_tz,count,target); }
    }
    printf("C++ independent M_3(F_3) certificate check: orbits=%d pairs=%d failures=%lld\n",norb,totalpairs,fails);
    printf(fails==0?"BD84_CPP_M5_CERT_OK\n":"BD84_CPP_M5_CERT_FAIL\n");
    return fails==0?0:1;
}
