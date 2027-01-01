/* Exact zpd / zJpd decider for finite-dimensional F_p-algebras.
   Input (stdin): p n mode  followed by n*n*n integers c[i][j][k] (e_i e_j = sum_k c[i][j][k] e_k),
   mode 0 = associative product xy, mode 1 = Jordan product xy+yx.
   Output: "n p mode rank_im dim_ker dim_U ok" where ok=1 iff dim_U==dim_ker (zpd/zJpd holds).
   All arithmetic exact mod p. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int P, N, NN;
static int inv_mod(int a){ a%=P; if(a<0)a+=P; for(int x=1;x<P;x++) if((a*x)%P==1) return x; return 0; }

static int rank_rows(int *rows, int nr, int nc){
    /* rows: nr x nc row-major, modified */
    int r=0;
    for(int c=0;c<nc && r<nr;c++){
        int piv=-1;
        for(int i=r;i<nr;i++) if(rows[i*nc+c]%P){ piv=i; break; }
        if(piv<0) continue;
        if(piv!=r){ for(int j=0;j<nc;j++){ int t=rows[r*nc+j]; rows[r*nc+j]=rows[piv*nc+j]; rows[piv*nc+j]=t; } }
        int iv=inv_mod(rows[r*nc+c]);
        for(int j=0;j<nc;j++) rows[r*nc+j]=(rows[r*nc+j]*iv)%P;
        for(int i=0;i<nr;i++){
            if(i!=r && rows[i*nc+c]%P){
                int f=rows[i*nc+c]%P;
                for(int j=0;j<nc;j++){
                    int v=rows[i*nc+j]-f*rows[r*nc+j];
                    v%=P; if(v<0) v+=P;
                    rows[i*nc+j]=v;
                }
            }
        }
        r++;
    }
    return r;
}

int main(){
    if(scanf("%d %d %d",&P,&N,&NN)!=3) return 1; /* NN unused marker? actually mode */
    int mode=NN;
    NN=N*N;
    int *c = malloc(sizeof(int)*N*N*N);
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) for(int k=0;k<N;k++){
        if(scanf("%d",&c[(i*N+j)*N+k])!=1) return 2;
        c[(i*N+j)*N+k]%=P; if(c[(i*N+j)*N+k]<0) c[(i*N+j)*N+k]+=P;
    }
    /* cols[(i*N+j)*N+k] = product of e_i,e_j coordinate k */
    int *cols = malloc(sizeof(int)*NN*N);
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) for(int k=0;k<N;k++){
        int v=c[(i*N+j)*N+k];
        if(mode==1) v=(v+c[(j*N+i)*N+k])%P;
        cols[(i*N+j)*N+k]=v;
    }
    /* rank image: N x NN rows */
    int *rowsim = malloc(sizeof(int)*N*NN);
    for(int k=0;k<N;k++) for(int e=0;e<NN;e++) rowsim[k*NN+e]=cols[e*N+k];
    int rank_im = rank_rows(rowsim,N,NN);
    int dim_ker = NN - rank_im;
    /* U basis stored as array of NN vectors, pivot index increasing */
    int cap=NN+1;
    int *Ubasis = calloc(cap*NN,sizeof(int));
    int *Upiv = malloc(sizeof(int)*cap);
    int nu=0;
    int *x = malloc(sizeof(int)*N);
    int *M = malloc(sizeof(int)*N*N);
    int *y = malloc(sizeof(int)*N);
    int *vec = malloc(sizeof(int)*NN);
    long long total=1; for(int i=0;i<N;i++) total*=P;
    for(long long code=1; code<total; code++){ /* skip x=0; code base P */
        long long t=code; int nz=0;
        for(int i=0;i<N;i++){ x[i]=t%P; t/=P; if(x[i]) nz=1; }
        if(!nz) continue;
        /* M[k][j] = sum_i x_i cols[i*N+j][k] */
        memset(M,0,sizeof(int)*N*N);
        for(int i=0;i<N;i++) if(x[i]) for(int j=0;j<N;j++){
            int base=(i*N+j)*N;
            for(int k=0;k<N;k++) if(cols[base+k]) M[k*N+j]=(M[k*N+j]+x[i]*cols[base+k])%P;
        }
        /* RREF M, get pivots */
        int *R = malloc(sizeof(int)*N*N); memcpy(R,M,sizeof(int)*N*N);
        int r=0; int *pivcol = malloc(sizeof(int)*N);
        for(int col=0;col<N && r<N;col++){
            int piv=-1; for(int i=r;i<N;i++) if(R[i*N+col]%P){piv=i;break;}
            if(piv<0) continue;
            if(piv!=r){ for(int j=0;j<N;j++){int tt=R[r*N+j];R[r*N+j]=R[piv*N+j];R[piv*N+j]=tt;} }
            int iv=inv_mod(R[r*N+col]);
            for(int j=0;j<N;j++) R[r*N+j]=(R[r*N+j]*iv)%P;
            for(int i=0;i<N;i++) if(i!=r && R[i*N+col]%P){
                int f=R[i*N+col]%P;
                for(int j=0;j<N;j++){ int v=R[i*N+j]-f*R[r*N+j]; v%=P; if(v<0)v+=P; R[i*N+j]=v; }
            }
            pivcol[r]=col; r++;
        }
        int *ispiv=calloc(N,sizeof(int)); for(int q=0;q<r;q++) ispiv[pivcol[q]]=1;
        for(int f=0; f<N; f++) if(!ispiv[f]){
            /* kernel vector y: y[f]=1, y[pivcol[q]] = -R[q][f] */
            for(int i=0;i<N;i++) y[i]=0;
            y[f]=1;
            for(int q=0;q<r;q++){ int v=(-R[q*N+f])%P; if(v<0)v+=P; y[pivcol[q]]=v; }
            /* vec = x tensor y */
            for(int i=0;i<N;i++) for(int j=0;j<N;j++) vec[i*N+j]=(x[i]*y[j])%P;
            /* add to Ubasis */
            for(int e=0;e<NN;e++){
                if(!vec[e]) continue;
                int found=-1;
                for(int q=0;q<nu;q++) if(Upiv[q]==e){found=q;break;}
                if(found>=0){
                    int fcoef=vec[e];
                    for(int z=0;z<NN;z++){ int v=vec[z]-fcoef*Ubasis[found*NN+z]; v%=P; if(v<0)v+=P; vec[z]=v; }
                } else {
                    int iv=inv_mod(vec[e]);
                    for(int z=0;z<NN;z++) vec[z]=(vec[z]*iv)%P;
                    if(nu>=cap){ cap*=2; Ubasis=realloc(Ubasis,sizeof(int)*cap*NN); Upiv=realloc(Upiv,sizeof(int)*cap); }
                    for(int z=0;z<NN;z++) Ubasis[nu*NN+z]=vec[z];
                    Upiv[nu]=e; nu++;
                    break;
                }
            }
            /* after eliminating all coordinates, if zero fine; loop ends */
        }
        free(R); free(pivcol); free(ispiv);
    }
    int dim_U=nu;
    printf("%d %d %d %d %d %d %d\n",N,P,mode,rank_im,dim_ker,dim_U,(dim_U==dim_ker)?1:0);
    return 0;
}
