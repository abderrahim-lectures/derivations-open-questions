// Exact grid zpd decider for standard parabolics of sl_n(F_p) and gl_n(F_p).
// Usage: ./parabolic_zpd sl|gl p n1 n2 ... nk
// Exact modular arithmetic only. Deterministic enumeration of the full sample grid
// S^N, where S = F_p if p <= N and S = {0,...,N} otherwise (grid theorem of BD-34).
#include <bits/stdc++.h>
using namespace std;

struct Fp {
    int p;
    Fp(int p=0):p(p){}
    int add(int a,int b) const { int s=a+b; if(s>=p) s-=p; return s; }
    int sub(int a,int b) const { int s=a-b; if(s<0) s+=p; return s; }
    int mul(long long a,long long b) const { return int((a*b)%p); }
    int neg(int a) const { return a? p-a:0; }
    int powmod(int a,int e) const { long long r=1,b=a; while(e){ if(e&1) r=r*b%p; b=b*b%p; e>>=1;} return int(r); }
    int inv(int a) const { return a==0?0:powmod(a,p-2); }
};

int rref(const Fp& F, vector<vector<int>>& A, int ncols, vector<int>* pivots=nullptr) {
    int m=A.size(); int r=0;
    if(pivots) pivots->clear();
    for(int c=0;c<ncols && r<m;c++){
        int piv=-1;
        for(int i=r;i<m;i++) if(A[i][c]!=0){piv=i;break;}
        if(piv<0) continue;
        swap(A[r],A[piv]);
        int inv=F.inv(A[r][c]);
        if(inv!=1) for(int j=0;j<ncols;j++) A[r][j]=F.mul(A[r][j],inv);
        for(int i=0;i<m;i++) if(i!=r && A[i][c]!=0){
            int f=A[i][c];
            for(int j=0;j<ncols;j++) A[i][j]=F.sub(A[i][j],F.mul(f,A[r][j]));
        }
        if(pivots) pivots->push_back(c);
        r++;
    }
    return r;
}

vector<vector<int>> nullspace(const Fp& F, vector<vector<int>> A, int n) {
    vector<int> piv;
    rref(F,A,n,&piv);
    vector<char> ispiv(n,0); for(int c:piv) ispiv[c]=1;
    vector<vector<int>> basis;
    for(int f=0;f<n;f++) if(!ispiv[f]){
        vector<int> v(n,0); v[f]=1;
        for(int ri=0;ri<(int)piv.size();ri++){ int c=piv[ri]; v[c]=F.neg(A[ri][f]); }
        basis.push_back(v);
    }
    return basis;
}

int main(int argc,char**argv){
    if(argc<4){ cerr<<"usage: sl|gl p n1 n2 ...\n"; return 1; }
    string mode=argv[1];
    bool gl = (mode=="gl");
    if(mode!="sl" && !gl){ cerr<<"mode must be sl or gl\n"; return 1; }
    int p=atoi(argv[2]); Fp F(p);
    vector<int> comp; for(int i=3;i<argc;i++) comp.push_back(atoi(argv[i]));
    int n=0; for(int x:comp) n+=x;
    vector<int> blk(n); int idx=0;
    for(int b=0;b<(int)comp.size();b++) for(int t=0;t<comp[b];t++) blk[idx++]=b;
    vector<vector<int>> basis; // flat n*n matrices
    for(int i=0;i<n;i++) for(int j=0;j<n;j++)
        if(i!=j && blk[i]<=blk[j]){
            vector<int> M(n*n,0); M[i*n+j]=1; basis.push_back(M);
        }
    if(gl){
        for(int i=0;i<n;i++){ vector<int> M(n*n,0); M[i*n+i]=1; basis.push_back(M); }
    } else {
        for(int i=0;i<n-1;i++){
            vector<int> M(n*n,0); M[i*n+i]=1; M[(n-1)*n+(n-1)]=F.neg(1); basis.push_back(M);
        }
    }
    int N=basis.size();
    vector<vector<int>> Bmat(n*n, vector<int>(N));
    for(int k=0;k<N;k++) for(int r=0;r<n*n;r++) Bmat[r][k]=basis[k][r];
    auto solve=[&](const vector<int>& v)->vector<int>{
        vector<vector<int>> A(n*n, vector<int>(N+1));
        for(int r=0;r<n*n;r++){ for(int k=0;k<N;k++) A[r][k]=Bmat[r][k]; A[r][N]=v[r]; }
        vector<int> piv; rref(F,A,N+1,&piv);
        for(int c:piv) if(c==N){ cerr<<"not in span\n"; exit(2); }
        vector<int> c(N,0);
        for(int ri=0;ri<(int)piv.size();ri++) if(piv[ri]<N) c[piv[ri]]=A[ri][N];
        return c;
    };
    auto matmul=[&](const vector<int>& A,const vector<int>& B){
        vector<int> C(n*n,0);
        for(int i=0;i<n;i++) for(int k=0;k<n;k++) if(A[i*n+k])
            for(int j=0;j<n;j++) if(B[k*n+j]) C[i*n+j]=F.add(C[i*n+j],F.mul(A[i*n+k],B[k*n+j]));
        return C;
    };
    vector<vector<vector<int>>> br(N, vector<vector<int>>(N, vector<int>(N,0)));
    for(int a=0;a<N;a++) for(int b=0;b<N;b++){
        vector<int> P=matmul(basis[a],basis[b]), Q=matmul(basis[b],basis[a]);
        vector<int> C(n*n); for(int r=0;r<n*n;r++) C[r]=F.sub(P[r],Q[r]);
        bool nz=false; for(int x:C) if(x){nz=true;break;}
        if(nz) br[a][b]=solve(C);
    }
    int m=N*(N-1)/2;
    vector<pair<int,int>> wedges;
    for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) wedges.push_back({i,j});
    vector<vector<int>> Bmap(N, vector<int>(m));
    for(int w=0;w<m;w++){ int i=wedges[w].first,j=wedges[w].second; for(int k=0;k<N;k++) Bmap[k][w]=br[i][j][k]; }
    int rankB = rref(F,Bmap,m);
    int dimM = m - rankB;
    vector<vector<int>> Mp = nullspace(F,Bmap,m);
    vector<vector<int>> Krows; vector<int> Kpiv;
    auto add_to_span=[&](vector<int> v)->bool{
        for(int r=0;r<(int)Krows.size();r++){
            int c=Kpiv[r];
            if(v[c]){ int f=v[c]; for(int j=0;j<m;j++) v[j]=F.sub(v[j],F.mul(f,Krows[r][j])); }
        }
        int pivc=-1; for(int j=0;j<m;j++) if(v[j]) {pivc=j;break;}
        if(pivc<0) return false;
        int inv=F.inv(v[pivc]);
        for(int j=0;j<m;j++) v[j]=F.mul(v[j],inv);
        Krows.push_back(v); Kpiv.push_back(pivc);
        return true;
    };
    vector<int> S; if(p<=N){ for(int a=0;a<p;a++) S.push_back(a);} else { for(int a=0;a<=N;a++) S.push_back(a);}
    long long samples=1; for(int i=0;i<N;i++) samples*=S.size();
    vector<int> x(N,0), digit(N,0);
    bool done=(dimM==0);
    for(long long it=0;it<samples && !done;it++){
        for(int i=0;i<N;i++) x[i]=S[digit[i]];
        vector<vector<int>> A(N, vector<int>(N,0));
        for(int i=0;i<N;i++) if(x[i]) for(int j=0;j<N;j++){
            const auto& c=br[i][j];
            for(int k=0;k<N;k++) if(c[k]) A[k][j]=F.add(A[k][j],F.mul(x[i],c[k]));
        }
        auto ker=nullspace(F,A,N);
        for(auto& y:ker){
            vector<int> w(m,0);
            for(int ww=0;ww<m;ww++){
                int i=wedges[ww].first,j=wedges[ww].second;
                w[ww]=F.sub(F.mul(x[i],y[j]),F.mul(x[j],y[i]));
            }
            bool nz=false; for(int z:w) if(z){nz=true;break;}
            if(nz) add_to_span(w);
            if((int)Krows.size()==dimM){ done=true; break; }
        }
        for(int i=0;i<N;i++){ digit[i]++; if(digit[i]<(int)S.size()) break; digit[i]=0; }
    }
    cout<<mode<<" p="<<p<<" comp=";
    for(int i=0;i<(int)comp.size();i++){ if(i) cout<<","; cout<<comp[i]; }
    cout<<" N="<<N<<" dimL'="<<rankB<<" dimM'="<<dimM<<" dimSpanK="<<Krows.size()<<" zpd="<<(done?"YES":"NO")<<"\n";
    if(!done){
        vector<vector<int>> Kmat=Krows;
        auto ann=nullspace(F,Kmat,m);
        for(auto& c:ann){
            for(auto& v:Mp){
                int val=0; for(int j=0;j<m;j++) val=F.add(val,F.mul(c[j],v[j]));
                if(val){
                    cout<<"WITNESS phi on basis wedges:\n";
                    for(int w=0;w<m;w++) if(c[w]) cout<<"  phi(e"<<wedges[w].first<<",e"<<wedges[w].second<<")="<<c[w]<<"\n";
                    cout<<"OMEGA in M':\n";
                    for(int j=0;j<m;j++) if(v[j]) cout<<"  "<<v[j]<<" * e"<<wedges[j].first<<"^e"<<wedges[j].second<<"\n";
                    cout<<"value="<<val<<"\n";
                    return 0;
                }
            }
        }
        cerr<<"no witness found?!\n"; return 3;
    }
    return 0;
}
