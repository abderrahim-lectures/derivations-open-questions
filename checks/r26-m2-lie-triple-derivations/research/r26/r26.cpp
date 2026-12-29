#include <bits/stdc++.h>
using namespace std;

struct Algebra {
    int n, p;
    // mul[a][b][c]: e_a * e_b = sum_c mul[a][b][c] e_c
    vector<int> mul;
    int &M(int a,int b,int c){ return mul[(a*n+b)*n+c]; }
    int M(int a,int b,int c) const { return mul[(a*n+b)*n+c]; }
    Algebra(int n_, int p_): n(n_), p(p_), mul(n_*n_*n_,0) {}
};

int modnorm(long long x, int p){ x%=p; if(x<0)x+=p; return (int)x; }

struct LinearSystem {
    int nvars, p;
    vector<vector<unsigned char>> piv;
    vector<int> inv;
    int rank=0;
    LinearSystem(int nv, int p_): nvars(nv), p(p_), piv(nv), inv(p_) {
        for(int i=1;i<p;i++) for(int j=1;j<p;j++) if((i*j)%p==1) inv[i]=j;
    }
    // insert dense row, returns true if independent
    bool insert(vector<unsigned char> row){
        int c=0;
        while(c<nvars){
            while(c<nvars && row[c]==0) c++;
            if(c==nvars) return false;
            if(piv[c].empty()){
                int iv=inv[row[c]];
                for(int t=c;t<nvars;t++) row[t]=(unsigned char)((row[t]*iv)%p);
                piv[c]=move(row);
                rank++;
                return true;
            } else {
                int fac=row[c];
                if(fac){
                    const auto &pr=piv[c];
                    for(int t=c;t<nvars;t++){
                        int v = (int)row[t] - fac*(int)pr[t];
                        v %= p; if(v<0) v+=p;
                        row[t]=(unsigned char)v;
                    }
                }
            }
        }
        return false;
    }
    // returns basis of nullspace (vectors length nvars) by back substitution on echelon pivots
    vector<vector<int>> nullspace(){
        // free columns
        vector<int> freeCols;
        for(int c=0;c<nvars;c++) if(piv[c].empty()) freeCols.push_back(c);
        vector<vector<int>> basis;
        for(int fc: freeCols){
            vector<int> x(nvars,0);
            x[fc]=1;
            // back substitution from nvars-1 down to 0
            for(int c=nvars-1;c>=0;c--){
                if(!piv[c].empty()){
                    long long s=0;
                    for(int t=c+1;t<nvars;t++) s += (long long)piv[c][t]*x[t];
                    s%=p;
                    // pivot coeff normalized to 1: x[c] + sum = 0
                    x[c]=modnorm(-s,p);
                }
            }
            basis.push_back(x);
        }
        return basis;
    }
};

// rank of span of a list of vectors (vectors length nvars, entries mod p)
int span_rank(vector<vector<int>> vecs, int nvars, int p){
    LinearSystem ls(nvars,p);
    for(auto &v: vecs){
        vector<unsigned char> row(nvars);
        for(int i=0;i<nvars;i++) row[i]=(unsigned char)modnorm(v[i],p);
        ls.insert(move(row));
    }
    return ls.rank;
}

void print_vec(string name, const vector<int>& v){
    cout<<name<<": [";
    for(size_t i=0;i<v.size();i++){ if(i) cout<<","; cout<<v[i]; }
    cout<<"]\n";
}

struct Results {
    int dimL, dimDer, dimZ, dimW, dimCent, dimS, dimSdirect;
    vector<vector<int>> Lbasis, Derbasis, Centbasis;
    bool nonstandard=false;
    vector<int> witness;
};

// compute comm/nested structure tensors
struct Tensors {
    int n,p;
    vector<int> comm; // [i][j][c]
    vector<int> nested; // [i][j][k][c]
    Tensors(const Algebra& A): n(A.n), p(A.p), comm(n*n*n,0), nested(n*n*n*n,0){
        for(int i=0;i<n;i++) for(int j=0;j<n;j++) for(int c=0;c<n;c++){
            int v = A.M(i,j,c) - A.M(j,i,c);
            v%=p; if(v<0)v+=p;
            comm[(i*n+j)*n+c]=v;
        }
        for(int i=0;i<n;i++) for(int j=0;j<n;j++) for(int k=0;k<n;k++) for(int c=0;c<n;c++){
            long long s=0;
            // [[e_i,e_j],e_k] = sum_d comm[i][j][d] [e_d,e_k]
            for(int d=0;d<n;d++){
                int c1=comm[(i*n+j)*n+d];
                if(!c1) continue;
                int c2=comm[(d*n+k)*n+c];
                s += (long long)c1*c2;
            }
            nested[(((i*n+j)*n+k)*n+c)] = modnorm(s,p);
        }
    }
    int C(int i,int j,int c) const { return comm[(i*n+j)*n+c]; }
    int N(int i,int j,int k,int c) const { return nested[(((i*n+j)*n+k)*n+c)]; }
};

// Solve LTD equations: returns LinearSystem after inserting all basis triple equations
vector<vector<int>> ltdNullspace(const Algebra& A, const Tensors& T){
    int n=A.n, p=A.p;
    LinearSystem ls(n*n,p);
    vector<unsigned char> row(n*n);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) for(int k=0;k<n;k++){
        for(int out=0;out<n;out++){
            fill(row.begin(), row.end(), 0);
            // LHS: delta([[e_i,e_j],e_k]) coefficient: sum_a N(i,j,k,a) delta_{a,out}
            for(int a=0;a<n;a++){
                int c=T.N(i,j,k,a);
                if(c) row[a*n+out]=(unsigned char)((row[a*n+out]+c)%p);
            }
            auto sub=[&](int idx,int val){
                int v=(int)row[idx]-val;
                v%=p; if(v<0)v+=p;
                row[idx]=(unsigned char)v;
            };
            for(int b=0;b<n;b++){
                int c1=T.N(b,j,k,out); if(c1) sub(i*n+b,c1);
                int c2=T.N(i,b,k,out); if(c2) sub(j*n+b,c2);
                int c3=T.N(i,j,b,out); if(c3) sub(k*n+b,c3);
            }
            ls.insert(row);
        }
    }
    return ls.nullspace();
}

vector<vector<int>> derNullspace(const Algebra& A){
    int n=A.n,p=A.p;
    LinearSystem ls(n*n,p);
    vector<unsigned char> row(n*n);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) for(int out=0;out<n;out++){
        fill(row.begin(),row.end(),0);
        // LHS d(e_i e_j)_{out} = sum_c mul[i][j][c] d_{c,out}
        for(int c=0;c<n;c++){
            int v=A.M(i,j,c);
            if(v) row[c*n+out]=(unsigned char)((row[c*n+out]+v)%p);
        }
        auto sub=[&](int idx,int val){
            int v=(int)row[idx]-val; v%=p; if(v<0)v+=p; row[idx]=(unsigned char)v;
        };
        // RHS d(e_i)e_j: sum_b d_{i,b} e_b e_j -> coeff mul[b][j][out]
        for(int b=0;b<n;b++){
            int v1=A.M(b,j,out); if(v1) sub(i*n+b,v1);
            int v2=A.M(i,b,out); if(v2) sub(j*n+b,v2);
        }
        ls.insert(row);
    }
    return ls.nullspace();
}

// Center basis as vectors in algebra coordinates
vector<vector<int>> centerBasis(const Algebra& A){
    int n=A.n,p=A.p;
    LinearSystem ls(n,p);
    vector<unsigned char> row(n);
    for(int i=0;i<n;i++) for(int out=0;out<n;out++){
        fill(row.begin(),row.end(),0);
        // z e_i - e_i z =0 coeff out: sum_b z_b (mul[b][i][out]-mul[i][b][out])
        for(int b=0;b<n;b++){
            int v=A.M(b,i,out)-A.M(i,b,out); v%=p; if(v<0)v+=p;
            row[b]=(unsigned char)v;
        }
        ls.insert(row);
    }
    return ls.nullspace();
}

// span basis of [[A,A],A] = span of nested[i][j][k][*]
vector<vector<int>> secondCommutatorBasis(const Algebra& A, const Tensors& T){
    int n=A.n,p=A.p;
    LinearSystem ls(n,p);
    vector<unsigned char> row(n);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) for(int k=0;k<n;k++){
        bool nz=false;
        for(int c=0;c<n;c++){ row[c]=(unsigned char)T.N(i,j,k,c); if(row[c]) nz=true; }
        if(nz) ls.insert(row);
    }
    // ls.nullspace gives vectors orthogonal to W, not a basis of W. Need basis of W:
    // Instead compute row space basis of W from pivots (the pivot rows span row space = W).
    vector<vector<int>> basis;
    for(int c=0;c<n;c++) if(!ls.piv[c].empty()){
        vector<int> v(n);
        for(int t=0;t<n;t++) v[t]=(int)ls.piv[c][t];
        basis.push_back(v);
    }
    return basis;
}

// Orthogonal complement / quotient functionals: nullspace of w.x=0 for w in Wbasis (vectors length n)
vector<vector<int>> orthogonalBasis(const vector<vector<int>>& Wbasis, int n, int p){
    LinearSystem ls(n,p);
    for(auto &w: Wbasis){
        vector<unsigned char> row(n);
        for(int i=0;i<n;i++) row[i]=(unsigned char)modnorm(w[i],p);
        ls.insert(row);
    }
    return ls.nullspace();
}

Results analyze(const Algebra& A, bool verbose=false){
    int n=A.n,p=A.p;
    Tensors T(A);
    Results res;
    res.Lbasis = ltdNullspace(A,T);
    res.dimL = res.Lbasis.size();
    res.Derbasis = derNullspace(A);
    res.dimDer = res.Derbasis.size();
    auto Zb = centerBasis(A);
    res.dimZ = Zb.size();
    auto Wb = secondCommutatorBasis(A,T);
    res.dimW = Wb.size();
    auto Qb = orthogonalBasis(Wb,n,p); // basis of (A/W)* as functionals on A
    // Cent basis in Hom(A,A): gamma(x)=lambda(x)*z -> matrix gamma_{a,b}=lambda[a]*z[b]
    // Careful: lambda is coefficient vector? nullspace vectors x satisfy sum_i w_i x_i=0: x is a functional on A coefficients.
    for(auto &lam: Qb) for(auto &z: Zb){
        vector<int> g(n*n);
        for(int a=0;a<n;a++) for(int b=0;b<n;b++) g[a*n+b]=modnorm((long long)lam[a]*z[b],p);
        res.Centbasis.push_back(g);
    }
    res.dimCent = res.Centbasis.size();
    // S span
    vector<vector<int>> Sb = res.Derbasis;
    for(auto &g: res.Centbasis) Sb.push_back(g);
    res.dimSdirect = span_rank(Sb,n*n,p);
    // Should equal dimDer+dimCent-dimIntersection
    // find intersection dimension: rank(Der)+rank(Cent)-rank(S)
    res.dimS = res.dimSdirect;
    if(res.dimL > res.dimS){
        // find witness in L outside S: reduce L basis modulo S
        LinearSystem ls(n*n,p);
        for(auto &v: Sb){
            vector<unsigned char> row(n*n);
            for(int i=0;i<n*n;i++) row[i]=(unsigned char)modnorm(v[i],p);
            ls.insert(move(row));
        }
        int rankS = ls.rank;
        for(auto &v: res.Lbasis){
            vector<unsigned char> row(n*n);
            for(int i=0;i<n*n;i++) row[i]=(unsigned char)modnorm(v[i],p);
            bool indep = ls.insert(move(row));
            if(indep){ res.nonstandard=true; res.witness=v; break; }
        }
        if(!res.nonstandard){
            // maybe dimL>dimS but each basis vector dependent? impossible
        }
    }
    if(verbose){
        cout<<"dim A = "<<n<<", p = "<<p<<"\n";
        cout<<"dim L = "<<res.dimL<<"\n";
        cout<<"dim Der = "<<res.dimDer<<"\n";
        cout<<"dim Z(A) = "<<res.dimZ<<"\n";
        cout<<"dim [[A,A],A] = "<<res.dimW<<"\n";
        cout<<"dim Cent = "<<res.dimCent<<" (= (n-dimW)*dimZ = "<<(n-res.dimW)*res.dimZ<<")\n";
        cout<<"dim S = "<<res.dimS<<" (direct span rank; dimDer+dimCent="<<res.dimDer+res.dimCent<<")\n";
        cout<<"dim(Der ∩ Cent) = "<<res.dimDer+res.dimCent-res.dimS<<"\n";
        cout<<"nonstandard? "<<(res.nonstandard?"YES":"NO")<<"\n";
    }
    return res;
}

// Build M_2(B)
Algebra matrix2(const Algebra& B){
    int b=B.n, p=B.p;
    Algebra A(4*b,p);
    // index (i,j,b0) -> (i*2+j)*b + b0
    auto idx=[b](int i,int j,int b0){ return (i*2+j)*b+b0; };
    for(int i=0;i<2;i++) for(int j=0;j<2;j++) for(int k=0;k<2;k++) for(int l=0;l<2;l++){
        if(j!=k) continue;
        for(int b1=0;b1<b;b1++) for(int b2=0;b2<b;b2++){
            int a=idx(i,j,b1), bb=idx(k,l,b2);
            for(int c=0;c<b;c++){
                int v=B.M(b1,b2,c);
                if(v){ int &x=A.M(a,bb,idx(i,l,c)); x=(x+v)%p; }
            }
        }
    }
    return A;
}

Algebra exteriorAlgebra(int p){
    // basis 0=1, 1=x, 2=y, 3=xy
    Algebra B(4,p);
    auto set=[&](int a,int b,int c,int v){ B.M(a,b,c)=modnorm(v,p); };
    // identity
    for(int a=0;a<4;a++){ set(0,a,a,1); set(a,0,a,1); }
    // products of x,y
    set(1,1,0,0);
    set(2,2,0,0);
    set(1,2,3,1);
    set(2,1,3,-1);
    // all products with xy: zero (basis 0..3, multiplication with degree 2 gives 0)
    return B;
}

Algebra truncatedFree(int p){
    // basis: 0=1, 1=x, 2=y, 3=x^2, 4=xy, 5=yx, 6=y^2; words length 3 = 0
    // index for word of length 1: 1=x ->1, y->2; length2: xx->3, xy->4, yx->5, yy->6
    int n=7; Algebra B(n,p);
    B.M(0,0,0)=1;
    for(int a=1;a<n;a++){ B.M(0,a,a)=1; B.M(a,0,a)=1; }
    // multiplication of letters x,y and words
    // map letter index 1(x),2(y); word pair (i,j): xx=3,xy=4,yx=5,yy=6
    int widx[2][2]={{3,4},{5,6}};
    int letter[2]={1,2};
    for(int a=0;a<2;a++) for(int b=0;b<2;b++){
        // letter a * letter b
        B.M(letter[a],letter[b],widx[a][b])=1;
        // letter * word length2: length3 = 0
        // word length2 * letter: 0
    }
    return B;
}

int main(int argc, char** argv){
    string which = argc>1? argv[1] : "ext3";
    cout << "=== candidate: " << which << " ===\n";
    if(which=="ext3" || which=="ext5" || which=="ext7"){
        int p = which=="ext3"?3:(which=="ext5"?5:7);
        Algebra B=exteriorAlgebra(p);
        Algebra A=matrix2(B);
        auto res=analyze(A,true);
        if(res.nonstandard){
            cout<<"WITNESS (delta matrix rows input basis, cols output basis):\n";
            int n=A.n;
            for(int a=0;a<n;a++){
                cout<<"delta(e_"<<a<<") = ";
                for(int b=0;b<n;b++) if(res.witness[a*n+b]) cout<<res.witness[a*n+b]<<"*e_"<<b<<" ";
                cout<<"\n";
            }
        }
    } else if(which=="free3"){
        Algebra B=truncatedFree(3);
        Algebra A=matrix2(B);
        auto res=analyze(A,true);
    } else if(which=="direct_test"){
        // test direct algebra M_2(F_3)
        Algebra B(1,3); B.M(0,0,0)=1;
        Algebra A=matrix2(B);
        analyze(A,true);
    } else {
        cerr<<"unknown\n"; return 1;
    }
    return 0;
}
