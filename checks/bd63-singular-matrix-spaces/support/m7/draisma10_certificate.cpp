// Exact RND/tangent certificate for Draisma's 8-dimensional maximal singular
// subspace of M_10: sl_3 acting on homogeneous ternary polynomials of degree 3.
// All arithmetic is in F_11. Compile: g++ -O3 -std=c++17 draisma10_certificate.cpp -o draisma10_certificate
#include <array>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <map>
#include <tuple>
#include <vector>
using namespace std;
constexpr int P=11, N=10, D=8, AMB=N*N;
using Vec=vector<int>;
using Mat=array<array<int,N>,N>;
using X8=array<int,8>;
struct Mono {int a,b,c;};
vector<Mono> monos;
int mod(long long x){x%=P;if(x<0)x+=P;return int(x);}
int powmod(int a,int e){long long r=1,x=a;while(e){if(e&1)r=r*x%P;x=x*x%P;e>>=1;}return r;}
int inv(int a){return powmod(a,P-2);}

// Reduced row echelon form. Returns rank; if nonnull, nullity-one vectors can
// be read from the returned basis in the last argument.
int rref(vector<Vec>& a, int cols, vector<Vec>* kernel=nullptr) {
    int m=a.size(), r=0; vector<int> piv;
    for(int c=0;c<cols && r<m;++c){
        int s=r;while(s<m && a[s][c]==0)++s;if(s==m)continue;
        swap(a[r],a[s]);int z=inv(a[r][c]);for(int j=0;j<cols;++j)a[r][j]=a[r][j]*1LL*z%P;
        for(int i=0;i<m;++i)if(i!=r && a[i][c]){int q=a[i][c];for(int j=0;j<cols;++j)a[i][j]=mod(a[i][j]-1LL*q*a[r][j]);}
        piv.push_back(c);++r;
    }
    if(kernel){kernel->clear();vector<char> isp(cols,0);for(int c:piv)isp[c]=1;
        for(int f=0;f<cols;++f)if(!isp[f]){Vec v(cols);v[f]=1;for(int i=0;i<r;++i)v[piv[i]]=mod(-a[i][f]);kernel->push_back(v);}
    }
    return r;
}
Mat representation(const X8& x){
    Mat A{};
    for(int j=0;j<N;++j){auto [a,b,c]=monos[j];
        auto add=[&](int aa,int bb,int cc,int coeff,int row_multiplier){
            if(aa<0||bb<0||cc<0||!coeff)return;
            int i=0;while(i<N && (monos[i].a!=aa||monos[i].b!=bb||monos[i].c!=cc))++i;
            if(i>=N){fprintf(stderr,"monomial index error\n");exit(2);}
            A[i][j]=mod(A[i][j]+1LL*coeff*row_multiplier);
        };
        // E12=x1 d2, E13=x1 d3, E21=x2 d1, E23=x2 d3,
        // E31=x3 d1, E32=x3 d2, H12=x1d1-x2d2, H23=x2d2-x3d3.
        add(a+1,b-1,c,b,x[0]); add(a+1,b,c-1,c,x[1]);
        add(a-1,b+1,c,a,x[2]); add(a,b+1,c-1,c,x[3]);
        add(a-1,b,c+1,a,x[4]); add(a,b-1,c+1,b,x[5]);
        A[j][j]=mod(A[j][j]+1LL*x[6]*(a-b)+1LL*x[7]*(b-c));
    }return A;
}
vector<Vec> rows_of(const Mat&A){vector<Vec>r(N);for(int i=0;i<N;++i){r[i].resize(N);for(int j=0;j<N;++j)r[i][j]=A[i][j];}return r;}
vector<Vec> cols_as_rows(const Mat&A){vector<Vec>r(N);for(int i=0;i<N;++i){r[i].resize(N);for(int j=0;j<N;++j)r[i][j]=A[j][i];}return r;}

int main(int argc,char**argv){
    for(int a=3;a>=0;--a)for(int b=3-a;b>=0;--b){int c=3-a-b;monos.push_back({a,b,c});}
    if(int(monos.size())!=N)return 2;
    const char* outname=argc>1?argv[1]:"draisma28_points.txt";
    vector<X8> points; vector<Vec> constraints;
    vector<Vec> echelon; vector<int> pivots;
    int rank=0, tested=0, regular=0;
    // Deterministic odometer over {-1,0,1}^8, omitting the zero tuple.
    for(int code=1;code<6561 && rank<AMB-D;++code){
        int z=code;X8 x{};for(int k=0;k<8;++k){x[k]=z%3-1;z/=3;}
        Mat A=representation(x);++tested;
        auto rr=rows_of(A);vector<Vec> ker;if(rref(rr,N,&ker)!=N-1||ker.size()!=1)continue;
        auto tt=cols_as_rows(A);vector<Vec> left;if(rref(tt,N,&left)!=N-1||left.size()!=1)continue;
        ++regular;Vec f(AMB);for(int i=0;i<N;++i)for(int j=0;j<N;++j)f[i*N+j]=left[0][i]*1LL*ker[0][j]%P;
        Vec reduced=f;
        for(size_t b=0;b<echelon.size();++b){int p=pivots[b],q=reduced[p];if(q)for(int j=p;j<AMB;++j)reduced[j]=mod(reduced[j]-1LL*q*echelon[b][j]);}
        int p=0;while(p<AMB&&reduced[p]==0)++p;
        if(p<AMB){int z=inv(reduced[p]);for(int j=p;j<AMB;++j)reduced[j]=reduced[j]*1LL*z%P;
            echelon.push_back(reduced);pivots.push_back(p);++rank;constraints.push_back(f);points.push_back(x);
            if(rank%50==0||rank==AMB-D)fprintf(stderr,"rank=%d tested=%d regular=%d\n",rank,tested,regular);}
    }
    // Independent verification from scratch: each selected point is regular;
    // its row is the tangent equation; all eight representation generators solve it.
    vector<Vec> generators;
    for(int i=0;i<D;++i){X8 e{};e[i]=1;Mat R=representation(e);Vec flat(AMB);
        for(int a=0;a<N;++a)for(int b=0;b<N;++b)flat[a*N+b]=R[a][b];
        generators.push_back(flat);
        for(auto&f:constraints){long long s=0;for(int a=0;a<N;++a)for(int b=0;b<N;++b)s+=1LL*f[a*N+b]*R[a][b];if(mod(s)){fprintf(stderr,"generator %d fails tangent check\n",i);return 3;}}}
    auto genrank=generators;int representation_rank=rref(genrank,AMB);
    if(representation_rank!=D){fprintf(stderr,"representation rank %d, expected %d\n",representation_rank,D);return 4;}
    auto final=constraints;int checkrank=rref(final,AMB);
    ofstream out(outname);out<<"# sl3 degree-3 representation on 10 monomials; modulus 11\n";
    out<<"# monomial order: a descending, then b descending, c=3-a-b\n";
    out<<"# X basis: E12 E13 E21 E23 E31 E32 H12 H23\n";
    out<<"# each accepted X gives one independent RND row f_{(i,j)}=leftnull_i*rightnull_j\n";
    out<<"ambient_dimension "<<AMB<<" space_dimension "<<representation_rank<<" tangent_rank "<<checkrank<<" points "<<points.size()<<" tested "<<tested<<" regular "<<regular<<"\n";
    for(auto&x:points){for(int k=0;k<8;++k)out<<x[k]<<(k==7?'\n':' ');}out.close();
    printf("modulus=%d n=%d representation_rank=%d tangent_rank=%d selected_points=%zu tested=%d regular=%d\n",P,N,representation_rank,checkrank,points.size(),tested,regular);
    printf("kernel_intersection_dimension=%d expected=%d; all 8 generators satisfy every selected tangent equation\n",AMB-checkrank,D);
    return (checkrank==AMB-D)?0:1;
}
