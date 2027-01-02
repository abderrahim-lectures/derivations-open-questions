// Exact GF(p) solver + nullspace extractor/verifier for reduced left-3 identity on M_2(F_p).
// Compiles: g++ -O3 -std=c++17 gf_analyze.cpp -o gf_analyze
// Usage: ./gf_analyze p random_count [verify_all=1]
#include <bits/stdc++.h>
using namespace std;
struct Mat { int a[2][2]; };
int pglob;
Mat subm(Mat A,Mat B){Mat C;for(int i=0;i<2;i++)for(int j=0;j<2;j++){int v=(A.a[i][j]-B.a[i][j])%pglob;if(v<0)v+=pglob;C.a[i][j]=v;}return C;}
Mat mulm(Mat A,Mat B){Mat C{};for(int i=0;i<2;i++)for(int j=0;j<2;j++){long s=0;for(int k=0;k<2;k++)s+=A.a[i][k]*B.a[k][j];C.a[i][j]=s%pglob;}return C;}
Mat comm(Mat A,Mat B){return subm(mulm(A,B),mulm(B,A));}

int main(int argc,char**argv){
    if(argc<3){cerr<<"usage: "<<argv[0]<<" p random_count [verify_all]\n";return 1;}
    pglob=atoi(argv[1]); int random_count=atoi(argv[2]); int verify_all=argc>=4?atoi(argv[3]):1;
    int p=pglob; int num=p*p*p*p;
    auto decode=[&](int id){Mat M;M.a[1][1]=id%p;id/=p;M.a[1][0]=id%p;id/=p;M.a[0][1]=id%p;id/=p;M.a[0][0]=id%p;return M;};
    auto encode=[&](Mat M){return M.a[0][0]+p*(M.a[0][1]+p*(M.a[1][0]+p*M.a[1][1]));};
    int oneId=encode(Mat{{{1,0},{0,1}}});
    int offP=0,offS=4*num,offT=8*num,offA=12*num,offB=offA+4,offC=offA+8;
    int n=12*num+12;
    vector<vector<int8_t>> basis(n);
    vector<char> has(n,0);
    int rank=0;
    auto insert_row=[&](const vector<int8_t>& r0)->bool{
        vector<int8_t> r=r0;
        int col=0; while(col<n && r[col]==0) col++;
        while(col<n){
            int v=r[col];
            if(!has[col]){
                int inv=1;
                for(int t=1;t<p;t++) if((v*t)%p==1){inv=t;break;}
                for(int j=col;j<n;j++) if(r[j]) r[j]=(int8_t)((r[j]*inv)%p);
                basis[col]=move(r); has[col]=1; rank++; return true;
            }else{
                int factor=v;
                if(factor){
                    const auto& br=basis[col];
                    for(int j=col;j<n;j++){
                        int val=(int)r[j]-factor*(int)br[j];
                        val%=p; if(val<0)val+=p; r[j]=(int8_t)val;
                    }
                }
                while(col<n && r[col]==0) col++;
            }
        }
        return false;
    };
    auto setcoef=[&](vector<int8_t>& row,int idx,int coeff){coeff%=p;if(coeff<0)coeff+=p;row[idx]=(int8_t)(((int)row[idx]+coeff)%p);};
    for(int k=0;k<4;k++){
        vector<int8_t> r(n,0);
        setcoef(r,offP+4*oneId+k,1);setcoef(r,offA+k,p-1);insert_row(r);
        fill(r.begin(),r.end(),0);setcoef(r,offS+4*oneId+k,1);setcoef(r,offA+k,p-1);insert_row(r);
        fill(r.begin(),r.end(),0);setcoef(r,offT+4*oneId+k,1);setcoef(r,offB+k,p-1);insert_row(r);
        fill(r.begin(),r.end(),0);setcoef(r,offA+k,1);setcoef(r,offB+k,1);setcoef(r,offC+k,1);insert_row(r);
    }
    Mat Bs[4]; Bs[0]=Mat{{{1,0},{0,0}}};Bs[1]=Mat{{{0,1},{0,0}}};Bs[2]=Mat{{{0,0},{1,0}}};Bs[3]=Mat{{{0,0},{0,1}}};
    auto left_products=[&](Mat M, Mat out[4]){for(int k=0;k<4;k++)out[k]=mulm(Bs[k],M);};
    int compIdx[4][2]={{0,0},{0,1},{1,0},{1,1}};
    auto process_triple=[&](int xi,int yi,int zi){
        Mat x=decode(xi),y=decode(yi),z=decode(zi);
        Mat D1=comm(y,x),D2=comm(z,x),D3=comm(z,y);
        Mat ZYX=mulm(mulm(z,y),x),YZX=mulm(mulm(y,z),x),XZY=mulm(mulm(x,z),y);
        Mat pD1[4],pD2[4],pD3[4],pZYX[4],pYZX[4],pXZY[4];
        left_products(D1,pD1);left_products(D2,pD2);left_products(D3,pD3);
        left_products(ZYX,pZYX);left_products(YZX,pYZX);left_products(XZY,pXZY);
        for(int oc=0;oc<4;oc++){
            int oi=compIdx[oc][0],oj=compIdx[oc][1];
            vector<int8_t> r(n,0);
            for(int k=0;k<4;k++){
                setcoef(r,offP+4*zi+k,pD1[k].a[oi][oj]);
                setcoef(r,offS+4*yi+k,pD2[k].a[oi][oj]);
                setcoef(r,offT+4*xi+k,pD3[k].a[oi][oj]);
                setcoef(r,offC+k,pZYX[k].a[oi][oj]);
                setcoef(r,offB+k,pYZX[k].a[oi][oj]);
                setcoef(r,offA+k,pXZY[k].a[oi][oj]);
            }
            insert_row(r);
        }
    };
    mt19937 rng(1234567); uniform_int_distribution<int> dist(0,num-1);
    for(int t=0;t<random_count;t++){
        int xi=dist(rng),yi=dist(rng),zi=dist(rng);
        process_triple(xi,yi,zi);
        if(rank==n) break;
    }
    cout<<"p="<<p<<" n="<<n<<" rank="<<rank<<" nullity="<<(n-rank)<<"\n";
    // nullspace basis
    vector<int> freeCols;
    for(int c=0;c<n;c++) if(!has[c]) freeCols.push_back(c);
    int nullity=freeCols.size();
    vector<vector<int8_t>> ker;
    for(int f:freeCols){
        vector<int> x(n,0); x[f]=1;
        for(int c=n-1;c>=0;c--){
            if(!has[c]) continue;
            long sum=0;
            const auto& br=basis[c];
            for(int j=c+1;j<n;j++) if(br[j] && x[j]) sum += (int)br[j]*x[j];
            int v=(int)(sum%p); if(v) v=p-v; x[c]=v;
        }
        vector<int8_t> xv(n); for(int j=0;j<n;j++) xv[j]=(int8_t)x[j];
        // sanity check all basis rows
        for(int c=0;c<n;c++) if(has[c]){
            long sum=0; const auto& br=basis[c];
            for(int j=0;j<n;j++) sum += (long)br[j]*x[j];
            if(sum%p!=0){cerr<<"nullspace sanity failed\n";return 3;}
        }
        ker.push_back(xv);
    }
    // Print nullspace vectors compactly for one or all maybe huge; print supports for each.
    cout<<"freeCols:"; for(int f:freeCols) cout<<" "<<f; cout<<"\n";
    for(int idx=0;idx<(int)ker.size();idx++){
        vector<int> nz;
        for(int j=0;j<n;j++) if(ker[idx][j]) nz.push_back(j);
        cout<<"ker["<<idx<<"] nnz="<<nz.size()<<" first:"; for(int t=0;t<min<int>(20,nz.size());t++) cout<<" ("<<nz[t]<<":"<<(int)ker[idx][nz[t]]<<")"; cout<<"\n";
    }
    // verify every kernel vector against triples
    auto addm=[&](Mat A,Mat B){Mat C;for(int i=0;i<2;i++)for(int j=0;j<2;j++)C.a[i][j]=(A.a[i][j]+B.a[i][j])%p;return C;};
    auto check_one=[&](const vector<int8_t>& v,int xi,int yi,int zi)->bool{
        Mat x=decode(xi),y=decode(yi),z=decode(zi);
        Mat P{},S{},T{},A{},B{},C{};
        for(int ii=0;ii<2;ii++)for(int jj=0;jj<2;jj++){
            int k=ii*2+jj;
            P.a[ii][jj]=v[offP+4*zi+k]; S.a[ii][jj]=v[offS+4*yi+k]; T.a[ii][jj]=v[offT+4*xi+k];
            A.a[ii][jj]=v[offA+k]; B.a[ii][jj]=v[offB+k]; C.a[ii][jj]=v[offC+k];
        }
        Mat L=mulm(P,comm(y,x));
        L=addm(L,mulm(S,comm(z,x)));
        L=addm(L,mulm(T,comm(z,y)));
        L=addm(L,mulm(C,mulm(mulm(z,y),x)));
        L=addm(L,mulm(B,mulm(mulm(y,z),x)));
        L=addm(L,mulm(A,mulm(mulm(x,z),y)));
        for(int ii=0;ii<2;ii++)for(int jj=0;jj<2;jj++) if(L.a[ii][jj]!=0) return false;
        return true;
    };
    bool allok=true;
    if(verify_all){
        for(int xi=0;xi<num && allok;xi++)for(int yi=0;yi<num && allok;yi++)for(int zi=0;zi<num;zi++){
            for(int kidx=0;kidx<(int)ker.size();kidx++) if(!check_one(ker[kidx],xi,yi,zi)){cerr<<"verify failed kidx="<<kidx<<" triple "<<xi<<","<<yi<<","<<zi<<"\n";allok=false;break;}
            if(!allok) break;
        }
    }else{
        mt19937 rng2(98765); uniform_int_distribution<int> dt(0,num-1);
        for(int t=0;t<200000 && allok;t++){
            int xi=dt(rng2),yi=dt(rng2),zi=dt(rng2);
            for(int kidx=0;kidx<(int)ker.size();kidx++) if(!check_one(ker[kidx],xi,yi,zi)){allok=false;break;}
        }
    }
    cout<<"nullspace_verified_all="<<(allok?"YES":"NO")<<" (scope="<<(verify_all?"all":"200k random")<<")\n";
    if(argc>=5){
        int which=atoi(argv[4]);
        if(which>=0 && which<(int)ker.size()){
            auto v=ker[which];
            auto getmat=[&](int off,int id){Mat M; for(int ii=0;ii<2;ii++)for(int jj=0;jj<2;jj++)M.a[ii][jj]=v[off+4*id+(ii*2+jj)]; return M;};
            auto printed=[&](const char*name,int off,int count){
                cout<<name<<" nonzero:\n";
                for(int id=0;id<count;id++){
                    Mat M=getmat(off,id); bool nz=false; for(int ii=0;ii<2;ii++)for(int jj=0;jj<2;jj++)if(M.a[ii][jj])nz=true;
                    if(nz){ Mat X=decode(id); cout<<"  at matrix ["<<X.a[0][0]<<","<<X.a[0][1]<<";"<<X.a[1][0]<<","<<X.a[1][1]<<"] -> ["<<M.a[0][0]<<","<<M.a[0][1]<<";"<<M.a[1][0]<<","<<M.a[1][1]<<"]\n"; }
                }
            };
            printed("P",offP,num);
            printed("S",offS,num);
            printed("T",offT,num);
            cout<<"a=["<<(int)v[offA]<<","<<(int)v[offA+1]<<";"<<(int)v[offA+2]<<","<<(int)v[offA+3]<<"]\n";
            cout<<"b=["<<(int)v[offB]<<","<<(int)v[offB+1]<<";"<<(int)v[offB+2]<<","<<(int)v[offB+3]<<"]\n";
            cout<<"c=["<<(int)v[offC]<<","<<(int)v[offC+1]<<";"<<(int)v[offC+2]<<","<<(int)v[offC+3]<<"]\n";
        }
    }
    return allok?0:4;
}
