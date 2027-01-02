#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
static int P[120][5];
static int MUL[9][9];
static inline int eval_word(const array<int,5>& T, const int* w){
    int cur=T[w[0]];
    for(int i=1;i<5;i++){
        cur=MUL[cur][T[w[i]]];
        if(cur<0) return -1;
    }
    return cur;
}
struct Edge { int ca,cb; array<int,5> T; int j,alt,mu; vector<pair<int,int>> lines; int d; };
struct Case {
    int id,rep,d,ncomp; int a0,na,b0,nb;
    int S[9]; int comp[10]; vector<array<int,9>> vecs;
};
int main(int argc,char**argv){
    if(argc<3){ cerr<<"usage: template9 cases.txt out.txt [maxcases]\n"; return 2;}
    string infile=argv[1], outfile=argv[2];
    int maxcases = argc>3? atoi(argv[3]):1000000000;
    // build permutations in lexicographic order
    { array<int,5>a={0,1,2,3,4}; int idx=0; do{ for(int k=0;k<5;k++)P[idx][k]=a[k]; idx++; }while(next_permutation(a.begin(),a.end())); }
    for(int i=0;i<9;i++)for(int j=0;j<9;j++){
        int r1=i/3,c1=i%3,r2=j/3,c2=j%3;
        MUL[i][j]=(c1==r2)?(3*r1+c2):-1;
    }
    vector<Case> cases;
    {
      ifstream f(infile);
      string tok;
      while(f>>tok && tok=="CASE"){
        Case C; f>>C.id>>C.rep>>C.d>>C.ncomp>>C.a0>>C.na>>C.b0>>C.nb;
        for(int i=0;i<9;i++) f>>C.S[i];
        for(int i=0;i<C.d;i++) f>>C.comp[i];
        C.vecs.resize(C.d);
        for(int k=0;k<C.d;k++) for(int i=0;i<9;i++) f>>C.vecs[k][i];
        cases.push_back(C);
        if((int)cases.size()>=maxcases) break;
      }
    }
    cerr<<"loaded cases "<<cases.size()<<"\n";
    vector<string> results(cases.size());
    auto t0=chrono::steady_clock::now();
    #pragma omp parallel for schedule(dynamic,1)
    for(size_t ci=0; ci<cases.size(); ci++){
        const Case& C=cases[ci];
        int d=C.d, nc=C.ncomp;
        vector<Edge> edges;
        bool found[10][10]={};
        int nfound=0, need=0; // need spanning tree edges = nc-1 (connected)
        // evaluate T0 codes 0..59048; digits base9
        for(int code=0; code<59049; code++){
            int x=code; array<int,5> T;
            for(int j=0;j<5;j++){ T[j]=x%9; x/=9; }
            int wv[9];
            for(int i=0;i<9;i++) wv[i]=eval_word(T,P[C.S[i]]);
            int common=-1; bool ok=true;
            int a[10]={};
            for(int k=0;k<d && ok;k++){
                int acc[9]={0};
                for(int i=0;i<9;i++) if(wv[i]>=0) acc[wv[i]] += C.vecs[k][i];
                int mu=-1, val=0, cnt=0;
                for(int m=0;m<9;m++) if(acc[m]!=0){ mu=m; val=acc[m]; cnt++; }
                if(cnt>1){ ok=false; break; }
                if(cnt==1){
                    if(common<0) common=mu;
                    else if(common!=mu){ ok=false; break; }
                }
                a[k]=val;
            }
            if(!ok || common<0) continue;
            // verify all a[k] in {-1,0,1}
            for(int k=0;k<d;k++) if(abs(a[k])>1){ ok=false; break; }
            if(!ok) continue;
            // try each variable j and alternative matrix unit
            for(int j=0;j<5 && ok;j++){
                for(int alt=0; alt<9; alt++){
                    if(alt==T[j]) continue;
                    array<int,5> T1=T; T1[j]=alt;
                    int wv1[9];
                    for(int i=0;i<9;i++) wv1[i]=eval_word(T1,P[C.S[i]]);
                    int b[10]={}; bool ok1=true;
                    for(int k=0;k<d && ok1;k++){
                        int acc[9]={0};
                        for(int i=0;i<9;i++) if(wv1[i]>=0) acc[wv1[i]] += C.vecs[k][i];
                        int mu=-1, val=0, cnt=0;
                        for(int m=0;m<9;m++) if(acc[m]!=0){ mu=m; val=acc[m]; cnt++; }
                        if(cnt>1){ ok1=false; break; }
                        if(cnt==1 && mu!=common){ ok1=false; break; }
                        b[k]=val;
                        if(abs(val)>1){ ok1=false; break; }
                    }
                    if(!ok1) continue;
                    // check pairs
                    for(int ca=0; ca<nc; ca++) for(int cb=ca+1; cb<nc; cb++){
                        if(found[ca][cb]) continue;
                        bool good=true;
                        int nzA=0,nzB=0, kA=-1,kB=-1, nzO=0;
                        for(int k=0;k<d;k++){
                            int aa=a[k], bb=b[k];
                            bool nz=(aa!=0||bb!=0);
                            if(!nz) continue;
                            if(C.comp[k]==ca){ nzA++; if(kA<0) kA=k; }
                            else if(C.comp[k]==cb){ nzB++; if(kB<0) kB=k; }
                            else { nzO++; }
                        }
                        if(nzO>0 || nzA!=1 || nzB!=1){ good=false; }
                        if(good){
                            int aA=a[kA],bA=b[kA],aB=a[kB],bB=b[kB];
                            bool c1=(bA==0 && aA!=0 && bB!=0);
                            bool c2=(bB==0 && aB!=0 && bA!=0);
                            if(!(c1||c2)) good=false;
                        }
                        if(good){
                            found[ca][cb]=true; nfound++;
                            Edge E; E.ca=ca; E.cb=cb; E.T=T; E.j=j; E.alt=alt; E.mu=common; E.d=d;
                            E.lines.clear(); for(int k=0;k<d;k++) E.lines.push_back({a[k],b[k]});
                            edges.push_back(E);
                        }
                    }
                    // connectivity check: spanning tree on nc components
                    {
                        int par[10]; for(int i=0;i<nc;i++) par[i]=i;
                        function<int(int)> find=[&](int x){ return par[x]==x?x:par[x]=find(par[x]); };
                        int cnt=0;
                        for(auto&E:edges){ int ra=find(E.ca), rb=find(E.cb); if(ra!=rb){ par[ra]=rb; } }
                        int roots=0; for(int i=0;i<nc;i++) if(find(i)==i) roots++;
                        if(roots==1){ if(edges.size()>0) ok=false; break; }
                    }
                }
            }
            if(!ok) break; // connected reached
            // Actually ok set false only at connectivity break; reset for next code if not connected
            ok=true;
        }
        // build result string
        int par[10]; for(int i=0;i<nc;i++) par[i]=i;
        function<int(int)> find=[&](int x){ return par[x]==x?x:par[x]=find(par[x]); };
        for(auto&E:edges){ int ra=find(E.ca), rb=find(E.cb); if(ra!=rb) par[ra]=rb; }
        int roots=0; for(int i=0;i<nc;i++) if(find(i)==i) roots++;
        ostringstream os;
        os<<"CASE "<<C.id<<" "<<(roots==1?1:0)<<" "<<edges.size()<<"\n";
        for(auto&E:edges){
            os<<"EDGE "<<E.ca<<" "<<E.cb;
            for(int j=0;j<5;j++) os<<" "<<E.T[j];
            os<<" "<<E.j<<" "<<E.alt<<" "<<E.mu<<" "<<E.d;
            for(int k=0;k<E.d;k++) os<<" "<<E.lines[k].first<<" "<<E.lines[k].second;
            os<<"\n";
        }
        results[ci]=os.str();
    }
    auto t1=chrono::steady_clock::now(); double sec=chrono::duration<double>(t1-t0).count();
    ofstream fout(outfile);
    for(auto&s:results) fout<<s;
    int connected=0;
    for(auto&s:results) if(s.find("CASE ")!=string::npos){ size_t p=s.find(' '); size_t q=s.find(' ',p+1); if(s[q+1]=='1') connected++; }
    cerr<<"done cases "<<cases.size()<<" connected "<<connected<<" elapsed "<<sec<<"s\n";
    return 0;
}
