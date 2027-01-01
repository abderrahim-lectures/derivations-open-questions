#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
static bool adjm[120][120];
static int delc[120][5];
static vector<array<int,5>> P;
static set<array<int,5>> Dset;
array<int,5> invp(const array<int,5>&p){ array<int,5> q; for(int i=0;i<5;i++) q[p[i]]=i; return q; }
bool residual(const array<int,7>&S){
  // quick injective D_j check
  for(int j=0;j<5;j++){
    unsigned used=0; bool inj=true;
    for(int i=0;i<7;i++){ unsigned bit=1u<<delc[S[i]][j]; if(used&bit){inj=false;break;} used|=bit; }
    if(inj) return false;
  }
  // components
  int comp[7]; fill(comp,comp+7,-1); int nc=0;
  for(int i=0;i<7;i++) if(comp[i]<0){
    int q[7],h=0,t=0; q[t++]=i; comp[i]=nc;
    while(h<t){int u=q[h++]; for(int v=0;v<7;v++) if(comp[v]<0 && adjm[S[u]][S[v]]){comp[v]=nc;q[t++]=v;}}
    nc++;
  }
  if(nc==1) return false;
  // singleton flags and link graph
  bool link[7][7]={};
  for(int j=0;j<5;j++){
    int codecnt[24]={}; for(int i=0;i<7;i++) codecnt[delc[S[i]][j]]++;
    int seenComp[7]={}; bool have=false; int first=-1;
    for(int i=0;i<7;i++) if(codecnt[delc[S[i]][j]]==1){
      int c=comp[i]; if(!seenComp[c]){seenComp[c]=1; if(first<0) first=c; else {link[first][c]=link[c][first]=true;}}
    }
  }
  // BFS link connectivity across components
  bool vis[7]={}; int q[7],h=0,t=0; q[t++]=0; vis[0]=true; int cnt=0;
  while(h<t){int u=q[h++];cnt++; for(int v=0;v<nc;v++) if(!vis[v]&&link[u][v]){vis[v]=true;q[t++]=v;}}
  return cnt<nc;
}
int main(int argc,char**argv){
  int maxc = (argc>1? atoi(argv[1]):1);
  int outlimit = (argc>2? atoi(argv[2]):10000);
  {array<int,5>a={0,1,2,3,4}; do{P.push_back(a);}while(next_permutation(a.begin(),a.end()));}
  if(P.size()!=120) return 2;
  ifstream in(argc>3? argv[3] : "../../../research/bd14/templates_m3_d5.tsv"); string line; getline(in,line);
  while(getline(in,line)){ if(line.empty())continue; string ds=line.substr(0,line.find('\t')); array<int,5>d; for(int k=0;k<5;k++)d[k]=ds[k]-'0'; Dset.insert(d); Dset.insert(invp(d)); }
  if(Dset.size()!=42){cerr<<"deltas "<<Dset.size()<<"\n";return 3;}
  for(int i=0;i<120;i++)for(int k=0;k<120;k++){ if(i==k)continue; auto ia=invp(P[i]); array<int,5>d; for(int r=0;r<5;r++)d[r]=ia[P[k][r]]; adjm[i][k]=Dset.count(d); }
  // compact deletion-code rank 0..23
  int perm4idx[256]; fill(perm4idx,perm4idx+256,-1);
  { array<int,4> a={0,1,2,3}; int idx=0; do{int c=0; for(int k=0;k<4;k++)c=c*4+a[k]; perm4idx[c]=idx++;}while(next_permutation(a.begin(),a.end())); }
  for(int i=0;i<120;i++)for(int j=0;j<5;j++){
    int rem[4],n=0; for(int r=0;r<5;r++) if(P[i][r]!=j) rem[n++]=P[i][r]; sort(rem,rem+4);
    int code=0; for(int r=0;r<5;r++) if(P[i][r]!=j){int x=lower_bound(rem,rem+4,P[i][r])-rem; code=code*4+x;} delc[i][j]=perm4idx[code];
  }
  auto t0=chrono::steady_clock::now();
  long long residual_count=0, checked=0;
  vector<array<int,7>> samples;
  // enumerate identity-component size c=1..maxc
  for(int c=1;c<=maxc;c++){
    vector<array<int,3>> Cs;
    if(c==1) Cs.push_back({0,-1,-1});
    else if(c==2){ for(int v=1;v<120;v++) if(adjm[0][v]) Cs.push_back({0,v,-1}); }
    else {
      for(int v=1;v<120;v++) if(v!=0) for(int w=v+1;w<120;w++) if((adjm[0][v]||adjm[0][w]) && (adjm[v][w]||adjm[0][v]||adjm[0][w])) {
        // connected iff at least edges forming connected graph; vertices 0,v,w
        bool conn=(adjm[0][v]&&(adjm[0][w]||adjm[v][w])) || (adjm[0][w]&&adjm[v][w]);
        if(conn) Cs.push_back({0,v,w});
      }
    }
    cerr<<"c="<<c<<" Cs="<<Cs.size()<<"\n";
    long long cres=0; vector<array<int,7>> csamples;
    #pragma omp parallel
    {
      long long locres=0, locchecked=0; vector<array<int,7>> locsamples;
      #pragma omp for schedule(dynamic)
      for(size_t ci=0; ci<Cs.size(); ci++){
        auto C=Cs[ci];
        bool inC[120]={}; for(int k=0;k<c;k++) inC[C[k]]=true;
        vector<int> Q;
        for(int v=0;v<120;v++) if(!inC[v]){
          bool ok=true; for(int k=0;k<c;k++) if(adjm[v][C[k]]){ok=false;break;}
          if(ok) Q.push_back(v);
        }
        int r=7-c; if((int)Q.size()<r) continue;
        array<int,7> S; for(int k=0;k<c;k++) S[k]=C[k];
        if(c==1){
          int n=Q.size(); int q[6];
          for(q[0]=0;q[0]<n-5;q[0]++)for(q[1]=q[0]+1;q[1]<n-4;q[1]++)for(q[2]=q[1]+1;q[2]<n-3;q[2]++)
          for(q[3]=q[2]+1;q[3]<n-2;q[3]++)for(q[4]=q[3]+1;q[4]<n-1;q[4]++)for(q[5]=q[4]+1;q[5]<n;q[5]++){
            for(int k=0;k<6;k++) S[1+k]=Q[q[k]]; locchecked++;
            if(residual(S)){locres++; if((int)locsamples.size()<200) locsamples.push_back(S);}
          }
        } else if(c==2){
          int n=Q.size(); int q[5];
          for(q[0]=0;q[0]<n-4;q[0]++)for(q[1]=q[0]+1;q[1]<n-3;q[1]++)for(q[2]=q[1]+1;q[2]<n-2;q[2]++)
          for(q[3]=q[2]+1;q[3]<n-1;q[3]++)for(q[4]=q[3]+1;q[4]<n;q[4]++){
            for(int k=0;k<5;k++) S[2+k]=Q[q[k]]; locchecked++;
            if(residual(S)){locres++; if((int)locsamples.size()<200) locsamples.push_back(S);}
          }
        } else {
          int n=Q.size(); int q[4];
          for(q[0]=0;q[0]<n-3;q[0]++)for(q[1]=q[0]+1;q[1]<n-2;q[1]++)for(q[2]=q[1]+1;q[2]<n-1;q[2]++)for(q[3]=q[2]+1;q[3]<n;q[3]++){
            for(int k=0;k<4;k++) S[3+k]=Q[q[k]]; locchecked++;
            if(residual(S)){locres++; if((int)locsamples.size()<200) locsamples.push_back(S);}
          }
        }
      }
      #pragma omp critical
      { cres+=locres; checked+=locchecked; residual_count+=locres; for(auto&x:locsamples) if((int)samples.size()<outlimit) samples.push_back(x); }
    }
    auto t1=chrono::steady_clock::now(); double sec=chrono::duration<double>(t1-t0).count();
    cerr<<"  c="<<c<<" done, local residual="<<cres<<" total_checked="<<checked<<" elapsed="<<sec<<"s\n";
  }
  sort(samples.begin(), samples.end(), [&](const array<int,7>&A, const array<int,7>&B){
    for(int i=0;i<7;i++){ for(int k=0;k<5;k++){ if(P[A[i]][k]!=P[B[i]][k]) return P[A[i]][k]<P[B[i]][k]; } }
    return false;
  });
  samples.erase(unique(samples.begin(), samples.end(), [&](const array<int,7>&A, const array<int,7>&B){
    for(int i=0;i<7;i++)for(int k=0;k<5;k++) if(P[A[i]][k]!=P[B[i]][k]) return false;
    return true;
  }), samples.end());
  if((long long)samples.size()!=residual_count){ cerr<<"WARNING sample count mismatch "<<samples.size()<<" vs "<<residual_count<<"\n"; }
  cout<<"checked "<<checked<<" residual "<<residual_count<<"\n";
  for(auto&S:samples){
    for(int i=0;i<7;i++){ for(int k=0;k<5;k++) cout<<P[S[i]][k]; cout<<(i==6?'\n':' '); }
  }
  return 0;
}
