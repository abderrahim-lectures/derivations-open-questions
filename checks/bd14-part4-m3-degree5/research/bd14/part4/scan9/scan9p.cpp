#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
static bool adjm[120][120];
static int delc[120][5];
static vector<array<int,5>> P;
static set<array<int,5>> Dset;
array<int,5> invp(const array<int,5>&p){ array<int,5> q; for(int i=0;i<5;i++) q[p[i]]=i; return q; }
bool residual9(const array<int,9>&S){
  for(int j=0;j<5;j++){
    unsigned used=0; bool inj=true;
    for(int i=0;i<9;i++){ unsigned bit=1u<<delc[S[i]][j]; if(used&bit){inj=false;break;} used|=bit; }
    if(inj) return false;
  }
  int comp[9]; fill(comp,comp+9,-1); int nc=0;
  for(int i=0;i<9;i++) if(comp[i]<0){
    int q[9],h=0,t=0; q[t++]=i; comp[i]=nc;
    while(h<t){int u=q[h++]; for(int v=0;v<9;v++) if(comp[v]<0 && adjm[S[u]][S[v]]){comp[v]=nc;q[t++]=v;}}
    nc++;
  }
  if(nc==1) return false;
  bool link[9][9]={};
  for(int j=0;j<5;j++){
    int codecnt[24]={}; for(int i=0;i<9;i++) codecnt[delc[S[i]][j]]++;
    int seenComp[9]={}; int first=-1;
    for(int i=0;i<9;i++) if(codecnt[delc[S[i]][j]]==1){
      int c=comp[i]; if(!seenComp[c]){seenComp[c]=1; if(first<0) first=c; else {link[first][c]=link[c][first]=true;}}
    }
  }
  bool vis[9]={}; int q[9],h=0,t=0; q[t++]=0; vis[0]=true; int cnt=0;
  while(h<t){int u=q[h++];cnt++; for(int v=0;v<nc;v++) if(!vis[v]&&link[u][v]){vis[v]=true;q[t++]=v;}}
  return cnt<nc;
}
int main(int argc,char**argv){
  int maxc = (argc>1? atoi(argv[1]):4);
  int outlimit = (argc>2? atoi(argv[2]):20000000);
  int minc = (argc>3? atoi(argv[3]):1);
  string outfile = (argc>4? argv[4] : "scan9.out");
  string tsv = "/workspace/nucleus/work/projects/p-056943786827427e8709baf8c3143d70/repo/research/bd14/templates_m3_d5.tsv";
  {array<int,5>a={0,1,2,3,4}; do{P.push_back(a);}while(next_permutation(a.begin(),a.end()));}
  if(P.size()!=120) return 2;
  ifstream in(tsv); string line; getline(in,line);
  while(getline(in,line)){ if(line.empty())continue; string ds=line.substr(0,line.find('\t')); array<int,5>d; for(int k=0;k<5;k++)d[k]=ds[k]-'0'; Dset.insert(d); Dset.insert(invp(d)); }
  if(Dset.size()!=42) return 3;
  for(int i=0;i<120;i++)for(int k=0;k<120;k++){ if(i==k)continue; auto ia=invp(P[i]); array<int,5>d; for(int r=0;r<5;r++)d[r]=ia[P[k][r]]; adjm[i][k]=Dset.count(d); }
  int perm4idx[256]; fill(perm4idx,perm4idx+256,-1);
  { array<int,4> a={0,1,2,3}; int idx=0; do{int c=0; for(int k=0;k<4;k++)c=c*4+a[k]; perm4idx[c]=idx++;}while(next_permutation(a.begin(),a.end())); }
  for(int i=0;i<120;i++)for(int j=0;j<5;j++){
    int rem[4],n=0; for(int r=0;r<5;r++) if(P[i][r]!=j) rem[n++]=P[i][r]; sort(rem,rem+4);
    int code=0; for(int r=0;r<5;r++) if(P[i][r]!=j){int x=lower_bound(rem,rem+4,P[i][r])-rem; code=code*4+x;} delc[i][j]=perm4idx[code];
  }
  auto t0=chrono::steady_clock::now();
  long long residual_count=0, checked=0;
  vector<array<int,9>> samples;
  for(int c=minc;c<=maxc;c++){
    vector<array<int,4>> Cs;
    if(c==1) Cs.push_back({0,-1,-1,-1});
    else if(c==2){ for(int v=1;v<120;v++) if(adjm[0][v]) Cs.push_back({0,v,-1,-1}); }
    else if(c==3){
      for(int v=1;v<120;v++) for(int w=v+1;w<120;w++){
        bool conn=(adjm[0][v]&&(adjm[0][w]||adjm[v][w])) || (adjm[0][w]&&adjm[v][w]);
        if(conn) Cs.push_back({0,v,w,-1});
      }
    } else {
      for(int v=1;v<120;v++)for(int w=v+1;w<120;w++)for(int z=w+1;z<120;z++){
        int V[4]={0,v,w,z}; bool vis[4]={1,0,0,0}; int q[4]={0},h=0,t=1;
        while(h<t){int u=q[h++]; for(int k=0;k<4;k++) if(!vis[k]&&adjm[V[u]][V[k]]){vis[k]=1;q[t++]=k;}}
        if(t==4) Cs.push_back({0,v,w,z});
      }
    }
    cerr<<"c="<<c<<" Cs="<<Cs.size()<<"\n";
    long long cres=0; vector<array<int,9>> csamples;
    if(c==1){
      vector<int> Q1; for(int v=1;v<120;v++) if(!adjm[0][v]) Q1.push_back(v);
      int n=Q1.size();
      #pragma omp parallel
      {
        long long locres=0, locchecked=0; vector<array<int,9>> locsamples;
        #pragma omp for schedule(dynamic)
        for(int q0=0; q0<n-7; q0++){
          int q[8]; q[0]=q0;
          for(q[1]=q0+1;q[1]<n-6;q[1]++)for(q[2]=q[1]+1;q[2]<n-5;q[2]++)
          for(q[3]=q[2]+1;q[3]<n-4;q[3]++)for(q[4]=q[3]+1;q[4]<n-3;q[4]++)for(q[5]=q[4]+1;q[5]<n-2;q[5]++)
          for(q[6]=q[5]+1;q[6]<n-1;q[6]++)for(q[7]=q[6]+1;q[7]<n;q[7]++){
            array<int,9> S; S[0]=0;
            for(int k=0;k<8;k++) S[1+k]=Q1[q[k]];
            locchecked++;
            if(residual9(S)){locres++; if((int)locsamples.size()<outlimit) locsamples.push_back(S);}
          }
        }
        #pragma omp critical
        { cres+=locres; checked+=locchecked; residual_count+=locres; for(auto&x:locsamples) if((int)samples.size()<outlimit) samples.push_back(x); }
      }
      auto t1=chrono::steady_clock::now(); double sec=chrono::duration<double>(t1-t0).count();
      cerr<<"  c="<<c<<" done, local residual="<<cres<<" total_checked="<<checked<<" elapsed="<<sec<<"s\n";
      continue;
    }
    #pragma omp parallel
    {
      long long locres=0, locchecked=0; vector<array<int,9>> locsamples;
      #pragma omp for schedule(dynamic)
      for(size_t ci=0; ci<Cs.size(); ci++){
        auto C=Cs[ci]; bool inC[120]={}; for(int k=0;k<c;k++) inC[C[k]]=true;
        vector<int> Q;
        for(int v=0;v<120;v++) if(!inC[v]){
          bool ok=true; for(int k=0;k<c;k++) if(adjm[v][C[k]]){ok=false;break;}
          if(ok) Q.push_back(v);
        }
        int r=9-c; if((int)Q.size()<r) continue;
        array<int,9> S; for(int k=0;k<c;k++) S[k]=C[k];
        int n=Q.size();
        if(c==1){
          int q[8];
          for(q[0]=0;q[0]<n-7;q[0]++)for(q[1]=q[0]+1;q[1]<n-6;q[1]++)for(q[2]=q[1]+1;q[2]<n-5;q[2]++)
          for(q[3]=q[2]+1;q[3]<n-4;q[3]++)for(q[4]=q[3]+1;q[4]<n-3;q[4]++)for(q[5]=q[4]+1;q[5]<n-2;q[5]++)
          for(q[6]=q[5]+1;q[6]<n-1;q[6]++)for(q[7]=q[6]+1;q[7]<n;q[7]++){
            for(int k=0;k<8;k++) S[1+k]=Q[q[k]]; locchecked++;
            if(residual9(S)){locres++; if((int)locsamples.size()<outlimit) locsamples.push_back(S);}
          }
        } else if(c==2){
          int q[7];
          for(q[0]=0;q[0]<n-6;q[0]++)for(q[1]=q[0]+1;q[1]<n-5;q[1]++)for(q[2]=q[1]+1;q[2]<n-4;q[2]++)
          for(q[3]=q[2]+1;q[3]<n-3;q[3]++)for(q[4]=q[3]+1;q[4]<n-2;q[4]++)for(q[5]=q[4]+1;q[5]<n-1;q[5]++)
          for(q[6]=q[5]+1;q[6]<n;q[6]++){
            for(int k=0;k<7;k++) S[2+k]=Q[q[k]]; locchecked++;
            if(residual9(S)){locres++; if((int)locsamples.size()<outlimit) locsamples.push_back(S);}
          }
        } else if(c==3){
          int q[6];
          for(q[0]=0;q[0]<n-5;q[0]++)for(q[1]=q[0]+1;q[1]<n-4;q[1]++)for(q[2]=q[1]+1;q[2]<n-3;q[2]++)
          for(q[3]=q[2]+1;q[3]<n-2;q[3]++)for(q[4]=q[3]+1;q[4]<n-1;q[4]++)for(q[5]=q[4]+1;q[5]<n;q[5]++){
            for(int k=0;k<6;k++) S[3+k]=Q[q[k]]; locchecked++;
            if(residual9(S)){locres++; if((int)locsamples.size()<outlimit) locsamples.push_back(S);}
          }
        } else {
          int q[5];
          for(q[0]=0;q[0]<n-4;q[0]++)for(q[1]=q[0]+1;q[1]<n-3;q[1]++)for(q[2]=q[1]+1;q[2]<n-2;q[2]++)
          for(q[3]=q[2]+1;q[3]<n-1;q[3]++)for(q[4]=q[3]+1;q[4]<n;q[4]++){
            for(int k=0;k<5;k++) S[4+k]=Q[q[k]]; locchecked++;
            if(residual9(S)){locres++; if((int)locsamples.size()<outlimit) locsamples.push_back(S);}
          }
        }
      }
      #pragma omp critical
      { cres+=locres; checked+=locchecked; residual_count+=locres; for(auto&x:locsamples) if((int)samples.size()<outlimit) samples.push_back(x); }
    }
    auto t1=chrono::steady_clock::now(); double sec=chrono::duration<double>(t1-t0).count();
    cerr<<"  c="<<c<<" done, local residual="<<cres<<" total_checked="<<checked<<" elapsed="<<sec<<"s\n";
  }
  sort(samples.begin(), samples.end(), [&](const array<int,9>&A, const array<int,9>&B){
    for(int i=0;i<9;i++){ for(int k=0;k<5;k++){ if(P[A[i]][k]!=P[B[i]][k]) return P[A[i]][k]<P[B[i]][k]; } } return false;
  });
  samples.erase(unique(samples.begin(), samples.end(), [&](const array<int,9>&A, const array<int,9>&B){
    for(int i=0;i<9;i++)for(int k=0;k<5;k++) if(P[A[i]][k]!=P[B[i]][k]) return false;
    return true;
  }), samples.end());
  if((long long)samples.size()!=residual_count) cerr<<"WARNING sample count mismatch "<<samples.size()<<" vs "<<residual_count<<"\n";
  cout<<"checked "<<checked<<" residual "<<residual_count<<"\n";
  if(outfile!="-") {
    ofstream fout(outfile);
    for(auto&S:samples){
      for(int i=0;i<9;i++){ for(int k=0;k<5;k++) fout<<P[S[i]][k]; fout<<(i==8?'\n':' '); }
    }
  }
  return 0;
}
