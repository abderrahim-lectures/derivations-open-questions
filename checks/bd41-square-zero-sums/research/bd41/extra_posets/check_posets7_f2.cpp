// Exact F2 check for all 207 seven-point posets containing a 5-chain.
// XOR convolution via FWT modulo P=1000000009; counts <= |S| <= 2^21 < P, exact.
#include <bits/stdc++.h>
using namespace std;
using int64 = long long;
const int64 P = 1000000009LL;
int64 modpow(int64 a,int64 e){int64 r=1;while(e){if(e&1)r=r*a%P;a=a*a%P;e>>=1;}return r;}
inline int64 addm(int64 a,int64 b){a+=b;if(a>=P)a-=P;return a;}
inline int64 subm(int64 a,int64 b){a-=b;if(a<0)a+=P;return a;}
void fwt(vector<int64>& a,bool inv){
  int N=a.size();
  for(int h=1;h<N;h<<=1){
    for(int i=0;i<N;i+=2*h){
      for(int j=0;j<h;j++){
        int64 x=a[i+j], y=a[i+j+h];
        a[i+j]=addm(x,y);
        a[i+j+h]=subm(x,y);
      }
    }
  }
  if(inv){
    int64 invN=modpow(N,P-2);
    for(auto &x:a) x=x*invN%P;
  }
}
int main(){
  ifstream in("posets7_height5.txt");
  int np; in>>np;
  vector<vector<pair<int,int>>> posets(np);
  for(int k=0;k<np;k++){
    int m; in>>m; posets[k].resize(m);
    for(int i=0;i<m;i++) in>>posets[k][i].first>>posets[k][i].second;
    sort(posets[k].begin(),posets[k].end());
  }
  long long total_missing=0; int bad=0;
  ofstream out("posets7_height5_f2_results.txt");
  for(int k=0;k<np;k++){
    auto rel=posets[k]; int m=rel.size();
    map<pair<int,int>,int> idx; for(int a=0;a<m;a++) idx[rel[a]]=a;
    vector<array<int,3>> prods;
    for(int a=0;a<m;a++) for(int b=0;b<m;b++) if(rel[a].second==rel[b].first){
      auto it=idx.find({rel[a].first,rel[b].second});
      if(it==idx.end()){ cerr<<"nontransitive\n"; return 2; }
      prods.push_back({a,b,it->second});
    }
    int N=1<<m;
    vector<int64> a(N,0);
    long long nS=0;
    for(int x=0;x<N;x++){
      uint32_t sq=0;
      for(auto &pr:prods){
        if( ((x>>pr[0])&1) && ((x>>pr[1])&1) ) sq ^= (1u<<pr[2]);
      }
      if(sq==0){ a[x]=1; nS++; }
    }
    fwt(a,false);
    for(int i=0;i<N;i++) a[i]=a[i]*a[i]%P;
    fwt(a,true);
    long long covered=0,missing=0; int firstmiss=-1;
    for(int i=0;i<N;i++){ if(a[i]%P!=0) covered++; else { missing++; if(firstmiss<0) firstmiss=i; } }
    out<<k<<" m="<<m<<" nS="<<nS<<" N="<<N<<" covered="<<covered<<" missing="<<missing<<" firstmiss="<<firstmiss<<"\n";
    if(k%20==0 || missing>0) cerr<<"poset "<<k<<" m="<<m<<" nS="<<nS<<" missing="<<missing<<"\n";
    total_missing+=missing; if(missing>0) bad++;
  }
  cerr<<"DONE posets="<<np<<" bad="<<bad<<" total_missing="<<total_missing<<"\n";
  return 0;
}
