// Exact check all 318 six-point posets over F3:
// is every radical element a sum of <=2 square-zero elements?
// Ternary DFT over (Z/3)^m modulo P=1000000009 (P=1 mod3, P>3^15), exact.
#include <bits/stdc++.h>
using namespace std;
using int64 = long long;
const int64 P = 1000000009LL;
int64 modpow(int64 a,int64 e){int64 r=1;while(e){if(e&1)r=(__int128)r*a%P;a=(__int128)a*a%P;e>>=1;}return r;}
int main(){
  ifstream in("posets6.txt");
  int np; in>>np;
  vector<vector<pair<int,int>>> posets(np);
  for(int k=0;k<np;k++){
    int m; in>>m; posets[k].resize(m);
    for(int i=0;i<m;i++) in>>posets[k][i].first>>posets[k][i].second;
    sort(posets[k].begin(),posets[k].end());
  }
  int64 omega=modpow(2,(P-1)/3);
  int64 omega2=(__int128)omega*omega%P;
  int64 inv3=modpow(3,P-2);
  long long total_missing=0; int bad_count=0;
  vector<int> coef(15);
  ofstream out("posets6_f3_results.txt");
  for(int k=0;k<np;k++){
    auto rel=posets[k]; int m=rel.size();
    map<pair<int,int>,int> idx; for(int a=0;a<m;a++) idx[rel[a]]=a;
    vector<array<int,3>> prods;
    for(int a=0;a<m;a++) for(int b=0;b<m;b++) if(rel[a].second==rel[b].first){
      auto it=idx.find({rel[a].first,rel[b].second});
      if(it==idx.end()){ cerr<<"nontransitive poset "<<k<<"\n"; return 2; }
      prods.push_back({a,b,it->second});
    }
    long long Nll=1; for(int i=0;i<m;i++) Nll*=3;
    int N=(int)Nll;
    vector<int64> a(N,0);
    long long nS=0;
    for(int x=0;x<N;x++){
      int t=x; for(int b=0;b<m;b++){coef[b]=t%3;t/=3;}
      // sq[c] mod 3
      int sq[15]={0};
      for(auto &pr:prods){ sq[pr[2]] += coef[pr[0]]*coef[pr[1]]; }
      bool ok=true;
      for(int c=0;c<m;c++) if(sq[c]%3!=0){ok=false;break;}
      if(ok){a[x]=1;nS++;}
    }
    // forward ternary DFT
    long long stride=1;
    for(int b=0;b<m;b++){
      long long block=stride*3;
      for(long long base=0;base<N;base+=block){
        for(long long off=0;off<stride;off++){
          int64 x0=a[base+off], x1=a[base+stride+off], x2=a[base+2*stride+off];
          int64 y0=(x0+x1+x2)%P;
          int64 y1=(x0+(__int128)omega*x1+(__int128)omega2*x2)%P;
          int64 y2=(x0+(__int128)omega2*x1+(__int128)omega*x2)%P;
          a[base+off]=y0;a[base+stride+off]=y1;a[base+2*stride+off]=y2;
        }
      }
      stride*=3;
    }
    for(int i=0;i<N;i++) a[i]=(__int128)a[i]*a[i]%P;
    // inverse
    stride=1;
    for(int b=0;b<m;b++){
      long long block=stride*3;
      for(long long base=0;base<N;base+=block){
        for(long long off=0;off<stride;off++){
          int64 x0=a[base+off], x1=a[base+stride+off], x2=a[base+2*stride+off];
          int64 y0=(x0+x1+x2)%P*inv3%P;
          int64 y1=(x0+(__int128)omega2*x1+(__int128)omega*x2)%P*inv3%P;
          int64 y2=(x0+(__int128)omega*x1+(__int128)omega2*x2)%P*inv3%P;
          a[base+off]=y0;a[base+stride+off]=y1;a[base+2*stride+off]=y2;
        }
      }
      stride*=3;
    }
    long long covered=0,missing=0; int firstmiss=-1;
    for(int i=0;i<N;i++){ if(a[i]%P!=0) covered++; else { missing++; if(firstmiss<0) firstmiss=i; } }
    out<<k<<" m="<<m<<" nS="<<nS<<" N="<<N<<" covered="<<covered<<" missing="<<missing<<" firstmiss="<<firstmiss<<"\n";
    if(k%20==0 || missing>0) cerr<<"poset "<<k<<" m="<<m<<" nS="<<nS<<" missing="<<missing<<" t?\n";
    total_missing+=missing; if(missing>0) bad_count++;
  }
  cerr<<"DONE posets="<<np<<" bad="<<bad_count<<" total_missing="<<total_missing<<"\n";
  return 0;
}
