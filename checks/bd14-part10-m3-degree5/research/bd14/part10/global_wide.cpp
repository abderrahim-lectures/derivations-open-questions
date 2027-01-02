// Exhaustive exact one-sided affine/common-line bridge search.
// For every ordered pair of matrix-unit slices differing in one flex
// coordinate, records one representative whenever one slice has a unique
// nonzero C-word of unit E and every nonzero C-word on the other slice is
// also E; the core-word nonzero masks on both slices are emitted as exact
// masks for subset matching.  Integer matrix units only.
#include <bits/stdc++.h>
using namespace std;
static int mul_unit(int a,int b){if(a<0||b<0)return -1;int r=a/3,c=a%3,s=b/3,t=b%3;return c==s?3*r+t:-1;}
int main(int argc,char**argv){
 if(argc<4){cerr<<"usage: C_file core_file maxout\n";return 2;}
 auto readv=[](const string&p){ifstream in(p);vector<int>v;int x;while(in>>x)v.push_back(x);return v;};
 vector<int> C=readv(argv[1]), core=readv(argv[2]); int maxout=stoi(argv[3]);
 const int N=120; vector<array<int,5>> perms; array<int,5> p{0,1,2,3,4}; do{perms.push_back(p);}while(next_permutation(p.begin(),p.end()));
 const int A=59049; vector<array<signed char,N>> ev(A); array<int,5> u{};
 for(int code=0;code<A;code++){int q=code;for(int k=0;k<5;k++){u[k]=q%9;q/=9;}for(int w=0;w<N;w++){int cur=-2;for(int k=0;k<5;k++){int un=u[(int)perms[w][k]];cur=(cur==-2?un:mul_unit(cur,un));if(cur==-1)break;}ev[code][w]=(signed char)cur;}}
 auto code_of=[&](const array<int,5>&a){int c=0,m=1;for(int k=0;k<5;k++){c+=a[k]*m;m*=9;}return c;};
 set<string> seen; vector<string> out;
 for(int j=0;j<5;j++){
  array<int,5> base{};
  for(int other=0;other<6561;other++){int q=other;for(int k=0;k<5;k++)if(k!=j){base[k]=q%9;q/=9;}
   for(int a=0;a<9;a++)for(int b=0;b<9;b++){if(a==b)continue;array<int,5> ua=base,ub=base;ua[j]=a;ub[j]=b;int ca=code_of(ua),cb=code_of(ub);
    vector<pair<int,int>> CA,CB,TA,TB;
    for(int w:C){int va=ev[ca][w],vb=ev[cb][w];if(va>=0)CA.push_back({w,va});if(vb>=0)CB.push_back({w,vb});}
    for(int w:core){int va=ev[ca][w],vb=ev[cb][w];if(va>=0)TA.push_back({w,va});if(vb>=0)TB.push_back({w,vb});}
    for(int which=0;which<2;which++){
      auto &P=(which==0?CA:CB), &M=(which==0?CB:CA), &PT=(which==0?TA:TB), &MT=(which==0?TB:TA);
      if(P.size()!=1)continue;
      int cw=P[0].first,E=P[0].second; bool ok=true; for(auto [w,e]:M)if(e!=E){ok=false;break;} if(!ok)continue;
      if(MT.empty())continue;
      stringstream key;
      key<<"k="<<cw<<","<<E<<"|";
      for(auto [w,e]:PT)key<<w<<",";
      key<<"|";
      for(auto [w,e]:MT)key<<w<<":"<<e<<",";
      string kk=key.str();
      if(!seen.insert(kk).second)continue;
      const auto &pure=(which==0?ua:ub), &mixed=(which==0?ub:ua);
      stringstream ss;
      ss<<"CAND j="<<j<<" E="<<E<<" cw="<<cw<<" pure=";
      for(int k=0;k<5;k++){if(k)ss<<",";ss<<pure[k];}
      ss<<" mixed=";
      for(int k=0;k<5;k++){if(k)ss<<",";ss<<mixed[k];}
      ss<<" CA=";
      for(size_t z=0;z<PT.size();z++){if(z)ss<<",";ss<<PT[z].first;}
      ss<<" CB=";
      for(size_t z=0;z<MT.size();z++){if(z)ss<<",";ss<<MT[z].first<<":"<<MT[z].second;}
      out.push_back(ss.str()); if((int)out.size()>=maxout)goto done;
    }
   }
  }
 }
done:
 cerr<<"unique candidates "<<out.size()<<"\n";
 for(auto&s:out)cout<<s<<"\n";
 return 0;
}
