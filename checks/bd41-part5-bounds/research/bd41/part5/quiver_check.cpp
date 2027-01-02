#include <bits/stdc++.h>
using namespace std;

// Q vertices 0..4, arrows a,b,c,d,z.
// radical paths order: a,b,c,d,z,ab,az,bc,cd,zd,abc,azd,bcd,abcd
int main(int argc, char** argv){
  int p = argc>1 ? atoi(argv[1]) : 3;
  int r = 14;
  long long N = 1; for(int i=0;i<r;i++) N*=p;
  // factors for each output path index k (0-based in radical order)
  vector<vector<pair<int,int>>> fac(r);
  auto pos=[&](string nm){ vector<string> names={"a","b","c","d","z","ab","az","bc","cd","zd","abc","azd","bcd","abcd"}; for(int i=0;i<r;i++) if(names[i]==nm) return i; return -1; };
  auto add=[&](string out, string x, string y){ fac[pos(out)].push_back({pos(x),pos(y)}); };
  add("ab","a","b"); add("az","a","z"); add("bc","b","c"); add("cd","c","d"); add("zd","z","d");
  add("abc","ab","c"); add("abc","a","bc");
  add("azd","az","d"); add("azd","a","zd");
  add("bcd","bc","d"); add("bcd","b","cd");
  add("abcd","abc","d"); add("abcd","ab","cd"); add("abcd","a","bcd");
  vector<uint8_t> isS(N,0);
  vector<int> digits(r);
  vector<int> Slist;
  for(long long idx=0; idx<N; idx++){
    long long t=idx;
    for(int i=0;i<r;i++){ digits[i]=t%p; t/=p; }
    bool ok=true;
    for(int k=5;k<r && ok;k++){
      if(fac[k].empty()) continue;
      int acc=0;
      for(auto &pr: fac[k]) acc = (acc + digits[pr.first]*digits[pr.second]) % p;
      if(acc!=0) ok=false;
    }
    if(ok){ isS[idx]=1; Slist.push_back((int)idx); }
  }
  cout << "p="<<p<<" r="<<r<<" N="<<N<<" |S|="<<Slist.size()<<"\n";
  // candidate x digits
  // U=e1+c+d, V=e3+a+b+z; [U,V] = -a+b+c-d+z-bc-zd (mod 3: 2,1,1,2,1,0,0,2,0,2,0,0,0,0)
  vector<int> x(r,0);
  if(p==3){ vector<int> d={2,1,1,2,1,0,0,2,0,2,0,0,0,0}; x=d; }
  else if(p==2){ vector<int> d={1,1,1,1,1,0,0,1,0,1,0,0,0,0}; x=d; }
  else { // generic target maybe print only
    cout<<"no candidate for p="<<p<<"\n"; return 0;
  }
  long long xidx=0, pwx=1;
  for(int i=0;i<r;i++){ xidx += (long long)x[i]*pwx; pwx*=p; }
  cout<<"x idx="<<xidx<<" isS(x)="<<(int)isS[xidx]<<"\n";
  // check x in S+S: for s in S, x-s mod p is S?
  long long coveredCount=0;
  long long firsts=-1;
  for(int s: Slist){
    // decode s, compute x-s
    long long ss=s; long long idx=0, pw=1;
    for(int i=0;i<r;i++){ int ds=ss%p; ss/=p; int d=(x[i]-ds)%p; if(d<0)d+=p; idx += (long long)d*pw; pw*=p; }
    if(isS[idx]){ coveredCount++; if(firsts<0) firsts=s; }
  }
  cout<<"x in S+S? "<<(coveredCount>0)<<" #representations(s,x-s) count="<<coveredCount;
  if(firsts>=0) cout<<" first s="<<firsts;
  cout<<"\n";
  // count missing over all J exact: loop m, check any s in list? expensive N*S; use convolution instead not here.
  return 0;
}
