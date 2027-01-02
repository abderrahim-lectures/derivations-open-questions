#include <bits/stdc++.h>
using namespace std;
using int64 = long long;
const int64 P = 1000000021LL; // prime, P = 1 mod 5, P > |S| = 65625 (max convolution coefficient)
int64 modpow(int64 a, int64 e) { int64 r=1; while(e){ if(e&1) r=(__int128)r*a%P; a=(__int128)a*a%P; e>>=1;} return r; }
int main(){
 const int p=5, n=5; vector<pair<int,int>> pairs; int idx[6][6]; memset(idx,-1,sizeof(idx));
 for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){ idx[i][j]=pairs.size(); pairs.push_back({i,j}); }
 int d=pairs.size(); long long N=1; for(int i=0;i<d;i++) N*=p; const int NN=(int)N;
 // find primitive 5th root
 int64 omega=1;
 for(int64 g=2;;g++){ int64 w=modpow(g,(P-1)/5); if(w!=1){omega=w;break;} }
 int64 omega2=(__int128)omega*omega%P, omega3=(__int128)omega2*omega%P, omega4=(__int128)omega2*omega2%P;
 vector<int64> a(NN,0);
 vector<int> coef(d);
 long long nS=0;
 for(long long x=0;x<N;x++){
   long long t=x; for(int b=0;b<d;b++){coef[b]=t%p;t/=p;}
   bool ok=true;
   for(int i=0;i<n&&ok;i++) for(int j=i+1;j<n&&ok;j++){
     long long s=0; for(int k=i+1;k<j;k++) s+=(long long)coef[idx[i][k]]*coef[idx[k][j]];
     if(s%p!=0) ok=false;
   }
   if(ok){ a[x]=1; nS++; }
 }
 cerr<<"|S|="<<nS<<"\n";
 auto transform=[&](vector<int64>& v,int64 root[5]){
   long long stride=1;
   for(int b=0;b<d;b++){
     long long block=stride*5;
     for(long long base=0;base<NN;base+=block) for(long long off=0;off<stride;off++){
       int64 x0=v[base+off], x1=v[base+stride+off], x2=v[base+2*stride+off], x3=v[base+3*stride+off], x4=v[base+4*stride+off];
       int64 y[5];
       int64 xs[5]={x0,x1,x2,x3,x4};
       for(int q=0;q<5;q++){
         __int128 s=0;
         for(int j=0;j<5;j++){
           int64 rpow=1; int e=(q*j)%5;
           if(e==0) rpow=1; else if(e==1) rpow=root[1]; else if(e==2) rpow=root[2]; else if(e==3) rpow=root[3]; else rpow=root[4];
           s += (__int128)xs[j]*rpow;
         }
         y[q]=(long long)(s%P);
       }
       v[base+off]=y[0]; v[base+stride+off]=y[1]; v[base+2*stride+off]=y[2]; v[base+3*stride+off]=y[3]; v[base+4*stride+off]=y[4];
     }
     stride*=5;
   }
 };
 int64 root[5]={1,omega,omega2,omega3,omega4};
 int64 iroot[5]={1,omega4,omega3,omega2,omega};
 transform(a,root);
 for(int i=0;i<NN;i++) a[i]=(__int128)a[i]*a[i]%P;
 transform(a,iroot);
 int64 invN=modpow(NN,P-2);
 long long covered=0, missing=0; long long first=-1;
 for(int i=0;i<NN;i++){
   int64 val=(__int128)a[i]*invN%P;
   if(val!=0) covered++; else {missing++; if(first<0)first=i;}
 }
 cout<<"p=5 n=5 |S|="<<nS<<" |S+S|="<<covered<<" missing="<<missing<<" first="<<first<<"\n";
 return 0;
}
