#include <bits/stdc++.h>
using namespace std;
// A10 monomial algebra over F2, basis words indices 0..9
string W[10] = {"1","x","y","xx","xy","yx","yy","xyx","yxy","xyxy"};
int prodidx[10][10];
int d=10;

int mul_elem(int a, int b){
    int r=0;
    for(int i=0;i<d;i++) if((a>>i)&1)
        for(int j=0;j<d;j++) if((b>>j)&1)
            if(prodidx[i][j]>=0) r ^= (1<<prodidx[i][j]);
    return r;
}
// rref basis over F2 represented vector of masks, canonical reduced (each pivot unique)
vector<int> rref(vector<int> rows){
    // Gaussian elimination by highest bit? choose lowest bit pivot
    vector<int> piv(10,0); // piv[bit]
    for(int x: rows){
        while(x){
            int b=__builtin_ctz(x);
            if(piv[b]) x ^= piv[b];
            else { piv[b]=x; break; }
        }
    }
    // reduce to canonical: eliminate bit b from others
    for(int b=0;b<10;b++) if(piv[b]){
        for(int c=0;c<10;c++) if(c!=b && piv[c] && ((piv[c]>>b)&1)) piv[c]^=piv[b];
    }
    vector<int> out;
    for(int b=0;b<10;b++) if(piv[b]) out.push_back(piv[b]);
    sort(out.begin(),out.end());
    return out;
}
bool inspan(const vector<int>& B, int v){
    for(int b:B){
        int p=__builtin_ctz(b);
        if((v>>p)&1) v^=b;
    }
    return v==0;
}
vector<int> closure(vector<int> gens){
    auto B=rref(gens);
    while(true){
        vector<int> rows=B;
        int r=B.size();
        for(int i=0;i<r;i++) for(int j=0;j<r;j++) rows.push_back(mul_elem(B[i],B[j]));
        auto NB=rref(rows);
        if(NB.size()==B.size()) return B;
        B=NB;
    }
}
// canonical key: bitmask of basis vectors? vector sorted
using Key=string;
Key keyof(const vector<int>& B){
    Key k; k.resize(B.size()*2);
    for(size_t i=0;i<B.size();i++){ k[2*i]=char(B[i]&255); k[2*i+1]=char(B[i]>>8); }
    return k;
}
bool has_inf(const vector<int>& B){
    int r=B.size(); if(r==0) return false;
    int N=1<<r;
    // enumerate elements as combinations of B; find S span and commutators
    // build mapping element -> index vector? just enumerate coordinates
    // compute span S via rref masks
    vector<int> Srows;
    // precompute multiplication table in basis B coordinates: mulB[i][j] mask in ambient
    int mulB[10][10];
    int elem[1<<9];
    for(int a=0;a<N;a++){
        int v=0;
        for(int i=0;i<r;i++) if((a>>i)&1) v ^= B[i];
        elem[a]=v;
    }
    // map ambient element in B to coordinate mask
    unordered_map<int,int> coords;
    for(int a=0;a<N;a++) coords[elem[a]]=a;
    for(int a=0;a<N;a++){
        int v=elem[a];
        int sq=mul_elem(v,v);
        if(sq==0) Srows.push_back(v);
    }
    auto SB=rref(Srows);
    // commutators basis: [B_i,B_j]
    vector<int> comm;
    for(int i=0;i<r;i++) for(int j=i+1;j<r;j++){
        int c=mul_elem(B[i],B[j]) ^ mul_elem(B[j],B[i]);
        if(c) comm.push_back(c);
    }
    if(comm.empty()) return false;
    auto CB=rref(comm);
    // check if CB subset span SB
    for(int c:CB) if(!inspan(SB,c)) return true;
    return false;
}
int main(){
    // build prodidx
    for(int i=0;i<10;i++)for(int j=0;j<10;j++){
        prodidx[i][j]=-1;
        string s=W[i]+W[j];
        for(int k=0;k<10;k++) if(W[k]==s) prodidx[i][j]=k;
    }
    unordered_set<Key> seen_nonunital, seen_unital;
    int total=0, infcnt=0;
    // iterate all nonzero vectors x,y in span of x,y,... (all 10-bit masks)
    for(int x=1;x<(1<<10);x++){
        // skip if x == 0
        for(int y=x+1;y<(1<<10);y++){
            // nonunital closure
            auto B=closure({x,y});
            Key k=keyof(B);
            if(!seen_nonunital.count(k)){
                seen_nonunital.insert(k);
                if((int)B.size()<=8){
                    if(has_inf(B)){
                        infcnt++;
                        cout<<"INF nonunital dim "<<B.size()<<" basis";
                        for(int b:B) cout<<" "<<b;
                        cout<<"\n";
                    }
                }
            }
            // unital closure
            auto B1=closure({1,x,y});
            Key k1=keyof(B1);
            if(!seen_unital.count(k1)){
                seen_unital.insert(k1);
                if((int)B1.size()<=9){
                    if(has_inf(B1)){
                        infcnt++;
                        cout<<"INF unital dim "<<B1.size()<<" basis";
                        for(int b:B1) cout<<" "<<b;
                        cout<<"\n";
                    }
                }
            }
            total++;
            if(total%200000==0) cerr<<"pairs "<<total<<" nonu "<<seen_nonunital.size()<<" unital "<<seen_unital.size()<<endl;
        }
    }
    cout<<"DONE pairs="<<total<<" nonunital_subalgebras="<<seen_nonunital.size()<<" unital_subalgebras="<<seen_unital.size()<<" inf="<<infcnt<<"\n";
    return 0;
}
