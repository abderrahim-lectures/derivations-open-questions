// Exact exhaustive census of maximal singular subspaces of M_3(F_2).
// Bit 3*i+j of a 9-bit integer stores the (i,j) entry. Every singular subspace is
// generated once by a canonical RREF recursion; duplicates at leaves are removed
// by their canonical RREF key. det_poly_zero decides whether det(sum t_i A_i) is
// the zero polynomial over F_2 (geometric singularity).

#include <bits/stdc++.h>
using namespace std;
bool sing[512];
int rank3(int v){
    int a[3][3];
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)a[i][j]=(v>>(3*i+j))&1;
    int r=0;
    for(int c=0;c<3;c++){
        int p=-1; for(int i=r;i<3;i++) if(a[i][c]){p=i;break;}
        if(p<0) continue;
        if(p!=r) for(int j=0;j<3;j++) swap(a[p][j],a[r][j]);
        for(int i=0;i<3;i++) if(i!=r && a[i][c]) for(int j=0;j<3;j++) a[i][j]^=a[r][j];
        r++;
    }
    return r;
}
// polynomial in k<=6 vars degree<=3 over F2: map exponent encoded base4 (2 bits per var) to coeff bit; use uint32 key
typedef unordered_map<uint32_t,int> Poly;
Poly mul_linear(const Poly& p, int linmask, int k){
    // lin = sum_{i bit in linmask} t_i
    Poly res;
    for(auto &pr:p){
        uint32_t key=pr.first; int c=pr.second;
        for(int i=0;i<k;i++) if((linmask>>i)&1){
            int exp=(key>>(2*i))&3; if(exp>=3) continue; // degree could exceed3; skip if >3
            uint32_t nk=key+(1u<<(2*i));
            // check total degree? entries degree1; product of 3 linears degree<=3 automatically if we only start deg0 and multiply 3 times
            res[nk]^=c;
        }
    }
    // remove zeros
    for(auto it=res.begin();it!=res.end();) if(it->second==0) it=res.erase(it); else ++it;
    return res;
}
bool det_poly_zero(const vector<int>& rows){
    int k=rows.size();
    // matrix entries are linear forms in t_i: entry (r,c) bit i = coefficient from row i at position (3r+c)
    // det = sum over perms sigma product_r L_{r,sigma(r)} (sign ignored mod2)
    int perms[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    Poly sum;
    for(auto &perm:perms){
        Poly prod; prod[0]=1;
        for(int r=0;r<3;r++){
            int pos=3*r+perm[r];
            int lin=0; for(int i=0;i<k;i++) if((rows[i]>>pos)&1) lin|=1<<i;
            prod=mul_linear(prod,lin,k);
            if(prod.empty()) break;
        }
        for(auto &pr:prod) sum[pr.first]^=pr.second;
    }
    for(auto &pr:sum) if(pr.second) return false;
    return true;
}
unordered_map<unsigned long long,int> maxkeys; long long dupcnt=0;
long long nodes=0;
long long node_dim[10]={0};
long long max_geo[10][2]={{0}};
bool any_extension(const vector<int>& rows,const vector<int>& els){
    bool isp[9]={false};
    for(int row:rows) isp[__builtin_ctz(row)]=true;
    for(int p=0;p<9;p++) if(!isp[p]){
        vector<int> freecols;
        for(int j=p+1;j<9;j++) if(!isp[j]) freecols.push_back(j);
        int k=freecols.size();
        for(int mask=0;mask<(1<<k);mask++){
            int w=1<<p;
            for(int idx=0;idx<k;idx++) if((mask>>idx)&1) w|=1<<freecols[idx];
            bool ok=true;
            for(int s:els) if(!sing[w^s]){ok=false;break;}
            if(ok) return true;
        }
    }
    return false;
}
void dfs(const vector<int>& rows, const vector<int>& els){
    nodes++; node_dim[rows.size()]++;
    int last=-1; bool isp[9]={false};
    for(int row:rows){int p=__builtin_ctz(row); isp[p]=true; last=max(last,p);}
    bool had_child=false;
    for(int p=last+1;p<9;p++){
        vector<int> freecols;
        for(int j=p+1;j<9;j++) if(!isp[j]) freecols.push_back(j);
        int k=freecols.size();
        for(int mask=0;mask<(1<<k);mask++){
            int v=1<<p;
            for(int idx=0;idx<k;idx++) if((mask>>idx)&1) v|=1<<freecols[idx];
            bool ok=true;
            for(int s:els) if(!sing[v^s]){ok=false;break;}
            if(!ok) continue;
            had_child=true;
            vector<int> nrows;
            for(int row:rows){ if((row>>p)&1) nrows.push_back(row^v); else nrows.push_back(row);}
            nrows.push_back(v);
            sort(nrows.begin(),nrows.end(),[](int a,int b){return __builtin_ctz(a)<__builtin_ctz(b);});
            vector<int> nels; nels.reserve(2*els.size());
            for(int s:els) nels.push_back(s);
            for(int s:els) nels.push_back(v^s);
            dfs(nrows,nels);
        }
    }
    if(!had_child){
        if(!any_extension(rows,els)){
            unsigned long long key=0; int sh=0;
            for(int row:rows){ key |= ((unsigned long long)row)<<sh; sh+=9; }
            if(maxkeys.find(key)==maxkeys.end()){ int d=rows.size(); bool g=det_poly_zero(rows); maxkeys[key]=(int)g; max_geo[d][g?1:0]++; } else dupcnt++;
        }
    }
}
int main(){
    for(int v=0;v<512;v++) sing[v]=(rank3(v)<3);
    vector<int> empty; vector<int> el={0};
    dfs(empty,el);
    cerr<<"nodes "<<nodes<<" unique_max "<<maxkeys.size()<<" dup "<<dupcnt<<"\n";
    cout<<"singular subspaces by dim:";
    for(int d=0;d<=9;d++) cout<<" "<<d<<":"<<node_dim[d]; cout<<"\n";
    cout<<"maximal by dim and geometric(1)/non(0):\n";
    for(int d=0;d<=9;d++) if(max_geo[d][0]+max_geo[d][1]) cout<<"dim "<<d<<": total "<<max_geo[d][0]+max_geo[d][1]<<" non_geo "<<max_geo[d][0]<<" geo "<<max_geo[d][1]<<"\n";
    { ofstream fout("f2_max_spaces.txt");
      vector<pair<unsigned long long,int>> v(maxkeys.begin(),maxkeys.end());
      sort(v.begin(),v.end());
      for(auto &pr:v) fout<<hex<<pr.first<<dec<<" "<<pr.second<<"\n";
    }
}
