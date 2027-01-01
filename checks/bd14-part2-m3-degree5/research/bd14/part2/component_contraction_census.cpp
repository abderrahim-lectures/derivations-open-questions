// Exact combinatorial census for BD-14 part 2.
// Tests a component-wise contraction criterion on every 5-element support.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <queue>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;

struct Mask {
    uint64_t lo = 0, hi = 0;
    bool get(int i) const { return i < 64 ? ((lo >> i) & 1ULL) : ((hi >> (i - 64)) & 1ULL); }
    void set(int i) { if (i < 64) lo |= 1ULL << i; else hi |= 1ULL << (i - 64); }
};

int main(int argc, char **argv) {
    const char *tsv = argc > 1 ? argv[1] : "research/bd14/templates_m3_d5.tsv";
    vector<array<int, 5>> P;
    array<int, 5> a = {0,1,2,3,4};
    do { P.push_back(a); } while (next_permutation(a.begin(), a.end()));
    if (P.size() != 120) return 2;
    set<array<int,5>> A;
    ifstream in(tsv);
    string line;
    getline(in, line);
    int rows = 0;
    while (getline(in, line)) {
        if (line.empty()) continue;
        stringstream ss(line);
        string ds; ss >> ds;
        if (ds.size() != 5) return 3;
        array<int,5> d{};
        for (int k=0;k<5;++k) d[k]=ds[k]-'0';
        A.insert(d); ++rows;
    }
    if (rows != 38) return 4;
    for (auto d : vector<array<int,5>>(A.begin(), A.end())) {
        array<int,5> inv{};
        for (int k=0;k<5;++k) inv[d[k]]=k;
        A.insert(inv);
    }
    if (A.size() != 42) return 5;
    Mask adj[120];
    for (int i=0;i<120;++i) for (int k=0;k<120;++k) if (i!=k) {
        int inv[5];
        for (int r=0;r<5;++r) inv[P[i][r]]=r;
        array<int,5> d{};
        for (int r=0;r<5;++r) d[r]=inv[P[k][r]];
        if (A.count(d)) adj[i].set(k);
    }
    int delcode[120][5];
    for (int i=0;i<120;++i) for (int j=0;j<5;++j) {
        int code=0;
        for (int r=0;r<5;++r) {
            int x=P[i][r];
            if (x==j) continue;
            code=code*5+x;
        }
        delcode[i][j]=code;
    }

    auto word_string = [&](const array<int,5>& p) {
        string s;
        for (int k=0;k<5;++k) s += char('0'+p[k]);
        return s;
    };

    auto connected = [&](const array<int,5>& S) {
        bool seen[5]={}; int stack[5], top=0, count=0;
        stack[top++]=0; seen[0]=true;
        while (top) {
            int ii=stack[--top]; ++count;
            for (int k=1;k<5;++k) if (!seen[k] && adj[S[ii]].get(S[k])) {
                seen[k]=true; stack[top++]=k;
            }
        }
        return count==5;
    };
    auto injective = [&](const array<int,5>& S) {
        for (int j=0;j<5;++j) {
            bool ok=true;
            for (int x=0;x<5 && ok;++x) for (int y=x+1;y<5;++y)
                if (delcode[S[x]][j]==delcode[S[y]][j]) {ok=false;break;}
            if (ok) return true;
        }
        return false;
    };
    // Returns true when some D_j separates pair components and every component
    // has a singleton deletion fiber.  This is the new sufficient criterion.
    auto component_good = [&](const array<int,5>& S, int& witness_j, ofstream* cert) {
        int comp[5]; fill(comp,comp+5,-1);
        int nc=0;
        for (int i=0;i<5;++i) if (comp[i]<0) {
            int stack[5],top=0; stack[top++]=i; comp[i]=nc;
            while (top) {
                int ii=stack[--top];
                for (int k=0;k<5;++k) if (comp[k]<0 && adj[S[ii]].get(S[k])) {
                    comp[k]=nc; stack[top++]=k;
                }
            }
            ++nc;
        }
        for (int j=0;j<5;++j) {
            bool ok=true;
            // No deletion fiber may mix two pair components.
            for (int x=0;x<5 && ok;++x) for (int y=x+1;y<5;++y)
                if (comp[x]!=comp[y] && delcode[S[x]][j]==delcode[S[y]][j]) {ok=false;break;}
            if (!ok) continue;
            // Every component needs a fiber containing just one supported word.
            for (int c=0;c<nc && ok;++c) {
                bool singleton=false;
                for (int x=0;x<5 && !singleton;++x) if (comp[x]==c) {
                    bool unique=true;
                    for (int y=0;y<5;++y) if (y!=x && delcode[S[x]][j]==delcode[S[y]][j]) {
                        unique=false; break;
                    }
                    if (unique) singleton=true;
                }
                if (!singleton) ok=false;
            }
            if (ok) {
                witness_j=j;
                if (cert) {
                    for (int i=0;i<5;++i) {
                        if (i) *cert << ',';
                        *cert << word_string(P[S[i]]);
                    }
                    *cert << '\t' << j << '\t';
                    for (int i=0;i<5;++i) {
                        if (i) *cert << ',';
                        *cert << comp[i];
                    }
                    *cert << '\t';
                    for (int c=0;c<nc;++c) {
                        if (c) *cert << ',';
                        bool first=true;
                        for (int x=0;x<5;++x) if (comp[x]==c) {
                            bool unique=true;
                            for (int y=0;y<5;++y) if (y!=x && delcode[S[x]][j]==delcode[S[y]][j]) {
                                unique=false; break;
                            }
                            if (unique) {
                                if (!first) *cert << '+';
                                *cert << word_string(P[S[x]]);
                                first=false;
                            }
                        }
                    }
                    *cert << '\n';
                }
                return true;
            }
        }
        return false;
    };

    ofstream cert;
    ofstream* certp=nullptr;
    if (argc>2) {
        cert.open(argv[2]);
        if (!cert) return 6;
        certp=&cert;
    }

    uint64_t total=0, old_uncovered=0, new_uncovered=0, new_covered=0;
    int shown=0;
    array<int,5> S;
    for (int b0=0;b0<116;++b0)
    for (int b1=b0+1;b1<117;++b1)
    for (int b2=b1+1;b2<118;++b2)
    for (int b3=b2+1;b3<119;++b3)
    for (int b4=b3+1;b4<120;++b4) {
        S={b0,b1,b2,b3,b4}; ++total;
        if (connected(S) || injective(S)) continue;
        ++old_uncovered;
        int j=-1;
        if (component_good(S,j,certp)) {
            ++new_covered;
        } else {
            ++new_uncovered;
            if (shown<10) {
                ++shown;
                cout << "NEW-UNCOVERED";
                for (int i=0;i<5;++i) {
                    cout << ' ';
                    for (int k=0;k<5;++k) cout << P[S[i]][k];
                }
                cout << '\n';
            }
        }
    }
    cout << "total 5-supports: " << total << '\n';
    cout << "old uncovered (disconnected and no injective D_j): " << old_uncovered << '\n';
    cout << "covered by component-wise contraction criterion: " << new_covered << '\n';
    cout << "remaining after component-wise criterion: " << new_uncovered << '\n';
    if (certp) {
        cert.close();
        cout << "component certificates written: " << new_covered << '\n';
    }
    return new_uncovered ? 1 : 0;
}
