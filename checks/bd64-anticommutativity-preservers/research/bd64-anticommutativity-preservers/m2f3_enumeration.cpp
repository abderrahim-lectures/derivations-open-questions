// Exact enumeration of all additive maps M_2(F_3) -> M_2(F_3)
// satisfying x o y = 0 => T(x) o T(y) = 0, where x o y = xy + yx.
// Every additive map of the elementary abelian 3-group M_2(F_3) is F_3-linear,
// hence determined by the four images of the standard matrix-unit basis.
// No floating point and no randomness are used.
#include <bits/stdc++.h>
using namespace std;

int main() {
    constexpr int P = 3;
    constexpr int N = 81; // 3^4 elements of M_2(F_3)
    static int add[N][N], jor[N][N];
    static int el[N][4];

    for (int v = 0; v < N; ++v) {
        int x = v;
        for (int k = 0; k < 4; ++k) {
            el[v][k] = x % P;
            x /= P;
        }
    }
    auto enc = [](int a, int b, int c, int d) {
        return (a % P) + P * (b % P) + P * P * (c % P) + P * P * P * (d % P);
    };

    for (int x = 0; x < N; ++x) {
        for (int y = 0; y < N; ++y) {
            add[x][y] = enc(el[x][0] + el[y][0],
                            el[x][1] + el[y][1],
                            el[x][2] + el[y][2],
                            el[x][3] + el[y][3]);
            int a = el[x][0], b = el[x][1], c = el[x][2], d = el[x][3];
            int e = el[y][0], f = el[y][1], g = el[y][2], h = el[y][3];
            // Entries of xy + yx.
            int z0 = (a * e + b * g + e * a + f * c) % P;
            int z1 = (a * f + b * h + e * b + f * d) % P;
            int z2 = (c * e + d * g + g * a + h * c) % P;
            int z3 = (c * f + d * h + g * b + h * d) % P;
            jor[x][y] = enc(z0, z1, z2, z3);
        }
    }

    vector<pair<int, int>> pairs;
    for (int x = 0; x < N; ++x) {
        for (int y = 0; y < N; ++y) {
            if ((x != 0 || y != 0) && jor[x][y] == 0) {
                pairs.push_back({x, y});
            }
        }
    }
    cerr << "ordered_nonzero_zero_Jordan_pairs " << pairs.size() << "\n";

    // Basis order: E11, E12, E21, E22, encoded as vectors 1, 3, 9, 27.
    const int bidx[4] = {1, 3, 9, 27};
    long long total = 1LL * N * N * N * N;
    long long survivors = 0, bij = 0, jord = 0, negjord = 0, neither = 0;
    long long image_size_hist[N + 1] = {};
    int im[4], tab[N];
    static bool seen[N];

    for (int i0 = 0; i0 < N; ++i0) {
        im[0] = i0;
        for (int i1 = 0; i1 < N; ++i1) {
            im[1] = i1;
            bool ok = true;
            for (int a = 0; a < 2 && ok; ++a) {
                for (int b = 0; b < 2; ++b) {
                    if (jor[bidx[a]][bidx[b]] == 0 && jor[im[a]][im[b]] != 0) {
                        ok = false;
                        break;
                    }
                }
            }
            if (!ok) continue;

            for (int i2 = 0; i2 < N; ++i2) {
                im[2] = i2;
                ok = true;
                for (int a = 0; a < 3 && ok; ++a) {
                    if (jor[bidx[a]][bidx[2]] == 0 && jor[im[a]][im[2]] != 0) {
                        ok = false;
                        break;
                    }
                }
                if (!ok) continue;

                for (int i3 = 0; i3 < N; ++i3) {
                    im[3] = i3;
                    ok = true;
                    for (int a = 0; a < 4; ++a) {
                        if (jor[bidx[a]][bidx[3]] == 0 && jor[im[a]][im[3]] != 0) {
                            ok = false;
                            break;
                        }
                    }
                    if (!ok) continue;

                    tab[0] = 0;
                    for (int x = 1; x < N; ++x) {
                        int xx = x, v = 0;
                        for (int k = 0; k < 4; ++k) {
                            int d = xx % P;
                            xx /= P;
                            if (d == 1) v = add[v][im[k]];
                            else if (d == 2) v = add[v][add[im[k]][im[k]]];
                        }
                        tab[x] = v;
                    }
                    for (auto [x, y] : pairs) {
                        if (jor[tab[x]][tab[y]] != 0) {
                            ok = false;
                            break;
                        }
                    }
                    if (!ok) continue;

                    ++survivors;
                    fill(seen, seen + N, false);
                    int cnt = 0;
                    for (int x = 0; x < N; ++x) {
                        if (!seen[tab[x]]) {
                            seen[tab[x]] = true;
                            ++cnt;
                        }
                    }
                    ++image_size_hist[cnt];
                    if (cnt != N) continue;
                    ++bij;

                    bool jh = true;
                    for (int x = 0; x < N && jh; ++x) {
                        for (int y = 0; y < N; ++y) {
                            if (tab[jor[x][y]] != jor[tab[x]][tab[y]]) {
                                jh = false;
                                break;
                            }
                        }
                    }
                    if (jh) {
                        ++jord;
                    } else {
                        // A scalar multiple lambda*sigma with lambda = -1 = 2.
                        // Compute -z componentwise; sign(x)*x+x (mod 3) is -x.
                        auto neg=[&](int z){return add[z][z];};
                        bool nj = true;
                        for (int x = 0; x < N && nj; ++x) {
                            for (int y = 0; y < N; ++y) {
                                if (neg(tab[jor[x][y]]) != jor[neg(tab[x])][neg(tab[y])]) {
                                    nj = false;
                                    break;
                                }
                            }
                        }
                        if (nj) ++negjord;
                        else ++neither;
                    }
                }
            }
        }
    }

    cout << "field F_3\n";
    cout << "total_F3_linear_maps " << total << "\n";
    cout << "all_preservers " << survivors << "\n";
    cout << "bijective_preservers " << bij << "\n";
    cout << "bijective_Jordan_endomorphisms " << jord << "\n";
    cout << "bijective_negatives_of_Jordan_endomorphisms " << negjord << "\n";
    cout << "bijective_outside_scalar_times_Jordan " << neither << "\n";
    cout << "standard_form_count " << (jord + negjord) << "\n";
    int pow3[5] = {1, 3, 9, 27, 81};
    for (int r = 0; r <= 4; ++r) {
        cout << "rank_" << r << "_count " << image_size_hist[pow3[r]] << "\n";
    }
    return 0;
}
