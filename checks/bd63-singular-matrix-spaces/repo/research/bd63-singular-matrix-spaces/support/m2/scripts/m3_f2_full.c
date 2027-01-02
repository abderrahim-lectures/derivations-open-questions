#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>

/* Full exact exhaustive enumeration of all maximal singular subspaces of M_3(F_2).
   Vectors are 9-bit integers; bit 3*i+j = matrix entry (i,j) in row-major order.
   Enumerates every subspace in unique RREF by pivot set and free entries,
   prunes any partial subspace containing a nonsingular matrix, and at each
   singular subspace V computes
       E(V) = { b in F_2^9 : b + v is singular for every v in V }
   exactly via bitset intersections. V is maximal singular iff E(V) == V.
*/

static unsigned char sing[512];
static uint64_t xorS[512][8];

static inline int det2(int x) {
    int a=(x>>0)&1, b=(x>>1)&1, c=(x>>2)&1;
    int d=(x>>3)&1, e=(x>>4)&1, f=(x>>5)&1;
    int g=(x>>6)&1, h=(x>>7)&1, i=(x>>8)&1;
    /* char 2: minus = plus */
    int det = (a&((e&i)^(f&h))) ^ (b&((d&i)^(f&g))) ^ (c&((d&h)^(e&g)));
    return det & 1;
}

static int pivots[9];
static int kpiv;
static uint64_t span_arr[512];
static uint64_t maxcount = 0;
static int dimcount[10];
static FILE *out;

static void output_space(uint64_t *sp, int len, int dim) {
    fprintf(out, "DIM %d\n", dim);
    /* canonical RREF basis: derive from span by finding nonzero vectors with distinct leading bits */
    /* We pass rows via globals instead; this function unused */
}

static int rows_global[9];

static void output_current(int dim) {
    fprintf(out, "SPACE dim=%d pivots=", dim);
    for (int i=0;i<dim;i++) fprintf(out, "%d%s", pivots[i], i+1==dim?"":"");
    fprintf(out, "\n");
    for (int i=0;i<dim;i++) {
        int r=rows_global[i];
        fprintf(out, "  ROW");
        for (int j=0;j<9;j++) fprintf(out, "%d", (r>>j)&1);
        fprintf(out, "  MAT");
        for (int a=0;a<3;a++) for (int b=0;b<3;b++) fprintf(out, "%d", (r>>(3*a+b))&1);
        fprintf(out, "\n");
    }
    fprintf(out, "END\n");
}

static void leaf(int dim, int len) {
    /* compute E(V) bitset */
    uint64_t E[8];
    for (int w=0; w<8; w++) E[w]=xorS[0][w];
    for (int i=1; i<len; i++) {
        int v=(int)span_arr[i];
        /* v != 0; span_arr contains ints stored in uint64_t */
        for (int w=0; w<8; w++) E[w] &= xorS[v][w];
    }
    /* build V bitset and check E subset V */
    uint64_t Vb[8]={0,0,0,0,0,0,0,0};
    for (int i=0;i<len;i++) {
        int v=(int)span_arr[i];
        Vb[v>>6] |= (1ULL<<(v&63));
    }
    int ok=1;
    for (int w=0;w<8;w++) if (E[w] & ~Vb[w]) { ok=0; break; }
    if (ok) {
        maxcount++;
        dimcount[dim]++;
        output_current(dim);
    }
}

static void gen_rows(int idx, int dim, int len) {
    if (idx == kpiv) {
        leaf(dim, len);
        return;
    }
    int p = pivots[idx];
    int allowed = 0;
    for (int c=p+1; c<9; c++) {
        int ispiv=0;
        for (int t=0;t<kpiv;t++) if (pivots[t]==c) {ispiv=1;break;}
        if (!ispiv) allowed |= (1<<c);
    }
    /* iterate all submasks of allowed */
    int sub = allowed;
    while (1) {
        int row = (1<<p) | sub;
        /* check new elements span[i]^row singular for all old span elements */
        int ok=1;
        for (int i=0;i<len;i++) {
            int ne = (int)span_arr[i] ^ row;
            if (!sing[ne]) { ok=0; break; }
        }
        if (ok) {
            /* extend span array: new elements at len..2len-1 */
            for (int i=0;i<len;i++) span_arr[len+i] = span_arr[i] ^ (uint64_t)row;
            rows_global[idx]=row;
            gen_rows(idx+1, dim, len*2);
        }
        if (sub==0) break;
        sub = (sub-1) & allowed;
    }
}

static void process_pivots(int P, int dim) {
    kpiv=dim;
    int t=0;
    for (int c=0;c<9;c++) if (P&(1<<c)) pivots[t++]=c;
    span_arr[0]=0;
    gen_rows(0, dim, 1);
}

int main(int argc, char **argv) {
    const char *fname = (argc>1)?argv[1]:"data/m3_f2_full_spaces.txt";
    out = fopen(fname,"w");
    if (!out) { perror(fname); return 1; }
    for (int x=0;x<512;x++) {
        sing[x]=(det2(x)==0);
    }
    /* precompute xorS[v] bitsets */
    for (int v=0;v<512;v++) {
        for (int w=0;w<8;w++) xorS[v][w]=0;
        for (int s=0;s<512;s++) if (sing[s]) {
            int y=v^s;
            xorS[v][y>>6] |= (1ULL<<(y&63));
        }
    }
    for (int P=0; P<512; P++) {
        int d=__builtin_popcount(P);
        process_pivots(P,d);
    }
    printf("maximal_count=%llu\n", (unsigned long long)maxcount);
    for (int d=0;d<=9;d++) if (dimcount[d]) printf("dim %d: %d\n", d, dimcount[d]);
    fclose(out);
    return 0;
}
