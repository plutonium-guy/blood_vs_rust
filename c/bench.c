// Reference implementation. Usage: bench <workload> <naive|opt> <input> <reps>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct { const uint8_t *p; size_t len; } Bytes;
typedef struct { Bytes data; size_t n; } Input;

static uint64_t mix(uint64_t h, uint64_t x) {
    h = (h ^ x) * 0x100000001b3ULL;
    return h ^ (h >> 32);
}
static uint64_t bits(double x) { uint64_t u; memcpy(&u, &x, 8); return u; }
static uint64_t fnv(const uint8_t *p, size_t n) {
    uint64_t h = 0xcbf29ce484222325ULL;
    for (size_t i = 0; i < n; i++) h = (h ^ p[i]) * 0x100000001b3ULL;
    return h;
}
static int is_space(uint8_t c) { return c == ' ' || c == '\n'; }

// ---- matmul ----
static double elem_a(size_t i, size_t j) { return (double)((i * 31 + j * 17) % 97) / 97.0; }
static double elem_b(size_t i, size_t j) { return (double)((i * 13 + j * 29) % 89) / 89.0; }

static uint64_t matmul_naive(Input in) {
    size_t n = in.n;
    double **a = malloc(n * sizeof *a), **b = malloc(n * sizeof *b), **c = malloc(n * sizeof *c);
    for (size_t i = 0; i < n; i++) {
        a[i] = malloc(n * sizeof(double));
        b[i] = malloc(n * sizeof(double));
        c[i] = malloc(n * sizeof(double));
        for (size_t j = 0; j < n; j++) { a[i][j] = elem_a(i, j); b[i][j] = elem_b(i, j); }
    }
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++) {
            double s = 0;
            for (size_t k = 0; k < n; k++) s += a[i][k] * b[k][j];
            c[i][j] = s;
        }
    uint64_t h = 0;
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) h = mix(h, bits(c[i][j]));
        free(a[i]); free(b[i]); free(c[i]);
    }
    free(a); free(b); free(c);
    return h;
}

#define BK 64
#define BJ 256
static uint64_t matmul_opt(Input in) {
    size_t n = in.n;
    double *a = malloc(n * n * 8), *b = malloc(n * n * 8), *c = calloc(n * n, 8);
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++) { a[i * n + j] = elem_a(i, j); b[i * n + j] = elem_b(i, j); }
    for (size_t kk = 0; kk < n; kk += BK) {
        size_t ke = kk + BK < n ? kk + BK : n;
        for (size_t jj = 0; jj < n; jj += BJ) {
            size_t w = (jj + BJ < n ? jj + BJ : n) - jj;
            for (size_t i = 0; i < n; i++) {
                double *restrict cr = c + i * n + jj;
                for (size_t k = kk; k < ke; k++) {
                    double f = a[i * n + k];
                    const double *restrict br = b + k * n + jj;
                    for (size_t j = 0; j < w; j++) cr[j] += f * br[j];
                }
            }
        }
    }
    uint64_t h = 0;
    for (size_t i = 0; i < n * n; i++) h = mix(h, bits(c[i]));
    free(a); free(b); free(c);
    return h;
}

// ---- wordcount ----
static int cmp_words(const void *a, const void *b) {
    return strcmp(*(char *const *)a, *(char *const *)b);
}
static uint64_t wordcount_naive(Input in) {
    const uint8_t *t = in.data.p;
    size_t len = in.data.len, n = 0, cap = 16, i = 0;
    char **ws = malloc(cap * sizeof *ws);
    while (i < len) {
        while (i < len && is_space(t[i])) i++;
        size_t s = i;
        while (i < len && !is_space(t[i])) i++;
        if (i > s) {
            if (n == cap) ws = realloc(ws, (cap *= 2) * sizeof *ws);
            char *w = malloc(i - s + 1);
            memcpy(w, t + s, i - s);
            w[i - s] = 0;
            ws[n++] = w;
        }
    }
    qsort(ws, n, sizeof *ws, cmp_words);
    uint64_t sum = 0, uniq = 0;
    for (size_t a = 0; a < n;) {
        size_t b = a + 1;
        while (b < n && strcmp(ws[a], ws[b]) == 0) b++;
        sum += mix(fnv((uint8_t *)ws[a], strlen(ws[a])), b - a);
        uniq++;
        a = b;
    }
    for (size_t a = 0; a < n; a++) free(ws[a]);
    free(ws);
    return sum ^ uniq;
}

typedef struct { uint64_t hash, off, len, count; } Slot;
#define SLOTS (1u << 17)
static uint64_t wordcount_opt(Input in) {
    const uint8_t *t = in.data.p;
    size_t len = in.data.len, i = 0;
    Slot *tab = calloc(SLOTS, sizeof *tab);
    uint64_t uniq = 0;
    while (i < len) {
        if (is_space(t[i])) { i++; continue; }
        size_t s = i;
        uint64_t h = 0xcbf29ce484222325ULL;
        while (i < len && !is_space(t[i])) h = (h ^ t[i++]) * 0x100000001b3ULL;
        size_t w = i - s, at = (h ^ (h >> 32)) & (SLOTS - 1);
        for (;;) {
            Slot *e = &tab[at];
            if (e->count == 0) {
                if (++uniq > SLOTS / 4 * 3) { fputs("table full\n", stderr); exit(1); }
                *e = (Slot){h, s, w, 1};
                break;
            }
            if (e->hash == h && e->len == w && memcmp(t + e->off, t + s, w) == 0) { e->count++; break; }
            at = (at + 1) & (SLOTS - 1);
        }
    }
    uint64_t sum = 0;
    for (size_t k = 0; k < SLOTS; k++) if (tab[k].count) sum += mix(tab[k].hash, tab[k].count);
    free(tab);
    return sum ^ uniq;
}

// ---- json ----
typedef struct { uint64_t ints, strs, str_sum, objs, arrs, lits; } Stats;
static uint64_t stats_hash(Stats s) {
    return mix(mix(mix(mix(mix(mix(0, s.ints), s.strs), s.str_sum), s.objs), s.arrs), s.lits);
}
typedef struct { uint8_t kind; char *text; size_t len; } Tok; // kind: { [ s n l
static uint64_t json_naive(Input in) {
    const uint8_t *t = in.data.p;
    size_t len = in.data.len, n = 0, cap = 16, i = 0;
    Tok *ts = malloc(cap * sizeof *ts);
    while (i < len) {
        uint8_t c = t[i], kind;
        size_t s = i, e = i;
        if (c == '"') {
            s = ++i;
            while (t[i] != '"') i += t[i] == '\\' ? 2 : 1;
            e = i++;
            kind = 's';
        } else if (c == '-' || (c >= '0' && c <= '9')) {
            i++;
            while (i < len && t[i] >= '0' && t[i] <= '9') i++;
            e = i;
            kind = 'n';
        } else if (c >= 'a' && c <= 'z') {
            while (i < len && t[i] >= 'a' && t[i] <= 'z') i++;
            e = i;
            kind = 'l';
        } else {
            i++;
            if (c != '{' && c != '[') continue;
            kind = c;
        }
        if (n == cap) ts = realloc(ts, (cap *= 2) * sizeof *ts);
        char *x = NULL; // { and [ carry no text
        if (kind != '{' && kind != '[') {
            x = malloc(e - s + 1);
            memcpy(x, t + s, e - s);
            x[e - s] = 0;
        }
        ts[n++] = (Tok){kind, x, e - s};
    }
    Stats st = {0};
    for (size_t k = 0; k < n; k++) {
        Tok *x = &ts[k];
        switch (x->kind) {
        case 's': st.strs++; st.str_sum += x->len + (x->len ? (uint8_t)x->text[0] : 0); break;
        case 'n': st.ints += (uint64_t)strtoll(x->text, NULL, 10); break;
        case 'l': st.lits++; break;
        case '{': st.objs++; break;
        default: st.arrs++;
        }
        free(x->text);
    }
    free(ts);
    return stats_hash(st);
}
static uint64_t json_opt(Input in) {
    const uint8_t *t = in.data.p;
    size_t len = in.data.len, i = 0;
    Stats st = {0};
    while (i < len) {
        uint8_t c = t[i++];
        if (c == '"') {
            size_t s = i;
            while (t[i] != '"') i += t[i] == '\\' ? 2 : 1;
            st.strs++;
            st.str_sum += i - s + (i > s ? t[s] : 0);
            i++;
        } else if (c == '-' || (c >= '0' && c <= '9')) {
            uint64_t v = c == '-' ? 0 : c - '0';
            while (i < len && t[i] >= '0' && t[i] <= '9') v = v * 10 + (t[i++] - '0');
            st.ints += c == '-' ? 0 - v : v;
        } else if (c >= 'a' && c <= 'z') {
            while (i < len && t[i] >= 'a' && t[i] <= 'z') i++;
            st.lits++;
        } else if (c == '{') st.objs++;
        else if (c == '[') st.arrs++;
    }
    return stats_hash(st);
}
// json_opt with one change: the empty asm keeps the escape test a branch. Clang otherwise
// emits a conditional select, which makes every byte wait for the previous one.
static uint64_t json_tuned(Input in) {
    const uint8_t *t = in.data.p;
    size_t len = in.data.len, i = 0;
    Stats st = {0};
    while (i < len) {
        uint8_t c = t[i++];
        if (c == '"') {
            size_t s = i;
            while (t[i] != '"') {
                if (t[i] == '\\') { __asm__ volatile(""); i++; }
                i++;
            }
            st.strs++;
            st.str_sum += i - s + (i > s ? t[s] : 0);
            i++;
        } else if (c == '-' || (c >= '0' && c <= '9')) {
            uint64_t v = c == '-' ? 0 : c - '0';
            while (i < len && t[i] >= '0' && t[i] <= '9') v = v * 10 + (t[i++] - '0');
            st.ints += c == '-' ? 0 - v : v;
        } else if (c >= 'a' && c <= 'z') {
            while (i < len && t[i] >= 'a' && t[i] <= 'z') i++;
            st.lits++;
        } else if (c == '{') st.objs++;
        else if (c == '[') st.arrs++;
    }
    return stats_hash(st);
}

// ---- nbody ----
#define STEPS 4
#define DT 0.01
#define EPS 0.01
typedef struct { double x, y, z, vx, vy, vz, m; } Body;
static double init(size_t i, size_t k) { return (double)((i * k) % 1009) / 1009.0; }

static uint64_t nbody_naive(Input in) {
    size_t n = in.n;
    Body *b = malloc(n * sizeof *b);
    double *acc = malloc(n * 3 * sizeof *acc);
    for (size_t i = 0; i < n; i++)
        b[i] = (Body){init(i, 7), init(i, 11), init(i, 13), 0, 0, 0, init(i, 17) + 0.5};
    for (int s = 0; s < STEPS; s++) {
        for (size_t i = 0; i < n; i++) {
            double ax = 0, ay = 0, az = 0;
            for (size_t j = 0; j < n; j++) {
                double dx = b[j].x - b[i].x, dy = b[j].y - b[i].y, dz = b[j].z - b[i].z;
                double d2 = dx * dx + dy * dy + dz * dz + EPS;
                double f = b[j].m / (d2 * sqrt(d2));
                ax += dx * f; ay += dy * f; az += dz * f;
            }
            acc[i * 3] = ax; acc[i * 3 + 1] = ay; acc[i * 3 + 2] = az;
        }
        for (size_t i = 0; i < n; i++) {
            b[i].vx += acc[i * 3] * DT; b[i].vy += acc[i * 3 + 1] * DT; b[i].vz += acc[i * 3 + 2] * DT;
            b[i].x += b[i].vx * DT; b[i].y += b[i].vy * DT; b[i].z += b[i].vz * DT;
        }
    }
    uint64_t h = 0;
    for (size_t i = 0; i < n; i++) h = mix(mix(mix(h, bits(b[i].x)), bits(b[i].y)), bits(b[i].z));
    free(b); free(acc);
    return h;
}

// Pull of one body on all others: no reduction, so the loop vectorizes under strict FP.
static void pull(size_t n, double px, double py, double pz, double m,
                 const double *restrict x, const double *restrict y, const double *restrict z,
                 double *restrict ax, double *restrict ay, double *restrict az) {
    for (size_t j = 0; j < n; j++) {
        double dx = px - x[j], dy = py - y[j], dz = pz - z[j];
        double d2 = dx * dx + dy * dy + dz * dz + EPS;
        double f = m / (d2 * sqrt(d2));
        ax[j] += dx * f; ay[j] += dy * f; az[j] += dz * f;
    }
}
static void step(size_t n, double *restrict p, double *restrict v, const double *restrict a) {
    for (size_t i = 0; i < n; i++) { v[i] += a[i] * DT; p[i] += v[i] * DT; }
}
// Buffer k starts k*17 doubles into its allocation. With equal page offsets, some heap
// layouts make a whole process run 3.6x slower (see README).
#define PAD(k) ((k) * 17)
static uint64_t nbody_opt(Input in) {
    size_t n = in.n;
    double *p[3], *v[3], *a[3], *m = malloc(n * 8);
    const size_t ks[3] = {7, 11, 13};
    for (int d = 0; d < 3; d++) {
        p[d] = (double *)malloc((n + PAD(d + 1)) * 8) + PAD(d + 1);
        v[d] = calloc(n, 8);
        a[d] = (double *)malloc((n + PAD(d + 4)) * 8) + PAD(d + 4);
        for (size_t i = 0; i < n; i++) p[d][i] = init(i, ks[d]);
    }
    for (size_t i = 0; i < n; i++) m[i] = init(i, 17) + 0.5;
    for (int s = 0; s < STEPS; s++) {
        for (int d = 0; d < 3; d++) memset(a[d], 0, n * 8);
        for (size_t i = 0; i < n; i++)
            pull(n, p[0][i], p[1][i], p[2][i], m[i], p[0], p[1], p[2], a[0], a[1], a[2]);
        for (int d = 0; d < 3; d++) step(n, p[d], v[d], a[d]);
    }
    uint64_t h = 0;
    for (size_t i = 0; i < n; i++) h = mix(mix(mix(h, bits(p[0][i])), bits(p[1][i])), bits(p[2][i]));
    for (int d = 0; d < 3; d++) { free(p[d] - PAD(d + 1)); free(v[d]); free(a[d] - PAD(d + 4)); }
    free(m);
    return h;
}

#include "extra.h"

// ---- driver ----
int main(int argc, char **argv) {
    static const struct { const char *name; uint64_t (*naive)(Input), (*opt)(Input); int file; } ks[] = {
        {"matmul", matmul_naive, matmul_opt, 0}, {"wordcount", wordcount_naive, wordcount_opt, 1},
        {"json", json_naive, json_opt, 1},       {"nbody", nbody_naive, nbody_opt, 0},
        {"nqueen", nqueen_naive, nqueen_opt, 0},
        {"bintree", bintree_naive, bintree_opt, 0},
        {"kmer", kmer_naive, kmer_opt, 0},
        {"sieve", sieve_naive, sieve_opt, 0},
        {"sort", sort_naive, sort_opt, 0},
        {"lcs", lcs_naive, lcs_opt, 0},
        {"bfs", bfs_naive, bfs_opt, 0}};
    if (argc != 5) { fputs("usage: bench <workload> <naive|opt> <input> <reps>\n", stderr); return 2; }
    for (size_t k = 0; k < sizeof ks / sizeof *ks; k++) {
        if (strcmp(argv[1], ks[k].name)) continue;
        uint64_t (*fn)(Input) = strcmp(argv[2], "opt") ? ks[k].naive : ks[k].opt;
        if (!strcmp(argv[1], "json") && !strcmp(argv[2], "tuned")) fn = json_tuned;
        Input in = {0};
        if (ks[k].file) {
            FILE *f = fopen(argv[3], "rb");
            if (!f) { perror(argv[3]); return 1; }
            fseek(f, 0, SEEK_END);
            size_t len = (size_t)ftell(f);
            rewind(f);
            uint8_t *p = malloc(len);
            if (fread(p, 1, len, f) != len) { perror(argv[3]); return 1; }
            fclose(f);
            in.data = (Bytes){p, len};
        } else in.n = strtoull(argv[3], NULL, 10);
        uint64_t out = fn(in); // warm-up
        for (int r = atoi(argv[4]); r > 0; r--) {
            uint64_t t0 = clock_gettime_nsec_np(CLOCK_UPTIME_RAW);
            uint64_t o = fn(in);
            printf("ns=%llu\n", clock_gettime_nsec_np(CLOCK_UPTIME_RAW) - t0);
            if (o != out) { fputs("unstable output\n", stderr); return 1; }
        }
        printf("out=%016llx\n", out);
        return 0;
    }
    fputs("unknown workload\n", stderr);
    return 2;
}
