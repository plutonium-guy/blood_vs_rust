// Second set of kernels. Included by bench.c, after its helpers. Input is a size n.
static uint32_t rnd(uint64_t *s) {
    *s = *s * 6364136223846793005ULL + 1442695040888963407ULL;
    return (uint32_t)(*s >> 33);
}

// ---- nqueen ----
static uint64_t queens(uint64_t *cols, size_t row, size_t n) {
    if (row == n) return 1;
    uint64_t found = 0;
    for (size_t c = 0; c < n; c++) {
        int ok = 1;
        for (size_t r = 0; r < row && ok; r++) {
            uint64_t q = cols[r], d = q > c ? q - c : c - q;
            ok = d != 0 && d != row - r;
        }
        if (ok) { cols[row] = c; found += queens(cols, row + 1, n); }
    }
    return found;
}
static uint64_t nqueen_naive(Input in) {
    uint64_t *cols = calloc(in.n, 8), r = queens(cols, 0, in.n);
    free(cols);
    return r;
}
static uint64_t queen_bits(uint32_t full, uint32_t cols, uint32_t l, uint32_t r) {
    if (cols == full) return 1;
    uint64_t found = 0;
    uint32_t open = full & ~(cols | l | r);
    while (open) {
        uint32_t b = open & (0u - open);
        open ^= b;
        found += queen_bits(full, cols | b, (l | b) << 1, (r | b) >> 1);
    }
    return found;
}
static uint64_t nqueen_opt(Input in) { return queen_bits((1u << in.n) - 1, 0, 0, 0); }

// ---- bintree ----
#define TREES 4
typedef struct Node { struct Node *l, *r; uint64_t v; } Node;
static Node *grow(size_t depth, uint64_t v) {
    Node *t = malloc(sizeof *t);
    t->v = v;
    t->l = depth ? grow(depth - 1, 2 * v) : NULL;
    t->r = depth ? grow(depth - 1, 2 * v + 1) : NULL;
    return t;
}
static uint64_t check(const Node *t) {
    return mix(t->l ? check(t->l) : 0, t->v) + (t->r ? check(t->r) : 0);
}
static void drop(Node *t) {
    if (t->l) drop(t->l);
    if (t->r) drop(t->r);
    free(t);
}
static uint64_t bintree_naive(Input in) {
    uint64_t h = 0;
    for (uint64_t i = 1; i <= TREES; i++) {
        Node *t = grow(in.n, i);
        h = mix(h, check(t));
        drop(t);
    }
    return h;
}
#define NIL UINT32_MAX
typedef struct { uint64_t v; uint32_t l, r; } Cell;
static uint32_t grow_at(Cell *a, uint32_t *len, size_t depth, uint64_t v) {
    uint32_t at = (*len)++;
    a[at] = (Cell){v, NIL, NIL};
    if (depth) {
        a[at].l = grow_at(a, len, depth - 1, 2 * v);
        a[at].r = grow_at(a, len, depth - 1, 2 * v + 1);
    }
    return at;
}
static uint64_t check_at(const Cell *a, uint32_t at) {
    Cell c = a[at];
    return mix(c.l != NIL ? check_at(a, c.l) : 0, c.v) + (c.r != NIL ? check_at(a, c.r) : 0);
}
static uint64_t bintree_opt(Input in) {
    Cell *a = calloc((size_t)2 << in.n, sizeof *a);
    uint64_t h = 0;
    for (uint64_t i = 1; i <= TREES; i++) {
        uint32_t len = 0, root = grow_at(a, &len, in.n, i);
        h = mix(h, check_at(a, root));
    }
    free(a);
    return h;
}

// ---- kmer ----
#define K 8
static uint8_t *bases(size_t n) {
    uint8_t *s = malloc(n);
    uint64_t seed = 7;
    for (size_t i = 0; i < n; i++) s[i] = (uint8_t)"ACGT"[rnd(&seed) & 3];
    return s;
}
static uint64_t code(uint8_t c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : 3; }
// C has no standard hash map: the naive version is a chained table that doubles when full.
typedef struct Link { struct Link *next; uint64_t hash, count; char *key; } Link;
static uint64_t kmer_naive(Input in) {
    uint8_t *s = bases(in.n);
    size_t cap = 16, used = 0;
    Link **tab = calloc(cap, sizeof *tab);
    for (size_t i = 0; i + K <= in.n; i++) {
        char *key = malloc(K + 1);
        memcpy(key, s + i, K);
        key[K] = 0;
        uint64_t h = fnv((uint8_t *)key, K);
        h ^= h >> 32;
        Link *e = tab[h & (cap - 1)];
        while (e && (e->hash != h || strcmp(e->key, key))) e = e->next;
        if (e) { e->count++; free(key); continue; }
        if (used++ == cap) {
            Link **big = calloc(cap * 2, sizeof *big);
            for (size_t b = 0; b < cap; b++)
                for (Link *x = tab[b], *next; x; x = next) {
                    next = x->next;
                    x->next = big[x->hash & (cap * 2 - 1)];
                    big[x->hash & (cap * 2 - 1)] = x;
                }
            free(tab);
            tab = big;
            cap *= 2;
        }
        e = malloc(sizeof *e);
        *e = (Link){tab[h & (cap - 1)], h, 1, key};
        tab[h & (cap - 1)] = e;
    }
    uint64_t sum = 0;
    for (size_t b = 0; b < cap; b++)
        for (Link *x = tab[b], *next; x; x = next) {
            uint64_t c = 0;
            for (int j = 0; j < K; j++) c = c * 4 + code((uint8_t)x->key[j]);
            sum += mix(c, x->count);
            next = x->next;
            free(x->key); free(x);
        }
    free(tab); free(s);
    return sum;
}
static uint64_t kmer_opt(Input in) {
    uint8_t *s = bases(in.n);
    uint32_t *tab = calloc(1 << 2 * K, 4);
    uint64_t c = 0, sum = 0;
    for (size_t i = 0; i < in.n; i++) {
        c = (c * 4 + ((s[i] >> 1 ^ s[i] >> 2) & 3)) & 0xffff; // A C G T -> 0 1 2 3
        if (i + 1 >= K) tab[c]++;
    }
    for (uint64_t k = 0; k < 1 << 2 * K; k++) if (tab[k]) sum += mix(k, tab[k]);
    free(tab); free(s);
    return sum;
}

// ---- sieve ----
static uint64_t sieve_naive(Input in) {
    size_t n = in.n;
    uint8_t *comp = calloc(n + 1, 1);
    uint64_t count = 0, sum = 0;
    for (size_t i = 2; i <= n; i++) {
        if (comp[i]) continue;
        count++; sum += i;
        for (size_t j = i * i; j <= n; j += i) comp[j] = 1;
    }
    free(comp);
    return mix(count, sum);
}
#define SEG 65536
// Odd numbers only, one cache-sized segment at a time. Byte k of a segment is 2*(lo+k)+1.
static uint64_t sieve_opt(Input in) {
    size_t n = in.n, half = (n + 1) / 2, np = 0, r = 1;
    while (r * r <= n) r++;
    uint8_t *small = calloc(r + 1, 1), *seg = malloc(SEG);
    size_t *ps = malloc((r + 1) * 8), *at = malloc((r + 1) * 8);
    for (size_t i = 3; i <= r; i += 2) {
        if (small[i]) continue;
        ps[np] = i; at[np++] = i * i / 2;
        for (size_t j = i * i; j <= r; j += i) small[j] = 1;
    }
    uint64_t count = 1, sum = 2;
    for (size_t lo = 0; lo < half; lo += SEG) {
        size_t w = half - lo < SEG ? half - lo : SEG;
        memset(seg, 0, SEG);
        if (lo == 0) seg[0] = 1; // 1 is not prime
        for (size_t p = 0; p < np; p++) {
            size_t j = at[p], step = ps[p];
            while (j < w) { seg[j] = 1; j += step; }
            at[p] = j - w;
        }
        for (size_t k = 0; k < w; k++) if (!seg[k]) { count++; sum += 2 * (lo + k) + 1; }
    }
    free(small); free(seg); free(ps); free(at);
    return mix(count, sum);
}

// ---- sort ----
static uint32_t *keys(size_t n) {
    uint32_t *v = malloc(n * 4);
    uint64_t seed = 3;
    for (size_t i = 0; i < n; i++) v[i] = rnd(&seed);
    return v;
}
static uint64_t hash_keys(const uint32_t *v, size_t n) {
    uint64_t h = 0;
    for (size_t i = 0; i < n; i++) h = mix(h, v[i]);
    return h;
}
static uint32_t *merge_sort(const uint32_t *v, size_t n) { // returns a new array
    uint32_t *out = malloc(n * 4);
    if (n < 2) { if (n) out[0] = v[0]; return out; }
    size_t m = n / 2, i = 0, j = 0, k = 0;
    uint32_t *a = merge_sort(v, m), *b = merge_sort(v + m, n - m);
    while (i < m && j < n - m) out[k++] = b[j] < a[i] ? b[j++] : a[i++];
    while (i < m) out[k++] = a[i++];
    while (j < n - m) out[k++] = b[j++];
    free(a); free(b);
    return out;
}
static uint64_t sort_naive(Input in) {
    uint32_t *v = keys(in.n), *s = merge_sort(v, in.n);
    uint64_t h = hash_keys(s, in.n);
    free(v); free(s);
    return h;
}
static void radix_pass(const uint32_t *restrict a, uint32_t *restrict b, size_t n, unsigned shift) {
    size_t at[256] = {0}, sum = 0;
    for (size_t i = 0; i < n; i++) at[a[i] >> shift & 255]++;
    for (int d = 0; d < 256; d++) { size_t c = at[d]; at[d] = sum; sum += c; }
    for (size_t i = 0; i < n; i++) b[at[a[i] >> shift & 255]++] = a[i];
}
static uint64_t sort_opt(Input in) {
    uint32_t *a = keys(in.n), *b = calloc(in.n, 4);
    for (unsigned s = 0; s < 32; s += 16) { radix_pass(a, b, in.n, s); radix_pass(b, a, in.n, s + 8); }
    uint64_t h = hash_keys(a, in.n);
    free(a); free(b);
    return h;
}

// ---- lcs ----
static uint8_t *dna(size_t n, uint64_t seed) {
    uint8_t *s = malloc(n);
    for (size_t i = 0; i < n; i++) s[i] = (uint8_t)(rnd(&seed) & 3);
    return s;
}
static uint64_t lcs_naive(Input in) {
    size_t n = in.n;
    uint8_t *a = dna(n, 1), *b = dna(n, 2);
    uint32_t **t = malloc((n + 1) * sizeof *t);
    for (size_t i = 0; i <= n; i++) t[i] = calloc(n + 1, 4);
    for (size_t i = 1; i <= n; i++)
        for (size_t j = 1; j <= n; j++) {
            if (a[i - 1] == b[j - 1]) t[i][j] = t[i - 1][j - 1] + 1;
            else t[i][j] = t[i - 1][j] > t[i][j - 1] ? t[i - 1][j] : t[i][j - 1];
        }
    uint64_t r = t[n][n];
    for (size_t i = 0; i <= n; i++) free(t[i]);
    free(t); free(a); free(b);
    return r;
}
static uint64_t lcs_opt(Input in) { // one row
    size_t n = in.n;
    uint8_t *a = dna(n, 1), *b = dna(n, 2);
    uint32_t *row = calloc(n, 4);
    for (size_t i = 0; i < n; i++) {
        uint32_t diag = 0, left = 0;
        uint8_t c = a[i];
        for (size_t j = 0; j < n; j++) {
            uint32_t up = row[j], best = up > left ? up : left;
            left = c == b[j] ? diag + 1 : best;
            diag = up;
            row[j] = left;
        }
    }
    uint64_t r = row[n - 1];
    free(row); free(a); free(b);
    return r;
}

// ---- bfs ----
#define DEG 8
static uint64_t hash_dist(const uint32_t *d, size_t n) {
    uint64_t h = 0;
    for (size_t i = 0; i < n; i++) h = mix(h, d[i]);
    return h;
}
static uint64_t bfs_naive(Input in) {
    typedef struct { uint32_t *p, len, cap; } List;
    size_t n = in.n, head = 0, tail = 0;
    List *adj = calloc(n, sizeof *adj);
    uint64_t seed = 5;
    for (size_t e = 0; e < n * DEG; e++) {
        uint32_t u = rnd(&seed) % n, v = rnd(&seed) % n;
        List *l = &adj[u];
        if (l->len == l->cap) l->p = realloc(l->p, (l->cap = l->cap ? l->cap * 2 : 4) * 4);
        l->p[l->len++] = v;
    }
    uint32_t *dist = malloc(n * 4), *q = malloc(n * 4);
    memset(dist, 255, n * 4);
    dist[0] = 0; q[tail++] = 0;
    while (head < tail) {
        uint32_t u = q[head++];
        for (uint32_t i = 0; i < adj[u].len; i++) {
            uint32_t v = adj[u].p[i];
            if (dist[v] == UINT32_MAX) { dist[v] = dist[u] + 1; q[tail++] = v; }
        }
    }
    uint64_t h = hash_dist(dist, n);
    for (size_t i = 0; i < n; i++) free(adj[i].p);
    free(adj); free(dist); free(q);
    return h;
}
static uint64_t bfs_opt(Input in) { // edges packed into one array, grouped by source
    size_t n = in.n, m = n * DEG, head = 0, tail = 1;
    uint32_t *us = malloc(m * 4), *vs = malloc(m * 4), *to = malloc(m * 4);
    uint32_t *off = calloc(n + 2, 4), *dist = malloc(n * 4), *q = calloc(n, 4);
    uint64_t seed = 5;
    for (size_t e = 0; e < m; e++) { us[e] = rnd(&seed) % n; vs[e] = rnd(&seed) % n; off[us[e] + 2]++; }
    for (size_t i = 2; i < n + 2; i++) off[i] += off[i - 1];
    for (size_t e = 0; e < m; e++) to[off[us[e] + 1]++] = vs[e];
    memset(dist, 255, n * 4);
    dist[0] = 0;
    while (head < tail) {
        uint32_t u = q[head++], d = dist[u] + 1;
        for (uint32_t i = off[u]; i < off[u + 1]; i++) {
            uint32_t v = to[i];
            if (dist[v] == UINT32_MAX) { dist[v] = d; q[tail++] = v; }
        }
    }
    uint64_t h = hash_dist(dist, n);
    free(us); free(vs); free(to); free(off); free(dist); free(q);
    return h;
}
