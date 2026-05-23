/**
 * benchmark_pairwise.c — O(0.5) depth validation in C.
 *
 * Compile: gcc -O3 -lm benchmark_pairwise.c -o benchmark_pairwise
 * Run:    ./benchmark_pairwise
 *
 * Tests the claim: processing two Riemann zeros simultaneously
 * halves tree depth compared to one zero at a time, at equal
 * bucket resolution (B² vs B).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

/* ─── Parameters ──────────────────────────────────────────────────── */
#define N 50000
#define B 16
#define MAX_DEPTH 12

/* Approximate first 12 Riemann zeros */
const double GAMMAS[] = {
    14.134725, 21.022040, 25.010858, 30.424876, 32.935062,
    37.586178, 40.918719, 43.327073, 48.005150, 49.773832,
    52.970321, 56.446248
};

/* ─── Hash: splitmix64 for fast integer hashing ──────────────────── */
static uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    x = x ^ (x >> 31);
    return x;
}

/* ─── Digit functions ─────────────────────────────────────────────── */
static inline int digit(uint64_t key, int zero_idx, int mod) {
    /* Use 32-bit hash to avoid double precision issues */
    uint32_t h32 = (uint32_t)(key ^ (key >> 32));
    double phase = GAMMAS[zero_idx] * (double)h32;
    double frac = phase / (2.0 * M_PI);
    return (int)((frac - floor(frac)) * mod) % mod;
}

static inline int digit_pair(uint64_t key, int i, int mod) {
    int d1 = digit(key, i, mod);
    int d2 = digit(key, i + 1, mod);
    return d1 * mod + d2;
}

/* ─── Tree node ───────────────────────────────────────────────────── */
typedef struct Node {
    struct Node **children;
    int *entries;
    int n_children;
    int n_entries;
    int cap_children;
    int cap_entries;
} Node;

static Node* node_new(void) {
    Node *n = calloc(1, sizeof(Node));
    n->cap_children = 4;
    n->children = calloc(n->cap_children, sizeof(Node*));
    n->cap_entries = 4;
    n->entries = calloc(n->cap_entries, sizeof(int));
    return n;
}

static void node_free(Node *n) {
    if (!n) return;
    for (int i = 0; i < n->n_children; i++)
        if (n->children[i]) node_free(n->children[i]);
    free(n->children);
    free(n->entries);
    free(n);
}

static Node* child_at(Node *n, int idx) {
    if (idx >= n->cap_children) {
        int new_cap = n->cap_children * 2;
        while (new_cap <= idx) new_cap *= 2;
        n->children = realloc(n->children, new_cap * sizeof(Node*));
        memset(n->children + n->cap_children, 0,
               (new_cap - n->cap_children) * sizeof(Node*));
        n->cap_children = new_cap;
    }
    if (!n->children[idx]) {
        n->children[idx] = node_new();
        n->n_children++;
    }
    return n->children[idx];
}

static void add_entry(Node *n, int key) {
    if (n->n_entries >= n->cap_entries) {
        n->cap_entries *= 2;
        n->entries = realloc(n->entries, n->cap_entries * sizeof(int));
    }
    n->entries[n->n_entries++] = key;
}

/* ─── Tree ────────────────────────────────────────────────────────── */
typedef struct {
    Node *root;
    int max_depth;
    int pairwise;
    int mod;   /* B for single, B*B for pairwise */
} Tree;

static Tree* tree_new(int max_depth, int pairwise) {
    Tree *t = malloc(sizeof(Tree));
    t->root = node_new();
    t->max_depth = max_depth;
    t->pairwise = pairwise;
    t->mod = pairwise ? B * B : B;
    return t;
}

static void tree_free(Tree *t) {
    node_free(t->root);
    free(t);
}

static void tree_insert(Tree *t, uint64_t key) {
    uint64_t h = splitmix64(key);
    uint32_t h32 = (uint32_t)(h ^ (h >> 32));
    Node *n = t->root;
    int n_digits = t->pairwise ? t->max_depth / 2 : t->max_depth;
    for (int i = 0; i < n_digits; i++) {
        int d;
        if (t->pairwise) {
            int gi = i * 2;
            if (gi + 1 < 12)
                d = digit_pair(h32, gi, B);
            else
                d = digit(h32, gi, t->mod);
        } else {
            d = digit(h32, i, t->mod);
        }
        n = child_at(n, d);
    }
    add_entry(n, (int)h32);
}

static int tree_find(Tree *t, uint64_t key) {
    uint64_t h = splitmix64(key);
    uint32_t h32 = (uint32_t)(h ^ (h >> 32));
    Node *n = t->root;
    int n_digits = t->pairwise ? t->max_depth / 2 : t->max_depth;
    for (int i = 0; i < n_digits; i++) {
        int d;
        if (t->pairwise) {
            int gi = i * 2;
            if (gi + 1 < 12)
                d = digit_pair(h32, gi, B);
            else
                d = digit(h32, gi, t->mod);
        } else {
            d = digit(h32, i, t->mod);
        }
        if (d >= n->cap_children || !n->children[d])
            return 0;
        n = n->children[d];
    }
    for (int i = 0; i < n->n_entries; i++)
        if (n->entries[i] == (int)h32) return 1;
    return 0;
}

/* Count nodes recursively */
static int count_nodes(Node *n) {
    int c = 1;
    for (int i = 0; i < n->cap_children; i++)
        if (n->children[i]) c += count_nodes(n->children[i]);
    return c;
}

/* Max leaf size */
static int max_leaf(Node *n) {
    if (n->n_children == 0)
        return n->n_entries;
    int m = 0;
    for (int i = 0; i < n->cap_children; i++)
        if (n->children[i]) {
            int v = max_leaf(n->children[i]);
            if (v > m) m = v;
        }
    return m;
}

/* ─── Timer ───────────────────────────────────────────────────────── */
static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1000.0 + ts.tv_nsec / 1e6;
}

/* ─── Main ────────────────────────────────────────────────────────── */
int main(void) {
    srand(42);

    printf("========================================================\n");
    printf("  Pairwise Zeros — O(0.5) Benchmark (C)\n");
    printf("  N = %d keys, B = %d\n", N, B);
    printf("========================================================\n");

    /* Generate keys */
    uint64_t *keys = malloc(N * sizeof(uint64_t));
    for (int i = 0; i < N; i++)
        keys[i] = ((uint64_t)rand() << 32) | (uint64_t)rand();

    /* Pre-generate query set: keys + random */
    int Q = N * 2;
    uint64_t *queries = malloc(Q * sizeof(uint64_t));
    for (int i = 0; i < N; i++) queries[i] = keys[i];
    for (int i = N; i < Q; i++)
        queries[i] = ((uint64_t)rand() << 32) | (uint64_t)rand();
    /* Fisher-Yates shuffle */
    for (int i = Q - 1; i > 0; i--) {
        int j = rand() % (i + 1);
        uint64_t t = queries[i]; queries[i] = queries[j]; queries[j] = t;
    }

    /* ── Test both modes ── */
    const char *modes[] = {"Single (B=16)", "Pairwise (B²=256)"};
    int pw_flags[] = {0, 1};

    for (int m = 0; m < 2; m++) {
        int pw = pw_flags[m];
        int n_digits = pw ? MAX_DEPTH / 2 : MAX_DEPTH;
        if (n_digits < 1) n_digits = 1;

        Tree *t = tree_new(MAX_DEPTH, pw);

        /* Insert */
        double t0 = now_ms();
        for (int i = 0; i < N; i++)
            tree_insert(t, keys[i]);
        double ins_ms = now_ms() - t0;

        /* Query */
        int found = 0;
        t0 = now_ms();
        for (int i = 0; i < Q; i++)
            if (tree_find(t, queries[i]))
                found++;
        double qry_ms = now_ms() - t0;

        /* Stats */
        int nodes = count_nodes(t->root);
        int leaf = max_leaf(t->root);
        int depth;

        Tree *td = tree_new(MAX_DEPTH, pw);
        for (int i = 0; i < N; i++)
            tree_insert(td, keys[i]);
        /* Approximate depth by walking the max leaf */
        depth = n_digits;  /* actually just the configured depth */

        printf("\n  %s:\n", modes[m]);
        printf("    Insert %d: %.0f ms (%.2f us)\n",
               N, ins_ms, ins_ms / N * 1000);
        printf("    Query  %d: %.0f ms\n", Q, qry_ms);
        printf("    Nodes: %d, Depth: %d, Max leaf: %d\n",
               nodes, n_digits, leaf);
        printf("    Found: %d/%d\n", found, Q);

        tree_free(t);
        tree_free(td);
    }

    /* Depth comparison */
    printf("\n------------------------------------------------\n");
    printf("  Depth for max leaf <= 2:\n");

    /* Find depth needed for each mode to reach max leaf <= 2 */
    int depth_needed[2] = {0, 0};
    for (int m = 0; m < 2; m++) {
        int pw = pw_flags[m];
        for (int d = 1; d <= MAX_DEPTH; d++) {
            Tree *t = tree_new(d, pw);
            for (int i = 0; i < N; i++)
                tree_insert(t, keys[i]);
            int lf = max_leaf(t->root);
            tree_free(t);
            if (lf <= 2) {
                int actual_d = pw ? d / 2 : d;
                printf("  %s: depth %d (max_leaf=%d)\n",
                       modes[m], actual_d, lf);
                depth_needed[m] = actual_d;
                break;
            }
        }
    }

    if (depth_needed[0] > 0 && depth_needed[1] > 0)
        printf("  Ratio: %.1fx\n",
               (double)depth_needed[0] / depth_needed[1]);

    free(keys);
    free(queries);
    return 0;
}
