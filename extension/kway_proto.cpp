// kway_proto.cpp
// Prototipo de Powersort k-way GENERICO (k = 2^m) para inteiros, com merge por
// arvore de vencedores e sentinela +∞. A mesma implementacao serve para todos
// os k (2, 4, 8, 16, 32...).
//
// Reutiliza os geradores de entrada dos autores (src/inputs.h) e a logica de
// power/pilha/merge_down de powersort_4way.h.
//
// A partir da raiz do repositorio (powersort/):
//   g++ -std=c++17 -O2 -Wall -Wextra -I./src extension/kway_proto.cpp -o extension/kway_proto
//   ./extension/kway_proto <n> <rp|runs-sqrtn> <reps> [seed]
// Testa k = 2, 4, 8, 16, 32, 64, 128 e 256.
// Saida (CSV em stdout): k,rep,ms,M  (uma linha por execucao; a 1a repeticao
// e descartada, como no codigo dos autores) e um resumo em stderr.

#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>
#include "inputs.h"

using namespace std;

static const size_t MINRUN = 24;

static size_t next_run_end(int *A, size_t i, size_t n) {
    size_t j = i + 1;
    if (j < n) {
        if (A[j - 1] > A[j]) { while (j < n && A[j - 1] > A[j]) ++j; reverse(A + i, A + j); }
        else                 { while (j < n && A[j - 1] <= A[j]) ++j; }
    }
    size_t len = j - i;
    if (len < MINRUN) {
        size_t e = min(n, i + MINRUN);

        for (size_t t = i + len; t < e; ++t) {
            int v = A[t];
            size_t s = t;
            while (s > i && A[s - 1] > v) { A[s] = A[s - 1]; --s; }
            A[s] = v;
        }

        return e;
    }
    
    return j;
}

static inline int node_power(size_t n, size_t beginA, size_t beginB, size_t endB, int m) {
    unsigned long l2 = beginA + beginB, r2 = beginB + endB;
    unsigned a = (unsigned) ((l2 << 30) / n), b = (unsigned) ((r2 << 30) / n);
    return (__builtin_clz(a ^ b) - 1) / m + 1;
}

static void merge_d(int *A, const size_t *b, int d, size_t end, int *buf) {
    static int dummy = INT_MAX;
    int *cur[256];
    int *bp = buf;
    
    for (int i = 0; i < d; ++i) {
        size_t s = b[i], e = (i + 1 < d) ? b[i + 1] : end;
        memcpy(bp, A + s, (e - s) * sizeof(int));
        cur[i] = bp;
        bp += e - s;
        *bp++ = INT_MAX; // sentinela
    }

    int P = 1;
    while (P < d) P <<= 1;
    for (int i = d; i < P; ++i) cur[i] = &dummy;
    int node[512]; // 2*P <= 512, pois P <= 256
    for (int i = 0; i < P; ++i) node[P + i] = i;
    for (int j = P - 1; j >= 1; --j)
        node[j] = (*cur[node[2 * j]] <= *cur[node[2 * j + 1]]) ? node[2 * j] : node[2 * j + 1];
    size_t total = end - b[0];
    int *out = A + b[0];

    for (size_t t = 0; t < total; ++t) {
        int w = node[1];
        *out++ = *cur[w]++;

        for (int idx = (P + w) >> 1; idx >= 1; idx >>= 1) {
            int l = node[2 * idx], r = node[2 * idx + 1];
            node[idx] = (*cur[l] <= *cur[r]) ? l : r;
        }
    }
}

struct Stats { long long M = 0; };

static void powersort_k(int *A, size_t n, int k, int *buf, Stats *S) {
    int m = __builtin_ctz(k);
    struct E { size_t begin; int power; };
    static vector<E> st;
    st.clear();
    st.push_back({0, 0});
    size_t aBegin = 0, aEnd = next_run_end(A, 0, n);
    size_t b[256];

    auto do_merge = [&](int c) {
        for (int i = 0; i < c; ++i) b[i] = st[st.size() - c + i].begin;
        b[c] = aBegin;
        merge_d(A, b, c + 1, aEnd, buf);
        if (S) S->M += (long long) (aEnd - b[0]);
        aBegin = b[0];
        st.resize(st.size() - c);
    };

    while (aEnd < n) {
        size_t bBegin = aEnd, bEnd = next_run_end(A, bBegin, n);
        int p = node_power(n, aBegin, bBegin, bEnd, m);

        while (st.back().power > p) {
            int c = 1;
            while (st[st.size() - 1 - c].power == st.back().power) ++c;
            do_merge(c);
        }

        st.push_back({aBegin, p});
        aBegin = bBegin;
        aEnd = bEnd;
    }

    long nR = (long) st.size();
    if (k > 2) {
        long rem = (nR - 1) % (k - 1);
        if (rem) do_merge((int) rem);
    }

    while (st.size() > 1) do_merge(k - 1);
}

int main(int argc, char **argv) {
    if (argc < 4) { cerr << "uso: " << argv[0] << " <n> <rp|runs-sqrtn> <reps> [seed]\n"; return 1; }
    size_t n = (size_t) atoll(argv[1]);
    string input = argv[2];
    int reps = atoi(argv[3]);
    unsigned long seed = argc >= 5 ? (unsigned long) atoll(argv[4]) : 439569436534ul;

    inputs::input_generator<int> *gen;
    if (input == "rp") gen = new inputs::random_permutations_generator<int>();
    else               gen = new inputs::random_runs_sqrt_n_generator<int>();

    const vector<int> ks = {2, 4, 8, 16, 32, 64, 128, 256}; // Mude para testar outros valores de k
    vector<int> work(n), buf(n + 256);
    inputs::RNG rng(seed);
    int *A = nullptr;
    vector<vector<double>> times(ks.size());
    printf("k,rep,ms,M\n");

    for (int r = 0; r < reps; ++r) {
        A = gen->next((int) n, rng, A);

        for (size_t q = 0; q < ks.size(); ++q) {
            size_t ki = (q + r) % ks.size();
            int k = ks[ki];
            memcpy(work.data(), A, n * sizeof(int));
            Stats S;
            auto t0 = chrono::high_resolution_clock::now();
            powersort_k(work.data(), n, k, buf.data(), &S);
            auto t1 = chrono::high_resolution_clock::now();
            double ms = chrono::duration_cast<chrono::nanoseconds>(t1 - t0).count() / 1e6;

            for (size_t i = 0; i < n; ++i)
                if (work[i] != (int) i + 1) { fprintf(stderr, "ERRO: saida nao ordenada (k=%d)\n", k); return 3; }

            if (r == 0) fprintf(stderr, "[1a entrada] k=%d M=%lld\n", k, S.M);
            if (r != 0) { // descarta a 1a repeticao
                times[ki].push_back(ms);
                printf("%d,%d,%.4f,%lld\n", k, r, ms, S.M);
            }
        }
    }

    fprintf(stderr, "# n=%zu entrada=%s reps=%d (1a descartada)\n", n, input.c_str(), reps);
    fprintf(stderr, "k, media_ms, desvio_ms, ic95_ms, ms/(n lg n)*1e6\n");

    for (size_t ki = 0; ki < ks.size(); ++ki) {
        auto &v = times[ki];
        double mean = 0; for (double x : v) mean += x; mean /= v.size();
        double var = 0; for (double x : v) var += (x - mean) * (x - mean); var /= (v.size() - 1);
        double sd = sqrt(var), ic = 1.96 * sd / sqrt((double) v.size());
        fprintf(stderr, "%d, %.3f, %.3f, %.3f, %.3f\n", ks[ki], mean, sd, ic,
                mean / (n * log2((double) n)) * 1e6);
    }
    return 0;
}
