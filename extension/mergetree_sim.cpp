// mergetree_sim.cpp
// Simula a mergetree do k-way Powersort (k = potencia de 2), sem
// ordenar os dados, só usa os tamanhos das runs. 
// Mede o custo de merge M e a fracao f_k do custo vinda de merges nao cheios (grau < k).
//
// Reutiliza os geradores de entrada do codigo dos autores
// (src/inputs.h) e replica a logica de powersort_4way.h
// (poder da fronteira, pilha, merge_down), generalizada para k = 2^m.
//
// A partir da raiz do repositorio (powersort/):
//   g++ -std=c++17 -O2 -Wall -Wextra -I./src extension/mergetree_sim.cpp -o extension/mergetree_sim
//   ./extension/mergetree_sim <n> <rp|runs-sqrtn> <reps> [seed]
// Testa k = 2, 4, 8, 16, 32, 64, 128 e 256.
// Saida: uma linha por k com medias sobre as repeticoes, e (com
// VERBOSE=1) os contadores da 1a entrada, para comparar com os dos autores.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include "inputs.h"

using namespace std;

static const size_t MIN_RUN_LEN = 24;

static vector<size_t> run_lengths(const int *A, size_t n) {
    vector<size_t> lens;
    size_t i = 0;

    while (i < n) {
        size_t j = i + 1;
        if (j < n) {
            if (A[j - 1] > A[j]) { while (j < n && A[j - 1] > A[j]) ++j; }
            else                 { while (j < n && A[j - 1] <= A[j]) ++j; }
        }
        size_t len = j - i;
        if (len < MIN_RUN_LEN) len = min(n - i, MIN_RUN_LEN);
        lens.push_back(len);
        i += len;
    }

    return lens;
}

static int node_power(size_t n, size_t beginA, size_t beginB, size_t endB, int m) {
    unsigned long l2 = beginA + beginB;
    unsigned long r2 = beginB + endB;
    unsigned a = (unsigned) ((l2 << 30) / n);
    unsigned b = (unsigned) ((r2 << 30) / n);
    return (__builtin_clz(a ^ b) - 1) / m + 1;
}

struct Result {
    long long M = 0;
    vector<long long> cnt, cost;
};

static Result simulate(const vector<size_t> &lens, size_t n, int k) {
    int m = __builtin_ctz(k);
    Result R;
    R.cnt.assign(k + 1, 0);
    R.cost.assign(k + 1, 0);
    struct E { size_t begin; int power; };
    vector<E> st;
    st.push_back({0, 0});
    size_t aBegin = 0, aEnd = lens[0];

    auto do_merge = [&](int c) {
        size_t begin = st[st.size() - c].begin;
        int d = c + 1;
        if (d > k) { fprintf(stderr, "erro: merge de grau %d > k=%d\n", d, k); exit(2); }
        R.cnt[d]++;
        R.cost[d] += (long long) (aEnd - begin);
        R.M += (long long) (aEnd - begin);
        aBegin = begin;
        st.resize(st.size() - c);
    };

    for (size_t i = 1; i < lens.size(); ++i) {
        size_t bBegin = aEnd, bEnd = bBegin + lens[i];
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
    return R;
}

int main(int argc, char **argv) {
    if (argc < 4) {
        cerr << "uso: " << argv[0] << " <n> <rp|runs-sqrtn> <reps> [seed]\n";
        return 1;
    }

    size_t n = (size_t) atoll(argv[1]);
    string input = argv[2];
    int reps = atoi(argv[3]);
    unsigned long seed = argc >= 5 ? (unsigned long) atoll(argv[4]) : 439569436534ul;
    bool verbose = getenv("VERBOSE") != nullptr;

    inputs::input_generator<int> *gen;
    if (input == "rp") gen = new inputs::random_permutations_generator<int>();
    else               gen = new inputs::random_runs_sqrt_n_generator<int>();

    const vector<int> ks = {2, 4, 8, 16, 32, 64, 128, 256}; // Mude para testar outros valores de k
    vector<double> sumM(ks.size(), 0), sumF(ks.size(), 0);
    int maxK = *max_element(ks.begin(), ks.end());
    vector<vector<double>> sumCnt(ks.size(), vector<double>(maxK + 1, 0));
    double sumRuns = 0;

    inputs::RNG rng(seed);
    int *A = nullptr;

    for (int r = 0; r < reps; ++r) {
        A = gen->next((int) n, rng, A);
        vector<size_t> lens = run_lengths(A, n);
        sumRuns += lens.size();

        for (size_t ki = 0; ki < ks.size(); ++ki) {
            int k = ks[ki];
            Result R = simulate(lens, n, k);
            long long nonfull = 0;
            for (int d = 2; d < k; ++d) nonfull += R.cost[d];
            sumM[ki] += (double) R.M;
            sumF[ki] += (double) nonfull / (double) R.M;
            for (int d = 2; d <= k; ++d) sumCnt[ki][d] += (double) R.cnt[d];
            if (verbose && r == 0) {
                printf("[1a entrada] k=%d runs=%zu M=%lld", k, lens.size(), R.M);
                for (int d = 2; d <= k; ++d)
                    if (R.cnt[d]) printf(" | grau %d: %lld merges, custo %lld", d, R.cnt[d], R.cost[d]);
                printf("\n");
            }
        }
    }
    delete[] A;

    printf("# n=%zu entrada=%s reps=%d seed=%lu  runs(media)=%.0f\n", n, input.c_str(), reps, seed, sumRuns / reps);
    printf("k, M_medio, M/M_2, 1/lg_k, f_k_medio(%%), merges_cheios_medio, merges_nao_cheios_medio\n");

    for (size_t ki = 0; ki < ks.size(); ++ki) {
        int k = ks[ki];
        double full = sumCnt[ki][k] / reps, non = 0;

        for (int d = 2; d < k; ++d) non += sumCnt[ki][d] / reps;
        printf("%d, %.0f, %.3f, %.3f, %.2f, %.0f, %.0f\n", k, sumM[ki] / reps, sumM[ki] / sumM[0],
               1.0 / log2((double) k), 100.0 * sumF[ki] / reps, full, non);
    }

    return 0;
}
