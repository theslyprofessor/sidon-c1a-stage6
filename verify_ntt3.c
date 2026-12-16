#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

/*
 * Exact 3-prime 60-bit NTT/CRT + direct peak recomputation for C_1a at N = 8,388,608 (2N = 16,777,216).
 * P1 = 4179340454199820289 = 29 * 2^57 + 1 (g = 3)
 * P2 = 1945555039024054273 = 27 * 2^56 + 1 (g = 5)
 * P3 = 469762049           =  7 * 2^26 + 1 (g = 3)
 * Product P1 * P2 * P3 = 3.8197e45 >> max(h*h) ~ 1.24e37 (by 300,000,000x!).
 */

static inline uint64_t mul_mod(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)(((__uint128_t)a * b) % m);
}
static uint64_t pow_mod(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1;
    while (e) { if (e & 1) r = mul_mod(r, a, m); a = mul_mod(a, a, m); e >>= 1; }
    return r;
}
static void ntt(int n, uint64_t *a, uint64_t mod, uint64_t prim, int inv) {
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { uint64_t t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (int len = 2; len <= n; len <<= 1) {
        uint64_t wlen = pow_mod(prim, (mod - 1) / len, mod);
        if (inv) wlen = pow_mod(wlen, mod - 2, mod);
        int half = len >> 1;
        for (int i = 0; i < n; i += len) {
            uint64_t w = 1;
            for (int j = 0; j < half; j++) {
                uint64_t u = a[i + j];
                uint64_t v = mul_mod(a[i + j + half], w, mod);
                uint64_t x = u + v; if (x >= mod) x -= mod;
                uint64_t y = (u >= v) ? (u - v) : (u + mod - v);
                a[i + j] = x; a[i + j + half] = y;
                w = mul_mod(w, wlen, mod);
            }
        }
    }
    if (inv) {
        uint64_t inv_n = pow_mod(n, mod - 2, mod);
        for (int i = 0; i < n; i++) a[i] = mul_mod(a[i], inv_n, mod);
    }
}

/* 256-bit unsigned print via 128-bit split (val < 1.3e37 < 2^124, ACTUALLY FITS IN __uint128_t!!
   Wait: 2^128 = 3.402823669e38 > 1.24e37!! So val = r1 + t2*P1 + t3*P1*P2 FITS IN __uint128_t!!) */
static void print_u128(__uint128_t x) {
    if (x == 0) { putchar('0'); return; }
    char buf[64]; int p = 0;
    while (x > 0) { buf[p++] = '0' + (int)(x % 10); x /= 10; }
    while (p--) putchar(buf[p]);
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    const char *path = (argc > 1) ? argv[1] : "/tmp/wave108_c1a/s5.bin";
    int N = (argc > 2) ? atoi(argv[2]) : 8388608;
    int M = 2 * N;

    FILE *fp = fopen(path, "rb");
    if (!fp) { perror("fopen"); return 1; }
    uint64_t *h = (uint64_t *)malloc((size_t)N * sizeof(uint64_t));
    if (fread(h, sizeof(uint64_t), N, fp) != (size_t)N) { perror("fread"); return 1; }
    fclose(fp);

    const uint64_t P1 = 4179340454199820289ULL; /* 29 * 2^57 + 1, g=3 */
    const uint64_t P2 = 1945555039024054273ULL; /* 27 * 2^56 + 1, g=5 */
    const uint64_t P3 = 469762049ULL;           /*  7 * 2^26 + 1, g=3 */

    uint64_t *a1 = (uint64_t *)calloc(M, sizeof(uint64_t));
    uint64_t *a2 = (uint64_t *)calloc(M, sizeof(uint64_t));
    uint64_t *a3 = (uint64_t *)calloc(M, sizeof(uint64_t));
    __uint128_t S = 0;
    for (int i = 0; i < N; i++) {
        S += h[i];
        a1[i] = h[i] % P1;
        a2[i] = h[i] % P2;
        a3[i] = h[i] % P3;
    }
    ntt(M, a1, P1, 3, 0); for (int i = 0; i < M; i++) a1[i] = mul_mod(a1[i], a1[i], P1); ntt(M, a1, P1, 3, 1);
    ntt(M, a2, P2, 5, 0); for (int i = 0; i < M; i++) a2[i] = mul_mod(a2[i], a2[i], P2); ntt(M, a2, P2, 5, 1);
    ntt(M, a3, P3, 3, 0); for (int i = 0; i < M; i++) a3[i] = mul_mod(a3[i], a3[i], P3); ntt(M, a3, P3, 3, 1);

    uint64_t inv12 = pow_mod(P1 % P2, P2 - 2, P2);
    __uint128_t P12 = (__uint128_t)P1 * P2;
    uint64_t inv12_3 = pow_mod((uint64_t)(P12 % P3), P3 - 2, P3);

    __uint128_t maxM = 0;
    int bestk = 0, ties = 0;
    for (int k = 0; k < 2 * N - 1; k++) {
        uint64_t r1 = a1[k], r2 = a2[k], r3 = a3[k];
        uint64_t t2 = mul_mod((r2 + P2 - (r1 % P2)) % P2, inv12, P2);
        __uint128_t x12 = (__uint128_t)r1 + (__uint128_t)t2 * P1;
        uint64_t x12_mod3 = (uint64_t)(x12 % P3);
        uint64_t t3 = mul_mod((r3 + P3 - x12_mod3) % P3, inv12_3, P3);
        __uint128_t val = x12 + (__uint128_t)t3 * P12;
        if (val > maxM) { maxM = val; bestk = k; ties = 1; }
        else if (val == maxM) { ties++; }
    }
    free(a1); free(a2); free(a3);

    /* Direct O(N) recomputation at bestk to verify zero CRT/NTT bugs! */
    __uint128_t direct = 0;
    int lo = (bestk >= N) ? (bestk - N + 1) : 0;
    int hi = (bestk < N) ? bestk : (N - 1);
    for (int i = lo; i <= hi; i++) {
        direct += (__uint128_t)h[i] * (__uint128_t)h[bestk - i];
    }
    if (direct != maxM) {
        fprintf(stderr, "FATAL: direct != maxM!\n");
        return 2;
    }

    printf("N=%d\nS=", N); print_u128(S);
    printf("\nM="); print_u128(maxM);
    printf("\nk=%d\nties=%d\ndirect_match=1\n", bestk, ties);
    free(h);
    return 0;
}
