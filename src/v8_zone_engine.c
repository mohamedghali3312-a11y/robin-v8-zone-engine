#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <float.h>
#include <omp.h>

_Static_assert(LDBL_MANT_DIG >= 64, "Precision etendue 80-bit/128-bit requise !");

/* --- PARAMETRES DE LA ROUE V8 (2*3*5*7*11*13*17*19 = 9 699 690) --- */
#define V8_PERIOD       9699690ULL
#define V8_ODD_BITS     (V8_PERIOD / 2)          /* 4 849 845 bits */
#define V8_UNROLLED_LEN (V8_ODD_BITS)            /* 4 849 845 octets = 8 periodes completes */
#define V8_SEG_BYTES    1212462ULL               /* ~1,15 Mo (cache L2) */
#define V8_SEG_SPAN     (V8_SEG_BYTES * 16ULL)   /* 19 399 392 entiers par segment */
#define SEGS_PER_ZONE   1450ULL                  /* 1 Zone = ~28,12 milliards d'entiers */

static uint8_t v8_wheel_ring[V8_UNROLLED_LEN];

typedef struct {
    uint64_t prime_count;
    uint64_t first_prime;
    uint64_t max_prime;
    uint64_t max_gap;
    long double ln_N_lo;
    long double ln_sigma_hi;
} ZoneResult;

static inline void set_round_barrier(int mode) {
    __asm__ __volatile__("" ::: "memory");
    fesetround(mode);
    __asm__ __volatile__("" ::: "memory");
}

static inline long double force_eval_ld(long double x) {
    __asm__ __volatile__("" : "+t"(x) :: "memory");
    return x;
}

/* 1. Audit materiel IEEE-754 au demarrage */
void verify_hardware_fenv(void) {
    volatile long double one = 1.0L, three = 3.0L;

    set_round_barrier(FE_DOWNWARD);
    volatile long double down = force_eval_ld(one / three);

    set_round_barrier(FE_UPWARD);
    volatile long double up = force_eval_ld(one / three);

    set_round_barrier(FE_TONEAREST);

    if (!(down < up)) {
        fprintf(stderr, "[FATAL] Echec arrondi IEEE-754 : down=%La up=%La\n", down, up);
        exit(EXIT_FAILURE);
    }
    printf("[OK] Audit materiel IEEE-754 valide (Mantisse: %d bits | Ecart: %Le)\n",
           LDBL_MANT_DIG, up - down);
}

/* 2. Initialisation de l'anneau V8 avec symetrie miroir (sans debordement) */
static inline void set_bit(uint8_t* b, uint64_t i, uint8_t v) {
    if (v) b[i >> 3] |= (uint8_t)(1U << (i & 7));
    else   b[i >> 3] &= (uint8_t)~(1U << (i & 7));
}
static inline uint8_t get_bit(const uint8_t* b, uint64_t i) {
    return (b[i >> 3] >> (i & 7)) & 1U;
}

void init_v8_wheel(void) {
    memset(v8_wheel_ring, 0xFF, V8_UNROLLED_LEN);
    const uint32_t sp[] = {3, 5, 7, 11, 13, 17, 19};
    const uint64_t half = V8_ODD_BITS / 2;

    for (int i = 0; i < 7; i++) {
        for (uint64_t idx = (sp[i] - 1) / 2; idx <= half; idx += sp[i])
            set_bit(v8_wheel_ring, idx, 0);
    }
    for (uint64_t idx = 0; idx <= half; idx++) {
        set_bit(v8_wheel_ring, (V8_ODD_BITS - 1) - idx, get_bit(v8_wheel_ring, idx));
    }
    /* Recopie stricte dans les limites de V8_UNROLLED_LEN * 8 bits */
    const uint64_t total_bits = V8_UNROLLED_LEN * 8ULL;
    for (uint64_t p = 1; p < 8; p++) {
        uint64_t base = p * V8_ODD_BITS;
        for (uint64_t idx = 0; idx < V8_ODD_BITS && (base + idx) < total_bits; idx++)
            set_bit(v8_wheel_ring, base + idx, get_bit(v8_wheel_ring, idx));
    }
}

/* 3. Remplissage par repere glissant sur l'anneau V8 */
void fill_segment_v8(uint8_t* restrict buf, uint64_t seg_idx) {
    size_t off = (seg_idx * V8_SEG_BYTES) % V8_UNROLLED_LEN;
    if (off + V8_SEG_BYTES <= V8_UNROLLED_LEN) {
        memcpy(buf, v8_wheel_ring + off, V8_SEG_BYTES);
    } else {
        size_t first = V8_UNROLLED_LEN - off;
        memcpy(buf, v8_wheel_ring + off, first);
        memcpy(buf + first, v8_wheel_ring, V8_SEG_BYTES - first);
    }
}

/* 4. Generation dynamique des nombres premiers de base <= sqrt(max) */
uint32_t* get_base_primes(uint32_t limit, size_t* count) {
    uint8_t* comp = calloc((limit / 2) + 1, 1);
    if (!comp) exit(EXIT_FAILURE);

    for (uint32_t i = 3; i * i <= limit; i += 2)
        if (!comp[i >> 1])
            for (uint32_t j = i * i; j <= limit; j += 2 * i)
                comp[j >> 1] = 1;

    uint32_t* pr = malloc(((limit / 10) + 100) * sizeof(uint32_t));
    if (!pr) exit(EXIT_FAILURE);

    size_t c = 0;
    for (uint32_t i = 23; i <= limit; i += 2)
        if (!comp[i >> 1]) pr[c++] = i;
    free(comp);
    *count = c;
    return pr;
}

/* 5. Traitement d'un segment de 1,15 Mo */
ZoneResult eval_segment(uint64_t seg_idx, const uint32_t* bp, size_t n_bp) {
    uint64_t start = 1ULL + seg_idx * V8_SEG_SPAN;
    uint64_t end   = start + V8_SEG_SPAN - 2ULL;

    uint8_t* buf = malloc(V8_SEG_BYTES);
    if (!buf) exit(EXIT_FAILURE);

    fill_segment_v8(buf, seg_idx);
    if (seg_idx == 0) buf[0] &= ~1U; /* 1 n'est pas premier */

    for (size_t i = 0; i < n_bp; i++) {
        uint64_t p = bp[i], p2 = p * p;
        if (p2 > end) break;
        uint64_t first = (start > p2) ? start : p2;
        uint64_t rem = first % p;
        if (rem != 0) first += (p - rem);
        if ((first & 1ULL) == 0) first += p;

        for (uint64_t m = first; m <= end; m += 2 * p) {
            uint64_t b = (m - start) >> 1;
            buf[b >> 3] &= (uint8_t)~(1U << (b & 7));
        }
    }

    ZoneResult res = {0, 0, 0, 0, 0.0L, 0.0L};
    uint64_t prev_p = 0;

    set_round_barrier(FE_DOWNWARD);
    for (uint64_t idx = 0; idx < V8_SEG_BYTES * 8ULL; idx++) {
        if ((buf[idx >> 3] >> (idx & 7)) & 1U) {
            uint64_t p = start + (idx << 1);
            res.ln_N_lo += logl((long double)p);
            if (res.first_prime == 0) res.first_prime = p;
            if (prev_p > 0 && (p - prev_p) > res.max_gap) res.max_gap = p - prev_p;
            prev_p = p;
            res.max_prime = p;
            res.prime_count++;
        }
    }
    res.ln_N_lo = force_eval_ld(res.ln_N_lo);

    set_round_barrier(FE_UPWARD);
    for (uint64_t idx = 0; idx < V8_SEG_BYTES * 8ULL; idx++) {
        if ((buf[idx >> 3] >> (idx & 7)) & 1U) {
            long double lp = (long double)(start + (idx << 1));
            res.ln_sigma_hi += logl(lp / (lp - 1.0L));
        }
    }
    res.ln_sigma_hi = force_eval_ld(res.ln_sigma_hi);

    set_round_barrier(FE_TONEAREST);
    free(buf);
    return res;
}

/* 6. Export du micro-certificat Lean 4 */
void emit_lean_zone(uint64_t zone_id, uint64_t start_val, uint64_t end_val, ZoneResult z) {
    char fname[128];
    snprintf(fname, sizeof(fname), "LeanCerts/Zone_%llu_Cert.lean", (unsigned long long)zone_id);
    FILE* f = fopen(fname, "w");
    if (!f) return;

    int e_lo, e_sig;
    uint64_t m_lo  = (uint64_t)ldexpl(frexpl(z.ln_N_lo, &e_lo), 64);
    uint64_t m_sig = (uint64_t)ldexpl(frexpl(z.ln_sigma_hi, &e_sig), 64);

    fprintf(f, "-- Auto-generated Zone Certificate (V8 Sliding Engine)\n");
    fprintf(f, "def zone_%llu_primes : Nat := %llu\n", (unsigned long long)zone_id, (unsigned long long)z.prime_count);
    fprintf(f, "def zone_%llu_max_gap : Nat := %llu\n", (unsigned long long)zone_id, (unsigned long long)z.max_gap);
    fprintf(f, "def zone_%llu_range : Nat × Nat := (%llu, %llu)\n",
            (unsigned long long)zone_id, (unsigned long long)start_val, (unsigned long long)end_val);
    fprintf(f, "def zone_%llu_m_lnN_lo : Int := %llu\n", (unsigned long long)zone_id, (unsigned long long)m_lo);
    fprintf(f, "def zone_%llu_e_lnN_lo : Int := %d\n", (unsigned long long)zone_id, e_lo - 64);
    fprintf(f, "def zone_%llu_m_sig_hi : Int := %llu\n", (unsigned long long)zone_id, (unsigned long long)m_sig);
    fprintf(f, "def zone_%llu_e_sig_hi : Int := %d\n", (unsigned long long)zone_id, e_sig - 64);
    fclose(f);
}

int main(int argc, char** argv) {
    uint64_t zone_id = (argc > 1) ? strtoull(argv[1], NULL, 10) : 0ULL;

    verify_hardware_fenv();
    init_v8_wheel();

    uint64_t first_seg = zone_id * SEGS_PER_ZONE;
    uint64_t start_val = 1ULL + first_seg * V8_SEG_SPAN;
    uint64_t end_val   = start_val + SEGS_PER_ZONE * V8_SEG_SPAN - 2ULL;

    /* Borne dynamique sqrt(end_val) pour garantir la primalite exacte a toute echelle */
    uint32_t sieve_limit = (uint32_t)sqrtl((long double)end_val) + 100U;
    size_t n_bp = 0;
    uint32_t* bp = get_base_primes(sieve_limit, &n_bp);

    ZoneResult* segs = malloc(SEGS_PER_ZONE * sizeof(ZoneResult));
    if (!segs) exit(EXIT_FAILURE);

    #pragma omp parallel for schedule(dynamic, 1)
    for (uint64_t s = 0; s < SEGS_PER_ZONE; s++) {
        segs[s] = eval_segment(first_seg + s, bp, n_bp);
    }

    ZoneResult total = {0, 0, 0, 0, 0.0L, 0.0L};
    uint64_t last_prime = 0;

    if (zone_id == 0) {
        const uint64_t v8p[8] = {2, 3, 5, 7, 11, 13, 17, 19};
        total.prime_count = 8;
        total.max_gap = 4;
        last_prime = 19;
        set_round_barrier(FE_DOWNWARD);
        for (int i = 0; i < 8; i++) total.ln_N_lo += logl((long double)v8p[i]);
        set_round_barrier(FE_UPWARD);
        for (int i = 0; i < 8; i++) total.ln_sigma_hi += logl((long double)v8p[i] / (long double)(v8p[i] - 1ULL));
        set_round_barrier(FE_TONEAREST);
    }

    for (uint64_t s = 0; s < SEGS_PER_ZONE; s++) {
        total.prime_count += segs[s].prime_count;
        if (segs[s].max_gap > total.max_gap) total.max_gap = segs[s].max_gap;
        if (last_prime > 0 && segs[s].first_prime > 0) {
            uint64_t boundary_gap = segs[s].first_prime - last_prime;
            if (boundary_gap > total.max_gap) total.max_gap = boundary_gap;
        }
        if (segs[s].max_prime > 0) last_prime = segs[s].max_prime;
        total.max_prime = last_prime;

        set_round_barrier(FE_DOWNWARD);
        total.ln_N_lo += segs[s].ln_N_lo;
        set_round_barrier(FE_UPWARD);
        total.ln_sigma_hi += segs[s].ln_sigma_hi;
        set_round_barrier(FE_TONEAREST);
    }

    printf("[ZONE %llu] Intervalle [%llu, %llu] | Premiers: %llu | MaxGap: %llu\n",
           (unsigned long long)zone_id, (unsigned long long)start_val, (unsigned long long)end_val,
           (unsigned long long)total.prime_count, (unsigned long long)total.max_gap);

