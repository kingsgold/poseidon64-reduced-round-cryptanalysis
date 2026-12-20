/*
 * Standalone ISO C99 Verifier for Poseidon-64 (Poseidon2 over Goldilocks)
 *
 * Target specification:
 *   - Field: Goldilocks prime p = 2^64 - 2^32 + 1 = 0xffffffff00000001
 *   - S-box: S(x) = x^7 mod p (d = 7)
 *   - State widths supported: t = 8 (compression/sponge target) and t = 12 (KAT)
 *   - Official full parameters: RF = 8, RP = 22
 *
 * Design properties:
 *   - Strictly ISO C99 (-std=c99 -O2 -Wall -Wextra -Werror -pedantic)
 *   - Zero GNU extensions (no __uint128_t; uses portable 32-bit limb multiplication)
 *   - Zero external dependencies (standard C99 libc headers only; includes built-in
 *     Keccak-f[1600]/SHAKE128, 80-bit Grain LFSR, Gaussian elimination mod p,
 *     weak internal-matrix checks, permutation inversion, and strict JSON parser)
 *   - Zero shared code with verifier/verify_poseidon64.py or r03/wiedemann_r03.c
 *
 * Usage:
 *   ./verify_poseidon64_c99 --self-test
 *   ./verify_poseidon64_c99 --witness <path/to/witness.json>
 */

#include <ctype.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ========================================================================= */
/* 1. Goldilocks Field Arithmetic (Strict ISO C99, Zero __uint128_t)         */
/* ========================================================================= */

#define GOLDILOCKS_P     UINT64_C(0xFFFFFFFF00000001)
#define GOLDILOCKS_EPS   UINT64_C(0x00000000FFFFFFFF)
#define POSEIDON2_D      7
#define POSEIDON2_D_INV  UINT64_C(10540996611094048183)
#define OFFICIAL_RF      8
#define OFFICIAL_RP      22
#define MAX_TOTAL_ROUNDS 256
#define MAX_SPONGE_BLKS  4096

static uint64_t add_mod_p(uint64_t a, uint64_t b) {
    /* Assumes a < P and b < P. */
    uint64_t s = a + b;
    if (s < a) {
        /* Wrapped past 2^64: subtract 2^64 and add 2^64 mod p = EPS.
         * Since a <= P-1 and b <= P-1, a + b - 2^64 + EPS = a + b - P <= P - 2 < P. */
        return s + GOLDILOCKS_EPS;
    }
    if (s >= GOLDILOCKS_P) {
        return s - GOLDILOCKS_P;
    }
    return s;
}

static uint64_t sub_mod_p(uint64_t a, uint64_t b) {
    /* Assumes a < P and b < P. */
    return (a >= b) ? (a - b) : (a + (GOLDILOCKS_P - b));
}

static uint64_t reduce_u128_mod_p(uint64_t hi, uint64_t lo) {
    /* Exact reduction of (hi * 2^64 + lo) mod P:
     *   2^64  = EPS (mod P)
     *   2^96  = 2^32 * (2^32 - 1) = 2^64 - 2^32 = P - 1 = -1 (mod P)
     * So hi * 2^64 + lo = lo + (hi & 0xffffffff) * EPS - (hi >> 32) (mod P). */
    uint64_t lo_r = (lo >= GOLDILOCKS_P) ? (lo - GOLDILOCKS_P) : lo;
    uint64_t hi_lo = hi & UINT64_C(0xFFFFFFFF);
    uint64_t hi_hi = hi >> 32;
    /* Max value of hi_lo * EPS is (2^32 - 1)^2 = 2^64 - 2^33 + 1 < P. */
    uint64_t mid_term = hi_lo * GOLDILOCKS_EPS;
    uint64_t sum = add_mod_p(lo_r, mid_term);
    return sub_mod_p(sum, hi_hi);
}

static uint64_t mul_mod_p(uint64_t a, uint64_t b) {
    uint64_t a0 = a & UINT64_C(0xFFFFFFFF);
    uint64_t a1 = a >> 32;
    uint64_t b0 = b & UINT64_C(0xFFFFFFFF);
    uint64_t b1 = b >> 32;

    uint64_t p00 = a0 * b0;
    uint64_t p01 = a0 * b1;
    uint64_t p10 = a1 * b0;
    uint64_t p11 = a1 * b1;

    uint64_t mid = (p00 >> 32) + (p01 & UINT64_C(0xFFFFFFFF)) + (p10 & UINT64_C(0xFFFFFFFF));
    uint64_t lo = (mid << 32) | (p00 & UINT64_C(0xFFFFFFFF));
    uint64_t hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
    return reduce_u128_mod_p(hi, lo);
}

static uint64_t pow_mod_p(uint64_t base, uint64_t exp) {
    uint64_t acc = 1;
    uint64_t cur = (base >= GOLDILOCKS_P) ? (base % GOLDILOCKS_P) : base;
    while (exp > 0) {
        if (exp & 1U) {
            acc = mul_mod_p(acc, cur);
        }
        cur = mul_mod_p(cur, cur);
        exp >>= 1;
    }
    return acc;
}

static uint64_t inv_mod_p(uint64_t a) {
    return pow_mod_p(a, GOLDILOCKS_P - 2);
}

static uint64_t sbox_pow7(uint64_t x) {
    uint64_t x2 = mul_mod_p(x, x);
    uint64_t x4 = mul_mod_p(x2, x2);
    uint64_t x6 = mul_mod_p(x4, x2);
    return mul_mod_p(x6, x);
}

/* Arbitrary-modulus 64-bit arithmetic for deterministic Miller-Rabin check. */
static uint64_t add_mod_u64(uint64_t a, uint64_t b, uint64_t mod) {
    a %= mod;
    b %= mod;
    return (a >= mod - b) ? (a - (mod - b)) : (a + b);
}

static uint64_t mul_mod_u64(uint64_t a, uint64_t b, uint64_t mod) {
    uint64_t res = 0;
    a %= mod;
    while (b > 0) {
        if (b & 1U) {
            res = add_mod_u64(res, a, mod);
        }
        a = add_mod_u64(a, a, mod);
        b >>= 1;
    }
    return res;
}

static uint64_t pow_mod_u64(uint64_t a, uint64_t exp, uint64_t mod) {
    uint64_t res = 1 % mod;
    a %= mod;
    while (exp > 0) {
        if (exp & 1U) {
            res = mul_mod_u64(res, a, mod);
        }
        a = mul_mod_u64(a, a, mod);
        exp >>= 1;
    }
    return res;
}

static bool is_prime_deterministic_u64(uint64_t n) {
    static const uint64_t small_primes[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    static const uint64_t bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    size_t i;
    uint64_t d;
    int s = 0;

    if (n < 2) {
        return false;
    }
    for (i = 0; i < sizeof(small_primes) / sizeof(small_primes[0]); ++i) {
        if (n == small_primes[i]) {
            return true;
        }
        if (n % small_primes[i] == 0) {
            return false;
        }
    }
    d = n - 1;
    while ((d & 1U) == 0) {
        d >>= 1;
        s += 1;
    }
    for (i = 0; i < sizeof(bases) / sizeof(bases[0]); ++i) {
        uint64_t a = bases[i] % n;
        uint64_t x;
        int r;
        bool composite = true;
        if (a == 0) {
            continue;
        }
        x = pow_mod_u64(a, d, n);
        if (x == 1 || x == n - 1) {
            continue;
        }
        for (r = 0; r < s - 1; ++r) {
            x = mul_mod_u64(x, x, n);
            if (x == n - 1) {
                composite = false;
                break;
            }
        }
        if (composite) {
            return false;
        }
    }
    return true;
}

/* ========================================================================= */
/* 2. Pure ISO C99 Keccak-f[1600] & SHAKE128 (FIPS 202)                      */
/* ========================================================================= */

static uint64_t rotl64(uint64_t x, unsigned int n) {
    return (n == 0U) ? x : ((x << n) | (x >> (64U - n)));
}

static void keccak_f1600(uint64_t state[25]) {
    static const uint64_t rc[24] = {
        UINT64_C(0x0000000000000001), UINT64_C(0x0000000000008082),
        UINT64_C(0x800000000000808a), UINT64_C(0x8000000080008000),
        UINT64_C(0x000000000000808b), UINT64_C(0x0000000080000001),
        UINT64_C(0x8000000080008081), UINT64_C(0x8000000000008009),
        UINT64_C(0x000000000000008a), UINT64_C(0x0000000000000088),
        UINT64_C(0x0000000080008009), UINT64_C(0x000000008000000a),
        UINT64_C(0x000000008000808b), UINT64_C(0x800000000000008b),
        UINT64_C(0x8000000000008089), UINT64_C(0x8000000000008003),
        UINT64_C(0x8000000000008002), UINT64_C(0x8000000000000080),
        UINT64_C(0x000000000000800a), UINT64_C(0x800000008000000a),
        UINT64_C(0x8000000080008081), UINT64_C(0x8000000000008080),
        UINT64_C(0x0000000080000001), UINT64_C(0x8000000080008008)
    };
    static const unsigned int rho_rot[24] = {
        1, 3, 6, 10, 15, 21, 28, 36, 45, 55, 2, 14,
        27, 41, 56, 8, 25, 43, 62, 18, 39, 61, 20, 44
    };
    static const unsigned int pi_lane[24] = {
        10, 7, 11, 17, 18, 3, 5, 16, 8, 21, 24, 4,
        15, 23, 19, 13, 12, 2, 20, 14, 22, 9, 6, 1
    };
    int round;

    for (round = 0; round < 24; ++round) {
        uint64_t C[5], D[5], t;
        int x, y;
        size_t i;

        for (x = 0; x < 5; ++x) {
            C[x] = state[x] ^ state[x + 5] ^ state[x + 10] ^ state[x + 15] ^ state[x + 20];
        }
        for (x = 0; x < 5; ++x) {
            D[x] = C[(x + 4) % 5] ^ rotl64(C[(x + 1) % 5], 1U);
            for (y = 0; y < 25; y += 5) {
                state[y + x] ^= D[x];
            }
        }

        t = state[1];
        for (i = 0; i < 24; ++i) {
            unsigned int j = pi_lane[i];
            uint64_t tmp = state[j];
            state[j] = rotl64(t, rho_rot[i]);
            t = tmp;
        }

        for (y = 0; y < 25; y += 5) {
            uint64_t b[5];
            for (x = 0; x < 5; ++x) {
                b[x] = state[y + x];
            }
            for (x = 0; x < 5; ++x) {
                state[y + x] = b[x] ^ ((~b[(x + 1) % 5]) & b[(x + 2) % 5]);
            }
        }

        state[0] ^= rc[round];
    }
}

static void shake128_squeeze16(const uint8_t *msg, size_t msg_len, uint8_t out[16]) {
    enum { SHAKE128_RATE = 168 };
    uint64_t state[25];
    size_t pos = 0;
    size_t i;

    memset(state, 0, sizeof(state));
    for (i = 0; i < msg_len; ++i) {
        state[pos >> 3] ^= ((uint64_t)msg[i]) << (8U * (pos & 7U));
        pos += 1;
        if (pos == SHAKE128_RATE) {
            keccak_f1600(state);
            pos = 0;
        }
    }
    /* FIPS 202 SHAKE128 domain separation suffix 0x1F + pad10*1 final bit 0x80 */
    state[pos >> 3] ^= UINT64_C(0x1F) << (8U * (pos & 7U));
    state[(SHAKE128_RATE - 1) >> 3] ^= UINT64_C(0x80) << (8U * ((SHAKE128_RATE - 1) & 7U));
    keccak_f1600(state);

    for (i = 0; i < 16; ++i) {
        out[i] = (uint8_t)((state[i >> 3] >> (8U * (i & 7U))) & 0xFFU);
    }
}

static uint64_t le_bytes16_mod_p(const uint8_t buf[16]) {
    uint64_t lo = 0;
    uint64_t hi = 0;
    size_t i;
    for (i = 0; i < 8; ++i) {
        lo |= ((uint64_t)buf[i]) << (8U * i);
        hi |= ((uint64_t)buf[8 + i]) << (8U * i);
    }
    return reduce_u128_mod_p(hi, lo);
}

/* ========================================================================= */
/* 3. Official HorizenLabs Specification Constants                           */
/* ========================================================================= */

static const uint64_t M4_COEFFS[4][4] = {
    {5, 7, 1, 3},
    {4, 6, 1, 1},
    {1, 3, 5, 7},
    {1, 1, 4, 6}
};

static const uint64_t MAT_DIAG8_M_1[8] = {
    UINT64_C(12216033376705242021), UINT64_C(2072934925475504800),
    UINT64_C(16432743296706583078), UINT64_C(1287600597097751715),
    UINT64_C(10482065724875379356), UINT64_C(3057917794534811537),
    UINT64_C(4460508886913832365),  UINT64_C(4574242228824269566)
};

static const uint64_t RC8_HEAD[4][8] = {
    {UINT64_C(0xdd5743e7f2a5a5d9), UINT64_C(0xcb3a864e58ada44b), UINT64_C(0xffa2449ed32f8cdc), UINT64_C(0x42025f65d6bd13ee), UINT64_C(0x7889175e25506323), UINT64_C(0x34b98bb03d24b737), UINT64_C(0xbdcc535ecc4faa2a), UINT64_C(0x5b20ad869fc0d033)},
    {UINT64_C(0xf1dda5b9259dfcb4), UINT64_C(0x27515210be112d59), UINT64_C(0x4227d1718c766c3f), UINT64_C(0x26d333161a5bd794), UINT64_C(0x49b938957bf4b026), UINT64_C(0x4a56b5938b213669), UINT64_C(0x1120426b48c8353d), UINT64_C(0x6b323c3f10a56cad)},
    {UINT64_C(0xce57d6245ddca6b2), UINT64_C(0xb1fc8d402bba1eb1), UINT64_C(0xb5c5096ca959bd04), UINT64_C(0x6db55cd306d31f7f), UINT64_C(0xc49d293a81cb9641), UINT64_C(0x1ce55a4fe979719f), UINT64_C(0xa92e60a9d178a4d1), UINT64_C(0x002cc64973bcfd8c)},
    {UINT64_C(0xcea721cce82fb11b), UINT64_C(0xe5b55eb8098ece81), UINT64_C(0x4e30525c6f1ddd66), UINT64_C(0x43c6702827070987), UINT64_C(0xaca68430a7b5762a), UINT64_C(0x3674238634df9c93), UINT64_C(0x88cee1c825e33433), UINT64_C(0xde99ae8d74b57176)}
};

static const uint64_t RC8_MID[22] = {
    UINT64_C(0x488897d85ff51f56), UINT64_C(0x1140737ccb162218),
    UINT64_C(0xa7eeb9215866ed35), UINT64_C(0x9bd2976fee49fcc9),
    UINT64_C(0xc0c8f0de580a3fcc), UINT64_C(0x4fb2dae6ee8fc793),
    UINT64_C(0x343a89f35f37395b), UINT64_C(0x223b525a77ca72c8),
    UINT64_C(0x56ccb62574aaa918), UINT64_C(0xc4d507d8027af9ed),
    UINT64_C(0xa080673cf0b7e95c), UINT64_C(0xf0184884eb70dcf8),
    UINT64_C(0x044f10b0cb3d5c69), UINT64_C(0xe9e3f7993938f186),
    UINT64_C(0x1b761c80e772f459), UINT64_C(0x606cec607a1b5fac),
    UINT64_C(0x14a0c2e1d45f03cd), UINT64_C(0x4eace8855398574f),
    UINT64_C(0xf905ca7103eff3e6), UINT64_C(0xf8c8f8d20862c059),
    UINT64_C(0xb524fe8bdd678e5a), UINT64_C(0xfbb7865901a1ec41)
};

static const uint64_t RC8_TAIL[4][8] = {
    {UINT64_C(0x014ef1197d341346), UINT64_C(0x9725e20825d07394), UINT64_C(0xfdb25aef2c5bae3b), UINT64_C(0xbe5402dc598c971e), UINT64_C(0x93a5711f04cdca3d), UINT64_C(0xc45a9a5b2f8fb97b), UINT64_C(0xfe8946a924933545), UINT64_C(0x2af997a27369091c)},
    {UINT64_C(0xaa62c88e0b294011), UINT64_C(0x058eb9d810ce9f74), UINT64_C(0xb3cb23eced349ae4), UINT64_C(0xa3648177a77b4a84), UINT64_C(0x43153d905992d95d), UINT64_C(0xf4e2a97cda44aa4b), UINT64_C(0x5baa2702b908682f), UINT64_C(0x082923bdf4f750d1)},
    {UINT64_C(0x98ae09a325893803), UINT64_C(0xf8a6475077968838), UINT64_C(0xceb0735bf00b2c5f), UINT64_C(0x0a1a5d953888e072), UINT64_C(0x2fcb190489f94475), UINT64_C(0xb5be06270dec69fc), UINT64_C(0x739cb934b09acf8b), UINT64_C(0x537750b75ec7f25b)},
    {UINT64_C(0xe9dd318bae1f3961), UINT64_C(0xf7462137299efe1a), UINT64_C(0xb1f6b8eee9adb940), UINT64_C(0xbdebcc8a809dfe6b), UINT64_C(0x40fc1f791b178113), UINT64_C(0x3ac1c3362d014864), UINT64_C(0x9a016184bdb8aeba), UINT64_C(0x95f2394459fbc25e)}
};

static const uint64_t MAT_DIAG12_M_1[12] = {
    UINT64_C(14102670999874605824), UINT64_C(15585654191999307702),
    UINT64_C(940187017142450255),   UINT64_C(8747386241522630711),
    UINT64_C(6750641561540124747),  UINT64_C(7440998025584530007),
    UINT64_C(6136358134615751536),  UINT64_C(12413576830284969611),
    UINT64_C(11675438539028694709), UINT64_C(17580553691069642926),
    UINT64_C(892707462476851331),   UINT64_C(15167485180850043744)
};

static const uint64_t RC12_HEAD[4][12] = {
    {UINT64_C(0x13dcf33aba214f46), UINT64_C(0x30b3b654a1da6d83), UINT64_C(0x1fc634ada6159b56), UINT64_C(0x937459964dc03466), UINT64_C(0xedd2ef2ca7949924), UINT64_C(0xede9affde0e22f68), UINT64_C(0x8515b9d6bac9282d), UINT64_C(0x6b5c07b4e9e900d8), UINT64_C(0x1ec66368838c8a08), UINT64_C(0x9042367d80d1fbab), UINT64_C(0x400283564a3c3799), UINT64_C(0x4a00be0466bca75e)},
    {UINT64_C(0x7913beee58e3817f), UINT64_C(0xf545e88532237d90), UINT64_C(0x22f8cb8736042005), UINT64_C(0x6f04990e247a2623), UINT64_C(0xfe22e87ba37c38cd), UINT64_C(0xd20e32c85ffe2815), UINT64_C(0x117227674048fe73), UINT64_C(0x4e9fb7ea98a6b145), UINT64_C(0xe0866c232b8af08b), UINT64_C(0x00bbc77916884964), UINT64_C(0x7031c0fb990d7116), UINT64_C(0x240a9e87cf35108f)},
    {UINT64_C(0x2e6363a5a12244b3), UINT64_C(0x5e1c3787d1b5011c), UINT64_C(0x4132660e2a196e8b), UINT64_C(0x3a013b648d3d4327), UINT64_C(0xf79839f49888ea43), UINT64_C(0xfe85658ebafe1439), UINT64_C(0xb6889825a14240bd), UINT64_C(0x578453605541382b), UINT64_C(0x4508cda8f6b63ce9), UINT64_C(0x9c3ef35848684c91), UINT64_C(0x0812bde23c87178c), UINT64_C(0xfe49638f7f722c14)},
    {UINT64_C(0x8e3f688ce885cbf5), UINT64_C(0xb8e110acf746a87d), UINT64_C(0xb4b2e8973a6dabef), UINT64_C(0x9e714c5da3d462ec), UINT64_C(0x6438f9033d3d0c15), UINT64_C(0x24312f7cf1a27199), UINT64_C(0x23f843bb47acbf71), UINT64_C(0x9183f11a34be9f01), UINT64_C(0x839062fbb9d45dbf), UINT64_C(0x24b56e7e6c2e43fa), UINT64_C(0xe1683da61c962a72), UINT64_C(0xa95c63971a19bfa7)}
};

static const uint64_t RC12_MID[22] = {
    UINT64_C(0x4adf842aa75d4316), UINT64_C(0xf8fbb871aa4ab4eb),
    UINT64_C(0x68e85b6eb2dd6aeb), UINT64_C(0x07a0b06b2d270380),
    UINT64_C(0xd94e0228bd282de4), UINT64_C(0x8bdd91d3250c5278),
    UINT64_C(0x209c68b88bba778f), UINT64_C(0xb5e18cdab77f3877),
    UINT64_C(0xb296a3e808da93fa), UINT64_C(0x8370ecbda11a327e),
    UINT64_C(0x3f9075283775dad8), UINT64_C(0xb78095bb23c6aa84),
    UINT64_C(0x3f36b9fe72ad4e5f), UINT64_C(0x69bc96780b10b553),
    UINT64_C(0x3f1d341f2eb7b881), UINT64_C(0x4e939e9815838818),
    UINT64_C(0xda366b3ae2a31604), UINT64_C(0xbc89db1e7287d509),
    UINT64_C(0x6102f411f9ef5659), UINT64_C(0x58725c5e7ac1f0ab),
    UINT64_C(0x0df5856c798883e7), UINT64_C(0xf7bb62a8da4c961b)
};

static const uint64_t RC12_TAIL[4][12] = {
    {UINT64_C(0xc68be7c94882a24d), UINT64_C(0xaf996d5d5cdaedd9), UINT64_C(0x9717f025e7daf6a5), UINT64_C(0x6436679e6e7216f4), UINT64_C(0x8a223d99047af267), UINT64_C(0xbb512e35a133ba9a), UINT64_C(0xfbbf44097671aa03), UINT64_C(0xf04058ebf6811e61), UINT64_C(0x5cca84703fac7ffb), UINT64_C(0x9b55c7945de6469f), UINT64_C(0x8e05bf09808e934f), UINT64_C(0x2ea900de876307d7)},
    {UINT64_C(0x7748fff2b38dfb89), UINT64_C(0x6b99a676dd3b5d81), UINT64_C(0xac4bb7c627cf7c13), UINT64_C(0xadb6ebe5e9e2f5ba), UINT64_C(0x2d33378cafa24ae3), UINT64_C(0x1e5b73807543f8c2), UINT64_C(0x09208814bfebb10f), UINT64_C(0x782e64b6bb5b93dd), UINT64_C(0xadd5a48eac90b50f), UINT64_C(0xadd4c54c736ea4b1), UINT64_C(0xd58dbb86ed817fd8), UINT64_C(0x6d5ed1a533f34ddd)},
    {UINT64_C(0x28686aa3e36b7cb9), UINT64_C(0x591abd3476689f36), UINT64_C(0x047d766678f13875), UINT64_C(0xa2a11112625f5b49), UINT64_C(0x21fd10a3f8304958), UINT64_C(0xf9b40711443b0280), UINT64_C(0xd2697eb8b2bde88e), UINT64_C(0x3493790b51731b3f), UINT64_C(0x11caf9dd73764023), UINT64_C(0x7acfb8f72878164e), UINT64_C(0x744ec4db23cefc26), UINT64_C(0x1e00e58f422c6340)},
    {UINT64_C(0x21dd28d906a62dda), UINT64_C(0xf32a46ab5f465b5f), UINT64_C(0xbfce13201f3f7e6b), UINT64_C(0xf30d2e7adb5304e2), UINT64_C(0xecdf4ee4abad48e9), UINT64_C(0xf94e82182d395019), UINT64_C(0x4ee52e3744d887c5), UINT64_C(0xa1341c7cac0083b2), UINT64_C(0x2302fb26c30c834a), UINT64_C(0xaea3c587273bf7d3), UINT64_C(0xf798e24961823ec7), UINT64_C(0x962deba3e9a2cd94)}
};

static const uint64_t KAT12_INPUT[12] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11};
static const uint64_t KAT12_OUTPUT[12] = {
    UINT64_C(138186169299091649),   UINT64_C(2237493815125627916),
    UINT64_C(7098449130000758157),  UINT64_C(16681569560651424230),
    UINT64_C(2885694034573886267),  UINT64_C(1987263728465303211),
    UINT64_C(4895658260063552408),  UINT64_C(16782691522897809445),
    UINT64_C(6250362358359317026),  UINT64_C(8723968546836371205),
    UINT64_C(17025428646788054631), UINT64_C(7660698892044183277)
};

/* ========================================================================= */
/* 4. Grain LFSR, Official Slicing, and Survey SHAKE128 Round Constants      */
/* ========================================================================= */

typedef struct {
    uint8_t state[80];
    size_t head;
} GrainLFSR;

static void grain_push_bits(GrainLFSR *g, size_t *pos, uint64_t val, int width) {
    int i;
    for (i = width - 1; i >= 0; --i) {
        g->state[*pos] = (uint8_t)((val >> (unsigned int)i) & 1U);
        *pos += 1;
    }
}

static uint8_t grain_step(GrainLFSR *g) {
    uint8_t b0  = g->state[(g->head + 0U) % 80U];
    uint8_t b13 = g->state[(g->head + 13U) % 80U];
    uint8_t b23 = g->state[(g->head + 23U) % 80U];
    uint8_t b38 = g->state[(g->head + 38U) % 80U];
    uint8_t b51 = g->state[(g->head + 51U) % 80U];
    uint8_t b62 = g->state[(g->head + 62U) % 80U];
    uint8_t nb = (uint8_t)(b62 ^ b51 ^ b38 ^ b23 ^ b13 ^ b0);
    g->state[g->head] = nb;
    g->head = (g->head + 1U) % 80U;
    return nb;
}

static uint8_t grain_next_bit(GrainLFSR *g) {
    uint8_t nb = grain_step(g);
    while (nb == 0U) {
        (void)grain_step(g);
        nb = grain_step(g);
    }
    return grain_step(g);
}

static uint64_t grain_rand_elem(GrainLFSR *g) {
    for (;;) {
        uint64_t val = 0;
        int i;
        for (i = 0; i < 64; ++i) {
            val = (val << 1) | (uint64_t)grain_next_bit(g);
        }
        if (val < GOLDILOCKS_P) {
            return val;
        }
    }
}

static void generate_grain_lfsr_rc(int t, int r_f, int r_p, uint64_t *rc_out) {
    GrainLFSR g;
    size_t pos = 0;
    int i, r, k;
    int rf_half = r_f / 2;

    g.head = 0;
    grain_push_bits(&g, &pos, 1U, 2);             /* field = 1 (F_p) */
    grain_push_bits(&g, &pos, 0U, 4);             /* sbox = 0 (x^d) */
    grain_push_bits(&g, &pos, 64U, 12);           /* n_bits = 64 */
    grain_push_bits(&g, &pos, (uint64_t)t, 12);   /* t */
    grain_push_bits(&g, &pos, (uint64_t)r_f, 10); /* r_f */
    grain_push_bits(&g, &pos, (uint64_t)r_p, 10); /* r_p */
    for (i = 0; i < 30; ++i) {
        g.state[pos++] = 1U;
    }

    for (i = 0; i < 160; ++i) {
        (void)grain_step(&g);
    }

    r = 0;
    for (i = 0; i < rf_half; ++i, ++r) {
        for (k = 0; k < t; ++k) {
            rc_out[r * t + k] = grain_rand_elem(&g);
        }
    }
    for (i = 0; i < r_p; ++i, ++r) {
        rc_out[r * t + 0] = grain_rand_elem(&g);
        for (k = 1; k < t; ++k) {
            rc_out[r * t + k] = 0;
        }
    }
    for (i = 0; i < rf_half; ++i, ++r) {
        for (k = 0; k < t; ++k) {
            rc_out[r * t + k] = grain_rand_elem(&g);
        }
    }
}

static bool generate_shake128_rc(int t, int r_f, int r_p, int instance_idx, uint64_t *rc_out) {
    int rf_half = r_f / 2;
    int total_r = r_f + r_p;
    int r, k;

    if (instance_idx < 0) {
        return false;
    }
    for (r = 0; r < total_r; ++r) {
        bool is_partial = (r >= rf_half && r < rf_half + r_p);
        for (k = 0; k < t; ++k) {
            if (is_partial && k > 0) {
                rc_out[r * t + k] = 0;
            } else {
                char msg[128];
                uint8_t digest[16];
                int n = snprintf(
                    msg, sizeof(msg),
                    "Poseidon2|18446744069414584321|%d|%d|%d|official|7|%d|%d|%d",
                    t, r_f, r_p, instance_idx, r, k
                );
                if (n <= 0 || (size_t)n >= sizeof(msg)) {
                    return false;
                }
                shake128_squeeze16((const uint8_t *)msg, (size_t)n, digest);
                rc_out[r * t + k] = le_bytes16_mod_p(digest);
            }
        }
    }
    return true;
}

static bool slice_official_rc8(int r_f, int r_p, uint64_t *rc_out) {
    int rf_half, r, i, k;
    if (r_f < 0 || (r_f % 2) != 0 || r_f > OFFICIAL_RF || r_p < 0 || r_p > OFFICIAL_RP) {
        return false;
    }
    rf_half = r_f / 2;
    r = 0;
    for (i = 0; i < rf_half; ++i, ++r) {
        for (k = 0; k < 8; ++k) {
            rc_out[r * 8 + k] = RC8_HEAD[i][k];
        }
    }
    for (i = 0; i < r_p; ++i, ++r) {
        rc_out[r * 8 + 0] = RC8_MID[i];
        for (k = 1; k < 8; ++k) {
            rc_out[r * 8 + k] = 0;
        }
    }
    for (i = 0; i < rf_half; ++i, ++r) {
        int tail_idx = (4 - rf_half) + i;
        for (k = 0; k < 8; ++k) {
            rc_out[r * 8 + k] = RC8_TAIL[tail_idx][k];
        }
    }
    return true;
}

/* ========================================================================= */
/* 5. Poseidon2 Linear Layers, Matrix Security, Permutation, and Hash Modes  */
/* ========================================================================= */

static void build_external_matrix(int t, uint64_t mat[12][12]) {
    int blocks = t / 4;
    int bi, bj, i, j;
    memset(mat, 0, sizeof(uint64_t) * 12U * 12U);
    for (bi = 0; bi < blocks; ++bi) {
        for (bj = 0; bj < blocks; ++bj) {
            uint64_t scale = (bi == bj) ? 2U : 1U;
            for (i = 0; i < 4; ++i) {
                for (j = 0; j < 4; ++j) {
                    mat[4 * bi + i][4 * bj + j] = mul_mod_p(scale, M4_COEFFS[i][j]);
                }
            }
        }
    }
}

static void build_internal_matrix(const uint64_t *diag_m_1, int t, uint64_t mat[12][12]) {
    int i, j;
    memset(mat, 0, sizeof(uint64_t) * 12U * 12U);
    for (i = 0; i < t; ++i) {
        for (j = 0; j < t; ++j) {
            mat[i][j] = (i == j) ? add_mod_p(diag_m_1[i], 1U) : 1U;
        }
    }
}

static void mat_mul_vec_sq(int t, uint64_t mat[12][12], const uint64_t *v, uint64_t *out) {
    uint64_t tmp[12];
    int i, j;
    for (i = 0; i < t; ++i) {
        uint64_t acc = 0;
        for (j = 0; j < t; ++j) {
            acc = add_mod_p(acc, mul_mod_p(mat[i][j], v[j]));
        }
        tmp[i] = acc;
    }
    for (i = 0; i < t; ++i) {
        out[i] = tmp[i];
    }
}

static void mat_mul_sq(int t, uint64_t a[12][12], uint64_t b[12][12], uint64_t out[12][12]) {
    uint64_t tmp[12][12];
    int i, j, k;
    for (i = 0; i < t; ++i) {
        for (j = 0; j < t; ++j) {
            uint64_t acc = 0;
            for (k = 0; k < t; ++k) {
                acc = add_mod_p(acc, mul_mod_p(a[i][k], b[k][j]));
            }
            tmp[i][j] = acc;
        }
    }
    for (i = 0; i < t; ++i) {
        for (j = 0; j < t; ++j) {
            out[i][j] = tmp[i][j];
        }
    }
}

static int mat_rank_and_inv(int n, uint64_t mat[12][12], uint64_t inv_out[12][12]) {
    uint64_t aug[12][24];
    int i, j, col, r, rank = 0;

    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            aug[i][j] = mat[i][j] % GOLDILOCKS_P;
            aug[i][n + j] = (i == j) ? 1U : 0U;
        }
    }

    for (col = 0; col < n; ++col) {
        int piv = -1;
        uint64_t inv_p;
        for (r = rank; r < n; ++r) {
            if (aug[r][col] != 0) {
                piv = r;
                break;
            }
        }
        if (piv < 0) {
            continue;
        }
        if (piv != rank) {
            int c;
            for (c = 0; c < 2 * n; ++c) {
                uint64_t tmp = aug[rank][c];
                aug[rank][c] = aug[piv][c];
                aug[piv][c] = tmp;
            }
        }
        inv_p = inv_mod_p(aug[rank][col]);
        for (j = 0; j < 2 * n; ++j) {
            aug[rank][j] = mul_mod_p(aug[rank][j], inv_p);
        }
        for (r = 0; r < n; ++r) {
            if (r != rank && aug[r][col] != 0) {
                uint64_t factor = aug[r][col];
                int c;
                for (c = 0; c < 2 * n; ++c) {
                    aug[r][c] = sub_mod_p(aug[r][c], mul_mod_p(factor, aug[rank][c]));
                }
            }
        }
        rank += 1;
    }

    if (rank == n && inv_out != NULL) {
        for (i = 0; i < n; ++i) {
            for (j = 0; j < n; ++j) {
                inv_out[i][j] = aug[i][n + j];
            }
        }
    }
    return rank;
}

static int mat_row_rank_mod_p(int rows, int cols, uint64_t mat[12][12]) {
    uint64_t work[12][12];
    int i, j, col, r, rank = 0;

    for (i = 0; i < rows; ++i) {
        for (j = 0; j < cols; ++j) {
            work[i][j] = mat[i][j] % GOLDILOCKS_P;
        }
    }
    for (col = 0; col < cols && rank < rows; ++col) {
        int piv = -1;
        uint64_t inv_p;
        for (r = rank; r < rows; ++r) {
            if (work[r][col] != 0) {
                piv = r;
                break;
            }
        }
        if (piv < 0) {
            continue;
        }
        if (piv != rank) {
            int c;
            for (c = col; c < cols; ++c) {
                uint64_t tmp = work[rank][c];
                work[rank][c] = work[piv][c];
                work[piv][c] = tmp;
            }
        }
        inv_p = inv_mod_p(work[rank][col]);
        for (j = col; j < cols; ++j) {
            work[rank][j] = mul_mod_p(work[rank][j], inv_p);
        }
        for (r = rank + 1; r < rows; ++r) {
            if (work[r][col] != 0) {
                uint64_t f = work[r][col];
                int c;
                for (c = col; c < cols; ++c) {
                    work[r][c] = sub_mod_p(work[r][c], mul_mod_p(f, work[rank][c]));
                }
            }
        }
        rank += 1;
    }
    return rank;
}

static bool check_internal_matrix_security(const uint64_t *diag, int t, char *err, size_t err_sz) {
    uint64_t mat_i[12][12];
    uint64_t krylov[12][12];
    uint64_t mat_pow[12][12];
    uint64_t cur[12];
    int i, j, power;

    if (t != 8 && t != 12) {
        snprintf(err, err_sz, "Unsupported t=%d", t);
        return false;
    }
    for (i = 0; i < t; ++i) {
        if (diag[i] >= GOLDILOCKS_P) {
            snprintf(err, err_sz, "diag_m_1[%d] out of field", i);
            return false;
        }
        if (diag[i] == 0) {
            snprintf(err, err_sz, "Weak internal matrix: diag_m_1[%d] == 0", i);
            return false;
        }
    }
    for (i = 1; i < t; ++i) {
        for (j = i + 1; j < t; ++j) {
            if (diag[i] == diag[j]) {
                snprintf(err, err_sz, "Weak internal matrix: duplicate diag_m_1[%d]==diag_m_1[%d]", i, j);
                return false;
            }
        }
    }
    build_internal_matrix(diag, t, mat_i);
    if (mat_rank_and_inv(t, mat_i, NULL) != t) {
        snprintf(err, err_sz, "Weak internal matrix: singular M_I");
        return false;
    }

    memset(cur, 0, sizeof(cur));
    cur[0] = 1;
    for (i = 0; i < t; ++i) {
        uint64_t s = 0;
        for (j = 0; j < t; ++j) {
            krylov[i][j] = cur[j];
            s = add_mod_p(s, cur[j]);
        }
        for (j = 0; j < t; ++j) {
            cur[j] = add_mod_p(s, mul_mod_p(cur[j], diag[j]));
        }
    }
    if (mat_rank_and_inv(t, krylov, NULL) != t) {
        snprintf(err, err_sz, "Weak internal matrix: Krylov observability rank < t");
        return false;
    }

    memcpy(mat_pow, mat_i, sizeof(mat_pow));
    for (power = 2; power <= 2 * t; ++power) {
        bool lane0_decoupled = true;
        mat_mul_sq(t, mat_pow, mat_i, mat_pow);
        for (j = 1; j < t; ++j) {
            if (mat_pow[0][j] != 0) {
                lane0_decoupled = false;
                break;
            }
        }
        if (lane0_decoupled) {
            snprintf(err, err_sz, "Weak internal matrix: M_I^%d decouples lane 0", power);
            return false;
        }
    }
    return true;
}

static void matmul_m4_inplace(uint64_t *state, int t) {
    int blocks = t / 4;
    int b;
    for (b = 0; b < blocks; ++b) {
        int s = 4 * b;
        uint64_t x0 = state[s + 0], x1 = state[s + 1], x2 = state[s + 2], x3 = state[s + 3];
        uint64_t t0 = add_mod_p(x0, x1);
        uint64_t t1 = add_mod_p(x2, x3);
        uint64_t t2 = add_mod_p(add_mod_p(x1, x1), t1);
        uint64_t t3 = add_mod_p(add_mod_p(x3, x3), t0);
        uint64_t t1_2 = add_mod_p(t1, t1);
        uint64_t t1_4 = add_mod_p(t1_2, t1_2);
        uint64_t t0_2 = add_mod_p(t0, t0);
        uint64_t t0_4 = add_mod_p(t0_2, t0_2);
        uint64_t t4 = add_mod_p(t1_4, t3);
        uint64_t t5 = add_mod_p(t0_4, t2);
        uint64_t t6 = add_mod_p(t3, t5);
        uint64_t t7 = add_mod_p(t2, t4);
        state[s + 0] = t6;
        state[s + 1] = t5;
        state[s + 2] = t7;
        state[s + 3] = t4;
    }
}

static void matmul_external_inplace(uint64_t *state, int t) {
    matmul_m4_inplace(state, t);
    if (t > 4) {
        int blocks = t / 4;
        uint64_t stored[4];
        int l, j, i;
        for (l = 0; l < 4; ++l) {
            uint64_t acc = state[l];
            for (j = 1; j < blocks; ++j) {
                acc = add_mod_p(acc, state[4 * j + l]);
            }
            stored[l] = acc;
        }
        for (i = 0; i < t; ++i) {
            state[i] = add_mod_p(state[i], stored[i & 3]);
        }
    }
}

static void matmul_internal_inplace(uint64_t *state, const uint64_t *diag_m_1, int t) {
    uint64_t sum = 0;
    int i;
    for (i = 0; i < t; ++i) {
        sum = add_mod_p(sum, state[i]);
    }
    for (i = 0; i < t; ++i) {
        state[i] = add_mod_p(mul_mod_p(state[i], diag_m_1[i]), sum);
    }
}

typedef struct {
    int t;
    int r_f;
    int r_p;
    uint64_t diag_m_1[12];
    uint64_t *rc; /* (r_f + r_p) * t entries */
} Poseidon2Inst;

static bool init_poseidon2_instance(
    Poseidon2Inst *inst,
    int t,
    int r_f,
    int r_p,
    const char *rc_mode,
    int instance_idx,
    const uint64_t *custom_diag,
    bool has_custom_diag,
    bool require_official,
    char *err,
    size_t err_sz
) {
    const uint64_t *official_diag;
    int total_r;
    int i;

    memset(inst, 0, sizeof(*inst));
    if (t != 8 && t != 12) {
        snprintf(err, err_sz, "Only official Goldilocks t=8 or t=12 supported, got t=%d", t);
        return false;
    }
    if (r_f < 0 || (r_f % 2) != 0) {
        snprintf(err, err_sz, "r_f must be a non-negative even integer, got %d", r_f);
        return false;
    }
    if (r_p < 0) {
        snprintf(err, err_sz, "r_p must be non-negative, got %d", r_p);
        return false;
    }
    total_r = r_f + r_p;
    if (total_r > MAX_TOTAL_ROUNDS) {
        snprintf(err, err_sz, "r_f + r_p=%d exceeds MAX_TOTAL_ROUNDS=%d", total_r, MAX_TOTAL_ROUNDS);
        return false;
    }

    official_diag = (t == 8) ? MAT_DIAG8_M_1 : MAT_DIAG12_M_1;
    if (!has_custom_diag) {
        memcpy(inst->diag_m_1, official_diag, sizeof(uint64_t) * (size_t)t);
    } else {
        memcpy(inst->diag_m_1, custom_diag, sizeof(uint64_t) * (size_t)t);
        if (require_official) {
            for (i = 0; i < t; ++i) {
                if (inst->diag_m_1[i] != official_diag[i]) {
                    snprintf(err, err_sz, "Non-official internal matrix diagonal rejected under require_official_matrix=true");
                    return false;
                }
            }
        }
    }

    if (!check_internal_matrix_security(inst->diag_m_1, t, err, err_sz)) {
        return false;
    }

    inst->t = t;
    inst->r_f = r_f;
    inst->r_p = r_p;
    if (total_r > 0) {
        inst->rc = (uint64_t *)calloc((size_t)(total_r * t), sizeof(uint64_t));
        if (inst->rc == NULL) {
            snprintf(err, err_sz, "Out of memory allocating round constants");
            return false;
        }
    }

    if (strcmp(rc_mode, "grain_lfsr") == 0) {
        generate_grain_lfsr_rc(t, r_f, r_p, inst->rc);
    } else if (strcmp(rc_mode, "official_slice") == 0) {
        if (t != 8) {
            free(inst->rc);
            inst->rc = NULL;
            snprintf(err, err_sz, "official_slice is only defined for t=8");
            return false;
        }
        if (!slice_official_rc8(r_f, r_p, inst->rc)) {
            free(inst->rc);
            inst->rc = NULL;
            snprintf(err, err_sz, "Invalid (r_f=%d, r_p=%d) for official_slice", r_f, r_p);
            return false;
        }
    } else if (strcmp(rc_mode, "shake128") == 0) {
        if (!generate_shake128_rc(t, r_f, r_p, instance_idx, inst->rc)) {
            free(inst->rc);
            inst->rc = NULL;
            snprintf(err, err_sz, "Failed to generate shake128 round constants");
            return false;
        }
    } else {
        free(inst->rc);
        inst->rc = NULL;
        snprintf(err, err_sz, "Unknown rc_mode '%s'", rc_mode);
        return false;
    }

    return true;
}

static void free_poseidon2_instance(Poseidon2Inst *inst) {
    free(inst->rc);
    inst->rc = NULL;
}

static void poseidon2_permutation(const Poseidon2Inst *inst, const uint64_t *in, uint64_t *out) {
    int t = inst->t;
    int rf_half = inst->r_f / 2;
    int r = 0, round, i;
    uint64_t state[12];

    for (i = 0; i < t; ++i) {
        state[i] = in[i];
    }
    matmul_external_inplace(state, t);

    for (round = 0; round < rf_half; ++round, ++r) {
        const uint64_t *rc_row = &inst->rc[r * t];
        for (i = 0; i < t; ++i) {
            state[i] = sbox_pow7(add_mod_p(state[i], rc_row[i]));
        }
        matmul_external_inplace(state, t);
    }
    for (round = 0; round < inst->r_p; ++round, ++r) {
        state[0] = sbox_pow7(add_mod_p(state[0], inst->rc[r * t + 0]));
        matmul_internal_inplace(state, inst->diag_m_1, t);
    }
    for (round = 0; round < rf_half; ++round, ++r) {
        const uint64_t *rc_row = &inst->rc[r * t];
        for (i = 0; i < t; ++i) {
            state[i] = sbox_pow7(add_mod_p(state[i], rc_row[i]));
        }
        matmul_external_inplace(state, t);
    }
    for (i = 0; i < t; ++i) {
        out[i] = state[i];
    }
}

static bool poseidon2_permutation_inverse(const Poseidon2Inst *inst, const uint64_t *out_vec, uint64_t *in_out) {
    int t = inst->t;
    int rf_half = inst->r_f / 2;
    uint64_t me[12][12], mi[12][12], me_inv[12][12], mi_inv[12][12];
    uint64_t state[12];
    int r, round, i;

    build_external_matrix(t, me);
    build_internal_matrix(inst->diag_m_1, t, mi);
    if (mat_rank_and_inv(t, me, me_inv) != t || mat_rank_and_inv(t, mi, mi_inv) != t) {
        return false;
    }

    for (i = 0; i < t; ++i) {
        state[i] = out_vec[i];
    }
    r = inst->r_f + inst->r_p - 1;
    for (round = 0; round < rf_half; ++round, --r) {
        const uint64_t *rc_row = &inst->rc[r * t];
        mat_mul_vec_sq(t, me_inv, state, state);
        for (i = 0; i < t; ++i) {
            state[i] = sub_mod_p(pow_mod_p(state[i], POSEIDON2_D_INV), rc_row[i]);
        }
    }
    for (round = 0; round < inst->r_p; ++round, --r) {
        mat_mul_vec_sq(t, mi_inv, state, state);
        state[0] = sub_mod_p(pow_mod_p(state[0], POSEIDON2_D_INV), inst->rc[r * t + 0]);
    }
    for (round = 0; round < rf_half; ++round, --r) {
        const uint64_t *rc_row = &inst->rc[r * t];
        mat_mul_vec_sq(t, me_inv, state, state);
        for (i = 0; i < t; ++i) {
            state[i] = sub_mod_p(pow_mod_p(state[i], POSEIDON2_D_INV), rc_row[i]);
        }
    }
    mat_mul_vec_sq(t, me_inv, state, state);
    for (i = 0; i < t; ++i) {
        in_out[i] = state[i];
    }
    return true;
}

static void compression_hash(const Poseidon2Inst *inst, const uint64_t *x, int out_len, uint64_t *out) {
    uint64_t y[12];
    int i;
    poseidon2_permutation(inst, x, y);
    for (i = 0; i < out_len; ++i) {
        out[i] = add_mod_p(y[i], x[i]);
    }
}

static void sponge_hash_single_block(
    const Poseidon2Inst *inst,
    const uint64_t *msg,
    int rate,
    const uint64_t *iv,
    int out_len,
    uint64_t *out
) {
    uint64_t inp[12];
    uint64_t y[12];
    int i;
    for (i = 0; i < rate; ++i) {
        inp[i] = msg[i];
    }
    for (i = rate; i < inst->t; ++i) {
        inp[i] = iv[i - rate];
    }
    poseidon2_permutation(inst, inp, y);
    for (i = 0; i < out_len; ++i) {
        out[i] = y[i];
    }
}

static void sponge_hash_blocks(
    const Poseidon2Inst *inst,
    const uint64_t *blocks,
    int num_blocks,
    int rate,
    const uint64_t *iv,
    int out_len,
    uint64_t *out
) {
    uint64_t state[12];
    int b, i;
    for (i = 0; i < rate; ++i) {
        state[i] = 0;
    }
    for (i = rate; i < inst->t; ++i) {
        state[i] = iv[i - rate];
    }
    for (b = 0; b < num_blocks; ++b) {
        const uint64_t *blk = &blocks[b * rate];
        for (i = 0; i < rate; ++i) {
            state[i] = add_mod_p(state[i], blk[i]);
        }
        poseidon2_permutation(inst, state, state);
    }
    for (i = 0; i < out_len; ++i) {
        out[i] = state[i];
    }
}

/* ========================================================================= */
/* 6. Strict Zero-Dependency JSON Parser                                     */
/* ========================================================================= */

typedef enum {
    J_NULL = 0,
    J_BOOL,
    J_UINT,
    J_NEG_INT,
    J_FLOAT,
    J_STRING,
    J_ARRAY,
    J_OBJECT
} JType;

typedef struct JNode JNode;

struct JNode {
    JType type;
    bool bval;
    uint64_t uval;
    char *sval;
    JNode **items;
    char **keys;
    size_t len;
    size_t cap;
};

typedef struct {
    const char *p;
    char err[256];
} JParser;

static void json_free(JNode *node) {
    size_t i;
    if (node == NULL) {
        return;
    }
    if (node->type == J_STRING) {
        free(node->sval);
    } else if (node->type == J_ARRAY) {
        for (i = 0; i < node->len; ++i) {
            json_free(node->items[i]);
        }
        free(node->items);
    } else if (node->type == J_OBJECT) {
        for (i = 0; i < node->len; ++i) {
            free(node->keys[i]);
            json_free(node->items[i]);
        }
        free(node->keys);
        free(node->items);
    }
    free(node);
}

static JNode *json_new(JType type) {
    JNode *n = (JNode *)calloc(1U, sizeof(JNode));
    if (n != NULL) {
        n->type = type;
    }
    return n;
}

static void json_skip_ws(JParser *jp) {
    while (*jp->p == ' ' || *jp->p == '\t' || *jp->p == '\n' || *jp->p == '\r') {
        jp->p += 1;
    }
}

static char *json_parse_raw_string(JParser *jp) {
    size_t cap = 64, len = 0;
    char *buf;
    if (*jp->p != '"') {
        snprintf(jp->err, sizeof(jp->err), "Expected '\"' in JSON string");
        return NULL;
    }
    jp->p += 1;
    buf = (char *)malloc(cap);
    if (buf == NULL) {
        snprintf(jp->err, sizeof(jp->err), "Out of memory parsing JSON string");
        return NULL;
    }
    while (*jp->p != '\0' && *jp->p != '"') {
        unsigned char c = (unsigned char)(*jp->p);
        char out_c;
        if (c < 0x20U) {
            free(buf);
            snprintf(jp->err, sizeof(jp->err), "Unescaped control char in JSON string");
            return NULL;
        }
        if (c == '\\') {
            jp->p += 1;
            switch (*jp->p) {
                case '"':  out_c = '"'; break;
                case '\\': out_c = '\\'; break;
                case '/':  out_c = '/'; break;
                case 'b':  out_c = '\b'; break;
                case 'f':  out_c = '\f'; break;
                case 'n':  out_c = '\n'; break;
                case 'r':  out_c = '\r'; break;
                case 't':  out_c = '\t'; break;
                case 'u': {
                    unsigned int code = 0;
                    int k;
                    for (k = 1; k <= 4; ++k) {
                        char hc = jp->p[k];
                        unsigned int v;
                        if (hc >= '0' && hc <= '9') v = (unsigned int)(hc - '0');
                        else if (hc >= 'a' && hc <= 'f') v = (unsigned int)(hc - 'a' + 10);
                        else if (hc >= 'A' && hc <= 'F') v = (unsigned int)(hc - 'A' + 10);
                        else {
                            free(buf);
                            snprintf(jp->err, sizeof(jp->err), "Invalid \\u escape in JSON string");
                            return NULL;
                        }
                        code = (code << 4) | v;
                    }
                    jp->p += 4;
                    if (code == 0U) {
                        free(buf);
                        snprintf(jp->err, sizeof(jp->err), "Embedded NUL byte (\\u0000) in JSON string rejected");
                        return NULL;
                    }
                    out_c = (code < 0x80U) ? (char)code : '?';
                    break;
                }
                default:
                    free(buf);
                    snprintf(jp->err, sizeof(jp->err), "Invalid JSON escape");
                    return NULL;
            }
            jp->p += 1;
        } else {
            out_c = (char)c;
            jp->p += 1;
        }
        if (len + 2U > cap) {
            char *nb;
            cap *= 2U;
            nb = (char *)realloc(buf, cap);
            if (nb == NULL) {
                free(buf);
                snprintf(jp->err, sizeof(jp->err), "Out of memory growing JSON string");
                return NULL;
            }
            buf = nb;
        }
        buf[len++] = out_c;
    }
    if (*jp->p != '"') {
        free(buf);
        snprintf(jp->err, sizeof(jp->err), "Unterminated JSON string");
        return NULL;
    }
    jp->p += 1;
    buf[len] = '\0';
    return buf;
}

static JNode *json_parse_value(JParser *jp, int depth);

static JNode *json_parse_number(JParser *jp) {
    bool neg = false;
    bool is_float = false;
    uint64_t val = 0;
    bool overflow = false;

    if (*jp->p == '-') {
        neg = true;
        jp->p += 1;
    }
    if (!isdigit((unsigned char)*jp->p)) {
        snprintf(jp->err, sizeof(jp->err), "Invalid JSON number syntax");
        return NULL;
    }
    if (*jp->p == '0') {
        jp->p += 1;
        if (isdigit((unsigned char)*jp->p)) {
            snprintf(jp->err, sizeof(jp->err), "Leading zero in JSON number");
            return NULL;
        }
    } else {
        while (isdigit((unsigned char)*jp->p)) {
            uint64_t d = (uint64_t)(*jp->p - '0');
            if (!neg) {
                if (val > (UINT64_MAX - d) / 10U) {
                    overflow = true;
                } else {
                    val = val * 10U + d;
                }
            }
            jp->p += 1;
        }
    }

    if (*jp->p == '.') {
        is_float = true;
        jp->p += 1;
        if (!isdigit((unsigned char)*jp->p)) {
            snprintf(jp->err, sizeof(jp->err), "Invalid fraction in JSON number");
            return NULL;
        }
        while (isdigit((unsigned char)*jp->p)) {
            jp->p += 1;
        }
    }
    if (*jp->p == 'e' || *jp->p == 'E') {
        is_float = true;
        jp->p += 1;
        if (*jp->p == '+' || *jp->p == '-') {
            jp->p += 1;
        }
        if (!isdigit((unsigned char)*jp->p)) {
            snprintf(jp->err, sizeof(jp->err), "Invalid exponent in JSON number");
            return NULL;
        }
        while (isdigit((unsigned char)*jp->p)) {
            jp->p += 1;
        }
    }

    if (is_float) {
        return json_new(J_FLOAT);
    }
    if (neg) {
        return json_new(J_NEG_INT);
    }
    if (overflow) {
        /* Represent > UINT64_MAX numbers as J_FLOAT/non-uint so strict uint64 checks reject cleanly. */
        return json_new(J_FLOAT);
    }
    {
        JNode *n = json_new(J_UINT);
        if (n != NULL) {
            n->uval = val;
        }
        return n;
    }
}

static JNode *json_parse_value(JParser *jp, int depth) {
    if (depth > 32) {
        snprintf(jp->err, sizeof(jp->err), "JSON nesting depth exceeded");
        return NULL;
    }
    json_skip_ws(jp);
    if (*jp->p == '\0') {
        snprintf(jp->err, sizeof(jp->err), "Unexpected end of JSON");
        return NULL;
    }
    if (strncmp(jp->p, "null", 4) == 0) {
        jp->p += 4;
        return json_new(J_NULL);
    }
    if (strncmp(jp->p, "true", 4) == 0) {
        JNode *n = json_new(J_BOOL);
        if (n != NULL) n->bval = true;
        jp->p += 4;
        return n;
    }
    if (strncmp(jp->p, "false", 5) == 0) {
        JNode *n = json_new(J_BOOL);
        if (n != NULL) n->bval = false;
        jp->p += 5;
        return n;
    }
    if (*jp->p == '"') {
        char *s = json_parse_raw_string(jp);
        JNode *n;
        if (s == NULL) {
            return NULL;
        }
        n = json_new(J_STRING);
        if (n == NULL) {
            free(s);
            return NULL;
        }
        n->sval = s;
        return n;
    }
    if (*jp->p == '-' || isdigit((unsigned char)*jp->p)) {
        return json_parse_number(jp);
    }
    if (*jp->p == '[') {
        JNode *arr = json_new(J_ARRAY);
        if (arr == NULL) {
            return NULL;
        }
        jp->p += 1;
        json_skip_ws(jp);
        if (*jp->p == ']') {
            jp->p += 1;
            return arr;
        }
        for (;;) {
            JNode *elem = json_parse_value(jp, depth + 1);
            if (elem == NULL) {
                json_free(arr);
                return NULL;
            }
            if (arr->len == arr->cap) {
                size_t nc = (arr->cap == 0U) ? 8U : (arr->cap * 2U);
                JNode **ni = (JNode **)realloc(arr->items, nc * sizeof(JNode *));
                if (ni == NULL) {
                    json_free(elem);
                    json_free(arr);
                    snprintf(jp->err, sizeof(jp->err), "OOM in JSON array");
                    return NULL;
                }
                arr->items = ni;
                arr->cap = nc;
            }
            arr->items[arr->len++] = elem;
            json_skip_ws(jp);
            if (*jp->p == ',') {
                jp->p += 1;
                continue;
            }
            if (*jp->p == ']') {
                jp->p += 1;
                return arr;
            }
            json_free(arr);
            snprintf(jp->err, sizeof(jp->err), "Expected ',' or ']' in JSON array");
            return NULL;
        }
    }
    if (*jp->p == '{') {
        JNode *obj = json_new(J_OBJECT);
        if (obj == NULL) {
            return NULL;
        }
        jp->p += 1;
        json_skip_ws(jp);
        if (*jp->p == '}') {
            jp->p += 1;
            return obj;
        }
        for (;;) {
            char *key;
            JNode *val;
            size_t i;
            json_skip_ws(jp);
            key = json_parse_raw_string(jp);
            if (key == NULL) {
                json_free(obj);
                return NULL;
            }
            for (i = 0; i < obj->len; ++i) {
                if (strcmp(obj->keys[i], key) == 0) {
                    free(key);
                    json_free(obj);
                    snprintf(jp->err, sizeof(jp->err), "Duplicate key in JSON object");
                    return NULL;
                }
            }
            json_skip_ws(jp);
            if (*jp->p != ':') {
                free(key);
                json_free(obj);
                snprintf(jp->err, sizeof(jp->err), "Expected ':' in JSON object");
                return NULL;
            }
            jp->p += 1;
            val = json_parse_value(jp, depth + 1);
            if (val == NULL) {
                free(key);
                json_free(obj);
                return NULL;
            }
            if (obj->len == obj->cap) {
                size_t nc = (obj->cap == 0U) ? 8U : (obj->cap * 2U);
                char **nk = (char **)realloc(obj->keys, nc * sizeof(char *));
                JNode **ni;
                if (nk == NULL) {
                    free(key);
                    json_free(val);
                    json_free(obj);
                    snprintf(jp->err, sizeof(jp->err), "OOM in JSON object keys");
                    return NULL;
                }
                obj->keys = nk;
                ni = (JNode **)realloc(obj->items, nc * sizeof(JNode *));
                if (ni == NULL) {
                    free(key);
                    json_free(val);
                    json_free(obj);
                    snprintf(jp->err, sizeof(jp->err), "OOM in JSON object values");
                    return NULL;
                }
                obj->items = ni;
                obj->cap = nc;
            }
            obj->keys[obj->len] = key;
            obj->items[obj->len] = val;
            obj->len += 1;
            json_skip_ws(jp);
            if (*jp->p == ',') {
                jp->p += 1;
                continue;
            }
            if (*jp->p == '}') {
                jp->p += 1;
                return obj;
            }
            json_free(obj);
            snprintf(jp->err, sizeof(jp->err), "Expected ',' or '}' in JSON object");
            return NULL;
        }
    }
    snprintf(jp->err, sizeof(jp->err), "Unexpected character in JSON");
    return NULL;
}

static JNode *json_parse_str(const char *text, char *err, size_t err_sz) {
    JParser jp;
    JNode *root;
    jp.p = text;
    jp.err[0] = '\0';
    root = json_parse_value(&jp, 0);
    if (root == NULL) {
        snprintf(err, err_sz, "%s", jp.err[0] ? jp.err : "JSON parse error");
        return NULL;
    }
    json_skip_ws(&jp);
    if (*jp.p != '\0') {
        json_free(root);
        snprintf(err, err_sz, "Trailing non-whitespace tokens after JSON root");
        return NULL;
    }
    return root;
}

static const JNode *json_obj_get(const JNode *obj, const char *key) {
    size_t i;
    if (obj == NULL || obj->type != J_OBJECT) {
        return NULL;
    }
    for (i = 0; i < obj->len; ++i) {
        if (strcmp(obj->keys[i], key) == 0) {
            return obj->items[i];
        }
    }
    return NULL;
}

static bool json_get_int_range(const JNode *n, int min_v, int max_v, int *out, const char *name, char *err, size_t err_sz) {
    if (n == NULL || n->type != J_UINT || n->uval > (uint64_t)max_v || (int)n->uval < min_v) {
        snprintf(err, err_sz, "%s must be an integer in [%d, %d]", name, min_v, max_v);
        return false;
    }
    *out = (int)n->uval;
    return true;
}

static bool json_get_field_vec(const JNode *arr, int expected_len, uint64_t *out, const char *name, char *err, size_t err_sz) {
    size_t i;
    if (arr == NULL || arr->type != J_ARRAY) {
        snprintf(err, err_sz, "%s must be a JSON array", name);
        return false;
    }
    if ((int)arr->len != expected_len) {
        snprintf(err, err_sz, "%s length mismatch: expected %d, got %lu", name, expected_len, (unsigned long)arr->len);
        return false;
    }
    for (i = 0; i < (size_t)expected_len; ++i) {
        const JNode *elem = arr->items[i];
        if (elem == NULL || elem->type != J_UINT || elem->uval >= GOLDILOCKS_P) {
            snprintf(err, err_sz, "%s[%lu] is not a valid Goldilocks element in [0, P)", name, (unsigned long)i);
            return false;
        }
        out[i] = elem->uval;
    }
    return true;
}

static bool vecs_equal(const uint64_t *a, const uint64_t *b, int n) {
    int i;
    for (i = 0; i < n; ++i) {
        if (a[i] != b[i]) {
            return false;
        }
    }
    return true;
}

/* ========================================================================= */
/* 7. Witness Verification Logic (All 9 Witness Kinds)                       */
/* ========================================================================= */

typedef struct {
    bool verified;
    char kind[64];
    int t;
    int r_f;
    int r_p;
    int output_len;
    int rate;
    int num_projections;
    int digest_len;
    uint64_t digest[12];
    uint64_t digest2[12];
    bool has_two_hashes;
    char error[256];
} WitnessResult;

static bool verify_witness_node(const JNode *root, WitnessResult *res) {
    const JNode *kind_node, *rf_node, *rp_node, *n_opt;
    char rc_mode[32] = "grain_lfsr";
    int t = 8, r_f = 0, r_p = 0, instance_idx = 0;
    uint64_t custom_diag[12];
    bool has_custom_diag = false;
    bool require_official = true;
    Poseidon2Inst inst;

    memset(res, 0, sizeof(*res));
    if (root == NULL || root->type != J_OBJECT) {
        snprintf(res->error, sizeof(res->error), "Witness root must be a JSON object");
        return false;
    }

    kind_node = json_obj_get(root, "kind");
    if (kind_node == NULL || kind_node->type != J_STRING || strlen(kind_node->sval) >= sizeof(res->kind)) {
        snprintf(res->error, sizeof(res->error), "Missing or invalid 'kind'");
        return false;
    }
    snprintf(res->kind, sizeof(res->kind), "%s", kind_node->sval);

    n_opt = json_obj_get(root, "t");
    if (n_opt != NULL && !json_get_int_range(n_opt, 1, 12, &t, "t", res->error, sizeof(res->error))) {
        return false;
    }

    rf_node = json_obj_get(root, "r_f");
    if (!json_get_int_range(rf_node, 0, MAX_TOTAL_ROUNDS, &r_f, "r_f", res->error, sizeof(res->error))) {
        return false;
    }
    rp_node = json_obj_get(root, "r_p");
    if (!json_get_int_range(rp_node, 0, MAX_TOTAL_ROUNDS, &r_p, "r_p", res->error, sizeof(res->error))) {
        return false;
    }

    n_opt = json_obj_get(root, "rc_mode");
    if (n_opt != NULL) {
        if (n_opt->type != J_STRING || strlen(n_opt->sval) >= sizeof(rc_mode)) {
            snprintf(res->error, sizeof(res->error), "Invalid 'rc_mode'");
            return false;
        }
        snprintf(rc_mode, sizeof(rc_mode), "%s", n_opt->sval);
    }

    n_opt = json_obj_get(root, "instance_idx");
    if (n_opt != NULL && !json_get_int_range(n_opt, 0, 1000000, &instance_idx, "instance_idx", res->error, sizeof(res->error))) {
        return false;
    }

    n_opt = json_obj_get(root, "require_official_matrix");
    if (n_opt != NULL) {
        if (n_opt->type != J_BOOL) {
            snprintf(res->error, sizeof(res->error), "'require_official_matrix' must be boolean");
            return false;
        }
        require_official = n_opt->bval;
    }

    n_opt = json_obj_get(root, "diag_m_1");
    if (n_opt != NULL && n_opt->type != J_NULL) {
        if (t != 8 && t != 12) {
            snprintf(res->error, sizeof(res->error), "Unsupported t=%d for diag_m_1", t);
            return false;
        }
        if (!json_get_field_vec(n_opt, t, custom_diag, "diag_m_1", res->error, sizeof(res->error))) {
            return false;
        }
        has_custom_diag = true;
    }

    res->t = t;
    res->r_f = r_f;
    res->r_p = r_p;

    if (!init_poseidon2_instance(
            &inst, t, r_f, r_p, rc_mode, instance_idx,
            custom_diag, has_custom_diag, require_official,
            res->error, sizeof(res->error))) {
        return false;
    }

    if (strcmp(res->kind, "compression_collision") == 0) {
        int ell = 4;
        uint64_t x1[12], x2[12], h1[12], h2[12];
        n_opt = json_obj_get(root, "output_len");
        if (n_opt != NULL && !json_get_int_range(n_opt, 1, t, &ell, "output_len", res->error, sizeof(res->error))) {
            goto fail;
        }
        if (!json_get_field_vec(json_obj_get(root, "x1"), t, x1, "x1", res->error, sizeof(res->error)) ||
            !json_get_field_vec(json_obj_get(root, "x2"), t, x2, "x2", res->error, sizeof(res->error))) {
            goto fail;
        }
        if (vecs_equal(x1, x2, t)) {
            snprintf(res->error, sizeof(res->error), "Trivial collision rejected: x1 == x2");
            goto fail;
        }
        compression_hash(&inst, x1, ell, h1);
        compression_hash(&inst, x2, ell, h2);
        if (!vecs_equal(h1, h2, ell)) {
            snprintf(res->error, sizeof(res->error), "Compression collision hash mismatch");
            goto fail;
        }
        res->output_len = ell;
        res->digest_len = ell;
        memcpy(res->digest, h1, sizeof(uint64_t) * (size_t)ell);
        res->verified = true;
        goto ok;
    }

    if (strcmp(res->kind, "compression_preimage") == 0) {
        int ell = 2;
        uint64_t x[12], target[12], h[12];
        n_opt = json_obj_get(root, "output_len");
        if (n_opt != NULL && !json_get_int_range(n_opt, 1, t, &ell, "output_len", res->error, sizeof(res->error))) {
            goto fail;
        }
        if (!json_get_field_vec(json_obj_get(root, "x"), t, x, "x", res->error, sizeof(res->error)) ||
            !json_get_field_vec(json_obj_get(root, "target"), ell, target, "target", res->error, sizeof(res->error))) {
            goto fail;
        }
        compression_hash(&inst, x, ell, h);
        if (!vecs_equal(h, target, ell)) {
            snprintf(res->error, sizeof(res->error), "Compression preimage mismatch");
            goto fail;
        }
        res->output_len = ell;
        res->digest_len = ell;
        memcpy(res->digest, h, sizeof(uint64_t) * (size_t)ell);
        res->verified = true;
        goto ok;
    }

    if (strcmp(res->kind, "sponge_collision") == 0) {
        int rate = 4, ell = 4;
        uint64_t iv[12], m1[12], m2[12], h1[12], h2[12];
        n_opt = json_obj_get(root, "rate");
        if (n_opt != NULL && !json_get_int_range(n_opt, 1, t - 1, &rate, "rate", res->error, sizeof(res->error))) {
            goto fail;
        }
        n_opt = json_obj_get(root, "output_len");
        if (n_opt != NULL && !json_get_int_range(n_opt, 1, rate, &ell, "output_len", res->error, sizeof(res->error))) {
            goto fail;
        }
        if (!json_get_field_vec(json_obj_get(root, "iv"), t - rate, iv, "iv", res->error, sizeof(res->error)) ||
            !json_get_field_vec(json_obj_get(root, "m1"), rate, m1, "m1", res->error, sizeof(res->error)) ||
            !json_get_field_vec(json_obj_get(root, "m2"), rate, m2, "m2", res->error, sizeof(res->error))) {
            goto fail;
        }
        if (vecs_equal(m1, m2, rate)) {
            snprintf(res->error, sizeof(res->error), "Trivial sponge collision rejected: m1 == m2");
            goto fail;
        }
        sponge_hash_single_block(&inst, m1, rate, iv, ell, h1);
        sponge_hash_single_block(&inst, m2, rate, iv, ell, h2);
        if (!vecs_equal(h1, h2, ell)) {
            snprintf(res->error, sizeof(res->error), "Sponge collision mismatch");
            goto fail;
        }
        res->rate = rate;
        res->output_len = ell;
        res->digest_len = ell;
        memcpy(res->digest, h1, sizeof(uint64_t) * (size_t)ell);
        res->verified = true;
        goto ok;
    }

    if (strcmp(res->kind, "sponge_preimage") == 0) {
        int rate = 4, ell = 2;
        uint64_t iv[12], m[12], target[12], h[12];
        n_opt = json_obj_get(root, "rate");
        if (n_opt != NULL && !json_get_int_range(n_opt, 1, t - 1, &rate, "rate", res->error, sizeof(res->error))) {
            goto fail;
        }
        n_opt = json_obj_get(root, "output_len");
        if (n_opt != NULL && !json_get_int_range(n_opt, 1, rate, &ell, "output_len", res->error, sizeof(res->error))) {
            goto fail;
        }
        if (!json_get_field_vec(json_obj_get(root, "iv"), t - rate, iv, "iv", res->error, sizeof(res->error)) ||
            !json_get_field_vec(json_obj_get(root, "m"), rate, m, "m", res->error, sizeof(res->error)) ||
            !json_get_field_vec(json_obj_get(root, "target"), ell, target, "target", res->error, sizeof(res->error))) {
            goto fail;
        }
        sponge_hash_single_block(&inst, m, rate, iv, ell, h);
        if (!vecs_equal(h, target, ell)) {
            snprintf(res->error, sizeof(res->error), "Sponge preimage mismatch");
            goto fail;
        }
        res->rate = rate;
        res->output_len = ell;
        res->digest_len = ell;
        memcpy(res->digest, h, sizeof(uint64_t) * (size_t)ell);
        res->verified = true;
        goto ok;
    }

    if (strcmp(res->kind, "sponge_multiblock_collision") == 0) {
        int rate = 4, ell = 4;
        uint64_t iv[12], h1[12], h2[12];
        const JNode *rb1 = json_obj_get(root, "blocks1");
        const JNode *rb2 = json_obj_get(root, "blocks2");
        uint64_t *b1 = NULL, *b2 = NULL;
        int nb1, nb2, idx;

        n_opt = json_obj_get(root, "rate");
        if (n_opt != NULL && !json_get_int_range(n_opt, 1, t - 1, &rate, "rate", res->error, sizeof(res->error))) {
            goto fail;
        }
        n_opt = json_obj_get(root, "output_len");
        if (n_opt != NULL && !json_get_int_range(n_opt, 1, rate, &ell, "output_len", res->error, sizeof(res->error))) {
            goto fail;
        }
        if (!json_get_field_vec(json_obj_get(root, "iv"), t - rate, iv, "iv", res->error, sizeof(res->error))) {
            goto fail;
        }
        if (rb1 == NULL || rb1->type != J_ARRAY || rb1->len == 0U || rb1->len > MAX_SPONGE_BLKS ||
            rb2 == NULL || rb2->type != J_ARRAY || rb2->len == 0U || rb2->len > MAX_SPONGE_BLKS) {
            snprintf(res->error, sizeof(res->error), "blocks1/blocks2 must be non-empty block arrays");
            goto fail;
        }
        nb1 = (int)rb1->len;
        nb2 = (int)rb2->len;
        b1 = (uint64_t *)calloc((size_t)(nb1 * rate), sizeof(uint64_t));
        b2 = (uint64_t *)calloc((size_t)(nb2 * rate), sizeof(uint64_t));
        if (b1 == NULL || b2 == NULL) {
            free(b1);
            free(b2);
            snprintf(res->error, sizeof(res->error), "OOM allocating sponge blocks");
            goto fail;
        }
        for (idx = 0; idx < nb1; ++idx) {
            if (!json_get_field_vec(rb1->items[idx], rate, &b1[idx * rate], "blocks1[i]", res->error, sizeof(res->error))) {
                free(b1);
                free(b2);
                goto fail;
            }
        }
        for (idx = 0; idx < nb2; ++idx) {
            if (!json_get_field_vec(rb2->items[idx], rate, &b2[idx * rate], "blocks2[i]", res->error, sizeof(res->error))) {
                free(b1);
                free(b2);
                goto fail;
            }
        }
        if (nb1 == nb2 && vecs_equal(b1, b2, nb1 * rate)) {
            free(b1);
            free(b2);
            snprintf(res->error, sizeof(res->error), "Trivial sponge multiblock collision rejected: blocks1 == blocks2");
            goto fail;
        }
        sponge_hash_blocks(&inst, b1, nb1, rate, iv, ell, h1);
        sponge_hash_blocks(&inst, b2, nb2, rate, iv, ell, h2);
        free(b1);
        free(b2);
        if (!vecs_equal(h1, h2, ell)) {
            snprintf(res->error, sizeof(res->error), "Sponge multiblock collision mismatch");
            goto fail;
        }
        res->rate = rate;
        res->output_len = ell;
        res->digest_len = ell;
        memcpy(res->digest, h1, sizeof(uint64_t) * (size_t)ell);
        res->verified = true;
        goto ok;
    }

    if (strcmp(res->kind, "sponge_multiblock_preimage") == 0) {
        int rate = 4, ell = 4;
        uint64_t iv[12], target[12], h[12];
        const JNode *rb = json_obj_get(root, "blocks");
        uint64_t *blks = NULL;
        int nb, idx;

        n_opt = json_obj_get(root, "rate");
        if (n_opt != NULL && !json_get_int_range(n_opt, 1, t - 1, &rate, "rate", res->error, sizeof(res->error))) {
            goto fail;
        }
        n_opt = json_obj_get(root, "output_len");
        if (n_opt != NULL && !json_get_int_range(n_opt, 1, rate, &ell, "output_len", res->error, sizeof(res->error))) {
            goto fail;
        }
        if (!json_get_field_vec(json_obj_get(root, "iv"), t - rate, iv, "iv", res->error, sizeof(res->error)) ||
            !json_get_field_vec(json_obj_get(root, "target"), ell, target, "target", res->error, sizeof(res->error))) {
            goto fail;
        }
        if (rb == NULL || rb->type != J_ARRAY || rb->len == 0U || rb->len > MAX_SPONGE_BLKS) {
            snprintf(res->error, sizeof(res->error), "blocks must be a non-empty array");
            goto fail;
        }
        nb = (int)rb->len;
        blks = (uint64_t *)calloc((size_t)(nb * rate), sizeof(uint64_t));
        if (blks == NULL) {
            snprintf(res->error, sizeof(res->error), "OOM allocating sponge blocks");
            goto fail;
        }
        for (idx = 0; idx < nb; ++idx) {
            if (!json_get_field_vec(rb->items[idx], rate, &blks[idx * rate], "blocks[i]", res->error, sizeof(res->error))) {
                free(blks);
                goto fail;
            }
        }
        sponge_hash_blocks(&inst, blks, nb, rate, iv, ell, h);
        free(blks);
        if (!vecs_equal(h, target, ell)) {
            snprintf(res->error, sizeof(res->error), "Sponge multiblock preimage mismatch");
            goto fail;
        }
        res->rate = rate;
        res->output_len = ell;
        res->digest_len = ell;
        memcpy(res->digest, h, sizeof(uint64_t) * (size_t)ell);
        res->verified = true;
        goto ok;
    }

    if (strcmp(res->kind, "cico") == 0) {
        int k = 0;
        uint64_t x[12], y[12], in_target[12], out_target[12];
        const char *layout = "suffix";
        bool ok_in = false, ok_out = false;
        memset(in_target, 0, sizeof(in_target));
        memset(out_target, 0, sizeof(out_target));
        if (!json_get_int_range(json_obj_get(root, "k"), 1, t - 1, &k, "k", res->error, sizeof(res->error))) {
            goto fail;
        }
        if (!json_get_field_vec(json_obj_get(root, "x"), t, x, "x", res->error, sizeof(res->error))) {
            goto fail;
        }
        n_opt = json_obj_get(root, "in_target");
        if (n_opt != NULL && !json_get_field_vec(n_opt, k, in_target, "in_target", res->error, sizeof(res->error))) {
            goto fail;
        }
        n_opt = json_obj_get(root, "out_target");
        if (n_opt != NULL && !json_get_field_vec(n_opt, k, out_target, "out_target", res->error, sizeof(res->error))) {
            goto fail;
        }
        n_opt = json_obj_get(root, "io_layout");
        if (n_opt != NULL) {
            if (n_opt->type != J_STRING) {
                snprintf(res->error, sizeof(res->error), "Invalid io_layout");
                goto fail;
            }
            layout = n_opt->sval;
        }
        poseidon2_permutation(&inst, x, y);
        if (strcmp(layout, "suffix") == 0) {
            ok_in = vecs_equal(&x[t - k], in_target, k);
            ok_out = vecs_equal(&y[t - k], out_target, k);
        } else if (strcmp(layout, "prefix") == 0) {
            ok_in = vecs_equal(x, in_target, k);
            ok_out = vecs_equal(y, out_target, k);
        } else if (strcmp(layout, "sponge") == 0) {
            ok_in = vecs_equal(&x[t - k], in_target, k);
            ok_out = vecs_equal(y, out_target, k);
        } else {
            snprintf(res->error, sizeof(res->error), "Unknown io_layout '%s'", layout);
            goto fail;
        }
        if (!ok_in || !ok_out) {
            snprintf(res->error, sizeof(res->error), "CICO constraint failed");
            goto fail;
        }
        res->output_len = k;
        res->verified = true;
        goto ok;
    }

    if (strcmp(res->kind, "compression_linear_projection") == 0 ||
        strcmp(res->kind, "sponge_linear_projection") == 0) {
        bool is_sponge = (strcmp(res->kind, "sponge_linear_projection") == 0);
        int rate = 4, ell = 4, m = 0, r_idx, c_idx;
        const JNode *eta_node = json_obj_get(root, "eta");
        uint64_t eta[12][12];
        uint64_t iv[12], target[12], h1[12], h2[12], p1[12], p2[12];
        int ell_max = t;

        if (is_sponge) {
            n_opt = json_obj_get(root, "rate");
            if (n_opt != NULL && !json_get_int_range(n_opt, 1, t - 1, &rate, "rate", res->error, sizeof(res->error))) {
                goto fail;
            }
            ell_max = rate;
            if (!json_get_field_vec(json_obj_get(root, "iv"), t - rate, iv, "iv", res->error, sizeof(res->error))) {
                goto fail;
            }
        }
        n_opt = json_obj_get(root, "output_len");
        if (n_opt != NULL && !json_get_int_range(n_opt, 1, ell_max, &ell, "output_len", res->error, sizeof(res->error))) {
            goto fail;
        }
        if (eta_node == NULL || eta_node->type != J_ARRAY || eta_node->len == 0U || (int)eta_node->len > ell) {
            snprintf(res->error, sizeof(res->error), "eta must have 1 <= len(eta) <= output_len");
            goto fail;
        }
        m = (int)eta_node->len;
        memset(eta, 0, sizeof(eta));
        for (r_idx = 0; r_idx < m; ++r_idx) {
            if (!json_get_field_vec(eta_node->items[r_idx], ell, eta[r_idx], "eta[i]", res->error, sizeof(res->error))) {
                goto fail;
            }
        }
        if (mat_row_rank_mod_p(m, ell, eta) != m) {
            snprintf(res->error, sizeof(res->error), "Degenerate/linearly dependent eta rejected");
            goto fail;
        }
        if (!json_get_field_vec(json_obj_get(root, "target"), m, target, "target", res->error, sizeof(res->error))) {
            goto fail;
        }

        if (!is_sponge) {
            uint64_t x1[12], x2[12];
            if (!json_get_field_vec(json_obj_get(root, "x1"), t, x1, "x1", res->error, sizeof(res->error)) ||
                !json_get_field_vec(json_obj_get(root, "x2"), t, x2, "x2", res->error, sizeof(res->error))) {
                goto fail;
            }
            if (vecs_equal(x1, x2, t)) {
                snprintf(res->error, sizeof(res->error), "Trivial compression_linear_projection pair rejected: x1 == x2");
                goto fail;
            }
            compression_hash(&inst, x1, ell, h1);
            compression_hash(&inst, x2, ell, h2);
        } else {
            uint64_t m1[12], m2[12];
            if (!json_get_field_vec(json_obj_get(root, "m1"), rate, m1, "m1", res->error, sizeof(res->error)) ||
                !json_get_field_vec(json_obj_get(root, "m2"), rate, m2, "m2", res->error, sizeof(res->error))) {
                goto fail;
            }
            if (vecs_equal(m1, m2, rate)) {
                snprintf(res->error, sizeof(res->error), "Trivial sponge_linear_projection pair rejected: m1 == m2");
                goto fail;
            }
            sponge_hash_single_block(&inst, m1, rate, iv, ell, h1);
            sponge_hash_single_block(&inst, m2, rate, iv, ell, h2);
        }

        for (r_idx = 0; r_idx < m; ++r_idx) {
            uint64_t a1 = 0, a2 = 0;
            for (c_idx = 0; c_idx < ell; ++c_idx) {
                a1 = add_mod_p(a1, mul_mod_p(eta[r_idx][c_idx], h1[c_idx]));
                a2 = add_mod_p(a2, mul_mod_p(eta[r_idx][c_idx], h2[c_idx]));
            }
            p1[r_idx] = a1;
            p2[r_idx] = a2;
        }
        if (!vecs_equal(p1, target, m) || !vecs_equal(p2, target, m)) {
            snprintf(res->error, sizeof(res->error), "Linear projection target mismatch");
            goto fail;
        }
        res->rate = is_sponge ? rate : 0;
        res->output_len = ell;
        res->num_projections = m;
        res->digest_len = ell;
        res->has_two_hashes = true;
        memcpy(res->digest, h1, sizeof(uint64_t) * (size_t)ell);
        memcpy(res->digest2, h2, sizeof(uint64_t) * (size_t)ell);
        res->verified = true;
        goto ok;
    }

    snprintf(res->error, sizeof(res->error), "Unknown witness kind '%s'", res->kind);

fail:
    free_poseidon2_instance(&inst);
    return false;

ok:
    free_poseidon2_instance(&inst);
    return true;
}

static bool verify_witness_json_str(const char *json_text, WitnessResult *res) {
    char perr[192];
    JNode *root;
    bool ok;

    memset(res, 0, sizeof(*res));
    root = json_parse_str(json_text, perr, sizeof(perr));
    if (root == NULL) {
        snprintf(res->error, sizeof(res->error), "JSON parse error: %s", perr);
        return false;
    }
    ok = verify_witness_node(root, res);
    json_free(root);
    return ok;
}

static void print_u64_array(const uint64_t *arr, int len) {
    int i;
    putchar('[');
    for (i = 0; i < len; ++i) {
        if (i > 0) {
            fputs(", ", stdout);
        }
        printf("%llu", (unsigned long long)arr[i]);
    }
    putchar(']');
}

static void print_escaped_json_str(const char *s) {
    putchar('"');
    while (*s != '\0') {
        unsigned char c = (unsigned char)*s++;
        if (c == '"' || c == '\\') {
            putchar('\\');
            putchar((int)c);
        } else if (c < 0x20U) {
            printf("\\u%04x", (unsigned int)c);
        } else {
            putchar((int)c);
        }
    }
    putchar('"');
}

static void print_witness_result_json(const WitnessResult *res) {
    if (!res->verified) {
        fputs("{\n  \"verified\": false,\n  \"error\": ", stdout);
        print_escaped_json_str(res->error);
        fputs("\n}\n", stdout);
        return;
    }
    fputs("{\n  \"verified\": true,\n  \"kind\": ", stdout);
    print_escaped_json_str(res->kind);
    printf(",\n  \"t\": %d,\n  \"r_f\": %d,\n  \"r_p\": %d,\n  \"output_len\": %d",
           res->t, res->r_f, res->r_p, res->output_len);
    if (res->rate > 0) {
        printf(",\n  \"rate\": %d", res->rate);
    }
    if (res->num_projections > 0) {
        printf(",\n  \"num_projections\": %d", res->num_projections);
    }
    if (res->has_two_hashes) {
        fputs(",\n  \"h1\": ", stdout);
        print_u64_array(res->digest, res->digest_len);
        fputs(",\n  \"h2\": ", stdout);
        print_u64_array(res->digest2, res->digest_len);
    } else if (res->digest_len > 0) {
        fputs(",\n  \"digest\": ", stdout);
        print_u64_array(res->digest, res->digest_len);
    }
    fputs("\n}\n", stdout);
}

/* ========================================================================= */
/* 8. Self-Test Suite (Positive KATs + 21 Negative Mutation Tests)           */
/* ========================================================================= */

static int g_failures = 0;

static void check_cond(bool cond, const char *msg) {
    if (cond) {
        printf("[PASS] %s\n", msg);
    } else {
        printf("[FAIL] %s\n", msg);
        g_failures += 1;
    }
}

static int run_self_test(void) {
    Poseidon2Inst inst8, inst12, inst_tiny;
    char err[256];
    uint64_t rc8_gen[30 * 8], rc12_gen[30 * 12];
    uint64_t kat_actual[12];
    uint64_t me8[12][12], mi8[12][12];
    uint64_t test_vec[8] = {
        UINT64_C(1234567890123456789) % GOLDILOCKS_P,
        42,
        0,
        GOLDILOCKS_P - 1U,
        UINT64_C(1) << 32,
        UINT64_C(0xDEADBEEFCAFEBABE) % GOLDILOCKS_P,
        7,
        UINT64_C(9999999999)
    };
    uint64_t s_ext[8], s_ext_exp[8], s_int[8], s_int_exp[8], y8[8], x8_rec[8];
    uint64_t sample_x[8] = {1, 2, 3, 4, 5, 6, 7, 8};
    uint64_t sample_h[2];
    uint64_t sp_iv[4] = {0, 0, 0, 0};
    uint64_t sp_m1[4] = {1, 2, 3, 4};
    uint64_t sp_h1_blk[4], sp_h1_sgl[4], sp_h2[4];
    int i, j;

    g_failures = 0;

    /* 1. Goldilocks field & arithmetic boundary checks */
    check_cond(GOLDILOCKS_P == UINT64_C(0xFFFFFFFF00000001) && is_prime_deterministic_u64(GOLDILOCKS_P),
               "Goldilocks p = 2^64 - 2^32 + 1 is prime");
    {
        uint64_t prod = mul_mod_u64(POSEIDON2_D, POSEIDON2_D_INV, GOLDILOCKS_P - 1U);
        check_cond(prod == 1U && ((GOLDILOCKS_P - 1U) % 3U == 0U) && ((GOLDILOCKS_P - 1U) % 5U == 0U),
                   "d=7 minimal odd invertible exponent and exact d^{-1} mod (p-1)");
    }
    check_cond(add_mod_p(GOLDILOCKS_P - 1U, 1U) == 0U &&
               add_mod_p(GOLDILOCKS_P - 1U, GOLDILOCKS_P - 1U) == GOLDILOCKS_P - 2U &&
               add_mod_p(GOLDILOCKS_P - 1U, UINT64_C(1) << 32) == GOLDILOCKS_EPS &&
               sub_mod_p(0U, 1U) == GOLDILOCKS_P - 1U &&
               mul_mod_p(GOLDILOCKS_P - 1U, GOLDILOCKS_P - 1U) == 1U &&
               mul_mod_p(UINT64_C(1) << 48, UINT64_C(1) << 48) == GOLDILOCKS_P - 1U,
               "Portable C99 Goldilocks boundary arithmetic (2^96 == -1 mod p)");

    /* 2. Pure C99 Keccak-f[1600] / SHAKE128 NIST KAT + Survey §1.1 vector */
    {
        static const uint8_t nist_empty_exp[16] = {
            0x7f, 0x9c, 0x2b, 0xa4, 0xe8, 0x8f, 0x82, 0x7d,
            0x61, 0x60, 0x45, 0x50, 0x76, 0x05, 0x85, 0x3e
        };
        uint8_t out_empty[16], out_survey[16];
        const char *survey_msg = "Poseidon2|18446744069414584321|8|2|5|official|7|1|0|0";
        shake128_squeeze16((const uint8_t *)"", 0U, out_empty);
        shake128_squeeze16((const uint8_t *)survey_msg, strlen(survey_msg), out_survey);
        check_cond(memcmp(out_empty, nist_empty_exp, 16U) == 0 &&
                   le_bytes16_mod_p(out_survey) == UINT64_C(0xe480a64396c7f1d0),
                   "Pure C99 SHAKE128 NIST KAT & Survey Sec 1.1 constant match bit-for-bit");
    }

    /* 3. Grain LFSR bit-exact match vs RC8 (30x8) and RC12 (30x12) */
    generate_grain_lfsr_rc(8, OFFICIAL_RF, OFFICIAL_RP, rc8_gen);
    {
        bool ok8 = true;
        for (i = 0; i < 4; ++i)
            for (j = 0; j < 8; ++j)
                if (rc8_gen[i * 8 + j] != RC8_HEAD[i][j]) ok8 = false;
        for (i = 0; i < 22; ++i) {
            if (rc8_gen[(4 + i) * 8] != RC8_MID[i]) ok8 = false;
            for (j = 1; j < 8; ++j)
                if (rc8_gen[(4 + i) * 8 + j] != 0U) ok8 = false;
        }
        for (i = 0; i < 4; ++i)
            for (j = 0; j < 8; ++j)
                if (rc8_gen[(26 + i) * 8 + j] != RC8_TAIL[i][j]) ok8 = false;
        check_cond(ok8, "Grain LFSR matches HorizenLabs official RC8 (30x8) bit-for-bit");
    }

    generate_grain_lfsr_rc(12, OFFICIAL_RF, OFFICIAL_RP, rc12_gen);
    {
        bool ok12 = true;
        for (i = 0; i < 4; ++i)
            for (j = 0; j < 12; ++j)
                if (rc12_gen[i * 12 + j] != RC12_HEAD[i][j]) ok12 = false;
        for (i = 0; i < 22; ++i) {
            if (rc12_gen[(4 + i) * 12] != RC12_MID[i]) ok12 = false;
            for (j = 1; j < 12; ++j)
                if (rc12_gen[(4 + i) * 12 + j] != 0U) ok12 = false;
        }
        for (i = 0; i < 4; ++i)
            for (j = 0; j < 12; ++j)
                if (rc12_gen[(26 + i) * 12 + j] != RC12_TAIL[i][j]) ok12 = false;
        check_cond(ok12, "Grain LFSR matches HorizenLabs official RC12 (30x12) bit-for-bit");
    }

    /* 4. Official HorizenLabs KAT12 */
    check_cond(init_poseidon2_instance(&inst12, 12, 8, 22, "grain_lfsr", 0, NULL, false, true, err, sizeof(err)),
               "Initialize Poseidon2-64 t=12 RF=8 RP=22");
    poseidon2_permutation(&inst12, KAT12_INPUT, kat_actual);
    check_cond(vecs_equal(kat_actual, KAT12_OUTPUT, 12),
               "Official HorizenLabs POSEIDON2_GOLDILOCKS_12 KAT matches bit-for-bit");
    free_poseidon2_instance(&inst12);

    /* 5. Linear layers & exact permutation inversion P^{-1}(P(x)) == x */
    check_cond(init_poseidon2_instance(&inst8, 8, 8, 22, "grain_lfsr", 0, NULL, false, true, err, sizeof(err)),
               "Initialize Poseidon2-64 t=8 RF=8 RP=22");
    build_external_matrix(8, me8);
    build_internal_matrix(MAT_DIAG8_M_1, 8, mi8);
    memcpy(s_ext, test_vec, sizeof(test_vec));
    matmul_external_inplace(s_ext, 8);
    mat_mul_vec_sq(8, me8, test_vec, s_ext_exp);
    check_cond(vecs_equal(s_ext, s_ext_exp, 8), "Fast matmul_external matches explicit (I+J) x M4");

    memcpy(s_int, test_vec, sizeof(test_vec));
    matmul_internal_inplace(s_int, MAT_DIAG8_M_1, 8);
    mat_mul_vec_sq(8, mi8, test_vec, s_int_exp);
    check_cond(vecs_equal(s_int, s_int_exp, 8), "Fast matmul_internal matches explicit diag(mu) + J");

    poseidon2_permutation(&inst8, test_vec, y8);
    check_cond(poseidon2_permutation_inverse(&inst8, y8, x8_rec) && vecs_equal(x8_rec, test_vec, 8),
               "Poseidon2-64 (t=8, RF=8, RP=22) exact permutation inversion P^{-1}(P(x)) == x");
    free_poseidon2_instance(&inst8);

    /* 6. Positive witnesses on RF=2, RP=0 */
    check_cond(init_poseidon2_instance(&inst_tiny, 8, 2, 0, "grain_lfsr", 0, NULL, false, true, err, sizeof(err)),
               "Initialize tiny Poseidon2-64 RF=2 RP=0");
    compression_hash(&inst_tiny, sample_x, 2, sample_h);
    {
        char jbuf[1024];
        WitnessResult res;
        snprintf(
            jbuf, sizeof(jbuf),
            "{\"kind\":\"compression_preimage\",\"t\":8,\"r_f\":2,\"r_p\":0,\"output_len\":2,"
            "\"x\":[1,2,3,4,5,6,7,8],\"target\":[%llu,%llu]}",
            (unsigned long long)sample_h[0], (unsigned long long)sample_h[1]
        );
        check_cond(verify_witness_json_str(jbuf, &res) && res.verified,
                   "Positive compression_preimage witness accepted");
    }

    sponge_hash_blocks(&inst_tiny, sp_m1, 1, 4, sp_iv, 4, sp_h1_blk);
    sponge_hash_single_block(&inst_tiny, sp_m1, 4, sp_iv, 4, sp_h1_sgl);
    check_cond(vecs_equal(sp_h1_blk, sp_h1_sgl, 4),
               "Single-block sponge_hash_blocks matches sponge_hash_single_block");

    {
        uint64_t two_blks[8] = {1, 2, 3, 4, 5, 6, 7, 8};
        char jbuf[1024];
        WitnessResult res;
        sponge_hash_blocks(&inst_tiny, two_blks, 2, 4, sp_iv, 4, sp_h2);
        snprintf(
            jbuf, sizeof(jbuf),
            "{\"kind\":\"sponge_multiblock_preimage\",\"t\":8,\"r_f\":2,\"r_p\":0,\"rate\":4,\"output_len\":4,"
            "\"iv\":[0,0,0,0],\"blocks\":[[1,2,3,4],[5,6,7,8]],\"target\":[%llu,%llu,%llu,%llu]}",
            (unsigned long long)sp_h2[0], (unsigned long long)sp_h2[1],
            (unsigned long long)sp_h2[2], (unsigned long long)sp_h2[3]
        );
        check_cond(verify_witness_json_str(jbuf, &res) && res.verified,
                   "Positive 2-block sponge_multiblock_preimage witness accepted");
    }
    {
        uint64_t y_tiny[8];
        char jbuf[1024];
        WitnessResult res;
        poseidon2_permutation(&inst_tiny, sample_x, y_tiny);
        snprintf(
            jbuf, sizeof(jbuf),
            "{\"kind\":\"cico\",\"t\":8,\"r_f\":2,\"r_p\":0,\"k\":2,\"io_layout\":\"suffix\","
            "\"x\":[1,2,3,4,5,6,7,8],\"in_target\":[7,8],\"out_target\":[%llu,%llu]}",
            (unsigned long long)y_tiny[6], (unsigned long long)y_tiny[7]
        );
        check_cond(verify_witness_json_str(jbuf, &res) && res.verified,
                   "Positive CICO witness accepted");
    }
    free_poseidon2_instance(&inst_tiny);

    /* 7. Negative mutation suite (23 strict checks) */
    {
        WitnessResult res;
        char jbuf[2048];
        char good_h[128];
        snprintf(good_h, sizeof(good_h), "[%llu,%llu]", (unsigned long long)sample_h[0], (unsigned long long)sample_h[1]);

        /* N1: x1 == x2 */
        check_cond(!verify_witness_json_str(
            "{\"kind\":\"compression_collision\",\"t\":8,\"r_f\":2,\"r_p\":0,\"output_len\":4,"
            "\"x1\":[1,2,3,4,5,6,7,8],\"x2\":[1,2,3,4,5,6,7,8]}", &res),
            "Negative N1: Identical input compression_collision rejected");

        /* N2a: x[0] = P */
        snprintf(jbuf, sizeof(jbuf),
            "{\"kind\":\"compression_preimage\",\"t\":8,\"r_f\":2,\"r_p\":0,\"output_len\":2,"
            "\"x\":[%llu,2,3,4,5,6,7,8],\"target\":%s}",
            (unsigned long long)GOLDILOCKS_P, good_h);
        check_cond(!verify_witness_json_str(jbuf, &res), "Negative N2a: Out-of-range x[0]=P rejected");

        /* N2b: negative field element */
        snprintf(jbuf, sizeof(jbuf),
            "{\"kind\":\"compression_preimage\",\"t\":8,\"r_f\":2,\"r_p\":0,\"output_len\":2,"
            "\"x\":[1,2,3,-1,5,6,7,8],\"target\":%s}", good_h);
        check_cond(!verify_witness_json_str(jbuf, &res), "Negative N2b: Negative field element rejected");

        /* N2c: boolean field element */
        snprintf(jbuf, sizeof(jbuf),
            "{\"kind\":\"compression_preimage\",\"t\":8,\"r_f\":2,\"r_p\":0,\"output_len\":2,"
            "\"x\":[true,2,3,4,5,6,7,8],\"target\":%s}", good_h);
        check_cond(!verify_witness_json_str(jbuf, &res), "Negative N2c: Boolean field element rejected");

        /* N2d: float / uint64 overflow field element */
        snprintf(jbuf, sizeof(jbuf),
            "{\"kind\":\"compression_preimage\",\"t\":8,\"r_f\":2,\"r_p\":0,\"output_len\":2,"
            "\"x\":[1.5,2,3,4,5,6,7,8],\"target\":%s}", good_h);
        check_cond(!verify_witness_json_str(jbuf, &res), "Negative N2d-float: Non-integer field element rejected");
        snprintf(jbuf, sizeof(jbuf),
            "{\"kind\":\"compression_preimage\",\"t\":8,\"r_f\":2,\"r_p\":0,\"output_len\":2,"
            "\"x\":[99999999999999999999,2,3,4,5,6,7,8],\"target\":%s}", good_h);
        check_cond(!verify_witness_json_str(jbuf, &res), "Negative N2d-overflow: >UINT64_MAX element rejected");

        /* N3a: weak duplicate diagonal in diag_m_1 */
        snprintf(jbuf, sizeof(jbuf),
            "{\"kind\":\"compression_preimage\",\"t\":8,\"r_f\":2,\"r_p\":2,\"output_len\":2,"
            "\"x\":[1,2,3,4,5,6,7,8],\"target\":%s,\"require_official_matrix\":false,"
            "\"diag_m_1\":[%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu]}",
            good_h,
            (unsigned long long)MAT_DIAG8_M_1[0], (unsigned long long)MAT_DIAG8_M_1[1],
            (unsigned long long)MAT_DIAG8_M_1[1], (unsigned long long)MAT_DIAG8_M_1[3],
            (unsigned long long)MAT_DIAG8_M_1[4], (unsigned long long)MAT_DIAG8_M_1[5],
            (unsigned long long)MAT_DIAG8_M_1[6], (unsigned long long)MAT_DIAG8_M_1[7]);
        check_cond(!verify_witness_json_str(jbuf, &res),
                   "Negative N3a: Weak internal matrix duplicate mu[1]==mu[2] rejected");

        /* N3b: non-official diag_m_1 rejected when require_official_matrix=true */
        snprintf(jbuf, sizeof(jbuf),
            "{\"kind\":\"compression_preimage\",\"t\":8,\"r_f\":2,\"r_p\":2,\"output_len\":2,"
            "\"x\":[1,2,3,4,5,6,7,8],\"target\":%s,\"require_official_matrix\":true,"
            "\"diag_m_1\":[%llu,%llu,%llu,%llu,%llu,%llu,%llu,%llu]}",
            good_h,
            (unsigned long long)add_mod_p(MAT_DIAG8_M_1[0], 1U), (unsigned long long)MAT_DIAG8_M_1[1],
            (unsigned long long)MAT_DIAG8_M_1[2], (unsigned long long)MAT_DIAG8_M_1[3],
            (unsigned long long)MAT_DIAG8_M_1[4], (unsigned long long)MAT_DIAG8_M_1[5],
            (unsigned long long)MAT_DIAG8_M_1[6], (unsigned long long)MAT_DIAG8_M_1[7]);
        check_cond(!verify_witness_json_str(jbuf, &res),
                   "Negative N3b: Non-official internal matrix rejected under official mode");

        /* N4: 1-bit flipped target */
        snprintf(jbuf, sizeof(jbuf),
            "{\"kind\":\"compression_preimage\",\"t\":8,\"r_f\":2,\"r_p\":0,\"output_len\":2,"
            "\"x\":[1,2,3,4,5,6,7,8],\"target\":[%llu,%llu]}",
            (unsigned long long)(sample_h[0] ^ 1U), (unsigned long long)sample_h[1]);
        check_cond(!verify_witness_json_str(jbuf, &res), "Negative N4: 1-bit flipped target digest rejected");

        /* N5: odd r_f */
        snprintf(jbuf, sizeof(jbuf),
            "{\"kind\":\"compression_preimage\",\"t\":8,\"r_f\":3,\"r_p\":0,\"output_len\":2,"
            "\"x\":[1,2,3,4,5,6,7,8],\"target\":%s}", good_h);
        check_cond(!verify_witness_json_str(jbuf, &res), "Negative N5: Odd r_f rejected");

        /* N6: identical sponge_collision */
        check_cond(!verify_witness_json_str(
            "{\"kind\":\"sponge_collision\",\"t\":8,\"r_f\":2,\"r_p\":0,\"rate\":4,\"output_len\":4,"
            "\"iv\":[0,0,0,0],\"m1\":[1,2,3,4],\"m2\":[1,2,3,4]}", &res),
            "Negative N6: Identical sponge_collision rejected");

        /* N7: truncated input vector */
        snprintf(jbuf, sizeof(jbuf),
            "{\"kind\":\"compression_preimage\",\"t\":8,\"r_f\":2,\"r_p\":0,\"output_len\":2,"
            "\"x\":[1,2,3,4,5,6,7],\"target\":%s}", good_h);
        check_cond(!verify_witness_json_str(jbuf, &res), "Negative N7: Truncated input vector rejected");

        /* N8: weak zero diagonal entry */
        {
            uint64_t zero_diag[8];
            memcpy(zero_diag, MAT_DIAG8_M_1, sizeof(zero_diag));
            zero_diag[4] = 0;
            check_cond(!check_internal_matrix_security(zero_diag, 8, err, sizeof(err)),
                       "Negative N8: Zero diagonal entry weak internal matrix rejected");
        }

        /* N9a: zero projection eta */
        check_cond(!verify_witness_json_str(
            "{\"kind\":\"compression_linear_projection\",\"t\":8,\"r_f\":2,\"r_p\":0,\"output_len\":4,"
            "\"eta\":[[0,0,0,0]],\"target\":[0],\"x1\":[1,2,3,4,5,6,7,8],\"x2\":[8,7,6,5,4,3,2,1]}", &res),
            "Negative N9a: Zero projection eta rejected");

        /* N9b: linearly dependent eta rows */
        check_cond(!verify_witness_json_str(
            "{\"kind\":\"compression_linear_projection\",\"t\":8,\"r_f\":2,\"r_p\":0,\"output_len\":4,"
            "\"eta\":[[1,2,3,4],[2,4,6,8]],\"target\":[0,0],\"x1\":[1,2,3,4,5,6,7,8],\"x2\":[8,7,6,5,4,3,2,1]}", &res),
            "Negative N9b: Linearly dependent eta rows rejected");

        /* N10a: trivial sponge_linear_projection m1==m2 */
        check_cond(!verify_witness_json_str(
            "{\"kind\":\"sponge_linear_projection\",\"t\":8,\"r_f\":2,\"r_p\":0,\"rate\":4,\"output_len\":4,"
            "\"iv\":[0,0,0,0],\"eta\":[[1,0,0,0]],\"target\":[0],\"m1\":[1,2,3,4],\"m2\":[1,2,3,4]}", &res),
            "Negative N10a: Trivial sponge_linear_projection m1==m2 rejected");

        /* N10b: dependent sponge_linear_projection eta */
        check_cond(!verify_witness_json_str(
            "{\"kind\":\"sponge_linear_projection\",\"t\":8,\"r_f\":2,\"r_p\":0,\"rate\":4,\"output_len\":4,"
            "\"iv\":[0,0,0,0],\"eta\":[[1,2,3,4],[3,6,9,12]],\"target\":[0,0],\"m1\":[1,2,3,4],\"m2\":[5,6,7,8]}", &res),
            "Negative N10b: Dependent sponge_linear_projection eta rejected");

        /* N11a: identical sponge_multiblock_collision */
        check_cond(!verify_witness_json_str(
            "{\"kind\":\"sponge_multiblock_collision\",\"t\":8,\"r_f\":2,\"r_p\":0,\"rate\":4,\"output_len\":4,"
            "\"iv\":[0,0,0,0],\"blocks1\":[[1,2,3,4],[5,6,7,8]],\"blocks2\":[[1,2,3,4],[5,6,7,8]]}", &res),
            "Negative N11a: Identical sponge_multiblock_collision blocks1==blocks2 rejected");

        /* N11b: 1-bit flipped sponge_multiblock_preimage target */
        snprintf(jbuf, sizeof(jbuf),
            "{\"kind\":\"sponge_multiblock_preimage\",\"t\":8,\"r_f\":2,\"r_p\":0,\"rate\":4,\"output_len\":4,"
            "\"iv\":[0,0,0,0],\"blocks\":[[1,2,3,4],[5,6,7,8]],\"target\":[%llu,%llu,%llu,%llu]}",
            (unsigned long long)(sp_h2[0] ^ 1U), (unsigned long long)sp_h2[1],
            (unsigned long long)sp_h2[2], (unsigned long long)sp_h2[3]);
        check_cond(!verify_witness_json_str(jbuf, &res),
                   "Negative N11b: 1-bit flipped sponge_multiblock_preimage target rejected");

        /* N11c: empty blocks list */
        snprintf(jbuf, sizeof(jbuf),
            "{\"kind\":\"sponge_multiblock_preimage\",\"t\":8,\"r_f\":2,\"r_p\":0,\"rate\":4,\"output_len\":4,"
            "\"iv\":[0,0,0,0],\"blocks\":[],\"target\":[%llu,%llu,%llu,%llu]}",
            (unsigned long long)sp_h2[0], (unsigned long long)sp_h2[1],
            (unsigned long long)sp_h2[2], (unsigned long long)sp_h2[3]);
        check_cond(!verify_witness_json_str(jbuf, &res),
                   "Negative N11c: Empty blocks list in sponge_multiblock_preimage rejected");

        /* N12: trailing garbage in JSON */
        snprintf(jbuf, sizeof(jbuf),
            "{\"kind\":\"compression_preimage\",\"t\":8,\"r_f\":2,\"r_p\":0,\"output_len\":2,"
            "\"x\":[1,2,3,4,5,6,7,8],\"target\":%s} TRAILING", good_h);
        check_cond(!verify_witness_json_str(jbuf, &res),
                   "Negative N12: Malformed JSON with trailing tokens rejected");

        /* N13: SHAKE128 instance_idx mismatch */
        {
            Poseidon2Inst inst_s0;
            uint64_t h_s0[2];
            check_cond(init_poseidon2_instance(&inst_s0, 8, 2, 0, "shake128", 0, NULL, false, true, err, sizeof(err)),
                       "Initialize shake128 instance 0 for N13 test");
            compression_hash(&inst_s0, sample_x, 2, h_s0);
            free_poseidon2_instance(&inst_s0);
            snprintf(jbuf, sizeof(jbuf),
                "{\"kind\":\"compression_preimage\",\"t\":8,\"r_f\":2,\"r_p\":0,\"rc_mode\":\"shake128\","
                "\"instance_idx\":1,\"output_len\":2,\"x\":[1,2,3,4,5,6,7,8],\"target\":[%llu,%llu]}",
                (unsigned long long)h_s0[0], (unsigned long long)h_s0[1]);
            check_cond(!verify_witness_json_str(jbuf, &res),
                       "Negative N13: Mismatched shake128 instance_idx rejected");
        }

        /* N14: Embedded NUL (\u0000) in JSON string rejected */
        snprintf(jbuf, sizeof(jbuf),
            "{\"kind\":\"compression_preimage\\u0000junk\",\"t\":8,\"r_f\":2,\"r_p\":0,\"output_len\":2,"
            "\"x\":[1,2,3,4,5,6,7,8],\"target\":%s}", good_h);
        check_cond(!verify_witness_json_str(jbuf, &res),
                   "Negative N14: Embedded NUL (\\u0000) in JSON string rejected");
    }

    if (g_failures != 0) {
        printf("\nC99 SELF-TEST FAILED (%d failures)\n", g_failures);
        return 1;
    }
    printf("\nALL C99 SELF-TESTS PASSED (strict ISO C99, SHAKE128 + Grain LFSR + KAT12 + 23 negative mutation checks)\n");
    return 0;
}

/* ========================================================================= */
/* 9. File I/O and CLI Entrypoint                                            */
/* ========================================================================= */

static char *read_entire_file(const char *path, size_t *out_len) {
    FILE *fp = fopen(path, "rb");
    long sz;
    char *buf;
    size_t nread;

    if (fp == NULL) {
        return NULL;
    }
    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        return NULL;
    }
    sz = ftell(fp);
    if (sz < 0 || sz > 16 * 1024 * 1024L) {
        fclose(fp);
        return NULL;
    }
    if (fseek(fp, 0, SEEK_SET) != 0) {
        fclose(fp);
        return NULL;
    }
    buf = (char *)malloc((size_t)sz + 1U);
    if (buf == NULL) {
        fclose(fp);
        return NULL;
    }
    nread = fread(buf, 1U, (size_t)sz, fp);
    fclose(fp);
    if (nread != (size_t)sz) {
        free(buf);
        return NULL;
    }
    buf[nread] = '\0';
    if (out_len != NULL) {
        *out_len = nread;
    }
    return buf;
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--self-test") == 0) {
        return run_self_test();
    }
    if (argc == 3 && strcmp(argv[1], "--witness") == 0) {
        char *text = read_entire_file(argv[2], NULL);
        WitnessResult res;
        bool ok;
        if (text == NULL) {
            memset(&res, 0, sizeof(res));
            snprintf(res.error, sizeof(res.error), "Failed to read witness file '%s'", argv[2]);
            print_witness_result_json(&res);
            return 1;
        }
        ok = verify_witness_json_str(text, &res);
        free(text);
        print_witness_result_json(&res);
        return ok ? 0 : 1;
    }
    fprintf(stderr, "Usage: %s --self-test | --witness <file.json>\n", argc > 0 ? argv[0] : "verify_poseidon64_c99");
    return 2;
}
