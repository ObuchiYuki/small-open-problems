/*
 * Exhaustive check: no map computable with at most two AND gates agrees with
 * GF(16) multiplication (x,y) -> x*y (basis 1,t,t^2,t^3, t^4 = t + 1) on 46 or
 * more of the 256 input points.  See README.md, section "Proof", steps 3-6.
 * Build: cc -O2 -o search_c2 search_c2.c ; run: ./search_c2
 * The last line must read: hits_ge46 (ANY C2 with agreement >= 46) = 0
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <time.h>

typedef struct {
    uint64_t w[4];
} Mask256;

static inline int popcnt256(const Mask256 *a) {
    return __builtin_popcountll(a->w[0]) + __builtin_popcountll(a->w[1]) +
           __builtin_popcountll(a->w[2]) + __builtin_popcountll(a->w[3]);
}

static inline int popcnt256_and(const Mask256 *a, const Mask256 *b) {
    return __builtin_popcountll(a->w[0] & b->w[0]) +
           __builtin_popcountll(a->w[1] & b->w[1]) +
           __builtin_popcountll(a->w[2] & b->w[2]) +
           __builtin_popcountll(a->w[3] & b->w[3]);
}

static inline void set_bit256(Mask256 *m, int pos) {
    m->w[pos >> 6] |= (1ULL << (pos & 63));
}

static inline int get_bit256(const Mask256 *m, int pos) {
    return (int)((m->w[pos >> 6] >> (pos & 63)) & 1ULL);
}

static uint8_t gf16_mul(uint8_t a, uint8_t b) {
    uint8_t p = 0;
    for (int i = 0; i < 4; i++) {
        if ((b >> i) & 1) p ^= a;
        int hi = (a >> 3) & 1;
        a = (a << 1) & 0xF;
        if (hi) a ^= 0x3; // T^4 + T + 1 = 0
    }
    return p;
}

static uint8_t gf16_frob(uint8_t a, int k) {
    for (int i = 0; i < k; i++) a = gf16_mul(a, a);
    return a;
}

static Mask256 AFF_MASKS[512];
static uint8_t F_VAL[256];
static uint8_t PARITY_TAB[256][256];

static void fwht256(int *a) {
    for (int h = 1; h < 256; h <<= 1) {
        for (int i = 0; i < 256; i += (h << 1)) {
            for (int j = i; j < i + h; j++) {
                int u = a[j];
                int v = a[j + h];
                a[j] = u + v;
                a[j + h] = u - v;
            }
        }
    }
}

static void fwht16(int *a) {
    for (int h = 1; h < 16; h <<= 1) {
        for (int i = 0; i < 16; i += (h << 1)) {
            for (int j = i; j < i + h; j++) {
                int u = a[j];
                int v = a[j + h];
                a[j] = u + v;
                a[j + h] = u - v;
            }
        }
    }
}

static void init_tables(void) {
    for (int z = 0; z < 256; z++) {
        F_VAL[z] = gf16_mul((uint8_t)(z >> 4), (uint8_t)(z & 15));
    }
    for (int lin = 0; lin < 256; lin++) {
        Mask256 m0 = {{0, 0, 0, 0}};
        Mask256 m1 = {{0, 0, 0, 0}};
        for (int z = 0; z < 256; z++) {
            int bit = __builtin_parity(lin & z);
            PARITY_TAB[lin][z] = (uint8_t)bit;
            if (bit == 1) set_bit256(&m0, z);
            else          set_bit256(&m1, z);
        }
        AFF_MASKS[2 * lin + 0] = m0;
        AFF_MASKS[2 * lin + 1] = m1;
    }
}

// 2D subspace of (F_2^8)^* represented canonically by sorted triple (a1 < a2 < a3) with a1 ^ a2 == a3
typedef struct {
    uint16_t a1, a2, a3;
} Sub2D;

static int cmp_sub2d(const void *pa, const void *pb) {
    const Sub2D *x = (const Sub2D *)pa;
    const Sub2D *y = (const Sub2D *)pb;
    if (x->a1 != y->a1) return (int)x->a1 - (int)y->a1;
    if (x->a2 != y->a2) return (int)x->a2 - (int)y->a2;
    return (int)x->a3 - (int)y->a3;
}

typedef struct {
    Mask256 mask;
    int alpha;
    int beta;
    int space_orbit_size;
    int num_v1_reps;
    uint8_t v1_reps[16];
    uint8_t v1_orb_sz[16];
} SpaceOrbit;

static uint8_t SYM_PERM[1800][256];
static uint8_t SYM_DUAL[1800][256]; // pullback on linear forms: <SYM_DUAL[s][l], z> = <l, SYM_PERM[s][z]>
static uint8_t SYM_OUT[1800][16];

static int build_2d_space_orbits(SpaceOrbit *orbits) {
    int sym_cnt = 0;
    for (int a = 1; a < 16; a++) {
        for (int b = 1; b < 16; b++) {
            for (int f = 0; f < 4; f++) {
                for (int sw = 0; sw < 2; sw++) {
                    uint8_t ab = gf16_mul((uint8_t)a, (uint8_t)b);
                    for (int w = 0; w < 16; w++) {
                        SYM_OUT[sym_cnt][w] = gf16_mul(ab, gf16_frob((uint8_t)w, f));
                    }
                    for (int z = 0; z < 256; z++) {
                        uint8_t x = (uint8_t)(z >> 4);
                        uint8_t y = (uint8_t)(z & 15);
                        uint8_t xf = gf16_frob(x, f);
                        uint8_t yf = gf16_frob(y, f);
                        uint8_t nx = sw ? gf16_mul((uint8_t)a, yf) : gf16_mul((uint8_t)a, xf);
                        uint8_t ny = sw ? gf16_mul((uint8_t)b, xf) : gf16_mul((uint8_t)b, yf);
                        int nz = (nx << 4) | ny;
                        SYM_PERM[sym_cnt][z] = (uint8_t)nz;
                        assert(F_VAL[nz] == SYM_OUT[sym_cnt][F_VAL[z]]);
                    }
                    for (int l = 0; l < 256; l++) {
                        uint8_t dl = 0;
                        for (int bit = 0; bit < 8; bit++) {
                            if (PARITY_TAB[l][SYM_PERM[sym_cnt][1 << bit]]) {
                                dl |= (uint8_t)(1 << bit);
                            }
                        }
                        SYM_DUAL[sym_cnt][l] = dl;
                    }
                    sym_cnt++;
                }
            }
        }
    }
    assert(sym_cnt == 1800);

    Sub2D *spaces = (Sub2D *)malloc(sizeof(Sub2D) * 10795);
    int scnt = 0;
    for (int a1 = 1; a1 < 256; a1++) {
        for (int a2 = a1 + 1; a2 < 256; a2++) {
            int a3 = a1 ^ a2;
            if (a2 < a3) {
                spaces[scnt].a1 = (uint16_t)a1;
                spaces[scnt].a2 = (uint16_t)a2;
                spaces[scnt].a3 = (uint16_t)a3;
                scnt++;
            }
        }
    }
    assert(scnt == 10795);
    qsort(spaces, 10795, sizeof(Sub2D), cmp_sub2d);

    uint8_t *vis = (uint8_t *)calloc(10795, 1);
    int num_orbits = 0, tot_vis = 0;
    for (int i = 0; i < 10795; i++) {
        if (vis[i]) continue;
        int orb_sz = 0;
        int stab_syms[1800], stab_cnt = 0;
        for (int s = 0; s < 1800; s++) {
            uint16_t b1 = SYM_DUAL[s][spaces[i].a1];
            uint16_t b2 = SYM_DUAL[s][spaces[i].a2];
            uint16_t b3 = SYM_DUAL[s][spaces[i].a3];
            // Sort b1, b2, b3
            if (b1 > b2) { uint16_t t = b1; b1 = b2; b2 = t; }
            if (b2 > b3) { uint16_t t = b2; b2 = b3; b3 = t; }
            if (b1 > b2) { uint16_t t = b1; b1 = b2; b2 = t; }
            Sub2D key = {b1, b2, b3};
            if (cmp_sub2d(&key, &spaces[i]) == 0) {
                stab_syms[stab_cnt++] = s;
            }
            Sub2D *res = (Sub2D *)bsearch(&key, spaces, 10795, sizeof(Sub2D), cmp_sub2d);
            assert(res != NULL);
            int idx = (int)(res - spaces);
            if (!vis[idx]) {
                vis[idx] = 1;
                orb_sz++;
            }
        }
        assert(orb_sz * stab_cnt == 1800);

        // Notice: Any s in Stab(space) maps g1(z) = <a1,z><a2,z> to <b1,z><b2,z> = g1(z) ^ linear_form(z)
        // where linear_form in {0, a1, a2, a3}! Since a1, a2, a3 vanish on W = ker(a1)\cap ker(a2),
        // absorbing v1 * linear_form into L preserves BOTH the set of C_1 maps AND the set of C_2 extensions!
        uint8_t v1_vis[16] = {0};
        int n_v1 = 0, v1_sum = 0;
        for (int v = 1; v < 16; v++) {
            if (v1_vis[v]) continue;
            int vsz = 0;
            for (int k = 0; k < stab_cnt; k++) {
                int img_v = SYM_OUT[stab_syms[k]][v];
                if (!v1_vis[img_v]) {
                    v1_vis[img_v] = 1;
                    vsz++;
                }
            }
            orbits[num_orbits].v1_reps[n_v1] = (uint8_t)v;
            orbits[num_orbits].v1_orb_sz[n_v1] = (uint8_t)vsz;
            n_v1++;
            v1_sum += vsz;
        }
        assert(v1_sum == 15);

        int a = spaces[i].a1, b = spaces[i].a2;
        Mask256 m;
        for (int w = 0; w < 4; w++) m.w[w] = AFF_MASKS[2 * a].w[w] & AFF_MASKS[2 * b].w[w];
        orbits[num_orbits].mask = m;
        orbits[num_orbits].alpha = a;
        orbits[num_orbits].beta = b;
        orbits[num_orbits].space_orbit_size = orb_sz;
        orbits[num_orbits].num_v1_reps = n_v1;
        num_orbits++;
        tot_vis += orb_sz;
    }
    assert(tot_vis == 10795);
    free(vis);
    free(spaces);
    return num_orbits;
}

static uint32_t trans_lin_map(int w0) {
    uint8_t x0 = (uint8_t)(w0 >> 4);
    uint8_t y0 = (uint8_t)(w0 & 15);
    uint8_t l[4] = {0, 0, 0, 0};
    for (int bit = 0; bit < 8; bit++) {
        int z = 1 << bit;
        uint8_t x = (uint8_t)(z >> 4);
        uint8_t y = (uint8_t)(z & 15);
        uint8_t val = gf16_mul(y0, x) ^ gf16_mul(x0, y);
        for (int j = 0; j < 4; j++) {
            if ((val >> j) & 1) l[j] |= (uint8_t)(1 << bit);
        }
    }
    return ((uint32_t)l[3] << 24) | ((uint32_t)l[2] << 16) | ((uint32_t)l[1] << 8) | (uint32_t)l[0];
}

int main(void) {
    clock_t t_start = clock();
    init_tables();

    SpaceOrbit orbits[32];
    int num_orbits = build_2d_space_orbits(orbits);
    int total_v1_pairs = 0;
    for (int i = 0; i < num_orbits; i++) total_v1_pairs += orbits[i].num_v1_reps;
    printf("2D space orbits built in %.3f sec: %d orbits (sum=10795), %d (E,v1)-orbit reps\n",
           (double)(clock() - t_start) / CLOCKS_PER_SEC, num_orbits, total_v1_pairs);
    fflush(stdout);

    uint64_t count_z0_per_space[40] = {0}; // total across all 10795 spaces * 15 v1 * 2^32 L * 16 b, divided by 256 shifts (= origin-pinned count!)
    uint64_t rep_z0[40] = {0};
    int global_max_z0 = 0;
    int global_max_c2_quad = 0;
    int global_max_c2_nest = 0;
    uint64_t hits_45_from_37_quad = 0;
    uint64_t hits_45_from_37_nest = 0;
    uint64_t hits_ge46 = 0;
    int active_orbits = 0;

    Mask256 H2_MASKS[1024];
    for (int idx = 0; idx < 512; idx++) H2_MASKS[idx] = AFF_MASKS[idx];

    for (int orb_idx = 0; orb_idx < num_orbits; orb_idx++) {
        Mask256 g1_mask = orbits[orb_idx].mask;
        int alpha = orbits[orb_idx].alpha;
        int beta = orbits[orb_idx].beta;

        for (int idx = 0; idx < 512; idx++) {
            for (int w = 0; w < 4; w++) {
                H2_MASKS[512 + idx].w[w] = AFF_MASKS[idx].w[w] ^ g1_mask.w[w];
            }
        }

        int W_elems[64], w_cnt = 0;
        for (int z = 0; z < 256; z++) {
            if (PARITY_TAB[alpha][z] == 0 && PARITY_TAB[beta][z] == 0) W_elems[w_cnt++] = z;
        }
        assert(w_cnt == 64);

        uint16_t basis16[6];
        int piv_bit[6];
        int rk = 0;
        for (int i = 0; i < 64 && rk < 6; i++) {
            uint16_t cur = (uint16_t)(trans_lin_map(W_elems[i]) & 0xFFFF);
            for (int r = 0; r < rk; r++) {
                if ((cur >> piv_bit[r]) & 1) cur ^= basis16[r];
            }
            if (cur != 0) {
                int p = __builtin_ctz(cur);
                for (int r = 0; r < rk; r++) {
                    if ((basis16[r] >> p) & 1) basis16[r] ^= cur;
                }
                basis16[rk] = cur;
                piv_bit[rk] = p;
                rk++;
            }
        }
        assert(rk == 6);

        int is_piv[16] = {0};
        for (int r = 0; r < 6; r++) is_piv[piv_bit[r]] = 1;
        int free_bits[10], fb_cnt = 0;
        for (int b = 0; b < 16; b++) if (!is_piv[b]) free_bits[fb_cnt++] = b;
        assert(fb_cnt == 10);

        uint64_t orb_z35_found = 0;

        for (int vi = 0; vi < orbits[orb_idx].num_v1_reps; vi++) {
            int v1 = orbits[orb_idx].v1_reps[vi];
            // Each (rep) represents space_orbit_size * v1_orb_sz * 64 (W-shifts) * 4 (cosets of E in F_2^8) = ...
            // Wait: in origin-pinned normalization (S contains 0, so b = 0, i.e., z0/256 fraction of the 256 shifts!),
            // across all 4 cosets of W (4 constant-term shifts of alpha, beta) * 64 W-shifts = 256 shifts,
            // EVERY agreement set S of size z0 contains 0 in EXACTLY z0 of its 256 shifts!
            // Here we fix alpha, beta homogeneous (1 of the 4 cosets of W) and pick 1 rep per W-coset of L, while letting b vary over all 16!
            // So each solution here corresponds to 64 (W-shifts) * 4 (shifts of g1)? Wait: shifting z by z_* NOT in W changes g1(z) by linear terms + const,
            // which just shifts L and b! So across ALL 256 shifts of (L, b, g1_const), we pick EXACTLY 1/64 of the homogeneous-g1 (L, b) pairs,
            // which equals 1/256 of ALL (L, b, g1_const) pairs -- and among the 256 shifts of any map H', EXACTLY z0 of them satisfy H'(0) = 0!
            // Let's track full homogeneous-g1 count: space_orbit_size * v1_orb_sz * 64!
            uint64_t mult_hom = (uint64_t)orbits[orb_idx].space_orbit_size *
                                (uint64_t)orbits[orb_idx].v1_orb_sz[vi] * 64ULL;

            uint8_t D0[256];
            for (int z = 0; z < 256; z++) {
                D0[z] = F_VAL[z] ^ (get_bit256(&g1_mask, z) ? (uint8_t)v1 : 0);
            }

            // Precompute ALL 15 directional FWHT tables W_c[c][xi] = sum_z (-1)^{<c, D0(z)> ^ <xi, z>}!
            int W_c[16][256];
            int max_abs_c[16] = {0};
            int deg6_cnt = 0;
            for (int c = 1; c < 16; c++) {
                for (int z = 0; z < 256; z++) {
                    W_c[c][z] = (__builtin_parity(c & D0[z])) ? -1 : 1;
                }
                fwht256(W_c[c]);
                int mx = 0;
                for (int xi = 0; xi < 256; xi++) {
                    int av = abs(W_c[c][xi]);
                    if (av > mx) mx = av;
                }
                max_abs_c[c] = mx;
                if (mx == 32) deg6_cnt++;
            }
            // Exact bound: 16 * z0 <= 256 + sum_{c=1}^{15} max_abs_c[c]. Need >= 16 * 35 = 560!
            int max_possible_sum = 256;
            for (int c = 1; c < 16; c++) max_possible_sum += max_abs_c[c];
            if (max_possible_sum < 560) continue; // Exact zero-loss filter!

            int rem_after_c3 = 0;
            for (int c = 4; c < 16; c++) rem_after_c3 += max_abs_c[c];
            int rem_after_c7 = 0;
            for (int c = 8; c < 16; c++) rem_after_c7 += max_abs_c[c];

            for (int fmask = 0; fmask < 1024; fmask++) {
                uint16_t l01 = 0;
                for (int j = 0; j < 10; j++) {
                    if ((fmask >> j) & 1) l01 |= (uint16_t)(1 << free_bits[j]);
                }
                int l0 = l01 & 0xFF;
                int l1 = (l01 >> 8) & 0xFF;
                int l01_xor = l0 ^ l1;

                int w1 = W_c[1][l0];
                int w2 = W_c[2][l1];
                int w3 = W_c[3][l01_xor];
                if (256 + abs(w1) + abs(w2) + abs(w3) + rem_after_c3 < 560) continue;

                for (int l2 = 0; l2 < 256; l2++) {
                    int w4 = W_c[4][l2];
                    int w5 = W_c[5][l2 ^ l0];
                    int w6 = W_c[6][l2 ^ l1];
                    int w7 = W_c[7][l2 ^ l01_xor];
                    int abs1_7 = abs(w1) + abs(w2) + abs(w3) + abs(w4) + abs(w5) + abs(w6) + abs(w7);
                    if (256 + abs1_7 + rem_after_c7 < 560) continue;

                    for (int l3 = 0; l3 < 256; l3++) {
                        int w8  = W_c[8][l3];
                        int w9  = W_c[9][l3 ^ l0];
                        int w10 = W_c[10][l3 ^ l1];
                        int w11 = W_c[11][l3 ^ l01_xor];
                        int l23 = l2 ^ l3;
                        int w12 = W_c[12][l23];
                        int w13 = W_c[13][l23 ^ l0];
                        int w14 = W_c[14][l23 ^ l1];
                        int w15 = W_c[15][l23 ^ l01_xor];

                        if (256 + abs1_7 + abs(w8) + abs(w9) + abs(w10) + abs(w11) +
                            abs(w12) + abs(w13) + abs(w14) + abs(w15) < 560) continue;

                        // Exact 16-point inverse WHT to get 16 * z0(b) for all b in 0..15!
                        int bins16[16] = {
                            256, w1, w2, w3, w4, w5, w6, w7,
                            w8, w9, w10, w11, w12, w13, w14, w15
                        };
                        fwht16(bins16);

                        for (int b_const = 0; b_const < 16; b_const++) {
                            if (bins16[b_const] < 560) continue;
                            int z0 = bins16[b_const] >> 4;
                            assert((bins16[b_const] & 15) == 0 && z0 >= 35);

                            if (z0 > global_max_z0) global_max_z0 = z0;
                            rep_z0[z0]++;
                            count_z0_per_space[z0] += mult_hom;
                            orb_z35_found++;

                            Mask256 S_u[16];
                            memset(S_u, 0, sizeof(S_u));
                            for (int z = 0; z < 256; z++) {
                                int lz = PARITY_TAB[l0][z] |
                                         (PARITY_TAB[l1][z] << 1) |
                                         (PARITY_TAB[l2][z] << 2) |
                                         (PARITY_TAB[l3][z] << 3);
                                int err = D0[z] ^ lz ^ b_const;
                                set_bit256(&S_u[err], z);
                            }
                            assert(popcnt256(&S_u[0]) == z0);

                            int req = (z0 == 37) ? 8 : (46 - z0);
                            int cand_H1[512], n_H1;
                            int cand_H2_quad[512], n_H2_q;
                            int cand_H2_nest[512], n_H2_n;

                            for (int u2 = 1; u2 < 16; u2++) {
                                if (popcnt256(&S_u[u2]) < req) continue;

                                n_H1 = 0;
                                for (int idx = 1; idx < 512; idx++) {
                                    if (popcnt256_and(&S_u[u2], &AFF_MASKS[idx]) >= req) {
                                        cand_H1[n_H1++] = idx;
                                    }
                                }
                                if (n_H1 == 0) continue;

                                n_H2_q = 0;
                                for (int idx = 1; idx < 512; idx++) {
                                    if (popcnt256_and(&S_u[u2], &H2_MASKS[idx]) >= req) {
                                        cand_H2_quad[n_H2_q++] = idx;
                                    }
                                }
                                n_H2_n = 0;
                                for (int idx = 512; idx < 1024; idx++) {
                                    if (popcnt256_and(&S_u[u2], &H2_MASKS[idx]) >= req) {
                                        cand_H2_nest[n_H2_n++] = idx;
                                    }
                                }

                                for (int i1 = 0; i1 < n_H1; i1++) {
                                    const Mask256 *m1 = &AFF_MASKS[cand_H1[i1]];
                                    Mask256 su_m1, s0_m1;
                                    for (int w = 0; w < 4; w++) {
                                        su_m1.w[w] = S_u[u2].w[w] & m1->w[w];
                                        s0_m1.w[w] = S_u[0].w[w]  & m1->w[w];
                                    }
                                    for (int i2 = 0; i2 < n_H2_q; i2++) {
                                        const Mask256 *m2 = &H2_MASKS[cand_H2_quad[i2]];
                                        int m_tot = z0 + popcnt256_and(&su_m1, m2) - popcnt256_and(&s0_m1, m2);
                                        if (m_tot > global_max_c2_quad) global_max_c2_quad = m_tot;
                                        if (m_tot == 45) hits_45_from_37_quad++;
                                        if (m_tot >= 46) hits_ge46++;
                                    }
                                    for (int i2 = 0; i2 < n_H2_n; i2++) {
                                        const Mask256 *m2 = &H2_MASKS[cand_H2_nest[i2]];
                                        int m_tot = z0 + popcnt256_and(&su_m1, m2) - popcnt256_and(&s0_m1, m2);
                                        if (m_tot > global_max_c2_nest) global_max_c2_nest = m_tot;
                                        if (m_tot == 45) hits_45_from_37_nest++;
                                        if (m_tot >= 46) hits_ge46++;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        if (orb_z35_found > 0) active_orbits++;
        printf("  orbit %2d/%d (size=%4d, a=%3d, b=%3d): z35+_reps=%llu, ge46=%llu (%.2f s)\n",
               orb_idx + 1, num_orbits, orbits[orb_idx].space_orbit_size, alpha, beta,
               (unsigned long long)orb_z35_found, (unsigned long long)hits_ge46,
               (double)(clock() - t_start) / CLOCKS_PER_SEC);
        fflush(stdout);
    }

    double elapsed = (double)(clock() - t_start) / CLOCKS_PER_SEC;
    printf("Completed 100%% exhaustive search over ALL 10,795 2D spaces in %.2f sec!\n", elapsed);
    printf("Active orbits with z0>=35: %d / %d\n", active_orbits, num_orbits);
    printf("global_max_z0 (C1) = %d\n", global_max_z0);
    for (int z0 = 35; z0 <= 38; z0++) {
        if (rep_z0[z0] > 0) {
            // Note: among all 4*count_z0_per_space[z0] (all 4 coset shifts of g1), origin-pinned (b chosen so S contains 0)
            // has fraction z0 / 256, so origin_pinned_per_active_space = (4 * count_z0_per_space[z0] * z0 / 256) / 10200!
            uint64_t all_shifts = count_z0_per_space[z0] * 4ULL;
            uint64_t origin_pinned_total = (all_shifts * (uint64_t)z0) / 256ULL;
            printf("  z0 = %d: quotient reps = %llu, origin-pinned total across 10,795 spaces = %llu (per active space = %llu)\n",
                   z0, (unsigned long long)rep_z0[z0], (unsigned long long)origin_pinned_total,
                   (unsigned long long)(origin_pinned_total / 10200ULL));
        }
    }
    printf("global_max_c2_quad (detected) = %d (hits_45_from_37_quad = %llu)\n",
           global_max_c2_quad, (unsigned long long)hits_45_from_37_quad);
    printf("global_max_c2_nest (detected) = %d (hits_45_from_37_nest = %llu)\n",
           global_max_c2_nest, (unsigned long long)hits_45_from_37_nest);
    printf("hits_ge46 (ANY C2 with agreement >= 46) = %llu\n", (unsigned long long)hits_ge46);
    return 0;
}
