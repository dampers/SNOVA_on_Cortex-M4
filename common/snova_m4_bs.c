// SPDX-License-Identifier: MIT
/*
 * 32-bit bitsliced SNOVA v3.1 implementation for ARM Cortex-M4 (pqm4).
 * Supports all 9 GF(16) parameter sets via LR_CHUNKS = ceil(l*r / 32)
 * and GAUSS_CHUNKS = ceil(o*l*r / 32).
 */

#include <stdint.h>
#include <string.h>

#include "snova.h"
#include "symmetric.h"
#include "abq_snova.h"
#include "gf16_bitslice.h"


#define LR_CHUNKS    ((SNOVA_lr + 31) / 32)
#define GAUSS_N      (SNOVA_o * SNOVA_lr)
#define GAUSS_CHUNKS ((GAUSS_N + 31) / 32)

/* Five-word packing of four 40-lane blocks (SNOVA-V-K). Define SNOVA_NO_5W to use two 32-lane vectors per block. */
#if SNOVA_lr == 40 && !defined(SNOVA_NO_5W)
#define USE_5W 1
#else
#define USE_5W 0
#endif

/*
 * Group packing of blocks with l*r < 32 (I-S, I-B, III-S, III-B): GW_G consecutive signature blocks
 * fill GW_W words without unused lanes. Word w holds lanes of blocks gw_q[w], gw_q[w]+1 (and gw_q[w]+2):
 * lanes [0,gw_a[w]) of the first, [gw_a[w],gw_b[w]) of the second, [gw_b[w],32) of the third.
 * Define SNOVA_NO_GW to use one block per vector.
 */
/* Enabled by default for l*r = 16 only. For l*r = 20 and 24 it is slower on the Cortex-M4; SNOVA_GW_ALL enables it there. */
#if (SNOVA_lr == 16 || (defined(SNOVA_GW_ALL) && (SNOVA_lr == 20 || SNOVA_lr == 24))) && !defined(SNOVA_NO_GW)
#define USE_GW 1
#else
#define USE_GW 0
#endif
#define MASK_R       ((1u << SNOVA_r) - 1u)
#define MASK_L       ((1u << SNOVA_l) - 1u)

_Static_assert(SNOVA_q == 16 && SNOVA_o * SNOVA_l <= 32 && SNOVA_l2 <= 32 && SNOVA_r <= 8 && LR_CHUNKS <= 2,
               "Unsupported SNOVA parameter set for 32-bit bitsliced engine");

static inline void bs_lr_smac(uint32_t acc[LR_CHUNKS][4], uint8_t scalar, const uint32_t v[LR_CHUNKS][4]) {
	for (int c = 0; c < LR_CHUNKS; c++) {
		gf16_bs32_smac(acc[c], scalar, v[c]);
	}
}

static inline void bs_lr_smac_k(uint32_t acc[LR_CHUNKS][4], const uint8_t *scalars,
                                const uint32_t vecs[LR_CHUNKS][SNOVA_l][4]) {
	for (int c = 0; c < LR_CHUNKS; c++) {
		gf16_bs32_smac_k(acc[c], scalars, vecs[c], SNOVA_l);
	}
}

#if USE_GW
#if SNOVA_lr == 16
#define GW_G 2
#define GW_W 1
static const uint8_t gw_a[GW_W] = {16}, gw_b[GW_W] = {32}, gw_q[GW_W] = {0};
#elif SNOVA_lr == 20
#define GW_G 8
#define GW_W 5
static const uint8_t gw_a[GW_W] = {20, 8, 16, 4, 12}, gw_b[GW_W] = {32, 28, 32, 24, 32}, gw_q[GW_W] = {0, 1, 3, 4, 6};
#else
#define GW_G 4
#define GW_W 3
static const uint8_t gw_a[GW_W] = {24, 16, 8}, gw_b[GW_W] = {32, 32, 32}, gw_q[GW_W] = {0, 1, 2};
#endif
_Static_assert(GW_G * SNOVA_lr == GW_W * 32, "group must fill whole words");
#define GW_LMASK ((1u << SNOVA_lr) - 1u)

/* lr lanes that start at lane sh of word lo (and continue in word hi) */
static inline uint32_t gw_lanes(uint32_t lo, uint32_t hi, int sh) {
	uint32_t v = lo >> sh;
	if (sh + SNOVA_lr > 32) {
		v |= hi << (32 - sh);
	}
	return v & GW_LMASK;
}

/* Place block q (lr lanes in the low bits of blk) into group grp. */
static inline void gw_put(uint32_t grp[GW_W][SNOVA_l][4], int q, const uint32_t blk[SNOVA_l][LR_CHUNKS][4]) {
	int off = q * SNOVA_lr, w = off >> 5, sh = off & 31;
	for (int k = 0; k < SNOVA_l; k++) {
		for (int p = 0; p < 4; p++) {
			uint32_t v = blk[k][0][p];
			grp[w][k][p] |= v << sh;
			if (sh + SNOVA_lr > 32) {
				grp[w + 1][k][p] |= v >> (32 - sh);
			}
		}
	}
}

/* Block q of group grp as lr lanes in the low bits. */
static inline void gw_get_block(uint32_t dst[SNOVA_l][4], const uint32_t grp[GW_W][SNOVA_l][4], int q) {
	int off = q * SNOVA_lr, w = off >> 5, sh = off & 31;
	for (int k = 0; k < SNOVA_l; k++) {
		for (int p = 0; p < 4; p++) {
			dst[k][p] = gw_lanes(grp[w][k][p], (sh + SNOVA_lr > 32) ? grp[w + 1][k][p] : 0, sh);
		}
	}
}

/* Element at lane pos of row k of block q in group grp. */
static inline uint8_t gw_get_elem(const uint32_t grp[GW_W][SNOVA_l][4], int q, int k, int pos) {
	int off = q * SNOVA_lr + pos;
	return gf16_bs32_get(grp[off >> 5][k], off & 31);
}

/* acc[w] += sum_k s[q][k] * grp[w][k] with the scalar of block q on the lanes of block q */
static void gw_smac_group(uint32_t acc[GW_W][4], const uint8_t *const s[GW_G], const uint32_t grp[GW_W][SNOVA_l][4]) {
#if GW_G == 2
	/* one word, two blocks: two-pointer split kernel, no scalar combining */
	gf16_bs32_smac2_k(acc[0], s[0], s[1], grp[0], 0x0000FFFFu, SNOVA_l);
	return;
#endif
	for (int w = 0; w < GW_W; w++) {
		uint16_t sc[SNOVA_l];
		int q = gw_q[w];
		for (int k = 0; k < SNOVA_l; k++) {
			uint16_t v = (uint16_t)(s[q][k] | (s[q + 1][k] << 4));
			if (gw_b[w] < 32) {
				v |= (uint16_t)(s[q + 2][k] << 8);
			}
			sc[k] = v;
		}
		gf16_bs32_smacseg_k(acc[w], sc, grp[w], SNOVA_l, gw_a[w], gw_b[w]);
	}
}

/* out ^= sum over the GW_G block slots of the group accumulator acc */
static inline void gw_fold_xor(uint32_t out[4], const uint32_t acc[GW_W][4]) {
	for (int q = 0; q < GW_G; q++) {
		int off = q * SNOVA_lr, w = off >> 5, sh = off & 31;
		for (int p = 0; p < 4; p++) {
			out[p] ^= gw_lanes(acc[w][p], (sh + SNOVA_lr > 32) ? acc[w + 1][p] : 0, sh);
		}
	}
}
#endif

#if USE_5W
/*
 * 5-word packing for SNOVA-V-K (l*r = 40): 4 blocks x 40 lanes = 160 lanes = 5 x 32-bit words.
 *   word 0: b0[0..31]
 *   word 1: b0[32..39] (bits 0..7)  | b1[0..23]  (bits 8..31)
 *   word 2: b1[24..39] (bits 0..15) | b2[0..15]  (bits 16..31)
 *   word 3: b2[16..39] (bits 0..23) | b3[0..7]   (bits 24..31)
 *   word 4: b3[8..39]  (bits 0..31)
 */
static inline void pack4_lr_to_5w(uint32_t dst[5][4], const uint32_t src[4][2][4]) {
	for (int p = 0; p < 4; p++) {
		uint32_t b0_0 = src[0][0][p], b0_1 = src[0][1][p] & 0xFFu;
		uint32_t b1_0 = src[1][0][p], b1_1 = src[1][1][p] & 0xFFu;
		uint32_t b2_0 = src[2][0][p], b2_1 = src[2][1][p] & 0xFFu;
		uint32_t b3_0 = src[3][0][p], b3_1 = src[3][1][p] & 0xFFu;
		dst[0][p] = b0_0;
		dst[1][p] = b0_1 | (b1_0 << 8);
		dst[2][p] = (b1_0 >> 24) | (b1_1 << 8) | (b2_0 << 16);
		dst[3][p] = (b2_0 >> 16) | (b2_1 << 16) | (b3_0 << 24);
		dst[4][p] = (b3_0 >> 8) | (b3_1 << 24);
	}
}

static inline void unpack_5w_to_4lr(uint32_t dst[4][2][4], const uint32_t src[5][4]) {
	for (int p = 0; p < 4; p++) {
		uint32_t w0 = src[0][p], w1 = src[1][p], w2 = src[2][p], w3 = src[3][p], w4 = src[4][p];
		dst[0][0][p] = w0;
		dst[0][1][p] = w1 & 0xFFu;
		dst[1][0][p] = (w1 >> 8) | (w2 << 24);
		dst[1][1][p] = (w2 >> 8) & 0xFFu;
		dst[2][0][p] = (w2 >> 16) | (w3 << 16);
		dst[2][1][p] = (w3 >> 16) & 0xFFu;
		dst[3][0][p] = (w3 >> 24) | (w4 << 8);
		dst[3][1][p] = w4 >> 24;
	}
}

/* Unpack one 40-lane block q (public, 0..3) of a five-word group: same layout as unpack_5w_to_4lr. */
static inline void unpack_5w_q(uint32_t dst[2][4], const uint32_t src[5][4], int q) {
	for (int p = 0; p < 4; p++) {
		uint32_t lo = src[q][p], hi = src[q + 1][p];
		int sh = 8 * q;
		dst[0][p] = sh ? (lo >> sh) | (hi << (32 - sh)) : lo;
		dst[1][p] = (hi >> sh) & 0xFFu;
	}
}

static inline void unpack_5w_one_lr(uint32_t dst[2][4], const uint32_t src[5][SNOVA_l][4], int q, int k1) {
	for (int p = 0; p < 4; p++) {
		if (q == 0) {
			dst[0][p] = src[0][k1][p];
			dst[1][p] = src[1][k1][p] & 0xFFu;
		} else if (q == 1) {
			dst[0][p] = (src[1][k1][p] >> 8) | (src[2][k1][p] << 24);
			dst[1][p] = (src[2][k1][p] >> 8) & 0xFFu;
		} else if (q == 2) {
			dst[0][p] = (src[2][k1][p] >> 16) | (src[3][k1][p] << 16);
			dst[1][p] = (src[3][k1][p] >> 16) & 0xFFu;
		} else {
			dst[0][p] = (src[3][k1][p] >> 24) | (src[4][k1][p] << 8);
			dst[1][p] = src[4][k1][p] >> 24;
		}
	}
}

static inline void fold_5w_to_lr(uint32_t dst[2][4], const uint32_t src[5][4]) {
	for (int p = 0; p < 4; p++) {
		uint32_t w0 = src[0][p], w1 = src[1][p], w2 = src[2][p], w3 = src[3][p], w4 = src[4][p];
		dst[0][p] = w0 ^ ((w1 >> 8) | (w2 << 24)) ^ ((w2 >> 16) | (w3 << 16)) ^ ((w3 >> 24) | (w4 << 8));
		dst[1][p] = (w1 & 0xFFu) ^ ((w2 >> 8) & 0xFFu) ^ ((w3 >> 16) & 0xFFu) ^ (w4 >> 24);
	}
}

static inline void rep4_lr_to_5w(uint32_t dst[5][4], const uint32_t src[2][4]) {
	for (int p = 0; p < 4; p++) {
		uint32_t b0 = src[0][p], b1 = src[1][p] & 0xFFu;
		dst[0][p] = b0;
		dst[1][p] = b1 | (b0 << 8);
		dst[2][p] = (b0 >> 24) | (b1 << 8) | (b0 << 16);
		dst[3][p] = (b0 >> 16) | (b1 << 16) | (b0 << 24);
		dst[4][p] = (b0 >> 8) | (b1 << 24);
	}
}

static inline void bs_5w_smac4_k(uint32_t acc[5][4], const uint8_t *s0, const uint8_t *s1,
                                 const uint8_t *s2, const uint8_t *s3,
                                 const uint32_t vecs[5][SNOVA_l][4]) {
	gf16_bs32_smac_k(acc[0], s0, vecs[0], SNOVA_l);
	gf16_bs32_smac2_k(acc[1], s0, s1, vecs[1], 0x000000FFu, SNOVA_l);
	gf16_bs32_smac2_k(acc[2], s1, s2, vecs[2], 0x0000FFFFu, SNOVA_l);
	gf16_bs32_smac2_k(acc[3], s2, s3, vecs[3], 0x00FFFFFFu, SNOVA_l);
	gf16_bs32_smac_k(acc[4], s3, vecs[4], SNOVA_l);
}

static inline uint8_t whipped_5w_get(const uint32_t w5[5][SNOVA_l][4], int q, int k1, int pos) {
	int bit = q * 40 + pos;
	return gf16_bs32_get(w5[bit >> 5][k1], bit & 31);
}

static void accum_t1_5w(uint32_t sum_t1_5w[10][5][4], const uint32_t sum_t0_rep[5][SNOVA_l][4],
                        const uint32_t w_ni_5w[5][SNOVA_l][4], int q_ni) {
	for (int g = 0; g < 10; g++) {
		uint8_t s[4][SNOVA_l];
		for (int r = 0; r < 4; r++) {
			int pos = g * 4 + r;
			for (int k1 = 0; k1 < SNOVA_l; k1++) {
				s[r][k1] = whipped_5w_get(w_ni_5w, q_ni, k1, pos);
			}
		}
		bs_5w_smac4_k(sum_t1_5w[g], s[0], s[1], s[2], s[3], sum_t0_rep);
	}
}
#endif

static inline void bs_lr_extract_r(uint32_t out[4], const uint32_t src[LR_CHUNKS][4], int offset) {
	int c = offset >> 5;
	int s = offset & 31;
	if (s + SNOVA_r <= 32) {
		for (int p = 0; p < 4; p++) {
			out[p] = (src[c][p] >> s) & MASK_R;
		}
	} else {
		int hi = 32 - s;
		for (int p = 0; p < 4; p++) {
			out[p] = ((src[c][p] >> s) | (src[c + 1][p] << hi)) & MASK_R;
		}
	}
}

static inline void bs_lr_or_r(uint32_t dst[LR_CHUNKS][4], const uint32_t src[4], int offset) {
	int c = offset >> 5;
	int s = offset & 31;
	for (int p = 0; p < 4; p++) {
		uint32_t v = src[p] & MASK_R;
		dst[c][p] |= (v << s);
		if (s + SNOVA_r > 32) {
			dst[c + 1][p] |= (v >> (32 - s));
		}
	}
}

static inline void bs_lr_broadcast_r(uint32_t dst[LR_CHUNKS][4], uint8_t scalar, int offset) {
	uint32_t blk[4];
	blk[0] = (uint32_t)(-(int32_t)((scalar >> 0) & 1u)) & MASK_R;
	blk[1] = (uint32_t)(-(int32_t)((scalar >> 1) & 1u)) & MASK_R;
	blk[2] = (uint32_t)(-(int32_t)((scalar >> 2) & 1u)) & MASK_R;
	blk[3] = (uint32_t)(-(int32_t)((scalar >> 3) & 1u)) & MASK_R;
	bs_lr_or_r(dst, blk, offset);
}

static inline void bs_gauss_xor_lr(uint32_t row[GAUSS_CHUNKS][4], const uint32_t blk[LR_CHUNKS][4], int bit_off) {
	for (int c = 0; c < LR_CHUNKS; c++) {
		int nbits = (c == LR_CHUNKS - 1) ? (SNOVA_lr - c * 32) : 32;
		uint32_t mask = (nbits == 32) ? 0xFFFFFFFFu : ((1u << nbits) - 1u);
		int pos = bit_off + (c << 5);
		int gc = pos >> 5;
		int gs = pos & 31;
		for (int p = 0; p < 4; p++) {
			uint32_t v = blk[c][p] & mask;
			row[gc][p] ^= (v << gs);
			if (gs != 0 && gs + nbits > 32) {
				row[gc + 1][p] ^= (v >> (32 - gs));
			}
		}
	}
}

static inline void pack_n_nibbles(uint32_t out[4], const uint8_t *in, int n) {
	uint32_t b0 = 0, b1 = 0, b2 = 0, b3 = 0;
	for (int i = 0; i < n; i++) {
		uint32_t v = in[i];
		b0 |= (v & 1u) << i;
		b1 |= ((v >> 1) & 1u) << i;
		b2 |= ((v >> 2) & 1u) << i;
		b3 |= ((v >> 3) & 1u) << i;
	}
	out[0] = b0;
	out[1] = b1;
	out[2] = b2;
	out[3] = b3;
}

static inline void convert_bytes_to_GF(uint8_t *gf_array, const uint8_t *byte_array, size_t num) {
	for (size_t idx = 0; idx < num / 2; idx++) {
		gf_array[2 * idx] = byte_array[idx] & 0xf;
		gf_array[2 * idx + 1] = byte_array[idx] >> 4;
	}
	if (num & 1) {
		gf_array[num - 1] = byte_array[num / 2] & 0xf;
	}
}

/* Nibble access to a packed GF(16) array (element 2i in the low nibble). Indices are public. */
static inline void gf_packed_xor(uint8_t *packed, int idx, uint8_t val) {
	packed[idx >> 1] ^= (uint8_t)((val & 0xf) << ((idx & 1) << 2));
}

static inline uint8_t gf_packed_get(const uint8_t *packed, int idx) {
	return (uint8_t)((packed[idx >> 1] >> ((idx & 1) << 2)) & 0xf);
}

static inline void hash_combined(uint8_t *hash_out, const uint8_t *m, size_t mlen, const uint8_t *pk_seed,
                                 const uint8_t *salt) {
	shake_t state;
	shake256_init(&state);
#if HASH_PK
	shake_absorb(&state, pk_seed, BYTES_PK_HASH);
#else
	shake_absorb(&state, pk_seed, SEED_LENGTH_PUBLIC);
#endif
	shake_absorb(&state, m, mlen);
	shake_absorb(&state, salt, BYTES_SALT);
	shake_finalize(&state);
	shake_squeeze(hash_out, BYTES_HASH, &state);
}

/*
 * Expand T12 directly into bit-planes.
 * Lane (no * SNOVA_l + j1) of T12_bs[nv][k1] holds T12[(nv*o + no)*l^2 + k1*l + j1].
 */
static void expand_T12_bs(uint32_t T12_bs[SNOVA_v][SNOVA_l][4], const uint8_t *seed) {
	uint8_t T12coef[SNOVA_o * SNOVA_v * SNOVA_l];
	uint8_t sk_data[(SNOVA_o * SNOVA_v * SNOVA_l + 1) / 2];

	shake256(sk_data, sizeof(sk_data), seed, SEED_LENGTH_PRIVATE);
	convert_bytes_to_GF(T12coef, sk_data, SNOVA_o * SNOVA_v * SNOVA_l);

	uint32_t S_row_bs[SNOVA_l][SNOVA_l][4];
	for (int a = 0; a < SNOVA_l; a++) {
		for (int k1 = 0; k1 < SNOVA_l; k1++) {
			pack_n_nibbles(S_row_bs[a][k1], &gf_S[a * SNOVA_l2 + k1 * SNOVA_l], SNOVA_l);
		}
	}

	memset(T12_bs, 0, sizeof(uint32_t) * SNOVA_v * SNOVA_l * 4);

	for (int nv = 0; nv < SNOVA_v; nv++) {
		for (int no = 0; no < SNOVA_o; no++) {
			size_t blk = (size_t)(nv * SNOVA_o + no);
			int shift = no * SNOVA_l;
			for (int k1 = 0; k1 < SNOVA_l; k1++) {
				uint32_t row[4] = {0, 0, 0, 0};
				for (int a = 0; a < SNOVA_l; a++) {
					gf16_bs32_smac(row, T12coef[blk * SNOVA_l + a], S_row_bs[a][k1]);
				}
				for (int p = 0; p < 4; p++) {
					T12_bs[nv][k1][p] |= (row[p] & MASK_L) << shift;
				}
			}
		}
	}

	SNOVA_SECURE_CLEAR(sk_data);
	SNOVA_SECURE_CLEAR(T12coef);
}

/* Whip an l x r signature block into l bit-plane vectors. */
static void whip_block_bs(uint32_t out_bs[SNOVA_l][LR_CHUNKS][4], const uint8_t sig_blk[SNOVA_lr]) {
	uint32_t sig_row_bs[SNOVA_l][4];
	for (int k1 = 0; k1 < SNOVA_l; k1++) {
		pack_n_nibbles(sig_row_bs[k1], &sig_blk[k1 * SNOVA_r], SNOVA_r);
	}
	for (int i1 = 0; i1 < SNOVA_l; i1++) {
		memset(out_bs[i1], 0, sizeof(out_bs[i1]));
		for (int ab = 0; ab < SNOVA_l; ab++) {
			uint32_t acc[4] = {0, 0, 0, 0};
			gf16_bs32_smac_k(acc, &gf_S[ab * SNOVA_l2 + i1 * SNOVA_l], sig_row_bs, SNOVA_l);
			bs_lr_or_r(out_bs[i1], acc, ab * SNOVA_r);
		}
	}
}

static void whip_block_packed(uint32_t out_bs[SNOVA_l][LR_CHUNKS][4], const uint8_t *sig_packed, int blk) {
	uint8_t sig_blk[SNOVA_lr];
	for (int i = 0; i < SNOVA_lr; i++) {
		sig_blk[i] = gf_packed_get(sig_packed, blk * SNOVA_lr + i);
	}
	whip_block_bs(out_bs, sig_blk);
	SNOVA_SECURE_CLEAR(sig_blk);
}

/*
 * Evaluate F_vv contribution for a single alpha:
 *   out_rhs ^= Am * (sum_{a1,b1} q1[a1] * q2[b1] * sum_t1[a1*r+i1][b1*r+j1]) * Bm
 */
static void eval_fvv_from_q1(uint8_t out_rhs[SNOVA_lr],
                             const uint32_t tmp_q1[SNOVA_r][LR_CHUNKS][4],
                             const uint8_t q2_loc[SNOVA_l],
                             const uint32_t Bm_row_bs[SNOVA_r][4],
                             int abq_idx) {
	uint32_t tmp_q12[SNOVA_r][4];
	uint32_t tmp_am[SNOVA_r][4];

	memset(tmp_q12, 0, sizeof(tmp_q12));
	for (int i1 = 0; i1 < SNOVA_r; i1++) {
		for (int b1 = 0; b1 < SNOVA_l; b1++) {
			uint32_t sl[4];
			bs_lr_extract_r(sl, tmp_q1[i1], b1 * SNOVA_r);
			gf16_bs32_smac(tmp_q12[i1], q2_loc[b1], sl);
		}
	}

	memset(tmp_am, 0, sizeof(tmp_am));
	for (int i1 = 0; i1 < SNOVA_r; i1++) {
		uint8_t arow[SNOVA_r];
		for (int k1 = 0; k1 < SNOVA_r; k1++) {
			arow[k1] = abq_get(fixedAm_pk, abq_idx * SNOVA_r2 + i1 * SNOVA_r + k1);
		}
		gf16_bs32_smac_k(tmp_am[i1], arow, tmp_q12, SNOVA_r);
	}

	for (int i1 = 0; i1 < SNOVA_r; i1++) {
		uint32_t row[4] = {0, 0, 0, 0};
		uint8_t srow[SNOVA_r];
		for (int k1 = 0; k1 < SNOVA_r; k1++) {
			srow[k1] = gf16_bs32_get(tmp_am[i1], k1);
		}
		gf16_bs32_smac_k(row, srow, Bm_row_bs, SNOVA_r);
		for (int j1 = 0; j1 < SNOVA_l; j1++) {
			out_rhs[i1 * SNOVA_l + j1] ^= gf16_bs32_get(row, j1);
		}
	}
}

static void eval_fvv_alpha_bs(uint8_t out_rhs[SNOVA_lr],
                              const uint32_t sum_t1_bs[SNOVA_lr][LR_CHUNKS][4],
                              const uint8_t q1_loc[SNOVA_l],
                              const uint8_t q2_loc[SNOVA_l],
                              const uint32_t Bm_row_bs[SNOVA_r][4],
                              int abq_idx) {
	uint32_t tmp_q1[SNOVA_r][LR_CHUNKS][4];
	memset(tmp_q1, 0, sizeof(tmp_q1));
	for (int i1 = 0; i1 < SNOVA_r; i1++) {
		for (int a1 = 0; a1 < SNOVA_l; a1++) {
			bs_lr_smac(tmp_q1[i1], q1_loc[a1], sum_t1_bs[a1 * SNOVA_r + i1]);
		}
	}
	eval_fvv_from_q1(out_rhs, tmp_q1, q2_loc, Bm_row_bs, abq_idx);
}

#if USE_5W
/* Same as eval_fvv_alpha_bs, but reads sum_t1 in the five-word layout: block b is lane group b & 3 of sum_t1_5w[b >> 2]. */
static void eval_fvv_alpha_5w(uint8_t out_rhs[SNOVA_lr],
                              const uint32_t sum_t1_5w[SNOVA_lr / 4][5][4],
                              const uint8_t q1_loc[SNOVA_l],
                              const uint8_t q2_loc[SNOVA_l],
                              const uint32_t Bm_row_bs[SNOVA_r][4],
                              int abq_idx) {
	uint32_t tmp_q1[SNOVA_r][LR_CHUNKS][4];
	memset(tmp_q1, 0, sizeof(tmp_q1));
	for (int i1 = 0; i1 < SNOVA_r; i1++) {
		for (int a1 = 0; a1 < SNOVA_l; a1++) {
			int b = a1 * SNOVA_r + i1;
			uint32_t blk[2][4];
			unpack_5w_q(blk, sum_t1_5w[b >> 2], b & 3);
			bs_lr_smac(tmp_q1[i1], q1_loc[a1], blk);
		}
	}
	eval_fvv_from_q1(out_rhs, tmp_q1, q2_loc, Bm_row_bs, abq_idx);
}
#endif

int SNOVA_NAMESPACE(genkeys)(uint8_t *pk, uint8_t *sk, const uint8_t *seed) {
	uint32_t T12_bs[SNOVA_v][SNOVA_l][4];
	expand_T12_bs(T12_bs, seed + SEED_LENGTH_PUBLIC);

	snova_pk_expander_t instance;
	snova_pk_expander_init(&instance, seed, SEED_LENGTH_PUBLIC);

	snova_pk_expander_t p12_instance;
	snova_pk_expander_init(&p12_instance, seed, SEED_LENGTH_PUBLIC);
	snova_pk_expander_goto(&p12_instance, SNOVA_m1 * SNOVA_v * SNOVA_v * SNOVA_l2);

	snova_pk_expander_t p21_instance;
	snova_pk_expander_init(&p21_instance, seed, SEED_LENGTH_PUBLIC);
	snova_pk_expander_goto(&p21_instance, SNOVA_m1 * SNOVA_v * SNOVA_n * SNOVA_l2);

	int idx = 0;
	uint8_t *pp22 = pk + SEED_LENGTH_PUBLIC;
	uint32_t F11i_bs[SNOVA_l][4];
	uint32_t P22_bs[SNOVA_o * SNOVA_l][4];

	for (int mi = 0; mi < SNOVA_m1; mi++) {
		memset(P22_bs, 0, sizeof(P22_bs));

		for (int nj = 0; nj < SNOVA_v; nj++) {
			memset(F11i_bs, 0, sizeof(F11i_bs));
			for (int nk = 0; nk < SNOVA_v; nk++) {
				uint8_t P11b[SNOVA_l2];
				snova_pk_expander_squeeze(P11b, SNOVA_l2, &instance);
				for (int i1 = 0; i1 < SNOVA_l; i1++) {
					gf16_bs32_smac_k(F11i_bs[i1], &P11b[i1 * SNOVA_l], T12_bs[nk], SNOVA_l);
				}
			}

			for (int nk = 0; nk < SNOVA_o; nk++) {
				for (int i1 = 0; i1 < SNOVA_l; i1++) {
					uint8_t t_row[SNOVA_l];
					for (int k1 = 0; k1 < SNOVA_l; k1++) {
						t_row[k1] = gf16_bs32_get(T12_bs[nj][i1], nk * SNOVA_l + k1);
					}
					gf16_bs32_smac_k(P22_bs[nk * SNOVA_l + i1], t_row, F11i_bs, SNOVA_l);
				}
			}
		}

		for (int nj = 0; nj < SNOVA_v; nj++) {
			uint32_t P12_bs[SNOVA_l][4];
			memset(P12_bs, 0, sizeof(P12_bs));
			for (int ni = 0; ni < SNOVA_o; ni++) {
				uint8_t P12b[SNOVA_l2];
				snova_pk_expander_squeeze(P12b, SNOVA_l2, &p12_instance);
				for (int k1 = 0; k1 < SNOVA_l; k1++) {
					for (int j1 = 0; j1 < SNOVA_l; j1++) {
						gf16_bs32_xor_lane(P12_bs[k1], ni * SNOVA_l + j1, P12b[k1 * SNOVA_l + j1]);
					}
				}
			}
			for (int nk = 0; nk < SNOVA_o; nk++) {
				for (int i1 = 0; i1 < SNOVA_l; i1++) {
					uint8_t t_row[SNOVA_l];
					for (int k1 = 0; k1 < SNOVA_l; k1++) {
						t_row[k1] = gf16_bs32_get(T12_bs[nj][i1], nk * SNOVA_l + k1);
					}
					gf16_bs32_smac_k(P22_bs[nk * SNOVA_l + i1], t_row, P12_bs, SNOVA_l);
				}
			}
		}

		for (int nk = 0; nk < SNOVA_o; nk++) {
			for (int nj = 0; nj < SNOVA_v; nj++) {
				uint8_t P21b[SNOVA_l2];
				snova_pk_expander_squeeze(P21b, SNOVA_l2, &p21_instance);
				for (int i1 = 0; i1 < SNOVA_l; i1++) {
					gf16_bs32_smac_k(P22_bs[nk * SNOVA_l + i1], &P21b[i1 * SNOVA_l], T12_bs[nj], SNOVA_l);
				}
			}
		}

		for (int nk = 0; nk < SNOVA_o; nk++) {
			for (int ni = 0; ni < SNOVA_o; ni++) {
				for (int i1 = 0; i1 < SNOVA_l; i1++) {
					for (int j1 = 0; j1 < SNOVA_l; j1++) {
						uint8_t val = gf16_bs32_get(P22_bs[nk * SNOVA_l + i1], ni * SNOVA_l + j1);
						if (idx & 1) {
							pp22[idx / 2] ^= (uint8_t)((val << 4) & 0xf0);
						} else {
							pp22[idx / 2] = val & 0xf;
						}
						idx++;
					}
				}
			}
		}
	}

	snova_pk_expander_free(&instance);
	snova_pk_expander_free(&p12_instance);
	snova_pk_expander_free(&p21_instance);

	memcpy(pk, seed, SEED_LENGTH_PUBLIC);
	memcpy(sk, seed, SEED_LENGTH_PUBLIC + SEED_LENGTH_PRIVATE);
#if HASH_PK
	shake256(sk + SEED_LENGTH_PUBLIC + SEED_LENGTH_PRIVATE, BYTES_PK_HASH, pk, BYTES_PK);
#endif

	SNOVA_SECURE_CLEAR(T12_bs);
	SNOVA_SECURE_CLEAR(F11i_bs);
	return 0;
}

#if USE_GW
#define NGV (SNOVA_v / GW_G)
#define NRV (SNOVA_v % GW_G)
#define SIG_REM(nj) (&sig_rem[(nj) - NGV * GW_G])
#define SIG_GET(ni, pc, k1, pb) \
	((void)(pc), (ni) < NGV * GW_G ? gw_get_elem(sig_grp[(ni) / GW_G], (ni) % GW_G, k1, pb) \
	                               : gf16_bs32_get(sig_rem[(ni) - NGV * GW_G][k1], pb))
#else
#define SIG_REM(nj) whipped_sig_bs[nj]
#define SIG_GET(ni, pc, k1, pb) gf16_bs32_get(whipped_sig_bs[ni][pc][k1], pb)
#endif

int SNOVA_NAMESPACE(sign)(const expanded_SK *skx_arg, uint8_t *sig, const uint8_t *digest, const size_t len_digest,
                          const uint8_t *salt) {
	const uint8_t *sk = (const uint8_t *)skx_arg;
	const uint8_t *s_pk_seed = sk;
	const uint8_t *s_sk_seed = sk + SEED_LENGTH_PUBLIC;
#if HASH_PK
	const uint8_t *s_pk_hash = sk + SEED_LENGTH_PUBLIC + SEED_LENGTH_PRIVATE;
#endif

	uint32_t T12_bs[SNOVA_v][SNOVA_l][4];
	expand_T12_bs(T12_bs, s_sk_seed);

	uint32_t gf_S_bs[SNOVA_l][4];
	for (int a = 0; a < SNOVA_l; a++) {
		pack_n_nibbles(gf_S_bs[a], &gf_S[a * SNOVA_l2], SNOVA_l2);
	}

	/* Message hash kept packed (two elements per byte), unpacked into gauss_rhs per attempt */
	uint8_t sign_hashb[BYTES_HASH];
#if HASH_PK
	hash_combined(sign_hashb, digest, len_digest, s_pk_hash, salt);
#else
	hash_combined(sign_hashb, digest, len_digest, s_pk_seed, salt);
#endif

	/* Signature kept packed (two elements per byte), same layout as the output */
#if ((SNOVA_v * SNOVA_lr) & 1)
#error "packed vinegar copy needs an even number of vinegar elements"
#endif
	uint8_t sig_packed[BYTES_GF(SNOVA_n * SNOVA_lr)] = {0};
	uint8_t num_sign = 0;

	while (1) {
		num_sign++;
		if (num_sign == 255) {
			memset(sig, 0, BYTES_SIGNATURE);
			return -1;
		}

		uint32_t gauss_bs[GAUSS_N][GAUSS_CHUNKS][4];
		uint8_t gauss_rhs[GAUSS_N];
		int flag_redo = 0;

#if USE_5W
		uint32_t whipped_sig_5w[SNOVA_v / 4][5][SNOVA_l][4];
#elif USE_GW
		/* Vinegar signature blocks in groups of GW_G, the remaining blocks one per vector */
		uint32_t sig_grp[NGV][GW_W][SNOVA_l][4];
		uint32_t sig_rem[NRV ? NRV : 1][SNOVA_l][4];
#else
		uint32_t whipped_sig_bs[SNOVA_v][LR_CHUNKS][SNOVA_l][4];
#endif

		/* 1. Generate vinegar variables */
		{
			uint8_t vinegar_in_byte[NUM_GEN_SEC_BYTES];
			shake_t v_instance;
			shake256_init(&v_instance);
			shake_absorb(&v_instance, s_sk_seed, SEED_LENGTH_PRIVATE);
			shake_absorb(&v_instance, digest, BYTES_DIGEST);
			shake_absorb(&v_instance, salt, BYTES_SALT);
			shake_absorb(&v_instance, &num_sign, 1);
			shake_finalize(&v_instance);
			shake_squeeze(vinegar_in_byte, NUM_GEN_SEC_BYTES, &v_instance);

			memcpy(sig_packed, vinegar_in_byte, BYTES_GF(SNOVA_v * SNOVA_lr));
			SNOVA_SECURE_CLEARI(v_instance);
			SNOVA_SECURE_CLEAR(vinegar_in_byte);
		}

		/* 2. Bitsliced vinegar whipping */
		{
#if USE_5W
			uint32_t blks[4][SNOVA_l][2][4];
			for (int g = 0; g < SNOVA_v / 4; ++g) {
				for (int q = 0; q < 4; ++q) {
					whip_block_packed(blks[q], sig_packed, g * 4 + q);
				}
				for (int i1 = 0; i1 < SNOVA_l; i1++) {
					uint32_t src4[4][2][4];
					uint32_t dst5[5][4];
					for (int q = 0; q < 4; q++) {
						memcpy(src4[q], blks[q][i1], sizeof(src4[q]));
					}
					pack4_lr_to_5w(dst5, src4);
					for (int w = 0; w < 5; w++) {
						memcpy(whipped_sig_5w[g][w][i1], dst5[w], sizeof(dst5[w]));
					}
				}
			}
			SNOVA_SECURE_CLEAR(blks);
#else
			uint32_t blk_bs[SNOVA_l][LR_CHUNKS][4];
#if USE_GW
			memset(sig_grp, 0, sizeof(sig_grp));
#endif
			for (int ni = 0; ni < SNOVA_v; ++ni) {
				whip_block_packed(blk_bs, sig_packed, ni);
#if USE_GW
				if (ni < NGV * GW_G) {
					gw_put(sig_grp[ni / GW_G], ni % GW_G, blk_bs);
				} else {
					for (int i1 = 0; i1 < SNOVA_l; i1++) {
						memcpy(sig_rem[ni - NGV * GW_G][i1], blk_bs[i1][0], sizeof(blk_bs[i1][0]));
					}
				}
#else
				for (int c = 0; c < LR_CHUNKS; c++) {
					for (int i1 = 0; i1 < SNOVA_l; i1++) {
						memcpy(whipped_sig_bs[ni][c][i1], blk_bs[i1][c], sizeof(blk_bs[i1][c]));
					}
				}
#endif
			}
			SNOVA_SECURE_CLEAR(blk_bs);
#endif
		}

		memset(gauss_bs, 0, sizeof(gauss_bs));
		convert_bytes_to_GF(gauss_rhs, sign_hashb, GAUSS_N);

		/* 3. Stream public key slices and accumulate central map + Gauss matrix */
		{
			snova_pk_expander_t instance;
			snova_pk_expander_init(&instance, s_pk_seed, SEED_LENGTH_PUBLIC);

			snova_pk_expander_t p12_instance;
			snova_pk_expander_init(&p12_instance, s_pk_seed, SEED_LENGTH_PUBLIC);
			snova_pk_expander_goto(&p12_instance, SNOVA_m1 * SNOVA_v * SNOVA_v * SNOVA_l2);

			snova_pk_expander_t p21_instance;
			snova_pk_expander_init(&p21_instance, s_pk_seed, SEED_LENGTH_PUBLIC);
			snova_pk_expander_goto(&p21_instance, SNOVA_m1 * SNOVA_v * SNOVA_n * SNOVA_l2);

#if USE_5W
			uint32_t sum_t1_5w[SNOVA_lr / 4][5][4];
#else
			uint32_t sum_t1_bs[SNOVA_lr][LR_CHUNKS][4];
#endif
			uint32_t whipped_F12_bs[SNOVA_l * SNOVA_o][LR_CHUNKS][4];
			uint32_t whipped_F21_bs[SNOVA_o * SNOVA_l][LR_CHUNKS][4];

			for (int mi_prime = 0; mi_prime < SNOVA_m1; ++mi_prime) {
#if !USE_5W
				memset(sum_t1_bs, 0, sizeof(sum_t1_bs));
#endif
				memset(whipped_F12_bs, 0, sizeof(whipped_F12_bs));
				memset(whipped_F21_bs, 0, sizeof(whipped_F21_bs));

#if USE_5W
				{
					uint32_t sum_t0_5w[SNOVA_l][5][4];
					uint32_t sum_t0_lr[2][SNOVA_l][4];
					uint32_t sum_t0_rep[5][SNOVA_l][4];
					uint32_t w_ni_lr[2][SNOVA_l][4];
					uint32_t F12_bs[SNOVA_l][4];

					memset(sum_t1_5w, 0, sizeof(sum_t1_5w));

					for (int ni = 0; ni < SNOVA_v; ++ni) {
						memset(sum_t0_5w, 0, sizeof(sum_t0_5w));
						memset(F12_bs, 0, sizeof(F12_bs));

						/* P11 inner v-loop (4 nj blocks -> 5 words) */
						for (int ng = 0; ng < SNOVA_v / 4; ++ng) {
							uint8_t P11b[4][SNOVA_l2];
							for (int q = 0; q < 4; ++q) {
								snova_pk_expander_squeeze(P11b[q], SNOVA_l2, &instance);
							}
							for (int i1 = 0; i1 < SNOVA_l; i1++) {
								for (int q = 0; q < 4; ++q) {
									gf16_bs32_smac_k(F12_bs[i1], &P11b[q][i1 * SNOVA_l], T12_bs[ng * 4 + q], SNOVA_l);
								}
								bs_5w_smac4_k(sum_t0_5w[i1], &P11b[0][i1 * SNOVA_l], &P11b[1][i1 * SNOVA_l],
								              &P11b[2][i1 * SNOVA_l], &P11b[3][i1 * SNOVA_l], whipped_sig_5w[ng]);
							}
						}

						/* Fold sum_t0_5w -> 40-lane sum_t0_lr and 4x-replicated sum_t0_rep */
						for (int i1 = 0; i1 < SNOVA_l; i1++) {
							uint32_t folded[2][4];
							uint32_t rep5[5][4];
							fold_5w_to_lr(folded, sum_t0_5w[i1]);
							memcpy(sum_t0_lr[0][i1], folded[0], sizeof(folded[0]));
							memcpy(sum_t0_lr[1][i1], folded[1], sizeof(folded[1]));
							rep4_lr_to_5w(rep5, folded);
							for (int w = 0; w < 5; w++) {
								memcpy(sum_t0_rep[w][i1], rep5[w], sizeof(rep5[w]));
							}
						}

						/* Left, transposed whipped_sig -> sum_t1_5w */
						accum_t1_5w(sum_t1_5w, sum_t0_rep, whipped_sig_5w[ni >> 2], ni & 3);

						/* Unpack single whipped_sig[ni] for F12 contribution */
						for (int k1 = 0; k1 < SNOVA_l; k1++) {
							uint32_t tmp2[2][4];
							unpack_5w_one_lr(tmp2, whipped_sig_5w[ni >> 2], ni & 3, k1);
							memcpy(w_ni_lr[0][k1], tmp2[0], sizeof(tmp2[0]));
							memcpy(w_ni_lr[1][k1], tmp2[1], sizeof(tmp2[1]));
						}

						/* whipped_F12 contribution from F12_bs */
						for (int nk = 0; nk < SNOVA_o; nk++) {
							for (int i1 = 0; i1 < SNOVA_l; i1++) {
								uint8_t f_vec[SNOVA_l];
								for (int k1 = 0; k1 < SNOVA_l; k1++) {
									f_vec[k1] = gf16_bs32_get(F12_bs[k1], nk * SNOVA_l + i1);
								}
								bs_lr_smac_k(whipped_F12_bs[i1 * SNOVA_o + nk], f_vec, w_ni_lr);
							}
						}

						/* whipped_F21 contribution from T12_bs * sum_t0_lr */
						for (int nk = 0; nk < SNOVA_o; nk++) {
							for (int i1 = 0; i1 < SNOVA_l; i1++) {
								uint8_t t_vec[SNOVA_l];
								for (int k1 = 0; k1 < SNOVA_l; k1++) {
									t_vec[k1] = gf16_bs32_get(T12_bs[ni][i1], nk * SNOVA_l + k1);
								}
								bs_lr_smac_k(whipped_F21_bs[nk * SNOVA_l + i1], t_vec, sum_t0_lr);
							}
						}
					}

					SNOVA_SECURE_CLEAR(sum_t0_5w);
					SNOVA_SECURE_CLEAR(sum_t0_lr);
					SNOVA_SECURE_CLEAR(sum_t0_rep);
					SNOVA_SECURE_CLEAR(w_ni_lr);
					SNOVA_SECURE_CLEAR(F12_bs);
				}

				/* P12 stream -> whipped_F12_bs (4 nj blocks -> 5 words) */
				{
					uint32_t f12_5w[SNOVA_l * SNOVA_o][5][4];
					memset(f12_5w, 0, sizeof(f12_5w));
					for (int ng = 0; ng < SNOVA_v / 4; ++ng) {
						uint8_t P12b[4][SNOVA_o][SNOVA_l2];
						for (int q = 0; q < 4; ++q) {
							for (int idx = 0; idx < SNOVA_o; idx++) {
								snova_pk_expander_squeeze(P12b[q][idx], SNOVA_l2, &p12_instance);
							}
						}
						for (int idx = 0; idx < SNOVA_o; idx++) {
							for (int i1 = 0; i1 < SNOVA_l; i1++) {
								uint8_t p_col[4][SNOVA_l];
								for (int q = 0; q < 4; q++) {
									for (int k1 = 0; k1 < SNOVA_l; k1++) {
										p_col[q][k1] = P12b[q][idx][k1 * SNOVA_l + i1];
									}
								}
								bs_5w_smac4_k(f12_5w[i1 * SNOVA_o + idx], p_col[0], p_col[1], p_col[2], p_col[3],
								              whipped_sig_5w[ng]);
							}
						}
					}
					for (int r = 0; r < SNOVA_l * SNOVA_o; r++) {
						uint32_t folded[2][4];
						fold_5w_to_lr(folded, f12_5w[r]);
						for (int c = 0; c < 2; c++) {
							for (int p = 0; p < 4; p++) {
								whipped_F12_bs[r][c][p] ^= folded[c][p];
							}
						}
					}
					SNOVA_SECURE_CLEAR(f12_5w);
				}

				/* P21 stream -> whipped_F21_bs (4 nj blocks -> 5 words) */
				for (int idx = 0; idx < SNOVA_o; idx++) {
					uint32_t f21_5w[SNOVA_l][5][4];
					memset(f21_5w, 0, sizeof(f21_5w));
					for (int ng = 0; ng < SNOVA_v / 4; ++ng) {
						uint8_t P21b[4][SNOVA_l2];
						for (int q = 0; q < 4; ++q) {
							snova_pk_expander_squeeze(P21b[q], SNOVA_l2, &p21_instance);
						}
						for (int i1 = 0; i1 < SNOVA_l; i1++) {
							bs_5w_smac4_k(f21_5w[i1], &P21b[0][i1 * SNOVA_l], &P21b[1][i1 * SNOVA_l],
							              &P21b[2][i1 * SNOVA_l], &P21b[3][i1 * SNOVA_l], whipped_sig_5w[ng]);
						}
					}
					for (int i1 = 0; i1 < SNOVA_l; i1++) {
						uint32_t folded[2][4];
						fold_5w_to_lr(folded, f21_5w[i1]);
						for (int c = 0; c < 2; c++) {
							for (int p = 0; p < 4; p++) {
								whipped_F21_bs[idx * SNOVA_l + i1][c][p] ^= folded[c][p];
							}
						}
					}
					SNOVA_SECURE_CLEAR(f21_5w);
				}
#else
				{
					uint32_t sum_t0_bs[LR_CHUNKS][SNOVA_l][4];
					uint32_t F12_bs[SNOVA_l][4];

					for (int ni = 0; ni < SNOVA_v; ++ni) {
						memset(sum_t0_bs, 0, sizeof(sum_t0_bs));
						memset(F12_bs, 0, sizeof(F12_bs));

						/* P11 inner v-loop */
#if USE_GW
						{
							uint32_t acc_g[SNOVA_l][GW_W][4];
							memset(acc_g, 0, sizeof(acc_g));
							for (int g = 0; g < NGV; ++g) {
								uint8_t P11b[GW_G][SNOVA_l2];
								for (int q = 0; q < GW_G; q++) {
									snova_pk_expander_squeeze(P11b[q], SNOVA_l2, &instance);
								}
								for (int i1 = 0; i1 < SNOVA_l; i1++) {
									const uint8_t *s_q[GW_G];
									for (int q = 0; q < GW_G; q++) {
										gf16_bs32_smac_k(F12_bs[i1], &P11b[q][i1 * SNOVA_l], T12_bs[g * GW_G + q], SNOVA_l);
										s_q[q] = &P11b[q][i1 * SNOVA_l];
									}
									gw_smac_group(acc_g[i1], s_q, sig_grp[g]);
								}
							}
							for (int i1 = 0; i1 < SNOVA_l; i1++) {
								gw_fold_xor(sum_t0_bs[0][i1], acc_g[i1]);
							}
							SNOVA_SECURE_CLEAR(acc_g);
						}
						for (int nj = NGV * GW_G; nj < SNOVA_v; ++nj) {
#else
						for (int nj = 0; nj < SNOVA_v; ++nj) {
#endif
							uint8_t P11b[SNOVA_l2];
							snova_pk_expander_squeeze(P11b, SNOVA_l2, &instance);

							for (int i1 = 0; i1 < SNOVA_l; i1++) {
								gf16_bs32_smac_k(F12_bs[i1], &P11b[i1 * SNOVA_l], T12_bs[nj], SNOVA_l);
								for (int c = 0; c < LR_CHUNKS; c++) {
									gf16_bs32_smac_k(sum_t0_bs[c][i1], &P11b[i1 * SNOVA_l], SIG_REM(nj)[c], SNOVA_l);
								}
							}
						}

						/* Left, transposed whipped_sig -> sum_t1_bs */
						for (int pos = 0; pos < SNOVA_lr; pos++) {
							uint8_t s_vec[SNOVA_l];
							int pc = pos >> 5, pb = pos & 31;
							for (int k1 = 0; k1 < SNOVA_l; k1++) {
								s_vec[k1] = SIG_GET(ni, pc, k1, pb);
							}
							bs_lr_smac_k(sum_t1_bs[pos], s_vec, sum_t0_bs);
						}

						/* whipped_F12 contribution from F12_bs */
#if USE_GW
						uint32_t w_ni[1][SNOVA_l][4];
						if (ni < NGV * GW_G) {
							gw_get_block(w_ni[0], sig_grp[ni / GW_G], ni % GW_G);
						} else {
							memcpy(w_ni[0], sig_rem[ni - NGV * GW_G], sizeof(w_ni[0]));
						}
#define SIG_NI w_ni
#else
#define SIG_NI whipped_sig_bs[ni]
#endif
						for (int nk = 0; nk < SNOVA_o; nk++) {
							for (int i1 = 0; i1 < SNOVA_l; i1++) {
								uint8_t f_vec[SNOVA_l];
								for (int k1 = 0; k1 < SNOVA_l; k1++) {
									f_vec[k1] = gf16_bs32_get(F12_bs[k1], nk * SNOVA_l + i1);
								}
								bs_lr_smac_k(whipped_F12_bs[i1 * SNOVA_o + nk], f_vec, SIG_NI);
							}
						}

						/* whipped_F21 contribution from T12_bs * sum_t0_bs */
						for (int nk = 0; nk < SNOVA_o; nk++) {
							for (int i1 = 0; i1 < SNOVA_l; i1++) {
								uint8_t t_vec[SNOVA_l];
								for (int k1 = 0; k1 < SNOVA_l; k1++) {
									t_vec[k1] = gf16_bs32_get(T12_bs[ni][i1], nk * SNOVA_l + k1);
								}
								bs_lr_smac_k(whipped_F21_bs[nk * SNOVA_l + i1], t_vec, sum_t0_bs);
							}
						}
					}

					SNOVA_SECURE_CLEAR(sum_t0_bs);
					SNOVA_SECURE_CLEAR(F12_bs);
				}

				/* P12 stream -> whipped_F12_bs */
#if USE_GW
				{
					uint32_t f12_g[SNOVA_l * SNOVA_o][GW_W][4];
					memset(f12_g, 0, sizeof(f12_g));
					for (int g = 0; g < NGV; ++g) {
						uint8_t P12b[GW_G][SNOVA_o][SNOVA_l2];
						for (int q = 0; q < GW_G; q++) {
							for (int idx = 0; idx < SNOVA_o; idx++) {
								snova_pk_expander_squeeze(P12b[q][idx], SNOVA_l2, &p12_instance);
							}
						}
						for (int idx = 0; idx < SNOVA_o; idx++) {
							for (int i1 = 0; i1 < SNOVA_l; i1++) {
								uint8_t p_col[GW_G][SNOVA_l];
								const uint8_t *s_q[GW_G];
								for (int q = 0; q < GW_G; q++) {
									for (int k1 = 0; k1 < SNOVA_l; k1++) {
										p_col[q][k1] = P12b[q][idx][k1 * SNOVA_l + i1];
									}
									s_q[q] = p_col[q];
								}
								gw_smac_group(f12_g[i1 * SNOVA_o + idx], s_q, sig_grp[g]);
							}
						}
					}
					for (int r = 0; r < SNOVA_l * SNOVA_o; r++) {
						gw_fold_xor(whipped_F12_bs[r][0], f12_g[r]);
					}
					SNOVA_SECURE_CLEAR(f12_g);
				}
				for (int nj = NGV * GW_G; nj < SNOVA_v; ++nj) {
#else
				for (int nj = 0; nj < SNOVA_v; ++nj) {
#endif
					for (int idx = 0; idx < SNOVA_o; idx++) {
						uint8_t P12b[SNOVA_l2];
						snova_pk_expander_squeeze(P12b, SNOVA_l2, &p12_instance);
						for (int i1 = 0; i1 < SNOVA_l; i1++) {
							uint8_t p_col[SNOVA_l];
							for (int k1 = 0; k1 < SNOVA_l; k1++) {
								p_col[k1] = P12b[k1 * SNOVA_l + i1];
							}
							bs_lr_smac_k(whipped_F12_bs[i1 * SNOVA_o + idx], p_col, SIG_REM(nj));
						}
					}
				}

				/* P21 stream -> whipped_F21_bs */
				for (int idx = 0; idx < SNOVA_o; idx++) {
#if USE_GW
					{
						uint32_t f21_g[SNOVA_l][GW_W][4];
						memset(f21_g, 0, sizeof(f21_g));
						for (int g = 0; g < NGV; ++g) {
							uint8_t P21b[GW_G][SNOVA_l2];
							for (int q = 0; q < GW_G; q++) {
								snova_pk_expander_squeeze(P21b[q], SNOVA_l2, &p21_instance);
							}
							for (int i1 = 0; i1 < SNOVA_l; i1++) {
								const uint8_t *s_q[GW_G];
								for (int q = 0; q < GW_G; q++) {
									s_q[q] = &P21b[q][i1 * SNOVA_l];
								}
								gw_smac_group(f21_g[i1], s_q, sig_grp[g]);
							}
						}
						for (int i1 = 0; i1 < SNOVA_l; i1++) {
							gw_fold_xor(whipped_F21_bs[idx * SNOVA_l + i1][0], f21_g[i1]);
						}
						SNOVA_SECURE_CLEAR(f21_g);
					}
					for (int nj = NGV * GW_G; nj < SNOVA_v; ++nj) {
#else
					for (int nj = 0; nj < SNOVA_v; ++nj) {
#endif
						uint8_t P21b[SNOVA_l2];
						snova_pk_expander_squeeze(P21b, SNOVA_l2, &p21_instance);
						for (int i1 = 0; i1 < SNOVA_l; i1++) {
							bs_lr_smac_k(whipped_F21_bs[idx * SNOVA_l + i1], &P21b[i1 * SNOVA_l], SIG_REM(nj));
						}
					}
				}
#endif

				/* Alpha loop */
				for (int alpha = 0; alpha < SNOVA_alpha; ++alpha) {
					int mi = (mi_prime + SNOVA_m1 * SNOVA_alpha - alpha) % SNOVA_m1;
					if (mi >= SNOVA_o) {
						continue;
					}
					int abq_idx = mi * SNOVA_alpha + alpha;

					uint8_t q1_loc[SNOVA_l], q2_loc[SNOVA_l];
					for (int k = 0; k < SNOVA_l; k++) {
						q1_loc[k] = abq_get(fixedq1_pk, abq_idx * SNOVA_l + k);
						q2_loc[k] = abq_get(fixedq2_pk, abq_idx * SNOVA_l + k);
					}

					uint32_t Bm_row_bs[SNOVA_r][4];
					for (int k1 = 0; k1 < SNOVA_r; k1++) {
						uint8_t brow[SNOVA_l];
						for (int j1 = 0; j1 < SNOVA_l; j1++) {
							brow[j1] = abq_get(fixedBm_pk, abq_idx * SNOVA_lr + k1 * SNOVA_l + j1);
						}
						pack_n_nibbles(Bm_row_bs[k1], brow, SNOVA_l);
					}

					/* F_vv RHS contribution */
#if USE_5W
					eval_fvv_alpha_5w(&gauss_rhs[mi * SNOVA_lr], sum_t1_5w, q1_loc, q2_loc, Bm_row_bs, abq_idx);
#else
					eval_fvv_alpha_bs(&gauss_rhs[mi * SNOVA_lr], sum_t1_bs, q1_loc, q2_loc, Bm_row_bs, abq_idx);
#endif

					/* F12 oil coefficients */
					{
						uint32_t t0_bs[SNOVA_o][SNOVA_l][4];
						uint32_t t1_bs[SNOVA_o][SNOVA_l][4];
						uint32_t t2_bs[SNOVA_o][SNOVA_l][4];
						uint32_t Am_col_bs[SNOVA_r][4];

						for (int k1 = 0; k1 < SNOVA_r; k1++) {
							uint8_t acol[SNOVA_r];
							for (int i1 = 0; i1 < SNOVA_r; i1++) {
								acol[i1] = abq_get(fixedAm_pk, abq_idx * SNOVA_r2 + i1 * SNOVA_r + k1);
							}
							pack_n_nibbles(Am_col_bs[k1], acol, SNOVA_r);
						}

						memset(t0_bs, 0, sizeof(t0_bs));
						for (int i1 = 0; i1 < SNOVA_l; i1++) {
							for (int idx = 0; idx < SNOVA_o; idx++) {
								for (int b1 = 0; b1 < SNOVA_l; b1++) {
									uint32_t sl[4];
									bs_lr_extract_r(sl, whipped_F12_bs[i1 * SNOVA_o + idx], b1 * SNOVA_r);
									gf16_bs32_smac(t0_bs[idx][i1], q1_loc[b1], sl);
								}
							}
						}

						memset(t1_bs, 0, sizeof(t1_bs));
						for (int idx = 0; idx < SNOVA_o; idx++) {
							for (int j1 = 0; j1 < SNOVA_l; j1++) {
								for (int k1 = 0; k1 < SNOVA_r; k1++) {
									gf16_bs32_smac(t1_bs[idx][j1], gf16_bs32_get(t0_bs[idx][j1], k1), Am_col_bs[k1]);
								}
							}
						}

						uint32_t q12_bs[4] = {0, 0, 0, 0};
						for (int a = 0; a < SNOVA_l; a++) {
							gf16_bs32_smac(q12_bs, q2_loc[a], gf_S_bs[a]);
						}

						memset(t2_bs, 0, sizeof(t2_bs));
						for (int idx = 0; idx < SNOVA_o; idx++) {
							for (int j1 = 0; j1 < SNOVA_l; j1++) {
								for (int k1 = 0; k1 < SNOVA_l; k1++) {
									gf16_bs32_smac(t2_bs[idx][j1], gf16_bs32_get(q12_bs, k1 * SNOVA_l + j1), t1_bs[idx][k1]);
								}
							}
						}

						uint32_t B_rep[SNOVA_l][LR_CHUNKS][4];
						memset(B_rep, 0, sizeof(B_rep));
						for (int ti2 = 0; ti2 < SNOVA_l; ti2++) {
							uint8_t bcol[SNOVA_r];
							uint32_t bcol_bs[4];
							for (int tj2 = 0; tj2 < SNOVA_r; tj2++) {
								bcol[tj2] = abq_get(fixedBm_pk, abq_idx * SNOVA_lr + tj2 * SNOVA_l + ti2);
							}
							pack_n_nibbles(bcol_bs, bcol, SNOVA_r);
							for (int tj1 = 0; tj1 < SNOVA_l; tj1++) {
								bs_lr_or_r(B_rep[ti2], bcol_bs, tj1 * SNOVA_r);
							}
						}

						for (int idx = 0; idx < SNOVA_o; idx++) {
							for (int ti1 = 0; ti1 < SNOVA_r; ti1++) {
								uint32_t G_bs[LR_CHUNKS][4];
								memset(G_bs, 0, sizeof(G_bs));
								for (int tj1 = 0; tj1 < SNOVA_l; tj1++) {
									bs_lr_broadcast_r(G_bs, gf16_bs32_get(t2_bs[idx][tj1], ti1), tj1 * SNOVA_r);
								}
								int row_base = mi * SNOVA_lr + ti1 * SNOVA_l;
								for (int ti2 = 0; ti2 < SNOVA_l; ti2++) {
									uint32_t tmp[LR_CHUNKS][4];
									memset(tmp, 0, sizeof(tmp));
									for (int c = 0; c < LR_CHUNKS; c++) {
										gf16_bs32_vmac(tmp[c], G_bs[c], B_rep[ti2][c]);
									}
									bs_gauss_xor_lr(gauss_bs[row_base + ti2], tmp, idx * SNOVA_lr);
								}
							}
						}

						SNOVA_SECURE_CLEAR(t0_bs);
						SNOVA_SECURE_CLEAR(t1_bs);
						SNOVA_SECURE_CLEAR(t2_bs);
					}

					/* F21 oil coefficients */
					{
						uint32_t t0_bs[SNOVA_o][SNOVA_l][4];
						uint32_t t1_bs[SNOVA_o][SNOVA_l][4];
						uint32_t t2_bs[SNOVA_o][SNOVA_l][4];

						memset(t0_bs, 0, sizeof(t0_bs));
						for (int idx = 0; idx < SNOVA_o; idx++) {
							for (int i1 = 0; i1 < SNOVA_l; i1++) {
								for (int b1 = 0; b1 < SNOVA_l; b1++) {
									uint32_t sl[4];
									bs_lr_extract_r(sl, whipped_F21_bs[idx * SNOVA_l + i1], b1 * SNOVA_r);
									gf16_bs32_smac(t0_bs[idx][i1], q2_loc[b1], sl);
								}
							}
						}

						memset(t1_bs, 0, sizeof(t1_bs));
						for (int idx = 0; idx < SNOVA_o; idx++) {
							for (int i1 = 0; i1 < SNOVA_l; i1++) {
								for (int k1 = 0; k1 < SNOVA_r; k1++) {
									gf16_bs32_smac(t1_bs[idx][i1], gf16_bs32_get(t0_bs[idx][i1], k1), Bm_row_bs[k1]);
								}
							}
						}

						uint32_t q12_bs[4] = {0, 0, 0, 0};
						for (int a = 0; a < SNOVA_l; a++) {
							gf16_bs32_smac(q12_bs, q1_loc[a], gf_S_bs[a]);
						}

						memset(t2_bs, 0, sizeof(t2_bs));
						for (int idx = 0; idx < SNOVA_o; idx++) {
							for (int i1 = 0; i1 < SNOVA_l; i1++) {
								for (int k1 = 0; k1 < SNOVA_l; k1++) {
									gf16_bs32_smac(t2_bs[idx][i1], gf16_bs32_get(q12_bs, i1 * SNOVA_l + k1), t1_bs[idx][k1]);
								}
							}
						}

						uint32_t A_rep[SNOVA_r][LR_CHUNKS][4];
						memset(A_rep, 0, sizeof(A_rep));
						for (int ti1 = 0; ti1 < SNOVA_r; ti1++) {
							uint8_t arow[SNOVA_r];
							uint32_t arow_bs[4];
							for (int tj2 = 0; tj2 < SNOVA_r; tj2++) {
								arow[tj2] = abq_get(fixedAm_pk, abq_idx * SNOVA_r2 + ti1 * SNOVA_r + tj2);
							}
							pack_n_nibbles(arow_bs, arow, SNOVA_r);
							for (int tj1 = 0; tj1 < SNOVA_l; tj1++) {
								bs_lr_or_r(A_rep[ti1], arow_bs, tj1 * SNOVA_r);
							}
						}

						for (int idx = 0; idx < SNOVA_o; idx++) {
							for (int ti2 = 0; ti2 < SNOVA_l; ti2++) {
								uint32_t G_bs[LR_CHUNKS][4];
								memset(G_bs, 0, sizeof(G_bs));
								for (int tj1 = 0; tj1 < SNOVA_l; tj1++) {
									bs_lr_broadcast_r(G_bs, gf16_bs32_get(t2_bs[idx][tj1], ti2), tj1 * SNOVA_r);
								}
								for (int ti1 = 0; ti1 < SNOVA_r; ti1++) {
									uint32_t tmp[LR_CHUNKS][4];
									memset(tmp, 0, sizeof(tmp));
									for (int c = 0; c < LR_CHUNKS; c++) {
										gf16_bs32_vmac(tmp[c], G_bs[c], A_rep[ti1][c]);
									}
									bs_gauss_xor_lr(gauss_bs[mi * SNOVA_lr + ti1 * SNOVA_l + ti2], tmp, idx * SNOVA_lr);
								}
							}
						}

						SNOVA_SECURE_CLEAR(t0_bs);
						SNOVA_SECURE_CLEAR(t1_bs);
						SNOVA_SECURE_CLEAR(t2_bs);
					}
				}
			}

			snova_pk_expander_free(&instance);
			snova_pk_expander_free(&p12_instance);
			snova_pk_expander_free(&p21_instance);
#if USE_5W
			SNOVA_SECURE_CLEAR(sum_t1_5w);
#else
			SNOVA_SECURE_CLEAR(sum_t1_bs);
#endif
			SNOVA_SECURE_CLEAR(whipped_F12_bs);
			SNOVA_SECURE_CLEAR(whipped_F21_bs);
		}

		/* 4. 32-column parallel constant-time Gaussian elimination */
		for (int mi2 = 0; mi2 < GAUSS_N; ++mi2) {
			int col_c = mi2 >> 5;
			int col_b = mi2 & 31;

			for (int j2 = mi2 + 1; j2 < GAUSS_N; ++j2) {
				uint8_t piv = gf16_bs32_get(gauss_bs[mi2][col_c], col_b);
				uint32_t swap_mask = (uint32_t)(-(int32_t)(piv == 0));

				for (int c = col_c; c < GAUSS_CHUNKS; c++) {
					gauss_bs[mi2][c][0] ^= gauss_bs[j2][c][0] & swap_mask;
					gauss_bs[mi2][c][1] ^= gauss_bs[j2][c][1] & swap_mask;
					gauss_bs[mi2][c][2] ^= gauss_bs[j2][c][2] & swap_mask;
					gauss_bs[mi2][c][3] ^= gauss_bs[j2][c][3] & swap_mask;
				}
				gauss_rhs[mi2] ^= gauss_rhs[j2] & (uint8_t)swap_mask;
			}

			uint8_t piv = gf16_bs32_get(gauss_bs[mi2][col_c], col_b);
			flag_redo |= (piv == 0);
			uint8_t t_GF16 = gf16_inv_ct(piv);

			for (int c = col_c; c < GAUSS_CHUNKS; c++) {
				gf16_bs32_smul(gauss_bs[mi2][c], t_GF16, gauss_bs[mi2][c]);
			}
			gauss_rhs[mi2] = gf16_mul_ct(gauss_rhs[mi2], t_GF16);

			for (int j2 = mi2 + 1; j2 < GAUSS_N; ++j2) {
				uint8_t factor = gf16_bs32_get(gauss_bs[j2][col_c], col_b);
				for (int c = col_c; c < GAUSS_CHUNKS; c++) {
					gf16_bs32_smac(gauss_bs[j2][c], factor, gauss_bs[mi2][c]);
				}
				gauss_rhs[j2] ^= gf16_mul_ct(gauss_rhs[mi2], factor);
			}
		}

		if (flag_redo) {
			SNOVA_SECURE_CLEAR(gauss_bs);
			SNOVA_SECURE_CLEAR(gauss_rhs);
#if USE_5W
			SNOVA_SECURE_CLEAR(whipped_sig_5w);
#else
#if USE_GW
			SNOVA_SECURE_CLEAR(sig_grp);
			SNOVA_SECURE_CLEAR(sig_rem);
#else
			SNOVA_SECURE_CLEAR(whipped_sig_bs);
#endif
#endif
			continue;
		}

		/* Back-substitution in place: gauss_rhs[k] holds the solution for k > i */
		for (int i = GAUSS_N - 1; i >= 0; --i) {
			uint8_t acc = gauss_rhs[i];
			for (int k = i + 1; k < GAUSS_N; ++k) {
				uint8_t coeff = gf16_bs32_get(gauss_bs[i][k >> 5], k & 31);
				acc ^= gf16_mul_ct(coeff, gauss_rhs[k]);
			}
			gauss_rhs[i] = acc;
		}
		const uint8_t *solution = gauss_rhs;

		for (int i = 0; i < GAUSS_N; i++) {
			gf_packed_xor(sig_packed, SNOVA_v * SNOVA_lr + i, solution[i]);
		}

		/* Reconstruct vinegar signature using T12_bs */
		{
			uint32_t oil_row_bs[SNOVA_o][SNOVA_l][4];
			for (int mi = 0; mi < SNOVA_o; mi++) {
				for (int k1 = 0; k1 < SNOVA_l; k1++) {
					pack_n_nibbles(oil_row_bs[mi][k1], &solution[mi * SNOVA_lr + k1 * SNOVA_r], SNOVA_r);
				}
			}
			for (int index = 0; index < SNOVA_v; ++index) {
				for (int i1 = 0; i1 < SNOVA_l; i1++) {
					uint32_t row[4] = {0, 0, 0, 0};
					for (int mi = 0; mi < SNOVA_o; ++mi) {
						uint8_t t_vec[SNOVA_l];
						for (int k1 = 0; k1 < SNOVA_l; k1++) {
							t_vec[k1] = gf16_bs32_get(T12_bs[index][i1], mi * SNOVA_l + k1);
						}
						gf16_bs32_smac_k(row, t_vec, oil_row_bs[mi], SNOVA_l);
					}
					for (int j1 = 0; j1 < SNOVA_r; j1++) {
						gf_packed_xor(sig_packed, index * SNOVA_lr + i1 * SNOVA_r + j1, gf16_bs32_get(row, j1));
					}
				}
			}
			SNOVA_SECURE_CLEAR(oil_row_bs);
		}

		SNOVA_SECURE_CLEAR(gauss_bs);
		SNOVA_SECURE_CLEAR(gauss_rhs);
#if USE_5W
		SNOVA_SECURE_CLEAR(whipped_sig_5w);
#else
#if USE_GW
		SNOVA_SECURE_CLEAR(sig_grp);
		SNOVA_SECURE_CLEAR(sig_rem);
#else
		SNOVA_SECURE_CLEAR(whipped_sig_bs);
#endif
#endif
		break;
	}

	SNOVA_SECURE_CLEAR(T12_bs);

	memcpy(sig, sig_packed, BYTES_GF(SNOVA_n * SNOVA_lr));
	memcpy(sig + BYTES_SIGNATURE - BYTES_SALT, salt, BYTES_SALT);
	return 0;
}

#if USE_GW
#define NGO (SNOVA_o / GW_G)
#define NRO (SNOVA_o % GW_G)
#define VIN_REM(nj) (&vin_rem[(nj) - NGV * GW_G])
#define OIL_REM(nj) (&oil_rem[(nj) - NGO * GW_G])
#define VIN_GET(ni, pc, k1, pb) \
	((void)(pc), (ni) < NGV * GW_G ? gw_get_elem(vin_grp[(ni) / GW_G], (ni) % GW_G, k1, pb) \
	                               : gf16_bs32_get(vin_rem[(ni) - NGV * GW_G][k1], pb))
#define OIL_GET(ni, pc, k1, pb) \
	((void)(pc), (ni) < NGO * GW_G ? gw_get_elem(oil_grp[(ni) / GW_G], (ni) % GW_G, k1, pb) \
	                               : gf16_bs32_get(oil_rem[(ni) - NGO * GW_G][k1], pb))
#else
#define VIN_REM(nj) whipped_sig_bs[nj]
#define OIL_REM(nj) whipped_sig_bs[(nj) + SNOVA_v]
#define VIN_GET(ni, pc, k1, pb) gf16_bs32_get(whipped_sig_bs[ni][pc][k1], pb)
#define OIL_GET(ni, pc, k1, pb) gf16_bs32_get(whipped_sig_bs[(ni) + SNOVA_v][pc][k1], pb)
#endif

int SNOVA_NAMESPACE(verify)(const expanded_PK *pkx, const uint8_t *sig, const uint8_t *digest, const size_t len_digest) {
	const uint8_t *pk = (const uint8_t *)pkx;
	const uint8_t *pk_seed = pk;
	uint8_t hash_in_GF[GAUSS_N] = {0};

	{
		const uint8_t *pp22 = pk + SEED_LENGTH_PUBLIC;
		int idx_p22 = 0;

#if USE_5W
		uint32_t whipped_sig_5w[SNOVA_n / 4][5][SNOVA_l][4];
		{
			uint8_t sig_gf[SNOVA_lr];
			uint32_t blks[4][SNOVA_l][2][4];
			for (int g = 0; g < SNOVA_n / 4; ++g) {
				for (int q = 0; q < 4; ++q) {
					int base = (g * 4 + q) * SNOVA_lr;
					for (int p = 0; p < SNOVA_lr; p++) {
						int k = base + p;
						sig_gf[p] = (k & 1) ? (sig[k >> 1] >> 4) : (sig[k >> 1] & 0x0Fu);
					}
					whip_block_bs(blks[q], sig_gf);
				}
				for (int i1 = 0; i1 < SNOVA_l; i1++) {
					uint32_t src4[4][2][4];
					uint32_t dst5[5][4];
					for (int q = 0; q < 4; q++) {
						memcpy(src4[q], blks[q][i1], sizeof(src4[q]));
					}
					pack4_lr_to_5w(dst5, src4);
					for (int w = 0; w < 5; w++) {
						memcpy(whipped_sig_5w[g][w][i1], dst5[w], sizeof(dst5[w]));
					}
				}
			}
		}
#elif USE_GW
		/* Vinegar and oil signature blocks, each in groups of GW_G and remaining single blocks */
		uint32_t vin_grp[NGV ? NGV : 1][GW_W][SNOVA_l][4];
		uint32_t vin_rem[NRV ? NRV : 1][SNOVA_l][4];
		uint32_t oil_grp[NGO ? NGO : 1][GW_W][SNOVA_l][4];
		uint32_t oil_rem[NRO ? NRO : 1][SNOVA_l][4];
		memset(vin_grp, 0, sizeof(vin_grp));
		memset(oil_grp, 0, sizeof(oil_grp));
		{
			uint8_t sig_gf[SNOVA_lr];
			uint32_t blk_bs[SNOVA_l][LR_CHUNKS][4];
			for (int idx = 0; idx < SNOVA_n; ++idx) {
				int base = idx * SNOVA_lr;
				for (int p = 0; p < SNOVA_lr; p++) {
					int k = base + p;
					sig_gf[p] = (k & 1) ? (sig[k >> 1] >> 4) : (sig[k >> 1] & 0x0Fu);
				}
				whip_block_bs(blk_bs, sig_gf);
				int vin = idx < SNOVA_v;
				int b = vin ? idx : idx - SNOVA_v;
				int ng = vin ? NGV : NGO;
				uint32_t (*grp)[GW_W][SNOVA_l][4] = vin ? vin_grp : oil_grp;
				uint32_t (*rem)[SNOVA_l][4] = vin ? vin_rem : oil_rem;
				if (b < ng * GW_G) {
					gw_put(grp[b / GW_G], b % GW_G, blk_bs);
				} else {
					for (int i1 = 0; i1 < SNOVA_l; i1++) {
						memcpy(rem[b - ng * GW_G][i1], blk_bs[i1][0], sizeof(blk_bs[i1][0]));
					}
				}
			}
		}
#else
		uint32_t whipped_sig_bs[SNOVA_n][LR_CHUNKS][SNOVA_l][4];
		{
			uint8_t sig_gf[SNOVA_lr];
			uint32_t blk_bs[SNOVA_l][LR_CHUNKS][4];
			for (int idx = 0; idx < SNOVA_n; ++idx) {
				int base = idx * SNOVA_lr;
				for (int p = 0; p < SNOVA_lr; p++) {
					int k = base + p;
					sig_gf[p] = (k & 1) ? (sig[k >> 1] >> 4) : (sig[k >> 1] & 0x0Fu);
				}
				whip_block_bs(blk_bs, sig_gf);
				for (int c = 0; c < LR_CHUNKS; c++) {
					for (int i1 = 0; i1 < SNOVA_l; i1++) {
						memcpy(whipped_sig_bs[idx][c][i1], blk_bs[i1][c], sizeof(blk_bs[i1][c]));
					}
				}
			}
		}
#endif

		snova_pk_expander_t instance;
		snova_pk_expander_init(&instance, pk_seed, SEED_LENGTH_PUBLIC);

		snova_pk_expander_t p12_instance;
		snova_pk_expander_init(&p12_instance, pk_seed, SEED_LENGTH_PUBLIC);
		snova_pk_expander_goto(&p12_instance, SNOVA_m1 * SNOVA_v * SNOVA_v * SNOVA_l2);

		snova_pk_expander_t p21_instance;
		snova_pk_expander_init(&p21_instance, pk_seed, SEED_LENGTH_PUBLIC);
		snova_pk_expander_goto(&p21_instance, SNOVA_m1 * SNOVA_v * SNOVA_n * SNOVA_l2);

		uint32_t sum_t1_bs[SNOVA_lr][LR_CHUNKS][4];
#if USE_5W
		uint32_t sum_t1_5w[10][5][4];
		uint32_t sum_t0_5w[SNOVA_l][5][4];
		uint32_t sum_t0_rep[5][SNOVA_l][4];
#else
		uint32_t sum_t0_bs[LR_CHUNKS][SNOVA_l][4];
#endif

		for (int mi_prime = 0; mi_prime < SNOVA_m1; ++mi_prime) {
#if USE_5W
			memset(sum_t1_5w, 0, sizeof(sum_t1_5w));

			/* P22 (o / 4 groups of 4) */
			for (int ni = 0; ni < SNOVA_o; ++ni) {
				memset(sum_t0_5w, 0, sizeof(sum_t0_5w));
				uint8_t P22b[4][SNOVA_l2];
				for (int q = 0; q < 4; ++q) {
					for (int i1 = 0; i1 < SNOVA_l2; i1++) {
						P22b[q][i1] = (idx_p22 & 1) ? (pp22[idx_p22 / 2] >> 4) : (pp22[idx_p22 / 2] & 0xf);
						idx_p22++;
					}
				}
				for (int i1 = 0; i1 < SNOVA_l; i1++) {
					bs_5w_smac4_k(sum_t0_5w[i1], &P22b[0][i1 * SNOVA_l], &P22b[1][i1 * SNOVA_l],
					              &P22b[2][i1 * SNOVA_l], &P22b[3][i1 * SNOVA_l], whipped_sig_5w[SNOVA_v / 4]);
					uint32_t folded[2][4], rep5[5][4];
					fold_5w_to_lr(folded, sum_t0_5w[i1]);
					rep4_lr_to_5w(rep5, folded);
					for (int w = 0; w < 5; w++) {
						memcpy(sum_t0_rep[w][i1], rep5[w], sizeof(rep5[w]));
					}
				}
				accum_t1_5w(sum_t1_5w, sum_t0_rep, whipped_sig_5w[SNOVA_v / 4], ni);
			}

			/* P11 (v / 4 groups of 4) */
			for (int ni = 0; ni < SNOVA_v; ++ni) {
				memset(sum_t0_5w, 0, sizeof(sum_t0_5w));
				for (int ng = 0; ng < SNOVA_v / 4; ++ng) {
					uint8_t P11b[4][SNOVA_l2];
					for (int q = 0; q < 4; ++q) {
						snova_pk_expander_squeeze(P11b[q], SNOVA_l2, &instance);
					}
					for (int i1 = 0; i1 < SNOVA_l; i1++) {
						bs_5w_smac4_k(sum_t0_5w[i1], &P11b[0][i1 * SNOVA_l], &P11b[1][i1 * SNOVA_l],
						              &P11b[2][i1 * SNOVA_l], &P11b[3][i1 * SNOVA_l], whipped_sig_5w[ng]);
					}
				}
				for (int i1 = 0; i1 < SNOVA_l; i1++) {
					uint32_t folded[2][4], rep5[5][4];
					fold_5w_to_lr(folded, sum_t0_5w[i1]);
					rep4_lr_to_5w(rep5, folded);
					for (int w = 0; w < 5; w++) {
						memcpy(sum_t0_rep[w][i1], rep5[w], sizeof(rep5[w]));
					}
				}
				accum_t1_5w(sum_t1_5w, sum_t0_rep, whipped_sig_5w[ni >> 2], ni & 3);
			}

			/* P12 (o / 4 groups of 4) */
			for (int ni = 0; ni < SNOVA_v; ++ni) {
				memset(sum_t0_5w, 0, sizeof(sum_t0_5w));
				uint8_t P12b[4][SNOVA_l2];
				for (int q = 0; q < 4; ++q) {
					snova_pk_expander_squeeze(P12b[q], SNOVA_l2, &p12_instance);
				}
				for (int i1 = 0; i1 < SNOVA_l; i1++) {
					bs_5w_smac4_k(sum_t0_5w[i1], &P12b[0][i1 * SNOVA_l], &P12b[1][i1 * SNOVA_l],
					              &P12b[2][i1 * SNOVA_l], &P12b[3][i1 * SNOVA_l], whipped_sig_5w[SNOVA_v / 4]);
					uint32_t folded[2][4], rep5[5][4];
					fold_5w_to_lr(folded, sum_t0_5w[i1]);
					rep4_lr_to_5w(rep5, folded);
					for (int w = 0; w < 5; w++) {
						memcpy(sum_t0_rep[w][i1], rep5[w], sizeof(rep5[w]));
					}
				}
				accum_t1_5w(sum_t1_5w, sum_t0_rep, whipped_sig_5w[ni >> 2], ni & 3);
			}

			/* P21 (v / 4 groups of 4) */
			for (int ni = 0; ni < SNOVA_o; ++ni) {
				memset(sum_t0_5w, 0, sizeof(sum_t0_5w));
				for (int ng = 0; ng < SNOVA_v / 4; ++ng) {
					uint8_t P21b[4][SNOVA_l2];
					for (int q = 0; q < 4; ++q) {
						snova_pk_expander_squeeze(P21b[q], SNOVA_l2, &p21_instance);
					}
					for (int i1 = 0; i1 < SNOVA_l; i1++) {
						bs_5w_smac4_k(sum_t0_5w[i1], &P21b[0][i1 * SNOVA_l], &P21b[1][i1 * SNOVA_l],
						              &P21b[2][i1 * SNOVA_l], &P21b[3][i1 * SNOVA_l], whipped_sig_5w[ng]);
					}
				}
				for (int i1 = 0; i1 < SNOVA_l; i1++) {
					uint32_t folded[2][4], rep5[5][4];
					fold_5w_to_lr(folded, sum_t0_5w[i1]);
					rep4_lr_to_5w(rep5, folded);
					for (int w = 0; w < 5; w++) {
						memcpy(sum_t0_rep[w][i1], rep5[w], sizeof(rep5[w]));
					}
				}
				accum_t1_5w(sum_t1_5w, sum_t0_rep, whipped_sig_5w[SNOVA_v / 4], ni);
			}

			for (int g = 0; g < 10; g++) {
				unpack_5w_to_4lr(&sum_t1_bs[g * 4], sum_t1_5w[g]);
			}
#else
			memset(sum_t1_bs, 0, sizeof(sum_t1_bs));

			/* P22 */
			for (int ni = 0; ni < SNOVA_o; ++ni) {
				memset(sum_t0_bs, 0, sizeof(sum_t0_bs));
#if USE_GW
				{
					uint32_t acc_g[SNOVA_l][GW_W][4];
					memset(acc_g, 0, sizeof(acc_g));
					for (int g = 0; g < NGO; ++g) {
						uint8_t Pb[GW_G][SNOVA_l2];
						for (int q = 0; q < GW_G; q++) {
							for (int i1 = 0; i1 < SNOVA_l2; i1++) {
								Pb[q][i1] = (idx_p22 & 1) ? (pp22[idx_p22 / 2] >> 4) : (pp22[idx_p22 / 2] & 0xf);
								idx_p22++;
							}
						}
						for (int i1 = 0; i1 < SNOVA_l; i1++) {
							const uint8_t *s_q[GW_G];
							for (int q = 0; q < GW_G; q++) {
								s_q[q] = &Pb[q][i1 * SNOVA_l];
							}
							gw_smac_group(acc_g[i1], s_q, oil_grp[g]);
						}
					}
					for (int i1 = 0; i1 < SNOVA_l; i1++) {
						gw_fold_xor(sum_t0_bs[0][i1], acc_g[i1]);
					}
				}
				for (int nj = NGO * GW_G; nj < SNOVA_o; ++nj) {
#else
				for (int nj = 0; nj < SNOVA_o; ++nj) {
#endif
					uint8_t P22b[SNOVA_l2];
					for (int i1 = 0; i1 < SNOVA_l2; i1++) {
						P22b[i1] = (idx_p22 & 1) ? (pp22[idx_p22 / 2] >> 4) : (pp22[idx_p22 / 2] & 0xf);
						idx_p22++;
					}
					for (int c = 0; c < LR_CHUNKS; c++) {
						for (int i1 = 0; i1 < SNOVA_l; i1++) {
							gf16_bs32_smac_k(sum_t0_bs[c][i1], &P22b[i1 * SNOVA_l], OIL_REM(nj)[c], SNOVA_l);
						}
					}
				}
				for (int pos = 0; pos < SNOVA_lr; pos++) {
					uint8_t s_vec[SNOVA_l];
					int pc = pos >> 5, pb = pos & 31;
					for (int k1 = 0; k1 < SNOVA_l; k1++) {
						s_vec[k1] = OIL_GET(ni, pc, k1, pb);
					}
					bs_lr_smac_k(sum_t1_bs[pos], s_vec, sum_t0_bs);
				}
			}

			/* P11 */
			for (int ni = 0; ni < SNOVA_v; ++ni) {
				memset(sum_t0_bs, 0, sizeof(sum_t0_bs));
#if USE_GW
				{
					uint32_t acc_g[SNOVA_l][GW_W][4];
					memset(acc_g, 0, sizeof(acc_g));
					for (int g = 0; g < NGV; ++g) {
						uint8_t Pb[GW_G][SNOVA_l2];
						for (int q = 0; q < GW_G; q++) {
							snova_pk_expander_squeeze(Pb[q], SNOVA_l2, &instance);
						}
						for (int i1 = 0; i1 < SNOVA_l; i1++) {
							const uint8_t *s_q[GW_G];
							for (int q = 0; q < GW_G; q++) {
								s_q[q] = &Pb[q][i1 * SNOVA_l];
							}
							gw_smac_group(acc_g[i1], s_q, vin_grp[g]);
						}
					}
					for (int i1 = 0; i1 < SNOVA_l; i1++) {
						gw_fold_xor(sum_t0_bs[0][i1], acc_g[i1]);
					}
				}
				for (int nj = NGV * GW_G; nj < SNOVA_v; ++nj) {
#else
				for (int nj = 0; nj < SNOVA_v; ++nj) {
#endif
					uint8_t P11b[SNOVA_l2];
					snova_pk_expander_squeeze(P11b, SNOVA_l2, &instance);
					for (int c = 0; c < LR_CHUNKS; c++) {
						for (int i1 = 0; i1 < SNOVA_l; i1++) {
							gf16_bs32_smac_k(sum_t0_bs[c][i1], &P11b[i1 * SNOVA_l], VIN_REM(nj)[c], SNOVA_l);
						}
					}
				}
				for (int pos = 0; pos < SNOVA_lr; pos++) {
					uint8_t s_vec[SNOVA_l];
					int pc = pos >> 5, pb = pos & 31;
					for (int k1 = 0; k1 < SNOVA_l; k1++) {
						s_vec[k1] = VIN_GET(ni, pc, k1, pb);
					}
					bs_lr_smac_k(sum_t1_bs[pos], s_vec, sum_t0_bs);
				}
			}

			/* P12 */
			for (int ni = 0; ni < SNOVA_v; ++ni) {
				memset(sum_t0_bs, 0, sizeof(sum_t0_bs));
#if USE_GW
				{
					uint32_t acc_g[SNOVA_l][GW_W][4];
					memset(acc_g, 0, sizeof(acc_g));
					for (int g = 0; g < NGO; ++g) {
						uint8_t Pb[GW_G][SNOVA_l2];
						for (int q = 0; q < GW_G; q++) {
							snova_pk_expander_squeeze(Pb[q], SNOVA_l2, &p12_instance);
						}
						for (int i1 = 0; i1 < SNOVA_l; i1++) {
							const uint8_t *s_q[GW_G];
							for (int q = 0; q < GW_G; q++) {
								s_q[q] = &Pb[q][i1 * SNOVA_l];
							}
							gw_smac_group(acc_g[i1], s_q, oil_grp[g]);
						}
					}
					for (int i1 = 0; i1 < SNOVA_l; i1++) {
						gw_fold_xor(sum_t0_bs[0][i1], acc_g[i1]);
					}
				}
				for (int nj = NGO * GW_G; nj < SNOVA_o; ++nj) {
#else
				for (int nj = 0; nj < SNOVA_o; ++nj) {
#endif
					uint8_t P12b[SNOVA_l2];
					snova_pk_expander_squeeze(P12b, SNOVA_l2, &p12_instance);
					for (int c = 0; c < LR_CHUNKS; c++) {
						for (int i1 = 0; i1 < SNOVA_l; i1++) {
							gf16_bs32_smac_k(sum_t0_bs[c][i1], &P12b[i1 * SNOVA_l], OIL_REM(nj)[c], SNOVA_l);
						}
					}
				}
				for (int pos = 0; pos < SNOVA_lr; pos++) {
					uint8_t s_vec[SNOVA_l];
					int pc = pos >> 5, pb = pos & 31;
					for (int k1 = 0; k1 < SNOVA_l; k1++) {
						s_vec[k1] = VIN_GET(ni, pc, k1, pb);
					}
					bs_lr_smac_k(sum_t1_bs[pos], s_vec, sum_t0_bs);
				}
			}

			/* P21 */
			for (int ni = 0; ni < SNOVA_o; ++ni) {
				memset(sum_t0_bs, 0, sizeof(sum_t0_bs));
#if USE_GW
				{
					uint32_t acc_g[SNOVA_l][GW_W][4];
					memset(acc_g, 0, sizeof(acc_g));
					for (int g = 0; g < NGV; ++g) {
						uint8_t Pb[GW_G][SNOVA_l2];
						for (int q = 0; q < GW_G; q++) {
							snova_pk_expander_squeeze(Pb[q], SNOVA_l2, &p21_instance);
						}
						for (int i1 = 0; i1 < SNOVA_l; i1++) {
							const uint8_t *s_q[GW_G];
							for (int q = 0; q < GW_G; q++) {
								s_q[q] = &Pb[q][i1 * SNOVA_l];
							}
							gw_smac_group(acc_g[i1], s_q, vin_grp[g]);
						}
					}
					for (int i1 = 0; i1 < SNOVA_l; i1++) {
						gw_fold_xor(sum_t0_bs[0][i1], acc_g[i1]);
					}
				}
				for (int nj = NGV * GW_G; nj < SNOVA_v; ++nj) {
#else
				for (int nj = 0; nj < SNOVA_v; ++nj) {
#endif
					uint8_t P21b[SNOVA_l2];
					snova_pk_expander_squeeze(P21b, SNOVA_l2, &p21_instance);
					for (int c = 0; c < LR_CHUNKS; c++) {
						for (int i1 = 0; i1 < SNOVA_l; i1++) {
							gf16_bs32_smac_k(sum_t0_bs[c][i1], &P21b[i1 * SNOVA_l], VIN_REM(nj)[c], SNOVA_l);
						}
					}
				}
				for (int pos = 0; pos < SNOVA_lr; pos++) {
					uint8_t s_vec[SNOVA_l];
					int pc = pos >> 5, pb = pos & 31;
					for (int k1 = 0; k1 < SNOVA_l; k1++) {
						s_vec[k1] = OIL_GET(ni, pc, k1, pb);
					}
					bs_lr_smac_k(sum_t1_bs[pos], s_vec, sum_t0_bs);
				}
			}
#endif

			/* Alpha evaluation */
			for (int alpha = 0; alpha < SNOVA_alpha; ++alpha) {
				int mi = (mi_prime + SNOVA_m1 * SNOVA_alpha - alpha) % SNOVA_m1;
				if (mi >= SNOVA_o) {
					continue;
				}
				int abq_idx = mi * SNOVA_alpha + alpha;

				uint8_t q1_loc[SNOVA_l], q2_loc[SNOVA_l];
				for (int k = 0; k < SNOVA_l; k++) {
					q1_loc[k] = abq_get(fixedq1_pk, abq_idx * SNOVA_l + k);
					q2_loc[k] = abq_get(fixedq2_pk, abq_idx * SNOVA_l + k);
				}

				uint32_t Bm_row_bs[SNOVA_r][4];
				for (int k1 = 0; k1 < SNOVA_r; k1++) {
					uint8_t brow[SNOVA_l];
					for (int j1 = 0; j1 < SNOVA_l; j1++) {
						brow[j1] = abq_get(fixedBm_pk, abq_idx * SNOVA_lr + k1 * SNOVA_l + j1);
					}
					pack_n_nibbles(Bm_row_bs[k1], brow, SNOVA_l);
				}

				eval_fvv_alpha_bs(&hash_in_GF[mi * SNOVA_lr], sum_t1_bs, q1_loc, q2_loc, Bm_row_bs, abq_idx);
			}
		}

		snova_pk_expander_free(&instance);
		snova_pk_expander_free(&p12_instance);
		snova_pk_expander_free(&p21_instance);
	}

	uint8_t signed_gf[GF16_HASH] = {0};
	const uint8_t *salt = sig + BYTES_SIGNATURE - BYTES_SALT;
	uint8_t signed_bytes[BYTES_HASH];
#if HASH_PK
	uint8_t pk_hash[BYTES_PK_HASH];
	shake256(pk_hash, BYTES_PK_HASH, pk, BYTES_PK);
	hash_combined(signed_bytes, digest, len_digest, pk_hash, salt);
#else
	hash_combined(signed_bytes, digest, len_digest, pk_seed, salt);
#endif
	convert_bytes_to_GF(signed_gf, signed_bytes, GF16_HASH);

	for (int i = 0; i < GF16_HASH; ++i) {
		if (hash_in_GF[i] != signed_gf[i]) {
			return -1;
		}
	}
	return 0;
}
