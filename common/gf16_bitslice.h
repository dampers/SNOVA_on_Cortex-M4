// SPDX-License-Identifier: MIT
/*
 * 32-bit bitsliced GF(16) arithmetic over F_2[x]/(x^4 + x + 1).
 *
 * A uint32_t[4] value stores 32 field elements across 4 bit-planes, with
 * lane t (0 <= t < 32) encoded as:
 *   ((x[0] >> t) & 1) | (((x[1] >> t) & 1) << 1)
 *   | (((x[2] >> t) & 1) << 2) | (((x[3] >> t) & 1) << 3).
 */

#ifndef GF16_BITSLICE_H
#define GF16_BITSLICE_H

#include <stdint.h>

#if defined(__arm__) && (defined(__ARM_ARCH_7EM__) || defined(__ARM_ARCH_7M__)) && defined(SNOVA_M4_ASM)
extern void gf16_bs32_smac_m4(uint32_t acc[4], uint32_t scalar, const uint32_t v[4]);
extern void gf16_bs32_smul_m4(uint32_t out[4], uint32_t scalar, const uint32_t v[4]);
extern void gf16_bs32_smac_k_m4(uint32_t acc[4], const uint8_t *scalars, const uint32_t (*vecs)[4], uint32_t count);
extern void gf16_bs32_smac2_8_k_m4(uint32_t acc[4], const uint8_t *s_lo, const uint8_t *s_hi,
                                   const uint32_t (*vecs)[4], uint32_t count);
extern void gf16_bs32_smac2_16_k_m4(uint32_t acc[4], const uint8_t *s_lo, const uint8_t *s_hi,
                                    const uint32_t (*vecs)[4], uint32_t count);
extern void gf16_bs32_smac2_24_k_m4(uint32_t acc[4], const uint8_t *s_lo, const uint8_t *s_hi,
                                    const uint32_t (*vecs)[4], uint32_t count);
extern void gf16_bs32_smacseg_16_32_k_m4(uint32_t acc[4], const uint16_t *scalars, const uint32_t (*vecs)[4], uint32_t count);
extern void gf16_bs32_smacseg_24_32_k_m4(uint32_t acc[4], const uint16_t *scalars, const uint32_t (*vecs)[4], uint32_t count);
extern void gf16_bs32_smacseg_8_32_k_m4(uint32_t acc[4], const uint16_t *scalars, const uint32_t (*vecs)[4], uint32_t count);
extern void gf16_bs32_smacseg_20_32_k_m4(uint32_t acc[4], const uint16_t *scalars, const uint32_t (*vecs)[4], uint32_t count);
extern void gf16_bs32_smacseg_8_28_k_m4(uint32_t acc[4], const uint16_t *scalars, const uint32_t (*vecs)[4], uint32_t count);
extern void gf16_bs32_smacseg_4_24_k_m4(uint32_t acc[4], const uint16_t *scalars, const uint32_t (*vecs)[4], uint32_t count);
extern void gf16_bs32_smacseg_12_32_k_m4(uint32_t acc[4], const uint16_t *scalars, const uint32_t (*vecs)[4], uint32_t count);

#endif

/* Extract single 4-bit GF(16) element at lane pos (0..31) in constant time */
static inline uint8_t gf16_bs32_get(const uint32_t x[4], int pos) {
	return (uint8_t)(((x[0] >> pos) & 1u)
	               | (((x[1] >> pos) & 1u) << 1)
	               | (((x[2] >> pos) & 1u) << 2)
	               | (((x[3] >> pos) & 1u) << 3));
}

/* XOR a single 4-bit GF(16) value into lane pos (0..31) */
static inline void gf16_bs32_xor_lane(uint32_t x[4], int pos, uint8_t val) {
	uint32_t m = 1u << pos;
	x[0] ^= (uint32_t)(val & 1u) ? m : 0u;
	x[1] ^= (uint32_t)((val >> 1) & 1u) ? m : 0u;
	x[2] ^= (uint32_t)((val >> 2) & 1u) ? m : 0u;
	x[3] ^= (uint32_t)((val >> 3) & 1u) ? m : 0u;
}

/* Pack 32 nibbles (uint8_t[32], each in 0..15) into 4 bit-planes */
static inline void gf16_bs32_pack(uint32_t out[4], const uint8_t in[32]) {
	uint32_t b0 = 0, b1 = 0, b2 = 0, b3 = 0;
	for (int i = 0; i < 32; i++) {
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

/* Unpack 4 bit-planes back into 32 nibbles (uint8_t[32]) */
static inline void gf16_bs32_unpack(uint8_t out[32], const uint32_t in[4]) {
	uint32_t b0 = in[0], b1 = in[1], b2 = in[2], b3 = in[3];
	for (int i = 0; i < 32; i++) {
		out[i] = (uint8_t)(((b0 >> i) & 1u)
		                 | (((b1 >> i) & 1u) << 1)
		                 | (((b2 >> i) & 1u) << 2)
		                 | (((b3 >> i) & 1u) << 3));
	}
}

/* Scalar (4-bit) * 32-element bitsliced vector multiply-accumulate: acc ^= scalar * v */
static inline void gf16_bs32_smac(uint32_t acc[4], uint8_t scalar, const uint32_t v[4]) {
#if defined(__arm__) && (defined(__ARM_ARCH_7EM__) || defined(__ARM_ARCH_7M__)) && defined(SNOVA_M4_ASM)
	gf16_bs32_smac_m4(acc, (uint32_t)scalar, v);
#else
	uint32_t s0 = -(uint32_t)((scalar >> 0) & 1u);
	uint32_t s1 = -(uint32_t)((scalar >> 1) & 1u);
	uint32_t s2 = -(uint32_t)((scalar >> 2) & 1u);
	uint32_t s3 = -(uint32_t)((scalar >> 3) & 1u);

	uint32_t v0 = v[0], v1 = v[1], v2 = v[2], v3 = v[3];

	uint32_t d0 = (s0 & v0);
	uint32_t d1 = (s0 & v1) ^ (s1 & v0);
	uint32_t d2 = (s0 & v2) ^ (s1 & v1) ^ (s2 & v0);
	uint32_t d3 = (s0 & v3) ^ (s1 & v2) ^ (s2 & v1) ^ (s3 & v0);
	uint32_t d4 = (s1 & v3) ^ (s2 & v2) ^ (s3 & v1);
	uint32_t d5 = (s2 & v3) ^ (s3 & v2);
	uint32_t d6 = (s3 & v3);

	acc[0] ^= d0 ^ d4;
	acc[1] ^= d1 ^ d4 ^ d5;
	acc[2] ^= d2 ^ d5 ^ d6;
	acc[3] ^= d3 ^ d6;
#endif
}

/* Scalar (4-bit) * 32-element bitsliced vector overwrite: out = scalar * v */
static inline void gf16_bs32_smul(uint32_t out[4], uint8_t scalar, const uint32_t v[4]) {
#if defined(__arm__) && (defined(__ARM_ARCH_7EM__) || defined(__ARM_ARCH_7M__)) && defined(SNOVA_M4_ASM)
	gf16_bs32_smul_m4(out, (uint32_t)scalar, v);
#else
	uint32_t s0 = -(uint32_t)((scalar >> 0) & 1u);
	uint32_t s1 = -(uint32_t)((scalar >> 1) & 1u);
	uint32_t s2 = -(uint32_t)((scalar >> 2) & 1u);
	uint32_t s3 = -(uint32_t)((scalar >> 3) & 1u);

	uint32_t v0 = v[0], v1 = v[1], v2 = v[2], v3 = v[3];

	uint32_t d0 = (s0 & v0);
	uint32_t d1 = (s0 & v1) ^ (s1 & v0);
	uint32_t d2 = (s0 & v2) ^ (s1 & v1) ^ (s2 & v0);
	uint32_t d3 = (s0 & v3) ^ (s1 & v2) ^ (s2 & v1) ^ (s3 & v0);
	uint32_t d4 = (s1 & v3) ^ (s2 & v2) ^ (s3 & v1);
	uint32_t d5 = (s2 & v3) ^ (s3 & v2);
	uint32_t d6 = (s3 & v3);

	out[0] = d0 ^ d4;
	out[1] = d1 ^ d4 ^ d5;
	out[2] = d2 ^ d5 ^ d6;
	out[3] = d3 ^ d6;
#endif
}

/* k-loop multiply-accumulate with in-register accumulation: acc ^= sum_{i=0..count-1} scalars[i] * vecs[i] */
/* Define SNOVA_NO_BATCH to make one single-MAC kernel call per term instead (no in-register accumulation). */
static inline void gf16_bs32_smac_k(uint32_t acc[4], const uint8_t *scalars,
                                    const uint32_t (*vecs)[4], uint32_t count) {
#if defined(__arm__) && (defined(__ARM_ARCH_7EM__) || defined(__ARM_ARCH_7M__)) && defined(SNOVA_M4_ASM) && !defined(SNOVA_NO_BATCH)
	gf16_bs32_smac_k_m4(acc, scalars, vecs, count);
#else
	for (uint32_t i = 0; i < count; i++) {
		gf16_bs32_smac(acc, scalars[i], vecs[i]);
	}
#endif
}

/* 32-way vector-vector multiply-accumulate (9-AND Karatsuba): dst ^= a * b */
static inline void gf16_bs32_vmac(uint32_t dst[4], const uint32_t a[4], const uint32_t b[4]) {
	uint32_t a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3];
	uint32_t b0 = b[0], b1 = b[1], b2 = b[2], b3 = b[3];

	uint32_t a01 = a0 ^ a1, a23 = a2 ^ a3;
	uint32_t b01 = b0 ^ b1, b23 = b2 ^ b3;

	uint32_t m0 = a0 & b0;
	uint32_t m1 = a1 & b1;
	uint32_t m2 = a2 & b2;
	uint32_t m3 = a3 & b3;

	uint32_t p1 = (a01 & b01) ^ m0 ^ m1;
	uint32_t p5 = (a23 & b23) ^ m2 ^ m3;

	uint32_t t0 = (a0 ^ a2) & (b0 ^ b2);
	uint32_t t1 = (a1 ^ a3) & (b1 ^ b3);
	uint32_t t2 = (a01 ^ a23) & (b01 ^ b23);

	uint32_t p2 = t0 ^ m0 ^ m2 ^ m1;
	uint32_t p4 = t1 ^ m1 ^ m3 ^ m2;
	uint32_t p3 = t2 ^ t0 ^ t1 ^ p1 ^ p5;

	dst[0] ^= m0 ^ p4;
	dst[1] ^= p1 ^ p4 ^ p5;
	dst[2] ^= p2 ^ p5 ^ m3;
	dst[3] ^= p3 ^ m3;
}

/* Two-scalar split-mask k-loop MAC: low `width` lanes use s_lo, high lanes use s_hi */
static inline void gf16_bs32_smac2_k(uint32_t acc[4], const uint8_t *s_lo, const uint8_t *s_hi,
                                     const uint32_t (*vecs)[4], uint32_t mask_lo, uint32_t count) {
#if defined(__arm__) && (defined(__ARM_ARCH_7EM__) || defined(__ARM_ARCH_7M__)) && defined(SNOVA_M4_ASM)
	if (mask_lo == 0x000000FFu) {
		gf16_bs32_smac2_8_k_m4(acc, s_lo, s_hi, vecs, count);
		return;
	}
	if (mask_lo == 0x0000FFFFu) {
		gf16_bs32_smac2_16_k_m4(acc, s_lo, s_hi, vecs, count);
		return;
	}
	if (mask_lo == 0x00FFFFFFu) {
		gf16_bs32_smac2_24_k_m4(acc, s_lo, s_hi, vecs, count);
		return;
	}
#endif
	for (uint32_t i = 0; i < count; i++) {
		uint32_t m[4];
		uint32_t lo = s_lo[i], hi = s_hi[i];
		for (int p = 0; p < 4; p++) {
			uint32_t mlo = -(uint32_t)((lo >> p) & 1u);
			uint32_t mhi = -(uint32_t)((hi >> p) & 1u);
			m[p] = (mlo & mask_lo) | (mhi & ~mask_lo);
		}
		gf16_bs32_vmac(acc, m, vecs[i]);
	}
}

/* Segmented k-loop MAC: scalars[i] = s0 | (s1 << 4) | (s2 << 8).
 * Lanes [0,a) use s0, [a,b) use s1, [b,32) use s2 (b = 32: no s2). a and b are public. */
static inline void gf16_bs32_smacseg_k(uint32_t acc[4], const uint16_t *scalars, const uint32_t (*vecs)[4],
                                       uint32_t count, int a, int b) {
#if defined(__arm__) && (defined(__ARM_ARCH_7EM__) || defined(__ARM_ARCH_7M__)) && defined(SNOVA_M4_ASM)
	switch ((a << 6) | b) {
	case (16 << 6) | 32:
		gf16_bs32_smacseg_16_32_k_m4(acc, scalars, vecs, count);
		return;
	case (24 << 6) | 32:
		gf16_bs32_smacseg_24_32_k_m4(acc, scalars, vecs, count);
		return;
	case (8 << 6) | 32:
		gf16_bs32_smacseg_8_32_k_m4(acc, scalars, vecs, count);
		return;
	case (20 << 6) | 32:
		gf16_bs32_smacseg_20_32_k_m4(acc, scalars, vecs, count);
		return;
	case (8 << 6) | 28:
		gf16_bs32_smacseg_8_28_k_m4(acc, scalars, vecs, count);
		return;
	case (4 << 6) | 24:
		gf16_bs32_smacseg_4_24_k_m4(acc, scalars, vecs, count);
		return;
	case (12 << 6) | 32:
		gf16_bs32_smacseg_12_32_k_m4(acc, scalars, vecs, count);
		return;
	default:
		break;
	}
#endif
	uint32_t m0 = (a >= 32) ? 0xFFFFFFFFu : ((1u << a) - 1u);
	uint32_t mb = (b >= 32) ? 0xFFFFFFFFu : ((1u << b) - 1u);
	uint32_t m1 = mb & ~m0, m2 = ~mb;
	for (uint32_t i = 0; i < count; i++) {
		uint32_t m[4];
		uint32_t s = scalars[i];
		for (int p = 0; p < 4; p++) {
			m[p] = (-(uint32_t)((s >> p) & 1u) & m0) | (-(uint32_t)((s >> (4 + p)) & 1u) & m1) |
			       (-(uint32_t)((s >> (8 + p)) & 1u) & m2);
		}
		gf16_bs32_vmac(acc, m, vecs[i]);
	}
}

/* Broadcast 4 GF(16) scalars (g0..g3) into 4 bytes of 8 lanes each:
 * lanes 0..7 = g0, 8..15 = g1, 16..23 = g2, 24..31 = g3 */
static inline void gf16_bs32_bcast4x8(uint32_t out[4], uint8_t g0, uint8_t g1, uint8_t g2, uint8_t g3) {
	for (int p = 0; p < 4; p++) {
		uint32_t w = 0;
		w |= ((uint32_t)(-(int32_t)((g0 >> p) & 1u)) & 0x000000FFu);
		w |= ((uint32_t)(-(int32_t)((g1 >> p) & 1u)) & 0x0000FF00u);
		w |= ((uint32_t)(-(int32_t)((g2 >> p) & 1u)) & 0x00FF0000u);
		w |= ((uint32_t)(-(int32_t)((g3 >> p) & 1u)) & 0xFF000000u);
		out[p] = w;
	}
}

/* Scalar GF(16) multiply using bitwise operations (no MUL/LUT). */
static inline uint8_t gf16_mul_ct(uint8_t a, uint8_t b) {
	uint32_t a0 = (a >> 0) & 1u, a1 = (a >> 1) & 1u, a2 = (a >> 2) & 1u, a3 = (a >> 3) & 1u;
	uint32_t b0 = (b >> 0) & 1u, b1 = (b >> 1) & 1u, b2 = (b >> 2) & 1u, b3 = (b >> 3) & 1u;

	uint32_t d0 = a0 & b0;
	uint32_t d1 = (a0 & b1) ^ (a1 & b0);
	uint32_t d2 = (a0 & b2) ^ (a1 & b1) ^ (a2 & b0);
	uint32_t d3 = (a0 & b3) ^ (a1 & b2) ^ (a2 & b1) ^ (a3 & b0);
	uint32_t d4 = (a1 & b3) ^ (a2 & b2) ^ (a3 & b1);
	uint32_t d5 = (a2 & b3) ^ (a3 & b2);
	uint32_t d6 = a3 & b3;

	uint32_t c0 = d0 ^ d4;
	uint32_t c1 = d1 ^ d4 ^ d5;
	uint32_t c2 = d2 ^ d5 ^ d6;
	uint32_t c3 = d3 ^ d6;
	return (uint8_t)(c0 | (c1 << 1) | (c2 << 2) | (c3 << 3));
}

/* Constant-time GF(16) inverse via Fermat's Little Theorem: a^14 = a^2 * a^4 * a^8 (0 -> 0) */
static inline uint8_t gf16_inv_ct(uint8_t a) {
	uint8_t a2 = gf16_mul_ct(a, a);
	uint8_t a4 = gf16_mul_ct(a2, a2);
	uint8_t a8 = gf16_mul_ct(a4, a4);
	return gf16_mul_ct(gf16_mul_ct(a2, a4), a8);
}

#endif /* GF16_BITSLICE_H */
