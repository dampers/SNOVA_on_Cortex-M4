// SPDX-License-Identifier: MIT
/*
 * Symmetric primitives for SNOVA v3.1.
 * Under -DPQM4, uses pqm4's fips202 and aes-publicinputs backends.
 * Otherwise falls back to local keccak_opt64.h and aes.c for host testing.
 */

#include "symmetric.h"

#include <string.h>
#include "snova.h"

#if defined(__clang__)
__attribute__((optnone))
#elif defined(__GNUC__) && __GNUC__ > 4
__attribute__((optimize("O0")))
#endif
void snova_secure_clear(void *ptr, size_t len) {
	volatile uint8_t *p = (volatile uint8_t *)ptr;
	while (len--) {
		*p++ = 0;
	}
}

#ifdef PQM4
#include "fips202.h"
#ifdef PROFILE_HASHING
#include "hal.h"
extern unsigned long long hash_cycles;
#endif

extern void KeccakF1600_StatePermute(void *state);

_Static_assert(sizeof(shake256incctx) <= sizeof(shake_t), "shake_t too small for shake256incctx");

void shake128_init(shake_t *instance) {
	shake128_inc_init((shake128incctx *)instance);
	instance->state[27] = 168;
}

void shake256_init(shake_t *instance) {
	shake256_inc_init((shake256incctx *)instance);
	instance->state[27] = 136;
}

void shake_absorb(shake_t *instance, const uint8_t *in, size_t inlen) {
	if (instance->state[27] == 168) {
		shake128_inc_absorb((shake128incctx *)instance, in, inlen);
	} else {
		shake256_inc_absorb((shake256incctx *)instance, in, inlen);
	}
}

void shake_finalize(shake_t *instance) {
	if (instance->state[27] == 168) {
		shake128_inc_finalize((shake128incctx *)instance);
	} else {
		shake256_inc_finalize((shake256incctx *)instance);
	}
}

void shake_squeeze(uint8_t *out, size_t outlen, shake_t *instance) {
	if (instance->state[27] == 168) {
		shake128_inc_squeeze(out, outlen, (shake128incctx *)instance);
	} else {
		shake256_inc_squeeze(out, outlen, (shake256incctx *)instance);
	}
}

#else
#include "keccak_opt64.h"

void shake128_init(shake_t *instance) {
	memset(instance, 0, sizeof(shake_t));
	instance->state[26] = 168;
}

void shake256_init(shake_t *instance) {
	memset(instance, 0, sizeof(shake_t));
	instance->state[26] = 136;
}

void shake_absorb(shake_t *instance, const uint8_t *in, size_t inlen) {
	keccak_inc_absorb(instance->state, instance->state[26], in, inlen);
}

void shake_finalize(shake_t *instance) {
	keccak_inc_finalize(instance->state, instance->state[26], 0x1F);
}

void shake_squeeze(uint8_t *out, size_t outlen, shake_t *instance) {
	keccak_inc_squeeze(out, outlen, instance->state, instance->state[26]);
}

void shake256(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen) {
	shake_t instance;
	shake256_init(&instance);
	shake_absorb(&instance, in, inlen);
	shake_finalize(&instance);
	shake_squeeze(out, outlen, &instance);
}
#endif

/* Public-key expander (AES-128-CTR or counter-mode SHAKE128) */
#if defined(AESCTR)

#define NUM_BYTES (2 * 16)

#ifdef PQM4
#include "aes-publicinputs.h"

typedef struct {
	aes128ctx_publicinputs aes_ctx;
	uint8_t states[2 * NUM_BYTES];
	uint32_t block_i;
	uint32_t index;
	uint32_t last_idx;
	int32_t bytes_left;
} snova_aes_impl_t;

_Static_assert(sizeof(snova_aes_impl_t) <= sizeof(snova_pk_expander_t), "snova_aes_impl_t size error");

void snova_pk_expand(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen) {
	(void)inlen;
	aes128ctx_publicinputs ctx;
	uint8_t iv[12] = {0};
	aes128_ctr_keyexp_publicinputs(&ctx, in);
	aes128_ctr_publicinputs(out, outlen, iv, &ctx);
	aes128_ctx_release_publicinputs(&ctx);
}

void snova_pk_expander_init(snova_pk_expander_t *arg, const uint8_t *seed, size_t input_bytes) {
	snova_aes_impl_t *instance = (snova_aes_impl_t *)arg;
	(void)input_bytes;
	memset(instance, 0, sizeof(snova_aes_impl_t));
	aes128_ecb_keyexp_publicinputs(&instance->aes_ctx, seed);
}

static void snova_aes_expander_block(snova_aes_impl_t *instance) {
	uint8_t in[NUM_BYTES] = {0};
	uint8_t out[NUM_BYTES];

	for (int i = 0; i < NUM_BYTES / 16; i++) {
		for (int j = 0; j < 4; j++) {
			in[i * 16 + 15 - j] = (uint8_t)((instance->block_i >> (8 * j)) & 0xff);
		}
		instance->block_i++;
	}

	aes128_ecb_publicinputs(out, in, NUM_BYTES / 16, &instance->aes_ctx);

	for (int32_t idx = NUM_BYTES - 1; idx >= 0; idx--) {
		instance->states[2 * idx + 1] = (out[idx] >> 4) & 0xf;
		instance->states[2 * idx] = out[idx] & 0xf;
	}
}

void snova_pk_expander_free(snova_pk_expander_t *arg) {
	snova_aes_impl_t *instance = (snova_aes_impl_t *)arg;
	aes128_ctx_release_publicinputs(&instance->aes_ctx);
}

#else /* Host AESCTR */

void AES128_ECB(const unsigned char *key, const uint8_t *input, unsigned char *output, size_t num);
int AES128_CTR(unsigned char *output, size_t outputByteLen, const unsigned char *input, size_t inputByteLen);

typedef struct {
	uint8_t key[16];
	uint8_t states[2 * NUM_BYTES];
	uint32_t block_i;
	uint32_t index;
	uint32_t last_idx;
	int32_t bytes_left;
} snova_aes_impl_t;

_Static_assert(sizeof(snova_aes_impl_t) <= sizeof(snova_pk_expander_t), "snova_aes_impl_t size error");

void snova_pk_expand(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen) {
	AES128_CTR(out, outlen, in, inlen);
}

void snova_pk_expander_init(snova_pk_expander_t *arg, const uint8_t *seed, size_t input_bytes) {
	snova_aes_impl_t *instance = (snova_aes_impl_t *)arg;
	(void)input_bytes;
	memset(instance, 0, sizeof(snova_aes_impl_t));
	memcpy(instance->key, seed, 16);
}

static void snova_aes_expander_block(snova_aes_impl_t *instance) {
	uint8_t in[NUM_BYTES] = {0};
	uint8_t out[NUM_BYTES] = {0};

	for (int i = 0; i < NUM_BYTES / 16; i++) {
		for (int j = 0; j < 4; j++) {
			in[i * 16 + 15 - j] = (uint8_t)((instance->block_i >> (8 * j)) & 0xff);
		}
		instance->block_i++;
	}

	AES128_ECB(instance->key, in, out, NUM_BYTES);

	for (int32_t idx = NUM_BYTES - 1; idx >= 0; idx--) {
		instance->states[2 * idx + 1] = (out[idx] >> 4) & 0xf;
		instance->states[2 * idx] = out[idx] & 0xf;
	}
}

void snova_pk_expander_free(snova_pk_expander_t *arg) {
	(void)arg;
}
#endif

void snova_pk_expander_squeeze(uint8_t *data, size_t num_gf, snova_pk_expander_t *arg) {
	snova_aes_impl_t *instance = (snova_aes_impl_t *)arg;
	uint8_t *data8 = data;
	instance->last_idx += (uint32_t)num_gf;

	if (instance->bytes_left > 0) {
		uint8_t *state8 = (uint8_t *)instance->states + 2 * NUM_BYTES - instance->bytes_left;

		if (instance->bytes_left >= (int32_t)num_gf) {
			memcpy(data, state8, num_gf);
			instance->bytes_left -= (int32_t)num_gf;
			instance->index += (uint32_t)num_gf;
			return;
		}

		memcpy(data8, state8, (size_t)instance->bytes_left);
		instance->index += (uint32_t)instance->bytes_left;
		data8 += instance->bytes_left;
	}

	while (instance->index < instance->last_idx) {
		snova_aes_expander_block(instance);

		size_t bytes = instance->last_idx - instance->index;
		if (bytes > 2 * NUM_BYTES) {
			bytes = 2 * NUM_BYTES;
		} else {
			instance->bytes_left = (int32_t)(2 * NUM_BYTES - bytes);
		}

		memcpy(data8, instance->states, bytes);
		instance->index += (uint32_t)bytes;
		data8 += bytes;
	}
}

void snova_pk_expander_goto(snova_pk_expander_t *arg, size_t index) {
	snova_aes_impl_t *instance = (snova_aes_impl_t *)arg;

	instance->block_i = (uint32_t)(index / 32);
	snova_aes_expander_block(instance);

	instance->last_idx = (uint32_t)index;
	instance->bytes_left = (int32_t)(2 * NUM_BYTES - (index % 32));
	instance->index = (uint32_t)index;
}

#else /* Counter-mode SHAKE128 (SNOVA-SHAKE) */

#define NUM_BYTES 168

typedef struct {
	uint8_t states[2 * NUM_BYTES];
	uint8_t seed[SEED_LENGTH_PUBLIC];
	uint32_t block;
	uint32_t index;
	uint32_t last_idx;
	int32_t bytes_left;
} snova_pkx_impl_t;

_Static_assert(sizeof(snova_pkx_impl_t) <= sizeof(snova_pk_expander_t), "snova_pkx_impl_t size error");

void snova_pk_expand(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen) {
	uint64_t buffer[25];
	uint64_t block = 0;
	size_t index = 0;

	while (index < outlen) {
		memset(buffer, 0, sizeof(buffer));
		uint8_t *b8 = (uint8_t *)buffer;
		memcpy(b8, in, inlen);
		for (int i = 0; i < 8; i++) {
			b8[inlen + i] ^= (uint8_t)((block >> (8 * i)) & 0xff);
		}
		b8[inlen + 8] ^= 0x1F;
		b8[NUM_BYTES - 1] ^= 0x80;
		block++;

#if defined(PQM4) && defined(PROFILE_HASHING)
		uint64_t t0 = hal_get_time();
		KeccakF1600_StatePermute(buffer);
		hash_cycles += hal_get_time() - t0;
#else
		KeccakF1600_StatePermute(buffer);
#endif

		size_t bytes = outlen - index;
		if (bytes > NUM_BYTES) {
			bytes = NUM_BYTES;
		}
		memcpy(out + index, buffer, bytes);
		index += bytes;
	}
}

void snova_pk_expander_init(snova_pk_expander_t *arg, const uint8_t *seed, size_t input_bytes) {
	snova_pkx_impl_t *instance = (snova_pkx_impl_t *)arg;
	(void)input_bytes;
	instance->block = 0;
	instance->index = 0;
	instance->last_idx = 0;
	instance->bytes_left = 0;
	memcpy(instance->seed, seed, SEED_LENGTH_PUBLIC);
}

static void snova_pk_expand_gf_block(snova_pkx_impl_t *instance) {
	uint64_t buffer[25] = {0};
	uint8_t *b8 = (uint8_t *)buffer;

	memcpy(b8, instance->seed, SEED_LENGTH_PUBLIC);
	for (int i = 0; i < 8; i++) {
		b8[SEED_LENGTH_PUBLIC + i] ^= (uint8_t)((instance->block >> (8 * i)) & 0xff);
	}
	b8[SEED_LENGTH_PUBLIC + 8] ^= 0x1F;
	b8[NUM_BYTES - 1] ^= 0x80;
	instance->block++;

#if defined(PQM4) && defined(PROFILE_HASHING)
	uint64_t t0 = hal_get_time();
	KeccakF1600_StatePermute(buffer);
	hash_cycles += hal_get_time() - t0;
#else
	KeccakF1600_StatePermute(buffer);
#endif

	for (int32_t idx = NUM_BYTES - 1; idx >= 0; idx--) {
		instance->states[2 * idx + 1] = (b8[idx] >> 4) & 0xf;
		instance->states[2 * idx] = b8[idx] & 0xf;
	}
}

void snova_pk_expander_squeeze(uint8_t *data, size_t num_gf, snova_pk_expander_t *arg) {
	snova_pkx_impl_t *instance = (snova_pkx_impl_t *)arg;
	uint8_t *data8 = data;
	instance->last_idx += (uint32_t)num_gf;

	if (instance->bytes_left > 0) {
		uint8_t *state8 = instance->states + 2 * NUM_BYTES - instance->bytes_left;

		if (instance->bytes_left >= (int32_t)num_gf) {
			memcpy(data, state8, num_gf);
			instance->bytes_left -= (int32_t)num_gf;
			instance->index += (uint32_t)num_gf;
			return;
		}

		memcpy(data8, state8, (size_t)instance->bytes_left);
		instance->index += (uint32_t)instance->bytes_left;
		data8 += instance->bytes_left;
	}

	while (instance->index < instance->last_idx) {
		snova_pk_expand_gf_block(instance);

		size_t bytes = instance->last_idx - instance->index;
		if (bytes > 2 * NUM_BYTES) {
			bytes = 2 * NUM_BYTES;
		} else {
			instance->bytes_left = (int32_t)(2 * NUM_BYTES - bytes);
		}

		memcpy(data8, instance->states, bytes);
		instance->index += (uint32_t)bytes;
		data8 += bytes;
	}
}

void snova_pk_expander_goto(snova_pk_expander_t *arg, size_t index) {
	snova_pkx_impl_t *instance = (snova_pkx_impl_t *)arg;

	instance->block = (uint32_t)(index / (2 * NUM_BYTES));
	snova_pk_expand_gf_block(instance);

	instance->last_idx = (uint32_t)index;
	instance->bytes_left = (int32_t)(2 * NUM_BYTES - (index % (2 * NUM_BYTES)));
	instance->index = (uint32_t)index;
}

void snova_pk_expander_free(snova_pk_expander_t *arg) {
	(void)arg;
}

#endif
