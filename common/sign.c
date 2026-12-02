// SPDX-License-Identifier: MIT
#include <string.h>

#include "api.h"
#include "symmetric.h"

#ifdef PQM4
#include "randombytes.h"
typedef uint8_t snova_u8;
typedef size_t snova_len_t;
#else
#include "rng.h"
typedef unsigned char snova_u8;
typedef unsigned long long snova_len_t;
#endif

int crypto_sign_keypair(snova_u8 *pk, snova_u8 *sk) {
	uint8_t seed[SEED_LENGTH_PUBLIC + SEED_LENGTH_PRIVATE];

	randombytes(seed, SEED_LENGTH_PUBLIC + SEED_LENGTH_PRIVATE);
	int res = SNOVA_NAMESPACE(genkeys)(pk, sk, seed);
	SNOVA_SECURE_CLEAR(seed);

	return res;
}

int crypto_sign(snova_u8 *sm, snova_len_t *smlen, const snova_u8 *m, snova_len_t mlen, const snova_u8 *sk) {
	const expanded_SK *pskx = (const expanded_SK *)sk;
	uint8_t salt[BYTES_SALT];
	uint8_t digest[BYTES_DIGEST];

	randombytes(salt, BYTES_SALT);
	shake256(digest, BYTES_DIGEST, m, (size_t)mlen);

	memmove(sm + CRYPTO_BYTES, m, (size_t)mlen);
	*smlen = mlen + CRYPTO_BYTES;

	return SNOVA_NAMESPACE(sign)(pskx, sm, digest, BYTES_DIGEST, salt);
}

int crypto_sign_open(snova_u8 *m, snova_len_t *mlen, const snova_u8 *sm, snova_len_t smlen, const snova_u8 *pk) {
	if (smlen < CRYPTO_BYTES) {
		return -1;
	}

	const expanded_PK *ppkx = (const expanded_PK *)pk;
	uint8_t digest[BYTES_DIGEST];

	shake256(digest, BYTES_DIGEST, sm + CRYPTO_BYTES, (size_t)(smlen - CRYPTO_BYTES));

	int res = SNOVA_NAMESPACE(verify)(ppkx, sm, digest, BYTES_DIGEST);
	if (!res) {
		memmove(m, sm + CRYPTO_BYTES, (size_t)(smlen - CRYPTO_BYTES));
		*mlen = smlen - CRYPTO_BYTES;
	} else {
		return -1;
	}

	return 0;
}
