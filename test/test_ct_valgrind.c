// SPDX-License-Identifier: MIT
/*
 * Dynamic constant-time taint check (TIMECOP / Valgrind Memcheck).
 *
 * Poisons the private seed in genkeys and the private key half in sign,
 * then verifies that no secret-dependent branches or memory accesses occur
 * (apart from the public rejection-sampling check on singular oil systems).
 */

#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <valgrind/memcheck.h>

#include "api.h"
#include "snova.h"

int main(void) {
	uint8_t pk[CRYPTO_PUBLICKEYBYTES];
	uint8_t sk[CRYPTO_SECRETKEYBYTES];
	uint8_t seed[SEED_LENGTH_PUBLIC + SEED_LENGTH_PRIVATE];
	uint8_t msg[32];
	uint8_t sm[32 + CRYPTO_BYTES];
	unsigned long long smlen = 0;

	for (size_t i = 0; i < sizeof(seed); i++) {
		seed[i] = (uint8_t)(0x11u + i * 7u);
	}
	for (size_t i = 0; i < sizeof(msg); i++) {
		msg[i] = (uint8_t)(0xA5u ^ (uint8_t)i);
	}

	/* 1. KeyGen: public seed defined, private seed poisoned */
	VALGRIND_MAKE_MEM_DEFINED(seed, SEED_LENGTH_PUBLIC);
	VALGRIND_MAKE_MEM_UNDEFINED(seed + SEED_LENGTH_PUBLIC, SEED_LENGTH_PRIVATE);

	if (SNOVA_NAMESPACE(genkeys)(pk, sk, seed) != 0) {
		fprintf(stderr, "genkeys failed\n");
		return 1;
	}

	/* Public key and public seed half of sk are public */
	VALGRIND_MAKE_MEM_DEFINED(pk, sizeof(pk));
	VALGRIND_MAKE_MEM_DEFINED(sk, SEED_LENGTH_PUBLIC);
	VALGRIND_MAKE_MEM_UNDEFINED(sk + SEED_LENGTH_PUBLIC, SEED_LENGTH_PRIVATE);

	/* 2. Sign: secret half of sk poisoned */
	if (crypto_sign(sm, &smlen, msg, sizeof(msg), sk) != 0) {
		fprintf(stderr, "sign failed\n");
		return 1;
	}

	/* Signature output is public */
	VALGRIND_MAKE_MEM_DEFINED(sm, smlen);
	VALGRIND_MAKE_MEM_DEFINED(sk, sizeof(sk));

	/* 3. Verify signature is valid */
	uint8_t m_out[32 + CRYPTO_BYTES];
	unsigned long long mlen_out = 0;
	if (crypto_sign_open(m_out, &mlen_out, sm, smlen, pk) != 0 ||
	    mlen_out != sizeof(msg) || memcmp(m_out, msg, sizeof(msg)) != 0) {
		fprintf(stderr, "verify failed\n");
		return 1;
	}

	printf("CT_TEST_OK (%s)\n", CRYPTO_ALGNAME);
	return 0;
}
