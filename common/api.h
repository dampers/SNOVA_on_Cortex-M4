#ifndef API_H
#define API_H

#include <stddef.h>
#include <stdint.h>
#include "snova.h"

#define CRYPTO_SECRETKEYBYTES BYTES_SK
#define CRYPTO_PUBLICKEYBYTES BYTES_PK
#define CRYPTO_BYTES BYTES_SIGNATURE

#define _str(s) #s
#define str(s) _str(s)
#define CRYPTO_ALGNAME str(SNOVA_NAME)

#ifdef PQM4
int crypto_sign_keypair(uint8_t *pk, uint8_t *sk);
int crypto_sign(uint8_t *sm, size_t *smlen, const uint8_t *m, size_t mlen, const uint8_t *sk);
int crypto_sign_open(uint8_t *m, size_t *mlen, const uint8_t *sm, size_t smlen, const uint8_t *pk);
#else
int crypto_sign_keypair(unsigned char *pk, unsigned char *sk);
int crypto_sign(unsigned char *sm, unsigned long long *smlen, const unsigned char *m, unsigned long long mlen,
                const unsigned char *sk);
int crypto_sign_open(unsigned char *m, unsigned long long *mlen, const unsigned char *sm, unsigned long long smlen,
                     const unsigned char *pk);
#endif

#endif /* API_H */
