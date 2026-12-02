#ifndef FIPS202_H
#define FIPS202_H
#include <stddef.h>
#include <stdint.h>
typedef struct { uint64_t ctx[26]; } shake128incctx;
typedef struct { uint64_t ctx[26]; } shake256incctx;
void shake128_inc_init(shake128incctx *state);
void shake128_inc_absorb(shake128incctx *state, const uint8_t *input, size_t inlen);
void shake128_inc_finalize(shake128incctx *state);
void shake128_inc_squeeze(uint8_t *output, size_t outlen, shake128incctx *state);
void shake256_inc_init(shake256incctx *state);
void shake256_inc_absorb(shake256incctx *state, const uint8_t *input, size_t inlen);
void shake256_inc_finalize(shake256incctx *state);
void shake256_inc_squeeze(uint8_t *output, size_t outlen, shake256incctx *state);
void shake256(uint8_t *output, size_t outlen, const uint8_t *input, size_t inlen);
#endif
