#ifndef AES_PUBLICINPUTS_H
#define AES_PUBLICINPUTS_H
#include <stdint.h>
#include <stdlib.h>
typedef struct { uint64_t sk_exp[88]; } aes128ctx_publicinputs;
void aes128_ecb_keyexp_publicinputs(aes128ctx_publicinputs *r, const unsigned char *key);
void aes128_ctr_keyexp_publicinputs(aes128ctx_publicinputs *r, const unsigned char *key);
void aes128_ecb_publicinputs(unsigned char *out, const unsigned char *in, size_t nblocks, const aes128ctx_publicinputs *ctx);
void aes128_ctr_publicinputs(unsigned char *out, size_t outlen, const unsigned char *iv, const aes128ctx_publicinputs *ctx);
void aes128_ctx_release_publicinputs(aes128ctx_publicinputs *r);
#endif
