#ifndef _STUB_STDLIB_H
#define _STUB_STDLIB_H
#include <stddef.h>
#define EXIT_FAILURE 1
void *malloc(size_t size);
void free(void *ptr);
void exit(int status);
void abort(void);
#endif
