#ifndef _STUB_STDIO_H
#define _STUB_STDIO_H
typedef struct _FILE FILE;
extern FILE *stderr;
int fprintf(FILE *stream, const char *fmt, ...);
int printf(const char *fmt, ...);
#endif
