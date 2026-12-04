// SPDX-License-Identifier: MIT
/*
 * Thumb-2 32-way bitsliced GF(16) scalar-vector MAC/MUL over F_2[x]/(x^4 + x + 1).
 *
 *   void gf16_bs32_smac_m4(uint32_t acc[4], uint32_t scalar, const uint32_t v[4]);
 *   void gf16_bs32_smul_m4(uint32_t out[4], uint32_t scalar, const uint32_t v[4]);
 */

#if defined(__arm__) && (defined(__ARM_ARCH_7EM__) || defined(__ARM_ARCH_7M__))

.syntax unified
.cpu cortex-m4
.thumb

.macro GF16_BS32_CORE
    // Inputs: r1 = scalar (bits 0..3), r3-r6 = acc[0..3], r7-r10 = v[0..3]
    // Clobbers: r2, r11, r12, lr
    sbfx    r11, r1, #0, #1        // r11 = mask(s0)
    sbfx    r12, r1, #3, #1        // r12 = mask(s3)
    and     lr,  r11, r7           // d0 = s0 & v0
    eor     r3,  r3,  lr           // acc0 ^= d0
    and     lr,  r12, r10          // d6 = s3 & v3
    eor     r5,  r5,  lr           // acc2 ^= d6
    eor     r6,  r6,  lr           // acc3 ^= d6

    and     lr,  r11, r8           // s0 & v1 -> acc1
    eor     r4,  r4,  lr
    and     lr,  r11, r9           // s0 & v2 -> acc2
    eor     r5,  r5,  lr
    and     lr,  r11, r10          // s0 & v3 -> acc3
    eor     r6,  r6,  lr

    sbfx    r11, r1, #1, #1        // r11 = mask(s1)
    and     lr,  r12, r7           // s3 & v0 -> acc3
    eor     r6,  r6,  lr
    and     lr,  r11, r7           // s1 & v0 -> acc1
    eor     r4,  r4,  lr
    and     lr,  r11, r8           // s1 & v1 -> acc2
    eor     r5,  r5,  lr
    and     lr,  r11, r9           // s1 & v2 -> acc3
    eor     r6,  r6,  lr

    // d4 = (s1 & v3) ^ (s2 & v2) ^ (s3 & v1), d5 = (s2 & v3) ^ (s3 & v2)
    and     r11, r11, r10          // r11 = s1 & v3
    and     lr,  r12, r8           // lr  = s3 & v1
    eor     r11, r11, lr           // r11 = (s1 & v3) ^ (s3 & v1)
    sbfx    lr,  r1, #2, #1        // lr  = mask(s2)
    and     r12, r12, r9           // r12 = s3 & v2
    eor     r4,  r4,  r12          // acc1 ^= d5_a
    eor     r5,  r5,  r12          // acc2 ^= d5_a
    and     r12, lr,  r9           // r12 = s2 & v2
    eor     r11, r11, r12          // r11 = complete d4
    eor     r3,  r3,  r11          // acc0 ^= d4
    eor     r4,  r4,  r11          // acc1 ^= d4

    and     r11, lr,  r7           // s2 & v0 -> acc2
    eor     r5,  r5,  r11
    and     r11, lr,  r8           // s2 & v1 -> acc3
    eor     r6,  r6,  r11
    and     r11, lr,  r10          // s2 & v3 -> d5_b
    eor     r4,  r4,  r11          // acc1 ^= d5_b
    eor     r5,  r5,  r11          // acc2 ^= d5_b
.endm

.global gf16_bs32_smac_m4
.type gf16_bs32_smac_m4, %function
.align 2
gf16_bs32_smac_m4:
    push    {r4-r11, lr}
    ldmia   r0, {r3-r6}            // load acc[0..3]
    ldmia   r2, {r7-r10}           // load v[0..3]
    GF16_BS32_CORE
    stmia   r0, {r3-r6}            // store acc[0..3]
    pop     {r4-r11, pc}

.global gf16_bs32_smul_m4
.type gf16_bs32_smul_m4, %function
.align 2
gf16_bs32_smul_m4:
    push    {r4-r11, lr}
    mov     r3, #0
    mov     r4, #0
    mov     r5, #0
    mov     r6, #0
    ldmia   r2, {r7-r10}           // load v[0..3]
    GF16_BS32_CORE
    stmia   r0, {r3-r6}            // store out[0..3]
    pop     {r4-r11, pc}

/*
 * k-loop MAC with in-register accumulation: acc ^= sum_{i=0..count-1} scalars[i] * vecs[i]
 * void gf16_bs32_smac_k_m4(uint32_t acc[4], const uint8_t *scalars,
 *                          const uint32_t (*vecs)[4], uint32_t count);
 */
.global gf16_bs32_smac_k_m4
.type gf16_bs32_smac_k_m4, %function
.align 2
gf16_bs32_smac_k_m4:
    cmp     r3, #0
    beq     .Lsmac_k_done
    push    {r0, r3, r4-r11, lr}
    ldmia   r0, {r3-r6}            // load acc[0..3] once
    mov     r0, r1                 // r0 = scalars ptr
.Lsmac_k_loop:
    ldrb    r1, [r0], #1           // scalar = *scalars++
    ldmia   r2!, {r7-r10}          // load v[0..3] and advance vecs ptr
    GF16_BS32_CORE
    ldr     r11, [sp, #4]          // remaining count
    subs    r11, r11, #1
    str     r11, [sp, #4]
    bne     .Lsmac_k_loop
    ldr     r0, [sp]               // restore acc ptr
    stmia   r0, {r3-r6}            // store acc[0..3] once
    add     sp, sp, #8
    pop     {r4-r11, pc}
.Lsmac_k_done:
    bx      lr

/*
 * Two-scalar split-mask k-loop MAC for 4x40-lane blocks packed into five vectors.
 * Low `width` lanes use s_lo[i], high (32 - width) lanes use s_hi[i].
 *
 * void gf16_bs32_smac2_<width>_k_m4(uint32_t acc[4], const uint8_t *s_lo,
 *                                   const uint8_t *s_hi, const uint32_t (*vecs)[4],
 *                                   uint32_t count);
 */
.macro GF16_BS32_CORE_SPLIT width
    // Inputs: r1 = s_lo | (s_hi << 4), r3-r6 = acc[0..3], r7-r10 = v[0..3]
    // Clobbers: r11, r12, lr
    sbfx    r11, r1, #4, #1
    sbfx    lr,  r1, #0, #1
    bfi     r11, lr, #0, #\width    // r11 = mask(s0)

    sbfx    r12, r1, #7, #1
    sbfx    lr,  r1, #3, #1
    bfi     r12, lr, #0, #\width    // r12 = mask(s3)

    and     lr,  r11, r7            // d0 = s0 & v0
    eor     r3,  r3,  lr
    and     lr,  r12, r10           // d6 = s3 & v3
    eor     r5,  r5,  lr
    eor     r6,  r6,  lr

    and     lr,  r11, r8            // s0 & v1 -> acc1
    eor     r4,  r4,  lr
    and     lr,  r11, r9            // s0 & v2 -> acc2
    eor     r5,  r5,  lr
    and     lr,  r11, r10           // s0 & v3 -> acc3
    eor     r6,  r6,  lr

    sbfx    r11, r1, #5, #1
    sbfx    lr,  r1, #1, #1
    bfi     r11, lr, #0, #\width    // r11 = mask(s1)

    and     lr,  r12, r7            // s3 & v0 -> acc3
    eor     r6,  r6,  lr
    and     lr,  r11, r7            // s1 & v0 -> acc1
    eor     r4,  r4,  lr
    and     lr,  r11, r8            // s1 & v1 -> acc2
    eor     r5,  r5,  lr
    and     lr,  r11, r9            // s1 & v2 -> acc3
    eor     r6,  r6,  lr

    and     r11, r11, r10           // r11 = s1 & v3
    and     lr,  r12, r8            // lr  = s3 & v1
    eor     r11, r11, lr            // r11 = (s1 & v3) ^ (s3 & v1)
    and     r12, r12, r9            // r12 = s3 & v2 (s3 dead after this)
    eor     r4,  r4,  r12
    eor     r5,  r5,  r12

    sbfx    lr,  r1, #6, #1
    sbfx    r12, r1, #2, #1
    bfi     lr,  r12, #0, #\width   // lr  = mask(s2)

    and     r12, lr,  r9            // r12 = s2 & v2
    eor     r11, r11, r12           // r11 = complete d4
    eor     r3,  r3,  r11
    eor     r4,  r4,  r11

    and     r11, lr,  r7            // s2 & v0 -> acc2
    eor     r5,  r5,  r11
    and     r11, lr,  r8            // s2 & v1 -> acc3
    eor     r6,  r6,  r11
    and     r11, lr,  r10           // s2 & v3 -> d5_b
    eor     r4,  r4,  r11
    eor     r5,  r5,  r11
.endm

.macro GF16_BS32_SMAC2_K_FN name, width
.global \name
.type \name, %function
.align 2
\name:
    ldr     r12, [sp]               // count (5th arg on stack)
    cmp     r12, #0
    beq     .L\name\()_done
    push    {r4-r11, lr}
    push    {r0, r2, r12}           // [sp+0]=acc, [sp+4]=s_hi, [sp+8]=count
    mov     r2, r3                  // r2 = vecs ptr
    ldmia   r0, {r3-r6}             // load acc[0..3] once
    mov     r0, r1                  // r0 = s_lo ptr
.L\name\()_loop:
    ldrb    r1, [r0], #1            // s_lo = *s_lo_ptr++
    ldr     r12, [sp, #4]           // s_hi ptr
    ldrb    lr, [r12], #1           // s_hi = *s_hi_ptr++
    str     r12, [sp, #4]
    orr     r1, r1, lr, lsl #4      // r1 = s_lo | (s_hi << 4)
    ldmia   r2!, {r7-r10}           // load v[0..3] and advance vecs ptr
    GF16_BS32_CORE_SPLIT \width
    ldr     r11, [sp, #8]           // remaining count
    subs    r11, r11, #1
    str     r11, [sp, #8]
    bne     .L\name\()_loop
    ldr     r0, [sp]                // restore acc ptr
    stmia   r0, {r3-r6}             // store acc[0..3] once
    add     sp, sp, #12
    pop     {r4-r11, pc}
.L\name\()_done:
    bx      lr
.endm

GF16_BS32_SMAC2_K_FN gf16_bs32_smac2_8_k_m4, 8
GF16_BS32_SMAC2_K_FN gf16_bs32_smac2_16_k_m4, 16
GF16_BS32_SMAC2_K_FN gf16_bs32_smac2_24_k_m4, 24

.macro SEGMASK dst, tmp, p, a, b
.if \b < 32
    sbfx    \dst, r1, #(8 + \p), #1
    sbfx    \tmp, r1, #(4 + \p), #1
    bfi     \dst, \tmp, #\a, #(\b - \a)
.else
    sbfx    \dst, r1, #(4 + \p), #1
.endif
    sbfx    \tmp, r1, #\p, #1
    bfi     \dst, \tmp, #0, #\a
.endm

.macro GF16_BS32_CORE_SEG a, b
    // Inputs: r1 = s0 | (s1 << 4) | (s2 << 8), r3-r6 = acc[0..3], r7-r10 = v[0..3]
    // Lanes [0,a) use s0, [a,b) use s1, [b,32) use s2 (no s2 if b = 32)
    // Clobbers: r11, r12, lr
    SEGMASK r11, lr, 0, \a, \b

    SEGMASK r12, lr, 3, \a, \b

    and     lr,  r11, r7            // d0 = s0 & v0
    eor     r3,  r3,  lr
    and     lr,  r12, r10           // d6 = s3 & v3
    eor     r5,  r5,  lr
    eor     r6,  r6,  lr

    and     lr,  r11, r8            // s0 & v1 -> acc1
    eor     r4,  r4,  lr
    and     lr,  r11, r9            // s0 & v2 -> acc2
    eor     r5,  r5,  lr
    and     lr,  r11, r10           // s0 & v3 -> acc3
    eor     r6,  r6,  lr

    SEGMASK r11, lr, 1, \a, \b

    and     lr,  r12, r7            // s3 & v0 -> acc3
    eor     r6,  r6,  lr
    and     lr,  r11, r7            // s1 & v0 -> acc1
    eor     r4,  r4,  lr
    and     lr,  r11, r8            // s1 & v1 -> acc2
    eor     r5,  r5,  lr
    and     lr,  r11, r9            // s1 & v2 -> acc3
    eor     r6,  r6,  lr

    and     r11, r11, r10           // r11 = s1 & v3
    and     lr,  r12, r8            // lr  = s3 & v1
    eor     r11, r11, lr            // r11 = (s1 & v3) ^ (s3 & v1)
    and     r12, r12, r9            // r12 = s3 & v2 (s3 dead after this)
    eor     r4,  r4,  r12
    eor     r5,  r5,  r12

    SEGMASK lr, r12, 2, \a, \b

    and     r12, lr,  r9            // r12 = s2 & v2
    eor     r11, r11, r12           // r11 = complete d4
    eor     r3,  r3,  r11
    eor     r4,  r4,  r11

    and     r11, lr,  r7            // s2 & v0 -> acc2
    eor     r5,  r5,  r11
    and     r11, lr,  r8            // s2 & v1 -> acc3
    eor     r6,  r6,  r11
    and     r11, lr,  r10           // s2 & v3 -> d5_b
    eor     r4,  r4,  r11
    eor     r5,  r5,  r11
.endm

/*
 * Segmented k-loop MAC for packed groups of blocks (l*r = 16, 20, 24).
 * scalars[i] = s0 | (s1 << 4) | (s2 << 8): lanes [0,a) use s0, [a,b) use s1, [b,32) use s2.
 *
 * void gf16_bs32_smacseg_<a>_<b>_k_m4(uint32_t acc[4], const uint16_t *scalars,
 *                                     const uint32_t (*vecs)[4], uint32_t count);
 */
.macro GF16_BS32_SMACSEG_K_FN name, a, b
.section .text.\name, "ax", %progbits
.global \name
.type \name, %function
.align 2
\name:
    cmp     r3, #0
    beq     .L\name\()_done
    push    {r0, r3, r4-r11, lr}
    ldmia   r0, {r3-r6}             // load acc[0..3] once
    mov     r0, r1                  // r0 = scalars ptr
.L\name\()_loop:
    ldrh    r1, [r0], #2            // packed scalars
    ldmia   r2!, {r7-r10}           // load v[0..3] and advance vecs ptr
    GF16_BS32_CORE_SEG \a, \b
    ldr     r11, [sp, #4]           // remaining count
    subs    r11, r11, #1
    str     r11, [sp, #4]
    bne     .L\name\()_loop
    ldr     r0, [sp]                // restore acc ptr
    stmia   r0, {r3-r6}             // store acc[0..3] once
    add     sp, sp, #8
    pop     {r4-r11, pc}
.L\name\()_done:
    bx      lr
.endm

GF16_BS32_SMACSEG_K_FN gf16_bs32_smacseg_16_32_k_m4, 16, 32
GF16_BS32_SMACSEG_K_FN gf16_bs32_smacseg_24_32_k_m4, 24, 32
GF16_BS32_SMACSEG_K_FN gf16_bs32_smacseg_8_32_k_m4, 8, 32
GF16_BS32_SMACSEG_K_FN gf16_bs32_smacseg_20_32_k_m4, 20, 32
GF16_BS32_SMACSEG_K_FN gf16_bs32_smacseg_8_28_k_m4, 8, 28
GF16_BS32_SMACSEG_K_FN gf16_bs32_smacseg_4_24_k_m4, 4, 24
GF16_BS32_SMACSEG_K_FN gf16_bs32_smacseg_12_32_k_m4, 12, 32

#endif
