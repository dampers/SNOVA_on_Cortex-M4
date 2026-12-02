#!/usr/bin/env python3
"""Generate the 18 pqm4 scheme directories crypto_sign/<scheme>/m4f/.

Each directory holds two generated files (snova_params.h, config.mk),
relative symlinks to the shared sources in common/ and a symlink to LICENSE.
"""
import os

# name, v, o, q, l, r, m1 (SNOVA v3.1 recommended parameter sets)
SCHEMES = [
    ("I-S", 27, 5, 16, 4, 4, 5),
    ("I-B", 27, 4, 16, 4, 6, 5),
    ("I-K", 29, 3, 16, 4, 8, 5),
    ("III-S", 38, 6, 16, 4, 5, 7),
    ("III-B", 38, 5, 16, 4, 6, 7),
    ("III-K", 38, 4, 16, 4, 8, 7),
    ("V-S", 40, 6, 16, 5, 5, 6),
    ("V-B", 40, 5, 16, 5, 6, 6),
    ("V-K", 40, 4, 16, 5, 8, 6),
]

SHARED = [
    "api.h", "snova.h", "abq_snova.h", "symmetric.h", "symmetric_m4.c",
    "sign.c", "gf16_bitslice.h", "gf16_m4_mac.S", "snova_m4_bs.c",
]

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
COMMON = os.path.join(ROOT, "common")
CSIGN = os.path.join(ROOT, "crypto_sign")


def link(src, dst_dir):
    dst = os.path.join(dst_dir, os.path.basename(src))
    if os.path.lexists(dst):
        os.remove(dst)
    os.symlink(os.path.relpath(src, dst_dir), dst)


def write(path, text):
    with open(path, "w") as f:
        f.write(text)


for name, v, o, q, l, r, m1 in SCHEMES:
    abq = "abq_snova_" + name.lower().replace("-", "_") + ".h"
    for aes in (False, True):
        macro = "SNOVA_" + name.replace("-", "_") + ("_AES" if aes else "")
        dst = os.path.join(CSIGN, "snova-" + name + ("-aes" if aes else ""), "m4f")
        os.makedirs(dst, exist_ok=True)

        for fn in SHARED + [abq]:
            link(os.path.join(COMMON, fn), dst)
        # pqm4 expects a LICENSE file in every implementation directory.
        link(os.path.join(ROOT, "LICENSE"), dst)

        params = (
            f"#define SNOVA_OPT 5\n"
            f"#define SNOVA_v {v}\n"
            f"#define SNOVA_o {o}\n"
            f"#define SNOVA_q {q}\n"
            f"#define SNOVA_l {l}\n"
            f"#define SNOVA_r {r}\n"
            f"#define SNOVA_m1 {m1}\n"
            f"#define SNOVA_NAME {macro}\n"
        )
        if aes:
            params += "#ifndef AESCTR\n#define AESCTR\n#endif\n"
        write(os.path.join(dst, "snova_params.h"), params)

        extra = " -DAESCTR" if aes else ""
        write(os.path.join(dst, "config.mk"),
              f"CPPFLAGS += -DSNOVA_M4 -DSNOVA_M4_ASM{extra}\n")

print("Generated 18 scheme directories in crypto_sign/")
