#!/usr/bin/env python3
"""Compare the generated KAT files with SHAKE256 digests of the official SNOVA v3.1 KAT files (18 sets, 100 vectors each)."""
import hashlib
import os
import sys

EXPECTED = {
    "PQCsignKAT_SNOVA_I_S.rsp":       "37b863b07e411417e86dc9c4f81bbff4521d0b20d6b56f57",
    "PQCsignKAT_SNOVA_I_S_AES.rsp":   "539eb29c73c5f0b173c8e77ece63e5857803e652f3c6532e",
    "PQCsignKAT_SNOVA_I_B.rsp":       "0ba77e8b6c1ef99ef1f83d2bd555340bbe77b728f61b4d92",
    "PQCsignKAT_SNOVA_I_B_AES.rsp":   "0ced987eb8e00f66cfa748330b4efd05459de690c4c33886",
    "PQCsignKAT_SNOVA_I_K.rsp":       "95b82ec747f3079445669640cfde77494d79d8e16cd2d7da",
    "PQCsignKAT_SNOVA_I_K_AES.rsp":   "506fa91805b967758c5dc8a29dfb5c5c5073de22676022b6",
    "PQCsignKAT_SNOVA_III_S.rsp":     "fcec3ed2bf3e6038ae77792edfdabde1b15dad96c4ca971c",
    "PQCsignKAT_SNOVA_III_S_AES.rsp": "6bd0787f2c2b8dce837471a4879e4619c621f6e288858ed0",
    "PQCsignKAT_SNOVA_III_B.rsp":     "92b2b898126365f1dc376da37b304348125779131ddee4a6",
    "PQCsignKAT_SNOVA_III_B_AES.rsp": "5704ba832507f6614af6ada5901720f18c12aeb44dfd3da6",
    "PQCsignKAT_SNOVA_III_K.rsp":     "3661057e284978c63f406a933d930e9b2a78271535f3091b",
    "PQCsignKAT_SNOVA_III_K_AES.rsp": "8a39e4377dfc64d3265840341124a3a791810f50c5f72130",
    "PQCsignKAT_SNOVA_V_S.rsp":       "a3ced007ba19d42abb0a5bf62ae7ff7527a1d669f8eb8aaf",
    "PQCsignKAT_SNOVA_V_S_AES.rsp":   "a0c25c165f0e4066510f0b669635ba86f47684599b290e23",
    "PQCsignKAT_SNOVA_V_B.rsp":       "40ae65e72d84a4a62a1cc3d0f4b021923d06aadfb2d61bc5",
    "PQCsignKAT_SNOVA_V_B_AES.rsp":   "fc88cf1dc37d9a223aa6745f09b894c7e54cf50ba9bd0c47",
    "PQCsignKAT_SNOVA_V_K.rsp":       "08cd3a932567ec362eb352c42fadb81e808c747b1f4d4fdd",
    "PQCsignKAT_SNOVA_V_K_AES.rsp":   "895c5ed8afc5e65d93c6d481115c938a6c66dcef2b7032fd",
}

def main() -> int:
    build_dir = sys.argv[1] if len(sys.argv) > 1 else "build"
    targets = sys.argv[2:] if len(sys.argv) > 2 else list(EXPECTED.keys())
    ok = True
    for fname in targets:
        exp = EXPECTED[fname]
        path = os.path.join(build_dir, fname)
        if not os.path.exists(path):
            print(f"[FAIL] Missing {path}")
            ok = False
            continue
        digest = hashlib.shake_256(open(path, "rb").read()).hexdigest(24)
        if digest == exp:
            print(f"[PASS] {fname:32s} {digest}")
        else:
            print(f"[FAIL] {fname:32s} got {digest}, expected {exp}")
            ok = False
    return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())
