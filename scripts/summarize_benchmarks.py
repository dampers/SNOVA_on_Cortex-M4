#!/usr/bin/env python3
"""Compute median, mean, min, and max cycles plus stack and size from raw pqm4 logs.

Usage:
    python3 scripts/summarize_benchmarks.py [results/nucleo-l4r5zi]
    python3 scripts/summarize_benchmarks.py --diff <old_dir> <new_dir>
    python3 scripts/summarize_benchmarks.py --diff-prev [results/nucleo-l4r5zi]
"""
import glob
import os
import statistics
import sys


def parse_kv(text: str) -> dict:
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    out = {}
    for i in range(len(lines) - 1):
        if lines[i].endswith(":"):
            try:
                out[lines[i][:-1]] = int(lines[i + 1])
            except ValueError:
                pass
    return out


def speed_batches(root: str, scheme: str, impl: str):
    """Return list of (prefix, kg_list, sg_list, vf_list) ordered oldest -> newest."""
    pattern = os.path.join(root, "speed", "crypto_sign", scheme, impl, "*")
    files = sorted(glob.glob(pattern))
    if not files:
        return []
    grouped = {}
    for path in files:
        prefix = os.path.basename(path).rsplit("_", 1)[0]
        grouped.setdefault(prefix, []).append(path)
    out = []
    for prefix in sorted(grouped):
        kg, sg, vf = [], [], []
        for path in grouped[prefix]:
            kv = parse_kv(open(path, "r", encoding="utf-8").read())
            if "keypair cycles" in kv:
                kg.append(kv["keypair cycles"])
            if "sign cycles" in kv:
                sg.append(kv["sign cycles"])
            if "verify cycles" in kv:
                vf.append(kv["verify cycles"])
        out.append((prefix, kg, sg, vf))
    return out


def latest_batch_speed(root: str, scheme: str, impl: str):
    batches = speed_batches(root, scheme, impl)
    if not batches:
        return [], [], []
    _, kg, sg, vf = batches[-1]
    return kg, sg, vf


def latest_single(root: str, kind: str, scheme: str, impl: str) -> dict:
    pattern = os.path.join(root, kind, "crypto_sign", scheme, impl, "*")
    files = sorted(glob.glob(pattern))
    if not files:
        return {}
    return parse_kv(open(files[-1], "r", encoding="utf-8").read())


def list_entries(root: str):
    speed_root = os.path.join(root, "speed", "crypto_sign")
    if not os.path.isdir(speed_root):
        return []
    entries = []
    for scheme in sorted(os.listdir(speed_root)):
        sdir = os.path.join(speed_root, scheme)
        if not os.path.isdir(sdir):
            continue
        for impl in sorted(os.listdir(sdir)):
            if os.path.isdir(os.path.join(sdir, impl)):
                entries.append((scheme, impl))
    return entries


def fmt_delta(old_val: int, new_val: int) -> str:
    if old_val <= 0 or new_val <= 0:
        return "n/a"
    diff = new_val - old_val
    pct = 100.0 * diff / old_val
    return f"{diff:+11,d} ({pct:+6.2f}%)"


def print_diff_rows(rows):
    hdr = (
        f"{'Scheme/Impl':26s} | {'N':>5s} | "
        f"{'KG delta':>21s} | {'Sign med delta':>21s} | {'Vfy med delta':>21s}"
    )
    print(hdr)
    print("-" * len(hdr))
    for label, n_old, n_new, kg_o, kg_n, sg_o, sg_n, vf_o, vf_n in rows:
        print(
            f"{label:26s} | {n_old:2d}->{n_new:2d} | "
            f"{fmt_delta(kg_o, kg_n):>21s} | {fmt_delta(sg_o, sg_n):>21s} | {fmt_delta(vf_o, vf_n):>21s}"
        )


def run_diff_dirs(old_dir: str, new_dir: str) -> int:
    old_entries = set(list_entries(old_dir))
    new_entries = set(list_entries(new_dir))
    common = sorted(old_entries & new_entries)
    if not common:
        print("No common schemes between directories.", file=sys.stderr)
        return 1
    rows = []
    for scheme, impl in common:
        kg_o, sg_o, vf_o = latest_batch_speed(old_dir, scheme, impl)
        kg_n, sg_n, vf_n = latest_batch_speed(new_dir, scheme, impl)
        if not sg_o or not sg_n:
            continue
        rows.append((
            f"{scheme}/{impl}",
            len(sg_o), len(sg_n),
            int(statistics.median(kg_o)), int(statistics.median(kg_n)),
            int(statistics.median(sg_o)), int(statistics.median(sg_n)),
            int(statistics.median(vf_o)), int(statistics.median(vf_n)),
        ))
    print_diff_rows(rows)
    return 0


def run_diff_prev(root: str) -> int:
    entries = list_entries(root)
    rows = []
    for scheme, impl in entries:
        batches = speed_batches(root, scheme, impl)
        if len(batches) < 2:
            continue
        _, kg_o, sg_o, vf_o = batches[-2]
        _, kg_n, sg_n, vf_n = batches[-1]
        if not sg_o or not sg_n:
            continue
        rows.append((
            f"{scheme}/{impl}",
            len(sg_o), len(sg_n),
            int(statistics.median(kg_o)), int(statistics.median(kg_n)),
            int(statistics.median(sg_o)), int(statistics.median(sg_n)),
            int(statistics.median(vf_o)), int(statistics.median(vf_n)),
        ))
    print_diff_rows(rows)
    return 0


def main() -> int:
    if len(sys.argv) >= 4 and sys.argv[1] == "--diff":
        return run_diff_dirs(sys.argv[2], sys.argv[3])
    if len(sys.argv) >= 2 and sys.argv[1] == "--diff-prev":
        root = sys.argv[2] if len(sys.argv) > 2 else os.path.join("results", "nucleo-l4r5zi")
        return run_diff_prev(root)

    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join("results", "nucleo-l4r5zi")
    entries = list_entries(root)
    if not entries:
        print(f"Error: no speed logs found under '{root}'", file=sys.stderr)
        return 1

    hdr = (
        f"{'Scheme/Impl':26s} | {'N':>2s} | "
        f"{'KG med':>11s} {'Sign med':>11s} {'Sign mean':>11s} {'Sign min':>11s} {'Sign max':>11s} {'Vfy med':>11s} | "
        f"{'KG stk':>7s} {'Sign stk':>8s} {'Vfy stk':>7s} | {'.text':>7s}"
    )
    print(hdr)
    print("-" * len(hdr))
    for scheme, impl in entries:
        kg, sg, vf = latest_batch_speed(root, scheme, impl)
        st = latest_single(root, "stack", scheme, impl)
        sz = latest_single(root, "size", scheme, impl)
        n = len(sg)
        kg_med = int(statistics.median(kg)) if kg else 0
        sg_med = int(statistics.median(sg)) if sg else 0
        sg_mean = int(statistics.mean(sg)) if sg else 0
        sg_min = min(sg) if sg else 0
        sg_max = max(sg) if sg else 0
        vf_med = int(statistics.median(vf)) if vf else 0
        label = f"{scheme}/{impl}"
        print(
            f"{label:26s} | {n:2d} | "
            f"{kg_med:11,d} {sg_med:11,d} {sg_mean:11,d} {sg_min:11,d} {sg_max:11,d} {vf_med:11,d} | "
            f"{st.get('keypair stack usage', 0):7,d} {st.get('sign stack usage', 0):8,d} {st.get('verify stack usage', 0):7,d} | "
            f"{sz.get('.text bytes', 0):7,d}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
