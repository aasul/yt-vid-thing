#!/usr/bin/env python3
# Using floats to get rid of floats.

import math
import re
import sys
from pathlib import Path

N_ITER = 30
BAM_HALF = 1 << 31  # pi == 2^31 (full turn == 2^32)


def atan_lut():
    return [round(math.atan(math.ldexp(1.0, -i)) * BAM_HALF / math.pi) for i in range(N_ITER)]


def format_c(lut):
    lines = ["static const int32_t atan_lut[CORDIC_MAX_ITER] = {"]
    for i in range(0, len(lut), 4):
        row = ", ".join(f"0x{v:08X}" for v in lut[i : i + 4])
        lines.append(f"    {row}{',' if i + 4 < len(lut) else ''}")
    lines.append("};")
    return "\n".join(lines)


def check_c(path, expected_lut):
    text = path.read_text(encoding="utf-8")
    m = re.search(r"atan_lut\[CORDIC_MAX_ITER\]\s*=\s*\{([^}]*)\}", text, re.DOTALL)
    if not m:
        print(f"error: atan_lut[CORDIC_MAX_ITER] not found in {path}", file=sys.stderr)
        return False

    # Strip C comments before splitting on commas so inline notes don't break parsing
    body = re.sub(r"/\*.*?\*/", "", m.group(1), flags=re.DOTALL)
    body = re.sub(r"//.*", "", body)
    got_lut = [int(tok.strip(), 0) for tok in body.split(",") if tok.strip()]

    if len(got_lut) != len(expected_lut):
        print(f"error: atan_lut length mismatch in {path}: expected {len(expected_lut)}, got {len(got_lut)}", file=sys.stderr)
        return False
    if got_lut != expected_lut:
        print(f"error: atan_lut mismatch in {path}:", file=sys.stderr)
        for i, (exp, got) in enumerate(zip(expected_lut, got_lut)):
            if exp != got:
                print(f"  [{i}] expected 0x{exp:08X}, got 0x{got:08X}", file=sys.stderr)
        return False
    return True


def main():
    lut = atan_lut()
    args = sys.argv[1:]

    if not args:
        print(format_c(lut))
        return 0
    if len(args) == 2 and args[0] == "--check":
        path = Path(args[1])
        if not check_c(path, lut):
            return 1
        print(f"OK: {path} matches atan_lut[{len(lut)}]")
        return 0

    print(f"usage: {sys.argv[0]} [--check FILE]", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
