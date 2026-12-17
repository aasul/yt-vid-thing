# Fixed-Point CORDIC

Fixed-point `sin` and `cos` in C11, computed with integer shifts and additions. No FPU, no `libm`, and no heap allocation.

- `cordic.c`: `Q2.30` / 32-bit BAM solver. The test harness sits behind `-DCORDIC_TEST` so the solver object does not pull in `<math.h>`.
- `gen_lut.py`: stdlib-only Python script that computes and checks `K_Q30` (`0x26DD3B6A`) and `atan_lut[30]`.

## Numeric Representation

- **Output (`Q2.30`):** signed `int32_t`, `1.0 == 1 << 30`, range `[-2.0, 2.0 - 2^-30]` (`1 ULP = 2^-30 ~= 9.313e-10`). The two integer bits give enough headroom even without loop-gain normalization.
- **Input (32-bit BAM):** unsigned `uint32_t` mapping `[0, 2*pi)` to `[0, 2^32)`. Unsigned overflow handles wraparound with no `pi` constant or `fmod`.
- **Isolation:** without `-DCORDIC_TEST`, `cordic.c` includes only `<stdint.h>` and has zero external symbol dependencies.

## Build & Verify

### GCC / Clang

Compile the solver object alone first to verify `nm -u` is empty:

```sh
python3 gen_lut.py --check cordic.c

cc -std=c11 -O2 -Wall -Wextra -Wpedantic -Wconversion -Wsign-conversion -Wshadow -Werror -c cordic.c -o /tmp/cordic.o
nm -u /tmp/cordic.o && nm /tmp/cordic.o

cc -std=c11 -O2 -Wall -Wextra -Wpedantic -Wconversion -Wsign-conversion -Wshadow -Werror -fsanitize=address,undefined -DCORDIC_TEST cordic.c -lm -o /tmp/cordic_test
/tmp/cordic_test
```

### MSVC

```bat
python gen_lut.py --check cordic.c
cl /nologo /std:c11 /O2 /W4 /WX /c cordic.c /Fo:cordic.obj
dumpbin /SYMBOLS cordic.obj
cl /nologo /std:c11 /O2 /W4 /WX /DCORDIC_TEST cordic.c /Fe:cordic_test.exe && cordic_test.exe
```

## CSV Output

All CSV flags write to `stdout`:

```sh
/tmp/cordic_test --csv-sweep            # Max error and radius drift for N = 1..30
/tmp/cordic_test --csv-angles           # 720-point [0, 360) deg error profile at N = 30
/tmp/cordic_test --csv-shift            # Unrounded (>> i) vs rshift_round error delta
/tmp/cordic_test --csv-iter 0x15555555  # Step trajectory N = 0..30 for ~30 deg
```

## Accuracy (`v05-harness`)

Measured against IEEE 754 `double` `libm` across 65,536 uniform angles (`k << 16`) plus 13 cardinal and adjacent boundary angles:

| N | Max cos error | Max sin error | Max radius error |
| ---: | ---: | ---: | ---: |
| 1 | 6.072529e-01 | 6.072529e-01 | 1.412147e-01 |
| 8 | 7.777415e-03 | 7.777414e-03 | 1.017403e-05 |
| 16 | 3.049764e-05 | 3.049671e-05 | 4.300362e-09 |
| 24 | 1.228486e-07 | 1.221551e-07 | 5.640758e-09 |
| 30 | 9.834837e-09 (10.56 ULP) | 9.885709e-09 (10.61 ULP) | 6.546504e-09 (7.03 ULP) |

Unrounded vs. rounded shift error at `N = 30` (65,536 angles):

| Shift mode | Max cos/sin error | Max radius error |
| :--- | ---: | ---: |
| Unrounded (`>> i`) | 1.413e-08 (15.17 ULP) | 1.579e-08 (16.95 ULP) |
| Rounded (`rshift_round`) | 9.886e-09 (10.61 ULP) | 6.547e-09 (7.03 ULP) |

## Stages (Git Tags)

| Tag | Change |
| :--- | :--- |
| `v01-naive-no-k` | Unscaled `(1, 0)` start, no quadrant fold, unrounded `>> i`; radius grows toward `~1.64676` and convergence breaks down past `~99.88 deg` |
| `v02-k-scaled` | Pre-scales the initial vector by `K_Q30` (`0x26DD3B6A`); radius stabilizes near `1.0` on `[-90, +90 deg]` without a final multiply |
| `v03-bam-fold` | One-branch `uint32_t` BAM quadrant fold covering `[0, 360 deg)` |
| `v04-shift-bug` | Compares arithmetic right shift (`-1 >> i == -1` stall and drift) against rounded shifting |
| `v05-harness` | Rounded-shift solver (`HEAD`) with the full verification and CSV harness |

## Notes

- **Scope:** This is for shift-add hardware or study, not a replacement for `libm` on machines with an FPU.
- **Reference:** Jack E. Volder, "The CORDIC Trigonometric Computing Technique," *IRE Transactions on Electronic Computers*, EC-8 (3): 330-334, September 1959 (`doi:10.1109/TEC.1959.5222693`).
