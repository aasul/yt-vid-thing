// Fixed-point CORDIC sin/cos: Q2.30 int32_t outputs, 32-bit BAM angle input.

#include <stdint.h>

// 2^32 is a circle now

_Static_assert((int32_t)0xFFFFFFFFu == -1, "need two's complement");
_Static_assert(((int32_t)-1 >> 1) == -1, "need arithmetic right shift");

#define CORDIC_MAX_ITER 30
#define K_Q30           ((int32_t)0x26DD3B6A) // round(2^30 / prod(sqrt(1 + 2^-2i)))

static const int32_t atan_lut[CORDIC_MAX_ITER] = {
    0x20000000, 0x12E4051E, 0x09FB385B, 0x051111D4,
    0x028B0D43, 0x0145D7E1, 0x00A2F61E, 0x00517C55,
    0x0028BE53, 0x00145F2F, 0x000A2F98, 0x000517CC,
    0x00028BE6, 0x000145F3, 0x0000A2FA, 0x0000517D,
    0x000028BE, 0x0000145F, 0x00000A30, 0x00000518,
    0x0000028C, 0x00000146, 0x000000A3, 0x00000051,
    0x00000029, 0x00000014, 0x0000000A, 0x00000005,
    0x00000003, 0x00000001
};

// -1 >> 1 stays -1 forever

static inline int32_t rshift_round(int32_t v, int shift) {
    if (shift == 0) return v;
    // K-scaled |v| <= ~2^30 and shift <= 29, so v + half <= ~1.25 * 2^30 < INT32_MAX
    return (v + (int32_t)(1u << (shift - 1))) >> shift;
}

static inline void cordic_run(uint32_t angle, int iterations, int rounded,
                              int32_t *out_cos, int32_t *out_sin) {
    if (iterations < 0) iterations = 0;
    if (iterations > CORDIC_MAX_ITER) iterations = CORDIC_MAX_ITER;

    // Fold [90, 270) deg into [-90, +90) deg so z stays inside the ~99.88 deg reach.
    uint32_t negate = (angle + 0x40000000u) >> 31;
    if (negate) angle -= 0x80000000u;

    int32_t x = K_Q30;
    int32_t y = 0;
    int32_t z = (int32_t)angle;

    for (int i = 0; i < iterations; i++) {
        int32_t dx = rounded ? rshift_round(y, i) : (y >> i);
        int32_t dy = rounded ? rshift_round(x, i) : (x >> i);
        if (z >= 0) {
            x -= dx;
            y += dy;
            z -= atan_lut[i];
        } else {
            x += dx;
            y -= dy;
            z += atan_lut[i];
        }
    }

    if (negate) {
        x = -x;
        y = -y;
    }
    if (out_cos) *out_cos = x;
    if (out_sin) *out_sin = y;
}

void cordic_sincos(uint32_t angle, int iterations, int32_t *out_cos, int32_t *out_sin) {
    cordic_run(angle, iterations, 1, out_cos, out_sin);
}

#ifdef CORDIC_TEST

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define Q30_SCALE 1073741824.0
#define TAU       6.28318530717958647692

static const uint32_t boundary_angles[] = {
    0x00000000u, 0x00000001u, 0x20000000u,
    0x3FFFFFFFu, 0x40000000u, 0x40000001u,
    0x7FFFFFFFu, 0x80000000u, 0x80000001u,
    0xBFFFFFFFu, 0xC0000000u, 0xC0000001u,
    0xFFFFFFFFu
};

#define N_BOUNDARIES (sizeof(boundary_angles) / sizeof(boundary_angles[0]))
#define N_SAMPLES    65536u

static double bam_to_rad(uint32_t a) {
    return (double)a * (TAU / 4294967296.0);
}

static void sweep_n(int n, double *max_c, double *max_s, double *max_r,
                    uint32_t *wc, uint32_t *ws, uint32_t *wr) {
    *max_c = *max_s = *max_r = 0.0;
    *wc = *ws = *wr = 0;

    for (uint32_t k = 0; k < N_SAMPLES + (uint32_t)N_BOUNDARIES; k++) {
        uint32_t a = k < N_SAMPLES ? (k << 16) : boundary_angles[k - N_SAMPLES];
        int32_t c = 0, s = 0;
        cordic_sincos(a, n, &c, &s);

        double rad = bam_to_rad(a);
        double cf = (double)c / Q30_SCALE;
        double sf = (double)s / Q30_SCALE;
        double ce = fabs(cf - cos(rad));
        double se = fabs(sf - sin(rad));
        double re = fabs(hypot(cf, sf) - 1.0);

        if (ce > *max_c) { *max_c = ce; *wc = a; }
        if (se > *max_s) { *max_s = se; *ws = a; }
        if (re > *max_r) { *max_r = re; *wr = a; }
    }
}

static int verify(void) {
    // At N=30, LUT quantization + shift rounding floor out around ~11 ULP (~1.0e-8)
    const double tol_val = 12.0 / Q30_SCALE;
    const double tol_rad = 8.0 / Q30_SCALE;

    printf("Boundary angles (N=%d):\n", CORDIC_MAX_ITER);
    for (size_t i = 0; i < N_BOUNDARIES; i++) {
        uint32_t a = boundary_angles[i];
        int32_t c = 0, s = 0;
        cordic_sincos(a, CORDIC_MAX_ITER, &c, &s);

        double rad = bam_to_rad(a);
        double cf = (double)c / Q30_SCALE;
        double sf = (double)s / Q30_SCALE;
        double ce = fabs(cf - cos(rad));
        double se = fabs(sf - sin(rad));
        double re = fabs(hypot(cf, sf) - 1.0);

        printf("  0x%08X  cos=%+11d (%.3e)  sin=%+11d (%.3e)  rad=%.3e\n",
               a, c, ce, s, se, re);
        if (ce > tol_val || se > tol_val || re > tol_rad) {
            fprintf(stderr, "FAIL: boundary 0x%08X\n", a);
            return 1;
        }
    }

    printf("\nSweep N=1..%d (%u uniform + %zu boundaries):\n",
           CORDIC_MAX_ITER, N_SAMPLES, N_BOUNDARIES);
    double fc = 0, fs = 0, fr = 0;
    uint32_t wc = 0, ws = 0, wr = 0;
    for (int n = 1; n <= CORDIC_MAX_ITER; n++) {
        double mc, ms, mr;
        uint32_t ac, as, ar;
        sweep_n(n, &mc, &ms, &mr, &ac, &as, &ar);
        if (n == 1 || n == 8 || n == 16 || n == 24 || n == 30)
            printf("  N=%2d  cos=%.6e  sin=%.6e  rad=%.6e\n", n, mc, ms, mr);

        // Residual angle error after N steps is ~2^-(N-1) rad, plus the ~12 ULP floor.
        double bound = ldexp(1.0, -(n - 1)) + tol_val;
        if (n >= 8 && (mc > bound || ms > bound)) {
            fprintf(stderr, "FAIL: N=%d exceeded %.3e\n", n, bound);
            return 1;
        }
        if (n == CORDIC_MAX_ITER) {
            fc = mc; fs = ms; fr = mr;
            wc = ac; ws = as; wr = ar;
        }
    }
    printf("  worst N=%d: cos@0x%08X (%.2f ULP) sin@0x%08X (%.2f ULP) rad@0x%08X (%.2f ULP)\n",
           CORDIC_MAX_ITER, wc, fc * Q30_SCALE, ws, fs * Q30_SCALE, wr, fr * Q30_SCALE);
    if (fc > tol_val || fs > tol_val || fr > tol_rad) {
        fprintf(stderr, "FAIL: N=30 error out of bounds\n");
        return 1;
    }

    for (int i = 1; i < CORDIC_MAX_ITER; i++) {
        if (((int32_t)-1 >> i) != -1 || rshift_round(-1, i) != 0) {
            fprintf(stderr, "FAIL: shift check at i=%d\n", i);
            return 1;
        }
    }

    double u_val = 0, r_val = 0, u_rad = 0, r_rad = 0;
    for (uint32_t k = 0; k < N_SAMPLES; k++) {
        uint32_t a = k << 16;
        double rad = bam_to_rad(a);
        double rc = cos(rad), rs = sin(rad);
        int32_t uc = 0, us = 0, nc = 0, ns = 0;
        cordic_run(a, CORDIC_MAX_ITER, 0, &uc, &us);
        cordic_run(a, CORDIC_MAX_ITER, 1, &nc, &ns);

        double ucf = (double)uc / Q30_SCALE, usf = (double)us / Q30_SCALE;
        double ncf = (double)nc / Q30_SCALE, nsf = (double)ns / Q30_SCALE;
        u_val = fmax(u_val, fmax(fabs(ucf - rc), fabs(usf - rs)));
        r_val = fmax(r_val, fmax(fabs(ncf - rc), fabs(nsf - rs)));
        u_rad = fmax(u_rad, fabs(hypot(ucf, usf) - 1.0));
        r_rad = fmax(r_rad, fabs(hypot(ncf, nsf) - 1.0));
    }

    printf("\nShift delta (N=%d, %u angles):\n", CORDIC_MAX_ITER, N_SAMPLES);
    printf("  unrounded: val=%.3e (%.2f ULP)  rad=%.3e (%.2f ULP)\n",
           u_val, u_val * Q30_SCALE, u_rad, u_rad * Q30_SCALE);
    printf("  rounded:   val=%.3e (%.2f ULP)  rad=%.3e (%.2f ULP)\n",
           r_val, r_val * Q30_SCALE, r_rad, r_rad * Q30_SCALE);
    if (r_val >= u_val || r_rad >= u_rad) {
        fprintf(stderr, "FAIL: rounded did not beat unrounded\n");
        return 1;
    }

    return 0;
}

int main(int argc, char **argv) {
    if (argc == 1 || strcmp(argv[1], "--verify") == 0) return verify();

    if (strcmp(argv[1], "--csv-sweep") == 0) {
        puts("N,max_cos_err,max_sin_err,max_rad_err,max_cos_ulp,max_sin_ulp,max_rad_ulp");
        for (int n = 1; n <= CORDIC_MAX_ITER; n++) {
            double mc, ms, mr;
            uint32_t wc, ws, wr;
            sweep_n(n, &mc, &ms, &mr, &wc, &ws, &wr);
            printf("%d,%.10e,%.10e,%.10e,%.4f,%.4f,%.4f\n",
                   n, mc, ms, mr, mc * Q30_SCALE, ms * Q30_SCALE, mr * Q30_SCALE);
        }
        return 0;
    }

    if (strcmp(argv[1], "--csv-angles") == 0 || strcmp(argv[1], "--csv-shift") == 0) {
        int shift_mode = strcmp(argv[1], "--csv-shift") == 0;
        if (shift_mode)
            puts("angle_u32,angle_deg,unrounded_cos_err_ulp,rounded_cos_err_ulp,"
                 "unrounded_sin_err_ulp,rounded_sin_err_ulp,"
                 "unrounded_rad_err_ulp,rounded_rad_err_ulp");
        else
            puts("angle_u32,angle_deg,cos_q30,sin_q30,cos_f,sin_f,cos_err,sin_err,rad_err");

        for (uint32_t k = 0; k < 720; k++) {
            uint32_t a = (uint32_t)llround(((double)k / 720.0) * 4294967296.0);
            double rad = bam_to_rad(a);
            int32_t c = 0, s = 0;
            cordic_sincos(a, CORDIC_MAX_ITER, &c, &s);
            if (shift_mode) {
                int32_t uc = 0, us = 0;
                cordic_run(a, CORDIC_MAX_ITER, 0, &uc, &us);
                double rc = cos(rad) * Q30_SCALE, rs = sin(rad) * Q30_SCALE;
                printf("0x%08X,%.2f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",
                       a, (double)k * 0.5,
                       (double)uc - rc, (double)c - rc,
                       (double)us - rs, (double)s - rs,
                       hypot((double)uc, (double)us) - Q30_SCALE,
                       hypot((double)c, (double)s) - Q30_SCALE);
            } else {
                double cf = (double)c / Q30_SCALE, sf = (double)s / Q30_SCALE;
                printf("0x%08X,%.2f,%d,%d,%.10f,%.10f,%.10e,%.10e,%.10e\n",
                       a, (double)k * 0.5, c, s, cf, sf,
                       fabs(cf - cos(rad)), fabs(sf - sin(rad)),
                       fabs(hypot(cf, sf) - 1.0));
            }
        }
        return 0;
    }

    if (strcmp(argv[1], "--csv-iter") == 0 && argc == 3) {
        char *end = NULL;
        unsigned long parsed = strtoul(argv[2], &end, 0);
        if (end == argv[2] || *end != '\0' || parsed > 0xFFFFFFFFul) {
            fprintf(stderr, "invalid angle: %s\n", argv[2]);
            return 2;
        }
        uint32_t a = (uint32_t)parsed;
        double rad = bam_to_rad(a);
        double rc = cos(rad), rs = sin(rad);
        puts("N,cos_q30,sin_q30,cos_f,sin_f,cos_err,sin_err,rad_err");
        for (int n = 0; n <= CORDIC_MAX_ITER; n++) {
            int32_t c = 0, s = 0;
            cordic_sincos(a, n, &c, &s);
            double cf = (double)c / Q30_SCALE, sf = (double)s / Q30_SCALE;
            printf("%d,%d,%d,%.10f,%.10f,%.10e,%.10e,%.10e\n",
                   n, c, s, cf, sf,
                   fabs(cf - rc), fabs(sf - rs), fabs(hypot(cf, sf) - 1.0));
        }
        return 0;
    }

    fprintf(stderr, "usage: %s [--verify | --csv-sweep | --csv-angles | --csv-shift | --csv-iter <angle>]\n", argv[0]);
    return 2;
}

#endif
