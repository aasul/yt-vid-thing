// Fixed-point CORDIC sin/cos: Q2.30 int32_t outputs, 32-bit BAM angle input.
// v04-shift-bug: unrounded solver with shift-rounding bias and (-1 >> i) stall diagnostics.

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
    cordic_run(angle, iterations, 0, out_cos, out_sin);
}

#ifdef CORDIC_TEST

#include <math.h>
#include <stdio.h>
#include <string.h>

#define Q30_SCALE 1073741824.0
#define TAU       6.28318530717958647692
#define N_SAMPLES 65536u

static double bam_to_rad(uint32_t a) {
    return (double)a * (TAU / 4294967296.0);
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--csv-stall") == 0) {
        puts("shift,neg1_arith_shift,neg1_round_shift");
        for (int i = 0; i < CORDIC_MAX_ITER; i++)
            printf("%d,%d,%d\n", i, (int32_t)-1 >> i, rshift_round(-1, i));
        return 0;
    }

    if (argc == 2 && strcmp(argv[1], "--csv-shift") == 0) {
        puts("angle_u32,angle_deg,unrounded_cos_err_ulp,rounded_cos_err_ulp,"
             "unrounded_sin_err_ulp,rounded_sin_err_ulp,"
             "unrounded_rad_err_ulp,rounded_rad_err_ulp");
        for (uint32_t k = 0; k < 720; k++) {
            uint32_t a = (uint32_t)llround(((double)k / 720.0) * 4294967296.0);
            double rad = bam_to_rad(a);
            double rc = cos(rad) * Q30_SCALE, rs = sin(rad) * Q30_SCALE;
            int32_t uc = 0, us = 0, nc = 0, ns = 0;
            cordic_run(a, CORDIC_MAX_ITER, 0, &uc, &us);
            cordic_run(a, CORDIC_MAX_ITER, 1, &nc, &ns);
            printf("0x%08X,%.2f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",
                   a, (double)k * 0.5,
                   (double)uc - rc, (double)nc - rc,
                   (double)us - rs, (double)ns - rs,
                   hypot((double)uc, (double)us) - Q30_SCALE,
                   hypot((double)nc, (double)ns) - Q30_SCALE);
        }
        return 0;
    }

    for (int i = 1; i < CORDIC_MAX_ITER; i++) {
        if (((int32_t)-1 >> i) != -1 || rshift_round(-1, i) != 0) {
            fprintf(stderr, "FAIL: shift check at i=%d\n", i);
            return 1;
        }
    }

    double u_val = 0, r_val = 0, u_rad = 0, r_rad = 0;
    double u_rad_sum = 0, r_rad_sum = 0;
    for (uint32_t k = 0; k < N_SAMPLES; k++) {
        uint32_t a = k << 16;
        double rad = bam_to_rad(a);
        double rc = cos(rad), rs = sin(rad);
        int32_t uc = 0, us = 0, nc = 0, ns = 0;
        cordic_run(a, CORDIC_MAX_ITER, 0, &uc, &us);
        cordic_run(a, CORDIC_MAX_ITER, 1, &nc, &ns);

        double ucf = (double)uc / Q30_SCALE, usf = (double)us / Q30_SCALE;
        double ncf = (double)nc / Q30_SCALE, nsf = (double)ns / Q30_SCALE;
        double ur = hypot(ucf, usf) - 1.0;
        double nr = hypot(ncf, nsf) - 1.0;

        u_val = fmax(u_val, fmax(fabs(ucf - rc), fabs(usf - rs)));
        r_val = fmax(r_val, fmax(fabs(ncf - rc), fabs(nsf - rs)));
        u_rad = fmax(u_rad, fabs(ur));
        r_rad = fmax(r_rad, fabs(nr));
        u_rad_sum += ur * Q30_SCALE;
        r_rad_sum += nr * Q30_SCALE;
    }

    printf("stall check: (-1 >> 1..29) == -1, rshift_round(-1, 1..29) == 0\n");
    printf("unrounded: val=%.3e (%.2f ULP)  rad=%.3e (%.2f ULP)  mean_rad=%+.3f ULP\n",
           u_val, u_val * Q30_SCALE, u_rad, u_rad * Q30_SCALE, u_rad_sum / (double)N_SAMPLES);
    printf("rounded:   val=%.3e (%.2f ULP)  rad=%.3e (%.2f ULP)  mean_rad=%+.3f ULP\n",
           r_val, r_val * Q30_SCALE, r_rad, r_rad * Q30_SCALE, r_rad_sum / (double)N_SAMPLES);
    if (r_val >= u_val || r_rad >= u_rad) {
        fprintf(stderr, "FAIL: rounded did not beat unrounded\n");
        return 1;
    }
    return 0;
}

#endif
