// Fixed-point CORDIC sin/cos: Q2.30 int32_t outputs, 32-bit BAM angle input.
// v03-bam-fold: 1-branch BAM quadrant fold covering full [0, 360) deg.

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

void cordic_sincos(uint32_t angle, int iterations, int32_t *out_cos, int32_t *out_sin) {
    if (iterations < 0) iterations = 0;
    if (iterations > CORDIC_MAX_ITER) iterations = CORDIC_MAX_ITER;

    // Fold [90, 270) deg into [-90, +90) deg so z stays inside the ~99.88 deg reach.
    uint32_t negate = (angle + 0x40000000u) >> 31;
    if (negate) angle -= 0x80000000u;

    int32_t x = K_Q30;
    int32_t y = 0;
    int32_t z = (int32_t)angle;

    for (int i = 0; i < iterations; i++) {
        int32_t dx = y >> i;
        int32_t dy = x >> i;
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

#ifdef CORDIC_TEST

#include <math.h>
#include <stdio.h>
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

static double bam_to_rad(uint32_t a) {
    return (double)a * (TAU / 4294967296.0);
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--csv-angles") == 0) {
        puts("angle_u32,angle_deg,cos_f,sin_f,cos_err,sin_err,rad_err");
        for (uint32_t k = 0; k < 360; k++) {
            uint32_t a = (uint32_t)llround(((double)k / 360.0) * 4294967296.0);
            double rad = bam_to_rad(a);
            int32_t c = 0, s = 0;
            cordic_sincos(a, CORDIC_MAX_ITER, &c, &s);
            double cf = (double)c / Q30_SCALE, sf = (double)s / Q30_SCALE;
            printf("0x%08X,%u,%.10f,%.10f,%.10e,%.10e,%.10e\n",
                   a, k, cf, sf, fabs(cf - cos(rad)), fabs(sf - sin(rad)),
                   fabs(hypot(cf, sf) - 1.0));
        }
        return 0;
    }

    double max_err = 0.0, max_rad = 0.0;
    for (size_t i = 0; i < sizeof(boundary_angles) / sizeof(boundary_angles[0]); i++) {
        uint32_t a = boundary_angles[i];
        double rad = bam_to_rad(a);
        int32_t c = 0, s = 0;
        cordic_sincos(a, CORDIC_MAX_ITER, &c, &s);
        double cf = (double)c / Q30_SCALE, sf = (double)s / Q30_SCALE;
        double ce = fabs(cf - cos(rad)), se = fabs(sf - sin(rad));
        max_err = fmax(max_err, fmax(ce, se));
        max_rad = fmax(max_rad, fabs(hypot(cf, sf) - 1.0));
        printf("  0x%08X  cos=%+11d (%.3e)  sin=%+11d (%.3e)\n", a, c, ce, s, se);
    }

    for (uint32_t k = 0; k < 4096; k++) {
        uint32_t a = k << 20;
        double rad = bam_to_rad(a);
        int32_t c = 0, s = 0;
        cordic_sincos(a, CORDIC_MAX_ITER, &c, &s);
        double cf = (double)c / Q30_SCALE, sf = (double)s / Q30_SCALE;
        max_err = fmax(max_err, fmax(fabs(cf - cos(rad)), fabs(sf - sin(rad))));
        max_rad = fmax(max_rad, fabs(hypot(cf, sf) - 1.0));
    }

    if (max_err > 5e-8 || max_rad > 5e-8) {
        fprintf(stderr, "FAIL: max_err=%.3e max_rad=%.3e\n", max_err, max_rad);
        return 1;
    }
    printf("v03-bam-fold: full [0,360) deg max_err=%.3e max_rad=%.3e\n", max_err, max_rad);
    return 0;
}

#endif
