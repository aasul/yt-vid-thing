// Fixed-point CORDIC sin/cos: Q2.30 int32_t outputs, 32-bit BAM angle input.
// v01-naive-no-k: unscaled (1, 0) start, no quadrant fold, unrounded shifts.

#include <stdint.h>

// 2^32 is a circle now

_Static_assert((int32_t)0xFFFFFFFFu == -1, "need two's complement");
_Static_assert(((int32_t)-1 >> 1) == -1, "need arithmetic right shift");

// Q2.30 unity; unscaled gain A_inf ~= 1.64676 fits inside int32_t's [-2, 2) range.
#define CORDIC_ONE      ((int32_t)(1u << 30))
#define CORDIC_MAX_ITER 30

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

    int32_t x = CORDIC_ONE;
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

    if (out_cos) *out_cos = x;
    if (out_sin) *out_sin = y;
}

#ifdef CORDIC_TEST

#include <math.h>
#include <stdio.h>
#include <string.h>

#define Q30_SCALE 1073741824.0
#define PI_D      3.14159265358979323846

static uint32_t deg_to_bam(double deg) {
    double t = fmod(deg, 360.0) / 360.0;
    if (t < 0.0) t += 1.0;
    return (uint32_t)llround(t * 4294967296.0);
}

static double expected_gain(int n) {
    double g = 1.0;
    for (int i = 0; i < n; i++) g *= hypot(1.0, ldexp(1.0, -i));
    return g;
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--csv-gain") == 0) {
        uint32_t a = deg_to_bam(30.0);
        puts("N,x_q30,y_q30,radius,expected_gain");
        for (int n = 0; n <= CORDIC_MAX_ITER; n++) {
            int32_t c = 0, s = 0;
            cordic_sincos(a, n, &c, &s);
            double r = hypot((double)c / Q30_SCALE, (double)s / Q30_SCALE);
            printf("%d,%d,%d,%.10f,%.10f\n", n, c, s, r, expected_gain(n));
        }
        return 0;
    }

    if (argc == 2 && strcmp(argv[1], "--csv-angles") == 0) {
        puts("angle_deg,cos_f,sin_f,radius,ref_cos,ref_sin,angle_err_deg");
        for (int deg = 0; deg <= 180; deg++) {
            int32_t c = 0, s = 0;
            cordic_sincos(deg_to_bam((double)deg), CORDIC_MAX_ITER, &c, &s);
            double cf = (double)c / Q30_SCALE, sf = (double)s / Q30_SCALE;
            double rad = (double)deg * PI_D / 180.0;
            double got = atan2(sf, cf) * 180.0 / PI_D;
            printf("%d,%.10f,%.10f,%.10f,%.10f,%.10f,%.6f\n",
                   deg, cf, sf, hypot(cf, sf), cos(rad), sin(rad), got - (double)deg);
        }
        return 0;
    }

    double a30 = expected_gain(CORDIC_MAX_ITER);
    int32_t c = 0, s = 0;
    cordic_sincos(deg_to_bam(30.0), CORDIC_MAX_ITER, &c, &s);
    double r30 = hypot((double)c / Q30_SCALE, (double)s / Q30_SCALE);
    if (fabs(r30 - a30) > 1e-6) {
        fprintf(stderr, "FAIL: r30=%.10f expected=%.10f\n", r30, a30);
        return 1;
    }

    cordic_sincos(deg_to_bam(120.0), CORDIC_MAX_ITER, &c, &s);
    double got120 = atan2((double)s, (double)c) * 180.0 / PI_D;
    if (fabs(got120 - 120.0) < 15.0) {
        fprintf(stderr, "FAIL: expected saturation at 120 deg, got %.4f\n", got120);
        return 1;
    }

    printf("v01-naive-no-k: 30 deg radius=%.10f (A_30=%.10f), 120 deg saturates at %.4f deg\n",
           r30, a30, got120);
    return 0;
}

#endif
