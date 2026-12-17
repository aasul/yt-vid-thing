// Fixed-point CORDIC sin/cos: Q2.30 int32_t outputs, 32-bit BAM angle input.
// v02-k-scaled: initial vector pre-scaled by K_Q30; no quadrant fold yet.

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

    if (out_cos) *out_cos = x;
    if (out_sin) *out_sin = y;
}

#ifdef CORDIC_TEST

#include <math.h>
#include <stdio.h>
#include <string.h>

#define Q30_SCALE 1073741824.0
#define TAU       6.28318530717958647692

static uint32_t deg_to_bam(double deg) {
    double t = fmod(deg, 360.0) / 360.0;
    if (t < 0.0) t += 1.0;
    return (uint32_t)llround(t * 4294967296.0);
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--csv-gain") == 0) {
        uint32_t a = deg_to_bam(30.0);
        puts("N,x_q30,y_q30,radius,rad_err");
        for (int n = 0; n <= CORDIC_MAX_ITER; n++) {
            int32_t c = 0, s = 0;
            cordic_sincos(a, n, &c, &s);
            double r = hypot((double)c / Q30_SCALE, (double)s / Q30_SCALE);
            printf("%d,%d,%d,%.10f,%.10e\n", n, c, s, r, fabs(r - 1.0));
        }
        return 0;
    }

    if (argc == 2 && strcmp(argv[1], "--csv-angles") == 0) {
        puts("angle_deg,cos_f,sin_f,radius,cos_err,sin_err");
        for (int deg = -180; deg <= 180; deg++) {
            uint32_t a = deg_to_bam((double)deg);
            double rad = (double)a * (TAU / 4294967296.0);
            int32_t c = 0, s = 0;
            cordic_sincos(a, CORDIC_MAX_ITER, &c, &s);
            double cf = (double)c / Q30_SCALE, sf = (double)s / Q30_SCALE;
            printf("%d,%.10f,%.10f,%.10f,%.10e,%.10e\n",
                   deg, cf, sf, hypot(cf, sf), fabs(cf - cos(rad)), fabs(sf - sin(rad)));
        }
        return 0;
    }

    double max_rad = 0.0, max_val = 0.0;
    for (int deg = -90; deg <= 90; deg++) {
        uint32_t a = deg_to_bam((double)deg);
        double rad = (double)a * (TAU / 4294967296.0);
        int32_t c = 0, s = 0;
        cordic_sincos(a, CORDIC_MAX_ITER, &c, &s);
        double cf = (double)c / Q30_SCALE, sf = (double)s / Q30_SCALE;
        max_rad = fmax(max_rad, fabs(hypot(cf, sf) - 1.0));
        max_val = fmax(max_val, fmax(fabs(cf - cos(rad)), fabs(sf - sin(rad))));
    }

    if (max_rad > 5e-8 || max_val > 5e-8) {
        fprintf(stderr, "FAIL: [-90,+90] max_rad=%.3e max_val=%.3e\n", max_rad, max_val);
        return 1;
    }
    printf("v02-k-scaled: [-90,+90] deg max_rad=%.3e max_val=%.3e\n", max_rad, max_val);
    return 0;
}

#endif
