#include <stdint.h>
#include <stddef.h>

/* Exact ceiling recurrence. Return 1 on overflow so Python can retry with
   arbitrary-precision integers from the unmodified input lists. */
int sweep_steps(uint64_t *up, uint64_t *down, size_t size,
                const size_t *jumps, size_t count, uint64_t den, uint64_t scale) {
    for (size_t s = 0; s < count; ++s) {
        size_t jump = jumps[s];
        for (size_t i = size; i-- > 0;) {
            size_t j = i + jump;
            __uint128_t u = up[i], d = down[i];
            __uint128_t child = j < size ? down[j] : scale;
            u += (u + child + den - 1) / den;
            if (u > UINT64_MAX) return 1;
            up[i] = (uint64_t)u;
            if (j < size) d += (d + up[j] + den - 1) / den;
            down[i] = j < size && d < scale ? (uint64_t)d : scale;
        }
    }
    return 0;
}
