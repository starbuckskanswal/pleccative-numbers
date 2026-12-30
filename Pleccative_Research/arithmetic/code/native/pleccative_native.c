/* Independent, checked C11 implementation. No third-party code or compiler extensions. */
#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#if defined(_WIN32)
#define API __declspec(dllexport)
#else
#define API
#endif
/* Status: 0 OK, 1 invalid word/width, 2 arithmetic overflow, 3 allocation failure. */
static int valid(uint64_t w, unsigned shift, uint64_t mask) {
    return (w >> shift) < 3 && (w == 0 || (w & mask) != 0);
}
static int comb(uint64_t a, uint64_t b, unsigned shift, uint64_t mask, uint64_t *out) {
    uint64_t x = a & mask, y = b & mask;
    if (!valid(a, shift, mask) || !valid(b, shift, mask)) return 1;
    if (!a || !b) { *out = a | b; return 0; }
    if ((a >> shift) == (b >> shift)) {
        if (x > mask - y) return 2;
        *out = (a & ~mask) | (x+y);
    } else if (x > y) *out = (a & ~mask) | (x-y);
    else if (y > x) *out = (b & ~mask) | (y-x);
    else *out = 0;
    return 0;
}
API int plec_combine(unsigned bits, uint64_t a, uint64_t b, uint64_t *out) {
    if (bits != 8 && bits != 16 && bits != 32 && bits != 64) return 1;
    return comb(a, b, bits-2, (UINT64_C(1) << (bits-2))-1, out);
}
#define SHIFT 30
#define MASK UINT64_C(0x3fffffff)
API int plec_left(const uint32_t *a, size_t n, uint32_t *out) {
    uint64_t acc = 0;
    for (size_t i=0; i<n; ++i) {
        int rc = comb(acc, a[i], SHIFT, MASK, &acc);
        if (rc) return rc;
    }
    *out = (uint32_t)acc;
    return 0;
}
API int plec_totals(const uint32_t *a, size_t n, uint64_t *out) {
    out[0] = out[1] = out[2] = 0;
    for (size_t i=0; i<n; ++i) {
        uint64_t w = a[i], m = w & MASK;
        unsigned ray = (unsigned)(w >> SHIFT);
        if (!valid(w, SHIFT, MASK)) return 1;
        if (UINT64_MAX-out[ray] < m) return 2;
        out[ray] += m;
    }
    return 0;
}
/* Copy blocks into temporary scratch, reduce in place, carry an odd tail.
   Each block is independent; padding with zero gives the same canonical tree. */
API int plec_blocks(const uint32_t *a, size_t n, size_t block, uint32_t *out) {
    if (!block || (block & (block-1))) return 1;
    if (!n) return 0;
    size_t cap = n < block ? n : block;
    if (cap > SIZE_MAX/sizeof(uint32_t)) return 3;
    uint32_t *scratch = malloc(cap*sizeof(uint32_t));
    if (!scratch) return 3;
    int status = 0;
    size_t lo = 0, idx = 0;
    while (lo < n) {
        size_t count = n-lo < block ? n-lo : block;
        memcpy(scratch, a+lo, count*sizeof(uint32_t));
        for (size_t i=0; i<count; ++i) {
            if (!valid(scratch[i], SHIFT, MASK)) { status=1; goto done; }
        }
        size_t level = count;
        while (level > 1) {
            size_t pairs = level/2;
            for (size_t i=0; i<pairs; ++i) {
                uint64_t w;
                status = comb(scratch[2*i], scratch[2*i+1], SHIFT, MASK, &w);
                if (status) goto done;
                scratch[i] = (uint32_t)w;
            }
            if (level % 2) scratch[pairs] = scratch[level-1];
            level = pairs + level%2;
        }
        out[idx++] = scratch[0];
        lo += count;
    }
done:
    free(scratch);
    return status;
}
