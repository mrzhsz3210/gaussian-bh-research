#pragma once
#ifdef NDEBUG
#error "This calculation requires live assertions."
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace bound {
using std::max;
using std::min;
using I = int64_t;
using W = __int128_t;
constexpr int R = 34, A = 1 << 15, Nmax = 1 << 18, L = 1 << 14, J = 1 << 12;
constexpr I P = I(1) << R, H = 1 << 16, ONE = 140 * H;
constexpr I Den = I(1) << 60;

static_assert(std::endian::native == std::endian::little && sizeof(W) == 16);
inline I down(W x) {
    assert((x >> R) <= INT64_MAX && (x >> R) >= INT64_MIN);
    return I(x >> R);
}
inline I up(W x) { return -down(-x); }
inline W upper_div(W x, I n) {
    assert(n > 0);
    return x > 0 ? 1 + (x - 1) / n : x / n;
}
struct Iv {
    I l, h;
};
constexpr Iv unit{P, P}, zero{0, 0};
inline Iv around(I v) { return {v - 1, v + 1}; }
inline Iv operator+(Iv x, Iv y) { return {x.l + y.l, x.h + y.h}; }
inline Iv operator-(Iv x, Iv y) { return {x.l - y.h, x.h - y.l}; }
inline Iv operator-(Iv x) { return {-x.h, -x.l}; }
inline Iv operator*(I a, Iv x) { return a < 0 ? Iv{a * x.h, a * x.l} : Iv{a * x.l, a * x.h}; }
inline Iv operator*(Iv x, Iv y) {
    W a = W(x.l) * y.l, b = W(x.l) * y.h, c = W(x.h) * y.l, d = W(x.h) * y.h;
    return {down(min(min(a, b), min(c, d))), up(max(max(a, b), max(c, d)))};
}
inline Iv positive(Iv a) { return {max(I(0), a.l), max(I(0), a.h)}; }
inline Iv sq(Iv a) {
    W i = W(a.l) * a.l, j = W(a.h) * a.h;
    return {a.l <= 0 && a.h >= 0 ? 0 : down(min(i, j)), up(max(i, j))};
}
inline Iv power(Iv a, int k) {
    assert(a.l >= 0 && k >= 0);
    if (!k)
        return unit;
    if (k == 1)
        return a;
    if (k % 2)
        return a * power(a, k - 1);
    return sq(power(a, k / 2));
}
inline I isqrt(W a) {
    assert(a >= 0 && a <= (W(1) << 94));
    if (!a)
        return 0;
    I x = I(std::sqrt(double(a)));
    while (W(x) * x > a)
        --x;
    while (W(x + 1) * (x + 1) <= a)
        ++x;
    assert(W(x) * x <= a && W(x + 1) * (x + 1) > a);
    return x;
}
inline Iv root(Iv a) { return {isqrt(W(max(I(0), a.l)) * P), isqrt(W(max(I(0), a.h)) * P) + 1}; }
struct Sum {
    W l, h;
};
inline void add(Sum &s, I coefficient, Iv x) {
    s.l += W(coefficient) * (coefficient < 0 ? x.h : x.l);
    s.h += W(coefficient) * (coefficient < 0 ? x.l : x.h);
}
inline W upper_mul(I coefficient, Iv x) { return W(coefficient) * (coefficient < 0 ? x.l : x.h); }
inline Iv rescale(Sum s) { return {down(s.l), up(s.h)}; }
inline std::string digits(W x) {
    if (x < 0)
        return "-" + digits(-x);
    std::string out;
    do {
        out += char('0' + x % 10);
        x /= 10;
    } while (x);
    std::reverse(out.begin(), out.end());
    return out;
}
template <typename T> void read(std::ifstream &f, T &out) {
    f.read(reinterpret_cast<char *>(&out), sizeof(out));
    assert(f);
}
inline void done(std::ifstream &f) { assert(f.peek() == std::char_traits<char>::eof()); }

inline I pi, sines[A + 1], denom[2 * Nmax + 1], expo[32 * J + 1], normal[8 * L + 1];
inline void common(const std::string &file) {
    std::ifstream f(file, std::ios::binary);
    I header[6];
    read(f, header);
    assert(header[0] == P && header[1] == H && header[2] == A && header[3] == Nmax &&
           header[4] == L && header[5] == J);
    read(f, pi);
    read(f, sines);
    read(f, denom);
    read(f, expo);
    read(f, normal);
    done(f);
    assert(sines[0] == 0 && sines[A / 2] == P && pi > 3 * P && pi < 4 * P);
    assert(denom[0] == 0 && denom[2 * Nmax] == 2 * Den);
    assert(expo[0] == 70 * P && expo[32 * J] == 0 && normal[0] == P / 2 && normal[8 * L] == P);
}
inline I cosine(int t) {
    assert(0 <= t && t <= A);
    return t > A / 2 ? -sines[t - A / 2] : sines[A / 2 - t];
}
inline Iv cos_range(int l, int r) { return {cosine(r) - 1, cosine(l) + 1}; }
inline Iv sin_range(int l, int r) {
    l = max(0, l);
    r = min(A, r);
    assert(l <= r);
    return {max(I(0), min(sines[l], sines[r]) - 1),
            l <= A / 2 && r >= A / 2 ? P : max(sines[l], sines[r]) + 1};
}
// Lower bound of Phi(n / s) for any positive s in sd. Only integer tests
// determine this value. The table argument has 26 fractional bits.
inline I lower(I n, Iv sd) {
    constexpr I B = 1 << 26, S = B / L;
    static_assert(8 * (P / 2) * B == (I(1) << 62));
    I v = n < 0 ? sd.l : sd.h;
    if (v <= 0)
        return 0;
    if (n >= 8 * v)
        return P - 1;
    if (n <= -8 * v)
        return 0;
    I a;
    if (v <= P)
        a = n >= 0 ? (n * B) / v : (((-n) * B - 1) / v + 1);
    else
        a = n >= 0 ? I((W(n) * B) / v) : I((-W(n) * B + v - 1) / v);
    int k = int(a / S);
    if (k >= 8 * L)
        return n < 0 ? 0 : P - 1;
    I r = a % S, f = normal[k], g = normal[k + 1];
    I h = f + ((g - f) * r) / S;
    return n < 0 ? max(I(0), P - h - 5) : max(I(0), h - 5);
}
inline I mag(Iv a) { return max(std::abs(a.l), std::abs(a.h)); }
inline Iv phi(Iv n, Iv sd) { return {lower(n.l, sd), P - lower(-n.h, sd)}; }

// Input a,b enclose (z_i +/- z_j)^2 / 4 at scale 2^56 within one
// unit. A zero means an exact algebraic equality.
struct Seed {
    I a, b, n, err;
};
static_assert(sizeof(Seed) == 4 * sizeof(I));
inline I ratio(I top, I bottom) {
    if (!top)
        return 0;
    if (bottom <= 0)
        return 32 * P;
    W num = W(top) * (16 * P);
    if (num >= W(bottom) * (32 * P))
        return 32 * P;
    return I(num / bottom);
}
inline I exponential(I z) {
    if (z >= 32 * P)
        return 0;
    constexpr I S = P / J;
    I weight = expo[z / S], r = z % S;
    I quadratic = P - r + ((r * r) >> (R + 1));
    return down(W(weight) * quadratic);
}
// The same formula also bounds an entire angular grid cell [l,r].
inline Iv weight(const Seed &e, int l, int r) {
    I left = denom[l], right = denom[r];
    I high = (e.a ? 1 + ratio(e.a + 1, 2 * Den - right - 1) : 0) +
             (e.b ? 1 + ratio(e.b + 1, left - 1) : 0);
    I low =
        (e.a ? ratio(e.a - 1, 2 * Den - left + 1) : 0) + (e.b ? ratio(e.b - 1, right + 1) : 0);
    return {max(I(0), exponential(high) - 144), exponential(low) + 144};
}
struct Pair {
    I C[A + 1], err;
    Iv w[A];
    void make(const Seed &e, I first) {
        assert((e.a == 0 || e.a > 1) && (e.b == 0 || e.b > 1) && e.a < (I(1) << 62) &&
               e.b < (I(1) << 62));
        assert(e.n >= A && e.n <= Nmax && Nmax % e.n == 0 && e.n % A == 0 && e.err >= 0);
        int n = int(e.n), d = Nmax / n;
        I hi = 0, lo = 0;
        C[0] = first;
        for (int i = 0; i < A; ++i) {
            constexpr int m = 2 * Nmax / A;
            w[i] = weight(e, i * m, (i + 1) * m);
            for (int j = i * m + d; j < (i + 1) * m; j += 2 * d) {
                Iv val = weight(e, j, j);
                lo += val.l;
                hi += val.h;
            }
            C[i + 1] = first - lo / n;
        }
        err = e.err + (hi - lo + n - 1) / n + 1;
        assert(err > 0 && err < P);
    }
    Iv at(int k) const { return {C[k] - err, C[k] + err}; }
    Iv slope(int start, int end) const {
        Iv out = w[start];
        for (int i = start + 1; i < end; ++i) {
            out.l = min(out.l, w[i].l);
            out.h = max(out.h, w[i].h);
        }
        return out;
    }
};
struct Knot {
    I tick, z;
    Seed seeds[7];
};
static_assert(sizeof(Knot) == (2 + 4 * 7) * sizeof(I));
inline I thresholds[7];
inline std::vector<Knot> knots;
inline Pair truth[28], signal[7];
inline Pair &pair_table(int i, int j) {
    if (i > j)
        std::swap(i, j);
    return truth[7 * i - i * (i + 1) / 2 + j];
}
inline void sections(const std::string &path) {
    std::ifstream f(path, std::ios::binary);
    I h[3];
    read(f, h);
    assert(h[0] == P && h[1] == H && h[2] >= 0 && h[2] <= ONE);
    read(f, thresholds);
    for (I z : thresholds)
        assert(-3 * P < z && z < -P);
    for (int i = 0; i < 7; ++i)
        for (int j = i; j < 7; ++j) {
            Seed e;
            read(f, e);
            pair_table(i, j).make(e, (i + 1) * P);
        }
    knots.resize(h[2]);
    I previous = 0;
    for (auto &k : knots) {
        read(f, k);
        assert(k.tick > previous && k.tick < ONE && -6 * P < k.z && k.z < 6 * P);
        previous = k.tick;
    }
    done(f);
}
inline void set_knot(const Knot &k) {
    for (int i = 0; i < 7; ++i)
        signal[i].make(k.seeds[i], min((i + 1) * P, k.tick * (P / H)));
}
} // namespace bound
