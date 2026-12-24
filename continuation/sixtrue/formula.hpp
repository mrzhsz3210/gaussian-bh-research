#pragma once
#include "numbers.hpp"
namespace bound {
constexpr I Scale = (I(1) << 18) * 798;
constexpr int Powers[] = {1, 2, 4};
struct EdgePrice {
    I offset[2], coeff[2][7][7];
};
struct Price {
    int n, cut, key;
    I lo, hi, target;
    I psd[3], transfer[3][33], offset[2];
    EdgePrice edges[3]{};
    I trip[7][7][7]{};
    int d[3];
    bool gate() const { return key > 0; }
    void load(std::ifstream &in) {
        auto get = [&]() {
            I v;
            in >> v;
            assert(in && v > -(I(1) << 32) && v < (I(1) << 32));
            return v;
        };
        in >> n >> cut >> key;
        assert(in && n == 6 && cut == 6 && key >= 0 && key <= 2);
        lo = get();
        hi = get();
        target = get();
        assert((!gate() && lo == 0 && hi == 0) || (gate() && lo >= 0 && lo < hi && hi <= ONE));
        for (I &v : psd) {
            v = get();
            assert(v >= 0 && (gate() || !v));
        }
        for (auto &line : transfer)
            for (auto &v : line)
                v = get();
        for (I &v : offset)
            v = get();
        d[0] = d[2] = 7;
        d[1] = gate() ? 1 : 7;
        for (int e = 0; e < 3; e++) {
            auto &w = edges[e];
            for (I &v : w.offset)
                v = get();
            for (int s = 0; s < 2; s++)
                for (int i = 0; i < d[e]; i++)
                    for (int j = 0; j < d[(e + 1) % 3]; j++)
                        w.coeff[s][i][j] = get();
        }
        for (int i = 0; i < 7; i++)
            for (int j = 0; j < d[1]; j++)
                for (int k = 0; k < 7; k++)
                    trip[i][j][k] = get();
    }
    W value(int e, int t) const {
        constexpr int u = A / 32;
        auto p = transfer[e];
        int i = min(t / u, 31);
        return W(p[i]) * P + W(p[i + 1] - p[i]) * (t - i * u) * (P / u);
    }
    I decreasing(int e, int t) const {
        auto p = transfer[e];
        int i = t / (A / 32);
        return 32 * (p[i] - p[i + 1]);
    }
    const Pair &pair(int e, int i, int j) const {
        if (gate() && e != 2)
            return signal[e ? j : i];
        return pair_table(i, j);
    }
    I tri(int e, int i, int j, int k) const {
        return e == 0 ? trip[i][j][k] : (e == 1 ? trip[k][i][j] : trip[j][k][i]);
    }
};
struct Point {
    I tick, z, left, right, prev, next;
    I level() const { return tick * (P / H); }
    I len(int i) const { return i == 0 ? tick - left : right - tick; }
    I other(int i) const { return i == 0 ? prev : next; }
    I coord(int i) const { return i == 0 ? left : right; }
};
struct Band {
    int l, r, mid;
    Iv c, s, rise;
    bool negative;
    Band(int start, int width)
        : l(start), r(l + width), mid(l + width / 2), c(cos_range(l, r)), s(sin_range(l, r)),
          rise(around(pi) * s), negative(l >= A / 2) {
        assert(width % 2 == 0 && r <= A && !(l < A / 2 && r > A / 2));
    }
    W error(Sum slope, int center) const {
        assert(l <= center && center <= r);
        return upper_div(max({W(0), slope.h * (center - l), -slope.l * (r - center)}), A);
    }
};
// A,B,C are cyclic angular edges. Condition on endpoints of A.
struct Conditional {
    Iv sd;
    Iv ca, cb, cc, cf, cu, cv;
    I ra, rb, rc;
    static std::pair<Iv, I> split(Iv s) {
        I k = (s.l + s.h) / 2;
        return {{k, k}, max(s.h - k, k - s.l)};
    }
    Conditional(const Band &a, const Band &b, const Band &c) {
        auto aa = split(a.c), bb = split(b.c), dd = split(c.c);
        ca = aa.first;
        ra = aa.second;
        cb = bb.first;
        rb = bb.second;
        cc = dd.first;
        rc = dd.second;
        cf = unit - sq(ca);
        cu = cc - ca * cb;
        cv = cb - ca * cc;
        auto piece = [](int l, int r) {
            assert(l % 2 == 0 && r % 2 == 0);
            return sin_range(l / 2, r / 2);
        };
        auto x = piece(a.l + b.l + c.l, a.r + b.r + c.r);
        auto y = piece(-a.r + b.l + c.l, -a.l + b.r + c.r);
        auto z = piece(a.l - b.r + c.l, a.r - b.l + c.r);
        auto t = piece(a.l + b.l - c.r, a.r + b.r - c.l);
        Iv det = 4 * (x * y * z * t);
        I l = ra + rb + rc;
        I error = up(2 * (W(mag(ca - cb * cc)) * ra + W(mag(cv)) * rb + W(mag(cu)) * rc) +
                     W(l) * l + up(2 * W(ra) * rb * rc));
        auto range = cf * (unit - sq(cb)) - sq(cu) + Iv{-error, error};
        det.l = max({det.l, range.l, I(0)});
        det.h = min({det.h, range.h, P});
        assert(det.l <= det.h);
        sd = a.s * root(det);
    }
    Iv probability(Iv x, Iv y, Iv z) const {
        Iv center = cf * z - cu * x - cv * y;
        I rad = up(W(mag(cb * x + cc * y - 2 * (ca * z))) * ra + W(mag(ca * x - y)) * rb +
                   W(mag(ca * y - x)) * rc +
                   W(ra) * up(W(mag(z)) * ra + W(mag(x)) * rb + W(mag(y)) * rc));
        return phi(center + Iv{-rad, rad}, sd);
    }
};
struct Square {
    // Residual Gram bound and derivatives with respect to a decreasing angle.
    static W value(const Price &p, I a, I b, I c) {
        W result = 0;
        Iv x = positive(around(a)), y = positive(around(b)), z = around(c);
        for (int k = 0; k < 3; k++)
            if (p.psd[k]) {
                int t = Powers[k];
                Iv u = power(x, t), v = power(y, t);
                Iv diag = sq(u) * (unit - sq(x)) + sq(v) * (unit - sq(y));
                Iv off = (p.n - 1) * (u * v * (z - x * y));
                result += W(p.psd[k]) * (I(upper_div(diag.h, 2)) + off.h);
            }
        return result;
    }
    static void derivative(Sum &g, const Price &p, const Band &a, const Band &b, const Band &c,
                           int e) {
        if (!p.gate())
            return;
        if (e != 2 && a.negative)
            return;
        Iv x = positive(e == 2 ? b.c : a.c);
        Iv y = positive(e == 0 ? b.c : c.c);
        Iv z = e == 0 ? c.c : b.c;
        for (int k = 0; k < 3; k++)
            if (p.psd[k]) {
                int t = Powers[k];
                Iv dy = power(y, t);
                Iv deriv;
                if (e == 2)
                    deriv = (p.n - 1) * (power(x, t) * dy);
                else {
                    deriv = power(x, 2 * t - 1) * (t * unit - (t + 1) * sq(x)) +
                            (p.n - 1) * (power(x, t - 1) * dy * (t * z - (t + 1) * (x * y)));
                }
                add(g, p.psd[k], deriv * a.rise);
            }
    }
};
struct Side {
    const Band &b;
    Iv w[7][7];
    W w0[2]{};
    Side(const Price &p, const Point &node, int e, const Band &q) : b(q) {
        int h = (e + 1) % 3;
        const auto &edge = p.edges[e];
        for (int i = 0; i < p.d[e]; i++)
            for (int j = 0; j < p.d[h]; j++) {
                const auto &law = p.pair(e, i, j);
                w[i][j] = law.slope(q.l, q.r);
                for (int s = 0; s < 2; ++s) {
                    int t = s ? q.l : q.mid;
                    w0[s] += upper_mul(edge.coeff[q.negative][i][j], law.at(t));
                }
            }
        for (int s = 0; s < 2; s++) {
            w0[s] += p.value(e, s ? q.l : q.mid);
            if (q.negative)
                w0[s] += W(edge.offset[0]) * P + W(edge.offset[1]) * node.level();
        }
    }
    W center(const Price &p, const Point &node, int e, int t) const {
        if (t == b.mid)
            return w0[0];
        if (t == b.l)
            return w0[1];
        assert(t == b.r);
        auto &edge = p.edges[e];
        W result = p.value(e, t);
        if (b.negative)
            result += W(edge.offset[0]) * P + W(edge.offset[1]) * node.level();
        for (int i = 0; i < p.d[e]; ++i)
            for (int j = 0; j < p.d[(e + 1) % 3]; ++j)
                result += upper_mul(edge.coeff[b.negative][i][j], p.pair(e, i, j).at(t));
        return result;
    }
};
struct Local {
    const Price &p;
    const Point &node;
    const Side *sides[3];
    Iv z(int a, int i) const { return around(p.gate() && a == 1 ? node.z : thresholds[i]); }
    W movement(int e, int center) const {
        auto &side = *sides[e];
        int b = (e + 1) % 3, c = (e + 2) % 3;
        auto &u = side.b;
        auto &v = sides[b]->b;
        auto &t = sides[c]->b;
        Conditional cond(u, v, t);
        I move = p.decreasing(e, u.l);
        Sum slope{W(move) * P, W(move) * P};
        Square::derivative(slope, p, u, v, t, e);
        Iv first[7], second[7], third[7];
        Iv bx[7], cy[7], az[7], ax[7], ay[7], X[7], Y[7], Z[7];
        for (int i = 0; i < p.d[e]; ++i) {
            X[i] = z(e, i);
            first[i] = cond.cu * X[i];
            bx[i] = cond.cb * X[i];
            ax[i] = cond.ca * X[i];
        }
        for (int j = 0; j < p.d[b]; ++j) {
            Y[j] = z(b, j);
            second[j] = cond.cv * Y[j];
            cy[j] = cond.cc * Y[j];
            ay[j] = cond.ca * Y[j];
        }
        for (int k = 0; k < p.d[c]; ++k) {
            Z[k] = z(c, k);
            third[k] = cond.cf * Z[k];
            az[k] = 2 * (cond.ca * Z[k]);
        }
        for (int i = 0; i < p.d[e]; ++i)
            for (int j = 0; j < p.d[b]; ++j) {
                Iv mean = first[i] + second[j], grad = bx[i] + cy[j];
                W linear = W(mag(ax[i] - Y[j])) * cond.rb + W(mag(ay[j] - X[i])) * cond.rc;
                W quadratic = W(mag(X[i])) * cond.rb + W(mag(Y[j])) * cond.rc;
                I coeff = p.edges[e].coeff[u.negative][i][j];
                Sum piece{W(coeff) * P, W(coeff) * P};
                for (int k = 0; k < p.d[c]; ++k) {
                    I q = p.tri(e, i, j, k);
                    if (q) {
                        I rad = up(linear + W(mag(grad - az[k])) * cond.ra +
                                   W(cond.ra) * up(quadratic + W(mag(Z[k])) * cond.ra));
                        add(piece, q, phi(third[k] - mean + Iv{-rad, rad}, cond.sd));
                    }
                }
                Iv w = side.w[i][j];
                slope.l += (piece.l * (piece.l < 0 ? w.h : w.l)) >> R;
                slope.h += -((-piece.h * (piece.h > 0 ? w.h : w.l)) >> R);
            }
        return u.error(slope, center);
    }
    W interpolation(int e) const {
        assert(e == 0 || e == 1);
        auto &a = sides[e]->b;
        auto &b = sides[(e + 1) % 3]->b;
        auto &c = sides[(e + 2) % 3]->b;
        Conditional cond(a, b, c);
        W penalty = 0;
        for (int d = 0; d < 2; d++) {
            I len = node.len(d);
            if (!len || node.coord(d) == 0 || node.coord(d) == ONE)
                continue;
            I y = node.other(d);
            Iv between{min(node.z, y) - 1, max(node.z, y) + 1};
            W amount = 0;
            for (int i = 0; i < 7; ++i) {
                auto at = [&](I z0) {
                    return phi(around(thresholds[i]) - a.c * around(z0), a.s);
                };
                Iv x = at(node.z), other = at(y);
                I cost = a.negative == bool(d) ? other.h - x.l : x.h - other.l;
                cost = max(I(0), cost);
                if (!cost)
                    continue;
                I init = p.edges[e].coeff[a.negative][e ? 0 : i][e ? i : 0];
                Sum inner{W(init) * P, W(init) * P};
                I top = init, low = init, v = init;
                for (int k = 6; k >= 0; k--) {
                    I delta = e ? p.trip[k][0][i] : p.trip[i][0][k];
                    v += delta;
                    top = max(top, v);
                    low = min(low, v);
                    if (delta)
                        add(inner, delta,
                            cond.probability(e ? between : around(thresholds[i]),
                                             e ? around(thresholds[i]) : between,
                                             around(thresholds[k])));
                }
                W maxjump = a.negative ? min(-W(low) * P, -inner.l) : min(W(top) * P, inner.h);
                if (maxjump > 0)
                    amount += -((-maxjump * cost) >> R);
            }
            penalty = max(penalty, upper_div(amount * len, 4 * H));
        }
        return penalty;
    }
    W ends() const {
        I d0 = node.left == 0 ? node.tick : 0;
        I d1 = node.right == ONE ? ONE - node.tick : 0;
        I length = max(d0, d1);
        if (!length)
            return 0;
        I largest = 0;
        for (int i = 0; i < 8; i++)
            for (int j = 0; j < 8; j++) {
                I v = p.offset[1];
                for (int e = 0; e < 2; e++) {
                    auto &edge = p.edges[e];
                    bool sign = sides[e]->b.negative;
                    if (sign)
                        v += edge.offset[1];
                    for (int k = e ? j : i; k < 7; ++k)
                        v += edge.coeff[sign][e ? 0 : k][e ? k : 0];
                }
                for (int a = i; a < 7; a++)
                    for (int b = j; b < 7; b++)
                        v += p.trip[a][0][b];
                largest = max(largest, std::abs(v));
            }
        return W(largest) * (P / H) * length;
    }
};
} // namespace bound
