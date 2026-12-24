#include "formula.hpp"
#include <iomanip>
#include <sstream>

namespace bound {
// Start at the coplanar endpoint; move in decreasing angle between
// coordinates 2 and 0. The middle variable has one or seven thresholds.
struct Sweep {
    const Price &p;
    const Point &node;
    int x, y, limit, t;
    Iv u, v, base, top;
    W score{};
    Iv zi[7], zj[7];
    Sweep(const Price &price, const Point &knot, int x0, int y0)
        : p(price), node(knot), x(x0), y(y0), limit(min(x + y, 2 * A - x - y)), t(limit),
          u(around(cosine(x))), v(around(cosine(y))), base(around(cosine(t))),
          top(around(cosine(y - x))) {
        assert(x > 0 && y >= x && y < A);
        score = W(p.offset[0]) * P + W(p.offset[1]) * node.level();
        for (int i = 0; i < 7; i++)
            zi[i] = around(thresholds[i]);
        for (int j = 0; j < p.d[1]; j++)
            zj[j] = around(p.gate() ? node.z : thresholds[j]);
        for (int i = 0; i < 7; i++)
            for (int k = 0; k < 7; k++) {
                auto &pair = pair_table(i, k);
                Iv h = around(sines[y]) * zi[i] + around(sines[x]) * zi[k];
                for (int j = 0; j < p.d[1]; j++) {
                    I d = p.trip[i][j][k];
                    if (!d)
                        continue;
                    I c = p.gate() ? node.level() : P * (j + 1);
                    Iv a = p.pair(0, i, j).at(x) + p.pair(1, j, k).at(y) - Iv{c, c};
                    Iv b = pair.at(t);
                    Iv sign = around(sines[t]) * zj[j] + (x + y > A ? h : -h);
                    if (x + y > A) {
                        I add = P * (140 - i - k - 2);
                        b = b + a + Iv{add, add};
                        a = zero;
                    }
                    W v1 = upper_mul(d, a), v2 = upper_mul(d, b);
                    score += sign.l > 0 ? v2 : (sign.h < 0 ? v1 : max(v1, v2));
                    score += W(std::abs(d)) * (pair.err + 8);
                }
            }
    }
    void move(int to, int step) {
        assert(y - x <= to && to <= t && (t - to) % step == 0);
        while (t > to) {
            int last = t;
            t -= step;
            Iv r = cos_range(t, last);
            Iv sine = sin_range(t, last);
            Iv sd = sine * root(positive(r - base) * positive(top - r));
            I mid = (r.l + r.h) / 2;
            Iv center{mid, mid}, dr = r - center;
            Iv f = unit - sq(center);
            Iv a0 = u - center * v, b0 = v - center * u;
            Iv a[7], b[7], va[7], ub[7], c[7], sc[7];
            for (int i = 0; i < 7; ++i) {
                a[i] = a0 * zi[i];
                b[i] = b0 * zi[i];
                va[i] = v * zi[i];
                ub[i] = u * zi[i];
            }
            for (int j = 0; j < p.d[1]; ++j) {
                c[j] = f * zj[j];
                sc[j] = (r + center) * zj[j];
            }
            for (int i = 0; i < 7; i++)
                for (int k = 0; k < 7; k++) {
                    auto &pair = pair_table(i, k);
                    I mass = pair.C[t] - pair.C[last];
                    if (!mass)
                        continue;
                    assert(mass > 0);
                    Iv z = a[i] + b[k], s = va[i] + ub[k];
                    W delta = 0;
                    for (int j = 0; j < p.d[1]; j++) {
                        I d = p.trip[i][j][k];
                        if (!d)
                            continue;
                        Iv num = c[j] - z + dr * (s - sc[j]);
                        I q = d > 0 ? P - lower(-num.h, sd) : lower(num.l, sd);
                        delta += W(q) * d;
                    }
                    score += -((-delta * mass) >> R);
                }
        }
    }
};
struct Cell {
    int a, b, c;
};
struct Stats {
    W peak = -(W(1) << 122);
    I volume = 0;
    int depth = 0;
    bool pass = true;
};
struct Grid {
    std::vector<Band> bands;
    std::vector<Side> sides[3];
    Grid(const Price &p, const Point &knot, int n) {
        int step = A / n;
        bands.reserve(n);
        for (int i = 0; i < n; ++i)
            bands.emplace_back(i * step, step);
        for (int e = 0; e < 3; ++e) {
            sides[e].reserve(n);
            for (auto &b : bands)
                sides[e].emplace_back(p, knot, e, b);
        }
    }
};
inline bool eligible(int i, int j, int k, int n, int cut, bool gate) {
    return i <= j && (gate ? k >= cut : i >= cut && k >= j) && j - i <= k + 1 && k <= i + j + 1 &&
           i + j + k < 2 * n;
}
struct Estimate {
    W anchor, dx, dy, dt, err;
    W upper() const { return anchor + dx + dy + dt + err; }
};
Estimate estimate(const Sweep &sweep, const Grid &grid, Cell cell) {
    auto &p = sweep.p;
    auto &g = sweep.node;
    Local loc{p, g, {&grid.sides[0][cell.a], &grid.sides[1][cell.b], &grid.sides[2][cell.c]}};
    W main = sweep.score + loc.sides[0]->w0[0] + loc.sides[1]->w0[0] +
             loc.sides[2]->center(p, g, 2, sweep.t);
    W add = 0;
    if (p.gate()) {
        main += Square::value(p, cosine(sweep.x), cosine(sweep.y), cosine(sweep.t));
        add = loc.interpolation(0) + loc.interpolation(1) + loc.ends();
    }
    return {main, loc.movement(0, sweep.x), loc.movement(1, sweep.y), loc.movement(2, sweep.t),
            add};
}
double show(W x) { return double(x) / (double(P) * Scale); }
void diagnostic(const Estimate &u, Cell c) {
    std::cerr << " cell " << c.a << " " << c.b << " " << c.c << " anchor " << show(u.anchor)
              << " dx " << show(u.dx) << " dy " << show(u.dy) << " dt " << show(u.dt) << " cut "
              << show(u.err) << " sum " << show(u.upper()) << std::endl;
}
Stats verify(const Price &p, const Point &g, int debug, int maxdepth, int divisor) {
    std::vector<Cell> cells;
    for (int i = 0; i < 32; i++)
        for (int j = i; j < 32; j++)
            for (int k = 0; k < 32; k++)
                if (eligible(i, j, k, 32, p.cut, p.gate()))
                    cells.push_back({i, j, k});
    Stats stats;
    W goal = W(p.target) * P;
    for (int n = 32; n <= maxdepth; n *= 2) {
        assert(n <= A / 2);
        stats.depth = n;
        stats.volume += cells.size();
        int step = A / n;
        int stride = max(1, min(A / (32 * divisor), step / divisor));
        Grid grid(p, g, n);
        std::sort(cells.begin(), cells.end(), [](Cell x, Cell y) {
            if (x.a != y.a)
                return x.a < y.a;
            if (x.b != y.b)
                return x.b < y.b;
            return x.c > y.c;
        });
        std::vector<Cell> pending;
        int start = 0, stop = 0;
        W maximum = -(W(1) << 122), anchors = maximum;
        Estimate worst{}, base_worst{};
        Cell wc{}, bc{};
        int rows = 0;
        while (start < int(cells.size())) {
            int a = cells[start].a, b = cells[start].b;
            stop = start + 1;
            while (stop < int(cells.size()) && cells[stop].a == a && cells[stop].b == b)
                stop++;
            Sweep sweep(p, g, grid.bands[a].mid, grid.bands[b].mid);
            rows++;
            for (int v = start; v < stop; v++) {
                int c = cells[v].c;
                int pos = std::clamp(grid.bands[c].mid, sweep.y - sweep.x, sweep.limit);
                assert(pos >= c * step && pos <= (c + 1) * step);
                sweep.move(pos, stride);
                Estimate u = estimate(sweep, grid, cells[v]);
                W score = u.upper();
                if (score > maximum) {
                    maximum = score;
                    worst = u;
                    wc = cells[v];
                }
                if (u.anchor + u.err > anchors) {
                    anchors = u.anchor + u.err;
                    base_worst = u;
                    bc = cells[v];
                }
                if (score < goal) {
                    stats.peak = max(stats.peak, score);
                    continue;
                }
                for (int i : {2 * a, 2 * a + 1})
                    for (int j : {2 * b, 2 * b + 1})
                        for (int k : {2 * c, 2 * c + 1})
                            if (eligible(i, j, k, 2 * n, p.cut * (2 * n / 32), p.gate()))
                                pending.push_back({i, j, k});
            }
            start = stop;
        }
        if (debug) {
            std::cerr << n << " parts " << cells.size() << " lines " << rows << " pending "
                      << pending.size() << " goal " << show(goal);
            diagnostic(worst, wc);
            if (debug > 1)
                diagnostic(base_worst, bc);
        }
        if (pending.empty())
            return stats;
        if (pending.size() > 2600000)
            break;
        cells.swap(pending);
    }
    stats.pass = false;
    return stats;
}
} // namespace bound

int main(int argc, char **argv) {
    using namespace bound;
    // common.bin seeds.bin cases.txt [diagnostics [maxdepth [substeps]]]
    assert(argc >= 4 && argc <= 7);
    common(argv[1]);
    sections(argv[2]);
    std::ifstream input(argv[3]);
    int magic, count;
    input >> magic >> count;
    assert(input && magic == 7002 && count == 3);
    std::vector<Price> prices(count);
    for (int i = 0; i < count; i++) {
        prices[i].load(input);
        assert(prices[i].key == i);
    }
    input >> std::ws;
    done(input);
    int debug = argc > 4 ? std::stoi(argv[4]) : 0;
    int limit = argc > 5 ? std::stoi(argv[5]) : A / 2;
    int divisor = argc > 6 ? std::stoi(argv[6]) : 16;
    assert(32 <= limit && limit <= A / 2 && divisor >= 2 && divisor <= A / 32 &&
           (divisor & (divisor - 1)) == 0);
    int key;
    I tick, left, right, last = -1;
    bool failed = false;
    auto lookup = [](I t) -> const Knot & {
        auto i = std::lower_bound(knots.begin(), knots.end(), t,
                                  [](const Knot &k, I v) { return k.tick < v; });
        assert(i != knots.end() && i->tick == t);
        return *i;
    };
    int ran = 0;
    while (std::cin >> key) {
        std::cin >> tick >> left >> right;
        assert(std::cin);
        assert(key >= 0 && key < count);
        auto &p = prices[key];
        assert(p.lo <= left && left <= tick && tick <= right && right <= p.hi);
        Point point{tick, 0, left, right, 0, 0};
        if (!key)
            assert(!left && !right && !tick);
        if (key) {
            auto &k = lookup(tick);
            point.z = k.z;
            if (last != tick) {
                set_knot(k);
                last = tick;
            }
            if (left > 0)
                point.prev = lookup(left).z;
            if (right < ONE)
                point.next = lookup(right).z;
        }
        auto stats = verify(p, point, debug, limit, divisor);
        std::cout << (stats.pass ? "PASS " : "FAIL ") << key << " " << tick << " " << left << " "
                  << right << " depth " << stats.depth << " cells " << stats.volume << " upper "
                  << digits(stats.peak) << " goal " << digits(W(p.target) * P) << std::endl;
        if (!stats.pass)
            failed = true;
        ran++;
    }
    assert(ran > 0 && std::cin.eof());
    return failed;
}
