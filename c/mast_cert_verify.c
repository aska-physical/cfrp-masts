/* Standalone certificate replay. GCC C11, no floating point or external libraries. */
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef __int128 Int;
typedef struct { Int n, d; } Q;

static FILE *input;

static void require(bool condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "rejected: %s\n", message);
        exit(EXIT_FAILURE);
    }
}

/* Excluding INT128_MIN makes negation total, including during normalization. */
static const Int max_int = (((Int)1 << 126) - 1) * 2 + 1;

static Int iadd(Int a, Int b)
{
    Int r;
    require(!__builtin_add_overflow(a, b, &r) && r >= -max_int, "addition overflow");
    return r;
}

static Int imul(Int a, Int b)
{
    Int r;
    require(!__builtin_mul_overflow(a, b, &r) && r >= -max_int, "multiplication overflow");
    return r;
}

static Int gcd(Int a, Int b)
{
    if (a < 0) a = -a;
    while (b) {
        Int r = a % b;
        a = b;
        b = r;
    }
    return a;
}

static Q q(Int n, Int d)
{
    require(n >= -max_int && d >= -max_int, "integer out of range");
    require(d != 0, "zero denominator");
    if (d < 0) {
        n = -n;
        d = -d;
    }
    Int g = gcd(n, d);
    return (Q){n / g, d / g};
}

static Q z(Int n) { return q(n, 1); }

static Q add(Q a, Q b)
{
    Int g = gcd(a.d, b.d);
    Int n = iadd(imul(a.n, b.d / g), imul(b.n, a.d / g));
    /* Any remaining common factor of n and lcm(a.d, b.d) divides g. */
    Int h = gcd(n, g);
    return (Q){n / h, imul(a.d / g, b.d / h)};
}

static Q sub(Q a, Q b) { return add(a, (Q){-b.n, b.d}); }

static Q mul(Q a, Q b)
{
    Int g = gcd(a.n, b.d), h = gcd(b.n, a.d);
    return (Q){imul(a.n / g, b.n / h), imul(a.d / h, b.d / g)};
}

static Q divq(Q a, Q b) { return mul(a, q(b.d, b.n)); }
static Q sq(Q a) { return mul(a, a); }

/* Compare continued fractions. Inverting positive remainders reverses order
   and avoids a cross product even for two nearly equal 127-bit fractions. */
static int cmp(Q a, Q b)
{
    if ((a.n < 0) != (b.n < 0)) return a.n < 0 ? -1 : 1;
    int sign = 1;
    if (a.n < 0) {
        a.n = -a.n;
        b.n = -b.n;
        sign = -1;
    }
    for (;;) {
        Int x = a.n / a.d, y = b.n / b.d;
        if (x != y) return x < y ? -sign : sign;
        Int r = a.n % a.d, s = b.n % b.d;
        if (!r || !s) return sign * ((r != 0) - (s != 0));
        a = (Q){a.d, r};
        b = (Q){b.d, s};
        sign = -sign;
    }
}

static Int floorq(Q x)
{
    return x.n / x.d - (x.n % x.d < 0);
}

static Q down(Q x, Int scale)
{
    require(scale > 0, "invalid scale");
    return q(floorq(mul(x, z(scale))), scale);
}

static Q up(Q x, Int scale)
{
    Q y = down((Q){-x.n, x.d}, scale);
    return (Q){-y.n, y.d};
}

static Q root(Q x, Int scale, bool upper)
{
    require(x.n >= 0 && scale > 0, "invalid square root");
    Q scaled = mul(mul(x, z(scale)), z(scale));
    Int target = floorq(scaled);
    Int lo = 0, hi = (Int)1 << 64;
    /* lo^2 <= target < hi^2. Never form hi^2 or a tentative square. */
    while (hi - lo > 1) {
        Int m = (lo + hi) / 2;
        if (m <= target / m) lo = m;
        else hi = m;
    }
    if (upper && (scaled.d != 1 || imul(lo, lo) != scaled.n)) ++lo;
    return q(lo, scale);
}

/* One bounded ASCII record per field, in order, with a mandatory LF. */
static const char *field(const char *key)
{
    static char line[256];
    size_t n = 0;
    for (;;) {
        int c = fgetc(input);
        if (c == '\n') break;
        require(c >= 32 && c <= 126 && n < sizeof line - 1, "invalid record");
        line[n++] = (char)c;
    }
    line[n] = '\0';
    size_t k = strlen(key);
    require(n > k && line[k] == ' ' && !memcmp(line, key, k), key);
    return line + k + 1;
}

static Int natural(const char **cursor)
{
    const char *start = *cursor, *p = start;
    Int n = 0;
    while (*p >= '0' && *p <= '9') {
        n = iadd(imul(n, 10), *p - '0');
        ++p;
    }
    require(p > start && (*start != '0' || p == start + 1), "noncanonical integer");
    *cursor = p;
    return n;
}

static Q read_q(const char *key)
{
    const char *p = field(key);
    bool negative = *p == '-';
    if (negative) ++p;
    Int n = natural(&p);
    require(*p == '/' && !(negative && !n), key);
    ++p;
    Int d = natural(&p);
    require(!*p && d && gcd(n, d) == 1, key);
    return (Q){negative ? -n : n, d};
}

static void expect_q(const char *key, Q expected)
{
    require(cmp(read_q(key), expected) == 0, key);
}

static void expect(const char *key, const char *literal)
{
    require(!strcmp(field(key), literal), key);
}

#include "fold.h"

static const Int grid = 1000000000, guard = 1000000000000LL;

static Q outward(Q x, bool upper)
{
    return upper ? up(x, grid) : down(x, grid);
}

/* Machin's identity. Enclose each alternating series by successive
 * truncations before subtracting. The largest power here is 239^9. */
static Q arc(int base, int even_count, bool upper)
{
    Q total = z(0);
    Int power = base;
    for (int i = 0; i < even_count + upper; ++i) {
        if (i) power = imul(power, base * base);
        Q term = q(i % 2 ? -1 : 1, imul(2*i + 1, power));
        total = add(total, upper ? up(term, guard) : down(term, guard));
    }
    return total;
}

static Q pi_bound(bool upper)
{
    return outward(sub(mul(z(16), arc(5, 10, upper)),
                        mul(z(4), arc(239, 4, !upper))), upper);
}

/* Fixed-point Taylor products. For an upper bound on exp(-u) use the
 * lower square root and degree 24. For a lower bound reverse both. */
static Q knockdown(Q x, bool upper)
{
    Q r = root(x, guard, !upper);
    Int rad = imul(r.n, guard / r.d);
    Int lo = guard, hi = guard, total = guard;
    for (int i = 1; i <= 23 + upper; ++i) {
        Int divisor = 16 * i * guard;
        lo = imul(lo, rad) / divisor;
        hi = iadd(imul(hi, rad), divisor - 1) / divisor;
        total = iadd(total, i % 2 ? -(upper ? lo : hi) : (upper ? hi : lo));
    }
    Q g = outward(q(iadd(99 * guard, imul(901, total)), 1000 * guard), upper);
    require(g.n > 0 && g.n < g.d, "knockdown domain");
    return g;
}

typedef struct {
    Q radius, wall, length, bar, setback, collar;
    Q axial, hoop, poisson, shear, tau_y, gamma_y, phi, offset, load;
} Member;

static Q parameter(const char *name, bool zero_allowed)
{
    Q x = read_q(name);
    require(x.n >= !zero_allowed && x.n <= 10000000 && x.d <= 100000, name);
    return x;
}

static Member read_member(void)
{
    Member m;
    m.radius = parameter("radius", false);
    m.wall = parameter("wall", false);
    m.length = parameter("length", false);
    m.bar = parameter("bar", false);
    m.setback = parameter("setback", false);
    m.collar = parameter("collar", false);
    m.axial = parameter("axial", false);
    m.hoop = parameter("hoop", false);
    m.poisson = parameter("poisson", true);
    m.shear = parameter("shear", false);
    m.tau_y = parameter("tau_y", false);
    m.gamma_y = parameter("gamma_y", false);
    m.phi = parameter("phi", true);
    m.offset = parameter("offset", true);
    m.load = parameter("load", false);
    Q x = divq(m.radius, m.wall);
    require(cmp(x, z(4)) >= 0 && cmp(x, z(1500)) < 0, "thinness domain");
    require(cmp(m.poisson, q(1,2)) < 0 &&
            cmp(mul(sq(m.poisson), m.hoop), m.axial) < 0, "Poisson product");
    require(cmp(m.phi, q(1,5)) <= 0 && cmp(m.gamma_y, q(1,5)) <= 0, "angle domain");
    return m;
}

static Q outer(Member m) { return add(m.radius, mul(q(1,2), m.wall)); }
static Q gyration(Member m) { return mul(q(1,8), add(mul(z(4), sq(m.radius)), sq(m.wall))); }
static Q kink(Member m) { return divq(m.tau_y, add(m.phi, m.gamma_y)); }
static Q peak(Member m) { return add(z(1), divq(mul(m.offset, outer(m)), gyration(m))); }

static void clearance(Member m, bool replay)
{
    Q r = outer(m), diameter2 = sq(mul(z(2), r)), b2 = sq(m.bar);
    /* A triangle attains the node-edge and incident bounds. The FCC
     * crossing at the two midpoints attains the nonincident bound. */
    const struct { const char *name; Q value; } margins[] = {
        {"nonincident_mm2", sub(mul(q(1,2), b2), diameter2)},
        {"incident_mm2", sub(sq(m.setback), diameter2)},
        {"node_edge_mm2", sub(mul(q(3,4), b2), sq(add(m.collar, r)))},
        {"node_node_mm2", sub(b2, mul(z(4), sq(m.collar)))},
        {"free_span_mm", sub(m.bar, mul(z(2), m.setback))},
        {"packing_slack_mm", sub(m.bar, mul(z(6), r))}
    };
    for (size_t i = 0; i < sizeof margins / sizeof margins[0]; i++) {
        require(margins[i].value.n > 0, margins[i].name);
        if (replay) expect_q(margins[i].name, margins[i].value);
    }
    Q socket = sub(sub(m.collar, m.setback), r);
    require(socket.n >= 0, "socket containment");
    if (replay) {
        expect_q("socket_mm", socket);
        expect_q("socket_travel_mm2", mul(z(2), sq(m.setback)));
    }
}

enum Mode { COLUMN, SHELL, KINK, BRAZIER, MODES };
static const char *const modes[] = {"column", "shell", "kink", "brazier"};

typedef struct {
    Q pi, area, euler, column, classical, gamma, shell, moment, elastic;
    Q load[MODES];
} Limit;

typedef struct {
    Limit lo, hi;
    int mode;
    Q gap;
} Envelope;

static Limit limit(Member m, bool upper)
{
    Limit v = {0};
    Q r = m.radius, t = m.wall, x = divq(r, t);
    Q f = divq(mul(sq(m.axial), m.hoop), sub(m.axial, mul(sq(m.poisson), m.hoop)));
    v.pi = pi_bound(upper);
    v.area = outward(mul(mul(z(2), v.pi), mul(r, t)), upper);
    Q flex = mul(m.axial, divq(gyration(m), sq(m.length)));
    v.euler = outward(mul(outward(sq(v.pi), upper), flex), upper);
    v.column = outward(divq(v.euler, add(z(1), divq(v.euler, m.shear))), upper);
    v.classical = outward(divq(root(divq(f, z(3)), grid, upper), x), upper);
    v.gamma = knockdown(x, upper);
    v.shell = outward(mul(v.gamma, v.classical), upper);
    Q scale = mul(mul(q(2,9), r), sq(t));
    v.moment = outward(mul(scale, mul(v.pi, root(mul(z(2), f), grid, upper))), upper);
    v.elastic = outward(mul(v.area, v.euler), upper);
    Q effective_area = divq(v.area, peak(m));
    v.load[COLUMN] = outward(mul(v.area, v.column), upper);
    v.load[SHELL] = outward(mul(effective_area, v.shell), upper);
    v.load[KINK] = outward(mul(effective_area, kink(m)), upper);
    if (m.offset.n) v.load[BRAZIER] = outward(divq(v.moment, m.offset), upper);
    return v;
}

static void expect_interval(const char *key, Q lo, Q hi)
{
    char name[64];
    require(cmp(lo, hi) <= 0, "reversed bounds");
    snprintf(name, sizeof name, "%s_lo", key);
    expect_q(name, lo);
    snprintf(name, sizeof name, "%s_hi", key);
    expect_q(name, hi);
}

static Envelope solve(Member m, bool replay)
{
    clearance(m, replay);
    if (replay) {
        expect_q("thinness", divq(m.radius, m.wall));
        expect_q("slenderness", divq(m.length, m.radius));
        expect_q("gyration_mm2", gyration(m));
        expect_q("peak_factor", peak(m));
        expect_q("kink_MPa", kink(m));
        expect_q("kink_slope", divq(mul(z(-1), m.tau_y), sq(add(m.phi, m.gamma_y))));
    }

    Limit lo = limit(m, false), hi = limit(m, true);
    int count = m.offset.n ? MODES : BRAZIER;
    if (replay) {
        expect_interval("pi", lo.pi, hi.pi);
        expect_interval("area_mm2", lo.area, hi.area);
        expect_interval("euler_MPa", lo.euler, hi.euler);
        expect_interval("column_MPa", lo.column, hi.column);
        expect_interval("classical_MPa", lo.classical, hi.classical);
        expect_interval("gamma", lo.gamma, hi.gamma);
        expect_interval("shell_MPa", lo.shell, hi.shell);
        expect_interval("brazier_Nmm", lo.moment, hi.moment);
        expect_interval("euler_N", lo.elastic, hi.elastic);
        for (int i = 0; i < count; ++i)
            expect_interval(modes[i], lo.load[i], hi.load[i]);
    }

    /* The winner must beat *every* competitor, even at adverse endpoints. */
    int mode = COLUMN;
    for (int i = 1; i < count; ++i)
        if (cmp(lo.load[i], lo.load[mode]) < 0) mode = i;
    Q next = lo.load[mode == COLUMN ? SHELL : COLUMN];
    for (int i = 0; i < count; ++i)
        if (i != mode && cmp(lo.load[i], next) < 0) next = lo.load[i];
    Q gap = sub(next, hi.load[mode]);
    require(gap.n > 0, "unresolved mode dominance");
    return (Envelope){lo, hi, mode, gap};
}

enum Axis { NONE, THINNESS, SLENDERNESS, PHI, OFFSET };
static const char *const axes[] = {"none", "thinness", "slenderness", "phi", "eccentricity"};

static enum Axis read_axis(void)
{
    const char *key = field("axis");
    for (int i = NONE; i <= OFFSET; ++i)
        if (!strcmp(key, axes[i])) return (enum Axis)i;
    require(false, "unknown crossover axis");
    return NONE;
}

static Envelope witness(Member m, enum Axis axis, Q value)
{
    switch (axis) {
    case THINNESS:
        require(m.offset.n == 0 && cmp(value, z(4)) >= 0 && cmp(value, z(1499)) <= 0,
                "axial thinness witness");
        m.wall = divq(m.radius, value);
        break;
    case SLENDERNESS:
        require(cmp(value, z(1)) >= 0 && cmp(value, z(1000)) <= 0, "slenderness witness");
        m.length = mul(m.radius, value);
        break;
    case PHI:
        require(value.n >= 0 && cmp(value, q(1,5)) <= 0, "misalignment witness");
        m.phi = value;
        break;
    case OFFSET:
        require(cmp(value, q(1,10000)) >= 0 && cmp(value, z(100)) <= 0, "offset witness");
        m.offset = mul(m.radius, value);
        break;
    case NONE:
        require(false, "missing axis");
    }
    return solve(m, false);
}

/* No search or built-in examples. Adjacent ticks, strict dominance on
 * opposite sides and the monotonicity conditions isolate the crossing. */
static void transition(Member m, enum Axis axis)
{
    const int target[] = {-1, SHELL, COLUMN, KINK, BRAZIER};
    Q step = q(1, axis == PHI ? 10000000 : 10000);
    Q a = read_q("left");
    require(step.d % a.d == 0, "off-grid crossing");
    Envelope first = witness(m, axis, a);
    expect("left_mode", modes[first.mode]);
    expect_q("left_gap_N", first.gap);
    Q b = add(a, step);
    expect_q("right", b);
    Envelope last = witness(m, axis, b);
    expect("right_mode", modes[last.mode]);
    expect_q("right_gap_N", last.gap);
    require(first.mode != target[axis] && last.mode == target[axis], "no transition");
    if (axis == THINNESS)
        require(first.mode == KINK && cmp(last.lo.column, kink(m)) > 0,
                "intervening column mode");
    if (axis == OFFSET && first.mode == COLUMN)
        require(cmp(last.lo.load[SHELL], first.hi.load[COLUMN]) > 0 &&
                cmp(last.lo.load[KINK], first.hi.load[COLUMN]) > 0,
                "intervening local mode");
}

static void verify(void)
{
    expect("format", "mast-v1");
    Member m = read_member();
    enum Axis axis = read_axis();
    verify_fold();
    for (int i = 0; i < 2; i++) {
        Q ratio = divq(add(z(20), mul(z(14), root(z(2), grid, i))), z(12));
        require(cmp(ratio, z(3)) > 0, "volume ratio");
        expect_q(i ? "compaction_hi" : "compaction_lo", outward(ratio, i));
    }
    Envelope e = solve(m, true);
    Q lo = e.lo.load[e.mode], hi = e.hi.load[e.mode];
    expect("mode", modes[e.mode]);
    expect_q("gap_N", e.gap);
    require(cmp(m.load, lo) < 0, "load reaches lower limit");
    expect_q("reserve_N", sub(lo, m.load));

    Q previous = z(floorq(lo)), bad = add(previous, z(1));
    if (cmp(previous, lo) < 0 && cmp(hi, bad) < 0 && cmp(bad, e.lo.elastic) < 0)
        expect_q("first_false_safe_N", bad);
    else
        expect("first_false_safe_N", "unresolved");
    if (axis != NONE) transition(m, axis);
    require(fgetc(input) == EOF && !ferror(input), "trailing data or read error");
}

int main(int argc, char **argv)
{
    require(argc == 2, "usage: mast_cert_verify FILE");
    input = fopen(argv[1], "rb");
    require(input != NULL, "open failed");
    verify();
    require(fclose(input) == 0, "close failed");
    puts("PASS");
    return 0;
}
