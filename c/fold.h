/* The m=1 motion in Foundation-0/incentre-lattices, results/fold-continuous-fcc.
 * All inputs here are fixed integers. Physical dimensions enter only after
 * this unit-cell proof. Each bar has squared length 2 in these coordinates. */
#include <limits.h>

_Static_assert(INT_MAX >= 2147483647, "fold replay needs 32-bit integers");

static const int fold_c[3][3] = {{0,-1,-1}, {1,0,-1}, {1,-1,0}};

static int fold_dot(const int a[3], const int b[3])
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

static void fold_witnesses(void)
{
    /* Each bridge a e_i + t C_i has squared length a^2 + 2t^2. */
    for (int i = 0; i < 3; i++) {
        int row_sum = 0;
        for (int j = 0; j < 3; ++j)
            row_sum += abs(fold_c[i][j] + fold_c[j][i]);
        require(row_sum <= 2, "distant image contraction");
        require(fold_c[i][i] == 0 && fold_dot(fold_c[i], fold_c[i]) == 2,
                "bridge direction");
    }

    /* Determinant of the folded cell 2I+C by signed permutations. */
    int cell[3][3], det = 0;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            cell[i][j] = 2*(i == j) + fold_c[i][j];
    for (int i = 0; i < 3; i++) {
        int j = (i+1)%3, k = (i+2)%3;
        det += cell[0][i] * (cell[1][j]*cell[2][k] - cell[1][k]*cell[2][j]);
    }
    require(det == 12, "folded cell determinant");

    /* At s=1 take the edge e1 -> -e2 and bridge e3 -> e3+C_3.
     * Their midpoints, doubled, are (1,-1,0) and (1,-1,2). */
    const int a[] = {1,0,0}, b[] = {0,-1,0}, c[] = {0,0,1};
    int u[3], v[3], gap[3], altitude[3];
    for (int i = 0; i < 3; i++) {
        int m = a[i]+b[i], n = 2*c[i]+fold_c[2][i];
        require(m == (int[]){1,-1,0}[i] && n == (int[]){1,-1,2}[i],
                "midpoint coordinates");
        gap[i] = m-n;
        /* Face ABC gives two incident rays and the opposite node/edge. */
        u[i] = b[i]-a[i];
        v[i] = c[i]-a[i];
        altitude[i] = 2*c[i]-m;
    }
    require(fold_dot(gap, gap) == 4 && fold_dot(gap, u) == 0 &&
            fold_dot(gap, fold_c[2]) == 0, "nonincident midpoint gap");
    require(fold_dot(u, u) == 2 && fold_dot(v, v) == 2 && fold_dot(u, v) == 1,
            "incident angle");
    require(fold_dot(altitude, altitude) == 6 && fold_dot(altitude, u) == 0,
            "node to opposite edge");
}

/* For 0 <= s < 1 put x = s/(1-s). The positive common denominator
 * D = 1 + 2x + 2x^2 gives D a = sqrt(2)(1+2x), D t = 2x(1+x).
 * Form |D(nL+v)|^2 - 2D^2 directly. Its coefficients are Bernstein
 * coefficients times positive binomials. The leading term covers s=1. */
static int fold_quartic(const int n[3], const int v[3])
{
    const int d[] = {1,2,2};
    int p[5] = {0}, q[5] = {0};  /* p + q sqrt(2) */
    for (int i = 0; i < 3; i++) {
        int w = 2*n[i]+v[i];
        int h = 0;
        for (int j = 0; j < 3; j++)
            h += n[j]*fold_c[j][i];
        const int a[] = {w, 2*(w+h), 2*(w+h)};
        const int b[] = {n[i], 2*n[i], 0};
        for (int j = 0; j < 3; j++)
            for (int k = 0; k < 3; k++) {
                p[j+k] += a[j]*a[k]+2*b[j]*b[k];
                q[j+k] += 2*a[j]*b[k];
            }
    }
    for (int j = 0; j < 3; j++)
        for (int k = 0; k < 3; k++)
            p[j+k] -= 2*d[j]*d[k];

    /* |w| <= 8, |h| <= 6. At most nine products of components bounded
     * by 28 and 6, hence |p|, |q| < 8000 before the sign comparison. */
    int zeros = 0;
    for (int i = 0; i <= 4; i++) {
        int r = p[i], t = q[i];
        bool ok = r >= 0 ? (t >= 0 || r*r >= 2*t*t)
                         : (t > 0 && 2*t*t >= r*r);
        require(ok, "negative fold coefficient");
        zeros += r == 0 && t == 0;
    }
    return zeros;
}

/* Decode [-radius,radius]^3 in base 2*radius+1. */
static void fold_vector(int index, int radius, int a[3])
{
    for (int i = 0; i < 3; i++) {
        a[i] = index % (2*radius+1) - radius;
        index /= 2*radius+1;
    }
}

static void verify_fold(void)
{
    fold_witnesses();
    /* The symmetric part of L has minimum eigenvalue 2+a-t >= 1.
     * Beyond this ball |nL+v| >= sqrt(12)-2 > sqrt(2). */
    int count = 0, zeros = 0;
    for (int i = 0; i < 343; i++) {
        int n[3];
        fold_vector(i, 3, n);
        int n2 = fold_dot(n, n);
        if (n2 >= 12)
            continue;
        for (int j = 0; j < 125; j++) {
            int v[3];
            fold_vector(j, 2, v);
            int v2 = fold_dot(v, v);
            /* Exactly the differences of two signed coordinate vectors. */
            if ((v2 == 0 && n2 != 0) || v2 == 2 || v2 == 4) {
                bool bridge = n2 == 1;
                for (int k = 0; k < 3; ++k)
                    if (v[k] != -2*n[k]) bridge = false;
                int vanishing = fold_quartic(n, v);
                require((vanishing == 5) == (bridge || (n2 == 0 && v2 == 2)),
                        "bar identity");
                zeros += vanishing;
                count++;
            }
        }
    }
    require(count == 3248 && zeros == 114, "fold proof counts");
    expect_q("quartics", z(count));
    expect_q("coefficients", z(5*count));
    expect_q("zeros", z(zeros));
}
