"""Exact vertex separation and sharp contact witnesses on the continuous m=1 fold."""

from itertools import product


C = ((0, -1, -1), (1, 0, -1), (1, -1, 0))
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
ZERO = (0, 0, 0)


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _difference(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _negative(x, y):
    """Sign of x + y sqrt(2), squaring only opposite signs."""
    if x < 0:
        return y <= 0 or x * x > 2 * y * y
    return y < 0 and x * x < 2 * y * y


def _coefficients(n, m, w):
    """Unnormalised Bernstein coefficients as integer pairs in Z[sqrt(2)].

    Put s = u/(1+u), F = 2u+2u² and E = 1+2u. For m = 2n+v and w = m+nC
    the displacement nL(s)+v has numerator m+wF+sqrt(2)nE over 1+F.
    Expand its squared numerator minus 2(1+F)² in powers of u. Nonnegative
    coefficients cover u >= 0, with the leading coefficient testing s = 1.
    """
    a, b, c = _dot(m, m) - 2, _dot(m, w) - 2, _dot(w, w) - 2
    d, x, y = 2 * _dot(n, n), 2 * _dot(n, m), 2 * _dot(n, w)
    return (
        (a + d, x),
        (4 * (b + d), 2 * (x + y)),
        (4 * (b + c + d), 6 * y),
        (8 * c, 4 * y),
        (4 * c, 0),
    )


def _witnesses():
    # The folded cell has rows 2I+C. Check the volume denominator.
    a, b, c = (tuple(2*unit + shear for unit, shear in zip(axis, row))
               for axis, row in zip((X, Y, Z), C))
    cross = (b[1]*c[2] - b[2]*c[1], b[2]*c[0] - b[0]*c[2], b[0]*c[1] - b[1]*c[0])
    if _dot(a, cross) != 12:
        raise ValueError("folded cell determinant failed")

    # Triangle +x, -y, +z attains the incident 60° angle and node-edge altitude.
    minus_y = _difference(ZERO, Y)
    p, q = _difference(minus_y, X), _difference(Z, X)
    if (_dot(p, p), _dot(q, q), _dot(p, q)) != (2, 2, 1):
        raise ValueError("incident angle witness failed")
    edge_sum = tuple(x + y for x, y in zip(X, minus_y))
    offset = _difference(edge_sum, tuple(2 * z for z in Z))
    if _dot(offset, offset) != 6 or _dot(offset, p):
        raise ValueError("node to midpoint witness failed")
    # At s = 1 the link from +z ends at +z+C[2]. Compare doubled midpoints.
    gap = _difference(offset, C[2])
    if _dot(gap, gap) != 4 or _dot(gap, p) or _dot(gap, C[2]):
        raise ValueError("nonincident midpoint witness failed")


def verify_fold() -> dict[str, int]:
    """Prove |nL(s)+v|² >= 2 for all distinct nodes and all 0 <= s <= 1."""
    _witnesses()
    motif = [tuple(sign * x for x in axis) for axis in (X, Y, Z) for sign in (-1, 1)]
    differences = {_difference(a, b) for a in motif for b in motif}

    # Row sums bound the spectral radius of the symmetric part of C by 1.
    # Thus |nL| >= |n|, so |n|² >= 12 gives |nL+v| >= sqrt(12)-2 > sqrt(2).
    for i, row in enumerate(C):
        if sum(abs(x + C[j][i]) for j, x in enumerate(row)) > 2:
            raise ValueError("lattice contraction bound failed")
    if max(_dot(v, v) for v in differences) > 4 or _negative(12 - 6, -4):
        raise ValueError("distant image bound failed")

    quartics = coefficients = zeros = 0
    for n in product(range(-3, 4), repeat=3):
        norm2 = _dot(n, n)
        if norm2 >= 12:
            continue
        shear = tuple(_dot(n, col) for col in zip(*C))
        for v in differences:
            if n == ZERO and v == ZERO:
                continue
            m = tuple(2 * a + b for a, b in zip(n, v))
            w = tuple(a + b for a, b in zip(m, shear))
            terms = _coefficients(n, m, w)
            for x, y in terms:
                if _negative(x, y):
                    raise ValueError(f"negative fold coefficient at {n}, {v}")
            # Twelve directed edge differences and six signed bridges stay in contact.
            bar = (n == ZERO and _dot(v, v) == 2) or (norm2 == 1 and m == ZERO)
            count = terms.count((0, 0))
            if (count == 5) != bar:
                raise ValueError(f"bar identity failed at {n}, {v}")
            quartics += 1
            coefficients += len(terms)
            zeros += count
    if (quartics, coefficients, zeros) != (3248, 16240, 114):
        raise ValueError("incomplete fold enumeration")
    return {"quartics": quartics, "coefficients": coefficients, "zeros": zeros}
