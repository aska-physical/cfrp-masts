#!/usr/bin/env python3
"""Generate and replay rational load and continuous clearance certificates."""

import argparse
import sys
from dataclasses import dataclass, replace
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from fold import verify_fold

GRID = 10**9
GUARD = 10**12
VERSION = "mast-v1"
MAX_INT = 2**127 - 1
AXES = {
    # domain endpoints, number of ticks per unit, mode on the right
    "thinness": (4, 1499, 10**4, "shell"),
    "slenderness": (1, 1000, 10**4, "column"),
    "phi": (0, Q(1, 5), 10**7, "kink"),
    "eccentricity": (Q(1, 10000), 100, 10**4, "brazier"),
}


def need(condition, why):
    if not condition:
        raise ValueError(why)


def rounded(x, upper, scale=GRID):
    need(max(abs(x.numerator), x.denominator) <= MAX_INT, "intermediate overflow")
    n = x * scale
    return Q(-(-n // 1) if upper else n // 1, scale)


def root(x, upper, scale=GRID):
    scaled = x * scale**2
    need(scaled.numerator <= MAX_INT, "scaled radicand overflow")
    n = isqrt(scaled // 1)
    return Q(n + (upper and n * n < scaled), scale)


def atan_inverse(a, upper):
    # Even partial sums (last index odd) bound atan from below.
    terms = 10 if a == 5 else 4
    return sum(rounded(Q((-1)**k, (2*k + 1) * a**(2*k + 1)), upper, GUARD)
               for k in range(terms + upper))


def pi(upper):
    return rounded(16 * atan_inverse(5, upper) - 4 * atan_inverse(239, not upper), upper)


def knockdown(x, upper):
    """SP-8007 axial factor. Taylor orders 23 and 24 bound exp(-u)."""
    u = root(x, not upper, GUARD) / 16
    total = low = high = Q(1)
    for k in range(1, 24 + upper):
        # Propagate two directed term bounds because signs alternate.
        low = rounded(low * u / k, False, GUARD)
        high = rounded(high * u / k, True, GUARD)
        if k % 2:
            total -= low if upper else high
        else:
            total += high if upper else low
    return rounded((99 + 901 * total) / 1000, upper)


@dataclass(frozen=True)
class Member:
    # mm, N, MPa and radians. length is the effective column length.
    radius: Q
    wall: Q
    length: Q
    bar: Q
    setback: Q
    collar: Q
    axial: Q
    hoop: Q
    poisson: Q
    shear: Q
    tau_y: Q
    gamma_y: Q
    phi: Q
    offset: Q
    load: Q

    def __post_init__(self):
        for key, x in vars(self).items():
            need(type(x) in (Q, int), key)
            object.__setattr__(self, key, Q(x))

    def validate(self):
        for key, x in vars(self).items():
            need(0 <= x.numerator <= 10**7 and x.denominator <= 10**5, key)
            need(x > 0 or key in ("phi", "offset", "poisson"), key)
        need(4 <= self.radius/self.wall < 1500, "R/t outside model")
        need(self.poisson < Q(1, 2) and self.poisson**2 * self.hoop < self.axial,
             "invalid orthotropic moduli")
        need(self.phi <= Q(1, 5) and self.gamma_y <= Q(1, 5), "small-angle domain")

    def clearance(self):
        r, h, b, c = self.radius + Q(self.wall, 2), self.setback, self.bar, self.collar
        margins = {
            "nonincident_mm2": b*b/2 - 4*r*r,
            "incident_mm2": h*h - 4*r*r,
            "node_edge_mm2": 3*b*b/4 - (c+r)**2,
            "node_node_mm2": b*b - 4*c*c,
            "free_span_mm": b - 2*h,
            "packing_slack_mm": b - 6*r,
            "socket_mm": c - h - r,
        }
        for name, value in margins.items():
            need(value >= 0 if name == "socket_mm" else value > 0, name)
        margins["socket_travel_mm2"] = 2*h*h
        return margins

    def at(self, axis, value):
        if axis == "thinness":
            return replace(self, wall=self.radius / value)
        if axis == "slenderness":
            return replace(self, length=self.radius * value)
        if axis == "phi":
            return replace(self, phi=value)
        need(axis == "eccentricity", "unknown axis")
        return replace(self, offset=self.radius * value)

    def corner(self, upper):
        """One directed endpoint of every positive, monotone expression."""
        def out(x):
            return rounded(x, upper)

        r, t, e = self.radius, self.wall, self.offset
        x = r/t
        j = (r*r + t*t/4) / 2
        peak = 1 + e * (r + t/2) / j
        f = self.axial * self.hoop / (1 - self.poisson**2 * self.hoop / self.axial)
        p = pi(upper)
        area = out(2 * p * r * t)
        euler = out(out(p*p) * self.axial * j / self.length**2)
        column = out(euler * self.shear / (euler + self.shear))
        classical = out(root(f/3, upper) / x)
        gamma = knockdown(x, upper)
        shell = out(classical * gamma)
        kink = self.tau_y / (self.phi + self.gamma_y)
        moment = out(2 * p * root(2*f, upper) * r * t*t / 9)
        bounds = dict(pi=p, area_mm2=area, euler_MPa=euler, column_MPa=column,
                      classical_MPa=classical, gamma=gamma, shell_MPa=shell,
                      brazier_Nmm=moment, euler_N=out(area*euler))
        loads = dict(column=out(area*column), shell=out(area*shell/peak),
                     kink=out(area*kink/peak))
        if e:
            loads["brazier"] = out(moment/e)
        return bounds, loads


@dataclass(frozen=True)
class Envelope:
    low: dict
    high: dict
    mode: str
    gap: Q

    @classmethod
    def solve(cls, m):
        a, lo = m.corner(False)
        b, hi = m.corner(True)
        winner = min(hi, key=hi.get)
        gap = min(v for k, v in lo.items() if k != winner) - hi[winner]
        need(gap > 0, "unresolved mode dominance")
        need(0 < a["gamma"] <= b["gamma"] < 1, "knockdown")
        return cls(a | lo, b | hi, winner, gap)

    def records(self):
        for key in self.low:
            yield key + "_lo", self.low[key]
            yield key + "_hi", self.high[key]
        yield "mode", self.mode
        yield "gap_N", self.gap


def transition(m, axis):
    """Locate an adjacent pair of grid points straddling the analytic root."""
    start, stop, grid, target = AXES[axis]
    need(axis != "thinness" or m.offset == 0, "axial thinness law only")
    a, b = int(start * grid), int(stop * grid)
    while b - a > 1:
        mid = (a + b) // 2
        result = Envelope.solve(m.at(axis, Q(mid, grid)))
        if result.mode == target:
            b = mid
        else:
            a = mid
    left, right = Q(a, grid), Q(b, grid)
    first, last = m.at(axis, left), m.at(axis, right)
    first.clearance()
    last.clearance()
    before, after = Envelope.solve(first), Envelope.solve(last)
    need(before.mode != target and after.mode == target, "no crossover in domain")
    if axis == "thinness":
        need(before.mode == "kink" and after.low["column_MPa"] > m.tau_y/(m.phi+m.gamma_y),
             "column may intervene")
    if axis == "eccentricity" and before.mode == "column":
        need(min(after.low["kink"], after.low["shell"]) > before.high["column"],
             "local failure may intervene")
    for side, point, result in (("left", left, before), ("right", right, after)):
        yield side, point
        yield side + "_mode", result.mode
        yield side + "_gap_N", result.gap


def encode(records):
    lines = []
    for key, value in records:
        if not isinstance(value, str):
            need(type(value) in (int, Q), "inexact result")
            need(max(abs(value.numerator), value.denominator) <= MAX_INT, "record overflow")
            value = f"{value.numerator}/{value.denominator}"
        lines.append(f"{key} {value}\n")
    return "".join(lines).encode("ascii")


def certificate(m, axis):
    m.validate()
    need(axis == "none" or axis in AXES, "unknown crossover axis")
    margins = m.clearance()
    result = Envelope.solve(m)
    cap = result.low[result.mode]
    need(m.load < cap, "load reaches lower limit")
    kink = m.tau_y / (m.phi + m.gamma_y)
    j = (m.radius**2 + m.wall**2/4) / 2
    rows = dict(format=VERSION, **vars(m), axis=axis, **verify_fold())
    for upper in (False, True):
        ratio = rounded((20 + 14 * root(Q(2), upper)) / 12, upper)
        need(ratio > 3, "volume ratio")
        rows["compaction_hi" if upper else "compaction_lo"] = ratio
    rows.update(margins)
    rows.update(thinness=m.radius/m.wall, slenderness=m.length/m.radius,
                gyration_mm2=j, peak_factor=1 + m.offset*(m.radius + m.wall/2)/j,
                kink_MPa=kink, kink_slope=-kink/(m.phi+m.gamma_y))
    rows.update(result.records())
    rows["reserve_N"] = cap - m.load
    bad = cap // 1 + 1
    if bad - 1 < cap <= result.high[result.mode] < bad < result.low["euler_N"]:
        rows["first_false_safe_N"] = bad
    else:
        rows["first_false_safe_N"] = "unresolved"
    if axis != "none":
        rows.update(transition(m, axis))
    return encode(rows.items())


def parse(data, inputs_only=False):
    """Accept only the canonical wire spelling, including order and final LF."""
    need(len(data) <= 16384, "oversize input")
    lines = data.split(b"\n")
    names = list(Member.__annotations__)
    need(len(lines) >= len(names) + 3, "short input")
    values = {}
    for field, line in zip(names, lines[1:]):
        n, sep, d = line.partition(b" ")[2].partition(b"/")
        need(sep and len(n) <= 39 and len(d) <= 39, field)
        values[field] = Q(int(n), int(d))
    axis = lines[len(names)+1].partition(b" ")[2].decode("ascii")
    header = encode(dict(format=VERSION, **values, axis=axis).items())
    need(data == header if inputs_only else data.startswith(header), "input encoding")
    return Member(**values), axis


def check(data):
    expected = certificate(*parse(data))
    need(data == expected, "certificate mismatch")


def examples():
    member = Member(radius=10, wall=Q(20, 9), length=200, bar=200, setback=24, collar=36,
                    axial=562400, hoop=8000, poisson=Q(3, 10), shear=4000, tau_y=35,
                    gamma_y=Q(1, 100), phi=Q(9, 100), offset=0, load=1000)
    yield "kink", member, "thinness"
    yield "shell", replace(member, wall=Q(20, 199)), "slenderness"
    yield "column", replace(member, wall=Q(1, 4), length=1000), "phi"
    yield "brazier", replace(member, wall=Q(2, 5), phi=0, offset=30), "eccentricity"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--write", action="store_true", help="refresh reference certificates")
    action.add_argument("--check", type=Path, help="replay one certificate")
    action.add_argument("--export", type=Path, help="read header through axis and emit certificate")
    args = parser.parse_args()
    if args.check or args.export:
        with (args.check or args.export).open("rb") as f:
            data = f.read(16385)
        if args.export:
            sys.stdout.buffer.write(certificate(*parse(data, inputs_only=True)))
        else:
            check(data)
            print("PASS")
        return
    for name, member, axis in examples():
        path = HERE / "certificates" / (name + ".cert")
        expected = certificate(member, axis)
        if args.write:
            path.write_bytes(expected)
        need(path.read_bytes() == expected, path.name)
        print(f"PASS {name} ({axis})")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, ArithmeticError, OSError) as exc:
        sys.exit(f"rejected: {exc}")
