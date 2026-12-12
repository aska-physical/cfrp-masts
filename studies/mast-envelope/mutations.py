#!/usr/bin/env python3
"""Replay the same valid controls and adversarial certificates in Python and C."""

import argparse
import subprocess
import sys
from dataclasses import replace
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import mast


def fields(data):
    return dict(line.split(" ", 1) for line in data.decode("ascii").splitlines())


def edit(data, **changes):
    rows = fields(data)
    for key, value in changes.items():
        if not isinstance(value, str):
            value = f"{value.numerator}/{value.denominator}"
        if rows[key] == value:
            raise ValueError(f"no change to {key}")
        rows[key] = value
    return "".join(f"{k} {v}\n" for k, v in rows.items()).encode("ascii")


def mutants(controls):
    k = controls["kink"]
    b, c, s = (controls[name] for name in ("brazier", "column", "shell"))
    rows = fields(k)
    shell, column = fields(s), fields(c)
    for key in ("euler_MPa_lo", "shell_MPa_hi", "kink_MPa", "kink_slope",
                "brazier_Nmm_lo", "gap_N", "reserve_N"):
        yield f"negate {key}", edit(k, **{key: -Q(rows[key])})

    yield "ignore shear", edit(c, column_lo=column["euler_N_lo"], column_hi=column["euler_N_hi"])
    yield "ignore knockdown", edit(s, shell_MPa_lo=shell["classical_MPa_lo"],
                                  shell_MPa_hi=shell["classical_MPa_hi"])
    yield "no bending amplification", edit(b, peak_factor=1)
    yield "moment as force", edit(b, brazier_lo=fields(b)["brazier_Nmm_lo"])
    yield "solid rod gyration", edit(k, gyration_mm2=25)
    yield "omit yield strain", edit(k, kink_MPa=Q(rows["tau_y"]) / Q(rows["phi"]))
    yield "false governor", edit(k, mode="column")
    yield "optimistic reserve", edit(k, reserve_N=Q(rows["kink_hi"]) - Q(rows["load"]))
    first = Q(rows["first_false_safe_N"])
    yield "unsafe Euler load", edit(k, load=first, reserve_N=Q(rows["kink_lo"]) - first)
    yield "nonminimal witness", edit(k, first_false_safe_N=first + 1)
    yield "safe witness", edit(k, first_false_safe_N=first - 1)

    for key in ("pi", "area_mm2", "gamma", "column_MPa", "shell", "kink"):
        lo, hi = key + "_lo", key + "_hi"
        yield f"inward {lo}", edit(k, **{lo: rows[hi]})
        yield f"inward {hi}", edit(k, **{hi: rows[lo]})

    yield "omitted lattice image", edit(k, quartics=3247)
    yield "omitted polynomial term", edit(k, coefficients=16239)
    yield "extra exact contact", edit(k, zeros=115)
    yield "overstate compaction", edit(k, compaction_lo=4)
    for key in ("nonincident_mm2", "incident_mm2", "node_edge_mm2", "node_node_mm2",
                "free_span_mm", "packing_slack_mm", "socket_mm", "socket_travel_mm2"):
        yield f"inflate {key}", edit(k, **{key: Q(rows[key]) + 1})

    # Update every affected margin too. Equality at either contact is forbidden.
    r = Q(rows["radius"]) + Q(rows["wall"]) / 2
    h, collar = Q(rows["setback"]), Q(rows["collar"])
    yield "incident tangency", edit(k, setback=2*r, incident_mm2=0,
                                    free_span_mm=Q(rows["bar"]) - 4*r, socket_mm=collar - 3*r,
                                    socket_travel_mm2=8*r*r)
    for bar in (2*collar, Q(30)):
        yield f"bar of {bar} mm", edit(k, bar=bar, nonincident_mm2=bar**2/2 - 4*r*r,
                                        node_edge_mm2=3*bar**2/4 - (collar+r)**2,
                                        node_node_mm2=bar**2 - 4*collar**2, free_span_mm=bar - 2*h,
                                        packing_slack_mm=bar - 6*r)
    yield "undersized socket", edit(k, collar=35)
    yield "zero thickness", edit(k, wall=0)
    yield "outside shell domain", edit(k, wall=Q(1, 150))
    yield "singular compliance", edit(k, axial=720)
    yield "negative misalignment", edit(k, phi=-1)
    yield "zero shear", edit(k, shear=0)

    # A wider bracket with valid endpoint dominance still fails adjacency.
    member, axis = mast.parse(k)
    point = Q(rows["left"]) - Q(1, 10000)
    end = mast.Envelope.solve(member.at(axis, point))
    yield "skipped tick", edit(k, left=point, left_gap_N=end.gap)
    yield "collapsed bracket", edit(k, right=rows["left"])
    yield "wrong slenderness target", edit(s, right_mode="shell")
    yield "wrong phi origin", edit(c, left_mode="kink")
    yield "zero bending gap", edit(b, right_gap_N=0)
    yield "axis substitution", edit(k, axis="phi")

    # In-domain parameters whose scaled radicand exceeds 127 magnitude bits.
    yield "arithmetic overflow", edit(b, axial=Q(999983, 3), hoop=Q(7999973, 1000),
                                      poisson=Q(29989, 99991))
    # Keep the geometry self-consistent so replay reaches the force product.
    dimensions = dict(radius=999983, wall=199999, length=203,
                      bar=8000000, setback=2500000, collar=3800000)
    huge = replace(member, **dimensions)
    yield "force product overflow", edit(
        k, **dimensions, **huge.clearance(), thinness=huge.radius/huge.wall,
        slenderness=huge.length/huge.radius, gyration_mm2=(huge.radius**2 + huge.wall**2/4)/2
    )
    yield "signed integer overflow", edit(k, radius=2**127)
    yield "product overflow in decimal input", edit(k, gap_N=10**39 - 1)
    yield "zero divisor", edit(k, load="1/0")
    yield "unreduced fraction", edit(k, radius="20/2")
    yield "embedded NUL", edit(k, mode="kink\x00")
    yield "duplicate record", k + b"mode kink\n"
    yield "missing final LF", k[:-1]


def replay(binary, path, name, data, valid):
    try:
        mast.check(data)
        accepted = True
    except (ValueError, ArithmeticError) as exc:
        if name in ("arithmetic overflow", "force product overflow") and "overflow" not in str(exc):
            raise
        accepted = False
    path.write_bytes(data)
    run = subprocess.run([binary, path], capture_output=True, timeout=10)
    if valid:
        ok = run.returncode == 0 and not run.stderr
    else:
        # Crashes, timeouts and sanitizer reports must never count as kills.
        ok = (run.returncode == 1 and run.stderr.startswith(b"rejected: ")
              and len(run.stderr.splitlines()) == 1)
    if name in ("arithmetic overflow", "force product overflow"):
        ok = ok and b"multiplication overflow" in run.stderr
    if accepted != valid or not ok:
        raise RuntimeError(f"{name}: expected valid={valid}, Python accepted={accepted}, "
                           f"C exit={run.returncode}, stderr={run.stderr!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verifier", type=Path)
    binary = parser.parse_args().verifier.resolve()
    controls = {path.stem: path.read_bytes() for path in sorted((HERE / "certificates").glob("*.cert"))}
    names, seen = set(), set(controls.values())
    with TemporaryDirectory() as directory:
        path = Path(directory) / "case.cert"
        for name, data in controls.items():
            replay(binary, path, name, data, True)
        for name, data in mutants(controls):
            if name in names or data in seen:
                raise ValueError(f"duplicate mutation {name}")
            names.add(name)
            seen.add(data)
            replay(binary, path, name, data, False)
    if len(names) < 40:
        raise ValueError("incomplete mutation suite")
    print(f"PASS Python and C each accepted {len(controls)} controls and rejected "
          f"{len(names)}/{len(names)} distinct mutations")


if __name__ == "__main__":
    main()
