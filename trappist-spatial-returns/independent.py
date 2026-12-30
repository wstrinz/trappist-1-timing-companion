"""Audit the E36 spatial section in oblique pivot coordinates.

No code from the primary reduction is used unless --compare is requested.
The --corrupt control deliberately supplies a wrong dJy and must fail.
"""
import argparse
import hashlib
import importlib.util
import json
import os
from fractions import Fraction
from pathlib import Path

from flint import arb as Ball, arb_mat as Matrix, arb_series as Series, ctx

HERE = Path(__file__).resolve().parent
ORBIT = HERE.parent / "trappist-full-orbit"
MODEL = HERE.parent / "trappist-mass-continuation"
SCRATCH = Path(os.environ.get("TRAPPIST_ARCHIVE", Path.home() / "codex-scratch"))
REPLAY = SCRATCH / "orbit-combined-replay-20261129"
PLANAR = [i for i in range(42) if i % 3 != 2]
VERTICAL = list(range(2, 42, 3))


def checked(path, expected):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"Archive hash mismatch for {path}")
    return json.loads(data)


def rational(value):
    v = Fraction(value)
    return Ball(v.numerator) / v.denominator


def interval(pair):
    left, right = (Ball(tuple(v)) for v in pair)
    assert left <= right
    return left.union(right)


def unpack(rows):
    return Matrix([[interval(entry) for entry in row] for row in rows])


def unpack_flat(entries):
    assert len(entries) == 144
    return unpack([entries[i:i + 12] for i in range(0, 144, 12)])


def select(mat, rows, cols):
    return Matrix([[mat[i, j] for j in cols] for i in rows])


def identity(size):
    return Matrix([[int(i == j) for j in range(size)] for i in range(size)])


def agree(left, right, what):
    if (left.nrows(), left.ncols()) != (right.nrows(), right.ncols()):
        raise ValueError(f"Wrong dimensions for {what}")
    for k, (a, b) in enumerate(zip(left.entries(), right.entries(), strict=True)):
        if not a.is_finite() or not b.is_finite() or not a.overlaps(b):
            raise ValueError(f"{what} fails at {divmod(k, left.ncols())}")


def zero(mat, what):
    agree(mat, Matrix(mat.nrows(), mat.ncols()), what)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def spatial_integrals(x, masses, lam):
    """H in barycentric momentum variables, and the full vector sum q cross p."""
    q = [[x[0] * 0] * 3] + [x[i:i + 3] for i in range(0, 21, 3)]
    proxies = [[x[0] * 0] * 3] + [x[i:i + 3] for i in range(21, 42, 3)]
    mean = [dot(masses, row) / sum(masses) for row in zip(*proxies)]
    vel = [[v - w for v, w in zip(row, mean)] for row in proxies]
    speed2 = [dot(v, v) for v in vel]
    energy = dot(masses, speed2) / 2
    correction = -dot(masses, [s * s for s in speed2]) / 8
    potential = [x[0] * 0 for _ in masses]
    for i in range(1, 8):
        for j in range(i):
            diff = [u - v for u, v in zip(q[i], q[j])]
            distance = dot(diff, diff).sqrt()
            strength = masses[i] * masses[j] / distance
            energy -= strength
            potential[i] += masses[j] / distance
            potential[j] += masses[i] / distance
            pair = 3 * (speed2[i] + speed2[j]) - 7 * dot(vel[i], vel[j])
            pair -= dot(diff, vel[i]) * dot(diff, vel[j]) / (distance * distance)
            correction -= strength * pair / 2
    correction += dot(masses, [u * u for u in potential]) / 2
    angular = []
    for j, k in ((1, 2), (2, 0), (0, 1)):
        angular.append(sum(m * (r[j] * v[k] - r[k] * v[j])
                           for m, r, v in zip(masses, q, vel)))
    return [energy + lam * correction, *angular]


def gradients(x, masses, lam):
    columns = []
    for j in range(42):
        direction = [Series([v, int(i == j)]) for i, v in enumerate(x)]
        result = spatial_integrals(direction, masses, lam)
        assert all(v.prec >= 2 for v in result)
        columns.append([v[1] for v in result])
    return Matrix(columns).transpose()


def symplectic(masses, dim):
    n = 7 * dim
    form = Matrix(2 * n, 2 * n)
    for i in range(7):
        for j in range(7):
            val = (masses[i + 1] if i == j else 0) - masses[i + 1] * masses[j + 1] / sum(masses)
            for k in range(dim):
                a, b = i * dim + k, n + j * dim + k
                form[a, b], form[b, a] = val, -val
    return form


def raw_field(x, masses, lam, expected):
    path = MODEL / "pilot31.py"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == expected
    spec = importlib.util.spec_from_file_location("_pinned_pilot", path)
    pilot = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pilot)
    drift = [dot(masses[1:], x[21 + j::3]) / sum(masses) for j in range(3)]
    internal = x[:21] + [v - drift[j % 3] for j, v in enumerate(x[21:])]
    field = pilot.f(internal, masses, lam)
    star = [-dot(masses[1:], field[21 + j::3]) / masses[0] for j in range(3)]
    return field[:21] + [v - star[j % 3] for j, v in enumerate(field[21:])]


def kernel_projector(rows, pivots):
    """Build the physical kernel as a graph over an ordinary coordinate plane."""
    n = rows.ncols()
    free = [i for i in range(n) if i not in pivots]
    fixed = select(rows, range(len(pivots)), pivots)
    assert not fixed.det().contains(0)
    correction = -fixed.inv() * select(rows, range(len(pivots)), free)
    lift = select(identity(n), range(n), free) + select(identity(n), range(n), pivots) * correction
    zero(rows * lift, "pivot graph tangent")
    left = (lift.transpose() * lift).inv() * lift.transpose()
    agree(left * lift, identity(len(free)), "pivot graph rank")
    return lift * left


def tilt_chart(x, omega):
    """The E42 tilt quotient uses c,g as its two omitted position rows."""
    tilts = Matrix([[v, -u] for u, v in zip(x[::2], x[1::2])])
    pivots = [1, 5]
    keep = [j for j in range(14) if j not in pivots]
    choose = select(identity(14), pivots, range(14))
    inject = select(identity(14), range(14), keep)
    pairing = tilts.transpose() * omega * tilts
    assert pairing[0, 1] > 0 and not (choose * tilts).det().contains(0)
    tilt_coordinates = pairing.inv() * tilts.transpose() * omega
    lift = (identity(14) - tilts * tilt_coordinates) * inject
    quotient = inject.transpose() * (identity(14) - tilts * (choose * tilts).inv() * choose)
    agree(quotient * lift, identity(12), "vertical coordinate rank")
    zero(quotient * tilts, "vertical quotient of tilts")
    zero(tilts.transpose() * omega * lift, "vertical fixed angular momentum")
    return lift, quotient, tilts, tilt_coordinates


def check_angular_sign(gradient, tilts, omega):
    agree(gradient, tilts.transpose() * omega, "d(Jx,Jy) versus oriented tilts")


def check_odd_panels(knots, omega, assembly, rotation):
    frames = [tilt_chart(x, omega) for x in knots]
    intervals = 0
    # Test all 12 unconstrained seeds at each panel with the reconstructed
    # ambient transfer and check its missing tilt columns by equivariance.
    for k, (_, quotient, tilts, tilt_coordinates) in enumerate(frames):
        folder = ("orbit-e39-vertical-pilot" if k == 0 else
                  "orbit-e40-vertical-hard-close" if k in (23, 71) else "orbit-e41-vertical-sweep")
        directory = SCRATCH / folder
        panel = checked(directory / f"matrix{k}.json", assembly["pins"][str(k)])
        assert panel["panel"] == k and panel["order"] == "row major"
        reduced = unpack_flat(panel["matrix"])
        lift_next, _, tilts_next, _ = frames[(k + 1) % 72]
        transported = tilts_next * rotation if k == 71 else tilts_next
        ambient = lift_next * reduced * quotient + transported * tilt_coordinates
        agree(ambient * tilts, transported, "rotation of tilt axes")
        assert set(map(int, panel["columns"])) == set(range(14)) - {1, 5}
        for key, pin in panel["columns"].items():
            filename = f"p{k}-{key}.json" if k else f"{key}.json"
            column = checked(directory / filename, pin)
            assert column["panel"] == k and column["seed"] == key and column["radius"] == "1e-12"
            raw = Matrix([[interval(t)] for t in column["odd"]])
            agree(select(ambient, range(14), [int(key)]), raw, f"normal panel {k} seed {key}")
            intervals += 14
        if k == 71:
            # The two tilts are rotated in the closing frame. Leaving them
            # individually fixed would change the raw columns.
            wrong = lift_next * reduced * quotient + tilts_next * tilt_coordinates
            assert any(not wrong[i, int(key)].overlaps(raw[i, 0]) for i in range(14))
    return intervals


def compare_block(ambient, archive, lift, quotient, horizontal, label):
    reference = horizontal * lift * archive * quotient * horizontal
    agree(ambient, reference, f"{label} horizontal return")
    agree(quotient * ambient * lift, archive, f"{label} oblique return")
    return len(reference.entries())


def audit(compare, corrupt):
    score = checked(ORBIT / "inputs/score36.json",
                    "c1886cedc4da3f83126de6625e39d161af68df5528ce0e3e29c18f4053aefce9")
    chart = checked(MODEL / "inputs/chart35-proposal.json", score["chart"])
    seed = checked(MODEL / "inputs/center35-proposal.json", score["center"])
    assert seed["chart_hash"] == score["chart"] and chart["anchors"] == [0, 1, 5]
    assert score["all_72"] and score["reduced_contraction_pass"] and Fraction(score["exact_contraction_slack"]) > 0
    tight = checked(ORBIT / "tight-nominal-root.json",
                    "751dd4b3c7aed30dab1490fcb402c0d753f2aaae80dc9e46bf31cb12ebb8f337")
    tape = checked(ORBIT / "tight-nominal" / tight["tape"], tight["tape_sha"])
    assert tight["state"] == tape["predictor"] and tight["radius"] == tape["distance"]
    assert tight["period"] == tape["period"]
    masses = [Ball(1), *map(rational, chart["masses"])]
    lam = rational(chart["lambda_reference"])
    rad = Ball(0, Ball(tight["radius"]).upper())
    knots = [[rational(t) + rad for t in row] for row in tight["state"]]
    assert len(knots) == 72 and all(len(knot) == 28 for knot in knots)
    for j in chart["anchors"]:
        assert tape["exact_entrance_anchors"][str(j)] == seed["knots"][0][j]
        knots[0][j] = rational(seed["knots"][0][j])
    for knot, base in zip(knots, seed["knots"], strict=True):
        assert all(abs(y - rational(b)) < rational(score["rho"]) for y, b in zip(knot, base, strict=True))
    assert abs(rational(tight["period"]) + rad - rational(seed["time"])) < rational(score["rho"])
    plane = knots[0]
    x = [z for pair in zip(plane[::2], plane[1::2]) for z in (*pair, Ball(0))]
    values = spatial_integrals(x, masses, lam)
    assert all(v.overlaps(Ball(t)) for v, t in zip((values[0], values[3]), tight["level_intervals"], strict=True))
    assert values[1] == values[2] == 0 and values[3] > 0
    g = gradients(x, masses, lam)
    planar_rows = select(g, [0, 3], PLANAR)
    vertical_rows = select(g, [1, 2], VERTICAL)
    zero(select(g, [0, 3], VERTICAL), "reflection of energy and Jz")
    zero(select(g, [1, 2], PLANAR), "reflection of Jx and Jy")
    omega_p, omega_v = symplectic(masses, 2), symplectic(masses, 1)
    lift_v, quotient_v, tilts, _ = tilt_chart(plane, omega_v)
    if corrupt:
        for j in range(14):
            vertical_rows[1, j] = -vertical_rows[1, j]
    check_angular_sign(vertical_rows, tilts, omega_v)
    agree(vertical_rows * tilts, Matrix([[0, values[3]], [-values[3], 0]]), "tilt pairing with Jz")
    v_projector = kernel_projector(vertical_rows, [0, 1])
    field = raw_field(x, masses, lam, score["source_sha256"]["pilot31.py"])
    assert all(field[i].contains(0) for i in VERTICAL)
    clock = [z for a, b in zip(plane[::2], plane[1::2]) for z in (b, -a)]
    event = Matrix([[field[j], v] for j, v in zip(PLANAR, clock)])
    agree(event.transpose() * omega_p, Matrix([planar_rows.tolist()[0], [-v for v in planar_rows.tolist()[1]]]),
          "signed time and clockwise Hamiltonian generators")
    zero(planar_rows * event, "time and rotation tangent to level")
    tcol = checked(SCRATCH / "orbit-e36-day-20261127/cols/71-00.json", dict(score["per_panel"][71]["cols"])[0])
    agree(select(event, range(28), [0]), Matrix([[72 * interval(v)] for v in tcol["time"]]),
          "event time versus E36 final panel")
    signed = -(event.transpose() * event).inv() * event.transpose()
    agree(signed * event, -identity(2), "negative event impulses")
    event_projection = identity(28) + event * signed
    zero(event.transpose() * event_projection, "signed correction onto the event section")
    p_constraints = Matrix(planar_rows.tolist() + event.transpose().tolist())
    p_projector = kernel_projector(p_constraints, [1, 5, 15, 17])
    kernel = kernel_projector(planar_rows, [15, 17])
    agree(event_projection * kernel, p_projector, "implicit section and four-row pivot graph")
    oblique = checked(REPLAY / "quotient-chart.json",
                      "ea1fcbfca1a6ad0238bd7742b022ad0e1e7e2c5062af1e5cb34201743cfadca2")
    reduced_p = checked(REPLAY / "reduced-1pn.json",
                        "c61a7bf2917d472d9f9ed134bee0d57b0f71b96ec9fc9c287de3c0cba9e03152")
    assert (reduced_p["root"], reduced_p["chart"]) == (score["center"], score["chart"])
    assert reduced_p["fixed_time"] and reduced_p["rotated_in_last_panel"]
    lift_p, quotient_p = unpack(oblique["basis"]), unpack(oblique["left"])
    agree(quotient_p * lift_p, identity(24), "planar oblique chart rank")
    zero(quotient_p * event, "oblique annihilation of event directions")
    zero(planar_rows * lift_p, "planar oblique tangent")
    agree(lift_p.transpose() * omega_p * lift_p, unpack(oblique["omega"]), "planar symplectic form")
    assembly = checked(REPLAY / "assembly.json",
                       "fa7c253107b54ed44b277ad69d1882e041ff5f4a08774c6e65eb898290b12cbe")
    agree(lift_v.transpose() * omega_v * lift_v, unpack_flat(assembly["omega"]), "normal symplectic form")
    u = rational(chart["return_u"])
    c, s = (1 - u * u) / (1 + u * u), 2 * u / (1 + u * u)
    rotation = Matrix([[c, s], [-s, c]])
    entries = check_odd_panels(knots, omega_v, assembly, rotation)
    broken = Matrix([vertical_rows.tolist()[0], [-v for v in vertical_rows.tolist()[1]]])
    try:
        check_angular_sign(broken, tilts, omega_v)
    except ValueError as exc:
        rejected = str(exc)
    else:
        raise AssertionError("Wrong dJy accepted")
    receipt = dict(center=score["center"], dimensions=[24, 12], physical_vertical_entries=entries,
                   normal_panels=72, signed_event=True, corrupted_dJy_rejected=rejected)
    if compare:
        from spatial import reduced
        planar, vertical = reduced()
        qp = unpack(reduced_p["matrix"])
        qv = unpack_flat(assembly["methods"][assembly["chosen"]]["matrix"])
        receipt["ambient_entries"] = [
            compare_block(planar, qp, lift_p, quotient_p, p_projector, "planar"),
            compare_block(vertical, qv, lift_v, quotient_v, v_projector, "vertical"),
        ]
        receipt["oblique_entries"] = [24 ** 2, 12 ** 2]
    return receipt


def run(compare=False, corrupt=False):
    if not __debug__:
        raise RuntimeError("Independent replay requires enabled assertions")
    old_prec, old_cap = ctx.prec, ctx.cap
    try:
        ctx.prec, ctx.cap = 256, 2
        return audit(compare, corrupt)
    finally:
        ctx.prec, ctx.cap = old_prec, old_cap


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", action="store_true")
    parser.add_argument("--corrupt", action="store_true")
    options = parser.parse_args()
    print(json.dumps(run(options.compare, options.corrupt), indent=2))
