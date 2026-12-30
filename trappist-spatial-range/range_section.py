"""Uniform E36 section geometry for -1 <= s <= 1, including both spatial tilts."""
import argparse
import hashlib
import importlib.util
import json
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

from flint import arb as A, arb_mat as M, ctx

HERE = Path(__file__).resolve().parent
ORBIT = HERE.parent / "trappist-full-orbit"
MODEL = HERE.parent / "trappist-mass-continuation"
FULL_SHA = "b24ffcde6bfff2e3e9c1994adcf59cc3e11c67b3d0dc47a8dce32a9c42102a5d"
SCORE_SHA = "c1886cedc4da3f83126de6625e39d161af68df5528ce0e3e29c18f4053aefce9"
AUDIT_SHA = "e63d5958e1a8e9e1b7ddb7ed2a357e7fa72f5718314d7a5a38cae0069d363e8a"


@lru_cache(maxsize=1)
def audit_module():
    """Reuse the independent spatial Hamiltonian and its 42-coordinate AD."""
    path = HERE.parent / "trappist-spatial-returns" / "independent.py"
    if hashlib.sha256(path.read_bytes()).hexdigest() != AUDIT_SHA:
        raise ValueError("Independent Hamiltonian implementation hash mismatch")
    spec = importlib.util.spec_from_file_location("_spatial_audit", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


MASS_CENTER = F("0.000013073")
MASS_STEP = F("1e-8")
EDGES = ("-1", "-2/3", "-1/2", "-1/3", "0", "1/3", "1/2", "2/3", "1")


def mass(s):
    return MASS_CENTER + MASS_STEP * s


def coverage(full, selected):
    """Verify exact cell order and a common contraction ball at every join."""
    if not __debug__:
        raise RuntimeError("Coverage replay requires assertions enabled")
    cells = full["cells"]
    joins = full["joins"]
    radius = F(full["radius"])
    assert radius == F("1e-16") and full["panels"] == 72
    assert F(full["reference_masses"][2]) == MASS_CENTER
    assert full["mass_interval"] == ["0.000013063", "0.000013083"]
    assert list(map(F, full["mass_interval"])) == [mass(-1), mass(1)]
    assert tuple(full["normalized_edges"]) == EDGES
    assert len(cells) == 8 and len(joins) == 7
    selected = list(selected)
    evidence = []
    distances = []
    edge = F(-1)
    for i in selected:
        if type(i) is not int or i not in range(8):
            raise ValueError(f"Invalid mass cell index {i!r}")
        cell = cells[i]
        left, right = map(F, cell["interval"])
        if left > edge:
            raise ValueError(f"Mass coverage gap from s={edge} to s={left} before cell {i}")
        if left < edge or i != len(evidence):
            raise ValueError(f"Mass cell {i} repeated or out of order at s={edge}")
        assert left < right and tuple(cell["interval"]) == EDGES[i:i+2]
        q, y, slack = (F(cell[k]) for k in ("q", "Y", "slack"))
        assert 0 <= q < 1 and y >= 0 and slack == (1 - q) * radius - y > 0
        assert len(cell["derivative_bounds"]["planar"]) == len(cell["derivative_bounds"]["normal"]) == 72
        for key, dim in (("planar", 24), ("normal", 12)):
            assert cell["reduced_powers"][key]["dimension"] == dim
            assert all(0 <= F(v) < 1 for v in cell["shifted_neumann_upper"][key].values())
        distance = y / (1 - q)
        assert 0 <= distance < radius
        distances.append(distance)
        evidence.append(dict(index=i, interval=cell["interval"].copy(),
                             mass_interval=[str(mass(left)), str(mass(right))]))
        edge = right
    if edge != 1:
        raise ValueError(f"Mass coverage gap from s={edge} to s=1 at the upper endpoint")
    assert len(evidence) == 8
    shared = []
    for i, join in enumerate(joins):
        s = F(join["normalized_mass"])
        assert s == F(evidence[i]["interval"][1]) == F(evidence[i+1]["interval"][0])
        assert F(join["mass"]) == mass(s)
        assert F(join["common_uniqueness_radius"]) == radius
        assert F(join["left_distance_upper"]) == distances[i] < radius
        assert F(join["right_distance_upper"]) == distances[i+1] < radius
        shared.append(dict(normalized_mass=str(s), mass=str(mass(s))))
    if full != audit_module().checked(ORBIT / "full-range-certificate.json", FULL_SHA):
        raise ValueError("Mass proof differs from the pinned v2 certificate")
    return dict(mass_interval=full["mass_interval"].copy(), normalized_edges=list(EDGES),
                selected=selected, cells=evidence, joins=shared, radius=str(radius))


@lru_cache(maxsize=1)
def inputs(audit):
    full = audit.checked(ORBIT / "full-range-certificate.json", FULL_SHA)
    score = audit.checked(ORBIT / "inputs/score36.json", SCORE_SHA)
    assert score["chart"] == full["chart"]
    chart = audit.checked(MODEL / "inputs/chart35-proposal.json", full["chart"])
    poly = audit.checked(ORBIT / "family-polynomial.json", full["polynomial"])
    anchor = audit.checked(ORBIT / "family-anchor.json", full["anchor"])
    levels = audit.checked(ORBIT / "family-levels.json", anchor["levels"])
    nominal = audit.checked(ORBIT / "tight-nominal-root.json", anchor["root"])
    assert anchor["polynomial"] == levels["polynomial"] == full["polynomial"]
    assert levels["target_levels"] == nominal["level_intervals"]
    assert levels["nominal_tape"] == nominal["tape_sha"]
    assert levels["phase"] == [1, 5] and levels["omitted"] == [15, 17]
    assert full["reference_masses"] == chart["masses"]
    assert full["adm_lambda"] == chart["lambda_reference"]
    assert F(chart["masses"][2]) == F("0.000013073")
    assert F(poly["parameter_size"]) == F("1e-8") and full["panels"] == 72
    assert F(full["radius"]) == F(anchor["shooting_radius"]) == F("1e-16")
    assert F(anchor["nominal_distance_upper"]) < F(full["radius"])
    coverage(full, range(8))
    assert len(poly["coefficients"]) == 13 and all(len(row) == 2018 for row in poly["coefficients"])
    assert poly["exact_phase"] == {"1": "0", "5": chart["phase_y_d"]}
    for j in (1, 5):
        assert all(F(row[j]) == 0 for row in poly["coefficients"][1:])
    return chart, poly, anchor, levels, score["source_sha256"]["pilot31.py"]


def inverse_norm(two_rows):
    """Bound the spectral norm of the pseudoinverse via a 2-by-2 Gram matrix."""
    gram = two_rows * two_rows.transpose()
    left = gram[0, 0].lower()
    right = gram[1, 1].lower()
    off = gram[0, 1].abs_upper()
    # Apply the Rayleigh quotient to (|u|, |v|), off-diagonal -off.
    lower = (left + right - ((left - right)**2 + 4 * off**2).sqrt()) / 2
    assert lower > 0
    return (1 / lower.sqrt()).upper()


def outward(value, digits=12):
    assert value.is_finite() and value > 0
    scale = 10**digits
    return F(int((value * scale).upper().ceil().unique_fmpz()), scale)


def entrance(left, right):
    """Enclose the planar entrance, masses (star first) and lambda on [left,right]."""
    if not __debug__:
        raise RuntimeError("Section audit requires assertions enabled")
    left, right = F(left), F(right)
    assert -1 <= left <= right <= 1
    audit = audit_module()
    chart, poly, anchor, _, _ = inputs(audit)
    a = audit.rational
    s = a(left).union(a(right))
    masses = [A(1), *map(a, chart["masses"])]
    masses[3] += a(poly["parameter_size"]) * s
    lam = a(chart["lambda_reference"])
    uncertainty = A(0, a(anchor["shooting_radius"]).upper())
    plane = []
    for j in range(28):
        if j in (1, 5):
            plane.append(a(poly["exact_phase"][str(j)]))
            continue
        value = A(0)
        for row in reversed(poly["coefficients"]):
            value = value * s + a(row[j])
        plane.append(value + uncertainty)
    return plane, masses, lam


def horizontal(left, right, planar):
    """Return (P,G,L,N,O) as in the nominal horizontal chart with G=N^T O."""
    audit = audit_module()
    plane, masses, lam = entrance(left, right)
    if planar:
        field_pin = inputs(audit)[-1]
        state = [z for u, v in zip(plane[::2], plane[1::2]) for z in (u, v, A(0))]
        field = audit.raw_field(state, masses, lam, field_pin)
        clock = [z for u, v in zip(plane[::2], plane[1::2]) for z in (v, -u)]
        n = M([[field[i], c] for i, c in zip(audit.PLANAR, clock, strict=True)])
    else:
        n = M([[v, -u] for u, v in zip(plane[::2], plane[1::2])])
    omega = audit.symplectic(masses, 2 if planar else 1)
    g = n.transpose() * omega
    lift = g.transpose() * (g * g.transpose()).inv()
    projector = audit.identity(n.nrows()) - lift * g
    if planar:
        audit.zero(g * n, "time and rotation on the level leaf")
        projector -= n * (n.transpose() * n).inv() * n.transpose()
    else:
        assert (g * n)[0, 1] > 0
    assert all(z.is_finite() for z in projector.entries())
    return projector, g, lift, n, omega


def geometry(audit, data, corrupt, left, right):
    chart, _, anchor, levels, field_pin = data
    a = audit.rational
    plane, masses, lam = entrance(left, right)
    state = [z for u, v in zip(plane[::2], plane[1::2]) for z in (u, v, A(0))]
    values = audit.spatial_integrals(state, masses, lam)
    assert values[1] == values[2] == 0 and values[3] > 0
    assert values[0].overlaps(A(levels["target_levels"][0]))
    assert values[3].overlaps(A(levels["target_levels"][1]))
    low, high = map(F, anchor["axial_momentum_interval"])
    assert 0 < low < high and values[3].contains(a(low)) and values[3].contains(a(high))
    gradient = audit.gradients(state, masses, lam)
    horizontal = audit.select(gradient, [0, 3], audit.PLANAR)
    vertical = audit.select(gradient, [1, 2], audit.VERTICAL)
    audit.zero(audit.select(gradient, [0, 3], audit.VERTICAL), "even levels on odd directions")
    audit.zero(audit.select(gradient, [1, 2], audit.PLANAR), "odd levels on even directions")
    field = audit.raw_field(state, masses, lam, field_pin)
    assert all(field[i].contains(0) for i in audit.VERTICAL)
    clock = [z for u, v in zip(plane[::2], plane[1::2]) for z in (v, -u)]
    event = M([[field[i], c] for i, c in zip(audit.PLANAR, clock, strict=True)])
    form = audit.symplectic(masses, 2)
    signed_levels = M([horizontal.tolist()[0], [-v for v in horizontal.tolist()[1]]])
    audit.agree(event.transpose() * form, signed_levels, "dH and clockwise -dJz")
    audit.zero(horizontal * event, "event directions on the level leaf")
    phase_minor = audit.select(event, [1, 5], [0, 1]).det()
    level_minor = audit.select(horizontal, [0, 1], [15, 17]).det()
    assert not phase_minor.contains(0) and not level_minor.contains(0)
    tilts = M([[v, -u] for u, v in zip(plane[::2], plane[1::2])])
    if corrupt:
        for j in range(14):
            vertical[1, j] = -vertical[1, j]
    audit.check_angular_sign(vertical, tilts, audit.symplectic(masses, 1))
    pairing = vertical * tilts
    assert pairing[0, 1] > 0 and pairing[1, 0] < 0
    audit.agree(pairing, M([[0, values[3]], [-values[3], 0]]), "tilt pairing")
    planar = outward(inverse_norm(horizontal))
    normal = outward(inverse_norm(vertical))
    return dict(event=outward(inverse_norm(event.transpose())), level=max(planar, normal),
                planar_level=planar, normal_level=normal, momentum_lower=low, momentum_upper=high,
                mass_max=max([mass(1), *map(F, chart["masses"])]))


def certify(*, corrupt=False):
    if not __debug__:
        raise RuntimeError("Section audit requires assertions enabled")
    audit = audit_module()
    old_cap = ctx.cap
    try:
        with ctx.workprec(192):
            ctx.cap = 2
            data = inputs(audit)
            results = [geometry(audit, data, corrupt, F(left), F(right))
                       for left, right in zip(EDGES, EDGES[1:])]
            assert all(g["momentum_lower"] == results[0]["momentum_lower"] for g in results)
            return {k: max(g[k] for g in results) for k in results[0]}
    finally:
        ctx.cap = old_cap


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--corrupt", action="store_true", help="reverse dJy after loading")
    parser.add_argument("--missing-cell", action="store_true", help="omit one interior mass cell")
    args = parser.parse_args()
    full = audit_module().checked(ORBIT / "full-range-certificate.json", FULL_SHA)
    selected = list(range(len(full["cells"])))
    if args.missing_cell:
        selected.remove(4)
    checked = coverage(full, selected)
    print(json.dumps(dict(coverage=checked, geometry=certify(corrupt=args.corrupt)), default=str, indent=2))
