"""Validated cubic correction to the squared norm of the nominal section map.

See HOMOLOGICAL.md. The inherited inputs are the planar eigenbasis defect
and the 12-dimensional vertical return from the E36 combined replay.
"""
import hashlib
import json
import os
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path

from flint import acb, acb_mat, arb, arb_mat, ctx


ARCHIVE = Path(os.environ.get("TRAPPIST_ARCHIVE", Path.home() / "codex-scratch"))
REPLAY = ARCHIVE / "orbit-combined-replay-20261129"
PINS = {
    "score36": "c1886cedc4da3f83126de6625e39d161af68df5528ce0e3e29c18f4053aefce9",
    "spectrum": "c967aba257ae75c9bf2ac961c19bb0b2debf0e7149b552b27cfaffe1bae2e5c3",
    "assembly": "fa7c253107b54ed44b277ad69d1882e041ff5f4a08774c6e65eb898290b12cbe",
    "crosscheck": "6eba9a9119adf7fe2f9997b2da0e1b0f213f491c52f7e167a8af0b7d3c388c03",
}


def read(path, expected):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"homological input hash mismatch: {path}")
    return json.loads(data)


def rational(x):
    return arb(x.numerator) / x.denominator


def interval(pair):
    lo, hi = (arb(tuple(map(int, v))) for v in pair)
    assert lo <= hi
    return lo.union(hi)


def spectral_inputs():
    score, planar, assembly, check = (
        read(REPLAY / f"{name}.json", pin) for name, pin in PINS.items()
    )
    assert planar["root"] == score["center"]
    assert check["assembly_sha256"] == PINS["assembly"]
    assert check["dimension"] == assembly["dimensions"] == 12
    assert set(assembly["pins"]) == set(map(str, range(72)))
    pilot = ARCHIVE / "orbit-e39-vertical-pilot"
    matrix0 = read(pilot / "matrix0.json", assembly["pins"]["0"])
    vertical0 = read(pilot / "0.json", matrix0["columns"]["0"])
    assert all(vertical0["pins"][k] == score[k] for k in ("center", "chart"))

    centers = [
        acb(*(rational(F.from_float(float.fromhex(v))) for v in z))
        for z in planar["proposal"]["c"]
    ]
    assert len(centers) == 24
    error = arb_mat([[interval(v).upper() for v in row] for row in planar["abs_defect"]])
    assert error.nrows() == error.ncols() == 24
    assert all(e >= 0 for e in error.entries())

    # Replay the vertical basis change, using its stored dyadic proposal.
    q = arb_mat(12, 12, list(map(interval, assembly["methods"]["telescoped"]["matrix"])))
    v = acb_mat(12, 12, [acb(interval(a), interval(b)) for a, b in check["basis"]])
    transformed = v.inv() * acb_mat(q) * v
    vertical = [
        acb(transformed[i, i].real.mid(), transformed[i, i].imag.mid()) for i in range(12)
    ]
    radii = [
        sum(abs(z - (vertical[i] if i == j else 0)).upper()
            for j, z in enumerate(row)).upper()
        for i, row in enumerate(transformed.tolist())
    ]
    return centers, error, vertical, radii


def isolated_radii(centers, error):
    """Use a different positive diagonal similarity for each isolated disk."""
    radii = []
    for i, z in enumerate(centers):
        rest = [j for j in range(len(centers)) if j != i]
        r = (error[i, i] * 1.0625 + arb(2) ** -44).upper()
        # Strict weighted row inequalities exclude every point of this
        # circle from the spectrum even during the homotopy D+tE.
        matrix = arb_mat([
            [(abs(z - centers[j]).lower() - r if j == k else 0) - error[j, k]
             for k in rest] for j in rest
        ])
        rhs = arb_mat([[error[j, i] + arb(2) ** -72] for j in rest])
        v = matrix.solve(rhs).entries()
        v.insert(i, arb(1))
        assert all(t > 0 for t in v)
        for j, row in enumerate(error.tolist()):
            distance = r if i == j else abs(z - centers[j]).lower() - r
            assert sum(e * w for e, w in zip(row, v, strict=True)) < distance * v[j]
        radii.append(r)
    return radii


def angle_limits(centers, radii, low, high):
    for i, (z, r) in enumerate(zip(centers, radii, strict=True)):
        assert 0 < r < abs(z.imag).lower()
        assert all(abs(z - centers[j]) > r + radii[j] for j in range(i))
        # For a unitary eigenvalue use the chord to 1.
        chord = abs(1 - z)
        assert chord - r > 2 * (rational(low) / 2).sin()
        assert chord + r < 2 * (rational(high) / 2).sin()


def triple_gaps(centers, radii):
    """Independent ordinary small-divisor diagnostic, without any inversion."""
    gaps = {0: arb(2), 2: arb(2)}
    for i, j, k in combinations_with_replacement(range(36), 3):
        count = (i >= 24) + (j >= 24) + (k >= 24)
        if count not in gaps:
            continue
        a, b, c = centers[i], centers[j], centers[k]
        # Expand about the three disk centers, retaining all cross terms.
        x, y, z = radii[i], radii[j], radii[k]
        loss = (abs(a) + x) * (abs(b) + y) * (abs(c) + z) - abs(a * b * c)
        gaps[count] = min(gaps[count], (abs(1 - a * b * c) - loss).lower())
    return gaps


def bounds():
    if not __debug__:
        raise RuntimeError("Enable assertions for the homological check")
    with ctx.workprec(192):
        centers, error, normal, vertical_radii = spectral_inputs()
        planar_radii = isolated_radii(centers, error)
        low, high = F("0.02078"), F("0.49761")
        angle_limits(centers, planar_radii, low, high)
        angle_limits(normal, vertical_radii, low, high)
        gaps = triple_gaps(centers + normal, planar_radii + vertical_radii)
        planar_gap, spatial_gap = F("0.000121"), F("0.0049")
        assert gaps[0] > rational(planar_gap) and gaps[2] > rational(spatial_gap)

        ratio = F("1.0426")
        alpha = rational(high)
        assert alpha < rational(ratio) * alpha.sin()
        assert alpha * 3 / 2 < arb.pi()
        # Positive-coefficient majorant for D/(2 sinh(D/2)).
        x = 3 * alpha / 2
        assert x.sin() > 0
        bound = (2 * x / (3 * rational(low) * x.sin())).upper()
        cubic_B = F(int((bound * 10**6).ceil().unique_fmpz()), 10**6)
        assert rational(cubic_B) >= bound
        return dict(angle_lo=low, angle_hi=high, metric_lo=F(1), metric_hi=ratio,
                    cubic_B=cubic_B, cubic_T=2 * high / 3,
                    planar_gap=planar_gap, spatial_gap=spatial_gap)


if __name__ == "__main__":
    print(json.dumps({k: str(v) for k, v in bounds().items()}, indent=2))
