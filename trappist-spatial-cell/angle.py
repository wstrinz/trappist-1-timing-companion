"""Exclude an eigenangle crossing by a signed polynomial adjoint identity."""
import argparse
import hashlib
import importlib.util
import json
from fractions import Fraction as F
from pathlib import Path

from flint import acb, acb_mat as C, arb as A, arb_mat as M, ctx


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent / "trappist-full-orbit"
NOMINAL = HERE.parent / "trappist-spatial-returns" / "homological.py"
FULL = "b24ffcde6bfff2e3e9c1994adcf59cc3e11c67b3d0dc47a8dce32a9c42102a5d"
HOMOLOGICAL = "b31ef91eba6edbc8f900bc490415b1bd5656a1675ebe400a0eb37f7d29cb5a84"
ANGLE = F("0.51")
DEGREE = 12


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, pin):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != pin:
        raise ValueError(f"Angle input hash mismatch: {path}")
    return json.loads(raw)


def rational(v):
    x = F(v)
    return A(x.numerator) / x.denominator


def ceiling(x):
    assert x.is_finite() and x >= 0
    return str(F(int((x * 10**14).upper().ceil().unique_fmpz()), 10**14))


def row_norm(matrix):
    return max(sum(abs(v).upper() for v in row).upper() for row in matrix.tolist())


def nominal_angle():
    if digest(NOMINAL) != HOMOLOGICAL:
        raise ValueError("Unexpected nominal angle checker")
    spec = importlib.util.spec_from_file_location("_nominal_angles", NOMINAL)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    cap = module.bounds()["angle_hi"]
    assert 0 < cap < ANGLE and rational(11 * ANGLE) < 2 * A.pi()
    return cap


def inputs(mode, full):
    cyclic = read(ROOT / f"family-{mode}-cyclic-green.json", full["shifted"][mode])
    seg = read(ROOT / f"family-{mode}-segments.json", cyclic["segments"])
    poly = read(ROOT / "family-polynomial.json", full["polynomial"])
    folder = ROOT / ("node-models" if mode == "planar" else "normal-models")
    models = []
    assert len(seg["models"]) == len(poly["nodes"]) == 13
    for i, pin in enumerate(seg["models"]):
        model = read(folder / f"{i:02}.json", pin)
        node = read(ROOT / "family-nodes" / f"{i:02}.json", model["node_sha"])
        assert node["normalized_mass"] == poly["nodes"][i] and model["node"] == i
        assert len(model["matrix"]) == 72
        models.append(model["matrix"])

    cell = full["cells"][4]
    assert cell["interval"] == ["0", "1/3"] and F(cell["slack"]) > 0
    bounds = {digest(p): p for p in (ROOT / "family-columns").glob(f"{mode}-*/??/bound*.json")}
    errors = []
    for k, pin in enumerate(cell["derivative_bounds"][mode]):
        rec = read(bounds[pin], pin)
        assert rec["mode"] == mode and rec["panel"] == k
        assert rec["models"] == seg["models"] and rec["polynomial"] == full["polynomial"]
        assert F(rec["state_radius"]) == F(full["radius"])
        left, right = map(F, rec["normalized_interval"])
        assert left <= 0 and right >= F(1, 3)
        assert len(rec["row_error"]) == (28 if mode == "planar" else 14)
        errors.append(max(A(v).upper() for v in rec["row_error"]))
    assert len(errors) == 72 and min(errors) >= 0
    return (list(map(rational, poly["nodes"])), models, errors,
            A(seg["prefix"]).upper(), A(seg["largest_segment"]).upper())


def interpolation(source, target):
    def entry(t, j):
        result = A(1)
        for i, s in enumerate(source):
            if i != j:
                result *= (t-s) / (source[j]-s)
        return result
    return M([[entry(t, j) for j in range(len(source))] for t in target])


def model_panels(nodes, models, grid, dim):
    """Enclose the actual archived polynomial on the residual test grid."""
    weights = interpolation(nodes, grid)
    panels = []
    for k in range(72):
        rows = [model[k] for model in models]
        assert all(len(x) == dim and all(len(row) == dim for row in x) for x in rows)
        data = M([[A(v) for row in matrix for v in row] for matrix in rows])
        panels.append([M(dim, dim, row) for row in (weights * data).tolist()])
    return panels


def shifted_test(mode, full):
    nodes, models, errors, prefix, inside = inputs(mode, full)
    dim = 28 if mode == "planar" else 14
    identity = C([[int(i == j) for j in range(dim)] for i in range(dim)])
    z = acb(0, rational(ANGLE)).exp()
    grid = [(1 + (A.pi()*j/(2*DEGREE)).cos())/6 for j in range(2*DEGREE+1)]
    panels = model_panels(nodes, models, grid, dim)
    weights = C(interpolation(grid[::2], grid[1::2]))

    def expand(values):
        # Interpolation of exact dyadic matrix data at the even-index nodes.
        extra = (weights * C([v.entries() for v in values])).tolist()
        result = []
        for v, row in zip(values[:-1], extra, strict=True):
            result.extend((v, C(dim, dim, row)))
        return result + [values[-1]]

    # Midpoints only select a candidate. We validate the adjoint identities
    # as polynomials at all 2d+1 nodes, including the discarded odd nodes.
    proposals = []
    for j in range(0, len(grid), 2):
        product = panels[0][j].mid()
        for panel in panels[1:]:
            product = (panel[j].mid() * product).mid()
        proposals.append((C(product) - z*identity).inv().mid())
    initial = expand(proposals)
    current = initial
    gain = []
    defects = []
    for k in reversed(range(72)):
        gain.append(max(map(row_norm, current[::2])))
        propagated = [r * C(p) for r, p in zip(current, panels[k], strict=True)]
        previous = expand([p.mid() for p in propagated[::2]]) if k else [
            identity + z*r for r in initial
        ]
        defects.append(max(row_norm(p-r) for p, r in zip(propagated, previous, strict=True)))
        current = previous
    gain.reverse()
    defects.reverse()
    physical = (A(2*DEGREE).sqrt() * sum(g*e for g, e in zip(gain, errors, strict=True))).upper()
    residual = (A(4*DEGREE).sqrt() * sum(defects)).upper()
    direct = (inside * sum(errors[:-1])).upper()
    test = (direct + prefix*(physical + residual)).upper()
    print(mode, "direct", float(direct), "physical", float(physical),
          "residual", float(residual), "Neumann", float(test), flush=True)
    if not test < 1:
        raise ArithmeticError(f"{mode} crossing inequality failed at {ANGLE}: {test}")
    return dict(physical=ceiling(physical), residual=ceiling(residual), direct=ceiling(direct),
                prefix=ceiling(prefix), neumann=ceiling(test))


def certify():
    if not __debug__:
        raise RuntimeError("Enable assertions for the eigenangle proof")
    with ctx.workprec(144):
        full = read(ROOT / "full-range-certificate.json", FULL)
        assert full["panels"] == 72 and F(full["radius"]) == F("1e-16")
        limit = nominal_angle()
        return dict(source=FULL, nominal_checker=HOMOLOGICAL, normalized_interval=["0", "1/3"],
                    degree=DEGREE, nominal=str(limit), angle_hi=str(ANGLE),
                    planar=shifted_test("planar", full), normal=shifted_test("normal", full))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = certify()
    path = HERE / "angle.json"
    if args.write:
        temp = path.with_suffix(".tmp")
        temp.write_bytes((json.dumps(result, indent=2, sort_keys=True) + "\n").encode())
        temp.replace(path)
    else:
        assert result == json.loads(path.read_bytes())
    print("Verified uniform eigenangle bound", ANGLE, digest(path), flush=True)
