"""Batched lattice queries for the GAP real-space entry point."""
import math

from . import Backend, LatticeModel, classify_real_space
from .core import json_safe
from .geometry import finite_ball_sites
from .numerics import Inconclusive
from .parameterization import HemisphereParameterization


def handle_lattice(request, decode_scalar, decode_matrix):
    def real(x):
        if x[0] == 1:
            numerator, denominator = x[1][0]
            try:
                return numerator / denominator
            except OverflowError as error:
                raise ValueError("coordinate exceeds the finite numerical range") from error
        value, error = decode_scalar(x)
        if not math.isfinite(value.real) or abs(value.imag) > error:
            raise ValueError("lattice coordinates and radius must be finite and real")
        return value.real

    def point(x):
        return tuple(real(v) for v in x)

    sites = [point(x) for x in request["sites"]]
    kind = request["kind"]
    if kind == "window":
        radius = real(request["radius"])
        theta = HemisphereParameterization(radius, request["dimension"])
        try:
            finite_ball_sites(sites, theta, radius, request["max_sites"])
        except Inconclusive as error:
            return dict(status="resource_limit", reason=str(error), certified=False)
        return dict(status="window", active=[i for i, x in enumerate(sites, 1) if theta.contains(x)])

    if kind != "classify":
        raise ValueError("unknown lattice request kind")
    backend = Backend(request["backend"])
    reference = decode_matrix(request["reference"])
    generators = [decode_matrix(row) for row in request["generators"]]
    adjacency = {}
    blocks = {}
    for x, edges, row in zip(sites, request["edges"], request["blocks"], strict=True):
        adjacency[x] = [sites[i - 1] for i in edges]
        for y, encoded in zip(adjacency[x], row, strict=True):
            blocks[x, y] = encoded
    model = LatticeModel(reference, generators, lambda radius: sites, adjacency.__getitem__,
                         lambda x, y: decode_matrix(blocks[x, y]), name="GAP lattice model")
    options = dict(request["options"])
    for key in ("atol", "rtol"):
        options[key] = float(options[key])
    result = classify_real_space(backend, model, R=real(request["radius"]), **options)
    response = dict(status=result.status, diagnostics=json_safe(result.diagnostics), certified=False,
                    moduli=backend.moduli, coordinate_basis="complete-wa-reference-grading")
    if result.status == "classified":
        response["coordinates"] = result.label["coordinates"]
        response["gap_estimate"] = result.diagnostics["numerical"]["gap_estimate"]
    elif "reason" in result.diagnostics:
        response["reason"] = result.diagnostics["reason"]
    return response
