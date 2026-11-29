"""Complete finite balls, local queries, and finite point-group actions."""
from collections import OrderedDict
import math
import numpy as np
from scipy.spatial import cKDTree
from .backend import check_zero
from .numerics import Ball, IV, Inconclusive, exact_interval

def _positive_integer(value, name):
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise ValueError(name+' must be a positive integer')
    return value


def finite_ball_sites(raw_sites, sampler, radius, budget):
    result = []
    for raw in raw_sites:
        point = tuple(raw)
        if len(point) != sampler.dimension or any(not math.isfinite(v) for v in point):
            raise ValueError('invalid effective site coordinates')
        coordinates = sampler.coordinates(point)
        norm = IV.sqrt(sum((v**2 for v in coordinates), IV.mpf(0)))
        if norm.a > exact_interval(radius).b + exact_interval(sampler.boundary_tolerance):
            raise ValueError('site enumerator returned a point beyond its ball')
        result.append(point)
        if len(result) > budget:
            raise Inconclusive('resource limit: complete site enumeration exceeds its budget')
    if len(set(result)) != len(result):
        raise ValueError('site enumeration contains duplicate points')
    return sorted(result)


class LocalInput:
    def __init__(self, backend, model, sampler, *, max_queries, max_neighbors):
        self.backend, self.model, self.sampler = backend, model, sampler
        self.max_queries = _positive_integer(max_queries, 'max_queries')
        self.max_neighbors = _positive_integer(max_neighbors, 'max_neighbors')
        self.queries, self.adjacency = OrderedDict(), {}
        self.query_count = self.symmetry_checks = 0
        self.internal_dimension = len(model.reference.value if isinstance(model.reference, Ball) else model.reference)

    def sites(self, radius, budget):
        return finite_ball_sites(self.model.sites_in_ball(radius), self.sampler, radius, budget)

    def neighbors(self, x):
        if x in self.adjacency:
            return self.adjacency[x]
        result = {x}
        for raw in self.model.neighbors(x):
            y = tuple(raw)
            if len(y) != self.backend.dimension or any(not math.isfinite(v) for v in y):
                raise ValueError('invalid neighbor coordinate')
            a, b = self.sampler.coordinates(x), self.sampler.coordinates(y)
            distance = IV.sqrt(sum(((u-v)**2 for u, v in zip(a, b)), IV.mpf(0)))
            if self.model.bounds is not None and distance.a > exact_interval(self.model.bounds.propagation).b:
                raise ValueError('neighbor lies beyond the supplied propagation bound')
            result.add(y)
            if len(result) > self.max_neighbors:
                raise Inconclusive('resource limit: neighbor enumeration exceeds its budget')
        self.adjacency[x] = sorted(result)
        return self.adjacency[x]

    def query(self, x, y):
        key = x, y
        if key not in self.queries:
            if self.query_count >= self.max_queries:
                raise Inconclusive('resource limit: local-query budget exhausted')
            raw = self.model.block(x, y)
            block = raw if isinstance(raw, Ball) else Ball(raw, self.model.bounds.query_error if self.model.bounds is not None else 0.)
            if block.shape != (self.internal_dimension, self.internal_dimension):
                raise ValueError('local query returned the wrong internal dimension')
            self.queries[key] = block
            self.query_count += 1
            if len(self.queries) > 4096:
                self.queries.popitem(last=False)
        return self.queries[key]

    def hermitian(self, x, y):
        block = self.query(x, y)
        check_zero(block-self.query(y, x).adjoint(), 'queried Hamiltonian is not self-adjoint')
        return block


def site_permutations(data, sites):
    backend, sampler = data.backend, data.sampler
    if not sites:
        return [[] for _ in range(backend.order)]
    tree = cKDTree(np.asarray(sites, float)) if backend.dimension else None
    permutations = []
    for rho in backend.spatial_action:
        permutation = []
        for x in sites:
            if backend.dimension:
                target = rho.value.real@np.asarray(x)
                distance, index = tree.query(target)
                tolerance = (rho.error*math.sqrt(sum(v*v for v in x))
                    +1e-12*(1+float(np.linalg.norm(target))))
                tolerance += sum(float(v.b-v.a) for v in sampler.coordinates(x))
                if distance > tolerance:
                    raise ValueError('finite ball is not invariant under the supplied point group')
            else:
                index = 0
            permutation.append(int(index))
        if len(set(permutation)) != len(sites):
            raise ValueError('spatial group does not permute the complete finite ball')
        permutations.append(permutation)
    for g in range(backend.order):
        for h in range(backend.order):
            if [permutations[g][i] for i in permutations[h]] != permutations[backend.table[g][h]]:
                raise ValueError('finite spatial permutations fail the exact group law')
    return permutations


