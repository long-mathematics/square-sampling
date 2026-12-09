#!/usr/bin/env python3
"""Exploratory, non-certified Laplacian spectrum of the complete n=4 graph.

Requires NumPy and SciPy. This is numerical evidence, not a rigorous spectral
certificate and not an all-order mixing result.
"""
import json
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

HERE = Path(__file__).resolve().parent
edges = np.loadtxt(HERE / 'magic4_cayley4_edges.tsv', dtype=int)
sources = np.r_[edges[:, 0], edges[:, 1]]
targets = np.r_[edges[:, 1], edges[:, 0]]
adjacency = coo_matrix((np.ones(len(sources)), (sources, targets)),
                       shape=(7040, 7040)).tocsr()
degrees = np.asarray(adjacency.sum(axis=1)).ravel()
laplacian = diags(degrees) - adjacency
initial = np.random.default_rng(20261119).standard_normal(7040)
values, vectors = eigsh(laplacian, k=6, which='SM', tol=1e-10, v0=initial)
weights = 1.0 / (2.0 * np.maximum(degrees[sources] + 1, degrees[targets] + 1))
weighted_adjacency = coo_matrix((weights, (sources, targets)),
                               shape=(7040, 7040)).tocsr()
weighted_laplacian = (diags(np.asarray(weighted_adjacency.sum(axis=1)).ravel())
                      - weighted_adjacency)
mh_values, mh_vectors = eigsh(weighted_laplacian, k=6, which='SM',
                             tol=1e-10, v0=initial)
result = {
    'vertices': 7040,
    'edges': len(edges),
    'degree_min': int(degrees.min()),
    'degree_max': int(degrees.max()),
    'laplacian_eigenvalues_numerical': values.tolist(),
    'residual_norms': [float(np.linalg.norm(laplacian @ vectors[:, i]
                                         - values[i] * vectors[:, i]))
                       for i in range(len(values))],
    'certified_spectral_bound': False,
    'random_seed': 20261119,
    'direct_metropolis_gap_numerical': float(mh_values[1]),
    'direct_metropolis_weighted_laplacian_eigenvalues': mh_values.tolist(),
    'direct_metropolis_eigenpair_residuals': [
        float(np.linalg.norm(weighted_laplacian @ mh_vectors[:, i]
                             - mh_values[i] * mh_vectors[:, i]))
        for i in range(len(mh_values))],
}
(HERE / 'magic4_spectral_experiment.json').write_text(
    json.dumps(result, indent=2) + '\n')
print(json.dumps(result, indent=2))
