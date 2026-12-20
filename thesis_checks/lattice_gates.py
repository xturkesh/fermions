"""Base gates of spacetime lattices built from two-qudit dual-unitary gates."""
import numpy as np
from otoc_mcs import du_gate


def embed(g, i, n, d=2):
    """two-site gate g on sites (i,i+1) of n qudits (0-based)"""
    return np.kron(np.kron(np.eye(d ** i), g), np.eye(d ** (n - i - 2)))


def base_gate(layers, n, rng, gates=None, d=2):
    """layers: list (bottom first) of lists of bonds i (gate on qudits i,i+1, 0-based)."""
    U = np.eye(d ** n, dtype=complex)
    for layer in layers:
        for i in layer:
            g = du_gate(rng.uniform(0.1, 0.7), rng) if gates is None else gates(i)
            U = embed(g, i, n, d) @ U
    return U


PYRAMID4 = [[0, 2, 4, 6], [1, 3, 5], [2, 4], [3]]          # eq. (6.5), N=4
KAGOME = [[0, 2], [1]]                                      # eq. (6.4), N=2
PYRAMID3 = [[0, 2, 4], [1, 3], [2]]                         # eq. (6.12), N=3
