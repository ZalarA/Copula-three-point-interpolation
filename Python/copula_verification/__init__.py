"""Exact computational supplement for three-point copula interpolation.

The public helpers use point labels 0, 1, 2; printed order strings use 1, 2, 3.
No third-party Python packages are required.
"""

from .orders import PERMS, canonical, order_orbits, ranks_from_orders
from .exact import basis_indices, enumerate_rays
from .polytope import DataPolytope, vertices

__all__ = [
    "PERMS", "canonical", "order_orbits", "ranks_from_orders",
    "basis_indices", "enumerate_rays", "DataPolytope", "vertices",
]
