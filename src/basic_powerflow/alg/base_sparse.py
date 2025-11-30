import numpy as np
import scipy.sparse as sp
from typing import List, Dict
from numpy.typing import NDArray

from ..case import Case, Bus, Branch, BusType
from .base import BaseAlgorithm

class SparseAlgorithm(BaseAlgorithm):
    def __init__(self, tolerance, max_iteration):
        super().__init__(tolerance, max_iteration)

    def build_ybus(self, buses: List[Bus], branches: List[Branch]) -> sp.csr_matrix:
        y_bus = super().build_ybus(buses, branches)
        y_bus_sparse = sp.csr_matrix(y_bus)
        return y_bus_sparse

    def minimal_degree_ordering(self, A: sp.csr_matrix):
        n = A.shape[0]
        order = []
        remaining = []

        degrees = np.zeros(n, dtype=int)
        for i in range(n):
            degrees[i] = A[i].nnz
            if degrees[i] > 0:
                remaining.append(i)

        while remaining:
            # Select the node with minimal degree.
            min_degree = np.inf
            min_node = -1
            for node in remaining:
                if degrees[node] < min_degree:
                    min_degree = degrees[node]
                    min_node = node

            if min_node == -1:
                break

            order.append(min_node)
            remaining.remove(min_node)

            # Update neighbours.
            for neighbor in A[min_node].indices:
                if neighbor in remaining:
                    degrees[neighbor] -= 1

        # Create reverse order
        reverse_order = [0 for i in range(len(order))]
        for i, x in enumerate(order):
            reverse_order[x] = i

        return order, reverse_order
