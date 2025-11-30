import numpy as np
from typing import List

from .pq_decoupled import PQDecoupled
from ..case import Case, Bus, Branch, BranchType

class XBDecoupled(PQDecoupled):
    def __init__(self, tolerance, max_iteration):
        super().__init__(tolerance, max_iteration)

    def build_bp(self, buses: List[Bus], branches: List[Branch], Y: np.ndarray, pv_index: List[int], pq_index: List[int]) -> np.ndarray:
        n = len(buses)
        pv_pq_index = pv_index + pq_index
        BP = np.zeros(shape=(n, n), dtype=float)

        for branch in branches:
            from_index = branch.from_bus - 1
            to_index = branch.to_bus - 1

            y = -1.0 / branch.line_x

            BP[from_index, to_index] -= y
            BP[to_index, from_index] -= y
            BP[from_index, from_index] += y
            BP[to_index, to_index] += y

        return BP[np.ix_(pv_pq_index, pv_pq_index)]

    def build_bq(self, buses: List[Bus], branches: List[Branch], Y: np.ndarray, pv_index: List[int], pq_index: List[int]) -> np.ndarray:
        return Y.imag[np.ix_(pq_index, pq_index)]
