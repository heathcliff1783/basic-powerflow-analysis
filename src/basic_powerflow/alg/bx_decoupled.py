import numpy as np
from typing import List

from .pq_decoupled import PQDecoupled
from ..case import Case, Bus, Branch, BranchType

class BXDecoupled(PQDecoupled):
    def __init__(self, tolerance, max_iteration):
        super().__init__(tolerance, max_iteration)

    def build_bp(self, buses: List[Bus], branches: List[Branch], Y: np.ndarray, pv_index: List[int], pq_index: List[int]) -> np.ndarray:
        n = len(buses)
        pv_pq_index = pv_index + pq_index
        BP = np.zeros(shape=(n, n), dtype=float)

        for branch in branches:
            from_index = branch.from_bus - 1
            to_index = branch.to_bus - 1

            z = branch.line_r + 1.0j * branch.line_x
            y = 1.0 / z

            BP[from_index, to_index] -= y.imag
            BP[to_index, from_index] -= y.imag
            BP[from_index, from_index] += y.imag
            BP[to_index, to_index] += y.imag

        return BP[np.ix_(pv_pq_index, pv_pq_index)]

    def build_bq(self, buses: List[Bus], branches: List[Branch], Y: np.ndarray, pv_index: List[int], pq_index: List[int]) -> np.ndarray:
        n = len(buses)
        BQ = np.zeros(shape=(n, n), dtype=float)

        for bus in buses:
            bus_index = bus.number - 1
            assert bus_index >= 0 and bus_index < n

            y_shunt = bus.shunt_b
            BQ[bus_index, bus_index] += y_shunt

        for branch in branches:
            from_index = branch.from_bus - 1
            to_index = branch.to_bus - 1

            y = -1.0 / branch.line_x
            y_self = y + 0.5 * branch.line_b

            if branch.type == BranchType.LINE:
                BQ[from_index, to_index] -= y
                BQ[to_index, from_index] -= y
                BQ[from_index, from_index] += y_self
                BQ[to_index, to_index] += y_self
            else:
                BQ[from_index, to_index] -= y / branch.trans_ratio
                BQ[to_index, from_index] -= y / branch.trans_ratio
                BQ[from_index, from_index] += y_self / (branch.trans_ratio ** 2)
                BQ[to_index, to_index] += y_self


        return BQ[np.ix_(pq_index, pq_index)]
