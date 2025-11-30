import numpy as np
from typing import List

from .newton import NewtonRaphson
from ..case import Case, Bus, Branch

class PQDecoupled(NewtonRaphson):
    def __init__(self, tolerance, max_iteration):
        super().__init__(tolerance, max_iteration)

    def solve(self, case: Case):
        Y = self.build_ybus(case.bus, case.branch)
        pv_index, pq_index, ref_index, v_init, p_spec, q_spec = self.prepare_case(case.bus, case.base_mva)
        pv_pq_index = pv_index + pq_index

        S = p_spec + q_spec * 1.0j
        V = v_init
        BP = self.build_bp(case.bus, case.branch, Y, pv_index, pq_index)
        BQ = self.build_bq(case.bus, case.branch, Y, pv_index, pq_index)

        BP_inv = np.linalg.inv(BP)
        BQ_inv = np.linalg.inv(BQ)

        FP, FQ = self.build_fp_fq_vector(Y, S, V, pv_index, pq_index)

        converged = False
        iteration = 0
        while not converged and iteration < self.max_iteration:
            iteration += 1

            dX = np.block([
                -BP_inv @ (FP / (V[pv_pq_index].real ** 2)),
                -BQ_inv @ (FQ / V[pq_index].real)
            ])
            V = self.build_v_from_dx(V, dX, pv_index, pq_index)

            # Calc F
            FP, FQ = self.build_fp_fq_vector(Y, S, V, pv_index, pq_index)

            # Check converge
            r = np.linalg.norm(np.block([FP, FQ]))
            if r < self.tolerance:
                converged = True

            # Record data
            self.plot_data['err'].append(r)

        self.finish_powerflow(case, Y, S, V)
        return V, converged, iteration

    def build_fp_fq_vector(self, Y: np.ndarray, S: np.ndarray, V: np.ndarray, pv_index: List[int], pq_index: List[int]):
        pv_pq_index = pv_index + pq_index
        F0 = S - (Y @ V).conj() * V
        # [ P(PV) P(PQ) Q(PQ) ]
        FP, FQ = F0.real[pv_pq_index], F0.imag[pq_index]
        return FP, FQ

    def build_bp(self, buses: List[Bus], branches: List[Branch], Y: np.ndarray, pv_index: List[int], pq_index: List[int]) -> np.ndarray:
        pv_pq_index = pv_index + pq_index
        return Y.imag[np.ix_(pv_pq_index, pv_pq_index)]

    def build_bq(self, buses: List[Bus], branches: List[Branch], Y: np.ndarray, pv_index: List[int], pq_index: List[int]) -> np.ndarray:
        return Y.imag[np.ix_(pq_index, pq_index)]
