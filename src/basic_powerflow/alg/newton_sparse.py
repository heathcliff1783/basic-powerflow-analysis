import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve, splu
from typing import List

from .base_sparse import SparseAlgorithm
from .newton import NewtonRaphson
from ..case import Case, Bus, Branch

class NewtonRaphsonSparse(SparseAlgorithm, NewtonRaphson):
    def __init__(self, tolerance, max_iteration):
        super().__init__(tolerance, max_iteration)

    def solve(self, case: Case):
        Y = self.build_ybus(case.bus, case.branch)
        pv_index, pq_index, ref_index, v_init, p_spec, q_spec = self.prepare_case(case.bus, case.base_mva)

        S = p_spec + q_spec * 1.0j
        V = v_init
        F = self.build_f_vector(Y, S, V, pv_index, pq_index)

        converged = False
        iteration = 0
        while not converged and iteration < self.max_iteration:
            iteration += 1

            # Build J
            J = self.build_jacobian(Y, V, pv_index, pq_index)

            mdo, rmdo = self.minimal_degree_ordering(J)
            J_order = J[mdo][:, mdo]
            LU = splu(J_order, permc_spec='NATURAL')

            # Step
            try:
                dX = LU.solve(-F[mdo])[rmdo]
            except np.linalg.LinAlgError:
                raise ValueError('|J| = 0!')
            V = self.build_v_from_dx(V, dX, pv_index, pq_index)

            # Calc F
            F = self.build_f_vector(Y, S, V, pv_index, pq_index)

            # Check converge
            r = np.linalg.norm(F)
            if r < self.tolerance:
                converged = True

            # Record data
            self.plot_data['err'].append(np.linalg.norm(F))

        self.finish_powerflow(case, Y, S, V)
        return V, converged, iteration

    def build_jacobian(self, Y: sp.csr_matrix, V: np.ndarray, pv_index: List[int], pq_index: List[int]) -> sp.csr_matrix:
        n_pq = len(pq_index)
        n_pv = len(pv_index)
        pv_pq_index = pv_index + pq_index

        S = (Y @ V).conj() * V
        Vm = np.abs(V)
        Va = np.angle(V)

        data = []
        rows = []
        cols = []

        # Build J11 = dP/dVa
        for i_idx, i in enumerate(pv_pq_index):
            for j_idx, j in enumerate(pv_pq_index):
                if i == j:
                    self.append_sparse_helper(
                        data, rows, cols,
                        i_idx, j_idx,
                        S[i].imag + Y[i, i].imag * Vm[i] * Vm[i]
                    )
                else:
                    theta = Va[i] - Va[j]
                    self.append_sparse_helper(
                        data, rows, cols,
                        i_idx, j_idx,
                        -Vm[i] * Vm[j] * (Y[i, j].real * np.sin(theta) - Y[i, j].imag * np.cos(theta))
                    )

        # Build J12 = dP/dVm
        for i_idx, i in enumerate(pv_pq_index):
            for j_idx, j in enumerate(pq_index):
                if i == j:
                    self.append_sparse_helper(
                        data, rows, cols,
                        i_idx, j_idx + n_pv + n_pq,
                        -S[i].real - Y[i, i].real * Vm[i] * Vm[i]
                    )
                else:
                    theta = Va[i] - Va[j]
                    self.append_sparse_helper(
                        data, rows, cols,
                        i_idx, j_idx + n_pv + n_pq,
                        -Vm[i] * Vm[j] * (Y[i, j].real * np.cos(theta) + Y[i, j].imag * np.sin(theta))
                    )

        # Build J21 = dQ/dVa
        for i_idx, i in enumerate(pq_index):
            for j_idx, j in enumerate(pv_pq_index):
                if i == j:
                    self.append_sparse_helper(
                        data, rows, cols,
                        i_idx + n_pv + n_pq, j_idx,
                        -S[i].real + Y[i, i].real * Vm[i] * Vm[i]
                    )
                else:
                    theta = Va[i] - Va[j]
                    self.append_sparse_helper(
                        data, rows, cols,
                        i_idx + n_pv + n_pq, j_idx,
                        Vm[i] * Vm[j] * (Y[i, j].real * np.cos(theta) + Y[i, j].imag * np.sin(theta))
                    )

        # Build J22 = dQ/dVm
        for i_idx, i in enumerate(pq_index):
            for j_idx, j in enumerate(pq_index):
                if i == j:
                    self.append_sparse_helper(
                        data, rows, cols,
                        i_idx + n_pv + n_pq,
                        j_idx + n_pv + n_pq,
                        -S[i].imag + Y[i, i].imag * Vm[i] * Vm[i]
                    )
                else:
                    theta = Va[i] - Va[j]
                    self.append_sparse_helper(
                        data, rows, cols,
                        i_idx + n_pv + n_pq,
                        j_idx + n_pv + n_pq,
                        -Vm[i] * Vm[j] * (Y[i, j].real * np.sin(theta) - Y[i, j].imag * np.cos(theta))
                    )

        # Build J
        J = sp.csr_matrix((data, (rows, cols)), shape=(n_pv + 2 * n_pq, n_pv + 2 * n_pq), dtype=float)

        return J

    def append_sparse_helper(self, data: List[float], rows: List[int], cols: List[int], i: int, j: int, d: float):
        if d == 0: return
        rows.append(i)
        cols.append(j)
        data.append(d)
