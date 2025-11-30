import numpy as np
from typing import List

from .base import BaseAlgorithm
from ..case import Case, Bus, Branch

class NewtonRaphson(BaseAlgorithm):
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

            # Step
            try:
                dX = np.linalg.solve(J, -F)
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

    def build_f_vector(self, Y: np.ndarray, S: np.ndarray, V: np.ndarray, pv_index: List[int], pq_index: List[int]):
        pv_pq_index = pv_index + pq_index
        F0 = S - (Y @ V).conj() * V
        # [ P(PV) P(PQ) Q(PQ) ]
        F = np.block([F0.real[pv_pq_index], F0.imag[pq_index]])
        return F

    def build_v_from_dx(self, V: np.ndarray, dX: np.ndarray, pv_index: List[int], pq_index: List[int]):
        n_pq = len(pq_index)
        n_pv = len(pv_index)
        Vm = np.abs(V)
        Va = np.angle(V)
        # [ dVa(PV) dVa(PQ) dVm(PQ) ]
        Va[pv_index] += dX[range(0, n_pv)]
        Va[pq_index] += dX[range(n_pv, n_pv + n_pq)]
        Vm[pq_index] += dX[range(n_pv + n_pq, n_pv + n_pq + n_pq)]
        return Vm * np.exp(1.0j * Va)

    def build_jacobian(self, Y: np.ndarray, V: np.ndarray, pv_index: List[int], pq_index: List[int]):
        n_pq = len(pq_index)
        n_pv = len(pv_index)
        pv_pq_index = pv_index + pq_index

        J11 = np.zeros((n_pv + n_pq, n_pv + n_pq), dtype=float)
        J12 = np.zeros((n_pv + n_pq, n_pq), dtype=float)
        J21 = np.zeros((n_pq, n_pv + n_pq), dtype=float)
        J22 = np.zeros((n_pq, n_pq), dtype=float)

        S = (Y @ V).conj() * V
        Vm = np.abs(V)
        Va = np.angle(V)

        # Build J11 = dP/dVa
        for i_idx, i in enumerate(pv_pq_index):
            for j_idx, j in enumerate(pv_pq_index):
                if i == j:
                    J11[i_idx, j_idx] = S[i].imag + Y[i, i].imag * Vm[i] * Vm[i]
                else:
                    theta = Va[i] - Va[j]
                    J11[i_idx, j_idx] = -Vm[i] * Vm[j] * (Y[i, j].real * np.sin(theta) - Y[i, j].imag * np.cos(theta))

        # Build J12 = dP/dVm
        for i_idx, i in enumerate(pv_pq_index):
            for j_idx, j in enumerate(pq_index):
                if i == j:
                    J12[i_idx, j_idx] = -S[i].real - Y[i, i].real * Vm[i] * Vm[i]
                else:
                    theta = Va[i] - Va[j]
                    J12[i_idx, j_idx] = -Vm[i] * Vm[j] * (Y[i, j].real * np.cos(theta) + Y[i, j].imag * np.sin(theta))

        # Build J21 = dQ/dVa
        for i_idx, i in enumerate(pq_index):
            for j_idx, j in enumerate(pv_pq_index):
                if i == j:
                    J21[i_idx, j_idx] = -S[i].real + Y[i, i].real * Vm[i] * Vm[i]
                else:
                    theta = Va[i] - Va[j]
                    J21[i_idx, j_idx] = Vm[i] * Vm[j] * (Y[i, j].real * np.cos(theta) + Y[i, j].imag * np.sin(theta))

        # Build J22 = dQ/dVm
        for i_idx, i in enumerate(pq_index):
            for j_idx, j in enumerate(pq_index):
                if i == j:
                    J22[i_idx, j_idx] = -S[i].imag + Y[i, i].imag * Vm[i] * Vm[i]
                else:
                    theta = Va[i] - Va[j]
                    J22[i_idx, j_idx] = -Vm[i] * Vm[j] * (Y[i, j].real * np.sin(theta) - Y[i, j].imag * np.cos(theta))

        # Build J
        J = np.block([[J11, J12], [J21, J22]])

        return J
