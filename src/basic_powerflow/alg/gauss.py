import numpy as np

from .base import BaseAlgorithm
from ..case import Case, Bus, Branch

class GaussSeidel(BaseAlgorithm):
    def __init__(self, tolerance, max_iteration):
        super().__init__(tolerance, max_iteration)

    def solve(self, case: Case):
        Y = self.build_ybus(case.bus, case.branch)
        pv_index, pq_index, ref_index, v_init, p_spec, q_spec = self.prepare_case(case.bus, case.base_mva)

        n = len(v_init)

        S = p_spec + q_spec * 1.0j
        V = v_init
        D = np.diag(Y)
        YV = Y @ V

        converged = False
        iteration = 0
        while not converged and iteration < self.max_iteration:
            iteration += 1

            # Update Q = -Im(Vi * (YV)[i])
            Q = -(YV * V.conj()).imag
            for pv in pv_index: # Update Q for PV nodes
                S[pv] = S[pv].real + 1.0j * Q[pv]

            # Iteration: Vi = (Si*/Vi* - (YV)[i] + YiiVi)/Yii
            LV = V
            V = ((S / V).conj() - YV + D * V) / D
            for pv in pv_index: # Preserve |V| for PV nodes
                vm = np.abs(v_init[pv])
                va = np.angle(V[pv])
                V[pv] = vm * np.exp(1.0j * va)
            V[ref_index] = v_init[ref_index] # Preserve REF node
            YV = Y @ V

            # Check converge
            F = YV.conj() * V - S
            r = np.linalg.norm(LV - V)
            if r < self.tolerance:
                converged = True

            # Record data
            self.plot_data['err'].append(np.linalg.norm(F))

        self.finish_powerflow(case, Y, S, V)
        return V, converged, iteration
