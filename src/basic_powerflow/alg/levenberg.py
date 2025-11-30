import numpy as np
from typing import List

from .newton import NewtonRaphson
from ..case import Case, Bus, Branch

class LevenbergMarquardt(NewtonRaphson):
    c0: float
    c1: float
    c2: float
    alpha: float
    alpha_min: float
    p1: float
    p2: float

    def __init__(self, tolerance, max_iteration, c0, c1, c2, alpha, p1, p2, alpha_min):
        super().__init__(tolerance, max_iteration)
        self.c0 = c0
        self.c1 = c1
        self.c2 = c2
        self.alpha = alpha
        self.p1 = p1
        self.p2 = p2
        self.alpha_min = alpha_min
        self.plot_data['mu'] = list()

    def solve(self, case: Case):
        Y = self.build_ybus(case.bus, case.branch)
        pv_index, pq_index, ref_index, v_init, p_spec, q_spec = self.prepare_case(case.bus, case.base_mva)

        alpha = self.alpha
        S = p_spec + q_spec * 1.0j
        V = v_init
        F = self.build_f_vector(Y, S, V, pv_index, pq_index)
        I = np.eye(len(pv_index) + len(pq_index) * 2)

        converged = False
        iteration = 0
        while not converged and iteration < self.max_iteration:
            iteration += 1

            # Build J
            J = self.build_jacobian(Y, V, pv_index, pq_index)

            # Calc dX
            mu = alpha * np.linalg.norm(F)
            try:
                dX = -np.linalg.inv(J.T @ J + mu * I) @ (J.T @ F)
            except np.linalg.LinAlgError:
                raise ValueError('|J| = 0!')
            Vx = self.build_v_from_dx(V, dX, pv_index, pq_index)
            Fx = self.build_f_vector(Y, S, Vx, pv_index, pq_index)

            # Calc F
            norm_F = np.linalg.norm(F)
            norm_Fx = np.linalg.norm(Fx)
            norm_expect = np.linalg.norm(F + J @ dX)

            # Check effectiveness
            r = (norm_F ** 2 - norm_Fx ** 2) / (norm_F ** 2 - norm_expect ** 2)
            if r > self.c0:
                V = Vx
                F = Fx

            # Update factor
            if r < self.c1:
                alpha = alpha * self.p1
            elif r > self.c2:
                alpha = max(alpha * self.p2, self.alpha_min)

            # Check converge
            c = np.linalg.norm(F)
            if c < self.tolerance:
                converged = True

            # Record data
            self.plot_data['err'].append(c)
            self.plot_data['mu'].append(mu)

        self.finish_powerflow(case, Y, S, V)
        return V, converged, iteration
