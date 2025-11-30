import numpy as np
from typing import List, Dict
from numpy.typing import NDArray

from ..case import Case, Bus, Branch, BusType, BranchType

class BaseAlgorithm:
    tolerance: float
    max_iteration: int

    plot_data: Dict[str, List[float]]

    def __init__(self, tolerance: float, max_iteration: int):
        self.tolerance = tolerance
        self.max_iteration = max_iteration
        self.plot_data = dict()
        self.plot_data['err'] = list()

    def solve(case: Case):
        pass

    def build_ybus(self, buses: List[Bus], branches: List[Branch]) -> np.ndarray:
        """Build Y matrix from buses and braches.

        Args:
            buses (List[Bus]): Bus data with length n.
            branches (List[Branch]): Branch data.

        Returns:
            np.ndarray: A n sized matrix represents the Y.
        """

        n = len(buses)
        y_bus = np.zeros(shape=(n, n), dtype=complex)

        for bus in buses:
            bus_index = bus.number - 1
            assert bus_index >= 0 and bus_index < n

            y_shunt = bus.shunt_g + 1.0j * bus.shunt_b
            y_bus[bus_index, bus_index] += y_shunt

        for branch in branches:
            from_index = branch.from_bus - 1
            to_index = branch.to_bus - 1

            assert from_index >= 0 and from_index < n
            assert to_index >= 0 and to_index < n

            z = branch.line_r + 1.0j * branch.line_x
            y = 1.0 / z
            y_self = y + 0.5j * branch.line_b

            if branch.type == BranchType.LINE:
                y_bus[from_index, to_index] -= y
                y_bus[to_index, from_index] -= y
                y_bus[from_index, from_index] += y_self
                y_bus[to_index, to_index] += y_self
            else:
                t = branch.trans_ratio * np.exp(1.0j * branch.trans_angle)
                y_bus[from_index, to_index] -= y / t
                y_bus[to_index, from_index] -= y / np.conj(t)
                y_bus[from_index, from_index] += y_self / (branch.trans_ratio ** 2)
                y_bus[to_index, to_index] += y_self

        return y_bus

    def prepare_case(self, buses: List[Bus], base_mva: float):
        n = len(buses)

        pv_index = []
        pq_index = []
        ref_index = -1

        v_init = np.ones(n, dtype=complex)
        p_spec = np.zeros(n, dtype=float)
        q_spec = np.zeros(n, dtype=float)

        for bus in buses:
            bus_index = bus.number - 1

            # Set initial value.
            v_init[bus_index] = 1.0 + 0.0j
            if bus.type == BusType.PV or bus.type == BusType.REF:
                v_init[bus_index] = bus.v_mag * np.exp(1.0j * np.deg2rad(bus.v_deg))

            # Set P and Q.
            p_spec[bus_index] = (bus.gen_p - bus.load_p) / base_mva
            q_spec[bus_index] = (bus.gen_q - bus.load_q) / base_mva

            # Rcord bus types.
            if bus.type == BusType.PQ or bus.type == BusType.PQ_LIM:
                pq_index.append(bus_index)
                if bus.type == BusType.PQ_LIM: # TODO
                    print('Warning: PQ_LIM bus found.')
            elif bus.type == BusType.PV:
                pv_index.append(bus_index)
            elif bus.type == BusType.REF:
                if ref_index != -1: raise ValueError('More than one REF bus.')
                ref_index = bus_index
            else:
                raise ValueError('Unknown bus type.')

        return pv_index, pq_index, ref_index, v_init, p_spec, q_spec

    def finish_powerflow(self, case: Case, Y: np.ndarray, S_spec: np.ndarray, V: np.ndarray):
        total_loss = 0

        # Set Line Flow
        for branch in case.branch:
            from_index = branch.from_bus - 1
            to_index = branch.to_bus - 1

            if branch.type == BranchType.LINE:
                y = 1.0 / (branch.line_r + 1.0j * branch.line_x)
                current = y * (V[from_index] - V[to_index])
            else:
                y = 1.0 / (branch.line_r + 1.0j * branch.line_x)
                t = branch.trans_ratio * np.exp(1.0j * branch.trans_angle)
                current = y * (V[from_index] - t * V[to_index]) / (branch.trans_ratio ** 2)

            s_in = V[from_index] * np.conj(current) * case.base_mva
            s_out = V[to_index] * np.conj(current) * case.base_mva
            loss = s_in - s_out

            branch.loss = s_in - s_out
            branch.flow_in = s_in
            branch.flow_out = s_out

            total_loss += loss

        # Set V, P, Q
        S = (Y @ V).conj() * V
        for bus in case.bus:
            bus_index = bus.number - 1

            if bus.type == BusType.PV:
                bus.v_deg = np.rad2deg(np.angle(V[bus_index]))
                bus.gen_q = np.imag(S[bus_index] - S_spec[bus_index])
            elif bus.type == BusType.PQ or bus.type == BusType.PQ_LIM:
                bus.v_mag = np.abs(V[bus_index])
                bus.v_deg = np.rad2deg(np.angle(V[bus_index]))
                # assert np.isclose(S[bus_index], S_spec[bus_index], atol=1e-6)
            else: # REF
                gen_s = S[bus_index] - S_spec[bus_index]
                bus.gen_p = np.real(gen_s)
                bus.gen_q = np.imag(gen_s)

        case.total_loss = total_loss

        return case
