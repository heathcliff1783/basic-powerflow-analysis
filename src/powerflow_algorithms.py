import numpy as np
from typing import List, Tuple, Dict, Any

# Try to reuse the parser / ybus builder in the repo if available
try:
    from .powerflow_copy import build_ybus, Bus, Branch
except Exception:
    # If import fails, we still implement algorithms with minimal fallbacks
    build_ybus = None
    Bus = None
    Branch = None


class PowerFlowAlgorithms:
    """Basic implementations of power-flow algorithms.

    The class expects `bus_data` and `line_data` compatible with
    `powerflow_copy.CDFParser` output (lists of Bus and Branch). If not,
    a best-effort fallback is used.
    """

    def __init__(self, bus_data: List[Any], line_data: List[Any], generation_data=None, load_data=None):
        self.bus_data = bus_data
        self.line_data = line_data
        self.generation_data = generation_data
        self.load_data = load_data
        self.Y = None
        self.index_map = None

    def calculate_admittance_matrix(self) -> np.ndarray:
        """Build/adapt admittance matrix. Returns numpy array Y and keeps index_map."""
        if build_ybus and isinstance(self.bus_data, list) and isinstance(self.line_data, list):
            Y_list, idx = build_ybus(self.bus_data, self.line_data)
            Y = np.array(Y_list, dtype=complex)
            self.Y = Y
            self.index_map = idx
            return Y

        # fallback: construct trivial Ybus from line_data if it's an array-like
        n = len(self.bus_data) if hasattr(self.bus_data, '__len__') else 0
        Y = np.zeros((n, n), dtype=complex)
        self.Y = Y
        self.index_map = {i: i for i in range(n)}
        return Y

    def _prepare_vectors(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray, List[int], List[int], int]:
        """Return V_init, P_spec, Q_spec arrays and lists of PV/PQ/Slack indices.

        Assumes bus_data is list-like with attributes Pd, Qd, Pg, Qg, V, type, Vset.
        """
        buses = list(self.bus_data)
        # sort by bus number if Bus dataclass available
        try:
            buses = sorted(buses, key=lambda b: b.number)
        except Exception:
            pass

        n = len(buses)
        V = np.ones(n, dtype=complex)
        P_spec = np.zeros(n, dtype=float)
        Q_spec = np.zeros(n, dtype=float)
        pv_idx = []
        pq_idx = []
        slack_idx = -1

        for i, b in enumerate(buses):
            # initial voltage magnitude/angle
            try:
                V[i] = b.V * np.exp(1j * np.deg2rad(b.angle_deg))
            except Exception:
                V[i] = 1.0 + 0j
            # net specified injections (generation - load)
            try:
                P_spec[i] = float(b.Pg) - float(b.Pd)
                Q_spec[i] = float(b.Qg) - float(b.Qd)
            except Exception:
                P_spec[i] = 0.0
                Q_spec[i] = 0.0
            # type: 0=PQ,2=PV,3=Slack in CDF parser
            t = getattr(b, 'type', None)
            if t == 2:
                pv_idx.append(i)
            elif t == 3:
                slack_idx = i
            else:
                pq_idx.append(i)

        return V, P_spec, Q_spec, pv_idx, pq_idx, slack_idx

    def gauss_seidel(self, tol: float = 1e-6, max_iter: int = 500) -> Dict[str, Any]:
        """Basic Gauss-Seidel solver. Returns result dict (voltages, iterations, converged)."""
        Y = self.calculate_admittance_matrix()
        V, P_spec, Q_spec, pv_idx, pq_idx, slack_idx = self._prepare_vectors()
        n = len(V)

        # diagonal of Y
        Y_diag = np.diag(Y)

        converged = False
        for it in range(1, max_iter + 1):
            max_delta = 0.0
            for i in range(n):
                if i == slack_idx:
                    continue
                # compute net sum Y_ij V_j
                sum_yv = Y[i, :].dot(V) - Y[i, i] * V[i]
                S_spec = P_spec[i] + 1j * Q_spec[i]
                # update V_i
                V_new = (np.conj(S_spec) / np.conj(V[i]) - sum_yv) / Y_diag[i]
                # if PV bus, keep magnitude
                if i in pv_idx:
                    Vm = np.abs(V[i])
                    V_new = Vm * V_new / np.abs(V_new)
                delta = abs(V_new - V[i])
                max_delta = max(max_delta, delta)
                V[i] = V_new

            if max_delta < tol:
                converged = True
                break

        results = {
            'V': V,
            'iterations': it,
            'converged': converged,
        }
        # compute injections and flows
        results.update(self._post_process(V))
        return results

    def newton_raphson(self, tol: float = 1e-8, max_iter: int = 20) -> Dict[str, Any]:
        """Newton-Raphson power flow (polar formulation)."""
        Y = self.calculate_admittance_matrix()
        V, P_spec, Q_spec, pv_idx, pq_idx, slack_idx = self._prepare_vectors()
        n = len(V)

        # variables: angles for all non-slack buses, magnitudes for PQ buses
        pv_set = set(pv_idx)
        pq_set = set(pq_idx)
        non_slack = [i for i in range(n) if i != slack_idx]
        angle_idx_map = {i: k for k, i in enumerate(non_slack)}
        mag_idx_map = {i: k for k, i in enumerate(pq_idx)}

        for it in range(1, max_iter + 1):
            # build mismatch
            P_calc = np.zeros(n)
            Q_calc = np.zeros(n)
            for i in range(n):
                Vi = V[i]
                for j in range(n):
                    Vj = V[j]
                    G = Y[i, j].real
                    B = Y[i, j].imag
                    P_calc[i] += np.abs(Vi) * np.abs(Vj) * (G * np.cos(np.angle(Vi) - np.angle(Vj)) + B * np.sin(np.angle(Vi) - np.angle(Vj)))
                    Q_calc[i] += np.abs(Vi) * np.abs(Vj) * (G * np.sin(np.angle(Vi) - np.angle(Vj)) - B * np.cos(np.angle(Vi) - np.angle(Vj)))

            dP = P_spec - P_calc
            dQ = Q_spec - Q_calc

            # form mismatch vector excluding slack and excluding Q for PV
            mis = []
            for i in non_slack:
                mis.append(dP[i])
            for i in pq_idx:
                mis.append(dQ[i])
            mis = np.array(mis)

            if np.max(np.abs(mis)) < tol:
                converged = True
                break

            # build Jacobian (dense) - straightforward but not optimized
            m = len(non_slack) + len(pq_idx)
            J = np.zeros((m, m))

            # helper to get angle/mag indices in state vector
            def idx_angle(i):
                return angle_idx_map[i]

            def idx_mag(i):
                return len(non_slack) + mag_idx_map[i]

            for a_idx, i in enumerate(non_slack):
                for b_idx, j in enumerate(non_slack):
                    if i == j:
                        # dP/dtheta
                        s = 0.0
                        for k in range(n):
                            if k == i:
                                continue
                            Gik = Y[i, k].real
                            Bik = Y[i, k].imag
                            angle_ik = np.angle(V[i]) - np.angle(V[k])
                            s += np.abs(V[i]) * np.abs(V[k]) * (Gik * np.sin(angle_ik) - Bik * np.cos(angle_ik))
                        J[a_idx, b_idx] = -s
                    else:
                        Gij = Y[i, j].real
                        Bij = Y[i, j].imag
                        J[a_idx, b_idx] = np.abs(V[i]) * np.abs(V[j]) * (Gij * np.sin(np.angle(V[i]) - np.angle(V[j])) - Bij * np.cos(np.angle(V[i]) - np.angle(V[j])))

            # dP/dV (angle rows vs mag cols)
            for a_idx, i in enumerate(non_slack):
                for j in pq_idx:
                    if i == j:
                        s = 0.0
                        for k in range(n):
                            Gik = Y[i, k].real
                            Bik = Y[i, k].imag
                            angle_ik = np.angle(V[i]) - np.angle(V[k])
                            s += np.abs(V[k]) * (Gik * np.cos(angle_ik) + Bik * np.sin(angle_ik))
                        J[a_idx, idx_mag(j)] = s
                    else:
                        Gij = Y[i, j].real
                        Bij = Y[i, j].imag
                        J[a_idx, idx_mag(j)] = np.abs(V[i]) * (Gij * np.cos(np.angle(V[i]) - np.angle(V[j])) + Bij * np.sin(np.angle(V[i]) - np.angle(V[j])))

            # dQ/dtheta and dQ/dV
            for a_i, i in enumerate(pq_idx):
                row = len(non_slack) + a_i
                for b_j, j in enumerate(non_slack):
                    if i == j:
                        s = 0.0
                        for k in range(n):
                            if k == i:
                                continue
                            Gik = Y[i, k].real
                            Bik = Y[i, k].imag
                            angle_ik = np.angle(V[i]) - np.angle(V[k])
                            s += np.abs(V[i]) * np.abs(V[k]) * (Gik * np.cos(angle_ik) + Bik * np.sin(angle_ik))
                        J[row, b_j] = s
                    else:
                        Gij = Y[i, j].real
                        Bij = Y[i, j].imag
                        J[row, b_j] = -np.abs(V[i]) * np.abs(V[j]) * (Gij * np.cos(np.angle(V[i]) - np.angle(V[j])) + Bij * np.sin(np.angle(V[i]) - np.angle(V[j])))

                for j in pq_idx:
                    col = len(non_slack) + mag_idx_map[j]
                    if i == j:
                        s = 0.0
                        for k in range(n):
                            Gik = Y[i, k].real
                            Bik = Y[i, k].imag
                            angle_ik = np.angle(V[i]) - np.angle(V[k])
                            s += np.abs(V[k]) * (Gik * np.sin(angle_ik) - Bik * np.cos(angle_ik))
                        J[row, col] = -s - 2 * np.abs(V[i]) * Y[i, i].imag
                    else:
                        Gij = Y[i, j].real
                        Bij = Y[i, j].imag
                        J[row, col] = np.abs(V[i]) * (Gij * np.sin(np.angle(V[i]) - np.angle(V[j])) - Bij * np.cos(np.angle(V[i]) - np.angle(V[j])))

            # Solve
            try:
                dx = np.linalg.solve(J, mis)
            except np.linalg.LinAlgError:
                # singular Jacobian fallback
                dx, *_ = np.linalg.lstsq(J, mis, rcond=None)

            # apply updates
            # angles
            for k, i in enumerate(non_slack):
                V[i] = np.abs(V[i]) * np.exp(1j * (np.angle(V[i]) + dx[k]))
            # voltage magnitudes
            for k, i in enumerate(pq_idx):
                V[i] = (np.abs(V[i]) + dx[len(non_slack) + k]) * np.exp(1j * np.angle(V[i]))

        else:
            converged = False

        results = {'V': V, 'iterations': it, 'converged': bool(np.max(np.abs(mis)) < tol)}
        results.update(self._post_process(V))
        return results

    def pq_decoupling(self, tol: float = 1e-6, max_iter: int = 50) -> Dict[str, Any]:
        """Simple PQ-decoupled solver (approximate)."""
        Y = self.calculate_admittance_matrix()
        V, P_spec, Q_spec, pv_idx, pq_idx, slack_idx = self._prepare_vectors()
        n = len(V)

        B = -np.imag(Y)
        # remove slack row/col
        pv_and_non = [i for i in range(n) if i != slack_idx]
        Bp = B[np.ix_(pv_and_non, pv_and_non)]

        # initial angles and voltages
        theta = np.angle(V)
        Vm = np.abs(V)

        converged = False
        for it in range(1, max_iter + 1):
            # P mismatch for non-slack
            P_calc = np.zeros(n)
            for i in range(n):
                for j in range(n):
                    G = Y[i, j].real
                    B_ = Y[i, j].imag
                    P_calc[i] += Vm[i] * Vm[j] * (G * np.cos(theta[i] - theta[j]) + B_ * np.sin(theta[i] - theta[j]))
            dP = P_spec - P_calc
            dP_ns = dP[pv_and_non]

            # solve for angle corrections (approximate)
            try:
                dtheta = np.linalg.solve(Bp, dP_ns)
            except np.linalg.LinAlgError:
                dtheta, *_ = np.linalg.lstsq(Bp, dP_ns, rcond=None)

            theta[pv_and_non] += dtheta

            # Q/voltage step (simple Gauss-Seidel like update)
            V_complex = Vm * np.exp(1j * theta)
            Vm_old = Vm.copy()
            for i in pq_idx:
                S_spec = P_spec[i] + 1j * Q_spec[i]
                I = Y[i, :].dot(V_complex)
                S_calc = V_complex[i] * np.conj(I)
                # adjust magnitude proportionally
                Vm[i] *= np.sqrt(np.abs((np.abs(S_spec) + 1e-12) / (np.abs(S_calc) + 1e-12)))
                V_complex[i] = Vm[i] * np.exp(1j * theta[i])

            if np.max(np.abs(Vm - Vm_old)) < tol and np.max(np.abs(dtheta)) < tol:
                converged = True
                break

        V_final = Vm * np.exp(1j * theta)
        results = {'V': V_final, 'iterations': it, 'converged': converged}
        results.update(self._post_process(V_final))
        return results

    def fast_decoupling(self, tol: float = 1e-6, max_iter: int = 50) -> Dict[str, Any]:
        """Fast decoupled power flow using B' and B'' approximations (very basic)."""
        Y = self.calculate_admittance_matrix()
        V, P_spec, Q_spec, pv_idx, pq_idx, slack_idx = self._prepare_vectors()
        n = len(V)

        B = -np.imag(Y)
        pv_and_non = [i for i in range(n) if i != slack_idx]
        Bp = B[np.ix_(pv_and_non, pv_and_non)]

        # approximate B'' for Q/V using PQ buses only
        Bpp = B[np.ix_(pq_idx, pq_idx)] if pq_idx else np.array([[]])

        theta = np.angle(V)
        Vm = np.abs(V)

        converged = False
        for it in range(1, max_iter + 1):
            # P step
            P_calc = np.zeros(n)
            for i in range(n):
                for j in range(n):
                    G = Y[i, j].real
                    B_ = Y[i, j].imag
                    P_calc[i] += Vm[i] * Vm[j] * (G * np.cos(theta[i] - theta[j]) + B_ * np.sin(theta[i] - theta[j]))
            dP = P_spec - P_calc
            dP_ns = dP[pv_and_non]
            try:
                dtheta = np.linalg.solve(Bp, dP_ns)
            except np.linalg.LinAlgError:
                dtheta, *_ = np.linalg.lstsq(Bp, dP_ns, rcond=None)
            theta[pv_and_non] += dtheta

            # Q/V step
            if pq_idx:
                Q_calc = np.zeros(n)
                for i in range(n):
                    for j in range(n):
                        G = Y[i, j].real
                        B_ = Y[i, j].imag
                        Q_calc[i] += Vm[i] * Vm[j] * (G * np.sin(theta[i] - theta[j]) - B_ * np.cos(theta[i] - theta[j]))
                dQ = Q_spec - Q_calc
                dQ_pq = dQ[pq_idx]
                try:
                    dV = np.linalg.solve(Bpp, dQ_pq)
                except Exception:
                    dV, *_ = np.linalg.lstsq(Bpp, dQ_pq, rcond=None)
                for k, i in enumerate(pq_idx):
                    Vm[i] += dV[k]

            if np.max(np.abs(dtheta)) < tol:
                converged = True
                break

        V_final = Vm * np.exp(1j * theta)
        results = {'V': V_final, 'iterations': it, 'converged': converged}
        results.update(self._post_process(V_final))
        return results

    def _post_process(self, V: np.ndarray) -> Dict[str, Any]:
        """Compute injections, line flows and system losses from voltage solution.

        Returns a dict with keys: bus_injections (complex), line_flows (list of dicts), total_loss (float)
        """
        out = {}
        if self.Y is None:
            self.calculate_admittance_matrix()
        Y = self.Y
        n = len(V)

        # bus injected complex power S = V * conj(I) where I = Y * V
        I = Y.dot(V)
        S_inj = V * np.conj(I)
        out['bus_injections'] = S_inj

        # line flows and losses (approximate using branch series admittance if available)
        line_flows = []
        total_loss = 0.0
        if build_ybus and isinstance(self.line_data, list):
            # we have Branch objects
            for br in self.line_data:
                try:
                    i = self.index_map[br.from_bus]
                    j = self.index_map[br.to_bus]
                except Exception:
                    continue
                z = complex(br.r, br.x)
                if abs(z) < 1e-15:
                    continue
                y = 1.0 / z
                t = br.tap_ratio or 1.0
                theta = np.deg2rad(br.phase_deg or 0.0)
                t_complex = t * (np.cos(theta) + 1j * np.sin(theta))
                # series current from i->j
                I_ij = y * (V[i] / t_complex - V[j])
                S_ij = V[i] * np.conj(I_ij)
                I_ji = y * (V[j] - V[i] / t_complex)
                S_ji = V[j] * np.conj(I_ji)
                loss = (S_ij + S_ji).real
                total_loss += loss
                line_flows.append({'from': br.from_bus, 'to': br.to_bus, 'S_from': S_ij, 'S_to': S_ji, 'loss': loss})

        else:
            # fallback: compute total system loss from bus injections
            total_loss = S_inj.sum().real

        out['line_flows'] = line_flows
        out['total_loss'] = total_loss
        return out


def print_powerflow_results(results: Dict[str, Any], network: PowerFlowAlgorithms) -> None:
    """Unified printing function for powerflow results.

    Prints bus voltages, generation/load (if available), line flows and total loss.
    """
    V = results.get('V')
    bus_inj = results.get('bus_injections', None)
    line_flows = results.get('line_flows', [])
    total_loss = results.get('total_loss', 0.0)

    print("--- Power Flow Results ---")
    print(f"Converged: {results.get('converged')}, iterations: {results.get('iterations')}")
    if V is None:
        print("No voltage solution provided.")
        return

    # Header for bus table
    print()
    print("Bus |   V(pu)   | Angle(deg) |   Pg(MW)  |   Pd(MW)  |  P_inj(MW) |  Q_inj(MVar)")
    print("----+------------+------------+-----------+-----------+------------+------------")

    # try to present buses in numeric order if possible
    try:
        buses = sorted(list(network.bus_data), key=lambda b: b.number)
    except Exception:
        buses = list(network.bus_data)

    for idx, v in enumerate(V):
        Vm = np.abs(v)
        Va = np.rad2deg(np.angle(v))
        Pg = getattr(buses[idx], 'Pg', 0.0) if idx < len(buses) else 0.0
        Pd = getattr(buses[idx], 'Pd', 0.0) if idx < len(buses) else 0.0
        P_inj = bus_inj[idx].real if bus_inj is not None and idx < len(bus_inj) else 0.0
        Q_inj = bus_inj[idx].imag if bus_inj is not None and idx < len(bus_inj) else 0.0
        print(f"{getattr(buses[idx], 'number', idx):3d} | {Vm:10.6f} | {Va:10.4f} | {Pg:9.3f} | {Pd:9.3f} | {P_inj:10.3f} | {Q_inj:10.3f}")

    # Line flows
    print()
    print("Line flows (from -> to):")
    if not line_flows:
        print("  (no line flow details available)")
    else:
        print("From -> To |  P_from(MW)  Q_from(MVar) |  P_to(MW)  Q_to(MVar) |  Loss(MW)")
        print("-----------+-------------------------+-----------------------+-----------")
        for lf in line_flows:
            fbus = lf['from']
            tbus = lf['to']
            Sf = lf['S_from']
            St = lf['S_to']
            loss = lf.get('loss', 0.0)
            print(f"{fbus:4d} -> {tbus:3d} | {Sf.real:12.3f} {Sf.imag:12.3f} | {St.real:10.3f} {St.imag:10.3f} | {loss:9.3f}")

    # Totals
    print()
    print(f"Total system real loss (approx): {total_loss:.6f} MW")


__all__ = ["PowerFlowAlgorithms", "print_powerflow_results"]
