import numpy as np
from typing import List, Tuple, Dict, Any
from pathlib import Path

# Try to reuse the parser / ybus builder in the repo if available
try:
    from .powerflow_copy import build_ybus, Bus, Branch, CDFParser
except Exception:
    # If import fails, we still implement algorithms with minimal fallbacks
    build_ybus = None
    Bus = None
    Branch = None
    CDFParser = None


class PowerFlowAlgorithms:
    """Basic implementations of power-flow algorithms.

    The class expects `bus_data` and `line_data` compatible with
    `powerflow_copy.CDFParser` output (lists of Bus and Branch). If not,
    a best-effort fallback is used.
    """
    def __init__(self, bus_data: List[Any], line_data: List[Any] = None, generation_data=None, load_data=None, base_mva: float = 100.0):
        """Initialize algorithms wrapper.

        bus_data: either parsed bus list (list of Bus dataclass), or a path/filename to a CDF file.
        line_data: list of Branch objects (optional if bus_data is a CDF path)
        base_mva: system base for per-unit conversions (default 100 MVA)
        """
        self.bus_data = bus_data
        self.line_data = line_data
        self.generation_data = generation_data
        self.load_data = load_data
        self.base_mva = base_mva
        self.Y = None
        self.index_map = None

    def calculate_admittance_matrix(self) -> np.ndarray:
        """Build/adapt admittance matrix. Returns numpy array Y and keeps index_map.

        Prefer using powerflow_copy.CDFParser and build_ybus. If caller provided a
        precomputed numpy Y matrix, accept it. Do NOT silently construct a trivial
        zero Ybus anymore.
        """
        # If a CDF file path/string was provided, attempt to parse it (prefer parser from powerflow_copy)
        try:
            if isinstance(self.bus_data, (str, Path)) and CDFParser is not None:
                parser = CDFParser()
                parser.parse(str(self.bus_data))
                if parser.buses:
                    self.bus_data = parser.buses
                    if parser.branches:
                        self.line_data = parser.branches
        except Exception:
            # parsing failed -> fall through to other logic
            pass

        # If build_ybus is available and we have bus/line lists, use it
        if build_ybus and isinstance(self.bus_data, (list, tuple)) and isinstance(self.line_data, (list, tuple)):
            Y_list, idx = build_ybus(self.bus_data, self.line_data)
            Y = np.array(Y_list, dtype=complex)
            self.Y = Y
            self.index_map = idx
            return Y

        # If user provided a precomputed Y numpy array, accept it
        if isinstance(self.bus_data, np.ndarray) and self.bus_data.ndim == 2 and self.bus_data.shape[0] == self.bus_data.shape[1]:
            self.Y = self.bus_data
            n = self.Y.shape[0]
            # simple identity index map unless the user provided a more detailed mapping elsewhere
            self.index_map = {i: i for i in range(n)}
            return self.Y

        # No automatic construction any more — provide a clear error
        raise RuntimeError(
            "Cannot construct Ybus: powerflow_copy.build_ybus not available or insufficient bus/line data. "
            "Either install/provide powerflow_copy (CDFParser & build_ybus), supply both bus_data and line_data "
            "as lists compatible with build_ybus, or provide a precomputed Y numpy array in bus_data."
        )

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
            # Convert real/reactive power to per-unit using system base MVA.
            # Default base is 100 MVA if not provided on the PowerFlowAlgorithms instance.
            base_mva = getattr(self, 'base_mva', 100.0)
            try:
                P_spec[i] = (float(b.Pg) - float(b.Pd)) / base_mva
                Q_spec[i] = (float(b.Qg) - float(b.Qd)) / base_mva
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

        # If a previous solution is available (e.g. from Gauss-Seidel), use it as an initial guess
        if hasattr(self, '_last_V') and len(getattr(self, '_last_V')) == n:
            try:
                V = self._last_V.copy()
            except Exception:
                V = np.array(self._last_V, dtype=complex)

        return V, P_spec, Q_spec, pv_idx, pq_idx, slack_idx

    def gauss_seidel(self, tol: float = 1e-8, max_iter: int = 500) -> Dict[str, Any]:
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
                # compute net sum Y_ij V_j excluding i
                sum_yv = Y[i, :].dot(V) - Y[i, i] * V[i]
                S_spec = P_spec[i] + 1j * Q_spec[i]
                # guard against zero voltage magnitude
                if abs(V[i]) < 1e-12:
                    V[i] = 1.0 + 0j
                # update V_i using GS formula
                V_new = (np.conj(S_spec) / np.conj(V[i]) - sum_yv) / Y_diag[i]
                # if PV bus, preserve magnitude
                if i in pv_idx:
                    Vm = np.abs(V[i])
                    if abs(V_new) == 0:
                        V_new = Vm + 0j
                    else:
                        V_new = Vm * V_new / np.abs(V_new)
                delta = abs(V_new - V[i])
                if delta > max_delta:
                    max_delta = delta
                V[i] = V_new

            if max_delta < tol:
                converged = True
                break

        results = {
            'V': V,
            'iterations': it,
            'converged': converged,
        }
        # store last solution for use as an initial guess in subsequent runs
        try:
            self._last_V = V.copy()
        except Exception:
            self._last_V = np.array(V, dtype=complex)

        results.update(self._post_process(V))
        return results
    
    def newton_raphson(self, tol: float = 1e-8, max_iter: int = 500) -> Dict[str, Any]:
        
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
        # store last solution
        try:
            self._last_V = V.copy()
        except Exception:
            self._last_V = np.array(V, dtype=complex)
        results.update(self._post_process(V))
        return results

    def newton_raphson_ad(self, tol: float = 1e-8, max_iter: int = 500) -> Dict[str, Any]:
        """Newton-Raphson using autograd to compute Jacobian. """
        # 使用 autograd 计算雅可比矩阵
        from autograd import jacobian as ag_jacobian
        import autograd.numpy as anp

        Y = self.calculate_admittance_matrix()
        V, P_spec, Q_spec, pv_idx, pq_idx, slack_idx = self._prepare_vectors()
        n = len(V)

        non_slack = [i for i in range(n) if i != slack_idx]
        na = len(non_slack)
        angle_idx_map = {i: k for k, i in enumerate(non_slack)}
        mag_idx_map = {i: k for k, i in enumerate(pq_idx)}

        # prepare autograd-compatible constants
        Y_real = anp.array(Y.real)
        Y_imag = anp.array(Y.imag)
        P_spec_ag = anp.array(P_spec)
        Q_spec_ag = anp.array(Q_spec)
        V_ang0 = anp.array(anp.angle(V))
        V_mag0 = anp.array(anp.abs(V))

        # mismatch using autograd.numpy (vectorized)
        def mismatch_ag(x):
            # x: [angles(non_slack), mags(pq_idx)]
            # reconstruct full angle/mag vectors
            ang = anp.array([ x[angle_idx_map[i]] if i in angle_idx_map else V_ang0[i] for i in range(n) ])
            mag = anp.array([ x[na + mag_idx_map[i]] if i in mag_idx_map else V_mag0[i] for i in range(n) ])
            # voltage phasors
            Vx = mag * anp.exp(1j * ang)
            # compute P_calc and Q_calc vectorized per bus
            P_calc = anp.array([
                anp.sum(mag[i] * mag * (Y_real[i, :] * anp.cos(ang[i] - ang) + Y_imag[i, :] * anp.sin(ang[i] - ang)))
                for i in range(n)
            ])
            Q_calc = anp.array([
                anp.sum(mag[i] * mag * (Y_real[i, :] * anp.sin(ang[i] - ang) - Y_imag[i, :] * anp.cos(ang[i] - ang)))
                for i in range(n)
            ])
            dP = P_spec_ag - P_calc
            dQ = Q_spec_ag - Q_calc
            out_list = [dP[i] for i in non_slack] + [dQ[i] for i in pq_idx]
            return anp.array(out_list, dtype=float)

        # jacobian via autograd
        jac_func = ag_jacobian(mismatch_ag)

        # initial state vector (numpy)
        ang0 = np.angle(V)
        mag0 = np.abs(V)
        x0 = np.concatenate([ang0[non_slack], mag0[pq_idx]])

        # helper to call mismatch and convert types
        def mismatch_np(x):
            return np.asarray(mismatch_ag(anp.array(x)), dtype=float)

        # --- 正确记录迭代次数的实现 ---
        converged = False
        iterations = 0

        # 检查初始残差（若已收敛，iterations = 0）
        mis = mismatch_np(x0)
        if np.max(np.abs(mis)) < tol:
            converged = True
            iterations = 0
        else:
            # 逐次迭代：每完成一次更新后重算残差并记录次数
            for it in range(1, max_iter + 1):
                # compute Jacobian (autograd output -> numpy)
                J_ad = jac_func(anp.array(x0))
                J = np.asarray(J_ad, dtype=float)

                # solve for dx
                try:
                    dx = np.linalg.solve(J, mis)
                except np.linalg.LinAlgError:
                    dx, *_ = np.linalg.lstsq(J, mis, rcond=None)

                # apply updates to angle and magnitude arrays
                for k, i in enumerate(non_slack):
                    ang0[i] = ang0[i] + dx[k]
                for k, i in enumerate(pq_idx):
                    mag0[i] = mag0[i] + dx[na + k]

                # repack state and update V used elsewhere
                x0 = np.concatenate([ang0[non_slack], mag0[pq_idx]])
                for i in range(n):
                    V[i] = mag0[i] * np.exp(1j * ang0[i])

                # 计算新的残差并计数
                mis = mismatch_np(x0)
                iterations = it
                if np.max(np.abs(mis)) < tol:
                    converged = True
                    break

            # 若循环结束仍未收敛，iterations 已为最后一次尝试次数
        # --- end 修复 ---

        results = {'V': V, 'iterations': int(iterations), 'converged': bool(converged)}
        try:
            self._last_V = V.copy()
        except Exception:
            self._last_V = np.array(V, dtype=complex)
        results.update(self._post_process(V))
        return results

    def newton_raphson_gmres(self, tol: float = 1e-8, max_iter: int = 500, gmres_tol: float = 1e-6, gmres_restart: int = None) -> Dict[str, Any]:
        """Newton-Raphson where the linear solve J dx = mis uses GMRES if available.

        Parameters:
          tol: convergence tolerance for mismatch (max abs).
          max_iter: maximum NR iterations.
          gmres_tol: relative tolerance passed to GMRES (if available).
          gmres_restart: restart parameter for GMRES (None -> default).
        """
        Y = self.calculate_admittance_matrix()
        V, P_spec, Q_spec, pv_idx, pq_idx, slack_idx = self._prepare_vectors()
        n = len(V)

        # state indexing
        non_slack = [i for i in range(n) if i != slack_idx]
        na = len(non_slack)
        angle_idx_map = {i: k for k, i in enumerate(non_slack)}
        mag_idx_map = {i: k for k, i in enumerate(pq_idx)}

        converged = False
        iterations = 0
        mis = None

        # Try importing gmres
        use_gmres = False
        try:
            from scipy.sparse.linalg import gmres, LinearOperator
            use_gmres = True
        except Exception:
            use_gmres = False

        for it in range(1, max_iter + 1):
            # compute P_calc, Q_calc
            P_calc = np.zeros(n)
            Q_calc = np.zeros(n)
            for i in range(n):
                Vi = V[i]
                for j in range(n):
                    Vj = V[j]
                    G = Y[i, j].real
                    B = Y[i, j].imag
                    angle_ij = np.angle(V[i]) - np.angle(V[j])
                    P_calc[i] += np.abs(Vi) * np.abs(Vj) * (G * np.cos(angle_ij) + B * np.sin(angle_ij))
                    Q_calc[i] += np.abs(Vi) * np.abs(Vj) * (G * np.sin(angle_ij) - B * np.cos(angle_ij))

            dP = P_spec - P_calc
            dQ = Q_spec - Q_calc

            # build mismatch vector excluding slack and excluding Q for PV
            mis_list = [dP[i] for i in non_slack] + [dQ[i] for i in pq_idx]
            mis = np.array(mis_list, dtype=float)

            if np.max(np.abs(mis)) < tol:
                converged = True
                iterations = it - 1  # zero-based if converged before any update
                break

            # build Jacobian dense
            m = len(non_slack) + len(pq_idx)
            J = np.zeros((m, m))

            # helper idx
            def idx_angle(i):
                return angle_idx_map[i]
            def idx_mag(i):
                return len(non_slack) + mag_idx_map[i]

            # fill J similar to newton_raphson implementation
            for a_idx, i in enumerate(non_slack):
                for b_idx, j in enumerate(non_slack):
                    if i == j:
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

            # solve linear system J dx = mis using gmres if available, else dense solver
            dx = None
            solved_with_gmres = False
            if use_gmres:
                try:
                    # wrap dense J as LinearOperator to avoid sparse conversion
                    from scipy.sparse.linalg import LinearOperator, gmres
                    def matvec(x): return J.dot(x)
                    Aop = LinearOperator((m, m), matvec=matvec)
                    dx, info = gmres(Aop, mis, tol=gmres_tol, restart=gmres_restart)
                    if info == 0:
                        solved_with_gmres = True
                    else:
                        # gmres failed to converge; fall back
                        solved_with_gmres = False
                except Exception:
                    solved_with_gmres = False

            if not solved_with_gmres:
                # fallback to direct solve or lstsq
                try:
                    dx = np.linalg.solve(J, mis)
                except np.linalg.LinAlgError:
                    dx, *_ = np.linalg.lstsq(J, mis, rcond=None)

            # apply updates
            for k, i in enumerate(non_slack):
                V[i] = np.abs(V[i]) * np.exp(1j * (np.angle(V[i]) + dx[k]))
            for k, i in enumerate(pq_idx):
                V[i] = (np.abs(V[i]) + dx[len(non_slack) + k]) * np.exp(1j * np.angle(V[i]))

            # recompute mismatch to check convergence for next iteration
            # compute P_calc/Q_calc again implicitly by next loop iteration, but test current mis
            iterations = it
            if np.max(np.abs(mis)) < tol:
                converged = True
                break

        # end iterations
        results = {'V': V, 'iterations': int(iterations), 'converged': bool(converged)}
        try:
            self._last_V = V.copy()
        except Exception:
            self._last_V = np.array(V, dtype=complex)
        results.update(self._post_process(V))
        return results

    def newton_raphson_sparsematrix_withorderingscheme(self, tol: float = 1e-8, max_iter: int = 500, lu_permc: str = 'MMD_AT_PLUS_A') -> Dict[str, Any]:
        """Newton-Raphson using sparse Jacobian and LU factorization with ordering scheme.应用近似最小度Approximate Minimum Degree排序
        Parameters:
          tol: mismatch convergence tolerance.
          max_iter: maximum NR iterations.
          lu_permc: permutation specification passed to scipy.sparse.linalg.splu (e.g. 'MMD_AT_PLUS_A', 'NATURAL').
        """
        Y = self.calculate_admittance_matrix()
        V, P_spec, Q_spec, pv_idx, pq_idx, slack_idx = self._prepare_vectors()
        n = len(V)

        non_slack = [i for i in range(n) if i != slack_idx]
        na = len(non_slack)
        angle_idx_map = {i: k for k, i in enumerate(non_slack)}
        mag_idx_map = {i: k for k, i in enumerate(pq_idx)}

        converged = False
        iterations = 0

        # precompute helpers
        for it in range(1, max_iter + 1):
            # compute P_calc, Q_calc
            P_calc = np.zeros(n)
            Q_calc = np.zeros(n)
            absV = np.abs(V)
            ang = np.angle(V)
            for i in range(n):
                for j in range(n):
                    G = Y[i, j].real
                    B = Y[i, j].imag
                    theta = ang[i] - ang[j]
                    P_calc[i] += absV[i] * absV[j] * (G * np.cos(theta) + B * np.sin(theta))
                    Q_calc[i] += absV[i] * absV[j] * (G * np.sin(theta) - B * np.cos(theta))

            dP = P_spec - P_calc
            dQ = Q_spec - Q_calc

            # mismatch vector (exclude slack, exclude Q for PV)
            mis_list = [dP[i] for i in non_slack] + [dQ[i] for i in pq_idx]
            mis = np.array(mis_list, dtype=float)
            if np.max(np.abs(mis)) < tol:
                converged = True
                iterations = it - 1
                break

            # Build sparse Jacobian in COO lists
            rows = []
            cols = []
            data = []
            m = len(non_slack) + len(pq_idx)

            # helper to push entries
            def add_entry(r, c, val):
                rows.append(r); cols.append(c); data.append(val)

            # dP/dtheta block (angle vs angle)
            for a_idx, i in enumerate(non_slack):
                for b_idx, j in enumerate(non_slack):
                    if i == j:
                        s = 0.0
                        for k in range(n):
                            if k == i:
                                continue
                            Gik = Y[i, k].real
                            Bik = Y[i, k].imag
                            theta_ik = ang[i] - ang[k]
                            s += absV[i] * absV[k] * (Gik * np.sin(theta_ik) - Bik * np.cos(theta_ik))
                        add_entry(a_idx, b_idx, -s)
                    else:
                        Gij = Y[i, j].real; Bij = Y[i, j].imag
                        val = absV[i] * absV[j] * (Gij * np.sin(ang[i] - ang[j]) - Bij * np.cos(ang[i] - ang[j]))
                        add_entry(a_idx, b_idx, val)

            # dP/dV block (angle rows vs mag cols)
            for a_idx, i in enumerate(non_slack):
                for j in pq_idx:
                    col = na + mag_idx_map[j]
                    if i == j:
                        s = 0.0
                        for k in range(n):
                            Gik = Y[i, k].real; Bik = Y[i, k].imag
                            theta_ik = ang[i] - ang[k]
                            s += absV[k] * (Gik * np.cos(theta_ik) + Bik * np.sin(theta_ik))
                        add_entry(a_idx, col, s)
                    else:
                        Gij = Y[i, j].real; Bij = Y[i, j].imag
                        add_entry(a_idx, col, absV[i] * (Gij * np.cos(ang[i] - ang[j]) + Bij * np.sin(ang[i] - ang[j])))

            # dQ/dtheta and dQ/dV blocks
            for a_i, i in enumerate(pq_idx):
                row = na + a_i
                for b_j, j in enumerate(non_slack):
                    if i == j:
                        s = 0.0
                        for k in range(n):
                            if k == i:
                                continue
                            Gik = Y[i, k].real; Bik = Y[i, k].imag
                            theta_ik = ang[i] - ang[k]
                            s += absV[i] * absV[k] * (Gik * np.cos(theta_ik) + Bik * np.sin(theta_ik))
                        add_entry(row, b_j, s)
                    else:
                        Gij = Y[i, j].real; Bij = Y[i, j].imag
                        add_entry(row, b_j, -absV[i] * absV[j] * (Gij * np.cos(ang[i] - ang[j]) + Bij * np.sin(ang[i] - ang[j])))

                for j in pq_idx:
                    col = na + mag_idx_map[j]
                    if i == j:
                        s = 0.0
                        for k in range(n):
                            Gik = Y[i, k].real; Bik = Y[i, k].imag
                            theta_ik = ang[i] - ang[k]
                            s += absV[k] * (Gik * np.sin(theta_ik) - Bik * np.cos(theta_ik))
                        add_entry(row, col, -s - 2 * absV[i] * Y[i, i].imag)
                    else:
                        Gij = Y[i, j].real; Bij = Y[i, j].imag
                        add_entry(row, col, absV[i] * (Gij * np.sin(ang[i] - ang[j]) - Bij * np.cos(ang[i] - ang[j])))

            # assemble sparse matrix (prefer CSC for splu)
            try:
                from scipy.sparse import csc_matrix
                from scipy.sparse.linalg import splu
                Jcsc = csc_matrix((data, (rows, cols)), shape=(m, m))
                # LU factorization with permutation scheme
                lu = splu(Jcsc, permc_spec=lu_permc)
                try:
                  dx = lu.solve(mis)
                except Exception:
                  # fallback to numpy if solve fails
                  dx = np.linalg.solve(Jcsc.toarray(), mis)
            except Exception:
                # scipy not available or factorization failed -> dense fallback
                Jdense = np.zeros((m, m))
                for r, c, v in zip(rows, cols, data):
                    Jdense[r, c] += v
                try:
                    dx = np.linalg.solve(Jdense, mis)
                except np.linalg.LinAlgError:
                    dx, *_ = np.linalg.lstsq(Jdense, mis, rcond=None)

            # apply updates: angles then magnitudes
            for k, i in enumerate(non_slack):
                V[i] = absV[i] * np.exp(1j * (ang[i] + dx[k]))
            for k, i in enumerate(pq_idx):
                V[i] = (absV[i] + dx[na + k]) * np.exp(1j * np.angle(V[i]))

            iterations = it
            # recompute mismatch next loop; use current mis for check
            if np.max(np.abs(mis)) < tol:
                converged = True
                break

        results = {'V': V, 'iterations': int(iterations), 'converged': bool(converged)}
        try:
            self._last_V = V.copy()
        except Exception:
            self._last_V = np.array(V, dtype=complex)
        results.update(self._post_process(V))
        return results

    def print_ybus(self, precision: int = 6) -> None:
        """Print Ybus with per-row bus labels.

        Uses self.Y if present, otherwise calls calculate_admittance_matrix().
        Each row is printed with the bus number label (from index_map if available,
        or from self.bus_data order).
        """
        # ensure Y is available
        if self.Y is None:
            self.calculate_admittance_matrix()
        Y = self.Y
        if Y is None:
            print("Ybus not available.")
            return

        n = Y.shape[0]
        # build idx -> bus_number mapping if possible
        idx_to_bus = {}
        try:
            if isinstance(self.index_map, dict):
                # index_map often maps bus_number -> idx
                idx_to_bus = {v: k for k, v in self.index_map.items()}
        except Exception:
            idx_to_bus = {}

        # fallback to bus_data ordering and Bus.number attribute
        buses = list(self.bus_data) if hasattr(self, 'bus_data') else []
        def bus_label_for_idx(i):
            if i in idx_to_bus:
                return idx_to_bus[i]
            try:
                return getattr(buses[i], 'number', i)
            except Exception:
                return i

        fmt_real = f"{{:10.{precision}f}}"
        fmt_imag = f"{{:+10.{precision}f}}j"
        for i in range(n):
            lbl = bus_label_for_idx(i)
            row = Y[i]
            elems = [fmt_real.format(val.real) + fmt_imag.format(val.imag) for val in row]
            # try to print integer label if possible
            try:
                lbl_print = int(lbl)
            except Exception:
                lbl_print = lbl
            print(f"{lbl_print:4} | " + " ".join(elems))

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

