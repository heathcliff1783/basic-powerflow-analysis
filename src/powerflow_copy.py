"""
A minimal power-flow preprocessor:
- Parse IEEE CDF (fixed-width) bus/branch sections
- Build admittance matrix (Ybus) with shunts, line charging, and off-nominal taps
- Print Ybus as a demonstration

This module uses only Python stdlib (no NumPy dependency).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import List, Dict, Tuple
import math
import sys
import io

@dataclass
class Bus:
    number: int
    name: str
    area: int
    zone: int
    type: int  # 0=PQ,2=PV,3=Slack
    V: float   
    angle_deg: float
    Pd: float  # MW
    Qd: float  # MVar
    Pg: float  # MW
    Qg: float  # MVar
    base_kv: float
    Vset: float
    Qmax_or_Vmax: float
    Qmin_or_Vmin: float
    G_shunt: float  # per unit
    B_shunt: float  # per unit
    remote_ctrl_bus: int

@dataclass
class Branch:
    from_bus: int  # tap bus number (i)
    to_bus: int    # z bus number (j)
    circuit: int
    kind: int  # 0=line, 1=fixed tap, 2=TCUL, 3=var tap for MVAR, 4=phase shifter
    r: float
    x: float
    b: float  # total line charging susceptance (per unit)
    tap_ratio: float  # magnitude (a); 0 means 1
    phase_deg: float  # degrees


# Parsie helper

_BUS_DATA_PATTERN: List[Tuple[str, str, int, int]] = [
    ("bus_number", 'I', 1, 4),
    ("name", 'A', 6, 17),
    ("load_flow_area_number", 'I', 19, 20),
    ("loss_zone_number", 'I', 21, 23),
    ("type", 'I', 25, 26),
    ("final_voltage_pu", 'F', 28, 33),
    ("final_angle_degrees", 'F', 34, 40),
    ("load_mw", 'F', 41, 49),
    ("load_mvar", 'F', 50, 59),
    ("generation_mw", 'F', 60, 67),
    ("generation_mvar", 'F', 68, 75),
    ("base_kv", 'F', 77, 83),
    ("desired_volts_pu", 'F', 85, 90),
    ("maximum_mvar_or_voltage_limit", 'F', 91, 98),
    ("minimum_mvar_or_voltage_limit", 'F', 99, 106),
    ("shunt_conductance_g", 'F', 107, 114),
    ("shunt_susceptance_b", 'F', 115, 122),
    ("remote_controlled_bus_number", 'I', 124, 127),
]

_BRANCH_DATA_PATTERN: List[Tuple[str, str, int, int]] = [
    ("tap_bus_number", 'I', 1, 4),
    ("z_bus_number", 'I', 6, 9),
    ("circuit", 'I', 17, 17),
    ("type", 'I', 19, 19),
    ("branch_resistance_r_pu", 'F', 20, 29),
    ("branch_reactance_x_pu", 'F', 30, 40),
    ("line_charging_b_pu", 'F', 41, 50),
    ("transformer_final_turns_ratio", 'F', 77, 82),
    ("transformer_final_angle", 'F', 84, 90),
]


def _slice(text: str, begin: int, end: int) -> str:
    return text[begin - 1 : end]


def _to_int(s: str) -> int:
    s = s.strip()
    if not s:
        return 0
    try:
        return int(s)
    except ValueError:
        return int(float(s))


def _to_float(s: str) -> float:
    s = s.strip()
    if not s:
        return 0.0
    s = s.replace('D', 'E').replace('d', 'e')
    try:
        return float(s)
    except ValueError:
        return 0.0


class CDFParser:
    
    def __init__(self) -> None:
        self.buses: List[Bus] = []
        self.branches: List[Branch] = []

    def parse(self, path: str) -> None:
        with open(path, 'r', encoding='utf8') as f:
            f.readline()  # title line
            while True:
                line = f.readline()
                if not line:
                    break
                head = line.upper().strip()
                if head.startswith('BUS DATA FOLLOWS'):
                    self._parse_bus_block(f)
                elif head.startswith('BRANCH DATA FOLLOWS'):
                    self._parse_branch_block(f)
                elif head.startswith('LOSS ZONES FOLLOWS'):
                    self._skip_until(f, '-99')
                elif head.startswith('INTERCHANGE DATA FOLLOWS'):
                    self._skip_until(f, '-9')
                elif head.startswith('TIE LINES FOLLOW'):
                    self._skip_until(f, '-999')
                elif head.startswith('END OF DATA'):
                    break
                else:
                    pass

    def _skip_until(self, f: io.TextIOBase, sentinel_prefix: str) -> None:
        while True:
            pos = f.tell()
            line = f.readline()
            if not line:
                break
            if line.strip().startswith(sentinel_prefix):
                break

    def _parse_bus_block(self, f: io.TextIOBase) -> None:
        while True:
            line = f.readline()
            if not line:
                break
            if line.strip().startswith('-999'):
                break
            self.buses.append(self._parse_bus_line(line))

    def _parse_branch_block(self, f: io.TextIOBase) -> None:
        while True:
            line = f.readline()
            if not line:
                break
            if line.strip().startswith('-999'):
                break
            b = self._parse_branch_line(line)
            if abs(b.x) < 1e-12:
                continue
            self.branches.append(b)

    def _parse_bus_line(self, text: str) -> Bus:
        kv: Dict[str, object] = {}
        for key, t, a, b in _BUS_DATA_PATTERN:
            raw = _slice(text, a, b)
            if t == 'I':
                kv[key] = _to_int(raw)
            elif t == 'F':
                kv[key] = _to_float(raw)
            else:
                kv[key] = raw.strip()
        return Bus(
            number=int(kv['bus_number']),
            name=str(kv['name']),
            area=int(kv['load_flow_area_number']),
            zone=int(kv['loss_zone_number']),
            type=int(kv['type']),
            V=float(kv['final_voltage_pu']),
            angle_deg=float(kv['final_angle_degrees']),
            Pd=float(kv['load_mw']),
            Qd=float(kv['load_mvar']),
            Pg=float(kv['generation_mw']),
            Qg=float(kv['generation_mvar']),
            base_kv=float(kv['base_kv']),
            Vset=float(kv['desired_volts_pu']),
            Qmax_or_Vmax=float(kv['maximum_mvar_or_voltage_limit']),
            Qmin_or_Vmin=float(kv['minimum_mvar_or_voltage_limit']),
            G_shunt=float(kv['shunt_conductance_g']),
            B_shunt=float(kv['shunt_susceptance_b']),
            remote_ctrl_bus=int(kv['remote_controlled_bus_number']),
        )

    def _parse_branch_line(self, text: str) -> Branch:
        kv: Dict[str, object] = {}
        for key, t, a, b in _BRANCH_DATA_PATTERN:
            raw = _slice(text, a, b)
            if t == 'I':
                kv[key] = _to_int(raw)
            elif t == 'F':
                kv[key] = _to_float(raw)
            else:
                kv[key] = raw.strip()
        return Branch(
            from_bus=int(kv['tap_bus_number']),
            to_bus=int(kv['z_bus_number']),
            circuit=int(kv['circuit']),
            kind=int(kv['type']),
            r=float(kv['branch_resistance_r_pu']),
            x=float(kv['branch_reactance_x_pu']),
            b=float(kv['line_charging_b_pu']),
            tap_ratio=float(kv['transformer_final_turns_ratio']) or 0.0,
            phase_deg=float(kv['transformer_final_angle']) or 0.0,
        )

# Ybus builder

def _zeros_c(n: int) -> List[List[complex]]:
    return [[0.0 + 0.0j for _ in range(n)] for _ in range(n)]


def _add(Y: List[List[complex]], i: int, j: int, val: complex) -> None:
    Y[i][j] += val


def _tap_complex(a: float, theta_deg: float) -> complex:
    if a == 0.0:
        a = 1.0
    theta = math.radians(theta_deg)
    return a * (math.cos(theta) + 1j * math.sin(theta))


def build_ybus(buses: List[Bus], branches: List[Branch]) -> Tuple[List[List[complex]], Dict[int, int]]:
    """
    Return (Ybus, bus_index_map). Index map: bus_number -> row/col index.

    Stamping rules (Pi model, off-nominal tap a∠θ on 'from_bus' side):
      y = 1/(r + jx), ysh = j*b (total line charging)
      If tap t=a∠θ:
        Y_ii += (y + ysh/2)/|t|^2
        Y_ij += -y / t*          (t* is complex conjugate)
        Y_ji += -y / t
        Y_jj += y + ysh/2
      If no tap (a==1, θ==0): reduces to regular line stamping with half shunts per side.

    Bus shunts (G+jB) are added to diagonals afterwards.
    """
    n = len(buses)
    Y = _zeros_c(n)
    # map original bus number -> index [0..n-1]
    number_to_index = {b.number: idx for idx, b in enumerate(sorted(buses, key=lambda x: x.number))}

    # Create a local list in index order
    buses_sorted = [None] * n
    for b in buses:
        buses_sorted[number_to_index[b.number]] = b

    # Stamp branches
    for br in branches:
        if br.from_bus not in number_to_index or br.to_bus not in number_to_index:
            continue
        i = number_to_index[br.from_bus]
        j = number_to_index[br.to_bus]

        z = complex(br.r, br.x)
        if abs(z) < 1e-20:
            continue
        y_series = 1.0 / z
        y_sh = 1j * br.b  # total
        y_sh_half = 0.5 * y_sh

        t = _tap_complex(br.tap_ratio, br.phase_deg)
        # If tap magnitude was 0 in file, treat as 1.0 to avoid div by zero
        t_conj = t.conjugate()
        t_abs2 = (t * t_conj).real
        if t_abs2 < 1e-20:
            t_abs2 = 1.0

        if abs(t - 1.0) > 1e-12:  # off-nominal tap
            _add(Y, i, i, (y_series + y_sh_half) / t_abs2)
            _add(Y, i, j, - y_series / t_conj)
            _add(Y, j, i, - y_series / t)
            _add(Y, j, j, (y_series + y_sh_half))
        else:
            # regular line
            _add(Y, i, i, y_series + y_sh_half)
            _add(Y, j, j, y_series + y_sh_half)
            _add(Y, i, j, -y_series)
            _add(Y, j, i, -y_series)

    # Add bus shunts
    for idx, b in enumerate(buses_sorted):
        _add(Y, idx, idx, complex(b.G_shunt, b.B_shunt))

    return Y, number_to_index

# Printing helpers

def print_ybus(Y: List[List[complex]], index_map: Dict[int, int]) -> None:
    inv = {v: k for k, v in index_map.items()}
    n = len(Y)
    print(f"Ybus size: {n} x {n}")
    header = "      " + " ".join(f"{inv[j]:>8d}" for j in range(n))
    print(header)
    for i in range(n):
        row = [f"{Y[i][j].real:+.6f}{Y[i][j].imag:+.6f}j" for j in range(n)]
        print(f"{inv[i]:>4d} | " + " ".join(f"{c:>20s}" for c in row))



# Demo main

def main(argv: List[str]) -> int:
    path = 'data/ieee118cdf.txt'
    if len(argv) >= 2:
        path = argv[1]

    parser = CDFParser()
    parser.parse(path)

    if not parser.buses:
        print("No bus data parsed. Check input file.")
        return 2

    Y, idx_map = build_ybus(parser.buses, parser.branches)
    print_ybus(Y, idx_map)
    return 0


if __name__ == '__main__':
    raise SystemExit(main(sys.argv))
