from __future__ import annotations
from dataclasses import dataclass
from typing import List, Dict
from enum import Enum, unique

@unique
class BusType(Enum):
    PQ = 0          # Unregulated (load, PQ)
    PQ_LIM = 1      # Hold MVAR generation within voltage limits, (PQ)
    PV = 2          # Hold voltage within VAR limits (gen, PV)
    REF = 3         # Hold voltage and angle (swing, V-Theta) (must always have one)

@unique
class BranchType(Enum):
    LINE = 0
    FIXED_TAP = 1
    VAR_TAP_V = 2
    VAR_TAP_Q = 3
    VAR_ANGLE = 4

@dataclass
class Bus:
    number: int
    name: str
    type: BusType
    v_mag: float = 1
    v_deg: float = 0
    load_p: float = 0
    load_q: float = 0
    gen_p: float = 0
    gen_q: float = 0
    base_kv: float = 110
    q_max: float = 0
    q_min: float = 0
    v_max: float = 0
    v_min: float = 0
    shunt_g: float = 0
    shunt_b: float = 0

@dataclass
class Branch:
    from_bus: int
    to_bus: int
    line_r: float = 0
    line_x: float = 0
    line_b: float = 0
    type: BranchType = BranchType.LINE
    trans_ratio: float = 1
    trans_angle: float = 0
    flow_in: complex = 0
    flow_out: complex = 0
    loss: complex = 0

_TITLE_DATA_PATTERN = [
    ('date', 'A', 2, 9),
    ('name', 'A', 11, 30),
    ('mva_base', 'F', 32, 37),
    ('year', 'I', 39, 42),
    ('season', 'A', 44, 44),
    ('case_identification', 'A', 46, 73)
]

_BUS_DATA_PATTERN = [
    ('bus_number', 'I', 1, 4),
    ('name', 'A', 6, 17),
    ('load_flow_area_number', 'I', 19, 20),
    ('loss_zone_number', 'I', 21, 23),
    ('type', 'I', 25, 26),
    ('final_voltage_pu', 'F', 28, 33),
    ('final_angle_degrees', 'F', 34, 40),
    ('load_mw', 'F', 41, 49),
    ('load_mvar', 'F', 50, 59),
    ('generation_mw', 'F', 60, 67),
    ('generation_mvar', 'F', 68, 75),
    ('base_kv', 'F', 77, 83),
    ('desired_volts_pu', 'F', 85, 90),
    ('maximum_mvar_or_voltage_limit', 'F', 91, 98),
    ('minimum_mvar_or_voltage_limit', 'F', 99, 106),
    ('shunt_conductance_g', 'F', 107, 114),
    ('shunt_susceptance_b', 'F', 115, 122),
    ('remote_controlled_bus_number', 'I', 124, 127)
]

_BRANCH_DATA_PATTERN = [
    ('tap_bus_number', 'I', 1, 4),
    ('z_bus_number', 'I', 6, 9),
    ('load_flow_area', 'I', 11, 12),
    ('loss_zone', 'I', 14, 15),
    ('circuit', 'I', 17, 17),
    ('type', 'I', 19, 19),
    ('branch_resistance_r_pu', 'F', 20, 29),
    ('branch_reactance_x_pu', 'F', 30, 40),
    ('line_charging_b_pu', 'F', 41, 50),
    ('line_mva_rating_1', 'I', 51, 55),
    ('line_mva_rating_2', 'I', 57, 61),
    ('line_mva_rating_3', 'I', 63, 67),
    ('control_bus_number', 'I', 69, 72),
    ('side', 'I', 74, 74),
    ('transformer_final_turns_ratio', 'F', 77, 82),
    ('transformer_final_angle', 'F', 84, 90),
    ('minimum_tap_or_phase_shift', 'F', 91, 97),
    ('maximum_tap_or_phase_shift', 'F', 98, 104),
    ('step_size', 'F', 106, 111),
    ('minimum_limit', 'F', 113, 118),
    ('maximum_limit', 'F', 119, 126)
]

_LOSS_ZONE_PATTERN = [
    ('loss_zone_number', 'I', 1, 3),
    ('loss_zone_name', 'A', 5, 16)
]

_INTERCHANGE_PATTERN = [
    ('area_number', 'I', 1, 2),
    ('interchange_slack_bus_number', 'I', 4, 7),
    ('alternate_swing_bus_name', 'A', 9, 20),
    ('area_interchange_export_mw', 'F', 21, 28),
    ('area_interchange_tolerance_mw', 'F', 30, 35),
    ('area_code', 'A', 38, 43),
    ('area_name', 'A', 46, 75)
]

_TIELINE_PATTERN = [
    ('metered_bus_number', 'I', 1, 4),
    ('metered_area_number', 'I', 7, 8),
    ('non_metered_bus_number', 'I', 11, 14),
    ('non_metered_area_number', 'I', 17, 18),
    ('circuit_number', 'I', 21, 21)
]

class Case:
    title: str = ''     # Title
    base_mva: float     # Base MVA
    bus: List[Bus] = []
    branch: List[Branch] = []

    total_loss: complex = 0

    title_data = None
    bus_data = []
    branch_data = []
    zone_data = []
    interchange_data = []
    tieline_data = []

    def __init__(self, case_file_path: str | None):
        if case_file_path is None: # Create case by user.
            return
        self.parse(case_file_path)

    def clear(self):
        self.title = ''
        self.bus = []
        self.branch = []
        self.bus_data = []
        self.branch_data = []
        self.zone_data = []
        self.interchange_data = []
        self.tieline_data = []

    def set_data(self):
        for index, bus in enumerate(self.bus):
            self.bus_data[index]['final_voltage_pu'] = bus.v_mag
            self.bus_data[index]['final_angle_degrees'] = bus.v_deg
            self.bus_data[index]['load_mw'] = bus.load_p
            self.bus_data[index]['load_mvar'] = bus.load_q
            self.bus_data[index]['generation_mw'] = bus.gen_p
            self.bus_data[index]['generation_mvar'] = bus.gen_q

        for index, branch in enumerate(self.branch):
            self.branch_data[index]['transformer_final_turns_ratio'] = branch.trans_ratio
            self.branch_data[index]['transformer_final_angle'] = branch.trans_angle

    def parse(self, path: str):
        self.clear()
        with open(path, 'r', encoding='utf8') as file_input:
            self.title_data = self.parse_title(file_input.readline()) # Title
            self.title = self.title_data['name']
            self.base_mva = self.title_data['mva_base']

            while True:
                line = file_input.readline()
                if line == '':
                    break

                if line.startswith('BUS DATA FOLLOWS'):
                    while True:
                        result = self.parse_bus(file_input.readline())
                        if result == None: break
                        self.bus_data.append(result)
                        self.bus.append(Bus(
                            number=result['bus_number'],
                            name=result['name'],
                            type=BusType(result['type']),
                            v_mag=result['final_voltage_pu'],
                            v_deg=result['final_angle_degrees'],
                            load_p=result['load_mw'],
                            load_q=result['load_mvar'],
                            gen_p=result['generation_mw'],
                            gen_q=result['generation_mvar'],
                            base_kv=result['base_kv'],
                            q_max=result['maximum_mvar_or_voltage_limit'],
                            q_min=result['minimum_mvar_or_voltage_limit'],
                            shunt_g=result['shunt_conductance_g'],
                            shunt_b=result['shunt_susceptance_b']
                        ))
                elif line.startswith('BRANCH DATA FOLLOWS'):
                    while True:
                        result = self.parse_branch(file_input.readline())
                        if result == None: break
                        self.branch_data.append(result)
                        self.branch.append(Branch(
                            from_bus=result['tap_bus_number'],
                            to_bus=result['z_bus_number'],
                            line_r=result['branch_resistance_r_pu'],
                            line_x=result['branch_reactance_x_pu'],
                            line_b=result['line_charging_b_pu'],
                            type=BranchType(result['type']),
                            trans_ratio=result['transformer_final_turns_ratio'],
                            trans_angle=result['transformer_final_angle']
                        ))
                elif line.startswith('LOSS ZONES FOLLOWS'):
                    while True:
                        result = self.parse_losszone(file_input.readline())
                        if result == None: break
                        self.zone_data.append(result)
                elif line.startswith('INTERCHANGE DATA FOLLOWS'):
                    while True:
                        result = self.parse_interchange(file_input.readline())
                        if result == None: break
                        self.interchange_data.append(result)
                elif line.startswith('TIE LINES FOLLOW'):
                    while True:
                        result = self.parse_tieline(file_input.readline())
                        if result == None: break
                        self.tieline_data.append(result)
                elif line.startswith('END OF DATA'):
                    break
                else:
                    raise ValueError(f'unexpected line: {line}')

    def parse_line_helper(self, data: str, patterns: List[tuple]):
        result = dict()

        for key, type, begin, end in patterns:
            split_data = data[begin - 1 : end].strip()

            if type == 'I':
                result[key] = int(split_data)
            elif type == 'A':
                result[key] = str(split_data)
            elif type == 'F':
                result[key] = float(split_data)
            else:
                raise ValueError(f'unknown data type {type}')

        return result


    def parse_title(self, text: str):
        return self.parse_line_helper(text, _TITLE_DATA_PATTERN)

    def parse_bus(self, text: str):
        if text.startswith('-999'):
            return None
        result = self.parse_line_helper(text, _BUS_DATA_PATTERN)
        assert result['load_flow_area_number'] != 0
        return result

    def parse_branch(self, text: str):
        if text.startswith('-999'):
            return None
        result = self.parse_line_helper(text, _BRANCH_DATA_PATTERN)
        assert result['branch_reactance_x_pu'] != 0
        return result

    def parse_losszone(self, text: str):
        if text.startswith('-99'):
            return None
        return self.parse_line_helper(text, _LOSS_ZONE_PATTERN)

    def parse_interchange(self, text: str):
        if text.startswith('-9'):
            return None
        return self.parse_line_helper(text, _INTERCHANGE_PATTERN)

    def parse_tieline(self, text: str):
        if text.startswith('-999'):
            return None
        return self.parse_line_helper(text, _TIELINE_PATTERN)

    def write(self, path: str):
        if path is None:
            path = self.case
        with open(path, 'w', encoding='utf8') as file_output:
            data = []

            data.append(self.write_line_helper(self.title_data, _TITLE_DATA_PATTERN))

            data.append(self.write_title_helper('BUS DATA FOLLOWS', len(self.bus_data)))
            for item in self.bus_data:
                data.append(self.write_line_helper(item, _BUS_DATA_PATTERN))
            data.append('-999')

            data.append(self.write_title_helper('BRANCH DATA FOLLOWS', len(self.branch_data)))
            for item in self.branch_data:
                data.append(self.write_line_helper(item, _BRANCH_DATA_PATTERN))
            data.append('-999')

            data.append(self.write_title_helper('LOSS ZONES FOLLOWS', len(self.zone_data)))
            for item in self.zone_data:
                data.append(self.write_line_helper(item, _LOSS_ZONE_PATTERN))
            data.append('-99')

            data.append(self.write_title_helper('INTERCHANGE DATA FOLLOWS', len(self.interchange_data)))
            for item in self.interchange_data:
                data.append(self.write_line_helper(item, _INTERCHANGE_PATTERN))
            data.append('-9')

            data.append(self.write_title_helper('TIE LINES FOLLOWS', len(self.tieline_data)))
            for item in self.tieline_data:
                data.append(self.write_line_helper(item, _TIELINE_PATTERN))
            data.append('-999')

            data.append('END OF DATA')

            file_output.writelines('\n'.join(data))

    def write_line_helper(self, data: str, patterns: List[tuple]):
        result = []

        last_end = 0
        for key, type, begin, end in patterns:
            if begin > last_end + 1:
                result.append(' ' * (begin - last_end - 1))
            text = ('{:>' + str(end - begin + 1) + '}').format(data[key])
            result.append(text)
            last_end = end

        return ''.join(result)

    def write_title_helper(self, name: str, count: int):
        return '{:<45}{} ITEMS'.format(name, count)

    def print_result(self):
        title = '========== POWER FLOW RESULTS =========='
        pattern = '|{:>3}|{:>10}|{:>10}|{:>10}|{:>10}|{:>10}|{:>10}|'
        subtitle = pattern.format('Bus', 'V(pu)', 'Ang(deg)', 'Pg(MW)', 'Qg(MVar)', 'Pl(MW)', 'Ql(MVar)')
        pattern = '|{:>3}|{:>10.4f}|{:>10.4f}|{:>10.4f}|{:>10.4f}|{:>10.4f}|{:>10.4f}|'
        padding = (len(subtitle) - len(title)) // 2
        print(' ' * padding + title + ' ' * padding)
        print('')
        print(subtitle)
        print('-' * len(subtitle))
        for bus in self.bus:
            print(pattern.format(bus.number, bus.v_mag, bus.v_deg, bus.gen_p, bus.gen_q, bus.load_p, bus.load_q))

        pattern = '|{:>10}|{:>10}|{:>10}|{:>10}|{:>10}|{:>10}|{:>10}|'
        subtitle = pattern.format('From -> To', 'Pi(MW)', 'Qi(MVar)', 'Po(MW)', 'Qo(MVar)', 'LossP(MW)', 'LossQ(MVar)')
        pattern = '|{:>10}|{:>10.4f}|{:>10.4f}|{:>10.4f}|{:>10.4f}|{:>10.4f}|{:>10.4f}|'
        print('')
        print(subtitle)
        print('-' * len(subtitle))
        for branch in self.branch:
            print(pattern.format(
                '{} -> {}'.format(branch.from_bus, branch.to_bus),
                branch.flow_in.real, branch.flow_in.imag,
                branch.flow_out.real, branch.flow_out.imag,
                branch.loss.real, branch.loss.imag
            ))

        print('')
        print('SUMMARY')
        print('Total Loss (MVA):', self.total_loss)
