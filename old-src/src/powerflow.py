# Powerflow class.

from typing import List, Dict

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
    ('loss_zone', 'I', 13, 14),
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
    ('minimum_limit', 'F', 113, 119),
    ('maximum_limit', 'F', 120, 126)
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

class Parser:
    def __init__(self):
        pass

    def parse(self, path: str):
        bus = []
        branch = []

        with open(path, 'r', encoding='utf8') as file_input:
            file_input.readline() # Title

            while True:
                line = file_input.readline()
                if line == '':
                    break

                if line.startswith('BUS DATA FOLLOWS'):
                    while True:
                        result = self.parse_bus(file_input.readline())
                        if result == None: break
                        bus.append(result)
                elif line.startswith('BRANCH DATA FOLLOWS'):
                    while True:
                        result = self.parse_branch(file_input.readline())
                        if result == None: break
                        branch.append(result)
                elif line.startswith('LOSS ZONES FOLLOWS'):
                    while True:
                        result = self.parse_losszone(file_input.readline())
                        if result == None: break
                        # bus.append(result)
                elif line.startswith('INTERCHANGE DATA FOLLOWS'):
                    while True:
                        result = self.parse_interchange(file_input.readline())
                        if result == None: break
                        # bus.append(result)
                elif line.startswith('TIE LINES FOLLOW'):
                    while True:
                        result = self.parse_title(file_input.readline())
                        if result == None: break
                        # bus.append(result)
                else:
                    raise ValueError(f'unexpected line: {line}')
                
        print(bus)
        print('=============')
        print(branch)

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
        # text[1 : 9]
        # text[10 : 30]
        # text[31 : 37]
        # text[38 : 42]
        # text[43]
        case_ident = text[45 : 73]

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


class Powerflow:
    def __init__(self):
        pass

    @staticmethod
    def load(path: str):
        pass
