import numpy as np
from basic_powerflow.case import Case, Bus, Branch, BusType
from basic_powerflow.alg.gauss import GaussSeidel
from basic_powerflow.alg.newton import NewtonRaphson
from basic_powerflow.alg.levenberg import LevenbergMarquardt
from basic_powerflow.alg.pq_decoupled import PQDecoupled
from basic_powerflow.alg.xb_decoupled import XBDecoupled
from basic_powerflow.alg.bx_decoupled import BXDecoupled

if __name__ == '__main__':
    case = Case(None)
    case.base_mva = 100

    case.bus.append(Bus(
        number=1, name='1', type=BusType.REF,
        v_mag=1.05, v_deg=0,
        load_p=0, load_q=0, gen_p=0, gen_q=0,
        shunt_g=0, shunt_b=0
    ))
    case.bus.append(Bus(
        number=2, name='2', type=BusType.PQ,
        v_mag=1.05, v_deg=0,
        load_p=100, load_q=50, gen_p=0, gen_q=0,
        shunt_g=0, shunt_b=0.15
    ))

    case.branch.append(Branch(
        from_bus=1, to_bus=2,
        line_r=0.02, line_x=0.06, line_b=0.10 # 0.05 on each end
    ))

    # solver = GaussSeidel(tolerance=1e-6, max_iteration=20)
    # solver = NewtonRaphson(tolerance=1e-6, max_iteration=20)
    solver = PQDecoupled(tolerance=1e-6, max_iteration=20)
    # solver = LevenbergMarquardt(
    #     tolerance=1e-6, max_iteration=20,
    #     c0=1e-4, c1=0.8, c2=0.95,
    #     alpha=0.1, alpha_min=1e-3, p1=10, p2=0.1
    # )
    y_bus = solver.build_ybus(case.bus, case.branch)
    v, conv, iteration = solver.solve(case)
    print(conv, iteration)
    print(np.abs(v))
    print(np.angle(v))
    print(conv, solver.plot_data['err'])

