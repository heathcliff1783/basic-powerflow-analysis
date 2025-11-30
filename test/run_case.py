import os
import numpy as np

from basic_powerflow.case import Case, Bus, Branch, BusType
from basic_powerflow.alg.gauss import GaussSeidel
from basic_powerflow.alg.newton import NewtonRaphson
from basic_powerflow.alg.levenberg import LevenbergMarquardt
from basic_powerflow.alg.pq_decoupled import PQDecoupled
from basic_powerflow.alg.xb_decoupled import XBDecoupled
from basic_powerflow.alg.bx_decoupled import BXDecoupled
from basic_powerflow.alg.newton_sparse import NewtonRaphsonSparse

if __name__ == '__main__':
    # casefile = 'ieee14cdf.txt'
    casefile = 'ieee118cdf.txt'
    path = os.path.join(os.path.dirname(__file__), '..', 'data', casefile)
    print(path)
    case = Case(path)

    # solver = GaussSeidel(tolerance=1e-6, max_iteration=2000)
    solver = NewtonRaphson(tolerance=1e-6, max_iteration=20)
    # solver = NewtonRaphsonSparse(tolerance=1e-6, max_iteration=20)
    # solver = PQDecoupled(tolerance=1e-6, max_iteration=100)
    # solver = XBDecoupled(tolerance=1e-6, max_iteration=100)
    # solver = BXDecoupled(tolerance=1e-6, max_iteration=100)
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

    # case.write('test.txt')
    case.print_result()

