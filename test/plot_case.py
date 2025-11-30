import os
import numpy as np
import scipy
import time
import matplotlib.pyplot as plt

from basic_powerflow.case import Case, Bus, Branch, BusType
from basic_powerflow.alg.gauss import GaussSeidel
from basic_powerflow.alg.newton import NewtonRaphson
from basic_powerflow.alg.newton_sparse import NewtonRaphsonSparse
from basic_powerflow.alg.levenberg import LevenbergMarquardt
from basic_powerflow.alg.pq_decoupled import PQDecoupled
from basic_powerflow.alg.xb_decoupled import XBDecoupled
from basic_powerflow.alg.bx_decoupled import BXDecoupled
from basic_powerflow.alg.newton_sparse import NewtonRaphsonSparse

if __name__ == '__main__':
    max_iteration = 50
    tolerance = 1e-6

    casefile = 'ieee14cdf.txt'
    solvers = [
        GaussSeidel(tolerance=tolerance, max_iteration=max_iteration),
        NewtonRaphson(tolerance=tolerance, max_iteration=max_iteration),
        NewtonRaphsonSparse(tolerance=tolerance, max_iteration=max_iteration),
        PQDecoupled(tolerance=tolerance, max_iteration=max_iteration),
        XBDecoupled(tolerance=tolerance, max_iteration=max_iteration),
        BXDecoupled(tolerance=tolerance, max_iteration=max_iteration),
        LevenbergMarquardt(
            tolerance=tolerance, max_iteration=max_iteration,
            c0=1e-4, c1=0.8, c2=0.95,
            alpha=0.1, alpha_min=1e-3, p1=10, p2=0.1
        )
    ]

    # casefile = 'ieee118cdf.txt'
    # solvers = [
    #     GaussSeidel(tolerance=tolerance, max_iteration=max_iteration),
    #     NewtonRaphson(tolerance=tolerance, max_iteration=max_iteration),
    #     NewtonRaphsonSparse(tolerance=tolerance, max_iteration=max_iteration),
    #     LevenbergMarquardt(
    #         tolerance=tolerance, max_iteration=max_iteration,
    #         c0=1e-4, c1=0.8, c2=0.95,
    #         alpha=0.1, alpha_min=1e-3, p1=10, p2=0.1
    #     )
    # ]

    time_plot_x = []
    time_plot_y = []

    plt.figure(figsize=(6, 6))
    plot_x = list(range(0, 100))
    for solver in solvers:
        path = os.path.join(os.path.dirname(__file__), '..', 'data', casefile)
        case = Case(path)

        begin = time.perf_counter()
        [V, converged, iteration] = solver.solve(case)
        end = time.perf_counter()

        time_plot_x.append(type(solver).__name__)
        time_plot_y.append((end - begin) * 1000000 / iteration)

        length = len(solver.plot_data['err'])
        plt.plot(plot_x[0 : length], solver.plot_data['err'], label=type(solver).__name__)

    plt.title('Case ' + casefile.split('.')[0])
    plt.xlabel('Iteration')
    plt.ylabel('Error')
    plt.yscale('log')
    plt.legend()
    plt.grid(True)
    plt.show()

    plt.figure(figsize=(6, 6))
    plt.title('Case ' + casefile.split('.')[0])
    plt.ylabel('Average Time per Iteration (us)')
    plt.bar(time_plot_x, time_plot_y)
    plt.yscale('log')
    plt.xticks(rotation=45, ha='right')
    plt.tight_layout()
    plt.show()

