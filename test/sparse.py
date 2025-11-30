import os
import numpy as np
import scipy
import scipy.sparse as sp
from scipy.sparse.linalg import splu
import matplotlib.pyplot as plt

from basic_powerflow.case import Case, Bus, Branch, BusType
from basic_powerflow.alg.newton import NewtonRaphson
from basic_powerflow.alg.newton_sparse import NewtonRaphsonSparse

def plot_matrix_nonzero(title: str, matrix: sp.csc_matrix):
    coo = matrix.tocoo()
    mask = np.zeros(matrix.shape, dtype=int)
    mask[coo.row, coo.col] = 1
    # mask = (np.abs(matrix) > 1e-10)

    plt.figure(figsize=(6, 6))
    plt.imshow(mask, cmap='binary', interpolation='nearest')
    # plt.colorbar(label='Zero / Non Zero')
    plt.title(title)
    plt.xticks([0, matrix.shape[0] - 1])
    plt.yticks([0, matrix.shape[0] - 1])
    plt.grid(which='both', color='gray', linestyle=':', linewidth=0.5)
    plt.show()

if __name__ == '__main__':
    # casefile = 'ieee14cdf.txt'
    casefile = 'ieee118cdf.txt'
    path = os.path.join(os.path.dirname(__file__), '..', 'data', casefile)
    print(path)
    case = Case(path)

    # solver = NewtonRaphson(tolerance=1e-6, max_iteration=20)
    solver = NewtonRaphsonSparse(tolerance=1e-6, max_iteration=20)
    # V, conv, iteration = solver.solve(case)

    pv_index, pq_index, ref_index, V, p_spec, q_spec = solver.prepare_case(case.bus, case.base_mva)
    Y = solver.build_ybus(case.bus, case.branch)
    J = solver.build_jacobian(Y, V, pv_index, pq_index)

    # # Before ordering
    LU = splu(J, permc_spec='NATURAL')
    plot_matrix_nonzero('J Before Ordering', J)
    plot_matrix_nonzero('LU Factors Before Ordering', LU.L + LU.U)

    # After ordering
    mdo, rmdo = solver.minimal_degree_ordering(J)
    JO = J[mdo][:, mdo]
    LU = splu(JO, permc_spec='NATURAL')
    plot_matrix_nonzero('J After Ordering', JO)
    plot_matrix_nonzero('LU Factors After Ordering', LU.L + LU.U)
