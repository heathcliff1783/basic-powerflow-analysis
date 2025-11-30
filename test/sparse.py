import os
import numpy as np
import scipy
import matplotlib.pyplot as plt

from basic_powerflow.case import Case, Bus, Branch, BusType
from basic_powerflow.alg.newton import NewtonRaphson
from basic_powerflow.alg.newton_sparse import NewtonRaphsonSparse

def plot_matrix_nonzero(title: str, matrix: np.ndarray):
    # coo = matrix.tocoo()
    # mask = np.zeros(matrix.shape, dtype=int)
    # mask[coo.row, coo.col] = 1
    mask = (np.abs(matrix) > 1e-10)

    plt.figure(figsize=(6, 6))
    plt.imshow(mask, cmap='binary', interpolation='nearest')
    # plt.colorbar(label='Zero / Non Zero')
    plt.title(title)
    plt.xticks([0, len(matrix) - 1])
    plt.yticks([0, len(matrix) - 1])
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

    # Before ordering
    P, L, U = scipy.linalg.lu(J.toarray())
    plot_matrix_nonzero('J Before Ordering', J.toarray())
    plot_matrix_nonzero('LU Factors Before Ordering', L + U)

    # After ordering
    mdo, rmdo = solver.minimal_degree_ordering(J)
    JO = J.toarray()[np.ix_(mdo, mdo)]
    P, L, U = scipy.linalg.lu(JO)
    plot_matrix_nonzero('J After Ordering', JO)
    plot_matrix_nonzero('LU Factors After Ordering', L + U)
