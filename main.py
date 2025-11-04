import os
from src.powerflow_copy import CDFParser as Parser
from src.powerflow_algorithms import PowerFlowAlgorithms, print_powerflow_results
from src.csv_save import start_capture, stop_capture


if __name__ == '__main__':
    start_capture()
    try:
        REPO_ROOT = os.path.abspath(os.path.dirname(__file__))
        DATA_FILE = os.path.join(REPO_ROOT, 'data', 'ieee118cdf.txt')
        
        parser = Parser()
        print('Parsing', DATA_FILE)
        parser.parse(DATA_FILE)

        pf = PowerFlowAlgorithms(parser.buses, parser.branches)
        
        print('Admittance matrix (Ybus):')
        pf.print_ybus(precision=6)

        print('\nRunning Gauss-Seidel')
        res = pf.gauss_seidel()
        print_powerflow_results(res, pf)

        print('\nRunning Newton-Raphson with Manual Initialization and LU factorization')
        res = pf.newton_raphson()
        print_powerflow_results(res, pf) 

        print('\nRunning Newton-Raphson with Automatic Differentiation')
        res = pf.newton_raphson_ad()
        print_powerflow_results(res, pf)
        
        print('\nRunning Newton-Raphson with Gmres Solver')
        res = pf.newton_raphson_gmres()
        print_powerflow_results(res, pf)
        
        print('\nRunning Newton-Raphson with Sparse Matrix without Ordering Scheme')
        res = pf.newton_raphson_sparsematrix_withorderingscheme()
        print_powerflow_results(res, pf)
    finally:
        stop_capture()
    