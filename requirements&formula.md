# Program Requirements

The program should include but not limited to the following functions:

• load input data and formulate the admittance matrix (Ybus).

• power flow algorithms: gauss seidel, newton raphson, pq decoupled, fast decoupled, etc.

• calculate jacobian if newton iteration is used: (1) Manual programming (2) Automatic Differentiation (AD)* [2].

• solve linear system $AX = b$: (1) Elimination methods: LU factorization; (2) Iterative methods: gmres* .

• use sparse matrix* and implement one ordering scheme* if LU factorization is chosen.

• print out results: bus voltage, generation ,load, line flows and loss of the system.

---
加载输入数据并构建导纳矩阵 (Ybus)
潮流算法：高斯-赛德尔、牛顿-拉夫逊、PQ解耦、快速解耦等
雅可比矩阵计算方法（手动编程和自动微分）
线性系统求解方法（LU分解和迭代方法如GMRES）
稀疏矩阵和排序方案的使用
结果输出：母线电压、发电量、负荷、线路潮流和系统损耗


## Mathematical Formulas

### 1. Admittance Matrix (Ybus) 导纳矩阵

The bus admittance matrix:

$$Y_{bus} = \begin{bmatrix}
Y_{11} & Y_{12} & \cdots & Y_{1n} \\
Y_{21} & Y_{22} & \cdots & Y_{2n} \\
\vdots & \vdots & \ddots & \vdots \\
Y_{n1} & Y_{n2} & \cdots & Y_{nn}
\end{bmatrix}$$

Diagonal elements:
$$Y_{ii} = \sum_{j=1, j \neq i}^{n} y_{ij} + y_{i0}$$

Off-diagonal elements:
$$Y_{ij} = -y_{ij}$$

where $y_{ij}$ is the admittance of the line between bus $i$ and bus $j$, and $y_{i0}$ is the shunt admittance at bus $i$.

### 2. Power Flow Equations 潮流方程

Complex power at bus $i$:
$$S_i = P_i + jQ_i = V_i I_i^*$$

Power injection:
$$S_i = V_i \sum_{j=1}^{n} Y_{ij}^* V_j^*$$

Real and reactive power:
$$P_i = \sum_{j=1}^{n} |V_i||V_j||Y_{ij}|\cos(\theta_{ij} - \delta_i + \delta_j)$$

$$Q_i = \sum_{j=1}^{n} |V_i||V_j||Y_{ij}|\sin(\theta_{ij} - \delta_i + \delta_j)$$

where $\delta_i$ is the voltage angle at bus $i$, and $\theta_{ij}$ is the angle of $Y_{ij}$.

Mismatch equations:
$$\Delta P_i = P_i^{spec} - P_i^{calc}$$
$$\Delta Q_i = Q_i^{spec} - Q_i^{calc}$$

### 3. Gauss-Seidel Method 高斯-赛德尔方法

Voltage update for PQ and PV buses:
$$V_i^{(k+1)} = \frac{1}{Y_{ii}} \left[ \frac{P_i - jQ_i}{V_i^{(k)*}} - \sum_{j=1, j \neq i}^{n} Y_{ij} V_j^{(k)} \right]$$

For PV buses, voltage magnitude correction:
$$V_i^{(k+1)} = |V_i^{spec}| \frac{V_i^{(k+1)}}{|V_i^{(k+1)}|}$$

Convergence criterion:
$$\max(|\Delta V_i|) < \epsilon$$

### 4. Newton-Raphson Method 牛顿-拉夫孙方法

The Newton-Raphson iteration: 
$$\begin{bmatrix}
\Delta P \\
\Delta Q
\end{bmatrix} = J \begin{bmatrix}
\Delta \delta \\
\Delta |V|
\end{bmatrix}$$

Jacobian matrix:
$$J = \begin{bmatrix}
\frac{\partial P}{\partial \delta} & \frac{\partial P}{\partial |V|} \\
\frac{\partial Q}{\partial \delta} & \frac{\partial Q}{\partial |V|}
\end{bmatrix} = \begin{bmatrix}
J_1 & J_2 \\
J_3 & J_4
\end{bmatrix}$$

Update equation:
$$\begin{bmatrix}
\delta^{(k+1)} \\
|V|^{(k+1)}
\end{bmatrix} = \begin{bmatrix}
\delta^{(k)} \\
|V|^{(k)}
\end{bmatrix} + \begin{bmatrix}
\Delta \delta \\
\Delta |V|
\end{bmatrix}$$

#### Jacobian Elements 

$$\frac{\partial P_i}{\partial \delta_j} = \begin{cases}
|V_i||V_j||Y_{ij}|\sin(\theta_{ij} - \delta_i + \delta_j) & i \neq j \\
-Q_i - |V_i|^2 B_{ii} & i = j
\end{cases}$$

$$\frac{\partial P_i}{\partial |V_j|} = \begin{cases}
|V_i||Y_{ij}|\cos(\theta_{ij} - \delta_i + \delta_j) & i \neq j \\
P_i/|V_i| + |V_i|G_{ii} & i = j
\end{cases}$$

$$\frac{\partial Q_i}{\partial \delta_j} = \begin{cases}
-|V_i||V_j||Y_{ij}|\cos(\theta_{ij} - \delta_i + \delta_j) & i \neq j \\
P_i - |V_i|^2 G_{ii} & i = j
\end{cases}$$

$$\frac{\partial Q_i}{\partial |V_j|} = \begin{cases}
|V_i||Y_{ij}|\sin(\theta_{ij} - \delta_i + \delta_j) & i \neq j \\
Q_i/|V_i| - |V_i|B_{ii} & i = j
\end{cases}$$

where $G_{ii}$ and $B_{ii}$ are the real and imaginary parts of $Y_{ii}$.

### 5. PQ Decoupled Method PQ解耦法

Simplified system:
$$\begin{bmatrix}
\Delta P \\
\Delta Q
\end{bmatrix} \approx \begin{bmatrix}
J_1 & 0 \\
0 & J_4
\end{bmatrix} \begin{bmatrix}
\Delta \delta \\
\Delta |V|
\end{bmatrix}$$

Decoupled equations:
$$\Delta P = J_1 \Delta \delta$$
$$\Delta Q = J_4 \Delta |V|$$

### 6. Fast Decoupled Method 快速解耦法

Assumptions:
- $\theta_{ij} - \delta_i + \delta_j$ is small
- $|Y_{ij}| \ll |Y_{ii}|$
- $Q_i \ll |V_i|^2 B_{ii}$

Simplified Jacobian matrices:
$$J_1 \approx -B'$$
$$J_4 \approx -B''$$

Fast decoupled equations:
$$\Delta P = -B' \Delta \delta$$
$$\Delta Q = -B'' \Delta |V|$$

where $B'$ and $B''$ are constant matrices derived from the imaginary part of $Y_{bus}$.

### 7. LU Factorization LU分解

Decomposition:
$$A = LU$$

where $L$ is lower triangular and $U$ is upper triangular.

Forward substitution:
$$Ly = b$$

Backward substitution:
$$Ux = y$$

For sparse matrices, ordering schemes (e.g., Minimum Degree, Cuthill-McKee) minimize fill-in:
$$P A P^T = L U$$

where $P$ is a permutation matrix.

### 8. GMRES (Generalized Minimal Residual Method)

Krylov subspace method for solving $Ax = b$:

Build Krylov subspace:
$$\mathcal{K}_m = \text{span}\{r_0, Ar_0, A^2r_0, \ldots, A^{m-1}r_0\}$$

where $r_0 = b - Ax_0$ is the initial residual.

Arnoldi process to build orthonormal basis $V_m = [v_1, v_2, \ldots, v_m]$:
$$AV_m = V_{m+1}\bar{H}_m$$

Minimize residual:
$$x_m = x_0 + V_m y_m$$

where $y_m$ minimizes $\|b - Ax_m\| = \|\beta e_1 - \bar{H}_m y\|$ with $\beta = \|r_0\|$.

### 9. Convergence Criteria 收敛准则

Voltage convergence:
$$\max(|\Delta V_i|) < \epsilon_V$$

Power mismatch convergence:
$$\max(|\Delta P_i|, |\Delta Q_i|) < \epsilon_P$$

Typical values: $\epsilon_V = 10^{-5}$, $\epsilon_P = 10^{-6}$ p.u.

### 10. Line Flow Calculations 线路潮流计算

Current flow from bus $i$ to bus $j$:
$$I_{ij} = y_{ij}(V_i - V_j) + y_{i0} V_i$$

Complex power flow:
$$S_{ij} = P_{ij} + jQ_{ij} = V_i I_{ij}^*$$

Line losses:
$$S_{loss,ij} = S_{ij} + S_{ji}$$

Total system losses:
$$P_{loss} = \sum_{i=1}^{n} P_{G,i} - \sum_{i=1}^{n} P_{L,i}$$

