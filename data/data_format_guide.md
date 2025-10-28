# IEEE Common Data Format (CDF) 详解

## 概述

IEEE Common Data Format 是用于交换已求解潮流数据的标准格式。这个格式由 IEEE 在 1973 年定义，广泛用于电力系统潮流分析。

## 数据文件结构

数据文件由多个部分组成，每个部分有：
1. **起始卡片** - 标识部分开始
2. **数据卡片** - 包含实际数据
3. **结束卡片** - 标识部分结束

### 数据类型代码
- `A` - 字母数字（无特殊字符）
- `I` - 整数
- `F` - 浮点数
- `*` - 必填项

---

## 1. 标题数据 (Title Data)

文件的第一行，包含基本信息：

**格式说明：**
- 第 2-9 列：日期 (DD/MM/YY)
- 第 11-30 列：创建者姓名
- 第 32-37 列：**MVA 基准值** (必填)
- 第 39-42 列：年份
- 第 44 列：季节 (S=夏季, W=冬季)
- 第 46-73 列：案例标识

**IEEE 14 节点示例：**
```
08/19/93 UW ARCHIVE           100.0  1962 W IEEE 14 Bus Test Case
```
- 日期: 08/19/93
- 来源: UW ARCHIVE
- **基准值: 100.0 MVA**
- 年份: 1962
- 季节: W (冬季)
- 案例: IEEE 14 Bus Test Case

---

## 2. 母线数据 (Bus Data)

### 起始卡片
```
BUS DATA FOLLOWS                            14 ITEMS
```
表示有 14 个母线数据项

### 母线数据格式

每一行代表一个母线节点，主要字段：

| 列 | 字段 | 说明 |
|---|---|---|
| 1-4 | 母线编号 | 唯一标识符 |
| 7-17 | 名称 | 母线名称（左对齐）|
| 19-20 | 区域编号 | 负荷流区域（不能为0）|
| 25-26 | **类型** | **0=PQ, 2=PV, 3=平衡节点** |
| 28-33 | **最终电压** | 标幺值 (p.u.) |
| 34-40 | **最终相角** | 度数 |
| 41-49 | **负荷 MW** | 有功负荷 |
| 50-59 | **负荷 MVAR** | 无功负荷 |
| 60-67 | **发电 MW** | 有功发电 |
| 68-75 | **发电 MVAR** | 无功发电 |
| 77-83 | 基准电压 | kV |
| 85-90 | 期望电压 | p.u. |
| 91-98 | MVAR 上限 | 发电机无功上限 |
| 99-106 | MVAR 下限 | 发电机无功下限 |
| 107-114 | **并联电导 G** | 标幺值 |
| 115-122 | **并联电纳 B** | 标幺值 |

### 母线类型详解

- **Type 0 (PQ 节点)**: 负荷节点
  - 已知: P (有功), Q (无功)
  - 求解: V (电压幅值), δ (相角)
  
- **Type 2 (PV 节点)**: 发电机节点
  - 已知: P (有功), V (电压幅值)
  - 求解: Q (无功), δ (相角)
  - 需要设置 MVAR 上下限
  
- **Type 3 (平衡节点)**: 参考节点
  - 已知: V (电压幅值), δ (相角，通常为0)
  - 求解: P (有功), Q (无功)
  - 系统中**必须有且只有一个**

### IEEE 14 节点示例解析

**节点 1 (平衡节点):**
```
   1 Bus 1     HV  1  1  3 1.060    0.0      0.0      0.0    232.4   -16.9
```
- 编号: 1
- 名称: Bus 1 HV
- 类型: **3 (平衡节点)**
- 电压: 1.060 p.u.
- 相角: 0.0°
- 负荷: 0 MW, 0 MVAR
- 发电: 232.4 MW, -16.9 MVAR

**节点 2 (PV 节点):**
```
   2 Bus 2     HV  1  1  2 1.045  -4.98     21.7     12.7     40.0    42.4     0.0  1.045    50.0   -40.0
```
- 编号: 2
- 类型: **2 (发电机节点 PV)**
- 电压: 1.045 p.u.
- 相角: -4.98°
- 负荷: 21.7 MW, 12.7 MVAR
- 发电: 40.0 MW, 42.4 MVAR
- 无功限制: [−40.0, 50.0] MVAR

**节点 9 (PQ 节点):**
```
   9 Bus 9     LV  1  1  0 1.056 -14.94     29.5     16.6      0.0     0.0     0.0  0.0       0.0     0.0   0.0    0.19
```
- 编号: 9
- 类型: **0 (负荷节点 PQ)**
- 电压: 1.056 p.u. (求解结果)
- 相角: -14.94° (求解结果)
- 负荷: 29.5 MW, 16.6 MVAR
- 发电: 0 MW, 0 MVAR
- 并联电纳 B: 0.19 p.u.

---

## 3. 支路数据 (Branch Data)

### 起始卡片
```
BRANCH DATA FOLLOWS                         20 ITEMS
```
表示有 20 条支路（线路或变压器）

### 支路数据格式

| 列 | 字段 | 说明 |
|---|---|---|
| 1-4 | 首端母线 | Tap bus (抽头侧) |
| 6-9 | 末端母线 | Z bus (阻抗侧) |
| 17 | 回路编号 | 并联线路标识（通常为1）|
| 19 | **类型** | **0=线路, 1=固定变比, 2=有载调压** |
| 20-29 | **电阻 R** | 标幺值 |
| 30-40 | **电抗 X** | 标幺值（不能为0）|
| 41-50 | **充电电纳 B** | 标幺值（总充电电纳）|
| 51-55 | MVA 额定值 1 | 线路容量限制 |
| 77-82 | **变压器变比** | 最终变比 |
| 84-90 | 相移角度 | 度数（移相器）|

### 支路类型详解

- **Type 0**: 输电线路
  - R, X, B 都有值
  - 变比为 0.0（或空）
  
- **Type 1**: 固定变比变压器
  - R, X 通常很小或为 0
  - B = 0
  - 变比非零（如 0.932）
  
- **Type 2**: 有载调压变压器 (TCUL/LTC)
  - 用于电压控制
  - 变比可调

### IEEE 14 节点示例解析

**普通输电线路 (1-2):**
```
   1    2  1  1 1 0  0.01938   0.05917     0.0528     0     0     0    0 0  0.0       0.0
```
- 首端: 节点 1
- 末端: 节点 2
- 类型: **0 (输电线路)**
- R = 0.01938 p.u.
- X = 0.05917 p.u.
- B = 0.0528 p.u.（线路充电）
- 变比 = 0.0（表示非变压器）

**变压器线路 (4-7):**
```
   4    7  1  1 1 0  0.0       0.20912     0.0        0     0     0    0 0  0.978     0.0
```
- 首端: 节点 4
- 末端: 节点 7
- 类型: **0 (但 R=0 表示理想变压器)**
- R = 0.0 p.u.
- X = 0.20912 p.u.
- B = 0.0 p.u.
- **变比 = 0.978** (非标准变比)

**变压器线路 (5-6):**
```
   5    6  1  1 1 0  0.0       0.25202     0.0        0     0     0    0 0  0.932     0.0
```
- 变比 = 0.932

---

## 4. 其他数据部分

### 损耗区域 (Loss Zones)
```
LOSS ZONES FOLLOWS                     1 ITEMS
  1 IEEE 14 BUS
-99
```
定义损耗计算区域

### 交换数据 (Interchange Data)
```
INTERCHANGE DATA FOLLOWS                 1 ITEMS
 1    2 Bus 2     HV    0.0  999.99  IEEE14  IEEE 14 Bus Test Case
-9
```
- 区域 1
- 平衡节点: 2
- 区域交换: 0.0 MW
- 容差: 999.99 MW

### 联络线数据 (Tie Lines)
```
TIE LINES FOLLOWS                     0 ITEMS
-999
```
区域间联络线（本例无）

---

## 数据使用流程

### 1. 构建导纳矩阵 (Ybus)

从支路数据计算：

对于线路 i-j:
- 支路导纳: $y_{ij} = \frac{1}{R_{ij} + jX_{ij}}$
- 充电电纳: $y_c = jB_{ij}/2$ (每侧)

对于变压器:
- 考虑变比 $k$: $Y_{ij} = \frac{y_{ij}}{k}$

矩阵元素:
- 对角元素: $Y_{ii} = \sum_{j} y_{ij} + y_{i0}$ (包括并联导纳)
- 非对角元素: $Y_{ij} = -y_{ij}$

### 2. 设置初始值

根据母线类型:
- **PQ 节点**: 设置 $P_i^{spec}$, $Q_i^{spec}$; 初始 $V_i = 1.0$, $\delta_i = 0$
- **PV 节点**: 设置 $P_i^{spec}$, $V_i^{spec}$; 初始 $Q_i = 0$
- **平衡节点**: 设置 $V_{slack}$, $\delta_{slack} = 0$

### 3. 潮流计算

选择算法：
1. **Gauss-Seidel**: 简单但收敛慢
2. **Newton-Raphson**: 快速收敛（推荐）
3. **Fast Decoupled**: 快速且内存效率高

### 4. 结果输出

- 母线电压幅值和相角
- 发电机有功和无功出力
- 负荷有功和无功
- 线路潮流
- 系统总损耗

---

## 单位约定

### 标幺值系统 (Per Unit)

基准值:
- $S_{base} = 100$ MVA (从标题数据读取)
- $V_{base}$ = 母线基准电压 (kV)

转换公式:
- $Z_{p.u.} = Z_{\Omega} \times \frac{S_{base}}{V_{base}^2}$
- $P_{p.u.} = \frac{P_{MW}}{S_{base}}$
- $Y_{p.u.} = Y_{Siemens} \times \frac{V_{base}^2}{S_{base}}$

### IEEE 14 节点系统

- $S_{base} = 100$ MVA
- 例如节点 9 负荷: 29.5 MW = 0.295 p.u.

---

## 编程实现要点

### 1. 数据解析

```python
# 读取母线数据
bus_num = int(line[0:4])
bus_type = int(line[24:26])
voltage = float(line[27:33])
angle = float(line[33:40])
load_mw = float(line[40:49])
load_mvar = float(line[49:59])
gen_mw = float(line[59:67])
gen_mvar = float(line[67:75])
g_shunt = float(line[106:114])
b_shunt = float(line[114:122])
```

### 2. 构建 Ybus

```python
import numpy as np
from scipy.sparse import lil_matrix

# 使用稀疏矩阵
Ybus = lil_matrix((n_bus, n_bus), dtype=complex)

# 添加支路导纳
for branch in branches:
    i, j = branch.from_bus, branch.to_bus
    y = 1 / (branch.r + 1j * branch.x)
    yc = 1j * branch.b / 2
    
    Ybus[i,i] += y + yc
    Ybus[j,j] += y + yc
    Ybus[i,j] -= y
    Ybus[j,i] -= y
    
# 添加并联导纳
for bus in buses:
    Ybus[bus.num, bus.num] += bus.g_shunt + 1j * bus.b_shunt
```

### 3. 分类母线

```python
slack_bus = [b for b in buses if b.type == 3][0]  # 必须有一个
pv_buses = [b for b in buses if b.type == 2]
pq_buses = [b for b in buses if b.type == 0]
```

### 4. 牛顿-拉夫逊迭代

```python
# 计算功率不平衡
def calculate_mismatch(V, P_spec, Q_spec, Ybus):
    P_calc = np.real(V * np.conj(Ybus @ V))
    Q_calc = np.imag(V * np.conj(Ybus @ V))
    dP = P_spec - P_calc
    dQ = Q_spec - Q_calc
    return dP, dQ

# 构建雅可比矩阵
def build_jacobian(V, Ybus):
    # J1, J2, J3, J4 子矩阵
    # ...
    return J

# 主迭代循环
while max_mismatch > tolerance:
    dP, dQ = calculate_mismatch(V, P_spec, Q_spec, Ybus)
    J = build_jacobian(V, Ybus)
    dx = np.linalg.solve(J, np.concatenate([dP, dQ]))
    V += dx  # 更新电压
```

---

## 常见问题

### Q1: 为什么有些线路电阻为 0?
A: 表示理想变压器，只有电抗，可忽略电阻损耗。

### Q2: 变压器变比 0.978 是什么意思?
A: 表示变压器的实际变比，电压从高压侧到低压侧按此比例变化。

### Q3: 并联电纳 B 的正负?
A: 正值表示电容性（提供无功），负值表示电感性（吸收无功）。

### Q4: 为什么需要稀疏矩阵?
A: 实际电力系统很大（几千个节点），导纳矩阵非常稀疏（大部分为0），稀疏矩阵节省内存和计算时间。

### Q5: 如何选择排序方案?
A: 
- **Minimum Degree**: 减少 LU 分解的填充元素
- **Cuthill-McKee**: 减少带宽
- **AMD (Approximate Minimum Degree)**: 平衡速度和效果

---

## 总结

IEEE CDF 格式提供了完整的电力系统拓扑和参数信息：

1. **母线数据** → 节点类型、负荷、发电、电压约束
2. **支路数据** → 网络拓扑、阻抗、变压器参数
3. 使用标幺值系统统一单位
4. 支持大规模系统的稀疏矩阵表示

理解这个格式是进行潮流计算的第一步！
