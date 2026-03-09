# Basic Powerflow Analysis

用于教学与实验的简洁潮流（Power Flow）分析示例工程，包含数据解析、常见潮流算法实现以及结果保存/导出工具，便于用于学习电力系统潮流分析和验证算法。

## 项目简介

- 目标：提供可运行、可阅读的潮流分析代码，实现基本的潮流求解流程（读取网络数据、构建矩阵、迭代求解、结果输出），用于教学与小规模实验。
- 主要功能：
  - 读取常见的 CDF/IEEE 格式输入文件（存放于 `data/`）
  - 实现并比较常见潮流算法（代码在 `src/`）
  - 将计算结果输出为 CSV（见 `output/`）

## 项目结构

- `requirements.txt` — Python 依赖列表。
- `data/` — 输入数据文件（例如 `ieee14cdf.txt`、`ieee118cdf.txt`、`cdf.txt` ）。
- `src/basic_powerflow` — 源代码目录，包含潮流算法与辅助工具：
  - `case.py` 用于加载、解析和输出数据集
  - `alg/*.py` 各种迭代算法的实现：Gauss-Seidel 法、Newton-Raphson 法、稀疏矩阵的 Newton 法、Levenberg-Marquardt 法、PQ 解耦法、BX 快速解耦法、XB 快速解耦法

## 快速开始

下面给出在 macOS/Linux 下的推荐步骤：

1) 克隆或进入项目目录

```bash
git clone <your-repo-url>
cd basic-powerflow-analysis
```

2) 创建并激活 Python 虚拟环境（推荐）

```bash
python -m venv .venv
source .venv/bin/activate
```

3) 安装依赖，并将当前包加入到 pip 路径中

```bash
pip install -r requirements.txt
pip install -e .
```

4) 运行示例入口

```bash
python test/<file>.py
```

在 test 文件夹中，有一些测试代码，可修改其中的注释行实现不同基础功能：
- plot_case: 运行潮流计算，并绘制不同算法的收敛图
- plot_powerflow: 运行潮流计算，并绘制潮流可视化图
- run_case: 运行潮流计算，并输出结果
- simple_2bus: 一个简单的两节点网络，用于在开发过程中验证算法的正确性
- sparse: 稀疏矩阵相关测试与绘图


## 新手学习建议

如果你是“理论学过一些，但不知道怎么落到代码”的初学者，可以先看：

- `LEARNING_PATH_ZH.md`（按步骤执行的入门实践路线）

## 备注

- 当前项目面向教学与实验，欢迎根据需要扩展算法与数据解析逻辑。

## 数据来源

https://www.ee.washington.edu/research/pstca/
