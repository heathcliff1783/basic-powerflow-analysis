# Basic Powerflow Analysis

用于教学与实验的简洁潮流（Power Flow）分析示例工程，包含数据解析、常见潮流算法实现以及结果保存/导出工具，便于用于学习电力系统潮流分析和验证算法。

## 项目简介

- 目标：提供可运行、可阅读的潮流分析代码，实现基本的潮流求解流程（读取网络数据、构建矩阵、迭代求解、结果输出），用于教学与小规模实验。
- 主要功能：
  - 读取常见的 CDF/IEEE 格式输入文件（存放于 `data/`）
  - 实现并比较常见潮流算法（代码在 `src/`）
  - 将计算结果输出为 CSV（见 `output/`）

## 项目结构

- `main.py` — 项目入口示例，用于演示如何执行潮流分析并生成结果。
- `requirements.txt` — Python 依赖列表。
- `data/` — 输入数据文件（例如 `ieee14cdf.txt`、`ieee118cdf.txt`、`cdf.txt` ）。
- `src/` — 源代码目录，包含潮流算法与辅助工具：
  - `src/powerflow.py`、`src/powerflow_algorithms.py`、`src/powerflow_copy.py` — 潮流相关实现与示例
  - `src/csv_save.py` — 结果保存为 CSV 的工具
- `output/` — 运行结果输出目录（包含 `result.csv` 与按时间戳的子目录）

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

3) 安装依赖

```bash
pip install -r requirements.txt
pip install -e .
```

4) 运行示例入口

```bash
python main.py
```

运行结束后，检查 `output/` 目录：

- `output/result.csv` — 汇总或示例结果文件
- `output/<timestamp>/*_result.csv` — 按运行时间保存的详细结果

## 测试文件

在 test 文件夹中，有一些测试代码，可修改其中的注释行实现不同基础功能：
- plot_case: 运行潮流计算，并绘制不同算法的收敛图
- plot_powerflow: 运行潮流计算，并绘制潮流可视化图
- run_case: 运行潮流计算，并输出结果
- simple_2bus: 一个简单的两节点网络，用于在开发过程中验证算法的正确性
- sparse: 稀疏矩阵相关测试与绘图

## 备注

- 如果需使用特定数据集，请把文件放到 `data/` 并在 `main.py` 或对应脚本中指定路径。
- 当前项目面向教学与实验，欢迎根据需要扩展算法与数据解析逻辑。

## 数据来源

https://www.ee.washington.edu/research/pstca/
