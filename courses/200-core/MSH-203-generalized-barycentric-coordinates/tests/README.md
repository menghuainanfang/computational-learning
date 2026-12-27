# 验证方法与验收标准

[课程目录](../README.md) · [上一篇](../notes/07-坐标梯度与网格映射.md) · [FEALPy 实验](../labs/README.md)

## 十二、数值实验需要验证哪些数学性质？

至此，我们已经具备了开展四边形广义重心坐标数值实验所需要的主要理论工具。

为了保证后续程序实现的正确性，我们将此前得到的数学性质统一整理为如下验证指标。

设

$$
\boldsymbol{\lambda}= (\lambda_1,\lambda_2,\lambda_3,\lambda_4)^T.
$$

| 验证项目 | 验证量 | 理论值 |
|---|---|---|
| 非负性 | $\min_i\lambda_i$ | 非负 |
| 单位分解 | $\sum_i\lambda_i-1$ | 0 |
| 线性再现 | $\lVert\boldsymbol{V}\boldsymbol{\lambda}-\boldsymbol{x}\rVert_2$ | 0 |
| 顶点插值 | $\lambda_i(\boldsymbol{v}_j)-\delta_{ij}$ | 0 |
| 梯度零和 | $\lVert\boldsymbol{G}\boldsymbol{1}\rVert_2$ | 0 |
| 梯度再现 | $\lVert\boldsymbol{V}\boldsymbol{G}^T-\boldsymbol{I}\rVert_F$ | 0 |
| 逆映射 | $\lVert\boldsymbol{F}(\boldsymbol{F}^{-1}(\boldsymbol{x}))-\boldsymbol{x}\rVert_2$ | 0 |
| 初始映射 | $\lVert\boldsymbol{J}_0-\boldsymbol{I}\rVert_F$ | 0 |

其中 $\|\cdot\|_F$ 表示矩阵的 Frobenius 范数。

除此之外，我们还需要通过独立的数值微分方法验证解析梯度，以及通过动态变形实验研究以下三个网格质量指标。

$$
\boxed{ \det\boldsymbol{J},\qquad \sigma_{\min}(\boldsymbol{J}),\qquad \kappa_2(\boldsymbol{J}). }
$$

它们分别用于考察局部有向面积变化、最小拉伸比例以及不同方向上的拉伸差异。 

## 复验要求

1. 常规单元使用双精度。位置再现误差按单元直径归一化，梯度零和误差乘以直径。逐项记录最大误差和最坏点。顶点与边界独立测试。
2. 第 8.5 节梯形点应得到 $(15,12,4,5)/36$。第 10.1 节的一般四边形上，顶点均值处的等参权重均为 $1/4$，Wachspress 权重为 $(72,80,75,81)/308$。第 11.4 节给出梯度矩阵。
3. 用内部点的中心差分独立检验每个梯度分量。记录步长、误差、观测阶和舍入误差影响。差分模板不得越过边界。
4. 整体仿射变形应精确再现。仅移动第三顶点时，比较直接计算的行列式与第 11.9 节的预测。采样最小值只代表样本。另存近退化、逆映射失败和失去严格凸性的记录。

## 第 6.3 节自检

如何把单位正方形内部的非唯一性推广到任意严格凸四边形？由第 9.7 节可取一组严格正的权重。沿约束矩阵任一非零零空间向量作足够小的正、负扰动，各分量仍为正。可行集是仿射直线与闭概率单纯形的交，因而是非退化闭线段。

---

[课程目录](../README.md) · [上一篇](../notes/07-坐标梯度与网格映射.md) · [FEALPy 实验](../labs/README.md)

## 复跑记录

Python 3.12.16，FEALPy 3.4.0，CPU、NumPy 后端、float64。只复制程序、演示模板和测试到新目录，执行全套实验和 pytest。12 项测试通过，宿主环境的 anyio 插件报告一条 pytest 弃用警告。两次输出的 CSV、JSON、PNG 与离线 HTML 逐字节一致。没有验证其他后端或 Windows 环境。

| 实验 | 实测 | 如何复核 |
|---|---|---|
| EX01 | 861 个点，最大位置分量误差 4.44e-16 | [汇总](../labs/results/summary.json) |
| EX02 | 中心两种极端权重的像距为 0.5 | [权重与位移](../labs/results/square.csv) |
| EX03 | 常规四边形各项核验的最大误差 2.365e-14。一般四边形两种权重的最大分量差 0.01671835 | [分区域记录](../labs/results/coordinates.csv) |
| EX04 | 三点的最大分量误差在最佳步长档分别为 Q1 7.00e-12、W 6.76e-12 | [各档差分](../labs/results/difference.csv) |
| EX05 | 单顶点运动中，行列式与解析预测的最大绝对差 8.88e-16 | [三档采样](../labs/results/motion.csv) |

常规单元的恒等式以 1e-10 为限。短边缩至 1e-6 时，Q1 映射的顶点最大条件数约 2.0e6，FEALPy 与独立 Q1 物理梯度差达到 3.49e-10，超过常规阈值。近退化组单独使用 2e-8 的梯度回归阈值，同时保留实测值。测试通过不代表这组数据满足常规阈值。

[测试代码](test_course.py) 还覆盖重复顶点、共线、反向编号、凹单元、逆映射越界和迭代次数耗尽。测试结果依赖已生成的汇总和运动数据，先执行全部实验再运行测试。
