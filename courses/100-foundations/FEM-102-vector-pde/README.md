# FEM-102｜向量值 PDE 与耦合系统

设一种溶质以两种形态随流体运动，二者可以相互转化。记两种形态的浓度为 $u_1$ 和 $u_2$。第一条方程中的 $-u_2$ 离散后落在矩阵的哪个位置？给定的 $u_2$ 边界值怎样影响内部的 $u_1$？

本课用同一个双分量算例讨论这两个问题。阅读前请先熟悉 [FEM-101 稳态反应–对流–扩散方程](https://github.com/suanhaitech/meshflow_group/tree/main/courses/100-foundations/FEM-101-reaction-advection-diffusion) 中的弱形式、标量有限元装配和 Dirichlet 边界消元。

## 讲义

| 专题 | 主要问题 |
|---|---|
| [一　耦合模型与向量弱问题](notes/01-耦合模型与向量弱问题.md) | 怎样从转化速率写出反应矩阵？什么条件能保证弱解存在且唯一？ |
| [二　乘积空间与块装配](notes/02-乘积空间与块装配.md) | 如何给两组自由度编号，装配非对角块并处理非零边界？ |
| [三　向量有限元误差与收敛验证](notes/03-求解实现与误差验证.md) | 网格间距减半时，函数和梯度的误差各应减少多少？ |
| [四　FEALPy 耦合系统求解流程](notes/04-FEALPy耦合系统求解流程.md) | 怎样把弱形式写成程序？没有解析解时还能检查哪些量？ |

想先运行程序，可以读完第二篇后直接看第四篇，再用第三篇的误差估计解释[加密实验](labs/README.md)的结果。

[验证方法与结果](tests/README.md) · [参考资料与代码来源](references.md)

## 主要符号

| 符号 | 约定 |
|---|---|
| $d,m,N$ | 空间维数、分量数、每分量标量全局自由度数 |
| $\boldsymbol{u},\boldsymbol{v};\boldsymbol{f},\boldsymbol{g}$ | 未知向量场、测试函数；源项与 Dirichlet 数据 |
| $a,\boldsymbol{\beta},\boldsymbol{C}$ | 共享标量扩散、给定速度、零阶反应矩阵 |
| $\boldsymbol{C}_{\mathrm{sym}}$ | 反应矩阵的对称部分 $(\boldsymbol{C}+\boldsymbol{C}^T)/2$ |
| $V,\boldsymbol{\ell}+V$ | 零迹乘积空间 $[H_0^1(\Omega)]^m$；具有给定边界迹的仿射空间 |
| $S_h,V_h$ | 标量连续 Lagrange 空间；乘积空间的零迹子空间 $(S_h)^m\cap V$ |
| $K,\boldsymbol{F}_K,J_K$ | 单元、正向 Jacobian 矩阵、其行列式；$\boldsymbol{F}_K$ 对应 FEM-101 的 $\boldsymbol{J}_K$ |
| $r,s=1,\ldots,m$ | 数学分量编号；代码索引为 r0=r-1、s0=s-1 |
| $i,j,m_K(i)$ | 单元局部测试、试探编号；标量局部至全局编号 |
| $\mathcal{A},L,c_A$ | 连续双线性型、载荷泛函及双线性型连续性常数 |
| $\boldsymbol{A},\boldsymbol{F},\boldsymbol{U}$ | 整体代数矩阵、载荷向量、分量优先系数向量 |
| $\boldsymbol{A}_{rs},\boldsymbol{A}_K^{rs}$ | 全局块、单元块；行对应测试，列对应试探 |
| $\boldsymbol{K}_a,\boldsymbol{B},\boldsymbol{M}$ | 标量扩散、对流、质量矩阵 |
| $\sigma,\tau$ | 制造解中正弦乘积及其沿给定速度的方向导数 |
| $I,D$ | 内部与 Dirichlet 自由度集合；块内下标表示对应子矩阵 |

向量梯度 $(\nabla\boldsymbol{u})_{r\alpha}=\partial_\alpha u_r$ 的大小为 $m\times d$。向量函数的范数由分量平方和构成，$\|\boldsymbol{v}\|_V=|\boldsymbol{v}|_{H^1}$ 仅在零迹空间上作为范数；完整 $H^1$ 范数另含 $L^2$ 项。

## 运行双分量算例

在课程根目录执行以下命令。

```text
python labs/双分量耦合实验.py
```

程序使用 FEALPy 的 NumPy 后端，另需 SciPy 和 Matplotlib。运行后会更新本地实验数据并生成三幅图。

2026-12-08 本地复验采用 Python 3.13.2、FEALPy 3.4.0（源码可编辑安装，commit `69faa5f41e3c12633ed714520c3ec512eb1a784b`）、NumPy 2.5.3、SciPy 1.18.1、SymPy 1.14.0、Matplotlib 3.11.2，NumPy/CPU 后端。网格由 `TriangleMesh.from_box([0,1,0,1], nx=n, ny=n)` 生成。在该环境中，四次网格计算和通用求解器的 18 组验证均与原记录一致，第四篇的示例也可独立运行。

若误差与表中数值略有差别，先比较三角形的顶点编号和连接关系。复验时，两份版本号同为 FEALPy 3.4.0 的安装包沿不同的对角线划分正方形。采用相同剖分后，最粗网格上的误差差异降到了浮点舍入量级。

## 实验结果

在单位正方形上取连续分片一次元。两个分量共用常扩散系数和常速度，反应矩阵为非对称常矩阵，全边界给定 Dirichlet 数据。

取 $n=8,16,32,64$。最后一次加密时，向量 $L^2$ 误差的观测阶为 1.99866，$H^1$ 半范数误差的观测阶为 0.99934。也就是说，网格间距减半，前者约为原来的四分之一，后者约为原来的一半。

[各级网格误差](labs/results/收敛结果.csv) · [矩阵装配与自由度排列检查](labs/results/结构核对.json)

## 符号规范依据

数学记号遵循 [Meshflow 数学符号与领域记号约定](https://github.com/suanhaitech/meshflow_group/blob/main/standards/meshflow_mathematical_notation_standard.md)，向量、矩阵和张量采用 `\boldsymbol{}`，分量使用普通数学斜体；数学空间的记号不因其元素为向量而加粗。与 SuanhaiOS 上位标准的 `\bm{}` 差异仍待团队协调。

## 延伸练习

[通用模型与求解器](tests/收束求解器/README.md)需要 SymPy。可先保持模型不变，把一次元换成二次元，比较两次计算的误差阶。[验证说明](tests/README.md)给出了 1—3 维盒区域上的双分量试验和三分量多项式检验。

时间依赖问题见 FEM-103，速度与压力的耦合见 CFD-201。本课未涉及混合约束、非线性耦合、交叉扩散和强对流稳定化。
