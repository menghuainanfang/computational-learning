# FEM-102｜向量值 PDE 与耦合系统

本课从多个标量场之间的交换与反应建立耦合模型，连接向量弱形式、适定性、乘积有限元空间、块矩阵装配、FEALPy 实现与收敛验证。先修为泛函分析、数学物理方程及团队有限元基础培训，需掌握 [FEM-101 稳态反应–对流–扩散方程](https://github.com/suanhaitech/meshflow_group/tree/main/courses/100-foundations/FEM-101-reaction-advection-diffusion) 中的弱形式、标量有限元装配与边界消元。

## 学习目标与阅读入口

读者应能解释分量间的耦合如何进入控制方程，推导具有非零 Dirichlet 边界的向量弱形式，利用反应矩阵的对称部分判断适定性的充分条件，并把分量基函数、局部到全局编号、非对角块和整体边界消元对应到 FEALPy 实现。最终能够独立运行一个耦合系统，说明误差和结构核对各自能够验证什么。

1. [耦合模型与向量弱问题](notes/01-耦合模型与向量弱问题.md)：从交换反应建立守恒与强形式，处理非零边界、乘积 Hilbert 空间和适定性。
2. [乘积空间与块装配](notes/02-乘积空间与块装配.md)：构造向量基函数，解释两种自由度排列、单元矩阵与全局块、变系数反应和跨分量边界消元。
3. [向量有限元误差与收敛验证](notes/03-求解实现与误差验证.md)：推导 Céa 和伴随误差估计，区分代数误差与离散误差，核对已有制造解与结构验证。
4. [FEALPy 耦合系统求解流程](notes/04-FEALPy耦合系统求解流程.md)：将模型数据、网格与空间、块装配、边界、求解和误差检查按实际运行顺序连成完整过程，并提供求解后的数据替换练习。

- [实验与自主问题](labs/README.md)
- [验证内容与结果](tests/README.md)
- [资料与实现来源](references.md)

前三篇共用同一个非对称双分量模型，按模型、离散、误差的依赖关系阅读；第四篇串联完整程序流程。沿用原课程连续公式编号 1—18，新增解释中的未编号公式在对应段落就近引用。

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

## 运行

从课程目录运行：

```text
python labs/双分量耦合实验.py
```

依赖 FEALPy、NumPy、SciPy 和 Matplotlib，使用 NumPy 后端。原主线实验记录的验证环境为 Python 3.13、FEALPy 3.4.0（源码安装）。其他 FEALPy 版本需核对接口。

2026-12-08 本地复验采用 Python 3.13.2、FEALPy 3.4.0（源码可编辑安装，commit `69faa5f41e3c12633ed714520c3ec512eb1a784b`）、NumPy 2.5.3、SciPy 1.18.1、SymPy 1.14.0、Matplotlib 3.11.2，NumPy/CPU 后端。主线网格由 `TriangleMesh.from_box([0,1,0,1], nx=n, ny=n)` 生成。在该环境中，主线四档及通用验证十八组记录与原数据一致，第四篇独立示例也通过。

复现数值时需要核对实际源码版本和网格连接关系：另一套同为 FEALPy 3.4.0 的系统安装版使用了不同的三角剖分对角线，两套环境均通过验证，但误差数值略有差异；对齐网格连接后，最小网格的误差差异降至浮点舍入量级。课程保留原实验记录，不以另一种剖分的结果替换。

## 范围与状态

状态：**In Progress**。课程正文、实验及独立收束求解器已具备可复现材料。本轮以 FEM-101 为范式完善教学组织和数学论证，已完成本地运行复验，独立试学及组内审阅仍待开展。

主线实验覆盖二维、双分量、共享常标量扩散、常速度和常反应矩阵、连续 P1 元以及全 Dirichlet 边界。理论涉及一般分量数和空间维数，通用收束求解器另有 1—3 维盒区域、P1/P2 双分量及三分量多项式检查的历史记录；这些结果不代表任意维数、次数和分量耦合都已验证。

原实验的四档加密为 n=8、16、32、64，最细网格向量 $L^2$ 和 $H^1$ 半范数观测阶分别为 1.99866、0.99934，边界误差及内部残差见[原始 CSV](labs/results/收敛结果.csv)及[结构核对](labs/results/结构核对.json)。表中保留原实验数据，本地复验结果见上述运行说明。

## 符号规范依据

数学记号遵循 [Meshflow 数学符号与领域记号约定](https://github.com/suanhaitech/meshflow_group/blob/main/standards/meshflow_mathematical_notation_standard.md)，向量、矩阵和张量采用 `\boldsymbol{}`，分量使用普通数学斜体；数学空间的记号不因其元素为向量而加粗。与 SuanhaiOS 上位标准的 `\bm{}` 差异仍待团队协调。

## 综合实践

[FEALPy 耦合系统求解流程](notes/04-FEALPy耦合系统求解流程.md)可在阅读第二篇之后对照运行。

[通用模型与求解器](tests/收束求解器/README.md)提供维数、次数与模型数据的独立练习，依赖 SymPy。对应[验证说明](tests/README.md)记录运行方法、判据和原有结果。

下一阶段可衔接 FEM-103 的时间依赖问题与 CFD-201 的速度–压力耦合；混合约束、非线性耦合、交叉扩散和强对流稳定化不在本课主线实现范围内。
