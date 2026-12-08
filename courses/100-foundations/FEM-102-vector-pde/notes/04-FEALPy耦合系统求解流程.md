# FEALPy 耦合系统求解流程

[课程入口](../README.md) · [模型与弱问题](01-耦合模型与向量弱问题.md) · [乘积空间与块装配](02-乘积空间与块装配.md) · [误差理论与验证](03-求解实现与误差验证.md)

前三篇已经确定连续模型、离散空间、块矩阵与误差判据。本篇前六步按程序实际运行的顺序把它们连起来，第七步是求解后的数据替换练习。与 FEM-101 相比，新增的并不是另一套有限元积分原理，而是分量轴、矩阵块间的耦合及相应的整体边界处理。以下基于[双分量耦合实验.py](../labs/双分量耦合实验.py)的 $a=1$、常速度与非对称反应矩阵算例。

## 第一步：准备模型数据

在单位正方形上取

$$
a=1,\qquad\boldsymbol{\beta}=(1,2)^T,\qquad
\boldsymbol{C}=\begin{pmatrix}2&-1\\-1/2&2\end{pmatrix}.
$$

式（4）的制造解为 $\boldsymbol{u}_\star=(1+\sigma,2+2\sigma)^T$，其中 $\sigma=\sin(\pi x)\sin(\pi y)$；边界数据为 $\boldsymbol{g}=(1,2)^T$。由式（2）逐分量得到式（5）的源项。

`points` 若形状为 (..., d)，给定数据的返回形状如下；这里 $r_0,s_0$ 是从零开始的代码分量索引。

| 数学对象 | 函数或变量 | 返回形状 |
|---|---|---|
| $\boldsymbol{u}_\star$ | `exact` | (..., m) |
| $\nabla\boldsymbol{u}_\star$ | `gradient` | (..., m, d) |
| $\boldsymbol{\beta}$ | `velocity` | (..., d) |
| $\boldsymbol{C}$ | `coef` | 常矩阵 (m, m) |
| $f_r$ | `component_source(r0, coef)` | (...) |
| $\boldsymbol{g}$ | 当前算例由 `exact` 在边界处提供 | (..., m) |

`coef[r0,s0]` 对应数学分量 $C_{rs}$，其中 $r=r_0+1$、$s=s_0+1$。`component_source(r0, coef)` 用完整反应矩阵的一行乘各分量真解，并与扩散、对流项相加，因此改变反应矩阵后能够重新制造匹配的源项。`@cartesian` 仅声明输入是物理坐标，不会自动计算导数。

## 第二步：建立网格与函数空间

`TriangleMesh.from_box` 生成单位正方形上的相容三角剖分；`LagrangeFESpace(mesh, p=1)` 定义标量连续分片一次空间 $S_h$。`TensorFunctionSpace(scalar, shape=(2, -1))` 将它组合成双分量空间 $(S_h)^2$。空间次数决定逼近能力，求积参数决定积分精度，二者不能互相替代。

每个标量空间有 $N$ 个全局自由度，总未知系数为 $2N$。`TensorFunctionSpace(scalar, shape=(2, -1))` 的分量优先布局对应式（10），块行列和源项向量都采用这一顺序。若 `n=8`，标量空间共有 $9^2=81$ 个自由度，向量空间有 162 个，而不是 162 个几何顶点。

## 第三步：将弱形式的各项交给积分器

| 式（11）中的项 | 对应积分器 | 装配位置 |
|---|---|---|
| $\int_K a\nabla\varphi_j\cdot\nabla\varphi_i\,\mathrm{d}\boldsymbol{x}$ | `ScalarDiffusionIntegrator` | $r=s$ |
| $\int_K(\boldsymbol{\beta}\cdot\nabla\varphi_j)\varphi_i\,\mathrm{d}\boldsymbol{x}$ | `ScalarConvectionIntegrator` | $r=s$ |
| $\int_K C_{rs}\varphi_j\varphi_i\,\mathrm{d}\boldsymbol{x}$ | `ScalarMassIntegrator` | 所有分量块 |
| $\int_K f_r\varphi_i\,\mathrm{d}\boldsymbol{x}$ | `ScalarSourceIntegrator` | 第 $r$ 个载荷块 |

`BilinearForm` 负责每个标量块，`LinearForm` 负责第 $r$ 条方程的载荷，`BlockForm` 按块空间大小将局部装配结果组合为全局矩阵 $\boldsymbol{A}$。载荷向量使用 `np.concatenate(rhs)` 按分量拼接。组装后 $\boldsymbol{A}$ 的大小为 $mN\times mN$，$\boldsymbol{F}$ 的长度为 $mN$。

用质量积分器表达反应，并不意味着方程中存在时间导数。对本例常系数 P1 双线性项，程序采用 `q=5`；源项含三角函数，采用 `q=7` 近似积分。位置相关的反应矩阵需要将相应分量的回调交给积分器，而不是先取一个常数矩阵。

## 第四步：先处理整体边界，再求系数

数学上，式（14）要求

$$
\boldsymbol{A}_{II}\boldsymbol{U}_I=\boldsymbol{F}_I-\boldsymbol{A}_{ID}\boldsymbol{g}_D.
$$

这里 $I,D$ 是整个向量空间的内部与边界自由度集合。程序把标量空间的边界掩码重复两次，再调用 `DirichletBC(space, gd=exact, threshold=bd).apply(A, F)`；它保留完整布局，修正内部右端并施加边界约束。第二分量的边界也可能通过非对角块影响第一条内部方程，因而不能只对两个对角块分别消元。

保留施加边界之前的 A,F，便于之后检查原系统的内部行。掩码决定哪些条目受约束，边界函数决定这些条目的数值。

## 第五步：联立求系数并恢复有限元函数

`spsolve(Ab, Fb, solver="scipy")` 计算整个联立系统的系数，写入 `uh[:]` 后，由乘积空间的基函数重建各分量：

$$
u_{r,h}=\sum_{j=0}^{N-1}U_{r,j}\varphi_j,\qquad r=1,\ldots,m.
$$

`uh[:].reshape(2, -1)` 只改变系数的查看方式，不会计算单元内的函数值。`uh.value(bc)` 与 `uh.grad_value(bc)` 根据基函数在求积点恢复向量场和梯度。

本例由于对流以及非对称反应矩阵而得到一般非对称代数系统，采用稀疏直接法。CG 要求对称正定，不能因扩散块正定而直接选用；大型非对称系统可另行考虑 GMRES 与块预条件，本课未测试其性能。

## 第六步：计算函数误差并检验边界与方程

先用式（18）计算连续真解与有限元函数的积分误差，再计算第三篇定义的边界误差和内部归一化残差，检验代数系统及约束。实验中还用 Kronecker 构造、共同置换与解耦退化核对块结构；它们回答不同问题，不可互相替代。

误差积分独立使用 `q=7` 的求积规则。重心坐标 `bc` 用于空间求值，物理坐标 `pts` 用于模型数据。若 $N_K$ 是单元数、$N_Q$ 是求积点数，函数误差数组形状为 $(N_K,N_Q,m)$，梯度误差为 $(N_K,N_Q,m,d)$。二维双分量问题中 $m=d=2$，即使交换两个轴后形状不变，物理含义也可能改变。

令 $w_q$ 为归一化求积权重，则

$$
E_{0,r}^2\approx\sum_{k=1}^{N_K}|K_k|\sum_{q=1}^{N_Q}w_q
|u_r(\boldsymbol{x}_{kq})-u_{r,h}(\boldsymbol{x}_{kq})|^2,
$$

$$
E_{1,r}^2\approx\sum_{k=1}^{N_K}|K_k|\sum_{q=1}^{N_Q}w_q
\sum_{\alpha=1}^d|\partial_\alpha u_r(\boldsymbol{x}_{kq})-\partial_\alpha u_{r,h}(\boldsymbol{x}_{kq})|^2.
$$

权重和为 1 时乘物理单元面积，不重复乘参考三角形面积。对单元、求积点及空间方向求和，保留分量轴，得到各分量误差；整体误差再对分量平方和开方。

## 一份可以直接运行的实现

下面代码从已有实验提取求解主线，使用同一模型、同一编号及求积配置；将其保存为独立 Python 文件后可运行，不依赖前文的未定义变量。它不重复实验脚本里的绘图、加密循环及额外结构检查。

```python
"""双分量稳态输运：反应块、分量排列、边界与积分误差。"""
import numpy as np
from fealpy.backend import backend_manager as bm
from fealpy.decorator import cartesian
from fealpy.mesh import TriangleMesh
from fealpy.functionspace import LagrangeFESpace, TensorFunctionSpace
from fealpy.fem import (
    BilinearForm, LinearForm, BlockForm, DirichletBC,
    ScalarDiffusionIntegrator, ScalarConvectionIntegrator,
    ScalarMassIntegrator, ScalarSourceIntegrator,
)
from fealpy.solver import spsolve
C = np.array([[2.0, -1.0], [-0.5, 2.0]])

@cartesian
def exact(p):
    s = np.sin(np.pi * p[..., 0]) * np.sin(np.pi * p[..., 1])
    return np.stack((1 + s, 2 + 2 * s), axis=-1)

@cartesian
def gradient(p):
    x, y = (p[..., 0], p[..., 1])
    g = np.stack((np.pi * np.cos(np.pi * x) * np.sin(np.pi * y),
                  np.pi * np.sin(np.pi * x) * np.cos(np.pi * y)), axis=-1)
    return np.stack((g, 2 * g), axis=-2)

@cartesian
def velocity(p):
    return np.broadcast_to(np.array([1.0, 2.0]), p.shape)

def component_source(r, coef):

    @cartesian
    def source(p):
        u = exact(p)
        g = gradient(p)
        transport = g[..., r, 0] + 2 * g[..., r, 1]
        return (2 * np.pi ** 2 * (u[..., r] - (1 if r == 0 else 2))
                + transport + np.einsum('s,...s->...', coef[r], u))
    return source

def solve(n, coef=C):
    bm.set_backend('numpy')
    mesh = TriangleMesh.from_box([0, 1, 0, 1], nx=n, ny=n)
    scalar = LagrangeFESpace(mesh, p=1)
    space = TensorFunctionSpace(scalar, shape=(2, -1))
    forms = []
    rhs = []
    for r in range(2):
        row = []
        for s in range(2):
            f = BilinearForm(scalar)
            f.add_integrator(ScalarMassIntegrator(coef=float(coef[r, s]), q=5))
            if r == s:
                f.add_integrator(ScalarDiffusionIntegrator(coef=1.0, q=5))
                f.add_integrator(ScalarConvectionIntegrator(coef=velocity, q=5))
            row.append(f)
        forms.append(row)
        load = LinearForm(scalar)
        load.add_integrator(ScalarSourceIntegrator(source=component_source(r, coef), q=7))
        rhs.append(load.assembly())
    A = BlockForm(forms).assembly()
    F = np.concatenate(rhs)
    bd = np.tile(scalar.is_boundary_dof(), 2)
    Ab, Fb = DirichletBC(space, gd=exact, threshold=bd).apply(A, F)
    uh = space.function()
    uh[:] = spsolve(Ab, Fb, solver='scipy')
    bc, w = mesh.quadrature_formula(7).get_quadrature_points_and_weights()
    pts = mesh.bc_to_point(bc)
    measure = mesh.entity_measure('cell')
    e = uh.value(bc) - exact(pts)
    g = uh.grad_value(bc) - gradient(pts)
    l2 = np.sqrt(np.einsum('cqr,q,c->r', e ** 2, w, measure))
    h1 = np.sqrt(np.einsum('cqrd,q,c->r', g ** 2, w, measure))
    data = exact(scalar.interpolation_points()).T.reshape(-1)
    row = dict(
        n=n, dofs=2 * scalar.number_of_global_dofs(),
        L2_1=float(l2[0]), L2_2=float(l2[1]),
        H1_1=float(h1[0]), H1_2=float(h1[1]),
        L2=float(np.linalg.norm(l2)), H1=float(np.linalg.norm(h1)),
        boundary=float(np.max(np.abs(uh[:][bd] - data[bd]))),
        residual=float(np.linalg.norm((A @ uh[:] - F)[~bd])
                       / max(1.0, np.linalg.norm(F[~bd]))),
    )
    return (row, A, scalar, uh)

if __name__ == "__main__":
    metrics, A, scalar, uh = solve(8)
    print(metrics)
```

从课程目录运行 `python labs/双分量耦合实验.py` 可执行完整实验，计算四档加密结果及结构检查。原始记录见[验证说明](../tests/README.md)，2026-12-08 在[课程入口](../README.md)所列源码环境中复验，独立示例的最小网格矩阵、系数及诊断指标与主线一致。

## 第七步（求解后练习）：换成实际问题的数据

实际求解只要求区域、系数、源项和边界数据。没有解析解时，应将制造源项改成给定的源项回调，以独立边界函数代替 `exact` 在边界上的用途，并取消依赖真解和精确梯度的误差评估，仍保留内部残差与边界核对。函数误差可通过可信参考解或网格加密比较评估。

改变反应矩阵时，若仍要验证同一制造解，须按式（2）重算每个分量的源项；若研究改变反应对实际物理场的影响，则固定原源项和边界，此时旧制造解不再是新模型的一般真解。

原 CDR 项目将数据与求解器分别组织为 `CDRModel`、`SymbolicCDR` 和 `CDRSolver`。模型在每批点提供扩散、速度、反应矩阵、源项及边界；求解器负责空间、积分和联立求解。SymbolicCDR 使用 SymPy 制造源项及精确梯度，自动求导在模型层进行。原项目的 `assemble(t)` 返回空间矩阵、容量矩阵和载荷；稳态课程只需要 $\boldsymbol{A},\boldsymbol{F}$，不应将含时接口直接套用到本实验。

[通用模型与求解器](../tests/收束求解器/README.md)提供进一步的维数、空间次数与模型数据练习。其验证入口为[验证耦合系统.py](../tests/验证耦合系统.py)；相应适用范围以实际验证为准。这与本篇主线共享装配思想，但不是 FEALPy 原生的一体化 CDR 求解接口。

读者可以尝试：先不修改求解结构，换一组非对称反应矩阵并重新制造源项；再解释删除非对角项后系统为何退化为两个独立的标量方程。对改变模型与改变验证数据两种操作，应分别记录，不能混淆。
