# 稳态多分量反应–对流–扩散方程求解器

各分量共用标量扩散系数和给定速度，通过反应矩阵线性耦合。全边界给定 Dirichlet 数据。

建议按以下顺序阅读源码。

[模型.py](模型.py) → [求解器.py](求解器.py) → [验证入口](../验证耦合系统.py)。

## 原项目与本课程的关系

源码依据 [原CDR模型和块求解器](https://github.com/menghuainanfang/research-workspace/tree/main/学习练手项目/cdr-solver/01_程序/cdr)，保留CDRModel、SymbolicCDR、box_mesh、CDRSolver、TensorFunctionSpace、BlockForm与求解回调的组织。采用稳态标准Galerkin，数据只含空间坐标；原项目含时、SUPG与导出材料保持源位置。

## 运行及使用

在课程根目录运行 `python tests/验证耦合系统.py`。若要单独求解下面的算例，请将代码保存到 `tests` 目录下的 Python 文件中。

```python
from fealpy.backend import backend_manager as bm
from 收束求解器 import SymbolicCDR, CDRSolver, box_mesh
bm.set_backend("numpy")
model = SymbolicCDR(2, components=2, source=[1, 0], boundary=[0, 0],
                    reaction=[[2, -1], [-1, 2]])
solver = CDRSolver(model, box_mesh(model, 16), p=1)
uh = solver.solve_steady()
print(uh[:].reshape(2, -1))
print(solver.diagnostics)
```

需要真解验证时使用 `exact=["sin(pi*x)*sin(pi*y)", "2*sin(pi*x)*sin(pi*y)"]`，程序生成匹配的源项和边界，随后可调用 `solver.errors()`。无真解输入不能调用这一误差入口。

`assemble()`返回未施加边界的A、F；`solve_steady()`保存原系统和修改后系统，并记录内部残差与边界误差。`component_field`提取给标量积分器使用的分量。导入包不切换后端，运行入口显式设置NumPy。

## 修改模型与离散参数

先解释一个非对角积分项如何进入 `forms[r][s]`，再依次改变空间维数、分量数及次数。用不同的非零边界、非对称反应矩阵重新制造源项，记录每个分量的误差。最后将反应矩阵改为对角，说明为什么退化为分别求解标量问题。

继承CDRModel编写显式数组模型时，需提供diffusion_coef、convection_coef、reaction_coef、source、dirichlet；误差比较再提供solution、gradient。通用模型的物理点数组最后一轴为空间坐标，设 `S = points.shape[:-1]`、$d$ 为空间维数、$m$ 为分量数。显式模型传给标量积分器的系数和源项回调采用 Cartesian 坐标约定。

| 回调 | 返回形状 | 含义 |
|---|---|---|
| `diffusion_coef` | `S` | 共享标量扩散 |
| `convection_coef` | `S + (d,)` | 共享速度 |
| `reaction_coef` | `S + (m,m)` | 反应矩阵，行对应方程、列对应试探分量 |
| `source`、`dirichlet`、`solution` | `S + (m,)` | 源项、边界数据、真解 |
| `gradient` | `S + (m,d)` | 真解的逐分量空间梯度 |
| `is_dirichlet_boundary` | `S` | 默认盒区域全边界布尔掩码 |

即使 $m=1$，仍保留长度为 1 的分量轴。与[第四篇](../../notes/04-FEALPy耦合系统求解流程.md)的常系数算例不同，通用模型的反应系数与源项回调返回全部分量，由 `component_field` 提取指定分量。

默认装配求积参数为 `q=p+4`，误差积分采用 `q+2`；$p$ 为有限元次数，`q` 为求积规则参数。修改空间次数或系数时需核对求积精度。

## 一维、二维和三维算例的收敛阶

FEALPy元数据3.4.0、NumPy 2.5.3、NumPy/CPU。下表列最后两档加密的向量整体误差阶；各分量误差及全部18组记录保存在[原验证结果](../验证结果.json)。2026-12-08 源码环境复验与原记录一致，具体环境见[课程入口](../../README.md)。

| dim | p | 最细n | 自由度 | L2误差 | L2阶 | H1半范数阶 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 16 | 34 | 4.757162e-03 | 2.001 | 0.998 |
| 1 | 2 | 16 | 66 | 6.879011e-05 | 2.998 | 1.998 |
| 2 | 1 | 16 | 578 | 1.114007e-02 | 1.979 | 0.989 |
| 2 | 2 | 16 | 2178 | 1.535619e-04 | 2.991 | 1.988 |
| 3 | 1 | 8 | 1458 | 6.167121e-02 | 1.787 | 0.894 |
| 3 | 2 | 8 | 9826 | 1.625723e-03 | 3.045 | 1.910 |

## 适用范围

自动网格支持1—3维盒区域的线段、三角形、四面体，已验证P1/P2与双分量空间收敛，并增加三分量多项式检查。更多分量可按同一接口组织，但不同模型需另行验证。共享正标量扩散、给定速度、线性反应、全Dirichlet；非线性、混合边界、交叉扩散及其他后端不在本次实测范围。粗三维网格不一定进入渐近收敛区，完整数据保留各档实际阶。
