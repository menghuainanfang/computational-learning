# Wachspress坐标的构造

[课程目录](../README.md) · [上一篇](../notes/04-逆映射与物理形函数.md) · [下一篇](../notes/06-两种坐标的比较与顶点运动.md) · [FEALPy 实验](../labs/README.md)

## 九、能否直接利用几何信息构造广义重心坐标？

回顾此前的整个计算过程。

为了获得一个一般凸四边形内部点的广义重心坐标，我们依次进行了以下工作。

1. 选取单位正方形作为参考单元。

2. 在参考单元上构造双线性形函数。

3. 利用形函数构造等参映射。

4. 证明映射的非退化性与整体可逆性。

5. 通过解析方法或 Newton 迭代求解逆映射。

6. 将参考坐标代入双线性形函数。

这一套方法已经足够解决许多四边形有限元问题。

但是，如果我们的目标仅仅是计算一个点相对于四边形四个顶点的权重，那么是否存在更加直接的构造方法？

我们不妨重新回到最熟悉的三角形。

### 9.1 重新审视三角形的面积坐标

设三角形 $K$ 的三个顶点按照逆时针方向排列为

$$
\boldsymbol{v}_1,\quad \boldsymbol{v}_2,\quad \boldsymbol{v}_3.
$$

任取一点

$$
\boldsymbol{x}\in\operatorname{int}K.
$$

将该点分别与三个顶点连接，原三角形便被划分为三个子三角形。

记

$$
A_1(\boldsymbol{x}) =|\triangle\boldsymbol{v}_1\boldsymbol{v}_2\boldsymbol{x}|,
$$

$$
A_2(\boldsymbol{x}) =|\triangle\boldsymbol{v}_2\boldsymbol{v}_3\boldsymbol{x}|,
$$

$$
A_3(\boldsymbol{x}) =|\triangle\boldsymbol{v}_3\boldsymbol{v}_1\boldsymbol{x}|.
$$

则

$$
A_1+A_2+A_3=|K|.
$$

根据三角形面积坐标公式，

$$
\boxed{ \begin{aligned} \lambda_1(\boldsymbol{x})&=\frac{A_2}{|K|},\\ \lambda_2(\boldsymbol{x})&=\frac{A_3}{|K|},\\ \lambda_3(\boldsymbol{x})&=\frac{A_1}{|K|}. \end{aligned} }
$$

现在，我们暂时不关注分母，而单独观察分子。

对于第一个顶点 $\boldsymbol{v}_1$，与其对应的坐标函数恰好正比于它所对的边与内部点构成的三角形面积。

$$
\lambda_1\propto A_2.
$$

由于

$$
A_2=\frac{A_1A_2A_3}{A_1A_3},
$$

同理有

$$
A_3=\frac{A_1A_2A_3}{A_1A_2},
$$

$$
A_1=\frac{A_1A_2A_3}{A_2A_3}.
$$

将三个面积同时除以公共因子 $A_1A_2A_3$，并不会改变它们之间的比例关系。

因此

$$
\lambda_1:\lambda_2:\lambda_3 = \frac1{A_3A_1}: \frac1{A_1A_2}: \frac1{A_2A_3}.
$$

现在定义一组尚未归一化的权重。

$$
\begin{cases} \displaystyle w_1=\frac1{A_3A_1},\\[8pt] \displaystyle w_2=\frac1{A_1A_2},\\[8pt] \displaystyle w_3=\frac1{A_2A_3}. \end{cases}
$$

再通过归一化得到

$$
\boxed{ \lambda_i(\boldsymbol{x}) = \frac{w_i(\boldsymbol{x})} {\displaystyle\sum_{j=1}^3w_j(\boldsymbol{x})}. }
$$

我们居然为经典的三角形重心坐标找到了一种新的表达形式。

为什么要进行这样一个看似多余的变形？

因为原来的面积坐标公式依赖一个非常特殊的几何事实。

**在三角形中，每一个顶点都恰好对应一条唯一的对边。**

但在四边形乃至一般多边形中，一个顶点并不存在唯一的对边。

然而，无论是三角形、四边形还是一般凸多边形，每一个顶点都恰好与两条边相邻。

而我们刚刚得到的新表达式，恰好只使用了与顶点相邻的两条边所对应的面积。

采用循环下标，可以统一写成

$$
\boxed{ w_i(\boldsymbol{x}) = \frac1{A_{i-1}(\boldsymbol{x})A_i(\boldsymbol{x})}. }
$$

这就为我们提供了一种非常自然的推广思路。

---

### 9.2 尝试将面积权重推广到四边形

对于一个严格凸四边形，定义

$$
A_i(\boldsymbol{x}) = \frac12 \det( \boldsymbol{v}_{i+1}-\boldsymbol{v}_i, \boldsymbol{x}-\boldsymbol{v}_i),
$$

其中顶点按照逆时针方向排列，并采用循环下标。

当 $\boldsymbol{x}$ 位于四边形内部时，有

$$
A_i(\boldsymbol{x})>0.
$$

仿照三角形的构造，我们可以尝试定义

$$
\boxed{ w_i(\boldsymbol{x}) = \frac1{A_{i-1}(\boldsymbol{x})A_i(\boldsymbol{x})}. }
$$

再进行归一化。

$$
\boxed{ \lambda_i(\boldsymbol{x}) = \frac{w_i(\boldsymbol{x})} {\displaystyle\sum_{j=1}^4w_j(\boldsymbol{x})}. }
$$

根据这一构造，非负性显然成立。

$$
\lambda_i(\boldsymbol{x})>0.
$$

单位分解性也自动成立。

$$
\sum_{i=1}^4\lambda_i(\boldsymbol{x}) = \frac{\sum_{i=1}^4w_i(\boldsymbol{x})} {\sum_{j=1}^4w_j(\boldsymbol{x})} =1.
$$

现在只剩下最关键的一个问题。

**这样构造出来的坐标函数，是否满足线性再现性？**

即是否一定有

$$
\sum_{i=1}^4 \lambda_i(\boldsymbol{x})\boldsymbol{v}_i =\boldsymbol{x}?
$$

我们不妨直接使用刚才完成 Newton 迭代的算例进行检验。

取

$$
\boldsymbol{v}_1=(0,0)^T,\qquad \boldsymbol{v}_2=(2,0)^T,
$$

$$
\boldsymbol{v}_3=(3,1)^T,\qquad \boldsymbol{v}_4=(0,1)^T,
$$

以及内部点

$$
\boldsymbol{x}= \left(1,\frac14\right)^T.
$$

计算四个子三角形的面积。

$$
\begin{aligned} A_1 &=\frac12 \begin{vmatrix} 2&1\\ 0&1/4 \end{vmatrix} =\frac14,\\[6pt] A_2 &=\frac12 \begin{vmatrix} 1&-1\\ 1&1/4 \end{vmatrix} =\frac58,\\[6pt] A_3 &=\frac12 \begin{vmatrix} -3&-2\\ 0&-3/4 \end{vmatrix} =\frac98,\\[6pt] A_4 &=\frac12 \begin{vmatrix} 0&1\\ -1&-3/4 \end{vmatrix} =\frac12. \end{aligned}
$$

于是

$$
\begin{aligned} w_1&=\frac1{A_4A_1}=8,\\ w_2&=\frac1{A_1A_2}=\frac{32}{5},\\ w_3&=\frac1{A_2A_3}=\frac{64}{45},\\ w_4&=\frac1{A_3A_4}=\frac{16}{9}. \end{aligned}
$$

归一化之后得到

$$
\boxed{ \boldsymbol{\lambda} = \frac1{99} \begin{pmatrix} 45\\36\\8\\10 \end{pmatrix}. }
$$

现在利用这组权重重新构造原来的物理点。

$$
\begin{aligned} \sum_{i=1}^4\lambda_i\boldsymbol{v}_i &=\frac1{99} \left[ 45\begin{pmatrix}0\\0\end{pmatrix} +36\begin{pmatrix}2\\0\end{pmatrix} \right.\\ &\qquad\left. +8\begin{pmatrix}3\\1\end{pmatrix} +10\begin{pmatrix}0\\1\end{pmatrix} \right]\\ &=\frac1{99} \begin{pmatrix} 96\\18 \end{pmatrix}\\ &= \begin{pmatrix} 32/33\\ 2/11 \end{pmatrix}. \end{aligned}
$$

然而

$$
\boxed{ \begin{pmatrix} 32/33\\ 2/11 \end{pmatrix} \ne \begin{pmatrix} 1\\ 1/4 \end{pmatrix}. }
$$

我们的第一次推广尝试失败了。

尽管这组权重具有非负性与单位分解性，却无法精确再现原来的几何位置。

那么，问题究竟出在哪里？

重新观察刚才的权重公式。

$$
w_i(\boldsymbol{x}) = \frac1{A_{i-1}(\boldsymbol{x})A_i(\boldsymbol{x})}.
$$

在这个公式中，我们已经引入了内部点与顶点相邻两条边之间的几何关系，却没有充分考虑不同顶点处局部几何结构的差异。

我们可以尝试在分子中增加一个仅与多边形顶点有关的几何修正因子 $C_i$。

$$
\boxed{ w_i(\boldsymbol{x}) = \frac{C_i} {A_{i-1}(\boldsymbol{x})A_i(\boldsymbol{x})}. }
$$

那么，这个修正因子应该如何选取，才能保证线性再现性？

这里有一个值得注意的巧合。

我们在研究双线性映射的 Jacobian 行列式时，曾经得到过一个同样只依赖于顶点及其两条相邻边的几何量。

$$
\det(\boldsymbol{e}_{i-1},\boldsymbol{e}_i).
$$

如果令

$$
\boxed{ C_i= \frac12\det(\boldsymbol{e}_{i-1},\boldsymbol{e}_i) = |\triangle\boldsymbol{v}_{i-1} \boldsymbol{v}_i\boldsymbol{v}_{i+1}|, }
$$

又会发生什么？

这恰好就是我们接下来要研究的 **Wachspress 坐标的核心构造**。

不过，我们还需要回答两个问题。

1. 为什么这个面积修正因子能够恢复线性再现性？

2. 能否不依靠猜测，直接从线性再现性的要求出发，推导出这个修正因子？

这两个问题也是理解 Wachspress 坐标数学原理的关键。

### 9.3 从线性再现性出发推导 Wachspress 权重

在上一次构造中，我们尝试定义

$$
w_i(\boldsymbol{x}) = \frac{1}{A_{i-1}(\boldsymbol{x})A_i(\boldsymbol{x})}.
$$

但是通过具体算例发现，这样构造出来的坐标函数无法保证线性再现性。

因此，我们考虑引入一个仅与多边形自身几何结构有关的修正因子 $C_i$。

$$
\boxed{ w_i(\boldsymbol{x}) = \frac{C_i}{A_{i-1}(\boldsymbol{x})A_i(\boldsymbol{x})}. }
$$

现在的问题是，如何确定 $C_i$？

我们暂时不对它的具体表达式作任何假设，直接从广义重心坐标必须满足的条件出发。

根据线性再现性的要求，

$$
\sum_{i=1}^4 \lambda_i(\boldsymbol{x})\boldsymbol{v}_i =\boldsymbol{x}.
$$

而根据归一化公式，

$$
\lambda_i(\boldsymbol{x}) = \frac{w_i(\boldsymbol{x})} {\displaystyle\sum_{j=1}^4w_j(\boldsymbol{x})}.
$$

代入得到

$$
\sum_{i=1}^4 \frac{w_i(\boldsymbol{x})} {\displaystyle\sum_{j=1}^4w_j(\boldsymbol{x})} \boldsymbol{v}_i =\boldsymbol{x}.
$$

假设各权重严格为正，将等式两边同时乘以权重之和，得到

$$
\sum_{i=1}^4w_i(\boldsymbol{x})\boldsymbol{v}_i = \boldsymbol{x}\sum_{i=1}^4w_i(\boldsymbol{x}).
$$

移项整理，

$$
\boxed{ \sum_{i=1}^4w_i(\boldsymbol{x}) (\boldsymbol{v}_i-\boldsymbol{x}) =\boldsymbol{0}. }
$$

将待定权重的表达式代入。

$$
\boxed{ \sum_{i=1}^4 \frac{C_i(\boldsymbol{v}_i-\boldsymbol{x})} {A_{i-1}(\boldsymbol{x})A_i(\boldsymbol{x})} =\boldsymbol{0}. }
$$

这个等式就是我们接下来需要解决的核心问题。

为了简化记号，令

$$
\boldsymbol{r}_i=\boldsymbol{v}_i-\boldsymbol{x}.
$$

于是

$$
\boxed{ \sum_{i=1}^4 \frac{C_i\boldsymbol{r}_i}{A_{i-1}A_i} =\boldsymbol{0}. }
$$

这里的 $\boldsymbol{r}_i$ 表示从内部点 $\boldsymbol{x}$ 指向第 $i$ 个顶点的向量。

从几何直觉上看，我们需要为四个不同方向的向量分配适当的正权重，使得它们的加权和恰好为零。

这也与重心坐标最初的力学解释相一致。

---

### 9.4 如何使一个向量求和恒等于零？

面对刚才得到的等式，

$$
\sum_{i=1}^4 \frac{C_i\boldsymbol{r}_i}{A_{i-1}A_i} =\boldsymbol{0},
$$

直接求解四个未知的几何量 $C_i$ 并不容易。

我们可以换一个角度思考。

在我们此前的数学学习过程中，有没有遇到过某一类求和形式，无论其中的具体数值如何选取，其结果都必然为零？

例如

$$
(a_1-a_2)+(a_2-a_3) +(a_3-a_4)+(a_4-a_1)=0.
$$

更加一般地，在采用循环下标的情况下，

$$
\boxed{ \sum_{i=1}^n (a_{i-1}-a_i)=0. }
$$

这就是我们熟悉的**裂项相消法（Telescoping Sum）**。

这一方法对于向量同样成立。

$$
\boxed{ \sum_{i=1}^n (\boldsymbol{q}_{i-1}-\boldsymbol{q}_i) =\boldsymbol{0}. }
$$

受到这一思想的启发，我们希望将每一个求和项写成两个相邻向量之差。

即尝试构造

$$
\frac{C_i\boldsymbol{r}_i}{A_{i-1}A_i} = \boldsymbol{q}_{i-1}-\boldsymbol{q}_i.
$$

观察左端的分母。

$$
A_{i-1}A_i.
$$

它恰好由两项相邻的面积相乘得到。

如果将右端写成两个分式之差，

$$
\frac{\boldsymbol{p}_{i-1}}{A_{i-1}} - \frac{\boldsymbol{p}_i}{A_i},
$$

通分后便有

$$
\frac{ A_i\boldsymbol{p}_{i-1} -A_{i-1}\boldsymbol{p}_i }{ A_{i-1}A_i }.
$$

分母已经完全符合我们的要求。

现在只需要寻找一组向量 $\boldsymbol{p}_i$，使得

$$
\boxed{ A_i\boldsymbol{p}_{i-1} -A_{i-1}\boldsymbol{p}_i =C_i\boldsymbol{r}_i. }
$$

那么，这里的向量应该如何选取？

回顾面积 $A_i$ 的定义，

$$
A_i = \frac12\det( \boldsymbol{v}_{i+1}-\boldsymbol{v}_i, \boldsymbol{x}-\boldsymbol{v}_i).
$$

每一个面积都与多边形的一条边直接相关。

因此，最自然的尝试就是选取多边形的有向边向量

$$
\boldsymbol{e}_i =\boldsymbol{v}_{i+1}-\boldsymbol{v}_i.
$$

于是我们希望建立如下恒等式。

$$
\boxed{ A_i\boldsymbol{e}_{i-1} -A_{i-1}\boldsymbol{e}_i =C_i\boldsymbol{r}_i. }
$$

如果这一恒等式成立，那么线性再现性便可以通过裂项相消直接得到。

接下来，我们利用二维空间中的线性代数知识研究这一等式。

---

### 9.5 利用相邻边构造局部基

考虑四边形的第 $i$ 个顶点，其相邻的两条有向边分别为

$$
\boldsymbol{e}_{i-1} =\boldsymbol{v}_i-\boldsymbol{v}_{i-1},
$$

$$
\boldsymbol{e}_i =\boldsymbol{v}_{i+1}-\boldsymbol{v}_i.
$$

由于四边形严格凸，因此相邻两条边不共线。

于是

$$
\det(\boldsymbol{e}_{i-1},\boldsymbol{e}_i)\ne0.
$$

因此，两个向量

$$
\boldsymbol{e}_{i-1},\quad\boldsymbol{e}_i
$$

构成二维线性空间的一组基。

对于任意向量

$$
\boldsymbol{r}_i=\boldsymbol{v}_i-\boldsymbol{x},
$$

必然存在唯一的两个实数 $\alpha_i,\beta_i$，使得

$$
\boldsymbol{r}_i = \alpha_i\boldsymbol{e}_{i-1} +\beta_i\boldsymbol{e}_i.
$$

利用 Cramer 法则，可以得到

$$
\alpha_i= \frac{ \det(\boldsymbol{r}_i,\boldsymbol{e}_i) }{ \det(\boldsymbol{e}_{i-1},\boldsymbol{e}_i) },
$$

$$
\beta_i= \frac{ \det(\boldsymbol{e}_{i-1},\boldsymbol{r}_i) }{ \det(\boldsymbol{e}_{i-1},\boldsymbol{e}_i) }.
$$

下面分别考察这两个系数的分子。

#### 第一项

根据定义，

$$
A_i = \frac12\det( \boldsymbol{e}_i, \boldsymbol{x}-\boldsymbol{v}_i).
$$

由于

$$
\boldsymbol{x}-\boldsymbol{v}_i =-\boldsymbol{r}_i,
$$

因此

$$
\begin{aligned} 2A_i &=\det(\boldsymbol{e}_i,-\boldsymbol{r}_i)\\ &=-\det(\boldsymbol{e}_i,\boldsymbol{r}_i)\\ &=\det(\boldsymbol{r}_i,\boldsymbol{e}_i). \end{aligned}
$$

故

$$
\boxed{ \det(\boldsymbol{r}_i,\boldsymbol{e}_i)=2A_i. }
$$

#### 第二项

根据定义，

$$
2A_{i-1} = \det( \boldsymbol{e}_{i-1}, \boldsymbol{x}-\boldsymbol{v}_{i-1}).
$$

注意到

$$
\begin{aligned} \boldsymbol{x}-\boldsymbol{v}_{i-1} &=(\boldsymbol{x}-\boldsymbol{v}_i) +(\boldsymbol{v}_i-\boldsymbol{v}_{i-1})\\ &=-\boldsymbol{r}_i+\boldsymbol{e}_{i-1}. \end{aligned}
$$

因此

$$
\begin{aligned} 2A_{i-1} &=\det( \boldsymbol{e}_{i-1}, -\boldsymbol{r}_i+\boldsymbol{e}_{i-1})\\ &=-\det(\boldsymbol{e}_{i-1},\boldsymbol{r}_i) +\det(\boldsymbol{e}_{i-1},\boldsymbol{e}_{i-1})\\ &=-\det(\boldsymbol{e}_{i-1},\boldsymbol{r}_i). \end{aligned}
$$

故

$$
\boxed{ \det(\boldsymbol{e}_{i-1},\boldsymbol{r}_i) =-2A_{i-1}. }
$$

现在，将这两个结果代回 Cramer 法则。

$$
\alpha_i = \frac{2A_i}{ \det(\boldsymbol{e}_{i-1},\boldsymbol{e}_i) },
$$

$$
\beta_i = -\frac{2A_{i-1}}{ \det(\boldsymbol{e}_{i-1},\boldsymbol{e}_i) }.
$$

于是

$$
\boldsymbol{r}_i = \frac{ 2A_i\boldsymbol{e}_{i-1} -2A_{i-1}\boldsymbol{e}_i }{ \det(\boldsymbol{e}_{i-1},\boldsymbol{e}_i) }.
$$

将等式两边同时乘以

$$
\frac12\det(\boldsymbol{e}_{i-1},\boldsymbol{e}_i),
$$

得到

$$
\boxed{ \frac12 \det(\boldsymbol{e}_{i-1},\boldsymbol{e}_i) \boldsymbol{r}_i = A_i\boldsymbol{e}_{i-1} -A_{i-1}\boldsymbol{e}_i. }
$$

现在回顾我们刚才希望得到的恒等式。

$$
C_i\boldsymbol{r}_i = A_i\boldsymbol{e}_{i-1} -A_{i-1}\boldsymbol{e}_i.
$$

比较两式，立即得到

$$
\boxed{ C_i= \frac12\det(\boldsymbol{e}_{i-1},\boldsymbol{e}_i). }
$$

而根据行列式的几何意义，

$$
\boxed{ C_i= |\triangle \boldsymbol{v}_{i-1} \boldsymbol{v}_i \boldsymbol{v}_{i+1}|. }
$$

至此，我们终于找到了此前缺失的几何修正因子。

它恰好是由当前顶点及其两个相邻顶点构成的三角形面积。

---

### 9.6 Wachspress 坐标的定义

综合此前的讨论，我们可以正式给出 Wachspress 坐标的定义。

**定义 9.1（Wachspress Coordinates）**

设 $K$ 为一个严格凸多边形，其顶点按照逆时针顺序排列为

$$
\boldsymbol{v}_1,\boldsymbol{v}_2,\ldots,\boldsymbol{v}_n.
$$

采用循环下标，即

$$
\boldsymbol{v}_0=\boldsymbol{v}_n, \qquad \boldsymbol{v}_{n+1}=\boldsymbol{v}_1.
$$

定义有向边向量

$$
\boxed{ \boldsymbol{e}_i =\boldsymbol{v}_{i+1}-\boldsymbol{v}_i. }
$$

对于任意内部点 $\boldsymbol{x}\in\operatorname{int}K$，定义子三角形面积

$$
\boxed{ A_i(\boldsymbol{x}) = \frac12 \det( \boldsymbol{e}_i, \boldsymbol{x}-\boldsymbol{v}_i). }
$$

同时定义顶点对应的局部三角形面积

$$
\boxed{ C_i= \frac12 \det(\boldsymbol{e}_{i-1},\boldsymbol{e}_i). }
$$

定义未经归一化的 Wachspress 权重

$$
\boxed{ w_i(\boldsymbol{x}) = \frac{C_i}{ A_{i-1}(\boldsymbol{x})A_i(\boldsymbol{x}) }. }
$$

则相应的 Wachspress 坐标定义为

$$
\boxed{ \lambda_i(\boldsymbol{x}) = \frac{w_i(\boldsymbol{x})} {\displaystyle\sum_{j=1}^n w_j(\boldsymbol{x})}. }
$$

也就是说，

$$
\boxed{ \lambda_i(\boldsymbol{x}) = \frac{ \displaystyle\frac{C_i}{A_{i-1}A_i} }{ \displaystyle\sum_{j=1}^n \frac{C_j}{A_{j-1}A_j} }. }
$$

虽然我们此前一直以四边形作为研究对象，但可以发现，在刚才的推导过程中，并没有任何一步必须要求顶点数量恰好等于四。

因此，这一构造自然适用于一般严格凸多边形。

在后续研究中，我们仍然将研究对象限定为四边形。

---

### 9.7 Wachspress 坐标基本性质的证明

**定理 9.1**　对于任意严格凸多边形，Wachspress 坐标在其内部满足正性、单位分解性以及线性再现性。

**证明**

#### 一、正性

由于多边形严格凸，且顶点按照逆时针方向排列，因此

$$
C_i= \frac12\det(\boldsymbol{e}_{i-1},\boldsymbol{e}_i)>0.
$$

对于任意内部点 $\boldsymbol{x}$，有

$$
A_i(\boldsymbol{x})>0.
$$

因此

$$
w_i(\boldsymbol{x}) = \frac{C_i}{A_{i-1}A_i}>0.
$$

进而

$$
\boxed{ \lambda_i(\boldsymbol{x})>0. }
$$

#### 二、单位分解性

根据归一化的定义，

$$
\begin{aligned} \sum_{i=1}^n\lambda_i(\boldsymbol{x}) &= \sum_{i=1}^n \frac{w_i(\boldsymbol{x})} {\displaystyle\sum_{j=1}^n w_j(\boldsymbol{x})}\\ &= \frac{\displaystyle\sum_{i=1}^n w_i(\boldsymbol{x})} {\displaystyle\sum_{j=1}^n w_j(\boldsymbol{x})}\\ &=1. \end{aligned}
$$

因此

$$
\boxed{ \sum_{i=1}^n\lambda_i(\boldsymbol{x})=1. }
$$

#### 三、线性再现性

由此前推导得到的恒等式，

$$
C_i\boldsymbol{r}_i = A_i\boldsymbol{e}_{i-1} -A_{i-1}\boldsymbol{e}_i.
$$

两边同时除以 $A_{i-1}A_i$，得到

$$
\frac{C_i\boldsymbol{r}_i}{A_{i-1}A_i} = \frac{\boldsymbol{e}_{i-1}}{A_{i-1}} - \frac{\boldsymbol{e}_i}{A_i}.
$$

根据权重的定义，

$$
\boxed{ w_i(\boldsymbol{x})(\boldsymbol{v}_i-\boldsymbol{x}) = \frac{\boldsymbol{e}_{i-1}}{A_{i-1}} - \frac{\boldsymbol{e}_i}{A_i}. }
$$

将所有等式相加。

$$
\begin{aligned} &\sum_{i=1}^n w_i(\boldsymbol{x})(\boldsymbol{v}_i-\boldsymbol{x})\\ ={}& \sum_{i=1}^n \left( \frac{\boldsymbol{e}_{i-1}}{A_{i-1}} - \frac{\boldsymbol{e}_i}{A_i} \right)\\ ={}&\boldsymbol{0}. \end{aligned}
$$

因此

$$
\sum_{i=1}^nw_i(\boldsymbol{x})\boldsymbol{v}_i = \boldsymbol{x}\sum_{i=1}^nw_i(\boldsymbol{x}).
$$

两边同时除以权重之和，得到

$$
\sum_{i=1}^n \frac{w_i(\boldsymbol{x})} {\displaystyle\sum_{j=1}^nw_j(\boldsymbol{x})} \boldsymbol{v}_i =\boldsymbol{x}.
$$

最终得到

$$
\boxed{ \sum_{i=1}^n \lambda_i(\boldsymbol{x})\boldsymbol{v}_i =\boldsymbol{x}. }
$$

定理得证。

$$
\square
$$

至此，我们已经通过完全初等的线性代数方法完成了 Wachspress 坐标的构造与核心性质证明。

---

### 9.8 Wachspress 坐标在边界上的定义

现在还有一个非常实际的问题需要解决。

根据 Wachspress 权重的定义，

$$
w_i(\boldsymbol{x})=\frac{C_i}{A_{i-1}A_i}.
$$

当点 $\boldsymbol{x}$ 位于某一条边上时，对应的面积为零。

例如

$$
\boldsymbol{x}\in [\boldsymbol{v}_1,\boldsymbol{v}_2].
$$

则

$$
A_1(\boldsymbol{x})=0.
$$

于是

$$
w_1=\frac{C_1}{A_4A_1}, \qquad w_2=\frac{C_2}{A_1A_2}
$$

均无法直接计算。

这是否意味着 Wachspress 坐标在多边形的边界上没有定义？

为了回答这个问题，我们重新观察归一化公式。

一个重要的事实是，所有权重同时乘以相同的非零因子，并不会改变归一化结果。

即

$$
\frac{w_i}{\sum_jw_j} = \frac{Pw_i}{\sum_jPw_j}.
$$

对于四边形内部的点，取

$$
P=A_1A_2A_3A_4.
$$

定义新的权重

$$
\widetilde w_i=Pw_i.
$$

分别计算得到

$$
\begin{aligned} \widetilde w_1 &=A_1A_2A_3A_4 \frac{C_1}{A_4A_1}\\ &=C_1A_2A_3,\\[4pt] \widetilde w_2 &=C_2A_3A_4,\\[4pt] \widetilde w_3 &=C_3A_4A_1,\\[4pt] \widetilde w_4 &=C_4A_1A_2. \end{aligned}
$$

因此可以将四边形 Wachspress 权重等价地写成

$$
\boxed{ \begin{cases} \widetilde w_1=C_1A_2A_3,\\ \widetilde w_2=C_2A_3A_4,\\ \widetilde w_3=C_3A_4A_1,\\ \widetilde w_4=C_4A_1A_2. \end{cases} }
$$

再进行归一化。

$$
\boxed{ \lambda_i(\boldsymbol{x}) = \frac{\widetilde w_i(\boldsymbol{x})} {\displaystyle\sum_{j=1}^4\widetilde w_j(\boldsymbol{x})}. }
$$

这一组表达式已经完全消去了原来的面积分母。

由于每一个 $A_i(\boldsymbol{x})$ 都是关于物理坐标的仿射函数，因此每一个 $\widetilde w_i$ 都是次数不超过二次的多项式。

现在重新考虑边界上的点。

#### 情形一　点位于第一条边的内部

此时

$$
A_1=0,\qquad A_2,A_3,A_4>0.
$$

于是

$$
\begin{cases} \widetilde w_1=C_1A_2A_3>0,\\ \widetilde w_2=C_2A_3A_4>0,\\ \widetilde w_3=0,\\ \widetilde w_4=0. \end{cases}
$$

因此

$$
\lambda_3=\lambda_4=0.
$$

归一化分母仍然严格大于零。

#### 情形二　点恰好位于第一个顶点

此时

$$
A_1=A_4=0,
$$

而

$$
A_2,A_3>0.
$$

因此

$$
\begin{cases} \widetilde w_1=C_1A_2A_3>0,\\ \widetilde w_2=0,\\ \widetilde w_3=0,\\ \widetilde w_4=0. \end{cases}
$$

归一化得到

$$
\boxed{ \boldsymbol{\lambda}(\boldsymbol{v}_1) = \begin{pmatrix}1\\0\\0\\0\end{pmatrix}. }
$$

其他边界和顶点同理。

由此可知，归一化分母

$$
\widetilde W(\boldsymbol{x}) = \sum_{i=1}^4\widetilde w_i(\boldsymbol{x})
$$

在整个闭四边形上均严格大于零。

因此 Wachspress 坐标可以光滑地延拓至整个闭四边形及其某个开邻域。

再利用连续性，内部已经证明的单位分解性与线性再现性也可以延拓至边界。

根据定理 6.1，顶点插值性与边界线性自然成立。

**这一等价变形对于后续的数值实现非常重要。**

在四边形的程序设计中，我们可以直接使用多项式权重形式，避免在边界及顶点处出现除零问题，同时也便于后续梯度公式的推导。

---

### 9.9 重新检验此前失败的算例

现在回到此前第一次构造失败的例子。

已知四边形顶点为

$$
\boldsymbol{v}_1=(0,0)^T,\qquad \boldsymbol{v}_2=(2,0)^T,
$$

$$
\boldsymbol{v}_3=(3,1)^T,\qquad \boldsymbol{v}_4=(0,1)^T.
$$

内部点为

$$
\boldsymbol{x}= \left(1,\frac14\right)^T.
$$

此前已经计算得到

$$
A_1=\frac14,\qquad A_2=\frac58,\qquad A_3=\frac98,\qquad A_4=\frac12.
$$

现在计算四个顶点对应的修正因子。

首先有

$$
\begin{cases} \boldsymbol{e}_1=(2,0)^T,\\ \boldsymbol{e}_2=(1,1)^T,\\ \boldsymbol{e}_3=(-3,0)^T,\\ \boldsymbol{e}_4=(0,-1)^T. \end{cases}
$$

因此

$$
C_1= \frac12 \begin{vmatrix} 0&2\\ -1&0 \end{vmatrix} =1,
$$

$$
C_2= \frac12 \begin{vmatrix} 2&1\\ 0&1 \end{vmatrix} =1,
$$

$$
C_3= \frac12 \begin{vmatrix} 1&-3\\ 1&0 \end{vmatrix} =\frac32,
$$

$$
C_4= \frac12 \begin{vmatrix} -3&0\\ 0&-1 \end{vmatrix} =\frac32.
$$

代入 Wachspress 权重公式。

$$
\begin{aligned} w_1 &=\frac{1}{\frac12\cdot\frac14} =8,\\[6pt] w_2 &=\frac{1}{\frac14\cdot\frac58} =\frac{32}{5},\\[6pt] w_3 &=\frac{\frac32}{\frac58\cdot\frac98} =\frac{32}{15},\\[6pt] w_4 &=\frac{\frac32}{\frac98\cdot\frac12} =\frac83. \end{aligned}
$$

计算权重之和。

$$
\begin{aligned} W &=8+\frac{32}{5}+\frac{32}{15}+\frac83\\ &=\frac{120+96+32+40}{15}\\ &=\frac{96}{5}. \end{aligned}
$$

归一化后得到

$$
\begin{aligned} \lambda_1&=\frac5{12},\\ \lambda_2&=\frac13,\\ \lambda_3&=\frac19,\\ \lambda_4&=\frac5{36}. \end{aligned}
$$

即

$$
\boxed{ \boldsymbol{\lambda}^{W} = \begin{pmatrix} 5/12\\ 1/3\\ 1/9\\ 5/36 \end{pmatrix}. }
$$

现在验证线性再现性。

$$
\begin{aligned} \sum_{i=1}^4\lambda_i^W\boldsymbol{v}_i &= \begin{pmatrix} 2\cdot\frac13+3\cdot\frac19\\[4pt] \frac19+\frac5{36} \end{pmatrix}\\[6pt] &= \begin{pmatrix} 1\\1/4 \end{pmatrix}\\ &=\boldsymbol{x}. \end{aligned}
$$

我们的修正成功了。

但更值得注意的事情出现了。

回顾第 8.5 节，通过双线性等参映射与 Newton 迭代，我们曾经得到

$$
\boldsymbol{\lambda}^{Q_1} = \begin{pmatrix} 5/12\\ 1/3\\ 1/9\\ 5/36 \end{pmatrix}.
$$

而现在利用 Wachspress 坐标得到

$$
\boldsymbol{\lambda}^{W} = \begin{pmatrix} 5/12\\ 1/3\\ 1/9\\ 5/36 \end{pmatrix}.
$$

两种完全不同的构造方法，竟然得到了完全相同的结果。

这究竟是一种巧合，还是两种坐标之间存在着更加深刻的数学联系？

---

[课程目录](../README.md) · [上一篇](../notes/04-逆映射与物理形函数.md) · [下一篇](../notes/06-两种坐标的比较与顶点运动.md) · [FEALPy 实验](../labs/README.md)
