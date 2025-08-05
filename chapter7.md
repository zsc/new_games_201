# 第7章：混合欧拉-拉格朗日视角（下）

本章深入探讨物质点法（Material Point Method, MPM）——一种强大的混合欧拉-拉格朗日方法，它结合了拉格朗日粒子的灵活性和欧拉网格的计算效率。我们将从MPM的理论基础出发，详细分析各种本构模型，深入理解MLS-MPM算法的数学原理，并探索数值断裂和连续介质伤害力学在MPM框架下的实现。通过本章的学习，你将掌握模拟复杂材料行为所需的核心技术，包括弹塑性变形、大变形、断裂等现象的数值方法。

## 7.1 物质点法（MPM）理论基础

物质点法最初由Sulsky等人于1994年提出，作为粒子元胞法（PIC）在固体力学中的扩展。MPM的核心思想是使用拉格朗日粒子携带材料信息，同时利用背景欧拉网格进行动量方程求解，从而避免了纯拉格朗日方法中的网格畸变问题，同时保持了材料历史信息的准确追踪。

### 7.1.1 从PIC到MPM的演化

粒子元胞法（PIC）最初用于流体模拟，其基本思想是将连续介质离散为粒子，在欧拉网格上求解动量方程。MPM继承了PIC的核心框架，但做出了关键改进：

1. **材料点概念**：MPM中的粒子不仅携带质量和动量，还携带完整的材料状态信息，包括：
   - 变形梯度 $\mathbf{F}_p$
   - 应力张量 $\boldsymbol{\sigma}_p$
   - 材料参数（如杨氏模量、泊松比等）
   - 塑性应变等历史变量

2. **本构模型集成**：MPM可以自然地集成各种复杂的本构模型，这是PIC难以实现的。通过在每个材料点上独立计算应力更新，MPM能够模拟：
   - 弹塑性材料
   - 粘弹性材料
   - 损伤和断裂
   - 各向异性材料

3. **守恒性质**：MPM严格保证质量守恒，并在适当的时间积分格式下保证动量守恒。能量守恒虽然不是严格满足的，但可以通过改进的传输算法（如APIC、MLS-MPM）显著改善。

### 7.1.2 连续介质力学回顾

在深入MPM的数学框架之前，我们需要回顾连续介质力学的基本概念。

**运动学描述**

考虑一个连续体在参考构型 $\Omega_0$ 和当前构型 $\Omega_t$ 之间的运动。材料点的运动由映射 $\boldsymbol{\phi}: \Omega_0 \times [0,T] \rightarrow \mathbb{R}^d$ 描述：

$$\mathbf{x} = \boldsymbol{\phi}(\mathbf{X}, t)$$

其中 $\mathbf{X}$ 是材料坐标，$\mathbf{x}$ 是空间坐标。

变形梯度定义为：
$$\mathbf{F} = \frac{\partial \mathbf{x}}{\partial \mathbf{X}} = \nabla_{\mathbf{X}} \boldsymbol{\phi}$$

速度和加速度分别为：
$$\mathbf{v} = \frac{\partial \boldsymbol{\phi}}{\partial t}, \quad \mathbf{a} = \frac{\partial^2 \boldsymbol{\phi}}{\partial t^2}$$

**守恒方程**

连续介质的运动由以下守恒方程控制：

1. **质量守恒**（连续性方程）：
   $$\frac{\partial \rho}{\partial t} + \nabla \cdot (\rho \mathbf{v}) = 0$$
   
   在拉格朗日描述下简化为：
   $$\rho J = \rho_0$$
   其中 $J = \det(\mathbf{F})$ 是雅可比行列式。

2. **动量守恒**：
   $$\rho \frac{D\mathbf{v}}{Dt} = \nabla \cdot \boldsymbol{\sigma} + \rho \mathbf{b}$$
   
   其中 $\boldsymbol{\sigma}$ 是柯西应力张量，$\mathbf{b}$ 是体力密度。

3. **能量守恒**（对于热力学过程）：
   $$\rho \frac{De}{Dt} = \boldsymbol{\sigma} : \mathbf{d} - \nabla \cdot \mathbf{q} + \rho r$$
   
   其中 $e$ 是比内能，$\mathbf{d}$ 是变形率张量，$\mathbf{q}$ 是热流，$r$ 是热源。

### 7.1.3 MPM的数学框架

MPM的数学框架建立在弱形式的基础上。我们从动量方程的弱形式开始：

$$\int_{\Omega} \rho \mathbf{a} \cdot \mathbf{w} \, d\Omega = -\int_{\Omega} \boldsymbol{\sigma} : \nabla \mathbf{w} \, d\Omega + \int_{\Omega} \rho \mathbf{b} \cdot \mathbf{w} \, d\Omega + \int_{\partial \Omega_t} \mathbf{t} \cdot \mathbf{w} \, d\Gamma$$

其中 $\mathbf{w}$ 是试函数，$\mathbf{t}$ 是边界牵引力。

**MPM离散化**

MPM使用两套离散化：
1. **材料点**：将连续体离散为 $N_p$ 个材料点，每个点 $p$ 携带：
   - 质量 $m_p$
   - 体积 $V_p$
   - 位置 $\mathbf{x}_p$
   - 速度 $\mathbf{v}_p$
   - 变形梯度 $\mathbf{F}_p$
   - 应力 $\boldsymbol{\sigma}_p$

2. **背景网格**：使用规则的欧拉网格进行动量方程求解，网格节点 $i$ 的形函数为 $N_i(\mathbf{x})$。

**粒子到网格的映射（P2G）**

网格节点的质量和动量通过粒子贡献计算：
$$m_i = \sum_p m_p N_i(\mathbf{x}_p)$$
$$m_i \mathbf{v}_i = \sum_p m_p \mathbf{v}_p N_i(\mathbf{x}_p)$$

网格节点的内力为：
$$\mathbf{f}_i^{int} = -\sum_p V_p \boldsymbol{\sigma}_p \nabla N_i(\mathbf{x}_p)$$

**网格更新**

在网格上求解动量方程：
$$m_i \mathbf{a}_i = \mathbf{f}_i^{int} + \mathbf{f}_i^{ext}$$

使用显式或隐式时间积分更新网格速度：
$$\mathbf{v}_i^{n+1} = \mathbf{v}_i^n + \Delta t \mathbf{a}_i$$

**网格到粒子的映射（G2P）**

粒子速度和位置通过插值更新：
$$\mathbf{v}_p^{n+1} = \sum_i \mathbf{v}_i^{n+1} N_i(\mathbf{x}_p^n)$$
$$\mathbf{x}_p^{n+1} = \mathbf{x}_p^n + \Delta t \mathbf{v}_p^{n+1}$$

变形梯度更新：
$$\mathbf{F}_p^{n+1} = \left(\mathbf{I} + \Delta t \sum_i \mathbf{v}_i^{n+1} \otimes \nabla N_i(\mathbf{x}_p^n)\right) \mathbf{F}_p^n$$

### 7.1.4 离散化与权重函数

权重函数的选择对MPM的精度和稳定性至关重要。常用的权重函数包括：

**1. 线性插值函数**

对于规则网格，线性插值函数（tent function）定义为：
$$N_i(\mathbf{x}) = \prod_{d=1}^{dim} N^1\left(\frac{x_d - x_{i,d}}{h}\right)$$

其中一维线性基函数为：
$$N^1(\xi) = \begin{cases}
1 - |\xi| & \text{if } |\xi| < 1 \\
0 & \text{otherwise}
\end{cases}$$

**2. 二次B样条**

二次B样条提供更高的连续性：
$$N^2(\xi) = \begin{cases}
\frac{3}{4} - \xi^2 & \text{if } |\xi| < \frac{1}{2} \\
\frac{1}{2}(|\xi| - \frac{3}{2})^2 & \text{if } \frac{1}{2} \leq |\xi| < \frac{3}{2} \\
0 & \text{otherwise}
\end{cases}$$

**3. 三次B样条**

三次B样条进一步提高光滑性：
$$N^3(\xi) = \begin{cases}
\frac{1}{2}|\xi|^3 - \xi^2 + \frac{2}{3} & \text{if } |\xi| < 1 \\
-\frac{1}{6}|\xi|^3 + \xi^2 - 2|\xi| + \frac{4}{3} & \text{if } 1 \leq |\xi| < 2 \\
0 & \text{otherwise}
\end{cases}$$

**权重函数的性质**

理想的权重函数应满足：
1. **分片常数性质**：$\sum_i N_i(\mathbf{x}) = 1$
2. **有限支撑**：计算效率
3. **连续性**：至少 $C^0$ 连续，理想情况下 $C^1$ 或更高
4. **对称性**：保证动量守恒

## 7.2 本构模型与材料行为

本构模型描述了应力与应变之间的关系，是材料力学行为的数学表征。在MPM框架中，本构模型在每个材料点上独立计算，这使得MPM能够自然地处理材料非均匀性和历史相关性。

### 7.2.1 弹性本构模型

弹性材料的应力-应变关系是可逆的，不依赖于加载历史。我们从最基本的超弹性模型开始。

**超弹性模型**

超弹性材料的应力由应变能密度函数 $\Psi(\mathbf{F})$ 导出：
$$\mathbf{P} = \frac{\partial \Psi}{\partial \mathbf{F}}$$

其中 $\mathbf{P}$ 是第一Piola-Kirchhoff应力。柯西应力通过以下关系计算：
$$\boldsymbol{\sigma} = \frac{1}{J} \mathbf{P} \mathbf{F}^T$$

**Neo-Hookean模型**

最简单的超弹性模型是Neo-Hookean模型：
$$\Psi(\mathbf{F}) = \frac{\mu}{2}(\mathrm{tr}(\mathbf{F}^T\mathbf{F}) - d) - \mu \ln J + \frac{\lambda}{2}(\ln J)^2$$

其中 $\mu$ 和 $\lambda$ 是拉梅常数，$d$ 是空间维度。

相应的柯西应力为：
$$\boldsymbol{\sigma} = \frac{\mu}{J}(\mathbf{b} - \mathbf{I}) + \frac{\lambda}{J}\ln J \mathbf{I}$$

其中 $\mathbf{b} = \mathbf{F}\mathbf{F}^T$ 是左柯西-格林变形张量。

**固定协旋模型**

对于大旋转但小应变的情况，固定协旋（Fixed Corotated）模型更为合适：
$$\Psi(\mathbf{F}) = \mu \mathrm{tr}[(\mathbf{F} - \mathbf{R})^T(\mathbf{F} - \mathbf{R})] + \frac{\lambda}{2}(J-1)^2$$

其中 $\mathbf{R}$ 是 $\mathbf{F}$ 的旋转部分，通过极分解 $\mathbf{F} = \mathbf{R}\mathbf{S}$ 获得。

**各向异性弹性**

对于各向异性材料，需要引入材料方向。以横观各向同性材料为例，定义纤维方向 $\mathbf{a}_0$，应变能函数可写为：
$$\Psi(\mathbf{F}, \mathbf{a}_0) = \Psi_{iso}(\mathbf{F}) + \Psi_{aniso}(I_4, I_5)$$

其中 $I_4 = \mathbf{a}_0 \cdot (\mathbf{C} \mathbf{a}_0)$，$I_5 = \mathbf{a}_0 \cdot (\mathbf{C}^2 \mathbf{a}_0)$，$\mathbf{C} = \mathbf{F}^T\mathbf{F}$ 是右柯西-格林变形张量。

### 7.2.2 塑性与屈服准则

塑性变形是不可逆的，需要将变形梯度分解为弹性和塑性部分：
$$\mathbf{F} = \mathbf{F}^e \mathbf{F}^p$$

**屈服准则**

塑性流动发生在应力状态满足屈服条件时。常用的屈服准则包括：

1. **von Mises准则**（适用于金属）：
   $$f(\boldsymbol{\sigma}) = \sqrt{\frac{3}{2}\mathbf{s}:\mathbf{s}} - \sigma_y = 0$$
   
   其中 $\mathbf{s} = \boldsymbol{\sigma} - \frac{1}{3}\mathrm{tr}(\boldsymbol{\sigma})\mathbf{I}$ 是偏应力，$\sigma_y$ 是屈服应力。

2. **Drucker-Prager准则**（适用于土壤、岩石）：
   $$f(\boldsymbol{\sigma}) = \sqrt{J_2} + \alpha I_1 - k = 0$$
   
   其中 $I_1 = \mathrm{tr}(\boldsymbol{\sigma})$，$J_2 = \frac{1}{2}\mathbf{s}:\mathbf{s}$，$\alpha$ 和 $k$ 是材料参数。

**塑性流动法则**

塑性应变率由流动法则确定：
$$\dot{\boldsymbol{\epsilon}}^p = \dot{\gamma} \frac{\partial g}{\partial \boldsymbol{\sigma}}$$

其中 $\dot{\gamma}$ 是塑性乘子，$g$ 是塑性势函数。对于关联流动法则，$g = f$。

**返回映射算法**

在MPM中，通常使用返回映射算法更新应力：

1. **弹性预测**：假设增量全部为弹性
   $$\boldsymbol{\sigma}^{trial} = \mathbb{C} : (\boldsymbol{\epsilon}^{n+1} - \boldsymbol{\epsilon}^p_n)$$

2. **检查屈服**：
   $$f^{trial} = f(\boldsymbol{\sigma}^{trial})$$

3. **塑性修正**：如果 $f^{trial} > 0$，求解：
   $$\boldsymbol{\sigma}^{n+1} = \boldsymbol{\sigma}^{trial} - \Delta\gamma \mathbb{C} : \frac{\partial f}{\partial \boldsymbol{\sigma}}$$
   
   使得 $f(\boldsymbol{\sigma}^{n+1}) = 0$。

**硬化法则**

材料的屈服面可能随塑性变形而演化：

1. **各向同性硬化**：屈服面均匀扩大
   $$\sigma_y = \sigma_{y0} + H \epsilon^p_{eq}$$
   
   其中 $H$ 是硬化模量，$\epsilon^p_{eq}$ 是等效塑性应变。

2. **运动硬化**：屈服面平移
   $$f = ||\mathbf{s} - \boldsymbol{\alpha}|| - \sigma_y$$
   
   其中 $\boldsymbol{\alpha}$ 是背应力张量。

### 7.2.3 粘弹性材料

粘弹性材料表现出时间相关的力学行为，结合了弹性固体和粘性流体的特性。

**广义Maxwell模型**

粘弹性行为可以用弹簧和阻尼器的组合来描述。广义Maxwell模型的应力演化方程为：
$$\boldsymbol{\sigma} + \tau \dot{\boldsymbol{\sigma}} = \mathbb{C}_{\infty} : \boldsymbol{\epsilon} + \tau \mathbb{C}_0 : \dot{\boldsymbol{\epsilon}}$$

其中 $\tau$ 是松弛时间，$\mathbb{C}_0$ 和 $\mathbb{C}_{\infty}$ 分别是瞬时和长期弹性张量。

**Prony级数表示**

复杂的粘弹性行为可以用Prony级数表示：
$$G(t) = G_{\infty} + \sum_{i=1}^N G_i e^{-t/\tau_i}$$

其中 $G(t)$ 是剪切松弛模量，$G_i$ 和 $\tau_i$ 是Prony参数。

**MPM中的实现**

在MPM中，每个材料点需要存储历史变量来追踪粘弹性状态。常用方法是存储内变量 $\mathbf{q}_i$：
$$\boldsymbol{\sigma} = \mathbb{C}_{\infty} : \boldsymbol{\epsilon} + \sum_{i=1}^N \mathbf{q}_i$$

内变量通过以下方程更新：
$$\dot{\mathbf{q}}_i = -\frac{1}{\tau_i}\mathbf{q}_i + \frac{G_i}{\tau_i}\boldsymbol{\epsilon}$$

### 7.2.4 各向异性材料

各向异性材料在不同方向上具有不同的力学性质，常见于复合材料、生物组织等。

**正交各向异性弹性**

对于正交各向异性材料，弹性张量在材料主轴坐标系下具有特殊形式：
$$\mathbb{C} = \begin{bmatrix}
C_{1111} & C_{1122} & C_{1133} & 0 & 0 & 0 \\
C_{1122} & C_{2222} & C_{2233} & 0 & 0 & 0 \\
C_{1133} & C_{2233} & C_{3333} & 0 & 0 & 0 \\
0 & 0 & 0 & C_{2323} & 0 & 0 \\
0 & 0 & 0 & 0 & C_{1313} & 0 \\
0 & 0 & 0 & 0 & 0 & C_{1212}
\end{bmatrix}$$

**纤维增强材料**

对于纤维增强复合材料，应变能可以分解为：
$$\Psi = \Psi_{matrix}(\mathbf{F}) + \sum_{i=1}^{N_f} \Psi_{fiber}^{(i)}(I_4^{(i)})$$

其中 $I_4^{(i)} = \mathbf{a}_0^{(i)} \cdot (\mathbf{C} \mathbf{a}_0^{(i)})$ 是第 $i$ 个纤维方向的不变量。

典型的纤维应变能函数：
$$\Psi_{fiber}(I_4) = \begin{cases}
\frac{k_1}{2k_2}[\exp(k_2(I_4-1)^2) - 1] & \text{if } I_4 > 1 \\
0 & \text{if } I_4 \leq 1
\end{cases}$$

这确保纤维只在拉伸时承载。

## 本章小结

## 练习题
- 基础题（4道）
- 挑战题（4道）

## 常见陷阱与错误

## 最佳实践检查清单