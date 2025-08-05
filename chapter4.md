# 第4章：欧拉视角（上）

在前两章中，我们从拉格朗日视角探讨了物理模拟，其中计算域随物质运动。本章将转向欧拉视角，在固定的空间网格上求解流体运动方程。我们将深入研究稳定流体算法、压力投影方法、Staggered网格的数学基础，以及高效的线性系统求解器。这些技术构成了现代流体模拟引擎的核心。

## 4.1 稳定流体与半拉格朗日输送

欧拉方法在固定的空间网格上求解流体方程，避免了拉格朗日方法中的网格变形问题。Stam在1999年提出的"稳定流体"算法通过巧妙结合半拉格朗日输送和隐式粘性求解，实现了无条件稳定的流体模拟，这一突破性工作使得实时流体动画成为可能。

### 4.1.1 欧拉视角下的Navier-Stokes方程

不可压缩流体的运动由Navier-Stokes方程描述：

$$\frac{\partial \mathbf{u}}{\partial t} + (\mathbf{u} \cdot \nabla)\mathbf{u} = -\frac{1}{\rho}\nabla p + \nu\nabla^2\mathbf{u} + \mathbf{f}$$

$$\nabla \cdot \mathbf{u} = 0$$

其中：
- $\mathbf{u}(\mathbf{x}, t)$：速度场
- $p(\mathbf{x}, t)$：压力场
- $\rho$：流体密度
- $\nu$：运动粘度
- $\mathbf{f}$：外力（如重力）

在欧拉框架下，我们在固定点$\mathbf{x}$观察流体性质的变化。物质导数可以展开为：

$$\frac{D\phi}{Dt} = \frac{\partial \phi}{\partial t} + (\mathbf{u} \cdot \nabla)\phi$$

这里$\frac{\partial \phi}{\partial t}$是局部变化率，$(\mathbf{u} \cdot \nabla)\phi$是对流项，描述了物质通过固定点的输送效应。

### 4.1.2 算子分裂方法

直接求解完整的Navier-Stokes方程非常困难。算子分裂（Operator Splitting）将复杂的PDE分解为多个简单的子问题：

1. **对流步骤**：
   $$\frac{\partial \mathbf{u}}{\partial t} + (\mathbf{u} \cdot \nabla)\mathbf{u} = 0$$

2. **扩散步骤**：
   $$\frac{\partial \mathbf{u}}{\partial t} = \nu\nabla^2\mathbf{u}$$

3. **外力步骤**：
   $$\frac{\partial \mathbf{u}}{\partial t} = \mathbf{f}$$

4. **投影步骤**：
   $$\frac{\partial \mathbf{u}}{\partial t} = -\frac{1}{\rho}\nabla p, \quad \nabla \cdot \mathbf{u} = 0$$

每个子步骤的解按顺序组合，得到完整时间步的近似解。这种分裂引入的误差为$O(\Delta t^2)$（Strang分裂）或$O(\Delta t)$（一阶分裂）。

### 4.1.3 半拉格朗日输送原理

半拉格朗日方法是稳定流体算法的核心创新。考虑对流方程：

$$\frac{D\phi}{Dt} = 0$$

这表示物理量$\phi$沿流体粒子轨迹保持不变。在时刻$t + \Delta t$，位置$\mathbf{x}$处的值等于时刻$t$在上游位置$\mathbf{x}_p$处的值：

$$\phi(\mathbf{x}, t + \Delta t) = \phi(\mathbf{x}_p, t)$$

关键是找到粒子的出发点$\mathbf{x}_p$。一阶近似：

$$\mathbf{x}_p = \mathbf{x} - \Delta t \cdot \mathbf{u}(\mathbf{x}, t)$$

更精确的中点法：

$$\mathbf{x}_{mid} = \mathbf{x} - \frac{\Delta t}{2} \cdot \mathbf{u}(\mathbf{x}, t)$$
$$\mathbf{x}_p = \mathbf{x} - \Delta t \cdot \mathbf{u}(\mathbf{x}_{mid}, t)$$

高阶Runge-Kutta方法可进一步提高精度。由于$\mathbf{x}_p$通常不在网格点上，需要插值获得$\phi(\mathbf{x}_p, t)$。常用的插值方法包括：

- 双线性/三线性插值（2D/3D）
- Catmull-Rom样条插值
- Hermite插值（保持单调性）

### 4.1.4 稳定性分析与CFL条件

传统显式方法受CFL（Courant-Friedrichs-Lewy）条件限制：

$$\Delta t \leq \frac{\Delta x}{|\mathbf{u}|_{max}}$$

这要求时间步长足够小，使得信息在一个时间步内传播不超过一个网格单元。违反CFL条件会导致数值不稳定。

半拉格朗日方法的革命性优势在于**无条件稳定性**。即使$\Delta t$很大，方法仍然稳定（尽管精度会降低）。这是因为：

1. **能量耗散**：插值引入的数值耗散防止了能量积累
2. **有界性**：输送后的值总在输入值的范围内
3. **隐式处理**：避免了显式方法的稳定性限制

然而，大时间步长会带来过度的数值耗散，表现为：
- 涡旋快速衰减
- 细节丢失
- 动量不守恒

误差分析表明，数值耗散与$(\Delta t \cdot |\nabla \mathbf{u}|)^n$成正比，其中$n$取决于插值阶数。这促使研究者开发了各种改进方法，如BFECC、MacCormack等高阶输送格式。

## 4.2 Chorin式压力投影方法

压力投影是不可压缩流体模拟的核心算法。Chorin在1968年提出的投影方法巧妙地将速度场分解为无散度部分和梯度场，通过求解压力泊松方程强制速度场满足不可压缩约束。这一方法的数学优雅性和计算效率使其成为CFD领域的基石。

### 4.2.1 Helmholtz-Hodge分解

Helmholtz-Hodge定理是投影方法的理论基础：任何光滑向量场$\mathbf{w}$都可以唯一分解为：

$$\mathbf{w} = \mathbf{u} + \nabla \phi$$

其中：
- $\mathbf{u}$是无散度场：$\nabla \cdot \mathbf{u} = 0$
- $\nabla \phi$是标量势的梯度场

关键性质：
1. **正交性**：$\langle \mathbf{u}, \nabla \phi \rangle = 0$（在适当边界条件下）
2. **唯一性**：分解在给定边界条件下唯一
3. **投影算子**：$\mathbb{P}(\mathbf{w}) = \mathbf{u}$是正交投影

数学上，投影算子可以表示为：
$$\mathbb{P} = \mathbb{I} - \nabla(\nabla^2)^{-1}\nabla \cdot$$

这里$(\nabla^2)^{-1}$表示拉普拉斯算子的逆，需要通过求解泊松方程实现。

### 4.2.2 压力投影算法推导

从动量方程出发：
$$\frac{\partial \mathbf{u}}{\partial t} = -(\mathbf{u} \cdot \nabla)\mathbf{u} - \frac{1}{\rho}\nabla p + \nu\nabla^2\mathbf{u} + \mathbf{f}$$

投影方法的核心思想是分两步：

**步骤1：计算中间速度场$\mathbf{u}^*$**

忽略压力项，求解：
$$\frac{\mathbf{u}^* - \mathbf{u}^n}{\Delta t} = -(\mathbf{u}^n \cdot \nabla)\mathbf{u}^n + \nu\nabla^2\mathbf{u}^n + \mathbf{f}$$

这里$\mathbf{u}^*$通常不满足不可压缩条件：$\nabla \cdot \mathbf{u}^* \neq 0$

**步骤2：压力修正**

寻找压力$p^{n+1}$使得：
$$\frac{\mathbf{u}^{n+1} - \mathbf{u}^*}{\Delta t} = -\frac{1}{\rho}\nabla p^{n+1}$$

要求$\nabla \cdot \mathbf{u}^{n+1} = 0$，对上式取散度：
$$\nabla \cdot \mathbf{u}^{n+1} - \nabla \cdot \mathbf{u}^* = -\frac{\Delta t}{\rho}\nabla^2 p^{n+1}$$

由于$\nabla \cdot \mathbf{u}^{n+1} = 0$，得到压力泊松方程：
$$\nabla^2 p^{n+1} = \frac{\rho}{\Delta t}\nabla \cdot \mathbf{u}^*$$

求解后，更新速度场：
$$\mathbf{u}^{n+1} = \mathbf{u}^* - \frac{\Delta t}{\rho}\nabla p^{n+1}$$

### 4.2.3 边界条件处理

正确的边界条件对投影方法至关重要：

**1. 固体边界（无滑移条件）**

速度边界条件：$\mathbf{u} = \mathbf{u}_{wall}$（通常为0）

压力边界条件推导：从动量方程在边界的法向分量：
$$\frac{\partial u_n}{\partial t} = -\frac{1}{\rho}\frac{\partial p}{\partial n} + \ldots$$

由于$u_n$在边界固定，$\frac{\partial u_n}{\partial t} = 0$，得到Neumann条件：
$$\frac{\partial p}{\partial n} = \rho \mathbf{n} \cdot \left[(\mathbf{u} \cdot \nabla)\mathbf{u} - \nu\nabla^2\mathbf{u} - \mathbf{f}\right]$$

简化处理中常用：$\frac{\partial p}{\partial n} = 0$

**2. 自由表面边界**

压力设为大气压：$p = p_{atm}$（Dirichlet条件）

速度外推：$\frac{\partial \mathbf{u}}{\partial n} = 0$

**3. 周期边界**

$$\mathbf{u}(x_{min}) = \mathbf{u}(x_{max})$$
$$p(x_{min}) = p(x_{max}) + \Delta p$$

其中$\Delta p$可能非零（如管道流动）。

### 4.2.4 压力泊松方程

离散化后的压力泊松方程形成大型稀疏线性系统：

$$\mathbf{A}\mathbf{p} = \mathbf{b}$$

其中：
- $\mathbf{A}$是离散拉普拉斯算子
- $\mathbf{b} = \frac{\rho}{\Delta t}\nabla \cdot \mathbf{u}^*$

**离散拉普拉斯算子**（2D情况）：

$$(\nabla^2 p)_{i,j} = \frac{p_{i+1,j} - 2p_{i,j} + p_{i-1,j}}{\Delta x^2} + \frac{p_{i,j+1} - 2p_{i,j} + p_{i,j-1}}{\Delta y^2}$$

对于均匀网格，系数矩阵具有特殊结构：
- 对角占优
- 对称正定（适当边界条件下）
- 带宽固定

**兼容性条件**

对于纯Neumann边界，泊松方程的解存在当且仅当：

$$\int_\Omega \nabla \cdot \mathbf{u}^* dV = \int_{\partial\Omega} \mathbf{u}^* \cdot \mathbf{n} dS = 0$$

这要求离散速度场满足全局质量守恒。实践中，可能需要：
1. 修正$\mathbf{u}^*$使其满足兼容性
2. 固定一点压力值（去除常数自由度）
3. 使用投影到零均值空间的求解器

## 4.3 Staggered网格与零空间分析

MAC（Marker-And-Cell）网格是流体模拟的经典数据结构，由Harlow和Welch在1965年提出。通过将速度分量和压力存储在不同位置，Staggered网格自然满足了离散层面的守恒性质，避免了压力场的棋盘模式等数值病态。

### 4.3.1 MAC网格结构

在MAC网格中，不同物理量存储在网格的不同位置：

**2D情况：**
- 压力$p$：存储在网格中心$(i, j)$
- $x$方向速度$u$：存储在垂直边中点$(i+\frac{1}{2}, j)$
- $y$方向速度$v$：存储在水平边中点$(i, j+\frac{1}{2})$

**3D情况：**
- 压力$p$：存储在体元中心$(i, j, k)$
- $x$方向速度$u$：存储在$x$垂直面中心$(i+\frac{1}{2}, j, k)$
- $y$方向速度$v$：存储在$y$垂直面中心$(i, j+\frac{1}{2}, k)$
- $z$方向速度$w$：存储在$z$垂直面中心$(i, j, k+\frac{1}{2})$

这种交错排列的优势：
1. **自然的中心差分**：梯度和散度算子无需插值
2. **紧凑的模板**：最小的离散化模板
3. **守恒性质**：离散算子满足连续算子的关键性质

### 4.3.2 离散微分算子

**散度算子**（2D）：
$$(\nabla \cdot \mathbf{u})_{i,j} = \frac{u_{i+\frac{1}{2},j} - u_{i-\frac{1}{2},j}}{\Delta x} + \frac{v_{i,j+\frac{1}{2}} - v_{i,j-\frac{1}{2}}}{\Delta y}$$

注意速度分量正好位于压力单元的边界上，无需插值。

**梯度算子**（2D）：
$$(\nabla p)_x|_{i+\frac{1}{2},j} = \frac{p_{i+1,j} - p_{i,j}}{\Delta x}$$
$$(\nabla p)_y|_{i,j+\frac{1}{2}} = \frac{p_{i,j+1} - p_{i,j}}{\Delta y}$$

梯度计算位置正好是速度分量的存储位置。

**关键性质：离散算子的伴随关系**

连续情况下，梯度和负散度互为伴随算子：
$$\langle \nabla p, \mathbf{u} \rangle = -\langle p, \nabla \cdot \mathbf{u} \rangle + \text{边界项}$$

MAC网格保持了这一性质（忽略边界）：
$$\sum_{i,j} (\nabla p) \cdot \mathbf{u} = -\sum_{i,j} p (\nabla \cdot \mathbf{u})$$

这保证了能量守恒等重要物理性质。

### 4.3.3 零空间问题与解决方案

**1. 压力零空间**

对于纯Neumann边界条件，压力泊松方程：
$$\nabla^2 p = f$$

有一维零空间：常数函数。这是因为$\nabla^2(p + c) = \nabla^2 p$。

解决方案：
- **固定一点**：设$p_{0,0} = 0$
- **零均值投影**：求解后减去平均值
- **兼容性条件**：确保$\int f dV = 0$

**2. 速度零空间（棋盘模式）**

在同位网格（collocated grid）中，存在棋盘模式：
```
+1 -1 +1 -1
-1 +1 -1 +1
+1 -1 +1 -1
-1 +1 -1 +1
```

这种模式下$\nabla \cdot \mathbf{u} = 0$但$\mathbf{u} \neq 0$。

MAC网格通过交错排列自然消除了这种零空间，因为：
- 散度算子使用相邻速度分量
- 棋盘模式会产生非零散度

**3. 离散Hodge分解的唯一性**

在MAC网格上，离散Hodge分解：
$$\mathbf{w} = \mathbf{u} + \mathbf{G}p$$

其中$\mathbf{G}$是离散梯度，$\mathbf{D}$是离散散度，满足：
- $\mathbf{D}\mathbf{u} = 0$（无散度）
- $\mathbf{D}\mathbf{G} = \mathbf{L}$（离散拉普拉斯）

分解的唯一性（模掉压力常数）由$\text{Ker}(\mathbf{L}) \cap \text{Ker}(\mathbf{G}^T) = \{0\}$保证。

### 4.3.4 守恒性质分析

MAC网格的一个重要优势是在离散层面保持了关键的守恒定律：

**1. 质量守恒**

对于不可压缩流体：
$$\frac{\partial \rho}{\partial t} + \nabla \cdot (\rho \mathbf{u}) = 0$$

当$\rho$恒定时，简化为$\nabla \cdot \mathbf{u} = 0$。投影步骤精确强制此约束。

**2. 动量守恒**

考虑无粘性情况，动量方程的积分形式：
$$\frac{d}{dt}\int_\Omega \rho \mathbf{u} dV = -\int_{\partial\Omega} p\mathbf{n} dS + \int_\Omega \rho \mathbf{f} dV$$

离散化保持了这一平衡（数值精度内）。

**3. 动能守恒（无粘性）**

理想情况下，动能变化率：
$$\frac{dE}{dt} = \int_\Omega \mathbf{u} \cdot \mathbf{f} dV$$

然而，数值方法通常引入耗散。MAC网格配合适当的时间积分可以最小化人工耗散。

**4. 涡度守恒**

2D无粘性流动中，涡度$\omega = \nabla \times \mathbf{u}$沿流线守恒：
$$\frac{D\omega}{Dt} = 0$$

虽然MAC网格不直接存储涡度，但通过精确的速度插值可以较好保持涡度。

**离散分析工具**

验证守恒性质的关键是检查离散算子的性质：
1. **反对称性**：对流算子应满足$\langle \mathbf{u}, (\mathbf{u} \cdot \nabla)\mathbf{u} \rangle = 0$
2. **正定性**：粘性算子应满足$\langle \mathbf{u}, \nabla^2\mathbf{u} \rangle \leq 0$
3. **相容性**：离散算子在网格加密时收敛到连续算子

## 4.4 Krylov子空间求解器

### 4.4.1 共轭梯度法原理

### 4.4.2 预条件技术

### 4.4.3 无矩阵方法

### 4.4.4 收敛性分析

## 4.5 多重网格方法

### 4.5.1 多重网格基本原理

### 4.5.2 限制与延拓算子

### 4.5.3 V-循环与W-循环

### 4.5.4 代数多重网格（AMG）

## 本章小结

## 练习题

## 常见陷阱与错误

## 最佳实践检查清单