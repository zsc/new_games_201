# 第3章：拉格朗日视角（下）

本章深入探讨拉格朗日视角下的高级数值方法，重点介绍有限元方法（FEM）的理论基础与实现技巧。我们将从变分原理出发，推导弱形式方程，并探讨不同网格类型的实现策略。通过本章学习，你将掌握构建稳健、高效的固体力学求解器所需的核心技术，并了解如何将这些方法应用于拓扑优化等前沿领域。

## 3.1 有限元方法的弱形式推导

有限元方法是连续介质力学数值求解的基石。与有限差分方法直接离散微分方程不同，FEM从能量原理出发，通过变分方法得到弱形式方程。

### 3.1.1 从强形式到弱形式

考虑弹性体的平衡方程（强形式）：
$$-\nabla \cdot \boldsymbol{\sigma} = \mathbf{f} \quad \text{在 } \Omega \text{ 内}$$

其中 $\boldsymbol{\sigma}$ 是应力张量，$\mathbf{f}$ 是体力密度。边界条件包括：
- 位移边界条件（Dirichlet）：$\mathbf{u} = \overline{\mathbf{u}}$ 在 $\Gamma_u$ 上
- 力边界条件（Neumann）：$\boldsymbol{\sigma} \cdot \mathbf{n} = \overline{\mathbf{t}}$ 在 $\Gamma_t$ 上

将平衡方程乘以测试函数 $\mathbf{v}$（满足 $\mathbf{v} = \mathbf{0}$ 在 $\Gamma_u$ 上）并在域内积分：
$$-\int_\Omega \mathbf{v} \cdot (\nabla \cdot \boldsymbol{\sigma}) \, d\Omega = \int_\Omega \mathbf{v} \cdot \mathbf{f} \, d\Omega$$

应用分部积分：
$$\int_\Omega \nabla \mathbf{v} : \boldsymbol{\sigma} \, d\Omega - \int_{\partial\Omega} \mathbf{v} \cdot (\boldsymbol{\sigma} \cdot \mathbf{n}) \, d\Gamma = \int_\Omega \mathbf{v} \cdot \mathbf{f} \, d\Omega$$

考虑边界条件，得到弱形式：
$$\int_\Omega \nabla \mathbf{v} : \boldsymbol{\sigma} \, d\Omega = \int_\Omega \mathbf{v} \cdot \mathbf{f} \, d\Omega + \int_{\Gamma_t} \mathbf{v} \cdot \overline{\mathbf{t}} \, d\Gamma$$

### 3.1.2 变分原理与能量最小化

弱形式等价于最小势能原理。系统的总势能为：
$$\Pi(\mathbf{u}) = \int_\Omega \Psi(\mathbf{F}) \, d\Omega - \int_\Omega \mathbf{u} \cdot \mathbf{f} \, d\Omega - \int_{\Gamma_t} \mathbf{u} \cdot \overline{\mathbf{t}} \, d\Gamma$$

其中 $\Psi$ 是应变能密度函数，$\mathbf{F} = \mathbf{I} + \nabla \mathbf{u}$ 是变形梯度。

平衡位形满足：
$$\delta \Pi = 0 \quad \forall \delta \mathbf{u}$$

这正是弱形式的另一种表述。

### 3.1.3 离散化与形函数

将域 $\Omega$ 划分为有限个单元，在每个单元内用形函数插值：
$$\mathbf{u}^h(\mathbf{x}) = \sum_{i=1}^{n} N_i(\mathbf{x}) \mathbf{u}_i$$

其中 $N_i$ 是形函数，$\mathbf{u}_i$ 是节点位移。

代入弱形式，得到离散系统：
$$\mathbf{K} \mathbf{U} = \mathbf{F}$$

其中刚度矩阵元素为：
$$K_{ij} = \int_\Omega \mathbf{B}_i^T \mathbf{D} \mathbf{B}_j \, d\Omega$$

$\mathbf{B}_i$ 是应变-位移矩阵，$\mathbf{D}$ 是材料刚度矩阵。

## 3.2 六面体与四面体网格的FEM实现

不同的网格类型各有优劣。六面体网格精度高但生成困难，四面体网格灵活但需要更多单元。

### 3.2.1 六面体单元

八节点六面体单元使用三线性形函数：
$$N_i(\xi, \eta, \zeta) = \frac{1}{8}(1 + \xi_i\xi)(1 + \eta_i\eta)(1 + \zeta_i\zeta)$$

其中 $(\xi_i, \eta_i, \zeta_i)$ 是第 $i$ 个节点在参考单元中的坐标。

雅可比矩阵用于坐标变换：
$$\mathbf{J} = \frac{\partial \mathbf{x}}{\partial \boldsymbol{\xi}} = \sum_{i=1}^{8} \mathbf{x}_i \otimes \nabla_{\boldsymbol{\xi}} N_i$$

积分使用高斯积分：
$$\int_{\Omega_e} f(\mathbf{x}) \, d\Omega = \int_{-1}^{1} \int_{-1}^{1} \int_{-1}^{1} f(\mathbf{x}(\boldsymbol{\xi})) |\mathbf{J}| \, d\xi d\eta d\zeta \approx \sum_{g} w_g f(\mathbf{x}_g) |\mathbf{J}_g|$$

### 3.2.2 四面体单元

四节点四面体使用线性形函数，可用体积坐标表示：
$$N_i = L_i = \frac{V_i}{V}$$

其中 $V_i$ 是由点 $\mathbf{x}$ 和三角形面 $i$ 构成的四面体体积。

常应变单元的 $\mathbf{B}$ 矩阵是常数：
$$\mathbf{B} = \frac{1}{6V} \begin{bmatrix}
b_1 & 0 & 0 & b_2 & 0 & 0 & \cdots \\
0 & c_1 & 0 & 0 & c_2 & 0 & \cdots \\
0 & 0 & d_1 & 0 & 0 & d_2 & \cdots \\
c_1 & b_1 & 0 & c_2 & b_2 & 0 & \cdots \\
0 & d_1 & c_1 & 0 & d_2 & c_2 & \cdots \\
d_1 & 0 & b_1 & d_2 & 0 & b_2 & \cdots
\end{bmatrix}$$

### 3.2.3 锁定现象与缓解策略

不可压缩材料（$\nu \approx 0.5$）会导致体积锁定。常用缓解方法包括：

1. **选择性减缩积分**：对体积项使用低阶积分
2. **混合格式**：引入压力作为独立变量
3. **增强应变方法**：在应变场中加入非协调模式

对于线弹性材料，分离体积和偏差部分：
$$\boldsymbol{\sigma} = K \text{tr}(\boldsymbol{\varepsilon}) \mathbf{I} + 2\mu \text{dev}(\boldsymbol{\varepsilon})$$

其中 $K$ 是体积模量，$\mu$ 是剪切模量。

## 3.3 边界条件处理技巧

正确处理边界条件对数值稳定性和精度至关重要。

### 3.3.1 位移边界条件

强制边界条件的实现方法：

1. **直接置换法**：
   - 将约束自由度对应的方程替换为 $u_i = \overline{u}_i$
   - 修改右端项：$F_j = F_j - K_{ji}\overline{u}_i$
   
2. **罚函数法**：
   - 在刚度矩阵对角元加入大数：$K_{ii} = K_{ii} + \alpha$
   - 修改载荷：$F_i = F_i + \alpha \overline{u}_i$
   
3. **拉格朗日乘子法**：
   扩展系统方程：
   $$\begin{bmatrix} \mathbf{K} & \mathbf{C}^T \\ \mathbf{C} & \mathbf{0} \end{bmatrix} \begin{bmatrix} \mathbf{U} \\ \boldsymbol{\lambda} \end{bmatrix} = \begin{bmatrix} \mathbf{F} \\ \mathbf{g} \end{bmatrix}$$

### 3.3.2 周期性边界条件

对于周期性结构，需要强制对应节点的位移关系：
$$\mathbf{u}(\mathbf{x} + \mathbf{L}) = \mathbf{u}(\mathbf{x}) + \mathbf{F} \cdot \mathbf{L}$$

其中 $\mathbf{F}$ 是宏观变形梯度。

实现时使用主从节点方法：
1. 识别配对的边界节点
2. 消除从节点自由度
3. 在组装时处理贡献关系

### 3.3.3 接触边界条件

接触问题需要满足Kuhn-Tucker条件：
- 不可穿透：$g_N \geq 0$
- 接触力非负：$t_N \geq 0$  
- 互补条件：$g_N \cdot t_N = 0$

常用算法包括罚函数法、拉格朗日乘子法和增广拉格朗日法。

## 3.4 可逆有限元与隐式求解器

大变形问题需要特殊处理以保证数值稳定性。

### 3.4.1 可逆性约束

当 $\det(\mathbf{F}) \leq 0$ 时，标准本构模型失效。可逆有限元通过修改应变能函数保证物理合理性：

$$\Psi_{\text{invertible}}(\mathbf{F}) = \begin{cases}
\Psi(\mathbf{F}) & \text{if } \det(\mathbf{F}) > \delta \\
\Psi(\mathbf{F}_{\text{proj}}) + \text{barrier} & \text{otherwise}
\end{cases}$$

其中 $\mathbf{F}_{\text{proj}}$ 是投影到可逆空间的变形梯度。

### 3.4.2 隐式时间积分

对于动力学问题，隐式Newmark方法：
$$\mathbf{u}_{n+1} = \mathbf{u}_n + \Delta t \mathbf{v}_n + \frac{\Delta t^2}{2}[(1-2\beta)\mathbf{a}_n + 2\beta\mathbf{a}_{n+1}]$$
$$\mathbf{v}_{n+1} = \mathbf{v}_n + \Delta t[(1-\gamma)\mathbf{a}_n + \gamma\mathbf{a}_{n+1}]$$

导致非线性系统：
$$\mathbf{R}(\mathbf{u}_{n+1}) = \mathbf{M}\mathbf{a}_{n+1} + \mathbf{f}_{\text{int}}(\mathbf{u}_{n+1}) - \mathbf{f}_{\text{ext}} = \mathbf{0}$$

### 3.4.3 Newton-Raphson求解

线性化残差：
$$\mathbf{R}(\mathbf{u} + \Delta\mathbf{u}) \approx \mathbf{R}(\mathbf{u}) + \frac{\partial \mathbf{R}}{\partial \mathbf{u}}\Delta\mathbf{u} = \mathbf{0}$$

切线刚度矩阵：
$$\mathbf{K}_T = \frac{\partial \mathbf{R}}{\partial \mathbf{u}} = \frac{1}{\beta\Delta t^2}\mathbf{M} + \frac{\partial \mathbf{f}_{\text{int}}}{\partial \mathbf{u}}$$

收敛准则通常基于残差范数和位移增量。

### 3.4.4 线性求解器选择

大规模系统的求解策略：

1. **直接求解器**（如Cholesky分解）：
   - 适用于中等规模问题
   - 内存需求 $O(n^{3/2})$（3D问题）
   
2. **迭代求解器**（如共轭梯度法）：
   - 适用于大规模问题
   - 需要良好的预条件子

常用预条件包括Jacobi、不完全Cholesky分解和代数多重网格。

## 3.5 拓扑优化应用

拓扑优化寻找材料的最优分布以满足设计目标。

### 3.5.1 密度法（SIMP）

固体各向同性材料惩罚（SIMP）方法引入密度变量 $\rho \in [0,1]$：
$$E(\rho) = \rho^p E_0$$

其中 $p > 1$ 是惩罚参数，推动设计向0-1分布收敛。

优化问题表述：
$$\begin{aligned}
\min_{\rho} \quad & c = \mathbf{U}^T \mathbf{K}(\rho) \mathbf{U} \\
\text{s.t.} \quad & \mathbf{K}(\rho) \mathbf{U} = \mathbf{F} \\
& \sum_e v_e \rho_e \leq V^* \\
& 0 < \rho_{\min} \leq \rho_e \leq 1
\end{aligned}$$

### 3.5.2 灵敏度分析

目标函数对密度的导数：
$$\frac{\partial c}{\partial \rho_e} = -p\rho_e^{p-1} \mathbf{u}_e^T \mathbf{k}_0 \mathbf{u}_e$$

其中 $\mathbf{u}_e$ 是单元位移向量。

### 3.5.3 过滤技术

防止棋盘格现象的密度过滤：
$$\tilde{\rho}_e = \frac{\sum_i H_{ei} v_i \rho_i}{\sum_i H_{ei} v_i}$$

其中 $H_{ei}$ 是基于距离的权重函数。

### 3.5.4 优化算法

常用方法包括：
1. **优化准则法（OC）**：基于KKT条件的启发式更新
2. **移动渐近线法（MMA）**：凸近似的序列规划
3. **水平集方法**：隐式表示拓扑边界

## 本章小结

本章深入探讨了有限元方法的理论基础和实现技巧：

1. **弱形式推导**：从强形式出发，通过变分原理得到弱形式，奠定FEM的数学基础
2. **网格策略**：六面体网格精度高但生成困难，四面体网格灵活但需要更多单元
3. **边界条件**：掌握位移、力和接触边界的处理方法对求解稳定性至关重要
4. **大变形分析**：可逆有限元和隐式积分保证了非线性问题的鲁棒性
5. **拓扑优化**：展示了FEM在设计优化中的强大应用

关键公式回顾：
- 弱形式：$\int_\Omega \nabla \mathbf{v} : \boldsymbol{\sigma} \, d\Omega = \int_\Omega \mathbf{v} \cdot \mathbf{f} \, d\Omega + \int_{\Gamma_t} \mathbf{v} \cdot \overline{\mathbf{t}} \, d\Gamma$
- 刚度矩阵：$K_{ij} = \int_\Omega \mathbf{B}_i^T \mathbf{D} \mathbf{B}_j \, d\Omega$
- Newton-Raphson：$\mathbf{K}_T \Delta\mathbf{u} = -\mathbf{R}$
- SIMP插值：$E(\rho) = \rho^p E_0$

## 练习题

### 基础题

**3.1** 推导一维杆单元的刚度矩阵。考虑长度为 $L$、横截面积为 $A$、弹性模量为 $E$ 的杆单元，使用线性形函数。

<details>
<summary>提示</summary>

从一维情况的弱形式开始：
$$\int_0^L EA \frac{du}{dx} \frac{dv}{dx} dx = \int_0^L f v dx$$

使用线性形函数 $N_1 = 1 - x/L$，$N_2 = x/L$。
</details>

<details>
<summary>答案</summary>

形函数导数：$\frac{dN_1}{dx} = -\frac{1}{L}$，$\frac{dN_2}{dx} = \frac{1}{L}$

刚度矩阵：
$$\mathbf{K} = \frac{EA}{L} \begin{bmatrix} 1 & -1 \\ -1 & 1 \end{bmatrix}$$

这正是经典的杆单元刚度矩阵。
</details>

**3.2** 证明四面体单元的体积坐标满足：
$$L_1 + L_2 + L_3 + L_4 = 1$$
$$\nabla L_1 + \nabla L_2 + \nabla L_3 + \nabla L_4 = \mathbf{0}$$

<details>
<summary>提示</summary>

利用体积坐标的定义 $L_i = V_i/V$，其中 $V_i$ 是由点 $\mathbf{x}$ 和对面构成的四面体体积。
</details>

<details>
<summary>答案</summary>

第一个关系式：四个子四面体的体积和等于原四面体体积：
$$\sum_{i=1}^4 V_i = V \Rightarrow \sum_{i=1}^4 L_i = 1$$

第二个关系式：对第一式求梯度：
$$\nabla(L_1 + L_2 + L_3 + L_4) = \nabla(1) = \mathbf{0}$$

因此：$\sum_{i=1}^4 \nabla L_i = \mathbf{0}$
</details>

**3.3** 对于平面应力问题，推导选择性减缩积分如何缓解体积锁定。考虑4节点双线性单元。

<details>
<summary>提示</summary>

将应变能分解为体积部分和偏差部分，对体积部分使用1点积分，偏差部分使用完全积分。
</details>

<details>
<summary>答案</summary>

应变能密度分解：
$$\Psi = \frac{K}{2}(\text{tr}\boldsymbol{\varepsilon})^2 + \mu\text{dev}\boldsymbol{\varepsilon}:\text{dev}\boldsymbol{\varepsilon}$$

选择性减缩积分：
- 体积项：1点积分（单元中心）
- 偏差项：2×2高斯积分

这样体积约束在单元级别只施加一个约束，而不是4个，有效缓解了锁定。
</details>

### 挑战题

**3.4** 设计一个算法，自动检测六面体网格中的扭曲单元。考虑雅可比行列式的正负性和条件数。

<details>
<summary>提示</summary>

检查所有高斯积分点的雅可比行列式，同时计算雅可比矩阵的条件数来评估单元质量。
</details>

<details>
<summary>答案</summary>

算法步骤：
1. 对每个六面体单元，在8个高斯点计算雅可比矩阵 $\mathbf{J}$
2. 检查 $\det(\mathbf{J}) > 0$（保证无翻转）
3. 计算条件数 $\kappa(\mathbf{J}) = \|\mathbf{J}\| \|\mathbf{J}^{-1}\|$
4. 质量指标：$q = \frac{\min(\det\mathbf{J})}{\max(\det\mathbf{J})} \cdot \frac{1}{\max(\kappa)}$

当 $q < 0.1$ 时认为单元严重扭曲。
</details>

**3.5** 推导增广拉格朗日方法处理接触问题的迭代格式。考虑法向接触with摩擦。

<details>
<summary>提示</summary>

增广拉格朗日函数包含约束项和罚函数项，通过交替优化位移和拉格朗日乘子。
</details>

<details>
<summary>答案</summary>

增广拉格朗日函数：
$$L_A = \Pi(\mathbf{u}) + \sum_c \lambda_c g_c + \frac{r}{2}\sum_c g_c^2$$

迭代格式：
1. 固定 $\lambda$，求解 $\mathbf{u}$：
   $$\min_{\mathbf{u}} L_A(\mathbf{u}, \lambda^k)$$
   
2. 更新拉格朗日乘子：
   $$\lambda^{k+1} = \lambda^k + r g(\mathbf{u}^{k+1})$$

对于摩擦接触，需要在切向投影到摩擦锥。
</details>

**3.6** 分析拓扑优化中continuation方法的作用。如何选择SIMP惩罚参数 $p$ 的演化策略？

<details>
<summary>提示</summary>

从较小的 $p$ 开始可以避免局部极值，逐渐增大 $p$ 推动收敛到0-1设计。
</details>

<details>
<summary>答案</summary>

Continuation策略：
1. 初始 $p = 1$（凸问题）
2. 逐步增加：$p_{k+1} = \min(p_k + \Delta p, p_{\max})$
3. 典型选择：$\Delta p = 0.5$，$p_{\max} = 3$

优势：
- 避免早期陷入局部极值
- 改善优化路径的光滑性
- 最终得到清晰的0-1设计

收敛准则：当密度变化 $\|\rho^{k+1} - \rho^k\| < \epsilon$ 时增加 $p$。
</details>

**3.7** 设计一个自适应网格细化策略用于有限元分析。基于后验误差估计器。

<details>
<summary>提示</summary>

使用基于残差的误差估计器，在高误差区域细化网格。
</details>

<details>
<summary>答案</summary>

后验误差估计器（Zienkiewicz-Zhu）：
$$\eta_e^2 = \int_{\Omega_e} (\boldsymbol{\sigma}^* - \boldsymbol{\sigma}^h)^T \mathbf{D}^{-1} (\boldsymbol{\sigma}^* - \boldsymbol{\sigma}^h) d\Omega$$

其中 $\boldsymbol{\sigma}^*$ 是恢复的光滑应力场。

自适应策略：
1. 计算每个单元的误差指标 $\eta_e$
2. 标记误差最大的前20%单元
3. 细化标记单元（四面体1:8分割，六面体1:8分割）
4. 保证相邻单元级别差不超过1
5. 重新求解直到全局误差 $\sum \eta_e^2 < \text{TOL}$
</details>

**3.8** 探讨无网格法（如MLS）相比FEM的优劣。什么情况下应该选择无网格方法？

<details>
<summary>提示</summary>

考虑大变形、断裂、自由表面等应用场景。
</details>

<details>
<summary>答案</summary>

无网格法优势：
1. 无网格畸变问题
2. 自然处理大变形和断裂
3. 高阶连续性容易实现
4. 自适应简单（增删节点）

FEM优势：
1. 计算效率高（稀疏性好）
2. 理论完备
3. 边界条件处理成熟
4. 商业软件支持广泛

选择无网格的场景：
- 极大变形（如爆炸模拟）
- 动态断裂扩展
- 流固耦合with大界面变形
- 需要高阶导数连续性

实践中常用混合方法，如在断裂区域使用无网格，其他区域用FEM。
</details>

## 常见陷阱与错误

### 1. 网格质量问题
- **错误**：忽视网格质量检查，导致负雅可比
- **后果**：求解发散或得到非物理结果
- **解决**：实施网格质量度量，拒绝劣质单元

### 2. 数值积分精度
- **错误**：对所有项使用相同的积分阶数
- **后果**：可能导致锁定或零能模式
- **解决**：针对不同项选择合适的积分方案

### 3. 边界条件冲突
- **错误**：在同一节点同时施加位移和力边界条件
- **后果**：方程组奇异
- **解决**：仔细检查边界条件的相容性

### 4. 大变形线性化
- **错误**：在大变形问题中使用小变形假设
- **后果**：严重的精度损失
- **解决**：使用几何非线性公式和适当的应力度量

### 5. 迭代求解器发散
- **错误**：不当的预条件子或收敛准则
- **后果**：计算时间过长或无法收敛
- **解决**：选择问题相关的预条件子，调整收敛容差

## 最佳实践检查清单

### 前处理阶段
- [ ] 网格质量检查（雅可比、长宽比、扭曲度）
- [ ] 材料参数物理合理性验证
- [ ] 边界条件完整性和相容性检查
- [ ] 单位制一致性确认

### 求解器配置
- [ ] 根据问题特征选择合适的单元类型
- [ ] 非线性问题的载荷步长合理划分
- [ ] 选择适当的收敛准则（力/位移/能量）
- [ ] 线性求解器和预条件子匹配问题规模

### 结果验证
- [ ] 能量守恒检查（适用时）
- [ ] 应力集中区域网格收敛性研究
- [ ] 与解析解或基准解对比（如有）
- [ ] 物理合理性判断（变形模式、应力分布）

### 性能优化
- [ ] 利用对称性减少计算域
- [ ] 合理的自由度编号减少带宽
- [ ] 并行化潜力评估
- [ ] 存储格式优化（CSR、CSC等）

### 拓扑优化特定
- [ ] 体积约束合理性
- [ ] 过滤半径与网格尺寸匹配
- [ ] 惩罚参数演化策略
- [ ] 灰度单元处理方案