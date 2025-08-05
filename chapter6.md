# 第6章：混合欧拉-拉格朗日视角（上）

混合欧拉-拉格朗日方法结合了欧拉视角的规则网格计算效率和拉格朗日视角的材料历史追踪能力，成为现代物理引擎中最重要的技术之一。本章将深入探讨粒子-网格传输的数学基础，对比分析PIC、FLIP和APIC三种核心方法，并展示它们在流体模拟中的应用。通过学习本章，你将掌握混合方法的设计原理，理解如何在数值耗散和稳定性之间取得平衡。

## 6.1 粒子-网格传输理论

### 6.1.1 混合方法的动机与优势

纯欧拉方法和纯拉格朗日方法各有优缺点。欧拉方法在规则网格上计算效率高，边界条件处理简单，但难以追踪材料历史和处理大变形。拉格朗日方法自然地追踪材料点，避免了数值扩散，但在大变形时会遇到网格畸变问题。

混合方法的核心思想是：
- **网格负责计算**：利用规则网格的高效性处理压力投影、边界条件等全局操作
- **粒子负责携带信息**：使用拉格朗日粒子追踪材料属性，避免数值扩散

数学上，我们可以将物理量 $f$ 表示为：
$$f(\mathbf{x},t) = \sum_p f_p \cdot W(\mathbf{x} - \mathbf{x}_p)$$

其中 $f_p$ 是粒子 $p$ 携带的物理量，$W$ 是插值核函数，$\mathbf{x}_p$ 是粒子位置。

### 6.1.2 粒子与网格的信息交换

粒子-网格传输包含两个关键步骤：

**1. 粒子到网格 (P2G)**

将粒子携带的信息传输到网格节点：
$$f_i = \frac{\sum_p m_p f_p W_{ip}}{\sum_p m_p W_{ip}}$$

其中 $f_i$ 是网格节点 $i$ 的值，$m_p$ 是粒子质量，$W_{ip} = W(\mathbf{x}_i - \mathbf{x}_p)$。

对于动量传输，考虑动量守恒：
$$m_i \mathbf{v}_i = \sum_p m_p \mathbf{v}_p W_{ip}$$

**2. 网格到粒子 (G2P)**

从网格插值回粒子：
$$f_p^{new} = \sum_i f_i W_{ip}$$

速度更新时需要考虑增量形式以减少数值耗散：
$$\mathbf{v}_p^{new} = \mathbf{v}_p^{old} + \sum_i (\mathbf{v}_i^{new} - \mathbf{v}_i^{old}) W_{ip}$$

### 6.1.3 核函数与插值权重

核函数的选择直接影响传输的精度和稳定性。常用的核函数包括：

**1. 线性核（三线性插值）**

在3D中，对于单元格内的点 $\mathbf{x} = (x,y,z)$：
$$W(\mathbf{x}) = w(x) \cdot w(y) \cdot w(z)$$

其中一维核函数：
$$w(x) = \begin{cases}
1 - |x|/h & |x| < h \\
0 & \text{otherwise}
\end{cases}$$

**2. 二次B样条核**

提供更平滑的插值：
$$w(x) = \begin{cases}
\frac{3}{4} - x^2 & |x| < 0.5h \\
\frac{1}{2}(1.5 - |x|/h)^2 & 0.5h \leq |x| < 1.5h \\
0 & \text{otherwise}
\end{cases}$$

**3. 三次B样条核**

提供更高阶的连续性：
$$w(x) = \begin{cases}
\frac{1}{2}|x|^3 - x^2 + \frac{2}{3} & |x| < h \\
\frac{1}{6}(2-|x|/h)^3 & h \leq |x| < 2h \\
0 & \text{otherwise}
\end{cases}$$

### 6.1.4 动量守恒的数学保证

动量守恒是物理模拟的基本要求。在粒子-网格传输中，动量守恒通过以下机制保证：

**1. 传输过程的守恒性**

P2G过程中，总动量：
$$\mathbf{P}_{grid} = \sum_i m_i \mathbf{v}_i = \sum_p m_p \mathbf{v}_p \sum_i W_{ip} = \sum_p m_p \mathbf{v}_p = \mathbf{P}_{particle}$$

这里利用了插值权重的归一性：$\sum_i W_{ip} = 1$。

守恒性的严格证明需要考虑离散化误差。定义动量传输算子 $\mathcal{T}$：
$$\mathcal{T}: \{m_p, \mathbf{v}_p, \mathbf{x}_p\} \rightarrow \{m_i, \mathbf{v}_i\}$$

算子的线性性保证：
$$\mathcal{T}(\alpha \mathbf{v}_1 + \beta \mathbf{v}_2) = \alpha \mathcal{T}(\mathbf{v}_1) + \beta \mathcal{T}(\mathbf{v}_2)$$

**2. 对称性要求**

核函数必须满足：
- 归一性：$\int W(\mathbf{x}) d\mathbf{x} = 1$
- 对称性：$W(\mathbf{x}) = W(-\mathbf{x})$
- 紧支性：$W(\mathbf{x}) = 0$ 当 $|\mathbf{x}| > r_{support}$
- 正定性：$W(\mathbf{x}) \geq 0$
- 光滑性：$W \in C^k$，其中 $k \geq 1$

这些性质的物理意义：
- 归一性确保质量守恒
- 对称性确保无偏传输
- 紧支性限制计算复杂度
- 正定性避免负质量
- 光滑性保证数值稳定性

**3. 数值积分的一致性**

P2G和G2P必须使用相同的积分格式：
$$\int f(\mathbf{x}) d\mathbf{x} \approx \sum_p V_p f_p = \sum_i h^3 f_i$$

其中 $V_p$ 是粒子体积，$h$ 是网格间距。

积分一致性的误差分析：
$$\epsilon_{quad} = \left|\int f(\mathbf{x})W(\mathbf{x}-\mathbf{x}_p)d\mathbf{x} - \sum_i f_i W_{ip} h^3\right| = O(h^{p+1})$$

其中 $p$ 是插值多项式的阶数。

**4. 角动量守恒的挑战**

标准的P2G/G2P传输不能精确保持角动量：
$$\mathbf{L} = \sum_p \mathbf{x}_p \times m_p \mathbf{v}_p$$

角动量误差来源于：
- 位置和速度的非同步更新
- 插值核的非局部性
- 网格离散化的各向异性

APIC通过存储局部角速度部分解决这个问题：
$$\mathbf{C}_p = \nabla \mathbf{v}|_{\mathbf{x}_p}$$

**5. 守恒量的数值监测**

实际实现中，需要监测守恒量的漂移：
$$\Delta M = \frac{|M(t) - M(0)|}{M(0)}$$
$$\Delta \mathbf{P} = \frac{|\mathbf{P}(t) - \mathbf{P}(0)|}{|\mathbf{P}(0)| + \epsilon}$$
$$\Delta E = \frac{|E(t) - E(0)|}{E(0)}$$

典型的容忍阈值：
- 质量守恒：$\Delta M < 10^{-12}$
- 动量守恒：$\Delta \mathbf{P} < 10^{-10}$
- 能量变化：$\Delta E < 10^{-6}$（允许物理耗散）

## 6.2 PIC、FLIP与APIC方法对比

### 6.2.1 Particle-in-Cell (PIC) 方法

PIC是最早的混合方法，其核心思想是完全依赖网格进行速度更新。

**算法流程：**

1. P2G：将粒子速度和质量传输到网格
   $$m_i = \sum_p m_p W_{ip}$$
   $$m_i \mathbf{v}_i = \sum_p m_p \mathbf{v}_p W_{ip}$$

2. 网格计算：在网格上求解动量方程
   $$\mathbf{v}_i^{n+1} = \mathbf{v}_i^n + \Delta t \frac{\mathbf{F}_i}{m_i}$$
   
   其中 $\mathbf{F}_i$ 包含压力梯度、粘性力等。

3. G2P：从网格插值新速度到粒子
   $$\mathbf{v}_p^{n+1} = \sum_i \mathbf{v}_i^{n+1} W_{ip}$$

4. 粒子平流：
   $$\mathbf{x}_p^{n+1} = \mathbf{x}_p^n + \Delta t \mathbf{v}_p^{n+1}$$

**PIC的特点：**
- 优点：极其稳定，无条件稳定性
- 缺点：严重的数值耗散，细节快速消失
- 原因：每次G2P都会平滑速度场

### 6.2.2 Fluid Implicit Particles (FLIP) 方法

FLIP通过增量更新减少数值耗散：

**核心改进：**

G2P步骤改为增量形式：
$$\mathbf{v}_p^{n+1} = \mathbf{v}_p^n + \sum_i (\mathbf{v}_i^{n+1} - \mathbf{v}_i^{n,*}) W_{ip}$$

其中 $\mathbf{v}_i^{n,*}$ 是P2G后的网格速度。

**FLIP的特点：**
- 优点：保留细节，几乎无数值耗散
- 缺点：可能产生噪声，稳定性较差
- 原因：粒子速度不被平滑，误差会累积

**PIC/FLIP混合：**

实践中常用线性组合：
$$\mathbf{v}_p^{n+1} = \alpha \mathbf{v}_p^{PIC} + (1-\alpha) \mathbf{v}_p^{FLIP}$$

典型取 $\alpha = 0.03 \sim 0.05$。

### 6.2.3 Affine Particle-in-Cell (APIC) 方法

APIC通过在粒子上存储仿射速度场改进传输精度：

**粒子状态：**

每个粒子存储：
- 位置：$\mathbf{x}_p$
- 速度：$\mathbf{v}_p$
- 仿射速度矩阵：$\mathbf{C}_p$（表示局部速度梯度）

**改进的P2G：**

$$\mathbf{v}_i = \frac{1}{m_i}\sum_p m_p [\mathbf{v}_p + \mathbf{C}_p(\mathbf{x}_i - \mathbf{x}_p)] W_{ip}$$

**改进的G2P：**

速度更新：
$$\mathbf{v}_p = \sum_i \mathbf{v}_i W_{ip}$$

仿射矩阵更新（2D情况）：
$$\mathbf{C}_p = \frac{4}{h^2} \sum_i \mathbf{v}_i (\mathbf{x}_i - \mathbf{x}_p)^T W_{ip}$$

3D情况下系数为 $\frac{3}{h^2}$。

**APIC的优势：**
- 保持PIC的稳定性
- 减少FLIP的噪声
- 更好地保持角动量守恒

### 6.2.4 三种方法的数学分析与比较

**1. 频谱分析**

考虑一维情况下的传输算子 $T$：
- PIC：$T_{PIC}$ 是低通滤波器，高频快速衰减
- FLIP：$T_{FLIP} = I$，保留所有频率
- APIC：$T_{APIC}$ 适度滤波，平衡稳定性和细节保持

详细的频谱分析表明，对于波数 $k$：

**PIC传输函数：**
$$T_{PIC}(k) = \left[\frac{\sin(kh/2)}{kh/2}\right]^4$$

在Nyquist频率 $k = \pi/h$ 处：$T_{PIC}(\pi/h) \approx 0.04$

**FLIP传输函数：**
$$T_{FLIP}(k) = 1$$

完全保留所有频率成分，但可能放大数值噪声。

**APIC传输函数：**
$$T_{APIC}(k) = T_{PIC}(k) \cdot \left[1 + \alpha(kh)^2\right]$$

其中 $\alpha \approx 1/12$ 来自仿射项的贡献。

**2. 误差分析**

Taylor展开分析显示：
- PIC：$O(h^2)$ 数值扩散误差
- FLIP：$O(\Delta t)$ 时间积分误差累积
- APIC：$O(h^3)$ 空间误差（使用线性基函数时）

更精确的误差估计：

**PIC误差：**
$$\epsilon_{PIC} = C_1 h^2 |\nabla^2 \mathbf{u}| + C_2 \Delta t^2 |\partial_t^2 \mathbf{u}|$$

**FLIP误差：**
$$\epsilon_{FLIP} = C_3 \Delta t |\nabla \cdot \mathbf{u}| + C_4 \sqrt{N_p} \sigma_v$$

其中 $\sigma_v$ 是速度场的标准差。

**APIC误差：**
$$\epsilon_{APIC} = C_5 h^3 |\nabla^3 \mathbf{u}| + C_6 h \Delta t |\nabla \partial_t \mathbf{u}|$$

**3. 守恒性质对比**

| 方法 | 质量守恒 | 动量守恒 | 角动量守恒 | 能量行为 | 涡度保持 |
|------|----------|----------|------------|----------|----------|
| PIC  | ✓        | ✓        | ✗          | 快速耗散 | 差       |
| FLIP | ✓        | ✓        | ✗          | 可能增长 | 好       |
| APIC | ✓        | ✓        | 近似       | 稳定     | 良好     |

守恒误差的定量分析：
- 质量误差：所有方法 < $10^{-14}$（机器精度）
- 动量误差：PIC/FLIP < $10^{-12}$，APIC < $10^{-10}$
- 角动量误差：PIC/FLIP ~ $O(h)$，APIC ~ $O(h^2)$

**4. 计算复杂度**

每个粒子每步的操作数（3D情况）：
- PIC：~27次网格访问 + 27次乘加操作
- FLIP：~54次网格访问（需要存储旧速度）+ 54次乘加操作
- APIC：~81次网格访问（额外的梯度计算）+ 162次乘加操作

带宽需求分析（GB/s）：
$$BW = N_p \cdot f_{update} \cdot (n_{read} + n_{write}) \cdot sizeof(float)$$

典型参数下（$10^7$粒子，60Hz）：
- PIC：~10 GB/s
- FLIP：~20 GB/s
- APIC：~30 GB/s

**5. 内存需求**

每个粒子需要存储：
- PIC：位置(3) + 速度(3) = 6个浮点数 = 24字节
- FLIP：位置(3) + 速度(3) = 6个浮点数 = 24字节
- APIC：位置(3) + 速度(3) + 仿射矩阵(9) = 15个浮点数 = 60字节

网格存储需求：
- 速度场：$n_x \times n_y \times n_z \times 3 \times 4$ 字节
- 质量场：$n_x \times n_y \times n_z \times 4$ 字节
- 压力场：$n_x \times n_y \times n_z \times 4$ 字节

**6. 数值稳定性区域**

Von Neumann稳定性分析给出：

**PIC稳定条件：**
无条件稳定（隐式阻尼）

**FLIP稳定条件：**
$$\Delta t < \frac{2}{\omega_{max}}$$

其中 $\omega_{max}$ 是系统最大特征频率。

**APIC稳定条件：**
$$\Delta t < C \cdot \min\left(\frac{h}{|\mathbf{v}|_{max}}, \sqrt{\frac{h}{|\mathbf{a}|_{max}}}\right)$$

其中 $C \approx 0.6$ 是安全系数。

## 6.3 流体模拟中的混合方法应用

### 6.3.1 混合方法解决的核心问题

在流体模拟中，混合方法解决了纯欧拉和纯拉格朗日方法的多个关键限制：

**1. 数值扩散问题**

纯欧拉方法在平流步骤中引入严重的数值扩散：
$$\frac{\partial \phi}{\partial t} + \mathbf{u} \cdot \nabla \phi = \epsilon \nabla^2 \phi$$

其中 $\epsilon$ 是数值扩散系数，与网格分辨率和时间步长相关。混合方法通过粒子携带信息避免了这一问题。

**2. CFL条件限制**

欧拉方法受CFL条件约束：
$$\Delta t \leq \frac{h}{|\mathbf{u}|_{max}}$$

混合方法中，粒子可以跨越多个网格单元，允许更大的时间步长。

**3. 边界条件处理**

在网格上施加边界条件更加直接：
- 固壁边界：$\mathbf{u} \cdot \mathbf{n} = 0$
- 自由表面：$p = 0$

同时保持了粒子方法的灵活性。

### 6.3.2 速度场重建与粒子更新

**速度场重建策略：**

1. **加权平均重建**
   $$\mathbf{u}_i = \frac{\sum_p m_p \mathbf{v}_p W_{ip}}{\sum_p m_p W_{ip} + \epsilon}$$
   
   其中 $\epsilon$ 是防止除零的小量。

2. **矩保持重建**
   
   最小化目标函数：
   $$E = \sum_p m_p |\mathbf{v}_p - \mathbf{u}(\mathbf{x}_p)|^2$$
   
   得到线性系统：
   $$\mathbf{M} \mathbf{u} = \mathbf{b}$$
   
   其中 $M_{ij} = \sum_p m_p W_{ip} W_{jp}$。

3. **散度自由投影**
   
   确保重建的速度场满足不可压缩条件：
   $$\nabla \cdot \mathbf{u} = 0$$

**粒子速度更新的时机选择：**

- **Before Projection**：保持原始动量信息
- **After Projection**：确保粒子速度与不可压缩场一致
- **Hybrid**：部分更新，平衡两者优势

### 6.3.3 压力投影与不可压缩性

混合方法中的压力投影需要特殊处理：

**1. 质量矩阵构建**

考虑粒子分布的非均匀性：
$$M_{ij} = \sum_p \frac{m_p}{\rho_p} W_{ip} W_{jp}$$

**2. 压力Poisson方程**

$$\nabla \cdot \left(\frac{1}{\rho} \nabla p\right) = \frac{\nabla \cdot \mathbf{u}^*}{\Delta t}$$

其中密度 $\rho$ 从粒子插值得到：
$$\rho_i = \sum_p m_p W_{ip}$$

**3. 变密度处理**

对于自由表面流，需要处理密度变化：
$$\frac{D\rho}{Dt} + \rho \nabla \cdot \mathbf{u} = 0$$

在混合框架下：
$$\rho_p^{n+1} = \rho_p^n \left(1 - \Delta t \sum_i (\nabla \cdot \mathbf{u})_i W_{ip}\right)$$

**4. 压力梯度的一致性传输**

确保压力梯度正确传递给粒子：
$$\mathbf{a}_p = -\frac{1}{\rho_p} \sum_i (\nabla p)_i W_{ip}$$

### 6.3.4 表面追踪与粒子播种

**1. 等势面表示**

结合粒子和等势面方法：
$$\phi(\mathbf{x}) = \begin{cases}
\text{min}_p(|\mathbf{x} - \mathbf{x}_p| - r_p) & \text{near particles} \\
\phi_{grid}(\mathbf{x}) & \text{otherwise}
\end{cases}$$

**2. 粒子播种策略**

维持适当的粒子密度：
- 目标密度：每个网格单元 $n_{target}$ 个粒子
- 当前密度：$n_i = \sum_p W_{ip}$
- 播种条件：$n_i < \alpha n_{target}$（典型 $\alpha = 0.5$）

**3. 粒子删除**

移除冗余粒子：
- 远离界面的粒子
- 密度过高区域的粒子
- 使用随机采样保持统计特性

**4. 界面修正**

使用粒子信息修正等势面：
$$\phi^{corrected} = \phi^{grid} + \sum_p s_p \cdot \text{kernel}(|\mathbf{x} - \mathbf{x}_p|)$$

其中 $s_p$ 是粒子的符号（内部为负，外部为正）。

**5. 自适应粒子半径**

根据局部流动特征调整粒子大小：
$$r_p = r_0 \cdot \left(\frac{\rho_0}{\rho_p}\right)^{1/3}$$

这确保了体积守恒：$V_p = \frac{4}{3}\pi r_p^3 = \frac{m_p}{\rho_p}$。

## 6.4 数值耗散与动量守恒

### 6.4.1 数值耗散的来源分析

数值耗散是混合方法中的核心挑战。理解其来源对于设计高质量的物理引擎至关重要。

**1. 插值引起的耗散**

每次P2G和G2P传输都引入滤波效应。考虑频域分析：
$$\hat{f}(k) \rightarrow \hat{f}(k) \cdot T(k)$$

其中传输函数 $T(k)$ 对于线性插值：
$$T(k) = \left(\frac{\sin(kh/2)}{kh/2}\right)^4$$

高频成分 $k \approx \pi/h$ 被强烈衰减。

**2. 时间离散化耗散**

显式时间积分引入的耗散：
$$E_{n+1} = E_n - \Delta t^2 \|\nabla \cdot \mathbf{F}\|^2 + O(\Delta t^3)$$

隐式积分的耗散更严重：
$$E_{n+1} = \frac{E_n}{1 + \Delta t^2 \omega^2} + O(\Delta t^3)$$

**3. 投影步骤的耗散**

压力投影移除了速度场的旋转部分：
$$\mathbf{u}^{proj} = \mathbf{u} - \nabla \phi$$
$$\omega^{proj} = \nabla \times \mathbf{u}^{proj} = \omega - \nabla \times \nabla \phi = \omega$$

理论上涡度守恒，但数值误差导致耗散。

**4. 粒子分布不均匀的影响**

局部粒子密度变化引入额外误差：
$$\epsilon_{interp} \propto \frac{\sigma_n}{n_{avg}} h^2$$

其中 $\sigma_n$ 是粒子数密度的标准差。

### 6.4.2 动量守恒的理论保证

严格的动量守恒需要满足多个条件：

**1. 对称性条件**

核函数必须满足：
$$W(\mathbf{x}) = W(-\mathbf{x})$$
$$\int W(\mathbf{x}) \mathbf{x} d\mathbf{x} = 0$$

**2. 一致性条件**

P2G和G2P必须使用相同的权重：
$$W_{ip}^{P2G} = W_{ip}^{G2P}$$

**3. 边界处理的一致性**

边界力必须满足作用-反作用原理：
$$\mathbf{F}_{particle} + \mathbf{F}_{boundary} = 0$$

具体实现中：
$$\mathbf{F}_p = -k \sum_i W_{ip} \phi_i \nabla W_{ip}$$

其中 $\phi_i$ 是边界距离函数。

**4. 守恒的数学证明**

总动量：
$$\mathbf{P} = \sum_p m_p \mathbf{v}_p = \sum_i m_i \mathbf{v}_i$$

时间导数：
$$\frac{d\mathbf{P}}{dt} = \sum_i \mathbf{F}_i^{ext} + \sum_{i,j} \mathbf{F}_{ij}^{int} = \sum_i \mathbf{F}_i^{ext}$$

内力和为零：$\mathbf{F}_{ij}^{int} + \mathbf{F}_{ji}^{int} = 0$。

### 6.4.3 能量守恒与稳定性分析

**1. 能量演化方程**

总能量包括动能和势能：
$$E = \sum_p \frac{1}{2} m_p |\mathbf{v}_p|^2 + U(\{\mathbf{x}_p\})$$

离散系统的能量变化：
$$\Delta E = -\Delta t \sum_p \mathbf{v}_p \cdot \nabla U - \epsilon_{num}$$

**2. 数值稳定性分析**

线性稳定性分析给出增长因子：
$$|G| = \left|1 + \Delta t \lambda \right|$$

对于PIC：$|G_{PIC}| < 1$（无条件稳定）
对于FLIP：$|G_{FLIP}| = 1$（中性稳定）
对于APIC：$|G_{APIC}| \leq 1$（条件稳定）

**3. 非线性稳定性**

Lyapunov函数方法：
$$V = \sum_p m_p |\mathbf{v}_p|^2 + 2U$$

如果 $\dot{V} \leq 0$，系统稳定。

**4. 长时间行为**

考虑数值耗散率：
$$\frac{dE}{dt} = -\gamma E$$

不同方法的耗散系数：
- PIC：$\gamma_{PIC} \approx \frac{h^2}{\Delta t}$
- FLIP：$\gamma_{FLIP} \approx 0$
- APIC：$\gamma_{APIC} \approx \frac{h^3}{\Delta t}$

### 6.4.4 改进策略与误差控制

**1. 高阶核函数**

使用高阶B样条减少插值误差：
$$\epsilon_{interp} = O(h^{p+1})$$

其中 $p$ 是样条阶数。

**2. 动量修正技术**

后处理步骤确保精确守恒：
$$\mathbf{v}_p^{corr} = \mathbf{v}_p + \frac{\Delta \mathbf{P}}{M_{total}}$$

其中 $\Delta \mathbf{P} = \mathbf{P}_{target} - \mathbf{P}_{current}$。

**3. 自适应时间步长**

基于局部CFL数：
$$\Delta t = \min\left(\Delta t_{CFL}, \Delta t_{stability}\right)$$

$$\Delta t_{CFL} = C \cdot \frac{h}{\max_p |\mathbf{v}_p|}$$
$$\Delta t_{stability} = \sqrt{\frac{h}{|\mathbf{a}|_{max}}}$$

**4. 多尺度方法**

结合不同分辨率：
- 粗网格：全局压力求解
- 细网格：局部细节捕捉
- 自适应粒子：高梯度区域

**5. 误差估计与控制**

后验误差估计：
$$\eta = \|\mathbf{u}^{n+1} - \mathbf{u}^{n+1/2}\|$$

自适应策略：
- 如果 $\eta > \eta_{max}$：减小时间步长
- 如果 $\eta < \eta_{min}$：增大时间步长

**6. 守恒量监测**

实时监测关键守恒量：
```
质量误差: |M - M_0|/M_0 < 10^{-10}
动量误差: |P - P_0|/|P_0| < 10^{-8}
能量误差: |E - E_0|/E_0 < 10^{-6}
```

### 本章小结

### 练习题

### 常见陷阱与错误

### 最佳实践检查清单