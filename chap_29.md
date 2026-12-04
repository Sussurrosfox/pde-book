# 第 29 章：随机偏微分方程（SPDEs）与奇异重整化——涨落场、KPZ 界面生长与正则性结构

> **本章核心立意**：在前二十八章的宏大画卷中，无论是热传导、激波演化、几何曲率流还是动理学碰撞，控制方程本身始终是**确定性的（Deterministic）**——即便微观分子存在热运动（如第 6 章布朗扩散与第 28 章 Boltzmann 方程），我们也早已通过系综平均将微观无规性抹平为光滑的粘性或扩散系数。然而，在介观生物物理（如细胞质热浴中剧烈扭动的 DNA 聚合物长链）、非平衡态统计物理（如纸张燃烧火线、细菌菌落扩张与晶体气相沉积界面）以及临界点量子/统计场论（如三维铁磁体居里点临界涨落）中，**微观热涨落或量子真空涨落绝没有在宏观尺度上自我抵消，而是作为永不停歇的随机驱动源直接跨尺度塑造着场的几何形貌！**
>
> 一旦将时空高斯白噪声 $\xi(x,t)$ 直接注入非线性偏微分方程，古典微积分与第 10 章建立的 Laurent Schwartz 广义函数大厦将正面迎击一场惊心动魄的数学风暴：白噪声在时空每一点都剧烈跳变，其粗糙度是如此恶劣，以至于方程的解往往不再是可微函数、甚至不再是逐点有定义的普通函数，而退化为正负无穷高频振荡的**负阶广义分布**。此时，非线性项（如斜率平方 $(\partial_x h)^2$ 或三次自相互作用 $u^3$）沦为“奇异分布逐点自乘”的禁忌操作，紫外发散（Ultraviolet Divergence）瞬间引爆整个方程。本章将带领读者从优雅的 Itô 二阶曲率漂移与 Feynman–Kac 随机路径积分出发，亲历 Kardar–Parisi–Zhang（KPZ）生长界面的无穷大重整化奇迹，最终登顶 21 世纪偏微分方程分析的巅峰之作——**Martin Hairer（2014 年菲尔兹奖）正则性结构（Regularity Structures）理论**，见证人类如何用噪声自身生长出的“随机分形树”替代光滑泰勒多项式，在处处不可微的分形荒原上重建微积分！

---

### 符号与前置约定声明

为严格遵守全书全局符号契约并兼顾随机偏微分方程（SPDEs）领域的国际通行习惯，本章作如下统一声明：
1. **空间维数与坐标**：遵照《全书创作宪章》§0.2 规定，本章物理空间维数统一记为 $d \ge 1$，空间点记为 $x = (x_1, \dots, x_d) \in \mathbb{R}^d$（或有界开区域 $\Omega \subset \mathbb{R}^d$，边界单位外法向记为粗体 $\boldsymbol{\nu}$），时空点简记为 $z = (x, t) \in \mathbb{R}^d \times \mathbb{R}$。注意区分边界单位外法向量 $\boldsymbol{\nu}$ 与 KPZ 方程中的标量表面张力粘性系数 $\nu > 0$。
2. **概率空间与期望**：为避免与物理空间开区域 $\Omega \subset \mathbb{R}^d$ 产生符号碰撞，完备带流概率样本空间统一记为 $(\Sigma_{\mathbb{P}}, \mathcal{F}, (\mathcal{F}_t)_{t \ge 0}, \mathbb{P})$，样本点记为 $\omega \in \Sigma_{\mathbb{P}}$，数学期望记为 $\mathbb{E}[\,\cdot\,]$。
3. **傅里叶频率变量**：因 $\xi(x,t)$ 在本章专指时空高斯白噪声随机场，对空间变量作傅里叶变换时，频率波矢统一改记为 $k \in \mathbb{R}^d$，变换系数严格保持全书唯一约定：$\hat{u}(k) = \mathcal{F}u(k) = \int_{\mathbb{R}^d} e^{-i k\cdot x} u(x)\,dx$，逆变换 $u(x) = \frac{1}{(2\pi)^d}\int_{\mathbb{R}^d} e^{i k\cdot x}\hat{u}(k)\,dk$。
4. **微分算子**：空间拉普拉斯算子 $\Delta u = \sum_{i=1}^d \partial_{x_i}^2 u$，空间 Hessian 矩阵记为 $D^2 u = (\partial_{x_i x_j}^2 u)_{1\le i,j\le d}$，多重指标实偏导数记为 $\partial^\alpha = \partial_{x_1}^{\alpha_1}\cdots\partial_{x_d}^{\alpha_d}$。本章前置依赖第 6 章（热核与布朗扩散）、第 10 章（广义函数与 Littlewood–Paley 分解）、第 11 章（Sobolev 与 Hölder 标度嵌入）及第 15 章（Hamilton–Jacobi 方程与 Hopf–Lax/Cole–Hopf 机制），并为第 32 章（生成式扩散大模型逆向随机 PDE）奠定随机分析根基。

---

## 29.1 抛物 PDE 与随机微分方程的镜像对称：Itô 公式与 Feynman–Kac 路径积分

### 29.1.1 物理现场与几何发问：为什么随机轨道上的链式法则多出一项曲率？

1827 年，植物学家罗伯特·布朗（Robert Brown）在显微镜下观察悬浮于水滴中的花粉微粒，看到它们永不疲倦地做着折线状无规则颤动；1905 年，爱因斯坦（Albert Einstein）在第 6 章 `§6.1`（从醉汉漫步到连续扩散）所揭示的历史性论文中指出，这种微观颤动源于周围每秒高达 $10^{14}$ 次的液体水分子热碰撞，并由此导出了宏观粒子数密度的扩散热方程。到了 1908 年，朗之万（Paul Langevin）提出了一个更直接的力学视角：与其只追踪宏观概率云的平滑铺展，不如直接为**单颗悬浮胶体微粒**的位置 $X_t \in \mathbb{R}^d$ 写下牛顿/过阻尼运动方程！

设微粒在确定性外力漂移速度场 $\mathbf{b}(x,t)$（如重力沉降、光镊势阱恢复力或剪切流场）中运动，同时不断遭受热浴分子的无规撞击脉冲。在无穷小时间步 $dt$ 内，微粒的位移可写为**随机微分方程（Stochastic Differential Equation, SDE）**：

$$
dX_t = \mathbf{b}(X_t, t)\,dt + \boldsymbol{\sigma}(X_t, t)\,dW_t, \qquad X_0 = x \in \mathbb{R}^d, \tag{29.1}
$$

其中 $\boldsymbol{\sigma}(x,t) \in \mathbb{R}^{d \times m}$ 为扩散强度矩阵，$W_t = (W_t^{(1)}, \dots, W_t^{(m)})^\top$ 是标准 $m$ 维**布朗运动（Wiener 过程）**：它从 $W_0 = \mathbf{0}$ 出发，轨道关于时间连续，且在任意互不重叠的时间区间上具有相互独立的零均值高斯增量

$$
W_t - W_s \sim \mathcal{N}\big(\mathbf{0},\, (t - s)\mathbf{I}_m\big) \qquad (0 \le s < t). \tag{29.2}
$$

现在，几何与分析的核心矛盾轰然浮现：假设我们在空间中布置了一个光滑温度场或势能观测探针 $f(x)$（$f \in C^2(\mathbb{R}^d)$），当微粒沿着随机轨迹 $t \mapsto X_t$ 穿梭时，探针读数 $f(X_t)$ 随时间如何变化？

如果 $t \mapsto X_t$ 是一条经典的 $C^1$ 光滑力学轨道，其微元弧长满足线性标度 $|\Delta X_t| \sim \Delta t$；在局部泰勒展开

$$
f(X_{t+\Delta t}) - f(X_t) = \nabla f(X_t)\cdot \Delta X_t + \frac{1}{2} \Delta X_t^\top D^2 f(X_t)\,\Delta X_t + o(|\Delta X_t|^2)
$$

中，二阶 Hessian 项的量级为 $O((\Delta t)^2)$，在除以 $\Delta t$ 取极限 $\Delta t \downarrow 0$ 时毫不留情地归零，从而给出古典微积分的基石——一阶链式法则 $df(X_t) = \nabla f(X_t)\cdot dX_t$。

然而，请审视高斯增量分布 $(29.2)$！方差等于 $t - s$ 意味着标准差——即布朗粒子在 $\Delta t$ 时间内跨出的**典型步长**——精确遵循第 6 章 `§6.1` 的**抛物标度律**：

$$
|\Delta W_t| = |W_{t+\Delta t} - W_t| \asymp \sqrt{\Delta t} \gg \Delta t \qquad (\Delta t \downarrow 0)! \tag{29.3}
$$

这一幂次为 $1/2$ 的抛物缩放彻底改写了无穷小阶数的等级秩序：
1. **处处不可微的分形锯齿**：差商 $\frac{|\Delta W_t|}{\Delta t} \asymp (\Delta t)^{-1/2} \to +\infty$，说明布朗轨道以概率 $1$ 在**每一个时刻都不可微**，它在有限时间内的总弧长（一阶总变差）恒为无穷大！其时间 Hölder 光滑度停留在临界线下方 $C^{0, \frac{1}{2}-\varepsilon}$（任意 $\varepsilon > 0$）。
2. **二阶泰勒项晋升为一阶主项**：由于 $|\Delta X_t| \asymp |\Delta W_t| \asymp \sqrt{\Delta t}$，泰勒展开中的**二阶二次型项 $\frac{1}{2}\Delta X_t^\top D^2 f(X_t)\,\Delta X_t$ 的量级恰恰是 $(\sqrt{\Delta t})^2 = \Delta t$**——它与时间一阶项 $dt$ 平起平坐，绝不能作为高阶无穷小丢弃！

> **【几何透视：凹面抖动生升力——Itô 二阶曲率漂移的物理图像】**
> 为什么无偏对称的随机抖动会凭空生出一项确定性的漂移？想象一颗布朗微粒站在开口向上的抛物线碗底 $f(x) = x^2$（即原点 $x_0 = 0$，一阶切斜率 $f'(0) = 0$，但二阶曲率 $f''(0) = 2 > 0$）。在下一瞬间 $\Delta t$，水分子以完全相等的 $1/2$ 概率把微粒向左推 $-\sqrt{\Delta t}$ 或向右推 $+\sqrt{\Delta t}$。在水平坐标上，微粒的平均位置依然纹丝不动 $\mathbb{E}[\Delta X] = 0$；但在碗的高度函数 $f(X)$ 上，无论向左还是向右迈步，抛物面都在向上弯曲翘起，使得新高度恒为 $f(\pm\sqrt{\Delta t}) = +\Delta t > 0$！换言之，**光滑曲面在微小放大镜下会变平（切平面近似有效），但布朗分形锯齿轨道往返扫描得太宽（$\sim \sqrt{\Delta t}$），直接探测到了底座流形的二阶外蕴曲率 $D^2 f$**，从而将各向同性的零均值随机涨落整流（Rectify）为正比于拉普拉斯曲率 $\Delta f$ 的单向净漂移！

---

### 29.1.2 二次变差刚性与多维 Itô 公式的透明证明

为了将上述量纲标度直觉铸造为无懈可击的严格定理，日本数学家伊藤清（Kiyosi Itô，1944）洞察到：虽然随机增量 $\Delta W_t$ 本身是随机振荡的，但它的平方在细分区间上累加时，借助大数定律与四阶高斯矩收缩，竟会**确定性地退化**为时间长度 $t$！

**引理 29.1（布朗运动的二次变差刚性）** 设 $W_t = (W_t^{(1)}, \dots, W_t^{(m)})^\top$ 为 $(\Sigma_{\mathbb{P}}, \mathcal{F}, \mathbb{P})$ 上的标准 $m$ 维布朗运动。给定有限时间区间 $[0, t]$ 上的任一分划列 $\Pi_N = \{0 = t_0 < t_1 < \dots < t_N = t\}$，记最大步长 $|\Pi_N| := \max_{0\le k < N} (t_{k+1} - t_k)$ 及增量 $\Delta W_k^{(i)} := W_{t_{k+1}}^{(i)} - W_{t_k}^{(i)}$。当 $|\Pi_N| \to 0$ 时，在均方空间 $L^2(\Sigma_{\mathbb{P}}, \mathbb{P})$ 中成立精确极限：

$$
\lim_{|\Pi_N| \to 0} \sum_{k=0}^{N-1} \Delta W_k^{(i)} \Delta W_k^{(j)} = \delta_{ij}\, t \qquad (1 \le i, j \le m), \tag{29.4}
$$

其中 $\delta_{ij}$ 为 Kronecker 符号。这便是随机微积分核心代数法则 $dW_t^{(i)}\,dW_t^{(j)} = \delta_{ij}\,dt$ 的严格积分涵义。

**【证明标度直觉】** 每一小步上随机变量 $Z_k = (\Delta W_k^{(i)})^2 - \Delta t_k$ 的均值为零，而由于 $\Delta W_k^{(i)} \sim \sqrt{\Delta t_k}\,\mathcal{N}(0,1)$，其方差量级为 $(\Delta t_k)^2$。因为不同时间步增量相互独立，总和的方差等于各步方差之和 $\sum_k (\Delta t_k)^2 \le |\Pi_N| \sum_k \Delta t_k = |\Pi_N| t \to 0$——步长平方和比步长一次和快整整一阶归零，彻底掐灭了宏观涨落！

**证明**：记 $\Delta t_k = t_{k+1} - t_k$。首先考察对角情形 $i = j$。令 $Y_k = (\Delta W_k^{(i)})^2 - \Delta t_k$。由 $(29.2)$ 知 $\Delta W_k^{(i)} = \sqrt{\Delta t_k}\,\zeta_k$，其中 $\{\zeta_k\}_{k=0}^{N-1}$ 为独立同分布的标准正态随机变量列 $\zeta_k \sim \mathcal{N}(0,1)$。因 $\mathbb{E}[\zeta_k^2] = 1$ 且正态四阶矩 $\mathbb{E}[\zeta_k^4] = 3$，故 $\mathbb{E}[Y_k] = 0$，且单步方差为

$$
\mathbb{E}[Y_k^2] = (\Delta t_k)^2 \mathbb{E}\big[(\zeta_k^2 - 1)^2\big] = (\Delta t_k)^2 \big(\mathbb{E}[\zeta_k^4] - 2\mathbb{E}[\zeta_k^2] + 1\big) = 2(\Delta t_k)^2.
$$

由独立增量性，当 $k \neq \ell$ 时 $\mathbb{E}[Y_k Y_\ell] = \mathbb{E}[Y_k]\mathbb{E}[Y_\ell] = 0$。于是总误差的 $L^2(\mathbb{P})$ 范数平方精确等于

$$
\mathbb{E}\left[\left|\sum_{k=0}^{N-1} (\Delta W_k^{(i)})^2 - t\right|^2\right] = \mathbb{E}\left[\left(\sum_{k=0}^{N-1} Y_k\right)^2\right] = \sum_{k=0}^{N-1} \mathbb{E}[Y_k^2] = 2\sum_{k=0}^{N-1} (\Delta t_k)^2 \le 2|\Pi_N|\sum_{k=0}^{N-1} \Delta t_k = 2 t |\Pi_N| \xrightarrow{|\Pi_N|\to 0} 0.
$$

其次考察非对角情形 $i \neq j$。此时 $\Delta W_k^{(i)}$ 与 $\Delta W_k^{(j)}$ 为相互独立的零均值正态增量，令 $Z_k = \Delta W_k^{(i)}\Delta W_k^{(j)}$，则 $\mathbb{E}[Z_k] = 0$，且两两正交 $\mathbb{E}[Z_k Z_\ell] = 0$（$k \neq \ell$），单步方差为 $\mathbb{E}[Z_k^2] = \mathbb{E}[(\Delta W_k^{(i)})^2]\mathbb{E}[(\Delta W_k^{(j)})^2] = (\Delta t_k)^2$。同理可得 $\mathbb{E}\big[|\sum_{k=0}^{N-1} \Delta W_k^{(i)}\Delta W_k^{(j)}|^2\big] = \sum_{k=0}^{N-1} (\Delta t_k)^2 \le t |\Pi_N| \to 0$。证毕。 $\blacksquare$

在给出多维 Itô 公式之前，我们需要明确随机积分 $\int_0^t \mathbf{H}_s \cdot dW_s$ 的**左端点非预期性（Itô 适应约定）**：对于适应于信息流 $(\mathcal{F}_s)_{s\ge 0}$（即在时刻 $s$ 只依赖过去及当前历史，不偷看未来布朗运动增量）且满足 $\mathbb{E}\int_0^T |\mathbf{H}_s|^2\,ds < \infty$ 的过程 $\mathbf{H}_s$，Itô 随机积分定义为左端点黎曼和在 $L^2(\Sigma_{\mathbb{P}}, \mathbb{P})$ 中的极限：

$$
\int_0^t \mathbf{H}_s \cdot dW_s := \lim_{|\Pi_N| \to 0} \sum_{k=0}^{N-1} \mathbf{H}_{t_k} \cdot (W_{t_{k+1}} - W_{t_k}). \tag{29.5}
$$

为什么必须用**左端点** $t_k$？因为 $\mathbf{H}_{t_k}$ 仅由 $[0, t_k]$ 的历史决定，它与未来一步增量 $\Delta W_k = W_{t_{k+1}} - W_{t_k}$ 在统计上相互独立！这直接赋予 Itô 随机积分两条黄金分析性质：
- **零期望鞅性质（Martingale Property）**：$\mathbb{E}\left[\int_0^t \mathbf{H}_s \cdot dW_s\right] = 0$（公平博弈在平均意义下不赚不赔）；
- **Itô 等距恒等式（Itô Isometry）**：$\mathbb{E}\left[\left|\int_0^t \mathbf{H}_s \cdot dW_s\right|^2\right] = \mathbb{E}\left[\int_0^t |\mathbf{H}_s|^2\,ds\right]$（随机积分的方差精确等于被积函数模平方的时间积分，宛如概率空间上的 Plancherel 定理！）。

凭借引理 29.1 与左端点约定，随机微积分的核心引擎便水到渠成。

**定理 29.1（多维 Itô 公式——二阶曲率漂移法则）** 设随机过程 $X_t \in \mathbb{R}^d$ 满足 Itô 随机微分方程 $(29.1)$（即积分形式 $X_t = x + \int_0^t \mathbf{b}(X_s, s)\,ds + \int_0^t \boldsymbol{\sigma}(X_s, s)\,dW_s$，系数连续适应且局部有界），并记对称半正定扩散张量矩阵为

$$
\mathbf{A}(x, t) = \big(a_{ij}(x,t)\big)_{1\le i,j\le d} := \boldsymbol{\sigma}(x,t)\boldsymbol{\sigma}(x,t)^\top, \qquad a_{ij} = \sum_{r=1}^m \sigma_{ir}\sigma_{jr}. \tag{29.6}
$$

则对任意光滑测试函数 $f \in C^{2,1}(\mathbb{R}^d \times [0, T])$，复合过程 $f(X_t, t)$ 几乎必然满足如下随机微分恒等式：

$$
df(X_t, t) = \left(\partial_t f(X_t, t) + \mathbf{b}(X_t, t)\cdot \nabla f(X_t, t) + \frac{1}{2}\operatorname{tr}\big[\mathbf{A}(X_t, t) D^2 f(X_t, t)\big]\right) dt + \nabla f(X_t, t)^\top \boldsymbol{\sigma}(X_t, t)\,dW_t. \tag{29.7}
$$

特别地，当 $\mathbf{b} \equiv \mathbf{0}$ 且 $\boldsymbol{\sigma} = \sigma \mathbf{I}_d$（各向同性常扩散强度）时，$(29.7)$ 化简为极富几何美感的曲率修正形式：

$$
df(X_t, t) = \left(\partial_t f + \frac{1}{2}\sigma^2 \Delta f\right)(X_t, t)\,dt + \sigma \nabla f(X_t, t)\cdot dW_t.
$$

**【证明几何策略】** 将 $[0,t]$ 切分为细小网格 $\Pi_N$，把总增量 $f(X_t, t) - f(X_0, 0)$ 写成逐段伸缩和（Telescoping Sum），在每小段 $[t_k, t_{k+1}]$ 上对空间变量展开到**二阶**、对时间变量展开到**一阶**。依据抛物幂次表：$|\Delta t_k| \sim \delta$，$|\Delta W_k| \sim \delta^{1/2}$，所有量级为 $\delta^{3/2}$（如 $\Delta t_k \Delta W_k$ 或 $|\Delta W_k|^3$）及 $\delta^2$ 的交叉高阶项在累加 $N \sim \delta^{-1}$ 项后均以 $\delta^{1/2} \to 0$ 湮灭；唯独二阶空间 Hessian 项 $\frac{1}{2}\sum_{i,j} \partial_{x_i x_j}^2 f \Delta X_k^{(i)}\Delta X_k^{(j)}$ 被引理 29.1 的二次变差刚性压缩为确定性黎曼和 $\frac{1}{2}\sum_{i,j} a_{ij}\partial_{x_i x_j}^2 f \Delta t_k$！

**证明**（核心主干）：利用局部化停时截断 $\tau_R = \inf\{s \ge 0 : |X_s| \ge R\}$，不妨设 $f$ 紧支且 $\mathbf{b}, \boldsymbol{\sigma}$ 一致有界连续；再由分段逼近，可先对阶梯常值适应系数证明再取极限。在分划 $\Pi_N$ 上，记 $\Delta X_k = X_{t_{k+1}} - X_{t_k} = \mathbf{b}_k \Delta t_k + \boldsymbol{\sigma}_k \Delta W_k$（左端点近似误差在 $L^2$ 中为高阶小量）。由多元泰勒公式：

$$
\begin{aligned}
f(X_{t_{k+1}}, t_{k+1}) - f(X_{t_k}, t_k) &= \partial_t f(X_{t_k}, t_k)\Delta t_k + \nabla f(X_{t_k}, t_k)\cdot \Delta X_k \\
&\quad + \frac{1}{2} \sum_{i,j=1}^d \partial_{x_i x_j}^2 f(X_{t_k}, t_k)\,\Delta X_k^{(i)}\Delta X_k^{(j)} + R_k,
\end{aligned}
$$

其中余项满足 $|R_k| \le \omega_f(|\Delta X_k| + \Delta t_k)\big(|\Delta X_k|^2 + \Delta t_k\big)$，$\omega_f(\cdot)$ 为 $D^2 f$ 与 $\partial_t f$ 的一致连续模。
展开二次乘积 $\Delta X_k^{(i)}\Delta X_k^{(j)} = (\boldsymbol{\sigma}_k \Delta W_k)^{(i)}(\boldsymbol{\sigma}_k \Delta W_k)^{(j)} + O(\Delta t_k |\Delta W_k| + (\Delta t_k)^2)$。将前一项写开：

$$
\sum_{r,s=1}^m \sigma_{ir}(X_{t_k}, t_k)\sigma_{js}(X_{t_k}, t_k)\,\Delta W_k^{(r)}\Delta W_k^{(s)} = a_{ij}(X_{t_k}, t_k)\Delta t_k + \sum_{r,s=1}^m \sigma_{ir}\sigma_{js}\big(\Delta W_k^{(r)}\Delta W_k^{(s)} - \delta_{rs}\Delta t_k\big).
$$

对 $k = 0, \dots, N-1$ 求和：
1. 第一项确定性部分 $\frac{1}{2}\sum_{k=0}^{N-1} \sum_{i,j=1}^d a_{ij}(X_{t_k}, t_k)\partial_{x_i x_j}^2 f(X_{t_k}, t_k)\Delta t_k$ 按连续函数黎曼积分收敛于 $\frac{1}{2}\int_0^t \operatorname{tr}[\mathbf{A} D^2 f](X_s, s)\,ds$；
2. 第二项波动残差记为 $\sum_{k=0}^{N-1} \eta_k$，因左端点系数关于 $\mathcal{F}_{t_k}$ 可测且与零均值独立项 $(\Delta W_k^{(r)}\Delta W_k^{(s)} - \delta_{rs}\Delta t_k)$ 独立，各项两两正交，如同引理 29.1 的证明，其 $L^2(\mathbb{P})$ 范数平方受控于 $C \sum_k (\Delta t_k)^2 \le C t |\Pi_N| \to 0$；
3. 对一阶随机项 $\sum_{k=0}^{N-1} \nabla f(X_{t_k}, t_k)^\top \boldsymbol{\sigma}_k \Delta W_k$，由定义 $(29.5)$ 在 $L^2(\mathbb{P})$ 中收敛于 Itô 积分 $\int_0^t \nabla f(X_s, s)^\top \boldsymbol{\sigma}(X_s, s)\,dW_s$；
4. 余项之和 $\sum_{k=0}^{N-1} |R_k|$ 因轨道连续使 $\max_k \omega_f(|\Delta X_k| + \Delta t_k) \to 0$，乘以有界二次变差和 $\sum_k |\Delta X_k|^2 \to \int_0^t \operatorname{tr}\mathbf{A}\,ds < \infty$，故依概率收敛于零。合并各项即得 $(29.7)$ 的积分形式。 $\blacksquare$

> **【几何补充：Itô 鞅性 vs Stratonovich 流形坐标不变性】**
> 敏锐的读者或许会问：既然 $(29.7)$ 中含有二阶偏导数 $D^2 f$，如果我们在弯曲黎曼流形 $(M, g)$ 上做非线性坐标变换，Hessian 矩阵并不像一阶张量那样协变变换，难道随机微分方程依赖人为选取的坐标系吗？
> 答案直指离散采样的几何选点！如果在 $(29.5)$ 中不用左端点 $t_k$，而改用**时间中点平均值** $\frac{1}{2}\big(\mathbf{H}_{t_k} + \mathbf{H}_{t_{k+1}}\big)\cdot \Delta W_k$，就得到了 **Stratonovich 随机积分**（记为 $\int_0^t \mathbf{H}_s \circ dW_s$）。因为 $\mathbf{H}_{t_{k+1}} - \mathbf{H}_{t_k}$ 自身含有 $\Delta W_k$ 分量，它与后面的 $\Delta W_k$ 相乘恰好吞并了 $\frac{1}{2}(\Delta W_k)^2 = \frac{1}{2}\Delta t_k$ 的曲率项，使得 Stratonovich 微积分**完全恢复古典一阶链式法则** $df(X_t) = \nabla f(X_t)\cdot \circ dX_t$，因而在微分流形上天然具有无坐标依赖性！代价则是中点“偷看了半步未来”，破坏了零期望鞅性质。这一“中点平滑极限（类 Stratonovich）转为左端点奇异极限（Itô）时凭空跳出二阶漂移项”的现象，正是我们在 `§29.3` 遭遇 KPZ 无穷大重整化常数的直接先声！

![图 29.1：布朗轨道二次变差与二阶 Itô 曲率漂移的几何起源](./img/fig_29_1.png)

*图 29.1：布朗轨道二次变差刚性与二阶 Itô 曲率漂移的几何起源。(a) 光滑力学轨道在抛物局部放大镜下退化为一阶切线段（$|\Delta x| \sim \Delta t$），而布朗运动遵循抛物标度 $|\Delta W_t| \asymp \sqrt{\Delta t}$，在放大后保持处处不可微的分形锯齿自相似性，其累加二次变差 $\sum (\Delta W_k)^2$ 确定性收敛于时间长度 $t$；(b) 微粒在正曲率凸函数曲面 $f(x)$ 上做对称零均值随机跳动时，曲面上翘效应使左右两落点连线弦的中点严格高于切平面，将水平热涨落整流为正比于二阶曲率 $\frac{1}{2}\sigma^2\Delta f(x_0)\,\Delta t$ 的确定性向上漂移。*

---

### 29.1.3 Kolmogorov 前后向对偶方程与 Feynman–Kac 随机路径积分

Itô 公式 $(29.7)$ 架起了一座连通**微观单粒子随机轨道**与**宏观确定性抛物偏微分方程**的双向金桥。观察 $(29.7)$ 右端 $dt$ 括号内的空间二阶椭圆微分算子，我们将其提取出来，定义为扩散过程 $X_t$ 的**无穷小生成元（Infinitesimal Generator）**（为简洁计，以下设自治系数 $\mathbf{b}(x), \boldsymbol{\sigma}(x)$ 光滑且一致椭圆）：

$$
\mathcal{L} u(x) := \frac{1}{2}\sum_{i,j=1}^d a_{ij}(x)\,\partial_{x_i x_j}^2 u(x) + \sum_{i=1}^d b_i(x)\,\partial_{x_i} u(x) = \frac{1}{2}\operatorname{tr}\big[\mathbf{A}(x) D^2 u(x)\big] + \mathbf{b}(x)\cdot \nabla u(x). \tag{29.8}
$$

在物理学与现代分析中，追踪一个随机演化系统有两种截然对偶的几何视角（恰如量子力学中的海森堡绘景与薛定谔绘景，或微分几何中切映射对函数的拉回 Pullback 与对测度的推前 Pushforward）：

**命题 29.1（Kolmogorov 后向方程与前向 Fokker–Planck 方程的对偶性）** 设光滑系数扩散过程 $X_t^x$ 从初值 $X_0^x = x \in \mathbb{R}^d$ 出发满足 $(29.1)$，$\mathbf{A} = \boldsymbol{\sigma}\boldsymbol{\sigma}^\top$ 一致正定且系数具适当增长界。
1. **后向观测视角（Kolmogorov Backward / Cauchy 演化方程）**：给定终端测试观测函数 $u_0 \in C_b^2(\mathbb{R}^d)$，定义从 $x$ 出发经过时间 $t$ 后的期望读数 $u(x, t) := \mathbb{E}[u_0(X_t^x)]$。则 $u(x,t)$ 满足抛物初值问题：

   $$
   \partial_t u(x, t) = \mathcal{L} u(x, t), \qquad u(x, 0) = u_0(x).
   $$

   （注：若固定终值时刻 $T$ 令初发时刻 $s \in [0, T]$ 倒退变化，记 $v(x,s) = \mathbb{E}[u_0(X_T) \mid X_s = x]$，则满足终端值后向方程 $\partial_s v + \mathcal{L} v = 0,\ v(x,T) = u_0(x)$，与第 15 章 `§15.1` Bellman 动态规划方程同构！）
2. **前向密度视角（Kolmogorov Forward / Fokker–Planck 方程）**：假设初值 $X_0$ 服从光滑概率密度 $\rho_0(x)$，记时刻 $t > 0$ 时粒子位置 $X_t$ 的空间概率密度为 $\rho(x, t)$。则 $\rho(x,t)$ 满足 $L^2(\mathbb{R}^d)$ 形式伴随算子 $\mathcal{L}^*$ 驱动的散度型守恒演化方程：

   $$
   \partial_t \rho(x, t) = \mathcal{L}^* \rho(x, t) := \frac{1}{2}\sum_{i,j=1}^d \partial_{x_i x_j}^2 \big(a_{ij}(x)\rho(x,t)\big) - \nabla\cdot \big(\mathbf{b}(x)\rho(x,t)\big), \qquad \rho(x, 0) = \rho_0(x).
   $$

**证明透视**：两者互为精确的泛函对偶！一方面，对固定 $T > 0$，将 Itô 公式 $(29.7)$ 应用于时间反转复合函数 $g(X_s^x, s) := u(X_s^x, T - s)$（其中 $u$ 为满足 $\partial_t u = \mathcal{L}u$ 的光滑有界解）：由于 $\partial_s g(y,s) = -(\partial_t u)(y, T-s)$，代入 $(29.7)$ 立即发现 $dt$ 漂移项精确相消：$dg(X_s^x, s) = (-\partial_t u + \mathcal{L}u)(X_s^x, T-s)\,ds + \nabla u^\top \boldsymbol{\sigma}\,dW_s = \nabla u^\top \boldsymbol{\sigma}\,dW_s$！在 $[0, T]$ 上积分并取期望，利用 Itô 随机积分零期望鞅性质即得 $\mathbb{E}[u_0(X_T^x)] - u(x, T) = \mathbb{E}[g(X_T^x, T) - g(X_0^x, 0)] = 0$，从而 $u(x,T) = \mathbb{E}[u_0(X_T^x)]$。
另一方面，根据概率期望的定义，对任意紧支光滑探针 $\varphi \in C_c^\infty(\mathbb{R}^d)$，恒有对偶配对关系 $\int_{\mathbb{R}^d} \varphi(x)\rho(x,t)\,dx = \mathbb{E}[\varphi(X_t)] = \int_{\mathbb{R}^d} \mathbb{E}[\varphi(X_t^x)] \rho_0(x)\,dx$。对 $t$ 求导并在 $t=0$ 处利用第一部分结论及两次分部积分（外法向边界项因 $\varphi$ 紧支归零）：

$$
\int_{\mathbb{R}^d} \varphi(x)\,\partial_t \rho(x,t)\,dx = \int_{\mathbb{R}^d} (\mathcal{L}\varphi)(x)\,\rho(x,t)\,dx = \int_{\mathbb{R}^d} \varphi(x)\,(\mathcal{L}^*\rho)(x,t)\,dx.
$$

由测试探针 $\varphi$ 的任意性（第 10 章 `§10.1` 分布相等原理），前向 Fokker–Planck 方程立证！读者不妨将此式与第 27 章 `§27.3`（Otto 微积分与 Fokker–Planck 熵梯度流）对照：当 $\mathbf{A} = 2\mathbf{I}_d$ 且漂移源于势能梯度 $\mathbf{b} = -\nabla V$ 时，$\partial_t \rho = \Delta\rho + \nabla\cdot(\rho\nabla V)$ 正是自由能在 Wasserstein 概率流形 $(\mathcal{P}_2, W_2)$ 上的最速下降流；而在第 32 章 `§32.2`（Anderson 逆向方程与概率流 ODE）中，我们将再次利用这一 Fokker–Planck 方程实现从纯白噪声生成逼真图像的时空逆转！ $\blacksquare$

如果抛物方程中除了输运与扩散，还包含**零阶反应吸收/势阱乘法项** $-V(x)u$（例如中子在核反应堆裂变/吸收介质中的扩散，或量子力学薛定谔方程 $i\hbar\partial_t \psi = -\frac{\hbar^2}{2m}\Delta\psi + V(x)\psi$ 经过 Wick 虚时间旋转 $t \mapsto -it$ 化成的欧氏路径积分问题），概率论还能给出精确表示吗？理查德·费曼（Richard Feynman）的物理天才直觉经马克·卡茨（Mark Kac，1949）用布朗运动严格化，诞生了数学物理史上最璀璨的明珠之一。

**定理 29.2（Feynman–Kac 随机路径积分公式）** 设势函数 $V \in C(\mathbb{R}^d)$ 下方有界（即存在常数 $M \in \mathbb{R}$ 使 $\inf_{x\in\mathbb{R}^d} V(x) \ge -M$），源项 $g \in C(\mathbb{R}^d \times [0,T])$ 且与初值 $u_0 \in C(\mathbb{R}^d)$ 满足多项式增长界 $|u_0(x)| + |g(x,t)| \lesssim 1 + |x|^p$。若 $u \in C^{2,1}(\mathbb{R}^d \times (0,T]) \cap C(\mathbb{R}^d \times [0,T])$ 是如下反应-扩散抛物方程满足多项式增长界的解：

$$
\partial_t u(x, t) = \mathcal{L} u(x, t) - V(x) u(x, t) + g(x, t), \qquad u(x, 0) = u_0(x), \tag{29.9}
$$

（最典型情形为标准虚时间薛定谔方程 $\mathcal{L} = \frac{1}{2}\Delta$，$g \equiv 0$），则对一切 $(x,t) \in \mathbb{R}^d \times [0,T]$，$u(x,t)$ 唯一由如下沿随机轨道的路径加权期望给出：

$$
u(x, t) = \mathbb{E}\left[ u_0(X_t^x) \exp\left(-\int_0^t V(X_s^x)\,ds\right) + \int_0^t g(X_s^x, t-s) \exp\left(-\int_0^s V(X_\tau^x)\,d\tau\right) ds \right], \tag{29.10}
$$

其中 $X_s^x$ 为从 $X_0^x = x$ 出发由生成元 $\mathcal{L}$ 驱动的扩散过程。

**【证明几何策略 / 物理杀灭机制】** 为什么零阶势项 $-V(x)u$ 会变成路径积分指数权重 $\exp(-\int_0^t V(X_s)\,ds)$？在物理上，当 $V(x) \ge 0$ 时，$V(x)\,ds$ 代表微粒在时刻 $s$ 经过位置 $X_s$ 时被介质吸收（湮灭）的无穷小失效率！一条历时 $t$ 的特定轨道 $\{X_s\}_{0\le s\le t}$ 幸存下来的条件概率，恰恰是无穷多个微步存活因子 $\prod_k (1 - V(X_{t_k})\Delta t_k)$ 的连乘积，取极限即为 $\exp(-\int_0^t V(X_s)\,ds)$！在代数技巧上，这完全等同于一阶常微分方程的“常数变易积分因子法”：构造带指数贴现因子的折现过程 $Y_s = e^{-\int_0^s V(X_\tau)\,d\tau} u(X_s, t-s)$，对其施用乘积法则与 Itô 公式，令漂移项精准归零！

**证明**：固定 $(x, t) \in \mathbb{R}^d \times (0, T]$。对 $s \in [0, t)$，定义适应随机过程 $I_s := \exp\left(-\int_0^s V(X_\tau^x)\,d\tau\right)$ 以及时间倒置探针 $v(y, s) := u(y, t - s)$。注意 $s \mapsto I_s$ 关于时间是经典 $C^1$ 可微轨道（其一阶变差有限，二次变差 $dI_s \cdot dW_s = 0$！），满足 $dI_s = -V(X_s^x) I_s\,ds$。因此，对乘积过程 $Y_s := I_s v(X_s^x, s)$ 应用随机分部积分与定理 29.1（Itô 公式），交叉二次变差项恒为零，得：

$$
\begin{aligned}
dY_s &= v(X_s^x, s)\,dI_s + I_s\,dv(X_s^x, s) \\
&= I_s \Big[ -V(X_s^x) u(X_s^x, t-s) - (\partial_t u)(X_s^x, t-s) + (\mathcal{L} u)(X_s^x, t-s) \Big] ds + I_s \nabla u(X_s^x, t-s)^\top \boldsymbol{\sigma}(X_s^x)\,dW_s.
\end{aligned}
$$

由于 $u$ 满足偏微分方程 $(29.9)$，方括号内的组合 $(-\partial_t u + \mathcal{L}u - V u)(X_s^x, t-s)$ 精确等于 $-g(X_s^x, t-s)$！为严谨处理 $\nabla u$ 可能无界导致随机积分仅为局部鞅的技术细节，引入逃逸球停时 $\tau_R := \inf\{s \ge 0 : |X_s^x| \ge R\}$（$R > |x|$）。在随机区间 $[0, r \wedge \tau_R]$（任意 $r < t$）上积分并取期望，有界停时截断保证了 Itô 积分期望严格为零：

$$
\mathbb{E}\big[Y_{r \wedge \tau_R}\big] - Y_0 = -\mathbb{E}\left[\int_0^{r \wedge \tau_R} I_s g(X_s^x, t-s)\,ds\right].
$$

注意到 $Y_0 = I_0 v(x, 0) = u(x, t)$。由 $V(y) \ge -M$，指数因子一致受控 $0 < I_s \le e^{Mt}$；结合扩散过程任意阶矩估计 $\mathbb{E}[\sup_{0\le s\le t}|X_s^x|^{2p}] < \infty$ 与 $u, g$ 的多项式增长界，知 $\{Y_{r \wedge \tau_R}\}_{R > 0, r < t}$ 一致可积。先后令 $R \to \infty$（故 $\tau_R \to \infty$ a.s.）及 $r \uparrow t$，由控制收敛定理得

$$
u(x, t) = \mathbb{E}\big[I_t u_0(X_t^x)\big] + \mathbb{E}\left[\int_0^t I_s g(X_s^x, t-s)\,ds\right],
$$

此即 $(29.10)$！同时该式直接证明了多项式增长类内解的唯一性。 $\blacksquare$

> **【物理洞察与反例警示：高维“维数灾难”的破壁利器 vs 无底负势阱坍缩】**
> 1. **假设破坏的几何反例**：为什么定理 29.2 要求 $V(x)$ 下方有界（或至多二次增长）？若取剧烈负势阱 $V(x) = -|x|^4$（对应反应方程 $\partial_t u = \frac{1}{2}\Delta u + |x|^4 u$ 的爆炸繁殖源），远处微粒虽然抵达 $|X_s| \gg 1$ 的高斯概率极小 $\sim \exp(-|x|^2/(2t))$，但指数奖赏因子 $\exp(+\int_0^t |X_s|^4\,ds)$ 增长得比高斯尾衰减快得多，期望积分在任意 $t > 0$ 瞬间发散为 $+\infty$（恰对应第 6 章 `§6.4` Tychonoff 超二次增长无穷远能量倒灌的随机版！）。
> 2. **破除数值计算的维数灾难（Curse of Dimensionality）**：若空间维数 $d = 100$（如含 100 支资产的一篮子金融衍生品定价或 33 电子多体量子基态问题），任何传统有限差分或有限元网格哪怕每维仅取 $10$ 个节点，总自由度也高达 $10^{100}$（超越全宇宙原子总数！）。然而 Feynman–Kac 公式 $(29.10)$ 告诉我们：若只想求特定点 $(x_0, t)$ 处的解，**连一个空间网格点都不需要划分**！只需从 $x_0$ 独立模拟 $N_{\text{MC}}$ 条布朗样本轨道求算术平均，由中心极限定理，蒙特卡洛统计误差恒以 $O(N_{\text{MC}}^{-1/2})$ 收敛——**收敛率完全独立于空间维数 $d$**！这一思想正是第 31 章深度学习求解高维 PDE（Deep BSDE 算法）的直接理论源泉。

![图 29.2：Kolmogorov 前后向对偶与 Feynman–Kac 随机路径积分机制](./img/fig_29_2.png)

*图 29.2：Kolmogorov 前后向伴随对偶与 Feynman–Kac 随机路径积分几何图像。(a) 前向 Fokker–Planck 方程 $\partial_t\rho = \mathcal{L}^*\rho$ 将初始概率密度推前平滑演化，而后向 Kolmogorov 方程 $\partial_t u = \mathcal{L}u$ 将终端观测函数沿随机流拉回求条件期望，二者关于 $L^2$ 内积严格互为伴随；(b) 在二维双峰吸收势场 $V(x)$ 中求解抛物方程 $\partial_t u = \frac{1}{2}\sigma^2\Delta u - V(x)u$ 的单点值 $u(x,t)$：从起点 $x$ 释放的布朗路径群凡闯入高势峰者均被指数因子 $I_t = \exp(-\int_0^t V(X_s)\,ds)$ 快速衰减淘汰（暗灰虚线），唯沿低势峡谷穿行抵达 $u_0$ 支集的路径保留高权重（亮金实线）主导蒙特卡洛期望。*

---

## 29.2 加性时空高斯白噪声与线性随机热方程：解到底有多粗糙？

### 29.2.1 物理锚点：热浴中的聚合物长链与气相薄膜随机沉积

在 `§29.1` 中，随机性仅作用于有限维质点坐标 $X_t \in \mathbb{R}^d$，导出的偏微分方程 $\partial_t u = \mathcal{L}u - Vu$ 本身依然是完全光滑的确定性方程。现在，让我们把目光投向真正的无穷维**随机场（Random Fields）**演化——此时微观涨落同时在空间每一点 $x$ 与时间每一刻 $t$ 独立爆发！

两个经典的实验物理原型将同一条随机偏微分方程推上了舞台中央：
1. **生物物理中的 Rouse 聚合物链（DNA 热涨落动力学）**：一根浸没在 $300\,\mathrm{K}$ 细胞液中的长链 DNA 分子，可参数化为连续弹性弦 $u(x, t)$（$x \in [0, L]$ 为链弧坐标，$u$ 为横向偏转位移）。链节间的熵弹性张力试图拉平弯曲（贡献弹性恢复力 $\kappa \partial_x^2 u$），而周围每纳米尺度上水分子的热轰击对链上不同位置、不同时刻施加了几乎毫无关联的随机冲力 $\xi(x,t)$。在过阻尼粘性极限下，DNA 构象遵循线性随机热方程！
2. **表面物理中的 Edwards–Wilkinson（EW，1982）薄膜沉积模型**：在真空镀膜腔体中，气相金属原子如细雨般随机坠落到基底平面 $x \in \mathbb{R}^d$ 上，使薄膜表面高度场 $h(x, t)$ 不断生长。一方面，原子落地时的泊松散粒涨落在宏观连续极限下表现为时空高斯白噪声 $\xi(x,t)$；另一方面，落到局部峰顶的原子倾向于借助热激活滑向邻近凹坑以降低表面积（表面扩散松弛，贡献拉普拉斯平滑项 $\nu \Delta h$）。在扣除平均匀速生长背景后，高度涨落场 $u(x,t) = h(x,t) - \bar{v}t$ 满足**加性噪声驱动的线性随机热方程**：

$$
\partial_t u(x, t) = \nu \Delta u(x, t) + \sigma \xi(x, t), \qquad (x, t) \in \mathbb{R}^d \times (0, \infty). \tag{29.11}
$$

为了看清这个看似最温顺的常系数线性方程隐藏着怎样骇人的几何面目，我们必须首先精确测量驱动源——**时空高斯白噪声 $\xi(x,t)$**——在函数空间天平上的粗糙度阶数。

---

### 29.2.2 时空高斯白噪声与抛物负阶分布空间的标度算术

在物理文献中，时空高斯白噪声常被形式地写为满足“零均值、$\delta$-函数自相关”的随机场：

$$
\mathbb{E}[\xi(x, t)] = 0, \qquad \mathbb{E}\big[\xi(x, t)\,\xi(y, s)\big] = \delta(x - y)\,\delta(t - s). \tag{29.12}
$$

这句话在逐点意义下显然是荒谬的：若令 $(y,s) = (x,t)$，单点方差将是 $\mathbb{E}[\xi(x,t)^2] = \delta(0)\delta(0) = +\infty$！然而，重温第 10 章 `§10.1`（物理测量的分辨率哲学），**没有任何物理传感器能测出单点时空脉冲，仪器读出的永远是光滑时空窗口 $\varphi(x,t)$ 下的加权平均**！一旦将 $(29.12)$ 两端同时对两个光滑探针 $\varphi, \psi \in \mathcal{S}(\mathbb{R}^{d+1})$ 积分，Dirac $\delta$ 核瞬间化为无比良定的 $L^2$ 内积：

$$
\mathbb{E}\big[\langle \xi, \varphi\rangle \langle \xi, \psi\rangle\big] = \iint_{\mathbb{R}^{d+1}\times\mathbb{R}^{d+1}} \varphi(x,t)\psi(y,s)\,\delta(x-y)\delta(t-s)\,dx\,dt\,dy\,ds = \langle \varphi, \psi\rangle_{L^2(\mathbb{R}^{d+1})}.
$$

这直接给出了严丝合缝的现代概率分析定义。

**定义 29.1（时空高斯白噪声与抛物非各向同性 Hölder–Besov 空间 $\mathcal{C}^\gamma_{\mathfrak{s}}$）**
1. **时空高斯白噪声（Spacetime White Noise）**：概率空间 $(\Sigma_{\mathbb{P}}, \mathcal{F}, \mathbb{P})$ 上的一个缓增广义函数值随机变量 $\xi : \Sigma_{\mathbb{P}} \to \mathcal{S}'(\mathbb{R}^d \times \mathbb{R})$ 称为时空高斯白噪声，若对任意有限个测试探针 $\varphi_1, \dots, \varphi_k \in \mathcal{S}(\mathbb{R}^{d+1})$，随机向量 $(\langle \xi, \varphi_1\rangle, \dots, \langle \xi, \varphi_k\rangle)$ 服从多元中心高斯分布，且协方差满足等距公理：

   $$
   \mathbb{E}\big[\langle \xi, \varphi\rangle \langle \xi, \psi\rangle\big] = \int_{\mathbb{R}}\int_{\mathbb{R}^d} \varphi(x, t)\,\psi(x, t)\,dx\,dt = \langle \varphi, \psi\rangle_{L^2(\mathbb{R}^{d+1})}. \tag{29.13}
   $$

   （由 Minlos–Bochner 定理或选定完备标准正交基 $\{e_m\}_{m=1}^\infty \subset L^2(\mathbb{R}^{d+1})$ 展开 $\xi = \sum_{m=1}^\infty \zeta_m e_m$，其中 $\zeta_m \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0,1)$，该随机分布必然存在且在 $\mathcal{S}'(\mathbb{R}^{d+1})$ 中几乎必然收敛。）
2. **抛物非各向同性度量与标度维数**：鉴于热算子 $\partial_t - \nu\Delta$ 中**一次时间求导等价于两次空间求导**，我们在时空 $\mathbb{R}^d \times \mathbb{R}$ 上赋予抛物标度权重 $\mathfrak{s} = (1, \dots, 1, 2)$（前 $d$ 个空间分量权重为 $1$，时间分量权重为 $2$）。对任意时空点 $z = (x,t),\, z' = (x', t')$ 及缩放尺度 $\delta > 0$，定义**抛物距离**与**保持 $L^1$ 积分不变的抛物重标度探针**：

   $$
   |z - z'|_{\mathfrak{s}} := |x - x'| + |t - t'|^{1/2}, \qquad \varphi_z^\delta(y, s) := \delta^{-(d+2)} \varphi\left(\frac{y - x}{\delta},\, \frac{s - t}{\delta^2}\right). \tag{29.14}
   $$

   注意归一化因子前面的幂次不再是欧氏时空维数 $d+1$，而是**抛物有效维数 $|\mathfrak{s}| := d + 2$**（因为空间占体积 $\delta^d$，时间占 $\delta^2$，乘积体积元 $dy\,ds$ 缩放为 $\delta^{d+2}$！）。
3. **负阶抛物分布空间 $\mathcal{C}^\gamma_{\mathfrak{s}}$（$\gamma < 0$）**：设 $\gamma < 0$，取整数 $r = \lceil -\gamma \rceil \ge 1$，记 $\mathcal{B}_r$ 为支集含于抛物单位球 $\{|z|_{\mathfrak{s}} \le 1\}$ 且 $\|\varphi\|_{C^r} \le 1$ 的光滑检验函数全体。称广义函数 $T \in \mathcal{D}'(\mathbb{R}^{d+1})$ 局部属于**负 $\gamma$ 阶抛物 Hölder–Besov（Zygmund）空间** $\mathcal{C}^\gamma_{\mathfrak{s}, \text{loc}}(\mathbb{R}^{d+1})$，若对任意紧集 $K \subset \mathbb{R}^{d+1}$，当测量探针分辨率 $\delta \in (0, 1]$ 缩向零时，局部响应发散速率受控于 $\delta^\gamma$：

   $$
   \|T\|_{\mathcal{C}^\gamma_{\mathfrak{s}}(K)} := \sup_{z \in K}\ \sup_{\varphi \in \mathcal{B}_r}\ \sup_{\delta \in (0, 1]} \delta^{-\gamma} \big|\langle T, \varphi_z^\delta\rangle\big| < \infty. \tag{29.15}
   $$

   （当 $\gamma \in (0, 1)$ 时，只需在 $\langle T, \varphi_z^\delta\rangle$ 中减去中心值 $T(z)\int \varphi$，$(29.15)$ 便精确还原为经典抛物 Hölder 条件 $|T(x,t) - T(x',t')| \lesssim |x-x'|^\gamma + |t-t'|^{\gamma/2}$；该定义亦与第 10 章 `§10.4` Littlewood–Paley 抛物二进分解 $\|\Delta_j^{\mathfrak{s}} T\|_{L^\infty} \lesssim 2^{-j\gamma}$ 完全等价！）

> **【几何透视：负阶正则性 $\gamma < 0$ 的显微镜读数直觉】**
> 怎样一眼看懂 $(29.15)$？把 $\varphi_z^\delta$ 想象成一台对准时空点 $z$、孔径半径为 $\delta$ 的显微镜镜头。如果被观测场 $T$ 是一个有界函数，无论镜头缩得多小，平均亮度 $|\langle T, \varphi_z^\delta\rangle|$ 都保持 $O(1)$ 有界（$\gamma = 0$）。如果 $T = \delta_0$ 是原点处的时空 Dirac 脉冲，则 $\langle \delta_0, \varphi_0^\delta\rangle = \varphi_0^\delta(0,0) = \delta^{-(d+2)}\varphi(0,0)$——每当镜头缩小一半，读数就猛增 $2^{d+2}$ 倍，故时空单点 $\delta$ 函数的抛物正则性阶数精确为 $-(d+2)$！因此，**负指数 $\gamma < 0$ 的绝对值 $|\gamma|$ 越庞大，代表该奇异分布在放大镜下正负撕裂或尖峰爆发得越凶猛！**

现在，用这把抛物标度卡尺一量，白噪声 $\xi$ 的精确恶劣度便原形毕露。

**定理 29.3（时空高斯白噪声的精确抛物负阶粗糙度）** 在任意空间维数 $d \ge 1$ 下，对任意小的 $\varepsilon > 0$，时空高斯白噪声 $\xi$ 以概率 $1$ 满足

$$
\xi \in \mathcal{C}^{-\frac{d+2}{2} - \varepsilon}_{\mathfrak{s}, \text{loc}}(\mathbb{R}^d \times \mathbb{R}), \qquad \text{但几乎必然 } \xi \notin \mathcal{C}^{-\frac{d+2}{2}}_{\mathfrak{s}, \text{loc}}(\mathbb{R}^d \times \mathbb{R}).
$$

**【证明标度直觉】** 一行心算即可看穿指数 $-\frac{d+2}{2}$ 的来历！将抛物缩放探针 $\varphi_z^\delta$ 代入等距公式 $(29.13)$，测量读数 $\langle \xi, \varphi_z^\delta\rangle$ 是一个零均值正态随机变量，其方差等于 $\|\varphi_z^\delta\|_{L^2(\mathbb{R}^{d+1})}^2$：

$$
\mathbb{E}\Big[\big|\langle \xi, \varphi_z^\delta\rangle\big|^2\Big] = \iint_{\mathbb{R}^{d+1}} \delta^{-2(d+2)} \left|\varphi\left(\frac{y-x}{\delta}, \frac{s-t}{\delta^2}\right)\right|^2 dy\,ds = \delta^{-(d+2)} \|\varphi\|_{L^2(\mathbb{R}^{d+1})}^2!
$$

方差是 $\delta^{-(d+2)}$，开平方取典型振幅（标准差），立刻弹出 $\big|\langle \xi, \varphi_z^\delta\rangle\big| \asymp \delta^{-\frac{d+2}{2}}$！至于为什么还要额外损失任意小的 $-\varepsilon$？因为定义 $(29.15)$ 要求在紧集 $K$ 上对**连续无穷多个基点 $z \in K$ 同时取上确界**——无穷多个正态变量中的罕见对数极值涨落（类似重对数律 $\sqrt{|\ln \delta|}$）迫使指数向负方向微微退让 $-\varepsilon$！

**证明**（纲要）：固定紧集 $K \subset \mathbb{R}^{d+1}$ 与任意高阶偶整数 $p \ge 1$。对任一抛物二进尺度 $\delta = 2^{-n}$（$n \in \mathbb{N}$）及二进格点网 $\Lambda_n = K \cap (2^{-n}\mathbb{Z}^d \times 2^{-2n}\mathbb{Z})$（紧集内格点总数 $\#\Lambda_n \lesssim_K 2^{n(d+2)}$），对基小波族（有限个生成母小波 $\psi \in \mathcal{B}_r$）应用高斯随机变量超压缩性（Hypercontractivity：正态变量的 $2p$ 阶矩精确正比于二阶矩的 $p$ 次方）：

$$
\mathbb{E}\Big[\big|\langle \xi, \psi_z^{2^{-n}}\rangle\big|^{2p}\Big] = (2p - 1)!! \Big(\mathbb{E}\big[|\langle \xi, \psi_z^{2^{-n}}\rangle|^2\big]\Big)^p = C_p \, 2^{np(d+2)} \|\psi\|_{L^2}^{2p}.
$$

对格点 $z \in \Lambda_n$ 与尺度 $n \ge 0$ 求和，乘以衰减权因子 $2^{-2np(\frac{d+2}{2} + \varepsilon)} = 2^{-np(d+2) - 2np\varepsilon}$：

$$
\mathbb{E}\left[ \sum_{n=0}^\infty \sum_{z \in \Lambda_n} \Big( 2^{n(\frac{d+2}{2} + \varepsilon)} \big|\langle \xi, \psi_z^{2^{-n}}\rangle\big| \Big)^{2p} \right] \lesssim_{K,p} \sum_{n=0}^\infty 2^{n(d+2)} \cdot 2^{-np(d+2) - 2np\varepsilon} \cdot 2^{np(d+2)} = \sum_{n=0}^\infty 2^{n(d + 2 - 2p\varepsilon)}.
$$

只要对给定的 $\varepsilon > 0$ 选取足够大的偶整数 $p > \frac{d+2}{2\varepsilon}$，上述几何级数的公比便严格小于 $1$，从而级数期望有限！这意味着括号内的随机级数几乎必然收敛，进而上确界几乎必然有界（此即随机场上的 Kolmogorov–Čentsov 连续性/Besov 嵌入判据）。反之，在互不相交的 $M \asymp \delta^{-(d+2)}$ 个小盒子里放入探针，得到独立同分布标准正态序列 $\zeta_1, \dots, \zeta_M$，由于 $\max_{1\le m\le M} |\zeta_m| \asymp \sqrt{2\ln M} \asymp \sqrt{|\ln \delta|} \to +\infty$（a.s.），故当 $\varepsilon = 0$ 时范数几乎必然发散。 $\blacksquare$

---

### 29.2.3 线性随机热方程的维数正则性三分法：一维锯齿曲线 vs 高维真分布！

摸清了白噪声 $\xi \in \mathcal{C}^{-\frac{d+2}{2}-\varepsilon}_{\mathfrak{s}}$ 的家底，我们立即回到线性随机热方程（Edwards–Wilkinson 模型）$(29.11)$。由于 $\xi$ 甚至不是局部可积函数，古典逐点导数无从谈起；但借用第 6 章 `§6.4` 的非齐次热源 Duhamel 原理与 $(29.13)$ 的 Wiener–Itô 随机积分延拓（对确定性平方可积核 $K \in L^2(\mathbb{R}^d \times [0,t])$ 定义 $\int_0^t \int_{\mathbb{R}^d} K(y,s)\,\xi(dy,ds) := \langle \xi, K \mathbf{1}_{[0,t]}\rangle$），我们可以写出精确的卷积解。

**定义 29.2（线性随机热方程的温和解 Mild Solution）** 记 $d$ 维高斯热核为 $\Gamma_\nu(x, t) = (4\pi\nu t)^{-d/2} \exp\left(-\frac{|x|^2}{4\nu t}\right) \mathbf{1}_{\{t > 0\}}$。给定初值 $u_0 \in C_b(\mathbb{R}^d)$，称随机场（或随机分布）

$$
u(x, t) = (\Gamma_\nu(\cdot, t) * u_0)(x) + \sigma \int_0^t \int_{\mathbb{R}^d} \Gamma_\nu(x - y, t - s)\,\xi(dy, ds) \tag{29.16}
$$

为初值问题 $\partial_t u = \nu\Delta u + \sigma\xi,\ u(\cdot, 0) = u_0$ 的**温和解（Mild Solution）**。

现在迎来了本章第一个令人拍案叫绝的分水岭计算：在确定性抛物偏微分方程理论中，热算子求逆 $(\partial_t - \nu\Delta)^{-1}$（即与热核 $\Gamma_\nu$ 作时空卷积）具有**抛物 Schauder 正则性提升效应**——它能把任意抛物正则性阶数为 $\beta$ 的源项精确抬高 $+2$ 阶，送入 $\mathcal{C}^{\beta + 2}_{\mathfrak{s}}$（前提是 $\beta + 2 \notin \mathbb{N}$）！将白噪声阶数 $\beta = -\frac{d+2}{2} - \varepsilon$ 代入这把算尺：

$$
\text{温和解 } u \text{ 的抛物正则性阶数} = -\frac{d+2}{2} - \varepsilon + 2 = \frac{2 - d}{2} - \varepsilon! \tag{29.17}
$$

请屏住呼吸凝视分子上的 $(2 - d)$！随着空间维数 $d$ 从 $1$ 跨向 $2$ 和 $3$，正则性指数符号瞬间翻转，引发了一场惊心动魄的**维数几何相变**！

**定理 29.4（Edwards–Wilkinson 线性随机热方程的维数正则性三分法）** 设 $u_0 \equiv 0$，$\sigma > 0$。考察温和解 $(29.16)$ 及其空间磨光逼近 $u_\varepsilon(x,t) := (\eta_\varepsilon * u(\cdot, t))(x)$（其中 $\eta_\varepsilon(x) = \varepsilon^{-d}\eta(x/\varepsilon)$ 为非平凡光滑紧支磨光核）：
1. **一维连续分形相（$d = 1$）**：对每个 $(x,t) \in \mathbb{R} \times (0, \infty)$，$(29.16)$ 右端随机积分核属于 $L^2(\mathbb{R} \times [0,t])$，故 $u(x,t)$ 是良定的逐点高斯随机函数！其增量均方期望满足精确标度：

   $$
   \mathbb{E}\Big[\big|u(x, t) - u(y, t)\big|^2\Big] \asymp \frac{\sigma^2}{\nu}|x - y| \quad (|x-y| \ll \sqrt{\nu t}), \qquad \mathbb{E}\Big[\big|u(x, t) - u(x, s)\big|^2\Big] \asymp \frac{\sigma^2}{\sqrt{\nu}}|t - s|^{1/2}.
   $$

   从而对任意 $\varepsilon > 0$，$u \in \mathcal{C}^{\frac{1}{2}-\varepsilon}_{\mathfrak{s}, \text{loc}}$ 几乎必然成立——在固定时刻，空间剖面 $x \mapsto u(x,t)$ 具有 **$C^{0, \frac{1}{2}-\varepsilon}$ 正则性**（与一维布朗运动轨道同构，连续但处处不可微！），而单点时间轨迹 $t \mapsto u(x,t)$ 更是粗糙到仅有 **$C^{0, \frac{1}{4}-\varepsilon}$ 正则性**（分数阶布朗运动 $B^{1/4}_t$ 级别！）。
2. **二维临界对数紫外发散相（$d = 2$）**：对任意 $t > 0$，热核在时空锥顶点处不再平方可积 $\int_0^t \int_{\mathbb{R}^2} \Gamma_\nu(y, s)^2\,dy\,ds = +\infty$！磨光场在任意单点 $(x,t)$ 的方差按对数律发散：

   $$
   \mathbb{E}\big[u_\varepsilon(x, t)^2\big] = \frac{\sigma^2}{4\pi\nu} \ln\left(\frac{\sqrt{\nu t}}{\varepsilon}\right) + O(1) \longrightarrow +\infty \qquad (\varepsilon \downarrow 0).
   $$

   极限对象 $u \in \mathcal{C}^{-\varepsilon}_{\mathfrak{s}, \text{loc}}(\mathbb{R}^2 \times (0,\infty))$ 退化为真广义分布（其定态测度正是二维共形场论基石——高斯自由场 Gaussian Free Field！），在单点上无法赋值，唯有对空间区域求局部平均才收敛。
3. **三维及高维幂律紫外发散相（$d \ge 3$）**：紫外奇异性全面恶化，磨光场单点方差按负幂律剧烈爆炸：

   $$
   \mathbb{E}\big[u_\varepsilon(x, t)^2\big] = \left(\frac{\sigma^2}{2\nu (2\pi)^d} \int_{\mathbb{R}^d} \frac{|\hat{\eta}(k)|^2}{|k|^2}\,dk\right) \varepsilon^{2 - d} + O(1) \asymp \varepsilon^{2 - d} \longrightarrow +\infty \qquad (\varepsilon \downarrow 0),
   $$

   极限对象严格落在负阶分布空间 $u \in \mathcal{C}^{\frac{2-d}{2}-\varepsilon}_{\mathfrak{s}, \text{loc}}(\mathbb{R}^d \times (0,\infty))$ 中！

**【证明几何策略】** 为什么 $d=2$ 是函数与真分布的生死分界线？第 6 章热核 $\Gamma_\nu(y, s)$ 在时刻 $s \downarrow 0$ 时把总质量 $1$ 集中到半径 $\sqrt{\nu s}$ 的小球里，峰值高度为 $(\nu s)^{-d/2}$。计算 Wiener–Itô 等距积分 $\int_0^t \int_{\mathbb{R}^d} \Gamma_\nu(y, s)^2\,dy\,ds$ 时，利用热核半群卷积性质 $\int_{\mathbb{R}^d} \Gamma_\nu(y, s)^2\,dy = \Gamma_\nu(0, 2s) = (8\pi\nu s)^{-d/2}$，对历史时间 $s$ 的奇异积分瞬间化为 $\int_0^t s^{-d/2}\,ds$！小学微积分告诉我们：唯有 $d/2 < 1 \iff d = 1$ 时 $s^{-1/2}$ 在原点可积；在 $d = 2$ 时 $s^{-1}$ 对数发散；在 $d \ge 3$ 时 $s^{-d/2}$ 幂律发散！

**证明**：利用傅里叶变换（Plancherel 恒等式 $\|\hat{f}\|_{L^2}^2 = (2\pi)^d \|f\|_{L^2}^2$）可一举算尽所有维数！对固定 $(x,t)$，磨光解为 $u_\varepsilon(x,t) = \sigma \int_0^t \int_{\mathbb{R}^d} (\eta_\varepsilon * \Gamma_\nu(\cdot, t-s))(x - y)\,\xi(dy, ds)$。因卷积核空间傅里叶变换为 $\hat{\eta}(\varepsilon k) e^{-\nu |k|^2 (t-s)}$，由白噪声等距公理 $(29.13)$ 及空间 Plancherel 公式，单点方差精确等于：

$$
\begin{aligned}
\mathbb{E}\big[u_\varepsilon(x, t)^2\big] &= \sigma^2 \int_0^t \left(\frac{1}{(2\pi)^d} \int_{\mathbb{R}^d} |\hat{\eta}(\varepsilon k)|^2 e^{-2\nu |k|^2 (t - s)}\,dk\right) ds \\
&= \frac{\sigma^2}{(2\pi)^d} \int_{\mathbb{R}^d} |\hat{\eta}(\varepsilon k)|^2 \frac{1 - e^{-2\nu |k|^2 t}}{2\nu |k|^2}\,dk.
\end{aligned}
$$

- 当 $d = 1$ 时：直接令 $\varepsilon \downarrow 0$（此时 $\hat{\eta}(0) = \int \eta = 1$），被积函数 $\frac{1 - e^{-2\nu k^2 t}}{2\nu k^2}$ 在低频 $k \to 0$ 处有界（趋于 $t$），在高频 $|k| \to \infty$ 处按 $k^{-2}$ 可积！故单点方差收敛到有限值 $\frac{\sigma^2}{\sqrt{2\pi\nu}} t^{1/2}$。进一步计算空间两点差值方差：

  $$
  \mathbb{E}\big[|u(x,t) - u(y,t)|^2\big] = \frac{\sigma^2}{2\pi} \int_{\mathbb{R}} \big|e^{ikx} - e^{iky}\big|^2 \frac{1 - e^{-2\nu k^2 t}}{2\nu k^2}\,dk = \frac{\sigma^2}{\pi\nu} \int_{\mathbb{R}} \frac{\sin^2\big(\frac{k(x-y)}{2}\big)}{k^2}\big(1 - e^{-2\nu k^2 t}\big)\,dk.
  $$

  作标度换元 $\theta = \frac{k|x-y|}{2}$，当 $|x-y| \ll \sqrt{\nu t}$ 时主项立刻吐出 $\frac{\sigma^2 |x-y|}{2\pi\nu} \int_{\mathbb{R}} \frac{\sin^2\theta}{\theta^2}\,d\theta = \frac{\sigma^2}{2\nu}|x - y|$！同理算得时间增量二阶矩为 $\asymp |t - s|^{1/2}$。结合高斯过程超压缩性与 Kolmogorov 连续性定理，即证 $u \in C^{0, \frac{1}{2}-\varepsilon}_x \cap C^{0, \frac{1}{4}-\varepsilon}_t$。
- 当 $d = 2$ 时：在极坐标 $|k| = r$ 下，$dk = 2\pi r\,dr$，积分在低频段 $r \le (\nu t)^{-1/2}$ 有界，在中高频段 $(\nu t)^{-1/2} \le r \le \varepsilon^{-1}$ 化为 $\frac{\sigma^2}{4\pi\nu}\int_{(\nu t)^{-1/2}}^{\varepsilon^{-1}} \frac{dr}{r} = \frac{\sigma^2}{4\pi\nu}\ln\big(\frac{\sqrt{\nu t}}{\varepsilon}\big) + O(1)$，对数紫外发散立现！
- 当 $d \ge 3$ 时：作紫外频率重标度 $q = \varepsilon k$（故 $dk = \varepsilon^{-d} dq$），上式变为

  $$
  \mathbb{E}\big[u_\varepsilon(x, t)^2\big] = \varepsilon^{2 - d} \frac{\sigma^2}{2\nu (2\pi)^d} \int_{\mathbb{R}^d} |\hat{\eta}(q)|^2 \frac{1 - e^{-2\nu |q|^2 t / \varepsilon^2}}{|q|^2}\,dq.
  $$

  因 $d \ge 3$ 时 $|q|^{-2}$ 在三维及以上原点局部可积，且在无穷远被速降因子 $|\hat{\eta}(q)|^2$ 压制，当 $\varepsilon \downarrow 0$ 时积分收敛于正常数，故方差精确按 $\varepsilon^{2-d}$ 爆炸！最后对任意紧支光滑测试函数 $\varphi \in \mathcal{B}_r$ 重复定理 29.3 的二进矩估计，因为与热核卷积使每个波矢壳层 $|k| \asymp 2^j$ 乘上衰减因子 $|k|^{-2} \asymp 2^{-2j}$，精确抵消两阶负指数，故 $u \in \mathcal{C}^{\frac{2-d}{2}-\varepsilon}_{\mathfrak{s}, \text{loc}}$。 $\blacksquare$

> **【物理洞察：为什么二维薄膜原子沉积是平坦光滑与粗糙锯齿的临界相变维？】**
> 定理 29.4 揭示了一个极其深刻的物理事实：表面张力（拉普拉斯弹性力 $\nu \Delta u$）试图把凹凸不平的表面拉平，但在更高维空间 $d \ge 2$ 中，相空间频率球壳的体积 $|S^{d-1}| |k|^{d-1}\,d|k|$ 随频率 $|k| \to \infty$ 急剧膨胀！大量独立的高频短波热涨落模态涌入系统，压倒了单个模态上 $-\nu |k|^2$ 的弹性恢复阻尼（这正是统计力学著名的 Mermin–Wagner 定理与紫外涨落灾难的动力学化身）。因此，若你在三维网格上直接数值离散求解线性随机热方程 $\partial_t u = \Delta u + \xi$，每当把网格间距 $\Delta x$ 加密一倍，屏幕上绘出的数值解振幅就会猛增 $\sqrt{2}$ 倍——如果不做空间局部平均测量，单点数值根本不存在连续极限！

![图 29.3：时空高斯白噪声与线性随机热方程（Edwards–Wilkinson）的维数正则性相变](./img/fig_29_3.png)

*图 29.3：线性随机热方程（Edwards–Wilkinson 模型）随空间维数 $d$ 演变的紫外正则性三分相变。耦合同一底层时空高斯白噪声样本，观察高斯磨光尺度 $\varepsilon \downarrow 0$ 时的解截面：(a) 一维 $d=1$ 下热扩散压制紫外涨落，解一致收敛于连续但处处不可微的 $C^{0,\frac{1}{2}-\delta}$ 分形曲线；(b) 二维 $d=2$ 恰处相变临界维，逐点振幅随 $\sqrt{\ln(1/\varepsilon)}$ 缓慢无界增长（右上嵌图验证方差线性依赖于 $\ln(1/\varepsilon)$）；(c) 三维 $d=3$ 下高频模态体积膨胀引发 $\varepsilon^{-1/2}$ 振幅爆炸，逐点值彻底发散，唯独通过固定分辨率三维光滑探针 $\varphi_{z_0}^{R_0}$ 测量的局部空间平均收敛于良定广义分布。*

---

## 29.3 奇异非线性危机：KPZ 生长界面方程与 Cole–Hopf 无穷大重整化初体验

### 29.3.1 物理现场与几何建模：燃烧纸张、菌落扩张与侧向法向生长

在 `§29.2` 的 Edwards–Wilkinson（EW）模型 $(29.11)$ 中，我们见证了线性随机热方程在一维空间生成 $C^{0, \frac{1}{2}-\varepsilon}$ 锯齿界面。然而，当实验物理学家真正点燃一张竖直悬挂纸张的底边观察向上蔓延的焦黑火线、在显微镜下追踪营养琼脂平板上向外扩张的大肠杆菌菌落边缘、或测量液晶电对流湍流团簇边界时，他们震惊地发现：真实生长界面的高度涨落标准差并非按线性 EW 方程预测的 $t^{1/4}$（见定理 29.4 第一条：方差 $\propto t^{1/2}$，故标准差 $\propto t^{1/4}$）增长，而是普适地遵循更快的幂律 **$t^{1/3}$**！

线性 EW 模型究竟漏掉了什么关键的物理几何机制？答案就藏在**生长方向**上！
在纯粹垂直沉积的 EW 模型中，方程 $\partial_t h = \nu\partial_x^2 h + \sigma\xi$ 具有严格的**上下反演对称性**（若将界面上下翻转 $h \mapsto -h$，统计规律丝毫不变——凸峰变凹谷完全对称）。但在燃烧火线、雪花晶体生长或菌落扩张中，新物质并非从天上垂直往下掉，而是沿着界面的**局部单位外法线方向**向外等速推进！

让我们画出一个局部倾斜角满足 $\tan\theta = |\nabla h|$ 的生长微元斜面：假设在极短时间 $\Delta t$ 内，界面沿其局部法向以恒定法向生长速率 $v_0 > 0$ 向外推进了距离 $v_0 \Delta t$。根据直角三角形勾股投影几何（与第 15 章 `§15.4` 程函波前推进及第 23 章平均曲率流法向投影完全同源），固定水平坐标 $x$ 处的**竖直高度增量** $\Delta h$ 被斜率放大了 $\sec\theta = \sqrt{1 + |\nabla h|^2}$ 倍：

$$
\Delta h_{\text{growth}} = v_0 \Delta t \sqrt{1 + |\nabla h|^2} = v_0 \Delta t \left(1 + \frac{1}{2}|\nabla h|^2 + O(|\nabla h|^4)\right)!
$$

这一简单的勾股展开瞬间打破了上下反演对称性 $h \mapsto -h$：在陡峭的 V 形峡谷两侧，斜率 $|\nabla h|$ 很大，两侧斜面横向合拢迅速将峡谷填平，使界面呈现“宽圆拱顶 + 尖锐深谷”的非对称几何形貌（恰如第 15 章 `§15.2` 粘性解抛物包络吞噬折角！）。将常数背景平移速度 $v_0$ 通过参考系变换 $h \mapsto h - v_0 t$ 扣除，保留主导二次侧向生长项 $\frac{\lambda}{2}|\nabla h|^2$（一般各向异性介质中系数记为 $\lambda \neq 0$），再叠加表面张力曲率松弛 $\nu \Delta h$（$\nu > 0$）与微观随机噪声 $\sigma \xi(x,t)$，三位统计物理大师 Mehran Kardar、Giorgio Parisi（2021 年诺贝尔物理学奖得主）与张翼成（Yi-Cheng Zhang）于 1986 年写下了非平衡统计物理的里程碑方程——**KPZ 方程**：

$$
\partial_t h(x, t) = \nu \Delta h(x, t) + \frac{\lambda}{2} |\nabla h(x, t)|^2 + \sigma \xi(x, t). \tag{29.18}
$$

特别在一维基底空间 $d = 1$ 上，KPZ 方程写作：

$$
\partial_t h = \nu \partial_x^2 h + \frac{\lambda}{2} (\partial_x h)^2 + \sigma \xi. \tag{29.19}
$$

读者一眼便能认出它的确定性血统：若关掉白噪声（$\sigma = 0$），$(29.19)$ 正是带粘性的第 15 章 Hamilton–Jacobi 方程；若对其求一次空间导数并令斜率速度场 $u = -\partial_x h$，它便一字不差化为第 14 章 `§14.2` 著名的**一维粘性 Burgers 方程** $\partial_t u + \lambda u \partial_x u = \nu \partial_x^2 u - \sigma \partial_x \xi$（曾被用来作为一维可压缩流体湍流的玩具模型）！

![图 29.4：法向等速生长导出 KPZ 非线性项 $(\partial_x h)^2$ 与紫外发散灾难的几何机制](./img/fig_29_4.png)

*图 29.4：KPZ 侧向生长非线性项的几何起源与斜率平方紫外发散灾难。(a) 界面沿局部法向等速推进 $v_0\Delta t$ 时，勾股投影使竖直高度增量放大为 $v_0\Delta t\sqrt{1+(\partial_x h)^2}$，二次展开涌现侧向生长项 $\frac{\lambda}{2}(\partial_x h)^2$，促使陡峭凹谷快速合拢填平并塑造宽拱尖谷形貌（破坏 $h \mapsto -h$ 对称性）；(b) 当白噪声赋予界面 $C^{1/2-}$ 分形粗糙度时，尺度 $\varepsilon$ 上的锯齿斜率量级达 $\pm\varepsilon^{-1/2}$，平方运算将正负振荡全部整流为正脉冲阵列，激发出以 $C_\varepsilon \asymp \varepsilon^{-1} \to +\infty$ 发散的非物理无穷大向上平均漂移速度。*

---

### 29.3.2 数学灾难降临：为什么斜率平方 $(\partial_x h)^2$ 在数学上彻底崩溃？

方程 $(29.19)$ 写起来如此简洁优美，甚至在物理学界被计算了整整二十余年；但当我们试图赋予 $(29.19)$ 严格的偏微分方程解定义时，一场灭顶之灾迎面袭来！

让我们用 `§29.2` 的抛物正则性标尺做一次冷酷的检验：假设一维 KPZ 方程的解 $h(x,t)$ 在小尺度下像线性随机热方程（定理 29.4 第一条）那样具有空间粗糙度 $h \in \mathcal{C}^{\frac{1}{2}-\varepsilon}_{\mathfrak{s}}$。那么对它求一次空间偏导数（消耗 $1$ 阶空间光滑度），界面斜率场 $\partial_x h$ 的正则性阶数立刻跌入负数深渊：

$$
\partial_x h \in \mathcal{C}^{-\frac{1}{2} - \varepsilon}_{\mathfrak{s}}!
$$

这意味着 $\partial_x h$ 根本不是一个可积函数，而是一个正负无穷剧烈跳变的负半阶广义分布（局部上等价于一维空间白噪声）！现在回头看 $(29.19)$ 右端的非线性心脏——**斜率平方项 $(\partial_x h)^2$**！

我们在第 10 章 `§10.2`（Schwartz 分布不可乘定理）中早已敲响警钟：一般广义函数不能逐点相乘。在现代调和分析中，利用第 10 章 `§10.4` 的 Littlewood–Paley 二进频率分解 $f = \sum_{j} \Delta_j f$，Jean-Michel Bony（1981）的**仿乘积定理（Paraproduct Theorem）**精确划定了两个分布 $f \in \mathcal{C}^{\gamma_1}$ 与 $g \in \mathcal{C}^{\gamma_2}$ 能够自然相乘的铁律：将形式乘积拆解为“低频乘高频 + 高频乘低频 + 同频共振对角项”

$$
f \cdot g = \sum_{j < k - 1} \Delta_j f \,\Delta_k g + \sum_{k < j - 1} \Delta_j f \,\Delta_k g + \underbrace{\sum_{|j - k| \le 1} \Delta_j f \,\Delta_k g}_{\text{高频-高频共振向低频回流!}},
$$

前两项（仿乘积）总是良定的，因为高频因子的快速振荡保证了二进和落入高频壳层；**唯独第三项“同频共振项”两个波长同为 $2^{-j}$ 的高频波相乘，拍频差频可以回落到零频常数模 $k=0$**！其第 $j$ 层振幅上界为 $\|\Delta_j f\|_{L^\infty}\|\Delta_k g\|_{L^\infty} \lesssim 2^{-j(\gamma_1 + \gamma_2)}$。级数 $\sum_{j=0}^\infty 2^{-j(\gamma_1 + \gamma_2)}$ 绝对收敛的充要条件是**正则性阶数之和严格大于零**：

$$
\gamma_1 + \gamma_2 > 0! \tag{29.20}
$$

将 KPZ 斜率 $\partial_x h \in \mathcal{C}^{-\frac{1}{2}-\varepsilon}_{\mathfrak{s}}$ 代入判据 $(29.20)$：

$$
\gamma_1 + \gamma_2 = \left(-\frac{1}{2} - \varepsilon\right) + \left(-\frac{1}{2} - \varepsilon\right) = -1 - 2\varepsilon \ll 0!
$$

离合法相乘门槛 $\gamma_1 + \gamma_2 > 0$ 足足差了整整一阶！

如果一位不信邪的计算物理学家说：“我不管抽象分布理论，我把白噪声用光滑核 $\eta_\varepsilon(x) = \varepsilon^{-1}\eta(x/\varepsilon)$ 在微观截断尺度 $\varepsilon > 0$（比如晶格间距）磨光成光滑噪声 $\xi_\varepsilon = \eta_\varepsilon * \xi$，先求经典光滑解 $\tilde{h}_\varepsilon$：

$$
\partial_t \tilde{h}_\varepsilon = \nu \partial_x^2 \tilde{h}_\varepsilon + \frac{\lambda}{2}(\partial_x \tilde{h}_\varepsilon)^2 + \sigma \xi_\varepsilon,
$$

再直接令网格与磨光尺度 $\varepsilon \downarrow 0$ 取极限，总能得到物理答案吧？”

让我们用定理 29.4 的傅里叶公式算一下这台计算机屏幕上会发生什么！考察线性主部涨落 $u_\varepsilon$（满足 $\partial_t u_\varepsilon = \nu \partial_x^2 u_\varepsilon + \sigma \xi_\varepsilon$），其空间斜率 $\partial_x u_\varepsilon$ 的傅里叶变换多乘了因子 $ik$，在 $t \gg \varepsilon^2/\nu$ 达到局部微尺度平衡时，单点斜率平方的数学期望精确为：

$$
\frac{\lambda}{2}\mathbb{E}\big[(\partial_x u_\varepsilon(x, t))^2\big] = \frac{\lambda}{2} \cdot \frac{\sigma^2}{2\pi} \int_{\mathbb{R}} k^2 |\hat{\eta}(\varepsilon k)|^2 \frac{1 - e^{-2\nu k^2 t}}{2\nu k^2}\,dk \xrightarrow{\varepsilon \downarrow 0} \frac{\lambda \sigma^2}{8\pi\nu}\int_{\mathbb{R}} |\hat{\eta}(\varepsilon k)|^2\,dk = \frac{\lambda \sigma^2}{4\nu} \|\eta\|_{L^2(\mathbb{R})}^2 \, \varepsilon^{-1} \longrightarrow +\infty! \tag{29.21}
$$

看清这场灾难了吗？！在被积函数中，分子上求导带来的 $k^2$ 与分母上热耗散提供的 $2\nu k^2$ **在全频段彻底约掉**，变成了对白噪声平直功率谱的紫外积分！由于平方操作 $(\partial_x \tilde{h}_\varepsilon)^2 \ge 0$ 把所有微观正负交替的锯齿斜率统统整流成了正号，随着截断尺度 $\varepsilon \downarrow 0$，未重整化的光滑逼近解 $\tilde{h}_\varepsilon(x,t)$ 会以正比于 $\varepsilon^{-1}$ 的无穷大平均速度向着 $+\infty$ 狂飙逃逸（若 $\lambda < 0$ 则向 $-\infty$ 坠毁），在任何有限时刻都发散得无影无踪！

---

### 29.3.3 Cole–Hopf 重整化奇迹：精确扣除无穷大漂移与乘法随机热方程

如何在无穷大的火海中抢救出有限的物理界面涨落？物理直觉一针见血：$(29.21)$ 算出的 $\varepsilon^{-1}$ 发散量仅仅是一个**空间均匀的平均生长速度偏移**！如果我们跳上一个以无穷大速度 $C_\varepsilon \asymp \varepsilon^{-1}$ 向上匀速飞驰的移动参考系，只观察界面相对于平均高度的**形状起伏** $h_\varepsilon(x,t) := \tilde{h}_\varepsilon(x,t) - C_\varepsilon t$，无穷大漂移是否就能奇迹般抵消？

在一维 KPZ 方程中，大自然赐予了我们一件无价之宝——第 15 章曾提及的非线性指数变换 **Cole–Hopf 变换**（Hopf 1950, Cole 1951）：

$$
Z(x, t) = \exp\left(\frac{\lambda}{2\nu} h(x, t)\right).
$$

在经典光滑微积分中，指数变换会把 $\nu \partial_x^2 h + \frac{\lambda}{2}(\partial_x h)^2$ 精准打包线性化为 $\nu \partial_x^2 Z$。然而在随机世界里，正如我们在 `§29.1` 定理 29.1 中所领教的——**对随机过程做非线性指数函数变换，必然触发二阶 Itô 曲率修正项！** 令人屏息凝神的奇迹发生了：线性化所需的无穷大参考系漂移扣除 $-C_\varepsilon$，与指数变换弹出的无穷大 Itô 二阶曲率漂移，在系数上竟然**分毫不差地同归于尽**！

**定理 29.5（KPZ 方程的 Cole–Hopf 重整化收敛与严格正性定理，Bertini–Cancrini 1995 / Mueller 1991）** 设空间对称光滑紧支磨光核 $\eta \in C_c^\infty(\mathbb{R})$ 满足 $\int_{\mathbb{R}} \eta(y)\,dy = 1$，$\eta_\varepsilon(x) = \varepsilon^{-1}\eta(x/\varepsilon)$，记空间磨光白噪声为 $\xi_\varepsilon = \eta_\varepsilon *_x \xi$（时间方向仍保持白噪声鞅结构 $dM_t^\varepsilon(x) = \xi_\varepsilon(x, dt)$）。考虑如下减去了**重整化反项（Counterterm）$C_\varepsilon$** 的一维重整化 KPZ 初值问题：

$$
dh_\varepsilon(x, t) = \left[ \nu \partial_x^2 h_\varepsilon(x, t) + \frac{\lambda}{2}\big(\partial_x h_\varepsilon(x, t)\big)^2 - C_\varepsilon \right] dt + \sigma \, dM_t^\varepsilon(x), \qquad h_\varepsilon(x, 0) = h_0(x) \in C_b(\mathbb{R}). \tag{29.22}
$$

1. **无穷大漂移的精确湮灭**：当且仅当重整化速度常数选为精确发散值

   $$
   C_\varepsilon = \frac{\lambda \sigma^2}{4\nu} \|\eta\|_{L^2(\mathbb{R})}^2 \, \varepsilon^{-1} + O(1) \qquad (\text{标准精确选择取 } O(1) = 0), \tag{29.23}
   $$

   实施 Cole–Hopf 变换 $Z_\varepsilon(x, t) := \exp\left(\frac{\lambda}{2\nu} h_\varepsilon(x, t)\right)$ 后，非线性斜率平方与发散常数同时精确抵消，使得 $Z_\varepsilon$ 严格满足良定的线性 Itô **乘法随机热方程（Multiplicative Stochastic Heat Equation, SHE）**：

   $$
   dZ_\varepsilon(x, t) = \nu \partial_x^2 Z_\varepsilon(x, t)\,dt + \frac{\lambda \sigma}{2\nu} Z_\varepsilon(x, t)\,dM_t^\varepsilon(x), \qquad Z_\varepsilon(x, 0) = \exp\left(\frac{\lambda}{2\nu} h_0(x)\right).
   $$

2. **普适极限与严格正性**：当 $\varepsilon \downarrow 0$ 时，$Z_\varepsilon$ 在 $C\big([0, T]; C^{0, \frac{1}{2}-\delta}_{\text{loc}}(\mathbb{R})\big)$（任意 $\delta > 0$）中依概率收敛于如下连续白噪声乘法随机热方程（Wick/Itô 乘积意义 $Z \diamond \xi$）的唯一温和解 $Z$：

   $$
   \partial_t Z = \nu \partial_x^2 Z + \frac{\lambda \sigma}{2\nu} Z \diamond \xi, \qquad Z(x, t) = (\Gamma_\nu(\cdot, t) * Z_0)(x) + \frac{\lambda\sigma}{2\nu} \int_0^t \int_{\mathbb{R}} \Gamma_\nu(x-y, t-s) Z(y,s)\,\xi(dy, ds), \tag{29.24}
   $$

   且该极限完全**不依赖于磨光核 $\eta$ 的具体形状**！进一步，只要 $Z_0(x) \ge 0$ 且不恒为零，则以概率 $1$ 对**一切** $t > 0$ 及 $x \in \mathbb{R}$ 严格成立 $Z(x, t) > 0$（Mueller 严格正性定理）。从而重整化 KPZ 方程的 **Cole–Hopf 物理极限解**

   $$
   h_{\text{KPZ}}(x, t) := \frac{2\nu}{\lambda} \ln Z(x, t) = \lim_{\varepsilon \downarrow 0} h_\varepsilon(x, t) \tag{29.25}
   $$

   全局良定、几乎必然连续且属于 $\mathcal{C}^{\frac{1}{2}-\delta}_{\mathfrak{s}, \text{loc}}$！

**【证明几何策略】** 整个定理的枢纽在于三步环环相扣的透视：（1）对光滑空间场 $h_\varepsilon(x, \cdot)$ 逐点应用一维时间 Itô 公式（定理 29.1），计算 $M_t^\varepsilon(x)$ 的二次变差率精确等于 $\sigma^2 \int_{\mathbb{R}} \eta_\varepsilon(x-y)^2\,dy = \sigma^2 \varepsilon^{-1}\|\eta\|_{L^2}^2$，指数函数 $e^{\theta h}$ 的二阶导数 $\theta^2 e^{\theta h}$ 自动吐出正漂移 $\frac{1}{2}\theta^2 \sigma^2 \varepsilon^{-1}\|\eta\|_{L^2}^2 Z_\varepsilon$，与 $-C_\varepsilon$ 迎头相撞抵消！（2）为什么极限方程 $(29.24)$ 中的乘积 $Z \diamond \xi$ 不再发散？在解析光滑度上，$Z \in \mathcal{C}^{1/2-}$ 与 $\xi \in \mathcal{C}^{-3/2-}$ 的正则性之和表面上仍是 $-1 < 0$，但因为 $\xi$ 在时间上是独立增量鞅，**左端点适应的 Itô–Walsh 随机积分天然剔除了同点自相关紫外发散（即自动实施了量子场论中的 Wick 正规序重整化 $\diamond$）**，其二阶矩由一维热核平方时间积分 $\int_0^t (t-s)^{-1/2}\,ds < \infty$ 完美控制！（3）热扩散算子的强极值效应压制了局部负噪声冲击，确保 $Z$ 永不触碰对数奇点 $Z = 0$。

**证明**（核心推导）：
**第一步（Itô 曲率对消）**：固定 $\varepsilon > 0$，由于 $\xi_\varepsilon$ 在空间 $C^\infty$ 光滑，方程 $(29.22)$ 存在局部光滑过程解（再由如下变换延拓至全局）。设指数参数 $\theta := \frac{\lambda}{2\nu}$，令 $f(r) = e^{\theta r}$，则 $f'(r) = \theta f(r)$，$f''(r) = \theta^2 f(r)$。先对 $Z_\varepsilon = f(h_\varepsilon)$ 求两次经典空间导数：

$$
\partial_x Z_\varepsilon = \theta Z_\varepsilon \partial_x h_\varepsilon, \qquad \nu \partial_x^2 Z_\varepsilon = \nu \theta Z_\varepsilon \partial_x^2 h_\varepsilon + \nu \theta^2 Z_\varepsilon (\partial_x h_\varepsilon)^2 = \theta Z_\varepsilon \left[ \nu \partial_x^2 h_\varepsilon + \frac{\lambda}{2}(\partial_x h_\varepsilon)^2 \right],
$$

其中最后一步精准用到了 $\nu \theta^2 = \nu \left(\frac{\lambda}{2\nu}\right)^2 = \frac{\lambda^2}{4\nu} = \theta \frac{\lambda}{2}$！
接着考察噪声鞅 $M_t^\varepsilon(x) = \int_0^t \int_{\mathbb{R}} \eta_\varepsilon(x-y)\,\xi(dy, ds)$：由白噪声等距公理 $(29.13)$，其二次变差微元为

$$
d\langle \sigma M^\varepsilon(x)\rangle_t = \sigma^2 \left(\int_{\mathbb{R}} \eta_\varepsilon(x - y)^2\,dy\right) dt = \sigma^2 \varepsilon^{-1} \|\eta\|_{L^2(\mathbb{R})}^2 \, dt.
$$

对固定 $x$ 处的半鞅 $t \mapsto h_\varepsilon(x, t)$ 应用定理 29.1（Itô 公式）：

$$
\begin{aligned}
dZ_\varepsilon(x, t) &= \theta Z_\varepsilon \, dh_\varepsilon(x, t) + \frac{1}{2}\theta^2 Z_\varepsilon \, d\langle \sigma M^\varepsilon(x)\rangle_t \\
&= \theta Z_\varepsilon \left[ \nu \partial_x^2 h_\varepsilon + \frac{\lambda}{2}(\partial_x h_\varepsilon)^2 - C_\varepsilon \right] dt + \theta \sigma Z_\varepsilon \, dM_t^\varepsilon(x) + \frac{1}{2}\theta^2 \sigma^2 \varepsilon^{-1}\|\eta\|_{L^2}^2 Z_\varepsilon \, dt \\
&= \nu \partial_x^2 Z_\varepsilon \, dt + \frac{\lambda}{2\nu} Z_\varepsilon \left( -C_\varepsilon + \frac{\lambda \sigma^2}{4\nu}\varepsilon^{-1}\|\eta\|_{L^2(\mathbb{R})}^2 \right) dt + \frac{\lambda \sigma}{2\nu} Z_\varepsilon \, dM_t^\varepsilon(x).
\end{aligned}
$$

看那括号！代入 $(29.23)$ 的精确重整化速度 $C_\varepsilon = \frac{\lambda\sigma^2}{4\nu}\varepsilon^{-1}\|\eta\|_{L^2}^2$，括号恒等于零！不仅如此，请将此处的 $C_\varepsilon$ 与上一小节 $(29.21)$ 用傅里叶 Plancherel 定理算出的线性斜率平方期望对比——**连系数 $\frac{1}{4}$ 都一模一样**！
*（注：若读者采用时空联合光滑磨光 $\xi_\varepsilon = \varrho_\varepsilon *_{x,t} \xi$，此时对光滑函数 $h_\varepsilon$ 适用古典链式法则得 $\partial_t \tilde{Z}_\varepsilon = \nu\partial_x^2 \tilde{Z}_\varepsilon + \frac{\lambda\sigma}{2\nu}\tilde{Z}_\varepsilon \xi_\varepsilon$，表面上无 Itô 项；但普通乘积 $\tilde{Z}_\varepsilon \xi_\varepsilon$ 在时间方向是类 Stratonovich 关联乘积，将其改写为零均值 Wick/Itô 乘积 $\tilde{Z}_\varepsilon \diamond \xi_\varepsilon$ 时，历史卷积自相关 $\big(\frac{\lambda\sigma}{2\nu}\big)^2 \iint \Gamma_\nu(y,s)(\varrho_\varepsilon * \tilde{\varrho}_\varepsilon)(y,s)\,dy\,ds$ 同样弹出 $\tilde{C}_\varepsilon \tilde{Z}_\varepsilon = \frac{\lambda}{2\nu} C_\varepsilon \tilde{Z}_\varepsilon$ 的 $\varepsilon^{-1}$ 无穷大漂移，必须在原方程中减去完全同阶的 $C_\varepsilon$ 方能收敛到同一极限 $(29.24)$！）*

**第二步（乘法随机热方程在一维下的 Picard 适定性）**：记耦合常数 $\kappa = \frac{\lambda\sigma}{2\nu}$。对温和积分方程 $(29.24)$ 在范数 $|\!|\!| Z |\!|\!|_{T,2}^2 := \sup_{0\le t\le T} \sup_{x\in\mathbb{R}} \mathbb{E}[|Z(x,t)|^2]$ 下考察压缩映射：对两个适应过程 $Z^{(1)}, Z^{(2)}$，记差值 $\Delta Z = Z^{(1)} - Z^{(2)}$，由 Walsh–Itô 随机积分等距性质及一维热核恒等式 $\int_{\mathbb{R}} \Gamma_\nu(x-y, r)^2\,dy = (8\pi\nu r)^{-1/2}$：

$$
\begin{aligned}
\mathbb{E}\left[ \left| \kappa \int_0^t \int_{\mathbb{R}} \Gamma_\nu(x-y, t-s) \Delta Z(y,s)\,\xi(dy,ds) \right|^2 \right] &= \kappa^2 \int_0^t \int_{\mathbb{R}} \Gamma_\nu(x-y, t-s)^2 \mathbb{E}\big[|\Delta Z(y,s)|^2\big]\,dy\,ds \\
&\le \frac{\kappa^2}{\sqrt{8\pi\nu}} \int_0^t (t - s)^{-1/2} \sup_{y\in\mathbb{R}} \mathbb{E}\big[|\Delta Z(y,s)|^2\big]\,ds.
\end{aligned}
$$

因为在 $d = 1$ 下阿贝尔核 $(t-s)^{-1/2}$ 在 $[0,t]$ 上可积（积分为 $2t^{1/2}$），迭代两次即变为有界核 $\int_0^t (t-s)^{-1/2} s^{1/2}\,ds = \frac{\pi}{2}t$，从而迭代级数对任意 $T > 0$ 超指数收敛（Volterra 型 Gronwall 引理）！同理利用 Burkholder–Davis–Gundy 不等式控制任意 $2p$ 阶矩，可得空间增量 $\mathbb{E}[|Z(x,t) - Z(y,t)|^{2p}] \lesssim_p |x-y|^p$ 及 $Z_\varepsilon \to Z$ 在局部 Hölder 拓扑下收敛。至于严格正性 $Z(x,t) > 0$，直观上源于对光滑逼近 $Z_\varepsilon = \exp(\frac{\lambda}{2\nu} h_\varepsilon) > 0$ 利用时间分段热核下界估计，证明局部极大负噪声令 $Z$ 在有限区域触零的概率以双指数速率湮灭（详见 Mueller 1991）。证毕。 $\blacksquare$

![图 29.5：一维磨光 KPZ 方程未重整化爆破 vs Cole–Hopf 精确扣除 $C_\varepsilon$ 收敛对比实验](./img/fig_29_5.png)

*图 29.5 一维磨光 KPZ 方程在紫外极限 $\varepsilon \downarrow 0$ 下的发散灾难与重整化路径收敛对比。固定同一底层白噪声样本：(a) 若直接求解光滑逼近 KPZ 方程而不减反项，界面平均高度以正比于 $\varepsilon^{-1}$ 的发散速度单向飞离，不存在任何有限极限；(b) 一旦在方程右端精确扣除定理 29.5 给出的理论重整化速度 $C_\varepsilon = \frac{\lambda\sigma^2}{4\nu}\|\eta_\varepsilon\|_{L^2}^2$，所有磨光尺度的样本轨道在路径意义下严丝合缝坍缩收敛于唯一的连续 Cole–Hopf 分形界面。*

---

### 29.3.4 $1:2:3$ 动态标度奇迹、定向聚合物与 Tracy–Widom 随机矩阵普适律

既然 Cole–Hopf 变换把非线性的 KPZ 方程 $(29.22)$ 变成了线性的乘法随机热方程 $(29.24)$，为什么在宏观长时演化 $t \to \infty$ 下，KPZ 生长界面却展现出与线性加性 Edwards–Wilkinson 方程（$t^{1/4}$ 涨落、高斯统计）截然不同的**强耦合非高斯普适行为**？

让我们从两个层面揭开这一现代数学物理最迷人的谜底：

1. **对称性锁死 $1 : 2 : 3$ 标度指数（$\alpha = 1/2,\ \beta = 1/3,\ z = 3/2$）**：
   假设在长波大时间极限下，一维 KPZ 高度涨落具有自相似动态标度（Family–Vicsek 标度假设）：当空间尺度放大 $b$ 倍（$x \mapsto b x$）、时间放大 $b^z$ 倍（$t \mapsto b^z t$）时，界面高度起伏放大 $b^\alpha$ 倍（$\delta h \mapsto b^\alpha \delta h$），其中 $\alpha$ 称为**空间粗糙度指数**，$z$ 称为**动态指数**，单点随时间生长标准差 $\delta h \sim t^{\alpha / z} =: t^\beta$ 中的 $\beta = \alpha / z$ 称为**生长指数**。
   在线性 EW 方程（$\lambda = 0$）中，抛物热扩散决定 $z_{\text{EW}} = 2$，定理 29.4 给出 $\alpha_{\text{EW}} = 1/2$，故 $\beta_{\text{EW}} = 1/4$（时空高之比为 $1 : 2 : 4$ 的倒数，即 $t^1,\ x \sim t^{1/2},\ h \sim t^{1/4}$）。
   而在非线性 KPZ 方程（$\lambda \neq 0$）中，有**两条精确不变性**联手锁死了全部指数，甚至连重整化微扰论都不需要：
   - **倾斜（伽利略）不变性（Tilt / Galilean Invariance）**：对高度场施加线性倾斜并伴随横向漂移平移

     $$
     \tilde{h}(x, t) = h(x + \lambda c t, t) + c x + \frac{\lambda}{2}c^2 t \qquad (\forall c \in \mathbb{R}),
     $$

     直接求导验证并利用白噪声 $\xi(x + \lambda c t, t) \stackrel{d}{=} \xi(x, t)$ 的分布平移不变性，可见 $\tilde{h}$ 满足具有**完全相同耦合常数 $\lambda$** 的 KPZ 方程！（对应粘性 Burgers 方程 $u = -\partial_x h$ 的伽利略速度变换）。这意味着在大尺度重整化流下，非线性系数 $\lambda$ 不受重整化修正，方程左端 $\partial_t h \sim b^{\alpha - z}$ 与非线性项 $\frac{\lambda}{2}(\partial_x h)^2 \sim b^{2\alpha - 2}$ 必须保持严格同阶标度平衡：

     $$
     \alpha - z = 2\alpha - 2 \implies \alpha + z = 2!
     $$

   - **一维空间布朗不变测度奇迹**：在一维周期环面 $\mathbb{T}_L$ 上，线性 EW 方程的定态平衡分布是空间布朗桥（即斜率 $u = -\partial_x h$ 服从空间高斯白噪声，粗糙度指数精确为 $\alpha = 1/2$）。奇迹在于：**仅在一维 $d = 1$ 下**，形式上对定态能量泛函求非线性 Burgers 输运项的漂移率时，出现全导数积分恒为零 $\int_{\mathbb{T}_L} u^2 \partial_x u\,dx = \frac{1}{3}\int_{\mathbb{T}_L} \partial_x(u^3)\,dx = 0$！严格随机分析证明，一维 KPZ 方程在局部空间增量上**原封不动继承了双边布朗运动平稳测度**，即严格锁死空间粗糙度指数

     $$
     \alpha = \frac{1}{2}!
     $$

   将 $\alpha = 1/2$ 代入倾斜恒等式 $\alpha + z = 2$，两行算术瞬间吐出黄金结果：

   $$
   z = \frac{3}{2}, \qquad \beta = \frac{\alpha}{z} = \frac{1/2}{3/2} = \frac{1}{3}! \tag{29.26}
   $$

   看！时间尺度 $\sim t^1$、横向关联长度 $\xi_\parallel(t) \sim t^{1/z} = t^{2/3}$（超扩散横向传播！因为侧向生长加速了山峰合并）、高度粗糙度标准差 $W(t) \sim t^\beta = t^{1/3}$——指数分母之比恰为 **$3 : 2 : 1$**（或幂次分子在 $t^{1/3}$ 单位下呈 **$1 : 2 : 3$ 动态标度**）！

2. **Feynman–Kac 随机介质定向聚合物与 Tracy–Widom 分布**：
   如果形式上把 `§29.1` 的 Feynman–Kac 公式 $(29.10)$ 应用于乘法随机热方程 $(29.24)$（将负势 $-V$ 替换为随机热浴势 $+\frac{\lambda\sigma}{2\nu}\xi$），那么配分函数 $Z(x,t) \sim \mathbb{E}_B\big[\exp\big(\frac{\lambda\sigma}{2\nu}\int_0^t \xi(B_s, t-s)\,ds\big)\big]$ 恰恰是一根在无序随机介质 $\xi$ 中穿行的**定向聚合物（Directed Polymer in Random Environment）**对所有可能布朗路径求玻尔兹曼指数权重的总配分函数！而自由能 $h = \frac{2\nu}{\lambda}\ln Z$ 在零温极限 $\nu \to 0$ 下退化为寻找“收集最大随机奖励的最优路径”（即第 15 章 `§15.4` Hopf–Lax 变分公式的随机首达渗流 Last-Passage Percolation 版本！）。
   正因对大量相关随机路径的能量求**极值（或软极值 $\ln \sum e^{\cdots}$）**而非求算术平均，经典中心极限定理彻底失效！经由 Johansson（2000）、Prähofer–Spohn（2000）以及 Amir–Corwin–Quastel（2011，首次对连续 KPZ 方程给出精确解公式）的辉煌突破，人们证明当 $t \to \infty$ 时：

   $$
   h_{\text{KPZ}}(0, t) = v_\infty t + (\Gamma t)^{1/3} \chi + o(t^{1/3}),
   $$

   其中渐近涨落随机变量 $\chi$ 竟然与高维重原子核及黎曼 $\zeta$ 函数零点间距背后的**大型随机埃尔米特矩阵最大特征值极限分布——Tracy–Widom 分布**（平直初值对应实对称正交系综 $F_{\mathrm{GOE}}$，尖楔初值对应复厄米幺正系综 $F_{\mathrm{GUE}}$）分毫不差！液晶湍流实验（Takeuchi–Sano 2010）甚至在实验室桌面薄膜中以四位有效数字测量到了 $F_{\mathrm{GOE}}$ 与 $F_{\mathrm{GUE}}$ 的偏度（Skewness）与峰度（Kurtosis）！

---

### 29.3.5 计算实验室：KPZ 无穷大重整化对消与离散弹道沉积标度模拟

在本节计算实验（对应全书规划脚本 `sec29_03_kpz_renormalization_universality.py`）中，我们要亲手在计算机上验证两件极具视觉震撼力的物理与数学事实：

1. **连续重整化对消实验的保结构数值设计**：
   如果直接在粗网格 $\Delta x$ 上写朴素中心差分近似斜率平方 $\frac{\lambda}{2}\big(\frac{h_{j+1} - h_{j-1}}{2\Delta x}\big)^2$，Martin Hairer（2013）曾指出一个惊人的数值陷阱：不同离散差分模板（如前向差分平方、中心差分平方与 Sasamoto–Spohn 三线性守恒格式 $\frac{\lambda}{6(\Delta x)^2}[(h_{j+1}-h_j)^2 + (h_{j+1}-h_j)(h_j-h_{j-1}) + (h_j-h_{j-1})^2]$）在 $\Delta x \to 0$ 时，因离散高频模奇偶解耦会改变有限阶漂移常数，甚至只有满足一维离散布朗平稳测度守恒的 Sasamoto–Spohn 模板才能直接收敛到真 Cole–Hopf 解！
   为了纯粹、无混淆地展示定理 29.5 中光滑磨光极限 $\varepsilon \downarrow 0$ 的重整化本质，我们在周期区间 $[0, L)$ 上铺设极细的参考傅里叶谱网格 $N_{\text{ref}} = 1024$（使得 $\Delta x_{\text{ref}} = L/N_{\text{ref}} \ll \varepsilon$，彻底消除空间离散混叠误差），固定**同一组底层时空高斯白噪声样本** $\Delta W(x, t_n)$，在频域乘以精确高斯磨光滤波器 $\hat{\eta}_\varepsilon(k) = \exp(-\frac{1}{2}\varepsilon^2 k^2)$，并用**指数时间差分一阶格式（ETD1 / 半隐式谱方法）**精确积分刚性扩散算子 $\nu \partial_x^2$。由 Parseval 恒等式，周期盒上离散高斯核的精确重整化速度常数为：

   $$
   C_\varepsilon = \frac{\lambda \sigma^2}{4\nu} \cdot \frac{1}{L} \sum_{k \in \frac{2\pi}{L}\mathbb{Z}} \big|\hat{\eta}_\varepsilon(k)\big|^2 \xrightarrow{L \gg \varepsilon} \frac{\lambda \sigma^2}{8\sqrt{\pi}\,\nu} \varepsilon^{-1}.
   $$

   代码运行将一目了然地展现：不减 $C_\varepsilon$ 时，随着 $\varepsilon$ 逐次减半，界面曲线像脱缰野马般成倍飞向高空；一旦在右端精准减去上式给出的 $C_\varepsilon$，所有不同 $\varepsilon$ 的锯齿轨迹像被无形磁铁吸住一样坍缩重合！

2. **离散弹道沉积（Ballistic Deposition）验证 $1:2:3$ 普适类**：
   为了在不解连续微积分方程的前提下直接观测 $t \gg 10^3$ 的大时间渐近标度，我们模拟俄罗斯方块式的**一维弹道沉积元胞自动机**：在宽度 $L = 4096$ 的整数晶格上，每次随机挑一列 $i$ 投下一颗边长为 $1$ 的正方体粒子；粒子垂直下落，一旦触碰到本列已有顶峰**或左右相邻列的侧壁**便立即粘附停驻，即离散更新律：

   $$
   h_i \longleftarrow \max\big( h_{i-1},\ h_i + 1,\ h_{i+1} \big).
   $$

   看那左右取最大值的粘附规则——它天然在晶格尺度上植入了“陡峭侧壁横向悬挂生长”的局部法向机制，因而无需任何人为调参便自动落入 **KPZ 普适类**！统计界面均方根粗糙度 $W(L, t) := \left\langle \sqrt{\frac{1}{L}\sum_{i=1}^L (h_i(t) - \bar{h}(t))^2} \right\rangle$，即可在双对数图上精准测出早期生长斜率 $\beta = 1/3$ 与饱和平台随系统尺寸的缩放斜率 $\alpha = 1/2$。

以下给出核心自包含计算算法代码片段（可直接阅读验证离散傅里叶重整化公式与弹道沉积更新核）：

```python
import numpy as np

def solve_mollified_kpz_spectral(L=16.0, N=1024, T=0.4, dt=2e-4,
                                 nu=0.5, lam=2.0, sigma=1.0,
                                 eps_list=(0.16, 0.08, 0.04, 0.02), seed=42):
    """在同一底层白噪声样本下，对比不同磨光尺度 eps 的未重整化与重整化 KPZ 演化"""
    rng = np.random.default_rng(seed)
    dx = L / N
    x = np.linspace(0.0, L, N, endpoint=False)
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    steps = int(round(T / dt))
    # 预先生成底层时空高斯白噪声傅里叶增量: dW_hat(k) = FFT(N(0, dt/dx) * dx)
    dW_phys = rng.normal(0.0, np.sqrt(dt / dx), size=(steps, N))
    h0 = 0.5 * np.sin(2.0 * np.pi * x / L)          # 平滑确定性初值
    lin_exp = np.exp(-nu * (k ** 2) * dt)            # 精确热半群算子
    etd_phi = np.where(k == 0, dt, (1.0 - lin_exp) / (nu * (k ** 2) + 1e-30))

    raw_profiles, renorm_profiles = {}, {}
    for eps in eps_list:
        eta_hat = np.exp(-0.5 * (eps ** 2) * (k ** 2))          # 高斯磨光核频谱
        # 定理 29.5 精确解析重整化速度反项 C_eps (周期盒离散 Parseval 精确和)
        C_eps = (lam * (sigma ** 2) / (4.0 * nu * L)) * np.sum(eta_hat ** 2)
        h_raw_hat = np.fft.fft(h0.copy())
        h_ren_hat = np.fft.fft(h0.copy())
        for n in range(steps):
            xi_dt_hat = sigma * eta_hat * np.fft.fft(dW_phys[n])
            for h_hat, c_shift in ((h_raw_hat, 0.0), (h_ren_hat, C_eps)):
                hx = np.fft.ifft(1j * k * h_hat).real
                nl_hat = np.fft.fft(0.5 * lam * (hx ** 2) - c_shift)
                h_hat[:] = lin_exp * h_hat + etd_phi * nl_hat + lin_exp * xi_dt_hat
        raw_profiles[eps] = np.fft.ifft(h_raw_hat).real
        renorm_profiles[eps] = np.fft.ifft(h_ren_hat).real
    return x, raw_profiles, renorm_profiles

def simulate_ballistic_deposition_width(L=4096, n_layers=2048, n_ensembles=16, seed=7):
    """一维弹道沉积元胞自动机：测量界面粗糙度 W(t) 随沉积层数 t (MC steps) 的 1/3 幂律生长"""
    rng = np.random.default_rng(seed)
    record_t = np.unique(np.geomspace(1, n_layers, 45).astype(int))
    widths = np.zeros((n_ensembles, len(record_t)))
    for m in range(n_ensembles):
        h = np.zeros(L, dtype=np.int64)
        rec_idx = 0
        for t in range(1, n_layers + 1):
            cols = rng.integers(0, L, size=L)        # 1 个蒙特卡洛时间步 = L 次随机沉积
            for c in cols:
                h[c] = max(h[(c - 1) % L], h[c] + 1, h[(c + 1) % L])
            if rec_idx < len(record_t) and t == record_t[rec_idx]:
                widths[m, rec_idx] = np.std(h)
                rec_idx += 1
    return record_t, widths.mean(axis=0)
```

![图 29.6：KPZ 普适类 $1:2:3$ 动态标度律与弹道沉积数值双对数标度验证](./img/fig_29_6.png)

*图 29.6 一维 KPZ 普适类的微观离散实现、$1:2:3$ 动态标度坍缩与 Tracy–Widom 非高斯涨落验证。(a) 弹道沉积侧向粘附机制自发演化出宽拱尖谷粗糙界面。(b) 不同系统尺寸下界面粗糙度 $W(L,t)$ 完美遵循生长指数 $\beta = 1/3$（显著快于线性 EW 模型的 $\beta_{\text{EW}} = 1/4$），并在重标度坐标 $(t/L^{3/2},\, W/L^{1/2})$ 下坍缩为普适 Family–Vicsek 曲线，证实动态指数 $z = 3/2$ 与空间粗糙指数 $\alpha = 1/2$。(c) 半对数坐标下的归一化高度涨落直方图展现出明显非对称偏斜，与随机矩阵理论中的 Tracy–Widom $\mathrm{GOE}$ 极限分布严丝合缝吻合。*

---

## 29.4 现代分析王冠：亚临界判据与 Hairer 正则性结构（Regularity Structures）几何思想

### 29.4.1 走出 Cole–Hopf 代数巧合：三维铁磁临界涨落与动态 $\Phi^4_3$ 方程的绝境

在 `§29.3` 中，我们借助精妙绝伦的指数变量替换 $Z = \exp\big(\frac{\lambda}{2\nu} h\big)$，奇迹般地将奇异非线性的 KPZ 方程化归为线性的乘法随机热方程。然而，任何一位诚实的数学家与物理学家都无法回避灵魂拷问：**Cole–Hopf 变换只是一个可遇而不可求的孤立代数巧合！**

哪怕对一维 KPZ 方程做一丁点最自然的物理扰动——例如纸张湿度不均或各向异性介质导致侧向生长系数依赖高度 $\partial_t h = \nu\partial_x^2 h + \frac{\lambda(h)}{2}(\partial_x h)^2 + \xi$，或者考察多分量耦合界面方程组——指数变换瞬间失灵，非线性导数平方再也无法与二阶拉普拉斯项合并相消！

更严峻的挑战来自现代统计物理与量子场论的核心圣杯——**三维铁磁体居里临界点涨落与欧氏量子场论随机量化（Parisi–Wu 1981）**。
想象一块三维铁磁晶体被加热到铁磁有序相与顺磁无序相交界的**居里临界温度 $T_c$** 附近。宏观粗粒化局域磁化强度场 $u(x, t)$（$x \in \mathbb{R}^d$）受控于金兹堡-朗道-威尔逊（Ginzburg–Landau–Wilson）双阱自由能泛函

$$
\mathcal{E}[u] = \int_{\mathbb{R}^d} \left( \frac{1}{2}|\nabla u(x)|^2 + \frac{1}{4} u(x)^4 + \frac{\mu}{2} u(x)^2 \right) dx. \tag{29.27}
$$

与此同时，在建构量子场论（Constructive Quantum Field Theory）中，物理学家渴望在连续欧氏时空上严格构造服从形式吉布斯路径积分测度 $d\nu(u) = \mathcal{Z}^{-1} e^{-\mathcal{E}[u]}\,\mathcal{D}u$ 的相互作用玻色标量场（即著名的 $\Phi^4_d$ 场论）。1981 年，Giorgio Parisi 与吴咏时（Yong-Shi Wu）提出**随机量化纲领（Stochastic Quantization）**：让场 $u(x,t)$ 沿着自由能泛函 $\mathcal{E}[u]$ 的负 $L^2$ 变分梯度下降，并注入时空高斯白噪声 $\xi(x,t)$ 模拟热浴/真空涨落，其定态不变测度恰恰就是目标场论测度 $e^{-\mathcal{E}[u]}\,\mathcal{D}u$！取临界无质量参数 $\mu = 0$，这便生长出了大名鼎鼎的**动态 $\Phi^4_d$ 方程（随机 Allen–Cahn 方程）**：

$$
\partial_t u(x, t) = \Delta u(x, t) - u(x, t)^3 + \xi(x, t), \qquad (x, t) \in \mathbb{R}^d \times (0, \infty). \tag{29.28}
$$

这里没有任何指数变换可以把三次幂 $-u^3$ 变没！让我们随着空间维数 $d$ 拾级而上，亲眼目睹分析困难如何一步步升级为绝境：

- **一维 $d = 1$（平凡经典区）**：由定理 29.4，线性随机热卷积记为树符号 $\uparrow(x,t) := \int_0^t \int_{\mathbb{R}^d} \Gamma(x-y, t-s)\,\xi(dy,ds)$，在 $d=1$ 时 $\uparrow \in C^{0, \frac{1}{2}-\varepsilon}$ 是真正的连续函数，立方项 $u^3$ 是普通连续函数自乘，无需任何重整化即可经典求解。
- **二维 $d = 2$（Da Prato–Debussche 分裂与一阶 Wick 重整化，2003）**：在 $d=2$ 时，$\uparrow \in \mathcal{C}^{-\varepsilon}_{\mathfrak{s}}$ 对数发散（定理 29.4 第二条），故 $u^3$ 直接无定义！但意大利数学家 Da Prato 与法国数学家 Debussche 想出了一招漂亮的外科剥离术：既然解的最粗糙部分完全来自线性噪声卷积 $\uparrow$，不妨令 $u = \uparrow + v$，求光滑余项 $v$ 的方程！
  将 $(\uparrow + v)^3 = \uparrow^3 + 3\uparrow^2 v + 3\uparrow v^2 + v^3$ 展开，坏消息集中在纯高斯噪声幂次 $\uparrow^2$ 与 $\uparrow^3$ 上。若先用尺度 $\varepsilon$ 磨光得 $\uparrow_\varepsilon$，记单点发散方差为 $C_\varepsilon := \mathbb{E}[\uparrow_\varepsilon^2] \asymp |\ln \varepsilon| \to +\infty$，概率论中的**埃尔米特多项式 Wick 正规序重整化**指出：只要减去收缩自关联反项，定义

  $$
  :\!\uparrow_\varepsilon^2\!: \,:= \uparrow_\varepsilon^2 - C_\varepsilon, \qquad :\!\uparrow_\varepsilon^3\!: \,:= \uparrow_\varepsilon^3 - 3 C_\varepsilon \uparrow_\varepsilon,
  $$

  这两个去除了紫外均值漂移的随机对象便在 $\varepsilon \downarrow 0$ 时分别于 $\mathcal{C}^{-2\varepsilon}_{\mathfrak{s}}$ 与 $\mathcal{C}^{-3\varepsilon}_{\mathfrak{s}}$ 中良定收敛！注意将 $-u_\varepsilon^3$ 中的 $\uparrow_\varepsilon^3 + 3\uparrow_\varepsilon^2 v_\varepsilon$ 替换为 Wick 幂次，刚好等价于在原方程右端加上一项无穷大线性反项 $+3 C_\varepsilon (\uparrow_\varepsilon + v_\varepsilon) = +3 C_\varepsilon u_\varepsilon$（物理意义极其清晰：热涨落试图破坏磁有序，必须将裸质量参数向负无穷深井回调 $\mu_\varepsilon = -3 C_\varepsilon \to -\infty$，才能正好锚定在宏观居里临界点上！）。此时余项方程变为

  $$
  \partial_t v - \Delta v = -:\!\uparrow^3\!: - 3:\!\uparrow^2\!: v - 3\uparrow v^2 - v^3.
  $$

  由于右端最粗糙的源项为 $-:\!\uparrow^3\!: \in \mathcal{C}^{-3\varepsilon}_{\mathfrak{s}}$，热算子 $+2$ 阶 Schauder 磨光一举将余项 $v$ 托举至极高光滑度 $v \in \mathcal{C}^{2 - 3\varepsilon}_{\mathfrak{s}}$！检验交叉乘积 $:\!\uparrow^2\!: \cdot v$ 的正则性阶数之和：$(-2\varepsilon) + (2 - 3\varepsilon) = 2 - 5\varepsilon > 0$，稳稳跨过 Bony 乘积门槛 $(29.20)$，二维 $\Phi^4_2$ 迎刃而解！

- **三维真实物理空间 $d = 3$（经典泛函分析的滑铁卢！）**：现在踏入我们赖以生存的三维空间 $d = 3$！由定理 29.4 第三条，线性卷积跌至负半阶分布 $\uparrow \in \mathcal{C}^{-\frac{1}{2}-\varepsilon}_{\mathfrak{s}}$。即便同样实施一阶 Wick 重整化（此时 $C_\varepsilon^{(1)} = \mathbb{E}[\uparrow_\varepsilon^2] \asymp \varepsilon^{-1}$ 呈线性紫外爆炸），重整化后的二次与三次 Wick 树（分别简记为符号 $\vee := :\!\uparrow^2\!:$ 与 $\psi := :\!\uparrow^3\!:$）粗糙度仍然高达：

  $$
  \vee \in \mathcal{C}^{-1 - 2\varepsilon}_{\mathfrak{s}}, \qquad \psi \in \mathcal{C}^{-\frac{3}{2} - 3\varepsilon}_{\mathfrak{s}}!
  $$

  再试一次 Da Prato–Debussche 剥离 $u = \uparrow + v$！在余项方程 $\partial_t v - \Delta v = -\psi - 3\vee v - 3\uparrow v^2 - v^3$ 中，右端首项 $-\psi$ 的正则性低达 $-\frac{3}{2} - 3\varepsilon$；热算子竭尽全力提升 $+2$ 阶，也最多只能让余项 $v$ 爬升到 $-\frac{3}{2} - 3\varepsilon + 2 = +\frac{1}{2} - 3\varepsilon$，即 $v \in \mathcal{C}^{\frac{1}{2}-3\varepsilon}_{\mathfrak{s}}$！
  现在，请看紧挨在旁边的交叉乘积项 **$-3 \vee \cdot v$**，代入 Bony 乘积铁律 $(29.20)$：

  $$
  \gamma(\vee) + \gamma(v) = (-1 - 2\varepsilon) + \left(\frac{1}{2} - 3\varepsilon\right) = -\frac{1}{2} - 5\varepsilon < 0!!
  $$

  **彻底死锁！** 哪怕继续剥离第二层显式树 $v = -\mathcal{I}(\psi) + w$（其中 $\mathcal{I} = (\partial_t - \Delta)^{-1}$），在下一层方程中又会跳出乘积 $-3 \vee \cdot \big(-3\mathcal{I}(\vee w)\big)$——其中 $\mathcal{I}(\vee) \in \mathcal{C}^{1 - 2\varepsilon}_{\mathfrak{s}}$ 虽可导，但 $\vee \in \mathcal{C}^{-1 - 2\varepsilon}_{\mathfrak{s}}$ 依然令 $\vee \cdot \mathcal{I}(\vee w)$ 的正则性之和卡死在 $(-1 - 2\varepsilon) + (1 - 2\varepsilon) = -4\varepsilon < 0$！更致命的是，$-3\vee \cdot (-\mathcal{I}(\psi))$ 内部自收缩还会激发出量子场论著名的**二圈“日落费曼图（Sunset Diagram）”对数紫外发散** $C_\varepsilon^{(2)} \asymp |\ln \varepsilon|$！自 1981 年起整整三十三年间，三维动态 $\Phi^4_3$ 方程的局部适定性成了横亘在概率论与偏微分方程之间的一座天堑。

---

### 29.4.2 标度亚临界黄金判据：为什么微观紫外世界依然有救？

既然在 $d=3$ 时无穷多层非线性耦合都在负正则性泥潭里纠缠，我们凭什么相信 $\Phi^4_3$ 方程有普适连续极限，而到了四维 $\Phi^4_4$ 或五维 $\Phi^4_5$ 却真的不可救药？答案再次回到贯穿本书第 1 章 `§1.5`、第 11 章 `§11.2` 与第 20 章的至高罗盘——**标度变换对称性（Scaling Analysis）**！

让我们拿起一台放大倍数为 $\delta^{-1}$ 的抛物时空显微镜（$\delta \downarrow 0$ 聚焦观察极小紫外尺度），作抛物坐标重标度 $x = \delta \hat{x},\ t = \delta^2 \hat{t}$。由白噪声协方差 $(29.12)$ 的齐次性 $\delta(\delta\hat{x})\delta(\delta^2\hat{t}) = \delta^{-(d+2)}\delta(\hat{x})\delta(\hat{t})$，重标度后的白噪声满足分布等价：

$$
\xi(\delta \hat{x}, \delta^2 \hat{t}) \stackrel{d}{=} \delta^{-\frac{d+2}{2}} \hat{\xi}(\hat{x}, \hat{t}),
$$

其中 $\hat{\xi}$ 仍是一份标准时空高斯白噪声。为了让方程的**线性扩散骨架与白噪声驱动源在所有微小尺度上保持精确 $O(1)$ 平衡**，我们必须按定理 29.4 的自由场指数对未知场作振幅缩放：$u(x, t) = \delta^{\frac{2-d}{2}} \hat{u}(\hat{x}, \hat{t})$（此时 $\partial_t u - \Delta u = \delta^{-\frac{d+2}{2}}(\partial_{\hat{t}}\hat{u} - \Delta_{\hat{x}}\hat{u})$，与噪声幂次完美齐平！）。

现在把这一自由场缩放代入非线性方程，检阅非线性项前面的尺度因子 $\delta^{\theta_*}$ 在 $\delta \downarrow 0$ 时的命运：

**定义 29.3（奇异 SPDE 的局部标度亚临界黄金判据 Local Subcriticality）** 设半线性抛物随机偏微分方程形如 $\partial_t u = \nu\Delta u + F(u, \nabla u, \dots) + \sigma\xi$。在保持线性主部 $\partial_t u - \nu\Delta u$ 与噪声源 $\sigma\xi$ 分布不变的抛物放大变换 $(x,t) = (\delta\hat{x}, \delta^2\hat{t}),\ u = \delta^{\frac{2-d}{2}}\hat{u}$ 下，若经重整化消去常数项后，非线性项相对线性噪声项带有一个**严格正幂次的紫外阻尼因子** $\delta^{\theta_*}$（$\theta_* > 0$），使得当 $\delta \downarrow 0$ 时非线性有效耦合强度形式上趋于零，则称该奇异 SPDE 是**局部标度亚临界的（Locally Subcritical）**（对应量子场论中的**超可重整性 Super-renormalizability**）；若 $\theta_* = 0$ 称为**临界（Critical）**；若 $\theta_* < 0$ 称为**超临界（Supercritical）**。

用这把标度黄金尺一量，两大前沿方程的命运立判分明：
1. **动态 $\Phi^4_d$ 方程** $\partial_t u = \Delta u - u^3 + \xi$：三次项缩放为 $u^3 = \delta^{\frac{3(2-d)}{2}}\hat{u}^3$，两边同乘 $\delta^{\frac{d+2}{2}}$ 约去线性主部因子，得到微观放大方程：

   $$
   \partial_{\hat{t}} \hat{u} = \Delta_{\hat{x}} \hat{u} - \delta^{4 - d} \hat{u}^3 + \hat{\xi}! \tag{29.29}
   $$

   看指数 $\theta_* = 4 - d$！当 **$d < 4$（即 $d = 1, 2, 3$）时，$\theta_* = 4 - d > 0$，严格亚临界**！特别在三维 $d = 3$ 中，微观放大尺度 $\delta$ 每缩小十倍，非线性三次自相互作用相对白噪声就减弱十倍（$\delta^1 \to 0$）！而在四维 $d = 4$ 时 $\theta_* = 0$ 处于临界分水岭（导致连续极限坍缩为无相互作用高斯自由场，即 Aizenman 与 2022 菲尔兹奖得主 Duminil-Copin 严格证明的四维场论平庸性定理！）；$d \ge 5$ 则彻底超临界。
2. **$d$ 维 KPZ 界面生长方程** $\partial_t h = \nu\Delta h + \frac{\lambda}{2}|\nabla h|^2 + \sigma\xi$：梯度平方缩放为 $|\nabla_x h|^2 = \delta^{-2} \cdot \delta^{2-d} |\nabla_{\hat{x}}\hat{h}|^2 = \delta^{-d}|\nabla_{\hat{x}}\hat{h}|^2$，两边同乘 $\delta^{\frac{d+2}{2}}$ 得：

   $$
   \partial_{\hat{t}} \hat{h} = \nu\Delta_{\hat{x}} \hat{h} + \delta^{\frac{2 - d}{2}} \frac{\lambda}{2} |\nabla_{\hat{x}} \hat{h}|^2 + \sigma\hat{\xi}! \tag{29.30}
   $$

   看指数 $\theta_* = \frac{2 - d}{2}$！**一维 KPZ（$d = 1$）具有正幂次阻尼 $\delta^{1/2} \to 0$，严格亚临界**！而二维 KPZ（$d = 2$）恰好踩在临界刀锋 $\theta_* = 0$ 上，$d \ge 3$ 则是强耦合超临界相变区！

![图 29.7：奇异 SPDE 的微观放大镜——亚临界 vs 超临界标度流动相图](./img/fig_29_7.png)

*图 29.7 奇异随机偏微分方程的局部标度亚临界判据与维数疆域图。在保持线性热扩散主部与时空高斯白噪声分布不变的抛物微观放大变换 $(x,t) = (\delta\hat{x}, \delta^2\hat{t})$ 下，非线性项获得相对尺度幂因子 $\delta^{\theta_*}$。当且仅当 $\theta_* > 0$（亚临界绿区，涵盖一维 KPZ $d<2$ 与三维动态场论 $\Phi^4_3$ $d<4$）时，微观紫外极限渐近由线性随机热方程主导，使得负阶发散分形树仅有有限棵，从而允许通过有限个重整化反项锁定普适宏观极限。*

---

### 29.4.3 Martin Hairer 正则性结构的几何灵魂：在随机分形森林上重建泰勒微积分！

亚临界判据 $(29.29)$–$(29.30)$ 揭示了一个令人振奋却又极其吊诡的几何事实：既然在三维 $\Phi^4_3$ 或一维广义 KPZ 中，当尺度 $\delta \downarrow 0$ 时非线性耦合渐近趋于零，**那么解 $u$ 在每一个时空点 $z_0 = (x_0, t_0)$ 极小邻域内的精细分形锯齿纹理，必然几乎完全由白噪声 $\xi$ 生成的有限个微扰迭代块所刻画！**

2014 年，奥地利数学家马丁·海尔（Martin Hairer）发表了长达 230 页的划时代巨著 *A Theory of Regularity Structures*（并凭此荣膺同年菲尔兹奖），一举击穿了困扰学界三十余年的奇异 SPDE 屏障。剥去繁复的霍普夫代数（Hopf Algebra）外衣，**正则性结构的核心思想纯粹得宛如一首微分几何诗篇**——

让我们先问一个最本源的问题：**在经典光滑世界里，说一个函数 $f(z)$ 在点 $z_0$ 附近属于高阶光滑类 $C^\gamma$（例如 $\gamma \in (1, 2)$），几何本质是什么？**
它的本质是：在基点 $z_0$ 处存在一张由光滑多项式基底 $\{\mathbf{1},\, X_1, \dots, X_d\}$（其中 $X_i$ 在基点 $z_0$ 处被实现为坐标偏离函数 $x_i - x_{0,i}$）张成的**局部仿射切平面**

$$
P_{z_0}(z) = c_0(z_0)\cdot 1 + \sum_{i=1}^d c_i(z_0)(x_i - x_{0,i}),
$$

使得真函数 $f(z)$ 与局部切平面模板 $P_{z_0}(z)$ 的贴合残差具有高于一阶的极小衰减 $|f(z) - P_{z_0}(z)| \lesssim |z - z_0|_{\mathfrak{s}}^\gamma$！

现在回到粗糙随机世界（如 $\Phi^4_3$ 的解 $u \in \mathcal{C}^{-1/2-}$，或 KPZ 的解 $h \in \mathcal{C}^{1/2-}$）：它们在每一点都长满了尖锐的分形毛刺，无论你怎么调整光滑平面的倾角 $c_i(z_0)$，光滑平面与分形锯齿的误差永远卡死在低阶粗糙度上，一步也迈不过去！
**Hairer 的惊世之问是：既然解在小尺度下长得像白噪声热卷积树 $\uparrow$、三次响应树 $-\mathcal{I}(\psi)$ 等等，我们为什么非要强迫一个分形怪兽去贴合光滑的泰勒多项式 $\{1, x-x_0\}$？！为什么不能把白噪声自身编织出的这有限几棵“随机分形小树”直接请进局部基底，与经典多项式并肩组成一套定制的“分形泰勒标架”？！**

一旦换上这套与解同频共振的局部随机分形基底，奇迹瞬间发生：粗糙锯齿与粗糙锯齿严丝合缝地相互抵消，原本处处不可微、甚至连函数都不是的奇异场 $u$，**相对于这套随机分形移动标架，瞬间变成了光滑阶数 $\gamma > 1$ 的“超光滑射流截面”**！

下面，我们用三个层次分明的定义与核心重构定理，透明勾勒这一现代分析杰作的严谨骨骼。

**定义 29.4（抽象正则性结构 $\mathscr{T} = (A, \mathcal{T}, G)$——分形射流丛的代数骨架）** 一个**正则性结构**由如下三元组构成：
1. **齐次度指标集（Index Set）$A \subset \mathbb{R}$**：包含 $0 \in A$，**下方有界**（$\inf A > -\infty$，正是定义 29.3 标度亚临界性的代数体现——每多迭代一次非线性项，正阻尼因子 $\delta^{\theta_*}$ 就把新生成分形树的齐次度向正方向推高 $\theta_* > 0$，绝不会向 $-\infty$ 坠落！），且**局部有限**（对任意有限截断阶 $\gamma$，$A \cap (-\infty, \gamma)$ 仅含有限个数值！）。
2. **分次模型空间（Model Space）$\mathcal{T} = \bigoplus_{\beta \in A} \mathcal{T}_\beta$**：每个齐次度子空间 $\mathcal{T}_\beta$ 是带范数 $\|\cdot\|_\beta$ 的有限维向量空间（其中 $\mathcal{T}_0 \cong \mathbb{R}\mathbf{1}$ 由单位元 $\mathbf{1}$ 张成）。在奇异 SPDE 应用中，$\mathcal{T}$ 的一组标准基由**多项式符号** $X^k$（抛物度数为 $|k|_{\mathfrak{s}} = k_1 + \dots + k_d + 2 k_0$）与**有根装饰分形树符号** $\tau$ 共同组成！以三维 $\Phi^4_3$ 为例，记圆点 $\Xi = \bullet$ 代表白噪声（度数 $|\bullet|_{\mathfrak{s}} = -\frac{5}{2} - \varepsilon$），竖直边 $\mathcal{I}(\cdot)$ 代表热核卷积提升算子（度数 $+2$），树枝在根节点汇合代表形式逐点乘积（度数相加），则低于 $+1$ 阶的全部基元屈指可数：

   $$
   \begin{aligned}
   \mathcal{T}_{-\frac{5}{2}-\varepsilon} &= \operatorname{span}\{\bullet\},\quad & \mathcal{T}_{-\frac{3}{2}-3\varepsilon} &= \operatorname{span}\{\psi = \mathcal{I}(\bullet)^3\},\quad & \mathcal{T}_{-1-2\varepsilon} &= \operatorname{span}\{\vee = \mathcal{I}(\bullet)^2\}, \\
   \mathcal{T}_{-\frac{1}{2}-5\varepsilon} &= \operatorname{span}\{\mathcal{I}(\psi)\vee\},\quad & \mathcal{T}_{-\frac{1}{2}-\varepsilon} &= \operatorname{span}\{\uparrow = \mathcal{I}(\bullet)\},\quad & \mathcal{T}_{-4\varepsilon} &= \operatorname{span}\{\mathcal{I}(\vee)\vee\}, \\
   \mathcal{T}_0 &= \operatorname{span}\{\mathbf{1}\},\quad & \mathcal{T}_{\frac{1}{2}-3\varepsilon} &= \operatorname{span}\{\mathcal{I}(\psi)\},\quad & \mathcal{T}_1 &= \operatorname{span}\{X_1, X_2, X_3\}\ (\text{及 }\mathcal{I}(\vee)\in\mathcal{T}_{1-2\varepsilon}).
   \end{aligned}
   $$

3. **结构群（Structure Group）$G \subset \mathrm{GL}(\mathcal{T})$**：$\mathcal{T}$ 上的一组线性自同构群，刻画当局部展开的**参考基点从 $z'$ 移动到 $z$** 时，基底向量如何发生重中心化（Recentering）坐标变换！正如经典多项式换基点 $(y - x')^2 = (y - x)^2 + 2(x - x')(y - x) + (x - x')^2 \cdot 1$ 只会多出**严格更低阶**的项，任何群元 $\Gamma \in G$ 保持单位元不变（$\Gamma \mathbf{1} = \mathbf{1}$）且严格满足**幂零上三角降阶律**：

   $$
   \Gamma \tau - \tau \in \mathcal{T}_{< \beta} := \bigoplus_{\alpha \in A,\, \alpha < \beta} \mathcal{T}_\alpha \qquad (\forall \beta \in A,\ \tau \in \mathcal{T}_\beta). \tag{29.31}
   $$

抽象树符号本身只是纸面上的积木图样；要让它们真正贴合时空流形上的随机场，我们需要通过一个**模型（Model）**把每个抽象符号 $\tau$ 在每个基点 $z$ 处具象化为真实的广义函数 $\Pi_z \tau \in \mathcal{D}'(\mathbb{R}^{d+1})$（要求在基点 $z$ 处“归零校准”，如 $\Pi_z X_i(y,s) = y_i - x_i$，$\Pi_z \uparrow(y,s) = (\Gamma * \xi)(y,s) - (\Gamma * \xi)(z)$）。

**定义 29.5（允许模型 $(\Pi, \Gamma)$ 与模分布空间 $\mathcal{D}^\gamma$——随机流形上的分形泰勒射流）**
1. **模型（Model）$(\Pi, \Gamma)$**：由一族以时空点 $z \in \mathbb{R}^{d+1}$ 为脚标的连续线性实现映射 $\Pi_z : \mathcal{T} \to \mathcal{D}'(\mathbb{R}^{d+1})$ 与双点基变换映射 $\Gamma_{z z'} \in G$ 组成，满足精确代数协变律

   $$
   \Pi_z \Gamma_{z z'} = \Pi_{z'}, \qquad \Gamma_{z z'} \Gamma_{z' z''} = \Gamma_{z z''},
   $$

   以及紧集 $K \subset \mathbb{R}^{d+1}$ 上的一致解析抛物缩放界（对一切 $\tau \in \mathcal{T}_\beta,\ \alpha < \beta,\ \varphi \in \mathcal{B}_r,\ \delta \in (0,1]$）：

   $$
   \big|\langle \Pi_z \tau, \varphi_z^\delta\rangle\big| \lesssim_K \delta^\beta \|\tau\|_\beta, \qquad \|\Gamma_{z z'} \tau\|_\alpha \lesssim_K |z - z'|_{\mathfrak{s}}^{\beta - \alpha} \|\tau\|_\beta. \tag{29.32}
   $$

2. **$\gamma$ 阶模分布空间（Space of Modelled Distributions）$\mathcal{D}^\gamma(\mathscr{T}; \Gamma)$**（$\gamma \in \mathbb{R}$）：映射 $\Phi : \mathbb{R}^{d+1} \to \mathcal{T}_{< \gamma}$ 称为属于 $\mathcal{D}^\gamma_{\text{loc}}$，若在将 $z'$ 处的分形泰勒系数沿结构群 $\Gamma_{z z'}$ 平行移动到邻近点 $z$ 后，各阶分量 $\beta < \gamma$ 的匹配误差均精确遵循经典 $C^\gamma$ 泰勒余项幂律：

   $$
   \big\|\Phi(z) - \Gamma_{z z'}\Phi(z')\big\|_\beta \lesssim_K |z - z'|_{\mathfrak{s}}^{\gamma - \beta} \qquad (\forall z, z' \in K,\ \beta < \gamma). \tag{29.33}
   $$

> **【几何透视：一行公式看懂 $(29.33)$ 如何推广经典 $C^{1,\gamma-1}$ 空间！】**
> 不妨在纯多项式结构 $\mathcal{T} = \operatorname{span}\{\mathbf{1}, X_1, \dots, X_d\}$（无噪声！）上检验 $(29.33)$，设 $\gamma \in (1, 2)$。任意截面形如 $\Phi(z) = f(z)\mathbf{1} + \mathbf{g}(z)\cdot \mathbf{X}$。基点变换由 $\Pi_z \mathbf{X}(y) = y - x = (y - x') + (x' - x) = \Pi_{z'}(\mathbf{X} - (x - x')\mathbf{1})$ 强制给出 $\Gamma_{z z'}\mathbf{1} = \mathbf{1}$ 及 $\Gamma_{z z'}\mathbf{X} = \mathbf{X} + (x - x')\mathbf{1}$。将其代入 $(29.33)$：
> - 在 $\beta = 1$（$\mathbf{X}$ 分量）上：$|\mathbf{g}(z) - \mathbf{g}(z')| \lesssim |z - z'|_{\mathfrak{s}}^{\gamma - 1}$；
> - 在 $\beta = 0$（$\mathbf{1}$ 分量）上：$|f(z) - f(z') - \mathbf{g}(z')\cdot(x - x')| \lesssim |z - z'|_{\mathfrak{s}}^{\gamma - 0} = |z - z'|_{\mathfrak{s}}^\gamma$！
> 由于 $\gamma > 1$，第二式立刻锁死系数向量 $\mathbf{g}(z)$ 必须是 $f$ 的真实空间梯度 $\nabla f(z)$，而 $\Phi(z)$ 就是 $f$ 的一阶泰勒射流！现在将多项式换成随机分形树 $(29.31)$，$(29.33)$ 便在不求任何古典导数的前提下，为负阶奇异随机场装备了高阶可微切丛截面！

有了每一座山头 $z$ 上的局部随机分形切平面近似 $\Pi_z \Phi(z) \in \mathcal{D}'$，怎样把这无穷多个各自为政的局部奇异分布无缝“缝合”成一个唯一的全局广义函数解？这就是整个理论皇冠上的明珠——**重构定理（Reconstruction Theorem）**。

**定理 29.6（Hairer 重构定理，2014）** 设 $\mathscr{T} = (A, \mathcal{T}, G)$ 为任一正则性结构，$(\Pi, \Gamma)$ 为其上的一个允许模型。若模阶数严格为正 **$\gamma > 0$**，则存在**唯一**的连续线性算子（称为**重构算子 Reconstruction Operator**）

$$
\mathcal{R} : \mathcal{D}^\gamma_{\text{loc}}(\mathscr{T}; \Gamma) \longrightarrow \mathcal{D}'(\mathbb{R}^{d+1}),
$$

使得重构出的全局广义函数 $\mathcal{R}\Phi$ 在**每一个**时空点 $z \in \mathbb{R}^{d+1}$ 的小尺度邻域内，都以高达 $\delta^\gamma$ 的精度逼近该点的局部模型展开 $\Pi_z \Phi(z)$：

$$
\big|\big\langle \mathcal{R}\Phi - \Pi_z \Phi(z),\, \varphi_z^\delta \big\rangle\big| \lesssim_K \delta^\gamma \qquad (\forall z \in K,\ \varphi \in \mathcal{B}_r,\ \delta \in (0, 1]). \tag{29.34}
$$

进一步，重构算子 $\mathcal{R}\Phi$ 关于射流截面 $\Phi$ 与底层随机模型 $(\Pi, \Gamma)$ 满足局部双线性/局部 Lipschitz 连续依赖估计！（反之，若 $\gamma \le 0$，满足 $(29.34)$ 的广义函数仍存在但**唯一性彻底失效**。）

**【证明几何策略 / 二进多尺度缝合透视】** 请欣赏分析学中最震撼人心的一幕：哪怕 $\Pi_z \Phi(z)$ 中含有像 $\psi \in \mathcal{C}^{-3/2-}$ 或 $\Xi \in \mathcal{C}^{-5/2-}$ 这样在单点剧烈发散的负阶奇异分布，为什么仅凭 **$\gamma > 0$** 就能无条件锁定唯一全局分布？！
1. **五行透明证出唯一性**：假设有两个全局分布 $T_1, T_2 \in \mathcal{D}'$ 同时满足局部逼近界 $(29.34)$，作差令 $D := T_1 - T_2$，则恼人的奇异项 $\Pi_z \Phi(z)$ 被一刀减光，对一切点 $z$ 和小尺度 $\delta$ 均有 $|\langle D, \varphi_z^\delta\rangle| \lesssim \delta^\gamma$！任取宏观检验探针 $\psi \in C_c^\infty(\mathbb{R}^{d+1})$，用尺度为 $\delta$ 的光滑抛物网格单位分解将其拆成 $N_\delta \asymp \delta^{-(d+2)}$ 个微小驼峰之和：$\psi = \sum_{m=1}^{N_\delta} c_m \delta^{d+2} \varphi_{z_m}^\delta$（注意 $(29.14)$ 中 $\varphi_z^\delta$ 带了体积归一化因子 $\delta^{-(d+2)}$，故乘回 $\delta^{d+2}$ 后系数 $|c_m| \lesssim \|\psi\|_{C^r}$ 一致有界！）。直接求配对上界：

   $$
   \big|\langle T_1 - T_2, \psi\rangle\big| \le \sum_{m=1}^{N_\delta} |c_m|\,\delta^{d+2}\,\big|\langle D, \varphi_{z_m}^\delta\rangle\big| \lesssim \underbrace{\delta^{-(d+2)}}_{\text{盒子个数 } N_\delta} \cdot \underbrace{\delta^{d+2}}_{\text{单盒体积权重}} \cdot \delta^\gamma = \delta^\gamma!
   $$

   体积因子 $\delta^{-(d+2)}$ 与 $\delta^{d+2}$ **精准相消**！只要 **$\gamma > 0$**，令显微镜孔径 $\delta \downarrow 0$，右端 $\delta^\gamma \to 0$，立即推出 $\langle T_1 - T_2, \psi\rangle = 0$，即 $T_1 \equiv T_2$！同时这也一针见血解释了为什么 $\gamma = 0$ 时唯一性立刻崩塌：任何非零有界光滑函数 $g \in C_b^\infty$ 都天然满足 $|\langle g, \varphi_z^\delta\rangle| \le \|g\|_{L^\infty}\|\varphi\|_{L^1} = O(\delta^0)$，故在 $\gamma \le 0$ 时可随意叠加任意光滑背景函数而不违反 $(29.34)$！
2. **多尺度伸缩级数构造存在性（Meyer 小波缝合）**：取紧支高阶消失矩抛物正交小波尺度函数 $\phi_z^{2^{-n}}$（分辨率 $\delta_n = 2^{-n}$），构造第 $n$ 层全局光滑/分布逼近 $T_n := \sum_{z \in \Lambda_n} 2^{-n(d+2)} \langle \Pi_z \Phi(z), \phi_z^{2^{-n}}\rangle \tilde{\phi}_z^{2^{-n}}$。比较相邻两层精细度 $T_{n+1} - T_n$：利用代数恒等式 $\Pi_{z'}\Phi(z') - \Pi_z\Phi(z) = \Pi_z\big(\Gamma_{z z'}\Phi(z') - \Phi(z)\big)$（其中 $|z - z'|_{\mathfrak{s}} \lesssim 2^{-n}$），对每一个分量 $\beta \in A \cap (-\infty, \gamma)$，模分布条件 $(29.33)$ 贡献小因子 $(2^{-n})^{\gamma - \beta}$，而模型界 $(29.32)$ 贡献缩放因子 $(2^{-n})^\beta$——**两个指数中的 $-\beta$ 与 $+\beta$ 不偏不倚彻底抵消**，合并为纯正幂衰减 $(2^{-n})^{\gamma - \beta} \cdot (2^{-n})^\beta = 2^{-n\gamma}$！因为 $\gamma > 0$，几何级数 $\sum_{n=0}^\infty 2^{-n\gamma} < \infty$ 绝对收敛，极限 $\mathcal{R}\Phi = \lim_{n\to\infty} T_n$ 浑然天成！ $\blacksquare$

![图 29.8：Hairer 正则性结构几何蓝图——从经典光滑泰勒切平面到随机分形树移动标架](./img/fig_29_8.png)

*图 29.8 Martin Hairer 正则性结构（Regularity Structures）的微分几何解构图。(a) 经典高阶微积分在每一点 $z_0$ 用光滑多项式基底 $\{\mathbf{1}, X\}$ 构筑切平面逼近光滑函数，跨点平移由二项式矩阵联系。(b) 面对处处不可微乃至负阶分布的奇异 SPDE 解，正则性结构将白噪声自身生成的有限棵重整化随机分形树 $\{\bullet, \psi, \vee, \uparrow, \mathcal{I}(\psi)\}$ 纳入分次模型空间 $\mathcal{T}$ 作为定制局部基底；解截面 $\Phi \in \mathcal{D}^\gamma$ 相对于该随机移动标架恢复高阶“可微性”（$\gamma > 0$），跨基点换标架由上三角结构群 $\Gamma_{z_1 z_0}$ 控制，最终经重构算子 $\mathcal{R}$ 唯一缝合还原出全局重整化广义函数解。*

---

### 29.4.4 终极合龙：双步破解三维 $\Phi^4_3$ 方程与 BPHZ 费曼树重整化

凭借正则性结构与重构定理，困扰分析学界三十余年的三维动态 $\Phi^4_3$ 方程（以及无须借助 Cole–Hopf 变换的一般广义 KPZ 方程）在一条极其优雅的**“确定性分析与概率重整化彻底解耦”**的双步流水线上轰然告破：

**第一步（纯确定性 Banach 不动点：在符号树空间里自由做乘法！）**：
固定任一满足 $(29.32)$ 的模型 $(\Pi, \Gamma)$。在模分布空间 $\mathcal{D}^\gamma$（取 $\gamma = 1 + 2\varepsilon$）中，将 $\partial_t u = \Delta u - u^3 + \xi$ 提升为抽象积分不动点方程：

$$
U = \mathcal{P} u_0 + \mathcal{K}\big(\mathbf{1}_+(\Xi - U^3)\big), \tag{29.35}
$$

其中 $\mathcal{K}$ 是将热核卷积提升到模型空间上的抽象 Schauder 积分算子（自动将模阶数提高 $+2$ 阶！）。
现在检验最关键的乘法瓶颈 $U^3$！在抽象符号空间 $\mathcal{T}$ 中，树与树相乘仅仅是**形式代数乘法**（如 $\uparrow \cdot \uparrow = \vee$），毫无发散可言！根据 $(29.35)$ 的结构，解截面 $U(z)$ 在每一点自动展开为精确的分形泰勒式：

$$
U(z) = \uparrow - \mathcal{I}(\psi) + u_{\mathbf{1}}(z)\mathbf{1} - 3 u_{\mathbf{1}}(z)\mathcal{I}(\vee) + \nabla_{\mathcal{T}} u(z)\cdot \mathbf{X} \in \mathcal{D}^\gamma \qquad \left(\gamma = \frac{3}{2} - 4\varepsilon\right).
$$

在 $\mathcal{D}^\gamma$ 代数乘法法则下，因为 $U$ 中最低阶基元是 $\uparrow$（度数为 $-\frac{1}{2} - \varepsilon$），求三次幂 $U^3$ 会损耗两倍最低度数 $2\times (-\frac{1}{2}-\varepsilon) = -1 - 2\varepsilon$，从而右端源项 $-U^3$ 落入模分布空间 $\mathcal{D}^{\bar{\gamma}}$，其模阶数为：

$$
\bar{\gamma} = \gamma - 1 - 2\varepsilon = \left(\frac{3}{2} - 4\varepsilon\right) - 1 - 2\varepsilon = +\frac{1}{2} - 6\varepsilon > 0!!
$$

**看清这个数字：$+\frac{1}{2} - 6\varepsilon > 0$！** 它稳稳站在重构定理 29.6 的生死红线 $\bar{\gamma} > 0$ 之上整整半阶！这意味着：在传统函数空间里死锁在 $-\frac{1}{2} < 0$ 无法相乘的 $-3\vee v$，在分形移动标架 $\mathcal{D}^{\bar{\gamma}}$ 下却是模阶数为 $+\frac{1}{2}-$ 的良定截面，重构算子 $\mathcal{R}(U^3)$ 唯一且 Lipschitz 连续！标准 Picard 压缩映射瞬间给出唯一局部抽象解 $U = \mathcal{S}(\Pi, \Gamma) \in \mathcal{D}^\gamma$，且**解映射 $\mathcal{S}$ 关于模型 $(\Pi, \Gamma)$ 确定性地连续**！

**第二步（有限棵费曼树的概率重整化与宏观重整化方程）**：
分析难题既已归零，剩下的全部概率工作仅仅是：**把光滑磨光白噪声 $\xi_\varepsilon = \varrho_\varepsilon * \xi$ 诱导的朴素光滑模型 $\Pi^\varepsilon$ 收敛到某个极限模型！**
由于亚临界性，整个模型空间中度数小于零的负阶分形树总共只有寥寥数棵！计算高斯混沌期望发现，随着 $\varepsilon \downarrow 0$，仅有两类自收缩紫外发散需要手术剔除：（i）单圈“蝌蚪图”自关联 $C_\varepsilon^{(1)} := \mathbb{E}[(\uparrow_\varepsilon)^2] \asymp \varepsilon^{-1}$；（ii）二圈“日落图”树 $\mathcal{I}(\psi_\varepsilon)\vee_\varepsilon$ 产生的对数紫外发散 $C_\varepsilon^{(2)} \asymp |\ln \varepsilon|$。
在正则性结构的重整化群（Bruned–Hairer–Zambotti 广义 BPHZ 定理）中，用由这两个常数生成的线性重整化映射 $M_\varepsilon$ 作用于朴素模型得重整化模型 $\hat{\Pi}^\varepsilon$，则 $(\hat{\Pi}^\varepsilon, \hat{\Gamma}^\varepsilon)$ 在模型拓扑中依概率收敛于**唯一、与磨光核 $\varrho$ 形状无关的普适极限模型** $(\hat{\Pi}, \hat{\Gamma})$！
最后，把代数重整化变换 $M_\varepsilon$ 通过重构算子翻译回经典光滑偏微分方程，所有高阶复杂树奇妙地层层重组折叠，化为原方程中一个干干净净的**无穷大质量重整化线性反项**：

$$
\partial_t u_\varepsilon = \Delta u_\varepsilon - u_\varepsilon^3 + \Big(3 C_\varepsilon^{(1)} - 9 C_\varepsilon^{(2)}\Big) u_\varepsilon + \xi_\varepsilon \xrightarrow[\text{依概率于 } \mathcal{C}^{-1/2-\delta}_{\mathfrak{s}}]{\varepsilon \downarrow 0} u = \hat{\mathcal{R}}\big(\mathcal{S}(\hat{\Pi}, \hat{\Gamma})\big)! \tag{29.36}
$$

（随后 Mourrat–Weber 2017 更利用耗散项 $-u^3$ 的超线性强制阻尼证明了三维环面上 $\Phi^4_3$ 解全局时间绝不爆破！）

> **【延伸视野：微局部频域双生子——仿控制分布与奇异 SPDE 大一统】**
> 值得一提的是，几乎与 Hairer 创立空间局部正则性结构的同时，Massimiliano Gubinelli、Peter Imkeller 与 Nicolas Perkowski（2015）从第 10 章 `§10.4` 的傅里叶 Littlewood–Paley 频域视角出发，独立发展出了另一套威力强大的对偶工具——**仿控制分布微积分（Paracontrolled Distributions）**！其核心思想是用 Bony 低频调制高频仿乘积算子 $u^\sharp \prec \mathcal{I}(\vee)$ 来显式捕获解的高频共振尾巴，并通过精巧的交换子引理将不可乘共振项转化为良定三线性算子。此后，Otto–Weber 的拟线性重整化理论以及 Bruned–Chandra–Chevyrev–Hairer 将量子场论重整化森林公式彻底公理化的四重奏，让包括三维随机 Navier–Stokes 强迫项、弯曲黎曼流形上的奇异杨-米尔斯（Yang–Mills）规范场热流与弦论随机靶空间动力学在内的整片亚临界奇异 SPDE 大陆尽归现代分析版图！

---

## 本章小结：物理—几何—分析对照表

本章完成了从有限维随机轨道微积分到无穷维奇异涨落场重整化的壮阔跨越。下表凝练汇总了本章四大支柱的物理锚点、几何透视与核心数学定理：

| 核心研究对象与方程 | 真实物理原型 | 核心几何与标度透视 | 关键数学定理与重整化机制 |
| :--- | :--- | :--- | :--- |
| **随机微分方程与反应热方程**<br>$dX_t = \mathbf{b}\,dt + \boldsymbol{\sigma}\,dW_t$<br>$\partial_t u = \mathcal{L}u - Vu + g$ | 液体花粉布朗运动、胶体光镊动力学、虚时间量子力学与高维期权定价 | 抛物缩放 $|\Delta W| \sim \sqrt{\Delta t}$ 令分形锯齿轨道直接感知底座流形二阶外蕴曲率 $D^2 f$；拉回期望与推前密度的伴随镜像 | **引理 29.1**（二次变差刚性 $dW_i dW_j = \delta_{ij}dt$）、**定理 29.1**（Itô 二阶曲率漂移公式）、**定理 29.2**（Feynman–Kac 路径积分无网格表示） |
| **线性随机热方程（EW 模型）**<br>$\partial_t u = \nu\Delta u + \sigma\xi$<br>$\mathbb{E}[\xi(z)\xi(z')] = \delta(z-z')$ | 细胞液中 DNA 聚合物热抖动、真空原子薄膜垂直随机沉积 | 抛物有效维数 $|\mathfrak{s}| = d + 2$ 赋予白噪声负阶恶劣度 $-\frac{d+2}{2}-\varepsilon$；热核卷积提升 $+2$ 阶触发 $d=2$ 维数相变 | **定理 29.3–29.4**：温和解属 $\mathcal{C}^{\frac{2-d}{2}-\varepsilon}_{\mathfrak{s}}$——$d=1$ 为连续处处不可微锯齿曲线 $C^{1/2-}$；$d=2$ 对数紫外发散；$d \ge 3$ 幂律发散退化为真分布 |
| **一维 KPZ 界面生长方程**<br>$\partial_t h = \nu\partial_x^2 h + \frac{\lambda}{2}(\partial_x h)^2 - C_\varepsilon + \sigma\xi_\varepsilon$ | 纸张燃烧火线、细菌菌落边缘扩张、咖啡渍与弹道沉积生长 | 局部法向推进勾股投影 $\sqrt{1+|\nabla h|^2}$ 破坏上下反演对称性；锯齿斜率平方整流激发 $\varepsilon^{-1}$ 紫外无穷大垂直漂移 | **定理 29.5**：Cole–Hopf 变换 $Z_\varepsilon = e^{\frac{\lambda}{2\nu}h_\varepsilon}$ 令 Itô 二阶曲率项与 $C_\varepsilon \asymp \varepsilon^{-1}$ 精确同归于尽，收敛至严格正乘法随机热方程；导出 **$1:2:3$ 动态标度**（$\alpha=\frac{1}{2}, \beta=\frac{1}{3}$）与 Tracy–Widom 分布 |
| **三维动态 $\Phi^4_3$ 与奇异 SPDE**<br>$\partial_t u = \Delta u - u^3 + (3C_\varepsilon^{(1)} - 9C_\varepsilon^{(2)})u + \xi_\varepsilon$ | 三维铁磁体居里临界点热涨落、欧氏量子场论 Parisi–Wu 随机量化 | 标度亚临界判据 $\theta_* > 0$（KPZ 需 $d<2$，$\Phi^4_d$ 需 $d<4$）；用随机分形树 $\{\bullet, \uparrow, \vee, \psi\}$ 替代泰勒多项式构建局部移动标架与上三角结构群 $\Gamma_{z z'}$ | **定理 29.6（Hairer 重构定理）**：当模阶数 $\gamma > 0$ 时唯一将局部随机分形射流缝合为全局广义函数，彻底解耦 $\mathcal{D}^\gamma$ 确定性不动点与有限费曼树 BPHZ 重整化 |

> **【通往下游章节的桥梁】**：在本章 `§29.1` 建立的 Itô 随机微分方程、前向 Fokker–Planck 密度演化方程以及 `§29.3` 的对数势/Cole–Hopf 变换（$u = -\ln\rho$ 化归粘性 Hamilton–Jacobi 方程），将在全书压轴篇章 **第 32 章（生成式扩散大模型背后的逆向 PDE）** 中迎来人工智能时代的华丽转身！届时我们将看到，现代图像与视频生成大模型（Stable Diffusion / Sora）正是通过正向注入白噪声将复杂数据流形热扩散磨光，再利用神经网络学习对数密度梯度（Score Function $\nabla\ln\rho_t$）逆转 Itô 随机微分方程，从纯粹的高斯白噪声混沌中雕刻出万物图景！

---

## 精选分层习题

### 第一梯度：物理建模与解析求解

**习题 29.1（几何布朗运动、Itô 漂移佯谬与 Black–Scholes 精确变换）**
在金融数学与种群生态学中，受乘性高斯白噪声驱动的资产价格或细菌种群数量 $S_t > 0$ 满足线性乘性 Itô 随机微分方程：

$$
dS_t = \mu S_t\,dt + \sigma S_t\,dW_t, \qquad S_0 = s_0 > 0,
$$

其中常数 $\mu \in \mathbb{R}$ 为平均增长率，$\sigma > 0$ 为波动率，$W_t$ 为一维标准布朗运动。
1. 对光滑凹函数 $f(s) = \ln s$ 应用定理 29.1（Itô 公式），严格求出 $S_t$ 的显式路径解析解；并解释一个著名的反直觉现象：当平均增长率为零（$\mu = 0$，即 $S_t$ 是公平博弈鞅 $\mathbb{E}[S_t] \equiv s_0$）时，为什么几乎每一条样本轨道 $\lim_{t\to\infty} S_t(\omega) = 0$ 都必然走向灭绝破产？
2. 设期权价值函数 $V(s, t)$ 满足终端时刻 $T$ 给定的后向定价条件 $V(s, t) = e^{-r(T-t)}\mathbb{E}^{\mathbb{Q}}[g(S_T) \mid S_t = s]$（风险中性测度下 $\mu = r$）。运用定理 29.2（Feynman–Kac 公式）写出 $V(s,t)$ 满足的偏微分方程（第 6 章 `§6.4` Black–Scholes 方程），并通过对数空间变量替换 $x = \ln s$ 将其化为常系数抛物方程。

> **【思路提示】**：第 1 问注意 $f''(s) = -1/s^2 < 0$，Itô 二阶曲率项贡献负漂移 $\frac{1}{2}f''(S_t)(\sigma S_t)^2 dt = -\frac{1}{2}\sigma^2 dt$，故 $S_t = s_0 \exp\big((\mu - \frac{1}{2}\sigma^2)t + \sigma W_t\big)$。当 $\mu = 0$ 时，由布朗运动强大数定律 $W_t / t \to 0$（a.s.），指数以 $-\frac{1}{2}\sigma^2 t \to -\infty$ 衰减使典型样本归零；而期望 $\mathbb{E}[S_t] = s_0$ 之所以守恒，全靠概率极小但数值指数巨大的罕见暴富样本硬生生拉平均值！第 2 问令生成元 $\mathcal{L}V = r s \partial_s V + \frac{1}{2}\sigma^2 s^2 \partial_s^2 V$，贴现率 $V_{\text{pot}} \equiv r$，直接套用后向版 $(29.9)$ 即得 $\partial_t V + r s \partial_s V + \frac{1}{2}\sigma^2 s^2 \partial_s^2 V - r V = 0$。

**习题 29.2（量子谐振子虚时间路径积分与 Mehler 热核公式）**
考虑一维量子谐振子对应的虚时间薛定谔方程（带二次约束势阱的反应扩散方程）：

$$
\partial_t u(x, t) = \frac{1}{2}\partial_x^2 u(x, t) - \frac{\omega^2}{2} x^2 u(x, t), \qquad u(x, 0) = 1 \quad (x \in \mathbb{R},\ \omega > 0).
$$

1. 利用定理 29.2（Feynman–Kac 公式），将解表示为布朗运动泛函积分 $u(x, t) = \mathbb{E}\left[\exp\left(-\frac{\omega^2}{2}\int_0^t (x + W_s)^2\,ds\right)\right]$。
2. 试探高斯指数拟设 $u(x, t) = a(t)\exp\big(-\frac{1}{2} b(t) x^2\big)$ 代入偏微分方程，导出关于 $b(t)$ 的一阶 Riccati 常微分方程与关于 $a(t)$ 的可分离方程，从而无需硬算无穷维行列式，精确求出布朗运动二次积分拉普拉斯变换 $\mathbb{E}\big[e^{-\frac{\omega^2}{2}\int_0^t W_s^2\,ds}\big] = (\cosh(\omega t))^{-1/2}$（Cameron–Martin 公式）！

> **【思路提示】**：将高斯拟设代入 PDE 并比较 $x^2$ 与 $x^0$ 项系数，得 $b'(t) = \omega^2 - b(t)^2,\ b(0) = 0$ 以及 $a'(t) = -\frac{1}{2}b(t)a(t),\ a(0) = 1$。解 Riccati 方程立得 $b(t) = \omega \tanh(\omega t)$，积分一次即得 $a(t) = (\cosh(\omega t))^{-1/2}$，令 $x=0$ 即得著名的 Cameron–Martin 路径积分精确值！这展示了“用确定性 PDE 反算困难随机泛函期望”的双向威力。

---

### 第二梯度：几何结构与先验估计证明

**习题 29.3（双调和薄膜涨落与四阶随机 Cahn–Hilliard / Mullins 方程的临界维数）**
在晶体表面高温热粗糙化过程中，若蒸发-凝聚通道被关闭、原子仅能沿表面发生质量守恒曲率扩散，则界面高度遵循**四阶双调和随机偏微分方程（Mullins–Herring 模型）**：

$$
\partial_t h(x, t) = -\kappa \Delta^2 h(x, t) + \sigma \xi(x, t), \qquad (x, t) \in \mathbb{R}^d \times (0, \infty),\ \kappa > 0.
$$

1. 确定使四阶抛物算子 $\partial_t + \kappa\Delta^2$ 齐次的非各向同性时空标度权重 $\mathfrak{s} = (1, \dots, 1, 4)$、有效时空标度维数 $|\mathfrak{s}|$，并仿照定理 29.3 严格证明时空高斯白噪声在该四阶标度空间中的粗糙度阶数为 $-\frac{d+4}{2} - \varepsilon$。
2. 利用傅里叶变换计算磨光温和解的单点方差 $\mathbb{E}[h_\varepsilon(x,t)^2]$，求出使解几乎必然为连续函数的空间维数范围，指出其对数紫外发散的**临界维数 $d_c$**，并计算在一维 $d=1$ 与二维 $d=2$ 时界面在空间与时间方向的精确 Hölder 连续指数！

> **【思路提示】**：一次时间导数匹配四次空间导数，故时间缩放为 $\delta^4$，有效维数 $|\mathfrak{s}| = d + 4$，白噪声阶数为 $-\frac{d+4}{2} - \varepsilon$。双调和半群乘子 $e^{-\kappa |k|^4 t}$ 提供 $+4$ 阶光滑提升，故解的阶数为 $4 - \frac{d+4}{2} - \varepsilon = \frac{4 - d}{2} - \varepsilon$！由此立判：**$d = 1, 2, 3$ 时解皆为真连续函数**，对数临界维推迟至 **$d_c = 4$**！特别在 $d=1$ 时空间阶数为 $\frac{3}{2}-\varepsilon$（即 $h \in C^{1, \frac{1}{2}-\varepsilon}_x$，一阶导数连续！），时间阶数为 $\frac{1}{4}\times(\frac{3}{2}-\varepsilon) = \frac{3}{8}-\varepsilon$；在 $d=2$ 时空间阶数为 $1-\varepsilon$，时间阶数为 $\frac{1}{4}-\varepsilon$。

**习题 29.4（有界腔体上的线性随机热方程与拉普拉斯特征谱级数展开）**
设 $\Omega \subset \mathbb{R}^d$ 为光滑有界开区域（边界单位外法向 $\boldsymbol{\nu}$），考虑带齐次 Dirichlet 边界条件的线性随机热方程 $\partial_t u = \Delta u + \xi$（$u|_{\partial\Omega} = 0,\ u|_{t=0} = 0$）。记第 9 章 `§9.1` 拉普拉斯算子 $-\Delta$ 的标准正交特征函数基为 $\{\phi_m\}_{m=1}^\infty \subset H_0^1(\Omega)$，对应特征值 $0 < \lambda_1 < \lambda_2 \le \dots \to +\infty$。
1. 将解按本征基展开为 $u(x, t) = \sum_{m=1}^\infty u_m(t)\phi_m(x)$，证明各模态振幅 $u_m(t)$ 是相互独立的 Ornstein–Uhlenbeck 高斯过程，并求出定态极限 $t \to \infty$ 时 $\mathbb{E}[u_m(\infty)^2]$ 与 $\lambda_m$ 的关系。
2. 结合第 9 章 `§9.3` 的 **Weyl 特征值渐近律** $\lambda_m \asymp m^{2/d}$（$m \to \infty$），求使得定态随机场几乎必然属于分数阶 Sobolev 空间 $H^s(\Omega)$（即级数 $\mathbb{E}\|u(\infty)\|_{H^s(\Omega)}^2 = \sum_{m=1}^\infty \lambda_m^s \mathbb{E}[u_m(\infty)^2] < \infty$）的充要指数条件 $s < s_*(d)$，并验证这与定理 29.4 全空间结论完全吻合！

> **【思路提示】**：利用空间白噪声在正交基 $\{\phi_m\}$ 上投影为独立标准布朗运动 $W_t^{(m)}$，得 $du_m = -\lambda_m u_m\,dt + dW_t^{(m)}$，故定态方差精确为 $\mathbb{E}[u_m(\infty)^2] = \frac{1}{2\lambda_m}$。代入 $H^s$ 范数期望得级数 $\frac{1}{2}\sum_{m=1}^\infty \lambda_m^{s - 1}$。由 Weyl 定律 $\lambda_m \asymp m^{2/d}$，通项量级为 $m^{\frac{2}{d}(s - 1)}$；$p$-级数收敛当且仅当 $\frac{2}{d}(1 - s) > 1 \iff s < 1 - \frac{d}{2} = \frac{2 - d}{2}$！这用谱几何语言再次印证了 $d=1$ 时 $s < 1/2$、$d=2$ 时 $s < 0$、$d=3$ 时 $s < -1/2$ 的普适粗糙度定律。

**习题 29.5（奇异 SPDE 临界维数普适鉴定法：随机反应扩散、随机 Burgers 与二维随机 Navier–Stokes）**
运用定义 29.3 的局部抛物标度亚临界判据，计算下列三个著名随机偏微分方程在保持线性热主部与噪声分布不变缩放下的非线性阻尼幂次 $\theta_*(d)$，并分别判定它们在空间维数 $d = 1, 2, 3$ 时属于亚临界、临界还是超临界：
1. 一般多项式反应随机热方程（动态 $\Phi^{p+1}_d$ 模型，$p \ge 2$ 为整数）：$\partial_t u = \Delta u - u^p + \xi$；
2. 守恒型随机 Burgers / 涡量噪声驱动流体方程：$\partial_t \mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} = \nu\Delta \mathbf{u} + (-\Delta)^{1/2}\boldsymbol{\xi}$（注意此处驱动源是白噪声的空间一阶散度/半阶拉普拉斯，代表微观动量守恒热应力涨落！）；
3. 乘性白噪声驱动的广义抛物方程：$\partial_t u = \Delta u + g(u)\xi$（光滑有界非线性函数 $g$）。

> **【思路提示】**：（1）对 $\Phi^{p+1}_d$，$u \sim \delta^{\frac{2-d}{2}}$，比较 $u^p \sim \delta^{\frac{p(2-d)}{2}}$ 与线性主部 $\delta^{-\frac{d+2}{2}}$，得 $\theta_*(d) = \frac{d+2}{2} + \frac{p(2-d)}{2} = \frac{(p+1)2 - (p-1)d}{2}$，临界维数 $d_c = \frac{2(p+1)}{p-1}$（例如 $p=2$ 对应 $\Phi^3_d$ 临界维 $d_c = 6$；$p=5$ 对应六次场论临界维 $d_c = 3$，故三维 $\Phi^6_3$ 恰好临界！）。（2）噪声源含一阶空间导数，缩放为 $\delta^{-\frac{d+4}{2}}$，故自由场缩放变为 $\mathbf{u} \sim \delta^{-\frac{d}{2}}$；对流项 $(\mathbf{u}\cdot\nabla)\mathbf{u} \sim \delta^{-d - 1}$，与线性主部 $\delta^{-\frac{d+4}{2}}$ 相比得 $\theta_*(d) = \frac{d+4}{2} - (d+1) = \frac{2 - d}{2}$——故 $d=1$ 亚临界，$d=2$ 临界，$d=3$ 超临界！（3）$g(u)$ 无标度重整因子，乘积 $g(u)\xi$ 需要 $u$ 本身随 $\delta \downarrow 0$ 保持连续函数（$\frac{2-d}{2} > 0$），故仅在 $d = 1$ 时严格亚临界！

**习题 29.6（重构定理在光滑纯多项式正则性结构上的显式退化验证）**
设 $\mathscr{T}_{\text{poly}} = (\mathbb{N}, \mathcal{T}_{\text{poly}}, G_{\text{poly}})$ 为纯泰勒多项式正则性结构（基元为 $\{X^k : k \in \mathbb{N}_0^{d+1}\}$，抛物度数 $|k|_{\mathfrak{s}} = k_1 + \dots + k_d + 2 k_{d+1}$，标准模型 $\Pi_z X^k(\bar{z}) = (\bar{x}-x)^{\bar{k}}(\bar{t}-t)^{k_{d+1}}$）。设 $\gamma \in (2, 3)$，且 $\Phi(z) = \sum_{|k|_{\mathfrak{s}} < \gamma} \frac{1}{k!} f_k(z) X^k \in \mathcal{D}^\gamma(\mathscr{T}_{\text{poly}})$。
严格证明：此时定理 29.6 给出的唯一重构广义函数恰由零阶系数给出 $\mathcal{R}\Phi = f_0$，且模分布条件 $(29.33)$ 自动强迫 $f_0 \in \mathcal{C}^\gamma_{\mathfrak{s}}$ 为抛物二阶可微函数，同时其余系数被唯一锁定为偏导数 $f_k(z) \equiv \partial^k f_0(z)$！

> **【思路提示】**：首先对光滑连续函数 $f_0(z)$，直接检验局部近似 $\bar{z} \mapsto \Pi_z\Phi(z)(\bar{z}) = \sum_{|k|_{\mathfrak{s}}<\gamma} \frac{1}{k!}f_k(z)(\bar{z}-z)^k$。在 $(29.33)$ 中取 $\beta = 0$（单位元 $\mathbf{1}$ 分量），由二项式重中心化展开 $\Gamma_{z z'}X^k = (X + z - z')^k$，立刻得到 $|f_0(z) - \sum_{|k|_{\mathfrak{s}}<\gamma} \frac{1}{k!}f_k(z')(z - z')^k| \lesssim |z - z'|_{\mathfrak{s}}^\gamma$！既然 $f_0$ 与点态多项式之差在 $|z-z'|_{\mathfrak{s}} \le \delta$ 内不超过 $\delta^\gamma$，与测试核 $\varphi_z^\delta$ 配对自然满足 $|\langle f_0 - \Pi_z\Phi(z), \varphi_z^\delta\rangle| \lesssim \delta^\gamma$。因 $\gamma > 2 > 0$，由重构定理唯一性立得 $\mathcal{R}\Phi = f_0$；再令 $z \to z'$ 按时间与空间方向分别求差商极限，即逐阶证出 $f_k = \partial^k f_0$。

---

### 第三梯度：数值算法思想与计算探索

**习题 29.7（二维 $\Phi^4_2$ 随机场论的数值紫外发散灾难与一阶 Wick 质量重整化实验设计）**
考虑二维周期正方形环面 $\mathbb{T}_L^2 = [0, L)^2$ 上的动态 $\Phi^4_2$（随机 Ginzburg–Landau）方程：

$$
\partial_t u_\varepsilon = \Delta u_\varepsilon - u_\varepsilon^3 + \big(3 C_\varepsilon - \mu_{\text{phys}}\big) u_\varepsilon + \xi_\varepsilon.
$$

假设我们采用二维傅里叶伪谱法在 $N \times N$ 均匀网格（格距 $\Delta x = L / N$）上截断高频波矢 $\mathcal{K}_N = \{k = \frac{2\pi}{L}(m_1, m_2) : -\frac{N}{2} \le m_1, m_2 < \frac{N}{2}\}$ 作为紫外正则化（等效截断尺度 $\varepsilon = \Delta x$）。
1. 导出离散截断线性随机热方程 $\partial_t \uparrow_N = \Delta \uparrow_N + P_N \xi$（为避开零频常数模发散，可对零模加阻尼 $-\uparrow_{\mathbf{0}}$ 或计算 $\Delta - 1$ 的格林函数方差）在格点上的精确单点定态方差公式 $C_N := \mathbb{E}[\uparrow_N(x, \infty)^2]$，证明当网格加密 $N \to \infty$ 时 $C_N = \frac{1}{4\pi}\ln N + O(1)$ 呈对数发散！
2. 阐述数值探索现象：如果设物理双阱参数 $\mu_{\text{phys}} = -1$（期望观测到正负两磁畴共存的双峰对称分布），但程序员忘记加入重整化反项 $3 C_N u_N$（即错误地固定裸系数 $C_N \equiv 0$），当网格从 $N = 32$ 逐步加密到 $N = 64, 128, 256, 512$ 时，稳态磁化场空间平均值 $\bar{u}_N = \frac{1}{L^2}\int_{\mathbb{T}_L^2} u_N\,dx$ 的概率直方图会发生什么戏剧性退化？写出修正该退化的半隐式谱时间步进核心伪代码逻辑。

> **【思路提示】**：（1）模仿 `§29.2.3` 与 `§29.3.5` 的离散 Parseval 计算，对修正算子 $1 - \Delta$，每个二维非零波矢 $k \in \mathcal{K}_N$ 的定态 Ornstein–Uhlenbeck 方差为 $\frac{1}{2L^2(1 + |k|^2)}$，故 $C_N = \frac{1}{2L^2}\sum_{k \in \mathcal{K}_N} \frac{1}{1 + |k|^2}$。将离散求和近似为圆盘积分 $\frac{1}{2(2\pi)^2} \int_{|k| \le \pi N / L} \frac{2\pi r\,dr}{1 + r^2} = \frac{1}{4\pi}\ln(\pi N / L) + O(1)$，对数发散系数 $\frac{1}{4\pi}$ 精确无误！（2）若不加 $+3 C_N u_N$，则 $-u_N^3$ 中隐含的紫外收缩项 $-3 C_N u_N$ 会等效给系统强加一个随网格加密趋向 $+\infty$ 的**巨大正质量恢复力** $+\big(3 C_N + \mu_{\text{phys}}\big) u_N$，彻底填平双势阱，导致网格越细，铁磁双峰相变神奇消失、宏观场坍缩回零均值单峰顺磁噪声！唯有在时间步进右端显式补回 $+\big(3 C_N - \mu_{\text{phys}} + 3\cdot\text{零模修正}\big)u_N$，不同网格 $N$ 算出的双峰磁化率曲线才会跨越尺度精确重合！
