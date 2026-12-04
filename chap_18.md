# 第 18 章：反应扩散方程与生物化学斑图——行波锋面、相分离与图灵形态发生

> *“一个原本完全均匀、处处对称的胚胎球体或化学溶液，在没有任何外部蓝图雕刻的前提下，仅仅依靠分子自身的局部化学反应与布朗随机扩散，究竟如何自发破缺对称性，生长出斑马的黑白条纹、猎豹的梅花斑点与心脏的螺旋电波？”*
> —— 阿兰·图灵（Alan M. Turing），《形态发生的化学基础》（*The Chemical Basis of Morphogenesis*, 1952）

在第四卷（第 14–17 章）中，我们见证了平流输运与色散效应如何在无耗散或弱耗散介质中塑造成激波与孤立子；而在第二卷第 6 章中，纯粹的线性热扩散方程 $\partial_t u = D \Delta u$ 则扮演着自然界最冷酷的“熵增抹平器”——无论初始浓度分布多么崎岖斑驳，高斯热核卷积都会在瞬间磨光一切高频毛刺，最终将有界绝热腔体推向死寂的常数平衡态。

然而，当我们步入**第五卷“流体、斑图生成与自由边界——自然界的宏观形态发生学”**的门户时，一场惊心动魄的辩证反转即将上演：一旦在线性扩散算子 $\mathbf{D}\Delta \mathbf{u}$ 后方耦合上局部非线性化学反应或生物种群动力学源项 $\mathbf{R}(\mathbf{u})$，构成**反应扩散方程组（Reaction-Diffusion Systems）**

$$\partial_t \mathbf{u} = \mathbf{D}\Delta \mathbf{u} + \mathbf{R}(\mathbf{u}), \qquad (x, t) \in \Omega \times (0, \infty),$$

原本只会抹平梯度的微观布朗运动，竟摇身一变成为宏观空间结构的“雕刻刀”！从新石器时代农业基因在欧洲大陆的匀速推进、森林野火与传染病波前的恒定蔓延（`§18.1`），到淬火铁铬合金的纳米海绵相分离、乌贼巨轴突上永不衰减的动作电位神经脉冲（`§18.2`），再到阿兰·图灵于 1952 年石破天惊地揭示的**扩散驱动失稳（Turing Instability）**——快慢悬殊的双组分扩散如何从绝对稳定的均匀化学汤中筛出特定特征波长的生命花纹（`§18.3`），乃至当相界面厚度 $\varepsilon \to 0$ 时弥散过渡层如何坍缩为受平均曲率支配的几何超曲面演化（`§18.4`），本章将沿着“**相空间异宿轨道 $\to$ 双度量梯度流 $\to$ 谱几何带通滤波 $\to$ $\Gamma$-收敛奇异极限**”的四重几何阶梯，彻底破译自然界宏观自组织的数学密码。

---

## 18.1 入侵波前与波速选择：Fisher–KPP 方程与相空间异宿轨道几何

### 18.1.1 物理现场：优势基因推进、野火蔓延与量纲标度之问

1937 年，现代统计学与群体遗传学奠基人费希尔（R. A. Fisher）与苏联数学学派巨匠柯尔莫哥洛夫、彼得罗夫斯基、皮斯库诺夫（A. N. Kolmogorov, I. G. Petrovskii, N. S. Piskunov，简称 KPP）在同一年各自独立提出了一个奠基性的生物物理问题：假设在一片一维无界栖息地 $x \in \mathbb{R}$ 上，某种携带显性优势突变基因的生物个体（或正在蔓延的草原野火、新发传染病感染者）一面以扩散系数 $D > 0$（量纲 $[D] = L^2 T^{-1}$）向邻近区域随机迁徙，一面在局部按照内禀增长率 $r > 0$（量纲 $[r] = T^{-1}$）受环境容纳量限制做逻辑斯蒂（Logistic）增殖。将局部种群密度归一化为无量纲比例 $u(x,t) \in [0, 1]$，质量守恒与局部增殖定律直接给出经典的 **Fisher–KPP 方程**：

$$\partial_t u = D \partial_x^2 u + r u(1 - u), \qquad (x, t) \in \mathbb{R} \times (0, \infty). \tag{18.1}$$

更一般地，我们可以将逻辑斯蒂反应项推广为满足单稳态（Monostable）入侵特征的非线性光滑源项 $f \in C^2([0,1])$：

$$f(0) = f(1) = 0, \qquad f(u) > 0 \quad (\forall u \in (0,1)), \qquad f'(0) = r > 0 > f'(1), \tag{18.2}$$

并附加著名的 **KPP 次线性凹抑制条件**：

$$f(u) \le f'(0) u = r u, \qquad \forall u \in [0, 1]. \tag{18.3}$$

该不等式的生态学含义极其透明：人均增长率 $f(u)/u$ 在种群极度稀疏的前哨边缘 $u \to 0^+$ 达到全空间最高值 $r$，没有任何个体间协同捕食或择偶的“阿利效应（Allee Effect）”助推，纯粹依靠最前沿极少数先遣个体的指数繁殖拉动整条战线。

现在，让我们发出一记直击灵魂的物理与几何追问：
在第 6 章 `§6.1` 中，无反应项的纯热方程 $\partial_t u = D\partial_x^2 u$ 只有单一参数 $D$，其抛物标度律 $x \sim \sqrt{Dt}$ 意味着扩散团块的边缘推进速度按 $\dot{x} \sim \sqrt{D/t} \to 0$ 随时间不断减速摊平，根本不存在恒定波速；而在无扩散的常微分方程 $\partial_t u = r u(1-u)$ 中，已经存在优势基因的点各自独立增长至饱和态 $u=1$，原本为 $u=0$ 的空白领地永远保持为 $0$，空间波速恒为零。**为什么将这两个“各自没有非零恒定波速”的算子相加之后，系统却能涌现出波形丝毫不变、以恒定速度向前席卷全空间的入侵行波？**

先用第 1 章的**量纲标度罗盘**做一次秒杀诊断：方程 (18.1) 仅含两个独立物理常数——扩散率 $[D] = L^2 T^{-1}$ 与增殖率 $[r] = T^{-1}$。用这两个常数唯一能拼出的特征时间尺度是反应倍增时间 $\tau_R = r^{-1}$，唯一能拼出的特征空间尺度是反应扩散特征宽度 $\ell_D = \sqrt{D/r}$，从而全宇宙唯一能构造出的特征速度量纲组合必然是：

$$c \sim \frac{\ell_D}{\tau_R} = \sqrt{Dr}!$$

然而，量纲分析只能告诉我们波速正比于 $\sqrt{Dr}$，却无法算出前面的无量纲纯数字系数究竟是 $1$、$\sqrt{2}$ 还是 $2$；更令人惊讶的是，当我们把行波试探代入方程 (18.1) 时，会发现代数上竟然存在**一整个无穷连续谱**的行波速度！大自然究竟靠什么几何铁律淘汰掉错误的波速，并在真实演化中精准锁定唯一的最小传播阈值？

### 18.1.2 倒置势能山顶滑落力学与过阻尼节点判据

为捕捉从左侧已饱和领地 $u(-\infty, t) = 1$ 向右侧空白领地 $u(+\infty, t) = 0$ 匀速推进的入侵锋面，引入行波坐标 $\xi = x - ct$（设波速 $c > 0$）与波形函数 $u(x,t) = U(\xi)$。利用链式法则 $\partial_t u = -c U'(\xi)$ 与 $\partial_x^2 u = U''(\xi)$，偏微分方程 (18.1) 精确约化为关于“虚时间” $\xi \in \mathbb{R}$ 的二阶自治常微分方程：

$$D U''(\xi) + c U'(\xi) + f\bigl(U(\xi)\bigr) = 0, \qquad U(-\infty) = 1, \quad U(+\infty) = 0, \quad 0 \le U(\xi) \le 1. \tag{18.4}$$

> **【物理洞察：行波变换把反应势能彻底“上下颠倒”成了牛顿阻尼滑落问题！】**
> 请把行波坐标 $\xi$ 想象成力学中的时间，把浓度 $U(\xi)$ 想象成一颗质量为 $D > 0$ 的质点在一维轨道上的位置！那么方程 (18.4) 逐字逐句就是带线性粘滞阻尼系数 $+c > 0$ 的牛顿第二定律：
> $$D \frac{d^2 U}{d\xi^2} + c \frac{dU}{d\xi} = -\frac{d V_{\text{eff}}}{dU}(U), \qquad V_{\text{eff}}(U) := \int_0^U f(s)\,ds.$$
> 对标准逻辑斯蒂反应 $f(U) = rU(1-U)$，有效力学势能为三次函数 $V_{\text{eff}}(U) = r\left(\frac{U^2}{2} - \frac{U^3}{3}\right)$。请注意一个极易混淆却妙不可言的几何反转：在无空间结构的原始反应常微分方程 $\dot{u} = f(u)$ 中，$u=1$ 是稳定的势阱谷底，$u=0$ 是不稳定的势垒峰顶；但在行波力学方程 (18.4) 中，有效势能 $V_{\text{eff}}(U)$ 恰好与热力学自由能**符号相反（倒置势）**！计算二阶导数立见：
> - 在 $U = 1$ 处，$V_{\text{eff}}'(1) = 0$ 且 $V_{\text{eff}}''(1) = f'(1) = -r < 0$——它是高度为 $V_{\text{eff}}(1) = \frac{r}{6} > 0$ 的**陡峭山顶**！
> - 在 $U = 0$ 处，$V_{\text{eff}}'(0) = 0$ 且 $V_{\text{eff}}''(0) = f'(0) = +r > 0$——它是高度为 $V_{\text{eff}}(0) = 0$ 的**势阱谷底**！
>
> 于是，“寻找连接 $U(-\infty)=1$ 到 $U(+\infty)=0$ 的入侵行波”，在几何力学上等价于：**在时刻 $\xi = -\infty$ 将质点轻轻放在 $U=1$ 山顶边缘，让它在摩擦阻尼 $c > 0$ 的消耗下沿斜坡滚落，要求质点在 $\xi \to +\infty$ 时恰好停在谷底 $U=0$，且全程绝不允许冲过谷底滚上左侧 $U < 0$ 的负浓度禁区！**

沿着任何解轨道对总机械能 $E_{\text{mech}}(\xi) := \frac{D}{2}(U'(\xi))^2 + V_{\text{eff}}(U(\xi))$ 求导，立得耗散恒等式：

$$\frac{d E_{\text{mech}}}{d\xi} = U'(\xi)\Bigl(D U''(\xi) + f(U(\xi))\Bigr) = -c \bigl(U'(\xi)\bigr)^2 \le 0.$$

这立即排除了一切负波速或零波速（若 $c \le 0$，机械能单调不减，从山顶 $E_{\text{mech}} = V_{\text{eff}}(1) > 0$ 出发的质点永远不可能耗散掉多余能量停在 $E_{\text{mech}} = 0$ 的谷底）。但为何正阻尼 $c > 0$ 还不能太小？物理直觉一语道破天机：如果摩擦阻尼 $c$ 太弱（**欠阻尼**），质点从山顶冲进抛物线谷底 $V_{\text{eff}}(U) \approx \frac{r}{2}U^2$ 时速度太猛，必然冲过最低点 $U=0$ 摆向 $U < 0$ 并在谷底来回振荡！在弹簧振子力学里向负半轴摆动毫无问题，但在群体遗传学与燃烧物理中，**负的基因频率或负的绝对粒子数 $U(\xi) < 0$ 是彻底荒谬的非物理幽灵**！要让质点不发生任何过冲振荡而单调滑入谷底，阻尼系数 $c$ 必须达到弹簧质量系统 $(m=D,\ k_{\text{spring}}=r)$ 的**临界过阻尼阈值 $c_* = 2\sqrt{m k_{\text{spring}}} = 2\sqrt{Dr}$**！

![图 18.1：Fisher–KPP 倒置势能力学映射与相平面异宿连接波速判据](./img/fig_18_1.png)

*图 18.1：Fisher–KPP 入侵波前的力学类比、相空间异宿几何与最小波速选择机制。（a）行波变换将反应动力学反转为粒子从势能山顶 $U=1$ 滚落谷底 $U=0$ 的阻尼运动；（b）相平面中仅当过阻尼 $c \ge c_* = 2\sqrt{Dr}$ 时异宿轨被锁在第四象限正向不变三角形 $\mathcal{T}_{c_*}$ 内保持 $U > 0$，而欠阻尼 $c < c_*$ 绕焦点盘旋跌入 $U < 0$ 非物理禁区；（c）紧支初值演化自动挑选最慢临界波速 $c_*$ 并呈现出斜率为 $-\frac{3}{2\lambda_*}$ 的 Bramson 普适对数前沿滞后。*

让我们将这一鲜明的力学图像升华为透明而严密的相平面几何定理。

**定义 18.1（单稳态入侵行波锋面）** 称函数 $u(x,t) = U(x - ct)$ 为反应扩散方程 $\partial_t u = D\partial_x^2 u + f(u)$ 以波速 $c$ 传播的**物理容许入侵行波（Admissible Invasion Front）**，若剖面 $U \in C^2(\mathbb{R})$ 满足常微分方程 (18.4)，处处非负有界 $0 < U(\xi) < 1$，且满足渐近边界条件 $\lim_{\xi \to -\infty} U(\xi) = 1$ 与 $\lim_{\xi \to +\infty} U(\xi) = 0$。

**定理 18.1（Fisher–KPP 异宿轨道存在性与最小波速阈值定理）** 设光滑反应项 $f \in C^2([0,1])$ 满足单稳态条件 (18.2) 与 KPP 次线性条件 (18.3)（其中 $r = f'(0) > 0$）。记临界波速为

$$c_* := 2\sqrt{Dr}. \tag{18.5}$$

则：
1. **欠阻尼禁戒（$c < c_*$ 无解）**：当 $c < c_*$ 时，不存在任何满足 $U(\xi) \ge 0$ 的非平凡入侵行波锋面；
2. **过阻尼连续谱存在唯一性（$c \ge c_*$ 单调锋面）**：对任意给定的波速 $c \ge c_*$，方程 (18.4) 存在严格单调递减（$U'(\xi) < 0$）的物理容许入侵行波锋面 $U_c(\xi)$，且在空间平移变换 $\xi \mapsto \xi + \xi_0$ 意义下唯一。当 $\xi \to +\infty$ 时，前哨尾迹具有精确渐近衰减率：
   $$U_c(\xi) \sim \begin{cases} A_c e^{-\lambda_-(c)\xi}, & c > c_*, \\[4pt] (A_* \xi + B_*) e^{-\lambda_* \xi}, & c = c_*, \end{cases} \qquad \lambda_-(c) := \frac{c - \sqrt{c^2 - 4Dr}}{2D}, \quad \lambda_* := \sqrt{\frac{r}{D}}. \tag{18.6}$$

**【证明几何策略 / 相平面陷阱构造直觉】**
引入相空间坐标 $(U, P) := (U, U')$，将二阶方程 (18.4) 改写为平面一阶自治动力系统：

$$\begin{cases} U' = P, \\[4pt] P' = -\dfrac{c}{D}P - \dfrac{1}{D}f(U). \end{cases} \tag{18.7}$$

物理容许行波精确对应于第四象限带状区域 $\{0 \le U \le 1,\ P \le 0\}$ 中从平衡点 $S = (1, 0)$ 出发流入平衡点 $O = (0, 0)$ 的**异宿轨道（Heteroclinic Orbit）**。
- 当 $c < 2\sqrt{Dr}$ 时，$O=(0,0)$ 处线性化矩阵的特征值成共轭复数，切空间旋转迫使一切进入原点的轨道绕原点无限盘旋，直接撞破 $U \ge 0$ 的正锥边界；
- 当 $c \ge 2\sqrt{Dr}$ 时，为了防止从鞍点 $S=(1,0)$ 不稳定流形射出的轨道在中途从斜下方逃逸或穿过纵轴，我们在第四象限精心裁出一个**正向不变直角三角形陷阱（Positively Invariant Trapping Triangle）** $\mathcal{T}_c = \{(U, P) : 0 \le U \le 1,\ -\kappa U \le P \le 0\}$。其中斜边斜率 $-\kappa$ 的选取恰恰利用了 KPP 不等式 $f(U) \le rU$ 与二次特征多项式 $D\kappa^2 - c\kappa + r \le 0$ 在 $c \ge 2\sqrt{Dr}$ 时的实根存在性！只要轨道一头扎进这个密封的几何漏斗，水平分量 $U' = P < 0$ 就会像棘轮一样推着它单调向左直抵原点 $(0,0)$。

**证明**：
**第一步：平衡点局部谱分析与 $c < c_*$ 的非存在性**。
系统 (18.7) 在区间 $[0,1]$ 上恰有两个平衡点 $O=(0,0)$ 与 $S=(1,0)$。之前机械能单调耗散已表明必有 $c > 0$。计算两平衡点处的 Jacobi 矩阵：

$$J(1, 0) = \begin{pmatrix} 0 & 1 \\ -f'(1)/D & -c/D \end{pmatrix}, \qquad J(0, 0) = \begin{pmatrix} 0 & 1 \\ -r/D & -c/D \end{pmatrix}.$$

在 $S=(1,0)$ 处，因 $f'(1) < 0$，行列式 $\det J(1,0) = -f'(1)/D < 0$，故 $S=(1,0)$ 对一切 $c \in \mathbb{R}$ 恒为**双曲鞍点（Hyperbolic Saddle）**，具有一正一负两个实特征值 $\mu_+ > 0 > \mu_-$，其中不稳定特征值 $\mu_+ = \frac{-c + \sqrt{c^2 - 4Df'(1)}}{2D} > 0$ 对应的特征向量为 $\mathbf{e}_+ = (1, \mu_+)^\top$。按中心-不稳定流形定理，从鞍点 $S=(1,0)$ 射向 $U < 1$ 侧的一维不稳定流形分支 $\mathcal{W}^u_-(S)$ 以切方向 $-\mathbf{e}_+ = (-1, -\mu_+)^\top$ 唯一地进入第四象限内部 $\{U < 1,\ P < 0\}$。

在 $O=(0,0)$ 处，$J(0,0)$ 的特征方程为 $D\lambda^2 + c\lambda + r = 0$，解得特征根：

$$\lambda_\pm(c) = \frac{-c \pm \sqrt{c^2 - 4Dr}}{2D}.$$

若 $0 < c < c_* = 2\sqrt{Dr}$，判别式 $\Delta_c = c^2 - 4Dr < 0$，$\lambda_\pm(c) = -\frac{c}{2D} \pm i\omega$（其中 $\omega = \frac{\sqrt{4Dr - c^2}}{2D} > 0$），原点 $O$ 为渐近稳定的双曲螺旋焦点。由 Hartman–Grobman 局部拓扑共轭定理（光滑情形下在极坐标 $U = \rho\cos\theta,\ P = \rho\sin\theta$ 中计算角速度 $\theta' = -\omega + O(\rho) < -\omega/2 < 0$ 当 $\rho \to 0^+$），任何满足 $\lim_{\xi\to+\infty}(U(\xi), P(\xi)) = (0,0)$ 的非平凡解轨道在充分大 $\xi$ 处极角 $\theta(\xi) \to -\infty$，故 $U(\xi) = \rho(\xi)\cos\theta(\xi)$ 必然在无穷多个离散区间上取严格负值，与 $U(\xi) \ge 0$ 矛盾！这证毕结论 1。

**第二步：构造三角形不变陷阱证明 $c \ge c_*$ 时的存在性与单调性**。
现设 $c \ge c_* = 2\sqrt{Dr}$，则判别式 $c^2 - 4Dr \ge 0$。取正实数 $\kappa := \frac{c}{2D} > 0$，它恰好使二次三项式达到极小值：

$$D\kappa^2 - c\kappa + r = -\frac{c^2 - 4Dr}{4D} \le 0. \tag{18.8}$$

在相平面上定义紧致直角三角形区域：

$$\mathcal{T}_c := \bigl\{(U, P) \in \mathbb{R}^2 : 0 \le U \le 1,\ -\kappa U \le P \le 0\bigr\}.$$

我们来逐边检验向量场 $\mathbf{V}(U,P) = \bigl(P, -\frac{c}{D}P - \frac{1}{D}f(U)\bigr)$ 在 $\partial\mathcal{T}_c \setminus \{O, S\}$ 上全部严格指向 $\mathcal{T}_c$ 内部（或切向进入）：
1. **上水平边** $\{0 < U < 1,\ P = 0\}$：外法向为 $(0, 1)$，法向内积为 $P' = -\frac{1}{D}f(U) < 0$，向量场严格垂直向下指向 $\mathcal{T}_c$ 内部；
2. **右竖直边** $\{U = 1,\ -\kappa \le P < 0\}$：外法向为 $(1, 0)$，法向内积为 $U' = P < 0$，向量场严格向左指向 $\mathcal{T}_c$ 内部；
3. **下斜边** $\{0 < U \le 1,\ P = -\kappa U\}$：指向 $\mathcal{T}_c$ 内部的法向量为 $\boldsymbol{\eta}_{\text{in}} = (\kappa, 1)$。利用 KPP 条件 (18.3) $f(U) \le rU$ 及不等式 (18.8)，沿斜边计算内法向投影：
   $$\boldsymbol{\eta}_{\text{in}} \cdot \mathbf{V}(U, -\kappa U) = \kappa(-\kappa U) + \frac{c}{D}(\kappa U) - \frac{1}{D}f(U) \ge \frac{U}{D}\bigl(-D\kappa^2 + c\kappa - r\bigr) \ge 0!$$

因此，$\mathcal{T}_c$ 是动力系统 (18.7) 的严格正向不变集！注意鞍点 $S=(1,0)$ 位于 $\mathcal{T}_c$ 的右上顶点，其底边在 $U=1$ 处高度为 $-\kappa < 0$，故不稳定流形分支 $\mathcal{W}^u_-(S)$ 从 $(1,0)$ 以方向 $(-1, -\mu_+)$ 射入 $\{U < 1,\ P < 0\}$ 的瞬间即完全落入 $\mathcal{T}_c$ 内部，从此对一切 $\xi \in \mathbb{R}$ 被永久囚禁在紧集 $\mathcal{T}_c$ 中，解对一切 $\xi \to +\infty$ 全局存在。在 $\mathcal{T}_c \setminus \{O, S\}$ 内部，由于上边界严格入流，必有 $U'(\xi) = P(\xi) < 0$，故 $U(\xi)$ 严格单调递减且有下界 $0$，极限 $U_\infty := \lim_{\xi\to+\infty} U(\xi) \in [0, 1)$ 必存在。由 Barbalat 引理或 $\omega$-极限集不变性，$(U_\infty, 0)$ 必为 $\mathcal{T}_c$ 中异于 $S$ 的平衡点，唯一可能是 $O=(0,0)$！平移唯一性直接源于鞍点 $S=(1,0)$ 向左下方发出的不稳定流形是一维单支曲线；(18.6) 式则由稳定节点处主慢特征模 $\lambda_-(c)$（临界重根 $c=c_*$ 时含 Jordan 块线性因子 $\xi$）直接给出。$\blacksquare$

> **【反例警示：当 KPP 次线性假设破裂时的“推进波前（Pushed Front）”】**
> 定理 18.1 中“$c_* = 2\sqrt{Dr}$ 完全由 $u=0$ 处的线性化斜率 $f'(0)=r$ 决定”绝非无条件真理，而是 KPP 条件 $f(u) \le f'(0)u$ 的馈赠！若种群具有强烈的互助合作效应（如 $f(u) = u(1-u)(1 + \beta u)$ 且 $\beta > 2$），使得内部某处人均增长率 $f(u)/u$ 大幅超越前哨边缘的 $f'(0) = 1$，上述三角形斜边不等式在 $\kappa = c_*/(2D)$ 处将彻底失守！事实上，当 $\beta > 2$ 时，可显式解出最小容许波速跃升为 $c_{\text{min}}(\beta) = \sqrt{\frac{D\beta}{2}} + \sqrt{\frac{2D}{\beta}} > 2\sqrt{D}$：此时行波不再是由最前端稀疏先遣军拉动的**拉动波前（Pulled Front）**，而是由后方高密度主体大军强力推着走的**推动波前（Pushed Front）**！

### 18.1.3 紧支种子的波速选择机制与 Bramson 对数延迟

既然对每一个 $c \ge c_* = 2\sqrt{Dr}$ 都存在一条完美合法的单调行波解 $U_c(x - ct)$，那么在真实的生物学实验中——比如向一片广袤无垠的空白草原中央播下一小撮紧支种子 $u_0 \in C_c^\infty(\mathbb{R})$（$0 \le u_0 \le 1,\ u_0 \not\equiv 0$）——演化出的入侵波前究竟会挑选连续谱 $[c_*, +\infty)$ 中的哪一个速度？

答案由 Kolmogorov–Petrovskii–Piskunov（1937）一锤定音：**一切紧支（乃至空间超指数快衰减）初值，在大时间极限下无一例外全部自动锁定最慢的临界波速 $c_* = 2\sqrt{Dr}$！**

为什么所有 $c > c_*$ 的超高速行波在自然界中都如此“脆弱”，除非人为作弊否则绝不会自发出现？秘密全部藏在定理 18.1 的远场指数尾迹公式 (18.6) 与第 6 章 `§6.3` 的**抛物极值比较原理**之中！

让我们算一笔三行就能看穿本质的“先遣军指数包络账”。由于 KPP 条件给出 $f(u) \le r u$（$\forall u \in [0,1]$），非线性 Fisher–KPP 方程的任意正解 $u(x,t) \in [0,1]$ 满足微分不等式：

$$\partial_t u - D\partial_x^2 u - r u = f(u) - r u \le 0,$$

即 $u(x,t)$ 恒为线性化增殖扩散方程 $\partial_t w = D\partial_x^2 w + r w$ 的**下解（Subsolution）**！现在，对任意空间指数衰减率 $\lambda > 0$，考察线性方程的精确指数平面波上解：

$$W_\lambda(x, t) := M e^{-\lambda\bigl(x - c(\lambda)t\bigr)}, \qquad c(\lambda) := D\lambda + \frac{r}{\lambda}. \tag{18.9}$$

请仔细端详这条连接衰减率 $\lambda$ 与相速度 $c(\lambda)$ 的**实指数色散曲线** $c(\lambda) = D\lambda + \frac{r}{\lambda}$（它恰好就是特征方程 $D\lambda^2 - c\lambda + r = 0$ 的反解！）：
- 由均值不等式，$c(\lambda) = D\lambda + \frac{r}{\lambda} \ge 2\sqrt{Dr} = c_*$，当且仅当临界空间衰减率 $\lambda = \lambda_* := \sqrt{r/D}$ 时取到全局最小值 $c_*$！
- 若初值 $u_0(x)$ 具有紧支集（比如在 $x > R$ 上恒等于 $0$），那么在全空间上它显然被斜率 $\lambda_*$ 的指数包络从上方压住：存在常数 $M > 0$ 使得 $u_0(x) \le M e^{-\lambda_* x}$ 对一切 $x \in \mathbb{R}$ 成立。
- 根据抛物比较原理，在一切后续时刻 $t > 0$ 都有上界壁垒：
  $$0 \le u(x, t) \le W_{\lambda_*}(x, t) = M e^{-\lambda_*(x - c_* t)}, \qquad \forall (x, t) \in \mathbb{R}\times [0, \infty)! \tag{18.10}$$

不等式 (18.10) 瞬间宣判了所有超临界波速 $c > c_*$ 的死刑：假如观察者以任何严格大于 $c_*$ 的速度 $c > c_*$ 向右奔跑（即沿着射线 $x \ge ct$ 观察），他看到的种群密度满足

$$\sup_{x \ge ct} u(x, t) \le M e^{-\lambda_*(c - c_*)t} \xrightarrow{t \to +\infty} 0!$$

换句话说，那些波速 $c > c_*$ 的快速行波 $U_c(\xi) \sim e^{-\lambda_-(c)\xi}$ 之所以在数学上存在，是因为它们的空间衰减率 $\lambda_-(c) < \lambda_*$ **过于平缓**——只有当上帝在 $t=0$ 时刻预先在无穷远全空间铺设好长长的指数尾巴 $u_0(x) \sim e^{-\lambda x}\ (0 < \lambda < \lambda_*)$，后方增殖才能制造出一种“看起来以超高速 $c(\lambda) = D\lambda + r/\lambda$ 推进”的相位幻觉（就像排成一排的圣诞彩灯按预设时间差依次点亮，表观亮斑速度可以任意大，并非真正的因果迁移！）；而对于任何局域播撒的真实种子，前锋无法跨越 $W_{\lambda_*}$ 壁垒，只能老老实实被卡在最小速度 $c_* = 2\sqrt{Dr}$ 上！

**定理 18.2（KPP 紧支初值渐近波速锁定与 Bramson 对数修正）** 设 $f$ 满足定理 18.1 条件，初值 $u_0 \in L^\infty(\mathbb{R})$ 紧支（或存在 $x_0$ 使 $x > x_0$ 时 $u_0(x) = 0$），满足 $0 \le u_0 \le 1$ 且在某正测度集上严格大于零。则方程 $\partial_t u = D\partial_x^2 u + f(u)$ 的唯一全局光滑解在两个方向上均以渐近波速 $c_* = 2\sqrt{Dr}$ 扩张：

$$\lim_{t \to +\infty} \sup_{|x| \le c t} \bigl(1 - u(x,t)\bigr) = 0 \quad (\forall c \in (0, c_*)), \qquad \lim_{t \to +\infty} \sup_{|x| \ge c t} u(x,t) = 0 \quad (\forall c > c_*). \tag{18.11}$$

更精细地（Bramson 1978–1983 概率分支布朗运动里程碑定理），定义右侧半高波前位置 $x_{1/2}(t) := \sup\{x \in \mathbb{R} : u(x,t) = 1/2\}$，则波前并非简单等于 $c_* t + O(1)$，而是普遍带有精确的**普适对数滞后（Universal Logarithmic Delay）**：

$$x_{1/2}(t) = 2\sqrt{Dr}\,t - \frac{3}{2\lambda_*}\ln t + x_{\text{shift}}(u_0) + o(1) \qquad (t \to +\infty), \tag{18.12}$$

且在共动滞后标架下，波形一致收敛于临界行波：$u\bigl(x_{1/2}(t) + \xi, t\bigr) \to U_{c_*}(\xi)$（其中归一化 $U_{c_*}(0) = 1/2$）。

> **【几何透视：为什么对数滞后系数偏偏是精妙的 $-\frac{3}{2\lambda_*}$？】**
> 把解提取临界指数因子写作 $u(x_* + \xi, t) \approx e^{-\lambda_* \xi} v(\xi, t)$（其中 $x_* = c_* t$）。代入线性化前沿方程后，一阶漂移项奇迹般彻底相消，$v(\xi, t)$ 在前哨半空间 $\xi > 0$ 上满足**一维纯热方程 $\partial_t v = D\partial_\xi^2 v$**；而在后方 $\xi \approx 0$ 处，非线性饱和项 $-ru^2$ 阻止指数暴涨，等效于在 $\xi = 0$ 竖起一堵**零边界吸收墙 $v(0, t) = 0$**！回顾第 5 章镜像法与第 6 章热核：半直线上带吸收边界的热核正是奇对称偶极热核 $\Gamma_{\text{odd}}(\xi, t) \propto \frac{\xi}{(Dt)^{3/2}} e^{-\xi^2/(4Dt)}$——它在壁面附近随时间按 **$t^{-3/2}$** 衰减！为了抵消这个代数衰减因子 $t^{-3/2} = e^{-\frac{3}{2}\ln t}$，波前位置 $x_{1/2}(t)$ 必须向后退让 $\Delta x(t)$ 使得 $e^{\lambda_* \Delta x(t)} \sim t^{-3/2}$，一行对数立得 $\Delta x(t) = -\frac{3}{2\lambda_*}\ln t$！这是热核扩散几何、镜像反射与非线性饱和协同奏响的天籁之音。

---

## 18.2 双稳态势阱、神经脉冲与相分离：Allen–Cahn 与 Cahn–Hilliard 方程

### 18.2.1 双阱自由能景观与非守恒 $L^2$ 梯度流：Allen–Cahn 方程

在 `§18.1` 的单稳态世界里，两个均匀态一强（$u=1$ 稳定）一弱（$u=0$ 线性不稳定），注定发生一边倒的领土入侵。然而在凝聚态物理、材料冶金与细胞膜生物物理中，我们更常遇到势均力敌或亚稳竞争的**双稳态（Bistability）**图景：
- 将一块单轴铁磁体冷却到居里温度（Curie Temperature）以下，局部自发磁化强度序参量 $u(x,t)$ 既可以指向“北极向上”（$u = +1$），也可以指向“南极向下”（$u = -1$），而未磁化的无序态（$u = 0$）反而变成高能量的不稳定鞍脊；
- 将铁-铬（Fe–Cr）或铝-锌（Al–Zn）二元固溶体合金从高温均匀单相急冷（淬火，Quenching）至相图混溶间隙内部，局部组分浓度差 $u(x,t)$ 急切渴望分解为富 A 相（$u \approx +1$）与富 B 相（$u \approx -1$）。

朗道（L. D. Landau）与金兹堡（V. L. Ginzburg）、卡恩（J. W. Cahn）与艾伦（S. M. Allen）用同一个简洁绝伦的**双阱自由能泛函（Ginzburg–Landau Free Energy）**统摄了这一相变热力学景观：设 $\Omega \subset \mathbb{R}^n$ 为有界光滑绝热腔体，定义

$$\mathcal{E}_\varepsilon(u) := \int_\Omega \left( \frac{\varepsilon^2}{2}|\nabla u(x)|^2 + W\bigl(u(x)\bigr) \right) dx, \qquad W(u) := \frac{1}{4}(u^2 - 1)^2, \tag{18.13}$$

其中体相自由能密度 $W(u)$ 在 $u = \pm 1$ 处拥有两个对称等深的能量谷底 $W(\pm 1) = 0$，中间隔着高度为 $W(0) = \frac{1}{4}$ 的势垒；而梯度平方项 $\frac{\varepsilon^2}{2}|\nabla u|^2$（$\varepsilon > 0$ 表征微观相互作用界面厚度尺度）则是大自然对剧烈相变过渡征收的“**界面张力罚金**”——若无此项，序参量会在任意精细尺度上像棋盘一样正负乱跳而不付出任何代价。

给定泛函 $\mathcal{E}_\varepsilon(u)$，在自然绝热零通量边界条件 $\nabla u \cdot \boldsymbol{\nu} = 0$（$\partial\Omega$ 上，其中 $\boldsymbol{\nu}$ 为单位外法向）下，沿任意光滑扰动 $v$ 计算泛函的一阶变分（热力学中称为广义**化学势 $\mu$**）：

$$\left.\frac{d}{ds}\right|_{s=0} \mathcal{E}_\varepsilon(u + sv) = \int_\Omega \Bigl(\varepsilon^2 \nabla u \cdot \nabla v + W'(u) v\Bigr)\,dx = \int_\Omega \underbrace{\Bigl(-\varepsilon^2 \Delta u + W'(u)\Bigr)}_{=:\,\mu = \frac{\delta \mathcal{E}_\varepsilon}{\delta u}} v\,dx. \tag{18.14}$$

系统如何沿着能量地形 $\mathcal{E}_\varepsilon$ 向谷底滑落？我们在无穷维函数流形上必须先指定一把丈量“演化速度大小”的**黎曼度量（内积）**！

如果序参量 $u$ 是铁磁体的局部自旋磁矩或晶格有序-无序度——它在空间每一点都可以原地翻转，**不需要守恒全空间总积分 $\int_\Omega u\,dx$**——最自然的内积便是平坦的 $L^2(\Omega)$ 内积 $\langle v_1, v_2 \rangle_{L^2} = \int_\Omega v_1 v_2\,dx$。令演化速度等于负 $L^2$ 梯度 $\partial_t u = -\operatorname{grad}_{L^2}\mathcal{E}_\varepsilon(u) = -\mu$，便直接诞生二阶半线性抛物型的 **Allen–Cahn 方程**（1979）：

$$\partial_t u = \varepsilon^2 \Delta u - W'(u) = \varepsilon^2 \Delta u + u - u^3 \qquad \text{in } \Omega \times (0, \infty), \qquad \nabla u \cdot \boldsymbol{\nu} = 0 \quad \text{on } \partial\Omega. \tag{18.15}$$

沿经典光滑解求时间导数，能量耗散律一目了然：

$$\frac{d}{dt}\mathcal{E}_\varepsilon\bigl(u(t)\bigr) = \int_\Omega \mu\,\partial_t u\,dx = -\int_\Omega |\mu|^2\,dx = -\|\partial_t u\|_{L^2(\Omega)}^2 \le 0, \tag{18.16}$$

而总质量变化率 $\frac{d}{dt}\int_\Omega u\,dx = \int_\Omega (u - u^3)\,dx$ 一般并不为零！

### 18.2.2 鞍-鞍异宿连接：唯一波速锁定与偏置势阱吞并

当一维空间 $\mathbb{R}$ 左半轴处于 $u = +1$ 相、右半轴处于 $u = -1$ 相时，两相交界处的**畴壁（Domain Wall）**将如何运动？为了同时涵盖对称双阱与外磁场偏置下的非对称双阱，考察一般的三次双稳态反应项：

$$\partial_t u = \varepsilon^2 \partial_x^2 u + f_a(u), \qquad f_a(u) := (1 - u^2)(u - a) = -W_a'(u), \qquad a \in (-1, 1), \tag{18.17}$$

其中 $u = \pm 1$ 均为局部渐近稳定平衡点（$f_a'(\pm 1) = -2(1 \mp a) < 0$），中间阈值点 $u = a$ 为不稳定平衡点（$f_a'(a) = 1 - a^2 > 0$）。计算两阱自由能深度差：

$$W_a(1) - W_a(-1) = -\int_{-1}^1 (1 - u^2)(u - a)\,du = \frac{4}{3}a. \tag{18.18}$$

当 $a = 0$ 时，$W_0(u) = \frac{1}{4}(u^2 - 1)^2$ 两阱严格等深；当 $-1 < a < 0$ 时，$W_a(+1) < W_a(-1)$，即 $u = +1$ 是能量更低的**全局基态真真空**，而 $u = -1$ 是能量较高的**亚稳态（假真空）**。

![图 18.2：双稳态势阱翻滚几何：等深阱驻波畴壁、偏置阱吞并波与 FitzHugh–Nagumo 可兴奋神经脉冲回路](./img/fig_18_2.png)

*图 18.2：双稳态鞍-鞍异宿波速锁定与可兴奋神经脉冲几何机制。（a）对称双阱倒置势两峰等高，鞍-鞍连接强迫波速 $c=0$，给出静止双曲正切畴壁；（b）偏置双阱存在唯一波速 $c = -\sqrt{2}\varepsilon a$ 使阻尼耗散恰好抵消势阱深度差 $\Delta V = -\frac{4}{3}a$，驱动真真空匀速吞并亚稳相；（c）引入慢恢复变量 $w$ 后打破梯度流单向宿命，通过前后沿等速追尾闭合成自复位孤立神经动作电位脉冲。*

**定理 18.3（双稳态鞍-鞍异宿连接唯一波速定理）** 对任意不对称参数 $a \in (-1, 1)$，一维双稳态 Allen–Cahn 方程 (18.17) 满足 $U(-\infty) = +1,\ U(+\infty) = -1$ 的行波解 $u(x,t) = U(x - ct)$ **当且仅当波速取唯一精确值**

$$c = c(a) = -\sqrt{2}\,\varepsilon a \tag{18.19}$$

时存在！且该畴壁剖面（在空间平移下唯一）具有显式解析表达式：

$$U(\xi) = -\tanh\left(\frac{\xi - \xi_0}{\sqrt{2}\,\varepsilon}\right), \qquad \xi = x - c(a)t. \tag{18.20}$$

特别地：
1. **对称等深双阱（$a = 0$）**：波速严格为零 $c(0) = 0$，一维平直畴壁永恒静止；
2. **偏置非等深双阱（$a \neq 0$）**：$\operatorname{sgn}(c) = \operatorname{sgn}\bigl(W_a(-1) - W_a(+1)\bigr)$，低自由能稳定相必然以正比于自由能差和界面宽度 $\varepsilon$ 的恒定速度匀速吞并高自由能亚稳相！

**【证明几何策略 / 鞍-鞍横截维数计数】**
为什么 `§18.1` 的 Fisher–KPP 拥有一整个无穷射线 $[c_*, \infty)$ 的波速，而这里的 Allen–Cahn 却把波速死死钉在一个孤立实数 $c(a)$ 上？在二维行波相平面 $(U, U') \in \mathbb{R}^2$ 中看一眼维数全明白了！
- Fisher–KPP 是**鞍点到稳定结点（Saddle-to-Node）**连接：鞍点不稳定流形是 $1$ 维曲线，而稳定结点的吸引盆是 $2$ 维开集。一条 $1$ 维曲线射进 $2$ 维大海，稍微改改阻尼参数 $c$ 照样稳稳落进海里（余维数 $0$，结构稳定，故形成连续波速谱）！
- 双稳态 Allen–Cahn 的倒置势 $V_{\text{eff}}(U) = -W_a(U)$ 在 $U = +1$ 与 $U = -1$ 处**两个都是局部极大值山顶（双曲鞍点）**！从 $(+1, 0)$ 射出的不稳定流形是 $1$ 维曲线，能够爬上 $(-1, 0)$ 的稳定流形**也是 $1$ 维曲线**！在 $\mathbb{R}^2$ 平面上要让两条 $1$ 维曲线迎头接吻重合（**鞍-鞍连接 Saddle-to-Saddle**），余维数恰好等于 $1$：阻尼 $c$ 稍微大一丝，质点半路耗光动能掉回谷底 $U = a$；阻尼 $c$ 稍微小一丝，质点翻过右侧矮山顶直接飞出 $U < -1$ 坠入深渊！唯有那个分毫不差耗掉两山高度差 $V_{\text{eff}}(+1) - V_{\text{eff}}(-1)$ 的黄金阻尼 $c(a)$ 才能架起这座独木桥！

**证明**：
将 $u(x,t) = U(\xi)$ 代入 (18.17)，得行波常微分方程：

$$\varepsilon^2 U''(\xi) + c U'(\xi) - W_a'\bigl(U(\xi)\bigr) = 0, \qquad U(\pm\infty) = \mp 1, \quad U'(\pm\infty) = 0. \tag{18.21}$$

首先证明波速符号与能量平衡关系：将 (18.21) 两边同乘 $U'(\xi)$ 并在 $\mathbb{R}$ 上积分，利用边界处 $U'(\pm\infty) = 0$ 及 (18.18)，立得：

$$c \int_{-\infty}^{+\infty} \bigl(U'(\xi)\bigr)^2\,d\xi = \Bigl[ W_a\bigl(U(\xi)\bigr) - \frac{\varepsilon^2}{2}\bigl(U'(\xi)\bigr)^2 \Bigr]_{-\infty}^{+\infty} = W_a(-1) - W_a(+1) = -\frac{4}{3}a. \tag{18.22}$$

因为非常数连接解必有 $\int_{\mathbb{R}}(U')^2 d\xi > 0$，故 $c$ 的符号被 $-\frac{4}{3}a$ 唯一决定；特别当 $a = 0$ 时立即推出 $c = 0$！

其次，直接代入双曲正切试探函数 $U(\xi) = -\tanh(\beta \xi)$（$\beta > 0$）。利用恒等式 $\tanh' = 1 - \tanh^2$，计算一阶与二阶导数：

$$U'(\xi) = -\beta\bigl(1 - U^2\bigr), \qquad U''(\xi) = 2\beta U U'(\xi) = -2\beta^2 U\bigl(1 - U^2\bigr).$$

将其代入行波方程 (18.21) 左端并提取非零公因式 $(1 - U^2)$：

$$\varepsilon^2 U'' + c U' + (1 - U^2)(U - a) = (1 - U^2)\Bigl[ \bigl(1 - 2\varepsilon^2\beta^2\bigr) U - (c\beta + a) \Bigr] = 0.$$

令 $U$ 的一次项与常数项系数同时归零，唯一解出 $\beta = \frac{1}{\sqrt{2}\varepsilon}$ 与 $c = -\frac{a}{\beta} = -\sqrt{2}\,\varepsilon a$，完美给出显式行波 (18.20)！（至于一般双稳态非线性项下波速的严格唯一性：设 $c_1 < c_2$ 均存在单调递减异宿轨 $U_1, U_2$，由于 $U'(\xi) < 0$，可反解为相平面图像 $P = P_i(U) < 0,\ U \in (-1, 1)$，满足 $\varepsilon^2 P_i \frac{dP_i}{dU} + c_i P_i + f_a(U) = 0$；两式相减得 $\frac{\varepsilon^2}{2}\frac{d}{dU}(P_2^2 - P_1^2) = -(c_2 P_2 - c_1 P_1)$，由最大值原理与两端点 $P_i(\pm 1) = 0$ 立即导出 $c_1 = c_2$ 矛盾）。$\blacksquare$

### 18.2.3 打破梯度流枷锁：可兴奋介质与 FitzHugh–Nagumo 神经脉冲

定理 18.3 同时暴露了单标量梯度流在生命科学中的一个致命局限：在神经轴突或心肌纤维中，静息膜电位（对应 $u = -1$ 或归一化后的 $u = 0$）是低能稳定态。如果用单标量双稳态方程描述神经放电，一旦局部电压跨过激发阈值跃升到去极化高电位平台，整根神经纤维就会被单向畴壁永久占据，再也无法自动复位回静息电位——生物体发一次神经冲动就会陷入痉挛瘫痪！

1952 年霍奇金与赫胥黎（A. L. Hodgkin & A. F. Huxley，1963 年诺贝尔生理学或医学奖）通过对枪乌贼巨轴突的跨膜离子流实验揭示了生命的精巧设计，后经菲茨休（R. FitzHugh, 1961）与南云仁一（J. Nagumo, 1962）提炼为双组分反应扩散典范——**FitzHugh–Nagumo（FHN）可兴奋介质模型**：

$$\begin{cases} \partial_t u = D_u \Delta u + u(1 - u)(u - a) - w, \\[4pt] \partial_t w = \delta (u - \gamma w), \end{cases} \qquad 0 < a < \frac{1}{2}, \quad 0 < \delta \ll 1. \tag{18.23}$$

这里的几何机关在于引入了时间尺度极慢（$\delta \ll 1$）的**钾离子通道恢复变量 $w$**，一举打破了泛函梯度流的单向宿命，制造出**快慢尺度分离的同宿环（Fast-Slow Homoclinic Loop）**：
1. **静息阈值门卫**：当 $w = 0$ 时，快电压方程具有双稳态零点 $u \in \{0, a, 1\}$，且因 $0 < a < 1/2$，去极化态 $u=1$ 的势阱比静息态 $u=0$ 更深。微小扰动（$u < a$）直接跌回 $u=0$ 湮灭；一旦刺激越过阈值 $u > a$，**前锋触发波（Front）**立刻按定理 18.3 以正速度 $c_{\text{front}}(w=0) > 0$ 向远方急驰扩张！
2. **慢恢复追尾复位**：在已被激活的脉冲高台内部（$u \approx 1$），慢变量 $w$ 以速率 $\delta$ 缓慢爬升。观察快方程源项 $F(u; w) = u(1-u)(u-a) - w$：随着 $w$ 不断增大，双阱发生倾斜反转，原本较深的右阱变得越来越浅！当 $w$ 爬升至临界恢复值 $w_{\text{back}} > 0$ 时，从高台跳回左支低谷的**后沿复位波（Back）**恰好追上前沿速度 $c_{\text{back}}(w_{\text{back}}) = c_{\text{front}}(0)$！
3. **绝对不应期与二维螺旋波**：跳回负超极化分支后，$w$ 再缓慢指数衰减回 $(0,0)$，在脉冲尾部留下一段暂时无法被二次点燃的“不应期尾迹”。而在二维心肌薄片或 Belousov–Zhabotinsky（BZ）铁催化丙二酸化学培养皿中，一旦一条行波脉冲被局部障碍物截断产生自由断端，断端处极大的界面曲率会减缓局部法向推进速度（提前剧透 `§18.4` 曲率效应！），迫使断端向内卷曲盘旋，形成永不停歇的**拓扑旋转螺旋波（Rotating Spiral Wave）**——这正是临床医学中心室心动过速与致命心室颤动（Ventricular Fibrillation）的偏微分方程几何真身！

### 18.2.4 质量守恒的铁律：$\dot{H}^{-1}$ 对偶度量与四阶 Cahn–Hilliard 相分离

现在回到材料科学的核心难题：对于淬火后的二元铁铬合金，序参量 $u(x,t) = c_{\text{Cr}}(x,t) - c_{\text{Fe}}(x,t)$ 代表两种金属原子的局部浓度差。在低于核反应能量的冶金炉里，铁原子绝不可能凭空变成铬原子！这意味着演化方程必须在每一时刻严格满足**全局质量守恒定律**：

$$\frac{d}{dt}\int_\Omega u(x,t)\,dx \equiv 0 \iff \int_\Omega u(x,t)\,dx = \int_\Omega u_0(x)\,dx = m_0 |\Omega|. \tag{18.24}$$

Allen–Cahn 方程 (18.15) 违反了质量守恒，因为平坦的 $L^2$ 度量假定“在空间某点原地增减浓度”只需付出正比于 $|\partial_t u|^2$ 的局部代价，哪怕是从样品左端瞬间消失一克铬并在右端凭空变出一克铬（超距幽灵搬运！）也毫不额外收费！在真实晶体中，原子只能通过晶格空位从一处**连续横向输运**到另一处（即连续性方程 $\partial_t u + \nabla \cdot \mathbf{J} = 0$）：把质量搬运跨越宏观距离 $L$ 所耗费的摩擦功远大于原地微调！

如何在数学上赋予无穷维守恒相空间 $\mathcal{M}_{m_0} := \left\{u \in H^1(\Omega) : \int_\Omega u\,dx = m_0|\Omega|\right\}$ 一把精准反映“长程搬运阻力”的黎曼度量？答案正是负一阶齐次 Sobolev 对偶空间 **$\dot{H}^{-1}(\Omega)$ 度量**（它也是第 27 章 `§27.2` 非线性 Wasserstein 最优传输度量 $W_2$ 在常数背景密度附近的精确线性化切度量！）。

**定义 18.2（零均值切空间与 $\dot{H}^{-1}(\Omega)$ 输运内积）** 在有界光滑连通域 $\Omega \subset \mathbb{R}^n$ 上，记守恒流形 $\mathcal{M}_{m_0}$ 的零均值切空间为 $V_0 := \left\{\zeta \in L^2(\Omega) : \int_\Omega \zeta(x)\,dx = 0\right\}$。由第 12 章 `§12.4` Fredholm 择一性，对每个 $\zeta \in V_0$，纯 Neumann 泊松边值问题

$$-\Delta \psi_\zeta = \zeta \quad \text{in } \Omega, \qquad \nabla \psi_\zeta \cdot \boldsymbol{\nu} = 0 \quad \text{on } \partial\Omega, \qquad \int_\Omega \psi_\zeta\,dx = 0 \tag{18.25}$$

存在唯一弱解 $\psi_\zeta := (-\Delta_N)^{-1}\zeta \in H^1(\Omega) \cap V_0$（其中 $-\nabla \psi_\zeta$ 即为实现密度变化率 $\zeta$ 所需的最小动能无旋物质通量 $\mathbf{J}$）。定义 $V_0$ 上的 **$\dot{H}^{-1}(\Omega)$ 黎曼内积**为：

$$\langle \zeta_1, \zeta_2 \rangle_{\dot{H}^{-1}} := \int_\Omega \nabla \psi_{\zeta_1} \cdot \nabla \psi_{\zeta_2}\,dx = \int_\Omega \zeta_1 (-\Delta_N)^{-1}\zeta_2\,dx. \tag{18.26}$$

**定理 18.4（Cahn–Hilliard 方程的 $\dot{H}^{-1}$ 梯度流导出与旋节线分解准则）**
1. **梯度流结构**：双阱自由能泛函 $\mathcal{E}_\varepsilon(u)$ 在守恒流形 $(\mathcal{M}_{m_0}, \langle \cdot, \cdot \rangle_{\dot{H}^{-1}})$ 上的最速下降梯度流 $\partial_t u = -\operatorname{grad}_{\dot{H}^{-1}}\mathcal{E}_\varepsilon(u)$ 精确给出四阶抛物型 **Cahn–Hilliard 方程**（1958）：
   $$\partial_t u = \Delta \mu = \Delta\Bigl(-\varepsilon^2 \Delta u + W'(u)\Bigr) = -\varepsilon^2 \Delta^2 u + \nabla\cdot\bigl(W''(u)\nabla u\bigr) \qquad \text{in } \Omega \times (0,\infty), \tag{18.27}$$
   配以双重自然零通量边界条件：
   $$\nabla u \cdot \boldsymbol{\nu} = 0, \qquad \nabla \mu \cdot \boldsymbol{\nu} = 0 \qquad \text{on } \partial\Omega \times (0,\infty). \tag{18.28}$$
   其光滑解严格保持总质量守恒 $\int_\Omega u(t)\,dx \equiv m_0|\Omega|$，且自由能沿轨道单调递减：
   $$\frac{d}{dt}\mathcal{E}_\varepsilon\bigl(u(t)\bigr) = -\|\partial_t u\|_{\dot{H}^{-1}}^2 = -\int_\Omega |\nabla \mu|^2\,dx \le 0. \tag{18.29}$$
2. **旋节线分解（Spinodal Decomposition）带通波长选择**：对于对称双阱 $W(u) = \frac{1}{4}(u^2-1)^2$，当均匀淬火合金的平均浓度 $m_0$ 落在自由能严格凹的**旋节线区间（Spinodal Region）**
   $$W''(m_0) = 3m_0^2 - 1 < 0 \iff |m_0| < \frac{1}{\sqrt{3}} \approx 0.5774 \tag{18.30}$$
   内时，常数态 $u \equiv m_0$ 对满足 $0 < k < k_c := \frac{\sqrt{1 - 3m_0^2}}{\varepsilon}$ 的空间波数发生线性失稳，且具有唯一最快指数增长特征波数与初期海绵相特征波长：
   $$k_{\max} = \frac{\sqrt{1 - 3m_0^2}}{\sqrt{2}\,\varepsilon}, \qquad \ell_{\text{CH}} = \frac{2\pi}{k_{\max}} = \frac{2\sqrt{2}\,\pi\varepsilon}{\sqrt{1 - 3m_0^2}}. \tag{18.31}$$

**【证明几何策略 / 负扩散爬坡与四阶双调和制动直觉】**
为什么同一份自由能 $\mathcal{E}_\varepsilon(u)$ 换一把尺子 $\dot{H}^{-1}$ 就跳出了四阶导数 $-\varepsilon^2 \Delta^2 u$？由菲克扩散定律，物质通量正比于化学势负梯度 $\mathbf{J} = -\nabla \mu$，代入质量守恒 $\partial_t u = -\nabla\cdot\mathbf{J} = \Delta \mu$，二阶散度套在二阶化学势 $\mu = -\varepsilon^2 \Delta u + W'(u)$ 外面，自然升至四阶！更精彩的是相分离初期机制：当 $|m_0| < 1/\sqrt{3}$ 时，二阶项系数 $W''(m_0) < 0$，方程主低阶部变成了 $\partial_t u \approx -|W''(m_0)|\Delta u$——这赫然是第 6 章 `§6.2` 中令高频噪声瞬间雪崩爆炸的**逆向热方程（上坡扩散 Uphill Diffusion：浓度略高处反而拼命从周围抽吸同类原子！）**！好在四阶界面张力项 $-\varepsilon^2 \Delta^2 u$ 在傅里叶空间化作强力制动器 $-\varepsilon^2 k^4$，彻底扼杀了极高频紫外发散，与上坡扩散 $+|W''(m_0)|k^2$ 联手托举出有限特征波长 $\ell_{\text{CH}} \propto \varepsilon$ 的纳米交织海绵结构！

**证明**：
1. 设 $u \in \mathcal{M}_{m_0}$ 光滑且满足 $\nabla u \cdot \boldsymbol{\nu} = 0$。对任意零均值切向量 $\zeta = -\Delta \psi_\zeta \in V_0$（$\nabla \psi_\zeta \cdot \boldsymbol{\nu} = 0$），记 $\mathcal{G} := \operatorname{grad}_{\dot{H}^{-1}}\mathcal{E}_\varepsilon(u) \in V_0$ 及 $\Phi := (-\Delta_N)^{-1}\mathcal{G}$。由梯度定义与分部积分（当 $\nabla \mu \cdot \boldsymbol{\nu} = 0$ 时边界项消失）：
   $$\int_\Omega \nabla \Phi \cdot \nabla \psi_\zeta\,dx = \langle \mathcal{G}, \zeta \rangle_{\dot{H}^{-1}} = d\mathcal{E}_\varepsilon(u)[\zeta] = \int_\Omega \mu (-\Delta \psi_\zeta)\,dx = \int_\Omega \nabla \mu \cdot \nabla \psi_\zeta\,dx.$$
   由于 $\psi_\zeta$ 遍历 $H^1(\Omega) \cap V_0$，立得 $\nabla \Phi = \nabla \mu$，从而 $\mathcal{G} = -\Delta \Phi = -\Delta \mu$！取负梯度 $\partial_t u = -\mathcal{G} = \Delta \mu$ 即得方程 (18.27)。对 (18.27) 在 $\Omega$ 上积分并用散度定理结合 $\nabla\mu\cdot\boldsymbol{\nu}=0$ 即证质量守恒；对 $\mathcal{E}_\varepsilon(u(t))$ 求导并用分部积分立得 $\frac{d}{dt}\mathcal{E}_\varepsilon = \int_\Omega \mu \Delta \mu\,dx = -\int_\Omega |\nabla\mu|^2\,dx \le 0$。
2. 令 $u(x,t) = m_0 + \tilde{u}(x,t)$，在 $u \equiv m_0$ 处将 (18.27) 线性化得 $\partial_t \tilde{u} = -\varepsilon^2 \Delta^2 \tilde{u} + W''(m_0)\Delta \tilde{u}$。将 $\tilde{u}$ 按区域 $\Omega$ 的 Laplace–Neumann 本征模 $e^{\sigma(k)t}\phi_k(x)$（$-\Delta \phi_k = k^2 \phi_k,\ k > 0$，满足两重零通量边界条件！）展开，直接得到四次色散关系：
   $$\sigma(k) = -W''(m_0) k^2 - \varepsilon^2 k^4 = k^2\bigl(1 - 3m_0^2 - \varepsilon^2 k^2\bigr). \tag{18.32}$$
   当 $|m_0| < 1/\sqrt{3}$ 时，$1 - 3m_0^2 > 0$，$\sigma(k) > 0 \iff 0 < k < \frac{\sqrt{1-3m_0^2}}{\varepsilon}$；对 $k^2$ 求导令 $\frac{d\sigma}{d(k^2)} = (1-3m_0^2) - 2\varepsilon^2 k^2 = 0$，唯一解出最大增长波数 $k_{\max} = \frac{\sqrt{1-3m_0^2}}{\sqrt{2}\varepsilon}$（最大增长率 $\sigma_{\max} = \frac{(1-3m_0^2)^2}{4\varepsilon^2}$），即得 (18.31)。$\blacksquare$

在初期旋节线分解迅速生成宽度 $\sim \ell_{\text{CH}}$ 的双连续迷宫相之后，Cahn–Hilliard 演化进入漫长的非线性**粗化与奥斯特瓦尔德熟化（Ostwald Ripening）**阶段：小液滴界面曲率高、表面吉布斯-汤姆孙（Gibbs–Thomson）化学势 $\mu$ 偏高，溶质顺着 $-\nabla \mu$ 穿过基体扩散并沉积到大液滴上，“大鱼吃小鱼”使平均相畴特征尺度按著名的 **Lifshitz–Slyozov–Wagner 幂律 $L(t) \sim t^{1/3}$** 持续长大，而正负两相的体积比始终纹丝不动！

### 18.2.5 保结构数值离散原理：凸凹能量分裂与半隐式傅里叶谱算法

在编写数值实验对比二维 Allen–Cahn 与四阶 Cahn–Hilliard 演化（对应交付主题 `sec18_02_allen_cahn_vs_cahn_hilliard.py`）时，若直接采用显式欧拉或显式龙格-库塔法离散四阶双调和算子 $-\varepsilon^2 \Delta^2 u$，CFL 稳定性条件将遭遇灾难性的四次方网格惩罚 $\Delta t \lesssim \Delta x^4 / \varepsilon^2$（例如 $256 \times 256$ 网格上时间步长被迫缩至 $10^{-9}$！）；而若用全隐式格式处理非线性三次项 $u^3$，每步又需昂贵的全局牛顿迭代且未必无条件保能量耗散。

现代相场计算几何的金科玉律是 **Eyre 凸凹分裂（Convex-Concave Splitting）与线性稳定化半隐式傅里叶谱方法**：将非凸双阱势 $W(u) = \frac{1}{4}(u^2-1)^2$ 拆分为强凸二次部与凹余项之差：

$$W(u) = W_{\text{convex}}(u) - W_{\text{concave}}(u) := \frac{S}{2}u^2 - \left(\frac{S+1}{2}u^2 - \frac{1}{4}u^4 - \frac{1}{4}\right), \qquad S \ge 2.$$

时间推进时，对强耗散高阶线性项与凸稳定化项 $W_{\text{convex}}'(u) = S u$ 取**隐式**，对凹非线性余项 $(S+1)u - u^3$ 取**显式**！在二维周期方盒 $\Omega = [0, 2\pi]^2$ 上利用快速傅里叶变换（FFT，严格遵循本书全局约定 $\mathcal{F}(\partial^\alpha u)(\xi) = (i\xi)^\alpha \hat{u}(\xi)$，记波数平方 $K^2 = \xi_1^2 + \xi_2^2$），单步更新完全对角化、无需求解任何矩阵方程，且同时实现**机器精度质量守恒（$\hat{u}^{m+1}(0,0) \equiv \hat{u}^m(0,0)$）**与大步长自由能单调递减：

```python
import numpy as np

def evolve_ac_vs_ch_spectral(N=256, L=2*np.pi, eps=0.05, dt_ac=5e-3, dt_ch=2e-3, steps=2000):
    """二维周期域上非守恒 Allen-Cahn 与四阶守恒 Cahn-Hilliard 半隐式稳定谱求解器"""
    x = np.linspace(0, L, N, endpoint=False)
    kx = np.fft.fftfreq(N, d=L/(2*np.pi*N))
    KX, KY = np.meshgrid(kx, kx, indexing='ij')
    K2 = KX**2 + KY**2
    K4 = K2**2

    # 同一组带微小偏置的白噪声初值，凸显质量不守恒吞并 vs 质量严格守恒海绵粗化
    rng = np.random.default_rng(42)
    u0 = 0.04 + 0.08 * (rng.random((N, N)) - 0.5)
    u_ac, u_ch = u0.copy(), u0.copy()
    S = 2.0  # 凸凹分裂稳定化常数 (S >= max_{|u|<=1} |W''(u)| = 2)

    # 预计算傅里叶空间对角隐式乘子（零除误差安全，且 CH 在 K2=0 处乘子恒为 1 严格锁死总质量！）
    denom_ac = 1.0 + dt_ac * (eps**2 * K2 + S)
    denom_ch = 1.0 + dt_ch * (eps**2 * K4 + S * K2)

    def free_energy(u):
        ux = np.fft.ifft2(1j * KX * np.fft.fft2(u)).real
        uy = np.fft.ifft2(1j * KY * np.fft.fft2(u)).real
        return np.sum(0.5 * eps**2 * (ux**2 + uy**2) + 0.25 * (u**2 - 1.0)**2) * (L / N)**2

    mass_log, energy_log = [], []
    for step in range(steps):
        if step % 100 == 0:
            mass_log.append((u_ac.mean(), u_ch.mean()))
            energy_log.append((free_energy(u_ac), free_energy(u_ch)))

        # Allen-Cahn: (1 + dt*(eps^2*(-Delta) + S)) u^{n+1} = u^n + dt*((S+1)u^n - (u^n)^3)
        nl_ac_hat = np.fft.fft2((S + 1.0) * u_ac - u_ac**3)
        u_ac = np.fft.ifft2((np.fft.fft2(u_ac) + dt_ac * nl_ac_hat) / denom_ac).real

        # Cahn-Hilliard: (1 + dt*(eps^2*Delta^2 - S*Delta)) u^{n+1} = u^n + dt*Delta((u^n)^3 - (S+1)u^n)
        nl_ch_hat = np.fft.fft2((S + 1.0) * u_ch - u_ch**3)
        u_ch = np.fft.ifft2((np.fft.fft2(u_ch) + dt_ch * K2 * nl_ch_hat) / denom_ch).real

    return u0, u_ac, u_ch, np.array(mass_log), np.array(energy_log)
```

请留意代码中第 36 行一个极其精妙的几何细节：在零频率模 $(K_x, K_y) = (0, 0)$ 处，$K^2 = 0$ 且 `denom_ch[0,0] = 1.0`，因此每一步迭代都有 $\hat{u}_{\text{ch}}^{n+1}(0,0) = \hat{u}_{\text{ch}}^n(0,0)$——即便迭代百万步，Cahn–Hilliard 数值解的全空间总质量误差依然锁死在 IEEE 双精度浮点下限 $10^{-16}$！

![图 18.3：非守恒 $L^2$ 梯度流 Allen–Cahn 与质量守恒 $\dot{H}^{-1}$ 梯度流 Cahn–Hilliard 相分离演化对比](./img/fig_18_3.png)

*图 18.3：同一微偏置随机初值（$\bar{u}_0 = 0.04,\ \varepsilon = 0.05$）在非守恒 $L^2$ 梯度流 Allen–Cahn 方程（上排 a1–a4）与质量守恒 $\dot{H}^{-1}$ 梯度流四阶 Cahn–Hilliard 方程（下排 b1–b4）下的相分离演化对比。Allen–Cahn 中少数相液滴按曲率收缩直至单相吞并全局；Cahn–Hilliard 则先经负扩散旋节线分解选出特征波长 $\ell_{\text{CH}} \approx 0.45$，随后保持双连续海绵结构持久粗化，右侧曲线（c–d）验证机器精度质量守恒（$|\bar{u}(t)-\bar{u}_0| \le 6.9\times 10^{-16}$）与自由能严格单调递减。*

---

## 18.3 图灵失稳（Turing Instability）：扩散本是抹平器，为何反而雕刻出生命花纹？

### 18.3.1 1952 年的形态发生学悖论：当两个稳定器叠加出空间不稳定性

在破译了恩尼格玛密码、奠定了现代计算机科学根基之后，阿兰·图灵（Alan M. Turing）在生命最后岁月将目光投向了理论生物学最深邃的谜题——**胚胎形态发生（Morphogenesis）**。受精卵最初是一个高度球对称的均质细胞团，周围环境也没有人拿着画笔按照基因坐标去点染斑马的条纹、金钱豹的玫瑰斑或热带神仙鱼的荧光迷宫。是什么物理机制打破了连续平移与旋转对称性，无中生有地丈量出精准的空间波长？

1952 年，图灵在伦敦皇家学会发表了传世名篇《形态发生的化学基础》，提出了一个在当时令所有物理学家和化学家瞠目结舌的假说：假设胚胎组织内存在两种被称为**形态发生素（Morphogens）**的化学信号分子 $u(x,t)$ 与 $v(x,t)$。
1. 当把它们关在充分搅拌、消除一切空间梯度的烧杯里时（无扩散常微分方程系统），均匀化学平衡点 $(u_*, v_*)$ **绝对渐近稳定**——任何浓度起伏都会迅速衰减回死水一潭；
2. 单独看空间扩散算子 $D_u \Delta u$ 与 $D_v \Delta v$，按第 6 章 `§6.3` 能量耗散律，它们各自也都是纯粹抹平梯度的**稳定耗散器**；
3. **图灵惊雷**：只要两种分子的空间扩散速率存在足够大的悬殊差异（$D_v \gg D_u$），把“局部稳定的化学反应”与“局部抹平的空间扩散”相加耦合，均匀稳态竟然会**自发失稳**，并在特定有限空间波长上生长出永恒不灭的周期性化学驻波斑图！

在深入严格推导之前，让我们先排除两个平凡陷阱，看清为什么图灵失稳是一场货真价实的双组分非对称奇迹：
- **单标量方程绝无图灵失稳**：考虑单组分反应扩散方程 $\partial_t u = D\Delta u + f(u)$（绝热零通量边界 $\nabla u \cdot \boldsymbol{\nu} = 0$）。若均匀平衡点 $u_*$ 在无扩散时线性稳定，即 $f'(u_*) < 0$，则对区域 $\Omega$ 的任意 Laplace–Neumann 本征模 $-\Delta \phi_m = k_m^2 \phi_m$（$k_m^2 \ge 0$，见第 9 章 `§9.1`），微扰增长率恒为 $\sigma(k_m^2) = f'(u_*) - D k_m^2 \le f'(u_*) < 0$——扩散只会让稳定点更稳定！
- **等扩散率多组分系统绝无图灵失稳**：即便有任意 $N$ 种化学物质耦合 $\partial_t \mathbf{u} = D\Delta \mathbf{u} + \mathbf{R}(\mathbf{u})$，只要所有分子扩散快慢相同（扩散矩阵为标量阵 $D I_N$），线性化算子在波数 $k_m$ 上的特征值就只是把常微分 Jacobi 矩阵 $J = D\mathbf{R}(\mathbf{u}_*)$ 的全体特征值整齐向左平移 $-D k_m^2$：$\operatorname{Re}\sigma_j(k_m^2) = \operatorname{Re}\lambda_j(J) - D k_m^2 < 0$。均匀汤照样稳如泰山！

因此，生命花纹得以浮现的第一把钥匙，恰恰在于**激活剂与抑制剂分子半径或膜结合阻尼的不对称性所导致的扩散速率差 $D_u \neq D_v$**！

### 18.3.2 色散矩阵特征值完整推导：短程自激活与长程侧抑制

设 $\Omega \subset \mathbb{R}^n$ 为有界光滑连通域（如胚胎表皮薄片），边界绝热封闭（无外部形态发生素注入，确保一切花纹皆为系统内禀自发涌现！）：

$$\begin{cases} \partial_t u = D_u \Delta u + f(u, v), \\[4pt] \partial_t v = D_v \Delta v + g(u, v), \end{cases} \quad \text{in } \Omega \times (0, \infty), \qquad \nabla u \cdot \boldsymbol{\nu} = \nabla v \cdot \boldsymbol{\nu} = 0 \quad \text{on } \partial\Omega, \tag{18.33}$$

其中扩散系数 $D_u > 0,\ D_v > 0$。设 $(u_*, v_*)$ 为空间均匀稳态解，即 $f(u_*, v_*) = g(u_*, v_*) = 0$，记该点处的反应动力学 Jacobi 矩阵为：

$$J := \begin{pmatrix} f_u & f_v \\ g_u & g_v \end{pmatrix}_{(u_*, v_*)}. \tag{18.34}$$

第一步，锚定“无空间扩散时均匀态渐近稳定”的代数充要条件。当空间浓度处处均匀（$\Delta u = \Delta v = 0$）时，微扰 $(\tilde{u}, \tilde{v})^\top$ 满足常微分系统 $\frac{d}{dt}\binom{\tilde{u}}{\tilde{v}} = J \binom{\tilde{u}}{\tilde{v}}$，$J$ 的两个特征值实部严格为负当且仅当迹为负且行列式为正：

$$\operatorname{tr}(J) = f_u + g_v < 0, \qquad \det(J) = f_u g_v - f_v g_u > 0. \tag{18.35}$$

第二步，引入空间扩散并按第 9 章 `§9.1` 的 **Laplace–Neumann 正交本征基**展开！记算子 $-\Delta$ 在齐次 Neumann 边界条件 $\nabla \phi \cdot \boldsymbol{\nu} = 0$ 下的完备规范正交本征函数列为 $\{\phi_m(x)\}_{m=0}^\infty$，对应本征值记作波数平方 $k_m^2$：

$$-\Delta \phi_m = k_m^2 \phi_m \quad \text{in } \Omega, \qquad \nabla \phi_m \cdot \boldsymbol{\nu} = 0 \quad \text{on } \partial\Omega, \qquad 0 = k_0^2 < k_1^2 \le k_2^2 \le \cdots \to +\infty, \tag{18.36}$$

其中零阶模 $k_0 = 0$ 对应空间常数函数 $\phi_0(x) = |\Omega|^{-1/2}$（若在无界空间 $\mathbb{R}^n$ 上做傅里叶变换 $\mathcal{F}$，只需将离散本征函数换作平面波 $e^{i\xi\cdot x}$，连续波数平方 $k^2 = |\xi|^2 \in [0, \infty)$，代数结构分毫不差）。

将线性化微扰按本征模分离变量展开：

$$\begin{pmatrix} u(x,t) - u_* \\ v(x,t) - v_* \end{pmatrix} = \sum_{m=0}^\infty \mathbf{c}_m e^{\sigma t} \phi_m(x).$$

得益于 $-\Delta$ 在每个本征子空间上化为标量乘法 $k^2$（记连续参数 $q := k^2 \ge 0$），无穷维偏微分方程稳定性分析瞬间解耦为一族以 $k^2$ 为参数的 $2 \times 2$ **色散矩阵（Dispersion Matrix）**特征值问题：

$$M(k^2) \mathbf{c} = \sigma \mathbf{c}, \qquad M(k^2) := J - k^2 \begin{pmatrix} D_u & 0 \\ 0 & D_v \end{pmatrix} = \begin{pmatrix} f_u - D_u k^2 & f_v \\ g_u & g_v - D_v k^2 \end{pmatrix}. \tag{18.37}$$

矩阵 $M(k^2)$ 的特征多项式为二次方程：

$$\sigma^2 - T(k^2)\sigma + h(k^2) = 0, \tag{18.38}$$

其中迹函数 $T(k^2)$ 与行列式函数 $h(k^2)$ 分别为关于 $k^2$ 的一次线性函数与二次抛物线函数：

$$\begin{aligned} T(k^2) &:= \operatorname{tr} M(k^2) = (f_u + g_v) - (D_u + D_v) k^2, \\ h(k^2) &:= \det M(k^2) = D_u D_v k^4 - (D_v f_u + D_u g_v) k^2 + \det(J). \end{aligned} \tag{18.39}$$

![图 18.4：图灵失稳的物理机制与色散关系带通滤波拱峰几何](./img/fig_18_4.png)

*图 18.4：图灵扩散驱动失稳的生化空间机制与色散带通滤波几何。（a）慢扩散自激活剂 $u$ 在原位放大，快扩散侧抑制剂 $v$ 迅速溢向侧翼压制邻近萌芽，自动锁定空间波长 $\ell_c = 2\pi/k_c$；（b）Schnakenberg 系统（$a=0.1, b=0.9$）主特征值实部 $\operatorname{Re}\sigma_+(k^2)$ 随扩散比 $d = D_v/D_u$ 的分岔演化：当 $d > d_c \approx 8.57$ 时，曲线在维持 $k=0$ 与 $k\to\infty$ 严格稳定的同时拱出正增长窗口 $(k_-^2, k_+^2)$，精准筛选放大落入其中的腔体拉普拉斯本征模。*

现在，只需盯紧 (18.39) 中的两条初等曲线 $T(k^2)$ 与 $h(k^2)$，图灵形态发生学的全部生化设计铁律便如水落石出般自行浮现！

**定理 18.5（图灵扩散驱动失稳充要判据与特征波数窗口定理）** 设双组分反应扩散系统 (18.33) 的均匀平衡态 $(u_*, v_*)$ 在无扩散时渐近稳定，即满足 (18.35)。记无量纲扩散比为 $d := \frac{D_v}{D_u} > 0$。则系统发生图灵失稳（即存在某个空间波数 $k > 0$ 使得 $\operatorname{Re}\sigma_+(k^2) > 0$）的**代数必要与充分条件**如下：
1. **无振荡驻波性**：对一切 $k^2 \ge 0$ 恒有 $T(k^2) < 0$，故双组分系统不可能发生非零波数的振荡型 Hopf 分岔（即失稳模态必由实特征根穿过零点触发，生长出静态空间斑图），且失稳等价于行列式变负 $h(k^2) < 0$；
2. **激活-抑制对立符号结构**：$f_u$ 与 $g_v$ 必须异号，且交叉项满足 $f_v g_u < 0$。不妨设 $f_u > 0$（称 $u$ 为**自激活子 Activator**），则必有：
   $$f_u > 0, \qquad g_v < -f_u < 0 \quad (\text{称 } v \text{ 为自耗散抑制剂/底物}), \qquad f_v g_u < 0; \tag{18.40}$$
3. **长程快抑制超临界扩散比**：抑制剂扩散速率必须严格快于激活剂，且超过由局部反应速率唯一决定的临界阈值 $d_c > 1$：
   $$d = \frac{D_v}{D_u} > d_c := \left( \frac{\sqrt{\det(J)} + \sqrt{-f_v g_u}}{f_u} \right)^2 > \frac{-g_v}{f_u} > 1; \tag{18.41}$$
4. **有限带通失稳波数窗**：当 $d > d_c$ 时，失稳精确局限在有界开区间 $k^2 \in (k_-^2, k_+^2)$ 内（而在大尺度 $k \to 0$ 与极小尺度 $k \to \infty$ 处均严格稳定 $\operatorname{Re}\sigma < 0$），窗口边界为：
   $$k_\pm^2 = \frac{(d f_u + g_v) \pm \sqrt{(d f_u + g_v)^2 - 4 d \det(J)}}{2 d D_u} > 0. \tag{18.42}$$
   在临界分岔点 $d = d_c$ 处，窗口缩为单一临界失稳波数 $k_c$，对应内禀图灵波长 $\ell_c$：
   $$k_c^2 = \sqrt{\frac{\det(J)}{D_u D_v}}\Bigg|_{d=d_c} = \frac{\sqrt{\det(J)}}{D_u \sqrt{d_c}}, \qquad \ell_c = \frac{2\pi}{k_c}. \tag{18.43}$$

**【证明几何策略 / 物理图像深度解译】**
在写下五行代数证明之前，请品味定理条件 (18.40)–(18.41) 背后令人拍案叫绝的物理机制——德国发育生物学家吉勒与迈因哈特（A. Gierer & H. Meinhardt, 1972）将其精辟概括为**“短程自激活 + 长程侧抑制（Short-Range Activation and Long-Range Lateral Inhibition）”**！
想象在一片平坦干燥的草原上（均匀态），某一点因热涨落偶然多冒出了一小撮“火苗” $u$（激活剂 $f_u > 0$，自催化正反馈让火越烧越旺）。为什么整片草原没有像烧杯里那样被抑制剂扑灭，也没有连成一片烧光？因为火苗燃烧的同时大量释放出“灭火水雾” $v$（在纯激活-抑制型 $f_v < 0,\ g_u > 0$ 中，$u$ 生成 $v$ 而 $v$ 扑灭 $u$；在底物耗竭型 $f_v > 0,\ g_u < 0$ 中，$u$ 剧烈消耗营养底物 $v$，贫瘠区的扩散补偿等效于侧抑制！）：
- 火苗 $u$ 步履蹒跚、扩散极慢（$D_u$ 小），所以正反馈火力高度浓缩在原地小山包内，没被扩散冲淡；
- 水雾 $v$ 身轻如燕、扩散飞快（$D_v \gg D_u$），刚一生成就迅速逃离火苗中心（让中心火苗得以幸存免遭自身水雾闷死！），却铺天盖地笼罩了火苗周围半径 $\sim \sqrt{D_v / |g_v|}$ 的侧翼环带，把紧挨着的邻居萌芽彻底掐灭；
- 直到跨过水雾的扩散屏蔽半径之外，下一朵火苗才能重新抬头！这一攻一防的空间错位，硬生生在均质连续介质中刻出了精准的波长标尺 $\ell_c$！

**证明**：
1. 由无扩散稳定性假设 (18.35) 知 $f_u + g_v < 0$，结合 $D_u, D_v > 0$，对一切 $q := k^2 \ge 0$ 恒有 $T(q) = (f_u + g_v) - (D_u + D_v)q \le f_u + g_v < 0$。二次方程 $\sigma^2 - T(q)\sigma + h(q) = 0$ 的两根之和为 $T(q) < 0$：若 $h(q) \ge 0$，则两根要么为共轭复根（实部为 $T(q)/2 < 0$），要么同号且和为负（故均为非正实数，且 $h(q)>0$ 时严格负）；反之若 $h(q) < 0$，两实根异号，必有一正根 $\sigma_+(q) = \frac{1}{2}\bigl(T(q) + \sqrt{T(q)^2 - 4h(q)}\bigr) > 0$！故 $\operatorname{Re}\sigma_+(q) > 0 \iff h(q) < 0$。
2. 考察关于 $q \ge 0$ 的二次多项式 $h(q) = D_u D_v q^2 - (D_v f_u + D_u g_v)q + \det(J)$。由于开口向上（$D_u D_v > 0$）且纵轴截距 $h(0) = \det(J) > 0$，要使 $h(q)$ 在正半轴 $q > 0$ 上存在严格负值区间，充要条件是**抛物线对称轴位于正半轴**且**顶点极小值严格小于零**：
   $$q_{\min} = \frac{D_v f_u + D_u g_v}{2 D_u D_v} > 0 \quad \text{且} \quad h(q_{\min}) = \det(J) - \frac{(D_v f_u + D_u g_v)^2}{4 D_u D_v} < 0. \tag{18.44}$$
   第一个不等式给出 $D_v f_u + D_u g_v > 0$。结合 $f_u + g_v < 0$ 知 $f_u, g_v$ 不可能同为非正，也不可能同为正，故必异号！约定 $f_u > 0$，则 $g_v < -f_u < 0$；再代入 $\det(J) = f_u g_v - f_v g_u > 0$，因 $f_u g_v < 0$，立推 $f_v g_u < f_u g_v < 0$，证得 (18.40)。同时两边同除以 $D_u f_u > 0$ 得 $d > -g_v / f_u > 1$。
3. 将 $d = D_v / D_u$ 代入 (18.44) 的第二个不等式并开方（注意 $d f_u + g_v > 0$）：
   $$d f_u + g_v > 2\sqrt{d \det(J)} \iff f_u (\sqrt{d})^2 - 2\sqrt{\det(J)}\,\sqrt{d} + g_v > 0.$$
   将此式看作关于 $\sqrt{d} > 0$ 的二次不等式，其判别式恰为 $4\det(J) - 4f_u g_v = -4 f_v g_u > 0$！由于 $g_v < 0$，二次三项式有一正一负两实根，故 $\sqrt{d} > 0$ 使上式成立当且仅当 $\sqrt{d}$ 大于正根：
   $$\sqrt{d} > \frac{2\sqrt{\det(J)} + \sqrt{-4f_v g_u}}{2 f_u} = \frac{\sqrt{\det(J)} + \sqrt{-f_v g_u}}{f_u} =: \sqrt{d_c}.$$
   注意到在 $\sqrt{d} = \sqrt{d_c}$ 处恰有 $d_c f_u + g_v = 2\sqrt{d_c \det(J)} > 0$，故自动保证 $d_c > -g_v/f_u > 1$，平方即得精确阈值公式 (18.41)！
4. 当 $d > d_c$ 时，二次方程 $h(q) = 0$ 恰有两个不等正实根 $0 < k_-^2 < k_+^2$（即 (18.42)），在开区间 $(k_-^2, k_+^2)$ 内 $h(k^2) < 0 \iff \sigma_+(k^2) > 0$；令 $d \downarrow d_c$，判别式归零，两根合并为 $k_c^2 = \frac{d_c f_u + g_v}{2 d_c D_u} = \frac{2\sqrt{d_c\det(J)}}{2 d_c D_u} = \frac{\sqrt{\det(J)}}{D_u\sqrt{d_c}}$，定理全部证毕！$\blacksquare$

**经典生化形态发生动力学双璧**：
定理 18.5 的交叉项条件 $f_v g_u < 0$ 自然划分为两大真实生物化学家族：
1. **纯激活-抑制型（Gierer–Meinhardt 1972，水螅头部再生与脊椎动物胚胎 Nodal–Lefty 信号对）**：$f_v < 0,\ g_u > 0$，无量纲方程为 $\partial_t u = D_u \Delta u + a - b u + \frac{u^2}{v},\ \partial_t v = D_v \Delta v + u^2 - v$；
2. **自催化底物耗竭型（Schnakenberg 1979 三分子模型与 Gray–Scott 1983 反应器模型）**：$f_v > 0,\ g_u < 0$。以结构最简洁的 **Schnakenberg 方程组**为例：
   $$\partial_t u = D_u \Delta u + \gamma\bigl(a - u + u^2 v\bigr), \qquad \partial_t v = D_v \Delta v + \gamma\bigl(b - u^2 v\bigr), \qquad a, b, \gamma > 0, \tag{18.45}$$
   其中缩放因子 $\gamma > 0$ 控制生物组织整体面积相对于反应扩散特征尺度的比例！其唯一均匀稳态为 $(u_*, v_*) = \bigl(a+b,\ \frac{b}{(a+b)^2}\bigr)$，Jacobi 矩阵元素可一行口算出：$f_u = \gamma\frac{b-a}{a+b},\ f_v = \gamma(a+b)^2 > 0,\ g_u = -\gamma\frac{2b}{a+b} < 0,\ g_v = -\gamma(a+b)^2 < 0$。代入定理 18.5，只要参数落在图灵锥 $0 < b - a < (a+b)^3$（例如标准基准参数 $a = 0.1,\ b = 0.9 \implies d_c \approx 8.57$）且取 $D_v / D_u > d_c$，光滑均匀初值加 $10^{-4}$ 微扰就会自发生长出璀璨的六角晶格斑点或迷宫条纹；而在远离热力学平衡的开放流动反应器 **Gray–Scott 模型**
   $$\partial_t u = D_u \Delta u - u v^2 + F(1 - u), \qquad \partial_t v = D_v \Delta v + u v^2 - (F + \kappa)v \tag{18.46}$$
   中，自催化产物 $v$ 不仅形成静态图灵点阵，还能上演酷似活细胞有丝分裂的**孤立斑点自复制分裂（Spot Mitosis）**与珊瑚虫分枝生长奇观！

### 18.3.3 动物皮毛的谱几何密码：为何大象无斑，而猎豹尾巴从斑点渐变为环纹？

定理 18.5 最激动人心的威力，在于将它与第 9 章 `§9.1–§9.3` 的 **Laplace 谱几何**结合起来考察有界生物体表区域 $\Omega$！

请注意一个核心桥梁：色散抛物线 $h(k^2) < 0$ 给出的图灵失稳窗口 $(k_-^2, k_+^2)$ 是由分子扩散率与生化反应速率决定的**连续区间**；但在有限大小的真实胚胎或动物皮肤区域 $\Omega_L = L \Omega_1$（设特征几何尺寸为 $L > 0$）上，零通量 Neumann 边值问题 (18.36) 只允许一列**离散共振波数平方**

$$k_m^2(\Omega_L) = \frac{\lambda_m(\Omega_1)}{L^2}, \qquad m = 1, 2, 3, \dots \tag{18.47}$$

存在！只有当离散拉普拉斯谱 $\{k_m^2(\Omega_L)\}_{m \ge 1}$ 中**至少有一个非零本征值恰好落进图灵带通窗口 $(k_-^2, k_+^2)$** 时，对应的克拉尼本征节线花纹 $\phi_m(x)$ 才能被指数放大并最终定影为动物毛皮色素图案！

牛津大学数学生物学泰斗詹姆斯·默里（James D. Murray, 1981）据此推演出享誉科学界的**动物体表斑图谱几何三定律**：
1. **极小动物全身纯色（红外几何截断）**：若胚胎形态发生期组织尺寸 $L$ 太小（如小鼠、鼩鼱），第一非零 Neumann 特征值 $k_1^2(\Omega_L) = \lambda_1(\Omega_1)/L^2 > k_+^2$ 直接跨过了整个图灵窗口右侧上限！没有任何空间本征模能落入失稳带，所有非均匀扰动全部衰减，动物成年后必然呈现均匀纯色。
2. **庞然大物难生鲜明花纹（Weyl 渐近谱拥挤效应）**：反之，若形态发生期胚胎面积极大（如非洲象、河马、犀牛，$L \gg \ell_c$），按第 9 章 `§9.3` 的 **Weyl 渐近律** $N(k^2) \sim \frac{\omega_n}{(2\pi)^n}|\Omega_L| k^n \propto (L k)^n$，挤在狭窄窗口 $(k_-^2, k_+^2)$ 内的正交本征模数量高达数百乃至数千个！高度简并的细碎高频模态彼此随机相位干涉叠加，宏观视觉上完全融成一片均匀灰褐色！唯有斑马、长颈鹿、豹、虎等处于中等胚胎尺寸区间的哺乳动物，窗口内恰有少数几个清晰分离的本征模胜出。
3. **猎豹、金钱豹与浣熊尾巴的“斑点变环纹”单向铁律**：仔细观察猎豹、花豹、雪豹或獛（Genet）——它们宽阔的躯干与尾巴根部布满二维交错**斑点（2D Spots）**，而顺着尾巴向末端逐渐变细，斑点无一例外自动过渡为一圈圈一维**横向环纹（1D Transverse Rings）**；在全世界所有哺乳动物中，**从来不存在“躯干是纯一维横环纹、而细尾巴尖反而长出二维双列斑点”的物种**！为什么？

让我们用三行严谨的谱几何计算给出这一进化发育铁律的数学证明！

**命题 18.1（窄通道横向谱挤压与“宽斑窄环”几何选择原理）** 考虑二维长条局部截面近似域 $\Omega_W = (0, L_x) \times (0, W)$（模拟纵向长度为 $L_x$、局部周长/宽度为 $W$ 的管状肢体或尾巴段，配齐次 Neumann 边界条件），设反应扩散系统具有固定图灵失稳波数窗口 $(k_-^2, k_+^2)$（$0 < k_- < k_+$）且 $L_x > \frac{\pi}{k_+ - k_-}$。则：
1. **窄端横向模截断（$W < \frac{\pi}{k_+}$）**：只要局部宽度收缩至 $W < W_{\text{crit}} := \frac{\pi}{k_+}$，一切沿横向 $y$ 发生变化的二维模态全部稳定衰减，落入图灵窗口的不稳定本征模**恒与横向坐标 $y$ 无关**，形式必为一维横条纹/环纹 $\phi_{m_x, 0}(x,y) = c \cos\left(\frac{m_x \pi x}{L_x}\right)$；
2. **宽端二维模激发（$W > \frac{\pi}{k_+}$）**：当局部宽度放宽至 $W > \frac{\pi}{k_+}$（尤其当 $\frac{m_y \pi}{W} \in (k_-, k_+),\ m_y \ge 1$）时，同时依赖 $(x,y)$ 的二维双向本征模 $\cos\left(\frac{m_x \pi x}{L_x}\right)\cos\left(\frac{m_y \pi y}{W}\right)$ 涌入失稳窗口，经非线性二次/三次共振耦合形成二维斑点阵列。

**证明**：
矩形域 $\Omega_W = (0, L_x) \times (0, W)$ 上齐次 Neumann 拉普拉斯算子 $-\Delta = -\partial_x^2 - \partial_y^2$ 的完备正交本征族显式由余弦乘积给出：

$$\phi_{m_x, m_y}(x, y) = \cos\left(\frac{m_x \pi x}{L_x}\right)\cos\left(\frac{m_y \pi y}{W}\right), \qquad k_{m_x, m_y}^2 = \left(\frac{m_x \pi}{L_x}\right)^2 + \left(\frac{m_y \pi}{W}\right)^2, \qquad m_x, m_y \in \mathbb{N}_0. \tag{18.48}$$

若某个模态在横向 $y$ 上有非平凡空间起伏，则必有整数指标 $m_y \ge 1$。此时无论纵向波数 $m_x \ge 0$ 取何值，其总波数平方都受到横向宽度的硬下界挤压：

$$k_{m_x, m_y}^2 \ge \left(\frac{m_y \pi}{W}\right)^2 \ge \left(\frac{\pi}{W}\right)^2.$$

当尾巴末端变细满足 $W < \frac{\pi}{k_+}$ 时，立刻有 $k_{m_x, m_y}^2 > k_+^2$（$\forall m_y \ge 1$）——所有横向起伏模态统统被挤出图灵窗口右侧高频稳定区！此时唯一能满足 $k_-^2 < k_{m_x, m_y}^2 < k_+^2$ 的模态**被迫取 $m_y = 0$**，而条件 $L_x > \frac{\pi}{k_+ - k_-}$ 保证区间 $\left(\frac{L_x k_-}{\pi}, \frac{L_x k_+}{\pi}\right)$ 长度大于 $1$，至少包含一个正整数 $m_x \ge 1$，从而唯一激发出纯纵向振荡的一维环纹 $\cos(m_x \pi x / L_x)$！反之，在宽阔躯干或尾根 $W \gg \frac{\pi}{k_+}$ 处，大量 $m_y \ge 1,\ m_x \ge 1$ 的二维格点落入圆环 $\{k_-^2 < \xi_x^2 + \xi_y^2 < k_+^2\}$ 内激发二维斑点。$\blacksquare$

![图 18.5：二维反应扩散形态发生数值实验：从斑点分裂到珊瑚迷宫斑图](./img/fig_18_5.png)

*图 18.5：二维反应扩散系统的非线性形态发生与傅里叶谱环验证。（a）Gray–Scott 模型中的孤立斑点有丝分裂与稳态六角豹斑阵列；（b）高进料率参数下的珊瑚迷宫条纹斑图；（c）Schnakenberg 图灵稳态斑图的二维傅里叶功率谱 $|\hat{u}(\xi)|^2$，全部非零空间能量高度浓缩于理论图灵不稳定圆环 $k_- < |\xi| < k_+$ 内部。*

### 18.3.4 形态发生计算实验：任意弯曲零通量边界与渐缩动物尾巴模拟

为了在计算机上复现方形域斑图与弯曲渐缩“猎豹尾巴”域 $\Omega_{\text{tail}} = \bigl\{(x, y) \in [0, L_x]\times[-Y, Y] : |y| \le R(x)\bigr\}$ 上的“宽斑窄环”过渡（对应本章核心交付物 `sec18_03_turing_morphogenesis_2d.py`），如果为弯曲边界专门剖分非结构三角有限元网格，代码往往冗长繁琐；而在计算偏微分方程与生物物理前沿，有一招极其优雅且严格保持**零通量自然边界条件 $\nabla u \cdot \boldsymbol{\nu} = 0$** 的几何算法——**光滑相场特征掩模法（Diffuse Domain / Smooth Mask Method，Li–Lowengrub–Rätz–Voigt 2009）**！

其原理与第 12 章 `§12.2` 变分弱形式一脉相承：将复杂区域 $\Omega_{\text{tail}}$ 嵌入规则矩形背景网格，构造在区域内部恒为 $1$、外部迅速平滑衰减至极小正数 $\eta = 10^{-6}$ 的光滑特征指示函数 $\chi(x, y) = \frac{1}{2}\bigl[1 - \tanh\bigl(\frac{|y| - R(x)}{\delta}\bigr)\bigr] + \eta$，将反应扩散方程改写为变电导率散度形式：

$$\chi \partial_t u = \nabla\cdot\bigl(D_u \chi \nabla u\bigr) + \chi f(u, v), \qquad \chi \partial_t v = \nabla\cdot\bigl(D_v \chi \nabla v\bigr) + \chi g(u, v). \tag{18.49}$$

当过渡层厚度 $\delta \to 0$ 时，由于外部电导率 $\chi \approx 0$ 彻底阻断了跨边界法向通量，按第 12 章 `§12.2` 界面通量连续性，$[\chi \nabla u \cdot \boldsymbol{\nu}]_{\partial\Omega_{\text{tail}}} = 0$ 在内侧自动逼近齐次 Neumann 绝热条件 $\nabla u \cdot \boldsymbol{\nu} = 0$！下面给出可在规则交错通量网格上直接求解渐缩尾巴域 Schnakenberg 图灵斑图的核心代码片段：

```python
import numpy as np

def solve_turing_tapering_tail(Nx=400, Ny=96, Lx=20.0, Ly=4.8, steps=50000, dt=5.0e-4):
    """在渐缩锥形'动物尾巴'绝热域上求解二维 Schnakenberg 图灵斑图（宽处二维斑点 -> 窄处一维环纹）"""
    dx = Lx / Nx  # 纵横等距网格 dx = dy = 0.05 (满足显式扩散稳定条件 dt <= dx^2/(4*Dv) = 6.25e-4)
    x = (np.arange(Nx) + 0.5) * dx
    y = (np.arange(Ny) + 0.5) * dx - 0.5 * Ly
    X, Y = np.meshgrid(x, y, indexing='ij')

    # 定义从左端宽尾根 R0=1.80 平滑渐缩至右端细尾尖 R1=0.22 的光滑相场掩模 chi(x,y)
    R_x = 1.80 - 1.58 * (X / Lx)**0.85
    chi = 0.5 * (1.0 - np.tanh((np.abs(Y) - R_x) / (1.2 * dx)))
    chi_safe = np.maximum(chi, 1e-5)

    # Schnakenberg 标准图灵参数: a=0.1, b=0.9 (u*=1.0, v*=0.9, dc=8.57), 取 Du=0.05, Dv=1.0 (d=20 > dc)
    a, b, gamma, Du, Dv = 0.1, 0.9, 2.0, 0.05, 1.0
    rng = np.random.default_rng(2026)
    u = (a + b) + 0.02 * (rng.random((Nx, Ny)) - 0.5) * (chi > 0.5)
    v = (b / (a + b)**2) + 0.02 * (rng.random((Nx, Ny)) - 0.5) * (chi > 0.5)

    def masked_div_grad(field):
        """守恒有限体积离散 div(chi * grad(field)) / chi，外围矩形壁同样严格零通量"""
        f_pad = np.pad(field, 1, mode='edge')
        c_pad = np.pad(chi_safe, 1, mode='edge')
        cx_p = 0.5 * (c_pad[1:-1, 1:-1] + c_pad[2:, 1:-1])
        cx_m = 0.5 * (c_pad[1:-1, 1:-1] + c_pad[:-2, 1:-1])
        cy_p = 0.5 * (c_pad[1:-1, 1:-1] + c_pad[1:-1, 2:])
        cy_m = 0.5 * (c_pad[1:-1, 1:-1] + c_pad[1:-1, :-2])
        flux_sum = (cx_p * (f_pad[2:, 1:-1] - field) - cx_m * (field - f_pad[:-2, 1:-1]) +
                    cy_p * (f_pad[1:-1, 2:] - field) - cy_m * (field - f_pad[1:-1, :-2]))
        return flux_sum / (dx**2 * chi_safe)

    for _ in range(steps):
        u2v = u * u * v
        du = Du * masked_div_grad(u) + gamma * (a - u + u2v)
        dv = Dv * masked_div_grad(v) + gamma * (b - u2v)
        u += dt * du
        v += dt * dv

    return X, Y, R_x, np.where(chi > 0.5, u, np.nan)
```

审视上述算法中的参数尺度：在 $\gamma = 2.0,\ D_u = 0.05,\ D_v = 1.0$ 下，比例因子 $\frac{\gamma}{2 d D_u} = 1.0$，由定理 18.5 公式 (18.42) 口算出精确图灵失稳波数带为 $k_-^2 = 15 - \sqrt{145} \approx 2.96,\ k_+^2 = 15 + \sqrt{145} \approx 27.04$（即 $k_- \approx 1.72,\ k_+ \approx 5.20$，最速增长波长 $\ell_* \approx 2.0$），命题 18.1 预言的二维横向模绝对截断全宽阈值为 $W_{\text{crit}} = \frac{\pi}{k_+} \approx 0.604$（半宽阈值 $R_{\text{crit}} \approx 0.302$）！在我们的渐缩尾巴几何中，左端尾根全宽 $2R(0) = 3.60 \gg W_{\text{crit}}$，充足的横向空间激发出多列交错二维梅花斑点；随着向右渐缩逼近并跨过临界截面分水岭（尾尖全宽 $2R(L_x) = 0.44 < W_{\text{crit}}$），横向模态被谱几何无情挤灭，右半段细尾尖分毫不差地自动排列成一串波长约为 $2.0$ 的规整黑白一维环纹！

![图 18.6：动物体表谱几何效应：渐缩锥形尾巴域上“宽处二维斑点、窄处一维环纹”的自动过渡](./img/fig_18_6.png)

*图 18.6：动物体表斑图的拉普拉斯谱几何选择机制（Murray 渐缩尾巴定律数值实验）。（a）在零通量绝热边界 $\nabla u\cdot\boldsymbol{\nu}=0$ 的渐缩尾巴域 $\Omega_{\text{tail}}$ 上，Schnakenberg 反应扩散系统无需任何位置梯度预设，仅凭几何宽度变化即自动从尾根二维斑点过渡为尾尖一维环纹；（b）截面横向本征值 $\bigl(\frac{m_y\pi}{2R(x)}\bigr)^2$ 随尾宽变窄被逐一向上挤出图灵失稳带 $[k_-^2, k_+^2]$，在细端仅容许横向常数模 $m_y=0$ 形成一维环纹。*

---

## 18.4 从弥散过渡层到几何尖锐界面：Allen–Cahn 奇异极限与曲率驱动运动

### 18.4.1 跨尺度的桥梁：为什么肥皂泡与合金晶界在宏观上只看表面积？

在 `§18.2` 的数值实验（图 18.3 上排）中，我们目睹了一个引人深思的几何现象：在二维对称双阱 Allen–Cahn 方程 $\partial_t u = \varepsilon^2 \Delta u + u - u^3$ 中，尽管平直的一维畴壁因为两侧势阱等深（$W(+1) = W(-1) = 0$）而完全静止（定理 18.3 中 $c(0) = 0$），但一旦负相畴被包围成一个**弯曲的闭合圆盘或星形孤岛**，它的边界却绝不肯静止，而是自发抹平凹凸折角、越缩越小，直至缩成一点彻底湮灭！

是什么神秘力量打破了正负两相原本完全平等的热力学对称性？答案不是体相自由能差，而是**相界面的几何曲率**！

在实际冶金晶界与流体两相流中，微观原子过渡层厚度 $\varepsilon$ 通常只有纳米量级（$10^{-9}\,\mathrm{m}$），而我们关心的晶粒或液滴尺寸却在微米至毫米量级。当我们将观察镜头拉远，令无量纲界面厚度参数 $\varepsilon \to 0^+$ 时，全空间遍布的平滑偏微分方程场 $u_\varepsilon(x,t) \in [-1, +1]$ 将压缩成在纯正相 $\{u = +1\}$ 与纯负相 $\{u = -1\}$ 之间瞬间跳变的**几何尖锐界面（Sharp Interface）** $\Gamma_t = \{x \in \Omega : u_\varepsilon(x,t) = 0\}$。

这一节我们将完成从第五卷“反应扩散场论”通往第六卷“几何偏微分方程与几何流”（第 22–23 章）的惊险一跃，从静态变分与动态演化两条路线彻底揭开 $\varepsilon \to 0^+$ 奇异极限的几何底牌：
1. **静态变分路线（Modica–Mortola $\Gamma$-收敛定理）**：重标度后的体自由能泛函如何将梯度能与势垒能精准打包为相界面的**表面张力常数 $\sigma_W$ 乘以几何超曲面面积 $\mathcal{H}^{n-1}(\Gamma)$**？
2. **动态演化路线（距离函数渐近匹配展开）**：在慢时间标度下，重标度 Allen–Cahn 方程如何驱动零水平集 $\Gamma_t$ 精确按照**平均曲率流（Mean Curvature Flow，$V_{\boldsymbol{\nu}} = -(n-1)H$）**向内收缩？

### 18.4.2 算术-几何平均的魔术：Modica–Mortola $\Gamma$-收敛与周长泛函

先做一次关键的量纲重标度分析！在一维双曲正切畴壁 $U_\varepsilon(x) = \tanh\bigl(\frac{x}{\sqrt{2}\varepsilon}\bigr)$ 附近，过渡层宽度正比于 $\varepsilon$，梯度大小 $|\nabla U_\varepsilon| \sim \varepsilon^{-1}$。如果在原始能量 $\mathcal{E}_\varepsilon(u) = \int_\Omega \bigl(\frac{\varepsilon^2}{2}|\nabla u|^2 + W(u)\bigr)\,dx$ 中直接令 $\varepsilon \to 0$，穿过厚度为 $\varepsilon$ 的过渡层积分会得到 $\varepsilon \cdot \bigl(\varepsilon^2 \cdot \varepsilon^{-2} + 1\bigr) \sim O(\varepsilon) \to 0$——界面能量随 $\varepsilon$ 一同归零，丢失了区分界面长短的能力！为了在 $\varepsilon \to 0^+$ 极限下提炼出 $O(1)$ 阶的非平凡宏观表面能，必须将原始自由能整体除以 $\varepsilon$，定义**重标度金兹堡-朗道能量泛函** $\mathcal{F}_\varepsilon : L^1(\Omega) \to [0, +\infty]$：

$$\mathcal{F}_\varepsilon(u) := \begin{cases} \displaystyle\int_\Omega \left( \frac{\varepsilon}{2}|\nabla u(x)|^2 + \frac{1}{\varepsilon}W\bigl(u(x)\bigr) \right) dx, & u \in H^1(\Omega), \\[10pt] +\infty, & u \in L^1(\Omega) \setminus H^1(\Omega), \end{cases} \tag{18.50}$$

其中 $W(u) = \frac{1}{4}(u^2 - 1)^2$（更一般地，只需 $W \in C^2(\mathbb{R})$ 非负且恰有 $W(\pm 1) = 0$）。

然而，如何严格定义一列泛函 $\mathcal{F}_\varepsilon$ 收敛到极限泛函 $\mathcal{F}_0$？千万不能天真地对每个固定函数 $u$ 求逐点极限 $\lim_{\varepsilon\to 0}\mathcal{F}_\varepsilon(u)$！因为若 $u \in H^1(\Omega)$ 连续跨过 $[-1,1]$，则 $\{W(u)>0\}$ 测度为正，第二项 $\frac{1}{\varepsilon}\int W(u)\,dx \to +\infty$；若 $u(x) \in \{-1, +1\}$ 分片常数发生跳跃，则 $u \notin H^1(\Omega)$，按定义 $\mathcal{F}_\varepsilon(u) = +\infty$！也就是说，逐点极限几乎对所有非平凡相分离状态都爆成 $+\infty$，完全忽略了真实物理系统会聪明地让过渡层随 $\varepsilon$ 一同变薄（$u_\varepsilon \to u$）以节省能量的事实！

意大利几何分析大师德·乔吉（Ennio De Giorgi, 1975）为此创立了现代变分学基石——**$\Gamma$-收敛（Gamma-Convergence）**，并用有界变差函数（BV）理论中的 **Caccioppoli 有限周长集**刻画粗糙相界面面积：

**定义 18.3（有限周长集与泛函族的 $\Gamma$-收敛）**
1. **Caccioppoli 变分周长**：对可测子集 $E \subset \Omega$，定义其在 $\Omega$ 内部的**广义周长（Perimeter）**为特征函数 $\mathbf{1}_E$ 的分布梯度总变差：
   $$\operatorname{Per}(E; \Omega) := \sup\left\{ \int_E \operatorname{div}\boldsymbol{\varphi}(x)\,dx : \boldsymbol{\varphi} \in C_c^1(\Omega; \mathbb{R}^n),\ \|\boldsymbol{\varphi}\|_{L^\infty(\Omega)} \le 1 \right\}. \tag{18.51}$$
   当相界面 $\Gamma = \partial E \cap \Omega$ 为分片 $C^1$ 光滑超曲面时，对 (18.51) 应用高斯散度定理 $\int_E \operatorname{div}\boldsymbol{\varphi}\,dx = \int_\Gamma \boldsymbol{\varphi}\cdot\boldsymbol{\nu}\,d\mathcal{H}^{n-1}$ 立知 $\operatorname{Per}(E; \Omega) = \mathcal{H}^{n-1}(\partial E \cap \Omega)$ 精确等于经典 $(n-1)$ 维超曲面面积；且作为连续线性泛函族的上确界，$E_k \to E$ 在 $L^1(\Omega)$ 收敛时自动满足**下半连续性** $\operatorname{Per}(E; \Omega) \le \liminf_{k\to\infty}\operatorname{Per}(E_k; \Omega)$！
2. **$L^1(\Omega)$ 拓扑下的 $\Gamma$-收敛**：称泛函列 $\{\mathcal{F}_\varepsilon\}_{\varepsilon>0}$ 在 $L^1(\Omega)$ 中 $\Gamma$-收敛于极限泛函 $\mathcal{F}_0 : L^1(\Omega) \to [0, +\infty]$（记作 $\mathcal{F}_\varepsilon \xrightarrow{\Gamma} \mathcal{F}_0$），若对每个 $u \in L^1(\Omega)$ 同时满足：
   - **下极限不等式（Lim-inf 下界）**：对任意满足 $\|u_\varepsilon - u\|_{L^1(\Omega)} \to 0$ 的函数列 $\{u_\varepsilon\}$，恒有 $\mathcal{F}_0(u) \le \liminf_{\varepsilon \to 0^+} \mathcal{F}_\varepsilon(u_\varepsilon)$；
   - **恢复序列存在性（Lim-sup 紧性上界）**：至少存在一列“最优过渡恢复序列” $\{\tilde{u}_\varepsilon\}$ 满足 $\|\tilde{u}_\varepsilon - u\|_{L^1(\Omega)} \to 0$ 且 $\limsup_{\varepsilon \to 0^+} \mathcal{F}_\varepsilon(\tilde{u}_\varepsilon) \le \mathcal{F}_0(u)$。

![图 18.7：Modica–Mortola $\Gamma$-收敛几何：弥散过渡层压缩与恢复序列的周长能量集中](./img/fig_18_7.png)

*图 18.7：Modica–Mortola $\Gamma$-收敛的变分几何图像。（a）随 $\varepsilon \to 0^+$，双曲正切最优恢复剖面逼近纯相阶跃函数，重标度自由能密度浓缩为总积分恒等于表面张力 $\sigma_W = \frac{2\sqrt{2}}{3}$ 的界面 Dirac 分布；（b）高维管状邻域沿等距面 $\Gamma_r$ 的余面积分层积分导出周长泛函 $\sigma_W\operatorname{Per}(E;\Omega)$，同时下极限不等式惩罚一切高频界面褶皱。*

1977 年，莫迪卡与莫托拉（L. Modica & S. Mortola）用一行惊为天人的算术-几何平均配方技巧证明了双阱相场理论的奠基定理：

**定理 18.6（Modica–Mortola $\Gamma$-收敛定理）** 设 $\Omega \subset \mathbb{R}^n$ 为有界 Lipschitz 域。当 $\varepsilon \to 0^+$ 时，重标度自由能泛函 $\mathcal{F}_\varepsilon$ 在 $L^1(\Omega)$ 拓扑下严格 $\Gamma$-收敛于**尖锐界面表面张力泛函** $\mathcal{F}_0$：

$$\mathcal{F}_0(u) := \begin{cases} \sigma_W \operatorname{Per}\bigl(\{x \in \Omega : u(x) = +1\};\, \Omega\bigr), & \text{若 } u(x) \in \{-1, +1\} \text{ a.e. } x \in \Omega, \\[6pt] +\infty, & \text{其他 } u \in L^1(\Omega), \end{cases} \tag{18.52}$$

其中宏观表面张力系数 $\sigma_W > 0$ 完全由双阱势垒在两相之间的几何面积决定：

$$\sigma_W := \int_{-1}^{+1} \sqrt{2 W(s)}\,ds = \int_{-1}^{+1} \frac{1 - s^2}{\sqrt{2}}\,ds = \frac{2\sqrt{2}}{3}. \tag{18.53}$$

此外，若能量一致有界 $\sup_{\varepsilon > 0}\mathcal{F}_\varepsilon(u_\varepsilon) \le C < +\infty$，则 $\{u_\varepsilon\}$ 在 $L^1(\Omega)$ 中相对列紧，其任意极限点必几乎处处取值于纯相 $\{-1, +1\}$ 且具有有限周长相界面！

**【证明几何策略 / Bogomol'nyi 配方消参直觉】**
面对泛函 $\mathcal{F}_\varepsilon(u)$ 中一乘一除两个针锋相对的奇异参数 $\frac{\varepsilon}{2}|\nabla u|^2$ 与 $\frac{1}{\varepsilon}W(u)$，直接令 $\varepsilon \to 0$ 无从下手。怎么办？用基本均值不等式 $a^2 + b^2 \ge 2ab$ 把 $\sqrt{\varepsilon}$ 与 $1/\sqrt{\varepsilon}$ **当场对消**！一旦写成完全平方差：

$$\frac{\varepsilon}{2}|\nabla u|^2 + \frac{1}{\varepsilon}W(u) = \frac{1}{2}\left(\sqrt{\varepsilon}\,|\nabla u| - \frac{\sqrt{2W(u)}}{\sqrt{\varepsilon}}\right)^2 + \sqrt{2W(u)}\,|\nabla u|, \tag{18.54}$$

奇迹发生了：
1. 右端第二项 $\sqrt{2W(u)}|\nabla u| = |\nabla(\Phi\circ u)|$（其中原函数 $\Phi(s) = \int_{-1}^s \sqrt{2W(\tau)}\,d\tau$）**彻底脱去了参数 $\varepsilon$**，变成复合函数 $\Phi(u)$ 的纯几何一阶全变差，一行直达下极限不等式！
2. 怎样才能把不等号取成等号（构造恢复序列）？只要让前面的完全平方项恒等于零：$\varepsilon \partial_z u = \sqrt{2W(u)}$！解这个一阶常微分方程出来的精确解，分毫不差正是 `§18.2` 的一维双曲正切畴壁 $q(z) = \tanh\bigl(\frac{z}{\sqrt{2}}\bigr)$！静态表面张力极小剖面与动态一维静止行波在此完美合体！

**证明**（下极限不等式与光滑界面恢复序列完整证明）：
**第一步：Lim-inf 下界与紧性**。任取序列 $u_\varepsilon \to u$ 于 $L^1(\Omega)$。若 $\liminf_{\varepsilon\to 0}\mathcal{F}_\varepsilon(u_\varepsilon) = +\infty$ 则不等式平凡成立；故不妨抽子列设 $\lim_{\varepsilon\to 0}\mathcal{F}_\varepsilon(u_\varepsilon) = M < +\infty$。
首先，由于截断映射 $u_\varepsilon \mapsto \hat{u}_\varepsilon := \max\bigl(-1, \min(1, u_\varepsilon)\bigr)$ 使 $|\nabla \hat{u}_\varepsilon| \le |\nabla u_\varepsilon|$ 且在 $|s|>1$ 外 $W(s) > 0 = W(\pm 1)$，有 $\mathcal{F}_\varepsilon(\hat{u}_\varepsilon) \le \mathcal{F}_\varepsilon(u_\varepsilon)$ 且 $\|\hat{u}_\varepsilon - u_\varepsilon\|_{L^1}$ 不增（或先由 $\int_\Omega W(u_\varepsilon)\,dx \le \varepsilon M \to 0$ 及抽几乎处处收敛子列知 $W(u(x)) = 0 \implies u(x) \in \{-1, +1\}$ a.e.，即 $u = 2\mathbf{1}_E - 1$，从而 $\hat{u}_\varepsilon \to u$ 于 $L^1(\Omega)$）。故不失一般性可设 $|u_\varepsilon(x)| \le 1$。
引入单调有界辅助函数 $\Phi(s) := \int_{-1}^s \sqrt{2W(\tau)}\,d\tau$（$s \in [-1, 1]$），满足 $\Phi(-1) = 0,\ \Phi(+1) = \sigma_W$，且链式法则给出 $|\nabla(\Phi\circ u_\varepsilon)| = \sqrt{2W(u_\varepsilon)}|\nabla u_\varepsilon|$。由配方恒等式 (18.54) 舍弃非负平方项，对任意光滑检验向量场 $\boldsymbol{\varphi} \in C_c^1(\Omega; \mathbb{R}^n)$（$\|\boldsymbol{\varphi}\|_{L^\infty} \le 1$）分部积分得：

$$\mathcal{F}_\varepsilon(u_\varepsilon) \ge \int_\Omega |\nabla(\Phi\circ u_\varepsilon)|\,dx \ge -\int_\Omega \Phi(u_\varepsilon)\operatorname{div}\boldsymbol{\varphi}\,dx.$$

因 $|\Phi(s_1) - \Phi(s_2)| \le \max_{[-1,1]}\sqrt{2W}\,|s_1 - s_2|$，$\|u_\varepsilon - u\|_{L^1} \to 0$ 蕴含 $\Phi(u_\varepsilon) \to \Phi(2\mathbf{1}_E - 1) = \sigma_W \mathbf{1}_E$ 于 $L^1(\Omega)$！令 $\varepsilon \to 0^+$ 得：

$$\liminf_{\varepsilon \to 0^+} \mathcal{F}_\varepsilon(u_\varepsilon) \ge -\int_\Omega \sigma_W \mathbf{1}_E \operatorname{div}\boldsymbol{\varphi}\,dx = -\sigma_W \int_E \operatorname{div}\boldsymbol{\varphi}\,dx$$

（注意 $\operatorname{div}(-\boldsymbol{\varphi})$ 遍历全体单位检验场），对全体 $\|\boldsymbol{\varphi}\|_{L^\infty}\le 1$ 取上确界即按定义 (18.51) 证得 $\liminf_{\varepsilon\to 0^+}\mathcal{F}_\varepsilon(u_\varepsilon) \ge \sigma_W \operatorname{Per}(E; \Omega) = \mathcal{F}_0(u)$！（且由 $|\Phi'(s)|$ 在除 $\pm 1$ 邻域外有正下界结合 Kolmogorov–Riesz / BV 紧嵌入定理立得能量有界序列的 $L^1$ 预紧性）。

**第二步：Lim-sup 恢复序列构造**。对有限周长集 $E \subset \Omega$，由 De Giorgi 光滑集密度逼近定理（用光滑超曲面按周长收敛逼近一般有限周长集，再用对角线法），只需对边界 $\Gamma = \partial E \cap \Omega$ 为光滑超曲面（横截于 $\partial\Omega$）的情形显式构造恢复序列！
记 $d(x)$ 为到 $\Gamma$ 的符号距离函数（在 $E$ 内取正值 $d > 0$，在 $\Omega\setminus E$ 内取负值 $d < 0$），它在全空间 Lipschitz 连续且几乎处处满足程函恒等式 $|\nabla d(x)| = 1$！用最优一维过渡剖面 $q(z) := \tanh\bigl(\frac{z}{\sqrt{2}}\bigr)$（满足一阶等式 $q'(z) = \sqrt{2W(q(z))} = \frac{1}{\sqrt{2}}\operatorname{sech}^2\bigl(\frac{z}{\sqrt{2}}\bigr)$）定义恢复序列：

$$\tilde{u}_\varepsilon(x) := q\left(\frac{d(x)}{\varepsilon}\right) = \tanh\left(\frac{d(x)}{\sqrt{2}\,\varepsilon}\right) \in H^1(\Omega). \tag{18.55}$$

当 $\varepsilon \to 0^+$ 时，对每个 $x \notin \Gamma$（零测集），$\tilde{u}_\varepsilon(x) \to \operatorname{sgn}(d(x)) = 2\mathbf{1}_E(x) - 1$，由控制收敛定理 $\|\tilde{u}_\varepsilon - u\|_{L^1(\Omega)} \to 0$。计算其能量：由于 $\nabla \tilde{u}_\varepsilon = \frac{1}{\varepsilon}q'\bigl(\frac{d(x)}{\varepsilon}\bigr)\nabla d(x)$ 且 $|\nabla d| = 1$，(18.54) 中的完全平方项**恒等于零**！再利用第 9 章 `§9.4` 的**余面积公式（Coarea Formula）**沿等距平行超曲面 $\Gamma_r := \{x \in \Omega : d(x) = r\}$ 分层积分并作换元 $r = \varepsilon z$：

$$\begin{aligned} \mathcal{F}_\varepsilon(\tilde{u}_\varepsilon) &= \int_\Omega \left(\frac{1}{2\varepsilon}\left|q'\left(\frac{d(x)}{\varepsilon}\right)\right|^2 + \frac{1}{\varepsilon}W\left(q\left(\frac{d(x)}{\varepsilon}\right)\right)\right)|\nabla d(x)|\,dx \\ &= \int_{-\infty}^{+\infty} \frac{1}{\varepsilon}\left|q'\left(\frac{r}{\varepsilon}\right)\right|^2 \mathcal{H}^{n-1}(\Gamma_r)\,dr = \int_{-\infty}^{+\infty} |q'(z)|^2 \mathcal{H}^{n-1}(\Gamma_{\varepsilon z})\,dz. \end{aligned}$$

因 $\Gamma$ 光滑且有界，当 $|r| \le \delta$ 时平行超曲面面积 $\mathcal{H}^{n-1}(\Gamma_{\varepsilon z}) \to \mathcal{H}^{n-1}(\Gamma)$，而 $|q'(z)|^2 \lesssim e^{-2\sqrt{2}|z|}$ 呈指数速降可积，由控制收敛定理立得：

$$\lim_{\varepsilon \to 0^+} \mathcal{F}_\varepsilon(\tilde{u}_\varepsilon) = \left(\int_{-\infty}^{+\infty} |q'(z)|^2\,dz\right)\mathcal{H}^{n-1}(\Gamma) = \left(\int_{-1}^{+1}\sqrt{2W(s)}\,ds\right)\operatorname{Per}(E; \Omega) = \sigma_W \operatorname{Per}(E; \Omega).$$

上下极限完美夹逼汇合，$\Gamma$-收敛证毕！$\blacksquare$

### 18.4.3 距离函数的拉普拉斯与渐近匹配：见证平均曲率流诞生！

既然静态下重标度能量 $\mathcal{F}_\varepsilon(u)$ 收敛于表面张力乘界面面积 $\sigma_W \mathcal{H}^{n-1}(\Gamma)$，那么动态下沿着该能量的 $L^2$ 梯度流演化会发生什么？
为使曲率驱动的界面迁移发生在 $O(1)$ 的宏观时间尺度上，将 `§18.2` 的 Allen–Cahn 方程 (18.15) 作扩散慢时间重标度 $t_{\text{new}} = \varepsilon^2 t_{\text{old}}$（以下仍简记为 $t$），得到**奇异摄动 Allen–Cahn 方程**：

$$\partial_t u_\varepsilon = \Delta u_\varepsilon - \frac{1}{\varepsilon^2} W'(u_\varepsilon) = \Delta u_\varepsilon + \frac{1}{\varepsilon^2}\bigl(u_\varepsilon - u_\varepsilon^3\bigr), \qquad (x, t) \in \Omega \times (0, T). \tag{18.56}$$

先备好一把锋利的微分几何手术刀——**符号距离函数的拉普拉斯恒等式**！

**引理 18.1（符号距离函数的梯度、时间导数与平均曲率恒等式）** 设 $\{\Gamma_t\}_{t \in [0,T)}$ 为 $\Omega \subset \mathbb{R}^n$ 内一族光滑演化的闭超曲面，$\Gamma_t = \partial\Omega_t^+$ 将区域分为内部正相 $\Omega_t^+$ 与外部负相 $\Omega_t^-$。记 $\boldsymbol{\nu}(x,t)$ 为 $\Omega_t^+$ 在 $\Gamma_t$ 上的**单位外法向**，并定义管状邻域 $\mathcal{N}_\delta(\Gamma_t) := \{x : \operatorname{dist}(x, \Gamma_t) < \delta\}$（$\delta > 0$ 小于最大主曲率半径）上的光滑符号距离函数：

$$d(x, t) := \begin{cases} +\operatorname{dist}(x, \Gamma_t), & x \in \Omega_t^+, \\ -\operatorname{dist}(x, \Gamma_t), & x \in \Omega_t^-. \end{cases} \tag{18.57}$$

则在管状邻域 $\mathcal{N}_\delta(\Gamma_t)$ 内恒有 $|\nabla d(x,t)| = 1$；且在超曲面 $\Gamma_t = \{d(\cdot, t) = 0\}$ 上严格成立三组几何字典：
1. **内/外法向关系**：$\nabla d = -\boldsymbol{\nu}$；
2. **外法向运动速度**：设 $\Gamma_t$ 上任意随动点 $X(t) \in \Gamma_t$ 的外法向速度为 $V_{\boldsymbol{\nu}} := \dot{X}(t) \cdot \boldsymbol{\nu}$，则 $\partial_t d = V_{\boldsymbol{\nu}}$；
3. **拉普拉斯等于负总平均曲率**：记 $\Gamma_t$ 关于外法向 $\boldsymbol{\nu}$ 的主曲率为 $\kappa_1, \dots, \kappa_{n-1}$（采用几何流标准正凸约定：外凸球面 $B_R$ 的主曲率 $\kappa_i = \frac{1}{R} > 0$，归一化平均曲率 $H := \frac{1}{n-1}\sum_{i=1}^{n-1}\kappa_i$），则在 $\Gamma_t$ 上有：
   $$\Delta d(x, t) = -(n - 1) H(x, t) = -\sum_{i=1}^{n-1} \kappa_i(x, t). \tag{18.58}$$

**证明**：
1. 在 $\Gamma_t$ 上沿外法向 $\boldsymbol{\nu}$ 跨入外部负相 $\Omega_t^-$ 时，$d(x + s\boldsymbol{\nu}, t) = -s$，关于 $s$ 在 $s=0$ 求导得 $\nabla d \cdot \boldsymbol{\nu} = -1$；结合 $|\nabla d| = 1$ 立得 $\nabla d = -\boldsymbol{\nu}$。
2. 对恒等式 $d(X(t), t) \equiv 0$ 关于 $t$ 求全导数：$0 = \partial_t d + \nabla d \cdot \dot{X}(t) = \partial_t d - \boldsymbol{\nu} \cdot \dot{X}(t) = \partial_t d - V_{\boldsymbol{\nu}}$，故 $\partial_t d = V_{\boldsymbol{\nu}}$！
3. 对 $|\nabla d|^2 = 1$ 求梯度得 $D^2 d \cdot \nabla d = \mathbf{0}$，故纯法向二阶导数为零：$\partial_{\boldsymbol{\nu}\boldsymbol{\nu}}^2 d = \boldsymbol{\nu}^\top (D^2 d) \boldsymbol{\nu} = 0$！在点 $p \in \Gamma_t$ 处取 $\Gamma_t$ 切空间主方向标准正交基 $\{e_1, \dots, e_{n-1}\}$ 补上 $\boldsymbol{\nu}$ 组成 $\mathbb{R}^n$ 正交标架。将 $\nabla d$ 延拓为邻域单位向量场 $-\tilde{\boldsymbol{\nu}}$，按外蕴微分几何 Weingarten 映射定义 $\partial_{e_i}\boldsymbol{\nu} = \kappa_i e_i$（例如半径 $R$ 的球面 $\Omega^+ = B_R(0)$，外法向 $\boldsymbol{\nu} = \frac{x}{|x|}$，切向导数 $\partial_{e_i}\boldsymbol{\nu} = \frac{1}{R}e_i$，同时 $d(x) = R - |x|$ 算得 $\Delta d = -\Delta(|x|) = -\frac{n-1}{R}$），立即算得迹：
   $$\Delta d = \operatorname{tr}(D^2 d) = \partial_{\boldsymbol{\nu}\boldsymbol{\nu}}^2 d + \sum_{i=1}^{n-1} e_i \cdot \partial_{e_i}(\nabla d) = 0 - \sum_{i=1}^{n-1} e_i \cdot (\kappa_i e_i) = -\sum_{i=1}^{n-1}\kappa_i = -(n-1)H.\quad\blacksquare$$

![图 18.8：管状邻域符号距离坐标与渐近匹配导出平均曲率流（MCF）](./img/fig_18_8.png)

*图 18.8：奇异摄动 Allen–Cahn 方程向平均曲率流（MCF）的渐近收敛。（a）管状邻域符号距离几何标架与曲率拉平机制（$\Delta d = -(n-1)H$ 驱动外凸处内缩、内凹处外推）；（b）二维五瓣海星相畴在 $\varepsilon = 0.025$ 下的零水平集演化与精确曲线缩短流高度重合，内嵌图验证封闭相畴面积严格按恒定速率 $\dot{A} = -2\pi$ 线性衰减至 $T_* = A_0/(2\pi)$ 消亡。*

现在，将引理 18.1 代入方程 (18.56) 执行经典的**内外渐近匹配展开（Matched Asymptotic Expansion，Rubinstein–Sternberg–Keller 1989）**，在第 12 章 `§12.4` Fredholm 可解性条件的点化下，平均曲率流方程将跃然纸上！

**定理 18.7（奇异摄动 Allen–Cahn 界面平均曲率运动定律）** 在光滑界面存在时段 $[0, T)$ 内，考虑奇异摄动 Allen–Cahn 方程 (18.56) 在零水平集 $\Gamma_t = \{u_\varepsilon(\cdot, t) = 0\}$ 管状邻域内的内层拉伸渐近展开（其中快法向变量 $z := \frac{d(x,t)}{\varepsilon} \in \mathbb{R}$）：

$$u_\varepsilon(x, t) = U_0\left(\frac{d(x,t)}{\varepsilon}, x, t\right) + \varepsilon U_1\left(\frac{d(x,t)}{\varepsilon}, x, t\right) + \varepsilon^2 U_2\left(\frac{d(x,t)}{\varepsilon}, x, t\right) + O(\varepsilon^3), \tag{18.59}$$

配远场匹配条件 $\lim_{z \to \pm\infty} U_0(z, x, t) = \pm 1$、中心钉扎条件 $U_k(0, x, t) = 0$（$k \ge 0$）及修正项关于 $z \to \pm\infty$ 的次指数有界性。则：
1. **主阶微观过渡剖面（$O(\varepsilon^{-2})$）**：$U_0(z, x, t) \equiv q(z) = \tanh\left(\frac{z}{\sqrt{2}}\right)$，在法向具有宽度 $\sim \sqrt{2}\varepsilon$ 的普适双曲正切结构；
2. **次阶宏观界面动力学（$O(\varepsilon^{-1})$）**：当 $\varepsilon \to 0^+$ 时，极限尖锐界面 $\Gamma_t$ 的外法向速度严格等于其负总平均曲率（即**平均曲率流 Mean Curvature Flow**）：
   $$V_{\boldsymbol{\nu}} = -(n - 1) H \iff \bigl(\partial_t F\bigr)^\perp = -(n - 1) H \boldsymbol{\nu}! \tag{18.60}$$

**【证明几何策略 / Goldstone 平移零模与 Fredholm 正交性】**
为什么 $O(\varepsilon^{-2})$ 阶刚性反应项只固定了截面形状 $q(z)$，却对界面怎么移动一言不发，偏偏到 $O(\varepsilon^{-1})$ 阶一下子就把界面速度 $V_{\boldsymbol{\nu}}$ 锁死了？
奥秘在于**空间平移对称性的自发破缺（Goldstone 零模）**！一维畴壁方程 $q''(z) - W'(q(z)) = 0$ 对平移 $z \mapsto z + z_0$ 不变；两边对 $z$ 求导立即得知：$q'(z) = \frac{1}{\sqrt{2}}\operatorname{sech}^2(z/\sqrt{2}) > 0$ 精确躺在线性化自伴算子 $\mathcal{L}_z := \partial_z^2 - W''(q(z))$ 的**零核空间 $\ker \mathcal{L}_z$** 里！在 $O(\varepsilon^{-1})$ 阶，修正项 $U_1$ 满足非齐次线性方程 $-\mathcal{L}_z U_1 = (\Delta d - \partial_t d) q'(z)$：右端强迫力如果带有哪怕一丝一毫沿着零模 $q'(z)$ 方向的分量（共振驱动畴壁整体平移！），$U_1$ 在 $z \to \pm\infty$ 处就会发散破坏渐近展开！由 Fredholm 择一性，强迫力必须与零模 $q'(z)$ 在 $L^2(\mathbb{R})$ 中严格正交，而括号外的 $(\Delta d - \partial_t d)$ 与快变量 $z$ 无关，积分 $\int_{\mathbb{R}} (q'(z))^2\,dz = \sigma_W > 0$ 直接消去，当场逼出几何运动律 $\partial_t d = \Delta d$！

**证明**：
将双尺度试探函数 $u_\varepsilon(x,t) = U_0(z,x,t) + \varepsilon U_1(z,x,t) + \varepsilon^2 U_2(z,x,t) + \cdots$（其中 $z = d(x,t)/\varepsilon$）按多元链式法则逐项求导（算子 $\nabla_x, \Delta_x$ 表示保持第一自变量 $z$ 固定仅对慢变量 $x$ 求导）：

$$\begin{aligned} \partial_t u_\varepsilon &= \frac{1}{\varepsilon}(\partial_t d)\partial_z U_0 + \Bigl(\partial_t U_0 + (\partial_t d)\partial_z U_1\Bigr) + O(\varepsilon), \\ \nabla u_\varepsilon &= \frac{1}{\varepsilon}(\nabla d)\partial_z U_0 + \Bigl(\nabla_x U_0 + (\nabla d)\partial_z U_1\Bigr) + \varepsilon\Bigl(\nabla_x U_1 + (\nabla d)\partial_z U_2\Bigr) + O(\varepsilon^2), \\ \Delta u_\varepsilon &= \frac{1}{\varepsilon^2}|\nabla d|^2 \partial_z^2 U_0 + \frac{1}{\varepsilon}\Bigl((\Delta d)\partial_z U_0 + 2\nabla d \cdot \nabla_x \partial_z U_0 + |\nabla d|^2 \partial_z^2 U_1\Bigr) + O(1), \end{aligned} \tag{18.61}$$

同时将非线性势导数在 $U_0$ 处作 Taylor 展开：

$$\frac{1}{\varepsilon^2}W'(u_\varepsilon) = \frac{1}{\varepsilon^2}W'(U_0) + \frac{1}{\varepsilon}W''(U_0) U_1 + O(1). \tag{18.62}$$

将 (18.61)–(18.62) 代入奇异摄动方程 (18.56) $\partial_t u_\varepsilon - \Delta u_\varepsilon + \frac{1}{\varepsilon^2}W'(u_\varepsilon) = 0$，并在管状邻域内利用程函性质 $|\nabla d|^2 \equiv 1$ 按 $\varepsilon$ 幂次逐阶令系数为零：

**1. 收集 $O(\varepsilon^{-2})$ 阶主项**：
$$-\partial_z^2 U_0 + W'(U_0) = 0, \qquad U_0(0, x, t) = 0, \qquad \lim_{z \to \pm\infty} U_0(z, x, t) = \pm 1.$$
由定理 18.3（对称情形 $a=0$，注意此处随 $z \to +\infty$ 趋于 $+1$，符号与 $-\tanh$ 相反），该两点边值问题拥有唯一解，且完全不依赖慢变量 $(x, t)$：
$$U_0(z, x, t) = q(z) := \tanh\left(\frac{z}{\sqrt{2}}\right)!$$
特别地，混合慢导数项恒为零：$\nabla_x \partial_z U_0 \equiv \mathbf{0},\ \partial_t U_0 \equiv 0$！

**2. 收集 $O(\varepsilon^{-1})$ 阶次主项**：
利用 $U_0(z,x,t) = q(z)$，方程大幅化简为关于内层变量 $z \in \mathbb{R}$ 的线性非齐次 Sturm–Liouville 方程：

$$-\mathcal{L}_z U_1 := -\Bigl(\partial_z^2 - W''\bigl(q(z)\bigr)\Bigr) U_1 = \bigl(\Delta d(x,t) - \partial_t d(x,t)\bigr) q'(z). \tag{18.63}$$

考察定义在 $L^2(\mathbb{R})$（定义域 $H^2(\mathbb{R})$）上的自伴算子 $\mathcal{L}_z = \partial_z^2 - (3q(z)^2 - 1) = \partial_z^2 - 2 + 3\operatorname{sech}^2(z/\sqrt{2})$：
- 对一阶非线性方程 $q''(z) - W'(q(z)) = 0$ 关于 $z$ 求导，立得 $\mathcal{L}_z(q') = q''' - W''(q)q' = 0$；
- 因为 $q'(z) = \frac{1}{\sqrt{2}}\operatorname{sech}^2\bigl(\frac{z}{\sqrt{2}}\bigr) > 0$ 在整个 $\mathbb{R}$ 上严格为正、无任何节点，且指数速降属于 $H^2(\mathbb{R})$，由第 9 章 `§9.2` Sturm–Liouville / Courant 基态不变号刚性，特征值 $0$ 是单重孤立主特征值，$\ker \mathcal{L}_z = \operatorname{span}\{q'\}$，且其余谱具有严格负上界 $\sup(\sigma(\mathcal{L}_z)\setminus\{0\}) \le -c_0 < 0$！

因此，要使 (18.63) 存在在 $z \to \pm\infty$ 有界（进而指数衰减匹配外层纯相 $\pm 1$）的解 $U_1$，第 12 章 `§12.4` Fredholm 择一性要求右端源项在 $L^2(\mathbb{R})$ 中与核函数 $q'(z)$ 严格正交：

$$0 = \int_{-\infty}^{+\infty} \bigl(\Delta d(x,t) - \partial_t d(x,t)\bigr) \bigl(q'(z)\bigr)^2\,dz = \bigl(\Delta d(x,t) - \partial_t d(x,t)\bigr) \int_{-\infty}^{+\infty} \bigl(q'(z)\bigr)^2\,dz.$$

由于表面张力积分 $\int_{\mathbb{R}} (q'(z))^2\,dz = \sigma_W = \frac{2\sqrt{2}}{3} > 0$，限制在零水平集界面 $\Gamma_t = \{z = 0\}$ 上必然成立：

$$\partial_t d(x,t) = \Delta d(x,t) \qquad \text{on } \Gamma_t! \tag{18.64}$$

不仅如此，此时 (18.63) 右端在 $\Gamma_t$ 上归零（在管状邻域内 $\Delta d - \partial_t d = O(\varepsilon z)$），配合钉扎条件 $U_1(0,x,t)=0$ 可唯一反解出奇函数修正项 $U_1$！最后，将引理 18.1 的两条几何恒等式 $\partial_t d = V_{\boldsymbol{\nu}}$ 与 $\Delta d = -(n-1)H$ 代入 (18.64)，瞬间证得主结论 $V_{\boldsymbol{\nu}} = -(n-1)H$！$\blacksquare$

> **【现代几何分析全景眺望：穿越拓扑奇点与守恒流 Mullins–Sekerka 极限】**
> 1. **从形式展开到全局严格收敛（穿越断颈奇点！）**：定理 18.7 的形式渐近展开先后由 De Mottoni–Schatzman（1995）与陈新富（Xinfu Chen, 1992）利用精细上下解夹逼在平均曲率流首次产生奇点前给出严格数学证明（界面误差 $O(\varepsilon^2 |\ln\varepsilon|^2)$）。更震撼的是，当三维哑铃形相界面在中途发生细颈夹断分裂（拓扑改变奇点，见第 23 章 `§23.2`）时，经典曲面参数化崩溃，而光滑定义的反应扩散方程 (18.56) 却能毫无阻碍地自动穿过奇点！Evans–Spruck（1992）与 Ilmanen（1993）分别用第 15/23 章的**水平集粘性解**与几何测度论 **Brakke 整流平均曲率流**严格证明：即使越过无数次拓扑捏断与液滴湮灭，Allen–Cahn 弥散界面依然全局收敛于广义平均曲率流！
> 2. **如果换成质量守恒的 Cahn–Hilliard 方程呢？** 对四阶 Cahn–Hilliard 方程做相应慢时间重标度 $\partial_t u_\varepsilon = \frac{1}{\varepsilon}\Delta\bigl(\varepsilon\Delta u_\varepsilon - \frac{1}{\varepsilon}W'(u_\varepsilon)\bigr)$（Pego 1989; Alikakos–Bates–Chen 1994），在 $\varepsilon \to 0^+$ 时，极限不再是局部平均曲率流（因为平均曲率流不守恒正相体积！），而是化归为第 21 章 `§21.2` 的非局部**Mullins–Sekerka（带表面张力双侧 Hele–Shaw）自由边界问题**：体相内部化学势调和 $\Delta \mu = 0$，相界面上化学势钉在曲率正比值 $\mu|_{\Gamma_t} = \frac{\sigma_W}{2}(n-1)H$（Gibbs–Thomson 定律！），界面法向速度由两侧化学势法向导数跳变驱动 $2 V_{\boldsymbol{\nu}} = [\nabla \mu \cdot \boldsymbol{\nu}]_{\Gamma_t}$——小水滴表面曲率大、化学势高，水汽源源不断通过调和场扩散到大水滴表面凝结，完美接通了 `§18.2` 的 Ostwald $t^{1/3}$ 粗化物理图景！

---

## 本章小结：物理—几何—分析对照表

本章揭示了局部非线性动力学与线性拉普拉斯扩散碰撞所涌现的四大自组织原型，它们在相空间拓扑、无穷维梯度流度量、拉普拉斯谱几何与奇异极限变分上构成了一幅严丝合缝的几何画卷：

| 核心方程模型 | 代表物理/生物原型 | 无穷维/相空间几何结构 | 核心数学定理与定量标尺 | 下游章节脉络衔接 |
| :--- | :--- | :--- | :--- | :--- |
| **Fisher–KPP 方程**<br>$\partial_t u = D\partial_x^2 u + ru(1-u)$ | 优势基因迁徙、草原野火蔓延、传染病空间前锋 | 行波倒置势山顶 $(1,0)$ 滑向谷底 $(0,0)$ 的**鞍-结异宿连接**（余维 $0 \implies$ 连续波速谱 $[c_*, \infty)$） | 过阻尼非负性锁死最小波速 $c_* = 2\sqrt{Dr}$；紧支种子渐近锁定 $c_*$ 并伴随 Bramson 对数延迟 $-\frac{3}{2\lambda_*}\ln t$（定理 18.1–18.2） | 非线性非局部扩散与分支随机过程（第 27, 29 章） |
| **Allen–Cahn 方程**<br>$\partial_t u = \varepsilon^2\Delta u - W'(u)$ | 铁磁体磁畴翻转、有序-无序合金相变（质量不守恒） | 双阱自由能 $\mathcal{E}_\varepsilon$ 在平坦 **$L^2(\Omega)$ 度量**下的梯度流；两山顶间的**鞍-鞍异宿连接**（余维 $1 \implies$ 唯一波速） | 畴壁解析剖面 $-\tanh\bigl(\frac{\xi}{\sqrt{2}\varepsilon}\bigr)$，波速 $c(a) = -\sqrt{2}\varepsilon a$（等深阱 $c=0$，偏置阱低能吞并高能，定理 18.3） | $\varepsilon \to 0$ 奇异极限精确导出第 23 章平均曲率流（MCF） |
| **FitzHugh–Nagumo 方程组**<br>快双稳电压 $u$ + 慢恢复 $w$ | 神经轴突动作电位孤立脉冲、心肌纤颤螺旋电波 | 慢变量打破梯度流单向性，构造快慢双尺度**同宿激发回路**与二维断端拓扑缺陷涡核 | 亚阈值衰减 vs 超阈值前沿/后沿等速锁定孤立脉冲；二维波前曲率制动诱发自维持旋转螺旋波（`§18.2.3`） | 可积孤立波对比（第 16 章）与心脏电生理计算建模 |
| **Cahn–Hilliard 方程**<br>$\partial_t u = \Delta(-\varepsilon^2\Delta u + W'(u))$ | 二元合金淬火相分离、聚合物共混纳米海绵（质量守恒） | 同一自由能 $\mathcal{E}_\varepsilon$ 在零均值输运对偶度量 **$\dot{H}^{-1}(\Omega)$** 下的四阶梯度流 | 严格守恒 $\int_\Omega u\,dx$；凹区 $|m_0| < 1/\sqrt{3}$ 负扩散旋节线分解选出波长 $\ell_{\text{CH}} = \frac{2\sqrt{2}\pi\varepsilon}{\sqrt{1-3m_0^2}}$ 及 $t^{1/3}$ 粗化（定理 18.4） | 第 21 章 Mullins–Sekerka 自由边界与第 27 章 $W_2$ 梯度流 |
| **双组分图灵反应扩散**<br>$\partial_t u = D_u\Delta u + f,\ \partial_t v = D_v\Delta v + g$ | 斑马条纹、猎豹斑点与尾端环纹、胚胎形态发生素 | 色散矩阵 $M(k^2)$ 特征值在有限波数带拱破零轴的**空间带通滤波器** × 腔体 Laplace 谱几何 | 唯当短程慢自激活 + 长程快侧抑制 $D_v/D_u > d_c > 1$ 时在 $(k_-^2, k_+^2)$ 失稳；窄通道谱挤压解释“宽斑窄环”（定理 18.5，命题 18.1） | 第 9 章谱几何深化与分岔理论、神经算子斑图反演（第 31 章） |
| **奇异极限 $\varepsilon \to 0^+$**<br>Modica–Mortola 与渐近匹配 | 微观相场过渡层坍缩为宏观毛细表面张力自由边界 | Bogomol'nyi 配方消参导出 **$L^1$ 拓扑 $\Gamma$-收敛**；管状邻域距离函数与平移零模 Fredholm 正交 | $\mathcal{F}_\varepsilon \xrightarrow{\Gamma} \sigma_W \operatorname{Per}(E;\Omega)$（$\sigma_W = \frac{2\sqrt{2}}{3}$）；慢时间界面满足 $V_{\boldsymbol{\nu}} = -(n-1)H$（定理 18.6–18.7） | 无缝开启第 21 章自由边界、第 22 章极小曲面与第 23 章平均曲率流 |

---

## 精选分层习题

### 第一档：物理建模与解析求解

**习题 18.1（Fisher–KPP 方程在神奇波速 $c = \frac{5}{\sqrt{6}}\sqrt{Dr}$ 下的精确闭式行波解）**
一般波速 $c \ge 2\sqrt{Dr}$ 下，Fisher–KPP 行波常微分方程 $D U'' + c U' + r U(1 - U) = 0$ 不可用初等函数积分；但 Ablowitz 与 Zeppetella（1979）利用 Painlevé 奇点分析发现了一个例外奇迹！
1. 作无量纲缩放 $\tau = \sqrt{\frac{r}{D}}\,\xi$，将方程化为 $U''(\tau) + \hat{c} U'(\tau) + U(1 - U) = 0$（其中 $\hat{c} = c/\sqrt{Dr} \ge 2$）。试探幂次双曲正切组合解：
   $$U(\tau) = \frac{1}{\bigl(1 + A e^{\mu \tau}\bigr)^2} = \frac{1}{4}\left[1 - \tanh\left(\frac{\mu(\tau - \tau_0)}{2}\right)\right]^2, \qquad \mu > 0,\ A > 0.$$
2. 代入常微分方程合并同类项，证明该闭式解精确成立当且仅当指数衰减率 $\mu = \frac{1}{\sqrt{6}}$ 且无量纲波速取特殊超临界值 $\hat{c} = \frac{5}{\sqrt{6}} \approx 2.04124 > 2$（即物理波速 $c = \frac{5}{\sqrt{6}}\sqrt{Dr}$）！并结合 `§18.1.3` 解释：要想在数值模拟初值问题中观测到这列精确解析波，初始条件 $u_0(x)$ 在 $x \to +\infty$ 处必须预设怎样的空间指数尾巴？

> **【思路提示】** 令 $E(\tau) := A e^{\mu\tau}$，则 $U = (1+E)^{-2}$，利用 $E' = \mu E$ 算出 $U' = -2\mu E(1+E)^{-3}$ 与 $U'' = 2\mu^2 E(2E - 1)(1+E)^{-4}$。通分乘以 $(1+E)^4$ 后整理成关于 $E$ 的二次多项式 $\bigl[(4\mu^2 - 2\mu\hat{c} + 1)E^2 + (-2\mu^2 - 2\mu\hat{c} + 2)E\bigr] = 0$（注意 $U - U^2 = \frac{E^2 + 2E}{(1+E)^4}$！）。令 $E^2$ 与 $E^1$ 的系数同时为零，立即解出 $6\mu^2 = 1 \implies \mu = 1/\sqrt{6}$，回代即得 $\hat{c} = 5/\sqrt{6}$。由 (18.9) 实色散关系，该波速要求初值在远场按 $u_0(x) \sim C e^{-2\mu\sqrt{r/D}\,x} = C \exp\bigl(-\sqrt{\frac{2r}{3D}}\,x\bigr)$（比临界率 $\lambda_* = \sqrt{r/D}$ 更慢！）衰减。

**习题 18.2（从拉动波前到推动波前的相变：合作型阿利效应与 KPP 条件失效反例）**
在生态入侵与自催化燃烧中，若个体间存在双分子协同增殖，无量纲反应扩散方程可建模为（Hadeler–Rothe 1975）：

$$\partial_t u = \partial_x^2 u + u(1 - u)(1 + \beta u), \qquad \beta > -1.$$

1. 验证：当 $-1 < \beta \le 1$ 时，反应项满足 KPP 次线性条件 $f(u) \le f'(0)u = u$（$\forall u \in [0,1]$），故最小入侵波速恒为 $c_*(\beta) = 2$；当 $\beta > 1$ 时，KPP 条件在 $u=0$ 附近被打破！
2. 对任意 $\beta > 0$，利用相平面一阶多项式截线试探 $U'(\xi) = -\alpha U(\xi)\bigl(1 - U(\xi)\bigr)$（$\alpha > 0$），求出一条连接 $U(-\infty)=1$ 到 $U(+\infty)=0$ 的精确异宿轨道及其对应波速 $c_{\text{push}}(\beta) = \sqrt{\frac{\beta}{2}} + \sqrt{\frac{2}{\beta}}$。
3. 比较 $c_{\text{push}}(\beta)$ 与线性拉动波速 $c_{\text{pull}} = 2$（提示：注意在分界点 $\beta = 2$ 处这列精确轨道在原点处的指数衰减率如何与鞍结特征值交换主导权！），证明系统最小容许入侵波速发生二阶连续相变：
   $$c_{\min}(\beta) = \begin{cases} 2, & -1 < \beta \le 2 \quad (\text{线性边缘拉动波前 Pulled Front}), \\[4pt] \sqrt{\dfrac{\beta}{2}} + \sqrt{\dfrac{2}{\beta}}, & \beta > 2 \quad (\text{非线性主体推动波前 Pushed Front}). \end{cases}$$

> **【思路提示】** 若 $U' = -\alpha U(1-U)$，对 $\xi$ 再求一次导数得 $U'' = -\alpha(1 - 2U)U' = \alpha^2 U(1-U)(1 - 2U)$。代入 $U'' + c U' + U(1-U)(1+\beta U) = 0$ 并约去 $U(1-U) > 0$，得到关于 $U$ 的一次恒等式 $(\alpha^2 - c\alpha + 1) + (\beta - 2\alpha^2)U = 0$，解得 $\alpha = \sqrt{\beta/2}$ 与 $c_{\text{push}}(\beta) = \alpha + \frac{1}{\alpha} = \sqrt{\frac{\beta}{2}} + \sqrt{\frac{2}{\beta}}$。注意当 $0 < \beta < 2$ 时虽然 $\alpha + 1/\alpha > 2$，但此时该特殊轨道在 $U \to 0^+$ 处的衰减率 $\alpha = \sqrt{\beta/2} < 1 = \lambda_*$ 属于快波慢尾分支，真正最小波速仍由 $c=2$ 给出；而一旦 $\beta > 2$，该轨道衰减率 $\alpha = \sqrt{\beta/2} > 1$ 成为原点处的**快特征向量强稳定流形**，在相平面上横亘成一道不可逾越的分隔墙，任何 $c < c_{\text{push}}(\beta)$ 的鞍点不稳定流形都会从其下方冲破 $U=0$ 负半轴！

**习题 18.3（水螅再生 Gierer–Meinhardt 激活-抑制模型的图灵分岔图景）**
考察无量纲 Gierer–Meinhardt 形态发生素方程组（在绝热有界域 $\Omega$ 上）：

$$\partial_t u = \Delta u + \gamma\left(a - b u + \frac{u^2}{v}\right), \qquad \partial_t v = d\,\Delta v + \gamma\bigl(u^2 - v\bigr), \qquad a, b, \gamma, d > 0.$$

1. 求唯一正常数平衡点 $(u_*, v_*)$，并导出该平衡点在无扩散时渐近稳定的参数充要条件（用 $a, b$ 表示）。
2. 利用定理 18.5 公式 (18.41) 与 (18.43)，显式求出在极限低基础生成率 $a \to 0^+$ 时，发生图灵失稳所需的临界扩散比 $\lim_{a\to 0^+} d_c(a, b)$ 以及对应的临界空间波长 $\ell_c$。为什么即使抑制剂只比激活剂快不到 $6$ 倍（当 $b=1$ 时 $d_c \to 3 + 2\sqrt{2} \approx 5.828$），水螅也能稳定长出单一触手冠？

> **【思路提示】** 由 $v_* = u_*^2$ 代入第一式得 $-b u_* + 1 + a/u_* = 0 \implies u_* = \frac{a+1}{b},\ v_* = \left(\frac{a+1}{b}\right)^2$。计算 $J/\gamma$ 各元素：$f_u = b\frac{1-a}{1+a}$（欲使 $u$ 为自激活子需 $0 < a < 1$），$f_v = -\frac{b^2}{(a+1)^2} < 0$，$g_u = \frac{2(a+1)}{b} > 0$，$g_v = -1 < 0$。行列式 $\det(J/\gamma) = b > 0$ 恒正，故无扩散渐近稳定且满足自激活的充要条件为 $0 < a < 1$ 且 $\operatorname{tr}(J/\gamma) = b\frac{1-a}{1+a} - 1 < 0 \iff 0 < b < \frac{1+a}{1-a}$。固定 $b \in (0,1)$（或取边界极限 $b \to 1^-$）令 $a \to 0^+$，由 $-f_v g_u/\gamma^2 = \frac{2b}{a+1} \to 2b$ 代入 (18.41) 立得 $\lim_{a\to 0^+} d_c(a,b) = \left(\frac{\sqrt{b} + \sqrt{2b}}{b}\right)^2 = \frac{3 + 2\sqrt{2}}{b}$，临界波长 $\ell_c = 2\pi\left(\frac{d_c}{\gamma^2 b}\right)^{1/4}$ 与水螅体长同量级，恰允许单一极值峰胜出。

---

### 第二档：几何结构与先验估计证明

**习题 18.4（二阶与四阶抛物方程的分水岭：为什么 Cahn–Hilliard 失去极值原理却拥有全局 $H^2$ 能量界？）**
1. 对二阶 Allen–Cahn 方程 (18.15)（设初值满足 $\|u_0\|_{L^\infty(\Omega)} \le 1$），利用截断测试函数 $(u - 1)_+ = \max(u - 1, 0)$ 乘方程在 $\Omega$ 上分部积分（Stampacchia 截断技巧），用五行严格证明解在一切时刻保持点态纯相界：$\|u(t)\|_{L^\infty(\Omega)} \le 1$（$\forall t \ge 0$）。
2. 构造一个简单的一维初值反例说明：对于四阶 Cahn–Hilliard 方程 $\partial_t u = -\varepsilon^2 \partial_x^4 u + \partial_x^2(u^3 - u)$（周期边界 $\mathbb{T}$），即便初值严格满足 $-1 < u_0(x) < 1$，在 $t = 0^+$ 瞬间最大值完全可能**冲破 $+1$ 上界**（即四阶双调和算子彻底丧失比较极值原理）！
3. 尽管没有 $L^\infty$ 极值原理，证明在空间维数 $n \le 3$ 的有界光滑绝热域 $\Omega$ 上，Cahn–Hilliard 方程的自由能单调耗散律 $\mathcal{E}_\varepsilon(u(t)) \le \mathcal{E}_\varepsilon(u_0)$ 直接给出一致先验界 $\|u(t)\|_{H^1(\Omega)} + \|u(t)\|_{L^4(\Omega)} \le C$，并进一步对化学势 $\mu$ 估计导出 $\int_0^T \|u(t)\|_{H^3(\Omega)}^2\,dt < +\infty$。

> **【思路提示】** 第 1 问：$\frac{1}{2}\frac{d}{dt}\int_\Omega (u-1)_+^2\,dx = -\varepsilon^2\int_{\{u>1\}}|\nabla u|^2\,dx - \int_{\{u>1\}} u(u+1)(u-1)(u-1)_+\,dx \le 0$，因在 $\{u>1\}$ 上两项皆非正！第 2 问：取光滑周期偶函数 $u_0(x)$ 使在 $x=0$ 处取极大值 $u_0(0) = 1 - \delta$（$\delta > 0$ 极小），局部平坦 $u_0''(0) = 0$，但四阶导数严格为负 $u_0^{(4)}(0) = -M < 0$（如 $u_0(x) = (1-\delta) - \alpha x^4$ 局部磨光截断），则在 $t=0$ 时刻 $\partial_t u(0,0) = -\varepsilon^2(-M) + 0 = +\varepsilon^2 M > 0$，只要 $\delta$ 足够小解立即越过 $1$！第 3 问：由 $W(u) = \frac{1}{4}(u^2-1)^2 \ge \frac{1}{8}u^4 - \frac{1}{4}$ 立得 $L^4$ 界，结合 $\frac{\varepsilon^2}{2}\|\nabla u\|_{L^2}^2 \le \mathcal{E}_\varepsilon(u_0)$ 得一致 $H^1$ 界；再由耗散项 $\int_0^T \|\nabla \mu\|_{L^2}^2\,dt \le \mathcal{E}_\varepsilon(u_0)$、Poincaré–Wirtinger 不等式与 $n \le 3$ 下 $H^1 \hookrightarrow L^6$ 控制 $\nabla(u^3) = 3u^2\nabla u \in L^2$（或 $L^{3/2}$ 自举），由椭圆正则性从 $-\varepsilon^2 \Delta u = \mu - (u^3 - u)$ 提炼高阶空间导数界。

**习题 18.5（径向对称液滴湮灭时间的直接验证与夹逼回避估计）**
在全空间 $\mathbb{R}^n$（$n \ge 2$）中考虑奇异摄动 Allen–Cahn 方程 $\partial_t u_\varepsilon = \Delta u_\varepsilon + \frac{1}{\varepsilon^2}(u_\varepsilon - u_\varepsilon^3)$，初值为以原点为中心、半径为 $R_0 > 0$ 的正相圆球弥散液滴 $u_\varepsilon(x, 0) = \tanh\left(\frac{R_0 - |x|}{\sqrt{2}\,\varepsilon}\right)$。
1. 在极坐标 $r = |x|$ 下写出径向算子 $\Delta u_\varepsilon = \partial_r^2 u_\varepsilon + \frac{n-1}{r}\partial_r u_\varepsilon$，代入内层拉伸渐近展开 $u_\varepsilon(r, t) \approx \tanh\left(\frac{R(t) - r}{\sqrt{2}\,\varepsilon}\right) + \varepsilon U_1$，直接推导出球半径演化常微分方程 $\dot{R}(t) = -\frac{n-1}{R(t)}$，求出液滴缩为一点的精确消亡时刻 $T_* = \frac{R_0^2}{2(n-1)}$。
2. 若初值正相区域 $\Omega_0^+$ 是任意有界非凸星形或花生形区域，包含内切球 $B_{R_{\text{in}}}(0) \subset \Omega_0^+ \subset B_{R_{\text{out}}}(0)$，如何利用二阶抛物比较原理估计该不规则相畴在 $\varepsilon \ll 1$ 时的存活寿命区间？（提前体会第 23 章 `§23.2` 平均曲率流几何回避原理的偏微分方程本源！）

> **【思路提示】** 第 1 问：令 $z = \frac{R(t) - r}{\varepsilon}$，则 $\partial_t u_\varepsilon \approx \frac{\dot{R}(t)}{\varepsilon}q'(z)$，$\partial_r u_\varepsilon \approx -\frac{1}{\varepsilon}q'(z)$，$\partial_r^2 u_\varepsilon \approx \frac{1}{\varepsilon^2}q''(z)$。在 $r = R(t) + \varepsilon z$ 处展开 $\frac{n-1}{r} = \frac{n-1}{R(t)} + O(\varepsilon)$，代入径向方程后 $O(\varepsilon^{-2})$ 阶自动相消，$O(\varepsilon^{-1})$ 阶给出 $-\mathcal{L}_z U_1 = -\bigl(\dot{R}(t) + \frac{n-1}{R(t)}\bigr)q'(z)$，Fredholm 正交性立得 $\dot{R} = -\frac{n-1}{R} \implies R(t)^2 = R_0^2 - 2(n-1)t$。第 2 问：在二阶抛物方程中，若初值满足 $u_\varepsilon^{\text{in}}(x,0) \le u_\varepsilon(x,0) \le u_\varepsilon^{\text{out}}(x,0)$，则全时段保持点态夹逼，故零水平集被内外两个同心收缩球面死死夹住，消亡时刻满足 $\frac{R_{\text{in}}^2}{2(n-1)} + O(\varepsilon) \le T_{\text{extinct}} \le \frac{R_{\text{out}}^2}{2(n-1)} + O(\varepsilon)$！

**习题 18.6（非对称多阱势的表面张力黎曼距离几何与泡沫三晶界 $120^\circ$ Young-Plateau 角）**
1. 在 Modica–Mortola 定理 18.6 中，若将标准四次双阱换成一般偶对称双阱 $W_{\text{sin}}(u) = \frac{1}{2}(1 + \cos(\pi u))$（$u \in [-1, 1]$，对应物理学著名的过阻尼 Sine-Gordon 相场），求其 $\Gamma$-极限表面张力常数 $\sigma_{W_{\text{sin}}}$ 及最优一维过渡剖面 $q_{\text{sin}}(z)$。
2. **进阶思考（多晶泡沫三联点几何）**：若系统拥有三个对称等深的势阱（向量值相场 $\mathbf{u} : \Omega \to \mathbb{R}^2$，势函数 $W(\mathbf{u}) \ge 0$ 仅在正三角形三顶点 $\mathbf{p}_1, \mathbf{p}_2, \mathbf{p}_3 \in \mathbb{R}^2$ 处取零，且具有 $S_3$ 置换旋转对称性），此时任意两相 $\mathbf{p}_i, \mathbf{p}_j$ 之间的宏观表面张力 $\sigma_{ij}$ 由靶空间 $\mathbb{R}^2$ 上连接 $\mathbf{p}_i$ 到 $\mathbf{p}_j$ 的**黎曼加权测地距离** $\inf_\gamma \int_0^1 \sqrt{2 W(\gamma(s))}\,|\gamma'(s)|\,ds$ 给出（Baldo 1990）。当二维平面上三块相区 $\Omega_1, \Omega_2, \Omega_3$ 交汇于一个内部三联点（Triple Junction）且三者两两表面张力相等 $\sigma_{12} = \sigma_{23} = \sigma_{31} = \sigma > 0$ 时，对极限总界面长度泛函 $\sigma(|\Gamma_{12}| + |\Gamma_{23}| + |\Gamma_{31}|)$ 移动三联点位置 $\mathbf{x}_*$ 求一阶变分，证明三条相界曲线在交点处的单位切向量必满足力学平衡 $\mathbf{t}_{12} + \mathbf{t}_{23} + \mathbf{t}_{31} = \mathbf{0}$，从而两两夹角必精确等于 **$120^\circ$（肥皂泡 Plateau 定律）**！

> **【思路提示】** 第 1 问：$2W_{\text{sin}}(s) = 1 + \cos(\pi s) = 2\cos^2(\frac{\pi s}{2})$，在 $[-1, 1]$ 上非负开方得 $\sigma_{W_{\text{sin}}} = \int_{-1}^1 \sqrt{2}\cos\bigl(\frac{\pi s}{2}\bigr)\,ds = \frac{4\sqrt{2}}{\pi}$；由 $q'(z) = \sqrt{2}\cos\bigl(\frac{\pi}{2}q(z)\bigr)$ 分离变量积分得 Gudermann 函数反演剖面 $q_{\text{sin}}(z) = \frac{4}{\pi}\arctan\bigl(e^{\pi z/\sqrt{2}}\bigr) - 1$。第 2 问：固定外围端点，将三联点微扰移动 $\mathbf{x}_* \mapsto \mathbf{x}_* + \eta \mathbf{e}$（$|\eta|\ll 1$），每条从 $\mathbf{x}_*$ 发出的光滑界面弧长一阶变化率为 $-\mathbf{t}_{ij}\cdot\mathbf{e}$（其中 $\mathbf{t}_{ij}$ 为从 $\mathbf{x}_*$ 沿 $\Gamma_{ij}$ 向外指的单位切向量），变分驻点条件对一切方向 $\mathbf{e} \in \mathbb{R}^2$ 成立当且仅当三个单位向量之和为零，构成等边三角形向量闭环，故相邻夹角恒为 $2\pi/3 = 120^\circ$！

---

### 第三档：数值算法思想与计算探索

**习题 18.7（Eyre 凸凹分裂无条件能量稳定性严格证明与 $L(t) \sim t^{1/3}$ 粗化标度律测量）**
在 `§18.2.5` 的保结构数值算法中，我们将自由能泛函拆成两个凸泛函之差 $\mathcal{E}_\varepsilon(u) = \mathcal{E}_c(u) - \mathcal{E}_e(u)$，并采用**半隐式凸凹分裂格式**求解梯度流（以 $\dot{H}^{-1}$ 度量 Cahn–Hilliard 为例，步长 $\Delta t > 0$ 任意大！）：

$$\frac{u^{n+1} - u^n}{\Delta t} = \Delta \mu^{n+1}, \qquad \mu^{n+1} := \frac{\delta \mathcal{E}_c}{\delta u}(u^{n+1}) - \frac{\delta \mathcal{E}_e}{\delta u}(u^n).$$

1. **理论证明**：仅利用可微凸泛函的两条基本几何不等式——对凸部用 $\mathcal{E}_c(u^n) \ge \mathcal{E}_c(u^{n+1}) + \bigl\langle \frac{\delta\mathcal{E}_c}{\delta u}(u^{n+1}), u^n - u^{n+1} \bigr\rangle_{L^2}$，对凹部 $-\mathcal{E}_e$ 用 $\mathcal{E}_e(u^{n+1}) \ge \mathcal{E}_e(u^n) + \bigl\langle \frac{\delta\mathcal{E}_e}{\delta u}(u^n), u^{n+1} - u^n \bigr\rangle_{L^2}$——无需对时间步长 $\Delta t > 0$ 作任何小量限制，三行内严格证出离散能量耗散不等式：
   $$\mathcal{E}_\varepsilon(u^{n+1}) + \Delta t\,\|\nabla \mu^{n+1}\|_{L^2(\Omega)}^2 \le \mathcal{E}_\varepsilon(u^n)!$$
   并验证在 `§18.2.5` 代码选取 $W_c(u) = \frac{S}{2}u^2$ 时，要使剩余部分 $W_e(u) := \frac{S}{2}u^2 - \frac{1}{4}(u^2-1)^2$ 在纯相区间 $[-1, 1]$ 上处处保持凸性（$W_e''(u) \ge 0$），最小稳定化阈值恰好为 $S_{\min} = 2$。
2. **计算探索**：基于 `§18.2.5` 给出的傅里叶谱求解器在 $512 \times 512$ 网格上长时演化零均值 Cahn–Hilliard 方程（$t \in [1, 500]$），利用径向傅里叶一阶矩 $k_1(t) := \frac{\sum_\xi |\xi|\,|\hat{u}(\xi,t)|^2}{\sum_\xi |\hat{u}(\xi,t)|^2}$ 定义特征相畴尺度 $L(t) := 2\pi / k_1(t)$，在双对数坐标 $(\ln t, \ln L(t))$ 上线性回归测量粗化指数，检验其是否逼近 Lifshitz–Slyozov–Wagner 理论幂律斜率 $1/3$！

> **【思路提示】** 第 1 问将两条凸性不等式移项相加，立即得到 $\mathcal{E}_\varepsilon(u^{n+1}) - \mathcal{E}_\varepsilon(u^n) = \bigl(\mathcal{E}_c(u^{n+1}) - \mathcal{E}_c(u^n)\bigr) - \bigl(\mathcal{E}_e(u^{n+1}) - \mathcal{E}_e(u^n)\bigr) \le \bigl\langle \frac{\delta\mathcal{E}_c}{\delta u}(u^{n+1}) - \frac{\delta\mathcal{E}_e}{\delta u}(u^n),\ u^{n+1} - u^n \bigr\rangle_{L^2} = \int_\Omega \mu^{n+1} \Delta t\,\Delta\mu^{n+1}\,dx = -\Delta t\int_\Omega |\nabla\mu^{n+1}|^2\,dx \le 0$！同时 $W_e''(u) = S - W''(u) = S - (3u^2 - 1) = S + 1 - 3u^2$，在 $|u| \le 1$ 上最小值为 $S - 2$，故一致保证 $W_e''(u) \ge 0$ 的最小阈值精确为代码中选用的 $S_{\min} = 2$。

**习题 18.8（心脏室颤螺旋波诱导与异形鼓面图灵克拉尼模态共振实验）**
1. **二维可兴奋螺旋波实验**：在方形绝热域 $[0, 100]^2$ 上离散二维 FitzHugh–Nagumo 方程组 (18.23)（参数 $D_u = 1.0,\ a = 0.1,\ \delta = 0.01,\ \gamma = 0.5$）。先在左边界激发一列向右平推的一维平面动作电位脉冲；当脉冲行进至正方形中央 $x = 50$ 时，人为将下半平面 $y < 50$ 的浓度场瞬间重置回静息态 $(u, w) = (0, 0)$（模拟心肌局部缺血阻滞造成波前折断！）。追踪折断端自由尖端 $(x_{\text{tip}}(t), y_{\text{tip}}(t))$（定义为两条等值线 $\{u = 0.5\}$ 与 $\{w = 0.05\}$ 的交点！）的轨迹，观察单臂阿基米德螺旋波的自发卷曲形成与尖端圆周进动（Meandering）。
2. **谱几何与图灵斑图跨章联动（联动第 9 章 `§9.5`）**：回顾第 9 章 Gordon–Webb–Wolpert 构造的两面“听起来完全等谱但几何不全等”的多边形异形鼓 $\Omega_1, \Omega_2$。由于两者的齐次 Neumann（或刚性边界）拉普拉斯本征值序列完全一致，在它们上面运行同一套临界点附近的图灵反应扩散系统 ($d = d_c + 0.05$，使得全谱中恰有一个单重本征值 $k_{m_*}^2$ 落入极窄失稳窗口 $(k_-^2, k_+^2)$)：两面异形域上最终长出的稳态化学斑图，其线性起振速率是否严格相同？进入非线性三次饱和稳态后，两幅斑图的最大振幅 $\|u - u_*\|_{L^\infty}$ 是否必然相同？（提示：思考本征函数节线拓扑与四阶范数 $\|\phi_{m_*}\|_{L^4(\Omega_i)}^4$ 在不全等等谱域上是否相等！）

> **【思路提示】** 第 1 问中，波前在折断端 $y=50$ 处曲率极大，按 `§18.4` 曲率修正关系 $V_{\boldsymbol{\nu}} \approx c_0 - D_u \kappa$，断端推进速度显著慢于上方平直波段，导致波前绕断端持续内卷形成拓扑电荷为 $\pm 1$ 的相位奇点！第 2 问是一道绝佳的现代几何分析思考题：在线性失稳初期，因两域特征值序列 $\{k_m^2\}$ 严格相等，指数增长率 $\sigma_+(k_{m_*}^2)$ 分毫不差完全一致！然而当振幅长大进入非线性弱耦合振幅方程（Stuart–Landau 方程 $\frac{dA}{dt} = \sigma_+ A - \beta_i A^3$）时，三次饱和系数 $\beta_i \propto \int_{\Omega_i} \phi_{m_*}(x)^4\,dx$ 依赖于本征函数的 **$L^4$ 范数**——等谱移植变换（Sunada / Buser 拼贴法）只保证 $L^2$ 范数相等，却**不保持 $L^4$ 范数相等**！因此非线性反应扩散系统竟然能够凭借振幅差异“分辨”出线性声波无法听出的两面等谱鼓！
