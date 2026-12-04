# 第 12 章：变分法与椭圆弱解——Dirichlet 原理救赎、非均质复合介质与弹性组

> *“数学中的每一个真正问题都拥有自己的自然空间；一旦找到了那个能容纳极限过程的正确几何舞台，曾经令一个世纪束手无策的悖论便会水落石出。”*
> ——大卫·希尔伯特（David Hilbert，1900 年巴黎国际数学家大会第 20 问题论纲意译）

在第二卷第 5 章（拉普拉斯与泊松方程）中，我们曾惊叹于真空静电场与均质铜块稳态温度场的完美刚性：调和函数满足球面平均值定理，在区域内部自动无穷阶光滑乃至实解析。然而，一旦走出理想化的均质实验室，踏入真实的地质工程、材料科学与结构力学现场，这套建立在逐点二阶连续可微空间 $C^2(\Omega)$ 之上的经典偏微分方程大厦便会瞬间崩塌：

- **非均质岩层渗流与钢纤维混凝土导热**：地下千米深处的含水层由渗透率相差数百倍的砂岩与页岩交错叠合而成；现代超高强桥梁混凝土内部随机混杂着高导热钢纤维与低导热砂浆骨料。其本构传导张量 $A(x)$ 跨过千百条微观界面发生**剧烈的阶跃跳变**，根本不可微！如果你执意把方程展开成经典二阶形式 $-\sum_{i,j} A_{ij}(x)\partial_{x_i x_j}^2 u - \sum_{i,j}(\partial_{x_i} A_{ij})\partial_{x_j} u = f$，跨界面处的系数导数 $\partial_{x_i} A_{ij}$ 会爆出奇异的曲面积分 $\delta_\Sigma$，而解的一阶梯度也必定发生折角跳变——二阶经典导数在界面上彻底灰飞烟灭！
- **风场驱动的对流-扩散腔体**：当大气污染物或微流控芯片中的溶质既受分子热扩散平滑，又被高速旋转的非保守风场 $\mathbf{b}(x)$ 裹挟输运时，系统失去了时间反演对称性与标量势能泛函。没有“山谷最低点”可寻时，稳态浓度场凭什么存在且唯一？
- **多孔桥梁与三维弹性固体的受力形变**：钢梁在自重与风载下发生弯曲扭转，弹性应变能只惩罚材料微元的伸缩与剪切，却对刚体整体平移与整体旋转“视而不见”。这种无穷小刚体旋转带来的核空间退化，为何没有摧毁偏微分方程组的强制性？

为了彻底回答**“粗糙真实世界中的偏微分方程到底是什么意思”**，本章将动用第 10 章（广义函数探针哲学）与第 11 章（Sobolev 完备能量空间、迹定理与 Rellich–Kondrachov 紧性）锻造的现代分析引擎，完成从“逐点强导数方程”向**“能量变分极小化与虚功平衡弱形式”**的历史性跨越。我们将亲历从 Weierstrass 尖刺反例重创黎曼到希尔伯特挽狂澜于既倒的百年思想戏剧，目睹散度型椭圆弱形式如何在不连续界面上自动生长出媲美几何光学的“电流斯涅尔折射定律”，领略 Lax–Milgram 斜投影几何与 Fredholm 共振择一性的透彻图景，并最终攻克三维固体力学线性弹性方程组的核心分析支柱——Korn 不等式。

---

## 12.1 Dirichlet 原理的百年救赎：从 Weierstrass 反例到变分直接法

### 12.1.1 历史戏剧：高斯-黎曼的物理信念与 Weierstrass 的当头棒喝

回到第 1 章 §1.4（最小势能与欧拉–拉格朗日方程），设 $\Omega \subset \mathbb{R}^n$ 为有界光滑区域，金属腔壁 $\partial\Omega$ 上施加固定电势 $g$。静电场的真实电势分布 $u$ 应当使腔内总静电能量泛函（Dirichlet 积分）

$$
\mathcal{D}[v] = \frac{1}{2}\int_\Omega |\nabla v(x)|^2\,dx
\tag{12.1}
$$

在容许函数类 $\mathcal{A}_g = \{v \in C^1(\bar{\Omega}) \cap C^2(\Omega) : v|_{\partial\Omega} = g\}$ 中达到最小。早在 19 世纪中叶，高斯（C. F. Gauss）、开尔文勋爵（Lord Kelvin）尤其是黎曼（B. Riemann，他在 1851 年至 1857 年间以此为基石构建了辉煌的黎曼曲面与阿贝尔函数理论）都将如下命题视作无需怀疑的“物理公理”，黎曼称之为 **Dirichlet 原理（Dirichlet's Principle）**：

> **素朴信念**：既然对一切容许函数 $v \in \mathcal{A}_g$，静电能量 $\mathcal{D}[v] \ge 0$ 恒有下界零，那么集合 $\{\mathcal{D}[v] : v \in \mathcal{A}_g\} \subset [0, +\infty)$ 必然存在非负下确界 $d = \inf_{v \in \mathcal{A}_g} \mathcal{D}[v] \ge 0$；因此，“理所当然”存在某个光滑容许函数 $u \in \mathcal{A}_g$ 真正取到这个最小值 $\mathcal{D}[u] = d$，从而满足欧拉–拉格朗日方程 $-\Delta u = 0$。

在物理学家眼中，这简直天经地义：给导体通上固定边界电压，大自然怎么可能找不到一个能量最低的静电平街态？然而，1870 年 7 月 14 日，卡尔·魏尔斯特拉斯（Karl Weierstrass）在柏林科学院宣读了一篇仅仅数页的短文，彻底击碎了整个 19 世纪数学界把**“有下确界（$\inf$ 存在）”**等同于**“有最小值（$\min$ 可达）”**的天真幻觉！

让我们完整复现 Weierstrass 这一惊世骇俗的一维反例计算。考虑闭区间 $\overline{\Omega} = [-1, 1]$ 上的加权能量泛函

$$
J[u] := \int_{-1}^1 x^2 |u'(x)|^2\,dx,
\tag{12.2}
$$

定义在经典连续可微容许集 $\mathcal{A} = \{u \in C^1([-1,1]) : u(-1) = -1,\ u(1) = 1\}$ 上。物理上，这对应一根沿 $x \in [-1,1]$ 铺设的一维非均匀导电细丝，其局部电导率 $\sigma(x) = x^2$ 在中心原点 $x=0$ 处恰好退化为零，两端分别接在 $-1\,\mathrm{V}$ 与 $+1\,\mathrm{V}$ 的恒压电极上。

显然，对任意 $u \in \mathcal{A}$，被积函数处处非负，故 $J[u] \ge 0$。那么它的能量下确界 $d = \inf_{u \in \mathcal{A}} J[u]$ 是多少？Weierstrass 构造了一族极其光滑的反正切过渡曲线序列 $\{u_\varepsilon\}_{\varepsilon > 0} \subset C^\infty([-1,1]) \cap \mathcal{A}$：

$$
u_\varepsilon(x) := \frac{\arctan(x/\varepsilon)}{\arctan(1/\varepsilon)}, \qquad x \in [-1, 1],\ \varepsilon > 0.
\tag{12.3}
$$

容易核验 $u_\varepsilon(-1) = -1$，$u_\varepsilon(1) = 1$。对其求导得

$$
u_\varepsilon'(x) = \frac{1}{\arctan(1/\varepsilon)}\cdot \frac{\varepsilon}{x^2 + \varepsilon^2}.
$$

代入泛函 (12.2)，利用尺度换元 $x = \varepsilon t$（从而 $dx = \varepsilon\,dt$）可精确算出积分值：

$$
\begin{aligned}
J[u_\varepsilon] &= \frac{1}{[\arctan(1/\varepsilon)]^2}\int_{-1}^1 \frac{\varepsilon^2 x^2}{(x^2 + \varepsilon^2)^2}\,dx = \frac{\varepsilon}{[\arctan(1/\varepsilon)]^2}\int_{-1/\varepsilon}^{1/\varepsilon} \frac{t^2}{(t^2 + 1)^2}\,dt \\
&= \frac{\varepsilon}{[\arctan(1/\varepsilon)]^2}\int_{-1/\varepsilon}^{1/\varepsilon} \left[\frac{1}{t^2+1} - \frac{1}{(t^2+1)^2}\right] dt \\
&= \frac{\varepsilon}{[\arctan(1/\varepsilon)]^2}\left[\frac{1}{2}\arctan t - \frac{t}{2(t^2+1)}\right]_{-1/\varepsilon}^{1/\varepsilon} \\
&= \frac{\varepsilon}{\arctan(1/\varepsilon)} - \frac{\varepsilon^2}{(1+\varepsilon^2)[\arctan(1/\varepsilon)]^2}.
\end{aligned}
\tag{12.4}
$$

当参数 $\varepsilon \downarrow 0$ 时，$\arctan(1/\varepsilon) \to \frac{\pi}{2}$，于是式 (12.4) 给出精确渐近率：

$$
J[u_\varepsilon] = \frac{2}{\pi}\varepsilon + O(\varepsilon^2) \longrightarrow 0 \qquad (\varepsilon \downarrow 0).
$$

结合 $J[u] \ge 0$，我们铁板钉钉地证出下确界 **$\inf_{u \in \mathcal{A}} J[u] = 0$**！

然而，**在 $\mathcal{A}$ 中是否存在某个函数 $u_* \in C^1([-1,1])$ 真正取到 $J[u_*] = 0$？绝对不存在！** 因为若某个 $u_* \in C^1([-1,1])$ 满足 $\int_{-1}^1 x^2 |u_*'(x)|^2\,dx = 0$，由被积函数连续非负性必有 $x^2 |u_*'(x)|^2 \equiv 0$，从而对一切 $x \neq 0$ 皆有 $u_*'(x) = 0$。再由 $u_*'$ 在 $x=0$ 处的连续性知 $u_*'(0) = 0$，故 $u_*$ 在整个 $[-1,1]$ 上必为常数，这与两端边界条件 $u_*(-1) = -1 \neq 1 = u_*(1)$ 正面相撞！（事实上，即便把容许空间放宽到第 11 章的 Sobolev 空间 $W^{1,1}(-1,1)$，绝对连续函数满足 $u_*' = 0$ 几乎处处成立依然强迫 $u_*$ 为全局常数，下确界仍然无法达到！）

![图 12.1：Weierstrass 变分尖刺反例与能量下确界逃逸机制](./img/fig_12_1.png)

*图 12.1 Weierstrass 变分尖刺反例（1870）的几何解剖。(a) 光滑容许函数族 $u_\varepsilon(x) = \arctan(x/\varepsilon)/\arctan(1/\varepsilon)$ 满足边值 $u_\varepsilon(\pm 1)=\pm 1$，当 $\varepsilon \downarrow 0$ 时在原点撕裂为不连续阶跃函数 $\operatorname{sgn}(x)$；(b) 尽管原点处斜率 $|u_\varepsilon'(0)| \sim \frac{2}{\pi\varepsilon} \to +\infty$ 剧烈发散，但退化权重 $x^2$ 将能量被积函数 $x^2|u_\varepsilon'(x)|^2$ 的峰值死死压制在 $\approx \pi^{-2}$ 以下，双峰宽度按 $O(\varepsilon)$ 坍缩使总能量下确界 $\inf_{\mathcal{A}} J = 0$ 在 $C^1([-1,1])$ 乃至 $W^{1,1}(-1,1)$ 中永远不可达。*

> **【物理洞察：为什么导电丝断在了原点，以及 Hadamard 的第二记重锤】**
> 顺着物理图像看，Weierstrass 序列 $\{u_\varepsilon\}$ 干了一件极其“狡猾”的事：既然电导率 $\sigma(x) = x^2$ 在 $x=0$ 处是绝缘盲区，系统为了省电，便将全部 $2\,\mathrm{V}$ 的电势落差疯狂挤压到原点附近宽度约 $\varepsilon$ 的极窄缝隙里，让左右两段彻底躺平为等势体 $\mp 1\,\mathrm{V}$。当 $\varepsilon \to 0$ 时，极限状态 $u_0(x) = \operatorname{sgn}(x)$ 干脆在原点**扯断了连续性**（其广义导数变成 $2\delta_0$，跳出了经典函数空间！）。
> 或许有人会辩解：“这是因为权重 $x^2$ 在原点退化为零，标准静电能 $\mathcal{D}[v] = \frac{1}{2}\int_\Omega |\nabla v|^2\,dx$ 系数恒为 $1$，总不会出事吧？”1894 年，阿达马（J. Hadamard）再补上致命一刀：在二维单位圆盘 $B_1 \subset \mathbb{R}^2$ 边界圆周上取连续函数
> $$g(\theta) = \sum_{k=1}^\infty \frac{\cos(k! \theta)}{k^2} \in C^0(\partial B_1).$$
> 该级数一致收敛，故边界电势 $g$ 完全连续；但由第 5 章圆盘 Poisson 核解出的唯一内部调和函数 $u(r,\theta) = \sum_{k=1}^\infty \frac{r^{k!}}{k^2}\cos(k!\theta)$，其总静电能量竟然发散为无穷大：
> $$\mathcal{D}[u] = \frac{\pi}{2}\sum_{k=1}^\infty k! \left(\frac{1}{k^2}\right)^2 = +\infty!$$
> 换言之，哪怕方程一致椭圆、边界条件连续，只要边界电势带有不够光滑的高频微幅涟漪（不属于迹空间 $H^{1/2}(\partial B_1)$，回顾第 11 章 §11.3！），全体容许函数的能量全都是 $+\infty$，变分极小化从起跑线上就宣告破产！此外，即便在有限能量且一致椭圆的二维薄膜问题中，若区域带有尖锐内刺或系数不连续，极小化序列的极限也完全可能只是 $H^1(\Omega)$ 粗糙函数而丧失 $C^1(\bar{\Omega})$ 光滑性。

### 12.1.2 希尔伯特挽狂澜于既倒：变分直接法的三步几何闭环

Weierstrass 反例令黎曼的追随者们陷入了长达三十年的恐慌，直到 1899–1900 年，希尔伯特（David Hilbert）发表题为《论 Dirichlet 原理》（*Über das Dirichletsche Prinzip*）的划时代论文，紧接着由勒贝格（H. Lebesgue）、托内利（L. Tonelli）与莫雷（C. B. Morrey）将其锤炼成现代非线性分析的王牌武器——**变分直接法（Direct Method in the Calculus of Variations）**。

在理解希尔伯特如何救赎 Dirichlet 原理之前，我们先回到有限维微积分寻找几何原型：在欧氏空间 $\mathbb{R}^N$ 上，什么样的实值函数 $f: \mathbb{R}^N \to \mathbb{R}$ 必定能取到全局最小值？著名的 Weierstrass 极值定理只要求两条：
1. **强制性（Coercivity / 碗壁上翘）**：当 $|x| \to \infty$ 时 $f(x) \to +\infty$。这保证极小化序列 $\{x_k\}$ 不会逃逸到无穷远，而是被锁死在某个有界闭球 $\overline{B_R(0)}$ 内；
2. **闭球紧性与下半连续性**：在有限维 $\mathbb{R}^N$ 中，Bolzano–Weierstrass 定理保证有界闭球紧致，故存在收敛子列 $x_{k_j} \to x_*$；再由 $f$ 连续（其实只需下半连续 $f(x_*) \le \liminf_{j\to\infty} f(x_{k_j})$），立即得出 $f(x_*) = \inf_{\mathbb{R}^N} f$。

可是，当我们将舞台搬到无穷维能量空间 $V = H^1_0(\Omega)$（或一般自反 Banach 空间）时，**一场无穷维拓扑灾难爆发了**：无穷维赋范空间中的有界闭球 $\overline{B_R(0)}$ **在强范数拓扑下永远不是紧集**！例如在一维区间 $(0, \pi)$ 上考察锯齿/正弦波列 $u_k(x) = \frac{\sqrt{2/\pi}}{k}\sin(kx) \in H^1_0(0,\pi)$：其梯度范数 $\|u_k'\|_{L^2} \equiv 1$ 恒定在单位球面上，但任意两项的距离 $\|u_k' - u_m'\|_{L^2} = \sqrt{2}$（$k \neq m$）永不靠近，根本抽不出任何强收敛子列！

**怎么破局？退一步海阔天空！** 既然强拓扑太精细导致有界闭球不紧（子列选不出），我们就把拓扑放粗，改用**弱拓扑（Weak Topology）**：在自反 Banach 空间（特别是 Hilbert 空间）中，Banach–Alaoglu–Eberlein–Šmulian 定理庄严保证**有界闭球是弱序列紧的**——任何有界序列 $\{u_k\}$ 必有子列**弱收敛** $u_{k_j} \rightharpoonup u_*$（即对一切连续线性泛函 $\ell \in V^*$，皆有 $\langle \ell, u_{k_j}\rangle \to \langle \ell, u_*\rangle$）！

但是，天下没有免费的午餐！拓扑一放粗，收敛更容易了（点列更容易跑向极限），**保持连续性就变难了**！以前面的高频微幅波 $u_k(x) = \frac{\sqrt{2/\pi}}{k}\sin(kx)$ 为例，它在 $H^1_0(0,\pi)$ 中弱收敛于零函数 $u_k \rightharpoonup 0$，但它的能量 $\int_0^\pi |u_k'|^2\,dx \equiv 1$ 并**不收敛**于极限函数 $0$ 的能量 $0$（能量在高频微幅震荡中凭空蒸发了：$0 < 1$！）。万幸的是，请注意不等号的方向：极限的能量变**小**了，而没有变**大**！要证明极限点 $u_*$ 是极小值点，我们根本不需要完整的弱连续性 $J[u_k] \to J[u_*]$，**仅仅需要单向的弱下半连续性（Weak Lower Semicontinuity）**：

$$
u_k \rightharpoonup u_* \text{ 于 } V \implies J[u_*] \le \liminf_{k\to\infty} J[u_k] !
\tag{12.5}
$$

因为一旦 $\{u_k\}$ 是满足 $\lim_{k\to\infty} J[u_k] = \inf_V J$ 的极小化序列，式 (12.5) 立刻给出 $\inf_V J \le J[u_*] \le \liminf_{k\to\infty} J[u_k] = \inf_V J$，两头夹逼当场锁死 $J[u_*] = \inf_V J$！

那么，究竟是什么几何性质赋予了能量泛函梦寐以求的弱下半连续性？答案只有一个字：**凸（Convexity）**！

**定义 12.1（强制性与序列弱下半连续性）** 设 $(V, \|\cdot\|_V)$ 为实自反 Banach 空间，$K \subset V$ 为非空子集，泛函 $J: K \to (-\infty, +\infty]$ 不恒为 $+\infty$。
1. 称 $J$ 在 $K$ 上是**强制的（Coercive）**，若当 $u \in K$ 且 $\|u\|_V \to +\infty$ 时，恒有 $J[u] \to +\infty$（若 $K$ 本身有界则自动满足）。
2. 称 $J$ 在 $K$ 上是**序列弱下半连续的（Sequentially Weakly Lower Semicontinuous，简称 w.l.s.c.）**，若对任意在 $V$ 中弱收敛的序列 $\{u_k\} \subset K$（$u_k \rightharpoonup u_* \in K$），恒有 $J[u_*] \le \liminf_{k\to\infty} J[u_k]$。

下面这则连接强拓扑与弱拓扑的泛函分析引理，揭示了凸性何以在无穷维世界力挽狂澜的底层几何奥秘。

**引理 12.1（Mazur 凸闭集引理与凸泛函弱下半连续性）** 设 $V$ 为赋范线性空间。
1. **（Mazur 闭性等价原理）** $V$ 中的任意**凸子集** $C \subset V$ 在强范数拓扑下是闭集，当且仅当它在弱拓扑下是闭集（特别地，若 $\{u_k\} \subset C$ 且 $u_k \rightharpoonup u_*$，则必有 $u_* \in C$，且存在由 $\{u_k\}_{k\ge m}$ 张成的有限凸组合序列在强范数下收敛于 $u_*$）。
2. **（凸 + 强下半连续 $\implies$ 弱下半连续）** 若 $K \subset V$ 是闭凸子集，泛函 $J: K \to (-\infty, +\infty]$ 是**凸泛函**（即对一切 $u, v \in K$ 及 $\lambda \in [0,1]$ 有 $J[\lambda u + (1-\lambda)v] \le \lambda J[u] + (1-\lambda)J[v]$），且在强范数拓扑下连续（或强下半连续），则 $J$ 在 $K$ 上必是**序列弱下半连续**的！

> **【证明几何策略】** 为什么一般闭集（比如单位球面 $S = \{\|u\|_V = 1\}$！）在弱拓扑下会彻底破洞漏风（单位球面上的高频波列弱收敛到球心 $0 \notin S$！），唯独**闭凸集**滴水不漏？想象三维空间里用锯子切一块木头：任何闭凸体都可以由围绕它的无穷多张支撑切平面（闭半空间 $\{\langle \ell, u\rangle \le c\}$）完全包络刻画；而每一个闭半空间恰恰是用连续线性泛函 $\ell \in V^*$ 定义的——这正是弱拓扑本身的基本砖块！既然每一块半空间在弱拓扑下天生就是闭的，它们的任意交集（闭凸集！）自然在弱拓扑下坚不可摧。把这套几何切割术施加于凸泛函的下水平集 $\{u \in K : J[u] \le c\}$，弱下半连续性瞬间告破！

**证明**：
1. 弱闭集显然必为强闭集。反之，设凸集 $C \subset V$ 在强拓扑下闭，欲证其弱闭（从而序列弱闭）。任取不属于 $C$ 的外部点 $v_0 \in V \setminus C$。因 $C$ 强闭，点 $v_0$ 到 $C$ 的强距离 $\delta := \operatorname{dist}(v_0, C) > 0$，开球 $B_{\delta/2}(v_0)$ 与闭凸集 $C$ 互不相交且均为凸集（其中 $B_{\delta/2}(v_0)$ 非空开）。由几何形式的 Hahn–Banach 超平面分离定理，存在非零连续线性泛函 $\ell \in V^*$ 与实数 $\gamma \in \mathbb{R}$，严格分离该开球与 $C$：

$$
\sup_{u \in C} \langle \ell, u\rangle \le \gamma < \langle \ell, v_0\rangle.
$$

然而，集合 $U := \{v \in V : \langle \ell, v\rangle > \gamma\}$ 恰是 $v_0$ 的一个**弱开邻域**，且 $U \cap C = \emptyset$！这表明补集 $V \setminus C$ 是弱开集，故 $C$ 是弱闭集。（进一步对序列 $\{u_k\}$ 的凸包闭包 $\overline{\operatorname{conv}}\{u_k : k \ge m\}$ 应用此结论，因 $u_* \in \overline{\operatorname{conv}}^{\mathrm{weak}} = \overline{\operatorname{conv}}^{\mathrm{strong}}$，立得有限凸组合强收敛于 $u_*$。）
2. 设 $K$ 闭凸，由第 1 条知 $K$ 序列弱闭。要证 $J$ 序列弱下半连续，只需验证对任意高度 $c \in \mathbb{R}$，下水平截集（Sublevel Set）

$$
S_c := \{u \in K : J[u] \le c\}
$$

是序列弱闭的。事实上，一方面因 $J$ 在强拓扑下半连续，$S_c$ 在强拓扑下是闭集；另一方面因 $J$ 是凸泛函，若 $u, v \in S_c$，则 $J[\lambda u + (1-\lambda)v] \le \lambda J[u] + (1-\lambda)J[v] \le c$，故 **$S_c$ 是凸集**！对强闭凸集 $S_c$ 直接应用第 1 条 Mazur 引理，知 $S_c$ 必为弱闭集。现设 $\{u_k\} \subset K$ 满足 $u_k \rightharpoonup u_* \in K$，记 $m := \liminf_{k\to\infty} J[u_k]$（若 $m = +\infty$ 不等式平凡成立）。对任意 $\varepsilon > 0$，抽取子列 $\{u_{k_j}\}$ 使 $\lim_{j\to\infty} J[u_{k_j}] = m$，则当 $j$ 充分大时 $u_{k_j} \in S_{m+\varepsilon}$。由 $S_{m+\varepsilon}$ 弱闭及 $u_{k_j} \rightharpoonup u_*$ 知 $u_* \in S_{m+\varepsilon}$，即 $J[u_*] \le m + \varepsilon$。令 $\varepsilon \downarrow 0$ 即得 $J[u_*] \le \liminf_{k\to\infty} J[u_k]$。 $\blacksquare$

将上述三大支柱串联，我们立即获得现代变分学登峰造极的抽象纲领：

**定理 12.1（变分直接法抽象存在唯一性定理）** 设 $V$ 为**自反 Banach 空间**，$K \subset V$ 为非空**闭凸子集**。若泛函 $J: K \to (-\infty, +\infty]$ 不恒为 $+\infty$，且同时满足：
1. **强制性**：当 $u \in K, \|u\|_V \to +\infty$ 时，$J[u] \to +\infty$；
2. **凸性与强下半连续性**（或更一般地，序列弱下半连续性）；

则 $J$ 在 $K$ 上有有限下界，且**至少存在一个全局极小值点 $u_* \in K$** 使得

$$
J[u_*] = \min_{u \in K} J[u].
\tag{12.6}
$$

此外，若 $J$ 在 $K$ 上是**严格凸的**（即对任意 $u \neq v \in K$ 及 $\lambda \in (0,1)$ 有 $J[\lambda u + (1-\lambda)v] < \lambda J[u] + (1-\lambda)J[v]$），则全局极小值点 $u_* \in K$ **唯一**！

**证明**：取 $u_0 \in K$ 使 $J[u_0] < +\infty$。构造极小化序列 $\{u_k\}_{k=1}^\infty \subset K$ 满足 $\lim_{k\to\infty} J[u_k] = d := \inf_{u \in K} J[u] \in [-\infty, J[u_0]]$。
- **第一步（强制性锁死有界性）**：假设 $\{u_k\}$ 在 $V$ 中无界，则存在子列 $\|u_{k_j}\|_V \to +\infty$，由强制性知 $J[u_{k_j}] \to +\infty$，与 $\lim_{j\to\infty} J[u_{k_j}] = d \le J[u_0] < +\infty$ 矛盾！故存在半径 $R > 0$ 使 $\|u_k\|_V \le R$（$\forall k$）。
- **第二步（自反空间弱紧性抽取极限）**：由于 $V$ 是自反 Banach 空间，有界序列 $\{u_k\}$ 在弱拓扑下相对序列紧（Eberlein–Šmulian 定理），故存在子列 $\{u_{k_j}\}$ 及元素 $u_* \in V$ 使 $u_{k_j} \rightharpoonup u_*$。由引理 12.1 第 1 条，闭凸集 $K$ 弱闭，故极限点不会跑出容许集：$u_* \in K$！
- **第三步（凸性弱下半连续性收网）**：由引理 12.1 第 2 条，$J$ 序列弱下半连续，故
  $$-\infty < J[u_*] \le \liminf_{j\to\infty} J[u_{k_j}] = d = \inf_{u \in K} J[u] \le J[u_*].$$
  这不仅证明了下确界 $d > -\infty$ 有限，而且当场锁定 $J[u_*] = d$！
- **唯一性**：若存在两个不同极小点 $u_1 \neq u_2 \in K$ 使 $J[u_1] = J[u_2] = d$，因 $K$ 为凸集，中点 $\frac{1}{2}(u_1 + u_2) \in K$。严格凸性给出 $J\left[\frac{1}{2}(u_1 + u_2)\right] < \frac{1}{2}J[u_1] + \frac{1}{2}J[u_2] = d$，与 $d$ 是全局下确界矛盾！ $\blacksquare$

![图 12.2：变分直接法的三步几何闭环与 Mazur 凸集弱下半连续性](./img/fig_12_2.png)

*图 12.2 现代变分直接法的几何闭环与凸性的决定性角色。(a) 在自反空间闭凸集上，强制性锁住有界点列、弱紧性抽出弱极限 $u_*$，而 Mazur 引理利用闭半空间交集保证凸泛函上图对弱拓扑封闭，粉碎一切高频能量投机；(b) 当梯度能量非凸（如双阱晶体相变泛函）时，斜率交替取 $\pm 1$ 的锯齿波列在弱收敛于零函数的同时维持零微结构能量，导致弱下半连续性失效。*

> **【几何透视：高频锯齿波为什么骗不过凸能量，却能骗过非凸双阱晶体？】**
> 让我们抛开抽象拓扑，直接在 Hilbert 空间 $H^1_0(\Omega)$ 里拆开二次静电能 $J_0[u] = \frac{1}{2}\int_\Omega A(x)\nabla u\cdot\nabla u\,dx$（其中对称矩阵 $A(x) \ge \theta I > 0$），亲眼看看高频振荡的下场！设 $u_k \rightharpoonup u_*$ 于 $H^1_0(\Omega)$，将每一项写为“光滑宏观极限 + 高频零均值脉动”：$u_k = u_* + w_k$，其中脉动余项 $w_k \rightharpoonup 0$。展开二次型：
> $$J_0[u_k] = J_0[u_*] + \int_\Omega A(x)\nabla u_* \cdot \nabla w_k\,dx + \frac{1}{2}\int_\Omega A(x)\nabla w_k \cdot \nabla w_k\,dx.$$
> 当 $k \to \infty$ 时，由于 $A\nabla u_* \in L^2(\Omega;\mathbb{R}^n)$ 是固定测试向量，中间交叉项按弱收敛定义**精确归零**；而最后一项纯脉动梯度能量恒满足 $\frac{1}{2}\int_\Omega A\nabla w_k\cdot\nabla w_k\,dx \ge \frac{\theta}{2}\|\nabla w_k\|_{L^2}^2 \ge 0$！也就是说：**在一致正定凸能量下，任何试图叠加高频振荡 $w_k$ 的花招，非但不能帮系统偷减一分一毫能量，反而白白多交了一笔正定梯度罚款 $\frac{\theta}{2}\|\nabla w_k\|_{L^2}^2$！**
> 反之，假如能量关于梯度**非凸**——例如形状记忆合金马氏体相变的 Bolza 双阱泛函 $J_{\mathrm{nc}}[u] = \int_0^1 \big[(u'(x)^2 - 1)^2 + u(x)^2\big]\,dx$（$u \in W^{1,4}_0(0,1)$）：泛函偏爱斜率 $u' = \pm 1$，同时又希望振幅 $u = 0$。构造周期 $1/k$、斜率交替为 $+1$ 与 $-1$ 的三角锯齿波 $u_k(x)$（振幅 $\le \frac{1}{2k} \to 0$），则 $(u_k')^2 \equiv 1$ 几乎处处成立，使 $J_{\mathrm{nc}}[u_k] = \int_0^1 u_k^2\,dx \to 0$！然而 $u_k \rightharpoonup 0$，极限零函数的能量却是 $J_{\mathrm{nc}}[0] = \int_0^1 (0 - 1)^2\,dx = 1 > 0$！弱下半连续性彻底崩溃，材料在宏观上无法达到平衡单晶，而是自发分裂为无穷细密交替的孪晶微结构（Young 测度松弛）！

### 12.1.3 Dirichlet 原理的圆满加冕

现在，将定理 12.1 施用于非均质静电场与稳态传导能量泛函，百年悬案一锤定音！

设 $\Omega \subset \mathbb{R}^n$ 为有界开集，对称传导矩阵 $A \in L^\infty(\Omega; \mathbb{R}^{n\times n}_{\mathrm{sym}})$（即几乎处处 $A_{ij}(x) = A_{ji}(x)$）满足**一致椭圆性条件（Uniform Ellipticity）**：存在常数 $0 < \theta \le \Lambda < \infty$，使得对几乎处处 $x \in \Omega$ 及一切 $\xi \in \mathbb{R}^n$，

$$
\theta |\xi|^2 \le A(x)\xi \cdot \xi = \sum_{i,j=1}^n A_{ij}(x)\xi_i \xi_j \le \Lambda |\xi|^2.
\tag{12.7}
$$

给定非齐次边值延拓函数 $g \in H^1(\Omega)$（由第 11 章 §11.3 迹定理，这精确对应边界电势属于迹空间 $H^{1/2}(\partial\Omega)$，一举排除了 Hadamard 无限能量反例！）以及体积源项 $f \in L^2(\Omega)$。在仿射容许流形

$$
K_g := g + H^1_0(\Omega) = \{v \in H^1(\Omega) : v - g \in H^1_0(\Omega)\}
$$

上考察总势能泛函（弹性能/静电能减去外力做功）：

$$
\mathcal{E}[v] := \frac{1}{2}\int_\Omega A(x)\nabla v(x) \cdot \nabla v(x)\,dx - \int_\Omega f(x) v(x)\,dx.
\tag{12.8}
$$

**定理 12.2（对称一致椭圆 Dirichlet 原理救赎定理）** 在有界开集 $\Omega \subset \mathbb{R}^n$ 上，设对称矩阵 $A(x)$ 满足一致椭圆条件 (12.7)（**无需任何连续性或可微性假设**！），$g \in H^1(\Omega)$，$f \in L^2(\Omega)$。则势能泛函 $\mathcal{E}[v]$ 在闭凸仿射子空间 $K_g = g + H^1_0(\Omega) \subset H^1(\Omega)$ 上存在**唯一全局极小值点** $u \in K_g$；且 $u \in K_g$ 为 $\mathcal{E}$ 的极小值点，**当且仅当**它满足如下欧拉–拉格朗日变分恒等式（虚功原理）：

$$
\int_\Omega A(x)\nabla u(x) \cdot \nabla \varphi(x)\,dx = \int_\Omega f(x)\varphi(x)\,dx, \qquad \forall \varphi \in H^1_0(\Omega).
\tag{12.9}
$$

**证明**：
1. 空间 $V = H^1(\Omega)$ 是完备 Hilbert 空间，自然自反；因 $H^1_0(\Omega)$ 是 $H^1(\Omega)$ 的闭线性子空间，平移集 $K_g = g + H^1_0(\Omega)$ 是 $H^1(\Omega)$ 中的非空闭凸子集。
2. **验证强制性**：任取 $v \in K_g$，记 $w := v - g \in H^1_0(\Omega)$。因 $\Omega$ 有界，对 $w \in H^1_0(\Omega)$ 应用第 11 章 §11.4 的 **Poincaré 不等式** $\|w\|_{L^2(\Omega)} \le C_P \|\nabla w\|_{L^2(\Omega)}$，结合一致椭圆下界 (12.7)（这里封死了 Weierstrass $x^2$ 退化反例！）与带 $\varepsilon$ 的 Cauchy 不等式：

$$
\begin{aligned}
\mathcal{E}[g + w] &= \frac{1}{2}\int_\Omega A\nabla w\cdot\nabla w\,dx + \int_\Omega A\nabla g\cdot\nabla w\,dx + \frac{1}{2}\int_\Omega A\nabla g\cdot\nabla g\,dx - \int_\Omega f(g+w)\,dx \\
&\ge \frac{\theta}{2}\|\nabla w\|_{L^2}^2 - \Lambda \|\nabla g\|_{L^2}\|\nabla w\|_{L^2} - \|f\|_{L^2}\big(\|g\|_{L^2} + C_P\|\nabla w\|_{L^2}\big) \\
&\ge \frac{\theta}{4}\|\nabla w\|_{L^2}^2 - C(\theta, \Lambda, C_P, \|g\|_{H^1}, \|f\|_{L^2}).
\end{aligned}
$$

因 $\|v\|_{H^1} \le \|g\|_{H^1} + \sqrt{1 + C_P^2}\|\nabla w\|_{L^2}$，当 $v \in K_g$ 且 $\|v\|_{H^1} \to +\infty$ 时必有 $\|\nabla w\|_{L^2} \to +\infty$，从而 $\mathcal{E}[v] \to +\infty$！
3. **验证严格凸性与强连续性**：由 $|A\xi\cdot\eta| \le \Lambda |\xi||\eta|$ 及 Cauchy–Schwarz 不等式，$\mathcal{E}$ 在 $H^1(\Omega)$ 强拓扑下显然连续。对任意 $v_1 \neq v_2 \in K_g$（注意 $v_1 - v_2 \in H^1_0(\Omega)\setminus\{0\}$，由 Poincaré 不等式必有 $\nabla(v_1 - v_2) \neq \mathbf{0}$ 于正测集上）及 $\lambda \in (0,1)$，直接代数验证：

$$
\lambda\mathcal{E}[v_1] + (1-\lambda)\mathcal{E}[v_2] - \mathcal{E}[\lambda v_1 + (1-\lambda)v_2] = \frac{\lambda(1-\lambda)}{2}\int_\Omega A(x)\nabla(v_1 - v_2)\cdot\nabla(v_1 - v_2)\,dx \ge \frac{\lambda(1-\lambda)\theta}{2}\|\nabla(v_1 - v_2)\|_{L^2}^2 > 0!
$$

故 $\mathcal{E}$ 在 $K_g$ 上严格凸！直接调用定理 12.1，唯一全局极小点 $u \in K_g$ 立即诞生。
4. **变分特征等价性**：若 $u \in K_g$ 极小化 $\mathcal{E}$，对任意扰动测试函数 $\varphi \in H^1_0(\Omega)$ 及实参数 $t \in \mathbb{R}$，曲线 $t \mapsto u + t\varphi \in K_g$，故实二次函数

$$
h(t) := \mathcal{E}[u + t\varphi] = \mathcal{E}[u] + t\left(\int_\Omega A\nabla u\cdot\nabla\varphi\,dx - \int_\Omega f\varphi\,dx\right) + \frac{t^2}{2}\int_\Omega A\nabla\varphi\cdot\nabla\varphi\,dx
$$

在 $t=0$ 取最小值，必有 $h'(0) = 0$，即式 (12.9) 成立。反之，若式 (12.9) 成立，对任意 $v \in K_g$ 令 $\varphi = v - u \in H^1_0(\Omega)$，代入上式 $t=1$ 得 $\mathcal{E}[v] = \mathcal{E}[u] + \frac{1}{2}\int_\Omega A\nabla(v-u)\cdot\nabla(v-u)\,dx \ge \mathcal{E}[u]$，故 $u$ 必是全局极小点！ $\blacksquare$

回望这段跨越 1851–1900 年的传奇，希尔伯特并不是靠修补 $C^2(\Omega)$ 的局部技巧拯救了黎曼，而是彻底转换了哲学视角：**把能量存在性与逐点光滑性拆成两步走**！第一步（本章）先在完备能量空间 $H^1(\Omega)$ 中用变分直接法无条件拿到唯一的粗糙弱解；第二步（下一章第 13 章！）再去追问当介质系数 $A(x)$ 与源项 $f(x)$ 逐渐变光滑时，这个粗糙弱解如何自动攀登正则性阶梯变回经典光滑解！

---

## 12.2 散度型椭圆弱解与自然界面条件：不连续电导率下的“斯涅尔折射”

### 12.2.1 为什么物理世界偏爱散度型算子而非非散度型算子？

仔细端详定理 12.2 导出的欧拉–拉格朗日积分恒等式 (12.9)。当 $A(x)$ 与 $u(x)$ 皆二阶光滑时，对左端执行高斯分部积分（$\varphi|_{\partial\Omega} = 0$）便还原出二阶椭圆方程 $-\nabla\cdot(A(x)\nabla u) = f$。

在经典光滑微积分中，借助乘积求导法则，人们常常随手将**散度型（Divergence Form）**方程

$$
-\nabla\cdot\big(A(x)\nabla u\big) = -\sum_{i,j=1}^n \partial_{x_i}\big(A_{ij}(x)\partial_{x_j} u\big) = f(x)
\tag{12.10}
$$

与**非散度型（Non-divergence Form）**方程

$$
-\sum_{i,j=1}^n a_{ij}(x)\partial_{x_i x_j}^2 u = f(x)
\tag{12.11}
$$

混为一谈。然而，一旦进入粗糙复合材料的真实物理世界，式 (12.10) 与式 (12.11) 便展现出**云泥之别的物理血统与分析命运**：

1. **物理血统差异**：散度型算子 $-\nabla\cdot(A(x)\nabla u) = f$ 直接诞生于第 1 章 §1.1 的**局部通量守恒律** $\nabla\cdot\mathbf{J} = f$ 加上线性本构律 $\mathbf{J}(x) = -A(x)\nabla u(x)$（傅里叶热传导律、达西渗流律、欧姆导电律、静电高斯定律 $\nabla\cdot(\varepsilon(x)\mathbf{E}) = \rho$）；而非散度型算子则诞生于随机扩散过程的无穷小生成元（Itô 随机微分方程 $dX_t = \sigma(X_t)\,dW_t$ 的 Kolmogorov 后向方程）或第 24 章完全非线性几何方程的线性化。
2. **粗糙系数下的数学存亡**：当复合材料的传导张量 $A(x)$ 仅仅是 $L^\infty(\Omega)$ 有界可测函数（例如在砂浆与钢纤维界面处发生阶跃跳变）时，只要 $u \in H^1(\Omega)$，弱梯度 $\nabla u \in L^2(\Omega;\mathbb{R}^n)$ 与有界函数 $A(x) \in L^\infty$ 的逐点乘积 $A(x)\nabla u \in L^2(\Omega;\mathbb{R}^n)$ 依然是定义得干干净净的平方可积向量场！因此 $-\nabla\cdot(A\nabla u)$ 在分布空间 $\mathcal{D}'(\Omega)$（甚至对偶空间 $H^{-1}(\Omega)$）中完全合法、无需对 $A(x)$ 求半点导数！反观非散度型 (12.11)：若 $u$ 仅属于 $H^1(\Omega)$，则二阶导数 $\partial_{x_i x_j}^2 u \in H^{-1}(\Omega)$ 是广义函数，拿不连续阶跃函数 $a_{ij}(x) \in L^\infty$ 直接去乘奇异分布 $\partial_{x_i x_j}^2 u$，当场撞上第 10 章 §10.2 的 **Schwartz 分布乘法不可能定理**，连方程左端是什么都无法定义！

让我们正式给出涵盖一般奇异源项 $f \in H^{-1}(\Omega)$（如浓缩在内部曲面上的单层热源或线电流偶极源）的散度型椭圆弱解标准定义。回顾第 11 章，对偶空间 $H^{-1}(\Omega) := (H^1_0(\Omega))^*$ 中的任意连续线性泛函 $f$ 均可表示为 $f = f_0 - \sum_{i=1}^n \partial_{x_i} f_i$（其中 $f_0, f_1, \dots, f_n \in L^2(\Omega)$），其与检验函数 $v \in H^1_0(\Omega)$ 的对偶配对为 $\langle f, v\rangle_{H^{-1}, H^1_0} = \int_\Omega f_0 v\,dx + \sum_{i=1}^n \int_\Omega f_i \partial_{x_i} v\,dx$。

**定义 12.2（散度型椭圆算子的 $H^1$ 变分弱解）** 设 $\Omega \subset \mathbb{R}^n$ 为开集，矩阵函数 $A \in L^\infty(\Omega; \mathbb{R}^{n\times n})$（此处甚至暂不要求对称）满足一致椭圆条件 (12.7)，右端泛函 $f \in H^{-1}(\Omega)$，边界延拓 $g \in H^1(\Omega)$。称函数 $u \in H^1(\Omega)$ 为边值问题

$$
\left\{
\begin{aligned}
-\nabla\cdot\big(A(x)\nabla u\big) &= f \quad && \text{于 } \Omega, \\
u &= g \quad && \text{于 } \partial\Omega
\end{aligned}
\right.
\tag{12.12}
$$

的**弱解（Weak Solution）**，若边界差满足迹零条件 $u - g \in H^1_0(\Omega)$，且对一切检验函数 $v \in H^1_0(\Omega)$ 恒有

$$
\int_\Omega A(x)\nabla u(x) \cdot \nabla v(x)\,dx = \langle f, v\rangle_{H^{-1}, H^1_0}.
\tag{12.13}
$$

### 12.2.2 奇迹浮现：弱形式自动编码内部界面跳跃与“电流斯涅尔折射律”

初学者面对抽象积分式 (12.13) 时，心中最大的疑惑往往是：**“在工程传热学和电动力学课本里，一旦遇到两种不同介质拼接成的复合体 $\Omega = \Omega_1 \cup \Sigma \cup \Omega_2$，老师总是千叮咛万嘱咐必须在分界面 $\Sigma$ 上手工联立两条传输衔接条件——温度/电势连续与法向热流/电流连续。为什么你的定义 12.2 里一个字都没提内部界面 $\Sigma$，只写了一行全局积分式 (12.13)？难道少写了条件还能唯一确定解吗？”**

这正是变分弱形式最令人拍案叫绝的几何神通：**你根本不需要手工打补丁，全局空间 $H^1(\Omega)$ 的拓扑粘合结构与全区域测试函数 $v \in H^1_0(\Omega)$ 已经把两条物理界面定律一字不差地熔铸在了式 (12.13) 的基因里！**

让我们严格拆解这一几何机制。设有界区域 $\Omega$ 被一张内部光滑（或分片 $C^1$）超曲面 $\Sigma$ 分割为两个互不相交的子区域 $\Omega_1$ 与 $\Omega_2$（即 $\Omega = \Omega_1 \sqcup \Sigma \sqcup \Omega_2$），约定界面 $\Sigma$ 上的**单位法向量 $\boldsymbol{\nu}$ 从 $\Omega_1$ 指向 $\Omega_2$**（即 $\boldsymbol{\nu}$ 是 $\Omega_1$ 在 $\Sigma$ 处的单位外法向，同时是 $\Omega_2$ 在 $\Sigma$ 处的单位内法向 $-\boldsymbol{\nu}_{\Omega_2}$）。设复合介质传导张量在两侧分片光滑，但在 $\Sigma$ 处发生跳变：

$$
A(x) = \begin{cases} A^{(1)}(x), & x \in \Omega_1, \\ A^{(2)}(x), & x \in \Omega_2, \end{cases}
$$

且记弱解在两侧限制为 $u^{(1)} := u|_{\Omega_1}$，$u^{(2)} := u|_{\Omega_2}$，跨界面跳跃记号定义为 $[w]_\Sigma := w^{(2)}|_\Sigma - w^{(1)}|_\Sigma$。

**命题 12.1（复合介质弱解的自然界面传输条件与电流斯涅尔折射律）** 设源项 $f \in L^2(\Omega)$，函数 $u$ 在两侧子域内部分别二阶光滑直至界面，即 $u^{(1)} \in C^2(\overline{\Omega}_1)$，$u^{(2)} \in C^2(\overline{\Omega}_2)$。则全局函数 $u$ 是全区域 $\Omega$ 上定义 12.2 意义下的 $H^1$ 弱解，**当且仅当**它同时满足以下三条经典偏微分方程与界面传输定律：
1. **子域内部逐点平衡**：在 $\Omega_1$ 内 $-\nabla\cdot(A^{(1)}\nabla u^{(1)}) = f$，在 $\Omega_2$ 内 $-\nabla\cdot(A^{(2)}\nabla u^{(2)}) = f$，且外边界满足 $u|_{\partial\Omega} = g|_{\partial\Omega}$；
2. **界面势连续（切向场强连续）**：

$$
[u]_\Sigma = u^{(2)}|_\Sigma - u^{(1)}|_\Sigma = 0 \quad \text{于 } \Sigma;
\tag{12.14}
$$

3. **界面法向通量连续（无界面源汇守恒）**：

$$
[A\nabla u \cdot \boldsymbol{\nu}]_\Sigma = \big(A^{(2)}\nabla u^{(2)}\big)\big|_\Sigma \cdot \boldsymbol{\nu} - \big(A^{(1)}\nabla u^{(1)}\big)\big|_\Sigma \cdot \boldsymbol{\nu} = 0 \quad \text{于 } \Sigma.
\tag{12.15}
$$

进一步，若两侧均为各向同性均匀介质 $A^{(1)} = a_1 I$，$A^{(2)} = a_2 I$（$a_1, a_2 > 0$ 且 $a_1 \neq a_2$），记界面某点处物理通量矢量 $\mathbf{J}^{(m)} = -a_m \nabla u^{(m)}$（$m=1,2$，设 $\mathbf{J}^{(m)} \neq \mathbf{0}$）与界面法向 $\boldsymbol{\nu}$ 的夹角为 $\theta_m \in [0, \pi/2]$，则通量流线跨过界面 $\Sigma$ 时发生**折角折射**，严格服从**正切型斯涅尔折射定律（Tangent Snell's Law of Conduction/Seepage）**：

$$
\frac{\tan\theta_1}{\tan\theta_2} = \frac{a_1}{a_2} !
\tag{12.16}
$$

> **【证明几何策略】** 为什么式 (12.14) 和式 (12.15) 会成双成对自动蹦出来？细品两者背后的分工：
> - **第一道锁 $[u]_\Sigma = 0$ 来自函数空间 $u \in H^1(\Omega)$ 的准入资格**！假如电势跨过 $\Sigma$ 出现断崖阶跃 $[u]_\Sigma \neq 0$，根据第 10 章 §10.2 的高维跨曲面跳跃求导公式，分布梯度 $\nabla u$ 会在界面上炸出一层奇异面偶极分布 $[u]_\Sigma \boldsymbol{\nu}\,\delta_\Sigma$，其平方积分是无穷大，当场被逐出有限能量空间 $H^1(\Omega)$！
> - **第二道锁 $[A\nabla u\cdot\boldsymbol{\nu}]_\Sigma = 0$ 来自骑跨界面的光滑检验探针 $v \in C_c^\infty(\Omega)$ 的虚功变分**！把测试函数的支集像一只扁平药盒（Pillbox）那样横跨在界面 $\Sigma$ 两侧，分片使用高斯散度定理，内部体积项各自平衡抵消后，残留在界面 $\Sigma$ 上的两侧外法向边界积分因为法向相反（$+\boldsymbol{\nu}$ 与 $-\boldsymbol{\nu}$）而面对面相减，直接逼出法向通量连续！

**证明**：
- **第一步（$u \in H^1(\Omega) \iff [u]_\Sigma = 0$）**：对任意分片光滑函数 $u$（$u^{(m)} \in C^1(\overline{\Omega}_m)$）及光滑检验向量场 $\boldsymbol{\Phi} \in C_c^\infty(\Omega; \mathbb{R}^n)$，在 $\Omega_1$ 与 $\Omega_2$ 上分别应用高斯散度定理（注意 $\Omega_1$ 在 $\Sigma$ 处外法向为 $+\boldsymbol{\nu}$，$\Omega_2$ 在 $\Sigma$ 处外法向为 $-\boldsymbol{\nu}$）：

$$
-\int_\Omega u\,\nabla\cdot\boldsymbol{\Phi}\,dx = \int_{\Omega_1} \nabla u^{(1)}\cdot\boldsymbol{\Phi}\,dx + \int_{\Omega_2} \nabla u^{(2)}\cdot\boldsymbol{\Phi}\,dx + \int_\Sigma \big(u^{(2)} - u^{(1)}\big)\boldsymbol{\Phi}\cdot\boldsymbol{\nu}\,dS.
$$

由弱导数定义，$u \in H^1(\Omega)$ 当且仅当上式右端对 $\boldsymbol{\Phi}$ 是 $L^2(\Omega;\mathbb{R}^n)$-有界线性泛函，即曲面奇异项恒为零：$\int_\Sigma [u]_\Sigma (\boldsymbol{\Phi}\cdot\boldsymbol{\nu})\,dS = 0$（$\forall \boldsymbol{\Phi} \in C_c^\infty$），这当且仅当 $[u]_\Sigma = 0$ 于 $\Sigma$ 上处处成立！
- **第二步（弱形式 (12.13) $\iff$ 内部方程 + 法向通量连续 (12.15)）**：设 $u \in H^1(\Omega)$ 且满足弱形式 (12.13)。
  1. 先取紧支于单侧子域内部的检验探针 $v \in C_c^\infty(\Omega_m) \subset H^1_0(\Omega)$（$m=1,2$），分部积分得 $\int_{\Omega_m} \big(-\nabla\cdot(A^{(m)}\nabla u^{(m)}) - f\big) v\,dx = 0$。由变分基本引理知 $-\nabla\cdot(A^{(m)}\nabla u^{(m)}) = f$ 在 $\Omega_m$ 内逐点成立。
  2. 再取任意支集可能横跨界面 $\Sigma$ 的检验函数 $v \in C_c^\infty(\Omega) \subset H^1_0(\Omega)$。将弱形式 (12.13) 左端拆成两块并在 $\Omega_1, \Omega_2$ 上分别执行高斯散度定理（因 $v|_{\partial\Omega} = 0$，外边界积分消失，仅剩内部界面 $\Sigma$ 的两侧贡献！）：

$$
\begin{aligned}
\int_\Omega f v\,dx &= \int_{\Omega_1} A^{(1)}\nabla u^{(1)}\cdot\nabla v\,dx + \int_{\Omega_2} A^{(2)}\nabla u^{(2)}\cdot\nabla v\,dx \\
&= -\int_{\Omega_1} \nabla\cdot(A^{(1)}\nabla u^{(1)}) v\,dx - \int_{\Omega_2} \nabla\cdot(A^{(2)}\nabla u^{(2)}) v\,dx \\
&\quad + \int_\Sigma \big(A^{(1)}\nabla u^{(1)}\cdot\boldsymbol{\nu}\big) v\,dS + \int_\Sigma \big(A^{(2)}\nabla u^{(2)}\cdot(-\boldsymbol{\nu})\big) v\,dS.
\end{aligned}
\tag{12.17}
$$

将第 1 点已证出的 $-\nabla\cdot(A^{(m)}\nabla u^{(m)}) = f$ 代入式 (12.17)，体积积分与左端 $\int_\Omega f v\,dx$ **分毫不差地完全抵消**，剩下纯粹的界面积分恒等式：

$$
\int_\Sigma \Big[\big(A^{(1)}\nabla u^{(1)} - A^{(2)}\nabla u^{(2)}\big)\cdot\boldsymbol{\nu}\Big] v\,dS = 0, \qquad \forall v \in C_c^\infty(\Omega).
$$

由于 $C_c^\infty(\Omega)$ 限制到内部超曲面 $\Sigma$ 上稠密，且被积括号项沿 $\Sigma$ 连续，立即推出式 (12.15)：$[A\nabla u\cdot\boldsymbol{\nu}]_\Sigma = 0$！反之，若条件 1、2、3 皆成立，对任意 $v \in C_c^\infty(\Omega)$ 逆向运行式 (12.17) 即得式 (12.13)，再由 $C_c^\infty(\Omega)$ 在 $H^1_0(\Omega)$ 中的稠密性对全体 $v \in H^1_0(\Omega)$ 成立。
- **第三步（推导正切型斯涅尔折射定律 (12.16)）**：在界面 $\Sigma$ 上任一点 $x_0$ 处，将梯度与通量正交分解为沿 $\Sigma$ 切空间 $T_{x_0}\Sigma$ 的切向分量与沿 $\boldsymbol{\nu}$ 的法向分量：$\nabla u^{(m)} = \nabla_\tau u^{(m)} + (\partial_{\boldsymbol{\nu}} u^{(m)})\boldsymbol{\nu}$。
  - 由界面电势连续 $u^{(1)}|_\Sigma = u^{(2)}|_\Sigma$，沿切超平面方向求导必相等：**切向梯度连续 $\nabla_\tau u^{(1)} = \nabla_\tau u^{(2)}$**，从而切向通量成正比：$\frac{\mathbf{J}_\tau^{(1)}}{a_1} = \frac{\mathbf{J}_\tau^{(2)}}{a_2}$；
  - 由界面法向通量连续 (12.15)：**法向梯度成反比 $a_1 \partial_{\boldsymbol{\nu}} u^{(1)} = a_2 \partial_{\boldsymbol{\nu}} u^{(2)}$**，即法向通量严格相等：$J_{\boldsymbol{\nu}}^{(1)} = J_{\boldsymbol{\nu}}^{(2)}$！

  当 $J_{\boldsymbol{\nu}}^{(1)} = J_{\boldsymbol{\nu}}^{(2)} \neq 0$ 时，通量矢量与界面法向夹角的正切值为 $\tan\theta_m = \frac{|\mathbf{J}_\tau^{(m)}|}{|J_{\boldsymbol{\nu}}^{(m)}|}$。两式相除，法向分量约去，当场涌现出美妙的折射公式：

$$
\frac{\tan\theta_1}{\tan\theta_2} = \frac{|\mathbf{J}_\tau^{(1)}|}{|\mathbf{J}_\tau^{(2)}|} = \frac{a_1 |\nabla_\tau u^{(1)}|}{a_2 |\nabla_\tau u^{(2)}|} = \frac{a_1}{a_2} ! \qquad \blacksquare
$$

![图 12.3：不连续复合介质内部界面的通量守恒盒与电流“斯涅尔折射定律”](./img/fig_12_3.png)

*图 12.3 散度型弱形式自动蕴含的自然界面跳跃定律与电流/渗流“斯涅尔折射”。(a) 支集横跨内部界面 $\Sigma$ 的光滑检验函数 $v \in C_c^\infty(\Omega)$ 将两侧子域的高斯散度边界项面对面耦合，无需人为附加缝合条件即导出法向通量连续 $[A\nabla u\cdot\boldsymbol{\nu}]_\Sigma = 0$；(b) 各向同性跳变界面（$a_2 / a_1 = 4$）两侧的精确矢量分解：切向梯度连续与法向通量守恒共同驱动流线在进入高导介质时按正切比定律 $\tan\theta_2 = (a_2/a_1)\tan\theta_1$ 急剧向界面切向偏折。*

> **【物理洞察：为什么电力线总是垂直射出良导体，而地下水在砂岩层里横向狂奔？】**
> 请将式 (12.16) 与第 3 章 §3.1 几何光学的斯涅尔定律 $n_1 \sin\theta_1 = n_2 \sin\theta_2$ 对照玩味：光学波前等相程由程函长度 $|\nabla S| = n(x)$ 控制（模长固定导致正弦比守恒），而稳态传导/渗流由法向通量守恒控制（法向分量固定导致**正切比**守恒）！
> 想象一股电流或地下水流从低导材料 $\Omega_1$（如页岩或空气绝缘层，$a_1 = 1$）以 $\theta_1 = 45^\circ$ 斜射入高导材料 $\Omega_2$（如高渗砂砾层或铜导体，$a_2 = 100$）：根据式 (12.16)，$\tan\theta_2 = \frac{a_2}{a_1}\tan\theta_1 = 100 \implies \theta_2 \approx 89.4^\circ$！**流线一旦踏入高导层，立刻贴着界面横向偏转近 $90^\circ$，顺着高导高速公路飞驰！** 反过来，如果观察流线从良导体 $\Omega_2$（$a_2 = 10^7$）穿出进入电介质 $\Omega_1$（$a_1 = 1$）：即便导体内部电流几乎平行于表面流动（如 $\theta_2 = 89^\circ$），穿出界面的折射角也只有 $\tan\theta_1 = 10^{-7}\tan 89^\circ \approx 5.7\times 10^{-6} \implies \theta_1 \approx 0^\circ$！这用一行变分公式彻底解释了电动力学中“静电平衡或微弱稳恒电流下，电介质一侧的电力线几乎严格垂直于良导体表面”的经典现象！

### 12.2.3 本质边界条件 vs 自然边界条件，以及有限元 Galerkin 正交投影原理

同样的分部积分逻辑搬到外边界 $\partial\Omega$ 上，立刻澄清了计算力学与偏微分方程中至关重要的二元分野——**本质边界条件（Essential Boundary Condition）**与**自然边界条件（Natural Boundary Condition）**：

设区域边界划分为两块不相交部分 $\partial\Omega = \overline{\Gamma_D} \cup \overline{\Gamma_N}$，在固定端 $\Gamma_D$ 给定电势/温度 $u = g_D$，而在自由交换端 $\Gamma_N$ 给定牛顿冷却/Robin 对流换热边界条件：

$$
A(x)\nabla u \cdot \boldsymbol{\nu} + \sigma(x) u = h(x) \qquad \text{于 } \Gamma_N
\tag{12.18}
$$

（当表面传热系数 $\sigma \equiv 0$ 时退化为纯 Neumann 通量边界 $A\nabla u\cdot\boldsymbol{\nu} = h$；此处外法向严格记为 $\boldsymbol{\nu}$）。我们在混合检验子空间 $V_{\Gamma_D} := \{v \in H^1(\Omega) : v|_{\Gamma_D} = 0\text{（迹意义下）}\}$ 上极小化包含边界换热能的总泛函

$$
\mathcal{E}_{\mathrm{mix}}[v] := \frac{1}{2}\int_\Omega A(x)\nabla v\cdot\nabla v\,dx + \frac{1}{2}\int_{\Gamma_N} \sigma(x) v^2\,dS - \int_\Omega f v\,dx - \int_{\Gamma_N} h v\,dS.
\tag{12.19}
$$

计算一阶变分 $\left.\frac{d}{dt}\right|_{t=0}\mathcal{E}_{\mathrm{mix}}[u + t\varphi] = 0$（$\forall \varphi \in V_{\Gamma_D}$），得到弱形式：

$$
\int_\Omega A(x)\nabla u\cdot\nabla\varphi\,dx + \int_{\Gamma_N} \sigma(x) u\varphi\,dS = \int_\Omega f\varphi\,dx + \int_{\Gamma_N} h\varphi\,dS.
\tag{12.20}
$$

**命题 12.2（本质条件与自然条件的变分不对称性及 Galerkin 最优逼近 Céa 引理）**
1. **本质 vs 自然**：Dirichlet 条件 $u|_{\Gamma_D} = g_D$ 涉及零阶迹，在 $H^1(\Omega)$ 中合法，故**必须硬性刻入容许函数空间 $V_{\Gamma_D}$ 的定义中**（称为本质边界条件）；而 Neumann/Robin 通量条件 (12.18) 涉及一阶法向导数，一般 $H^1(\Omega)$ 函数在边界上并无良好点态法向导数迹，故**无需也不应在函数空间中强加，而是当函数在 $\Gamma_N$ 上自由变分时由式 (12.20) 自动涌现**（称为自然边界条件，其原理与内部界面式 (12.15) 完全同源！）。
2. **（Ritz–Galerkin 正交投影与 Céa 引理）** 在对称一致椭圆弱形式 $B[u,v] = \langle F, v\rangle$（其中能量内积 $(u,v)_E := B[u,v]$ 满足 $\alpha\|v\|_V^2 \le \|v\|_E^2 \le M\|v\|_V^2$）中，任取有限维子空间 $V_h \subset V$（如分片线性有限元空间），离散变分问题

$$
\text{求 } u_h \in V_h, \quad \text{使得 } B[u_h, v_h] = \langle F, v_h\rangle, \quad \forall v_h \in V_h
\tag{12.21}
$$

存在唯一解 $u_h$。离散误差 $e_h := u - u_h$ 在能量内积下**严格正交于整个有限维子空间 $V_h$**（Galerkin 正交性 $B[u - u_h, v_h] = 0,\ \forall v_h \in V_h$），从而 $u_h$ 恰是真实解 $u$ 在 $V_h$ 上的**精确能量正交投影**：

$$
\|u - u_h\|_E = \min_{v_h \in V_h} \|u - v_h\|_E, \qquad \|u - u_h\|_V \le \sqrt{\frac{M}{\alpha}} \inf_{v_h \in V_h} \|u - v_h\|_V.
\tag{12.22}
$$

**证明**：第 1 条对式 (12.20) 分部积分即明。第 2 条中，将连续方程 $B[u, v_h] = \langle F, v_h\rangle$（因 $V_h \subset V$）减去离散方程 (12.21) 立得 Galerkin 正交性 $B[u - u_h, v_h] = 0$。对任意 $v_h \in V_h$，因 $u_h - v_h \in V_h$，由勾股定理（毕达哥拉斯恒等式）：

$$
\|u - v_h\|_E^2 = \|(u - u_h) + (u_h - v_h)\|_E^2 = \|u - u_h\|_E^2 + 2\underbrace{B[u - u_h, u_h - v_h]}_{=0} + \|u_h - v_h\|_E^2 \ge \|u - u_h\|_E^2!
$$

再结合范数等价 $\sqrt{\alpha}\|w\|_V \le \|w\|_E \le \sqrt{M}\|w\|_V$ 即得式 (12.22)。 $\blacksquare$

### 12.2.4 计算实验原理：100:1 极端跳变复合介质的分片线性（$P_1$）有限元求解

命题 12.1 与命题 12.2 直接揭示了为什么**有限元法（Finite Element Method, FEM）**统治了现代工程结构与地下渗流计算：假如使用传统有限差分法（FDM）在跨界面的笛卡尔网格上硬算二阶差商，一旦电导率发生 $100:1$ 跳变，普通中心差分在界面处会产生高达 $O(1)$ 的不收敛截断误差！而 $P_1$ 连续有限元空间

$$
V_h := \big\{v_h \in C^0(\overline{\Omega}) : \forall T \in \mathcal{T}_h,\ v_h|_T \in \mathbb{P}_1(T)\big\} \subset H^1(\Omega)
$$

天然满足跨单元边界连续（自动保证电势连续 $[u_h]_\Sigma = 0$！），同时允许分片常值梯度跨单元棱边自由跳变；只需让三角剖分网格 $\mathcal{T}_h$ 贴合材料分界面 $\Sigma$，并在每个单元 $T$ 上组装局部刚度矩阵

$$
K_{ab}^{(T)} = \int_T A(x)\nabla\phi_b(x)\cdot\nabla\phi_a(x)\,dx = |T|\, A|_T \nabla\phi_b \cdot \nabla\phi_a \quad (a,b \in \{0,1,2\}),
$$

全局组装稀疏对称正定矩阵 $K \mathbf{U} = \mathbf{F}$ 时，**一行特殊的界面缝合代码都不用写**，变分弱形式便自动在离散层面忠实再现法向通量守恒与电流斯涅尔折射！

下面给出与本章实验脚本 `sec12_02_checkerboard_interface_fem.py` 对应的自包含核心算法代码片段，求解单位正方形 $\Omega = [0,1]^2$ 上四象限 $100:1$ 棋盘格复合介质（左下与右上象限 $a_{\mathrm{high}} = 100$，左上与右下象限 $a_{\mathrm{low}} = 1$）在左右电极压差下的渗流/导电弱解：

```python
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

def solve_checkerboard_p1_fem(N=120, a_high=100.0, a_low=1.0):
    """在贴合 x=0.5, y=0.5 界面的三角网格上用 P1 有限元求解 -div(a(x) grad u) = 0"""
    assert N % 2 == 0, "网格剖分数 N 取偶数以精确贴合中心十字界面"
    x1d = np.linspace(0.0, 1.0, N + 1)
    X, Y = np.meshgrid(x1d, x1d, indexing="ij")
    coords = np.column_stack([X.ravel(), Y.ravel()])
    num_nodes = coords.shape[0]

    # 生成规则剖分单元（每个小方格切分为两个三角形，严格不跨过 x=0.5 或 y=0.5 界面）
    tris = []
    for i in range(N):
        for j in range(N):
            n00 = i * (N + 1) + j
            n10 = (i + 1) * (N + 1) + j
            n01 = i * (N + 1) + (j + 1)
            n11 = (i + 1) * (N + 1) + (j + 1)
            tris.append([n00, n10, n11])
            tris.append([n00, n11, n01])
    tris = np.array(tris, dtype=np.int32)

    # 计算每个三角形重心处的电导率（四象限 100:1 棋盘格）并向量化组装全局刚度矩阵
    p0, p1, p2 = coords[tris[:, 0]], coords[tris[:, 1]], coords[tris[:, 2]]
    centroids = (p0 + p1 + p2) / 3.0
    in_q1_or_q3 = ((centroids[:, 0] < 0.5) & (centroids[:, 1] < 0.5)) | (
        (centroids[:, 0] > 0.5) & (centroids[:, 1] > 0.5)
    )
    a_elem = np.where(in_q1_or_q3, a_high, a_low)

    # 重心坐标梯度: grad_phi = [y1-y2, x2-x1; ...] / (2 * |T|)
    e0, e1, e2 = p2 - p1, p0 - p2, p1 - p0
    area2 = e2[:, 0] * (-e1[:, 1]) - e2[:, 1] * (-e1[:, 0])  # 2 * |T| > 0
    grads = np.stack(
        [np.column_stack([-e[:, 1], e[:, 0]]) / area2[:, None] for e in (e0, e1, e2)],
        axis=1,
    )  # shape: (num_tris, 3, 2)

    K_local = (0.5 * area2 * a_elem)[:, None, None] * np.einsum("tik,tjk->tij", grads, grads)
    rows = np.repeat(tris, 3, axis=1).ravel()
    cols = np.tile(tris, (1, 3)).ravel()
    K = sp.csc_matrix((K_local.ravel(), (rows, cols)), shape=(num_nodes, num_nodes))

    # 边界条件: 左边界 x=0 电势 u=1，右边界 x=1 电势 u=0；上下边界 y=0,1 自然绝热通量为 0！
    tol = 1e-12
    left_nodes = np.where(coords[:, 0] < tol)[0]
    right_nodes = np.where(coords[:, 0] > 1.0 - tol)[0]
    dirichlet_nodes = np.concatenate([left_nodes, right_nodes])
    free_nodes = np.setdiff1d(np.arange(num_nodes), dirichlet_nodes)

    u = np.zeros(num_nodes)
    u[left_nodes] = 1.0
    rhs = -K[free_nodes, :][:, dirichlet_nodes] @ u[dirichlet_nodes]
    u[free_nodes] = spla.spsolve(K[free_nodes, :][:, free_nodes], rhs)
    flux_elem = -a_elem[:, None] * np.einsum("ti,tik->tk", u[tris], grads)
    return coords, tris, u, flux_elem, a_elem
```

细看上面第 42–49 行代码：上下边界 $y=0$ 与 $y=1$ 根本没有写任何特殊处理，因为自然绝热边界条件 $a(x)\nabla u\cdot\boldsymbol{\nu} = 0$ 在 $P_1$ 变分组装中**默认自动满足**；内部十字界面 $x=0.5, y=0.5$ 同样一行额外代码未写，但求解出的离散流线在跨过 $100:1$ 界面时精确呈现出近乎直角的斯涅尔折射，而四象限交汇中心 $(0.5, 0.5)$ 处则涌现出强奇异通量漏斗（这恰恰预示着下一章第 13 章 §13.3–§13.4 的深刻结论：四象限棋盘格弱解虽然因 De Giorgi–Nash–Moser 定理保持 $C^{0,\gamma}$ Hölder 连续，但其梯度在中心角点按 $r^{\gamma - 1}$ 无界发散，$\gamma$ 可随对比度增大而任意逼近 $0$！）。

![图 12.4：100:1 四象限棋盘格与随机夹杂复合介质渗流有限元模拟](./img/fig_12_4.png)

*图 12.4 极端电导率跳变（$100:1$）复合介质渗流弱解的 $P_1$ 有限元数值实验。(a) 四象限棋盘格介质中，等势线在十字界面处呈现尖锐折角，绝大部分通量经由中心交点 $(0.5,0.5)$ 形成强奇异汇流漏斗；(b) 跨竖直界面流线折射局部放大及逼近十字中心时梯度奇异性 $|\nabla u_h| \sim r^{-0.873}$ 的双对数标度验证；(c) 含随机取向高导纤维夹杂的复合基体中自发涌现的搭桥渗流网络。*

---

## 12.3 当风吹破对称性：对流扩散方程、Lax–Milgram 定理与 Gårding 能量修正

### 12.3.1 非保守旋风输运腔：为什么加入风场后势能泛函彻底消失？

在 §12.1–§12.2 中，无论是静电场还是稳态热传导，其本构矩阵 $A(x)$ 都是对称的（微观上源于非平衡热力学的 Onsager 倒易关系）。对称性赋予了系统珍贵的**变分结构**——求解偏微分方程等价于在无穷维能量山谷里寻找最低谷底。

然而，大自然远非总是静止与可逆的。想象一座通风化学反应腔或大气边界层烟羽扩散场 $\Omega \subset \mathbb{R}^n$：浓度为 $u(x)$ 的示踪溶质一方面受分子或湍流扩散张量 $A(x)$ 向四周抹平（扩散通量 $-A(x)\nabla u$），另一方面被背景速度场（风场）$\mathbf{b}(x) = (b_1(x),\dots,b_n(x))^\top$ 裹挟向前输运，同时还在局部经历速率为 $c(x)u$ 的一级化学消耗或增殖反应。稳态物质平衡给出经典的**二阶对流-扩散-反应方程（Advection–Diffusion–Reaction Equation）**：

$$
\left\{
\begin{aligned}
Lu := -\nabla\cdot\big(A(x)\nabla u\big) + \mathbf{b}(x)\cdot\nabla u + c(x) u &= f \quad && \text{于 } \Omega, \\
u &= 0 \quad && \text{于 } \partial\Omega.
\end{aligned}
\right.
\tag{12.23}
$$

（注：若从守恒律 $\nabla\cdot(\mathbf{b} u - A\nabla u) + c_0 u = f$ 出发，展开散度项亦归结为式 (12.23)，只需令有效反应系数 $c = c_0 + \nabla\cdot\mathbf{b}$；即使 $\mathbf{b}$ 仅属于 $L^\infty$，散度型平流项 $\nabla\cdot(\mathbf{b}u)$ 在弱形式下同样只需将导数分部移给检验函数 $-\int_\Omega u\,\mathbf{b}\cdot\nabla v\,dx$。）

对式 (12.23) 两端乘检验函数 $v \in H^1_0(\Omega)$ 并对二阶主部执行分部积分，我们得到双线性形式 $B: H^1_0(\Omega) \times H^1_0(\Omega) \to \mathbb{R}$：

$$
B[u, v] := \int_\Omega A(x)\nabla u\cdot\nabla v\,dx + \int_\Omega \big(\mathbf{b}(x)\cdot\nabla u\big) v\,dx + \int_\Omega c(x) u v\,dx = \langle f, v\rangle.
\tag{12.24}
$$

此时，一个根本性的几何剧变发生了：**当风场 $\mathbf{b}(x) \not\equiv \mathbf{0}$ 时，双线性形式 $B[u,v]$ 彻底丧失了对称性（$B[u,v] \neq B[v,u]$）！**

为了看清风场是如何撕裂对称性的，不妨考察最典型也最纯粹的物理情形：腔内吹拂着一股**不可压缩旋涡风场**（$\nabla\cdot\mathbf{b} = 0$，例如腔体中心的回流涡旋）。对平流双线性项 $B_{\mathrm{adv}}[u,v] := \int_\Omega (\mathbf{b}\cdot\nabla u) v\,dx$（$u, v \in H^1_0(\Omega)$）利用恒等式 $\nabla\cdot(\mathbf{b} u v) = (\nabla\cdot\mathbf{b})u v + (\mathbf{b}\cdot\nabla u)v + u(\mathbf{b}\cdot\nabla v)$ 积分：

$$
\int_\Omega (\mathbf{b}\cdot\nabla u) v\,dx = \underbrace{\int_{\partial\Omega} (\mathbf{b}\cdot\boldsymbol{\nu}) u v\,dS}_{=0} - \underbrace{\int_\Omega (\nabla\cdot\mathbf{b}) u v\,dx}_{=0} - \int_\Omega u (\mathbf{b}\cdot\nabla v)\,dx = -B_{\mathrm{adv}}[v, u] !
\tag{12.25}
$$

惊人的一幕出现了：不可压缩对流算子在 $H^1_0(\Omega)$ 上竟然是**纯反对称（Skew-Symmetric）**的！这意味着以下两条深远的物理-几何推论：
1. **不存在任何待极小化的标量势能泛函**：假设存在某个二阶可微泛函 $J: H^1_0(\Omega) \to \mathbb{R}$，使得其一阶变分恰好给出 $DJ[u](v) = B[u,v] - \langle f, v\rangle$。那么对任意方向 $v, w \in H^1_0(\Omega)$，求二阶混合方向导数 $\left.\frac{\partial^2}{\partial s\partial t}\right|_{s=t=0} J[u + tv + sw]$，由微积分混合偏导交换对称性必有 $B[w, v] = B[v, w]$！这与反对称性 $B_{\mathrm{adv}}[w,v] = -B_{\mathrm{adv}}[v,w] \neq B_{\mathrm{adv}}[w,v]$ 绝对不相容！物理上，旋转风场就像经典力学中的非保守环流力（$\operatorname{curl}\mathbf{F} \neq \mathbf{0}$）或磁场洛伦兹力：推动状态在无穷维构型空间绕闭合圈一周做功不为零，因而**根本没有标量势能地形图可画**，§12.1 的变分极小化直接法在此完全失灵！
2. **反对称风场既不生产能量也不耗散能量**：在式 (12.25) 中令 $v = u$，立即得出 $B_{\mathrm{adv}}[u,u] = -B_{\mathrm{adv}}[u,u] \implies \int_\Omega (\mathbf{b}\cdot\nabla u) u\,dx = 0$！不可压缩旋风只负责在空间中搬运与旋转浓度等值面，而将全部能量耗散的重担留给了对称扩散项 $\int_\Omega A\nabla u\cdot\nabla u\,dx$！

### 12.3.2 Lax–Milgram 斜投影定理的透明几何证明

既然没有势能碗底可以寻找，我们凭什么断言非对称弱方程 $B[u,v] = \langle f, v\rangle$ 依然存在唯一解？1954 年，彼得·拉克斯（Peter Lax）与亚瑟·米尔格拉姆（Arthur Milgram）给出了绕开势能泛函、直击线性算子几何心脏的经典定理：只要非对称反对称部分没有压垮对角线上的**强制性（Coercivity）**，算子在 Hilbert 空间中就必然是一个**闭值域且无正交死角的满射同构**！

**定理 12.3（Lax–Milgram 定理）** 设 $(H, (\cdot,\cdot)_H)$ 为实 Hilbert 空间（诱导范数 $\|\cdot\|_H = \sqrt{(\cdot,\cdot)_H}$），$B: H \times H \to \mathbb{R}$ 为（**未必对称**的）双线性形式。若存在常数 $M > 0$ 与 $\alpha > 0$，使得对一切 $u, v \in H$ 同时满足：
1. **有界性（连续性）**：

$$
|B[u, v]| \le M \|u\|_H \|v\|_H;
\tag{12.26}
$$

2. **强制性（椭圆正定性）**：

$$
B[u, u] \ge \alpha \|u\|_H^2;
\tag{12.27}
$$

则对对偶空间 $H^*$ 中的**任意**连续线性泛函 $F \in H^*$，变分方程

$$
B[u, v] = \langle F, v\rangle_{H^*, H}, \qquad \forall v \in H
\tag{12.28}
$$

在 $H$ 中存在**唯一解** $u \in H$，且满足先验稳定性估计：

$$
\|u\|_H \le \frac{1}{\alpha} \|F\|_{H^*}.
\tag{12.29}
$$

> **【证明几何策略】** 许多传统讲义喜欢用 Banach 压缩映射不动点来证 Lax–Milgram 定理，虽然可行却掩盖了最美妙的几何直觉。让我们用最纯粹的 Hilbert 空间正交分解语言三步看穿它：
> 第一步，借助 **Riesz 表示定理**这本“泛函 $\leftrightarrow$ 向量翻译词典”，把抽象双线性型 $B[u,v]$ 翻译成一个有界线性算子 $L: H \to H$，即 $(Lu, v)_H = B[u,v]$；方程 (12.28) 瞬间变成再熟悉不过的线性方程 $Lu = \tilde{f}$！
> 第二步，强制性 $(Lu, u)_H \ge \alpha\|u\|_H^2$ 在几何上意味着：**算子 $L$ 把任何非零向量 $u$ 映射出去后，$Lu$ 与原向量 $u$ 的夹角余弦严格大于正数 $\alpha/M > 0$（绝不可能转过 $90^\circ$ 变成垂直！）**。这立刻带来双喜临门：不仅长度至少放大 $\alpha$ 倍（$\|Lu\|_H \ge \alpha\|u\|_H \implies$ 单射且逆有界），而且柯西列被原原本本拉回柯西列，迫使值域子空间 $\operatorname{Ran}(L) \subset H$ **严格封闭**！
> 第三步，既然值域 $\operatorname{Ran}(L)$ 是闭子空间，若它没填满整个空间 $H$，外面就一定站着一个非零垂直法向量 $z \in \operatorname{Ran}(L)^\perp$（与所有 $Lu$ 垂直）。但只要令 $u = z$，算子却不肯把 $Lz$ 转到与 $z$ 垂直（$(Lz, z)_H \ge \alpha\|z\|_H^2 > 0$）！矛盾当场粉碎一切未覆盖死角，$\operatorname{Ran}(L) = H$！

**证明**：
- **第一步（Riesz 算子化）**：固定任意 $u \in H$，映射 $v \mapsto B[u, v]$ 由条件 (12.26) 是 $H$ 上的有界线性泛函，且泛函范数 $\le M\|u\|_H$。由 Hilbert 空间的 Riesz 表示定理，存在唯一的向量（记作 $Lu \in H$），使得

$$
(Lu, v)_H = B[u, v], \qquad \forall v \in H, \quad \text{且 } \|Lu\|_H \le M\|u\|_H.
$$

由 $B$ 对第一个变量的线性性及表示唯一性知 $L: H \to H$ 是有界线性算子。同理，对右端 $F \in H^*$，存在唯一的代表元 $\tilde{f} \in H$ 使 $\langle F, v\rangle_{H^*, H} = (\tilde{f}, v)_H$（$\forall v \in H$）且 $\|\tilde{f}\|_H = \|F\|_{H^*}$。于是变分问题 (12.28) 完全等价于求解算子方程 **$Lu = \tilde{f}$**。
- **第二步（单射性、稳定性与值域闭性）**：对任意 $u \in H$，联立强制性 (12.27) 与 Cauchy–Schwarz 不等式：

$$
\alpha \|u\|_H^2 \le B[u, u] = (Lu, u)_H \le \|Lu\|_H \|u\|_H.
$$

两边约去 $\|u\|_H$（$u=0$ 时平凡成立），得到算子下界不等式：

$$
\|Lu\|_H \ge \alpha \|u\|_H, \qquad \forall u \in H.
\tag{12.30}
$$

式 (12.30) 立即蕴含：（a）若 $Lu = 0$ 则 $u = 0$，即 **$L$ 是单射**（至多一解），且若有解 $Lu = \tilde{f}$ 则 $\|u\|_H \le \frac{1}{\alpha}\|\tilde{f}\|_H = \frac{1}{\alpha}\|F\|_{H^*}$；（b）**值域 $\operatorname{Ran}(L) := L(H)$ 是 $H$ 的闭线性子空间**！事实上，设点列 $\{y_k\} \subset \operatorname{Ran}(L)$（其中 $y_k = Lu_k$）在 $H$ 中强收敛 $y_k \to y \in H$。由式 (12.30) 得 $\|u_k - u_m\|_H \le \frac{1}{\alpha}\|y_k - y_m\|_H \to 0$（$k, m \to \infty$），故 $\{u_k\}$ 是完备空间 $H$ 中的 Cauchy 列，必收敛于某点 $u \in H$。再由 $L$ 连续知 $Lu = \lim_{k\to\infty} Lu_k = y$，故 $y \in \operatorname{Ran}(L)$，值域严格封闭！
- **第三步（正交补归零证满射）**：因为 $\operatorname{Ran}(L)$ 是 Hilbert 空间 $H$ 的闭线性子空间，正交投影分解给出 $H = \operatorname{Ran}(L) \oplus \operatorname{Ran}(L)^\perp$。任取正交补中的向量 $z \in \operatorname{Ran}(L)^\perp$，按定义对**一切** $u \in H$ 皆有 $(Lu, z)_H = 0$。特别地，**选取测试元 $u = z$**，利用强制性 (12.27) 得：

$$
\alpha \|z\|_H^2 \le B[z, z] = (Lz, z)_H = 0 \implies \|z\|_H = 0 \implies z = 0 !
$$

因此 $\operatorname{Ran}(L)^\perp = \{0\}$，即 $\operatorname{Ran}(L) = H$！算子 $L: H \to H$ 是双射同构，对任意 $\tilde{f} \in H$ 皆存在唯一解 $u = L^{-1}\tilde{f}$。 $\blacksquare$

> **【几何透视：非对称 Galerkin 斜投影与高 Péclet 数边界层震荡危机】**
> 当我们在有限维子空间 $V_h \subset H$ 上离散求解非对称变分问题 $B[u_h, v_h] = \langle F, v_h\rangle$（$\forall v_h \in V_h$）时，Galerkin 正交性 $B[u - u_h, v_h] = 0$ 依然成立，但因为 $B$ 不再对称，这种“$B$-正交”不再是垂直投影，而是沿着受风场扭曲的角度做**斜投影（Oblique Projection）**！对任意试探逼近元 $v_h \in V_h$，一行代数便给出**非对称版 Céa 引理**：
> $$\alpha \|u - u_h\|_H^2 \le B[u - u_h, u - u_h] = B[u - u_h, u - v_h] + \underbrace{B[u - u_h, v_h - u_h]}_{=0} \le M \|u - u_h\|_H \|u - v_h\|_H \implies \|u - u_h\|_H \le \frac{M}{\alpha}\inf_{v_h \in V_h}\|u - v_h\|_H !$$
> 请盯紧前面冒出来的几何放大因子 **$\frac{M}{\alpha}$**（对比对称情形式 (12.22) 的 $\sqrt{M/\alpha}$）：在强风弱扩散腔体中（设扩散率 $\theta \ll 1$，风速 $|\mathbf{b}| \sim O(1)$，无量纲 **Péclet 数** $\mathrm{Pe} := \frac{|\mathbf{b}| L}{\theta} \gg 1$），有界常数 $M \sim |\mathbf{b}|$，而强制常数 $\alpha \sim \theta$，导致斜投影失真比 $\frac{M}{\alpha} \sim \mathrm{Pe} \gg 1$ 急剧恶化！
> 在一维模型 $-\varepsilon u'' + u' = 1$（$x \in (0,1),\ u(0)=u(1)=0,\ \varepsilon = \mathrm{Pe}^{-1} \ll 1$）中，精确解 $u(x) = x - \frac{e^{x/\varepsilon} - 1}{e^{1/\varepsilon} - 1}$ 在内部几乎是斜直线 $u \approx x$，唯独在下游出口 $x=1$ 附近厚度仅 $\delta \sim \varepsilon$ 的**指数边界层（Outflow Boundary Layer）**内垂直跌落归零！若有限元网格尺寸 $h > 2\varepsilon$（网格局部 Péclet 数 $\mathrm{Pe}_h = \frac{h}{2\varepsilon} > 1$）未能分辨该薄层，高度倾斜的 Galerkin 斜投影就会把边界层误差散射成贯穿全场的剧烈锯齿伪振荡——这正是计算流体力学引入流线迎风 Petrov–Galerkin（SUPG）稳定化方法的几何根源！

![图 12.5：对称正交投影 vs 非对称风场扭曲下的 Lax–Milgram 斜投影几何](./img/fig_12_5.png)

*图 12.5：非对称风场扭曲下的 Lax–Milgram 斜投影几何与高 Péclet 数边界层现象。(a) 反对称平流项破坏标量势能后，Galerkin 解从能量正交投影退变为受强制锥 $\cos\vartheta \ge \alpha/M$ 约束的斜投影；(b) 在强对流弱扩散（$\mathrm{Pe}=50$）下，解在下游出口处形成极薄指数边界层，粗网格（$\mathrm{Pe}_h > 1$）下大倾角斜投影将未分辨边界层误差放大为全场奇偶伪振荡，而 SUPG 流线迎风修正精确恢复单调无振荡节点解。*

### 12.3.3 当风场可压缩或存在放热反应：Gårding 能量不等式

现在让我们考察一般情形：假如风场 $\mathbf{b} \in L^\infty(\Omega;\mathbb{R}^n)$ 并不可压缩（甚至连弱散度 $\nabla\cdot\mathbf{b}$ 都不存在，风向在空间中粗糙乱变！），或者零阶项 $c \in L^\infty(\Omega)$ 取负值（例如裂变反应堆中子增殖 $-\Delta u - \kappa u = f$ 或声学亥姆霍兹腔 $-\Delta u - \omega^2 u = f$），此时双线性型 (12.24) 直接代 $v = u$ **完全可能小于零**（例如当 $\kappa = \lambda_1$ 踩中第一特征值时 $B[\phi_1, \phi_1] = 0$！），Lax–Milgram 定理的严格强制条件 (12.27) 正面失效！

面对这一危机，瑞典数学家拉斯·戈尔丁（Lars Gårding，1953）洞察到了椭圆算子中“高阶导数统治低阶导数”的标度法则：在高频尺度 $|\xi| \gg 1$ 上，二阶扩散项 $\theta |\xi|^2$ 永远以压倒性优势秒杀一阶对流项 $|\mathbf{b}||\xi|$ 与零阶项 $|c|$！换言之，对流项与负反应项最多只能在大尺度（低频 $L^2$ 范数）上捣乱；**只要补上一块足够大的零阶质量底座 $\mu \|u\|_{L^2}^2$，完整的 $H^1$ 强制性必将失而复得！**

**定理 12.4（二阶椭圆算子的 Gårding 能量不等式）** 设开集 $\Omega \subset \mathbb{R}^n$ 上矩阵 $A \in L^\infty(\Omega; \mathbb{R}^{n\times n})$ 满足一致椭圆条件 (12.7)，对流场 $\mathbf{b} \in L^\infty(\Omega; \mathbb{R}^n)$，零阶系数 $c \in L^\infty(\Omega)$。记式 (12.24) 定义的双线性形式为 $B[u,v]$（定义域可取整个 $H^1(\Omega)$）。则存在显式正常数 $\alpha = \frac{\theta}{2} > 0$ 与非负平移阈值

$$
\mu := \frac{\theta}{2} + \frac{\|\mathbf{b}\|_{L^\infty(\Omega)}^2}{2\theta} + \|c_-\|_{L^\infty(\Omega)} \ge 0 \qquad \big(\text{其中 } c_-(x) := \max\{-c(x), 0\}\big),
\tag{12.31}
$$

使得对**一切** $u \in H^1(\Omega)$（特别地对一切 $u \in H^1_0(\Omega)$）恒成立 **Gårding 不等式**：

$$
B[u, u] + \mu \|u\|_{L^2(\Omega)}^2 \ge \frac{\theta}{2}\|u\|_{H^1(\Omega)}^2 !
\tag{12.32}
$$

从而，对一切位移参数 $\gamma \ge \mu$ 及任意 $f \in H^{-1}(\Omega)$，平移边值问题 $Lu + \gamma u = f$（$u \in H^1_0(\Omega)$）皆存在唯一弱解！

**证明**：任取 $u \in H^1(\Omega)$。首先由一致椭圆性 (12.7)，主部贡献满足

$$
\int_\Omega A(x)\nabla u\cdot\nabla u\,dx \ge \theta \|\nabla u\|_{L^2(\Omega)}^2.
$$

其次，利用带自由小参数 $\varepsilon > 0$ 的 Cauchy 不等式（即量纲分离利器 $ab \le \varepsilon a^2 + \frac{1}{4\varepsilon}b^2$）拆解对流交叉项：

$$
\left|\int_\Omega \big(\mathbf{b}(x)\cdot\nabla u\big) u\,dx\right| \le \|\mathbf{b}\|_{L^\infty(\Omega)} \int_\Omega |\nabla u|\,|u|\,dx \le \|\mathbf{b}\|_{L^\infty(\Omega)}\left(\varepsilon \|\nabla u\|_{L^2(\Omega)}^2 + \frac{1}{4\varepsilon}\|u\|_{L^2(\Omega)}^2\right).
$$

为了不伤及二阶主部的一半元气，精准选取 $\varepsilon > 0$ 使 $\|\mathbf{b}\|_{L^\infty}\varepsilon = \frac{\theta}{2}$（若 $\|\mathbf{b}\|_{L^\infty} = 0$ 则对流项本身为零），此时 $\frac{\|\mathbf{b}\|_{L^\infty}}{4\varepsilon} = \frac{\|\mathbf{b}\|_{L^\infty}^2}{2\theta}$！再注意到零阶项下界 $\int_\Omega c(x) u^2\,dx \ge -\|c_-\|_{L^\infty(\Omega)}\|u\|_{L^2(\Omega)}^2$，三式相加立得：

$$
\begin{aligned}
B[u, u] &\ge \theta \|\nabla u\|_{L^2}^2 - \left(\frac{\theta}{2}\|\nabla u\|_{L^2}^2 + \frac{\|\mathbf{b}\|_{L^\infty}^2}{2\theta}\|u\|_{L^2}^2\right) - \|c_-\|_{L^\infty}\|u\|_{L^2}^2 \\
&= \frac{\theta}{2}\Big(\|\nabla u\|_{L^2}^2 + \|u\|_{L^2}^2\Big) - \left(\frac{\theta}{2} + \frac{\|\mathbf{b}\|_{L^\infty}^2}{2\theta} + \|c_-\|_{L^\infty}\right)\|u\|_{L^2}^2 \\
&= \frac{\theta}{2}\|u\|_{H^1(\Omega)}^2 - \mu \|u\|_{L^2(\Omega)}^2.
\end{aligned}
$$

移项即得式 (12.32)。当 $\gamma \ge \mu$ 时，平移双线性形式 $B_\gamma[u, v] := B[u, v] + \gamma(u, v)_{L^2}$ 在 $H^1_0(\Omega)$ 上显然有界且严格强制（$B_\gamma[u,u] \ge \frac{\theta}{2}\|u\|_{H^1}^2$），直接调用定理 12.3（Lax–Milgram）即证存在唯一性！ $\blacksquare$

> **【物理洞察：Gårding 位移参数 $\mu$ 在时间演化中的真实面目】**
> 许多读者初见式 (12.32) 会觉得人为加上 $\mu\|u\|_{L^2}^2$ 像是一种“数学作弊”——毕竟原稳态方程并没有 $+\mu u$ 这一项！但在抛物演化方程 $\partial_t U + LU = 0$（如含增殖反应的扩散过程）中，做指数振幅换元 $U(x,t) = e^{\mu t} w(x,t)$，你会惊喜地发现 $w$ 精确满足平移方程 $\partial_t w + (L + \mu I)w = 0$！此时 Gårding 不等式 $\frac{1}{2}\frac{d}{dt}\|w\|_{L^2}^2 = -B_\mu[w,w] \le -\frac{\theta}{2}\|w\|_{H^1}^2 \le 0$ 告诉我们一个无比硬核的物理事实：**哪怕可压缩汇聚风场与放热链式反应试图引爆系统，其总能量增长率也绝不可能超过指数率 $e^{\mu t}$（不会在有限时间内超指数失控！），而且高频毛刺依然被二阶扩散瞬间磨平！**

---

## 12.4 共振边缘的几何判据：Fredholm 择一性与线性弹性力学 Korn 不等式

### 12.4.1 紧预解扰动与 Fredholm 择一性：受迫共振的正交铁律

现在我们必须直面未加平移的原方程 $Lu = f$（即式 (12.23)，$\gamma = 0$）！当 $\mu > 0$ 时，原算子 $L$ 可能正好踩在**共振频率（特征值）**的刀刃上。为了在不加人为平移的前提下彻底查清 $Lu = f$ 何时有解、何时无解，我们将定理 12.4（Gårding 能量平移）与第 11 章 §11.4 的 **Rellich–Kondrachov 紧嵌入定理**珠联璧合，把无穷维偏微分方程一举化归为 **Riesz–Fredholm 紧算子扰动标准型**！

设 $\Omega \subset \mathbb{R}^n$ 为**有界**开集（注意：有界性对紧嵌入生死攸关！）。记平移算子 $L_\mu := L + \mu I : H^1_0(\Omega) \to H^{-1}(\Omega)$。由定理 12.4，预解逆算子 $L_\mu^{-1} : H^{-1}(\Omega) \to H^1_0(\Omega)$ 是连续线性双射同构。

现在考察任意源项 $f \in L^2(\Omega)$（一般 $f \in H^{-1}(\Omega)$ 只需令 $u = L_\mu^{-1}f + \tilde{u}$ 先扣去已知特解，即可将右端光滑化归结为 $L^2(\Omega)$ 源项！）。原弱方程 $Lu = f$ 等价于

$$
(L_\mu - \mu I) u = f \iff u - \mu L_\mu^{-1} u = L_\mu^{-1} f !
\tag{12.33}
$$

让我们追踪算子 $K := \mu\,\iota \circ L_\mu^{-1} \circ \mathcal{J} : L^2(\Omega) \to L^2(\Omega)$ 的映射链条（其中 $\mathcal{J}: L^2(\Omega) \hookrightarrow H^{-1}(\Omega)$ 是自然连续嵌入，$\iota: H^1_0(\Omega) \Subset L^2(\Omega)$ 是包含映射）：

$$
L^2(\Omega) \xrightarrow[\text{连续}]{\mathcal{J}} H^{-1}(\Omega) \xrightarrow[\text{同构}]{L_\mu^{-1}} H^1_0(\Omega) \xrightarrow[\text{紧嵌入！}]{\iota\ (\text{Rellich})} L^2(\Omega) !
\tag{12.34}
$$

由于有界算子与紧算子的复合必为紧算子，式 (12.34) 宣告：**$K: L^2(\Omega) \to L^2(\Omega)$ 是一个不折不扣的紧线性算子（Compact Operator）**！它把粗糙的 $L^2$ 单位球一口气平滑提升进 $H^1_0(\Omega)$ 的有界球，再借 Rellich–Kondrachov 定理压缩成 $L^2(\Omega)$ 中的列紧集！同时，与双线性型 $B[u,v]$ 互为转置的**形式伴随算子（Formal Adjoint Operator）** $L^*$ 定义为满足 $B^*[v, u] := B[u, v]$（$\forall u, v \in H^1_0(\Omega)$）的弱算子：

$$
L^* v := -\nabla\cdot\big(A(x)^\top \nabla v\big) - \nabla\cdot\big(\mathbf{b}(x) v\big) + c(x) v
\tag{12.35}
$$

（请留意这极富物理意味的符号翻转：伴随方程中风场的方向正好逆转成了 $-\mathbf{b}(x)$——正向方程顺风往下游吹送污染物，而伴随方程逆风往上游追溯污染源的敏感度区域！）。很容易验证 $(I - K)$ 在 $L^2(\Omega)$ 内积下的 Hilbert 伴随算子恰为 $I - K^*$，其中 $K^* = \mu\,\iota \circ (L_\mu^*)^{-1} \circ \mathcal{J}$！

直接援引泛函分析中的 **Riesz–Schauder–Fredholm 紧扰动定理**（指标为零：$\dim\ker(I-K) = \dim\ker(I-K^*) < \infty$，且 $\operatorname{Ran}(I-K) = \ker(I-K^*)^\perp$ 严格闭！），我们立即斩获椭圆偏微分方程理论的定海神针：

**定理 12.5（散度型椭圆边值问题的 Fredholm 择一性定理）** 设 $\Omega \subset \mathbb{R}^n$ 为有界开集，系数 $A, \mathbf{b}, c \in L^\infty(\Omega)$ 且 $A$ 满足一致椭圆条件 (12.7)。对于齐次 Dirichlet 边值问题 $Lu = f$（$u \in H^1_0(\Omega)$）及其伴随问题 $L^* v = g$（$v \in H^1_0(\Omega)$），**必有且仅有以下两种互斥几何图景之一成立**：

1. **【第一择一：非共振双射态】** 齐次方程 $Lu = 0$ 在 $H^1_0(\Omega)$ 中仅有零解 $u = 0$（等价地，伴随齐次方程 $L^* v = 0$ 仅有零解 $v = 0$）。此时，算子 $L: H^1_0(\Omega) \to H^{-1}(\Omega)$ 与 $L^*: H^1_0(\Omega) \to H^{-1}(\Omega)$ 皆为**连续线性双射同构**：对**任意**源项 $f \in H^{-1}(\Omega)$，方程 $Lu = f$ 存在唯一弱解 $u \in H^1_0(\Omega)$，且满足一致稳定性估计 $\|u\|_{H^1_0(\Omega)} \le C \|f\|_{H^{-1}(\Omega)}$。
2. **【第二择一：共振正交约束态】** 齐次方程 $Lu = 0$ 在 $H^1_0(\Omega)$ 中存在非零自由驻波解。此时，正向零空间 $\mathcal{N}(L) := \ker(L) \subset H^1_0(\Omega)$ 与伴随零空间 $\mathcal{N}(L^*) := \ker(L^*) \subset H^1_0(\Omega)$ 具有**完全相同的有限维数**

$$
1 \le d := \dim \mathcal{N}(L) = \dim \mathcal{N}(L^*) < \infty;
$$

并且对于给定的源项 $f \in H^{-1}(\Omega)$，非齐次方程 $Lu = f$ 在 $H^1_0(\Omega)$ 中**存在弱解的充分必要条件**是外源 $f$ 与全体伴随驻波模态严格正交：

$$
\langle f, \psi\rangle_{H^{-1}, H^1_0} = 0, \qquad \forall \psi \in \mathcal{N}(L^*) !
\tag{12.36}
$$

当相容性正交条件 (12.36) 满足时，解集非空但不唯一，全体弱解构成 $d$ 维仿射流形 $u_{\mathrm{p}} + \mathcal{N}(L)$（其中 $u_{\mathrm{p}}$ 为任一特解）。

> **【物理洞察：为什么在共振腔里推秋千必须“正负做功相抵”才有稳态？】**
> 想象第 9 章 §9.1 的声学谐振腔或固定边鼓面，在某阶固有共振本征值 $\lambda_k$ 处受简谐声源 $f(x)\cos(\omega_k t)$ 持续驱动，分离时间变量后振幅满足共振亥姆霍兹方程 $(-\Delta - \lambda_k) u = f$（自伴情形 $L^* = L$，零空间由第 $k$ 阶克拉尼驻波模态 $\phi_k$ 张成）。
> 假如外力分布 $f(x)$ 与本征驻波 $\phi_k(x)$ 的空间重叠积分 $\int_\Omega f(x)\phi_k(x)\,dx \neq 0$，这意味着外力在每一个振动周期都在朝这阶无阻尼固有模态**持续注入净正功**！在真实时间动力学 $\partial_t^2 U - \Delta U = f(x)\cos(\sqrt{\lambda_k} t)$ 中，该模态的振幅将按长期共振项 $t\sin(\sqrt{\lambda_k}t)\phi_k(x)$ 无界线性增长，直到震碎玻璃杯——**系统永远达不到有限振幅的稳态平衡**（椭圆稳态方程无解）！唯有当外力在波峰区向上的推力与在波谷区向上的推力精确正负抵消（$\int_\Omega f\phi_k\,dx = 0$，不做净功！）时，共振模态才不会被吹爆，腔体顺利建立稳态声场，且允许叠加任意振幅的自由驻波 $c\phi_k$！

定理 12.5 第二择一最经典、最频繁出没的试金石，莫过于全绝热边界下的**纯 Neumann 传导/泊松问题**：

**推论 12.1（纯 Neumann 边值问题的总通量守恒相容性与商空间适定性）** 设 $\Omega \subset \mathbb{R}^n$ 为有界**连通** Lipschitz 开集，对称矩阵 $A \in L^\infty(\Omega; \mathbb{R}^{n\times n}_{\mathrm{sym}})$ 满足一致椭圆条件 (12.7)，内部热源 $f \in L^2(\Omega)$，边界热通量 $g \in L^2(\partial\Omega)$。考察纯 Neumann 边值问题

$$
\left\{
\begin{aligned}
-\nabla\cdot\big(A(x)\nabla u\big) &= f \quad && \text{于 } \Omega, \\
A(x)\nabla u \cdot \boldsymbol{\nu} &= g \quad && \text{于 } \partial\Omega,
\end{aligned}
\right.
\tag{12.37}
$$

其全空间弱形式为：求 $u \in H^1(\Omega)$，使得对一切 $v \in H^1(\Omega)$ 恒有

$$
\int_\Omega A(x)\nabla u\cdot\nabla v\,dx = \int_\Omega f v\,dx + \int_{\partial\Omega} g v\,dS.
\tag{12.38}
$$

则式 (12.38) 存在弱解 $u \in H^1(\Omega)$ 的**充分必要条件**是体热源与边界流入热通量满足**全局能量收支平衡**：

$$
\int_\Omega f(x)\,dx + \int_{\partial\Omega} g(x)\,dS = 0 !
\tag{12.39}
$$

当式 (12.39) 成立时，全体弱解相差任意加性常数 $u + C$（$C \in \mathbb{R}$）；特别地，在**零均值正交补子空间** $H^1_\diamond(\Omega) := \left\{v \in H^1(\Omega) : \int_\Omega v(x)\,dx = 0\right\}$ 中存在**唯一**弱解 $u_\diamond \in H^1_\diamond(\Omega)$！

**证明**：令式 (12.38) 右端为零并取 $v = u$，由 $\theta\|\nabla u\|_{L^2}^2 \le \int_\Omega A\nabla u\cdot\nabla u\,dx = 0$ 及 $\Omega$ 连通（第 11 章 §11.4）知 $\nabla u = \mathbf{0} \iff u \equiv \text{const}$，故齐次零空间恰为一维常数空间 $\mathcal{N} = \mathbb{R}\cdot 1$。
- **必要性**：若 $u \in H^1(\Omega)$ 满足式 (12.38)，直接代入常数检验函数 $v \equiv 1 \in H^1(\Omega)$，左端 $\nabla 1 = \mathbf{0}$ 归零，右端当场给出式 (12.39)！（物理意义：把整块金属用绝热棉包死后，若内部电炉发热与边界注入热量之和不为零，总内能必随时间单调飙升或暴跌，绝无可能存在稳态温度场！）
- **充分性与零均值唯一性**：闭子空间 $H^1_\diamond(\Omega) \subset H^1(\Omega)$ 自身构成 Hilbert 空间。由第 11 章 §11.4 的 **Poincaré–Wirtinger 均值不等式**，对一切 $v \in H^1_\diamond(\Omega)$ 有 $\|v\|_{L^2(\Omega)} \le C_{PW} \|\nabla v\|_{L^2(\Omega)}$，从而双线性型 $\int_\Omega A\nabla u\cdot\nabla v\,dx$ 在 $H^1_\diamond(\Omega)$ 上恢复严格 $H^1$-强制性！由 Lax–Milgram 定理（或定理 12.1），存在唯一的 $u_\diamond \in H^1_\diamond(\Omega)$ 对一切 $w \in H^1_\diamond(\Omega)$ 满足式 (12.38)。现对**任意** $v \in H^1(\Omega)$，记其空间均值 $\bar{v} := \frac{1}{|\Omega|}\int_\Omega v\,dx \in \mathbb{R}$，则 $w := v - \bar{v} \in H^1_\diamond(\Omega)$。利用 $\nabla v = \nabla w$ 及相容条件 (12.39) 验证：

$$
\int_\Omega A\nabla u_\diamond \cdot \nabla v\,dx = \int_\Omega A\nabla u_\diamond \cdot \nabla w\,dx = \int_\Omega f(v - \bar{v})\,dx + \int_{\partial\Omega} g(v - \bar{v})\,dS = \int_\Omega f v\,dx + \int_{\partial\Omega} g v\,dS - \bar{v}\underbrace{\left(\int_\Omega f\,dx + \int_{\partial\Omega} g\,dS\right)}_{=0} !
$$

故 $u_\diamond$ 对全体 $v \in H^1(\Omega)$ 满足原弱形式 (12.38)，大功告成！ $\blacksquare$

![图 12.6：Fredholm 择一性的几何图像——非共振双射与共振零空间正交投影条件](./img/fig_12_6.png)

*图 12.6：Fredholm 择一性定理的无穷维正交超平面几何与受迫腔体共振物理。(a) 借助 Gårding 平移与 Rellich 紧嵌入，共振算子的值域严格闭且恰为伴随核空间的正交补 $\mathcal{N}(L^*)^\perp$；(b) 在共振频率 $\lambda_2=4$ 处，与固有驻波 $\sin(2x)$ 不正交的外力持续注入净功导致振幅无界增长（无稳态解），唯独正交外力保持能量收支平衡并容许一族相差自由驻波的稳态解。*

---

### 12.4.2 固体力学实战：三维线性弹性 Lamé–Navier 方程组与刚体旋转危机

在本章压轴一幕中，我们将从标量温度/电势场跃升至工程结构力学、地球物理地震学与材料科学的基石——**三维线性弹性偏微分方程组（Linear Elasticity System）**。在这里，未知量不再是一个标量，而是连续弹性体 $\Omega \subset \mathbb{R}^n$（$n=2$ 或 $3$）在受力后的**矢量位移场** $\mathbf{u}(x) = (u_1(x), \dots, u_n(x))^\top \in \mathbb{R}^n$（变形前位于物质点 $x \in \Omega$ 的微元移动到了空间位置 $\boldsymbol{\Phi}(x) = x + \mathbf{u}(x)$）。

让我们从最底层的欧氏度量几何出发，追问一个深刻的问题：**为什么弹性固体的应变能绝不能依赖于完整的位移梯度矩阵 $\nabla\mathbf{u} = (\partial_{x_j} u_i)_{1\le i,j\le n}$，而只能依赖于它的对称化部分？**

考察变形前弹性体内相距无穷小位移矢量 $\delta x \in \mathbb{R}^n$ 的两个相邻原子 $x$ 与 $x + \delta x$。变形后，连接两原子的相对矢量变为

$$
\delta y := \boldsymbol{\Phi}(x + \delta x) - \boldsymbol{\Phi}(x) = \delta x + \big(\nabla\mathbf{u}(x)\big)\delta x + o(|\delta x|).
$$

我们将 $n\times n$ 位移雅可比矩阵 $\nabla\mathbf{u}$ 唯一正交分解为**对称矩阵（线性化应变张量 Linearized Strain Tensor）** $e(\mathbf{u})$ 与**反对称矩阵（无穷小自旋张量 Infinitesimal Spin/Rotation Tensor）** $\boldsymbol{\omega}(\mathbf{u})$ 之和：

$$
\nabla\mathbf{u} = e(\mathbf{u}) + \boldsymbol{\omega}(\mathbf{u}), \qquad e_{ij}(\mathbf{u}) := \frac{1}{2}\big(\partial_{x_j} u_i + \partial_{x_i} u_j\big), \qquad \omega_{ij}(\mathbf{u}) := \frac{1}{2}\big(\partial_{x_j} u_i - \partial_{x_i} u_j\big).
\tag{12.40}
$$

现在计算原子间距平方的改变量（即局部黎曼推前度量与平坦欧氏度量之差的首阶小变形近似 $|\mathbf{u}|_{C^1} \ll 1$）：

$$
|\delta y|^2 - |\delta x|^2 = 2\,\delta x^\top (\nabla\mathbf{u})\,\delta x + O(|\nabla\mathbf{u}|^2|\delta x|^2) = 2\,\delta x^\top e(\mathbf{u})\,\delta x + 2\underbrace{\delta x^\top \boldsymbol{\omega}(\mathbf{u})\,\delta x}_{\equiv\,0} + O(|\nabla\mathbf{u}|^2|\delta x|^2) !
\tag{12.41}
$$

请看式 (12.41) 中间那一项：因为 $\boldsymbol{\omega}(\mathbf{u})^\top = -\boldsymbol{\omega}(\mathbf{u})$ 是反对称矩阵，二次型 $\delta x^\top \boldsymbol{\omega}(\mathbf{u})\,\delta x \equiv 0$ **恒等于零**！几何上，三维反对称矩阵属于旋转群 $\mathrm{SO}(3)$ 的李代数 $\mathfrak{so}(3)$，其作用 $\boldsymbol{\omega}\delta x = \boldsymbol{\theta}\times\delta x$ 仅仅是将微元绕轴 $\boldsymbol{\theta} = \frac{1}{2}\nabla\times\mathbf{u}$ 作**无穷小刚体旋转**，既没有拉长或压缩任何一根化学键，也没有改变任何两条纤维之间的夹角！既然刚体旋转不改变原子相对距离，根据帧无关客观性原理（Frame Indifference），**微观弹性势能必须对 $\boldsymbol{\omega}(\mathbf{u})$ 完全“失明”，只能是纯对称应变张量 $e(\mathbf{u})$ 的函数！**

在一阶线性本构范围（广义胡克定律 Generalized Hooke's Law）内，弹性体内力由对称的 **Cauchy 应力张量** $\boldsymbol{\sigma} = (\sigma_{ij})_{1\le i,j\le n}$（截面单位外法向 $\boldsymbol{\nu}$ 上的内力牵引矢量为 $\mathbf{t} = \boldsymbol{\sigma}\boldsymbol{\nu}$，微元角动量守恒强制 $\sigma_{ij} = \sigma_{ji}$！）刻画，它与应变张量 $e(\mathbf{u})$ 呈四阶弹性劲度张量 $\mathbb{C} = (C_{ijk\ell})$ 线性关系：$\sigma_{ij} = \sum_{k,\ell=1}^n C_{ijk\ell}(x) e_{k\ell}(\mathbf{u})$，满足主次对称性 $C_{ijk\ell} = C_{jik\ell} = C_{ij\ell k} = C_{k\ell ij}$ 及在**对称矩阵空间** $\mathbb{R}^{n\times n}_{\mathrm{sym}}$ 上的一致正定性：

$$
\sum_{i,j,k,\ell=1}^n C_{ijk\ell}(x) E_{ij} E_{k\ell} \ge \theta_{\mathrm{el}} |E|^2 = \theta_{\mathrm{el}} \sum_{i,j=1}^n E_{ij}^2, \qquad \forall E \in \mathbb{R}^{n\times n}_{\mathrm{sym}}.
\tag{12.42}
$$

特别地，对于均匀各向同性固体（如普通钢材、铝合金、玻璃），正交旋转不变性 $\mathrm{O}(n)$ 决定对称张量 $e(\mathbf{u})$ 只有两个独立线性旋转不变量（迹 $\operatorname{tr}e(\mathbf{u}) = \nabla\cdot\mathbf{u}$ 测量体积膨胀率，无迹偏张量测量纯剪切畸变），从而本构律必然简化为仅含两个 **Lamé 弹性常数** $\mu, \lambda$ 的优雅形式：

$$
\boldsymbol{\sigma}(\mathbf{u}) = 2\mu\,e(\mathbf{u}) + \lambda(\nabla\cdot\mathbf{u}) I \iff \sigma_{ij}(\mathbf{u}) = \mu(\partial_{x_j} u_i + \partial_{x_i} u_j) + \lambda(\nabla\cdot\mathbf{u})\delta_{ij},
\tag{12.43}
$$

其中 $\mu > 0$ 为**剪切模量（Shear Modulus）**，体积模量 $K := \lambda + \frac{2}{n}\mu > 0$（工程上常由杨氏模量 $E > 0$ 与泊松比 $\nu_{\mathrm{P}} \in (-1, \frac{1}{2})$ 换算为 $\mu = \frac{E}{2(1+\nu_{\mathrm{P}})}$，$\lambda = \frac{E\nu_{\mathrm{P}}}{(1+\nu_{\mathrm{P}})(1-2\nu_{\mathrm{P}})}$；此处泊松比特加下标 $\nu_{\mathrm{P}}$ 以严格区分边界单位外法向 $\boldsymbol{\nu}$！）。容易验证：将任意对称矩阵正交拆为无迹偏部与球张量部 $E = E^{\mathrm{dev}} + \frac{\operatorname{tr}E}{n}I$（两者 Frobenius 内积正交 $|E|^2 = |E^{\mathrm{dev}}|^2 + \frac{1}{n}(\operatorname{tr}E)^2$），应变能密度满足

$$
\frac{1}{2}\boldsymbol{\sigma}(E) : E = \mu |E|^2 + \frac{\lambda}{2}(\operatorname{tr}E)^2 = \mu |E^{\mathrm{dev}}|^2 + \frac{n\lambda + 2\mu}{2n}(\operatorname{tr}E)^2 \ge \frac{1}{2}\min(2\mu,\ n\lambda + 2\mu)\,|E|^2 !
\tag{12.44}
$$

因此，只要剪切模量 $\mu > 0$ 且体积模量 $\lambda + \frac{2}{n}\mu > 0$（即使某些负泊松比超材料 $\lambda < 0$！），式 (12.42) 一致正定性便严格成立！

将式 (12.43) 代入任意控制体上的静力动量守恒定律 $-\nabla\cdot\boldsymbol{\sigma}(\mathbf{u}) = \mathbf{f}$（其中 $(\nabla\cdot\boldsymbol{\sigma})_i = \sum_{j=1}^n \partial_{x_j}\sigma_{ij}$，$\mathbf{f}(x)$ 为重力等单位体积体力密度），利用 $\sum_j \partial_{x_j}(\partial_{x_j} u_i + \partial_{x_i} u_j) = \Delta u_i + \partial_{x_i}(\nabla\cdot\mathbf{u})$，我们立即导出统治固体力学的耦合二阶偏微分方程组——**Lamé–Navier 线性弹性方程组**：

$$
-\mu \Delta\mathbf{u} - (\lambda + \mu)\nabla(\nabla\cdot\mathbf{u}) = \mathbf{f} \qquad \text{于 } \Omega !
\tag{12.45}
$$

请注意：即便在均质各向同性材料中，三个位移分量 $(u_1, u_2, u_3)$ 也绝不是三个各自为政的独立泊松方程，而是通过体积膨胀梯度项 $-(\lambda+\mu)\nabla(\nabla\cdot\mathbf{u})$ 紧密耦合在一起（沿 $x_1$ 方向拉伸钢筋，泊松效应必然迫使横向 $x_2, x_3$ 同步向内收缩！）。

现在设边界分为固定夹持端 $\Gamma_D$（$\mathbf{u}|_{\Gamma_D} = \mathbf{0}$，如桥梁桥墩焊死在基岩上）与表面载荷自由端 $\Gamma_N = \partial\Omega\setminus\overline{\Gamma_D}$（给定面牵引力 $\boldsymbol{\sigma}(\mathbf{u})\boldsymbol{\nu} = \mathbf{t}$，如桥面承受车辆压力或悬空侧壁自由无外力 $\mathbf{t}=\mathbf{0}$）。在容许位移空间 $\mathbf{V}_{\Gamma_D} := \{\mathbf{v} \in H^1(\Omega; \mathbb{R}^n) : \mathbf{v}|_{\Gamma_D} = \mathbf{0}\}$ 上，弹性总势能泛函与对称虚功双线性型分别为：

$$
\mathcal{E}_{\mathrm{el}}[\mathbf{v}] = \frac{1}{2} B_{\mathrm{el}}[\mathbf{v}, \mathbf{v}] - \int_\Omega \mathbf{f}\cdot\mathbf{v}\,dx - \int_{\Gamma_N} \mathbf{t}\cdot\mathbf{v}\,dS, \qquad B_{\mathrm{el}}[\mathbf{u}, \mathbf{v}] := \int_\Omega \boldsymbol{\sigma}(\mathbf{u}) : e(\mathbf{v})\,dx,
\tag{12.46}
$$

其中矩阵双点积 $A : B := \sum_{i,j=1}^n A_{ij} B_{ij}$（注意因 $\boldsymbol{\sigma}$ 对称，$\boldsymbol{\sigma}(\mathbf{u}):\nabla\mathbf{v} = \boldsymbol{\sigma}(\mathbf{u}):e(\mathbf{v})$！）。

**数学危机骤然降临！** 要在 Sobolev 空间 $H^1(\Omega; \mathbb{R}^n)$ 中调用变分直接法（定理 12.1）或 Lax–Milgram 定理（定理 12.3），我们必须证明强制性 $B_{\mathrm{el}}[\mathbf{v}, \mathbf{v}] \ge \alpha \|\mathbf{v}\|_{H^1(\Omega)}^2$！然而，由式 (12.42) 或 (12.44)，我们手里目前**只有关于对称应变张量的下界**：

$$
B_{\mathrm{el}}[\mathbf{v}, \mathbf{v}] \ge \theta_{\mathrm{el}} \int_\Omega |e(\mathbf{v})|^2\,dx = \frac{\theta_{\mathrm{el}}}{4}\sum_{i,j=1}^n \int_\Omega |\partial_{x_j} v_i + \partial_{x_i} v_j|^2\,dx,
\tag{12.47}
$$

而完整的 $H^1$ 半范数要求的却是控制**全部 $n^2$ 个偏导数** $\|\nabla\mathbf{v}\|_{L^2}^2 = \sum_{i,j=1}^n \int_\Omega |\partial_{x_j} v_i|^2\,dx = \|e(\mathbf{v})\|_{L^2}^2 + \|\boldsymbol{\omega}(\mathbf{v})\|_{L^2}^2$！在逐点矩阵代数层面，不等式 $|e(M)|^2 \ge c |M|^2$ **一败涂地**：只要取任意非零反对称矩阵 $M = -M^\top \neq 0$，左边 $e(M) = 0$ 而右边 $|M|^2 > 0$！也就是说，对称应变能天生漏掉了整整 $\frac{n(n-1)}{2}$ 个反对称旋转分量 $\omega_{ij}(\mathbf{v})$！

我们先精准抓出所有令应变张量 $e(\mathbf{u})$ 恒等于零的“漏网之鱼”：

**引理 12.2（无穷小刚体运动核空间刻画与应变-自旋相容恒等式）**
1. **（应变控制自旋梯度的微分恒等式）** 对任意二阶光滑（或 $\mathcal{D}'(\Omega)$ 分布意义下的）矢量场 $\mathbf{u}$，反对称自旋张量 $\boldsymbol{\omega}(\mathbf{u})$ 的全部一阶偏导数均可由对称应变张量 $e(\mathbf{u})$ 的一阶偏导数线性表出：

$$
\partial_{x_k} \omega_{ij}(\mathbf{u}) = \partial_{x_j} e_{ik}(\mathbf{u}) - \partial_{x_i} e_{jk}(\mathbf{u}), \qquad \forall i, j, k \in \{1, \dots, n\}.
\tag{12.48}
$$

2. **（刚体位移核空间 $\mathcal{R}$）** 设 $\Omega \subset \mathbb{R}^n$ 为**连通**开集。则 $\mathbf{u} \in H^1(\Omega; \mathbb{R}^n)$（乃至 $\mathcal{D}'(\Omega; \mathbb{R}^n)$）满足 $e(\mathbf{u}) = 0$，**当且仅当** $\mathbf{u}$ 是如下 $\frac{n(n+1)}{2}$ 维**无穷小刚体运动空间（Space of Infinitesimal Rigid Displacements）** $\mathcal{R}$ 中的仿射向量场：

$$
\mathcal{R} := \Big\{\mathbf{r}(x) = \mathbf{a} + \mathbf{W}x \ :\ \mathbf{a} \in \mathbb{R}^n,\ \mathbf{W} \in \mathbb{R}^{n\times n},\ \mathbf{W}^\top = -\mathbf{W}\Big\}
\tag{12.49}
$$

（在二维平面 $n=2$ 中 $\dim\mathcal{R} = 2 + 1 = 3$，即两个平移加一个面内旋转；在三维空间 $n=3$ 中 $\dim\mathcal{R} = 3 + 3 = 6$，即三个平移自由度加绕三轴的三个旋转自由度 $\mathbf{r}(x) = \mathbf{a} + \boldsymbol{\theta}\times x$！）。

**证明**：
1. 直接展开式 (12.48) 右端（在分布意义下偏导数可自由交换次序 $\partial_{x_j x_k}^2 = \partial_{x_k x_j}^2$）：

$$
\partial_{x_j} e_{ik}(\mathbf{u}) - \partial_{x_i} e_{jk}(\mathbf{u}) = \frac{1}{2}\big(\partial_{x_j x_k}^2 u_i + \partial_{x_j x_i}^2 u_k\big) - \frac{1}{2}\big(\partial_{x_i x_k}^2 u_j + \partial_{x_i x_j}^2 u_k\big) = \frac{1}{2}\big(\partial_{x_k x_j}^2 u_i - \partial_{x_k x_i}^2 u_j\big) = \partial_{x_k} \omega_{ij}(\mathbf{u}) !
$$

2. 若 $\mathbf{u}(x) = \mathbf{a} + \mathbf{W}x \in \mathcal{R}$，则 $\nabla\mathbf{u} \equiv \mathbf{W}$ 反对称，显然 $e(\mathbf{u}) = \frac{1}{2}(\mathbf{W} + \mathbf{W}^\top) = 0$。反之，设在连通开集 $\Omega$ 上 $e(\mathbf{u}) = 0$，代入恒等式 (12.48) 立得 $\partial_{x_k}\omega_{ij}(\mathbf{u}) = 0$（$\forall i,j,k$）！因 $\Omega$ 连通，分布梯度为零蕴含 $\boldsymbol{\omega}(\mathbf{u})$ 在整个 $\Omega$ 上恒等于某个常值反对称矩阵 $\mathbf{W} = -\mathbf{W}^\top$。于是 $\nabla(\mathbf{u} - \mathbf{W}x) = e(\mathbf{u}) + \boldsymbol{\omega}(\mathbf{u}) - \mathbf{W} = 0$，再次由 $\Omega$ 连通即得 $\mathbf{u}(x) - \mathbf{W}x \equiv \mathbf{a} \in \mathbb{R}^n$！ $\blacksquare$

### 12.4.3 斩断旋转退化：Korn 第一与第二不等式及弹性适定性定理

请反复端详引理 12.2 中那行惊为天人的代数恒等式 (12.48)：**虽然在单个孤立点 $x$ 上你无法用应变 $e(\mathbf{u})(x)$ 控制旋转 $\boldsymbol{\omega}(\mathbf{u})(x)$，但微积分求导交换律把相邻各点的旋转锁成了一体——你绝不可能在不拉弯、不剪切相邻材料纤维（即不付出非零应变 $e(\mathbf{u}) \neq 0$！）的前提下，让弹性体此处向左转 $5^\circ$、彼处向右转 $5^\circ$！** 全域唯一能逃脱应变惩罚的，仅仅是有限维全局同步刚体运动 $\mathcal{R}$！

1906–1909 年，阿图尔·科恩（Arthur Korn）将这一深刻几何直觉铸成了支撑整个现代连续介质力学大厦的 **Korn 不等式**。

**定理 12.6（Korn 第一与第二不等式）**
1. **（Korn 第一不等式——全固定边界无需待定常数）** 设 $\Omega \subset \mathbb{R}^n$ 为任意开集。则对一切全边界迹为零的位移场 $\mathbf{u} \in H^1_0(\Omega; \mathbb{R}^n)$，恒有精确恒等式与最佳常数不等式：

$$
\int_\Omega |e(\mathbf{u})|^2\,dx = \frac{1}{2}\int_\Omega |\nabla\mathbf{u}|^2\,dx + \frac{1}{2}\int_\Omega |\nabla\cdot\mathbf{u}|^2\,dx \ge \frac{1}{2}\int_\Omega |\nabla\mathbf{u}|^2\,dx !
\tag{12.50}
$$

2. **（Korn 第二不等式——含自由边界的一般 Lipschitz 区域）** 设 $\Omega \subset \mathbb{R}^n$ 为有界 Lipschitz 开集。则存在仅依赖区域 $\Omega$ 几何形状的常数 $C_{\mathrm{K}}(\Omega) > 0$，使得对**一切** $\mathbf{u} \in H^1(\Omega; \mathbb{R}^n)$（无需任何边界归零限制！）：

$$
\|\mathbf{u}\|_{H^1(\Omega)}^2 \le C_{\mathrm{K}}(\Omega)\Big(\|\mathbf{u}\|_{L^2(\Omega)}^2 + \|e(\mathbf{u})\|_{L^2(\Omega)}^2\Big).
\tag{12.51}
$$

3. **（混合夹持边界下的完整 Korn–Poincaré 强制性）** 设 $\Omega \subset \mathbb{R}^n$ 为有界**连通** Lipschitz 开集，$\Gamma_D \subset \partial\Omega$ 为具有严格正 $(n-1)$ 维面积测度（$\mathcal{H}^{n-1}(\Gamma_D) > 0$）的可测边界片（例如悬臂梁左端面焊死在墙上，其余大片表面完全自由悬空！）。则存在常数 $c_{\mathrm{K}}(\Omega, \Gamma_D) > 0$，使得对一切 $\mathbf{u} \in \mathbf{V}_{\Gamma_D} = \{\mathbf{v} \in H^1(\Omega;\mathbb{R}^n) : \mathbf{v}|_{\Gamma_D} = \mathbf{0}\}$：

$$
\|e(\mathbf{u})\|_{L^2(\Omega)} \ge c_{\mathrm{K}}(\Omega, \Gamma_D)\,\|\mathbf{u}\|_{H^1(\Omega)} !
\tag{12.52}
$$

> **【证明几何策略】**
> - **第一不等式 (12.50)** 的透明性令人窒息：在光滑紧支函数上展开 $|\partial_j u_i + \partial_i u_j|^2$，交叉项 $\partial_j u_i\,\partial_i u_j$ 两次分部积分交换导数脚标后，摇身一变成了非负的散度平方 $(\partial_i u_i)(\partial_j u_j) = |\nabla\cdot\mathbf{u}|^2 \ge 0$！（若放到傅里叶相空间看更是一眼看穿：$\mathcal{F}[e_{ij}(\mathbf{u})](\xi) = \frac{i}{2}(\xi_j \hat{u}_i + \xi_i \hat{u}_j)$，由 Plancherel 恒等式，求和即得 $\frac{1}{2}|\xi|^2|\hat{\mathbf{u}}|^2 + \frac{1}{2}|\xi\cdot\hat{\mathbf{u}}|^2 \ge \frac{1}{2}|\xi|^2|\hat{\mathbf{u}}|^2$！）
> - **第二不等式 (12.51)** 为何不能再白捡分部积分？因为悬空自由边界 $\Gamma_N$ 上 $\mathbf{u} \neq \mathbf{0}$，强行分部积分会爆出无法控制的边界导数乘积项！破局秘诀恰恰藏在引理 12.2 的微分恒等式 (12.48) 里：既然 $\mathbf{u} \in L^2$ 且 $e(\mathbf{u}) \in L^2$，式 (12.48) 保证 $\nabla\boldsymbol{\omega}(\mathbf{u}) \in H^{-1}(\Omega)$，而对有界 Lipschitz 域成立的 Duvaut–Lions 对偶引理（任何函数若自身与全部一阶弱导数皆属于 $H^{-1}(\Omega)$，则该函数必属于 $L^2(\Omega)$！）直接把 $\boldsymbol{\omega}(\mathbf{u})$ 拉回 $L^2(\Omega)$！
> - **第三条夹持强制性 (12.52)** 包含一处极精妙的刚体几何洞察：**为什么只要在三维固体表面焊死哪怕指甲盖大小的一块二维小面片（$\mathcal{H}^2(\Gamma_D) > 0$），全部 6 个刚体平移与旋转自由度就统统归零了？** 试想：如果你只钉住一个点（0 维），物体还能绕该点任意三维旋转；如果你沿着一根笔直合页门轴焊死一条线段（1 维，$\mathcal{H}^2 = 0$），铁门照样能绕门轴来回摆动（$e(\mathbf{u}) \equiv 0$ 却非零位移！）；但任何非零实反对称矩阵 $\mathbf{W} \neq \mathbf{0}$ 的非零纯虚特征值必成对出现 $\pm i\beta$，故其**秩至少为偶数 $2$**！从而刚体静止点集 $\{x \in \mathbb{R}^n : \mathbf{a} + \mathbf{W}x = \mathbf{0}\}$ 的仿射维数至多是 $n - 2$（三维中至多是一根 1 维转轴直线，二维中至多是一个 0 维旋转中心点！），它的 $(n-1)$ 维表面测度**恒等于零**，绝无可能覆盖面积严格为正的焊接面片 $\Gamma_D$！

**证明**：
1. **证式 (12.50)**：先设 $\mathbf{u} \in C_c^\infty(\Omega; \mathbb{R}^n)$。展开平方并利用紧支性两次分部积分交换偏导数：

$$
\begin{aligned}
\int_\Omega |e(\mathbf{u})|^2\,dx &= \frac{1}{4}\sum_{i,j=1}^n \int_\Omega \Big(|\partial_{x_j} u_i|^2 + |\partial_{x_i} u_j|^2 + 2\,\partial_{x_j} u_i\,\partial_{x_i} u_j\Big)\,dx \\
&= \frac{1}{2}\int_\Omega |\nabla\mathbf{u}|^2\,dx - \frac{1}{2}\sum_{i,j=1}^n \int_\Omega u_i\,\partial_{x_j x_i}^2 u_j\,dx \\
&= \frac{1}{2}\int_\Omega |\nabla\mathbf{u}|^2\,dx + \frac{1}{2}\sum_{i,j=1}^n \int_\Omega (\partial_{x_i} u_i)(\partial_{x_j} u_j)\,dx = \frac{1}{2}\int_\Omega |\nabla\mathbf{u}|^2\,dx + \frac{1}{2}\int_\Omega |\nabla\cdot\mathbf{u}|^2\,dx.
\end{aligned}
$$

因 $C_c^\infty(\Omega; \mathbb{R}^n)$ 在 $H^1_0(\Omega; \mathbb{R}^n)$ 中按 $H^1$ 范数稠密，取极限即对一切 $\mathbf{u} \in H^1_0(\Omega; \mathbb{R}^n)$ 得式 (12.50)。
2. **证式 (12.51) 核心骨架**：对任意 $\mathbf{u} \in H^1(\Omega; \mathbb{R}^n)$，已知 $\|\mathbf{u}\|_{L^2}$ 与 $\|e(\mathbf{u})\|_{L^2}$ 有界。一方面 $\omega_{ij}(\mathbf{u}) = \frac{1}{2}(\partial_{x_j} u_i - \partial_{x_i} u_j) \in H^{-1}(\Omega)$ 且 $\|\omega_{ij}\|_{H^{-1}} \lesssim \|\mathbf{u}\|_{L^2}$；另一方面由精确相容恒等式 (12.48)，对每一指标 $k$ 皆有 $\partial_{x_k}\omega_{ij}(\mathbf{u}) = \partial_{x_j} e_{ik}(\mathbf{u}) - \partial_{x_i} e_{jk}(\mathbf{u}) \in H^{-1}(\Omega)$，且 $\|\nabla \omega_{ij}\|_{H^{-1}} \lesssim \|e(\mathbf{u})\|_{L^2}$。在有界 Lipschitz 区域 $\Omega$ 上，由经典的 Lions–Magenes–Necas 负范数提升引理（即 $\|g\|_{L^2(\Omega)} \le C(\Omega)\big(\|g\|_{H^{-1}(\Omega)} + \|\nabla g\|_{H^{-1}(\Omega)}\big)$，其内部局部化证明可直接由 $\Delta u_i = 2\sum_k \partial_{x_k} e_{ik}(\mathbf{u}) - \partial_{x_i}\operatorname{tr}e(\mathbf{u}) \in H^{-1}$ 的椭圆先验估计结合 Lipschitz 边界反射延拓给出），立即推出 $\|\boldsymbol{\omega}(\mathbf{u})\|_{L^2(\Omega)} \lesssim_\Omega \|\mathbf{u}\|_{L^2(\Omega)} + \|e(\mathbf{u})\|_{L^2(\Omega)}$。结合 $|\nabla\mathbf{u}|^2 = |e(\mathbf{u})|^2 + |\boldsymbol{\omega}(\mathbf{u})|^2$ 立得式 (12.51)！
3. **用紧性反证法证式 (12.52)**：假设式 (12.52) 不成立，则存在序列 $\{\mathbf{u}_k\}_{k=1}^\infty \subset \mathbf{V}_{\Gamma_D}$ 使得

$$
\|\mathbf{u}_k\|_{H^1(\Omega)} = 1 \quad (\forall k), \qquad \text{但 } \lim_{k\to\infty} \|e(\mathbf{u}_k)\|_{L^2(\Omega)} = 0 !
$$

由 $\mathbf{V}_{\Gamma_D}$ 在 $H^1(\Omega;\mathbb{R}^n)$ 中闭凸（由迹算子连续性保证）及第 11 章 §11.4 的 **Rellich–Kondrachov 紧嵌入定理** $H^1(\Omega) \Subset L^2(\Omega)$，可抽取子列（仍记作 $\{\mathbf{u}_k\}$）使得在 $H^1(\Omega;\mathbb{R}^n)$ 中**弱收敛** $\mathbf{u}_k \rightharpoonup \mathbf{u}_* \in \mathbf{V}_{\Gamma_D}$，同时在 $L^2(\Omega;\mathbb{R}^n)$ 中**强收敛** $\mathbf{u}_k \to \mathbf{u}_*$！
- 一方面，由弱下半连续性知 $\|e(\mathbf{u}_*)\|_{L^2(\Omega)} \le \liminf_{k\to\infty}\|e(\mathbf{u}_k)\|_{L^2(\Omega)} = 0$，故 $e(\mathbf{u}_*) = 0$。因 $\Omega$ 连通，由引理 12.2 第 2 条知 $\mathbf{u}_*(x) = \mathbf{a} + \mathbf{W}x \in \mathcal{R}$（$\mathbf{W}^\top = -\mathbf{W}$）！
- 另一方面，$\mathbf{u}_* \in \mathbf{V}_{\Gamma_D}$ 意味着在正面积边界片 $\Gamma_D$ 上 $\mathbf{a} + \mathbf{W}x = \mathbf{0}$ 几乎处处成立。若 $\mathbf{W} \neq \mathbf{0}$，实反对称矩阵的秩 $\operatorname{rank}(\mathbf{W}) = 2r \ge 2$，故仿射解空间 $S := \{x \in \mathbb{R}^n : \mathbf{a} + \mathbf{W}x = \mathbf{0}\}$ 的维数 $\dim S \le n - 2$，其在 $\mathbb{R}^n$ 中的 $(n-1)$ 维 Hausdorff 测度 $\mathcal{H}^{n-1}(S) = 0$，与 $\mathcal{H}^{n-1}(\Gamma_D) > 0$ 且 $\Gamma_D \subset S$（差零测集）矛盾！故必有 $\mathbf{W} = \mathbf{0}$，进而 $\mathbf{a} = \mathbf{0}$，即极限必为零向量 **$\mathbf{u}_* \equiv \mathbf{0}$**！
- 最后收网：既然 $\mathbf{u}_k \to \mathbf{0}$ 强收敛于 $L^2(\Omega;\mathbb{R}^n)$，且已知 $\|e(\mathbf{u}_k)\|_{L^2(\Omega)} \to 0$，将 $\mathbf{u}_k$ 代入刚证出的 **Korn 第二不等式 (12.51)**，右端两项双双趋于零：

$$
1 = \|\mathbf{u}_k\|_{H^1(\Omega)}^2 \le C_{\mathrm{K}}(\Omega)\Big(\|\mathbf{u}_k\|_{L^2(\Omega)}^2 + \|e(\mathbf{u}_k)\|_{L^2(\Omega)}^2\Big) \longrightarrow 0 \qquad (k \to \infty) !
$$

得出 $1 \le 0$ 的荒谬矛盾！故式 (12.52) 必然成立！ $\blacksquare$

手握 Korn 不等式这柄尚方宝剑，无论是局部夹持桥梁还是太空自由漂浮卫星的弹性平衡适定性皆迎刃而解：

**定理 12.7（三维线性弹性混合边值问题与纯自由牵引边值问题适定性定理）** 设 $\Omega \subset \mathbb{R}^n$（$n=2,3$）为有界连通 Lipschitz 开集，四阶弹性张量 $\mathbb{C} \in L^\infty(\Omega)$ 对称且满足一致正定条件 (12.42)（如各向同性介质 $\mu > 0, n\lambda + 2\mu > 0$），体力 $\mathbf{f} \in L^2(\Omega; \mathbb{R}^n)$，表面牵引载荷 $\mathbf{t} \in L^2(\Gamma_N; \mathbb{R}^n)$。
1. **（混合夹持问题：$\mathcal{H}^{n-1}(\Gamma_D) > 0$）** 弹性势能泛函 $\mathcal{E}_{\mathrm{el}}$ 在 $\mathbf{V}_{\Gamma_D}$ 上存在**唯一**全局极小位移弱解 $\mathbf{u} \in \mathbf{V}_{\Gamma_D}$，满足虚功原理 $B_{\mathrm{el}}[\mathbf{u}, \mathbf{v}] = \int_\Omega \mathbf{f}\cdot\mathbf{v}\,dx + \int_{\Gamma_N} \mathbf{t}\cdot\mathbf{v}\,dS$（$\forall \mathbf{v} \in \mathbf{V}_{\Gamma_D}$）及稳定性估计 $\|\mathbf{u}\|_{H^1(\Omega)} \lesssim \|\mathbf{f}\|_{L^2(\Omega)} + \|\mathbf{t}\|_{L^2(\Gamma_N)}$。
2. **（纯自由牵引问题：$\Gamma_D = \emptyset, \Gamma_N = \partial\Omega$）** 当整个边界无任何位移约束时（如无支撑自由弹性星体），弱形式在 $H^1(\Omega; \mathbb{R}^n)$ 中存在解的**充分必要条件**是外力系对全部刚体运动不做虚功，即**合外力为零且合外力矩为零**（三维静力学六大平衡方程从 Fredholm 择一性自动涌现！）：

$$
\int_\Omega \mathbf{f}(x)\,dx + \int_{\partial\Omega} \mathbf{t}(x)\,dS = \mathbf{0}, \qquad \int_\Omega x \wedge \mathbf{f}(x)\,dx + \int_{\partial\Omega} x \wedge \mathbf{t}(x)\,dS = \mathbf{0}
\tag{12.53}
$$

（$n=3$ 时外积 $x \wedge \mathbf{f}$ 即叉乘力矩 $x \times \mathbf{f}$）；满足式 (12.53) 时，解在正交于 6 维刚体核空间 $\mathcal{R}$ 的商子空间 $\mathcal{R}^\perp \subset H^1(\Omega; \mathbb{R}^n)$ 中唯一！

![图 12.7：无穷小变形张量分解——纯应变、刚体旋转核空间与 Korn 不等式几何](./img/fig_12_7.png)

*图 12.7：线性弹性变形分解与 Korn 不等式的几何灵魂。(a) 位移梯度正交分解为产生弹性恢复力的对称应变 $e(\mathbf{u})$ 与不储存任何势能的反对称无穷小刚体旋转 $\boldsymbol{\omega}(\mathbf{u})$；(b) 微积分相容律禁止无应变的局部差异化旋转，而三维表面上任意具有正二维面积的焊接面片 $\Gamma_D$（区别于单点或一维合页轴线）足以彻底杀灭 6 维刚体运动核空间 $\mathcal{R}$。*

### 12.4.4 计算实验原理：带圆孔二维弹性悬臂梁的向量有限元与应力集中模拟

在结构工程中，飞机机翼翼梁或桥梁腹板上常常需要开圆孔以穿过管线或减轻自重。定理 12.7 保证了只要悬臂梁左端面 $\Gamma_D = \{x_1 = 0\}$ 固定夹持，整个二维耦合位移场 $\mathbf{u} = (u_1, u_2)^\top \in [H^1(\Omega)]^2$ 便严格强制适定！在二维平面应力（Plane Stress，薄板假设 $\sigma_{33}=\sigma_{13}=\sigma_{23}=0$）向量 $P_1$ 有限元离散中，每个三角形单元 $T$ 拥有 $3\times 2 = 6$ 个节点位移自由度 $\mathbf{U}_T = [u_{1,0}, u_{2,0}, u_{1,1}, u_{2,1}, u_{1,2}, u_{2,2}]^\top$；采用工程 Voigt 向量记号 $\boldsymbol{\varepsilon}_{\mathrm{V}}(\mathbf{u}) := [\partial_{x_1} u_1,\ \partial_{x_2} u_2,\ \partial_{x_2} u_1 + \partial_{x_1} u_2]^\top = B_T \mathbf{U}_T$，本构关系简化为 $3\times 3$ 对称正定矩阵

$$
\begin{bmatrix} \sigma_{11} \\ \sigma_{22} \\ \sigma_{12} \end{bmatrix} = D_{\mathrm{ps}} \boldsymbol{\varepsilon}_{\mathrm{V}}(\mathbf{u}), \qquad D_{\mathrm{ps}} := \frac{E}{1 - \nu_{\mathrm{P}}^2}\begin{bmatrix} 1 & \nu_{\mathrm{P}} & 0 \\ \nu_{\mathrm{P}} & 1 & 0 \\ 0 & 0 & \frac{1 - \nu_{\mathrm{P}}}{2} \end{bmatrix},
$$

单元刚度矩阵便极其优雅地化为 $K_T = |T|\, B_T^\top D_{\mathrm{ps}} B_T \in \mathbb{R}^{6\times 6}$！解出位移场后，工程师用二阶偏应力不变量构造**von Mises 等效屈服应力** $\sigma_{\mathrm{vM}} := \sqrt{\sigma_{11}^2 - \sigma_{11}\sigma_{22} + \sigma_{22}^2 + 3\sigma_{12}^2}$ 来预警金属在何处率先发生塑性屈服或疲劳断裂。

下面给出与本章实验脚本 `sec12_04_elasticity_cantilever_korn.py` 对应的核心求解算法代码（包含绕开圆孔的非结构 Delaunay 剖分过滤、Voigt 向量化刚度矩阵组装、自重加右端面剪力牵引载荷及 von Mises 应力场计算）：

```python
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import Delaunay

def solve_cantilever_hole_elasticity(L=4.0, H=1.0, hole_c=(1.2, 0.5), hole_r=0.25,
                                     E=2.1e11, nu_P=0.3, rho_g=7.8e4, tip_shear=-1.5e6):
    """用二维向量 P1 有限元求解带圆孔悬臂梁的线性弹性位移场与 von Mises 应力集中"""
    # 1. 生成矩形背景点与多层圆孔边界加密环点，Delaunay 剖分并剔除孔内三角形
    gx, gy = np.meshgrid(np.linspace(0, L, 121), np.linspace(0, H, 33))
    pts_list = [np.column_stack([gx.ravel(), gy.ravel()])]
    cx, cy = hole_c
    pts_list[0] = pts_list[0][np.hypot(pts_list[0][:, 0] - cx, pts_list[0][:, 1] - cy) > hole_r + 0.018]
    for rad in np.linspace(hole_r, hole_r + 0.08, 4):
        th = np.linspace(0, 2 * np.pi, 96, endpoint=False)
        pts_list.append(np.column_stack([cx + rad * np.cos(th), cy + rad * np.sin(th)]))
    coords = np.vstack(pts_list)
    tri_all = Delaunay(coords).simplices
    centers = coords[tri_all].mean(axis=1)
    tris = tri_all[np.hypot(centers[:, 0] - cx, centers[:, 1] - cy) > hole_r + 1e-6]

    # 2. 平面应力本构矩阵 D_ps 与单元应变-位移矩阵 B_T 组装 (2*N_nodes 自由度)
    n_nodes, n_tris = len(coords), len(tris)
    D_ps = (E / (1.0 - nu_P**2)) * np.array([[1.0, nu_P, 0.0], [nu_P, 1.0, 0.0], [0.0, 0.0, 0.5 * (1.0 - nu_P)]])
    p0, p1, p2 = coords[tris[:, 0]], coords[tris[:, 1]], coords[tris[:, 2]]
    e0, e1, e2 = p2 - p1, p0 - p2, p1 - p0
    area2 = np.abs(e2[:, 0] * (-e1[:, 1]) - e2[:, 1] * (-e1[:, 0]))
    dphi = np.stack([np.column_stack([-e[:, 1], e[:, 0]]) / area2[:, None] for e in (e0, e1, e2)], axis=1)

    B = np.zeros((n_tris, 3, 6))
    B[:, 0, 0::2] = dphi[:, :, 0]  # eps_11 = du1/dx1
    B[:, 1, 1::2] = dphi[:, :, 1]  # eps_22 = du2/dx2
    B[:, 2, 0::2] = dphi[:, :, 1]  # gamma_12 = du1/dx2 + du2/dx1
    B[:, 2, 1::2] = dphi[:, :, 0]

    K_loc = (0.5 * area2)[:, None, None] * np.einsum("tki,kl,tlj->tij", B, D_ps, B)
    dofs = np.empty((n_tris, 6), dtype=np.int32)
    dofs[:, 0::2], dofs[:, 1::2] = 2 * tris, 2 * tris + 1
    K = sp.csc_matrix((K_loc.ravel(), (np.repeat(dofs, 6, axis=1).ravel(), np.tile(dofs, (1, 6)).ravel())),
                      shape=(2 * n_nodes, 2 * n_nodes))

    # 3. 组装重力体积载荷 f=(0, -rho_g) 与右端面 x=L 竖直剪力自然边界积分
    F = np.zeros(2 * n_nodes)
    np.add.at(F, dofs[:, 1::2].ravel(), np.repeat(-rho_g * (0.5 * area2) / 3.0, 3))
    right_nodes = np.where(coords[:, 0] > L - 1e-10)[0]
    right_sorted = right_nodes[np.argsort(coords[right_nodes, 1])]
    seg_len = np.diff(coords[right_sorted, 1])
    np.add.at(F, 2 * right_sorted[:-1] + 1, 0.5 * tip_shear * seg_len)
    np.add.at(F, 2 * right_sorted[1:] + 1, 0.5 * tip_shear * seg_len)

    # 4. 左端面 x=0 焊死固定 (u1=u2=0，Korn 强制性生效！)，求解并提取 von Mises 应力
    clamped = np.where(coords[:, 0] < 1e-10)[0]
    fixed_dofs = np.concatenate([2 * clamped, 2 * clamped + 1])
    free_dofs = np.setdiff1d(np.arange(2 * n_nodes), fixed_dofs)
    U = np.zeros(2 * n_nodes)
    U[free_dofs] = spla.spsolve(K[free_dofs, :][:, free_dofs], F[free_dofs])

    sig = np.einsum("kl,tlj,tj->tk", D_ps, B, U[dofs])  # [sigma_11, sigma_22, sigma_12]
    von_mises = np.sqrt(sig[:, 0]**2 - sig[:, 0] * sig[:, 1] + sig[:, 1]**2 + 3.0 * sig[:, 2]**2)
    return coords, tris, U.reshape(-1, 2), sig, von_mises
```

上述数值实验清晰捕捉到了材料力学著名的 **Kirsch 圆孔应力集中效应**：在无孔梁中，弯曲正应力 $\sigma_{11}$ 本应沿梁高呈平缓线性分布（上表面受拉、中性层为零、下表面受压）；一旦在腹板内部挖出一个自由边界圆孔（$\Gamma_{\mathrm{hole}}$ 上自然满足零牵引力 $\boldsymbol{\sigma}\boldsymbol{\nu} = \mathbf{0}$！），原本直线穿行的主应力迹线被迫绕孔急转弯挤压，导致圆孔上下边缘顶点处的周向环应力骤然飙升至名义弯曲应力的近 $3$ 倍！

![图 12.8：带圆孔二维弹性悬臂梁形变场与孔缘 von Mises 应力集中有限元模拟](./img/fig_12_8.png)

*图 12.8：带圆孔二维弹性悬臂梁在自重与端部剪力下的向量 $P_1$ 有限元模拟。(a) 经 $35$ 倍位移放大的弯曲网格与 von Mises 等效应力分布云图，左端焊死面片 $\Gamma_D$ 通过 Korn 不等式锁定全局刚体模态，圆孔内缘自然满足无牵引边界条件 $\boldsymbol{\sigma}\boldsymbol{\nu}=\mathbf{0}$；(b) 沿过孔心竖直截面 $x_1=1.2\,\mathrm{m}$ 的应力剖面对比，清晰展示绕孔应力流挤压引发的孔缘 Kirsch 局部高应力集中现象。*

---

## 本章小结：物理—几何—分析对照表

本章彻底告别了“假设解在每一点都二阶光滑”的古典温室，在完备 Sobolev 能量空间 $H^1(\Omega)$ 中建立起了一套既容忍材料界面剧烈跳变、又忠实编码通量守恒、虚功平衡与刚体客观性的现代椭圆弱解理论。我们将全章四维核心脉络凝练为如下对照表：

| 物理系统与工程现场 | 控制方程 / 变分弱形式 | 无穷维空间的几何图景 | 核心数学支柱与退化反例警钟 |
| :--- | :--- | :--- | :--- |
| **静电场、均质/复合稳态导热** | $\min_{v \in g + H^1_0} \left\{\frac{1}{2}\int_\Omega A\nabla v\cdot\nabla v - \int_\Omega f v\right\}$<br>欧拉–拉格朗日虚功式：$\int_\Omega A\nabla u\cdot\nabla\varphi = \langle f, \varphi\rangle$ | 自反空间闭凸碗：向上翘起的碗壁锁住点列，闭凸下水平集对弱拓扑封闭，高频波纹只能抬高能量 | **定理 12.1–12.2（变分直接法 + Mazur 引理）**<br>*反例*：Weierstrass 原点退化 $x^2(u')^2$、Hadamard 无限能连续边值、Bolza 非凸双阱锯齿微结构 |
| **层状含水层渗流、钢纤维混凝土复合介质** | $-\nabla\cdot\big(A(x)\nabla u\big) = f\ (A \in L^\infty)$<br>自然隐含：$[u]_\Sigma = 0,\ [A\nabla u\cdot\boldsymbol{\nu}]_\Sigma = 0$ | 骑跨界面的扁盒探针分部积分：切向梯度连续、法向梯度反比跳变，流线遵循 $\frac{\tan\theta_1}{\tan\theta_2} = \frac{a_1}{a_2}$ 折射 | **命题 12.1–12.2（自然界面传输与 Céa 正交投影）**<br>*警示*：非散度型算子跨阶跃界面时撞上广义函数乘法不可能定理 |
| **旋风对流-扩散-反应输运腔** | $-\nabla\cdot(A\nabla u) + \mathbf{b}\cdot\nabla u + c u = f$<br>非对称双线性型 $B[u,v] \neq B[v,u]$ | 不可压缩旋风生成无穷维反对称旋转场（无标量势能谷底！）；算子保持锐角锥 $\cos\vartheta \ge \alpha/M$ 实现斜投影满射 | **定理 12.3–12.4（Lax–Milgram 斜投影与 Gårding 平移）**<br>*警示*：高 Péclet 数 $\mathrm{Pe} \gg 1$ 放大斜投影常数 $M/\alpha$，诱发薄出口边界层与粗网格伪震荡 |
| **受迫声学谐振腔、全绝热纯 Neumann 传热体** | $(L_\mu - \mu I)u = f \iff (I - K)u = \tilde{f}$<br>纯绝热相容律：$\int_\Omega f\,dx + \int_{\partial\Omega} g\,dS = 0$ | 紧算子扰动下值域是伴随零空间的闭正交补超平面 $\operatorname{Ran}(L) = \mathcal{N}(L^*)^\perp$；外力对自由驻波不做净功方有稳态 | **定理 12.5 与推论 12.1（Fredholm 择一性）**<br>*警示*：无界区域 $\Omega = \mathbb{R}^n$ 上 Rellich 紧嵌入失效，零点附近可涌现连续谱 |
| **三维桥梁、开孔机翼腹板、自由漂浮弹性体** | $-\mu\Delta\mathbf{u} - (\lambda+\mu)\nabla(\nabla\cdot\mathbf{u}) = \mathbf{f}$<br>虚功形式：$\int_\Omega \big[2\mu e(\mathbf{u}):e(\mathbf{v}) + \lambda(\nabla\cdot\mathbf{u})(\nabla\cdot\mathbf{v})\big]$ | 微元形变正交拆分为对称应变 $e(\mathbf{u})$ 与反对称刚体旋转 $\boldsymbol{\omega}(\mathbf{u})$；旋度相容律锁住局部旋转，正面积焊接面片杀灭 6 维刚体核 $\mathcal{R}$ | **引理 12.2 与定理 12.6–12.7（Korn 不等式与弹性适定性）**<br>*警示*：仅单点铰接或共线门轴固定（$\mathcal{H}^{n-1}(\Gamma_D)=0$）无法消除刚体旋转零模 |

**通往下游章节的桥梁**：
1. **从“存在粗糙弱解”迈向“自发光滑奇迹”**：本章在 $H^1(\Omega)$ 中找到的弱解究竟有多光滑？在紧随其后的**第 13 章（椭圆正则性阶梯与 De Giorgi–Nash–Moser 理论）**中，我们将看到：当系数光滑时，离散差商法与冻结系数摄动法会把弱解一路托举至 $C^\infty$；而即便在 $A(x)$ 极度破碎不连续的随机复合介质中，De Giorgi 水平集剥洋葱几何依然强迫弱解自动保持 $C^{0,\gamma}$ Hölder 连续！
2. **向非线性、流体与几何分析进军**：把本章闭子空间投影换为闭凸锥单侧投影，立刻开启**第 21 章 §21.1（障碍自由边界与椭圆变分不等式）**；将线性弹性中的体积不可压缩极限连接至速度场，便直通**第 20 章（Navier–Stokes 流体力学 Leray 弱解）**；把二次凸能量升级为曲面面积与流形映照能量，则迈入**第 22 章（极小曲面与调和映照变分学）**；而本章建立的 Ritz–Galerkin 弱形式更为**第 30 章 §30.4（有限元外微分 FEEC）**与**第 31 章 §31.2（变分神经网络 Deep Ritz 方法）**奠定了不可动摇的数学基石。

---

## 精选分层习题

### 第一梯队：物理建模与解析求解

**习题 12.1（高维径向退化导电介质与 Weierstrass 反例的维度门槛）**
考虑 $n$ 维单位球 $B_1(0) \subset \mathbb{R}^n$（$n \ge 2$）与同心内球壳电极 $\overline{B_\delta(0)}$（或单点中心 $x=0$），设各向同性电导率在原点按幂律退化：$a(x) = |x|^\beta$（$\beta \in \mathbb{R}$）。考察泛函

$$
J_\beta[u] := \int_{B_1 \setminus \{0\}} |x|^\beta |\nabla u(x)|^2\,dx,
$$

规定外球面电势 $u|_{\partial B_1} = 1$，且要求函数在原点附近连续并满足中心接地条件 $u(0) = 0$。
1. 通过球极坐标面积元 $\omega_n r^{n-1}\,dr$ 将径向试探函数 $u(x) = \psi(|x|)$ 的能量化为一维积分，求出对应的径向欧拉–拉格朗日常微分方程及其通解 $\psi(r) = c_1 + c_2 r^{2 - n - \beta}$（单独讨论临界幂次 $\beta = 2 - n$）。
2. 证明：当且仅当退化指数满足 **$\beta \ge 2 - n$** 时，$\inf \{J_\beta[u] : u \in C^1(\overline{B_1}),\ u|_{\partial B_1}=1,\ u(0)=0\} = 0$，从而经典的连续极小值解彻底不存在！解释为什么在三维空间 $n=3$ 中，哪怕电导率不退化（$\beta = 0 > 2 - 3 = -1$！），试图把三维连续电势“单点钉死在 $u(0) = 0$”也会重演 Weierstrass 能量归零逃逸（联系第 11 章 §11.1 的 Sobolev 点容量为零性质！）。

> **【思路提示】** 在第 1 问中利用球面平均凸性不等式说明径向对称化不增加能量，极小化可约化为一维泛函 $\omega_n \int_0^1 r^{n-1+\beta}|\psi'(r)|^2\,dr$。在第 2 问中，记权重幂指数 $\alpha = n - 1 + \beta$，当 $\alpha \ge 1$（即 $\beta \ge 2 - n$）时反比积分 $\int_\varepsilon^1 r^{-\alpha}\,dr \to +\infty$（$\varepsilon \downarrow 0$）：对 $\beta > 2-n$ 取平滑化幂次过渡列，对临界情形 $\beta = 2-n$ 取对数势过渡列 $\psi_\varepsilon(r) = \frac{\ln(\max(r,\varepsilon)/\varepsilon)}{\ln(1/\varepsilon)}$（在 $r=\varepsilon$ 处磨光），直接算出 $J_\beta[\psi_\varepsilon] \sim \frac{\omega_n}{\ln(1/\varepsilon)} \to 0$！特别在三维 $n=3, \beta=0$（$\alpha=2 > 1$）时，单点 $\{0\}$ 的 $H^1$-静电容量严格为零，针尖大小的单点接地根本拉不动周围三维连续电势！

**习题 12.2（层状沉积岩地下水渗流的精确折线弱解与有效均质化张量）**
设二维矩形含水层 $\Omega = (0, 1) \times (0, 1)$ 由两层水平岩层拼接而成：下层砂岩 $\Omega_1 = (0,1)\times(0, \frac{1}{2})$ 渗透率为 $k_1 > 0$，上层页岩 $\Omega_2 = (0,1)\times(\frac{1}{2}, 1)$ 渗透率为 $k_2 > 0$（$k_1 \neq k_2$），分界面为 $\Sigma = \{x_2 = \frac{1}{2}\}$。
1. **（纵向串联渗流）** 设上下底面给定水头 $u(x_1, 0) = H_0$，$u(x_1, 1) = 0$，左右侧壁绝水（$\partial_{x_1} u = 0$），无内源 $f = 0$。直接在 $H^1(\Omega)$ 中求出精确分片线性弱解 $u(x_1, x_2)$，验证它在 $x_2 = \frac{1}{2}$ 处满足命题 12.1 的跳变条件，并证明宏观等效纵向渗透率恰为**调和平均值** $k_{\mathrm{eff}}^{\perp} = \left(\frac{1}{2k_1} + \frac{1}{2k_2}\right)^{-1} = \frac{2k_1 k_2}{k_1 + k_2}$。
2. **（斜向折射与各向异性涌现）** 若在无穷大片层状岩体中施加一股平均水力梯度为 $\overline{\nabla u} = (-G_1, -G_2)^\top$（$G_1, G_2 > 0$）的斜向稳定渗流，求砂岩层与页岩层内部的恒定达西流速矢量 $\mathbf{q}^{(1)}, \mathbf{q}^{(2)}$ 及其与界面法向 $\boldsymbol{\nu} = (0, 1)^\top$ 的折射角 $\theta_1, \theta_2$，验证 $\frac{\tan\theta_1}{\tan\theta_2} = \frac{k_1}{k_2}$，并证明两层微观各向同性岩石在宏观平均意义下等效于一块具有**对角各向异性张量** $K_{\mathrm{hom}} = \operatorname{diag}\!\left(\frac{k_1+k_2}{2},\ \frac{2k_1 k_2}{k_1+k_2}\right)$ 的正交异性晶体！

> **【思路提示】** 第 1 问试探仅依赖 $x_2$ 的两段折线函数，由水头连续与法向流量 $-k_1 u_1' = -k_2 u_2' = q_0$ 唯一解出折点水头 $u(x_1, \frac{1}{2}) = \frac{k_1}{k_1 + k_2} H_0$。第 2 问注意平行于层面方向的电场/水头梯度分量在两层中严格相等（$\equiv -G_1$，故横向通量取算术平均 $\frac{k_1+k_2}{2}G_1$），而垂直于层面的通量分量在两层中严格相等（故纵向电导取调和平均），算术-调和均值严格不等（$k_1 \neq k_2$ 时 $\frac{k_1+k_2}{2} > \frac{2k_1 k_2}{k_1+k_2}$）揭示了自然界层状沉积岩宏观各向异性的微观起源！

**习题 12.3（绝热环腔受迫稳态热场与 Fredholm 正交相容性的显式检验）**
设二维圆环域 $\Omega = \{x \in \mathbb{R}^2 : 1 < |x| < 2\}$，考虑非齐次纯 Neumann 泊松边值问题 $-\Delta u = f(r, \theta)$ 于 $\Omega$，$\partial_{\boldsymbol{\nu}} u = g(\theta)$ 于外圆 $|x|=2$，$\partial_{\boldsymbol{\nu}} u = h(\theta)$ 于内圆 $|x|=1$（注意：内圆边界指向圆环区域**外部**即圆心方向的单位外法向为 $\boldsymbol{\nu} = -\mathbf{e}_r$！）。
1. 写出推论 12.1 的精确积分相容性条件（特别小心内圆外法向符号对通量方向的影响！）。
2. 设体热源 $f(r,\theta) = r^{-2}\cos\theta$，内圆绝热 $h(\theta) = 0$，外圆施加周期热流 $g(\theta) = \alpha + \beta\cos\theta$。确定常数 $\alpha \in \mathbb{R}$ 使弱解存在，并在零均值空间 $H^1_\diamond(\Omega)$ 中求出对任意 $\beta \in \mathbb{R}$ 的唯一精确解 $u_\diamond(r, \theta)$。

> **【思路提示】** 注意 $\int_0^{2\pi} \cos\theta\,d\theta = 0$，故体热源 $f$ 与 $\beta\cos\theta$ 的总积分为零，相容性条件 $\int_\Omega f\,dx + \int_{|x|=2} g\,ds + \int_{|x|=1} h\,ds = 0$ 直接锁死外圆常值热流分量必须满足 $4\pi\alpha = 0 \implies \alpha = 0$！随后采用分离变量 $u(r,\theta) = R(r)\cos\theta$ 代入极坐标拉普拉斯方程 $-r^{-1}(r R')' + r^{-2} R = r^{-2}$，观察到常值径向特解 $R_p(r) \equiv 1$ 恰好满足方程，通解为 $R(r) = 1 + c_1 r + c_2 r^{-1}$，结合边界导数 $-R'(1) = 0,\ R'(2) = \beta$ 唯一确定 $c_1, c_2$，并核验 $u_\diamond(r,\theta) = R(r)\cos\theta$ 在圆环上的空间积分均值天然为零。

---

### 第二梯队：几何结构与先验估计证明

**习题 12.4（非线性幂律渗流 $p$-Laplace 方程在自反 Banach 空间上的变分直接法）**
在冰川蠕变力学与非牛顿流体多孔介质渗流中，通量与梯度的幂次成正比：$\mathbf{J} = -|\nabla u|^{p-2}\nabla u$（$1 < p < \infty$），其稳态平衡对应著名的拟线性退化/奇异椭圆方程——**$p$-Laplace 方程**：

$$
-\nabla\cdot\big(|\nabla u|^{p-2}\nabla u\big) = f \quad \text{于 } \Omega, \qquad u = 0 \quad \text{于 } \partial\Omega,
$$

其中 $\Omega \subset \mathbb{R}^n$ 为有界开集，$f \in W^{-1, p'}(\Omega) := (W^{1,p}_0(\Omega))^*$（共轭指数 $\frac{1}{p} + \frac{1}{p'} = 1$）。定义能量泛函 $\mathcal{J}_p[v] := \frac{1}{p}\int_\Omega |\nabla v(x)|^p\,dx - \langle f, v\rangle$（$v \in W^{1,p}_0(\Omega)$）。
1. 结合第 11 章 §11.4 的 $L^p$-Poincaré 不等式 $\|v\|_{L^p(\Omega)} \le C_{P,p}\|\nabla v\|_{L^p(\Omega)}$ 与带 $\varepsilon$ 的 Young 不等式 $ab \le \varepsilon a^p + C_\varepsilon b^{p'}$，严格证明当 $1 < p < \infty$ 时，$\mathcal{J}_p$ 在自反 Banach 空间 $W^{1,p}_0(\Omega)$ 上满足定理 12.1 的全部条件（强制性、严格凸性与强连续性），从而存在**唯一**全局极小点 $u \in W^{1,p}_0(\Omega)$。
2. 证明 $\mathcal{J}_p$ 在 $W^{1,p}_0(\Omega)$ 上处处 Gâteaux 可微，推导一阶变分弱形式 $\int_\Omega |\nabla u|^{p-2}\nabla u\cdot\nabla\varphi\,dx = \langle f, \varphi\rangle$（$\forall \varphi \in W^{1,p}_0(\Omega)$）。
3. **（反例探秘：为什么端点 $p = 1$ 失去自反弱紧性？）** 当 $p \downarrow 1$（全变差图像去噪 TV 模型或肥皂膜小梯度极限 $\int_\Omega |\nabla u|\,dx$）时，空间 $W^{1,1}_0(\Omega)$ **不再是自反空间**！试在一维区间 $(-1, 1)$ 上讨论极小化 $\int_{-1}^1 |u'(x)|\,dx$（受边值 $u(\pm 1) = \pm 1$ 约束）时会发生什么紧性逃逸与非唯一奇观！

> **【思路提示】** 第 1 问严格凸性源于欧氏向量范数 $p$ 次幂 $\xi \mapsto |\xi|^p$（$p>1$）的严格凸性（等号成立当且仅当两向量相等）。第 2 问对 $\frac{1}{p}\frac{|\nabla u + t\nabla\varphi|^p - |\nabla u|^p}{t}$ 利用中值定理与 $|a+tb|^{p-1} \le 2^{p-1}(|a|^{p-1} + |b|^{p-1}) \in L^{p'}$，调用控制收敛定理把求导移入积分号（注意 $1<p<2$ 时在 $\nabla u = \mathbf{0}$ 处单点看似乎奇异，但由于 $|\xi|^p \in C^1(\mathbb{R}^n)$ 在原点导数为零，绝无奇点障碍！）。第 3 问在 $p=1$ 时任何单调递增连续函数 $u$ 只要连接 $(-1,-1)$ 与 $(1,1)$，全变差全都是 $\int_{-1}^1 u'\,dx = 2$，既有无穷多光滑极小解，又有弱星收敛跳向有界变差空间 $BV(-1,1)$ 中阶跃函数的情形！

**习题 12.5（复 Hilbert 空间旋转技巧与声学吸收边界 Helmholtz 方程无条件适定性）**
在声学消音室与电磁雷达隐身涂层散射模拟中，腔体 $\Omega \subset \mathbb{R}^n$（有界连通 Lipschitz 开集）内复值声压振幅 $u \in H^1(\Omega; \mathbb{C})$ 满足高频 Helmholtz 方程及边界 Sommerfeld/Robin 吸波阻抗条件（$k > 0$ 为波数，$\eta > 0$ 为壁面比声导纳）：

$$
\left\{
\begin{aligned}
-\Delta u - k^2 u &= f \quad && \text{于 } \Omega, \\
\nabla u \cdot \boldsymbol{\nu} - i k \eta u &= g \quad && \text{于 } \partial\Omega.
\end{aligned}
\right.
$$

表面上看，内部项 $-k^2 \int_\Omega |u|^2\,dx$ 是危险的负定共振项，对应的复双线性（半双线性）形式

$$
B_{\mathbb{C}}[u, v] := \int_\Omega \nabla u \cdot \overline{\nabla v}\,dx - k^2 \int_\Omega u\,\overline{v}\,dx - i k \eta \int_{\partial\Omega} u\,\overline{v}\,dS
$$

实部 $\operatorname{Re} B_{\mathbb{C}}[u,u] = \|\nabla u\|_{L^2}^2 - k^2\|u\|_{L^2}^2$ **根本不是正定的**！然而物理直觉告诉我们：既然边界吸音棉在持续耗散声能（虚部非零！），腔内绝不可能维持不衰减的自由驻波共振！
1. **（复相位旋转 Lax–Milgram 证法）** 先假设你能证明齐次问题（$f=0, g=0$）仅有零解 $u \equiv 0$：通过取 $v = u$ 分离实部与虚部，利用虚部算出 $u|_{\partial\Omega} = 0$，进而算出 $\nabla u\cdot\boldsymbol{\nu}|_{\partial\Omega} = 0$，结合零延拓到外部后的唯一延拓性质（或先对球体/矩形直接验证，再调用 Fredholm 择一性定理 12.5！）说明对**任意波数 $k > 0$**，该吸波边值问题皆存在**唯一**弱解 $u \in H^1(\Omega; \mathbb{C})$！
2. 若在介质内部还存在微弱粘滞阻尼 $-\Delta u - (k^2 + i k \sigma_0) u = f$（$\sigma_0 > 0$），证明无需借助唯一延拓定理，存在某个复相位旋转因子 $e^{i\vartheta} \in \mathbb{C}$（$|\,e^{i\vartheta}| = 1$），使得旋转后的半双线性型 $\widetilde{B}[u,v] := \operatorname{Re}\big(e^{i\vartheta} B_{\mathbb{C}}[u,v]\big)$ 在整个 $H^1(\Omega;\mathbb{C})$ 上**直接满足严格强制性** $\widetilde{B}[u,u] \ge \alpha(\theta, k, \sigma_0)\|u\|_{H^1}^2$！

> **【思路提示】** 第 1 问对 $B_{\mathbb{C}}[u,u] = 0$ 取虚部当场得到 $-k\eta \int_{\partial\Omega} |u|^2\,dS = 0 \implies u|_{\partial\Omega} = 0$；此时对任意光滑直达边界的测试函数 $v \in C^\infty(\bar{\Omega})$，由边界项与体积分部积分得 $-\Delta u - k^2 u = 0$ 且 $\partial_{\boldsymbol{\nu}} u|_{\partial\Omega} = 0$，将其向 $\mathbb{R}^n \setminus \overline{\Omega}$ 作零延拓 $\tilde{u}$ 后在全空间满足 $-\Delta\tilde{u} - k^2\tilde{u} = 0$（跨 $\partial\Omega$ 零阶与一阶跳跃皆为零！），由第 5 章椭圆内部实解析性知 $\tilde{u} \equiv 0$！再由 Gårding 不等式 + Rellich 紧嵌入调用定理 12.5 第一择一立得唯一可解！第 2 问观察复平面数值域（Numerical Range）：$B_{\mathbb{C}}[u,u] = X - k^2 Y - i(k\sigma_0 Y + k\eta Z)$（其中 $X=\|\nabla u\|_{L^2}^2 \ge 0,\ Y=\|u\|_{L^2}^2 \ge 0,\ Z=\|u\|_{L^2(\partial\Omega)}^2 \ge 0$），整个数值域严格落在复平面下半平面加上正实轴射线内，顺时针转过锐角 $\vartheta \in (0, \pi/2)$（例如令 $\tan\vartheta = \frac{2k}{\sigma_0}$ 或选 $\cos\vartheta > 0, \sin\vartheta > 0$ 使 $-k^2\cos\vartheta + k\sigma_0\sin\vartheta > 0$！）便将整片扇区转进严格右半复平面！

**习题 12.6（Korn 第一不等式最佳常数精确性验证与不可压缩弹性“体积闭锁”鞍点解耦）**
1. **（最佳常数 $2$ 不可改进！）** 定理 12.6 式 (12.50) 给出对一切 $\mathbf{u} \in H^1_0(\Omega;\mathbb{R}^n)$ 有 $\|\nabla\mathbf{u}\|_{L^2}^2 \le 2\|e(\mathbf{u})\|_{L^2}^2$。试证明系数 **$2$ 是全宇宙最佳常数**（即 $\inf_{\mathbf{u} \in H^1_0(\Omega)\setminus\{\mathbf{0}\}} \frac{\|e(\mathbf{u})\|_{L^2}^2}{\|\nabla\mathbf{u}\|_{L^2}^2} = \frac{1}{2}$）！具体做法：在任意开集 $\Omega$ 内取紧支标量流函数 $\psi \in C_c^\infty(\Omega)\setminus\{0\}$，在二维情形（或高维前两个坐标平面）构造**严格无散旋涡位移场** $\mathbf{u}(x) = (-\partial_{x_2}\psi, \partial_{x_1}\psi, 0, \dots, 0)^\top \in C_c^\infty(\Omega;\mathbb{R}^n)$，直接计算其比率！
2. **（橡胶材料的体积闭锁危机与 Herrmann 混合变分形式）** 当弹性材料趋于不可压缩（如天然橡胶或水饱和软骨，泊松比 $\nu_{\mathrm{P}} \uparrow \frac{1}{2}$，第一 Lamé 常数 $\lambda \to +\infty$，而剪切模量 $\mu > 0$ 固定）时，弹性势能 (12.46) 中的体积惩罚项 $\frac{\lambda}{2}\int_\Omega |\nabla\cdot\mathbf{u}|^2\,dx$ 强迫极限解满足不可压缩约束 $\nabla\cdot\mathbf{u} = 0$。解释为什么在低阶 $P_1$ 三角形网格上直接求解式 (12.45) 当 $\lambda \gg \mu$ 时会发生灾难性的**体积闭锁（Volumetric Locking：离散位移几乎被冻死在零附近 $u_h \to \mathbf{0}$！）**？并证明引入静水压力辅助变量 $p := -\lambda\nabla\cdot\mathbf{u}$ 后，原方程组等价于如下系数对 $\lambda \to +\infty$ **一致良态**的鞍点混合变分问题（Herrmann 形式，极限 $\lambda^{-1}=0$ 即退化为第 20 章的线性 Stokes 粘性流方程组！）：

$$
\left\{
\begin{aligned}
\int_\Omega 2\mu\,e(\mathbf{u}) : e(\mathbf{v})\,dx - \int_\Omega p\,(\nabla\cdot\mathbf{v})\,dx &= \int_\Omega \mathbf{f}\cdot\mathbf{v}\,dx, \qquad && \forall \mathbf{v} \in H^1_0(\Omega; \mathbb{R}^n), \\
-\int_\Omega (\nabla\cdot\mathbf{u})\,q\,dx - \frac{1}{\lambda}\int_\Omega p\,q\,dx &= 0, \qquad && \forall q \in L^2_0(\Omega).
\end{aligned}
\right.
$$

> **【思路提示】** 第 1 问直接把 $\nabla\cdot\mathbf{u} = -\partial_{x_1 x_2}^2\psi + \partial_{x_2 x_1}^2\psi = 0$ 代入式 (12.50) 的精确恒等式 $\int |e(\mathbf{u})|^2 = \frac{1}{2}\int |\nabla\mathbf{u}|^2 + \frac{1}{2}\int |\nabla\cdot\mathbf{u}|^2$，瞬间得到等号精确成立 $\int |e(\mathbf{u})|^2 = \frac{1}{2}\int |\nabla\mathbf{u}|^2$！第 2 问采用欧拉公式清点自由度：在含 $V_{\mathrm{int}}$ 个内部顶点的二维全固定三角剖分网格上，连续 $P_1$ 位移共有 $2 V_{\mathrm{int}}$ 个自由度，但三角形单元总数约为 $N_T \approx 2 V_{\mathrm{int}}$（每个单元上 $\nabla\cdot\mathbf{u}_h = \text{const}$ 施加 1 个线性约束！），当 $\lambda \to \infty$ 时约束个数 $\approx 2 V_{\mathrm{int}}$ 追平甚至淹没了全部位移自由度，导致离散无散子空间坍缩为 $\{\mathbf{0}\}$！（破局之道将在第 30 章 §30.4 揭晓：采用满足 Ladyzhenskaya–Babuška–Brezzi inf-sup 条件的 Taylor–Hood $P_2\text{–}P_1$ 混合元！）

---

### 第三梯队：数值算法思想与计算探索

**习题 12.7（高 Péclet 数对流扩散伪震荡的精确谱诊断与最优 SUPG 流线扩散推导）**
考虑一维常系数强对流弱扩散模型问题 $-\varepsilon u''(x) + b u'(x) = 0$（$x \in (0,1),\ \varepsilon > 0,\ b > 0$），给定边界值 $u(0) = 0,\ u(1) = 1$，精确解为指数边界层 $u(x) = \frac{e^{bx/\varepsilon} - 1}{e^{b/\varepsilon} - 1}$。在等距剖分网格 $x_j = j h$（$h = 1/N,\ j=0,\dots,N$）上采用标准连续分片线性 $P_1$ 有限元（等价于中心差分格式）求解节点值 $U_j \approx u(x_j)$。
1. 对内部帽型基函数 $\phi_j(x)$ 精确积分组装离散方程，证明内部节点满足三点常系数差分格式：

$$
-\frac{\varepsilon}{h}(U_{j+1} - 2U_j + U_{j-1}) + \frac{b}{2}(U_{j+1} - U_{j-1}) = 0 \iff (1 - \mathrm{Pe}_h) U_{j+1} - 2 U_j + (1 + \mathrm{Pe}_h) U_{j-1} = 0,
$$

其中无量纲**网格局部 Péclet 数**定义为 $\mathrm{Pe}_h := \frac{b h}{2\varepsilon}$。
2. 求解上述差分方程的特征根 $\rho_1 = 1,\ \rho_2 = \frac{1 + \mathrm{Pe}_h}{1 - \mathrm{Pe}_h}$，写出离散精确解 $U_j = \frac{\rho_2^j - 1}{\rho_2^N - 1}$。由此一针见血地解释：为什么一旦网格不够细使得 **$\mathrm{Pe}_h > 1$**，特征根 $\rho_2 < -1$ 突变为负实数，导致数值解在相邻奇偶网格点之间爆发灾难性的正负锯齿伪震荡？
3. **（流线迎风 Petrov–Galerkin 奇迹）** 将检验函数替换为迎风偏置探针 $\tilde{v}_h = v_h + \tau b v_h'$（等价于给扩散系数加上人工流线粘性 $\tilde{\varepsilon} = \varepsilon + \tau b^2$）。证明：若精选稳定化时间尺度为著名的 **Scharfetter–Gummel / Il'in 最优参数**

$$
\tau_{\mathrm{opt}} := \frac{h}{2b}\left(\coth \mathrm{Pe}_h - \frac{1}{\mathrm{Pe}_h}\right),
$$

则无论网格多粗（哪怕 $\mathrm{Pe}_h = 10^6$！），离散解在所有网格节点上与连续精确解**达到零截断误差完全重合**（$U_j \equiv u(x_j)$）！

> **【思路提示】** 第 1 问注意 $\int_{x_{j-1}}^{x_{j+1}} u_h' \phi_j\,dx = \frac{U_j - U_{j-1}}{h}\cdot\frac{h}{2} + \frac{U_{j+1} - U_j}{h}\cdot\frac{h}{2} = \frac{U_{j+1} - U_{j-1}}{2}$。第 3 问要求修正后的网格 Péclet 数 $\widetilde{\mathrm{Pe}}_h = \frac{b h}{2(\varepsilon + \tau b^2)}$ 对应的离散放大因子 $\tilde{\rho}_2 = \frac{1 + \widetilde{\mathrm{Pe}}_h}{1 - \widetilde{\mathrm{Pe}}_h}$ 恰好等于连续精确解跨越一格的指数放大倍率 $e^{b h / \varepsilon} = e^{2\mathrm{Pe}_h}$！反解方程 $\frac{1 + \widetilde{\mathrm{Pe}}_h}{1 - \widetilde{\mathrm{Pe}}_h} = e^{2\mathrm{Pe}_h}$ 立得 $\widetilde{\mathrm{Pe}}_h = \tanh \mathrm{Pe}_h \iff \widetilde{\mathrm{Pe}}_h^{-1} = \coth\mathrm{Pe}_h$，代入 $\tilde{\varepsilon} = \varepsilon + \tau b^2$ 三行代数即吐出 $\tau_{\mathrm{opt}}$，并观察其在扩散主导极限 $\mathrm{Pe}_h \to 0$（$\tau_{\mathrm{opt}} \sim \frac{h^2}{12\varepsilon} \to 0$）与强对流极限 $\mathrm{Pe}_h \to \infty$（$\tau_{\mathrm{opt}} \to \frac{h}{2b}$，退化为一阶精确迎风！）的无缝过渡！

**习题 12.8（四象限棋盘格复合介质角点奇异指数解析推导与有限元收敛阶退化探索）**
在 §12.2.4 的四象限棋盘格算例中，以十字交点 $(0.5, 0.5)$ 为极坐标原点 $(r, \varphi)$：第一、三象限 $\varphi \in (0, \frac{\pi}{2}) \cup (\pi, \frac{3\pi}{2})$ 电导率为 $a_1 > 0$，第二、四象限 $\varphi \in (\frac{\pi}{2}, \pi) \cup (\frac{3\pi}{2}, 2\pi)$ 电导率为 $a_2 > 0$。寻找局部齐次奇异弱解模态 $u(r, \varphi) = r^\gamma \Phi(\varphi)$（$\gamma > 0$）。
1. 证明：要使 $u \in H^1(B_{R_0}(0))$（有限局部能量），幂指数必须满足 $\gamma > 0$；在每一象限内部 $-\nabla\cdot(a\nabla u) = 0$ 迫使 $\Phi''(\varphi) + \gamma^2 \Phi(\varphi) = 0$。
2. 利用四条半射线 $\varphi = 0, \frac{\pi}{2}, \pi, \frac{3\pi}{2}$ 上的电势连续 $[\Phi] = 0$ 与法向通量连续 $[a \Phi'] = 0$（结合对称约化 $\Phi(\varphi + \pi) = -\Phi(\varphi)$），严格推导出最小奇异幂指数 $\gamma_1 \in (0, 1]$ 满足著名的 **Kellogg 精确超越方程**：

$$
\tan\left(\frac{\pi}{4}\gamma_1\right) = \sqrt{\frac{\min(a_1, a_2)}{\max(a_1, a_2)}} \iff \gamma_1 = \frac{4}{\pi}\arctan\!\left(\sqrt{\frac{\min(a_1, a_2)}{\max(a_1, a_2)}}\right) !
$$

3. 计算当对比度 $a_{\mathrm{high}} / a_{\mathrm{low}} = 100$ 时，$\gamma_1 \approx 0.1269 \ll 1$！解释：既然此时真实弱解仅属于 $H^{1 + \gamma_1 - \varepsilon}(\Omega)$ 而不属于 $H^2(\Omega)$（中心梯度 $|\nabla u| \sim r^{\gamma_1 - 1} = r^{-0.8731}$ 剧烈发散！），根据命题 12.2 的 Céa 引理，均匀加密网格 $h \to 0$ 时 $P_1$ 有限元的能量误差收敛阶会从光滑解的 $O(h^1)$ 暴跌至可怜的 **$O(h^{\gamma_1}) \approx O(h^{0.127})$**！设计一套围绕十字中心 $(0.5, 0.5)$ 按幂律分级的径向网格加密策略 $r_j = (j/N)^\beta$（确定分级指数 $\beta > 1/\gamma_1$），以重获最优收敛阶！

> **【思路提示】** 第 2 问利用反周期对称 $\Phi(\varphi+\pi) = -\Phi(\varphi)$ 以及关于对角线 $\varphi = \frac{\pi}{4}$ 的奇偶对称性：最低阶奇异模在第一象限关于 $\varphi = \frac{\pi}{4}$ 偶对称 $\Phi_1(\varphi) = \cos\big(\gamma(\varphi - \frac{\pi}{4})\big)$，在第二象限关于 $\varphi = \frac{3\pi}{4}$ 奇对称 $\Phi_2(\varphi) = C \sin\big(\gamma(\varphi - \frac{3\pi}{4})\big)$！在交界线 $\varphi = \frac{\pi}{2}$ 处联立连续条件 $\cos(\frac{\pi}{4}\gamma) = -C\sin(\frac{\pi}{4}\gamma)$ 与通量守恒 $-a_1\gamma\sin(\frac{\pi}{4}\gamma) = a_2\gamma C\cos(\frac{\pi}{4}\gamma)$，两式相乘消去 $C$ 当场得到 $\tan^2(\frac{\pi}{4}\gamma) = \frac{a_2}{a_1}$（或 $\frac{a_1}{a_2}$，取主值落在 $(0,1]$ 的分支）！这一显式公式不仅验证了当 $a_1/a_2 \to \infty$ 时 Hölder 指数 $\gamma_1 \sim \frac{4}{\pi}\sqrt{a_{\min}/a_{\max}} > 0$ 严格为正但可任意小（为第 13 章 De Giorgi 定理为什么只能保住某小指数 $C^{0,\gamma}$ 而绝不可能保住 Lipschitz $C^{0,1}$ 提供了无懈可击的铁证！），而且指明了自适应有限元（AFEM）在工程复合结构中的生死价值。
