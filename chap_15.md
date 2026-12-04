# 第 15 章：Hamilton–Jacobi 方程与粘性解——最优控制、动态规划与探针包络几何

> **本章导读**：在上一章（第 14 章）中，我们见证了双曲守恒律 $\partial_t v + \partial_x f(v) = 0$ 在特征线追尾交叉后如何发生“振幅断裂”——物理守恒量跳变生成激波，而分部积分赋予了广义弱解天然的舞台，再由热力学熵增条件裁定唯一物理分支。然而，当我们转向与之对偶的一阶完全非线性 **Hamilton–Jacobi 方程（HJE）**
> $$\partial_t u + H(x, \nabla u) = 0 \qquad \text{或} \qquad H(x, u, \nabla u) = 0$$
> 时，物理图景与分析工具同时遭遇了一场颠覆性的危机：
> 1. **物理与几何层面**：这里的未知场 $u$ 不再是局部守恒密度，而是几何光学波前的**最早到达时间**、分析力学的**主作用量**，或是最优控制系统的**最小代价（值函数）**。当两束光线或两条等耗时的最优路径迎面交汇时，到达时间 $u$ 本身必然保持连续，但其空间梯度 $\nabla u$ 却发生瞬间跳变，在解曲面上雕刻出尖锐的**折角（Kinks）与折痕（Creases / Cut Locus）**。
> 2. **数学分析层面**：哈密顿量 $H(x, \nabla u)$ 对一阶导数 $\nabla u$ 呈强非线性耦合，完全不具备散度结构！我们在第 10、12、14 章赖以生存的“乘光滑检验函数再分部积分把导数挪走”的传统分布弱解套路在此**彻底失灵**。更致命的是，如果退而求其次，仅要求 Lipschitz 函数“几乎处处（a.e.）”满足方程，哪怕最简单的一维程函方程 $|u'|=1$ 也会瞬间涌现出无穷多个怪诞的锯齿折线伪解！
>
> 1983 年，Michael G. Crandall 与 Pierre-Louis Lions（该理论成为 Lions 荣膺 1994 年菲尔兹奖的核心基石之一）提出了一套惊才绝艳的几何破局方案——**粘性解（Viscosity Solutions）**。既然不能靠积分转移导数，那就**靠切触转移导数**：用光滑的 $C^1$ 探针曲面从上方和下方去“内切触碰”长满折角的非光滑解曲面，利用消失粘性正则化 $-\varepsilon\Delta u^\varepsilon$ 在极值点处遗留的单侧不等式记忆，连一阶导数都不求便重建了全局极值比较原理！本章将从 Bellman 动态规划出发，完整呈现这一连接最优控制、辛几何、守恒律对偶、黎曼割迹与现代科学计算的宏大几何理论。

---

## 15.1 Bellman 动态规划原理：从最优控制值函数直接导出 Hamilton–Jacobi–Bellman 方程

### 15.1.1 受控动力系统、运行代价泛函与最优值函数

想象一架无人驾驶飞行器（或远洋无人艇）正在充满复杂急流与涡旋的背景风场 $\mathbf{W}(x)$ 中航行，任务是在燃料消耗、飞行耗时与终端误差之间寻求最佳权衡；或者想象一颗航天器在引力场中通过微调推进器喷射方向实现软着陆。这类问题不再是像第 2、3 章那样“给定固定向量场被动演化”，而是系统在每一瞬间都拥有主动选择**控制策略（Control）**的自由度。

让我们将这一物理场景提炼为标准的有限时域确定性最优控制模型。设空间状态 $y(s) \in \mathbb{R}^n$ 在时间区间 $[t, T]$（$0 \le t \le T$）上的演化受控于常微分方程：

$$\begin{cases}
\dot{y}(s) = f\big(y(s), \alpha(s)\big), & s \in (t, T), \\
y(t) = x \in \mathbb{R}^n,
\end{cases} \tag{15.1}$$

其中：
- $A \subset \mathbb{R}^m$ 为非空紧致**控制集**（例如方向盘转角上下限或推进器最大推力球 $\{ \alpha \in \mathbb{R}^n : |\alpha| \le 1 \}$）；
- 可容许控制空间 $\mathcal{A}_{t,T} := \{ \alpha : [t, T] \to A \mid \alpha(\cdot) \text{ Lebesgue 可测} \}$；
- 速度场 $f : \mathbb{R}^n \times A \to \mathbb{R}^n$ 连续，且对状态变量满足一致 Lipschitz 条件：存在常数 $C_f > 0$，使得对一切 $x, \tilde{x} \in \mathbb{R}^n$ 及 $\alpha \in A$，有
  $$|f(x, \alpha) - f(\tilde{x}, \alpha)| \le C_f |x - \tilde{x}|, \qquad |f(x, \alpha)| \le C_f(1 + |x|).$$
  由常微分方程 Carathéodory 存在唯一性定理，对任意初态 $(x, t)$ 与任意控制输入 $\alpha(\cdot) \in \mathcal{A}_{t,T}$，状态方程 (15.1) 存在唯一的全局绝对连续轨迹 $y_{x,t}^{\alpha}(\cdot) \in W^{1,\infty}([t, T]; \mathbb{R}^n)$。

每一次控制决策都需要付出代价。给定连续的**运行代价率（Running Cost / Lagrangian）** $L : \mathbb{R}^n \times A \to \mathbb{R}$ 与**终端代价（Terminal Cost）** $g : \mathbb{R}^n \to \mathbb{R}$，定义控制策略 $\alpha(\cdot) \in \mathcal{A}_{t,T}$ 从时空起点 $(x,t)$ 出发的总代价泛函为：

$$J_{x,t}[\alpha(\cdot)] := \int_t^T L\big(y(s), \alpha(s)\big)\,ds + g\big(y(T)\big). \tag{15.2}$$

如果我们将目光从“某一条特定轨迹”提升至“全空间所有可能起点的最优潜力”，便自然引出了最优控制论与偏微分方程交汇的灵魂主角——**值函数（Value Function）**：

$$u(x, t) := \inf_{\alpha(\cdot) \in \mathcal{A}_{t,T}} J_{x,t}[\alpha(\cdot)], \qquad (x, t) \in \mathbb{R}^n \times [0, T]. \tag{15.3}$$

由定义立即可知，在终端时刻 $t = T$，积分区间退化为零，值函数精确锚定在终端代价上：$u(x, T) = g(x)$。但在 $t < T$ 时，$\mathcal{A}_{t,T}$ 是一个无穷维可测函数空间，直接靠暴力穷举求下确界无异于大海捞针。大自然究竟用怎样的局部微分法则编排着 $u(x, t)$？

### 15.1.2 Bellman 动态规划原理（DPP）与 HJB 方程的无穷小推导

20 世纪 50 年代，Richard Bellman 指出了一个朴素却具有无穷威力的几何事实：**一条全局最优路径的任何后半截子路径，对于它中途路过的那个状态而言，也必然是最优的！** 否则，在中途节点换乘一条更省钱的后半截路线，就能拼出比原全局最优路线更低的总代价。将这一直觉化为严格的数学语言，便是著名的动态规划原理。

**定理 15.1（Bellman 动态规划原理，Dynamic Programming Principle）**  
在 `§15.1.1` 的基本假设下，对任意 $(x, t) \in \mathbb{R}^n \times [0, T)$ 以及任意中间时刻 $t + \Delta t \in (t, T]$，值函数 $u$ 严格满足半群递推恒等式：

$$u(x, t) = \inf_{\alpha(\cdot) \in \mathcal{A}_{t,T}} \left\{ \int_t^{t + \Delta t} L\big(y(s), \alpha(s)\big)\,ds + u\big(y(t + \Delta t), t + \Delta t\big) \right\}, \tag{15.4}$$

其中 $y(\cdot)$ 为对应于控制 $\alpha(\cdot)$ 且满足 $y(t) = x$ 的状态轨迹（注意花括号内的表达式仅依赖于 $\alpha(\cdot)$ 在短区间 $[t, t+\Delta t]$ 上的限制）。

**【证明几何策略】**  
等式 (15.4) 本质上是可测控制流在中间截面 $s = t + \Delta t$ 处的“因果拼接律”。证明只需双向夹逼：一方面，任何完整策略拆成“前半段 $[t, t+\Delta t]$ + 后半段 $[t+\Delta t, T]$”后，后半段代价必不低于从中间落点 $y(t+\Delta t)$ 重新规划的最优值 $u(y(t+\Delta t), t+\Delta t)$；另一方面，对任意给定的前半段控制，在中点处接上一条 $\varepsilon$-近似最优的后半段控制，即可逼近右端下确界。

**证明**  
记 (15.4) 式右端下确界为 $W(x, t)$。

1. **证 $W(x, t) \le u(x, t)$**：任取完整控制策略 $\alpha(\cdot) \in \mathcal{A}_{t,T}$，记对应轨迹在 $s = t + \Delta t$ 处的状态为 $z = y(t + \Delta t)$。将 $\alpha(\cdot)$ 限制在后半区间 $[t+\Delta t, T]$ 上，得到 $\tilde{\alpha}(\cdot) \in \mathcal{A}_{t+\Delta t, T}$，其从 $(z, t+\Delta t)$ 出发的轨迹恰好与原轨迹重合。按值函数定义 (15.3) 有
   $$u(z, t + \Delta t) \le J_{z, t+\Delta t}[\tilde{\alpha}(\cdot)] = \int_{t+\Delta t}^T L\big(y(s), \alpha(s)\big)\,ds + g\big(y(T)\big).$$
   两边同时加上前半段运行代价 $\int_t^{t+\Delta t} L(y(s), \alpha(s))\,ds$，即得
   $$W(x, t) \le \int_t^{t+\Delta t} L\big(y(s), \alpha(s)\big)\,ds + u\big(y(t+\Delta t), t+\Delta t\big) \le J_{x,t}[\alpha(\cdot)].$$
   对全体 $\alpha(\cdot) \in \mathcal{A}_{t,T}$ 取下确界，立得 $W(x, t) \le u(x, t)$。

2. **证 $u(x, t) \le W(x, t)$**：任取 $\varepsilon > 0$。按 $W(x,t)$ 的下确界定义，存在前半段控制 $\alpha_1(\cdot) \in \mathcal{A}_{t, t+\Delta t}$（引导轨迹到达 $z_1 = y_1(t+\Delta t)$），使得
   $$\int_t^{t+\Delta t} L\big(y_1(s), \alpha_1(s)\big)\,ds + u(z_1, t + \Delta t) \le W(x, t) + \frac{\varepsilon}{2}.$$
   再针对中转状态 $(z_1, t+\Delta t)$，由 $u(z_1, t+\Delta t)$ 的定义，存在后半段控制 $\alpha_2(\cdot) \in \mathcal{A}_{t+\Delta t, T}$，使得 $J_{z_1, t+\Delta t}[\alpha_2(\cdot)] \le u(z_1, t+\Delta t) + \frac{\varepsilon}{2}$。构造拼接控制
   $$\alpha^*(s) := \begin{cases} \alpha_1(s), & s \in [t, t+\Delta t], \\ \alpha_2(s), & s \in (t+\Delta t, T], \end{cases}$$
   显然 $\alpha^*(\cdot) \in \mathcal{A}_{t,T}$ 可测，且总代价满足
   $$u(x, t) \le J_{x,t}[\alpha^*(\cdot)] = \int_t^{t+\Delta t} L\big(y_1(s), \alpha_1(s)\big)\,ds + J_{z_1, t+\Delta t}[\alpha_2(\cdot)] \le W(x, t) + \varepsilon.$$
   令 $\varepsilon \to 0^+$，即证 $u(x, t) \le W(x, t)$。综合两步，定理得证。 $\blacksquare$

现在，让我们在无穷小时间步 $\Delta t \to 0^+$ 上释放定理 15.1 的微分威力！**暂时假设值函数 $u$ 在 $(x, t) \in \mathbb{R}^n \times (0, T)$ 邻域内 $C^1$ 光滑**。若我们在短时间 $[t, t+\Delta t]$ 内保持常值控制 $\alpha(s) \equiv \alpha \in A$，状态轨迹作一阶展开为 $y(t + \Delta t) = x + f(x, \alpha)\Delta t + o(\Delta t)$。将 $u(y(t+\Delta t), t+\Delta t)$ 沿轨迹作一阶泰勒展开并代入 (15.4)：

$$u(x, t) = \inf_{\alpha \in A} \Big\{ L(x, \alpha)\Delta t + u(x, t) + \partial_t u(x, t)\Delta t + f(x, \alpha)\cdot \nabla u(x, t)\Delta t + o(\Delta t) \Big\}.$$

两边消去公共项 $u(x, t)$，同除以正步长 $\Delta t > 0$，再令 $\Delta t \to 0^+$（利用控制集 $A$ 的紧致性将余项一致收拢），我们在一行之内便得到了控制整个最优值场的局部偏微分方程：

$$\partial_t u(x, t) + \min_{\alpha \in A} \Big\{ f(x, \alpha)\cdot \nabla u(x, t) + L(x, \alpha) \Big\} = 0.$$

为了与现代偏微分方程极值原理的符号体系完全接轨，将上式整体乘以 $-1$，利用恒等式 $-\min_{\alpha \in A} \{ \cdots \} = \max_{\alpha \in A} \{ -\cdots \}$，即导出终端值 **Hamilton–Jacobi–Bellman（HJB）方程**：

$$\begin{cases}
-\partial_t u + \max_{\alpha \in A} \Big\{ -f(x, \alpha)\cdot \nabla u - L(x, \alpha) \Big\} = 0, & (x, t) \in \mathbb{R}^n \times (0, T), \\
u(x, T) = g(x), & x \in \mathbb{R}^n.
\end{cases} \tag{15.5}$$

如果引入“距终点剩余时间”变换 $\tau = T - t \in [0, T]$，令正向演化函数 $v(x, \tau) := u(x, T - \tau)$，则 $-\partial_t u = \partial_\tau v$，(15.5) 式立即化为我们熟悉的初值型 **Hamilton–Jacobi 方程**：

$$\partial_\tau v + H(x, \nabla v) = 0 \quad \text{in } \mathbb{R}^n \times (0, T), \qquad v(x, 0) = g(x), \tag{15.6}$$

其中控制哈密顿量 $H : \mathbb{R}^n \times \mathbb{R}^n \to \mathbb{R}$ 定义为

$$H(x, p) := \max_{\alpha \in A} \Big\{ -f(x, \alpha)\cdot p - L(x, \alpha) \Big\}. \tag{15.7}$$

> **【几何透视：控制哈密顿量的天然凸性与闭环反馈导航】**
> 1. **关于动量 $p$ 的天然凸性**：观察 (15.7) 式！无论受控动力学 $f(x, \alpha)$ 和代价 $L(x, \alpha)$ 对控制变量 $\alpha$ 多么怪异、非凸甚至不连续，对固定状态 $x$ 而言，每一族映射 $p \mapsto -f(x, \alpha)\cdot p - L(x, \alpha)$ 都是关于 $p$ 的**仿射线性函数**！而任意一族仿射函数的逐点上确界（$\max_{\alpha \in A}$）在几何上是一簇超平面的**上包络**，因此**控制哈密顿量 $H(x, p)$ 关于梯度变量 $p$ 永远是凸函数**！（唯有在二人零和微分博弈 $\min_\beta \max_\alpha$，即 Hamilton–Jacobi–Isaacs 方程中，$H(x,p)$ 才会丧失凸性。）
> 2. **梯度 $\nabla u$ 作为影子价格与最优反馈罗盘**：一旦求出了值函数 $u(x, t)$，在可微点处，$\nabla u(x, t)$ 度量了“状态偏离一单位所增加的最小未来代价”（经济学中的影子价格 / Pontryagin 极值原理中的协态动量）。控制器无需再解任何全局优化问题，只需在当前位置读取局部梯度，实时选取使 (15.5) 达到最大值的控制律：
>    $$\alpha^*(x, t) \in \operatorname*{arg\,max}_{\alpha \in A} \Big\{ -f(x, \alpha)\cdot \nabla u(x, t) - L(x, \alpha) \Big\}, \tag{15.8}$$
>    即刻实现抵抗扰动的**最优闭环状态反馈控制（Optimal Feedback Synthesis）**！

同理，在两类极其重要的无显式时间依赖（定常自治）物理问题中，Bellman 原理同样直接给出定常 HJB 方程：
- **无限时域折扣代价控制**：极小化 $\int_0^\infty e^{-\lambda s} L(y(s), \alpha(s))\,ds$（折扣率 $\lambda > 0$），在 $[0, \Delta t]$ 上应用 $u(x) = \inf_\alpha \{ \int_0^{\Delta t} e^{-\lambda s} L\,ds + e^{-\lambda \Delta t} u(y(\Delta t)) \}$，展开 $e^{-\lambda \Delta t} = 1 - \lambda \Delta t + o(\Delta t)$ 立得**带正零阶项的定常 HJB 方程**：
  $$\lambda u(x) + H\big(x, \nabla u(x)\big) = 0, \qquad x \in \mathbb{R}^n. \tag{15.9}$$
- **Zermelo 最短时间导航问题（Minimum-Time Problem）**：设航行器在自由海域 $\Omega_{\text{free}} \subset \mathbb{R}^n$ 中具有最大推进速率 $v_0(x) > 0$，背景风流场为 $\mathbf{W}(x)$（满足完全可控条件 $|\mathbf{W}(x)| < v_0(x)$），受控方程为 $\dot{y} = \mathbf{W}(y) + v_0(y)\alpha$（$|\alpha| \le 1$），目标是尽快抵达靶集 $\mathcal{K} \subset \partial\Omega_{\text{free}}$。此时每航行一秒钟消耗的时间代价恒为 $L(x, \alpha) \equiv 1$，终端代价 $g|_{\mathcal{K}} = 0$。代入 (15.7) 计算 $\max_{|\alpha|\le 1} \{ -(\mathbf{W}(x) + v_0(x)\alpha)\cdot \nabla u - 1 \}$（最大值在逆梯度推进 $\alpha^* = -\frac{\nabla u}{|\nabla u|}$ 处取到！），即得各向异性 **Zermelo–Eikonal 程函方程**：
  $$v_0(x)|\nabla u(x)| - \mathbf{W}(x)\cdot \nabla u(x) - 1 = 0 \quad \text{in } \Omega_{\text{free}}, \qquad u = 0 \quad \text{on } \mathcal{K}. \tag{15.10}$$
  当风速归零 $\mathbf{W} \equiv \mathbf{0}$ 且 $v_0(x) = 1/n(x)$ 时，(15.10) 分毫不差地退化为第 3 章 §3.1（几何光学费马原理与程函方程）中的经典光学程函方程 $|\nabla u(x)| = n(x)$！

### 15.1.3 光滑世界里的折角宿命：绕圆湖最短时间导航的双路径竞争奇点

既然从物理模型到偏微分方程 (15.5)–(15.10) 的推导如此丝滑，为什么我们不能满足于经典 $C^1$ 光滑解呢？下面的初等几何实例一针见血地宣告了：**哪怕地形、障碍物边界、控制动力学与代价函数全部 $C^\infty$ 实解析，全局 $C^1$ 经典解也注定在有限远处灰飞烟灭！**

**例 15.1（绕圆形湖泊最短时间导航与背风中轴线折角奇点）**  
设二维平面上有一座半径为 $R > 0$ 的正圆形湖泊障碍 $\mathcal{O} = B_R(0) = \{ (x_1, x_2) \in \mathbb{R}^2 : x_1^2 + x_2^2 < R^2 \}$。无风静水（$\mathbf{W} \equiv \mathbf{0}$，陆地行进速率 $v_0 \equiv 1$），终点码头设在湖西侧正后方的点 $x_{\text{goal}} = (-2R, 0)$。机器人从陆地自由域 $\Omega_{\text{free}} = \mathbb{R}^2 \setminus B_R(0)$ 任意位置 $x = (x_1, x_2)$ 出发，不能下水穿过湖心开集 $B_R(0)$（允许紧贴光滑湖岸 $\partial B_R(0)$ 行走），求抵达 $x_{\text{goal}}$ 的最短时间值函数 $u(x_1, x_2)$。

让我们用纯几何透视解剖 $u(x_1, x_2)$ 的全局地貌：
1. 从终点 $x_{\text{goal}} = (-2R, 0)$ 向圆湖 $\partial B_R(0)$ 作上、下两条切线，切点分别为 $P_\pm = \left(-\frac{R}{2}, \pm \frac{\sqrt{3}}{2}R\right)$，切线段长度为 $\sqrt{(2R)^2 - R^2} = \sqrt{3}R$，圆心角为 $\angle(x_{\text{goal}} O P_\pm) = \frac{\pi}{3}$。
2. 在视线未被湖泊遮挡的西侧与南北开阔区，最短路径就是连接 $x$ 与 $x_{\text{goal}}$ 的欧氏直线段，$u(x) = |x - x_{\text{goal}}|$，处处 $C^\infty$ 光滑（除终点自身圆锥尖点外）。
3. 然而，一旦机器人位于湖东侧的几何阴影区（特别是考察背风对称中轴射线 $\Sigma_{\text{wake}} := \{ (x_1, 0) : x_1 > R \}$ 附近的点 $x = (x_1, x_2)$，$|x_2|$ 很小），直线段被湖水截断！根据凸障碍物测地线原理，局部极短路径恰有**南北两条竞争候选分支**：
   - **北岸绕行分支 $\gamma_+$**：从 $x$ 作北侧切线切湖岸于 $Q_+(x)$，紧贴圆弧 $\widehat{Q_+ P_+}$ 滑行，再沿切线 $P_+ x_{\text{goal}}$ 冲刺抵岸，耗时记为 $T_+(x_1, x_2)$；
   - **南岸绕行分支 $\gamma_-$**：从 $x$ 作南侧切线切湖岸于 $Q_-(x)$，紧贴圆弧 $\widehat{Q_- P_-}$ 滑行，再沿切线 $P_- x_{\text{goal}}$ 冲刺抵岸，耗时记为 $T_-(x_1, x_2)$。

我们在中轴线点 $x_* = (x_1, 0)$（$x_1 > R$）邻域精确计算这两条光滑分支耗时的单侧偏导数！记点 $x_* = (x_1, 0)$ 对圆湖的半张角为 $\theta(x_1) := \arcsin(R / x_1) \in (0, \frac{\pi}{2})$：
- 当 $x = (x_1, x_2)$ 位于北半平面 $x_2 > 0$ 时，北侧路程严格更短，$u(x_1, x_2) = T_+(x_1, x_2)$。在 $x_2 \to 0^+$ 处，出发光线沿北切点 $Q_+(x_1, 0) = \left(\frac{R^2}{x_1}, R\sqrt{1 - R^2/x_1^2}\right)$ 射向 $x_*$，其单位切向量为 $\mathbf{e}_+(x_1) = \big(\cos\theta(x_1),\ -\sin\theta(x_1)\big)$！注意 $T_+$ 沿测地线增长率等于 $+1$，故
  $$\lim_{x_2 \to 0^+} \nabla u(x_1, x_2) = \nabla T_+(x_1, 0) = \big(\cos\theta(x_1),\ -\sin\theta(x_1)\big). \tag{15.11a}$$
- 根据上下镜像对称性 $T_-(x_1, x_2) = T_+(x_1, -x_2)$，当 $x$ 位于南半平面 $x_2 < 0$ 时，南侧绕行严格占优，$u(x_1, x_2) = T_-(x_1, x_2)$，其极限梯度为
  $$\lim_{x_2 \to 0^-} \nabla u(x_1, x_2) = \nabla T_-(x_1, 0) = \big(\cos\theta(x_1),\ +\sin\theta(x_1)\big). \tag{15.11b}$$

看！在中轴射线 $\Sigma_{\text{wake}} = \{(x_1, 0) : x_1 > R\}$ 上的每一点：
1. 南北两条绕湖最优轨迹总耗时严格相等：
   $$u(x_1, 0) = T_+(x_1, 0) = T_-(x_1, 0) = \sqrt{3}R + R\left(\frac{2\pi}{3} - \arccos\frac{R}{x_1}\right) + \sqrt{x_1^2 - R^2},$$
   值函数 $u$ 本身连续拼接，毫无间断；
2. 但横向梯度分量 $\partial_{x_2} u$ 从南侧的 $+\sin\theta(x_1) > 0$ 猛然跳变为北侧的 $-\sin\theta(x_1) < 0$，跳变幅度高达 $2\sin\theta(x_1) = \frac{2R}{x_1} > 0$！在三维图像空间 $(x_1, x_2, u)$ 中，两张满足 $|\nabla T_\pm| = 1$ 的光滑波前曲面相交取小 $u = \min(T_+, T_-)$，在湖后中轴线上隆起一道**向上凸起、向下凹折的尖锐屋脊折角（Upward Ridge / Concave Kink）**！

![图 15.1：Bellman 动态规划无穷小演化步与绕圆湖最短时间双路径竞争折角生成机制](./img/fig_15_1.png)

*图 15.1：Bellman 动态规划局部极值原理与光滑几何中的不可微折角生成机制。(a) 无穷小时间步 $\Delta t$ 内受控轨迹扇向未来等值面的探路择优；(b) 绕圆形湖泊 $\mathcal{O}=B_R(0)$ 抵达西岸码头 $x_{\text{goal}}$ 的等时波前与南北双对称最短路径 $\gamma_\pm$，等值线在东侧背风轴 $\Sigma_{\text{wake}}$ 处发生折角碰撞；(c) 三维值函数曲面 $z=u(x_1,x_2)=\min(T_+, T_-)$ 在全部数据 $C^\infty$ 光滑的条件下自发形成连续不可微的向上屋脊折痕。*

> **【物理洞察：折角不是数学瑕疵，而是“最优策略分岔”的几何签名】**  
> 在第 3 章 §3.3（Charpit–Lagrange 特征带与相空间 Hamilton 正则流）中，如果放任多值拉格朗日投影不管，南北两簇特征光线会彼此穿透形成多值“燕尾（Swallowtail）”焦散面——后面较晚到达的次优光线依然混充在方程解中。而在最优控制与真实首达波前推进中，$\inf_{\alpha}$ 算子像一把无情的剪刀，一旦两束波前在 $\Sigma_{\text{wake}}$ 相遇，较晚到达的后继延伸部分被瞬间剪除吞噬！**折角集恰恰是物理观察者面临“向左走与向右走耗时分毫不差”的对称破缺分水岭**。任何妄图在 $C^1$ 空间里寻找全局 HJB 解的尝试，都在这道不可避免的屋脊面前撞得粉碎。

---

## 15.2 Crandall–Lions 粘性解的几何神来之笔：把导数嫁接给光滑探针！

### 15.2.1 一维程函方程的锯齿伪弱解危机：为什么“几乎处处满足”彻底破产？

既然经典 $C^1$ 光滑性在折角处必然破裂，而值函数 $u$ 通常保持全局 Lipschitz 连续（由 Rademacher 定理，Lipschitz 函数在 $\mathbb{R}^n$ 中几乎处处可微，$u \in W^{1,\infty}$），一个看似顺理成章的退让方案是：**把“处处可微且满足 PDE”放宽为“$u \in W^{1,\infty}(\Omega)$ 连续，且在 Lebesgue 几乎处处意义下满足 $H(x, u, \nabla u) = 0$”**（常称为广义解或几乎处处解）。

然而，下面这个教科书级的灾难反例瞬间击碎了这一幻想。

**例 15.2（一维程函方程的无穷多锯齿折线伪弱解与紧性崩溃）**  
考察一维有界开区间 $\Omega = (-1, 1)$ 上的齐次 Dirichlet 程函边值问题：

$$|u'(x)| - 1 = 0 \quad \text{in } (-1, 1), \qquad u(-1) = u(1) = 0. \tag{15.12}$$

从 `§15.1` 的最短时间控制视角看，(15.12) 描述一个质点在区间 $(-1,1)$ 内以最大速率 $1$ 运动（$\dot{y} = \alpha \in [-1, 1]$，运行代价 $L \equiv 1$），求逃出端点 $\partial\Omega = \{-1, +1\}$ 的**最短逃逸时间**。物理与几何常识异口同声地告诉我们：质点离最近边界的距离就是唯一物理真解——**向上拱起的帐篷函数（Upward Tent）**：

$$u_{\text{phys}}(x) = 1 - |x|, \qquad x \in [-1, 1]. \tag{15.13}$$

它在 $(-1, 0)$ 上斜率为 $+1$，在 $(0, 1)$ 上斜率为 $-1$，仅在区间中点 $x = 0$ 处有一个向上凸起的屋脊折角（在 $x=0$ 处向左逃或向右逃耗时均为 $1$）。

但是，如果只要求 $u \in W_0^{1,\infty}(-1,1)$ 且几乎处处满足 $|u'(x)| = 1$，会发生什么？
1. 首先，把帐篷彻底倒扣过来，令 $\tilde{u}(x) := |x| - 1 = -u_{\text{phys}}(x)$。它在边界处同样满足 $\tilde{u}(\pm 1) = 0$，在 $x \neq 0$ 处同样处处可微且 $|\tilde{u}'(x)| = 1$！可它的物理数值竟是**负时间**！
2. 更可怕的是，对任意正整数 $m \in \mathbb{N}^+$，将 $[-1, 1]$ 等分为 $m$ 个长度为 $2/m$ 的子区间 $[x_{k-1}, x_k]$（$x_k = -1 + \frac{2k}{m}$），在每个子区间上架起一座微缩帐篷：
   $$u_m(x) := \frac{1}{m} - \left| x - \frac{2k - 1 - m}{m} \right|, \qquad x \in [x_{k-1}, x_k],\quad k = 1, \dots, m. \tag{15.14}$$
   容易验证：每一条锯齿折线函数 $u_m \in W_0^{1,\infty}(-1,1)$ 都在除有限个折点 $\{x_k\}$ 外的每一点光滑，斜率恒为 $\pm 1$，完全满足“几乎处处 $|u_m'(x)| = 1$”与边值条件 $u_m(\pm 1) = 0$！
3. **分析学噩梦（一致极限下解集不封闭）**：观察锯齿序列 $\{u_m\}_{m=1}^\infty$ 的振幅 $\|u_m\|_{L^\infty(-1,1)} = \frac{1}{m} \to 0$！当 $m \to \infty$ 时，这串斜率处处为 $\pm 1$ 的“几乎处处弱解”在 $C([-1,1])$ 中**一致收敛于零函数 $u_\infty(x) \equiv 0$**——而零函数的导数恒为 $0$，在任何一点都不满足 $|u_\infty'(x)| = 1$！

为什么会这样？对比第 14 章 §14.1（Rankine–Hugoniot 跳跃条件）：在守恒律 $\partial_t v + \partial_x f(v) = 0$ 中，我们能乘以检验函数 $\varphi \in C_c^\infty$ 分部积分写成 $-\iint (v\partial_t \varphi + f(v)\partial_x \varphi)\,dx\,dt = 0$，折点处的跳跃被散度算子精准捕获为 Dirac 测度约束；而在 $|u'| - 1 = 0$ 中，绝对值套在导数外面，**根本无法分部积分**！有限个折点是零测集，Lebesgue 积分对折角是“向上拱（$\wedge$）”还是“向下凹（$\vee$）”彻底失明！

### 15.2.2 消失粘性极限的曲率记忆：$-\varepsilon\Delta u^\varepsilon$ 如何分辨屋脊与深谷？

既然纯一阶方程在折点处丧失了辨识力，让我们效仿第 14 章 §14.2（消失粘性极限）的物理智慧，回到微观真实世界寻找丢失的物理信息！在无人机导航中，大气永远存在微弱的湍流随机扰动 $\sqrt{2\varepsilon}\,dW_s$（$\varepsilon > 0$ 为微观扩散强度）；由第 29 章 §29.1 将要详述的随机最优控制 Itô 公式，随机热涨落会在一阶 HJB 方程左侧精确添加一项二阶椭圆扩散项 $-\varepsilon\Delta u^\varepsilon$：

$$-\varepsilon \Delta u^\varepsilon + H\big(x, u^\varepsilon, \nabla u^\varepsilon\big) = 0 \quad \text{in } \Omega. \tag{15.15}$$

注意这里的**负号**至关重要！在我们的全局符号契约中，$-\Delta$ 是正椭圆算子（对演化问题 $\partial_t u^\varepsilon - \varepsilon\Delta u^\varepsilon + H(x, \nabla u^\varepsilon) = 0$，唯有 $-\varepsilon\Delta u^\varepsilon$ 对应正向热核平滑，第 6 章 §6.2 已证明 $+\varepsilon\Delta u^\varepsilon$ 会引发逆向热流高频爆炸！）。

让我们先在例 15.2 的一维等价二次程函方程 $(u')^2 - 1 = 0$（注意对非负速率而言，$|u'| - 1 = 0 \iff (u')^2 - 1 = 0$，且 $|\xi| \le 1 \iff \xi^2 \le 1$）上亲眼看看粘性解 $u_\varepsilon$ 长什么样！求解粘性边值问题：

$$-\varepsilon u_\varepsilon''(x) + \big(u_\varepsilon'(x)\big)^2 - 1 = 0 \quad \text{in } (-1, 1), \qquad u_\varepsilon(-1) = u_\varepsilon(1) = 0. \tag{15.16}$$

施行著名的 **Cole–Hopf 指数变换** $w_\varepsilon(x) := \exp\left(-\frac{u_\varepsilon(x)}{\varepsilon}\right) > 0$：求导得 $w_\varepsilon' = -\frac{u_\varepsilon'}{\varepsilon} w_\varepsilon$ 及
$$w_\varepsilon'' = \left(-\frac{u_\varepsilon''}{\varepsilon} + \frac{(u_\varepsilon')^2}{\varepsilon^2}\right) w_\varepsilon = \frac{1}{\varepsilon^2}\Big(-\varepsilon u_\varepsilon'' + (u_\varepsilon')^2\Big) w_\varepsilon = \frac{1}{\varepsilon^2} w_\varepsilon!$$
非线性梯度平方项竟然与二阶导数完美组合成线性常系数椭圆方程 $w_\varepsilon'' - \varepsilon^{-2} w_\varepsilon = 0$，配边值 $w_\varepsilon(\pm 1) = 1$！其唯一解为 $w_\varepsilon(x) = \frac{\cosh(x/\varepsilon)}{\cosh(1/\varepsilon)}$。取对数还原 $u_\varepsilon(x) = -\varepsilon \ln w_\varepsilon(x)$，得到精确解析解：

$$u_\varepsilon(x) = \varepsilon \ln \cosh\left(\frac{1}{\varepsilon}\right) - \varepsilon \ln \cosh\left(\frac{x}{\varepsilon}\right), \qquad x \in [-1, 1]. \tag{15.17}$$

利用渐近展开 $\varepsilon \ln \cosh(\xi/\varepsilon) = |\xi| - \varepsilon \ln 2 + O(\varepsilon e^{-2|\xi|/\varepsilon})$，令 $\varepsilon \to 0^+$，(15.17) 在 $[-1, 1]$ 上以 $O(\varepsilon)$ 的速率**一致收敛于唯一物理帐篷解 $u_{\text{phys}}(x) = 1 - |x|$**！一切锯齿折线 $u_m(x)$ 和倒扣帐篷 $\tilde{u}(x) = |x| - 1$ 全军覆没！

为什么 $-\varepsilon u_\varepsilon''$ 只放行向上拱起的屋脊（$\wedge$），却无情绞杀所有向下凹陷的深谷（$\vee$）？计算 (15.17) 在顶点 $x = 0$ 处的导数与曲率：
$$u_\varepsilon'(0) = 0, \qquad u_\varepsilon''(0) = -\frac{1}{\varepsilon \cosh^2(0)} = -\frac{1}{\varepsilon} \xrightarrow{\varepsilon \to 0^+} -\infty!$$
豁然开朗！在屋脊顶点 $x = 0$ 处，虽然斜率 $u_\varepsilon'(0) = 0$ 看似违背了 $|u'|=1$，但曲线向下剧烈弯曲（$u_\varepsilon''(0) = -1/\varepsilon < 0$），粘性项 $-\varepsilon u_\varepsilon''(0) = +1 > 0$ **精确补足了消失的斜率能量** $(u_\varepsilon'(0))^2 = 1 + \varepsilon u_\varepsilon''(0) = 0$！反观任何向下凹陷的深谷（如 $\tilde{u}(x) = |x| - 1$ 在 $x=0$ 处），若将其磨光，谷底处必有 $u'(0) = 0$ 且向上弯曲 **$u''(0) \sim +1/\varepsilon > 0$**，代入左端得出 $-\varepsilon u''(0) + (u'(0))^2 - 1 \approx -1 + 0 - 1 = -2 \neq 0$——绝对无法平衡方程！

![图 15.2：一维程函方程锯齿伪弱解危机 vs 消失粘性正则化的非对称曲率筛选](./img/fig_15_2.png)

*图 15.2：一维程函方程 $|u'|-1=0$ 的几乎处处弱解非唯一危机与消失粘性极限曲率筛选。(a) 锯齿折线族 $u_m$ 几乎处处斜率为 $\pm 1$ 却一致收敛于非解 $u \equiv 0$，宣告传统 $W^{1,\infty}$ 广义解破产；(b) 正向粘性正则化解 $u_\varepsilon$（$\varepsilon \downarrow 0$）唯一收敛至向上帐篷解 $1-|x|$，放大框揭示屋脊处剧烈负曲率 $u_\varepsilon''<0$ 提供了关键正补偿项 $-\varepsilon u_\varepsilon'' > 0$，而凹谷正曲率因符号冲突被淘汰。*

现在，上演 Crandall 与 Lions 载入数学史册的**“偷天换日（转移导数给光滑探针）”绝技**！  
假设一般方程 $F(x, u, \nabla u) = 0$ 的粘性近似序列 $u^\varepsilon \in C^2(\Omega)$ 满足
$$-\varepsilon \Delta u^\varepsilon + F\big(x, u^\varepsilon, \nabla u^\varepsilon\big) = 0 \quad \text{in } \Omega, \tag{15.18}$$
且当 $\varepsilon \to 0^+$ 时，$u^\varepsilon \to u$ 在 $\Omega$ 内局部一致收敛。极限函数 $u$ 本身在折角处不可导，$\nabla u^\varepsilon$ 与 $\Delta u^\varepsilon$ 在折角处甚至震荡或爆破，根本没法直接对 (15.18) 取极限。怎么办？

我们**不碰 $u$ 的导数**，而是拿一个完全已知、极其温顺的光滑检验函数（光滑探针）$\varphi \in C^2(\Omega)$ 去探测 $u$！
1. **上方探针内切测试**：设 $u - \varphi$ 在某内点 $x_0 \in \Omega$ 取得**严格局部最大值**（几何上：将 $\varphi$ 上下平移使其在 $x_0$ 处贴合 $u(x_0)$ 后，光滑曲面 $\varphi$ 在局部**位于 $u$ 的上方**并从上方切触 $u$）。  
   既然 $u^\varepsilon \to u$ 一致收敛，微扰后的连续函数族 $u^\varepsilon - \varphi$ 必然在 $x_0$ 附近的某点 $x_\varepsilon \in \Omega$ 取得局部最大值，且当 $\varepsilon \to 0^+$ 时 $x_\varepsilon \to x_0$！  
   在光滑函数 $u^\varepsilon - \varphi$ 的局部极大值点 $x_\varepsilon$ 处，微积分一阶、二阶极值必要条件立威：
   $$\nabla u^\varepsilon(x_\varepsilon) = \nabla \varphi(x_\varepsilon), \qquad D^2 u^\varepsilon(x_\varepsilon) \le D^2 \varphi(x_\varepsilon) \implies \Delta u^\varepsilon(x_\varepsilon) \le \Delta \varphi(x_\varepsilon).$$
   将此二式代入粘性 PDE (15.18) 在 $x_\varepsilon$ 处的值：
   $$F\big(x_\varepsilon, u^\varepsilon(x_\varepsilon), \nabla\varphi(x_\varepsilon)\big) = \varepsilon \Delta u^\varepsilon(x_\varepsilon) \le \varepsilon \Delta \varphi(x_\varepsilon)! \tag{15.19}$$
   屏住呼吸看右端：**$\varphi \in C^2(\Omega)$ 是事先固定的光滑探针**，$\Delta\varphi(x_\varepsilon)$ 完全有界！因此当 $\varepsilon \to 0^+$ 时，$\varepsilon \Delta\varphi(x_\varepsilon) \to 0$，左端由 $F$ 的连续性直接收敛，瞬间留下一条**完全不含 $u$ 的任何导数、甚至连 $\varphi$ 的二阶导数也彻底蒸发**的单侧不等式：
   $$F\big(x_0, u(x_0), \nabla\varphi(x_0)\big) \le 0! \tag{15.20a}$$
2. **下方探针内切测试**：完全对偶地，设 $u - \varphi$ 在 $x_0 \in \Omega$ 取得**严格局部最小值**（光滑探针 $\varphi$ 从**下方**托住并切触 $u$）。则在近似局部极小点 $\tilde{x}_\varepsilon \to x_0$ 处有 $\nabla u^\varepsilon(\tilde{x}_\varepsilon) = \nabla\varphi(\tilde{x}_\varepsilon)$ 且 $\Delta u^\varepsilon(\tilde{x}_\varepsilon) \ge \Delta\varphi(\tilde{x}_\varepsilon)$，代入 (15.18) 并令 $\varepsilon \to 0^+$，立即留下反向单侧不等式：
   $$F\big(x_0, u(x_0), \nabla\varphi(x_0)\big) \ge 0! \tag{15.20b}$$

更美妙的是，既然极限不等式 (15.20a)–(15.20b) 中只出现了探针的一阶梯度 $\nabla\varphi(x_0)$，利用光滑逼近即可将检验函数类从 $C^2(\Omega)$ 自然放宽到全体 $C^1(\Omega)$！

### 15.2.3 粘性下解、粘性上解与次微分/超微分射流（Sub-/Super-jets）

我们将上述从消失粘性极限中提炼出的纯几何切触判据，正式升华为现代一阶非线性偏微分方程的标准解定义。为兼顾后续半连续包络方法，我们直接对半连续函数给出最一般的表述（当 $u \in C(\Omega)$ 连续时，它同时是上半连续与下半连续的）。

回忆：函数 $u : \Omega \to \mathbb{R}$ 称为**上半连续的**（记作 $u \in \operatorname{USC}(\Omega)$），若对任意 $x_0 \in \Omega$ 有 $\limsup_{x \to x_0} u(x) \le u(x_0)$（等价于上方水平集闭，在紧集上必能取到最大值）；称为**下半连续的**（记作 $u \in \operatorname{LSC}(\Omega)$），若 $\liminf_{x \to x_0} u(x) \ge u(x_0)$（在紧集上必能取到最小值）。

**定义 15.1（Crandall–Lions 粘性下解、粘性上解与粘性解）**  
设 $\Omega \subset \mathbb{R}^n$ 为开集，非线性函数 $F : \Omega \times \mathbb{R} \times \mathbb{R}^n \to \mathbb{R}$ 连续。考察一阶完全非线性偏微分方程
$$F\big(x, u(x), \nabla u(x)\big) = 0 \quad \text{in } \Omega. \tag{15.21}$$
1. **粘性下解（Viscosity Subsolution）**：函数 $u \in \operatorname{USC}(\Omega)$ 称为 (15.21) 的粘性下解，若对任意光滑探针函数 $\varphi \in C^1(\Omega)$，只要差函数 $u - \varphi$ 在某内点 $x_0 \in \Omega$ 取得**局部最大值**，就有
   $$F\big(x_0, u(x_0), \nabla \varphi(x_0)\big) \le 0. \tag{15.22a}$$
2. **粘性上解（Viscosity Supersolution）**：函数 $v \in \operatorname{LSC}(\Omega)$ 称为 (15.21) 的粘性上解，若对任意光滑探针函数 $\varphi \in C^1(\Omega)$，只要差函数 $v - \varphi$ 在某内点 $x_0 \in \Omega$ 取得**局部最小值**，就有
   $$F\big(x_0, v(x_0), \nabla \varphi(x_0)\big) \ge 0. \tag{15.22b}$$
3. **粘性解（Viscosity Solution）**：连续函数 $u \in C(\Omega)$ 称为 (15.21) 的粘性解，若它同时是 (15.21) 的粘性下解与粘性上解。

对于含时间的演化型 Hamilton–Jacobi 方程 $\partial_t u + H(x, u, \nabla u) = 0$（在时空柱体 $\Omega_T = \Omega \times (0, T)$ 内），只需把空间内点 $x_0$ 换作时空内点 $(x_0, t_0) \in \Omega_T$，把探针换作 $\varphi \in C^1(\Omega_T)$：当 $u - \varphi$ 在 $(x_0, t_0)$ 局部最大时要求 $\partial_t \varphi(x_0, t_0) + H(x_0, u(x_0, t_0), \nabla\varphi(x_0, t_0)) \le 0$（粘性下解）；局部最小时要求 $\ge 0$（粘性上解）。（同理，对 `§15.1` 的终端值 HJB 方程 $-\partial_t u + H(x, \nabla u) = 0$，局部最大对应 $-\partial_t \varphi + H(x_0, \nabla\varphi) \le 0$。）

> **【几何透视：切勿混淆“下解/上解”与“上探针/下探针”的交叉配对！】**  
> 初学者最容易犯的直觉错误是：“下解不就应该从下方去测吗？”恰恰相反——**粘性下解必须用上方探针去压，粘性上解必须用下方探针去顶！**  
> 为什么？请联想第 5 章 §5.2（调和函数极值原理）中的次调和函数（Subharmonic，$-\Delta u \le 0$，椭圆下解）：下解的意思是它满足比较原理 $u \le v$，它的图像像一根绷紧向下垂的软绳，**绝不允许在内部鼓起一座违反曲率限额的山峰**！要想揪出它有没有违规向上鼓包，你当然得拿一块光滑天花板 $\varphi$ **从上方降下来触碰它的最高峰**（即找 $u - \varphi$ 的局部最大值点，不妨平移常数令 $\varphi(x_0) = u(x_0)$，则局部有 $u(x) \le \varphi(x)$，$\varphi$ 位于 $u$ 上方！）。反之，粘性上解 $v$ 绝不允许违规向下塌陷成深坑，所以必须拿一块光滑地板 $\varphi$ **从下方升上去顶住它的最低谷**（局部 $v(x) \ge \varphi(x)$）。

为了在每一点 $x_0$ 把“所有能从上方或下方触碰 $u$ 的光滑探针斜率集合”一次性显影出来，我们引入非光滑分析中的**一阶射流锥（First-Order Semijets）**。

**定义 15.2（一阶超微分射流 $D^+ u(x_0)$ 与次微分射流 $D^- u(x_0)$）**  
设 $u : \Omega \to \mathbb{R}$ 为任意有限值函数，$x_0 \in \Omega$。
1. $u$ 在 $x_0$ 处的**超微分集（Superdifferential / First-order Superjet）**定义为所有能张起局部上切超平面的斜率向量集合：
   $$D^+ u(x_0) := \left\{ p \in \mathbb{R}^n : \limsup_{x \to x_0} \frac{u(x) - u(x_0) - p\cdot(x - x_0)}{|x - x_0|} \le 0 \right\}; \tag{15.23a}$$
2. $u$ 在 $x_0$ 处的**次微分集（Subdifferential / First-order Subjet）**定义为所有能托起局部下切超平面的斜率向量集合：
   $$D^- u(x_0) := \left\{ p \in \mathbb{R}^n : \liminf_{x \to x_0} \frac{u(x) - u(x_0) - p\cdot(x - x_0)}{|x - x_0|} \ge 0 \right\}. \tag{15.23b}$$
（对演化函数 $u(x,t)$，时空射流 $D^+_{x,t} u(x_0, t_0), D^-_{x,t} u(x_0, t_0) \subset \mathbb{R}^n \times \mathbb{R}$ 完全类似定义，只需将内积换为 $p\cdot(x-x_0) + q(t-t_0)$、分母换为 $|x-x_0| + |t-t_0|$。）

下面的基本命题打通了“光滑测试函数切触”与“切平面射流几何”之间的双向字典，并确认粘性解严格相容于经典微积分。

**命题 15.1（光滑探针切触—射流等价定理与经典相容性）**  
设 $u \in C(\Omega)$，$x_0 \in \Omega$。则：
1. **探针与射流等价性**：向量 $p \in D^+ u(x_0)$ 当且仅当存在光滑函数 $\varphi \in C^1(\Omega)$，使得 $\varphi(x_0) = u(x_0)$、$\nabla\varphi(x_0) = p$，且 $u - \varphi$ 在 $x_0$ 处取得**严格局部最大值**（对一切 $x \in \Omega \setminus \{x_0\}$ 局部成立 $u(x) < \varphi(x)$）。对偶地，$p \in D^- u(x_0)$ 当且仅当存在 $\varphi \in C^1(\Omega)$ 使得 $\varphi(x_0) = u(x_0)$、$\nabla\varphi(x_0) = p$，且 $u - \varphi$ 在 $x_0$ 处取得**严格局部最小值**。  
   从而，$u$ 是 $F(x, u, \nabla u) = 0$ 的粘性解，**当且仅当**对一切 $x_0 \in \Omega$：
   $$\forall p \in D^+ u(x_0),\quad F(x_0, u(x_0), p) \le 0; \qquad \text{且} \qquad \forall q \in D^- u(x_0),\quad F(x_0, u(x_0), q) \ge 0. \tag{15.24}$$
2. **闭凸性**：对任意 $x_0 \in \Omega$，$D^+ u(x_0)$ 与 $D^- u(x_0)$ 均为 $\mathbb{R}^n$ 中的闭凸集（允许为空集 $\emptyset$！）。
3. **双侧非空即经典可微**：$D^+ u(x_0)$ 与 $D^- u(x_0)$ **同时非空**，当且仅当 $u$ 在 $x_0$ 处经典 Fréchet 可微；且此时二者坍缩为同一个单点集：
   $$D^+ u(x_0) = D^- u(x_0) = \{\nabla u(x_0)\}. \tag{15.25}$$
   特别地：（a）任何经典 $C^1(\Omega)$ 解必是粘性解；（b）任何粘性解在它的每一个可微点 $x_0$ 处都精确满足经典方程 $F(x_0, u(x_0), \nabla u(x_0)) = 0$！

**证明**  
1. **光滑探针 $\implies$ 射流**：若 $u - \varphi$ 在 $x_0$ 取得局部最大值且 $\nabla\varphi(x_0) = p$，由 $\varphi \in C^1$ 的泰勒展开 $\varphi(x) - \varphi(x_0) = p\cdot(x-x_0) + o(|x-x_0|)$，对近旁 $x \neq x_0$ 有
   $$u(x) - u(x_0) \le \varphi(x) - \varphi(x_0) = p\cdot(x - x_0) + o(|x - x_0|),$$
   除以 $|x - x_0|$ 取上极限即得 $p \in D^+ u(x_0)$。  
   **射流 $\implies$ 严格光滑探针（精巧径向包络构造）**：反之，设 $p \in D^+ u(x_0)$。定义径向误差模函数
   $$\rho(r) := \sup_{0 < |x - x_0| \le r} \max\left\{ \frac{u(x) - u(x_0) - p\cdot(x - x_0)}{|x - x_0|},\ 0 \right\}, \qquad r > 0.$$
   由 (15.23a) 知 $\rho(r) \ge 0$ 单调不减，且 $\lim_{r \to 0^+} \rho(r) = 0$。令 $\tilde{\rho}(r) := \frac{1}{r}\int_r^{2r} \rho(s)\,ds + r$（$r > 0$，$\tilde{\rho}(0)=0$），由 $\rho$ 单调不减知 $\tilde{\rho}(r) \ge \rho(r) + r$ 在 $(0, \infty)$ 上连续且 $\lim_{r\to 0^+} \tilde{\rho}(r) = 0$。再积分构造径向惩罚帽：
   $$\Psi(r) := \int_0^{2r} \tilde{\rho}(s)\,ds \quad (r \ge 0), \qquad \varphi(x) := u(x_0) + p\cdot(x - x_0) + \Psi(|x - x_0|).$$
   检验 $\varphi$ 的光滑性与严格上切性：因 $\Psi'(r) = 2\tilde{\rho}(2r)$ 满足 $\lim_{r\to 0^+} \Psi'(r) = 0$ 且 $\lim_{r\to 0^+} \frac{\Psi(r)}{r} = 0$，复合函数 $x \mapsto \Psi(|x - x_0|)$ 在包含 $x_0$ 在内的全空间上属于 $C^1(\mathbb{R}^n)$，且在 $x_0$ 处梯度精确为零！故 $\varphi \in C^1(\Omega)$，$\varphi(x_0) = u(x_0)$，$\nabla\varphi(x_0) = p$。另一方面，对一切 $0 < |x - x_0| = r$，有 $\Psi(r) \ge \int_r^{2r} (\rho(s) + s)\,ds \ge r\rho(r) + \frac{3}{2}r^2 > r\rho(r)$，从而
   $$u(x) \le u(x_0) + p\cdot(x - x_0) + r\rho(r) < u(x_0) + p\cdot(x - x_0) + \Psi(r) = \varphi(x),$$
   故 $u - \varphi$ 在 $x_0$ 取得**严格局部最大值**！（这同时证明了：在定义 15.1 中，“局部极值”与“严格局部极值”完全等价！）
2. **闭凸性**：对 $p_1, p_2 \in D^+ u(x_0)$ 及 $\theta \in [0, 1]$，将对应差商不等式按 $(1-\theta)$ 与 $\theta$ 凸组合立得 $(1-\theta)p_1 + \theta p_2 \in D^+ u(x_0)$；对收敛列 $p_k \to p$，利用 $|(p_k - p)\cdot\frac{x-x_0}{|x-x_0|}| \le |p_k - p|$ 立得闭性。
3. **双侧非空 $\iff$ 可微**：若 $p \in D^+ u(x_0)$ 且 $q \in D^- u(x_0)$，将 (15.23a) 与 (15.23b) 相减得对一切单位方向 $\mathbf{e} \in S^{n-1}$，令 $x = x_0 + r\mathbf{e}$（$r \to 0^+$）：
   $$(q - p)\cdot \mathbf{e} \le \liminf_{r\to 0^+} \frac{u(x_0+r\mathbf{e}) - u(x_0) - p\cdot(r\mathbf{e})}{r} \le \limsup_{r\to 0^+} \frac{u(x_0+r\mathbf{e}) - u(x_0) - p\cdot(r\mathbf{e})}{r} \le 0.$$
   取 $\mathbf{e} = \frac{q - p}{|q - p|}$（若 $q \neq p$）即得 $|q - p| \le 0 \implies p = q$！再把 $p = q$ 代回 (15.23a)–(15.23b)，上下极限同为零，即 $\lim_{x\to x_0} \frac{|u(x)-u(x_0)-p\cdot(x-x_0)|}{|x-x_0|} = 0$，$u$ 在 $x_0$ 经典可微且 $\nabla u(x_0) = p$。此时由 (15.24) 同时成立 $F(x_0, u(x_0), \nabla u(x_0)) \le 0$ 与 $\ge 0$，必有等式 $F = 0$。 $\blacksquare$

现在，让我们用命题 15.1 的射流显微镜重新审判 `§15.2.1` 一维程函方程 $F(p) := |p| - 1 = 0$ 的真假美猴王：
- **真帐篷解 $u_{\text{phys}}(x) = 1 - |x|$**：在光滑开段 $x \in (-1,0) \cup (0,1)$ 上，$|u_{\text{phys}}'(x)| - 1 = 0$。唯独考察顶点 $x_0 = 0$：
  - **超微分集（上探针斜率锥）**：所有能从上方压住帐篷顶点的切线斜率充满闭区间 $D^+ u_{\text{phys}}(0) = [-1, 1]$。逐一检验下解不等式：对**每一个** $p \in [-1, 1]$，都有 $F(p) = |p| - 1 \le 0$！**满分通过！**
  - **次微分集（下探针斜率锥）**：没有任何一根光滑曲线能从尖尖的帐篷内侧下方托住顶点而不刺穿两侧斜坡！故 **$D^- u_{\text{phys}}(0) = \emptyset$（空集）**！逻辑学上，“对空集中的每一个元素都满足 $F(q) \ge 0$”**空真成立（Vacuously True）**！**满分通过！**
  因此，$u_{\text{phys}}(x) = 1 - |x|$ 是毫无疑义的粘性解！
- **倒扣帐篷伪解 $\tilde{u}(x) = |x| - 1$ 与一切锯齿伪解 $u_m(x)$**：任何异于 $1 - |x|$ 的锯齿折线（满足 $u(\pm 1)=0$ 且斜率为 $\pm 1$）必然在 $(-1, 1)$ 内部至少拥有一个**V 字形凹谷底点 $x_{\text{valley}}$**（在 $\tilde{u}$ 中即 $x_{\text{valley}} = 0$）。在谷底处，$D^+ u(x_{\text{valley}}) = \emptyset$（所以它们其实是**粘性下解**，这也印证了它们全都位于真解 $1 - |x|$ 的下方！），但它们的次微分集却张开为 $D^- u(x_{\text{valley}}) = [-1, 1]$！只需取一根水平下探针 $\varphi(x) \equiv u(x_{\text{valley}})$（对应 $q = 0 \in D^- u(x_{\text{valley}})$），代入上解判据立即算出：
  $$F(0) = |0| - 1 = -1 < 0 \quad (\text{严厉违背上解要求 } F(q) \ge 0\text{！}).$$
  **一击必杀！** 无穷多个锯齿伪解在水平下探针的轻轻一顶之下全部现出原形、悉数出局！

![图 15.3：Crandall–Lions 光滑探针上下切触几何与超微分/次微分射流锥 $(D^+ u, D^- u)$](./img/fig_15_3.png)

*图 15.3：Crandall–Lions 粘性解的光滑探针上下切触几何与一阶射流测试判据。(a1–a2) 物理帐篷解 $u(x)=1-|x|$ 在顶点 $x_0=0$ 处的超微分上切斜率扇 $D^+ u(0)=[-1,1]$ 全部满足 $|p|-1 \le 0$，而次微分集为空 $D^- u(0)=\emptyset$，双双通过粘性检验；(b1–b2) 凹谷伪解 $\tilde{u}(x)=|x|-1$ 在谷底被水平下切抛物线探针 $\psi_0$（斜率 $0 \in D^- \tilde{u}(0)$）捕获，因 $|0|-1=-1<0$ 违背粘性上解不等式而被精准剔除。*

> **【重要警示：粘性解对“方程整体乘 $-1$”高度敏感！】**  
> 在经典 $C^1$ 微积分中，方程 $|u'| - 1 = 0$ 与 $-|u'| + 1 = 0$ 完全等价。但在粘性解理论中，**将方程两边同乘 $-1$ 会颠倒消失粘性算子 $-\varepsilon\Delta u^\varepsilon$ 的相对符号（相当于反转时间箭头！）**！试检验 $G(p) := -|p| + 1 = 0$：其唯一粘性解恰恰变成了倒扣帐篷 $\tilde{u}(x) = |x| - 1$（物理上对应**最大化**负代价或反向逃逸问题）！因此，书写粘性解方程时，必须严格遵守 `§15.1`–`§15.2.2` 由正向热扩散 $-\varepsilon\Delta u$ 与动态规划锁定的标准正定符号约定。

### 15.2.4 一致收敛稳定性定理与 Bellman 值函数的直接粘性验证

粘性解定义不仅消灭了伪解，还兵不血刃地修复了 `§15.2.1` 中几乎处处弱解最致命的软肋——**一致极限下的紧致稳定性**：在经典 PDE 中，要对非线性项 $F(x, u_k, \nabla u_k)$ 取极限，通常必须费尽九牛二虎之力证明梯度序列 $\{\nabla u_k\}$ 强收敛；而在粘性解框架下，**由于导数早已嫁接在固定探针 $\varphi$ 身上，只需原函数序列 $u_k$ 本身在 $C^0$ 范数下局部一致收敛，粘性解性质便自动遗传给极限函数！**

**命题 15.2（粘性解在局部一致收敛下的稳定性定理）**  
设函数序列 $\{u_k\}_{k=1}^\infty \subset C(\Omega)$ 分别是连续方程族 $F_k(x, u_k, \nabla u_k) = 0$ 在 $\Omega$ 内的粘性下解（或粘性上解、粘性解）。若当 $k \to \infty$ 时：
1. $u_k \to u$ 在 $\Omega$ 的任意紧子集上一致收敛；
2. $F_k \to F$ 在 $\Omega \times \mathbb{R} \times \mathbb{R}^n$ 的任意紧子集上一致收敛；

则极限函数 $u \in C(\Omega)$ 必是极限方程 $F(x, u, \nabla u) = 0$ 在 $\Omega$ 内的粘性下解（或粘性上解、粘性解）。

**证明**  
仅证粘性下解情形（上解同理）。任取 $\varphi \in C^1(\Omega)$ 使得 $u - \varphi$ 在 $x_0 \in \Omega$ 取得局部最大值。由命题 15.1 证明中的径向扰动技巧，不妨设 $x_0$ 是 $u - \varphi$ 在某紧闭球 $\bar{B}_r(x_0) \subset \Omega$ 上的**唯一严格最大值点**：对一切 $x \in \bar{B}_r(x_0) \setminus \{x_0\}$ 有 $(u - \varphi)(x) < (u - \varphi)(x_0)$。

取任意小半径 $\delta \in (0, r)$，紧球壳 $K_\delta := \bar{B}_r(x_0) \setminus B_\delta(x_0)$ 上连续函数 $u - \varphi$ 的最大值严格小于 $(u-\varphi)(x_0)$，记间隙为 $2\eta_\delta := (u-\varphi)(x_0) - \max_{K_\delta}(u-\varphi) > 0$。因 $u_k \to u$ 在 $\bar{B}_r(x_0)$ 上一致收敛，当 $k$ 充分大时，$\|u_k - u\|_{L^\infty(\bar{B}_r(x_0))} < \frac{\eta_\delta}{2}$，从而对一切 $x \in K_\delta$ 有
$$(u_k - \varphi)(x) < (u - \varphi)(x) + \frac{\eta_\delta}{2} \le (u - \varphi)(x_0) - \frac{3\eta_\delta}{2} < (u_k - \varphi)(x_0) - \eta_\delta.$$
这意味着 $u_k - \varphi$ 在闭球 $\bar{B}_r(x_0)$ 上的最大值点 $x_k$ **绝不可能落在外球壳 $K_\delta$ 中**，必有 $x_k \in B_\delta(x_0)$（严格位于开球内部，且由 $\delta$ 任意性知 $\lim_{k\to\infty} x_k = x_0$）！

既然 $x_k$ 是 $u_k - \varphi$ 的内部局部最大值点，而 $u_k$ 是 $F_k = 0$ 的粘性下解，直接套用定义 15.1 得
$$F_k\big(x_k, u_k(x_k), \nabla\varphi(x_k)\big) \le 0.$$
令 $k \to \infty$，因 $x_k \to x_0$、$u_k(x_k) \to u(x_0)$、$\nabla\varphi(x_k) \to \nabla\varphi(x_0)$（$\varphi \in C^1$！）且 $F_k \to F$ 局部一致收敛，取极限立得 $F(x_0, u(x_0), \nabla\varphi(x_0)) \le 0$。 $\blacksquare$

作为本节的高潮收官，我们兑现 `§15.1` 许下的诺言：**无需对值函数 $u(x,t)$ 的可微性做任何先验假设**，仅凭 Bellman 动态规划原理（定理 15.1），十行之内严格证出最优控制值函数天生就是 HJB 方程的粘性解！

**定理 15.2（最优控制值函数的粘性解存在性定理）**  
在 `§15.1.1` 的假设下（设 $L, g$ 有界且一致连续，易由 Gronwall 不等式验证值函数 $u \in C(\mathbb{R}^n \times [0, T])$），由 (15.3) 定义的最优控制值函数 $u(x,t)$ 是终端值 HJB 方程 (15.5) 在 $\mathbb{R}^n \times (0, T)$ 内的**粘性解**。

**证明**  
记 $H(x, p) = \max_{\alpha \in A} \{ -f(x, \alpha)\cdot p - L(x, \alpha) \}$。

1. **验证粘性下解**：设 $\varphi \in C^1(\mathbb{R}^n \times (0, T))$ 使得 $u - \varphi$ 在内点 $(x_0, t_0) \in \mathbb{R}^n \times (0, T)$ 取得局部最大值；平移常数不妨设 $u(x_0, t_0) = \varphi(x_0, t_0)$，且在 $(x_0, t_0)$ 的某时空邻域 $\mathcal{N}$ 内恒有 $u(x, t) \le \varphi(x, t)$。  
   任取固定常值控制 $\alpha \in A$，令 $y(s)$ 为满足 $\dot{y}(s) = f(y(s), \alpha)$、$y(t_0) = x_0$ 的轨迹。当步长 $\Delta t > 0$ 充分小时，$(y(t_0 + \Delta t), t_0 + \Delta t) \in \mathcal{N}$，故 $u(y(t_0 + \Delta t), t_0 + \Delta t) \le \varphi(y(t_0 + \Delta t), t_0 + \Delta t)$。由 Bellman 动态规划恒等式 (15.4)（以特定常控制 $\alpha$ 上界化下确界）：
   $$\varphi(x_0, t_0) = u(x_0, t_0) \le \int_{t_0}^{t_0 + \Delta t} L\big(y(s), \alpha\big)\,ds + u\big(y(t_0 + \Delta t), t_0 + \Delta t\big) \le \int_{t_0}^{t_0 + \Delta t} L\big(y(s), \alpha\big)\,ds + \varphi\big(y(t_0 + \Delta t), t_0 + \Delta t\big).$$
   看！不可微的 $u$ 已经彻底退场，不等式两端只剩下光滑探针 $\varphi \in C^1$！移项除以 $\Delta t > 0$ 并利用链式法则令 $\Delta t \to 0^+$：
   $$-\partial_t \varphi(x_0, t_0) - f(x_0, \alpha)\cdot \nabla\varphi(x_0, t_0) - L(x_0, \alpha) \le 0.$$
   因上式对**任意** $\alpha \in A$ 均成立，对 $\alpha \in A$ 取最大值即得 $-\partial_t \varphi(x_0, t_0) + H(x_0, \nabla\varphi(x_0, t_0)) \le 0$。

2. **验证粘性上解**：设 $\varphi \in C^1(\mathbb{R}^n \times (0, T))$ 使得 $u - \varphi$ 在 $(x_0, t_0)$ 取得局部最小值，不妨设 $u(x_0, t_0) = \varphi(x_0, t_0)$，且在时空闭球邻域 $B_r(x_0) \times [t_0, t_0 + r]$ 内有 $u \ge \varphi$。因 $|f(x, \alpha)| \le M_0$ 在紧集上有界，当 $0 < \Delta t < \min(r, r / M_0)$ 时，对**任意**可测控制 $\alpha(\cdot) \in \mathcal{A}_{t_0, T}$，轨迹满足 $|y(s) - x_0| \le M_0(s - t_0) < r$（$s \in [t_0, t_0 + \Delta t]$），故必有 $u(y(t_0 + \Delta t), t_0 + \Delta t) \ge \varphi(y(t_0 + \Delta t), t_0 + \Delta t)$。  
   任取 $\varepsilon > 0$，由 Bellman 原理 (15.4) 的下确界定义，对每个小 $\Delta t > 0$，存在近似最优控制 $\alpha_\varepsilon(\cdot) \in \mathcal{A}_{t_0, T}$（对应轨迹 $y_\varepsilon$），使得
   $$\begin{aligned}
   \varepsilon \Delta t + \varphi(x_0, t_0) = \varepsilon \Delta t + u(x_0, t_0) &\ge \int_{t_0}^{t_0 + \Delta t} L\big(y_\varepsilon(s), \alpha_\varepsilon(s)\big)\,ds + \varphi\big(y_\varepsilon(t_0 + \Delta t), t_0 + \Delta t\big) - \varphi(x_0, t_0) + \varphi(x_0, t_0) \\
   \implies \varepsilon \Delta t &\ge \int_{t_0}^{t_0 + \Delta t} \Big[ L\big(y_\varepsilon(s), \alpha_\varepsilon(s)\big) + \partial_t \varphi\big(y_\varepsilon(s), s\big) + f\big(y_\varepsilon(s), \alpha_\varepsilon(s)\big)\cdot \nabla\varphi\big(y_\varepsilon(s), s\big) \Big]\,ds.
   \end{aligned}$$
   但对积分号内每一时刻 $s \in [t_0, t_0 + \Delta t]$，按 $H$ 的定义 (15.7) 恒有
   $$L(y_\varepsilon(s), \alpha_\varepsilon(s)) + f(y_\varepsilon(s), \alpha_\varepsilon(s))\cdot \nabla\varphi(y_\varepsilon(s), s) \ge -H\big(y_\varepsilon(s), \nabla\varphi(y_\varepsilon(s), s)\big)!$$
   注意这个下界已经**彻底甩掉了未知可测控制 $\alpha_\varepsilon(s)$ 的高频振荡**！结合 $|y_\varepsilon(s) - x_0| \le M_0 \Delta t \to 0$ 及 $\partial_t\varphi, \nabla\varphi, H$ 的连续性，两边同除以 $\Delta t$ 后先令 $\Delta t \to 0^+$，得出 $\varepsilon \ge \partial_t \varphi(x_0, t_0) - H(x_0, \nabla\varphi(x_0, t_0))$ 的相反号关系，即
   $$-\partial_t \varphi(x_0, t_0) + H\big(x_0, \nabla\varphi(x_0, t_0)\big) \ge -\varepsilon.$$
   最后令任意正数 $\varepsilon \to 0^+$，粘性上解不等式完美确立！ $\blacksquare$

---

## 15.3 双倍变量法（Doubling of Variables）与粘性解唯一性比较原理

### 15.3.1 经典极值原理的死结：当两个解在极值点同时长出折角！

在上一节中，我们看到最优控制值函数与消失粘性极限都是粘性解（存在性已获解决）。但一个解概念要想真正撑起偏微分方程的大厦，试金石永远是**唯一性**——粘性解定义中那些稀疏甚至可能为空集的单侧探针不等式，真的足以锁死唯一的连续函数吗？

让我们先回顾当两个函数都光滑时，经典极值比较原理是如何吹灰之力证出唯一性的。考虑有界开区域 $\Omega \subset \mathbb{R}^n$ 上带正折扣率 $\lambda > 0$ 的定常方程：

$$\lambda u(x) + H\big(x, \nabla u(x)\big) = f(x) \quad \text{in } \Omega. \tag{15.26}$$

假若 $u, v \in C^1(\Omega) \cap C(\bar{\Omega})$ 分别满足经典下解不等式 $\lambda u + H(x, \nabla u) \le f(x)$ 与上解不等式 $\lambda v + H(x, \nabla v) \ge f(x)$，且在边界上满足 $u \le v$（于 $\partial\Omega$）。我们要证在全闭域 $\bar{\Omega}$ 上恒有 $u \le v$。
- **经典三行反证法**：反设 $\max_{\bar{\Omega}}(u - v) =: M > 0$。因边界上 $u - v \le 0$，最大值点 $x_0$ 必落在开集内部 $\Omega$ 中。既然 $u, v$ 在 $x_0$ 处均可微，极值一阶必要条件给出 **$\nabla(u - v)(x_0) = 0 \implies \nabla u(x_0) = \nabla v(x_0) =: p_0$**！于是将两人的微分不等式在同一点 $x_0$、同一梯度 $p_0$ 处相减：
  $$\lambda M = \lambda\big(u(x_0) - v(x_0)\big) \le \Big(f(x_0) - H(x_0, p_0)\Big) - \Big(f(x_0) - H(x_0, p_0)\Big) = 0,$$
  与 $\lambda M > 0$ 迎头矛盾！
- **半光滑情形依然轻而易举**：哪怕 $u$ 满身折角不可微，只要对方 $v \in C^1(\Omega)$ 光滑，上述证明依然原封不动成立！因为“$u - v$ 在 $x_0$ 局部最大”字面上就是说**光滑函数 $\varphi := v$ 本身充当了 $u$ 的上方探针**，按粘性下解定义立即有 $\lambda u(x_0) + H(x_0, \nabla v(x_0)) \le f(x_0)$，与 $v$ 的经典上解式相减同样归零！

**真正的世纪难题在于**：在非线性 Hamilton–Jacobi 方程中，**无论粘性下解 $u$ 还是粘性上解 $v$，双方在极值点 $x_0$ 处都可能长着尖锐的不可微折角！** 此时既不能对 $u$ 求导，也不能拿不可微的 $v$ 去当 $u$ 的 $C^1$ 探针；甚至在同一点 $x_0$ 处，$u$ 的上切射流 $D^+ u(x_0)$ 与 $v$ 的下切射流 $D^- v(x_0)$ 谁也看不见谁！如何在两个粗糙折角之间凭空架起一座拥有**严格相等斜率**的光滑桥梁？

### 15.3.2 Crandall–Lions 双倍变量弹簧耦合几何：无中生有锻造平行抛物面探针

面对这一看似无解的死结（该问题曾困扰非线性分析学界二十余年，直到 Kružkov 在守恒律 $L^1$ 框架下首创双倍变量积分核），Crandall 与 Lions 在 1983 年使出了现代偏微分方程史上最富几何想象力的一招——**双倍变量罚函数法（Doubling of Variables）**。

既然单变量对角线差函数 $x \mapsto u(x) - v(x)$ 卡死在不可微折角上，那就**把空间维数翻倍**！让下解自变量 $x \in \bar{\Omega}$ 与上解自变量 $y \in \bar{\Omega}$ 彻底解耦独立运动，同时在两点之间栓上一根劲度系数高达 $\frac{1}{\varepsilon}$（$\varepsilon > 0$ 为微小正参数）的**谐振子二次弹性弹簧**，构造 $2n$ 维乘积空间 $\bar{\Omega} \times \bar{\Omega}$ 上的辅助泛函：

$$\Phi_\varepsilon(x, y) := u(x) - v(y) - \frac{|x - y|^2}{2\varepsilon}, \qquad (x, y) \in \bar{\Omega} \times \bar{\Omega}. \tag{15.27}$$

设 $\Phi_\varepsilon$ 在紧集 $\bar{\Omega} \times \bar{\Omega}$ 上的全局最大值点为 $(x_\varepsilon, y_\varepsilon)$，并设这两点均落在内部 $\Omega \times \Omega$ 中。请屏息凝视二次罚项 $\frac{|x - y|^2}{2\varepsilon}$ 在 $(x_\varepsilon, y_\varepsilon)$ 处创造的**双重几何奇迹**：

1. **固定 $y = y_\varepsilon$，让 $x$ 单独变动**：既然 $(x_\varepsilon, y_\varepsilon)$ 是双变量最大值点，单变量函数
   $$x \longmapsto \Phi_\varepsilon(x, y_\varepsilon) = u(x) - \underbrace{\left( v(y_\varepsilon) + \frac{|x - y_\varepsilon|^2}{2\varepsilon} \right)}_{=: \, \varphi_1(x)}$$
   必然在 $x = x_\varepsilon \in \Omega$ 处取得局部最大值！看看减号后面的 $\varphi_1(x)$：无论 $v(y_\varepsilon)$ 这个常数是怎么来的，作为 $x$ 的函数，**$\varphi_1(x)$ 是一张无穷阶光滑、开口向上的标准旋转抛物面** $\varphi_1 \in C^\infty(\mathbb{R}^n)$！它从上方精准切触 $u$ 于 $x_\varepsilon$，其切点梯度为：
   $$p_\varepsilon := \nabla_x \varphi_1(x_\varepsilon) = \frac{x_\varepsilon - y_\varepsilon}{\varepsilon} \in D^+ u(x_\varepsilon)! \tag{15.28a}$$

2. **固定 $x = x_\varepsilon$，让 $y$ 单独变动**：同样，单变量函数 $y \mapsto \Phi_\varepsilon(x_\varepsilon, y)$ 在 $y = y_\varepsilon \in \Omega$ 处取得局部最大值。把整体乘以 $-1$ 改写为对 $v(y)$ 的探测：
   $$y \longmapsto -\Phi_\varepsilon(x_\varepsilon, y) = v(y) - \underbrace{\left( u(x_\varepsilon) - \frac{|x_\varepsilon - y|^2}{2\varepsilon} \right)}_{=: \, \varphi_2(y)}$$
   必然在 $y = y_\varepsilon \in \Omega$ 处取得**局部最小值**！再看减号后面的 $\varphi_2(y)$：作为 $y$ 的函数，**$\varphi_2(y)$ 是一张无穷阶光滑、开口向下的标准旋转抛物面** $\varphi_2 \in C^\infty(\mathbb{R}^n)$！它从下方稳稳托住并切触 $v$ 于 $y_\varepsilon$，对其关于 $y$ 求梯度（特别注意 $|x_\varepsilon - y|^2$ 对 $y$ 求导带出的双重负号相消！）：
   $$\nabla_y \varphi_2(y_\varepsilon) = -\nabla_y \left( \frac{|x_\varepsilon - y|^2}{2\varepsilon} \right)\Bigg|_{y = y_\varepsilon} = -\frac{-(x_\varepsilon - y_\varepsilon)}{\varepsilon} = \frac{x_\varepsilon - y_\varepsilon}{\varepsilon} = p_\varepsilon \in D^- v(y_\varepsilon)! \tag{15.28b}$$

> **【几何透视：牛顿第三定律与弹簧平行切面的力学化身】**  
> 为什么上抛物面 $\varphi_1$ 在 $x_\varepsilon$ 处的斜率，与下抛物面 $\varphi_2$ 在 $y_\varepsilon$ 处的斜率，竟会分毫不差地同等于 $p_\varepsilon = \frac{x_\varepsilon - y_\varepsilon}{\varepsilon}$？！  
> 把 $z = u(x)$ 想象成天花板轨道，把 $z = v(y)$ 想象成地面轨道，中间用一根胡克弹性势能为 $E_{\text{spring}}(x,y) = \frac{|x-y|^2}{2\varepsilon}$ 的弹簧拉紧两颗滑珠。在力学平衡态 $(x_\varepsilon, y_\varepsilon)$ 处，弹簧拉扯上珠 $x_\varepsilon$ 的水平恢复力 $\frac{x_\varepsilon - y_\varepsilon}{\varepsilon}$ 必须由轨道 $u$ 的法向支撑斜率平衡；同时根据**牛顿第三定律（作用力与反作用力大小相等、方向相反）**，弹簧对下珠 $y_\varepsilon$ 施加反向水平拉力 $-\frac{x_\varepsilon - y_\varepsilon}{\varepsilon}$，使下轨道 $v$ 的支撑切面自动对齐到**完全平行的同一斜率 $p_\varepsilon$**！随着弹簧刚度 $\frac{1}{\varepsilon} \to +\infty$，两颗滑珠被强行拽向同一空间极限点 $\hat{x}$，原本互不买账的两个折角在弹簧撮合下完成了跨点斜率配对！

### 15.3.3 粘性比较原理的透明严格证明、程函缩放技巧与演化收缩半群

为了让最后一步相减时的空间错位误差 $|H(x_\varepsilon, p_\varepsilon) - H(y_\varepsilon, p_\varepsilon)|$ 在 $\varepsilon \to 0^+$ 时严格归零，我们需要一个比粗略估计 $|x_\varepsilon - y_\varepsilon| = O(\sqrt{\varepsilon})$ 更精细的弹簧能量消散引理——因为最优控制哈密顿量 (15.7) 含线性动量耦合项 $-f(x,\alpha)\cdot p$，其错位误差正比于 $|x_\varepsilon - y_\varepsilon| \cdot |p_\varepsilon| = \frac{|x_\varepsilon - y_\varepsilon|^2}{\varepsilon}$！如果只知道 $|x_\varepsilon - y_\varepsilon| = O(\sqrt{\varepsilon})$，则 $\frac{|x_\varepsilon - y_\varepsilon|^2}{\varepsilon} = O(1)$ 无法趋于零！下面的引理利用上半连续性证明：弹簧储能在极限下其实严格消散为 $o(1)$。

**引理 15.1（双倍变量弹簧凝聚与弹性能消散引理）**  
设紧集 $K \subset \mathbb{R}^n$ 上给定上半连续函数 $u \in \operatorname{USC}(K)$ 与下半连续函数 $v \in \operatorname{LSC}(K)$（特别地，当 $u, v \in C(K)$ 时条件自动满足）。记对角线最大值 $M := \max_{x \in K} (u(x) - v(x))$，并设 $(x_\varepsilon, y_\varepsilon) \in K \times K$ 为双倍罚函数 $\Phi_\varepsilon(x,y) = u(x) - v(y) - \frac{|x-y|^2}{2\varepsilon}$ 在 $K \times K$ 上的最大值点。则：
1. **弹性能消散**：
   $$\lim_{\varepsilon \to 0^+} \frac{|x_\varepsilon - y_\varepsilon|^2}{\varepsilon} = 0 \qquad \big(\text{特别地，}|x_\varepsilon - y_\varepsilon| = o(\sqrt{\varepsilon}) \to 0\big); \tag{15.29}$$
2. **聚点锁定对角线极值**：$(x_\varepsilon, y_\varepsilon)$ 的任意收敛子列极限必形如 $(\hat{x}, \hat{x}) \in K \times K$，且 $\hat{x}$ 恰是原差函数 $u - v$ 在 $K$ 上的最大值点：$u(\hat{x}) - v(\hat{x}) = M$。

**证明**  
因 $u \in \operatorname{USC}(K)$ 有上界、$v \in \operatorname{LSC}(K)$ 有下界，函数 $w(x,y) := u(x) - v(y) \in \operatorname{USC}(K \times K)$ 在紧集 $K \times K$ 上有上界 $C_0 < \infty$。对任意 $\varepsilon > 0$，将全局最大值点 $(x_\varepsilon, y_\varepsilon)$ 与对角线点 $(x, x)$ 比较，有
$$M = \max_{x \in K} \Phi_\varepsilon(x, x) \le \Phi_\varepsilon(x_\varepsilon, y_\varepsilon) = u(x_\varepsilon) - v(y_\varepsilon) - \frac{|x_\varepsilon - y_\varepsilon|^2}{2\varepsilon}. \tag{15.30}$$
移项先得粗界 $\frac{|x_\varepsilon - y_\varepsilon|^2}{2\varepsilon} \le C_0 - M$，故 $|x_\varepsilon - y_\varepsilon| \le \sqrt{2(C_0 - M)\varepsilon} \to 0$。

为证精确消散 (15.29)，任取一列 $\varepsilon_k \to 0^+$，使 $\frac{|x_{\varepsilon_k} - y_{\varepsilon_k}|^2}{2\varepsilon_k}$ 收敛于 $\eta := \limsup_{\varepsilon \to 0^+} \frac{|x_\varepsilon - y_\varepsilon|^2}{2\varepsilon} \ge 0$。由 $K$ 的紧致性，不妨抽取子列（仍记为 $\varepsilon_k$）使 $x_{\varepsilon_k} \to \hat{x} \in K$；因 $|x_{\varepsilon_k} - y_{\varepsilon_k}| \to 0$，必有 $y_{\varepsilon_k} \to \hat{x}$ 奔向同一点！对 (15.30) 取上极限，利用 $u$ 的上半连续性与 $-v$ 的上半连续性：
$$M \le \limsup_{k \to \infty} \left( u(x_{\varepsilon_k}) - v(y_{\varepsilon_k}) - \frac{|x_{\varepsilon_k} - y_{\varepsilon_k}|^2}{2\varepsilon_k} \right) \le \limsup_{k\to\infty} u(x_{\varepsilon_k}) - \liminf_{k\to\infty} v(y_{\varepsilon_k}) - \eta \le u(\hat{x}) - v(\hat{x}) - \eta.$$
但 $\hat{x} \in K$，按 $M$ 的最大值定义必有 $u(\hat{x}) - v(\hat{x}) \le M$！串联不等式链：
$$M \le u(\hat{x}) - v(\hat{x}) - \eta \le M - \eta.$$
由于 $\eta \ge 0$，唯一可能是 **$\eta = 0$** 且 **$u(\hat{x}) - v(\hat{x}) = M$**！这同时证出了 $\lim_{\varepsilon\to 0^+} \frac{|x_\varepsilon - y_\varepsilon|^2}{\varepsilon} = 2\eta = 0$ 与聚点极值性质。 $\blacksquare$

握紧引理 15.1 这把钥匙，粘性解核心比较原理的证明水到渠成、清澈见底！

**定理 15.3（有界区域定常 Hamilton–Jacobi 方程粘性比较原理）**  
设 $\Omega \subset \mathbb{R}^n$ 为有界开集，常数 $\lambda > 0$，$f \in C(\bar{\Omega})$，且连续哈密顿量 $H : \bar{\Omega} \times \mathbb{R}^n \to \mathbb{R}$ 满足标准结构连续性条件：存在连续单调模函数 $\omega_H : [0, \infty) \to [0, \infty)$（满足 $\omega_H(0) = 0$），使得对一切 $x, y \in \bar{\Omega}$ 及 $p \in \mathbb{R}^n$，有
$$\big| H(x, p) - H(y, p) \big| \le \omega_H\!\Big( |x - y|(1 + |p|) \Big). \tag{15.31}$$
（注：对 `§15.1` 的任意最优控制哈密顿量 $H(x,p) = \max_{\alpha \in A}\{-f(x,\alpha)\cdot p - L(x,\alpha)\}$，由 $|\max_\alpha A_\alpha - \max_\alpha B_\alpha| \le \max_\alpha |A_\alpha - B_\alpha|$ 及 $f$ 关于 $x$ 的 Lipschitz 性、$L$ 在紧集 $\bar{\Omega}\times A$ 上的一致连续性，立得 $|H(x,p)-H(y,p)| \le C_f |x-y||p| + \omega_L(|x-y|)$，天然满足 (15.31)！）

若 $u \in \operatorname{USC}(\bar{\Omega})$ 是方程 $\lambda u + H(x, \nabla u) = f(x)$ 在 $\Omega$ 内的粘性下解，$v \in \operatorname{LSC}(\bar{\Omega})$ 是同一方程在 $\Omega$ 内的粘性上解，且在边界上满足
$$u(x) \le v(x), \qquad \forall x \in \partial\Omega,$$
则在全闭域上成立比较不等式：
$$u(x) \le v(x), \qquad \forall x \in \bar{\Omega}. \tag{15.32}$$
特别地，该 Dirichlet 边值问题在 $C(\bar{\Omega})$ 中**至多存在一个粘性解**！

**证明**  
反设结论不成立，则 $M := \max_{x \in \bar{\Omega}} \big(u(x) - v(x)\big) > 0$。在紧集 $K = \bar{\Omega}$ 上引入 (15.27) 的双倍变量罚函数 $\Phi_\varepsilon(x, y)$，取其最大值点 $(x_\varepsilon, y_\varepsilon) \in \bar{\Omega} \times \bar{\Omega}$。

由引理 15.1，抽取子列 $\varepsilon_k \to 0^+$（以下简记为 $\varepsilon \to 0^+$）使 $x_\varepsilon \to \hat{x}$ 且 $y_\varepsilon \to \hat{x}$，其中 $u(\hat{x}) - v(\hat{x}) = M > 0$。因边界 $\partial\Omega$ 上已知 $u - v \le 0$，极值点 $\hat{x}$ 绝不可能落在 $\partial\Omega$ 上，必为严格内点 $\hat{x} \in \Omega$！从而存在充分小的 $\varepsilon_0 > 0$，当 $0 < \varepsilon < \varepsilon_0$ 时，$x_\varepsilon \in \Omega$ 与 $y_\varepsilon \in \Omega$ **双双严格位于开区域 $\Omega$ 内部**。

现在启动 `§15.3.2` 的平行抛物面探针机制 (15.28a)–(15.28b)：记公共斜率 $p_\varepsilon := \frac{x_\varepsilon - y_\varepsilon}{\varepsilon}$。
- 固定 $y_\varepsilon$，$u - \varphi_1$ 在内点 $x_\varepsilon \in \Omega$ 局部最大，由 $u$ 为粘性下解得：
  $$\lambda u(x_\varepsilon) + H(x_\varepsilon, p_\varepsilon) \le f(x_\varepsilon); \tag{15.33a}$$
- 固定 $x_\varepsilon$，$v - \varphi_2$ 在内点 $y_\varepsilon \in \Omega$ 局部最小，由 $v$ 为粘性上解得：
  $$\lambda v(y_\varepsilon) + H(y_\varepsilon, p_\varepsilon) \ge f(y_\varepsilon). \tag{15.33b}$$

将 (15.33a) 减去 (15.33b)，并代入结构条件 (15.31) 与 $|p_\varepsilon| = \frac{|x_\varepsilon - y_\varepsilon|}{\varepsilon}$：
$$\begin{aligned}
\lambda \big(u(x_\varepsilon) - v(y_\varepsilon)\big) &\le H(y_\varepsilon, p_\varepsilon) - H(x_\varepsilon, p_\varepsilon) + f(x_\varepsilon) - f(y_\varepsilon) \\
&\le \omega_H\!\left( |x_\varepsilon - y_\varepsilon| + \frac{|x_\varepsilon - y_\varepsilon|^2}{\varepsilon} \right) + \big|f(x_\varepsilon) - f(y_\varepsilon)\big|.
\end{aligned} \tag{15.34}$$
观察 (15.34) 的左右两端：
- 左端：由 (15.30) 知 $u(x_\varepsilon) - v(y_\varepsilon) \ge M + \frac{|x_\varepsilon - y_\varepsilon|^2}{2\varepsilon} \ge M$，故左端恒不小于严格正数 **$\lambda M > 0$**；
- 右端：由引理 15.1 的弹性能消散律 $\frac{|x_\varepsilon - y_\varepsilon|^2}{\varepsilon} \to 0$、$|x_\varepsilon - y_\varepsilon| \to 0$ 以及 $\omega_H(0) = 0$、$f$ 的连续性，当 $\varepsilon \to 0^+$ 时右端**严格收敛于 $0$**！

于是极限给出 $\lambda M \le 0$，与 $\lambda > 0, M > 0$ 矛盾！故必有 $u \le v$ 于 $\bar{\Omega}$。若 $u_1, u_2 \in C(\bar{\Omega})$ 是具有相同边值的两个粘性解，互换角色应用两次比较原理立得 $u_1 \le u_2$ 且 $u_2 \le u_1$，即 $u_1 \equiv u_2$。 $\blacksquare$

![图 15.4：双倍变量罚函数 $\Phi_\varepsilon(x,y)$ 的谐振弹簧耦合与平行斜率抛物面探针嫁接几何](./img/fig_15_4.png)

*图 15.4：双倍变量法（Doubling of Variables）的弹簧凝聚轨迹与平行抛物面探针嫁接机制。(a) 二次罚项 $-\frac{|x-y|^2}{2\varepsilon}$ 在乘积空间 $\bar{\Omega}\times\bar{\Omega}$ 中构筑对角线吸引势阱，随 $\varepsilon \downarrow 0$ 将极值点 $(x_\varepsilon, y_\varepsilon)$ 锁向对角线最大值点 $(\hat{x},\hat{x})$；(b) 在单空间投影下，弹簧耦合同时为不可微下解 $u$ 提供上切抛物面 $\tilde{\varphi}_1$、为不可微上解 $v$ 提供下切抛物面 $\tilde{\varphi}_2$，且二者在切点处的切平面严格平行（共享斜率 $p_\varepsilon = (x_\varepsilon - y_\varepsilon)/\varepsilon$）。*

细心的读者马上会追问两个极其关键的实战问题：
1. **无折扣程函方程（$\lambda = 0$）怎么办？** 在 `§15.1` 的最短时间 Zermelo 方程 (15.10) 或 `§15.2` 的程函方程 $|\nabla u| - n(x) = 0$ 中，并无零阶正项 $\lambda u$（即 $\lambda = 0$）！此时 (15.34) 左端变成 $0$，如何产生严格正间隙？
2. **当非齐次源项退化归零时会发生什么反例？**

下面的推论与经典反例给出了无比透彻的回答。

**推论 15.1（零折扣程函型方程 $\lambda = 0$ 的 Kružkov 凸缩放比较原理与退化反例）**  
设 $\Omega \subset \mathbb{R}^n$ 为有界开集，方程形如 $H(x, \nabla u) = f(x)$，其中 $H(x, p)$ 满足 (15.31)，对 $p$ **凸**且满足 $H(x, 0) \equiv 0$，而右端运行代价率**严格为正**：$f \in C(\bar{\Omega})$ 且 $\min_{\bar{\Omega}} f =: c_0 > 0$（例如光学程函 $|\nabla u| = n(x) \ge c_0 > 0$，或可控 Zermelo 导航 $v_0(x)|\nabla u| - \mathbf{W}(x)\cdot\nabla u = 1$）。若粘性下解 $u \in C(\bar{\Omega})$ 与粘性上解 $v \in C(\bar{\Omega})$ 在 $\partial\Omega$ 上满足 $u \le v$，则在 $\bar{\Omega}$ 上恒有 $u \le v$。

**证明（六行凸压缩技巧）**  
对任意靠近 $1$ 的压缩因子 $\theta \in (0, 1)$，定义缩放函数 $u_\theta(x) := \theta u(x)$。若 $\varphi \in C^1(\Omega)$ 从上方触碰 $u_\theta$ 于 $x_0$，则 $\theta^{-1}\varphi$ 从上方触碰 $u$ 于 $x_0$，故 $H(x_0, \theta^{-1}\nabla\varphi(x_0)) \le f(x_0)$。利用 $p \mapsto H(x_0, p)$ 的凸性及 $H(x_0, 0) = 0$：
$$H\big(x_0, \nabla\varphi(x_0)\big) = H\big(x_0, \theta (\theta^{-1}\nabla\varphi(x_0)) + (1-\theta)\cdot 0\big) \le \theta H\big(x_0, \theta^{-1}\nabla\varphi(x_0)\big) \le \theta f(x_0) \le f(x_0) - (1 - \theta)c_0!$$
惊喜出现了！压缩后的 $u_\theta$ 满足严格下解不等式 $H(x, \nabla u_\theta) \le f(x) - \delta_\theta$，其中 $\delta_\theta := (1-\theta)c_0 > 0$ 是替代了 $\lambda M$ 的严格正常数间隙！现在反设 $\max_{\bar{\Omega}}(u - v) =: M > 0$，选取充分接近 $1$ 的压缩因子 $\theta \in (0, 1)$，使得 $(1-\theta)\|u\|_{L^\infty(\bar{\Omega})} < \frac{M}{3}$。则：
- 在边界 $\partial\Omega$ 上，$u_\theta - v = (u - v) + (\theta - 1)u \le 0 + (1-\theta)\|u\|_{L^\infty} < \frac{M}{3}$；
- 在内部全集 $\bar{\Omega}$ 上，$\max_{\bar{\Omega}}(u_\theta - v) \ge M - (1-\theta)\|u\|_{L^\infty} > \frac{2M}{3} > \max_{\partial\Omega}(u_\theta - v)$！

故 $u_\theta - v$ 的最大值点依然严格落在内部 $\Omega$！照搬定理 15.3 对 $(u_\theta, v)$ 做双倍变量相减，(15.34) 变为
$$(1 - \theta)c_0 \le H(y_\varepsilon, p_\varepsilon) - H(x_\varepsilon, p_\varepsilon) + f(x_\varepsilon) - f(y_\varepsilon) \xrightarrow{\varepsilon \to 0^+} 0,$$
与 $(1-\theta)c_0 > 0$ 矛盾！ $\blacksquare$

> **【经典反例：为什么严格正代价率 $c_0 = \min f > 0$ 缺一不可？】**  
> 考察一维区间 $(-1, 1)$ 上折射率在原点退化归零的程函方程：
> $$|u'(x)| = 2|x| \quad \text{in } (-1, 1), \qquad u(-1) = u(1) = 0.$$
> 请检验两个无穷阶光滑函数 $u_1(x) := 1 - x^2$ 与 $u_2(x) := x^2 - 1$：它们在端点均取 $0$，且在 $(-1,1)$ **每一点都属于 $C^\infty$**，导数分别为 $-2x$ 与 $+2x$，连折角都没有，在原点 $x=0$ 处光滑相切满足 $|0| = 2|0|$！根据命题 15.1 第 3 条，**$u_1$ 与 $u_2$ 双双都是如假包换的经典解暨粘性解，唯一性彻底破裂**！（实际上对任意 $a \in [0, 1]$，分段拼接光滑函数也能造出整整一族粘性解！）物理根源一目了然：右端运行代价率 $f(x) = 2|x|$ 在原点 $x = 0$ 跌落为零，受控质点可以在原点“零成本永久驻留”，阻断了特征信息跨越原点的唯一因果传递！

对于全空间初值演化型方程 $\partial_t u + H(x, \nabla u) = 0$，只需在时空变量 $(x, t, y, s)$ 上同步加倍，并添入“线性时间漂移 $-\beta(t+s)$”（直接充当正常数间隙 $2\beta > 0$！）与“无穷远空间软势阱 $-\delta(|x|^2 + |y|^2)$”（克服 $\mathbb{R}^n$ 非紧性），即可建立同样威力无穷的比较与收缩半群定理。

**定理 15.4（演化型 Hamilton–Jacobi 方程比较原理与 $L^\infty$ 收缩稳定性）**  
设 $H \in C(\mathbb{R}^n \times \mathbb{R}^n)$ 满足 (15.31) 且对动量局部一致 Lipschitz：$|H(x, p) - H(x, q)| \le C_R |p - q|$（$|x|, |p|, |q|$ 有界；若在无界域 $\mathbb{R}^n$ 上，设全局 Lipschitz $|H(x,p) - H(x,q)| \le C_H |p - q|$ 以保证有限传播速度）。设 $u, v \in BUC(\mathbb{R}^n \times [0, T])$（有界一致连续函数空间）分别为
$$\partial_t w + H(x, \nabla w) = 0 \quad \text{in } \mathbb{R}^n \times (0, T)$$
的粘性下解与粘性上解。则对一切 $t \in [0, T]$ 成立单侧保序收缩估计：
$$\sup_{x \in \mathbb{R}^n} \big(u(x, t) - v(x, t)\big)_+ \le \sup_{x \in \mathbb{R}^n} \big(u(x, 0) - v(x, 0)\big)_+. \tag{15.35}$$
特别地，若 $u, v$ 为对应于初值 $u_0, v_0 \in BUC(\mathbb{R}^n)$ 的两个粘性解，则演化算子构成 **$L^\infty$-非扩张收缩半群（Contraction Semigroup）**：
$$\big\| u(\cdot, t) - v(\cdot, t) \big\|_{L^\infty(\mathbb{R}^n)} \le \big\| u_0 - v_0 \big\|_{L^\infty(\mathbb{R}^n)}, \qquad \forall t \in [0, T]. \tag{15.36}$$

**【证明骨架解剖】**  
因方程不含显式零阶项 $w$，给上解 $v$ 加上正常数 $C_0 := \sup_{\mathbb{R}^n}(u(\cdot, 0) - v(\cdot, 0))_+$ 后，$\tilde{v} = v + C_0$ 仍是粘性上解，且在初始时刻满足 $u(\cdot, 0) \le \tilde{v}(\cdot, 0)$。对小参数 $\varepsilon, \delta, \beta > 0$，在 $\mathbb{R}^n \times [0, T] \times \mathbb{R}^n \times [0, T]$ 上极大化四变量惩罚泛函：
$$\Psi(x, t, y, s) := u(x, t) - \tilde{v}(y, s) - \frac{|x - y|^2 + (t - s)^2}{2\varepsilon} - \delta\big(|x|^2 + |y|^2\big) - \beta(t + s).$$
1. 空间约束项 $-\delta(|x|^2 + |y|^2) \to -\infty$（当 $|x|+|y| \to \infty$）强迫全局最大值点 $(x_\varepsilon, t_\varepsilon, y_\varepsilon, s_\varepsilon)$ 落在有界紧集内；若反设 $\sup(u - \tilde{v}) > 0$，选足够小的 $\beta, \delta$ 可排除初始底面 $t_\varepsilon = 0$ 或 $s_\varepsilon = 0$（注意终端顶盖 $t_\varepsilon = T$ 如同第 6 章 §6.3 抛物极值原理一样完全合法：在右端点 $t_\varepsilon = T$ 处单侧时间导数 $\partial_t \varphi_1(x_\varepsilon, T) \ge \frac{T - s_\varepsilon}{\varepsilon}$ 依然保持粘性不等式成立！）。
2. 在极值点处计算时间与空间探针导数：
   $$\partial_t \varphi_1 = \frac{t_\varepsilon - s_\varepsilon}{\varepsilon} + \beta, \quad \partial_s \varphi_2 = \frac{t_\varepsilon - s_\varepsilon}{\varepsilon} - \beta; \qquad \nabla_x \varphi_1 = p_\varepsilon + 2\delta x_\varepsilon, \quad \nabla_y \varphi_2 = p_\varepsilon - 2\delta y_\varepsilon.$$
3. 下解式减去上解式，时间弹簧项 $\frac{t_\varepsilon - s_\varepsilon}{\varepsilon}$ **精确相消**，唯独留下线性漂移项的严格正贡献 **$2\beta > 0$**：
   $$2\beta \le H(y_\varepsilon, p_\varepsilon - 2\delta y_\varepsilon) - H(x_\varepsilon, p_\varepsilon + 2\delta x_\varepsilon).$$
   利用 $\delta |x_\varepsilon| \le C\sqrt{\delta} \to 0$（先对固定 $\delta, \beta$ 令 $\varepsilon \to 0^+$，再令 $\delta \to 0^+$），右端趋于 $0$，得出 $2\beta \le 0$ 矛盾！ $\blacksquare$

> **【延伸视野：Perron 包络法与二阶 Crandall–Ishii 矩阵引理】**  
> 一旦拥有比较原理，瑞典数学家 Perron 为调和函数发明的上确界构造法在粘性解中全面复活（Ishii 1987）：只需收集全体满足边值的粘性下解族 $\mathcal{S}$，取逐点上包络 $u(x) := \sup_{w \in \mathcal{S}} w(x)$，即可自动证出 $u$ 是唯一粘性解！更震撼的是，1990 年 Crandall 与 Ishii 将双倍变量罚函数推广至**二阶射流 $\overline{J}^{2,\pm} u$**，证明在 $\Phi_\varepsilon$ 极值点处不仅一阶斜率相等，二阶 Hessian 探针还满足块矩阵不等式 $\begin{pmatrix} X & 0 \\ 0 & -Y \end{pmatrix} \le \frac{3}{\varepsilon}\begin{pmatrix} I & -I \\ -I & I \end{pmatrix}$（蕴含 $X \le Y$！），从而将粘性解版图一举扩张至全体**完全非线性二阶退化椭圆/抛物方程** $F(x, u, \nabla u, D^2 u) = 0$——我们将在第 23 章 §23.3（水平集平均曲率流）中直接见证它的神威！

---

## 15.4 Hopf–Lax 变分公式再探、奇点折痕（Cut Locus）与弱 KAM 理论初窥

### 15.4.1 严格闭环：证明 Hopf–Lax 变分下包络正是唯一粘性解

回到第 3 章 §3.4（Legendre–Fenchel 对偶与 Hopf–Lax 包络公式），对于不含显式空间依赖的凸哈密顿初值问题：

$$\begin{cases}
\partial_t u + H(\nabla u) = 0, & (x, t) \in \mathbb{R}^n \times (0, \infty), \\
u(x, 0) = u_0(x), & x \in \mathbb{R}^n,
\end{cases} \tag{15.37}$$

其中 $H \in C^2(\mathbb{R}^n)$ 严格凸且超线性增长（$\lim_{|p|\to\infty} \frac{H(p)}{|p|} = +\infty$），初值 $u_0 \in \operatorname{Lip}(\mathbb{R}^n)$（全局 Lipschitz 常数记为 $K := \|\nabla u_0\|_{L^\infty(\mathbb{R}^n)}$），其 Legendre–Fenchel 凸对偶拉格朗日函数为
$$L(q) := H^*(q) = \sup_{p \in \mathbb{R}^n} \big\{ p\cdot q - H(p) \big\}, \qquad H(p) = L^*(p) = \sup_{q \in \mathbb{R}^n} \big\{ p\cdot q - L(q) \big\}. \tag{15.38}$$
我们在第 3 章曾从直线特征族包络几何猜出了著名的 **Hopf–Lax 显式变分公式**：

$$u(x, t) := \min_{y \in \mathbb{R}^n} \left\{ u_0(y) + t\,L\!\left(\frac{x - y}{t}\right) \right\}, \qquad (x, t) \in \mathbb{R}^n \times (0, \infty). \tag{15.39}$$

当时遗留了一个悬而未决的核心问题：当多个起点 $y$ 同时达到最小值、包络曲面长出折角后，(15.39) 到底在什么严格数学意义下求解了 PDE (15.37)？借助 `§15.2`–`§15.3` 建立的粘性解武器库，我们现在给出完美无瑕的终极解答。

**定理 15.5（Hopf–Lax 公式的全局粘性适定性定理）**  
在上述凸超线性假设下，对任意全局 Lipschitz 初值 $u_0 \in \operatorname{Lip}(\mathbb{R}^n)$，由 Hopf–Lax 公式 (15.39) 定义的函数 $u(x,t)$ 满足全局 Lipschitz 界 $\|u(\cdot, t) - u(\cdot, s)\|_{L^\infty} \le C|t-s|$、$\|\nabla u(\cdot, t)\|_{L^\infty} \le K$，当 $t \to 0^+$ 时一致收敛于 $u_0$，且它是初值问题 (15.37) 在 $\mathbb{R}^n \times (0, \infty)$ 上的**唯一全局粘性解**。

**【证明几何策略】**  
证明分为三步精巧联动：（1）先利用 $L$ 的凸性（直线运动比折线变速更省作用量！）证出 Hopf–Lax 公式满足跨时刻半群恒等式；（2）用上方探针沿任意速度射线 $x_0 - h q$ 回溯一步，四行代数对 $q$ 取上确界即由 $L^* = H$ 吐出粘性下解不等式；（3）反设下方探针在 $(x_0, t_0)$ 违反上解条件，利用真实极小化落点 $z_h$ 与 Fenchel–Young 不等式 $q\cdot\nabla\varphi - L(q) \le H(\nabla\varphi)$ 导出积分矛盾！

**证明**  
**第一步：半群动态规划恒等式与先验 Lipschitz 界**。  
断言对任意 $0 < s < t$ 及 $x \in \mathbb{R}^n$，恒有
$$u(x, t) = \min_{z \in \mathbb{R}^n} \left\{ u(z, s) + (t - s)\,L\!\left(\frac{x - z}{t - s}\right) \right\}. \tag{15.40}$$
事实上，一方面任取 $y \in \mathbb{R}^n$，在连接 $y$ 与 $x$ 的直线段上取分点 $z := \frac{s}{t}x + \left(1 - \frac{s}{t}\right)y$，则速度相等：$\frac{z - y}{s} = \frac{x - z}{t - s} = \frac{x - y}{t}$，从而
$$\text{(15.40) 右端} \le u(z, s) + (t-s)L\!\left(\frac{x-y}{t}\right) \le u_0(y) + s L\!\left(\frac{x-y}{t}\right) + (t-s)L\!\left(\frac{x-y}{t}\right) = u_0(y) + t L\!\left(\frac{x-y}{t}\right),$$
对 $y$ 取极小得 $\text{右端} \le u(x, t)$。另一方面，对任意 $z \in \mathbb{R}^n$，设 $u(z, s)$ 在 $y_z$ 处取到极小，利用 $L$ 的凸性对凸组合 $\frac{x - y_z}{t} = \frac{s}{t}\left(\frac{z - y_z}{s}\right) + \frac{t - s}{t}\left(\frac{x - z}{t - s}\right)$ 应用 Jensen 不等式：
$$t\,L\!\left(\frac{x - y_z}{t}\right) \le s\,L\!\left(\frac{z - y_z}{s}\right) + (t - s)\,L\!\left(\frac{x - z}{t - s}\right).$$
两边加上 $u_0(y_z)$ 即得 $u(x, t) \le u(z, s) + (t - s)L\left(\frac{x - z}{t - s}\right)$，对 $z$ 取极小证毕 (15.40)。  
此外，在 (15.39) 中作平移换元 $w = x - y$ 知 $u(x,t) = \min_w \{u_0(x-w) + t L(w/t)\}$，故对任意 $x, \tilde{x}$ 有 $|u(x,t) - u(\tilde{x},t)| \le \sup_w |u_0(x-w) - u_0(\tilde{x}-w)| \le K |x - \tilde{x}|$；结合 (15.40) 与 $L$ 超线性知 $|u(x,t) - u(x,s)| \le C_K |t - s|$（其中 $C_K = \max_{|p|\le K}|H(p)|$）。

**第二步：验证粘性下解**。  
设光滑探针 $\varphi \in C^1(\mathbb{R}^n \times (0, \infty))$ 使得 $u - \varphi$ 在 $(x_0, t_0)$ 取得局部最大值，平移常数设 $u(x_0, t_0) = \varphi(x_0, t_0)$ 且局部有 $u \le \varphi$。任取试探速度向量 $q \in \mathbb{R}^n$，考察微步长 $h \in (0, t_0)$ 以前的时空点 $(z, s) = (x_0 - h q, t_0 - h)$。由 (15.40) 有
$$\varphi(x_0, t_0) = u(x_0, t_0) \le u(x_0 - h q, t_0 - h) + h\,L(q) \le \varphi(x_0 - h q, t_0 - h) + h\,L(q)$$
（当 $h > 0$ 充分小时）。移项同除以 $h > 0$ 并令 $h \to 0^+$，由微积分链式法则得：
$$\partial_t \varphi(x_0, t_0) + q\cdot \nabla\varphi(x_0, t_0) - L(q) \le 0.$$
因上式对**全体** $q \in \mathbb{R}^n$ 成立，利用对偶恒等式 (15.38) 对 $q \in \mathbb{R}^n$ 取上确界，立得
$$\partial_t \varphi(x_0, t_0) + H\big(\nabla\varphi(x_0, t_0)\big) \le 0!$$

**第三步：验证粘性上解**。  
设 $\varphi \in C^1(\mathbb{R}^n \times (0, \infty))$ 使得 $u - \varphi$ 在 $(x_0, t_0)$ 取得局部最小值，设 $u(x_0, t_0) = \varphi(x_0, t_0)$，且在闭圆柱邻域 $B_r(x_0) \times [t_0 - r, t_0 + r]$ 内有 $u \ge \varphi$。反设上解条件在 $(x_0, t_0)$ 被违背：
$$\partial_t \varphi(x_0, t_0) + H\big(\nabla\varphi(x_0, t_0)\big) =: -2\theta < 0 \qquad (\theta > 0).$$
由 $\partial_t\varphi, \nabla\varphi, H$ 的连续性，缩小半径至 $\delta \in (0, r]$，使对一切 $(x, t) \in B_\delta(x_0) \times [t_0 - \delta, t_0]$ 恒有
$$\partial_t \varphi(x, t) + H\big(\nabla\varphi(x, t)\big) \le -\theta < 0. \tag{15.41}$$
对小步长 $h \in (0, \delta)$，由半群公式 (15.40)（在 $s = t_0 - h$ 处），存在极小点 $z_h \in \mathbb{R}^n$ 使得
$$u(x_0, t_0) = u(z_h, t_0 - h) + h\,L(q_h), \qquad q_h := \frac{x_0 - z_h}{h}.$$
注意最优速度 $|q_h|$ 被全局一致锁住：将 $z_h$ 与静止候选点 $z = x_0$ 比较，得 $h L(q_h) \le u(x_0, t_0 - h) - u(z_h, t_0 - h) + h L(0) \le K |x_0 - z_h| + h L(0)$，即 $L(q_h) \le K |q_h| + L(0)$；由 $L$ 的超线性增长性，存在仅依赖于 $K, L$ 的常数 $M_K > 0$ 使 $|q_h| \le M_K$！于是当 $0 < h < \frac{\delta}{M_K + 1}$ 时，连接 $(z_h, t_0 - h)$ 与 $(x_0, t_0)$ 的整条时空直线段 $\gamma(\tau) := x_0 - (t_0 - \tau)q_h$（$\tau \in [t_0 - h, t_0]$）完全落在 $B_\delta(x_0)$ 内！

因而在左端点有 $u(z_h, t_0 - h) \ge \varphi(z_h, t_0 - h)$，代入 $u(x_0, t_0) = \varphi(x_0, t_0)$ 并应用牛顿-莱布尼茨公式：
$$\begin{aligned}
0 &= u(x_0, t_0) - \varphi(x_0, t_0) \ge \varphi(z_h, t_0 - h) - \varphi(x_0, t_0) + h\,L(q_h) \\
&= -\int_{t_0 - h}^{t_0} \Big[ \partial_t \varphi\big(\gamma(\tau), \tau\big) + q_h \cdot \nabla\varphi\big(\gamma(\tau), \tau\big) - L(q_h) \Big]\,d\tau.
\end{aligned}$$
但由 Fenchel–Young 不等式 (15.38)，对任意 $\tau$ 恒有 $q_h \cdot \nabla\varphi - L(q_h) \le H(\nabla\varphi)$！结合 (15.41)，方括号内的被积函数处处满足 $\le \partial_t\varphi + H(\nabla\varphi) \le -\theta$。添上积分号外的负号立得
$$0 \ge -\int_{t_0 - h}^{t_0} (-\theta)\,d\tau = +\theta h > 0,$$
荒谬！故上解不等式必成立。最后，因 $u$ 全局 $K$-Lipschitz（可将 $H(p)$ 在 $|p| > K + 1$ 外截断修改为全局 Lipschitz 而不影响粘性解测试），由比较原理（定理 15.4，对线性增长初值利用有限传播速度锥局部化）立得全局唯一性。 $\blacksquare$

### 15.4.2 微分—积分对偶桥：一维粘性解斜率恰好是守恒律唯一熵解！

将第 14 章与第 15 章并排摊开，一幅令人拍案叫绝的对称画卷跃然纸上：在一维空间 $n = 1$ 中，设通量函数与哈密顿函数取同一个光滑函数 $f \equiv H \in C^2(\mathbb{R})$，对一维 Hamilton–Jacobi 方程关于空间 $x$ 形式求导一次，令斜率 $v(x, t) := \partial_x u(x, t)$：

$$\underbrace{\partial_t u + H(\partial_x u) = 0}_{\text{第 15 章：Hamilton–Jacobi 方程（连续折角）}} \quad \underset{u(x,t) = \int_{-\infty}^x v(y,t)\,dy}{\overset{v(x,t) = \partial_x u(x,t)}{\Longleftrightarrow}} \quad \underbrace{\partial_t v + \partial_x f(v) = 0}_{\text{第 14 章：标量双曲守恒律（跳跃激波）}}! \tag{15.42}$$

一个直击灵魂的问题是：**Crandall–Lions 的光滑探针粘性条件，与第 14 章 §14.2–§14.3 的 Lax / Kružkov / Oleinik 激波熵条件，究竟是不是同一条物理铁律的两种方言？**

答案是：**100% 精确等价（甚至对非凸通量也分毫不差）！** 让我们从几何与代数两个层面彻底看穿这座对偶大桥：

**命题 15.3（一维 HJE 粘性解与标量守恒律熵解的精确对偶定理）**  
设 $f = H \in C^1(\mathbb{R})$，$u_0 \in \operatorname{Lip}(\mathbb{R})$ 且 $v_0 := u_0' \in L^\infty(\mathbb{R})$。则 $u \in \operatorname{Lip}(\mathbb{R} \times [0, \infty))$ 是初值问题 $\partial_t u + H(\partial_x u) = 0,\ u(\cdot, 0) = u_0$ 的唯一粘性解，**当且仅当**其广义空间导数 $v := \partial_x u \in L^\infty(\mathbb{R} \times (0, \infty))$ 是标量守恒律 $\partial_t v + \partial_x f(v) = 0,\ v(\cdot, 0) = v_0$ 的唯一 Kružkov 熵解！

**【几何与分析解剖：从半凹性、Rankine–Hugoniot 到普遍弦熵条件】**
1. **连续折角 $\iff$ Rankine–Hugoniot 跳跃速度**：设 $u(x,t)$ 沿一条光滑时空折痕曲线 $x = s(t)$ 发生梯度跳变，左右两侧光滑且极限斜率分别为 $v_- = \partial_x u(s(t)^-, t)$ 与 $v_+ = \partial_x u(s(t)^+, t)$。正因为势函数 $u$ 跨越折痕**保持连续**，沿折痕两侧对时间全导数相等：$\frac{d}{dt} u(s(t)^-, t) = \frac{d}{dt} u(s(t)^+, t)$，展开链式法则并代入 $\partial_t u_\pm = -H(v_\pm)$：
   $$\dot{s}(t)\,v_- - H(v_-) = \dot{s}(t)\,v_+ - H(v_+) \implies \dot{s}(t) = \frac{H(v_+) - H(v_-)}{v_+ - v_-} = \frac{f(v_+) - f(v_-)}{v_+ - v_-}! \tag{15.43}$$
   **这正是第 14 章 §14.1 的 Rankine–Hugoniot 激波速度公式！** 原来，守恒律里的“质量守恒等面积割补”，在对偶势函数 $u$ 看来不过是“两张波前曲面相交处的连续性缝合”！
2. **探针曲率筛选 $\iff$ Oleinik 普遍割线熵条件（含非凸情形！）**：在折痕点 $(x_0, t_0) = (s(t_0), t_0)$ 处直接计算时空射流 $D^\pm_{x,t} u(x_0, t_0)$！光滑探针 $\varphi(x,t)$ 在折痕附近切触 $u$ 时，沿切向 $( \dot{s}(t_0), 1 )$ 的方向导数被锁死为 $q + \dot{s}(t_0) p = \partial_t u_- + \dot{s}(t_0) v_- = -f(v_-) + \dot{s}(t_0) v_-$：
   - **情形 A（向下凹折的屋脊折角，$v_- > v_+$）**：此时 $D^-_{x,t} u = \emptyset$，而上切斜率遍历 $p \in [v_+, v_-]$。粘性下解条件 $q + H(p) \le 0$ 逐点翻译为：
     $$f(p) \le f(v_-) + \dot{s}(t_0)(p - v_-), \qquad \forall p \in [v_+, v_-]! \tag{15.44a}$$
     几何图像：当左高右低（$v_- > v_+$）时，**通量曲线 $y = f(p)$ 在 $[v_+, v_-]$ 上必须位于连接两端点割线的下方**！特别地，当 $f'' > 0$ 严格凸时，此条件对一切 $v_- > v_+$ 自动成立（即 **Lax 压缩熵条件 $f'(v_-) > \dot{s} > f'(v_+)$**）！
   - **情形 B（向上弯折的凹谷折角，$v_- < v_+$）**：此时 $D^+_{x,t} u = \emptyset$，而下切斜率遍历 $p \in [v_-, v_+]$。粘性上解条件 $q + H(p) \ge 0$ 逐点翻译为：
     $$f(p) \ge f(v_-) + \dot{s}(t_0)(p - v_-), \qquad \forall p \in [v_-, v_+]! \tag{15.44b}$$
     当 $f'' > 0$ 严格凸时，弦下凸弧永远严格小于割线，(15.44b) 彻底落空——**膨胀伪激波 $v_- < v_+$ 被粘性下探针当场处决**！而当 $f$ 非凸（如第 14 章 §14.3 Buckley–Leverett 方程）时，(15.44a)–(15.44b) 合起来分毫不差正是 **Oleinik 凸包/凹包普遍弦熵判据**！
3. **半凹性（Semiconcavity）$\iff$ Oleinik 单侧斜率衰减界**：当 $H''(p) \ge c > 0$ 一致凸时，对偶函数满足 $0 < L''(q) \le \frac{1}{c}$。在 Hopf–Lax 公式 (15.39) 中，每个固定 $y$ 对应的二次型函数 $x \mapsto u_0(y) + t L\left(\frac{x-y}{t}\right)$ 的二阶导数恒满足 $\le \frac{1}{ct}$；对任意指标集取**下确界（$\min_y$）保持上凸二阶差商上界不变**！即对一切 $x \in \mathbb{R}, h > 0, t > 0$：
   $$u(x + h, t) - 2u(x, t) + u(x - h, t) \le \frac{h^2}{ct} \quad \Big(\text{即 } u(\cdot, t) - \frac{|\cdot|^2}{2ct} \text{ 为凹函数！}\Big). \tag{15.45}$$
   将此半凹性差商写成导数 $v = \partial_x u$ 的单侧增量，立即还原出第 14 章 §14.3 著名的 **Oleinik 稀疏平坦化熵界** $v(x+h, t) - v(x, t) \le \frac{h}{ct}$！（严格分布层面的完整证明亦可令粘性近似 $v^\varepsilon = \partial_x u^\varepsilon$ 对 $\partial_t u^\varepsilon + H(\partial_x u^\varepsilon) = \varepsilon \partial_x^2 u^\varepsilon$ 求导，得 $\partial_t v^\varepsilon + \partial_x f(v^\varepsilon) = \varepsilon \partial_x^2 v^\varepsilon$，由 $u^\varepsilon \to u$ 一致收敛与 $v^\varepsilon \to \partial_x u$ 强收敛闭环！）

> **【高维警钟：为什么 $n \ge 2$ 时 HJE 与守恒律分道扬镳？】**  
> 在高维空间 $n \ge 2$ 中，若对 $\partial_t u + H(\nabla u) = 0$ 求梯度令 $\mathbf{v} = \nabla u \in \mathbb{R}^n$，由于无旋约束 $\partial_i v_j = \partial_j v_i$，得到的是耦合双曲方程组 $\partial_t v_i + \partial_i H(\mathbf{v}) = 0$，它**并不是**标准多维标量守恒律，一般双曲方程组至今尚无全局大初值适定性理论；反观标量 Hamilton–Jacobi 方程 $u(x,t)$，无论空间维数 $n = 2, 3$ 还是 $n = 1000$，Crandall–Lions 粘性解都稳稳享有全局存在唯一性与比较原理！

![图 15.5：Hopf–Lax 抛物面下包络几何与一维 HJE 粘性解—Burgers 守恒律熵解微分对偶图谱](./img/fig_15_5.png)

*图 15.5：Hopf–Lax 变分下包络几何与一维 Hamilton–Jacobi 粘性解—无粘 Burgers 熵解的精确微分对偶。(a1–b1) 初始屋脊 $u_0(x)=-|x|$ 下，左右两族抛物面在 $x=0$ 等值相交生成半凹折角，其空间导数 $v=\partial_x u$ 精确对应满足 Lax 熵条件的静止压缩激波；(a2–b2) 初始凹谷 $u_0(x)=+|x|$ 下，原点发出的中心抛物面 $\frac{x^2}{2t}$ 填平凹角实现 $C^{1,1}$ 光滑拼接，其导数精确生成线性稀疏波扇 $v=x/t$。*

### 15.4.3 流形距离函数的割迹（Cut Locus）几何与弱 KAM 理论视野

离开欧氏常系数模型，粘性解在弯曲黎曼流形与现代哈密顿动力系统中更展现出惊人的几何统摄力。

设 $(M, g)$ 为完备连通的 $n$ 维光滑黎曼流形，固定源点 $x_0 \in M$（或一般紧致靶子流形 $K \subset M$）。考虑黎曼距离函数 $d_g(x) := \operatorname{dist}_g(x, x_0)$。在源点 $x_0$ 周围充分小的测地法坐标球 $B_r(x_0)$ 内，指数映射 $\exp_{x_0}$ 是微分同胚，每一点由唯一最短测地线连接，$d_g$ 在 $B_r(x_0) \setminus \{x_0\}$ 上 $C^\infty$ 光滑并满足**黎曼程函方程**：

$$|\nabla_g u(x)|_g - 1 = \sqrt{g^{ij}(x)\,\partial_i u(x)\,\partial_j u(x)} - 1 = 0 \quad \text{in } M \setminus \{x_0\}, \qquad u(x_0) = 0. \tag{15.46}$$

然而，在紧致流形（如球面 $S^n$、环面 $\mathbb{T}^n$ 或凹凸起伏的椭球面）上，测地线向前延伸到一定距离后必然丧失“全局最短”桂冠！沿单位切球面 $S_{x_0} M = \{ \mathbf{v} \in T_{x_0} M : |\mathbf{v}|_g = 1 \}$ 的每条单位速测地线 $\gamma_{\mathbf{v}}(s) := \exp_{x_0}(s\mathbf{v})$，定义其保持全局最短的临界寿命 $s_{\text{cut}}(\mathbf{v}) := \sup\{ s > 0 : d_g(\gamma_{\mathbf{v}}(s)) = s \}$。所有临界终点的集合

$$\operatorname{Cut}(x_0) := \Big\{ \exp_{x_0}\big(s_{\text{cut}}(\mathbf{v})\mathbf{v}\big) \in M : \mathbf{v} \in S_{x_0} M,\ s_{\text{cut}}(\mathbf{v}) < \infty \Big\} \tag{15.47}$$

便是亨利·庞加莱（Henri Poincaré, 1905）引入微分几何的著名概念——$x_0$ 的**割迹（Cut Locus）**（例如球面北极点的割迹恰为南极单点；扁椭球面上一般点的割迹是一段连接两处脐点焦散尖点的光滑弧段；带洞非凸欧氏区域中边界距离函数 $d_{\partial\Omega}(x)$ 的割迹恰为区域的**中轴骨架 Medial Axis**！）。

粘性解理论与黎曼割迹之间存在着严丝合缝的几何对偶（Klingenberg 引理与 Mantegazza–Mennucci 定理）：
1. **全局程函刻画**：黎曼距离函数 $d_g(x)$ 是程函方程 (15.46) 在 $M \setminus \{x_0\}$ 上满足 $u(x_0)=0$（无穷远增长若非紧）的**唯一粘性解**。
2. **割迹的双重诞生机制与射流图谱**：点 $x \in M \setminus \{x_0\}$ 落在割迹 $\operatorname{Cut}(x_0)$ 上，当且仅当发生以下两种几何事件之一：
   - **多测地线等距碰撞（Maxwell 竞争点 / 不可微奇点集 $\operatorname{Sing}(d_g)$）**：至少有**两条不同**的最短测地线 $\gamma_1, \gamma_2$ 从 $x_0$ 同时抵达 $x$！此时 $d_g$ 在 $x$ 处严格不可微：次微分集为空 $D^- d_g(x) = \emptyset$，而超微分集 $D^+ d_g(x)$ 恰为所有抵达 $x$ 的最短测地线末端余切向量 $\dot{\gamma}_\alpha(d_g(x))^\flat$ 张成的非退化**紧凸包**！
   - **首共轭点聚焦（Conjugate Point / 焦散尖端）**：测地线族在 $x$ 处发生一阶变分无穷小汇聚（Jacobi 场归零，指数映射奇异），它恰是割迹折痕在光滑空间中“无中生有萌芽生长”的尖点端点（Cusp Tip）！
   可以严格证明：$d_g$ 局部半凹（Semiconcave），不可微奇点集 $\operatorname{Sing}(d_g)$ 是 $(n-1)$-可求长集（Hausdorff 维数至多 $n-1$），且其闭包精确还原整条割迹：**$\overline{\operatorname{Sing}(d_g)} = \operatorname{Cut}(x_0)$**！

将这一几何视野推向无穷时域哈密顿动力系统，便诞生了近三十年动力系统与偏微分方程交叉领域的璀璨明珠——Albert Fathi（1997）创立的**弱 KAM 理论（Weak KAM Theory）**。  
考察紧致流形 $M$（典型如 $n$ 维环面 $\mathbb{T}^n = \mathbb{R}^n / \mathbb{Z}^n$）上的经典力学 Tonelli 哈密顿量 $H(x, p) = \frac{1}{2}|p|_g^2 + V(x)$。经典分析力学中的 **KAM（Kolmogorov–Arnold–Moser）理论**试图在余切相空间 $T^*\mathbb{T}^n$ 中寻找动量由光滑梯度场给出的不变拉格朗日环面 $\mathcal{T}_c = \{ (x, c + \nabla u(x)) : x \in \mathbb{T}^n \}$（$c \in \mathbb{R}^n$ 为平均旋转动量/上同调类）。根据第 3 章 §3.3 的辛几何原理，$\mathcal{T}_c$ 在哈密顿流下不变，当且仅当生成函数 $u : \mathbb{T}^n \to \mathbb{R}$ 满足**定常遍历（胞腔）Hamilton–Jacobi 方程**：

$$H\big(x, c + \nabla u(x)\big) = \overline{H}(c), \qquad x \in \mathbb{T}^n. \tag{15.48}$$

当周期势阱 $V(x)$ 振幅较小时，KAM 定理保证对大部分无理频率都存在光滑 $C^\infty$ 解 $u$ 与光滑不变环面；然而一旦势阱加深进入混沌区，光滑不变环面纷纷破碎成康托尔尘埃状的**Aubry–Mather 集**，方程 (15.48) 的**全局 $C^1$ 经典解彻底灭绝**！

1987 年，Lions、Papanicolaou 与 Varadhan 在周期均匀化研究中（通过令折扣方程 $\lambda u_\lambda + H(x, c + \nabla u_\lambda) = 0$ 中 $\lambda \to 0^+$，证明 $-\lambda u_\lambda(x)$ 一致收敛于唯一有效哈密顿常数 $\overline{H}(c)$，即 Mañé 临界值！），随后由 Fathi 系统几何化，揭示了一个震撼的事实：**哪怕所有光滑 KAM 环面都已灰飞烟灭，对每一个上同调类 $c \in \mathbb{R}^n$，定常方程 (15.48) 永远存在全局 Lipschitz 连续的粘性解（称为后向弱 KAM 解 $u_-$）！**
- 每一个弱 KAM 粘性解 $u_-$ 虽然在割迹上带有折角，但从 $\mathbb{T}^n$ 上**任意一点 $x$** 出发，都至少存在一条向过去无限延伸的**后向校准曲线（Backward Calibrated Curve）** $\gamma : (-\infty, 0] \to \mathbb{T}^n$（满足 $\gamma(0) = x$，且在一切历史区间 $[-t, 0]$ 上精确取到最小作用量 $u_-(x) - u_-(\gamma(-t)) = \int_{-t}^0 [L(\gamma, \dot{\gamma}) - c\cdot\dot{\gamma} + \overline{H}(c)]\,ds$）；
- 沿着校准曲线回溯历史（$s < 0$），轨迹**永远避开割迹**，其上 $u_-$ 处处严格可微，$\dot{\gamma}(s) = \nabla_p H(\gamma(s), c + \nabla u_-(\gamma(s)))$ 严格遵循经典牛顿-哈密顿运动定律；当 $s \to -\infty$ 时，所有校准曲线一致渐近盘旋收敛到相空间中破碎环面的幽灵骨架——**投影 Aubry–Mather 不变集**！粘性解以一己之力完成了经典 KAM 理论在非微扰大振幅混沌区域的壮丽复兴。

![图 15.6：弯曲流形与非凸区域距离函数的割迹（Cut Locus）、焦散尖点与弱 KAM 校准曲线图景](./img/fig_15_6.png)

*图 15.6：距离函数的割迹（Cut Locus）奇点生成几何与相空间弱 KAM 粘性解结构。(a) 椭圆域边界距离函数 $d_{\partial\Omega}(x)$ 的等值波前在首共轭焦散尖点 $x_{\text{conj}}^\pm$ 处催生一维割迹骨架 $\operatorname{Cut}(\partial\Omega)$，双最短法线在此等长碰撞并被粘性包络截断；(b) 圆环单摆在临界能量 $\overline{H}(c)=1$ 下的后向弱 KAM 粘性解动量图 $p=c+u_-'(x)$，在割迹 $x_{\text{cut}}$ 处发生向下跳跃，使全体后向校准轨道在 $s\to-\infty$ 时避开奇点渐近收敛于 Aubry–Mather 双曲不动点集 $\widetilde{\mathcal{A}}$。*

### 15.4.4 计算几何实现：Barles–Souganidis 单调性判据、迎风 Godunov 离散与快速扫描（Fast Sweeping）最优导航

现在我们将目光投向工程实战：给定含复杂岛屿障碍物 $\mathcal{O}$ 与非均匀涡旋背景风场 $\mathbf{W}(x) = (W_1(x), W_2(x))$（满足可控条件 $|\mathbf{W}(x)| < v_0(x)$）的二维海域 $\Omega = [0, L_x] \times [0, L_y]$，如何在计算机网格上高精度、高效率地求出 Zermelo 最短时间 HJB 方程 (15.10)
$$H\big(x, \nabla u(x)\big) := v_0(x)|\nabla u(x)| - \mathbf{W}(x)\cdot\nabla u(x) - 1 = 0 \quad \text{in } \Omega_{\text{free}}, \qquad u|_{\mathcal{K}} = 0 \tag{15.49}$$
的**唯一物理粘性解**，而绝不误入 `§15.2.1` 那无穷多个锯齿伪弱解的陷阱？

#### 1. 为什么中心差分必然失败？Barles–Souganidis 单调收敛定理
如果在均匀网格 $(x_i, y_j) = (ih, jh)$ 上盲目套用二阶中心差分近似一阶导数，例如在一维程函方程 $|u'|-1=0$ 中写下 $\left|\frac{u_{i+1} - u_{i-1}}{2h}\right| - 1 = 0$，灾难将瞬间降临：奇偶网格点完全解耦，高频棋盘振荡误差 $(-1)^i h$ 的中心差分为零，且格式对整体变号 $\pm(|u'|-1)=0$ 完全对称——它**既不认识消失粘性的曲率符号，也违背离散极值原理**，迭代要么剧烈发散，要么收敛到满盘锯齿伪解！

1991 年，Guy Barles 与 Panagiotis E. Souganidis 给出了粘性解数值分析的最高宪法——**Barles–Souganidis 收敛定理**：对于满足比较原理的方程 $F(x, u, \nabla u) = 0$，离散网格格式 $\widehat{F}_h\big(x_i, u_i, \{u_i - u_j\}_{j \neq i}\big) = 0$ 只要同时满足：
1. **相容性（Consistency）**：对光滑测试函数 $\varphi$，当 $h \to 0$ 时 $\widehat{F}_h \to F$；
2. **单调性（Monotonicity）**：$\widehat{F}_h$ 关于中心节点值 $u_i$ **单调不减**，关于所有邻居节点值 $u_j$（$j \neq i$）**单调不增**（即增加邻居代价绝不会降低中心点代价——离散比较原理的等价表述！）；
3. **稳定性（$L^\infty$ Stability）**：离散解一致有界 $\|u_h\|_{L^\infty} \le C$；

则当网格加密 $h \to 0^+$ 时，离散解 $u_h$ **必然一致收敛于唯一的 Crandall–Lions 粘性解**！

#### 2. Godunov 迎风数值哈密顿量与四象限因果二次求解器
如何构造满足 Barles–Souganidis 单调性的离散算子？核心物理直觉只有四个字：**顺风寻源（Upwinding）**——波前与代价信息永远从“到达时间更小”的上游邻居向当前节点传播！

记 $(i, j)$ 处的单侧前向与后向差商为 $D_x^\pm u_{i,j} = \pm\frac{u_{i\pm 1, j} - u_{i,j}}{h}$、$D_y^\pm u_{i,j} = \pm\frac{u_{i, j\pm 1} - u_{i,j}}{h}$。
- **各向同性基准（无风 $\mathbf{W} \equiv \mathbf{0}$）**：经典 **Rouy–Tourin / Osher–Sethian Godunov 迎风格式**将 (15.49) 离散为
  $$v_{i,j}\sqrt{ \max\!\big((D_x^- u_{i,j})_+,\ (-D_x^+ u_{i,j})_+\big)^2 + \max\!\big((D_y^- u_{i,j})_+,\ (-D_y^+ u_{i,j})_+\big)^2 } - 1 = 0, \tag{15.50}$$
  其中 $(z)_+ = \max(z, 0)$。记左右最小邻居 $a := \min(u_{i-1,j}, u_{i+1,j})$，上下最小邻居 $b := \min(u_{i,j-1}, u_{i,j+1})$，慢度步长 $\tau_0 := h / v_{i,j}$。直接解局部方程 $\sqrt{((u - a)_+)^2 + ((u - b)_+)^2} = \tau_0$，得到显式解析更新率：
  $$u_{i,j}^{\text{new}} = \begin{cases}
  \min(a, b) + \tau_0, & \text{若 } |a - b| \ge \tau_0 \quad (\text{单轴特征主导}), \\
  \dfrac{a + b + \sqrt{2\tau_0^2 - (a - b)^2}}{2}, & \text{若 } |a - b| < \tau_0 \quad (\text{双轴斜向波前合成}).
  \end{cases} \tag{15.51}$$
  一眼可见：$u_{i,j}^{\text{new}}$ 关于 $a, b$ 严格单调不减，天然满足 Barles–Souganidis 单调性与严格因果性 $u_{i,j}^{\text{new}} > \min(a,b)$！
- **一般涡旋风场精确迎风推广（$\mathbf{W} \neq \mathbf{0},\ |\mathbf{W}| < v_0$）**：当存在强横风或涡旋时，最优航迹方向 $\mathbf{v}^* = \mathbf{W} - v_0\frac{\nabla u}{|\nabla u|}$ 与波前法向 $\nabla u$ **不再共线**（船头必须偏航蟹行以抵消风漂！）。此时最严谨保结构的离散是在围绕 $(i,j)$ 的**四个网格直角三角形象限** $(s_x, s_y) \in \{-1, +1\}^2$ 上执行局部动态规划（半拉格朗日 / 象限迎风法）：
  考察象限邻居 $u_A = u_{i + s_x, j}$ 与 $u_B = u_{i, j + s_y}$。首先，若航迹沿网格轴线直奔 $A$（位移 $\Delta\mathbf{x} = (s_x h, 0)$），由航行风三角二次方程 $|\Delta\mathbf{x} - \tau\mathbf{W}| = v_0 \tau$ 精确解出单步逆风飞行时间（即 **Randers–Finsler 度量范数**）：
  $$\tau_{\text{edge}}(\Delta\mathbf{x}) = \frac{-\Delta\mathbf{x}\cdot\mathbf{W} + \sqrt{(\Delta\mathbf{x}\cdot\mathbf{W})^2 + (v_0^2 - |\mathbf{W}|^2)|\Delta\mathbf{x}|^2}}{v_0^2 - |\mathbf{W}|^2} > 0, \tag{15.52}$$
  给出轴线候选值 $u_A + \tau_{\text{edge}}(s_x h, 0)$ 与 $u_B + \tau_{\text{edge}}(0, s_y h)$。其次，若波前斜穿过象限内部，将线性插值梯度 $p_1 = s_x\frac{u_A - u}{h}$、$p_2 = s_y\frac{u_B - u}{h}$ 代入 $v_0^2(p_1^2 + p_2^2) = (1 + W_1 p_1 + W_2 p_2)^2$，化简为关于增量 $d := u - u_A$ 的标准一元二次方程（记 $\delta = u_A - u_B,\ \tilde{w}_1 = s_x W_1,\ \tilde{w}_2 = s_y W_2,\ w_s = \tilde{w}_1 + \tilde{w}_2,\ r_0 = h - \tilde{w}_2\delta$）：
  $$(2v_0^2 - w_s^2)d^2 + (2v_0^2\delta + 2 r_0 w_s)d + (v_0^2\delta^2 - r_0^2) = 0! \tag{15.53}$$
  注意由 $|\mathbf{W}| < v_0$ 及 Cauchy–Schwarz 不等式恒有首项系数 $2v_0^2 - w_s^2 \ge 2(v_0^2 - |\mathbf{W}|^2) > 0$！仅当实根满足正梯度条件 $r_0 - w_s d > 0$ 且对应物理最优速度 $\mathbf{v}^* = \mathbf{W} - v_0\frac{p}{|p|}$ 确实指向该象限内部（**迎风因果锥检验：$s_x v_1^* \ge 0$ 且 $s_y v_2^* \ge 0$**）时，采纳内部候选根 $u_A + d$；最后遍历四象限取最小并更新 $u_{i,j} \leftarrow \min(u_{i,j}, u_{\text{cand}})$！当 $\mathbf{W} = \mathbf{0}$ 时，(15.53) 一字不差退化回经典公式 (15.51)！

#### 3. 快速扫描法（Fast Sweeping Method）：四象限交替 Gauss–Seidel 线性复杂度奇迹
有了局部迎风更新公式，全网格 $N = M_x \times M_y$ 个非线性代数方程耦合在一起，如何快速求解？如果用伪时间步显式松弛迭代，信息每步只走一格，需要 $O(N^{1/2})$ 步、总复杂度 $O(N^{3/2})$；如果用类 Dijkstra 堆排序波前推进（Fast Marching Method），不仅每步堆维护需 $O(N \log N)$，而且在强各向异性风场 $\mathbf{W} \neq \mathbf{0}$ 下特征线与梯度脱钩会导致单遍贪心冻结出错！

2003–2005 年，Tsai、Cheng、Osher 与赵宏凯（Hongkai Zhao）提出的**快速扫描法（Fast Sweeping Method）**用极其简洁的几何洞察彻底终结了这一瓶颈：将二维平面上所有可能的特征线传播方向 $S^1$ 划分为四个 $90^\circ$ 直角扇区（东北、西北、西南、东南），在原数组上直接就地（In-place）执行 **Gauss–Seidel 四向交替词典序扫描**：
1. **扫描 1（东北扇区）**：$i = 1 \to M_x,\ j = 1 \to M_y$；
2. **扫描 2（西北扇区）**：$i = M_x \to 1,\ j = 1 \to M_y$；
3. **扫描 3（西南扇区）**：$i = M_x \to 1,\ j = M_y \to 1$；
4. **扫描 4（东南扇区）**：$i = 1 \to M_x,\ j = M_y \to 1$。

为什么它快得惊人？在均匀或缓变介质中，任何一条直线特征射线必定完整落在上述四个象限扇区之一内——一旦轮到匹配该象限的那一次 Gauss–Seidel 扫描，特征信息顺着下标递增方向一路接力到底，**单轮四次扫描（仅 $4N$ 次算术操作！）就能把无穷远直线因果链一次性贯通**！即便海域中存在多边形岛屿绕射与涡旋弯曲特征线，每绕过一个拐角只需多加一轮扫描，通常仅需 **6–8 轮扫描（严格 $O(N)$ 线性时间复杂度，与网格加密程度 $h$ 无关！）** 即可收敛至机器精度 $10^{-13}$！

![图 15.7：二维迎风 Godunov 四象限模板与快速扫描法（Fast Sweeping）四向交替因果覆盖原理图](./img/fig_15_7.png)

*图 15.7：各向异性 Zermelo–Godunov 四象限局部因果更新与快速扫描法（Fast Sweeping）全向特征覆盖原理。(a) 在横风 $\mathbf{W}$ 下，最优对地速度 $\mathbf{v}^*$ 与梯度 $-\nabla u$ 发生偏航分离，局部二次方程解必须通过象限因果锥检验（$s_x v_1^* \ge 0,\ s_y v_2^* \ge 0$）以确保 Barles–Souganidis 单调性；(b) 四种交替词典序 Gauss–Seidel 扫描将全部 $360^\circ$ 特征传播方向拆分为四个正交扇区逐一扫通，实现 $O(N)$ 线性复杂度收敛。*

下面给出自包含、可直接复现的二维涡旋风场与障碍海域 Zermelo–Godunov 快速扫描及最优轨迹回溯核心 Python 算法实现（对应 `sec15_04_fast_sweeping_optimal_navigation.py` 核心引擎）：

```python
import numpy as np

def zermelo_fast_sweeping_2d(v0, Wx, Wy, target_mask, obstacle_mask, h, tol=1e-11, max_iter=15):
    """
    二维各向异性 Zermelo 最短时间 HJB 方程 v0*|grad u| - W·grad u - 1 = 0
    四象限因果迎风快速扫描求解器 (满足 |W| < v0, 网格步长 h)
    """
    Mx, My = v0.shape
    INF = 1e8
    u = np.full((Mx, My), INF, dtype=np.float64)
    u[target_mask] = 0.0
    free_mask = (~target_mask) & (~obstacle_mask)

    def edge_time(dx, dy, v, wx, wy):
        # 公式 (15.52): Randers-Finsler 轴向精确逆风航行耗时
        vw = dx * wx + dy * wy
        d2 = dx * dx + dy * dy
        v2_w2 = v * v - (wx * wx + wy * wy)
        return (-vw + np.sqrt(max(vw * vw + v2_w2 * d2, 0.0))) / v2_w2

    def local_upwind_update(i, j):
        v, wx, wy = v0[i, j], Wx[i, j], Wy[i, j]
        best = u[i, j]
        for sy in (-1, 1):
            if 0 <= j + sy < My and not obstacle_mask[i, j + sy] and u[i, j + sy] < INF:
                best = min(best, u[i, j + sy] + edge_time(0.0, sy * h, v, wx, wy))
        for sx in (-1, 1):
            if not (0 <= i + sx < Mx) or obstacle_mask[i + sx, j]:
                continue
            uA = u[i + sx, j]
            if uA < INF:
                best = min(best, uA + edge_time(sx * h, 0.0, v, wx, wy))
            for sy in (-1, 1):
                if not (0 <= j + sy < My) or obstacle_mask[i, j + sy]:
                    continue
                uB = u[i, j + sy]
                if uA >= INF or uB >= INF:
                    continue
                # 公式 (15.53): 象限内部斜向波前二次方程与迎风因果锥检验
                delta = uA - uB
                w1, w2 = sx * wx, sy * wy
                ws, r0 = w1 + w2, h - w2 * delta
                A_coef = 2.0 * v * v - ws * ws
                B_coef = 2.0 * v * v * delta + 2.0 * r0 * ws
                C_coef = v * v * delta * delta - r0 * r0
                disc = B_coef * B_coef - 4.0 * A_coef * C_coef
                if disc >= 0.0:
                    sqrt_d = np.sqrt(disc)
                    for sign in (-1.0, 1.0):
                        d_root = (-B_coef + sign * sqrt_d) / (2.0 * A_coef)
                        if r0 - ws * d_root <= 0.0:
                            continue
                        u_cand = uA + d_root
                        p1, p2 = sx * (uA - u_cand) / h, sy * (uB - u_cand) / h
                        p_norm = np.hypot(p1, p2)
                        if p_norm > 1e-14:
                            vx_opt, vy_opt = wx - v * p1 / p_norm, wy - v * p2 / p_norm
                            if sx * vx_opt >= -1e-12 and sy * vy_opt >= -1e-12:
                                best = min(best, u_cand)
        return best

    sweep_orders = [
        (range(Mx), range(My)),         (range(Mx - 1, -1, -1), range(My)),
        (range(Mx - 1, -1, -1), range(My - 1, -1, -1)), (range(Mx), range(My - 1, -1, -1))
    ]
    for it in range(max_iter):
        u_prev = u.copy()
        for irange, jrange in sweep_orders:
            for i in irange:
                for j in jrange:
                    if free_mask[i, j]:
                        u[i, j] = local_upwind_update(i, j)
        if np.max(np.abs(u[free_mask] - u_prev[free_mask])) < tol:
            break
    return u
```

算出全局最短时间粘性解场 $u_{i,j}$ 后，两项激动人心的几何特征即刻唾手可得：
1. **割迹（Cut Locus）折痕自动提取**：在光滑海域中，左右差商 $D_x^+ u_{i,j} - D_x^- u_{i,j} = O(h)$；唯独在双路径等时交汇的屋脊折痕上，单侧梯度发生 $O(1)$ 负向跳变！因此只需计算离散半凹度跳跃指示子 $\mathcal{J}_{i,j} := \max(D_x^- u_{i,j} - D_x^+ u_{i,j}, 0) + \max(D_y^- u_{i,j} - D_y^+ u_{i,j}, 0)$，无需任何流形拓扑追踪，岛屿背风区与急流剪切带背后的复杂分叉割迹网络便如闪电纹理般清晰浮现！
2. **全局最优航线回溯合成**：由闭环反馈律 (15.8)，从海域任意起点 $x_{\text{start}}$ 出发，积分常微分方程 $\dot{y}(s) = \mathbf{W}(y) - v_0(y)\frac{\nabla u(y)}{|\nabla u(y)|}$，航行器便会自动借顺风急流加速、巧妙绕开逆风涡心与多边形礁石；而若起点恰取在割迹 $\operatorname{Cut}(\mathcal{K})$ 上，向左、向右微扰 $10^{-4}$ 步长即射出两条耗时分秒不差却分道扬镳的对称最优航线！

![图 15.8：涡旋风场与多边形岛屿海域的最短时间波前、割迹折痕（Cut Locus）与分岔最优航线可视化](./img/fig_15_8.png)

*图 15.8：二维涡旋风场与多边形岛屿海域中 Zermelo 最短时间 HJB 粘性解的快速扫描数值实验。(a) 等时波前轮廓在绕过岛屿 $\mathcal{O}_1, \mathcal{O}_2$ 与穿越剪切风带后发生碰撞，沿洋红色割迹 $\operatorname{Cut}(\mathcal{K})$ 形成不可微折角；回溯航线自动借顺风加速绕障，且从割迹点 $x_{\text{bif}}$ 出发微扰即分裂出两条等耗时分岔最优航线；(b) 三种网格尺度下快速扫描法均在 3–4 轮（十余次单向扫描步）内跌至机器精度，验证严格的 $O(N)$ 网格无关收敛效率。*

---

## 本章小结：物理—几何—分析对照表

本章为非线性一阶偏微分方程锻造了坚不可摧的现代分析与几何基石。下表浓缩了本章的核心概念架构：

| 核心主题 | 物理与控制模型锚点 | 核心几何图景 | 严格数学定理与分析武器 |
| :--- | :--- | :--- | :--- |
| **Hamilton–Jacobi–Bellman (HJB) 方程** (`§15.1`) | 受控系统最小代价 $u(x,t)$、Zermelo 风场最短时间导航 | 动态规划无穷小扇形探路；关于动量 $p$ 的仿射函数族上包络（天然凸性）；多条等耗时最优路径交汇雕刻出向上屋脊折角 | **定理 15.1**（Bellman 动态规划原理）；终端 HJB 方程 $-\partial_t u + \max_\alpha\{-f\cdot\nabla u - L\} = 0$ 与最优反馈合成律 (15.8) |
| **Crandall–Lions 粘性解** (`§15.2`) | 微观布朗扰动消失粘性极限 $-\varepsilon\Delta u^\varepsilon + F = 0$ | 用光滑 $C^1$ 探针从上方压住山峰（测下解，$D^+ u$）、从下方顶住深谷（测上解，$D^- u$）；屋脊允许上切扇而无下切面，一举淘汰锯齿凹谷伪解 | **定义 15.1–15.2**（粘性上下解与射流锥）；**命题 15.1–15.2**（探针-射流等价与 $C^0$ 一致收敛闭性）；**定理 15.2**（值函数粘性存在性） |
| **双倍变量比较原理** (`§15.3`) | 谐振弹簧 $\frac{|x-y|^2}{2\varepsilon}$ 牵引双粒子寻找力学平衡斜率 | 跨空间制造一对具有**完全相同切斜率 $p_\varepsilon = \frac{x_\varepsilon - y_\varepsilon}{\varepsilon}$** 的上下光滑旋转抛物面探针，绕开折角不可微死结 | **引理 15.1**（弹性能 $o(1)$ 消散）；**定理 15.3 & 推论 15.1**（定常与程函凸缩放比较原理）；**定理 15.4**（演化 $L^\infty$ 收缩半群） |
| **变分包络、守恒律对偶、割迹与快速扫描** (`§15.4`) | 自由粒子最小作用量、一维气体激波势函数、流形最短测地线与航海规划 | Hopf–Lax 抛物面下包络；连续屋脊折角 $\leftrightarrow$ Rankine–Hugoniot 熵激波；流形割迹 $\operatorname{Cut}(x_0)$ 与弱 KAM 校准轨道；四象限因果扫描 | **定理 15.5**（Hopf–Lax 唯一粘性解）；**命题 15.3**（HJE 粘性解 $\iff$ 守恒律熵解对偶）；Barles–Souganidis 单调收敛定理与 $O(N)$ Fast Sweeping 算法 |

**通往下游章节的脉络**：
- 在**第 21 章 §21.1（自由边界与障碍变分不等式）**中，带提前停止权的最优控制（美式期权与弹性膜障碍）直接表现为分段 HJB 粘性变分不等式 $\min\{-\partial_t u + H, u - \psi\} = 0$；
- 在**第 23 章 §23.3（水平集平均曲率流）**中，Crandall–Lions 二阶退化抛物粘性解将使演化曲面不施任何外科手术便平滑穿越三维哑铃颈缩拓扑奇点；
- 在**第 27 章 §27.2（最优传输 Benamou–Brenier 公式）**、**第 29 章 §29.3（KPZ 随机生长界面）**与**第 32 章 §32.3（扩散生成大模型对数分数场）**中，Hamilton–Jacobi 方程与粘性折痕（Cut Locus）将作为概率几何与人工智能生成流的对偶心脏再度登场！

---

## 精选分层习题

### 【第一梯度：物理建模与解析求解】

**习题 15.1（Hopf–Lax 包络显式计算、折痕轨迹与 Burgers 激波对偶验证）**  
考察一维二次 Hamilton–Jacobi 初值问题：
$$\partial_t u + \frac{1}{2}(\partial_x u)^2 = 0 \quad \text{in } \mathbb{R} \times (0, \infty), \qquad u(x, 0) = u_0(x) := \max(1 - |x|, 0).$$
（即初值 $u_0(x)$ 在 $[-1, 1]$ 上为高度 $1$ 的紧支正帐篷，在 $|x| \ge 1$ 外恒为 $0$。）
1. 写出该方程对应的拉格朗日对偶函数 $L(q)$，并利用 Hopf–Lax 公式 (15.39) 分段求出任意时刻 $t > 0$ 的显式全局粘性解 $u(x, t)$（特别注意区分 $0 < t \le 2$ 与 $t > 2$ 两个阶段！）。
2. 精确求出 $u(x, t)$ 中不可微折角在 $(x, t)$ 时空平面上的运动轨迹曲线 $x = s(t)$，说明 $y = -1$ 处的凸凹角如何瞬间磨平为抛物过渡弧，而 $y = 0$ 与 $y = +1$ 处的梯度变化又各自走向何种几何命运。
3. 对 $u(x, t)$ 关于 $x$ 求导得 $v(x, t) = \partial_x u(x, t)$，写出 $v(x, 0)$ 的方波跳变初值，直接验证 $v(x, t)$ 在折痕轨迹上严格满足无粘 Burgers 方程的 Rankine–Hugoniot 条件与 Lax 熵条件（并在大时间下演化为第 14 章 §14.3 的三角锯齿波）。

> **【思路提示】**  
> $H(p) = \frac{1}{2}p^2$ 的 Legendre 对偶为 $L(q) = \frac{1}{2}q^2$。求 $\min_y \{ u_0(y) + \frac{(x-y)^2}{2t} \}$ 时，仔细对比初值斜率 $v_0(x) = u_0'(x)$ 的三处跳变：在左坡脚 $x = -1$ 处，$v_0$ 从 $0$ 跃升至 $+1$（左慢右快，$v_- < v_+$），向上弯折的 V 形凹角在 $t > 0$ 瞬间被抛物面下包络抹圆为光滑抛物弧 $\frac{(x+1)^2}{2t}$（对应 Burgers 稀疏波扇 $v = \frac{x+1}{t}$）；在帐篷顶 $x = 0$ 处，$v_0$ 从 $+1$ 骤降至 $-1$（左快右慢，$v_- > v_+$），形成对称静止屋脊折痕 $s_0(t) = 0$（直至 $t = 2$ 被两侧稀疏波追上后向右偏折为曲线激波！）；在右坡脚 $x = +1$ 处，$v_0$ 从 $-1$ 跃升至 $0$，同样张开为稀疏抛物弧 $\frac{(x-1)^2}{2t}$。

**习题 15.2（线性二次型调节器 LQR 的 HJB 约化与矩阵 Riccati 方程）**  
在航空航天姿态稳定控制中，设受控线性系统为 $\dot{y}(s) = M y(s) + N \alpha(s)$（$s \in (t, T),\ y(t) = x \in \mathbb{R}^n$，此时控制输入无界 $\alpha(s) \in \mathbb{R}^m$），二次代价泛函为
$$J_{x,t}[\alpha(\cdot)] = \frac{1}{2}\int_t^T \Big( \langle Q y(s), y(s)\rangle + \langle R \alpha(s), \alpha(s)\rangle \Big)\,ds + \frac{1}{2}\langle P_T y(T), y(T)\rangle,$$
其中矩阵 $Q \ge 0, P_T \ge 0$ 对称半正定，控制权重矩阵 $R > 0$ 对称严格正定。
1. 利用 Bellman 动态规划原理写出值函数 $u(x, t)$ 满足的终端值 HJB 偏微分方程，显式求出关于 $\alpha \in \mathbb{R}^m$ 的二次极值及最优线性状态反馈律 $\alpha^*(x, t)$。
2. 试探二次型光滑解 $u(x, t) = \frac{1}{2}\langle P(t) x, x\rangle$（$P(t)$ 为对称矩阵函数），导出 $P(t)$ 满足的终端值**矩阵 Riccati 常微分方程**，并解释为什么该问题全局不存在不可微折角奇点。

> **【思路提示】**  
> 在 $\max_{\alpha \in \mathbb{R}^m} \{ -(Mx + N\alpha)\cdot p - \frac{1}{2}\langle Qx, x\rangle - \frac{1}{2}\langle R\alpha, \alpha\rangle \}$ 中，因 $R > 0$ 正定，关于 $\alpha$ 求梯度令为零即得唯一最大值点 $\alpha^* = -R^{-1} N^\top p$。代入 $\nabla u(x, t) = P(t)x$ 并对比二次型系数，可得 $-\dot{P} - P M - M^\top P + P N R^{-1} N^\top P - Q = 0,\ P(T) = P_T$。由于拉格朗日量关于 $(y, \alpha)$ 联合严格凸且动力学线性，任意 $(x,t)$ 的最优控制轨迹唯一，不存在双路径等值竞争，故值函数全局 $C^\infty$ 光滑。

**习题 15.3（Zermelo 均匀横风渡河最短时间航向与 Randers–Finsler 对偶几何）**  
设宽度为 $D > 0$ 的平直河道为带状域 $\Omega = \mathbb{R} \times (0, D)$，水流沿水平方向以恒定速度 $\mathbf{W} = (w, 0)$（$0 < w < v_0$）向右流动，船在静水中的最大速率为常数 $v_0$。
1. 写出船从河道内任一点 $(x_1, x_2)$ 抵达北岸靶直线 $\mathcal{K} = \{ x_2 = D \}$（不限登陆横坐标）的最短时间 HJB 方程，求出唯一粘性解 $u(x_1, x_2)$ 与最优航向控制 $\alpha^*$。
2. 若目标改为北岸固定码头点 $x_{\text{goal}} = (0, D)$，利用 (15.52) 写出全局值函数 $u(x_1, x_2)$ 的精确解析表达式，证明等时波前 $\{ u(x) = T \}$ 是圆心随水流漂移至 $(-w T, D)$、半径为 $v_0 T$ 的偏心圆族，并验证 $\nabla u$ 与实际航行轨迹向量 $\dot{y}$ 并不正交，而是关于 Randers 度量互为极线对偶。

> **【思路提示】**  
> 第 1 问平移不变知 $\partial_{x_1} u = 0$，方程简化为 $v_0 |\partial_{x_2} u| - 1 = 0$，船头垂直指北即可最快抵岸（顺水漂移不影响渡河时间！）。第 2 问在随波逐流的伽利略参考系 $\tilde{x} = x - \mathbf{W}s$ 中水静止，耗时 $T$ 抵达 $(0, D)$ 等价于 $|(0, D) - (x + \mathbf{W}T)| = v_0 T$，解此二次方程即还原 Randers 范数公式 (15.52)。

---

### 【第二梯度：几何结构与先验估计证明】

**习题 15.4（粘性解对取极小 $\min$ 与取极大 $\max$ 的不对称封闭性定理）**  
设 $\Omega \subset \mathbb{R}^n$ 为开集，哈密顿量 $H : \Omega \times \mathbb{R}^n \to \mathbb{R}$ 连续。设 $u_1, u_2 \in C(\Omega)$ 均为一阶方程 $H(x, \nabla u) = 0$ 在 $\Omega$ 内的粘性解。定义逐点极小与逐点极大包络：
$$u_{\min}(x) := \min\big(u_1(x), u_2(x)\big), \qquad u_{\max}(x) := \max\big(u_1(x), u_2(x)\big).$$
1. 证明：**无需对 $H$ 做任何凸性假设**，$u_{\min}$ 永远是粘性**上解**，$u_{\max}$ 永远是粘性**下解**！
2. 进一步设 $p \mapsto H(x, p)$ 对动量变量**凸**（且 $u_1, u_2 \in C^1(\Omega)$ 光滑）。严格证明：**$u_{\min} = \min(u_1, u_2)$ 必然是 $H(x, \nabla u) = 0$ 的粘性解**！反之，举出一维显式反例说明 $u_{\max} = \max(u_1, u_2)$ 通常**不是**粘性解，并阐述这一不对称性的物理与几何本质。

> **【思路提示】**  
> 第 1 问：若光滑探针 $\varphi$ 从下方触碰 $u_{\min}$ 于 $x_0$（不妨设 $u_{\min}(x_0) = u_1(x_0)$），因 $u_1 \ge u_{\min} \ge \varphi$，$\varphi$ 自动从下方触碰 $u_1$ 于 $x_0$，立得 $H(x_0, \nabla\varphi(x_0)) \ge 0$！第 2 问：考察 $u_{\min}$ 在交界集 $u_1(x_0) = u_2(x_0)$ 处的超微分射流，证明 $D^+ u_{\min}(x_0) = \operatorname{conv}\{\nabla u_1(x_0), \nabla u_2(x_0)\} = \{ (1-\theta)\nabla u_1(x_0) + \theta\nabla u_2(x_0) : \theta \in [0,1] \}$，利用 $H(x_0, \cdot)$ 的凸性立证 $H(x_0, p) \le (1-\theta)0 + \theta 0 = 0$！反例取 $|u'|-1=0$ 的两个光滑解 $u_1(x)=x, u_2(x)=-x$，则 $\min(x,-x) = -|x|$（加 $1$ 即真帐篷！），而 $\max(x,-x) = |x|$ 在原点长出 V 形凹谷，绝非粘性解。物理本质：最优控制取最小代价 $\inf$，两套策略合并只取 $\min$！

**习题 15.5（带提前终止权的最优停止问题与障碍型 HJB 变分不等式）**  
在 `§15.1` 的受控系统 $\dot{y}(s) = f(y(s), \alpha(s))$ 中，允许控制器不仅选择 $\alpha(\cdot)$，还可以自主选择任意**提前停止时刻** $\tau \in [t, T]$ 立即退场并领取即时停止收益/支付停止代价 $\psi(y(\tau))$（$\psi \in BUC(\mathbb{R}^n)$，且终端满足 $g(x) = \psi(x)$）：
$$u(x, t) := \inf_{\alpha(\cdot) \in \mathcal{A}_{t,T}} \inf_{\tau \in [t, T]} \left\{ \int_t^\tau L\big(y(s), \alpha(s)\big)\,ds + \psi\big(y(\tau)\big) \right\}.$$
1. 建立该问题的动态规划不等式，证明值函数恒满足上限约束 $u(x, t) \le \psi(x)$，并形式导出**障碍型 HJB 变分不等式（Obstacle HJB Variational Inequality）**：
   $$\max\Big\{ -\partial_t u + H(x, \nabla u),\ u - \psi(x) \Big\} = 0 \quad \text{in } \mathbb{R}^n \times (0, T), \qquad u(x, T) = \psi(x).$$
   （注：小心体会符号！因 $u \le \psi \iff u - \psi \le 0$，且继续运行时 $-\partial_t u + H \le 0$，二者至少有一个取等号恰好写成 $\max\{ -\partial_t u + H,\ u - \psi \} = 0$！若改为极大化收益的美式看跌期权，则变号为 $\min\{-\partial_t V - \mathcal{L}V,\ V - \psi\} = 0$，详见第 21 章 §21.1。）
2. 给出上述 $\max$ 型方程粘性解的准确探针定义，并用双倍变量法证明其比较原理。

> **【思路提示】**  
> 在 $t$ 时刻面临二选一：要么立刻停止（$\tau = t$，得代价 $\psi(x)$，故 $u \le \psi$）；要么至少坚持到 $t + \Delta t$。在严格非接触开集 $\{ u(x,t) < \psi(x) \}$ 内，最优停止必发生在未来 $\tau > t$，标准 HJB 等式成立；在接触集 $\{ u(x,t) = \psi(x) \}$ 内，仅保持粘性下解不等式 $-\partial_t\varphi + H \le 0$，而上解测试中因 $u(x_0, t_0) - \psi(x_0) = 0 \ge 0$ 已自动满足 $\max\{\dots, 0\} \ge 0$！双倍变量证明中，在 $(x_\varepsilon, t_\varepsilon, y_\varepsilon, s_\varepsilon)$ 处由上解条件知要么 $v(y_\varepsilon, s_\varepsilon) \ge \psi(y_\varepsilon)$（再结合 $u(x_\varepsilon, t_\varepsilon) \le \psi(x_\varepsilon)$ 直接导出 $u - v \le \psi(x_\varepsilon) - \psi(y_\varepsilon) \to 0$！），要么 $-\partial_s\varphi_2 + H \ge 0$ 与下解相减矛盾！

**习题 15.6（欧氏边界距离函数的程函粘性解、内切球判据与半凹性）**  
设 $\Omega \subset \mathbb{R}^n$ 为非空有界开集（边界 $\partial\Omega$ 无需光滑，甚至允许为分形或带尖角多边形！），定义到边界的欧氏距离函数 $d(x) := \min_{y \in \partial\Omega} |x - y|$（$x \in \bar{\Omega}$）。
1. 不用动态规划，直接从几何切触探针定义证明：$d \in \operatorname{Lip}(\bar{\Omega})$ 是 $|\nabla u| - 1 = 0$ 在 $\Omega$ 内满足 $u|_{\partial\Omega} = 0$ 的唯一粘性解。
2. 证明点 $x_0 \in \Omega$ 处的次微分集 $D^- d(x_0)$ 非空，**当且仅当**实现最短距离的边界最近投影点 $y_0 \in \partial\Omega$（满足 $|x_0 - y_0| = d(x_0)$）**唯一**！由此推论：$d$ 在 $x_0 \in \Omega$ 处可微当且仅当边界最近点唯一，且此时 $\nabla d(x_0) = \frac{x_0 - y_0}{|x_0 - y_0|}$。

> **【思路提示】**  
> 任取实现最小距离的边界最近点 $y_0 \in \partial\Omega$，令单位向量 $\mathbf{e}_0 = \frac{x_0 - y_0}{|x_0 - y_0|}$。对任意光滑上探针 $\varphi \ge d$（$\varphi(x_0)=d(x_0)$），由三角不等式 $|d(x) - d(x_0)| \le |x - x_0|$ 沿任意方向取极限立得 $|\nabla\varphi(x_0)| \le 1$（粘性下解得证）。对任意光滑下探针 $\varphi \le d$（$\varphi(x_0)=d(x_0)$），沿朝向 $y_0$ 的内切球半径线段 $x(s) = x_0 - s\mathbf{e}_0$（$s > 0$ 小）精确成立 $d(x_0 - s\mathbf{e}_0) = d(x_0) - s$，故 $\varphi(x_0) - \varphi(x_0 - s\mathbf{e}_0) \ge s \implies \mathbf{e}_0 \cdot \nabla\varphi(x_0) \ge 1 \implies |\nabla\varphi(x_0)| \ge 1$（粘性上解得证）！在第 2 问中，若存在两个不同最近点 $y_1 \neq y_2$（对应不同单位向量 $\mathbf{e}_1 \neq \mathbf{e}_2$），且反设存在 $q \in D^- d(x_0)$，则对**任意**方向向量 $\mathbf{v} \in \mathbb{R}^n$，利用上界 $d(x_0 + s\mathbf{v}) \le |x_0 + s\mathbf{v} - y_1| = d(x_0) + s\mathbf{e}_1\cdot\mathbf{v} + o(s)$（$s \to 0^+$）与下探针差商不等式联立，得 $\mathbf{v}\cdot q \le \liminf_{s\to 0^+} \frac{d(x_0+s\mathbf{v})-d(x_0)}{s} \le \mathbf{e}_1\cdot\mathbf{v}$；将 $\mathbf{v}$ 换为 $-\mathbf{v}$ 知 $\mathbf{v}\cdot(q - \mathbf{e}_1) = 0$ 对一切 $\mathbf{v}$ 成立，立即强迫 $q = \mathbf{e}_1$！同理又必有 $q = \mathbf{e}_2$，与 $\mathbf{e}_1 \neq \mathbf{e}_2$ 矛盾！

---

### 【第三梯度：数值算法思想与计算探索】

**习题 15.7（Lax–Friedrichs 人工粘性格式与 Godunov 迎风格式的 Barles–Souganidis 单调性剖析）**  
考察一维演化型 Hamilton–Jacobi 方程 $\partial_t u + H(\partial_x u) = 0$ 在空间步长 $\Delta x$、时间步长 $\Delta t$ 均匀网格上的显式时间步进格式 $U_j^{n+1} = U_j^n - \Delta t\,\widehat{H}\!\left(\frac{U_j^n - U_{j-1}^n}{\Delta x},\ \frac{U_{j+1}^n - U_j^n}{\Delta x}\right)$。
1. **朴素中心格式崩溃**：取 $\widehat{H}_{\text{central}}(p^-, p^+) := H\!\left(\frac{p^- + p^+}{2}\right)$。令 $H(p) = \frac{1}{2}p^2$，计算映射 $(U_{j-1}^n, U_j^n, U_{j+1}^n) \mapsto U_j^{n+1}$ 关于 $U_{j\pm 1}^n$ 的偏导数，证明无论 $\Delta t / \Delta x$ 取多小，只要解出现变号斜率，该格式**永远违反单调性条件**（偏导数可负）！
2. **Lax–Friedrichs 单调修正**：引入数值耗散系数 $\alpha_{\text{LF}} > 0$，定义
   $$\widehat{H}_{\text{LF}}(p^-, p^+) := H\!\left(\frac{p^- + p^+}{2}\right) - \frac{\alpha_{\text{LF}}}{2}(p^+ - p^-).$$
   证明：若在斜率有界域 $|p| \le M$ 上选取人工粘性系数满足 $\alpha_{\text{LF}} \ge \max_{|p|\le M} |H'(p)|$，且时间步长满足 **CFL 条件** $\frac{\Delta t}{\Delta x} \alpha_{\text{LF}} \le \frac{1}{2}$，则更新算子关于三个输入 $(U_{j-1}^n, U_j^n, U_{j+1}^n)$ **处处偏导数非负（严格保单调！）**，并将人工耗散项改写为中心二阶差分识别其等效数值粘性系数 $\varepsilon_{\text{num}}$。

> **【思路提示】**  
> 将 $G(U_{j-1}, U_j, U_{j+1}) = U_j - \Delta t \widehat{H}_{\text{LF}}\left(\frac{U_j - U_{j-1}}{\Delta x}, \frac{U_{j+1} - U_j}{\Delta x}\right)$ 对三个自变量分别求导：$\frac{\partial G}{\partial U_{j-1}} = \frac{\Delta t}{2\Delta x}(\alpha_{\text{LF}} + H'(\bar{p})) \ge 0$，$\frac{\partial G}{\partial U_{j+1}} = \frac{\Delta t}{2\Delta x}(\alpha_{\text{LF}} - H'(\bar{p})) \ge 0$，$\frac{\partial G}{\partial U_j} = 1 - \frac{\Delta t}{\Delta x}\alpha_{\text{LF}} \ge 1 - \frac{1}{2} > 0$！注意 $-\frac{\alpha_{\text{LF}}}{2}(p^+ - p^-) = -\frac{\alpha_{\text{LF}} \Delta x}{2} \frac{U_{j+1} - 2U_j + U_{j-1}}{\Delta x^2}$，等效于显式添加了一阶网格尺度人工粘性 $-\varepsilon_{\text{num}} \partial_x^2 u$（$\varepsilon_{\text{num}} = \frac{1}{2}\alpha_{\text{LF}}\Delta x \to 0$），在离散层面完美重现了 `§15.2.2` 的消失粘性极限！

**习题 15.8（计算探索：复杂双涡旋风场快速扫描导航与超音速不可控视界相变）**  
基于 `§15.4.4` 给出的 `zermelo_fast_sweeping_2d` 代码框架，在正方形海域 $\Omega = [0, 1]^2$（网格 $200 \times 200$）上设计数值实验：设置终点港口 $\mathcal{K} = B_{0.03}(0.15, 0.5)$，放置两座非凸 L 形或星形岛屿障碍，并施加无散双涡旋流场 $\mathbf{W}(x, y) = \omega_0 \big(-\sin(\pi x)\cos(\pi y),\ \cos(\pi x)\sin(\pi y)\big)$，航行器自推进速率 $v_0 \equiv 1.0$。
1. 当最大风速 $\omega_0 = 0.6 < v_0$ 时，运行快速扫描求解最短时间场 $u(x,y)$，计算每轮四向扫描后的最大残差 $\|u^{(k)} - u^{(k-1)}\|_{L^\infty}$，绘制等时波前轮廓、半凹跳跃割迹检测图 $\mathcal{J}_{i,j}$，并从岛屿东侧割迹分界点附近微扰发射一对粒子验证双路径等时分岔。
2. **探索不可控视界（Acoustic / Control Horizon）**：如果局域风速增大至 $\omega_0 = 1.2 > v_0$（部分涡核区风速超过无人机最大空速，条件 $|\mathbf{W}| < v_0$ 局部失效！），修改局部更新函数（仅保留判别式与因果时间严格正的分支），观察数值解中出现的无穷大不可达禁区或单向通行“黑洞视界边界”，并结合特征锥几何解释其物理机制。

> **【思路提示】**  
> 在第 1 问中，对回溯 ODE $\dot{y} = \mathbf{W}(y) - v_0 \frac{\nabla u(y)}{|\nabla u(y)|}$ 使用双线性插值梯度与二阶 Runge–Kutta 步进即可获得平滑航迹；在割迹点 $(x_c, y_c)$ 处上下偏移 $(0, \pm 2h)$ 出发，两条轨迹将一南一北绕过岛屿并在完全相同的积分时间步数内汇入港口 $\mathcal{K}$。在第 2 问中，当 $|\mathbf{W}(x)| > v_0$ 时，速度圆 $\{ \mathbf{W}(x) + v_0\alpha : |\alpha| \le 1 \}$ 不再包含原点 $\mathbf{0}$，受控速度被强行吹向顺风窄锥内（如同超音速流体或黑洞视界内光锥倾倒！），顺风下游一旦越过驻点分界线便再也无法逆流返回上游港口，导致 $u(x)$ 在可达集边界处发生对数发散爆破！
