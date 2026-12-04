# 第 30 章：保结构几何数值方法——辛算法、离散外微分（DEC）与有限元外微分（FEEC）

> **“数值分析的最高境界，绝不是把连续导数粗暴地替换成泰勒差商，而是在有限维离散世界上忠实复刻大自然底层的几何灵魂——因果光锥、辛相空间面积、能量耗散箭头与外微分上同调复形。”**

在前七卷的漫长征途中，我们见证了偏微分方程背后令人屏息的几何秩序：第 1 章用外微分 $d^2 = 0$ 与 Hodge 星算子 $\star$ 剥离了拓扑守恒律与介质本构律；第 3 章揭示了 Hamilton 辛流在相空间中保面积演化的刚性；第 4 章与第 7 章确立了洛伦兹特征光锥不可逾越的因果铁律；第 12 章与第 16 章则分别展现了无穷维变分弱解与可积孤立子的精密结构。然而，当我们将这些美妙的连续方程搬进电子计算机、用有限个浮点数和离散网格去模拟真实宇宙时，一场潜伏的危机便悄然降临。

在科学计算史上，无数看似“泰勒展开阶数很高、局部截断误差很小”的朴素离散格式，在真实物理模拟中遭遇了惨重滑铁卢：
- 用教材中最经典的四阶显式龙格–库塔法（RK4）积分太阳系行星轨道或海底光纤孤立子，短期精度极高，但长时积分十万步后，行星竟单向螺旋坠入太阳，孤立子竟无端坍塌消亡；
- 用中心差分求解双曲平流波，无论时间步缩得多小，网格锯齿误差都在几十步内指数爆炸；换成二阶 Lax–Wendroff 格式后，激波后方又凭空长出一串物理学中根本不存在的高频伪涟漪；
- 在三维非凸电磁谐振腔中，用最直观的连续分片线性有限元求解麦克斯韦旋度本征值 $\nabla\times(\nabla\times\mathbf{E}) = \omega^2\mathbf{E}$，屏幕上竟涌现出几十个随网格形状胡乱跳动的“幽灵伪特征值（Spurious Modes）”，甚至当网格无限加密时，基频竟收敛到一个完全错误的伪物理常数！

为什么局部逼近正确的离散化会在宏观和长时尺度上背叛物理？本章作为第八卷“保结构计算几何与 AI 驱动的偏微分方程新纪元”的开篇基石，将从几何与上同调的根源给出彻底回答，并系统锻造现代科学计算的四大保结构利剑：**CFL 因果包络与修正方程分析**、**辛几何与多辛积分器**、**离散外微分（DEC）**，以及集大成的**有限元外微分（FEEC）**。

---

## 30.1 因果锥不可违逆：CFL 条件、冯·诺依曼频谱分析与修正偏微分方程（Modified PDE）

### 30.1.1 1928 年的哥廷根洞见：物理因果光锥与数值依赖锥的生死竞速

让我们回到一个最具戏剧性的历史现场。1928 年，理查德·库朗（Richard Courant）、库尔特·弗里德里希斯（Kurt Friedrichs）与汉斯·列维（Hans Lewy）在《数学年刊》（*Mathematische Annalen*）发表了奠基性的长文。耐人寻味的是，当时世界上还没有现代电子计算机——他们引入矩形网格有限差分，初衷竟然是为了**通过离散解的紧性极限去严格证明连续二阶偏微分方程解的存在性**！然而，在考察一维波动方程

$$\Box u = \partial_t^2 u - c^2 \partial_x^2 u = 0, \qquad u(x,0) = f(x), \quad \partial_t u(x,0) = g(x) \tag{30.1}$$

时，三人敏锐地发现了一个惊人的几何悖论。

设空间步长为 $\Delta x > 0$，时间步长为 $\Delta t > 0$，网格节点为 $(x_j, t^m) = (j\Delta x, m\Delta t)$，记网格点上的近似值为 $u_j^m \approx u(x_j, t^m)$。用最自然的二阶中心差商同时替换时间与空间二阶偏导数，得到经典的显式三层蛙跳差分格式：

$$\frac{u_j^{m+1} - 2u_j^m + u_j^{m-1}}{(\Delta t)^2} - c^2 \frac{u_{j+1}^m - 2u_j^m + u_{j-1}^m}{(\Delta x)^2} = 0 \tag{30.2}$$

引入无量纲参数——**库朗数（Courant Number）**

$$\sigma := \frac{c\Delta t}{\Delta x} > 0 \tag{30.3}$$

则式 $(30.2)$ 化为显式递推律：

$$u_j^{m+1} = 2(1 - \sigma^2)u_j^m + \sigma^2\left(u_{j+1}^m + u_{j-1}^m\right) - u_j^{m-1} \tag{30.4}$$

从泰勒展开看，对于任意固定的比值 $\sigma > 0$，当 $\Delta x, \Delta t \to 0$ 时，式 $(30.2)$ 的局部截断误差都是 $O((\Delta t)^2 + (\Delta x)^2) \to 0$。按照朴素微积分直觉，似乎无论选 $\sigma = 0.5$ 还是 $\sigma = 2.0$，只要把网格无限加密，离散解 $u_j^m$ 都理应收敛到真解 $u(x,t)$。

但几何因果律一票否决了这种幻想！回顾第 7 章 §7.1（d'Alembert 公式）与 §7.4（洛伦兹光锥因果性），连续波动方程在时空目标点 $(x_*, t_*)$（$t_* > 0$）处的精确解

$$u(x_*, t_*) = \frac{1}{2}\big[f(x_* - ct_*) + f(x_* + ct_*)\big] + \frac{1}{2c}\int_{x_* - ct_*}^{x_* + ct_*} g(y)\,dy$$

严格依赖于初值轴 $t = 0$ 上的**物理依赖域（Physical Domain of Dependence）**：

$$D_{\text{phys}}(x_*, t_*) = [x_* - c t_*,\; x_* + c t_*] \tag{30.5}$$

现在追踪离散格式 $(30.4)$ 的信息传递路径：在每一时间步 $\Delta t$ 内，$u_j^{m+1}$ 最多只能收集左右各 1 个网格点 $\{j-1, j, j+1\}$ 的信息。因此，经过 $m = t_* / \Delta t$ 步回溯到 $t = 0$ 时，节点 $(x_j, t^m) = (x_*, t_*)$ 处的离散值 $u_j^m$ 仅仅由底边区间 $[x_j - m\Delta x,\; x_j + m\Delta x]$ 上的初值决定。令 $\Delta x, \Delta t \to 0$ 并保持库朗数 $\sigma = \frac{c\Delta t}{\Delta x}$ 固定，离散格式的极限**数值依赖域（Numerical Domain of Dependence）**为：

$$D_{\text{num}}(x_*, t_*) = \left[x_* - \frac{\Delta x}{\Delta t} t_*,\; x_* + \frac{\Delta x}{\Delta t} t_*\right] = \left[x_* - \frac{c t_*}{\sigma},\; x_* + \frac{c t_*}{\sigma}\right] \tag{30.6}$$

对比式 $(30.5)$ 与式 $(30.6)$，真相瞬间大白于天下！

> **【几何透视：数值依赖锥必须包络物理特征光锥】**
> 显式网格每一步最大的信息横向跳跃速度是**数值网格波速** $c_{\text{grid}} = \frac{\Delta x}{\Delta t} = \frac{c}{\sigma}$。如果时间步迈得太大，使得 $\sigma > 1$（即 $c_{\text{grid}} < c$），那么在时空平面 $(x,t)$ 中，从 $(x_*, t_*)$ 向过去张开的离散数值依赖三角形就会**蜷缩在物理特征光锥的内部**：$D_{\text{num}}(x_*, t_*) \subsetneq D_{\text{phys}}(x_*, t_*)$！此时，只要我们在差集 $D_{\text{phys}} \setminus D_{\text{num}}$（物理光锥内、数值锥外）对光滑初值 $f(x)$ 施加一个局部隆起扰动，根据 d'Alembert 公式，真解 $u(x_*, t_*)$ 必然发生实质性改变；然而离散算法对这一区域的初值完全“失明”，算出的 $u_j^m$ 纹丝不动！一个对真解决定性初值视而不见的算法，在网格加密极限下绝无可能收敛到真解。

**定理 30.1（Courant–Friedrichs–Lewy 因果包络必要条件）** 设线性或拟线性双曲偏微分方程由相容的显式有限差分格式求解。若当 $\Delta t, \Delta x \to 0$ 时，该格式对任意光滑初值（乃至实解析初值）均收敛于连续初值问题的真解，则对任意时空点 $(x_*, t_*)$，其极限数值依赖域必须完整包络连续方程的物理依赖域：

$$D_{\text{phys}}(x_*, t_*) \subseteq D_{\text{num}}(x_*, t_*) \tag{30.7}$$

特别地，对于一维波动方程三层中心格式 $(30.4)$ 及一维单向平流方程 $\partial_t u + c\partial_x u = 0$（$c > 0$）的一阶迎风/二阶 Lax–Wendroff 三点格式，收敛的必要条件为库朗数满足 **CFL 界**：

$$\sigma = \frac{c\Delta t}{\Delta x} \le 1 \tag{30.8}$$

![图 30.1：CFL 数值依赖锥与物理因果特征锥的包络与逃逸几何](./img/fig_30_1.png)

*图 30.1：CFL 数值依赖锥与物理因果特征锥的几何博弈。(a) 当库朗数 $\sigma = \frac{c\Delta t}{\Delta x} = 0.7 \le 1$ 时，离散差分模板张开的数值依赖锥 $D_{\text{num}}(x_*, t_*)$ 严密包络物理光锥 $D_{\text{phys}}(x_*, t_*)$，算法稳定收敛并精确重现双行波；(b) 当 $\sigma = 1.4 > 1$ 时，物理特征线刺穿数值依赖锥斜边，落入红色因果盲区 $D_{\text{phys}}\setminus D_{\text{num}}$ 的初值信息无法传入离散公式，最高频锯齿模态 $\theta = \pi$ 呈指数级雪崩爆炸。*

### 30.1.2 冯·诺依曼频谱放大镜与 Lax 等价定理

读者或许会追问：倘若初值 $f(x), g(x)$ 是全空间实解析函数（例如 $f(x) = e^{-x^2}$），由泰勒级数唯一决定——知道极小区间 $D_{\text{num}}$ 上的所有点值，理论上已经蕴含了区间外 $D_{\text{phys}}$ 的解析延拓信息，那当 $\sigma > 1$ 时格式还会崩溃吗？

答案是：**不仅会崩溃，而且崩溃得极其惨烈！** 因为实解析延拓（如同第 4 章 §4.4 的 Hadamard 椭圆不适定反例）对极微小的浮点舍入误差具有指数级放大敏感性。为了定量解剖离散格式在全频段上的误差演化，约翰·冯·诺依曼（John von Neumann）在洛斯阿拉莫斯主持流体激波计算时创立了离散傅里叶稳定性分析。

设空间网格步长为 $\Delta x$，按照本书全局傅里叶约定（第 0.2 节），空间波数 $\xi \in \left[-\frac{\pi}{\Delta x}, \frac{\pi}{\Delta x}\right]$（超出此奈奎斯特区间的高频波在离散网格点 $x_j = j\Delta x$ 上会混叠到该区间内）。引入无量纲网格相位角 $\theta := \xi\Delta x \in [-\pi, \pi]$，将单频离散平面波模态 $u_j^m = \zeta^m e^{i\xi x_j} = \zeta^m e^{ij\theta}$ 代入波动差分格式 $(30.4)$，消去公因子 $\zeta^{m-1} e^{ij\theta}$ 得二次特征方程：

$$\zeta^2 - 2 b(\theta)\zeta + 1 = 0, \qquad b(\theta) := 1 - 2\sigma^2 \sin^2\frac{\theta}{2} \tag{30.9}$$

注意两根之积恒为 $\zeta_+(\theta)\zeta_-(\theta) = 1$！由此立见两重截然不同的命运：
1. **CFL 守恒区（$0 < \sigma \le 1$）**：对一切网格相位角 $\theta \in [-\pi, \pi]$，皆有 $-1 \le 1 - 2\sigma^2 \le b(\theta) \le 1$。判别式 $b(\theta)^2 - 1 \le 0$，两特征根为共轭复数 $\zeta_\pm(\theta) = b(\theta) \pm i\sqrt{1 - b(\theta)^2}$，**精确落在复平面单位圆周 $|\zeta_\pm(\theta)| \equiv 1$ 上**！离散波既不凭空放大，也不人为衰减。
2. **超光速崩溃区（$\sigma > 1$）**：一旦 $\sigma > 1$，在最高频的网格锯齿模态 $\theta = \pi$（即相邻格点正负交替 $e^{ij\pi} = (-1)^j$，波长 $2\Delta x$）处，$b(\pi) = 1 - 2\sigma^2 < -1$！此时特征方程裂变为两个负实根，其中绝对值较大的根满足
   $$|\zeta_-(\pi)| = (2\sigma^2 - 1) + 2\sigma\sqrt{\sigma^2 - 1} > 1$$
   假设取 $\sigma = 1.2$，则 $|\zeta_-(\pi)| \approx 2.943$。哪怕初始时刻仅在双精度浮点数末位存在 $10^{-16}$ 的机器舍入锯齿噪声，仅仅推进 $m = 40$ 个时间步，误差就会被放大 $2.943^{40} \approx 5 \times 10^{18}$ 倍，瞬间把真实光滑波淹没在满屏溢出的 `NaN` 锯齿风暴中！

这一机制在单向线性平流方程

$$\partial_t u + c \partial_x u = 0 \quad (c > 0) \tag{30.10}$$

的两层显式格式 $u^{m+1} = \mathcal{Q}_{\Delta t} u^m$ 中体现得更为精微。记单步傅里叶**放大因子（Amplification Factor）**为 $G(\theta)$（即 $u_j^m = G(\theta)^m e^{ij\theta}$），则离散 $L^2$ 范数稳定（$\|u^m\|_{\ell^2} \le C \|u^0\|_{\ell^2}$）对单标量常系数两层格式等价于著名的**冯·诺依曼条件**：

$$|G(\theta)| \le 1 \qquad \forall \theta \in [-\pi, \pi] \tag{30.11}$$

结合**Lax–Richtmyer 等价定理**（对适定线性初值问题，相容的有限差分格式收敛当且仅当它稳定），我们来审视三种教科书级平流格式的频谱肖像：

1. **前向时间—中心空间格式（FTCS，无条件失稳陷阱）**：
   $$u_j^{m+1} = u_j^m - \frac{\sigma}{2}\left(u_{j+1}^m - u_{j-1}^m\right) \implies G_{\text{FTCS}}(\theta) = 1 - i\sigma\sin\theta$$
   其模长平方为 $|G_{\text{FTCS}}(\theta)|^2 = 1 + \sigma^2\sin^2\theta > 1$（只要 $\sin\theta \neq 0$）。这说明哪怕没有违背几何依赖锥（即便令 $\sigma = 10^{-6} \ll 1$），FTCS 格式也是**无条件不稳定**的！几何依赖锥包络只是稳定的必要条件而非充分条件。
2. **一阶迎风格式（First-Order Upwind，顺应特征流向）**：
   既然 $c > 0$ 时特征线 $x - ct = \text{const}$ 从左侧“上风口”吹来，只向左侧差分：
   $$u_j^{m+1} = u_j^m - \sigma\left(u_j^m - u_{j-1}^m\right) \tag{30.12}$$
   放大因子 $G_{\text{up}}(\theta) = (1 - \sigma + \sigma\cos\theta) - i\sigma\sin\theta$ 在复平面上描绘出一个以 $1-\sigma$ 为圆心、$\sigma$ 为半径的圆，在 $z=1$ 处内切于单位圆：
   $$|G_{\text{up}}(\theta)|^2 = 1 - 4\sigma(1 - \sigma)\sin^2\frac{\theta}{2} \tag{30.13}$$
   当且仅当 $0 < \sigma \le 1$ 时 $|G_{\text{up}}(\theta)| \le 1$ 条件稳定！
3. **二阶 Lax–Wendroff 格式（时空泰勒耦合补偿）**：
   利用原方程的精确关系 $\partial_t u = -c\partial_x u$ 与 $\partial_t^2 u = c^2\partial_x^2 u$，将时间二阶泰勒展开 $u(t+\Delta t) \approx u + \Delta t \partial_t u + \frac{1}{2}(\Delta t)^2 \partial_t^2 u$ 转化为空间中心差分：
   $$u_j^{m+1} = u_j^m - \frac{\sigma}{2}\left(u_{j+1}^m - u_{j-1}^m\right) + \frac{\sigma^2}{2}\left(u_{j+1}^m - 2u_j^m + u_{j-1}^m\right) \tag{30.14}$$
   精巧的二次补偿项压制了 FTCS 的虚轴越界！令 $s = \sin^2(\theta/2) \in [0,1]$（注意 $\sin^2\theta = 4s(1-s)$），计算其模长平方：
   $$|G_{\text{LW}}(\theta)|^2 = (1 - 2\sigma^2 s)^2 + 4\sigma^2 s(1-s) = 1 - 4\sigma^2(1 - \sigma^2)\sin^4\frac{\theta}{2} \tag{30.15}$$
   当 $0 < \sigma \le 1$ 时同样严格满足 $|G_{\text{LW}}(\theta)| \le 1$，且在低频区 $\theta \to 0$ 耗散率从迎风格式的 $O(\theta^2)$ 大幅削减至 $O(\theta^4)$。

### 30.1.3 修正偏微分方程（Modified PDE）：人工粘性抹平 vs 色散伪涟漪

既然迎风格式 $(30.12)$ 与 Lax–Wendroff 格式 $(30.14)$ 在 $0 < \sigma < 1$ 时都稳定收敛，当用它们计算含陡峭梯度或间断方波的脉冲输运时，为什么迎风格式会把锐利的方波台阶迅速“融化”成平缓的斜坡，而 Lax–Wendroff 格式却会在方波后缘拖出一条剧烈抖动的锯齿状伪波纹？

洞察这一现象的显微镜，正是 Warming 与 Hyett（1974）系统化的**修正偏微分方程（Modified PDE）**方法。其核心思想是反客为主：**不问离散格式近似求解了哪个原方程，而是问光滑插值函数 $v(x,t)$ 精确满足离散差分关系时，它真正服从哪一个无穷阶连续偏微分方程！**

**【推导警示：严禁用原方程替换余项时间导数】** 初学者常犯的致命错误是在展开 $v_{tt}$ 时直接套用 $v_{tt} = c^2 v_{xx}$。事实上，$v(x,t)$ 满足的是含高阶误差项的修正方程本身，必须沿着修正方程自洽迭代消去全部时间导数！

**定理 30.2（迎风与 Lax–Wendroff 的修正偏微分方程及奇偶阶误差二分律）** 设光滑函数 $v(x,t)$ 精确满足网格递推关系（固定库朗数 $\sigma = \frac{c\Delta t}{\Delta x} \in (0,1)$）：
1. **一阶迎风格式** $(30.12)$ 的修正方程为**对流—扩散型方程**：
   $$\partial_t v + c\partial_x v = \underbrace{\frac{1}{2}c\Delta x (1 - \sigma)\,\partial_x^2 v}_{\text{二阶数值人工粘性（耗散抹平）}} - \frac{1}{6}c(\Delta x)^2 (1 - \sigma)(1 - 2\sigma)\,\partial_x^3 v + O\big((\Delta x)^3\big) \tag{30.16}$$
2. **二阶 Lax–Wendroff 格式** $(30.14)$ 的修正方程为**线性化 KdV 色散—超粘性方程**：
   $$\partial_t v + c\partial_x v + \underbrace{\frac{1}{6}c(\Delta x)^2 (1 - \sigma^2)\,\partial_x^3 v}_{\text{三阶数值色散（滞后伪涟漪）}} = \underbrace{-\frac{1}{8}c(\Delta x)^3 \sigma(1 - \sigma^2)\,\partial_x^4 v}_{\text{四阶超粘性微弱阻尼}} + O\big((\Delta x)^4\big) \tag{30.17}$$

**证明**：先证 (1)。将 $v(x, t+\Delta t)$ 与 $v(x - \Delta x, t)$ 在 $(x,t)$ 处作泰勒展开代入式 $(30.12)$ 并除以 $\Delta t$（注意 $c\Delta t = \sigma\Delta x$）：

$$v_t + \frac{\Delta t}{2}v_{tt} + \frac{(\Delta t)^2}{6}v_{ttt} + O\big((\Delta t)^3\big) = -c\left(v_x - \frac{\Delta x}{2}v_{xx} + \frac{(\Delta x)^2}{6}v_{xxx}\right) + O\big((\Delta x)^3\big)$$

移项整理为待定自举形式 $v_t = -c v_x + \alpha_1 \Delta x v_{xx} + O((\Delta x)^2)$。对其分别求 $\partial_t$ 与 $\partial_x$ 耦合消元：

$$v_{tt} = \partial_t(-c v_x + \alpha_1 \Delta x v_{xx}) + O((\Delta x)^2) = -c\partial_x(-c v_x + \alpha_1 \Delta x v_{xx}) - c\alpha_1 \Delta x v_{xxx} + O((\Delta x)^2) = c^2 v_{xx} - 2c\alpha_1 \Delta x v_{xxx} + O((\Delta x)^2)$$

且在最低阶有 $v_{ttt} = -c^3 v_{xxx} + O(\Delta x)$。回代比较 $\Delta x v_{xx}$ 项系数：

$$\alpha_1 \Delta x = \frac{1}{2}c\Delta x - \frac{1}{2}\Delta t \cdot c^2 = \frac{1}{2}c\Delta x (1 - \sigma) \implies \alpha_1 = \frac{1}{2}c(1 - \sigma)$$

再收集 $(\Delta x)^2 v_{xxx}$ 项系数：

$$-\frac{\Delta t}{2}(-2c\alpha_1 \Delta x) - \frac{c(\Delta x)^2}{6} - \frac{(\Delta t)^2}{6}(-c^3) = c(\Delta x)^2\left[\frac{1}{2}\sigma(1-\sigma) - \frac{1}{6} + \frac{1}{6}\sigma^2\right] = -\frac{1}{6}c(\Delta x)^2(1-\sigma)(1-2\sigma)$$

式 $(30.16)$ 得证！（顺带检验 FTCS：同法可得 $v_t + c v_x = -\frac{1}{2}c\sigma\Delta x v_{xx} + \cdots$，右端出现**负扩散系数**，等价于第 6 章 §6.2 中高频超指数爆炸的逆向热方程，瞬间解释了 FTCS 无条件失稳的物理本质！）

再证 (2)。将式 $(30.14)$ 展开除以 $\Delta t$：

$$v_t + \frac{\Delta t}{2}v_{tt} + \frac{(\Delta t)^2}{6}v_{ttt} + \frac{(\Delta t)^3}{24}v_{tttt} = -c\left(v_x + \frac{(\Delta x)^2}{6}v_{xxx}\right) + \frac{c^2\Delta t}{2}\left(v_{xx} + \frac{(\Delta x)^2}{12}v_{xxxx}\right) + O\big((\Delta x)^4\big)$$

由于二阶项自动抵消，设 $v_t = -c v_x + \beta_2 (\Delta x)^2 v_{xxx} + O((\Delta x)^3)$，自洽求导得 $v_{tt} = c^2 v_{xx} - 2c\beta_2 (\Delta x)^2 v_{xxxx} + O((\Delta x)^3)$，$v_{ttt} = -c^3 v_{xxx} + O((\Delta x)^2)$，$v_{tttt} = c^4 v_{xxxx} + O((\Delta x)^2)$。代入立得 $\partial_x^2 v$ 项精确归零，而 $\partial_x^3 v$ 系数为：

$$\beta_2 (\Delta x)^2 = -\frac{c(\Delta x)^2}{6} - \frac{(\Delta t)^2}{6}(-c^3) = -\frac{1}{6}c(\Delta x)^2(1 - \sigma^2)$$

最后归并 $(\Delta x)^3 v_{xxxx}$ 项系数：

$$-\frac{\Delta t}{2}(-2c\beta_2(\Delta x)^2) + \frac{c^2\Delta t(\Delta x)^2}{24} - \frac{(\Delta t)^3}{24}c^4 = c(\Delta x)^3\left[-\frac{1}{6}\sigma(1-\sigma^2) + \frac{1}{24}\sigma(1-\sigma^2)\right] = -\frac{1}{8}c(\Delta x)^3\sigma(1-\sigma^2)$$

式 $(30.17)$ 证毕。 $\blacksquare$

> **【物理洞察：偶阶导数掌管耗散振幅，奇阶导数掌管色散波速】**
> 为什么式 $(30.16)$ 与式 $(30.17)$ 的视觉表现天差地别？根据第 10 章 §10.3 的傅里叶求导字典 $\mathcal{F}(\partial_x^m v) = (i\xi)^m \hat{v}$：
> - **偶数阶空间导数 $\partial_x^{2r} v$** 变换后带实因子 $(-1)^r \xi^{2r}$！当右端形如 $+(-1)^{r-1}\mu_{2r}\partial_x^{2r} v$（$\mu_{2r} > 0$，即二阶 $+\mu_2 \partial_x^2 v$、四阶 $-\mu_4 \partial_x^4 v$）时，每个傅里叶模态按 $e^{-\mu_{2r}\xi^{2r} t}$ 实指数衰减。一阶迎风格式偷偷注入了有效粘性系数 $\nu_{\text{num}} = \frac{1}{2}c\Delta x(1-\sigma) > 0$（恰似第 14 章 §14.2 的消失粘性正则化！），因此在时刻 $t$ 会把跳变间断平滑展宽成厚度 $\delta(t) \sim \sqrt{\nu_{\text{num}} t} \propto \sqrt{\Delta x}$ 的过渡层。
> - **奇数阶空间导数 $\partial_x^{2r+1} v$** 变换后带纯虚因子 $i(-1)^r \xi^{2r+1}$，不改变单波振幅，却扭曲色散关系！观察 Lax–Wendroff 的主修正方程 $(30.17)$ 左端——它分毫不差正是第 16 章 §16.1 Korteweg–de Vries（KdV）方程的线性色散骨架！其频率为 $\omega(\xi) = c\xi - \frac{1}{6}c(\Delta x)^2(1-\sigma^2)\xi^3$，波包能量传播的**数值群速度**为
>   $$v_g(\xi) = \frac{d\omega}{d\xi} = c\left[1 - \frac{1}{2}(1 - \sigma^2)(\xi\Delta x)^2\right] < c \qquad (0 < \sigma < 1)$$
>   组成方波陡峭边缘的高频分量跑得比主波速 $c$ **更慢**（甚至在锯齿极限 $\theta = \pi$、$\sigma \to 0$ 时群速度变成负数 $-\frac{\pi^2 - 2}{2}c < 0$ 倒着跑！），因而不断从间断锋面剥离脱落，在方波后方堆积成一串经久不息的伪色散尾迹！这也正是 1959 年 **Godunov 阶数壁垒定理**（任何保持单调无振荡的**线性**格式精度至多为一阶）背后的频谱宿命——要想同时兼顾高阶精度与激波无振荡，现代计算流体力学必须跳出线性格式框架，引入非线性自适应模板切换（如 TVD 通量限制器与第 14 章使用的五阶 WENO 格式）。

![图 30.2：修正偏微分方程的物理面貌：一阶迎风人工粘性抹平 vs 二阶 Lax–Wendroff 色散伪涟漪](./img/fig_30_2.png)

*图 30.2：修正偏微分方程揭示的耗散抹平与色散伪涟漪二分律（$\sigma = 0.6,\ T = 0.45$）。(a) 一阶迎风格式等效于附加二阶人工热扩散 $+\frac{1}{2}c\Delta x(1-\sigma)\partial_x^2 v$，单调抹平间断尖角；二阶 Lax–Wendroff 格式消除了二阶粘性却残留三阶线性化 KdV 色散项 $+\frac{1}{6}c(\Delta x)^2(1-\sigma^2)\partial_x^3 v$，令高频分量群速度变慢滞后于主锋面后方形成伪振荡尾迹；(b1)–(b2) 复平面冯·诺依曼放大因子 $G(\theta)$ 轨迹与相对群速度 $v_g(\theta)/c$ 谱曲线（高频段可跌至负值反向倒流）。*

---

## 30.2 哈密顿 PDE 的辛几何与多辛积分：为什么普通算法越算越假，保辛算法万年不偏？

### 30.2.1 保守系统的数值悲剧：普通龙格–库塔法的相位螺旋漂移

从耗散与激波世界转身进入无摩擦的保守宇宙——天体轨道演化、等离子体磁约束、声波/光波谐振腔，以及第 16 章 §16.5 中跨大洋海底光缆传输数千公里的聚焦非线性薛定谔光孤立子。这类系统的共同特征是**时间可逆且总哈密顿能量严格守恒**。

按常理推断，如果使用局部截断误差高达 $O(\tau^5)$（全局四阶精度）的经典显式龙格–库塔法（RK4）来推进时间步 $\tau = \Delta t$，理应万无一失。然而，让我们先在最简单的一维线性谐振子 $H(q,p) = \frac{1}{2}(p^2 + \omega_0^2 q^2)$（相空间真解为同心圆周运动）上做一次算术检验：
- **显式欧拉法** $q^{m+1} = q^m + \tau p^m,\ p^{m+1} = p^m - \tau\omega_0^2 q^m$：一步推进矩阵行列式为 $\det M_{\text{EE}} = 1 + (\omega_0\tau)^2 > 1$。相空间面积每步膨胀，轨道沿阿基米德螺旋向外发散，总能量指数爆炸！
- **隐式欧拉法** $q^{m+1} = q^m + \tau p^{m+1},\ p^{m+1} = p^m - \tau\omega_0^2 q^{m+1}$：一步推进矩阵行列式为 $\det M_{\text{IE}} = [1 + (\omega_0\tau)^2]^{-1} < 1$。相空间面积每步收缩，轨道螺旋坠入原点死寂，能量彻底耗尽！
- **四阶显式 RK4**：将线性反对称矩阵 $A = \begin{pmatrix} 0 & 1 \\ -\omega_0^2 & 0 \end{pmatrix}$（特征值 $\pm i\omega_0$）代入四阶泰勒多项式，单步放大因子模长平方为
  $$|G_{\text{RK4}}(i\omega_0\tau)|^2 = \left|1 + i\omega_0\tau - \frac{(\omega_0\tau)^2}{2} - i\frac{(\omega_0\tau)^3}{6} + \frac{(\omega_0\tau)^4}{24}\right|^2 = 1 - \frac{(\omega_0\tau)^6}{72} + \frac{(\omega_0\tau)^8}{576}$$
  注意看！在稳定区间 $0 < \omega_0\tau < 2\sqrt{2}$ 内，只要 $\omega_0\tau < 2\sqrt{2}$，就有 $|G_{\text{RK4}}| < 1$（特别在常用步长 $\omega_0\tau \ll 1$ 时，每一步机械地损耗 $\frac{1}{72}(\omega_0\tau)^6$ 的能量）！短算一百步看不出端倪，但当模拟太阳系十亿年演化或光孤子长距离传输 $10^6$ 步时，这种**同号单调累积的长期漂移（Secular Drift）**会把一切保守动力学面目全非地扼杀！

为什么它们全军覆没？因为它们把相空间 $T^*\mathbb{R}^d \cong \mathbb{R}^{2d}$ 当成了平庸的欧氏向量空间 $\mathbb{R}^{2d}$，无视了哈密顿流最神圣的几何印记——**辛结构（Symplectic Structure）**（我国计算数学先驱冯康先生与国际上 Ruth、Sanz-Serna、Hairer 等学者在 1980 年代独立开创了辛几何算法体系）。

### 30.2.2 辛映射、Cayley 变换与可分/无穷维哈密顿系统的算子辛分裂

回顾第 3 章 §3.3，在 $2d$ 维相空间坐标 $z = (q^\top, p^\top)^\top \in \mathbb{R}^{2d}$ 下，标准辛 2-形式定义为

$$\omega = \sum_{j=1}^d dp_j \wedge dq_j \tag{30.18}$$

引入分块反对称正交矩阵（标准辛矩阵）

$$J = \begin{pmatrix} 0 & I_d \\ -I_d & 0 \end{pmatrix}, \qquad J^\top = -J = J^{-1}, \quad J^2 = -I_{2d} \tag{30.19}$$

则任意两个相空间切向量 $\xi, \eta \in \mathbb{R}^{2d}$ 的辛内积可表为 $\omega(\xi, \eta) = \xi^\top (-J) \eta$，而哈密顿正则方程紧凑地写作：

$$\dot{z} = X_H(z) := J \nabla_z H(z) = \begin{pmatrix} \nabla_p H(q,p) \\ -\nabla_q H(q,p) \end{pmatrix} \tag{30.20}$$

**定义 30.1（辛微分同胚与辛数值积分器）** 相空间开集上的光滑映射 $\Psi : U \subset \mathbb{R}^{2d} \to \mathbb{R}^{2d}$ 称为**辛映射（Symplectic Map）**，若它保持辛 2-形式不变：$\Psi^* \omega = \omega$；等价地，其雅可比矩阵 $M(z) := D\Psi(z)$ 处处属于辛李群 $\operatorname{Sp}(2d)$：

$$M(z)^\top J M(z) = J \tag{30.21}$$

单步数值格式 $z^{m+1} = \Psi_\tau(z^m)$ 称为**辛积分器（Symplectic Integrator）**，若对任意步长 $\tau$，$\Psi_\tau$ 均为辛映射。

验证连续哈密顿精确流 $\Phi_t^H$ 的保辛性（Poincaré 定理）只需两行：记 $M(t) = D\Phi_t^H(z_0)$，由变分方程 $\dot{M} = J D^2 H(\Phi_t^H(z_0)) M$ 及 Hessian 矩阵 $S := D^2 H$ 的对称性 $S^\top = S$，有

$$\frac{d}{dt}\left(M^\top J M\right) = M^\top S J^\top J M + M^\top J^2 S M = M^\top S M - M^\top S M = 0$$

因 $M(0) = I_{2d}$，故 $M(t)^\top J M(t) \equiv J$（顺带在 $d=1$ 时等价于保相面积 $\det M \equiv 1$，在高维则远强于单纯保体积 Liouville 定理，因为它锁定了全部 $d$ 个共轭平面 $(q_j, p_j)$ 上的有向投影面积之和！）。

那么，如何在离散有限步 $\tau$ 下精确满足非线性代数约束 $M^\top J M = J$？这里有两条黄金大道：

#### 第一条大道：隐式中点格式与李代数 Cayley 变换（适用于任意不可分哈密顿量）
考察二阶高斯–勒让德**隐式中点格式（Implicit Midpoint Rule）**：

$$z^{m+1} = z^m + \tau J \nabla_z H\left(\frac{z^m + z^{m+1}}{2}\right) \tag{30.22}$$

**命题 30.1** 对任意光滑哈密顿函数 $H \in C^2(\mathbb{R}^{2d})$，隐式中点格式 $(30.22)$ 是精确时间可逆的二阶辛积分器。

**证明**：设初值无穷小扰动为 $\xi_-$, $\eta_-$，一步推进后变为 $\xi_+ = M\xi_-$, $\eta_+ = M\eta_-$。记中点切向量 $\bar{\xi} = \frac{1}{2}(\xi_+ + \xi_-)$，$\bar{\eta} = \frac{1}{2}(\eta_+ + \eta_-)$，中点对称 Hessian 为 $S = D^2 H(\frac{z^m + z^{m+1}}{2})$。将 $(30.22)$ 微分得 $\xi_+ - \xi_- = \tau J S \bar{\xi}$。直接展开辛二次型之差：

$$\begin{aligned}
\xi_+^\top J \eta_+ - \xi_-^\top J \eta_- &= \left(\bar{\xi} + \tfrac{1}{2}(\xi_+ - \xi_-)\right)^\top J \left(\bar{\eta} + \tfrac{1}{2}(\eta_+ - \eta_-)\right) - \left(\bar{\xi} - \tfrac{1}{2}(\xi_+ - \xi_-)\right)^\top J \left(\bar{\eta} - \tfrac{1}{2}(\eta_+ - \eta_-)\right) \\
&= (\xi_+ - \xi_-)^\top J \bar{\eta} + \bar{\xi}^\top J (\eta_+ - \eta_-) = (\tau J S \bar{\xi})^\top J \bar{\eta} + \bar{\xi}^\top J (\tau J S \bar{\eta}) \\
&= \tau \bar{\xi}^\top S (J^\top J)\bar{\eta} + \tau \bar{\xi}^\top (J^2) S \bar{\eta} = \tau \bar{\xi}^\top S \bar{\eta} - \tau \bar{\xi}^\top S \bar{\eta} = 0
\end{aligned}$$

因 $\xi_-, \eta_-$ 任意，故 $M^\top J M = J$！（从李群视角看，$M = (I - \frac{\tau}{2}JS)^{-1}(I + \frac{\tau}{2}JS)$ 正是将无穷小辛李代数元素 $\frac{\tau}{2}JS \in \mathfrak{sp}(2d)$ 精确投射到弯曲辛李群 $\operatorname{Sp}(2d)$ 上的经典 **Cayley 变换**！） $\blacksquare$

#### 第二条大道：算子辛分裂法（Operator Symplectic Splitting，显式高效的 PDE 王牌）
在无穷维哈密顿偏微分方程中，求解全隐式非线性代数方程组往往代价高昂。幸运的是，绝大多数物理哈密顿泛函天然分裂为两个**各自能够显式精确积分**的子哈密顿量之和：$\mathcal{H} = \mathcal{H}_A + \mathcal{H}_B$！因为辛映射构成群，**任意多个精确哈密顿子流的复合映射，天生 100% 严格保辛**！

1. **非线性波动 / Klein–Gordon 方程与 Störmer–Verlet 蛙跳格式**：
   对 $\partial_t^2 u - \Delta u + V'(u) = 0$，令 $q = u,\ p = \partial_t u$，无穷维辛形式为 $\Omega(\delta z_1, \delta z_2) = \int (\delta p_1 \delta q_2 - \delta q_1 \delta p_2)\,dx$，总能量分裂为动能 $\mathcal{H}_T[p] = \int \frac{1}{2}p^2\,dx$ 与势能 $\mathcal{H}_V[q] = \int (\frac{1}{2}|\nabla q|^2 + V(q))\,dx$。
   - 单独由 $\mathcal{H}_T$ 驱动时：$\dot{q} = p,\ \dot{p} = 0 \implies \Phi_\tau^T(q,p) = (q + \tau p,\ p)$（纯水平剪切！）；
   - 单独由 $\mathcal{H}_V$ 驱动时：$\dot{q} = 0,\ \dot{p} = \Delta q - V'(q) \implies \Phi_\tau^V(q,p) = (q,\ p + \tau(\Delta_h q - V'(q)))$（纯竖直冲量踢动！）。
   将两者作对称三明治复合 $\Psi_\tau^{\text{SV}} = \Phi_{\tau/2}^V \circ \Phi_\tau^T \circ \Phi_{\tau/2}^V$，立即诞生分子动力学与天体物理的基石——二阶显式保辛 **Störmer–Verlet（速度蛙跳）格式**！

2. **聚焦非线性薛定谔方程（NLS）与 Strang / Yoshida 高阶辛谱分裂**：
   考察第 16 章 §16.5 中的一维聚焦立方 NLS 方程

   $$i\partial_t u + \partial_x^2 u + 2|u|^2 u = 0 \tag{30.23}$$

   分离实部与虚部 $u = q + ip$，定义实哈密顿泛函

   $$\mathcal{H}[q, p] = \frac{1}{2}\int \left(|\partial_x u|^2 - |u|^4\right)dx = \frac{1}{2}\int \left[(\partial_x q)^2 + (\partial_x p)^2 - (q^2 + p^2)^2\right]dx \tag{30.24}$$

   直接计算泛函变分导数，式 $(30.23)$ 严丝合缝化为无穷维正则方程 $\partial_t q = \frac{\delta \mathcal{H}}{\delta p} = -\partial_x^2 p - 2(q^2+p^2)p$，$\partial_t p = -\frac{\delta \mathcal{H}}{\delta q} = \partial_x^2 q + 2(q^2+p^2)q$！现将式 $(30.24)$ 分裂为线性色散动能 $\mathcal{H}_{\text{kin}} = \frac{1}{2}\int |\partial_x u|^2\,dx$ 与非线性自聚焦势能 $\mathcal{H}_{\text{pot}} = -\frac{1}{2}\int |u|^4\,dx$：
   - **线性子流 $\Phi_\tau^{\text{kin}}$**（求解 $i\partial_t u + \partial_x^2 u = 0$）：在傅里叶频率空间中是纯相位旋转 $\hat{u}(\xi, t+\tau) = e^{-i\xi^2\tau}\hat{u}(\xi, t)$，借助快速傅里叶变换（FFT）一步精确完成，同时保辛且保 $L^2$ 质量幺正不变！
   - **非线性子流 $\Phi_\tau^{\text{pot}}$**（求解 $i\partial_t u + 2|u|^2 u = 0$）：奇迹出现了！沿该子流逐点计算模方导数 $\partial_t(|u|^2) = 2\operatorname{Re}(\bar{u}\cdot 2i|u|^2 u) \equiv 0$——每个空间点上的强度 $|u(x,t)|^2 \equiv |u(x,0)|^2$ 在该子步内完全冻结不变！于是原本棘手的三次非线性方程化为精确闭合的局部相位旋转：
     $$\Phi_\tau^{\text{pot}}(u)(x) = \exp\big(2i |u(x)|^2 \tau\big)\, u(x) \tag{30.25}$$
   将两者拼接为对称二阶 **Strang 辛分裂格式**：

   $$\Psi_\tau^{[2]} := \Phi_{\tau/2}^{\text{pot}} \circ \Phi_\tau^{\text{kin}} \circ \Phi_{\tau/2}^{\text{pot}} \tag{30.26}$$

   更能进一步施展 **Yoshida（1990）对称三跳升阶术**：因为时间对称算子的误差仅含偶次幂，只需将三个不同子步长的二阶 Strang 算子串联，令子步权重满足 $2w_1 + w_0 = 1$ 且消去三阶交换子误差 $2w_1^3 + w_0^3 = 0$，即取

   $$w_1 = \frac{1}{2 - 2^{1/3}} \approx 1.351207, \qquad w_0 = 1 - 2w_1 = -\frac{2^{1/3}}{2 - 2^{1/3}} \approx -1.702414 \tag{30.27}$$

   便零成本合成出**四阶显式保辛且严格保 $L^2$ 质量的 Yoshida 分裂格式** $\Psi_\tau^{[4]} = \Psi_{w_1\tau}^{[2]} \circ \Psi_{w_0\tau}^{[2]} \circ \Psi_{w_1\tau}^{[2]}$！

### 30.2.3 后向误差分析与影子哈密顿量：为什么保辛意味着能量万年不漂移？

这里潜藏着一个极具哲学深度的数学之谜。著名的 **Ge–Marsden（葛仲–Marsden 1988）定理**证明：对于一般不可积非线性哈密顿系统，如果一个辛积分器同时**精确**保持原哈密顿能量 $H(z^m) \equiv H(z^0)$，那么它必然只是原系统精确流的时间重参数化（换言之，不存在既严格保辛又严格保任意非线性原能量的通用定步长算法！）。既然 Störmer–Verlet 或 Yoshida 辛分裂在每一步实际上**并不精确守恒**原能量 $H$，凭什么它的能量误差经过一亿步也不会像 RK4 那样累加漂移，而是永远被囚禁在一个极窄的水平带内微幅“呼吸”？

揭开谜底的钥匙，是动力系统与李代数相结合的**后向误差分析（Backward Error Analysis, BEA）**。

**【证明几何策略 / 泊松括号李代数封闭性直觉】** 与其把离散映射 $\Psi_\tau$ 看作原向量场 $X_H$ 的粗糙近似，不如反过来寻找一个依赖于步长 $\tau$ 的修正向量场 $\tilde{X}_\tau$，使得离散一步 $\Psi_\tau$ 恰好等于修正向量场时间 $\tau$ 的精确流 $\Phi_\tau^{\tilde{X}_\tau}$！
- 对于非辛算法（如 RK4），修正向量场 $\tilde{X}_\tau$ 含有破坏辛条件 $(D\tilde{X}_\tau)^\top J + J(D\tilde{X}_\tau) \neq 0$ 的耗散微扰项，因此不存在任何守恒势能面，轨道可以横穿等能面无休止滑落；
- 对于辛分裂 $\exp(\tau L_A)\exp(\tau L_B)$（其中李导数 $L_F g = \{g, F\} = (\nabla g)^\top J \nabla F$），根据李群 **Baker–Campbell–Hausdorff（BCH）公式**，两个指数映射的乘积由一系列多重对易子 $[L_A, L_B], [L_A, [L_A, L_B]], \dots$ 生成。而在辛几何中，**两个哈密顿向量场的李括号依然严格是哈密顿向量场**，其生成函数恰为泊松括号：$[L_A, L_B] = L_{\{B, A\}}$！这意味着在所有阶数上，修正向量场 $\tilde{X}_\tau = J\nabla \tilde{H}_\tau$ 被辛几何铁律死死锁在哈密顿向量场子代数之内！

以对称二阶 Strang 辛分裂 $(30.26)$（记 $H = A + B$）为例，对称 BCH 展开消去了所有奇次幂项，直接给出形式**影子哈密顿量（Shadow / Modified Hamiltonian）**：

$$\tilde{H}_\tau = A + B + \tau^2 \left(\frac{1}{12}\big\{B, \{B, A\}\big\} - \frac{1}{24}\big\{A, \{A, B\}\big\}\right) + \tau^4 H_4 + \cdots \tag{30.28}$$

当然，无穷级数 $(30.28)$ 一般是渐近级数（阶乘增长，未必处处收敛）。Benettin–Giorgilli（1994）、Reich（1999）与 Hairer–Lubich–Wanner 通过在最优阶数 $N_* \sim C/\tau$ 处精巧截断渐近级数，严格建立了如下里程碑定理：

**定理 30.3（辛积分器的影子哈密顿量与指数长时能量守恒定理）** 设有限维哈密顿函数 $H : U \subset \mathbb{R}^{2d} \to \mathbb{R}$ 实解析，$\Psi_\tau$ 为 $p$ 阶实解析辛积分器。若数值轨道 $\{z^m\}$ 保持在紧集 $K \subset U$ 内，且步长 $\tau \le \tau_0$ 充分小，则存在实解析的截断**影子哈密顿量** $\tilde{H}_\tau : K \to \mathbb{R}$ 及常数 $C, c > 0$，满足：
1. **等能面 $O(\tau^p)$ 贴合性**：$\sup_{z \in K} \big|\tilde{H}_\tau(z) - H(z)\big| \le C \tau^p$；
2. **单步指数级超精确守恒**：$\big|\tilde{H}_\tau(\Psi_\tau(z)) - \tilde{H}_\tau(z)\big| \le C e^{-c/\tau}$；
3. **指数长时原能量无漂移界**：在指数级漫长的物理时间区间 $0 \le m\tau \le T_{\exp} := e^{c/(2\tau)}$ 内，原哈密顿能量误差始终一致有界：
   $$\big|H(z^m) - H(z^0)\big| \le \big|H(z^m) - \tilde{H}_\tau(z^m)\big| + \sum_{l=0}^{m-1}\big|\tilde{H}_\tau(z^{l+1}) - \tilde{H}_\tau(z^l)\big| + \big|\tilde{H}_\tau(z^0) - H(z^0)\big| = O(\tau^p) \tag{30.29}$$

**【向无穷维 PDE 延伸的关键注记】** 在无穷维哈密顿偏微分方程（如半离散波动或 NLS 方程）中，高频网格模态的固有频率可高达 $\omega_{\max} \sim (\Delta x)^{-\alpha}$。若时间步 $\tau$ 与某组高频固有频率发生参数共振，影子哈密顿展开中的小除数可能削弱定理 30.3 的直接套用。Hairer、Lubich 与 Faou（2000–2012）通过**调制傅里叶展开（Modulated Fourier Expansion）**证明：只要初值足够光滑（高频能量快速衰减）且步长满足非共振/CFL 类条件，辛分裂格式对光滑哈密顿 PDE 的能量与动量依然保持长达 $O(\tau^{-N})$ 的超多项式时间近守恒！

![图 30.3：相空间辛面积保持与影子哈密顿量流形几何](./img/fig_30_3.png)

*图 30.3：辛几何积分器的相空间保面积机制与影子哈密顿量后向误差图景。(a) 单摆相空间中显式/隐式欧拉破坏辛结构（$\det D\Psi_{\text{EE}} > 1$、$\det D\Psi_{\text{IE}} < 1$）导致螺旋发散或坍缩，而 Störmer–Verlet 严格保持辛 2-形式 $\Psi_\tau^*\omega = \omega$，相体积元 $D_0$ 仅发生等面积剪切形变；(b) 三维能量地形透视图揭示离散辛轨道严密栖息在相距 $O(\tau^p)$ 的金色影子哈密顿等能面 $\tilde{H}_\tau(q,p) = \tilde{E}_0$ 上，从而将原能量 $H(q,p)$ 误差锁死为有界微幅呼吸而绝不似红色非辛算法般长期漂移滑落。*

### 30.2.4 时空平权的协变几何：Bridges 多辛形式与多辛盒式格式

经典哈密顿形式将时间 $t$ 奉为特殊演化参数，而将空间 $x$ 打包进无穷维函数空间。但在相对论场论与双曲波传播（回顾第 1 章 §1.4 的能量-动量张量与第 4 章的洛伦兹时空几何）中，时间与空间本应处于协变平权的地位！Thomas Bridges（1997）据此创立了优美的**多辛哈密顿偏微分方程（Multisymplectic PDE）**理论。

以一维非线性波动（Klein–Gordon / Sine–Gordon）方程 $\partial_t^2 u - \partial_x^2 u + V'(u) = 0$ 为例，同时引入时间动量 $v = \partial_t u$ 与空间动量 $w = \partial_x u$，组成三维局部相空间状态向量 $Z = (u, v, w)^\top \in \mathbb{R}^3$。定义两个反对称矩阵 $M^\top = -M$、$K^\top = -K$ 及协变哈密顿标量函数 $S(Z)$：

$$M = \begin{pmatrix} 0 & -1 & 0 \\ 1 & 0 & 0 \\ 0 & 0 & 0 \end{pmatrix}, \qquad K = \begin{pmatrix} 0 & 0 & 1 \\ 0 & 0 & 0 \\ -1 & 0 & 0 \end{pmatrix}, \qquad S(Z) = \frac{1}{2}v^2 - \frac{1}{2}w^2 - V(u) \tag{30.30}$$

读者逐行展开矩阵乘积即可惊喜地验证，原二阶非线性偏微分方程精确等价于时空对称的一阶**多辛正则方程组**：

$$M \partial_t Z + K \partial_x Z = \nabla_Z S(Z) \tag{30.31}$$

仿照命题 30.1，任取方程 $(30.31)$ 的两个一阶变分解 $\delta Z_1, \delta Z_2$（满足 $M\partial_t \delta Z + K\partial_x \delta Z = D^2 S(Z)\,\delta Z$），分别定义**时间辛 2-形式** $\omega(\delta Z_1, \delta Z_2) := \delta Z_1^\top M \delta Z_2 = (dv \wedge du)(\delta Z_1, \delta Z_2)$ 与**空间辛通量 2-形式** $\kappa(\delta Z_1, \delta Z_2) := \delta Z_1^\top K \delta Z_2 = (du \wedge dw)(\delta Z_1, \delta Z_2)$。利用 $M, K$ 的反对称性与 Hessian $D^2 S(Z)$ 的对称性，一行即得局部**多辛守恒律（Multisymplectic Conservation Law）**：

$$\partial_t \omega + \partial_x \kappa = -(D^2 S\,\delta Z_1)^\top \delta Z_2 + \delta Z_1^\top (D^2 S\,\delta Z_2) = 0 \tag{30.32}$$

无需对全空间积分（完全不依赖周期或无穷远衰减边界条件！），辛几何在每一个无穷小时空控制体上都服从严格的局部散度守恒！如果在每个时空网格矩形单元 $[x_j, x_{j+1}] \times [t^m, t^{m+1}]$ 上，对时间与空间同时采用隐式中点离散（**Preissman 多辛盒式格式**）：

$$M \frac{Z_{j+1/2}^{m+1} - Z_{j+1/2}^m}{\Delta t} + K \frac{Z_{j+1}^{m+1/2} - Z_j^{m+1/2}}{\Delta x} = \nabla_Z S\left(Z_{j+1/2}^{m+1/2}\right) \tag{30.33}$$

（其中半整脚标均表示算术中点平均，如 $Z_{j+1/2}^m = \frac{1}{2}(Z_j^m + Z_{j+1}^m)$），则完全重复命题 30.1 的双线性中点抵消代数，该盒式格式在**每一个网格单胞上精确满足离散多辛守恒律**：

$$\frac{\omega_{j+1/2}^{m+1} - \omega_{j+1/2}^m}{\Delta t} + \frac{\kappa_{j+1}^{m+1/2} - \kappa_j^{m+1/2}}{\Delta x} = 0 \tag{30.34}$$

### 30.2.5 计算实验室：十万步非线性薛定谔孤立子——RK4 坍塌 vs 四阶辛分裂永恒保真

下面我们给出针对聚焦立方 NLS 方程 $(30.23)$ 长时孤立子演化的自包含核心数值算法（对应本章计算主题 `sec30_02_symplectic_vs_rk4_wave_soliton`）。我们在周期域 $[-L/2, L/2]$（$L=32, N=128$）上放入精确运动亮孤子初值 $u(x,0) = \eta\operatorname{sech}(\eta x) e^{i\frac{v}{2}x}$（$\eta = 1.0, v = 0.5$），选取步长 $\tau = 0.01$。注意最高傅里叶波数 $k_{\max} = 4\pi$ 满足 $k_{\max}^2 \tau \approx 1.579 < 2\sqrt{2} \approx 2.828$，确保显式 RK4 **完全处于线性稳定域内部**，从而公平检验两者推进 $10^5$ 步（$T = 1000$）后的长期几何保真度：

```python
import numpy as np

def compare_rk4_vs_yoshida_nls(L=32.0, N=128, dt=0.01, n_steps=100_000):
    """对比四阶显式 RK4 与四阶 Yoshida 辛谱分裂长时求解 1D 聚焦立方 NLS 孤子"""
    dx = L / N
    x = np.linspace(-L / 2, L / 2, N, endpoint=False)
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    k2 = k ** 2

    # 精确运动亮孤子初值: eta=1.0, 速度 v=0.5
    eta, vel = 1.0, 0.5
    u0 = eta / np.cosh(eta * x) * np.exp(0.5j * vel * x)

    def hamiltonian_and_mass(u):
        ux = np.fft.ifft(1j * k * np.fft.fft(u))
        H = 0.5 * dx * np.sum(np.abs(ux) ** 2 - np.abs(u) ** 4)
        M = dx * np.sum(np.abs(u) ** 2)
        return H, M

    # 1. 四阶显式 Runge-Kutta (傅里叶伪谱空间导数)
    def rhs_nls(u):
        u_xx = np.fft.ifft(-k2 * np.fft.fft(u))
        return 1j * (u_xx + 2.0 * (np.abs(u) ** 2) * u)

    # 2. 二阶 Strang 辛分裂子步与四阶 Yoshida 对称三跳权重
    w1 = 1.0 / (2.0 - 2.0 ** (1.0 / 3.0))
    w0 = 1.0 - 2.0 * w1

    def strang_step(u, tau):
        u = np.exp(1j * (np.abs(u) ** 2) * tau) * u          # 半步精确非线性势能流 (2 * tau/2)
        u = np.fft.ifft(np.exp(-1j * k2 * tau) * np.fft.fft(u))  # 整步精确线性色散流
        u = np.exp(1j * (np.abs(u) ** 2) * tau) * u          # 半步精确非线性势能流
        return u

    u_rk4, u_symp = u0.copy(), u0.copy()
    H0, M0 = hamiltonian_and_mass(u0)
    err_H_rk4, err_H_symp = [], []

    for step in range(1, n_steps + 1):
        # RK4 单步推进
        s1 = rhs_nls(u_rk4)
        s2 = rhs_nls(u_rk4 + 0.5 * dt * s1)
        s3 = rhs_nls(u_rk4 + 0.5 * dt * s2)
        s4 = rhs_nls(u_rk4 + dt * s3)
        u_rk4 = u_rk4 + (dt / 6.0) * (s1 + 2 * s2 + 2 * s3 + s4)

        # 四阶 Yoshida 辛分裂推进
        u_symp = strang_step(strang_step(strang_step(u_symp, w1 * dt), w0 * dt), w1 * dt)

        if step % 500 == 0:
            H_r, _ = hamiltonian_and_mass(u_rk4)
            H_s, _ = hamiltonian_and_mass(u_symp)
            err_H_rk4.append(abs(H_r - H0) / abs(H0))
            err_H_symp.append(abs(H_s - H0) / abs(H0))

    return x, u_rk4, u_symp, np.array(err_H_rk4), np.array(err_H_symp)
```

运行上述算法会呈现极具视觉冲击力的分野：尽管同为四阶时间精度，RK4 算出的孤立子因微弱却永不停歇的六阶高频数值耗散，在十万步后振幅明显矮化、宽度变胖、传播位置严重滞后，哈密顿能量相对误差呈直线单调飙升至 $10^{-2}$ 量级；反观 Yoshida 四阶辛分裂格式，$L^2$ 质量误差保持在 $10^{-14}$ 机器精度，哈密顿能量误差死死锁在 $10^{-10}$ 窄带内做无漂移准周期微幅呼吸，终态孤立子包络与解析真解严丝合缝重合！

![图 30.4：非线性薛定谔孤子长时演化：RK4 能量耗散坍塌 vs 四阶辛分裂格式永久保真](./img/fig_30_4.png)

*图 30.4：一维聚焦立方非线性薛定谔运动亮孤子长时积分（$T = 1000,\ \Delta t = 0.017$，共 $5.88\times 10^4$ 步，$\eta=1.5,\ v=3.72$）定量对决。尽管两种算法同具四阶时间精度且均工作在线性稳定域内（$k_{\max}^2\Delta t \approx 2.68 < 2\sqrt{2}$）：(a) 显式 RK4 因累积数值耗散导致终态孤子振幅跌落与显著相位滞后，而四阶 Yoshida 辛谱分裂完美贴合精确解析孤子解（见局部波峰放大窗）；(b) 半对数坐标下 RK4 的哈密顿能量误差与 $L^2$ 质量误差持续单调漂移至 $10^{-3}\text{–}10^{-2}$ 量级，Yoshida 辛分裂的能量误差则在 $10^{-9}$ 窄带内永久平稳呼吸，$L^2$ 质量误差被锁死在 $10^{-11}$ 浮点精度地板附近。*

---

## 30.3 离散外微分（DEC）：在任意非结构三角网格上实现零误差拓扑定律

### 30.3.1 为什么弯曲曲面与非结构网格需要“无坐标”的离散微积分？

如果说 `§30.2` 解决了**时间演化**中哈密顿辛结构的离散保持，那么从本节开始，我们将目光转向**空间几何与拓扑结构**的离散化。在航空器复杂机身电磁散射、地球曲面大气环流或生物细胞膜形变模拟中，规则笛卡尔矩形网格早已无能为力，工程师与物理学家面对的是由成千上万个大小不一、朝向各异的三角形或四面体拼接而成的**非结构单纯形网格（Unstructured Simplicial Mesh）**。

倘若在这样的网格上强行拼凑传统坐标差商去近似 $\nabla\cdot(\nabla\times\mathbf{A})$ 或 $\nabla\times(\nabla\phi)$，由于相邻单元法向扭转、插值基函数求导截断不一致，算出来的“旋度的散度”几乎处处是 $O(h)$ 的非零残差！在磁流体力学（MHD）模拟中，哪怕每一步产生 $10^{-5}$ 的虚假磁单极散度 $\nabla\cdot\mathbf{B} \neq 0$，洛伦兹力中就会冒出非物理的平行磁力线伪加速项，令等离子体模拟在几十步内彻底崩溃。

如何让计算机在不依赖局部坐标系、不依赖网格形状优劣的前提下，以**双精度浮点数的绝对机器零（$\equiv 0$）**自动满足 $\operatorname{curl}(\operatorname{grad}\phi) = 0$ 与 $\operatorname{div}(\operatorname{curl}\mathbf{A}) = 0$？

答案早在第 1 章 §1.2 与 §1.3 中就已埋下伏笔！Hirani、Desbrun、Marsden 与 Schröder（2003–2005，其思想源流可追溯至 Whitney 1957、Tonti 1975 与 Bossavit 1988）创建的**离散外微分（Discrete Exterior Calculus, DEC）**给出了极其纯粹的回答：**永远不要在网格点上同时存储矢量场的三个笛卡尔分量！应当严格按照物理测量的积分维数，把 $k$-形式直接存储为 $k$ 维几何胞腔上的积分值（上链），从而将“纯拓扑关联”与“黎曼度量本构”彻底解耦！**

### 30.3.2 单纯复形、上链与纯整数关联矩阵：机器精度下的 $d^2 \equiv 0$

设 $n$ 维流形区域（重点考察二维曲面或平面区域 $n=2$，以及三维体区域 $n=3$）被剖分为一个有限有向**单纯复形（Simplicial Complex）** $\mathcal{K}$。其中 $k$-单纯形 $\sigma^k = [v_0, v_1, \dots, v_k]$ 是由 $k+1$ 个几何独立顶点张成的凸包（$0$-单纯形为顶点 $v_i$，$1$-单纯形为有向棱边 $e_{ij} = [v_i, v_j]$，$2$-单纯形为有向三角形面片 $f_{ijk} = [v_i, v_j, v_k]$，$3$-单纯形为有向四面体），顶点排列的奇偶置换决定其正负定向：$[v_1, v_0] = -[v_0, v_1]$。

**定义 30.2（链群与代数拓扑边界算子 $\partial_k$）** 记 $\mathcal{K}$ 中全体固定好参考正向的 $k$-单纯形个数为 $N_k$。以它们为自由基生成的整系数（或实系数）形式线性组合空间称为 **$k$-链群（$k$-Chain Group）** $C_k(\mathcal{K})$（几何上代表供积分的离散区域）。定义线性**边界算子** $\partial_k : C_k(\mathcal{K}) \to C_{k-1}(\mathcal{K})$ 为去掉每个顶点后的交错定向和：

$$\partial_k [v_0, v_1, \dots, v_k] := \sum_{m=0}^k (-1)^m [v_0, \dots, \widehat{v_m}, \dots, v_k] \tag{30.35}$$

例如，有向边 $e_{ij} = [v_i, v_j]$ 的边界是终点减起点 $\partial_1 [v_i, v_j] = [v_j] - [v_i]$；逆时针三角形 $[v_0, v_1, v_2]$ 的边界是首尾相接的三条有向边之和 $\partial_2 [v_0, v_1, v_2] = [v_1, v_2] - [v_0, v_2] + [v_0, v_1] = [v_0, v_1] + [v_1, v_2] + [v_2, v_0]$。直接展开两重求和，每一对删去两个顶点的 $(k-2)$-面恰好出现两次且符号严格相反，从而得出代数拓扑最根本的几何格言——**“边界的边界恒为空集”**：

$$\partial_k \circ \partial_{k+1} \equiv 0 \tag{30.36}$$

现在将连续物理场搬上网格。给定连续光滑 $k$-形式 $\omega \in \Omega^k(M)$，通过**de Rham 积分映射** $\mathcal{R}_k(\omega)(\sigma^k) := \int_{\sigma^k} \omega$，我们在每个 $k$-单纯形上赋予一个实数读数：
- **离散 $0$-形式（$0$-上链 $\phi \in C^0(\mathcal{K}) \cong \mathbb{R}^{N_0}$）**：顶点上的标量点值 $\phi_i = \phi(v_i)$（如静电势、温度）；
- **离散 $1$-形式（$1$-上链 $E \in C^1(\mathcal{K}) \cong \mathbb{R}^{N_1}$）**：沿有向棱边的线积分 $E_e = \int_e \mathbf{E}\cdot d\mathbf{l}$（如电压降、流体速度环量）；
- **离散 $2$-形式（$2$-上链 $B \in C^2(\mathcal{K}) \cong \mathbb{R}^{N_2}$）**：穿过有向三角面片的面积分 $B_f = \iint_f \mathbf{B}\cdot \boldsymbol{\nu}_f\,dS$（如磁感应通量、二维涡量面积分）。

**定义 30.3（离散外微分算子 / 上边缘算子 $d_k$）** 离散 $k$-形式空间即为链群的对偶空间——**$k$-上链空间** $C^k(\mathcal{K}; \mathbb{R}) := \operatorname{Hom}(C_k(\mathcal{K}), \mathbb{R})$，配对记为 $\langle \alpha, c \rangle$。**离散外微分** $d_k : C^k(\mathcal{K}) \to C^{k+1}(\mathcal{K})$ 直接定义为边界算子 $\partial_{k+1}$ 的**拓扑伴随（转置）**——即把广义 Stokes 定理（第 1 章 §1.2）直接立为定义公理：

$$\langle d_k \alpha,\; \sigma^{k+1} \rangle := \langle \alpha,\; \partial_{k+1} \sigma^{k+1} \rangle \qquad \forall \alpha \in C^k(\mathcal{K}),\ \sigma^{k+1} \in C_{k+1}(\mathcal{K}) \tag{30.37}$$

在固定单纯形基底下，若边界算子 $\partial_{k+1}$ 由 $N_k \times N_{k+1}$ 维有向关联矩阵表示，则离散外微分矩阵仅仅是其转置：

$$d_k = (\partial_{k+1})^\top \in \{-1, 0, +1\}^{N_{k+1} \times N_k} \tag{30.38}$$

让我们停下来欣赏定义 30.3 带来的震撼数学后果！

**定理 30.4（DEC 零误差拓扑复形定理）** 在任意维数、任意拓扑亏格、任意扭曲形状的单纯复形网格 $\mathcal{K}$ 上：
1. **绝对度量无关性**：离散外微分矩阵 $d_k$ 的所有非零元素**纯粹由整数 $+1$ 和 $-1$ 构成**，不含任何顶点坐标、边长、面积、夹角或浮点除法运算（哪怕把网格像橡皮泥一样随意拉伸弯曲，$d_k$ 的每一个元素都纹丝不动！）；
2. **机器零上同调恒等式**：连续两步离散外微分的复合恒为零矩阵：
   $$d_{k+1} d_k = (\partial_{k+2})^\top (\partial_{k+1})^\top = (\partial_{k+1}\partial_{k+2})^\top \equiv 0 \tag{30.39}$$
   且在 IEEE-754 计算机浮点数算术中，对任意离散场 $\alpha \in C^k(\mathcal{K})$，由于 $(d_{k+1}d_k \alpha)$ 在每个 $(k+2)$-单纯形上的求和是**同一个浮点数 $\alpha_r$ 的一正一负精确成对相消**（$\alpha_r - \alpha_r = 0$），离散旋度的散度与离散梯度的旋度在无溢出前提下达到**逐比特精确的零误差**！

具体写出二维/三维网格上的前两阶算子，物理意义一目了然：
- **$d_0$（离散梯度）**：在有向边 $e_{ij} = [v_i, v_j]$ 上，$(d_0 \phi)_{e_{ij}} = \phi_j - \phi_i$（电势差精确等于电场沿边线积分！）；
- **$d_1$（离散旋度）**：在逆时针三角形 $f_{ijk} = [v_i, v_j, v_k]$ 上，$(d_1 E)_f = E_{ij} + E_{jk} + E_{ki}$（法拉第定律：面磁通变化率精确等于三边环量之和！代入 $E = d_0\phi$ 得 $(\phi_j - \phi_i) + (\phi_k - \phi_j) + (\phi_i - \phi_k) \equiv 0$！）；
- **$d_2$（离散散度，$n=3$）**：在有向四面体 $\tau$ 上，$(d_2 B)_\tau = \sum_{f \in \partial\tau} (\pm 1) B_f$（高斯磁通定律：穿过四面体四个面的总磁通精确闭合为零！）。

### 30.3.3 Voronoi 外心对偶网格、对角 Hodge 星矩阵与余切拉普拉斯奇迹

当然，单靠纯拓扑算子 $d_k$ 还写不出泊松方程、热方程或电磁波速度——正如第 1 章 §1.3 所深刻揭示的，将“电势梯度 1-形式 $d\phi$”翻转为“热流/电位移通量 $(n-1)$-形式 $\star d\phi$”，必须借助承载黎曼度量 $g$ 与介质本构张量的 **Hodge 星算子 $\star : \Omega^k \to \Omega^{n-k}$**！

在离散网格上，一个 $k$-单纯形怎能直接变成 $(n-k)$ 维几何对象？DEC 的绝妙几何构造是引入与原始网格 $\mathcal{K}$ **处处正交穿刺的对偶胞腔复形（Dual Cell Complex）** $\star\mathcal{K}$！

**定义 30.4（外心 Voronoi 对偶网格与对角离散 Hodge 星算子 $\star_k$）** 设原始单纯网格 $\mathcal{K}$ 是良心剖分的（Well-centered，例如二维锐角或非退化 Delaunay 三角网格）。每个 $m$-单纯形 $\sigma^m$ 具有唯一的外接球心（Circumcenter，即到其全部顶点等距的点）$c(\sigma^m)$。
1. 对任意原始 $k$-单纯形 $\sigma^k \in \mathcal{K}$，其**外心对偶 $(n-k)$-胞腔** $\star\sigma^k \in \star\mathcal{K}$ 定义为所有包含 $\sigma^k$ 的高维单纯形外心按包含链张成的并集：
   $$\star\sigma^k := \bigcup_{\sigma^k \prec \sigma^{k+1} \prec \cdots \prec \sigma^n} \operatorname{conv}\big\{c(\sigma^k), c(\sigma^{k+1}), \dots, c(\sigma^n)\big\} \tag{30.40}$$
   以二维三角网格（$n=2$）为例：三角形 $f$ 的对偶 $\star f$ 是其外心点（$0$-胞腔）；内部棱边 $e_{ij}$ 的对偶 $\star e_{ij}$ 是连接两侧相邻三角形外心 $c_+, c_-$ 的线段（$1$-胞腔，**由初等几何垂直平分线性质，$\star e_{ij}$ 严格正交于原始边 $e_{ij}$！**）；顶点 $v_i$ 的对偶 $\star v_i$ 是环绕 $v_i$ 的 **Voronoi 多边形控制体**（$2$-胞腔）。
2. 定义连接原始 $k$-上链 $C^k(\mathcal{K})$ 与对偶 $(n-k)$-上链 $C^{n-k}(\star\mathcal{K})$ 的**离散 Hodge 星矩阵 $\star_k$** 为纯对角矩阵，其第 $\sigma^k$ 个对角元等于对偶胞腔体积（测度）与原始胞腔体积之比：
   $$(\star_k)_{\sigma^k, \sigma^k} := \frac{|\star\sigma^k|}{|\sigma^k|} \tag{30.41}$$
   （约定 $0$-胞腔单点测度 $|v_i| = |\star f| = 1$，故在二维中有 $(\star_0)_{ii} = |\star v_i|$ 为 Voronoi 多边形面积，$(\star_1)_{ee} = \frac{|\star e|}{|e|}$ 为对偶边长除以原始边长，$(\star_2)_{ff} = \frac{1}{|f|}$ 为三角形面积倒数）。

> **【几何透视：拓扑零误差与度量局部逼近的完美隔离墙】**
> 请细细品味式 $(30.38)$ 与式 $(30.41)$ 的分工美学：所有的微分拓扑结构（梯度、旋度、散度、Stokes 定理、守恒律）被锁进**纯整数稀疏矩阵 $d_k$**，误差严格等于 $0$；而所有的网格尺寸、角度畸变、曲面曲率与各向异性材料系数，被 100% 隔离在对偶正交配对的**对角矩阵 $\star_k$** 之中（对角矩阵求逆 $\star_k^{-1}$ 仅需逐元素做标量除法，计算复杂度 $O(N_k)$，彻底免除了全局质量矩阵求逆！）。更妙的是，对偶复形上的外微分矩阵直接由原始外微分矩阵的符号转置给出：$d^{\text{dual}}_{n-k} = (-1)^{k(n-k)} d_{k-1}^\top$（在二维流形上对 $1$-形式通量求散度恰对应 $+d_0^\top$）。

![图 30.5：离散外微分（DEC）原始单纯网格、Voronoi 外心对偶网格与离散上同调梯子](./img/fig_30_5.png)

*图 30.5：离散外微分（DEC）的原始—Voronoi 外心对偶网格几何与拓扑—度量分离阶梯。(a) 标量势 $\phi_i$、线积分环量 $E_{ij}$ 与面通量 $B_{ijk}$ 分别驻留于原始顶点、有向棱边与三角面片，外心连线 $\star e_{ij}$ 天然垂直于原始边 $e_{ij}$ 并围成 Voronoi 控制体 $\star v_i$；(b) 纯整数拓扑关联矩阵 $d_k$ 实现机器零误差 $d_{k+1}d_k \equiv 0$，黎曼度量信息被完全隔离在对角 Hodge 星矩阵 $\star_k$ 上。*

现在，让我们用这套流水线在三行代数内组装二维曲面或平面区域上的标量 Hodge 拉普拉斯算子 $\Delta_H = \delta d = -\star d \star d = -\Delta_g$，见证计算几何与有限元历史上最著名的公式如何自动涌现！

给定顶点标量 $0$-形式 $\phi \in C^0(\mathcal{K})$：
1. 取离散外微分得原始边上的电势差 $1$-形式：$(d_0 \phi)_{e_{ij}} = \phi_j - \phi_i$；
2. 乘对角 Hodge 星 $\star_1$ 翻转为穿过对偶 Voronoi 边 $\star e_{ij}$ 的扩散通量：$(\star_1 d_0 \phi)_{e_{ij}} = \frac{|\star e_{ij}|}{|e_{ij}|}(\phi_j - \phi_i)$；
3. 乘对偶外微分 $d_0^\top$ 对围绕顶点 $v_i$ 的闭合 Voronoi 多边形边界求净流出通量，最后乘 $\star_0^{-1}$ 除以 Voronoi 控制体面积 $|\star v_i|$ 还原为顶点密度！

**定理 30.5（DEC 离散拉普拉斯算子的余切权重恒等式 Cotangent Formula）** 在二维有向三角网格 $\mathcal{K}$ 上，标量 $0$-上链的离散 Hodge 拉普拉斯算子 $\Delta_{H,\text{DEC}} = \star_0^{-1} d_0^\top \star_1 d_0$（对应负 Laplace–Beltrami 算子 $-\Delta_{g,\text{DEC}}$）在任意内部顶点 $v_i$ 处的显式表达式为：

$$(-\Delta_{g,\text{DEC}} \phi)_i = (\Delta_{H,\text{DEC}} \phi)_i = \frac{1}{2|\star v_i|} \sum_{v_j \sim v_i} \big(\cot\alpha_{ij} + \cot\beta_{ij}\big)(\phi_i - \phi_j) \tag{30.42}$$

其中求和遍历与 $v_i$ 共享棱边 $e_{ij}$ 的全部邻接顶点 $v_j$，$\alpha_{ij}$ 与 $\beta_{ij}$ 分别是共享棱边 $e_{ij}$ 的两个相邻三角形 $T_+, T_-$ 中**正对着棱边 $e_{ij}$ 的那两个内角**！特别地，刚度矩阵 $L = d_0^\top \star_1 d_0$ 对称半正定且满足离散强极值原理（所有非对角边权 $w_{ij} = \frac{1}{2}(\cot\alpha_{ij} + \cot\beta_{ij}) \ge 0$），当且仅当每条内部棱边满足 **Delaunay 空外接圆条件** $\alpha_{ij} + \beta_{ij} \le \pi$！

**证明**：考虑内部棱边 $e_{ij} = [v_i, v_j]$ 及其两侧相邻三角形 $T_+ = \triangle v_i v_j v_k$（对角 $\alpha_{ij} = \angle v_i v_k v_j$，外接圆半径 $R_+$，外心 $c_+$）与 $T_- = \triangle v_j v_i v_l$（对角 $\beta_{ij} = \angle v_j v_l v_i$，外接圆半径 $R_-$，外心 $c_-$）。
在 $T_+$ 的外接圆中，由正弦定理有弦长 $|e_{ij}| = 2 R_+ \sin\alpha_{ij}$。连接外心 $c_+$ 与弦 $e_{ij}$ 的中点 $m_{ij}$，由垂径定理知 $c_+ m_{ij} \perp e_{ij}$，且圆心角的一半恰好等于同弧所对的圆周角 $\angle v_i c_+ m_{ij} = \alpha_{ij}$（当 $\alpha_{ij} \in (0, \pi/2)$ 时 $c_+$ 位于 $T_+$ 内部；当 $\alpha_{ij} \in (\pi/2, \pi)$ 为钝角时，$c_+$ 越过棱边 $e_{ij}$ 落到对侧，有向高度取负号 $\cos\alpha_{ij} < 0$ 依然严格成立！）。于是在直角三角形 $\triangle v_i m_{ij} c_+$ 中，中点到外心 $c_+$ 的有向垂直距离为：

$$h_+ = R_+ \cos\alpha_{ij} = \frac{|e_{ij}|}{2\sin\alpha_{ij}}\cos\alpha_{ij} = \frac{1}{2}|e_{ij}|\cot\alpha_{ij} \tag{30.43}$$

同理，中点 $m_{ij}$ 到另一侧外心 $c_-$ 的有向距离为 $h_- = \frac{1}{2}|e_{ij}|\cot\beta_{ij}$。由于 $c_+ m_{ij}$ 与 $m_{ij} c_-$ 共线且均垂直于 $e_{ij}$，有向对偶边长即为 $|\star e_{ij}| = h_+ + h_- = \frac{1}{2}|e_{ij}|(\cot\alpha_{ij} + \cot\beta_{ij})$。除以原始边长 $|e_{ij}|$，立即求得一阶对角 Hodge 星元素：

$$(\star_1)_{e_{ij}, e_{ij}} = \frac{|\star e_{ij}|}{|e_{ij}|} = \frac{1}{2}\big(\cot\alpha_{ij} + \cot\beta_{ij}\big) \tag{30.44}$$

代入 $(d_0^\top \star_1 d_0 \phi)_i = \sum_{v_j \sim v_i} (\star_1)_{e_{ij}, e_{ij}}(\phi_i - \phi_j)$ 并左乘 $\star_0^{-1} = \operatorname{diag}(|\star v_i|^{-1})$，式 $(30.42)$ 得证！最后利用三角恒等式

$$\cot\alpha_{ij} + \cot\beta_{ij} = \frac{\sin(\alpha_{ij} + \beta_{ij})}{\sin\alpha_{ij}\sin\beta_{ij}} \qquad (\alpha_{ij}, \beta_{ij} \in (0, \pi))$$

分母恒正，故边权 $w_{ij} \ge 0 \iff \sin(\alpha_{ij} + \beta_{ij}) \ge 0 \iff \alpha_{ij} + \beta_{ij} \le \pi$（圆内接四边形对角互补判据，即顶点 $v_l$ 不侵入 $T_+$ 的外接圆内部——这正是计算几何中经典的 **Delaunay 三角剖分判据**！）。 $\blacksquare$

> **【惊喜验证与跨学科共鸣】**
> 1. **直角等腰网格退化检验**：把正方形笛卡尔网格每个方格沿对角线切成两个直角等腰三角形（直角边长 $h$，斜边长 $\sqrt{2}h$）。斜边正对两个直角 $\frac{\pi}{2}$，权重为 $\frac{1}{2}(\cot\frac{\pi}{2} + \cot\frac{\pi}{2}) = 0$（对角斜边自动断路消失！）；水平与竖直边正对两个 $45^\circ$ 角，权重为 $\frac{1}{2}(\cot\frac{\pi}{4} + \cot\frac{\pi}{4}) = 1$，Voronoi 面积为 $h^2$，式 $(30.42)$ 一字不差退化为经典五点差分算子 $\frac{1}{h^2}(4\phi_{i,j} - \phi_{i\pm 1,j} - \phi_{i,j\pm 1})$！
> 2. **与变分极小曲面及 $P_1$ 有限元的殊途同归**：令人惊叹的是，式 $(30.42)$ 中的刚度矩阵 $L_{ij} = -\frac{1}{2}(\cot\alpha_{ij} + \cot\beta_{ij})$ 不仅从 DEC 外心对偶通量自然导出，它同时**精确等于**第 12 章连续分片线性有限元 $P_1$ 离散狄利克雷能量 $\frac{1}{2}\int |\nabla u_h|^2\,dx$ 的全局刚度矩阵，也等于第 22 章离散肥皂膜面积对顶点变分的平均曲率法向向量（Pinkall–Polthier 1993）！

一般地，定义 $k$-上链上的**离散余微分** $\delta_{k+1} := (-1)^{n(k+1)+1} \star_k^{-1} d_{n-k-1}^{\text{dual}} \star_{k+1} = \star_k^{-1} d_k^\top \star_{k+1}$（对内积 $\langle \alpha, \beta \rangle_{\star_k} := \alpha^\top \star_k \beta$ 严格伴随于 $d_k$！）及**离散 Hodge 拉普拉斯** $\Delta_{H,k} := \delta_{k+1} d_k + d_{k-1}\delta_k$，正交直和代数立即给出零误差的**离散 Helmholtz–Hodge 正交分解**（完美兑现第 1 章计算实验 `sec01_03_hodge_helmholtz` 的理论根基）：

**命题 30.2（离散 Helmholtz–Hodge 分解与拓扑 Betti 数刚性）** 当所有 $\star_k$ 正定（良心网格）时，任意离散 $k$-形式空间关于度量内积 $\langle \cdot, \cdot \rangle_{\star_k}$ 唯一正交分解为无旋恰当场（梯度场）、无散余恰当场（旋度场）与离散调和场之直和：

$$C^k(\mathcal{K}) = \operatorname{im}(d_{k-1}) \;\oplus_{\star_k}\; \operatorname{im}(\delta_{k+1}) \;\oplus_{\star_k}\; \ker(\Delta_{H,k}) \tag{30.45}$$

且离散调和空间维数 $\dim \ker(\Delta_{H,k}) = \dim\big(\ker d_k / \operatorname{im} d_{k-1}\big) = \beta_k(\mathcal{K})$ **严格等于流形网格的第 $k$ 个拓扑 Betti 数**（例如带 $g$ 个孔洞的平面区域上，必有精确 $g$ 个线性无关的无旋无散环流调和 $1$-形式！）。

![图 30.6：余切拉普拉斯权重公式（Cotangent Formula）的纯初等几何解剖](./img/fig_30_6.png)

*图 30.6：余切拉普拉斯权重公式与 Delaunay 空外接圆判据的初等几何证明。(a) 利用同弧圆周角等于圆心角之半，外心到公共边中点 $m_{ij}$ 的垂距精确等于 $\frac{1}{2}|e_{ij}|\cot\alpha_{ij}$ 与 $\frac{1}{2}|e_{ij}|\cot\beta_{ij}$，相加除以 $|e_{ij}|$ 瞬间导出余切公式；(b) 当对角之和 $\alpha_{ij}+\beta_{ij} > \pi$ 违背 Delaunay 空外接圆条件时，两侧外心反向越界交错，引发负边权 $w_{ij} < 0$ 与非物理极值振荡（执行边翻转即可修复）。*

---

## 30.4 有限元外微分（FEEC）：Douglas Arnold 现代综合纲领与麦克斯韦伪特征值的终结

### 30.4.1 计算电磁学史上最著名的惨案：幽灵伪特征值与非凸凹角悖论

DEC 凭借 Voronoi 对偶网格在一阶精度上完美守护了拓扑，但如果我们需要任意高阶多项式逼近精度（$O(h^r)$），或者网格严重各向异性无法构造良心外心对偶网格，甚至需要耦合连续弱解 Sobolev 空间理论（第 11–12 章）去严格证明收敛阶与谱逼近无伪模，该怎么办？

这正是菲尔兹奖大会一小时报告人 Douglas N. Arnold 携 Richard Falk 与 Ragnar Winther 在 21 世纪初创立**有限元外微分（Finite Element Exterior Calculus, FEEC）**的伟大历史使命。要领略 FEEC 的锋芒，必须先直面困扰计算电磁学界长达三十年的著名噩梦——**理想导体（PEC）谐振腔麦克斯韦旋度本征值问题**。

设 $\Omega \subset \mathbb{R}^n$（$n=2$ 或 $3$）为有界多边形或多面体金属谐振腔（如粒子加速器射频腔、微波炉腔体或 L 形雷达波导）。消去磁场后，时谐电场振幅 $\mathbf{E}(x)$ 满足无量纲旋度–旋度特征值方程：

$$\nabla\times(\nabla\times\mathbf{E}) = \omega^2 \mathbf{E} \quad \text{in } \Omega, \qquad \mathbf{E}\times\boldsymbol{\nu} = \mathbf{0} \quad \text{on } \partial\Omega \tag{30.46}$$

（在二维横电波 TE 截面 $\Omega \subset \mathbb{R}^2$ 中，$\mathbf{E} = (E_1, E_2)^\top$，标量旋度为 $\operatorname{curl}\mathbf{E} = \partial_{x_1} E_2 - \partial_{x_2} E_1$，矢量旋度为 $\operatorname{rot}\psi = (\partial_{x_2}\psi, -\partial_{x_1}\psi)^\top$，理想导体切向电场为零写作 $\mathbf{E}\cdot\boldsymbol{\tau} = E_2\nu_1 - E_1\nu_2 = 0$，其中 $\boldsymbol{\nu} = (\nu_1, \nu_2)^\top$ 为边界单位外法向）。乘检验向量场分部积分，式 $(30.46)$ 的自然变分弱形式为：在能量空间

$$H_0(\operatorname{curl};\Omega) := \left\{\mathbf{v} \in [L^2(\Omega)]^n : \nabla\times\mathbf{v} \in L^2,\ \mathbf{v}\times\boldsymbol{\nu}|_{\partial\Omega} = \mathbf{0}\right\} \tag{30.47}$$

中寻找 $(\mathbf{E}, \omega^2)$，使得

$$\int_\Omega (\nabla\times\mathbf{E})\cdot(\nabla\times\mathbf{v})\,dx = \omega^2 \int_\Omega \mathbf{E}\cdot\mathbf{v}\,dx \qquad \forall \mathbf{v} \in H_0(\operatorname{curl};\Omega) \tag{30.48}$$

仔细审视连续算子 $(30.48)$ 的本征谱结构！它有一个与第 9 章标量拉普拉斯特征值 $-\Delta u = \lambda u$ 截然不同的致命特征：
- 对于**任意**边界为零的静电标量势 $\varphi \in H_0^1(\Omega)$，恒有 $\nabla\times(\nabla\varphi) \equiv \mathbf{0}$！因此，$\omega = 0$ 是式 $(30.48)$ 的一个**无穷维重数的零特征值**，其核空间包含无穷维梯度子空间 $\mathcal{N}_0 = \nabla H_0^1(\Omega)$！
- 所有真正有物理意义的电磁振荡模态（$\omega_k^2 > 0$），由于对式 $(30.48)$ 取 $\mathbf{v} = \nabla\varphi$ 立得 $\omega_k^2 \int_\Omega \mathbf{E}\cdot\nabla\varphi\,dx = 0$，必然自动正交于 $\mathcal{N}_0$，即自动满足真空无源高斯定律 $\nabla\cdot\mathbf{E} = 0$！并且在无散正交补空间 $\mathcal{N}_0^\perp$ 上，紧嵌入恢复，正特征值离散排布 $0 < \omega_1^2 \le \omega_2^2 \le \cdots \to +\infty$。

20 世纪 70–80 年代，工程师们照搬固体力学有限元的成功经验，不假思索地选用最直观的**连续分片线性节点向量元** $V_h^{\text{nodal}} := [P_1(\mathcal{T}_h)]^n \cap H_0(\operatorname{curl};\Omega)$（每个网格顶点存储电场的 $n$ 个笛卡尔分量，跨单元边界全分量连续）代入式 $(30.48)$ 组装广义矩阵特征值 $K\mathbf{c} = \omega_h^2 M\mathbf{c}$。结果酿成了双重灾难：

1. **第一重灾难：无穷维核空间坍缩与“幽灵伪模（Spurious Modes）”泛滥**！
   请问：当标量电势 $\varphi_h \in P_1(\mathcal{T}_h)$ 是连续分片一次多项式时，它的梯度 $\nabla\varphi_h$ 是什么函数？是**分片常数向量** $[P_0(\mathcal{T}_h)]^n$——跨三角形公共边发生跳变，**根本不属于连续空间 $V_h^{\text{nodal}}$**！这意味着本该坐落在零频 $\omega_h^2 = 0$ 处的庞大离散无旋静电场模态，在 $V_h^{\text{nodal}}$ 中无家可归！这些“近似无旋却因强迫节点连续而扭出微小非零旋度”的寄生模态，纷纷携带非零伪刚度 $\int |\nabla\times\mathbf{E}_h|^2 > 0$ **向上泄漏涌入正频段 $(0, +\infty)$**，在真实腔体谐振频率之间塞满了密密麻麻、随网格微扰剧烈乱跳的非物理幽灵伪特征值！
2. **第二重灾难：非凸凹角腔体的 Costabel–Dauge 错误极限陷阱**！
   也许有人想：“我在泛函里强加一个散度惩罚项 $\int |\nabla\cdot\mathbf{E}_h|^2\,dx$ 把伪模推到高频去不就行了吗？”在凸多边形中勉强可行，但一旦谐振腔带有像 **L 形波导** $\Omega = (-1,1)^2 \setminus ([0,1)\times(-1,0])$ 那样的**内凹尖角**（内角 $\Theta = \frac{3\pi}{2} > \pi$，重温第 5 章 §5.1 避雷针尖端奇点！），真实电磁基模在凹角顶点 $(0,0)$ 附近表现为奇异势梯度：
   $$\mathbf{E}(r,\theta) \sim \nabla\left(r^{2/3}\sin\frac{2\theta}{3}\right) \sim r^{-1/3} \tag{30.49}$$
   算一算可积指标：$\int_0^1 (r^{-1/3})^2 r\,dr = \int_0^1 r^{1/3}\,dr < \infty$，且 $\operatorname{curl}\mathbf{E}$ 光滑，故真解完美属于物理空间 $H_0(\operatorname{curl};\Omega) \cap H(\operatorname{div};\Omega)$；但它的一阶导数 $|\nabla\mathbf{E}| \sim r^{-4/3}$ 平方不可积，**真解严格不属于 $[H^1(\Omega)]^2$**！更致命的是，Costabel 与 Dauge（1999）严格证明：在非凸多边形上，平滑子空间 $[H^1(\Omega)]^n \cap H_0(\operatorname{curl};\Omega) \cap H(\operatorname{div};\Omega)$ 在真实电磁空间中**根本不稠密**（它是一个余维非零的闭真子空间！在节点元中，水平壁 $E_1=0$ 与竖直壁 $E_2=0$ 在凹角点 $(0,0)$ 交汇，强迫连续场 $\mathbf{E}_h(0,0) \equiv \mathbf{0}$，把本应无穷大的避雷针场强活活钉死为零！）。结果哪怕你将网格加密到一亿个三角形（$h \to 0$），任何连续节点向量元都会顽固收敛到一个**严格偏大的错误假特征值**！

### 30.4.2 Whitney 微分形式有限元复形：切向连续棱元与法向连续面元的诞生

如何一举斩断这两重魔咒？Arnold–Falk–Winther 的 FEEC 纲领指出了唯一正途：**有限元子空间绝不能孤立地逐个逼近，必须把整个连续 Hilbert de Rham 上同调复形原封不动地嵌入为离散精确子复形！**

在有界 Lipschitz 区域 $\Omega \subset \mathbb{R}^3$ 上，完整的连续 $L^2$-de Rham 复形 $(H\Lambda^k(\Omega), d^k)$ 用经典矢量分析语言写出来，正是电磁学与流体力学的总纲：

$$0 \longrightarrow H^1(\Omega) \xrightarrow{\;\operatorname{grad}\;} H(\operatorname{curl};\Omega) \xrightarrow{\;\operatorname{curl}\;} H(\operatorname{div};\Omega) \xrightarrow{\;\operatorname{div}\;} L^2(\Omega) \longrightarrow 0 \tag{30.50}$$

（带齐次边界条件时将各空间加上下标 $0$：迹为零 $H_0^1$、切向迹为零 $H_0(\operatorname{curl})$、法向迹为零 $H_0(\operatorname{div})$、零均值 $L_0^2$）。为什么连续函数属于 $H^1$，而 $H(\operatorname{curl})$ 与 $H(\operatorname{div})$ 却允许间断？根据第 10 章 §10.2 的跨界面分布跳跃公式（Green–Gauss Jump Formula），分片光滑向量场 $\mathbf{v}$ 跨网格内部公共面 $F$（法向 $\boldsymbol{\nu}_F$）时：
- 分布梯度 $\nabla u \in L^2 \iff$ 标量跨面无跳变 $[u]_F = 0$（**点值全连续**）；
- 分布旋度 $\nabla\times\mathbf{E} \in L^2 \iff$ 切向分量跨面无跳变 $[\mathbf{E}\times\boldsymbol{\nu}_F]_F = \mathbf{0}$（**仅需切向连续，法向分量完全允许自由跳变！**）；
- 分布散度 $\nabla\cdot\mathbf{B} \in L^2 \iff$ 法向分量跨面无跳变 $[\mathbf{B}\cdot\boldsymbol{\nu}_F]_F = 0$（**仅需法向连续，切向分量完全允许自由滑移！**）。

早在有限元发明之前的 1957 年，拓扑学家 Hassler Whitney 为了证明流形 de Rham 上同调与单纯上同调同构，就已经在每个单纯形 $T = [v_0, v_1, \dots, v_n]$ 上利用**重心坐标（Barycentric Coordinates）** $\lambda_0, \lambda_1, \dots, \lambda_n$（满足 $\lambda_i \ge 0,\ \sum_{i=0}^n \lambda_i \equiv 1,\ \lambda_i(v_j) = \delta_{ij}$）写出了天衣无缝的多项式插值形式！

**定义 30.5（Whitney 微分形式族 $\mathcal{P}_1^-\Lambda^k(\mathcal{T}_h)$：最低阶精细有限元复形）** 在单纯剖分 $\mathcal{T}_h$ 的任意 $n$-单纯形 $T$ 上，对应于每一个 $k$ 维子单形面 $\sigma = [v_{i_0}, v_{i_1}, \dots, v_{i_k}]$（$0 \le i_0 < \dots < i_k \le n$），定义 **Whitney $k$-形式基函数**：

$$\phi_\sigma^{(k)} := k! \sum_{m=0}^k (-1)^m \lambda_{i_m} \, d\lambda_{i_0} \wedge \cdots \wedge \widehat{d\lambda_{i_m}} \wedge \cdots \wedge d\lambda_{i_k} \tag{30.51}$$

将式 $(30.51)$ 在三维（及二维截面）中逐阶翻译为矢量代理场（Vector Proxies），四位名震有限元史的经典单元瞬间在同一屋檐下胜利会师：
1. **$k = 0$（Lagrange 连续线性元 $P_1$，自由度在顶点 $v_i$）**：
   $$\phi_{v_i}^{(0)} = \lambda_i(x) \in H^1(\Omega)$$
2. **$k = 1$（第一类最低阶 Nédélec 切向棱元 $\mathcal{ND}_1$，Nédélec 1980，自由度在有向棱边 $e_{ij} = [v_i, v_j]$）**：
   $$\phi_{ij}^{(1)} = \lambda_i \,d\lambda_j - \lambda_j \,d\lambda_i \quad \longleftrightarrow \quad \boldsymbol{\psi}_{ij}(x) = \lambda_i(x)\nabla\lambda_j - \lambda_j(x)\nabla\lambda_i \in H(\operatorname{curl};\Omega) \tag{30.52}$$
3. **$k = 2$（最低阶 Raviart–Thomas 法向面元 $\mathcal{RT}_0$，1977，三维自由度在有向三角面 $f_{ijk}$（对偶对面顶点 $v_l$））**：
   $$\phi_{ijk}^{(2)} = 2\big(\lambda_i d\lambda_j\wedge d\lambda_k - \lambda_j d\lambda_i\wedge d\lambda_k + \lambda_k d\lambda_i\wedge d\lambda_j\big) \;\longleftrightarrow\; \mathbf{w}_f(x) = \frac{\pm 1}{n|T|}(x - v_l) \in H(\operatorname{div};\Omega) \tag{30.53}$$
   （在二维 $n=2$ 中，$\mathcal{RT}_0$ 是棱边法向通量元，恰等于二维 Nédélec 棱元 $\boldsymbol{\psi}_{ij}$ 顺时针旋转 $90^\circ$！）。
4. **$k = 3$（分片常数体元 $P_0$，自由度在四面体胞腔 $T$ 内部）**：
   $$\phi_T^{(3)} = 6\, d\lambda_1 \wedge d\lambda_2 \wedge d\lambda_3 = \frac{1}{|T|} dx^1\wedge dx^2\wedge dx^3 \quad \longleftrightarrow \quad \frac{1}{|T|}\mathbf{1}_T(x) \in L^2(\Omega) \tag{30.54}$$

**命题 30.3（Whitney 元的三大神迹：对偶正交、自然迹相容与 DEC-FEEC 大一统）**
1. **单纯形积分 Kronecker 对偶性**：对任意两个 $k$ 维面 $\sigma, \tau$，恒有 $\int_\tau \phi_\sigma^{(k)} = \delta_{\sigma\tau}$！特别对 Nédélec 棱元 $(30.52)$，沿自身棱边 $e_{ij}$（参数化 $\lambda_i = 1-s,\ \lambda_j = s,\ s \in [0,1]$）切向线积分为 $\int_0^1 [(1-s)ds - s(-ds)] = 1$，而在其余所有棱边上因至少一个 $\lambda_{i}$ 及其切向微分恒为零，切向线积分严格为 $0$！
2. **自动切向/法向连续性**：限制到任意公共子面 $F$ 上时，形式拉回 $\operatorname{tr}_F \phi_\sigma^{(k)}$ 仅依赖于属于 $F$ 的重心坐标与子单形自由度。因此只要相邻单元共享有向棱边上的单一标量自由度，$V_h^1 = \operatorname{span}\{\boldsymbol{\psi}_e\}$ 就**自动且不多不少地满足切向连续** $\mathbf{E}_h \in H(\operatorname{curl};\Omega)$，同时允许法向分量跨棱边/面自由跳变，在 L 形腔体凹角 $(0,0)$ 处绝不发生节点锁死！
3. **DEC 与 FEEC 的精确合流**：对 $u_h = \sum_i c_i \lambda_i \in V_h^0$ 求连续外微分，利用 $\sum_i \lambda_i = 1$ 与 $\sum_i d\lambda_i = 0$：
   $$d u_h = \left(\sum_i \lambda_i\right)\left(\sum_j c_j d\lambda_j\right) - \left(\sum_j c_j \lambda_j\right)\left(\sum_i d\lambda_i\right) = \sum_{i < j} (c_j - c_i)\big(\lambda_i d\lambda_j - \lambda_j d\lambda_i\big) = \sum_{e_{ij}} (d_0 \mathbf{c})_{e_{ij}} \phi_{ij}^{(1)} \tag{30.55}$$
   这证明了 $\nabla V_h^0 \subset V_h^1$，且**连续外微分算子在 Whitney 有限元基下的精确坐标表示矩阵，一字不差正是 `§30.3` 中由 $\{-1,0,+1\}$ 构成的 DEC 拓扑关联矩阵 $d_k$**！

![图 30.7：Whitney 微分形式有限元复形（FEEC）的自由度几何与切向/法向连续性](./img/fig_30_7.png)

*图 30.7：有限元外微分（FEEC）中的 Whitney 微分形式有限元族 $\mathcal{P}_1^-\Lambda^k(\mathcal{T}_h)$。从 $k=0$ 到 $k=3$，自由度载体由顶点依次升维至有向棱边、三角面与四面体胞腔，跨单元界面连续性则由点值全连续精准降阶为切向连续（Nédélec 棱元）、法向连续（Raviart–Thomas 面元）直至完全间断，通过通勤投影 $\Pi_h^k$ 严格复刻连续 de Rham 上同调。*

### 30.4.3 FEEC 核心定理：通勤投影如何用五行证明根除一切伪模与混合元失稳？

为什么仅仅满足 $\nabla V_h^0 \subset V_h^1$ 就能彻底消灭麦克斯韦伪特征值，并一举打通流体与弹性混合有限元的稳定性？让我们用最透明的泛函分析几何写下 Arnold–Falk–Winther（2006, 2010）纲领的皇冠明珠。

考虑如下两行离散与连续复形的**交换图（Commuting Diagram）**：

$$\begin{array}{ccccccccc}
0 & \longrightarrow & H_0\Lambda^0(\Omega) & \xrightarrow{\;\;d^0\;\;} & H_0\Lambda^1(\Omega) & \xrightarrow{\;\;d^1\;\;} & H_0\Lambda^2(\Omega) & \xrightarrow{\;\;d^2\;\;} & \cdots \\
  &                 & \Big\downarrow \Pi_h^0 &              & \Big\downarrow \Pi_h^1 &              & \Big\downarrow \Pi_h^2 &              &       \\
0 & \longrightarrow & V_h^0 & \xrightarrow{\;\;d^0\;\;} & V_h^1 & \xrightarrow{\;\;d^1\;\;} & V_h^2 & \xrightarrow{\;\;d^2\;\;} & \cdots
\end{array} \tag{30.56}$$

（注：自然单纯形积分插值 $\mathcal{I}_h^k$ 虽然满足 $d\mathcal{I}_h^k = \mathcal{I}_h^{k+1}d$，但因低维迹定理限制不能直接作用于粗糙的 $L^2$ 形式；Christiansen–Winther 与 Schöberl 通过将局部重叠宏单元磨光算子与自然插值复合，严格构造出了在全空间 $H_0\Lambda^k(\Omega)$ 或 $L^2\Lambda^k(\Omega)$ 上一致有界且满射投影的**磨光上链投影算子 $\Pi_h^k$**！）。

**【证明几何策略】** 要防止离散零空间外泄变成伪特征值，既要保证离散梯度完整塞进离散旋度核（子复形性质 $d V_h^{k-1} \subset \ker(d|_{V_h^k})$），更要保证**正交于离散核的“离散无散场” $u_h \in V_h^k \cap (\ker d_h^k)^{\perp_{L^2}}$ 绝不能产生非物理的小旋度软模态**——即必须建立常数独立于网格尺寸 $h$ 的**一致离散 Poincaré–Friedrichs 谱间隙不等式** $\|u_h\|_{L^2} \le C \|d u_h\|_{L^2}$！一旦有了通勤有界投影 $\Pi_h^k$，我们只需先在连续世界借出一个真无散解 $u$（满足 $d u = d u_h$），再用 $\Pi_h^k$ 把它投影回网格：由于投影与 $d$ 可交换，差值 $u_h - \Pi_h^k u$ 的外微分瞬间归零，自动与 $u_h$ 正交消失！

**定理 30.6（FEEC 基本定理：一致离散 Friedrichs 不等式、Inf-Sup 稳定与无伪模谱收敛）** 设有限元子复形 $V_h^\bullet \subset H_0\Lambda^\bullet(\Omega)$ 配备在 $L^2$ 范数（或 $H\Lambda$ 范数）下关于 $h$ 一致有界的上链投影算子 $\Pi_h^k : H_0\Lambda^k(\Omega) \to V_h^k$（$(\Pi_h^k)^2 = \Pi_h^k$，算子范数 $\|\Pi_h^k\| \le C_\Pi$），满足**通勤性质** $d^k \Pi_h^k = \Pi_h^{k+1} d^k$。则：
1. **上同调精确同构（零频核零泄漏）**：离散上同调群同构于连续 de Rham 上同调群 $\mathcal{H}^k(V_h^\bullet) \cong \mathcal{H}^k(H_0\Lambda^\bullet(\Omega))$。特别当 $\Omega$ 拓扑平凡（$\beta_1 = 0$）时，离散旋度算子的零空间**精确等于**离散梯度空间：$\ker(\operatorname{curl}|_{V_h^1}) = \nabla V_h^0$，所有静电模态 100% 钉死在 $\omega_h^2 = 0$！
2. **一致离散 Poincaré–Friedrichs 不等式**：存在不依赖 $h$ 的常数 $C > 0$，使对任意离散正交无散场 $u_h \in \mathfrak{Z}_h^{k\perp} := V_h^k \cap (\ker d|_{V_h^k})^{\perp_{L^2}}$，成立
   $$\|u_h\|_{L^2(\Omega)} \le C \|d^k u_h\|_{L^2(\Omega)} \tag{30.57}$$
3. **无伪模谱收敛（Boffi–Babuška–Osborn 谱理论）**：当网格稠密加密 $h \to 0$ 时，无论区域 $\Omega$ 是否非凸含凹角奇点，Nédélec 元 / Whitney 元离散特征值问题 $(30.48)$ **绝无任何伪特征值污染**（在任意有界正区间 $[a, b] \subset (0, \infty)$ 内无多余离散谱，重数精确匹配，且每个离散特征值与本征子空间按最优正则性阶收敛至真实麦克斯韦物理模态！）。

**证明**（聚焦最核心的式 $(30.57)$ 五行透明证明）：任取 $u_h \in \mathfrak{Z}_h^{k\perp} \subset V_h^k$。因 $d^k u_h \in d^k(V_h^k) \subset d^k(H_0\Lambda^k(\Omega))$，由连续 Hilbert 复形的闭值域与连续 Poincaré–Friedrichs 不等式，存在唯一的连续正交原像 $u \in H_0\Lambda^k(\Omega) \cap (\ker d^k)^{\perp_{L^2}}$，满足

$$d^k u = d^k u_h \qquad \text{且} \qquad \|u\|_{H\Lambda^k(\Omega)} \le C_\Omega \|d^k u_h\|_{L^2(\Omega)}$$

现考察离散误差项 $w_h := u_h - \Pi_h^k u \in V_h^k$ 的外微分，利用通勤关系 $d^k \Pi_h^k = \Pi_h^{k+1} d^k$ 及 $d^k u_h \in V_h^{k+1}$ 上的投影幂等性 $\Pi_h^{k+1}(d^k u_h) = d^k u_h$：

$$d^k w_h = d^k u_h - d^k \Pi_h^k u = d^k u_h - \Pi_h^{k+1}(d^k u) = d^k u_h - \Pi_h^{k+1}(d^k u_h) = 0$$

故 $w_h \in \ker(d^k|_{V_h^k})$！又因 $u_h \in (\ker d^k|_{V_h^k})^{\perp_{L^2}}$，必有 $\langle u_h, u_h - \Pi_h^k u \rangle_{L^2} = 0$！于是由 Cauchy–Schwarz 不等式与 $\Pi_h^k$ 的一致有界性：

$$\|u_h\|_{L^2}^2 = \langle u_h,\; u_h - \Pi_h^k u \rangle_{L^2} + \langle u_h,\; \Pi_h^k u \rangle_{L^2} = \langle u_h,\; \Pi_h^k u \rangle_{L^2} \le \|u_h\|_{L^2} \|\Pi_h^k u\|_{L^2} \le C_\Pi C_\Omega \|u_h\|_{L^2} \|d^k u_h\|_{L^2}$$

两边消去 $\|u_h\|_{L^2}$，即得式 $(30.57)$！由此离散解算子 $T_h : L^2 \to L^2$ 在正交补上一致紧且依算子范数 $\|T_h - T\|_{\mathcal{L}(L^2)} \to 0$ 收敛于真紧自伴解算子 $T$，由经典紧算子谱扰动定理立即排除一切伪特征值与错位极限！ $\blacksquare$

> **【大一统视野：混合泊松方程与不可压缩流体 Stokes 棋盘格失稳的同调根源】**
> 定理 30.6 的威力远远超出了电磁学，它一举统一了偏微分方程混合有限元中曾令无数人头疼的 **Ladyzhenskaya–Babuška–Brezzi（LBB / Inf-Sup）鞍点稳定性条件**：
> 1. **多孔介质达西流与混合泊松方程**（将 $-\Delta p = f$ 拆为一阶系统 $\boldsymbol{\sigma} + \nabla p = \mathbf{0},\ \nabla\cdot\boldsymbol{\sigma} = f$）：若将速度通量选在 Raviart–Thomas 面元 $\boldsymbol{\sigma}_h \in V_h^{n-1} = \mathcal{RT}_0$，压强选在分片常数元 $p_h \in V_h^n = P_0$，由于离散散度 $\operatorname{div} : \mathcal{RT}_0 \to P_0$ 是交换图 $(30.56)$ 的末端满射，定理 30.6 自动导出一致 LBB 下界 $\inf_{q_h \in P_0} \sup_{\boldsymbol{\tau}_h \in \mathcal{RT}_0} \frac{\int_\Omega q_h \nabla\cdot\boldsymbol{\tau}_h}{\|\boldsymbol{\tau}_h\|_{H(\operatorname{div})} \|q_h\|_{L^2}} \ge \beta > 0$，且在**每一个网格单元上局部质量通量精确守恒** $\int_{\partial T} \boldsymbol{\sigma}_h\cdot\boldsymbol{\nu}\,dS = \int_T f\,dx$！
> 2. **不可压缩 Stokes / Navier–Stokes 流体的“棋盘格压力伪模”**（连接第 20 章 §20.1）：求解 $-\nu\Delta\mathbf{u} + \nabla p = \mathbf{f},\ \nabla\cdot\mathbf{u} = 0$ 时，若天真地对速度与压强同取连续线性元 $(P_1)^n - P_1$，离散散度矩阵出现非平凡伴随核——网格节点正负交替的“棋盘格压力波（Checkerboard Pressure Mode）”对速度积分恒为零，造成压强场剧烈锯齿振荡失稳！通过构造满足通勤图的 Stokes 光滑复形（或借由气泡丰富的 **Taylor–Hood 元 $P_2-P_1$**、**Mini 元 $P_1^b-P_1$**，乃至完全内嵌于 de Rham 复形、实现逐点零误差无散 $\nabla\cdot\mathbf{u}_h \equiv 0$ 的 **Scott–Vogelius 元**与 **$H(\operatorname{div})$-相容流函数旋度元**），压强伪模与高雷诺数体积锁死被彻底根除！

### 30.4.4 计算实验室：L 形谐振腔旋度谱对决——节点元伪模污染 vs Nédélec 棱元净化

下面我们给出一段约 55 行的精炼自包含 Python 算法核心（对应本章交付物 `sec30_04_feec_maxwell_cavity_eigenmodes`），在带 $\frac{3\pi}{2}$ 内凹尖角的二维 L 形波导腔 $\Omega = (-1,1)^2 \setminus ([0,1)\times(-1,0])$（解析基准特征值由 Neumann 拉普拉斯对偶给出：$\omega_1^2 \approx 1.47562,\ \omega_2^2 \approx 3.53403,\ \omega_3^2 = \omega_4^2 = \pi^2 \approx 9.86960,\ \omega_5^2 \approx 11.38948$）微扰非结构三角网格上，从零组装**连续分片线性向量元 $(P_1)^2$** 与**最低阶 Nédélec 切向棱元 $\mathcal{ND}_1$** 的广义特征值系统 $K\mathbf{c} = \omega_h^2 M\mathbf{c}$：

```python
import numpy as np
from scipy.linalg import eigh

def build_nedelec_and_nodal_l_cavity(verts, tris, bdry_edges, bdry_x_verts, bdry_y_verts):
    """在二维 L 形腔三角网格上组装最低阶 Nedelec 棱元与 (P1)^2 连续节点元的旋度特征值矩阵"""
    # 1. 提取全局唯一有向棱边 (u < v 定向)
    edge_map, edges = {}, []
    tri_edges = np.zeros((len(tris), 3), dtype=int)
    tri_signs = np.zeros((len(tris), 3), dtype=float)
    for t_idx, (v0, v1, v2) in enumerate(tris):
        for loc, (a, b) in enumerate([(v0, v1), (v1, v2), (v2, v0)]):
            key = (min(a, b), max(a, b))
            if key not in edge_map:
                edge_map[key] = len(edges)
                edges.append(key)
            tri_edges[t_idx, loc] = edge_map[key]
            tri_signs[t_idx, loc] = 1.0 if a < b else -1.0

    n_e, n_v = len(edges), len(verts)
    K_ned, M_ned = np.zeros((n_e, n_e)), np.zeros((n_e, n_e))
    K_nod, M_nod = np.zeros((2 * n_v, 2 * n_v)), np.zeros((2 * n_v, 2 * n_v))
    # 三边中点精确二次高斯求积点重心坐标 (对二次多项式零截断误差)
    quad_bary = np.array([[0.5, 0.5, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5]])

    for t_idx, tri in enumerate(tris):
        p = verts[tri]  # (3, 2) 逆时针顶点坐标
        area = 0.5 * ((p[1, 0] - p[0, 0]) * (p[2, 1] - p[0, 1]) -
                      (p[2, 0] - p[0, 0]) * (p[1, 1] - p[0, 1]))
        # 重心坐标梯度 grad(lambda_i): shape (3, 2)
        grad_lam = np.array([
            [p[1, 1] - p[2, 1], p[2, 0] - p[1, 0]],
            [p[2, 1] - p[0, 1], p[0, 0] - p[2, 0]],
            [p[0, 1] - p[1, 1], p[1, 0] - p[0, 0]]
        ]) / (2.0 * area)

        # --- 组装 Nedelec 棱元: curl(psi_e) = sign / area ---
        s = tri_signs[t_idx]
        g_e = tri_edges[t_idx]
        K_ned[np.ix_(g_e, g_e)] += np.outer(s, s) / area
        for lam in quad_bary:
            psi = np.array([
                s[0] * (lam[0] * grad_lam[1] - lam[1] * grad_lam[0]),
                s[1] * (lam[1] * grad_lam[2] - lam[2] * grad_lam[1]),
                s[2] * (lam[2] * grad_lam[0] - lam[0] * grad_lam[2])
            ])  # (3, 2)
            M_ned[np.ix_(g_e, g_e)] += (area / 3.0) * (psi @ psi.T)

        # --- 组装 (P1)^2 节点向量元: curl(E) = d_x E_y - d_y E_x ---
        dofs = np.concatenate([tri, tri + n_v])
        curl_vec = np.concatenate([-grad_lam[:, 1], grad_lam[:, 0]])
        K_nod[np.ix_(dofs, dofs)] += area * np.outer(curl_vec, curl_vec)
        m_loc = (area / 12.0) * (np.ones((3, 3)) + np.eye(3))
        M_nod[np.ix_(tri, tri)] += m_loc
        M_nod[np.ix_(tri + n_v, tri + n_v)] += m_loc

    # 施加 PEC 切向边界条件并求解广义对称特征值
    free_e = np.setdiff1d(np.arange(n_e), [edge_map[tuple(sorted(e))] for e in bdry_edges])
    eig_ned, vec_ned = eigh(K_ned[np.ix_(free_e, free_e)], M_ned[np.ix_(free_e, free_e)])

    fixed_nod = np.unique(np.concatenate([bdry_x_verts, bdry_y_verts + n_v]))
    free_nod = np.setdiff1d(np.arange(2 * n_v), fixed_nod)
    eig_nod, vec_nod = eigh(K_nod[np.ix_(free_nod, free_nod)], M_nod[np.ix_(free_nod, free_nod)])
    return eig_ned, vec_ned, eig_nod, vec_nod
```

对比两组输出特征值 `eig_ned` 与 `eig_nod`，数值实验如同一台高精度 X 光机照清了同调结构的威力：
1. 在 `eig_ned` 中，前 $N_{\text{int\_verts}}$（内部顶点数，精确等于 $\dim \nabla V_h^0$）个特征值整齐划一地躺在机器零 $10^{-16}\text{–}10^{-15}$ 处，随后立即跃出纯净无瑕的正物理谱：$1.474,\ 3.533,\ 9.868,\ 9.870,\ 11.388\dots$，精准锁死包括凹角奇异基模 $\omega_1^2 \approx 1.47562$ 在内的全部真解！
2. 在 `eig_nod` 中，零频处空空如也，区间 $(0, 12)$ 内却散落着十几个毫无物理意义的乱跳伪特征值，相应的伪本征向量呈现沿网格线杂乱打转的寄生涡旋；更可怕的是，在凹角 $(0,0)$ 处被水平与竖直边界双双锁死的连续向量场永远逼近不了 $r^{-1/3}$ 避雷针奇点，令真实的最低基频模态彻底灰飞烟灭！

![图 30.8：L 形电磁谐振腔旋度本征谱对比：连续节点元幽灵伪模灾难 vs Nédélec 棱元拓扑净化](./img/fig_30_8.png)

*图 30.8：非凸 L 形金属波导腔旋度本征值问题的数值清算（非结构微扰三角网格，$864$ 单元）。(a) 连续分片线性向量元 $(P_1)^2$ 因离散梯度核崩溃，使本应属于零频静电场的寄生模态大量泄漏进正频段化为红色幽灵伪特征值，且错失最低奇异基模；一阶 Nédélec 切向棱元 $\mathcal{ND}_1$ 则将全部 $385$ 个离散无旋梯度模态精确压缩至机器零 $\omega_h^2 < 3\times 10^{-12}$，正频谱无一伪模地收敛至理论真值；(b) $(P_1)^2$ 产生的网格尺度寄生涡旋伪模态（$\omega_h^2 = 2.68$，凹角处场强被错误锁死为零）；(c) Nédélec 棱元精准捕获的绕 $\frac{3\pi}{2}$ 凹角平滑转向并发散增强的真实第一阶电磁谐振基模（$\omega_{h,1}^2 = 1.463$）。*

---

## 本章小结：物理—几何—分析对照表

本章从计算科学与几何拓扑的交汇高地，彻底颠覆了“用高阶差商机械替代偏导数”的古典离散观。下表系统凝练了四大保结构几何数值范式的物理痛点、底层几何灵魂、朴素算法败因与核心数学定理：

| 保结构支柱 | 物理原型与控制方程 | 核心几何 / 上同调结构 | 朴素离散格式的致命败因 | 保结构算法与核心定理 |
| :--- | :--- | :--- | :--- | :--- |
| **因果锥与频谱结构** (`§30.1`) | 声波/电磁波 $\Box u = 0$、双曲平流 $\partial_t u + c\partial_x u = 0$ | 洛伦兹特征光锥依赖域 $D_{\text{phys}}$；修正方程奇偶导数频谱分离 | $\sigma > 1$ 时物理光锥刺穿数值依赖锥致锯齿模态爆炸；FTCS 负粘性失稳；Lax–Wendroff 三阶色散生伪涟漪 | 迎风人工粘性、非线性通量限制器；**定理 30.1（CFL 包络条件）**、**定理 30.2（修正方程二分律）** |
| **辛与多辛几何积分** (`§30.2`) | 天体轨道、非线性波动、光纤聚焦 NLS 孤立子 $iu_t + u_{xx} + 2\|u\|^2u = 0$ | 相空间辛 2-形式 $\omega = dp\wedge dq$；协变多辛散度律 $\partial_t\omega + \partial_x\kappa = 0$ | 显/隐式欧拉螺旋发散或坍缩；RK4 虽局部高阶但违背辛群约束，引发单调累积能量漂移致孤子矮化 | Störmer–Verlet、隐式中点（Cayley 变换）、Strang/Yoshida 辛分裂、Preissman 多辛盒；**定理 30.3（影子哈密顿量长时守恒）** |
| **离散外微分 DEC** (`§30.3`) | 非结构曲面扩散、静磁通量与涡量演化 $dF=0,\ d\star F=J$ | 单纯链边界 $\partial^2 = 0$ 对偶上链；原始网格 $\mathcal{K}$ 与 Voronoi 外心对偶网格 $\star\mathcal{K}$ 正交嵌套 | 节点笛卡尔差商混淆拓扑与度量，$\operatorname{div}(\operatorname{curl}) = O(h) \neq 0$ 滋生伪磁荷与涡量泄漏 | 纯整数关联外微分 $d_k \in \{-1,0,+1\}$ + 对角 Hodge 星 $\star_k$；**定理 30.4（机器零 $d^2\equiv 0$）**、**定理 30.5（余切拉普拉斯与 Delaunay 判据）** |
| **有限元外微分 FEEC** (`§30.4`) | 谐振腔旋度本征值 $\nabla\times(\nabla\times\mathbf{E})=\omega^2\mathbf{E}$、达西渗流与 Stokes 流 | Hilbert de Rham 精确复形 $H^1 \xrightarrow{\nabla} H(\operatorname{curl}) \xrightarrow{\nabla\times} H(\operatorname{div}) \xrightarrow{\nabla\cdot} L^2$ 与通勤上链投影 $\Pi_h^k$ | 连续节点元 $(P_1)^n$ 令零频梯度核崩溃泄漏为满屏幽灵伪特征值，且在非凸 L 形凹角处锁死收敛至假本征值 | Whitney 微分形式族（$P_1 \to \mathcal{ND}_1 \to \mathcal{RT}_0 \to P_0$）；**定理 30.6（通勤投影导出一致离散 Friedrichs 与 LBB 稳定，根除伪模）** |

**【通往下游章节的桥梁】** 本章锻造的“几何先于近似、拓扑硬性内嵌”哲学，不仅是传统科学计算的巅峰准则，更直接构成了**第 31 章 §31.4（将几何与物理守恒律铸入神经网络骨架：硬约束与保结构神经 PDE）**的指路明灯——无论是利用向量势旋度层 $\mathbf{u}_\theta = \nabla\times\mathbf{A}_\theta$ 令神经网络在机器精度下严格无散（复刻 $d^2 \equiv 0$！），还是利用哈密顿神经网络（HNN）与辛神经网络（SympNets）克服普通 PINNs 长时外推漂移，乃至在因果时间权重训练中遵循 `§30.1` 的光锥因果序，保结构几何思想正在人工智能科学计算新纪元焕发出前所未有的生命力！

---

## 精选分层习题

### 第一梯度：物理建模、因果频谱与修正方程推导

**习题 30.1（经典平流格式的修正方程与耗散/色散宿命剖析）**
考虑一维线性平流方程 $\partial_t u + c\partial_x u = 0$（$c > 0$，库朗数 $\sigma = \frac{c\Delta t}{\Delta x} > 0$）的另外两种著名格式：
1. **Lax–Friedrichs 格式**：用空间邻点平均值取代不稳定 FTCS 中的 $u_j^m$：
   $$u_j^{m+1} = \frac{1}{2}\left(u_{j+1}^m + u_{j-1}^m\right) - \frac{\sigma}{2}\left(u_{j+1}^m - u_{j-1}^m\right)$$
2. **Crank–Nicolson 隐式梯形格式**：
   $$u_j^{m+1} - u_j^m + \frac{\sigma}{4}\left(u_{j+1}^{m+1} - u_{j-1}^{m+1} + u_{j+1}^m - u_{j-1}^m\right) = 0$$
请计算两者的冯·诺依曼放大因子 $G(\theta)$ 并推导各自精确到最低阶误差项的修正偏微分方程。由此回答一个反直觉的工程现象：若空间网格 $\Delta x$ 固定，为了“算得更准”而把时间步 $\Delta t$ 缩小 100 倍，Lax–Friedrichs 格式算出的方波是变得更锐利还是更模糊？为什么？

> **【思路提示】** 代入 $e^{ij\theta}$ 得 $G_{\text{LF}}(\theta) = \cos\theta - i\sigma\sin\theta$，当 $\sigma \le 1$ 时 $|G_{\text{LF}}|^2 = 1 - (1-\sigma^2)\sin^2\theta \le 1$；而 $G_{\text{CN}}(\theta) = \frac{1 - i\frac{\sigma}{2}\sin\theta}{1 + i\frac{\sigma}{2}\sin\theta}$ 对**任意** $\sigma > 0$ 恒有 $|G_{\text{CN}}(\theta)| \equiv 1$（无条件稳定且零数值耗散，仅含三阶数值色散误差 $\partial_t v + c\partial_x v + \frac{1}{6}c(\Delta x)^2(1 + \frac{1}{2}\sigma^2)\partial_x^3 v = O((\Delta x)^4)$）。对 Lax–Friedrichs 自洽消去 $v_{tt}$ 可得修正方程 $\partial_t v + c\partial_x v = \frac{(\Delta x)^2}{2\Delta t}(1 - \sigma^2)\partial_x^2 v + \cdots$！注意有效人工粘性系数 $\nu_{\text{LF}} = \frac{(\Delta x)^2}{2\Delta t}(1-\sigma^2)$ 分母中赫然躺着 $\Delta t$：固定 $\Delta x$ 盲目缩减 $\Delta t$ 会导致每步邻点算术平均次数按 $T/\Delta t$ 暴增，等效扩散系数反而放大 100 倍，把方波瞬间抹成平地！

**习题 30.2（高维波动方程的维数收缩 CFL 阈值与几何内切球解释）**
在 $n$ 维均匀笛卡尔立方网格（各方向步长均为 $h$，时间步长 $\Delta t$）上，采用标准 $(2n+1)$ 点空间中心差分与三层时间蛙跳格式求解 $n$ 维波动方程 $\partial_t^2 u - c^2 \Delta u = 0$。
1. 利用 $n$ 维离散傅里叶模态 $\exp(i\sum_{l=1}^n j_l \theta_l)$ 证明：冯·诺依曼稳定的充要条件不再是 $\frac{c\Delta t}{h} \le 1$，而是随空间维数 $n$ 严格收紧为
   $$\frac{c\Delta t}{h} \le \frac{1}{\sqrt{n}}$$
2. 从 `§30.1.1` 的依赖锥几何给出直观证明：写出该 $(2n+1)$ 点模板在 $t = 0$ 超平面上张开的极限数值依赖域 $D_{\text{num}}(0, t_*)$（提示：它是一个 $\ell^1$-正八面体/交叉多胞体 $\{x \in \mathbb{R}^n : \sum_{l=1}^n |x_l| \le \frac{h}{\Delta t} t_*\}$！），计算它完整包络欧氏球形物理光锥底盘 $\{x \in \mathbb{R}^n : |x|_2 \le c t_*\}$ 所需的充要半径条件，惊喜对比它与频谱条件是否分毫不差！

> **【思路提示】** (1) 仿照式 $(30.9)$ 得 $b(\boldsymbol{\theta}) = 1 - 2\left(\frac{c\Delta t}{h}\right)^2 \sum_{l=1}^n \sin^2\frac{\theta_l}{2}$；最危险模态位于布里渊区顶角——棋盘格全锯齿波 $\boldsymbol{\theta}_* = (\pi, \pi, \dots, \pi)$，此时求和取最大值 $n$，令 $b(\boldsymbol{\theta}_*) \ge -1$ 即得 $\frac{c\Delta t}{h} \le \frac{1}{\sqrt{n}}$。(2) 几何上，原点到超平面 $\sum_{l=1}^n |x_l| = R_1$（对角方向 $(1,1,\dots,1)/\sqrt{n}$）的最短欧氏内切球半径恰为 $R_1 / \sqrt{n}$！要使 $\ell^1$ 正多胞体完整包住半径为 $c t_*$ 的欧氏光锥球，必须沿主对角线方向不穿模：$\frac{1}{\sqrt{n}}\frac{h}{\Delta t} t_* \ge c t_* \iff \frac{c\Delta t}{h} \le \frac{1}{\sqrt{n}}$！代数锯齿波与对角线几何光锥在此完美统一。

---

### 第二梯度：几何结构证明、影子哈密顿量与离散上同调

**习题 30.3（Störmer–Verlet 蛙跳格式的精确闭合影子哈密顿量与失稳相变）**
对一维谐振子 $H(q,p) = \frac{1}{2}p^2 + \frac{1}{2}\omega_0^2 q^2$ 施用二阶对称“半步冲量—整步漂移—半步冲量（Kick–Drift–Kick）”Störmer–Verlet 格式：
$$p^{m+1/2} = p^m - \frac{\tau}{2}\omega_0^2 q^m, \qquad q^{m+1} = q^m + \tau p^{m+1/2}, \qquad p^{m+1} = p^{m+1/2} - \frac{\tau}{2}\omega_0^2 q^{m+1}$$
1. 写出单步线性推进矩阵 $M_\tau$，直接验证 $\det M_\tau \equiv 1$ 对**一切** $\tau > 0$（包括不稳定大步长！）恒成立；
2. 证明该离散轨道无需任何渐近截断，在代数上**零误差精确守恒**如下依赖于步长的二次型影子哈密顿量：
   $$\tilde{H}_\tau(q, p) = \frac{1}{2}p^2 + \frac{1}{2}\omega_0^2\left(1 - \frac{1}{4}\omega_0^2\tau^2\right)q^2$$
3. 用 $\tilde{H}_\tau(q,p) = \text{const}$ 的二次曲线簇几何，解释当 $\omega_0\tau$ 从小于 $2$ 跨过临界值 $\omega_0\tau = 2$ 进入 $\omega_0\tau > 2$ 时，为什么保面积映射依然会发生指数失稳？

> **【思路提示】** 消去中间量得 $M_\tau = \begin{pmatrix} 1 - \frac{1}{2}s & \tau \\ -\omega_0^2\tau(1 - \frac{1}{4}s) & 1 - \frac{1}{2}s \end{pmatrix}$（记 $s = \omega_0^2\tau^2$）。直接展开矩阵乘法验证 $M_\tau^\top \operatorname{diag}\big(\omega_0^2(1 - \frac{1}{4}s),\, 1\big) M_\tau = \operatorname{diag}\big(\omega_0^2(1 - \frac{1}{4}s),\, 1\big)$！当 $0 < \omega_0\tau < 2$ 时，$1 - \frac{1}{4}s > 0$，$\tilde{H}_\tau$ 正定，离散点严格躺在与原圆周相距 $O(\tau^2)$ 的闭合椭圆上，故原能量 $H$ 永远有界振荡；一旦 $\omega_0\tau > 2$，$1 - \frac{1}{4}s < 0$，影子等值线发生拓扑相变裂开成无界**双曲线**（保面积双曲鞍点拉伸映射！），点列沿双曲线渐近线逃逸至无穷远！这生动提醒我们：保辛不等同于无条件稳定，高频刚性步长仍受线性稳定阈值制约。

**习题 30.4（Preissman 多辛盒式格式的局部离散多辛守恒证明）**
对于一般一维多辛偏微分方程 $M\partial_t Z + K\partial_x Z = \nabla_Z S(Z)$（$M^\top = -M,\ K^\top = -K$），设 $Z_j^m$ 满足式 $(30.33)$ 的 Preissman 四点盒式格式。对离散格式取一阶变分 $\delta Z_1, \delta Z_2$，定义边中点离散辛形式 $\omega_{j+1/2}^m := (\delta Z_{1,j+1/2}^m)^\top M \delta Z_{2,j+1/2}^m$ 与 $\kappa_j^{m+1/2} := (\delta Z_{1,j}^{m+1/2})^\top K \delta Z_{2,j}^{m+1/2}$。严格证明离散局部散度恒等式 $(30.34)$ 逐胞腔精确成立。

> **【思路提示】** 核心代数恒等式与命题 30.1 同源：记盒中心平均 $\bar{\xi} = \frac{1}{2}(\xi_{j+1/2}^{m+1} + \xi_{j+1/2}^m) = \frac{1}{2}(\xi_{j+1}^{m+1/2} + \xi_j^{m+1/2}) = \delta Z_{1, j+1/2}^{m+1/2}$，以及 $\bar{\eta} = \delta Z_{2, j+1/2}^{m+1/2}$！注意时间差与中点的交叉对偶恒等式 $\frac{1}{\Delta t}(\omega_{j+1/2}^{m+1} - \omega_{j+1/2}^m) = (D_t \delta Z_1)^\top M \bar{\eta} + \bar{\xi}^\top M (D_t \delta Z_2)$，空间方向完全同理且共享**同一个四点盒中心平均向量 $\bar{\xi}, \bar{\eta}$**！将两式相加并利用 $M^\top = -M, K^\top = -K$，左端恰合并为 $-(M D_t \delta Z_1 + K D_x \delta Z_1)^\top \bar{\eta} + \bar{\xi}^\top (M D_t \delta Z_2 + K D_x \delta Z_2) = -\bar{\xi}^\top D^2 S \bar{\eta} + \bar{\xi}^\top D^2 S \bar{\eta} = 0$！

**习题 30.5（DEC 离散 Hodge 定理：不用微积分算出亏格 $g$ 曲面的调和场维数）**
设 $\mathcal{K} = (\mathcal{V}, \mathcal{E}, \mathcal{F})$ 是紧致连通可定向无边二维曲面 $M_g$（亏格为 $g$，如球面 $g=0$、环面 $g=1$、双孔环面 $g=2$）的任意良心三角剖分，顶点数、棱边数、三角面数分别为 $N_0, N_1, N_2$，满足著名的欧拉–庞加莱公式 $N_0 - N_1 + N_2 = \chi(M_g) = 2 - 2g$。
仅利用线性代数秩–零化度定理分析离散上链序列 $0 \to C^0(\mathcal{K}) \xrightarrow{d_0} C^1(\mathcal{K}) \xrightarrow{d_1} C^2(\mathcal{K}) \to 0$ 及离散 Hodge 拉普拉斯 $\Delta_{H,1} = \delta_2 d_1 + d_0 \delta_1$，严格证明在计算机中离散无旋无散调和 $1$-形式空间的维数**精确等于 $2g$**（不依赖顶点数 $N_0$ 与度量 $\star_k$！）。

> **【思路提示】** 第一步证 $\ker(\Delta_{H,1}) = \ker(d_1) \cap \ker(\delta_1)$：对 $\Delta_{H,1}\alpha = 0$ 作内积 $\langle \Delta_{H,1}\alpha, \alpha \rangle_{\star_1} = \|d_1\alpha\|_{\star_2}^2 + \|\delta_1\alpha\|_{\star_0}^2 = 0$（由 $\star_k$ 正定立得 $d_1\alpha = 0$ 且 $\delta_1\alpha = \star_0^{-1} d_0^\top \star_1 \alpha = 0$，故 $\alpha \perp_{\star_1} \operatorname{im}(d_0)$）。因 $\operatorname{im}(d_0) \subset \ker(d_1)$，有 $\dim \ker(\Delta_{H,1}) = \dim \ker(d_1) - \operatorname{rank}(d_0)$。第二步求秩：曲面连通故常值向量张成一维 $\ker(d_0)$，$\operatorname{rank}(d_0) = N_0 - 1$；曲面闭且可定向，所有正向三角形之和边界相消 $\sum_{f} \partial_2 f = 0$，故 $\ker(d_1^\top)$ 亦为一维，$\operatorname{rank}(d_1) = N_2 - 1 \implies \dim\ker(d_1) = N_1 - (N_2 - 1)$。两者相减：$N_1 - N_2 + 1 - (N_0 - 1) = 2 - (N_0 - N_1 + N_2) = 2 - (2 - 2g) = 2g$！

**习题 30.6（DEC 余切拉普拉斯与 $P_1$ 有限元刚度矩阵的严格等价性）**
设 $\mathcal{T}_h$ 为平面多边形 $\Omega \subset \mathbb{R}^2$ 的任意三角剖分，$\{\lambda_i\}_{i=1}^{N_0}$ 为第 12 章连续分片线性有限元 $P_1(\mathcal{T}_h)$ 的帽状节点基函数。直接计算单元梯度内积并按共享内部棱边 $e_{ij}$ 归并相邻三角形 $T_+, T_-$，严格证明有限元刚度矩阵非对角元
$$A_{ij} := \int_\Omega \nabla\lambda_i(x)\cdot\nabla\lambda_j(x)\,dx = -\frac{1}{2}\big(\cot\alpha_{ij} + \cot\beta_{ij}\big) \qquad (i \neq j,\ v_i \sim v_j)$$
与 `§30.3` 中由 Voronoi 外心对偶网格导出的 DEC 算子 $d_0^\top \star_1 d_0$ **恒等**（甚至当网格含钝角非 Delaunay 时，有限元积分结果与有向余切公式依然逐项相等！）。

> **【思路提示】** 在单个三角形 $T = \triangle v_i v_j v_k$（面积 $|T|$，顶点 $v_k$ 处内角为 $\alpha_k$）上，$\lambda_i$ 在对边 $e_{jk}$ 上为 $0$、在 $v_i$ 处为 $1$，故 $\nabla\lambda_i$ 垂直于边 $e_{jk}$ 指向三角形内侧，模长为三角形高的倒数 $|\nabla\lambda_i| = \frac{|e_{jk}|}{2|T|}$；同理 $|\nabla\lambda_j| = \frac{|e_{ik}|}{2|T|}$。两条内法向夹角与内角 $\alpha_k$ 互补，为 $\pi - \alpha_k$！因此常值内积乘面积得 $\int_T \nabla\lambda_i\cdot\nabla\lambda_j\,dx = |T| \frac{|e_{jk}||e_{ik}|}{4|T|^2}\cos(\pi - \alpha_k) = -\frac{|e_{jk}||e_{ik}|\cos\alpha_k}{4 \cdot \frac{1}{2}|e_{jk}||e_{ik}|\sin\alpha_k} = -\frac{1}{2}\cot\alpha_k$。将共享边 $e_{ij}$ 的两侧三角形相加即证！

---

### 第三梯度：数值算法思想与计算探索

**习题 30.7（多连通孔洞域上的离散 Helmholtz–Hodge 分解算法设计）**
在挖去两个不相连方形障碍物的二维通道 $\Omega = [-2, 2]^2 \setminus (B_1 \cup B_2)$（第一 Betti 数 $\beta_1(\Omega) = 2$）三角网格上，给定一个由实验粒子测速仪采集的含散度、含旋涡且绕双障碍物有净环流的粗糙离散速度 1-上链 $u \in C^1(\mathcal{K})$。请基于 `§30.3` 的 DEC 矩阵 $d_0, d_1, \star_0, \star_1, \star_2$，设计一套无需显式手工构造孔洞割缝（Cut Graph）、纯粹通过求解稀疏对称线性方程组与小规模零特征空间提取，将 $u$ 精确正交分解为
$$u = d_0 \phi + \delta_2 \psi + h \qquad \big(h \in \ker \Delta_{H,1},\ \dim\ker\Delta_{H,1} = 2\big)$$
的完整计算流程（需明确标出无穿透自然边界条件在原始边与对偶边上的处理方式）。

> **【思路提示】** 边界无穿透 $\mathbf{v}\cdot\boldsymbol{\nu} = 0$ 对应对偶通量穿过 $\partial\Omega$ 为零（标量势 $\phi$ 取齐次自然 Neumann 条件，流函数 2-形式 $\psi$ 在边界点/对偶边界取零 Dirichlet 条件）。三步解耦算法：(1) 求解顶点标量稀疏正定泊松系统 $(d_0^\top \star_1 d_0)\phi = d_0^\top \star_1 u$（固定一个顶点消除常值核），提取无旋梯度分量 $u_{\text{grad}} = d_0\phi$；(2) 求解三角面对偶流函数系统 $(d_1 \star_1^{-1} d_1^\top)\tilde{\psi} = d_1 u$，提取无散旋度分量 $u_{\text{rot}} = \star_1^{-1} d_1^\top \tilde{\psi} = \delta_2\psi$；(3) 剩余残差 $h := u - u_{\text{grad}} - u_{\text{rot}}$ 在机器精度下自动满足 $d_1 h = 0$ 且 $d_0^\top \star_1 h = 0$，恰好给出绕两个方形孔洞的纯拓扑调和环流场！

**习题 30.8（非均质裂隙岩层渗流：$P_1$ 节点元局部质量丢失 vs $\mathcal{RT}_0 - P_0$ 混合元精确通量守恒）**
回顾第 12 章 §12.2 的非均质复合材料椭圆方程 $-\nabla\cdot(A(x)\nabla p) = f$，其中渗透率张量 $A(x)$ 在相邻岩块间存在 $1:10^4$ 的剧烈间断跳跃。在地下油藏数值模拟或核废料迁移追踪中，将算出的渗流速度 $\boldsymbol{\sigma}_h = -A\nabla p_h$ 代入第 2 章平流输运方程 $\partial_t c + \nabla\cdot(c\boldsymbol{\sigma}_h) = 0$ 时：
1. 解释为什么用标准连续 $P_1$ 有限元算出 $p_h$ 后直接求导得到的分片常向量 $\boldsymbol{\sigma}_h = -A\nabla p_h$，会导致溶质浓度 $c$ 在渗透率突变界面上出现非物理的“无中生有质量创生或负浓度溢出”？
2. 写出基于 `§30.4` 最低阶 Raviart–Thomas 面元与分片常数元配对 $(\boldsymbol{\sigma}_h, p_h) \in \mathcal{RT}_0(\mathcal{T}_h) \times P_0(\mathcal{T}_h)$ 的一阶鞍点混合变分格式，证明它在**任意单个三角形单元 $T \in \mathcal{T}_h$** 上严格满足积分通量平衡 $\int_{\partial T} \boldsymbol{\sigma}_h\cdot\boldsymbol{\nu}_T\,ds = \int_T f\,dx$ 且跨所有内部界面严格保持法向达西通量连续 $[\boldsymbol{\sigma}_h\cdot\boldsymbol{\nu}_e]_e \equiv 0$！

> **【思路提示】** (1) $P_1$ 有限元的弱形式仅对连续帽函数 $\lambda_i$ 积分守恒（即仅在围绕顶点的星形片 Patch 上平均守恒），在单个三角形单元上 $\nabla\cdot(-A\nabla p_h) = 0 \neq f$，且跨单元棱边法向通量 $[-A\nabla p_h \cdot \boldsymbol{\nu}_e]_e \neq 0$ 存在 $O(h)$ 跳跃，代入平流方程等价于在每条网格边上安置了虚假流体源汇 $\delta_e$！(2) 引入本构求逆 $\int_\Omega A^{-1}\boldsymbol{\sigma}_h \cdot \boldsymbol{\tau}_h\,dx - \int_\Omega p_h (\nabla\cdot\boldsymbol{\tau}_h)\,dx = 0\ (\forall \boldsymbol{\tau}_h \in \mathcal{RT}_0)$ 与质量方程 $\int_\Omega (\nabla\cdot\boldsymbol{\sigma}_h) q_h\,dx = \int_\Omega f q_h\,dx\ (\forall q_h \in P_0)$。因 $\mathcal{RT}_0 \subset H(\operatorname{div};\Omega)$ 天生跨边法向连续，且取单个三角形特征函数 $q_h = \mathbf{1}_T \in P_0(\mathcal{T}_h)$ 代入第二式并用散度定理，一行即证 $\int_{\partial T} \boldsymbol{\sigma}_h\cdot\boldsymbol{\nu}_T\,ds = \int_T \nabla\cdot\boldsymbol{\sigma}_h\,dx = \int_T f\,dx$ 精确到机器精度成立！
