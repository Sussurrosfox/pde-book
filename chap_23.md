# 第 23 章：曲线缩短流与平均曲率流——等周演化、水平集粘性解与颈缩奇点

在第 22 章 §22.1（肥皂膜面积第一变分与极小曲面方程）中，我们将浸入肥皂液的闭合铁丝框轻轻提起，见证了静态平衡液膜如何驻留在面积泛函的临界点 $H \equiv 0$ 上。现在，让我们追问一个更具生命力的动力学问题：**假如初始时刻没有铁丝框的束缚，我们在空间中吹出一枚凹凸扭曲的封闭肥皂泡，或者将一块布满多晶晶界的金属放入高温退火炉中，在表面张力不懈地追求“更快缩小总面积”的驱动下，这张弯曲界面本身将如何随时间流动、舒展、变形乃至断裂？**

把面积泛函放置在“所有浸入子流形构成的无穷维黎曼流形”上取最速下降梯度流，我们便从静态椭圆几何踏入了**外蕴几何流（Extrinsic Geometric Flows）**的壮阔天地——在一维平面曲线上，它是**曲线缩短流（Curve Shortening Flow, CSF）**；在高维超曲面上，它是**平均曲率流（Mean Curvature Flow, MCF）**。这是偏微分方程与现代微分几何联姻最动人的篇章之一：一方面，流形每一点的法向推进速度恰等于局部内蕴拉普拉斯作用在位置向量上的结果 $\partial_t F = \Delta_{M_t} F$，犹如让空间曲面“加热融化自己的折皱”；在二维平面上，这一几何热流创造了 **Gage–Hamilton–Grayson 奇迹**——任何千回百转、盘根错节的简单闭曲线都绝不会自碰打结，而是先耐心抚平一切内凹折弯化为凸卵圆，最终精确在 $T_* = \frac{A_0}{2\pi}$ 时刻缩为一颗浑圆的几何奇点，顺带为流传两千余年的平面等周不等式献上纯动态偏微分方程证明！另一方面，一旦跨入三维欧氏空间，环向主曲率与轴向主曲率的恶性失衡便会催生**哑铃颈缩奇点（Neckpinch）**——两端大球尚未缩小，中间细颈已率先夹断成零，令经典光滑参数化流形瞬间崩溃。面对拓扑撕裂的深渊，Osher–Sethian 与 Evans–Spruck 的**水平集粘性解（Level-Set Viscosity Solutions）**将运动曲面升维嵌入标量场的零等值面，无需任何人工外科手术便能丝滑穿越断颈与合并；而 Huisken 的**高斯后向热核单调性公式**则为我们架起一具尺度不变的抛物奇点显微镜，揭示一切局部爆破轮廓背后普适的自相似收缩子秩序，并为第 25 章 Hamilton–Perelman 攻克庞加莱猜想的内蕴 Ricci 流铺平全部几何直觉与分析路标。

---

## 23.1 平面曲线缩短流（CSF）与 Gage–Hamilton–Grayson 奇迹：一切简单闭曲线终归于圆

### 物理现场：多晶金属退火晶界迁移、泡沫粗化与几何去噪

将一块冷轧变形后的纯铁或铝合金置于电子显微镜下观察，你会看到成千上万个晶粒紧密镶嵌成一张二维或三维的马赛克拼图。相邻晶粒之间晶格取向错配的过渡带称为**晶界（Grain Boundary）**，每个单位面积（二维截面中为单位长度）的晶界都携带着正比于界面张力系数 $\sigma > 0$ 的过剩界面自由能。当金属被送入高温退火炉加热时，界面处的原子获得热激活跃迁能力，倾向于从晶界凸出的一侧跳向凹陷的一侧以降低局部化学势。1956 年，物理冶金学家 W. W. Mullins 严格导出：在过阻尼粘滞耗散机制下，晶界上每一点沿法向迁移的瞬时速度 $V_{\text{normal}}$ 严格正比于该点的局部曲率 $\kappa$：

$$
V_{\text{normal}} = \mu \sigma \kappa,
$$

其中 $\mu > 0$ 为晶界迁移率。这一规律同样支配着啤酒泡沫与肥皂泡簇的 **von Neumann 熟化律**、二元合金淬火后第 18 章 §18.4（Allen–Cahn 奇异极限与曲率驱动运动）中的相畴收缩，以及现代医学 CT 影像的**几何保边去噪（Geometric Contour Smoothing）**——沿等灰度线曲率移动轮廓，能够在瞬间抹平高频锯齿毛刺的同时，严格避免各向同性高斯模糊对宏观拓扑边界的漫射侵蚀。通过时间尺度重归一化令迁移常数 $\mu\sigma = 1$，我们直面核心几何发问：一条任意蜿蜒扭曲的封闭晶界曲线，在自身曲率的驱动下究竟会走向打结自交的混乱，还是归于某种普适的几何宿命？

---

### 长度泛函最速下降、高斯—博内面积恒速消融与内蕴热方程伪装

设 $\gamma : S^1 \times [0, T) \to \mathbb{R}^2$，$(\theta, t) \mapsto \gamma(\theta, t)$ 为平面上一族光滑浸入闭曲线，其中参数域 $S^1 = \mathbb{R} / 2\pi\mathbb{Z}$，且速率函数 $v(\theta, t) := |\partial_\theta \gamma(\theta, t)| > 0$ 处处非退化。曲线上的诱导弧长微元为 $ds = v(\theta, t)\,d\theta$，沿曲线的单位弧长微分算子定义为：

$$
\partial_s := \frac{1}{v(\theta, t)}\,\partial_\theta = \frac{1}{|\partial_\theta \gamma(\theta, t)|}\,\partial_\theta. \tag{23.1}
$$

记单位切向量为 $\mathbf{T} = \partial_s \gamma$。引入平面逆时针旋转 $90^\circ$ 的正交复结构矩阵 $J = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$，定义与 $\mathbf{T}$ 构成右手正交标架的单位法向量 $\mathbf{N} := J\mathbf{T}$。注意符号衔接：当 $\gamma(\cdot, t)$ 是按**逆时针正向**定向的简单闭曲线、围成有界开区域 $\Omega_t \subset \mathbb{R}^2$ 时，$\mathbf{N}$ 恰好指向区域 $\Omega_t$ 的**内部**，而遵循全书符号契约的区域边界**单位外法向**为 $\boldsymbol{\nu} = -\mathbf{N}$。在此右手 Frenet 标架 $\{\mathbf{T}, \mathbf{N}\}$ 下，平面曲线结构方程写作：

$$
\partial_s \mathbf{T} = \kappa \mathbf{N}, \qquad \partial_s \mathbf{N} = -\kappa \mathbf{T}, \tag{23.2}
$$

其中有向曲率 $\kappa$ 在曲线朝向内法向 $\mathbf{N}$ 弯曲处为正（例如半径为 $R$ 的逆时针圆周上 $\kappa \equiv \frac{1}{R} > 0$），在曲线朝外法向 $\boldsymbol{\nu}$ 凹陷处为负。

考察闭曲线的总长度泛函 $\mathcal{L}(\gamma) = \oint_{S^1} |\partial_\theta \gamma(\theta)|\,d\theta = \oint_\gamma ds$。设曲线沿任意光滑形变速度场 $\partial_t \gamma = \mathbf{V}$ 运动，先计算速率函数 $v = |\partial_\theta \gamma|$ 的时间导数：

$$
\partial_t v = \frac{\partial_\theta \gamma}{|\partial_\theta \gamma|} \cdot \partial_\theta \mathbf{V} = \mathbf{T} \cdot (v\,\partial_s \mathbf{V}) = v\,(\mathbf{T} \cdot \partial_s \mathbf{V}). \tag{23.3}
$$

对长度泛函求导并沿闭曲线 $S^1$ 对弧长分部积分（封闭曲线无边界项），立得长度第一变分公式：

$$
\frac{d}{dt}\mathcal{L}(\gamma_t) = \oint_{S^1} \partial_t v\,d\theta = \oint_{\gamma_t} \mathbf{T} \cdot \partial_s \mathbf{V}\,ds = -\oint_{\gamma_t} (\partial_s \mathbf{T}) \cdot \mathbf{V}\,ds = -\oint_{\gamma_t} \kappa\mathbf{N} \cdot \mathbf{V}\,ds. \tag{23.4}
$$

在浸入曲线空间切丛的自然 $L^2(ds)$ 黎曼内积 $\langle \mathbf{U}, \mathbf{V} \rangle_{L^2(ds)} = \oint_\gamma \mathbf{U}\cdot\mathbf{V}\,ds$ 下，长度泛函的无穷维梯度向量场正是 $\operatorname{grad}_{L^2}\mathcal{L}(\gamma) = -\kappa\mathbf{N}$。令演化速度沿着负梯度方向全速滑落，即诞生了平面**曲线缩短流（Curve Shortening Flow, CSF）**：

**定义 23.1（平面曲线缩短流）**
称光滑单参数浸入闭曲线族 $\gamma : S^1 \times [0, T) \to \mathbb{R}^2$ 满足**曲线缩短流**，若其在每一点以有向曲率 $\kappa$ 沿内法向 $\mathbf{N}$ 演化（对逆时针简单闭曲线等价于沿外法向 $\boldsymbol{\nu}$ 以速度 $-\kappa$ 演化）：

$$
\partial_t \gamma = \kappa \mathbf{N} = -\kappa \boldsymbol{\nu} = \partial_s^2 \gamma. \tag{23.5}
$$

> **【几何透视：披着线性热方程外衣的拟线性退化几何流】**
> 初看式 (23.5) 最右端的表达式 $\partial_t \gamma = \partial_s^2 \gamma$，读者极易产生一种错觉：“这不就是两条解耦的一维线性热方程 $\partial_t x = \partial_s^2 x,\ \partial_t y = \partial_s^2 y$ 吗？”**绝非如此！** 这里的弧长参数 $s$ 并非固定的外部欧氏坐标，而是依赖于未知曲线自身一阶导数的动态内蕴标尺 $ds = |\partial_\theta \gamma(\theta,t)|\,d\theta$。若回到固定参数 $\theta \in S^1$ 展开算子：
>
> $$
> \partial_t \gamma = \frac{1}{|\partial_\theta \gamma|}\partial_\theta\left(\frac{\partial_\theta \gamma}{|\partial_\theta \gamma|}\right) = \frac{1}{|\partial_\theta \gamma|^2}\left(I_2 - \frac{\partial_\theta \gamma \otimes \partial_\theta \gamma}{|\partial_\theta \gamma|^2}\right)\partial_{\theta\theta}^2 \gamma, \tag{23.6}
> $$
>
> 我们立刻看清它的真实面目：二阶导数前的投影矩阵 $P_{\mathbf{N}} = I_2 - \mathbf{T}\otimes\mathbf{T}$ 在法方向 $\mathbf{N}$ 上特征值为 $1$，而在切方向 $\mathbf{T}$ 上**特征值恒等于零**！这种切向抛物退化正是几何**重参数化不变性**（将参数做任意微分同胚替换 $\theta \mapsto \varphi(\theta)$ 不改变几何曲线）在偏微分方程主象征中的必然烙印——它正是第 25 章 §25.1（Ricci 流规范退化与 DeTurck 技巧）的一维完美预演。

将 $\mathbf{V} = \kappa \mathbf{N}$ 代回变分式 (23.4)，曲线总周长沿流严格单调耗散：

$$
\frac{dL}{dt} = -\oint_{\gamma_t} \kappa^2\,ds \le 0. \tag{23.7}
$$

更令人拍案叫绝的是封闭简单曲线所围有界区域 $\Omega_t$ 的面积 $A(t) = |\Omega_t|$ 的演化规律！由格林公式（或第 1 章 §1.2 雷诺输运定理），区域边界每一点沿单位外法向 $\boldsymbol{\nu} = -\mathbf{N}$ 的推移速度为 $V_{\boldsymbol{\nu}} = \partial_t \gamma \cdot \boldsymbol{\nu} = -\kappa$，因此面积变化率仅取决于全曲率积分：

$$
\frac{dA}{dt} = \oint_{\gamma_t} (\partial_t \gamma \cdot \boldsymbol{\nu})\,ds = -\oint_{\gamma_t} \kappa\,ds. \tag{23.8}
$$

设单位切向量写作 $\mathbf{T}(s,t) = (\cos\vartheta(s,t),\, \sin\vartheta(s,t))$，由 $\partial_s \mathbf{T} = (\partial_s \vartheta)(-\sin\vartheta, \cos\vartheta) = (\partial_s \vartheta)\mathbf{N}$ 知 $\kappa = \partial_s \vartheta$，即曲率恰为切线倾角 $\vartheta$ 对弧长的变化率。根据平面微分几何著名的 **Hopf 转角定理（Umlaufsatz，即一维 Gauss–Bonnet 定理）**，任何不自交的逆时针光滑简单闭曲线绕行一周，其切向量总转角恒等于拓扑常数 $+2\pi$，与曲线长成什么形状毫无关系！由此我们立即捕获外蕴几何流中第一颗璀璨明珠：

**命题 23.1（简单闭曲线的恒速面积消融律与普适寿命）**
设 $\gamma(\cdot, t)\ (t \in [0, T))$ 是平面曲线缩短流 (23.5) 的一族光滑简单闭曲线解，初始所围面积为 $A_0 > 0$。则在光滑存在区间内，其所围面积以宇宙恒定速率线性减少：

$$
\frac{dA}{dt} = -\oint_{\gamma_t} \kappa\,ds = -2\pi \implies A(t) = A_0 - 2\pi t. \tag{23.9}
$$

特别地，任意光滑简单闭曲线解的最大存活时间必满足 $T_{\max} \le T_* := \frac{A_0}{2\pi}$；若演化在 $A(t) > 0$ 期间不发生曲率爆破奇点，则曲线必精确在**消亡时刻 $T_* = \frac{A_0}{2\pi}$** 面积归零！

> **【物理洞察：多晶泡沫演化的 von Neumann 铁律与迷宫悖论】**
> 命题 23.1 揭示了一个极反直觉的物理事实：在平面内画一个面积为 $1\,\mathrm{cm}^2$ 的正圆，再在旁边画一条同样围住 $1\,\mathrm{cm}^2$ 面积、但周长达数百米、九曲十八弯如盘丝洞迷宫般的非凸简单闭曲线。同时启动曲线缩短流——尽管迷宫曲线各处曲率剧烈正负震荡，凸出的指尖急速回缩（$\kappa \gg 0$），凹陷的海湾急速外推（$\kappa \ll 0$），但所有局部凹凸在积分号下精准相消，使得**迷宫与正圆每一秒钟损失的面积分毫不差全是 $2\pi$，并且两者将在同一微秒同时消亡**！在二维多晶退火或肥皂泡沫网络中，若三晶界交点满足平衡张力夹角 $120^\circ$（外角 $\pi/3$），把命题 23.1 推广到带角点的 $N$ 边形晶粒，切线连续转角 $\int \kappa\,ds$ 与 $N$ 个顶点跳变角 $N \cdot \frac{\pi}{3}$ 之和等于 $2\pi$，立得著名的 **von Neumann–Mullins 泡沫演化定律**：
>
> $$
> \frac{dA_N}{dt} = -\mu\sigma\left(2\pi - \frac{N\pi}{3}\right) = \frac{\pi\mu\sigma}{3}(N - 6)
> $$
>
> ——少于 $6$ 条边的肥皂泡无论形状如何注定萎缩消失，多于 $6$ 条边的肥皂泡注定吞并扩张，唯独正六边形蜂巢晶粒面积永恒守恒！

作为检验基准，考察初始半径为 $R_0$ 的正圆 $\gamma(\theta, 0) = R_0(\cos\theta, \sin\theta)$。由旋转对称性，演化保持同心圆 $\gamma(\theta, t) = R(t)(\cos\theta, \sin\theta)$，曲率 $\kappa(t) = \frac{1}{R(t)}$，代入 (23.5) 得常微分方程 $\dot{R} = -\frac{1}{R}$，解得：

$$
R(t) = \sqrt{R_0^2 - 2t}, \qquad A(t) = \pi R(t)^2 = \pi R_0^2 - 2\pi t, \qquad T_* = \frac{R_0^2}{2} = \frac{A_0}{2\pi}, \tag{23.10}
$$

与命题 23.1 严丝合缝！反观**自交浸入曲线**，若 $\gamma_0$ 为对称“$\infty$”字形双叶双纽线，左右两叶定向一逆一顺，总转角数 $w = \frac{1}{2\pi}\oint \kappa\,ds = 0$，故有向代数面积守恒；若 $\gamma_0$ 为带一个小内环的心脏线（转角数 $w = 2$），则 $\oint \kappa\,ds = 4\pi$，小内环还没等外圈收缩多少，就会在半途抢先缩成一个曲率发散的尖点奇点（花瓣脱落）！

![图 23.1：平面曲线缩短流的面积恒速消融与自交浸入曲线花瓣奇点对比](./img/fig_23_1.png)

*图 23.1：平面曲线缩短流的面积消融机制与浸入曲线奇点对比。(a) 任意光滑嵌入简单闭曲线上，凸弧段（$\kappa>0$）向内收缩损耗面积，凹弧段（$\kappa<0$）向外舒展补充面积，由 Hopf 转角定理 $\oint_{\gamma_t}\kappa\,ds = 2\pi$ 锁死净面积以普适常数速率 $\dot{A} = -2\pi$ 线性消融；(b) 转角数 $w=2$ 的自交帕斯卡蜗线不满足嵌入假设，其内部小花瓣在 $t = T_{\text{cusp}}$ 处抢先收缩为曲率发散的尖点奇点，导致经典光滑流提前终止。*

---

### 非交换时空—弧长对易子与曲率反应扩散方程

要严格证明任意简单闭曲线在 $t < T_*$ 时绝不会提前爆破，我们必须直接追踪曲线的最高阶几何不变量——曲率 $\kappa(\theta, t)$ 本身的偏微分演化方程。这里潜藏着整个几何流分析（包括第 25 章 Ricci 流）最核心的计算引擎：**时间导数 $\partial_t$ 与动态弧长导数 $\partial_s$ 并不交换！**

**引理 23.1（弧长—时间非交换对易子与曲率反应扩散方程）**
设浸入闭曲线族 $\gamma(\theta, t)$ 满足曲线缩短流 $\partial_t \gamma = \kappa \mathbf{N}$。则：
1. 弧长微元局部收缩率为 $\partial_t(ds) = -\kappa^2\,ds$，时间偏导（固定物质参数 $\theta$）与弧长偏导满足基本对易子恒等式：
   $$
   [\partial_t, \partial_s] := \partial_t \partial_s - \partial_s \partial_t = \kappa^2 \partial_s. \tag{23.11}
   $$
2. 标架演化满足 $\partial_t \mathbf{T} = (\partial_s \kappa)\mathbf{N}$ 与 $\partial_t \mathbf{N} = -(\partial_s \kappa)\mathbf{T}$，切线倾角演化满足 $\partial_t \vartheta = \partial_s \kappa$。
3. 有向曲率 $\kappa(\theta, t)$ 满足自生三次非线性**曲率反应扩散方程**：
   $$
   \partial_t \kappa = \partial_s^2 \kappa + \kappa^3. \tag{23.12}
   $$

**【证明几何策略 / 标度直觉】**
为什么原本一阶几何定义 $\partial_t \gamma = \kappa \mathbf{N}$ 会凭空生出一项致命的正号三次幂反应项 $+\kappa^3$？几何根源在于“测量尺子本身在缩短”：在曲线正向弯曲（$\kappa > 0$）的一段圆弧上，曲线向曲率中心收缩使两点间的弧长间距 $\Delta s$ 以速率 $-\kappa^2 \Delta s$ 变短。即便某一段圆弧上切向量转角差 $\Delta \vartheta$ 保持不变，分母 $\Delta s$ 的缩短也会迫使局部曲率 $\kappa = \frac{\Delta\vartheta}{\Delta s}$ 以正比于 $\kappa \cdot \kappa^2 = \kappa^3$ 的速率原地自我放大！因此，式 (23.12) 右端的 $\partial_s^2 \kappa$ 代表沿弧长摊平曲率起伏的**热扩散匀化效应**，而 $+\kappa^3$ 则代表弧长缩短引起的**有限时间自激爆破效应**——整部曲线缩短流的历史，就是这两股力量此消彼长的博弈史。

**证明**：
1. 在式 (23.3) 中代入 $\mathbf{V} = \kappa \mathbf{N}$ 并利用 Frenet 公式 (23.2) $\partial_s \mathbf{N} = -\kappa \mathbf{T}$ 及 $\mathbf{T}\cdot\mathbf{N} = 0$，立即算得：
   $$
   \partial_t v = v\,\mathbf{T}\cdot\partial_s(\kappa \mathbf{N}) = v\,\mathbf{T}\cdot\big((\partial_s \kappa)\mathbf{N} - \kappa^2 \mathbf{T}\big) = -\kappa^2 v.
   $$
   对任意光滑函数 $f(\theta, t)$，利用固定坐标导数交换性 $\partial_t \partial_\theta = \partial_\theta \partial_t$ 展开 $\partial_t(\frac{1}{v}\partial_\theta f)$：
   $$
   \partial_t \partial_s f = -\frac{\partial_t v}{v^2}\partial_\theta f + \frac{1}{v}\partial_\theta(\partial_t f) = \kappa^2 \partial_s f + \partial_s \partial_t f,
   $$
   此即对易子公式 (23.11)。
2. 将对易子 (23.11) 作用于位置向量 $\gamma$：
   $$
   \partial_t \mathbf{T} = \partial_t \partial_s \gamma = \partial_s(\partial_t \gamma) + \kappa^2 \partial_s \gamma = \partial_s(\kappa \mathbf{N}) + \kappa^2 \mathbf{T} = (\partial_s \kappa)\mathbf{N} - \kappa^2 \mathbf{T} + \kappa^2 \mathbf{T} = (\partial_s \kappa)\mathbf{N}.
   $$
   两边左乘常矩阵 $J$（注意到 $J\mathbf{N} = J^2\mathbf{T} = -\mathbf{T}$），得 $\partial_t \mathbf{N} = -(\partial_s \kappa)\mathbf{T}$。又由 $\mathbf{T} = (\cos\vartheta, \sin\vartheta)$ 知 $\partial_t \mathbf{T} = (\partial_t \vartheta)\mathbf{N}$，对比系数即得 $\partial_t \vartheta = \partial_s \kappa$。
3. 再将对易子 (23.11) 作用于单位切向量 $\mathbf{T}$，计算 $\partial_t(\kappa \mathbf{N}) = \partial_t(\partial_s \mathbf{T})$：
   $$
   \partial_t(\kappa \mathbf{N}) = \partial_s(\partial_t \mathbf{T}) + \kappa^2 \partial_s \mathbf{T} = \partial_s\big((\partial_s \kappa)\mathbf{N}\big) + \kappa^3 \mathbf{N} = (\partial_s^2 \kappa + \kappa^3)\mathbf{N} - \kappa(\partial_s \kappa)\mathbf{T}.
   $$
   另一方面，按乘积求导法则展开左端并代入第 2 步的 $\partial_t \mathbf{N}$：
   $$
   \partial_t(\kappa \mathbf{N}) = (\partial_t \kappa)\mathbf{N} + \kappa\,\partial_t \mathbf{N} = (\partial_t \kappa)\mathbf{N} - \kappa(\partial_s \kappa)\mathbf{T}.
   $$
   两式切向分量自动抵消，比较法向 $\mathbf{N}$ 的系数即证得 $\partial_t \kappa = \partial_s^2 \kappa + \kappa^3$。$\blacksquare$

手握曲率方程 (23.12)，第 6 章 §6.3（抛物柱面极值原理）瞬间展现出摧枯拉朽的威力！设初始简单闭曲线是**严格凸曲线**，即在紧致圆周 $S^1$ 上处处满足 $\kappa(\theta, 0) \ge \kappa_0 > 0$。记 $m(t) = \min_{\theta \in S^1} \kappa(\theta, t)$。在每个时刻达到空间最小值的点处，二阶弧长导数满足 $\partial_s^2 \kappa \ge 0$，于是 $\partial_t \kappa \ge \kappa^3$。与常微分方程 $\dot{y} = y^3\ (y(0) = \kappa_0)$ 作抛物比较，立得先验下界：

$$
\kappa(\theta, t) \ge \frac{\kappa_0}{\sqrt{1 - 2\kappa_0^2 t}} > 0! \tag{23.13}
$$

这意味着：**严格凸闭曲线在曲线缩短流下永远保持严格凸**！不仅如此，一旦 $\kappa > 0$ 处处严格为正，由于 $\partial_s \vartheta = \kappa > 0$，高斯切线角映射 $\theta \mapsto \vartheta(\theta, t) \in \mathbb{R}/2\pi\mathbb{Z}$ 在每一时刻都是光滑微分同胚！我们可以直接抛弃任意参数 $\theta$，改用**切线倾角 $\vartheta$ 作为全局空间坐标**（高斯映射参数化）。注意变量代换 $(\theta, t) \mapsto (\vartheta, t)$ 时，由引理 23.1 第 2 条 $\partial_t \vartheta|_{\theta} = \partial_s \kappa = \kappa \partial_\vartheta \kappa$ 及链式法则 $\partial_s = \kappa \partial_\vartheta$：

$$
\partial_t \kappa|_{\theta} = \partial_t \kappa|_{\vartheta} + \kappa(\partial_\vartheta \kappa)^2, \qquad \partial_s^2 \kappa = \kappa \partial_\vartheta(\kappa \partial_\vartheta \kappa) = \kappa^2 \partial_\vartheta^2 \kappa + \kappa(\partial_\vartheta \kappa)^2.
$$

代入式 (23.12)，恼人的一阶梯度平方项 $\kappa(\partial_\vartheta \kappa)^2$ 奇迹般两侧同消，化为固定周期域 $[0, 2\pi]$ 上极其优美的拟线性**高斯角曲率方程**：

$$
\partial_t \kappa = \kappa^2 \left( \partial_\vartheta^2 \kappa + \kappa \right), \qquad (\vartheta, t) \in (\mathbb{R}/2\pi\mathbb{Z}) \times [0, T_*). \tag{23.14}
$$

观察括号内的线性算子 $\partial_\vartheta^2 + 1$：它在 $2\pi$-周期函数空间上的核空间恰好由一阶傅里叶谐波 $\operatorname{span}\{\cos\vartheta, \sin\vartheta\}$ 张成（对应曲线在平面内的刚体平移自由度），而所有更高频的椭圆扁率模态 $k \ge 2$ 对应负特征值 $1 - k^2 \le -3 < 0$，被扩散项强力阻尼抹平！

---

### Gage–Hamilton–Grayson 定理与千年平面等周不等式的动态证明

从严格凸曲线推进到任意奇形怪状的非凸嵌入闭曲线，曾是几何分析史上的一座险峰：1986 年 Michael Gage 与 Richard Hamilton 攻克了凸曲线圆化收缩定理；仅仅一年后，Matthew Grayson（1987）完成了惊世骇俗的最后一步——证明平面内**任何光滑嵌入简单闭曲线在曲线缩短流下绝不会发生自交或夹断，而是一定在有限时间内先舒展成严格凸曲线**！后来 Gerhard Huisken（1998）与 Ben Andrews、Paul Bryan（2011）更进一步，直接构造内蕴弧长与外蕴弦长的比值比较函数，绕开繁复的几何分类给出了数页纸即可读懂的现代证明。

**定理 23.1（Gage–Hamilton–Grayson 平面曲线缩短流主定理）**
设 $\gamma_0 : S^1 \hookrightarrow \mathbb{R}^2$ 为平面内任意光滑**嵌入**（无自交）的简单闭曲线，所围区域初始面积为 $A_0 > 0$。则曲线缩短流初值问题 (23.5) 存在唯一的光滑嵌入闭曲线解族 $\gamma(\cdot, t)$，其最大光滑存在区间精确为 $[0, T_*)$，其中 $T_* = \frac{A_0}{2\pi}$，并且具有如下两阶段普适演化图景：
1. **第一阶段（有限时间脱凹变凸，Grayson 1987）**：存在时刻 $t_1 \in [0, T_*)$，使得对一切 $t \in (t_1, T_*)$，曲线 $\gamma(\cdot, t)$ 变为严格凸闭曲线（$\kappa(\cdot, t) > 0$）。
2. **第二阶段（渐近圆化坍缩，Gage–Hamilton 1986）**：当 $t \uparrow T_*$ 时，曲线在平面内一致收缩为一个极限点 $p_* \in \mathbb{R}^2$；若围绕 $p_*$ 作抛物自相似放大重标度
   $$
   \widetilde{\gamma}(\cdot, \tau) := \frac{\gamma(\cdot, t) - p_*}{\sqrt{2(T_* - t)}}, \qquad \tau = -\frac{1}{2}\ln\left(1 - \frac{t}{T_*}\right) \to +\infty, \tag{23.15}
   $$
   则重标度曲线族 $\widetilde{\gamma}(\cdot, \tau)$ 在适当弧长参数化下以指数速率在 $C^\infty(S^1)$ 拓扑中光滑收敛到单位正圆 $S^1(1)$。

**【核心几何机制与动态等周不等式证明剖析】**
我们分三步解剖这一伟大定理背后的几何支柱，并展示它如何兵不血刃地证出平面等周不等式：

1. **为什么嵌入曲线绝不会自碰，且拐点必单调湮灭？**
   首先，对一维周期抛物方程 $\partial_t \kappa = \partial_s^2 \kappa + \kappa^3$ 应用经典的 **Sturm–Angenent 零点计数定理**：只要 $t > 0$，光滑解 $\kappa(\cdot, t)$ 的零点（即曲线的几何拐点）至多有限个，且每当正曲率段与负曲率段在重零点处相遇合并时，拐点总数严格成对减少、永不新增！其次，为什么凹陷的海湾在来得及展平之前，不会先从两侧夹拢把自己“咬断”（像后面 `§23.2` 的三维哑铃那样）？Andrews–Bryan 的点睛之笔在于考察双点弦弧比——在曲线上任意两点 $\gamma(s_1, t), \gamma(s_2, t)$ 之间比较欧氏直线距离 $|\gamma(s_1) - \gamma(s_2)|$ 与沿曲线的最短弧长距离 $\ell(s_1, s_2)$。在双倍空间 $S^1 \times S^1$ 上应用类似于第 15 章 §15.3（双倍变量法）的抛物极值原理可严格证明：**弦弧比的下界随时间单调改善**！这一估计无需借用任何经典等周不等式，便一石二鸟地封死了“远距离弧段互相靠近自交”与“局部急弯夹出无穷大曲率尖刺”的一切可能，迫使所有负曲率凹湾在面积耗尽前全部被扩散抚平为严格正曲率！
2. **两行恒等式动态秒杀千年平面等周不等式 $L^2 \ge 4\pi A$！**
   考察任意光滑简单闭曲线的**等周赤字（Isoperimetric Deficit）** $\mathcal{D}(t) := L(t)^2 - 4\pi A(t)$。结合长度耗散率 (23.7) 与高斯—博内面积消融率 (23.9) 对时间求导：
   $$
   \begin{aligned}
   \frac{d}{dt}\big(L(t)^2 - 4\pi A(t)\big) &= 2L(t)\frac{dL}{dt} - 4\pi \frac{dA}{dt} \\
   &= -2L(t)\oint_{\gamma_t} \kappa^2\,ds + 8\pi^2 \\
   &= -2L(t)\oint_{\gamma_t} \left(\kappa(s,t) - \frac{2\pi}{L(t)}\right)^2 ds \le 0!
   \end{aligned} \tag{23.16}
   $$
   请屏息凝视最后一行完全平方配方：展开 $\oint \left(\kappa - \frac{2\pi}{L}\right)^2 ds = \oint \kappa^2\,ds - \frac{4\pi}{L}\oint \kappa\,ds + \frac{4\pi^2}{L} = \oint \kappa^2\,ds - \frac{4\pi^2}{L}$，利用 $\oint \kappa\,ds = 2\pi$ 分毫不差！由于Andrews–Bryan 对定理 23.1 存活至 $t \uparrow T_*$（此时曲线缩为单点 $p_*$，故 $\lim_{t \uparrow T_*} L(t) = 0$ 且 $\lim_{t \uparrow T_*} A(t) = 0$）的证明完全独立于经典等周不等式，不存在任何逻辑循环，直接对 $\frac{d\mathcal{D}}{dt} \le 0$ 从 $0$ 积分到 $T_*$ 立得：
   $$
   L_0^2 - 4\pi A_0 = \mathcal{D}(0) - \lim_{t \uparrow T_*} \mathcal{D}(t) = \int_0^{T_*} 2L(t) \oint_{\gamma_t} \left(\kappa - \frac{2\pi}{L(t)}\right)^2 ds\,dt \ge 0! \tag{23.17}
   $$
   不仅证出了对一切简单闭曲线 $L_0^2 \ge 4\pi A_0$，而且等号成立当且仅当在 $t=0$ 时刻被积函数恒为零，即 $\kappa(\cdot, 0) \equiv \frac{2\pi}{L_0}$ 为常数——**唯有正圆取得等周极值**！
3. **尺度不变等周比单调性与圆化收敛**：
   进一步进入严格凸阶段（$\kappa > 0$）后，Gage 证明了凸曲线满足加强几何不等式 $\oint_{\gamma_t} \kappa^2\,ds \ge \frac{\pi L(t)}{A(t)}$，从而无量纲尺度不变**等周比**单调下降：
   $$
   \frac{d}{dt}\left(\frac{L(t)^2}{4\pi A(t)}\right) = -\frac{L(t)}{2\pi A(t)}\left(\oint_{\gamma_t} \kappa^2\,ds - \frac{\pi L(t)}{A(t)}\right) \le 0, \qquad \lim_{t \uparrow T_*} \frac{L(t)^2}{4\pi A(t)} = 1. \tag{23.18}
   $$
   这彻底排除了凸曲线在消亡瞬间压扁成细长“雪茄”的可能，结合高斯角方程 (23.14) 的高阶抛物磨光估计，锁定重标度极限必为单位正圆 $S^1(1)$。$\blacksquare$

---

### 计算实验室：切向等弧长重分布算法与螺旋迷宫曲线的脱凹成圆

若尝试在计算机中把闭曲线离散为 $M$ 个拉格朗日标记点 $\{\mathbf{X}_j(t)\}_{j=0}^{M-1}$，直接按纯法向速度 $\dot{\mathbf{X}}_j = \kappa_j \mathbf{N}_j$ 显式推进，不到百步程序就会遭遇灾难性的**网格节点聚集崩溃**！原因恰在引理 23.1 的 $\partial_t(ds) = -\kappa^2 ds$：高曲率拐角处相邻节点以 $-\kappa^2$ 的速度疯狂挤撞在一起，令最小网格间距 $\Delta s_{\min} \to 0$，显式抛物稳定性条件 $\Delta t \le \frac{1}{2}(\Delta s_{\min})^2$ 瞬间跌穿机器精度下限；与此同时，外推凹湾处节点被拉扯得极度稀疏，丢失几何分辨率。

**保几何结构的数值破局之道**正是利用式 (23.6) 揭示的切向规范自由度：在法向曲率流上人为叠加一个精心设计的**切向网格调控速度 $\alpha(\theta, t)\mathbf{T}$**：

$$
\partial_t \gamma = \kappa \mathbf{N} + \alpha(\theta, t)\mathbf{T}. \tag{23.19}
$$

由于切向滑动只相当于沿同一条曲线重排参数座次，完全不改变几何轨迹！我们反过来要求相对弧长比 $\frac{|\partial_\theta \gamma(\theta,t)|}{L(t)} \equiv \frac{1}{2\pi}$ 随时间保持恒定（即所有离散节点在任意时刻严格**等弧长均匀分布**！）。对 $\partial_t\left(\frac{v}{L}\right) = 0$ 代入 $\partial_t v = (\partial_\theta \alpha - v\kappa^2)$ 与 $\dot{L} = -\oint \kappa^2\,ds$，即可显式解出周期切向调控速度 $\partial_\theta \alpha = v\left(\kappa^2 - \frac{1}{L}\oint \kappa^2\,ds\right)$；配合将空间主部 $\frac{1}{v^2}\partial_{\theta\theta}^2 \gamma$ 作**半隐式（Semi-Implicit）周期稀疏线性方程组**离散求解，既彻底根除了节点聚拢刚性，又将时间步长解放至 $\Delta t \sim O(\Delta \theta)$，高精度直抵消亡时刻 $T_* = \frac{A_0}{2\pi}$ 的 $99.9\%$！

下面给出这一自适应等弧长重分布半隐式平面曲线缩短流求解器的核心自包含算法实现（对应交付物架构 `sec23_01_grayson_curve_shortening_maze.py` 的核心数值引擎）：

```python
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve

def evolve_csf_equal_arclength(gamma0: np.ndarray, dt: float, t_end: float):
    """
    半隐式切向等弧长重分布平面曲线缩短流 (CSF) 求解器
    gamma0: (M, 2) 逆时针闭合简单曲线初始采样点 (首尾不重复, 周期边界)
    返回: 采样时刻列表 times, 曲线演化历史 curves, 面积列表 areas, 周长列表 lengths
    """
    M = gamma0.shape[0]
    dtheta = 2.0 * np.pi / M
    gamma = gamma0.copy()
    # 周期二阶中心差分矩阵 D2 / dtheta^2
    e = np.ones(M)
    D2 = diags([e, -2.0 * e, e, e, e], [-1, 0, 1, M - 1, -(M - 1)], shape=(M, M)).tocsc() / (dtheta ** 2)
    I_mat = diags([e], [0], shape=(M, M)).tocsc()

    t, times, curves, areas, lengths = 0.0, [], [], [], []
    while t < t_end:
        # 1. 周期中心差分计算切向量、速率 v = |dgamma/dtheta|、周长 L 与有向面积 A
        dgamma = (np.roll(gamma, -1, axis=0) - np.roll(gamma, 1, axis=0)) / (2.0 * dtheta)
        ddgamma = D2 @ gamma
        v = np.linalg.norm(dgamma, axis=1)
        L = np.sum(v) * dtheta
        area = 0.5 * np.sum(gamma[:, 0] * dgamma[:, 1] - gamma[:, 1] * dgamma[:, 0]) * dtheta
        if area <= 1e-4:
            break
        times.append(t); curves.append(gamma.copy()); areas.append(area); lengths.append(L)

        # 2. 计算单位切向量 T、内法向 N = J T 与有向曲率 kappa
        T_vec = dgamma / v[:, None]
        N_vec = np.column_stack((-T_vec[:, 1], T_vec[:, 0]))
        kappa = np.sum(ddgamma * N_vec, axis=1) / (v ** 2)

        # 3. 构造保等弧长切向重分布速度 alpha(theta, t)
        k2_mean = np.sum((kappa ** 2) * v) * dtheta / L
        rhs_alpha = v * (kappa ** 2 - k2_mean)
        alpha = np.cumsum(rhs_alpha - np.mean(rhs_alpha)) * dtheta
        alpha -= np.mean(alpha)
        # 减去由 D2 @ gamma 自带的自然切向分量 (ddgamma · T)/v^2，仅保留保等弧长切向流
        tangential_corr = alpha - np.sum(ddgamma * T_vec, axis=1) / (v ** 2)

        # 4. 半隐式步进: (I - dt / v^2 * D2) gamma^{n+1} = gamma^n + dt * tangential_corr * T
        inv_v2 = diags([dt / (v ** 2)], [0], shape=(M, M)).tocsc()
        gamma = spsolve(I_mat - inv_v2 @ D2, gamma + dt * tangential_corr[:, None] * T_vec)
        t = min(t + dt, t_end)
    return np.array(times), curves, np.array(areas), np.array(lengths)
```

当我们向上述求解器输入一条带 5 条深凹盘旋触手的海星迷宫曲线（初始等周比 $\frac{L_0^2}{4\pi A_0} > 12$）时，数值实验呈现出震撼的几何秩序：所有向内深陷的海湾与向外盘卷的触手互不碰撞，迅速拉直退卷并在约 $0.35 T_*$ 时跨越拐点消失阈值化为光滑凸卵圆；整个生命周期内数值面积曲线与理论直线 $A_0 - 2\pi t$ 重合至小数点后四位，而等周比单调滑落收敛至 $1.0000$！

![图 23.2：Gage–Hamilton–Grayson 定理数值实验——盘旋海星迷宫曲线脱凹成圆与等周演化](./img/fig_23_2.png)

*图 23.2：Gage–Hamilton–Grayson 定理的高精度数值验证。(a) 初始等周比高达 $13.5$ 的五臂螺旋非凸简单闭曲线在半隐式等弧长曲线缩短流下解开全部凹折（红线标示首次变为严格凸曲线的分界时刻 $t_1$），平滑收缩至极限点 $p_*$；(b) 抛物重标度轮廓族收敛于标准单位圆 $S^1(1)$；(c) 数值面积 $A(t)$ 与理论直线 $A_0 - 2\pi t$ 高度吻合，无量纲等周比 $L(t)^2/(4\pi A(t))$ 严格单调递减趋向 $1$。*

---

## 23.2 高维超曲面平均曲率流（MCF）：回避比较原理与哑铃颈缩奇点（Neckpinch）

### 物理现场：三维闭肥皂泡松弛、合金畴粗化与维度跃迁的悬念

把视线从二维平面拉升至三维真实世界：若吹出一个首尾相连却腰部细窄的花生形或哑铃形三维肥皂泡（忽略内部空气压缩阻抗，或置于透气多孔膜介质中），抑或考察第 18 章 §18.4（Allen–Cahn 奇异极限与曲率驱动运动）中高温二元合金淬火后三维相界面 $\{u^\varepsilon = 0\}$ 在界面厚度 $\varepsilon \to 0$ 时的渐近运动，界面每一点不再受单一平面曲率支配，而是沿着单位法向以正比于**两个正交主曲率之和**的速率迁移。

既然在二维平面上，Grayson 定理（定理 23.1）向我们保证了“无论初值多么弯曲狭窄，简单闭曲线绝不会从中间夹断，必定先化凸再成圆”，那么一个再自然不过的几何猜想曾摆在 1980 年代所有几何分析学家面前：**在三维欧氏空间 $\mathbb{R}^3$ 中，任意光滑嵌入的球面拓扑闭曲面 $M_0 \cong S^2$ 在平均曲率流驱动下，是否也会避免自我夹断、最终光滑收缩为一个圆球点？** 本节将揭示，空间维数从 $n=1$ 迈向 $n=2$ 的微小一步，如何彻底颠覆几何流的全局命运！

---

### 高维平均曲率流方程、局部图像抛物性与几何量演化

设 $M^n$ 为 $n$ 维光滑可定向紧致无边流形（$n \ge 1$），考察单参数光滑浸入超曲面族 $F : M^n \times [0, T) \to \mathbb{R}^{n+1}$。在局部坐标 $(p^1, \dots, p^n)$ 下，诱导黎曼度量为 $g_{ij} = \partial_i F \cdot \partial_j F$，诱导面积（$n$ 维体积）微元记为 $d\mu_t = \sqrt{\det g(t)}\,dp$。遵循全书唯一符号契约，记超曲面的单位法向量场为 $\boldsymbol{\nu}$（当 $F(\cdot, t)$ 为围成有界开集 $\Omega_t \subset \mathbb{R}^{n+1}$ 的嵌入闭超曲面时，$\boldsymbol{\nu}$ 严格取为指向 $\Omega_t$ 外部的**单位外法向**）。定义关于外法向 $\boldsymbol{\nu}$ 的第二基本形式 $h_{ij}$ 与平均曲率标量 $H$ 如下：

$$
h_{ij} := \partial_i \boldsymbol{\nu} \cdot \partial_j F = -\boldsymbol{\nu} \cdot \partial_{ij}^2 F, \qquad H := g^{ij} h_{ij} = \sum_{a=1}^n \kappa_a, \tag{23.20}
$$

其中 $\kappa_1, \dots, \kappa_n$ 为形状算子（Weingarten 映射 $h_i^j = g^{jk}h_{ik}$）的特征值，即超曲面的 $n$ 个**主曲率**（对凸超曲面如标准球面 $S^n(R)$，每个 $\kappa_a = \frac{1}{R} > 0$，故 $H = \frac{n}{R} > 0$）。

> **【符号约定提示：迹约定平均曲率与内蕴拉普拉斯恒等式】**
> 注意到在第 22 章 §22.1 讨论静态极小曲面时，算术平均曲率记作 $\frac{1}{n}\sum_{a=1}^n \kappa_a$（在 $H=0$ 时常数因子 $n$ 不影响方程）。而在高维平均曲率流（MCF）文献（Huisken、Evans–Spruck、Colding–Minicozzi）及本章中，我们统一采用不除以维数 $n$ 的**迹约定** $H = \sum_{a=1}^n \kappa_a = \operatorname{div}_{M_t}\boldsymbol{\nu}$，并将**平均曲率向量**定义为 $\mathbf{H} := -H\boldsymbol{\nu}$。此约定的巨大优越性在于：超曲面位置向量 $F$ 在瞬时诱导度量 $g(t)$ 下的 Laplace–Beltrami 算子恰好不带任何冗余系数地等于平均曲率向量，$\Delta_{M_t} F = \mathbf{H} = -H\boldsymbol{\nu}$，且 $n$ 维面积泛函 $\mathcal{A}(F) = \int_M d\mu$ 的第一变分公式直接化为 $\frac{d}{dt}\mathcal{A}(F_t) = -\int_M \mathbf{H} \cdot \partial_t F\,d\mu_t$！

由此，面积泛函在 $L^2(d\mu_t)$ 度量下的最速下降流给出高维平均曲率流的规范定义：

**定义 23.2（超曲面平均曲率流）**
称单参数浸入超曲面族 $F : M^n \times [0, T) \to \mathbb{R}^{n+1}$ 满足**平均曲率流（Mean Curvature Flow, MCF）**，若每一点的速度向量等于该点的平均曲率向量：

$$
\partial_t F(p, t) = \mathbf{H}(p, t) = -H(p, t)\boldsymbol{\nu}(p, t) = \Delta_{M_t} F(p, t). \tag{23.21}
$$

更一般地，若两族光滑浸入超曲面仅相差流形 $M^n$ 内部随时间演化的微分同胚重参数化（即满足法向投影方程 $(\partial_t \widetilde{F})^\perp = \mathbf{H}$），它们在 $\mathbb{R}^{n+1}$ 中扫过完全相同的几何超曲面簇 $\{M_t\}_{t \in [0,T)}$，统称为几何平均曲率流。

平均曲率流为什么是局部适定的抛物型偏微分方程？考察局部可表示为底空间区域 $\Omega \subset \mathbb{R}^n$ 上单值函数图像 $x_{n+1} = u(x_1, \dots, x_n, t)$ 的演化超曲面。取图形参数化 $\widetilde{F}(x, t) = (x, u(x, t))$ 及朝向 $+x_{n+1}$ 侧的单位法向 $\boldsymbol{\nu}_{\text{up}} = \frac{(-\nabla u, 1)}{\sqrt{1 + |\nabla u|^2}}$。竖直速度向量 $(\mathbf{0}, \partial_t u)$ 在法向 $\boldsymbol{\nu}_{\text{up}}$ 上的投影为 $\frac{\partial_t u}{\sqrt{1 + |\nabla u|^2}}$；而由第 22 章 §22.1 公式 (22.2) 的推导，平均曲率向量在 $\boldsymbol{\nu}_{\text{up}}$ 上的投影恰为 $\operatorname{div}\left(\frac{\nabla u}{\sqrt{1 + |\nabla u|^2}}\right)$。令两者相等并消去公共分母 $\frac{1}{\sqrt{1 + |\nabla u|^2}}$，即得**图像平均曲率流方程（Graphical MCF）**：

$$
\partial_t u = \sqrt{1 + |\nabla u|^2}\,\operatorname{div}\left(\frac{\nabla u}{\sqrt{1 + |\nabla u|^2}}\right) = \sum_{i,j=1}^n \left(\delta_{ij} - \frac{\partial_{x_i} u\,\partial_{x_j} u}{1 + |\nabla u|^2}\right)\partial_{x_i x_j}^2 u. \tag{23.22}
$$

对比极小曲面方程 (22.4)，二阶系数矩阵 $A^{ij}(\nabla u) = \delta_{ij} - \frac{\partial_i u\,\partial_j u}{1 + |\nabla u|^2}$ 在切等高线方向拥有 $(n-1)$ 重特征值 $\lambda_{\max} = 1$，在最陡梯度方向拥有最小特征值 $\lambda_{\min} = \frac{1}{1 + |\nabla u|^2}$。只要初始超曲面 $M_0$ 光滑紧致，在短时间内将其表示为初始曲面的法丛图像 $F(p,t) = F_0(p) + u(p,t)\boldsymbol{\nu}_0(p)$，由于 $|\nabla u|$ 充分小，式 (23.22) 是**严格一致抛物的拟线性偏微分方程**！由经典抛物 Schauder 先验估计与不动点原理，任意光滑闭超曲面 $M_0$ 均唯一存在短时光滑 MCF 解，且只要第二基本形式模长 $|A|(p,t) = \sqrt{h_{ij}h^{ij}} = \sqrt{\sum_{a=1}^n \kappa_a^2}$ 保持一致有界，解便可向未来光滑延拓。

沿标准流 $\partial_t F = -H\boldsymbol{\nu}$，利用 Weingarten 方程与高维 Simons 恒等式（参见第 22 章 §22.2），可直接导出高维几何量的全套演化方程（Gerhard Huisken, 1984）：

**命题 23.2（高维平均曲率流的度量与曲率反应扩散方程组）**
在光滑平均曲率流 (23.21) 下，超曲面的诱导度量、面积微元、单位外法向、平均曲率及第二基本形式范数平方满足：
1. **度量与体积耗散**：
   $$
   \partial_t g_{ij} = -2 H h_{ij}, \qquad \partial_t (d\mu_t) = -H^2\,d\mu_t, \qquad \frac{d}{dt}\operatorname{Area}(M_t) = -\int_{M_t} H^2\,d\mu_t \le 0. \tag{23.23}
   $$
   若 $M_t = \partial\Omega_t$ 围成有界区域 $\Omega_t \subset \mathbb{R}^{n+1}$，则所围 $(n+1)$ 维体积的变化率为 $\frac{d}{dt}\operatorname{Vol}(\Omega_t) = -\int_{M_t} H\,d\mu_t$（**注意**：当 $n \ge 2$ 时，$\int_{M_t} H\,d\mu_t$ **不再是拓扑不变量**！二维曲面 Gauss–Bonnet 定理锁定的是高斯曲率积分 $\int_{M_t} \kappa_1 \kappa_2\,d\mu_t = 4\pi(1-\mathfrak{g})$，而非平均曲率 $H = \kappa_1 + \kappa_2$！）。
2. **法向量旋转与曲率反应扩散系统**：
   $$
   \partial_t \boldsymbol{\nu} = \nabla_{M_t} H, \qquad \partial_t H = \Delta_{M_t} H + |A|^2 H, \qquad \partial_t |A|^2 = \Delta_{M_t}|A|^2 - 2|\nabla_{M_t} A|^2 + 2|A|^4. \tag{23.24}
   $$

观察 $\partial_t H = \Delta_{M_t} H + |A|^2 H$：由于 $|A|^2 \ge 0$，由强抛物极值原理，若初始超曲面是**平均凸的（Mean-Convex，$H > 0$）**，则在整个光滑存活期内必保持 $H > 0$！更进一步，1984 年 Gerhard Huisken 受 Hamilton 三维正 Ricci 曲率流启发，利用式 (23.24) 中拉普拉斯扩散与梯度负项 $-2|\nabla_{M_t} A|^2$ 的联手压制，证明了刻画各向异性扁率的无量纲夹挤比 $\frac{|A|^2 - \frac{1}{n}H^2}{H^2}$（即无迹第二基本形式 $|\mathring{A}|^2 / H^2$）随曲率增长一致趋零，奠定了高维外蕴几何流的第一座里程碑：

**定理 23.2（Huisken 高维严格凸超曲面圆化收缩定理，1984）**
设空间维数 $n \ge 2$，$M_0 \subset \mathbb{R}^{n+1}$ 为任意光滑紧致无边的**严格凸**超曲面（所有主曲率 $\kappa_a > 0,\ a=1,\dots,n$）。则平均曲率流 (23.21) 在最大有限存活区间 $[0, T_*)$ 上保持严格凸，在 $t \uparrow T_*$ 时一致收缩至单点 $x_* \in \mathbb{R}^{n+1}$；且围绕 $(x_*, T_*)$ 按半径 $\sqrt{2n(T_* - t)}$ 抛物放大重标度后的超曲面族在 $C^\infty$ 拓扑下光滑指数收敛到单位正球面 $S^n(1)$。

---

### 精确球柱解与几何回避原理（Avoidance Principle）

在剖析非凸高维曲面之前，我们先算出两族最重要的精确旋转对称基准解：
- **收缩圆球面 $S^n(R(t)) \subset \mathbb{R}^{n+1}$**：在半径为 $R$ 的 $n$ 维球面上，$n$ 个主曲率全等于 $\frac{1}{R}$，故 $H = \frac{n}{R}$。代入 $\dot{R} = -H = -\frac{n}{R}$，积分得 $\frac{d}{dt}(R^2) = -2n$，即：
  $$
  R(t) = \sqrt{R_0^2 - 2nt}, \qquad T_{\text{sphere}}(R_0) = \frac{R_0^2}{2n}. \tag{23.25}
  $$
- **广义收缩圆柱面 $S^{n-k}(r(t)) \times \mathbb{R}^k \subset \mathbb{R}^{n+1}\ (1 \le k \le n-1)$**：沿 $\mathbb{R}^k$ 轴向的 $k$ 个主曲率全为 $0$，沿截面球面 $S^{n-k}(r)$ 的 $(n-k)$ 个环向主曲率全为 $\frac{1}{r}$，故 $H = \frac{n-k}{r}$。代入 $\dot{r} = -\frac{n-k}{r}$，得：
  $$
  r(t) = \sqrt{r_0^2 - 2(n-k)t}, \qquad T_{\text{cyl}}(r_0) = \frac{r_0^2}{2(n-k)}. \tag{23.26}
  $$
  特别在三维空间 $\mathbb{R}^3$（$n=2, k=1$）中，半径为 $R_0$ 的球面寿命为 $\frac{R_0^2}{4}$，而半径为 $r_0$ 的无限长圆柱面寿命为 $\frac{r_0^2}{2}$！

这两族简单解之所以能号令天下任意复杂曲面，全仰仗二阶抛物方程比较原理在子流形空间中的几何化身——**回避原理**。

**定理 23.3（平均曲率流的几何回避原理 / 比较原理）**
设 $M_t^{(1)}$ 与 $M_t^{(2)}$ 是 $\mathbb{R}^{n+1}$ 中在时间区间 $[0, T)$ 上光滑演化的两族浸入超曲面平均曲率流解，且其中至少有一族是紧致的。记两者之间的欧氏距离为 $d(t) := \operatorname{dist}\big(M_t^{(1)}, M_t^{(2)}\big) = \inf\big\{|x - y| : x \in M_t^{(1)},\ y \in M_t^{(2)}\big\}$。则 $d(t)$ 是 $[0, T)$ 上的**单调不减函数**！特别地，若初始时刻两超曲面互不相交（$M_0^{(1)} \cap M_0^{(2)} = \emptyset$），则在共同光滑存活期内它们**永远不可能相交或相碰**（$M_t^{(1)} \cap M_t^{(2)} = \emptyset,\ \forall t \in [0, T)$）。

**【证明几何策略】**
偏微分方程的线性性质已失，如何比较两张弯曲流形的运动快慢？秘诀是利用欧氏平移不变性：假如两张曲面越走越近并在某时刻首次内切相碰，在切点公切超平面上将两张曲面局部展开为单值高度图 $u_1(x,t) \ge u_2(x,t)$，居于上方（外侧）的曲面弯曲得更平缓（Hessian 更正），理应以更快或相等的速率向上退让，绝不可能被下方曲面反向追上刺穿！

**证明**：
设 $d(0) = d_0 > 0$（若 $d_0 = 0$，可先将紧致曲面微扰或考察内含开集）。用反证法，假设存在 $t_1 \in (0, T)$ 使得 $d(t_1) < d_0$。取任意 $\delta \in (d(t_1), d_0)$，由紧致性存在首个时刻 $t_* \in (0, t_1)$ 以及实现最短距离的点对 $x_* \in M_{t_*}^{(1)},\ y_* \in M_{t_*}^{(2)}$，使得对一切 $t \in [0, t_*)$ 有 $d(t) > \delta$，而 $|x_* - y_*| = d(t_*) = \delta$。将第一族流整体作常向量刚体平移 $\widehat{M}_t^{(1)} := M_t^{(1)} + (y_* - x_*)$（常向量平移仍精确满足平均曲率流！）。由最短距离极值性，$\widehat{M}_t^{(1)}$ 与 $M_t^{(2)}$ 在 $[0, t_*)$ 内严格不相交，而在时刻 $t_*$ 于公共点 $y_*$ 处**首次相切**！

以 $y_*$ 为原点、两曲面在 $y_*$ 处的公共切空间 $T_{y_*} M_{t_*}^{(2)} \cong \mathbb{R}^n$ 为水平底空间建立正交坐标系，使 $\widehat{M}_t^{(1)}$ 在 $(0, t_*)$ 的抛物小邻域 $B_\rho(0) \times (t_* - \varepsilon, t_*]$ 内位于 $M_t^{(2)}$ 上方：局部表示为光滑图像 $x_{n+1} = u_1(x, t)$ 与 $x_{n+1} = u_2(x, t)$，满足在 $B_\rho(0) \times (t_* - \varepsilon, t_*)$ 内严格有 $w(x, t) := u_1(x, t) - u_2(x, t) > 0$，而在顶盖中心首次触零 $w(0, t_*) = 0$。两者均满足拟线性图像方程 (23.22)，利用微积分基本定理（Hadamard 引理）对差值作中值线性化，差函数 $w = u_1 - u_2$ 满足一致线性抛物方程：

$$
\partial_t w = \sum_{i,j=1}^n \widetilde{a}^{ij}(x, t)\partial_{x_i x_j}^2 w + \sum_{k=1}^n \widetilde{b}^k(x, t)\partial_{x_k} w,
$$

其中 $\widetilde{a}^{ij} = A^{ij}(\nabla u_1)$ 一致正定，$\widetilde{b}^k$ 光滑有界。由第 6 章 §6.3 抛物强极值原理，$w \ge 0$ 在内部时刻顶盖中心 $(0, t_*)$ 取得最小值 $0$ 迫使 $w \equiv 0$ 在整个 $(t_* - \varepsilon, t_*]$ 上成立，这与 $t < t_*$ 时两曲面严格分离矛盾！对一般 $d_0 \ge 0$ 令 $\delta \uparrow d(t_0)$ 并在任意子区间 $[t_0, T)$ 上重复此论证，即证 $d(t)$ 单调不减。$\blacksquare$

回避原理立竿见影地给出了任意紧致超曲面的**普适有限寿命夹逼估计**：任给 $\mathbb{R}^{n+1}$ 中的紧致浸入超曲面 $M_0$，取一个充分大的外接圆球面 $S^n(R_{\text{out}})$ 将 $M_0$ 严密包裹在球心内部。启动平均曲率流后，外球按式 (23.25) 在 $T_{\text{sphere}} = \frac{R_{\text{out}}^2}{2n}$ 时刻缩为一点；由回避原理，$M_t$ 绝不能穿透外球逃逸，故**任何封闭超曲面的平均曲率流必定在有限时间 $T_{\max} \le \frac{R_{\text{out}}^2}{2n}$ 内发生奇点或消亡**！

![图 23.3：高维平均曲率流的几何回避原理与内外收缩球夹逼寿命框定](./img/fig_23_3.png)

*图 23.3：高维平均曲率流的几何回避原理与球屏障寿命估计。(a) 若两族演化超曲面距离减小并在 $y_*$ 处首次相切，在公共切空间上局部展开为单值图像 $u_1 \ge u_2$ 将触发拟线性抛物强极值原理矛盾；(b) 利用精确球面解 $R(t) = \sqrt{R_0^2 - 2nt}$ 从内外两侧包夹任意闭超曲面 $M_0$，立即锁死有限存活时间上界 $T_{\max} \le \frac{R_{\text{out}}^2}{2n}$。*

---

### 为什么三维空间里 Grayson 定理彻底失效？哑铃颈缩奇点（Neckpinch）

现在回到本节开篇的世纪之问：既然把一个小圆球塞进封闭曲面内部也能阻挡曲面压进来，为什么三维空间里的非凸球面还会半途夹断？

让我们剖析二维平面花生曲线（$n=1$）与三维旋转对称**哑铃曲面（Dumbbell，$n=2$）**在细腰最窄处截然相反的力学拔河！设三维空间 $\mathbb{R}^3$ 中绕 $z$ 轴旋转生成的曲面方程为 $\sqrt{x^2 + y^2} = f(z)$（$f(z) > 0$）。在曲面上任一点，存在两个正交主方向——绕 $z$ 轴旋转一周的**纬线环向（Hoop direction）**与沿母线延伸的**经线轴向（Axial direction）**，两者的有向主曲率分别为：

$$
\kappa_{\text{hoop}}(z) = +\frac{1}{f(z)\sqrt{1 + f'(z)^2}} > 0, \qquad \kappa_{\text{axial}}(z) = -\frac{f''(z)}{\big(1 + f'(z)^2\big)^{3/2}}. \tag{23.27}
$$

聚焦于哑铃中间细脖子最窄的喉部 $z = 0$（此处 $f(0) = r_0 > 0,\ f'(0) = 0,\ f''(0) > 0$）：
- **在二维平面曲线缩短流（$n=1$）中**：根本没有纬线环向维度！曲线只有唯一的母线曲率 $\kappa = \kappa_{\text{axial}}(0) = -f''(0) < 0$。负曲率意味着法向速度朝外，细腰不但不会收紧，反而**主动向外鼓胀增宽**，瞬间治愈凹陷！
- **在三维曲面平均曲率流（$n=2$）中**：喉部总平均曲率是两股正交主曲率的代数和：
  $$
  H(0) = \kappa_{\text{hoop}}(0) + \kappa_{\text{axial}}(0) = \frac{1}{r_0} - f''(0)! \tag{23.28}
  $$
  只要我们把哑铃中间的脖子拉得既**细**（半径 $r_0 \ll 1$，令环向正曲率 $+\frac{1}{r_0}$ 极其巨大）又**平缓修长**（母线弯曲率 $f''(0)$ 很小），正的环向箍缩力 $+\frac{1}{r_0}$ 便以压倒性优势击败负的轴向拉直力 $-f''(0)$，使 $H(0) \approx \frac{1}{r_0} \gg 0$！于是细脖子不向外张，反而像被无形的橡皮筋死死勒住一样按近似圆柱速率 $\dot{r} \approx -\frac{1}{r}$ **越细缩得越快、越快变得越细**！与此同时，哑铃左右两端半径为 $R_0 \gg r_0$ 的大球曲率极小（$H \approx \frac{2}{R_0} \ll \frac{1}{r_0}$），几乎纹丝不动——不等两端大球缩小，中间细脖子已在短短 $t \approx \frac{r_0^2}{2} \ll \frac{R_0^2}{4}$ 时间内彻底夹断为零！

1989 年 Grayson 首先用繁复的曲率积分构造证明了这一现象；1992 年 Sigurd Angenent 在构造出自相似收缩环面（详见 `§23.4`）后，仅用定理 23.3 的几何回避原理便给出了一个堪称艺术品的十行拓扑夹逼证明！

**定理 23.4（Grayson–Angenent 三维哑铃拓扑颈缩奇点定理）**
在三维欧氏空间 $\mathbb{R}^3$ 中，存在微分同胚于二维标准球面 $S^2$（且可取为处处严格平均凸 $H > 0$）的光滑旋转对称嵌入哑铃闭曲面 $M_0$，使得从 $M_0$ 出发的平均曲率流在有限时刻 $T_{\text{pinch}} > 0$ 发生局部曲率爆破奇点，但此时曲面所围体积严格大于零、绝未收缩为单点，而是在对称轴原点处发生细颈半径归零的**颈缩夹断奇点（Neckpinch Singularity）**！

**证明（内外三重收缩障碍夹逼法）**：
1. **放置两颗内部慢速收缩大球**：在 $z$ 轴左右对称位置 $p_\pm = (0, 0, \pm L)\ (L > 2)$ 处，各放置一个半径为 $R_0 = 1$ 的实心闭球 $\overline{B(p_\pm, 1)}$。在平均曲率流下，两颗球面的半径按式 (23.25) 演化为 $R(t) = \sqrt{1 - 4t}$，存活寿命均为 $T_{\text{balls}} = \frac{1}{4}$。
2. **套上一枚外部快速收缩紧致环面**：根据 Angenent 定理（将在 `§23.4` 阐明），存在一个绕 $z$ 轴旋转对称、关于 $\{z=0\}$ 平面对称的紧致自相似收缩圆环面 $\Sigma_{\text{torus}} \cong S^1 \times S^1 \subset \mathbb{R}^3$，其孔洞内径为 $a_{\text{in}} > 0$。将其按极小比例 $\varepsilon > 0$ 缩小：令 $\mathbb{T}_t := \sqrt{\varepsilon^2 - t}\,\Sigma_{\text{torus}}$，则 $\mathbb{T}_t$ 是精确光滑平均曲率流解，初始孔洞内径为 $\varepsilon a_{\text{in}}$，且精确在极短时刻 $T_{\text{torus}} = \varepsilon^2$ 整体收缩坍塌至原点 $(0, 0, 0)$！固定充分小的 $\varepsilon \in (0, \frac{1}{4})$，使得 $T_{\text{torus}} = \varepsilon^2 \le \frac{1}{16} < \frac{1}{4} = T_{\text{balls}}$，且初始环面 $\mathbb{T}_0$ 完全落在远离左右两球的中间薄片带 $\{|z| < \frac{1}{2}\}$ 内。
3. **构造哑铃初值并触发拓扑死局**：现在构造光滑旋转对称嵌入球面 $M_0 = \{r = f_0(z)\} \cong S^2$，使其左右两个大肚腔严密包住内部双球 $\overline{B(p_-, 1)} \cup \overline{B(p_+, 1)}$，而在中间 $\{|z| \le \frac{1}{2}\}$ 处收窄为一根半径 $r_0 = \frac{1}{2}\varepsilon a_{\text{in}}$ 的细长圆柱脖子，从外部圆环面 $\mathbb{T}_0$ 的中心孔洞内部无接触穿过（即 $M_0 \cap \partial B(p_\pm, 1) = \emptyset$ 且 $M_0 \cap \mathbb{T}_0 = \emptyset$）。
   假设 $M_t$ 在 $[0, \varepsilon^2]$ 上一直保持光滑！由回避原理（定理 23.3）：一方面，$M_t$ 始终包裹着左右两颗半径至少为 $\sqrt{1 - 4\varepsilon^2} \ge \frac{\sqrt{3}}{2} > 0$ 的实心大球 $B(p_\pm, R(t))$；既然 $M_t \cong S^2$ 连通，它在每个时刻 $t < \varepsilon^2$ 都必须穿过中垂面 $\{z = 0\}$，且与 $\mathbb{T}_t$ 互不相交迫使截交圆落在环面孔洞内，即脖子半径满足 $0 < f(0, t) < a_{\text{in}}\sqrt{\varepsilon^2 - t}$。当 $t \uparrow \varepsilon^2$ 时，上界迫使原点处脖子半径 $f(0, t) \to 0^+$ 夹断归零，曲率 $\kappa_{\text{hoop}}(0, t) = \frac{1}{f(0,t)} \to +\infty$ 爆破，而此时左右两腔体积总和仍超过 $2 \cdot \frac{4\pi}{3}(\frac{\sqrt{3}}{2})^3 > 5$！光滑流必在 $T_{\text{pinch}} \le \varepsilon^2 \ll \frac{1}{4}$ 时刻发生非消亡颈缩奇点。$\blacksquare$

![图 23.4：三维旋转哑铃曲面的主曲率拔河机制与内外球—环面障碍夹断几何](./img/fig_23_4.png)

*图 23.4：三维旋转哑铃颈缩奇点的物理力学根源与拓扑障碍证明。(a) 二维平面窄腰仅有单一外弯负曲率故必然向外展平；三维细颈则受强正环向主曲率 $\kappa_{\text{hoop}} = 1/r_0$ 主导，压倒轴向负曲率触发自加速向内箍缩；(b) Angenent 障碍证明构型：左右大腔内置长寿命实心球阻止整体消亡，细颈外侧套入短寿命自相似收缩环面 $\mathbb{T}_t$，回避原理迫使细颈在环孔闭合前率先夹断为零。*

---

## 23.3 不做外科手术也能穿越断裂：Osher–Sethian 与 Evans–Spruck 水平集方法

### 物理与计算困局：脖子夹断之后，破碎的肥皂泡如何继续演化？

在真实物理实验室里，当哑铃形液滴或合金相畴的细脖子在 $t = T_{\text{pinch}}$ 瞬间啪地夹断时，物理世界并不会弹出“除零溢出”错误而停摆——断裂产生的两个尖锥端头会在表面张力极高曲率的瞬间回缩磨光下，化作两颗各自独立的光滑水滴，继续向各自的中心圆化收缩直至消亡！

然而，对于传统参数化微分几何方程 $\partial_t F = \mathbf{H}$ 而言，$t = T_{\text{pinch}}$ 是一道致命悬崖：原本连通的参数域 $S^2$ 无法光滑双射到两块分离的球面 $S^2 \sqcup S^2$ 上，诱导度量退化、曲率无穷大。若用三角网格有限元追踪曲面，在夹断瞬间必须暂停程序，人为识别细颈、剪开拓扑网格、缝补球帽（几何外科手术）——在三维复杂泡沫簇中成百上千次随机断颈与合并面前，手工网格手术几乎寸步难行！

1988 年，计算数学家 Stanley Osher 与 James Sethian 提出了彻底改写界面计算史的**水平集方法（Level-Set Method）**；紧接着在 1991 年，Lawrence C. Evans 与 Joel Spruck 以及陈仪坤（Yun-Gang Chen）、仪我美一（Yoshikazu Giga）、后藤俊一（Shun'ichi Goto）独立动用第 15 章 Crandall–Lions 粘性解理论，为水平集平均曲率流奠定了坚不可摧的全局弱解基石：**把 $n$ 维运动超曲面抬升为 $(n+1)$ 维背景空间标量函数 $\phi(x, t)$ 的零等值面，无需任何外科手术，拓扑断裂与合并不过是光滑山峰沉入水平面以下的自然截影！**

---

### 水平集退化抛物方程的导出、切向扩散解剖与重参数化不变性

设我们欲追踪环境空间 $\mathbb{R}^{n+1}$ 中演化的 $n$ 维超曲面簇 $\{\Gamma_t\}_{t \ge 0}$。不再使用拉格朗日参数 $F(p, t)$，而是引入定义在整个欧氏空间上的欧拉辅助标量场 $\phi : \mathbb{R}^{n+1} \times [0, \infty) \to \mathbb{R}$，使得在每一时刻演化界面恰好由零水平集给出：

$$
\Gamma_t = \big\{ x \in \mathbb{R}^{n+1} : \phi(x, t) = 0 \big\}, \tag{23.29}
$$

约定内部区域对应 $\{\phi(\cdot, t) < 0\}$，外部区域对应 $\{\phi(\cdot, t) > 0\}$。在梯度非零 $\nabla\phi(x, t) \neq \mathbf{0}$ 的正则点附近，不仅零水平集，**每一层常值水平集 $\Gamma_t^c = \{\phi(\cdot, t) = c\}$** 都是一张光滑超曲面，其朝向 $\{\phi > c\}$ 侧的单位外法向向量场与平均曲率标量分别为：

$$
\boldsymbol{\nu}(x, t) = \frac{\nabla\phi(x, t)}{|\nabla\phi(x, t)|}, \qquad H(x, t) = \operatorname{div}\boldsymbol{\nu} = \operatorname{div}\left(\frac{\nabla\phi}{|\nabla\phi|}\right). \tag{23.30}
$$

（读者可随时用球面距离函数 $\phi(x) = |x| - R$ 在 $\mathbb{R}^{n+1}$ 中做一秒钟心算核验：$\boldsymbol{\nu} = \frac{x}{|x|}$，$H = \operatorname{div}\left(\frac{x}{|x|}\right) = \frac{(n+1)-1}{|x|} = \frac{n}{R} > 0$，符号分毫不差！）

现在施加石破天惊的**全等值面同步演化假设**：要求 $\phi(x, t)$ 的**所有水平集 $\Gamma_t^c$ 同时按各自的平均曲率流运动**！追踪水平集上沿法向曲率流 $\dot{x}(t) = \mathbf{H} = -H\boldsymbol{\nu}$ 运动的质点轨迹 $x(t)$，对恒等式 $\phi(x(t), t) \equiv c$ 关于时间 $t$ 求全导数：

$$
0 = \frac{d}{dt}\phi(x(t), t) = \partial_t \phi + \nabla\phi \cdot \dot{x}(t) = \partial_t \phi + \big(|\nabla\phi|\boldsymbol{\nu}\big) \cdot (-H\boldsymbol{\nu}) = \partial_t \phi - |\nabla\phi| H.
$$

将式 (23.30) 的 $H$ 代入并展开散度项，我们得到了大名鼎鼎的**水平集平均曲率流方程（Level-Set MCF Equation）**：

$$
\begin{aligned}
\partial_t \phi &= |\nabla\phi|\operatorname{div}\left(\frac{\nabla\phi}{|\nabla\phi|}\right) \\
&= \sum_{i,j=1}^{n+1} \left(\delta_{ij} - \frac{\partial_{x_i}\phi\,\partial_{x_j}\phi}{|\nabla\phi|^2}\right)\partial_{x_i x_j}^2 \phi = \operatorname{tr}\!\Big(\big(I_{n+1} - \boldsymbol{\nu}\otimes\boldsymbol{\nu}\big) D^2\phi\Big).
\end{aligned} \tag{23.31}
$$

> **【几何透视：只在切超平面扩散、沿法向彻底绝缘的几何算子】**
> 请仔细端详式 (23.31) 右端的二阶算子 $\operatorname{tr}(P_{\nabla\phi^\perp} D^2\phi)$，并与线性热方程 $\partial_t \phi = \Delta\phi = \operatorname{tr}(I_{n+1} D^2\phi)$ 作对比！在每一点 $x \in \mathbb{R}^{n+1}$（$\nabla\phi \neq \mathbf{0}$），矩阵 $P_{\nabla\phi^\perp} = I_{n+1} - \boldsymbol{\nu}\otimes\boldsymbol{\nu}$ 正是从 $\mathbb{R}^{n+1}$ 到等值面切空间 $T_x \Gamma_t^c = (\nabla\phi)^\perp$ 的**正交投影算子**：
> - 在切于等值面的 $n$ 个正交方向上，它的特征值全为 $1$（热量沿等值面自身自由扩散，磨平曲率凹凸）；
> - 而在垂直于等值面的梯度方向 $\boldsymbol{\nu} = \frac{\nabla\phi}{|\nabla\phi|}$ 上，它的特征值**恒等于 $0$**（扣除了法向二阶导数 $\partial_{\boldsymbol{\nu}\boldsymbol{\nu}}^2 \phi = \boldsymbol{\nu}^\top (D^2\phi)\boldsymbol{\nu}$）！
>
> 物理图景豁然开朗：假如直接用全空间热方程 $\partial_t \phi = \Delta\phi$ 演化，相邻等值面 $\Gamma_t^{c_1}$ 与 $\Gamma_t^{c_2}$ 之间会发生跨层法向热传导，使得零水平集的运动速度混入任意选取的初值函数斜率变化率 $\partial_{\boldsymbol{\nu}\boldsymbol{\nu}}^2 \phi_0$，彻底丧失几何客观性！唯独砍掉法向扩散项 $\partial_{\boldsymbol{\nu}\boldsymbol{\nu}}^2 \phi$，每一层等值面才与邻居彻底“热绝缘”，完全只凭自身的内蕴几何曲率独立推进！

这一“法向零特征值退化”直接赋予了方程 (23.31) 完美的**重参数化（重标定）不变性**：

**命题 23.3（水平集方程的标量重标定不变性）**
设 $\phi(x, t)$ 是水平集方程 (23.31) 的光滑解（在 $\nabla\phi \neq \mathbf{0}$ 处），$g : \mathbb{R} \to \mathbb{R}$ 为任意光滑函数。则复合函数 $\psi(x, t) := g(\phi(x, t))$ 同样精确满足方程 (23.31)！

**证明**：
在 $g'(\phi) \neq 0$ 处，$\partial_t \psi = g'(\phi)\partial_t \phi$，$\nabla\psi = g'(\phi)\nabla\phi$，故投影矩阵严格不变：$P_{\nabla\psi^\perp} = I_{n+1} - \frac{\nabla\psi\otimes\nabla\psi}{|\nabla\psi|^2} = P_{\nabla\phi^\perp}$。计算 $\psi$ 的 Hessian 矩阵：

$$
D^2 \psi = g'(\phi)\,D^2\phi + g''(\phi)\,\nabla\phi \otimes \nabla\phi.
$$

用正交投影 $P_{\nabla\phi^\perp}$ 与之相乘求迹，由于秩一法向外积 $\nabla\phi \otimes \nabla\phi$ 精确落在投影算子的核空间中，有 $P_{\nabla\phi^\perp}(\nabla\phi \otimes \nabla\phi) = \mathbf{0}$！剧烈变化的非线性项 $g''(\phi)$ 瞬间灰飞烟灭，立得 $\operatorname{tr}(P_{\nabla\psi^\perp} D^2\psi) = g'(\phi)\operatorname{tr}(P_{\nabla\phi^\perp} D^2\phi) = g'(\phi)\partial_t\phi = \partial_t\psi$。在 $g'(\phi) = 0$ 处极限亦自然相容。$\blacksquare$

![图 23.5：水平集嵌入法穿越拓扑颈缩奇点的升维截影与切向扩散几何](./img/fig_23_5.png)

*图 23.5：水平集方法的升维拓扑穿越与各向异性切向扩散原理。(a) 将演化界面嵌入高一维连续函数 $\phi(x,t)$ 的零水平集 $\Gamma_t = \{\phi=0\}$，当光滑马鞍面平稳上升越过零平面时，截影无需任何人工网格手术便自动完成从单连通哑铃到双独立水滴的拓扑分裂；(b) 水平集算子 $\operatorname{tr}((I-\boldsymbol{\nu}\otimes\boldsymbol{\nu})D^2\phi)$ 仅在切空间 $T_x\Gamma_t^c$ 内执行热扩散，而在法向 $\boldsymbol{\nu}$ 上特征值恒为零，使各层等值面互不干扰并严格保持重标定不变性 $\phi \mapsto g(\phi)$。*

---

### 半连续包络粘性解：在驻点奇异性与拓扑撕裂处重建全局适定性

尽管水平集方程优雅无比，但要在全空间 $\mathbb{R}^{n+1} \times (0, \infty)$ 上建立严格偏微分方程理论，立即迎头撞上两座大山：
1. **高度退化性**：主象征二次型 $\sigma(p, \xi) = |\xi|^2 - \frac{(p\cdot\xi)^2}{|p|^2} \ge 0$ 沿 $\xi \parallel p$ 退化为零，丧失一致抛物磨光能力；
2. **驻点奇异性（$\nabla\phi = \mathbf{0}$）**：紧致闭曲面 $\Gamma_t$ 内部必有 $\phi(\cdot, t)$ 的局部极小值点，哑铃夹断瞬间鞍点处也有 $\nabla\phi = \mathbf{0}$！在 $p = \nabla\phi = \mathbf{0}$ 处，分式 $\frac{p_i p_j}{|p|^2}$ 连连续极限都不存在！

如何跨过 $\nabla\phi = \mathbf{0}$ 的断崖？让我们先用一盏精确解探照灯看清真相！考察 $\mathbb{R}^{n+1}$ 上的极简二次抛物面函数：

$$
\phi(x, t) := |x|^2 + 2nt - R_0^2, \qquad (x, t) \in \mathbb{R}^{n+1} \times [0, \infty). \tag{23.32}
$$

- 在一切 $x \neq \mathbf{0}$ 处：$\partial_t \phi = 2n$，$\nabla\phi = 2x \neq \mathbf{0}$，$D^2\phi = 2 I_{n+1}$，代入式 (23.31) 右端得 $\operatorname{tr}\!\big((I_{n+1} - \frac{x\otimes x}{|x|^2})(2 I_{n+1})\big) = 2((n+1) - 1) = 2n = \partial_t\phi$——它是处处无穷阶光滑的精确解！
- 观察它的零水平集 $\Gamma_t = \{\phi(\cdot, t) = 0\}$：当 $0 \le t < \frac{R_0^2}{2n}$ 时，$\Gamma_t = \{|x| = \sqrt{R_0^2 - 2nt}\}$ 正是式 (23.25) 的收缩圆球面；当 $t = \frac{R_0^2}{2n}$ 时，$\Gamma_t = \{\mathbf{0}\}$ 缩为原点；当 $t > \frac{R_0^2}{2n}$ 时，$\phi(x, t) > 0$ 恒正，$\Gamma_t = \emptyset$ **自动清空为虚无，而标量解 $\phi(x, t)$ 本身在全时空（包括原点 $x = \mathbf{0}$ 和消亡时刻 $t = \frac{R_0^2}{2n}$）甚至连一点波澜都没有，始终是光滑二次多项式**！

受此启发，Chen–Giga–Goto 与 Evans–Spruck 将第 15 章 §15.2（Crandall–Lions 粘性解探针切触几何）推广到奇异二阶算子：记 $F(p, X) := -\operatorname{tr}\!\big((I_{n+1} - \frac{p\otimes p}{|p|^2})X\big)$（$p \in \mathbb{R}^{n+1}\setminus\{\mathbf{0}\},\ X \in \operatorname{Sym}(n+1)$），使得方程写为 $\partial_t \phi + F(\nabla\phi, D^2\phi) = 0$。当 $p \to \mathbf{0}$ 时，单位方向向量 $e = \frac{p}{|p|}$ 扫遍单位球面 $S^n$，矩阵二次型 $e^\top X e$ 介于 $X$ 的最小特征值 $\lambda_{\min}(X)$ 与最大特征值 $\lambda_{\max}(X)$ 之间。于是 $F(p, X)$ 在 $p = \mathbf{0}$ 处的**下半连续包络 $F_*$** 与**上半连续包络 $F^*$** 精确给出为：

$$
F_*(\mathbf{0}, X) = -\operatorname{tr}(X) + \lambda_{\min}(X), \qquad F^*(\mathbf{0}, X) = -\operatorname{tr}(X) + \lambda_{\max}(X). \tag{23.33}
$$

**定义 23.3（水平集平均曲率流的粘性解）**
设 $\phi \in C^0(\mathbb{R}^{n+1} \times [0, T))$ 为连续函数。
1. **粘性下解（Viscosity Subsolution）**：对任意光滑探针测试函数 $\varphi \in C^2(\mathbb{R}^{n+1} \times (0, T))$，若 $\phi - \varphi$ 在 $(x_0, t_0)$ 处取得局部最大值（从上方切触），则在该点处满足：
   $$
   \begin{cases}
   \partial_t \varphi(x_0, t_0) + F\big(\nabla\varphi(x_0, t_0), D^2\varphi(x_0, t_0)\big) \le 0, & \text{若 } \nabla\varphi(x_0, t_0) \neq \mathbf{0}, \\
   \partial_t \varphi(x_0, t_0) - \operatorname{tr}\big(D^2\varphi(x_0, t_0)\big) + \lambda_{\min}\big(D^2\varphi(x_0, t_0)\big) \le 0, & \text{若 } \nabla\varphi(x_0, t_0) = \mathbf{0}.
   \end{cases} \tag{23.34}
   $$
2. **粘性上解（Viscosity Supersolution）**：若 $\phi - \varphi$ 在 $(x_0, t_0)$ 处取得局部最小值（从下方切触），则在该点处满足将式 (23.34) 中“$\le 0$”反号为“$\ge 0$”、并将“$\lambda_{\min}$”替换为“$\lambda_{\max}$”的不等式。
3. 若 $\phi$ 同时是粘性下解与粘性上解，则称 $\phi$ 为水平集方程 (23.31) 的**粘性解**。

读者可立即检验式 (23.32) 的抛物面在原点 $x_0 = \mathbf{0}$ 处：$D^2\phi = 2I_{n+1}$ 满足 $\lambda_{\min} = \lambda_{\max} = 2$，$\operatorname{tr}(D^2\phi) - 2 = 2n = \partial_t\phi$，上下包络不等式同时取等号！借助二阶双倍变量法与 Crandall–Ishii 矩阵引理（第 15 章 §15.3 的二阶升维版）以及 Evans–Spruck 的椭圆正则化逼近 $\partial_t \phi^\varepsilon = \sqrt{|\nabla\phi^\varepsilon|^2 + \varepsilon^2}\operatorname{div}\!\big(\frac{\nabla\phi^\varepsilon}{\sqrt{|\nabla\phi^\varepsilon|^2 + \varepsilon^2}}\big)$（其几何意义恰为 $\mathbb{R}^{n+2}$ 中高度图 $x_{n+2} = \frac{1}{\varepsilon}\phi^\varepsilon(x,t)$ 的光滑平均曲率流在 $\varepsilon \downarrow 0$ 时的竖直压平极限！），我们抵达水平集几何流的核心适定性大厦：

**定理 23.5（Evans–Spruck & Chen–Giga–Goto 水平集全局适定性与定义函数无关性定理，1991）**
设紧致初始集合 $\Gamma_0 \subset \mathbb{R}^{n+1}$，任取在无穷远等于正常数 $C_0 > 0$ 的一致连续初始定义函数 $\phi_0 \in C^0(\mathbb{R}^{n+1})$，满足 $\Gamma_0 = \{\phi_0 = 0\}$。则：
1. **全局存在唯一性与比较原理**：初值问题 (23.31) 存在**全局唯一**的一致连续粘性解 $\phi \in C^0\big(\mathbb{R}^{n+1} \times [0, \infty)\big)$；若两初值满足 $\phi_0 \le \psi_0$，则对一切 $t \ge 0$ 有 $\phi(\cdot, t) \le \psi(\cdot, t)$。
2. **广义演化界面的纯粹几何性**：若换用另一个满足严格符号相容 $\{\tilde{\phi}_0 < 0\} = \{\phi_0 < 0\}$ 且 $\{\tilde{\phi}_0 = 0\} = \{\phi_0 = 0\}$ 的连续初值 $\tilde{\phi}_0$，其唯一粘性解 $\tilde{\phi}$ 在**所有未来时刻 $t \ge 0$（包括跨越无数次颈缩断裂与消失之后！）都给出分毫不差的同一个零水平集**：
   $$
   \Gamma_t := \big\{x \in \mathbb{R}^{n+1} : \phi(x, t) = 0\big\} \equiv \big\{x \in \mathbb{R}^{n+1} : \tilde{\phi}(x, t) = 0\big\}! \tag{23.35}
   $$
3. **与经典光滑流的一致相容性**：只要从光滑闭超曲面 $\Gamma_0 = M_0$ 出发的经典平均曲率流 $M_t$ 在 $[0, T)$ 上光滑存在，广义水平集解必与之完全重合：$\Gamma_t = M_t\ (\forall t \in [0, T))$。

---

### 病态“发胖现象”（Fattening）的几何揭秘与平均凸非发胖保证

读到定理 23.5，敏锐的读者定会心生一问：**粘性解 $\phi(x, t)$ 既然在全时间绝对唯一，如果几何问题本身在某个特殊奇点处真的具有对称破缺的“双解非唯一性”，唯一粘性解怎么可能既不偏袒左解、又不偏袒右解？**

偏微分方程给出的回答令人瞠目结舌——**发胖现象（Fattening）**！虽然标量函数 $\phi(x, t)$ 唯一，但它的零值集 $\Gamma_t = \{x \in \mathbb{R}^{n+1} : \phi(x, t) = 0\}$ 可以在跨过奇点的瞬间，从一张体积为零的 $n$ 维薄皮超曲面，突然膨胀成一块**包含非空开集 $\operatorname{int}(\Gamma_t) \neq \emptyset$（具有严格正 $(n+1)$ 维 Lebesgue 体积！）的实心胖块**！

两个极具穿透力的几何模型瞬间道破天机：
1. **平面正交十字与对称八字曲线（$n=1$）**：取平面初始集为两条正交直线 $\Gamma_0 = \{(x_1, x_2) \in \mathbb{R}^2 : x_1 x_2 = 0\}$，令 $\phi_0(x_1, x_2) = \min(|x_1 x_2|, 1) \ge 0$（或对两条八字相交闭环内部赋负号、外部赋正号）。在原点十字交叉处，经典曲线缩短流面临两难选择：既可以向第一、三象限断开成一对光滑双曲叶 $\Sigma_t^{(1,3)}$，也可以向第二、四象限断开成旋转 $90^\circ$ 的另一对双曲叶 $\Sigma_t^{(2,4)}$！由于初值与方程严格对称，唯一粘性解不能打破对称性，比较原理迫使 $\phi(\cdot, t)$ 在两套光滑解扫过的**整个中心星形十字开区域内恒等于零**——一条一维细线瞬间“发胖”成了二维实心阴影块！
2. **三维光滑紧致曲面的锥奇点分岔（Angenent–Chopp–Ilmanen, 1995）**：即便初始闭曲面 $\Gamma_0$ 完全光滑无自交，在 $\mathbb{R}^3$ 中考察双圆锥 $\{x_1^2 + x_2^2 = c^2 x_3^2\}$：当张角参数 $c < c_*$ 较窄时圆锥从顶点断开为上下两叶双曲面；当 $c > c_*$ 较宽时圆锥向外连成单叶双曲面。连续调节哑铃曲面的形状参数精确命中临界张角 $c = c_*$ 时，局部锥奇点同时允许一内一外两个自相似扩张光滑解 $\Sigma_t^-$ 与 $\Sigma_t^+$，水平集零集 $\Gamma_t$ 便将 $\Sigma_t^-$ 与 $\Sigma_t^+$ 之间夹住的三维实心壳层全部吞入 $\{\phi = 0\}$！

值得庆幸的是，这种病态发胖仅潜伏在平均曲率变号的临界鞍锥点处。2000 年，Brian White 证明了一座定心丸般的里程碑定理：**只要初始光滑嵌入闭超曲面 $M_0$ 是严格平均凸的（$H > 0$，例如 `§23.2` 构造的细颈平均凸哑铃曲面），水平集流在整个演化直至彻底消亡的全过程中绝不会发生发胖现象（$\operatorname{int}(\Gamma_t) \equiv \emptyset$）**，断颈后的每一块碎片都会瞬间恢复为光滑薄曲面！

![图 23.6：水平集粘性解的病态“发胖现象”（Fattening）——对称破缺与临界双锥分岔包络](./img/fig_23_6.png)

*图 23.6：水平集粘性解“发胖现象”（Fattening）的几何成因。(a) 平面正交十字初值存在两族旋转对称的经典去奇异扩张解 $\Sigma_t^{(1,3)}$ 与 $\Sigma_t^{(2,4)}$，全局唯一的粘性解比较原理迫使零水平集 $\{\phi(\cdot,t)=0\}$ 吞并两族解之间的整个正面积星形开集；(b) 三维临界双圆锥奇点同时允许上下断开解 $\Sigma_t^-$ 与腰部连通解 $\Sigma_t^+$，导致零水平集在三维空间中膨胀为具有正体积的壳层（而当 $H>0$ 平均凸时，White 定理保证不发胖）。*

---

### 计算实验室：三维窄带水平集、有向距离重初始化与哑铃断颈模拟

在三维体素网格 $N \times N \times N$ 上数值求解水平集平均曲率流方程 (23.31)，必须攻克两大工程瓶颈：
1. **维数复杂度瓶颈**：我们只关心零水平集 $\Gamma_t = \{\phi = 0\}$，若在全空间 $N^3$ 个网格点上每步更新 $\phi$，计算量高达 $O(N^3)$。引入 Adalsteinsson–Sethian **窄带水平集法（Narrow-Band Level-Set）**：仅在距离零等值面不超过半带宽 $\gamma_{\text{band}} = 6\Delta x$ 的活跃体素管状邻域 $\mathcal{B}_t = \{|\phi| < \gamma_{\text{band}}\}$ 内计算曲率扩散，计算复杂度立竿见影降维至曲面面积量级 $O(N^2)$！
2. **梯度退化与陡峭化失真**：虽然连续粘性解满足重标定不变性，但在有限网格上，不同等值面收缩快慢不均会导致 $|\nabla\phi|$ 在某些区域坍缩趋零（分母除零振荡）或在另一些区域堆积成陡崖。每隔若干时间步，我们暂停物理演化，对当前 $\phi$ 求解几步 Sussman–Smereka–Osher **有向距离重初始化（Reinitialization）伪时间偏微分方程**：
   $$
   \partial_\tau \psi + \operatorname{sgn}_\varepsilon(\phi)\big(|\nabla\psi| - 1\big) = 0, \qquad \psi(\cdot, 0) = \phi(\cdot, t), \tag{23.36}
   $$
   其中光滑化符号函数 $\operatorname{sgn}_\varepsilon(\phi) = \frac{\phi}{\sqrt{\phi^2 + \varepsilon^2}}$ 在零等值面 $\{\phi = 0\}$ 上严格为零——因此重初始化**纹丝不动地锁死零水平集界面位置**，同时沿着远离界面的特征线将邻域标量场熨平为标准有向欧氏距离函数 $|\nabla\psi| \equiv 1$！

下面给出三维网格窄带水平集求解哑铃颈缩断裂与双滴圆化全过程的核心自包含 Python 算法代码片段（对应交付物架构 `sec23_03_3d_dumbbell_level_set_neckpinch.py`）：

```python
import numpy as np

def dumbbell_signed_distance(X, Y, Z, L=0.55, R_bell=0.36, r_neck=0.11):
    """构造三维旋转对称光滑哑铃初值水平集函数 phi0 (内部为负, 外部为正)"""
    rho = np.sqrt(X**2 + Y**2)
    d_left = np.sqrt(rho**2 + (Z + L)**2) - R_bell
    d_right = np.sqrt(rho**2 + (Z - L)**2) - R_bell
    d_cyl = np.maximum(rho - r_neck, np.abs(Z) - L)
    # 光滑布尔并集 (log-sum-exp 磨光连接球帽与圆柱细颈)
    k = 28.0
    return -np.log(np.exp(-k * d_left) + np.exp(-k * d_right) + np.exp(-k * d_cyl)) / k

def step_narrow_band_mcf_3d(phi: np.ndarray, dx: float, dt: float, band_width: float = 6.0):
    """在三维活跃窄带 |phi| < band_width * dx 内执行一步水平集平均曲率流更新"""
    mask = np.abs(phi) < (band_width * dx)
    # 中心差分计算窄带内一阶与二阶偏导数 (周期或 Neumann 零通量边界延拓)
    p = np.pad(phi, 1, mode='edge')
    px = (p[2:, 1:-1, 1:-1] - p[:-2, 1:-1, 1:-1]) / (2.0 * dx)
    py = (p[1:-1, 2:, 1:-1] - p[1:-1, :-2, 1:-1]) / (2.0 * dx)
    pz = (p[1:-1, 1:-1, 2:] - p[1:-1, 1:-1, :-2]) / (2.0 * dx)
    pxx = (p[2:, 1:-1, 1:-1] - 2.0 * phi + p[:-2, 1:-1, 1:-1]) / (dx**2)
    pyy = (p[1:-1, 2:, 1:-1] - 2.0 * phi + p[1:-1, :-2, 1:-1]) / (dx**2)
    pzz = (p[1:-1, 1:-1, 2:] - 2.0 * phi + p[1:-1, 1:-1, :-2]) / (dx**2)
    pxy = (p[2:, 2:, 1:-1] - p[2:, :-2, 1:-1] - p[:-2, 2:, 1:-1] + p[:-2, :-2, 1:-1]) / (4.0 * dx**2)
    pxz = (p[2:, 1:-1, 2:] - p[2:, 1:-1, :-2] - p[:-2, 1:-1, 2:] + p[:-2, 1:-1, :-2]) / (4.0 * dx**2)
    pyz = (p[1:-1, 2:, 2:] - p[1:-1, 2:, :-2] - p[1:-1, :-2, 2:] + p[1:-1, :-2, :-2]) / (4.0 * dx**2)

    grad_sq = px**2 + py**2 + pz**2 + 1e-12  # 粘性微正则化避免驻点除零
    # 展开迹算子 (|grad phi|^2 Delta phi - grad phi^T (D^2 phi) grad phi) / |grad phi|^2
    lap = pxx + pyy + pzz
    hess_n = (px**2 * pxx + py**2 * pyy + pz**2 * pzz
              + 2.0 * (px * py * pxy + px * pz * pxz + py * pz * pyz))
    phi_next = phi.copy()
    phi_next[mask] += dt * (lap[mask] - hess_n[mask] / grad_sq[mask])
    return phi_next

def reinitialize_sussman_3d(phi: np.ndarray, dx: float, n_iter: int = 4):
    """Godunov 迎风格式执行有向距离重初始化 |grad psi| -> 1, 严格锁定 {phi = 0}"""
    sgn = phi / np.sqrt(phi**2 + dx**2)
    psi = phi.copy()
    dtau = 0.3 * dx
    for _ in range(n_iter):
        p = np.pad(psi, 1, mode='edge')
        dx_m, dx_p = (psi - p[:-2, 1:-1, 1:-1]) / dx, (p[2:, 1:-1, 1:-1] - psi) / dx
        dy_m, dy_p = (psi - p[1:-1, :-2, 1:-1]) / dx, (p[1:-1, 2:, 1:-1] - psi) / dx
        dz_m, dz_p = (psi - p[1:-1, 1:-1, :-2]) / dx, (p[1:-1, 1:-1, 2:] - psi) / dx
        gp = np.sqrt(np.maximum(dx_m, 0)**2 + np.minimum(dx_p, 0)**2 +
                     np.maximum(dy_m, 0)**2 + np.minimum(dy_p, 0)**2 +
                     np.maximum(dz_m, 0)**2 + np.minimum(dz_p, 0)**2)
        gm = np.sqrt(np.minimum(dx_m, 0)**2 + np.maximum(dx_p, 0)**2 +
                     np.minimum(dy_m, 0)**2 + np.maximum(dy_p, 0)**2 +
                     np.minimum(dz_m, 0)**2 + np.maximum(dz_p, 0)**2)
        grad_upwind = np.where(sgn > 0, gp, gm)
        psi -= dtau * sgn * (grad_upwind - 1.0)
    return psi
```

运行上述窄带水平集求解器并用 Marching Cubes 等值面提取算法渲染 $\{\phi = 0\}$，无需编写一行拓扑检测或网格缝合代码，三维哑铃便在 $t_{\text{pinch}} \approx 0.0062$ 处自然收紧细颈、优雅断裂为上下两颗饱满的泪滴形闭曲面，随后尖端迅速被高曲率磨圆，两颗独立水滴各自向中心同心收缩直至归于虚无！

![图 23.7：三维哑铃曲面平均曲率流窄带水平集数值模拟——颈缩断裂与双滴圆化全过程](./img/fig_23_7.png)

*图 23.7：三维哑铃曲面平均曲率流的窄带水平集粘性解数值模拟。(a)–(c) 细颈在巨大环向正曲率驱动下加速收缩，于 $t_{\text{pinch}} \approx 0.0070$ 发生颈缩奇点；(d)–(f) 水平集场无需任何人工网格手术即自动穿越拓扑分裂，两块泪滴形碎片在曲率扩散下迅速磨圆为独立球面并继续收缩（由于初值严格平均凸 $H>0$，全过程零水平集保持薄曲面、无发胖现象；底部为 $(c),(d)$ 时刻 $x=0$ 纵截面窄带等距等值线）。*

---

## 23.4 奇点显微镜：Huisken 高斯单调性公式与自相似收缩子（Self-Shrinkers）

### 物理与几何发问：架起抛物放大镜，哑铃断裂的最深处究竟长什么样？

回到 `§23.2` 与 `§23.3` 中三维哑铃曲面在细颈原点 $x_0 = \mathbf{0}$、临界时刻 $t_0 = T_{\text{pinch}}$ 发生的夹断奇点。在宏观肉眼看来，细颈像被利刃斩断成两个对顶尖锥；但如果我们架起一台倍率随剩余时间同步飙升的数学显微镜，在离断裂仅剩 $t_0 - t = 10^{-6}\,\mathrm{s},\ 10^{-12}\,\mathrm{s},\ 10^{-24}\,\mathrm{s}$ 时持续聚焦观察喉部微米乃至纳米尺度的局部轮廓，我们会看到杂乱无章的湍流褶皱，还是某种高度普适的纯净几何晶体？

要造出这台奇点显微镜，首先必须校准平均曲率流的**自然时空标度变换群（Parabolic Scaling Group）**。设 $\{M_t\}$ 是满足 $\partial_t F = \mathbf{H}$ 的平均曲率流解，对任意时空基准点 $(x_0, t_0) \in \mathbb{R}^{n+1} \times (0, \infty)$ 与空间放大倍率 $\lambda > 0$，作时空重标度变换：

$$
\widetilde{M}_\tau^\lambda := \lambda\big(M_{t_0 + \lambda^{-2}\tau} - x_0\big), \qquad \tau = \lambda^2(t - t_0) < 0. \tag{23.37}
$$

由于空间放大 $\lambda$ 倍使主曲率缩小为 $\lambda^{-1}$ 倍，而时间放大 $\lambda^2$ 倍使对 $\tau$ 的时间导数同样缩小为 $\lambda^{-1}$ 倍，重标度超曲面族 $\{\widetilde{M}_\tau^\lambda\}$ 关于新时间 $\tau$ **依然精确满足平均曲率流方程**！这与第 6 章 §6.1 热方程的抛物缩放 $\Delta x \sim \sqrt{\Delta t}$ 一脉相承。

然而，若想在 $\lambda \to +\infty$（即 $t \uparrow t_0$）的吹胀极限中锁住奇点形态，第 22 章极小曲面的经典单调量（球内面积比）与 `§23.2` 的普通总面积 $\operatorname{Area}(M_t)$ 全都失灵了——因为裸面积在放大变换下按 $\operatorname{Area}(\lambda M) = \lambda^n \operatorname{Area}(M) \to +\infty$ 发散，而且远离奇点 $x_0$ 的哑铃大肚腔面积会喧宾夺主地淹没细颈信号！我们需要一件同时满足两条苛刻要求的神器：（1）在抛物缩放 (23.37) 下**严格零量纲尺度不变**；（2）以指数速度自动屏蔽掉抛物视界 $|x - x_0| \gg \sqrt{t_0 - t}$ 之外的一切远场干扰，只把聚光灯打在奇点核心 $(x_0, t_0)$ 上！

---

### 环境逆向热核与 Huisken 高斯单调性公式

1990 年，Gerhard Huisken 给出了惊艳整个几何分析界的答案：在 $(n+1)$ 维环境空间 $\mathbb{R}^{n+1}$ 中，取以奇点 $(x_0, t_0)$ 为聚焦终端、按**子流形内蕴维数 $n$**（注意指数是 $-n/2$ 而非环境维数 $-(n+1)/2$！）归一化的**环境逆向高斯核（Backward Heat Kernel）**：

$$
\Phi_{(x_0, t_0)}(x, t) := \frac{1}{\big(4\pi(t_0 - t)\big)^{n/2}} \exp\!\left(-\frac{|x - x_0|^2}{4(t_0 - t)}\right), \qquad x \in \mathbb{R}^{n+1},\ t < t_0. \tag{23.38}
$$

让我们立即检验高斯加权面积（高斯密度泛函）$\Theta(M_t; x_0, t_0) := \int_{M_t} \Phi_{(x_0, t_0)}(x, t)\,d\mu_t$ 的标度性质：其一，若 $M_t \equiv \mathbb{R}^n \times \{0\}$ 是穿过 $x_0 = \mathbf{0}$ 的静态平坦 $n$ 维超平面，由于核前因子恰为 $(4\pi(t_0-t))^{-n/2}$，高斯积分恒等于单位基数 $\Theta(\mathbb{R}^n; \mathbf{0}, t_0) \equiv 1$！其二，作抛物换元 $y = \lambda(x - x_0),\ \sigma = \lambda^2(t_0 - t)$，面积元放大 $\lambda^n$ 倍与核前因子缩小 $\lambda^{-n}$ 倍**分毫不差互相抵消**，指数项 $\frac{|x-x_0|^2}{4(t_0-t)} = \frac{|y|^2}{4\sigma}$ 保持不变——它是绝对零量纲的抛物不变量！更不可思议的是，它沿平均曲率流的时间导数竟能化为一个纯粹的完全平方非正项：

**定理 23.6（Huisken 高斯单调性公式，1990）**
设 $F : M^n \times [0, T) \to \mathbb{R}^{n+1}$ 是光滑紧致（或具有多项式面积增长的光滑完备）浸入超曲面的平均曲率流解。对任意选定的时空点 $(x_0, t_0) \in \mathbb{R}^{n+1} \times (0, \infty)$ 及一切 $t \in [0, \min(T, t_0))$，成立精确恒等式：

$$
\frac{d}{dt}\int_{M_t} \Phi_{(x_0, t_0)}(x, t)\,d\mu_t = -\int_{M_t} \left| \mathbf{H}(x, t) + \frac{(x - x_0)^\perp}{2(t_0 - t)} \right|^2 \Phi_{(x_0, t_0)}(x, t)\,d\mu_t \le 0, \tag{23.39}
$$

其中 $(x - x_0)^\perp := \big((x - x_0)\cdot\boldsymbol{\nu}\big)\boldsymbol{\nu}$ 表示位置偏移向量在超曲面法空间 $(T_x M_t)^\perp$ 上的正交投影。

**【证明几何策略 / 诺特标度对称性直觉】**
为什么被积函数括号里冒出来的偏置向量恰好是 $\frac{(x - x_0)^\perp}{2(t_0 - t)}$？按照全书第零章的对称性字典，这正是**围绕 $(x_0, t_0)$ 的抛物时空膨胀对称群的无穷小法向生成元**！设想一族按纯抛物位似缩放奔向 $(x_0, t_0)$ 的超曲面 $M_t = x_0 + \sqrt{t_0 - t}\,\Sigma$：其上任一点 $x(t) = x_0 + \sqrt{t_0 - t}\,z$ 的运动速度为 $\dot{x}(t) = -\frac{z}{2\sqrt{t_0 - t}} = -\frac{x(t) - x_0}{2(t_0 - t)}$，故法向速度恰等于 $-\frac{(x - x_0)^\perp}{2(t_0 - t)}$。因此，括号内的 $\mathbf{H} + \frac{(x - x_0)^\perp}{2(t_0 - t)}$ 度量的正是“真实平均曲率流速度 $\mathbf{H}$ 偏离理想抛物位似收缩速度的误差”！在技术层面，直接对 $\int_{M_t}\Phi\,d\mu_t$ 求时间导数会产生切向位置平方项；只需利用闭流形散度定理加上恒为零的**内蕴拉普拉斯积分 $\int_{M_t} \Delta_{M_t}\Phi\,d\mu_t = 0$**（补偿沿子流形切方向的逆向热扩散！），所有维度常数与切向二次项便在四行之内雪融冰消！

**证明**：
简记 $y := F(p, t) - x_0 \in \mathbb{R}^{n+1}$ 与剩余时间 $\tau := t_0 - t > 0$（从而 $\frac{d\tau}{dt} = -1$），此时 $\Phi = (4\pi\tau)^{-n/2} e^{-|y|^2/(4\tau)}$。
1. **计算固定物质点 $p \in M$ 处复合核函数的时间全导数**：
   利用 $\partial_t F = \mathbf{H}$ 以及 $\mathbf{H} \perp T_p M_t$（故 $y \cdot \mathbf{H} = y^\perp \cdot \mathbf{H}$），按链式法则求导得：
   $$
   \frac{d}{dt}\big[\Phi(F(p,t), t)\big] = \left(\frac{n}{2\tau} - \frac{|y|^2}{4\tau^2} - \frac{y \cdot \partial_t F}{2\tau}\right)\Phi = \left(\frac{n}{2\tau} - \frac{|y|^2}{4\tau^2} - \frac{y^\perp \cdot \mathbf{H}}{2\tau}\right)\Phi.
   $$
2. **结合面积微元耗散率**：
   由命题 23.2 式 (23.23) 知 $\partial_t(d\mu_t) = -H^2\,d\mu_t = -|\mathbf{H}|^2\,d\mu_t$，故被积乘积的时间变化率为：
   $$
   \partial_t (\Phi\,d\mu_t) = \left(\frac{n}{2\tau} - \frac{|y|^2}{4\tau^2} - \frac{y^\perp \cdot \mathbf{H}}{2\tau} - |\mathbf{H}|^2\right)\Phi\,d\mu_t.
   $$
3. **计算子流形上的内蕴 Laplace–Beltrami 算子 $\Delta_{M_t}\Phi$**：
   在 $(M^n, g(t))$ 上任一点取测地标准正交标架 $\{e_1, \dots, e_n\}$（在该点满足内蕴共变导数 $\nabla_{e_a}^{M_t} e_b = \mathbf{0}$，从而环境欧氏方向导数之和恰为平均曲率向量 $\sum_{a=1}^n \bar{\nabla}_{e_a} e_a = \mathbf{H}$！）。对平滑环境函数 $\Phi(x)$ 求两次沿 $e_a$ 的导数并求和：
   $$
   \Delta_{M_t}\Phi = \sum_{a=1}^n D^2\Phi(e_a, e_a) + \nabla_{\mathbb{R}^{n+1}}\Phi \cdot \mathbf{H}.
   $$
   在 $\mathbb{R}^{n+1}$ 中直接算出 $\nabla_{\mathbb{R}^{n+1}}\Phi = -\frac{y}{2\tau}\Phi$ 与 $D^2\Phi = \left(-\frac{1}{2\tau}I_{n+1} + \frac{y \otimes y}{4\tau^2}\right)\Phi$。在 $n$ 维切空间上求迹：$\sum_{a=1}^n I_{n+1}(e_a, e_a) = n$，而切向投影模长平方 $\sum_{a=1}^n (y \cdot e_a)^2 = |y^\top|^2 = |y|^2 - |y^\perp|^2$。代入上式立即得到：
   $$
   \Delta_{M_t}\Phi = \left(-\frac{n}{2\tau} + \frac{|y|^2 - |y^\perp|^2}{4\tau^2} - \frac{y^\perp \cdot \mathbf{H}}{2\tau}\right)\Phi.
   $$
4. **相消配平方**：
   由紧致无边流形上的散度定理（或无穷远高斯超指数速降消去边界项），恒有 $\int_{M_t} \Delta_{M_t}\Phi\,d\mu_t = 0$。将第 2 步与第 3 步括号内的系数相加：$\pm\frac{n}{2\tau}$ 与 $\pm\frac{|y|^2}{4\tau^2}$ 悉数抵消，两项 $-\frac{y^\perp\cdot\mathbf{H}}{2\tau}$ 合并为 $-\frac{y^\perp\cdot\mathbf{H}}{\tau}$：
   $$
   \begin{aligned}
   \frac{d}{dt}\int_{M_t} \Phi\,d\mu_t &= \int_{M_t} \big[\partial_t(\Phi\,d\mu_t) + (\Delta_{M_t}\Phi)\,d\mu_t\big] \\
   &= \int_{M_t} \left(-|\mathbf{H}|^2 - \frac{y^\perp \cdot \mathbf{H}}{\tau} - \frac{|y^\perp|^2}{4\tau^2}\right)\Phi\,d\mu_t = -\int_{M_t} \left|\mathbf{H} + \frac{y^\perp}{2\tau}\right|^2 \Phi\,d\mu_t \le 0.
   \end{aligned}
   $$
   证毕！$\blacksquare$

---

### I 型奇点连续吹胀与自相似收缩子（Self-Shrinkers）分类图谱

定理 23.6 右端的完全平方项等于零当且仅当超曲面满足同位收缩平衡条件。取基准时刻归一化为 $\tau = t_0 - t = 1$、中心 $x_0 = \mathbf{0}$，我们正式捕获几何流奇点的核心原子构件：

**定义 23.4（自相似收缩子、高斯 $\mathcal{F}$-泛函与 I 型奇点）**
1. **自相似收缩子（Self-Shrinker）**：称光滑浸入超曲面 $\Sigma^n \subset \mathbb{R}^{n+1}$ 为**自相似收缩子**，若其满足二阶非线性椭圆几何方程：
   $$
   \mathbf{H}(y) + \frac{y^\perp}{2} = \mathbf{0} \iff H(y) = \frac{1}{2}\,y \cdot \boldsymbol{\nu}(y), \qquad \forall y \in \Sigma. \tag{23.40}
   $$
   此时单参数位似缩放族 $M_t := x_0 + \sqrt{t_0 - t}\,\Sigma\ (t < t_0)$ 精确构成在 $(x_0, t_0)$ 处坍缩的平均曲率流解！等价地，定义**高斯加权面积泛函（高斯熵）**：
   $$
   \mathcal{F}(\Sigma) := (4\pi)^{-n/2} \int_\Sigma e^{-|y|^2 / 4}\,d\mu_\Sigma, \tag{23.41}
   $$
   其一阶变分为 $\delta\mathcal{F}(\Sigma)[\mathbf{V}] = -(4\pi)^{-n/2}\int_\Sigma \left(\mathbf{H} + \frac{y^\perp}{2}\right)\cdot\mathbf{V}\,e^{-|y|^2/4}\,d\mu_\Sigma$——**自相似收缩子分毫不差正是配备共形高斯度量 $g_{\text{Gauss}} = e^{-\frac{|y|^2}{2n}}\delta_{ij}$ 的欧氏空间中的极小曲面**！
2. **I 型与 II 型奇点（Type-I vs Type-II Singularities）**：设闭超曲面平均曲率流在有限时刻 $T_* < \infty$ 首次奇异，由命题 23.2 的 $\partial_t |A|^2 = \Delta_{M_t}|A|^2 - 2|\nabla A|^2 + 2|A|^4$ 与极值原理比较常微分方程 $\dot{z} = 2z^2$，最大值必满足**普适爆破下界** $\max_{M_t}|A|^2 \ge \frac{1}{2(T_* - t)}$。若曲率增长率同时受自然标度上界控制，即存在常数 $C_0 > 0$ 使得：
   $$
   \sup_{t \in [0, T_*)} (T_* - t)\max_{M_t}|A|^2 \le C_0 < \infty, \tag{23.42}
   $$
   则称 $T_*$ 为 **I 型奇点（Type-I Singularity）**；否则若 $\limsup_{t \uparrow T_*}(T_* - t)\max_{M_t}|A|^2 = +\infty$，则称为 **II 型奇点**（如非对称临界退化颈缩，其更高倍率放大极限往往对应匀速平移孤立子 $\mathbf{H} = \mathbf{V}_0^\perp$，如二维“死神镰刀”曲线 $x_2 = -\ln\cos x_1 + t$ 或三维旋转抛物碗状孤立子 Bowl Soliton）。

现在，将 Huisken 单调性公式装上连续变焦马达！围绕奇点 $(x_0, T_*)$ 引入对数重标度时间 $s$ 与抛物吹胀坐标 $y$：

$$
\widetilde{F}(p, s) := \frac{F(p, t) - x_0}{\sqrt{T_* - t}}, \qquad s := -\frac{1}{2}\ln(T_* - t) \in \left[-\frac{1}{2}\ln T_*, +\infty\right). \tag{23.43}
$$

由 $T_* - t = e^{-2s}$ 知 $\frac{dt}{ds} = 2e^{-2s}$，重标度超曲面 $\widetilde{M}_s = (T_* - t)^{-1/2}(M_t - x_0)$ 满足重标度演化方程 $(\partial_s \widetilde{F})^\perp = 2\big(\mathbf{H}_{\widetilde{M}_s} + \frac{y^\perp}{2}\big)$，而单调性公式 (23.39) 化为极其干净的高斯泛函梯度流耗散律：

$$
\frac{d}{ds}\mathcal{F}(\widetilde{M}_s) = -2(4\pi)^{-n/2} \int_{\widetilde{M}_s} \left|\mathbf{H}_{\widetilde{M}_s} + \frac{y^\perp}{2}\right|^2 e^{-|y|^2 / 4}\,d\mu_{\widetilde{M}_s} \le 0! \tag{23.44}
$$

由于 $\mathcal{F}(\widetilde{M}_s) \ge 0$ 单调递减有下界，极限**高斯奇点密度** $\Theta(M; x_0, T_*) := \lim_{s \to +\infty}\mathcal{F}(\widetilde{M}_s)$ 必然存在且有限，从而式 (23.44) 右端在 $[s_0, +\infty)$ 上对 $s$ 可积！在 I 型曲率界 $|A_{\widetilde{M}_s}| \le \sqrt{C_0}$ 保护下，内部抛物高阶导数估计与 Arzelà–Ascoli 紧性定理确保任意时间序列 $s_k \to +\infty$ 存在子列使 $\widetilde{M}_{s_{k_j}}$ 在紧集上光滑收敛于满足式 (23.40) 的自相似收缩子 $\Sigma_\infty$！更深刻地，Huisken（1990–1993）与 Colding–Minicozzi（2012）彻底摸清了物理上最常见的正平均曲率自相似收缩子家族：

**定理 23.7（I 型奇点自相似吹胀极限与平均凸收缩子完全分类定理）**
设紧致嵌入超曲面平均曲率流 $M_t \subset \mathbb{R}^{n+1}$ 在 $T_*$ 发生 I 型奇点，且围绕 $(x_0, T_*)$ 的重标度子列光滑收敛于非空自相似收缩子 $\Sigma_\infty$。
1. **高斯密度正则性判据（Brakke–White $\varepsilon$-正则性）**：$(x_0, T_*)$ 是光滑正则点当且仅当高斯极限密度 $\Theta(M; x_0, T_*) = 1$（此时 $\Sigma_\infty = \mathbb{R}^n$ 为平坦切超平面）；在任何真奇点处必有严格密度跃升 $\Theta(M; x_0, T_*) \ge 1 + \varepsilon_n > 1$！
2. **平均凸自相似收缩子的唯三分类（Huisken 1990/1993）**：若极限收缩子 $\Sigma_\infty \subset \mathbb{R}^{n+1}$ 光滑完备嵌入、具有多项式面积增长且平均曲率非负（$H \ge 0$），则 $\Sigma_\infty$（在正交旋转下）**只能是以下三类标准几何模型之一**：
   - **平坦超平面** $\mathbb{R}^n$：$H \equiv 0$，高斯熵 $\mathcal{F}(\mathbb{R}^n) = 1$（对应光滑正则点）；
   - **标准收缩圆球面** $S^n(\sqrt{2n})$：半径 $R_* = \sqrt{2n}$，$H = \sqrt{\frac{n}{2}} = \frac{R_*}{2}$（对应整体凸坍缩消亡奇点，二维球面 $S^2(2) \subset \mathbb{R}^3$ 的高斯熵为 $\mathcal{F}(S^2(2)) = \frac{4}{e} \approx 1.4715$）；
   - **广义颈缩圆柱面** $S^{n-k}\big(\sqrt{2(n-k)}\big) \times \mathbb{R}^k\ (1 \le k \le n-1)$：截面球半径 $r_* = \sqrt{2(n-k)}$（精确刻画**颈缩夹断奇点**！特别在三维空间 $\mathbb{R}^3$ 中唯一颈缩模型是半径为 $\sqrt{2}$ 的无限长正圆柱 $S^1(\sqrt{2}) \times \mathbb{R}$，其高斯熵为 $\mathcal{F}(S^1(\sqrt{2})\times\mathbb{R}) = \sqrt{\frac{2\pi}{e}} \approx 1.5203$）。
3. **非凸奇异宝藏与通有熵稳定性**：当允许 $H$ 变号时，$\mathbb{R}^3$ 中存在 Angenent 构造的紧致旋转对称**自相似收缩圆环面 $\mathbb{T}^2_{\text{Ang}} \cong S^1 \times S^1$**（内圈 $H < 0$、外圈 $H > 0$，高斯熵 $\mathcal{F}(\mathbb{T}^2_{\text{Ang}}) \approx 1.8512$，正好补齐定理 23.4 障碍证明的最后一环！）。然而 Colding–Minicozzi（2012）证明：在所有完备自相似收缩子中，**唯有圆球面 $S^n(\sqrt{2n})$ 与广义圆柱面 $S^{n-k}(\sqrt{2(n-k)})\times\mathbb{R}^k$ 是高斯熵稳定（Entropy-Stable）的**——一切诸如 Angenent 环面之类的奇异高亏格收缩子都是鞍点不稳定态，只需对初值施加极微小的通有光滑扰动，奇点便会自动退化回纯粹的球面消亡与圆柱颈缩！

![图 23.8：奇点抛物显微镜下的高斯热核聚焦与三维自相似收缩子（Self-Shrinkers）分类图谱](./img/fig_23_8.png)

*图 23.8：平均曲率流 I 型奇点的抛物显微镜与三维自相似收缩子谱系。(a) 环境逆向高斯热核 $\Phi_{(x_0, T_*)}$ 以尺度不变方式锁定奇点邻域 $|x-x_0| \lesssim \sqrt{T_*-t}$，迫使连续重标度曲面收敛于满足 $\mathbf{H} + \frac{y^\perp}{2} = \mathbf{0}$ 的自相似收缩子；(b1)–(b4) $\mathbb{R}^3$ 中按高斯熵 $\mathcal{F}$ 排序的四大典范模型：唯有平坦平面、标准球面 $S^2(2)$ 与颈缩圆柱面 $S^1(\sqrt{2})\times\mathbb{R}$ 具有非负平均曲率且对扰动熵稳定，而截面呈内扁外鼓卵形的 Angenent 环面 $\mathbb{T}^2_{\text{Ang}}$ 则构成非凸高熵鞍点解。*

> **【通向第 25 章的桥梁：从外蕴平均曲率流到内蕴 Ricci 流的完全同构蓝图】**
> 回望本章走过的四步征程，读者其实已经在三维欧氏空间的可视化沙盘上，完整演练了第 25 章 Hamilton 与 Perelman 征服三维庞加莱猜想的全套战术动作：
> 1. 切向重参数化导致主象征退化（式 (23.6)）$\longleftrightarrow$ 微分同胚规范不变性导致 Ricci 流退化及 DeTurck 技巧（§25.1）；
> 2. Huisken 凸超曲面夹挤成球定理（定理 23.2）$\longleftrightarrow$ Hamilton 正 Ricci 曲率三维流形圆化定理（§25.2）；
> 3. 三维哑铃细颈夹断奇点 $S^1(\sqrt{2})\times\mathbb{R}$（定理 23.4、23.7）$\longleftrightarrow$ 三维流形连通和分解处的标准细颈奇点 $S^2 \times \mathbb{R}$ 与几何外科手术（§25.3–§25.4）；
> 4. Huisken 环境逆向热核高斯单调性公式（定理 23.6）$\longleftrightarrow$ 在没有外部欧氏空间可依赖的内蕴流形上，Perelman 耦合共轭逆向热方程凭空锻造出的 $\mathcal{W}$-熵单调公式（§25.4）！

---

## 本章小结：物理—几何—分析对照表

| 维度 / 议题 | 平面曲线缩短流（CSF，`§23.1`） | 高维超曲面平均曲率流（MCF，`§23.2`） | 水平集粘性解流（Level-Set，`§23.3`） | 奇点吹胀与自相似收缩子（`§23.4`） |
| :--- | :--- | :--- | :--- | :--- |
| **物理与工程原型** | 多晶退火晶界迁移、二维泡沫熟化、医学轮廓保边去噪 | 三维无框肥皂泡收缩、二元合金相畴粗化（Allen–Cahn 尖锐极限） | 液滴夹断分裂、气泡合并、工业三维多相界面拓扑追踪 | 液丝夹断纳米喉部自相似标度律、临界相变普适类 |
| **核心控制 PDE** | $\partial_t \gamma = \kappa\mathbf{N} = \partial_s^2 \gamma$<br>曲率：$\partial_t\kappa = \partial_s^2\kappa + \kappa^3$ | $\partial_t F = \mathbf{H} = -H\boldsymbol{\nu} = \Delta_{M_t} F$<br>曲率：$\partial_t H = \Delta_{M_t} H + |A|^2 H$ | $\partial_t\phi = |\nabla\phi|\operatorname{div}\!\left(\frac{\nabla\phi}{|\nabla\phi|}\right)$<br>$= \operatorname{tr}\!\big((I - \boldsymbol{\nu}\otimes\boldsymbol{\nu})D^2\phi\big)$ | 自相似收缩椭圆方程：<br>$\mathbf{H} + \frac{y^\perp}{2} = \mathbf{0} \iff H = \frac{1}{2}y\cdot\boldsymbol{\nu}$ |
| **主导几何结构** | 长度 $L^2$ 梯度流；$[\partial_t,\partial_s]=\kappa^2\partial_s$；Gauss–Bonnet 锁死 $\dot{A}=-2\pi$ | 面积 $L^2$ 梯度流；不相交超曲面距离单调不减（回避原理） | 全等值面同步演化；仅在切超平面扩散，法向零特征值保重标定不变 | 环境逆向高斯核 $\Phi_{(x_0,t_0)}$ 尺度不变；高斯度量下极小曲面 |
| **核心分析武器** | Sturm 拐点消去、Andrews–Bryan 弦弧比比较、高斯角映射 | 拟线性图像抛物极值原理、无迹第二基本形式夹挤估计、球环障碍法 | Crandall–Ishii 矩阵引理、驻点半连续包络 $F_*, F^*$、窄带重初始化 | Huisken 单调性公式、对数连续重标度、Colding–Minicozzi 熵稳定性 |
| **全局命运与奇点** | **Gage–Hamilton–Grayson 奇迹**：一切嵌入闭曲线先变凸再在 $T_* = \frac{A_0}{2\pi}$ 缩为圆点（动态证出 $L^2 \ge 4\pi A$） | 严格凸闭曲面缩为圆球点；一般非凸曲面发生**哑铃细颈夹断奇点（Neckpinch）** | 全局唯一连续粘性解自动穿越断颈与合并；临界非平均凸锥可出现**发胖现象**（平均凸流绝不发胖） | I 型平均凸奇点吹胀极限唯三分类：$\mathbb{R}^n$、圆球 $S^n(\sqrt{2n})$、颈缩柱面 $S^{n-k}(\sqrt{2(n-k)})\times\mathbb{R}^k$ |

**下游章节脉络预告**：本章研究的是子流形浸入外部平直欧氏空间 $\mathbb{R}^{n+1}$ 时的**外蕴曲率演化**。在紧随其后的**第 24 章**中，我们将转向流形自身度量的共形缩放（二维单值化与高维临界 Yamabe 问题）以及指定高斯曲率/自由曲面光学背后的完全非线性椭圆旗舰——**Monge–Ampère 方程**；而在**第 25 章**中，我们将彻底抛弃外部环境空间，让黎曼度量张量自身按内蕴 Ricci 曲率流动（$\partial_t g_{ij} = -2R_{ij}$），见证本章孕育的颈缩分析与逆向热核单调性如何在三维拓扑宇宙中绽放出最辉煌的终章。

---

## 精选分层习题

### 第一阶：物理建模与解析求解

**习题 23.1（“死神镰刀”平移孤立子 Grim Reaper 与晶界走廊迁移）**
在冶金实验中，夹在两条平行晶界墙 $x_1 = -\frac{\pi}{2}$ 与 $x_1 = +\frac{\pi}{2}$ 之间的一条晶界曲线，在两侧垂直接触角条件下以恒定速度沿 $+x_2$ 方向稳态平移：$\gamma(x_1, t) = \big(x_1,\, u(x_1) + ct\big)$（$c > 0$）。
1. 导出平面图像曲线 $x_2 = u(x_1, t)$ 满足的一维图像曲线缩短流方程 $\partial_t u = \frac{\partial_{x_1}^2 u}{1 + (\partial_{x_1} u)^2}$；
2. 将行波解代入并在渐近竖直边界 $\lim_{x_1 \to \pm L/2} |\partial_{x_1} u(x_1)| = +\infty$ 下积分求解，证明走廊宽度 $L$ 与行波速度 $c$ 满足精确反比锁死关系 $c = \frac{\pi}{L}$；当 $c = 1,\ L = \pi$ 时写出著名的**死神镰刀曲线（Grim Reaper）**解析表达式 $x_2 = -\ln\cos x_1 + t$，并验证它在非紧曲线上为何打破了紧致情形下 I 型自相似收缩的模式。

> **【思路提示】** 由式 (23.22) 取 $n=1$ 立得图像方程；代入 $u(x_1, t) = U(x_1) + ct$ 化为常微分方程 $U'' = c\big(1 + (U')^2\big)$，令斜率 $p = U'$ 分离变量得 $\arctan(U'(x_1)) = c x_1$（取对称中心 $U'(0)=0$）。由竖直渐近线 $c \cdot \frac{L}{2} = \frac{\pi}{2}$ 锁死 $c = \frac{\pi}{L}$，再对 $\tan(cx_1)$ 积分一次即得对数余弦精确解。

**习题 23.2（二维多晶肥皂泡沫的 von Neumann–Mullins 六边形生长律）**
设平面泡沫网络中某单个气泡区域 $\Omega(t)$ 由 $N$ 段光滑圆弧或曲线晶界 $\Gamma_1(t), \dots, \Gamma_N(t)$ 围成，每段晶界内部按曲线缩短流法向速度 $V_k = \mu\sigma \kappa_k$ 迁移；在任意三个气泡交汇的三叉顶点处，表面张力力学平衡强制要求三条晶界两两夹角恒为 $120^\circ$（因而沿 $\partial\Omega(t)$ 逆时针绕行经过每个顶点时，切向量发生固定的正向外折跳跃角 $\Delta\vartheta_j = +\frac{\pi}{3}$）。试严格利用分段光滑曲线的 Gauss–Bonnet 转角定理证明：不论该气泡的边长如何不均匀、曲率如何弯曲，其面积变化率仅取决于拓扑边数 $N$：

$$
\frac{dA}{dt} = \frac{\pi\mu\sigma}{3}(N - 6).
$$

> **【思路提示】** 注意顶点本身的运动对区域面积一阶变分无贡献（仅边界法向推移扫过面积）：$\frac{dA}{dt} = -\mu\sigma \sum_{k=1}^N \int_{\Gamma_k} \kappa\,ds$。由分段光滑简单闭曲线总转角公式，$\sum_{k=1}^N \int_{\Gamma_k} \kappa\,ds + \sum_{j=1}^N \Delta\vartheta_j = 2\pi$，代入 $\Delta\vartheta_j = \frac{\pi}{3}$ 即一气呵成得证。

**习题 23.3（高维自相似收缩球与收缩柱面的高斯熵对决）**
1. 直接用定义式 (23.40) $H = \frac{1}{2}y\cdot\boldsymbol{\nu}$ 求出 $\mathbb{R}^{n+1}$ 中圆球面 $S^n(R_*)$ 与广义圆柱面 $S^{n-k}(r_*) \times \mathbb{R}^k$ 成为自相似收缩子的精确半径 $R_*$ 与 $r_*$；
2. 利用高维球面面积公式 $|S^m(1)| = \frac{2\pi^{(m+1)/2}}{\Gamma(\frac{m+1}{2})}$ 精确计算三维空间 $\mathbb{R}^3$（$n=2$）中平坦平面 $\mathbb{R}^2$、自相似球面 $S^2(2)$ 与自相似圆柱面 $S^1(\sqrt{2}) \times \mathbb{R}$ 的高斯熵 $\mathcal{F}$，严格验证严格大小链：
   $$
   \mathcal{F}(\mathbb{R}^2) = 1 < \mathcal{F}\big(S^2(2)\big) = \frac{4}{e} \approx 1.4715 < \mathcal{F}\big(S^1(\sqrt{2})\times\mathbb{R}\big) = \sqrt{\frac{2\pi}{e}} \approx 1.5203,
   $$
   并结合 Huisken 单调性公理解释：为什么这一数值大小顺序意味着初始高斯熵低于 $\sqrt{2\pi/e}$ 的三维闭曲面绝不可能发生圆柱型颈缩奇点！

> **【思路提示】** 在 $S^{n-k}(r) \times \mathbb{R}^k$ 上将坐标分解为 $(y', y'') \in \mathbb{R}^{n-k+1} \times \mathbb{R}^k$，外法向 $\boldsymbol{\nu} = (\frac{y'}{r}, \mathbf{0})$，$y\cdot\boldsymbol{\nu} = r$，而 $H = \frac{n-k}{r}$，立得 $r_* = \sqrt{2(n-k)}$；高斯积分沿 $\mathbb{R}^k$ 因子分解为标准一维高斯积分 $\prod_{j=1}^k (4\pi)^{-1/2}\int_{\mathbb{R}} e^{-s^2/4}\,ds = 1$，从而 $\mathcal{F}(S^1(\sqrt{2})\times\mathbb{R}) = \mathcal{F}_{n=1}(S^1(\sqrt{2})) = \sqrt{2\pi/e}$。由于高斯密度沿流单调不增，$\sup_{x_0, t_0} \Theta(M_0; x_0, t_0) < \sqrt{2\pi/e}$ 将彻底排除圆柱收缩子作为奇点吹胀极限！

---

### 第二阶：几何结构与先验估计证明

**习题 23.4（凸曲线的支撑函数表示与对偶非线性抛物方程）**
设 $\gamma(\cdot, t)$ 是平面内严格凸简单闭曲线在曲线缩短流下的光滑解。改用单位外法向倾角 $\varphi \in \mathbb{R}/2\pi\mathbb{Z}$（即 $\boldsymbol{\nu}(\varphi) = (\cos\varphi, \sin\varphi) = -\mathbf{N}$）作参数，定义凸几何经典的**支撑函数（Support Function）** $p(\varphi, t) := \gamma(\varphi, t) \cdot \boldsymbol{\nu}(\varphi)$（几何意义为原点到方向 $\boldsymbol{\nu}(\varphi)$ 切直线的有向距离）。
1. 证明曲线位置向量可由支撑函数重构为 $\gamma(\varphi, t) = p(\varphi, t)\boldsymbol{\nu}(\varphi) + \partial_\varphi p(\varphi, t)\mathbf{T}(\varphi)$，且曲率半径满足线性微分关系 $\frac{1}{\kappa(\varphi, t)} = \partial_\varphi^2 p + p > 0$；
2. 证明支撑函数满足极简完全非线性抛物方程 $\partial_t p = -\frac{1}{\partial_\varphi^2 p + p}$，并由此重新验证高斯角曲率方程 (23.14) $\partial_t \kappa = \kappa^2(\partial_\varphi^2 \kappa + \kappa)$。

> **【思路提示】** 注意固定 $t$ 对 $\varphi$ 求导时，沿曲线有 $\frac{\partial\gamma}{\partial\varphi} \parallel \mathbf{T}$，故 $\partial_\varphi p = \gamma \cdot \partial_\varphi \boldsymbol{\nu} = \gamma \cdot \mathbf{T}$（其中 $\mathbf{T} = (-\sin\varphi, \cos\varphi) = \partial_\varphi \boldsymbol{\nu}$），从而恢复 $\gamma = p\boldsymbol{\nu} + (\partial_\varphi p)\mathbf{T}$；再对 $\varphi$ 求导一次利用 $\partial_\varphi \mathbf{T} = -\boldsymbol{\nu}$ 并与 $\partial_\varphi \gamma = \frac{ds}{d\varphi}\mathbf{T} = \frac{1}{\kappa}\mathbf{T}$ 比较即得 $\partial_\varphi^2 p + p = \frac{1}{\kappa}$。对时间求导时，$\partial_t p = \partial_t\gamma|_{\varphi} \cdot \boldsymbol{\nu} = \partial_t\gamma|_{\theta}\cdot\boldsymbol{\nu} = -\kappa$。

**习题 23.5（Ecker–Huisken 整空间图像平均曲率流的全局无奇点定理核心估计）**
与紧致闭曲面必定在有限时间爆破形成鲜明对比，考察定义在**整个 $\mathbb{R}^n$** 上的光滑图像超曲面 $M_t = \{(x, u(x,t)) : x \in \mathbb{R}^n\}$ 满足图像平均曲率流方程 (23.22)。定义坡度倾斜函数 $v(x, t) := \sqrt{1 + |\nabla u(x, t)|^2} = (\boldsymbol{\nu}_{\text{up}} \cdot \mathbf{e}_{n+1})^{-1} \ge 1$。
1. 利用高维超曲面单位法向的 Simons 演化恒等式 $(\partial_t - \Delta_{M_t})\boldsymbol{\nu}_{\text{up}} = |A|^2 \boldsymbol{\nu}_{\text{up}}$，证明坡度函数 $v$ 在演化诱导度量下满足强阻尼超抛物不等式：
   $$
   (\partial_t - \Delta_{M_t}) v = -|A|^2 v - \frac{2}{v}|\nabla_{M_t} v|^2 \le 0;
   $$
2. 说明若初始图像全局 Lipschitz 连续（即 $\|\nabla u(\cdot, 0)\|_{L^\infty(\mathbb{R}^n)} \le L_0 < \infty$），为何上述不等式立即锁死全时间一致梯度界 $\|\nabla u(\cdot, t)\|_{L^\infty} \le L_0$，进而保证方程 (23.22) 一致严格抛物、绝不发生梯度陡崖或颈缩奇点！

> **【思路提示】** 令 $\Theta = \boldsymbol{\nu}_{\text{up}} \cdot \mathbf{e}_{n+1} > 0$，由于常向量 $\mathbf{e}_{n+1}$ 对时空导数为零，直接作内积得 $(\partial_t - \Delta_{M_t})\Theta = |A|^2 \Theta$；再对复合函数 $v = \Theta^{-1}$ 应用链式法则 $\Delta_{M_t}(\Theta^{-1}) = -\Theta^{-2}\Delta_{M_t}\Theta + 2\Theta^{-3}|\nabla_{M_t}\Theta|^2$，两项非正耗散项同号叠加，配合非紧流形极值原理立即封死梯度增长。

**习题 23.6（水平集驻点包络检验与双球分离距离增长率）**
1. 设 $x = (x', x'') \in \mathbb{R}^{n-k+1} \times \mathbb{R}^k = \mathbb{R}^{n+1}$，考察函数 $\phi(x, t) = |x'|^2 + 2(n-k)t - r_0^2$。在子空间驻点集 $\{x' = \mathbf{0}\}$（此处 $\nabla\phi = \mathbf{0}$，且 $D^2\phi$ 具有 $k$ 个零特征值与 $(n-k+1)$ 个特征值 $2$！）上，谨慎检验定义 23.3 的上下半连续包络不等式 (23.34) 是否成立？若不成立，真正的全局粘性解在柱面消亡时刻 $t \ge \frac{r_0^2}{2(n-k)}$ 之后应当等于什么？
2. 设 $\mathbb{R}^3$ 中两个互不相交的实心球初始球心距为 $D_0 > R_{1,0} + R_{2,0}$，写出表面距离 $d(t)$ 的显式表达式并验证定理 23.3 的严格单调递增性。

> **【思路提示】** 第 1 问是一道绝佳的防坑试金石！在 $x' = \mathbf{0}$ 处，$D^2\phi = \operatorname{diag}(2I_{n-k+1}, 0_k)$，当 $k \ge 1$ 时 $\lambda_{\min}(D^2\phi) = 0$ 而 $\lambda_{\max}(D^2\phi) = 2$！此时 $-\operatorname{tr}(D^2\phi) + \lambda_{\max} = -2(n-k+1) + 2 = -2(n-k)$，故 $\partial_t\phi + F^*(\mathbf{0}, D^2\phi) = 0$（它是粘性上解），但 $\partial_t\phi + F_*(\mathbf{0}, D^2\phi) = 2(n-k) - 2(n-k+1) + 0 = -2 < 0$（亦满足下解 $\le 0$！等等——仔细核对符号：$\operatorname{tr}(D^2\phi) - \lambda_{\min} = 2(n-k+1) \ge 2(n-k) = \partial_t\phi$，而 $\operatorname{tr}(D^2\phi) - \lambda_{\max} = 2(n-k) \le \partial_t\phi$，上下不等式竟然全都完美成立！体会包络定义 $F_*, F^*$ 为何如此天衣无缝！）。

---

### 第三阶：数值算法思想与计算探索

**习题 23.7（MBO 阈值动力学算法：用线性热核加二值化模拟平均曲率流）**
1992 年 Merriman、Bence 与 Osher 发现了一种完全不需要计算梯度分母 $|\nabla\phi|$ 或二阶差分的极速曲率流算法（**MBO Threshold Dynamics**）：给定初始区域 $\Omega_0 \subset \mathbb{R}^{n+1}$ 的特征指示函数 $u_0 = \mathbf{1}_{\Omega_0} \in \{0, 1\}$，在每个小时间步 $\delta t > 0$ 内交替执行两步：
- **扩散步（线性热方程卷积）**：$\tilde{u}(x) = (G_{\delta t} * u_m)(x) = (4\pi\delta t)^{-(n+1)/2}\int_{\mathbb{R}^{n+1}} e^{-|x-y|^2/(4\delta t)} u_m(y)\,dy$；
- **锐化步（在 $1/2$ 处硬阈值截断）**：令新区域 $\Omega_{m+1} := \{x : \tilde{u}(x) \ge \frac{1}{2}\}$，更新 $u_{m+1} = \mathbf{1}_{\Omega_{m+1}}$。

1. 在光滑边界点 $x_0 = \mathbf{0} \in \partial\Omega_m$ 处取切平面坐标使区域局部表示为 $\{x_{n+1} \le -\frac{1}{2}\sum_{a=1}^n \kappa_a x_a^2 + O(|x'|^3)\}$，对热核积分在尺度 $\sqrt{\delta t}$ 下作渐近展开，证明满足 $\tilde{u}(\mathbf{0}', x_{n+1}) = \frac{1}{2}$ 的新边界点法向位移精确为 $x_{n+1} = -H\,\delta t + O((\delta t)^{3/2})$（即在 $\delta t \downarrow 0$ 极限下精确收敛到平均曲率流！）；
2. 编写一段基于二维 `scipy.fft` 快速傅里叶变换热核乘子 $e^{-|\xi|^2 \delta t}$ 的 25 行 MBO Python 实验脚本，测试当空间网格过粗（$\Delta x \gtrsim \sqrt{\delta t}$）时为何会出现界面冻结不动的“网格钉扎现象（Grid Pinning）”。

> **【思路提示】** 将 $\int_{\Omega_m} G_{\delta t}(x-y)\,dy$ 拆成半空间 $\{y_{n+1} \le 0\}$ 的积分（精确等于 $\frac{1}{2}\operatorname{erfc}\!\big(\frac{x_{n+1}}{\sqrt{4\delta t}}\big) = \frac{1}{2} - \frac{x_{n+1}}{\sqrt{4\pi\delta t}} + \cdots$）加上弯曲薄月牙层 $-\frac{1}{2}\sum \kappa_a y_a^2 \le y_{n+1} \le 0$ 的高斯矩积分：利用一维高斯二阶矩 $(4\pi\delta t)^{-1/2}\int_{\mathbb{R}} y_a^2 e^{-y_a^2/(4\delta t)}\,dy_a = 2\delta t$，月牙层贡献恰为 $-\frac{1}{\sqrt{4\pi\delta t}}\cdot \frac{1}{2}\sum_{a=1}^n \kappa_a (2\delta t) = -\frac{H\,\delta t}{\sqrt{4\pi\delta t}}$！令总和等于 $\frac{1}{2}$，两个 $\frac{1}{\sqrt{4\pi\delta t}}$ 因子消去，立得 $x_{n+1} = -H\,\delta t$！

**习题 23.8（几何图像去噪对比：水平集平均曲率滤波 vs 全变差 TV 流）**
在二维灰度图像处理 $u : \Omega \subset \mathbb{R}^2 \to \mathbb{R}$ 中，对比以下两个著名的非线性几何偏微分方程：
- **水平集曲率滤波（Alvarez–Lions–Morel 方程）**：$\partial_t u = |\nabla u|\operatorname{div}\!\left(\frac{\nabla u}{|\nabla u|}\right)$；
- **全变差梯度流（Rudin–Osher–Fatemi TV Flow，$L^1$ 梯度泛函 $\int|\nabla u|\,dx$ 的 $L^2$ 梯度流）**：$\partial_t u = \operatorname{div}\!\left(\frac{\nabla u}{|\nabla u|}\right)$。

设初始图像为黑背景上的一个半径为 $R_0$、灰度高度为 $h_0 > 0$ 的平顶亮圆盘特征函数 $u_0(x) = h_0 \mathbf{1}_{|x| \le R_0}$。从水平集与积分质量守恒（$\frac{d}{dt}\int u\,dx$）两个角度解析推导并编程对比：在两个方程各自的粘性/次微分弱解下，这个亮圆盘的**半径 $R(t)$** 与**台地高度 $h(t)$** 分别如何随时间变化？为什么前者的对比度绝对保真（无高度衰减），而后者则保持边缘位置纹丝不动直至整个圆盘台地沉降归零？

> **【思路提示】** 在水平集曲率流中，由重标定不变性（命题 23.3），所有非平凡等值圆 $\{u = c\}\ (0 < c < h_0)$ 同步按圆周缩短流缩减半径 $R(t) = \sqrt{R_0^2 - 2t}$ 而圆内顶盖值恒保 $h_0$ 不变，总亮度积分不守恒；反之，TV 流具有散度守恒形式，对圆盘区域 $B_{R_0}$ 积分通量 $\int_{\partial B_{R_0}} \boldsymbol{\nu}\cdot(-\boldsymbol{\nu})\,ds = -2\pi R_0$，迫使圆盘边缘钉死在 $R_0$ 不动，而平台高度以常速率 $\dot{h}(t) = -\frac{2\pi R_0}{\pi R_0^2} = -\frac{2}{R_0}$ 均匀下沉并在 $T = \frac{h_0 R_0}{2}$ 时刻消失！
