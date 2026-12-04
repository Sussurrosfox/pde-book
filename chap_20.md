# 第 20 章：Navier–Stokes 方程——粘性耗散、边界层、湍流级串与千禧年大奖难题

在第 19 章中，我们见证了 V. I. Arnold 将理想无粘不可压缩流体的涡旋演化升华为无穷维保体积微分同胚群 $\operatorname{SDiff}(\Omega)$ 上的黎曼测地线运动。然而，理想欧拉流体隐藏着两道令物理学家与数学家寝食难安的阴影：在物理端，它预言任何潜艇或飞鸟在均匀流中匀速穿行所受的流体阻力恒等于零（达朗贝尔悖论，1752），与日常经验悍然相悖；在数学端，三维涡管拉伸项 $(\boldsymbol{\omega}\cdot\nabla)\mathbf{u}$ 驱使涡量峰值向微尺度狂飙，随时威胁着经典光滑解的有限时间崩塌。

按照人类对偏微分方程的朴素直觉（正如第 6 章热核对锯齿初值的瞬时解析磨光，以及第 14–15 章消失粘性法对双曲激波的驯服），如果我们在欧拉方程中如实补回微观分子热运动动量交换产生的二阶拉普拉斯粘性摩擦项 $-\nu\Delta\mathbf{u}$，这股温和的抛物扩散力量理应像熨斗一样抚平一切奇异褶皱，让三维流体回归平滑与唯一。

大自然却在这里设下了经典物理学最后、也最深邃的一座迷宫——**湍流（Turbulence）**与克雷数学研究所（Clay Mathematics Institute）悬赏百万美元的**千禧年大奖难题**。当粘性系数 $\nu > 0$ 登场时，它非但没有在三维空间无条件锁死光滑性，反而因自然抛物缩放群下“半阶导数”的**超临界标度鸿沟（Supercritical Scaling Gap）**让现有能量先验界在小尺度前黯然失守；更令人惊叹的是，当粘性 $\nu \to 0^+$ 趋向消失时，固体壁面上一条看似无害的**无滑移边界条件 $\mathbf{u}|_{\partial\Omega} = \mathbf{0}$** 竟在厚度仅为 $\mathrm{Re}^{-1/2}$ 的普朗特（Prandtl）边界层内化身“涡量印刷机”，源源不断撕裂流场并催生出跨越多重尺度的 Kolmogorov $k^{-5/3}$ 能量瀑布。而在 21 世纪的今天，源自几何拓扑的**凸积分（Convex Integration）**技术更以高频间歇性 Beltrami 射流击碎了弱解唯一性的百年幻觉。本章将沿着**标度几何、边界层奇异摄动与现代分析前沿**三条主线，深入这座壮丽迷宫的心脏。

---

## 20.1 粘性应力、雷诺数标度律与能量耗散恒等式

### 20.1.1 从蜂蜜层流到牛顿本构：为什么刚体旋转不产生粘性摩擦？

让我们从最直观的力学实验出发。将两块面积为 $A$、间距为 $h$ 的平行平板浸入流体（如水、空气或甘油），底板固定不动，顶板以恒定切向速度 $U$ 水平匀速拖动。在理想无粘欧拉流体中，流体对顶板不施加任何切向拖拽力，顶板滑过水面如履真空；但在真实流体中，紧贴顶板的分子层受固体表面分子间引力拖拽而以速度 $U$ 随行，紧贴底板的分子层静止不动，中间各层流体通过微观分子的无规则热运动（在气体中体现为第 28 章 §28.3 的分子自由程跨越动量输运，在液体中体现为分子笼跃迁内聚力）不断交换切向动量，形成线性剪切速度剖面 $u_1(x_2) = U x_2 / h$。实验测得维持顶板匀速运动所需的切向剪应力与速度梯度严格成正比：$\tau_{12} = \mu \frac{U}{h}$，比例系数 $\mu > 0$ 称为**动力粘性系数（Dynamic Viscosity）**。

要在任意三维复杂流动中将这一维剪切实验升维为普遍的偏微分方程，我们回到第 1 章 §1.1 的连续介质柯西动量守恒定律。设密度恒为 $\rho > 0$ 的不可压缩流体占据区域 $\Omega \subset \mathbb{R}^n$（物理空间 $n=2,3$），速度场为 $\mathbf{u}(x,t) = (u_1,\dots,u_n)^\top$，单位质量体积力为 $\mathbf{f}(x,t)$，则任一随体微元的动量平衡写为

$$
\rho \left( \partial_t \mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} \right) = \nabla\cdot\boldsymbol{\sigma} + \rho\mathbf{f}, \qquad \nabla\cdot\mathbf{u} = 0, \tag{20.1}
$$

其中柯西应力张量 $\boldsymbol{\sigma} = (\sigma_{ij})_{1\le i,j\le n}$ 满足角动量守恒导出的对称性 $\sigma_{ij} = \sigma_{ji}$（即穿过法向为 $\boldsymbol{\nu}$ 的微元截面，右侧流体对左侧流体施加的面力密度为 $\boldsymbol{\sigma}\boldsymbol{\nu}$）。扣除静止流体亦存在的各向同性热力学静水压力 $-p\mathbf{I}$ 后，我们将应力拆分为 $\boldsymbol{\sigma} = -p\mathbf{I} + \boldsymbol{\tau}$，其中偏应力张量 $\boldsymbol{\tau}$ 刻画流体因相对形变运动产生的粘性内摩擦。

一个根本的几何问题随之浮现：**粘性应力张量 $\boldsymbol{\tau}$ 能否直接正比于整个速度梯度矩阵 $\nabla\mathbf{u} = (\partial_i u_j)$？** 绝对不能！设想装满水的水桶绕中心轴以恒定角速度 $\boldsymbol{\Omega}_0$ 作整体刚体旋转：$\mathbf{u}(x) = \boldsymbol{\Omega}_0 \times x$。此时速度梯度 $\nabla\mathbf{u}$ 非零且纯粹是一个反对称矩阵，但水桶内任意两个相邻流体微元之间的距离保持永恒不变，没有任何剪切滑移或摩擦发热，因此粘性应力必须恒等于零！

> **【几何透视：应变率-涡旋正交分解与 $\mathrm{O}(n)$ 不变张量】**
> 在每一点的切空间上，任意速度梯度矩阵 $\nabla\mathbf{u}$ 唯一正交分解为对称部分与反对称部分之和：
>
> $$
> \nabla\mathbf{u} = D(\mathbf{u}) + \Omega(\mathbf{u}), \qquad D(\mathbf{u}) := \frac{1}{2}\left(\nabla\mathbf{u} + (\nabla\mathbf{u})^\top\right), \quad \Omega(\mathbf{u}) := \frac{1}{2}\left(\nabla\mathbf{u} - (\nabla\mathbf{u})^\top\right). \tag{20.2}
> $$
>
> 反对称张量 $\Omega(\mathbf{u})$ 对应切空间的李代数 $\mathfrak{so}(n)$，仅生成局部无穷小刚体旋转（在三维中恰由涡量 $\boldsymbol{\omega} = \nabla\times\mathbf{u}$ 唯一编码：$\Omega(\mathbf{u})\mathbf{v} = \frac{1}{2}\boldsymbol{\omega}\times\mathbf{v}$）；唯有**对称应变率张量（Rate-of-Strain Tensor）** $D(\mathbf{u})$ 度量了流体微球在三个正交主轴方向上的真实拉伸与剪切形变率（精确对应第 12 章 §12.4 线性弹性力学中的无穷小应变张量 $e(\mathbf{u})$）。
> 若流体是**牛顿流体**（$\boldsymbol{\tau}$ 线性依赖于 $\nabla\mathbf{u}$）且**各向同性**（本构关系在任意正交坐标旋转 $Q \in \mathrm{O}(n)$ 下满足共变性 $\boldsymbol{\tau}(Q D Q^\top) = Q \boldsymbol{\tau}(D) Q^\top$），由正交群表示论的 Schur 引理，把对称矩阵映为对称矩阵的唯一 $\mathrm{O}(n)$-等变线性映射只能是恒等算子与迹算子的线性组合：$\boldsymbol{\tau} = 2\mu D(\mathbf{u}) + \zeta (\operatorname{tr} D(\mathbf{u}))\mathbf{I}$。

在不可压缩流体中，$\operatorname{tr} D(\mathbf{u}) = \nabla\cdot\mathbf{u} = 0$，第二粘性（体积粘性）项 $\zeta(\nabla\cdot\mathbf{u})\mathbf{I}$ 自动归零，牛顿粘性本构化为极简的 $\tau_{ij} = \mu(\partial_i u_j + \partial_j u_i)$。计算其散度的第 $j$ 个分量，不可压缩条件再次展现奇迹：

$$
(\nabla\cdot\boldsymbol{\tau})_j = \sum_{i=1}^n \partial_i \Big(\mu(\partial_i u_j + \partial_j u_i)\Big) = \mu \sum_{i=1}^n \partial_i^2 u_j + \mu \partial_j \Big(\sum_{i=1}^n \partial_i u_i\Big) = \mu \Delta u_j + \mu \partial_j(\nabla\cdot\mathbf{u}) = \mu \Delta u_j.
$$

将上式代回 `(20.1)` 并同除以恒定密度 $\rho$，引入**运动粘性系数（Kinematic Viscosity）** $\nu := \mu/\rho > 0$，以及运动学归一化压力（仍记为 $p \leftarrow p/\rho$），我们便生长出了统御水动力学、大气海洋与航空工程的**不可压缩 Navier–Stokes 方程组**（Claude-Louis Navier 1822，George Gabriel Stokes 1845）：

$$
\begin{cases}
\partial_t \mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} - \nu\Delta\mathbf{u} + \nabla p = \mathbf{f}, & (x,t) \in \Omega \times (0,T), \\
\nabla\cdot\mathbf{u} = 0, & (x,t) \in \Omega \times (0,T).
\end{cases} \tag{20.3}
$$

（**符号提醒**：本章中斜体 $\nu > 0$ 专指标量运动粘性系数，量纲为 $[L^2 T^{-1}]$，与第 6 章热扩散系数完全一致，故粘性本质上就是**动量场的分子布朗扩散**；而加粗希腊字母 $\boldsymbol{\nu}$ 依全书全局契约专指区域边界 $\partial\Omega$ 的单位外法向量，二者一为正标量、一为单位向量，泾渭分明。）

在非线性项因几何对称性自动熄灭的特殊几何中，`(20.3)` 存在美妙的显式精确解。最经典的实例莫过于人体动脉血管或工业输油管道中的 **Hagen–Poiseuille 定常管流**：设流体沿半径为 $R$ 的无限长直圆管 $\{x_1^2 + x_2^2 < R^2, x_3 \in \mathbb{R}\}$ 在恒定轴向压降 $-\partial_3 p = G > 0$ 驱动下作单向层流 $\mathbf{u} = (0, 0, w(r))^\top$（其中 $r = \sqrt{x_1^2+x_2^2}$），管壁处流体粘附静止 $w(R) = 0$。由于速度仅指向 $x_3$ 而模长仅依赖径向 $(x_1,x_2)$，非线性对流项 $(\mathbf{u}\cdot\nabla)\mathbf{u} = w\partial_3 \mathbf{u} \equiv \mathbf{0}$ **逐点精确归零**！方程退化为二维径向泊松方程 $-\nu \frac{1}{r}\partial_r(r\partial_r w) = G$，结合轴心光滑性与管壁无滑移条件，积分立得抛物面速度剖面与著名的**四次方流量定律**：

$$
w(r) = \frac{G}{4\nu}(R^2 - r^2), \qquad Q = \int_0^R w(r)\,2\pi r\,dr = \frac{\pi G R^4}{8\nu} = \frac{\pi |\partial_3 p| R^4}{8\mu}. \tag{20.4}
$$

这一定律道破了心血管医学的核心警讯：冠状动脉若因粥样硬化斑块使内径 $R$ 缩窄一半，为维持心肌相同的供血流量 $Q$，心脏必须泵出高达 **$2^4 = 16$ 倍**的局部压降！然而，当流速继续加快、超越某一临界门槛时，平滑优美的抛物线层流会在瞬间失稳破碎，化作杂乱翻滚的湍流涡团——是谁在幕后操纵这场相变？

### 20.1.2 无量纲化与雷诺数 $\mathrm{Re} = \frac{UL}{\nu}$：惯性撕裂与粘性磨光的终极博弈

为了剥离具体单位制的干扰，看清方程 `(20.3)` 内部真正的物理竞争，我们实施第 1 章 §1.5 的量纲标度分析。选取流场的宏观特征长度 $L$（如圆管直径、机翼弦长）与宏观特征速度 $U$（如远场来流速度），并用对流翻转时间 $T_{\text{adv}} = L/U$ 及惯性动压尺度 $U^2$ 定义无量纲星号变量（暂设外力 $\mathbf{f}=\mathbf{0}$）：

$$
x^* = \frac{x}{L}, \qquad t^* = \frac{U t}{L}, \qquad \mathbf{u}^* = \frac{\mathbf{u}}{U}, \qquad p^* = \frac{p}{U^2}.
$$

代入 `(20.3)` 并利用链式法则 $\partial_t = \frac{U}{L}\partial_{t^*}, \nabla = \frac{1}{L}\nabla^*, \Delta = \frac{1}{L^2}\Delta^*$，同除以惯性加速度量级 $\frac{U^2}{L}$，全部物理参数坍缩进唯一一个无量纲纯数——**雷诺数（Reynolds Number，Osborne Reynolds 1883）** $\mathrm{Re}$：

$$
\partial_{t^*} \mathbf{u}^* + (\mathbf{u}^*\cdot\nabla^*)\mathbf{u}^* - \frac{1}{\mathrm{Re}}\Delta^*\mathbf{u}^* + \nabla^* p^* = \mathbf{0}, \qquad \mathrm{Re} := \frac{UL}{\nu} = \frac{\rho U L}{\mu}. \tag{20.5}
$$

> **【物理洞察：雷诺数的双重读法与细菌游动的扇贝定理】**
> 雷诺数 $\mathrm{Re} = \frac{U^2 / L}{\nu U / L^2} = \frac{L^2 / \nu}{L / U}$ 具有两层等价而深刻的物理涵义：
> 1. **力学幅值比**：它是**非线性惯性对流力** $|(\mathbf{u}\cdot\nabla)\mathbf{u}| \sim U^2/L$（试图将流体微团甩离轨道、拉伸涡管、激发出高频谐波）与**线性粘性摩擦力** $|\nu\Delta\mathbf{u}| \sim \nu U/L^2$（试图抹平速度梯度、耗散动能）的比值。
> 2. **时间尺度比**：它是粘性扩散横跨尺度 $L$ 所需的**扩散弛豫时间** $\tau_{\text{diff}} = L^2/\nu$ 与流体微团穿过尺度 $L$ 所需的**对流输运时间** $\tau_{\text{adv}} = L/U$ 的比值。
>
> 在微观生物界，大肠杆菌体长 $L \sim 2\ \mu\mathrm{m}$，游速 $U \sim 30\ \mu\mathrm{m/s}$，在水中 $\mathrm{Re} \sim 6 \times 10^{-5} \ll 1$。此时若改用粘性压力标度 $p = \frac{\nu U}{L}\tilde{p}$，方程在 $\mathrm{Re} \to 0$ 下退化为无时间导数与无惯性的**线性定常 Stokes 方程** $-\Delta\tilde{\mathbf{u}} + \nabla\tilde{p} = \mathbf{0}$！诺贝尔奖得主 E. M. Purcell（1977）由此指出著名的**扇贝定理（Scallop Theorem）**：由于线性 Stokes 方程关于边界形变速度具有严格的时间反演对称性，扇贝如果在蜂蜜般粘稠的低雷诺数世界里“快速合壳、慢速张壳”作往复单自由度运动，张壳退回的距离会一分不差抵消合壳前进的距离，原地踏步寸步难行！细菌唯有进化出破坏时间反演对称性的**螺旋鞭毛旋转推进器**，才能在 Stokes 流中游动。反之，在宏观大气与海洋中，$\mathrm{Re}$ 动辄高达 $10^8 \sim 10^{12}$，微弱的 $\frac{1}{\mathrm{Re}}\Delta^*\mathbf{u}^*$ 退居幕后，狂暴的非线性惯性主导全局，却在微米级耗散末端与粘性上演生死决战。

### 20.1.3 能量耗散恒等式：非线性对流为什么一焦耳能量都不消耗？

既然高雷诺数湍流中剧烈翻腾的漩涡是由非线性项 $(\mathbf{u}\cdot\nabla)\mathbf{u}$ 驱动的，初学者往往误以为是非线性项直接“吃掉”了流体的动能。让我们用严格的内积计算戳破这一假象，揭示流体力学中最核心的几何正交结构。

引入三线性对流形式

$$
b(\mathbf{u}, \mathbf{v}, \mathbf{w}) := \int_\Omega \big((\mathbf{u}\cdot\nabla)\mathbf{v}\big)\cdot\mathbf{w}\,dx = \sum_{i,j=1}^n \int_\Omega u_i (\partial_i v_j) w_j\,dx. \tag{20.6}
$$

**命题 20.1（非线性对流正交性与动能-拟涡能耗散恒等式）** 设光滑不可压缩解 $(\mathbf{u}, p)$ 定义在全空间 $\mathbb{R}^n$（无穷远速降）、周期环面 $\mathbb{T}^n$ 或具有光滑边界的有界区域 $\Omega \subset \mathbb{R}^n$ 上，且在有界区域情形满足**固壁无滑移边界条件** $\mathbf{u}|_{\partial\Omega} = \mathbf{0}$。则：
1. **三线性反对称性**：对任意满足 $\nabla\cdot\mathbf{u} = 0$ 且法向不穿透 $\mathbf{u}\cdot\boldsymbol{\nu}|_{\partial\Omega} = 0$ 的光滑向量场 $\mathbf{u}$ 及光滑场 $\mathbf{v}, \mathbf{w}$（其中至少一个在 $\partial\Omega$ 上为零，或满足上述法向零通量使乘积边界项消失），恒有

$$
b(\mathbf{u}, \mathbf{v}, \mathbf{w}) = -b(\mathbf{u}, \mathbf{w}, \mathbf{v}), \qquad \text{特别地，} \quad b(\mathbf{u}, \mathbf{v}, \mathbf{v}) \equiv 0! \tag{20.7a}
$$

2. **精确动能-拟涡能耗散定律**：流体的总宏观动能 $E(t) := \frac{1}{2}\|\mathbf{u}(t)\|_{L^2(\Omega)}^2$ 严格满足

$$
\frac{d}{dt}\left(\frac{1}{2}\int_\Omega |\mathbf{u}(x,t)|^2\,dx\right) = -\nu \int_\Omega |\nabla\mathbf{u}(x,t)|^2\,dx + \int_\Omega \mathbf{f}\cdot\mathbf{u}\,dx = -\nu \int_\Omega |\boldsymbol{\omega}(x,t)|^2\,dx + \int_\Omega \mathbf{f}\cdot\mathbf{u}\,dx, \tag{20.7b}
$$

其中 $|\nabla\mathbf{u}|^2 = \sum_{i,j=1}^n |\partial_i u_j|^2$，而在 $n=3$ 时 $\boldsymbol{\omega} = \nabla\times\mathbf{u}$ 为涡量向量（$n=2$ 时标量涡量 $\omega = \partial_1 u_2 - \partial_2 u_1$），积分 $\mathcal{E}_{\mathrm{ens}}(t) := \frac{1}{2}\|\boldsymbol{\omega}(t)\|_{L^2(\Omega)}^2$ 称为流场的**拟涡能（Enstrophy）**。

**证明**：
1. 利用乘积求导法则与高斯散度定理（外法向记为 $\boldsymbol{\nu}$），计算

$$
b(\mathbf{u}, \mathbf{v}, \mathbf{w}) + b(\mathbf{u}, \mathbf{w}, \mathbf{v}) = \int_\Omega \mathbf{u}\cdot\nabla(\mathbf{v}\cdot\mathbf{w})\,dx = \int_{\partial\Omega} (\mathbf{u}\cdot\boldsymbol{\nu})(\mathbf{v}\cdot\mathbf{w})\,dS - \int_\Omega (\nabla\cdot\mathbf{u})(\mathbf{v}\cdot\mathbf{w})\,dx = 0,
$$

其中边界积分因不穿透条件 $\mathbf{u}\cdot\boldsymbol{\nu}|_{\partial\Omega} = 0$（周期/全空间自然无边界项）归零，体积分因不可压缩条件 $\nabla\cdot\mathbf{u} = 0$ 归零。令 $\mathbf{w} = \mathbf{v}$ 立得 $2b(\mathbf{u},\mathbf{v},\mathbf{v}) = 0$。

2. 将 Navier–Stokes 方程 `(20.3)` 两端与速度场 $\mathbf{u}$ 本身作 $L^2(\Omega)$ 内积（由诺特定理哲学，乘以速度/状态变化率测试对应系统的能量平衡）：
   - 对流项功 $b(\mathbf{u}, \mathbf{u}, \mathbf{u}) = 0$；
   - 压力项功 $\int_\Omega \nabla p \cdot \mathbf{u}\,dx = \int_{\partial\Omega} p(\mathbf{u}\cdot\boldsymbol{\nu})\,dS - \int_\Omega p(\nabla\cdot\mathbf{u})\,dx = 0$（刚性不可压缩流体体积不变，静水压力不做净机械功！）；
   - 粘性项功由分部积分与无滑移条件 $\mathbf{u}|_{\partial\Omega} = \mathbf{0}$ 化为 $\int_\Omega (-\nu\Delta\mathbf{u})\cdot\mathbf{u}\,dx = \nu\int_\Omega |\nabla\mathbf{u}|^2\,dx - \nu\int_{\partial\Omega} (\partial_{\boldsymbol{\nu}}\mathbf{u})\cdot\mathbf{u}\,dS = \nu\|\nabla\mathbf{u}\|_{L^2}^2$。

最后验证全梯度范数 $\|\nabla\mathbf{u}\|_{L^2}^2$ 与涡量范数 $\|\boldsymbol{\omega}\|_{L^2}^2$ 的恒等性（以 $n=3$ 为例，$n=2$ 同理）。利用点态代数恒等式 $|\boldsymbol{\omega}|^2 = |\nabla\times\mathbf{u}|^2 = \sum_{i,j=1}^3 \big((\partial_i u_j)^2 - \partial_i u_j \partial_j u_i\big) = |\nabla\mathbf{u}|^2 - \operatorname{tr}\big((\nabla\mathbf{u})^2\big)$，而二次迹项恰好可改写为双重散度：

$$
\sum_{i,j=1}^3 \partial_i u_j \partial_j u_i = \nabla\cdot\big((\mathbf{u}\cdot\nabla)\mathbf{u} - (\nabla\cdot\mathbf{u})\mathbf{u}\big) + (\nabla\cdot\mathbf{u})^2.
$$

当 $\nabla\cdot\mathbf{u} = 0$ 且 $\mathbf{u}|_{\partial\Omega} = \mathbf{0}$ 时（可取光滑无散函数逼近，或利用向量恒等式 $-\Delta\mathbf{u} = \nabla\times\boldsymbol{\omega} - \nabla(\nabla\cdot\mathbf{u}) = \nabla\times\boldsymbol{\omega}$ 直接分部积分：$\int_\Omega (\nabla\times\boldsymbol{\omega})\cdot\mathbf{u}\,dx = \int_\Omega |\boldsymbol{\omega}|^2\,dx + \int_{\partial\Omega} (\boldsymbol{\nu}\times\boldsymbol{\omega})\cdot\mathbf{u}\,dS = \|\boldsymbol{\omega}\|_{L^2}^2$），边界项因 $\mathbf{u}|_{\partial\Omega}=\mathbf{0}$ 完全消失，故 $\|\nabla\mathbf{u}\|_{L^2(\Omega)}^2 = \|\boldsymbol{\omega}\|_{L^2(\Omega)}^2$！证毕。$\blacksquare$

*注记（几何边界警示）*：切勿误以为 $\|\nabla\mathbf{u}\|_{L^2}^2 = \|\boldsymbol{\omega}\|_{L^2}^2$ 对一切边界条件都无条件成立！若边界改为允许切向滑移的理想自由滑移边界（$\mathbf{u}\cdot\boldsymbol{\nu} = 0$ 但切向 $\mathbf{u}_\tau \neq \mathbf{0}$），边界项不再为零，二者将相差一个正比于边界曲面第二基本形式（主曲率）的面积分（详见章末习题 20.3）。

> **【几何透视：无穷维动能球面上的切向传送带与径向耗散陷阱】**
> 命题 20.1 为我们描绘了一幅极其震撼的无穷维几何图景。设无外力 $\mathbf{f}=\mathbf{0}$，用第 19 章 §19.1 的 Leray–Helmholtz 正交投影算子 $\mathbb{P}: L^2(\Omega) \to L^2_\sigma(\Omega)$ 消去压力梯度，Navier–Stokes 方程化为无散 Hilbert 空间 $H = L^2_\sigma(\Omega)$ 上的演化向量场：
>
> $$
> \frac{d\mathbf{u}}{dt} = -\mathbb{P}\big[(\mathbf{u}\cdot\nabla)\mathbf{u}\big] + \nu\mathbb{P}\Delta\mathbf{u}. \tag{20.8}
> $$
>
> 在空间 $H$ 中考察以原点为中心、半径为 $\sqrt{2E}$ 的等动能无穷维球面 $\mathbb{S}_E = \{\mathbf{u} \in H : \frac{1}{2}\|\mathbf{u}\|_{L^2}^2 = E\}$。正交恒等式 $\langle \mathbb{P}[(\mathbf{u}\cdot\nabla)\mathbf{u}], \mathbf{u}\rangle_{L^2} = b(\mathbf{u},\mathbf{u},\mathbf{u}) = 0$ 宣告：**非线性对流矢量场 $-\mathbb{P}[(\mathbf{u}\cdot\nabla)\mathbf{u}]$ 在每一点都严格相切于等动能球面 $\mathbb{S}_E$！**
> 这意味着非线性项本身分毫不减少也不增加总动能，它就像一条**零损耗的跨尺度能量传送带**——在傅里叶基底中，它把滞留在低波数大尺度模态（$|\xi|$ 极小，在那里粘性阻尼 $-\nu|\xi|^2$ 几乎瘫痪无力！）的动能，通过三维涡拉伸不断切碎、折叠，沿着球面切向源源不断地输运到高波数微尺度区域（$|\xi| \gg 1$）；而在高波数微尺度端，等待着它的粘性算子 $\nu\mathbb{P}\Delta\mathbf{u}$ 具有严格指向球心的负径向分量 $-\nu\|\boldsymbol{\omega}\|_{L^2}^2 \approx -\nu\sum |\xi|^2 |\hat{\mathbf{u}}(\xi)|^2$，瞬间将传来的宏观机械能转化为不可逆的分子热能！

![图 20.1：无穷维无散空间动能球面上的正交几何与跨尺度能量传送带](./img/fig_20_1.png)

*图 20.1：不可压缩 Navier–Stokes 方程的能量耗散几何。(a) 在无散 Hilbert 空间 $H = L^2_\sigma(\Omega)$ 中，非线性对流算子 $-\mathbb{P}[(\mathbf{u}\cdot\nabla)\mathbf{u}]$ 处处严格相切于等动能球面，仅充当将能量从低波数搬运至高波数的零损耗传送带，唯独粘性项 $\nu\mathbb{P}\Delta\mathbf{u}$ 提供指向球心的耗散分量；(b) Hagen–Poiseuille 层流（对流正交熄灭）与三维涡管拉伸增强拟涡能耗散 $-\nu\|\boldsymbol{\omega}\|_{L^2}^2$ 的物理对比。*

---

## 20.2 Leray（1934）全局弱解与二维临界光滑奇迹

### 20.2.1 现代弱解革命的摇篮：Jean Leray 的“湍流解”哲学

既然命题 20.1 已经无条件给出了极其优美的能量先验恒等式（当 $\mathbf{f}=\mathbf{0}$ 时）：

$$
\frac{1}{2}\|\mathbf{u}(t)\|_{L^2(\Omega)}^2 + \nu \int_0^t \|\nabla\mathbf{u}(s)\|_{L^2(\Omega)}^2\,ds = \frac{1}{2}\|\mathbf{u}_0\|_{L^2(\Omega)}^2, \tag{20.9}
$$

那么求解任意大初值 Navier–Stokes 方程似乎易如反掌：只要在全时间轴 $t \in [0,\infty)$ 上动能 $\|\mathbf{u}(t)\|_{L^2}$ 绝不增长，且梯度的时空平方积分 $\|\nabla\mathbf{u}\|_{L^2_{t,x}}$ 有界，解怎么还会出问题呢？

1930 年代初，年仅二十多岁的法国数学家 Jean Leray 洞察到了这平静水面下的万丈深渊：在三维空间中，公式 `(20.9)` 仅仅保证了速度场属于 $L^\infty_t L^2_x \cap L^2_t H^1_x$，却丝毫没有阻止涡量 $\|\boldsymbol{\omega}(t)\|_{L^\infty}$ 在某个孤立时间点 $T_*$ 冲向无穷大（只要奇异尖峰足够窄、持续时间足够短，其时空平方积分 $\int_0^{T_*} \int_\Omega |\boldsymbol{\omega}|^2\,dx\,dt$ 依然可以小于初值动能！）。一旦在 $T_*$ 发生逐点梯度爆破，二阶经典导数 $\Delta\mathbf{u}$ 瞬间灰飞烟灭，经典光滑解宣告死亡。

面对这一绝境，Leray 在 1934 年发表于 *Acta Mathematica* 的传世论文中作出了改写整个 20 世纪偏微分方程史的哲学抉择（比 Laurent Schwartz 系统建立广义函数理论还早十余年！）：**哪怕流体在微观尺度发生了逐点奇异破碎，宏观质量守恒与光滑检验探针下的动量积分守恒在物理上依然生效！** 与其哀叹经典解在 $T_*$ 夭折，不如用分部积分将导数转移到光滑无散检验函数上，直接在有限能量空间中构造跨越一切潜在奇点、永恒演化的全局广义解——Leray 满怀物理深情地将其命名为 **“湍流解”（Solutions Turbulentes）**，后经 Eberhard Hopf（1951）推广至一般有界无滑移区域，统称为 **Leray–Hopf 弱解**。

为给出严格数学框架，设 $\Omega \subset \mathbb{R}^n\ (n \ge 2)$ 为有界光滑区域（全空间 $\mathbb{R}^n$ 或环面 $\mathbb{T}^n$ 完全平行且更简明）。定义紧支光滑无散检验向量场空间 $\mathcal{V} := \{\boldsymbol{\varphi} \in C_c^\infty(\Omega;\mathbb{R}^n) : \nabla\cdot\boldsymbol{\varphi} = 0\}$，并记：
- $H := \overline{\mathcal{V}}^{\|\cdot\|_{L^2(\Omega)}}$ 为有限动能无散空间（第 19 章 §19.1 已证 $H = \{\mathbf{u} \in L^2(\Omega;\mathbb{R}^n) : \nabla\cdot\mathbf{u}=0 \text{ in }\mathcal{D}'(\Omega),\ \mathbf{u}\cdot\boldsymbol{\nu}|_{\partial\Omega}=0\}$），赋予标准 $L^2$ 内积 $(\cdot,\cdot)_H$；
- $V := \overline{\mathcal{V}}^{\|\cdot\|_{H^1_0(\Omega)}} = \{\mathbf{u} \in H^1_0(\Omega;\mathbb{R}^n) : \nabla\cdot\mathbf{u} = 0\}$ 为满足无滑移边界条件的有限耗散率无散空间，由第 11 章 §11.4 Poincaré 不等式，赋予梯度范数 $\|\mathbf{u}\|_V := \|\nabla\mathbf{u}\|_{L^2(\Omega)}$，其对偶空间记为 $V'$（构成 Gelfand 三元组 $V \hookrightarrow H \equiv H' \hookrightarrow V'$）。

用时空无散光滑探针 $\boldsymbol{\Phi} \in C_c^\infty([0,T) \times \Omega; \mathbb{R}^n)$（满足 $\nabla\cdot\boldsymbol{\Phi} = 0$）测试 `(20.3)`，压力项 $\int_0^T\int_\Omega \nabla p\cdot\boldsymbol{\Phi}\,dx\,dt = -\int_0^T\int_\Omega p(\nabla\cdot\boldsymbol{\Phi})\,dx\,dt = 0$ **天然隐身**（这正是无散变分列式的绝妙几何红利：无需同时逼近棘手的拉格朗日乘子 $p$，待算出速度弱解 $\mathbf{u}$ 后，再对泛函 $\mathcal{L}(\boldsymbol{\psi}) = \langle \partial_t\mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} - \nu\Delta\mathbf{u} - \mathbf{f}, \boldsymbol{\psi}\rangle$ 应用 De Rham 上同调引理——即在一切无散测试场上为零的有界泛函必为某分布的梯度 $-\nabla p$——即可事后复原压力！）。

**定义 20.1（Leray–Hopf 有限能量弱解）** 给定初值 $\mathbf{u}_0 \in H$ 与外力 $\mathbf{f} \in L^2(0,T; V')$，称可测向量场 $\mathbf{u}$ 为不可压缩 Navier–Stokes 方程 `(20.3)` 在 $[0,T)$ 上的一个 **Leray–Hopf 弱解**，若它满足以下三条：
1. **有限能量与耗散正则类**：$\mathbf{u} \in L^\infty(0,T; H) \cap L^2(0,T; V)$，且在弱拓扑下关于时间连续 $\mathbf{u} \in C_w([0,T]; H)$（即对任意 $\mathbf{v} \in H$，$t \mapsto (\mathbf{u}(t), \mathbf{v})_H$ 连续，且 $\mathbf{u}(0) = \mathbf{u}_0$）；
2. **分布积分动量守恒**：对一切满足 $\nabla\cdot\boldsymbol{\Phi} = 0$ 的检验场 $\boldsymbol{\Phi} \in C_c^\infty([0,T)\times\Omega;\mathbb{R}^n)$，成立

$$
-\int_0^T (\mathbf{u}(t), \partial_t\boldsymbol{\Phi}(t))_H\,dt - (\mathbf{u}_0, \boldsymbol{\Phi}(0))_H + \int_0^T b(\mathbf{u}(t), \mathbf{u}(t), \boldsymbol{\Phi}(t))\,dt + \nu\int_0^T (\nabla\mathbf{u}(t), \nabla\boldsymbol{\Phi}(t))_{L^2}\,dt = \int_0^T \langle \mathbf{f}(t), \boldsymbol{\Phi}(t)\rangle_{V',V}\,dt; \tag{20.10}
$$

3. **强能量不等式（Strong Energy Inequality）**：对 $t_0 = 0$ 以及几乎处处的历史时刻 $t_0 \in (0,T)$，对一切后续时刻 $t \in [t_0, T]$ 成立

$$
\frac{1}{2}\|\mathbf{u}(t)\|_H^2 + \nu\int_{t_0}^t \|\nabla\mathbf{u}(s)\|_{L^2(\Omega)}^2\,ds \le \frac{1}{2}\|\mathbf{u}(t_0)\|_H^2 + \int_{t_0}^t \langle \mathbf{f}(s), \mathbf{u}(s)\rangle_{V',V}\,ds. \tag{20.11}
$$

请读者格外留神 `(20.11)` 中那个意味深长的**小于等于号 `$\le$`**！光滑解明明满足严格等号 `(20.9)`，为什么弱解只能要求不等式？这绝非作者偷懒，而是无穷维拓扑的深刻烙印：在取逼近极限 $\mathbf{u}_m \rightharpoonup \mathbf{u}$ 时，如果速度场向无穷高频发散振荡，部分宏观动能可能直接通过极限奇点泄漏消失，而根据第 12 章 §12.1 凸范数的**弱下半连续性**（$\|\mathbf{u}\| \le \liminf_{m\to\infty}\|\mathbf{u}_m\|$），极限解的能量只可能比逼近序列更小，绝不可能凭空变大！因此能量不等式 `(20.11)` 正是热力学第二定律（禁止永动机凭空创生机械能）在粗糙弱解世界里的严格化身。

### 20.2.2 Galerkin 投影、Aubin–Lions 时空紧性与全局存在性证明

要在非线性项 $(\mathbf{u}\cdot\nabla)\mathbf{u}$ 中安全求极限，单靠弱收敛远远不够（第 11 章 §11.4 已警示：弱收敛序列如 $\sin(mx) \rightharpoonup 0$，其平方 $\sin^2(mx) \rightharpoonup \frac{1}{2} \neq 0^2$！）。我们需要一件将空间紧性与时间导数控制锻造在一起的分析利器：

**引理 20.1（Aubin–Lions 时空紧嵌入引理，1963）** 设 $X_0 \Subset X \hookrightarrow X_1$ 为三个自反（或可分）Banach 空间，其中 $X_0$ **紧嵌入** $X$，而 $X$ 连续嵌入 $X_1$。设 $1 \le p < \infty,\ 1 \le r \le \infty$（或 $p=\infty, r>1$），定义演化空间

$$
\mathcal{W} := \left\{ u \in L^p(0,T; X_0) : \partial_t u \in L^r(0,T; X_1) \right\}.
$$

若 $p < \infty$，则 $\mathcal{W} \Subset L^p(0,T; X)$ 为**紧嵌入**（即 $\mathcal{W}$ 中任何有界序列必含在 $L^p(0,T; X)$ 范数下**强收敛**的子列）！

*几何直觉*：引理 20.1 本质上是有限维微积分 Arzelà–Ascoli 定理的无穷维升级版。$u_m$ 在 $L^p_t X_0$ 有界搭配紧嵌入 $X_0 \Subset X$，封死了每一典型时刻切片上的**空间高频波纹振荡**；而时间导数 $\partial_t u_m$ 在粗空间 $L^r_t X_1$ 有界，则提供了时间方向的平均 Hölder 等度连续性，封死了时间轴上的**快频闪烁**。利用插值不等式 $\|v\|_X \le \varepsilon \|v\|_{X_0} + C_\varepsilon \|v\|_{X_1}$（Ehrling 引理），先投射到粗糙空间 $X_1$ 用时间等度连续性压小误差，再用 $X_0$ 紧性收尾，便将弱收敛一举升级为强收敛！

**定理 20.1（Leray–Hopf 全局弱解存在性定理，Leray 1934 / Hopf 1951）** 在任意空间维数 $n \ge 2$（此处聚焦物理维数 $n=2,3$；高维 $n \ge 4$ 仅需取高阶检验对偶空间 $V_s'$）及任意有限时间区间 $(0,T)$ 上，对任意给定的有限动能无散初值 $\mathbf{u}_0 \in H$ 与外力 $\mathbf{f} \in L^2(0,T; V')$，不可压缩 Navier–Stokes 方程 `(20.3)` **至少存在一个全局 Leray–Hopf 弱解 $\mathbf{u}$**。

> **【证明几何策略】**
> 证明分四步构建透明闭环：
> 1. **降维关进有限维欧氏球（Galerkin 逼近）**：选用 Stokes 算子 $A = -\mathbb{P}\Delta$ 的完备正交特征基 $\{\mathbf{w}_k\}_{k=1}^\infty \subset V \cap C^\infty(\bar{\Omega})$ 张成 $m$ 维子空间 $V_m$。在 $V_m$ 内投影原方程得到常微分方程组；凭借三线性项反对称性 $b(\mathbf{u}_m, \mathbf{u}_m, \mathbf{u}_m) = 0$，轨迹永远无法逃出有限维能量闭球，故近似解 $\mathbf{u}_m(t)$ 在全区间 $[0,T]$ 上光滑全局存在，且自动满足一致能量等式！
> 2. **负阶对偶捕捉时间导数**：非线性项 $\nabla\cdot(\mathbf{u}_m\otimes\mathbf{u}_m)$ 本身虽不在 $L^2_t H$ 有界，但对任意测试场 $\mathbf{v} \in V$，分部积分变成 $-b(\mathbf{u}_m, \mathbf{v}, \mathbf{u}_m)$，借三维 Sobolev 嵌入 $V \hookrightarrow L^6$ 与 Hölder 插值，精准锁住 $\partial_t\mathbf{u}_m$ 在 $L^{4/3}(0,T; V')$ 中一致有界！
> 3. **Aubin–Lions 强收敛破局**：应用三元组 $V \Subset H \hookrightarrow V'$，抽出在 $L^2(0,T; H)$ 中**强收敛**的子列 $\mathbf{u}_m \to \mathbf{u}$，干净利落地跨过二次非线性项 $\mathbf{u}_m\otimes\mathbf{u}_m \to \mathbf{u}\otimes\mathbf{u}$ in $L^1_{t,x}$！
> 4. **凸范数弱下半连续性收官**：对近似解的精确能量等式关于时间积分再取 $\liminf_{m\to\infty}$，自然落下强能量不等式 `(20.11)`。

**证明**（以最具代表性的三维有界光滑域 $n=3$ 展开，$n=2$ 更容易）：

**第一步：Faedo–Galerkin 有限维投影与一致能量界**。由第 9 章 §9.1 及第 12 章自伴紧预解算子谱理论，Stokes 算子 $A = -\mathbb{P}\Delta: D(A) = H^2(\Omega)\cap V \to H$ 拥有完备标准正交特征基 $\{\mathbf{w}_k\}_{k=1}^\infty \subset C^\infty(\bar{\Omega})\cap V$（在 $H$ 中正交归一，在 $V$ 中亦正交：$A\mathbf{w}_k = \lambda_k \mathbf{w}_k,\ 0 < \lambda_1 \le \lambda_2 \le \cdots \to \infty$）。记 $P_m: H \to V_m := \operatorname{span}\{\mathbf{w}_1,\dots,\mathbf{w}_m\}$ 为正交投影（注意由于 $\{\mathbf{w}_k\}$ 同时是 $V$ 的正交基，$P_m$ 在 $V$ 范数下同样是范数 $\le 1$ 的压缩正交投影：$\|\nabla P_m \mathbf{v}\|_{L^2} \le \|\nabla\mathbf{v}\|_{L^2}$！）。寻找近似解 $\mathbf{u}_m(x,t) = \sum_{k=1}^m c_{mk}(t)\mathbf{w}_k(x)$ 满足 $m$ 维常微分方程组：

$$
\frac{d}{dt}(\mathbf{u}_m(t), \mathbf{w}_k)_H + b(\mathbf{u}_m(t), \mathbf{u}_m(t), \mathbf{w}_k) + \nu(\nabla\mathbf{u}_m(t), \nabla\mathbf{w}_k)_{L^2} = \langle \mathbf{f}(t), \mathbf{w}_k\rangle_{V',V} \quad (1 \le k \le m),
$$

配初值 $\mathbf{u}_m(0) = P_m \mathbf{u}_0$（强收敛于 $\mathbf{u}_0 \in H$，且 $\|\mathbf{u}_m(0)\|_H \le \|\mathbf{u}_0\|_H$）。由 Carathéodory 常微分方程局部存在定理，光滑（绝对连续）系数 $c_{mk}(t)$ 在某局部区间 $[0, T_m)$ 上唯一存在。将第 $k$ 式乘以 $c_{mk}(t)$ 对 $k=1,\dots,m$ 求和，因 $b(\mathbf{u}_m, \mathbf{u}_m, \mathbf{u}_m) = 0$，立即得到精确近似能量等式：对一切 $0 \le t_0 \le t < T_m$，

$$
\frac{1}{2}\|\mathbf{u}_m(t)\|_H^2 + \nu\int_{t_0}^t \|\nabla\mathbf{u}_m(s)\|_{L^2}^2\,ds = \frac{1}{2}\|\mathbf{u}_m(t_0)\|_H^2 + \int_{t_0}^t \langle\mathbf{f}(s), \mathbf{u}_m(s)\rangle_{V',V}\,ds. \tag{20.12}
$$

取 $t_0 = 0$，对右端外力项使用 Cauchy–Schwarz 与 Young 不等式 $|\langle\mathbf{f},\mathbf{u}_m\rangle| \le \|\mathbf{f}\|_{V'}\|\nabla\mathbf{u}_m\|_{L^2} \le \frac{\nu}{2}\|\nabla\mathbf{u}_m\|_{L^2}^2 + \frac{1}{2\nu}\|\mathbf{f}\|_{V'}^2$，移项吸收半个粘性耗散，得到与维数 $m$ 完全无关的一致先验上界：

$$
\sup_{t \in [0,T]} \|\mathbf{u}_m(t)\|_H^2 + \nu\int_0^T \|\nabla\mathbf{u}_m(s)\|_{L^2}^2\,ds \le \|\mathbf{u}_0\|_H^2 + \frac{1}{\nu}\int_0^T \|\mathbf{f}(s)\|_{V'}^2\,ds =: M_0 < \infty.
$$

这表明 $c_{mk}(t)$ 在有限时间内绝不爆破，故 $T_m = T$ 全局延拓，且序列 $\{\mathbf{u}_m\}$ 在 $L^\infty(0,T; H) \cap L^2(0,T; V)$ 中一致有界！

**第二步：时间导数 $\partial_t\mathbf{u}_m$ 在 $L^{4/3}(0,T; V')$ 中的一致估计**。对任意检验元 $\mathbf{v} \in V$，将其分解为 $\mathbf{v} = P_m\mathbf{v} + (\mathbf{v} - P_m\mathbf{v})$，因 $\partial_t\mathbf{u}_m(t) \in V_m$ 与 $\mathbf{v} - P_m\mathbf{v}$ 在 $H$ 中正交，有

$$
\langle \partial_t\mathbf{u}_m, \mathbf{v}\rangle_{V',V} = (\partial_t\mathbf{u}_m, P_m\mathbf{v})_H = -b(\mathbf{u}_m, \mathbf{u}_m, P_m\mathbf{v}) - \nu(\nabla\mathbf{u}_m, \nabla P_m\mathbf{v})_{L^2} + \langle \mathbf{f}, P_m\mathbf{v}\rangle_{V',V}.
$$

在三维 $n=3$ 中，利用三线性反对称性 `(20.7a)`、Hölder 不等式（$\frac{1}{3} + \frac{1}{2} + \frac{1}{6} = 1$）以及第 11 章 §11.2 的 Gagliardo–Nirenberg–Sobolev 插值不等式 $\|\mathbf{u}_m\|_{L^3(\Omega)} \le C\|\mathbf{u}_m\|_{L^2}^{1/2}\|\nabla\mathbf{u}_m\|_{L^2}^{1/2}$ 与 $\|\mathbf{w}\|_{L^6(\Omega)} \le C\|\nabla\mathbf{w}\|_{L^2}$：

$$
|b(\mathbf{u}_m, \mathbf{u}_m, P_m\mathbf{v})| = |b(\mathbf{u}_m, P_m\mathbf{v}, \mathbf{u}_m)| \le \|\mathbf{u}_m\|_{L^3}\|\nabla P_m\mathbf{v}\|_{L^2}\|\mathbf{u}_m\|_{L^6} \le C \|\mathbf{u}_m\|_H^{1/2}\|\nabla\mathbf{u}_m\|_{L^2}^{3/2} \|\mathbf{v}\|_V,
$$

其中用到了 Stokes 基投影性质 $\|P_m\mathbf{v}\|_V \le \|\mathbf{v}\|_V$。对 $\mathbf{v} \in V\ (\|\mathbf{v}\|_V \le 1)$ 取上确界，得

$$
\|\partial_t\mathbf{u}_m(t)\|_{V'} \le C \|\mathbf{u}_m(t)\|_H^{1/2}\|\nabla\mathbf{u}_m(t)\|_{L^2}^{3/2} + \nu\|\nabla\mathbf{u}_m(t)\|_{L^2} + \|\mathbf{f}(t)\|_{V'}.
$$

请注意第一项中 $\|\nabla\mathbf{u}_m\|_{L^2}$ 的指数为 $\mathbf{3/2}$，而已知先验界是 $\|\nabla\mathbf{u}_m\|_{L^2}^{\mathbf{2}} \in L^1(0,T)$！令指数 $r$ 满足 $\frac{3}{2}r = 2 \implies r = \frac{4}{3}$，则 $\|\partial_t\mathbf{u}_m\|_{L^{4/3}(0,T; V')} \le C(M_0, \nu, T) < \infty$ 一致有界！

**第三步：紧性抽取与非线性极限穿越**。由 Banach–Alaoglu 弱*紧性定理与 Rellich–Kondrachov 紧嵌入 $V \Subset H$（有界区域 $\Omega$；若为全空间 $\mathbb{R}^3$，则对一列渐大球 $B_R \Subset \mathbb{R}^3$ 应用局部紧性结合对角线法抽取 $L^2_{\mathrm{loc}}([0,T]\times\mathbb{R}^3)$ 强收敛子列，证明完全一致），调用引理 20.1（取 $X_0 = V, X = H, X_1 = V', p=2, r=4/3$），存在子列（仍记为 $\mathbf{u}_m$）及极限 $\mathbf{u}$ 满足：
- $\mathbf{u}_m \overset{*}{\rightharpoonup} \mathbf{u}$ 于 $L^\infty(0,T; H)$，$\mathbf{u}_m \rightharpoonup \mathbf{u}$ 于 $L^2(0,T; V)$，$\partial_t\mathbf{u}_m \rightharpoonup \partial_t\mathbf{u}$ 于 $L^{4/3}(0,T; V')$；
- **关键强收敛**：$\mathbf{u}_m \to \mathbf{u}$ **强收敛于 $L^2(0,T; H)$**（从而进一步抽子列几乎处处在 $(0,T)\times\Omega$ 逐点收敛）！

有了 $L^2(0,T; H)$ 强收敛，对任意固定阶模态组合的光滑紧支无散检验场 $\boldsymbol{\Phi}$，三线性项差分为

$$
|b(\mathbf{u}_m, \mathbf{u}_m, \boldsymbol{\Phi}) - b(\mathbf{u}, \mathbf{u}, \boldsymbol{\Phi})| = |b(\mathbf{u}_m, \boldsymbol{\Phi}, \mathbf{u}_m) - b(\mathbf{u}, \boldsymbol{\Phi}, \mathbf{u})| \le \|\nabla\boldsymbol{\Phi}\|_{L^\infty}\Big(\|\mathbf{u}_m - \mathbf{u}\|_{L^2}\|\mathbf{u}_m\|_{L^2} + \|\mathbf{u}\|_{L^2}\|\mathbf{u}_m - \mathbf{u}\|_{L^2}\Big),
$$

关于时间积分立即随 $\|\mathbf{u}_m - \mathbf{u}\|_{L^2(0,T; H)} \to 0$ 趋于零！由 $\{\mathbf{w}_k\}$ 在无散检验空间中的稠密性，分布弱形式 `(20.10)` 得证。同时由 $\mathbf{u} \in L^\infty_t H$ 与 $\partial_t\mathbf{u} \in L^{4/3}_t V' \implies \mathbf{u} \in C([0,T]; V')$，结合 $H$ 在 $V'$ 稠密与一致范数界，立得弱连续性 $\mathbf{u} \in C_w([0,T]; H)$ 且 $\mathbf{u}(0)=\mathbf{u}_0$。

**第四步：强能量不等式**。因 $\mathbf{u}_m \to \mathbf{u}$ 强收敛于 $L^2(0,T; H)$，再抽子列后对几乎处处的历史时刻 $t_0 \in [0,T)$（以及精确在 $t_0 = 0$ 处因 $P_m\mathbf{u}_0 \to \mathbf{u}_0$ in $H$）成立 $\|\mathbf{u}_m(t_0)\|_H \to \|\mathbf{u}(t_0)\|_H$。对任意非负检验函数 $\psi(t) \in C_c^\infty((t_0, T))$，将近似能量等式 `(20.12)` 乘以 $\psi(t)$ 对 $t$ 积分，利用 Hilbert 范数平方在弱收敛下的下半连续性 $\int_{t_0}^t \|\nabla\mathbf{u}\|_{L^2}^2\,ds \le \liminf_{m\to\infty}\int_{t_0}^t \|\nabla\mathbf{u}_m\|_{L^2}^2\,ds$ 以及弱连续点态下半连续性 $\|\mathbf{u}(t)\|_H \le \liminf \|\mathbf{u}_m(t)\|_H$，便在一切 $t \in [t_0, T]$ 上导出强能量不等式 `(20.11)`。证毕。$\blacksquare$

### 20.2.3 二维临界光滑奇迹：Ladyzhenskaya 插值不等式如何一剑封喉？

读完定理 20.1 的第二步，敏锐的读者必定已经抓住了三维问题的命门：之所以在三维中时间导数 $\partial_t\mathbf{u}$ 跌落到了可怜的 $L^{4/3}(0,T; V')$（小于 2，以至于连将解本身 $\mathbf{u} \in L^2(0,T; V)$ 作为合法测试函数代回弱形式做配对 $\int_0^T \langle \partial_t\mathbf{u}, \mathbf{u}\rangle_{V',V}\,dt$ 都**非法发散**，$\frac{3}{4} + \frac{1}{2} = \frac{5}{4} > 1$！），罪魁祸首完全在于三维空间中 $|\mathbf{u}|^2$ 的可积性差了一截！

那么在二维平面 $n = 2$ 上会发生什么？1958–1959 年，苏联女数学大师 O. A. Ladyzhenskaya 与法国的 J.-L. Lions、意大利的 G. Prodi 发现了一个足以令所有流体力学家拍案叫绝的**二维代数奇迹**。

**引理 20.2（二维 Ladyzhenskaya $L^4$ 插值不等式，1958）** 设 $\Omega \subset \mathbb{R}^2$ 为任意开集。对一切 $u \in H^1_0(\Omega)$（或 $H^1(\mathbb{R}^2)$），恒有精确尺度不变插值估计：

$$
\|u\|_{L^4(\Omega)} \le 2^{1/4} \|u\|_{L^2(\Omega)}^{1/2} \|\nabla u\|_{L^2(\Omega)}^{1/2}. \tag{20.13}
$$

**证明**（第 11 章 §11.2 坐标射线投影法的五行极简演示）：由稠密性，不妨设 $u \in C_c^\infty(\Omega)$ 并零延拓至全平面 $\mathbb{R}^2$。对任意点 $(x_1, x_2) \in \mathbb{R}^2$，沿水平射线积分与沿铅直射线积分分别给出：

$$
u^2(x_1, x_2) = 2\int_{-\infty}^{x_1} u(s_1, x_2)\partial_1 u(s_1, x_2)\,ds_1 \le \int_{-\infty}^{+\infty} |u(s_1, x_2)|\,|\partial_1 u(s_1, x_2)|\,ds_1 =: F_1(x_2),
$$

（精细对称技巧：取从 $-\infty$ 到 $x_1$ 与从 $+\infty$ 到 $x_1$ 两式平均即消去系数 $2$ 得上式右端！）同理 $u^2(x_1, x_2) \le \int_{-\infty}^{+\infty} |u(x_1, s_2)|\,|\partial_2 u(x_1, s_2)|\,ds_2 =: F_2(x_1)$。将两式相乘得 $|u(x_1,x_2)|^4 \le F_1(x_2) F_2(x_1)$，对 $(x_1, x_2) \in \mathbb{R}^2$ 积分，变量完全分离！结合 Cauchy–Schwarz 不等式与算术-几何均值不等式 $ab \le \frac{1}{2}(a^2+b^2)$：

$$
\begin{aligned}
\iint_{\mathbb{R}^2} |u|^4\,dx_1\,dx_2 &\le \left(\int_{\mathbb{R}} F_1(x_2)\,dx_2\right)\left(\int_{\mathbb{R}} F_2(x_1)\,dx_1\right) = \left(\iint_{\mathbb{R}^2} |u||\partial_1 u|\,dx\right)\left(\iint_{\mathbb{R}^2} |u||\partial_2 u|\,dx\right) \\
&\le \|u\|_{L^2}^2 \|\partial_1 u\|_{L^2}\|\partial_2 u\|_{L^2} \le \frac{1}{2}\|u\|_{L^2}^2 \Big(\|\partial_1 u\|_{L^2}^2 + \|\partial_2 u\|_{L^2}^2\Big) = \frac{1}{2}\|u\|_{L^2}^2 \|\nabla u\|_{L^2}^2.
\end{aligned}
$$

开四次方根甚至得到比 $2^{1/4}$ 更优的精细常数 $2^{-1/4}$（向量场对两分量应用三角不等式或分量求和仅引入常数 $\le \sqrt{2}$）。证毕。$\blacksquare$

把引理 20.2 放进二维 Leray–Hopf 弱解空间 $\mathbf{u} \in L^\infty(0,T; H) \cap L^2(0,T; V)$ 中，多米诺骨牌瞬间全线贯通：

$$
\int_0^T \|\mathbf{u}(t)\|_{L^4(\Omega)}^4\,dt \le C \sup_{t\in[0,T]} \|\mathbf{u}(t)\|_{L^2(\Omega)}^2 \int_0^T \|\nabla\mathbf{u}(t)\|_{L^2(\Omega)}^2\,dt < \infty \implies \mathbf{u} \in L^4(0,T; L^4(\Omega))!
$$

**定理 20.2（二维 Navier–Stokes 全局存在唯一性与光滑性定理，Ladyzhenskaya / Lions–Prodi 1959）** 设空间维数 $n = 2$，$\Omega \subset \mathbb{R}^2$ 为光滑有界区域（或全平面 $\mathbb{R}^2$、环面 $\mathbb{T}^2$）。
1. **弱解全局唯一性与精确能量守恒**：对任意 $\mathbf{u}_0 \in H$ 与 $\mathbf{f} \in L^2(0,T; V')$，定理 20.1 构造的二维 Leray–Hopf 弱解是**全局唯一的**，自动属于强时间连续类 $C([0,T]; H)$，且强能量不等式 `(20.11)` **处处严格取等号**（二维粘性流绝无反常能量亏损）！
2. **高阶自举与瞬时光滑化**：若进一步 $\mathbf{u}_0 \in V$ 且 $\mathbf{f} \in L^2(0,T; L^2(\Omega))$，则唯一解升级为全局强解 $\mathbf{u} \in C([0,T]; V) \cap L^2(0,T; H^2(\Omega)\cap V)$；特别地，当 $\mathbf{f} \in C^\infty$（如 $\mathbf{f}=\mathbf{0}$）时，即便初值 $\mathbf{u}_0 \in H$ 粗糙不连续，只要时间走过任意 $t > 0$，解在空间与时间上**瞬时自动成为 $C^\infty(\bar{\Omega}\times(0,T])$ 无穷阶光滑解**！

> **【证明几何策略：二维指数 $\mathbf{2}$ 与三维指数 $\mathbf{4}$ 的生死分水岭】**
> 为什么二维弱解差值 $\mathbf{w} = \mathbf{u}_1 - \mathbf{u}_2$ 的能量能够用 Grönwall 不等式锁死为零，而三维却彻底失效？让我们把两者的 Gagliardo–Nirenberg 插值并排放在手术台上解剖：
> - **二维 $n=2$**：$\|\mathbf{w}\|_{L^4} \lesssim \|\mathbf{w}\|_{L^2}^{1/2}\|\nabla\mathbf{w}\|_{L^2}^{1/2}$。控制交叉三线性项 $|b(\mathbf{w}, \mathbf{u}_1, \mathbf{w})| \le \|\mathbf{w}\|_{L^4}^2 \|\nabla\mathbf{u}_1\|_{L^2} \lesssim \|\mathbf{w}\|_{L^2}\|\nabla\mathbf{w}\|_{L^2}\|\nabla\mathbf{u}_1\|_{L^2}$。用带 $\nu$ 的 Cauchy–Young 不等式把 $\|\nabla\mathbf{w}\|_{L^2}$ 吸收进左端粘性耗散 $\nu\|\nabla\mathbf{w}\|_{L^2}^2$ 后，右端遗留的放大因子是 **$\frac{C}{\nu}\|\nabla\mathbf{u}_1(t)\|_{L^2}^{\mathbf{2}} \|\mathbf{w}(t)\|_{L^2}^2$**——指数恰好是 **$2$**！而大自然赐予的能量界恰恰保证 $\int_0^T \|\nabla\mathbf{u}_1(t)\|_{L^2}^2\,dt < \infty$ 可积，Grönwall 指数积分完美收敛！
> - **三维 $n=3$**：Gagliardo–Nirenberg 插值变为 $\|\mathbf{w}\|_{L^4(\mathbb{R}^3)} \lesssim \|\mathbf{w}\|_{L^2}^{1/4}\|\nabla\mathbf{w}\|_{L^2}^{3/4}$，梯度权重从 $1/2$ 攀升到 $3/4$！代回交叉项得 $|b(\mathbf{w}, \mathbf{u}_1, \mathbf{w})| \lesssim \|\mathbf{w}\|_{L^2}^{1/2}\|\nabla\mathbf{w}\|_{L^2}^{3/2}\|\nabla\mathbf{u}_1\|_{L^2}$。此时要用 Young 不等式（共轭指数对 $\frac{4}{3}$ 与 $4$：$\frac{3}{4} + \frac{1}{4} = 1$）凑出 $\|\nabla\mathbf{w}\|_{L^2}^2$ 被粘性项吸收，另一侧被迫被升到 **$4$ 次幂**：**$\frac{C}{\nu^3}\|\nabla\mathbf{u}_1(t)\|_{L^2}^{\mathbf{4}} \|\mathbf{w}(t)\|_{L^2}^2$**！能量界只管得住梯度的平方积分，根本管不住梯度的四次方积分 $\int_0^T \|\nabla\mathbf{u}_1\|_{L^2}^4\,dt$——三维唯一性防线就在这多出来的两次幂前轰然失守！

**证明**：
1. **时间导数对偶配对与能量等式**：在二维下，由 $\mathbf{u} \in L^4(0,T; L^4(\Omega))$，对任意 $\boldsymbol{\psi} \in L^2(0,T; V)$，有

$$
\left|\int_0^T b(\mathbf{u}, \mathbf{u}, \boldsymbol{\psi})\,dt\right| = \left|\int_0^T b(\mathbf{u}, \boldsymbol{\psi}, \mathbf{u})\,dt\right| \le \int_0^T \|\mathbf{u}\|_{L^4}^2 \|\nabla\boldsymbol{\psi}\|_{L^2}\,dt \le \|\mathbf{u}\|_{L^4_{t,x}}^2 \|\boldsymbol{\psi}\|_{L^2_t V}.
$$

故非线性项 $-\mathbb{P}[(\mathbf{u}\cdot\nabla)\mathbf{u}] \in L^2(0,T; V')$，从而总时间导数 $\partial_t\mathbf{u} \in L^2(0,T; V')$ **精确落在 $\mathbf{u} \in L^2(0,T; V)$ 的对偶空间中**！由标准的 Lions–Magenes 时间磨光引理（将 $\mathbf{u}$ 在时间上卷积光滑核验证链式法则），立得 $\mathbf{u} \in C([0,T]; H)$ 且微分恒等式 $\frac{1}{2}\frac{d}{dt}\|\mathbf{u}(t)\|_H^2 = \langle \partial_t\mathbf{u}(t), \mathbf{u}(t)\rangle_{V',V}$ 在分布与积分意义下严格成立。令 $\boldsymbol{\psi} = \mathbf{u}$ 代入弱形式，由于 $b(\mathbf{u},\mathbf{u},\mathbf{u}) = 0$，立即证得所有二维弱解都满足**精确能量等式**！

2. **全局唯一性**：设 $\mathbf{u}_1, \mathbf{u}_2$ 为对应同一 $(\mathbf{u}_0, \mathbf{f})$ 的两个二维 Leray–Hopf 弱解，记差值 $\mathbf{w} := \mathbf{u}_1 - \mathbf{u}_2 \in L^2(0,T; V)$，$\mathbf{w}(0) = \mathbf{0}$。两方程相减并用合法测试场 $\mathbf{w}$ 作对偶内积，注意双线性差拆分为 $(\mathbf{u}_1\cdot\nabla)\mathbf{u}_1 - (\mathbf{u}_2\cdot\nabla)\mathbf{u}_2 = (\mathbf{w}\cdot\nabla)\mathbf{u}_1 + (\mathbf{u}_2\cdot\nabla)\mathbf{w}$，第二项与 $\mathbf{w}$ 内积因 $b(\mathbf{u}_2, \mathbf{w}, \mathbf{w}) = 0$ 彻底消失！结合引理 20.2 与 Young 不等式：

$$
\frac{1}{2}\frac{d}{dt}\|\mathbf{w}(t)\|_H^2 + \nu\|\nabla\mathbf{w}(t)\|_{L^2}^2 = -b(\mathbf{w}, \mathbf{u}_1, \mathbf{w}) \le \|\mathbf{w}\|_{L^4}^2 \|\nabla\mathbf{u}_1\|_{L^2} \le C\|\mathbf{w}\|_H \|\nabla\mathbf{w}\|_{L^2}\|\nabla\mathbf{u}_1\|_{L^2} \le \frac{\nu}{2}\|\nabla\mathbf{w}\|_{L^2}^2 + \frac{C^2}{2\nu}\|\nabla\mathbf{u}_1(t)\|_{L^2}^2 \|\mathbf{w}(t)\|_H^2.
$$

移项得 $\frac{d}{dt}\|\mathbf{w}(t)\|_H^2 \le \frac{C^2}{\nu}\|\nabla\mathbf{u}_1(t)\|_{L^2}^2 \|\mathbf{w}(t)\|_H^2$。由已知 $\int_0^T \|\nabla\mathbf{u}_1(t)\|_{L^2}^2\,dt < \infty$ 及 $\mathbf{w}(0) = \mathbf{0}$，Grönwall 不等式直接推出 $\|\mathbf{w}(t)\|_H^2 \le \|\mathbf{w}(0)\|_H^2 \exp\left(\frac{C^2}{\nu}\int_0^t \|\nabla\mathbf{u}_1\|_{L^2}^2\,ds\right) \equiv 0$！

3. **强解提升与瞬时磨光**：当 $\mathbf{u}_0 \in V, \mathbf{f} \in L^2_t L^2_x$ 时，在 Galerkin 近似中改用二阶测试乘子 $A\mathbf{u}_m = -\mathbb{P}\Delta\mathbf{u}_m$ 作内积（在周期盒 $\mathbb{T}^2$ 或全平面 $\mathbb{R}^2$ 中更为直观：第 19 章 §19.4 已证二维涡拉伸项 $(\boldsymbol{\omega}\cdot\nabla)\mathbf{u} \equiv \mathbf{0}$，标量涡量满足抛物对流扩散方程 $\partial_t\omega + \mathbf{u}\cdot\nabla\omega - \nu\Delta\omega = \nabla^\perp\cdot\mathbf{f}$，两端乘 $\omega$ 积分即得拟涡能单调耗散 $\frac{1}{2}\frac{d}{dt}\|\omega\|_{L^2}^2 + \nu\|\nabla\omega\|_{L^2}^2 = (\nabla^\perp\cdot\mathbf{f}, \omega)$，连非线性项都自动归零！而在一般有界无滑移区域 $\Omega \subset \mathbb{R}^2$ 上，虽然壁面涡量边界条件未知不能直接分部消去，但借助 Cattabriga–Solonnikov 的 Stokes 椭圆正则性 $\|\mathbf{u}\|_{H^2(\Omega)} \le C\|A\mathbf{u}\|_{L^2(\Omega)}$ 与二维插值 $|b(\mathbf{u},\mathbf{u},A\mathbf{u})| \le \|\mathbf{u}\|_{L^4}\|\nabla\mathbf{u}\|_{L^4}\|A\mathbf{u}\|_{L^2} \le C\|\mathbf{u}\|_H^{1/2}\|\nabla\mathbf{u}\|_{L^2}\|A\mathbf{u}\|_{L^2}^{3/2} \le \frac{\nu}{2}\|A\mathbf{u}\|_{L^2}^2 + \frac{C}{\nu^3}\|\mathbf{u}\|_H^2\|\nabla\mathbf{u}\|_{L^2}^4$，写成 $\frac{d}{dt}\|\nabla\mathbf{u}\|_{L^2}^2 + \nu\|A\mathbf{u}\|_{L^2}^2 \le \frac{C}{\nu^3}\big(\|\mathbf{u}\|_H^2\|\nabla\mathbf{u}\|_{L^2}^2\big)\|\nabla\mathbf{u}\|_{L^2}^2 + \frac{2}{\nu}\|\mathbf{f}\|_{L^2}^2$，括号内因子 $\|\nabla\mathbf{u}\|_{L^2}^2 \in L^1_t$ 再次让 Grönwall 完美闭合！）。至于仅 $\mathbf{u}_0 \in H$ 的粗糙初值，由于 $\int_0^\delta \|\nabla\mathbf{u}(s)\|_{L^2}^2\,ds < \infty$，在任意无穷小时间片 $(0,\delta)$ 内必存在时刻 $t_1 \in (0,\delta)$ 使 $\mathbf{u}(t_1) \in V$；以 $t_1$ 为新起点启动强解理论，并耦合第 13 章 §13.1–§13.2 的抛物 Schauder/Sobolev 自举阶梯，解在 $(0,T]$ 内瞬时攀登至 $C^\infty$！证毕。$\blacksquare$

![图 20.2：Faedo–Galerkin 有限维球投影逼近与二维 vs 三维插值分水岭图解](./img/fig_20_2.png)

*图 20.2：Leray 弱解构造与维数分水岭。(a) Stokes 谱投影将动力学限制在有限维能量闭球内，再借 Aubin–Lions 引理实现强收敛穿越非线性极限；(b) 二维正交射线积分使 $L^4$ 范数均匀平分 $L^2$ 与 $\dot{H}^1$ 权重，令唯一性 Grönwall 指数精确匹配粘性耗散积分，而三维梯度权重升至 $3/4$ 诱发四次幂失控。*

---

## 20.3 直面千禧年百万美元难题：三维超临界标度鸿沟与部分正则性（CKN 定理）

### 20.3.1 克雷千禧年大奖难题与唯一自然抛物标度群

2000 年 5 月，美国克雷数学研究所（Clay Mathematics Institute）效仿百年前希尔伯特在巴黎提出的 23 个世纪问题，公布了七大悬赏百万美元的“千禧年大奖难题”（Millennium Prize Problems），而**三维不可压缩 Navier–Stokes 方程全局光滑解的存在性与正则性问题**赫然位列其中——它是七大难题中唯一源自经典连续介质力学偏微分方程的桂冠。按照菲尔兹奖得主 Charles Fefferman 撰写的官方技术表述（在全空间 $\mathbb{R}^3$ 或三维周期环面 $\mathbb{T}^3$ 上排除固壁边界层的额外干扰，设外力 $\mathbf{f} \equiv \mathbf{0}$，粘性 $\nu > 0$）：

> **【克雷千禧年问题核心命题】** 对任意给定的光滑无散初值 $\mathbf{u}_0 \in C^\infty(\mathbb{R}^3; \mathbb{R}^3)$（满足 $\nabla\cdot\mathbf{u}_0 = 0$ 且空间无穷远超多项式速降 $|\partial^\alpha\mathbf{u}_0(x)| \le C_{\alpha, K}(1+|x|)^{-K}$），证明或构造反例证伪：在全时空 $\mathbb{R}^3 \times [0,\infty)$ 上存在光滑解 $(\mathbf{u}, p) \in C^\infty(\mathbb{R}^3\times[0,\infty))$ 满足不可压缩 Navier–Stokes 方程 `(20.3)`，且具有全局有界动能 $\sup_{t \ge 0}\|\mathbf{u}(t)\|_{L^2(\mathbb{R}^3)} < \infty$。

为什么二维早已凯旋，三维却让从 Leray、Hopf、Ladyzhenskaya 到 Caffarelli、Tao 等几代数学巨匠苦战近一个世纪？要一眼看穿这道天堑的几何本质，无需陷入繁琐的不等式泥潭，只需祭出本书第 1 章 §1.5 与第 11 章 §11.2 反复锤炼的至高罗盘——**自然标度变换群（Natural Scaling Group）**。

让我们寻找保持三维无外力 Navier–Stokes 方程 $\partial_t\mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} - \nu\Delta\mathbf{u} + \nabla p = \mathbf{0}$ 形式严格不变（包括固定粘性系数 $\nu$ 不变！）的时空重标度族 $\mathbf{u}_\lambda(x,t) = \lambda^\alpha \mathbf{u}(\lambda x, \lambda^\beta t),\ p_\lambda(x,t) = \lambda^\gamma p(\lambda x, \lambda^\beta t)\ (\lambda > 0)$：
1. **粘性扩散锁死抛物时空比**：要令时间导数 $\partial_t\mathbf{u}_\lambda \sim \lambda^{\alpha+\beta}$ 与二阶拉普拉斯粘性项 $-\nu\Delta\mathbf{u}_\lambda \sim \lambda^{\alpha+2}$ 同阶相消，必须有 $\beta = 2$（即第 6 章熟悉的抛物缩放：空间缩窄 $\lambda$ 倍，时间必须加快 $\lambda^2$ 倍！）；
2. **非线性对流锁死速度振幅**：要令对流项 $(\mathbf{u}_\lambda\cdot\nabla)\mathbf{u}_\lambda \sim \lambda^{2\alpha + 1}$ 与 $\lambda^{\alpha+2}$ 精确同阶，必须有 $2\alpha + 1 = \alpha + 2 \implies \alpha = 1$！同时压力梯度 $\nabla p_\lambda \sim \lambda^{\gamma+1} = \lambda^3 \implies \gamma = 2$。

对比第 19 章无粘欧拉方程拥有一整族双参数缩放对称性 $\lambda^\alpha\mathbf{u}(\lambda x, \lambda^{\alpha+1}t)$，粘性项 $-\nu\Delta\mathbf{u}$ 的介入将自由度彻底焊死，筛选出全宇宙**唯一的 Navier–Stokes 自然标度变换**：

$$
\mathbf{u}_\lambda(x, t) := \lambda \mathbf{u}(\lambda x, \lambda^2 t), \qquad p_\lambda(x, t) := \lambda^2 p(\lambda x, \lambda^2 t) \quad (\lambda > 0). \tag{20.14}
$$

读者可立即心算检验：方程每一项在 `(20.14)` 下均整齐划一地吐出因子 $\lambda^3$，且 $\nabla\cdot\mathbf{u}_\lambda = \lambda^2(\nabla\cdot\mathbf{u})(\lambda x, \lambda^2 t) = 0$。请注意参数 $\lambda \to 0^+$ 的几何含义：**当 $\lambda \ll 1$ 极小时，令单位球 $|x| \le 1,\ |t| \le 1$，原变量 $(\lambda x, \lambda^2 t)$ 恰聚焦于时空原点周围半径为 $\lambda$、时长为 $\lambda^2$ 的微观针尖邻域！** 换言之，$\lambda \to 0^+$ 正是一台对准潜在爆破奇点不断调高倍率的**吹胀显微镜（Blow-up Microscope）**。

### 20.3.2 标度诊断 X 光：次临界、临界与三维能量的 $\lambda^{-1/2}$ 超临界深渊

现在，让我们把常用的齐次空间范数与混合时空 Lebesgue 范数放到这台吹胀显微镜 $\lambda \to 0^+$ 下，通过简单的积分换元 $y = \lambda x\ (dx = \lambda^{-n}dy),\ \tau = \lambda^2 t\ (dt = \lambda^{-2}d\tau)$ 测量它们的缩放幂指数（空间维数记为 $n$）：

$$
\|\mathbf{u}_\lambda(\cdot, 0)\|_{\dot{H}^s(\mathbb{R}^n)} = \lambda^{1 + s - \frac{n}{2}} \|\mathbf{u}_0\|_{\dot{H}^s(\mathbb{R}^n)}, \qquad \|\mathbf{u}_\lambda\|_{L^p_t L^q_x(\mathbb{R}^n \times \mathbb{R}_+)} = \lambda^{1 - \frac{2}{p} - \frac{n}{q}} \|\mathbf{u}\|_{L^p_t L^q_x}. \tag{20.15}
$$

在现代非线性偏微分方程分析中，公式 `(20.15)` 指数的正负直接宣判了一个先验估计在微观奇点面前的命运——这便是统治当代分析学的**临界性三分法则（Criticality Trichotomy）**：

1. **次临界域（Subcritical，缩放指数 $> 0$，即 $s > \frac{n}{2}-1$ 或 $\frac{2}{p}+\frac{n}{q} < 1$）**：当显微镜聚焦微观小尺度 $\lambda \to 0^+$ 时，若原解在该范数有界，则重标度解 $\mathbf{u}_\lambda$ 的范数按 $\lambda^{+|\theta|} \to 0$ 自动缩减为零！这意味着在越来越小的尺度上，非线性对流相比线性拉普拉斯粘性沦为微不足道的高阶小扰动，微观流场自动被热核熨平，奇点绝无藏身之地。
2. **临界分水岭（Critical / Scale-Invariant，缩放指数 $= 0$，即 $s_c = \frac{n}{2}-1$ 或 $\frac{2}{p}+\frac{n}{q} = 1$）**：重标度前后范数分毫不差（$\|\mathbf{u}_\lambda\| \equiv \|\mathbf{u}\|$），非线性拉伸与粘性耗散在所有尺度上势均力敌！
   - **回望二维 $n=2$**：代入 $n=2$ 得空间临界阶 $s_c = \frac{2}{2} - 1 = \mathbf{0}$，时空对称临界点 $p=q$ 满足 $\frac{2}{p}+\frac{2}{p}=1 \implies p=q=\mathbf{4}$！惊人的一幕揭晓了：**二维动能空间 $L^2(\mathbb{R}^2)$ 与 Ladyzhenskaya 插值空间 $L^4_{t,x}$ 恰恰都是精确尺度不变的临界空间！** 大自然白送的能量守恒刚好卡在二维临界线上，因此 §20.2 的二维全局光滑性绝非偶然巧合，而是标度对称性的必然凯歌！
   - **审视三维 $n=3$**：代入 $n=3$ 得空间临界光滑阶 $s_c = \frac{3}{2} - 1 = \mathbf{1/2}$（对应齐次分数阶空间 $\dot{H}^{1/2}(\mathbb{R}^3)$ 及同标度嵌入链 $\dot{H}^{1/2}(\mathbb{R}^3) \hookrightarrow L^3(\mathbb{R}^3) \hookrightarrow L^{3,\infty}(\mathbb{R}^3) \hookrightarrow BMO^{-1}(\mathbb{R}^3)$），而时空临界线则是著名的 **Prodi–Serrin 直线** $\frac{2}{p} + \frac{3}{q} = 1$（典型代表如 $L^\infty_t L^3_x$、时空等权空间 $L^5_{t,x}$、$L^2_t L^\infty_x$）。
3. **超临界炼狱（Supercritical，缩放指数 $< 0$，即 $s < \frac{n}{2}-1$ 或 $\frac{2}{p}+\frac{n}{q} > 1$）**：当显微镜放大微观细节 $\lambda \to 0^+$ 时，即便原解的宏观总范数受到严格控制，重标度解 $\mathbf{u}_\lambda$ 的范数上界却按负幂 $\lambda^{-|\theta|} \to +\infty$ **失控爆炸**！

现在，让我们把三维 $n=3$ 中**唯一已知的无条件全局先验界**——Leray 动能界 $L^\infty_t L^2_x$ 与累积粘性耗散界 $\nabla\mathbf{u} \in L^2_{t,x}$（由 Sobolev 嵌入等价于 $L^2_t L^6_x$）——代入 `(20.15)`：

$$
\|\mathbf{u}_\lambda\|_{L^\infty_t L^2_x(\mathbb{R}^3)} = \lambda^{1 - 0 - \frac{3}{2}} \|\mathbf{u}\|_{L^\infty_t L^2_x} = \lambda^{-\mathbf{1/2}} \|\mathbf{u}\|_{L^\infty_t L^2_x}, \qquad \|\nabla\mathbf{u}_\lambda\|_{L^2_{t,x}(\mathbb{R}^3\times\mathbb{R}_+)} = \lambda^{2 - 1 - \frac{3}{2}} \|\nabla\mathbf{u}\|_{L^2_{t,x}} = \lambda^{-\mathbf{1/2}} \|\nabla\mathbf{u}\|_{L^2_{t,x}}! \tag{20.16}
$$

> **【几何透视：微球涡核里的速度逃逸与半阶导数天堑】**
> 公式 `(20.16)` 中那刺眼的指数 **$-\frac{1}{2}$**，就是横亘在人类与百万美元大奖之间的**超临界鸿沟（Supercritical Barrier）**！用最直观的物理微球算一笔账：
> 假设总动能 $E_0 = O(1)$ 全部坍缩集中到一个半径为 $r \ll 1$ 的微小三维球体 $B_r(x_0)$ 内，记球内特征流速为 $U_r$。
> - 一方面，要在微观半径 $r$ 上让粘性扩散压制住非线性涡拉伸，局部雷诺数 $\mathrm{Re}_r = \frac{U_r r}{\nu}$ 必须保持有界（至少不能失控发散），即阻止爆破所需的**临界速度门槛**是 $U_r \lesssim r^{-1}$（恰对应尺度不变空间 $L^3(\mathbb{R}^3)$：$\int_{B_r} (r^{-1})^3\,dx \sim r^3 r^{-3} = O(1)$！）。
> - 另一方面，三维有限动能 $\int_{B_r} |\mathbf{u}|^2\,dx \sim r^3 U_r^2 \le 2E_0$ 实际上对 $U_r$ 施加的约束却宽松到了 **$U_r \lesssim r^{-3/2}$**！此时微观局部雷诺数 $\mathrm{Re}_r = \frac{U_r r}{\nu} \lesssim r^{-1/2} \xrightarrow{r \to 0^+} +\infty$！
>
> 换言之，在越微小的涡核尺度上，三维能量守恒非但不能帮粘性锁住流场，反而允许局部雷诺数按 $r^{-1/2}$ 越飙越高，任由非线性项反客为主！从已知的 $\dot{H}^0 = L^2$ 到临界的 $\dot{H}^{1/2}$，或者从已知时空插值线 $\frac{2}{p} + \frac{3}{q} = \frac{3}{2}$（如 $L^\infty_t L^2_x, L^{10/3}_{t,x}, L^2_t L^6_x$）到临界线 $\frac{2}{p} + \frac{3}{q} = 1$，中间整整缺失了**半阶导数**！
> 2016 年，菲尔兹奖得主陶哲轩（Terence Tao）发表了一项震撼学界的警示性成果：他构造了一个精确保持自然缩放律 `(20.14)` 与精确能量耗散恒等式 $b_{\text{avg}}(\mathbf{u},\mathbf{u},\mathbf{u}) \equiv 0$ 的**三维平均化 Navier–Stokes 方程** $\partial_t\mathbf{u} - \nu\Delta\mathbf{u} = \widetilde{B}(\mathbf{u},\mathbf{u})$，通过在傅里叶壳层间搭建精巧的延迟流体逻辑门电路，让一团光滑初值在超临界能量护栏内像接力赛一样跨尺度加速传递能量，**严格证明了有限时间爆破**！这一里程碑彻底宣告：**任何仅凭能量恒等式、标度插值与泛函软分析而忽视真实三维欧氏空间 Biot–Savart 旋度几何精细结构的证明尝试，在逻辑上注定不可能成功！**

### 20.3.3 临界空间拯救机制：Prodi–Serrin 正则准则与 $L^\infty_t L^3_x$ 端点丰碑

一旦我们人为补齐这缺失的半阶导数、把速度场推上临界线，三维 Navier–Stokes 的狂暴奇点便会瞬间烟消云散：

**定理 20.3（临界局部适定性与 Ladyzhenskaya–Prodi–Serrin / Escauriaza–Seregin–Šverák 正则性准则）** 设空间维数 $n = 3$，外力 $\mathbf{f} = \mathbf{0}$，考察 $\mathbb{R}^3$（或光滑有界域 $\Omega$）上的不可压缩 Navier–Stokes 方程：
1. **临界小初值全局光滑性（Fujita–Kato 1964; Kato 1984）**：存在普适正常数 $\varepsilon_0 > 0$，只要无散初值满足尺度不变小量条件 $\|\mathbf{u}_0\|_{\dot{H}^{1/2}(\mathbb{R}^3)} \le \varepsilon_0 \nu$（或 $\|\mathbf{u}_0\|_{L^3(\mathbb{R}^3)} \le \varepsilon_0\nu$，乃至最宽临界空间 Koch–Tataru 2001 条件 $\|\mathbf{u}_0\|_{BMO^{-1}(\mathbb{R}^3)} \le \varepsilon_0\nu$），方程存在唯一的全局光滑解 $\mathbf{u} \in C^\infty(\mathbb{R}^3 \times (0,\infty))$；对任意大初值 $\mathbf{u}_0 \in \dot{H}^{1/2}(\mathbb{R}^3)$，亦存在唯一局部光滑解于某极大存在区间 $[0, T_*)$。
2. **临界时空正则性准则（Prodi 1959; Serrin 1962; Ladyzhenskaya 1967; Escauriaza–Seregin–Šverák 2003）**：设 $\mathbf{u}$ 为 $\mathbb{R}^3 \times (0,T)$ 上的一个 Leray–Hopf 弱解。若 $\mathbf{u}$ 额外落入任一临界时空空间：

$$
\mathbf{u} \in L^p\big(0, T;\, L^q(\mathbb{R}^3)\big), \qquad \text{其中 } \frac{2}{p} + \frac{3}{q} = 1, \quad 3 \le q \le \infty, \tag{20.17}
$$

则 $\mathbf{u}$ 在 $\mathbb{R}^3 \times (0,T]$ 上**必为无穷阶光滑解 $C^\infty$**，且在该初值对应的所有 Leray–Hopf 弱解中**全局唯一**！

**证明骨架（透明演绎 $3 < q \le \infty$ 的 Prodi–Serrin 闭环及端点 $q=3$ 的突破思想）**：
不妨聚焦于证明平滑解在 $(0,T]$ 上的梯度范数 $\|\nabla\mathbf{u}(t)\|_{L^2}^2$ 绝不爆破（一旦 $\|\nabla\mathbf{u}\|_{L^\infty_t L^2_x} < \infty$，三维 $H^1(\mathbb{R}^3)$ 属于次临界空间 $1 > 1/2$，后续高阶导数经标准抛物自举立即全部有界；弱-强唯一性证明见章末习题 20.5）。

在 $\mathbb{R}^3$ 上将方程与 $-\Delta\mathbf{u}$ 作 $L^2$ 内积，因 $(\nabla p, -\Delta\mathbf{u}) = 0$，得到三维拟涡能演化方程：

$$
\frac{1}{2}\frac{d}{dt}\|\nabla\mathbf{u}(t)\|_{L^2}^2 + \nu\|\Delta\mathbf{u}(t)\|_{L^2}^2 = \int_{\mathbb{R}^3} \big((\mathbf{u}\cdot\nabla)\mathbf{u}\big)\cdot\Delta\mathbf{u}\,dx \le \int_{\mathbb{R}^3} |\mathbf{u}|\,|\nabla\mathbf{u}|\,|\Delta\mathbf{u}|\,dx.
$$

当 **$3 < q \le \infty$**（此时 $2 \le p < \infty$）时，对右端三因子应用 Hölder 不等式（指数分解为 $\frac{1}{q} + \frac{q-2}{2q} + \frac{1}{2} = 1$）：

$$
\int_{\mathbb{R}^3} |\mathbf{u}|\,|\nabla\mathbf{u}|\,|\Delta\mathbf{u}|\,dx \le \|\mathbf{u}\|_{L^q} \|\nabla\mathbf{u}\|_{L^{\frac{2q}{q-2}}} \|\Delta\mathbf{u}\|_{L^2}.
$$

由第 11 章 §11.2 三维 Gagliardo–Nirenberg 插值不等式（核验标度：$\frac{q-2}{2q} = \frac{1-\theta}{2} + \theta(\frac{1}{2} - \frac{1}{3}) \implies \frac{1}{q} = \frac{\theta}{3} \iff \theta = \frac{3}{q} \in [0, 1)$！注意 $q > 3$ 严格保证 $\theta < 1$！），我们有 $\|\nabla\mathbf{u}\|_{L^{\frac{2q}{q-2}}} \le C \|\nabla\mathbf{u}\|_{L^2}^{1 - \frac{3}{q}} \|\Delta\mathbf{u}\|_{L^2}^{\frac{3}{q}}$。代回上式得：

$$
\frac{1}{2}\frac{d}{dt}\|\nabla\mathbf{u}\|_{L^2}^2 + \nu\|\Delta\mathbf{u}\|_{L^2}^2 \le C \|\mathbf{u}\|_{L^q} \|\nabla\mathbf{u}\|_{L^2}^{1 - \frac{3}{q}} \|\Delta\mathbf{u}\|_{L^2}^{1 + \frac{3}{q}}.
$$

看清指数之和的魔力：由于 $q > 3$，$\|\Delta\mathbf{u}\|_{L^2}$ 的幂次 $1 + \frac{3}{q} < 2$！对其施用带粘性系数 $\nu$ 的 Young 不等式（共轭指数对 $r = \frac{2}{1 + 3/q} = \frac{2q}{q+3}$ 与 $r' = \frac{2q}{q-3}$），右端二阶导数被 $\frac{\nu}{2}\|\Delta\mathbf{u}\|_{L^2}^2$ 彻底吞没，而另一侧留下的因子恰好是：

$$
\left(\|\mathbf{u}\|_{L^q} \|\nabla\mathbf{u}\|_{L^2}^{1 - \frac{3}{q}}\right)^{\frac{2q}{q-3}} = \|\mathbf{u}\|_{L^q}^{\frac{2q}{q-3}} \|\nabla\mathbf{u}\|_{L^2}^2 = \|\mathbf{u}(t)\|_{L^q(\mathbb{R}^3)}^p \|\nabla\mathbf{u}(t)\|_{L^2}^2!
$$

因为临界条件 $\frac{2}{p} + \frac{3}{q} = 1$ 正好等价于 $p = \frac{2q}{q-3}$！于是微分不等式化为 $\frac{d}{dt}\|\nabla\mathbf{u}(t)\|_{L^2}^2 + \nu\|\Delta\mathbf{u}\|_{L^2}^2 \le C_{q,\nu} \|\mathbf{u}(t)\|_{L^q}^p \|\nabla\mathbf{u}(t)\|_{L^2}^2$。既然假设给出了 $\int_0^T \|\mathbf{u}(t)\|_{L^q}^p\,dt < \infty$，Grönwall 不等式一锤定音锁住 $\sup_{t\in[0,T]}\|\nabla\mathbf{u}(t)\|_{L^2} < \infty$！

**为什么端点 $q = 3, p = \infty$（即 $\mathbf{u} \in L^\infty(0,T; L^3(\mathbb{R}^3))$）会卡壳整整四十年？** 当 $q = 3$ 时，$\theta = 3/q = 1$，不等式右端变成 $C\|\mathbf{u}\|_{L^3}\|\Delta\mathbf{u}\|_{L^2}^2$！除非 $\|\mathbf{u}\|_{L^3}$ 本身小于 $\frac{\nu}{C}$，否则根本无法吸收左端的 $\nu\|\Delta\mathbf{u}\|_{L^2}^2$！直至 2003 年，L. Escauriaza、G. Seregin 与 V. Šverák 完成了惊世一跃（简称 **ESS $L^\infty_t L^3_x$ 定理**）：反设 $(0, T_*)$ 为爆破奇点而 $\|\mathbf{u}\|_{L^\infty_t L^3_x} \le M < \infty$，对奇点实施自然吹胀缩放 `(20.14)` 抽出非平凡极限古老解 $\mathbf{v}(x,t)\ (t \le 0)$，其在终值时刻满足 $\mathbf{v}(x, 0) \equiv \mathbf{0}$（因为固定球上 $L^3$ 积分在无穷小球上由绝对连续性趋于零，或在空间远处衰减）；随后对涡量方程 $\partial_t\boldsymbol{\omega} - \nu\Delta\boldsymbol{\omega} = \cdots$ 建立极其精妙的**抛物逆向唯一性（Backward Uniqueness）与空间唯一延拓 Carleman 加权不等式**，强迫 $\mathbf{v} \equiv \mathbf{0}$ 产生矛盾！这一方法也顺带封死了 Leray 当年曾怀疑的精确向后自相似爆破解 $\mathbf{u}(x,t) = \frac{1}{\sqrt{2(T_*-t)}}\mathbf{U}\!\left(\frac{x}{\sqrt{2(T_*-t)}}\right)$（此前由 Nečas–Růžička–Šverák 1996 与蔡天新/Tsai 1998 率先证伪）。$\blacksquare$

### 20.3.4 假若奇点真的降临：适宜弱解与 Caffarelli–Kohn–Nirenberg 部分正则性定理

既然目前人类既无法无条件证出三维 $L^\infty_t L^3_x$ 先验界，也未能造出光滑无外力爆破反例，数学家自然转向下一个几何追问：**退一万步讲，假若三维有限能量弱解真的在演化途中爆出了奇点，所有奇异点组成的集合 $\mathcal{S} \subset \Omega \times (0,T)$ 在四维时空中究竟能有多大？是一大片三维湍流云团、一张二维激波面、还是一根一维游走的龙卷风涡丝？**

早在 1934 年，Leray 就证明了时间投影奇异时刻集的 $1/2$ 维 Hausdorff 测度为零。1970 年代末 Vladimir Scheffer 开启了时空分形几何估计，而在 1982 年，Luis Caffarelli、Robert Kohn 与 Louis Nirenberg 在一篇长达 43 页的皇皇巨著中给出了迄今为止最深刻的里程碑——**CKN 部分正则性定理**。

要在空间局部小球内做精细几何分析，全局能量不等式 `(20.11)` 太过粗糙（它允许甲地的能量瞬移补偿乙地的能量创造）。我们必须要求弱解在每一个局部时空放大镜下都服从热力学耗散律。先作一个漂亮的先验可积性核算：在三维中，已知 $\mathbf{u} \in L^\infty_t L^2_x \cap L^2_t L^6_x$，对空间与时间同步作凸插值（取权重 $\frac{2}{5}$ 与 $\frac{3}{5}$：$\frac{1}{r} = \frac{2/5}{\infty} + \frac{3/5}{2} = \frac{3}{10}$，$\frac{1}{s} = \frac{2/5}{2} + \frac{3/5}{6} = \frac{3}{10}$），立即发现三维 Leray 弱解无条件属于时空等权空间 **$\mathbf{u} \in L^{10/3}(\Omega\times(0,T))$**！进而由压力泊松方程 $-\Delta p = \sum_{i,j}\partial_i\partial_j(u_i u_j)$（全空间情形直接由第 13 章 §13.2 Calderón–Zygmund 奇异积分算子 Riesz 变换有界性 $p = \sum_{i,j} R_i R_j(u_i u_j)$ 导出），二次项 $u_i u_j \in L^{5/3}_{t,x}$ 直接保证压力 **$p \in L^{5/3}_{\mathrm{loc}}(\Omega\times(0,T))$**！再算乘积 $p\mathbf{u}$ 的可积指数：$\frac{3}{5} + \frac{3}{10} = \frac{9}{10} < 1 \implies p\mathbf{u} \in L^{10/9}_{\mathrm{loc}}$ **严格局部可积**！这使得以下局部能量通量项在分布意义下完全良定：

**定义 20.2（适宜弱解 Suitable Weak Solution，Scheffer 1977 / CKN 1982）** 设开集 $Q = \Omega \times (0,T) \subset \mathbb{R}^3 \times \mathbb{R}_+$。称二元组 $(\mathbf{u}, p)$ 为 $Q$ 上的一个**适宜弱解**，若 $\mathbf{u} \in L^\infty(0,T; L^2(\Omega)) \cap L^2(0,T; H^1(\Omega))$，$p \in L^{5/3}(Q)$，在分布意义下满足不可压缩 Navier–Stokes 方程 `(20.3)`，且对**任意非负光滑紧支检验函数 $\phi \in C_c^\infty(Q; [0,\infty))$**，成立**局部能量不等式（Local Energy Inequality）**：

$$
\begin{aligned}
\int_\Omega |\mathbf{u}(x,t)|^2\phi(x,t)\,dx &+ 2\nu\iint_{Q_t} |\nabla\mathbf{u}|^2\phi\,dx\,ds \\
&\le \iint_{Q_t} \Big[ |\mathbf{u}|^2(\partial_s\phi + \nu\Delta\phi) + (|\mathbf{u}|^2 + 2p)(\mathbf{u}\cdot\nabla\phi) + 2(\mathbf{f}\cdot\mathbf{u})\phi \Big]\,dx\,ds,
\end{aligned} \tag{20.18}
$$

其中 $Q_t = \Omega \times (0,t)$。（通过磨光对流速度场 $\mathbf{u}^\varepsilon = \eta_\varepsilon * \mathbf{u}$ 求解正则化线性化系统 $\partial_t\mathbf{u} + (\mathbf{u}^\varepsilon\cdot\nabla)\mathbf{u} - \nu\Delta\mathbf{u} + \nabla p = \mathbf{f}$ 再令 $\varepsilon \to 0^+$，可严格证明任意初值问题总存在全局适宜弱解！）

为了正确度量抛物方程在时空中的分形维数，注意在自然缩放 `(20.14)` 下空间距离为 $r$ 时，时间跨度为 $r^2$。我们以点 $z_0 = (x_0, t_0)$ 为顶盖中心，定义向过去张开的**抛物柱体（Parabolic Cylinder）**：

$$
Q_r(x_0, t_0) := B_r(x_0) \times (t_0 - r^2, t_0) \subset \mathbb{R}^3 \times \mathbb{R},
$$

并用抛物柱族定义集合 $E \subset \mathbb{R}^3 \times \mathbb{R}$ 的 **$k$ 维抛物 Hausdorff 测度 $\mathcal{P}^k(E)$**：

$$
\mathcal{P}^k(E) := \lim_{\delta \to 0^+} \inf \left\{ \sum_{i=1}^\infty r_i^k \;\middle|\; E \subset \bigcup_{i=1}^\infty Q_{r_i}(x_i, t_i),\ 0 < r_i < \delta \right\}. \tag{20.19}
$$

（注意：在抛物度量 $d_p((x,t),(y,s)) = |x-y| + |t-s|^{1/2}$ 下，整个三维流体四维时空 $\mathbb{R}^3 \times \mathbb{R}$ 的抛物维数是 $3 + 2 = \mathbf{5}$ 维！一条以有限速度或空间静止演化的一维时间线段 $\{x_0\}\times[t_1, t_2]$，需要约 $\Delta t / r^2$ 个高为 $r^2$ 的小柱覆盖，故其 $\mathcal{P}^2$ 测度正有限，而 $\mathcal{P}^1$ 测度为 $+\infty$！）

称时空点 $z_0 = (x_0, t_0) \in Q$ 为**正则点**，若存在某邻域 $Q_{r_0}(x_0, t_0)$ 使 $\mathbf{u} \in L^\infty(Q_{r_0}(x_0, t_0))$（由 Serrin 内部抛物正则性，局部有界立即蕴含空间无穷阶光滑）；否则称 $z_0$ 为**奇异点**，全体奇异点记为闭集 $\mathcal{S} \subset Q$。

**定理 20.4（Caffarelli–Kohn–Nirenberg 部分正则性定理，1982）** 设 $(\mathbf{u}, p)$ 为三维区域 $Q = \Omega \times (0,T)$ 上对应光滑外力（如 $\mathbf{f} = \mathbf{0}$）的适宜弱解。
1. **局部尺度不变 $\varepsilon$-正则性判据**：存在仅依赖维数的普适正常数 $\varepsilon_{\mathrm{CKN}} > 0$，若点 $(x_0, t_0) \in Q$ 满足局部无量纲粘性耗散充分小：

$$
\limsup_{r \to 0^+} \frac{1}{r} \iint_{Q_r(x_0, t_0)} |\nabla\mathbf{u}(x,t)|^2\,dx\,dt < \varepsilon_{\mathrm{CKN}}, \tag{20.20}
$$

则 $(x_0, t_0)$ **必为正则点**（即存在 $r_1 > 0$ 使 $\|\mathbf{u}\|_{L^\infty(Q_{r_1}(x_0, t_0))} < \infty$）！
2. **奇异集一维抛物测度归零**：奇异点集 $\mathcal{S}$ 的一维抛物 Hausdorff 测度严格等于零：

$$
\mathcal{P}^1(\mathcal{S}) = 0 \qquad (\text{从而标准欧氏一维 Hausdorff 测度亦满足 } \mathcal{H}^1(\mathcal{S}) = 0)! \tag{20.21}
$$

> **【证明几何策略与量纲天机：为什么分母偏偏是 $r^1$？】**
> 让我们先破译判据 `(20.20)` 中因子 $\frac{1}{r}$ 的几何密码！在三维抛物柱 $Q_r$ 上对 $|\nabla\mathbf{u}|^2$ 作时空重标度 $\mathbf{u}_\lambda(y,\tau) = \lambda\mathbf{u}(\lambda y, \lambda^2\tau)$（取 $\lambda = r$）：
> - 空间体积元 $dx = r^3 dy$（贡献 $r^3$）；
> - 时间微元 $dt = r^2 d\tau$（贡献 $r^2$）；
> - 速度梯度平方 $|\nabla_x \mathbf{u}|^2 = r^{-4}|\nabla_y \mathbf{u}_r|^2$（贡献 $r^{-4}$）。
>
> 三者相乘：$r^3 \cdot r^2 \cdot r^{-4} = \mathbf{r^1}$！也就是说，**除以 $r^1$ 后的局部耗散积分 $\frac{1}{r}\iint_{Q_r} |\nabla\mathbf{u}|^2\,dx\,dt = \iint_{Q_1} |\nabla\mathbf{u}_r|^2\,dy\,d\tau$ 在自然标度群下是一个百分百严格不变的无量纲数！**
> 1. **从 `(20.20)` 到局部有界（De Giorgi 风格同心柱衰减）**：一旦尺度不变局部耗散小于阈值 $\varepsilon_{\mathrm{CKN}}$，利用 Poincaré–Sobolev 不等式控制减除球均值后的局部动能振荡，并用局部调和-泊松分解控制非局部压力项 $\frac{1}{r^2}\iint_{Q_r}|p - \bar{p}_r|^{3/2}$，通过在同心收缩抛物柱链 $Q_{\theta^k r}$ 上迭代局部能量不等式 `(20.18)`（或借助吹胀紧性归结为线性热方程光滑衰减，见芳贺-林芳华 Lin 1998 简化证明），证明尺度不变局部平均 $\frac{1}{r^2}\iint_{Q_r}(|\mathbf{u}|^3 + |p|^{3/2})\,dx\,dt$ 按几何级数快速衰减，由 Lebesgue 微分定理直接锁住 $\|\mathbf{u}\|_{L^\infty(Q_{r_1})} \le C/r_1 < \infty$！
> 2. **从 `(20.20)` 到 $\mathcal{P}^1(\mathcal{S}) = 0$ 的八行覆盖绝杀**：反过来，对于**每一个**奇异点 $z = (x,t) \in \mathcal{S}$，判据 `(20.20)` 必然失效！对任意给定的任意小尺度 $\delta > 0$，每个 $z \in \mathcal{S}$ 都存在半径 $0 < \rho_z < \delta/5$ 使得
>
> $$
> \iint_{Q_{\rho_z}(z)} |\nabla\mathbf{u}|^2\,dx\,dt \ge \frac{\varepsilon_{\mathrm{CKN}}}{2} \rho_z.
> $$
>
> 对抛物柱族 $\{Q_{\rho_z}(z)\}_{z\in\mathcal{S}}$ 应用 **Vitali 五倍覆盖引理**，可从中选出一族**两两互不相交**的子族 $\{Q_{\rho_i}(z_i)\}_{i=1}^\infty$，使得五倍放大柱族 $\{Q_{5\rho_i}(z_i)\}_{i=1}^\infty$ 完全盖住 $\mathcal{S}$！记并集 $W_\delta := \bigcup_{i=1}^\infty Q_{\rho_i}(z_i)$。由于这些小柱互不相交，它们的体积之和 $|W_\delta| \le \sum \omega_3 \rho_i^5 \le \delta^4 \omega_3 \sum \rho_i$：
> - 先粗算一步：$\sum_{i=1}^\infty (5\rho_i)^1 \le \frac{10}{\varepsilon_{\mathrm{CKN}}} \sum_{i=1}^\infty \iint_{Q_{\rho_i}} |\nabla\mathbf{u}|^2\,dx\,dt = \frac{10}{\varepsilon_{\mathrm{CKN}}} \iint_{W_\delta} |\nabla\mathbf{u}|^2\,dx\,dt \le \frac{10}{\varepsilon_{\mathrm{CKN}}} \|\nabla\mathbf{u}\|_{L^2(Q)}^2 < \infty$！这立即给出 $\mathcal{P}^1(\mathcal{S}) < \infty$，同时也证明 $|W_\delta| \le C \delta^4 \to 0$（当 $\delta \to 0^+$ 时覆盖总测度趋于零！）。
> - 再精算一步绝杀：既然 $|\nabla\mathbf{u}|^2 \in L^1(Q)$ 是全局可积函数，在测度 $|W_\delta| \to 0$ 的无穷小集合上，由积分的绝对连续性，必有 $\lim_{\delta\to 0^+} \iint_{W_\delta} |\nabla\mathbf{u}|^2\,dx\,dt = 0$！代回上式立得 $\mathcal{P}^1(\mathcal{S}) = \lim_{\delta\to 0^+} \inf \sum r_i = \mathbf{0}$！

请细细品味 $\mathcal{P}^1(\mathcal{S}) = 0$ 的震撼物理结论：**即便三维 Navier–Stokes 流体真的存在有限时间奇点，奇点在四维时空中不仅不可能是激波面或涡片，甚至连一条连续游走的一维时空曲线 $(x(t), t)$（例如某根持续爆破 0.01 秒的龙卷风涡芯轴线！）都绝对不允许存在**——因为任何非常数连续时空曲线的欧氏长度与 $\mathcal{H}^1$ 测度严格大于零，而静止点的线段 $\mathcal{P}^2 > 0 \implies \mathcal{P}^1 = +\infty$！三维粘性流体的潜在奇点，至多只能是四维时空中转瞬即逝、支离破碎的分形尘埃！

![图 20.3：三维 Navier–Stokes 标度临界相图 $(1/q, 1/p)$、超临界能量鸿沟与 CKN 抛物奇异集覆盖](./img/fig_20_3.png)

*图 20.3：千禧年大奖难题的标度几何诊断与 CKN 部分正则性。(a) 三维时空标度相图 $(1/q, 1/p)$：临界 Prodi–Serrin 线 $\frac{2}{p}+\frac{3}{q}=1$ 与大自然提供的 Leray 能量线 $\frac{2}{p}+\frac{3}{q}=\frac{3}{2}$ 之间横亘着 $\lambda^{-1/2}$ 的超临界鸿沟（右上插图显示二维下两线精确重合）；(b) Caffarelli–Kohn–Nirenberg 定理用扁平抛物柱覆盖证明奇异集 $\mathcal{P}^1(\mathcal{S})=0$，彻底排除了任何连续游走奇异涡线的存在。*

---

## 20.4 粘性消失极限的背叛：无滑移固壁、普朗特边界层与湍流 Kolmogorov 级串

### 20.4.1 固壁上的奇异摄动：普朗特 $\mathrm{Re}^{-1/2}$ 边界层与壁面涡量印刷机

现在让我们调转视线，考察另一个折磨了力学界两百年的物理悖论。空气的运动粘度约为 $\nu \approx 1.5 \times 10^{-5}\ \mathrm{m^2/s}$，水约为 $10^{-6}\ \mathrm{m^2/s}$；当一架波音客机以 $250\ \mathrm{m/s}$ 掠过长空时，机翼雷诺数高达 $\mathrm{Re} \sim 5 \times 10^7$，即无量纲方程 `(20.5)` 中粘性项前面的系数 $\frac{1}{\mathrm{Re}} \approx 2 \times 10^{-8}$ 小如微尘！

一个再自然不过的数学猜想是：**当粘性系数 $\nu \to 0^+$ 趋向零时，不可压缩 Navier–Stokes 方程的解 $\mathbf{u}^\nu$ 理应收敛到 $\nu = 0$ 的理想欧拉方程解 $\mathbf{u}^E$ 吧？**

在没有固体边界的全空间 $\mathbb{R}^n$ 或周期环面 $\mathbb{T}^n$ 中（在欧拉光滑解 $\mathbf{u}^E \in C([0,T]; H^s),\ s > \frac{n}{2}+1$ 的存续时段内），答案是**完全肯定的**：令误差 $\mathbf{w}^\nu = \mathbf{u}^\nu - \mathbf{u}^E$，作 $L^2$ 能量内积立得 $\frac{1}{2}\frac{d}{dt}\|\mathbf{w}^\nu\|_{L^2}^2 + \nu\|\nabla\mathbf{w}^\nu\|_{L^2}^2 = -b(\mathbf{w}^\nu, \mathbf{u}^E, \mathbf{w}^\nu) + \nu(\Delta\mathbf{u}^E, \mathbf{w}^\nu) \le \|\nabla\mathbf{u}^E\|_{L^\infty}\|\mathbf{w}^\nu\|_{L^2}^2 + \nu\|\Delta\mathbf{u}^E\|_{L^2}\|\mathbf{w}^\nu\|_{L^2}$，由 Grönwall 不等式证得 $\|\mathbf{u}^\nu(t) - \mathbf{u}^E(t)\|_{L^2(\mathbb{R}^n)} \le C\nu t \to 0$，收敛丝滑无阻！

然而，**一旦流场中放入一块固体壁面 $\partial\Omega$（哪怕是一根细小的圆柱或一片光滑的机翼），上述能量估计在分部积分的第一秒就当场爆炸！** 原因在于边界条件的剧烈冲突：
- 只要 $\nu > 0$（哪怕 $\nu = 10^{-100}$），二阶椭圆算子 $-\nu\Delta\mathbf{u}^\nu$ 强制气体分子在固体晶格表面平均动量归零，满足**固壁无滑移条件（No-Slip Condition）**：$\mathbf{u}^\nu|_{\partial\Omega} = \mathbf{0}$（法向与切向分量全部粘死为零！）；
- 一旦令 $\nu = 0$，最高阶二阶导数凭空蒸发，方程骤降为一阶双曲-椭圆耦合欧拉系统，仅能承受**法向不穿透条件（No-Penetration Condition）**：$\mathbf{u}^E \cdot \boldsymbol{\nu}|_{\partial\Omega} = 0$，而外流沿壁面的切向滑移速度 $U_e := \mathbf{u}^E_\tau|_{\partial\Omega}$ 通常高达数百米每秒！

当我们对误差 $\mathbf{w}^\nu = \mathbf{u}^\nu - \mathbf{u}^E$ 的粘性项 $-\nu\Delta\mathbf{u}^\nu$ 分部积分时，由于 $\mathbf{u}^E|_{\partial\Omega} \neq \mathbf{0}$，边界上会狠狠弹出一个失控项 $-\nu\int_{\partial\Omega} (\partial_{\boldsymbol{\nu}}\mathbf{u}^\nu)\cdot\mathbf{u}^E\,dS$！1904 年海德堡国际数学家大会上，德国力学大师路德维希·普朗特（Ludwig Prandtl）一举揭开了这层窗户纸：当 $\nu \to 0^+$ 时，外流绝大部分区域几乎就是无粘欧拉流，而从壁面零速度跳跃到外流滑移速度 $U_e$ 的剧烈过渡，被死死挤压在紧贴固壁的一层薄如蝉翼的**边界层（Boundary Layer）**之内！

让我们用奇异摄动标度法精确算出这层薄衣的厚度 $\delta(\nu)$。在二维局部贴体正交坐标 $(x, y)$ 中，设 $y = 0$ 为平直固壁（流体位于上半空间 $y > 0$，故壁面单位外法向为 $\boldsymbol{\nu} = (0, -1)^\top$），$x \sim O(L)$ 为沿壁切向弧长。在边界层 $0 \le y \lesssim \delta \ll L$ 内，切向速度 $u^\nu \sim O(U)$，切向导数 $\partial_x \sim L^{-1}$，而法向导数被剧烈放大为 $\partial_y \sim \delta^{-1} \gg L^{-1}$：
1. **不可压缩性决定微弱法向爬升速度**：由 $\partial_x u^\nu + \partial_y v^\nu = 0 \implies \frac{U}{L} \sim \frac{V}{\delta}$，故法向速度极小：$v^\nu \sim U \frac{\delta}{L} \ll U$；
2. **惯性与法向粘性的主控平衡（Distinguished Limit）**：在切向动量方程 $\partial_t u^\nu + u^\nu\partial_x u^\nu + v^\nu\partial_y u^\nu - \nu(\partial_x^2 u^\nu + \partial_y^2 u^\nu) + \partial_x p^\nu = 0$ 中，对流项 $u^\nu\partial_x u^\nu$ 与 $v^\nu\partial_y u^\nu$ 同为 $O(U^2/L)$，切向粘性 $\nu\partial_x^2 u^\nu \sim \nu U/L^2$ 完全可忽略，唯有**法向二阶粘性剪切 $\nu\partial_y^2 u^\nu \sim \nu \frac{U}{\delta^2}$** 必须挺身而出与对流项抗衡：

$$
\nu \frac{U}{\delta^2} \asymp \frac{U^2}{L} \quad \Longleftrightarrow \quad \frac{\delta}{L} \asymp \sqrt{\frac{\nu}{UL}} = \mathrm{Re}^{-1/2}! \tag{20.22}
$$

（例如客机机翼弦长 $L = 4\ \mathrm{m}$，$\mathrm{Re} \approx 5\times 10^7$ 时，整个粘性边界层厚度 $\delta \approx 4 / 7000 \approx 0.6\ \mathrm{mm}$，还不到一张信用卡的厚度！）作放大重标度 $Y := y/\sqrt{\nu},\ U(x,Y,t) := u^\nu(x, \sqrt{\nu}Y, t),\ V(x,Y,t) := v^\nu(x,\sqrt{\nu}Y,t)/\sqrt{\nu}$，考察法向动量方程即发现 $\partial_Y P = O(\nu) \to 0$——**边界层内部在法向根本攒不住压力差，外部欧拉流场的壁面压力 $p^E(x,0,t)$ 毫无损耗地垂直压印在边界层底部**（且在层外边缘由欧拉切向方程满足 $-\partial_x p^E(x,0,t) = \partial_t U_e + U_e\partial_x U_e$）！令 $\nu \to 0^+$，便诞生了流体力学史上鼎鼎大名的**普朗特边界层方程组（1904）**：

$$
\begin{cases}
\partial_t U + U\partial_x U + V\partial_Y U - \partial_Y^2 U = -\partial_x p^E(x,0,t) = \partial_t U_e + U_e\partial_x U_e, & Y > 0, \\
\partial_x U + \partial_Y V = 0, & Y > 0, \\
U|_{Y=0} = V|_{Y=0} = 0, \qquad \lim_{Y\to +\infty} U(x, Y, t) = U_e(x,t).
\end{cases} \tag{20.23}
$$

> **【物理洞察：壁面切向压力梯度就是全宇宙的“涡量印刷机”！】**
> 在第 19 章 §19.3 中，Kelvin 环量定理庄严宣告：无粘流体内部绝不可能从无旋初态凭空造出涡旋。那么风吹过电线呼啸而出的卡门涡街、飞机翼尖拖曳的巨大尾涡，究竟是从哪里无中生有冒出来的？
> 让我们把精确 Navier–Stokes 方程 `(20.3)`（设 $\mathbf{f}=\mathbf{0}$）直接限制到静止刚壁 $y = 0$ 上！因为在刚壁上无滑移 $\mathbf{u}^\nu(x,0,t) \equiv \mathbf{0}$，故时间导数 $\partial_t\mathbf{u}^\nu|_{y=0} = \mathbf{0}$ 且非线性对流项 $(\mathbf{u}^\nu\cdot\nabla)\mathbf{u}^\nu|_{y=0} = \mathbf{0}$ **在壁面上双双严格等于零**！切向动量方程在 $y=0$ 处结合二维涡量 $\omega = \partial_x v^\nu - \partial_y u^\nu$（注意壁面上 $\partial_x v^\nu|_{y=0}=0,\ \partial_x^2 u^\nu|_{y=0}=0 \implies -\Delta u^\nu|_{y=0} = -\partial_y^2 u^\nu|_{y=0} = +\partial_y\omega|_{y=0}$），化为一条震古烁今的精确边界涡量通量定律（Lighthill–Morton 涡量源公式）：
>
> $$
> -\nu \frac{\partial \omega}{\partial y}\bigg|_{y=0} = \nu \frac{\partial \omega}{\partial \boldsymbol{\nu}}\bigg|_{\partial\Omega} = -\frac{\partial p}{\partial x}\bigg|_{y=0}! \tag{20.24}
> $$
>
> 对照第 6 章热传导傅里叶定律（热通量 $= -\kappa \partial_y T|_{y=0}$），公式 `(20.24)` 告诉我们：**固体表面沿流向的压力梯度 $\partial_x p$，正比于壁面向流体内部泵入涡量 $\omega$ 的扩散通量！**
> 当气流绕过圆柱前半段或机翼前缘时，流道收窄加速（顺压梯度 $\partial_x p < 0$），壁面生成顺时针负涡量紧贴机体滑行；一旦越过圆柱最高点进入后半段或机翼大攻角上表面，流道扩张减速，遭遇**逆压梯度（Adverse Pressure Gradient，$\partial_x p > 0$）**！壁面立刻反向泵入异号涡量，像迎面刹车一样将紧贴壁面的低动量流体刹停，使壁面剪应力 $\tau_w \propto \partial_Y U|_{Y=0}$ 跌穿零点变为负值，底层流体发生**倒流回卷**！原本紧贴壁面的流线在回流楔子的顶托下被迫向主流猛烈弹射剥离——这就是导致飞机大攻角失速坠毁与钝体巨大压差阻力的**普朗特边界层分离（Boundary Layer Separation）**！从数学上看，在逆压梯度与非单调剖面下，退化抛物-双曲耦合的普朗特方程 `(20.23)` 极易爆发有限时间 Van Dommelen–Shen 奇点（E–Engquist 1997）与高频 Kelvin–Helmholtz 失稳（Gérard-Varet–Dormy 2010），唯有在 Oleinik 单调无回流条件或实解析初值（Sammartino–Caflisch 1998）下才局部适定。

![图 20.4：无滑移固壁普朗特边界层（$\delta \sim \mathrm{Re}^{-1/2}$）、逆压梯度涡量创生与边界层分离机制](./img/fig_20_4.png)

*图 20.4：普朗特边界层分离与壁面涡量创生机制。在紧贴无滑移固壁厚度 $\delta \sim \mathrm{Re}^{-1/2}$ 的薄层内，背风侧逆压梯度 $\partial_x p > 0$ 驱动壁面向流体扩散注入异号涡量，刹停并倒推底层低动量流体形成回流楔，迫使边界层剥离固壁并将高强度涡片抛入外流；底层同时标示出定理 20.5 判定无粘极限收敛与否的 $O(\nu)$ 级 Kato 亚层。*

既然普朗特边界层一旦分离就会摧毁经典渐近展开，那么在一般有界无滑移区域 $\Omega$ 中，粘性解 $\mathbf{u}^\nu$ 究竟在什么充要条件下才能在动能范数下收敛到理想欧拉解 $\mathbf{u}^E$？1984 年，日本数学物理泰斗加藤敏夫（Tosio Kato）给出了一个美得令人屏息的精准几何判据——神奇的是，决定生死的甚至不是厚度为 $O(\nu^{1/2})$ 的普朗特层，而是紧贴壁面厚度仅为 **$O(\nu)$** 的超薄耗散亚层！

**定理 20.5（Kato 零粘性极限等价耗散判据，1984）** 设 $\Omega \subset \mathbb{R}^n\ (n=2,3)$ 为有界光滑区域，$\mathbf{u}^E \in C^1([0,T]\times\bar{\Omega})$ 为不可压缩欧拉方程配不穿透条件 $\mathbf{u}^E\cdot\boldsymbol{\nu}|_{\partial\Omega}=0$ 的光滑解，$\mathbf{u}^\nu$ 为同初值无滑移 Navier–Stokes 方程的任意 Leray–Hopf 弱解。记距边界不超过 $c\nu$ 的超薄管状邻域为 $\Gamma_{c\nu} := \{x \in \Omega : \operatorname{dist}(x, \partial\Omega) < c\nu\}$（$c > 0$ 为任意固定常数）。则以下两条严格等价：
1. **全局动能无粘收敛**：$\lim_{\nu \to 0^+} \sup_{t \in [0,T]} \|\mathbf{u}^\nu(t) - \mathbf{u}^E(t)\|_{L^2(\Omega)} = 0$；
2. **Kato 边界亚层耗散消失**：

$$
\lim_{\nu \to 0^+} \nu \int_0^T \int_{\Gamma_{c\nu}} |\nabla\mathbf{u}^\nu(x,t)|^2\,dx\,dt = 0! \tag{20.25}
$$

*证明精髓一瞥*：为什么测试层厚度可以压薄到 $O(\nu)$ 而非 $O(\sqrt{\nu})$？Kato 构造了一个支撑集严格锁在 $\Gamma_{c\nu}$ 内的无散**边界层校正场** $\mathbf{v}_K^\nu = \nabla^\perp\big(\chi(\frac{\operatorname{dist}(x)}{\nu})\psi^E\big)$，使 $\mathbf{v}_K^\nu|_{\partial\Omega} = \mathbf{u}^E|_{\partial\Omega}$ 精确抵消欧拉滑移！计算校正场的尺寸：在厚度 $\delta_K = c\nu$ 内，$|\mathbf{v}_K^\nu| \sim O(1)$，故其自身动能 $\|\mathbf{v}_K^\nu\|_{L^2}^2 \sim c\nu \to 0$ 可忽略；其法向梯度 $|\nabla\mathbf{v}_K^\nu| \sim \frac{1}{\nu}$ 极巨，但在对修正误差 $\mathbf{u}^\nu - (\mathbf{u}^E - \mathbf{v}_K^\nu)$ 做能量估计时，唯一危险的对流交叉项是 $\int_{\Gamma_{c\nu}} |\mathbf{u}^\nu|\,|\nabla\mathbf{v}_K^\nu|\,|\mathbf{u}^\nu|\,dx$！因为 $\mathbf{u}^\nu|_{\partial\Omega} = \mathbf{0}$，由一维法向 Hardy 不等式 $\int_0^{c\nu} \frac{|\mathbf{u}^\nu|^2}{y^2}\,dy \le 4\int_0^{c\nu} |\partial_y\mathbf{u}^\nu|^2\,dy$，恰好有 $\frac{1}{\nu}\int_{\Gamma_{c\nu}} |\mathbf{u}^\nu|^2\,dx \lesssim c\nu \int_{\Gamma_{c\nu}} |\nabla\mathbf{u}^\nu|^2\,dx$——前方的 $1/\nu$ 奇异放大被壁面零值 Hardy 距离因子完美化解为公式 `(20.25)`！然而，无条件证明或推翻三维甚至二维高雷诺数分离流满足 `(20.25)`，至今仍是与千禧年问题并驾齐驱的世界级公开难题！

当边界层从钝体（如桥墩或圆柱）两侧剥离后，随着雷诺数 $\mathrm{Re} = \frac{UD}{\nu}$ 逐步升高，尾迹上演了流体力学最经典的对称性破缺交响曲：在 $\mathrm{Re} \approx 5 \sim 40$ 区间，圆柱后方维持一对上下严格镜像对称的定常闭合回流双涡泡（Föppl 涡对）；一旦越过临界值 $\mathrm{Re}_c \approx 47$（无穷维动力系统的超临界 **Hopf 分岔**！），定常对称解失去线性稳定性，任何极其微小的扰动都会触发上下两侧边界层交替剥离，在下游编织出两列旋向相反、规则交错排列的周期性行进涡旋阵列——这就是西奥多·冯·卡门（Theodore von Kármán, 1911）解析稳定性著名的**卡门涡街（Kármán Vortex Street）**（无量纲脱落频率 Strouhal 数 $\mathrm{St} = \frac{f D}{U} \approx 0.2$，正是大风天高压电线嗡鸣歌唱与塔科马海峡大桥风毁共振的幕后推手）。

![图 20.5：圆柱绕流数值模拟对比——Re=20 对称定常双回流泡 vs Re=150 对称自发破缺卡门涡街](./img/fig_20_5.png)

*图 20.5：二维圆柱绕流从定常对称态向卡门涡街的 Hopf 分岔演化（对应 §20.5 投影法计算实验）。(a) $\mathrm{Re}=20$ 时粘性扩散足以稳住尾迹，形成镜像对称的 Föppl 闭合双回流泡（升力恒为零）；(b) $\mathrm{Re}=150$ 时对称定常解失稳，上下普朗特边界层交替剥离脱落，生成正负涡核交错排列的卡门涡街；(c) 升力系数 $C_L(t^*)$ 由零分岔进入频率 $\mathrm{St} \approx 0.160$ 的稳定极限环振荡，阻力系数 $C_D(t^*)$ 呈现二倍频脉动。*

### 20.4.2 湍流第零定律、Kolmogorov $k^{-5/3}$ 惯性级串与二维逆向瀑布

如果把雷诺数从几百继续推高到 $\mathrm{Re} \sim 10^6 \sim 10^9$，卡门涡街本身也会在三维次级不稳定性下彻底碎裂，汇入充分发展的三维各向同性**湍流（Fully Developed Turbulence）**汪洋。此时，风洞实验与大气观测一致揭示了一条令人毛骨悚然的宏观物理铁律——被学界尊称为**湍流第零定律（Zeroth Law of Turbulence / 反常能量耗散 Anomalous Dissipation）**：

在固定大尺度搅拌速度 $U$ 与积分尺度 $L$ 的前提下，令流体运动粘度 $\nu \to 0^+$（即 $\mathrm{Re} \to \infty$），单位质量流体的平均粘性动能耗散率

$$
\varepsilon^\nu := \nu \left\langle |\nabla\mathbf{u}^\nu|^2 \right\rangle \xrightarrow{\;\nu \to 0^+\;} \varepsilon > 0 \qquad \left(\text{量纲标度为 } \varepsilon \asymp \frac{U^3}{L}\right)! \tag{20.26}
$$

请停下来想一想 `(20.26)` 有多么反直觉：式子最前面明明乘着趋向于零的因子 $\nu \to 0^+$，整个乘积竟然不趋于零，反而锁定在一个仅由宏观对流决定的严格正常数 $\varepsilon \sim U^3/L$ 上！（这就是为什么你在高速公路上以 $120\ \mathrm{km/h}$ 驾车时，克服空气湍流尾迹消耗的发动机功率 $P_{\text{drag}} \sim \rho U^3 A$ 完全与空气分子粘度无关！）要让 $\nu \|\nabla\mathbf{u}^\nu\|_{L^2}^2 \to \varepsilon > 0$ 成立，唯一的数学可能是：**当 $\nu \to 0^+$ 时，流场的速度梯度均方根必然以 $\|\nabla\mathbf{u}^\nu\|_{L^2} \sim \sqrt{\varepsilon/\nu} \to +\infty$ 的速率发散，极限速度场彻底丧失一阶可微性！**

1922 年，英国气象学家 Lewis Fry Richardson 写下了那首流传千古的打油诗（*“Big whirls have little whirls that feed on their velocity, and little whirls have lesser whirls and so on to viscosity”*），道出了跨尺度能量瀑布的物理图景；1941 年，苏联数学巨擘安德烈·柯尔莫哥洛夫（A. N. Kolmogorov）以雷霆万钧的对称性与量纲标度洞察，建立了现代湍流理论的基石——**K41 普适标度理论**：
1. **三大尺度区间与 DNS 维数诅咒**：能量在大尺度**含能区**（尺度 $\ell \sim L$，波数 $k \sim L^{-1}$）由外力或边界层不稳定注入；随后进入粘性完全可以忽略、各向同性且统计自相似的**惯性子区（Inertial Subrange，$L \gg \ell \gg \eta$）**，如 §20.1 几何透视所证，非线性涡拉伸在此区间分毫不耗散能量，仅以恒定跨尺度通量 $\varepsilon$（量纲 $[L^2 T^{-3}]$）像瀑布一样将能量逐级向小涡传递；直至抵达局部雷诺数 $\mathrm{Re}_\eta = \frac{u_\eta \eta}{\nu} \sim 1$ 的微米级**耗散区**，粘性摩擦才接管舞台将动能化为热能。用仅有的两个耗散端物理参数 $(\nu, \varepsilon)$ 拼出长度量纲（$[\nu^a \varepsilon^b] = L^{2a+2b} T^{-a-3b} = L^1 T^0 \implies a = 3/4, b = -1/4$），一行算出**Kolmogorov 耗散微尺度 $\eta$**：

$$
\eta := \left(\frac{\nu^3}{\varepsilon}\right)^{1/4} \asymp L\,\mathrm{Re}^{-3/4}! \tag{20.27}
$$

这意味着在三维物理盒子里用网格无模型直接数值模拟（DNS）分辨从 $L$ 到 $\eta$ 的全部涡旋，所需的空间网格总点数高达 **$N_{\mathrm{DNS}} \sim (L/\eta)^3 \asymp \mathrm{Re}^{9/4}$**！当大气边界层 $\mathrm{Re} = 10^8$ 时，$N_{\mathrm{DNS}} \sim 10^{18}$，即便动用全球最强超算也望洋兴叹（这也正是第 31 章 §31.3 物理-AI 神经算子代理模型致力于攻克的算力圣杯）。
2. **三分之一速度增量律与 $-5/3$ 能谱瀑布**：在惯性子区 $L \gg \ell \gg \eta$ 内，相距 $\ell$ 的两点速度差增量 $\delta_\ell \mathbf{u}(x) := \mathbf{u}(x + \ell\hat{\mathbf{e}}) - \mathbf{u}(x)$ 不再记得大尺度几何 $L$，也尚未感受到微观分子粘度 $\nu$，唯一支配它的物理量只有距离 $\ell$（$[L]$）与恒定能量通量 $\varepsilon$（$[L^2 T^{-3}]$）！匹配速度量纲 $[L T^{-1}]$，指数瞬间唯一锁定：

$$
\left\langle |\delta_\ell \mathbf{u}|^p \right\rangle^{1/p} \sim (\varepsilon \ell)^{\mathbf{1/3}} \quad (\text{K41 自相似标度，空间局部粗糙度恰为 Hölder 阶 } C^{0, 1/3})! \tag{20.28a}
$$

转入傅里叶波数空间 $k \sim \ell^{-1}$，设径向动能谱密度 $E(k)$ 满足总动能分解 $\frac{1}{2}\langle |\mathbf{u}|^2\rangle = \int_0^\infty E(k)\,dk$，则 $[E(k)] = [L^2 T^{-2}] / [L^{-1}] = L^3 T^{-2}$。用 $\varepsilon$（$[L^2 T^{-3}]$）与波数 $k$（$[L^{-1}]$）拼出 $L^3 T^{-2}$（$-3\alpha = -2 \implies \alpha = 2/3$；$2\alpha - \beta = 3 \implies \beta = 4/3 - 3 = -5/3$），立得流体力学皇冠上最璀璨的幂律——**Kolmogorov $-5/3$ 能谱律**：

$$
E(k) = C_K \varepsilon^{2/3} k^{-5/3} \qquad \left(L^{-1} \ll k \ll \eta^{-1}\right), \tag{20.28b}
$$

其中普适 Kolmogorov 常数经大量风洞与海洋潮汐通道实测约为 $C_K \approx 1.58$（注：在真实三维高阶矩 $p \ge 4$ 中，由于涡管在空间呈稀疏分形分布即**间歇性 Intermittency**，$\langle |\delta_\ell\mathbf{u}|^p\rangle \sim \ell^{\zeta_p}$ 的指数 $\zeta_p$ 会微幅偏离线性 $p/3$，这恰为 §20.5 凸积分埋下关键伏笔！）。

**维度反转奇观：为什么木星上的大红斑和地球台风不会像三维烟圈一样碎成微尘，反而越合越大？** 在二维流体（或受行星自转科里奥利力与薄层几何约束的准二维大气海洋大尺度环流）中，Robert Kraichnan（1967）发现了一个惊人的**双向级串（Dual Cascade）**现象！回顾第 19 章 §19.4，二维无粘流不仅守恒动能 $E = \int_0^\infty E(k)\,dk$，还因涡拉伸归零同时守恒**拟涡能（Enstrophy）** $Z = \frac{1}{2}\langle \omega^2\rangle = \int_0^\infty k^2 E(k)\,dk$！设我们在中等特征波数 $k_f$ 处注入能量与拟涡能。假若大部分动能像三维一样往高波数 $k \gg k_f$ 搬运，由于被乘上了巨大的权重 $k^2$，拟涡能积分 $\int k^2 E(k)\,dk$ 将瞬间爆表违背守恒律！唯一的出路是分道扬镳：
- 在 $k > k_f$ 的小尺度端，由恒定拟涡能通量 $\eta_Z$（量纲 $[T^{-3}]$）主导**正向拟涡能级串**，量纲匹配 $[E(k)] = \eta_Z^\alpha k^\beta \implies \alpha = 2/3, \beta = -3$，能谱呈现陡峭的 **$E(k) \sim \eta_Z^{2/3} k^{-3}$**（附对数修正）；
- 在 $k < k_f$ 的大尺度端，动能被迫掉头流向低波数，上演壮观的**逆向能量级串（Inverse Energy Cascade）$E(k) \sim \varepsilon^{2/3} k^{-5/3}$**！同号小涡旋不断相互吸引缠绕吞并，最终在容器最大几何尺度上自组织凝聚成寿命长达数百年的巨型相干偶极涡或纬向急流！

### 20.4.3 Onsager $C^{0,1/3}$ 反常耗散猜想与磨光对易子透明证明

回看 `(20.26)` 与 `(20.28a)`，1949 年诺贝尔化学奖得主 Lars Onsager 在一篇关于统计流体力学的短文中提出了一个超越时代半个多世纪的绝世猜想：**即使粘性系数严格等于零（$\nu = 0$，纯不可压缩欧拉方程弱解！），粗糙的速度场是否也能纯粹靠无穷波数级串耗散掉机械能？而守恒与耗散的分界线，是否分毫不差就卡在 Kolmogorov 的 Hölder 指数 $\gamma = 1/3$ 上？**

具体而言，Onsager 断言：（a）若欧拉弱解满足空间 Hölder 连续阶 $\gamma > 1/3$，动能必然严格守恒；（b）对任意 $\gamma < 1/3$，存在动能随时间严格递减（或凭空耗散归零）的 $C^{0,\gamma}$ 欧拉弱解！

前半部分（$\gamma > 1/3$ 刚性守恒）在 1994 年由 Peter Constantin、鄂维南（Weinan E）与 Edriss Titi 用一套惊艳绝伦的**磨光核非线性对易子估计**彻底解决（甚至放宽至 Besov 空间 $B^\gamma_{3,\infty}$）：

**命题 20.2（Constantin–E–Titi 粗糙欧拉场能量守恒定理，1994）** 设 $\mathbf{u} \in L^3\big((0,T); C^{0,\gamma}(\mathbb{T}^n)\big)$（或 Besov 空间 $L^3_t B^\gamma_{3,\infty}(\mathbb{T}^n)$）为周期环面 $\mathbb{T}^n$ 上不可压缩欧拉方程 $\partial_t\mathbf{u} + \nabla\cdot(\mathbf{u}\otimes\mathbf{u}) + \nabla p = \mathbf{0},\ \nabla\cdot\mathbf{u}=0$ 的分布弱解。若 **$\gamma > \frac{1}{3}$**，则对一切 $t \in [0,T]$ 动能严格守恒：$\|\mathbf{u}(t)\|_{L^2(\mathbb{T}^n)} \equiv \|\mathbf{u}(0)\|_{L^2(\mathbb{T}^n)}$！

**证明（十行看穿为什么临界指数必然是 $1/3$）**：
因为粗糙弱解 $\mathbf{u}$ 不能直接与自身求导作内积，我们取第 10 章 §10.1 的径向光滑紧支磨光核 $\eta_\ell(z) = \ell^{-n}\eta(z/\ell)\ (\int_{\mathbb{R}^n}\eta = 1)$，对欧拉方程作空间卷积磨光得光滑近似方程：

$$
\partial_t \mathbf{u}_\ell + \nabla\cdot(\mathbf{u}_\ell \otimes \mathbf{u}_\ell) + \nabla p_\ell = -\nabla\cdot R_\ell(\mathbf{u},\mathbf{u}), \qquad \text{其中 } R_\ell(\mathbf{u},\mathbf{u}) := (\mathbf{u}\otimes\mathbf{u})_\ell - \mathbf{u}_\ell\otimes\mathbf{u}_\ell
$$

恰为大涡模拟（LES）中著名的**亚格子雷诺应力对易子张量**！将光滑方程与 $\mathbf{u}_\ell$ 作 $L^2(\mathbb{T}^n)$ 内积，左端光滑对流项与压力项由命题 20.1 精确归零，右端分部积分给出尺度 $\ell$ 上的跨尺度能量通量：

$$
\frac{d}{dt}\left(\frac{1}{2}\int_{\mathbb{T}^n} |\mathbf{u}_\ell(x,t)|^2\,dx\right) = -\int_{\mathbb{T}^n} \nabla\mathbf{u}_\ell : R_\ell(\mathbf{u},\mathbf{u})\,dx =: -\Pi_\ell(t). \tag{20.29}
$$

初看之下，$R_\ell$ 里含 $\mathbf{u}$ 的零阶差，似乎只有 $O(\ell^\gamma)$，乘上 $|\nabla\mathbf{u}_\ell| \sim \ell^{\gamma-1}$ 只能得到 $\ell^{2\gamma - 1}$（那将要求 $\gamma > 1/2$！）。**Constantin–E–Titi 的神来之笔**是发现了对易子 $R_\ell$ 隐藏着一个精确的**二次差分代数恒等式**（验证展开右端四项，利用 $\int\eta_\ell(z)\,dz = 1$，线性交叉项全部正负抵消！）：

$$
R_\ell(\mathbf{u},\mathbf{u})(x) \equiv \int_{\mathbb{R}^n} \eta_\ell(z)\,\delta_{-z}\mathbf{u}(x)\otimes\delta_{-z}\mathbf{u}(x)\,dz - \big(\mathbf{u}(x) - \mathbf{u}_\ell(x)\big)\otimes\big(\mathbf{u}(x) - \mathbf{u}_\ell(x)\big)! \tag{20.30}
$$

其中 $\delta_{-z}\mathbf{u}(x) = \mathbf{u}(x-z) - \mathbf{u}(x)$！现在逐因子数幂次（注意在 $|z| \le \ell$ 的核支集内，$|\delta_{-z}\mathbf{u}(x)| \le [\mathbf{u}]_{C^{0,\gamma}} |z|^\gamma \lesssim \ell^\gamma$，且 $|\mathbf{u}(x) - \mathbf{u}_\ell(x)| = |\int \eta_\ell(z)\delta_{-z}\mathbf{u}(x)\,dz| \lesssim \ell^\gamma$）：
1. **二次雷诺应力贡献 $\ell^{2\gamma}$**：由 `(20.30)`，$\|R_\ell(t)\|_{L^\infty} \lesssim [\mathbf{u}(t)]_{C^{0,\gamma}}^2 \ell^{\mathbf{2\gamma}}$！
2. **磨光梯度贡献 $\ell^{\gamma - 1}$**：利用 $\int \nabla\eta_\ell(z)\,dz = \mathbf{0}$ 插入常数项 $\mathbf{u}(x)$，$\nabla\mathbf{u}_\ell(x) = \int \nabla_x\eta_\ell(z)\big(\mathbf{u}(x-z) - \mathbf{u}(x)\big)\,dz$，因 $|\nabla\eta_\ell(z)| \le \ell^{-n-1}|\nabla\eta(z/\ell)|$，积分立得 $\|\nabla\mathbf{u}_\ell(t)\|_{L^\infty} \lesssim [\mathbf{u}(t)]_{C^{0,\gamma}} \ell^{\mathbf{\gamma - 1}}$！

将二者代回 `(20.29)` 并在 $[0,t]$ 上积分：

$$
\left|\frac{1}{2}\|\mathbf{u}_\ell(t)\|_{L^2}^2 - \frac{1}{2}\|\mathbf{u}_\ell(0)\|_{L^2}^2\right| \le \int_0^t |\Pi_\ell(s)|\,ds \lesssim \ell^{(\gamma - 1) + 2\gamma} \int_0^t [\mathbf{u}(s)]_{C^{0,\gamma}}^3\,ds = \ell^{\mathbf{3\gamma - 1}} \|\mathbf{u}\|_{L^3_t C^{0,\gamma}}^3!
$$

只要 **$\gamma > \frac{1}{3}$**，指数 $3\gamma - 1 > 0$！令磨光尺度 $\ell \to 0^+$，左侧强收敛于 $\frac{1}{2}\|\mathbf{u}(t)\|_{L^2}^2 - \frac{1}{2}\|\mathbf{u}(0)\|_{L^2}^2$，右侧则随 $\ell^{3\gamma - 1} \to 0$ 彻底熄灭！证毕。$\blacksquare$

至于 Onsager 猜想更富传奇色彩的柔性另一半（$\gamma < 1/3$ 的反常耗散构造），在悬置近 70 年后，终于由 Camillo De Lellis 与 László Székelyhidi Jr.（2009）开创凸积分流派，并由 **Philip Isett（2018）** 与 Buckmaster–De Lellis–Székelyhidi–Vicol 联手画上圆满句号——而这把锋利无比的几何手术刀，紧接着便刺向了粘性三维 Navier–Stokes 方程本身！

![图 20.6：三维 Kolmogorov k^{-5/3} 正向能量瀑布 vs 二维衰减湍流逆向能量级串伪谱模拟与能谱验证](./img/fig_20_6.png)

*图 20.6：三维与二维湍流的跨尺度级串对比及 $512^2$ 去混淆傅里叶伪谱模拟。(a) 三维湍流将动能单向输运至微尺度 $\eta$ 耗散（$k^{-5/3}$ 正向瀑布，对应 Onsager $C^{0,1/3}$ 反常耗散极限），而二维湍流受动能与拟涡能双守恒约束，分裂为低波数 $k^{-5/3}$ 逆向能量级串与高波数 $k^{-3}$ 正向拟涡能级串；(b)–(d) 二维衰减湍流从高波数微涡斑经同号吞并、细丝拉伸自组织凝聚为大尺度相干偶极涡的物理空间演化全过程。*

---

## 20.5 现代前沿震荡：凸积分（Convex Integration）、弱解非唯一性与保结构投影计算

### 20.5.1 从 Nash 等距折纸到流体凸积分：粘性为何拦不住弱解自发破缺？

在长达八十余年的岁月里，偏微分方程学界普遍怀抱一种乐观信念：无粘欧拉方程因为缺乏高频阻尼，出现 Scheffer（1993）与 Shnirelman（1997）构造的“无中生有”病态弱解尚属情理之中；但三维不可压缩 Navier–Stokes 方程明明坐拥二阶拉普拉斯粘性耗散算子 $-\nu\Delta\mathbf{u}$，难道粘性磨光还镇不住微观高频振荡、还会任由弱解丧失唯一性吗？

2019 年，Tristan Buckmaster 与 Vlad Vicol 在数学界最高殿堂 *Annals of Mathematics* 发表里程碑论文，将源于微分几何的**凸积分（Convex Integration）**方法推向粘性流体，一举击碎了这一持续近百年的直觉幻象！

**定理 20.6（三维 Navier–Stokes 有限动能弱解非唯一性与能量可控定理，Buckmaster–Vicol 2019）** 在三维周期环面 $\mathbb{T}^3 = [-\pi, \pi]^3$ 上固定任意粘性系数 $\nu > 0$ 且设外力 $\mathbf{f} \equiv \mathbf{0}$。存在正常数 $\beta > 0$，使得对**任意给定的光滑非负能量轮廓函数 $e(t) \in C^\infty([0,T]; [0,\infty))$**，都存在三维不可压缩 Navier–Stokes 方程的一个有限动能分布弱解 $\mathbf{u} \in C^0\big([0,T];\, L^2_\sigma(\mathbb{T}^3) \cap H^\beta(\mathbb{T}^3)\big)$（即在分布意义下满足 $\partial_t\mathbf{u} + \nabla\cdot(\mathbf{u}\otimes\mathbf{u}) - \nu\Delta\mathbf{u} + \nabla p = \mathbf{0},\ \nabla\cdot\mathbf{u}=0$），使得在每一时刻 $t \in [0,T]$ 精确成立：

$$
\int_{\mathbb{T}^3} |\mathbf{u}(x,t)|^2\,dx = e(t)! \tag{20.31}
$$

*推论（静止水杯里的幽灵风暴）*：任取满足 $e(0) = e(T) = 0$ 但在 $(0,T)$ 内严格为正的无数个光滑函数 $e(t)$，定理 20.6 意味着从**绝对静止初态 $\mathbf{u}_0 \equiv \mathbf{0}$** 出发，除平凡零解 $\mathbf{u} \equiv \mathbf{0}$ 外，竟然还存在**无穷多个互不相同的有限动能粘性弱解**，在没有任何外力推动的情况下自行掀起漩涡风暴，随后又在时刻 $T$ 悄无声息归于死寂！

### 20.5.2 空间间歇性（Spatial Intermittency）的破壁几何与 Leray–Hopf 前沿拼图

凸积分究竟施展了怎样的几何魔法，竟能在拉普拉斯算子 $-\nu\Delta$ 的眼皮底下瞒天过海？这门技艺的血脉直接源自传奇数学家约翰·纳什（John Nash, 1954）的 **$C^1$ 等距嵌入定理**（后由 Gromov 提炼为宏大的 $h$-原理）：如果你想把一个半径为 $1$ 的标准球面不改变曲面上任何曲线弧长（等距）地塞进一个半径为 $10^{-3}$ 的微小乒乓球内部，在 $C^2$ 光滑世界里绝对不可能（高斯绝妙定理锁死了主曲率乘积 $\kappa_1\kappa_2 = 1$，极值点曲率至少为 $10^3$！）；但在 $C^1$（一阶导数连续、无二阶曲率约束）世界里，Nash 发现只需在球面上无穷多轮次地叠加上振幅极小、波长更小的高频螺旋微褶皱，每次让一阶导数平方张量 $d\mathbf{u}_q \otimes d\mathbf{u}_q$ 的平均值一步步填满目标度量的亏格，就能造出处处 $C^1$ 光滑的等距微缩折纸球！

De Lellis 与 Székelyhidi（2009）敏锐意识到：流体非线性对流项 $\mathbf{u}\otimes\mathbf{u}$ 与等距嵌入的二次型 $d\mathbf{u}\otimes d\mathbf{u}$ 具有完全同构的代数灵魂！在流体迭代第 $q$ 步（$q = 0, 1, 2, \dots$），我们维护光滑近似三元组 $(\mathbf{u}_q, p_q, \mathring{R}_q)$ 满足带误差的 **Navier–Stokes–Reynolds（NSR）弛豫方程组**：

$$
\partial_t \mathbf{u}_q + \nabla\cdot(\mathbf{u}_q \otimes \mathbf{u}_q) - \nu\Delta\mathbf{u}_q + \nabla p_q = \nabla\cdot\mathring{R}_q, \qquad \nabla\cdot\mathbf{u}_q = 0, \tag{20.32}
$$

其中 $\mathring{R}_q(x,t)$ 为对称无迹 $3\times 3$ 雷诺应力残差矩阵，目标是在步进 $q \to q+1$ 时叠加高波数无散速度微扰 $\mathbf{w}_{q+1} := \mathbf{u}_{q+1} - \mathbf{u}_q$（主特征频率 $\lambda_{q+1} \gg \lambda_q$ 超指数增长，目标残差 $\|\mathring{R}_q\|_{L^1} \le \delta_{q+1} \to 0$），使新残差 $\mathring{R}_{q+1}$ 满足：

$$
\nabla\cdot\mathring{R}_{q+1} - \nabla p_{\text{osc}} = \underbrace{\nabla\cdot\big(\mathbf{w}_{q+1}\otimes\mathbf{w}_{q+1} + \mathring{R}_q\big)}_{\text{非线性振荡抵消项}} + \underbrace{(\partial_t - \nu\Delta)\mathbf{w}_{q+1}}_{\text{线性粘性-输运误差}} + \underbrace{\nabla\cdot(\mathbf{u}_q\otimes\mathbf{w}_{q+1} + \mathbf{w}_{q+1}\otimes\mathbf{u}_q)}_{\text{Nash 剪切交叉误差}}. \tag{20.33}
$$

> **【几何透视：为什么均匀 Beltrami 驻波在粘性面前撞得粉身碎骨，而稀疏间歇射流却一举破局？】**
> 1. **欧拉方程的均匀 Beltrami 方案**：在无粘欧拉（$\nu = 0$）构造中，基底选为三维 **Beltrami 特征向量场** $\mathbf{W}_{\mathbf{k}}(\xi)$（满足旋度平行于自身：$\nabla\times\mathbf{W}_{\mathbf{k}} = \lambda\mathbf{W}_{\mathbf{k}}$，从而向量恒等式给出 $(\mathbf{W}_{\mathbf{k}}\cdot\nabla)\mathbf{W}_{\mathbf{k}} = \nabla(\frac{1}{2}|\mathbf{W}_{\mathbf{k}}|^2) - \mathbf{W}_{\mathbf{k}}\times(\nabla\times\mathbf{W}_{\mathbf{k}}) = \nabla(\frac{1}{2}|\mathbf{W}_{\mathbf{k}}|^2)$，单模态自相互作用完全化为纯梯度被压力吞掉！）。通过慢变矩阵平方根振幅函数调制有限族不同方向的 Beltrami 驻波，使其空间周期平均精确满足 $\langle \mathbf{w}_{q+1}\otimes\mathbf{w}_{q+1}\rangle = \varrho_q\mathbf{I} - \mathring{R}_q$，便能抵消上一层慢变雷诺应力 $\mathring{R}_q$！
> 2. **粘性拉普拉斯的铁壁阻击**：要抵消 $L^1$ 范数为 $\delta_{q+1}$ 的雷诺应力 $\mathring{R}_q$，微扰的能量范数必须固定在 $\|\mathbf{w}_{q+1}\|_{L^2(\mathbb{T}^3)} \asymp \delta_{q+1}^{1/2}$！如果像欧拉一样让正弦状 Beltrami 波**均匀铺满整个环面 $\mathbb{T}^3$**（空间支撑集体积占空比 $\mu_{\mathrm{vol}} \sim 1$），那么在频率 $\lambda_{q+1}$ 下，哪怕用一阶逆散度算子 $\mathcal{R} \sim |\nabla|^{-1}$ 将 $-\nu\Delta\mathbf{w}_{q+1} = \nabla\cdot(-\nu\nabla\mathbf{w}_{q+1})$ 吸收进新残差 $\mathring{R}_{q+1}$，粘性产生的 $L^1$ 应力误差也将高达：
>
> $$
> \|\mathcal{R}(-\nu\Delta\mathbf{w}_{q+1})\|_{L^1(\mathbb{T}^3)} \sim \nu \|\nabla\mathbf{w}_{q+1}\|_{L^1(\mathbb{T}^3)} \underset{\text{均匀满铺}}{\asymp} \nu \|\nabla\mathbf{w}_{q+1}\|_{L^2(\mathbb{T}^3)} \asymp \nu \lambda_{q+1} \delta_{q+1}^{1/2} \xrightarrow{\lambda_{q+1} \to \infty} +\infty!
> $$
>
> 粘性项乘上的巨大因子 $\lambda_{q+1}$ 瞬间把迭代炸得支离破碎！这在标度上完全吻合 §20.3 的诊断：均匀波没有区分 $L^1$ 与 $L^2$，一头撞上了拉普拉斯次临界高频壁垒。
> 3. **Buckmaster–Vicol 的神来之笔——空间间歇性（Spatial Intermittency）**：回想 §20.4 真实三维湍流的实验特征——高波数微涡旋从来不是均匀洒满全空间的，而是高度浓缩在体积占比极小的稀疏细丝管束中！Buckmaster 与 Vicol 用高频移位 Dirichlet 核簇将 Beltrami 波（或高速飞行的短管射流 **Intermittent Jets**）压缩进横截半径极细、空间总支撑体积仅为 $\mu_{\mathrm{vol}} = |\operatorname{supp}\mathbf{w}_{q+1}| \ll 1$ 的稀疏流管网络中！为了维持抵消 $\mathring{R}_q$ 所需的 $L^2$ 总能量 $\|\mathbf{w}_{q+1}\|_{L^2} \asymp \delta_{q+1}^{1/2}$ 不变，流管内部峰值振幅同步调高为 $\mu_{\mathrm{vol}}^{-1/2}\delta_{q+1}^{1/2}$，故 $\|\nabla\mathbf{w}_{q+1}\|_{L^2} \asymp \lambda_{q+1}\delta_{q+1}^{1/2}$ 依然很大；**但奇迹发生在 $L^1$ 范数上的 Cauchy–Schwarz 体积稀疏折扣**：
>
> $$
> \nu \|\nabla\mathbf{w}_{q+1}\|_{L^1(\mathbb{T}^3)} \le \nu \big|\operatorname{supp}\mathbf{w}_{q+1}\big|^{1/2} \|\nabla\mathbf{w}_{q+1}\|_{L^2(\mathbb{T}^3)} \asymp \nu\,\mu_{\mathrm{vol}}^{\mathbf{1/2}} \lambda_{q+1} \delta_{q+1}^{1/2}! \tag{20.34}
> $$
>
> 只需令空间体积占空比比 $\lambda_{q+1}^{-2}$ 更稀疏一点（例如三维多尺度流管取 $\mu_{\mathrm{vol}} \sim \lambda_{q+1}^{-2 - 2\varepsilon}$），前方微小的体积因子 $\mu_{\mathrm{vol}}^{1/2} \sim \lambda_{q+1}^{-1-\varepsilon}$ 便干净利落地将粘性频率因子 $\lambda_{q+1}$ 连根拔除，令整个粘性误差随 $\lambda_{q+1}^{-\varepsilon} \to 0$ 俯首称臣！

冷静的读者定会从 `(20.34)` 看出代价所在：为了压倒粘性，我们利用了 $\|\nabla\mathbf{w}_{q+1}\|_{L^1} \to 0$，但与此同时 $\|\nabla\mathbf{w}_{q+1}\|_{L^2} \asymp \lambda_{q+1}\delta_{q+1}^{1/2} \to +\infty$ 却发散至无穷大！这意味着定理 20.6 构造出的凸积分弱解虽然具有有限动能 $C^0_t L^2_x$，但累积耗散 $\|\nabla\mathbf{u}\|_{L^2_{t,x}} = +\infty$，因而**不属于定义 20.1 的 Leray–Hopf 弱解类**！

那么，具备有限粘性耗散 $\|\nabla\mathbf{u}\|_{L^2_{t,x}} < \infty$ 且服从能量不等式的**三维 Leray–Hopf 弱解，究竟是不是唯一的？** 2022 年，Dallas Albritton、Elia Brué 与 Maria Colombo（再次发表于 *Annals of Mathematics*）投下了第二颗重磅炸弹：他们彻底跳出凸积分框架，循着 Jia–Šverák 自相似分岔纲领，在三维全空间 $\mathbb{R}^3$ 中构造了一个精细的不稳定自相似涡环背景解与一个局部可积的紧支光滑（除原点 $t=0$ 自相似奇点外）体积外力 $\mathbf{f} \in L^1\big(0,T; L^2_\sigma(\mathbb{R}^3)\big)$，通过无穷维谱微扰严格证明了从零初值 $\mathbf{u}_0 \equiv \mathbf{0}$ 出发，**同时存在两个完全不同的 Leray–Hopf 适宜弱解**！至此，唯独在**无外力 $\mathbf{f} \equiv \mathbf{0}$（或光滑外力）**这一克雷千禧年最纯净的战场上，三维 Leray–Hopf 弱解的唯一性与全局光滑性依旧傲然屹立，等待着下一代几何分析学家的终极亮剑。

![图 20.7：凸积分（Convex Integration）多尺度几何——从均匀 Beltrami 波碰壁到空间间歇性射流管束](./img/fig_20_7.png)

*图 20.7：凸积分构造三维 Navier–Stokes 非唯一弱解的空间间歇性几何（定理 20.6）。(a) 第 $q$ 步弛豫系统的雷诺应力残差 $\mathring{R}_q$ 椭球分布；(b) 欧拉方程使用的均匀满铺 Beltrami 波在高频 $\lambda_{q+1}$ 下引发粘性误差 $\nu\|\nabla\mathbf{w}_{q+1}\|_{L^1} \sim \nu\lambda_{q+1}\delta_{q+1}^{1/2}$ 发散；(c) Buckmaster–Vicol 借助移位 Dirichlet 核 $D_{12}(s)$ 将能量浓缩于极稀疏的微细射流管束（占空比 $\mu_{\mathrm{vol}} \ll 1$），在不损失 $L^2$ 雷诺应力抵消能力的前提下，借 Cauchy–Schwarz 体积因子 $\mu_{\mathrm{vol}}^{1/2}$ 驯服粘性项。*

### 20.5.3 计算实验室：Chorin 算子分裂投影几何与去混淆伪谱湍流算法

在本章收官之际，让我们打通理论与数值计算的任督二脉，剖析支撑本章两项核心可视化实验（§20.4 卡门涡街钝体绕流与二维湍流双级串）的计算流体力学（CFD）保结构基石。

#### 1. 压力鞍点解耦：Chorin–Temam 投影法与 MAC 交错网格拓扑

初学者尝试编写第一个不可压缩 Navier–Stokes 求解器时，迎头撞上的第一堵墙便是：**连续性方程 $\nabla\cdot\mathbf{u} = 0$ 里完全没有压力的时间导数 $\partial_t p$，根本没法像可压缩流体那样按时间步递推压力！**

1967–1968 年，Alexandre Chorin 与 Roger Temam 独立发明了将第 19 章 §19.1 的 **Leray–Helmholtz 无散正交分解 $L^2(\Omega) = H \oplus \nabla H^1(\Omega)$** 直接翻译为时间步进算法的**算子分裂投影法（Projection / Fractional-Step Method）**。设在时刻 $t_m$ 已知离散无散速度场 $\mathbf{u}^m \in H$，推进一个时间步 $\Delta t$ 至 $t_{m+1}$ 分为两步清晰的几何动作：
- **第一步（预测步：脱轨冲出无散流形）**：暂时忽略不可压缩约束与未知压力梯度，仅沿对流-粘性方向推进（对流显式 Adams–Bashforth、粘性半隐式 Crank–Nicolson 以解除苛刻的抛物步长限制 $\Delta t \lesssim h^2/\nu$），求得中间预测速度场 $\mathbf{u}^*$：

$$
\frac{\mathbf{u}^* - \mathbf{u}^m}{\Delta t} + \big[(\mathbf{u}\cdot\nabla_h)\mathbf{u}\big]^{m+1/2} = \frac{\nu}{2}\Delta_h(\mathbf{u}^* + \mathbf{u}^m) + \mathbf{f}^{m+1/2}. \tag{20.35a}
$$

由于非线性对流扭曲了流场，此时 $\nabla_h\cdot\mathbf{u}^* \neq 0$，即点 $\mathbf{u}^*$ **偏离切出**了无散子空间 $H$！
- **第二步（投影步：泊松求解垂直拉回流形）**：寻找势函数（离散压力修正）$p^{m+1}$，将 $\mathbf{u}^*$ 沿梯度法向空间正交投射回无散流形 $H$：令 $\mathbf{u}^{m+1} := \mathbf{u}^* - \Delta t \nabla_h p^{m+1}$ 并强制施加终态零散度条件 $\nabla_h\cdot\mathbf{u}^{m+1} = 0$，两端取离散散度即得椭圆型**离散压力泊松方程**（配齐次法向 Neumann 边界条件 $\partial_{\boldsymbol{\nu}} p^{m+1}|_{\partial\Omega} = 0$ 以保证 $\mathbf{u}^{m+1}\cdot\boldsymbol{\nu}|_{\partial\Omega} = 0$）：

$$
\Delta_h p^{m+1} = \frac{1}{\Delta t}\nabla_h \cdot \mathbf{u}^*, \qquad \mathbf{u}^{m+1} = \mathbf{u}^* - \Delta t \nabla_h p^{m+1} = \mathbb{P}_h \mathbf{u}^*. \tag{20.35b}
$$

**致命空间离散陷阱与交错网格救赎**：如果在普通同位网格（Collocated Grid，将 $u, v, p$ 全部存在同一网格节点 $(i,j)$ 上）直接采用标准二阶中心差分 $(\nabla_h p)_{i,j} = \big(\frac{p_{i+1,j}-p_{i-1,j}}{2h}, \frac{p_{i,j+1}-p_{i,j-1}}{2h}\big)$，奇数点与偶数点彻底脱钩！高频交替振荡的**棋盘格伪压力场** $p_{i,j} = (-1)^{i+j}$ 其中心差分梯度竟然处处恒等于零 $(\nabla_h p)_{i,j} \equiv \mathbf{0}$，导致压力泊松矩阵奇异崩溃并污染整个流场（这正是第 30 章 §30.4 混合有限元 Inf-Sup 失稳的有限差分原型）！Harlow 与 Welch（1965）设计的 **MAC 交错网格（Marker-and-Cell Staggered Grid）** 从拓扑根源上斩除了这一恶疾：将标量压力 $p_{i,j}$ 置于控制体中心（2-胞腔对偶 0-点），水平速度 $u_{i+1/2, j}$ 置于左右竖直边中心，铅直速度 $v_{i, j+1/2}$ 置于上下水平边中心！此时法向通量散度 $\frac{u_{i+1/2,j}-u_{i-1/2,j}}{h} + \frac{v_{i,j+1/2}-v_{i,j-1/2}}{h}$ 与跨边压力差梯度 $\frac{p_{i+1,j}-p_{i,j}}{h}$ 不跨格紧邻咬合，不仅零空间唯余常数，更在离散内积下严格保持负伴随拓扑恒等式 **$\operatorname{div}_h = -(\operatorname{grad}_h)^\top$**，使离散压力功 $\langle \nabla_h p, \mathbf{u}_h\rangle_h = -\langle p, \nabla_h\cdot\mathbf{u}_h\rangle_h \equiv 0$ 精确到机器浮点零！

#### 2. 二维周期湍流伪谱求解器与 Orszag $2/3$ 去混淆核心实现

在无边界二维周期环面 $\mathbb{T}^2 = [0, 2\pi)^2$ 上模拟高雷诺数湍流逆向能量级串（图 20.6）时，最高精度的利器是**涡量-流函数傅里叶伪谱法（Fourier Pseudospectral Method）**。引入标量涡量 $\omega = \partial_1 u_2 - \partial_2 u_1$ 与流函数 $\psi$（$-\Delta\psi = \omega,\ \mathbf{u} = (-\partial_2\psi, \partial_1\psi)^\top$），在傅里叶波数空间 $\xi = (\xi_1, \xi_2) \in \mathbb{Z}^2$ 中，泊松求逆与不可压缩投影退化为零成本的逐点代数除法：$\hat{\psi}(\xi) = |\xi|^{-2}\hat{\omega}(\xi)$（$\xi \neq \mathbf{0}$），$\hat{u}_1(\xi) = -i\xi_2 |\xi|^{-2}\hat{\omega}(\xi)$，$\hat{u}_2(\xi) = i\xi_1 |\xi|^{-2}\hat{\omega}(\xi)$！

为了将非线性对流项 $\mathbf{u}\cdot\nabla\omega$ 的计算复杂度从傅里叶卷积的 $O(N^4)$ 降至 $O(N^2 \log N)$，伪谱法通过快速傅里叶逆变换（IFFT）回到物理网格逐点相乘，再通过正变换（FFT）转回谱空间。然而，在 $N \times N$ 离散网格（最高分辨率 Nyquist 波数为 $K_{\max} = N/2$）上，两个波数分别为 $\xi'$ 与 $\xi''$ 的高频模态相乘会产生和波数 $\xi' + \xi''$；一旦某分量超出 $[-N/2, N/2)$，离散指数函数 $e^{i(\xi'_1+\xi''_1)x_1}$ 在网格点上会模 $N$ 折叠伪装成低频假模态 $\xi'_1 + \xi''_1 \mp N$——这种**混叠误差（Aliasing Error）**破坏了离散拟涡能反对称守恒，常诱发高频伪能量雪崩！Steven Orszag（1971）证明了简洁优雅的 **$2/3$ 去混淆法则（2/3 De-aliasing Rule）**：只需在每次非线性相乘前，将满足 $\max(|\xi_1|, |\xi_2|) > \lfloor N/3 \rfloor$ 的外圈高频系数清零，任何二次乘积折叠回来的伪模态都必定落在 $|\xi_\infty| > N - 2(N/3) = N/3$ 的废弃缓冲带内，保留的有效核心频带 $|\xi_\infty| \le N/3$ **实现零混叠谱精度精确卷积**！再配合精确吸收线性粘性刚性项 $-\nu|\xi|^2\hat{\omega}$ 的**积分因子四阶 Runge–Kutta 法（IF-RK4）**，短短五十行代码即可构建专业级二维湍流级串实验台：

```python
import numpy as np

def solve_2d_ns_turbulence_pseudospectral(omega0, nu=1e-4, dt=2e-3, n_steps=2500):
    """二维不可压缩 Navier-Stokes 涡量-流函数伪谱求解器 (Orszag 2/3 去混淆 + IF-RK4)"""
    N = omega0.shape[0]
    k1d = np.fft.fftfreq(N, d=1.0 / N)                 # 傅里叶波数 [0, 1, ..., N/2-1, -N/2, ..., -1]
    kx, ky = np.meshgrid(k1d, k1d, indexing='ij')
    k_sq = kx**2 + ky**2
    inv_k_sq = np.where(k_sq > 0, 1.0 / np.maximum(k_sq, 1.0), 0.0)

    # Orszag 2/3 规则无混叠掩膜：严格滤除 |kx| > N/3 或 |ky| > N/3 的高频模态
    k_cut = N // 3
    dealias_mask = (np.abs(kx) <= k_cut) & (np.abs(ky) <= k_cut)

    def nonlinear_advection_hat(w_hat):
        """在物理空间计算 -F(u · grad(omega)) 并执行双向 2/3 去混淆"""
        w_clean = w_hat * dealias_mask
        psi_hat = inv_k_sq * w_clean
        u = np.fft.ifft2(-1j * ky * psi_hat).real
        v = np.fft.ifft2( 1j * kx * psi_hat).real
        wx = np.fft.ifft2(1j * kx * w_clean).real
        wy = np.fft.ifft2(1j * ky * w_clean).real
        return -np.fft.fft2(u * wx + v * wy) * dealias_mask

    # 预计算半步与整步精确高斯热核粘性衰减乘子 exp(-nu * |xi|^2 * dt / 2)
    E_half = np.exp(-0.5 * nu * k_sq * dt)
    E_full = E_half ** 2
    w_hat = np.fft.fft2(omega0) * dealias_mask

    for _ in range(n_steps):                           # 积分因子四阶 Runge-Kutta 步进
        k1 = dt * nonlinear_advection_hat(w_hat)
        k2 = dt * nonlinear_advection_hat(E_half * (w_hat + 0.5 * k1))
        k3 = dt * nonlinear_advection_hat(E_half * w_hat + 0.5 * k2)
        k4 = dt * nonlinear_advection_hat(E_full * w_hat + E_half * k3)
        w_hat = E_full * w_hat + (E_full * k1 + 2.0 * E_half * (k2 + k3) + k4) / 6.0

    # 基于 Plancherel 恒等式无偏统计各向同性径向动能谱 E(k) = (1/2) sum_{|xi|≈k} |u_hat|^2 / N^4
    speed_hat_sq = k_sq * (inv_k_sq ** 2) * (np.abs(w_hat) ** 2) / (N ** 4)
    k_mag = np.rint(np.sqrt(k_sq)).astype(int)
    E_spectrum = 0.5 * np.bincount(k_mag.ravel(), weights=speed_hat_sq.ravel())[:k_cut]
    return np.fft.ifft2(w_hat).real, E_spectrum
```

![图 20.8：MAC 交错网格离散无散拓扑与 Chorin–Temam 算子分裂正交投影几何](./img/fig_20_8.png)

*图 20.8：不可压缩 Navier–Stokes 求解器的离散保结构几何。(a) 同位中心差分因跨格脱钩滋生棋盘格伪压力零模，而 Harlow–Welch MAC 交错网格将速度法向分量赋给边中心、压力赋给体中心，在离散层面严格复刻分部积分负伴随恒等式 $\operatorname{div}_h = -\operatorname{grad}_h^\top$；(b) Chorin–Temam 投影法先执行无约束对流-粘性预测得 $\mathbf{u}^*$，再通过压力泊松方程沿梯度正交补 $-\Delta t\nabla_h p^{m+1}$ 垂直投射回无散子空间 $H_h$。*

---

## 本章小结：物理—几何—分析对照表

本章从微观牛顿粘性应力出发，完整走过了不可压缩 Navier–Stokes 方程从经典层流、全局湍流弱解、千禧年超临界标度鸿沟、普朗特边界层分离到当代凸积分非唯一性革命的壮阔征途。核心脉络凝练如下表：

| 核心议题 | 物理原型与主控机制 | 几何结构与标度透视 | 代表性严格定理与判据 |
| :--- | :--- | :--- | :--- |
| **本构与能量耗散**<br>（`§20.1`） | 血管 Hagen–Poiseuille 流、细菌 Stokes 游动；雷诺数 $\mathrm{Re} = \frac{UL}{\nu}$ | 应变率-涡旋 $\mathrm{O}(n)$ 正交分解；对流场严格相切于无穷维动能球面 $b(\mathbf{u},\mathbf{u},\mathbf{u}) \equiv 0$ | **命题 20.1**：无滑移/全空间动能耗散率精确等于粘性乘拟涡能 $-\nu\|\boldsymbol{\omega}\|_{L^2}^2$ |
| **全局弱解与二维光滑**<br>（`§20.2`） | 有限动能粗糙“湍流解”跨越潜在奇点；二维平面粘性涡斑平滑 | Stokes 谱基有限维球投影 + Aubin–Lions 时空紧性；二维 $L^2$ 恰卡在标度临界线 | **定理 20.1**（Leray–Hopf 任意维全局弱解）<br>**定理 20.2**（Ladyzhenskaya 二维全局唯一光滑） |
| **千禧年超临界与部分正则性**<br>（`§20.3`） | 三维微细涡核内局部雷诺数 $\mathrm{Re}_r \lesssim r^{-1/2}$ 失控逃逸；Tao 平均化爆破模型 | 自然缩放 $\lambda\mathbf{u}(\lambda x, \lambda^2 t)$ 下三维能量按 $\lambda^{-1/2}$ 超临界缩水；五维抛物时空覆盖 | **定理 20.3**（Prodi–Serrin / ESS $L^\infty_t L^3_x$ 准则）<br>**定理 20.4**（CKN 奇异集 $\mathcal{P}^1(\mathcal{S}) = 0$） |
| **边界层分离与湍流级串**<br>（`§20.4`） | 大攻角机翼失速、卡门涡街、湍流第零定律反常耗散与大气双级串 | 厚度 $\mathrm{Re}^{-1/2}$ 普朗特奇异摄动与壁面逆压梯度涡量印刷机；磨光对易子双差分 | **定理 20.5**（Kato $O(\nu)$ 亚层无粘极限判据）<br>**命题 20.2**（Onsager $\gamma > 1/3$ 刚性守恒） |
| **凸积分与保结构计算**<br>（`§20.5`） | 间歇性微细湍流射流；不可压缩棋盘格伪压抑制与无混叠谱模拟 | 稀疏流管占空比 $\mu_{\mathrm{vol}}^{1/2}$ 折扣击败粘性 $\lambda_{q+1}$；MAC 交错伴随与 Hodge 正交投影 | **定理 20.6**（Buckmaster–Vicol 弱解非唯一）与 ABC 带外力 Leray–Hopf 非唯一性 |

**通往下游章节的桥梁**：
1. 本章 §20.3 CKN 定理与 ESS 定理中崭露头角的**标度不变局部吹胀放大镜（Blow-up Analysis）**，将在紧接的**第 21 章（自由边界问题）**中由 Luis Caffarelli 演绎到出神入化的极致，用于分类冰水相变与弹性接触边界的奇异切锥；
2. 本章 §20.1 唯象引入的牛顿粘性系数 $\nu$ 与不可压缩 Navier–Stokes 方程本身，将在**第 28 章 §28.3（希尔伯特第六问题）**中从微观稀薄气体 Boltzmann 动理学方程出发，经 Chapman–Enskog 渐近展开与 Golse–Saint-Raymond 定理被严格数学推导出来；
3. 本章 §20.5 揭示的 MAC 交错网格散度-梯度精确伴随性与无散投影拓扑，将在**第 30 章 §30.3–§30.4（离散外微分 DEC 与有限元外微分 FEEC）**中升华为任意弯曲流形网格上的精确离散 de Rham 上同调复形，并在**第 31 章 §31.3（傅里叶神经算子 FNO）**中赋能超快高雷诺数湍流代理大模型。

---

## 精选分层习题

### 一、物理建模与解析求解

**习题 20.1（Hagen–Poiseuille 椭圆管流与二维 Taylor–Green 粘性衰减涡精确解）**
1. 设不可压缩粘性流体沿横截面为椭圆 $\Omega_\perp = \{(x_1, x_2) \in \mathbb{R}^2 : \frac{x_1^2}{a^2} + \frac{x_2^2}{b^2} < 1\}\ (a, b > 0)$ 的无限长直管道在恒定轴向压降 $-\partial_3 p = G > 0$ 下作定常平行层流 $\mathbf{u} = (0, 0, w(x_1, x_2))^\top$，管壁无滑移 $w|_{\partial\Omega_\perp} = 0$。试通过二次多项式试探显式求出速度分布 $w(x_1, x_2)$ 与截面总体积流量 $Q(a,b)$；证明在横截面积 $|\Omega_\perp| = \pi ab = A_0$ 固定的所有椭圆血管中，唯独正圆截面（$a=b$）流量最大（呼应第 9 章等周极值思想！）。
2. 在二维周期环面 $\mathbb{T}^2 = [0, 2\pi)^2$ 上验证 **Taylor–Green 涡场**
   $$u_1(x_1, x_2, t) = \sin(k x_1)\cos(k x_2) e^{-2\nu k^2 t}, \qquad u_2(x_1, x_2, t) = -\cos(k x_1)\sin(k x_2) e^{-2\nu k^2 t} \quad (k \in \mathbb{Z}_+)$$
   配适当压力 $p(x_1, x_2, t)$ 是无外力不可压缩 Navier–Stokes 方程的精确光滑解（尽管此处 $(\mathbf{u}\cdot\nabla)\mathbf{u} \not\equiv \mathbf{0}$！），显式求出压力场 $p$，并解释为什么在三维中将类似三角函数叠成三正交涡（Taylor–Green 1937 三维初值）后，非线性项不再是纯梯度，从而立即激发高次谐波级串！

> **【思路提示】** (1) 验证非线性项 $w\partial_3\mathbf{u} \equiv \mathbf{0}$，方程化为 $-\nu(\partial_1^2 + \partial_2^2)w = G$。直接令 $w(x_1,x_2) = C\big(1 - \frac{x_1^2}{a^2} - \frac{x_2^2}{b^2}\big)$ 自动满足椭圆边界为零，求拉普拉斯定出 $C = \frac{G}{2\nu}\frac{a^2 b^2}{a^2+b^2}$，积分得 $Q = \frac{\pi G}{4\mu}\frac{a^3 b^3}{a^2+b^2} = \frac{G A_0^3}{4\pi^2\mu}\frac{1}{a/b + b/a}$，由均值不等式 $a/b + b/a \ge 2$ 立见正圆最优。(2) 计算二维涡量 $\omega = 2k\sin(kx_1)\sin(kx_2)e^{-2\nu k^2 t}$ 恰好是拉普拉斯本征函数 $-\Delta\psi = 2k^2\psi \implies \omega = 2k^2\psi$，故二维雅可比行列式 $\mathbf{u}\cdot\nabla\omega = \{\psi, 2k^2\psi\} \equiv 0$，即 $(\mathbf{u}\cdot\nabla)\mathbf{u}$ 纯为梯度 $-\frac{1}{4}(\cos 2kx_1 + \cos 2kx_2)e^{-4\nu k^2 t}$ 的梯度，可被压力完全吸收；而三维中涡拉伸项 $(\boldsymbol{\omega}\cdot\nabla)\mathbf{u} \neq \mathbf{0}$ 无法表为梯度，瞬间衍生倍频模式 $2k, 3k, \dots$。

**习题 20.2（Burgers 涡管精确解：三维涡拉伸与粘性扩散的微观动态平衡）**
在真实三维湍流耗散末端，微尺度涡丝之所以没有无限坍缩成零半径线奇点，靠的正是拉伸变细与粘性外扩的动态平衡——J. M. Burgers（1948）发现了刻画这一机制的著名精确解。设三维全空间无外力背景轴对称拉伸应变流叠加水平旋流：
$$\mathbf{u}(x_1, x_2, x_3, t) = \left( -\frac{\gamma}{2}x_1 - \frac{\Gamma(r,t)}{2\pi r^2}x_2,\ -\frac{\gamma}{2}x_2 + \frac{\Gamma(r,t)}{2\pi r^2}x_1,\ \gamma x_3 \right)^\top,$$
其中拉伸率常数 $\gamma > 0$，$r = \sqrt{x_1^2 + x_2^2}$，$\Gamma(r,t) = \oint_{C_r}\mathbf{u}\cdot d\mathbf{x}$ 为半径 $r$ 圆周上的环量，总无穷远环量固定为 $\Gamma_\infty > 0$。
1. 验证 $\nabla\cdot\mathbf{u} \equiv 0$，证明涡量仅有竖直分量 $\boldsymbol{\omega} = (0, 0, \omega_3(r,t))^\top$（其中 $\omega_3 = \frac{1}{2\pi r}\partial_r\Gamma$），并从三维涡量方程导出 $\omega_3(r,t)$ 满足的径向 Fokker–Planck 型方程：$\partial_t\omega_3 - \frac{\gamma}{2r}\partial_r(r^2 \omega_3) = \frac{\nu}{r}\partial_r(r\partial_r\omega_3)$。
2. 求出稳态高斯涡核精确解 $\omega_3^{\mathrm{stat}}(r)$ 及其特征 **Burgers 半径** $r_B(\nu, \gamma)$；计算该涡管在单位轴向长度上由旋流分量产生的粘性拟涡能耗散率 $\mathcal{D}_1(\nu) := \nu \iint_{\mathbb{R}^2} |\omega_3^{\mathrm{stat}}(r)|^2\,dx_1\,dx_2$ 在 $\nu \to 0^+$ 时的渐近行为，阐明其对湍流间歇耗散的物理启示。

> **【思路提示】** (1) 注意轴向拉伸 $(\boldsymbol{\omega}\cdot\nabla)\mathbf{u} = (0,0,\gamma\omega_3)^\top$ 与径向向内挤压对流 $-\frac{\gamma}{2}r\partial_r\omega_3$ 合并恰为散度形式 $\frac{\gamma}{2r}\partial_r(r^2\omega_3)$，保证总环量 $\iint_{\mathbb{R}^2} \omega_3\,dx_1dx_2 = \Gamma_\infty$ 永恒守恒！(2) 稳态方程积分一次结合原点正则性得 $-\frac{\gamma}{2}r\omega_3 = \nu\partial_r\omega_3 \implies \omega_3^{\mathrm{stat}}(r) = \frac{\gamma\Gamma_\infty}{4\pi\nu}\exp\!\left(-\frac{\gamma r^2}{4\nu}\right)$，故 Burgers 平衡半径为 $r_B = \sqrt{4\nu/\gamma}$。积分算出单位长度耗散率 $\mathcal{D}_1(\nu) = \nu \int_0^\infty \left(\frac{\gamma\Gamma_\infty}{4\pi\nu}\right)^2 e^{-\frac{\gamma r^2}{2\nu}} 2\pi r\,dr = \frac{\gamma\Gamma_\infty^2}{8\pi}$——**粘性系数 $\nu$ 在分子与分母中完美约消，耗散率完全独立于 $\nu$**！这正是 §20.4.2 湍流第零定律反常耗散最鲜活的三维精确微观原型。

---

### 二、几何结构与先验估计证明

**习题 20.3（自由滑移弯曲边界上的曲率耗散恒等式：为什么无滑移与自由滑移天差地别？）**
设 $\Omega \subset \mathbb{R}^2$ 为具有光滑边界 $\partial\Omega$ 的有界单连通区域，单位外法向为 $\boldsymbol{\nu}$，沿边界正向单位切向量为 $\boldsymbol{\tau} = (-\nu_2, \nu_1)^\top$，边界有向曲率定义为 $\kappa(s)$（满足 Frenet 公式 $\frac{d\boldsymbol{\tau}}{ds} = -\kappa\boldsymbol{\nu},\ \frac{d\boldsymbol{\nu}}{ds} = \kappa\boldsymbol{\tau}$，圆盘上 $\kappa = 1/R > 0$）。考察光滑无散速度场 $\mathbf{u}$ 仅满足不穿透条件 $\mathbf{u}\cdot\boldsymbol{\nu}|_{\partial\Omega} = 0$（允许非零切向滑移速度 $u_\tau := \mathbf{u}\cdot\boldsymbol{\tau}|_{\partial\Omega}$）。
1. 证明牛顿真实物理变形能耗散（由应变率张量 `(20.2)` 给出：$2\nu\|D(\mathbf{u})\|_{L^2(\Omega)}^2$）、狄利克雷梯度积分 $\nu\|\nabla\mathbf{u}\|_{L^2(\Omega)}^2$ 与涡量平方积分 $\nu\|\omega\|_{L^2(\Omega)}^2$ 三者之间满足精确黎曼边界曲率恒等式：
   $$2\int_\Omega |D(\mathbf{u})|^2\,dx = \int_\Omega |\omega|^2\,dx - 2\int_{\partial\Omega} \kappa(s)\,|u_\tau(s)|^2\,ds, \qquad \int_\Omega |\nabla\mathbf{u}|^2\,dx = \int_\Omega |\omega|^2\,dx - \int_{\partial\Omega} \kappa(s)\,|u_\tau(s)|^2\,ds.$$
2. 若在自由界面（如气泡表面）施加切向剪应力为零的 **Navier 自由滑移条件** $\boldsymbol{\tau}\cdot D(\mathbf{u})\boldsymbol{\nu}|_{\partial\Omega} = 0$，推导边界上涡量与切向滑移速度的代数锁定关系 $\omega|_{\partial\Omega} = 2\kappa u_\tau$，对比 §20.4 无滑移壁面 $O(\mathrm{Re}^{-1/2})$ 奇异涡量层，解释为什么自由液面边界层要温和得多（涡量在边界保持 $O(1)$ 有界！）。

> **【思路提示】** (1) 利用 §20.1 证明中的点态恒等式 $|\nabla\mathbf{u}|^2 - |\omega|^2 = \nabla\cdot\big((\mathbf{u}\cdot\nabla)\mathbf{u}\big)$（因 $\nabla\cdot\mathbf{u}=0$）以及 $2|D(\mathbf{u})|^2 = |\nabla\mathbf{u}|^2 + \operatorname{tr}((\nabla\mathbf{u})^2) = 2|\nabla\mathbf{u}|^2 - |\omega|^2$。由散度定理，$\int_\Omega \nabla\cdot((\mathbf{u}\cdot\nabla)\mathbf{u})\,dx = \int_{\partial\Omega} \big((\mathbf{u}\cdot\nabla)\mathbf{u}\big)\cdot\boldsymbol{\nu}\,ds$。在边界上 $\mathbf{u} = u_\tau\boldsymbol{\tau}$，沿弧长求导 $(\mathbf{u}\cdot\nabla)\mathbf{u}|_{\partial\Omega} = u_\tau \frac{d}{ds}(u_\tau\boldsymbol{\tau}) = u_\tau u_\tau'\boldsymbol{\tau} - \kappa u_\tau^2\boldsymbol{\nu}$，与外法向 $\boldsymbol{\nu}$ 内积即得 $-\kappa |u_\tau|^2$！（可用圆盘刚体旋转 $\mathbf{u} = (-x_2, x_1)^\top$ 秒验号差：此时 $D(\mathbf{u})\equiv \mathbf{0}$，$|\omega|=2 \implies \int_{B_R}|\omega|^2 = 4\pi R^2$，而 $\kappa = 1/R,\ u_\tau = R \implies 2\int_{\partial B_R} \kappa u_\tau^2\,ds = 4\pi R^2$，相减严格为零！）。(2) 将 $\mathbf{u}$ 在局部贴体正交标架 $(s, \eta)$（$\eta$ 为距边界的内法向距离，圆盘上 $\eta = R - r$）下展开切向剪应力 $2\boldsymbol{\tau}\cdot D(\mathbf{u})\boldsymbol{\nu}|_{\partial\Omega} = -\partial_\eta u_\tau - \kappa u_\tau = 0$ 与涡量 $\omega|_{\partial\Omega} = -\partial_\eta u_\tau + \kappa u_\tau$，消去法向导数 $-\partial_\eta u_\tau = \kappa u_\tau$ 立得 $\omega|_{\partial\Omega} = 2\kappa u_\tau$，不产生无界涡量奇异峰值。

**习题 20.4（三维次临界 $H^1$ 强解的局部存在性与最小有限时间爆破速率下界）**
在三维全空间 $\mathbb{R}^3$（或环面 $\mathbb{T}^3$）上考察无外力不可压缩 Navier–Stokes 方程，设初值 $\mathbf{u}_0 \in H^1_\sigma(\mathbb{R}^3)$。
1. 利用三维 Agmon / Gagliardo–Nirenberg 不等式 $\|\mathbf{u}\|_{L^\infty(\mathbb{R}^3)} \le C \|\nabla\mathbf{u}\|_{L^2}^{1/2} \|\Delta\mathbf{u}\|_{L^2}^{1/2}$，证明光滑解的拟涡能 $Y(t) := \|\nabla\mathbf{u}(t)\|_{L^2(\mathbb{R}^3)}^2$ 满足非线性常微分不等式：
   $$\frac{d}{dt}Y(t) + \nu\|\Delta\mathbf{u}(t)\|_{L^2}^2 \le \frac{C_1}{\nu^3} Y(t)^3.$$
2. 求解伯努利型常微分不等式 $\dot{Y} \le \frac{C_1}{\nu^3}Y^3$，给出局部光滑强解的保底存续时间下界 $T_{\mathrm{loc}} \ge \frac{\nu^3}{2 C_1 \|\nabla\mathbf{u}_0\|_{L^2}^4}$；并证明：若光滑解在有限时刻 $T_* < \infty$ 发生首次奇异爆破，则梯度范数趋近 $T_*$ 时必须至少按 $-1/4$ 幂律爆炸：
   $$\|\nabla\mathbf{u}(t)\|_{L^2(\mathbb{R}^3)} \ge \frac{c_0\,\nu^{3/4}}{(T_* - t)^{1/4}} \qquad (\forall\, t \in [0, T_*));$$
   最后结合总动能耗散积分 $\nu\int_0^\infty Y(s)\,ds \le \frac{1}{2}\|\mathbf{u}_0\|_{L^2}^2$，直接证出**小雷诺数全局光滑定理**：若尺度不变乘积 $\|\mathbf{u}_0\|_{L^2(\mathbb{R}^3)} \|\nabla\mathbf{u}_0\|_{L^2(\mathbb{R}^3)} \le c_1 \nu^2$，则三维光滑解全局永恒存在！

> **【思路提示】** (1) 与 $-\Delta\mathbf{u}$ 作内积得 $\frac{1}{2}\dot{Y} + \nu\|\Delta\mathbf{u}\|_{L^2}^2 \le \|\mathbf{u}\|_{L^\infty}\|\nabla\mathbf{u}\|_{L^2}\|\Delta\mathbf{u}\|_{L^2} \le C\|\nabla\mathbf{u}\|_{L^2}^{3/2}\|\Delta\mathbf{u}\|_{L^2}^{3/2}$，施用指数对 $(4, 4/3)$ 的 Young 不等式吸收 $\frac{\nu}{2}\|\Delta\mathbf{u}\|_{L^2}^2$ 立得右端 $\frac{C_1}{\nu^3}\|\nabla\mathbf{u}\|_{L^2}^6 = \frac{C_1}{\nu^3}Y^3$。(2) 分离变量 $-\frac{d}{ds}(Y(s)^{-2}) \le \frac{2C_1}{\nu^3}$，在 $[t, T)$ 积分并令 $Y(T) \to +\infty$ 即得 $Y(t)^{-2} \le \frac{2C_1}{\nu^3}(T_* - t)$，开四次方即得最小爆破下界（注意核查该下界在自然缩放 `(20.14)` 下恰与 $L^\infty_t \dot{H}^{1/2}_x$ 同标度！）。对小初值，若 $\|\mathbf{u}_0\|_{L^2}\|\nabla\mathbf{u}_0\|_{L^2} \ll \nu^2$，利用第一项 $\nu\|\Delta\mathbf{u}\|_{L^2}^2 \ge \nu \frac{\|\nabla\mathbf{u}\|_{L^2}^4}{\|\mathbf{u}\|_{L^2}^2}$（插值 $\|\nabla\mathbf{u}\|_{L^2}^2 = -(\mathbf{u}, \Delta\mathbf{u}) \le \|\mathbf{u}\|_{L^2}\|\Delta\mathbf{u}\|_{L^2}$！），当 $\frac{C_1}{\nu^3}Y(0)^3 < \frac{\nu Y(0)^2}{\|\mathbf{u}_0\|_{L^2}^2}$ 即 $\|\mathbf{u}_0\|_{L^2}^2 Y(0) < \frac{\nu^4}{C_1}$ 时，初始时刻 $\dot{Y}(0) < 0$ 且 $\|\mathbf{u}(t)\|_{L^2}$ 单调不增，故 $Y(t)$ 严格单调递减永不回头！

**习题 20.5（Serrin 弱-强唯一性定理 Weak–Strong Uniqueness：为什么强解一旦存在就统领所有 Leray 弱解？）**
定理 20.6 揭示一般 $C_t L^2_x$ 弱解严重不唯一；但若规定弱解必须满足定义 20.1 的**强能量不等式**（Leray–Hopf 类），只要存在**一个**落在临界 Prodi–Serrin 类的强解，一切非唯一幽灵都会灰飞烟灭！设在 $\mathbb{T}^3 \times (0,T)$（外力 $\mathbf{f}=\mathbf{0}$）上，$\mathbf{u}$ 为对应初值 $\mathbf{u}_0 \in H$ 的任意 Leray–Hopf 弱解，而 $\mathbf{v}$ 为对应**同一初值 $\mathbf{u}_0$** 且额外满足 Prodi–Serrin 条件 $\mathbf{v} \in L^p(0,T; L^q(\mathbb{T}^3))\ (\frac{2}{p}+\frac{3}{q}=1,\ 3 < q \le \infty)$ 的解。
1. 注意 $\mathbf{u}$ 本身不能直接与 $\partial_t\mathbf{u}$ 配对（只能用能量不等式 $\frac{1}{2}\|\mathbf{u}(t)\|_{L^2}^2 + \nu\int_0^t\|\nabla\mathbf{u}\|^2 \le \frac{1}{2}\|\mathbf{u}_0\|_{L^2}^2$），但正则解 $\mathbf{v}$ 可以作为合法测试函数代入 $\mathbf{u}$ 的弱形式 `(20.10)`！试展开相对动能 $\frac{1}{2}\|\mathbf{u}(t) - \mathbf{v}(t)\|_{L^2}^2 = \frac{1}{2}\|\mathbf{u}(t)\|_{L^2}^2 + \frac{1}{2}\|\mathbf{v}(t)\|_{L^2}^2 - (\mathbf{u}(t), \mathbf{v}(t))_{L^2}$，严格推导**相对能量不等式（Relative Energy Inequality）**：
   $$\frac{1}{2}\|\mathbf{w}(t)\|_{L^2}^2 + \nu\int_0^t \|\nabla\mathbf{w}(s)\|_{L^2}^2\,ds \le -\int_0^t b\big(\mathbf{w}(s), \mathbf{v}(s), \mathbf{w}(s)\big)\,ds, \qquad \mathbf{w} := \mathbf{u} - \mathbf{v}.$$
2. 利用 Hölder、三维 Gagliardo–Nirenberg 插值与 Young 不等式控制右端，证明在 $[0,T]$ 上恒有 $\mathbf{u} \equiv \mathbf{v}$！说明定理 20.6 的凸积分弱解在哪个环节突破了这道防线。

> **【思路提示】** (1) $\mathbf{v} \in L^2_t H^1_x \cap L^p_t L^q_x$ 使得 $(\mathbf{u}\cdot\nabla)\mathbf{v} \in L^1_t L^2_x$（或 $L^2_t H^{-1}_x$），通过时间磨光将 $\mathbf{v}$ 代入 $\mathbf{u}$ 的弱形式、将 $\mathbf{u}$ 代入 $\mathbf{v}$ 的强形式相加，得 $(\mathbf{u}(t),\mathbf{v}(t)) - \|\mathbf{u}_0\|_{L^2}^2 + 2\nu\int_0^t(\nabla\mathbf{u},\nabla\mathbf{v}) = -\int_0^t [b(\mathbf{u},\mathbf{u},\mathbf{v}) + b(\mathbf{v},\mathbf{v},\mathbf{u})]$。用反对称性 $b(\mathbf{u},\mathbf{u},\mathbf{v}) = -b(\mathbf{u},\mathbf{v},\mathbf{u})$，核验代数恒等式 $b(\mathbf{u},\mathbf{v},\mathbf{u}) - b(\mathbf{v},\mathbf{v},\mathbf{u}) = b(\mathbf{w},\mathbf{v},\mathbf{u}) = b(\mathbf{w},\mathbf{v},\mathbf{w}) + b(\mathbf{w},\mathbf{v},\mathbf{v}) = b(\mathbf{w},\mathbf{v},\mathbf{w})$！再与 $\mathbf{u}$ 的能量不等式及 $\mathbf{v}$ 的精确能量等式线性组合，便在不违法自乘 $\mathbf{u}$ 的前提下导出相对能量不等式！(2) 由 $|b(\mathbf{w},\mathbf{v},\mathbf{w})| = |b(\mathbf{w},\mathbf{w},\mathbf{v})| \le \|\mathbf{w}\|_{L^{\frac{2q}{q-2}}}\|\nabla\mathbf{w}\|_{L^2}\|\mathbf{v}\|_{L^q} \le C\|\mathbf{w}\|_{L^2}^{1-3/q}\|\nabla\mathbf{w}\|_{L^2}^{1+3/q}\|\mathbf{v}\|_{L^q} \le \frac{\nu}{2}\|\nabla\mathbf{w}\|_{L^2}^2 + C_\nu\|\mathbf{v}\|_{L^q}^p \|\mathbf{w}\|_{L^2}^2$，积分型 Grönwall 引理立证 $\mathbf{w} \equiv \mathbf{0}$。定理 20.6 构造的弱解同时违反了“满足强能量不等式”与“梯度属于 $L^2_{t,x}$”两条前提（取 $\mathbf{v}\equiv\mathbf{0}$ 时能量凭空大于初值！），故成功绕过了弱-强唯一性锁链。

---

### 三、数值算法思想与计算探索

**习题 20.6（同位网格棋盘格幽灵压力模态 vs MAC 交错网格保结构伴随性证明）**
在二维双周期正方形区域 $[0, L)^2$ 的均匀 $N \times N$ 网格（$N$ 为偶数，步长 $h = L/N$）上比较两种空间离散格式：
1. **同位网格病态核空间**：若速度与压力均存储在整数节点 $(i,j)$ 上，采用二阶中心差分算子 $\mathbf{G}_c p_{i,j} = \left(\frac{p_{i+1,j}-p_{i-1,j}}{2h},\, \frac{p_{i,j+1}-p_{i,j-1}}{2h}\right)^\top$ 与 $D_c\mathbf{u}_{i,j} = \frac{u_{i+1,j}-u_{i-1,j}}{2h} + \frac{v_{i,j+1}-v_{i,j-1}}{2h}$。证明离散梯度算子 $\ker(\mathbf{G}_c)$ 的维数高达 **$4$ 维**（显式写出除常数外的三个棋盘格寄生基模态），且复合压力泊松算子 $L_c := D_c \mathbf{G}_c$ 退化为跨两格宽模板，将网格撕裂为四个互不通信的独立子格网！
2. **MAC 交错网格精确保结构**：在 Harlow–Welch 交错网格上，$p_{i,j}$ 位于单元中心，$u_{i+1/2,j}$ 与 $v_{i,j+1/2}$ 位于边中心，定义 $(G_x p)_{i+1/2,j} = \frac{p_{i+1,j}-p_{i,j}}{h},\ (G_y p)_{i,j+1/2} = \frac{p_{i,j+1}-p_{i,j}}{h}$ 及 $(D_{\mathrm{MAC}}\mathbf{u})_{i,j} = \frac{u_{i+1/2,j}-u_{i-1/2,j}}{h} + \frac{v_{i,j+1/2}-v_{i,j-1/2}}{h}$。严格证明离散分部积分伴随性 $\langle \mathbf{G}_{\mathrm{MAC}} p, \mathbf{u}\rangle_{\mathrm{face}} = -\langle p, D_{\mathrm{MAC}}\mathbf{u}\rangle_{\mathrm{cell}}$，验证 $\ker(\mathbf{G}_{\mathrm{MAC}}) = \operatorname{span}\{\mathbf{1}\}$ 仅为一维常数空间，并设计一种在 $D_{\mathrm{MAC}}\mathbf{u} = 0$ 前提下严格满足离散动能正交性 $\langle \mathcal{N}_{\mathrm{MAC}}(\mathbf{u},\mathbf{u}), \mathbf{u}\rangle_{\mathrm{face}} \equiv 0$ 的二阶斜对称对流离散格式！

> **【思路提示】** (1) 令 $p_{i+1,j} = p_{i-1,j}$ 且 $p_{i,j+1} = p_{i,j-1}$，因 $N$ 为偶数，奇偶指标完全独立，四个线性无关零基恰为 $1,\ (-1)^i,\ (-1)^j,\ (-1)^{i+j}$。(2) 交错网格通过移位求和指标平移 $(i+1 \to i)$ 直接证出精确负转置关系，故 $L_{\mathrm{MAC}} = D_{\mathrm{MAC}}\mathbf{G}_{\mathrm{MAC}} = -\mathbf{G}_{\mathrm{MAC}}^\top \mathbf{G}_{\mathrm{MAC}}$ 为标准紧凑五点拉普拉斯算子！对于保动能对流项，模仿连续恒等式 $(\mathbf{u}\cdot\nabla)\mathbf{v} = \frac{1}{2}(\mathbf{u}\cdot\nabla)\mathbf{v} + \frac{1}{2}\nabla\cdot(\mathbf{u}\otimes\mathbf{v})$（斜对称形式 Skew-Symmetric Form），在交错网格边中心采用相邻法向面通量算术平均插值乘中心速度平均，展开内积时交叉乘积逐对正负抵消，仅余离散散度乘速度平方项，因 $D_{\mathrm{MAC}}\mathbf{u} = 0$ 精确归零！

**习题 20.7（二维湍流 Kraichnan 双级串数值实验与跨尺度非线性通量谱 $\Pi(k)$ 诊断）**
基于 §20.5.3 给出的二维傅里叶伪谱核心代码框架，设计一套验证二维湍流双向瀑布的计算实验方案：
1. 在 $512 \times 512$ 网格（去混淆有效截止波数 $k_{\mathrm{cut}} = 170$）上，若在中等窄带波数环 $k_f \in [28, 32]$ 内持续注入恒定功率各向同性随机强迫 $\hat{f}_\omega(\xi, t)$，为了同时清晰观测到 $k < k_f$ 的逆向能量级串（$k^{-5/3}$）而不让能量在盒尺寸 $k=1$ 处无限堆积成单一霸主偶极涡（玻色凝聚），以及在 $k > k_f$ 尽可能拓宽正向拟涡能级串（$k^{-3}$）惯性区，物理学家通常将常规耗散 $-\nu\Delta\omega$ 改造为**红外大尺度线性 Ekman 摩擦 + 紫外高阶超粘性（Hyperviscosity）**：$-\alpha \omega - \nu_p (-\Delta)^p \omega$（如 $p = 4$ 或 $8$）。试在傅里叶空间写出这两项的频谱乘子形式，解释为何 $p=8$ 超粘性能在不污染 $k \ll k_{\mathrm{cut}}$ 惯性区的前提下吸干紫外截断端拟涡能。
2. 推导如何在伪谱代码中逐时刻精确计算**跨波数球壳非线性动能通量 $\Pi_E(K)$** 与**跨波数球壳非线性拟涡能通量 $\Pi_Z(K)$**，预言在稳态受迫双级串下 $\Pi_E(K)$ 与 $\Pi_Z(K)$ 在 $K < k_f$ 与 $K > k_f$ 两个区间各自的正负符号特征！

> **【思路提示】** (1) 傅里叶乘子变为 $-\big(\alpha + \nu_p |\xi|^{2p}\big)\hat{\omega}(\xi)$：常数阻尼 $-\alpha$ 主要在能量集中的低波数 $k \sim 1\text{–}3$ 吸走逆向传来的宏观能量（模拟大气底层地表摩擦），而 $|\xi|^{16}$（$p=8$）在 $k < 120$ 时近乎为零，一旦靠近 $k \approx 150\text{–}170$ 则陡峭抬升如悬崖，极大延长无粘惯性窗口。(2) 定义低通投影算子 $P_{\le K}\mathbf{u} := \mathcal{F}^{-1}(\mathbf{1}_{|\xi|\le K}\hat{\mathbf{u}})$，对无粘欧拉方程乘 $P_{\le K}\mathbf{u}$ 积分，流出球 $|\xi| \le K$ 进入高频 $|\xi| > K$ 的净能量通量为 $\Pi_E(K) = -\frac{1}{(2\pi)^2}\sum_{|\xi|\le K} \operatorname{Re}\!\left\{\overline{\hat{\psi}(\xi)}\,\widehat{(\mathbf{u}\cdot\nabla\omega)}(\xi)\right\}$（利用 $-\int \psi\,\partial_t\Delta\psi = \frac{1}{2}\frac{d}{dt}\int |\nabla\psi|^2$！），同理拟涡能通量为 $\Pi_Z(K) = \frac{1}{(2\pi)^2}\sum_{|\xi|\le K} \operatorname{Re}\!\left\{\overline{\hat{\omega}(\xi)}\,\widehat{(\mathbf{u}\cdot\nabla\omega)}(\xi)\right\}$。在稳态二维双级串中：在 $1 \ll K < k_f$ 区间，$\Pi_E(K) \approx -\varepsilon < 0$ **恒为负平台**（实锤能量向低波数逆向倒流！）且 $\Pi_Z(K) \approx 0$；而在 $k_f < K \ll k_{\mathrm{cut}}$ 区间，$\Pi_E(K) \approx 0$ 而 $\Pi_Z(K) \approx +\eta_Z > 0$ **恒为正平台**（实锤拟涡能向高波数正向奔涌！）。
