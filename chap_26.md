# 第 26 章：微局部分析与波前集几何——连接波动光学与经典力学的相空间桥梁

> **本章导读**：在物理学与偏微分方程长达两百余年的演化史中，始终横亘着一道看似难以逾越的逻辑裂谷。一方面，在第 3 章 §3.1–§3.3（费马原理、程函方程与经典 Hamilton 正则流）中，我们将光波与声波抽象为余切相空间 $T^*M$ 上的有限维哈密顿粒子轨道——光线沿着最短光程弯曲，并在汇聚处织出绚丽的焦散线（Caustics）；但这套“几何光学”传统上依赖人为引入的高频渐近参数 $\hbar \to 0$（WKB 近似 $u_\hbar \sim a(x)e^{iS(x)/\hbar}$），一旦抵达焦散包络面，振幅便发散失效。另一方面，在第 7 章 §7.2–§7.4（波动方程 Kirchhoff 公式与洛伦兹光锥因果性）中，真实的线性波动方程 $\Box_c u = (\partial_t^2 - c(x)^2\Delta)u = 0$ 根本不含任何小参数 $\hbar$，它在广义函数空间 $\mathcal{D}'$ 中全局演化，即便初值充满折角、阶跃或脉冲奇点，也从未发生所谓的“焦散无穷大灾难”。
>
> **既然真实的波动方程里根本没有小参数 $\hbar$，为什么一道粗糙声波脉冲或电磁波前在非均匀介质中传播时，它的不连续毛刺依然分毫不差地沿着经典牛顿/哈密顿力学的光线轨迹奔跑？**
>
> 20 世纪 60 年代末至 70 年代初，菲尔兹奖得主 Lars Hörmander（在佐藤干夫超函数理论、Calderón–Zygmund 奇异积分、Kohn–Nirenberg 拟微分算子以及 Maslov、Egorov 半经典几何的基础上）创立了现代偏微分方程的巅峰引擎之一——**微局部分析（Microlocal Analysis）**。它的核心哲学极具几何穿透力：**奇点不仅拥有物理空间中的“位置” $x$，还天然携带着余切空间中的“高频振荡方向” $\xi$**。当我们把视角从底流形 $\Omega$ 升维至去零截面余切丛 $T^*\Omega \setminus 0$，给每一个奇点装上方向罗盘——**波前集（Wavefront Set, $\operatorname{WF}(u)$）**——非交换的偏微分算子求逆在非特征方向上瞬间退化为初等的相空间代数除法，而双曲波动算子的奇点则在余切丛上严格沿着主象征生成的**双特征哈密顿流（Bicharacteristic Flow）**永恒滑行。波动光学与经典力学，终于在严格的广义函数层面上实现了无缝焊接。

---

## 26.1 给奇点装上方向罗盘：从奇异支集 $\operatorname{sing\ supp}(u)$ 到波前集 $\operatorname{WF}(u)$

### 26.1.1 物理现场与几何发问：为什么断层扫描仪会“看不见”近在咫尺的肿瘤边缘？

让我们走进医院放射科的 X 射线计算机断层扫描（CT）机房，观察一个曾困扰早期医学成像工程师的诡异现象。设人体某横截面 $\Omega \subset \mathbb{R}^2$ 内有一处密度均匀的病变组织 $D \Subset \Omega$，其吸收系数近似为特征函数 $u(x) = \mathbf{1}_D(x)$——在组织内部恒为 $1$，外部恒为 $0$，跨越光滑边界曲线 $\Sigma = \partial D$ 时发生一阶阶跃跳变。在有限角度 CT 扫描（Limited-Angle Tomography，例如乳腺断层摄影或工业大构件受限探伤）中，X 射线源与探测器只能在某个受限角度扇区 $\Theta_{\mathrm{scan}} \subset S^1$ 内旋转拍摄。当计算机对采集到的投影数据执行反演重建时，屏幕上浮现出令人震惊的画面：**病变边界 $\Sigma$ 上那些与某束扫描 X 射线相切的弧段被重建得刀刻般清晰，而那些没有任何扫描射线与之相切的边界弧段，竟然在重建图像中像融化在背景里一样彻底“隐形”了！**

同样是幅度完全相等的 $0 \to 1$ 阶跃间断，为什么有的边缘清晰可见，有的边缘却凭空消失？传统的空间局部正则性语言对此完全失语——因为无论在可见弧段还是隐形弧段上，函数 $u = \mathbf{1}_D$ 都是不连续的，它们的空间奇异程度没有任何区别。

为了看清传统空间分析的盲区，我们在二维平面 $\mathbb{R}^2$ 上并排摆放两个最基础的奇异分布原型，比较它们在原点 $(0,0)$ 处的微观纹理：

1. **半平面直边断崖（阶跃边缘）**：
   $$u_{\mathrm{edge}}(x_1, x_2) = \mathbf{1}_{\{x_2 > 0\}} = \begin{cases} 1, & x_2 > 0, \\ 0, & x_2 \le 0. \end{cases}$$
   显然，$u_{\mathrm{edge}}$ 在整条水平轴 $\{x_2 = 0\}$ 上都不连续，原点 $(0,0)$ 是它的奇点。但请仔细观察它的方向各向异性：如果你沿着水平切向 $x_1$ 平移或求任意高阶偏导数 $\partial_{x_1}^k u_{\mathrm{edge}}$，它光滑得如同镜面（导数恒为零！）；**唯独当你沿着垂直于断崖的法线方向 $x_2$ 跨越边界时**，场值才发生剧烈的阶跃跳变。用波动语言说，这座断崖在原点处只由沿垂直方向 $\xi = (0, \xi_2)\ (\xi_2 \neq 0)$ 振荡的无穷高频平面波叠加而成。
2. **原点理想点脉冲（Dirac 点源）**：
   $$u_{\mathrm{pt}}(x_1, x_2) = \delta_0(x_1, x_2).$$
   它在离开原点的任何地方都恒等于零，唯独在原点 $(0,0)$ 处集中了单位冲量。根据第 10 章 §10.3（傅里叶对偶字典），$\widehat{\delta_0}(\xi) \equiv 1$——它的高频能量在频率平面上均匀铺满，**在原点处同时朝着全部 $360^\circ$ 的余切方向 $\xi \in \mathbb{R}^2 \setminus \{0\}$ 剧烈发散**！
3. **正交十字断崖叠加**：若再考虑 $u_{\mathrm{cross}}(x_1, x_2) = \mathbf{1}_{\{x_1 > 0\}} + \mathbf{1}_{\{x_2 > 0\}}$，它在原点处同样奇异，但其高频振荡只集中在水平轴 $\{(\xi_1, 0)\}$ 与垂直轴 $\{(0, \xi_2)\}$ 这四个正交半射线方向上，而在对角线 $45^\circ$ 频率方向上完全平滑。

在经典分布理论中，刻画奇点位置的工具是**奇异支集（Singular Support）**：对于 $u \in \mathcal{D}'(\Omega)$，$\operatorname{sing\ supp}(u)$ 定义为使 $u$ 在其上不等于 $C^\infty$ 光滑函数的最小闭子集（即最大光滑开集之补集）。然而，在原点 $(0,0)$ 附近，$\operatorname{sing\ supp}(u_{\mathrm{edge}}) = \{x_2 = 0\}$，$\operatorname{sing\ supp}(\delta_0) = \{(0,0)\}$——如果我们只盯着原点 $(0,0)$，奇异支集只给出了一个粗糙的布尔判断：“$(0,0)$ 处不光滑”。它把所有方向的频率信息粗暴地投影压扁到了物理底空间 $\Omega$ 上，彻底弄丢了**“奇点究竟朝哪个方向跳变”**这一决定波传播与层析成像生死的关键几何维度！

> **【几何透视：把奇点从底流形拉升到余切丛】**
> 正如第 3 章 §3.2（接触结构与 Legendre 子流形）用“位置 $x$ + 切平面余法向斜率 $p$”解开了波前包络折叠之谜，微局部分析的第一性原理，就是把奇点定位器从 $n$ 维物理空间 $\Omega$ 提升到 $2n$ 维**去零截面余切丛（Punctured Cotangent Bundle）**
> $$T^*\Omega \setminus 0 := \left\{ (x, \xi) \in \Omega \times \mathbb{R}^n : \xi \neq 0 \right\}.$$
> 这里余切向量 $\xi$ 代表无穷高频平面波 $e^{i x\cdot\xi}$ 的**波法向（频率余向量）**。由于光滑性只取决于频率趋向无穷大时的渐近行为（与正标度放缩 $|\xi| \mapsto \lambda|\xi|,\ \lambda > 0$ 无关），真正承载几何信息的是由无穷远射线构成的 $(2n-1)$ 维**余切球丛（Cosphere Bundle）** $S^*\Omega := (T^*\Omega \setminus 0)/\mathbb{R}_+$。

![图 26.1：空间奇异支集升维至余切丛波前集的几何对比](./img/fig_26_1.png)

*图 26.1：从空间奇异支集 $\operatorname{sing\ supp}(u)$ 到余切丛波前集 $\operatorname{WF}(u)$ 的升维几何对比。(a) 半平面阶跃断崖沿水平切向完全平滑，高频奇异性仅锁定在垂直边界的余法线方向 $(0, \pm\xi_2)$；(b) 原点 Dirac 脉冲 $\delta_0$ 在所有 $360^\circ$ 频率方向同时发散，撑满整条余切纤维 $T^*_0\mathbb{R}^2 \setminus 0$；(c) 光滑闭合界面跳变的波前集精确构成其去零截面余法丛 $N^*(\partial D)\setminus 0$，自然底投影 $\pi(\operatorname{WF}(u)) = \operatorname{sing\ supp}(u)$ 还原出物理奇点位置。*

---

### 26.1.2 建模与几何解构：空间窗截断与频率圆锥扇区的双联显微镜

如何在严格的广义函数框架下同时锁定“位置 $x_0$”与“频率方向 $\xi_0$”？海森堡测不准原理（第 10 章 §10.3）警告我们：任何函数都不可能同时紧支于单个空间点和单个频率点。但微局部分析并不需要锁定单个频率点——**光滑性由无穷高频渐近尾迹决定，因此我们只需要锁定空间点 $x_0$ 的无穷小邻域，以及频率空间中围绕射线 $\mathbb{R}_+\xi_0$ 的无限延伸开圆锥扇区！**

让我们回顾第 10 章 §10.3 的**傅里叶光滑度—高频衰减对偶原理**。按照本书全局唯一傅里叶变换约定
$$\hat{v}(\xi) = \mathcal{F}v(\xi) = \int_{\mathbb{R}^n} e^{-i x\cdot\xi} v(x)\,dx, \qquad v(x) = \frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} e^{i x\cdot\xi}\hat{v}(\xi)\,d\xi,$$
并引入微局部分析标准的**日本括号（Japanese Bracket）**记号
$$\langle \xi \rangle := (1 + |\xi|^2)^{1/2},$$
紧支分布 $v \in \mathcal{E}'(\mathbb{R}^n)$（其傅里叶变换 $\hat{v}(\xi) = \langle v_x, e^{-i x\cdot\xi}\rangle$ 由 Paley–Wiener 定理自动是光滑整函数）属于 $C_c^\infty(\mathbb{R}^n)$ 的充分必要条件，是 $\hat{v}(\xi)$ 在全空间 $\mathbb{R}^n$ 上具有**超多项式速降性（Rapid Decay）**：
$$v \in C_c^\infty(\mathbb{R}^n) \iff \forall N \in \mathbb{N}_0,\ \exists C_N > 0,\ \text{使得}\ |\hat{v}(\xi)| \le C_N \langle \xi \rangle^{-N} \quad (\forall \xi \in \mathbb{R}^n). \tag{26.1}$$

据此，空间局部光滑性 $x_0 \notin \operatorname{sing\ supp}(u)$ 等价于：存在一顶在 $x_0$ 处非零的紧支光滑窗函数 $\varphi \in C_c^\infty(\Omega)$（$\varphi(x_0) \neq 0$），使得局部化截断场 $\varphi u \in C_c^\infty(\Omega)$，即 $\widehat{\varphi u}(\xi)$ 在**所有**无穷远频率方向上都满足 (26.1) 的超多项式速降。

现在，只需把“在所有频率方向上速降”精细拆解为“在某个开圆锥方向扇区内速降”，波前集的定义便水到渠成！称子集 $\Gamma \subset \mathbb{R}^n \setminus \{0\}$ 为一个**锥集（Conic Set）**，若对任意 $\xi \in \Gamma$ 及任意正标度 $\lambda > 0$，皆有 $\lambda\xi \in \Gamma$。

**定义 26.1（微局部光滑性、波前集 $\operatorname{WF}(u)$ 与 Sobolev 波前集 $\operatorname{WF}^s(u)$）**
设 $\Omega \subset \mathbb{R}^n$ 为开集，$u \in \mathcal{D}'(\Omega)$，给定相空间余切点 $(x_0, \xi_0) \in T^*\Omega \setminus 0$。
1. **微局部 $C^\infty$ 光滑**：称 $u$ 在 $(x_0, \xi_0)$ 处是**微局部光滑的**，若存在紧支光滑截断函数 $\varphi \in C_c^\infty(\Omega)$ 满足 $\varphi(x_0) \neq 0$，以及包含 $\xi_0$ 的开锥邻域 $\Gamma \subset \mathbb{R}^n \setminus \{0\}$，使得对任意整数 $N \in \mathbb{N}_0$，存在常数 $C_N > 0$ 满足：
   $$\sup_{\xi \in \Gamma} \langle \xi \rangle^N \left| \widehat{\varphi u}(\xi) \right| \le C_N < \infty. \tag{26.2}$$
2. **波前集（Wavefront Set）**：$u$ 在 $T^*\Omega \setminus 0$ 中全体**不**微局部光滑的点所构成的集合，称为分布 $u$ 的**波前集**，记作 $\operatorname{WF}(u) \subset T^*\Omega \setminus 0$。
3. **Sobolev 阶波前集 $\operatorname{WF}^s(u)$**：对任意实数阶 $s \in \mathbb{R}$，称 $u$ 在 $(x_0, \xi_0)$ 处**微局部属于 $H^s$**（记作 $(x_0, \xi_0) \notin \operatorname{WF}^s(u)$），若存在 $\varphi \in C_c^\infty(\Omega)$（$\varphi(x_0) \neq 0$）与 $\xi_0$ 的开锥邻域 $\Gamma$，使得局部扇区加权能量有限：
   $$\int_{\Gamma} \langle \xi \rangle^{2s} \left| \widehat{\varphi u}(\xi) \right|^2\,d\xi < \infty. \tag{26.3}$$

> **【物理洞察：Gabor / 光学光圈-棱镜双级探测器】**
> 定义 26.1 绝非抽象的纯分析游戏，它精确对应一台两级光学测量仪器：第一级乘窗函数 $\varphi(x)$ 相当于在物理空间 $x_0$ 处放置一枚微小平滑光圈（针孔光阑），屏蔽远处无关奇点的干扰；第二级在圆锥扇区 $\Gamma$ 内检测 $|\widehat{\varphi u}(\xi)|$ 相当于在光阑后方架设一面衍射棱镜或透镜，只接收沿角度扇区 $\Gamma / \mathbb{R}_+$ 出射的极短波衍射光。如果该角度扇区内在短波极限 $|\xi| \to \infty$ 下信号迅速归于黑暗（超多项式衰减），则 $(x_0, \xi_0) \notin \operatorname{WF}(u)$；反之，若无论怎样缩小空间光圈，该角度扇区内始终闪烁着按幂律残留的高频亮光，则 $(x_0, \xi_0) \in \operatorname{WF}(u)$！

![图 26.2：微局部光滑探测仪——空间紧支窗函数截断与频率圆锥扇区衰减机制](./img/fig_26_2.png)

*图 26.2：定义 26.1 的“空间光圈 + 频率圆锥棱镜”微局部探测机制。(a) 用在 $x_0$ 处非零的紧支光滑窗函数 $\varphi(x)$ 截取弯曲阶跃前沿 $\Sigma$ 的局部邻域；(b) 局部傅里叶变换对数谱 $\log_{10}|\widehat{\varphi u}(\xi)|$ 在偏离法线的切向开圆锥 $\Gamma_{\mathrm{tan}}$ 内呈超多项式速降（暗区，微局部 $C^\infty$ 光滑），唯独沿着正交于界面的余法向射线 $\pm\boldsymbol{\nu}(x_0)$ 保留 $O(|\xi|^{-1})$ 幂律亮脊（右上插图双对数实测斜率对比），精确锁定波前集方向。*

---

### 26.1.3 核心定理与透明化证明：投影还原、余法丛几何与分布乘法判据

在真正使用波前集之前，我们必须验证一个关乎定义的逻辑生死问题：在定义 26.1 中，如果我们把窗函数 $\varphi$ 缩得更小（换成支集更窄的 $\psi\varphi$），会不会因为空间截断变窄、频率不确定性展宽，反而破坏了原本在圆锥 $\Gamma$ 内的超多项式速降性？下面的引理与命题彻底打消了这一顾虑，并揭示了波前集完美的拓扑与投影结构。

**命题 26.1（截断收缩稳定性与奇异支集投影还原定理）**
设 $u \in \mathcal{D}'(\Omega)$，则其波前集 $\operatorname{WF}(u)$ 满足以下基本几何性质：
1. **闭锥性**：$\operatorname{WF}(u)$ 是 $T^*\Omega \setminus 0$ 中的相对闭集，且在正标度伸缩 $(x, \xi) \mapsto (x, \lambda\xi)\ (\lambda > 0)$ 下严格不变。
2. **窗函数收缩稳定性**：若 $v \in \mathcal{E}'(\mathbb{R}^n)$ 的傅里叶变换 $\hat{v}(\xi)$ 在开锥 $\Gamma$ 内超多项式速降，则对任意光滑函数 $\psi \in C_c^\infty(\mathbb{R}^n)$ 及任意严格内含于 $\Gamma$ 的闭锥 $\Gamma_1$（即 $(\Gamma_1 \cap S^{n-1}) \Subset (\Gamma \cap S^{n-1})$），乘积 $\widehat{\psi v}(\xi)$ 在 $\Gamma_1$ 内依然超多项式速降。
3. **自然投影还原奇异支集**：记余切丛自然底空间投影为 $\pi: T^*\Omega \setminus 0 \to \Omega,\ \pi(x,\xi) = x$，则有精确等式：
   $$\pi\big(\operatorname{WF}(u)\big) = \operatorname{sing\ supp}(u). \tag{26.4}$$

**【证明几何策略】**
性质 (1) 直接源于定义中“非波前点集”由开邻域 $U \times \Gamma$ 拼成（故补集闭）以及锥条件 $\lambda\Gamma = \Gamma$。关键在于性质 (2)：空间乘积 $\psi v$ 在频率空间变成卷积 $(2\pi)^{-n} \hat{\psi} * \hat{v}$。由于 $\psi \in C_c^\infty$，$\hat{\psi}(\eta)$ 本身是全空间超多项式速降的“窄核”；当观测频率 $\xi \in \Gamma_1$ 奔向无穷远时，闭锥 $\Gamma_1$ 与外部坏区域 $\mathbb{R}^n \setminus \Gamma$ 之间的夹角张开了一道与 $|\xi|$ 成正比的线性几何鸿沟 $\operatorname{dist}(\xi, \mathbb{R}^n\setminus\Gamma) \ge \delta |\xi|$！因此，要么积分变量 $\eta$ 落在好锥 $\Gamma$ 内（靠 $\hat{v}(\eta)$ 速降压制），要么转移步长 $|\xi - \eta| \ge \delta|\xi|$ 极大（靠 $\hat{\psi}(\xi-\eta)$ 速降压制）。有了性质 (2)，性质 (3) 只需利用单位球面 $S^{n-1}$ 的**有限覆盖紧性**，把有限个角度扇区对应的空间窗函数求交收缩，瞬间拼出全向速降！

**证明**：
我们先证 (2)。由分布傅里叶卷积公式，$\widehat{\psi v}(\xi) = (2\pi)^{-n}\int_{\mathbb{R}^n} \hat{\psi}(\xi - \eta)\hat{v}(\eta)\,d\eta$。因为 $v \in \mathcal{E}'(\mathbb{R}^n)$ 为有穷阶紧支分布，由 Paley–Wiener–Schwartz 定理，存在固定阶数 $M \ge 0$ 与常数 $C_0 > 0$，使得在全空间上多项式有界：$|\hat{v}(\eta)| \le C_0 \langle \eta \rangle^M\ (\forall \eta \in \mathbb{R}^n)$。
由于闭球面紧集 $\Gamma_1 \cap S^{n-1}$ 严格含于开集 $\Gamma \cap S^{n-1}$，存在正常数 $\delta \in (0, 1/2)$，使得对一切单位向量 $\hat{\xi} \in \Gamma_1 \cap S^{n-1}$ 和 $\hat{\eta} \notin \Gamma$，皆有 $|\hat{\xi} - \hat{\eta}| \ge 2\delta$。按正齐次标度放大即知：只要 $\xi \in \Gamma_1$ 且 $|\xi - \eta| < \delta |\xi|$，就必然有 $\eta \in \Gamma$ 且 $\frac{1}{2}|\xi| \le |\eta| \le \frac{3}{2}|\xi|$！
现对任意给定的整数 $N \in \mathbb{N}_0$ 及 $\xi \in \Gamma_1\ (|\xi| \ge 1)$，将积分拆分为“近邻好锥区” $I_1 := \{|\xi - \eta| < \delta|\xi|\}$ 与“大跳步区” $I_2 := \{|\xi - \eta| \ge \delta|\xi|\}$：
- 在 $I_1$ 上，$\eta \in \Gamma$ 且 $\langle \eta \rangle \asymp \langle \xi \rangle$，利用 $\hat{v}$ 在 $\Gamma$ 内的 $N$ 阶速降性及 $\hat{\psi} \in \mathcal{S}(\mathbb{R}^n)$ 的可积性：
  $$\int_{I_1} |\hat{\psi}(\xi - \eta)|\,|\hat{v}(\eta)|\,d\eta \lesssim_N \langle \xi \rangle^{-N} \int_{\mathbb{R}^n} |\hat{\psi}(\zeta)|\,d\zeta \lesssim_N \langle \xi \rangle^{-N}.$$
- 在 $I_2$ 上，步长 $|\xi - \eta| \ge \delta|\xi|$，且三角不等式给出 $\langle \eta \rangle \le \langle \xi \rangle + |\xi - \eta| \le (1 + \delta^{-1})|\xi - \eta| \lesssim_\delta \langle \xi - \eta \rangle$。利用 $\hat{\psi} \in \mathcal{S}(\mathbb{R}^n)$ 的 $(N + M + n + 1)$ 阶速降性抵消 $\hat{v}$ 的 $M$ 阶增长：
  $$\int_{I_2} |\hat{\psi}(\xi - \eta)|\,|\hat{v}(\eta)|\,d\eta \lesssim_{N,\delta} \int_{|\zeta| \ge \delta|\xi|} \langle \zeta \rangle^{-(N + M + n + 1)} \langle \zeta \rangle^M\,d\zeta \lesssim_{N,\delta} \langle \xi \rangle^{-N} \int_{\mathbb{R}^n} \langle \zeta \rangle^{-(n+1)}\,d\zeta \lesssim_{N,\delta} \langle \xi \rangle^{-N}.$$
两项相加即证 $\widehat{\psi v}$ 在 $\Gamma_1$ 内超多项式速降。

再证 (3)。一方面，若 $x_0 \notin \operatorname{sing\ supp}(u)$，取紧邻域光滑截断 $\varphi \in C_c^\infty(\Omega\setminus\operatorname{sing\ supp}(u))$ 使 $\varphi(x_0)=1$，则 $\varphi u \in C_c^\infty(\Omega)$，$\widehat{\varphi u}$ 在全空间 $\mathbb{R}^n\setminus\{0\}$ 速降，故对一切 $\xi_0 \neq 0$ 皆有 $(x_0, \xi_0) \notin \operatorname{WF}(u)$，即 $x_0 \notin \pi(\operatorname{WF}(u))$。这证明 $\pi(\operatorname{WF}(u)) \subset \operatorname{sing\ supp}(u)$。
反之，设 $x_0 \notin \pi(\operatorname{WF}(u))$。这意味着对单位球面 $S^{n-1}$ 上的**每一个方向** $\omega \in S^{n-1}$，都有 $(x_0, \omega) \notin \operatorname{WF}(u)$，从而存在窗函数 $\varphi_\omega \in C_c^\infty(\Omega)$（$\varphi_\omega(x_0) \neq 0$）与开锥 $\Gamma_\omega \ni \omega$ 使 $\widehat{\varphi_\omega u}$ 在 $\Gamma_\omega$ 内速降。对每个 $\omega$ 取稍小的内含开锥 $\Gamma'_\omega \Subset \Gamma_\omega$（仍含 $\omega$）；由紧球面 $S^{n-1}$ 的 Heine–Borel 有限覆盖定理，存在有限个方向 $\omega_1, \dots, \omega_K$ 使得 $\bigcup_{j=1}^K \Gamma'_{\omega_j} = \mathbb{R}^n \setminus \{0\}$。因为 $\bigcap_{j=1}^K \{\varphi_{\omega_j} \neq 0\}$ 是 $x_0$ 的开邻域，我们可取一个公共光滑小窗 $\chi \in C_c^\infty\big(\bigcap_{j=1}^K \{\varphi_{\omega_j} \neq 0\}\big)$ 满足 $\chi(x_0) = 1$。对每个 $j \in \{1,\dots,K\}$，将 $\chi u$ 改写为
$$\chi u = \left(\frac{\chi}{\varphi_{\omega_j}}\right) (\varphi_{\omega_j} u), \qquad \psi_j := \frac{\chi}{\varphi_{\omega_j}} \in C_c^\infty(\Omega).$$
直接应用性质 (2) 于 $v = \varphi_{\omega_j} u$ 与 $\psi = \psi_j$，立知 $\widehat{\chi u}$ 在每个闭锥 $\overline{\Gamma'_{\omega_j}}$ 内均超多项式速降！有限个扇区拼满整个 $\mathbb{R}^n \setminus \{0\}$，故 $\widehat{\chi u}(\xi) = O(\langle\xi\rangle^{-\infty})$ 在全空间成立。由傅里叶光滑对偶律 (26.1)，$\chi u \in C_c^\infty(\Omega)$。由于在 $x_0$ 附近 $\chi \equiv 1$，故 $u$ 在 $x_0$ 的某邻域内光滑，即 $x_0 \notin \operatorname{sing\ supp}(u)$！证毕。$\blacksquare$

现在，让我们亲手算出开篇三个物理原型的精确波前集，并将其推广为光滑子流形上的普适几何定理：

- **原型一（点源 $\delta_{x_0}$）**：对任意 $\varphi \in C_c^\infty(\Omega)$ 满足 $\varphi(x_0) \neq 0$，有 $\varphi \delta_{x_0} = \varphi(x_0)\delta_{x_0}$，从而 $\widehat{\varphi \delta_{x_0}}(\xi) = \varphi(x_0) e^{-i x_0\cdot\xi}$。其模长 $|\widehat{\varphi \delta_{x_0}}(\xi)| \equiv |\varphi(x_0)| > 0$ 在**任何**非空开锥 $\Gamma$ 内都绝不衰减！因此，点源的波前集撑满了 $x_0$ 上方的整条余切纤维：
  $$\operatorname{WF}(\delta_{x_0}) = \{x_0\} \times (\mathbb{R}^n \setminus \{0\}) = T^*_{x_0}\Omega \setminus 0. \tag{26.5}$$

- **原型二（半空间阶跃断崖 $u = \mathbf{1}_{\{x_n > 0\}}$）**：将坐标拆写为 $(x', x_n) \in \mathbb{R}^{n-1} \times \mathbb{R}$。显然在 $\{x_n \neq 0\}$ 上 $u$ 局部常值光滑，故 $\pi(\operatorname{WF}(u)) \subset \{x_n = 0\}$。在超平面点 $x_0 = (x'_0, 0)$ 处，取乘积型窗函数 $\varphi(x) = \varphi_1(x')\varphi_2(x_n)$（满足 $\varphi_1(x'_0) = 1,\ \varphi_2(0) = 1$）。计算局部化傅里叶变换：
  $$\widehat{\varphi u}(\xi', \xi_n) = \left(\int_{\mathbb{R}^{n-1}} e^{-i x'\cdot\xi'}\varphi_1(x')\,dx'\right) \left(\int_0^{+\infty} e^{-i x_n \xi_n}\varphi_2(x_n)\,dx_n\right) = \widehat{\varphi_1}(\xi') \, I(\xi_n).$$
  对一维半轴积分 $I(\xi_n)$（当 $\xi_n \neq 0$ 时）做一次分部积分，边界项立即跳出：
  $$I(\xi_n) = \left[ \frac{e^{-i x_n\xi_n}}{-i\xi_n}\varphi_2(x_n) \right]_0^{+\infty} + \frac{1}{i\xi_n}\int_0^{+\infty} e^{-i x_n\xi_n}\varphi'_2(x_n)\,dx_n = \frac{\varphi_2(0)}{i\xi_n} + O(|\xi_n|^{-2}).$$
  这一表达式把相空间方向剖析得一清二楚：
  1. 若余切向量 $\xi_0 = (\xi'_0, \xi_{n,0})$ 带有**非零切向分量** $\xi'_0 \neq 0$，我们可取开锥 $\Gamma = \{(\xi',\xi_n) : |\xi_n| < C|\xi'|\}$，在此锥内 $|\xi'| \asymp |\xi|$，由于 $\varphi_1 \in C_c^\infty(\mathbb{R}^{n-1})$，因子 $\widehat{\varphi_1}(\xi') = O(\langle\xi'\rangle^{-\infty}) = O(\langle\xi\rangle^{-\infty})$ 以超多项式速度碾碎一切，而 $|I(\xi_n)| \le \|\varphi_2\|_{L^1}$ 有界，故 $(x_0, \xi_0) \notin \operatorname{WF}(u)$！
  2. 若余切向量纯属**垂直法向** $\xi_0 = (0, \xi_{n,0})\ (\xi_{n,0} \neq 0)$，沿射线 $\xi = (0, \lambda \operatorname{sgn}(\xi_{n,0}))\ (\lambda \to +\infty)$，我们有 $|\widehat{\varphi u}(0, \pm\lambda)| = |\widehat{\varphi_1}(0)| \cdot \frac{|\varphi_2(0)|}{\lambda} + O(\lambda^{-2})$（对一般满足 $\varphi(x'_0,0)\neq 0$ 的窗函数同理，只需令 $\widehat{\varphi_1}(0) = \int \varphi_1 dx' \neq 0$；更严格地，若某点不在 $\operatorname{WF}^1(u)$ 中则 $\varphi u \in H^1$，与阶跃跳变矛盾），它仅按一阶幂律 $\lambda^{-1}$ 缓慢衰减，绝非超多项式速降！因此：
  $$\operatorname{WF}(\mathbf{1}_{\{x_n > 0\}}) = \left\{ (x', 0;\, 0, \xi_n) \in T^*\mathbb{R}^n \setminus 0 : x' \in \mathbb{R}^{n-1},\ \xi_n \neq 0 \right\}. \tag{26.6}$$

如果把平直超平面 $\{x_n = 0\}$ 用微分同胚弯曲成任意光滑嵌入子流形 $\Sigma \subset \Omega$（例如开篇 CT 图像中的肿瘤边界 $\partial D$，或三维空间中的一根细导线、一张曲面波前），会发生什么？答案揭示了波前集为何天然生活在**余切丛 $T^*M$** 而非切丛 $TM$ 上！

**定理 26.1（微分同胚余切拉回不变性与子流形余法丛定理）**
1. **微分同胚几何不变性**：设 $\kappa: \Omega_1 \to \Omega_2$ 为光滑微分同胚，$u \in \mathcal{D}'(\Omega_2)$，记拉回分布为 $\kappa^* u \in \mathcal{D}'(\Omega_1)$（定义为 $\langle \kappa^* u, \varphi\rangle = \langle u, |\det d\kappa^{-1}|\,\varphi\circ\kappa^{-1}\rangle$）。则波前集严格按照**余切丛典范拉回（Cotangent Lift）**变换：
   $$\operatorname{WF}(\kappa^* u) = \kappa^\# \operatorname{WF}(u) := \left\{ \big(x, (d\kappa(x))^\top \eta\big) : \big(\kappa(x), \eta\big) \in \operatorname{WF}(u) \right\}. \tag{26.7}$$
   由此，$\operatorname{WF}(u)$ 在任意光滑流形 $M$ 上是内蕴良定的去零截面余切丛闭锥子集 $\operatorname{WF}(u) \subset T^*M \setminus 0$。
2. **光滑子流形的余法丛刻画**：设 $\Sigma \subset \Omega$ 为余维数 $k\ (1 \le k \le n)$ 的光滑嵌入子流形，记 $\delta_\Sigma \in \mathcal{D}'(\Omega)$ 为集中在 $\Sigma$ 上的光滑非零密度分布（$\langle \delta_\Sigma, \varphi\rangle = \int_\Sigma \varphi\,\rho\,d\sigma_\Sigma,\ \rho > 0$）。则 $\delta_\Sigma$ 的波前集精确等于 $\Sigma$ 的**去零截面余法丛（Conormal Bundle）**：
   $$\operatorname{WF}(\delta_\Sigma) = N^*\Sigma \setminus 0 := \left\{ (x, \xi) \in T^*\Omega \setminus 0 : x \in \Sigma,\ \langle \xi, v \rangle = 0\ \forall v \in T_x\Sigma \right\}. \tag{26.8}$$
   特别地，当 $\Sigma = \partial D$ 为光滑有界区域 $D \Subset \Omega$ 的超曲面边界、外法向为 $\boldsymbol{\nu}(x)$ 时，特征函数 $\mathbf{1}_D$ 的波前集亦精确为超曲面余法线簇：
   $$\operatorname{WF}(\mathbf{1}_D) = N^*(\partial D) \setminus 0 = \left\{ \big(x, \lambda \boldsymbol{\nu}(x)\big) : x \in \partial D,\ \lambda \in \mathbb{R} \setminus \{0\} \right\}. \tag{26.9}$$

**【证明几何策略】**
为什么余切向量按转置雅可比 $(d\kappa(x))^\top \eta$ 变换？想象一列高频平面波 $e^{i y\cdot\eta}$，经坐标映射 $y = \kappa(x)$ 拉回后，相位在 $x_0$ 附近一阶泰勒展开为 $\kappa(x)\cdot\eta \approx \kappa(x_0)\cdot\eta + (d\kappa(x_0)(x - x_0))\cdot\eta = \text{const} + (x - x_0)\cdot\big[(d\kappa(x_0))^\top \eta\big]$！等相波前超平面的切空间被 $d\kappa$ 拉回，而正交于等相面的波法向余切向量必然按对偶转置 $(d\kappa)^\top$ 拉回。严格证明只需对振荡积分 $\widehat{\varphi (\kappa^* u)}(\xi) = \int e^{i[\dots]} \tilde{\varphi}(y) u(y)\,dy$ 应用第 8 章 §8.3 的**非驻相分部积分引理（Non-stationary Phase Lemma）**：只要相位梯度不为零，不断把微分算子搬到振幅上就能榨出任意阶 $|\xi|^{-N}$ 衰减！

**证明**：
我们先证 (1) 的核心机制。设 $y_0 = \kappa(x_0)$，假设 $(y_0, \eta_0) \notin \operatorname{WF}(u)$，我们要证 $(x_0, \xi_0) := (x_0, (d\kappa(x_0))^\top \eta_0) \notin \operatorname{WF}(\kappa^* u)$（反向对 $\kappa^{-1}$ 完全对称）。
由假设，存在 $y_0$ 附近的窗函数 $\psi \in C_c^\infty(\Omega_2)$（在 $y_0$ 某邻域恒为 $1$）及包含 $\eta_0$ 的开锥 $\Gamma_2$，使 $\widehat{\psi u}(\eta)$ 在 $\Gamma_2$ 内超多项式速降。取支集足够小的窗函数 $\varphi \in C_c^\infty(\Omega_1)$（$\varphi(x_0) \neq 0$，且在 $\operatorname{supp}(\varphi)$ 上 $\psi(\kappa(x)) \equiv 1$）。记 $v := \psi u \in \mathcal{E}'(\Omega_2)$，通过变量代换 $y = \kappa(x)$ 与逆傅里叶表示（对磨光序列取极限或在分布配对意义下展开），我们有：
$$\widehat{\varphi(\kappa^* u)}(\xi) = \langle \kappa^* v, \varphi e^{-i(\cdot)\cdot\xi} \rangle = \frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} \hat{v}(\eta) \, J(\xi, \eta)\,d\eta,$$
其中振荡转移核为
$$J(\xi, \eta) := \int_{\Omega_1} e^{i\left(\kappa(x)\cdot\eta - x\cdot\xi\right)} \varphi(x)\,dx.$$
观察相位 $\Psi(x; \xi, \eta) := \kappa(x)\cdot\eta - x\cdot\xi$，其空间梯度恰为 $\nabla_x \Psi(x; \xi, \eta) = (d\kappa(x))^\top \eta - \xi$！
因为 $\Gamma_2$ 是包含 $\eta_0 = (d\kappa(x_0))^{-\top}\xi_0$ 的开锥，由连续性，当我们把 $\operatorname{supp}(\varphi)$ 取得围绕 $x_0$ 足够小，并取包含 $\xi_0$ 的足够窄开锥 $\Gamma_1$ 时，存在正常数 $c_0 > 0$，使得对一切 $x \in \operatorname{supp}(\varphi)$、一切 $\xi \in \Gamma_1$ 以及一切**落在坏扇区** $\eta \notin \Gamma_2$ 的频率，两个方向夹角严格分离，从而梯度模长满足一致下界：
$$\left| \nabla_x \Psi(x; \xi, \eta) \right| = \left| (d\kappa(x))^\top \eta - \xi \right| \ge c_0 \big(|\xi| + |\eta|\big) \qquad (\forall x \in \operatorname{supp}\varphi,\ \xi \in \Gamma_1,\ \eta \notin \Gamma_2).$$
于是对于 $\eta \notin \Gamma_2$，一阶自伴转置微分算子 $L := \frac{-i \nabla_x \Psi \cdot \nabla_x}{|\nabla_x \Psi|^2}$ 满足 $L\left(e^{i\Psi}\right) = e^{i\Psi}$。对积分 $J(\xi,\eta)$ 连续做 $K$ 次分部积分 $J(\xi,\eta) = \int e^{i\Psi} (L^\top)^K \varphi(x)\,dx$，每次均带来 $(|\xi| + |\eta|)^{-1}$ 衰减，故对任意大整数 $K$：
$$|J(\xi, \eta)| \lesssim_K \big(1 + |\xi| + |\eta|\big)^{-K} \qquad (\forall \xi \in \Gamma_1,\ \eta \notin \Gamma_2).$$
而对于 $\eta \in \Gamma_2$，我们再分两小块：若 $|\eta| < \tilde{c}|\xi|$ 或 $|\eta| > \tilde{C}|\xi|$（模长悬殊），同样有 $|\nabla_x \Psi| \gtrsim |\xi| + |\eta|$，分部积分给出超多项式衰减；若 $\tilde{c}|\xi| \le |\eta| \le \tilde{C}|\xi|$ 且 $\eta \in \Gamma_2$，此时直接动用 $|J(\xi,\eta)| \le \|\varphi\|_{L^1}$ 与 $\hat{v}(\eta) = O(\langle\eta\rangle^{-\infty}) = O(\langle\xi\rangle^{-\infty})$！三块积分合并，证得 $\widehat{\varphi(\kappa^* u)}(\xi)$ 在 $\Gamma_1$ 内超多项式速降，即 $(x_0, \xi_0) \notin \operatorname{WF}(\kappa^* u)$，(26.7) 得证。

至于 (2)，在任意点 $p \in \Sigma$ 附近选取隐函数拉直局部微分同胚 $\kappa$，将弯曲子流形 $\Sigma$ 拉直为平坦子空间 $\{y_1 = \cdots = y_k = 0\} \subset \mathbb{R}^n$。在拉直坐标下，$\delta_\Sigma$ 变成光滑切向密度乘以截面 Dirac 积 $\rho(y'') \delta_0(y_1,\dots,y_k)$（其中 $y'=(y_1,\dots,y_k),\ y''=(y_{k+1},\dots,y_n)$），其局部傅里叶变换形如 $\widehat{\varphi_2 \rho}(\eta'') \cdot (\text{非零常数})$，当且仅当切向频率 $\eta'' = 0$ 且法向频率 $\eta' \neq 0$ 时不速降！在平坦坐标下这恰是余法空间 $\{ (0, y''; \eta', 0) : \eta' \neq 0 \}$；再应用 (26.7) 的余切拉回 $\xi = (d\kappa(x))^\top \eta$，切向量 $v \in T_x\Sigma \iff d\kappa(x)v \in \{0\}\times\mathbb{R}^{n-k} \iff \langle (d\kappa(x))^\top\eta, v\rangle = \langle \eta, d\kappa(x)v\rangle = 0$，一字不差地还原出内蕴余法丛 $N^*\Sigma \setminus 0$！而 (26.9) 既可同理拉直边界利用原型二 (26.6) 得到，也可由第 10 章 §10.2 的跨超曲面跳跃公式 $\nabla \mathbf{1}_D = -\boldsymbol{\nu}\,\delta_{\partial D}$ 结合下节微分算子微局部性瞬间推出。证毕。$\blacksquare$

**延伸珍宝：打破 Schwartz 不可能魔咒——Hörmander 分布乘法判据**
在第 10 章 §10.2 中，我们曾遭遇著名的 **Schwartz 不可能定理**：一般广义函数不能相乘（如 $\delta_0(x_1)^2$ 与 $\mathbf{1}_{\{x_1>0\}} \delta_0(x_1)$ 没有内蕴定义）。现在站在波前集的高度，一语即可道破天机！两个局部化分布相乘 $(\varphi u)(\psi v)$ 对应频率空间卷积 $\int \widehat{\varphi u}(\xi - \eta)\widehat{\psi v}(\eta)\,d\eta$。卷积何时会在**低频甚至零频 $\xi = 0$** 处发散失控（从而连广义函数都不是）？唯有当 $\widehat{\varphi u}$ 的某条坏高频射线 $\eta_* = -\eta$ 与 $\widehat{\psi v}$ 的某条坏高频射线 $\eta$ **方向恰好相反（$\eta_* + \eta = 0$）**，发生无穷大高频迎头对撞抵消回有限频率时！反之，Hörmander 证明了著名的**波前集横截相乘定理**：只要 $u, v \in \mathcal{D}'(\Omega)$ 满足**对径不相交条件（Non-antipodal Condition）**
$$(x, \xi) \in \operatorname{WF}(u) \implies (x, -\xi) \notin \operatorname{WF}(v) \qquad (\text{即 } 0 \notin \operatorname{WF}(u) \oplus \operatorname{WF}(v)), \tag{26.10}$$
乘积 $u \cdot v \in \mathcal{D}'(\Omega)$ 就唯一、连续且与磨光核选取无关地良定，并满足波前集包络界：
$$\operatorname{WF}(u v) \subset \operatorname{WF}(u) \cup \operatorname{WF}(v) \cup \big(\operatorname{WF}(u) \oplus \operatorname{WF}(v)\big)!$$
看！对于一维同点平方 $\delta_0(x_1) \cdot \delta_0(x_1)$ 或 $\mathbf{1}_{\{x_1>0\}} \cdot \delta_0(x_1)$，在 $x_1=0$ 处二者同时含有正负射线 $(0, +\xi_1)$ 与 $(0, -\xi_1)$，违背 (26.10) 迎头相撞发散；而对于二维正交交叉的 $\delta_0(x_1) \cdot \delta_0(x_2) = \delta_{(0,0)}(x_1, x_2)$ 或两张横截相交超曲面的跳变乘积 $\mathbf{1}_{\{x_1>0\}} \cdot \mathbf{1}_{\{x_2>0\}}$，它们的余法线一横一竖永不对径，因此乘积天衣无缝！（这一深刻的频率对撞判据，正是本书第 29 章奇异随机偏微分方程 KPZ / $\Phi^4_3$ 场论重整化与 Bony 仿积分解的直接理论源头！）

---

## 26.2 拟微分算子（$\Psi\mathrm{DO}$）与象征演算：把偏微分方程求逆变成相空间除法

### 26.2.1 物理现场与几何发问：变系数非交换困局如何向高频渐近投降？

回顾我们求解常系数线性椭圆方程（如屏蔽静电场 $(-\Delta + 1)u = f$）时那令人陶醉的畅快感：施行傅里叶变换后，二阶微分算子 $-\Delta + 1$ 瞬间变成代数多项式 $|\xi|^2 + 1$，求逆只需做一次小学除法 $\hat{u}(\xi) = \frac{\hat{f}(\xi)}{|\xi|^2 + 1}$，因为 $|\xi|^2 + 1 \ge 1$ 处处非零且以二阶增长压制高频，解比源项整整光滑两阶！

然而，一旦踏入真实物理世界——比如非均质岩石中的稳态渗流 $-\nabla\cdot(A(x)\nabla u) = f$（第 12 章 §12.2），或者跨音速飞机机翼附近的混合型 Euler–Tricomi 方程 $x_2 \partial_{x_1}^2 u + \partial_{x_2}^2 u = f$（第 4 章 §4.3）——傅里叶除法魔术似乎立刻失灵了！原因有二：
1. **空间变系数与微分的非交换性**：乘函数 $a(x)$ 与求导数 $D_{x_j} := \frac{1}{i}\partial_{x_j}$ 不再可交换，$[D_{x_j}, a(x)]u = (D_{x_j} a) u \neq 0$，我们无法把变系数算子同时对角化为纯频率乘子；
2. **混合型或双曲型方程存在零点**：在 Tricomi 方程的超音速区 $x_2 < 0$，主象征 $-x_2\xi_1^2 - \xi_2^2$ 在特征双锥 $\xi_2 = \pm\sqrt{-x_2}\,\xi_1$ 上取值为零，根本不能全局作分母相除！

面对这两座大山，Kohn、Nirenberg（1965）与 Hörmander 洞察到了一个足以改写现代分析版图的秘密：
- 针对第一座山：虽然 $D_{x_j}$ 与 $a(x)$ 不可交换，但请看对易子 $[D_{x_j}, a(x)] = (D_{x_j}a)$——它从原本的一阶微分算子**蜕变成了一个零阶函数乘法算子**！在无穷高频 $|\xi| \to \infty$ 的世界里，$O(|\xi|^1)$ 主项完全统治了 $O(|\xi|^0)$ 的交换误差！如果我们不再把眼光局限在“$\xi$ 的多项式”（那只能表示局部微分算子），而是允许分母出现光滑函数（如 $\frac{1}{a(x)|\xi|^2 + 1}$），把整个“相空间平滑齐次渐近函数族”闭合为一个算子代数，那么偏微分算子的非交换求逆，就能按 $|\xi|^{-1}$ 的阶梯逐项还原为初等的代数除法！
- 针对第二座山：既然波前集 $\operatorname{WF}(u)$ 已经实现了相空间方向局部化，哪怕算子象征在特征锥上为零，**在远离特征锥的每一个非特征开圆锥扇区内，象征依然非零可除**！

这套将变系数微分算子与奇异积分算子熔于一炉的相空间量化机器，便是**拟微分算子（Pseudodifferential Operators, 简记为 $\Psi\mathrm{DO}$）**。

---

### 26.2.2 建模与几何解构：Kohn–Nirenberg 象征阶梯 $S^m$ 与相空间量化

让我们严格按照本书微局部导数记号 $D_{x_j} = \frac{1}{i}\partial_{x_j}$ 与 $D^\alpha = D_{x_1}^{\alpha_1}\cdots D_{x_n}^{\alpha_n} = i^{-|\alpha|}\partial^\alpha$ 重写一般 $m$ 阶光滑变系数线性偏微分算子 $P(x, D) = \sum_{|\alpha| \le m} a_\alpha(x) D^\alpha$。对任意测试函数 $u \in C_c^\infty(\Omega)$，代入傅里叶逆变换公式并在积分号下求导（注意 $D^\alpha(e^{i x\cdot\xi}) = \xi^\alpha e^{i x\cdot\xi}$，没有任何虚数单位残留！），立得：
$$P(x, D)u(x) = \frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} e^{i x\cdot\xi} p(x, \xi)\,\hat{u}(\xi)\,d\xi, \qquad p(x, \xi) := \sum_{|\alpha| \le m} a_\alpha(x)\xi^\alpha. \tag{26.11}$$
例如，正定椭圆拉普拉斯算子 $-\Delta = -\sum_{j=1}^n \partial_{x_j}^2 = \sum_{j=1}^n D_{x_j}^2$ 对应的全象征恰为 $p(x,\xi) = |\xi|^2$。

观察多项式象征 $p(x,\xi) = \sum_{|\alpha|\le m} a_\alpha(x)\xi^\alpha$ 以及它在椭圆时的理想倒数 $\big(|\xi|^2 + 1\big)^{-1}$ 具有什么共同的微分标度特征？对空间变量 $x$ 求任意阶偏导 $\partial_x^\beta$，高频幂次阶数 $m$ 保持不变；**而对频率变量 $\xi$ 每求一次偏导 $\partial_{\xi_j}$，高频增长幂次就精确下降 $1$ 阶**！我们将这一标度律直接公理化为标准象征空间：

**定义 26.2（Kohn–Nirenberg 象征空间 $S^m$、渐近求和与拟微分算子类 $\Psi^m(\Omega)$）**
1. **$m$ 阶象征空间 $S^m(\Omega \times \mathbb{R}^n)$**：设 $m \in \mathbb{R}$。光滑函数 $p \in C^\infty(\Omega \times \mathbb{R}^n)$ 称为**$m$ 阶标准象征（Symbol of Order $m$）**，若对任意紧子集 $K \Subset \Omega$ 及任意多重指标 $\alpha, \beta \in \mathbb{N}_0^n$，存在常数 $C_{K,\alpha,\beta} > 0$，使得：
   $$\left| \partial_\xi^\alpha \partial_x^\beta p(x, \xi) \right| \le C_{K,\alpha,\beta} \langle \xi \rangle^{m - |\alpha|} \qquad (\forall x \in K,\ \forall \xi \in \mathbb{R}^n). \tag{26.12}$$
   记无穷负阶光滑剩余象征类为 $S^{-\infty}(\Omega\times\mathbb{R}^n) := \bigcap_{m\in\mathbb{R}} S^m(\Omega\times\mathbb{R}^n)$。
2. **经典阶梯象征与渐近展开**：若存在象征序列 $p_{m-j} \in S^{m-j}(\Omega\times\mathbb{R}^n)\ (j = 0,1,2,\dots)$，使得对每个整数 $N \ge 1$，截断余项满足 $p - \sum_{j=0}^{N-1} p_{m-j} \in S^{m-N}(\Omega\times\mathbb{R}^n)$，则记作**渐近展开** $p \sim \sum_{j=0}^\infty p_{m-j}$。若进一步每个 $p_{m-j}(x,\xi)$ 在 $|\xi| \ge 1$ 上关于 $\xi$ 是 $(m-j)$ 次正齐次函数（即 $p_{m-j}(x, \lambda\xi) = \lambda^{m-j} p_{m-j}(x,\xi),\ \forall \lambda \ge 1, |\xi|\ge 1$），则称 $p$ 为**经典象征（Classical Symbol）**，其首项 $p_m(x,\xi)$（或等价类 $p \bmod S^{m-1}$）称为**主象征（Principal Symbol）**，记为 $\sigma_m(P) = p_m$。
3. **拟微分算子量化 $\operatorname{Op}(p)$**：给定 $p \in S^m(\Omega\times\mathbb{R}^n)$，由公式 (26.11) 定义的线性算子 $P = p(x, D) = \operatorname{Op}(p) : C_c^\infty(\Omega) \to C^\infty(\Omega)$ 称为 **$m$ 阶拟微分算子**，全体此类算子记作 $\Psi^m(\Omega)$；对应于 $S^{-\infty}$ 的算子类记作 $\Psi^{-\infty}(\Omega)$。

让我们驻足品味几个贯穿全书的重要实例，建立对 $\Psi^m$ 的鲜活手感：
- **Bessel 势算子 $\langle D \rangle^s$（任意实数阶 $s \in \mathbb{R}$）**：取象征 $p(\xi) = \langle\xi\rangle^s = (1 + |\xi|^2)^{s/2} \in S^s(\mathbb{R}^n\times\mathbb{R}^n)$，它是连接所有分数阶 Sobolev 空间 $H^r(\mathbb{R}^n) \xrightarrow{\sim} H^{r-s}(\mathbb{R}^n)$ 的等距同构桥梁！
- **分数阶拉普拉斯与 Riesz 奇异积分**：取零频切除光滑帽 $\chi_0 \in C_c^\infty(B_1)$（在 $B_{1/2}$ 上恒为 $1$），令 $p(\xi) = (1 - \chi_0(\xi))|\xi|^s \in S^s$（除去零频光滑修正外恰为 $(-\Delta)^{s/2}$）；第 13 章 §13.2 的 Calderón–Zygmund Riesz 变换 $R_j = D_{x_j}|D_x|^{-1}$ 在高频处象征为 $0$ 次齐次函数 $\frac{\xi_j}{|\xi|}$，因此 $(1-\chi_0(\xi))\frac{\xi_j}{|\xi|} \in S^0$ 是一员标准的 **$0$ 阶拟微分算子**！
- **无穷磨光算子 $\Psi^{-\infty}(\Omega)$**：若 $r(x,\xi) \in S^{-\infty}$，其 Schwartz 积分核 $K_R(x, y) = \frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} e^{i(x-y)\cdot\xi} r(x,\xi)\,d\xi$ 可在积分号下对 $(x,y)$ 求任意无穷阶偏导而绝对收敛，故 $K_R \in C^\infty(\Omega \times \Omega)$！这意味着任何 $R \in \Psi^{-\infty}(\Omega)$ 会把**再粗糙不过的紧支奇异分布** $u \in \mathcal{E}'(\Omega)$ 瞬间抹平为无穷阶光滑函数 $Ru \in C^\infty(\Omega)$——在研究奇点与波前集时，$\Psi^{-\infty}$ 就是完全透明的“零误差垃圾桶”！
- **Borel 渐近求和引理（Borel Summation Lemma）**：更妙的是，任何无穷形式级数 $\sum_{j=0}^\infty p_{m-j}$（$p_{m-j} \in S^{m-j}$，哪怕级数在逐点意义下发散！）总能通过乘以急速收缩的低频切除窗 $1 - \chi_0(\varepsilon_j \xi)\ (\varepsilon_j \downarrow 0)$ 重求和为一个**真正的光滑象征** $p(x,\xi) = \sum_{j=0}^\infty \big(1 - \chi_0(\varepsilon_j\xi)\big) p_{m-j}(x,\xi) \in S^m(\Omega\times\mathbb{R}^n)$，使得 $p \sim \sum_{j=0}^\infty p_{m-j}$，且这种重求和在模去 $S^{-\infty}$ 意义下唯一！（技术注记：为使算子能自由复合 $P \circ Q$ 而不受无穷远边界泄漏干扰，标准做法是乘以紧邻对角线 $\{x=y\}$ 的光滑核截断，化为模 $\Psi^{-\infty}$ 等价的**适定支集算子 Properly Supported $\Psi\mathrm{DO}$**，它将 $C_c^\infty(\Omega)$ 映入 $C_c^\infty(\Omega)$、将 $\mathcal{D}'(\Omega)$ 映入 $\mathcal{D}'(\Omega)$；下文定理默认算子取适定支集代表元。）

---

### 26.2.3 核心定理与透明化证明：量子—经典对易字典与一行攻破椭圆正则性

现在，让我们揭晓拟微分算子代数的核心演算律——它不仅告诉我们两个非交换算子复合后象征长什么样，更石破天惊地从纯偏微分分析内部生长出了第 3 章经典力学的**辛几何泊松括号（Poisson Bracket）**！

**定理 26.2（$\Psi\mathrm{DO}$ 象征演算基本定理：复合、伴随、泊松括号与微局部性）**
设 $P = \operatorname{Op}(p) \in \Psi^m(\Omega)$ 与 $Q = \operatorname{Op}(q) \in \Psi^{m'}(\Omega)$ 为适定支集拟微分算子，则：
1. **算子复合公式（Kohn–Nirenberg 乘积 $p \# q$）**：复合算子 $P \circ Q \in \Psi^{m+m'}(\Omega)$，其全象征 $(p \# q)(x,\xi)$ 具有精确渐近展开：
   $$(p \# q)(x, \xi) \sim \sum_{\alpha \in \mathbb{N}_0^n} \frac{1}{\alpha!} \big(\partial_\xi^\alpha p\big)(x, \xi)\, \big(D_x^\alpha q\big)(x, \xi) = p(x,\xi)q(x,\xi) + \frac{1}{i}\sum_{j=1}^n \frac{\partial p}{\partial \xi_j}\frac{\partial q}{\partial x_j} + \cdots. \tag{26.13}$$
   特别地，复合算子的主象征就是**交换代数逐点乘积**：$\sigma_{m+m'}(P \circ Q) = p_m q_{m'}$！
2. **形式 $L^2$ 伴随公式**：伴随算子 $P^* \in \Psi^m(\Omega)$（满足 $\langle Pu, v\rangle_{L^2} = \langle u, P^*v\rangle_{L^2},\ \forall u,v \in C_c^\infty(\Omega)$），其全象征渐近展开为：
   $$p^*(x, \xi) \sim \sum_{\alpha \in \mathbb{N}_0^n} \frac{1}{\alpha!} \partial_\xi^\alpha D_x^\alpha \overline{p(x, \xi)} = \overline{p(x,\xi)} + \frac{1}{i}\sum_{j=1}^n \frac{\partial^2 \overline{p}}{\partial \xi_j \partial x_j} + \cdots. \tag{26.14}$$
   特别地，若主象征 $p_m(x,\xi)$ 为**实值函数**，则反自伴部 $P - P^* \in \Psi^{m-1}(\Omega)$ 自动降一阶！
3. **对易子降阶与量子—经典泊松括号公式**：对易子 $[P, Q] := P \circ Q - Q \circ P$ 的首项 $p_m q_{m'} - q_{m'} p_m \equiv 0$ 恒消去，故**自动降低一整阶**：$[P, Q] \in \Psi^{m + m' - 1}(\Omega)$，且其 $(m+m'-1)$ 阶主象征精确等于余切丛辛流形上的**经典泊松括号**乘以 $\frac{1}{i}$：
   $$\sigma_{m+m'-1}\big([P, Q]\big)(x, \xi) = \frac{1}{i}\{ p_m, q_{m'} \}(x, \xi) := \frac{1}{i}\sum_{j=1}^n \left( \frac{\partial p_m}{\partial \xi_j}\frac{\partial q_{m'}}{\partial x_j} - \frac{\partial p_m}{\partial x_j}\frac{\partial q_{m'}}{\partial \xi_j} \right). \tag{26.15}$$
4. **Sobolev 映射有界性与微局部不增奇点性（Pseudolocality & Microlocality）**：对任意 $s \in \mathbb{R}$，$P \in \Psi^m(\Omega)$ 连续地将 $H^s_{\mathrm{comp}}(\Omega)$ 映入 $H^{s-m}_{\mathrm{loc}}(\Omega)$；并且拟微分算子绝不在余切相空间中搬移或凭空制造任何奇点：
   $$\operatorname{WF}(Pu) \subset \operatorname{WF}(u), \qquad \operatorname{WF}^{s-m}(Pu) \subset \operatorname{WF}^s(u) \qquad (\forall u \in \mathcal{D}'(\Omega)). \tag{26.16}$$

**【证明几何策略与量子力学对应直觉】**
在陷入积分号之前，先看一眼公式 (26.13) 和 (26.15) 为何如此天经地义！用复合算子 $P \circ Q$ 去探测一列高频平面波 $e^{i x\cdot\xi}$：第一步 $Q$ 作用其上给出调制平面波 $Q(e^{i(\cdot)\cdot\xi})(x) = e^{i x\cdot\xi} q(x, \xi)$；第二步用 $P(x, D)$ 作用在这列慢变振幅平面波上——当微分算子 $D_x$ 跨过指数因子 $e^{i x\cdot\xi}$ 时，莱布尼茨法则正是频率平移算子 $e^{-i x\cdot\xi} D_x (e^{i x\cdot\xi} q) = (\xi + D_x) q$！把 $p(x, \xi + D_x)$ 对“微扰小量” $D_x$ 在 $\xi$ 处作形式泰勒展开，立刻蹦出 $\sum_\alpha \frac{1}{\alpha!} (\partial_\xi^\alpha p)(x,\xi) D_x^\alpha q(x,\xi)$！注意每一阶 $|\alpha|$ 中，$\partial_\xi^\alpha p \in S^{m - |\alpha|}$ 降了 $|\alpha|$ 阶，而 $D_x^\alpha q \in S^{m'}$ 保持 $m'$ 阶不变，故第 $\alpha$ 项精确属于 $S^{m + m' - |\alpha|}$，高阶导数在高频极限下自动退居无穷小！
更令人拍案叫绝的是 (26.15)：在量子力学半经典标度下，动量算子为 $\hat{p}_j = \hbar D_{x_j} = \frac{\hbar}{i}\partial_{x_j}$，位置算子为 $\hat{x}_j = x_j$，海森堡正则对易关系 $[\hat{p}_j, \hat{x}_k] = \frac{\hbar}{i}\delta_{jk}$ 推广到任意两个半经典可观测量 $\operatorname{Op}_\hbar(p), \operatorname{Op}_\hbar(q)$ 时，(26.15) 直接给出 $\frac{i}{\hbar}[\operatorname{Op}_\hbar(p), \operatorname{Op}_\hbar(q)] = \operatorname{Op}_\hbar(\{p, q\}) + O(\hbar)$——**海森堡—狄拉克量子对易子与哈密顿经典辛泊松括号的对应原理，在微局部分析中根本不是哲学比喻，而是象征渐近展开的一阶泰勒余项定理！**

**证明核心骨架**：
1. **导出复合渐近展开 (26.13)**（为清晰起见，在局部截断紧支意义下书写）：将 $\widehat{Qu}(\eta) = \iint e^{-i y\cdot\eta + i y\cdot\xi} q(y,\xi)\hat{u}(\xi)\,\frac{d\xi}{(2\pi)^n}\,dy$ 代入 $P(Qu)(x)$，交换积分次序（通过振幅分部积分正则化振荡积分严格保证）得 $P(Qu)(x) = \frac{1}{(2\pi)^n}\int e^{i x\cdot\xi} r(x,\xi)\hat{u}(\xi)\,d\xi$。令位移与频差变量为 $z := y - x,\ \zeta := \eta - \xi$，则有效复合象征表为精确振荡积分：
   $$r(x, \xi) = \frac{1}{(2\pi)^n}\iint_{\mathbb{R}^n \times \mathbb{R}^n} e^{-i z\cdot\zeta} p(x, \xi + \zeta)\, q(x + z, \xi)\,dz\,d\zeta.$$
   对 $p(x, \xi + \zeta)$ 关于 $\zeta$ 在 $\zeta = 0$ 处作带积分余项的 $N$ 阶泰勒展开：
   $$p(x, \xi + \zeta) = \sum_{|\alpha| < N} \frac{\zeta^\alpha}{\alpha!} (\partial_\xi^\alpha p)(x, \xi) + \sum_{|\alpha| = N} \frac{N \zeta^\alpha}{\alpha!} \int_0^1 (1 - \theta)^{N-1} (\partial_\xi^\alpha p)(x, \xi + \theta\zeta)\,d\theta.$$
   利用分部积分恒等式 $\zeta^\alpha e^{-i z\cdot\zeta} = (i\partial_z)^\alpha e^{-i z\cdot\zeta}$，将微分算子分部转移到光滑因子 $q(x + z, \xi)$ 上：每一次分部积分给出 $(-i\partial_{z_j})\big[q(x + z, \xi)\big] = \big(\frac{1}{i}\partial_{x_j} q\big)(x + z, \xi) = (D_{x_j} q)(x + z, \xi)$！再由傅里叶逆变换恒等式 $\frac{1}{(2\pi)^n}\iint e^{-i z\cdot\zeta} f(x+z)\,dz\,d\zeta = f(x)$，前 $N$ 项精确化为 $\sum_{|\alpha| < N} \frac{1}{\alpha!}(\partial_\xi^\alpha p)(x,\xi)(D_x^\alpha q)(x,\xi)$！对余项同样拆分近场 $|\zeta| \le \frac{1}{2}\langle\xi\rangle$（此时 $\langle \xi + \theta\zeta \rangle \asymp \langle\xi\rangle$，故 $|\partial_\xi^\alpha p(x,\xi+\theta\zeta)| \lesssim \langle\xi\rangle^{m - N}$）与远场 $|\zeta| > \frac{1}{2}\langle\xi\rangle$（利用 $\langle D_z \rangle^{2M} e^{-i z\cdot\zeta} = \langle\zeta\rangle^{2M} e^{-i z\cdot\zeta}$ 榨取任意高阶衰减），立即证得余项属于 $S^{m + m' - N}$！
2. **伴随与对易子 (26.14)–(26.15)**：将 $(p\# q) - (q\# p)$ 展开至 $|\alpha| \le 1$，零阶项 $pq - qp = 0$ 相消，一阶项恰为 $\sum_{j=1}^n \big(\partial_{\xi_j}p\, D_{x_j} q - \partial_{\xi_j}q\, D_{x_j} p\big) = \frac{1}{i}\{p, q\} \in S^{m+m'-1}$。(26.14) 同理对双重积分 $\iint e^{i(x-y)\cdot\xi}\overline{p(y,\xi)}\,dy\,d\xi$ 在 $y=x$ 处作泰勒展开即得。
3. **$L^2$ 有界性与微局部性 (26.16)**：先证 $0$ 阶算子 $A \in \Psi^0$ 在 $L^2$ 上有界（借助象征代数平方根技巧：取正常数 $M > \sup |a_0(x,\xi)|^2$，则 $M - \overline{a} \# a$ 主象征严格为正，构造近似平方根 $b \in S^0$ 使 $M I - A^* A = B^* B + R_{-1}$，递推降至 $\Psi^{-\infty}$ 即得 $\|Au\|_{L^2}^2 \le M\|u\|_{L^2}^2 + \|Ru\|_{L^2}\|u\|_{L^2}$！再配齐阶算子 $\langle D \rangle^s$ 立即得到全部 $H^s \to H^{s-m}$ 有界性）。最后，若 $(x_0, \xi_0) \notin \operatorname{WF}(u)$，任取象征 $q(x,\xi) \in S^0$ 使其支集紧含于 $u$ 的微局部光滑小锥邻域 $\mathcal{U}$ 内且在 $(x_0,\xi_0)$ 附近椭圆非零，由渐近复合展开 (26.13)，$q \# p$ 的全部无穷阶导数项支集均紧含于 $\mathcal{U}$ 内，从而 $(Q \circ P)u$ 仅读取 $u$ 在 $\mathcal{U}$ 内的速降频率分量外加 $\Psi^{-\infty} u \in C^\infty$，立得 $(Q \circ P)u \in C^\infty$，即 $(x_0, \xi_0) \notin \operatorname{WF}(Pu)$！$\blacksquare$

握紧定理 26.2 这把尚方宝剑，困扰古典偏微分方程长达半个多世纪的变系数椭圆内部光滑性问题（乃至任意混合型、双曲型方程在非特征方向上的局部光滑性问题），将在接下来的**十行代数除法**中灰飞烟灭！

**定义 26.3（主象征特征集 $\operatorname{Char}(P)$ 与微局部椭圆性）**
设 $P \in \Psi^m(\Omega)$ 具有经典齐次主象征 $p_m(x, \xi)$（对 $|\xi| \ge 1$ 为 $m$ 次正齐次）。
1. 称余切丛闭锥子集
   $$\operatorname{Char}(P) := \left\{ (x, \xi) \in T^*\Omega \setminus 0 : p_m(x, \xi) = 0 \right\} \tag{26.17}$$
   为算子 $P$ 的**特征集（Characteristic Set）**。
2. 若 $(x_0, \xi_0) \notin \operatorname{Char}(P)$（即 $p_m(x_0, \xi_0) \neq 0$），称算子 $P$ 在相空间点 $(x_0, \xi_0)$ 处是**微局部椭圆的（Microlocally Elliptic）**；若 $\operatorname{Char}(P) = \varnothing$（即对一切 $x \in \Omega,\ \xi \neq 0$ 皆有 $p_m(x,\xi) \neq 0$），则称 $P$ 在 $\Omega$ 上是**椭圆算子**。

**定理 26.3（微局部近似逆 Parametrix 构造与椭圆微局部正则性定理）**
设 $P \in \Psi^m(\Omega)$ 为经典拟微分算子，则对**任意**广义函数 $u \in \mathcal{D}'(\Omega)$（无需任何先验光滑假设！），其波前集恒满足精确夹逼包含关系：
$$\operatorname{WF}(Pu) \subset \operatorname{WF}(u) \subset \operatorname{WF}(Pu) \cup \operatorname{Char}(P), \tag{26.18}$$
对任意 Sobolev 阶 $s \in \mathbb{R}$ 同样有 $\operatorname{WF}^s(u) \subset \operatorname{WF}^{s-m}(Pu) \cup \operatorname{Char}(P)$。
特别地，若 $P$ 为**全局椭圆算子**（$\operatorname{Char}(P) = \varnothing$），则波前集与奇异支集皆严格相等：
$$\operatorname{WF}(u) = \operatorname{WF}(Pu), \qquad \operatorname{sing\ supp}(u) = \operatorname{sing\ supp}(Pu)! \tag{26.19}$$
（推论：若 $Pu = f \in C^\infty(\Omega)$ 且 $P$ 椭圆，则任意分布弱解 $u \in \mathcal{D}'(\Omega)$ 自动满足 $\operatorname{WF}(u) = \varnothing$，故必为经典无穷阶光滑解 $u \in C^\infty(\Omega)$！）

**【证明几何策略：相空间锥邻域内的逐阶长除法】**
请回想第 13 章 §13.1 我们证明二阶椭圆弱解 $u \in H^1 \implies u \in C^\infty$ 时，曾耗费大量心血构造有限差商 $D_j^h u$ 并反复分部积分攀爬阶梯。而在相空间中，如果 $(x_0, \xi_0) \notin \operatorname{Char}(P)$，由于 $p_m(x_0, \xi_0) \neq 0$ 且关于 $\xi$ 是 $m$ 次正齐次，在 $(x_0, \xi_0)$ 周围的某个小开锥邻域 $\mathcal{U}_0$ 内必有一致椭圆下界 $|p_m(x,\xi)| \ge c_0 |\xi|^m\ (|\xi| \ge 1)$！于是我们直接拿一个在更窄锥邻域 $\mathcal{U}_1 \Subset \mathcal{U}_0$ 内恒等于 $1$、在 $\mathcal{U}_0$ 外恒等于 $0$ 的 $0$ 阶截断象征 $\chi(x,\xi) \in S^0$，在 $\mathcal{U}_0$ 内像做多项式长除法一样求解符号方程 $e \# p \sim \chi$：首项取 $e_{-m} = \chi / p_m \in S^{-m}$，产生的 $O(|\xi|^{-1})$ 误差再用 $-(\text{误差})/p_m$ 构造下一项 $e_{-m-1} \in S^{-m-1}$，无穷迭代下去，所有误差全部被扫进无穷磨光垃圾桶 $\Psi^{-\infty}$！

**证明**：
左边包含式 $\operatorname{WF}(Pu) \subset \operatorname{WF}(u)$ 已由定理 26.2(4) 给出。为证右边包含式，任取 $(x_0, \xi_0) \notin \operatorname{WF}(Pu) \cup \operatorname{Char}(P)$，只需证 $(x_0, \xi_0) \notin \operatorname{WF}(u)$。
因为 $(x_0, \xi_0) \notin \operatorname{Char}(P)$，有 $p_m(x_0, \xi_0) \neq 0$。由连续性与 $m$ 次正齐次性，存在包含 $(x_0, \xi_0)$ 的锥开邻域 $\mathcal{U}_0 = U_0 \times \Gamma_0$ 及常数 $c_0 > 0$，使得当 $(x, \xi) \in \mathcal{U}_0$ 且 $|\xi| \ge 1$ 时 $|p_m(x,\xi)| \ge c_0 |\xi|^m$。必要时进一步收缩 $\mathcal{U}_0$，使 $\overline{\mathcal{U}_0} \cap \operatorname{WF}(Pu) = \varnothing$。
选取光滑截断象征 $\chi(x, \xi) \in S^0(\Omega\times\mathbb{R}^n)$，使其支集紧含于 $\mathcal{U}_0 \cap \{|\xi| \ge 1\}$，且在包含 $(x_0, \xi_0)$ 的更小锥邻域 $\mathcal{U}_1$（$|\xi| \ge 2$）上满足 $\chi(x,\xi) \equiv 1$。
我们现在用逐阶代数除法构造**微局部左近似逆（Microlocal Left Parametrix）** $E = \operatorname{Op}(e) \in \Psi^{-m}(\Omega)$，其象征渐近级数 $e \sim \sum_{k=0}^\infty e_{-m-k}\ (e_{-m-k} \in S^{-m-k})$ 按如下递推公式显式定义（将 $p$ 按齐次阶展开为 $p \sim \sum_{\ell=0}^\infty p_{m-\ell}$）：
- **首项（$k=0$）**：
  $$e_{-m}(x, \xi) := \frac{\chi(x, \xi)}{p_m(x, \xi)} \in S^{-m}(\Omega \times \mathbb{R}^n)$$
  （因为在 $\operatorname{supp}(\chi) \subset \mathcal{U}_0 \cap \{|\xi|\ge 1\}$ 上分母 $|p_m(x,\xi)| \ge c_0|\xi|^m$ 远离零，在 $\mathcal{U}_0$ 外分子恒为零，故 $e_{-m}$ 全域光滑且全部支集锁死在 $\mathcal{U}_0$ 内！）。
- **递推项（$k \ge 1$）**：为消去复合展开 (26.13) 中第 $-k$ 阶所有交叉余项，令：
  $$e_{-m-k}(x, \xi) := -\frac{1}{p_m(x, \xi)} \sum_{\substack{j + \ell + |\alpha| = k \\ 0 \le j < k}} \frac{1}{\alpha!} \big(\partial_\xi^\alpha e_{-m-j}\big)(x, \xi)\, \big(D_x^\alpha p_{m-\ell}\big)(x, \xi) \in S^{-m-k}(\Omega\times\mathbb{R}^n).$$
  由数学归纳法，每一项 $e_{-m-k}$ 的支集均紧含于 $\operatorname{supp}(\chi) \subset \mathcal{U}_0$ 内，故分母 $p_m$ 始终安全可除！

由 Borel 渐近求和引理，取适定支集算子 $E = \operatorname{Op}(e) \in \Psi^{-m}(\Omega)$ 使 $e \sim \sum_{k=0}^\infty e_{-m-k}$（且支集含于 $\mathcal{U}_0$）。根据定理 26.2(1) 的复合展开公式 (26.13)，$e \# p$ 的 $0$ 阶项恰为 $e_{-m} p_m = \chi$，而所有 $-k\ (k \ge 1)$ 阶项均按构造恒等于零！因此 $e \# p - \chi \in S^{-\infty}$，写成算子恒等式即为**微局部近似逆方程**：
$$E \circ P = \operatorname{Op}(\chi) + R_{-\infty}, \qquad R_{-\infty} \in \Psi^{-\infty}(\Omega)! \tag{26.20}$$
现在，只需将 (26.20) 作用在分布 $u$ 上，奇迹瞬间降临：
$$\operatorname{Op}(\chi) u = E(Pu) - R_{-\infty} u. \tag{26.21}$$
看右边两项：
1. $R_{-\infty} \in \Psi^{-\infty}(\Omega)$ 是无穷磨光算子，故 $R_{-\infty} u \in C^\infty(\Omega)$，波前集为空集！
2. 已知 $\overline{\mathcal{U}_0} \cap \operatorname{WF}(Pu) = \varnothing$（且若考察 $(x_0,\xi_0)$，只需用定理 26.2(4) 的微局部性：$(x_0, \xi_0) \notin \operatorname{WF}(Pu) \implies (x_0, \xi_0) \notin \operatorname{WF}(E(Pu))$）！
因此，$(x_0, \xi_0) \notin \operatorname{WF}\big(\operatorname{Op}(\chi)u\big)$。但别忘了，$\chi(x,\xi)$ 在 $(x_0, \xi_0)$ 的锥邻域 $\mathcal{U}_1$（$|\xi|\ge 2$）上恒等于 $1$，这意味着差算子 $I - \operatorname{Op}(\chi)$ 的全象征在 $\mathcal{U}_1$ 内恒为零（在 $(x_0,\xi_0)$ 处微局部等价于 $\Psi^{-\infty}$），即 $(x_0, \xi_0) \notin \operatorname{WF}\big((I - \operatorname{Op}(\chi))u\big)$！将 $u = \operatorname{Op}(\chi)u + (I - \operatorname{Op}(\chi))u$ 两部分相加，立即断定 $(x_0, \xi_0) \notin \operatorname{WF}(u)$！最后，对全局椭圆算子 $\operatorname{Char}(P) = \varnothing$，(26.18) 化为 $\operatorname{WF}(u) = \operatorname{WF}(Pu)$，两边同取投影 $\pi$ 并应用命题 26.1(3) 的公式 (26.4)，立得 $\operatorname{sing\ supp}(u) = \operatorname{sing\ supp}(Pu)$。证毕！$\blacksquare$

> **【几何透视：特征集就是相空间中的“奇点避难所”】**
> 请反复品味公式 (26.18) $\operatorname{WF}(u) \setminus \operatorname{WF}(Pu) \subset \operatorname{Char}(P)$ 所蕴含的宏大几何统一性！
> - **对于拉普拉斯方程 $-\Delta u = 0$**：主象征 $p_2(x,\xi) = |\xi|^2$ 在 $T^*\Omega\setminus 0$ 上处处非零，$\operatorname{Char}(-\Delta) = \varnothing$——相空间里没有任何一寸土地可供奇点藏身，故调和分布内部必然绝对光滑（第 5 章 §5.5 Weyl 引理一行告破）！
> - **对于波动方程 $\Box u = (\partial_t^2 - c^2\Delta)u = 0$**：时空余切向量为 $(\xi, \tau)$，主象征 $p_2 = -\tau^2 + c^2|\xi|^2$。虽然方程不是椭圆的，但定理 26.3 依然强力生效：在特征对偶光锥 $\{ \tau = \pm c|\xi| \}$ **以外的所有余切方向**（例如纯空间振荡 $\tau=0,\ \xi\neq 0$ 或纯时间跳变 $\xi=0,\ \tau\neq 0$）上，$p_2 \neq 0$ 微局部椭圆，奇点被彻底清零！声波的一切自由奇点都被死死囚禁在特征光锥超曲面 $\operatorname{Char}(\Box)$ 这座狭窄的“相空间避难所”之内！
> - **对于跨音速 Euler–Tricomi 方程 $(x_2 \partial_{x_1}^2 + \partial_{x_2}^2)u = 0$**（第 4 章 §4.3）：主象征 $p_2 = -x_2\xi_1^2 - \xi_2^2$。在上半平面亚音速区 $x_2 > 0$，$\operatorname{Char}(P) = \varnothing$，气流自动光滑无激波；在下半平面超音速区 $x_2 < 0$，奇点只能沿着余切方向 $\xi_2 = \pm\sqrt{-x_2}\,\xi_1$ 振荡（对应物理平面上的马赫波前曲线 $x_1 \pm \frac{2}{3}(-x_2)^{3/2} = C$ 的法线方向！）！

![图 26.3：特征集漏斗与微局部椭圆正则性——相空间非特征扇区除法的几何机制](./img/fig_26_3.png)

*图 26.3：定理 26.3 的微局部近似逆（Parametrix）与特征集囚禁几何。(a) 在三维时空余切空间中，凡偏离特征光锥 $\operatorname{Char}(\Box) = \{-\tau^2 + c^2|\xi|^2 = 0\}$ 的开圆锥邻域 $\mathcal{U}_1 \Subset \mathcal{U}_0$ 内主象征一致非零，直接通过象征渐近长除法构造 $E = \operatorname{Op}(\chi/p_m + \cdots)$ 清零非特征奇点；(b) 在跨音速 Euler–Tricomi 方程 $P = x_2\partial_{x_1}^2 + \partial_{x_2}^2$ 中，同一套微局部机制同时解释了亚音速区 $(x_2 > 0)$ 的全向椭圆光滑性与超音速区 $(x_2 < 0)$ 奇点仅沿马赫波前法向 $\xi_2 = \pm\sqrt{-x_2}\,\xi_1$ 驻留的方向选择性。*

---

## 26.3 傅里叶积分算子（FIO）与接触/辛几何变换

### 26.3.1 物理现场与几何发问：为什么波动演化算子逃出了拟微分算子的领地？

在上一节中，拟微分算子 $\Psi^m(\Omega)$ 展现了惊人的威力：它不仅囊括了一切线性偏微分算子，还囊括了椭圆算子的近似逆与分数阶拉普拉斯算子。一个大胆的念头油然而生：**双曲波动方程的时间演化算子（Propagator），是不是也是一个拟微分算子？**

让我们用最简单的常声速波动方程来检验这个猜想！在全空间 $\mathbb{R}^n$ 上，达朗贝尔算子 $\Box = \partial_t^2 - c^2\Delta = -D_t^2 + c^2|D_x|^2$ 在频率空间因式分解为前向与后向两个**半波算子（Half-Wave Operators）**：
$$\Box = -\big(D_t - c|D_x|\big)\big(D_t + c|D_x|\big), \qquad |D_x| := \sqrt{-\Delta}.$$
考察前向半波初值问题 $(D_t + c|D_x|)u = 0$（即 $\partial_t u + i c \sqrt{-\Delta}\,u = 0$，$u(x,0) = u_0(x)$）。施以空间傅里叶变换，立刻写出精确幺正演化群 $U(t) := e^{-i c t \sqrt{-\Delta}}$ 的积分表达式：
$$\big(U(t)u_0\big)(x) = \frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} e^{i\left(x\cdot\xi - c t|\xi|\right)} \hat{u}_0(\xi)\,d\xi. \tag{26.22}$$

初看之下，如果强行把 (26.22) 改写成拟微分算子标准型 $\frac{1}{(2\pi)^n}\int e^{i x\cdot\xi} p_t(x,\xi)\hat{u}_0(\xi)\,d\xi$，似乎它的“象征”就是 $p_t(x,\xi) = e^{-i c t |\xi|}$（对 $|\xi|\ge 1$ 光滑且模长恒为 $1$）。但请立即检验定义 26.2 的 Kohn–Nirenberg 导数衰减条件 (26.12)！当固定非零时刻 $t \neq 0$，对频率 $\xi_j$ 求一次偏导数：
$$\frac{\partial}{\partial \xi_j}\left(e^{-i c t |\xi|}\right) = -i c t \frac{\xi_j}{|\xi|} e^{-i c t |\xi|} \implies \left| \partial_{\xi_j} p_t(x, \xi) \right| = c |t| \frac{|\xi_j|}{|\xi|} \asymp 1 \not\lesssim \langle \xi \rangle^{-1}!$$
每求一次 $\xi$ 导数，模长丝毫不衰减！$p_t(x,\xi)$ **彻底违背了标准象征空间 $S^0$ 的生死法则**！

这不是技术瑕疵，而是深刻的物理必然！回想定理 26.2(4) 的微局部性 $\operatorname{WF}(Pu) \subset \operatorname{WF}(u)$：**任何拟微分算子都被钉死在原地，绝不可能把 $x_0$ 处的奇点搬运到另一个空间位置 $x_1 \neq x_0$**。然而，波动演化群 $U(t)$ 的天职正是**以有限声速 $c$ 在空间中传播脉冲奇点**——若初值为原点脉冲 $u_0 = \delta_0$，在时刻 $t > 0$，球面波早已从原点奔跑到半径为 $ct$ 的球壳 $\{|x| = ct\}$ 上了！

要想在数学上捕获“真正搬移奇点的波演化算子”，我们绝不能把振荡因子 $e^{-i c t|\xi|}$ 塞进慢变振幅 $p(x,\xi)$ 里充当伪象征，而必须让它堂堂正正地留在指数上，将线性傅里叶相位 $(x - y)\cdot\xi$ 升级为一般**非线性齐次相位函数 $\Phi(x, y, \theta)$**！由此，Hörmander 铸造出了微局部分析的第二座丰碑——**傅里叶积分算子（Fourier Integral Operators, 简记为 FIO）**。

---

### 26.3.2 建模与几何解构：非线性振荡相位、稳相流形与经典正则辛变换

让我们把半波演化算子 (26.22) 展开为空间—频率双重积分：
$$\big(U(t)u_0\big)(x) = \frac{1}{(2\pi)^n}\iint_{\mathbb{R}^n \times \mathbb{R}^n} e^{i\left[(x - y)\cdot\xi - c t|\xi|\right]} u_0(y)\,dy\,d\xi.$$
注意这里的总相位 $\Phi_t(x, y, \xi) = (x - y)\cdot\xi - c t|\xi|$ 虽然对 $(x,y)$ 和方向 $\hat{\xi} = \xi/|\xi|$ 可以是非线性的，但它关于频率变量 $\xi \in \mathbb{R}^n \setminus \{0\}$ 严格是 **$1$ 次正齐次函数**！而在变声速非均匀介质 $c(x)$ 中，平面波在传播过程中波前会发生折射弯曲，如果我们用待定的非线性程函相位 $S(t, x, \eta)$ 取代平直相位 $x\cdot\eta - ct|\eta|$，试探如下振荡积分算子（WKB–FIO 拟设）：
$$\big(F_t u_0\big)(x) = \frac{1}{(2\pi)^n}\iint_{\mathbb{R}^n \times \mathbb{R}^n} e^{i\left(S(t, x, \eta) - y\cdot\eta\right)} a(t, x, \eta)\, u_0(y)\,dy\,d\eta, \tag{26.23}$$
其中振幅 $a(t, x, \eta) \in S^0$ 为慢变标准象征，而实值相位 $S(t, x, \eta)$ 关于 $\eta \neq 0$ 为 $1$ 次正齐次（$S(t, x, \lambda\eta) = \lambda S(t, x, \eta),\ \lambda > 0$），初值为 $S(0, x, \eta) = x\cdot\eta$（对应 $t=0$ 时的恒等傅里叶逆变换）。

将 (26.23) 代入变声速半波方程 $(D_t + c(x)|D_x|) F_t u_0 = 0$：当微分算子跨过高频指数 $e^{i S(t,x,\eta)}$ 时，最高阶 $O(|\eta|^1)$ 主项自动提取出相位导数，若要消去最高阶误差，相位函数 $S(t, x, \eta)$ 必须严格满足：
$$\partial_t S(t, x, \eta) + c(x)\big|\nabla_x S(t, x, \eta)\big| = 0, \qquad S(0, x, \eta) = x\cdot\eta! \tag{26.24}$$
**重逢时刻！** 方程 (26.24) 分毫不差正是我们在第 3 章 §3.1 与 §3.3 深入研究过的**几何光学程函方程 / Hamilton–Jacobi 方程**！在未发生焦散折叠的短时间 $|t| < t_{\mathrm{caustic}}$ 内，特征带方法保证光滑解 $S(t, x, \eta)$ 存在；紧接着在次高阶 $O(|\eta|^0)$ 令误差为零，振幅首项 $a_0(t,x,\eta)$ 由沿光线的线性常微分**输运方程（Transport Equation）**唯一确定，更低阶余项 $a_{-k} \in S^{-k}$ 逐阶递推消去，直至剩余误差落入无穷磨光算子 $\Psi^{-\infty}$！

为突破短时间焦散限制并建立坐标无关的全局几何框架，我们将 (26.23) 抽象为一般傅里叶积分算子：

**定义 26.4（非退化齐次相位函数与傅里叶积分算子 FIO）**
设 $X \subset \mathbb{R}^{n_X},\ Y \subset \mathbb{R}^{n_Y}$ 为开集，$N \ge 1$。实值函数 $\Phi \in C^\infty\big(X \times Y \times (\mathbb{R}^N \setminus \{0\})\big)$ 称为**非退化算子相位函数（Non-degenerate Phase Function）**，若：
1. **一阶正齐次性**：对任意 $\lambda > 0$，有 $\Phi(x, y, \lambda\theta) = \lambda \Phi(x, y, \theta)$；
2. **无驻点非退化性**：对一切 $(x,y,\theta) \in X \times Y \times (\mathbb{R}^N\setminus\{0\})$，微分 $d_{x,\theta}\Phi \neq 0$ 且 $d_{y,\theta}\Phi \neq 0$；
3. **临界流形横截性**：在关于辅助频率 $\theta$ 的**驻相临界集**
   $$C_\Phi := \left\{ (x, y, \theta) \in X \times Y \times (\mathbb{R}^N \setminus \{0\}) : \nabla_\theta \Phi(x, y, \theta) = 0 \right\} \tag{26.25}$$
   上，梯度向量组 $d_{x,y,\theta}(\partial_{\theta_1}\Phi), \dots, d_{x,y,\theta}(\partial_{\theta_N}\Phi)$ 线性无关（故由隐函数定理，$C_\Phi$ 是维数等于 $n_X + n_Y$ 的光滑圆锥子流形）。
给定象征振幅 $a(x, y, \theta) \in S^\mu(X \times Y \times \mathbb{R}^N)$，由振荡积分（在分部积分正则化意义下）定义的线性算子
$$(F u)(x) = I(a, \Phi)u(x) := \frac{1}{(2\pi)^N}\iint_{Y \times \mathbb{R}^N} e^{i\Phi(x, y, \theta)} a(x, y, \theta)\, u(y)\,dy\,d\theta \tag{26.26}$$
称为关联于相位 $\Phi$ 的**傅里叶积分算子（FIO）**。

**【几何揭秘：稳相驻点如何自动织出余切丛上的正则辛变换？】**
当输入分布 $u(y)$ 在点 $(y_0, \eta_0) \in \operatorname{WF}(u)$ 处携带一簇形如 $e^{i y\cdot\eta}$ 的高频奇异波包时，代入 (26.26) 得到的总振荡指数为 $e^{i\left[\Phi(x, y, \theta) + y\cdot\eta\right]}$，而再用输出端频率 $e^{-i x\cdot\xi}$ 去探测 $(Fu)(x)$ 的波前集时，三重积分 $(y, \theta)$ 的总相位恰为：
$$\widetilde{\Psi}(y, \theta; x, \xi, \eta) = \Phi(x, y, \theta) + y\cdot\eta - x\cdot\xi.$$
根据第 8 章 §8.3 的**稳相原理（Principle of Stationary Phase）**，在高频极限 $(|\theta|, |\eta|, |\xi|) \to \infty$ 下，只要相位梯度非零，剧烈的正负振荡就会将积分彻底抵消至 $O(\langle\xi\rangle^{-\infty})$！唯有同时满足以下三条**稳相驻点方程**的相空间点对 $(y,\eta) \mapsto (x,\xi)$，才能躲过振荡相消、将输入奇点真实传递到输出端：
$$\begin{cases} \nabla_\theta \Phi(x, y, \theta) = 0 & (\text{辅助参数 } \theta \text{ 驻相，落在临界流形 } C_\Phi \text{ 上}), \\ \nabla_y \Phi(x, y, \theta) + \eta = 0 & (\text{输入位置 } y \text{ 驻相，共振锁定输入频率 } \eta = -\nabla_y\Phi), \\ \nabla_x \Phi(x, y, \theta) - \xi = 0 & (\text{输出观测点 } x \text{ 读取瞬时输出波法向 } \xi = \nabla_x\Phi)! \end{cases} \tag{26.27}$$

现在请欣赏外微分几何带来的两行奇迹（连接第 3 章 §3.2–§3.3 接触与辛流形）！因为 $\Phi(x, y, \theta)$ 关于 $\theta$ 是 $1$ 次正齐次函数，由欧拉齐次函数恒等式 $\theta \cdot \nabla_\theta \Phi(x, y, \theta) = \Phi(x, y, \theta)$，在临界流形 $C_\Phi = \{\nabla_\theta\Phi = 0\}$ 上，**函数 $\Phi$ 本身恒等于零**：$\Phi|_{C_\Phi} \equiv 0$！对恒零函数限制在光滑流形 $C_\Phi$ 上求一次外微分 $d(\Phi|_{C_\Phi}) = 0$，利用 $\nabla_\theta\Phi = 0$ 与 (26.27)，瞬间跳出刘维尔典范 1-形式守恒律：
$$0 = d\Phi\big|_{C_\Phi} = \nabla_x\Phi\cdot dx + \nabla_y\Phi\cdot dy + \underbrace{\nabla_\theta\Phi}_{=\,0}\cdot d\theta = \xi\cdot dx - \eta\cdot dy \implies \sum_{j=1}^n \xi_j\,dx_j = \sum_{j=1}^n \eta_j\,dy_j! \tag{26.28}$$
对 (26.28) 两边再取一次外微分 $d$（当 $n_X = n_Y = n$，且临界流形诱导双射微分同胚 $\chi: (y, \eta) \mapsto (x, \xi)$ 时），立即得到**余切丛辛 2-形式严格守恒**：
$$\chi^*\left(\sum_{j=1}^n d\xi_j \wedge dx_j\right) = \sum_{j=1}^n d\eta_j \wedge dy_j! \tag{26.29}$$

这告诉我们：由 (26.27) 定义的子流形
$$\Lambda_\Phi := \left\{ \big(x, \nabla_x\Phi(x,y,\theta);\, y, -\nabla_y\Phi(x,y,\theta)\big) : (x,y,\theta) \in C_\Phi \right\} \subset (T^*X \setminus 0) \times (T^*Y \setminus 0)$$
必然是乘积余切丛（配备扭辛形式 $\omega_X - \omega_Y$）上的光滑齐次 **Lagrange 子流形**，称为算子 $F$ 的**典范关系（Canonical Relation）**；当它是一一映射 $\chi: T^*Y \setminus 0 \to T^*X \setminus 0$ 的图像时，$\chi$ 必然是保辛结构与正齐次标度的**经典正则辛变换（Homogeneous Canonical Transformation）**！

让我们回看程函相位 $\Phi_t(x, y, \eta) = S(t, x, \eta) - y\cdot\eta$（其中 $\theta = \eta$）：稳相条件 (26.27) 化为 $y = \nabla_\eta S(t, x, \eta),\ \xi = \nabla_x S(t, x, \eta)$——这恰恰是经典分析力学中以 $S(t, x, \eta)$ 为**第二类母函数（Type-II Generating Function）**生成的哈密顿流 $\chi_t(y, \eta) = (x(t), \xi(t))$！即使时间跨过焦散面 $t \ge t_{\mathrm{caustic}}$，导致单一空间投影失效，余切丛上的哈密顿辛变换 $\chi_t$ 依然全局光滑可逆——只需在焦散点附近多引入几个辅助频率参数 $\theta$（或把长时段拆成若干短时间 FIO 的乘积 $U(t) = U(t/K)\circ\cdots\circ U(t/K)$，计入每次穿过焦散面时稳相海森矩阵负特征值跳变带来的 **Maslov 四分之一波长相移因子 $e^{-i\frac{\pi}{2}\mu}$**），全局波动算子便被完整收纳进 FIO 框架！

---

### 26.3.3 核心定理与透明化证明：波前集辛推前与半经典 Egorov 定理

傅里叶积分算子到底如何操纵波前集与拟微分算子？答案凝聚在下面这座连接量子算子演化与经典哈密顿力学的巅峰桥梁之中：

**定理 26.4（FIO 波前集推前定理与 Egorov 辛共轭定理，1969）**
1. **波前集沿典范关系推前**：设 $F = I(a, \Phi)$ 为关联于典范关系 $\Lambda_\Phi \subset (T^*X\setminus 0)\times(T^*Y\setminus 0)$ 的适定支集傅里叶积分算子，则对任意分布 $u \in \mathcal{D}'(Y)$，输出波前集满足：
   $$\operatorname{WF}(Fu) \subset \Lambda_\Phi \circ \operatorname{WF}(u) := \left\{ (x, \xi) \in T^*X \setminus 0 : \exists (y, \eta) \in \operatorname{WF}(u),\ \text{使 } (x, \xi; y, \eta) \in \Lambda_\Phi \right\}. \tag{26.30}$$
   特别地，当 $\Lambda_\Phi$ 是齐次正则辛微分同胚 $\chi: T^*Y\setminus 0 \xrightarrow{\sim} T^*X\setminus 0$ 的图像时，$\operatorname{WF}(Fu) \subset \chi\big(\operatorname{WF}(u)\big)$（若 $F$ 为椭圆可逆 FIO，则取精确等号 $\operatorname{WF}(Fu) = \chi(\operatorname{WF}(u))$）。
2. **Egorov 定理（量子演化与经典辛拉回的交换图）**：设 $F$ 为关联于齐次正则辛微分同胚 $\chi: T^*Y\setminus 0 \xrightarrow{\sim} T^*X\setminus 0$ 的 $0$ 阶椭圆 FIO，记 $F^{-1}$ 为其近似逆（或当 $F = U(t) = e^{-itH}$ 为一阶自伴椭圆经典拟微分算子 $H \in \Psi^1(M)$ 生成的幺正群、$\chi_t = \exp(t H_{h_1})$ 为主象征 $h_1 = \sigma_1(H)$ 生成的经典哈密顿流时，$F^{-1} = U(t)^*$）。则对**任意** $m$ 阶拟微分算子 $P \in \Psi^m(X)$，共轭算子
   $$Q := F^{-1} \circ P \circ F \in \Psi^m(Y) \tag{26.31}$$
   **重又变回一个标准的 $m$ 阶拟微分算子**！并且 $Q$ 的主象征精确等于 $P$ 的主象征沿经典辛变换 $\chi$ 的几何拉回：
   $$\sigma_m\big(F^{-1} \circ P \circ F\big)(y, \eta) = p_m\big(\chi(y, \eta)\big) = (\chi^* p_m)(y, \eta)! \tag{26.32}$$

**【证明几何策略：海森堡量子运动方程对偶刘维尔经典输运】**
请看定理 26.4(2) 有多么神奇：单独看 $F = U(t)$，它把奇点搬来搬去，根本不是拟微分算子；但把拟微分算子 $P$ 夹在中间做共轭 $U(t)^* P U(t)$——先用 $U(t)$ 把波包从 $y$ 送到 $\chi_t(y)$，在那里用局部可观测量 $P$ 测量一次，再用 $U(t)^* = U(-t)$ 原路送回起点 $y$！一来一回，空间位移完美抵消，算子重新定域在 $y$ 处成为拟微分算子，而它在起点 $(y,\eta)$ 测得的数值，自然就是经典轨道在时刻 $t$ 飞抵终点 $\chi_t(y,\eta)$ 处的可观测量数值 $p_m(\chi_t(y,\eta))$！
对于紧流形（或全空间一致象征类）上一阶自伴算子 $H \in \Psi^1$ 生成的幺正群 $U(t) = e^{-itH}$，我们甚至无需动用繁重的双重稳相展开，仅凭 §26.2 的**对易子泊松括号公式 (26.15)** 加上经典哈密顿常微分方程，就能给出一段如水晶般透明的严格证明！

**证明（幺正半群情形 $U(t) = e^{-itH}$ 的透明构造法）**：
设 $H = H^* \in \Psi^1(M)$ 具有实值 $1$ 次齐次主象征 $h_1(x, \xi)$，记 $\chi_t: T^*M\setminus 0 \to T^*M\setminus 0$ 为哈密顿向量场 $H_{h_1} = \nabla_\xi h_1 \cdot \nabla_x - \nabla_x h_1 \cdot \nabla_\xi$ 生成的光滑辛流（即 $\frac{d}{dt}\chi_t(y,\eta) = H_{h_1}(\chi_t(y,\eta)),\ \chi_0 = \operatorname{Id}$）。
考察量子海森堡绘景演化算子族 $Q_{\mathrm{exact}}(t) := U(t)^* P U(t) = e^{+itH} P e^{-itH}$。对时间 $t$ 求导，满足**海森堡算子微分方程**：
$$\frac{d}{dt} Q_{\mathrm{exact}}(t) = i \big[H, Q_{\mathrm{exact}}(t)\big], \qquad Q_{\mathrm{exact}}(0) = P. \tag{26.33}$$
我们的策略是：直接在拟微分算子空间 $\Psi^m(M)$ 内部，用经典轨道积分逐阶构造一个光滑参数化拟微分算子族 $\widetilde{Q}(t) = \operatorname{Op}\big(q(t, \cdot, \cdot)\big) \in \Psi^m(M)$，使其近似满足同一个海森堡方程直至 $\Psi^{-\infty}$ 误差！
将待定经典象征展开为 $q(t, y, \eta) \sim \sum_{k=0}^\infty q_{m-k}(t, y, \eta)\ (q_{m-k} \in S^{m-k})$，令 $\widetilde{Q}(0) = P$。根据定理 26.2(3) 的泊松括号公式 (26.15)，由于 $H \in \Psi^1,\ \widetilde{Q}(t) \in \Psi^m$，右端项 $i[H, \widetilde{Q}(t)]$ 恰好也是 **$m$ 阶**拟微分算子（$1 + m - 1 = m$，阶数完美守恒！），且其 $m$ 阶主象征为：
$$\sigma_m\Big(i\big[H, \widetilde{Q}(t)\big]\Big) = i \cdot \frac{1}{i}\{ h_1, q_m \} = \{ h_1, q_m \} = H_{h_1} q_m!$$
因此，欲使 $\partial_t \widetilde{Q}(t) - i[H, \widetilde{Q}(t)]$ 的 $m$ 阶主象征恒为零，首项 $q_m(t, y, \eta)$ 只需满足一阶线性**刘维尔经典输运方程**：
$$\partial_t q_m(t, y, \eta) = H_{h_1} q_m(t, y, \eta), \qquad q_m(0, y, \eta) = p_m(y, \eta). \tag{26.34}$$
沿着哈密顿积分曲线 $\chi_t$ 利用群性质 $\frac{d}{ds}\big|_{s=0} p_m(\chi_{t+s}(y,\eta)) = (H_{h_1}(p_m\circ\chi_t))(y,\eta)$，(26.34) 的唯一全局光滑解立刻显式写出：
$$q_m(t, y, \eta) = p_m\big(\chi_t(y, \eta)\big)!$$
由于 $\chi_t$ 保持关于 $\eta$ 的 $1$ 次正齐次性，$q_m(t, \cdot, \cdot)$ 对一切 $t \in \mathbb{R}$ 都严格留在经典象征空间 $S^m$ 中！
紧接着对 $k = 1, 2, \dots$ 归纳：假设 $q_m, \dots, q_{m-k+1}$ 已求出使误差降至 $\Psi^{m-k}$ 阶，令第 $m-k$ 阶误差为零，得到关于 $q_{m-k}(t, y, \eta)$ 的非齐次线性输运常微分方程：
$$\big(\partial_t - H_{h_1}\big) q_{m-k}(t, y, \eta) = r_{m-k}(t, y, \eta), \qquad q_{m-k}(0, y, \eta) = p_{m-k}(y, \eta),$$
其中源项 $r_{m-k} \in S^{m-k}$ 完全由前面已知的 $q_m, \dots, q_{m-k+1}$ 与 $H$ 的低阶复合项决定。沿特征线常数变易积分 $q_{m-k}(t, y, \eta) = p_{m-k}(\chi_t(y,\eta)) + \int_0^t r_{m-k}(\tau, \chi_{t-\tau}(y,\eta))\,d\tau \in S^{m-k}$，再用 Borel 引理对 $\sum_{k=0}^\infty q_{m-k}$ 重求和得到 $\widetilde{Q}(t) \in \Psi^m(M)$，它满足：
$$\frac{d}{dt}\widetilde{Q}(t) - i\big[H, \widetilde{Q}(t)\big] = K_{-\infty}(t) \in \Psi^{-\infty}(M), \qquad \widetilde{Q}(0) = P.$$
最后一步封顶：考察差算子 $R(t) := \widetilde{Q}(t) - U(t)^* P U(t)$，计算 $\frac{d}{dt}\big(U(t) R(t) U(t)^*\big) = U(t)\big(\partial_t \widetilde{Q}(t) - i[H, \widetilde{Q}(t)]\big)U(t)^* = U(t) K_{-\infty}(t) U(t)^*$，从 $0$ 到 $t$ 积分并乘回 $U(t)$ 得 Duhamel 恒等式：
$$R(t) = \int_0^t U(t - \tau)^* K_{-\infty}(\tau) U(t - \tau)\,d\tau. \tag{26.35}$$
因为 $H$ 自伴且与光滑幂次 $(I + H^2)^{s/2} \in \Psi^s$ 严格可交换，幺正群 $U(s) = e^{-isH}$ 对**每一个**实数阶 Sobolev 空间 $H^s(M)$ 都是有界同构！而中间的 $K_{-\infty}(\tau) \in \Psi^{-\infty}$ 把任意低阶 $H^{-N}$ 映入任意高阶 $H^{+N}$；故对一切正整数 $N$，$R(t)$ 连续地将 $H^{-N}$ 映入 $H^{+N}$，由 Sobolev 嵌入立知其积分核 $C^\infty$ 光滑，即 $R(t) \in \Psi^{-\infty}(M)$！这不仅严格证明了 $U(t)^* P U(t) = \widetilde{Q}(t) - R(t) \in \Psi^m(M)$ 及主象征公式 (26.32)，甚至顺手证出了波前集推前公式 $\operatorname{WF}(U(t)u_0) = \chi_t(\operatorname{WF}(u_0))$（若 $(x_0, \xi_0) = \chi_t(y_0, \eta_0)$，用支集锁定在 $(x_0,\xi_0)$ 的微局部探针 $P \in \Psi^0$ 探测 $U(t)u_0$，有 $\|P U(t) u_0\|_{H^s} = \|U(t)^* P U(t) u_0\|_{H^s} = \|\widetilde{Q}(t)u_0 + R(t)u_0\|_{H^s}$，其中 $\widetilde{Q}(t)$ 的微局部支集由 (26.32) 精确拉回到 $(y_0, \eta_0)$！）。证毕！$\blacksquare$

> **【延伸视野：从 Egorov 定理到量子混沌遍历性】**
> 还记得第 9 章 §9.3 末尾我们看到的 Bunimovich 体育场台球腔（经典粒子反弹轨迹高度混沌遍历）中的高频拉普拉斯本征态吗？设 $-\Delta_g \phi_k = \lambda_k \phi_k\ (\lambda_k = \omega_k^2 \to \infty)$。因为 $\phi_k$ 是半波算子 $U(t) = e^{-it\sqrt{-\Delta_g}}$ 的本征函数（$U(t)\phi_k = e^{-i\omega_k t}\phi_k$），对任意 $0$ 阶拟微分可观测量 $P \in \Psi^0(M)$，量子期望值在时间演化下恒定不变：
> $$\langle P \phi_k, \phi_k \rangle_{L^2} = \langle P U(t)\phi_k, U(t)\phi_k \rangle_{L^2} = \langle U(t)^* P U(t)\phi_k, \phi_k \rangle_{L^2}!$$
> 对时间 $t \in [0, T]$ 取平均并利用 Egorov 定理 (26.32)，量子期望值被直接替换为沿经典测地流 $\chi_t$ 的时间平均主象征 $\frac{1}{T}\int_0^T p_0\circ\chi_t\,dt$！当经典测地流在余切球丛 $S^*M$ 上遍历（Ergodic，由 Birkhoff 遍历定理时间平均几乎处处收敛于相空间刘维尔体积平均 $\fint_{S^*M} p_0\,d\mu_L$）时，Schnirelman、Zelditch 与 Colin de Verdière 据此证明了震惊数学物理界的**量子唯一遍历性基础定理（Quantum Ergodicity Theorem）**：密度为 $1$ 的绝大多数高频本征模 $|\phi_{k_j}(x)|^2\,dV_g$ 在空间中必然均匀铺开趋向常数体积测度，绝不可能全部蜷缩在局部区域！

![图 26.4：傅里叶积分算子（FIO）与 Egorov 定理的量子—经典辛交换图景](./img/fig_26_4.png)

*图 26.4：傅里叶积分算子（FIO）的辛几何本质与 Egorov 定理交换图。虽然单程波动演化算子 $U(t) = e^{-itH}$ 在空间中搬移奇点、跳出了拟微分算子类，但稳相条件 (26.27) 保证其程函相位生成保面积的余切丛正则辛变换 $\chi_t = \exp(t H_{h_1})$；将局部拟微分探针 $P \in \Psi^m$ 用 $U(t)$ 与 $U(t)^*$ 前后共轭夹击后，往返空间位移精确抵消，复合算子重归 $\Psi^m$ 且主象征严格等于经典哈密顿流的几何拉回 $\sigma_m(U(t)^* P U(t)) = p_m \circ \chi_t$。*

---

## 26.4 Hörmander 奇点传播定理：波动方程的粗糙毛刺精确沿着经典光线奔跑！

### 26.4.1 物理现场与几何发问：没有小参数 $\hbar$ 的真实世界里，“光线”究竟是什么？

现在，整章乃至全书最激动人心的交响高潮到来了。

让我们把镜头拉向地球深处几百公里的地幔，或者拉向一面渐变折射率声学透镜。一场海底地震突然爆发，断层错动激发出极其粗糙的非光滑弹性波/声波 $u(x, t)$，满足光滑变波速波动方程 $\Box_c u := \big(\partial_t^2 - c(x)^2 \Delta\big)u = f(x, t)$。在这个方程里：
- 既没有常系数平坦空间可供写出第 7 章 §7.2 的 Kirchhoff 球面平均公式；
- 也没有人为塞进去趋于零的普朗克常数 $\hbar \to 0$；
- 更无法全局构造单一程函相位 $S(x,t)$，因为地震波在穿过低速地幔柱或凹形界面时会反复折叠汇聚，产生无数复杂的燕尾焦散（第 3 章 §3.5）。

然而，全球地震台网每天都在极其精准地用费马最短走时光线（Snell 折射定律弯曲射线）反演地球内部结构！**在没有任何高频近似假设的纯线性偏微分方程 $\Box_c u = f$ 中，“经典光线”究竟是以什么数学实体的身份真实存在的？当一束波穿过物理空间的尖点焦散、传统几何光学振幅爆炸失效时，真实解的奇点又是如何毫发无损地穿过去的？**

Hörmander 在 1971 年给出的划时代回答简洁得令人窒息：**“光线”就是算子主象征在余切丛特征零流形上生成的双特征哈密顿积分曲线，而沿着光线奔跑的实体，正是真实解的波前集 $\operatorname{WF}(u)$！**

---

### 26.4.2 建模与几何解构：实主型算子、零双特征带与相空间焦散解耦

为了看清这一机制对所有波动、输运乃至高阶色散/三阶线性方程的普适性，设流形（或时空开区域）$\widetilde{\Omega} \subset \mathbb{R}^N$ 上的经典拟微分算子 $P \in \Psi^m(\widetilde{\Omega})$ 具有**实值** $m$ 次正齐次主象征 $p_m \in C^\infty(T^*\widetilde{\Omega} \setminus 0; \mathbb{R})$。在余切丛辛流形 $(T^*\widetilde{\Omega}, \omega = \sum_{j=1}^N d\zeta_j \wedge dz_j)$ 上（此处用 $z \in \widetilde{\Omega},\ \zeta \in \mathbb{R}^N\setminus\{0\}$ 统一记底空间或时空坐标及其对偶余向量），主象征 $p_m(z, \zeta)$ 作为哈密顿函数唯一诱导了**哈密顿向量场 $H_{p_m}$**：
$$H_{p_m} := \sum_{j=1}^N \left( \frac{\partial p_m}{\partial \zeta_j}\frac{\partial}{\partial z_j} - \frac{\partial p_m}{\partial z_j}\frac{\partial}{\partial \zeta_j} \right), \qquad \begin{cases} \dfrac{dz}{ds} = \nabla_\zeta p_m(z, \zeta), \\[6pt] \dfrac{d\zeta}{ds} = -\nabla_z p_m(z, \zeta). \end{cases} \tag{26.36}$$

沿着 (26.36) 的任意积分曲线 $\gamma(s) = (z(s), \zeta(s))$，由反对称性立即有能量（主象征值）守恒：
$$\frac{d}{ds} p_m\big(z(s), \zeta(s)\big) = \nabla_z p_m \cdot \dot{z} + \nabla_\zeta p_m \cdot \dot{\zeta} = \{ p_m, p_m \} \equiv 0!$$
因此，如果起点 $(z(0), \zeta(0))$ 落在定理 26.3 锁定的奇点避难所——**特征集 $\operatorname{Char}(P) = \{p_m(z,\zeta) = 0\}$** 之内，整条哈密顿轨道 $\gamma(s)$ 将永远贴在特征超曲面 $\{p_m = 0\}$ 内部滑行！

**定义 26.5（零双特征带与实主型算子 Real Principal Type）**
1. 哈密顿方程组 (26.36) 完全落在特征零点集 $\operatorname{Char}(P) = \{p_m(z,\zeta) = 0\}$ 内的积分曲线 $\gamma(s) = (z(s), \zeta(s))$，称为算子 $P$ 的**零双特征带（Null Bicharacteristic Strip，简称双特征曲线）**；其在底空间 $\widetilde{\Omega}$ 上的投影曲线 $s \mapsto z(s)$ 即为物理空间中的**双特征光线（Ray）**。
2. 称经典算子 $P \in \Psi^m(\widetilde{\Omega})$ 为**实主型算子（Operator of Real Principal Type）**，若其主象征 $p_m(z,\zeta)$ 为实值函数，且在特征集 $\operatorname{Char}(P)$ 上每一点处，哈密顿向量场 $H_{p_m}$ 均**不平行于余切纤维径向欧拉向量场** $\mathcal{E}_\zeta := \sum_{j=1}^N \zeta_j \frac{\partial}{\partial \zeta_j}$（等价地，$d_{z,\zeta} p_m(z,\zeta)$ 与 $\sum_{j=1}^N \zeta_j d\zeta_j$ 线性无关；对偏微分算子而言，若对每个固定的 $z$ 都有 $\nabla_\zeta p_m(z,\zeta) \neq 0$ 在 $\operatorname{Char}(P)$ 上成立，则自动满足此条件！）。

> **【几何透视：为什么必须排除“平行于径向纤维 $\zeta\cdot\partial_\zeta$”的退化？】**
> 记住波前集 $\operatorname{WF}(u)$ 天然是圆锥不变的——把余切向量拉长 $(z, \zeta) \mapsto (z, \lambda\zeta)$ 在余切球丛 $S^*\widetilde{\Omega}$ 上根本是**同一个点**！如果 $H_{p_m}$ 在某点平行于径向向量 $\zeta\cdot\partial_\zeta$，那么双特征流只在该点原地把频率向量拉长缩短，投影到余切球丛 $S^*\widetilde{\Omega}$ 上速度变为零（驻点陷阱），奇点就会卡死在原地无法传播！实主型条件恰好保证双特征流在余切球丛 $S^*\widetilde{\Omega}$ 上处处非零、永不停滞！

让我们立刻把变声速波动算子 $\Box_c = \partial_t^2 - c(x)^2\Delta = -D_t^2 + c(x)^2 \sum_{j=1}^n D_{x_j}^2$ 代入 (26.36)，亲眼见证经典光学光线的复活！
在 $(n+1)$ 维时空 $\widetilde{\Omega} = \mathbb{R}^n_x \times \mathbb{R}_t$ 上，令时空坐标为 $z = (x, t)$，对偶时空余切向量为 $\zeta = (\xi, \tau) \in (\mathbb{R}^n \times \mathbb{R}) \setminus \{0\}$（其中 $D_t = \frac{1}{i}\partial_t$）。
- **主象征（契合本书洛伦兹东海岸号差 $(-, +, \dots, +)$）**：
  $$p_2(x, t, \xi, \tau) = -\tau^2 + c(x)^2 |\xi|^2. \tag{26.37}$$
- **特征光锥流形**：$p_2 = 0$（且 $(\xi,\tau)\neq (0,0)$）迫使 $\xi \neq 0$ 且 $\tau = \mp c(x)|\xi|$，分裂为互不相交的正负两个锥叶。由于 $\partial_\tau p_2 = -2\tau = \pm 2c(x)|\xi| \neq 0$，空间时间投影速度非零，$\Box_c$ 是最完美的**实主型算子**！
- **双特征哈密顿方程**：将 (26.37) 代入 (26.36)：
  $$\frac{dt}{ds} = \frac{\partial p_2}{\partial \tau} = -2\tau, \qquad \frac{d\tau}{ds} = -\frac{\partial p_2}{\partial t} = 0, \qquad \frac{dx}{ds} = \nabla_\xi p_2 = 2 c(x)^2 \xi, \qquad \frac{d\xi}{ds} = -\nabla_x p_2 = -2 c(x)|\xi|^2 \nabla_x c(x).$$
  选取前向传播锥叶 $\tau = -c(x)|\xi|$（此时 $\frac{dt}{ds} = 2c(x)|\xi| > 0$），用真实物理时间 $t$ 消去仿射参数 $s$（即除以 $\frac{dt}{ds} = 2c(x)|\xi|$），双特征方程瞬间化为：
  $$\frac{dx}{dt} = c(x)\frac{\xi}{|\xi|}, \qquad \frac{d\xi}{dt} = -|\xi|\,\nabla_x c(x)! \tag{26.38}$$
  看哪！位置速度 $\frac{dx}{dt}$ 的模长恒等于局部声速 $c(x)$，方向平行于波法向 $\hat{\xi} = \frac{\xi}{|\xi|}$；而波法向的偏转率 $\frac{d\xi}{dt} = -|\xi|\nabla_x c(x)$ 指出**波前总是自动向低波速（高折射率）一侧弯曲折射**——这与第 3 章 §3.1 费马最短光程原理导出的光学度量 $g_{\mathrm{opt}} = c(x)^{-2} dx^2$ 测地线方程一模一样！

更重要的是，相空间视角彻底化解了**焦散悖论**！当一簇光线在物理空间汇聚相交于焦点或尖点焦散 $x_*$ 时，为什么传统几何光学失效而波前集安然无恙？因为在物理底空间 $\mathbb{R}^n_x$ 中虽然不同光线撞在了同一个位置 $x_*$，**但它们抵达 $x_*$ 时携带的入射波法向余向量 $\xi^{(1)} \neq \xi^{(2)}$ 截然不同**！在 $2n$ 维余切相空间 $T^*\mathbb{R}^n \setminus 0$ 中，常微分方程组 (26.38) 解的唯一性铁律保证了**两条不同的双特征曲线永不相交**——底空间里皱成一团的尖点焦散，在余切丛上原本就是一条平滑舒展、毫无自交的空间曲线！

![图 26.5：物理空间焦散折叠与余切相空间双特征流解耦](./img/fig_26_5.png)

*图 26.5：焦散奇点的余切相空间解耦几何（对应 Arnold–Hörmander 拉格朗日投影图景）。凹面初始波前 $\Sigma_0$ 在物理底平面 $\mathbb{R}^2$ 上汇聚交叉，形成燕尾折叠波前 $\pi(\Lambda_{t_2})$ 与尖点焦散包络（右下局部放大），导致传统单值程函方程崩溃；然而拉升至三维余切球丛 $S^*\mathbb{R}^2$（坐标 $(x_1, x_2, \theta)$）后，在自交位置 $x_*$ 汇聚的光线因携带截然不同的波法向角 $\theta^{(1)} \neq \theta^{(2)}$ 在垂直纤维方向自然错开，双特征哈密顿流 $\Lambda_t$ 全程保持光滑嵌入无自交。*

---

### 26.4.3 核心定理与透明化证明：微局部正交换子能量管与 Sharp Gårding 不等式

现在我们陈述并证明微局部分析皇冠上的宝石——Lars Hörmander 奇点传播定理。

**定理 26.5（Hörmander 实主型奇点传播定理，1971）**
设 $P \in \Psi^m(\widetilde{\Omega})$ 为 $\widetilde{\Omega}$ 上的实主型经典拟微分算子，实齐次主象征为 $p_m$。设分布 $u \in \mathcal{D}'(\widetilde{\Omega})$ 满足方程 $Pu = f$。则：
1. **特征囚禁律**：$\operatorname{WF}(u) \setminus \operatorname{WF}(f) \subset \operatorname{Char}(P) = \{p_m = 0\}$；
2. **双特征不变传播律**：设 $\gamma: [s_0, s_1] \to \operatorname{Char}(P)$ 为主象征哈密顿向量场 $H_{p_m}$ 的一段零双特征曲线弧。若源项在该段弧上微局部光滑，即 $\gamma([s_0, s_1]) \cap \operatorname{WF}(f) = \varnothing$，则光滑性与奇异性沿 $\gamma$ 同生共死：
   $$\gamma(s_0) \in \operatorname{WF}(u) \iff \gamma(s_1) \in \operatorname{WF}(u) \iff \gamma\big([s_0, s_1]\big) \subset \operatorname{WF}(u)! \tag{26.39}$$
   （对任意 Sobolev 阶 $\sigma \in \mathbb{R}$ 同样成立：若 $\gamma([s_0, s_1]) \cap \operatorname{WF}^{\sigma - m + 1}(f) = \varnothing$，则 $\gamma(s_0) \notin \operatorname{WF}^\sigma(u) \iff \gamma([s_0, s_1]) \cap \operatorname{WF}^\sigma(u) = \varnothing$。注意此处相比椭圆方程损失了 $1$ 阶导数——源项 $f \in H^{\sigma - m + 1}$ 才能保证双曲解 $u \in H^\sigma$，恰与第 7 章 Duhamel 能量估计一致！）

**【证明几何策略：把截头光锥能量法微局部化为一根“相空间单向吸管”！】**
为什么一个没有显式基本解的变系数算子，能沿着单根双特征曲线 $\gamma([s_0, s_1])$ 锁定奇点？让我们逆向思考：证明“奇点从 $\gamma(s_1)$ 传向 $\gamma(s_0)$”，逻辑上完全等价于证明**“微局部光滑性从入口 $\gamma(s_0)$ 传向出口 $\gamma(s_1)$”**！
回想第 7 章 §7.4 我们如何在物理空间证明波动能量守恒：用时间导数乘子 $\partial_t u$ 与 $\Box u$ 作内积，分部积分变成散度。在微局部分析中，我们把粗糙的全空间乘子升级为一根**紧套在双特征曲线弧 $\gamma([s_0, s_1])$ 外面的极细圆锥管道自伴拟微分探针 $A = A^* \in \Psi^{2\sigma - m + 1}$**！
请看精妙绝伦的阶数与符号闭合设计：
1. **交换子算子阶数天平**：考察二次型虚部恒等式 $2\operatorname{Im}\langle Pu, Au\rangle_{L^2} = \left\langle \frac{1}{i}(A P - P^* A)u, u\right\rangle$。因为主象征 $p_m$ 是实函数，将 $P$ 拆为自伴主部 $P_{\mathrm{re}} = \frac{1}{2}(P + P^*) \in \Psi^m$（主象征仍为 $p_m$）与反自伴次部 $i P_{\mathrm{im}} = \frac{1}{2}(P - P^*)$（由定理 26.2(2)，$P_{\mathrm{im}} \in \Psi^{m-1}$ 自动降一阶，具有实主象征 $q_{m-1}$！）。于是：
   $$C := \frac{1}{i}(P^* A - A P) = -\frac{1}{i}[A, P_{\mathrm{re}}] - (P_{\mathrm{im}} A + A P_{\mathrm{im}}) \in \Psi^{2\sigma}! \tag{26.40}$$
   由定理 26.2(3) 泊松括号公式，$\sigma_{2\sigma}\big(-\frac{1}{i}[A, P_{\mathrm{re}}]\big) = - \frac{1}{i}\cdot\frac{1}{i}\{a, p_m\} = +\{a, p_m\} = -H_{p_m} a$！因此 $2\sigma$ 阶自伴算子 $C$ 的实主象征恰为：
   $$\sigma_{2\sigma}(C) = -H_{p_m} a - 2 q_{m-1} a! \tag{26.41}$$
2. **管道截止斜率的单向阀门设计**：我们在管道内令 $a = b^2 \ge 0$（$b \in S^{\sigma - (m-1)/2}$），并沿着流参数 $s$ 乘上指数衰减权重 $e^{-2\lambda s}$（选取足够大的 $\lambda > 0$，使 $-H_{p_m}(e^{-2\lambda s}) = +2\lambda |\zeta|^{m-1} e^{-2\lambda s}$ 一举吞没讨厌的低阶项 $-2 q_{m-1}$！）。但管道两头必须平滑截断为零啊！截断函数的导数 $-H_{p_m}(\chi_0^2)$ 在哪里为正、在哪里为负？
   - 在**未知光滑性的出口端 $s \approx s_1$**：截断函数 $\chi_0(s)$ 从 $1$ 单调**下降**到 $0$，导数 $(\chi_0^2)' \le 0$，添上负号后 $-\chi_0'(s) \ge 0$ **符号为正**！它非但不捣乱，反而免费赠送正能量，因此我们在出口 $s_1$ 处不需要对 $u$ 作任何先验假设！
   - 在**已知光滑性的入口端 $s \approx s_0$**：截断函数 $\chi_0(s)$ 从 $0$ 单调**爬升**到 $1$，导数 $-\chi_0'(s) \le 0$ **符号为负**（破坏正性）——但妙就妙在，这一小段爬坡区被我们精准安放在**已知 $u \in H^\sigma$ 的光滑入口邻域**内，负项直接移到不等式右边变成已知有限常数！
3. **Sharp Gårding 正性转化与半阶自举阶梯**：当主象征在管道主体严格为正时，调用微局部分析著名的 **Sharp Gårding 不等式**（象征非负 $\sigma_{2\sigma}(M) \ge 0 \implies \operatorname{Re}\langle Mu, u\rangle \ge -C\|u\|_{H^{\sigma - 1/2}}^2$，余项比主项低半阶！），只要归纳假设 $u$ 在管道内已有 $H^{\sigma - 1/2}$ 正则性，就能一次推进爬升 **$1/2$ 阶导数**至 $H^\sigma$！从紧支分布固有的某个负阶 $H^{-N_0}$ 出发，每次向前跨半阶，有限步迭代便直抵无穷阶光滑 $C^\infty$！

**证明核心步骤**：
步骤 1（降阶归纳与流箱拉直）：性质 (1) 已由定理 26.3 保证。为证性质 (2)，将长弧 $[s_0, s_1]$ 细分为有限段小弧，不妨设弧段足够短且重参数化归一化向量场 $\widetilde{H} := |\zeta|^{-(m-1)} H_{p_m}$（它是 $0$ 次齐次向量场，在余切球丛 $S^*\widetilde{\Omega}$ 上处处非零）。由实主型条件与常微分方程流箱拉直定理（或在余切球丛上取横截超曲面坐标），在 $\gamma([s_0, s_1])$ 的一个小锥管邻域 $\mathcal{V}$ 内，引入齐次局部相空间坐标 $(s, w, \rho)$（其中 $s \in [s_0 - 2\delta, s_1 + 2\delta]$ 为沿流参数，$w \in \mathbb{R}^{2N-2}$ 为横截于双特征流与径向的 $0$ 次齐次横截坐标，满足 $\gamma$ 对应 $w = 0$，而 $\rho = |\zeta| \ge 1$ 为径向频率模长），使得在此坐标下方向导数简化为 $\widetilde{H} = \frac{\partial}{\partial s}$，即 $H_{p_m} = \rho^{m-1}\frac{\partial}{\partial s}$！

步骤 2（归纳推进设定）：由于在局部紧集上任何分布 $u$ 都属于某个负阶 Sobolev 空间 $H^{\sigma_0}_{\mathrm{loc}}$，我们只需证明如下**半阶正则性传播引理**：
> 设对某个实数 $\sigma \in \mathbb{R}$，已知：(i) 在稍大锥管 $\mathcal{V}$ 上 $\mathcal{V} \cap \operatorname{WF}^{\sigma - 1/2}(u) = \varnothing$ 且 $\mathcal{V} \cap \operatorname{WF}^{\sigma - m + 1}(f) = \varnothing$；(ii) 在入口点处 $\gamma(s_0) \notin \operatorname{WF}^\sigma(u)$。则在整条弧段上必有 $\gamma([s_0, s_1]) \cap \operatorname{WF}^\sigma(u) = \varnothing$！（反向传播只需将 $s$ 换为 $-s$，完全对称。）

步骤 3（单向管道象征与 $\varepsilon$-正则化设计）：因为 $\gamma(s_0) \notin \operatorname{WF}^\sigma(u)$，存在充分小的 $\delta > 0$ 与横截半径 $r_0 > 0$，使得在入口圆盘区 $\{ |s - s_0| \le 2\delta,\ |w| \le 2r_0 \}$ 上 $u$ 已经微局部属于 $H^\sigma$。我们精心构造光滑截断函数：
- **横截管道壁截断 $\chi_\perp(w) \in C_c^\infty(|w| < 2r_0)$**：非负，在 $|w| \le r_0$ 上恒为 $1$；注意因为 $\widetilde{H} = \partial_s$，而 $\chi_\perp(w)$ 不依赖流向坐标 $s$，**沿流导数恒等于零**：$H_{p_m}\big(\chi_\perp(w)\big) \equiv 0$！（奇点不会从管道侧壁泄漏！）
- **流向单向阀门截断 $\chi_0(s) \in C_c^\infty(s_0 - 2\delta, s_1 + 2\delta)$**：非负，在入口爬坡段 $[s_0 - 2\delta, s_0 - \delta]$ 上从 $0$ 光滑递增到 $1$，在主干段 $[s_0 - \delta, s_1 + \delta]$ 上恒等于 $1$，而在出口缓降段 $[s_1 + \delta, s_1 + 2\delta]$ 上从 $1$ **单调递减**到 $0$（故在 $s \ge s_0 - \delta$ 的一切点处，皆有 $\chi'_0(s) \le 0$！）。
- **高频圆锥开关 $\psi_0(\rho)$**：在 $\rho \le 1$ 处为 $0$，$\rho \ge 2$ 处为 $1$。

为了严防先验积分发散（因为我们事先只知道管道内 $u \in H^{\sigma - 1/2}$，尚不知 $u \in H^\sigma$！），对任意小参数 $\varepsilon \in (0, 1]$，引入高频阻尼因子 $(1 + \varepsilon\rho^2)^{-1/2}$，定义正则化探针平方根象征：
$$b_\varepsilon(s, w, \rho) := (1 + \varepsilon \rho^2)^{-1/2}\, \rho^{\sigma - \frac{m-1}{2}}\, e^{-\lambda s}\, \chi_0(s)\,\chi_\perp(w)\,\psi_0(\rho). \tag{26.42}$$
对每个固定的 $\varepsilon > 0$，$b_\varepsilon \in S^{\sigma - 1 - \frac{m-1}{2}}$ 比目标阶低了整整 $1$ 阶（而对 $\varepsilon \in (0,1]$ 在 $S^{\sigma - \frac{m-1}{2}}$ 中一致有界！）。令 $a_\varepsilon := b_\varepsilon^2$，选取自伴拟微分算子 $A_\varepsilon = A_\varepsilon^* = \operatorname{Op}(a_\varepsilon)$（固定 $\varepsilon > 0$ 时属于 $\Psi^{2\sigma - m - 1}$，在 $\Psi^{2\sigma - m + 1}$ 中关于 $\varepsilon$ 一致有界）。

步骤 4（正交换子估计与取极限 $\varepsilon \downarrow 0$）：利用 $H_{p_m}(\rho) = O(\rho^m)$ 及 $H_{p_m}(s) = \rho^{m-1}$，计算算子 $C_\varepsilon := \frac{1}{i}(P^* A_\varepsilon - A_\varepsilon P)$ 的主象征（在 $\rho \ge 2$ 上一致关于 $\varepsilon \in (0,1]$）：
注意到 $\frac{\partial}{\partial s}\big((1 + \varepsilon\rho^2)^{-1} \rho^{2\sigma - m + 1} e^{-2\lambda s}\big)$ 中指数项给出 $-2\lambda$，而 $\rho$ 沿双特征流的变化率 $|H_{p_m}(\rho)| \le C_1 \rho^m$ 给出的对数导数按 $\frac{2\varepsilon\rho^2}{1+\varepsilon\rho^2} \in [0, 2]$ 一致有界！因此存在与 $\varepsilon \in (0,1]$ **完全无关**的常数 $C_* > 0$，只需一次性取定充分大的衰减率 $\lambda > C_* + \sup_{\mathcal{V}} |q_{m-1}(z,\zeta)|/\rho^{m-1} + 1$，就能在 $s \ge s_0 - \delta$（此处 $-\frac{d}{ds}(\chi_0^2) \ge 0$！）上确保严格一致正下界：
$$\sigma_{2\sigma}(C_\varepsilon) = -H_{p_m}(b_\varepsilon^2) - 2 q_{m-1} b_\varepsilon^2 \ge 2 m_\varepsilon^2 - e_\varepsilon^2, \tag{26.43}$$
其中主目标探测象征 $m_\varepsilon := \rho^{\frac{m-1}{2}} b_\varepsilon$（当 $\varepsilon \downarrow 0$ 时单调趋向 $\rho^\sigma e^{-\lambda s}\chi_0(s)\chi_\perp(w)\psi_0(\rho) \in S^\sigma$，在 $\gamma([s_0, s_1])$ 邻域严格椭圆！），而唯一的负误差象征 $e_\varepsilon^2$ 仅源于入口爬坡段 $\chi'_0(s) > 0$，其支集**严格锁死在已知 $u \in H^\sigma$ 的入口盒 $\{s \in [s_0 - 2\delta, s_0 - \delta],\ |w| \le 2r_0\}$ 内部**！

对非负主象征 $\sigma_{2\sigma}(C_\varepsilon) - 2 m_\varepsilon^2 + e_\varepsilon^2 \ge 0$ 应用关于 $\varepsilon$ 一致的 **Sharp Gårding 不等式**，记 $M_\varepsilon = \operatorname{Op}(m_\varepsilon),\ E_\varepsilon = \operatorname{Op}(e_\varepsilon)$（以及包裹 $\mathcal{V}$ 的固定截断算子 $Q_0 \in \Psi^0$）：
$$2\| M_\varepsilon u \|_{L^2}^2 \le \langle C_\varepsilon u, u \rangle_{L^2} + \| E_\varepsilon u \|_{L^2}^2 + C_2 \| Q_0 u \|_{H^{\sigma - 1/2}}^2 + C_2 \| u \|_{H^{-N_0}}^2.$$
再利用恒等式 $\langle C_\varepsilon u, u \rangle = -2\operatorname{Im}\langle f, A_\varepsilon u \rangle$，将 $A_\varepsilon$ 拆写为阶数对称配对（注意 $m_\varepsilon$ 阶数为 $\sigma$，而 $a_\varepsilon = \rho^{-(m-1)} m_\varepsilon^2$ 阶数为 $2\sigma - m + 1$，用 $\langle D \rangle^{\sigma - m + 1} f$ 与 $\langle D \rangle^{-(\sigma - m + 1)} A_\varepsilon u \approx M_\varepsilon u$ 作带小常数 $\frac{1}{2}$ 的 Cauchy–Schwarz 不等式吸收一半 $\|M_\varepsilon u\|_{L^2}^2$！），整理即得与 $\varepsilon \in (0,1]$ 完全无关的一致先验估计：
$$\| M_\varepsilon u \|_{L^2}^2 \le C\Big( \| Q_{\mathrm{in}} u \|_{H^\sigma}^2 + \| Q_0 f \|_{H^{\sigma - m + 1}}^2 + \| Q_0 u \|_{H^{\sigma - 1/2}}^2 + \| u \|_{H^{-N_0}}^2 \Big) < \infty! \tag{26.44}$$
这里右端四项——入口已知 $H^\sigma$ 范数、管道内已知源项 $H^{\sigma - m + 1}$ 范数、归纳假设 $H^{\sigma - 1/2}$ 范数与分布背景范数——**全部是与 $\varepsilon$ 无关的有限常数**！令 $\varepsilon \downarrow 0$，由单调收敛定理 / Fatou 引理立知极限算子 $\|M_0 u\|_{L^2} < \infty$。因为 $M_0 \in \Psi^\sigma$ 在整条弧段 $\gamma([s_0, s_1])$ 上微局部椭圆，故 $\gamma([s_0, s_1]) \cap \operatorname{WF}^\sigma(u) = \varnothing$！归纳自举完成，定理 26.5 彻底获证！$\blacksquare$

![图 26.6：微局部正交换子能量管——沿双特征光线单向递推光滑性的探针几何](./img/fig_26_6.png)

*图 26.6：Hörmander 奇点传播定理（定理 26.5）的微局部正交换子单向能量管机制。(a) 在拉直双特征流箱坐标 $(s, w)$ 下，探针象征紧支于围绕零双特征弧段 $\gamma([s_0, s_1])$ 的横截绝缘细管（$H_{p_m}\chi_\perp(w) \equiv 0$，侧壁零泄漏）；(b) 流向指数衰减权重 $e^{-\lambda(s-s_0)}$ 配合单向阀门截断 $\chi_0(s)$，使交换子主象征流向导数项在主干段与未知光滑性的出口端 $(s \approx s_1)$ 全程严格非负（蓝色正能量区与出口正峰），而唯一的负导数惩罚项 $-e_\varepsilon^2 \le 0$ 被精准锁入已知 $H^\sigma$ 光滑的绿色入口区内，配合 Sharp Gårding 不等式完成每次 $+1/2$ 阶导数的自举传播。*

**【定理假设失效时的震撼反例：当主象征变成复数会发生什么？】**
定理 26.5 要求主象征 $p_m$ 必须是**实函数**！如果去掉“实值”这一条假设，令 $p_m = \operatorname{Re} p_m + i \operatorname{Im} p_m$ 为复值函数，刚才的正交换子证明会在哪里崩塌？
看公式 (26.40)：当 $\operatorname{Im} p_m \neq 0$ 时，反自伴部 $P_{\mathrm{im}}$ 不再是降一阶的 $\Psi^{m-1}$，而是与主部平起平坐的 $m$ 阶算子 $\Psi^m$！此时对自身作交换子 $[P^*, P]$，其 $2m-1$ 阶主象征不再为零，而是跳出**复实虚泊松括号** $\sigma_{2m-1}([P^*, P]) = \frac{1}{i}\{\overline{p_m}, p_m\} = 2\{\operatorname{Re} p_m, \operatorname{Im} p_m\}$！
- **反例一（Mizohata 算子）**：在 $\mathbb{R}^2$ 上考察 $P = \partial_{x_1} + i x_1 \partial_{x_2} = i\big(D_{x_1} + i x_1 D_{x_2}\big)$，其复主象征为 $p_1 = i\xi_1 - x_1\xi_2$。在特征线 $\{x_1 = 0, \xi_1 = 0, \xi_2 \neq 0\}$ 上，$\{\operatorname{Re} p_1, \operatorname{Im} p_1\} = \{-x_1\xi_2, \xi_1\} = -\xi_2$ 随 $\xi_2 \gtrless 0$ 变号！结果它既不传播奇点，也不全局光滑，而是在半个频率方向次椭圆光滑、另半个方向连局部解都不存在！
- **反例二（Hans Lewy 无解方程的微局部真身）**：回看第 4 章 §4.5 震撼数学界的 Hans Lewy 算子 $L = \partial_{x_1} + i\partial_{x_2} - 2i(x_1 + i x_2)\partial_{x_3}$！它的复主象征在特征集上处处违反 **Hörmander 主型可解性括号条件**（即在 $p_m = 0$ 上 $\{\operatorname{Re} p_m, \operatorname{Im} p_m\} \neq 0$ 且号差锁死），直接摧毁了伴随先验能量估计，导致存在无穷多光滑源项 $f \in C^\infty(\mathbb{R}^3)$ 在任何开集上都找不到广义函数解！微局部分析一举把椭圆光滑性、双曲光线传播、次椭圆磨光（Hörmander 平方和定理）与 Hans Lewy 局部不可解性，全部统一在余切丛主象征的辛泊松括号几何之下！

---

### 26.4.4 闭环解密：医用有限角度 X 射线 CT 重建为何会让肿瘤边缘“隐形”？

现在，让我们带着全套波前集、拟微分算子与奇点传播武器重返 §26.1.1 开篇的医院放射科，彻底解开有限角度 X 射线 CT 断层扫描中“部分肿瘤边缘清晰如刀刻、部分边缘凭空蒸发”的千古谜团（微局部层析成像 **Quinto 可见性定理**）。

在二维横截面 $\mathbb{R}^2$ 上，一束沿法向量 $\omega = (\cos\varphi, \sin\varphi) \in S^1$ 垂直方向（即沿着直线 $L_{\omega, p} = \{x \in \mathbb{R}^2 : x\cdot\omega = p\}$）穿透人体的细 X 射线，测量到组织衰减率分布 $u(x)$ 的线积分——这就是著名的**二维 Radon 变换**：
$$(\mathcal{R} u)(\omega, p) := \int_{x\cdot\omega = p} u(x)\,dS(x) \qquad (\omega \in S^1,\ p \in \mathbb{R}), \tag{26.45}$$
其形式 $L^2$ 伴随算子是将各方向投影沿原射线均匀涂抹回平面的**反投影算子（Backprojection）** $(\mathcal{R}^* g)(x) = \int_{S^1} g(\omega, x\cdot\omega)\,d\omega$。

对 Radon 变换关于偏移变量 $p \in \mathbb{R}$ 作一维傅里叶变换，利用富比尼定理合并积分，一行即得医学成像的基石——**傅里叶中心切片定理（Fourier Slice Theorem）**：
$$\mathcal{F}_{p \to \sigma}\big(\mathcal{R} u(\omega, \cdot)\big)(\sigma) = \int_{-\infty}^{+\infty} e^{-i p\sigma}\left(\int_{x\cdot\omega = p} u(x)\,dS(x)\right)dp = \int_{\mathbb{R}^2} e^{-i x\cdot(\sigma\omega)} u(x)\,dx = \hat{u}(\sigma\omega)! \tag{26.46}$$
**物理翻译**：沿方向垂直于 $\omega$ 的平行 X 射线簇做一次扫描，在频率空间中恰好且仅仅测量到了原图像傅里叶变换 $\hat{u}(\xi)$ 在过原点直线 $\mathbb{R}\omega$ 上的切片数据！

将一维逆傅里叶变换代入反投影，并在一维变量 $p$ 上预先作用高通斜坡滤波器 $\frac{1}{4\pi}|D_p|$（抵消极坐标面积微元 $d\xi = |\sigma|\,d\sigma\,d\omega$ 中的低频堆积因子 $|\xi|^{-1}$）。若我们在扫描仪受限角度集合 $\Theta_{\mathrm{scan}} \subset S^1$（不妨设为对称扇区 $\Theta_{\mathrm{scan}} = -\Theta_{\mathrm{scan}}$）上乘以角度权重函数 $w(\omega) = w(-\omega)$，构造临床标准的**有限角度滤波反投影算子（Filtered Backprojection, FBP）** $L_w u := \frac{1}{4\pi} \mathcal{R}^* \big(w(\omega) |D_p| \mathcal{R} u\big)$，代入 (26.46) 并作极坐标变换 $\xi = \sigma\omega\ (\sigma > 0,\ d\xi = \sigma\,d\sigma\,d\omega)$，算子 $L_w$ 的真面目豁然呈现：
$$(L_w u)(x) = \frac{1}{4\pi}\int_{S^1} w(\omega)\left(\frac{1}{2\pi}\int_{-\infty}^{+\infty} e^{i(x\cdot\omega)\sigma} |\sigma|\,\hat{u}(\sigma\omega)\,d\sigma\right)d\omega = \frac{1}{(2\pi)^2}\int_{\mathbb{R}^2} e^{i x\cdot\xi} w\!\left(\frac{\xi}{|\xi|}\right)\hat{u}(\xi)\,d\xi! \tag{26.47}$$

请屏住呼吸凝视公式 (26.47)！在切除零频光滑邻域 $(1 - \chi_0(\xi))$ 后，**有限角度 CT 滤波反投影重建算子 $L_w$ 根本就是一个主象征等于 $w(\xi/|\xi|)$ 的 $0$ 阶拟微分算子**！结合 §26.1 的余法丛定理 26.1（病变区域 $u = \mathbf{1}_D$ 的波前集为 $\operatorname{WF}(\mathbf{1}_D) = \{(x, \lambda\boldsymbol{\nu}(x)) : x \in \partial D,\ \lambda \neq 0\}$，其中 $\boldsymbol{\nu}(x)$ 为边界单位外法向）与 §26.2 的椭圆微局部正则性定理 26.3，临床 CT 图像的三大奇观在三秒钟内水落石出：

1. **全角度完备重建（$\Theta_{\mathrm{scan}} = S^1,\ w \equiv 1$）**：主象征恒为 $1$，$L_w = I$ 全局椭圆，所有方向外法线均被覆盖，$\operatorname{WF}(L_w \mathbf{1}_D) = \operatorname{WF}(\mathbf{1}_D)$，整条闭合肿瘤边界 $360^\circ$ 纤毫毕现。
2. **受限角度平滑截断（$w \in C^\infty(S^1)$ 支集限于 $\Theta_{\mathrm{scan}}$）——“可见边缘” vs “隐形边缘”**：
   - **切向射线锁定的可见弧段**：若边界点 $x_0 \in \partial D$ 处的单位外法向 $\boldsymbol{\nu}(x_0) \in \{\omega : w(\omega) \neq 0\}$——几何上这意味着**至少有一束扫描 X 射线 $x\cdot\boldsymbol{\nu}(x_0) = p$ 恰好与肿瘤边界 $\partial D$ 在 $x_0$ 点相切擦过**！此时 $L_w$ 在波前点 $(x_0, \pm\boldsymbol{\nu}(x_0))$ 处主象征非零（**微局部椭圆**！），由定理 26.3，阶跃奇点被 $100\%$ 忠实保留，边缘锋利如初！
   - **无切向射线覆盖的隐形弧段**：若边界点 $x_1 \in \partial D$ 处的单位外法向 $\boldsymbol{\nu}(x_1) \notin \operatorname{supp}(w)$——所有扫描 X 射线都横穿该弧段，没有任何一束射线与之相切！此时在法向锥邻域内象征 $w(\xi/|\xi|) \equiv 0$（杀死了 $u$ 唯一的奇异方向 $(x_1, \pm\boldsymbol{\nu}(x_1))$），而在其余切向扇区内原本就有 $(x_1, \xi) \notin \operatorname{WF}(\mathbf{1}_D)$！结果在 $x_1$ 上方的整条余切纤维上，$\operatorname{WF}(L_w \mathbf{1}_D) \cap T^*_{x_1}\mathbb{R}^2 = \varnothing$！由命题 26.1(3) 的投影还原公式 (26.4)，$x_1 \notin \operatorname{sing\ supp}(L_w \mathbf{1}_D)$——**重建图像 $L_w \mathbf{1}_D$ 在真实肿瘤边界点 $x_1$ 处竟然变成了 $C^\infty$ 无穷阶光滑函数，原本锐利的阶跃边界在医生眼前彻底消失（隐形）了！**
3. **硬截断引发的切向放射条纹伪影（Streak Artifacts）**：如果在工程实现中直接采用不连续方波窗口 $w(\omega) = \mathbf{1}_{\Theta_{\mathrm{scan}}}(\omega)$，那么在扇区截止边界角 $\omega_\pm \in \partial\Theta_{\mathrm{scan}}$ 处，$w(\xi/|\xi|)$ 关于频率方向发生阶跃跳变，不再属于光滑象征空间 $S^0$！当病变边界上某点 $x_*$ 满足 $\boldsymbol{\nu}(x_*) = \pm\omega_\pm$ 时，频率空间的扇区硬棱角对偶到物理空间，沿着极限切线 $\{ (x - x_*)\cdot\omega_\pm = 0 \}$ 向整个画面发射出长长的直线**条纹伪影（Streak Artifacts）**！

> **【物理洞察：为什么现代 AI / 压缩感知 CT 先验能修复隐形边缘？】**
> 既然线性反投影 $L_w$ 在未扫描法向扇区内丢失了高频微局部信息，为什么现代全变分（Total Variation, TV）正则化或本书第 32 章的扩散生成模型能部分找回隐形边缘？因为线性算子无法跨频率扇区搬运信息，而“真实器官是分片常数特征函数 $\mathbf{1}_D$”或自然医学图像流形先验施加了强烈的**非线性跨频段耦合约束**——已知可见弧段的曲率延伸与低频质量积分，强行在缺失锥扇区内插补出相容的余法丛波前集！微局部分析精确指明了哪些信息是由物理测量直接锁死的（稳定适定），哪些信息必须靠非线性先验去推断（病态外推）。

---

### 26.4.5 计算实验室：方向 Gabor 相空间波前集探针与有限角 CT 伪影解析

在离散科学计算中，网格分辨率有限（Nyquist 截止频率 $|\xi|_{\max} = \pi / \Delta x$），我们显然不能直接令 $|\xi| \to \infty$ 去检验定义 26.1。如何在有限网格上造出一台高对比度的**数值波前集显微镜**（对应本章计算交付物 `sec26_04_wavefront_set_ct_and_bicharacteristics.py`）？

答案来自半经典微局部分析的 **FBI 变换 / 方向连续 Gabor 波包探针（Directional Gabor / Wave-Packet Transform）**！选定半经典小尺度参数 $\hbar > 0$（匹配网格步长，使得空间高斯窗宽 $\sigma_x = \sqrt{\hbar}$ 跨越若干网格点，而中心探测波数 $|\xi_0| = k_0 / \hbar$ 处于网格高频无色散区），对二维待测波场 $u(x)$ 定义相空间三维切片能量密度 $(x_0, \theta) \in \Omega \times [0, 2\pi)$：
$$\mathcal{G}_\hbar u(x_0, \theta) := \hbar^{-1} \int_{\mathbb{R}^2} u(x)\, e^{-\frac{|x - x_0|^2}{2\hbar}}\, e^{-i \frac{k_0}{\hbar} \mathbf{e}_\theta \cdot (x - x_0)}\,dx, \qquad \mathbf{e}_\theta := (\cos\theta, \sin\theta). \tag{26.48}$$

**保结构多尺度数值原理**：
1. **海森堡相空间最优定域性**：探针核 $g_{\hbar, x_0, \theta}(x)$ 在空间中集中在以 $x_0$ 为心、半径 $O(\sqrt{\hbar})$ 的圆斑内，在频率空间中集中在以 $\xi = \frac{k_0}{\hbar}\mathbf{e}_\theta$ 为心、张角 $\Delta\theta \sim \frac{\sqrt{\hbar}/\hbar}{k_0/\hbar} = \frac{\sqrt{\hbar}}{k_0} \ll 1$ 的窄圆锥内！
2. **微局部指数/幂律分水岭**：若 $(x_0, \mathbf{e}_\theta) \notin \operatorname{WF}(u)$，当 $\hbar \downarrow 0$ 时 $|\mathcal{G}_\hbar u(x_0, \theta)| = O(\hbar^\infty)$ 急速归零（实解析处甚至呈高斯指数衰减 $O(e^{-c/\hbar})$！）；反之，若 $(x_0, \mathbf{e}_\theta) \in \operatorname{WF}(u)$（如跨越跳变波前或脉冲），$|\mathcal{G}_\hbar u(x_0, \theta)| \asymp \hbar^{\beta}$ 呈现刺眼的高亮峰团！利用卷积定理 $\mathcal{G}_\hbar u(\cdot, \theta) = \mathcal{F}^{-1}\big[\hat{u}(\xi)\,\widehat{\phi_\hbar}(\xi - \frac{k_0}{\hbar}\mathbf{e}_\theta)\big]$，对每个探测角 $\theta$ 仅需一次二维快速傅里叶逆变换（IFFT），即可在毫秒级时间内拍出全场波前集切片！

下面给出精炼自包含的核心算法代码片段，涵盖：（A）非均匀高斯声学透镜 $c(x) = 1 - \alpha e^{-|x - x_c|^2/R^2}$ 中双特征哈密顿光线追踪与方向 Gabor 波前集相空间检测；（B）有限角度 CT 滤波反投影 $L_w$ 的可见/隐形边缘与条纹伪影精确复现。

```python
import numpy as np
from scipy.integrate import solve_ivp

def trace_bicharacteristics(theta0_arr, x_init, t_span, alpha=0.42, R=0.35, xc=(0.0, 0.0)):
    """求解变波速声学透镜 c(x) = 1 - alpha*exp(-|x-xc|^2/R^2) 的双特征哈密顿方程 (26.38)"""
    def sound_speed_and_grad(x1, x2):
        r2 = (x1 - xc[0])**2 + (x2 - xc[1])**2
        earg = np.exp(-r2 / R**2)
        c_val = 1.0 - alpha * earg
        dc_dx1 = alpha * (2.0 * (x1 - xc[0]) / R**2) * earg
        dc_dx2 = alpha * (2.0 * (x2 - xc[1]) / R**2) * earg
        return c_val, dc_dx1, dc_dx2

    rays = []
    for th0 in theta0_arr:
        y0 = [x_init[0], x_init[1], np.cos(th0), np.sin(th0)]  # (x1, x2, xi1, xi2), |xi(0)|=1
        def rhs(t, y):
            x1, x2, xi1, xi2 = y
            norm_xi = np.hypot(xi1, xi2)
            c_val, cx1, cx2 = sound_speed_and_grad(x1, x2)
            return [c_val * xi1 / norm_xi, c_val * xi2 / norm_xi,
                    -norm_xi * cx1, -norm_xi * cx2]
        sol = solve_ivp(rhs, t_span, y0, t_eval=np.linspace(t_span[0], t_span[1], 200), rtol=1e-9)
        rays.append(sol)
    return rays

def gabor_wavefront_probe(u_field, L_box, thetas, hbar=0.004, k0=1.2):
    """利用傅里叶域高斯窄锥滤波快速计算全场方向 Gabor 相空间波前集能量 |G_hbar u(x, theta)|^2"""
    N = u_field.shape[0]
    freqs = 2.0 * np.pi * np.fft.fftfreq(N, d=L_box / N)
    XI1, XI2 = np.meshgrid(freqs, freqs, indexing='xy')
    u_hat = np.fft.fft2(u_field)
    wf_cube = np.empty((len(thetas), N, N), dtype=np.float64)

    for idx, th in enumerate(thetas):
        xi0_1, xi0_2 = (k0 / hbar) * np.cos(th), (k0 / hbar) * np.sin(th)
        # 相空间高斯窗在频率域恰为以 (xi0_1, xi0_2) 为中心、标准差 1/sqrt(hbar) 的高斯锥核
        gauss_cone = 2.0 * np.pi * np.exp(-0.5 * hbar * ((XI1 - xi0_1)**2 + (XI2 - xi0_2)**2))
        wf_slice = np.fft.ifft2(u_hat * gauss_cone)
        wf_cube[idx] = np.abs(wf_slice)**2
    return wf_cube  # 形状: (N_theta, N_y, N_x)，峰值亮团精确锁定 WF(u) 在 S^*Omega 上的坐标

def limited_angle_ct_fbp(u_phantom, L_box, theta_max_deg=55.0, smooth_taper_deg=12.0):
    """微局部有限角度 CT 滤波反投影算子 L_w (公式 26.47)：对比平滑截断隐形边缘与硬截断条纹伪影"""
    N = u_phantom.shape[0]
    freqs = 2.0 * np.pi * np.fft.fftfreq(N, d=L_box / N)
    XI1, XI2 = np.meshgrid(freqs, freqs, indexing='xy')
    ang = np.arctan2(XI2, XI1)  # 频率余切角 (-pi, pi]
    # 折叠至 [-pi/2, pi/2] 实现对径对称 w(omega) = w(-omega)
    folded_ang = np.abs(((ang + 0.5 * np.pi) % np.pi) - 0.5 * np.pi)
    th_max = np.deg2rad(theta_max_deg)

    if smooth_taper_deg <= 0.0:
        w_symbol = (folded_ang <= th_max).astype(np.float64)  # 硬截断：激发切向条纹伪影
    else:
        taper = np.deg2rad(smooth_taper_deg)
        s = np.clip((th_max - folded_ang) / taper, 0.0, 1.0)
        w_symbol = 0.5 - 0.5 * np.cos(np.pi * s)              # C^1/C^infty 型软截断：纯隐形无远场条纹
    w_symbol[0, 0] = 1.0                                      # 保留零频均值
    return np.real(np.fft.ifft2(np.fft.fft2(u_phantom) * w_symbol))
```

在这段不到 55 行的算法中，数学理论与数值现象呈现出震撼人心的严丝合缝：
1. 在 `gabor_wavefront_probe` 对透镜聚焦声波场 $u(x, t)$ 的扫描中，当初始球面脉冲波前穿过高斯低速声学透镜中心后，物理空间波前从圆弧翻折成带一对尖点焦散的**燕尾波前（Swallowtail）**；尽管在尖点处三条波前叠在一起，相空间立方体 `wf_cube[theta, y, x]` 中的亮团却在三维余切球丛 $(x_1, x_2, \theta)$ 里清晰分离为不自交的光滑细管，与 `trace_bicharacteristics` 独立积分出的经典哈密顿光线点对点精确重合！
2. 在 `limited_angle_ct_fbp` 中，当扫描法向角限制在 $|\theta| \le 55^\circ$ 时，圆形或椭圆形病灶左右两侧（外法向接近 $0^\circ$，有竖直扫描 X 射线与之相切）的跳变边缘锋利如刀，而上下顶部与底部（外法向接近 $\pm 90^\circ$，落入象征零区 $w(\xi/|\xi|) = 0$）的边界彻底模糊融化在背景之中；若将 `smooth_taper_deg` 设为 `0.0`（硬截断），在病灶四个 $\pm 55^\circ$ 切点处立刻迸发出贯穿整幅图像的 X 形切线伪影！

![图 26.7：非均匀声学透镜中的波前集演化数值实验——Gabor 相空间探针亮团与哈密顿双特征轨迹的精确重合](./img/fig_26_7.png)

*图 26.7：非均匀高斯声学透镜中的波前集传播与焦散解耦数值实验。(a)–(b) 二维波动方程直接数值模拟声压场 $u(x, t)$ 从焦点前折射凹陷态（$t_1 = 0.85$）到穿过焦点形成燕尾波前与双尖点焦散（$t_2 = 1.65$）的演化过程，金色曲线为独立积分的双特征哈密顿光线；(c)–(d) 方向连续 Gabor 相空间探针提取的三维余切球丛 $(x_1, x_2, \theta)$ 波前集亮团与红色理论双特征轨迹高度重合，并在 $t_2 = 1.65$ 处将物理自交焦散解耦为三维相空间中的光滑无交空间曲线。*

![图 26.8：有限角度医用 X 射线 CT 重建的微局部可见性实验——切向边缘完好保留、未覆盖法向边缘“隐形”与条纹伪影](./img/fig_26_8.png)

*图 26.8：有限角度 X 射线 CT 断层重建（$|\theta| \le 55^\circ$）的微局部可见性与伪影机制实验。(a) 分片常数医学体模 $u(x)$ 及受限扫描射线扇区，绿色标出与扫描射线相切的可见边缘外法向 $\boldsymbol{\nu}(x_0) \in \Theta_{\mathrm{scan}}$，红色标出无切向射线覆盖的隐形边缘外法向 $\boldsymbol{\nu}(x_1) \notin \Theta_{\mathrm{scan}}$；(b) 傅里叶中心切片定理将有限角滤波反投影算子 $L_w$ 转化为对偶频率平面中带蝴蝶结状支撑象征 $w(\xi/|\xi|)$ 的 $0$ 阶拟微分算子；(c) 软截断重建下，外法向落入扫描扇区的左右边缘微局部椭圆完好还原，而外法向落入缺失盲锥的上下边缘因 $\operatorname{WF}$ 被抹除而在重建像中 $C^\infty$ “隐形”；(d) 硬截断重建在象征阶跃角 $\pm 55^\circ$ 相切处激发出贯穿全场的切向直线条纹伪影。*

---

## 本章小结：物理—几何—分析对照表

微局部分析彻底重塑了现代偏微分方程的几何世界观：它拒绝把物理空间 $x$ 与频率余向量 $\xi$ 割裂看待，而是在余切相空间 $T^*M \setminus 0$ 的统一舞台上，将非交换算子代数翻译为经典的接触与辛流形几何。下表浓缩了本章四大支柱的内在对应脉络：

| 核心数学对象 | 物理原型与实验现象 | 余切丛 / 辛几何图像 | 核心分析定理与关键公式 | 通往下游章节与前沿视野 |
| :--- | :--- | :--- | :--- | :--- |
| **波前集 $\operatorname{WF}(u)$**<br>（`§26.1`） | 直边阶跃断崖 vs 点脉冲源；器官界面跳变的法向方向性 | 去零截面余切丛 $T^*\Omega\setminus 0$ 上的闭锥集；光滑子流形余法丛 $N^*\Sigma\setminus 0$ | $\pi(\operatorname{WF}(u)) = \operatorname{sing\ supp}(u)$；对径不相交条件 $0 \notin \operatorname{WF}(u)\oplus\operatorname{WF}(v)$ 保证分布乘积良定 | 第 29 章奇异 SPDE（KPZ / $\Phi^4_3$）仿积分解与重整化抵消 |
| **拟微分算子 $\Psi^m(\Omega)$**<br>（`§26.2`） | 变系数介质静电场、跨音速 Tricomi 流、高通滤波与奇异积分 | 相空间函数阶梯 $S^m$ 量化；算子对易子精确对应辛泊松括号 | $\sigma_{m+m'-1}([P,Q]) = \frac{1}{i}\{p_m, q_{m'}\}$；微局部近似逆一行导出 $\operatorname{WF}(u) \subset \operatorname{WF}(Pu) \cup \operatorname{Char}(P)$ | 椭圆指标定理（Atiyah–Singer）、次椭圆算子与边界 Calderón 投影 |
| **傅里叶积分算子 FIO**<br>（`§26.3`） | 波动方程半波演化群 $e^{-it\sqrt{-\Delta_g}}$、WKB 光学母函数与 Maslov 相移 | 非线性齐次相位驻点流形生成余切丛正则辛变换 $\chi^*(\sum d\xi_j\wedge dx_j) = \sum d\eta_j\wedge dy_j$ | 波前集辛推前 $\operatorname{WF}(Fu) \subset \Lambda_\Phi \circ \operatorname{WF}(u)$；**Egorov 定理** $\sigma_m(F^{-1}PF) = p_m \circ \chi$ | 量子混沌本征态唯一遍历性定理、几何量子化与散射矩阵理论 |
| **奇点传播定理**<br>（`§26.4`） | 地震波弯曲折射与焦散穿越；医用有限角度 CT 隐形边缘与条纹伪影 | 特征光锥零流形 $\{p_m=0\}$ 上的双特征哈密顿光线流 $\exp(s H_{p_m})$ 解耦物理焦散 | **Hörmander 定理**：实主型算子 $\operatorname{WF}(u)\setminus\operatorname{WF}(Pu)$ 沿零双特征带严格不变（正交换子能量管 + Sharp Gårding） | 医学/地震层析成像逆问题、广义相对论黑洞视界霍金辐射微局部散射 |

---

## 精选分层习题

### 第一层：物理建模与解析求解

**习题 26.1（常见物理奇异场的波前集精确计算）**
在二维平面 $\mathbb{R}^2$ 上，利用定义 26.1、定理 26.1 与微分算子微局部性，求下列广义函数的奇异支集 $\operatorname{sing\ supp}(u)$ 与波前集 $\operatorname{WF}(u) \subset T^*\mathbb{R}^2 \setminus 0$，并画出每个奇点处的余切方向罗盘：
1. 第一象限角域特征函数 $u_1(x_1, x_2) = \mathbf{1}_{\{x_1 > 0,\ x_2 > 0\}}$（重点剖析角点 $(0,0)$ 处为何会迸发出 $360^\circ$ 全向衍射波前集！）；
2. 一维传播无色散平面行波脉冲 $u_2(x_1, x_2) = \delta(x_1 - c x_2)$（其中常数 $c > 0$）；
3. 二维拉普拉斯算子的对数基本解 $u_3(x_1, x_2) = \ln(x_1^2 + x_2^2)$。

> **【思路提示】**：(1) 在正半轴 $\{x_1 > 0, x_2 = 0\}$ 与 $\{x_1 = 0, x_2 > 0\}$ 上直接应用半平面结果 (26.6)；在角点 $(0,0)$ 处，取乘积高斯或紧支窗函数 $\varphi_1(x_1)\varphi_2(x_2)$（令 $\varphi_j(0) = 1$），分部积分得 $\widehat{\varphi u_1}(\xi_1, \xi_2) \sim -\frac{1}{\xi_1 \xi_2}$？慢着！若 $\xi_1 \neq 0$ 且 $\xi_2 = 0$，第二个积分为常数 $\int_0^\infty \varphi_2(x_2)\,dx_2$，整体只按 $|\xi_1|^{-1}$ 衰减；若 $\xi_1 \neq 0$ 且 $\xi_2 \neq 0$（对角斜向锥 $\xi_2 = \alpha \xi_1,\ \alpha \neq 0$），整体按 $(\alpha \xi_1^2)^{-1} = O(|\xi|^{-2})$ 二阶幂律衰减——**依然不是超多项式速降**！故角点 $(0,0)$ 上方波前集撑满整个 $\mathbb{R}^2 \setminus \{0\}$，完美解释物理学中的几何绕射（Keller 边缘角点全向衍射定律）！(2) 将直线 $\{x_1 - c x_2 = 0\}$ 视作光滑一维子流形应用余法丛公式 (26.8)。(3) 注意 $-\Delta u_3 = -4\pi \delta_0$，直接调用椭圆算子 $-\Delta$ 的波前集等式 (26.19) $\operatorname{WF}(u_3) = \operatorname{WF}(-\Delta u_3) = \operatorname{WF}(\delta_0)$ 一秒锁定答案！

**习题 26.2（渐变折射率光纤与海市蜃楼中的双特征光线解析解）**
考虑二维半空间分层大气或抛物型渐变折射率声波导中的波动方程 $\big(\partial_t^2 - c(x_2)^2(\partial_{x_1}^2 + \partial_{x_2}^2)\big)u = 0$。
1. 写出其时空主象征 $p_2(x_1, x_2, t; \xi_1, \xi_2, \tau)$ 及前向锥叶 $\tau = -c(x_2)|\xi|$ 上以物理时间 $t$ 参数化的双特征哈密顿方程组，证明水平波数 $\xi_1$ 与总频率 $-\tau = c(x_2)\sqrt{\xi_1^2 + \xi_2^2}$ 是沿双特征流严格守恒的两个首次积分（导出经典光学的连续 **Snell 折射定律** $\frac{\cos\theta(x_2)}{c(x_2)} = \text{const}$！）。
2. 若炎热路面形成线性波速梯度 $c(x_2) = c_0(1 - \beta x_2)$（或高温低密度声速层 $c(x_2) = c_0 + \gamma x_2,\ \gamma > 0$），求从 $(0, H)$ 以斜向下倾角发出的波前奇点轨迹 $x_2(x_1)$，证明光线在物理平面上精确描绘出一段**圆弧**，解释沙漠下现海市蜃楼的全内反射折返点（Turning Point）高度。

> **【思路提示】**：(1) 因 $p_2$ 不显含 $x_1$ 与 $t$，哈密顿方程 $\dot{\xi}_1 = -\partial_{x_1} p_2 = 0,\ \dot{\tau} = -\partial_t p_2 = 0$ 立即给出诺特守恒量 $\xi_1 = k_1$ 与 $\omega_0 = -\tau = c(x_2)|\xi|$。令波法向与水平轴夹角为 $\theta(x_2)$，则 $\cos\theta = \xi_1 / |\xi| = k_1 c(x_2) / \omega_0$。(2) 利用 $\frac{dx_1}{dt} = c(x_2)\cos\theta$，$\frac{dx_2}{dt} = c(x_2)\sin\theta$ 及 $\frac{d\theta}{dt} = -\gamma\cos\theta$，计算 $\frac{dx_1}{d\theta} = -\frac{c_0/\gamma + \dots}{\dots}$ 或直接对守恒式 $c(x_2) = \frac{\omega_0}{k_1}\cos\theta$ 积分参数方程 $(x_1(\theta), x_2(\theta))$，立即化为圆心在波速零线 $\{c(x_2)=0\}$ 上的标准圆方程！

---

### 第二层：几何结构与先验估计证明

**习题 26.3（热方程与线性薛定谔方程的微局部对比：为什么色散算子不属实主型？）**
1. 在时空 $\mathbb{R}^n_x \times \mathbb{R}_t$ 上考察热传导算子 $P_{\mathrm{heat}} = \partial_t - \kappa \Delta = i D_t + \kappa |D_x|^2\ (\kappa > 0)$。求其 $2$ 阶经典主象征 $p_2(x, t, \xi, \tau)$ 与特征集 $\operatorname{Char}(P_{\mathrm{heat}})$。利用定理 26.3 说明：若 $\left(\partial_t - \kappa\Delta\right)u = 0$，则 $\operatorname{WF}(u)$ 只能包含纯时间振荡方向 $\{(x, t; 0, \tau) : \tau \neq 0\}$！（注：结合抛物非各向同性拟微分象征类 $S^{m}_{1/2, 0}$ 更可直接证出 $\operatorname{WF}(u) = \varnothing$，呼应第 6 章 §6.2 瞬时磨光性。）
2. 考察自由线性薛定谔算子 $P_{\mathrm{NLS}} = i\partial_t + \Delta = -D_t - |D_x|^2$。验证其 $2$ 阶齐次主象征为 $p_2(\xi, \tau) = -|\xi|^2$，在特征集 $\{\xi = 0, \tau \neq 0\}$ 上梯度 $\nabla_{x,t,\xi,\tau} p_2 \equiv 0$——**违反了定义 26.5 的实主型横截条件**！试对初值 $u_0(x) = \delta_0(x)$ 计算 $t > 0$ 时精确解 $u(x,t) = (4\pi i t)^{-n/2} e^{i|x|^2/(4t)}$ 在固定时刻 $t > 0$ 的空间光滑性与波前集，从物理群速度 $\mathbf{v}_g = 2\xi \to \infty$ 解释为什么原点奇点在 $t > 0$ 瞬间飞散到了空间无穷远处！

> **【思路提示】**：(1) 在标准各向同性阶数意义下，$i D_t$ 是 $1$ 阶项，而 $\kappa |D_x|^2$ 是 $2$ 阶主项！因此 $p_2(x, t, \xi, \tau) = \kappa |\xi|^2$。令 $p_2 = 0$（且 $(\xi,\tau)\neq (0,0)$）强制推出 $\xi = 0,\ \tau \neq 0$，一切带非零空间频率 $\xi \neq 0$ 的奇点立即被椭圆近似逆清零！(2) 在 $p_2 = -|\xi|^2$ 中，$\xi=0$ 是二阶重根，哈密顿场 $H_{p_2} = -2\xi\cdot\nabla_x$ 在 $\{\xi=0\}$ 上退化为零向量！对于 $u_0 = \delta_0$，由于不同频率波包以群速度 $2\xi$ 行进，$|\xi| \to \infty$ 的无穷高频分量在任意极短时间 $t > 0$ 内以无穷大速度逃离任何有界区域，使得对任意固定 $t > 0$，函数 $x \mapsto (4\pi i t)^{-n/2} e^{i|x|^2/(4t)}$ 在全空间 $\mathbb{R}^n$ 上是 $C^\infty$ 光滑函数（空间波前集为空集 $\varnothing$！）。

**习题 26.4（椭圆微局部近似逆的前两项显式构造）**
设一维光滑正函数 $a(x) \in C^\infty(\mathbb{R})$ 满足 $a(x) \ge c_0 > 0$，考察二阶变系数椭圆微分算子 $P = -a(x)\frac{d^2}{dx^2} + b(x)\frac{d}{dx} = a(x) D_x^2 + i b(x) D_x$（其中 $b \in C^\infty(\mathbb{R})$）。
1. 写出 $P$ 的全象征 $p(x, \xi) = p_2(x, \xi) + p_1(x, \xi)$。
2. 设高频切除函数 $\chi_1(\xi) \in C^\infty(\mathbb{R})$ 在 $|\xi| \le 1$ 处为 $0$、在 $|\xi| \ge 2$ 处恒为 $1$。按照定理 26.3 证明中的递推公式，显式求出左近似逆 $E = \operatorname{Op}(e) \in \Psi^{-2}(\mathbb{R})$ 象征展开的前两项 $e_{-2}(x, \xi) \in S^{-2}$ 与 $e_{-3}(x, \xi) \in S^{-3}$，使得 $E \circ P - \operatorname{Op}(\chi_1) \in \Psi^{-2}(\mathbb{R})$，并验证如果天真地只取首项 $E_0 = \operatorname{Op}(e_{-2})$（忽略非交换修正项 $e_{-3}$），误差算子 $E_0 \circ P - I$ 只能降到 $\Psi^{-1}$ 阶而非 $\Psi^{-2}$ 阶！

> **【思路提示】**：(1) $p_2(x,\xi) = a(x)\xi^2$，$p_1(x,\xi) = i b(x)\xi$。(2) 在 $|\xi| \ge 2$ 上，首项必为 $e_{-2}(x,\xi) = \frac{1}{a(x)\xi^2}$。代入复合展开公式 (26.13) $(e \# p)(x,\xi) = e p + \frac{1}{i} (\partial_\xi e)(\partial_x p) + O(|\xi|^{-2})$：第 $0$ 阶项为 $e_{-2} p_2 = 1$；第 $-1$ 阶项包含两部分贡献：$e_{-3} p_2 + e_{-2} p_1 + \frac{1}{i}(\partial_\xi e_{-2})(\partial_x p_2) = 0$！仔细计算 $\partial_\xi(a(x)^{-1}\xi^{-2}) = -2 a(x)^{-1}\xi^{-3}$ 与 $\partial_x(a(x)\xi^2) = a'(x)\xi^2$，代入解出 $e_{-3}(x,\xi) = -\frac{i b(x)}{a(x)^2 \xi^3} - \frac{2 i a'(x)}{a(x)^2 \xi^3}$（乘上 $\chi_1(\xi)$ 延伸至全轴），清晰看穿系数空间梯度 $a'(x)$ 如何通过非交换对易项进入次高阶近似逆！

**习题 26.5（Hörmander 分布乘法定理的严格证明与反例检验）**
设 $u, v \in \mathcal{D}'(\Omega)$ 满足对径不相交条件 (26.10)：对任意 $(x, \xi) \in \operatorname{WF}(u)$，皆有 $(x, -\xi) \notin \operatorname{WF}(v)$。
1. 证明：对每个点 $x_0 \in \Omega$，存在足够小的紧支光滑窗函数 $\varphi \in C_c^\infty(\Omega)$（在 $x_0$ 附近恒为 $1$），使得频率卷积积分
   $$W(\xi) := \frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} \widehat{\varphi u}(\xi - \eta)\,\widehat{\varphi v}(\eta)\,d\eta$$
   对一切 $\xi \in \mathbb{R}^n$ 绝对收敛且关于 $\xi$ 多项式有界，从而局部乘积 $(\varphi u)\cdot(\varphi v) := \mathcal{F}^{-1}(W) \in \mathcal{S}'(\mathbb{R}^n)$ 良定，并验证上述定义导出波前集估计 $\operatorname{WF}(uv) \subset \operatorname{WF}(u) \cup \operatorname{WF}(v) \cup (\operatorname{WF}(u)\oplus\operatorname{WF}(v))$。
2. 在一维实轴 $\mathbb{R}$ 上，考察柯西主值与 Dirac 组合成的著名广义函数（量子场论 Feynman 传播子边值）：
   $$u_\pm(x) := \lim_{\varepsilon \downarrow 0} \frac{1}{x \pm i\varepsilon} = \operatorname{p.v.}\frac{1}{x} \mp i\pi \delta_0(x).$$
   计算 $\widehat{u_+}(\xi)$ 与 $\widehat{u_-}(\xi)$，求 $\operatorname{WF}(u_+)$ 与 $\operatorname{WF}(u_-)$！为什么 $\delta_0(x)^2$ 无意义，但**单侧解析边界值平方 $(u_+)^2$ 与 $(u_-)^2$ 却完全良定**，唯独交叉乘积 $u_+ \cdot u_-$ 违背 (26.10) 发散？

> **【思路提示】**：(1) 设 $\Gamma_u, \Gamma_v \subset \mathbb{R}^n\setminus\{0\}$ 分别为包含 $\operatorname{WF}(u)|_{x_0}, \operatorname{WF}(v)|_{x_0}$ 的闭锥邻域，由对径不相交紧性，可把它们取得满足 $\Gamma_u \cap (-\Gamma_v) = \varnothing$。当考察低频或某好方向 $\xi$ 时，若 $\eta \in \Gamma_v$ 且 $\xi - \eta \in \Gamma_u$，闭锥夹角不等式强制推出 $|\xi| = |(\xi-\eta) + \eta| \ge c_0(|\xi - \eta| + |\eta|)$！反过来读就是 $|\eta| \le c_0^{-1}|\xi|$——积分在有界球内进行，球外至少有一个因子落在好锥之外呈 $O(\langle\eta\rangle^{-\infty})$ 超多项式速降，积分绝对收敛！(2) 由留数定理计算傅里叶变换（当 $\xi > 0$ 时在下半平面闭合围道拾取极点 $z = -i\varepsilon$）得 $\widehat{u_+}(\xi) = -2\pi i \mathbf{1}_{\{\xi > 0\}}$，$\widehat{u_-}(\xi) = 2\pi i \mathbf{1}_{\{\xi < 0\}}$——原来 $u_+$ 在原点只含有**单侧正半轴频率射线** $\operatorname{WF}(u_+) = \{(0, \xi) : \xi > 0\}$，而 $\operatorname{WF}(u_-) = \{(0, \xi) : \xi < 0\}$！因此 $\operatorname{WF}(u_+) \oplus \operatorname{WF}(u_+) = \{(0, \xi) : \xi > 0\}$ 永不触碰零截面，$(u_+)^2 = -\frac{d}{dx} u_+$ 完美良定；而 $\operatorname{WF}(u_+) \oplus \operatorname{WF}(u_-)$ 恰在零频迎头相撞！

---

### 第三层：数值算法思想与计算探索

**习题 26.6（半经典标度下 Gabor 波前集探针的渐近收敛阶数值标定）**
在 `§26.4.5` 的方向 Gabor 相空间探针 (26.48) 中，考虑二维测试场 $u(x_1, x_2) = (x_2)_+^\gamma = \max(x_2, 0)^\gamma$（其中平滑度指数分别取 $\gamma = 0$ 阶跃断崖、$\gamma = 1$ 折角斜坡、$\gamma = 2$ 曲率跳变板）。
1. 从理论上推导在原点 $x_0 = (0,0)$ 处：（a）沿垂直法向 $\theta = \frac{\pi}{2}$ 时，探针模长 $|\mathcal{G}_\hbar u(0, \frac{\pi}{2})|$ 随半经典尺度 $\hbar \downarrow 0$ 的精确幂律标度阶 $\hbar^{\beta(\gamma)}$ 是多少？（b）沿水平切向 $\theta = 0$ 时，$|\mathcal{G}_\hbar u(0, 0)|$ 随 $\hbar \downarrow 0$ 呈怎样的超多项式/高斯衰减？
2. 编写一段 Python 实验脚本，在 $N \times N = 1024 \times 1024$ 周期截断网格上对上述三个 $\gamma \in \{0, 1, 2\}$ 扫描一系列尺度 $\hbar \in [2\times 10^{-4}, 2\times 10^{-2}]$，绘制双对数曲线 $\ln|\mathcal{G}_\hbar u(0, \theta)|$ vs $\ln\hbar$，验证数值斜率精确反演出局部 Hölder / Sobolev 正则性阶数！

> **【思路提示】**：(1) 将 $u(x_1, x_2) = (x_2)_+^\gamma$ 代入 (26.48) 在 $x_0=(0,0)$ 处的积分，分离变量计算一维高斯积分与半轴振荡积分：当 $\theta = \frac{\pi}{2}$ 时，$x_1$ 积分为 $\int_{\mathbb{R}} e^{-x_1^2/(2\hbar)}\,dx_1 = \sqrt{2\pi\hbar}$；$x_2$ 积分作标度代换 $y = x_2 / \hbar$（主导贡献来自边界 $x_2 \sim O(\hbar)$ 振荡周期层！），立刻看出 $\hbar^{-1} \cdot \sqrt{2\pi\hbar} \cdot \hbar^{\gamma + 1} \int_0^\infty y^\gamma e^{-i k_0 y} e^{-\hbar y^2/2}\,dy \asymp \hbar^{\gamma + \frac{1}{2}}$！而当 $\theta = 0$ 时，$x_1$ 积分为 $\int_{\mathbb{R}} e^{-x_1^2/(2\hbar) - i k_0 x_1/\hbar}\,dx_1 = \sqrt{2\pi\hbar}\, e^{-k_0^2/(2\hbar)}$，呈惊人的指数级崩塌 $O(\hbar^{\frac{\gamma}{2}} e^{-k_0^2/(2\hbar)})$！这正是数值算法利用多尺度斜率自动区分真奇点与平滑背景的定量依据。

**习题 26.7（腔体反射边界上的 Snell 波前集折返与全变分 CT 隐形边缘修复探索）**
1. （声波腔壁反射探索）在二维正方形或椭圆形刚性反射腔（Neumann 边界 $\partial_{\boldsymbol{\nu}} u = 0$）内用二阶蛙跳格式求解波动方程 $\partial_t^2 u - \Delta u = 0$，初值取偏心窄高斯脉冲。在脉冲撞击椭圆壁反射前后调用 `gabor_wavefront_probe` 提取波前集，数值验证边界奇点反射定理：入射波前点 $(x_{\mathrm{bdy}}, \xi_{\mathrm{in}})$ 撞壁后，切向余向量分量 $\xi_{\mathrm{tan}}$ 严格守恒，法向分量反向 $\xi_{\mathrm{out}} = \xi_{\mathrm{in}} - 2(\xi_{\mathrm{in}}\cdot\boldsymbol{\nu})\boldsymbol{\nu}$，并在椭圆另一焦点处观测波前集汇聚与穿过焦点后的 $180^\circ$（二维半阶 Maslov 相移）波形反转现象。
2. （有限角 CT 非线性修复对比）针对 `limited_angle_ct_fbp` 中 $|\theta| \le 55^\circ$ 导致圆形病灶上下边缘“隐形”的测试算例，构造带各向同性全变分（Total Variation）正则化的凸优化反演目标 $\min_u \frac{1}{2}\|w(\xi/|\xi|)(\hat{u} - \hat{u}_{\mathrm{data}})\|_{L^2}^2 + \lambda_{\mathrm{TV}} \int |\nabla u|\,dx$（可用 Chambolle–Pock 原始对偶算法求解 200 步），对比线性 FBP 重建图像与 TV 重建图像在傅里叶缺失扇区 $\{|\theta| > 55^\circ\}$ 内的频谱恢复情况，体会微局部可见性与稀疏先验的互补边界。

> **【思路提示】**：(1) 椭圆的两个几何焦点满足光学等光程性质，从左焦点发出的全向圆脉冲 $\operatorname{WF}(u_0) = \{F_1\}\times S^1$ 经椭圆边界一次反射后，所有双特征光线将在同一时刻 $t_* = 2a/c$ 同时汇聚于右焦点 $F_2$，重构出一个反演的完整余切圆 $\{F_2\}\times S^1$！(2) 在傅里叶域中线性数据保真项完全不惩罚缺失锥 $\{\xi : w(\xi/|\xi|) = 0\}$ 内的分量，而空间域 $|\nabla u|$ 范数强烈排斥平滑过渡斜坡（斜坡总变分虽与阶跃相同，但在圆弧曲率与无负冲约束下被迫收缩为锐利跳变），从而在缺失锥中自主外推填补出 $O(|\xi|^{-1})$ 余法向高频脊线！
