# 第 19 章插图与可视化设计清单（chap_19_fig.md）

本清单与正文文件 `chap_19.md` 中的 `[图 19.1 占位]` 至 `[图 19.8 占位]` 严格一一对应，遵循全书全局唯一符号契约（外法向记为 $\boldsymbol{\nu}$、拉普拉斯记为 $\Delta$、Hessian 记为 $D^2$、傅里叶正变换不带 $2\pi$、Hölder 指数记为 $\gamma$）。

## 全章插图与可视化汇总总表

| 图号 | 插图标题 | 对应小节与插入位置 | 图件类型（几何原理图 / 物理机制图 / 数值模拟可视化） | 推荐绘制方式 |
| :--- | :--- | :--- | :--- | :--- |
| **图 19.1** | 不可压缩约束下的压力泊松机制（涡心低压 vs 应变高压）与 Leray–Helmholtz 正交投影几何 | `§19.1` 紧接于定理 19.1 及投影欧拉方程 $(19.5)$ 之后 | 物理机制图 + 几何原理图 | Mathematica + SVG 出版级矢量图（`./img/fig_19_1.png`） |
| **图 19.2** | Arnold 几何流体力学图景——保体积微分同胚群 $\operatorname{SDiff}(\Omega)$ 上的黎曼测地线与第二基本形式压力约束 | `§19.2` 紧接于定理 19.2 证明及 Brenier 极分解评注之后 | 几何原理图 | Mathematica + SVG 出版级矢量图（`./img/fig_19_2.png`） |
| **图 19.3** | $\operatorname{SDiff}(\mathbb{T}^2)$ 负截面曲率诱导的测地线指数发散与拉格朗日粒子混沌（气象蝴蝶效应几何根源） | `§19.2` 紧接于命题 19.1 证明及 ABC 流拉格朗日混沌讨论之后 | 几何原理图 + 数值模拟可视化 | Mathematica + SVG 出版级矢量图（`./img/fig_19_3.png`） |
| **图 19.4** | Kelvin 环量守恒、Helmholtz 涡管冻结拉伸与三维双涡环交替穿透“蛙跳”（Leapfrogging）物理机制 | `§19.3` 紧接于三维 Biot–Savart 定律 $(19.15)$ 与涡环蛙跳解析之后 | 物理机制图 + 几何原理图 | Mathematica + SVG 出版级矢量图（`./img/fig_19_4.png`） |
| **图 19.5** | 二维有界涡斑对数 Lipschitz 速度场的自旋钝化机制与双指数 Osgood 分离几何 | `§19.4`（`§19.4.1`）紧接于定理 19.4 Yudovich 定理证明及 Kiselev–Šverák 最优性讨论之后 | 几何原理图 + 物理机制图 | Python (`Matplotlib` 极坐标环带分解 + 双曲边界驻点流线图) |
| **图 19.6** | 三维涡拉伸主轴对齐机制与 Beale–Kato–Majda（BKM）准则的频率二进壳层平衡图解 | `§19.4`（`§19.4.2`）紧接于定理 19.5 BKM 证明与 Constantin–Fefferman–Majda 几何耗竭准则之后 | 几何原理图 | SVG 矢量 3D 应变椭球 + Python 对数频率壳层包络曲线 |
| **图 19.7** | 三维欧拉光滑解有限时间爆破突破——Hou–Luo（侯一钊-罗国伟）轴对称固壁角点旋流自相似坍缩机制 | `§19.4`（`§19.4.2`）紧接于定理 19.6 现代奇点突破论述之后 | 物理机制图 + 数值模拟可视化 | Python 子午面高分辨率自适应流线与重标度自相似等高线图 |
| **图 19.8** | 数值计算可视化——去混淆伪谱法模拟二维双椭圆涡斑螺旋合并与保辛四点涡蛙跳辫子轨道 | `§19.4.3` 计算实验室，紧接于核心 Python 算法代码与物理分析之后 | 数值模拟可视化 | Python (`NumPy` FFT 伪谱求解器 + 隐式中点辛积分器渲染) |

---

## 图 19.1：不可压缩约束下的压力泊松机制（涡心低压 vs 应变高压）与 Leray–Helmholtz 正交投影几何（`./img/fig_19_1.png`）

- **插入位置（Exact Location）**：
  `chap_19.md` 之 `§19.1`（具体位于 `§19.1.3` 末尾，紧接于定理 19.1、投影欧拉方程 $(19.5)$ 及总动能守恒推导之后）。
- **视觉构图与子图布局（Composition & Layout）**：
  采用三联横排宽幅构图 `(a)`–`(c)`（宽高比 `16:6`）：
  - **子图 (a) 涡核低压漏斗（Vortex Core Low-Pressure Funnel）**：上半部为三维半透明深蓝色漏斗状压力势面 $z = p(x_1, x_2)$，下半部水平投影面绘制同心圆形逆时针速度流线（白色流向箭头），叠加从四周指向涡心的品红色粗箭头表示向心压力梯度力 $-\nabla p$，标注中心区域 $-\Delta p = |S|^2 - \frac{1}{2}|\boldsymbol{\omega}|^2 < 0$（$Q > 0$）。
  - **子图 (b) 双曲驻点高压脊（Hyperbolic Stagnation High-Pressure Dome）**：上半部为三维暖橙色隆起钟形压力山峰 $z = p(x_1, x_2)$，下半部水平投影面绘制上下迎头对撞、左右向两侧分流的双曲马鞍形势流流线，叠加从驻点向外辐射的品红色箭头 $-\nabla p$，标注 $-\Delta p = |S|^2 > 0$（$\boldsymbol{\omega} = \mathbf{0},\, Q < 0$）。
  - **子图 (c) Leray–Helmholtz 正交分解与频率超平面投影**：左侧示意有界光滑域 $\Omega$（标出边界单位外法向 $\boldsymbol{\nu}$）所对应的 Hilbert 空间正交直和 $L^2(\Omega;\mathbb{R}^n) = L^2_\sigma(\Omega) \overset{\perp}{\oplus} \nabla H^1(\Omega)$，将非线性加速度向量 $-(\mathbf{u}\cdot\nabla)\mathbf{u}$ 正交分解为切向演化部 $\partial_t\mathbf{u} = -\mathbb{P}((\mathbf{u}\cdot\nabla)\mathbf{u})$ 与法向梯度部 $\nabla p = -\mathbb{Q}((\mathbf{u}\cdot\nabla)\mathbf{u})$；右侧小插图展示傅里叶频率空间中波矢 $\xi$、待投影复向量 $\hat{\mathbf{v}}(\xi)$ 以及正交超平面 $\xi^\perp$ 上的投影向量 $\widehat{\mathbb{P}\mathbf{v}}(\xi) = (\mathbf{I} - \xi\otimes\xi/|\xi|^2)\hat{\mathbf{v}}(\xi)$。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a) 采用光滑 Lamb–Oseen 涡精确解析场，在 $(x_1, x_2) \in [-3, 3]^2$ 上取涡核尺度 $r_0 = 1.0,\, \Gamma = 2\pi$：
    $$\omega(r) = \frac{\Gamma}{\pi r_0^2}e^{-r^2/r_0^2}, \qquad u_\theta(r) = \frac{\Gamma}{2\pi r}\big(1 - e^{-r^2/r_0^2}\big), \qquad p(r) = p_\infty - \int_r^\infty \frac{u_\theta(s)^2}{s}\,ds,$$
    其中用 `scipy.special.expi` 精确计算压力积分：$\int_r^\infty \frac{(1-e^{-s^2})^2}{s^3}\,ds = \frac{(1-e^{-r^2})^2}{2r^2} + \mathrm{Ei}(-r^2) - \mathrm{Ei}(-2r^2)$（在 $r=0$ 处最低压 $p(0) = p_\infty - \ln 2 \approx p_\infty - 0.6931$）。
  - 子图 (b) 采用局部截断无旋双曲驻点流：流函数 $\psi(x_1, x_2) = x_1 x_2 e^{-(x_1^2 + x_2^2)/4}$，对应伯努利型中心压力峰 $p(x_1, x_2) = p_\infty + \frac{1}{2}e^{-(x_1^2+x_2^2)/2}\big[1 - \frac{1}{2}(x_1^2 + x_2^2)\big]$，在驻点 $(0,0)$ 处形成局部严格极大值且 $-\Delta p(0,0) = 2 > 0$。
  - 子图 (c) 频率投影示意取三维坐标中 $\xi = (1, 1, 1.5)^\top$，倾斜超平面 $\xi\cdot w = 0$ 用淡青色半透明网格圆盘绘制。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 坐标轴与核心符号：$(x_1, x_2)$、压力竖轴 $p(x)$、流线速度 $\mathbf{u}$、向心/离心压力梯度 $-\nabla p$、外法向 $\boldsymbol{\nu}$、正交子空间 $L^2_\sigma(\Omega)$ 与 $\nabla H^1(\Omega)$、投影算子 $\mathbb{P}$ 与 $\mathbb{Q} = \mathbf{I} - \mathbb{P}$、波矢 $\xi$ 与超平面 $\xi^\perp$。
  - 完整图注：“**图 19.1 不可压缩约束下的压力泊松机制与 Leray–Helmholtz 正交投影几何**。(a) 旋转主导区（$\frac{1}{2}|\boldsymbol{\omega}|^2 > |S|^2$）满足 $\Delta p > 0$，压力呈下调和塌陷形成龙卷风/台风低压涡心，指向中心的 $-\nabla p$ 提供向心力；(b) 应变主导双曲驻点区（$|S|^2 > \frac{1}{2}|\boldsymbol{\omega}|^2$）满足 $-\Delta p > 0$，形成局部高压峰迫使对撞流线偏转；(c) $L^2(\Omega;\mathbb{R}^n)$ 中的 Helmholtz–Weyl–Leray 正交直和分解与傅里叶空间波矢垂直超平面 $\xi^\perp$ 投影。”
- **教学目标（Pedagogical Purpose）**：
  让读者一眼看穿为什么欧拉方程没有 $\partial_t p$ 却能瞬时锁死不可压缩流形，并从椭圆极值原理直观理解自然界“凡涡必低压”与湍流 $Q$-判据的统一几何根源。

---

## 图 19.2：Arnold 几何流体力学图景——保体积微分同胚群 $\operatorname{SDiff}(\Omega)$ 上的黎曼测地线与第二基本形式压力约束（`./img/fig_19_2.png`）

- **插入位置（Exact Location）**：
  `chap_19.md` 之 `§19.2`（具体位于 `§19.2.3` 末尾，紧接于定理 19.2 证明及与第 27 章 Brenier 极分解联系评注之后）。
- **视觉构图与子图布局（Composition & Layout）**：
  采用左右双联主从关联构图（宽高比 `16:7`）：
  - **左联（无穷维群流形全景）**：在代表平坦环境空间 $L^2(\Omega;\mathbb{R}^n)$ 的浅灰立体背景框架中，绘制一张优美弯曲的宝蓝色二维示意子流形代表 $\operatorname{SDiff}(\Omega) = \{\eta : \det D\eta \equiv 1\}$。标出单位元点 $\mathrm{Id}$ 及其水平切空间李代数 $\mathfrak{sdiff}(\Omega) = T_{\mathrm{Id}}\operatorname{SDiff}(\Omega)$，画一条从 $\mathrm{Id}$ 出发的金色光滑测地线轨迹 $t \mapsto \eta_t$。在中间时刻点 $\eta_t$ 处画出半透明切平面 $T_{\eta_t}\operatorname{SDiff}(\Omega)$、沿轨迹相切的拉格朗日速度矢量 $\dot{\eta}_t = \mathbf{u}_t \circ \eta_t$，以及**严格垂直于切平面指向流形弯曲内侧**的鲜红色外在加速度矢量 $\ddot{\eta}_t = -(\nabla p_t)\circ\eta_t = -\mathrm{II}_{\eta_t}(\dot{\eta}_t, \dot{\eta}_t)$（标注直角垂直符号 $\perp$）；同时画出一条绿色虚线箭头表示右平移拉回映射 $(dR_{\eta_t^{-1}})_{\eta_t} : \dot{\eta}_t \mapsto \mathbf{u}_t \in \mathfrak{sdiff}(\Omega)$，以及流形外一点 $\Phi$ 向子流形的最近点正交投影 $\Phi = (\nabla\psi)\circ\eta_*$（Brenier 极分解）。
  - **右联（物理空间保体积微分同胚对应）**：上下两个光滑有界土豆形容器 $\Omega$（边界标出单位外法向 $\boldsymbol{\nu}$），上图 $t=0$ 绘有正交均匀棋盘格与初始流体微团 $\mathcal{U}_0$（面积 $= V_0$），下图时刻 $t$ 绘有经 $\eta_t \in \operatorname{SDiff}(\Omega)$ 强烈旋卷扭曲但每个小格面积严格保持相等（$\det D\eta_t(a) \equiv 1$）的曲线网格与变形微团 $\mathcal{U}_t = \eta_t(\mathcal{U}_0)$（面积仍为 $V_0$）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 左联示意子流形采用双曲抛物/椭球混合参数曲面 $z = 0.25 x^2 - 0.18 y^2$（$x, y \in [-2, 2]$），在其上通过数值求解曲面测地线常微分方程 $\ddot{\gamma}^k + \Gamma_{ij}^k \dot{\gamma}^i \dot{\gamma}^j = 0$（初值 $\gamma(0)=(0,0),\, \dot{\gamma}(0)=(1.0, 0.8)$）生成真实光滑测地线，并在 $t = 1.1$ 处精确计算切平面基向量与曲面单位法向量以绘制严格正交的 $\ddot{\eta}_t$。
  - 右联物理域取极坐标变形圆盘 $r(\theta) = 1 + 0.15\cos(2\theta) + 0.08\sin(3\theta)$，利用流函数 $\psi(r,\theta) = 0.6\big(1 - (r/r(\theta))^2\big)^2 (1 + 0.3\cos\theta)$ 严格满足固壁边界 $\psi|_{\partial\Omega} = 0$（即 $\mathbf{u}\cdot\boldsymbol{\nu}|_{\partial\Omega} = 0$），积分常微分方程 $\dot{x} = \nabla^\perp\psi(x)$ 至 $t = 2.5$ 生成精确保面积变形网格。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 关键标注：环境空间 $L^2(\Omega;\mathbb{R}^n)$、子流形 $\operatorname{SDiff}(\Omega)$、单位元 $\mathrm{Id}$、李代数 $\mathfrak{sdiff}(\Omega)$、切空间 $T_{\eta_t}\operatorname{SDiff}(\Omega)$、右平移拉回 $\mathbf{u}_t = \dot{\eta}_t \circ \eta_t^{-1}$、外在法向加速度 $\ddot{\eta}_t = -(\nabla p_t)\circ\eta_t = -\mathrm{II}_{\eta_t}(\dot{\eta}_t,\dot{\eta}_t)$、正交补 $(T_{\eta_t}\operatorname{SDiff}(\Omega))^\perp = \{(\nabla q)\circ\eta_t\}$、边界外法向 $\boldsymbol{\nu}$。
  - 完整图注：“**图 19.2 Arnold 几何流体力学图景：$\operatorname{SDiff}(\Omega)$ 上的黎曼测地线与第二基本形式**。理想流体的拉格朗日流映射 $t \mapsto \eta_t$ 在平坦环境空间 $L^2(\Omega;\mathbb{R}^n)$ 的保体积子流形 $\operatorname{SDiff}(\Omega)$ 上沿惯性测地线滑行（内蕴协变加速度 $\nabla_{\dot{\eta}_t}\dot{\eta}_t = \mathbf{0}$）；压力梯度 $-(\nabla p_t)\circ\eta_t$ 精确充当垂直于切空间的流形第二基本形式法向约束力。”
- **教学目标（Pedagogical Purpose）**：
  将欧拉偏微分方程彻底几何化为无穷维子流形上的达朗贝尔惯性滑行，让读者直观领悟右不变性（质点重贴标签对称性）与压力作为第二基本形式的深刻内涵。

---

## 图 19.3：$\operatorname{SDiff}(\mathbb{T}^2)$ 负截面曲率诱导的测地线指数发散与拉格朗日粒子混沌（气象蝴蝶效应几何根源）（`./img/fig_19_3.png`）

- **插入位置（Exact Location）**：
  `chap_19.md` 之 `§19.2`（具体位于 `§19.2.4` 末尾，紧接于命题 19.1 负截面曲率公式 $(19.8)$ 证明及 ABC 流拉格朗日混沌讨论之后）。
- **视觉构图与子图布局（Composition & Layout）**：
  采用三联组合构图 `(a)(b)(c)`（宽高比 `16:5.5`）：
  - **子图 (a) 负曲率双曲马鞍测地偏离**：绘制代表 $\operatorname{SDiff}(\mathbb{T}^2)$ 在信风模态 $\boldsymbol{\xi}$ 与横向扰动 $\boldsymbol{\zeta}$ 张成截面方向的深紫色双曲马鞍面（$K(\boldsymbol{\xi}, \boldsymbol{\zeta}) < 0$），两条在 $t=0$ 处几乎重合的亮青色与亮橙色测地线 $\eta_t^{(1)}, \eta_t^{(2)}$ 沿鞍脊行进时受负曲率排斥迅速向两侧指数级张开，中间用双向虚线箭头标注 Jacobi 偏离向量 $J(t)$ 满足 $\|J(t)\|_{L^2} \sim \|\delta\eta_0\|_{L^2} e^{\sqrt{|K|}\|\boldsymbol{\xi}\| t}$。
  - **子图 (b) 波矢平面截面曲率热力分布图**：在二维整数波矢格点平面 $(m_1, m_2) \in [-6, 6]^2$ 上，固定信风基模 $k = (1, 0)$，以散点/等值热力图展示命题 19.1 精确截面曲率 $K(\boldsymbol{\xi}_k, \boldsymbol{\zeta}_m)$（公式 $(19.8)$），直观显示除共线轴 $m_2 = 0$（曲率为 0）外，全平面格点清一色呈深蓝色严格负值！
  - **子图 (c) 三维稳态 ABC 流庞加莱截面与拉格朗日混沌细丝**：在 $\mathbb{T}^3 = [0, 2\pi)^3$ 截面 $x_3 = 0$ 上展示稳态欧拉解 $\mathbf{u}_{\mathrm{ABC}}$ 的粒子穿刺庞加莱映射（KAM 稳定岛被大片混沌海包围），并叠加一团初始半径 $0.25$ 的红色圆形示踪流体斑在短时间演化后被拉伸折叠成横跨环面的千层酥分形涡丝。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a) 马鞍曲面取 $z = 0.35(x^2 - y^2)$，求解测地线初值 $\gamma_1(0) = (0, -0.04),\ \gamma_2(0) = (0, +0.04)$，初速度均为 $(1, 0)$，积分区间 $t \in [0, 2.2]$。
  - 子图 (b) 精确实现公式 $(19.8)$：固定 $k = (1, 0)$，对 $m = (m_1, m_2) \in [-6, 6]^2 \setminus \{(m_1, 0)\}$ 计算
    $$K(k, m) = -\frac{m_2^4}{8\pi^2 (m_1^2 + m_2^2)}\left[\frac{1}{(1 + m_1)^2 + m_2^2} + \frac{1}{(1 - m_1)^2 + m_2^2}\right].$$
  - 子图 (c) 采用经典对称参数 $A = 1.0,\, B = \sqrt{2/3} \approx 0.8165,\, C = \sqrt{1/3} \approx 0.5774$ 的三维稳态 ABC 流：
    $$\dot{x}_1 = A\sin x_3 + C\cos x_2, \quad \dot{x}_2 = B\sin x_1 + A\cos x_3, \quad \dot{x}_3 = C\sin x_2 + B\cos x_1,$$
    选取 36 个均匀初值点积分 $t \in [0, 1500]$ 记录穿过截面 $x_3 \equiv 0 \pmod{2\pi}$ 且 $\dot{x}_3 > 0$ 的交点；另在二维非定常交替信风流或同一截面混沌区内对 $4000$ 个边界点组成的初始圆积分至 $t = 6.0$ 绘制保体积分形拉伸细丝。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：信风切向量 $\boldsymbol{\xi} = \nabla^\perp\cos(k\cdot x)$、扰动切向量 $\boldsymbol{\zeta} = \nabla^\perp\cos(m\cdot x)$、Jacobi 偏离场 $J(t)$、负截面曲率 $K(\boldsymbol{\xi},\boldsymbol{\zeta}) < 0$、波矢坐标 $(m_1, m_2)$、庞加莱截面 $\{x_3 = 0\} \subset \mathbb{T}^3$。
  - 完整图注：“**图 19.3 $\operatorname{SDiff}(\mathbb{T}^2)$ 负截面曲率与拉格朗日混沌**。(a) 双曲负曲率几何迫使邻近流体测地线 $\eta_t^{(1)}, \eta_t^{(2)}$ 按指数律发散，构成大气可预报性上限的几何根源；(b) 固定信风模态 $k=(1,0)$ 时命题 19.1 截面曲率 $K(k,m)$ 在波矢平面 $(m_1,m_2)$ 上的严格非正分布；(c) 稳态欧拉精确解 ABC 流在截面 $x_3=0$ 上的 KAM 环面与混沌海及示踪流体斑的指数拉伸折叠。”
- **教学目标（Pedagogical Purpose）**：
  打通微分几何曲率符号与气象学“蝴蝶效应”之间的认知壁垒，并厘清“欧拉速度场平稳光滑”与“拉格朗日质点轨迹混沌”共存的物理真相。

---

## 图 19.4：Kelvin 环量守恒、Helmholtz 涡管冻结拉伸与三维双涡环交替穿透“蛙跳”（Leapfrogging）物理机制（`./img/fig_19_4.png`）

- **插入位置（Exact Location）**：
  `chap_19.md` 之 `§19.3`（具体位于 `§19.3.3` 末尾，紧接于三维 Biot–Savart 定律 $(19.15)$ 及双涡环蛙跳物理解析之后）。
- **视觉构图与子图布局（Composition & Layout）**：
  采用上下或左右双联构图 `(a)(b)`（宽高比 `16:7`）：
  - **子图 (a) Helmholtz 涡管随体冻结与轴向拉伸放大机制**：展示一根半透明琥珀金色三维弯曲物质涡管从初始粗短状态 $\mathcal{T}_0$（左，长度 $L_0$，横截面积 $A_0$，内部画稀疏短箭头 $\boldsymbol{\omega}_0$）随流映射 $\eta_t$ 演化为细长拉伸状态 $\mathcal{T}_t = \eta_t(\mathcal{T}_0)$（右，轴向拉伸 $\lambda$ 倍为 $\lambda L_0$，因体积不可压缩横截面缩小为 $\lambda^{-1}A_0$，内部画密集修长的深红色强涡量箭头 $\boldsymbol{\omega}_t = (D\eta_t)\boldsymbol{\omega}_0$，模长 $|\boldsymbol{\omega}_t| \approx \lambda|\boldsymbol{\omega}_0|$）。在两个时刻的涡管外壁各套一圈亮蓝色随体闭合回路 $\gamma_0$ 与 $\gamma_t = \eta_t(\gamma_0)$，标注斯托克斯通量恒等式 $\Gamma = \oint_{\gamma_t} \mathbf{u}\cdot d\mathbf{x} = \iint_{\Sigma_t} \boldsymbol{\omega}\cdot\boldsymbol{\nu}_\Sigma\,dS = \text{const}$。
  - **子图 (b) 三维共轴双涡环 Biot–Savart 互感与交替蛙跳三阶段序列**：沿水平对称轴 $z$ 展示三个连续关键时刻 $t_1 < t_2 < t_3$ 的三维立体透视环（辅以子午截面诱导速度流线矢量）：
    - $t_1$：同向涡环 $R_1$（后，蓝青色）与 $R_2$（前，珊瑚橙色）同半径同轴前进，$R_2$ 的回流场将 $R_1$ 向内压缩，$R_1$ 的外流场将 $R_2$ 向外撑大；
    - $t_2$：缩径加速的 $R_1$（自推进速度 $U_{\mathrm{ring}} \propto R^{-1}\ln(8R/\varepsilon)$ 飙升）高速从扩径减速的 $R_2$ 环心正中央穿透而过；
    - $t_3$：$R_1$ 跃居前方并开始被后方 $R_2$ 重新撑大，角色完全互换，进入下一轮周期蛙跳。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a) 涡管中心线取三维缓弯空间曲线 $\mathbf{c}(s) = (s,\, 0.15\sin(\pi s),\, 0.1\cos(\pi s))$，管截面半径从 $r_0 = 0.28$ 经保体积拉伸 $\lambda = 2.25$ 缩减至 $r_t = r_0 / \sqrt{\lambda} = 0.1867$。
  - 子图 (b) 采用轴对称圆电流环/细涡环精确三维 Biot–Savart 积分公式（第二类完全椭圆积分 $K(m), E(m)$）：对位于 $(R_k, Z_k)$、环量为 $\Gamma = 2\pi$、核半径 $\varepsilon_k = \varepsilon_0 \sqrt{R_0 / R_k}$（保涡核体积 $\pi\varepsilon_k^2 \cdot 2\pi R_k = \text{const}$！）的涡环，其诱导流函数为
    $$\Psi_k(r, z) = \frac{\Gamma}{2\pi}\sqrt{(r + R_k)^2 + (z - Z_k)^2}\left[\left(1 - \frac{m}{2}\right)K(m) - E(m)\right], \qquad m := \frac{4 r R_k}{(r + R_k)^2 + (z - Z_k)^2},$$
    取初始 $R_1(0) = R_2(0) = 1.0,\, Z_1(0) = 0,\, Z_2(0) = 0.8,\, \varepsilon_0 = 0.08$，叠加两环诱导场与开尔文自推进速度即可生成物理真实的子午面互感流线与穿心序列。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：物质回路 $\gamma_0 \mapsto \gamma_t = \eta_t(\gamma_0)$、截面外法向 $\boldsymbol{\nu}_\Sigma$、环量 $\Gamma = \oint_{\gamma_t} u^\flat$、变形梯度推前 $\boldsymbol{\omega}(\eta_t(a), t) = (D\eta_t(a))\boldsymbol{\omega}_0(a)$、自推进速度 $U_1 > U_2$、对称轴 $z$。
  - 完整图注：“**图 19.4 Kelvin 环量守恒、Helmholtz 涡管拉伸与三维双涡环蛙跳机制**。(a) 涡量 2-形式随流体冻结（$\eta_t^*\varpi_t = \varpi_0$），当不可压缩涡管被拉长 $\lambda$ 倍导致截面积缩减为 $\lambda^{-1}$ 倍时，环量守恒强迫涡量强度 $|\boldsymbol{\omega}|$ 成正比放大；(b) 两枚同向共轴涡环通过三维 Biot–Savart 互感交替实现后环缩径加速穿心、前环扩径减速让路的周期蛙跳运动。”
- **教学目标（Pedagogical Purpose）**：
  直观呈现外微分冻结定律 $(19.12)$–$(19.13)$ 的三维空间力学后果，把“收臂加速旋转”的涡管拉伸图像与 Biot–Savart 非局部诱导速度有机融为一体。

---

## 图 19.5：二维有界涡斑对数 Lipschitz 速度场的自旋钝化机制与双指数 Osgood 分离几何（已生成：`./img/fig_19_5.png`）

- **插入位置（Exact Location）**：
  `chap_19.md` 之 `§19.4`（具体位于 `§19.4.1` 末尾，紧接于定理 19.4 Yudovich 定理证明以及 Chemin 涡斑光滑性、Kiselev–Šverák 双指数最优性评注之后）。
- **视觉构图与子图布局（Composition & Layout）**：
  采用三联横排构图 `(a)(b)(c)`（宽高比 `16:5.5`）：
  - **子图 (a) 有界涡斑三层剥洋葱积分与准 Lipschitz 模函数**：左侧画一块光滑青绿色涡斑区域 $D_0$（$\omega_0 = \mathbf{1}_{D_0}$，跨边界 $\partial D_0$ 跳跃不连续），在边界附近取两点 $x, y$（间距 $\delta = |x - y| \ll 1$），以 $x$ 为圆心用同心虚线圆清晰标出引理 19.1 证明的三层积分区：内球 $D_1 = \{|z-x| < 2\delta\}$（浅红）、对数贡献环带 $D_2 = \{2\delta \le |z-x| < 1\}$（浅黄）与外区 $D_3 = \{|z-x| \ge 1\}$；右侧嵌入式小图对比线性 Lipschitz 线 $r$、准 Lipschitz 曲线 $\phi(r) = r(1 - \ln r)$ 与破坏唯一性的真 Hölder 曲线 $r^{1/2}$。
  - **子图 (b) Osgood 双指数轨迹分离漏斗 vs 有限时间碰撞反例**：横轴为时间 $t \in [0, 3]$，纵轴（对数刻度）对比常微分方程两点轨迹间距 $\rho(t) = |\eta_t(x) - \eta_t(y)|$：灰色虚线为 Hölder 场 $\dot{\rho} = -\rho^{1/2}$ 在有限时刻 $t_* = 2\sqrt{\rho_0}$ 坠入 $\rho = 0$ 发生流线相撞；深蓝色实线族展示 Osgood 双指数下界 $\rho(t) \ge C_1 \rho_0^{\exp(Mt)}$ 虽然比普通指数 $e^{-Mt}\rho_0$（绿线）下坠更快，但对一切 $t < \infty$ 严格保持 $\rho(t) > 0$ 永不触零！
  - **子图 (c) Kiselev–Šverák 圆盘固壁双曲驻点双指数挤压构型**：绘制上半单位圆盘（或完整单位圆盘 $B_1(0)$，边界标出固壁外法向 $\boldsymbol{\nu}$），第一、三象限填暖红色正涡量 $\omega > 0$，第二、四象限填冷蓝色负涡量 $\omega < 0$，四团涡在原点/边界驻点处协同泵出持续不旋转的双曲压缩流线，将贴壁涡量等高线在驻点两侧指数之指数级压密。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a) 涡斑边界采用 Kirchhoff 精确自旋椭圆涡斑 $\frac{x_1^2}{a^2} + \frac{x_2^2}{b^2} \le 1$（$a = 1.4,\, b = 0.7$，以恒定角速度 $\Omega_{\mathrm{Kirchhoff}} = \frac{\omega_0 ab}{(a+b)^2}$ 刚性匀速自转，直观诠释涡斑靠自身旋转平均掉双曲拉伸的物理自钝化机制！），取 $\delta = 0.08$ 绘制同心圆环。
  - 子图 (b) 取初值 $\rho_0 = 0.05,\, M = 1.0$，精确绘制解析曲线：
    $$\rho_{\mathrm{Lip}}(t) = \rho_0 e^{-Mt}, \qquad \rho_{\mathrm{Osgood}}(t) = e \cdot (\rho_0 / e)^{e^{Mt}}, \qquad \rho_{\mathrm{Holder}}(t) = \max\big(0,\, \sqrt{\rho_0} - t/2\big)^2.$$
  - 子图 (c) 在单位圆盘 $r \in [0, 1],\, \theta \in [0, 2\pi)$ 上取奇对称涡量 $\omega(r,\theta) = \sin(2\theta)\,r^2 e^{-8(1-r)^2}$，用极坐标 Poisson 格林核数值求解流函数 $\psi$（$\psi|_{r=1}=0$）绘制四叶草对撞流线与驻点 $(1, 0)$ 处的挤压箭头。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：涡斑 $\omega_0 = \mathbf{1}_{D_0}$、间距 $\delta = |x - y|$、环带 $2\delta \le |z-x| < 1$、模函数 $\phi(r) = r(1 - \ln r)$、双指数下界 $|\eta_t(x) - \eta_t(y)| \ge C_1 |x-y|^{e^{Ct}}$、圆盘外法向 $\boldsymbol{\nu}$。
  - 完整图注：“**图 19.5 Yudovich 二维有界涡斑全局唯一性机制与 Kiselev–Šverák 双指数边界挤压**。(a) 跨涡斑边界 $\partial D_0$ 涡量跳变诱导对数环带积分 $\delta\ln(1/\delta)$，给出准 Lipschitz 速度模；(b) Osgood 引理保证流线间距虽可按双指数 $|x-y|^{\exp(Ct)}$ 剧烈压缩但有限时间内绝不相撞；(c) 单位圆盘四象限反号对称涡团在固壁驻点处维持恒定双曲挤压，实现双指数梯度增长下界。”
- **教学目标（Pedagogical Purpose）**：
  清晰展示二维欧拉流如何在丢失经典 Lipschitz 正则性的悬崖边缘依靠对数积分逃出生天，同时阐明“全局光滑无爆破”与“梯度双指数剧烈变陡（细丝化）”的辩证统一。

---

## 图 19.6：三维涡拉伸主轴对齐机制与 Beale–Kato–Majda（BKM）准则的频率二进壳层平衡图解（已生成：`./img/fig_19_6.png`）

- **插入位置（Exact Location）**：
  `chap_19.md` 之 `§19.4`（具体位于 `§19.4.2` 中部，紧接于定理 19.5 Beale–Kato–Majda 准则证明与 Constantin–Fefferman–Majda 几何耗竭准则之后）。
- **视觉构图与子图布局（Composition & Layout）**：
  采用左右双联深度对比构图 `(a)(b)`（宽高比 `16:6.5`）：
  - **子图 (a) 三维零迹应变椭球与涡线方向对齐/耗竭几何**：左半部绘制一个初始球形流体微团在无散对称应变率张量 $S$（特征值 $\lambda_1 > 0 > \lambda_3$，$\lambda_1 + \lambda_2 + \lambda_3 = 0$）作用下沿第一主轴 $\mathbf{e}_1$ 拉伸、沿 $\mathbf{e}_3$ 压扁为细长椭球，当单位涡向 $\boldsymbol{\xi} = \boldsymbol{\omega}/|\boldsymbol{\omega}|$ 与拉伸主轴 $\mathbf{e}_1$ 夹角很小时，拉伸率 $\alpha = (S\boldsymbol{\xi})\cdot\boldsymbol{\xi} > 0$ 触发 $|\boldsymbol{\omega}|$ 正反馈暴涨；右半部小插图对比平行平滑排列的涡丝束（$|\boldsymbol{\xi}(x) - \boldsymbol{\xi}(y)| \le L|x-y|$，偶极奇性抵消无爆破）与反向交叉扭折聚焦的涡管对（方向剧烈突变，$|\nabla\boldsymbol{\xi}| \to \infty$）。
  - **子图 (b) BKM 对数 Sobolev 不等式 $(19.22)$ 的 Littlewood–Paley 二进频率天平**：以二进频率指数 $j = \log_2|\xi|$ 为横轴（同时在下方嵌入二维同心圆环频率切片 $|\xi| \le 1$、$2^{j-1} \le |\xi| \le 2^{j+1}$ 的视觉示意），纵轴为各频带对 $\|\Delta_j\nabla\mathbf{u}\|_{L^\infty}$ 的贡献上界：
    - $j = -1$（灰蓝色柱）：低频能量守恒块 $\lesssim \|\mathbf{u}_0\|_{L^2}$；
    - $0 \le j \le N$（暖琥珀色等高平台柱群）：每个二进壳层奇异积分算子 $L^\infty$ 范数一致有界 $C_0\|\boldsymbol{\omega}\|_{L^\infty}$，$N+1$ 个壳层累加面积正比于 $N\|\boldsymbol{\omega}\|_{L^\infty}$；
    - $j > N$（翠绿色指数速降阶梯）：高阶 Sobolev 尾项 $C 2^{-(s - 5/2)j}\|\mathbf{u}\|_{H^s}$；
    用醒目的垂直红色虚线标出最优平衡截断点 $N_* = \frac{\ln(e + \|\mathbf{u}\|_{H^s})}{(s - 5/2)\ln 2}$，此时绿尾面积 $\le 1$，总面积恰给出 $\|\boldsymbol{\omega}\|_{L^\infty}\ln(e + \|\mathbf{u}\|_{H^s})$！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a) 三维椭球半轴取 $(a_1, a_2, a_3) = (2.0,\, 1.0,\, 0.5)$（严格满足不可压缩体积积 $a_1 a_2 a_3 = 1.0$，对应主应变率 $\lambda_1 = \ln 2,\, \lambda_2 = 0,\, \lambda_3 = -\ln 2$）。
  - 子图 (b) 取参数 $s = 3.0$（故指数衰减率 $s - 5/2 = 0.5$）、$\|\mathbf{u}_0\|_{L^2} = 1.0$、$\|\boldsymbol{\omega}\|_{L^\infty} = 1.2$、$\|\mathbf{u}\|_{H^3} = 64.0$，对 $j = 0, 1, \dots, 18$ 精确绘制两条竞争上界曲线 $b_{\mathrm{mid}}(j) = 1.2$ 与 $b_{\mathrm{high}}(j) = 64.0 \times 2^{-0.5 j}$，二者在 $N_* = 12$ 附近交汇，用阴影高亮最小化上界包络 $\min\big(b_{\mathrm{mid}}(j), b_{\mathrm{high}}(j)\big)$ 下的积分面积。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：主应变轴 $(\mathbf{e}_1, \mathbf{e}_2, \mathbf{e}_3)$、零迹条件 $\lambda_1 + \lambda_2 + \lambda_3 = 0$、涡向单位向量 $\boldsymbol{\xi} = \boldsymbol{\omega}/|\boldsymbol{\omega}|$、拉伸率 $\alpha = (S\boldsymbol{\xi})\cdot\boldsymbol{\xi}$、二进投影块 $\Delta_j\nabla\mathbf{u}$、最优截断层数 $N_* \sim \ln(e + \|\mathbf{u}\|_{H^s})$。
  - 完整图注：“**图 19.6 三维涡拉伸主轴对齐与 Beale–Kato–Majda 准则的频率壳层平衡机制**。(a) 零迹应变场将流体球拉成细长椭球并放大对齐主轴 $\mathbf{e}_1$ 的涡量，唯当涡向场 $\boldsymbol{\xi}$ 空间剧烈扭折时方可突破几何耗竭屏障；(b) Littlewood–Paley 分解将奇异积分在 $L^\infty$ 上的发散隔离为 $N_*$ 个等高二进壳层平台，通过选取对数截断 $N_* \sim \ln(e + \|\mathbf{u}\|_{H^s})$ 压平紫外高频尾，导出 BKM 对数 Sobolev 不等式。”
- **教学目标（Pedagogical Purpose）**：
  将调和分析中最精妙的“对数插值技巧”可视化为一幅一目了然的柱状面积平衡图，让读者彻底看懂为什么单靠一阶涡量峰值时间积分就能统御无穷阶高阶导数。

---

## 图 19.7：三维欧拉光滑解有限时间爆破突破——Hou–Luo（侯一钊-罗国伟）轴对称固壁角点旋流自相似坍缩机制（已生成：`./img/fig_19_7.png`）

- **插入位置（Exact Location）**：
  `chap_19.md` 之 `§19.4`（具体位于 `§19.4.2` 末尾，紧接于定理 19.6 Elgindi 与 Chen–Hou 三维有限时间奇点定理之后）。
- **视觉构图与子图布局（Composition & Layout）**：
  采用三联递进放大构图 `(a)(b)(c)`（宽高比 `16:6`）：
  - **子图 (a) 三维刚性圆柱容器与奇对称反旋流三维立体示意**：绘制半径 $r=1$ 的透明圆柱体器壁 $\partial\Omega$（标出指向柱外的单位外法向 $\boldsymbol{\nu} = \mathbf{e}_r$）及赤道对称平面 $z = 0$。上半柱 $z > 0$ 绘制蓝色逆时针高速方位角旋流带 $u^\theta > 0$，下半柱 $z < 0$ 绘制红色顺时针反向旋流带 $u^\theta < 0$，在器壁赤道交线处高亮标出金色静止奇点驻点圆环 $\{(r, z) = (1, 0)\}$。
  - **子图 (b) 子午面 $(r, z)$ 离心力驱动涡卷与角点双曲挤压机制**：展示右边界为刚性固壁 $r = 1$、水平中线为对称面 $z = 0$ 的子午切片 $(r, z) \in [0.6, 1.0] \times [-0.2, 0.2]$。热力底图渲染方位角旋流强度 $r u^\theta$，叠加带箭头的子午面二次流线 $(u^r, u^z)$：离心力梯度 $-\partial_z((u^\theta)^2/r)$ 驱动上下两枚反向旋转涡卷，将流体从内部吸向赤道面 $z=0$ 并径向猛烈推向固壁角点 $(1, 0)$，在角点处沿固壁上下分流，形成死死钉在器壁上的强双曲挤压鞍点，使角向涡量 $\omega^\theta$ 呈新月形尖峰急剧聚焦。
  - **子图 (c) 动态重标度自相似坍缩轮廓重合图**：在以角点 $(1,0)$ 为原点的自相似吹胀坐标 $(\xi, \zeta) = \left(\frac{1 - r}{(T_* - t)^{c_l}},\, \frac{z}{(T_* - t)^{c_l}}\right)$（上半象限 $\xi \ge 0, \zeta \ge 0$）中，叠加绘制三个逼近爆破时刻（放大倍数分别为 $10^2, 10^4, 10^6$）经 $(T_* - t)$ 归一化后的角向涡量等值线 $(T_* - t)\omega^\theta$（实线、虚线、点线），展示三条跨越四个数量级尺度的轮廓严丝合缝重合成同一普适自相似主剖面 $\Omega^\theta(\xi, \zeta)$！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a)(b) 严格采用 Luo–Hou（2014, *PNAS*）精确光滑初值族构造：在 $(r, z) \in [0, 1] \times [-L/2, L/2]$（轴向周期 $L = 2$）上，给定偶对称方位角速度/环量分布与零初始子午涡量（或演化初期渐近态）：
    $$u^\theta_0(r, z) = 100\,r\,e^{-30(1 - r^2)^4}\sin\left(\frac{2\pi z}{L}\right),$$
    在示意图绘制中，求解轴对称流函数椭圆方程 $-\left(\partial_r^2 + \frac{3}{r}\partial_r + \partial_z^2\right)\psi^\theta = \frac{\omega^\theta}{r}$（其中早期诱导角向涡量源正比于 $\partial_z((u^\theta_0)^2)/r$，满足固壁不穿透 $\psi^\theta|_{r=1} = 0$ 与对称面 $\psi^\theta|_{z=0} = 0$），取 $u^r = -r\partial_z\psi^\theta,\, u^z = 2\psi^\theta + r\partial_r\psi^\theta$ 绘制精确无散子午流线！
  - 子图 (c) 自相似缩放指数取 Luo–Hou / Chen–Hou 测定的特征指数 $c_l \approx 2.9 \sim 3.0$（或局部各向同性重标度坐标 $\xi, \zeta \in [0, 4]^2$），用解析拟合核 $\Omega^\theta(\xi, \zeta) = \frac{A\,\zeta\,\xi^\beta}{(1 + (\xi - \xi_0)^2 + (\zeta - \zeta_0)^2)^2}$ 加 $O((T_* - t)^{0.2})$ 渐近修正绘制三时刻重标度等高线簇，直观再现自相似收敛过程。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：圆柱器壁 $r = 1$ 与外法向 $\boldsymbol{\nu} = \mathbf{e}_r$、赤道对称面 $z = 0$、双曲驻点环 $(r, z) = (1, 0)$、方位旋流 $u^\theta$、离心驱动项 $-\partial_z((u^\theta)^2/r)$、子午速度 $(u^r, u^z)$、自相似坐标 $\xi = (1-r)/(T_*-t)^{c_l},\, \zeta = z/(T_*-t)^{c_l}$、归一化涡量 $(T_* - t)\omega^\theta \to \Omega^\theta(\xi, \zeta)$。
  - 完整图注：“**图 19.7 Hou–Luo / Chen–Hou 三维轴对称固壁欧拉方程有限时间自相似爆破机制**。(a) 刚性圆柱容器内关于 $z=0$ 奇对称的高速反旋流 $u^\theta$；(b) 子午面 $(r,z)$ 切片上，强离心力梯度驱动成对二次流涡卷将角向涡量 $\omega^\theta$ 持续拍向固壁驻点环 $(1,0)$，刚性器壁阻断了对流滑脱耗竭；(c) 在自相似吹胀坐标 $(\xi, \zeta)$ 下，跨越多个尺度量级的归一化涡量等值线精准坍缩至同一自相似奇点剖面。”
- **教学目标（Pedagogical Purpose）**：
  让读者清晰看懂现代计算辅助分析证明背后的物理直觉——为什么固壁对称角点加上旋流离心力能够构建一座完美的“双曲涡量加速器”，在有限时间内冲破 BKM 积分阈值。

---

## 图 19.8：数值计算可视化——去混淆伪谱法模拟二维双椭圆涡斑螺旋合并与保辛四点涡蛙跳辫子轨道（已生成：`./img/fig_19_8.png`）

- **插入位置（Exact Location）**：
  `chap_19.md` 之 `§19.4.3` 计算实验室（紧接于 `simulate_2d_euler_pseudospectral` 与 `leapfrog_point_vortices_symplectic` 核心 Python 代码及结果讨论之后，直接对应大纲计算交付课题 `sec19_04_2d_euler_vortex_merger_leapfrog.py`）。
- **视觉构图与子图布局（Composition & Layout）**：
  采用上下两排大奖级多联科学计算看板布局（宽高比 `16:9`）：
  - **上排四联 `(a1)`–`(a4)`（二维欧拉双椭圆涡斑螺旋合并演化）**：在正方形周期域 $[0, 2\pi)^2$ 的局部放大窗口 $[\pi - 2.2, \pi + 2.2]^2$ 上，采用高对比度流体涡量配色（如深空黑底配琥珀金-亮白 `inferno` 或蓝白红 `RdBu_r` 色标，固定色标上限 $\omega \in [0, 1.05]$ 以直证 $\|\omega\|_{L^\infty}$ 守恒！），依次展示四个关键演化时刻 $t = 0.0,\, 5.0,\, 10.0,\, 16.0$ 的涡量场云图：
    - `(a1)` $t = 0.0$：两团平行并列、长短轴比 $2:1$ 的光滑超椭圆同号涡斑；
    - `(a2)` $t = 5.0$：互诱导应变使两椭圆绕共同中心公转并相互倾斜拉出内部涡桥（Vortex Bridge）与外侧尖端；
    - `(a3)` $t = 10.0$：双涡核沿对数螺线紧密缠绕拥抱合并，外围甩出两条纤薄锐利的长螺旋涡丝臂（Vortex Filaments）；
    - `(a4)` $t = 16.0$：中心熔合为一颗稳定的近似椭圆形复合大涡核，外围包裹着多层精细层叠的千层酥螺旋细丝环，但颜色最亮值始终严格锁定在 $1.0$！
  - **下排两联 `(b1)`–`(b2)`（Kirchhoff 四点涡共轴蛙跳轨道与保辛守恒监测）**：
    - **左宽联 `(b1)`**：以水平传播坐标 $x_1 \in [0, 14]$ 为横轴、横向坐标 $x_2 \in [-1.4, 1.4]$ 为纵轴，绘制四枚点涡的完整连续空间轨迹：上半平面两枚正点涡（$\Gamma_1 = \Gamma_2 = +1$，深红实线与亮橙实线）互相上下翻滚缠绕成紧密的**双股周期螺旋辫子（Leapfrogging Braid）**，下半平面两枚负点涡（$\Gamma_3 = \Gamma_4 = -1$，深蓝实线与亮青实线）呈精确镜像对称同步蛙跳前进；同时用浅灰色发散虚线叠加展示同一步长（甚至稍大步长 $\Delta t = 0.02$）下普通显式欧拉/非保结构格式在几个周期后失对称散架逃逸的失败轨迹作为鲜明对比。
    - **右窄联 `(b2)`**：半对数误差监测图（横轴时间 $t \in [0, 20]$，纵轴相对误差 $\log_{10}|\Delta I / I_0|$ 与 $\log_{10}|\Delta H / H_0|$），展示保辛隐式中点法的二次角冲量误差平坦贴底在 $10^{-15}$ 机器零线、对数哈密顿量误差有界微幅振荡绝不漂移！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - **上排伪谱实验完全可复现参数**：严格运行正文 `§19.4.3` 给出的 `simulate_2d_euler_pseudospectral` 算法逻辑（为获得印刷级超精细涡丝清晰度，渲染分辨率取 $N = 512$，时间步长 $\Delta t = 0.005$，总步数 `steps = 3200`，采用完全相同的超指数涡斑初值 $\omega_0(x,y) = \exp(-r_1^4) + \exp(-r_2^4)$，其中 $r_{1,2}^2 = \left(\frac{x - \pi \pm 0.75}{0.35}\right)^2 + \left(\frac{y - \pi}{0.70}\right)^2$，严格开启 `(|KX| < N/3) & (|KY| < N/3)` 二维 Orszag $2/3$ 去混淆掩码）。
  - **下排四点涡辛积分完全可复现参数**：严格运行正文 `§19.4.3` 给出的 `leapfrog_point_vortices_symplectic` 算法逻辑，环量 $\Gamma = (+1, +1, -1, -1)$，初始位置 $z(0) = [(0, 1.0),\, (0, 0.5),\, (0, -1.0),\, (0, -0.5)]$（此时 $\alpha = 0.5 > 3 - 2\sqrt{2} \approx 0.1716$，处于典型周期蛙跳区），隐式中点步长 $\Delta t = 0.005$，总步数 `steps = 4000`（积分至 $T = 20.0$，完整覆盖约 $3.5$ 个蛙跳穿心周期），不动点迭代 8 次至残差 $< 10^{-15}$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：上排各帧左上角标注无量纲时刻 $t = 0,\, 5,\, 10,\, 16$ 及实时监测值 $\|\omega(t)\|_{L^\infty} = 1.000$，右侧附色标条 $\omega(x,t)$；下排 `(b1)` 标注正点涡 $\Gamma_1=\Gamma_2=+1$、负点涡 $\Gamma_3=\Gamma_4=-1$、纵横比 $\alpha = 0.5 > \alpha_c = 3 - 2\sqrt{2}$，`(b2)` 标注哈密顿量相对误差 $|\Delta H / H_0|$ 与角冲量相对误差 $|\Delta I / I_0|$。
  - 完整图注：“**图 19.8 二维不可压缩欧拉方程的高精度保结构数值实验**。(a1–a4) 采用 Orszag $2/3$ 去混淆傅里叶伪谱法（$512^2$ 网格）模拟两团同号超椭圆涡斑的公转、应变桥接、双螺旋合并成核与细丝涡臂甩出全过程，涡量峰值 $\|\omega(t)\|_{L^\infty}$ 严格守恒而涡量梯度剧烈增长；(b1–b2) 采用保辛隐式中点法模拟 Kirchhoff 四点涡哈密顿系统（$\alpha = 0.5$）的周期交替穿心‘蛙跳’辫子轨道，二次角冲量 $I$ 精确守恒至机器浮点精度 $10^{-15}$，哈密顿能量 $H$ 无长期数值漂移。”
- **教学目标（Pedagogical Purpose）**：
  用真实可复现的数值计算图像直观印证二维欧拉流“逆向能量级串（小涡合并成大涡）+ 正向拟涡能级串（拉出极细螺旋涡丝）”的双重级串特征，并展示去混淆谱截断与保辛几何积分对无耗散流体计算不可替代的决定性价值。
