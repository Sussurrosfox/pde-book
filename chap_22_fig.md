# 第 22 章插图与可视化设计清单（chap_22_fig.md）

本文件与正文 `chap_22.md` 中的全部 7 处插图占位块（`[图 22.1 占位]` 至 `[图 22.7 占位]`）严格一一对应，提供供后续科学可视化与矢量制图直接复现的完整几何构图、精确解析/数值参数与符号标注规范。全章所有法向量统一遵循全局契约记为 $\boldsymbol{\nu}$，向列相液晶分子指向矢记为 $\mathbf{n} \in S^2$。

## 插图汇总总表

| 图号 | 插图标题 | 对应小节与插入位置 | 图件类型 | 推荐绘制方式 |
| :--- | :--- | :--- | :--- | :--- |
| **图 22.1** | 函数图像诱导度量、主曲率等值异号抵消与 Jenkins–Serrin 边界曲率壁垒几何 | `§22.1` 肥皂膜与 Plateau 问题（紧接于定理 22.1 证明之后） | 几何原理图 / 物理机制图 | 已生成：`./img/fig_22_1.png` |
| **图 22.2** | 同轴双圆环悬链面双解分岔、亚稳态势垒与临界拉断相变及马鞍铁丝框极小曲面有限元模拟 | `§22.1` 末段计算实现原理之后 | 数值模拟可视化 / 物理机制图 | 已生成：`./img/fig_22_2.png` |
| **图 22.3** | 极小图校准矢量场全局极小性证明与无穷远吹缩切锥（Blow-down Tangent Cone）示意图 | `§22.2` 单调性公式与 De Giorgi 降维桥段落之后 | 几何原理图 | 已生成：`./img/fig_22_3.png` |
| **图 22.4** | 八维 Simons 锥 $\{\lvert x\rvert=\lvert y\rvert\}$ 截面几何、Hardy 常数与曲率维度交越及 BDGG 极小叶状剖面 | `§22.2` 末段定理 22.2 之后 | 几何原理图 / 数值模拟可视化 | 已生成：`./img/fig_22_4.png` |
| **图 22.5** | 流形间调和映照靶曲率二分法（$K_N \le 0$ 散开磨光 vs $K_N > 0$ 滑脱集中）与液晶拓扑缺陷构型 | `§22.3` 末段定理 22.3 证明之后 | 几何原理图 / 物理机制图 | SVG + Mathematica/Python (`./img/fig_22_5.png`) |
| **图 22.6** | 球极投影共形单瞬子族、能量集中尖峰与 Sacks–Uhlenbeck 气泡树（Bubble Tree）量子化剥离 | `§22.4` 定理 22.4 与拓扑硕果评注之后 | 几何原理图 | SVG + Mathematica/Python (`./img/fig_22_6.png`) |
| **图 22.7** | 二维圆盘 $S^2$ 液晶调和映照热流有限时间爆破、自相似气泡坍缩与 $4\pi$ 能量剥离数值模拟 | `§22.4` 末段代码实现之后 | 数值模拟可视化 | SVG + Python IMEX 自适应求解 (`./img/fig_22_7.png`) |

---

## 图 22.1：函数图像诱导度量、主曲率等值异号抵消与 Jenkins–Serrin 边界曲率壁垒几何（`./img/fig_22_1.png`）

- **插入位置（Exact Location）**：
  `chap_22.md` 第 `§22.1` 节《肥皂膜与 Plateau 问题：面积第一变分、平均曲率方程与悬链面拉断相变》，紧接于**定理 22.1（Jenkins–Serrin–Miranda–Giusti 极小曲面 Dirichlet 边值可解性判据）**的完整证明之后。

- **视觉构图与子图布局（Composition & Layout）**：
  横向三联子图 `(a)(b)(c)`，采用清澈的蓝青-琥珀对比学术配色：
  - **子图 (a)（左，3D 透视视角）**：展示底面区域 $\Omega \subset \mathbb{R}^2$ 上方悬起的一块光滑马鞍极小曲面图像 $\Gamma_u$。在中心鞍点 $P$ 处画出单位上法向量 $\boldsymbol{\nu}$（深群青色粗箭头），以及两条互相正交的主曲率截线：一条向上凹弯（蓝色，主曲率 $\kappa_1 > 0$，表面张力产生向上的法向合力箭头 $+T_1\boldsymbol{\nu}$），另一条向下凸弯（珊瑚红色，主曲率 $\kappa_2 = -\kappa_1 < 0$，产生等大反向的法向合力箭头 $-T_1\boldsymbol{\nu}$）。在底面斜坡投影处叠加两个主象征扩散椭圆（缓坡处接近正圆，陡坡 $|\nabla u| \gg 1$ 处沿 $\nabla u$ 方向被剧烈压扁成细长扁椭圆，直观展示 $\lambda_{\min}/\lambda_{\max} = (1+|\nabla u|^2)^{-1}$ 椭圆性退化）。
  - **子图 (b)（中，3D 截面对比——凸域成功架设壁垒）**：在单位圆盘域 $\Omega = B_1(0)$（边界内向曲率 $H_{\partial\Omega} = +1 > 0$，外法向 $\boldsymbol{\nu}$ 向外）边界点 $y_0$ 处，绘制陡峭但有限斜率的对数上壁垒曲面 $w^+(x) = \varphi(y_0) + \frac{1}{A}\ln(1 + B\,\operatorname{dist}(x, \partial\Omega))$（半透明琥珀色罩面）从上方压住真实的极小膜 $\Gamma_u$（湖蓝色曲面），标出有限边界斜率角 $<\frac{\pi}{2}$。
  - **子图 (c)（右，3D 截面对比——非凸圆环内边界脱壁断崖）**：在二维环形域 $\Omega = \{1 < |x| < 2\}$（内圆边界内向曲率 $H_{\partial\Omega} = -1 < 0$！）上，外边界高度为 $0$，内圆要求高度 $M = 2.0 > M_{\max} = \cosh^{-1}(2) \approx 1.317$。画出极限悬链面轮廓在抵达 $r=1$ 时已经呈 $90^\circ$ 竖直相切（高度仅达 $1.317$），剩余 $[1.317, 2.0]$ 区间被迫沿内圆柱壁发育出一圈半透明品红色**竖直跳跃断崖液套（BV Jump Wall）**。

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a) 采用精确马鞍极小图（Scherk 局部图像）：$u(x_1, x_2) = \ln\left(\frac{\cos x_2}{\cos x_1}\right)$，定义域取 $[-1.1, 1.1]^2$，中心鞍点 $(0,0,0)$ 处 $\kappa_1 = +1,\ \kappa_2 = -1,\ \boldsymbol{\nu} = (0,0,1)$；底面在 $(0,0)$ 与 $(0.95, 0)$ 处绘制主象征椭圆 $a^{ij}(\nabla u)\xi_i\xi_j = \text{const}$。
  - 子图 (b) 圆盘 $r \in [0, 1]$，展示光滑边值 $\varphi(\theta) = 0.8\cos(2\theta)$ 的极小解与边界点 $(1,0)$ 处的对数上壁垒剖面 $w^+(r) = 0.8 + 0.45\ln(1 + 12(1 - r))$。
  - 子图 (c) 圆环 $r \in [1, 2]$，精确径向极限悬链面解为 $u_{\max}(r) = \cosh^{-1}(2) - \cosh^{-1}(r)$（在 $r \to 1^+$ 处 $u'_{\max}(r) = -1/\sqrt{r^2 - 1} \to -\infty$），在 $r = 1,\ z \in [\cosh^{-1}(2), 2.0]$ 绘制竖直圆柱跳跃面。

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 坐标轴与几何量标注：$x_1, x_2, z = u(x)$，单位法向 $\boldsymbol{\nu} = \frac{(-\nabla u, 1)}{\sqrt{1+|\nabla u|^2}}$，主曲率 $\kappa_1 > 0,\ \kappa_2 = -\kappa_1 < 0$（标注 $H = \frac{1}{2}(\kappa_1+\kappa_2) = 0$），边界单位外法向 $\boldsymbol{\nu}$，内向边界曲率 $H_{\partial\Omega} \ge 0$ vs $H_{\partial\Omega} = -1/R_1 < 0$，临界高度 $M_{\max} = R_1\cosh^{-1}(R_2/R_1)$。
  - **图注（Caption）**：**图 22.1** 极小曲面方程的局部马鞍几何与全局边界曲率障碍。(a) 极小图 $\Gamma_u$ 上正交主曲率等值异号抵消表面张力法向分量，大坡度区主象征椭圆沿 $\nabla u$ 方向按 $(1+|\nabla u|^2)^{-3/2}$ 扁平退化；(b) 当 $H_{\partial\Omega} \ge 0$ 时，对数距离壁垒 $w^+$ 成功封锁边界法向导数；(c) 当内边界凹向域外（$H_{\partial\Omega} < 0$）且边值 $M > M_{\max}$ 时，光滑极小图在抵达边界前斜率提前发散至无穷大，触发脱壁跳跃奇点。

- **教学目标（Pedagogical Purpose）**：
  让读者一眼看清非线性面积泛函与线性拉普拉斯方程的两大本质分野：局部主曲率马鞍对冲机制，以及大梯度椭圆性退化如何使区域边界曲率符号 $H_{\partial\Omega} \ge 0$ 成为经典边值解存亡的生死线。

---

## 图 22.2：同轴双圆环悬链面双解分岔、亚稳态势垒与临界拉断相变及马鞍铁丝框极小曲面有限元模拟（`./img/fig_22_2.png`）

- **插入位置（Exact Location）**：
  `chap_22.md` 第 `§22.1` 节末尾，紧接于《计算实现原理：极小曲面阻尼牛顿-有限元求解与悬链面分岔追踪》Python 代码块之后。

- **视觉构图与子图布局（Composition & Layout）**：
  三联综合数值实验图 `(a)(b)(c)`（直接对应 `outline.md` 计算交付物 `sec22_01_minimal_surface_catenoid_snap.py`）：
  - **子图 (a)（左，三维有限元网格渲染）**：展示单位圆盘边界上施加大幅四折马鞍形铁丝框高度 $u|_{\partial B_1} = 0.75\cos(2\theta)$ 后，阻尼牛顿-P1 有限元求解出的三维肥皂膜三角网格，曲面颜色映射高斯曲率 $K(x_1, x_2) \le 0$（中心最深鞍部呈深靛蓝，向四角渐变为浅青白），黑色粗圆线勾勒扭曲金属丝边界 $\Gamma$。
  - **子图 (b)（中，无量纲分岔相图 $c/R$ vs $d/R$）**：横轴为双环间距半径比 $d/R \in [0, 1.55]$，纵轴为赤道喉部半径比 $c/R \in [0, 1.05]$。深蓝色粗实线绘制上支**稳定胖悬链面**（$\xi < \xi_c$），砖红色粗虚线绘制下支**不稳定瘦悬链面**（$\xi > \xi_c$），两支在鞍结分岔鼻子点 $(d/R = 1.3255,\ c/R = 0.5524)$（金色五角星标注）光滑汇合后折返；从分岔点向下画一道醒目的垂直红色闪电箭头指向横轴底线 $c/R = 0$（翠绿色实线：Goldschmidt 不连通双圆盘态）；图内嵌入三个微型三维旋转轮廓插图（胖悬链面、瘦蜂腰悬链面、断裂双圆盘）。
  - **子图 (c)（右，自由能/归一化面积相变图 $\mathcal{A}/(2\pi R^2)$ vs $d/R$）**：横轴 $d/R \in [0, 1.55]$，纵轴归一化总面积 $\mathcal{A}/(2\pi R^2) \in [0, 1.35]$。水平翠绿色直线 $\mathcal{A}/(2\pi R^2) = 1.0$ 代表双圆盘面积；蓝色实线（胖悬链面面积）从原点线性上升，在 **Maxwell 一阶相变点 $d/R \approx 1.0554$**（空心圆标注）穿越水平线 $1.0$，继续延伸至尖点 $(1.3255, 1.1997)$ 与上方红色虚线（瘦悬链面面积：因 $\xi \to \infty$ 时 $\tanh\xi + \xi/\cosh^2\xi \to 1^+$，红色虚线从右尖点 $(1.3255, 1.1997)$ 向左下方回落并渐近汇入 $(d/R \to 0,\ \mathcal{A}/(2\pi R^2) \to 1^+)$，与蓝色实线及水平绿线精准围成经典的**燕尾尖点势垒三角区**！）。用淡黄色半透明阴影填充 $d/R \in [1.0554, 1.3255]$ 之间的亚稳态区，并用双向竖直箭头标出捏断能垒 $\Delta\mathcal{A}$。

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a)：在圆盘 $B_1(0)$ 上生成约 $1800$ 个三角形的 Delaunay 网格，边值 $\varphi(x_1, x_2) = 0.75(x_1^2 - x_2^2)$，运行 `solve_minimal_graph_newton_fem` 收敛至 $\|R\|_\infty < 10^{-12}$，离散高斯曲率由 $K = \frac{\det(D^2 u)}{(1+|\nabla u|^2)^2}$ 计算染色。
  - 子图 (b)(c)：参数曲线由 $\xi \in [10^{-3}, 5.0]$ 精确参数化生成：
    $$
    \frac{d}{R}(\xi) = \frac{2\xi}{\cosh\xi}, \qquad \frac{c}{R}(\xi) = \frac{1}{\cosh\xi}, \qquad \frac{\mathcal{A}_{\mathrm{cat}}(\xi)}{2\pi R^2} = \tanh\xi + \frac{\xi}{\cosh^2\xi}.
    $$
    关键精确锚点：Maxwell 等面积交点 $\xi_* = 0.639232,\ (d/R)_* = 1.05536,\ c_*/R = 0.82550,\ \mathcal{A}/(2\pi R^2) = 1.0$；鞍结临界拉断点 $\xi_c = 1.199679,\ (d/R)_{\mathrm{crit}} = 1.32549,\ c_c/R = 0.55243,\ \mathcal{A}/(2\pi R^2) = \xi_c = 1.19968$。

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注文字：`(a) 马鞍铁丝框极小图 (K ≤ 0)`、`(b) 喉径分岔图 c/R vs d/R`、`(c) 归一化面积燕尾分岔与拉断势垒`；曲线标注 `胖悬链面 (局部稳定)`、`瘦悬链面 (不稳定鞍点, Index=1)`、`Goldschmidt 双圆盘 (A = 2πR²)`、`亚稳态区`、`能垒 ΔA`、`临界拉断 d/R ≈ 1.3255`。
  - **图注（Caption）**：**图 22.2** 肥皂膜极小曲面的三维有限元求解与同轴双环悬链面拉断一阶相变。(a) 阻尼牛顿-有限元法求得的马鞍边界极小图及负高斯曲率分布；(b) 喉径比 $c/R$ 随间距比 $d/R$ 的鞍结分岔曲线，胖、瘦两支悬链面在临界比 $(d/R)_{\mathrm{crit}} \approx 1.3255$ 碰撞湮灭；(c) 归一化面积 $\mathcal{A}/(2\pi R^2)$ 呈现出经典的尖点分岔燕尾环：在 $d/R \in (1.0554, 1.3255)$ 内胖悬链面虽高于双圆盘面积，但受瘦悬链面势垒 $\Delta\mathcal{A}$ 保护处于亚稳态，直至 $1.3255$ 势垒归零引发灾难性颈缩跳变。

- **教学目标（Pedagogical Purpose）**：
  将抽象的非线性边值非唯一性、变分局部极小 vs 全局极小、Morse 鞍点能垒与尖点突变几何凝聚在一张精确可复现的物理相变图上。

---

## 图 22.3：极小图校准矢量场全局极小性证明与无穷远吹缩切锥（Blow-down Tangent Cone）示意图（`./img/fig_22_3.png`）

- **插入位置（Exact Location）**：
  `chap_22.md` 第 `§22.2` 节《Bernstein 定理的维度惊雷》，紧接于《单调性公式、无穷远吹缩切锥与 De Giorgi 降维桥》小节末尾之后。

- **视觉构图与子图布局（Composition & Layout）**：
  左右双联几何原理图 `(a)(b)`：
  - **子图 (a)（左，校准场通量比较几何）**：绘制竖直透明圆柱体 $\Omega \times \mathbb{R}$，中间横亘一张光滑极小图块 $K \subset \Gamma_u$（海蓝色半透明曲面），其上方鼓起一张带复杂波浪褶皱甚至穿孔把手的同边界竞争曲面 $\Sigma$（橙色半透明网格，$\partial\Sigma = \partial K$）。在柱体内均匀绘制一组沿竖直 $z$ 方向严格平移不变的流线箭头簇代表零散度单位校准场 $\boldsymbol{\omega}(x,z)$：在极小图 $K$ 上流线与单位法向 $\boldsymbol{\nu}_K$ **严丝合缝重合**（夹角 $0^\circ$，$\boldsymbol{\omega}\cdot\boldsymbol{\nu}_K \equiv 1$），而在竞争曲面 $\Sigma$ 上流线与 $\boldsymbol{\nu}_\Sigma$ 呈明显倾斜夹角 $\theta > 0$（局部放大圆窗标出 $\boldsymbol{\omega}\cdot\boldsymbol{\nu}_\Sigma = \cos\theta \le 1$）。
  - **子图 (b)（右，无穷远吹缩显微镜 $M_R = R^{-1}M$ 与柱状极限锥）**：采用三帧渐进缩放视角（$R = 1 \longrightarrow R = 10 \longrightarrow R \to \infty$）：第一帧为弯曲的全空间极小图 $\Gamma_u$ 及其下方阴影子图 $E = \{z < u(x)\}$；第二帧将坐标轴按 $1/R$ 缩小，图像在陡坡区变得愈发陡峭；第三帧极限 $R \to \infty$ 下，子图 $E_\infty = K \times \mathbb{R}$ 彻底化为竖直柱状扇区，其边界面 $(\partial K)\times\mathbb{R}$ 在底面 $\mathbb{R}^n$ 上的水平交线高亮显示为一颗尖锐的 $(n-1)$ 维极小超锥 $\mathcal{C}^{n-1} = \partial K \subset \mathbb{R}^n$！

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a)：底盘 $\Omega = B_1(0)$，$K$ 取极小鞍面 $u(x_1, x_2) = 0.35(x_1^2 - x_2^2)$，竞争曲面取 $\Sigma : z = u(x_1, x_2) + 0.6(1 - x_1^2 - x_2^2)\big(1 + 0.4\cos(4x_1)\big)$，校准矢量场精确按 $\boldsymbol{\omega}(x_1,x_2,z) = \frac{(-0.7x_1, 0.7x_2, 1)}{\sqrt{1 + 0.49(x_1^2+x_2^2)}}$ 绘制平行竖直簇。
  - 子图 (b)：采用 BDGG 模型截面函数 $u(\rho_1, \rho_2) = (\rho_1^2 - \rho_2^2)(1 + \rho_1^2 + \rho_2^2)^{1/2}$ 的重标度序列 $u_R(\rho_1, \rho_2) = R^{-1} u(R\rho_1, R\rho_2)$ 在 $R = 1,\ 4,\ \infty$ 下绘制水平集与三维陡壁柱化过程（$R \to \infty$ 时 $\{z < u_R\} \to \{\rho_1 > \rho_2\} \times \mathbb{R}$）。

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：校准场 $\boldsymbol{\omega}(x,z),\ |\boldsymbol{\omega}|\equiv 1,\ \operatorname{div}_{x,z}\boldsymbol{\omega}=0$；极小图法向 $\boldsymbol{\nu}_K = \boldsymbol{\omega}$，竞争面法向 $\boldsymbol{\nu}_\Sigma$；缩放映射 $\Gamma_R = \frac{1}{R}\Gamma_u$，单调密度比 $\Theta_M(0, r) \nearrow \Theta_\infty$，柱面极限 $\partial E_\infty = \mathcal{C}^{n-1} \times \mathbb{R}$。
  - **图注（Caption）**：**图 22.3** 极小图的全局极小性校准证明与 Fleming–De Giorgi 吹缩降维机制。(a) 将极小图法向沿 $z$ 轴平移生成的零散度单位场 $\boldsymbol{\omega}$ 使同调曲面的通量恒相等，三行证出 $\mathcal{A}(K) \le \mathcal{A}(\Sigma)$；(b) 当尺度 $R \to \infty$ 吹缩时，非平凡极小图子图区域 $E_R$ 极限退化为竖直柱体 $K \times \mathbb{R}$，将 $\mathbb{R}^n$ 上 Bernstein 问题化归为 $\mathbb{R}^n$ 内 $(n-1)$ 维面积极小超锥 $\mathcal{C}^{n-1} = \partial K$ 的平坦性判定。

- **教学目标（Pedagogical Purpose）**：
  打通读者理解广义 Bernstein 证明链中最关键的两座几何桥梁：为什么单值极小图无需二阶计算就自动全局面积最小，以及为什么 $n$ 维极小图的无穷远渐近行为由 $(n-1)$ 维极小超锥掌控。

---

## 图 22.4：八维 Simons 锥 $\{|x|=|y|\}$ 截面几何、Hardy 常数与曲率维度交越及 BDGG 极小叶状剖面（`./img/fig_22_4.png`）

- **插入位置（Exact Location）**：
  `chap_22.md` 第 `§22.2` 节末尾，紧接于**定理 22.2（全空间极小图 Bernstein–De Giorgi–Almgren–Simons 定理与 BDGG 八维反例）**之后。

- **视觉构图与子图布局（Composition & Layout）**：
  横向三联核心理论与计算图 `(a)(b)(c)`：
  - **子图 (a)（左，二维径向不变量第一象限 $(\rho_1, \rho_2) = (|x|, |y|)$ 上的 Simons 锥与 BDGG 极小叶状族）**：横轴 $\rho_1 = |x| \in [0, 4]\ (x \in \mathbb{R}^4)$，纵轴 $\rho_2 = |y| \in [0, 4]\ (y \in \mathbb{R}^4)$。沿着 $45^\circ$ 对角线 $\rho_1 = \rho_2$ 绘制一条醒目的深金色粗射线代表八维 **Simons 锥 $\mathcal{C}_{3,3}$**（原点 $(0,0)$ 处用红色星芒标出孤立锥奇点，射线上画双向正交法向量 $\boldsymbol{\nu} = \frac{(x,-y)}{r}$）。在对角线两侧对称绘制由BDGG 常微分方程精确积分得到的双曲状光滑极小超曲面叶状族曲线 $\{\Sigma_c\}_{c \ne 0}$（右下区 $\rho_1 > \rho_2$ 用深海蓝色系，左上区 $\rho_2 > \rho_1$ 用琥珀红色系），所有曲线在无穷远处如双曲线渐近贴合于 $45^\circ$ Simons 锥但永不相交，完美铺满整个第一象限！
  - **子图 (b)（中，决定宇宙维数命运的 Hardy–Simons 交越曲线）**：横轴为偶数环境空间半维数 $m \in [1.5, 5.5]$（顶部副横轴同步标注环境空间维数 $2m \in \{4, 6, 8, 10\}$ 与内蕴锥维数 $d = 2m - 1 \in \{3, 5, 7, 9\}$），纵轴为无量纲二阶变分系数。砖红色直线绘制曲率失稳力 $8(m - 1)$（在 $m=2,3,4,5$ 处标实心红点：$8, 16, 24, 32$）；深蓝色抛物线绘制径向体积膨胀 Hardy 稳定刚度 $(2m - 3)^2$（在 $m=2,3,4,5$ 处标实心蓝钻：$1, 9, 25, 49$）。在 $2m \le 6$ 左侧涂淡红色背景标明“失稳区（Bernstein 定理成立，无奇异极小锥）”，在精确交越点 $m_{\mathrm{cross}} = \frac{5 + 2\sqrt{2}}{2} \approx 3.9142$（由 $(2m-3)^2 = 8(m-1) \iff 4m^2 - 20m + 17 = 0$ 解出，对应环境维数 $2m_{\mathrm{cross}} = 5 + 2\sqrt{2} \approx \mathbf{7.8284}$！）处画竖直金色分界虚线，并在紧挨其右侧的首个整数点 **$2m = 8\ (m=4:\ 25 \ge 24)$** 处放大局部插图特写！
  - **子图 (c)（右，八维 BDGG 非平凡全局极小图的三维投影翘曲面）**：取八维空间中的二维主切片 $(p, q) \in [-2, 2]^2$（代表 $x = (p,0,0,0) \in \mathbb{R}^4,\ y = (q,0,0,0) \in \mathbb{R}^4$），绘制 BDGG 全局极小图高度场 $z = u(p, q)$ 的三维曲面渲染图：零水平集为十字对角线 $|p| = |q|$（Simons 锥切片），在 $|p| > |q|$ 两瓣急剧按三次幂 $+|p|^3$ 向上高高翘起，在 $|q| > |p|$ 两瓣按 $-|q|^3$ 向下深陷，与半透明灰色仿射平面对比鲜明。

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a)：在极坐标 $\rho_1 = r\cos\theta,\ \rho_2 = r\sin\theta\ (\theta \in (0, \pi/2))$ 下，八维空间 $\mathbb{R}^8 = \mathbb{R}^4 \times \mathbb{R}^4$ 中 $O(4)\times O(4)$ 不变极小超曲面的精确参数 ODE 系统（以弧长 $s$ 参数化母线 $(\rho_1(s), \rho_2(s))$，切角 $\dot{\rho}_1 = \cos\phi,\ \dot{\rho}_2 = \sin\phi$）为：
    $$
    \frac{d\phi}{ds} = 3\left(\frac{\cos\phi}{\rho_2} - \frac{\sin\phi}{\rho_1}\right), \qquad \rho_1(0) = 1,\ \rho_2(0) = 0,\ \phi(0) = \frac{\pi}{2}!
    $$
    （注：在奇异轴 $s=0$ 邻域具有精确光滑渐近展开 $\rho_1(s) = 1 + \frac{3}{8}s^2 + O(s^4),\ \rho_2(s) = s + O(s^3),\ \phi(s) = \frac{\pi}{2} - \frac{3}{4}s + O(s^3)$；从 $s_0 = 10^{-3}$ 用 `scipy.integrate.solve_ivp` 积分即可获得标准母叶 $\Sigma_1$，再通过位似缩放 $c\Sigma_1\ (c = 0.4, 0.8, 1.3, 2.0)$ 及关于 $\rho_1 = \rho_2$ 镜像翻转生成完整叶状族，100% 精确满足 $\mathbb{R}^8$ 零平均曲率方程！）
  - 子图 (b)：精确函数 $y_1(m) = 8(m-1)$ 与 $y_2(m) = (2m-3)^2$，交点 $m = \frac{5 + 2\sqrt{2}}{2} \approx 3.91421$（$2m \approx 7.82843$）。
  - 子图 (c)：绘制渐近三次精确拟合鞍面 $u(p, q) = (p^2 - q^2)\big(1 + p^2 + q^2\big)^{1/2}$ 在 $[-1.8, 1.8]^2$ 上的光滑三维曲面及零等值线 $|p| = |q|$。

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：$\rho_1 = |x|\ (x\in\mathbb{R}^4),\ \rho_2 = |y|\ (y\in\mathbb{R}^4)$，Simons 锥 $\mathcal{C}_{3,3} : \{|x| = |y|\}$，叶状极小超曲面 $\Sigma_c$；Hardy 刚度 $(2m-3)^2$，曲率项 $8(m-1)$，临界维数阈值 $2m = 5 + 2\sqrt{2} \approx 7.83$，八维惊雷点 $2m = 8\ (25 \ge 24)$。
  - **图注（Caption）**：**图 22.4** 八维 Simons 锥的稳定性诞生机制与 Bombieri–De Giorgi–Giusti 反例构造。(a) 在 $\mathbb{R}^8 = \mathbb{R}^4 \times \mathbb{R}^4$ 径向象限 $(\rho_1, \rho_2)$ 中，光滑 $O(4)\times O(4)$ 极小叶状族 $\Sigma_c$ 渐近包夹对角线 Simons 锥 $\mathcal{C}_{3,3}$ 并校准其全局面积极小性；(b) 径向体积膨胀 Hardy 常数 $(2m-3)^2$ 与曲率失稳系数 $8(m-1)$ 在连续维数 $2m \approx 7.83$ 发生交越，使八维空间（$2m=8,\ 25 \ge 24$）首次涌现稳定奇异极小锥；(c) 八维非平凡全局极小图在二维主切片上的三次幂马鞍翘曲形态。

- **教学目标（Pedagogical Purpose）**：
  将二十世纪几何分析最传奇的“为什么偏偏是第 8 维”还原为一条一目了然的抛物线超越直线交点图（$25$ 对 $24$）以及可数值积分的极小叶状流线图，彻底破除高维反例的神秘感。

---

## 图 22.5：流形间调和映照靶曲率二分法（$K_N \le 0$ 散开磨光 vs $K_N > 0$ 滑脱集中）与液晶拓扑缺陷构型（`./img/fig_22_5.png`）

- **插入位置（Exact Location）**：
  `chap_22.md` 第 `§22.3` 节末尾，紧接于**定理 22.3（Eells–Sampson 非正曲率靶流形调和映照热流全局收敛定理）**的完整证明之后。

- **视觉构图与子图布局（Composition & Layout）**：
  四格 2×2 组合对比图 `(a)(b)(c)(d)`：
  - **子图 (a)（左上，靶曲率 $K_N \le 0$：双曲鞍面/平坦环面上的橡皮网平滑松弛）**：绘制一张负曲率双曲马鞍靶曲面（或绕环面 $\mathbb{T}^2$ 一圈的闭合橡皮带），上面画出一块原本严重扭曲打褶的弹性经纬网格 $u_0$ 在调和映照热流 $\partial_t u = \tau(u)$ 驱动下，由于靶流形测地线彼此向外发散（深蓝色分叉箭头标示 $K_N \le 0$ 测地散开效应），高梯度褶皱被迅速撑开熨平，收敛为均匀紧绷的调和网格 $u_\infty$。
  - **子图 (b)（右上，靶曲率 $K_N > 0$：正曲率球面 $S^2$ 上的橡皮网滑脱与极点坍缩）**：绘制一颗光滑刚性靶圆球 $N = S^2$，一张包裹球面但局部偏置过赤道的弹性橡皮网格在正截面曲率测地汇聚力作用下，大面积网格滑向北极聚拢，而全部拓扑拉伸能量向南极一点剧烈挤压浓缩（标出四次正源项 $+R^N \sim +|\nabla u|^4 > 0$）。
  - **子图 (c)（左下，二维向列相液晶正交偏振十字消光纹影与分子棒取向）**：在正方形视窗 $[-1, 1]^2$ 内，底层渲染模拟正交偏振片透射光强 $I(x_1, x_2) = \sin^2(2\Theta(x_1, x_2))$ 形成的经典黑十字四叶亮斑（Schlieren 纹影织构），上层稀疏叠加双头小圆柱棒图标代表分子指向矢场 $\mathbf{n}(x)$ 绕拓扑度 $+1$ 缺陷中心的径向辐射排布。
  - **子图 (d)（右下，三维液晶球心刺猬点缺陷 $\mathbf{n}_*(x) = x/|x|$）**：剖开的三维透明单位球 $B_1^3(0)$（球面外侧标出区域边界单位外法向 $\boldsymbol{\nu}$），内部按球层排列三维圆锥/棒状指向矢 $\mathbf{n}_*(x) = \frac{x}{|x|}$ 从原点球心向四面八方辐射刺出，背景热力云图展示能量密度 $\frac{1}{2}|\nabla\mathbf{n}_*|^2 = \frac{1}{|x|^2}$（球心高亮金白，但总积分能量有限 $\mathcal{E} = 4\pi < \infty$）。

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a)：在环面参数域 $[0, 2\pi]^2$ 上取扭曲同伦初值 $u_0(\theta_1, \theta_2) = (\theta_1 + 0.6\sin\theta_1\cos\theta_2,\ \theta_2 + 0.5\cos(2\theta_1))$，演化线性化环面热流至稳态恒等自同构 $u_\infty(\theta_1, \theta_2) = (\theta_1, \theta_2)$。
  - 子图 (b)：在单位球面 $S^2$ 上展示共形膨胀映射族 $\mathbf{n}_\lambda\ (\lambda = 1.0 \to 0.35)$ 把球面经纬网向一极滑移聚集的立体经纬网格图。
  - 子图 (c)：平面涡旋/逃逸指向矢场 $\mathbf{n}(x_1, x_2) = (\sin\chi(r)\cos\theta, \sin\chi(r)\sin\theta, \cos\chi(r))$（$\chi(r) = 2\arctan(2r)$），模拟偏振透射率 $I = \sin^4\chi(r)\sin^2(2\theta)$ 绘制真实光学四叶十字黑刷纹影。
  - 子图 (d)：三维网格 $r \in [0.12, 1.0]$ 上精确采样 $\mathbf{n}_*(x) = x/|x|$，外球面标注 $\boldsymbol{\nu} = x$（在单位球边界上恰有锚定 $\mathbf{n}_*|_{\partial B_1} = \boldsymbol{\nu}$）。

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 严格区分符号：液晶指向矢一律标 $\mathbf{n}(x) \in S^2$，外球面边界单位外法向标 $\boldsymbol{\nu}$；靶曲率标注 $K_N \le 0$（测地散开阻尼）vs $K_{S^2} = +1 > 0$（测地汇聚失稳），张力场 $\tau(u) = (\Delta_g u)^\top$，刺猬能量 $\mathcal{E}(\mathbf{n}_*; B_1^3) = 4\pi$。
  - **图注（Caption）**：**图 22.5** 流形间调和映照热流的靶曲率生死二分法与向列相液晶拓扑缺陷。(a) 当靶流形截面曲率 $K_N \le 0$ 时，测地散开效应压制二次梯度非线性，热流将任意扭曲初值平滑松弛为同伦调和映照；(b) 当靶流形为正曲率球面 $S^2$ 时，测地汇聚诱发网格滑脱与局部能量冲顶；(c) 二维液晶正交偏振十字纹影（Schlieren 织构）与分子指向矢 $\mathbf{n}$ 绕排；(d) 三维单位球内满足 $-\Delta\mathbf{n} = |\nabla\mathbf{n}|^2\mathbf{n}$ 的有限能量刺猬点缺陷 $\mathbf{n}_*(x) = x/|x|$。

- **教学目标（Pedagogical Purpose）**：
  赋予 Eells–Sampson–Bochner 公式中抽象的黎曼曲率张量缩并项鲜活的弹性力学图像，并直观展现液晶物理中拓扑同伦群 $\pi_2(S^2) = \mathbb{Z}$ 如何强迫三维弱解长出孤立点奇点。

---

## 图 22.6：球极投影共形单瞬子族、能量集中尖峰与 Sacks–Uhlenbeck 气泡树（Bubble Tree）量子化剥离（`./img/fig_22_6.png`）

- **插入位置（Exact Location）**：
  `chap_22.md` 第 `§22.4` 节《当靶空间正弯曲且定义域为二维时》，紧接于**定理 22.4（Sacks–Uhlenbeck–Struwe–Parker 气泡树分解与能量量子化定理）**及其后【拓扑硕果】评注框之后。

- **视觉构图与子图布局（Composition & Layout）**：
  左右双联核心几何图解 `(a)(b)`：
  - **子图 (a)（左，球极投影共形单气泡能量密度尖峰演化与球极映射示意）**：下半部绘制横轴 $x_1 \in [-2.5, 2.5]$ 上的能量密度截面曲线 $e_\lambda(x_1, 0) = \frac{1}{2}|\nabla\mathbf{n}_\lambda|^2 = \frac{4\lambda^2}{(\lambda^2 + x_1^2)^2}$，对比三个共形尺度 $\lambda = 1.0$（平缓宽钟形，浅蓝）、$\lambda = 0.45$（中等陡峰，群青）、$\lambda = 0.18$（锐利冲天针尖，深洋红），各曲线下方填涂半透明色块并共同标注“阴影积分总能量恒等于 $\mathcal{E}(\mathbf{n}_\lambda) \equiv 4\pi$！”；右上方嵌入精致的球极立体投影几何小图（复平面 $\mathbb{R}^2$ 上半径 $\lambda$ 的小圆经射影线映射到单位球面 $S^2$ 赤道，展示 $\lambda \downarrow 0$ 时小圆浓缩进原点却依然完整覆盖整颗 $S^2$）。
  - **子图 (b)（右，黎曼曲面上的 Sacks–Uhlenbeck 多尺度气泡树 Bubble Tree 几何解剖）**：底层绘制一张亏格为 $1$ 的绿色光滑基底黎曼曲面 $\Sigma^2$（代表弱极限调和映照 $u_\infty$），在能量集中点 $p_1 \in \Sigma^2$ 处向上拉出一根极细的半透明灰白色共形圆环长颈（标注 `零能量连接颈 Neck: E → 0`），顶部托起第一颗饱满的蔚蓝色调和球面主气泡 $\omega_1 : S^2 \to N$（标注 `主气泡 ω₁, E(ω₁) = 4π|deg(ω₁)|`）；进而在 $\omega_1$ 的北极点以及侧面两点处再次长出更细的次级颈部，托起两颗琥珀金色的次级子气泡 $\omega_{1,1},\ \omega_{1,2} : S^2 \to N$！右侧配以简洁的树状图拓扑节点（根节点 $u_\infty \to$ 一级节点 $\omega_1 \to$ 二级叶节点 $\omega_{1,1}, \omega_{1,2}$）及能量守恒公式 $\lim \mathcal{E}(u_k) = \mathcal{E}(u_\infty) + \sum \mathcal{E}(\omega_j)$。

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a)：精确解析单瞬子公式 (22.23) 在 $x_0 = (0,0)$ 处的径向能量密度 $e_\lambda(r) = \frac{4\lambda^2}{(\lambda^2 + r^2)^2}$（注意二维面积分 $\int_0^\infty \frac{4\lambda^2}{(\lambda^2+r^2)^2} 2\pi r\,dr = 4\pi$），取 $\lambda \in \{1.0, 0.45, 0.18\}$ 绘制，峰值分别为 $4.0,\ 19.75,\ 123.46$（可用截断或双轴清晰展示冲顶趋势）。
  - 子图 (b)：采用光滑拼接隐式旋转/参数曲面生成基底环面局部片 + 双曲颈部连接管 + 球面气泡 $\omega_1$（半径 $0.7$）+ 两颗子球面气泡 $\omega_{1,1}, \omega_{1,2}$（半径 $0.35$），渲染柔和漫反射光照与等温经纬网格线。

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：共形尺度 $\lambda \downarrow 0$，能量密度 $e_\lambda(x) = \frac{1}{2}|\nabla\mathbf{n}_\lambda|^2 \rightharpoonup^* 4\pi\delta_0$，量子化最小球面能量 $\mathcal{E}_{\min} = 4\pi$；集中奇点 $p_1 \in \mathcal{S}$，背景极限 $u_\infty : \Sigma^2 \to N$，调和球面气泡 $\omega_1, \omega_{1,1}, \omega_{1,2} : S^2 \to N$，零能量颈部（Neck Region）。
  - **图注（Caption）**：**图 22.6** 二维共形尺度不变性与 Sacks–Uhlenbeck 能量量子化气泡树分解。(a) 球极投影单瞬子族 $\mathbf{n}_\lambda$ 在 $\lambda \downarrow 0$ 时除原点外处处收敛于北极常值，但全部 $4\pi$ 拓扑能量向原点无限浓缩为 Dirac 尖峰；(b) 一般紧致黎曼曲面上调和映照序列紧性失效的完整多尺度气泡树（Bubble Tree）图景：母曲面背景解 $u_\infty$ 与各级调和球面气泡 $\omega_j$ 由渐近零能量细颈相连，总能量与二维同调类严格无损守恒。

- **教学目标（Pedagogical Purpose）**：
  将现代几何分析最核心的紧性破缺范式——“共形不变性 $\implies$ 气泡浓缩 $\implies$ 球面拓扑量子剥离 $\implies$ 无能量损失气泡树重构”视觉化为读者终生难忘的几何图腾。

---

## 图 22.7：二维圆盘 $S^2$ 液晶调和映照热流有限时间爆破、自相似气泡坍缩与 $4\pi$ 能量剥离数值模拟（`./img/fig_22_7.png`）

- **插入位置（Exact Location）**：
  `chap_22.md` 第 `§22.4` 节末尾，紧接于《二维调和映照热流的有限时间爆破（Chang–Ding–Ye）与数值实验》Python 求解器代码块之后。

- **视觉构图与子图布局（Composition & Layout）**：
  三联高精度数值实验结果图 `(a)(b)(c)`（直接对应 `outline.md` 计算交付物 `sec22_03_liquid_crystal_harmonic_map_flow.py`）：
  - **子图 (a)（左上，物理空间极角剖面 $\psi(r, t)$ 向原点陡立演化）**：横轴为径向坐标 $r \in [0, 1.0]$（附原点 $[0, 0.03]$ 对数/局部放大插图窗），纵轴为球面极角 $\psi(r, t)/\pi \in [0, 1.45]$。按时间推进顺序（从浅蓝、湖蓝、紫红到爆破前夕 $t \uparrow T_*$ 的深绯红）绘制 6 条时刻切片曲线：初始光滑抛物轮廓 $\psi_0(r) = 1.35\pi\,r(2-r)$ 在原点附近越来越陡，最终在 $r = 0$ 处拉出一道高度从 $0$ 瞬间跨越 $\pi$ 的垂直边界层阶梯！同时用浅灰色虚线画一条欠包裹对比初值（$\psi_b = 0.75\pi < \pi$）平稳收敛到光滑稳态弧线的对照轨迹。
  - **子图 (b)（右上，动态吹胀显微镜下的自相似普适坍缩 $\psi(\lambda(t)y, t)$ vs $y = r/\lambda(t)$）**：横轴为动态重标度无量纲半径 $y = r / \lambda(t) \in [0, 12]$（其中 $\lambda(t) = 2 / \partial_r\psi(0, t)$ 跨越 $\lambda = 0.08,\ 0.015,\ 0.003,\ 0.0002$ 四个数量级！），纵轴为 $\psi/\pi \in [0, 1.4]$。不同时刻的重标度数值曲线在内层 $y \in [0, 8]$ 上**分毫不差地重叠坍缩**到同一条黑色粗虚线理论主曲线——球极投影单气泡解析解 $\psi_{\mathrm{bubble}}(y) = 2\arctan(y)$（渐近水平线 $\psi/\pi = 1.0$）！
  - **子图 (c)（下，跨栏宽幅图：动态尺度 $\lambda(t)$ 坍缩与 $4\pi$ 能量剥离台阶）**：左纵轴绘制总圆盘能量 $\mathcal{E}(t; B_1)$（蓝色实线，平缓单调微降）与挖除原点微圆盘 $B_{\delta}(0)\ (\delta = 0.03)$ 后的**外部区域能量** $\mathcal{E}(t; B_1 \setminus B_\delta)$（珊瑚红实线）：当时间逼近有限爆破时刻 $T_* \approx 0.078$ 时，外部能量曲线突然发生悬崖式垂直跌落，竖直双箭头精确标出跌落幅度 **$\Delta\mathcal{E} = 4\pi \approx 12.5664$**（恰为一颗单度调和球面气泡的全部能量被吸入原点针尖 $B_\delta$ 内！）；右纵轴用金色点划线同步绘制瞬时气泡尺度 $\lambda(t)$ 在有限时刻 $T_*$ 撞击零轴的坍缩轨迹。

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 直接运行正文 `§22.4` 给出的 `simulate_equivariant_harmonic_map_blowup(psi_b=1.35 * np.pi, M=400, t_end=0.15)`：
    控制方程为 $\partial_t \psi = \partial_r^2\psi + \frac{1}{r}\partial_r\psi - \frac{\sin(2\psi)}{2r^2}$，$r \in (0, 1)$，边界条件 $\psi(0,t) = 0,\ \psi(1,t) = 1.35\pi$，初值 $\psi(r, 0) = 1.35\pi\,r(2 - r)$，加密网格 $r_j = (j/400)^3\ (j=0,\dots,400,\ \Delta r_{\min} = 1.56\times 10^{-8})$。
  - 在数值历史序列中提取 $\lambda(t) \in \{0.25,\ 0.08,\ 0.02,\ 0.004,\ 0.0008,\ 0.0002\}$ 对应的 6 个时刻绘制子图 (a)(b)，并在每个保存时刻同步积分外部能量 $\mathcal{E}_{\mathrm{ext}}(t) = \pi\int_{\delta}^1 \big((\partial_r\psi)^2 + \frac{\sin^2\psi}{r^2}\big) r\,dr\ (\delta = 0.03)$ 绘制子图 (c)（如果继续用冲击捕获/拓扑切除重启动演化 $t > T_*$，总能量在 $T_*$ 后接续沿着跌落 $4\pi$ 后的光滑衰减分支平滑收敛至稳态能量 $\mathcal{E}(\psi_\infty)$，对应边界角 $-0.35\pi$ 的反向欠包裹解，可在 $t > T_*$ 用点线画出拓扑跨奇点延拓分支！）。

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 坐标轴与标注：$r$，$\psi(r,t)/\pi$，重标度坐标 $y = r/\lambda(t)$，理论单气泡主曲线 $2\arctan(y)$，有限爆破时刻 $T_*$，气泡特征宽度 $\lambda(t) = \frac{2}{\partial_r\psi(0,t)} \downarrow 0$，量子化能量剥离量 $\Delta\mathcal{E} = 4\pi$。
  - **图注（Caption）**：**图 22.7** 二维圆盘上 $S^2$ 液晶调和映照热流（Chang–Ding–Ye 模型）的有限时间气泡爆破数值实验。(a) 超包裹初值（$\psi_b = 1.35\pi > \pi$）在有限时刻 $T_*$ 逼近原点垂直奇异阶跃（灰色虚线为 $\psi_b = 0.75\pi < \pi$ 无爆破光滑收敛对照）；(b) 按动态爆破尺度 $\lambda(t)$ 重标度后，跨越四个数量级的数值剖面完美坍缩至球极投影单瞬子解析解 $2\arctan(y)$；(c) 逼近 $T_*$ 时 $\lambda(t) \downarrow 0$，外部区域能量 $\mathcal{E}(t; B_1\setminus B_\delta)$ 精准剥离出一份 $4\pi \approx 12.57$ 的球面拓扑量子能量集中入原点。

- **教学目标（Pedagogical Purpose）**：
  用可独立运行的高精度科学计算将抽象的 Sacks–Uhlenbeck 共形吹胀极限、最小球面量子能量 $4\pi$ 与 Chang–Ding–Ye 二维有限时间爆破定理变成触手可及的定量实验曲线。
