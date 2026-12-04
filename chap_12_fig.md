# 第 12 章插图与可视化设计清单（chap_12_fig.md）

本文件详细规定《流形、场与演化：偏微分方程的物理图景、几何结构与计算实验》**第 12 章（变分法与椭圆弱解——Dirichlet 原理救赎、非均质复合介质与弹性组）**正文中全部 **8 幅**插图与科学计算可视化图板的规格参数，与 `chap_12.md` 中的占位块 `[图 12.1 占位]` 至 `[图 12.8 占位]` 严格一一对应。所有符号遵循全局唯一契约（如单位外法向统一记为 $\boldsymbol{\nu}$、泊松比记为 $\nu_{\mathrm{P}}$、实偏导记为 $\partial_{x_j}$）。

---

## 全章插图汇总总表

| 图号 | 插图标题 | 对应小节与插入位置 | 图件类型 | 推荐绘制方式 |
| :--- | :--- | :--- | :--- | :--- |
| **图 12.1** | Weierstrass 变分尖刺反例与能量下确界逃逸机制 | `§12.1`（紧接于公式 `(12.4)` 及其不可达矛盾论证之后） | 几何原理图 / 解析函数演化图 | `./img/fig_12_1.png`（已生成） |
| **图 12.2** | 变分直接法的三步几何闭环与 Mazur 凸集弱下半连续性 | `§12.1`（紧接于**定理 12.1** 证明之后） | 几何原理图 | `./img/fig_12_2.png`（已生成） |
| **图 12.3** | 不连续复合介质内部界面的通量守恒盒与电流“斯涅尔折射定律” | `§12.2`（紧接于**命题 12.1** 证明之后） | 物理机制图 / 几何原理图 | `./img/fig_12_3.png`（已生成） |
| **图 12.4** | 100:1 四象限棋盘格与随机夹杂复合介质渗流有限元模拟 | `§12.2`（紧接于 `solve_checkerboard_p1_fem` 代码剖析之后） | 数值模拟可视化 | `./img/fig_12_4.png`（已生成） |
| **图 12.5** | 对称正交投影 vs 非对称风场扭曲下的 Lax–Milgram 斜投影几何 | `§12.3`（紧接于非对称 Céa 引理与高 Péclet 边界层透视之后） | 几何原理图 + 1D 数值对比图 | SVG 几何矢量 + `NumPy`/`Matplotlib` 精确差分/SUPG 对比曲线 |
| **图 12.6** | Fredholm 择一性的几何图像——非共振双射与共振零空间正交投影条件 | `§12.4`（紧接于**推论 12.1** 证明之后） | 几何原理图 / 物理机制图 | SVG 精确几何分解图 + `Matplotlib` 受迫本征模演化对比 |
| **图 12.7** | 无穷小变形张量分解——纯应变、刚体旋转核空间与 Korn 不等式几何 | `§12.4`（紧接于**定理 12.7** 之后） | 几何原理图 / 固体力学机制图 | Mathematica / SVG 矢量几何形变网图 |
| **图 12.8** | 带圆孔二维弹性悬臂梁形变场与孔缘 von Mises 应力集中有限元模拟 | `§12.4`（紧接于 `solve_cantilever_hole_elasticity` 代码剖析之后） | 数值模拟可视化 | Python (`SciPy` Delaunay 向量 $P_1$ FEM + `Matplotlib` `tripcolor`，`sec12_04_elasticity_cantilever_korn.py`) |

---

## 图 12.1：Weierstrass 变分尖刺反例与能量下确界逃逸机制（`./img/fig_12_1.png`）

- **插入位置（Exact Location）**：
  `chap_12.md` 第 `§12.1` 节（`### 12.1.1`），紧接于精确积分公式 `(12.4)` 及其在 $C^1([-1,1])$ 中无法取到最小值的矛盾论证段落之后。
- **视觉构图与子图布局（Composition & Layout）**：
  横向并排双联子图 `(a)` 与 `(b)`（整体宽高比 `16:6.5`，白底清爽出版风格）：
  - **子图 `(a)`（函数形态阶跃化）**：展示区间 $x \in [-1, 1]$ 上四条光滑反正切过渡曲线 $u_\varepsilon(x)$（对应 $\varepsilon = 0.50, 0.15, 0.04, 0.008$，配色从浅蓝渐变为深钴蓝，线宽递增），叠加红色虚线绘制逐点极限阶跃函数 $u_0(x) = \operatorname{sgn}(x)$（在 $(0, -1), (0, 0), (0, 1)$ 处用空心/实心圆圈精确标示间断跳变 $[u_0]_{x=0} = 2$）。用灰色半透明竖向窄带高亮标示原点过渡层 $|x| \le \varepsilon$。
  - **子图 `(b)`（加权能量密度坍缩归零）**：在局部放大区间 $x \in [-0.6, 0.6]$ 上绘制对应的加权能量被积函数 $e_\varepsilon(x) := x^2 |u_\varepsilon'(x)|^2$，曲线下方填充半透明暖橙色阴影以直观代表积分面积 $J[u_\varepsilon]$；同时用浅灰色细虚线画出退化抛物线权重包络 $\sigma(x) = x^2$。右上角嵌入一个精巧的小内插图（Inset），在对数坐标下绘出 $J[u_\varepsilon]$ 随 $\varepsilon \in [10^{-3}, 1]$ 的精确曲线与渐近斜线 $\frac{2}{\pi}\varepsilon$，直指原点 $(0,0)$ 空心不可达圆点。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 解析函数族：$u_\varepsilon(x) = \frac{\arctan(x/\varepsilon)}{\arctan(1/\varepsilon)}$，$x \in [-1, 1]$，空间采样点数 $M = 4001$（原点附近加密采样以精准解析 $\varepsilon = 0.008$ 峰值）。
  - 加权能量密度解析式：
    $$e_\varepsilon(x) = x^2 |u_\varepsilon'(x)|^2 = \frac{1}{[\arctan(1/\varepsilon)]^2}\frac{\varepsilon^2 x^2}{(x^2 + \varepsilon^2)^2},$$
    注意其在 $x = \pm\varepsilon$ 处达到峰值 $e_\varepsilon(\pm\varepsilon) = \frac{1}{4[\arctan(1/\varepsilon)]^2} \approx \frac{1}{\pi^2} \approx 0.1013$（峰值高度恒定有界，而双峰宽度随 $\varepsilon \downarrow 0$ 线性收缩至零，故曲线下面积严格归零！）。
  - 总能量精确值公式：$J[u_\varepsilon] = \frac{\varepsilon}{\arctan(1/\varepsilon)} - \frac{\varepsilon^2}{(1+\varepsilon^2)[\arctan(1/\varepsilon)]^2}$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 `(a)` 横轴 `$x$`，纵轴 `$u_\varepsilon(x)$`，图例标注 `$\varepsilon = 0.50, 0.15, 0.04, 0.008$` 及极限 `$u_0(x) = \operatorname{sgn}(x) \notin C^1([-1,1])$`，双向箭头标示过渡层宽度 `$2\varepsilon$`。
  - 子图 `(b)` 横轴 `$x$`，纵轴 `$x^2 |u_\varepsilon'(x)|^2$`，峰值位置标注 `$x = \pm\varepsilon$`，阴影面积标注 `$J[u_\varepsilon] \sim \frac{2}{\pi}\varepsilon \to 0$`，原点处引出箭头标注 `退化盲区 $\sigma(0)=0$`。
  - **图注（Caption）**：**图 12.1 Weierstrass 变分尖刺反例（1870）的几何解剖。** (a) 光滑容许函数族 $u_\varepsilon(x) = \arctan(x/\varepsilon)/\arctan(1/\varepsilon)$ 满足边值 $u_\varepsilon(\pm 1)=\pm 1$，当 $\varepsilon \downarrow 0$ 时在原点撕裂为不连续阶跃函数 $\operatorname{sgn}(x)$；(b) 尽管原点处斜率 $|u_\varepsilon'(0)| \sim \frac{2}{\pi\varepsilon} \to +\infty$ 剧烈发散，但退化权重 $x^2$ 将能量被积函数 $x^2|u_\varepsilon'(x)|^2$ 的峰值死死压制在 $\approx \pi^{-2}$ 以下，双峰宽度按 $O(\varepsilon)$ 坍缩使总能量下确界 $\inf_{\mathcal{A}} J = 0$ 在 $C^1([-1,1])$ 乃至 $W^{1,1}(-1,1)$ 中永远不可达。
- **教学目标（Pedagogical Purpose）**：
  让读者一眼看穿“下确界存在 $\neq$ 最小值可达”的几何真相，同时直观理解一致椭圆下界 $\theta > 0$（封死 $\sigma(0)=0$ 退化漏斗）与完备 Sobolev 空间为何是救赎 Dirichlet 原理缺一不可的先决条件。

---

## 图 12.2：变分直接法的三步几何闭环与 Mazur 凸集弱下半连续性（`./img/fig_12_2.png`）

- **插入位置（Exact Location）**：
  `chap_12.md` 第 `§12.1` 节（`### 12.1.2`），紧接于**定理 12.1（变分直接法抽象存在唯一性定理）**完整证明之后。
- **视觉构图与子图布局（Composition & Layout）**：
  左右双联对比原理图 `(a)` 与 `(b)`（宽高比 `16:7`）：
  - **子图 `(a)`（一致凸泛函的三步闭环与 Mazur 超平面锁死机制）**：绘制三维透视碗状旋转抛物面代表无穷维自反空间 $V$ 上的强制凸泛函上图 $\operatorname{epi}(J) = \{(u, t) : t \ge J[u]\}$。① **强制性**：水平截平面 $t = J[u_0]$ 截出有界闭凸下水平集 $S_c \subset \overline{B_R(0)}$（深蓝色椭圆环标注“强制碗壁锁死 $\|u_k\|_V \le R$”）；② **弱紧性**：极小化点列 $\{u_k\}$ 沿螺旋带高频微纹的路径向中心汇聚（虚线箭头标示弱收敛 $u_k \rightharpoonup u_*$）；③ **Mazur 凸闭性**：在碗底 $(u_*, J[u_*])$ 及侧壁画出两张半透明金色支撑切超平面（闭半空间），标明高频脉动余项 $w_k$ 只能产生正能量抬升 $+\frac{\theta}{2}\|\nabla w_k\|_{L^2}^2 \ge 0$，绝不可能穿透支撑超平面掉到碗底下方。
  - **子图 `(b)`（反面对照：非凸双阱泛函的高频锯齿能量逃逸）**：上半部分画出非凸双阱势密度 $W(p) = (p^2 - 1)^2$（在斜率 $p = -1$ 与 $p = +1$ 处有两个零能量阱底，而在平均斜率 $p = 0$ 处高耸着局部势垒 $W(0) = 1$！）；下半部分画出区间 $[0,1]$ 上斜率严格在 $\pm 1$ 之间高频折返的锯齿波序列 $u_k(x)$（$k = 2, 6, 18$），其振幅 $\frac{1}{2k} \to 0$ 弱收敛于水平零线 $u_* \equiv 0$，但每一步泛函值 $J_{\mathrm{nc}}[u_k] \to 0 < 1 = J_{\mathrm{nc}}[0]$，弱下半连续性彻底破裂！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 `(a)` 碗面示意图参数化：$z(x,y) = 0.6(x^2 + 1.4 y^2) + 0.2$，极小化点列轨迹 $x_k = 1.2 k^{-0.6}\cos(1.7k),\ y_k = 1.0 k^{-0.6}\sin(1.7k),\ z_k = z(x_k, y_k) + 0.35 e^{-0.15 k}$（附加代表高频梯度惩罚的正向抬升量），$k=1,\dots,12$。
  - 子图 `(b)` 双阱曲线 $W(p) = (p^2 - 1)^2$，$p \in [-1.6, 1.6]$（突出标注点 $(-1,0), (1,0)$ 与凸包络虚线 $W^{**}(p) = \max\{0, p^2-1\}^2$）；边界归零锯齿函数显式公式：
    $$u_k(x) = \frac{1}{k}\operatorname{dist}(kx, \mathbb{Z}), \qquad x \in [0, 1], \quad k \in \{2, 6, 18\},$$
    满足 $|u_k'(x)| = 1$ a.e.，对应的精确泛函值 $J_{\mathrm{nc}}[u_k] = \int_0^1 \big((u_k')^2 - 1\big)^2 + u_k^2\,dx = \frac{1}{12 k^2} \to 0$（而极限函数 $J_{\mathrm{nc}}[0] = 1$）。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 `(a)` 标注三步序号：`① 强制性 $\|u_k\|_V \le R$`、`② 自反弱紧 $u_{k_j} \rightharpoonup u_*$`、`③ Mazur 凸闭集引理 $J[u_*] \le \liminf J[u_{k_j}]$`；支撑切面标注 `Hahn–Banach 闭半空间包络`。
  - 子图 `(b)` 标注双阱曲线 `$W(u') = ((u')^2 - 1)^2$`、局部极大点 `$(0, 1)$`、锯齿序列 `$u_k \rightharpoonup 0$ 于 $W^{1,4}_0(0,1)$`、违背不等式警示红框 `$J_{\mathrm{nc}}[0] = 1 > 0 = \lim_{k\to\infty} J_{\mathrm{nc}}[u_k]$`。
  - **图注（Caption）**：**图 12.2 现代变分直接法的几何闭环与凸性的决定性角色。** (a) 在自反空间闭凸集上，强制性锁住有界点列、弱紧性抽出弱极限 $u_*$，而 Mazur 引理利用闭半空间交集保证凸泛函上图对弱拓扑封闭，粉碎一切高频能量投机；(b) 当梯度能量非凸（如双阱晶体相变泛函）时，斜率交替取 $\pm 1$ 的锯齿波列在弱收敛于零函数的同时维持零微结构能量，导致弱下半连续性失效。
- **教学目标（Pedagogical Purpose）**：
  将泛函分析中原本抽象难懂的“弱拓扑、自反性、Mazur 引理、弱下半连续性”彻底视觉化为直观的几何碗壁、支撑切平面包络与锯齿微结构对比。

---

## 图 12.3：不连续复合介质内部界面的通量守恒盒与电流“斯涅尔折射定律”（`./img/fig_12_3.png`）

- **插入位置（Exact Location）**：
  `chap_12.md` 第 `§12.2` 节（`### 12.2.2`），紧接于**命题 12.1（复合介质弱解的自然界面传输条件与电流斯涅尔折射律）**证明之后。
- **视觉构图与子图布局（Composition & Layout）**：
  左右分栏高精度矢量物理-几何机制图 `(a)` 与 `(b)`（宽高比 `16:6.8`）：
  - **子图 `(a)`（骑跨界面的虚功检验探针药盒）**：斜向光滑曲线表示内部介质分界面 $\Sigma$，左下方浅暖灰区域为低导介质 $\Omega_1$（电导率 $a_1$），右上方浅青蓝区域为高导介质 $\Omega_2$（电导率 $a_2 = 4 a_1$）。在界面上画出一只虚线轮廓的紧支检验函数支集“扁药盒” $\operatorname{supp}(v) \Subset \Omega$（叠加半透明钟形等值环表示 $v \in C_c^\infty(\Omega)$），精确标出从 $\Omega_1$ 指向 $\Omega_2$ 的**单位法向量 $\boldsymbol{\nu}$**（严禁写为 $\mathbf{n}$！）以及 $\Omega_2$ 一侧指向界面的外法向 $-\boldsymbol{\nu}$，展示两侧高斯散度面积分如何在 $\Sigma$ 上面对面相抵导出 $[A\nabla u\cdot\boldsymbol{\nu}]_\Sigma = 0$。
  - **子图 `(b)`（等势线折角与通量流线的正切斯涅尔折射几何）**：以水平分界面 $\Sigma$（下侧 $\Omega_1: a_1 = 1$，上侧 $\Omega_2: a_2 = 4$，竖直向上单位法向 $\boldsymbol{\nu}$）为中心放大展示两组正交曲线族：
    1. 灰色细实线绘制**等势线簇 $u(x) = \text{const}$**，在穿过 $\Sigma$ 时连续不断裂（$[u]_\Sigma = 0$）但发生清脆折角；
    2. 醒目的深红/深蓝带箭头实线绘制**物理通量流线 $\mathbf{J} = -a\nabla u$**，从下侧以入射角 $\theta_1 = 25^\circ$ 斜射向界面交点 $P$，进入上侧高导介质后急剧向切向偏折至折射角 $\theta_2 = \arctan(4\tan 25^\circ) \approx 61.8^\circ$！在交点 $P$ 处精确画出两侧通量矢量的直角三角形正交分解：水平虚线投影展示切向跳变 $J_\tau^{(2)} / J_\tau^{(1)} = a_2 / a_1 = 4$，竖直虚线投影展示法向严格等长 $J_{\boldsymbol{\nu}}^{(2)} = J_{\boldsymbol{\nu}}^{(1)}$！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 界面精确分片线性解析场（水平界面 $x_2 = 0$，$a_1 = 1.0$ 于 $x_2 < 0$，$a_2 = 4.0$ 于 $x_2 > 0$）：
    取切向电场梯度 $E_\tau = -\partial_{x_1} u = 1.0$，法向通量 $J_{\boldsymbol{\nu}} = 2.1445$（对应 $\theta_1 = 25^\circ$，因 $\tan 25^\circ \approx 0.4663 = 1.0 / 2.1445$）：
    $$u(x_1, x_2) = \begin{cases} -x_1 - 2.1445\,x_2, & x_2 \le 0, \\ -x_1 - 0.5361\,x_2, & x_2 > 0. \end{cases}$$
  - 通量矢量精确值：下侧 $\mathbf{J}^{(1)} = (1.0,\ 2.1445)^\top$（$\theta_1 = 25.0^\circ$），上侧 $\mathbf{J}^{(2)} = (4.0,\ 2.1445)^\top$（$\theta_2 = \arctan(4\tan 25^\circ) = 61.80^\circ$）。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 界面标注 `$\Sigma$`，两侧介质标注 `$\Omega_1\ (a_1)$` 与 `$\Omega_2\ (a_2 = 4 a_1)$`，法向量严格标注 `$\boldsymbol{\nu}$` 与 `$-\boldsymbol{\nu}$`，药盒标注 `$\operatorname{supp}(v) \Subset \Omega$`。
  - 交点 $P$ 处标注夹角弧线 `$\theta_1$` 与 `$\theta_2$`、等式框 `$[u]_\Sigma = 0 \implies \nabla_\tau u^{(1)} = \nabla_\tau u^{(2)}$`、`$J_{\boldsymbol{\nu}}^{(1)} = J_{\boldsymbol{\nu}}^{(2)}$` 以及核心折射公式 `$\dfrac{\tan\theta_1}{\tan\theta_2} = \dfrac{a_1}{a_2}$`。
  - **图注（Caption）**：**图 12.3 散度型弱形式自动蕴含的自然界面跳跃定律与电流/渗流“斯涅尔折射”。** (a) 支集横跨内部界面 $\Sigma$ 的光滑检验函数 $v \in C_c^\infty(\Omega)$ 将两侧子域的高斯散度边界项面对面耦合，无需人为附加缝合条件即导出法向通量连续 $[A\nabla u\cdot\boldsymbol{\nu}]_\Sigma = 0$；(b) 各向同性跳变界面（$a_2 / a_1 = 4$）两侧的精确矢量分解：切向梯度连续与法向通量守恒共同驱动流线在进入高导介质时按正切比定律 $\tan\theta_2 = (a_2/a_1)\tan\theta_1$ 急剧向界面切向偏折。
- **教学目标（Pedagogical Purpose）**：
  直观打通偏微分方程弱解理论与电动力学/水文地质学物理直觉，让读者永远记住弱形式为何天然适配不连续复合介质，以及正切折射律与光学正弦折射律的几何差异。

---

## 图 12.4：100:1 四象限棋盘格与随机夹杂复合介质渗流有限元模拟（`./img/fig_12_4.png`）

- **插入位置（Exact Location）**：
  `chap_12.md` 第 `§12.2` 节（`### 12.2.4`），紧接于 `solve_checkerboard_p1_fem` 核心 Python 代码片段与十字角点奇异通量剖析段落之后（对应大纲交付物 `sec12_02_checkerboard_interface_fem.py`）。
- **视觉构图与子图布局（Composition & Layout）**：
  三联高精度有限元数值模拟结果图板 `(a)`、`(b)`、`(c)`（横向三列布局，整体宽高比 `18:6`）：
  - **子图 `(a)`（100:1 四象限棋盘格全局电势与通量漏斗）**：在 $\Omega = [0,1]^2$ 上用双色调半透明底色区分高导象限（左下 $[0,0.5]^2$ 与右上 $[0.5,1]^2$，$a_{\mathrm{high}} = 100$）和低导象限（左上与右下，$a_{\mathrm{low}} = 1$）。叠加绘制 25 条黑色等势线 $u_h = \text{const}$（清晰可见在 $x_1=0.5$ 与 $x_2=0.5$ 界面处发生剧烈折角，且密集挤在低导象限内！），并用流线宽度/颜色正比于通量模长 $|\mathbf{J}_h| = a(x)|\nabla u_h|$ 的流线簇展示电流如何从左电极涌入左下高导块、像沙漏瓶颈一样高度汇聚穿过中心十字鞍点 $(0.5, 0.5)$、再注入右上高导块直奔右电极！
  - **子图 `(b)`（界面局部折射放大与中心奇异梯度标度验证）**：上半框放大展示矩形窗口 $[0.35, 0.65] \times [0.15, 0.35]$（跨越竖直界面 $x_1 = 0.5$）内的三角形网格、分片常值通量矢量箭头与实测折射角验证；下半框以双对数坐标 $\ln |\nabla u_h|$ vs $\ln r$ 绘出沿对角线逼近中心奇点 $(0.5, 0.5)$ 时的有限元梯度模长，精准拟合理论 Kellogg 奇异幂律斜率 $r^{\gamma_1 - 1} = r^{-0.8731}$（其中 $\gamma_1 = \frac{4}{\pi}\arctan(0.1) \approx 0.1269$）。
  - **子图 `(c)`（砂浆-钢纤维随机复合夹杂渗流网络）**：在 $\Omega = [0,1]^2$ 低导砂浆基体（$a_{\mathrm{matrix}} = 1$）中随机嵌入 18 根细长椭圆高导钢纤维夹杂（$a_{\mathrm{fiber}} = 100$，长短轴比 $6:1$，固定随机种子 `seed=42` 互不重叠），展示 $P_1$ 有限元求出的等势线绕避与高导纤维之间搭桥串联形成的蜿蜒“优先渗流高速通道（Preferential Percolation Channels）”。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 控制方程：$-\nabla\cdot(a(x)\nabla u) = 0$ 于 $\Omega = (0,1)^2$；左边界 $x_1 = 0$ 本质条件 $u = 1$，右边界 $x_1 = 1$ 本质条件 $u = 0$；上下边界 $x_2 \in \{0, 1\}$ 自然绝热条件 $a\nabla u\cdot\boldsymbol{\nu} = 0$。
  - 网格参数：子图 `(a)(b)` 采用偶数剖分 $N = 200$（共 $80,000$ 个贴合 $x_1=0.5, x_2=0.5$ 界面的直角三角形单元，自由度 $40,401$）；子图 `(c)` 采用分辨率 $N = 240$ 网格（或局部界面自适应三角网）。
  - 材料参数：$a_{\mathrm{high}} = 100.0$，$a_{\mathrm{low}} = 1.0$；理论角点奇异指数 $\gamma_1 = \frac{4}{\pi}\arctan(\sqrt{1/100}) \approx 0.12690$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 坐标轴 `$x_1$`, `$x_2$`；电极标注 `$u=1$`（左）与 `$u=0$`（右），上下边标注 `$a\nabla u\cdot\boldsymbol{\nu} = 0$`；色标条（Colorbar）分别标注电势 `$u_h$` 与归一化通量强度 `$|\mathbf{J}_h| = |-a(x)\nabla u_h|$`。
  - 子图 `(b)` 双对数图明确标注实测数据点与虚线理论斜率 `$|\nabla u| \propto r^{\gamma_1 - 1}\ (\gamma_1 \approx 0.127)$`。
  - **图注（Caption）**：**图 12.4 极端电导率跳变（$100:1$）复合介质渗流弱解的 $P_1$ 有限元数值实验。** (a) 四象限棋盘格介质中，等势线在十字界面处呈现尖锐折角，绝大部分通量经由中心交点 $(0.5,0.5)$ 形成强奇异汇流漏斗；(b) 跨竖直界面流线折射局部放大及逼近十字中心时梯度奇异性 $|\nabla u_h| \sim r^{-0.873}$ 的双对数标度验证；(c) 含随机取向高导纤维夹杂的复合基体中自发涌现的搭桥渗流网络。
- **教学目标（Pedagogical Purpose）**：
  用真实有限元计算印证“无需一行界面缝合代码即可精确捕捉不连续介质折射”，同时直观揭示十字交点处的非光滑奇异梯度，自然激发第 13 章 De Giorgi–Nash–Moser 粗糙椭圆正则性理论的求知欲。

---

## 图 12.5：对称正交投影 vs 非对称风场扭曲下的 Lax–Milgram 斜投影几何

- **生成文件路径**：`./img/fig_12_5.png`（矢量源文件 `./img/fig_12_5.html`）

- **插入位置（Exact Location）**：
  `chap_12.md` 第 `§12.3` 节（`### 12.3.2`），紧接于非对称版 Céa 引理与高 Péclet 数边界层几何透视引用块之后。
- **视觉构图与子图布局（Composition & Layout）**：
  左右并排双联图板 `(a)` 与 `(b)`（宽高比 `16:6.5`）：
  - **子图 `(a)`（Hilbert 空间中的正交投影 vs 风场斜投影几何）**：在三维透视空间中画出一张倾斜平面代表有限维离散子空间 $V_h \subset H$，平面上方悬浮一点代表连续真解 $u \in H$。
    1. 蓝色实心垂线与直角记号展示对称扩散形式 $B_s[u - u_h^{\mathrm{sym}}, v_h] = 0$ 诱导的**最短能量距离正交投影点** $u_h^{\mathrm{sym}}$（辅以同心蓝色能量椭球等值面相切于 $V_h$）；
    2. 橙红色倾斜直线展示加入反对称旋风算子 $A = -A^*$ 后非对称双线性型 $B[u - u_h, v_h] = 0$ 诱导的**斜投影落点** $u_h \in V_h$！用半透明淡绿色圆锥标出围绕 $u$ 的**Lax–Milgram 强制锐角锥**（半顶角 $\vartheta_{\max} = \arccos(\alpha / M) < \frac{\pi}{2}$，说明无论风多强，只要 $\alpha > 0$，斜投影射线绝不会平行于平面逃逸至无穷远，但当 $\mathrm{Pe} \gg 1$ 时锥角接近 $90^\circ$，落点 $u_h$ 被远远甩偏，几何放大比达 $M/\alpha$！）。
  - **子图 `(b)`（高 Péclet 数下游指数边界层与粗网格斜投影伪震荡对比）**：在 $x \in [0, 1]$ 上对比绘制一维强对流扩散方程 $-\varepsilon u'' + u' = 1$（$u(0)=u(1)=0$）的三条曲线：① 黑色粗实线为解析精确解（内部接近斜线 $u \approx x$，在 $x=1$ 附近厚度 $\delta \sim \varepsilon = 0.02$ 即 $\mathrm{Pe}=50$ 处陡峭跌落）；② 红色带圆点折线为粗网格 $N=12$（局部网格数 $\mathrm{Pe}_h = \frac{h}{2\varepsilon} \approx 2.08 > 1$）上的标准 $P_1$ Galerkin 解，呈现触目惊心的全场锯齿伪震荡；③ 翠绿色带方块折线为同一粗网格 $N=12$ 上引入最优流线迎风稳定化参数 $\tau_{\mathrm{opt}}$ 后的 SUPG 解，分毫不差全部命中黑色解析解节点！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 `(b)` 精确方程与参数：$-\varepsilon u''(x) + b u'(x) = 1$，$x \in (0,1)$，$u(0) = u(1) = 0$，取 $b = 1.0,\ \varepsilon = 0.02$（全局 $\mathrm{Pe} = 50$）；精确解析解公式：
    $$u(x) = x - \frac{e^{x/\varepsilon} - 1}{e^{1/\varepsilon} - 1}.$$
  - 粗网格剖分：$N = 12,\ h = 1/12$，网格 Péclet 数 $\mathrm{Pe}_h = \frac{b h}{2\varepsilon} = \frac{25}{12} \approx 2.0833 > 1$；标准 $P_1$ 刚度组装 vs 最优人工扩散修正 $\tilde{\varepsilon} = \varepsilon + \tau_{\mathrm{opt}} b^2$，其中 $\tau_{\mathrm{opt}} = \frac{h}{2b}(\coth\mathrm{Pe}_h - \mathrm{Pe}_h^{-1})$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 `(a)` 标注子空间平面 `$V_h \subset H$`、真解点 `$u$`、正交投影 `$u_h^{\mathrm{sym}}$`、斜投影 `$u_h$`、强制锥角 `$\cos\vartheta \ge \alpha/M$` 及误差放大关系 `$\|u - u_h\|_H \le \frac{M}{\alpha}\inf_{v_h}\|u - v_h\|_H$`。
  - 子图 `(b)` 横轴 `$x$`，纵轴 `$u(x)$`，标注出口边界层厚度 `$\delta \sim \varepsilon = \mathrm{Pe}^{-1}$`，图例清晰区分 `解析精确解 ($\mathrm{Pe}=50$)`、`标准 Galerkin ($N=12, \mathrm{Pe}_h=2.08 > 1$)`、`SUPG 迎风稳定化 ($N=12$)`。
  - **图注（Caption）**：**图 12.5 非对称风场扭曲下的 Lax–Milgram 斜投影几何与高 Péclet 数边界层现象。** (a) 反对称平流项破坏标量势能后，Galerkin 解从能量正交投影退变为受强制锥 $\cos\vartheta \ge \alpha/M$ 约束的斜投影；(b) 在强对流弱扩散（$\mathrm{Pe}=50$）下，解在下游出口处形成极薄指数边界层，粗网格（$\mathrm{Pe}_h > 1$）下大倾角斜投影将未分辨边界层误差放大为全场奇偶伪振荡，而 SUPG 流线迎风修正精确恢复单调无振荡节点解。
- **教学目标（Pedagogical Purpose）**：
  把 Lax–Milgram 定理中的抽象常数 $\alpha, M$ 转化为触手可及的投影几何倾角与计算流体力学高雷诺/高 Péclet 网格稳定性判据。

---

## 图 12.6：Fredholm 择一性的几何图像——非共振双射与共振零空间正交投影条件

- **生成文件路径**：`./img/fig_12_6.png`（矢量源文件 `./img/fig_12_6.html`）

- **插入位置（Exact Location）**：
  `chap_12.md` 第 `§12.4` 节（`### 12.4.1`），紧接于**推论 12.1（纯 Neumann 边值问题的总通量守恒相容性与商空间适定性）**完整证明之后。
- **视觉构图与子图布局（Composition & Layout）**：
  左右双联几何与物理对照图 `(a)` 与 `(b)`（宽高比 `16:6.8`）：
  - **子图 `(a)`（紧扰动算子的定义域-值域闭正交分解图）**：左边椭球/三维框表示定义域 $H^1_0(\Omega)$（或 $L^2(\Omega)$），竖直轴画出一维共振核空间直线 $\mathcal{N}(L) = \operatorname{span}\{\phi_0\}$，水平底面画出商正交补子空间 $\mathcal{N}(L)^\perp$；右边三维框表示目标空间，竖直轴画出伴随核空间直线 $\mathcal{N}(L^*) = \operatorname{span}\{\psi_0\}$（标注等维铁律 $\dim\mathcal{N}(L) = \dim\mathcal{N}(L^*) = d$），水平灰色阴影闭超平面画出闭值域 $\operatorname{Ran}(L) = \mathcal{N}(L^*)^\perp$！
    1. 画出绿色合法源向量 $f_{\mathrm{ok}} \in \mathcal{N}(L^*)^\perp$（严格躺在水平面内，$\langle f_{\mathrm{ok}}, \psi_0\rangle = 0$），通过逆映射箭头拉回左边一整条竖直平行仿射解直线 $u_{\mathrm{p}} + c\phi_0$（存在且相差任意自由驻波！）；
    2. 画出红色违禁源向量 $f_{\mathrm{bad}}$（斜向上方戳出水平面，$\langle f_{\mathrm{bad}}, \psi_0\rangle \neq 0$），标注“射出闭值域 $\operatorname{Ran}(L) \implies$ 稳态方程严格无解！”。
  - **子图 `(b)`（物理现场：一维共振腔受迫驱动的正交做功检验）**：上下两小栏对比区间 $[0, \pi]$ 上在第二本征值 $\lambda_2 = 4$ 处共振的边值问题 $-u'' - 4u = f(x)$（$u(0)=u(\pi)=0$，自由驻波模 $\phi_2(x) = \sin(2x)$ 用灰色正弦阴影绘出）：
    - 上小栏：施加与 $\phi_2$ 同相的不相容外力 $f_{\mathrm{bad}}(x) = \sin(2x)$（$\int_0^\pi f_{\mathrm{bad}}\phi_2\,dx = \frac{\pi}{2} > 0$，左半波向上推波峰、右半波向下推波谷，处处做正功！），绘出对应波动演化振幅包络随时间呈线性长期发散 $\propto t\sin(2x)$（无稳态解！）；
    - 下小栏：施加与 $\phi_2$ 正交的对称外力 $f_{\mathrm{ok}}(x) = \sin(x)$（$\int_0^\pi \sin(x)\sin(2x)\,dx = 0$，左右半波做功精确抵消！），绘出有界稳态特解 $u_{\mathrm{p}}(x) = -\frac{1}{3}\sin(x)$ 以及叠加不同自由模态振幅 $c \in \{-0.6, 0, +0.6\}$ 的稳态解簇 $u_{\mathrm{p}}(x) + c\sin(2x)$。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 `(b)` 精确解析式：$x \in [0, \pi]$，本征模 $\phi_2(x) = \sin(2x)$；
  - 正交源 $f_{\mathrm{ok}}(x) = \sin(x)$，稳态解簇 $u(x; c) = -\frac{1}{3}\sin(x) + c\sin(2x)$（验证：$-u'' - 4u = -\frac{1}{3}\sin x + \frac{4}{3}\sin x - c(4\sin 2x - 4\sin 2x) = \sin x$！）；
  - 共振源 $f_{\mathrm{bad}}(x) = \sin(2x)$，含时初边值问题 $\partial_t^2 U - \partial_x^2 U = \sin(2x)\cos(2t)$（零初值）的精确长期增长解 $U(x,t) = \frac{1}{4} t \sin(2t)\sin(2x)$，绘出 $t = \frac{\pi}{4}, \frac{5\pi}{4}, \frac{9\pi}{4}$ 三个时刻节节暴涨的波形切片。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 `(a)` 标注 `$\mathcal{N}(L)$`、`$\mathcal{N}(L^*)$`、闭超平面 `$\operatorname{Ran}(L) = \mathcal{N}(L^*)^\perp$`、仿射解集 `$u_{\mathrm{p}} + \mathcal{N}(L)$`、正交判据 `$\langle f, \psi\rangle = 0$`。
  - 子图 `(b)` 标注固有模态 `$\phi_2(x)=\sin(2x)$`、`净功 $\int_0^\pi f_{\mathrm{bad}}\phi_2\,dx > 0 \implies$ 共振发散无稳态`、`净功 $\int_0^\pi f_{\mathrm{ok}}\phi_2\,dx = 0 \implies$ 稳态解簇 $u_{\mathrm{p}} + c\phi_2$`。
  - **图注（Caption）**：**图 12.6 Fredholm 择一性定理的无穷维正交超平面几何与受迫腔体共振物理。** (a) 借助 Gårding 平移与 Rellich 紧嵌入，共振算子的值域严格闭且恰为伴随核空间的正交补 $\mathcal{N}(L^*)^\perp$；(b) 在共振频率 $\lambda_2=4$ 处，与固有驻波 $\sin(2x)$ 不正交的外力持续注入净功导致振幅无界增长（无稳态解），唯独正交外力保持能量收支平衡并容许一族相差自由驻波的稳态解。
- **教学目标（Pedagogical Purpose）**：
  彻底扫除学生对 Fredholm 择一性“为什么要和伴随零空间正交”的死记硬背，将算子值域闭合性与物理共振做功合二为一。

---

## 图 12.7：无穷小变形张量分解——纯应变、刚体旋转核空间与 Korn 不等式几何

- **生成文件路径**：`./img/fig_12_7.png`（矢量源文件 `./img/fig_12_7.html`）

- **插入位置（Exact Location）**：
  `chap_12.md` 第 `§12.4` 节（`### 12.4.3`），紧接于**定理 12.7（三维线性弹性混合边值问题与纯自由牵引边值问题适定性定理）**之后。
- **视觉构图与子图布局（Composition & Layout）**：
  上下或左右两联高精度固体力学几何示意图 `(a)` 与 `(b)`（宽高比 `16:7`）：
  - **子图 `(a)`（微元位移梯度的正交加性分解 $\nabla\mathbf{u} = e(\mathbf{u}) + \boldsymbol{\omega}(\mathbf{u})$）**：从左至右展示一个带正交网格纹的蓝色正方形弹性微元 $\delta x$ 的分解：
    1. 一般线性变形 $(\operatorname{Id} + \nabla\mathbf{u})\delta x$（变成倾斜旋转的平行四边形）$=$
    2. **对称应变 $e(\mathbf{u})$**（再细分为球张量各向同性体积膨胀 $\frac{1}{n}(\nabla\cdot\mathbf{u})I$ 与无迹偏张量纯菱形剪切 $e^{\mathrm{dev}}(\mathbf{u})$，用暖红色弹簧图标标注“改变键长与键角：弹性势能 $>0$！”）$+$
    3. **反对称无穷小刚体旋转 $\boldsymbol{\omega}(\mathbf{u})$**（微元整体逆时针刚性微转小角度 $\theta$，边长与直角丝毫未变，用冷灰色锁形图标标注“$\delta x^\top \boldsymbol{\omega}\delta x \equiv 0$：零应变能核方向！”）。
  - **子图 `(b)`（为什么局部不能各自乱转 + 边界约束维数生死对比）**：
    - 左侧展示一排 $4\times 2$ 相邻方形晶格：若强行令左格顺时针转、右格逆时针转（空间变化的 $\boldsymbol{\omega}(x)$），交界缝隙必然撕裂或挤压产生剧烈弯曲剪切应变（直观图解相容恒等式 $\partial_{x_k}\omega_{ij} = \partial_{x_j}e_{ik} - \partial_{x_i}e_{jk}$！）；
    - 右侧并排对比三维弹性块边界固定集 $\Gamma_D$ 的三种几何维数：① 单点钉死（$\dim=0,\ \mathcal{H}^2=0$，残留 3 个旋转自由度）；② 共线合页门轴焊死（$\dim=1,\ \mathcal{H}^2=0$，仍残留绕轴摆动的 1 个零能刚体模态！）；③ 二维小面片焊死（$\dim=2,\ \mathcal{H}^2(\Gamma_D) > 0$，由于非零反对称矩阵 $\operatorname{rank}(\mathbf{W}) \ge 2 \implies \dim\ker(\mathbf{W}) \le 1$，全部 6 个刚体自由度被一举清零，Korn 强制性生效！）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 `(a)` 2D 精确变形矩阵示例：取 $\nabla\mathbf{u} = \begin{bmatrix} 0.12 & 0.22 \\ -0.06 & 0.04 \end{bmatrix}$，分解为对称应变 $e(\mathbf{u}) = \begin{bmatrix} 0.12 & 0.08 \\ 0.08 & 0.04 \end{bmatrix}$ 与反对称自旋 $\boldsymbol{\omega}(\mathbf{u}) = \begin{bmatrix} 0 & 0.14 \\ -0.14 & 0 \end{bmatrix}$。
  - 子图 `(b)` 三维合页零模态公式：固定轴 $x_1=x_2=0$，刚体旋转场 $\mathbf{r}(x) = (-x_2, x_1, 0)^\top$ 满足 $e(\mathbf{r}) \equiv 0$ 且在直线上恒为零，但在任意正面积二维面片 $\Gamma_D$ 上不可能恒为零。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 `(a)` 清晰标注 `$\nabla\mathbf{u} = e(\mathbf{u}) + \boldsymbol{\omega}(\mathbf{u})$`、`$e_{ij} = \frac{1}{2}(\partial_{x_j}u_i + \partial_{x_i}u_j)$`、`$\omega_{ij} = \frac{1}{2}(\partial_{x_j}u_i - \partial_{x_i}u_j)$`、`应变能 $\mu|e|^2 + \frac{\lambda}{2}|\nabla\cdot\mathbf{u}|^2 > 0$` vs `零应变能`。
  - 子图 `(b)` 标注相容律公式 `$\partial_{x_k}\omega_{ij} = \partial_{x_j}e_{ik} - \partial_{x_i}e_{jk}$`，以及三种边界约束对比：`单点 ($\mathcal{H}^2=0$, 剩 3 零模)`、`门轴线 ($\mathcal{H}^2=0$, 剩 1 零模)`、`正面积面片 ($\mathcal{H}^2(\Gamma_D)>0$, 0 零模 $\implies$ Korn 强制！)`。
  - **图注（Caption）**：**图 12.7 线性弹性变形分解与 Korn 不等式的几何灵魂。** (a) 位移梯度正交分解为产生弹性恢复力的对称应变 $e(\mathbf{u})$ 与不储存任何势能的反对称无穷小刚体旋转 $\boldsymbol{\omega}(\mathbf{u})$；(b) 微积分相容律禁止无应变的局部差异化旋转，而三维表面上任意具有正二维面积的焊接面片 $\Gamma_D$（区别于单点或一维合页轴线）足以彻底杀灭 6 维刚体运动核空间 $\mathcal{R}$。
- **教学目标（Pedagogical Purpose）**：
  用最鲜活的连续介质晶格与门轴力学模型，让读者透彻理解为什么逐点代数不成立的对称梯度控制却能在全局积分层面重获完整的 $H^1$ 椭圆强制性。

---

## 图 12.8：带圆孔二维弹性悬臂梁形变场与孔缘 von Mises 应力集中有限元模拟

- **生成文件路径**：`./img/fig_12_8.png`（矢量源文件 `./img/fig_12_8.html`）

- **插入位置（Exact Location）**：
  `chap_12.md` 第 `§12.4` 节（`### 12.4.4`），紧接于 `solve_cantilever_hole_elasticity` 核心算法代码与 Kirsch 应力集中效应评述之后（对应大纲交付物 `sec12_04_elasticity_cantilever_korn.py`）。
- **视觉构图与子图布局（Composition & Layout）**：
  左宽右窄（或上宽下窄）双联结构力学有限元可视化图板 `(a)` 与 `(b)`（整体宽高比 `16:6.5`）：
  - **子图 `(a)`（变形网格与 von Mises 等效应力云图）**：背景用极浅灰色虚线框画出未变形初始带孔矩形悬臂梁 $\Omega = [0, 4]\times[0, 1] \setminus \overline{B((1.2, 0.5), 0.25)}$（左端 $x_1=0$ 画斜纹刚性墙表示焊死夹持端 $\Gamma_D$，右端 $x_1=4$ 画一排向下蓝色载荷箭头表示竖直剪力牵引 $\mathbf{t} = (0, \tau_0)^\top$，圆孔内边界标注自由边界 $\boldsymbol{\sigma}\boldsymbol{\nu} = \mathbf{0}$）。前景叠加经过视觉放大因子 $\kappa = 35$ 映射后的变形三角网格 $x + \kappa \mathbf{u}_h(x)$，并按单元 **von Mises 等效应力** $\sigma_{\mathrm{vM}}$ 渲染平滑渐变色（推荐 ` plasma` 或 `turbo` 色表）：直观展现悬臂梁整体向下优雅弯曲、梁中心存在一条深蓝色低应力弯曲中性带，而在根部上下角点及**圆孔正上方 $(1.2, 0.75)$ 与正下方 $(1.2, 0.25)$ 孔缘**爆发出极为耀眼的金红高应力集中亮斑！
  - **子图 `(b)`（穿过孔心竖直截面的应力峰值放大剖析）**：绘出沿穿过圆孔中心的竖直切割线 $x_1 = 1.2,\ x_2 \in [0, 0.25] \cup [0.75, 1.0]$ 上的水平正应力 $\sigma_{11}(1.2, x_2)$（蓝色实线）与 von Mises 应力 $\sigma_{\mathrm{vM}}(1.2, x_2)$（红色粗实线），同时叠加无孔完整悬臂梁在同一截面 $x_1 = 1.2$ 处的经典欧拉–伯努利线性弯曲应力 $\sigma_{11}^{\mathrm{EB}}(x_2) = -\frac{M(1.2)}{I}(x_2 - 0.5)$（黑色虚线）。用双向红色箭头醒目标出孔缘最大应力相对于同高度无孔名义弯曲应力的**约 $3$ 倍 Kirsch 应力集中跃升**！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 几何尺寸：梁长 $L = 4.0\,\mathrm{m}$，梁高 $H = 1.0\,\mathrm{m}$，圆孔中心 $(x_c, y_c) = (1.2, 0.5)\,\mathrm{m}$，圆孔半径 $R = 0.25\,\mathrm{m}$。
  - 钢材物理参数（平面应力本构）：杨氏模量 $E = 2.1\times 10^{11}\,\mathrm{Pa}$，泊松比 $\nu_{\mathrm{P}} = 0.30$，自重体力密度 $\mathbf{f} = (0, -7.8\times 10^4)\,\mathrm{N/m^3}$，右端面竖直向下剪应力牵引 $t_2 = -1.5\times 10^6\,\mathrm{Pa}$（左端 $x_1=0$ 位移 $\mathbf{u} = \mathbf{0}$；上下表面及圆孔内壁自然零牵引力 $\boldsymbol{\sigma}\boldsymbol{\nu} = \mathbf{0}$）。
  - 网格与渲染：背景网格 $161 \times 41$ 结合圆孔周边 6 层同心加密环（环向 128 节点），总三角形单元约 $14,500$ 个，节点位移可视化放大系数 $\kappa = 35$；单位换算为兆帕（$\mathrm{MPa} = 10^6\,\mathrm{Pa}$）显示色标。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 `(a)` 标注夹持端 `$\Gamma_D: \mathbf{u}=\mathbf{0}$`、自由孔壁 `$\boldsymbol{\sigma}\boldsymbol{\nu}=\mathbf{0}$`、右端载荷 `$\mathbf{t} = (0, \tau_0)^\top$`、变形放大说明 `变形网格放大 $35\times$` 及色标条 `$\sigma_{\mathrm{vM}}\ (\mathrm{MPa})$`。
  - 子图 `(b)` 横轴 `应力 $(\mathrm{MPa})$`，纵轴 `截面高度 $x_2\ (\mathrm{m})$`（中间灰色阴影带 $[0.25, 0.75]$ 标示 `圆孔镂空区`），图例标注 `$\sigma_{11}$ (有孔 FEM)`、`$\sigma_{\mathrm{vM}}$ (有孔 FEM)`、`$\sigma_{11}^{\mathrm{EB}}$ (无孔欧拉梁理论)` 及 `孔缘应力集中峰值`。
  - **图注（Caption）**：**图 12.8 带圆孔二维弹性悬臂梁在自重与端部剪力下的向量 $P_1$ 有限元模拟。** (a) 经 $35$ 倍位移放大的弯曲网格与 von Mises 等效应力分布云图，左端焊死面片 $\Gamma_D$ 通过 Korn 不等式锁定全局刚体模态，圆孔内缘自然满足无牵引边界条件 $\boldsymbol{\sigma}\boldsymbol{\nu}=\mathbf{0}$；(b) 沿过孔心竖直截面 $x_1=1.2\,\mathrm{m}$ 的应力剖面对比，清晰展示绕孔应力流挤压引发的孔缘 Kirsch 局部高应力集中现象。
- **教学目标（Pedagogical Purpose）**：
  将 Lamé–Navier 耦合偏微分方程组、自然无牵引边界条件与 Korn 强制性理论落地为震撼真实的工程结构应力分析实验，直观阐明圆孔边缘为何成为航空与桥梁结构疲劳裂纹萌生的重灾区。
