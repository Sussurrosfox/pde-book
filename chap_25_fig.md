# 第 25 章插图与可视化设计清单（chap_25_fig.md）

本文件与正文 [`chap_25.md`](./chap_25.md) 中的 **8 处插图占位块（图 25.1 – 图 25.8）** 严格 100% 一一对应，为后续科学绘图与数值可视化渲染提供完备的几何构图、精确可复现数学参数、离散求解配置与全局统一符号规范（严格遵循全书符号契约：边界或横截单位外法向统一记为 $\boldsymbol{\nu}$，拉普拉斯–贝尔特拉米算子记为 $\Delta_g$，弯曲流形协变 Hessian 二阶张量记为 $\nabla^2 f = (\nabla_i\nabla_j f)$，圆球面 $S^n$ 截面曲率与数量曲率取正号 $R > 0$）。

---

## 全章插图汇总总表

| 图号 | 插图标题 | 对应小节与插入位置 | 图件类型（几何原理图 / 物理机制图 / 数值模拟可视化） | 推荐绘制方式 |
| :--- | :--- | :--- | :--- | :--- |
| **图 25.1** | 黎曼法坐标系下的测地散聚、度量泰勒展开与三类标准模型空间的 Ricci 流演化 | `§25.1` 怎么给空间度量写热方程？（紧接于定义 25.1 与几何透视框之后，第 82 行） | 几何原理图 / 物理机制图 | Python `Matplotlib` 3D 曲面切平面投影 + 解析函数曲线联排 |
| **图 25.2** | 度量空间规范轨道纤维丛与 DeTurck 调和映照规范横截拉直几何 | `§25.1` 怎么给空间度量写热方程？（紧接于式 (25.13) 之后、定理 25.1 之前，第 173 行） | 几何原理图 | SVG / TikZ 或 Python 矢量流形纤维丛与切向量分解示意图 |
| **图 25.3** | 三维主截面曲率特征值空间中的 Hamilton 正曲率不变凸锥与抛物夹挤轨迹 | `§25.2` 曲率自身的反应扩散战争（紧接于定理 25.3 证明几何策略之后，第 338 行） | 几何原理图 / 相图数值积分 | Python `SciPy` 精确积分三维 ODE (25.26) + 横截重心投影与 3D 锥面双联图 |
| **图 25.4** | Hamilton 二维雪茄孤立子几何剖面与局部体积压扁坍缩（Collapsing）机制图解 | `§25.3` 一般流形的奇点迷宫（紧接于式 (25.38) 之后，第 491 行） | 几何原理图 / 物理机制图 | Python `NumPy` + `Matplotlib` 精确等距旋转嵌入曲面与三维管状流形对比渲染 |
| **图 25.5** | 二维旋转花生/香肠曲面的 Ricci 流圆化实验与 Rosenau 精确解析解基准验证 | `§25.3` 一般流形的奇点迷宫（紧接于 `§25.3.4` 计算实验室代码块之后，第 599 行） | 数值模拟可视化 | Python `SciPy` 求解器 + HTML5/SVG 渲染（[`./img/fig_25_5.png`](./img/fig_25_5.png)） |
| **图 25.6** | 三维旋转哑铃流形的 Ricci 流颈缩曲率飙升与 Perelman $\mathcal{W}$-熵单调递增数值验证 | `§25.4` Perelman（2002–2003）破局传奇（紧接于定理 25.4 证明完毕之后，第 702 行） | 数值模拟可视化 | Python `SciPy` 谱方法/有限差分隐式 Radau 求解器 + HTML5/SVG 渲染（[`./img/fig_25_6.png`](./img/fig_25_6.png)） |
| **图 25.7** | 三维高曲率区典范邻域分类（$\varepsilon$-颈与 $\varepsilon$-帽）与几何外科手术剪断封帽全流程 | `§25.4` Perelman（2002–2003）破局传奇（紧接于外科手术有限性论证之后、定理 25.6 之前，第 786 行） | 几何原理图 | 4 联光滑三维回转曲面与横截手术刀口/过渡封帽区矢量渲染（[`./img/fig_25_7.png`](./img/fig_25_7.png)） |
| **图 25.8** | 一般闭三维流形在带手术 Ricci 流下的几何化分解全景与 Thurston 八大标准几何图谱 | `§25.4` Perelman（2002–2003）破局传奇（紧接于定理 25.6 与有限时间消亡几何透视框之后，第 810 行） | 几何原理图 | 上下复合架构矢量图：拓扑手术演化树 + 8 宫格三维匀质模型（[`./img/fig_25_8.png`](./img/fig_25_8.png)） |

---

## 图 25.1：黎曼法坐标系下的测地散聚、度量泰勒展开与三类标准模型空间的 Ricci 流演化（已生成：`./img/fig_25_1.png`）

- **插入位置（Exact Location）**：`chap_25.md` 第 `25.1.2` 小节，紧接于 **定义 25.1（Hamilton Ricci 流与体积归一化 Ricci 流）** 下方的 `【几何透视】` 引用块之后（正文第 82–85 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 采用 `1 × 3` 水平三联构图 `(a)(b)(c)`，总画幅比例 `18:6.5`，白底学术精致配色。
  - **子图 `(a)`（正曲率球面 $R_{ij} > 0$ 的法坐标度量下凹与热平均收缩）**：上方绘制半透明海蓝色正曲率球帽曲面，自顶点 $p$ 发散出两束深蓝色径向测地线，直观表现测地线向内聚拢（横向弧长小于欧氏切平面射线间距）；下方切截面画出法坐标下横向度量分量图像 $g_{22}(x^1, 0) = 1 - \frac{1}{3}R_{2121}(x^1)^2$（向下弯曲的珊瑚红抛物线），并用淡金色高斯钟形热核阴影标注局部布朗探针平均 $\bar{g}_{22} < g_{22}(0)$，向下的粗箭头标示 $\Delta g_{ij}(0) = -\frac{2}{3}R_{ij} < 0 \implies \partial_t g_{ij} = -2R_{ij} < 0$。
  - **子图 `(b)`（负曲率双曲马鞍面 $R_{ij} < 0$ 的法坐标度量上翘与热平均膨胀）**：上方绘制翡翠绿双曲马鞍面，自鞍点 $p$ 发散出的测地线呈喇叭口指数张开；下方切截面画出向上翘起的抛物碗 $g_{22}(x^1, 0) = 1 + \frac{1}{3}|R_{2121}|(x^1)^2$，向上的墨绿色粗箭头标示 $\Delta g_{ij}(0) > 0 \implies \partial_t g_{ij} = -2R_{ij} > 0$。
  - **子图 `(c)`（三维爱因斯坦标准模型的半径标尺演化曲线 $r(t)$）**：以时间 $t \in [0, 0.45]$ 为横轴，标度半径 $r(t)$ 为纵轴，绘制三条鲜明对比曲线：① 珊瑚红实线：三维单位圆球面 $S^3$（$r(t) = \sqrt{1 - 4t}$，在有限奇点时刻 $T_* = 0.25$ 处垂直切线落地归零，标星号爆炸点）；② 深灰水平虚线：Ricci 平坦环面 $\mathbb{T}^3$（$r(t) \equiv 1$）；③ 海军蓝实线：三维双曲流形 $\mathbb{H}^3/\Gamma$（$r(t) = \sqrt{1 + 4t}$ 单调平缓扩张），并在三线旁各附一个微型等比例缩放几何体图标。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - `(a)` 球帽曲面：$z = \sqrt{1 - (x^1)^2 - (x^2)^2}$ 在 $(x^1)^2 + (x^2)^2 \le 0.55^2$ 上；法坐标切面曲线 $g_{22}(x^1) = 1 - \frac{1}{3}(x^1)^2$，$x^1 \in [-0.9, 0.9]$；高斯探针窗 $w(x^1) = \frac{1}{\sqrt{4\pi\delta t}}e^{-(x^1)^2/(4\delta t)}$，$\delta t = 0.08$。
  - `(b)` 双曲马鞍面：$z = 0.5\big((x^1)^2 - (x^2)^2\big)$；法坐标切面曲线 $g_{22}(x^1) = 1 + \frac{1}{3}(x^1)^2$，$x^1 \in [-0.9, 0.9]$。
  - `(c)` 维数取 $n = 3$（$2(n-1) = 4$）：$r_{S^3}(t) = \sqrt{\max(0, 1 - 4t)}$（$t \in [0, 0.25]$），$r_{\mathbb{T}^3}(t) = 1$，$r_{\mathbb{H}^3}(t) = \sqrt{1 + 4t}$（$t \in [0, 0.45]$）。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 坐标与几何标注：法坐标原点 $p\ (x=0)$、$g_{ij}(x) = \delta_{ij} - \frac{1}{3}R_{ikj\ell}x^k x^\ell + O(|x|^3)$、$\Delta_{\mathbb{R}^n} g_{ij}(0) = -\frac{2}{3}R_{ij}(p)$、消亡时刻 $T_* = \frac{1}{2(n-1)} = \frac{1}{4}$。
  - **完整图注**：**图 25.1 黎曼法坐标系下的曲率热平均几何与标准爱因斯坦模型的 Ricci 流演化。** (a) 正曲率空间测地线聚拢使法坐标度量分量向下凹陷（$\Delta g_{ij} < 0$），局部热平均驱动标尺收缩；(b) 负曲率空间测地线发散使法坐标度量向上翘起（$\Delta g_{ij} > 0$），驱动标尺膨胀；(c) 三维标准空间形式（$n=3$）在未归一化 Ricci 流 $\partial_t g = -2\operatorname{Ric}$ 下的特征标度因子 $r(t) = \sqrt{1 - 2\lambda t}$ 演化对比。
- **教学目标（Pedagogical Purpose）**：消除学生对“为什么度量共变导数恒为零却能写出热方程”以及“右端为什么是负号 $-2R_{ij}$”的困惑，一眼看懂曲率就是法坐标系下度量的二阶弯曲率。

---

## 图 25.2：度量空间规范轨道纤维丛与 DeTurck 调和映照规范横截拉直几何（已生成：`./img/fig_25_2.png`）

- **插入位置（Exact Location）**：`chap_25.md` 第 `25.1.4` 小节，紧接于严格抛物化方程 `(25.13)` 下方、**定理 25.1（Hamilton–DeTurck 短时存在唯一性定理）** 上方（正文第 173–176 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 左右双联几何概念图 `(a)` 与 `(b)`，比例 `16:7.5`。
  - **左子图 `(a)`（无穷维纤维丛 $\operatorname{Met}(M) \xrightarrow{\pi} \operatorname{Met}(M)/\operatorname{Diff}(M)$ 与切空间正交分解）**：上方绘制弯曲三维阴影流形代表全体黎曼度量空间 $\operatorname{Met}(M)$，其中画出一簇竖直波浪状等距纤维曲线 $\mathcal{O}_g = \{\varphi^* g : \varphi \in \operatorname{Diff}(M)\}$（同色系浅蓝细实线），投影到底部商几何模空间 $\mathcal{M} = \operatorname{Met}(M)/\operatorname{Diff}(M)$ 上。在初始点 $g_0$ 处切出放大十字切平面：竖直切空间标注为主象征退化核 $\ker \sigma_2 = \{\mathcal{L}_V g : \text{零耗散纯网格扭曲}\}$，水平横截切空间标注为严格抛物耗散子空间（特征值 $-|\xi|_g^2 < 0$）。从 $g_0$ 出发同时画出两条演化曲线：① 实心深蓝曲线为真实 Ricci 流 $g(t)$；② 亮橙色加粗曲线为沿横截调和规范切片行进的严格抛物 **Ricci–DeTurck 流 $\tilde{g}(t)$**；在 $g_0$ 及中间时刻用墨绿色竖直箭头画出修正向量 $+\mathcal{L}_W \tilde{g}$，并用紫红色弯曲箭头沿同一根竖直纤维标出拉回同构 $g(t) = \varphi_t^* \tilde{g}(t)$。
  - **右子图 `(b)`（网格物理直观：纯坐标扭曲 vs DeTurck 调和弹性拉直）**：上下两个小方框对比同一个凹凸曲面上演化的坐标网格：上方“未修规范退化网格”显示高频锯齿状扭曲网格线滞留不散；下方“DeTurck 调和映照规范 $\partial_t\varphi_t = \tau_{g(t),\bar{g}}(\varphi_t)$”显示参考背景 $\bar{g}$ 如同均匀弹性橡皮网，将坐标网格实时拉直熨平，让二阶算子 $\tilde{g}^{k\ell}\partial_k\partial_\ell \tilde{g}_{ij}$ 畅通无阻。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - `(a)` 参数化纤维丛示意曲面：底曲线 $(u, 0, -0.8)$，$u \in [0, 3]$；纤维簇 $\mathbf{X}(u, s) = \big(u + 0.18\sin(1.5 s),\, s,\, 0.6\exp(-0.4 u)\cos(0.6 s)\big)$，$s \in [-1.2, 1.2]$；DeTurck 切片轨迹取 $s_{\mathrm{DT}}(u) = 0.75(1 - e^{-1.2u})$，真实 Ricci 流轨迹取 $s_{\mathrm{RF}}(u) = 0$。
  - `(b)` 二维网格演示：$[0, 1]^2$ 上 $16 \times 16$ 坐标网，上框叠加纯微分同胚高频剪切 $x^1 \mapsto x^1 + 0.04\sin(8\pi x^1)\sin(6\pi x^2)$，下框经 5 步调和拉普拉斯松弛恢复光滑正交准均匀网格。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：度量流形 $\operatorname{Met}(M)$、几何商空间 $\operatorname{Met}(M)/\operatorname{Diff}(M)$、规范轨道 $\{\varphi^* g\}$、$n$ 维零核 $\ker\sigma_2[\mathcal{P}_g](\xi) = \{\xi \odot v\}$、DeTurck 向量场 $W^k = \tilde{g}^{pq}(\widetilde{\Gamma}_{pq}^k - \bar{\Gamma}_{pq}^k)$、严格抛物轨迹 $\partial_t\tilde{g} = -2\operatorname{Ric}(\tilde{g}) + \mathcal{L}_W\tilde{g}$、正向调和映照流 $\partial_t \varphi_t = \tau_{g(t),\bar{g}}(\varphi_t)$、拉回 $g(t) = \varphi_t^*\tilde{g}(t)$。
  - **完整图注**：**图 25.2 微分同胚规范退化的纤维丛几何与 DeTurck 严格抛物化机制。** (a) 无穷维微分同胚群 $\operatorname{Diff}(M)$ 的拉回轨道构成竖直纤维，纯沿纤维切向的扰动 $\mathcal{L}_V g$ 不改变内蕴曲率从而落入主象征 $n$ 维零空间；叠加李导数 $+\mathcal{L}_W\tilde{g}$ 将演化流横截导引至严格抛物轨迹 $\tilde{g}(t)$，再由正向调和映照热流生成的微分同胚 $\varphi_t^*$ 唯一拉回为真实 Ricci 流 $g(t)$；(b) 坐标网格层面的弹性拉直消噪对比。
- **教学目标（Pedagogical Purpose）**：把抽象的二阶偏导抵消式 (25.6)+(25.12) 转化为终身难忘的“规范纤维丛横截切片”几何图像，打通麦克斯韦电动力学、广义相对论与几何流的共同规范思想。

---

## 图 25.3：三维主截面曲率特征值空间中的 Hamilton 正曲率不变凸锥与抛物夹挤轨迹（已生成：`./img/fig_25_3.png`）

- **插入位置（Exact Location）**：`chap_25.md` 第 `25.2.4` 小节，紧接于 **定理 25.3（Hamilton 三维正 Ricci 曲率圆化定理）** 的 `【证明几何策略】` 引用块之后、正式证明之前（正文第 338–341 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 左右双联精确数学图像 `(a)` 与 `(b)`，画幅比例 `16:7.5`。
  - **左子图 `(a)`（三维特征值空间 $(\lambda_1, \lambda_2, \lambda_3)$ 中的抛物夹挤漏斗与积分轨线）**：在三维主截面曲率空间（约束有序楔区 $\lambda_1 \ge \lambda_2 \ge \lambda_3$）中，以金色加粗发光射线画出标准圆球面对角线 $\mathcal{R}_{S^3} = \{\lambda_1 = \lambda_2 = \lambda_3 > 0\}$；用半透明淡天蓝色锥面画出不变凸锥 $K_{\delta_0} = \{\lambda_2 + \lambda_3 \ge \delta_0\lambda_1\}$；在其内部用半透明珊瑚橙色渲染向金色对角线渐近贴合的**次线性幂律夹挤漏斗面** $\mathcal{Z}_{C,\sigma} = \{\lambda_1 - \lambda_3 \le C(\lambda_1+\lambda_2+\lambda_3)^{1-\sigma/2}\}$（注意漏斗张口相对迹半径随 $S \to \infty$ 越收越窄！）；叠加 6 条从偏心初值（含 $\lambda_3 < 0$ 但 $\lambda_2 + \lambda_3 > 0$ 的点！）出发的精确 ODE (25.26) 积分轨线，清晰展现所有轨线被交叉项 $\lambda_1\lambda_2$ 迅速推入正象限并紧贴金色圆球射线奔向无穷远；同时在锥外画出柱面边界射线 $\{(\lambda_1, 0, 0)\}$（深灰虚线，保持在边界上不向 $S^3$ 收拢，作为无正 Ricci 曲率时的精确临界反例！）。
  - **右子图 `(b)`（迹归一化横截重心三角形 $S = \lambda_1 + \lambda_2 + \lambda_3 = 1$ 上的投影流场与凸集轮廓）**：将齐次方向投影到平面 $\bar{\lambda}_1 + \bar{\lambda}_2 + \bar{\lambda}_3 = 1$（$\bar{\lambda}_i = \lambda_i / S$）上，标出正 Ricci 曲率区 $\bar{\lambda}_2 + \bar{\lambda}_3 > 0$（即 $\bar{\lambda}_1 < 1$）、正截面曲率正三角形 $\bar{\lambda}_i > 0$、中心不动吸引子 $P_{S^3} = (\frac{1}{3}, \frac{1}{3}, \frac{1}{3})$（圆球 $S^3$）与顶点排斥/鞍点 $P_{S^2\times\mathbb{R}} = (1, 0, 0)$（柱面），叠加随迹增大不断向中心 $(\frac{1}{3},\frac{1}{3},\frac{1}{3})$ 收缩的同心凸多边形/圆弧等值集 $\mathcal{Z}_{C,\sigma} \cap \{S = S_m\}$（$S_m = 5, 25, 125, 625$）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 精确积分常微分方程组 (25.26)：
    $$\dot{\lambda}_1 = 2(\lambda_1^2 + \lambda_2\lambda_3), \qquad \dot{\lambda}_2 = 2(\lambda_2^2 + \lambda_3\lambda_1), \qquad \dot{\lambda}_3 = 2(\lambda_3^2 + \lambda_1\lambda_2).$$
  - 取不变锥参数 $\delta_0 = 0.55$，夹挤指数 $\sigma = \delta_0^2 / 4 \approx 0.0756$（为视觉清晰可同时画出理论保守界 $\sigma = 0.08$ 与真实渐近包络）；6 组初值取 $(\lambda_1, \lambda_2, \lambda_3)|_{t=0} \in \{(2.2, 1.5, -0.3),\, (2.5, 1.1, 0.2),\, (3.0, 1.8, -0.15),\, (1.8, 1.6, 0.4),\, (2.8, 1.4, 0.5),\, (2.0, 1.9, -0.25)\}$（全部满足 $\lambda_1 \ge \lambda_2 \ge \lambda_3$ 且 $\lambda_2 + \lambda_3 > 0$！），用 RK45 自适应步长积分至 $S(t) = 80$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：主截面曲率 $\lambda_1 \ge \lambda_2 \ge \lambda_3$、正 Ricci 边界 $\mu_1 = \lambda_2 + \lambda_3 = 0$、不变凸锥 $K_{\delta_0}$、夹挤凸集 $\mathcal{Z}_{C,\sigma}: \lambda_1 - \lambda_3 \le C S^{1-\sigma/2}$、标准圆球面射线 $S^3\ (\lambda_1=\lambda_2=\lambda_3)$、颈缩柱面射线 $S^2\times\mathbb{R}\ (\lambda_2=\lambda_3=0)$。
  - **完整图注**：**图 25.3 三维曲率算子特征值空间中的 Hamilton 不变凸锥与各向同性夹挤相图。** (a) 在有序曲率空间 $\lambda_1 \ge \lambda_2 \ge \lambda_3$ 中，正 Ricci 曲率初值（即使最小截面曲率 $\lambda_3(0) < 0$）被闭凸夹挤漏斗 $\mathcal{Z}_{C,\sigma}$ 严格捕获，随着总曲率 $R = 2S \to +\infty$ 渐近收拢向标准圆球对角射线 $\lambda_1 = \lambda_2 = \lambda_3$；(b) 迹归一化横截平面上的相流线与收缩凸不变集族，中心 $(\frac{1}{3},\frac{1}{3},\frac{1}{3})$ 为全局渐近吸引子，顶点 $(1,0,0)$ 对应非正 Ricci 边界上的柱面孤立子 $S^2\times\mathbb{R}$。
- **教学目标（Pedagogical Purpose）**：让读者亲眼看到“矩阵凸集 + 边界向内 ODE”如何运作，并直观理解为何柱面射线 $(1,0,0)$ 恰好处在正 Ricci 曲率开锥的边界上从而逃脱圆化（为下一节颈缩奇点埋下伏笔）。

---

## 图 25.4：Hamilton 二维雪茄孤立子几何剖面与局部体积压扁坍缩（Collapsing）机制图解（已生成：`./img/fig_25_4.png`）

- **插入位置（Exact Location）**：`chap_25.md` 第 `25.3.3` 小节，紧接于雪茄柱面体积坍缩渐近式 `(25.38)` 下方、`§25.3.4` 计算实验室上方（正文第 491–494 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 左右双联构图 `(a)` 与 `(b)`，比例 `16:7.5`。
  - **左子图 `(a)`（Hamilton 二维雪茄孤立子 $\Sigma_{\mathrm{cigar}}$ 的精确三维等距旋转嵌入与稳态平衡机制）**：计算精确母线嵌入 $(Z(s), \Psi(s))$ 绘制水平放置的半透明琥珀金色雪茄曲面（左端 $s=0$ 圆润封口，向右延伸为渐近等粗的圆柱管 $\Psi(s) = \tanh s \to 1$）。在顶端帽部涂暖红色热力云图表示高数量曲率 $R(s) = \frac{4}{\cosh^2 s}$（顶端 $R=4$），叠加两套反向平衡箭头：① 指向轴心向内压瘪的深红色法向/收缩趋势 $-2\operatorname{Ric}$；② 沿母线向右拉回重参数化的海军蓝梯度流箭头 $\nabla f$（$f = -2\ln\cosh s$），直观展示“边缩边拉、外形永恒凝固”。在右侧远端 $s = 2r$ 处用青色高亮框圈出测地球区域 $B(p_{2r}, r)$（$s \in [r, 3r]$），标注“曲率指数微小 $|\operatorname{Rm}| \le 8e^{-2r} \ll r^{-2}$，但周长锁死为 $2\pi \implies \operatorname{Area}/r^2 \sim 4\pi/r \to 0$！”
  - **右子图 `(b)`（局部体积不坍缩 vs 压扁坍缩的几何对比）**：上半框绘制曲率尺度 $r=1$ 下饱满圆润的标准三维细颈管段 $S^2_1 \times [-1,1]$，内部嵌有饱满测地球 $B(x_0, 1)$（标注 $\operatorname{Vol}(B(x_0, 1)) \ge \kappa > 0$，单射半径 $\operatorname{inj} \sim \pi$，Cheeger–Gromov 极限保持 3 维流形）；下半框绘制曲率同样有界（$|\operatorname{Rm}| \equiv 0 \le 1$）却沿纤维圆周 $S^1_\varepsilon$（$\varepsilon = 0.04$）极度压扁的扁平软管 $\mathbb{R}^2 \times S^1_\varepsilon$，标出极短闭合测地圈长度 $2\pi\varepsilon \to 0$ 与扁饼状球体积 $\operatorname{Vol}(B(x_0, 1)) = 2\pi^2\varepsilon \to 0$，右侧箭头指向退化降维的二维薄片 $\mathbb{R}^2$。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - `(a)` 雪茄度量 $g_{\mathrm{cigar}} = ds^2 + \tanh^2 s\,d\theta^2$ 在 $\mathbb{R}^3$ 中的**精确等距旋转嵌入**：因半径 $\Psi(s) = \tanh s$ 满足 $|\Psi'(s)| = \operatorname{sech}^2 s \le 1$（对一切 $s \ge 0$ 恒成立！只在 $s=0$ 处等于 $1$！），轴向坐标由精确积分给出：
    $$Z(s) = \int_0^s \sqrt{1 - \big((\tanh \rho)'\big)^2}\,d\rho = \int_0^s \sqrt{1 - \operatorname{sech}^4\rho}\,d\rho, \qquad s \in [0, 4.5],\; \theta \in [0, 2\pi).$$
    曲面三维坐标为 $\big(Z(s),\, \tanh s \cos\theta,\, \tanh s \sin\theta\big)$，按 $R(s) = 4\operatorname{sech}^2 s \in [0, 4]$ 映射颜色。
  - `(b)` 上框饱满管半径 $R_1 = 0.85$；下框压扁椭圆/扁带示意截面半轴 $(0.85, 0.06)$，高亮一条绕短轴一周的红色闭合测地环标注 $\operatorname{inj}(x_0) = \pi\varepsilon \ll 1$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：$g_{\mathrm{cigar}} = \frac{dx^2+dy^2}{1+x^2+y^2} = ds^2 + \tanh^2 s\,d\theta^2$、势函数 $f = -\ln(1+r^2)$、$\operatorname{Ric} + \nabla^2 f = 0$、顶端 $R(0)=4$、渐近周长 $2\pi$、坍缩球 $B(p_{2r}, r)$、单射半径 $\operatorname{inj}(g_k, x_k) \to 0$。
  - **完整图注**：**图 25.4 Hamilton 雪茄孤立子的等距嵌入几何与局部体积坍缩（Collapsing）困局。** (a) 二维稳态雪茄孤立子 $\Sigma_{\mathrm{cigar}}$ 的精确三维旋转嵌入曲面：顶端正曲率向内收缩恰被沿梯度 $\nabla f$ 的向外微分同胚平移抵消；在远端 $s = 2r$ 处曲率趋近于零，但横截周长封顶于 $2\pi$，导致大尺度测地球体积比按 $O(1/r) \to 0$ 坍缩；(b) $\kappa$-非坍缩饱满流形与曲率有界但沿短圆周 $S^1_\varepsilon$ 压扁降维坍缩的对比。
- **教学目标（Pedagogical Purpose）**：把阻碍几何化纲领十余年的两大抽象反例（雪茄孤立子与局部坍缩）具象化为一眼可辨的三维实体，并点破“雪茄无穷远其实就是大尺度坍缩”的内在统一性。

---

## 图 25.5：二维旋转花生/香肠曲面的 Ricci 流圆化实验与 Rosenau 精确解析解基准验证（`./img/fig_25_5.png`）

- **插入位置（Exact Location）**：`chap_25.md` 第 `25.3.4` 小节，紧接于计算实验室 Python 核心代码片段之后、`§25.4` 标题之前（正文第 599–602 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 上下或左右复合双联科学可视化图板 `(a)` 与 `(b)`，画幅比例 `16:8`（对应脚本 `sec25_03_ricci_flow_dumbbell_and_sphere.py` 的二维实验模块）。
  - **左子图 `(a)`（花生形非凸旋转曲面在面积归一化二维 Ricci 流下的三维圆化画卷）**：按演化时间顺序并排（或半透明套叠剖面 + 4 帧 3D 表面快照 $\hat{t} = 0,\, 0.08,\, 0.22,\, 0.65$）渲染一个初始中部内凹（腰部高斯曲率 $K < 0$，两端鼓包 $K > 0$）的“花生形”紧致旋转曲面：表面用冷暖发散色标（Diverging Colormap `RdBu_r`）涂色显示高斯曲率 $K(x,\hat{t}) - \bar{K}$。读者清晰看到：$\hat{t}=0$ 时腰部呈深蓝色负曲率马鞍带、两端呈深红色高正曲率帽；$\hat{t}=0.08$ 时负曲率腰部向外膨胀迅速翻转为正曲率；$\hat{t}=0.65$ 时整张曲面化为色泽完全均匀的完美正球面 $S^2$（$K \equiv 1$）！
  - **右子图 `(b)`（Rosenau–FOZ 香肠模型精确解析解对标曲线与收敛阶验证）**：主框绘制共形因子剖面 $\phi(s, t)$ 在 $s \in [-5, 5]$ 上四个时刻 $t = 0.0,\, 0.4,\, 0.75,\, 0.92$（取 $T_* = 1.0$）的演化：实线为式 (25.40) 精确解析解 $\phi_{\mathrm{exact}}(s,t)$，空心圆点为有限差分/谱配置数值解，两者严丝合缝重合；右上角内嵌小图（Inset）绘制总面积 $A(t) = 8\pi(T_* - t)$ 精确线性衰减直线及空间步长加密时的二阶/谱精度 $L^\infty$ 误差双对数曲线。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - `(a)` 面积归一化二维旋转曲面演化（同习题 25.4 及一维匀弧长规范）：在 $x \in [0, \pi]$ 上设 $g = \ell(\hat{t})^2 dx^2 + \psi(x,\hat{t})^2 d\theta^2$，边界极点正则条件 $\psi(0,\hat{t})=\psi(\pi,\hat{t})=0,\ \partial_x\psi(0,\hat{t}) = +\ell(\hat{t}),\ \partial_x\psi(\pi,\hat{t}) = -\ell(\hat{t})$；花生形初值取径向变形球面 $\mathbf{r}_0(x,\theta) = \big(R_0(x)\sin x\cos\theta,\, R_0(x)\sin x\sin\theta,\, R_0(x)\cos x\big)$，其中 $R_0(x) = 1.0 + 0.36 P_2(\cos x) = 1.0 + 0.18(3\cos^2 x - 1)$，经面积归一化使总面积恒为 $4\pi$（即 $\bar{K} = 1$）。每帧由 $(Z_k(x), \psi(x,\hat{t}_k))$ 重建 $\mathbb{R}^3$ 旋转曲面。
  - `(b)` 对数快扩散方程 $\partial_t \phi = \partial_s^2(\ln\phi)$：计算域截断于 $s \in [-10, 10]$（在 $|s|=10$ 处赋予渐近精确 Dirichlet 边界或作球面坐标换元 $z = \tanh s \in [-1, 1]$ 彻底消除无穷远截断误差！），取 $T_* = 1.0$，初值 $\phi(s, 0) = \frac{2\sinh 2}{\cosh(2s) + \cosh 2}$，用隐式 BDF/Radau 时间积分推进至 $t = 0.95$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：面积归一化流 $\partial_{\hat{t}}\hat{g} = (\bar{R} - \hat{R})\hat{g}$、高斯曲率 $K = \frac{1}{2}R$、对数快扩散 $\partial_t\phi = \partial_s^2(\ln\phi)$、Rosenau 解析解 $\phi_{\mathrm{exact}}(s,t) = \frac{2\sinh(2(T_*-t))}{\cosh(2s)+\cosh(2(T_*-t))}$、Gauss–Bonnet 面积消亡率 $\dot{A} = -8\pi$。
  - **完整图注**：**图 25.5 二维旋转曲面的内蕴 Ricci 流圆化模拟与 Rosenau 精确解基准验证。** (a) 带内凹负曲率细腰的花生形拓扑球面在面积归一化 Ricci 流下先消除负曲率鞍区、继而抹平正曲率差异，指数收敛于常曲率标准圆球面 $S^2$（表面色标表示 $K - \bar{K}$）；(b) 柱面共形坐标下对数快扩散方程数值解（圆点）与可积香肠模型精确解（实线，$T_* = 1.0$）在四个采样时刻的剖面对照及总面积 $A(t) = 8\pi(T_* - t)$ 线性消亡验证。
- **教学目标（Pedagogical Purpose）**：直观展示二维曲面上**即便存在大块负曲率凹陷也不会发生颈缩夹断**（与三维哑铃形成强烈维度反差！），同时通过与 Rosenau 解析解的机器精度吻合确立数值算法的可信度。

---

## 图 25.6：三维旋转哑铃流形的 Ricci 流颈缩曲率飙升与 Perelman $\mathcal{W}$-熵单调递增数值验证（`./img/fig_25_6.png`）

- **插入位置（Exact Location）**：`chap_25.md` 第 `25.4.2` 小节，紧接于 **定理 25.4（Perelman $\mathcal{W}$-熵单调递增公式）** 证明完毕之后、`§25.4.3` 标题之前（正文第 702–705 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 左右双联高精度定量数据图 `(a)` 与 `(b)`，比例 `16:7.5`（直接由正文 `§25.3.4` 代码 `solve_3d_dumbbell_ricci_and_w_entropy()` 生成）。
  - **左子图 `(a)`（三维哑铃横截球半径剖面 $\psi(x, t)$ 颈缩演化与共轭热波包聚焦）**：横轴为周期母线坐标 $x \in [0, 2\pi]$（中心 $x = \pi$ 为细颈最窄处），纵轴为二维球面半径 $\psi(x, t)$。用从深蓝渐变至亮绯红的 6 条实线绘制 $t = 0,\, 0.010,\, 0.018,\, 0.023,\, 0.0258,\, t_{\mathrm{end}}$ 时的半径轮廓：两端球肚（$x=0, 2\pi$）仅从 $1.0$ 微降至 $0.96$，而中央细颈（$x=\pi$）从 $0.24$ 陡峭下坠逼近零点，呈现教科书级第 I 型局部颈缩！在底部用半透明淡紫色填充曲线叠加逆向求解得到的共轭热核概率密度 $u(x, t)\cdot 4\pi\ell\psi^2$（在 $t=0$ 时宽阔平缓，随 $t \to t_{\mathrm{end}}$ 自动向即将夹断的细颈中心 $x = \pi$ 剧烈收缩聚焦，宛如一盏自动锁定奇点的聚光灯！）。上方附一个时刻 $t_{\mathrm{end}}$ 细颈即将夹断的三维回转哑铃立体小插图。
  - **右子图 `(b)`（曲率有限时间爆破 vs Perelman $\mathcal{W}$-熵严格单调递增双轴对比图）**：横轴为正向演化时间 $t \in [0, t_{\mathrm{end}}]$。左纵轴（珊瑚红实线，双曲或对数标度）绘制细颈中心最大数量曲率 $R(\pi, t)$，从初始值急剧飙升跨越两个数量级（内嵌小框线性拟合验证 $\psi_{\min}(t)^2 \approx 2(T_* - t)$ 的精确斜率 $2$）；右纵轴（深海军蓝加粗实线带实心采样点）绘制离散计算出的 **Perelman $\mathcal{W}(g(t), f(t), \tau(t))$** 曲线，展示其从 $t=0$ 到奇点前夕全程**严格单调上升**（$\frac{d\mathcal{W}}{dt} > 0$，无任何数值振荡回落！），并在右纵轴顶部用金色水平虚线标出三维标准柱面收缩孤立子 $S^2 \times \mathbb{R}$ 的精确渐近熵上限 $\mathcal{W}(S^2\times\mathbb{R}) = \ln 2 - 1 \approx -0.3069$，清晰显示贴近奇点时数值熵向该理论孤立子平台逼近。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 完全复现正文 `§25.3.4` 代码参数：网格点数 $N = 256$，$x \in [0, 2\pi)$，初值 $\psi_0(x) = 0.62 + 0.38\cos x$，$\ell(0) = 1.25$，停机阈值 $\psi_{\min} = 0.065$，终值探针尺度 $\tau_\varepsilon = 1.5\times 10^{-3}$，隐式 `Radau` 求解器容差 `rtol=1e-8, atol=1e-10`。
  - 孤立子理论熵参考常数（供水平渐近线绘制）：三维柱面收缩孤立子 $S^2(\sqrt{2\tau})\times\mathbb{R}$ 配高斯势 $f = \frac{z^2}{4\tau} + \ln 2$，精确值为 $\mathcal{W}(S^2\times\mathbb{R}) = \ln 2 - 1 \approx -0.3068528$（作为对比，三维圆球收缩孤立子 $S^3(2\sqrt{\tau})$ 的熵值为 $\mathcal{W}(S^3) = \ln(2\sqrt{\pi}) - \frac{3}{2} \approx -0.23449 > \mathcal{W}(S^2\times\mathbb{R})$）。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：横截球面半径 $\psi(x, t)$、细颈奇点 $x = \pi$、共轭热密度 $u(x,t) = (4\pi\tau)^{-3/2}e^{-f}$、数量曲率 $R(\pi, t) \sim \frac{1}{T_* - t}$、Perelman 熵 $\mathcal{W}(g(t), f(t), \tau(t))$、单调率 $\frac{d\mathcal{W}}{dt} \ge 0$、柱面孤立子熵极限 $\mathcal{W}(S^2\times\mathbb{R}) = \ln 2 - 1 \approx -0.3069$。
  - **完整图注**：**图 25.6 三维旋转哑铃流形颈缩奇点演化与 Perelman $\mathcal{W}$-熵单调递增的数值实证。** (a) 匀弧长规范下横截球面半径 $\psi(x,t)$ 在 $x = \pi$ 处发生第 I 型局部颈缩，底部紫色阴影显示逆向求解的共轭热核概率密度随正向时间自动向奇点核心汇聚；(b) 细颈中心数量曲率 $R(\pi, t)$ 发生有限时间爆破（红线），而伴随系统的 Perelman $\mathcal{W}$-熵全程严格单调递增（蓝线），并在奇点前夕逼近三维柱面收缩孤立子 $S^2\times\mathbb{R}$ 的精确理论熵值 $\ln 2 - 1$。
- **教学目标（Pedagogical Purpose）**：让读者在真实数值曲线上亲眼见证 Perelman 熵如何在剧烈的非线性几何爆破中稳如磐石地单调上升并精确锁定奇点孤立子模型！

---

## 图 25.7：三维高曲率区典范邻域分类（$\varepsilon$-颈与 $\varepsilon$-帽）与几何外科手术剪断封帽全流程（`./img/fig_25_7.png`）

- **插入位置（Exact Location）**：`chap_25.md` 第 `25.4.4` 小节，紧接于带手术 Ricci 流有限次手术（无芝诺悖论）论证段落之后、**定理 25.6** 之前（正文第 786–789 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - `2 × 2` 四联递进手术解剖图 `(a) → (b) → (c) → (d)`，比例 `16:9`。
  - **子图 `(a)`（高曲率典范邻域扫描）**：绘制哑铃或复合三维流形在奇点时刻 $T_1$ 形成的一对尖锐相连或单侧延伸的“高曲率号角（$\varepsilon$-Horn）”。用精细半透明彩色套环标出典范邻域定理的三大标准区段：远端低曲率球肚区（灰蓝色）、中部等粗正圆管状 **$\varepsilon$-细颈区** $S^2 \times (-\varepsilon^{-1}, \varepsilon^{-1})$（亮青色高亮带，标出特征半径 $h$）、以及右侧封口端 **$\varepsilon$-封帽区**（暖琥珀色，标注同胚于 $B^3$ 或 $\mathbb{RP}^3\setminus\bar{B}^3$，Bryant 稳态孤立子轮廓）。
  - **子图 `(b)`（沿中心二维球面精准横截切除）**：放大 $\varepsilon$-细颈区，在半径为 $h$ 的标准细颈正中央画出一张金色发光横截二维圆球面 $S^2_h$（标出切口单位外法向 $\boldsymbol{\nu}$，**严禁用 $\mathbf{n}$**！），手术剪刀图标沿 $S^2_h$ 切开，将中间濒临爆破的高曲率号角段（半透明红色虚线网）整体剥离丢弃。
  - **子图 `(c)`（光滑熔接标准正曲率球帽 $D^3$ 的局部放大解剖）**：精细剖面图展示左切口圆柱管 $g_{\mathrm{cyl}} = h^2(dz^2 + g_{S^2})$ 如何经过平滑共形衰减过渡带 $z \in [0, 2]$（涂淡绿色渐变带，标出过渡权函数 $e^{-2\varphi(z)}$ 严格保持正截面曲率与 Hamilton–Ivey 夹挤！）无缝对接到右侧旋转对称标准正曲率三维半球帽 $D^3$，无任何二阶导数跳变折痕。
  - **子图 `(d)`（术后重启演化与固定体积损耗账本）**：展示两端各自封上圆润球帽后的两个光滑独立连通分支在 $t > T_1$ 重启 Ricci 流迅速抚平突起，并在右下角用蓝色体积量杯图标标明单次手术切除体积下界 $\Delta V_{\mathrm{cut}} \ge c(\kappa)\,h^3 > 0 \implies$ 有限时间内手术次数 $N_{\mathrm{surg}}(T) < \infty$。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - `(a)` 号角母线模型：$r(z) = \sqrt{0.015 + 0.18 z^2} \cdot (1 - 0.12\tanh(1.5z))$；
  - `(c)` Perelman 标准封帽母线轮廓：在 $z \in [-2, 0]$ 上为精确圆柱 $r(z) = h$；在过渡与封帽段 $z \in [0, z_{\max}]$ 上取光滑 $C^\infty$ 拼接曲线 $r(z) = h\cos\left(\frac{\pi}{2}\eta(z/z_{\max})\right)$（光滑单调过渡使 $r=0$ 处斜率 $r'(z_{\max}) = -1$、偶次导数相容，保证三维球帽顶点光滑无锥奇点！）。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：高曲率阈值 $R \ge r_0^{-2}$、$\varepsilon$-细颈 $S^2 \times (-\varepsilon^{-1}, \varepsilon^{-1})$、$\varepsilon$-封帽 $B^3$、横截球面 $S^2_h$、切口单位外法向 $\boldsymbol{\nu}$、过渡度量 $e^{-2\varphi(z)}g_{\mathrm{cyl}}$、粘合三维球帽 $D^3$、体积损耗 $\Delta V \ge c(\kappa) h^3 > 0$。
  - **完整图注**：**图 25.7 三维高曲率典范邻域解剖与 Perelman 几何外科手术四步流程。** (a) 奇点前夕高曲率区分解为标准 $\varepsilon$-细颈、$\varepsilon$-封帽与号角；(b) 在特征尺度 $h$ 的标准细颈中央沿二维球面 $S^2_h$ 横截切开并移除高曲率奇异核；(c) 通过保持正曲率夹挤与 $\kappa$-不坍缩的共形弯曲过渡带光滑熔接三维标准球帽 $D^3$；(d) 术后光滑连通分支重启 Ricci 流演化，每次手术消耗固定正体积下界从而杜绝有限时间无限次手术累积。
- **教学目标（Pedagogical Purpose）**：清晰传达几何外科手术绝非粗糙的“剪刀浆糊拓扑拼贴”，而是在保持偏微分方程全部先验不等式（Hamilton–Ivey 夹挤与 $\kappa$-不坍缩）前提下的精密光滑黎曼几何工程。

---

## 图 25.8：一般闭三维流形在带手术 Ricci 流下的几何化分解全景与 Thurston 八大标准几何图谱（`./img/fig_25_8.png`）

- **插入位置（Exact Location）**：`chap_25.md` 第 `25.4.4` 小节末尾，紧接于 **定理 25.6（庞加莱定理与 Thurston 三维几何化定理）** 及 `【几何透视】` 框之后、`本章小结` 之前（正文第 810–813 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 上下两层史诗级总结构图（画幅比例 `16:11`）：
  - **上半幅 `(a)`（带手术 Ricci 流的时间演化拓扑分解树）**：从左至右沿时间轴 $t \in [0, +\infty)$ 展开：
    - 最左侧 $t = 0$：一个既含连通和细颈、又含双曲打结环柄与纤维环面的复杂崎岖闭三维流形 $M^3$；
    - 中段有限时间手术区 $t = T_1, T_2 < \infty$（标注 **第一阶段：沿 $S^2$ 细颈手术 $\leftrightarrow$ Kneser–Milnor 素分解**）：上方分支为单连通或有限基本群素块，在有限时刻 $T_{\mathrm{ext}} < \infty$ 整体圆化蒸发为标准圆球面 $S^3$ / 空间形式 $S^3/\Gamma$（金色高亮框标出：**单连通情形在此全部清空 $\implies$ 庞加莱猜想证毕！**）；
    - 右侧无穷远渐近区 $t \to +\infty$（重标度度量 $t^{-1}g(t)$，标注 **第二阶段：厚薄分解 $\leftrightarrow$ 沿不可压缩环面 $T^2$ 的 JSJ 分解**）：流形沿绿色发光不可压缩环面 $T^2$ 分裂为两支——上支**厚部（Thick Part，$\operatorname{inj} \ge \iota_0 > 0$）**平滑收敛为带尖端（Cusps）的有限体积常负曲率双曲流形 $\mathbb{H}^3 / \Gamma$（深海蓝双曲喇叭口造型）；下支**薄部（Thin Part，局部曲率有界而沿纤维坍缩）**显现为圆周 $S^1$ 纤维化的图流形（Graph Manifold，琥珀紫纤维束造型）。
  - **下半幅 `(b)`（Thurston 八大三维标准匀质模型几何 $2 \times 4$ 精致图鉴卡）**：按截面曲率对称性整齐排列 8 个微型三维几何图标与核心不变量标签：
    1. **$S^3$**（常正曲率球面几何，各向同性）；
    2. **$\mathbb{R}^3$**（平坦欧氏几何，各向同性）；
    3. **$\mathbb{H}^3$**（常负曲率双曲几何，各向同性，最丰富核心几何）；
    4. **$S^2 \times \mathbb{R}$**（球柱乘积几何，细颈原型）；
    5. **$\mathbb{H}^2 \times \mathbb{R}$**（双曲柱乘积几何）；
    6. **$\widetilde{\mathrm{SL}}_2(\mathbb{R})$**（双曲平面单位切丛扭曲纤维几何）；
    7. **$\mathrm{Nil}$**（海森堡群幂零扭曲圆丛几何）；
    8. **$\mathrm{Sol}$**（可解李群双曲拉伸环面丛 $dz^2 + e^{2z}dx^2 + e^{-2z}dy^2$ 几何）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 双曲厚部尖端伪球面喇叭口渲染采用牵引线旋转面参数：$r(u) = e^{-u},\ z(u) = \int_0^u \sqrt{1 - e^{-2\xi}}\,d\xi$（$u \in [0.2, 3.0]$）；
  - $\mathrm{Sol}$ 几何卡片绘制高度切片 $z \in \{-0.6, 0, +0.6\}$ 上水平正方形沿 $x$ 拉伸 $e^z$ 倍、沿 $y$ 压缩 $e^{-z}$ 倍的保面积双曲形变晶格。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注：初始闭三维流形 $(M^3, g_0)$、有限时间 $S^2$ 手术（素分解）、有限时间消亡 $W(g(t)) \to 0\ (\pi_1 = \{1\} \implies M^3 \cong S^3)$、长时重标度 $t^{-1}g(t)\ (t\to\infty)$、厚部 $\mathbb{H}^3/\Gamma$、不可压缩环面切口 $T^2$、薄部图流形（Seifert 纤维化）、Thurston 八大几何名称。
  - **完整图注**：**图 25.8 带外科手术的 Ricci 流实现三维流形几何化分解的全局路线图与 Thurston 八大模型几何。** (a) 任意可定向闭三维流形在带手术 Ricci 流下的两阶段命运：有限时间内的 $\varepsilon$-细颈手术自动执行沿二维球面 $S^2$ 的拓扑素分解（单连通流形在有限时间内全部清空从而证出庞加莱猜想），而延续至 $t \to \infty$ 的部分经 $t^{-1}g(t)$ 重标度自然呈现沿不可压缩环面 $T^2$ 分离的双曲厚部与纤维坍缩薄部；(b) 承载三维流形全部原子构件的 Thurston 八大标准匀质几何结构。
- **教学目标（Pedagogical Purpose）**：为第六卷“用偏微分方程雕刻空间与拓扑”画上气势恢宏的句号，让读者在脑海中建立“PDE 时间演化里程碑 $\leftrightarrow$ 三维流形拓扑分解定理”的一一对应全景图。
