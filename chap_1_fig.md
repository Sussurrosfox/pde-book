# 第 1 章插图与可视化设计清单（chap_1_fig.md）

本文件与正文 [`chap_1.md`](./chap_1.md) 中的 8 处插图占位块严格一一对应，为后续科学绘图与可视化渲染提供完备的几何构图、可复现数学参数与全局统一符号规范（严格遵循全书符号契约：边界单位外法向统一记为 $\boldsymbol{\nu}$，洛伦兹时空采用东海岸号差 $(-,+,+,+)$，拉普拉斯算子记为 $\Delta$，Hodge 星算子记为 $\star$）。

---

## 全章插图汇总总表

| 图号 | 插图标题 | 对应小节与插入位置 | 图件类型 | 推荐绘制方式 |
| :--- | :--- | :--- | :--- | :--- |
| **图 1.1** | 欧拉固定控制体通量平衡与拉格朗日随体流映射的几何对偶 | `§1.1` 控制体通量平衡与连续介质假设（紧接于命题 1.1 与局部守恒律 (1.4) 之后） | 物理机制图 / 几何原理图 | SVG 矢量绘制（[`./img/fig_1_1.png`](./img/fig_1_1.png)） |
| **图 1.2** | 三维空间中 k-微分形式的几何测量图谱与“边界的边界为空”对偶律 | `§1.2` 微分形式与广义 Stokes 定理（紧接于定理 1.2 经典化身对照表之后） | 几何原理图 | 3D 透视 SVG 矢量绘制（[`./img/fig_1_2.png`](./img/fig_1_2.png)） |
| **图 1.3** | 黎曼度量与各向异性介质中的 Hodge 星算子正交翻转几何 | `§1.3` 度量、Hodge 星算子与麦克斯韦方程组的双重几何结构（紧接于命题 1.2 及二维共形几何透视之后） | 几何原理图 / 物理机制图 | Wolfram 精确流线/度量椭圆 + SVG 矢量绘制（[`./img/fig_1_3.png`](./img/fig_1_3.png)） |
| **图 1.4** | 四维闵可夫斯基时空中电磁场 2-形式 F 与对偶场 ★F 的光锥结构 | `§1.3` 度量、Hodge 星算子与麦克斯韦方程组的双重几何结构（紧接于定理 1.3 与介质电动力学物理洞察之后） | 几何原理图 | 3D 透视 SVG 矢量绘制（[`./img/fig_1_4.png`](./img/fig_1_4.png)） |
| **图 1.5** | 多连通带孔域上复杂旋涡场的离散外微分（DEC）Helmholtz–Hodge 正交分解 | `§1.3` 度量、Hodge 星算子与麦克斯韦方程组的双重几何结构（紧接于计算实验室 1.1 代码块之后） | 数值模拟可视化 | Python `SciPy` 稀疏求解器（`sec01_03_hodge_helmholtz.py`）+ `Matplotlib` 2×2 四联流场图 |
| **图 1.6** | 无穷维构型流形上的势能谷底极小化与拉格朗日作用量鞍点驻相几何 | `§1.4` 大自然的经济学：最小势能、最小作用量与欧拉–拉格朗日方程（紧接于 Weierstrass 反例警示之后） | 几何原理图 | Python `Matplotlib` 3D 曲面渲染（凸抛物碗 vs 双曲马鞍面 + 切扰动箭头） |
| **图 1.7** | 诺特定理的对称性流管与局部能量-动量守恒通量的几何锻造 | `§1.4` 大自然的经济学：最小势能、最小作用量与欧拉–拉格朗日方程（紧接于定理 1.6 与全书乘子密码解析之后） | 几何原理图 | 矢量概念几何图（射丛截面滑移分解 + 对称性-乘子-守恒流映射框图） |
| **图 1.8** | 李群标度变换轨道、自相似坍缩剖面与 1945 年 Trinity 核试验火球半径 t^(2/5) 标度验证 | `§1.5` 量纲分析、标度变换群与自相似性（紧接于计算实验室 1.2 代码块之后） | 数值模拟可视化 / 实验对照图 | Python `SciPy` + `SymPy`（`sec01_05_taylor_sedov_scaling.py`）1×3 三联出版级科学图板 |

---

## 图 1.1：欧拉固定控制体通量平衡与拉格朗日随体流映射的几何对偶

- **输出文件（Output File）**：`./img/fig_1_1.png`（源文件 `./img/fig_1_1.html`）

- **插入位置（Exact Location）**：`chap_1.md` 第 `1.1.3` 小节，紧接于 **命题 1.1（从积分守恒律到局部偏微分方程）** 证明完毕及公式 `(1.4)` 下方、物理洞察框上方（正文第 107–109 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 采用左右双联水平并排构图 `(a)` 与 `(b)`，画幅比例 `16:7`，浅白学术底色。
  - **左子图 `(a)`（欧拉空间固定视角）**：绘制二维平面背景流场流线（淡灰蓝色平滑流线簇），中央用深海军蓝粗实线围出一个固定不动的光滑肾形闭合控制体 $\mathcal{U}$，其边界 $\partial\mathcal{U}$ 上均匀选取 6 个代表点画出垂直指向外部的单位外法向矢量 $\boldsymbol{\nu}$（墨绿色短粗箭头）与局部通量矢量 $\mathbf{J}(x,t)$（珊瑚红箭头）。在控制体左侧迎流段（$\mathbf{J}\cdot\boldsymbol{\nu} < 0$，夹角为钝角）用淡青色半透明弧带高亮“净流入区”；在右侧背流段（$\mathbf{J}\cdot\boldsymbol{\nu} > 0$，夹角为锐角）用暖橙色半透明弧带高亮“净流出区”；内部点缀淡金色星形光晕表示体源项 $S(x,t) > 0$。
  - **右子图 `(b)`（拉格朗日随体运动与雷诺输运几何）**：左侧半透明虚线轮廓画出 $t = 0$ 初始物质区域 $\mathcal{U}_0$，沿弯曲轨迹束 $\Phi_t(X)$ 推前至右侧时刻 $t$ 的实线区域 $\mathcal{U}_t = \Phi_t(\mathcal{U}_0)$，并叠加极短时间步 $t + dt$ 后的虚线扩张轮廓 $\mathcal{U}_{t+dt}$。重点用琥珀色半透明阴影高亮填充 $\partial\mathcal{U}_t$ 与 $\partial\mathcal{U}_{t+dt}$ 之间夹着的无穷小月牙形扫掠薄壳层，并在右上局部圆形放大镜中清晰切出一块底面微元为 $dS$、斜边位移为 $\mathbf{v}\,dt$、法向高为 $(\mathbf{v}\cdot\boldsymbol{\nu})\,dt$ 的斜柱体微元，直观展示扫掠体积微元 $dV_{\mathrm{sweep}} = (\mathbf{v}\cdot\boldsymbol{\nu})\,dt\,dS$。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 坐标范围：$(x_1, x_2) \in [-2.2, 2.8] \times [-1.8, 1.8]$。
  - 闭合控制体 $\mathcal{U}$（及 $\mathcal{U}_0$）边界参数曲线（$\theta \in [0, 2\pi)$）：
    $$x_1(\theta) = R_0\big(\cos\theta + 0.22\cos 2\theta\big) + c_x, \qquad x_2(\theta) = R_0\big(0.85\sin\theta - 0.15\sin 2\theta\big) + c_y,$$
    其中 `(a)` 中取 $R_0 = 1.05, (c_x, c_y) = (0, 0)$；`(b)` 中初始域 $\mathcal{U}_0$ 取 $R_0 = 0.72, (c_x, c_y) = (-1.15, -0.25)$。
  - 背景可压缩拉伸速度场：$\mathbf{v}(x_1, x_2) = \big(1.1 + 0.25 x_1,\; 0.35\sin(1.2 x_1) + 0.18 x_2\big)$（具有正散度 $\nabla\cdot\mathbf{v} = 0.43 > 0$，从而流映射雅可比 $J(X,t) = e^{0.43 t} > 1$ 真实展现体积膨胀！）。在 `(b)` 中用 RK4 精确积分流映射至 $t = 1.45$ 得 $\mathcal{U}_t$，再积分至 $t + dt = 1.63$ 得外圈扫掠边界 $\mathcal{U}_{t+dt}$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 `(a)` 标注：固定控制体 $\mathcal{U}$、边界 $\partial\mathcal{U}$、单位外法向 $\boldsymbol{\nu}$（**严禁写为 $\mathbf{n}$**）、通量 $\mathbf{J}$、流入侧 $\mathbf{J}\cdot\boldsymbol{\nu} < 0$、流出侧 $\mathbf{J}\cdot\boldsymbol{\nu} > 0$、内部源 $S(x,t)$。
  - 子图 `(b)` 标注：初始物质域 $\mathcal{U}_0$、流映射 $x = \Phi_t(X)$、随体域 $\mathcal{U}_t$、膨胀率 $J = \det D\Phi_t$、放大镜标注边界微元 $dS$、外法向 $\boldsymbol{\nu}$、位移 $\mathbf{v}\,dt$、扫掠高度 $(\mathbf{v}\cdot\boldsymbol{\nu})\,dt$。
  - **完整图注**：**图 1.1 欧拉固定控制体与拉格朗日随体输运的几何对偶。** (a) 空间固定控制体 $\mathcal{U}$ 上的收支账本：物理量变化率由内部源项 $S$ 与穿过边界 $\partial\mathcal{U}$ 的外法向通量 $\mathbf{J}\cdot\boldsymbol{\nu}$ 共同决定；(b) 拉格朗日流映射 $\Phi_t$ 推动物质域演化的雷诺输运机制：无穷小时间 $dt$ 内随体边界向外扩张扫掠出的薄壳体积恰好等于 $(\mathbf{v}\cdot\boldsymbol{\nu})\,dt\,dS$，局部体积膨胀率由散度 $\nabla\cdot\mathbf{v}$ 控制。
- **教学目标（Pedagogical Purpose）**：让读者一眼辨明欧拉方程中负号 $-\int_{\partial\mathcal{U}}\mathbf{J}\cdot\boldsymbol{\nu}\,dS$ 的外法向几何来源，并把抽象的雷诺输运定理式 (1.3) 与雅可比求导转化为触手可及的“边界扫掠薄壳”图像。

---

## 图 1.2：三维空间中 k-微分形式的几何测量图谱与“边界的边界为空”对偶律

- **输出文件（Output File）**：`./img/fig_1_2.png`（源文件 `./img/fig_1_2.html`）

- **插入位置（Exact Location）**：`chap_1.md` 第 `1.2.4` 小节，紧接于 **定理 1.2（广义 Stokes 定理）** 下方的四大经典公式对照表之后（正文第 264–266 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 上下两层复合构图（总比例 `16:10`）：
  - **上排四联小图 `(a0)`–`(a3)`（$\mathbb{R}^3$ 中 $0, 1, 2, 3$-形式的无度量几何真身）**：
    - `(a0)` **0-形式 $f \in \Omega^0$**：三维空间连续标量势雾状浓淡云，标出两个带正负定向号的采样点 $-p$ 与 $+q$，测量差值 $f(q) - f(p)$；
    - `(a1)` **1-形式 $\alpha \in \Omega^1$**：一组半透明海蓝色平行弯曲等势薄片（Laminae），一条亮橙色有向空间曲线 $\gamma$ 从中穿过，每一个穿透交点处画一颗高亮圆珠，直观表现“线积分 = 曲线刺穿片层的净次数”；
    - `(a2)` **2-形式 $\beta \in \Omega^2$**：两组薄片正交相交编织成的翡翠绿有向蜂窝通量细管束（Flux Tubes），一张浅紫红色有向曲面片 $\Sigma$ 横截管束，展示“面积分 = 穿过有向曲面的通量管净根数（无需法向量与点积！）”；
    - `(a3)` **3-形式 $\mu \in \Omega^3$**：三组薄片切割出的三维半透明晶格体元小盒，有向控制体 $\mathcal{U}$ 包裹其中，计数内部有向晶格总数。
  - **下排宽幅主图 `(b)`（微观环量抵消与 $\partial^2\Sigma = \varnothing \leftrightarrow d^2 = 0$）**：绘制一张隆起的光滑抛物帽曲面 $\Sigma \subset \mathbb{R}^3$ 及其精细三角剖分网格。在每个小三角形内部画出一个逆时针诱导环形箭头（代表局部外微分 $d\alpha$）；用醒目的红蓝双向对冲箭头放大展示任意两个相邻三角形共享的**内部公共棱**：左三角形沿该棱向上走，右三角形沿该棱向下走，一正一负精确抵消为零！唯独最外圈无邻居遮挡的闭合边界环 $\partial\Sigma$（金色加粗有向闭曲线，标注起点与终点重合、无任何端点 $\partial(\partial\Sigma) = \varnothing$）完整保留下来。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - `(a1)` 片层族等值面：$u(x_1, x_2, x_3) = x_1 + 0.25(x_2^2 + x_3^2) = c_m\ (c_m \in \{-1.0, -0.5, 0, 0.5, 1.0\})$；穿刺曲线 $\gamma(s) = (s,\, 0.6\sin(2s),\, 0.4\cos(2s)),\ s \in [-1.3, 1.3]$。
  - `(b)` 抛物帽有向曲面：$\Psi(r, \theta) = \big(r\cos\theta,\, r\sin\theta,\, 1.2(1 - r^2)\big),\ r \in [0, 1],\ \theta \in [0, 2\pi)$，采用 3 层径向环与 12 等分角向剖分生成标准三角网格。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 上排标注：$\Omega^0(\mathbb{R}^3)\xrightarrow{d=\nabla}\Omega^1(\mathbb{R}^3)\xrightarrow{d=\nabla\times}\Omega^2(\mathbb{R}^3)\xrightarrow{d=\nabla\cdot}\Omega^3(\mathbb{R}^3)$，以及 $\int_{\partial\gamma} f$、$\int_\gamma \alpha$、$\int_\Sigma \beta$、$\int_{\mathcal{U}} \mu$。
  - 下排标注：有向曲面 $\Sigma$、内部公共棱反向相消 $e_{ij} + e_{ji} = 0$、闭合外边界 $\partial\Sigma$、拓扑恒等式 $\langle \Sigma, d\omega\rangle = \langle \partial\Sigma, \omega\rangle$ 与 $\partial(\partial\Sigma) = \varnothing \iff d^2 = 0$。
  - **完整图注**：**图 1.2 微分形式的无度量几何图谱与广义 Stokes 定理的微观抵消机制。** (a0–a3) 三维空间中 0-形式（点采样）、1-形式（等值片层）、2-形式（蜂窝通量管）与 3-形式（体晶格）分别与 $0, 1, 2, 3$ 维有向流形天然配对积分，无需借助任何黎曼度量；(b) 将有向曲面 $\Sigma$ 剖分为微观面片后，相邻面片在内部公共棱上的边界积分严格反向相消，仅余外围无端点的闭合回路 $\partial\Sigma$（$\partial^2\Sigma = \varnothing$），从几何根源上阐明广义 Stokes 定理与幂零律 $d^2 = 0$。
- **教学目标（Pedagogical Purpose）**：彻底扭转学生把 1-形式和 2-形式都画成普通箭头的思维定势，建立外微分“数片层、数通量管、内部棱对消”的终身几何直觉。

---

## 图 1.3：黎曼度量与各向异性介质中的 Hodge 星算子正交翻转几何

- **输出文件（Output File）**：`./img/fig_1_3.png`（源文件 `./img/fig_1_3.html`）

- **插入位置（Exact Location）**：`chap_1.md` 第 `1.3.2` 小节，紧接于 **命题 1.2（Laplace–Beltrami 算子与各向异性扩散的内蕴几何）** 与二维共形特权透视框之后（正文第 346–348 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 左右双联精细对比图 `(a)` 与 `(b)`，比例 `16:7.5`，坐标域 $[-2, 2]^2$。
  - **左子图 `(a)`（各向同性欧氏度量 $A = I_2$）**：绘制点热源同心圆等温线簇 $u(x) = \text{const}$（深蓝色实线，加密表示 1-形式 $du$ 的薄片密度），叠加从中心呈放射状向外发散的热通量流线簇 $-\star du$（绯红色带箭头实线）。在点 $p_0 = (1.0, 0.6)$ 处画出灰白色度量单位圆 $|v|_g = 1$，标示通量方向与等温线切线成严格 $90^\circ$ 欧氏直角。
  - **右子图 `(b)`（层状倾斜各向异性晶体导热张量 $A \neq I_2$）**：背景用淡灰色细斜纹暗示沿 $35^\circ$ 方向高导热石墨烯/云母晶面（沿晶面导热率是垂直晶面的 $6$ 倍！）。展示同一圆形等温线族 $u(x) = -\frac{1}{2}(x_1^2 + x_2^2)$ 下，1-形式 $du$ 的几何薄片一模一样（因为外微分 $d$ 不依赖材料度量！），但经材料 Hodge 星算子 $-\star_A du$ 翻转出的真实热通量矢量 $\mathbf{J} = -A\nabla u$（绯红色流线）发生强烈偏折，向 $35^\circ$ 高导热主轴方向汇聚！在同一点 $p_0$ 处叠加倾斜度量单位椭圆 $g_{ij}v^i v^j = 1$，用切线构造清晰展示：虽然 $\mathbf{J}$ 与等温线在欧氏视觉上斜交（非 $90^\circ$），但它在内蕴黎曼度量 $g_A$ 下与等温线切向量**严格 $g_A$-正交**（椭圆共轭直径关系）！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 测试标量温度场：$u(x_1, x_2) = 2.0 - 0.5(x_1^2 + x_2^2)$，故 $du = -x_1 dx^1 - x_2 dx^2$ 在 `(a)` 与 `(b)` 中完全相同（等值圆半径 $r = 0.5, 0.9, 1.3, 1.7$）。
  - 子图 `(a)`：导热张量 $A_{\mathrm{iso}} = \begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}$，通量 $\mathbf{J}_{\mathrm{iso}} = -\nabla u = (x_1, x_2)^\top$。
  - 子图 `(b)`：主轴旋转角 $\theta_0 = 35^\circ$，主热导率 $\lambda_1 = 3.0,\ \lambda_2 = 0.5$，旋转矩阵 $R(\theta_0) = \begin{pmatrix}\cos\theta_0 & -\sin\theta_0 \\ \sin\theta_0 & \cos\theta_0\end{pmatrix}$，对称正定张量 $A = R(\theta_0)\operatorname{diag}(3.0, 0.5)R(\theta_0)^\top \approx \begin{pmatrix} 2.177 & 1.174 \\ 1.174 & 1.323 \end{pmatrix}$。真实热通量矢量场为 $\mathbf{J}_{\mathrm{aniso}}(x) = -A\nabla u(x) = A x$；局部内蕴度量椭圆由 $x^\top A^{-1} x = \text{const}$ 绘出。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - `(a)` 标注：等势片层 $du \in \Omega^1$、欧氏度量圆 $\delta_{ij}$、正交通量 $-\star du$、$90^\circ$ 直角标。
  - `(b)` 标注：同一 $du \in \Omega^1$（纯拓扑不变）、各向异性张量 $A(x)$、内蕴度量椭圆 $g_A$、偏折通量 $-\star_A du \leftrightarrow -A\nabla u$、内蕴正交记号 $\langle T_{\mathrm{iso}}, \mathbf{J}\rangle_{g_A} = 0$。
  - **完整图注**：**图 1.3 Hodge 星算子作为空间度量与材料本构关系的几何化身。** (a) 各向同性欧氏介质中，$\star$ 将温度梯度 1-形式 $du$ 正交翻转为沿径向流出的热通量 $-\star du$；(b) 在主轴倾角 $35^\circ$、导热比 $6:1$ 的层状各向异性晶体中，纯外微分 $du$ 丝毫未变，但本构算子 $\star_A$ 顺应内蕴黎曼度量椭圆 $g_A$ 的共轭正交方向，驱使热通量向高导热晶面强烈偏折。
- **教学目标（Pedagogical Purpose）**：用最直观的几何对比钉死 `§1.3` 核心洞见——“$d$ 不含度量，唯独 $\star$ 承载度量与材料本构”，同时为第 12 章非连续界面折射埋下伏笔。

---

## 图 1.4：四维闵可夫斯基时空中电磁场 2-形式 F 与对偶场 ★F 的光锥结构

- **输出文件（Output File）**：`./img/fig_1_4.png`（源文件 `./img/fig_1_4.html`）

- **插入位置（Exact Location）**：`chap_1.md` 第 `1.3.3` 小节，紧接于 **定理 1.3（麦克斯韦电磁方程组的外微分协变形式与光波涌现）** 与介质电动力学洞察框之后（正文第 395–397 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 单幅高质感三维时空透视图（压去第三空间维 $x_3$ 或以右侧小伴随轴标示，主坐标系横轴为空间 $(x_1, x_2)$、竖直向上轴为时间坐标 $x^0 = ct$），比例 `14:10`。
  - 中央原点处矗立双向对称半透明金青色**洛伦兹因果光锥** $\mathcal{C} = \{-(x^0)^2 + x_1^2 + x_2^2 + x_3^2 = 0\}$（未来光锥 $x^0 > 0$ 与过去光锥 $x^0 < 0$，母线倾角 $45^\circ$，代表真空光速轨迹 $|dx/dt| = c$）。
  - 在原点切空间中用两组鲜明对比的彩色有向平行四边形面元展示 2-形式对偶翻转：
    1. **类时电通量面元 $\frac{1}{c}E_1\,dx^1\wedge dx^0$**（亮品红色竖直矩形面片，张在空间 $x^1$ 轴与时间 $x^0=ct$ 轴之间，位于光锥横截竖直平面上）；
    2. 经洛伦兹 Hodge 星算子 $\star$ 作用箭头（带弯曲金色弧线标注 $\star : \Omega^2 \to \Omega^2,\ \star^2 = -\operatorname{Id}$）后，翻转为水平空间平面上的**类空面元 $+dx^2\wedge dx^3$**（翠绿色水平面片，对应对偶场 $\star F$ 中的空间通量项）！
  - 在未来光锥母线上画出一列沿 $x^1$ 方向以光速 $x^1 = ct$ 奔跑的平面电磁波包示意图（互相垂直振荡的 $\mathbf{E}$ 与 $\mathbf{B}$ 满足 $|E| = c|B|$，此时 $F$ 成为光锥上的零自对偶特征形式）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 东海岸洛伦兹度量：$\eta = \operatorname{diag}(-1, +1, +1, +1)$，$x^0 = ct \in [-2.0, 2.0]$，光锥曲面网格 $x_1(r,\theta) = r\cos\theta,\ x_2(r,\theta) = r\sin\theta,\ x^0 = \pm r\ (r \in [0, 1.8],\ \theta \in [0, 2\pi))$。
  - 对偶映射精确公式展示：
    $$F = \frac{1}{c}E\wedge dx^0 + B \;\xrightarrow{\;\;\star_\eta\;\;}\; \star F = -B\wedge dx^0 + \frac{1}{c}\star_3 E, \qquad \Delta_H A = \frac{1}{c^2}(\partial_t^2 - c^2\Delta)A.$$
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 坐标轴：$x^0 = ct$（竖轴）、$x_1, x_2$（水平空间轴）；光锥母线标注 $ds^2 = -(c\,dt)^2 + |dx|^2 = 0\ (|dx/dt| = c = 1/\sqrt{\varepsilon_0\mu_0})$。
  - 面元与方程框标注：左侧拓扑半壁 $dF = 0$（无磁单极 $\nabla\cdot\mathbf{B}=0$ + 法拉第定律 $\nabla\times\mathbf{E}+\partial_t\mathbf{B}=\mathbf{0}$，**不依赖光锥度量**）；右侧动力学半壁 $d\star F = J$（高斯定律 + 安培-麦克斯韦定律，**由光锥 Hodge 星 $\star$ 耦合**）。
  - **完整图注**：**图 1.4 四维闵可夫斯基时空中电磁 2-形式 $F$、对偶场 $\star F$ 与因果光锥。** 在东海岸洛伦兹度量 $\eta = \operatorname{diag}(-1,+1,+1,+1)$ 下，Hodge 星算子 $\star$ 将时空类时电面元 $\frac{1}{c}E_i dx^i\wedge dx^0$ 与纯空间类空磁面元 $B_k dx^i\wedge dx^j$ 跨光锥互相翻转（$\star^2 = -\operatorname{Id}$），将纯拓扑方程 $dF=0$ 与含源本构方程 $d\star F = J$ 耦合激发为沿光锥母线传播的电磁波。
- **教学目标（Pedagogical Purpose）**：让读者从四维时空几何高度领悟为什么电磁学一分为二（无度量拓扑律 vs 洛伦兹度量本构律），并看清光速 $c$ 正是时空 Hodge 星算子的几何指纹。

---

## 图 1.5：多连通带孔域上复杂旋涡场的离散外微分（DEC）Helmholtz–Hodge 正交分解

- **已生成文件**：[`./img/fig_1_5.png`](./img/fig_1_5.png)（矢量源 [`./img/fig_1_5.html`](./img/fig_1_5.html)）

- **插入位置（Exact Location）**：`chap_1.md` 第 `1.3.4` 小节，紧接于 **【计算实验室 1.1】基于离散外微分（DEC）的多连通流场精确分解（`sec01_03_hodge_helmholtz.py`）** 代码块正下方（正文第 504–506 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - `2 × 2` 四联正方形/宽矩形子图阵列 `(a)(b)(c)(d)`，总画幅比例 `16:11`。所有四个子图共享同一个二维双孔多连通计算域 $\Omega = [-2.0, 2.0]\times[-1.4, 1.4] \setminus (B_1 \cup B_2)$（内部挖去两个纯白带深灰边框的圆形障碍孔 $B_1, B_2$，故第一 Betti 数 $b_1(\Omega) = 2$）。
  - **子图 `(a)`（输入合成场 $\omega$ + 局部原始/对偶网格放大窗）**：背景绘制浅灰 Delaunay 三角剖分棱网，叠加总输入矢量场流线（深靛蓝色流线，同时含源汇发散、局部涡斑与绕两圆孔旋转环流）；右上角嵌入圆形放大窗，用实线画 Delaunay 原始三角形 $(V,E,F)$、虚线画连接外心的 Voronoi 对偶多边形网 $(V^*, E^*, F^*)$，标出正交对偶棱长比 $w_e = |e^*|/|e|$。
  - **子图 `(b)`（无旋梯度势分量 $\omega_{\mathrm{grad}} = d_0\alpha$）**：底图渲染顶点标量势 $\alpha$ 的连续等值热力图（`RdBu_r` 配色：左上方暖红源峰 $\alpha_{\max}$，右下方冷蓝汇谷 $\alpha_{\min}$），白色带箭头流线从源区平滑无旋地绕过双孔直抵汇区，绕任意闭合回路环量严格为零。
  - **子图 `(c)`（局部无散余恰当涡分量 $\omega_{\mathrm{curl}} = \star_1^{-1}d_1^\top\phi$）**：底图渲染对偶流函数 $\phi$ 的等值热力图（`PRGn` 紫绿配色：外框边界及两个内圆孔边界上 $\phi \equiv 0$ 呈纯白色！），流线严格沿着 $\phi$ 的闭合等高线旋转形成局部双涡核，跨任何边界均无穿透，且绕两个圆孔的净拓扑环量为零。
  - **子图 `(d)`（调和拓扑环流分量 $\omega_{\mathrm{harm}} = \omega - \omega_{\mathrm{grad}} - \omega_{\mathrm{curl}} \in \mathcal{H}^1_h$）**：底图按局部动能密度 $|\mathbf{V}_{\mathrm{harm}}|$ 着淡琥珀金色，流线清晰呈现**既无源汇发散（$\delta_1\omega_{\mathrm{harm}}=0$）、又无局部旋度（$d_1\omega_{\mathrm{harm}}=0$）**的纯粹大范围拓扑环流——环绕左孔逆时针净环量 $\Gamma_1 = +2.5$、环绕右孔顺时针净环量 $\Gamma_2 = -1.8$！底部附一行机器精度正交性校验角标：`||d1 d0||_max = 0.0, |<omega_grad, omega_curl>_{star1}| = 1.4e-16`。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 多连通计算域：外矩形 $[-2.0, 2.0]\times[-1.4, 1.4]$，左圆孔 $B_1$ 圆心 $c^{(1)} = (-0.85, 0.0)$、半径 $r_1 = 0.42$；右圆孔 $B_2$ 圆心 $c^{(2)} = (+0.85, 0.0)$、半径 $r_2 = 0.42$。采用约束 Delaunay 网格生成约 $|V| \approx 1800$ 个顶点、$|F| \approx 3400$ 个锐角为主三角形。
  - 精确解析输入矢量场 $\mathbf{V}(x_1, x_2) = \mathbf{V}_p + \mathbf{V}_v + \mathbf{V}_h$（通过 `dec_helmholtz_hodge_2d` 采样棱线积分后盲分解复原！）：
    1. 源汇势场：$\mathbf{V}_p = \nabla\alpha_0$，其中 $\alpha_0(x) = 0.8\exp\!\big(-1.5|(x_1+1.3, x_2-0.8)|^2\big) - 0.8\exp\!\big(-1.5|(x_1-1.3, x_2+0.8)|^2\big)$；
    2. 紧支局部涡场：$\mathbf{V}_v = (\partial_{x_2}\psi_0,\, -\partial_{x_1}\psi_0)$，其中 $\psi_0(x) = 0.6\exp\!\big(-3.0|(x_1, x_2-0.75)|^2\big) - 0.5\exp\!\big(-3.0|(x_1, x_2+0.75)|^2\big)$（在内外边界处指数衰减近似为零）；
    3. 双孔拓扑环流项：$\mathbf{V}_h(x) = \frac{\Gamma_1}{2\pi}\frac{(-(x_2 - c_2^{(1)}),\, x_1 - c_1^{(1)})}{|x - c^{(1)}|^2} + \frac{\Gamma_2}{2\pi}\frac{(-(x_2 - c_2^{(2)}),\, x_1 - c_1^{(2)})}{|x - c^{(2)}|^2}$，取 $\Gamma_1 = +2.5,\ \Gamma_2 = -1.8$。
  - 面片中心矢量重构：由棱 1-形式 $\omega_e$ 用 Whitney 1-形式分片线性插值在每个三角形重心重构二维箭头供 `streamplot` / `quiver` 绘制。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 四子图标题：`(a) 输入总流场 ω 与 Delaunay-Voronoi 对偶网格`；`(b) 无旋梯度分量 d₀α (ker d₁ 恰当子空间)`；`(c) 局部无散涡分量 ★₁⁻¹d₁ᵀφ (im δ₂ 余恰当子空间)`；`(d) 调和拓扑环流分量 γ ∈ H¹_h (dim = b₁(Ω) = 2)`。
  - 孔洞标注：$\Gamma_1 = \oint_{\partial B_1}\gamma \approx +2.50$，$\Gamma_2 = \oint_{\partial B_2}\gamma \approx -1.80$。
  - **完整图注**：**图 1.5 二维双孔多连通域上基于离散外微分（DEC）的精确 Helmholtz–Hodge 正交分解。** (a) 混合源汇、局部双涡与绕孔环流的输入场及原始-外心对偶网格；(b) 由离散泊松方程解出的无旋势流 $d_0\alpha$；(c) 边界流函数为零的局部无散涡旋场 $\star_1^{-1}d_1^\top\phi$；(d) 正交剩余的二维调和 1-形式 $\omega_{\mathrm{harm}}$，凭借纯整数关联矩阵恒等式 $d_1 d_0 \equiv \mathbf{0}$ 无泄漏地分离出环绕两个拓扑孔洞的净环流模态。
- **教学目标（Pedagogical Purpose）**：将抽象的定理 1.4（Hodge 分解）与 `§1.2.5` 的 de Rham 上同调孔洞维数 $b_1(\Omega) = 2$ 转化为震撼的视觉实证，展示保结构离散外微分相对于传统差分的压倒性拓扑优势。

---

## 图 1.6：无穷维构型流形上的势能谷底极小化与拉格朗日作用量鞍点驻相几何

- **已生成文件**：[`./img/fig_1_6.png`](./img/fig_1_6.png)（矢量源 [`./img/fig_1_6.html`](./img/fig_1_6.html)）

- **插入位置（Exact Location）**：`chap_1.md` 第 `1.4.2` 小节，紧接于 Weierstrass 反例数学警示框之后、`§1.4.3` 动态演化变分标题之前（正文第 564–566 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 左右双联三维地形几何对比图 `(a)` 与 `(b)`，画幅比例 `16:7.5`。
  - **左子图 `(a)`（椭圆静态变分——正定凸能量碗）**：主画面绘制光滑向四周高高翘起的蔚蓝色三维旋转椭圆抛物碗曲面 $\mathcal{E}[u]$，横轴为无穷维函数空间中的两个代表性模态坐标 $(c_1, c_2)$（对应 $u = u_* + c_1\varphi_1 + c_2\varphi_2$），碗底最低点发光金球标示唯一椭圆平衡解 $u_*$，水平切平面贴于谷底（标注 $\delta\mathcal{E}[u_*](\varphi) = 0$）。左下角小插图画出对应的物理原型：固定在马鞍形闭合边界框上的弹性肥皂膜从虚线扰动构型 $u_* + \varepsilon\varphi$ 松弛回实线极小面积曲面 $u_*$。
  - **右子图 `(b)`（双曲动态变分——不定号 Hamilton 作用量马鞍面）**：主画面绘制紫橙渐变色的三维双曲抛物面（马鞍面 Saddle Surface）$\mathcal{S}[u] = \int_{t_1}^{t_2}\int_\Omega \big(\frac{1}{2}u_t^2 - \frac{c^2}{2}|\nabla u|^2\big)dx\,dt$！其中沿水平右前轴（代表**高频时间颤动方向** $\delta u_{\mathrm{time}}$，动能项 $+\frac{1}{2}u_t^2$ 主导）曲面急剧向上弯起趋向 $+\infty$；沿水平左前轴（代表**高频空间褶皱方向** $\delta u_{\mathrm{space}}$，负势能项 $-\frac{c^2}{2}|\nabla u|^2$ 主导）曲面急剧向下弯落趋向 $-\infty$！真实双曲波动演化历史 $u_{\mathrm{wave}}(x,t)$ 精准坐落在正中央水平切面相切的**鞍部驻点**上（标注 $\delta\mathcal{S}[u_{\mathrm{wave}}](\varphi) = 0$，非极小亦非极大！）。右下角小插图画出连接 $t=t_1$ 与 $t=t_2$ 两端固定弦构型的时空波动世界片（Worldsheet）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 `(a)` 绘图曲面：$Z_{\mathrm{ellip}}(\xi_1, \xi_2) = 0.65\xi_1^2 + 0.95\xi_2^2 + 0.2$，$(\xi_1, \xi_2) \in [-1.6, 1.6]^2$，谷底驻点 $(0, 0, 0.2)$。
  - 子图 `(b)` 绘图曲面：$Z_{\mathrm{hyp}}(\eta_{\mathrm{time}}, \eta_{\mathrm{space}}) = 0.75\eta_{\mathrm{time}}^2 - 0.75\eta_{\mathrm{space}}^2$，$(\eta_{\mathrm{time}}, \eta_{\mathrm{space}}) \in [-1.6, 1.6]^2$，鞍点 $(0, 0, 0)$，叠加经过鞍点的两条主曲率抛物线（亮品红向上开口曲线与亮青色向下开口曲线）。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - `(a)` 标注：势能泛函 $\mathcal{E}[u] = \int_\Omega F(x,u,\nabla u)\,dx$、极小平衡态 $u_*$、切向量微扰 $\varphi$、一阶变分 $\delta\mathcal{E}[u_*](\varphi)=0 \implies -\Delta u_* = f$。
  - `(b)` 标注：Hamilton 作用量 $\mathcal{S}[u] = \iint (\frac{1}{2}u_t^2 - \frac{c^2}{2}|\nabla u|^2)\,dx\,dt$、时间振荡模态轴（$\mathcal{S}\uparrow +\infty$）、空间波纹模态轴（$\mathcal{S}\downarrow -\infty$）、鞍部驻点 $\delta\mathcal{S}[u]=0 \implies \Box u = 0$。
  - **完整图注**：**图 1.6 静态最小势能原理与动态 Hamilton 驻相作用量原理的无穷维地形对比。** (a) 椭圆型平衡问题对应正定强制的凸能量碗，平衡解 $u_*$ 位于全局谷底；(b) 双曲型波动演化因拉格朗日密度取“动能减势能”，使作用量泛函 $\mathcal{S}[u]$ 在无穷维时空历史流形上呈现向上（时间高频）与向下（空间高频）双向无限延伸的马鞍面，真实波动解位于一阶导数为零的鞍点。
- **教学目标（Pedagogical Purpose）**：一眼破除初学者误以为“最小作用量原理真的是求全局最小值”的普遍迷思，从能量二次型正定 vs 不定号的地形差异直接预见第 4 章椭圆与双曲方程的分野。

---

## 图 1.7：诺特定理的对称性流管与局部能量-动量守恒通量的几何锻造

- **已生成文件**：[`./img/fig_1_7.png`](./img/fig_1_7.png)（矢量源 [`./img/fig_1_7.html`](./img/fig_1_7.html)）

- **插入位置（Exact Location）**：`chap_1.md` 第 `1.4.4` 小节，紧接于 **定理 1.6（经典场论诺特定理与正则能量–动量张量）** 与四大乘子解析段落之后（正文第 646–648 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 上下分栏结构化几何原理图，比例 `16:9.5`。
  - **上半部（射丛截面推移与特征乘子 $Q$ 的几何解剖）**：在 $(x^\mu, u)$ 空间中画出原光滑解曲面截面 $u = u(x)$（深蓝色光滑波状曲线/曲面）及其经单参数李群无穷小变换 $\tilde{x} = x + s X,\ \tilde{u} = u + s\Phi$ 推前后的新截面 $\tilde{u}(\tilde{x})$（淡蓝色虚线曲面）。在固定底空间坐标点 $x$ 处立一根竖直标尺，用直角三角形矢量分解清晰标出：斜向总推移箭头 $(s X, s\Phi)$ = 沿解曲面切向滑移 $(s X, s X^\nu\partial_\nu u)$ + **纯竖直原地变形向量 $(0,\; s(\Phi - X^\nu\partial_\nu u)) = (0,\; s Q)$**！
  - **下半部（全书“对称性 $\to$ 诺特特征乘子 $Q$ $\to$ 守恒流 $\partial_\mu J^\mu = 0$”四通道罗塞塔石碑图谱）**：用四条并列精致流线管道展示同一恒等式 $\partial_\mu J^\mu = \operatorname{EL}[u]\cdot Q$ 如何锻造出全书四大核心先验估计：
    1. **时间平移** $t \mapsto t + s$ $\longrightarrow$ 乘子 $Q = -\partial_t u$ $\longrightarrow$ **能量守恒** $\partial_t e + \nabla\cdot\mathbf{P} = 0$；
    2. **空间平移** $x_j \mapsto x_j + s$ $\longrightarrow$ 乘子 $Q = -\partial_{x_j} u$ $\longrightarrow$ **波场动量与应力张量** $\partial_t p_j + \partial_i T^i{}_j = 0$；
    3. **标度伸缩** $(x, u) \mapsto (e^s x, e^{-\frac{n-2}{2}s}u)$ $\longrightarrow$ 乘子 $Q = -(x\cdot\nabla u + \frac{n-2}{2}u)$ $\longrightarrow$ **Pohozaev / Virial / Morawetz 估计**；
    4. **规范相位旋转** $u \mapsto e^{-is}u$ $\longrightarrow$ 乘子 $Q = -iu$ $\longrightarrow$ **量子 $L^2$ 质量/电荷守恒**。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 上半部示范曲线：$u(x) = 0.55\sin(1.6 x) + 1.1\ (x \in [0, 3.5])$，平移与抬升参数 $(s X, s\Phi) = (0.35, 0.25)$，新曲线 $\tilde{u}(\tilde{x}) = u(\tilde{x} - 0.35) + 0.25$，在 $x_0 = 1.2$ 处精确标出切斜率段 $s X u'(x_0)$ 与竖直差 $s Q(x_0) = s(\Phi - X u'(x_0))$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 核心公式高亮框：$\sum_{\mu=0}^n \partial_\mu J^\mu = \operatorname{EL}[u]\cdot Q$，其中 $Q = \Phi - X^\nu\partial_\nu u$，$T^\mu{}_\nu = \frac{\partial\mathcal{L}}{\partial(\partial_\mu u)}\partial_\nu u - \delta^\mu_\nu\mathcal{L}$。
  - **完整图注**：**图 1.7 诺特定理的几何机制与偏微分方程“乘子法”的对称性总密码。** 上：连续对称变换 $(X^\mu, \Phi)$ 对场截面 $\operatorname{Graph}(u)$ 的推移在固定时空点 $x$ 处等价于纯垂直特征变分 $Q = \Phi - X^\nu\partial_\nu u$；下：时间平移、空间平移、标度扩张与相位旋转四类对称性通过同一算子恒等式 $\partial_\mu J^\mu = \operatorname{EL}[u]\cdot Q$ 自动锻造出贯穿全书的能量、动量、Pohozaev/Virial 与质量守恒律。
- **教学目标（Pedagogical Purpose）**：彻底消除后续章节先验估计中“为什么突然乘以 $\partial_t u$ 或 $x\cdot\nabla u$”的神秘感，在读者脑海中建立“看见对称性即写出乘子”的第一性直觉。

---

## 图 1.8：李群标度变换轨道、自相似坍缩剖面与 1945 年 Trinity 核试验火球半径 t^(2/5) 标度验证

- **已生成文件**：[`./img/fig_1_8.png`](./img/fig_1_8.png)（矢量源 [`./img/fig_1_8.html`](./img/fig_1_8.html)）

- **插入位置（Exact Location）**：`chap_1.md` 第 `1.5.4` 小节，紧接于 **【计算实验室 1.2】李群标度自动求解与 Trinity 核爆自相似积分（`sec01_05_taylor_sedov_scaling.py`）** 代码块正下方（正文第 821–823 行）。
- **视觉构图与子图布局（Composition & Layout）**：
  - `1 × 3` 横向三联旗舰科学可视化图板 `(a)(b)(c)`，画幅比例 `18:6.2`。
  - **左子图 `(a)`（标度变换群缩放与自相似坍缩示意）**：上半部分画出球形冲击波在三个不同物理时刻 $t_1 < t_2 < t_3$ 的径向压强分布曲线 $p(r, t_k)$（随时间推进半径按 $t^{2/5}$ 向右扩张、波前峰值压强按 $t^{-6/5}$ 剧烈下降）；下半部分带弯曲缩放箭头指向重标度自相似轴 $\xi = r / R(t) \in [0, 1]$，三条高低宽窄悬殊的物理曲线分毫不差地**坍缩重合（Data Collapse）**到唯一一条无量纲母曲线上！
  - **中子图 `(b)`（Taylor–Sedov 自相似内部结构精确数值解，$\gamma = 1.4$）**：横轴为无量纲径向自相似坐标 $\xi = r / R(t) \in [0, 1.05]$，纵轴为归一化比值 $[0, 1.15]$。同屏绘制 `solve_taylor_sedov_ode(1.4)` 算出的三条精确自相似剖面曲线：
    1. **归一化密度 $\rho(\xi)/\rho_1 = \frac{\gamma-1}{\gamma+1}G(\xi)$**（深海蓝粗实线）：在波前 $\xi = 1$ 处从环境值 $\rho_0/\rho_1 = 1/6 \approx 0.167$ 垂直阶跃跳升至 $1.0$（**6 倍极限压缩**！），向内急剧陡降（按 $\xi^{7.5}$），在 $\xi < 0.5$ 的广大中心核心区几乎贴近零轴（热真空腔！）；
    2. **归一化压强 $p(\xi)/p_1$**（绯红粗实线）：在 $\xi = 1$ 处取峰值 $1.0$，向内平缓下降并稳定在非零正中心压强平台 $p(0)/p_1 \approx 0.366$；
    3. **归一化径向速度 $v(\xi)/v_1 = \frac{\gamma+1}{2}\xi V(\xi)$**（墨绿虚划线）：从波前 $1.0$ 近乎线性单调递减至球心 $0$（斜率趋近 $\frac{\gamma+1}{2\gamma} \approx 0.857$）。
  - **右子图 `(c)`（1945 年 Trinity 核爆 25 帧高速摄影数据双对数标度验证）**：横轴为 $\log_{10}(t / \mathrm{s}) \in [-4.2, -1.0]$（顶部副轴标毫秒刻度 $0.1\ \mathrm{ms} \sim 100\ \mathrm{ms}$），纵轴为 $\log_{10}(R / \mathrm{m}) \in [0.9, 2.4]$（右侧副轴标米刻度 $10\ \mathrm{m} \sim 200\ \mathrm{m}$）。用空心深红圆圈叠加实心核绘制 G. I. Taylor（1950）论文表 1 中的**全部 25 个历史实测数据点**，叠加斜率严格固定为 $2/5 = 0.400$ 的黑色理论标度直线，展示跨越近三个数量级时间的惊人线性吻合！图内嵌入精致文本框给出反演结果：$S(1.4) = 1.0328$，$\rho_0 = 1.25\ \mathrm{kg/m^3}$，反演机械能 $E_0 \approx 7.19 \times 10^{13}\ \mathrm{J} \approx 17.2\ \mathrm{kt\ TNT}$。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 绝热指数 $\gamma = 1.4$，对数积分区间 $s = \ln(\gamma V - 1) \in [\ln(1/6),\, -32.0]$，采样点数 `4000`，严格执行 `chap_1.md` 计算实验室 1.2 中的 `solve_taylor_sedov_ode` 函数：
    - $p(\xi)/p_1 = \frac{\gamma + 1}{2}\xi^2 G(\xi) Z(\xi)$，$\rho(\xi)/\rho_1 = \frac{\gamma - 1}{\gamma + 1}G(\xi)$，$v(\xi)/v_1 = \frac{\gamma + 1}{2}\xi V(\xi)$，在 $\xi \in (1.0, 1.05]$ 画波前未扰动静止状态 $\rho/\rho_1 = 1/6,\ p/p_1 \approx 0,\ v/v_1 = 0$ 并用竖直虚线标出激波锋面 $\xi = 1$。
  - 完整 25 组 J. E. Mack / G. I. Taylor (1950) *Proc. R. Soc. A* **201**, p. 176 原始实验数组：
    - `t_ms = [0.10, 0.24, 0.38, 0.52, 0.66, 0.80, 0.94, 1.08, 1.22, 1.36, 1.50, 1.65, 1.79, 1.93, 3.26, 3.53, 3.80, 4.07, 4.34, 4.61, 15.0, 25.0, 34.0, 53.0, 62.0]`
    - `R_m = [11.1, 19.9, 25.4, 28.8, 31.9, 34.2, 36.3, 38.9, 41.0, 42.8, 44.4, 46.0, 46.9, 48.7, 59.0, 61.1, 62.9, 64.3, 65.6, 67.3, 106.5, 130.0, 145.0, 175.0, 185.0]`
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - `(a)` 标注：$p(r, t_k)$、标度群坍缩 $\xi = r / R(t)$、$R(t) \propto t^{2/5}$、$p_1(t) \propto t^{-6/5}$。
  - `(b)` 标注：$\xi = r / R(t)$、密度 $\rho/\rho_1$（波后 $6\rho_0$ 薄壳）、压强 $p/p_1$（中心正压平台 $0.366$）、速度 $v/v_1$、激波阵面 $\xi = 1$。
  - `(c)` 标注：$\log_{10}(t/\mathrm{s})$、$\log_{10}(R/\mathrm{m})$、Trinity 实测帧（Mack 1947 / Taylor 1950）、理论斜率 $2/5 = 0.40$、$E_0 \approx 17.2\ \mathrm{kt\ TNT}$。
  - **完整图注**：**图 1.8 李群标度自相似坍缩、Taylor–Sedov 强冲击波内部结构与 1945 年 Trinity 核爆标度律验证。** (a) 不同时刻的膨胀球面冲击波经标度变换后坍缩至单一无量纲曲线；(b) 数值求解可压缩欧拉自相似 ODE 得到的波内归一化密度（波前 6 倍极限压缩与中心抽空）、压强与速度分布（$\gamma = 1.4$）；(c) Trinity 核试验高速摄影测得的 25 组火球半径在跨越近三个数量级的时间窗口内精准落在斜率 $2/5$ 的理论直线上，无损反演出核爆能量当量。
- **教学目标（Pedagogical Purpose）**：用科学史上最具传奇色彩的真实数据与高精度数值实验收束全章，让读者亲眼见证量纲分析与李群标度对称性“四两拨千斤”的非凡洞察力。
