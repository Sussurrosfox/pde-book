# 第 30 章插图与可视化设计清单（chap_30_fig.md）

本文件与正文 [`chap_30.md`](file:///D:/HuaweiMoveData/Users/63254/Desktop/cash/pde/chap_30.md) 中的 8 处插图占位块（`图 30.1` 至 `图 30.8`）严格一一对应，提供供后续科学绘图与数值可视化直接复现的完整几何构图、偏微分方程精确参数、配色层次与标注规范。全清单严格遵守全书全局唯一符号契约（边界单位外法向统一记为 $\boldsymbol{\nu}$，库朗数记为 $\sigma = \frac{c\Delta t}{\Delta x}$，Hodge 星算子记为 $\star$，Hodge 拉普拉斯记为 $\Delta_H = -\Delta_g$）。

## 插图汇总总表

| 图号 | 插图标题 | 对应小节与插入位置 | 图件类型（几何原理图 / 物理机制图 / 数值模拟可视化） | 推荐绘制方式 |
| :--- | :--- | :--- | :--- | :--- |
| **图 30.1** | CFL 数值依赖锥与物理因果特征锥的包络与逃逸几何 | `§30.1.1`（紧接于 **定理 30.1** 之后） | 几何原理图 + 锯齿失稳波形叠加 | HTML5/SVG 矢量绘图 (`./img/fig_30_1.png`) |
| **图 30.2** | 修正偏微分方程的物理面貌：一阶迎风人工粘性抹平 vs 二阶 Lax–Wendroff 色散伪涟漪 | `§30.1.3`（紧接于 **定理 30.2** 及奇偶阶导数洞察之后） | 数值模拟可视化 + 频谱极坐标图 | HTML5/SVG 矢量绘图 (`./img/fig_30_2.png`) |
| **图 30.3** | 相空间辛面积保持与影子哈密顿量流形几何 | `§30.2.3`（紧接于 **定理 30.3** 之后） | 几何原理图 + 动力系统流形投影 | HTML5/SVG 矢量绘图 (`./img/fig_30_3.png`) |
| **图 30.4** | 非线性薛定谔孤子万步长时演化：RK4 能量耗散坍塌 vs 四阶辛分裂格式永久保真 | `§30.2.5`（紧接于 `compare_rk4_vs_yoshida_nls` 代码块之后） | 数值模拟可视化（核心交付物 `sec30_02`） | NumPy FFT + HTML5/SVG (`./img/fig_30_4.png`) |
| **图 30.5** | 离散外微分（DEC）原始单纯网格、Voronoi 外心对偶网格与离散上同调梯子 | `§30.3.3`（紧接于 **定义 30.4** 及几何透视框之后） | 几何原理图 + 代数拓扑交换图 | HTML5/SVG 矢量图 [`./img/fig_30_5.png`](./img/fig_30_5.png) |
| **图 30.6** | 余切拉普拉斯权重公式（Cotangent Formula）的纯初等几何解剖 | `§30.3.3`（紧接于 **定理 30.5** 证明及命题 30.2 之后） | 几何原理图（精确解析圆周角几何） | HTML5/SVG 矢量图 [`./img/fig_30_6.png`](./img/fig_30_6.png) |
| **图 30.7** | Whitney 微分形式有限元复形（FEEC）的自由度几何与切向/法向连续性 | `§30.4.2`（紧接于 **命题 30.3** 之后） | 几何原理图（3D 四面体 + 2D 投影复形） | HTML5/SVG 矢量图 [`./img/fig_30_7.png`](./img/fig_30_7.png) |
| **图 30.8** | L 形电磁谐振腔旋度本征谱对比：连续节点元幽灵伪模灾难 vs Nédélec 棱元拓扑净化 | `§30.4.4`（紧接于 `build_nedelec_and_nodal_l_cavity` 代码块之后） | 数值模拟可视化（核心交付物 `sec30_04`） | HTML5/SVG 数值矢量图 [`./img/fig_30_8.png`](./img/fig_30_8.png) |

---

## 图 30.1：CFL 数值依赖锥与物理因果特征锥的包络与逃逸几何（已生成：`./img/fig_30_1.png`）

- **插入位置（Exact Location）**：[`chap_30.md`](file:///D:/HuaweiMoveData/Users/63254/Desktop/cash/pde/chap_30.md) `§30.1.1` 节，紧接于 **定理 30.1（Courant–Friedrichs–Lewy 因果包络必要条件）** 式 `(30.8)` 下方。
- **视觉构图与子图布局（Composition & Layout）**：
  - 采用高分辨率水平双联对照布局 `(a)` 与 `(b)`，横轴均为空间坐标 $x$，纵轴为时间坐标 $t \ge 0$，背景铺设浅灰细虚线规则网格 $(x_j, t^m)$（展示 $m = 0, 1, 2, 3, 4, 5$ 共 6 层时间步）。
  - **左子图 `(a)` 因果包络稳定区（$\sigma = 0.7 \le 1$）**：顶部中心节点标为红星目标点 $(x_*, t_*)$（位于第 $m=5$ 层）。向过去张开两层锥体：外层为浅蓝绿色半透明填充的离散**数值依赖三角形** $D_{\text{num}}(x_*, t_*)$，内部所有参与递推的网格模板节点用实心深灰圆点逐层向下连接成金字塔网；内层为深宝蓝色实线绘制的两条连续**物理特征线** $x - x_* = \pm c(t - t_*)$，其在底轴 $t=0$ 截出的蓝色粗线段 $D_{\text{phys}}(x_*, t_*)$ 完全被底边灰色粗线段 $D_{\text{num}}(x_*, t_*)$ 包裹在内。顶部小插框画出 $t=t_*$ 时光滑双行波精确重合剖面。
  - **右子图 `(b)` 超光速因果逃逸失稳区（$\sigma = 1.4 > 1$）**：时间步拉大，使得灰色离散数值依赖三角形变窄变陡，深宝蓝色物理特征线穿透灰色斜边飞向两侧！在底轴 $t=0$ 上，位于 $D_{\text{phys}} \setminus D_{\text{num}}$ 的左右两段因果盲区用醒目的琥珀红斜纹高亮，并在右盲区内画一个紧凑高斯初值隆起脉冲，标注“物理信号沿特征线直击 $(x_*, t_*)$，但被离散模板彻底漏检！”。顶部小插框展示 $\sigma = 1.4$ 推进 15 步后产生的波长 $2\Delta x$ 正负交替锯齿爆炸波形。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 控制方程：一维波动方程 $\partial_t^2 u - c^2 \partial_x^2 u = 0$，$c = 1.0$，显式中心蛙跳格式 $u_j^{m+1} = 2(1-\sigma^2)u_j^m + \sigma^2(u_{j+1}^m + u_{j-1}^m) - u_j^{m-1}$。
  - 几何锥参数：取目标时刻 $t_* = 1.0, x_* = 0.0$，时间步数 $m = 5$（$\Delta t = 0.2$）。`(a)` 取 $\Delta x = c\Delta t / 0.7 \approx 0.2857$，故 $D_{\text{phys}} = [-1, 1] \subset D_{\text{num}} = [-1.4285, 1.4285]$；`(b)` 取 $\Delta x = c\Delta t / 1.4 \approx 0.1429$，故 $D_{\text{num}} = [-0.7143, 0.7143] \subsetneq D_{\text{phys}} = [-1, 1]$。
  - 顶部小插框数值波形参数：区间 $x \in [-3, 3]$，高斯初值 $f(x) = \exp(-12 x^2),\ g(x) = 0$，网格数 $N = 120$（$\Delta x = 0.05$），分别以 $\sigma = 0.7$ 与 $\sigma = 1.4$ 推进 $18$ 步展示平滑分裂 vs $(-1)^j$ 奈奎斯特模态失稳。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 坐标轴：横轴 $x$，纵轴 $t$；目标顶点标注 $(x_*, t_*)$；斜线标注 $x \pm ct = \text{const}$（斜率 $\pm 1/c$）与网格极限斜边（斜率 $\pm \Delta t/\Delta x$）；底轴花括号分别标注 $D_{\text{phys}}(x_*, t_*)$、$D_{\text{num}}(x_*, t_*)$ 及盲区 $D_{\text{phys}} \setminus D_{\text{num}}$。
  - 图注（Caption）：**图 30.1 CFL 数值依赖锥与物理因果特征锥的几何博弈。** (a) 当库朗数 $\sigma = \frac{c\Delta t}{\Delta x} = 0.7 \le 1$ 时，离散差分模板张开的数值依赖锥 $D_{\text{num}}$ 严密包络物理光锥 $D_{\text{phys}}$，算法稳定收敛；(b) 当 $\sigma = 1.4 > 1$ 时，物理特征线刺穿数值依赖锥斜边，落入红色因果盲区的初值信息无法传入离散公式，最高频锯齿模态 $\theta = \pi$ 呈指数级雪崩爆炸。
- **教学目标（Pedagogical Purpose）**：让读者一眼看透 CFL 条件绝非枯燥的代数凑不等式，而是洛伦兹光锥因果律在离散时空晶格上的几何投影铁律。

---

## 图 30.2：修正偏微分方程的物理面貌：一阶迎风人工粘性抹平 vs 二阶 Lax–Wendroff 色散伪涟漪（已生成：`./img/fig_30_2.png`）

- **插入位置（Exact Location）**：[`chap_30.md`](file:///D:/HuaweiMoveData/Users/63254/Desktop/cash/pde/chap_30.md) `§30.1.3` 节，紧接于 **定理 30.2（迎风与 Lax–Wendroff 的修正偏微分方程及奇偶阶误差二分律）** 与物理洞察框下方。
- **视觉构图与子图布局（Composition & Layout）**：
  - 左右双面板 `(a)` 与 `(b)`（右侧 `(b)` 可上下分为复平面单位圆图 `(b1)` 与色散群速度曲线 `(b2)`）。
  - **左子图 `(a)` 方波脉冲平流波形对比**：横轴 $x \in [0, 1]$，纵轴 $u(x, T)$（范围 $[-0.25, 1.30]$）。黑色粗虚线绘制精确平移矩形方波；钴蓝色实线加圆点绘制**一阶迎风格式**解（直角台阶被二阶扩散项柔化抹平为 S 形高斯误差函数过渡带，严格单调无过冲）；绯红色实线加三角点绘制**二阶 Lax–Wendroff 格式**解（前缘陡峭度显著优于迎风格式，但在每个跳变台阶的**左侧后方**拖出一长串剧烈上下震荡的 Gibbs 型伪色散波包，峰值过冲达 $1.18$、下冲达 $-0.18$！），并用水平箭头标出波传播方向 $c > 0$ 与“高频慢波滞后尾迹区”。
  - **右子图 `(b1)` 复平面放大因子轨迹**：绘制灰色虚线单位圆 $|z| = 1$（实轴 $\operatorname{Re} G$，虚轴 $\operatorname{Im} G$），钴蓝色圆轨迹 $G_{\text{up}}(\theta)$ 大幅内凹远离单位圆（强振幅耗散），绯红色扁心形轨迹 $G_{\text{LW}}(\theta)$ 在中低频紧贴单位圆内壁（极弱四阶耗散）。
  - **右子图 `(b2)` 归一化数值群速度谱**：横轴无量纲波数 $\theta = \xi\Delta x \in [0, \pi]$，纵轴 $v_g(\theta)/c$，水平基准线 $1.0$ 为精确无色散波速，绯红色曲线展示 Lax–Wendroff 群速度随 $\theta$ 增大急剧跌破 $1$ 甚至变为负值（高频能量反向倒流！）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 控制方程：周期域 $[0, 1)$ 上一维线性平流 $\partial_t u + c\partial_x u = 0$，$c = 1.0$。
  - 空间网格与时间参数：$N = 200$（$\Delta x = 0.005$），固定库朗数 $\sigma = 0.6$（$\Delta t = 0.003$），演化时间 $T = 0.45$（精确推进 $150$ 步）。
  - 初值函数：间断方波脉冲
    $$u(x, 0) = \begin{cases} 1, & 0.15 \le x \le 0.40, \\ 0, & \text{其他}, \end{cases}$$
    在 $T = 0.45$ 时精确解平移至区间 $[0.60, 0.85]$。
  - 精确放大因子曲线参数：$\sigma = 0.6$，$\theta \in [-\pi, \pi]$ 均匀采样 $400$ 点，$G_{\text{up}}(\theta) = 1 - \sigma(1 - e^{-i\theta})$，$G_{\text{LW}}(\theta) = 1 - 2\sigma^2\sin^2(\theta/2) - i\sigma\sin\theta$；修正方程渐近群速度 $v_g(\theta)/c = 1 - \frac{1}{2}(1-\sigma^2)\theta^2$ 与精确离散相速度导数同图对比。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 图内公式标注：迎风曲线旁标注 $+\frac{1}{2}c\Delta x(1-\sigma)\partial_x^2 v$（人工粘性耗散）；Lax–Wendroff 涟漪区旁标注 $+\frac{1}{6}c(\Delta x)^2(1-\sigma^2)\partial_x^3 v$（KdV 色散滞后）。
  - 图注（Caption）：**图 30.2 修正偏微分方程揭示的耗散抹平与色散伪涟漪二分律（$\sigma = 0.6,\ T = 0.45$）。** (a) 一阶迎风格式等效于附加二阶人工热扩散，单调抹平间断尖角；二阶 Lax–Wendroff 格式消除了二阶粘性却残留三阶线性化 KdV 色散项，令高频分量群速度变慢滞后于主锋面后方形成伪振荡尾迹；(b) 复平面冯·诺依曼放大因子 $G(\theta)$ 轨迹与相对群速度 $v_g(\theta)/c$ 谱曲线。
- **教学目标（Pedagogical Purpose）**：将抽象的局部截断误差奇偶阶导数转化为肉眼可辨的“热扩散圆角 vs 水波色散涟漪”物理图像，并自然引出 Godunov 阶数壁垒。

---

## 图 30.3：相空间辛面积保持与影子哈密顿量流形几何（已生成：`./img/fig_30_3.png`）

- **插入位置（Exact Location）**：[`chap_30.md`](file:///D:/HuaweiMoveData/Users/63254/Desktop/cash/pde/chap_30.md) `§30.2.3` 节，紧接于 **定理 30.3（辛积分器的影子哈密顿量与指数长时能量守恒定理）** 延伸注记下方。
- **视觉构图与子图布局（Composition & Layout）**：
  - 左右双联精细几何机制图 `(a)` 与 `(b)`。
  - **左子图 `(a)` 二维非线性单摆相平面 $(q, p)$ 轨道与面积保持实验**：背景绘制灰色细线单摆真实哈密顿等能线族（含闭合摆动眼形曲线与过鞍点 $(\pm\pi, 0)$ 的异宿分界线 Separatrix）。叠加三条单条轨道对比：橙色虚线为**显式欧拉**（迅速向外螺旋冲破分界线进入旋转区）、青灰色点划线为**隐式欧拉**（向内螺旋坠入势阱中心 $(0,0)$）、深绿色实心点列为 **Störmer–Verlet 辛格式**（稳稳闭合成一条光滑卵形环！）。同时在相平面右上方放置一个带网格纹理的圆形初始相空间小团块 $D_0$（可绘成经典 Arnold 猫轮廓），展示经 Störmer–Verlet 演化 $t = 2, 4, 6$ 后虽然沿非线性剪切流拉长弯折成新月细带 $\Psi_\tau^m(D_0)$，但内部标注有向辛面积 $\iint_{\Psi_\tau^m(D_0)} dp\wedge dq \equiv \iint_{D_0} dp\wedge dq$ 分毫不差！
  - **右子图 `(b)` 三维能量曲面空间 $(q, p, E)$ 中的原哈密顿面与影子哈密顿面嵌套图**：绘制半透明海蓝色碗状曲面代表原哈密顿等能面切片/图形 $z = H(q,p)$ 上的水平截线 $H(q,p) = E_0$，叠加半透明琥珀金色微倾扭转碗面代表**影子哈密顿量** $\tilde{H}_\tau(q,p) = \tilde{E}_0$。在三维及底面投影上画出深绿色离散数值轨迹点列 $\{z^m\}$：**每一个离散点都分毫不差嵌在金色影子等能曲面的同一水平高度上**，因而相对于海蓝色原等能面仅发生幅度为 $O(\tau^p)$ 的周期性上下穿越（“能量微幅呼吸”），绝不可能像红色非辛耗散螺旋那样一路向碗底滑落。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - `(a)` 单摆哈密顿模型：$H(q,p) = \frac{1}{2}p^2 + (1 - \cos q)$，$q \in [-\pi, 1.4\pi],\ p \in [-2.5, 2.5]$。单轨道初值 $(q^0, p^0) = (0.0, 1.6)$（大振幅非线性摆动，$E_0 = 1.28 < 2$），步长 $\tau = 0.25$，推进 $80$ 步对比显式欧拉、隐式欧拉与 Störmer–Verlet。相团块保面积演示：以 $(1.2, 0.8)$ 为圆心、半径 $0.32$ 的圆盘边界取 $200$ 个采样点，用 $\tau = 0.2$ 的 Störmer–Verlet 同步推进 $m = 0, 8, 16$ 步并用格林公式数值校验多边形有向面积恒等于 $\pi \times 0.32^2 \approx 0.32170$。
  - `(b)` 影子哈密顿精确可视化模型：采用带三次非谐微扰的 Henon–Heiles / 非线性振子 $H(q,p) = \frac{1}{2}(p^2 + q^2) + \frac{1}{4}q^4$ 或直接绘制练习 30.3 + 二阶 BCH 影子曲面 $\tilde{H}_\tau(q,p) = H(q,p) + \tau^2\big(\frac{1}{12}(\nabla_q V \cdot \nabla_q V) - \frac{1}{24}p^\top D^2 V(q) p\big)$（取 $\tau = 0.45$ 适度放大视觉间距以便肉眼清晰分辨两个曲面的 $O(\tau^2)$ 交错夹角！）。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - `(a)` 横轴 $q$，纵轴 $p$；标注 $\det D\Psi_{\text{EE}} > 1$（面积膨胀）、$\det D\Psi_{\text{IE}} < 1$（面积坍缩）、$\Psi_\tau^* \omega = \omega$（辛面积严格守恒）。
  - `(b)` 标注蓝色等值环 $H(q,p) = E_0$、金色影子等值环 $\tilde{H}_\tau(q,p) = \tilde{E}_0$、双箭头间距 $O(\tau^p)$。
  - 图注（Caption）：**图 30.3 辛几何积分器的相空间保面积机制与影子哈密顿量后向误差图景。** (a) 单摆相空间中显式/隐式欧拉破坏辛结构导致螺旋发散或坍缩，而 Störmer–Verlet 严格保持辛 2-形式 $\omega = dp\wedge dq$，相体积元仅发生等面积剪切形变；(b) 后向误差分析揭示离散辛轨道指数级精确地栖息在 $O(\tau^p)$ 邻近的影子哈密顿等能面 $\tilde{H}_\tau = \tilde{E}_0$ 上，从而锁死原能量误差绝不长期漂移。
- **教学目标（Pedagogical Purpose）**：彻底化解“为什么辛算法不精确守恒原能量却能万年不偏”的核心认知困惑，建立李群流形几何直觉。

---

## 图 30.4：非线性薛定谔孤子万步长时演化：RK4 能量耗散坍塌 vs 四阶辛分裂格式永久保真（已生成：`./img/fig_30_4.png`）

- **插入位置（Exact Location）**：[`chap_30.md`](file:///D:/HuaweiMoveData/Users/63254/Desktop/cash/pde/chap_30.md) `§30.2.5` 节（计算实验室），紧接于 Python 函数 `compare_rk4_vs_yoshida_nls` 代码块及结果评述段落下方（对应全书大纲核心计算交付物 `sec30_02_symplectic_vs_rk4_wave_soliton.py`）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 上下或左右双联高精度定量实验图 `(a)` 与 `(b)`。
  - **子图 `(a)` 历经十万步（$T = 1000$）后的运动亮孤子空间模长包络对比**：横轴 $x \in [-16, 16]$，纵轴波包振幅 $|u(x, T)| \in [0, 1.15]$。浅灰色细点线标出 $t=0$ 初始孤子位置；黑色粗虚线绘制 $T = 1000$ 时的精确解析孤子解（绕周期盒巡游多圈后回到对应精确相位位置，峰值严格为 $\eta = 1.0$）；砖红色实线绘制**四阶显式 RK4** 数值解——峰值肉眼可见坍塌跌落、波包底座展宽变胖且中心位置明显滞后偏移；翠绿色圆点加实线绘制**四阶 Yoshida 辛谱分裂**数值解——与黑色精确包络逐点严丝合缝重叠！右上角内嵌局部放大镜窗口聚焦孤子波峰顶冠 $x \in [x_{\text{peak}}-1.5, x_{\text{peak}}+1.5]$。
  - **子图 `(b)` 半对数（Semilog-y）长时哈密顿能量与质量相对误差演化史**：横轴物理时间 $t \in [0, 1000]$（上方副横轴标出时间步数 $0 \to 10^5$ 步），纵轴对数刻度 $10^{-15} \sim 10^{-1}$ 表示相对能量误差 $|H(t) - H(0)| / |H(0)|$。砖红色曲线（RK4）从初始 $10^{-9}$ 附近一路单调持续攀升至 $10^{-3}\text{–}10^{-2}$ 量级且毫无停止迹象（旁附砖红色细虚线展示 RK4 同样单调泄漏的 $L^2$ 质量误差）；翠绿色曲线（四阶辛分裂）从第 1 步到第 $100,000$ 步始终水平锁死在 $10^{-10}\text{–}10^{-9}$ 极窄带内微幅振荡，同时深青色底线展示辛分裂的 $L^2$ 质量误差恒定躺在 $10^{-14}$ 浮点机器精度地板上！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 严格采用正文 `§30.2.5` 代码块中的精确参数（零隐藏调参，直接运行即可复现）：
    - 方程：周期区间 $[-16, 16)$（$L = 32.0$）上一维聚焦立方 NLS 方程 $i\partial_t u + \partial_x^2 u + 2|u|^2 u = 0$。
    - 离散规模：傅里叶模态数 $N = 128$（$\Delta x = 0.25$），时间步长 $\tau = \Delta t = 0.01$（最高波数 $k_{\max} = 4\pi$，$k_{\max}^2 \Delta t \approx 1.579 < 2\sqrt{2}$，保证 RK4 严格满足线性稳定条件！），总步数 $n_{\text{steps}} = 100,000$，终态时间 $T = 1000.0$。
    - 精确孤立子解析解与初值：$\eta = 1.0,\ v = 0.5$，周期延拓真解为
      $$u_{\text{exact}}(x, t) = \eta \operatorname{sech}\big(\eta\,\operatorname{wrap}(x - v t, L)\big) \exp\left(i\left[\frac{v}{2}x + \left(\eta^2 - \frac{v^2}{4}\right)t\right]\right)$$
      其中 $\operatorname{wrap}(z, L) = ((z + L/2) \bmod L) - L/2$。在 $T = 1000$ 时，$v T = 500 = 15 \times 32 + 20 \equiv -12 \pmod{32}$，真解波峰精确位于 $x_* = -12.0$！
    - 四阶 Yoshida 权重：$w_1 = (2 - 2^{1/3})^{-1},\ w_0 = 1 - 2w_1$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - `(a)` 横轴 $x$，纵轴 $|u(x, T)|$；图例：`Exact Soliton`、`4th-Order Yoshida Symplectic Splitting`、`4th-Order Explicit RK4`。
  - `(b)` 横轴 $t$（顶部轴 `Time Steps` $\times 10^4$），纵轴 `Relative Error` $|\mathcal{H}(t)-\mathcal{H}_0|/|\mathcal{H}_0|$；标注 `Secular Energy Drift (RK4)` 与 `Bounded Shadow-Hamiltonian Oscillation (Symplectic)`。
  - 图注（Caption）：**图 30.4 一维聚焦立方非线性薛定谔运动亮孤子十万步（$T=1000$）长时积分对决。** 尽管两种算法同具四阶时间精度且均工作在线性稳定域内：(a) 显式 RK4 因违背无穷维辛结构产生持续高频数值耗散，导致孤子矮化展宽与相位滞后，而四阶 Yoshida 辛谱分裂完美保持孤子形态与波峰位置；(b) RK4 的能量误差呈长期单调累积漂移，辛分裂格式的能量误差则在 $10^{-10}$ 窄带内永久平稳呼吸，$L^2$ 质量误差精确至 $10^{-14}$ 机器零。
- **教学目标（Pedagogical Purpose）**：用实打实的十万步 PDE 孤立子数值实验震撼打破“阶数相同则效果差不多”的迷思，验证保辛与保幺正分裂在长时波动与量子模拟中的压倒性优势。

---

## 图 30.5：离散外微分（DEC）原始单纯网格、Voronoi 外心对偶网格与离散上同调梯子（[`./img/fig_30_5.png`](./img/fig_30_5.png)）

- **插入位置（Exact Location）**：[`chap_30.md`](file:///D:/HuaweiMoveData/Users/63254/Desktop/cash/pde/chap_30.md) `§30.3.3` 节，紧接于 **定义 30.4（外心 Voronoi 对偶网格与对角离散 Hodge 星算子 $\star_k$）** 与几何透视框下方。
- **视觉构图与子图布局（Composition & Layout）**：
  - 左右分栏复合图 `(a)`（占宽 $58\%$）与 `(b)`（占宽 $42\%$）。
  - **左子图 `(a)` 原始—对偶正交嵌套几何图**：绘制由约 $12\text{–}15$ 个良心锐角三角形拼接而成的非结构平面/微曲 Delaunay 网格片 $\mathcal{K}$（深灰蓝色粗实线）。
    - 高亮中心顶点 $v_i$（红色实心圆点，标注 0-上链电势 $\phi_i$），环绕 $v_i$ 的 6 个相邻三角形的**外接圆心** $c_1, c_2, \dots, c_6$ 用琥珀金色菱形点标出，顺次连接这 6 个外心形成半透明暖金色填充的 **Voronoi 对偶 2-胞腔 $\star v_i$**！
    - 高亮从 $v_i$ 出发的一条有向原始棱边 $e_{ij} = [v_i, v_j]$（翠绿色粗箭头，标注 1-上链环量 $E_{ij} = \int_{e_{ij}}\mathbf{E}\cdot d\mathbf{l}$），同时用洋红色粗虚线箭头画出连接两侧外心 $c_+, c_-$ 的**对偶 1-胞腔 $\star e_{ij}$**，并在两者交点（$e_{ij}$ 中点）处画上醒目的**直角垂直符号** $\perp$！
    - 高亮其中一个三角形面片 $f_{ijk}$（浅天蓝色着色加逆时针环向箭头，标注 2-上链通量 $B_{ijk}$ 及其内部对偶 0-胞腔外心 $\star f_{ijk}$）。
  - **右子图 `(b)` DEC 上链—对偶上链交换阶梯图（De Rham–Hodge Ladder）**：
    - 上排（原始网格上链）：$C^0(\mathcal{K}) \xrightarrow{\;d_0 \in \{-1,0,+1\}\;} C^1(\mathcal{K}) \xrightarrow{\;d_1 \in \{-1,0,+1\}\;} C^2(\mathcal{K})$，上方弯曲虚线箭头跨两步标注**机器精度恒等式 $d_1 d_0 \equiv 0$**（无任何几何参数）。
    - 下排（Voronoi 对偶上链）：$C^2(\star\mathcal{K}) \xleftarrow{\;d_0^\top\;} C^1(\star\mathcal{K}) \xleftarrow{\;-d_1^\top\;} C^0(\star\mathcal{K})$。
    - 竖直双向桥接箭头：左列 $\star_0 = \operatorname{diag}(|\star v_i|)$，中列 $\star_1 = \operatorname{diag}(|\star e_{ij}|/|e_{ij}|)$，右列 $\star_2 = \operatorname{diag}(1/|f_{ijk}|)$，用浅橙色底框圈出竖直层标注“全部度量、边长、曲率与介质误差严格隔离于对角矩阵 $\star_k$！”。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 精确中心星形测试顶点集（确保 100% 锐角三角形，所有外心严格落在各自三角形内部，视觉极其舒展）：
    中心点 $v_0 = (0.0, 0.0)$，外环 6 顶点极坐标微扰生成：
    $v_1 = (1.05, 0.05)$，$v_2 = (0.52, 0.94)$，$v_3 = (-0.55, 0.88)$，$v_4 = (-1.08, -0.04)$，$v_5 = (-0.48, -0.92)$，$v_6 = (0.56, -0.89)$，外加外围一圈辅助顶点经 `scipy.spatial.Delaunay` 剖分。
  - 每个三角形 $[p_a, p_b, p_c]$ 的精确外心解析公式：令 $a = p_a - p_c,\ b = p_b - p_c$，则
    $$c_T = p_c + \frac{\|a\|^2 b^\perp - \|b\|^2 a^\perp}{2(a_x b_y - a_y b_x)}, \qquad (v_x, v_y)^\perp := (-v_y, v_x)$$
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 几何图元符号：$v_i, v_j$，$e_{ij}$ 与 $\star e_{ij}$，$f_{ijk}$ 与外心 $c_+ = \star f_{ijk}$，对偶控制体 $\star v_i$；矩阵算子 $d_0, d_1, d_0^\top, \star_0, \star_1, \star_2$。
  - 图注（Caption）：**图 30.5 离散外微分（DEC）的原始—Voronoi 外心对偶网格几何与拓扑—度量分离阶梯。** (a) 标量势 $\phi_i$、线积分环量 $E_{ij}$ 与面通量 $B_{ijk}$ 分别驻留于原始顶点、有向棱边与三角面片，外心连线 $\star e_{ij}$ 天然垂直于原始边 $e_{ij}$ 并围成 Voronoi 控制体 $\star v_i$；(b) 纯整数拓扑关联矩阵 $d_k$ 实现机器零误差 $d_{k+1}d_k \equiv 0$，黎曼度量信息被完全隔离在对角 Hodge 星矩阵 $\star_k$ 上。
- **教学目标（Pedagogical Purpose）**：具象展现第 1 章微分形式几何如何零损落地为计算机数据结构，阐明为何 DEC 无需坐标偏导数就能自动守护全部积分守恒律。

---

## 图 30.6：余切拉普拉斯权重公式（Cotangent Formula）的纯初等几何解剖（[`./img/fig_30_6.png`](./img/fig_30_6.png)）

- **插入位置（Exact Location）**：[`chap_30.md`](file:///D:/HuaweiMoveData/Users/63254/Desktop/cash/pde/chap_30.md) `§30.3.3` 节，紧接于 **定理 30.5（DEC 离散拉普拉斯算子的余切权重恒等式）** 证明与 **命题 30.2** 下方。
- **视觉构图与子图布局（Composition & Layout）**：
  - 左右双联初等几何精确图解 `(a)`（主图，占宽 $65\%$）与 `(b)`（对比反例图，占宽 $35\%$）。
  - **左子图 `(a)` Delaunay 良心对偶构型（$\alpha_{ij} + \beta_{ij} < \pi,\ w_{ij} > 0$）**：
    - 竖直放置公共内部有向边 $e_{ij} = [v_i, v_j]$（深绿粗实线，底端 $v_i$、顶端 $v_j$，中点 $m_{ij}$），左侧拼接锐角三角形 $T_+ = \triangle v_i v_j v_k$，右侧拼接锐角三角形 $T_- = \triangle v_j v_i v_l$。
    - 分别用浅蓝与浅紫细点线画出 $T_+$ 的外接圆（圆心 $c_+$，半径 $R_+$）和 $T_-$ 的外接圆（圆心 $c_-$，半径 $R_-$）——直观可见右顶点 $v_l$ 严格落在左外接圆**外部**（空外接圆性质！）。
    - 在左顶点 $v_k$ 处用蓝色圆弧标出对角 $\alpha_{ij}$，同时连接等腰半径 $c_+ v_i, c_+ v_j$ 与水平垂线 $c_+ m_{ij}$，在直角三角形 $\triangle v_i m_{ij} c_+$ 中用同色蓝色圆弧标出半圆心角 $\angle v_i c_+ m_{ij} = \alpha_{ij}$！标注竖直半弦长 $\frac{1}{2}|e_{ij}|$ 与水平垂距段 $h_+ = \frac{1}{2}|e_{ij}|\cot\alpha_{ij}$。
    - 右侧对称用紫色圆弧标出对角 $\beta_{ij}$ 与半圆心角 $\angle v_i c_- m_{ij} = \beta_{ij}$，标注水平垂距段 $h_- = \frac{1}{2}|e_{ij}|\cot\beta_{ij}$。下方大花括号合并总对偶边长 $|\star e_{ij}| = h_+ + h_- = \frac{1}{2}|e_{ij}|(\cot\alpha_{ij} + \cot\beta_{ij})$。
  - **右子图 `(b)` 非 Delaunay 扁钝翻转退化（$\alpha_{ij} + \beta_{ij} > \pi,\ w_{ij} < 0$）**：
    - 将左右顶点 $v_k, v_l$ 向中间挤压成两个大钝角（如 $\alpha_{ij} = \beta_{ij} = 115^\circ$），此时 $v_l$ 侵入 $T_+$ 外接圆内部！左外心 $c_+$ 越过 $e_{ij}$ 跑到右侧，右外心 $c_-$ 越过 $e_{ij}$ 跑到左侧，对偶线段反向交叉产生负权重 $w_{ij} < 0$，标注“违背 Delaunay 条件 $\implies$ 负边权破坏离散极值原理！（执行一次边翻转 Edge Flip 即可修复）”。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - `(a)` 精确平面顶点坐标：$v_i = (0, -1),\ v_j = (0, 1)$（故 $|e_{ij}| = 2$，中点 $m_{ij} = (0,0)$）；取左顶点 $v_k = (-1.5, 0.2)$，右顶点 $v_l = (1.8, -0.3)$。由此精确算出 $\alpha_{ij} = \arccos\frac{(v_i-v_k)\cdot(v_j-v_k)}{|v_i-v_k||v_j-v_k|} \approx 64.65^\circ$，$\beta_{ij} \approx 55.49^\circ$，$\alpha_{ij}+\beta_{ij} \approx 120.14^\circ < 180^\circ$；左外心 $c_+ = (-h_+, 0) \approx (-0.4737, 0)$，右外心 $c_- = (+h_-, 0) \approx (+0.6875, 0)$。
  - `(b)` 翻转钝角精确坐标：仍取 $v_i = (0, -1),\ v_j = (0, 1)$，令 $v_k = (-0.45, 0.0),\ v_l = (0.45, 0.0)$，则 $\alpha_{ij} = \beta_{ij} = 2\arctan(1/0.45) \approx 131.55^\circ$，$\alpha_{ij}+\beta_{ij} \approx 263.1^\circ > 180^\circ$，$h_+ = h_- = \cot(131.55^\circ) \approx -0.886 < 0$！
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注顶点 $v_i, v_j, v_k, v_l$、中点 $m_{ij}$、外心 $c_+, c_-$、圆周角=半圆心角 $\alpha_{ij}, \beta_{ij}$、核心恒等式 $(\star_1)_{ee} = \frac{|\star e_{ij}|}{|e_{ij}|} = \frac{1}{2}(\cot\alpha_{ij} + \cot\beta_{ij})$。
  - 图注（Caption）：**图 30.6 余切拉普拉斯权重公式与 Delaunay 空外接圆判据的初等几何证明。** (a) 利用同弧圆周角等于圆心角之半，外心到公共边中点 $m_{ij}$ 的垂距精确等于 $\frac{1}{2}|e_{ij}|\cot\alpha_{ij}$ 与 $\frac{1}{2}|e_{ij}|\cot\beta_{ij}$，相加除以 $|e_{ij}|$ 瞬间导出余切公式；(b) 当对角之和 $\alpha_{ij}+\beta_{ij} > \pi$ 违背 Delaunay 空外接圆条件时，两侧外心反向越界交错，引发负边权与非物理极值振荡。
- **教学目标（Pedagogical Purpose）**：用一幅无需任何微积分、中学生都能一眼看懂的圆周角几何图，彻底揭开现代几何处理与有限元分析中最核心算子——余切拉普拉斯算子的神秘面纱。

---

## 图 30.7：Whitney 微分形式有限元复形（FEEC）的自由度几何与切向/法向连续性（[`./img/fig_30_7.png`](./img/fig_30_7.png)）

- **插入位置（Exact Location）**：[`chap_30.md`](file:///D:/HuaweiMoveData/Users/63254/Desktop/cash/pde/chap_30.md) `§30.4.2` 节，紧接于 **命题 30.3（Whitney 元的三大神迹）** 式 `(30.55)` 下方。
- **视觉构图与子图布局（Composition & Layout）**：
  - 横向四列全景架构图，按微分形式阶数 $k = 0, 1, 2, 3$ 从左至右整齐排列，分三层视觉带：
    1. **顶层（精确 Hilbert de Rham 复形与通勤投影带）**：画出 $H^1(\Omega) \xrightarrow{\;\operatorname{grad}\;} H(\operatorname{curl};\Omega) \xrightarrow{\;\operatorname{curl}\;} H(\operatorname{div};\Omega) \xrightarrow{\;\operatorname{div}\;} L^2(\Omega)$ 与离散子复形 $P_1 \to \mathcal{ND}_1 \to \mathcal{RT}_0 \to P_0$ 及向下的有界上链投影箭头 $\Pi_h^0, \Pi_h^1, \Pi_h^2, \Pi_h^3$。
    2. **中层（三维四面体 $T$ 上的 Whitney 自由度球棍立体图）**：四个全等半透明四面体：
       - 第 1 列（$k=0,\ P_1$）：4 个顶点上画鲜红色实心球（4 个点值自由度 $u(v_i)$）；
       - 第 2 列（$k=1,\ \mathcal{ND}_1$）：6 条棱边中点画翠绿色切向双环箭头（6 个棱边线积分自由度 $\int_{e_{ij}}\mathbf{E}\cdot d\mathbf{l}$）；
       - 第 3 列（$k=2,\ \mathcal{RT}_0$）：4 个三角面重心画宝蓝色向外穿出法向粗箭头 $\boldsymbol{\nu}_f$（4 个面通量自由度 $\iint_f \mathbf{B}\cdot\boldsymbol{\nu}_f\,dS$）；
       - 第 4 列（$k=3,\ P_0$）：四面体内部核心画紫罗兰色发光体块（1 个体密度积分自由度 $\iiint_T \rho\,dx$）。
    3. **底层（二维共享公共边 $F$ 的双三角形拼接跨界面连续性放大切片）**：
       - $k=0$：跨边标量高度曲面光滑折接无断层（$[u]_F = 0$）；
       - $k=1$（重点高亮！）：公共边 $F$ 两侧画出电场矢量分解——平行于公共边的绿色**切向分量箭头长度方向严格相等**（$[\mathbf{E}\times\boldsymbol{\nu}_F]_F = \mathbf{0}$），而垂直于公共边的灰色虚线**法向分量一长一短发生合法跳跃**；
       - $k=2$（重点高亮！）：公共边 $F$ 两侧磁场/通量矢量——垂直穿出公共边的蓝色**法向分量严格相等连续**（$[\mathbf{B}\cdot\boldsymbol{\nu}_F]_F = 0$），而切向分量自由错动滑移；
       - $k=3$：两侧分片常数台地高低错落完全独立无连续约束。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 正四面体标准绘图顶点：$v_0 = (0, 0, 0),\ v_1 = (1, 0, 0),\ v_2 = (0.5, \frac{\sqrt{3}}{2}, 0),\ v_3 = (0.5, \frac{\sqrt{3}}{6}, \sqrt{\frac{2}{3}})$，仰角 `elev=22`, 方位角 `azim=-52` 正交投影。
  - 底层双三角形跨边矢量场精确采样：左单元 $T_L = [(-1,0), (0,-0.8), (0,0.8)]$，右单元 $T_R = [(1,0), (0,-0.8), (0,0.8)]$，公共竖直边 $F = \{0\}\times[-0.8, 0.8]$（单位法向 $\boldsymbol{\nu}_F = (1,0)^\top$）：
    - 对 $k=1$ Nédélec 基函数叠加展示：左场 $\mathbf{E}_L = (0.3, 1.0)^\top$，右场 $\mathbf{E}_R = (1.1, 1.0)^\top$（切向 $E_y \equiv 1.0$ 连续，法向 $E_x$ 跳变 $0.3 \to 1.1$）；
    - 对 $k=2$ Raviart–Thomas 展示：左场 $\mathbf{B}_L = (1.0, -0.4)^\top$，右场 $\mathbf{B}_R = (1.0, +0.7)^\top$（法向 $B_x \equiv 1.0$ 连续，切向 $B_y$ 滑移 $-0.4 \to +0.7$）。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 空间与单元名：$\mathcal{P}_1^-\Lambda^0 = P_1 \subset H^1$，$\mathcal{P}_1^-\Lambda^1 = \mathcal{ND}_1 \subset H(\operatorname{curl})$，$\mathcal{P}_1^-\Lambda^2 = \mathcal{RT}_0 \subset H(\operatorname{div})$，$\mathcal{P}_1^-\Lambda^3 = P_0 \subset L^2$；跨面跳跃记号 $[u]_F = 0,\ [\mathbf{E}\times\boldsymbol{\nu}_F]_F = \mathbf{0},\ [\mathbf{B}\cdot\boldsymbol{\nu}_F]_F = 0$。
  - 图注（Caption）：**图 30.7 有限元外微分（FEEC）中的 Whitney 微分形式有限元族 $\mathcal{P}_1^-\Lambda^k(\mathcal{T}_h)$。** 从 $k=0$ 到 $k=3$，自由度载体由顶点依次升维至有向棱边、三角面与四面体胞腔，跨单元界面连续性则由点值全连续精准降阶为切向连续（Nédélec 棱元）、法向连续（Raviart–Thomas 面元）直至完全间断，通过通勤投影 $\Pi_h^k$ 严格复刻连续 de Rham 上同调。
- **教学目标（Pedagogical Purpose）**：一张图彻底打通 Lagrange、Nédélec、Raviart–Thomas 与间断有限元四大门派，让学生深刻理解“物理量该连续什么分量，完全由外微分算子 $d^k$ 的分布跳跃法则说了算”。

---

## 图 30.8：L 形电磁谐振腔旋度本征谱对比：连续节点元幽灵伪模灾难 vs Nédélec 棱元拓扑净化（[`./img/fig_30_8.png`](./img/fig_30_8.png)）

- **插入位置（Exact Location）**：[`chap_30.md`](file:///D:/HuaweiMoveData/Users/63254/Desktop/cash/pde/chap_30.md) `§30.4.4` 节（计算实验室），紧接于 Python 函数 `build_nedelec_and_nodal_l_cavity` 代码块及对比结论下方（对应全书大纲核心计算交付物 `sec30_04_feec_maxwell_cavity_eigenmodes.py`）。
- **视觉构图与子图布局（Composition & Layout）**：
  - 上一宽幅谱图 `(a)` + 下左右双联模态流场图 `(b)` 与 `(c)` 的三子图出版级构图。
  - **顶幅子图 `(a)` 旋度本征谱 $\omega_h^2 \in [-0.5, 16.0]$ 精准对齐检验图**：
    - 背景用 5 条贯穿上下的灰黑色点划竖线标出 L 形腔精确解析基准正特征值：$\omega_1^2 = 1.47562,\ \omega_2^2 = 3.53403,\ \omega_3^2 = \omega_4^2 = \pi^2 = 9.86960$（二重简并！），$\omega_5^2 = 11.38948,\ \omega_6^2 = 12.5726$，并在 $\omega^2 = 0$ 处画一条淡蓝色零频静电能级竖线。
    - 上轨道（标注 `Continuous Nodal FEM (P1)^2 — Spurious Pollution & Missing Fundamental`）：用绯红色叉号 `×` 绘制连续节点向量元算出的全部落在 $[0, 16]$ 内的离散特征值——可见 $\omega^2 = 0$ 处几乎没有特征值，而在 $(0.3, 15.5)$ 整个区间内密密麻麻挤满了二十余个完全不贴合基准竖线的**红色幽灵伪模**，且最左侧真实奇异基模 $\omega_1^2 = 1.47562$ 处被错误偏移/缺失！
    - 下轨道（标注 `FEEC Nédélec Edge Element ND_1 — Exact Cohomology`）：在 $\omega_h^2 = 0.000$（实测 $< 10^{-14}$）处画一个实心宝蓝色圆盘并标注简并重数 `× N_int_verts (Exact Gradient Kernel)`，而在正频段用翠绿色实心圆圈 `●` 绘制正特征值——**每一个绿色圆点都像靶心命中一样分毫不差骑在黑色解析基准竖线上**（二重简并处叠画双点），区间空白处干干净净无一颗杂质！
  - **左下子图 `(b)` $(P_1)^2$ 节点元典型非物理幽灵伪模态（如某伪本征值 $\omega_h^2 \approx 2.61$）**：在 L 形腔体网格上绘制伪本征电场强度 $|\mathbf{E}_h|$ 热力图（暗紫至亮橙 `magma`/`inferno` 色表）叠加白色归一化电场流线箭头——画面呈现沿网格内部节点胡乱打转、尺度与网格大小相当的蜂窝状寄生微涡旋，且在内凹尖角 $(0,0)$ 处颜色漆黑（场强被节点边界条件强行锁死为 $\mathbf{0}$！）。
  - **右下子图 `(c)` Nédélec 棱元 $\mathcal{ND}_1$ 捕获的真实第一阶电磁谐振基模（$\omega_{h,1}^2 \approx 1.4748 \to 1.47562$）**：同色表绘制真实基模场强 $|\mathbf{E}_h|$ 与白色电场流线——平滑大尺度电力线从下翼腔室优雅绕过内凹拐角 $(0,0)$ 汇入右上翼腔室，而在内凹尖角顶点 $(0,0)$ 处绽放出耀眼的亮金白色强场光斑（完美重现 $r^{-1/3}$ 避雷针奇异场集中效应！），同时在腔体边界标注单位外法向 $\boldsymbol{\nu}$ 与理想导体切向零条件 $\mathbf{E}\times\boldsymbol{\nu} = \mathbf{0}$。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 几何区域：标准三象限非凸 L 形腔 $\Omega = (-1, 1)^2 \setminus ([0, 1] \times [-1, 0])$（由 $[-1,0]\times[-1,0]$、$[-1,0]\times[0,1]$、$[0,1]\times[0,1]$ 三个单位正方形并成，内凹拐角位于原点 $(0,0)$，内角 $\Theta = \frac{3\pi}{2}$）。
  - 网格生成精确参数（可复现伪模的关键细节！）：将每个单位正方形剖分为 $m \times m$（推荐 $m = 12$，共 $3 \times 12^2 = 432$ 个小方格，$864$ 个三角形，$N_v = 481$ 个顶点，$N_{\text{int\_verts}} = 385$ 个内部顶点），固定随机种子 `np.random.seed(42)` 对所有**严格内部节点**施加幅度 $\delta = 0.18 h$（$h = 1/12$）的均匀随机坐标微扰后再沿对角线剖分为逆时针三角形（破坏特殊对称网格偶然消去，使 $(P_1)^2$ 的一般非结构网格伪模病灶彻底暴露！）。
  - 边界指标集提取：
    - `bdry_edges`：位于 $\partial\Omega$ 上的全部 $8 m = 96$ 条边界棱边（Nédélec 元直接消去这 96 个边界棱边自由度）；
    - `bdry_x_verts`：位于所有水平壁（$y = -1,\ y = 1$，以及凹口水平壁 $y = 0, x \in [0, 1]$）上的顶点索引（令 $E_x = 0$）；
    - `bdry_y_verts`：位于所有竖直壁（$x = -1,\ x = 1$，以及凹口竖直壁 $x = 0, y \in [-1, 0]$）上的顶点索引（令 $E_y = 0$；注意凹角点 $(0,0)$ 同时属于 `bdry_x_verts` 与 `bdry_y_verts`，自动反映连续节点元在拐角处的全分量锁死！）。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - `(a)` 横轴 $\omega_h^2$；标注 `Machine Zero Kernel: dim(grad V_h^0) = 385`、基准值 $\omega_1^2 \approx 1.4756,\ \omega_2^2 \approx 3.5340,\ \pi^2 \approx 9.8696$。
  - `(b)(c)` 坐标轴 $x_1, x_2 \in [-1, 1]$；凹角处标注 $\Theta = \frac{3\pi}{2},\ |\mathbf{E}| \sim r^{-1/3}$；腔壁外侧画单位外法向箭头标注 $\boldsymbol{\nu}$ 与 $\mathbf{E}\times\boldsymbol{\nu} = \mathbf{0}$。
  - 图注（Caption）：**图 30.8 非凸 L 形金属波导腔旋度本征值问题的数值清算（非结构微扰三角网格，$864$ 单元）。** (a) 连续分片线性向量元 $(P_1)^2$ 因离散梯度核崩溃，使本应属于零频静电场的寄生模态大量泄漏进正频段化为红色幽灵伪特征值，且错失最低奇异基模；一阶 Nédélec 切向棱元 $\mathcal{ND}_1$ 则将全部 $385$ 个离散无旋梯度模态精确压缩至机器零 $\omega_h^2 \approx 10^{-15}$，正频谱无一伪模地收敛至理论真值；(b) $(P_1)^2$ 产生的网格尺度寄生涡旋伪模态（凹角处场强被错误锁死为零）；(c) Nédélec 棱元精准捕获的绕 $\frac{3\pi}{2}$ 凹角平滑转向并发散增强的真实第一阶电磁谐振基模。
- **教学目标（Pedagogical Purpose）**：作为全章最高潮的视觉铁证，让读者亲眼目睹忽略上同调结构如何令传统有限元在电磁与奇异几何面前一败涂地，而 FEEC 的 Whitney 棱元仅靠改换自由度的几何栖息地便瞬间荡涤一切伪模。
