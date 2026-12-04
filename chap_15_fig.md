# 第 15 章插图与可视化设计清单（chap_15_fig.md）

本文件与正文 `chap_15.md`（【第 15 章：Hamilton–Jacobi 方程与粘性解——最优控制、动态规划与探针包络几何】）中的所有插图占位块严格 100% 一一对应，供后续绘图与计算可视化流水线直接按数学参数精确复现生成出版级矢量插图与数值实验图板。

## 全章插图汇总总表

| 图号 | 插图标题 | 对应小节与插入位置 | 图件类型（几何原理图 / 物理机制图 / 数值模拟可视化） | 推荐绘制方式 |
| :--- | :--- | :--- | :--- | :--- |
| **图 15.1** | Bellman 动态规划无穷小演化步与绕圆湖最短时间双路径竞争折角生成机制 | `§15.1.3` 光滑世界里的折角宿命（紧接于例 15.1 公式 (15.11) 与屋脊折角讨论之后） | 物理机制图 + 几何原理图（2D/3D 三联图） | Mathematica + SVG 精确矢量（已生成 `./img/fig_15_1.png`） |
| **图 15.2** | 一维程函方程锯齿伪弱解危机 vs 消失粘性正则化的非对称曲率筛选 | `§15.2.2` 消失粘性极限的曲率记忆（紧接于公式 (15.17) 与曲率符号对比分析之后） | 物理机制图 + 解析渐近曲线对比图（双联图） | Mathematica + SVG 精确矢量（已生成 `./img/fig_15_2.png`） |
| **图 15.3** | Crandall–Lions 光滑探针上下切触几何与超微分/次微分射流锥 $(D^+ u, D^- u)$ | `§15.2.3` 粘性下解、粘性上解与次微分/超微分射流（紧接于命题 15.1 对真帐篷解与锯齿凹谷伪解的射流检验之后） | 几何原理图 + 计算可视化交付物一（`sec15_02_viscosity_touching_probes`） | Mathematica + SVG 精确矢量（已生成 `./img/fig_15_3.png`） |
| **图 15.4** | 双倍变量罚函数 $\Phi_\varepsilon(x,y)$ 的谐振弹簧耦合与平行斜率抛物面探针嫁接几何 | `§15.3.3` 粘性比较原理的透明严格证明（紧接于定理 15.3 证明完毕之后） | 几何原理图（双联图：弹簧配对 + 平行抛物面切面） | Mathematica + SVG 精确矢量（已生成 `./img/fig_15_4.png`） |
| **图 15.5** | Hopf–Lax 抛物面下包络几何与一维 HJE 粘性解—Burgers 守恒律熵解微分对偶图谱 | `§15.4.2` 微分—积分对偶桥（紧接于命题 15.3 及高维警钟讨论之后） | 几何原理图 + 数值模拟可视化（上下双排严格纵向对齐四子图） | Python (`NumPy` + `Matplotlib` 包络族曲线与精确激波-稀疏波对照) |
| **图 15.6** | 弯曲流形与非凸区域距离函数的割迹（Cut Locus）、焦散尖点与弱 KAM 校准曲线图景 | `§15.4.3` 流形距离函数的割迹几何与弱 KAM 理论视野（紧接于弱 KAM 校准曲线与 Aubry–Mather 集论述之后） | 几何原理图 + 动力系统相空间可视化（双联图） | Python (`SciPy.integrate` 测地线/单摆相图积分 + `Matplotlib`) |
| **图 15.7** | 二维迎风 Godunov 四象限模板与快速扫描法（Fast Sweeping）四向交替因果覆盖原理图 | `§15.4.4` 计算几何实现（紧接于 Fast Sweeping 四向交替扫描复杂度分析之后） | 算法与计算几何原理图（双联图） | SVG 精确几何矢量图 或 Python (`Matplotlib` 补丁矢量绘图) |
| **图 15.8** | 涡旋风场与多边形岛屿海域的最短时间波前、割迹折痕（Cut Locus）与分岔最优航线可视化 | `§15.4.4` 计算几何实现（紧接于 Python 快速扫描算法代码及割迹/航线回溯讨论之后） | 数值模拟可视化 + 计算交付物二（`sec15_04_fast_sweeping_optimal_navigation`） | Python (`NumPy` 快速扫描求解器 + `Matplotlib` 流场/等值线/收敛图) |

---

## 图 15.1：Bellman 动态规划无穷小演化步与绕圆湖最短时间双路径竞争折角生成机制

- **输出文件**：`./img/fig_15_1.png`（源文件 `./img/fig_15_1.html`）

- **插入位置（Exact Location）**：  
  `chap_15.md` 的 `§15.1.3 光滑世界里的折角宿命：绕圆湖最短时间导航的双路径竞争奇点` 节，紧接于例 15.1 的公式 (15.11a)–(15.11b) 与“向上凸起、向下凹折的尖锐屋脊折角”文字讨论之后，`> **【物理洞察】**` 引用块之前。

- **视觉构图与子图布局（Composition & Layout）**：  
  横向三联图 `(a) (b) (c)` 布局（推荐画布宽高比 `16:5.2`）：
  - **子图 `(a)`（2D 时空切片原理图）**：绘制状态点 $x$ 在时刻 $t$ 发出的一簇受控试探速度扇形箭头 $\{ x + f(x, \alpha)\Delta t : \alpha \in A \}$（浅蓝半透明可达锥），落到下一时刻 $t + \Delta t$ 的等值波前曲线族 $u(\cdot, t+\Delta t) = c_k$ 上；其中唯一一条深红色实线最优控制方向 $\alpha^*$ 垂直/内切触碰到最低等值面，其余次优灰色虚线箭头落在更高代价等值面上。
  - **子图 `(b)`（2D 俯视平面几何与等时波前图）**：中心绘制浅湖蓝色正圆形湖泊障碍 $\mathcal{O} = B_R(0)$（边界 $\partial B_R(0)$ 标示单位外法向 $\boldsymbol{\nu}$），西侧红星标注终点码头 $x_{\text{goal}} = (-2R, 0)$。背景用渐变暖色等高线绘制精确首达时间波前 $\{ u(x_1, x_2) = \tau_k \}$。重点高亮从东侧阴影点 $x_* = (2.2R, 0)$ 出发绕过北岸切弧 $\widehat{Q_+ P_+}$ 的深蓝实线最优路径 $\gamma_+$ 与绕过南岸切弧 $\widehat{Q_- P_-}$ 的深橙实线最优路径 $\gamma_-$，以及东侧背风对称轴上的深紫红色粗实线**折角射线 $\Sigma_{\text{wake}} = \{ x_1 > R,\ x_2 = 0 \}$**（波前等值线在此处呈“鱼尾状”尖锐折角相交！）。
  - **子图 `(c)`（3D 值函数曲面立体投影图）**：在三维空间 $(x_1, x_2, u)$（仰角 `elev=28°`, 方位角 `azim=-52°`）中渲染光滑湖泊柱体之外的值函数曲面 $z = u(x_1, x_2)$，用醒目的深紫红色三维发光脊线标出湖东侧隆起的**向上屋脊折痕（Concave Kink Ridge）**，并在 $(2R, 0, u(2R,0))$ 处画出南北两侧不同的单侧梯度法平面切向量 $\nabla T_+$ 与 $\nabla T_-$。

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：  
  取归一化湖泊半径 $R = 1.0$，终点 $x_{\text{goal}} = (-2.0, 0.0)$，绘图区域 $(x_1, x_2) \in [-2.8, 3.2] \times [-2.5, 2.5]$，网格分辨率 $400 \times 400$。圆外精确值函数解析式分区域给出：
  1. 切点角 $\phi_0 = \arccos(R / 2R) = \frac{\pi}{3}$，西侧切点 $P_\pm = (-0.5, \pm\frac{\sqrt{3}}{2})$，切线段长 $|x_{\text{goal}} - P_\pm| = \sqrt{3}$。
  2. **直视区**（线段 $\overline{x\,x_{\text{goal}}}$ 不与开圆 $B_1(0)$ 相交）：$u(x_1, x_2) = \sqrt{(x_1 + 2)^2 + x_2^2}$。
  3. **圆后绕射阴影区**（线段与 $B_1(0)$ 相交）：对任一点 $x = r(\cos\varphi, \sin\varphi)$（$r \ge 1,\ \varphi \in (-\pi, \pi]$），记切角 $\alpha(r) = \arccos(1/r) \in [0, \frac{\pi}{2})$：
     - 北侧绕行时间：$T_+(r, \varphi) = \sqrt{3} + \sqrt{r^2 - 1} + \left(\frac{2\pi}{3} - \varphi - \alpha(r)\right)$（当 $\varphi + \alpha(r) \le \frac{2\pi}{3}$）；
     - 南侧绕行时间：$T_-(r, \varphi) = \sqrt{3} + \sqrt{r^2 - 1} + \left(\frac{2\pi}{3} + \varphi - \alpha(r)\right)$（当 $-\varphi + \alpha(r) \le \frac{2\pi}{3}$）；
     - 值函数精确取小：$u(x_1, x_2) = \min\big(T_+(r, \varphi),\ T_-(r, \varphi)\big)$！在 $x_2 = 0, x_1 > 1$ 上精确呈现斜率跳变 $\partial_{x_2} u(x_1, 0^\pm) = \mp \frac{1}{x_1}$。

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：  
  - 坐标轴：`(a)` 状态空间 $x_1, x_2$；`(b)` $x_1 / R$, $x_2 / R$；`(c)` $x_1 / R$, $x_2 / R$, 最短时间 $u(x)$。
  - 核心符号标注：$x_{\text{goal}} = (-2R, 0)$，障碍圆 $\mathcal{O} = B_R(0)$，湖岸外法向 $\boldsymbol{\nu}$，切点 $P_\pm, Q_\pm$，南北等时路径 $\gamma_+, \gamma_-$，折角射线 $\Sigma_{\text{wake}}: \partial_{x_2}u(x_1, 0^+) \neq \partial_{x_2}u(x_1, 0^-)$，最优推进 $\alpha^* = -\nabla u / |\nabla u|$。
  - **图注（Caption）**：**图 15.1 Bellman 动态规划局部极值原理与光滑几何中的不可微折角生成机制。**(a) 无穷小时间步 $\Delta t$ 内受控轨迹扇向未来等值面的探路择优；(b) 绕圆形湖泊 $\mathcal{O}=B_R(0)$ 抵达西岸码头 $x_{\text{goal}}$ 的等时波前与南北双对称最短路径 $\gamma_\pm$，等值线在东侧背风轴 $\Sigma_{\text{wake}}$ 处发生折角碰撞；(c) 三维值函数曲面 $z=u(x_1,x_2)=\min(T_+, T_-)$ 在全部数据 $C^\infty$ 光滑的条件下自发形成连续不可微的向上屋脊折痕。

- **教学目标（Pedagogical Purpose）**：  
  让读者一眼看清为什么非线性 HJB 方程的经典 $C^1$ 解全局必死——折角并非源于粗糙数据，而是源于多条全局最优策略等值竞争（$\min(T_+, T_-)$）时的对称性分岔，且物理值函数永远只能形成向上拱起的屋脊折角而绝不会向下凹陷。

---

## 图 15.2：一维程函方程锯齿伪弱解危机 vs 消失粘性正则化的非对称曲率筛选

- **输出文件**：`./img/fig_15_2.png`（源文件 `./img/fig_15_2.html`）

- **插入位置（Exact Location）**：  
  `chap_15.md` 的 `§15.2.2 消失粘性极限的曲率记忆：$-\varepsilon\Delta u^\varepsilon$ 如何分辨屋脊与深谷？` 节，紧接于精确 Cole–Hopf 粘性解公式 (15.17) 与顶点曲率 $u_\varepsilon''(0) = -1/\varepsilon$ 符号对比分析之后。

- **视觉构图与子图布局（Composition & Layout）**：  
  左右双联对比图 `(a) (b)`（推荐画布宽高比 `14:5.5`）：
  - **左子图 `(a)`（伪弱解动物园危机）**：在 $x \in [-1, 1], u \in [-1.1, 1.1]$ 坐标系内同屏绘制：
    1. 粗深蓝实线：唯一物理首达时间帐篷真解 $u_{\text{phys}}(x) = 1 - |x|$；
    2. 粗砖红色虚线：倒扣负值帐篷伪解 $\tilde{u}(x) = |x| - 1$；
    3. 橙色与紫色锯齿折线：几乎处处满足 $|u_m'|=1$ 的锯齿伪弱解 $u_2(x)$（2 个锯齿峰，高 $0.5$）、$u_5(x)$（5 个锯齿峰，高 $0.2$）及浅灰色 $u_{12}(x)$（高 $1/12$，紧贴零轴 $u \equiv 0$），直观展现“斜率恒为 $\pm 1$ 却一致坍缩向斜率为 $0$ 的零函数”这一紧性崩溃现场！
  - **右子图 `(b)`（消失粘性平滑族与屋脊/深谷曲率显微镜）**：主图绘制粘性程函方程 $-\varepsilon u_\varepsilon'' + (u_\varepsilon')^2 - 1 = 0$ 在 $\varepsilon = 0.40, 0.18, 0.06$ 下的三条精确光滑解曲线（由浅绿渐变至深青色）平滑逼近黑色虚线帐篷 $1 - |x|$；右上角配一个圆形**局部放大插图（Zoom-in Inset，$x \in [-0.25, 0.25]$）**，对比屋脊圆顶处向下的法向弯曲箭头 $u_\varepsilon''(0) = -1/\varepsilon < 0 \implies -\varepsilon u_\varepsilon''(0) = +1$（绿色对勾“粘性正补偿放行”），以及底部小插图展示凹谷圆底 $u'' > 0 \implies -\varepsilon u'' < 0$（红色叉号“符号冲突淘汰”）。

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：  
  区间 $x \in [-1, 1]$，采样点 $1000$ 个：
  - 子图 `(a)`：$u_{\text{phys}}(x) = 1 - |x|$，$\tilde{u}(x) = |x| - 1$，锯齿族（公式 15.14）取 $m = 2, 5, 12$：
    $$u_m(x) = \frac{1}{m} - \left| \big((x + 1)\bmod \tfrac{2}{m}\big) - \frac{1}{m} \right|.$$
  - 子图 `(b)`：精确 Cole–Hopf 解析式（公式 15.17），为防小 $\varepsilon$ 下 $\cosh(1/\varepsilon)$ 浮点上溢，采用数值稳定等价式：
    $$u_\varepsilon(x) = (1 - |x|) + \varepsilon \ln\!\left(\frac{1 + e^{-2/\varepsilon}}{1 + e^{-2|x|/\varepsilon}}\right), \qquad \varepsilon \in \{0.40,\ 0.18,\ 0.06\}.$$

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：  
  - 坐标轴：横轴 $x$，纵轴 $u(x)$ 与 $u_\varepsilon(x)$。
  - 标注：$u_{\text{phys}}(x) = 1 - |x|$（唯一粘性真解），$\tilde{u}(x) = |x| - 1$，锯齿序列 $u_m(x) \rightrightarrows 0\ (|u_m'|=1\text{ a.e.})$；右图注记 $-\varepsilon u_\varepsilon'' + (u_\varepsilon')^2 = 1$，顶点曲率 $u_\varepsilon''(0) = -\frac{1}{\varepsilon} \to -\infty$，$-\varepsilon u_\varepsilon''(0) = +1$。
  - **图注（Caption）**：**图 15.2 一维程函方程 $|u'|-1=0$ 的几乎处处弱解非唯一危机与消失粘性极限曲率筛选。**(a) 锯齿折线族 $u_m$ 几乎处处斜率为 $\pm 1$ 却一致收敛于非解 $u \equiv 0$，宣告传统 $W^{1,\infty}$ 广义解破产；(b) 正向粘性正则化解 $u_\varepsilon$（$\varepsilon \downarrow 0$）唯一收敛至向上帐篷解 $1-|x|$，放大框揭示屋脊处剧烈负曲率 $u_\varepsilon''<0$ 提供了关键正补偿项 $-\varepsilon u_\varepsilon'' > 0$。

- **教学目标（Pedagogical Purpose）**：  
  将抽象的“粘性项符号不可逆性”转化为触目惊心的几何曲率对比：让学生彻底明白为什么 $-\varepsilon\Delta u^\varepsilon$ 只容许向下凹折的屋脊折角而绝不容许向上弯折的深谷折角。

---

## 图 15.3：Crandall–Lions 光滑探针上下切触几何与超微分/次微分射流锥 $(D^+ u, D^- u)$

- **输出文件**：`./img/fig_15_3.png`（源文件 `./img/fig_15_3.html`）

- **插入位置（Exact Location）**：  
  `chap_15.md` 的 `§15.2.3 粘性下解、粘性上解与次微分/超微分射流（Sub-/Super-jets）` 节，紧接于命题 15.1 后面对真帐篷解 $u_{\text{phys}}(x)=1-|x|$ 与凹谷伪解 $\tilde{u}(x)=|x|-1$ 的射流逐项检验段落之后。

- **视觉构图与子图布局（Composition & Layout）**：  
  对应 `outline.md` 规划的计算可视化主题一（`sec15_02_viscosity_touching_probes`），采用 `2 × 2` 四宫格矩阵构图（上排函数图像探针切触，下排斜率空间射流区间映射，宽高比 `13:9`）：
  - **左上 `(a1)`（真帐篷屋脊 $u(x) = 1 - |x|$ 在 $x_0 = 0$ 的探针测试）**：深蓝色粗折线绘出屋脊顶点 $(0, 1)$。从上方绘制一簇（5 条）光滑开口向上/平缓抛物线探针 $\varphi_p(x) = 1 + p x + 0.4 x^2$（取 $p \in \{-0.9, -0.45, 0, +0.45, +0.9\}$，翠绿色渐变曲线族），如折扇般包络在屋脊上方并内切于 $(0,1)$；在屋脊内侧下方尝试画一条红色虚线圆弧探针，标出它必然刺穿左右两侧斜坡（标注“无任何光滑下探针可内切：$D^- u(0) = \emptyset$，上解测试空真通过！”）。
  - **右上 `(b1)`（伪解凹谷 $\tilde{u}(x) = |x| - 1$ 在 $x_0 = 0$ 的探针处决）**：砖红色粗折线绘出 V 形谷底 $(0, -1)$。上方无光滑探针可内切（$D^+ \tilde{u}(0) = \emptyset$）；从下方绘制一簇光滑开口向下抛物线探针 $\varphi_q(x) = -1 + q x - 0.4 x^2$（$q \in \{-0.8, -0.4, 0, +0.4, +0.8\}$），其中**水平顶点探针 $\varphi_0(x) = -1 - 0.4x^2$（斜率 $q = 0$）用醒目鲜红色高亮加粗**，稳稳托住谷底且切线水平，旁标警示框：“$\varphi_0'(0) = 0 \implies |\varphi_0'(0)| - 1 = -1 < 0$，违反粘性上解条件 $\ge 0$！淘汰！”。
  - **左下 `(a2)` 与右下 `(b2)`（哈密顿相图 $F(p) = |p| - 1$ 上的射流落点检验）**：横轴为探针斜率 $p$，纵轴为 $F(p) = |p| - 1$（绘制 V 字形函数曲线 $F(p)$，将 $F(p) \le 0$ 的阴影带 $[-1, 1]$ 染成淡绿色“下解合格区”，$|p| \ge 1$ 染成淡蓝色“上解合格区”）。
    - `(a2)` 在横轴标出 $D^+ u(0) = [-1, 1]$ 整条绿色粗线段**完全落在 $F(p) \le 0$ 合格带内**，而 $D^- u(0) = \emptyset$ 无违约点；
    - `(b2)` 在横轴标出 $D^- \tilde{u}(0) = [-1, 1]$ 整条红色线段**深陷 $F(q) < 0$ 禁区**（尤其是 $q=0$ 跌至最低谷 $F(0)=-1$）！

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：  
  - 探针绘图窗口 $x \in [-0.85, 0.85]$：
    - `(a1)` 真解 $u(x) = 1 - |x|$，上切抛物线族 $\varphi_p(x) = 1 + p x + 0.35 x^2$，$p \in \{-0.85, -0.42, 0.0, 0.42, 0.85\}$（满足对一切 $x \neq 0$ 有 $\varphi_p(x) - u(x) = (|x| + px) + 0.35x^2 \ge 0.15|x| + 0.35x^2 > 0$，严格上方内切！）。
    - `(b1)` 伪解 $\tilde{u}(x) = |x| - 1$，下切抛物线族 $\psi_q(x) = -1 + q x - 0.35 x^2$，$q \in \{-0.85, -0.42, 0.0, 0.42, 0.85\}$（严格下方内切 $\psi_q(x) < \tilde{u}(x)$ 于 $x \neq 0$）。
  - 相图窗口 $p \in [-1.8, 1.8]$，$F(p) = |p| - 1 \in [-1.2, 0.9]$。

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：  
  - 标注：上探针 $\varphi \in C^1\ (u - \varphi \text{ 局部最大})$，下探针 $\psi \in C^1\ (\tilde{u} - \psi \text{ 局部最小})$，超微分扇 $D^+ u(0) = [-1, 1]$，次微分空集 $D^- u(0) = \emptyset$，致命水平探针 $\psi_0'(0) = 0 \in D^- \tilde{u}(0)$。
  - **图注（Caption）**：**图 15.3 Crandall–Lions 粘性解的光滑探针上下切触几何与一阶射流测试判据。**(a1–a2) 物理帐篷解 $u(x)=1-|x|$ 在顶点 $x_0=0$ 处的超微分上切斜率扇 $D^+ u(0)=[-1,1]$ 全部满足 $|p|-1 \le 0$，而次微分集为空 $D^- u(0)=\emptyset$，双双通过粘性检验；(b1–b2) 凹谷伪解 $\tilde{u}(x)=|x|-1$ 在谷底被水平下切抛物线探针 $\psi_0$（斜率 $0 \in D^- \tilde{u}(0)$）捕获，因 $|0|-1=-1<0$ 违背粘性上解不等式而被精准剔除。

- **教学目标（Pedagogical Purpose）**：  
  把“为什么粘性下解用上探针测、粘性上解用下探针测”以及“空集为什么空真通过”这两个初学者最核心的概念关口，变成终生难忘的几何视觉直觉。

---

## 图 15.4：双倍变量罚函数 $\Phi_\varepsilon(x,y)$ 的谐振弹簧耦合与平行斜率抛物面探针嫁接几何

- **输出文件**：`./img/fig_15_4.png`（源文件 `./img/fig_15_4.html`）

- **插入位置（Exact Location）**：  
  `chap_15.md` 的 `§15.3.3 粘性比较原理的透明严格证明、程函缩放技巧与演化收缩半群` 节，紧接于定理 15.3 证明完毕之后、推论 15.1 之前。

- **视觉构图与子图布局（Composition & Layout）**：  
  左右双联几何剖析图 `(a) (b)`（推荐画布宽高比 `14:5.6`）：
  - **左子图 `(a)`（二维双倍空间 $\bar{\Omega} \times \bar{\Omega}$ 中的对角线吸引阱）**：在正方形平面 $(x, y) \in [-1, 1]^2$ 上绘制 $\Phi_\varepsilon(x, y) = u(x) - v(y) - \frac{(x-y)^2}{2\varepsilon}$ 的等高线热力云图。沿对角线 $y = x$ 画白色虚线，展示二次罚项 $-\frac{(x-y)^2}{2\varepsilon}$ 如何形成一道紧贴对角线的深邃山脊峡谷；标出 $\varepsilon = 0.25, 0.08, 0.02$ 时全局极大值点 $(x_\varepsilon, y_\varepsilon)$ 沿红色轨迹紧紧收敛于对角线极值点 $(\hat{x}, \hat{x})$ 的过程。
  - **右子图 `(b)`（物理单空间中弹簧耦合的平行斜率上下抛物面探针）**：在同一坐标系横轴 $z \in [-0.6, 0.8]$ 上上下错开展示：
    - 上方深蓝色带折角曲线为粘性下解 $u(x)$（折角在 $x_u = 0.0$），下方深绿色带折角曲线为粘性上解 $v(y)$（折角略微错位在 $y_v = 0.12$，制造真实双不可微冲突场景！）。
    - 在配对极值点 $x_\varepsilon$（位于 $u$ 上）与 $y_\varepsilon$（位于 $v$ 上）之间画一条金色螺旋**胡克弹簧**符号，标注劲度 $1/\varepsilon$ 与水平错位 $|x_\varepsilon - y_\varepsilon| = o(\sqrt{\varepsilon})$。
    - 过 $(x_\varepsilon, u(x_\varepsilon))$ 画出**开口向上的光滑上切抛物线探针** $\varphi_1(x) = v(y_\varepsilon) + \frac{(x - y_\varepsilon)^2}{2\varepsilon} + \Phi_\varepsilon(x_\varepsilon, y_\varepsilon)$（亮红色虚线抛物线，压在 $u$ 上方！）；过 $(y_\varepsilon, v(y_\varepsilon))$ 画出**开口向下的光滑下切抛物线探针** $\varphi_2(y) = u(x_\varepsilon) - \frac{(x_\varepsilon - y)^2}{2\varepsilon} - \Phi_\varepsilon(x_\varepsilon, y_\varepsilon)$（亮紫色虚线抛物线，顶在 $v$ 下方！）。
    - 在两个切点 $x_\varepsilon$ 和 $y_\varepsilon$ 处各画一条**严格平行的黑色粗切线段**，共同标上完全相同的斜率记号 $p_\varepsilon = \frac{x_\varepsilon - y_\varepsilon}{\varepsilon}$！

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：  
  在 $[-1, 1]$ 上构造两个带不同折角位置的函数用于真实数值寻优生成精确坐标：
  - $u(x) = 1.15 - |x|$（折角在 $0$）；
  - $v(y) = 0.70 - 0.8|y - 0.12| + 0.15 y^2$（在 $0.12$ 处有折角，为演示反证法假设 $M = \max(u - v) > 0$ 的几何结构）。
  - 右图取 $\varepsilon = 0.08$，用二维精细网格/L-BFGS 精确算出 $\Phi_\varepsilon(x,y) = u(x) - v(y) - \frac{(x-y)^2}{2\varepsilon}$ 的唯一最大值点 $(x_\varepsilon, y_\varepsilon)$，直接按解析平移公式绘制平移贴合后的 $\tilde{\varphi}_1(x) = u(x_\varepsilon) + \frac{(x - y_\varepsilon)^2 - (x_\varepsilon - y_\varepsilon)^2}{2\varepsilon}$（满足 $\tilde{\varphi}_1(x_\varepsilon) = u(x_\varepsilon),\ \tilde{\varphi}_1 \ge u,\ \tilde{\varphi}_1'(x_\varepsilon) = \frac{x_\varepsilon - y_\varepsilon}{\varepsilon}$）与 $\tilde{\varphi}_2(y) = v(y_\varepsilon) - \frac{(x_\varepsilon - y)^2 - (x_\varepsilon - y_\varepsilon)^2}{2\varepsilon}$（满足 $\tilde{\varphi}_2(y_\varepsilon) = v(y_\varepsilon),\ \tilde{\varphi}_2 \le v,\ \tilde{\varphi}_2'(y_\varepsilon) = \frac{x_\varepsilon - y_\varepsilon}{\varepsilon}$）！这两条抛物线无需任何手工凑数，数学上保证 100% 严丝合缝相切且绝不穿模！

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：  
  - 标注：双倍泛函 $\Phi_\varepsilon(x, y) = u(x) - v(y) - \frac{|x-y|^2}{2\varepsilon}$，极值轨迹 $(x_\varepsilon, y_\varepsilon) \to (\hat{x}, \hat{x})$，上抛物面探针 $\tilde{\varphi}_1(x) \ge u(x)$，下抛物面探针 $\tilde{\varphi}_2(y) \le v(y)$，平行公共斜率 $p_\varepsilon = \frac{x_\varepsilon - y_\varepsilon}{\varepsilon} \in D^+ u(x_\varepsilon) \cap D^- v(y_\varepsilon)$。
  - **图注（Caption）**：**图 15.4 双倍变量法（Doubling of Variables）的弹簧凝聚轨迹与平行抛物面探针嫁接机制。**(a) 二次罚项 $-\frac{|x-y|^2}{2\varepsilon}$ 在乘积空间 $\bar{\Omega}\times\bar{\Omega}$ 中构筑对角线吸引势阱，随 $\varepsilon \downarrow 0$ 将极值点 $(x_\varepsilon, y_\varepsilon)$ 锁向对角线最大值点 $(\hat{x},\hat{x})$；(b) 在单空间投影下，弹簧耦合同时为不可微下解 $u$ 提供上切抛物面 $\tilde{\varphi}_1$、为不可微上解 $v$ 提供下切抛物面 $\tilde{\varphi}_2$，且二者在切点处的切平面严格平行（共享斜率 $p_\varepsilon$）。

- **教学目标（Pedagogical Purpose）**：  
  彻底揭开非线性 PDE 分析中最神秘的“双倍变量黑魔术”面纱，让读者亲眼看到二次弹簧如何凭空在两个尖锐折角之间架起一对严格平行的光滑抛物面切尺。

---

## 图 15.5：Hopf–Lax 抛物面下包络几何与一维 HJE 粘性解—Burgers 守恒律熵解微分对偶图谱

- **输出文件**：`./img/fig_15_5.png`（源文件 `./img/fig_15_5.html`）

- **插入位置（Exact Location）**：  
  `chap_15.md` 的 `§15.4.2 微分—积分对偶桥：一维粘性解斜率恰好是守恒律唯一熵解！` 节末尾，紧接于命题 15.3 与 `> **【高维警钟】**` 引用块之后、`§15.4.3` 之前。

- **视觉构图与子图布局（Composition & Layout）**：  
  采用上下两排、左右两列的 `2 × 2` 严格横坐标对齐网格布局（左列演示“屋脊折角 $\leftrightarrow$ 熵激波”，右列演示“凹谷磨平 $\leftrightarrow$ 稀疏波扇”，推荐画布宽高比 `14:9`）：
  - **左上 `(a1)`（Hopf–Lax 下包络生成屋脊折角）**：固定时刻 $t = 1.0$，以灰色半透明细实线绘出一簇（约 18 条）开口向上的候选抛物线 $x \mapsto u_0(y_k) + \frac{(x - y_k)^2}{2t}$；它们的下包络用粗深蓝实线高亮绘出粘性解 $u(x, t)$！在原点 $x = 0$ 处，来自左半轴 $y_- = -1$ 与右半轴 $y_+ = +1$ 的两张深红色高亮抛物线在 $(0, u(0,t))$ 处并列取得相等极小值，相交切割出尖锐的**向下凹折屋脊折角**（抛物线交点上方的多值延伸分支画作浅灰点划线，直观展示“包络剪除”！）。
  - **左下 `(b1)`（空间导数 $v = \partial_x u$ 对应 Burgers 压缩熵激波）**：横轴 $x$ 与 `(a1)` 严格垂直对齐（画一条红色竖直贯穿虚线穿过折点 $x = 0$ 连接上下两图！）。绘制 $v(x, t) = \partial_x u(x, t)$：在 $x = 0$ 处从左侧 $v_- = +1$ 垂直跌落至右侧 $v_+ = -1$，标出两侧特征速度箭头向内冲入激波（Lax 熵条件 $v_- > \dot{s} = 0 > v_+$）！
  - **右上 `(a2)`（Hopf–Lax 下包络将 V 形凹谷磨平为光滑抛物弧）**：初值取 V 形凹角 $u_0(x) = |x|$，在 $t = 1.0$ 时刻绘制候选抛物线族 $x \mapsto |y_k| + \frac{(x - y_k)^2}{2t}$；唯独中心顶点抛物线 $y_0 = 0 \implies \frac{x^2}{2t}$（翠绿色粗实线）在中间区间 $x \in [-t, t]$ 上稳居最底层，将初始尖锐凹谷完美磨圆为 $C^1$ 拼接的光滑二次抛物过渡弧！
  - **右下 `(b2)`（空间导数 $v = \partial_x u$ 对应 Burgers 中心稀疏波扇）**：横轴与 `(a2)` 严格对齐（两条绿色竖直贯穿虚线连接切离点 $x = \pm t$！）。绘制 $v(x, t) = \partial_x u(x, t)$：在 $[-t, t]$ 上呈现线性斜坡 $v(x,t) = \frac{x}{t}$ 连接左侧 $-1$ 与右侧 $+1$，彻底粉碎伪膨胀激波！

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：  
  哈密顿量 $H(p) = \frac{1}{2}p^2$，对偶拉格朗日量 $L(q) = \frac{1}{2}q^2$，观察时刻统一取 $t = 1.0$，横轴窗口 $x \in [-2.5, 2.5]$：
  1. **左列（激波对偶）**：初值 $u_0(x) = -|x|$（初始斜率 $v_0(x) = -\operatorname{sgn}(x)$，左 $+1$ 右 $-1$）。Hopf–Lax 精确粘性解：
     $$u(x, t) = \min_{y \in \mathbb{R}}\left\{ -|y| + \frac{(x - y)^2}{2t} \right\} = -|x| - \frac{t}{2}, \qquad v(x, t) = \partial_x u(x, t) = \begin{cases} +1, & x < 0, \\ -1, & x > 0. \end{cases}$$
     在 $x = 0$ 处极小化集合为双点集 $\arg\min_y = \{-t, +t\} = \{-1, +1\}$。
  2. **右列（稀疏波对偶）**：初值 $u_0(x) = +|x|$（初始斜率 $v_0(x) = +\operatorname{sgn}(x)$，左 $-1$ 右 $+1$）。Hopf–Lax 精确粘性解：
     $$u(x, t) = \begin{cases} \dfrac{x^2}{2t}, & |x| \le t, \\[6pt] |x| - \dfrac{t}{2}, & |x| > t, \end{cases} \qquad v(x, t) = \partial_x u(x, t) = \begin{cases} -1, & x < -t, \\ x / t, & |x| \le t, \\ +1, & x > t. \end{cases}$$

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：  
  - 标注：Hopf–Lax 核 $u_0(y) + \frac{(x-y)^2}{2t}$，双并列极小点 $y_\pm = \pm t$，屋脊折角 $D^+ u(0,t) = [-1, 1]$，Rankine–Hugoniot 激波跳跃 $[v] = v_+ - v_- < 0$，Oleinik 单侧半凹界 $\partial_x^2 u \le \frac{1}{t} \iff \partial_x v \le \frac{1}{t}$。
  - **图注（Caption）**：**图 15.5 Hopf–Lax 变分下包络几何与一维 Hamilton–Jacobi 粘性解—无粘 Burgers 熵解的精确微分对偶。**(a1–b1) 初始屋脊 $u_0(x)=-|x|$ 下，左右两族抛物面在 $x=0$ 等值相交生成半凹折角，其空间导数 $v=\partial_x u$ 精确对应满足 Lax 熵条件的静止压缩激波；(a2–b2) 初始凹谷 $u_0(x)=+|x|$ 下，原点发出的中心抛物面 $\frac{x^2}{2t}$ 填平凹角实现 $C^{1,1}$ 光滑拼接，其导数精确生成线性稀疏波扇 $v=x/t$。

- **教学目标（Pedagogical Purpose）**：  
  以一幅上下贯通的几何对照图将第 14 章（守恒律激波与稀疏波）与第 15 章（粘性解折角与半凹包络）彻底熔铸为一个有机整体。

---

## 图 15.6：弯曲流形与非凸区域距离函数的割迹（Cut Locus）、焦散尖点与弱 KAM 校准曲线图景

- **输出文件**：`./img/fig_15_6.png`（源文件 `./img/fig_15_6.html`）

- **插入位置（Exact Location）**：  
  `chap_15.md` 的 `§15.4.3 流形距离函数的割迹（Cut Locus）几何与弱 KAM 理论视野` 节末尾，紧接于弱 KAM 后向校准曲线与投影 Aubry–Mather 不变集讨论之后、`§15.4.4` 之前。

- **视觉构图与子图布局（Composition & Layout）**：  
  左右双联现代几何与动力系统图 `(a) (b)`（推荐画布宽高比 `14:5.8`）：
  - **左子图 `(a)`（椭圆腔/扁椭球测地波前聚焦、共轭尖点与割迹骨架）**：以二维扁椭圆区域（或三维三轴椭球面俯视投影）内偏心源点 $x_0$（或以椭圆边界 $\partial\Omega$ 向内收缩的距离函数 $d_{\partial\Omega}(x)$）为例，绘制精细等距波前 $\{ d(x) = s_k \}$ 与正交测地光线簇。清晰标出两类几何奇点：
    1. 浅橙色虚线绘出经典几何光学包络**焦散线（Caustic / Evolute 渐屈线星形尖点）**，其最前端的**首共轭点（First Conjugate Point $x_{\text{conj}}$）**用金色圆点标注；
    2. 从首共轭尖点 $x_{\text{conj}}$ 萌芽生长出的深紫红色粗实线段即为**割迹 $\operatorname{Cut}$**（所有测地线一撞上这条紫红割迹便立刻终止截断，绝不越界！），并在割迹中点标出一对等长汇合的最短测地线 $\gamma_1, \gamma_2$ 及其张成的超微分凸包线段 $D^+ d(x)$。
  - **右子图 `(b)`（圆环相空间 $T^*\mathbb{T}^1$ 中的弱 KAM 粘性解斜率截面与 Aubry–Mather 吸引）**：在柱面展开相空间 $(x, p) \in [-0.5, 0.5] \times [-2.2, 2.2]$ 上，以浅灰色精细等高线绘制经典单摆哈密顿量 $H(x, p) = \frac{1}{2}p^2 - \frac{1}{(2\pi)^2}(1 - \cos(2\pi x))$（或周期余弦势 $V(x) = -\cos(2\pi x)$）的相平面轨道（含中心猫眼分界线 Separatrix）。
    - 当能量处于分界线临界值 $\overline{H}(0)$（双曲不动点在 $x = \pm 0.5 \equiv 0.5 \bmod 1$，势能极大点在原点或半周期点）时，光滑对称情况与上同调微扰 $c \neq 0$ 对比：取 $c = 0.35$，绘制后向弱 KAM 粘性解 $u_-(x)$ 的动量图像曲线 $p = c + u_-'(x)$（深蓝色粗实线）：它在双曲不动点（Aubry–Mather 集）处光滑穿过，而在对跖割迹点 $x_{\text{cut}}$ 处发生**向下垂直跳跃（对应 $u_-$ 的向上屋脊折角！）**；沿蓝色动量分支标出向左/向过去回溯的**后向校准流箭头**（$s \to -\infty$ 一致逃离割迹、渐近收敛于双曲不动点/不变环面 $\widetilde{\mathcal{A}}(c)$）！

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：  
  - **子图 `(a)`（椭圆内距离函数 $d_{\partial\Omega}(x)$ 的精确中轴割迹与首共轭尖点）**：取长半轴 $a = 2.0$、短半轴 $b = 1.2$ 的椭圆 $\Omega = \{ \frac{x_1^2}{a^2} + \frac{x_2^2}{b^2} < 1 \}$。边界内法线包络（渐屈线 Evolute）参数方程为 $(X(\theta), Y(\theta)) = \left(\frac{a^2 - b^2}{a}\cos^3\theta,\ \frac{b^2 - a^2}{b}\sin^3\theta\right)$，其左右两个尖点恰位于**首共轭焦散端点 $x_{\text{conj}}^\pm = \left(\pm\frac{a^2 - b^2}{a}, 0\right) = (\pm 1.28, 0)$**！而边界距离函数 $d_{\partial\Omega}(x) = \min_{y \in \partial\Omega} |x - y|$ 的精确**割迹（Cut Locus / Medial Axis）**恰为连接两个共轭尖点的水平闭线段 $\operatorname{Cut}(\partial\Omega) = [-1.28, +1.28] \times \{0\}$！数学解析度 100% 精确可算！
  - **子图 `(b)`（一维环面 $\mathbb{T}^1 = \mathbb{R}/\mathbb{Z}$ 周期单摆弱 KAM 精确模型）**：取 $H(x, p) = \frac{1}{2}p^2 - \cos(2\pi x)$（最小作用量势能极大点在 $x = 0 \bmod 1$，此时双曲平衡点为 $(0, 0) \in T^*\mathbb{T}^1$，Mañé 临界值 $\overline{H}(0) = -1$? 注意：按标准约定 $L(x, v) = \frac{1}{2}v^2 + \cos(2\pi x)$ 对应 $H(x, p) = \sup_v \{pv - L\} = \frac{1}{2}p^2 - \cos(2\pi x)$，静态最小作用量点在 $\cos(2\pi x)$ 最小处即 $x = \pm 0.5$，在 $x = \pm 0.5$ 处 $H(\pm 0.5, 0) = +1 = \overline{H}(0)$！）。对 $c = 0$，$\frac{1}{2}(u_-')^2 - \cos(2\pi x) = 1 \implies |u_-'(x)| = 2|\cos(\pi x)|$；粘性解要求在割迹 $x_{\text{cut}} = 0$ 处斜率左正右负（$u_-'' \le C$ 半凹！），故在 $(-0.5, 0.5)$ 上：
    $$u_-'(x) = -2\operatorname{sgn}(x)\cos(\pi x) \quad \big(x \to 0^- \text{ 时 } +2,\ x \to 0^+ \text{ 时 } -2\big)!$$
    看！在 $x_{\text{cut}} = 0$ 处动量从 $+2$ 瞬间跳变跌落至 $-2$（割迹折角 $u_-(x) = 1 - \frac{2}{\pi}|\sin(\pi x)|$！），而在 Aubry–Mather 双曲不动点 $x = \pm 0.5$ 处光滑相切于 $p = 0$，后向流 $\dot{x} = u_-'(x)$ 从 $x=0^\pm$ 两侧推开，随 $s \to -\infty$（逆流 $-\dot{x}$ 还是正流？校准曲线在 $s \in (-\infty, 0]$ 上满足 $\dot{\gamma}(s) = u_-'(\gamma(s))$：当 $\gamma(0) \in (0, 0.5)$ 时 $\dot{\gamma} = -2\cos(\pi\gamma) < 0$，故向过去回溯 $s \downarrow -\infty$ 时 $\gamma(s)$ 单调向右逼近 $+0.5$，完全避开割迹 $x=0$！）——精确无误！

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：  
  - 标注：`(a)` 椭圆边界 $\partial\Omega$（单位外法向 $\boldsymbol{\nu}$），等距波前 $d_{\partial\Omega}(x) = \text{const}$，首共轭尖点 $x_{\text{conj}}^\pm = (\pm\frac{a^2-b^2}{a}, 0)$，割迹线段 $\operatorname{Cut}(\partial\Omega)$，渐屈焦散线（虚线）；`(b)` 相空间 $(x, p) \in T^*\mathbb{T}^1$，粘性拉格朗日图 $p = u_-'(x)$，割迹跳跃点 $x_{\text{cut}} = 0$，Aubry–Mather 双曲吸引点 $\widetilde{\mathcal{A}} = \{(\pm\frac{1}{2}, 0)\}$，后向校准流 $s \to -\infty$。
  - **图注（Caption）**：**图 15.6 距离函数的割迹（Cut Locus）奇点生成几何与相空间弱 KAM 粘性解结构。**(a) 椭圆域边界距离函数 $d_{\partial\Omega}(x)$ 的等值波前在首共轭焦散尖点 $x_{\text{conj}}^\pm$ 处催生一维割迹骨架 $\operatorname{Cut}(\partial\Omega)$，双最短法线在此等长碰撞并被粘性包络截断；(b) 圆环单摆在临界能量 $\overline{H}(0)=1$ 下的后向弱 KAM 粘性解动量图 $p=u_-'(x)$，在割迹 $x_{\text{cut}}=0$ 处发生向下跳跃，使全体后向校准轨道在 $s\to-\infty$ 时避开奇点渐近收敛于 Aubry–Mather 双曲不动点集。

- **教学目标（Pedagogical Purpose）**：  
  贯通微分几何（割迹与共轭点）与现代哈密顿动力系统（弱 KAM 与 Aubry–Mather 集），展现粘性解在无穷维相空间与弯曲流形上的深邃生命力。

---

## 图 15.7：二维迎风 Godunov 四象限模板与快速扫描法（Fast Sweeping）四向交替因果覆盖原理图

- **输出文件**：`./img/fig_15_7.png`（源文件 `./img/fig_15_7.html`）

- **插入位置（Exact Location）**：  
  `chap_15.md` 的 `§15.4.4 计算几何实现：Barles–Souganidis 单调性判据、迎风 Godunov 离散与快速扫描（Fast Sweeping）最优导航` 节，紧接于“3. 快速扫描法（Fast Sweeping Method）：四象限交替 Gauss–Seidel 线性复杂度奇迹”段落之后、Python 核心代码之前。

- **视觉构图与子图布局（Composition & Layout）**：  
  左右双联算法几何原理图 `(a) (b)`（推荐画布宽高比 `14:5.4`）：
  - **左子图 `(a)`（四象限局部网格单形与 Zermelo 航行风三角因果锥）**：放大绘制中心网格节点 $P_0 = (x_i, y_j)$ 及其东西南北四个近邻构成的十字四象限直角三角形网格。高亮西南象限单形 $\triangle P_0 P_A P_B$（$P_A = (x_{i-1}, y_j),\ P_B = (x_i, y_{j-1})$，$s_x = -1, s_y = -1$）：
    - 画一条穿过 $\triangle P_0 P_A P_B$ 的斜向蓝色波前等值线，标出向外法向梯度向量 $\nabla u$；
    - 从 $P_0$ 画出灰色背景风速矢量 $\mathbf{W}$、绿色自推进空速矢量 $-v_0 \frac{\nabla u}{|\nabla u|}$，以及二者矢量合成的深红色实际最优对地航速矢量 $\mathbf{v}^* = \mathbf{W} - v_0\frac{\nabla u}{|\nabla u|}$！清晰直观地展示：唯有当合成航速矢量 $\mathbf{v}^*$ 严格落入绿色阴影角域 $\angle P_A P_0 P_B$（即因果条件 $s_x v_1^* \ge 0,\ s_y v_2^* \ge 0$）内时，该象限二次根才具有真实物理因果性！
  - **右子图 `(b)`（Gauss–Seidel 四向交替词典序扫描的 $360^\circ$ 特征扇覆盖）**：绘制一个 $2 \times 2$ 紧凑排列的四组微型 $6\times 6$ 网格示意图，分别对应：
    - Sweep 1 (`i: 1→Mx, j: 1→My`，蓝色双箭头，右上圆盘高亮第一象限 $[0, \pi/2]$ 特征锥）；
    - Sweep 2 (`i: Mx→1, j: 1→My`，橙色双箭头，高亮第二象限 $[\pi/2, \pi]$ 特征锥）；
    - Sweep 3 (`i: Mx→1, j: My→1`，紫色双箭头，高亮第三象限 $[\pi, 3\pi/2]$ 特征锥）；
    - Sweep 4 (`i: 1→Mx, j: My→1`，青色双箭头，高亮第四象限 $[3\pi/2, 2\pi]$ 特征锥）；
    右侧汇总为一个四色拼合完整的 $360^\circ$ 全向因果圆盘，注明“单轮 $4N$ 步覆盖全部直线特征方向”。

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：  
  纯几何矢量构图参数：
  - 左图设 $P_0 = (0, 0)$，网格距 $h = 1.0$，$P_A = (-1, 0), P_B = (0, -1)$；取示例参数 $v_0 = 1.0$，风速 $\mathbf{W} = (0.25, -0.35)$，波前法向角 $\theta_p = 32^\circ$（$p / |p| = (\cos 32^\circ, \sin 32^\circ)$），精确画出 $\mathbf{v}^* = (0.25 - \cos 32^\circ, -0.35 - \sin 32^\circ) \approx (-0.60, -0.88)$ 严格指向第三象限斜边 $\overline{P_A P_B}$ 中段（展示 $\nabla u$ 与 $-\mathbf{v}^*$ 之间明显的横风偏航夹角！）。

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：  
  - 标注：节点 $P_0(i,j)$，邻居 $u_A = u_{i+s_x, j}$、$u_B = u_{i, j+s_y}$，风三角 $\mathbf{v}^* = \mathbf{W} - v_0\frac{\nabla u}{|\nabla u|}$，迎风因果锥 $s_x v_1^* \ge 0,\ s_y v_2^* \ge 0$，四轮扫描序 Sweep 1–4。
  - **图注（Caption）**：**图 15.7 各向异性 Zermelo–Godunov 四象限局部因果更新与快速扫描法（Fast Sweeping）全向特征覆盖原理。**(a) 在强横风 $\mathbf{W}$ 下，最优对地速度 $\mathbf{v}^*$ 与梯度 $-\nabla u$ 发生偏航分离，局部二次方程解必须通过象限因果锥检验以确保 Barles–Souganidis 单调性；(b) 四种交替词典序 Gauss–Seidel 扫描将全部 $360^\circ$ 特征传播方向拆分为四个正交扇区逐一扫通，实现 $O(N)$ 线性复杂度收敛。

- **教学目标（Pedagogical Purpose）**：  
  直观阐明为什么各向异性 HJB 数值离散必须检验特征速度 $\mathbf{v}^*$ 的因果象限而非单纯比较梯度符号，并一眼看懂快速扫描法 $O(N)$ 极速收敛的几何秘诀。

---

## 图 15.8：涡旋风场与多边形岛屿海域的最短时间波前、割迹折痕（Cut Locus）与分岔最优航线可视化

- **输出文件**：`./img/fig_15_8.png`（源文件 `./img/fig_15_8.html`）

- **插入位置（Exact Location）**：  
  `chap_15.md` 的 `§15.4.4 计算几何实现` 节末尾，紧接于 `zermelo_fast_sweeping_2d` Python 算法代码及割迹自动提取/最优航线回溯讨论之后、`## 本章小结` 之前。

- **视觉构图与子图布局（Composition & Layout）**：  
  对应 `outline.md` 规划的计算可视化交付物二（`sec15_04_fast_sweeping_optimal_navigation`），采用左宽右窄的黄金比例双联图 `(a) (b)`（宽度比 `1.8 : 1`，总画布宽高比 `15:6`）：
  - **左主图 `(a)`（二维海域最短时间粘性解全息导航海图）**：定义域 $[0, 1]^2$：
    1. **背景流场层**：浅灰白色半透明流线箭头（`streamplot`）展示双涡旋急流风场 $\mathbf{W}(x, y)$；
    2. **海洋等时波前层**：用清爽的深海蓝—青绿—琥珀色渐变色阶（`viridis` 或 `cividis`）渲染粘性解首达时间 $u(x,y)$，每隔 $\Delta u = 0.08$ 叠加一条细白色等时波前轮廓线；
    3. **地形与港口层**：深岩灰色填充两座多边形岛屿障碍 $\mathcal{O}_1, \mathcal{O}_2$（带细黑色海岸线并标注外法向 $\boldsymbol{\nu}$），西侧红五角星标出终点母港 $\mathcal{K}$；
    4. **割迹（Cut Locus）高亮层**：根据离散半凹跳跃指示子 $\mathcal{J}_{i,j} > \tau_{\text{cut}}$，用亮洋红/金色发光细脊线精确叠绘出两座岛屿背风区延伸分叉的**波前碰撞割迹网络 $\operatorname{Cut}(\mathcal{K})$**（清晰可见白色等时线在洋红割迹上发生尖锐折角转折！）；
    5. **最优航迹回溯层**：用粗亮白色/亮橙色带方向箭头的实线绘制从东岸 5 个不同起点回溯至母港 $\mathcal{K}$ 的最优轨迹；特别地，在东侧某割迹点 $x_{\text{bif}} \in \operatorname{Cut}(\mathcal{K})$ 标一颗黄色圆点，展示从它上下微扰发出的**一对双生分岔最优航线**（一条借北涡旋顺风绕北岛，一条穿中峡谷绕南岛，抵达母港耗时精确同为 $u(x_{\text{bif}})$！）。
  - **右子图 `(b)`（网格无关 $O(N)$ 超快收敛曲线）**：半对数坐标图（横轴：完整四向扫描轮数 $k = 1, 2, \dots, 10$；纵轴：$\log_{10} \|u^{(k)} - u^{(k-1)}\|_{L^\infty(\Omega_{\text{free}})}$）。同屏绘制三种网格分辨率 $100 \times 100$、$200 \times 200$、$400 \times 400$ 的收敛折线，展示三者几乎重叠地在第 7–8 轮跌破 $10^{-13}$ 机器精度底噪！

- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：  
  计算域 $\Omega = [0, 1]^2$，主图网格 $M_x = M_y = 301$（步长 $h = 1/300$），自推进空速 $v_0(x,y) \equiv 1.0$：
  - **终点靶集 $\mathcal{K}$**：圆盘 $\{ (x - 0.14)^2 + (y - 0.50)^2 \le 0.03^2 \}$，$u|_{\mathcal{K}} = 0$。
  - **双涡旋无散背景风场 $\mathbf{W} = (W_1, W_2)$**（最大风速幅值 $\omega_0 = 0.55 < v_0 = 1.0$）：
    $$W_1(x, y) = -\omega_0 \sin(\pi x)\cos(2\pi y), \qquad W_2(x, y) = \frac{\omega_0}{2}\cos(\pi x)\sin(2\pi y).$$
  - **两座非凸/多边形岛屿障碍 $\mathcal{O}_1, \mathcal{O}_2$**（顶点逆时针坐标）：
    - 北岛 $\mathcal{O}_1$：`[(0.36, 0.58), (0.54, 0.56), (0.58, 0.74), (0.45, 0.82), (0.34, 0.72)]`；
    - 南岛 $\mathcal{O}_2$（凹 L 形礁盘）：`[(0.40, 0.18), (0.64, 0.18), (0.64, 0.42), (0.52, 0.42), (0.52, 0.30), (0.40, 0.30)]`。
  - **割迹提取公式**：在自由海区内部点计算
    $$\mathcal{J}_{i,j} = \max\!\left(\frac{2 u_{i,j} - u_{i-1,j} - u_{i+1,j}}{h},\ 0\right) + \max\!\left(\frac{2 u_{i,j} - u_{i,j-1} - u_{i,j+1}}{h},\ 0\right),$$
    高亮阈值取 $\mathcal{J}_{i,j} > 0.35 / h$（即单侧梯度跳跃量 $|\nabla^- u - \nabla^+ u| > 0.35$）。
  - **最优轨迹回溯**：双线性插值网格梯度 $\nabla u$，采用步长 $\Delta s = 0.4 h$ 的二阶显式 Heun（RK2）格式积分 $\dot{y} = \mathbf{W}(y) - v_0 \frac{\nabla u(y)}{|\nabla u(y)|}$ 直至 $|y - (0.14, 0.50)| \le 0.032$；起点选 `(0.90, 0.88), (0.90, 0.15), (0.85, 0.50)` 及北岛后方割迹实测点 `x_bif ± (0, 0.006)`。

- **图面数学符号与文字标注（Labels, Symbols & Caption）**：  
  - 坐标轴：`(a)` $x_1$, $x_2$，色标条“最短航行时间 $u(x)$”；`(b)` 四向扫描轮数 $k$，最大迭代残差 $\|u^{(k)} - u^{(k-1)}\|_{L^\infty}$。
  - 图面标注：终点港 $\mathcal{K}\ (u=0)$，岛屿 $\mathcal{O}_1, \mathcal{O}_2$（外法向 $\boldsymbol{\nu}$），背景风场 $\mathbf{W}(x)$，碰撞割迹 $\operatorname{Cut}(\mathcal{K})$，分岔起点 $x_{\text{bif}}$（等时双航线 $T_+ = T_-$）。
  - **图注（Caption）**：**图 15.8 二维涡旋风场与多边形岛屿海域中 Zermelo 最短时间 HJB 粘性解的快速扫描数值实验。**(a) 等时波前轮廓在绕过岛屿 $\mathcal{O}_1, \mathcal{O}_2$ 与穿越剪切风带后发生碰撞，沿洋红色割迹 $\operatorname{Cut}(\mathcal{K})$ 形成不可微折角；白色回溯航线自动借顺风加速绕障，且从割迹点 $x_{\text{bif}}$ 出发微扰即分裂出两条等耗时对称最优航线；(b) 三种网格尺度下快速扫描法均在 7–8 轮内达到机器精度收敛，验证严格的 $O(N)$ 网格无关效率。

- **教学目标（Pedagogical Purpose）**：  
  将全章的动态规划建模、粘性解折角物理意义、割迹奇点几何与保单调快速扫描算法汇聚在一幅震撼的工程级最优导航计算图卷中，完成“物理—几何—分析—计算”四维一体的闭环收官。
