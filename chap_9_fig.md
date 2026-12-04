# 第 9 章插图与可视化设计清单（chap_9_fig.md）

本文件为《流形、场与演化：偏微分方程的物理图景、几何结构与计算实验》**第 9 章：拉普拉斯谱几何——共振本征模、克拉尼节线与“能听出鼓的形状吗？”**（`chap_9.md`）的完整配套插图与科学计算可视化设计规范。全章共规划 **10 幅**出版级图件（`图 9.1` – `图 9.10`），与 `chap_9.md` 正文中的所有占位块 100% 一一对应，全部严格遵守全书全局唯一符号契约（边界外法向 $\boldsymbol{\nu}$、正椭圆算子 $-\Delta$、球面体积因子 $\omega_n = |B_1(0)|$ 等）。

---

## 全章插图汇总总表

| 图号 | 插图标题 | 对应小节与插入位置 | 图件类型（几何原理图 / 物理机制图 / 数值模拟可视化） | 推荐绘制方式 |
| :--- | :--- | :--- | :--- | :--- |
| **图 9.1** | 正方形数论简并叠加与圆盘鼓面 Bessel 克拉尼节线模态图谱（已生成 `./img/fig_9_1.png`） | `§9.1` 三大经典可解对称几何精析（式 (9.11) 圆盘鼓面非谐泛音讨论之后） | 物理机制图 + 数值模拟可视化 | Python (`NumPy` + `SciPy.special.jv` + `Matplotlib` 2D/3D 等高与曲面渲染) |
| **图 9.2** | 球面 $\mathbb{S}^2$ 调和齐次多项式限制与球谐函数 $Y_\ell^m$ 的 $\mathrm{SO}(3)$ 轨道多重态图景（已生成 `./img/fig_9_2.png`） | `§9.1` 末段（球谐函数 $2\ell+1$ 重简并推导与对称破缺劈裂讨论之后） | 几何原理图 + 数值模拟可视化 | Python (`SciPy.special.sph_harm` + `Matplotlib` 球面着色与能级劈裂矢量图) |
| **图 9.3** | 无穷维能量椭球极小极大子空间切片与加肋升调/开缝降调变分比较几何（已生成 `./img/fig_9_3.png`） | `§9.2` 变分比较三剑客（推论 9.1 与啤酒瓶亥姆霍兹共振器反例警示之后） | 几何原理图 + 物理机制图 | Python 精确坐标解算结合 SVG / `Matplotlib` 3D 半透明线框与等高切片合成 |
| **图 9.4** | Courant 节线域拓扑分割、克拉尼细沙迁移机制与分块剪贴测试函数构造（已生成 `./img/fig_9_4.png`） | `§9.2` 末段（推论 9.2 与连通性反例讨论之后） | 物理机制图 + 几何原理图 | Python 有限元解算光滑非对称域前 4 模态 + 矢量注释图层合成 |
| **图 9.5** | Weyl 渐近律的 Dirichlet–Neumann 正方体网格上下夹逼与相空间余切球计数几何（已生成 `./img/fig_9_5.png`） | `§9.3` 定理 9.4 证明之后 | 几何原理图 | Python / SVG 出版级高精度几何马赛克网格与第一卦限球壳晶胞矢量绘图 |
| **图 9.6** | Bunimovich 体育场量子混沌腔前 300 阶谱 Weyl 二阶渐近律验证与高频“量子伤痕”本征态 | `§9.3` 末段（`solve_stadium_spectrum_and_weyl` 核心算法代码与结果剖析之后） | 数值模拟可视化 | Python P2 FEM + SVG (`./img/fig_9_6.png`) |
| **图 9.7** | Schwarz 球对称递减重排 $u \mapsto u^*$ 的“汉诺塔水平集圆化”与等周能量压缩原理 | `§9.4` 定理 9.6 证明之后 | 几何原理图 | Python + SVG (`./img/fig_9_7.png`) |
| **图 9.8** | 等面积平面鼓族（正圆、正六边形、正方形、正三角形、L 形、狭长矩形）的 Faber–Krahn 基频阶梯图 | `§9.4` 末段（Pleijel 渐近节线域定理式 (9.55) 之后） | 数值模拟可视化 + 几何原理图 | Mathematica + P2 FEM + SVG (`./img/fig_9_8.png`) |
| **图 9.9** | Gordon–Webb–Wolpert 两面异形八边形鼓的 7 片等腰直角三角形镜面展开树与 Chapman 三片移植法则 | `§9.5` 定理 9.7 证明之后 | 几何原理图 | Mathematica + SVG (`./img/fig_9_9.png`) |
| **图 9.10** | 两面等谱异形鼓前 6 阶克拉尼节线模态有限元对比、前 25 阶谱误差验证与合成击鼓声波频谱 | `§9.5` 末段（`assemble_p2_drum_fem` 二阶有限元核心代码与数值剖析之后） | 数值模拟可视化 | Python P2 FEM + FFT + SVG (`./img/fig_9_10.png`) |

---

## 图 9.1：正方形数论简并叠加与圆盘鼓面 Bessel 克拉尼节线模态图谱（`./img/fig_9_1.png`）

- **插入位置（Exact Location）**：`chap_9.md` 之 `§9.1.3` 小节，紧接于式 (9.11) 圆盘鼓面 Bessel 特征值与定音鼓非谐泛音讨论段之后。
- **视觉构图与子图布局（Composition & Layout）**：
  采用上下两排 $2 \times 5$ 横向宽幅矩阵构图（白色科研底色，统一采用蓝-白-红双极发散色标 `RdBu_r` 表示归一化波幅 $\phi / \|\phi\|_{L^\infty} \in [-1, +1]$，零水平集即克拉尼节线 $\mathcal{N}(\phi) = \{\phi = 0\}$ 用线宽 `2.2pt` 的纯黑实线高亮勾勒，细沙效果可在节线两侧辅以浅金色微粒散点装饰）：
  - **上排 `(a1)–(a5)`（正方形鼓面 $Q = (0, \pi)^2$ 的数论简并连续演化）**：展示三维简并特征值 $\lambda = 50 = 1^2 + 7^2 = 7^2 + 1^2 = 5^2 + 5^2$ 特征子空间内的 5 幅连续叠加模态切片，呈现网格直线如何发生鞍点重联演化为同心环与花瓣星芒。
  - **下排 `(b1)–(b5)`（单位圆盘鼓面 $B_1(0)$ 的经典 Bessel 本征模）**：上半部为微倾 $32^\circ$ 仰角的 3D 鼓膜变形曲面，正下方投影绘制 2D 俯视圆盘节线网格（圆周外框加粗黑线表示固定鼓圈 $\phi|_{\partial B_1}=0$），依次展示 $(m, j) = (0,1), (1,1), (2,1), (0,2), (3,2)$ 五个代表性模态。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 上排正方形 $Q = [0, \pi]^2$，空间采样网格 $400 \times 400$：
    $$\Phi_{(\alpha, \beta)}(x_1, x_2) = \cos\alpha \Big(\cos\beta \sin x_1 \sin 7x_2 + \sin\beta \sin 7x_1 \sin x_2\Big) + \sin\alpha \sin 5x_1 \sin 5x_2,$$
    五幅子图精确取参数：`(a1)` $(\alpha=0, \beta=0)$ 纯 $(1,7)$ 条纹；`(a2)` $(\alpha=0, \beta=\pi/4)$ 对称叠加生成闭合花环；`(a3)` $(\alpha=\pi/6, \beta=\pi/4)$ 三态混合星芒；`(a4)` $(\alpha=\pi/3, \beta=\pi/4)$ 方形同心环链；`(a5)` 四重数论简并态 $\lambda = 65$：$\frac{1}{2}(\sin x_1\sin 8x_2 + \sin 8x_1\sin x_2) + \frac{1}{2}(\sin 4x_1\sin 7x_2 + \sin 7x_1\sin 4x_2)$。
  - 下排单位圆盘 $r \in [0, 1],\ \theta \in [0, 2\pi]$，极坐标网格 $N_r \times N_\theta = 200 \times 360$：
    $$\phi_{m,j}(r, \theta) = J_m(z_{m,j} r) \cos(m\theta),$$
    精确零点参数：$z_{0,1} = 2.404826\ (\omega/\omega_{0,1} = 1.000)$，$z_{1,1} = 3.831706\ (1.593)$，$z_{2,1} = 5.135622\ (2.136)$，$z_{0,2} = 5.520078\ (2.295)$，$z_{3,2} = 9.761023\ (4.059)$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 上排各子图顶标：`(a1)` $\phi_{1,7}\ (\lambda=50)$，`(a2)` $\frac{1}{\sqrt{2}}(\phi_{1,7}+\phi_{7,1})$，`(a3)` $\lambda=50\ (\alpha=\frac{\pi}{6})$，`(a4)` $\lambda=50\ (\alpha=\frac{\pi}{3})$，`(a5)` $\lambda=65\ (1^2+8^2=4^2+7^2)$；坐标轴标 $x_1 \in [0,\pi], x_2 \in [0,\pi]$。
  - 下排各子图顶标：`(b1)` $(0,1): \omega/\omega_{0,1}=1.000$，`(b2)` $(1,1): 1.593$，`(b3)` $(2,1): 2.136$，`(b4)` $(0,2): 2.295$，`(b5)` $(3,2): 4.059$；标注内部同心节圆半径 $r = z_{0,1}/z_{0,2} \approx 0.4356$ 与固定边界 $\phi|_{\partial\Omega} = 0$。
  - **图注**：**图 9.1** 经典对称鼓面的克拉尼节线（Chladni Nodal Lines，黑实线 $\{\phi=0\}$）与共振模态。（a1–a5）正方形鼓面在数论平方和简并能级 $\lambda=50$ 与 $\lambda=65$ 下的线性叠加重组，展示正交网格节线如何解开交叉重联为闭合曲线；（b1–b5）圆盘鼓面 Bessel 模态 $J_m(z_{m,j}r)\cos(m\theta)$ 及其非整数倍泛音频率比 $\omega_{m,j}/\omega_{0,1}$。
- **教学目标（Pedagogical Purpose）**：让读者一眼看懂“克拉尼复杂花纹源自简并特征子空间内的线性叠加鞍点重联”，同时直观理解二维圆鼓泛音为何不构成整数倍谐波序列，以及 $m \ge 1$ 离心势垒如何强迫鼓心静止归零。

---

## 图 9.2：球面 $\mathbb{S}^2$ 调和齐次多项式限制与球谐函数 $Y_\ell^m$ 的 $\mathrm{SO}(3)$ 轨道多重态图景（`./img/fig_9_2.png`）

- **插入位置（Exact Location）**：`chap_9.md` 之 `§9.1.3` 小节末段，紧接于球谐函数 $2\ell+1$ 重简并维数推导式 (9.13) 与椭球形变对称破缺讨论之后。
- **视觉构图与子图布局（Composition & Layout）**：
  左右分栏复合构图（比例 `6 : 4`）：
  - **左栏 `(a)`（实球谐函数金字塔阵列）**：自上而下分四层 $\ell = 0, 1, 2, 3$，每层水平居中排列 $2\ell + 1$ 个正球面 $\mathbb{S}^2$（共 $1 + 3 + 5 + 7 = 16$ 个三维光照渲染球体），球面上用深海蓝（负）—象牙白（零节线）—珊瑚红（正）映射实球谐函数 $Y_{\ell, m}^{\text{real}}(\theta, \varphi)$，并用深灰细实线描出 $|m|$ 条过南北极的经线节圆与 $\ell - |m|$ 条平行赤道的纬线节圆！在 $\ell=2$ 层旁附小号立体几何批注框，展示外蕴二次调和多项式 $x_1^2 - x_2^2$、$x_1 x_2$、$2x_3^2 - x_1^2 - x_2^2$ 截交单位球面 $\mathbb{S}^2$ 的几何对应。
  - **右栏 `(b)`（连续对称破缺引发的拉普拉斯能级劈裂树）**：横轴为椭球偏心形变参数 $\varepsilon \in [0, 0.35]$，纵轴为特征值 $\lambda_k(M_\varepsilon)$。自左向右分三阶段展示能级线束：左端 $\varepsilon=0$ 为完美球面 $\mathbb{S}^2$（能级高度浓缩于 $\lambda_\ell = \ell(\ell+1) = 0, 2, 6, 12$，圆点旁标注简并度 $1, 3, 5, 7$ 及对称群 $\mathrm{SO}(3)$）；中段压扁为旋转椭球面（$\frac{x_1^2+x_2^2}{1+\varepsilon} + \frac{x_3^2}{(1+\varepsilon)^{-2}} = 1$，保体积，$\mathrm{SO}(2)$ 对称），每簇分裂为 $m=0$ 单线与 $\pm|m|$ 双重简并线；右段扰动为三轴不等椭球面（仅剩离散反射群 $\mathbb{Z}_2^3$），所有二重线进一步微劈裂为完全单重谱！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 左栏球面网格 $\theta \in [0, \pi]\ (120\text{ pts}),\ \varphi \in [0, 2\pi]\ (240\text{ pts})$，实球谐定义：
    $$Y_{\ell, m}^{\text{real}}(\theta, \varphi) = \begin{cases} \sqrt{2}\,(-1)^m \operatorname{Im} Y_\ell^{|m|}(\theta, \varphi), & m < 0, \\ Y_\ell^0(\theta, \varphi), & m = 0, \\ \sqrt{2}\,(-1)^m \operatorname{Re} Y_\ell^m(\theta, \varphi), & m > 0, \end{cases} \qquad 0 \le \ell \le 3,\ -\ell \le m \le \ell.$$
  - 右栏椭球面 $M_{(\varepsilon, \eta)} = \left\{ \frac{x_1^2}{a_1^2} + \frac{x_2^2}{a_2^2} + \frac{x_3^2}{a_3^2} = 1 \right\}$：第一阶段 $\varepsilon \in [0, 0.2], \eta = 0$ 取 $a_1 = a_2 = 1 + \varepsilon,\ a_3 = (1+\varepsilon)^{-2}$；第二阶段固定 $\varepsilon=0.2$，令 $\eta \in [0, 0.15]$ 取 $a_1 = (1+\varepsilon)(1+\eta),\ a_2 = (1+\varepsilon)(1-\eta),\ a_3 = [(1+\varepsilon)^2(1-\eta^2)]^{-1}$（或按球面积归一化 $\operatorname{Area}(M) = 4\pi$），在球坐标参数化度量下用球谐截断 Galerkin 矩阵（$\ell_{\max} = 10$）精确计算前 $16$ 个 $-\Delta_g$ 特征值演化曲线。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 左栏层标：$\ell=0\ (\lambda_0=0,\ \text{mult}=1)$，$\ell=1\ (\lambda_1=2,\ \text{mult}=3)$，$\ell=2\ (\lambda_2=6,\ \text{mult}=5)$，$\ell=3\ (\lambda_3=12,\ \text{mult}=7)$；每个球下方小字标 $m = -\ell, \dots, +\ell$ 及外蕴调和多项式原型（如 $x_3$, $x_1 x_3$, $2x_3^2 - x_1^2 - x_2^2$）。
  - 右栏标注对称破缺链：$\mathrm{SO}(3)\ (\text{正球面 }\mathbb{S}^2) \longrightarrow \mathrm{SO}(2)\ (\text{扁旋转椭球}) \longrightarrow \mathbb{Z}_2^3\ (\text{三轴椭球})$，纵轴 $-\Delta_g \phi = \lambda \phi$。
  - **图注**：**图 9.2** 单位球面 $\mathbb{S}^2$ 上 Laplace–Beltrami 算子 $-\Delta_{\mathbb{S}^2}$ 的球谐本征谱与群对称破缺。（a）由三维 $\ell$ 次齐次调和多项式空间 $\mathcal{H}_\ell(\mathbb{R}^3)$ 限制生成的 $2\ell+1$ 重简并球谐模态金字塔（$\ell=0,1,2,3$）；（b）等面积椭球连续形变打破 $\mathrm{SO}(3)$ 旋转对称性引发的简并能级逐级劈裂树。
- **教学目标（Pedagogical Purpose）**：将抽象的 $2\ell+1$ 维数公式与李群表示不可约性转化为触手可及的经纬节线几何与对称破缺能级劈裂视觉图像。

---

## 图 9.3：无穷维能量椭球极小极大子空间切片与加肋升调/开缝降调变分比较几何（`./img/fig_9_3.png`）

- **插入位置（Exact Location）**：`chap_9.md` 之 `§9.2.2` 小节，紧接于推论 9.1（三大变分单调比较原理）及啤酒瓶亥姆霍兹共振器 Neumann 反例讨论之后。
- **视觉构图与子图布局（Composition & Layout）**：
  左右双联构图：
  - **左联 `(a)`（Courant–Fischer 极小极大原理的三维椭球切片几何）**：绘制半透明浅青色等能量椭球面 $\mathcal{E} = \{\lambda_1 c_1^2 + \lambda_2 c_2^2 + \lambda_3 c_3^2 = 1\}$（等价于单位球面 $\mathbb{S}^2$ 上二次型 $Q(c)$ 的倒数径向图，半轴长 $1/\sqrt{\lambda_1} > 1/\sqrt{\lambda_2} > 1/\sqrt{\lambda_3}$），标出三条正交主轴 $e_1, e_2, e_3$。叠加两张过原点的半透明切割平面：一张一般倾斜平面 $V_2$（琥珀色，截口椭圆最扁处落在它与平面 $\operatorname{span}\{e_2, e_3\}$ 的红色高亮交线 $\ell_* = V_2 \cap \operatorname{span}\{e_2,e_3\}$ 上，指示 $\max_{V_2 \cap \mathbb{S}^2} \mathcal{R} \ge \mathcal{R}|_{\ell_*} \ge \lambda_2$），另一张最优平面 $V_2^{(0)} = \operatorname{span}\{e_1, e_2\}$（翠绿色，精准锁定鞍点高度 $\lambda_2$）。
  - **右联 `(b)`（加肋约束升调 vs 开缝松弛降调的物理对比）**：以椭圆鼓面 $\Omega = \{x_1^2/1.5^2 + x_2^2 \le 1\}$ 为基准，分上、中、下三行对比：
    1. 中行（基准态 $\Omega$）：空间 $H_0^1(\Omega)$，绘制基态鼓包曲面与能级标尺 $\lambda_1(\Omega), \lambda_2(\Omega)$；
    2. 上行（内部加刚性音梁肋条 $\Sigma = [-0.8, 0.8] \times \{0\}$ 强迫 $u|_\Sigma = 0$）：试探空间收缩 $V_{\text{rib}} \subsetneq H_0^1(\Omega)$，鼓包被迫在中央凹陷成双峰鞍谷，右侧能级标尺用红色向上箭头标示 $\lambda_k^{\text{rib}} > \lambda_k(\Omega)$（升调！）；
    3. 下行（沿同一线段 $\Sigma$ 切开自由裂缝，$\partial_{\boldsymbol{\nu}} u|_{\Sigma^\pm} = 0$ 允许上下唇张开错动）：试探空间扩张 $H_0^1(\Omega) \subsetneq V_{\text{slit}}$，第二模态跨裂缝发生不连续阶跃张口，右侧能级标尺用蓝色向下箭头标示 $\lambda_k^{\text{slit}} < \lambda_k(\Omega)$（降调！）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 左联椭球半轴比取 $\lambda_1 = 1.0,\ \lambda_2 = 2.5,\ \lambda_3 = 5.5$（半轴长 $1.0, 0.632, 0.426$）；倾斜平面 $V_2$ 法向量取 $\mathbf{w} = (\cos 55^\circ, \sin 55^\circ \cos 30^\circ, \sin 55^\circ \sin 30^\circ)$，解析求出交线单位向量 $\ell_* = \frac{\mathbf{w} \times e_1}{|\mathbf{w} \times e_1|} \in V_2 \cap \operatorname{span}\{e_2, e_3\}$。
  - 右联椭圆域 $a=1.5, b=1.0$，内线段 $\Sigma = [-0.8, 0.8]\times\{0\}$，用三角形网格 P1/P2 有限元真实算出三种情形的前 3 个特征值精确数值标于能级尺上（外边界均保持 $u|_{\partial\Omega}=0$；加肋时将 $\Sigma$ 节点归入 `bd_nodes`；开缝时将 $\Sigma$ 上的内部节点分裂成上下两套独立自由度 $u^+, u^-$）。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 左联标：主轴 $e_1(\lambda_1), e_2(\lambda_2), e_3(\lambda_3)$，倾斜切片 $V_k\ (\dim V_k = k)$，必然交线 $\ell_* \in V_2 \cap \operatorname{span}\{e_2,e_3\}$，公式 $\max_{u\in V_k\setminus\{0\}} \mathcal{R}[u] \ge \lambda_k$。
  - 右联标：外边界 $u|_{\partial\Omega}=0$，肋条 $u|_\Sigma = 0$（约束收紧 $\implies \lambda_k \uparrow$），自由裂缝 $\partial_{\boldsymbol{\nu}} u|_{\Sigma^\pm} = 0$（约束松弛 $\implies \lambda_k \downarrow$，跨缝跳变 $[u]_\Sigma \neq 0$）。
  - **图注**：**图 9.3** Rayleigh–Ritz 与 Courant–Fischer 变分原理的几何图解。（a）过原点的 $k$ 维平面切割能量椭球必与高阶主轴余空间相交，将中间特征值 $\lambda_k$ 锁定为极小极大鞍点；（b）容许函数空间包含关系驱动的频率单调移动：内部加肋固定使各阶频率一致升高，内部切开自由裂缝使各阶频率一致降低。
- **教学目标（Pedagogical Purpose）**：打通无穷维泛函子空间包含关系与乐器声学调音直觉，一眼领悟为何无需解方程仅凭几何约束增减就能严格判定音高升降。

---

## 图 9.4：Courant 节线域拓扑分割、克拉尼细沙迁移机制与分块剪贴测试函数构造（`./img/fig_9_4.png`）

- **插入位置（Exact Location）**：`chap_9.md` 之 `§9.2.3` 小节末段，紧接于推论 9.2（基态保号性与单重性）及非连通双鼓反例讨论之后。
- **视觉构图与子图布局（Composition & Layout）**：
  左右分栏构图（比例 `5.5 : 4.5`）：
  - **左栏 `(a)`（无对称性腰果形鼓面的前 4 阶节线域分割与沙粒动力学）**：$2 \times 2$ 网格绘制完全不对称光滑腰果形区域 $\Omega$ 的前 4 阶本征模 $\phi_1, \phi_2, \phi_3, \phi_4$，正区着暖珊瑚色 $(+)$、负区着冷青蓝色 $(-)$，零值节线 $\mathcal{N}(\phi_k)$ 用粗黑线绘制并配小颗粒沙带与从波腹指向节线的微振动排斥箭头；每幅图角标清晰写出节线域实测块数 $\nu(\phi_1)=1 \le 1$，$\nu(\phi_2)=2 \le 2$，$\nu(\phi_3)=3 \le 3$，$\nu(\phi_4)=3 < 4$。
  - **右栏 `(b)`（Courant 定理反证法的“剪刀分块拼装撞击解析刚性”示意图）**：分上下两步可视化定理 9.3 的核心反证构造：
    - 上步：展示一个假想分割出 $\nu(\phi) = k+1$（以 $k=2$ 却切出 $3$ 块岛屿 $\Omega^{(1)}, \Omega^{(2)}, \Omega^{(3)}$ 为视觉示范）的波动曲面，一把小剪刀图标沿节线剪下前两块局部正负鼓包 $w_1 = \phi\mathbf{1}_{\Omega^{(1)}}$ 与 $w_2 = \phi\mathbf{1}_{\Omega^{(2)}}$；
    - 下步：展示线性重组后的试探函数 $v_* = \alpha_1 w_1 + \alpha_2 w_2 \perp_{L^2} \phi_1$——它在 $\Omega^{(1)} \cup \Omega^{(2)}$ 上隆起并精确达到最小能量商 $\mathcal{R}[v_*] = \lambda_2$，却在右侧第三块非空开区域 $\Omega^{(3)}$ 上**彻底削平成一片死寂零平面 $v_*|_{\Omega^{(3)}} \equiv 0$**！在交界节线处用红色警示放大镜标出“违背椭圆方程实解析唯一延拓性（Unique Continuation）$\implies$ 矛盾！”。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 左栏非对称光滑腰果域边界极坐标参数方程（无任何反射或旋转对称性）：
    $$r(\theta) = 1.0 + 0.28\cos\theta + 0.18\sin(2\theta) - 0.12\cos(3\theta), \qquad \theta \in [0, 2\pi),$$
    在精细三角形网格（约 $4000$ 单元）上用有限元计算前 4 个真实 Dirichlet 本征模态 $\phi_1, \dots, \phi_4$。
  - 右栏示意图在腰果域上构造三峰示意曲面，将前两块乘调节系数 $(\alpha_1, \alpha_2)$ 使积分抵消基态投影，第三块精确置零渲染为网格线平坦零底面。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 左栏标：$\phi_1 > 0\ (\nu=1)$，$\phi_2\ (\nu=2)$，$\phi_3\ (\nu=3)$，$\phi_4\ (\nu=3 \le 4)$，节线集 $\mathcal{N}(\phi_k) = \{\phi_k = 0\}$，固定边界 $\partial\Omega$。
  - 右栏标：局部截断基 $w_j = \phi\,\mathbf{1}_{\Omega^{(j)}} \in H_0^1(\Omega)$，正交条件 $\langle v_*, \phi_m\rangle_{L^2}=0\ (m < k)$，能量商锁定 $\mathcal{R}[v_*] = \lambda_k$，死寂开集 $v_* \equiv 0\ \text{于 }\Omega^{(k+1)}$。
  - **图注**：**图 9.4** Courant 节线域定理（$\nu(\phi_k) \le k$）的物理表现与几何反证机制。（a）非对称腰果形鼓面的前四阶共振模态与克拉尼节线分割，基态 $\phi_1$ 在内部严格保号无节线；（b）反证法几何构造：剪取前 $k$ 块节线域拼成与低阶态正交的极小化函数 $v_*$，其在剩余开区域 $\Omega^{(k+1)}$ 上恒为零，直接违背椭圆实解析唯一延拓原理。
- **教学目标（Pedagogical Purpose）**：让读者瞬间抓牢 Courant 定理证明中“分块裁剪保 Rayleigh 商 + 故意留白触发实解析延拓矛盾”这一神来之笔。

---

## 图 9.5：Weyl 渐近律的 Dirichlet–Neumann 正方体网格上下夹逼与相空间余切球计数几何（`./img/fig_9_5.png`）

- **插入位置（Exact Location）**：`chap_9.md` 之 `§9.3.2` 小节，紧接于定理 9.4（Weyl 高频特征值渐近律）证明完毕之后。
- **视觉构图与子图布局（Composition & Layout）**：
  三联递进横向构图 `(a) -> (b) -> (c)`：
  - **子图 `(a)`（物理空间 $\Omega$ 的马赛克方砖内外夹逼）**：绘制一条光滑封闭湖岸曲线 $\partial\Omega$（黑色粗实线，标注外法向 $\boldsymbol{\nu}$），底层铺设间距为 $\delta$ 的正方格网：
    - 完全落在 $\Omega$ 内部的 $M$ 块方砖 $\Omega_{\text{in}}^\delta = \bigsqcup_{p=1}^M Q_p$ 填充饱满宝石蓝色，每块内部砖墙画实心细黑锁线（示意强加固定边界 $u=0 \implies$ 计数下界）；
    - 横跨边界 $\partial\Omega$ 的边缘外包方砖（与内砖合为 $\Omega_{\text{out}}^\delta = \bigsqcup_{q=1}^{\tilde{M}} \tilde{Q}_q$）填充半透明琥珀色，砖块之间留出微小白色断开缝隙（示意切开自由边界 $\partial_{\boldsymbol{\nu}} u = 0 \implies$ 计数上界）。
  - **子图 `(b)`（动量波矢空间第一卦限球壳晶胞计数）**：在二维第一象限 $(m_1, m_2) \in \mathbb{R}_{\ge 0}^2$ 中画出半径 $R = \frac{\delta\sqrt{\lambda}}{\pi}$ 的四分之一圆弧 $|y| = R$（深蓝实线）及外扩圆弧 $|y| = R + \sqrt{2}$（橙色虚线）。严格正整格点 $\mathbb{Z}_+^2 \cap B_R^+$ 用实心蓝点标出，每个蓝点左下方的单位方格 $(m_1-1,m_1]\times(m_2-1,m_2]$ 着淡蓝色（严格落入圆弧内）；含坐标轴零点的 Neumann 格点 $\mathbb{N}_0^2 \cap B_R^+$ 增加空心橙圈标出，其右上方单位方格完全覆盖四分之一圆盘并落入外扩弧内，高亮标出厚度为 $\sqrt{n}$ 的表面积误差环带 $O(R^{n-1})$。
  - **子图 `(c)`（半经典余切丛相空间 $T^*\Omega$ 普朗克晶胞体积图解）**：绘制底空间 $\Omega$ 上方悬立的纤维球束 $\mathcal{B}_\lambda(\Omega) = \{(x, \xi) \in T^*\Omega : |\xi|^2 \le \lambda\}$（用一维截面 $x \in \Omega$ 搭配二维纵截面动量圆盘 $|\xi| \le \sqrt{\lambda}$ 组成直观三维柱状球丛体），内部切分为边长象征 $(2\pi)^n$ 体积的半经典量子晶胞小格，直观展示公式 $\operatorname{Vol}(\mathcal{B}_\lambda)/(2\pi)^n = \frac{\omega_n}{(2\pi)^n}|\Omega|\lambda^{n/2}$。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 `(a)` 湖泊边界参数：$x_1(\theta) = (1.2 + 0.25\cos 2\theta + 0.15\sin 3\theta)\cos\theta$，$x_2(\theta) = (0.95 + 0.2\sin 2\theta)\sin\theta$，方砖步长取 $\delta = 0.22$，精确按多边形包含检测自动分类内砖 $Q_p \subset \Omega$ 与交界外砖 $\tilde{Q}_q \cap \bar{\Omega} \neq \varnothing$。
  - 子图 `(b)` 半径取 $R = 6.4$，精确绘出所有满足 $m_1^2 + m_2^2 \le 6.4^2$ 的格点与对应单位正方形拼图。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 `(a)` 标：内接加墙集 $\Omega_{\text{in}}^\delta\ (u|_{\partial Q_p}=0)$，外包切缝集 $\Omega_{\text{out}}^\delta\ (\partial_{\boldsymbol{\nu}}u|_{\partial\tilde{Q}_q}=0)$，网格尺度 $\delta$，夹逼链 $\sum N_{Q_p}^D(\lambda) \le N(\lambda;\Omega) \le \sum N_{\tilde{Q}_q}^N(\lambda)$。
  - 子图 `(b)` 标：波数球半径 $R = \frac{\delta\sqrt{\lambda}}{\pi}$，内球 $|y|=R$，外扩球 $|y|=R+\sqrt{n}$，边界壳层体积误差 $O(R^{n-1})$。
  - 子图 `(c)` 标：主象征动能球 $|\xi|^2 \le \lambda$，余切丛 $T^*\Omega$，单态相空间晶胞 $(2\pi)^n$。
  - **图注**：**图 9.5** Weyl 高频特征值渐近律的几何证明与半经典相空间诠释。（a）物理区域 $\Omega$ 被内接 Dirichlet 固定墙方砖簇与外包 Neumann 自由缝方砖簇上下夹逼；（b）单块方砖的特征值格点通过平移单位晶胞夹挤在正卦限球体积 $\frac{\omega_n}{2^n}R^n$ 附近，误差仅限于厚度 $\sqrt{n}$ 的球壳表面层；（c）余切相空间球束 $\mathcal{B}_\lambda(\Omega)$ 按普朗克晶胞 $(2\pi)^n$ 的半经典体积计数。
- **教学目标（Pedagogical Purpose）**：将 Weyl 定理三步夹逼证明（内压—外放—缩网）与数论圆内格点问题、微局部半经典相空间体积融合在一幅一目了然的几何画卷中。

---

## 图 9.6：Bunimovich 体育场量子混沌腔前 300 阶谱 Weyl 二阶渐近律验证与高频“量子伤痕”本征态（`./img/fig_9_6.png`）

- **插入位置（Exact Location）**：`chap_9.md` 之 `§9.3.4` 计算实验室 I 末段，紧接于 `solve_stadium_spectrum_and_weyl` 核心算法代码与结果剖析之后（对应 `outline.md` 交付物 `sec09_03_weyl_law_verification.py`）。
- **视觉构图与子图布局（Composition & Layout）**：
  左右分栏复合可视化构图（比例 `5 : 5`）：
  - **左栏 `(a)`（Weyl 面积主项 vs 周长二阶修正定量拟合图）**：
    - 主坐标系：横轴为特征值 $\lambda \in [0, \lambda_{300}]$（约 $[0, 560]$），纵轴为特征值累计计数 $N(\lambda) \in [0, 300]$。深灰色阶梯实线绘制数值实测计数阶梯函数 $N(\lambda; \Omega)$；橙色点划线绘制仅含面积的一阶 Weyl 直线 $N^{(1)}(\lambda) = \frac{|\Omega|}{4\pi}\lambda$（清晰可见其悬在真实阶梯上方且差距随 $\lambda$ 增大而拉开）；鲜红色实线绘制含周长与拓扑常数项的二阶 Weyl 曲线 $N^{(2)}(\lambda) = \frac{|\Omega|}{4\pi}\lambda - \frac{|\partial\Omega|}{4\pi}\sqrt{\lambda} + \frac{1}{6}$（不偏不倚穿过阶梯正中！）。
    - 左上角内插子图（Inset）：横轴为波数 $k = \sqrt{\lambda} \in [0, 24]$，纵轴为扣除面积主项后的残差 $N(\lambda) - \frac{|\Omega|}{4\pi}\lambda$（浅蓝色振荡曲线），叠加理论斜率直线 $-\frac{|\partial\Omega|}{4\pi}\sqrt{\lambda} + \frac{1}{6}$（红虚线，斜率精确为 $-\frac{2\pi + 4}{4\pi} \approx -0.8183$），一锤定音验证如何从频谱残差斜率“听出鼓边周长”！
  - **右栏 `(b)`（量子遍历混沌散斑态 vs 经典不稳定周期轨道“量子伤痕”三联对比）**：自上而下垂直排列三个高分辨率 Bunimovich 体育场腔概率密度热力图 $|\phi_k(x)|^2$（使用深紫黑至亮金黄的 `inferno` / `magma` 高对比度发光色标，白色粗线描出体育场边界 $\partial\Omega$ 及单位外法向 $\boldsymbol{\nu}$ 示意）：
    1. **上幅 `(b1)` 典型量子唯一遍历散斑态**（如 $k \approx 185$）：波包无规各向同性弥漫铺满整个体育场，对应经典混沌台球遍历性；
    2. **中幅 `(b2)` 上下垂直弹跳球伤痕态（Bouncing-Ball Scar）**：概率密度逾 $85\%$ 诡异地锁死在中央平直矩形段 $|x_1| \le a$ 内形成整齐驻波亮格，两侧半圆帽几乎全黑，叠加白色半透明双向竖直弹跳经典轨迹箭头；
    3. **下幅 `(b3)` 菱形/蝴蝶结闭合反射伤痕态（Diamond / Bow-Tie Periodic Orbit Scar）**：亮金色高密度脊线精准沿着连接上下直边中点与左右半圆顶点的四段菱形闭合反射光线浓缩，叠加白色虚线经典周期弹球轨道！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 体育场几何参数：半圆半径 $R = 1.0$，矩形半长 $a = 1.0$（总宽 $4.0$，总高 $2.0$），精确面积 $|\Omega| = \pi + 4 \approx 7.141593$，精确周长 $|\partial\Omega| = 2\pi + 4 \approx 10.283185$，欧拉示性数 $\chi(\Omega) = 1$。
  - 为彻底消除阶梯网格边界锯齿对第 300 阶周长项的微弱污染，绘图脚本推荐在体育场精确贴体二阶三角形网格（特征网格尺寸 $h = 0.025$，自由度约 $4.5 \times 10^4$，或利用 $D_2$ 四象限奇偶对称分解加速）上用 P2 有限元算出前 $300$ 个精确特征值 $\{\lambda_k\}_{k=1}^{300}$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 左栏轴标：$\lambda$，$N(\lambda; \Omega)$；图例：$N_{\text{num}}(\lambda)$，$N^{(1)}(\lambda) = \frac{|\Omega|}{4\pi}\lambda$（仅面积主项），$N^{(2)}(\lambda) = \frac{|\Omega|}{4\pi}\lambda - \frac{|\partial\Omega|}{4\pi}\sqrt{\lambda} + \frac{1}{6}$（面积+周长+拓扑）；内插图轴标：$\sqrt{\lambda}$，残差 $\Delta N(\lambda)$，斜率 $-\frac{|\partial\Omega|}{4\pi} \approx -0.818$。
  - 右栏标注：平直边长 $2a=2$，半圆半径 $R=1$，外法向 $\boldsymbol{\nu}$，量子密度 $|\phi_k(x)|^2$，经典不稳定周期轨道 $\gamma_{\text{scar}}$。
  - **图注**：**图 9.6** Bunimovich 体育场量子混沌腔（$R=1, a=1$）的前 300 阶拉普拉斯谱渐近验证与量子伤痕现象。（a）真实特征值计数阶梯与一阶、二阶 Weyl 渐近律对比，内插残差图精确复现周长负斜率 $-\frac{|\partial\Omega|}{4\pi}$；（b）高频本征态概率密度 $|\phi_k|^2$ 对比：典型遍历混沌散斑态（上）与凝聚在不稳定弹跳轨道（中）及菱形闭合反射轨道（下）上的 Heller 量子伤痕态。
- **教学目标（Pedagogical Purpose）**：通过真实高精度数值实验让读者亲眼看到“面积决定高频斜率、周长决定平方根下偏量”，并领略半经典波前与经典周期轨道在量子混沌中的奇妙纠缠。

---

## 图 9.7：Schwarz 球对称递减重排 $u \mapsto u^*$ 的“汉诺塔水平集圆化”与等周能量压缩原理（`./img/fig_9_7.png`）

- **插入位置（Exact Location）**：`chap_9.md` 之 `§9.4.3` 小节，紧接于定理 9.6（Faber–Krahn 定理）严格证明之后。
- **视觉构图与子图布局（Composition & Layout）**：
  左右镜像对照 + 中央映射桥构图：
  - **左联 `(a)`（原始非对称鼓面上的偏心基态山丘 $z = u(x)$）**：上方为三维透视曲面，底座是一块凹凸蜿蜒的非对称花生形区域 $\Omega$，正基态函数 $u = \phi_1(x) > 0$ 在一侧宽腹处隆起主峰、在窄颈处急剧下坠。在三个代表性高度 $t_1 = 0.25 M,\ t_2 = 0.55 M,\ t_3 = 0.80 M$ 处用半透明水平玻璃平面横切山丘，切出的三块非凸/双瓣水平超集薄饼 $E_{t_1}, E_{t_2}, E_{t_3}$ 以鲜明分层色彩高亮描边；正下方绘制俯视等高线图，可见靠近陡壁处等高线极度拥挤挤压（用密集红色短箭头标示局部大梯度 $|\nabla u|$ 导致平方积分暴增）。
  - **中央映射桥**：三条水平虚线跨过中央连接两侧同一高度 $t_1, t_2, t_3$，配醒目几何标签：“等测圆化 $|E_t^*| = |E_t| = \mu(t)$”与“等周缩短 $\mathcal{H}^{1}(\partial E_t^*) < \mathcal{H}^{1}(\partial E_t)$”。
  - **右联 `(b)`（Schwarz 球对称递减重排圆山丘 $z = u^*(x)$）**：上方为底座为等面积同心正圆盘 $\Omega^* = B_R(0)$（$|\Omega^*| = |\Omega|$）的光滑旋转对称钟形圆丘 $u^*(|x|)$，同样在高度 $t_1, t_2, t_3$ 处高亮切出三张完美同心正圆盘薄饼 $E_{t_1}^*, E_{t_2}^*, E_{t_3}^*$（犹如汉诺塔圆盘同心叠齐！）；正下方俯视等高线图呈现均匀舒展的同心圆环，环上各方向坡度 $|\nabla u^*|$ 绝对均等（稀疏柔和的蓝色径向梯度箭头）。
  - **底部总结对比横幅**：左右并列两张简洁能量天平公式卡：左卡 Cavalieri 体积守恒 $\int_\Omega u^2\,dx = \int_0^\infty 2t\mu(t)\,dt = \int_{\Omega^*} (u^*)^2\,dx$（等号平衡）；右卡 Pólya–Szegő 弯曲能压缩 $\int_\Omega |\nabla u|^2\,dx > \int_{\Omega^*} |\nabla u^*|^2\,dx$（右端下沉）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 左联构造一个解析显式光滑测试正函数（或真实第一本征函数）：取花生形水平集定义函数 $F(x_1, x_2) = \big((x_1 - 0.6)^2 + x_2^2\big)\big((x_1 + 0.7)^2 + 1.4 x_2^2\big)$，令 $\Omega = \{F(x_1, x_2) < 0.55\}$，$u(x) = \big(0.55 - F(x)\big)_+ \exp(0.35 x_1)$（人为引入偏心陡壁使等高线疏密反差极强，视觉教学效果拉满！）。
  - 右联在精细网格 $\Delta x = 0.005$ 上数值统计分布函数 $\mu(t) = |\{u > t\}|$，精确反解半径 $r(t) = \sqrt{\mu(t)/\pi}$，生成真实保测重排曲面 $u^*(x) = \sup\{t : |x| < r(t)\}$，实测算出两者的 $L^2$ 范数（精确相等）与 Dirichlet 能量比值标注于图面。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 左联标：不规则域 $\Omega$，水平切片 $E_t = \{u > t\}$，长周界 $\partial E_t$，偏心密集梯度 $|\nabla u|$。
  - 右联标：等面积圆球 $\Omega^* = B_R(0)\ (|\Omega^*|=|\Omega|)$，同心圆盘 $E_t^* = B_{r(t)}(0)$，最短圆周 $\partial E_t^*$，各向同性均匀梯度 $|\nabla u^*|$。
  - **图注**：**图 9.7** Schwarz 球对称递减重排 $u \mapsto u^*$ 的几何机制。（a）不规则区域 $\Omega$ 上的偏心正函数 $u$ 具有蜿蜒拉长的水平集边界 $\partial E_t$ 与疏密悬殊的梯度分布；（b）将每层水平切片 $E_t$ 等面积整形为同心圆球 $E_t^*$ 叠成径向递减函数 $u^*$，既由 Cavalieri 原理严格保持 $L^2$ 范数不变，又借等周不等式缩短战线、借同心对称消除陡壁方差，严格压低梯度弯曲能 $\int |\nabla u^*|^2 \le \int |\nabla u|^2$。
- **教学目标（Pedagogical Purpose）**：一眼看穿引理 9.1 中“等周不等式缩短等高线周长”与“Cauchy–Schwarz 消除同层坡度贫富不均”这两重能量下降的几何本质。

---

## 图 9.8：等面积平面鼓族（正圆、正六边形、正方形、正三角形、L 形、狭长矩形）的 Faber–Krahn 基频阶梯图（`./img/fig_9_8.png`）

- **插入位置（Exact Location）**：`chap_9.md` 之 `§9.4.4` 小节末段，紧接于 Pleijel 渐近节线域上界定理式 (9.55) 之后。
- **视觉构图与子图布局（Composition & Layout）**：
  单幅宽屏信息图式定量谱阶梯图：
  - 横轴为无量纲**几何等周亏损比（Isoperimetric Quotient）** $\mathcal{Q}(\Omega) := \frac{|\partial\Omega|^2}{4\pi |\Omega|} \in [1.0, 2.8]$（正圆盘恰在最左端端点 $\mathcal{Q} = 1.0$，越往右形状越狭长或越曲折）；纵轴为**面积归一化为 $|\Omega| = \pi$ 时的第一 Dirichlet 特征值** $\lambda_1(\Omega) \in [5.0, 18.0]$。
  - 底部穿过 $(1.0, 5.7832)$ 画一条醒目的金色水平禁戒底线（下方填淡灰色斜纹阴影标注“Faber–Krahn 几何禁戒区：$|\Omega|\lambda_1 < \pi z_{0,1}^2$ 不可能存在任何鼓面！”）。
  - 沿阶梯自左下向右上依次绘制 6 个精确等面积（$|\Omega| = \pi$）代表性平面鼓的数据圆点与垂直能量柱，并在每个数据点正上方直接嵌入按真实比例缩放的该形状鼓面及其归一化基态波幅等高缩略图 $\phi_1(x)$（统一色标）：
    1. **正圆盘 $B_1(0)$**：$\mathcal{Q} = 1.000$，$\lambda_1 = z_{0,1}^2 \approx \mathbf{5.7832}$（全局唯一最低音冠军！）；
    2. **正六边形**：$\mathcal{Q} = \frac{2\sqrt{3}}{\pi} \approx 1.1027$，$\lambda_1 \approx \mathbf{5.9907}$；
    3. **正方形 $(0, \sqrt{\pi})^2$**：$\mathcal{Q} = \frac{4}{\pi} \approx 1.2732$，$\lambda_1 = 2\pi \approx \mathbf{6.2832}$；
    4. **正三角形**：$\mathcal{Q} = \frac{3\sqrt{3}}{\pi} \approx 1.6540$，$\lambda_1 = \frac{4\pi}{\sqrt{3}} \approx \mathbf{7.2552}$；
    5. **标准非凸 L 形域**（3 个小正方形拼块缩放至总面积 $\pi$）：$\mathcal{Q} = \frac{16}{3\pi} \approx 1.6977$，$\lambda_1 = \frac{3}{\pi} \times 9.63972 \approx \mathbf{9.2053}$（因凹角挤压内缩，比同周长凸三角形基频跳升一大截！）；
    6. **$1 : 4$ 狭长矩形带** $(\frac{\sqrt{\pi}}{2} \times 2\sqrt{\pi})$：$\mathcal{Q} = \frac{25}{4\pi} \approx 1.9894$，$\lambda_1 = \pi^2\big(\frac{4}{\pi} + \frac{1}{4\pi}\big) = \frac{17\pi}{4} \approx \mathbf{13.3518}$。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 除正圆、正方形、正三角形、$1:4$ 矩形直接使用解析精确值外，正六边形（外接圆半径 $R_6 = \sqrt{\frac{2\pi}{3\sqrt{3}}}$）与缩放 L 形域（单格边长 $s = \sqrt{\pi/3}$）使用 P2 有限元加密网格算至 5 位有效数字（正六边形 $|\Omega|\lambda_1 \approx 18.8205 \implies \lambda_1 \approx 5.9907$；标准三格 L 形 $|\Omega_0|=3, \lambda_1 \approx 9.63972 \implies$ 面积 $\pi$ 时 $\lambda_1 = \frac{3}{\pi}\times 9.63972 \approx 9.2053$）。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 横轴：无量纲等周比 $\mathcal{Q}(\Omega) = \frac{|\partial\Omega|^2}{4\pi|\Omega|} \ge 1$；纵轴：等面积（$|\Omega|=\pi$）基频 $\lambda_1(\Omega)$。
  - 禁戒线标注：Faber–Krahn 下界 $\lambda_1(B_1) = z_{0,1}^2 \approx 5.7832$（等号唯一锁定圆盘！）。
  - **图注**：**图 9.8** 面积统一固定为 $|\Omega|=\pi$ 的六种平面鼓面基频 $\lambda_1(\Omega)$ 与等周比 $\mathcal{Q}(\Omega)$ 对比阶梯图。随着形状偏离正圆、边界拉长或出现内凹折角，薄膜被迫在窄跨度方向陡峭弯曲，基频一致攀升，直观验证瑞利猜想与 Faber–Krahn 定理。
- **教学目标（Pedagogical Purpose）**：把抽象不等式 $|\Omega|\lambda_1(\Omega) \ge \pi z_{0,1}^2$ 具象为鲜明的几何形状音高排行榜，同时由 L 形与正三角形的对比提醒读者：除周长外，非凸内缩颈部同样会剧烈推高基频。

---

## 图 9.9：Gordon–Webb–Wolpert 两面异形八边形鼓的 7 片等腰直角三角形镜面展开树与 Chapman 三片移植法则（`./img/fig_9_9.png`）

- **插入位置（Exact Location）**：`chap_9.md` 之 `§9.5.2` 小节，紧接于定理 9.7（Gordon–Webb–Wolpert 平面等谱非全等定理）严格证明之后。
- **视觉构图与子图布局（Composition & Layout）**：
  上下两层精密几何拆解构图：
  - **上层 `(a1)–(a2)`（$[0, 3]^2$ 整数格点上的两面异形八边形鼓及七巧板展开对偶树）**：
    - 左图 `(a1)` **双折翼鼓 $\Omega_1$**：在淡灰整数坐标格网 $[0,3]\times[0,3]$ 上绘出八边形外轮廓 `(0,0)->(0,1)->(2,3)->(2,2)->(3,2)->(2,1)->(1,1)->(1,0)`（粗黑实线，标注全部整顶点坐标及最长斜直径 $\operatorname{diam}(\Omega_1) = \sqrt{13} \approx 3.606$ 灰色双箭头标尺）。内部画出分割成 7 块等腰直角三角形瓷砖 $T_1, \dots, T_7$ 的 6 条镜面内缝，严格按母板边类型着色：**斜边 $a$ 用朱红色虚线**、**直角边 $b$ 用皇家蓝虚线**、**直角边 $c$ 用翡翠绿虚线**！在每块三角形重心画圆点并连出三色展开对偶树（清晰呈现从中心 $T_5$ 分出的 $(1, 1, 4)$ 臂长树结构）。
    - 右图 `(a2)` **十字风车鼓 $\Omega_2$**：同比例在 $[0,3]\times[0,3]$ 上绘出八边形外轮廓 `(1,0)->(0,1)->(0,2)->(2,2)->(2,3)->(3,2)->(2,1)->(1,1)`（标注最大直径 $\operatorname{diam}(\Omega_2) = \sqrt{10} \approx 3.162 \neq \sqrt{13}$ 标尺与长 $2$ 的顶横边），内部同样按红 $a$、蓝 $b$、绿 $c$ 画出 $S_1, \dots, S_7$ 的 6 条内缝与对偶树（呈现截然不同的双分叉拓扑结构！）。
  - **下层 `(b)`（Chapman 三片折纸移植规则图解特写）**：聚焦 $\Omega_2$ 左上角的两块相邻瓷砖 $S_1$ 与 $S_3$（共享红斜边 $a$），用直观拼图卡片算式图解式 (9.61) 的第 1、3 行：
    - $v_1 = +u_2 - u_3 + u_4$（在左外竖边 $c$ 上：$u_4|_c=0$ 且 $(u_2 - u_3)|_c = 0 \implies v_1|_c \equiv 0$ 对消归零！）；
    - $v_3 = +u_1 + u_3 + u_5$（跨共享内斜边 $a$ 时：$(+u_2, +u_1)$ 与 $(+u_4, +u_5)$ 原生内缝连续对接，而 $S_1$ 上的 $-u_3$ 与 $S_3$ 上的 $+u_3$ 跨零边 $u_3|_a=0$ 构成 **Schwarz 奇反射光滑延拓**，用跨缝光滑正弦波剖面曲线小插图高亮展示零折痕衔接！）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - $\Omega_1$ 七瓷砖精确顶点（按 `[直角顶点, 边c终点, 边b终点]` 统一母板镜面拉回）：
    $T_1:[(0,0),(0,1),(1,0)]$, $T_2:[(1,1),(0,1),(1,0)]$, $T_3:[(1,1),(0,1),(1,2)]$, $T_4:[(1,1),(2,1),(1,2)]$, $T_5:[(2,2),(2,1),(1,2)]$, $T_6:[(2,2),(2,3),(1,2)]$, $T_7:[(2,2),(2,1),(3,2)]$。
  - $\Omega_2$ 七瓷砖精确顶点：
    $S_1:[(0,2),(0,1),(1,2)]$, $S_2:[(1,1),(0,1),(1,0)]$, $S_3:[(1,1),(0,1),(1,2)]$, $S_4:[(1,1),(2,1),(1,2)]$, $S_5:[(2,2),(2,1),(1,2)]$, $S_6:[(2,2),(2,1),(3,2)]$, $S_7:[(2,2),(2,3),(3,2)]$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 上层标：$\Omega_1\ (|\Omega_1|=3.5,\ |\partial\Omega_1|=6+3\sqrt{2},\ \operatorname{diam}=\sqrt{13})$，$\Omega_2\ (|\Omega_2|=3.5,\ |\partial\Omega_2|=6+3\sqrt{2},\ \operatorname{diam}=\sqrt{10})$；瓷砖 $T_1\sim T_7$，$S_1\sim S_7$；内凹角 $270^\circ$；三色边图例：斜边 $a$（红）、直角边 $b$（蓝）、直角边 $c$（绿）。
  - 下层标：$v_1 = u_2 - u_3 + u_4$，$v_3 = u_1 + u_3 + u_5$，外边界对消 $(u_2 - u_3)|_c = 0$，内缝 Schwarz 奇延拓 $\partial_{\boldsymbol{\nu}}(-u_3)|_a = -\partial_{\boldsymbol{\nu}}(+u_3)|_a$。
  - **图注**：**图 9.9** Gordon–Webb–Wolpert 平面等谱非全等八边形鼓的七巧板镜面展开与三片移植机制。（a1–a2）双折翼鼓 $\Omega_1$ 与十字风车鼓 $\Omega_2$ 在 $[0,3]^2$ 整网格上的精确构造：两者面积、周长与内角集合完全相同但几何直径不等（$\sqrt{13} \neq \sqrt{10}$），红/蓝/绿内缝展示同一等腰直角三角形沿边 $a,b,c$ 的两种非同构展开树；（b）Chapman 移植矩阵局部核验：利用内边差消零外边与零外边 Schwarz 奇反射延拓无损搬运本征波。
- **教学目标（Pedagogical Purpose）**：无需高深李群前置知识，让读者单凭一幅彩色七巧板展开图就能彻底看懂为什么这两面怪鼓不全等却必然拥有完全相同的振动频谱。

---

## 图 9.10：两面等谱异形鼓前 6 阶克拉尼节线模态有限元对比、前 25 阶谱误差验证与合成击鼓声波频谱（`./img/fig_9_10.png`）

- **插入位置（Exact Location）**：`chap_9.md` 之 `§9.5.3` 计算实验室 II 末段，紧接于 `assemble_p2_drum_fem` 二阶有限元核心代码与数值剖析之后（对应 `outline.md` 交付物 `sec09_05_isospectral_drums.py`）。
- **视觉构图与子图布局（Composition & Layout）**：
  上半幅模态画廊 + 下半幅双定量验证面板的大型旗舰综合可视化图件：
  - **上半幅 `(a)`（$2 \times 6$ 两面等谱鼓前 6 阶本征模态与克拉尼节线正面交锋）**：
    - 第 1 行依次排列双折翼鼓 $\Omega_1$ 的第 $k = 1, 2, 3, 4, 5, 6$ 阶归一化本征函数 $\phi_k^{(1)}(x)$；第 2 行正下方对应排列十字风车鼓 $\Omega_2$ 的第 $k = 1, 2, 3, 4, 5, 6$ 阶本征函数 $\phi_k^{(2)}(x)$（统一使用 `RdBu_r` 蓝白红发散色标，克拉尼零值节线 $\{\phi_k = 0\}$ 用 `2.0pt` 纯黑粗线绘制，两个 $270^\circ$ 凹角处可见等值线密集汇聚呈现 $r^{2/3}$ 梯度奇异性！）。
    - 每列共享同一个顶部金色特征值横幅，标出精确到小数点后 5 位、两鼓完全一致的特征值：$k=1: \lambda_1 = 2.53794$，$k=2: \lambda_2 = 3.65551$，$k=3: \lambda_3 = 5.17556$，$k=4: \lambda_4 = 6.53756$，$k=5: \lambda_5 = 7.24808$，$k=6: \lambda_6 = 9.20930$！
  - **左下子图 `(b)`（前 25 阶特征值双鼓一致性与连续基准误差对数图）**：横轴为模态阶数 $k \in \{1, 2, \dots, 25\}$，纵轴为对数相对误差（$10^{-16}$ 至 $10^{-2}$）。绘制两条曲线：
    1. 翠绿色圆点线：对称细分 P2 有限元网格（$m_{\text{sub}} = 24$）下两面鼓之间的离散相对谱差 $\frac{|\lambda_{k,h}(\Omega_1) - \lambda_{k,h}(\Omega_2)|}{\lambda_{k,h}(\Omega_1)}$，平坦躺在 $10^{-14} \sim 10^{-13}$ 机器精度底噪处（验证离散层面的精确代数移植同构！）；
    2. 宝蓝色方块线（对比浅灰色三角形 P1 粗糙网格曲线）：P2 加密网格（辅以凹角局部加密）相对于 Driscoll 高精度连续解析奇异基准值 $\lambda_k^{\text{exact}}$ 的相对误差 $\frac{|\lambda_{k,h} - \lambda_k^{\text{exact}}|}{\lambda_k^{\text{exact}}} < 10^{-5}$，高亮标出 `< 1e-5` 达标红线。
  - **右下子图 `(c)`（高斯鼓槌敲击脉冲响应声波与完全重合的功率谱密度对比）**：分为上下叠排小窗——上窗展示在两面鼓各自中心瓷砖重心处施加窄高斯初速度冲量 $h(x) = \exp(-25|x - x_0|^2)$ 后，按阻尼波动级数 $S(t) = \sum_{k=1}^{25} \frac{\langle h, \phi_k\rangle}{\sqrt{\lambda_k}} e^{-0.015\lambda_k t}\sin(\sqrt{\lambda_k}\,c t)$ 合成的前 $0.15\text{ s}$ 时域声波曲线（因局部敲击位置投影系数 $a_k = \langle h, \phi_k\rangle$ 略有差异，时域包络细节微异）；下窗展示对应的傅里叶对数声强频谱 $|\hat{S}(\omega)|$——$\Omega_1$（实线）与 $\Omega_2$（虚线圆圈）的所有 25 根共振频率尖峰位置**分毫不差严丝合缝重叠在同一频率刻度上**！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 直接采用 `chap_9.md` 正文代码中的 `TILES_DRUM1` 与 `TILES_DRUM2` 坐标表，取 $m_{\text{sub}} = 24$（每块瓷砖 $576$ 个子单元，整鼓共 $4032$ 个六节点 P2 单元，约 $8200$ 个二次自由度），并在对比 Driscoll 连续基准（前 6 阶基准：`2.5379439998, 3.6555097135, 5.1755593562, 6.5375574438, 7.2480778626, 9.2092949984`）时采用 Richardson 外推或凹角分级参数 $\beta = 1.8$ 使连续相对误差全部低于 $10^{-5}$。
  - 声学合成取等效波速 $c = 400\text{ m/s}$（使基频 $f_1 = \frac{c\sqrt{\lambda_1}}{2\pi} \approx 101.4\text{ Hz}$ 恰好落在低音定音鼓真实可听频段！），采样率 $f_s = 44100\text{ Hz}$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 上半幅标：$\Omega_1$（双折翼鼓），$\Omega_2$（十字风车鼓），模态 $k=1,\dots,6$，特征值 $\lambda_k$，节线 $\{\phi_k = 0\}$，$270^\circ$ 凹角奇异区 $r^{2/3}$。
  - 左下子图标：模态序号 $k$，相对误差 $\Delta\lambda_k / \lambda_k$，离散双鼓差 $< 10^{-13}$，连续真值误差 $< 10^{-5}$。
  - 右下子图标：时间 $t\ (\text{ms})$，声压 $S(t)$，频率 $f = \frac{c\sqrt{\lambda}}{2\pi}\ (\text{Hz})$，等谱共振峰完全重合。
  - **图注**：**图 9.10** Gordon–Webb–Wolpert 两面异形等谱鼓的二阶有限元（P2 FEM）全谱验证与声学合成。（a）两面异形鼓前 6 阶共振模态与克拉尼节线对比：每一阶特征值逐位相等，空间驻波形态迥异；（b）前 25 阶特征值的双鼓离散相对误差（$< 10^{-13}$）与连续基准收敛精度（$< 10^{-5}$）；（c）敲击两面鼓合成的声波时域信号与完全重合的共振频率功率谱——直观宣告“你无法仅凭声音听出鼓的形状”。
- **教学目标（Pedagogical Purpose）**：作为全章最高潮的视觉与听觉结晶，用无可辩驳的高精度计算数据、鲜活的克拉尼节线对比与真实物理声学频谱，圆满收官 Mark Kac 世纪之问。
