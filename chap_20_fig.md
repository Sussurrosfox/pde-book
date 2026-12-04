# 第 20 章插图与可视化设计清单（chap_20_fig.md）

本文档与正文 `chap_20.md` 中的 `[图 20.1 占位]` 至 `[图 20.8 占位]` 严格一一对应，提供供后续绘图与科学可视化管线直接复现的完整几何构图、偏微分方程参数、初边值配置及数学符号标注规范（严格遵守全书全局符号契约：边界单位外法向 $\boldsymbol{\nu}$、运动粘性系数 $\nu$、拉普拉斯 $\Delta$、Hölder 指数 $\gamma$）。

---

## 全章插图与可视化汇总总表

| 图号 | 插图标题 | 对应小节与插入位置 | 图件类型 | 推荐绘制方式 |
| :--- | :--- | :--- | :--- | :--- |
| **图 20.1** | 无穷维无散空间动能球面上的正交几何与跨尺度能量传送带 | `§20.1` 粘性应力、雷诺数标度律与能量耗散恒等式（紧接于公式 `(20.8)` 与几何透视框之后） | 几何原理图 + 物理机制图 | Matplotlib 3D / TikZ-SVG 矢量合成（已生成 `./img/fig_20_1.png`） |
| **图 20.2** | Faedo–Galerkin 有限维球投影逼近与二维 vs 三维插值分水岭图解 | `§20.2` Leray（1934）全局弱解与二维临界光滑奇迹（紧接于定理 20.2 证明结束之后） | 几何原理图 | SVG / TikZ 精确解析几何矢量绘图（已生成 `./img/fig_20_2.png`） |
| **图 20.3** | 三维 Navier–Stokes 标度临界相图 $(1/q, 1/p)$、超临界能量鸿沟与 CKN 抛物奇异集覆盖 | `§20.3` 直面千禧年百万美元难题：三维超临界标度鸿沟与部分正则性（紧接于定理 20.4 几何策略与讨论之后） | 几何原理图 | Matplotlib 高精度二维相图 + 3D 抛物柱透视图（已生成 `./img/fig_20_3.png`） |
| **图 20.4** | 无滑移固壁普朗特边界层（$\delta \sim \mathrm{Re}^{-1/2}$）、逆压梯度涡量创生与边界层分离机制 | `§20.4` 粘性消失极限的背叛（紧接于公式 `(20.24)` 与物理洞察框之后） | 物理机制图 + 几何原理图 | Matplotlib 解析流线与速度剖面矢量合成（已生成 `./img/fig_20_4.png`） |
| **图 20.5** | 圆柱绕流数值模拟对比——$\mathrm{Re}=20$ 对称定常双回流泡 vs $\mathrm{Re}=150$ 对称自发破缺卡门涡街 | `§20.4` 粘性消失极限的背叛（紧接于定理 20.5 讨论与卡门涡街物理机制之后） | 数值模拟可视化 | Python（RK2 FFT 投影 + Brinkman 惩罚求解器）+ SVG 矢量合成（已生成 `./img/fig_20_5.png`） |
| **图 20.6** | 三维 Kolmogorov $k^{-5/3}$ 正向能量瀑布 vs 二维衰减湍流逆向能量级串伪谱模拟与能谱验证 | `§20.4` 粘性消失极限的背叛（紧接于命题 20.2 Onsager 反常耗散证明结束之后） | 数值模拟可视化 + 物理机制图 | Python（$512^2$ 去混淆傅里叶伪谱法）+ Wolfram/SVG 双对数能谱图（已生成 `./img/fig_20_6.png`） |
| **图 20.7** | 凸积分（Convex Integration）多尺度几何——从均匀 Beltrami 波碰壁到空间间歇性射流管束 | `§20.5` 现代前沿震荡：凸积分与弱解非唯一性（紧接于 Albritton–Brué–Colombo 前沿评述之后） | 几何原理图 | Mathematica 3D 投影 + Python ABC 纹理 + SVG 管束渲染（已生成 `./img/fig_20_7.png`） |
| **图 20.8** | MAC 交错网格离散无散拓扑与 Chorin–Temam 算子分裂正交投影几何 | `§20.5` 现代前沿震荡：凸积分与保结构投影计算（紧接于二维伪谱算法代码之后） | 几何原理图 | Mathematica 3D 投影 + SVG 网格拓扑与流形正交投影矢量图（已生成 `./img/fig_20_8.png`） |

---

## 图 20.1：无穷维无散空间动能球面上的正交几何与跨尺度能量传送带（`./img/fig_20_1.png`）

- **插入位置（Exact Location）**：`chap_20.md` 的 `§20.1.3` 节，紧接于无散投影演化方程 `(20.8)` 及 `> **【几何透视：无穷维动能球面上的切向传送带与径向耗散陷阱】**` 引用块下方。
- **视觉构图与子图布局（Composition & Layout）**：
  采用左右 $1 \times 2$ 双联子图横向对比构图（画幅比例 $16:7$，白底高对比度出版级配色）：
  - **子图 (a) 无穷维无散空间 $H = L^2_\sigma(\Omega)$ 中的等动能同心球面与螺旋耗散流**：绘制两个半透明同心三维球面表征等动能超曲面 $\mathbb{S}_{E_0}$（外球，浅冰蓝渐变，半径 $R_0 = \sqrt{2E_0}$）与 $\mathbb{S}_{E_1}$（内球，浅灰蓝，半径 $R_1 < R_0$）。将竖直北极轴定义为低波数含能模态轴 $\hat{\mathbf{u}}(\xi_{\text{low}})$，水平赤道平面定义为高波数微尺度耗散模态平面 $\hat{\mathbf{u}}(\xi_{\text{high}})$。在北极附近球面上取状态点 $\mathbf{u}$，从该点画出三支醒目三维矢量箭头：（1）宝蓝色切向长箭头 $-\mathbb{P}[(\mathbf{u}\cdot\nabla)\mathbf{u}]$，**严格贴合球面切平面**（加直角正交符号标明与径向位置向量 $\mathbf{u}$ 垂直：$b(\mathbf{u},\mathbf{u},\mathbf{u}) = 0$），指向赤道高波数区；（2）绯红色内法向箭头 $\nu\mathbb{P}\Delta\mathbf{u}$，向球心方向刺入球面内部（在北极处极短，越靠近赤道高波数区 $-\nu|\xi|^2$ 越长！）；（3）深紫色合成真实演化轨迹曲线 $\mathbf{u}(t)$，从外球北极附近出发，先贴近外球面螺旋扫向赤道，抵达高波数赤道带后急剧向球心内缩跌落至内球面 $\mathbb{S}_{E_1}$。
  - **子图 (b) 物理空间两种极端流态的几何对照（上下分栏）**：上半栏绘圆管 **Hagen–Poiseuille 定常层流**截面，画出红色抛物线轴向速度剖面 $w(r) = \frac{G}{4\nu}(R^2-r^2)$ 与径向梯度方向 $\nabla w \perp \mathbf{u}$，标注 $(\mathbf{u}\cdot\nabla)\mathbf{u} \equiv \mathbf{0}$；下半栏绘一根三维**拉伸涡管**，流线绕管轴螺旋收缩，管半径从 $r_1$ 被轴向应变拉细至 $r_2 < r_1$，颜色从暖橙渐变为炽白高亮，直观展现面积缩小迫使涡量模长 $|\boldsymbol{\omega}|$ 倍增，从而引爆粘性耗散率 $-\nu\|\boldsymbol{\omega}\|_{L^2}^2$。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a) 示意螺旋轨迹参数方程（在三维代理坐标 $(X,Y,Z) = (\text{高频模 }1, \text{高频模 }2, \text{低频模})$ 中）：取初始半径 $R_0 = 1.0$，极角演化 $\theta(t) = 0.15 + 1.35\tanh(1.2 t)$（模拟非线性切向级串从北极 $\theta\approx 0$ 推向赤道 $\theta\approx\pi/2$），方位角 $\varphi(t) = 5.0 t$，径向能量衰减满足 $\frac{dR}{dt} = -\nu_{\text{eff}}(1 + 25\sin^2\theta(t))R$（取 $\nu_{\text{eff}} = 0.015,\ t \in [0, 3.5]$），精确体现“低频切向滑行几乎不掉半径、高频赤道处半径骤降”的物理精髓。
  - 子图 (b) 圆管半径 $R = 1$，抛物线 $w(r) = 1 - r^2\ (r \in [-1,1])$；涡管曲面采用旋转双曲面收缩半径 $a(z) = 0.45 e^{-0.35 z}\ (z \in [0, 3])$，表面缠绕螺旋涡线 $(a(z)\cos(6z), a(z)\sin(6z), z)$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 (a) 坐标轴与流形标注：`低波数大尺度轴 $|\xi| \sim L^{-1}$`、`高波数微尺度平面 $|\xi| \gg L^{-1}$`、球面标注 `$\mathbb{S}_{E_0} : \frac{1}{2}\|\mathbf{u}\|_{L^2}^2 = E_0$`、正交框标注 `$\langle \mathbb{P}[(\mathbf{u}\cdot\nabla)\mathbf{u}], \mathbf{u}\rangle_{L^2} = 0$`、径向耗散标注 `$-\nu\|\boldsymbol{\omega}\|_{L^2}^2$`。
  - 子图 (b) 标注：`$w(r) = \frac{G}{4\nu}(R^2-r^2)$`、`管壁无滑移 $\mathbf{u}|_{\partial\Omega}=\mathbf{0}$`、`单位外法向 $\boldsymbol{\nu}$`、`涡拉伸 $(\boldsymbol{\omega}\cdot\nabla)\mathbf{u} \implies |\boldsymbol{\omega}| \uparrow$`。
  - **完整图注**：`图 20.1 不可压缩 Navier–Stokes 方程的能量耗散几何。(a) 在无散 Hilbert 空间 $H = L^2_\sigma(\Omega)$ 中，非线性对流算子 $-\mathbb{P}[(\mathbf{u}\cdot\nabla)\mathbf{u}]$ 处处严格相切于等动能球面，仅充当将能量从低波数搬运至高波数的零损耗传送带，唯独粘性项 $\nu\mathbb{P}\Delta\mathbf{u}$ 提供指向球心的耗散分量；(b) Hagen–Poiseuille 层流（对流正交熄灭）与三维涡管拉伸增强拟涡能耗散 $-\nu\|\boldsymbol{\omega}\|_{L^2}^2$ 的物理对比。`
- **教学目标（Pedagogical Purpose）**：让读者在接触任何复杂不等式之前，一眼建立起“非线性项绝不吃掉能量、只负责跨尺度切向搬运，粘性项在微尺度末端守株待兔完成焦耳热转化”的核心几何物理图像。

---

## 图 20.2：Faedo–Galerkin 有限维球投影逼近与二维 vs 三维插值分水岭图解（`./img/fig_20_2.png`）

- **插入位置（Exact Location）**：`chap_20.md` 的 `§20.2.3` 节，紧接于 **定理 20.2（二维 Navier–Stokes 全局存在唯一性与光滑性定理）** 证明完毕之后。
- **视觉构图与子图布局（Composition & Layout）**：
  采用左右 $1 \times 2$ 双联构图（画幅比例 $16:7.5$）：
  - **子图 (a) Faedo–Galerkin 有限维投影与 Aubin–Lions 紧性漏斗**：绘出无穷维能量球 $B_{\sqrt{2E_0}}(0) \subset H$ 的剖面，内部嵌套一个倾斜平直圆盘表示 Stokes 本征基张成的 $m$ 维光滑子空间 $V_m = \operatorname{span}\{\mathbf{w}_1,\dots,\mathbf{w}_m\}$。画出初值正交投影点 $\mathbf{u}_m(0) = P_m\mathbf{u}_0$，以及严格被困在有限维圆盘边界内的光滑 ODE 轨道 $\mathbf{u}_m(t)$（标注 $b(\mathbf{u}_m,\mathbf{u}_m,\mathbf{u}_m)=0 \implies \|\mathbf{u}_m(t)\|_H \le \|\mathbf{u}_0\|_H$）。在右侧辅以 Gelfand 三空间嵌入链图标 $V \Subset H \hookrightarrow V'$，展示空间紧性（压制高频空间波纹）与时间导数 $L^{4/3}_t V'$ 等度连续性（压制时间高频闪烁）如何合围萃取出强收敛极限 $\mathbf{u}_m \to \mathbf{u} \text{ in } L^2(0,T; H)$。
  - **子图 (b) 二维 Ladyzhenskaya 正交射线投影 vs 三维插值失控对照**：上半区展示二维平面 $\mathbb{R}^2$ 上紧支涡斑 $|u(x_1,x_2)|$，过峰值点 $(x_1, x_2)$ 画出水平蓝色积分射线（给出上界边墙函数 $F_1(x_2) = \int_{\mathbb{R}} |u||\partial_1 u|\,ds_1$）与铅直橙色积分射线（给出底墙函数 $F_2(x_1) = \int_{\mathbb{R}} |u||\partial_2 u|\,ds_2$），矩形面积乘积直接锁定 $\|u\|_{L^4}^4 \le \frac{1}{2}\|u\|_{L^2}^2\|\nabla u\|_{L^2}^2$，右侧绿色锁扣标注 `Grönwall 放大因子 $\propto \|\nabla\mathbf{u}_1\|_{L^2}^2 \in L^1_t$（闭合！）`；下半区展示三维立方体 $\mathbb{R}^3$ 中多出一维自由度导致插值权重倾斜为 $\|u\|_{L^4} \lesssim \|u\|_{L^2}^{1/4}\|\nabla u\|_{L^2}^{3/4}$，右侧红色断裂锁链标注 `Young 吸收后弹出 $\|\nabla\mathbf{u}_1\|_{L^2}^4 \notin L^1_t$（防线崩断！）`。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (b) 二维测试函数曲面投影采用解析双峰局部光滑场 $u(x_1, x_2) = \exp\!\big(-(x_1^2 + 1.5 x_2^2)\big) + 0.6\exp\!\big(-2((x_1-0.8)^2 + (x_2-0.5)^2)\big)$，定义域 $[-2.5, 2.5]^2$，在背板和侧板上真实数值积分绘出边缘包络曲线 $F_1(x_2)$ 与 $F_2(x_1)$ 的阴影面积。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 (a) 标注：`$V_m = \operatorname{span}\{\mathbf{w}_1,\dots,\mathbf{w}_m\}$`、`$\mathbf{u}_m(0) = P_m\mathbf{u}_0$`、`$V \Subset H \hookrightarrow V'$`、`Aubin–Lions 强收敛 $L^2(0,T; H)$`。
  - 子图 (b) 标注：二维 `$n=2:\ \|u\|_{L^4} \le 2^{-1/4}\|u\|_{L^2}^{1/2}\|\nabla u\|_{L^2}^{1/2} \implies \int_0^T \|\nabla\mathbf{u}_1\|_{L^2}^2\,dt < \infty$`；三维 `$n=3:\ \|u\|_{L^4} \le C\|u\|_{L^2}^{1/4}\|\nabla u\|_{L^2}^{3/4} \implies \int_0^T \|\nabla\mathbf{u}_1\|_{L^2}^4\,dt = \;?$`。
  - **完整图注**：`图 20.2 Leray 弱解构造与维数分水岭。(a) Stokes 谱投影将动力学限制在有限维能量闭球内，再借 Aubin–Lions 引理实现强收敛穿越非线性极限；(b) 二维正交射线积分使 $L^4$ 范数均匀平分 $L^2$ 与 $\dot{H}^1$ 权重，令唯一性 Grönwall 指数精确匹配粘性耗散积分，而三维梯度权重升至 $3/4$ 诱发四次幂失控。`
- **教学目标（Pedagogical Purpose）**：把抽象泛函分析中的 Galerkin 紧性步骤和二维/三维可积性指数从 $\mathbf{2}$ 到 $\mathbf{4}$ 的戏剧性跳变转化为过目不忘的几何视觉对比。

---

## 图 20.3：三维 Navier–Stokes 标度临界相图 $(1/q, 1/p)$、超临界能量鸿沟与 CKN 抛物奇异集覆盖（`./img/fig_20_3.png`）

- **插入位置（Exact Location）**：`chap_20.md` 的 `§20.3.4` 节，紧接于 **定理 20.4（Caffarelli–Kohn–Nirenberg 部分正则性定理）** 的几何策略与物理结论讨论之后。
- **视觉构图与子图布局（Composition & Layout）**：
  采用左右 $1 \times 2$ 双联精密分析图（画幅比例 $16:7.5$）：
  - **子图 (a) 三维时空 Lebesgue 范数 $L^p_t L^q_x(\mathbb{R}^3\times(0,T))$ 标度罗盘相图**：横轴为空间可积性倒数 $1/q \in [0, 1/2]$，纵轴为时间可积性倒数 $1/p \in [0, 1]$。
    1. 画出斜率为 $-3/2$ 的金色粗实线——**临界 Prodi–Serrin 直线** $\frac{2}{p} + \frac{3}{q} = 1$（连接纵轴端点 $(0, 1/2)$ 即 $L^2_t L^\infty_x$、对角星标点 $(1/5, 1/5)$ 即 $L^5_{t,x}$、$(1/6, 1/4)$ 即 $L^4_t L^6_x$，直至横轴绿色实心菱形端点 $(1/3, 0)$ 即 **ESS 端点 $L^\infty_t L^3_x$**）。直线左下方涂淡翡翠绿底色，标注**次临界安全区（Subcritical，$\lambda \to 0$ 范数缩减归零）**。
    2. 画出平行的深红色粗实线段——**三维已知 Leray 能量先验插值线** $\frac{2}{p} + \frac{3}{q} = \frac{3}{2}$（连接 $(1/2, 0)$ 即动能界 $L^\infty_t L^2_x$、对角圆点 $(3/10, 3/10)$ 即局部能量关键点 $L^{10/3}_{t,x}$、直至 $(1/6, 1/2)$ 即耗散 Sobolev 界 $L^2_t L^6_x$）。临界线右上方涂浅珊瑚红底色，标注**超临界危险区（Supercritical，$\lambda^{-1/2}$ 放大失控）**。
    3. 在两条平行线之间绘双向醒目红色鸿沟箭头，标注 `超临界天堑：缺失 $1/2$ 阶导数（缩放因子 $\lambda^{-1/2}$）`；右上角嵌入一个小巧的 `二维 $n=2$ 对比框`，展示二维下能量线段 $\frac{2}{p}+\frac{2}{q}=1$（连接 $L^\infty_t L^2_x$、$L^4_{t,x}$）与临界线**100% 重合**！
  - **子图 (b) 四维时空（降维投影为 $(x_1, x_2, t)$ 三维视景）中的 CKN 抛物柱覆盖与被禁止的奇异曲线**：纵向为时间轴 $t$，水平面为空间 $(x_1, x_2)$。在左侧用红色半透明虚线画一条假想的随时间连续游走的“龙卷风奇异涡芯曲线” $\gamma(t) = (x(t), t)$，并打上醒目的红色禁止大叉 `$\times$ 禁止！（$\mathcal{P}^1(\gamma) > 0$ 违背 CKN 定理）`；在右侧绘制稀疏离散的分形 Cantor 尘埃奇异点集 $\mathcal{S}$，每个奇点被扁平矮胖的向过去张开的抛物柱体 $Q_{r_i}(x_i, t_i) = B_{r_i}(x_i) \times (t_i - r_i^2, t_i)$（宽为 $2r_i$，高为极薄的 $r_i^2$！）包裹，标注尺度不变局部耗散判据 $\frac{1}{r}\iint_{Q_r}|\nabla\mathbf{u}|^2 < \varepsilon_{\mathrm{CKN}}$ 与 $\mathcal{P}^1(\mathcal{S}) = 0$。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a) 精确线性轨迹：临界线 $y_{\text{crit}}(x) = \frac{1}{2}(1 - 3x),\ x \in [0, 1/3]$；Leray 能量线 $y_{\text{energy}}(x) = \frac{1}{2}\big(\frac{3}{2} - 3x\big),\ x \in [1/6, 1/2]$；对角线 $y = x$ 虚线交点精确标在 $(0.2, 0.2)$ 与 $(0.3, 0.3)$。
  - 子图 (b) 抛物柱几何尺寸展示：取三个不同尺度半径 $r_1 = 0.35,\ r_2 = 0.22,\ r_3 = 0.14$，严格按高度 $h_i = r_i^2 = 0.1225,\ 0.0484,\ 0.0196$ 画出扁圆柱体，让读者直观看到当 $r \ll 1$ 时抛物柱在时间方向远比欧氏球扁平（为什么时空总抛物维数是 $3+2=5$！）。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 横轴 `$1/q$（空间可积性倒数）`，纵轴 `$1/p$（时间可积性倒数）`；关键点标注 `$L^\infty_t L^3_x\text{ (ESS)}$`、`$L^5_{t,x}$`、`$L^{10/3}_{t,x}$`、`$L^\infty_t L^2_x$`、`$L^2_t L^6_x$`；右图抛物柱标注 `$Q_r(x_0,t_0) = B_r(x_0)\times(t_0-r^2, t_0)$`、`$\mathcal{P}^1(\mathcal{S}) = 0$`。
  - **完整图注**：`图 20.3 千禧年大奖难题的标度几何诊断与 CKN 部分正则性。(a) 三维时空标度相图 $(1/q, 1/p)$：临界 Prodi–Serrin 线 $\frac{2}{p}+\frac{3}{q}=1$ 与大自然提供的 Leray 能量线 $\frac{2}{p}+\frac{3}{q}=\frac{3}{2}$ 之间横亘着 $\lambda^{-1/2}$ 的超临界鸿沟（右上插图显示二维下两线精确重合）；(b) Caffarelli–Kohn–Nirenberg 定理用扁平抛物柱覆盖证明奇异集 $\mathcal{P}^1(\mathcal{S})=0$，彻底排除了任何连续游走奇异涡线的存在。`
- **教学目标（Pedagogical Purpose）**：一张图看懂千禧年难题到底难在哪里（两条直线的平行错位），以及抛物尺度 $dt \sim dx^2$ 如何塑造五维时空分形几何并排除一维奇异线。

---

## 图 20.4：无滑移固壁普朗特边界层（$\delta \sim \mathrm{Re}^{-1/2}$）、逆压梯度涡量创生与边界层分离机制（`./img/fig_20_4.png`）

- **插入位置（Exact Location）**：`chap_20.md` 的 `§20.4.1` 节，紧接于壁面涡量通量公式 `(20.24)` 及 `> **【物理洞察：壁面切向压力梯度就是全宇宙的“涡量印刷机”！】**` 引用块之后。
- **视觉构图与子图布局（Composition & Layout）**：
  单幅宽屏精细流体物理机制剖面图（画幅比例 $16:7$，法向尺度作清晰教学放大）：
  - 底部绘制一道平滑凸起的深灰色固体翼型/圆柱上壁面曲线 $\partial\Omega$（下方打斜线阴影表示刚壁内部），在壁面上垂直向下（指向刚体内部，即流体区域 $\Omega$ 的外部！）画出**边界单位外法向量 $\boldsymbol{\nu}$**，沿壁面切向画出弧长坐标 $x$。
  - 沿流向从左至右依次选定四个特征法向站位 $x_1 < x_2 < x_{\text{sep}} < x_4$，绘制四组边界层切向速度剖面 $u(x_i, y)$、流线簇与底层背景涡量染色带：
    1. **站位 $x_1$（迎风顺压加速区 $\partial_x p < 0$）**：流线贴壁收敛，速度剖面紧贴壁面从 $0$ 陡峭单调爬升至外流滑移速度 $U_e(x_1)$（壁面剪应力 $\partial_y u|_{y=0} > 0$ 极大），壁面以顺时针负涡量刷涂薄层；
    2. **站位 $x_2$（压力极小点/拐点过渡区 $\partial_x p \gtrsim 0$）**：减速开始，速度剖面出现拐点 $\partial_y^2 u > 0$；
    3. **站位 $x_{\text{sep}}$（普朗特分离点 Separation Point）**：速度剖面在壁面处与法线**垂直相切**（壁面剪应力精确归零：$\partial_y u(x_{\text{sep}}, 0) = 0$），高亮金黄色星标；
    4. **站位 $x_4$（背风逆压回流分离区 $\partial_x p > 0$）**：壁面涡量印刷机向流体内部猛烈注入逆时针正涡量（画红色向上扩散箭头标注 $\nu\partial_{\boldsymbol{\nu}}\omega = \partial_x p > 0$），贴壁底层速度变为**向左倒流的蓝色负速度瓣**（$u < 0$），零速度分界线与主流流线被底层回流泡高高顶起，脱离壁面卷成自由剪切涡片抛入主流！
  - 在壁面最贴近处用放大镜虚线框标出双层嵌套厚度：外层为厚度 $\delta_P \sim L\,\mathrm{Re}^{-1/2}$ 的**普朗特边界层**，最底层紧贴壁面涂一道极细亮紫色带标出厚度 $\delta_K \sim L\,\mathrm{Re}^{-1}$ 的 **Kato 耗散亚层 $\Gamma_{c\nu}$**！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 壁面几何曲线采用局部抛物拱形 $y_w(x) = 0.25(1 - (x/2.5)^2)\ (x \in [-2.0, 2.5])$，法向偏移坐标 $\eta = y - y_w(x) \in [0, 0.8]$。
  - 四站位无量纲边界层速度剖面采用经典 **Falkner–Skan / Pohlhausen 四次多项式族**精确生成：$U(\eta; \Lambda) = U_e \big[ (2\tilde{\eta} - 2\tilde{\eta}^3 + \tilde{\eta}^4) + \frac{\Lambda}{6}\tilde{\eta}(1 - \tilde{\eta})^3 \big]$（$\tilde{\eta} = \min(\eta/\delta, 1)$），其中形状压力梯度参数 $\Lambda = -\frac{\delta^2}{\nu U_e}\partial_x p^E$ 依次取：$\Lambda_1 = +6$（顺压饱满）、$\Lambda_2 = -4$（减速拐点）、$\Lambda_{\text{sep}} = -12$（精确分离点 $\partial_\eta U|_{\eta=0} = \frac{U_e}{\delta}(2 + \Lambda/6) = 0$！）、$\Lambda_4 = -20$（显著底层负向回流 $U < 0$）！所有曲线科学真实、平滑可导。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 区域与向量标注：`流体域 $\Omega$`、`固壁 $\partial\Omega$（无滑移 $\mathbf{u}^\nu|_{\partial\Omega}=\mathbf{0}$）`、`单位外法向 $\boldsymbol{\nu}$`、`外流欧拉滑移 $U_e(x)$`、`普朗特层 $\delta \sim \mathrm{Re}^{-1/2}$`、`Kato 亚层 $\Gamma_{c\nu}\ (\sim \mathrm{Re}^{-1})$`。
  - 物理机制标注：`顺压区 $\partial_x p < 0$`、`分离点 $\partial_y u|_{y=0}=0$`、`逆压区 $\partial_x p > 0$（壁面泵入异号涡量 $-\nu\partial_y\omega|_{y=0} = -\partial_x p$）`、`回流泡（Reverse Flow）`。
  - **完整图注**：`图 20.4 普朗特边界层分离与壁面涡量创生机制。在紧贴无滑移固壁厚度 $\delta \sim \mathrm{Re}^{-1/2}$ 的薄层内，背风侧逆压梯度 $\partial_x p > 0$ 驱动壁面向流体扩散注入异号涡量，刹停并倒推底层低动量流体形成回流楔，迫使边界层剥离固壁并将高强度涡片抛入外流；底层同时标示出定理 20.5 判定无粘极限收敛与否的 $O(\nu)$ 级 Kato 亚层。`
- **教学目标（Pedagogical Purpose）**：彻底打通“无滑移边界条件 $\to$ 壁面涡量通量公式 `(20.24)` $\to$ 逆压梯度回流 $\to$ 达朗贝尔悖论终结与分离失速”的完整物理-分析因果链。

---

## 图 20.5：圆柱绕流数值模拟对比——$\mathrm{Re}=20$ 对称定常双回流泡 vs $\mathrm{Re}=150$ 对称自发破缺卡门涡街（`./img/fig_20_5.png`）

- **插入位置（Exact Location）**：`chap_20.md` 的 `§20.4.1` 节末尾，紧接于 **定理 20.5（Kato 零粘性极限等价耗散判据）** 的评述及卡门涡街 Hopf 分岔物理讨论之后。
- **视觉构图与子图布局（Composition & Layout）**：
  采用左侧上下两行流场全幅云图 + 右侧升阻力时间序列对比的组合构图（画幅比例 $16:8.5$，涡量色表选用发散型红白蓝色标 `RdBu_r`：负涡量顺时针为深蓝，零涡量主流背景为纯白，正涡量逆时针为深红）：
  - **子图 (a) $\mathrm{Re} = 20$（定常层流附着双涡泡态）**：左侧灰黑色实心圆表示刚性圆柱（圆心 $(0,0)$，直径 $D=1$，圆周标注外法向 $\boldsymbol{\nu}$ 与无滑移 $\mathbf{u}=\mathbf{0}$）。来流自左向右均匀吹入，上下表面剪切层平滑包裹圆柱，在圆柱背风侧 $x \in [0.5, 1.42]$ 围出**上下严格镜像对称的一对稳态闭合回流涡泡（Föppl 双涡对）**，叠加黑色精细等流函数流线（清晰勾勒出尾迹驻点与分界流线 $y=0$）。
  - **子图 (b) $\mathrm{Re} = 150$（超临界 Hopf 分岔后周期脱落卡门涡街态）**：圆柱上下边界层交替剥离卷起，在下游 $x \in [0.5, 16]$ 排列成两列交错行进的浓烈正（红）负（蓝）涡核串，涡核之间由纤细拉伸的涡丝桥连接；叠加瞬时流线与被动染色示踪粒子条纹线（Streaklines），展现经典的交错卷曲波浪云街。
  - **子图 (c) 无量纲升力系数 $C_L(t)$ 与阻力系数 $C_D(t)$ 演化曲线**：横轴为对流无量纲时间 $t^* = U_\infty t / D \in [0, 120]$。展示 $\mathrm{Re}=20$ 时 $C_L(t) \equiv 0$、$C_D \approx 2.05$ 平直收敛；而 $\mathrm{Re}=150$ 时经微小初始扰动后，$C_L(t)$ 经历线性指数增长阶段并饱和于振幅 $\approx \pm 0.52$、无量纲脱落频率 Strouhal 数 $\mathrm{St} = f D / U_\infty \approx 0.183$ 的完美正弦极限环振荡（同时 $C_D(t)$ 以二倍频 $2\mathrm{St}$ 微幅脉动）！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 控制方程：二维无外力不可压缩 Navier–Stokes 方程 $\partial_t\mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} - \frac{1}{\mathrm{Re}}\Delta\mathbf{u} + \nabla p = \mathbf{0},\ \nabla\cdot\mathbf{u}=0$（以圆柱直径 $D=1$、远场来流速度 $U_\infty = 1$ 无量纲化，分别取 $\nu_1 = 1/20 = 0.05$ 与 $\nu_2 = 1/150 \approx 0.00667$）。
  - 计算域与网格：矩形长通道 $[-6D, 20D] \times [-6D, 6D]$，中心圆柱 $\{(x_1,x_2) : x_1^2+x_2^2 \le (0.5)^2\}$。采用浸入边界/惩罚投影 MAC 交错网格（分辨率 $1040 \times 480$，$h = 0.025$，时间步 $\Delta t = 0.004$）或 D2Q9 BGK/MRT 晶格玻尔兹曼（LBM）求解器。
  - 初边值与破缺触发：左入口 $\mathbf{u} = (1, 0)^\top$，上下远场自由滑移，右出口对流无反射边界 $\partial_t\mathbf{u} + U_\infty\partial_1\mathbf{u} = \mathbf{0}$，圆柱壁面无滑移 $\mathbf{u} = \mathbf{0}$；在 $t^* \in [0, 2]$ 施加短暂微小横向体积微扰 $u_2^{\text{pert}} = 0.02\sin(\pi t^*/2)e^{-r^2}$ 以加速越过不稳定鞍点，采样时刻均为充分演化稳态/周期极限环时刻 $t^* = 120$，涡量色标截断范围 $\omega \in [-4.0, +4.0]$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图标题：`(a) 定常对称双回流泡 ($\mathrm{Re} = 20 < \mathrm{Re}_c \approx 47$)`、`(b) 对称自发破缺与周期卡门涡街 ($\mathrm{Re} = 150,\ \mathrm{St} \approx 0.183$)`、`(c) 升力系数 $C_L(t^*)$ 与阻力系数 $C_D(t^*)$ 极限环饱和`。
  - 色棒标签：`无量纲标量涡量 $\omega = \partial_1 u_2 - \partial_2 u_1$`；坐标轴 `$x_1/D$`、`$x_2/D$`。
  - **完整图注**：`图 20.5 二维圆柱绕流从定常对称态向卡门涡街的 Hopf 分岔演化（对应 §20.5 投影法计算实验）。(a) $\mathrm{Re}=20$ 时粘性扩散足以稳住尾迹，形成镜像对称的闭合回流泡（升力恒为零）；(b) $\mathrm{Re}=150$ 时对称定常解失稳，上下普朗特边界层交替剥离脱落，生成正负涡核交错排列的卡门涡街；(c) 升力系数由零分岔进入频率 $\mathrm{St} \approx 0.183$ 的稳定极限环振荡。`
- **教学目标（Pedagogical Purpose）**：用震撼的真实 CFD 数值流场直观兑现“边界层分离如何打破前后对称制造压差阻力”与“对称偏微分方程如何通过 Hopf 分岔自发涌现时间周期斑图”。

---

## 图 20.6：三维 Kolmogorov $k^{-5/3}$ 正向能量瀑布 vs 二维衰减湍流逆向能量级串伪谱模拟与能谱验证（`./img/fig_20_6.png`）

- **插入位置（Exact Location）**：`chap_20.md` 的 `§20.4.3` 节末尾，紧接于 **命题 20.2（Constantin–E–Titi 粗糙欧拉场能量守恒定理 / Onsager $C^{0,1/3}$ 阈值证明）** 结束之后。
- **视觉构图与子图布局（Composition & Layout）**：
  采用左一右三（左半幅双对数能谱对比图 + 右半幅 $1 \times 3$ 时间序列涡量场快照）的综合出版布局（画幅比例 $16:7.5$）：
  - **子图 (a) 三维 vs 二维湍流双对数径向动能谱 $\log_{10} E(k) - \log_{10} k$ 理论与实测同框图**：
    1. 上方绘制蓝色曲线簇表征**三维各向同性湍流正向能量瀑布**：能量在低波数含能峰 $k_L \approx 3$ 注入，沿黑色基准虚线斜率 **$k^{-5/3}$**（标注 `Kolmogorov 正向能量级串 $E(k) = C_K\varepsilon^{2/3}k^{-5/3}$`，配向右红色能量流箭头 $\Pi_E = +\varepsilon > 0$）跨越惯性区，最终在 Kolmogorov 耗散波数 $k_\eta = \eta^{-1} \sim \mathrm{Re}^{3/4}$ 处呈指数悬崖跌落；同步标出对应物理空间正则性阈值 `Onsager 临界点 $\gamma = 1/3$`。
    2. 下方绘制橙红色实测伪谱曲线表征**二维湍流 Kraichnan 双向瀑布**：在特征注入/初始峰值波数 $k_f = 24$ 两侧分裂为两条截然不同的幂律斜坡——左侧 $k \in [2, 20]$ 沿斜率 **$k^{-5/3}$** 向大尺度攀升（配向左粗箭头标注 `逆向能量级串 $\Pi_E < 0$`），右侧 $k \in [28, 140]$ 沿陡峭斜率 **$k^{-3}$** 向微尺度倾泻（配向右箭头标注 `正向拟涡能级串 $E(k) \sim \eta_Z^{2/3}k^{-3}$`）！
  - **子图 (b)–(d) 二维周期环面 $\mathbb{T}^2 = [0, 2\pi)^2$ 衰减湍流自组织逆向凝聚三时刻涡量快照**：
    - `(b) t = 0.5`：满屏密集杂乱的数百个微尺度正负小涡斑（初始窄带随机相位涡场）；
    - `(c) t = 5.0`：同号小涡旋通过螺旋缠绕不断合并变大，同时向高波数拉伸甩出极细的丝状涡尾（对应正向拟涡能级串！）；
    - `(d) t = 25.0`：逆向能量级串完成终极凝聚，全流场只剩下一对横跨整个周期盒的巨型相干正负**偶极涡（Dipole Vortex，微缩版木星大红斑！）**平稳游弋，背景细丝已被微粘性彻底抹净。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 二维伪谱模拟完全调用正文 `§20.5.3` 给出的 `solve_2d_ns_turbulence_pseudospectral` 算法：空间域 $[0, 2\pi)^2$，网格分辨率 $N \times N = 512 \times 512$（Orszag $2/3$ 去混淆截断波数 $k_{\text{cut}} = 170$），粘性系数 $\nu = 5 \times 10^{-5}$（或超粘性 $-\nu_4 \Delta^4\omega,\ \nu_4 = 10^{-14}$ 以进一步拉宽 $k^{-3}$ 谱段），时间步 $\Delta t = 10^{-3}$。
  - 可复现窄带随机初值：在傅里叶空间设定初始能谱包络 $E_0(k) = c_0 \frac{k^6}{(k + k_0)^{18}}\ (k_0 = 12)$，赋予均匀分布独立随机相位 $\theta_\xi \sim \mathrm{Uniform}[0, 2\pi)$（满足共轭对称 $\hat{\omega}(-\xi) = \overline{\hat{\omega}(\xi)}$ 使物理场为实数），归一化初始总动能 $\frac{1}{2}\|\mathbf{u}_0\|_{L^2}^2 = 1.0$。在 $t = 0.5, 5.0, 25.0$ 提取物理空间涡量 $\omega(x_1, x_2, t)$（采用感知均匀涡量色表 `icefire` 或 `seismic`）及时间平均径向能谱 $E(k)$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 能谱坐标轴：横轴 `波数 $k = |\xi|$（对数刻度）`，纵轴 `径向动能谱 $E(k)$（对数刻度）`；斜率三角标 `$-5/3$`、`$-3$`；分界虚线 `$k_f$`、`$k_\eta = (\varepsilon/\nu^3)^{1/4}$`。
  - 快照标题：`(b) 早期微涡丛林 ($t=0.5$)`、`(c) 同号涡吞并与细丝拉伸 ($t=5.0$)`、`(d) 巨型相干偶极涡自组织凝聚 ($t=25.0$)`。
  - **完整图注**：`图 20.6 三维与二维湍流的跨尺度级串对比及 $512^2$ 去混淆伪谱模拟。(a) 三维湍流将动能单向输运至微尺度 $\eta$ 耗散（$k^{-5/3}$ 正向瀑布，对应 Onsager $C^{0,1/3}$ 反常耗散极限），而二维湍流受动能与拟涡能双守恒约束，分裂为低波数 $k^{-5/3}$ 逆向能量级串与高波数 $k^{-3}$ 正向拟涡能级串；(b)–(d) 二维衰减湍流从高波数微涡斑自发合并生长为盒尺度巨型偶极涡的物理空间演化全过程。`
- **教学目标（Pedagogical Purpose）**：将 K41 量纲分析、二维双守恒积分约束与 §20.5.3 的 Python 伪谱代码无缝衔接，让读者亲眼目睹“逆熵般”的大涡自组织凝聚奇观与精确幂律斜率。

---

## 图 20.7：凸积分（Convex Integration）多尺度几何——从均匀 Beltrami 波碰壁到空间间歇性射流管束（`./img/fig_20_7.png`）

- **插入位置（Exact Location）**：`chap_20.md` 的 `§20.5.2` 节末尾，紧接于定理 20.6 空间间歇性几何透视与 Albritton–Brué–Colombo（2022）前沿评述之后。
- **视觉构图与子图布局（Composition & Layout）**：
  采用 $1 \times 3$ 三联递进几何解剖图（画幅比例 $16:6$，展现三维周期盒 $\mathbb{T}^3 = [-\pi, \pi]^3$ 内的单步凸积分微扰构造 $\mathbf{u}_{q+1} = \mathbf{u}_q + \mathbf{w}_{q+1}$）：
  - **子图 (a) 第 $q$ 步慢变雷诺应力残差场 $\mathring{R}_q(x)$**：在透明周期立方体内，用规则网格排列光滑缓变的浅橙色三维张量椭球族（椭球主轴方向与长短轴直观表示对称无迹应力矩阵 $\mathring{R}_q(x)$ 的本征方向与待抵消强度 $\delta_{q+1}$）。
  - **子图 (b) 欧拉均匀高频 Beltrami 驻波方案（粘性碰壁 $\times$）**：立方体内部被振幅均匀、波长极短（频率 $\lambda_{q+1}$）的正弦状螺旋 Beltrami 波密密麻麻**100% 填满**（支撑体积占空比 $\mu_{\mathrm{vol}} \sim 1$）。下方配红色警示仪表条：虽然 $\| \mathbf{w}_{q+1} \|_{L^2} \sim \delta_{q+1}^{1/2}$ 抵消了 $\mathring{R}_q$，但粘性应力误差 $\nu\|\nabla\mathbf{w}_{q+1}\|_{L^1} \sim \nu\lambda_{q+1}\delta_{q+1}^{1/2} \to +\infty$ 爆表失控！
  - **子图 (c) Buckmaster–Vicol 空间间歇性微细射流管束（粘性驯服 $\checkmark$）**：立方体绝大部分区域完全空白静止，高振幅高频扰动被三维移位 Dirichlet 核高度浓缩进寥寥数根互不相交、横截半径极细（$r_\perp^{-1} \ll 1$）的亮青色发光微细流管（**Intermittent Pipe Jets**，支撑体积占空比 $\mu_{\mathrm{vol}} \ll 1$）中！放大其中一小段微流管剖面展示内部无散双螺旋速度矢量线。下方配翡翠绿通过仪表条：保持同等 $L^2$ 能量抵消 $\mathring{R}_q$，而 Cauchy–Schwarz 稀疏体积因子 $\mu_{\mathrm{vol}}^{1/2}$ 将粘性误差压低为 $\nu\mu_{\mathrm{vol}}^{1/2}\lambda_{q+1}\delta_{q+1}^{1/2} \to 0$！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (b) 切片纹理采用解析 Arnold–Beltrami–Childress (ABC) 特征场在频率 $\lambda = 8$ 下的模长渲染：$\mathbf{W}_{\text{ABC}}(\lambda x) = \big(\sin(\lambda x_3)+\cos(\lambda x_2),\ \sin(\lambda x_1)+\cos(\lambda x_3),\ \sin(\lambda x_2)+\cos(\lambda x_1)\big)^\top$（精确满足 $\nabla\times\mathbf{W}_{\text{ABC}} = \lambda\mathbf{W}_{\text{ABC}}$）。
  - 子图 (c) 间歇性局部化核采用归一化二维周期 Dirichlet 核包络乘积 $D_M(s) = \frac{1}{\sqrt{2M+1}}\frac{\sin((M+1/2)s)}{\sin(s/2)}$（取 $M = 12$，峰值高达 $\sqrt{25}=5$，而支撑主瓣宽度仅为 $2\pi/25$，直观呈现 $L^2$ 范数恒为 $O(1)$ 而 $L^1$ 范数按 $M^{-1/2}\ln M \to 0$ 缩减的数学本质！），沿三组正交晶格轴渲染高值等值面管束 $\{|\mathbf{w}_{q+1}| > 0.4\max|\mathbf{w}_{q+1}|\}$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 顶栏标题：`(a) 待抵消慢变雷诺应力 $\mathring{R}_q$`、`(b) 均匀 Beltrami 驻波 ($\mu_{\mathrm{vol}} \sim 1 \implies \text{粘性发散}$)`、`(c) 空间间歇性射流管束 ($\mu_{\mathrm{vol}} \ll 1 \implies \text{粘性归零}$)`。
  - 关键公式批注：`$\langle \mathbf{w}_{q+1}\otimes\mathbf{w}_{q+1}\rangle \approx \varrho_q\mathbf{I} - \mathring{R}_q$`、`$\|\nabla\mathbf{w}_{q+1}\|_{L^1} \le \mu_{\mathrm{vol}}^{1/2}\|\nabla\mathbf{w}_{q+1}\|_{L^2} \to 0$`。
  - **完整图注**：`图 20.7 凸积分构造三维 Navier–Stokes 非唯一弱解的空间间歇性几何（定理 20.6）。(a) 第 $q$ 步弛豫系统的雷诺应力残差 $\mathring{R}_q$；(b) 欧拉方程使用的均匀满铺 Beltrami 波在高频 $\lambda_{q+1}$ 下引发粘性误差 $\nu\|\nabla\mathbf{w}_{q+1}\|_{L^1} \sim \nu\lambda_{q+1}\delta_{q+1}^{1/2}$ 爆炸；(c) Buckmaster–Vicol 将能量浓缩于极稀疏的微细射流管束（占空比 $\mu_{\mathrm{vol}} \ll 1$），在不损失 $L^2$ 雷诺应力抵消能力的前提下，借 Cauchy–Schwarz 体积因子 $\mu_{\mathrm{vol}}^{1/2}$ 彻底击败拉普拉斯粘性项。`
- **教学目标（Pedagogical Purpose）**：无需阅读上百页硬分析论文，仅凭“满铺正弦波 vs 稀疏高亮细管”与一个 Cauchy–Schwarz 体积占空比算式，让读者彻底领悟菲尔兹/顶级年刊前沿突破背后的核心几何巧思。

---

## 图 20.8：MAC 交错网格离散无散拓扑与 Chorin–Temam 算子分裂正交投影几何（`./img/fig_20_8.png`）

- **插入位置（Exact Location）**：`chap_20.md` 的 `§20.5.3` 节末尾，紧接于二维去混淆伪谱 Python 算法代码框之后。
- **视觉构图与子图布局（Composition & Layout）**：
  采用左右 $1 \times 2$ 双联保结构计算几何原理图（画幅比例 $16:7$）：
  - **子图 (a) 同位网格棋盘格伪压病灶 vs Harlow–Welch MAC 交错网格拓扑（上下对照）**：
    - 上半小框绘 $4 \times 4$ 同位网格，节点红蓝交替涂色表示棋盘格寄生模态 $p_{i,j} = (-1)^{i+j}$，跨两格的虚线中心差分箭头连接两个同色红点 $(i-1,j)$ 与 $(i+1,j)$，标注 `$\frac{p_{i+1,j}-p_{i-1,j}}{2h} \equiv 0$（奇偶脱钩幽灵零模！）`；
    - 下半主框放大绘制 $2 \times 2$ **MAC 交错网格控制体**，标量压力 $p_{i,j}$（金色实心圆）稳居方形胞腔正中心，水平法向速度 $u_{i\pm 1/2, j}$（蓝色水平实心箭头）嵌在左右竖直棱边中点，铅直法向速度 $v_{i, j\pm 1/2}$（绿色竖直实心箭头）嵌在上下水平棱边中点。用双向弧线连接紧邻跨边压力差与通量散度，醒目标注拓扑伴随恒等式 `$\operatorname{div}_h = -(\operatorname{grad}_h)^\top$`。
  - **子图 (b) Chorin–Temam 预测-投影步的 Hodge 正交分解流形图解**：绘制光滑弯曲（或线性子空间）蓝色超平面表示离散无散向量场空间 $H_h = \{\mathbf{u}_h : \nabla_h\cdot\mathbf{u}_h = 0\}$，其法向纤维空间为离散梯度场空间 $G_h = \nabla_h(\text{Pressure})$。在流形 $H_h$ 上标出起点 $\mathbf{u}^m$：第一步画出橙色弯曲虚线箭头冲出流形抵达外部中间点 $\mathbf{u}^*$（标注 `预测步 (20.35a)：对流-粘性推进，$\nabla_h\cdot\mathbf{u}^* \neq 0$`）；第二步从 $\mathbf{u}^*$ 向流形 $H_h$ 作一条带精确直角符号 $\perp$ 的绯红色垂线箭头 $-\Delta t \nabla_h p^{m+1}$ 落回流形上的终点 $\mathbf{u}^{m+1} = \mathbb{P}_h \mathbf{u}^*$（标注 `投影步 (20.35b)：求解 $\Delta_h p^{m+1} = \frac{1}{\Delta t}\nabla_h\cdot\mathbf{u}^*$ 垂直拉回无散空间`）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a) MAC 网格单元坐标 $[i-1/2, i+1/2]\times[j-1/2, j+1/2]$，精确按几何中心 $(i,j)$、右面心 $(i+1/2, j)$、左面心 $(i-1/2, j)$、顶面心 $(i, j+1/2)$、底面心 $(i, j-1/2)$ 布点，对齐第 30 章离散外微分（DEC）原始/对偶网格 1-上链与 2-上链几何。
  - 子图 (b) 流形切片采用三维透视抛物面/斜平面 $z = 0.15(x^2 - y^2)$ 示意无散约束子空间（或平坦正交直和平面 $z=0$），起点 $\mathbf{u}^m = (-1.2, -0.5, 0)$，预测点 $\mathbf{u}^* = (1.0, 0.6, 1.1)$，正交投影落点 $\mathbf{u}^{m+1} = (1.0, 0.6, 0)$，垂线段严格平行于法向梯度轴。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 (a) 标注：`$p_{i,j} = (-1)^{i+j} \in \ker(\mathbf{G}_c)$`、`$u_{i-1/2,j}$`、`$u_{i+1/2,j}$`、`$v_{i,j+1/2}$`、`$p_{i,j}$`、`$\langle \nabla_h p, \mathbf{u}_h\rangle_h = -\langle p, \nabla_h\cdot\mathbf{u}_h\rangle_h = 0$`。
  - 子图 (b) 标注：`无散子空间 $H_h = L^2_\sigma$`、`梯度正交补 $G_h = \nabla_h H^1$`、`$\mathbf{u}^m$`、`$\mathbf{u}^*$`、`$\mathbf{u}^{m+1} = \mathbb{P}_h\mathbf{u}^*$`、`$-\Delta t\nabla_h p^{m+1}$`。
  - **完整图注**：`图 20.8 不可压缩 Navier–Stokes 求解器的离散保结构几何。(a) 同位中心差分因跨格脱钩滋生棋盘格伪压力零模，而 Harlow–Welch MAC 交错网格将速度法向分量赋给边中心、压力赋给体中心，在离散层面严格复刻分部积分负伴随恒等式 $\operatorname{div}_h = -\operatorname{grad}_h^\top$；(b) Chorin–Temam 投影法先执行无约束对流-粘性预测得 $\mathbf{u}^*$，再通过压力泊松方程沿梯度正交补垂直投射回无散子空间。`
- **教学目标（Pedagogical Purpose）**：让读者从泛函正交分解与离散外微分对偶的高度彻底理解 CFD 核心算法，为第 30 章保结构有限元外微分（FEEC）铺平几何通途。
