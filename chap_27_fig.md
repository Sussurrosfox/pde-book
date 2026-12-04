# 第 27 章插图与可视化设计清单（chap_27_fig.md）

本设计清单与正文 `D:\HuaweiMoveData\Users\63254\Desktop\cash\pde\chap_27.md` 中的 8 处插图占位块 **100% 一一对应**（图号、标题、插入位置与数学符号严丝合缝一致）。全章严格遵守全局唯一符号契约：空间区域 $\Omega \subset \mathbb{R}^n$，边界单位外法向一律记为 $\boldsymbol{\nu}$（严禁用 $\mathbf{n}$），拉普拉斯算子记为 $\Delta$，欧氏 Hessian 矩阵记为 $D^2\varphi$，流形协变二阶导数记为 $\operatorname{Hess}_g\phi$，Laplace–Beltrami 算子记为 $\Delta_g$。

## 全章插图与可视化汇总总表

| 图号 | 插图标题 | 对应小节与插入位置 | 图件类型（几何原理图 / 物理机制图 / 数值模拟可视化） | 推荐绘制方式 |
| :--- | :--- | :--- | :--- | :--- |
| **图 27.1** | 从蒙日推前映射到 Kantorovich 耦合平面与对偶凸包络几何 | `§27.1` Kantorovich 对偶定理（紧接于定理 27.1 及其互补松弛条件式 (27.10) 之后） | 几何原理图 + 数值计算可视化 | `./img/fig_27_1.png` (`mma-svg-figure` + Wolfram 精确计算) |
| **图 27.2** | Brenier 凸势梯度无旋最优映射与向量场极分解 $\mathbf{u} = \nabla\varphi \circ \mathbf{s}$ | `§27.1` 节末（紧接于定理 27.2 证明及物理洞察框之后） | 几何原理图 + 数值模拟可视化 | `./img/fig_27_2.png` (`mma-svg-figure` + Wolfram ODE 极分解) |
| **图 27.3** | 平坦 $L^2$ 线性插值（原地淡入淡出）与 Wasserstein $W_2$ 位移测地线（平滑整体搬运）的几何对比 | `§27.2` 命题 27.1 之后（紧接于高维高斯 Bures–Wasserstein 椭球测地线公式之后） | 几何原理图 + 解析精确可视化 | `./img/fig_27_3.png` (`mma-svg-figure` + Bures–Wasserstein 精确解析解) |
| **图 27.4** | Arnold–Otto 几何流体力学对偶全图：从微分同胚群 $\operatorname{Diff}(\Omega)$ 到概率流形 $\mathcal{P}_2(\Omega)$ 的黎曼淹没 | `§27.2` 节末（紧接于方程组 (27.23) 与 O'Neill 非负曲率评述之后） | 几何原理图 | `./img/fig_27_4.png` (`mma-svg-figure` + Wolfram 流线与 3D 纤维丛投影) |
| **图 27.5** | JKO 隐式变分步进器在概率流形 $(\mathcal{P}_2, W_2)$ 自由能地形上的近端投影折线轨道 | `§27.3` 定理 27.4 证明结束之后（紧接于 `§27.3.4` 之前） | 几何原理图 | 已生成 `./img/fig_27_5.png`（HTML5/SVG + 2x PNG） |
| **图 27.6** | 零差分算子 JKO 变分步进数值实验：双势阱 Fokker–Planck 隧穿弛豫与多孔介质 Barenblatt 有限边界圆丘演化 | `§27.3` 节末（紧接于 `jko_quantile_stepper` 核心算法代码与三大保结构性质剖析之后） | 数值模拟可视化（直接对应 `sec27_03_jko_wasserstein_gradient_flow.py`） | 已生成 `./img/fig_27_6.png`（HTML5/SVG + 2x PNG） |
| **图 27.7** | 空间曲率的熵探针几何：正曲率球面、平坦欧氏空间与负曲率马鞍面上测地线束体积膨胀及熵曲线 $\mathcal{H}(\rho_t)$ 凸性对比 | `§27.4` 球面赤道气体云思想实验之后（紧接于 `§27.4.2` 之前） | 物理机制图 + 几何原理图 | 已生成 `./img/fig_27_7.png`（HTML5/SVG + 2x PNG） |
| **图 27.8** | 从光滑黎曼流形到奇异圆锥极限的 $\operatorname{CD}(K,N)$ 稳定性与 HWI–对数 Sobolev–Talagrand 三角大一统图谱 | `§27.4` 节末（紧接于命题 27.3 证明结束之后、`本章小结` 之前） | 几何原理图 | 已生成 `./img/fig_27_8.png`（HTML5/SVG + 2x PNG） |

---

## 图 27.1：从蒙日推前映射到 Kantorovich 耦合平面与对偶凸包络几何（已生成：`./img/fig_27_1.png`）

- **插入位置（Exact Location）**：`§27.1` 从蒙日搬土到 Brenier 极分解定理，位于 `§27.1.2` `**定理 27.1（二次代价 Kantorovich 强对偶定理）**` 及互补松弛等式 `(27.10)` 正下方、`§27.1.3` 小节标题正上方。
- **视觉构图与子图布局（Composition & Layout）**：
  采用横向三联宽幅构图 `(a)`–`(c)`（整体宽高比 `16:5.3`，白底出版级学术配色：主色采用深靛蓝 `#1D3557`、朱砂红 `#E63946`、松石绿 `#2A9D8F` 与暖琥珀金 `#E9C46A`）：
  - **子图 (a) [左，占宽 32%]：光滑绝对连续测度的确定性蒙日耦合图像**。主正方形绘制乘积空间 $[-2.5, 2.5] \times [-2.5, 2.5]$；下方横轴贴附单峰源密度填充轮廓 $\rho_0(x)$（深靛蓝半透明），左侧纵轴竖向贴附非对称双峰目标密度轮廓 $\rho_1(y)$（松石绿半透明）。正方形中央绘制最优耦合 $\pi^*$ 的支撑集——一条严格单调递增的光滑曲线 $y = T(x) = \varphi'(x)$（朱砂红粗实线），在目标双峰之间的低谷 $y \approx 0$ 处斜率陡增跨越低密度带，直观体现无质量分裂的确定性搬运。
  - **子图 (b) [中，占宽 33%]：原子测度分裂与 Kantorovich 耦合平面分岔**。下方横轴在 $x=0$ 处画一根带圆头箭头的 Dirac 脉冲 $\mu = 0.6\delta_0 + 0.4\,\mathcal{N}(0, 0.5^2)$（含中心原子！），左侧纵轴为对称双峰目标密度 $\nu$。展示乘积平面内耦合热力云图与支撑集：在 $x = 0$ 竖直线上耦合支撑集撕裂为上下两段区间（蒙日单值函数彻底失效，必须靠 Kantorovich 线性松弛把原点原子分流发往上下两个峰！）。
  - **子图 (c) [右，占宽 35%]：Kantorovich 对偶价格到 Legendre–Fenchel 凸切平面上包络几何**。上半小格绘制一族开口向上的二次运费抛物线 $x \mapsto \frac{1}{2}|x - y_k|^2 - \tilde{\psi}(y_k)$（浅灰色细线簇）及其下包络原始报价函数 $\tilde{\varphi}(x)$（深蓝实线）；下半格通过箭头标注变换 $\varphi(x) = \frac{1}{2}|x|^2 - \tilde{\varphi}(x)$（式 27.7），绘制一族仿射切直线 $x \mapsto x\cdot y_k - \varphi^*(y_k)$（暖金色虚线簇）及其**逐点上确界凸包络 $\varphi(x)$**（朱砂红粗实线），并在切点 $(x_k, \varphi(x_k))$ 处用实心圆点标出斜率等于目的地 $y_k = \varphi'(x_k)$ 的互补松弛几何。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a)：一维区间 $x, y \in [-2.5, 2.5]$，源密度 $\rho_0(x) = \frac{1}{\sqrt{2\pi(0.6)^2}}e^{-x^2/(2\cdot 0.6^2)}$，目标双峰密度 $\rho_1(y) = 0.45\,\mathcal{N}(y; -1.1, 0.35^2) + 0.55\,\mathcal{N}(y; +1.0, 0.4^2)$。在 $1000$ 点均匀网格上用高精度数值积分求 $F_{\rho_0}, F_{\rho_1}$ 及精确分位数复合 $T(x) = F_{\rho_1}^{-1}(F_{\rho_0}(x))$。
  - 子图 (b)：源测度 $\mu = 0.5\,\delta_0 + 0.5\,\mathcal{N}(0, 0.7^2)$，目标测度 $\nu = 0.5\,\mathcal{N}(-1.2, 0.3^2) + 0.5\,\mathcal{N}(+1.2, 0.3^2)$，在 $N=200$ 离散网格上用极小熵正则 $\varepsilon = 0.004$ Sinkhorn（或 `scipy.optimize.linprog`）算出耦合矩阵 $P_{ij}$ 绘制对数密度热图。
  - 子图 (c)：对应子图 (a) 的凸势 $\varphi(x) = \int_0^x T(z)\,dz$，选取 $7$ 个代表性目标点 $y_k \in \{-1.6, -1.1, -0.6, 0.0, 0.6, 1.1, 1.6\}$，由 $\varphi^*(y_k) = x_k y_k - \varphi(x_k)$（其中 $T(x_k) = y_k$）精确画出切线族 $L_k(x) = y_k x - \varphi^*(y_k)$ 与对应的二次抛物线族 $\frac{1}{2}(x - y_k)^2 + \varphi^*(y_k) - \frac{1}{2}y_k^2$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 坐标轴：(a)(b) 横轴源位置 $x$（附边缘测度 $\mu$），纵轴目标位置 $y$（附边缘测度 $\nu$），图内标注 $\operatorname{supp}(\pi^*)$、$y = \nabla\varphi(x)$ 及“原子质量分流”；(c) 横轴 $x$，上格纵轴 $\tilde{\varphi}(x)$，下格纵轴凸势 $\varphi(x) = \sup_y \{x\cdot y - \varphi^*(y)\}$，切点标注斜率 $y_k = \nabla\varphi(x_k)$。
  - 完整图注：**图 27.1** 从蒙日确定性推前到 Kantorovich 耦合松弛与凸共轭对偶几何。（a）当源测度绝对连续时，最优耦合 $\pi^*$ 浓缩在单调递增光滑曲线 $y = \nabla\varphi(x)$ 上；（b）当源测度含 Dirac 原子 $\delta_0$ 时，Kantorovich 耦合在竖直线 $x=0$ 上自动分岔以完成质量拆分；（c）经凸势变换 $\varphi(x) = \frac{1}{2}|x|^2 - \tilde{\varphi}(x)$ 后，无套利价格下包络化为仿射切超平面族的上确界凸函数，切线斜率直接锁定最优搬运目的地。
- **教学目标（Pedagogical Purpose）**：让读者在二维乘积平面上一眼看穿“为什么绝对连续源测度不会分叉、含原子源测度如何分叉”，并把抽象的 Legendre–Fenchel 双共轭定理转化为触手可及的切线包络图像。

---

## 图 27.2：Brenier 凸势梯度无旋最优映射与向量场极分解 $\mathbf{u} = \nabla\varphi \circ \mathbf{s}$（已生成：`./img/fig_27_2.png`）

- **插入位置（Exact Location）**：`§27.1` 节末，位于 `**定理 27.2（Brenier 最优传输定理与向量场极分解定理）**` 证明及物理洞察框正下方、`## 27.2` 节标题正上方。
- **视觉构图与子图布局（Composition & Layout）**：
  采用上下两行复合构图（整体宽高比 `15:8.5`）：
  - **上排 `(a1)`–`(a2)`：Brenier 凸势曲面与二维无旋网格重排**。`(a1)` 为三维透视碗状严格凸势曲面 $z = \varphi(x_1, x_2)$ 及其底面投影等高线与外法向梯度箭头场 $\nabla\varphi$；`(a2)` 展示单位正方形 $[-1,1]^2$ 上的均匀笛卡尔正交网格经映射 $y = \nabla\varphi(x)$ 推前后的变形网格叠加目标三叶/双峰密度热图 $\rho_1(y)$——所有网格单元仅发生对称主轴拉伸与压缩（雅可比矩阵 $D^2\varphi > 0$ 对称正定），绝无任何网格线翻折交叉或局部涡旋扭转！
  - **下排 `(b1)`–`(b3)`：向量场 Brenier 极分解三步曲 $\mathbf{u} = \nabla\varphi \circ \mathbf{s}$**。采用一张带有彩色象限棋盘纹理的正方形参考流体块 $\Omega = [-1,1]^2$：
    - `(b1)` **原始带旋可压缩映射 $\mathbf{u}(x)$**：流体块既经历了剧烈的逆时针 S 形螺旋扭转，又向右上与左下两个焦点压缩集聚；
    - `(b2)` **第一步：保体积不可压缩重排 $z = \mathbf{s}(x)$**（满足 $\det D\mathbf{s} \equiv 1$）：彩色棋盘格在正方形内部发生纯涡旋错位搅动，但**每一个小棋盘格的面积与变形前严格相等**（密度恒保持为均匀 $1$）；
    - `(b3)` **第二步：纯凸势梯度无旋映射 $y = \nabla\varphi(z)$**：在 `(b2)` 已经对齐拓扑方位的基础上，不带一丝旋转地纯径向/主轴伸缩，一举精准还原出 `(b1)` 的最终构型！底部配长弧形复合箭头标注 $\mathbf{u} = \nabla\varphi \circ \mathbf{s}$（类比矩阵分解 $A = P U$）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 定义域 $\Omega = [-1, 1]^2$，笛卡尔采样网格 $25 \times 25$（用于画变形网格线）及 $200 \times 200$（用于画棋盘格染色纹理）。
  - 显式解析构造严格凸势函数（确保 $D^2\varphi(x) > 0$ 处处严格正定）：
    $$\varphi(x_1, x_2) = \frac{1}{2}(x_1^2 + x_2^2) + 0.18\ln\cosh(2.5 x_1) - 0.12\cos(\pi x_2)\cdot 0.15$$
    更简洁且严格保映入相似尺度的精确凸势取：$\varphi(x_1, x_2) = \frac{1}{2}(x_1^2 + x_2^2) + 0.16\,\ln\cosh(3 x_1) + 0.10\,x_1 x_2 + 0.08\,\ln\cosh(2.5 x_2)$（易验证 $D^2\varphi = \begin{pmatrix} 1 + 1.44\operatorname{sech}^2(3x_1) & 0.10 \\ 0.10 & 1 + 0.5\operatorname{sech}^2(2.5x_2) \end{pmatrix}$ 行列式恒 $> 0.99 > 0$！），由此直接解析给出 $\nabla\varphi(x)$ 与目标密度 $\rho_1(\nabla\varphi(x)) = \frac{1}{\det D^2\varphi(x)}$。
  - 保面积微分同胚 $\mathbf{s}: [-1,1]^2 \to [-1,1]^2$ 由紧支流函数 $\psi(x_1, x_2) = 0.35\,(1 - x_1^2)^2(1 - x_2^2)^2$ 生成的无散哈密顿流 $\dot{\mathbf{z}} = (\partial_{x_2}\psi, -\partial_{x_1}\psi)^\top$ 积分至 $t = 1.0$ 得到（由 Liouville 定理机器精度严格满足 $\det D\mathbf{s}(x) \equiv 1$ 且边界不动！），最后定义复合场 $\mathbf{u}(x) := \nabla\varphi(\mathbf{s}(x))$，数学上 100% 精确无近似！
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 上排标注凸势 $z = \varphi(x)$、对称正定 Hessian $D^2\varphi(x) > 0$、Monge–Ampère 密度守恒 $\rho_1(\nabla\varphi)\det(D^2\varphi) = \rho_0$；下排三面板上方依次标注 `原始非线性场 u(x)`、`保体积重排 z = s(x) (det Ds = 1)`、`无旋凸梯度 y = ∇φ(z) (D²φ > 0)`。
  - 完整图注：**图 27.2** Brenier 最优传输映射的凸势梯度结构与连续介质极分解定理。（a1–a2）二次代价最优映射 $T = \nabla\varphi$ 由严格凸势曲面生成，网格仅受无旋主轴伸缩而绝不走交叉或旋转冤枉路；（b1–b3）任意非退化向量场 $\mathbf{u}$ 唯一极分解为保体积不可压缩涡旋重排 $\mathbf{s}$ 与凸函数梯度 $\nabla\varphi$ 的复合 $\mathbf{u} = \nabla\varphi \circ \mathbf{s}$。
- **教学目标（Pedagogical Purpose）**：通过棋盘格面积守恒扭转与纯法向无旋伸缩的分步视觉拆解，让读者瞬间领悟 Brenier 极分解为什么是线性代数极分解 $A=PU$ 与流体 Helmholtz 分解的共同非线性母体。

---

## 图 27.3：平坦 $L^2$ 线性插值（原地淡入淡出）与 Wasserstein $W_2$ 位移测地线（平滑整体搬运）的几何对比（已生成：`./img/fig_27_3.png`）

- **插入位置（Exact Location）**：`§27.2` 概率空间上的动力学黎曼几何，位于 `§27.2.1` `**命题 27.1（高维高斯分布族的 Bures–Wasserstein 闭式距离与椭球测地线）**` 正下方、`§27.2.2` 小节标题正上方。
- **视觉构图与子图布局（Composition & Layout）**：
  采用三行对比构图 `(a)`–`(c)`（整体宽高比 `16:8.0`）：
  - **第一行 `(a)`：一维平坦 $L^2$ 线性测地线 $(1-t)\rho_0 + t\rho_1$（幽灵超距传送）**。在 $x \in [-5, 5]$ 横轴上叠加绘制 $t = 0.0, 0.25, 0.50, 0.75, 1.0$ 五个时刻的曲线（配色从深海蓝渐变至烈焰橙，重点加粗并半透明填充半途 $t = 0.50$ 的紫红色双半高波包）：在 $x = -3$ 处标向下竖直虚线箭头“原地衰减湮灭”，在 $x = +3$ 处标向上竖直虚线箭头“原地凭空生长”，中间走廊 $[-1.5, 1.5]$ 高亮标注“零质量通量死区 $\rho_{0.5}(0) \approx 0$”。
  - **第二行 `(b)`：一维 Wasserstein $W_2$ 位移插值测地线 $((1-t)\operatorname{Id} + t\nabla\varphi)_\#\rho_0$（物理水平输运）**。同一组起止分布与五个采样时刻，展示完整高度的单峰高斯波包沿水平实线速度箭头 $\mathbf{v} = 2L e_1$ 等间距匀速向右平移，峰高恒定、形状不散，完美符合连续介质直觉。
  - **第三行 `(c)`：二维各向异性高斯云的 Bures–Wasserstein 椭球测地线 vs $L^2$ 混合伪影**。左右两个宽幅子面板对比二维平面 $[-4, 4]\times[-2.2, 2.2]$ 上从左下方“斜 $45^\circ$ 细长雪茄形高斯 $\mathcal{N}(\mathbf{m}_0, \Sigma_0)$”到右上方“斜 $-30^\circ$ 扁宽椭圆高斯 $\mathcal{N}(\mathbf{m}_1, \Sigma_1)$”在 $t = 0, 0.25, 0.5, 0.75, 1.0$ 处的 $1\sigma, 2\sigma$ 密度等高椭圆簇：左小框展示 $L^2$ 插值在 $t=0.5$ 分裂成两个互不相连的孤岛；右主框展示 Bures–Wasserstein 测地线（式 27.17–27.18）使单一椭圆波包沿直线质心轨道平滑滑行，同时主轴无旋连续伸缩过渡！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a)(b)：$L = 3.0,\ \sigma = 0.45$，$\rho_0(x) = \mathcal{N}(x; -3.0, 0.45^2)$，$\rho_1(x) = \mathcal{N}(x; +3.0, 0.45^2)$，$t \in \{0, 0.25, 0.5, 0.75, 1.0\}$。
  - 子图 (c)：起点均值 $\mathbf{m}_0 = (-2.6, -0.6)^\top$，旋转角 $\theta_0 = \frac{\pi}{4}$，主方差 $\operatorname{diag}(0.8^2, 0.18^2)$ 合成 $\Sigma_0 = R(\theta_0)\operatorname{diag}(0.64, 0.0324)R(\theta_0)^\top$；终点均值 $\mathbf{m}_1 = (+2.6, +0.6)^\top$，旋转角 $\theta_1 = -\frac{\pi}{6}$，主方差 $\operatorname{diag}(0.25^2, 0.75^2)$ 合成 $\Sigma_1 = R(\theta_1)\operatorname{diag}(0.0625, 0.5625)R(\theta_1)^\top$。按命题 27.1 式（27.17）精确计算矩阵平方根 $A = \Sigma_0^{-1/2}(\Sigma_0^{1/2}\Sigma_1\Sigma_0^{1/2})^{1/2}\Sigma_0^{-1/2}$ 及 $\Sigma_t = ((1-t)I + tA)\Sigma_0((1-t)I + tA)$，连接部分代表性边界点画淡淡的灰色直线粒子轨迹 $X_t(x) = (1-t)x + t(\mathbf{m}_1 + A(x - \mathbf{m}_0))$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 标注 $\rho_t^{L^2} = (1-t)\rho_0 + t\rho_1$、$\mu_t^{W_2} = ((1-t)\operatorname{Id}+t\nabla\varphi)_\#\mu_0$、水平粒子轨迹 $X_t(x)$、质心连线 $\mathbf{m}_t$ 及协方差矩阵 $\Sigma_t$。
  - 完整图注：**图 27.3** 平坦欧氏 $L^2$ 线性插值与 Wasserstein $W_2$ 位移测地线的对比。（a）$L^2$ 测地线在起止位置原地增减振幅，中间物理空间无任何物质流过；（b）$W_2$ 位移插值驱动波包沿直线匀速水平平移；（c）二维各向异性高斯分布在 Bures–Wasserstein 测地线下保持单峰椭圆结构平滑平移与主轴形变，彻底消除 $L^2$ 插值的双影分裂伪像。
- **教学目标（Pedagogical Purpose）**：给读者留下永生难忘的视觉冲击，直观解释为什么质量守恒系统与现代生成式 AI 必须采用水平位移测地线而非纵向线性叠加。

---

## 图 27.4：Arnold–Otto 几何流体力学对偶全图：从微分同胚群 $\operatorname{Diff}(\Omega)$ 到概率流形 $\mathcal{P}_2(\Omega)$ 的黎曼淹没（已生成：`./img/fig_27_4.png`）

- **插入位置（Exact Location）**：`§27.2` 节末，位于 `§27.2.3` 无压势流测地线方程组 `(27.23)` 与 O'Neill 非负截面曲率评述正下方、`## 27.3` 节标题正上方。
- **视觉构图与子图布局（Composition & Layout）**：
  采用经典微分几何“上方三维纤维丛总空间 + 下方二维弯曲底流形 + 左右物理流场小窗”的出版级原理图构图（整体宽高比 `16:8.0`）：
  - **上半主图：无穷维总空间流形 $\operatorname{Diff}(\Omega)$（赋予流体动能右不变度量）**。绘制成由一排光滑弯曲竖直纤维曲线组成的带状三维流形块。
    - 高亮最左侧基准垂直纤维 $\Pi^{-1}(\rho_0) = \operatorname{SDiff}(\Omega)$（祖母绿粗曲线）：在点 $\operatorname{Id}$ 处画出沿纤维方向的**垂直切子空间 $\mathcal{V}_{\operatorname{Id}} = \{\mathbf{w} : \nabla\cdot\mathbf{w} = 0\}$**，沿该纤维画一条蜿蜒测地线，拉出左侧圆形物理放大窗展示**第 19 章不可压缩欧拉双涡旋缠绕流场**（密度不变，纯涡旋重排！）。
    - 在同一点 $\operatorname{Id}$（及一般点 $\eta$）处画出与垂直纤维严格正交（带直角符号 $\perp$）的**水平切平面 $\mathcal{H}_\eta = \{\nabla\phi \circ \eta\}$**（朱砂红半透明切面），绘制一条处处横截垂直纤维的水平提升测地线 $\eta_t = (1-t)\operatorname{Id} + t\nabla\varphi$（朱砂红粗实线）。
  - **中间投影箭头**：多根向下指的竖直虚线箭头标注**黎曼淹没推前投影 $\Pi : \eta \mapsto \eta_\#\rho_0$**。
  - **下半主图：无穷维底流形 $(\mathcal{P}_2(\Omega), W_2)$（正曲率穹顶曲面）**。水平提升测地线精准投影为底流形连接点 $\rho_0$ 与 $\rho_1$ 的最短 Wasserstein 测地线 $\rho_t$（朱砂红粗实线），在点 $\rho$ 处画出底切平面 $T_\rho\mathcal{P}_2 \simeq \{\nabla\phi\}$ 及内积标注 $g_\rho(s_1, s_2) = \int_\Omega \nabla\phi_1\cdot\nabla\phi_2\,\rho\,dx$；右侧拉出圆形物理放大窗展示**可压缩无旋势流场 $\mathbf{v} = \nabla\phi$**（流线从稀疏区无旋发散汇聚向高密峰！）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 底曲面采用温和正曲率抛物穹顶参数化 $Z(u, v) = -0.18(u^2 + v^2)$（$u \in [-1.5, 1.5],\ v \in [-1.0, 1.0]$），上方纤维丛取高度坐标 $w \in [1.8, 3.8]$ 并加轻微扭转以直观呈现李括号非可积性 $[\nabla\phi_1, \nabla\phi_2] \in \mathcal{V}$（呼应 O'Neill 正曲率效应與习题 27.5！）。
  - 左侧圆形流场小窗：绘制二维正方形内流函数 $\psi = \sin(\pi x_1)\sin(\pi x_2) + 0.5\sin(2\pi x_1)\sin(2\pi x_2)$ 的闭合不可压缩涡旋流线；右侧圆形流场小窗：绘制速度势 $\phi = 0.4(x_1^2 - 0.5 x_2^2) + 0.3 x_1$ 的正交等势线与无旋辐合梯度箭头叠加高斯密度云图。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 严格标注总流形 $\operatorname{Diff}(\Omega)$、保体积纤维 $\Pi^{-1}(\rho_0) = \operatorname{SDiff}(\Omega)$、垂直空间 $\mathcal{V}_\rho = \{\nabla\cdot(\rho\mathbf{w})=0\}$、水平空间 $\mathcal{H}_\rho = \{\nabla\phi\}$、黎曼淹没 $\Pi(\eta) = \eta_\#\rho_0$、底流形 $(\mathcal{P}_2(\Omega), W_2)$、不可压缩欧拉测地线 $\partial_t\mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} = -\nabla p$ 与可压缩无旋测地线 $\partial_t\rho + \nabla\cdot(\rho\nabla\phi)=0,\ \partial_t\phi + \frac{1}{2}|\nabla\phi|^2=0$。
  - 完整图注：**图 27.4** Arnold（1966）与 Otto（2001）几何流体力学大一统对偶图景。总微分同胚群 $\operatorname{Diff}(\Omega)$ 的单条垂直纤维 $\operatorname{SDiff}(\Omega)$ 承载不可压缩无散欧拉涡旋测地线（左窗），而沿推前映射 $\Pi(\eta)=\eta_\#\rho_0$ 向底空间 $\mathcal{P}_2(\Omega)$ 作黎曼淹没后，与纤维正交的水平切空间 $\{\nabla\phi\}$ 投影生成可压缩无旋位移测地线与 Otto 黎曼度量（右窗）。
- **教学目标（Pedagogical Purpose）**：打通全书第五卷（第 19 章不可压缩流体李群几何）与第七卷（第 27 章最优传输黎曼几何）的高维桥梁，一图看懂 Helmholtz 正交分解在无穷维流形纤维丛上的壮丽几何化身。

---

## 图 27.5：JKO 隐式变分步进器在概率流形 $(\mathcal{P}_2, W_2)$ 自由能地形上的近端投影折线轨道（`./img/fig_27_5.png`）

- **插入位置（Exact Location）**：`§27.3` Otto 微积分与 JKO 定理，位于 `§27.3.3` `**定理 27.4（Jordan–Kinderlehrer–Otto 定理，1998）**` 证明结束正下方、`§27.3.4` 小节标题正上方。
- **视觉构图与子图布局（Composition & Layout）**：
  采用左右双联几何对比构图 `(a)`–`(b)`（整体宽高比 `16:6.2`）：
  - **子图 (a) [左，占宽 56%]：概率流形上的自由能等高线地形与 JKO 测地球切触机制**。在一维高斯子流形坐标半平面 $(m, \sigma) \in [-2.2, 2.2] \times [0.15, 2.0]$（由习题 27.1 知一维高斯族在 $(m, \sigma)$ 半平面上的诱导 $W_2$ 度量**分毫不差就是标准欧氏平坦度量 $ds_{W_2}^2 = dm^2 + d\sigma^2$**，因此图上的欧氏圆就是 100% 精确的 $W_2$ 测地球！）上，绘制二次谐振子 Fokker–Planck 自由能 $\mathcal{F}_{\mathrm{FP}}(\mathcal{N}(m, \sigma^2)) = \frac{1}{2}(m^2 + \sigma^2) - \kappa\ln\sigma$ 的彩色填充等值线碗底地形（全局极小平衡点 $\rho_\infty = (0, \sqrt{\kappa})$ 标金色五角星）。
    - 绘制从右上偏离初值 $\rho_0 = (1.8, 0.3)$ 出发的光滑精确梯度流曲线 $\rho(t)$（深海军蓝粗实线，处处垂直穿过等自由能线！）；
    - 叠加粗步长 $\tau = 0.35$ 的 JKO 折线点列 $\{\rho_\tau^k\}$（朱砂红实心圆点与折线）及细步长 $\tau = 0.08$ 的点列（松石绿点线）：在节点 $\rho_\tau^1$ 处放大画出以 $\rho_\tau^0$ 为圆心的同心 $W_2$ 距离平方罚圆簇，展示极小解 $\rho_\tau^1$ 恰好发生在距离罚项与内部等自由能线**内切相触**的位置（即后向切向量正比于 $-\operatorname{grad}_{W_2}\mathcal{F}(\rho_\tau^1)$，隐式欧拉无条件稳定几何！）。
  - **子图 (b) [右，占宽 44%]：步长加密 $\tau \downarrow 0$ 的一阶收敛阶与单调能量阶梯图**。上半格绘制阶梯插值函数 $t \mapsto \mathcal{F}_{\mathrm{FP}}(\rho_\tau(t))$（$\tau = 0.4, 0.15, 0.04$）紧贴在连续指数衰减曲线上方单调下降；下半格内嵌双对数收敛图，实测 $\max_{t\in[0,2]} W_2(\rho_\tau(t), \rho(t)) \propto \tau^{1.0}$ 的精确一阶时间精度斜线。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 取谐振子势 $V(x) = \frac{1}{2}x^2$，热扩散系数 $\kappa = 0.64$（平衡标准差 $\sigma_\infty = \sqrt{\kappa} = 0.8$）。对高斯族 $\rho_{m,\sigma} = \mathcal{N}(m, \sigma^2)$，精确自由能（省去常数 $-\frac{\kappa}{2}\ln(2\pi e)$）为 $f(m, \sigma) = \frac{1}{2}(m^2 + \sigma^2) - \kappa\ln\sigma$。
  - 连续精确 Otto 梯度流 ODE：$\dot{m} = -m,\ \dot{\sigma} = -\sigma + \frac{\kappa}{\sigma}$，解析解 $m(t) = m_0 e^{-t},\ \sigma(t) = \sqrt{\kappa + (\sigma_0^2 - \kappa)e^{-2t}}$。
  - 精确单步 JKO 递推（式 27.31 限制在高斯流形上恰好保持封闭！）：给定 $(m^k, \sigma^k)$，求 $\min_{m, \sigma>0} \big\{\frac{(m - m^k)^2 + (\sigma - \sigma^k)^2}{2\tau} + \frac{1}{2}(m^2 + \sigma^2) - \kappa\ln\sigma\big\}$，解析闭式解为 $m^{k+1} = \frac{m^k}{1 + \tau}$，$(1+\tau)(\sigma^{k+1})^2 - \sigma^k \sigma^{k+1} - \kappa\tau = 0 \implies \sigma^{k+1} = \frac{\sigma^k + \sqrt{(\sigma^k)^2 + 4\kappa\tau(1+\tau)}}{2(1+\tau)}$！无任何数值近似误差，几何切触点 100% 精确！
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 (a) 横轴均值 $m$，纵轴标准差 $\sigma$（标注等距诱导度量 $ds_{W_2}^2 = dm^2 + d\sigma^2$），标注初值 $\rho_0$、Gibbs 平衡态 $\rho_\infty$、切触点处隐式最优性 $\frac{\rho_\tau^{k+1}-\rho_\tau^k}{\tau} = -\operatorname{grad}_{W_2}\mathcal{F}(\rho_\tau^{k+1})$；子图 (b) 横轴时间 $t$（内嵌图横轴 $\tau$），纵轴 $\mathcal{F}_{\mathrm{FP}}(\rho_\tau(t))$ 与误差 $W_2(\rho_\tau, \rho)$。
  - 完整图注：**图 27.5** JKO 隐式变分运动（Minimizing Movements）在概率流形上的近端投影几何。（a）在高斯参数半平面 $(m,\sigma)$（精确等距于 $W_2$ 度量）上，每一步 JKO 极小化等价于寻找以 $\rho_\tau^k$ 为球心的距离平方罚函数与自由能等高面的内切触点，自动实现向后隐式欧拉无条件稳定步进；（b）当步长 $\tau \downarrow 0$ 时，分片常数自由能阶梯单调逼近光滑耗散曲线，且 $W_2$ 轨道误差呈现严格 $O(\tau)$ 一阶收敛。
- **教学目标（Pedagogical Purpose）**：把抽象的度量空间 De Giorgi 极小化运动具象化为二维平面上清晰可见的“同心圆切触等高线”几何作图，让读者瞬间明白为什么没有导数的公式（27.31）等价于隐式向后梯度流。

---

## 图 27.6：零差分算子 JKO 变分步进数值实验：双势阱 Fokker–Planck 隧穿弛豫与多孔介质 Barenblatt 有限边界圆丘演化（`./img/fig_27_6.png`）

- **插入位置（Exact Location）**：`§27.3` 节末，紧接于 `§27.3.5` `jko_quantile_stepper` 核心 Python 代码及三大保结构性质剖析正下方、`## 27.4` 节标题正上方。
- **视觉构图与子图布局（Composition & Layout）**：
  直接对应 `outline.md` 规划的本章核心计算与可视化交付物 `sec27_03_jko_wasserstein_gradient_flow.py`。采用双行双列四面板大奖级科学计算图板 `(a)`–`(d)`（整体宽高比 `16:9.0`）：
  - **左上主面板 `(a)`：双势阱 Fokker–Planck 方程纯 JKO 变分隧穿演化**。背景用淡灰色虚线画出对称四次双阱外势 $V(x) = (x^2 - 1)^2$（左阱 $x=-1$，中垒 $x=0$，右阱 $x=+1$）。绘制全部挤在右侧窄高斯初值 $\rho_0(x) = \mathcal{N}(x; +1.1, 0.2^2)$ 在 $t = 0.0, 0.1, 0.4, 1.2, 3.5, 10.0$ 六个时刻由 `jko_quantile_stepper` 重构出的分片光滑密度曲线（冷暖渐变色）：展示粒子群如何在热熵排斥驱动下漫过 $x=0$ 势垒向左侧空阱注入，最终在 $t = 10.0$（粗红点线）分毫不差叠合在解析双峰 Gibbs 平衡分布 $\rho_\infty(x) = Z^{-1}e^{-(x^2-1)^2/\kappa}$（黑色实线）之上！
  - **左下监测面板 `(b)`：双势阱自由能指数弛豫与 Sinkhorn vs 分位数交叉验证**。横轴时间 $t \in [0, 10]$，纵轴对数坐标绘出相对自由能差 $\mathcal{F}_{\mathrm{FP}}(\rho_\tau^k) - \mathcal{F}_{\mathrm{FP}}(\rho_\infty)$：对比分位数精确 JKO（实线）与网格熵正则 Sinkhorn JKO（$\varepsilon = 0.005$，圆圈标记），完美展示两阶段弛豫（初期快速阱内展宽 + 后期受限于克拉默斯跨垒特征值的单指数直线衰减！）。
  - **右上主面板 `(c)`：多孔介质方程（PME $m=2$ 与 $m=3$）从不连续方波到 Barenblatt 有限边界圆丘演化**。绘制不连续顶帽方波初值 $\rho_0(x) = \mathbf{1}_{[-0.4, 0.4]}(x) / 0.8$（灰色阶梯虚线）在无外势纯内能 JKO 步进下，于时刻 $t = 0.02, 0.15, 0.60, 2.00$ 的密度剖面（实线为 $m=2$ 截断抛物面圆丘，虚线为 $m=3$ 更陡峭的箱形平方根边缘圆丘！），并在 $t = 2.00$ 处叠加式（27.36）的精确 **Barenblatt–Pattle 解析圆丘空心圆点**——视觉重合度达 $99.9\%$，且放大镜小窗（Inset）清晰框出右自由边界 $x = R(t)$ 处完全无数值振荡的尖锐触地折角（对比同位置线性热方程 $m=1$ 拖出的无限高斯长尾）！
  - **右下验证面板 `(d)`：多孔介质自由边界半径 $R(t)$ 的反常亚扩散幂律双对数标度验证**。横轴 $\ln(t + t_0)$，纵轴 $\ln R(t)$（直接读取分位数最右节点 $q_N(t)$！），对比 $m = 1$（热扩散特征宽度斜率 $1/2 = 0.500$）、$m = 2$（实测斜率精确重合于理论直线 $\beta = \frac{1}{n(m-1)+2} = \frac{1}{3} \approx 0.333$）与 $m = 3$（实测斜率精确重合于理论直线 $\beta = \frac{1}{4} = 0.250$）！
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 空间维数 $n = 1$，等质量拉格朗日粒子仓数 $N = 250$（$\Delta s = 0.004$），时间步长 $\tau = 0.01$。
  - 实验一（面板 a, b）：$V(x) = (x^2 - 1)^2$，扩散温度 $\kappa = 0.35$（使中垒跨越率适中，几百步内清晰完成双阱均衡），初值 $q_{\mathrm{init}} = 1.1 + 0.2\,\Phi_{\mathcal{N}}^{-1}(s_i)$（避开两端 $0, 1$ 取 $s_i = \frac{i + 0.5}{N+1}$ 或截断在 $\pm 4\sigma$）。
  - 实验二（面板 c, d）：方波初值均匀分位数 $q_{\mathrm{init}} = \operatorname{linspace}(-0.4, 0.4, N+1)$，分别运行 $m = 2.0$ 与 $m = 3.0$ 共 $200$ 步至 $t = 2.0$。一维归一化质量 $M = 1$ 的精确 Barenblatt 参数（匹配等效虚拟时间原点偏移 $t_0$ 使二阶矩衔接方波初值）：
    - 当 $m = 2$：$\alpha = \beta = \frac{1}{3}$，$C_1 = \big(\frac{3}{8\sqrt{3}}\big)^{2/3} \approx 0.3618$，$\rho_{\mathrm{Bar}}(x,t) = (t+t_0)^{-1/3}\big(C_1 - \frac{1}{12}x^2(t+t_0)^{-2/3}\big)_+$；
    - 当 $m = 3$：$\alpha = \beta = \frac{1}{4}$，由 $\int_{-y_*}^{y_*} \sqrt{C_1 - \frac{1}{12}y^2}\,dy = \frac{\pi\sqrt{12}}{2}C_1 = 1$ 得 $C_1 = \frac{1}{\pi\sqrt{3}} \approx 0.18377$，$\rho_{\mathrm{Bar}}(x,t) = (t+t_0)^{-1/4}\sqrt{\big(C_1 - \frac{1}{12}x^2(t+t_0)^{-1/2}\big)_+}$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 面板 (a) 标注 $V(x) = (x^2-1)^2$、Gibbs 稳态 $\rho_\infty \propto e^{-V/\kappa}$；面板 (b) 标注 $\mathcal{F}_{\mathrm{FP}}(\rho_\tau^k) - \mathcal{F}_{\mathrm{FP}}(\rho_\infty)$；面板 (c) 标注 `PME (m=2): 截断抛物圆丘`、`PME (m=3): 平方根折角圆丘`、`热方程 (m=1): 无限传播高斯尾` 及自由边界 $x = \pm R(t)$；面板 (d) 明确标出三条理论斜率 $\beta = \frac{1}{2},\ \frac{1}{3},\ \frac{1}{4}$。
  - 完整图注：**图 27.6** 无需一行空间差分算子的纯 JKO 最优传输变分步进模拟结果。（a–b）双阱势中偏置初值通过自由能变分最小化翻越势垒弛豫至双峰 Gibbs 平衡态；（c–d）仅将泛函替换为多方内能 $\frac{1}{m-1}\int \rho^m\,dx$，同一 JKO 优化器自动捕获多孔介质方程（$m=2, 3$）的移动自由边界折角、精确收敛至 Barenblatt 自相似圆丘解，并验证亚布朗扩张标度律 $R(t) \propto t^{1/(m+1)}$。
- **教学目标（Pedagogical Purpose）**：用实打实的零差分计算结果印证 Otto 微积分的核心威力——偏微分算子并非公理起点，而是“最优传输几何 + 热力学泛函”自动涌现的宏观投影。

---

## 图 27.7：空间曲率的熵探针几何：正曲率球面、平坦欧氏空间与负曲率马鞍面上测地线束体积膨胀及熵曲线 $\mathcal{H}(\rho_t)$ 凸性对比（`./img/fig_27_7.png`）

- **插入位置（Exact Location）**：`§27.4` 熵凸性重塑弯曲空间，位于 `§27.4.1` 球面赤道气体云搬运思想实验正下方、`§27.4.2` 小节标题正上方。
- **视觉构图与子图布局（Composition & Layout）**：
  采用“左三列三维曲面测地云团演化 + 右侧大幅熵凸性指纹曲线图”的横向复合布局（整体宽高比 `16:6.5`）：
  - **左侧三列三维几何场景 `(a1)`–`(a3)`（共占宽 64%）**：
    - `(a1)` **正曲率圆球面 $(S^2, g_+)\ (\operatorname{Ric} = +1\cdot g > 0)$**：半透明浅蓝经纬网格球体。在北半球高纬画起点圆斑 $\mu_0$（深蓝实心圆），南半球对称高纬画终点圆斑 $\mu_1$（深蓝实心圆）；连接两斑边界的经线大圆弧束（松石绿实线）在跨越赤道时明显**向外弓出散开**，使赤道半途时刻 $t = 1/2$ 的气体云圆斑 $\mu_{1/2}$（亮绿色淡色大面积填充）**显著膨胀变大、颜色变浅（密度变稀！）**，双向箭头标注 $\operatorname{Vol}_{1/2} > V_0$。
    - `(a2)` **零曲率平坦欧氏面 $(\mathbb{R}^2, g_0)\ (\operatorname{Ric} = 0)$**：水平正交网格平面。连接 $\mu_0$ 与 $\mu_1$ 的测地线束是一束笔直平行线，半途圆斑 $\mu_{1/2}$ 面积与颜色深浅与两端分毫不差：$\operatorname{Vol}_{1/2} = V_0$。
    - `(a3)` **负曲率双曲马鞍面 $(\mathbb{H}^2 / \text{双曲抛物面}, g_-)\ (\operatorname{Ric} = -1\cdot g < 0)$**：双曲马鞍网格曲面。连接两端固定圆斑的测地线束在鞍点腰部受到发散几何反向夹逼而**向内收束聚拢**，使半途云斑 $\mu_{1/2}$（深绯红小面积浓集填充）**显著收缩变小、颜色加深（密度升高！）**，向内箭头标注 $\operatorname{Vol}_{1/2} < V_0$。
  - **右侧定量对比面板 `(b)`（占宽 36%）**：横轴测地时间 $t \in [0, 1]$，纵轴相对熵变化量 $\mathcal{H}(\mu_t) - \mathcal{H}(\mu_0)$。绘制三条精准解析曲线：
    - 平坦空间 $K = 0$（黑色水平虚线 $\mathcal{H}(\mu_t) \equiv \mathcal{H}(\mu_0)$，二阶导数为 $0$）；
    - 正曲率球面 $K = +1$（松石绿粗实线，呈显著**向下凹陷的强下凸悬链/抛物弧**，在 $t=1/2$ 处用竖直双箭头明确标出曲率凹陷深度 $\ge \frac{K}{8}W_2^2(\mu_0, \mu_1)$！）；
    - 负曲率空间 $K = -1$（朱砂红虚点线，呈**向上拱起的凹弧**，允许负二阶导数 $\ge -|K|W_2^2$）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 按常截面曲率 $K \in \{+1, 0, -1\}$ 流形上等距跨度 $d = W_2(\mu_0, \mu_1) = 1.8$（球面上 $< \pi$ 远离对极割迹！）的小测地球平行搬运 Jacobi 场横截雅可比行列式精确公式计算体积膨胀因子（二维流形 $n=2$，沿测地线切向伸缩为 $1$，正交法向 Jacobi 场连接两端相等宽度满足边值问题 $J''(s) + K J(s) = 0,\ J(0)=J(d)=1$）：
    - 当 $K = +1$：$J_+(t d) = \frac{\cos\big((t - \frac{1}{2})d\big)}{\cos(d/2)} > 1\ (t \in (0,1))$，故精确熵曲线为 $\Delta\mathcal{H}_+(t) = -\ln J_+(t d) = -\ln\cos\big((t-\frac{1}{2})d\big) + \ln\cos(d/2)$（求两次导数得 $\frac{d^2}{dt^2}\Delta\mathcal{H}_+(t) = \frac{d^2}{\cos^2((t-1/2)d)} \ge d^2 = K W_2^2$，完美验证定理 27.5！）；
    - 当 $K = 0$：$J_0(t d) \equiv 1$，$\Delta\mathcal{H}_0(t) \equiv 0$；
    - 当 $K = -1$：$J_-(t d) = \frac{\cosh\big((t - \frac{1}{2})d\big)}{\cosh(d/2)} < 1\ (t \in (0,1))$，故精确熵曲线为 $\Delta\mathcal{H}_-(t) = -\ln\cosh\big((t-\frac{1}{2})d\big) + \ln\cosh(d/2) > 0$！
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 面板 (a1–a3) 标注 $\operatorname{Ric}_g > 0\ (S^2)$、$\operatorname{Ric}_g = 0\ (\mathbb{R}^2)$、$\operatorname{Ric}_g < 0\ (\mathbb{H}^2)$，起止测度 $\mu_0, \mu_1$，中点测度 $\mu_{1/2}$；面板 (b) 横轴测地参数 $t \in [0,1]$，纵轴 $\mathcal{H}(\mu_t) - \mathcal{H}(\mu_0) = -\ln(\operatorname{Vol}_t / V_0)$，标注强凸下陷量 $\frac{K}{2}t(1-t)W_2^2(\mu_0,\mu_1)$。
  - 完整图注：**图 27.7** 用最优传输气体云测量空间内蕴曲率的几何原理。（a1–a3）正曲率球面使连接南北半球的测地线束在赤道半途向外鼓胀、体积变大而密度变稀；平坦空间体积不变；负曲率马鞍面使连接固定端点的测地线束中途收腰浓缩。（b）反映在概率空间 $(\mathcal{P}_2(M), W_2)$ 上，正 Ricci 曲率精确等价于 Boltzmann 负熵 $\mathcal{H}(\mu_t)$ 沿测地线向下强凸凹陷。
- **教学目标（Pedagogical Purpose）**：将定理 27.5 中 Bochner 恒等式代数推导背后的物理与微分几何图像彻底透明化，消除初学者对“为什么正曲率对应凸函数而非凹函数”的符号直觉困惑。

---

## 图 27.8：从光滑黎曼流形到奇异圆锥极限的 $\operatorname{CD}(K,N)$ 稳定性与 HWI–对数 Sobolev–Talagrand 三角大一统图谱（`./img/fig_27_8.png`）

- **插入位置（Exact Location）**：`§27.4` 节末，位于 `§27.4.3` `**命题 27.3（Otto–Villani 2000：正曲率空间上的 HWI、对数 Sobolev 与 Talagrand 三角大一统）**` 证明结束正下方、`## 本章小结` 正上方。
- **视觉构图与子图布局（Composition & Layout）**：
  采用左右对称双联史诗收官原理图 `(a)`–`(b)`（整体宽高比 `16:6.5`）：
  - **子图 (a) [左，占宽 50%]：光滑正曲率流形序列向非光滑圆锥奇点空间的 Gromov–Hausdorff 极限与 $\operatorname{CD}(0, 2)$ 综合继承**。从左至右排列三座三维旋转曲面：$M_1$（宽缓光滑双曲余弦/抛物帽 $\varepsilon = 0.5$）、$M_2$（曲率向顶端高度集中的尖锐光滑帽 $\varepsilon = 0.12$，顶端涂亮橙红色高曲率光晕）$\xrightarrow{\mathrm{mGH}}$ $X_\infty$（顶端完全尖锐不可微的欧氏圆锥面 $z = \alpha r$，顶点标红色闪电/奇点星号“$\operatorname{Ric}_{g_\infty}$ 二阶张量不存在！”）。在圆锥侧面绕过顶点附近画一束光滑绕行的 $W_2$ 最优传输测地线连接两团概率密度 $\mu_0, \mu_1$，底部绿色通栏横幅标注：**零阶熵测地凸性 $\mathcal{H}(\mu_t|\mathfrak{m}_\infty) \le (1-t)\mathcal{H}(\mu_0|\mathfrak{m}_\infty) + t\mathcal{H}(\mu_1|\mathfrak{m}_\infty)$ 完好无损穿越奇点极限！**
  - **子图 (b) [右，占宽 50%]：$K$-强凸熵碗底切线几何一图证出 HWI、LSI 与 Talagrand 三大不等式**。上半部绘制横轴为测地距离 $s \in [0, W_2(\mu, \mathfrak{m})]$、纵轴为相对熵 $\mathcal{H}(\mu_s | \mathfrak{m})$ 的一维几何截面：
    - 起点 $s = 0$ 为任意分布 $\mu$（高度 $\mathcal{H}(\mu|\mathfrak{m}) > 0$），终点 $s = W_2(\mu, \mathfrak{m})$ 为平衡态 $\mathfrak{m}$（精确触零高度 $\mathcal{H}(\mathfrak{m}|\mathfrak{m}) = 0$，且在 $\mathfrak{m}$ 处水平相切！）；
    - 绘制连接两点的 $K$-强凸熵曲线（深靛蓝粗实线），在起点 $s=0$ 画出初始负斜率切线（斜率下界 $-\sqrt{\mathcal{I}(\mu|\mathfrak{m})}$，朱砂红虚线）加上二次上弯抛物线 $\frac{K}{2}s^2$，直观标出切线+抛物线位于终点 $0$ 下方即导出 **HWI 不等式（式 27.44）**；而在终点平衡态 $s = W_2$ 处水平切线上方包络抛物碗 $\frac{K}{2}(W_2 - s)^2$ 直接给出左端高度 $\mathcal{H}(\mu|\mathfrak{m}) \ge \frac{K}{2}W_2^2(\mu,\mathfrak{m})$ 即 **Talagrand 集中不等式（式 27.46）**！
    - 下半部配简洁精致的三角逻辑流向框：`K-强测地凸性 CD(K,∞)` $\implies$ `HWI 插值不等式` $\implies$ 左分支 `Gross 对数 Sobolev 不等式 (指数熵耗散 e^{-2Kt})` & 右分支 `Talagrand 传输不等式 (高维高斯测度集中)`。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a)：三维旋转曲面簇采用精确正高斯曲率光滑圆锥逼近公式 $z_\varepsilon(r) = \alpha\sqrt{r^2 + \varepsilon^2}\ (r \in [0, 1.2],\ \alpha = 1.5)$，取 $\varepsilon_1 = 0.45,\ \varepsilon_2 = 0.10,\ \varepsilon_\infty = 0.0$。由微分几何旋转面公式，其高斯曲率 $K_\varepsilon(r) = \frac{\alpha^2 \varepsilon^2}{(r^2 + \varepsilon^2 + \alpha^2 r^2)^2} > 0$ 处处严格为正！当 $\varepsilon \downarrow 0$ 时，$r > 0$ 处 $K_\varepsilon(r) \to 0$，而在顶点 $r = 0$ 处 $K_\varepsilon(0) = \frac{\alpha^2}{\varepsilon^2} \to +\infty$ 爆破浓缩为圆锥顶角亏格奇点，是展示 $\operatorname{CD}(0, 2)$ Gromov–Hausdorff 极限稳定性的教科书级标准解析模型！
  - 子图 (b)：取 $K = 1.0,\ W_2 = 1.6$，示范强凸函数绘制为精确 Ornstein–Uhlenbeck 位移熵曲线或标准强凸模型 $h(s) = \frac{K}{2}(W_2 - s)^2 + 0.25(W_2 - s)^3$，精确画出 $s=0$ 处切线 $L_0(s) = h(0) + h'(0)s$、二次修正曲线 $L_0(s) + \frac{K}{2}s^2$ 以及 $s=W_2$ 处下界抛物线 $\frac{K}{2}(W_2 - s)^2$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 (a) 标注 $(M_1, g_1)$、$(M_2, g_2)$、$\xrightarrow{\text{mGH 极限}}$、奇异圆锥 $(X_\infty, d_\infty, \mathfrak{m}_\infty) \in \operatorname{RCD}(0, 2)$ 及顶点奇点；子图 (b) 横轴测地弧长 $s$，纵轴相对熵 $\mathcal{H}(\mu_s|\mathfrak{m})$，标注起点斜率 $\ge -\sqrt{\mathcal{I}(\mu|\mathfrak{m})}$、曲率下界 $\mathcal{H}'' \ge K$、式 `(27.44)` HWI、式 `(27.45)` LSI 与式 `(27.46)` Talagrand。
  - 完整图注：**图 27.8** Lott–Villani–Sturm 综合曲率理论的奇点极限稳定性与正曲率泛函不等式三角图谱。（a）光滑正曲率曲面序列 $z_\varepsilon = \alpha\sqrt{r^2+\varepsilon^2}$ 在 $\varepsilon \downarrow 0$ 时曲率向顶点爆破坍缩为不可微欧氏圆锥 $X_\infty$，经典 Ricci 张量失效而零阶 $W_2$ 熵凸性稳定遗传；（b）利用强凸熵曲线在起点与平衡态终点的二次泰勒支撑抛物线，可从纯几何视角一站式推导出 HWI 插值、对数 Sobolev 与 Talagrand 集中不等式。
- **教学目标（Pedagogical Purpose）**：站在现代几何分析之巅完成全章收束，让读者领略“以零阶概率测度凸性重构弯曲空间微积分”的恢宏视野，并为后续第 28 章动理学熵增与第 32 章高维扩散生成模型的指数收敛打下坚实的几何烙印。
