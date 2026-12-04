# 第 24 章插图与可视化设计清单（chap_24_fig.md）

本文件严格对应《流形、场与演化：偏微分方程的物理图景、几何结构与计算实验》正文文件 `chap_24.md` 中的全部 8 幅插图占位块（`图 24.1` 至 `图 24.8`），供后续科学绘图与可视化渲染管线逐图精确复现。所有符号严格遵守全书全局唯一符号契约（如空间边界单位外法向 $\boldsymbol{\nu}$、透镜折射率 $\eta_{\mathrm{opt}}$、拉普拉斯算子 $\Delta$ 与 Laplace–Beltrami 算子 $\Delta_g$、Hessian 矩阵 $D^2 u$、实偏导数 $\partial^\alpha$、Hölder 空间 $C^{k,\gamma}(\bar{\Omega})$ 等）。

## 插图汇总总表

| 图号 | 插图标题 | 对应小节与插入位置 | 图件类型（几何原理图 / 物理机制图 / 数值模拟可视化） | 推荐绘制方式 |
| :--- | :--- | :--- | :--- | :--- |
| **图 24.1**（`./img/fig_24_1.png`） | 二维闭曲面的共形制服化三分图景与球面 Möbius 气泡浓缩 / Kazdan–Warner 滑脱机制 | `§24.1.4` 球面正曲率陷阱（紧接于命题 24.1 证明完毕之后） | 几何原理图 / 变分地形图解 | HTML5/SVG 矢量图（Mathematica 精确解算） |
| **图 24.2**（`./img/fig_24_2.png`） | Sobolev 临界悬崖上的 Aubin–Talenti 气泡序列 $U_{\lambda, 0}$——能量守恒与尖峰坍缩几何 | `§24.2.2` 临界指数悬崖（紧接于式（24.29）及气泡浓缩分析之后） | 几何原理图 / 精确解析曲线 | HTML5/SVG 矢量图（Mathematica 精确解算） |
| **图 24.3**（`./img/fig_24_3.png`） | Schoen 正质量破局图解——局部气泡嫁接格林函数尾迹与 Kelvin 反演渐近平坦引力时空 $(M \setminus \{p\}, \hat{g})$ | `§24.2.4` Schoen 的绝世神来之笔（紧接于定理 24.3 及延伸视野框之后） | 几何原理图 / 物理跨界机制图 | HTML5/SVG 矢量图（Mathematica 精确解算） |
| **图 24.4**（`./img/fig_24_4.png`） | Monge–Ampère 算子的余子式椭圆锥 $\{D^2 u > 0\}$——正曲率碗面（椭圆）vs 负曲率马鞍面（双曲特征渐近网） | `§24.3.1` 从外蕴高斯曲率到 Monge–Ampère 方程（紧接于命题 24.2 及几何透视框之后） | 几何原理图 | HTML5/SVG 矢量图（Mathematica 精确解算） |
| **图 24.5** | Alexandrov 次微分法映射 $\partial u$ 的斜率面积推前几何与圆锥支撑超平面极值包络 | `§24.3.3` 平行超平面推升几何（紧接于推论 24.1 证明完毕之后） | 几何原理图 | HTML5/SVG 精确对偶多面体矢量图（`./img/fig_24_5.png`） |
| **图 24.6** | 现代自由曲面透镜定制光斑光学原理——斯涅尔折射偏折、光线管能量守恒与最优传输边界映射 $\nabla u(\Omega) = \Omega^*$ | `§24.4.1` 物理与工程现场（紧接于式（24.53）及最优传输物理诠释之后） | 物理机制图 | HTML5/SVG 三维透视光路矢量图（`./img/fig_24_6.png`） |
| **图 24.7** | Pogorelov 柱状折痕奇点反例与 Caffarelli John 椭球仿射重归一化 $T_h : S_h(x_0) \to \tilde{S}$ 几何 | `§24.4.2` 奇点警钟与仿射重整化奇迹（紧接于定理 24.5 几何证明思想解剖之后） | 几何原理图 / 奇异曲面可视化 | HTML5/SVG 精确三维截面与仿射映射矢量图（`./img/fig_24_7.png`） |
| **图 24.8** | 自由曲面透镜“星环徽标”定制光斑数值实验——反演透镜表面剖面、Laguerre 传输网格与二十万条三维斯涅尔光线追踪成像 | `§24.4.3` 计算实验室（紧接于 Python 核心算法代码与物理剖析之后） | 数值模拟可视化（交付物 `sec24_04_freeform_lens_caustic_design.py`） | HTML5/SVG + Python 半离散 OT 与百万条三维斯涅尔光线追踪四联图（`./img/fig_24_8.png`） |

---

## 图 24.1：二维闭曲面的共形制服化三分图景与球面 Möbius 气泡浓缩 / Kazdan–Warner 滑脱机制（`./img/fig_24_1.png`）

- **插入位置（Exact Location）**：`chap_24.md` 之 `§24.1.4 球面正曲率陷阱：Möbius 非紧对称群、Moser–Trudinger 临界不等式与 Kazdan–Warner 阻碍`，紧接于 **命题 24.1** 证明完毕之后。
- **视觉构图与子图布局（Composition & Layout）**：
  - 上下两层复合大面板，整体宽高比 `16:10`，采用白底学术精装配色（深海蓝 `#1B4F72`、翡翠绿 `#1E8449`、琥珀金 `#D68910`、珊瑚红 `#C0392B`）。
  - **上层（三联横向并排 `(a1)`–`(a3)`：「Gauss–Bonnet 拓扑守恒律决定的三类常曲率制服化宇宙」）**：
    - `(a1)` 亏格 $\mathfrak{g}=0\ (\chi=2)$：左侧凹凸起伏的花生状变形球面（表面按高斯曲率 $K_g$ 红蓝冷暖着色，含局部负曲率腰部），经共形箭头 $\tilde{g}=e^{2u}g$ 化为右侧纯正曲率圆球面 $S^2$（均匀暖红 $K_{\tilde{g}} \equiv +1$，表面正交经纬小圆保持正圆保角特征）；
    - `(a2)` 亏格 $\mathfrak{g}=1\ (\chi=0)$：左侧三维嵌入甜甜圈环面（外圈正曲率暖红、内圈负曲率冷蓝，总和抵消为零），经 $\tilde{g}=e^{2u}g$ 化为右侧对边粘合的平坦欧氏环面 $\mathbb{T}^2$（纯白/浅灰网格 $K_{\tilde{g}} \equiv 0$）；
    - `(a3)` 亏格 $\mathfrak{g}=2\ (\chi=-2)$：左侧非均匀双孔椒盐卷饼曲面，经严格凸泛函 $\mathcal{J}_-$ 松弛为右侧常负曲率双曲双孔曲面（均匀深海蓝 $K_{\tilde{g}} \equiv -1$）。
  - **下层（左右双联 `(b1)` 与 `(b2)`：「球面 Möbius 共形膨胀气泡与 Kazdan–Warner 倾斜滑脱」）**：
    - `(b1)` 绘制单位球面 $S^2$ 在 $\lambda = 1, 2.5, 6$ 下的 Möbius 共形经纬网 $\phi_\lambda(z) = \lambda z$ 拉回图像：原本均匀分布的经纬方格随 $\lambda \to +\infty$ 整体向北极 $(0,0,1)$ 剧烈聚拢，面积元密度 $e^{2u_\lambda}$ 在北极耸立成红色针状气泡峰值；
    - `(b2)` 绘制一维 Möbius 膨胀参数 $\ln\lambda \in [-3, 4]$ 上的变分能量泛函剖面对比曲线：翡翠绿曲线绘出双曲常负曲率泛函 $\mathcal{J}_-$（两端高高翘起的严格凸碗，唯一极小点锁死在碗底）；深海蓝水平实线绘出球面常正曲率泛函 $\mathcal{J}_1[u_\lambda] \equiv 0$（临界 Moser–Trudinger–Onofri 水平山谷，非紧平移不变）；珊瑚红单调下降曲线绘出线性倾斜曲率 $K(x) = 1 + 0.3 x_3$ 下的泛函 $\mathcal{J}_K[u_\lambda]$（随 $\ln\lambda \to +\infty$ 严格单调滑向负值水平渐近线 $-2\pi\ln(1.3)$，无任何临界驻点！）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 上层 `(a1)` 变形球面参数化：$r(\theta,\varphi) = 1 + 0.28 P_2(\cos\theta) + 0.12\sin^2\theta\cos(2\varphi)$，$\theta \in [0,\pi],\ \varphi \in [0,2\pi]$。
  - 下层 `(b1)` 球极坐标变换：对球面点 $(\theta, \varphi)$，$z = \cot(\theta/2)e^{i\varphi}$，共形因子精确按式（24.15）计算：
    $$e^{2u_\lambda(\theta)} = \frac{4\lambda^2}{\big[(1+\lambda^2) + (1-\lambda^2)\cos\theta\big]^2}$$
  - 下层 `(b2)` 在试验族 $u_\lambda$ 上精确积分式（24.13）对应 $K(x_3) = 1 + \varepsilon x_3\ (\varepsilon = 0.3)$：因 $\frac{1}{2}\int_{S^2}|\nabla u_\lambda|^2 + \int_{S^2} u_\lambda \equiv 0$（式（24.16）），能量精确简化为显式解析函数（令 $\mu = \lambda^2$，$x_3 = \frac{1-s}{1+s}$，注意南极投影 $z = \frac{x_1+ix_2}{1+x_3}$ 下 $|z|^2 = s = \frac{1-x_3}{1+x_3} \iff x_3 = \frac{1-s}{1+s}$）：
    $$\mathcal{J}_{1+\varepsilon x_3}[u_\lambda] = -2\pi \ln\left( 1 + \varepsilon \int_0^\infty \frac{1-s}{1+s}\cdot \frac{\mu}{(1+\mu s)^2}\,ds \right) = -2\pi \ln\left( 1 + \varepsilon\frac{\mu^2 - 1 - 2\mu\ln\mu}{(\mu - 1)^2} \right)$$
    当 $\lambda = \sqrt{\mu} \to 0^+$ 时趋于 $-2\pi\ln(1-\varepsilon)$，当 $\lambda \to +\infty$ 时严格单调下降趋于 $-2\pi\ln(1+\varepsilon)$，导数处处严格为负！
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 上层标注：$\tilde{g} = e^{2u}g$，$\int_\Sigma K_{\tilde{g}}\,dA_{\tilde{g}} = 2\pi\chi(\Sigma)$，$\chi=2\ (K_{\tilde{g}}=+1)$、$\chi=0\ (K_{\tilde{g}}=0)$、$\chi=-2\ (K_{\tilde{g}}=-1)$。
  - 下层标注：Möbius 膨胀 $\phi_\lambda(z)=\lambda z$，$e^{2u_\lambda}\,dA_{g_0} \rightharpoonup 4\pi\delta_{\text{北极}}$；横轴 $\ln\lambda$，纵轴 $\mathcal{J}[u_\lambda]$，曲线标注「$\chi<0$：严格凸碗（定理 24.1）」、「$S^2,\ K\equiv 1$：Onofri 临界平坦谷 $\mathcal{J}_1\equiv 0$」、「$S^2,\ K=1+0.3x_3$：Kazdan–Warner 倾斜滑脱（无驻点！）」。
  - **图注（Caption）**：图 24.1 二维闭曲面的共形制服化与球面 Kazdan–Warner 阻碍几何。(a1)–(a3) Gauss–Bonnet 定理按拓扑亏格将常曲率度量划分为球面正曲率、环面零曲率与高亏格常负曲率三大类；(b1) 球面非紧 Möbius 共形变换群驱动面积向北极浓缩生成气泡；(b2) 单调微扰曲率 $K(x)=1+\varepsilon x_3$ 打破共形平衡，使能量沿气泡浓缩方向单调滑落而彻底丧失临界点。
- **教学目标（Pedagogical Purpose）**：让读者一眼看懂拓扑守恒律如何主宰 PDE 解的曲率符号，并直观领悟为何非紧李群对称性在球面正曲率问题中既是临界不等式的等号来源，又是阻碍变分极小化的幕后推手。

---

## 图 24.2：Sobolev 临界悬崖上的 Aubin–Talenti 气泡序列 $U_{\lambda, 0}$——能量守恒与尖峰坍缩几何（`./img/fig_24_2.png`）

- **插入位置（Exact Location）**：`chap_24.md` 之 `§24.2.2 临界指数悬崖、Yamabe 不变量与 1960 年的气泡浓缩惊魂`，紧接于式（24.29）及气泡浓缩分析段落之后。
- **视觉构图与子图布局（Composition & Layout）**：
  - 左右双联面板 `(a)` 与 `(b)`，整体宽高比 `16:6.8`。
  - **子图 (a)「球极投影与共形重标度尖峰几何」**：上半部绘制三维透明单位球面 $S^n$（以二维球面示意），北极 $N$ 发出灰色投影射线穿过球面点落向底面切空间 $\mathbb{R}^n$；用三圈由疏变密的同心彩色纬线圈（琥珀金 $\lambda=1$、宝蓝 $\lambda=0.25$、珊瑚红 $\lambda=0.06$）展示球面上等体积帽盖经南极收缩映射投影到 $\mathbb{R}^n$ 原点邻域时，半径按 $\lambda$ 剧烈缩小的几何过程。
  - **子图 (b)「三维 Aubin–Talenti 气泡剖面 $U_{\lambda,0}(r)$ 与尺度不变双守恒仪表盘」**：横轴径向坐标 $r = |x| \in [-2.5, 2.5]$，纵轴函数值 $U_{\lambda, 0}(r) \in [0, 6.2]$。绘制三维空间（$n = 3$，故幂指数 $\frac{n-2}{2} = \frac{1}{2}$，$2^* = 6$）下 $\lambda = 1.0$（琥珀金平缓钟形曲线，峰值 $\sqrt{2} \approx 1.414$）、$\lambda = 0.25$（宝蓝窄峰，峰值 $2\sqrt{2} \approx 2.828$）、$\lambda = 0.06$（珊瑚红冲天尖刺，峰值 $\sqrt{2/0.06} \approx 5.774$，外侧翅膀贴近零轴）三条精确曲线；右上角内嵌微型分组柱状图，对比三个 $\lambda$ 值下的峰值 $\|U_{\lambda,0}\|_{L^\infty}$（节节暴涨）、$L^2$ 范数 $\|U_{\lambda,0}\|_{L^2(B_2)}$（随 $\lambda\downarrow 0$ 萎缩趋零）与临界双范数 $\frac{4(n-1)}{n-2}\|\nabla U_{\lambda,0}\|_{L^2}^2$ 及 $\|U_{\lambda,0}\|_{L^6}^6$（高度纹丝不动，精确锁死在常数水平线上！）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 严格采用式（24.28）在三维 $n = 3$ 下的精确解析公式：
    $$U_{\lambda, 0}(r) = \left(\frac{2\lambda}{\lambda^2 + r^2}\right)^{1/2}, \qquad r \in [-2.5, 2.5],\ \lambda \in \{1.0, 0.25, 0.06\}$$
  - 内嵌柱状图精确理论数值（$n = 3$，$\operatorname{Vol}(S^3) = 2\pi^2 \approx 19.7392$，$c_3 = 8$）：
    - 临界体积守恒量：$\int_{\mathbb{R}^3} U_{\lambda, 0}^6\,dx \equiv 2\pi^2 \approx 19.74$（归一化显示为 $1.00$）；
    - 临界共形梯度能：$8\int_{\mathbb{R}^3} |\nabla U_{\lambda, 0}|^2\,dx \equiv 6 \times 2\pi^2 = 12\pi^2 \approx 118.44$，Yamabe 商 $\mathcal{Q}_{\mathbb{R}^3}[U_{\lambda,0}] \equiv 6(2\pi^2)^{2/3} \approx 43.86$；
    - 次临界局部 $L^2(B_2)$ 能量：$\int_0^2 \frac{2\lambda}{\lambda^2+r^2}\cdot 4\pi r^2\,dr = 8\pi\lambda\big(2 - \lambda\arctan(2/\lambda)\big) \to 0\ (\lambda \downarrow 0)$！
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 (a)：$S^n$，$\mathbb{R}^n$，球极投影 $\pi_N$，浓缩尺度 $\lambda \downarrow 0$。
  - 子图 (b)：横轴 $x_1\ (r=|x|)$，纵轴 $U_{\lambda,0}(x) = \big(\frac{2\lambda}{\lambda^2+|x|^2}\big)^{\frac{n-2}{2}}\ (n=3)$；尖刺旁向上红箭头标注「$U_{\lambda,0}(0) = (2/\lambda)^{1/2} \to +\infty$」，两侧向下灰箭头标注「$x \neq 0:\ U_{\lambda,0}(x) \to 0$（$H^1$ 弱收敛于 $0$！）」；内嵌图柱标「$\|U\|_{L^\infty}\uparrow\infty$」、「$\|U\|_{L^2(B_2)}\downarrow 0$」、「$\mathcal{Q}[U_{\lambda,0}] \equiv \Lambda(S^3)$（守恒！）」。
  - **图注（Caption）**：图 24.2 Sobolev 临界指数 $2^* = \frac{2n}{n-2}$ 处的 Aubin–Talenti 气泡浓缩机制。(a) 球面共形缩放投影到平坦切空间形成中心聚集波包；(b) 三维标准气泡族 $U_{\lambda,0}$ 在 $\lambda \downarrow 0$ 时中心振幅发散、处处趋于零函数，却保持梯度 $L^2$ 能量与 $L^6$ 体积分毫不变，直观揭示 Yamabe（1960）一致有界断言失效与 Rellich 紧性破裂的几何本质。
- **教学目标（Pedagogical Purpose）**：将第 11 章与第 24 章共通的“弱收敛于零却不强收敛于零”的临界气泡幽灵具象化为清晰可感的函数曲线与守恒量对比。

---

## 图 24.3：Schoen 正质量破局图解——局部气泡嫁接格林函数尾迹与 Kelvin 反演渐近平坦引力时空 $(M \setminus \{p\}, \hat{g})$（`./img/fig_24_3.png`）

- **插入位置（Exact Location）**：`chap_24.md` 之 `§24.2.4 Schoen（1984）的绝世神来之笔：格林函数渐近平坦时空与正质量定理一剑封喉`，紧接于 **定理 24.3** 及延伸视野引用框下方。
- **视觉构图与子图布局（Composition & Layout）**：
  - 左右双联宽幅图解 `(a)` 与 `(b)`，整体宽高比 `17:7.5`。
  - **子图 (a)「Aubin 粗暴截断 vs Schoen 全局格林尾迹光滑焊接剖面图」**：横轴径向距离 $r \in [0, 1.2]$，纵轴测试函数幅值。用灰蓝色虚线画纯气泡核 $(2\lambda)^{(n-2)/2}(\lambda^2+r^2)^{-(n-2)/2}$；在过渡环带 $r \in [\rho, 2\rho]\ (\rho = 0.45)$ 内对比两条分支：
    1. 珊瑚红实线（Aubin 局部截断 $\eta U_{\lambda,0}$）：在 $r \in [\rho, 2\rho]$ 被强行压低至零轴 $0$，折弯处高亮红色阴影标注「截断梯度惩罚 $+O(\lambda^{n-2})$（$n=3,4,5$ 时淹没局部曲率项！）」；
    2. 翡翠绿实线（Schoen 焊接波包 $\Psi_{\lambda,\rho}$）：在 $r \ge 2\rho$ 顺滑接上全局正格林函数尾迹 $(2\lambda)^{(n-2)/2}\big(r^{2-n} + A(p) + O(r)\big)$，与纯 $r^{2-n}$ 虚线之间隔开一段清晰的正抬升间隙 $+A(p) > 0$，标注「无缝对接导出负能量收益 $-\gamma_n A(p)\lambda^{n-2} < 0$！」。
  - **子图 (b)「穿孔吹胀度量 $\hat{g} = G_p^{4/(n-2)}g$ 的渐近平坦引力漏斗几何」**：左侧绘制紧致弯曲闭流形 $(M, g)$（如三维/二维环柄流形）并在顶端刺穿基点 $p$（红色星标）；经中间双向几何变换箭头 $\hat{g} = G_p^{4/(n-2)}g$ 与开尔文反演 $y = x/|x|^2\ (|y|=1/r \to \infty)$，右侧绘出三维空间中张开的完备渐近平坦空间曲面（类似史瓦西黑洞赤道嵌入抛物旋转漏斗 Flamm's Paraboloid，但底部封口为原流形全局拓扑手柄 $M \setminus B_\rho(p)$，上方外沿无限展平趋近水平欧氏网格 $\{z = \text{const}\}$）！在远场喇叭口侧壁用琥珀金切线标出向下弯曲的渐近引力势斜率 $\hat{g}_{ij}(y) \approx \big(1 + \frac{4}{n-2}\frac{A(p)}{|y|^{n-2}}\big)\delta_{ij}$，旁附物理徽章标注「$R_{\hat{g}} \equiv 0$（零局部能量密度） + 广义相对论正质量定理 $\implies m_{\mathrm{ADM}} \propto A(p) > 0$！」。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a) 绘图参数（取三维 $n = 3$，$\lambda = 0.08$，$\rho = 0.45$，$A(p) = 0.65$）：
    - 气泡核：$u_{\mathrm{core}}(r) = \sqrt{\frac{2\lambda}{\lambda^2 + r^2}}$；
    - 格林尾迹：$u_{\mathrm{Green}}(r) = \sqrt{2\lambda}\big(\frac{1}{r} + A(p) + 0.12 r\big)$；
    - 光滑五次多项式过渡权函数 $\chi(s) = 1 - 10s^3 + 15s^4 - 6s^5\ (s = \frac{r-\rho}{\rho} \in [0,1])$，绘出 $\Psi_{\lambda,\rho}(r) = \chi u_{\mathrm{core}} + (1-\chi) u_{\mathrm{Green}}$ 与 Aubin 截断 $\chi u_{\mathrm{core}}$。
  - 子图 (b) 渐近平坦漏斗三维曲面（Flamm 型旋转嵌入剖面 + 底部环柄封顶）：远场 $R = \sqrt{y_1^2 + y_2^2} \in [1.2, 6.0]$ 采用史瓦西型正质量弯曲高度 $z(R) = -\sqrt{8 m_{\mathrm{ADM}}(R - 2 m_{\mathrm{ADM}})}$ 的平滑无视界延拓 $z(R) = 2.2\sqrt{\ln(1 + R^2/1.5)}$ 或上开口渐近平坦剖面（外圈 $R\to\infty$ 斜率 $\frac{dz}{dR} = \sqrt{\frac{2m_{\mathrm{ADM}}}{R}} \to 0$ 趋于水平欧氏平面！注意史瓦西空间切片在 $\mathbb{R}^3$ 等距嵌入满足 $dz^2 + dR^2 = (1 + \frac{2m}{R})dR^2 \implies \frac{dz}{dR} = \sqrt{\frac{2m}{R}}$，积分得经典的抛物面 $z(R) = -\sqrt{8 m_{\mathrm{ADM}} R}$，其斜率在 $R\to\infty$ 趋于 $0$ 渐近平坦，而正质量 $m_{\mathrm{ADM}} > 0$ 恰体现为曲面相对于纯水平平面的下凹张开度！底部 $R < 1.2$ 光滑连接一个带孔拓扑手柄封闭端）。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 (a)：$\rho, 2\rho$，$\eta U_{\lambda,0}$，$\Psi_{\lambda,\rho}$，$G_p(x) = r^{2-n} + A(p) + O(r)$，$\mathcal{Q}_g[\Psi_{\lambda,\rho}] = \Lambda(S^n) - \gamma_n A(p)\lambda^{n-2} + o(\lambda^{n-2})$。
  - 子图 (b)：$(M, g)$，穿孔点 $p$，Kelvin 反演 $|y| = |x|^{-1} \to \infty$，完备渐近平坦流形 $(M\setminus\{p\}, \hat{g})$，$R_{\hat{g}} \equiv 0$，$\hat{g}_{ij} = \big(1 + \frac{4}{n-2}\frac{A(p)}{|y|^{n-2}} + \dots\big)\delta_{ij}$，$m_{\mathrm{ADM}} > 0 \iff (M,g) \not\cong_{\mathrm{conf}} S^n$。
  - **图注（Caption）**：图 24.3 Schoen（1984）运用广义相对论正质量定理攻克低维与局部共形平坦 Yamabe 问题的几何路线。(a) 将局部 Aubin–Talenti 气泡平滑焊接至全局共形格林函数 $G_p$，消除粗暴截断误差并提取全局常数项 $A(p)$；(b) 赋予穿孔流形吹胀度量 $\hat{g} = G_p^{4/(n-2)}g$，将穿孔点 $p$ 反演展平为无穷远渐近平坦端面，由 $R_{\hat{g}}\equiv 0$ 与正质量定理锁定 $A(p) \propto m_{\mathrm{ADM}} > 0$，从而严格压低 $\Lambda(M,[g]) < \Lambda(S^n)$。
- **教学目标（Pedagogical Purpose）**：把二十世纪数学物理最传奇的跨界证明转化为一幅直击灵魂的视觉画卷，让读者看清椭圆格林函数的零阶常数项如何化身为宇宙无穷远处的引力质量。

---

## 图 24.4：Monge–Ampère 算子的余子式椭圆锥 $\{D^2 u > 0\}$——正曲率碗面（椭圆）vs 负曲率马鞍面（双曲特征渐近网）（`./img/fig_24_4.png`）

- **插入位置（Exact Location）**：`chap_24.md` 之 `§24.3.1 从外蕴高斯曲率到完全非线性 Monge–Ampère 方程：为什么唯独凸锥才是椭圆世界？`，紧接于 **命题 24.2** 及几何透视引用框下方。
- **视觉构图与子图布局（Composition & Layout）**：
  - 宽幅三联子图 `(a)`、`(b)`、`(c)` 横向排布，整体宽高比 `18:6.2`。
  - **子图 (a)「严格凸碗面 $\Gamma_u$ 与高斯球面法映射立体角放大」**：下半部绘制严格凸抛物碗面 $z = u(x_1, x_2)$（翡翠绿半透明网格），在某点标出曲面微元 $d\sigma_u$ 及其向上单位法向量 $\mathbf{N}(x)$；上半部绘制单位上半球面 $S^2_+$ 及其北极切平面 $\{z=1\}$，展示法向量簇将 $d\sigma_u$ 推前为球面立体角元 $d\omega(\mathbf{N})$ 并经中心投影落在斜率平面微元 $dp = \det(D^2 u)\,dx$ 上（各方向主曲率同正，无任何实特征线，一致椭圆！）。
  - **子图 (b)「三维特征值空间 $(\lambda_1, \lambda_2, \lambda_3)$ 中的行列式曲面 $\lambda_1\lambda_2\lambda_3 = 1$ 与椭圆/双曲分水岭」**：在三维主曲率特征值坐标系 $(\lambda_1, \lambda_2, \lambda_3) \in [-3, 3]^3$ 中，渲染满足正右端项方程 $\lambda_1\lambda_2\lambda_3 = +1 > 0$ 的**全部四个连通叶面**：
    1. 第一卦限 $\{ \lambda_1 > 0, \lambda_2 > 0, \lambda_3 > 0 \}$：用翡翠绿高亮渲染，标注「唯一严格凸椭圆分支：$\operatorname{cof}(D^2 u)$ 正定 $(+,+,+)$」；
    2. 其余三个含两负一正的卦限（$\{+, -, -\}$、$\{-, +, -\}$、$\{-, -, +\}$）：用珊瑚红警示色渲染，标注「伪椭圆陷阱：虽有 $\det(D^2 u) = +1 > 0$，但 $\operatorname{cof}(D^2 u)$ 呈洛伦兹号差 $(+,-,-)$ 双曲型！」；坐标平面 $\{\lambda_k = 0\}$ 绘半透明灰墙标示退化奇异边界。
  - **子图 (c)「二维负曲率马鞍面 $\det(D^2 u) = -1 < 0$ 上的双曲实特征渐近线网」**：绘制双曲抛物面 $u(x_1, x_2) = \frac{1}{2}(x_1^2 - x_2^2)$，表面叠加两组斜向 $45^\circ$ 正交直纹母线族 $x_1 \pm x_2 = C$（琥珀金与珊瑚红粗实线），标注「法曲率为零的渐近线 = 双曲型 Monge–Ampère 实特征波前（奇点可沿直纹传播！）」。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a)：凸碗面 $u(x_1, x_2) = 0.6 x_1^2 + 0.4 x_2^2\ (x \in B_1(0))$，$\mathbf{N}(x) = \frac{(-1.2 x_1, -0.8 x_2, 1)}{\sqrt{1 + 1.44 x_1^2 + 0.64 x_2^2}}$。
  - 子图 (b)：第一卦限曲面片 $\lambda_3 = \frac{1}{\lambda_1 \lambda_2}\ (\lambda_1, \lambda_2 \in [0.35, 2.8],\, \lambda_3 \le 3.0)$；其余三支由 $(\lambda_1, -\lambda_2, -\lambda_3)$、$(-\lambda_1, \lambda_2, -\lambda_3)$、$(-\lambda_1, -\lambda_2, \lambda_3)$ 精确镜像生成。
  - 子图 (c)：马鞍面 $u(x_1, x_2) = \frac{1}{2}(x_1^2 - x_2^2)$ 于 $[-1.2, 1.2]^2$，此时 $\operatorname{cof}(D^2 u) = \operatorname{diag}(-1, 1)$，主象征 $- \xi_1^2 + \xi_2^2 = 0 \implies$ 实特征线 $x_1 \pm x_2 = c_k\ (c_k \in \{-1.6, -0.8, 0, 0.8, 1.6\})$，在三维曲面上恰为精确直线 $z = \pm c_k x_2 + \frac{1}{2}c_k^2$！
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 (a)：$\Gamma_u$，$\mathbf{N}(x)$，$d\sigma_u$，$d\omega(\mathbf{N})$，$p = \nabla u(x)$，$K = \frac{\det(D^2 u)}{(1+|\nabla u|^2)^{(n+2)/2}}$。
  - 子图 (b)：坐标轴 $\lambda_1, \lambda_2, \lambda_3$（$D^2 u$ 特征值），绿区 $\mathcal{C}_+ = \{D^2 u > 0\}$，红区 $(+,-,-)$ 双曲叶。
  - 子图 (c)：$u = \frac{1}{2}(x_1^2 - x_2^2)$，$\det(D^2 u) = -1 < 0$，实特征渐近线 $x_1 \pm x_2 = \text{const}$。
  - **图注（Caption）**：图 24.4 Monge–Ampère 方程 $\det(D^2 u) = f$ 的算子类型几何肖像（命题 24.2）。(a) 严格凸曲面的高斯球面法映射雅可比；(b) 三维特征值空间中 $\lambda_1\lambda_2\lambda_3 = 1$ 的四叶曲面，揭示唯有限制在正凸锥 $\{D^2 u > 0\}$ 上线性化余子式矩阵 $\operatorname{cof}(D^2 u)$ 才正定椭圆，其余正行列式分支皆具洛伦兹双曲号差；(c) 二维负曲率马鞍面蜕变为双曲方程，其两组实特征曲线恰为曲面上的直纹渐近线。
- **教学目标（Pedagogical Purpose）**：彻底打破“右端 $f > 0$ 就自动椭圆”的错觉，用三维特征值四叶双曲面与马鞍直纹特征线建立“函数凸锥 = 椭圆生存域”的钢铁直觉。

---

## 图 24.5：Alexandrov 次微分法映射 $\partial u$ 的斜率面积推前几何与圆锥支撑超平面极值包络（`./img/fig_24_5.png`）

- **插入位置（Exact Location）**：`chap_24.md` 之 `§24.3.3 平行超平面推升几何：Alexandrov 极值原理与比较唯一性`，紧接于 **推论 24.1** 证明完毕之后。
- **视觉构图与子图布局（Composition & Layout）**：
  - 左右双联宽幅面板 `(a)` 与 `(b)`，整体宽高比 `16.5:7.2`。
  - **子图 (a)「非光滑凸锥/棱锥的次微分法映射 $\partial u$ 与零导数面积测度」**：采用上下/左右分屏对偶映射构图——左半侧绘制三维倒置圆锥面 $u(x) = k|x|$（并叠加内接四棱锥多面体示意折棱与平面块），在尖顶 $x = 0$ 处用琥珀金半透明扇簇绘出多张从下方不同倾角托住圆锥尖端的支撑超平面 $z = p\cdot x\ (|p| \le k)$；右半侧绘制二维对偶斜率平面 $\mathbb{R}^2_p = (p_1, p_2)$：
    1. 光滑圆锥侧壁 $B_1 \setminus \{0\}$ 全部被压缩映射到外圆周线 $\partial B_k(0)$（深海蓝细圆环，标注「一维圆周：二维面积 $= 0 \implies \mu_u(B_1\setminus\{0\}) = 0$」）；
    2. 单一尖顶点 $\{0\}$ 的次微分像集铺满整块实心圆盘 $\partial u(0) = \bar{B}_k(0)$（琥珀金填充圆盘，标注「面积 $|\bar{B}_k(0)| = \pi k^2 \implies \mu_{k|x|} = \pi k^2 \delta_0$！」）；旁附小虚线菱形标出习题 24.4 四棱锥顶点张开的菱形面积 $2$。
  - **子图 (b)「Alexandrov 极值原理的倒置棱锥包络与平行超平面下推法」**：绘制有界凸区域 $\Omega$（边界标出最近点 $z_* \in \partial\Omega$、点到边界距离 $d = \operatorname{dist}(x_0, \partial\Omega)$、区域直径 $D = \operatorname{diam}\Omega$ 及单位外法向 $\boldsymbol{\nu}$），水平框口 $\partial\Omega \times \{0\}$ 下方悬挂深海蓝光滑/分片光滑凸曲面 $z = u(x)$，在偏靠近边界的内部点 $x_0$ 处下陷深度为 $-M = u(x_0) < 0$。以 $(x_0, -M)$ 为顶点、$\partial\Omega \times \{0\}$ 为底口用翡翠绿虚线张开倒置比较棱锥 $\mathcal{K}$；画出一张过 $(x_0, -M)$ 且斜率属于半圆锥 $\Sigma_M = \{p_1 > 0, p_1 d + |p'|D < M\}$ 的支撑平面 $\ell_p(x)$（珊瑚红半透明平面），并沿竖直向下虚线箭头平移至与下方真实凸碗底 $z = u(x)$ 相切的最后内部接触点 $\bar{x} \in \Omega$（红星高亮，标注「$p \in \partial u(\bar{x}) \subset \partial u(\Omega) \implies |\Sigma_M| \le \mu_u(\Omega)$」）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a)：取二维 $n = 2$，$k = 1.2$，$u(x_1, x_2) = 1.2\sqrt{x_1^2 + x_2^2}\ (|x| \le 1)$；对偶斜率平面绘制圆盘 $p_1^2 + p_2^2 \le 1.44$（面积 $1.44\pi \approx 4.524$）。
  - 子图 (b)：一维截面与三维透视采用椭圆域 $\Omega = \{ \frac{x_1^2}{1.5^2} + \frac{x_2^2}{1.0^2} < 1 \}$（直径 $D = 3.0$），取非对称凸函数 $u(x_1, x_2) = \big(\frac{x_1^2}{2.25} + x_2^2 - 1\big) e^{0.8 x_1}$；选靠近右边界点 $x_0 = (1.1, 0)$（最近边界点 $z_* = (1.5, 0)$，$d = 0.4$，$\boldsymbol{\nu} = (1, 0)$，$M = -u(1.1, 0) \approx 1.116$），绘出过 $(1.1, 0, -M)$ 斜率 $p = (1.8, 0.1) \in \Sigma_M$（验证 $1.8\times 0.4 + 0.1\times 3.0 = 1.02 < 1.116 = M$！）的平面及其平行下移切触点 $\bar{x} \in \Omega$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 (a)：$z = k|x|$，支撑平面 $z = p\cdot x$，$\partial u(0) = \bar{B}_k(0)$，$\partial u(B_1\setminus\{0\}) = \partial B_k(0)$，$\mu_{k|x|} = \frac{\omega_n}{n}k^n \delta_0$。
  - 子图 (b)：$\partial\Omega$，外法向 $\boldsymbol{\nu}$，$d = \operatorname{dist}(x_0, \partial\Omega)$，$D = \operatorname{diam}\Omega$，棱锥顶点 $(x_0, -M)$，平行下移切点 $\bar{x} \in \Omega$，核心公式 $|u(x_0)|^n \le C_n D^{n-1} d\,\mu_u(\Omega)$。
  - **图注（Caption）**：图 24.5 Alexandrov 次微分几何弱解与极值原理。(a) 凸圆锥尖顶处的支撑超平面扇簇在斜率空间扫出实心球体积 $\mu_{k|x|} = |B_k|\delta_0$，而侧壁零高斯曲率区仅映为零测球壳；(b) 倒置比较棱锥 $\mathcal{K}$ 尖端的支撑平面族 $\Sigma_M$ 平行下推后必在内部点 $\bar{x} \in \Omega$ 触碰凸曲面 $u$，由斜率半圆锥体积包含关系直接导出 Alexandrov 极值原理（定理 24.4）。
- **教学目标（Pedagogical Purpose）**：让读者在不写一行二阶偏导数的情况下，靠肉眼可见的切平面滚动体积彻底掌握现代完全非线性椭圆理论最核心的广义解与极值估计工具。

---

## 图 24.6：现代自由曲面透镜定制光斑光学原理——斯涅尔折射偏折、光线管能量守恒与最优传输边界映射 $\nabla u(\Omega) = \Omega^*$（`./img/fig_24_6.png`）

- **插入位置（Exact Location）**：`chap_24.md` 之 `§24.4.1 物理与工程现场：从车灯与光刻机定制光斑到自然传输边界 Monge–Ampère 方程`，紧接于式（24.53）及最优传输物理诠释段落之后。
- **视觉构图与子图布局（Composition & Layout）**：
  - 单幅大开本三维斜透视光学几何机制图，整体宽高比 `15:8.5`，深灰/纯白高对比度现代光学工程制图风格。
  - **底层（$z = 0$，源孔径面 $\Omega$）**：绘制圆形/方形入射孔径 $\Omega$，表面渲染中心亮边缘暗的暖金色高斯辐照度云图 $I_1(x)$，向正上方竖直发出平行的准直入射光线箭头 $\mathbf{s}_{\mathrm{in}} = (0,0,1)$；孔径外边界 $\partial\Omega$ 标出平面外法向 $\boldsymbol{\nu}$。
  - **中层（自由曲面平凸透镜体 $0 \le z \le h(x_1, x_2)$，折射率 $\eta_{\mathrm{opt}} > 1$）**：绘制晶莹剔透的浅青色三维非对称自由曲面玻璃透镜，上表面 $z = h(x_1, x_2)$ 呈现平滑非球面起伏。高亮挑出两根对比鲜明的无穷小方形光线管：
    1. **汇聚增亮光线管（琥珀金半透明棱柱）**：穿过透镜局部较平坦/微凹汇聚区（$\det(D^2 u) < 1$），上表面标出外法向量 $\boldsymbol{\nu}_{\mathrm{lens}}(x)$ 与折射出射方向 $\mathbf{s}_{\mathrm{out}}$，光线管截面向上收缩聚焦于接收屏高亮度亮斑微元 $dy_1$；
    2. **发散减暗光线管（宝蓝半透明棱柱）**：穿过透镜局部高曲率凸起区（$\det(D^2 u) > 1$），光线管向上大幅张开摊薄于接收屏暗背景大微元 $dy_2$。
  - **顶层（$z = L$，远场接收屏 $\Omega^*$）**：绘制悬浮于上方的矩形/圆角凸接收屏 $\Omega^*$，表面呈现出清晰的定制目标辐照度图案 $I_2(y)$；用四条醒目的珊瑚红边界极限光线连接源孔径边界 $\partial\Omega$ 与目标屏边界 $\partial\Omega^*$，旁附高亮标签标明第二类自然传输边界条件 `∇u(Ω) = Ω*（全体边界光线精准包络目标边缘，零溢光损耗！）`。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 几何比例：为三维视觉清晰（避免真实 $L=20$ 压扁透镜），绘图采用视觉压缩纵向坐标 $z_{\mathrm{vis}}$，标注真实物理参数 $\eta_{\mathrm{opt}} = 1.5$、远场屏距 $L \gg \operatorname{diam}\Omega$。
  - 透镜示意曲面：$h(x_1, x_2) = 0.35 - 0.12(x_1^2 + x_2^2) + 0.045(x_1^3 - 3x_1 x_2^2)$ 于 $x \in [-1, 1]^2$。
  - 光线方向严格按三维矢量斯涅尔公式计算：$\boldsymbol{\nu}_{\mathrm{lens}} = \frac{(-\nabla h, 1)}{\sqrt{1+|\nabla h|^2}}$，$c_1 = \mathbf{s}_{\mathrm{in}}\cdot\boldsymbol{\nu}_{\mathrm{lens}}$，$\mathbf{s}_{\mathrm{out}} = \eta_{\mathrm{opt}}\mathbf{s}_{\mathrm{in}} + \big(\sqrt{1 - \eta_{\mathrm{opt}}^2(1 - c_1^2)} - \eta_{\mathrm{opt}} c_1\big)\boldsymbol{\nu}_{\mathrm{lens}}$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 底层：源孔径 $\Omega$，入射光强 $I_1(x)$，微元 $dx$，准直入射 $\mathbf{s}_{\mathrm{in}} = (0,0,1)$。
  - 中层：折射率 $\eta_{\mathrm{opt}}$，自由曲面 $z = h(x_1, x_2)$，曲面外法向 $\boldsymbol{\nu}_{\mathrm{lens}}(x)$，光学势 $u(x) = \frac{1}{2}|x|^2 + L(\eta_{\mathrm{opt}}-1)h(x)$。
  - 顶层：目标屏 $\Omega^*$，目标光斑 $I_2(y)$，落点映射 $y = \nabla u(x)$，像微元 $dy = \det(D^2 u)\,dx$，能量平衡框 $I_2(\nabla u(x))\det(D^2 u(x)) = I_1(x)$，自然边界 $\nabla u(\Omega) = \Omega^*$。
  - **图注（Caption）**：图 24.6 自由曲面定制光斑光学逆问题的 Monge–Ampère 几何建模。准直光束 $I_1(x)$ 经透镜自由表面 $z=h(x)$ 按斯涅尔定律偏折至接收屏 $y = \nabla u(x)$；无穷小光线管截面缩放比由 Hessian 行列式 $\det(D^2 u)$ 精确掌管，配合全局无损包裹条件 $\nabla u(\Omega) = \Omega^*$ 构成最优传输型完全非线性边值问题。
- **教学目标（Pedagogical Purpose）**：把抽象的第二类边界条件 $\nabla u(\Omega) = \Omega^*$ 与雅可比行列式还原为看得见摸得着的光学透镜折射光线管，一举贯通几何光学、偏微分方程与最优传输。

---

## 图 24.7：Pogorelov 柱状折痕奇点反例与 Caffarelli John 椭球仿射重归一化 $T_h : S_h(x_0) \to \tilde{S}$ 几何（`./img/fig_24_7.png`）

- **插入位置（Exact Location）**：`chap_24.md` 之 `§24.4.2 奇点警钟与仿射重整化奇迹：Pogorelov 折痕反例 vs Caffarelli 正则性哲学`，紧接于 **定理 24.5** 核心几何证明思想解剖段落之后。
- **视觉构图与子图布局（Composition & Layout）**：
  - 上下或左右双联面板 `(a)` 与 `(b)`，整体宽高比 `16.5:7.2`。
  - **子图 (a)「Pogorelov 奇异柱状谷面 $u = (1+x_1^2)|x'|^{4/3}$ 与贯穿边界的零曲率母线」**：在三维透视盒 $(x_1, x_2) \in [-0.4, 0.4] \times [-1, 1]$（代表三维空间 $n=3$ 中固定 $x_3 = 0$ 的截面）上绘制曲面 $u(x_1, x_2, 0) = (1 + x_1^2)|x_2|^{4/3}$。曲面两侧光滑抬升，唯独沿谷底中心轴 $\{x_2 = 0,\ u = 0\}$ 绘出一根醒目的珊瑚红粗实线直抵前后端面边界 $(\pm 0.4, 0, 0)$！在谷底上方附局部放大镜插框，绘制横向二阶导数 $\partial_{x_2}^2 u(0, x_2, 0) = \frac{4}{9}|x_2|^{-2/3} \to +\infty$ 的奇异尖峰曲线，同时标注纵向曲率 $\partial_{x_1}^2 u = 2|x_2|^{4/3} \to 0$，点明「三维乘积 $(2 r^{4/3})(\frac{4}{9}r^{-2/3})(\frac{4}{3}r^{-2/3}) \equiv \frac{32}{27} > 0$ 光滑恒正，但边界 $C^{1,1/3}$ 奇点顺着贯穿线段直刺内部！」。
  - **子图 (b)「Caffarelli 水平截面 $S_h(x_0)$ 的 John 椭球夹逼与仿射拉圆重归一化」**：左半部在原物理平面 $(x_1, x_2)$ 绘制旋转了 $32^\circ$、长短轴比高达 $7:1$ 的极度扁平狭长雪茄状凸截面 $S_h(x_0)$（浅蓝填充），内部紧贴绘制最大内接 **John 椭球 $E_h$**（翡翠绿实线椭圆），外部同心绘制 $n E_h\ (n=2)$ 外包椭球（翡翠绿虚线椭圆），并对比画出一个卡在短轴里的小可怜欧氏圆 $B_r(x_0)$（灰色点线，直观显示欧氏球丢失长轴尺度！）；中间跨过仿射拉伸矩阵箭头 $y = T_h x\ (\tilde{u}_h \text{ 保持 } \det D^2_y \tilde{u}_h \in [\lambda, \Lambda])$；右半部在重归一化平面 $(y_1, y_2)$ 绘制恢复圆润丰满的截面 $\tilde{S}_h = T_h(S_h)$（稳稳夹在内单位圆 $B_1(0)$ 与外圆 $B_2(0)$ 之间！）及其上方贴近标准旋转抛物面 $\frac{1}{2}|y|^2$ 的三维碗底剖面。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 子图 (a) 精确采用命题 24.3 三维（$n = 3,\ \beta = \frac{4}{3}$）解析公式：$\delta = 0.35 < \sqrt{\frac{1}{7}} \approx 0.378$，在 $x_3 = 0$ 切片上 $u(x_1, x_2, 0) = (1 + x_1^2)|x_2|^{4/3}$，右端项 $f(x_1) = \frac{32}{27}(1 + x_1^2)\big(1 - 7x_1^2\big) \in [0.20, 1.19] \subset C^\infty$ 严格正！
  - 子图 (b) 非对称凸截面精确参数：取扁凸体在主轴坐标 $(\xi, \eta)$ 下为超椭圆/卵形 $(\frac{\xi}{3.5})^2 + (\frac{\eta}{0.5})^2 + 0.18\frac{\xi^3}{3.5^3} < 1$，旋转角 $\theta = 32^\circ$；内接 John 椭球半轴 $a_1 \approx 3.1,\ a_2 \approx 0.48$，仿射矩阵 $T_h = \operatorname{diag}(a_1^{-1}, a_2^{-1}) R_{-32^\circ}$ 将 $E_h$ 精确映为单位圆 $B_1(0)$，拉回域 $\tilde{S}_h$ 完美落在 $B_1(0) \subset \tilde{S}_h \subset B_2(0)$ 内。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 (a)：$u(x_1, x') = (1+x_1^2)|x'|^{4/3}\ (n=3)$，贯穿接触线段 $\{u = 0\} = [-\delta,\delta]\times\{\mathbf{0}\}$，$\det(D^2 u) = f(x_1) \in C^\infty$，$D^2_{x'} u \sim |x'|^{-2/3} \to \infty$。
  - 子图 (b)：截面 $S_h(x_0) = \{u < \ell_{x_0} + h\}$，John 椭球 $E_h \subset S_h(x_0) \subset n E_h$，仿射映射 $y = T_h x$，圆润归一化域 $B_1(0) \subset \tilde{S}_h \subset B_n(0)$，$\tilde{u}_h(y)$。
  - **图注（Caption）**：图 24.7 非紧仿射对称群 $\mathrm{SL}(n,\mathbb{R})$ 下的奇点生成与 Caffarelli 重归一化破局。(a) Pogorelov 三维反例（命题 24.3）：纵向曲率归零与横向曲率爆炸精准互抵使 $\det(D^2 u) > 0$ 保持光滑，边界奇点沿贯穿直线段传入中心；(b) Caffarelli 正则性核心几何（定理 24.5）：抛弃失配的欧氏圆球，利用 John 椭球夹逼与保行列式仿射变换 $T_h$ 将极度扁平的水平截面 $S_h(x_0)$ 拉回一致圆润域 $\tilde{S}_h$，逐尺度锁死 $C^{1,\gamma}$ 与 $C^{2,\gamma}$ 光滑性。
- **教学目标（Pedagogical Purpose）**：直观阐明线性椭圆（$\mathrm{O}(n)$ 圆球标度）与完全非线性 Monge–Ampère（$\mathrm{SL}(n,\mathbb{R})$ 椭球仿射标度）在几何分析尺度哲学上的根本分野。

---

## 图 24.8：自由曲面透镜“星环徽标”定制光斑数值实验——反演透镜表面剖面、Laguerre 传输网格与二十万条三维斯涅尔光线追踪成像（`./img/fig_24_8.png`）

- **插入位置（Exact Location）**：`chap_24.md` 之 `§24.4.3 计算实验室：保凸单调离散、Legendre 对偶半离散优化与自由曲面定制光斑光线追踪`，紧接于 Python 核心求解代码与算法物理剖析段落之后（直接对应本章计算交付物 `sec24_04_freeform_lens_caustic_design.py`）。
- **视觉构图与子图布局（Composition & Layout）**：
  - `2 × 2` 四联正方形/宽幅科学实验展示面板 `(a)`、`(b)`、`(c)`、`(d)`，整体宽高比 `16:13.5`。
  - **子图 (a)「源孔径高斯光束 $I_1(x)$ 与最优传输形变网格（Laguerre / 雅可比拉伸网）」**：底图用暖铜色系（`inferno` / `afmhot`）绘制圆形孔径 $x \in [-1,1]^2$ 上的准直高斯入射光强 $I_1(x)$；其上叠加白色半透明形变曲线网格——即将目标屏均匀笛卡尔网格经逆映射 $(\nabla u)^{-1}$ 拉回源孔径（或将源均匀网格抽样推送）：清晰可见对应目标高亮度星环与偏心亮核的原像网格大幅膨胀（圈占大片入射光子），而对应暗背景区的网格被挤压成细窄条带！
  - **子图 (b)「反演计算出的三维自由曲面透镜厚度场 $h(x_1, x_2)$ 与微曲率起伏等高线」**：绘制由式（24.52）与 Legendre 凹对偶 L-BFGS 解出的透镜厚度分布 $h(x_1, x_2)$（采用清澈蓝青光学玻璃色标 `viridis` / `GnBu` 叠加密集白色等高线），表面看似平缓光滑无任何折棱（因目标集为凸方形且含正底光 `0.08`，完美符合定理 24.5 光滑条件！），细微的三叶草非轴对称厚度隆起清晰可辨。
  - **子图 (c)「设计输入：目标接收屏理想辐照度图案 $I_2(y)$」**：在 $y \in [-1, 1]^2$ 上绘制预设的非轴对称“三叶调制亮星环 + 右下偏心高斯亮核”精确目标灰度/热力图（色标与子图 (d) 严格统一对齐）。
  - **子图 (d)「物理真实检验：二十万条三维矢量斯涅尔折射光线追踪接收屏累积散斑图」**：展示按 `§24.4.3` 代码第 4 步发射 `200,000`（高精成图可升至 `1,000,000`）条独立蒙特卡洛光子，经真实三维曲面法向 $\boldsymbol{\nu}_{\mathrm{lens}}$ 与非线性矢量斯涅尔定律折射至 $z = 20$ 接收屏后，用二维核密度/像素直方图统计出的真实投射光斑图！星环三叶边缘与偏心亮斑同子图 (c) 肉眼难辨毫厘；右下角半透明白色内嵌框绘制 L-BFGS 迭代步数 $k \in [0, 200]$ 对通量梯度残差 $\|\nabla\mathcal{D}_\varepsilon\|_{L^2}$ 的半对数急速下降曲线（直降 6 个数量级！）。
- **数学模型与精确绘图参数（Equations & Reproducible Parameters）**：
  - 全部参数直接取自 `chap_24.md` `§24.4.3` 给出的可复现函数 `design_freeform_lens_and_raytrace`（高精出图建议网格加密至 `N_src = 96, N_trg = 96`，熵正则化温度 `eps = 1.5e-3`，蒙特卡洛追踪光线数 `N_rays = 1_000_000`，接收屏二维直方图分辨率 `120 × 120`）：
    - 物理参数：孔径 $[-1,1]^2$，折射率 $\eta_{\mathrm{opt}} = 1.5$，远场接收屏距离 $L = 20.0$；
    - 源辐照度：$I_1(x) = e^{-1.5|x|^2}\mathbf{1}_{|x|\le 1} + 10^{-4}$；
    - 目标辐照度：$I_2(y) = 0.08 + \exp\Big(-\big(\frac{|y| - 0.62 - 0.08\cos 3\theta}{0.11}\big)^2\Big) + 1.2\exp\Big(-\frac{(y_1-0.18)^2 + (y_2+0.12)^2}{0.035}\Big)$。
- **图面数学符号与文字标注（Labels, Symbols & Caption）**：
  - 子图 (a)：$x_1, x_2 \in \Omega$，源光强 $I_1(x)$，传输雅可比网格 $\det(D^2 u) = I_1 / I_2(\nabla u)$。
  - 子图 (b)：自由曲面透镜高度 $h(x_1, x_2)$（单位归一化，$\eta_{\mathrm{opt}} = 1.5,\ L = 20$）。
  - 子图 (c)：目标屏 $y_1, y_2 \in \Omega^*$，预设目标光斑 $I_2(y)$。
  - 子图 (d)：三维斯涅尔光线追踪实测光斑 $I_2^{\mathrm{ray}}(y)$（$10^6$ 条折射光线），内嵌图横轴 `L-BFGS 迭代步`，纵轴 `通量残差 ||∇D||_2`。
  - **图注（Caption）**：图 24.8 基于 Legendre 凹对偶 Monge–Ampère 求解器的自由曲面透镜定制光斑设计与三维斯涅尔光线追踪验证。(a) 高斯入射光束与最优传输面积变形网格；(b) 反演所得光滑非对称自由曲面透镜厚度剖面 $h(x_1, x_2)$；(c) 预设非轴对称三叶星环与偏心亮核目标图案 $I_2(y)$；(d) 独立发射百万条光子经精确三维矢量斯涅尔折射在 $z=20$ 接收屏上生成的真实光斑直方图及对偶梯度收敛曲线，完美印证理论模型与保凸数值算法的精确性。
- **教学目标（Pedagogical Purpose）**：用震撼的“输入图案 $\to$ 算出光滑玻璃曲面 $\to$ 真实光线穿过玻璃重现清晰图案”全链路实验，为本章完全非线性几何偏微分方程画上兼具理论高度与工程美感的圆满句号。
