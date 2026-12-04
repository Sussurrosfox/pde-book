# 第 22 章：极小曲面与调和映照——肥皂膜变分、八维 Simons 锥与能量气泡剥离

在前五卷的漫长旅途中，无论我们面对的是静电场电势、热扩散温度、超音速激波密度，抑或不可压缩流体的速度矢量场，偏微分方程的舞台背景始终是预先给定的固定欧氏区域 $\Omega \subset \mathbb{R}^n$，未知量则是栖居于这片固定舞台之上的物理场。从第六卷开始，我们将跨入现代数学皇冠上最璀璨的殿堂之一——**几何分析（Geometric Analysis）**。在这里，舞台与演员的界限彻底消融：**未知函数不再是平直背景上的标量读数，而是嵌入高维空间的弯曲子流形本身，或是两个弯曲黎曼流形之间承载着非平凡拓扑同伦类的几何映射。**

一旦控制方程本身由空间的黎曼度量、第二基本形式与内蕴曲率张量编织而成，偏微分方程的世界便涌现出令人屏息的张力：**局部平滑的椭圆正则性**与**全局拓扑阻碍、空间临界维数**正面碰撞。在本章前半程（`§22.1`–`§22.2`），我们将浸入肥皂液提拉出一张晶莹的液膜，从诱导度量面积泛函的一阶变分导出拟线性退化椭圆极小曲面方程，目睹同轴双圆环间的悬链面如何在临界间距比 $d/R \approx 1.325$ 处发生一阶拉断相变，并追随二十世纪几何分析最壮阔的维度接力史，揭开“为什么七维以下全空间极小图必为平坦超平面，而一跨入八维空间 $\mathbb{R}^8 = \mathbb{R}^4 \times \mathbb{R}^4$ 却凭空长出奇异稳定的 Simons 锥”这一惊雷之谜。在本章后半程（`§22.3`–`§22.4`），我们将视角转向向列相液晶分子指向矢与流形间的弹性橡皮网，导出带二次梯度非线性的调和映照方程，见证靶空间截面曲率的正负号如何裁决热流的全局光滑收敛（Eells–Sampson 定理）与二维共形临界尺度下的**能量量子化气泡剥离（Sacks–Uhlenbeck Bubbling）**。

---

## 22.1 肥皂膜与 Plateau 问题：面积第一变分、平均曲率方程与悬链面拉断相变

### 物理现场：肥皂膜表面张力与百余年的 Plateau 追问

19 世纪中叶，比利时盲人物理学家约瑟夫·普拉托（Joseph Plateau）设计了一系列看似孩童游戏却直指微分几何核心的实验：将一根任意扭曲闭合的金属铁丝框 $\Gamma \subset \mathbb{R}^3$ 浸入肥皂水中再轻轻提起，只要液膜不围闭空气腔体，铁丝框上便会瞬间绷紧一张光滑绚丽的虹彩肥皂膜。为什么肥皂膜总能分秒不差地“算”出自己的形状？

从热力学与连续介质力学视角看，液体分子在界面处缺少外侧同伴分子的引力平衡，将内部分子拉向表面必须克服分子间内聚力做功。记表面张力系数为常数 $\sigma > 0$（量纲为能量/面积，等价于力/长度），在忽略液膜自身极微弱重力的尺度下，肥皂膜的自由能严格正比于其几何表面积：

$$
\mathcal{F}(\Sigma) = 2\sigma \cdot \operatorname{Area}(\Sigma),
$$

其中因子 $2$ 源于肥皂膜拥有上下两个液-气自由表面。根据第 1 章 §1.4（最小势能与欧拉–拉格朗日方程）的大自然经济学法则，静态平衡液膜必然驻留在面积泛函的临界点（局部极小点）上。与此同时，经典流体静力学的 **Young–Laplace 定律**给出了等价的局部力平衡图像：弯曲液膜两侧的气压差 $\Delta p = p_{\text{in}} - p_{\text{out}}$ 必须由表面张力沿曲面法向的合力平衡，即 $\Delta p = 2\sigma H$（在双面肥皂膜中为 $4\sigma H$），其中 $H = \frac{1}{2}(\kappa_1 + \kappa_2)$ 是曲面的**平均曲率（Mean Curvature）**。对于开敞铁丝框提拉出的自由肥皂膜，膜两侧均暴露于同一大气压下，故 $\Delta p \equiv 0$，从而平衡态曲面在每一处都必须满足：

$$
H \equiv 0 \iff \kappa_1(p) + \kappa_2(p) = 0, \quad \forall p \in \Sigma.
$$

> **【物理洞察：等值异号主曲率的马鞍抗衡】**
> 很多人初见“极小曲面（Minimal Surface）”一词，误以为它应该像绷紧的平面一样处处平坦。恰恰相反！只要边界铁丝框 $\Gamma$ 不共面，肥皂膜就必须弯曲以贴合边界；为了在弯曲的同时维持平均曲率 $H = \frac{1}{2}(\kappa_1 + \kappa_2) = 0$，曲面若在某一个主方向向上凹弯（$\kappa_1 > 0$，表面张力产生向上的法向恢复力），就必须在与之正交的另一个主方向以**完全相等的曲率向下凸弯**（$\kappa_2 = -\kappa_1 < 0$，产生等大反向的向下法向拉力）！两股正交张力在法向精准抵消，使得任意非平面极小曲面的高斯曲率 $K = \kappa_1 \kappa_2 = -\kappa_1^2 < 0$ 处处非正（除孤立脐点外严格为负），在每一点都呈现出优雅的**马鞍形（Saddle）**局部几何。

然而，若追问两个看似天经地义的数学问题：（1）给定光滑区域 $\Omega \subset \mathbb{R}^n$ 边界上的高度分布 $\varphi : \partial\Omega \to \mathbb{R}$，是否总存在一张单值函数图像 $z = u(x)$ 极小化面积？（2）若用两个半径均为 $R$ 的同轴圆环相距 $d$ 提拉出一圈腰身内收的旋转肥皂膜，慢慢拉开双环间距 $d$，液膜会无限变细，还是会在某个精确的几何比率处突然崩溃断裂？要回答它们，我们必须先将曲面的诱导黎曼度量转化为精确的偏微分方程。

---

### 诱导度量、面积第一变分与平均曲率方程

设 $\Omega \subset \mathbb{R}^n$ 为有界光滑开集，考察光滑标量函数 $u \in C^2(\bar{\Omega})$ 在欧氏空间 $\mathbb{R}^{n+1} = \mathbb{R}^n_x \times \mathbb{R}_z$ 中张成的超曲面图像 $\Gamma_u = \{(x, u(x)) : x \in \Omega\}$。以底空间坐标 $(x_1, \dots, x_n)$ 作为 $\Gamma_u$ 的全局参数化映射 $\mathbf{X}(x) = (x_1, \dots, x_n, u(x))$，则切空间的自然基向量为 $\partial_{x_i}\mathbf{X} = (\mathbf{e}_i, \partial_{x_i} u)\ (i=1,\dots,n)$。由此从环境空间 $\mathbb{R}^{n+1}$ 欧氏内积诱导出的黎曼度量张量（第一基本形式）分量为：

$$
g_{ij}(x) = \partial_{x_i}\mathbf{X} \cdot \partial_{x_j}\mathbf{X} = \delta_{ij} + \partial_{x_i} u\,\partial_{x_j} u, \qquad 1 \le i, j \le n.
$$

这是一个极其优美的“单位矩阵加上秩一外积矩阵”结构 $g = I_n + \nabla u \otimes \nabla u$。在垂直于 $\nabla u$ 的 $(n-1)$ 维超平面上，$g$ 保持单位伸缩（特征值为 $1$，重数 $n-1$）；而在最速上升方向 $\nabla u$ 上，切向量从水平长度 $|\nabla u|$ 被斜坡拉长至 $\sqrt{1 + |\nabla u|^2}$ 倍（特征值为 $1 + |\nabla u|^2$）。因此，度量行列式与逆度量矩阵 $g^{ij}$ 可无需繁琐代数展开而一气呵成写出：

$$
\det(g_{ij}) = 1 + |\nabla u|^2, \qquad g^{ij} = \delta_{ij} - \frac{\partial_{x_i} u\,\partial_{x_j} u}{1 + |\nabla u|^2}.
$$

从而，超曲面图像 $\Gamma_u$ 在区域 $\Omega$ 上方的总 $n$ 维黎曼体积（即超曲面面积泛函）为：

$$
\mathcal{A}(u) = \int_\Omega \sqrt{\det(g_{ij})}\,dx = \int_\Omega \sqrt{1 + |\nabla u(x)|^2}\,dx. \tag{22.1}
$$

> **【几何透视：从线性狄利克雷能量到相对论式面积泛函】**
> 当薄膜坡度极缓（$|\nabla u| \ll 1$）时，将平方根作 Taylor 展开 $\sqrt{1 + |\nabla u|^2} = 1 + \frac{1}{2}|\nabla u|^2 - \frac{1}{8}|\nabla u|^4 + \cdots$，扣除常数底面积 $|\Omega|$ 后的主导阶正是第 5 章与第 12 章熟知的线性静电/小挠度弹性膜 **Dirichlet 能量** $\frac{1}{2}\int_\Omega |\nabla u|^2\,dx$！然而一旦坡度 $|\nabla u| \gg 1$ 变陡，面积泛函在无穷远仅呈**一阶线性增长** $\sqrt{1 + |\nabla u|^2} \sim |\nabla u|$，而非二次抛物增长。这与狭义相对论自由粒子拉格朗日量 $-mc^2\sqrt{1 - v^2/c^2}$ 如出一辙：几何重参数化不变性彻底改写了大梯度区间的椭圆天性！

现在固定边界值 $u|_{\partial\Omega} = \varphi$，任取紧支光滑扰动函数 $\eta \in C_c^\infty(\Omega)$，计算面积泛函 $\mathcal{A}(u + \varepsilon \eta)$ 在 $\varepsilon = 0$ 处的一阶 Gâteaux 变分并分部积分：

$$
\left.\frac{d}{d\varepsilon}\right|_{\varepsilon=0} \mathcal{A}(u + \varepsilon \eta) = \int_\Omega \frac{\nabla u \cdot \nabla \eta}{\sqrt{1 + |\nabla u|^2}}\,dx = -\int_\Omega \operatorname{div}\left(\frac{\nabla u}{\sqrt{1 + |\nabla u|^2}}\right) \eta\,dx = 0.
$$

由基本变分引理，临界点 $u$ 满足**拟线性极小曲面方程（Minimal Surface Equation）**的散度型与非散度型等价形式：

$$
\operatorname{div}\left(\frac{\nabla u}{\sqrt{1 + |\nabla u|^2}}\right) = 0 \iff \left(1 + |\nabla u|^2\right)\Delta u - \sum_{i,j=1}^n \partial_{x_i} u\,\partial_{x_j} u\,\partial_{x_i x_j}^2 u = 0. \tag{22.2}
$$

这一偏微分算子的几何真身是什么？取图像超曲面 $\Gamma_u$ 朝向 $+z$ 半空间的单位法向量（遵循全书符号契约，子流形单位法向与区域边界单位外法向统一记为 $\boldsymbol{\nu}$）：

$$
\boldsymbol{\nu}(x) = \frac{(-\nabla u(x),\, 1)}{\sqrt{1 + |\nabla u(x)|^2}} \in S^n \subset \mathbb{R}^{n+1}.
$$

对切基向量再求一次偏导 $\partial_{x_i x_j}^2 \mathbf{X} = (\mathbf{0},\, \partial_{x_i x_j}^2 u)$ 并向单位法向 $\boldsymbol{\nu}$ 作正交投影，即得 $\Gamma_u$ 的**第二基本形式（Second Fundamental Form）**分量 $h_{ij} = \partial_{x_i x_j}^2 \mathbf{X} \cdot \boldsymbol{\nu} = \frac{\partial_{x_i x_j}^2 u}{\sqrt{1 + |\nabla u|^2}}$。用逆度量 $g^{ij}$ 对 $h_{ij}$ 求迹，恰得超曲面平均曲率标量 $H$：

$$
n H = g^{ij} h_{ij} = \sum_{i,j=1}^n \left(\delta_{ij} - \frac{\partial_{x_i} u\,\partial_{x_j} u}{1 + |\nabla u|^2}\right)\frac{\partial_{x_i x_j}^2 u}{\sqrt{1 + |\nabla u|^2}} = \frac{(1 + |\nabla u|^2)\Delta u - \sum_{i,j}\partial_{x_i} u\,\partial_{x_j} u\,\partial_{x_i x_j}^2 u}{(1 + |\nabla u|^2)^{3/2}} = \operatorname{div}\left(\frac{\nabla u}{\sqrt{1 + |\nabla u|^2}}\right)!
$$

原来，散度项 $\operatorname{div}\left(\frac{\nabla u}{\sqrt{1+|\nabla u|^2}}\right)$ 分毫不差就是 $n$ 倍平均曲率 $n H$！更一般地，对于未必能写成单值函数图像的任意维浸入子流形 $M^n \subset \mathbb{R}^{n+k}$（余维数 $k \ge 1$），设其在紧支光滑环境向量场 $\mathbf{V} \in C_c^\infty(M, \mathbb{R}^{n+k})$ 驱动下作单参数形变 $\mathbf{X}_t = \mathbf{X} + t\mathbf{V}$。将 $\mathbf{V} = \mathbf{V}^\top + \mathbf{V}^\perp$ 分解为切向与法向分量，切向流仅相当于流形内部的重参数化（由第 1 章 §1.2 广义 Stokes 定理，紧支散度 $\int_M \operatorname{div}_M \mathbf{V}^\top\,d\mu_M = 0$ 不改变面积），唯独法向弯曲贡献一阶面积变化率：

$$
\left.\frac{d}{dt}\right|_{t=0} \mathcal{A}(M_t) = \int_M \operatorname{div}_M \mathbf{V}\,d\mu_M = -n \int_M \mathbf{H} \cdot \mathbf{V}\,d\mu_M, \tag{22.3}
$$

其中 $\mathbf{H} = \frac{1}{n}\operatorname{tr}_g(\mathrm{II}) \in (TM)^\perp$ 是**平均曲率向量**（余维一超曲面情形下 $\mathbf{H} = H\boldsymbol{\nu}$）。同时，环境欧氏坐标函数 $x^\alpha\ (\alpha=1,\dots,n+k)$ 限制在子流形 $(M^n, g)$ 上满足经典的 Beltrami 恒等式 $\Delta_g \mathbf{X} = n\mathbf{H}$。由此我们获得极小子流形的统一几何定义：

**定义 22.1（极小图与极小子流形）**
1. 设 $\Omega \subset \mathbb{R}^n$ 为开集，若 $u \in C^2(\Omega)$ 满足拟线性椭圆方程 (22.2)，则称 $u$ 为 $\Omega$ 上的经典**极小曲面方程解**，其图像 $\Gamma_u \subset \mathbb{R}^{n+1}$ 称为**极小图（Minimal Graph）**。
2. 设 $M^n \looparrowright \mathbb{R}^{n+k}$ 为光滑浸入子流形，若其平均曲率向量恒为零 $\mathbf{H} \equiv \mathbf{0}$（等价地，欧氏位置坐标分量在诱导度量下全都是内蕴调和函数 $\Delta_g x^\alpha = 0,\ \alpha = 1,\dots,n+k$），则称 $M^n$ 为 $\mathbb{R}^{n+k}$ 中的**极小子流形（Minimal Submanifold）**。

---

### 两大几何警钟：大梯度椭圆退化与 Jenkins–Serrin 边界曲率壁垒

将极小曲面方程 (22.2) 改写为二阶拟线性算子 $\sum_{i,j=1}^n a^{ij}(\nabla u)\partial_{x_i x_j}^2 u = 0$，其中系数矩阵为：

$$
a^{ij}(p) = \frac{1}{\sqrt{1 + |p|^2}}\left(\delta_{ij} - \frac{p_i p_j}{1 + |p|^2}\right), \qquad p = \nabla u \in \mathbb{R}^n. \tag{22.4}
$$

用任意非零余切向量 $\xi \in \mathbb{R}^n \setminus \{0\}$ 测试第 4 章 §4.2（主象征二次型与椭圆型算子）定义的主象征二次型 $\sigma_p(x,\xi) = \sum_{i,j} a^{ij}(p)\xi_i \xi_j$：
- 当 $\xi \perp p$（沿薄膜等高线切向传播高频扰动）时，$\sigma_p(x,\xi) = \frac{|\xi|^2}{\sqrt{1 + |p|^2}}$，对应 $(n-1)$ 重最大特征值 $\lambda_{\max}(p) = (1 + |p|^2)^{-1/2}$；
- 当 $\xi \parallel p$（沿薄膜最陡爬坡方向传播高频扰动）时，$\sigma_p(x,\xi) = \frac{|\xi|^2}{(1 + |p|^2)^{3/2}}$，对应最小特征值 $\lambda_{\min}(p) = (1 + |p|^2)^{-3/2}$。

两者的比值（椭圆一致条件数）高达：

$$
\frac{\lambda_{\max}(\nabla u)}{\lambda_{\min}(\nabla u)} = 1 + |\nabla u|^2!
$$

这敲响了第一记振聋发聩的警钟：**极小曲面方程是局部椭圆的，但绝非一致椭圆（Non-uniformly Elliptic）！** 一旦薄膜在某处趋于竖直峭壁 $|\nabla u| \to +\infty$，沿爬坡方向的扩散刚度按 $|\nabla u|^{-3}$ 急剧坍缩为零，第 12 章 §12.1（变分直接法与凸泛函弱下半连续性）赖以生存的 Hilbert 空间 $H^1(\Omega)$ 强制性荡然无存——自然能量空间退化为非自反的 $W^{1,1}(\Omega)$，极小化序列完全可能在边界附近拉出垂直断崖（收敛到有界变差空间 $BV(\Omega)$ 中的跳跃函数），从而彻底撕毁经典 Dirichlet 边界条件 $u|_{\partial\Omega} = \varphi$！

更令人震惊的是第二记警钟：对于线性拉普拉斯方程 $-\Delta u = 0$，无论二维或高维有界光滑区域 $\Omega$ 是凸是凹（哪怕是哑铃形或月牙形光滑域），任意连续边值 $\varphi \in C^0(\partial\Omega)$ 都唯一存在光滑内部调和解。**但对于极小曲面方程，区域边界 $\partial\Omega$ 自身的几何凹凸性直接决定了边值问题是否有解！**

**定理 22.1（Jenkins–Serrin–Miranda–Giusti 极小曲面 Dirichlet 边值可解性判据）**
设 $\Omega \subset \mathbb{R}^n\ (n \ge 2)$ 为具有 $C^3$ 光滑边界的有界连通开集。以指向 $\Omega$ 内部的法向（即 $-\boldsymbol{\nu}$）度量边界超曲面 $\partial\Omega \subset \mathbb{R}^n$ 的内向平均曲率 $H_{\partial\Omega}$（二维时即为平面边界曲线朝向域内的有向曲率 $\kappa_{\partial\Omega}$）。则以下两条等价：
1. **无条件可解性**：对**任意**给定的光滑边界高度函数 $\varphi \in C^\infty(\bar{\Omega})$（或任意连续边值 $\varphi \in C^0(\partial\Omega)$），Dirichlet 边值问题
   $$
   \operatorname{div}\left(\frac{\nabla u}{\sqrt{1 + |\nabla u|^2}}\right) = 0 \quad \text{in }\Omega, \qquad u|_{\partial\Omega} = \varphi
   $$
   存在唯一解 $u \in C^\infty(\bar{\Omega})$（连续边值情形为 $C^\infty(\Omega) \cap C^0(\bar{\Omega})$）；
2. **边界平均凸性条件**：区域边界在每一点处的内向平均曲率处处非负：
   $$
   H_{\partial\Omega}(y) \ge 0, \qquad \forall y \in \partial\Omega.
   $$
   （特别地，当 $n=2$ 时，$H_{\partial\Omega} = \kappa_{\partial\Omega} \ge 0$ 意味着平面区域 $\Omega$ **必须是凸集**；而当 $n \ge 3$ 时，允许边界某一个主曲率为负，只要其余 $(n-2)$ 个正主曲率之和足以抵消它，使平均曲率 $H_{\partial\Omega} \ge 0$ 即可！）

**【证明几何策略 / 壁垒斜坡与内凹悬链面反例直觉】**
为什么非线性极小曲面如此挑剔区域边界的曲率，而线性拉普拉斯方程却毫不在意？秘密全在于**边界梯度上界 $\|\nabla u\|_{L^\infty(\partial\Omega)}$ 能否被挡住**！
- **正方向（$H_{\partial\Omega} \ge 0 \implies$ 存在唯一光滑解）**：由算子散度形式，极值原理先免费锁住高度 $\|u\|_{L^\infty(\Omega)} \le \|\varphi\|_{L^\infty(\partial\Omega)}$。要挽救退化椭圆性，只需证明 $|\nabla u|$ 不会冲向无穷大。对原方程求一次导数可知，切向梯度满足极值原理，故 $\sup_\Omega |\nabla u|$ 必在边界 $\partial\Omega$ 上取到！在边界点 $y_0 \in \partial\Omega$ 处，我们需要构造一个上方压住 $u$ 且在 $y_0$ 相等的**上壁垒函数（Upper Barrier）** $w^+(x) = \varphi(y_0) + \psi(d(x))$，其中 $d(x) = \operatorname{dist}(x, \partial\Omega)$ 为内向边界距离函数。注意到 $|\nabla d| \equiv 1$，距离等值面平行内缩时的散度恰为 $-\Delta d(y_0) = (n-1) H_{\partial\Omega}(y_0)$！将径向凹递增轮廓 $\psi(d) = \frac{1}{K}\ln(1 + \Lambda d)$ 代入极小曲面算子，在高梯度极限 $\psi'(d) \gg 1$ 下，主项恰好分离出 $-\psi'(d)^2 (n-1) H_{\partial\Omega}(y_0)$ 与凹弯曲项 $\psi''(d) < 0$。唯有当 $H_{\partial\Omega}(y_0) \ge 0$ 时，边界曲率项才不会与 $\psi'' < 0$ 唱反调，使壁垒严格为上解（平均曲率向下压），从而死死锁住边界外法向导数 $|\partial_{\boldsymbol{\nu}} u(y_0)| \le C$！一旦全局梯度被锁在有限球 $|\nabla u| \le M < \infty$ 内，算子 (22.4) 的最小特征值便拥有严格正下界 $(1 + M^2)^{-3/2} > 0$，瞬间恢复一致椭圆性！再调用第 13 章 §13.3（希尔伯特第 19 问题与 De Giorgi–Nash–Moser 定理）与 §13.2（Schauder $C^{2,\gamma}$ 正则性），连续映射法（Method of Continuity）立即给出全局光滑解。
- **反方向（若某处 $H_{\partial\Omega}(y_0) < 0 \implies$ 高落差边值必崩溃无解）**：设想二维环形区域 $\Omega = \{R_1 < |x| < R_2\} \subset \mathbb{R}^2$，其内圆边界 $|x| = R_1$ 朝向域内的曲率为**负值** $\kappa = -1/R_1 < 0$！如果我们在外圆 $|x| = R_2$ 令高度 $u = 0$，而在内圆 $|x| = R_1$ 把高度向上提拉至 $u = M > 0$，旋转对称极小图必然是一截悬链面的上半支：$u(r) = c\cosh^{-1}(r/c)$ 的镜像翻转 $u(r) = \int_r^{R_2} \frac{c\,ds}{\sqrt{s^2 - c^2}}$（其中腰半径 $c \le R_1$）。但这个积分存在与 $c \le R_1$ 无关的**绝对高度天花板** $M_{\max} = \int_{R_1}^{R_2} \frac{R_1\,ds}{\sqrt{s^2 - R_1^2}} = R_1 \cosh^{-1}(R_2/R_1) < \infty$！一旦你要求内环高度 $M > M_{\max}$，任何光滑极小图都在抵达内环前就已经垂直竖立（$|\nabla u| \to \infty$）却仍然够不到高度 $M$——真实的肥皂膜只能沿着内圆柱壁拉出一圈竖直液套再加上跳跃边界，经典边值解彻底灰飞烟灭！

**证明（核心定量骨架）**
**第一步：唯一性（能量严格凸性）**。设 $u_1, u_2 \in C^2(\Omega) \cap C^0(\bar{\Omega})$ 均为同边值 $\varphi$ 的解。由于被积函数 $F(p) = \sqrt{1 + |p|^2}$ 的 Hessian 矩阵 $D^2_p F(p) = a^{ij}(p)$ 对一切有限 $p \in \mathbb{R}^n$ 严格正定，若 $u_1 \not\equiv u_2$，取中点函数 $\bar{u} = \frac{1}{2}(u_1 + u_2)$，严格凸性保证 $\mathcal{A}(\bar{u}) < \frac{1}{2}\mathcal{A}(u_1) + \frac{1}{2}\mathcal{A}(u_2)$；但另一方面，将极小曲面方程乘 $(u_1 - u_2)$ 分部积分可得 $\int_\Omega \left(\frac{\nabla u_1}{\sqrt{1+|\nabla u_1|^2}} - \frac{\nabla u_2}{\sqrt{1+|\nabla u_2|^2}}\right)\cdot\nabla(u_1 - u_2)\,dx = 0$，而左端被积函数由 $D^2_p F > 0$ 非负且仅当 $\nabla u_1 = \nabla u_2$ 时为零，故 $\nabla(u_1 - u_2) \equiv \mathbf{0}$，结合边值相等立得 $u_1 \equiv u_2$。

**第二步：当 $H_{\partial\Omega} \ge 0$ 时的边界梯度壁垒估计**。在 $\partial\Omega$ 的管状邻域 $\Omega_\delta = \{x \in \Omega : 0 < d(x) < \delta\}$ 内，边界距离函数 $d(x) = \operatorname{dist}(x, \partial\Omega) \in C^3(\bar{\Omega}_\delta)$ 满足 $|\nabla d| \equiv 1$，从而 $(d_{x_i} d_{x_j}) d_{x_i x_j} = \frac{1}{2}\partial_{x_i}(|\nabla d|^2) d_{x_i} = 0$。而且在任意点 $x \in \Omega_\delta$（设其最近边界投影点为 $y \in \partial\Omega$，边界主曲率为 $\kappa_1(y), \dots, \kappa_{n-1}(y)$），平行超曲面主曲率演化给出：

$$
-\Delta d(x) = \sum_{\alpha=1}^{n-1} \frac{\kappa_\alpha(y)}{1 - \kappa_\alpha(y) d(x)} \ge \sum_{\alpha=1}^{n-1} \kappa_\alpha(y) + \sum_{\alpha=1}^{n-1} \frac{\kappa_\alpha(y)^2 d(x)}{1 - \kappa_\alpha(y) d(x)} \ge (n-1) H_{\partial\Omega}(y) \ge 0,
$$

只要取 $\delta > 0$ 充分小使得 $\max_{\partial\Omega,\alpha} |\kappa_\alpha|\delta \le \frac{1}{2}$。现将光滑边值 $\varphi$ 延拓至 $\bar{\Omega}$，构造上壁垒 $w(x) = \varphi(x) + \psi(d(x))$，其中 $\psi(0) = 0$，$\psi'(d) > 0$，$\psi''(d) < 0$。将 $w$ 代入非散度型算子 $\mathcal{M}[w] := (1 + |\nabla w|^2)\Delta w - \sum_{i,j} w_{x_i} w_{x_j} w_{x_i x_j}$，提取关于大斜率 $\psi'(d) \gg \|\nabla\varphi\|_{C^1}$ 的最高阶项：
- 由 $|\nabla d| = 1$，梯度主部为 $\nabla w = \psi'(d)\nabla d + \nabla\varphi$，故 $1 + |\nabla w|^2 = \psi'^2 + O(\psi')$；
- 二阶导数中沿 $\nabla d$ 方向的法向二阶项 $\psi''(d)\nabla d \otimes \nabla d$ 在 $(1+|\nabla w|^2)\Delta w - \sum w_i w_j w_{ij}$ 中精准消去了最高阶 $\psi'^2 \psi''$ 项，留下的法向弯曲贡献为 $(1 + |\nabla\varphi|^2 - (\nabla\varphi\cdot\nabla d)^2)\psi''(d) \le \psi''(d) < 0$；
- 切向弯曲最高阶项则为 $\psi'(d)^3 \Delta d(x) + O(\psi'(d)^2 \|\varphi\|_{C^2})$！

因为 $-\Delta d(x) \ge 0$（即 $\Delta d(x) \le 0$！），最高三次幂项 $\psi'(d)^3 \Delta d(x) \le 0$ 非正！于是仅需选取对数壁垒 $\psi(d) = \frac{1}{A}\ln(1 + B d)$，令 $A \gg \|\varphi\|_{C^2}$ 以使 $\psi''(d) = -A \psi'(d)^2$ 压制全部 $O(\psi'^2)$ 交叉误差，再令 $B \gg e^{A \cdot 2\|\varphi\|_{L^\infty}}/\delta$ 保证在内层边界 $d = \delta$ 处 $w \ge \|\varphi\|_{L^\infty} \ge u$。由椭圆比较原理知在 $\Omega_\delta$ 上 $u(x) \le w(x)$，联立同理构造的下壁垒 $w_-(x) = \varphi(x) - \psi(d(x))$，即得一致边界梯度界 $\|\nabla u\|_{L^\infty(\partial\Omega)} \le \|\nabla\varphi\|_{L^\infty} + \frac{B}{A}$。

**第三步：内部梯度先验界与光滑自举**。对极小曲面方程关于 $x_k$ 求偏导，记 $v_k = \partial_{x_k} u$，则 $v_k$ 满足散度型线性椭圆方程 $\partial_{x_i}\left(\frac{\partial a_i}{\partial p_j}(\nabla u)\partial_{x_j} v_k\right) = 0$。由弱极值原理知 $\|v_k\|_{L^\infty(\Omega)} = \|v_k\|_{L^\infty(\partial\Omega)}$，故全局梯度一致有界 $\|\nabla u\|_{L^\infty(\bar{\Omega})} \le C_1$。此时 $v_k$ 所满足的线性散度方程具有严格正的一致椭圆常数 $\theta = (1 + C_1^2)^{-3/2} > 0$ 与 $\Lambda = 1$。调用第 13 章 §13.3（De Giorgi–Nash–Moser 定理）立得 $\nabla u \in C^{0,\gamma}$；系数 $a^{ij}(\nabla u)$ 随之升入 $C^{0,\gamma}$，再接上第 13 章 §13.2（Schauder $C^{2,\gamma}$ 估计）与标准单参数连续映射法 $\{t\varphi\}_{t\in[0,1]}$，即得唯一光滑解 $u \in C^\infty(\bar{\Omega})$。反之，若在某边界点 $y_0 \in \partial\Omega$ 处 $H_{\partial\Omega}(y_0) < 0$，可在 $y_0$ 外侧局部嵌入一段平均曲率为零但边界斜率垂直发散的高维广义悬链面（Generalized Catenoid）作为下壁垒，证明当边值在 $y_0$ 邻域突起超过有限阈值时经典解必不存在（详见 Jenkins–Serrin 1968）。 $\blacksquare$

![图 22.1：函数图像诱导度量、主曲率等值异号抵消与 Jenkins–Serrin 边界曲率壁垒几何](./img/fig_22_1.png)

*图 22.1：极小曲面方程的局部马鞍几何与全局边界曲率障碍。(a) 极小图 $\Gamma_u$ 上正交主曲率等值异号抵消表面张力法向分量，大坡度区主象征椭圆沿 $\nabla u$ 方向按 $(1+|\nabla u|^2)^{-1}$ 扁平退化；(b) 当 $H_{\partial\Omega} \ge 0$ 时，对数距离壁垒 $w^+$ 成功封锁边界法向导数；(c) 当内边界凹向域外（$H_{\partial\Omega} < 0$）且边值 $M > M_{\max}$ 时，光滑极小图在抵达边界前斜率提前发散至无穷大，触发脱壁跳跃奇点。*

---

### 同轴双圆环悬链面（Catenoid）：鞍结分岔与临界拉断一阶相变

定理 22.1 处理的是投影到平面单值域上的极小图，而物理实验室里最具戏剧性的肥皂膜现象则发生在**非单值旋转曲面**上：取两个半径均为 $R > 0$ 的金属圆环，以 $z$ 轴为公共对称轴平行放置于 $z = -d/2$ 与 $z = +d/2$ 处（轴向间距为 $d > 0$）。当两环靠得很近时，中间绷紧着一圈光滑内凹的蜂腰状旋转肥皂膜；随着实验者极其缓慢地拉开间距 $d$，肥皂膜腰身越来越细，直到某一刻——无需任何针刺扰动——液膜在眨眼间“啪”地从腰部自行夹断，弹回两个圆环内部化作两张平坦的独立圆盘！

让我们用变分法与常微分方程首次积分，分毫不差地算出这一拓扑断裂相变的全部精确数字。设旋转对称液膜的母线轮廓为 $r = r(z) > 0\ (z \in [-d/2, d/2])$，边界条件为 $r(\pm d/2) = R$。旋转曲面的面积泛函为：

$$
\mathcal{A}[r] = 2\pi \int_{-d/2}^{d/2} r(z)\sqrt{1 + r'(z)^2}\,dz.
$$

注意到被积拉格朗日量 $L(r, r') = r\sqrt{1 + r'^2}$ **不显含自变量 $z$**！根据第 1 章 §1.4（诺特定理），沿对称轴 $z$ 方向的平移不变性直接赐予我们一个守恒的“哈密顿量”（Beltrami 首次积分）：

$$
r' \frac{\partial L}{\partial r'} - L = \frac{r r'^2}{\sqrt{1 + r'^2}} - r\sqrt{1 + r'^2} = -\frac{r}{\sqrt{1 + r'^2}} = -c \quad (\text{常数 } c > 0).
$$

在原点 $z = 0$ 处由对称性（或积分极值唯一下凹点）知 $r'(0) = 0$，故积分常数 $c = r(0) > 0$ 正是肥皂膜最细处的**赤道喉部半径（Neck Radius）**！分离变量 $\frac{dr}{\sqrt{(r/c)^2 - 1}} = dz$ 并积分，立刻得到欧拉（Euler, 1744）发现的人类历史上第一个非平面旋转极小曲面——**悬链面（Catenoid）**：

$$
r(z) = c \cosh\left(\frac{z}{c}\right), \qquad z \in \left[-\frac{d}{2},\, \frac{d}{2}\right]. \tag{22.5}
$$

现在将双环边界条件 $r(\pm d/2) = R$ 代入 (22.5)，引入无量纲参数 $\xi := \frac{d}{2c} > 0$（代表半间距与喉部半径之比），我们得到决定喉部半径 $c$ 是否存在的超越代数方程：

$$
\frac{d}{R} = \frac{2\xi}{\cosh\xi} =: \Phi(\xi), \qquad \xi \in (0, +\infty).
$$

考察单峰函数 $\Phi(\xi) = \frac{2\xi}{\cosh\xi}$ 的全局性状：当 $\xi \to 0^+$（粗短圆柱）以及 $\xi \to +\infty$（极细咽喉，$\cosh\xi$ 指数增长碾压线性分子 $2\xi$）时，均有 $\Phi(\xi) \to 0^+$！对 $\xi$ 求导寻找极值点：

$$
\Phi'(\xi) = \frac{2(\cosh\xi - \xi\sinh\xi)}{\cosh^2\xi} = 0 \iff \xi_c \tanh\xi_c = 1 \iff \coth\xi_c = \xi_c.
$$

该超越方程存在唯一正实根 $\xi_c \approx 1.19967864$，将其代回 $\Phi(\xi_c)$ 即得全宇宙同轴等大双圆环悬链面的**绝对极限长径比**：

$$
\left(\frac{d}{R}\right)_{\mathrm{crit}} = \Phi(\xi_c) = \frac{2\xi_c}{\cosh\xi_c} = \frac{2}{\sinh\xi_c} \approx 1.3254868!
$$

与此同时，让我们精确计算任意悬链面分支的表面积 $\mathcal{A}_{\mathrm{cat}}(\xi)$，并与两张互不相连的平坦圆盘（称为 **Goldschmidt 不连通双圆盘解**，总面积 $\mathcal{A}_{\mathrm{disks}} = 2 \times \pi R^2 = 2\pi R^2$）一决高下：

$$
\begin{aligned}
\mathcal{A}_{\mathrm{cat}}(\xi) &= 2\pi \int_{-d/2}^{d/2} c\cosh^2\left(\frac{z}{c}\right)dz = \pi c^2 \big(\sinh(2\xi) + 2\xi\big) \\
&= 2\pi R^2 \cdot \frac{\sinh\xi\cosh\xi + \xi}{\cosh^2\xi} = 2\pi R^2 \left(\tanh\xi + \frac{\xi}{\cosh^2\xi}\right). \tag{22.6}
\end{aligned}
$$

特别地，在分岔顶点 $\xi = \xi_c$ 处，利用 $\tanh\xi_c = 1/\xi_c$ 与 $1/\cosh^2\xi_c = 1 - 1/\xi_c^2$，面积比化为一个惊人简洁的恒等式：

$$
\frac{\mathcal{A}_{\mathrm{cat}}(\xi_c)}{2\pi R^2} = \frac{1}{\xi_c} + \xi_c\left(1 - \frac{1}{\xi_c^2}\right) = \xi_c \approx 1.19968 > 1!
$$

而在更早的参数 $\xi_* \approx 0.63923$（满足 $\tanh\xi_* + \xi_*/\cosh^2\xi_* = 1 \iff 2\xi_* = 1 + e^{-2\xi_*}$，对应间距比 $(d/R)_* = \Phi(\xi_*) \approx 1.05536$）处，胖悬链面的面积就已经追平了双圆盘面积 $2\pi R^2$！汇总以上计算，我们得到一幅堪比统计物理范德瓦尔斯气液相变的完整几何分岔图景：

**命题 22.1（同轴双圆环悬链面的鞍结分岔与一阶拉断相变）**
设两个半径为 $R$ 的同轴平行圆环间距为 $d$，记相变阈值 $\rho_* \approx 1.0554$（Maxwell 等面积点）与临界分岔值 $\rho_c \approx 1.3255$（鞍结湮灭点）。
1. **双解共存与全局稳定区（$0 < d/R < \rho_* \approx 1.0554$）**：超越方程 $\Phi(\xi) = d/R$ 恰有两个正根 $0 < \xi_{\mathrm{thick}} < \xi_c < \xi_{\mathrm{thin}}$，对应一胖一瘦两个共边悬链面。其中**胖悬链面**（$\xi_{\mathrm{thick}} < \xi_*$，腰粗 $c/R > 0.8255$）是面积的**严格全局极小点**（$\mathcal{A}_{\mathrm{cat}}(\xi_{\mathrm{thick}}) < 2\pi R^2$）；而**瘦悬链面**（$\xi_{\mathrm{thin}} > \xi_c$，细蜂腰）是 Morse 指标为 $1$ 的**不稳定鞍点**（轻微径向扰动即令其向胖悬链面弹开，或向内捏断成双圆盘）。
2. **亚稳态过热悬链面区（$\rho_* \approx 1.0554 < d/R < \rho_c \approx 1.3255$）**：此时胖悬链面的面积已超过 Goldschmidt 双圆盘（$2\pi R^2 < \mathcal{A}_{\mathrm{cat}}(\xi_{\mathrm{thick}}) < 2.399\pi R^2$），全局绝对面积极小解已易主为两张分离圆盘！然而胖悬链面依然是光滑连通曲面空间中的**严格局部极小点**——若想连续把蜂腰捏断至零，必须先翻越瘦悬链面构成的有限能量势垒 $\Delta\mathcal{A} = \mathcal{A}_{\mathrm{cat}}(\xi_{\mathrm{thin}}) - \mathcal{A}_{\mathrm{cat}}(\xi_{\mathrm{thick}}) > 0$。因此，避震良好的实验室内肥皂膜能以“亚稳态（Metastable State）”顽强存活！
3. **鞍结湮灭与灾难拉断（$d/R = \rho_c \approx 1.3255$ 及 $d/R > \rho_c$）**：当 $d/R \uparrow \rho_c$ 时，稳定胖悬链面与不稳定瘦悬链面在 $\xi = \xi_c$（临界腰径比 $c_c / R = 1/\cosh\xi_c \approx 0.5524$）处正面相撞合并，势垒高度 $\Delta\mathcal{A} \downarrow 0$ 归零（**鞍结分岔 Saddle-Node Bifurcation**）。一旦 $d/R > 1.3255$，光滑旋转极小曲面解在数学上**彻底绝迹**，液膜势必沿着我们将在第 23 章 §23.2 深入剖析的平均曲率流发生有限时间**颈缩奇点（Neckpinch）**，断裂跃迁为两张平坦的 Goldschmidt 圆盘！

---

### 计算实现原理：极小曲面阻尼牛顿-有限元求解与悬链面分岔追踪

在数值计算极小曲面方程 $\operatorname{div}\left(\frac{\nabla u}{\sqrt{1+|\nabla u|^2}}\right) = 0$（如在马鞍形四折铁丝框或 Scherk / Enneper 扭曲边界上提拉三维肥皂膜）时，若直接采用简单的不动点皮卡迭代（冻结上一拍梯度计算分母 $\sqrt{1+|\nabla u^{(k)}|^2}$），在大梯度区域收敛极其缓慢。最稳健保结构的计算策略是在三角剖分分片线性有限元空间 $V_h \subset H^1(\Omega)$ 上，直接对面积泛函 $\mathcal{A}(u_h) = \sum_{T \in \mathcal{T}_h} |T|\sqrt{1 + |\nabla u_h|_T^2}$ 构造精确的**二阶变分切刚度矩阵（Tangent Stiffness Matrix）**并实施带回溯线搜索的**阻尼牛顿法（Damped Newton-FEM）**：

在每个三角形单元 $T$ 上，分片线性函数梯度 $\mathbf{p}_T = \nabla u_h|_T$ 为常向量！泛函的一阶残差向量对应离散平均曲率力 $R_i(u_h) = \sum_{T} |T| \frac{\mathbf{p}_T \cdot \nabla\phi_i}{\sqrt{1+|\mathbf{p}_T|^2}}$，而精确的牛顿二阶导数矩阵（Hessian）恰好由各向异性退化椭圆张量 (22.4) 组装而成：

$$
K_{ij}(u_h) = \frac{\partial R_i}{\partial u_j} = \sum_{T \in \mathcal{T}_h} \frac{|T|}{\sqrt{1 + |\mathbf{p}_T|^2}} \nabla\phi_i^\top \left(I_2 - \frac{\mathbf{p}_T \mathbf{p}_T^\top}{1 + |\mathbf{p}_T|^2}\right) \nabla\phi_j.
$$

由于 $I_2 - \frac{\mathbf{p}_T \mathbf{p}_T^\top}{1+|\mathbf{p}_T|^2}$ 对一切有限网格梯度严格对称正定，每步牛顿方向 $\delta u = -K(u_h)^{-1} R(u_h)$ 必然是面积泛函 $\mathcal{A}(u_h)$ 的**严格下降方向**！配合 Armijo 能量单调下降步长准则，仅需 6–8 次迭代即可将残差压至机器精度 $10^{-13}$。下面给出自包含的核心算法实现片段（对应规划交付物 `sec22_01_minimal_surface_catenoid_snap.py` 核心逻辑）：

```python
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq

def solve_minimal_graph_newton_fem(pts, tris, bdy_idx, bdy_vals, tol=1e-12, max_iter=25):
    """在二维三角网格上用阻尼牛顿-P1有限元法极小化肥皂膜面积泛函 int sqrt(1+|grad u|^2) dx"""
    N, M = len(pts), len(tris)
    free_idx = np.setdiff1d(np.arange(N), bdy_idx)
    # 预计算每个三角形单元的面积 |T| 与 3 个基函数常梯度 grad_phi: (M, 3, 2)
    v0, v1, v2 = pts[tris[:, 0]], pts[tris[:, 1]], pts[tris[:, 2]]
    detJ = (v1[:, 0] - v0[:, 0]) * (v2[:, 1] - v0[:, 1]) - (v2[:, 0] - v0[:, 0]) * (v1[:, 1] - v0[:, 1])
    area = 0.5 * np.abs(detJ)
    grad_phi = np.zeros((M, 3, 2))
    grad_phi[:, 0] = np.column_stack([v1[:, 1] - v2[:, 1], v2[:, 0] - v1[:, 0]]) / detJ[:, None]
    grad_phi[:, 1] = np.column_stack([v2[:, 1] - v0[:, 1], v0[:, 0] - v2[:, 0]]) / detJ[:, None]
    grad_phi[:, 2] = np.column_stack([v0[:, 1] - v1[:, 1], v1[:, 0] - v0[:, 0]]) / detJ[:, None]

    # 第0步：以同边值线性调和解 (p_T = 0 时的刚度矩阵) 作为极佳热启动初值
    u = np.zeros(N); u[bdy_idx] = bdy_vals
    def eval_area(u_vec):
        p = np.einsum('mk,mkd->md', u_vec[tris], grad_phi)
        return np.sum(area * np.sqrt(1.0 + np.sum(p**2, axis=1)))

    for it in range(max_iter):
        p = np.einsum('mk,mkd->md', u[tris], grad_phi)          # (M, 2) 单元常梯度
        w = np.sqrt(1.0 + np.sum(p**2, axis=1))                 # sqrt(1 + |grad u|^2)
        # 组装一阶变分残差向量 R_i
        res_elem = (area / w)[:, None] * np.einsum('mkd,md->mk', grad_phi, p)
        R = np.bincount(tris.ravel(), weights=res_elem.ravel(), minlength=N)
        if it > 0 and np.linalg.norm(R[free_idx], np.inf) < tol:
            break
        # 组装二阶变分退化椭圆切刚度矩阵 K_ij
        I2 = np.eye(2)[None, :, :]
        A_tensor = (area / w)[:, None, None] * (I2 - (p[:, :, None] * p[:, None, :]) / (w**2)[:, None, None])
        K_elem = np.einsum('mid,mde,mje->mij', grad_phi, A_tensor, grad_phi)
        rows = np.repeat(tris, 3, axis=1).ravel()
        cols = np.tile(tris, (1, 3)).ravel()
        K = csr_matrix((K_elem.ravel(), (rows, cols)), shape=(N, N))
        # 求解自由节点牛顿步并执行 Armijo 面积单调下降线搜索
        du_free = spsolve(K[free_idx][:, free_idx], -R[free_idx]) if it > 0 else \
                  spsolve(K[free_idx][:, free_idx], -K[free_idx][:, bdy_idx] @ bdy_vals)
        du = np.zeros(N); du[free_idx] = du_free
        A0, slope, alpha = eval_area(u), np.dot(R, du), 1.0
        while it > 0 and eval_area(u + alpha * du) > A0 + 1e-4 * alpha * slope:
            alpha *= 0.5
        u += alpha * du
    return u, eval_area(u)

def catenoid_bifurcation_branches(n_pts=300):
    """计算同轴双圆环悬链面的胖/瘦双解分支、无量纲喉径 c/R 与归一化面积 A/(2*pi*R^2)"""
    xi_crit = brentq(lambda x: x * np.tanh(x) - 1.0, 0.5, 2.0)   # xi_c ≈ 1.1996786
    d_over_R_crit = 2.0 * xi_crit / np.cosh(xi_crit)             # (d/R)_crit ≈ 1.3254868
    xi_thick = np.linspace(1e-3, xi_crit, n_pts)
    xi_thin  = np.linspace(xi_crit, 4.5, n_pts)
    branch_data = lambda xi: (2.0 * xi / np.cosh(xi), 1.0 / np.cosh(xi), np.tanh(xi) + xi / np.cosh(xi)**2)
    return xi_crit, d_over_R_crit, branch_data(xi_thick), branch_data(xi_thin)
```

![图 22.2：同轴双圆环悬链面双解分岔、亚稳态势垒与临界拉断相变及马鞍铁丝框极小曲面有限元模拟](./img/fig_22_2.png)

*图 22.2：肥皂膜极小曲面的三维有限元求解与同轴双环悬链面拉断一阶相变。(a) 阻尼牛顿-有限元法求得的马鞍边界极小图及负高斯曲率 $K \le 0$ 分布；(b) 喉径比 $c/R$ 随间距比 $d/R$ 的鞍结分岔曲线，胖、瘦两支悬链面在临界比 $(d/R)_{\mathrm{crit}} \approx 1.3255$ 碰撞湮灭；(c) 归一化面积 $\mathcal{A}/(2\pi R^2)$ 呈现经典的尖点分岔燕尾环：在 $d/R \in (1.0554, 1.3255)$ 内胖悬链面受瘦悬链面势垒 $\Delta\mathcal{A}$ 保护处于亚稳态，直至 $1.3255$ 势垒归零引发颈缩跳变。*

---

## 22.2 Bernstein 定理的维度惊雷：为什么七维以下全空间极小图必是平面，八维却长出尖锥？

### 几何发问：无需无穷远增长界的非线性刚性奇迹

回想第 5 章 §5.5（有界调和函数 Liouville 定理）：对于线性拉普拉斯方程 $\Delta u = 0$，若仅知道 $u : \mathbb{R}^n \to \mathbb{R}$ 在全空间光滑，我们绝不可能断定 $u$ 是常数或仿射线性函数——二次鞍面 $u(x_1, x_2) = x_1^2 - x_2^2$、三次调和多项式 $x_1^3 - 3x_1 x_2^2$ 乃至指数振荡函数 $e^{x_1}\cos x_2$ 全都是合法的全空间调和解！要想迫使全空间调和函数退化为仿射平面 $u(x) = \mathbf{a}\cdot x + b$，**必须人为外加无穷远次二次增长约束** $|u(x)| = o(|x|^2)\ (|x|\to\infty)$。

1915 年，苏联数学家谢尔盖·伯恩斯坦（Sergei Bernstein）提出并证明了一个石破天惊的二维定理：如果将线性调和方程替换为拟线性极小曲面方程

$$
\operatorname{div}\left(\frac{\nabla u}{\sqrt{1 + |\nabla u|^2}}\right) = 0 \qquad \text{in } \mathbb{R}^n,
$$

那么在二维全平面 $n = 2$ 上，**无需附加任何无穷远有界性或多项式增长假设**——哪怕允许 $u(x_1, x_2)$ 在无穷远以双指数速度狂飙——任何定义在整个 $\mathbb{R}^2$ 上的 $C^2$ 解都**必然是平凡的仿射平面** $u(x_1, x_2) = a_1 x_1 + a_2 x_2 + b$！

为什么非线性几何面积极小化拥有如此霸道的全局刚性？直观上，线性鞍面 $u = x_1^2 - x_2^2$ 虽然在原点处主曲率抵消（$u_{x_1 x_1} + u_{x_2 x_2} = 2 - 2 = 0$），但一旦远离原点进入大梯度区 $|\nabla u| = 2|x| \gg 1$，Induced 度量把坡面严重拉长，要继续保持非线性平均曲率 $H \equiv 0$，两个正交主曲率的平衡条件变得极其苛刻，在全平面上根本无法自洽延拓到无穷远而不发生投影翻折（例如经典 Enneper 极小曲面在无穷远必然自交而无法保持为单值函数图像！）。

Bernstein 定理问世后，“**对于任意空间维数 $n \ge 3$，定义在全空间 $\mathbb{R}^n$ 上的极小曲面方程光滑解是否必为仿射超平面？**”成为了统摄二十世纪几何分析半壁江山的**广义 Bernstein 问题**。没有人能预料到，这场跨越半个多世纪的智慧接力，最终竟以一场颠覆人类低维直觉的“八维惊雷”收场：
- **$n = 2$**：Bernstein（1915），借助二维复分析等温坐标与球面高斯映射全纯性证出；
- **$n = 3$**：Fleming（1962）开辟无穷远“吹缩切锥（Blow-down Tangent Cone）”几何测度论新纲领，De Giorgi（1965）发明精妙的柱面降维技巧攻克三维；
- **$n = 4$**：Almgren（1966）通过球面三维极小子流形拓扑分析推进至四维；
- **$n \le 7$**：James Simons（1968）导出震撼学界的曲率二阶椭圆恒等式，一举封死 $\mathbb{R}^3$ 至 $\mathbb{R}^7$ 中一切非平坦稳定极小超锥，将 Bernstein 定理推至 $n = 7$！同时他在论文末尾留下一枚重磅炸弹——在八维空间 $\mathbb{R}^8 = \mathbb{R}^4 \times \mathbb{R}^4$ 中显式写出了一个满足局部稳定性不等式的奇异圆锥 $\{|x|^2 = |y|^2\}$；
- **$n \ge 8$ 的大反转**：仅仅一年之后，Bombieri、De Giorgi 与 Giusti（1969）联手严格证明八维 Simons 锥确实是全局面积极小化的，并以此为骨架在 $\mathbb{R}^8$（从而一切 $n \ge 8$）上构造出了**真正弯曲的非仿射光滑全局极小图**！

为什么偏微分方程会在 $n = 7$ 与 $n = 8$ 之间划下一道生死天堑？接下来，我们将用完全透明的几何与分析工具，亲手解剖这一奇迹的每一步齿轮。

---

### 面积二阶变分、校准几何与稳定性不等式

极小超曲面 $M^n \subset \mathbb{R}^{n+1}$ 满足 $H \equiv 0$，仅说明它是面积泛函的一阶驻点（如同悬链面中的不稳定瘦分支，或圆球面上的大圆测地线）。要判断它是否真正局部极小化面积，必须考察面积泛函的**二阶变分**。

**命题 22.2（极小超曲面的面积二阶变分与 Jacobi 稳定算子）**
设 $M^n \subset \mathbb{R}^{n+1}$ 为光滑可定向极小超曲面（$H \equiv 0$），单位法向量场为 $\boldsymbol{\nu}$。对任意紧支光滑法向扰动 $\varphi \in C_c^\infty(M)$，令单参数形变超曲面为 $M_t = \{x + t\varphi(x)\boldsymbol{\nu}(x) : x \in M\}$。则面积在 $t = 0$ 处的二阶变分公式为：

$$
\left.\frac{d^2}{dt^2}\right|_{t=0} \mathcal{A}(M_t) = \int_M \left(|\nabla_M \varphi|^2 - |A|^2 \varphi^2\right) d\mu_M = -\int_M \varphi\,\mathcal{J}_M \varphi\,d\mu_M, \tag{22.7}
$$

其中 $|A|^2 = h_{ij}h^{ij} = \sum_{i=1}^n \kappa_i^2$ 是第二基本形式模长平方（刻画超曲面在环境空间中的总弯曲程度），自伴线性椭圆算子 $\mathcal{J}_M := \Delta_M + |A|^2$ 称为 **Jacobi 稳定算子**。若对一切 $\varphi \in C_c^\infty(M)$ 二阶变分均非负，则称极小超曲面 $M$ 是**稳定的（Stable）**。

**证明**
选择局部切标架使在考察点处诱导度量 $g_{ij}(0) = \delta_{ij}$ 且一阶导为零。形变映射 $\mathbf{X}_t(x) = \mathbf{X}(x) + t\varphi(x)\boldsymbol{\nu}(x)$ 的切基向量为 $\partial_i \mathbf{X}_t = \partial_i \mathbf{X} + t(\partial_i\varphi)\boldsymbol{\nu} + t\varphi\,\partial_i\boldsymbol{\nu}$。利用 Weingarten 方程 $\partial_i\boldsymbol{\nu} = -h_i^k \partial_k\mathbf{X}$ 以及 $\partial_i\mathbf{X}\cdot\boldsymbol{\nu} = 0$，计算形变度量张量 $g_{ij}(t) = \partial_i\mathbf{X}_t \cdot \partial_j\mathbf{X}_t$ 至 $t^2$ 阶精确项：

$$
g_{ij}(t) = \delta_{ij} - 2t\varphi h_{ij} + t^2\left(\partial_i\varphi\,\partial_j\varphi + \varphi^2 h_{ik} h_j^k\right).
$$

利用行列式二阶展开恒等式 $\det(I + t B + t^2 C) = 1 + t\operatorname{tr}B + t^2\left(\operatorname{tr}C + \frac{1}{2}(\operatorname{tr}B)^2 - \frac{1}{2}\operatorname{tr}(B^2)\right) + O(t^3)$，并代入极小曲面条件 $\operatorname{tr}B = -2\varphi\operatorname{tr}h = -2n\varphi H = 0$，一阶项彻底归零，平方根面积元展开简化为：

$$
\sqrt{\det g(t)} = \sqrt{1 + t^2\left(|\nabla_M\varphi|^2 + \varphi^2|A|^2 - 2\varphi^2|A|^2\right) + O(t^3)} = 1 + \frac{t^2}{2}\left(|\nabla_M\varphi|^2 - |A|^2\varphi^2\right) + O(t^3).
$$

在 $M$ 上积分并对 $t$ 求两次导数即得 (22.7)。 $\blacksquare$

> **【几何透视：切向拉伸恢复力 vs 法向弯曲失稳力的拔河】**
> 二阶变分公式 (22.7) 具有无与伦比的力学透明性：
> - 第一项 $+\int_M |\nabla_M \varphi|^2\,d\mu_M \ge 0$ 是**切向鼓包拉伸惩罚**：将薄膜局部顶起一个波包 $\varphi$，边缘斜率 $|\nabla_M\varphi|$ 必然拉长面积，试图维持稳定；
> - 第二项 $-\int_M |A|^2 \varphi^2\,d\mu_M \le 0$ 是**背景曲率诱导的失稳收益**：当原曲面弯曲越剧烈（$|A|^2$ 越大，如上一节瘦悬链面细窄的蜂腰处），沿着曲率内缩方向移动法向位移 $\varphi$，能成倍缩减弯曲弧长从而净赚面积！
>
> 极小曲面是否稳定，完全取决于流形上的广义 Poincaré / Hardy 梯度能量能否压住曲率势阱 $|A|^2$！

那么，由单值函数 $u : \Omega \to \mathbb{R}$ 张成的**极小图 $\Gamma_u$** 是否一定稳定？答案不仅是局部稳定，而且在同边界的一切竞争超曲面（哪怕是打了无数个洞、长出高亏格把手的可定向曲面！）中都是**严格全局面积最小**的！其证明无需任何繁琐分析，只需借助微分几何中惊艳绝伦的**校准矢量场（Calibration Vector Field）**技巧：

**引理 22.1（极小图的校准形式与全局面积极小性）**
设 $u \in C^2(\Omega)$ 是开集 $\Omega \subset \mathbb{R}^n$ 上的极小曲面方程解。则其图像 $\Gamma_u = \{(x, u(x)) : x \in \Omega\}$ 在垂直柱体 $\Omega \times \mathbb{R}$ 内是全局面积极小化的：对 $\Gamma_u$ 内的任意紧致子块 $K \subset \Gamma_u$ 以及 $\Omega \times \mathbb{R}$ 中任何满足同调边界相同（$\partial\Sigma = \partial K$）的光滑可定向超曲面 $\Sigma$，恒有 $\mathcal{A}(K) \le \mathcal{A}(\Sigma)$。特别地，全空间极小图 $M = \Gamma_u$ 处处满足**稳定性不等式**：

$$
\int_M |A|^2 \varphi^2\,d\mu_M \le \int_M |\nabla_M \varphi|^2\,d\mu_M, \qquad \forall \varphi \in C_c^\infty(M). \tag{22.9}
$$

**证明**
将 $\Gamma_u$ 的单位上法向量场 $\boldsymbol{\nu}(x) = \frac{(-\nabla u(x), 1)}{\sqrt{1 + |\nabla u(x)|^2}}$ 沿竖直 $z$ 轴**平移铺满整个无穷高柱体** $\Omega \times \mathbb{R}$，定义环境空间场：

$$
\boldsymbol{\omega}(x, z) := \left(-\frac{\nabla u(x)}{\sqrt{1 + |\nabla u(x)|^2}},\, \frac{1}{\sqrt{1 + |\nabla u(x)|^2}}\right), \qquad (x, z) \in \Omega \times \mathbb{R}.
$$

这个向量场具备两条黄金性质：（1）处处具有单位模长 $|\boldsymbol{\omega}(x,z)| \equiv 1$；（2）由于最后一个分量不依赖竖直变量 $z$，它在 $(n+1)$ 维柱体内的全散度恰好等于极小曲面方程左端的相反数：

$$
\operatorname{div}_{x,z} \boldsymbol{\omega}(x,z) = -\operatorname{div}_x\left(\frac{\nabla u(x)}{\sqrt{1 + |\nabla u(x)|^2}}\right) + \frac{\partial}{\partial z}\left(\frac{1}{\sqrt{1 + |\nabla u(x)|^2}}\right) = 0 + 0 = 0!
$$

现设 $K - \Sigma = \partial D$ 围闭柱体内的 $(n+1)$ 维有界区域 $D \subset \Omega \times \mathbb{R}$。对零散度场 $\boldsymbol{\omega}$ 应用高斯散度定理，并结合柯西-施瓦茨逐点不等式 $\boldsymbol{\omega}\cdot\boldsymbol{\nu}_\Sigma \le |\boldsymbol{\omega}||\boldsymbol{\nu}_\Sigma| = 1$，三行之内即见分晓：

$$
\mathcal{A}(K) = \int_K 1\,d\mu = \int_K \boldsymbol{\omega}\cdot\boldsymbol{\nu}_K\,d\mu \stackrel{\operatorname{div}\boldsymbol{\omega}=0}{=} \int_\Sigma \boldsymbol{\omega}\cdot\boldsymbol{\nu}_\Sigma\,d\mu \le \int_\Sigma |\boldsymbol{\omega}|\,d\mu = \mathcal{A}(\Sigma)! \tag{22.8}
$$

既然 $\Gamma_u$ 是紧致扰动下的全局面积最小值点，其二阶变分 (22.7) 必恒非负，移项即得稳定性不等式 (22.9)。 $\blacksquare$

> **【快速试金石：$n=2$ 时的对数截断技巧为何能瞬间证出平面性？】**
> 在二维极小图 $M^2 = \Gamma_u \subset \mathbb{R}^3$ 上，校准引理 22.1 不仅给出稳定性不等式 $\int_M |A|^2\varphi^2 \le \int_M |\nabla_M\varphi|^2$，还附赠了一条**欧氏球内面积二次增长上界**：用外球面的一半 $\partial B_R \cap \Omega$ 替代竞争曲面 $\Sigma$，立知 $\mathcal{H}^2(M \cap B_R(0)) \le \frac{1}{2}\mathcal{H}^2(\partial B_R^3) = 2\pi R^2$！在二维空间中，面积二次增长恰好与**对数截断函数**擦出临界火花：取径向分段对数函数 $\varphi_R(x) = 1\ (|x|\le R)$，$\varphi_R(x) = 2 - \frac{\ln|x|}{\ln R}\ (R < |x| < R^2)$，$\varphi_R(x) = 0\ (|x|\ge R^2)$。利用 $|\nabla_M |x|| \le 1$ 在二进环层 $B_{2^k R} \setminus B_{2^{k-1}R}$ 上分块估算，立得 $\int_M |\nabla_M\varphi_R|^2\,d\mu_M \le \frac{1}{(\ln R)^2}\int_{M\cap(B_{R^2}\setminus B_R)} \frac{d\mu_M}{|x|^2} \lesssim \frac{1}{\ln R} \to 0\ (R \to \infty)$！代入稳定性不等式令 $R \to \infty$，左端迫使 $\int_M |A|^2\,d\mu_M = 0 \implies A \equiv 0$，即 $M^2$ 处处全测地，必为平面！
> 然而一旦维数 $n \ge 3$，球内极小图面积按 $\mathcal{H}^n(M \cap B_R) \lesssim R^n$ 增长，不论怎样设计径向截断函数，容量积分 $\int_{B_R} |\nabla\varphi_R|^2\,d\mu_M \gtrsim R^{n-2} \to +\infty$ 再也无法压向零！要征服高维，必须祭出更深邃的几何武器。

---

### 单调性公式、无穷远吹缩切锥与 De Giorgi 降维桥

Fleming（1962）提出了一个极富几何想象力的视角转换：既然无法直接在有限处看出全空间极小图 $\Gamma_u \subset \mathbb{R}^{n+1}$ 是否弯曲，不妨**乘坐火箭退向无穷远太空俯瞰它**——对任意大尺度 $R \to +\infty$，考察等比例缩小超曲面 $\Gamma_R := \frac{1}{R}\Gamma_u = \{(x, R^{-1}u(Rx))\}$！是什么保证了当 $R \to \infty$ 时，$\Gamma_R$ 不会混乱振荡，而是一定收敛到一个极其规整的几何极限（圆锥）？答案是几何测度论的基石——**极小曲面单调面积比公式（Monotonicity Formula）**！

在无边极小超曲面 $M^n \subset \mathbb{R}^{n+1}$（满足 $\mathbf{H} \equiv \mathbf{0}$）上，以任意点 $x_0 \in \mathbb{R}^{n+1}$（不妨取 $x_0 = 0$）为中心，位置向量场 $\mathbf{X}(x) = x$ 投影到切空间的分量 $x^\top$ 具有精确常散度 $\operatorname{div}_M(x^\top) = n + n\mathbf{H}\cdot x = n$。在球截块 $M \cap B_r(0)$ 上对 $x^\top$ 应用散度定理，并结合距离函数 $|x|$（满足 $|\nabla_M |x|| = |x^\top|/|x|$）的余面积公式 $\frac{d}{dr}\mathcal{H}^n(M \cap B_r) = \int_{M\cap\partial B_r} \frac{r}{|x^\top|}\,d\mathcal{H}^{n-1}$，直接对归一化球体积密度比 $\Theta_M(0, r) := \frac{\mathcal{H}^n(M \cap B_r(0))}{\omega_n r^n}$（其中 $\omega_n = |B_1^n|$ 为 $n$ 维单位球体积）求导：

$$
\begin{aligned}
\frac{d}{dr}\left(\frac{\mathcal{H}^n(M \cap B_r(0))}{\omega_n r^n}\right) &= \frac{1}{\omega_n r^{n+1}}\left(r\frac{d}{dr}\mathcal{H}^n(M \cap B_r(0)) - n\,\mathcal{H}^n(M \cap B_r(0))\right) \\
&= \frac{1}{\omega_n r^{n+1}} \int_{M \cap \partial B_r(0)} \left(\frac{r^2}{|x^\top|} - |x^\top|\right) d\mathcal{H}^{n-1} \\
&= \frac{1}{\omega_n r^{n+1}} \int_{M \cap \partial B_r(0)} \frac{|x^\perp|^2}{|x^\top|}\,d\mathcal{H}^{n-1} = \frac{d}{dr}\int_{M \cap B_r(0)} \frac{|x^\perp|^2}{\omega_n |x|^{n+2}}\,d\mu_M \ge 0! \tag{22.10}
\end{aligned}
$$

公式 (22.10) 是整座几何分析大厦中最具魔力的恒等式之一：
1. **向内看（$r \downarrow 0$）**：若 $0 \in M$ 是光滑内点，$M$ 在无穷小尺度近似于切平面 $\mathbb{R}^n$，故极限密度 $\lim_{r\downarrow 0}\Theta_M(0,r) = 1$；
2. **向外看（$r \uparrow +\infty$）**：对极小图 $M = \Gamma_u$，校准估计给出一致上界 $\Theta_M(0,r) \le \frac{1}{2\omega_n}\mathcal{H}^n(\partial B_1^{n+1}) < \infty$。单调递增有上界必有极限 $\Theta_\infty := \lim_{R\to\infty}\Theta_M(0, R) \ge 1$！
3. **吹缩必得圆锥（Blow-down Tangent Cone at Infinity）**：考虑缩放族 $M_R = \frac{1}{R} M$。由于 $\Theta_{M_R}(0, \rho) = \Theta_M(0, R\rho) \to \Theta_\infty$ 对**一切半径** $\rho > 0$ 收敛于**同一个常数** $\Theta_\infty$，按有限周长集紧性选出子列极限超曲面 $M_\infty$ 后，在 $M_\infty$ 上面积比导数恒为零，故 (22.10) 右端迫使 $|x^\perp|^2 \equiv 0$！位置向量 $x$ 处处相切于 $M_\infty$，说明无穷远吹缩极限 $M_\infty$ 必然是一个以原点为顶点的**面积极小化超锥（Area-minimizing Hypercone）**！
4. **刚性闭环**：假若能证明该吹缩超锥 $M_\infty$ 只能是平坦超平面（其球体积密度为 $\Theta_\infty = 1$），那么单调夹逼 $1 = \Theta_M(x_0, 0^+) \le \Theta_M(x_0, r) \le \Theta_\infty = 1$ 迫使原曲面 $M$ 对每一点 $x_0 \in M$ 及一切 $r > 0$ 都有 $(x - x_0)^\perp \equiv \mathbf{0}$——即原极小图 $\Gamma_u$ 本身就是一张平坦超平面！

不仅如此，De Giorgi（1965）还发现了一个免费**赚取一维空间维数**的绝妙几何桥梁：与其直接吹缩 $n$ 维图 $\Gamma_u \subset \mathbb{R}^{n+1}$，不如考察其下方柱状子图区域 $E = \{(x,z) \in \mathbb{R}^n \times \mathbb{R} : z < u(x)\} \subset \mathbb{R}^{n+1}$！若 $u$ 不是仿射平面（特别地，当梯度无界时），对区域作缩放 $E_R = \frac{1}{R} E = \{(x, z) : z < R^{-1}u(Rx)\}$。沿着那些使 $R^{-1}u(Rx) \to +\infty$ 的水平射线，不等式 $z < +\infty$ 对**任意竖直高度 $z \in \mathbb{R}$** 统统成立；沿着使 $R^{-1}u(Rx) \to -\infty$ 的方向则对任意 $z \in \mathbb{R}$ 统统不成立！结果，吹缩极限集 $E_\infty$ 在竖直 $z$ 方向彻底平移不变，退化为一根**竖直柱体** $E_\infty = K \times \mathbb{R} \subset \mathbb{R}^n \times \mathbb{R}$！既然柱面 $\partial E_\infty = (\partial K) \times \mathbb{R}$ 在 $\mathbb{R}^{n+1}$ 中面积极小，其水平横截面 $\mathcal{C}^{n-1} := \partial K \subset \mathbb{R}^n$ 就必然是**降了一维的 $\mathbb{R}^n$ 空间内部的面积极小化超锥**！

![图 22.3：极小图校准矢量场全局极小性证明与无穷远吹缩切锥（Blow-down Tangent Cone）示意图](./img/fig_22_3.png)

*图 22.3：极小图的全局极小性校准证明与 Fleming–De Giorgi 吹缩降维机制。(a) 将极小图法向沿 $z$ 轴平移生成的零散度单位场 $\boldsymbol{\omega}$ 使同调曲面的通量恒相等，三行证出 $\mathcal{A}(K) \le \mathcal{A}(\Sigma)$；(b) 当尺度 $R \to \infty$ 吹缩时，非平凡极小图子图区域 $E_R$ 极限退化为竖直柱体 $K \times \mathbb{R}$，将 $\mathbb{R}^n$ 上 Bernstein 问题化归为 $\mathbb{R}^n$ 内 $(n-1)$ 维面积极小超锥 $\mathcal{C}^{n-1} = \partial K$ 的平坦性判定。*

---

### Simons 曲率恒等式、临界多项式 $-d^2 + 8d - 8$ 与八维 Simons 锥的诞生

经过 Fleming 与 De Giorgi 的精妙化归，广义 Bernstein 问题聚焦到了一个纯粹的几何决战点上：**在欧氏空间 $\mathbb{R}^{d+1}$（对应降维截面关系 $d + 1 = n$，即锥自身内蕴维数为 $d = n - 1$）中，是否存在除原点外光滑的非平坦稳定极小超锥 $\mathcal{C}^d \subset \mathbb{R}^{d+1}$？**（注：按维度归纳法，若一切低维极小锥皆平坦，则首个可能出现的极小锥在远离顶点 $0$ 处的球面横截面必然处处光滑，无额外低维奇异边！）

1968 年，年仅 30 岁的詹姆斯·西蒙斯（James Simons）直接对极小超曲面 $M^d \subset \mathbb{R}^{d+1}$ 的第二基本形式 $h_{ij}$ 求内蕴 Laplace–Beltrami 算子 $\Delta_M$。利用平直环境空间中的 Codazzi 完全对称性（$\nabla_k h_{ij} = \nabla_i h_{kj}$）与 Gauss 曲率方程交换二次协变导数，当平均曲率 $H \equiv 0$ 时，所有杂乱交叉项奇迹般合并为著名的 **Simons 恒等式**：

$$
\frac{1}{2}\Delta_M |A|^2 = |\nabla_M A|^2 - |A|^4! \tag{22.11}
$$

让我们亲眼见证当 (22.11) 遇上圆锥几何与稳定性不等式 (22.9) 时，是如何在短短十行精确代数内引爆维度惊雷的！

设 $\mathcal{C}^d = \{r\omega : r > 0,\ \omega \in \Sigma^{d-1}\} \subset \mathbb{R}^{d+1}$ 是以紧致光滑球面极小超曲面 $\Sigma^{d-1} \subset S^d$ 为横截面的 $d$ 维极小超锥，其诱导锥度量为 $ds^2 = dr^2 + r^2 g_\Sigma$，体积元为 $d\mu_{\mathcal{C}} = r^{d-1}\,dr\,d\sigma_\Sigma$。由锥的齐次标度性，曲率模方沿射线严格按反平方衰减：$|A|^2(r, \omega) = \frac{\alpha(\omega)^2}{r^2}$，其中 $\alpha(\omega) := |A_\Sigma|(\omega) \ge 0$ 是横截面 $\Sigma^{d-1}$ 在单位球面 $S^d$ 内的第二基本形式模长。
1. **球面横截面上的 Simons 积分恒等式**：在锥的正交标架 $\{e_0 = \partial_r,\, e_a\}$ 下，沿母线方向主曲率为零（$h_{00} = h_{0a} = 0$）。但是由于球面径向发散 $\nabla_{e_a} e_0 = \frac{1}{r} e_a$，混合协变导数非零：$(\nabla_{e_0} h)_{ab} = (\nabla_{e_a} h)_{0b} = (\nabla_{e_a} h)_{b0} = -\frac{1}{r} h_{ab}$！这三组对称指标排列为 $|\nabla_M A|^2$ 精准贡献了 $\frac{3\alpha^2}{r^4}$，故 $|\nabla_M A|^2 = \frac{3\alpha^2 + |\nabla_\Sigma A_\Sigma|^2}{r^4}$。另一方面，锥上拉普拉斯算子作用在 $r^{-2}\alpha^2$ 上给出 $\frac{1}{2}\Delta_M(r^{-2}\alpha^2) = \frac{(4 - d)\alpha^2 + \frac{1}{2}\Delta_\Sigma(\alpha^2)}{r^4}$。代入 Simons 恒等式 (22.11) 消去 $r^{-4}$，并在闭流形 $\Sigma^{d-1}$ 上积分（利用 $\int_\Sigma \Delta_\Sigma(\alpha^2)\,d\sigma_\Sigma = 0$），立得：
   $$
   \int_\Sigma \alpha^4\,d\sigma_\Sigma = \int_\Sigma |\nabla_\Sigma A_\Sigma|^2\,d\sigma_\Sigma + (d - 1)\int_\Sigma \alpha^2\,d\sigma_\Sigma.
   $$
2. **径向 Hardy 常数与横截面稳定性对决**：在锥的稳定性不等式 (22.9) 中，代入变量分离测试函数 $\varphi(r, \omega) = \psi(r)\alpha(\omega)$（其中 $\alpha = |A_\Sigma| \in H^1(\Sigma)$ 逐点满足 Kato 不等式 $|\nabla_\Sigma \alpha| \le |\nabla_\Sigma A_\Sigma|$）：
   $$
   \left(\int_0^\infty \psi(r)^2 r^{d-3}\,dr\right) \int_\Sigma \alpha^4\,d\sigma_\Sigma \le \left(\int_0^\infty \psi'(r)^2 r^{d-1}\,dr\right) \int_\Sigma \alpha^2\,d\sigma_\Sigma + \left(\int_0^\infty \psi(r)^2 r^{d-3}\,dr\right) \int_\Sigma |\nabla_\Sigma \alpha|^2\,d\sigma_\Sigma.
   $$
   根据一维加权 **Hardy 不等式**的最佳常数 $\inf_{\psi \in C_c^\infty(0,\infty)} \frac{\int_0^\infty \psi'^2 r^{d-1}\,dr}{\int_0^\infty \psi^2 r^{d-3}\,dr} = \frac{(d - 2)^2}{4}$（由临界幂函数 $\psi(r) \approx r^{-(d-2)/2}$ 乘两端光滑截断逼近达到！），消去径向积分并将上一步的 $\int_\Sigma \alpha^4$ 代入左端，移项整理竟化为一个令人目眩神迷的不等式：

   $$
   \int_\Sigma \underbrace{\left(|\nabla_\Sigma A_\Sigma|^2 - |\nabla_\Sigma \alpha|^2\right)}_{\ge\, 0\ (\text{Kato 不等式})} d\sigma_\Sigma + \left(\frac{-d^2 + 8d - 8}{4}\right) \int_\Sigma \alpha^2\,d\sigma_\Sigma \le 0!
   $$

请屏住呼吸凝视二次多项式 $-d^2 + 8d - 8 = 8 - (d - 4)^2$ 的符号变化：

$$
8 - (d - 4)^2 > 0 \iff |d - 4| < 2\sqrt{2} \approx 2.8284 \iff 1.1716 < d < \mathbf{6.8284}!
$$

- 对于**一切整数锥维数 $d \in \{2, 3, 4, 5, 6\}$**（即栖居于 $\mathbb{R}^3, \mathbb{R}^4, \mathbb{R}^5, \mathbb{R}^6, \mathbb{R}^7$ 中的超锥，经 De Giorgi 降维桥恰好对应定义在 $\mathbb{R}^n$ 上 $n = d + 1 \in \{3, 4, 5, 6, 7\}$ 的全局极小图！），系数 $\frac{8 - (d-4)^2}{4}$ **严格为正**！既然第一项非负、第二项正系数乘 $\int_\Sigma \alpha^2$，不等式 $\le 0$ 唯有当 $\alpha \equiv 0$（即 $|A| \equiv 0$，锥必为平坦超平面！）时才能成立！
- 而当锥维数刚刚跨过 $6.8284$ 踏入 **$d = 7$（对应环境空间 $\mathbb{R}^8$，即 $n = 8$！）** 的一刹那，$8 - (7 - 4)^2 = 8 - 9 = \mathbf{-1 < 0}$！符号轰然反转，阻挡奇异极小锥诞生的椭圆锁链在这一维彻底崩断！

这绝非单纯的证明技巧失效，因为在 $\mathbb{R}^8 = \mathbb{R}^4_x \times \mathbb{R}^4_y$ 中，真正的稳定极小奇异锥已经破土而出！让我们直接检验偶数维空间 $\mathbb{R}^{2m} = \mathbb{R}^m_x \times \mathbb{R}^m_y\ (m \ge 2)$ 中的**广义 Simons 锥（Clifford 超锥）**：

$$
\mathcal{C}_{m-1, m-1} := \left\{(x, y) \in \mathbb{R}^m \times \mathbb{R}^m : |x|^2 = |y|^2\right\} \subset \mathbb{R}^{2m}.
$$

**命题 22.3（广义 Simons 锥 $\mathcal{C}_{m-1,m-1}$ 的稳定性临界维数判据）**
对于任意整数 $m \ge 2$，$\mathbb{R}^{2m}$ 中的 $(2m-1)$ 维超锥 $\mathcal{C}_{m-1, m-1}$（仅在原点 $(0,0)$ 具有孤立锥奇点）均满足平均曲率 $H \equiv 0$，其第二基本形式模方为：

$$
|A|^2(x, y) = \frac{2(m - 1)}{r^2}, \qquad r = \sqrt{|x|^2 + |y|^2} > 0. \tag{22.12}
$$

该极小锥在二阶变分意义下**稳定当且仅当 $m \ge 4$（即环境空间维数 $2m \ge 8$）**：

$$
\underbrace{2(m - 1)}_{\text{曲率失稳系数 } r^2|A|^2} \le \underbrace{\frac{(2m - 3)^2}{4}}_{\text{径向 Hardy 稳定常数 } \frac{(d-2)^2}{4}} \iff 8(m - 1) \le (2m - 3)^2 \iff m \ge 4! \tag{22.13}
$$

**证明**
令二次齐次水平集函数 $f(x,y) = \frac{1}{2}(|x|^2 - |y|^2)$，在 $\mathcal{C}_{m-1,m-1} \setminus \{0\}$ 上有 $|x| = |y| = r/\sqrt{2}$，$\nabla f = (x, -y)$，$|\nabla f| = r$，故单位法向量为 $\boldsymbol{\nu} = \frac{(x, -y)}{r}$。对任意切于第一个因子球面 $S^{m-1}(r/\sqrt{2}) \times \{y\}$ 的单位切向量 $\mathbf{v} = (\xi, 0)\ (\xi \perp x, |\xi|=1)$，因 $r$ 沿 $\mathbf{v}$ 不变，方向导数为 $\nabla_{\mathbf{v}}\boldsymbol{\nu} = \frac{(\xi, 0)}{r} = +\frac{1}{r}\mathbf{v}$；同理沿第二个因子球面 $\{x\} \times S^{m-1}(r/\sqrt{2})$ 的单位切向量 $\mathbf{w} = (0, \eta)\ (\eta \perp y, |\eta|=1)$ 有 $\nabla_{\mathbf{w}}\boldsymbol{\nu} = -\frac{1}{r}\mathbf{w}$；沿径向母线 $\mathbf{e}_r = \frac{(x,y)}{r}$ 则有 $\nabla_{\mathbf{e}_r}\boldsymbol{\nu} = \mathbf{0}$。

因此，$\mathcal{C}_{m-1,m-1}$ 共有 $(m-1)$ 个主曲率等于 $+\frac{1}{r}$，$(m-1)$ 个主曲率等于 $-\frac{1}{r}$，$1$ 个主曲率等于 $0$！主曲率总和 $(m-1)\frac{1}{r} - (m-1)\frac{1}{r} + 0 = 0$（完美极小！），平方和 $|A|^2 = \frac{2(m-1)}{r^2}$ 即为 (22.12)。由于 $\alpha^2 = 2(m-1)$ 在横截面 $\Sigma = S^{m-1}(\frac{1}{\sqrt{2}}) \times S^{m-1}(\frac{1}{\sqrt{2}})$ 上是常数，拉普拉斯谱展开中最低阶球谐模正是径向纯函数 $\varphi = \psi(r)$。代入锥内蕴维数 $d = 2m - 1$ 的一维最佳 Hardy 不等式 $\int_0^\infty \psi'^2 r^{2m-2}\,dr \ge \frac{(2m-3)^2}{4}\int_0^\infty \frac{\psi^2}{r^2} r^{2m-2}\,dr$，稳定充要条件立即归结为 $8(m-1) \le (2m-3)^2$：
- 当 $m = 2$（$\mathbb{R}^4$ 中的三维锥）时：左端 $8 \times 1 = 8 > 1 = (4-3)^2$，**严重失稳**；
- 当 $m = 3$（$\mathbb{R}^6$ 中的五维锥）时：左端 $8 \times 2 = 16 > 9 = (6-3)^2$，**依然失稳**；
- 当 **$m = 4$（$\mathbb{R}^8$ 中的七维 Simons 锥 $\mathcal{C}_{3,3}$）**时：左端 $8 \times 3 = \mathbf{24} \le \mathbf{25} = (8-3)^2$！高维球面体积膨胀 $r^{2m-2}$ 带来的切向刚度二次增长 $(2m-3)^2$，终于在八维空间以 **$25$ 比 $24$** 的微弱优势反超了线性增长的曲率弯曲力 $8(m-1)$，缔造出全宇宙最低维的稳定奇异极小超锥！ $\blacksquare$

1969 年，Bombieri、De Giorgi 与 Giusti 更进一步：他们在 $\mathbb{R}^8 = \mathbb{R}^4_x \times \mathbb{R}^4_y$ 的象限平面 $(|x|, |y|)$ 上分析 $O(4)\times O(4)$ 双旋转不变常微分相图，构造出一族互不相交、渐近贴合于 Simons 锥 $\mathcal{C}_{3,3}$ 的光滑极小叶状超曲面（Minimal Foliation）铺满两侧开锥区 $\{|x| > |y|\}$ 与 $\{|x| < |y|\}$（从而利用与引理 22.1 完全相同的零散度校准场证出 $\mathcal{C}_{3,3}$ 严格全局面积最小！）；紧接着利用上下解障碍法在全空间 $\mathbb{R}^8$ 上构造出满足反对称性 $u(y, x) = -u(x, y)$、零水平集 $\{u = 0\}$ 恰好是八维 Simons 锥 $\{|x| = |y|\}$、在无穷远按三次幂 $|x|^3$（由锥上径向 Jacobi 特征方程 $\beta^2 - 5\beta + 6 = 0$ 主导慢衰减根 $\beta_- = 2$ 精确锁定的渐近齐次阶 $\gamma = 1 + \beta_- = 3$，严格高于一次仿射平面！）弯曲生长的光滑极小图解 $u \in C^\infty(\mathbb{R}^8)$！若对 $n > 8$，只需令 $\tilde{u}(x_1, \dots, x_8, x_9, \dots, x_n) := u(x_1, \dots, x_8)$ 平凡柱向延拓，便得到一切更高维的反例。至此，广义 Bernstein 定理完整落槌：

**定理 22.2（全空间极小图 Bernstein–De Giorgi–Almgren–Simons 定理与 BDGG 八维反例）**
设 $u \in C^2(\mathbb{R}^n)$ 是定义在整个欧氏空间 $\mathbb{R}^n$ 上的极小曲面方程 $\operatorname{div}\left(\frac{\nabla u}{\sqrt{1+|\nabla u|^2}}\right) = 0$ 的解（不附加任何无穷远增长假设）：
1. **低维绝对平坦刚性（$1 \le n \le 7$）**：$u$ 必为仿射线性函数 $u(x) = \mathbf{a}\cdot x + b\ (\mathbf{a} \in \mathbb{R}^n, b \in \mathbb{R})$，其图像必为 $\mathbb{R}^{n+1}$ 中的平坦超平面。
2. **高维弯曲极小图涌现（$n \ge 8$）**：在每一个维数 $n \ge 8$ 上，均存在无穷多组非仿射的实解析全局光滑极小曲面方程解 $u \in C^\omega(\mathbb{R}^n)$（同时表明在面积极小化超曲面内部正则性理论中，余维一面积极小超曲面在 $n+1 \le 7$ 维空间必处处光滑，而在 $\mathbb{R}^8$ 及以上空间允许出现余维数为 $7$ 的孤立奇异集！）。

![图 22.4：八维 Simons 锥 $\{|x|=|y|\}$ 截面几何、Hardy 常数与曲率维度交越及 BDGG 极小叶状剖面](./img/fig_22_4.png)

*图 22.4：八维 Simons 锥的稳定性诞生机制与 Bombieri–De Giorgi–Giusti 反例构造。(a) 在 $\mathbb{R}^8 = \mathbb{R}^4 \times \mathbb{R}^4$ 径向象限 $(\rho_1, \rho_2)$ 中，光滑 $O(4)\times O(4)$ 极小叶状族 $\Sigma_c$ 渐近包夹对角线 Simons 锥 $\mathcal{C}_{3,3}$ 并校准其全局面积极小性；(b) 径向体积膨胀 Hardy 常数 $(2m-3)^2$ 与曲率失稳系数 $8(m-1)$ 在连续维数 $2m \approx 7.83$ 发生交越，使八维空间（$2m=8,\ 25 \ge 24$）首次涌现稳定奇异极小锥；(c) 八维非平凡全局极小图在二维主切片上的三次幂马鞍翘曲形态。*

---

## 22.3 流形间的弹性橡皮网：调和映照（Harmonic Maps）、液晶缺陷与靶空间曲率角色

### 物理现场：流形包裹橡皮网、向列相液晶指向矢与非线性 $\sigma$ 模型

在 `§22.1`–`§22.2` 中，极小曲面的非线性源于定义域上**诱导度量的重塑**，而目标高度轴 $\mathbb{R}$ 本身是平直无约束的。现在让我们翻转乾坤，进入现代几何分析的第二大核心疆域——**当物理场的值域（Target Space）不再是平坦向量空间 $\mathbb{R}^K$，而是被迫约束在一张弯曲紧致黎曼流形 $(N^k, h)$ 上时，Dirichlet 弹性势能极小化会诞生怎样的偏微分方程？**

这一数学结构绝非象牙塔里的臆造，而是横跨凝聚态物理、高能场论与微分几何的共同母语：
1. **向列相液晶（Nematic Liquid Crystals）与十字消光缺陷**：在你眼前的液晶显示屏（LCD）微米级像素盒 $\Omega \subset \mathbb{R}^3$ 内，成千上万根棒状有机分子虽然质心像液体一样无序流动，但分子长轴却倾向于彼此平行排列。在连续介质尺度下，局部平均分子取向由一个模长恒等于 $1$ 的单位矢量场 $\mathbf{n} : \Omega \to S^2 \subset \mathbb{R}^3$ 描述（*符号郑重声明*：遵照凝聚态物理国际惯例，本节与下节用黑体 $\mathbf{n}(x) \in S^2$ 专指液晶分子**指向矢场 Director Field**，而空间区域 $\partial\Omega$ 或子流形的单位外法向严格保持全书唯一记号 $\boldsymbol{\nu}$，切勿与指向矢 $\mathbf{n}$ 或空间维数 $n$ 混淆！）。在著名的 **Oseen–Frank 单常数近似**下，分子抵抗展曲（Splay, $\nabla\cdot\mathbf{n}$）、扭曲（Twist, $\mathbf{n}\cdot(\nabla\times\mathbf{n})$）与弯曲（Bend, $\mathbf{n}\times(\nabla\times\mathbf{n})$）的弹性自由能经零散度边界项重组后，分毫不差归结为**球面值映照的 Dirichlet 能量**：
   $$
   \mathcal{F}_{\mathrm{LC}}(\mathbf{n}) = \frac{K_{\mathrm{el}}}{2} \int_\Omega |\nabla\mathbf{n}(x)|^2\,dx, \qquad \text{约束：} |\mathbf{n}(x)| \equiv 1\ (\forall x \in \Omega).
   $$
   当用正交偏振显微镜观察液晶薄层时，常看到四叶黑十字交汇的绚丽斑纹（纹影织构 Schlieren Texture）——在十字中心，分子指向矢向四面八方辐射刺出，无法连续定义方向，那里正是球面拓扑阻碍孕育出的**液晶拓扑缺陷（Topological Defect）**！
2. **弯曲流形间的弹性橡皮网与粒子物理非线性 $\sigma$ 模型**：想象把一张二维环形橡皮膜 $M = \mathbb{T}^2$ 套在刚性圆环轮胎 $N = \mathbb{T}^2$ 上，或者把一张球形橡皮气球 $M = S^2$ 紧紧包裹在光滑刚性铁球 $N = S^2$ 表面任其自由滑移松弛。橡皮网内部的拉伸弹性势能同样由流形间映照 $u : (M, g) \to (N, h)$ 的一阶微分能量度量；而在量子场论与铁磁自旋链（Heisenberg 铁磁体连续极限）中，这正是支配介子手征动力学与二维瞬子（Instantons）的 **$O(K)$ 非线性 $\sigma$ 模型**。

---

### 受限切变分、第二基本形式二次梯度非线性与刺猬奇点

设 $(M^m, g)$ 与 $(N^k, h)$ 为两个光滑黎曼流形（为与液晶指向矢及靶维数区分，本节记定义域流形维数为 $m = \dim M$）。为了用最直观的欧氏微积分看清弯曲靶流形带来的几何约束力，我们调用微分几何里程碑式的 **Nash 等距嵌入定理**，将靶流形 $(N^k, h)$ 无扭曲地等距嵌入某个高维欧氏空间：$N^k \hookrightarrow \mathbb{R}^K$。如此一来，任意映照 $u : M \to N$ 都可看作满足逐点代数约束 $u(x) \in N\ (\forall x \in M)$ 的 $\mathbb{R}^K$ 值向量函数 $u = (u^1, \dots, u^K)^\top$，其 **Dirichlet 能量泛函**定义为：

$$
\mathcal{E}(u) := \frac{1}{2}\int_M |du|_{g,h}^2\,dV_g = \frac{1}{2}\int_M g^{\alpha\beta}(x)\,\langle \partial_\alpha u(x),\, \partial_\beta u(x)\rangle_{\mathbb{R}^K} \sqrt{|g(x)|}\,dx. \tag{22.14}
$$

在推导欧拉–拉格朗日方程时，**千万不能直接作线性加法扰动 $u + \varepsilon\Phi$**！因为哪怕紧支检验向量场 $\Phi \in C_c^\infty(M, \mathbb{R}^K)$ 再微小，一旦靶流形 $N$ 是弯曲的（如球面 $S^2$），直线段 $u(x) + \varepsilon\Phi(x)$ 就会立刻飞离球面进入外部空间 $\mathbb{R}^K \setminus N$！

正确的几何变分操作是利用 $N \subset \mathbb{R}^K$ 管状邻域 $U_\delta(N)$ 上的光滑**最近点正交投影映射** $\Pi_N : U_\delta(N) \to N$，将越界的线性扰动强行拉回靶流形上，构造合法单参数受限变分族：

$$
u_\varepsilon(x) := \Pi_N\big(u(x) + \varepsilon\Phi(x)\big) \in N, \qquad |\varepsilon| \ll 1.
$$

由于对任意点 $p \in N$，$\Pi_N|_N = \operatorname{id}_N$ 在切向保持不变而在法向 $(T_p N)^\perp$ 常值压缩，其微分 $d\Pi_N(p) : \mathbb{R}^K \to T_p N$ 恰好是向切空间 $T_p N$ 的**正交投影算子**！因此，在 $\varepsilon = 0$ 处的初始变分速度场为 $\left.\frac{d}{d\varepsilon}\right|_{\varepsilon=0} u_\varepsilon(x) = \Phi^\top(x) \in T_{u(x)} N$。对能量 (22.14) 求导并利用定义域 Laplace–Beltrami 算子 $\Delta_g u = \frac{1}{\sqrt{|g|}}\partial_\alpha(\sqrt{|g|}g^{\alpha\beta}\partial_\beta u)$ 分部积分：

$$
\left.\frac{d}{d\varepsilon}\right|_{\varepsilon=0} \mathcal{E}(u_\varepsilon) = \int_M g^{\alpha\beta} \langle \partial_\alpha u,\, \partial_\beta \Phi^\top \rangle_{\mathbb{R}^K}\,dV_g = -\int_M \langle \Delta_g u,\, \Phi^\top \rangle_{\mathbb{R}^K}\,dV_g = -\int_M \langle (\Delta_g u)^\top,\, \Phi \rangle_{\mathbb{R}^K}\,dV_g = 0.
$$

因为 $\Phi \in C_c^\infty(M, \mathbb{R}^K)$ 任意，临界条件精准翻译出一句纯粹的几何格言：**向量函数 $u$ 的环境拉普拉斯 $\Delta_g u$ 在每一点都必须完全垂直于靶流形切空间 $T_{u(x)} N$！**

物理上，$\Delta_g u(x)$ 代表周围橡皮网网格对节点 $u(x)$ 施加的净弹性恢复合力；刚性光滑曲面 $N$ 只能提供垂直于曲面的法向支撑反力，无法抵消任何切向滑移力，因此平衡态下切向净弹性张力 $\tau(u) := (\Delta_g u)^\top \in \Gamma(u^{-1}TN)$ 必须处处归零！更进一步，对切向量场 $\partial_\beta u \in T_u N$ 再求一次导数时，子流形 Gauss 公式将环境二阶导分解为内蕴协变导数与法向弯曲：$\partial_\alpha \partial_\beta u = (\partial_\alpha \partial_\beta u)^\top - A_{u(x)}(\partial_\alpha u, \partial_\beta u)$，其中对称双线性映射 $A_p(X, Y) := -(D_X Y)^\perp \in (T_p N)^\perp$ 正是靶流形 $N \subset \mathbb{R}^K$ 的（内向号差）**第二基本形式**。对指标 $\alpha, \beta$ 用 $g^{\alpha\beta}$ 缩并，由于 $(\Delta_g u)^\top = \tau(u) = \mathbf{0}$，剩余的法向分量必须由第二基本形式全盘接管！

**定义 22.2（流形间光滑映照的张力场与调和映照）**
设 $u \in C^2(M, N)$ 为黎曼流形 $(M^m, g)$ 到 $(N^k, h)$ 的光滑映照。称诱导向量丛截面 $\tau(u) := \operatorname{tr}_g(\nabla du) = (\Delta_g u)^\top \in \Gamma(u^{-1}TN)$ 为映照 $u$ 的**张力场（Tension Field）**。若 $\tau(u) \equiv \mathbf{0}$，则称 $u$ 为从 $(M, g)$ 到 $(N, h)$ 的**调和映照（Harmonic Map）**（当 $m=1$ 时，$\tau(\gamma) = \nabla_{\dot{\gamma}}\dot{\gamma} = 0$ 即为靶流形上的**常速测地线**；当 $N = \mathbb{R}$ 时即为经典调和函数 $\Delta_g u = 0$）。

**命题 22.4（调和映照的外蕴第二基本形式方程与球面液晶方程）**
1. **外蕴嵌入形式**：设 $(N^k, h) \hookrightarrow \mathbb{R}^K$ 为等距嵌入，$A_p(X, Y) = -(D_X Y)^\perp$ 为其第二基本形式。则 $u \in C^2(M, N)$ 为调和映照当且仅当满足半线性椭圆方程组：
   $$
   -\Delta_g u = A_{u(x)}(\nabla u, \nabla u) := g^{\alpha\beta}(x)\,A_{u(x)}\big(\partial_\alpha u(x),\, \partial_\beta u(x)\big). \tag{22.15}
   $$
2. **单位球面 / 向列相液晶方程**：当靶流形为单位球面 $N = S^{K-1} \subset \mathbb{R}^K$（特别地，$K=3$ 时对应液晶指向矢 $\mathbf{n} : M \to S^2$）时，因 $|\mathbf{n}|^2 = 1 \implies \mathbf{n}\cdot\partial_\alpha\mathbf{n} = 0 \implies \mathbf{n}\cdot\partial_\alpha\partial_\beta\mathbf{n} = -\partial_\alpha\mathbf{n}\cdot\partial_\beta\mathbf{n}$，第二基本形式化为 $A_{\mathbf{n}}(\nabla\mathbf{n}, \nabla\mathbf{n}) = |\nabla\mathbf{n}|_g^2\,\mathbf{n}$，调和映照方程精确化为：
   $$
   -\Delta_g \mathbf{n} = |\nabla\mathbf{n}|_g^2\,\mathbf{n}, \qquad |\mathbf{n}(x)| \equiv 1. \tag{22.16}
   $$
   （物理直观：右端系数 $\lambda(x) = |\nabla\mathbf{n}(x)|_g^2$ 恰好是维持球面模长约束 $|\mathbf{n}|^2 = 1$ 的逐点拉格朗日乘子——即曲面法向向心力 $|\dot{\gamma}|^2/R$ 的多维推广！）
3. **内蕴局部坐标形式**：在靶流形 $N$ 的局部坐标系 $(y^1, \dots, y^k)$ 下，记靶度量 Christoffel 符号为 $\Gamma_{ij}^\ell(y)$，则调和映照方程表现为内蕴联络二次梯度耦合组：
   $$
   \tau^\ell(u) = \Delta_g u^\ell + g^{\alpha\beta}(x)\,\Gamma_{ij}^\ell\big(u(x)\big)\,\partial_\alpha u^i\,\partial_\beta u^j = 0, \qquad 1 \le \ell \le k. \tag{22.17}
   $$

> **【分析洞察：临界二次梯度非线性 $|\nabla u|^2$ 与三维液晶刺猬奇点】**
> 请仔细审视方程 (22.15)–(22.17) 右端的非线性项 $A_u(\nabla u, \nabla u) \sim O(|\nabla u|^2)$！对于有限能量弱解 $u \in H^1(M, N)$，仅知 $|\nabla u| \in L^2(M)$，故右端项 $|\nabla u|^2 \in L^1(M)$ **仅仅是一阶可积的**！在第 13 章 §13.1–§13.2 的椭圆正则性阶梯中，$L^1$ 源项恰好落在 Calderón–Zygmund 理论崩溃的死角（无法推出 $u \in W^{2,1} \hookrightarrow W^{1, 2^*}$ 自举！）。
> 这绝非庸人自扰：考察三维单位球 $\Omega = B_1^3(0) \subset \mathbb{R}^3$ 到二维球面 $S^2$ 的**径向刺猬映射（Hedgehog Map）** $\mathbf{n}_*(x) := \frac{x}{|x|}$！直接求导得 $\partial_{x_i}\left(\frac{x_j}{|x|}\right) = \frac{\delta_{ij}}{|x|} - \frac{x_i x_j}{|x|^3}$，平方求和得 $|\nabla\mathbf{n}_*(x)|^2 = \frac{2}{|x|^2}$！在三维球体积元 $4\pi r^2\,dr$ 下，其总 Dirichlet 能量为 $\mathcal{E}(\mathbf{n}_*) = \frac{1}{2}\int_0^1 \frac{2}{r^2}\cdot 4\pi r^2\,dr = 4\pi < \infty$，故 $\mathbf{n}_* \in H^1(B_1^3, S^2)$！再算拉普拉斯：$-\Delta\left(\frac{x}{|x|}\right) = \frac{2}{|x|^2}\frac{x}{|x|} = |\nabla\mathbf{n}_*|^2 \mathbf{n}_*$，在分布意义下**分毫不差满足液晶调和映照方程 (22.16)**（事实上 Brezis–Coron–Lieb 1986 严格证明它在固定边值 $\mathbf{n}|_{\partial B_1} = x$ 下是全局能量绝对最小解）！由于边界拓扑度 $\deg(\mathbf{n}|_{\partial B_1}) = 1 \ne 0$，根据代数拓扑 $\pi_2(S^2) = \mathbb{Z}$，球面内部根本不可能无奇点收缩为一点，液晶分子被迫在球心 $x = 0$ 炸开一颗稳定的点状刺猬缺陷（呼应第 13 章 §13.5 的高维方程组奇异反例）！

---

### Eells–Sampson（1964）热流革命与靶空间截面曲率的生死裁决

既然直接变分极小化在流形间映照问题中危机四伏（当 $\dim M \ge 2$ 时，$H^1(M, N)$ 不连续嵌入 $C^0(M, N)$，极小化序列随时可能撕裂跳出原先指定的拓扑同伦类 $[u_0]$！），我们怎样才能回答微分几何的基本大问题：**给定紧致黎曼流形间的任意连续映射 $u_0 : (M^m, g) \to (N^k, h)$，能否通过连续形变（保持在同一个同伦类中！）将其熨平为一张光滑调和映照？**

1964 年，James Eells 与 Joseph Sampson 发表了一篇改写现代几何学历史进程的奠基论文：他们摒弃静态极小化，转而让初始橡皮网 $u_0$ 沿着能量泛函在无穷维流形上的最速下降负梯度方向随时间动态松弛——由此创立了数学史上第一个真正意义上的**非线性几何热流（Harmonic Map Heat Flow）**：

$$
\partial_t u = \tau(u) \iff \partial_t u - \Delta_g u = A_{u(x,t)}(\nabla u, \nabla u), \qquad u(\cdot, 0) = u_0. \tag{22.18}
$$

沿光滑热流轨道，总能量以张力场的 $L^2$ 范数单调耗散：

$$
\frac{d}{dt}\mathcal{E}\big(u(\cdot, t)\big) = -\int_M |\tau(u)|_h^2\,dV_g = -\int_M |\partial_t u|_h^2\,dV_g \le 0.
$$

只要热流不在有限或无限时间内发生梯度爆炸（$|\nabla u|_{L^\infty} \to \infty$），连续的时间演化 $t \mapsto u(\cdot, t)$ 就天然是一条**同伦路径（Homotopy）**，当 $t \to +\infty$ 时 $\tau(u) \to 0$ 必然将初值平滑护送到同伦类内的调和映照！那么，究竟什么几何量主宰着梯度 $|\nabla u|$ 会被热扩散抚平，还是会被二次非线性项 $A_u(\nabla u, \nabla u)$ 推向有限时间爆破？Eells 与 Sampson 给出了震撼人心的终极答案——**靶流形 $(N, h)$ 的截面曲率符号决定一切！**

**定理 22.3（Eells–Sampson 非正曲率靶流形调和映照热流全局收敛定理，1964）**
设 $(M^m, g)$ 与 $(N^k, h)$ 为任意维数的紧致无边光滑黎曼流形。假设**靶流形 $(N, h)$ 的截面曲率处处非正**（$K_N(\sigma) \le 0$，例如平坦环面 $\mathbb{T}^k$、双曲流形 $\mathbb{H}^k/\Gamma$ 或一般负曲率黎曼曲面；对定义域 $(M^m, g)$ 的曲率**不做任何符号限制**！）。则对任意光滑初值 $u_0 \in C^\infty(M, N)$：
1. 调和映照热流 (22.18) 存在唯一的全局光滑解 $u \in C^\infty(M \times [0, +\infty), N)$；
2. 当 $t \to +\infty$ 时，$u(\cdot, t)$ 子列（在实解析度量或负曲率非退化条件下为整条时间轨道）在 $C^\infty(M, N)$ 拓扑下光滑收敛到一张**与 $u_0$ 同伦的光滑调和映照** $u_\infty : M \to N$！

**【证明几何策略 / 测地散开阻尼与 Bochner 曲率交换直觉】**
为什么定义域 $M$ 的曲率正负无关紧要，唯独靶流形 $N$ 的曲率 $K_N \le 0$ 能够一举镇压二次梯度非线性 $A_u(\nabla u, \nabla u)$？
- **物理橡皮网图像**：想象在靶流形 $N$ 上有两条相邻的弹性橡皮丝。当靶流形具有**非正截面曲率 $K_N \le 0$**（如马鞍形的双曲空间或平坦环面）时，根据 Jacobi 场比较定理，靶空间中的测地线彼此**向外指数发散（Geodesic Divergence）**！你越想把橡皮网的一块区域向同一个点挤压集中（制造高梯度爆破尖峰），马鞍形的靶几何反而把相邻网格往外撑开松弛；反之，如果靶流形是**正曲率球面 $S^2$（$K_N > 0$）**，包在铁球赤道外的橡皮膜只需稍微滑过赤道，球面收缩的测地线就会像雪崩一样帮助橡皮膜向南极飞速滑脱坍缩，瞬间引爆梯度！
- **分析上的 Bochner 奇迹**：要锁住全局光滑性，关键在于控制局部能量密度 $e(u) := \frac{1}{2}|\nabla u|_{g,h}^2$ 的时空极大值。对 $e(u)$ 作用线性热算子 $(\partial_t - \Delta_g)$，交换二阶协变导数时，定义域曲率只产生温和的**线性项** $-\operatorname{Ric}_M(\nabla u, \nabla u) \le C_M e(u)$，而靶流形曲率则精准化身为一个**四次非线性项** $+\langle R^N(\partial_\alpha u, \partial_\beta u)\partial_\beta u, \partial_\alpha u\rangle_h$！当 $K_N \le 0$ 时，这个最危险的四次非线性项符号**恒非正（$\le 0$）**，不但不捣乱，反而充当抑制高梯度的阻尼器！

**证明（Bochner 能量密度估计与全局收敛核心步骤）**
**第一步：局部短时存在性**。在紧致流形 $M$ 上，方程组 $\partial_t u - \Delta_g u = A_u(\nabla u, \nabla u)$ 的二阶主部是解耦的对角强抛物算子 $\partial_t - \Delta_g$。利用第 6 章 §6.2（热核磨光半群）与 Duhamel 积分不动点压缩映射，对任意 $u_0 \in C^\infty(M, N)$ 存在极大存活时间 $T_{\max} \in (0, +\infty]$ 使光滑解在 $M \times [0, T_{\max})$ 上唯一存在（且因初值在 $N$ 上、速度场 $\tau(u) \in T_u N$ 相切于子流形，解永恒留在 $N$ 上），并且若 $T_{\max} < \infty$ 必有 $\limsup_{t\uparrow T_{\max}} \|e(u)(\cdot, t)\|_{L^\infty(M)} = +\infty$。

**第二步：Bochner–Weitzenböck 抛物演化恒等式**。在定义域局部标准正交标架 $\{e_1, \dots, e_m\}$ 下，$e(u) = \frac{1}{2}\sum_{\alpha=1}^m \langle du(e_\alpha), du(e_\alpha)\rangle_h$。利用拉回联络相容性与挠率无自由性 $\nabla^{\text{pull}}_{e_\alpha}(du(e_\beta)) = \nabla^{\text{pull}}_{e_\beta}(du(e_\alpha)) + du([e_\alpha, e_\beta])$，计算 $\partial_t e(u) = \sum_\alpha \langle \nabla^{\text{pull}}_{e_\alpha} \tau(u),\, du(e_\alpha)\rangle_h$ 与 $\Delta_g e(u)$ 之差。二次交换协变导数同时唤醒定义域 Ricci 张量 $\operatorname{Ric}_M$ 与靶流形黎曼曲率张量 $R^N$，给出几何流分析最核心的 **Eells–Sampson–Bochner 公式**：

$$
\begin{aligned}
(\partial_t - \Delta_g) e(u) &= -|\nabla du|_{g,h}^2 - \sum_{\alpha=1}^m \big\langle du\big(\operatorname{Ric}_M(e_\alpha)\big),\, du(e_\alpha)\big\rangle_h \\
&\quad + \sum_{\alpha,\beta=1}^m \big\langle R^N\big(du(e_\alpha),\, du(e_\beta)\big)du(e_\beta),\, du(e_\alpha)\big\rangle_h! \tag{22.19}
\end{aligned}
$$

（*注：读者可在 $M = \mathbb{R}^m,\ N = S^2$ 上三行口算核验此式符号：由 $\partial_t\mathbf{n} - \Delta\mathbf{n} = |\nabla\mathbf{n}|^2\mathbf{n}$ 直接求导得 $(\partial_t - \Delta)(\frac{1}{2}|\nabla\mathbf{n}|^2) = -|D^2\mathbf{n}|^2 + |\nabla\mathbf{n}|^4 = -|\nabla d\mathbf{n}|^2 + \sum_{\alpha,\beta}|\partial_\alpha\mathbf{n}\wedge\partial_\beta\mathbf{n}|^2$，在单位正曲率 $K_{S^2} = +1$ 下曲率项恰为正号 $+|\partial_\alpha\mathbf{n}\wedge\partial_\beta\mathbf{n}|^2 > 0$！*）

现在见证截面曲率假设 $K_N \le 0$ 的雷霆威力：根据截面曲率定义，对每对切向量 $X = du(e_\alpha),\, Y = du(e_\beta) \in T_{u(x)}N$，有 $\langle R^N(X, Y)Y, X\rangle_h = K_N(X \wedge Y)\,|X \wedge Y|_h^2 \le 0$！同时在紧流形 $M$ 上，Ricci 曲率有下界 $\operatorname{Ric}_M \ge -C_0 g\ (C_0 \ge 0)$，丢弃负定二阶项 $-|\nabla du|^2 \le 0$ 与非正靶曲率项，庞大的非线性耦合组瞬间塌缩为一条**标量线性差分不等式**：

$$
(\partial_t - \Delta_g) e(u) \le 2 C_0\,e(u) \qquad \text{on } M \times [0, T_{\max})!
$$

**第三步：一致梯度界与无穷时间收敛**。仅仅依靠 $(\partial_t - \Delta_g)e \le 2C_0 e$，极值原理已给出指数增长界 $e(u)(x,t) \le e^{2C_0 t}\|e(u_0)\|_{L^\infty}$，从而彻底排除了任何有限时间爆破（故 **$T_{\max} = +\infty$**！）。为进一步证明当 $t \to +\infty$ 时梯度也不会缓慢发散，在任意时间窗口 $[t_0 - 1, t_0]\ (t_0 \ge 1)$ 上对线性上解不等式应用抛物 Moser 均值不等式（第 13 章 §13.4 抛物版），立知逐点最大值受时空 $L^1$ 积分（即单调递减的总初始能量 $\mathcal{E}(u_0)$！）一致控制：

$$
\sup_{x \in M} e(u)(x, t_0) \le C(M, g) \int_{t_0 - 1}^{t_0} \int_M e(u)(x, t)\,dV_g\,dt \le C(M, g)\,\mathcal{E}(u_0) < \infty, \quad \forall t_0 \ge 1!
$$

一旦一阶梯度 $|\nabla u|_{L^\infty(M \times [0,\infty))} \le C$ 全局一致有界，抛物 Schauder 阶梯自举立即保证任意高阶导数 $\|\nabla^k u\|_{L^\infty(M \times [1,\infty))} \le C_k$ 一致有界！由能量耗散积分 $\int_0^\infty \int_M |\tau(u)|^2\,dV_g\,dt = \mathcal{E}(u_0) - \lim_{t\to\infty}\mathcal{E}(u(t)) \le \mathcal{E}(u_0) < \infty$，必存在时间序列 $t_j \to +\infty$ 使 $\|\tau(u(\cdot, t_j))\|_{L^2(M)} \to 0$。结合 Arzelà–Ascoli 紧性（注意靶流形 $N$ 紧致排除了像点漂移逃逸无穷远的可能！），子列 $u(\cdot, t_j)$ 在 $C^\infty(M, N)$ 中光滑收敛于满足 $\tau(u_\infty) = \mathbf{0}$ 且与 $u_0$ 同伦的调和映照 $u_\infty$（若进而在实解析流形上结合 Łojasiewicz–Simon 梯度不等式，则无需选子列，整条热流轨道唯一收敛）。 $\blacksquare$

![图 22.5：流形间调和映照靶曲率二分法（$K_N \le 0$ 散开磨光 vs $K_N > 0$ 滑脱集中）与液晶拓扑缺陷构型](./img/fig_22_5.png)

*图 22.5：流形间调和映照热流的靶曲率生死二分法与向列相液晶拓扑缺陷。(a) 当靶流形截面曲率 $K_N \le 0$ 时，测地散开效应压制二次梯度非线性，热流将扭曲初值 $u_0$ 平滑松弛为同伦调和映照 $u_\infty$；(b) 当靶流形为正曲率球面 $S^2$ 时，测地汇聚诱发网格滑脱与南极局部能量冲顶（$+R^N \sim +|\nabla u|^4 > 0$）；(c) 二维液晶正交偏振十字消光纹影（Schlieren 织构）与 $+1$ 缺陷周围分子指向矢 $\mathbf{n}(x)$ 绕排；(d) 三维单位球 $B_1^3$ 内满足 $-\Delta\mathbf{n} = |\nabla\mathbf{n}|^2\mathbf{n}$ 的有限能量刺猬点缺陷 $\mathbf{n}_*(x) = x/|x|$（总能量 $\mathcal{E}(\mathbf{n}_*) = 4\pi$）。*

---

## 22.4 当靶空间正弯曲且定义域为二维时：共形不变性与 Sacks–Uhlenbeck 气泡剥离

### 二维共形尺度不变性与最小拓扑量子能量 $4\pi$

定理 22.3 留下的最大悬念不言而喻：**当靶流形不再具有非正曲率，而是像二维单位球面 $N = S^2$（正截面曲率 $K_{S^2} = +1 > 0$！）那样正向弯曲时，会发生什么？** 例如，我们能否像单值化定理那样，在正曲率流形 $N$ 中找到代表二阶同伦群 $\pi_2(N)$ 拓扑生成元的**极小能量球面（调和球面 $S^2 \to N$）**？

在进入分析之前，让我们先转动第 1 章 §1.5 与第 11 章 §11.2 的**标度变换罗盘（Scaling Compass）**！在 $m$ 维欧氏球 $B_R(x_0) \subset \mathbb{R}^m$ 上，对任意流形值映照 $u : B_{\lambda R}(x_0) \to N$ 实施空间放大/缩小重标度 $u_\lambda(x) := u(x_0 + \lambda x)$（当 $\lambda \ll 1$ 时相当于用显微镜观察 $x_0$ 附近的细微结构；反过来 $v_\lambda(x) = v(x/\lambda)$ 在 $\lambda \downarrow 0$ 时则是将整幅图案压缩进原点针尖！）。换元 $y = x_0 + \lambda x$ 计算 Dirichlet 能量的标度幂律：

$$
\mathcal{E}(u_\lambda; B_R(0)) = \frac{1}{2}\int_{B_R(0)} \lambda^2 |\nabla u(x_0 + \lambda x)|^2\,dx = \lambda^{2 - m} \cdot \frac{1}{2}\int_{B_{\lambda R}(x_0)} |\nabla u(y)|^2\,dy! \tag{22.20}
$$

观察指数 $2 - m$ 在不同定义域维数 $m$ 下的截然命运：
- **一维次临界（$m = 1$，闭测地线问题）**：指数 $2 - 1 = +1 > 0$！将能量有限轨道放大观察，无穷小区间上的能量按 $\lambda^1 \to 0$ 迅速消失；Sobolev 嵌入 $H^1(S^1, N) \hookrightarrow C^{0, 1/2}(S^1, N)$ 死死锁住连续性与同伦类，绝无任何点爆破可能！
- **二维精确临界（$m = 2$，黎曼曲面调和映照）**：指数 $2 - 2 = \mathbf{0}$！**能量对尺度伸缩完全免疫！** 更深刻的是，对于任意二维黎曼曲面 $(\Sigma^2, g)$，若将度量作任意局部共形缩放 $\tilde{g} = e^{2w(x)} g$，逆度量因子 $\tilde{g}^{\alpha\beta} = e^{-2w} g^{\alpha\beta}$ 与二维面积元因子 $\sqrt{|\tilde{g}|} = e^{2w}\sqrt{|g|}$ **分毫不差地正反相消**：
  $$
  \mathcal{E}(u; \Sigma^2, e^{2w}g) = \frac{1}{2}\int_{\Sigma^2} e^{-2w} g^{\alpha\beta}\langle \partial_\alpha u, \partial_\beta u\rangle_h \,e^{2w}\sqrt{|g|}\,dx = \mathcal{E}(u; \Sigma^2, g)!
  $$
  因此，二维 Dirichlet 能量泛函是纯粹的**共形几何不变量（Conformal Invariant）**！

正如我们在第 11 章 §11.4（Rellich–Kondrachov 紧性与临界气泡集中）中埋下的伏笔：**共形不变性是一柄锋利无比的双刃剑**——它既赋予二维调和映照与复分析全纯映射深邃的联姻，又催生了一个无穷维的**非紧共形缩放轨道群**，使得有限份能量可以在不消耗一丝一毫额外能量的前提下，收缩坍缩进一个无穷小的几何单点！

让我们在最具物理代表性的二维球面目标 $\mathbf{n} : \mathbb{R}^2 \cup \{\infty\} \cong S^2 \to S^2$（二维平面铁磁斯格明子 Skyrmion / 粒子物理 Belavin–Polyakov 1975 瞬子模型）上，亲手把这个“浓缩气泡”捉拿归案！对于无穷远趋于常值（从而通过球极投影紧化为光滑映射 $S^2 \to S^2$）的有限能量场 $\mathbf{n} : \mathbb{R}^2 \to S^2$，其包裹靶球面的整数绕数由 **Brouwer 拓扑度（Topological Degree）**积分精确计量（注意单位球面面积 $|S^2| = 4\pi$）：

$$
\deg(\mathbf{n}) = \frac{1}{4\pi}\int_{\mathbb{R}^2} \mathbf{n}^*(d\sigma_{S^2}) = \frac{1}{4\pi}\int_{\mathbb{R}^2} \mathbf{n} \cdot (\partial_{x_1}\mathbf{n} \times \partial_{x_2}\mathbf{n})\,dx_1\,dx_2 \in \mathbb{Z}. \tag{22.21}
$$

苏联物理学家 Bogomolny 发现了一个神来之笔的平方配方：因为 $\mathbf{n}$ 为单位向量，$\partial_{x_2}\mathbf{n} \perp \mathbf{n}$，叉积旋转 $90^\circ$ 不改变模长 $|\mathbf{n} \times \partial_{x_2}\mathbf{n}| = |\partial_{x_2}\mathbf{n}|$。展开非负平方模：

$$
0 \le \frac{1}{2}\left|\partial_{x_1}\mathbf{n} \mp \mathbf{n} \times \partial_{x_2}\mathbf{n}\right|^2 = \frac{1}{2}\left(|\partial_{x_1}\mathbf{n}|^2 + |\partial_{x_2}\mathbf{n}|^2\right) \mp \mathbf{n} \cdot (\partial_{x_1}\mathbf{n} \times \partial_{x_2}\mathbf{n})!
$$

在全平面 $\mathbb{R}^2$ 上积分，一秒钟之内同时斩获拓扑能量下界与精确极小解方程：

**命题 22.5（二维球面调和映照的 Bogomolny 拓扑下界与全纯有理分类）**
任何具有有限能量的光滑映照 $\mathbf{n} : S^2 \to S^2$（等价于 $\mathbb{R}^2$ 上满足 $\int_{\mathbb{R}^2}|\nabla\mathbf{n}|^2\,dx < \infty$ 的光滑映照），其 Dirichlet 能量必受拓扑度整数倍的量子化下界约束：

$$
\mathcal{E}(\mathbf{n}) = \frac{1}{2}\int_{\mathbb{R}^2} |\nabla\mathbf{n}|^2\,dx \ge 4\pi\,|\deg(\mathbf{n})|! \tag{22.22}
$$

特别地，**一切非平凡非常值调和球面 $\omega : S^2 \to S^2$ 的能量必为 $4\pi$ 的正整数倍（最小非平凡量子化能量恒为 $\mathcal{E}_{\min} = 4\pi$！）**，且全部调和映照 $S^2 \to S^2$ 均达到 (22.22) 等号：经过从北极出发的球极立体投影 $w = \frac{n_1 + i n_2}{1 - n_3} : S^2 \setminus \{(0,0,1)\} \to \mathbb{C}$，它们与复平面 $z = x_1 + i x_2$ 上的**全纯或反全纯有理分式映射** $w(z) = \frac{P(z)}{Q(z)}$（或 $w(\bar{z}) = \frac{P(\bar{z})}{Q(\bar{z})}$，拓扑度为 $\pm \max(\deg P, \deg Q)$）一一对应！

*说明*：(22.22) 取等号当且仅当一阶自对偶/反自对偶瞬子方程 $\partial_{x_1}\mathbf{n} = \pm \mathbf{n}\times\partial_{x_2}\mathbf{n}$ 成立，在球极复坐标 $w$ 下该方程正是经典的 Cauchy–Riemann 方程 $\partial_{\bar{z}} w = 0$（或 $\partial_z w = 0$）！更令人称奇的是（Wood / Lemaire 定理）：在 $S^2 \to S^2$ 上根本不存在其他非全纯/非反全纯的鞍点调和映照！因为对任意调和映照 $u : \Sigma^2 \to N$ 构造复二次微分（**Hopf 微分**）$\Phi(z)\,dz^2 := \big(|\partial_{x_1} u|_h^2 - |\partial_{x_2} u|_h^2 - 2i\langle\partial_{x_1} u, \partial_{x_2} u\rangle_h\big)\,dz^2$，调和映照方程自动保证 $\partial_{\bar{z}}\Phi = 0$（$\Phi(z)\,dz^2$ 是黎曼曲面上的全纯二次微分！）；但根据黎曼–罗赫定理，零亏格球面 $S^2$ 上**不存在任何非零全纯二次微分**，迫使 $\Phi(z) \equiv 0$，即任何调和球面 $S^2 \to N$ 都**自动是弱共形的（Weakly Conformal：$|\partial_{x_1} u| = |\partial_{x_2} u|$ 且 $\partial_{x_1} u \perp \partial_{x_2} u$）**，在 $N = S^2$ 上这直接迫使其全纯或反全纯！

取最简单的一次线性全纯映射 $w(z) = \frac{z - z_0}{\lambda}\ (\lambda > 0,\ z_0 = (x_{0,1}, x_{0,2}) \in \mathbb{R}^2)$ 并逆投影回 $S^2$，便得到几何分析中无处不在的**标准单气泡（1-Bubble / 1-Instanton）显式共形族**：

$$
\mathbf{n}_{\lambda, x_0}(x) = \left(\frac{2\lambda(x_1 - x_{0,1})}{\lambda^2 + |x - x_0|^2},\ \frac{2\lambda(x_2 - x_{0,2})}{\lambda^2 + |x - x_0|^2},\ \frac{|x - x_0|^2 - \lambda^2}{|x - x_0|^2 + \lambda^2}\right) \in S^2. \tag{22.23}
$$

让我们凝视当尺度参数 $\lambda \downarrow 0$ 时发生的奇异幕景：
1. 对任何异于中心 $x_0$ 的固定点 $x \ne x_0$，令 $\lambda \to 0^+$，分式极限恒为北极常值向量 $\lim_{\lambda\downarrow 0} \mathbf{n}_{\lambda, x_0}(x) = (0, 0, 1) =: \mathbf{n}_\infty$！常值映射的能量是 $\mathcal{E}(\mathbf{n}_\infty) = 0$，拓扑度也是 $\deg(\mathbf{n}_\infty) = 0$！
2. 然而对每一个有限的 $\lambda > 0$，直接计算梯度模方得 $|\nabla\mathbf{n}_{\lambda, x_0}(x)|^2 = \frac{8\lambda^2}{(\lambda^2 + |x - x_0|^2)^2}$，积分恒有 $\mathcal{E}(\mathbf{n}_{\lambda, x_0}) \equiv \mathbf{4\pi}$ 且 $\deg(\mathbf{n}_{\lambda, x_0}) \equiv \mathbf{+1}$！
3. 消失的那 $4\pi$ 能量和 $+1$ 拓扑度去了哪里？看中心点 $x = x_0$：此处映射死死钉在南极 $\mathbf{n}_{\lambda, x_0}(x_0) = (0, 0, -1)$，梯度峰值 $|\nabla\mathbf{n}_{\lambda, x_0}(x_0)| = \frac{2\sqrt{2}}{\lambda} \to +\infty$，能量密度测度在弱星拓扑下精准坍缩为一个带 $4\pi$ 权重的 Dirac $\delta$ 尖峰：$\frac{1}{2}|\nabla\mathbf{n}_{\lambda, x_0}(x)|^2\,dx \rightharpoonup^* 4\pi\,\delta_{x_0}$！

直观上，这就像一张包裹在靶铁球外面的二维橡皮膜，在 $x_0$ 以外绝大部分区域全部收缩聚拢到了铁球北极一点，唯独把 $x_0$ 周围半径 $O(\lambda)$ 的一小块橡皮吹成了一颗完整包裹靶铁球一整圈的**微型肥皂气泡**，随着 $\lambda \downarrow 0$，气泡颈部在北极“啪”地捏断脱落（**Bubbling 气泡剥离**）！

---

### Sacks–Uhlenbeck $\alpha$-摄动法、$\varepsilon$-正则性与气泡树能量量子化定理

1981 年，Jonathan Sacks 与凯伦·乌伦贝克（Karen Uhlenbeck，2019 年首位女性阿贝尔奖得主）发表了现代几何分析的里程碑巨作：他们没有被二维共形紧性破缺吓倒，反而顺水推舟，将“紧性究竟如何失效”彻底解剖成了一套精确的代数与几何分解定律！

为了先造出近似解，Sacks 与 Uhlenbeck 巧妙地给二维 Dirichlet 泛函戴上一顶超临界的指数帽子，引入 **$\alpha$-扰动能量泛函**（$\alpha > 1$）：

$$
\mathcal{E}_\alpha(u) := \frac{1}{2}\int_{\Sigma^2} \left(1 + |\nabla u|_g^2\right)^\alpha dA_g, \qquad \alpha > 1.
$$

这一微小指数偏移 $\alpha > 1$ 立下奇功：因为 $2\alpha > 2 = \dim\Sigma^2$，根据第 11 章 §11.2（Morrey 超维数嵌入），能量空间 $W^{1, 2\alpha}(\Sigma^2, N) \Subset C^{0, 1 - 1/\alpha}(\Sigma^2, N)$ **紧嵌入 Hölder 连续空间**！共形缩放不变性被蓄意打破（把半径 $\lambda$ 气泡代入会付出 $\lambda^{2 - 2\alpha} \to +\infty$ 的高昂能量惩罚，气泡无法在 $\alpha > 1$ 时坍缩！），无穷维流形上的 Palais–Smale 紧性完美复活，因此在任意同伦类中都能找到光滑临界点 $u_\alpha \in C^\infty(\Sigma^2, N)$！

接下来的决战，便是令扰动指数回归真实物理世界 $\alpha \downarrow 1$（或者更一般地，考察一列能量有界的精确调和映照 $\{u_k\}$，乃至二维调和映照热流逼近爆破时刻的切片序列），追踪 $u_\alpha$ 如何收敛或爆破！支撑整个极限解剖的基石，是如下惊人的局部阈值定理：

**引理 22.2（二维调和映照的小能量 $\varepsilon$-正则性引理，$\varepsilon$-Regularity）**
设 $(N^k, h) \hookrightarrow \mathbb{R}^K$ 为紧致光滑黎曼流形。存在仅依赖于靶流形 $(N, h)$ 外蕴几何的**普适正常数 $\varepsilon_0 = \varepsilon_0(N) > 0$**，使得对二维圆盘 $B_r(x_0) \subset \mathbb{R}^2$ 上的任意光滑（或按照 Hélein 定理，甚至任意 $H^1$ 弱）调和映照 $u : B_r(x_0) \to N$，只要该圆盘内的局部能量低于阈值：

$$
\mathcal{E}\big(u; B_r(x_0)\big) = \frac{1}{2}\int_{B_r(x_0)} |\nabla u|^2\,dx < \varepsilon_0,
$$

则梯度在内半盘上绝不可能爆破，且满足尺度不变的逐点先验估计：

$$
\sup_{x \in B_{r/2}(x_0)} |\nabla u(x)| \le \frac{C}{r}\sqrt{\mathcal{E}\big(u; B_r(x_0)\big)}!
$$

**【几何与分析策略点睛：无中生有的正交散度结构与活动标架】**
为什么临界二次非线性 $-\Delta u = A_u(\nabla u, \nabla u)$ 只要局部 $H^1$ 能量够小就能锁死 $L^\infty$ 梯度？在光滑解情形（Sacks–Uhlenbeck 原始路线），结合 Bochner 不等式 $(\Delta - 0) e(u) \ge -C_N e(u)^2$（即 $-\Delta e \le C_N e^2$！）：在二维中，$\int_{B_r} e(u)\,dx < \varepsilon_0$ 意味着方程 $-\Delta e \le (C_N e)\,e$ 中的位势系数 $V = C_N e$ 在临界空间 $L^1(B_r)$ 中范数极小，通过精巧选择使 $\rho^2 \sup_{B_{r-\rho}} e(u)$ 达到最大值的内点进行缩放反证（若最大梯度冲向无穷，用共形放大镜吹胀即得 $\mathbb{R}^2$ 上能量 $\le \varepsilon_0$ 但 $|\nabla\tilde{u}(0)| = 1$ 的非常值有限能量调和球面；然而任何非常值调和球面 $S^2 \to N$ 的能量都有严格正下界 $\ge \varepsilon_{\mathrm{sphere}}(N) > 0$，例如 $N = S^2$ 时必 $\ge 4\pi$，只要取 $\varepsilon_0 < \varepsilon_{\mathrm{sphere}}(N)$ 立即导出矛盾！）。
更进一步，1990 年代初 Frédéric Hélein 彻底攻克了一般**二维弱调和映照 $u \in H^1(\Sigma^2, N)$ 处处光滑无奇点**的旷世难题（注意对比三维 $H^1(B^3, S^2)$ 存在刺猬奇点 $x/|x|$！）：例如在球面 $N = S^2$ 上，旋转对称性生成守恒诺特流 $\mathbf{J}_\alpha := \mathbf{n}\times\partial_\alpha\mathbf{n}$，满足严格零散度律 $\sum_{\alpha=1}^2 \partial_\alpha(\mathbf{n}\times\partial_\alpha\mathbf{n}) = \mathbf{n}\times\Delta\mathbf{n} = \mathbf{0}$！在二维圆盘上，零散度场必可表为某个辅助势 $\mathbf{B} \in H^1$ 的旋转梯度 $(\mathbf{J}_1, \mathbf{J}_2) = (-\partial_{x_2}\mathbf{B}, \partial_{x_1}\mathbf{B})$；再由双重叉积恒等式 $|\nabla\mathbf{n}|^2\mathbf{n} = \sum_{\alpha=1}^2 \partial_\alpha\mathbf{n}\times(\mathbf{n}\times\partial_\alpha\mathbf{n})$，粗糙的 $L^1$ 右端项瞬间化为两个 $H^1$ 场的**二维雅可比行列式** $-\Delta\mathbf{n} = \partial_{x_2}\mathbf{n}\times\partial_{x_1}\mathbf{B} - \partial_{x_1}\mathbf{n}\times\partial_{x_2}\mathbf{B}$！借助 Wente 补偿紧性引理（二维雅可比行列式落入 Hardy 空间 $\mathcal{H}^1$，其泊松逆直接跃升入连续空间 $C^0 \cap H^1$！），奇点被当场抹平；对于一般紧靶流形 $N$，Hélein 构造库仑规范正交**活动标架（Moving Frames）**完美复现了同样的雅可比隐藏抵消结构！

有了引理 22.2 这把锋利的手术刀，一列总能量一致有界 $\mathcal{E}(u_k; \Sigma^2) \le \Lambda < \infty$ 的调和映照序列 $\{u_k\}$ 的命运便如水晶般清澈：
- 任何在任意小圆盘内能量始终压在 $\varepsilon_0$ 以下的点都是好点，在那里一致梯度界保证子列 $C^\infty$ 光滑收敛；
- 能量集中发生爆破的坏点（满足 $\liminf_{k\to\infty}\mathcal{E}(u_k; B_r(p)) \ge \varepsilon_0,\ \forall r>0$）最多能有几个？由于互不相交的小圆盘能量之和不超过总能量 $\Lambda$，**爆破浓缩点最多只能有有限多个**：$\ell \le \lfloor \Lambda / \varepsilon_0 \rfloor < \infty$！
- 对准某个孤立爆破点 $p_1$，在局部寻找梯度最高峰 $x_k \to p_1$，记无穷小特征宽度 $r_k := |\nabla u_k(x_k)|^{-1} \to 0^+$，架起**共形吹胀显微镜** $\tilde{u}_k(y) := u_k(x_k + r_k y)$！由于共形尺度不变性，$\tilde{u}_k$ 在越来越大的圆盘 $B_{R/r_k}(0) \to \mathbb{R}^2$ 上满足调和映照方程、原点梯度归一化为 $|\nabla\tilde{u}_k(0)| = 1$ 且总能量 $\le \Lambda$。若没有次级气泡嵌套，它直接光滑收敛到 $\mathbb{R}^2$ 上的非常值有限能量调和映照，由 Sacks–Uhlenbeck **孤立点奇点可去定理**（利用 Hopf 全纯微分归零将无穷远点光滑补齐），该极限自动延拓为一张非平凡调和球面（第一层气泡）$\omega_1 : S^2 \to N$！若在吹胀气泡上继续涌现更微观尺度的次级浓缩点，只需沿多尺度放大链递归剥离，直至摘尽所有气泡（构成一棵精美的**气泡树 Bubble Tree**），而且由 Parker–Qing–Tian 等人的精细椭圆环带（Neck Analysis）渐近分析，连接母曲面与子气泡的细长颈部不滞留任何残余能量！

**定理 22.4（Sacks–Uhlenbeck–Struwe–Parker 气泡树分解与能量量子化定理）**
设 $(\Sigma^2, g)$ 为紧致无边光滑黎曼曲面，$(N^k, h)$ 为紧致光滑黎曼流形，$\{u_k\} \subset C^\infty(\Sigma^2, N)$ 为一列满足总能量一致有界 $\sup_k \mathcal{E}(u_k) \le \Lambda < \infty$ 的调和映照序列。则经过选取子列，存在：
1. 有限个能量集中点集 $\mathcal{S} = \{p_1, \dots, p_\ell\} \subset \Sigma^2$（其中 $0 \le \ell \le \Lambda/\varepsilon_0$），以及一张极限背景光滑调和映照 $u_\infty \in C^\infty(\Sigma^2, N)$，使得 $u_k \to u_\infty$ 在 $C^\infty_{\mathrm{loc}}(\Sigma^2 \setminus \mathcal{S}, N)$ 上局部一致光滑收敛；
2. 有限张非平凡非常值光滑调和球面（气泡）$\omega_1, \dots, \omega_L : S^2 \to N$（其中 $L \ge \ell$，每个气泡均由围绕集中点的重标度序列 $u_k(x_{k,j} + r_{k,j} y)$ 收敛剥离得到，且满足 $\mathcal{E}(\omega_j) \ge \varepsilon_{\mathrm{sphere}}(N) \ge \varepsilon_0 > 0$），使得如下**无能量损失量子化恒等式**与同调/拓扑度守恒律严格成立：

$$
\lim_{k \to \infty} \mathcal{E}(u_k; \Sigma^2) = \mathcal{E}(u_\infty; \Sigma^2) + \sum_{j=1}^L \mathcal{E}(\omega_j; S^2), \qquad [u_k(\Sigma^2)] = [u_\infty(\Sigma^2)] + \sum_{j=1}^L [\omega_j(S^2)] \in H_2(N; \mathbb{Z})! \tag{22.24}
$$

（特别地，当 $\Sigma^2$ 与 $N = S^2$ 时，每个剥离气泡的能量必为 $\mathcal{E}(\omega_j) = 4\pi |\deg(\omega_j)| \in 4\pi\mathbb{Z}_+$，且拓扑绕数精确守恒 $\deg(u_k) = \deg(u_\infty) + \sum_{j=1}^L \deg(\omega_j)$！）

> **【拓扑硕果：用气泡直接捕获球面高阶同伦生成元！】**
> 定理 22.4 绝不是一个“失败报告”，而是一部强大的拓扑发现机器！例如，设紧流形 $N$ 单连通（$\pi_1(N)=0$）但二阶同伦群 $\pi_2(N) \ne 0$，取拓扑非平凡初值 $u_0 : S^2 \to N$ 令 $\alpha \downarrow 1$ 考察 Sacks–Uhlenbeck 极小解 $u_\alpha$：即便 $u_\alpha$ 发生爆破使弱极限 $u_\infty$ 退化为能量为零的常值点，拓扑守恒律 (22.24) 铁面无私地保证右端剥离出的有限个气泡 $\omega_1, \dots, \omega_L : S^2 \to N$ **不可能全都是零同伦的**——至少有一颗气泡本身就是拓扑非平凡的极小面积/调和球面！后来 Siu–Yau 正是沿着这条道路证出了著名的 Frankel 猜想（紧正双全纯曲率 Kähler 流形双全纯等价于复射影空间 $\mathbb{CP}^n$），而 Micallef–Moore 更用极小二维球面二阶变分证出了正迷向曲率流形的微分球面定理！

![图 22.6：球极投影共形单瞬子族、能量集中尖峰与 Sacks–Uhlenbeck 气泡树（Bubble Tree）量子化剥离](./img/fig_22_6.png)

*图 22.6：二维共形尺度不变性与 Sacks–Uhlenbeck 能量量子化气泡树分解。(a) 球极投影单瞬子族 $\mathbf{n}_\lambda$ 在 $\lambda \downarrow 0$ 时能量密度 $e_\lambda(x_1,0)$ 向原点急剧冲顶浓缩为 $4\pi\delta_0$ 尖峰，而总能量恒锁定为 $4\pi$（右上插图展示 $\mathbb{R}^2$ 上半径 $\lambda \downarrow 0$ 的圆盘 $D_\lambda$ 仍完整覆盖 $S^2$）；(b) 紧致黎曼曲面 $\Sigma^2$ 上调和映照序列紧性失效的多尺度气泡树图景：背景极限 $u_\infty$ 在奇点 $p_1 \in \mathcal{S}$ 处经渐近零能量颈部（Neck）依次剥离主气泡 $\omega_1$ 与次级子气泡 $\omega_{1,1},\ \omega_{1,2}$，总能量与同调类严格无损守恒。*

---

### 二维调和映照热流的有限时间爆破（Chang–Ding–Ye）与数值实验

读者或许还会抱有一丝侥幸：既然在静态序列 $\{u_k\}$ 中可能出现气泡，那么如果我们从光滑初值出发演化二维调和映照热流 $\partial_t \mathbf{n} = \Delta\mathbf{n} + |\nabla\mathbf{n}|^2\mathbf{n}\ (\Sigma^2 \to S^2)$，热扩散会不会温和地直到无穷远时间 $t \to +\infty$ 才慢慢挤出气泡（正如 Michael Struwe 1985 年初期猜测的那样），还是会在**有限时刻 $T_* < +\infty$** 当场发生梯度雪崩爆破？

1992 年，张恭庆（Kung-Ching Chang）、丁伟岳（Weiyue Ding）与叶嘉荣（Rugang Ye）用令人叹服的显式几何上下解一举终结了这一悬念：**在二维圆盘 $B_1 \subset \mathbb{R}^2$ 上，只要光滑初值包裹球面超过南极赤道圈（极角跨度超过 $\pi$），调和映照热流必定在有限时间 $T_* < \infty$ 发生气泡浓缩爆破！**

为在计算机中以极高精度捕捉这一壮观的有限时间奇点，考察二维单位圆盘 $B_1 \subset \mathbb{R}^2$（极坐标 $(r, \theta)$）上的 $1$-等变旋转对称（$1$-Equivariant）球面指向矢场：

$$
\mathbf{n}(r, \theta, t) = \big(\sin\psi(r,t)\cos\theta,\ \sin\psi(r,t)\sin\theta,\ \cos\psi(r,t)\big) \in S^2,
$$

其中极角剖面 $\psi(r, t)$ 固定原点指向北极 $\psi(0, t) = 0$，外圆环固定边界角 $\psi(1, t) = \psi_b$。将该等变形式代入 $\partial_t\mathbf{n} = \Delta\mathbf{n} + |\nabla\mathbf{n}|^2\mathbf{n}$ 并向极角单位切向量 $\mathbf{e}_\psi = \partial_\psi \mathbf{n}$ 投影（法向分量自动归零！），三维向量 PDE 精确化归为一条简洁犀利的一维径向非线性抛物方程：

$$
\partial_t \psi = \partial_r^2 \psi + \frac{1}{r}\partial_r \psi - \frac{\sin(2\psi)}{2r^2}, \qquad r \in (0, 1),\ t > 0! \tag{22.25}
$$

直接检验可知，静态球极投影单气泡剖面 $\psi_\lambda(r) := 2\arctan(r/\lambda)$ 对任意 $\lambda > 0$ 都是 (22.25) 的**精确稳态解**，其在圆盘上的能量泛函为 $\mathcal{E}[\psi] = \pi\int_0^1 \big((\partial_r\psi)^2 + \frac{\sin^2\psi}{r^2}\big) r\,dr$。对比两种截然不同的边界拓扑状态：
1. **小跨度亚半球/欠包裹态（$0 < \psi_b < \pi$）**：橡皮膜尚未包裹满整颗球面，右端离心恢复项 $-\frac{\sin(2\psi)}{2r^2}$ 在 $\psi < \pi/2$ 时向回拉扯，解对一切时间保持光滑，单调松弛收敛到唯一稳态剖面 $\psi_\infty(r) = 2\arctan(c_b r)$（能量严格小于 $4\pi$）；
2. **超包裹态（$\psi_b > \pi$，如取 $\psi_b = \frac{5\pi}{4}$ 或 $\frac{3\pi}{2}$）**：初值从原点 $\psi = 0$（北极）跨过南极 $\psi = \pi$ 一直翻折到 $\psi_b > \pi$！此时根本不存在连接 $0$ 与 $\psi_b > \pi$ 的光滑稳态解（任何光滑稳态必为 $2\arctan(r/\lambda) < \pi$！）。在热流演化下，原点附近的波形陡度 $\partial_r \psi(0, t)$ 先平缓上升，随后突然进入自催化失控状态——动态气泡半径 $\lambda(t) := \frac{2}{\partial_r\psi(0,t)}$ 在**有限时刻 $T_* < \infty$ 猛烈坍缩至 $0$**！用动态放大镜 $y = r/\lambda(t)$ 观察原点邻域，重标度剖面 $\psi\big(\lambda(t)y, t\big)$ 分毫不差地锁定在普适稳态轮廓 $2\arctan(y)$ 上，将恰好 **$4\pi$ 的能量**在原点聚焦喷射成一颗拓扑度为 $+1$ 的球面气泡；如果我们用弱解越过爆破时刻 $T_*$ 继续演化，总能量在 $T_*$ 处出现一道陡峭的 **$4\pi$ 瀑布式台阶跌落**，剥离气泡后的剩余波包跳变为边界跨度 $|\psi_b - \pi| < \pi$ 的反相光滑稳态解！

在数值实现中（对应规划交付物 `sec22_03_liquid_crystal_harmonic_map_flow.py`），对于一般二维/三维笛卡尔网格上的球面液晶热流 $\partial_t\mathbf{n} = \Delta\mathbf{n} + |\nabla\mathbf{n}|^2\mathbf{n}$，直接显式离散右端二次梯度容易导致模长 $|\mathbf{n}_h|$ 漂移偏离单位球面 $S^2$；采用 Alouges–Bartels **切空间投影半隐式有限元/差分格式**（或时间分裂投影步 $\tilde{\mathbf{n}} = (I - \Delta t\Delta_h)^{-1}\mathbf{n}^k,\ \mathbf{n}^{k+1} = \tilde{\mathbf{n}} / |\tilde{\mathbf{n}}|$）能无条件保持逐点 $|\mathbf{n}_h^{k+1}| \equiv 1$ 与离散能量递减。而若要将二维圆盘有限时间爆破尺度 $\lambda(t) \downarrow 0$ 追踪跨越 4 个数量级以上，我们可以在等变方程 (22.25) 中引入向原点加密的对数-代数拉伸网格 $r(\xi) = \xi^3\ (\xi \in [0,1])$ 搭配动态 CFL 自适应时间步长，毫秒级精确重现气泡剥离全过程：

```python
import numpy as np

def simulate_equivariant_harmonic_map_blowup(psi_b=1.35 * np.pi, M=400, t_end=0.15):
    """在原点加密网格 r = xi^3 上高精度模拟二维 S^2 液晶调和映照热流有限时间气泡爆破 (22.25)"""
    xi = np.linspace(0.0, 1.0, M + 1)
    r = xi**3                                   # 原点三次代数加密，最小网格间距 dr_min ~ (1/M)^3
    psi = psi_b * (r * (2.0 - r))               # 光滑超包裹初值: psi(0)=0, psi(1)=psi_b > pi
    # 预计算内点非均匀网格三点二阶导与一阶导有限差分权重
    hm, hp = r[1:-1] - r[:-2], r[2:] - r[1:-1]
    w_xx_m, w_xx_0, w_xx_p = 2.0/(hm*(hm+hp)), -2.0/(hm*hp), 2.0/(hp*(hm+hp))
    w_x_m,  w_x_0,  w_x_p  = -hp/(hm*(hm+hp)), (hp-hm)/(hm*hp), hm/(hp*(hm+hp))

    t, step, history = 0.0, 0, []
    while t < t_end:
        slope_0 = psi[1] / r[1]                 # 原点瞬时斜率 d(psi)/dr|_{r=0} = 2 / lambda(t)
        lam_t = 2.0 / max(slope_0, 1e-8)
        if step % 250 == 0 or lam_t < 2e-4:
            dpsi_dr = np.gradient(psi, r, edge_order=2)
            e_dens = np.zeros_like(r)
            e_dens[1:] = 0.5 * (dpsi_dr[1:]**2 + (np.sin(psi[1:]) / r[1:])**2)
            e_dens[0] = slope_0**2
            E_tot = 2.0 * np.pi * np.trapezoid(e_dens * r, r)
            history.append((t, lam_t, E_tot, r.copy(), psi.copy(), e_dens))
        if lam_t < 2e-4:                        # 气泡尺度缩小 10000 倍，精确抵达爆破奇点前夕
            break
        # 组装右端算子并按局部最小网格间距自适应选取稳定步长 dt
        ri, pi = r[1:-1], psi[1:-1]
        psi_rr = w_xx_m * psi[:-2] + w_xx_0 * pi + w_xx_p * psi[2:]
        psi_r  = w_x_m  * psi[:-2] + w_x_0  * pi + w_x_p  * psi[2:]
        rhs = psi_rr + psi_r / ri - np.sin(2.0 * pi) / (2.0 * ri**2)
        dt = min(0.22 * np.min(hm * hp), 0.02 / (1.0 + np.max(np.abs(rhs))))
        psi[1:-1] += dt * rhs
        t += dt; step += 1
    return history

def step_2d_s2_liquid_crystal_flow(n_field, dx, dt):
    """二维周期/Dirichlet 笛卡尔网格 S^2 液晶调和映照热流的保单位模长切投影格式单步"""
    lap_n = (np.roll(n_field, 1, 0) + np.roll(n_field, -1, 0) +
             np.roll(n_field, 1, 1) + np.roll(n_field, -1, 1) - 4.0 * n_field) / dx**2
    # 先沿外蕴环境拉普拉斯推进，再逐点径向正交归一化回单位球面 S^2 (二阶相容于 +|grad n|^2 n!)
    n_tilde = n_field + dt * lap_n
    norm = np.linalg.norm(n_tilde, axis=-1, keepdims=True)
    return n_tilde / np.maximum(norm, 1e-15)
```

![图 22.7：二维圆盘 $S^2$ 液晶调和映照热流有限时间爆破、自相似气泡坍缩与 $4\pi$ 能量剥离数值模拟](./img/fig_22_7.png)

*图 22.7：二维圆盘上 $S^2$ 液晶调和映照热流（Chang–Ding–Ye 模型）的有限时间气泡爆破数值实验。(a) 超包裹初值（$\psi_b = 1.35\pi > \pi$）在有限时刻 $T_* \approx 0.240$ 逼近原点垂直奇异阶跃（内嵌窗放大 $r \in [0, 0.03]$ 边界层，灰色虚线为 $\psi_b = 0.75\pi < \pi$ 欠包裹光滑收敛对照）；(b) 按动态爆破尺度 $\lambda(t)$ 重标度后，跨越四个数量级的数值剖面完美坍缩至球极投影单瞬子解析解 $2\arctan(y)$；(c) 逼近 $T_*$ 时 $\lambda(t) \downarrow 0$，外部区域能量 $\mathcal{E}_{\mathrm{ext}}(t; B_1\setminus B_\delta)$（$\delta = 0.03$）精准剥离出一份 $\Delta\mathcal{E} = 4\pi \approx 12.57$ 的球面拓扑量子能量集中入原点，虚线示出拓扑切除气泡后的越奇点延拓衰减分支。*

---

## 本章小结：物理—几何—分析对照表

本章拉开了第六卷几何偏微分方程的壮丽序幕。当控制方程的系数与非线性项直接源自子流形诱导度量或靶空间黎曼联络时，线性椭圆理论中“内部无条件光滑、紧嵌入无条件成立、空间维数仅改变幂次指标”的舒适区被彻底打破，取而代之的是曲率障碍、临界维数突变与拓扑能量量子化三大恢弘图景：

| 核心研究对象 | 物理原型锚点 | 核心 PDE 与变分泛函 | 支配性几何结构 | 核心定理、临界阈值与奇点现象 |
| :--- | :--- | :--- | :--- | :--- |
| **极小曲面图**（`§22.1`） | 肥皂膜 Plateau 实验、双圆环液膜拉断 | $\mathcal{A}(u) = \int_\Omega \sqrt{1+\lvert\nabla u\rvert^2}\,dx$<br>$\operatorname{div}\left(\frac{\nabla u}{\sqrt{1+\lvert\nabla u\rvert^2}}\right) = 0$ | 诱导度量 $I_n + \nabla u \otimes \nabla u$、主曲率异号相消 $H \equiv 0$、边界平均曲率 $H_{\partial\Omega}$ | 大梯度处最小特征值 $(1+\lvert\nabla u\rvert^2)^{-3/2}$ 退化；**Jenkins–Serrin 定理**（$H_{\partial\Omega}\ge 0$ 充要）；双环悬链面在 **$d/R \approx 1.3255$** 鞍结湮灭拉断为双圆盘 |
| **高维极小超曲面与极小锥**（`§22.2`） | 高维相界面最小表面能张力膜 | Jacobi 稳定算子 $\mathcal{J}_M = \Delta_M + \lvert A\rvert^2$<br>Simons 恒等式 $\frac{1}{2}\Delta_M\lvert A\rvert^2 = \lvert\nabla_M A\rvert^2 - \lvert A\rvert^4$ | 柱状零散度校准场 $\boldsymbol{\omega}$、单调面积比公式、无穷远吹缩切锥与 De Giorgi 降维桥 | **广义 Bernstein 定理**：$n \le 7$ 全空间极小图必为仿射平面；**$n = 8$** 径向 Hardy 常数 $25 \ge 24$ 催生稳定奇异 **Simons 锥 $\{\lvert x\rvert = \lvert y\rvert\} \subset \mathbb{R}^8$** 与 BDGG 三次增长反例 |
| **非正曲率靶流形调和映照**（`§22.3`） | 负曲率流形间弹性橡皮网松弛 | $\mathcal{E}(u) = \frac{1}{2}\int_M \lvert\nabla u\rvert^2\,dV_g$<br>热流 $\partial_t u - \Delta_g u = A_u(\nabla u, \nabla u)$ | 最近点投影切变分、第二基本形式二次梯度非线性、靶流形测地线发散（$K_N \le 0$） | **Eells–Sampson 定理（1964）**：Bochner 交换公式将靶截面曲率 $K_N \le 0$ 化为四次非线性阻尼项，任意光滑初值全局存在并光滑收敛至同伦调和映照 |
| **正曲率球面值调和映照**（`§22.3`–`§22.4`） | 向列相液晶分子指向矢 $\mathbf{n} \in S^2$、非线性 $\sigma$ 模型瞬子 | $-\Delta_g \mathbf{n} = \lvert\nabla\mathbf{n}\rvert_g^2\,\mathbf{n}$<br>二维缩放幂律 $\lambda^{2-m} = \lambda^0 = 1$ | 二维能量共形不变性、Hopf 全纯二次微分、球极投影有理映射与活动标架 | 三维存在有限能量点状刺猬缺陷 $x/\lvert x\rvert$；二维弱解处处光滑（Hélein），但序列与热流发生有限时间爆破，按 **Sacks–Uhlenbeck 气泡树**剥离出最小量子能量 **$4\pi$** 的调和球面 |

**通往下游章节的几何脉络**：
- 在 `§22.1` 悬链面超过临界间距 $d/R > 1.3255$ 后的动态夹断瞬间，肥皂膜究竟按什么规律随时间收缩并穿越捏断奇点？下一章（**第 23 章：曲线缩短流与平均曲率流**）将直接令子流形按法向平均曲率向量演化 $\partial_t \mathbf{X} = \mathbf{H}$，展示 Grayson 平面脱困奇迹、三维哑铃颈缩奇点与水平集粘性解穿越拓扑断裂的绝技；
- 本章 `§22.4` 揭示的共形尺度不变性与能量量子化气泡剥离现象，将在 **第 24 章 §24.2（高维临界 Yamabe 问题）** 中以共形拉普拉斯算子临界指数 $2^* = \frac{2n}{n-2}$ 的面貌重现——届时广义相对论的**正质量定理**将扮演驱散球面气泡的定海神针；
- 而 Eells–Sampson 在 `§22.3` 开创的几何热流与 Bochner 曲率估计纲领，以及用调和映照修复微分同胚规范退化的 DeTurck 技巧，将直接汇入 **第 25 章（Ricci 流与庞加莱猜想）** 的巅峰交响乐！

---

## 精选分层习题

### 【第一梯度：物理建模与解析求解】

**习题 22.1（螺旋面 Helicoid、Scherk 双周期鞍面与共轭极小曲面族）**
1. **螺旋面（Helicoid）**：验证在平面去心区域 $\mathbb{R}^2 \setminus \{(0,0)\}$ 上，多值极角函数 $u(x_1, x_2) = c \arctan(x_2 / x_1)$（即三维空间中由水平直线绕 $z$ 轴匀速旋转上升扫出的螺旋楼梯曲面 $\mathbf{X}(r, \theta) = (r\cos\theta, r\sin\theta, c\theta)$）处处满足极小曲面方程 (22.2)（Catalan 定理证明它是除平面外唯一的直纹极小曲面！）。计算其诱导度量与高斯曲率 $K(r)$，并寻找局部等距参数变换说明螺旋面与 `§22.1` 的悬链面局部**完全等距**（即把悬链面剪开一条缝，可在**不拉伸、不压缩任何面积与弧长**的前提下连续弯曲成螺旋面，且形变过程中的每一帧都是极小曲面！）。
2. **Scherk 第一极小曲面**：在二维正方形方格 $\Omega = (-\frac{\pi}{2}, \frac{\pi}{2})^2$ 上寻求形如变量分离和 $u(x_1, x_2) = f(x_1) + g(x_2)$ 的非平凡极小曲面解。将其代入非散度型方程 $(1 + u_{x_1}^2 + u_{x_2}^2)(u_{x_1 x_1} + u_{x_2 x_2}) - \cdots = 0$，导出 $u(x_1, x_2) = \ln\left(\frac{\cos x_2}{\cos x_1}\right)$。观察当点趋近正方形四条边 $x_1 = \pm\frac{\pi}{2}$ 与 $x_2 = \pm\frac{\pi}{2}$ 时，$u$ 如何交替冲向 $-\infty$ 与 $+\infty$——这说明即便在凸正方形区域上，极小曲面允许在整条边界边上承载 $\pm\infty$ 边值（但在四个顶点处呈现非连续鞍马跳跃）！

> **【思路提示】**
> （1）对 $u = c\theta$ 直接在极坐标下写出 $|\nabla u|^2 = c^2/r^2$，或验证参数化曲面第一基本形式 $E = 1,\ F = 0,\ G = r^2 + c^2$，作换元 $r = c\sinh(\tilde{z}/c)$ 即见 $dr^2 + (r^2 + c^2)d\theta^2 = c^2\cosh^2(\tilde{z}/c)(d(\tilde{z}/c)^2 + d\theta^2)$，与悬链面诱导度量分毫不差！（2）将 $u = f(x_1) + g(x_2)$ 代入 (22.2) 整理可完美分离出 $\frac{(1 + f'^2)}{f''} + \frac{(1 + g'^2)}{g''} = 0$，令两项分别等于正常数 $\pm 1$ 积分即得对数余弦解。

**习题 22.2（悬链面的二阶变分精确特征谱与临界拉断点的零模涌现）**
将同轴双圆环悬链面 $\mathbf{X}(z, \theta) = \big(c\cosh(z/c)\cos\theta,\ c\cosh(z/c)\sin\theta,\ z\big)\ (z \in [-d/2, d/2])$ 用等温坐标 $s = z/c \in [-\xi, \xi]$（其中 $\xi = d/(2c)$）重参数化。
1. 证明悬链面的诱导度量为 $ds_M^2 = c^2\cosh^2 s\,(ds^2 + d\theta^2)$，主曲率为 $\kappa_1 = -\kappa_2 = \frac{1}{c\cosh^2 s}$，故 $|A|^2 = \frac{2}{c^2\cosh^4 s}$，其法向二阶变分二次型对旋转对称扰动 $\varphi = \varphi(s)$（满足固定圆环零边值 $\varphi(\pm\xi) = 0$）化为一维量子力学 Pöschl–Teller 势阱积分：
   $$
   \delta^2\mathcal{A}(\varphi) = 2\pi \int_{-\xi}^{\xi} \left((\varphi'(s))^2 - \frac{2}{\cosh^2 s}\varphi(s)^2\right) ds!
   $$
2. 对悬链面单参数族 $\mathbf{X}_c(z, \theta)$ 关于族参数 $c$ 求导，提取其法向分量，证明奇偶对称函数 $\phi_0(s) := 1 - s\tanh s$ 精确满足齐次 Jacobi 方程 $-\phi_0''(s) - \frac{2}{\cosh^2 s}\phi_0(s) = 0$！利用第 9 章 §9.2（Courant 节线域定理）证明：当且仅当 $\phi_0(\pm\xi) > 0$（即 $1 - \xi\tanh\xi > 0 \iff \xi < \xi_c \approx 1.19968$，胖悬链面！）时第一特征值严格为正（局部稳定极小）；在鞍结分岔点 $\xi = \xi_c$ 处 $\phi_0(\pm\xi_c) = 0$ 恰成为零特征值本征模；当 $\xi > \xi_c$（瘦悬链面）时 $\phi_0$ 在区间内产生两个零点，迫使基态特征值跌入负半轴（Morse 指标等于 $1$，轴对称失稳夹断）！

> **【思路提示】**
> 注意二维拉普拉斯面积元与逆度量中的共形因子 $c^2\cosh^2 s$ 在 $\int |\nabla_M\varphi|^2\,d\mu_M$ 中完全抵消，而 $\int |A|^2\varphi^2\,d\mu_M$ 中 $\frac{2}{c^2\cosh^4 s} \cdot c^2\cosh^2 s = \frac{2}{\cosh^2 s}$，尺度 $c$ 彻底消去！对几何族解求参数导数天然生成线性化 Jacobi 算子的零核解（Jacobi 场），因为 $\phi_0(0) = 1 > 0$ 且偶对称，只要它在 $[-\xi, \xi]$ 上保持严格正，令 $\varphi = \phi_0 \cdot \eta$ 作商替换即得 $\delta^2\mathcal{A}(\varphi) = 2\pi \int_{-\xi}^\xi \phi_0^2 (\eta')^2\,ds > 0$！

**习题 22.3（三维球内向列相液晶刺猬缺陷的能量极小性与轴对称逃逸对比）**
考察三维单位球 $B_1^3 \subset \mathbb{R}^3$ 到 $S^2$ 的边值问题 $\mathbf{n}|_{\partial B_1^3}(x) = x$。
1. 直接计算径向刺猬解 $\mathbf{n}_*(x) = \frac{x}{|x|}$ 的弱一阶导数，证明 $\mathbf{n}_* \in H^1(B_1^3, S^2)$、总能量 $\mathcal{E}(\mathbf{n}_*) = 4\pi$，并在检验向量场 $\boldsymbol{\Phi} \in C_c^\infty(B_1^3, \mathbb{R}^3)$ 下验证分布弱解恒等式 $\int_{B_1^3} \big(\nabla\mathbf{n}_* : \nabla\boldsymbol{\Phi} - |\nabla\mathbf{n}_*|^2 \mathbf{n}_*\cdot\boldsymbol{\Phi}\big)\,dx = 0$（小心掏空原点小球 $B_\varepsilon$ 用散度定理取极限 $\varepsilon \downarrow 0$ 检查球面边界积分项是否为零！）。
2. 如果改在无穷长圆柱管 $\Omega = B_1^2 \times \mathbb{R} \subset \mathbb{R}^3$ 横截面上施加平面径向侧壁锚定 $\mathbf{n}(x_1, x_2, x_3)|_{r=1} = (\cos\theta, \sin\theta, 0)$：对比纯平面涡旋缺陷 $\mathbf{n}_{\mathrm{planar}}(r,\theta) = (\cos\theta, \sin\theta, 0)$（其截面能量发散状况如何？）与“逃逸入第三维（Escape into the Third Dimension）”光滑无奇点构型 $\mathbf{n}_{\mathrm{esc}}(r,\theta) = (\sin\chi(r)\cos\theta, \sin\chi(r)\sin\theta, \cos\chi(r))$（其中 $\chi(0)=0, \chi(1)=\pi/2$），求出极小化截面能量的精确解析解 $\chi(r)$ 及其有限单位长度能量！

> **【思路提示】**
> （1）在 $\partial B_\varepsilon$ 上面积为 $4\pi\varepsilon^2$，而 $|\nabla\mathbf{n}_*| = \frac{\sqrt{2}}{\varepsilon}$，故边界通量量级为 $\varepsilon^2 \cdot \varepsilon^{-1} = O(\varepsilon) \to 0$，原点不产生 $\delta$ 点源残余！（2）纯平面涡旋截面能量为 $\pi\int_0^1 \frac{dr}{r} = +\infty$ 对数发散；逃逸入第三维即二维圆盘上 $\psi_b = \pi/2$ 的稳态调和映照（半个单瞬子气泡），利用命题 22.5 的半波段全纯解 $\chi(r) = 2\arctan(r)$，立知其在 $B_1^2$ 上处处光滑且截面能量恰好是半颗球面气泡能量 $\frac{1}{2}\times 4\pi = 2\pi$！

---

### 【第二梯度：几何结构与先验估计证明】

**习题 22.4（非对称广义律森–西蒙斯锥 $\mathcal{C}_{p,q}$ 的全部临界维数分类）**
在 `§22.2` 命题 22.3 中我们考察了对等维数乘积锥 $\mathcal{C}_{m-1,m-1} \subset \mathbb{R}^{2m}$。现设整数 $p, q \ge 1$，记 $d = p + q + 1 \ge 3$，在正交分解空间 $\mathbb{R}^{d+1} = \mathbb{R}^{p+1}_x \times \mathbb{R}^{q+1}_y$ 中定义广义二次锥：

$$
\mathcal{C}_{p, q} := \left\{(x, y) \in \mathbb{R}^{p+1} \times \mathbb{R}^{q+1} : q\,|x|^2 = p\,|y|^2\right\} \subset \mathbb{R}^{p+q+2}.
$$

1. 计算 $\mathcal{C}_{p,q} \setminus \{0\}$ 的单位法向量 $\boldsymbol{\nu}$ 与主曲率，证明对**一切正整数对 $(p, q)$**，$\mathcal{C}_{p,q}$ 都是极小超锥（$H \equiv 0$），且其第二基本形式模方竟然只依赖总内蕴维数 $d = p + q + 1$，完全不依赖于 $(p,q)$ 如何拆分：
   $$
   |A|^2(x, y) = \frac{p + q}{r^2} = \frac{d - 1}{r^2}, \qquad r = \sqrt{|x|^2 + |y|^2}!
   $$
2. 利用径向最佳 Hardy 常数 $\frac{(d-2)^2}{4}$（并说明为何球面常数系数算子的最低谱分支必在纯径向函数上取到），证明 $\mathcal{C}_{p,q}$ 局部稳定当且仅当环境空间维数 $N = p + q + 2 = d + 1$ 满足 $4(d - 1) \le (d - 2)^2 \iff d \ge 4 + 2\sqrt{2} \iff d \ge 7$（即 **$N = p + q + 2 \ge 8$**）！并列出八维空间 $\mathbb{R}^8$（$p + q = 6$）中全部三个互不等距的稳定极小超锥 $\mathcal{C}_{3,3},\ \mathcal{C}_{2,4},\ \mathcal{C}_{1,5}$！

> **【思路提示】**
> 在单位球面 $S^d$ 横截面上，$r_1 = \sqrt{\frac{p}{p+q}},\ r_2 = \sqrt{\frac{q}{p+q}}$，沿 $S^p(r_1)$ 的 $p$ 重主曲率为 $+\frac{r_2}{r_1} = +\sqrt{\frac{q}{p}}$，沿 $S^q(r_2)$ 的 $q$ 重主曲率为 $-\sqrt{\frac{p}{q}}$。平均曲率分子 $p\sqrt{q/p} - q\sqrt{p/q} = \sqrt{pq} - \sqrt{pq} = 0$，曲率平方和 $p(q/p) + q(p/q) = q + p = d - 1$！进而 $4(d-1) \le (d-2)^2 \iff d^2 - 8d + 8 \ge 0$，恰与正文中一般极小锥判据多项式的符号翻转点分毫不差！

**习题 22.5（二维调和映照的 Hopf 全纯二次微分与调和球面共形性定理）**
设 $u : (\Sigma^2, g) \to (N^k, h)$ 为从二维黎曼曲面到任意黎曼流形的 $C^2$ 调和映照。在 $\Sigma^2$ 上任取局部等温复坐标 $z = x_1 + i x_2$（使定义域度量写成共形形式 $g = e^{2\sigma(x_1, x_2)}(dx_1^2 + dx_2^2)$），定义复值函数：

$$
\phi(z) := \big|\partial_{x_1} u\big|_h^2 - \big|\partial_{x_2} u\big|_h^2 - 2i\,\big\langle \partial_{x_1} u,\, \partial_{x_2} u \big\rangle_h.
$$

1. 利用调和映照内蕴条件 $\nabla^{\text{pull}}_{x_1}(\partial_{x_1} u) + \nabla^{\text{pull}}_{x_2}(\partial_{x_2} u) = e^{2\sigma}\tau(u) = \mathbf{0}$ 以及无挠对称性 $\nabla^{\text{pull}}_{x_1}(\partial_{x_2} u) = \nabla^{\text{pull}}_{x_2}(\partial_{x_1} u)$，直接计算 Cauchy–Riemann 算子 $2\partial_{\bar{z}}\phi = (\partial_{x_1} + i\partial_{x_2})\phi$，证明 $\partial_{\bar{z}}\phi \equiv 0$（即 $\Phi = \phi(z)\,dz^2$ 是 $\Sigma^2$ 上的全局**全纯二次微分**！）。
2. 当 $\Sigma^2 = S^2 \cong \mathbb{C} \cup \{\infty\}$ 为拓扑二维球面时，通过坐标变换 $w = 1/z\ (dw = -z^{-2}dz)$ 检查无穷远点 $w = 0$ 处 $\tilde{\phi}(w) = w^{-4}\phi(1/w)$ 的全纯有界性，利用复分析 Liouville 定理不用黎曼–罗赫定理直接证明 $\phi(z) \equiv 0$！由此推出：**任何从二维球面 $S^2$ 到任意流形 $N$ 的光滑调和映照必然是弱共形极小浸入（即在其像正则点处同时是面积极小曲面！）**。

> **【思路提示】**
> （1）直接求导验证 $\partial_{x_1}(|\partial_{x_1} u|^2 - |\partial_{x_2} u|^2) + 2\partial_{x_2}\langle \partial_{x_1} u, \partial_{x_2} u\rangle = 2\langle \partial_{x_1} u,\, \nabla_{x_1}\partial_{x_1} u + \nabla_{x_2}\partial_{x_2} u\rangle = 0$，虚部同理全消！（2）因为 $u$ 在无穷远光滑，关于坐标 $w = 1/z$ 的导数有界，故 $\tilde{\phi}(w)$ 在 $w = 0$ 有界，换回 $z$ 知 $|\phi(z)| = O(|z|^{-4}) \to 0\ (|z|\to\infty)$。全平面全纯且无穷远趋于零，由经典 Liouville 定理立得 $\phi \equiv 0$，即 $|\partial_{x_1}u| = |\partial_{x_2}u|$ 且 $\partial_{x_1}u \perp \partial_{x_2}u$！

**习题 22.6（高维调和映照的 Pohozaev 应力-能量散度恒等式与圆盘非常值不存在性）**
设 $u \in C^2(\bar{B}_1^m, N)$（维数 $m \ge 3$）是 $m$ 维欧氏单位球 $B_1^m \subset \mathbb{R}^m$ 到任意黎曼流形 $(N^k, h) \hookrightarrow \mathbb{R}^K$ 的光滑调和映照，满足 $-\Delta u = A_u(\nabla u, \nabla u)$。
1. 定义调和映照的**应力-能量张量（Stress-Energy Tensor）** $S_{\alpha\beta}(u) := \frac{1}{2}|\nabla u|^2 \delta_{\alpha\beta} - \langle \partial_\alpha u, \partial_\beta u\rangle$。证明沿着任何光滑调和映照，该张量严格无散度：$\sum_{\alpha=1}^m \partial_\alpha S_{\alpha\beta}(u) \equiv 0$（诺特空间平移对称性的化身，注意 $\partial_\beta u \in T_u N$ 与法向项 $A_u(\nabla u, \nabla u) \perp T_u N$ 的正交抵消！）。
2. 将零散度恒等式缩并径向膨胀生成元向量场 $x^\beta$ 并在球 $B_r(0)$ 上积分，导出 **Price 单调能量比公式**：$\frac{d}{dr}\left(r^{2-m}\int_{B_r(0)} |\nabla u|^2\,dx\right) = 2 r^{2-m}\int_{\partial B_r(0)} |\partial_r u|^2\,dS \ge 0\ (m \ge 3)$；并证明：若在球面边界 $\partial B_1^m\ (m \ge 3)$ 上给定**常值 Dirichlet 边界条件** $u|_{\partial B_1^m} \equiv p_0 \in N$，则无论靶流形 $N$ 拓扑与曲率多么复杂，$B_1^m$ 内**绝不存在任何非常值光滑调和映照**（对比二维 $m=2$ 同样成立，因为边界常值时径向导数与切向导数存在精确平方关系）！

> **【思路提示】**
> （1）计算 $\partial_\alpha S_{\alpha\beta} = \langle \partial_\alpha u, \partial_\alpha\partial_\beta u\rangle - \langle \Delta u, \partial_\beta u\rangle - \langle \partial_\alpha u, \partial_\alpha\partial_\beta u\rangle = \langle A_u(\nabla u, \nabla u), \partial_\beta u\rangle = 0$！（2）对 $\partial_\alpha(S_{\alpha\beta} x^\beta) = \operatorname{tr}S = \left(\frac{m}{2} - 1\right)|\nabla u|^2$ 在 $B_1^m$ 应用散度定理；当 $u|_{\partial B_1^m} = p_0$ 常值时，切向梯度为零，球面上 $|\nabla u|^2 = |\partial_{\boldsymbol{\nu}} u|^2$，边界积分为 $\int_{\partial B_1^m} \left(\frac{1}{2}|\partial_{\boldsymbol{\nu}} u|^2 - |\partial_{\boldsymbol{\nu}} u|^2\right) dS = -\frac{1}{2}\int_{\partial B_1^m} |\partial_{\boldsymbol{\nu}} u|^2\,dS \le 0$，与左端正体积分 $\left(\frac{m}{2} - 1\right)\int_{B_1^m}|\nabla u|^2\,dx \ge 0\ (m\ge 3)$ 矛盾，故必有 $\nabla u \equiv \mathbf{0}$！

---

### 【第三梯度：数值算法思想与计算探索】

**习题 22.7（Jenkins–Serrin 非凸边界梯度的数值爆炸实验与总变差 $BV$ 断崖松弛）**
参考 `§22.1` 给出的阻尼牛顿-P1 有限元求解器，在二维同心圆环域 $\Omega = \{(x_1, x_2) : R_1 < r < R_2\}$（取 $R_1 = 1.0,\ R_2 = 2.0$，注意内圆边界曲率 $H_{\partial\Omega}|_{r=R_1} = -1/R_1 = -1 < 0$ 违反定理 22.1 条件！）上求解旋转对称极小曲面边值问题 $u|_{r=R_2} = 0,\ u|_{r=R_1} = M > 0$。
1. 解析求出临界高度阈值 $M_{\max} = R_1 \ln\left(\frac{R_2 + \sqrt{R_2^2 - R_1^2}}{R_1}\right) = \cosh^{-1}(2) \approx 1.31696$。分别对亚临界 $M = 1.0 < M_{\max}$ 与超临界 $M = 2.0 > M_{\max}$ 运行牛顿-有限元代码（持续加密内圆附近网格 $h \to 0$）。
2. 观察并解释数值奇观：当 $M = 1.0$ 时，数值解快速二次收敛且网格加密时内边界斜率稳定在有限值；而当 $M = 2.0 > M_{\max}$ 时，尽管在每个固定的有限网格 $h > 0$ 上离散凸泛函 $\mathcal{A}(u_h)$ 依然存在唯一极小解（为什么离散问题不崩溃？），但随着网格加密 $h \downarrow 0$，最内一圈单元上的梯度 $|\nabla u_h| \sim (M - M_{\max})/h \to +\infty$ 猛烈发散，内部区域的数值解死死卡在极限悬链面轮廓 $u_{\max}(r) = \cosh^{-1}(2) - \cosh^{-1}(r)$ 上，而多出的高度差 $(M - M_{\max}) \approx 0.683$ 在内圆柱壁 $r = R_1$ 上形成一道宽度为 $O(h)$ 的**竖直肥皂膜液套（Boundary Jump Layer）**！验证离散总面积极限恰好收敛到松弛 $BV$ 泛函理论值 $\mathcal{A}_{\mathrm{lim}} = \mathcal{A}(u_{\max}) + 2\pi R_1 (M - M_{\max})$！

> **【思路提示】**
> 在有限维空间 $V_h$ 中，逆不等式把梯度限制在 $O(h^{-1})$ 以内，离散泛函 $\sum |T|\sqrt{1+|\nabla u_h|^2} \ge \sum |T||\nabla u_h|$ 在固定网格上具有范数等价强制性，因此离散牛顿法自动算出 Giusti–Miranda **广义 $BV$ 极小曲面解**的正则化逼近！在垂直跳跃层内 $\sqrt{1 + |\nabla u_h|^2}\,dx \approx |\nabla u_h|\,dx$ 积分恰好给出圆柱侧壁跳跃面积 $2\pi R_1 |u - \varphi|$！

**习题 22.8（二维圆盘多气泡反向抵消与 Alouges 切空间有限元保结构算法设计）**
1. 在 `§22.4` 等变液晶热流代码 `simulate_equivariant_harmonic_map_blowup` 中，若设计一个**总拓扑度接近零但局部剧烈起伏的双反向包裹初值**，例如在 $r \in [0, 0.25]$ 从 $0$ 冲上 $1.35\pi$，再在 $r \in [0.25, 1]$ 回落至 $\psi_b = 0.2\pi < \pi$，编程模拟并观测：热流是直接平滑解开这团褶皱回到单调亚稳态，还是仍然先在原点有限时间喷射出一颗 $+4\pi$ 气泡？探索触发有限时间爆破的最小峰值高度阈值。
2. 在一般二维非对称三角网格上求解 $\partial_t \mathbf{n} = \Delta\mathbf{n} + |\nabla\mathbf{n}|^2\mathbf{n}$ 时，朴素显式归一化格式需要严苛的抛物步长限制 $\Delta t = O(h^2)$。请推导 **Alouges 切空间线性隐式有限元格式**：在已知节点单位向量 $\mathbf{n}_i^k \in S^2$ 处，在离散切空间 $W_h(\mathbf{n}^k) = \{\mathbf{v}_h \in V_h^3 : \mathbf{v}_h(x_i) \cdot \mathbf{n}_i^k = 0\ (\forall \text{内节点 } i)\}$ 中求解线性对称正定变分问题
   $$
   \int_\Omega \mathbf{v}_h \cdot \mathbf{w}_h\,dx + \theta\,\Delta t \int_\Omega \nabla(\mathbf{n}_h^k + \Delta t\,\mathbf{v}_h) : \nabla\mathbf{w}_h\,dx = -\int_\Omega \nabla\mathbf{n}_h^k : \nabla\mathbf{w}_h\,dx, \quad \forall \mathbf{w}_h \in W_h(\mathbf{n}^k),
   $$
   随后在每个节点做单位归一化 $\mathbf{n}_i^{k+1} = \frac{\mathbf{n}_i^k + \Delta t\,\mathbf{v}_i}{|\mathbf{n}_i^k + \Delta t\,\mathbf{v}_i|}$！利用初等几何不等式 $|\frac{\mathbf{a}}{|\mathbf{a}|} - \frac{\mathbf{b}}{|\mathbf{b}|}| \le |\mathbf{a} - \mathbf{b}|$（当 $|\mathbf{a}|, |\mathbf{b}| \ge 1$ 时！）严格证明：因为 $\mathbf{v}_i \perp \mathbf{n}_i^k$，勾股定理保证 $|\mathbf{n}_i^k + \Delta t\,\mathbf{v}_i| = \sqrt{1 + \Delta t^2 |\mathbf{v}_i|^2} \ge 1$，从而归一化投影步**严格压缩离散 Dirichlet 能量** $\mathcal{E}(\mathbf{n}_h^{k+1}) \le \mathcal{E}(\mathbf{n}_h^k + \Delta t\,\mathbf{v}_h)$，使当 $\theta \ge \frac{1}{2}$ 时格式对**任意时间步长 $\Delta t > 0$ 无条件能量稳定**！

> **【思路提示】**
> （2）这是计算几何分析中最优雅的保流形结构定理之一（Bartels–Prohl / Alouges）：在试探函数取 $\mathbf{w}_h = \mathbf{v}_h$ 时，当 $\theta \ge 1/2$ 立即由完全平方给出 $\mathcal{E}(\mathbf{n}_h^k + \Delta t\,\mathbf{v}_h) + \int |\mathbf{v}_h|^2\,\Delta t \le \mathcal{E}(\mathbf{n}_h^k)$；而切正交条件 $\mathbf{v}_i \cdot \mathbf{n}_i^k = 0$ 使中间步永远落在单位球面 $S^2$ 的**外部切平面上**（模长 $\ge 1$！），在二维锐角（Delaunay 非钝角）三角网格上，刚度矩阵非对角元非正（刚度矩阵为 M-矩阵），满足 $\frac{1}{2}\int |\nabla u_h|^2 = \frac{1}{2}\sum_{i<j} (-K_{ij})|u_i - u_j|^2$，故向单位球面的最近点收缩投影逐边缩短弦长 $| \mathbf{n}_i^{k+1} - \mathbf{n}_j^{k+1} | \le | (\mathbf{n}_i^k + \Delta t\mathbf{v}_i) - (\mathbf{n}_j^k + \Delta t\mathbf{v}_j) |$，一举证得无条件离散能量单调递减律！
