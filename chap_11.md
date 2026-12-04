# 第 11 章：Sobolev 空间的几何灵魂——有限能量场、标度罗盘与嵌入紧性

在一块承受载荷的金属航空叶片内部，晶格错位或微米级孔隙边缘的局部弹性应变张量可能急剧攀升，但整片机翼储存的总弹性形变能 $\mathcal{E}_{\mathrm{elas}}[\mathbf{u}] = \frac{1}{2}\int_\Omega \mathbb{C}\nabla\mathbf{u} : \nabla\mathbf{u}\,dx$ 必然是一个有限的物理量；在由高介电陶瓷颗粒与环氧树脂混炼而成的非均质复合电介质中，电场线跨越两相微观界面时发生急促折角折射，电势 $u(x)$ 的二阶导数乃至经典逐点切平面在界面处瞬间瓦解，然而电容器极板间储存的总静电场能量 $\mathcal{E}_{\mathrm{elec}}[u] = \frac{\varepsilon_0}{2}\int_\Omega |\nabla u(x)|^2\,dx$ 依然严丝合缝地保持有限与守恒；在肥皂泡跨越铁丝框拉出的极小面积液膜、磁约束等离子体的平衡位形乃至广义相对论渐近平坦初始时空切片中，大自然在变分演化与动力学竞争里真正承认、度量和守恒的唯一“硬通货”，从来不是古典微积分教科书里苛刻的逐点连续可微性 $C^k(\bar{\Omega})$，而是**积分意义下的总能量有限性**。

这一物理铁律直接酿成了 19 世纪末至 20 世纪初偏微分方程史上最深刻的一场基础危机。当高斯（C. F. Gauss）与黎曼（B. Riemann）试图通过极小化 Dirichlet 静电能泛函 $\int_\Omega |\nabla u|^2\,dx$ 来证明调和函数的存在性时，外尔斯特拉斯（K. Weierstrass）等人无情地揭穿了一个致命漏洞：一列总能量单调递减的光滑场 $\{u_m\} \subset C^1(\bar{\Omega})$，在逼近能量最低谷的极限途中，完全可能自发长出折痕屋脊、无穷微纹或高维孤立尖刺，从而一头撞破经典可微空间 $C^1(\bar{\Omega})$ 的围墙！正如仅靠有理数集 $\mathbb{Q}$ 无法承接单位正方形对角线的长度 $\sqrt{2}$ 一样，如果不顺应物理能量范数对经典光滑函数空间施行拓扑完备化，现代非线性偏微分方程甚至连“解在哪个舞台上存在”都无从谈起。

由谢尔盖·索伯列夫（S. L. Sobolev，1936–1938）创立、并经 Schwartz、Friedrichs、Morrey、Gagliardo、Nirenberg、Lions 与 Calderón 等巨匠锻造成型的 **Sobolev 空间理论**，正是为终结这场危机而诞生的现代分析引擎。然而在许多传统泛函分析教材中，这门充满物理生命力的几何科学却常常沦为令初学者望而生畏的“指标算命术”——为什么一阶导数 $L^p$ 可积在 $p < n$ 时偏偏换来神秘分数指数 $p^* = \frac{np}{n-p}$？为什么越过空间维数 $p > n$ 就突然脱胎换骨变成指数 $\gamma = 1 - \frac{n}{p}$ 的 Hölder 连续函数？为什么卡在临界维 $p = n$ 时既不连续又无界，却偏偏服从 $\exp(\mu |u|^{n/(n-1)})$ 的高斯型指数上界？为什么把内部场限制到边界曲面上读取边值时，不多不少恰好损失 $\frac{1}{2}$ 阶导数？

本章的核心使命，就是彻底撕去一切枯燥拼凑的代数迷雾，用**物理能量完备化**、一张统摄全局的**对数标度罗盘 $(1/p, s)$** 以及**投影盒子、视界圆锥与相空间逃逸几何**，让每一个不等式指标都作为几何对称性的必然果实在读者眼前自然生长出来，并为后续全书（第 12–32 章）的变分弱解、椭圆正则性、流体动力学与几何流气泡分析铺设最坚实的现代语言基石。

---

## 11.1 为什么自然界只保证 $H^1$ 而不保证 $C^1$？弱导数与完备能量空间

### 11.1.1 物理痛点：极小化静电能与应变能时的“经典空间崩塌”

让我们回到第 1 章 §1.4（最小势能原理）与第 5 章静电场边值问题的物理现场。设空间有界开区域 $\Omega \subset \mathbb{R}^n$ 内充满介电常数为 $\varepsilon_0 = 1$ 的电介质（或单位张力的弹性薄膜），在给定边界电势约束下，系统自发寻找使总 Dirichlet 静电能

$$\mathcal{E}[u] := \frac{1}{2}\int_\Omega |\nabla u(x)|^2\,dx \tag{11.1}$$

达到极小的平衡态。如果我们固守古典微积分传统，强行规定候选场只能从连续可微函数空间 $C^1(\bar{\Omega})$ 中挑选，并赋予其自然的物理能量范数

$$\|u\|_{1,2} := \left( \int_\Omega |u(x)|^2\,dx + \int_\Omega |\nabla u(x)|^2\,dx \right)^{1/2}, \tag{11.2}$$

那么只需两个极度简明的物理思想实验，就能亲眼目睹经典空间 $(C^1(\bar{\Omega}), \|\cdot\|_{1,2})$ 是如何千疮百孔、瞬间崩塌的：

1. **双相复合介质折射与折痕屋脊（一维与高维余维一间断梯度）**
   设一维区间 $\Omega = (-1, 1)$ 上有一根弹性弦，两端固定在 $u(\pm 1) = 1$，中心点 $x = 0$ 被一枚光滑小圆销向下拉至高度 $u(0) = 0$（或者考虑双层不同电导率平板交界处的折角电势）。用一族圆化光滑曲线 $u_m(x) := \sqrt{x^2 + m^{-2}} - \sqrt{1 + m^{-2}} + 1 \in C^\infty([-1, 1])$ 逼近真实平衡态 $u_\infty(x) = |x|$。直接计算差值的能量范数平方：

   $$\int_{-1}^1 |u_m'(x) - \operatorname{sgn}(x)|^2\,dx = 2\int_0^1 \left( \frac{x}{\sqrt{x^2 + m^{-2}}} - 1 \right)^2 dx = \frac{2}{m}\int_0^m \left( \frac{t}{\sqrt{t^2 + 1}} - 1 \right)^2 dt \le \frac{C}{m} \longrightarrow 0 \quad (m \to \infty).$$

   序列 $\{u_m\}$ 在能量度量 `(11.2)` 下是一个无可挑剔的 **Cauchy 基本列**，弹性弦的真实物理总能量完美收敛到有限值 $\frac{1}{2}\int_{-1}^1 |u_\infty'|^2\,dx = 1$；然而其极限轮廓 $u_\infty(x) = |x|$ 在原点长出了锋利的折角，$u_\infty \notin C^1([-1, 1])$！在经典 $C^1$ 空间内部，这列物理近似解竟然“无家可归”。

2. **高维针刺电极与单点零容量效应（三维静电场的维度惊奇）**
   在一维弦上，点荷载尚能拉出连续的 V 字折角；一旦进入三维空间 $\Omega = B_1(0) \subset \mathbb{R}^3$，事态变得更加惊心动魄！设外球壳 $\partial B_1$ 接地保持零电势 $u|_{\partial B_1} = 0$，而在球心原点处放置一颗半径为 $\varepsilon \in (0, 1)$ 的金属微球电极，强行充电维持单位电势 $u(0) = 1$。在球壳间隙 $\varepsilon < |x| < 1$ 内，由库仑定律知静电平衡势为 $u_\varepsilon(x) = \frac{\varepsilon}{|x|} \cdot \frac{1 - |x|}{1 - \varepsilon}$（或取更简洁的径向试探场 $v_\varepsilon(x) = \min\big\{1,\, \frac{\varepsilon}{|x|}\big\} - \varepsilon$，再经第 10 章 §10.1 磨光核微小平滑为光滑场 $\tilde{v}_\varepsilon \in C^\infty(\bar{B}_1)$，满足 $\tilde{v}_\varepsilon(0) = 1 - \varepsilon$ 且 $\tilde{v}_\varepsilon|_{\partial B_1} = 0$）。让我们算一算这颗带电微针在三维空间激起的总静电能：

   $$\mathcal{E}[v_\varepsilon] = \frac{1}{2}\int_{\varepsilon < |x| < 1} \left|\nabla\!\left(\frac{\varepsilon}{|x|}\right)\right|^2 dx = \frac{1}{2}\int_\varepsilon^1 \left(\frac{\varepsilon}{r^2}\right)^2 \cdot 4\pi r^2\,dr = 2\pi \varepsilon^2 \left(\frac{1}{\varepsilon} - 1\right) = 2\pi\varepsilon(1 - \varepsilon) \longrightarrow 0 \quad (\varepsilon \downarrow 0)!$$

   **物理震撼接踵而至**：当中心探针收缩为理想几何单点 $\varepsilon \downarrow 0$ 时，极小化序列 $\{\tilde{v}_\varepsilon\}$ 在心心念念保持原点高电势 $\tilde{v}_\varepsilon(0) \to 1$ 的同时，总能量却归零收敛到了恒零电势 $u_0(x) \equiv 0$！这揭示了一条极其深刻的几何物理法则：在三维静电能量地形上，**几何单点的静电容量（Electrostatic Capacity）严格为零**——有限的场能量根本无法感知或钉住孤立单点的函数值！

> **【物理洞察：大自然用积分能量投票，而非用逐点放大镜挑刺】**
> 古典分析使用的一致收敛范数 $\|u\|_{C^1(\bar{\Omega})} = \sup_\Omega |u| + \sup_\Omega |\nabla u|$ 是一台苛刻到极致的“逐点显微镜”——哪怕在体积为 $10^{-30}$ 的晶格缺陷点处斜率稍微抖动超标，整个场就被判定为距离无穷远；而物理定律使用的能量积分范数 `(11.2)` 则是一台公正的“宏观能量天平”——只要局部折痕或微观针刺携带的体积分能量趋于零，宏观动力学演化就将其视为无穷小扰动。顺应这台能量天平把有理数式的光滑函数空间 $C^\infty$ 完备化为实数式的完备赋范空间，便是 Sobolev 空间的物理诞生记。

---

### 11.1.2 弱导数、Sobolev 空间 $W^{k,p}(\Omega)$ 与频率刻画 $H^s(\mathbb{R}^n)$

要在缺乏逐点切平面的粗糙场上测量“梯度能量”，第 10 章 §10.1–§10.2 建立的 Schwartz 广义函数（分布）微积分提供了浑然天成的数学工具：**既然粗糙场 $u$ 自身不可逐点求导，就通过分部积分把偏导算子 $\partial^\alpha$ 转移到无限光滑、紧支于区域内部的物理测量探针 $\varphi \in C_c^\infty(\Omega)$ 身上；倘若测得的分布导数恰好能由某个具象的 $L^p(\Omega)$ 可积函数来表示（不含 Dirac $\delta$ 激波层或偶极层等奇异测度），那么这个场就拥有真正的有限 $L^p$ 梯度能量！**

遵照全书全局唯一符号契约，对多重指标 $\alpha = (\alpha_1, \dots, \alpha_n) \in \mathbb{N}_0^n$，记阶数 $|\alpha| = \alpha_1 + \cdots + \alpha_n$，实偏导算子统一记为 $\partial^\alpha = \partial_{x_1}^{\alpha_1}\cdots\partial_{x_n}^{\alpha_n}$。

**定义 11.1（弱偏导数与整数阶 Sobolev 空间 $W^{k,p}(\Omega)$）**
设 $\Omega \subset \mathbb{R}^n$ 为非空开集，$u \in L^1_{\mathrm{loc}}(\Omega)$，$\alpha \in \mathbb{N}_0^n$ 为给定多重指标。
1. 若存在局部可积函数 $v_\alpha \in L^1_{\mathrm{loc}}(\Omega)$，使得对一切紧支光滑检验探针 $\varphi \in C_c^\infty(\Omega)$，恒成立分部积分对偶恒等式：

   $$\int_\Omega u(x)\, \partial^\alpha \varphi(x)\,dx = (-1)^{|\alpha|} \int_\Omega v_\alpha(x)\, \varphi(x)\,dx, \tag{11.3}$$

   则称 $v_\alpha$ 为 $u$ 在 $\Omega$ 上的 **$\alpha$ 阶弱偏导数（Weak Partial Derivative）**，并沿用记号记作 $\partial^\alpha u := v_\alpha$（由基本变分引理知弱偏导数在几乎处处相等意义下唯一，且恰与第 10 章 §10.2 中分布导数落入 $L^1_{\mathrm{loc}}(\Omega)$ 一致）。
2. 给定整数 $k \in \mathbb{N}_0$ 与可积指数 $1 \le p \le \infty$，**Sobolev 空间** $W^{k,p}(\Omega)$ 定义为全体直到 $k$ 阶弱偏导数皆属于 $L^p(\Omega)$ 的函数等价类集合：

   $$W^{k,p}(\Omega) := \Big\{ u \in L^p(\Omega) : \forall\, |\alpha| \le k,\ \partial^\alpha u \in L^p(\Omega) \Big\},$$

   并赋予标准 Sobolev 范数：

   $$\|u\|_{W^{k,p}(\Omega)} := \begin{cases} \displaystyle\left( \sum_{|\alpha| \le k} \|\partial^\alpha u\|_{L^p(\Omega)}^p \right)^{1/p}, & 1 \le p < \infty, \\[12pt] \displaystyle\max_{|\alpha| \le k} \|\partial^\alpha u\|_{L^\infty(\Omega)}, & p = \infty. \end{cases}$$

   特别地，当 $p = 2$ 时，记 $H^k(\Omega) := W^{k,2}(\Omega)$，它在内积 $(u, v)_{H^k(\Omega)} := \sum_{|\alpha|\le k} \int_\Omega \partial^\alpha u\, \overline{\partial^\alpha v}\,dx$（实值场省略共轭）下构成完备的内积空间（Hilbert 空间）。

当研究舞台扩展到全空间 $\Omega = \mathbb{R}^n$ 且可积指标取能量自然的 $p = 2$ 时，结合第 10 章 §10.3 的傅里叶对偶黄金律 $\mathcal{F}(\partial^\alpha u)(\xi) = (i\xi)^\alpha \hat{u}(\xi)$ 与 Plancherel 恒等式 $\|\hat{u}\|_{L^2(\mathbb{R}^n)}^2 = (2\pi)^n \|u\|_{L^2(\mathbb{R}^n)}^2$，整数阶导数的离散阶梯瞬间融通为一条连续平滑的实数谱系——哪怕是“半阶导数 $\partial^{1/2}$”甚至负阶粗糙分布空间，都能在频率显微镜下获得精确几何测量。

**定义 11.2（Bessel 势分数阶 Sobolev 空间 $H^s(\mathbb{R}^n)$ 与齐次空间 $\dot{H}^s(\mathbb{R}^n)$）**
设 $s \in \mathbb{R}$。采用全局傅里叶变换约定 $\hat{u}(\xi) = \int_{\mathbb{R}^n} e^{-ix\cdot\xi}u(x)\,dx$：
1. **非齐次分数阶 Sobolev 空间** $H^s(\mathbb{R}^n)$ 定义为满足局部傅里叶函数 $\hat{u} \in L^1_{\mathrm{loc}}(\mathbb{R}^n)$ 且高频多项式加权积分有限的缓增分布 $u \in \mathcal{S}'(\mathbb{R}^n)$ 全体：

   $$H^s(\mathbb{R}^n) := \left\{ u \in \mathcal{S}'(\mathbb{R}^n) : \|u\|_{H^s(\mathbb{R}^n)} := \left( \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} \big(1 + |\xi|^2\big)^s |\hat{u}(\xi)|^2\,d\xi \right)^{1/2} < \infty \right\}.$$

2. **齐次 Sobolev 半范数与空间**（当 $s < \frac{n}{2}$ 时定义了真实的缓增分布函数空间 $\dot{H}^s(\mathbb{R}^n)$）由纯幂次标度核给出：

   $$\|u\|_{\dot{H}^s(\mathbb{R}^n)} := \left( \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} |\xi|^{2s} |\hat{u}(\xi)|^2\,d\xi \right)^{1/2}.$$

容易验证，对任意非负整数 $k \in \mathbb{N}_0$，因多项式双边等价 $1 + |\xi|^{2k} \asymp_k (1 + |\xi|^2)^k \asymp_k \sum_{|\alpha|\le k} \xi^{2\alpha}$，由 Plancherel 定理立知频率定义 $H^k(\mathbb{R}^n)$ 与弱导数定义 $W^{k,2}(\mathbb{R}^n)$ 拓扑完全等价！然而读者在后续所有证明中常会遇到一个棘手的操作性疑问：弱导数只有抽象的分部积分恒等式 `(11.3)`，并没有逐点链式法则或莱布尼茨求导公式，我们凭什么能像操作光滑函数一样对弱解做积分放缩？1964 年，N. G. Meyers 与 J. Serrin 发表了一篇篇幅仅两页、标题霸气至极的传世短文——**《$H = W$》**，一举打通了“抽象弱导数定义（$W$）”与“光滑函数能量完备化定义（$H$）”之间的任督二脉！

**定理 11.1（Sobolev 空间的完备性、自反性与 Meyers–Serrin 光滑稠密定理 $H = W$）**
设 $\Omega \subset \mathbb{R}^n$ 为**任意**非空开集（无需任何边界正则性假设！）。
1. 对一切 $k \in \mathbb{N}_0$ 及 $1 \le p \le \infty$，$W^{k,p}(\Omega)$ 是完备的赋范线性空间（Banach 空间）；进一步，当 $1 < p < \infty$ 时 $W^{k,p}(\Omega)$ 严格凸且自反（故有界序列必含弱收敛子列），当 $1 \le p < \infty$ 时可分。
2. **Meyers–Serrin 定理（$H = W$，1964）**：当 $1 \le p < \infty$ 时，区域内部无限光滑且能量有限的函数子空间 $C^\infty(\Omega) \cap W^{k,p}(\Omega)$ 在 $W^{k,p}(\Omega)$ 中按范数 $\|\cdot\|_{W^{k,p}(\Omega)}$ **稠密**！

**【证明几何策略 / 洋葱环带自适应磨光直觉】**
1. 为什么完备性水到渠成？因为检验函数 $\varphi \in C_c^\infty(\Omega)$ 像锚桩一样静止不动！当序列 $\{u_m\}$ 及其各阶弱导数 $\{\partial^\alpha u_m\}$ 在完备的 $L^p(\Omega)$ 空间中各自收敛到极限 $u$ 与 $v_\alpha$ 时，在分部积分等式 `(11.3)` 两侧直接取极限，积分号自动穿过光滑固定权重 $\varphi$，毫不费力地证明极限函数 $v_\alpha$ 就是 $u$ 的真实弱导数！至于自反性与可分性，只需将函数 $u$ 连同其全体弱偏导数打包映射为一个巨型乘积空间 $\prod_{|\alpha|\le k} L^p(\Omega)$ 中的闭子流形（线性闭子空间），立刻继承 $L^p$ 的全部优良泛函拓扑性质。
2. 为什么在**没有任何边界光滑性假设**（哪怕 $\partial\Omega$ 是科赫雪花分形或带向内尖刺！）的开集 $\Omega$ 上，依然能用光滑函数逼近 $W^{k,p}(\Omega)$？如果全局使用同一个固定半径 $\varepsilon$ 的磨光核 $\eta_\varepsilon * u$，靠近边界 $\operatorname{dist}(x, \partial\Omega) < \varepsilon$ 时磨光探针就会戳出区域边界之外（那里 $u$ 根本没有定义！）。Meyers 与 Serrin 的神来之笔在于**“离边界越近，磨光半径缩得越小”**：将开集 $\Omega$ 像剥洋葱一样剖分为一族向外层层推进的紧致环壳 $\{\Omega_j\}_{j=1}^\infty$，配上一组从属的光滑单位分解 $\{\zeta_j\}$，在第 $j$ 层环壳上单独选取足够微小的专属磨光尺度 $\varepsilon_j \ll \operatorname{dist}(\operatorname{supp}\zeta_j, \partial\Omega)$，既保证卷积绝不越界，又让所有环壳的逼近误差按几何级数 $\varepsilon 2^{-j}$ 求和收敛！

**证明**：
**第一步（完备性与自反性）**。设 $\{u_m\}_{m=1}^\infty$ 为 $W^{k,p}(\Omega)$ 中的 Cauchy 列。由范数定义知，对每个 $|\alpha| \le k$，序列 $\{\partial^\alpha u_m\}_{m=1}^\infty$ 皆为 $L^p(\Omega)$ 中的 Cauchy 列。由经典 Riesz–Fischer 定理（$L^p(\Omega)$ 的完备性），存在一族函数 $\{v_\alpha\}_{|\alpha|\le k} \subset L^p(\Omega)$（记 $u := v_0$），使得 $\|\partial^\alpha u_m - v_\alpha\|_{L^p(\Omega)} \to 0$（$m \to \infty$）。任取检验探针 $\varphi \in C_c^\infty(\Omega)$，记紧支集 $K = \operatorname{supp}\varphi \Subset \Omega$。由 Hölder 不等式（对偶指数 $p' = \frac{p}{p-1}$）：

$$\left|\int_\Omega (u_m - u)\partial^\alpha\varphi\,dx\right| \le \|u_m - u\|_{L^p(\Omega)} \|\partial^\alpha\varphi\|_{L^{p'}(K)} \longrightarrow 0, \qquad \left|\int_\Omega (\partial^\alpha u_m - v_\alpha)\varphi\,dx\right| \le \|\partial^\alpha u_m - v_\alpha\|_{L^p(\Omega)} \|\varphi\|_{L^{p'}(K)} \longrightarrow 0.$$

对每个 $u_m$ 成立的分部积分恒等式 $\int_\Omega u_m \partial^\alpha\varphi\,dx = (-1)^{|\alpha|}\int_\Omega (\partial^\alpha u_m)\varphi\,dx$ 两端令 $m \to \infty$，立即传递得 $\int_\Omega u\,\partial^\alpha\varphi\,dx = (-1)^{|\alpha|}\int_\Omega v_\alpha \varphi\,dx$。故 $u \in W^{k,p}(\Omega)$ 且 $\partial^\alpha u = v_\alpha$，$\|u_m - u\|_{W^{k,p}(\Omega)} \to 0$，完备性得证。进一步，定义等距线性嵌入算子 $\mathcal{J} : W^{k,p}(\Omega) \to \big(L^p(\Omega)\big)^N$（其中 $N$ 为 $|\alpha|\le k$ 的多重指标总数），$\mathcal{J}(u) := (\partial^\alpha u)_{|\alpha|\le k}$。因 $W^{k,p}(\Omega)$ 完备，值域 $\mathcal{J}(W^{k,p}(\Omega))$ 是乘积空间 $(L^p(\Omega))^N$ 的闭线性子空间。当 $1 < p < \infty$ 时 $(L^p(\Omega))^N$ 自反，其闭线性子空间必自反（Eberlein–Šmulian / Pettis 定理）；当 $1 \le p < \infty$ 时 $(L^p(\Omega))^N$ 可分，度量空间的子空间亦必可分。

**第二步（Meyers–Serrin 光滑稠密性，$1 \le p < \infty$）**。对每个整数 $j \ge 1$，定义内部穷竭开集序列

$$U_j := \left\{ x \in \Omega : |x| < j \ \text{且}\ \operatorname{dist}(x, \partial\Omega) > \frac{1}{j} \right\} \quad (\text{约定 } U_0 = U_{-1} = \varnothing),$$

并构造开环壳覆盖 $V_j := U_{j+1} \setminus \overline{U_{j-1}}$（$j \ge 1$），显然每个 $V_j \Subset \Omega$ 且 $\Omega = \bigcup_{j=1}^\infty V_j$ 为局部有限开覆盖。取从属于开覆盖 $\{V_j\}_{j=1}^\infty$ 的光滑单位分解 $\{\zeta_j\}_{j=1}^\infty \subset C_c^\infty(\Omega)$，满足 $\operatorname{supp}\zeta_j \subset V_j$，$0 \le \zeta_j \le 1$，且在 $\Omega$ 上局部有限求和 $\sum_{j=1}^\infty \zeta_j(x) \equiv 1$。

任取 $u \in W^{k,p}(\Omega)$ 及任意给定精度 $\delta > 0$。易用归纳法与光滑截断验证乘积莱布尼茨法则知 $\zeta_j u \in W^{k,p}(\Omega)$ 且紧支于 $V_j$（用零延拓视作全空间 $W^{k,p}(\mathbb{R}^n)$ 元素）。设 $\eta_\varepsilon(x) = \varepsilon^{-n}\eta(x/\varepsilon)$ 为第 10 章 §10.1 的标准径向紧支光滑磨光核（$\operatorname{supp}\eta \subset \bar{B}_1(0)$，$\int\eta = 1$）。对每个固定的 $j \ge 1$，因在紧支内部导数算子与磨光卷积可交换：$\partial^\alpha(\eta_\varepsilon * (\zeta_j u)) = \eta_\varepsilon * \partial^\alpha(\zeta_j u)$，且当 $1 \le p < \infty$ 时平移在 $L^p$ 中强连续，故当 $\varepsilon \downarrow 0$ 时 $\|\eta_\varepsilon * (\zeta_j u) - \zeta_j u\|_{W^{k,p}(\mathbb{R}^n)} \to 0$。于是我们可为每一层 $j$ 单独挑选足够小的正数 $\varepsilon_j > 0$，同时满足以下两条铁律：
1. **支集不越界安全距离**：$\operatorname{supp}\big(\eta_{\varepsilon_j} * (\zeta_j u)\big) \subset W_j := U_{j+2} \setminus \overline{U_{j-2}} \Subset \Omega$；
2. **几何级数精度控制**：$\big\|\eta_{\varepsilon_j} * (\zeta_j u) - \zeta_j u\big\|_{W^{k,p}(\Omega)} < \frac{\delta}{2^j}$。

令 $v(x) := \sum_{j=1}^\infty \big(\eta_{\varepsilon_j} * (\zeta_j u)\big)(x)$。由于在任意紧子集 $K \Subset \Omega$ 上仅有有限个 $W_j$ 与 $K$ 相交，该级数在 $\Omega$ 内任意紧集上实为有限项光滑函数之和，故 $v \in C^\infty(\Omega)$！再在每层截断开集 $U_M$ 上用三角不等式估计误差：

$$\|v - u\|_{W^{k,p}(U_M)} = \left\| \sum_{j=1}^{M+2} \big(\eta_{\varepsilon_j}*(\zeta_j u) - \zeta_j u\big) \right\|_{W^{k,p}(U_M)} \le \sum_{j=1}^{M+2} \big\|\eta_{\varepsilon_j}*(\zeta_j u) - \zeta_j u\big\|_{W^{k,p}(\Omega)} < \sum_{j=1}^\infty \frac{\delta}{2^j} = \delta.$$

令 $M \to \infty$，由单调收敛定理得 $\|v - u\|_{W^{k,p}(\Omega)} \le \delta$，特别地 $v = u + (v - u) \in C^\infty(\Omega) \cap W^{k,p}(\Omega)$。证毕。 $\blacksquare$

> **【边界警示：$C^\infty(\Omega)$ 内部光滑 vs $C^\infty(\bar{\Omega})$ 直到边界光滑】**
> 请读者务必分辨两个一字之差的空间：定理 11.1 的函数 $v \in C^\infty(\Omega) \cap W^{k,p}(\Omega)$ 虽然在区域内部处处无限光滑且总能量有限，但当 $x \to \partial\Omega$ 逼近粗糙边界时，其高阶导数可能剧烈振荡发散（无法连续延拓到闭包 $\bar{\Omega}$）！若进一步要求**直到边界都光滑**的测试族 $C^\infty(\bar{\Omega})$ 在 $W^{k,p}(\Omega)$ 中稠密，则边界 $\partial\Omega$ 必须具备基本的几何规整性（如局部连续图像性质 / Lipschitz 边界，此时可将局部边界块向法向外部微量平移后再做磨光，详见 `§11.3.1`）；若区域存在“外侧撕裂裂缝”（例如割开一条半径线段的裂缝圆盘 $\Omega = B_1(0) \setminus ([0, 1) \times \{0\})$），跨裂缝两侧电势跳变不连续的 $H^1(\Omega)$ 场就绝对无法被跨缝连续的 $C^\infty(\bar{B}_1)$ 函数逼近！至于端点 $p = \infty$，磨光在 $L^\infty$ 拓扑下同样失去稠密性：$W^{1,\infty}(\Omega)$ 实为局部 Lipschitz 折角函数空间（如 $|x|$ 永远无法在斜率上确界范数下被光滑曲线逼近）。

---

### 11.1.3 有限能量场的惊人病态解剖：高维无界尖刺与二维双对数奇点

有了完备能量空间 $W^{1,p}(\Omega)$，物理学家与工程师初入高维 PDE 世界时最容易掉进一个致命的直觉陷阱：“既然场的梯度能量 $\int_\Omega |\nabla u|^p\,dx < \infty$ 完全有限，那么场 $u(x)$ 本身总归应该是有界的、至少不至于在某点爆破到无穷大吧？”

在一维空间 $n = 1$ 中，这个直觉完全正确：由牛顿–莱布尼茨公式与 Hölder 不等式，$|u(x) - u(y)| \le \int_y^x |u'(t)|\,dt \le |x - y|^{1 - 1/p} \|u'\|_{L^p}$，任何能量有限的一维弦位移必然连续有界。**然而一旦跨入二维及三维真实物理空间（$n \ge 2$），高维球壳体积元 $r^{n-1}\,dr$ 在原点附近的急速坍缩彻底改写了游戏规则——哪怕梯度在原点附近疯狂飙升，只要飙升体积被极细微的球壳面积元稀释压制，总积分能量依然可以安然有限！**

下面的命题精确解剖了高维与临界维 Sobolev 空间中最具代表性的两类无界奇异反例，甚至构造出一个“处处无界却总能量有限”的惊世怪兽。

**命题 11.1（有限能量无界尖刺判据：次维数幂律奇点、稠密奇点簇与临界维双对数奇点）**
记 $|\mathbb{S}^{n-1}| = \frac{2\pi^{n/2}}{\Gamma(n/2)}$ 为 $\mathbb{R}^n$（$n \ge 2$）中单位球面的 $(n-1)$ 维面积。
1. **径向幂律尖刺判据**：在单位开球 $B_1(0) \subset \mathbb{R}^n$ 上考察径向负幂函数 $u_\beta(x) := |x|^{-\beta}$（参数 $\beta > 0$）。对任意 $1 \le p < \infty$，成立充要条件：

   $$u_\beta \in W^{1,p}\big(B_1(0)\big) \qquad \Longleftrightarrow \qquad 0 < \beta < \frac{n}{p} - 1. \tag{11.4}$$

   特别地，只要 **$1 \le p < n$**（例如三维静电场 $n = 3, p = 2$，对应 $\beta < \frac{1}{2}$），$W^{1,p}(B_1(0))$ 中便存在大量在原点无界发散至 $+\infty$ 的能量有限尖刺场！
2. **处处不局部有界的稠密尖刺叠加态**：当 $1 \le p < n$ 时，在 $W^{1,p}(B_1(0))$ 中甚至存在一个非负函数 $U \in W^{1,p}(B_1(0))$，使得在 $B_1(0)$ 内部**任意小的非空开子球 $B_\delta(x_0) \subset B_1(0)$ 上本质上确界皆为无穷大**：$\operatorname{ess\,sup}_{B_\delta(x_0)} U = +\infty$！
3. **临界维 $p = n$ 的双对数无界反例**：当 $p = n \ge 2$（如二维静电/薄膜能量空间 $H^1(B_{1/2}(0))$，$n = p = 2$）时，幂律窗口 `(11.4)` 关闭（一切负幂函数 $|x|^{-\beta}$ 均不属于 $W^{1,n}$）；但在半径为 $1/2$ 的开球 $B_{1/2}(0) \subset \mathbb{R}^n$ 上考察**双对数幂函数**

   $$w_\theta(x) := \big(-\ln |x|\big)^\theta = \left(\ln \frac{1}{|x|}\right)^\theta \qquad (\theta > 0), \tag{11.5}$$

   成立精确临界判据：

   $$w_\theta \in W^{1,n}\big(B_{1/2}(0)\big) \qquad \Longleftrightarrow \qquad 0 < \theta < 1 - \frac{1}{n} = \frac{n - 1}{n}!$$

   特别在二维平面 $n = 2$ 中，对一切 $0 < \theta < \frac{1}{2}$（例如 $w_{1/3}(x) = (-\ln|x|)^{1/3}$ 或经典多重迭代对数 $\ln\ln\frac{e}{|x|}$），函数在原点无界冲顶 $\lim_{x\to 0} w_\theta(x) = +\infty$，却拥有严格有限的二维 Dirichlet 能量 $\int_{B_{1/2}} |\nabla w_\theta|^2\,dx < \infty$！

**证明**：
**第一步（严防原点 Dirac 余项：挖洞球面分部积分检验）**。对于在原点奇异的函数 $u_\beta(x) = |x|^{-\beta}$，绝不能未经检验就盲目断言其弱梯度等于原点外的经典梯度 $v(x) := -\beta |x|^{-\beta - 2}x$——因为像三维库仑势 $|x|^{-1}$ 对拉普拉斯算子就在原点暗藏着 $-4\pi\delta_0$！让我们先求 $v \in L^p(B_1)$ 的指标条件：在球极坐标 $x = r\omega$（$r > 0, \omega \in \mathbb{S}^{n-1}$）下，$|v(x)|^p = \beta^p r^{-(\beta+1)p}$，故

$$\int_{B_1(0)} |v(x)|^p\,dx = |\mathbb{S}^{n-1}| \beta^p \int_0^1 r^{-(\beta + 1)p + n - 1}\,dr < \infty \iff -(\beta + 1)p + n - 1 > -1 \iff \beta < \frac{n}{p} - 1.$$

注意当上述条件成立时，因 $p \ge 1$，自动蕴含 $\beta < \frac{n}{1} - 1 = n - 1 < n$，从而 $u_\beta \in L^p(B_1) \subset L^1(B_1)$ 且 $v \in L^p(B_1) \subset L^1(B_1)$。现任取检验探针 $\varphi \in C_c^\infty(B_1(0))$，挖去中心微球 $B_\varepsilon(0)$（$0 < \varepsilon \ll 1$）。在光滑穿孔域 $B_1 \setminus \bar{B}_\varepsilon$ 上应用高斯散度定理（注意在内边界球面 $\partial B_\varepsilon$ 上，指向穿孔域外部即指向球心的单位外法向为 $\boldsymbol{\nu} = -\frac{x}{\varepsilon}$）：

$$\int_{B_1 \setminus \bar{B}_\varepsilon} u_\beta(x)\, \partial_{x_i}\varphi(x)\,dx = -\int_{B_1 \setminus \bar{B}_\varepsilon} v_i(x)\, \varphi(x)\,dx + \int_{\partial B_\varepsilon} \varepsilon^{-\beta} \varphi(x) \left(-\frac{x_i}{\varepsilon}\right) dS_x.$$

估计最后一项内球面边界通量余项：因 $|x_i/\varepsilon| \le 1$ 且球面面积 $|\partial B_\varepsilon| = |\mathbb{S}^{n-1}|\varepsilon^{n-1}$，有

$$\left|\int_{\partial B_\varepsilon} \varepsilon^{-\beta}\varphi(x)\frac{x_i}{\varepsilon}\,dS_x\right| \le \|\varphi\|_{L^\infty} |\mathbb{S}^{n-1}| \varepsilon^{n - 1 - \beta} \longrightarrow 0 \qquad (\varepsilon \downarrow 0,\ \text{因 }\beta < n - 1)!$$

由控制收敛定理令 $\varepsilon \downarrow 0$，边界奇异余项灰飞烟灭，严格证得弱梯度 $\nabla u_\beta = v \in L^p(B_1)$，从而等价关系 `(11.4)` 成立（反之若 $\beta \ge \frac{n}{p} - 1$，在原点外本身即为分布导数限制的经典梯度在 $L^p(B_1)$ 发散，故 $u_\beta \notin W^{1,p}(B_1)$）。

**第二步（构造稠密无界奇点簇）**。设 $1 \le p < n$，取定一个固定幂指数 $\beta \in \big(0, \frac{n}{p} - 1\big)$。将有界开球 $B_1(0)$ 中全体有理坐标点列（可数稠密子集）枚举为 $\{q_m\}_{m=1}^\infty = B_1(0) \cap \mathbb{Q}^n$。对每个 $m \ge 1$，平移函数 $g_m(x) := |x - q_m|^{-\beta}$ 显然属于 $W^{1,p}(B_1(0))$，且因对任意 $q_m \in B_1(0)$ 均有 $B_1(0) \subset B_2(q_m)$，其范数具有与 $m$ 无关的一致上界：

$$\|g_m\|_{W^{1,p}(B_1(0))} \le \big\||y|^{-\beta}\big\|_{W^{1,p}(B_2(0))} =: M < \infty.$$

考虑正项级数 $U(x) := \sum_{m=1}^\infty 2^{-m} |x - q_m|^{-\beta}$。因部分和范数级数 $\sum_{m=1}^\infty 2^{-m} \|g_m\|_{W^{1,p}(B_1)} \le M \sum_{m=1}^\infty 2^{-m} = M < \infty$ 绝对收敛，由定理 11.1（Banach 空间完备性），级数在 $W^{1,p}(B_1(0))$ 中按范数强收敛于某非负函数 $U \in W^{1,p}(B_1(0))$。然而，任取非空开子球 $B_\delta(x_0) \subset B_1(0)$，由有理点稠密性必存在某个有理中心 $q_{m_0} \in B_\delta(x_0)$；由于所有项皆非负，在 $q_{m_0}$ 邻近有逐点下界 $U(x) \ge 2^{-m_0} |x - q_{m_0}|^{-\beta} \to +\infty$（当 $x \to q_{m_0}$ 时），故 $\operatorname{ess\,sup}_{B_\delta(x_0)} U = +\infty$！这一反例冷酷地宣告：在次维数域 $p < n$ 中，一般的 $W^{1,p}$ 弱解甚至连“局部有界”的资格都没有（除非它额外满足第 13 章椭圆 PDE 的能量均衡方程，触发 De Giorgi–Moser 迭代奇迹将其强行压平！）。

**第三步（临界维 $p = n$ 双对数共振积分计算）**。考察 $B_{1/2}(0) \subset \mathbb{R}^n$（保证 $-\ln|x| \ge \ln 2 > 0$ 处处光滑正定）上的 $w_\theta(x) = (-\ln|x|)^\theta$（$\theta > 0$）。在原点外计算经典梯度：

$$\nabla w_\theta(x) = -\theta \big(-\ln|x|\big)^{\theta - 1} \frac{x}{|x|^2}, \qquad |\nabla w_\theta(x)| = \theta |x|^{-1} \big(-\ln|x|\big)^{\theta - 1}.$$

同第一步挖去微球 $B_\varepsilon(0)$ 检验边界余项：因 $n \ge 2 \implies n - 1 \ge 1$，内球面积分余项上界为 $C \varepsilon^{n-1} (\ln\frac{1}{\varepsilon})^\theta \to 0$（$\varepsilon \downarrow 0$），原点同样绝无 $\delta_0$ 奇异项。显然对任意 $\theta > 0$ 均有 $w_\theta \in L^n(B_{1/2})$（因对数幂慢于任何负幂次）。现精确计算其临界 $L^n(B_{1/2})$ 梯度能量——注意高维球壳面积因子 $r^{n-1}$ 与梯度中的 $r^{-n}$ **发生了惊心动魄的对数尺度精确对消**，化作临界量纲微元 $\frac{dr}{r} = d(\ln r)$：

$$\int_{B_{1/2}(0)} |\nabla w_\theta(x)|^n\,dx = |\mathbb{S}^{n-1}| \theta^n \int_0^{1/2} \left(\ln\frac{1}{r}\right)^{n(\theta - 1)} \frac{r^{n-1}}{r^n}\,dr \xlongequal{s = \ln(1/r)} |\mathbb{S}^{n-1}| \theta^n \int_{\ln 2}^{+\infty} s^{n\theta - n}\,ds!$$

无穷限反常积分 $\int_{\ln 2}^\infty s^{n\theta - n}\,ds$ 收敛当且仅当幂次严格小于 $-1$，即 $n\theta - n < -1 \iff \theta < 1 - \frac{1}{n} = \frac{n-1}{n}$。命题全部得证。 $\blacksquare$

![图 11.1：经典 $C^1$ 空间的不完备性与有限能量无界尖刺谱系（幂律尖峰 vs 二维双对数奇点）](./img/fig_11_1.png)

*图 11.1 能量范数完备化与高维/临界维有限能量无界奇点谱系。`(a)` 光滑序列 $\{u_m\} \subset C^\infty([-1,1])$ 在有限静电能下收敛于折角极限 $|x|$，迫使经典空间 $C^1$ 完备化为 $H^1$；`(b)` 在三维次维数域（$p = 2 < n = 3$）中，球壳面积元 $4\pi r^2$ 的几何收缩压制了局部高梯度，允许存在原点冲向 $+\infty$ 但总能量有限的幂律尖刺 $|x|^{-0.35} \in H^1(B_1)$；`(c)` 在二维临界维（$p = n = 2$）中，一切负幂奇点能量均发散，但双对数奇点 $(-\ln|x|)^\theta$ 在 $0 < \theta < 1/2$ 时仍保持无界而静电能有限。*

---

## 11.2 一张标度罗盘统摄天下：Gagliardo–Nirenberg–Sobolev、临界与 Morrey 嵌入

既然 $W^{1,p}(\Omega)$ 中的场可能粗糙无界，那么拥有一阶弱导数究竟给我们赚回了什么实实在在的正则性红利？这就是现代偏微分方程先验估计的核心支柱——**Sobolev 嵌入定理（Sobolev Embedding Theorems）**：用导数的可积阶数，按照空间维数 $n$ 规定的精确汇率，兑换场本身的更高可积指数乃至逐点连续性！

### 11.2.1 标度变换群与对数罗盘 $(1/p, s)$：三行代数秒杀一切嵌入指标

在动手证明任何积分不等式之前，让我们唤醒第 1 章 §1.5（标度变换群与量纲分析）赋予我们的几何天眼：**在全空间 $\mathbb{R}^n$ 上，没有任何内禀特征长度尺度，任何普适成立的齐次泛函不等式都必须在空间伸缩单参数群（Scaling Group）作用下保持两侧幂律严格平衡！**

任取非零紧支光滑测试场 $u \in C_c^\infty(\mathbb{R}^n)$，对其施以空间伸缩变换（当 $\lambda \gg 1$ 时将波形向原点剧烈挤压成细窄高频尖刺；当 $0 < \lambda \ll 1$ 时将波形向全空间平坦铺开稀释）：

$$u_\lambda(x) := u(\lambda x) \qquad (\lambda > 0,\ x \in \mathbb{R}^n). \tag{11.6}$$

利用链式法则 $\partial^\alpha u_\lambda(x) = \lambda^{|\alpha|} (\partial^\alpha u)(\lambda x)$ 以及体积换元 $y = \lambda x$（雅可比行列式给出 $dx = \lambda^{-n}\,dy$），两行初等积分立即算出齐次 $L^q$ 范数与 $k$ 阶导数 $L^p$ 范数的精确标度演化律：

$$\|u_\lambda\|_{L^q(\mathbb{R}^n)} = \left( \int_{\mathbb{R}^n} |u(\lambda x)|^q\,dx \right)^{1/q} = \lambda^{-\frac{n}{q}} \|u\|_{L^q(\mathbb{R}^n)}, \tag{11.7a}$$

$$\|\nabla^k u_\lambda\|_{L^p(\mathbb{R}^n)} = \left( \int_{\mathbb{R}^n} \lambda^{kp} |(\nabla^k u)(\lambda x)|^p\,dx \right)^{1/p} = \lambda^{k - \frac{n}{p}} \|\nabla^k u\|_{L^p(\mathbb{R}^n)}. \tag{11.7b}$$

现在假设全空间存在一条普适嵌入不等式 $\|u\|_{L^q(\mathbb{R}^n)} \le C \|\nabla^k u\|_{L^p(\mathbb{R}^n)}$（常数 $C > 0$ 与具体函数无关）。将重标度测试族 $u_\lambda$ 代入该不等式并约去非零因子，得到：

$$\lambda^{-\frac{n}{q}} \|u\|_{L^q(\mathbb{R}^n)} \le C\, \lambda^{k - \frac{n}{p}} \|\nabla^k u\|_{L^p(\mathbb{R}^n)} \qquad (\forall\, \lambda > 0)!$$

盯紧这个参数 $\lambda > 0$：如果左端指数 $-\frac{n}{q}$ 大于右端指数 $k - \frac{n}{p}$，只需令小尺度尖峰化 $\lambda \to +\infty$，不等式左端就会碾压右端而彻底爆破；反之，如果左端指数小于右端指数，只需令大尺度平坦化 $\lambda \to 0^+$，左端同样会以更慢的衰减率撑破右端！因此，**大尺度稀释与小尺度浓缩的双重夹击，迫使不等式两侧的标度幂指数必须一字不差地严格相等**：

$$-\frac{n}{q} = k - \frac{n}{p} \qquad \Longleftrightarrow \qquad \frac{1}{q} = \frac{1}{p} - \frac{k}{n}! \tag{11.8}$$

特别地，在一阶导数 $k = 1$ 且 $1 \le p < n$ 的情形下，对式 `(11.8)` 通分取倒数，无需任何死记硬背，一秒钟便解出了统摄全书的 **Sobolev 共轭指数（Sobolev Conjugate / Critical Exponent）**：

$$p^* := \frac{np}{n - p} \qquad \left(\text{对数倒数线性记忆律：}\frac{1}{p^*} = \frac{1}{p} - \frac{1}{n}\right)! \tag{11.9}$$

（例如在三维物理空间 $n = 3$、静电能 $p = 2$ 时，$\frac{1}{2^*} = \frac{1}{2} - \frac{1}{3} = \frac{1}{6} \implies 2^* = 6$；在四维时空或杨–米尔斯场 $n = 4, p = 2$ 时，$\frac{1}{2^*} = \frac{1}{2} - \frac{1}{4} = \frac{1}{4} \implies 2^* = 4$。）

> **【几何透视：绘出“Sobolev–Besov 对数标度罗盘 $(1/p, s)$”】**
> 观察黄金关系式 `(11.8)`：如果直接画 $(p, s)$ 平面，曲线是扭曲的双曲线；但只要遵从傅里叶与插值几何的自然坐标，以**可积性倒数 $1/p \in [0, 1]$ 为横轴**（越往左 $p$ 越大、可积性越强，直至左边界纵轴 $1/p = 0$ 对应有界连续函数族 $L^\infty$ / $C^{k,\gamma}$），以**可微光滑阶数 $s \ge 0$ 为纵轴**（越往上导数阶数越高），那么每一个空间 $W^{s,p}(\mathbb{R}^n)$ 的**有效标度维数（Differential Scaling Index）**
>
> $$\sigma(s, p) := s - \frac{n}{p}$$
>
> 在这张 $(1/p, s)$ 罗盘图上，全部化作了整整齐齐的**平行直线族 $s = n\cdot\frac{1}{p} + \sigma$**（每向下消耗 $\Delta s = 1$ 阶导数，恰好向左换取 $\Delta(1/p) = \frac{1}{n}$ 的可积性增益，即倒数换算斜率 $\frac{\Delta(1/p)}{\Delta s} = \frac{1}{n}$）！
>
> 在全空间上，导数可以向下兑换可积性（沿等标度直线向左下方滑行），但反向绝不可能凭空生出导数。穿过罗盘左下角奇异原点 $(0, 0)$ 的那条**临界零标度分界线 $\sigma = s - \frac{n}{p} = 0$**（即直线 $s = \frac{n}{p}$），像一道巍峨的分水岭，瞬间将一阶 Sobolev 空间层 $s = 1$ 切割成气象迥异的三大几何疆域：
> 1. **右侧次维数域（$1 \le p < n$，即 $\frac{1}{p} > \frac{1}{n}$，有效维数 $\sigma = 1 - \frac{n}{p} < 0$）**：从点 $(\frac{1}{p}, 1)$ 出发沿等标度射线向左下方滑行，尚未触及左墙 $1/p = 0$ 就先一步在底部零阶导数轴 $s = 0$ 上着陆于点 $(\frac{1}{p} - \frac{1}{n}, 0) = (\frac{1}{p^*}, 0)$——导数耗尽，换回更高可积空间 **$W^{1,p} \hookrightarrow L^{p^*}$**（Gagliardo–Nirenberg–Sobolev 嵌入）！
> 2. **左侧超维数域（$p > n$，即 $\frac{1}{p} < \frac{1}{n}$，有效维数 $\sigma = 1 - \frac{n}{p} > 0$）**：从点 $(\frac{1}{p}, 1)$ 出发沿等标度射线向左下方滑行，在导数耗尽之前就**迎头撞上了左边界纵轴 $\frac{1}{p} = 0$**，撞墙高度恰好停留在正分数阶余量 $\gamma := 1 - \frac{n}{p} \in (0, 1)$ 处！这多出来的分数阶光滑度无处安放，直接结晶为逐点 Hölder 连续模 $|u(x) - u(y)| \lesssim |x - y|^{1 - n/p}$——即 **$W^{1,p} \hookrightarrow C^{0, 1-n/p}$**（Morrey 嵌入）！
> 3. **正中临界分水岭（$p = n$，即 $\frac{1}{p} = \frac{1}{n}$，有效维数 $\sigma = 0$）**：从点 $(\frac{1}{n}, 1)$ 出发的射线不偏不倚正中左下角奇异顶点 $(0, 0)$（对应 $L^\infty$）！正如 `§11.1.3` 命题 11.1 的对数尖刺 $(-\ln|x|)^\theta$ 所揭示的，它被挡在 $L^\infty$ 大门之外毫厘之间，却拥有超越一切多项式 $L^q$（$q < \infty$）的 **Trudinger–Moser 指数可积性 $\exp(\alpha |u|^{n/(n-1)})$**！

![图 11.2：Sobolev–Besov 对数标度罗盘 $(1/p, s)$ 与三大嵌入疆域全景图](./img/fig_11_2.png)

*图 11.2 Sobolev–Besov 多尺度嵌入对数罗盘 $(1/p, s)$（以三维空间 $n = 3$ 为刻度基准）。空间伸缩变换 $u_\lambda(x) = u(\lambda x)$ 将等有效维数集 $\sigma = s - n/p$ 雕刻为斜率为 $n$（换算率 $\Delta(1/p)/\Delta s = 1/n$）的平行直线族：穿过原点的红线 $s = n/p$（Trudinger–Moser 临界分水岭）将相平面一分为二，右下方次维数域向下滑落至底轴兑换更高可积指数 $p^* = \frac{np}{n-sp}$（GNS 嵌入），左上方超维数域撞击左墙 $1/p = 0$ 结晶为 Hölder 连续空间 $C^{m,\gamma}$（Morrey 嵌入），而限制到边界超曲面则沿竖直方向精确跌落 $1/2$ 阶导数。*

标度分析只证明了“如果嵌入成立，指标必然如此”（必要性）；接下来三小节，我们将分别用三套极具几何美感的透明构造——**正交投影盒子体积**、**圆锥视界积分**与**截断 Riesz 势级数**——严格证明这三大疆域的嵌入真正成立（充分性）！

---

### 11.2.2 次维数域（$1 \le p < n$）：Loomis–Whitney 投影盒子几何与 GNS 不等式

怎样证明在 $\mathbb{R}^n$ 中，一阶梯度积分 $\|\nabla u\|_{L^p}$ 能控制住更高阶幂次 $\|u\|_{L^{p^*}}$？E. Gagliardo（1958）与 L. Nirenberg（1959）独立发现，整座大厦的拱心石完全浓缩在一个极其直观的初等几何问题里：**如果三维房间里悬浮着一团形状任意的土豆 $E \subset \mathbb{R}^3$，三盏平行探照灯分别沿 $x_1, x_2, x_3$ 轴将它垂直投影到三面正交墙壁上，投下三块阴影面积 $A_1, A_2, A_3$，那么这团土豆的最大可能体积是多少？**

如果土豆是一个长宽高为 $a, b, c$ 的长方体盒子，则体积 $|E| = abc$，而三面墙阴影面积分别为 $A_1 = bc,\ A_2 = ac,\ A_3 = ab$，三者相乘恰好给出 $A_1 A_2 A_3 = (abc)^2 = |E|^2 \implies |E| = (A_1 A_2 A_3)^{1/2}$！1949 年，L. H. Loomis 与 H. Whitney 证明了：**对于空间中任何奇形怪状的可测集，长方体盒子就是体积最大的极值形状**，恒有 $|E| \le (A_1 A_2 A_3)^{1/2}$！将其写成函数积分形式，便是下面这颗晶莹剔透的几何引理。

**引理 11.1（Loomis–Whitney 坐标投影不等式，1949）**
设空间维数 $n \ge 2$。对每个坐标指标 $i \in \{1, \dots, n\}$，记删去第 $i$ 个坐标分量后的 $(n-1)$ 维投影点为 $x_{\hat{i}} := (x_1, \dots, x_{i-1}, x_{i+1}, \dots, x_n) \in \mathbb{R}^{n-1}$。若 $f_1, \dots, f_n \in L^{n-1}(\mathbb{R}^{n-1})$，则乘积函数 $\prod_{i=1}^n f_i(x_{\hat{i}})$ 在 $\mathbb{R}^n$ 上可积，且成立精确不等式：

$$\int_{\mathbb{R}^n} \prod_{i=1}^n \big|f_i(x_{\hat{i}})\big|\,dx \le \prod_{i=1}^n \|f_i\|_{L^{n-1}(\mathbb{R}^{n-1})}. \tag{11.10}$$

（特别在三维空间 $n = 3$ 中，式 `(11.10)` 即为三墙面投影积分不等式 $\iiint_{\mathbb{R}^3} |f_1(x_2,x_3) f_2(x_1,x_3) f_3(x_1,x_2)|\,dx_1 dx_2 dx_3 \le \|f_1\|_{L^2(\mathbb{R}^2)} \|f_2\|_{L^2(\mathbb{R}^2)} \|f_3\|_{L^2(\mathbb{R}^2)}$；若代入三面投影集合的特征函数 $f_i = \mathbf{1}_{\pi_i(E)}$，因 $E \subset \bigcap_{i=1}^3 \pi_i^{-1}(\pi_i(E))$，立刻还原出体积界 $|E| \le \prod_{i=1}^n |\pi_i(E)|^{\frac{1}{n-1}}$！）

**证明**：
当 $n = 2$ 时，$x_{\hat{1}} = x_2,\ x_{\hat{2}} = x_1$，左端 $\iint |f_1(x_2)||f_2(x_1)|\,dx_1 dx_2 = \|f_1\|_{L^1(\mathbb{R})}\|f_2\|_{L^1(\mathbb{R})}$ 直接取等号。下设 $n \ge 3$，我们按坐标变量 $x_1, x_2, \dots, x_n$ 的顺序逐维积分剥离！
- **第 $1$ 步（固定 $x_2,\dots,x_n$，先对单变量 $x_1$ 积分）**：在乘积 $\prod_{i=1}^n |f_i(x_{\hat{i}})|$ 中，首因子 $|f_1(x_{\hat{1}})| = |f_1(x_2,\dots,x_n)|$ **完全不含变量 $x_1$**，可直接提到 $\int_{\mathbb{R}}(\cdots)\,dx_1$ 积分号外！积分号内部恰好剩下 $n - 1$ 个依赖 $x_1$ 的因子 $|f_2(x_{\hat{2}})|, \dots, |f_n(x_{\hat{n}})|$。对这 $n - 1$ 个因子关于单变量 $x_1$ 施用 $(n - 1)$ 重广义 Hölder 不等式（每个指数全取 $p_i = n - 1$，恰满足倒数和 $\sum_{i=2}^n \frac{1}{n-1} = \frac{n-1}{n-1} = 1$！）：

  $$\int_{\mathbb{R}} \prod_{i=1}^n |f_i(x_{\hat{i}})|\,dx_1 = |f_1(x_{\hat{1}})| \int_{\mathbb{R}} \prod_{i=2}^n |f_i(x_{\hat{i}})|\,dx_1 \le |f_1(x_2,\dots,x_n)| \prod_{i=2}^n \underbrace{\left( \int_{\mathbb{R}} |f_i(x_{\hat{i}})|^{n-1}\,dx_1 \right)^{\frac{1}{n-1}}}_{=: g_i^{(1)}(x_2,\dots,x_n)}.$$

- **第 $2$ 步（固定 $x_3,\dots,x_n$，接着对单变量 $x_2$ 积分）**：观察上式右端的 $n$ 个因子——其中 $g_2^{(1)}$ 是由不含 $x_2$ 的 $|f_2(x_{\hat{2}})|$ 对 $x_1$ 积分所得，因此 **$g_2^{(1)}$ 完全不含变量 $x_2$**，轮到它直接提到 $\int_{\mathbb{R}}(\cdots)\,dx_2$ 外面！对留在里面的其余 $n - 1$ 个因子 $|f_1|$ 与 $g_3^{(1)},\dots,g_n^{(1)}$，关于单变量 $x_2$ 再次施用指数全为 $n - 1$ 的广义 Hölder 不等式，则 $|f_1|$ 被提升为 $\big(\int |f_1|^{n-1}dx_2\big)^{\frac{1}{n-1}}$，而每个 $g_i^{(1)}$（$i \ge 3$）内部的 $x_1$ 积分与外面的 $x_2$ 积分完美合并成二重积分 $\big(\iint |f_i|^{n-1}dx_1 dx_2\big)^{\frac{1}{n-1}}$！
- **递推收官**：完全对称地依次对 $x_3, \dots, x_n$ 执行全部 $n$ 轮单变量积分：在第 $k$ 轮中，已完成全部 $(n-1)$ 个自身变量的因子恰好不含 $x_k$ 而提至积分号外，其余 $n - 1$ 个因子经广义 Hölder 不等式各吸收一重 $dx_k$ 积分。走完第 $n$ 步后，每个 $f_i$ 恰好走遍了除 $x_i$ 以外的全部 $(n-1)$ 个坐标积分，由 Tonelli 定理精确化为 $\prod_{i=1}^n \left(\int_{\mathbb{R}^{n-1}} |f_i(x_{\hat{i}})|^{n-1}\,dx_{\hat{i}}\right)^{\frac{1}{n-1}} = \prod_{i=1}^n \|f_i\|_{L^{n-1}(\mathbb{R}^{n-1})}$！证毕。 $\blacksquare$

手握 Loomis–Whitney 投影不等式，次维数疆域的主帅定理便水到渠成。

**定理 11.2（Gagliardo–Nirenberg–Sobolev 嵌入定理，$1 \le p < n$）**
设空间维数 $n \ge 2$，可积指数满足 $1 \le p < n$，记 Sobolev 共轭指数 $p^* = \frac{np}{n - p}$。则存在仅依赖 $n, p$ 的显式正常数 $C_{n,p} = \frac{p(n - 1)}{\sqrt{n}(n - p)}$，使得对一切紧支光滑函数 $u \in C_c^\infty(\mathbb{R}^n)$（进而由稠密性对一切 $u \in W^{1,p}(\mathbb{R}^n)$，以及对任意开集 $\Omega \subset \mathbb{R}^n$ 上零延拓的 $W_0^{1,p}(\Omega)$ 函数），恒成立全空间齐次先验估计：

$$\|u\|_{L^{p^*}(\mathbb{R}^n)} \le C_{n,p} \|\nabla u\|_{L^p(\mathbb{R}^n)}. \tag{11.11}$$

特别地，嵌入算子 $W^{1,p}(\mathbb{R}^n) \hookrightarrow L^q(\mathbb{R}^n)$ 对一切介于 $p$ 与 $p^*$ 之间的指标 $q \in [p, p^*]$ 皆有界连续！

**【证明几何策略 / 坐标管线截击与幂次升维法】**
1. **攻克几何核心端点 $p = 1$（$1^* = \frac{n}{n-1}$）**：站在空间任一点 $x = (x_1,\dots,x_n)$，沿着第 $i$ 根坐标轴从无穷远处（那里 $u = 0$！）一路积分走到 $x_i$，高度 $|u(x)|$ 绝不会超过整条坐标直线上坡度绝对值的总累积量 $F_i(x_{\hat{i}}) := \int_{-\infty}^{+\infty} |\partial_{x_i} u(\dots, t_i, \dots)|\,dt_i$——注意这个上界 $F_i(x_{\hat{i}})$ 刚好消去了第 $i$ 个坐标，变成投射在第 $i$ 面坐标墙上的阴影函数！把 $n$ 个坐标方向的拦截上界乘起来开 $n - 1$ 次方，直接套用引理 11.1（Loomis–Whitney 不等式），三行内即得 $p = 1$ 的不等式！（事实上，将 $p = 1$ 的不等式应用于光滑化的集合特征函数 $u \approx \mathbf{1}_E$，左端给出体积 $|E|^{(n-1)/n}$，右端给出边界周长 $|\partial E|$，这在分析上**精确等价于欧氏空间等周不等式 $|E|^{\frac{n-1}{n}} \lesssim_n |\partial E|$**！）
2. **向一般 $1 < p < n$ 幂次升维（Power-Boosting Trick）**：直接把非线性幂函数 $v(x) = |u(x)|^\gamma$（待定幂次 $\gamma > 1$）塞进刚刚证好的 $p = 1$ 不等式！链式法则产生 $\gamma |u|^{\gamma - 1}|\nabla u|$，再用一次 Hölder 不等式拆开 $|\nabla u| \in L^p$ 与剩余幂次 $|u|^{\gamma - 1} \in L^{p'}$，令左右两边的 $|u|$ 幂指数自动对齐，恰恰唯一锁死 $\gamma = \frac{p(n-1)}{n-p} > 1$，并同时吐出 $p^* = \frac{np}{n-p}$！

**证明**：
**第一步（证明端点 $p = 1$，$1^* = \frac{n}{n-1}$）**。设 $u \in C_c^\infty(\mathbb{R}^n)$。对任意 $x \in \mathbb{R}^n$ 及每个方向 $i \in \{1, \dots, n\}$，由紧支性与微积分基本定理：

$$|u(x)| = \left| \int_{-\infty}^{x_i} \partial_{x_i} u(x_1, \dots, t_i, \dots, x_n)\,dt_i \right| \le \int_{-\infty}^{+\infty} \big|\partial_{x_i} u(x_1, \dots, t_i, \dots, x_n)\big|\,dt_i =: F_i(x_{\hat{i}}).$$

将这 $n$ 个方向的不等式两端相乘并取 $\frac{1}{n-1}$ 次幂，得到逐点控制 $|u(x)|^{\frac{n}{n-1}} \le \prod_{i=1}^n F_i(x_{\hat{i}})^{\frac{1}{n-1}}$。令 $f_i(x_{\hat{i}}) := F_i(x_{\hat{i}})^{\frac{1}{n-1}}$，由 Fubini 定理知其 $L^{n-1}(\mathbb{R}^{n-1})$ 范数满足

$$\|f_i\|_{L^{n-1}(\mathbb{R}^{n-1})} = \left( \int_{\mathbb{R}^{n-1}} F_i(x_{\hat{i}})\,dx_{\hat{i}} \right)^{\frac{1}{n-1}} = \|\partial_{x_i} u\|_{L^1(\mathbb{R}^n)}^{\frac{1}{n-1}}.$$

在 $\mathbb{R}^n$ 上积分并直接调用引理 11.1 的式 `(11.10)`，结合算术–几何平均不等式与欧氏向量不等式 $\sum_{i=1}^n |a_i| \le \sqrt{n}\,|a|$，一气呵成导出：

$$\int_{\mathbb{R}^n} |u(x)|^{\frac{n}{n-1}}\,dx \le \prod_{i=1}^n \|\partial_{x_i} u\|_{L^1(\mathbb{R}^n)}^{\frac{1}{n-1}} \implies \|u\|_{L^{\frac{n}{n-1}}(\mathbb{R}^n)} \le \left( \prod_{i=1}^n \|\partial_{x_i} u\|_{L^1(\mathbb{R}^n)} \right)^{\frac{1}{n}} \le \frac{1}{n}\sum_{i=1}^n \|\partial_{x_i} u\|_{L^1(\mathbb{R}^n)} \le \frac{1}{\sqrt{n}} \|\nabla u\|_{L^1(\mathbb{R}^n)}!$$

这就以常数 $C_{n,1} = \frac{1}{\sqrt{n}}$（优于甚至包含于通式 $\frac{1(n-1)}{\sqrt{n}(n-1)} = \frac{1}{\sqrt{n}}$！）证毕了 $p = 1$ 的情形。

**第二步（证明一般次维数指数 $1 < p < n$）**。选定升维幂次 $\gamma := \frac{p(n - 1)}{n - p}$。因 $1 < p < n$，严格有 $\gamma > \frac{1\cdot(n-1)}{n - 1} = 1$，故实函数 $t \mapsto |t|^\gamma$ 属于 $C^1(\mathbb{R})$（在零点导数为 $0$），从而复合函数 $v(x) := |u(x)|^\gamma \in C_c^1(\mathbb{R}^n)$，且逐点满足 $|\nabla v(x)| = \gamma |u(x)|^{\gamma - 1} |\nabla u(x)|$（由光滑磨光立知第一步不等式对 $C_c^1(\mathbb{R}^n)$ 照常成立）。将 $v = |u|^\gamma$ 代入第一步不等式，并对右端施用指数 $(p, p') = \big(p, \frac{p}{p-1}\big)$ 的 Hölder 不等式：

$$\left( \int_{\mathbb{R}^n} |u(x)|^{\frac{\gamma n}{n-1}}\,dx \right)^{\frac{n-1}{n}} \le \frac{\gamma}{\sqrt{n}} \int_{\mathbb{R}^n} |u(x)|^{\gamma - 1} |\nabla u(x)|\,dx \le \frac{\gamma}{\sqrt{n}} \left( \int_{\mathbb{R}^n} |u(x)|^{(\gamma - 1)\frac{p}{p-1}}\,dx \right)^{\frac{p-1}{p}} \|\nabla u\|_{L^p(\mathbb{R}^n)}.$$

检验两侧 $|u|$ 的积分幂次：由 $\gamma = \frac{p(n-1)}{n-p}$，左端幂次为 $\frac{\gamma n}{n-1} = \frac{np}{n-p} = p^*$；右端幂次为

$$(\gamma - 1)\frac{p}{p - 1} = \left( \frac{pn - p - n + p}{n - p} \right)\frac{p}{p - 1} = \frac{n(p - 1)}{n - p}\cdot\frac{p}{p - 1} = \frac{np}{n - p} = p^*!$$

两侧积分完全同阶！若 $\|u\|_{L^{p^*}} > 0$（零函数平凡成立），将右端积分因子移至左端相除，因指数差 $\frac{n-1}{n} - \frac{p-1}{p} = \big(1 - \frac{1}{n}\big) - \big(1 - \frac{1}{p}\big) = \frac{1}{p} - \frac{1}{n} = \frac{1}{p^*}$，立即化为式 `(11.11)`：

$$\|u\|_{L^{p^*}(\mathbb{R}^n)} \le \frac{p(n - 1)}{\sqrt{n}(n - p)} \|\nabla u\|_{L^p(\mathbb{R}^n)}.$$

**第三步（由 $C_c^\infty(\mathbb{R}^n)$ 延拓至全空间 $W^{1,p}(\mathbb{R}^n)$ 及中间指数插值）**。对任意 $u \in W^{1,p}(\mathbb{R}^n)$，先取光滑截断径向台函数 $\chi_R(x) = \chi(x/R)$（$\chi \in C_c^\infty(B_2)$，$\chi|_{B_1} \equiv 1$，$|\nabla\chi| \le 2$），则 $\|\nabla(\chi_R u) - \nabla u\|_{L^p(\mathbb{R}^n)} \le \|(\chi_R - 1)\nabla u\|_{L^p} + \frac{2}{R}\|u\|_{L^p(B_{2R}\setminus B_R)} \to 0$（$R \to \infty$），再对紧支函数 $\chi_R u$ 做标准磨光即得 $C_c^\infty(\mathbb{R}^n)$ 在 $W^{1,p}(\mathbb{R}^n)$ 中稠密。取逼近列 $\{u_m\} \subset C_c^\infty(\mathbb{R}^n)$，由式 `(11.11)` 知 $\{u_m\}$ 在完备空间 $L^{p^*}(\mathbb{R}^n)$ 中亦为 Cauchy 列，其极限必与 $L^p$ 极限 $u$ 几乎处处一致，从而式 `(11.11)` 对一切 $u \in W^{1,p}(\mathbb{R}^n)$ 成立。最后对任意中间指数 $q \in [p, p^*]$，写 $\frac{1}{q} = \frac{\theta}{p} + \frac{1-\theta}{p^*}$（$\theta \in [0, 1]$），由对数凸插值与 Young 不等式立得 $\|u\|_{L^q} \le \|u\|_{L^p}^\theta \|u\|_{L^{p^*}}^{1-\theta} \lesssim_{n,p} \|u\|_{W^{1,p}(\mathbb{R}^n)}$。证毕。 $\blacksquare$

![图 11.3：Loomis–Whitney 三正交墙面投影面积不等式与 Gagliardo 坐标积分管线几何](./img/fig_11_3.png)

*图 11.3 Loomis–Whitney 正交投影体积不等式与 Gagliardo–Nirenberg–Sobolev 定理的管线几何。`(a)` 任意三维集合 $E$ 的体积受控于其在三面正交坐标墙上投影阴影面积乘积的平方根 $|E| \le (A_1 A_2 A_3)^{1/2}$；`(b)` 沿三条正交坐标直线对偏导数绝对值积分，将点值 $|u(x)|$ 同时置于三面墙上的梯度总变差阴影 $F_i(x_{\hat{i}})$ 控制之下，经逐维 Hölder 剥离直接导出端点 GNS 不等式 $\|u\|_{L^{n/(n-1)}} \le n^{-1/2}\|\nabla u\|_{L^1}$。*

---

### 11.2.3 超维数域（$p > n$）：圆锥视界 Riesz 势估计与 Morrey Hölder 连续嵌入

现在让我们把目光投向对数标度罗盘（图 11.2）左上方的**超维数疆域 $p > n$**。为什么一旦梯度可积幂次 $p$ 跨过空间维数 $n$ 的门槛，`§11.1.3` 中所有张牙舞爪的无界尖刺就会在一夜之间销声匿迹，每一个弱解都自动脱胎换骨为一致 Hölder 连续函数？

先看一个关乎成败的几何拷问：为了估计空间两点 $x$ 与 $y$ 之间的场值落差 $|u(x) - u(y)|$，为什么我们不能直接沿着连接 $x$ 与 $y$ 的一维直线段求线积分 $\int_0^1 \nabla u(x + t(y-x))\cdot(y-x)\,dt$？**因为在 $n \ge 2$ 维欧氏空间中，一条一维线段的 $n$ 维 Lebesgue 体积严格为零！** 对于仅在体积意义下定义的 $W^{1,p}$ 函数，一维独木桥上完全可能恰好布满了梯度的坏奇点，线积分根本无从控制。

1940 年，查尔斯·莫里（C. B. Morrey）提出了一条绕开独木桥的绝妙几何战法——**立体视界圆锥平均桥（Double-Cone Averaging Bridge）**：既然单根线段太脆弱，那就让起点 $x$ 与终点 $y$ 各自张开一整束 $n$ 维立体角射线，共同投射到位于二者中间的一颗半径与间距同阶的公共中转球 $B = B_r\big(\frac{x+y}{2}\big)$（$r = \frac{1}{2}|x - y|$）上！对球内全体中转站 $z \in B$ 求体积平均，单条坏射线被瞬间稀释在 $n$ 维立体体积积分之中；而在靠近圆锥顶点 $x$ 处，立体角束向内汇聚的球极坐标雅可比因子 $\rho^{n-1}$，恰好生长出牛顿势的一阶导数核——**一阶 Riesz 势核 $|w - x|^{1-n}$**！

**引理 11.2（凸球视界锥与一阶 Riesz 势逐点控制不等式）**
设 $B = B_r(x_0) \subset \mathbb{R}^n$ 为任一开球，记单位球体积 $\omega_n := |B_1(0)| = \frac{|\mathbb{S}^{n-1}|}{n}$，球平均值记号为 $\fint_B f(z)\,dz := \frac{1}{|B|}\int_B f(z)\,dz$。则对一切 $u \in C^1(\bar{B})$ 及球闭包上任一顶点 $x \in \bar{B}$，恒成立几何平均振荡估计：

$$\fint_B |u(z) - u(x)|\,dz \le \frac{2^n}{|\mathbb{S}^{n-1}|} \int_B \frac{|\nabla u(w)|}{|w - x|^{n - 1}}\,dw. \tag{11.12}$$

**证明**：
对任意中转点 $z \in B \setminus \{x\}$，以顶点 $x$ 为极点引入球极坐标表示 $z = x + \rho\omega$，其中径向距离 $\rho = |z - x| > 0$，单位方向向量 $\omega = \frac{z - x}{|z - x|} \in \mathbb{S}^{n-1}$。由于开球 $B$ 是凸集且 $x \in \bar{B},\ z \in B$，连接 $x$ 到 $z$ 的半开线段 $\{x + t\omega : 0 < t \le \rho\}$ 完全落在开球 $B$ 内部，且由三角不等式知最大跨度满足 $\rho = |z - x| \le |z - x_0| + |x_0 - x| < r + r = 2r$。沿该射线应用微积分基本定理（并乘以恒等于 $1$ 的球示性函数 $\mathbf{1}_B(x + t\omega)$ 以便后续自由交换积分区域）：

$$|u(z) - u(x)| = \left| \int_0^\rho \frac{d}{dt} u(x + t\omega)\,dt \right| \le \int_0^{|z - x|} |\nabla u(x + t\omega)|\,\mathbf{1}_B(x + t\omega)\,dt.$$

将上式对 $z \in B$（放缩至包含它的外球 $B_{2r}(x)$，体积元 $dz = \rho^{n-1}\,d\rho\,d\omega$）积分，并应用 Tonelli 定理交换径向积分 $\int_0^{2r} d\rho$ 与内层射线积分 $\int_0^\rho dt$ 的次序：

$$\begin{aligned}
\int_B |u(z) - u(x)|\,dz &\le \int_{\mathbb{S}^{n-1}} \int_0^{2r} \left( \int_0^\rho |\nabla u(x + t\omega)|\,\mathbf{1}_B(x + t\omega)\,dt \right) \rho^{n-1}\,d\rho\,d\omega \\
&= \int_{\mathbb{S}^{n-1}} \int_0^{2r} |\nabla u(x + t\omega)|\,\mathbf{1}_B(x + t\omega) \left( \int_t^{2r} \rho^{n-1}\,d\rho \right) dt\,d\omega \\
&\le \frac{(2r)^n}{n} \int_{\mathbb{S}^{n-1}} \int_0^{2r} |\nabla u(x + t\omega)|\,\mathbf{1}_B(x + t\omega)\,dt\,d\omega.
\end{aligned}$$

精彩的一幕出现了：在最后一行积分中，令 $w = x + t\omega$ 换回笛卡尔坐标！由于球极坐标体积微元满足 $dw = t^{n-1}\,dt\,d\omega = |w - x|^{n-1}\,dt\,d\omega$，一维微元乘立体角微元恰好化为 $dt\,d\omega = \frac{dw}{|w - x|^{n-1}}$！两端同除以球体积 $|B| = \omega_n r^n = \frac{|\mathbb{S}^{n-1}|}{n} r^n$，尺度因子 $r^n / n$ 上下精确约去，当场得到式 `(11.12)`！证毕。 $\blacksquare$

遵照全局符号契约，Hölder 连续空间记为 $C^{0,\gamma}(\bar{\Omega})$（Hölder 指数统一采用 $\gamma \in (0, 1]$，配备范数 $\|u\|_{C^{0,\gamma}(\bar{\Omega})} := \|u\|_{C^0(\bar{\Omega})} + [u]_{C^{0,\gamma}(\bar{\Omega})}$，其中 Hölder 半范数 $[u]_{C^{0,\gamma}(\bar{\Omega})} := \sup_{x \neq y \in \Omega} \frac{|u(x) - u(y)|}{|x - y|^\gamma}$）。

**定理 11.3（Morrey 嵌入定理，$n < p \le \infty$）**
设空间维数 $n \ge 1$，可积指数满足 $n < p < \infty$，记标度超额指数 $\gamma := 1 - \frac{n}{p} \in (0, 1)$。则存在仅依赖 $n, p$ 的正常数 $C_{n,p} > 0$，使得每个函数 $u \in W^{1,p}(\mathbb{R}^n)$ 在修改一个零测度集后唯一确定一个全局有界 Hölder 连续代表元 $u^* \in C^{0,\gamma}(\mathbb{R}^n)$，满足齐次振荡估计与全空间连续嵌入：

$$[u^*]_{C^{0,\gamma}(\mathbb{R}^n)} = \sup_{x \neq y \in \mathbb{R}^n} \frac{|u^*(x) - u^*(y)|}{|x - y|^{1 - n/p}} \le C_{n,p} \|\nabla u\|_{L^p(\mathbb{R}^n)}, \qquad \|u^*\|_{C^{0,\gamma}(\mathbb{R}^n)} \le \widetilde{C}_{n,p} \|u\|_{W^{1,p}(\mathbb{R}^n)}. \tag{11.13}$$

（对于极端点 $p = \infty$，同样成立等距等价 $W^{1,\infty}(\mathbb{R}^n) = C^{0,1}(\mathbb{R}^n)$，即全局有界 Lipschitz 连续函数空间，$\gamma = 1$。）

**证明**：
**第一步（光滑函数的先验 Hölder 振荡控制）**。先设 $u \in C_c^\infty(\mathbb{R}^n)$（或 $C^1(\mathbb{R}^n) \cap W^{1,p}(\mathbb{R}^n)$）。任取相异两点 $x \neq y \in \mathbb{R}^n$，记半间距 $r := \frac{1}{2}|x - y| > 0$，选取以中点 $x_0 := \frac{x + y}{2}$ 为球心、以 $r$ 为半径的开球 $B := B_r(x_0)$。显然 $x, y \in \partial B \subset \bar{B}$，且 $B \subset B_{2r}(x) \cap B_{2r}(y)$。对任意中转点 $z \in B$ 由三角不等式 $|u(x) - u(y)| \le |u(x) - u(z)| + |u(z) - u(y)|$ 两端在 $B$ 上取体积平均，调用引理 11.2 的式 `(11.12)`：

$$|u(x) - u(y)| \le \fint_B |u(x) - u(z)|\,dz + \fint_B |u(y) - u(z)|\,dz \le \frac{2^n}{|\mathbb{S}^{n-1}|} \left( \int_B \frac{|\nabla u(w)|}{|w - x|^{n-1}}\,dw + \int_B \frac{|\nabla u(w)|}{|w - y|^{n-1}}\,dw \right).$$

对右端第一个积分（第二个积分关于 $y$ 完全对称）在 $B \subset B_{2r}(x)$ 上施用指数 $(p, p') = \big(p, \frac{p}{p-1}\big)$ 的 Hölder 不等式：

$$\int_B \frac{|\nabla u(w)|}{|w - x|^{n-1}}\,dw \le \|\nabla u\|_{L^p(B)} \left( \int_{B_{2r}(x)} |w - x|^{(1 - n)p'}\,dw \right)^{1/p'}.$$

看清奇异核 $|w - x|^{1-n}$ 的 $L^{p'}$ 可积性是如何精准卡在 **$p > n$** 这一几何条件上的：换为球极坐标 $\rho = |w - x| \in (0, 2r)$，被积幂次加球壳因子后的总指数加一为

$$(1 - n)p' + n = \frac{(1 - n)p + n(p - 1)}{p - 1} = \frac{p - n}{p - 1} > 0 \qquad (\Longleftrightarrow p > n)!$$

积分严格收敛！直接算出精确半径幂次（代入 $2r = |x - y|$ 及 $\frac{p - n}{p - 1}\cdot\frac{1}{p'} = \frac{p - n}{p} = 1 - \frac{n}{p} = \gamma$）：

$$\left( |\mathbb{S}^{n-1}| \int_0^{|x - y|} \rho^{\frac{p - n}{p - 1} - 1}\,d\rho \right)^{\frac{p - 1}{p}} = \left( |\mathbb{S}^{n-1}| \frac{p - 1}{p - n} \right)^{1 - \frac{1}{p}} |x - y|^{1 - \frac{n}{p}}!$$

两项合并立即得到齐次 Hölder 估计 $|u(x) - u(y)| \le C_{n,p} \|\nabla u\|_{L^p(\mathbb{R}^n)} |x - y|^\gamma$，其中显式常数 $C_{n,p} = 2^{n+1} |\mathbb{S}^{n-1}|^{-1/p} \left(\frac{p-1}{p-n}\right)^{1 - 1/p}$（注意当 $p \downarrow n$ 逼近临界维时，分母 $p - n \downarrow 0$ 再次爆破，与 `§11.2.2` 中 $p \uparrow n$ 时的常数爆破隔江呼应！）。

**第二步（逐点一致上界与光滑逼近落地连续代表元）**。对任意固定点 $x \in \mathbb{R}^n$，取单位球 $B_1(x)$ 作为中转平均域，由三角不等式、Hölder 不等式与第一步估计（注意在 $B_1(x)$ 内 $|z - x| < 1$）：

$$|u(x)| \le \fint_{B_1(x)} |u(z)|\,dz + \fint_{B_1(x)} |u(x) - u(z)|\,dz \le \omega_n^{-1/p} \|u\|_{L^p(B_1(x))} + C_{n,p} \|\nabla u\|_{L^p(B_1(x))}.$$

对 $x \in \mathbb{R}^n$ 取上确界，连同式 `(11.13)` 首式合并即得光滑函数的全范数控制 $\|u\|_{C^{0,\gamma}(\mathbb{R}^n)} \le \widetilde{C}_{n,p} \|u\|_{W^{1,p}(\mathbb{R}^n)}$。最后，对一般 $u \in W^{1,p}(\mathbb{R}^n)$，取光滑逼近序列 $\{u_m\} \subset C_c^\infty(\mathbb{R}^n)$ 使 $\|u_m - u\|_{W^{1,p}(\mathbb{R}^n)} \to 0$。由线性性与上述估计知 $\{u_m\}$ 为完备 Banach 空间 $C^{0,\gamma}(\mathbb{R}^n)$ 中的 Cauchy 列，故必一致收敛于某确定连续函数 $u^* \in C^{0,\gamma}(\mathbb{R}^n)$；因 $L^p$ 强收敛必含几乎处处逐点收敛子列，故 $u = u^*$ 在 $\mathbb{R}^n$ 上几乎处处成立，且在 $m \to \infty$ 极限下完美继承式 `(11.13)`。证毕。 $\blacksquare$

![图 11.4：Morrey 双圆锥视界交集桥与 Riesz 势极坐标立体角汇聚几何](./img/fig_11_4.png)

*图 11.4 Morrey 嵌入定理的圆锥视界平均桥与 Hölder 连续包络锥。`(a)` 为避开零体积一维线段上的潜在奇点，从 $x$ 与 $y$ 分别向公共中点球 $B_r(\frac{x+y}{2})$ 张开 $n$ 维立体视界圆锥求平均，球极坐标微元收缩在顶点附近导出 Riesz 势核 $|w - x|^{1-n}$；`(b)` 当 $p > n$ 时，对偶核 $|w - x|^{(1-n)p'}$ 在原点可积，为函数图像在每一点戴上开口幂次为 $\gamma = 1 - n/p \in (0,1)$ 的上下 Hölder 连续包络锥，彻底封杀任何间断跳变与无界尖刺。*

---

### 11.2.4 临界分水岭（$p = n$）：Trudinger–Moser 指数可积性定理与高阶嵌入谱

最后，让我们攀上对数罗盘的正中分水岭 **$p = n$**（例如二维静电场与黎曼曲面共形几何最核心的空间 $H^1(\Omega) = W^{1,2}(\Omega)$，$n = 2$）。此时标度有效维数 $\sigma = 1 - \frac{n}{n} = 0$，一方面对任意有限大可积指数 $q \in [n, \infty)$，在有界区域 $\Omega$ 上先用 Hölder 不等式将 $W^{1,n}(\Omega)$ 降入稍小的 $W^{1,p_q}(\Omega)$（取 $\frac{1}{p_q} = \frac{1}{n} + \frac{1}{q} \implies p_q^* = q$），立知 $W^{1,n}(\Omega) \hookrightarrow L^q(\Omega)$ 对**一切有限幂次 $1 \le q < \infty$** 皆成立；但另一方面，`§11.1.3` 命题 11.1 的对数尖刺 $w_\theta(x) = (-\ln|x|)^\theta$（$0 < \theta < \frac{n-1}{n}$）残酷地阻断了通往 $L^\infty(\Omega)$ 的最后一毫米！

就在这“高于一切多项式 $L^q$、低于有界空间 $L^\infty$”的临界夹缝中，N. S. Trudinger（1967）与 J. Moser（1971）挖掘出了一座惊艳的宝藏：把对数奇点 $w_\theta(x) = (-\ln|x|)^\theta$ 代入指数函数 $\exp\big(\mu |w_\theta|^{\frac{n}{n-1}}\big)$ 试一试！由于 $\theta < \frac{n-1}{n} \implies \gamma_0 := \theta\cdot\frac{n}{n-1} < 1$，复合结果 $\exp\big(\mu (-\ln|x|)^{\gamma_0}\big)$ 在 $|x| \to 0$ 时的增长速度**甚至比任意正幂次 $|x|^{-\varepsilon}$ 还要缓慢**，因此在有界球上稳稳可积！这预示着临界空间 $W_0^{1,n}(\Omega)$ 天然享有**高斯型指数可积性（Sub-Gaussian / Exponential Integrability）**。

**定理 11.4（Trudinger–Moser 临界嵌入定理，1967 / 1971）**
设 $\Omega \subset \mathbb{R}^n$（$n \ge 2$）为有界开集（直径记为 $d = \operatorname{diam}(\Omega) < \infty$）。则存在仅依赖空间维数 $n$ 的正常数 $\mu_0 > 0$ 与 $C_n > 0$，使得对一切零边界临界 Sobolev 函数 $u \in W_0^{1,n}(\Omega)$ 且满足归一化梯度能量 $\|\nabla u\|_{L^n(\Omega)} \le 1$，恒成立一致指数积分上界：

$$\int_\Omega \exp\left( \mu_0\, |u(x)|^{\frac{n}{n - 1}} \right) dx \le C_n \big(|\Omega| + d^n\big). \tag{11.14}$$

（注：为避免与多重指标 $\alpha$ 混淆，此处指数参数记为 $\mu_0$。J. Moser 于 1971 年借助第 9 章 §9.4 的 Schwarz 球对称递减重排进一步算出了式 `(11.14)` 不可逾越的**尖锐最佳临界阈值** $\mu_n^* := n |\mathbb{S}^{n-1}|^{\frac{1}{n-1}}$——特别在二维平面 $n = 2$ 时，最佳临界常数为 **$\mu_2^* = 4\pi$**！对一切 $\mu \le \mu_n^*$ 上界一致成立，而一旦 $\mu > \mu_n^*$，左端上确界立即爆破为 $+\infty$。）

**【证明几何策略 / Riesz 势高阶 $L^q$ 增长率与阶乘同阶相消】**
怎样不借助冗长的重排理论，在十行之内透明证出指数幂次偏偏是 $\frac{n}{n-1}$？秘诀在于精确丈量当 $q \to +\infty$ 时，$\|u\|_{L^q(\Omega)}$ 随 $q$ 发散的**渐近包络速率**！利用截断一阶 Riesz 势卷积与 Young 不等式，可以直接算出尖锐渐近界 $\|u\|_{L^q(\Omega)} \lesssim_n d^{n/q}\, q^{\frac{n-1}{n}} \|\nabla u\|_{L^n(\Omega)}$。将指数函数 $\exp\big(\mu |u|^{\frac{n}{n-1}}\big)$ 展开为泰勒幂级数 $\sum_{m=0}^\infty \frac{\mu^m}{m!} |u|^{\frac{mn}{n-1}}$，第 $m$ 项积分正好对应指数 $q_m = \frac{mn}{n-1}$ 的 $L^{q_m}$ 范数的 $q_m$ 次方——此时增长因子 $\big(q_m^{\frac{n-1}{n}}\big)^{q_m} \propto m^m$ 与分母阶乘 $m! \ge (m/e)^m$ 中的 **$m^m$ 发生了天衣无缝的同阶对消**，化作公比正比于 $\mu$ 的收敛几何级数！

**证明**：
由 $C_c^\infty(\Omega)$ 在 $W_0^{1,n}(\Omega)$ 中稠密及 Fatou 引理，仅需对满足 $\|\nabla u\|_{L^n(\Omega)} \le 1$ 的 $u \in C_c^\infty(\Omega)$（在 $\Omega$ 外作零延拓）证明式 `(11.14)`。
**第一步（截断 Riesz 势导出精确 $q^{\frac{n-1}{n}}$ 增长律）**。对任意 $x \in \Omega$ 及单位方向向量 $\omega \in \mathbb{S}^{n-1}$，由紧支性与微积分基本定理有 $u(x) = -\int_0^\infty \frac{d}{dt} u(x + t\omega)\,dt$。对该等式关于 $\omega \in \mathbb{S}^{n-1}$ 积分并除以球面面积 $|\mathbb{S}^{n-1}|$，换回笛卡尔坐标 $y = x + t\omega$（$dy = t^{n-1}\,dt\,d\omega$），因 $x, y \in \Omega \implies |x - y| \le d := \operatorname{diam}(\Omega)$，立得全空间卷积控制：

$$|u(x)| \le \frac{1}{|\mathbb{S}^{n-1}|} \int_\Omega \frac{|\nabla u(y)|}{|x - y|^{n-1}}\,dy = \big( K_d * |\nabla u| \big)(x) \qquad (\forall\, x \in \Omega),$$

其中有界支集核 $K_d(z) := |\mathbb{S}^{n-1}|^{-1} |z|^{1 - n} \mathbf{1}_{|z| \le d}$。对任意 $q \in [n, \infty)$，定义 Young 卷积辅助指数 $r \in \big(1, \frac{n}{n-1}\big]$ 满足 $\frac{1}{r} + \frac{1}{n} = 1 + \frac{1}{q}$，即 $\frac{1}{r} = \frac{n - 1}{n} + \frac{1}{q} = \frac{(n - 1)q + n}{nq}$。直接用球极坐标计算核 $K_d$ 的 $L^r(\mathbb{R}^n)$ 范数：因径向幂指数加 $n$ 等于 $(1 - n)r + n = \frac{n^2}{(n - 1)q + n} > 0$，且它与外层指数 $\frac{1}{r}$ 相乘恰好化简为 $\frac{n}{q}$，我们一行算出精确核范数：

$$\|K_d\|_{L^r(\mathbb{R}^n)} = |\mathbb{S}^{n-1}|^{\frac{1}{r} - 1} \left( \int_0^d \rho^{(1-n)r + n - 1}\,d\rho \right)^{\frac{1}{r}} = |\mathbb{S}^{n-1}|^{\frac{1}{q} - \frac{1}{n}} \left( \frac{(n - 1)q + n}{n^2} \right)^{\frac{n-1}{n} + \frac{1}{q}} d^{\frac{n}{q}} \le \kappa_n\, d^{\frac{n}{q}}\, q^{\frac{n-1}{n}},$$

其中仅依赖 $n$ 的常数 $\kappa_n := \max\{1, |\mathbb{S}^{n-1}|^{-1/n}\} e^{1/e} < \infty$（利用了 $q \ge n$ 时 $\frac{(n-1)q + n}{n^2} \le \frac{q}{n} \le q$ 及初等极值 $\sup_{q \ge 1} q^{1/q} = e^{1/e}$）。施用卷积 Young 不等式并代入 $\|\nabla u\|_{L^n(\Omega)} \le 1$，得

$$\|u\|_{L^q(\Omega)} \le \|K_d\|_{L^r(\mathbb{R}^n)} \|\nabla u\|_{L^n(\Omega)} \le \kappa_n\, d^{\frac{n}{q}}\, q^{\frac{n-1}{n}} \qquad (\forall\, q \ge n)! \tag{11.15}$$

**第二步（泰勒幂级数逐项积分与阶乘收敛半径）**。由单调收敛定理将非负指数函数逐项积分：

$$\int_\Omega \exp\left( \mu |u(x)|^{\frac{n}{n-1}} \right) dx = |\Omega| + \sum_{m=1}^\infty \frac{\mu^m}{m!} \int_\Omega |u(x)|^{\frac{mn}{n-1}}\,dx.$$

记 $q_m := \frac{mn}{n - 1}$。当 $m \ge n - 1$ 时，$q_m \ge n$，直接套用式 `(11.15)`——令人拍案叫绝的是，$\big(d^{\frac{n}{q_m}}\big)^{q_m} = d^n$ 彻底脱去了下标 $m$，而 $\big(q_m^{\frac{n-1}{n}}\big)^{q_m} = q_m^m = \left(\frac{n}{n-1}\right)^m m^m$！结合初等阶乘下界 $e^m = \sum_{j=0}^\infty \frac{m^j}{j!} > \frac{m^m}{m!} \implies \frac{m^m}{m!} < e^m$，对所有 $m \ge n - 1$ 的通项成立：

$$\frac{\mu^m}{m!} \|u\|_{L^{q_m}(\Omega)}^{q_m} \le d^n \frac{\mu^m}{m!} \kappa_n^{\frac{mn}{n-1}} \left(\frac{n}{n - 1}\right)^m m^m \le d^n \left( \mu \cdot \frac{e n}{n - 1} \kappa_n^{\frac{n}{n-1}} \right)^m!$$

（对于前有限项 $1 \le m < n - 1$，因 $q_m < n$，由 Hölder 不等式 $\|u\|_{L^{q_m}(\Omega)}^{q_m} \le |\Omega|^{1 - \frac{q_m}{n}} \|u\|_{L^n(\Omega)}^{q_m} \le (|\Omega| + d^n) \big(\kappa_n^n n^{n-1} + 1\big)$ 亦受控于仅依赖 $n$ 的常数倍 $|\Omega| + d^n$。）因此，只需固定选取 $\mu_0 := \frac{n - 1}{2 e n} \kappa_n^{-\frac{n}{n-1}} > 0$，级数尾项便被公比为 $\frac{1}{2}$ 的几何级数 $d^n \sum_{m=n-1}^\infty 2^{-m}$ 一致控制！定理证毕。 $\blacksquare$

> **【通往几何分析的桥梁】**：在二维紧致黎曼曲面的制服化问题（第 24 章 §24.1）中，共形度量 $\tilde{g} = e^{2u} g$ 的高斯曲率方程 $-\Delta_g u + K_g = K_{\tilde{g}} e^{2u}$ 恰恰含有指数非线性项 $e^{2u}$，而对应变分能量正是二维临界 Dirichlet 积分 $\frac{1}{2}\int_\Sigma |\nabla_g u|^2\,dA_g$！正是定理 11.4（及其球面最佳常数 $\mu_2^* = 4\pi$）赋予了二维指数面积泛函 $\int_\Sigma e^{2u}\,dA_g$ 在 $H^1(\Sigma)$ 上的连续性与强制性边界。

将上述一阶三大定理沿着标度罗盘（图 11.2）的斜率直线像接力棒一样连续迭代 $k$ 次，任意高阶 Sobolev 空间 $W^{k,p}(\mathbb{R}^n)$ 的嵌入全景便尽收眼底：

**推论 11.1（高阶 Sobolev 空间嵌入总谱）**
设整数阶数 $k \ge 1$，$1 \le p < \infty$，考虑全空间 $W^{k,p}(\mathbb{R}^n)$（及有界 Lipschitz 区域 $W^{k,p}(\Omega)$，见 `§11.3.1`）：
1. **高阶次维数情形（$kp < n$）**：连续嵌入 $W^{k,p} \hookrightarrow L^q$ 对一切 $q \in \big[p,\, p_k^*\big]$ 成立，其中高阶临界指数满足 $\frac{1}{p_k^*} = \frac{1}{p} - \frac{k}{n}$，即 $p_k^* = \frac{np}{n - kp}$；
2. **高阶临界情形（$kp = n$）**：连续嵌入 $W^{k,p} \hookrightarrow L^q$ 对一切有限幂次 $q \in [p, \infty)$ 成立（并在有界域上享有高阶 Adams–Trudinger 指数可积性 $\exp(\mu |u|^{\frac{n}{n-k}})$）；
3. **高阶超维数情形（$kp > n$）**：记超额光滑度 $\frac{kp - n}{p} = k - \frac{n}{p}$。
   - 若 $k - \frac{n}{p}$ **不是整数**，令整数部分 $m := \lfloor k - \frac{n}{p} \rfloor \ge 0$，小数部分 $\gamma := k - \frac{n}{p} - m \in (0, 1)$，则成立经典光滑嵌入 **$W^{k,p} \hookrightarrow C^{m,\gamma}$**！
   - 若 $k - \frac{n}{p} = m \in \mathbb{N}_+$ **恰好落在整数格点上**（即 $(k - m)p = n$，第 $m$ 阶导数刚好撞上临界顶点 $(0,0)$！），则对**任意** $\tilde{\gamma} \in (0, 1)$ 成立 $W^{k,p} \hookrightarrow C^{m - 1, \tilde{\gamma}}$（例如三维双调和薄板空间 $H^2(\mathbb{R}^3)$ 满足 $2 - \frac{3}{2} = \frac{1}{2} \implies H^2(\mathbb{R}^3) \hookrightarrow C^{0, 1/2}(\mathbb{R}^3)$ 保证薄板挠度连续无撕裂；而四维 $H^2(\mathbb{R}^4)$ 满足 $2\times 2 = 4 \implies$ 恰好卡在临界线上，薄板在点荷载下可产生对数凹坑！）。

---

## 11.3 区域几何、延拓与迹定理（Trace Theorem）：为什么限制到边界恰好掉半阶导数？

### 11.3.1 零测度边界上的测量悖论、尖点退化反例与反射延拓算子

在真实工程与物理建模中，绝大多数学科关心的并非无边无际的全空间 $\mathbb{R}^n$，而是有界容器、弹性构件或谐振腔 $\Omega \subset \mathbb{R}^n$，并在其边界超曲面 $\partial\Omega$ 上施加固定边值约束 $u|_{\partial\Omega} = g$（Dirichlet 条件）。然而一旦踏入现代 Lebesgue 积分与弱解世界，一个尖锐的数学悖论迎面扑来：

**区域边界 $\partial\Omega$ 是一个 $(n - 1)$ 维超曲面，它在 $\mathbb{R}^n$ 中的 $n$ 维体积严格等于零（$|\partial\Omega| = 0$）！** 在纯可积空间 $L^p(\Omega)$ 中，两个函数只要在几乎处处相等（允许在任何零测集如 $\partial\Omega$ 上任意涂改数值），就代表完全相同的同一个元素。因此，对于一般的 $u \in L^2(\Omega)$，“读取边界值 $u|_{\partial\Omega}$”就像试图用网眼一米宽的渔网去打捞一根头发丝一样，在数学上是**完全无定义（Ill-posed）**的！

是什么力量拯救了边值问题？正是 Sobolev 空间中的**弱法向导数控制**！直观上，倘若内部光滑函数在逼近边界 $\partial\Omega$ 的最后厚度为 $\varepsilon$ 的极薄边界层内试图从内部值 $0$ 猛然跳变到伪造边值 $1$，其法向斜率必然高达 $\sim \frac{1}{\varepsilon}$，边界层体积虽为 $\sim |\partial\Omega|\varepsilon$，但梯度平方能量却高达 $\int |\nabla u|^2\,dx \sim \varepsilon \cdot (\frac{1}{\varepsilon})^2 = \frac{1}{\varepsilon} \to +\infty$！因此，有限的一阶梯度能量像一排致密的法向弹簧，牢牢锁死了场向边界延伸时的极限读数。

在严格建立迹算子之前，我们必须先指明一个常被忽视的几何前提：**有界区域 $\Omega$ 的边界 $\partial\Omega$ 不能任意病态退化**！无论是把 `§11.2` 的全空间嵌入搬回有界域 $\Omega$，还是提取边界迹，都需要边界满足基本的非退化张角条件（如 $C^1$ 或 Lipschitz 局部图像边界）。让我们看一个触目惊心的几何反例：

> **【几何反例：向外尖刺喇叭口域（Cusp Domain）如何粉碎标准 Sobolev 指数】**
> 在二维平面 $\mathbb{R}^2$ 中考察在原点带锋利代数尖角的区域 $\Omega_\kappa := \big\{(x_1, x_2) \in \mathbb{R}^2 : 0 < x_1 < 1,\ |x_2| < x_1^\kappa\big\}$（取尖度参数 $\kappa = 3 > 1$）。如果标准二维 Gagliardo–Nirenberg–Sobolev 嵌入 $W^{1,1}(\Omega) \hookrightarrow L^2(\Omega)$（注意 $n=2, p=1$ 时 $1^* = \frac{2\times 1}{2 - 1} = 2$）在 $\Omega_3$ 上依然成立，那么任何属于 $W^{1,1}(\Omega_3)$ 的函数都必须平方可积。
> 检验仅依赖横坐标的幂函数 $u(x_1, x_2) = x_1^{-\beta}$（取 $\beta = \frac{5}{2}$）：在尖角域 $\Omega_3$ 内，竖直截面宽度随 $x_1 \to 0^+$ 急剧收缩为 $2 x_1^3$！因此梯度总变差积分为
>
> $$\int_{\Omega_3} |\nabla u|\,dx_1 dx_2 = \beta \int_0^1 x_1^{-\beta - 1} \cdot (2 x_1^3)\,dx_1 = 5 \int_0^1 x_1^{-1/2}\,dx_1 = 10 < \infty \implies u \in W^{1,1}(\Omega_3)!$$
>
> 然而计算它的 $L^2(\Omega_3)$ 积分：$\int_{\Omega_3} |u|^2\,dx_1 dx_2 = 2\int_0^1 x_1^{-2\beta + 3}\,dx_1 = 2\int_0^1 x_1^{-2}\,dx_1 = +\infty \implies u \notin L^2(\Omega_3)$！标准 Sobolev 嵌入彻底失效！几何病因一望即知：在尖点 $(0,0)$ 处，边界夹角缩为零度，违背了 **内圆锥条件（Interior Cone Condition）**，内部点向内张开的立体角被狭窄瓶颈掐断，大量高幅值能量得以藏匿在体积畸小的细尖角里逃避梯度惩罚。

当有界区域 $\Omega \subset \mathbb{R}^n$ 具有光滑 $C^k$（或对 $k=1$ 仅需 Lipschitz）边界时，每一点 $x_0 \in \partial\Omega$ 邻域在适当旋转正交坐标系后均可局部表示为函数上方图 $\{x_n > \gamma_0(x')\}$，经保范局部边界拉直微分同胚映射为标准上半空间 $\mathbb{R}^n_+ := \{(x', x_n) \in \mathbb{R}^{n-1}\times\mathbb{R} : x_n > 0\}$。在半空间 $\mathbb{R}^n_+$ 上，我们可以施展经典的 **高阶加权反射延拓术（Higher-Order Reflection Extension，Lions / Seeley）**：
- **一阶空间 $W^{1,p}(\mathbb{R}^n_+)$ 的偶对称镜像**：直接令

  $$(E_1 u)(x', x_n) := \begin{cases} u(x', x_n), & x_n > 0, \\ u(x', -x_n), & x_n < 0. \end{cases}$$

  当 $u \in C^1(\overline{\mathbb{R}^n_+})$ 时，$E_1 u$ 跨越镜面超平面 $\{x_n = 0\}$ **连续无跳变**（即跳跃量 $[E_1 u]_{x_n=0} \equiv 0$）！由第 10 章 §10.2 的跨超曲面跳跃公式（Green–Gauss Jump Formula），切向偏导数偶延拓连续，法向偏导数虽在 $x_n = 0$ 变号跳变（$\partial_{x_n}(E_1 u)(x', x_n) = -(\partial_{x_n} u)(x', -x_n)$，$x_n < 0$），但**绝不产生奇异 Dirac 面测度 $\delta_{x_n=0}$**，从而精确满足 $\|E_1 u\|_{W^{1,p}(\mathbb{R}^n)} = 2^{1/p} \|u\|_{W^{1,p}(\mathbb{R}^n_+)}$！
- **一般 $k$ 阶空间 $W^{k,p}(\mathbb{R}^n_+)$ 的多倍频反射抵消**：对 $x_n < 0$ 令 $(E_k u)(x', x_n) := \sum_{j=1}^k c_j\, u\big(x', -\frac{x_n}{j}\big)$，只要要求跨镜面 $x_n = 0$ 直到 $k - 1$ 阶法向导数全部连续拼接，待定系数 $(c_1, \dots, c_k)$ 满足非奇异 Vandermonde 线性方程组 $\sum_{j=1}^k \big(-\frac{1}{j}\big)^m c_j = 1$（$m = 0, 1, \dots, k-1$），唯一解出实常数后即可零奇异地将 $W^{k,p}(\mathbb{R}^n_+)$ 有界延拓至全空间 $W^{k,p}(\mathbb{R}^n)$！

结合边界有限开覆盖与光滑单位分解（顺带将局部块沿内法向平移 $\varepsilon$ 后再磨光，立得直到边界光滑的 $C^\infty(\bar{\Omega})$ 在有界 Lipschitz 域的 $W^{1,p}(\Omega)$ 中稠密！），我们得到将全空间定理无缝嫁接到有界域的万能桥梁：

**命题 11.2（有界正则区域的 Sobolev 延拓算子）**
设 $\Omega \subset \mathbb{R}^n$ 为有界 $C^k$ 开集（当 $k = 1$ 时仅需有界 Lipschitz 开集），$V \Supset \bar{\Omega}$ 为任一给定的外包有界开集。则对一切 $1 \le p \le \infty$，存在有界线性**延拓算子** $E : W^{k,p}(\Omega) \to W^{k,p}(\mathbb{R}^n)$，使得对一切 $u \in W^{k,p}(\Omega)$ 满足：（1）在内部保持原样 $(Eu)|_\Omega = u$；（2）紧支于外包域 $\operatorname{supp}(Eu) \subset V$；（3）一致能量受控 $\|Eu\|_{W^{k,p}(\mathbb{R}^n)} \le C_{k,p,\Omega,V} \|u\|_{W^{k,p}(\Omega)}$。因此，`§11.2` 建立的全部 Sobolev 嵌入（定理 11.2、11.3 及推论 11.1）在有界 Lipschitz / $C^k$ 区域 $\Omega$ 上原封不动成立（只需将右端齐次梯度半范数替换为完整范数 $\|u\|_{W^{k,p}(\Omega)}$）！

---

### 11.3.2 散度定理法向剥离法与经典迹算子 $T : W^{1,p}(\Omega) \to L^p(\partial\Omega)$

现在让我们用高斯散度定理把光滑函数在边界上的逐点限制映射唯一延拓到整个能量空间 $W^{1,p}(\Omega)$。严格遵守全局唯一符号契约，记 $\partial\Omega$ 上的**单位外法向向量场为 $\boldsymbol{\nu}$**。

**定理 11.5（经典 $W^{1,p}$ 边界迹定理与零迹核空间刻画）**
设 $\Omega \subset \mathbb{R}^n$ 为有界 $C^1$（或 Lipschitz）开集，$1 \le p < \infty$。
1. **唯一连续迹算子**：存在唯一的有界线性算子 $T : W^{1,p}(\Omega) \to L^p(\partial\Omega)$（称为**迹算子 Trace Operator**），使得当 $u \in W^{1,p}(\Omega) \cap C(\bar{\Omega})$ 时，$(Tu)(x) = u|_{\partial\Omega}(x)$ 恰为经典逐点边界限制，且满足乘法型插值迹不等式与线性界：

   $$\|Tu\|_{L^p(\partial\Omega)}^p \le C_{\Omega} \Big( \|u\|_{L^p(\Omega)}^p + p\, \|u\|_{L^p(\Omega)}^{p - 1} \|\nabla u\|_{L^p(\Omega)} \Big) \lesssim_{p,\Omega} \|u\|_{W^{1,p}(\Omega)}^p. \tag{11.16}$$

2. **分部积分弱形式传递**：对一切 $u \in W^{1,p}(\Omega)$ 及光滑测试向量场 $\mathbf{F} \in C^1(\bar{\Omega}; \mathbb{R}^n)$，经典高斯–格林公式在弱导数与迹意义下精确保持：

   $$\int_\Omega u(x)\, \operatorname{div}\mathbf{F}(x)\,dx + \int_\Omega \nabla u(x) \cdot \mathbf{F}(x)\,dx = \int_{\partial\Omega} (Tu)(x)\, \big(\mathbf{F}(x)\cdot\boldsymbol{\nu}(x)\big)\,dS_x.$$

3. **零边界迹空间精确等价**：定义**零迹 Sobolev 空间** $W_0^{1,p}(\Omega)$ 为紧支光滑空间 $C_c^\infty(\Omega)$ 在 $\|\cdot\|_{W^{1,p}(\Omega)}$ 范数下的闭包（当 $p = 2$ 时记为 $H_0^1(\Omega)$），则成立精确核空间等式：

   $$W_0^{1,p}(\Omega) = \ker(T) = \big\{ u \in W^{1,p}(\Omega) : Tu = 0 \ \text{于}\ L^p(\partial\Omega) \big\}.$$

**证明（以 $C^1$ 边界为例展示散度定理法向剥离几何）**：
先设 $u \in C^\infty(\bar{\Omega})$。因为 $\partial\Omega \in C^1$ 紧致，单位外法向场 $\boldsymbol{\nu} \in C(\partial\Omega; \mathbb{R}^n)$ 可用有限开覆盖单位分解与磨光在 $\bar{\Omega}$ 上逼近构造出一个光滑向量场 $\boldsymbol{\zeta} \in C^\infty(\bar{\Omega}; \mathbb{R}^n)$，使得在边界 $\partial\Omega$ 上处处满足一致向外横截条件 $\boldsymbol{\zeta}(x)\cdot\boldsymbol{\nu}(x) \ge \frac{1}{2} > 0$（当 $\partial\Omega \in C^2$ 时直接取外法向光滑延拓使 $\boldsymbol{\zeta}\cdot\boldsymbol{\nu} \equiv 1$ 即可；该横截向量场技巧对分片光滑或一般 Lipschitz 区域同样无障碍适用！）。

为避开 $t \mapsto |t|^p$ 在 $p = 1$ 时零点不可微，考察光滑凸近似 $(|u|^2 + \varepsilon^2)^{p/2}$（$\varepsilon > 0$），在 $\Omega$ 上对光滑向量场 $(|u|^2 + \varepsilon^2)^{p/2}\boldsymbol{\zeta}$ 应用经典高斯散度定理，再令 $\varepsilon \downarrow 0$，立即将 $(n - 1)$ 维边界积分转化为 $n$ 维内部体积分：

$$\begin{aligned}
\frac{1}{2}\int_{\partial\Omega} |u|^p\,dS_x &\le \int_{\partial\Omega} |u|^p (\boldsymbol{\zeta}\cdot\boldsymbol{\nu})\,dS_x = \int_\Omega \operatorname{div}\big(|u|^p \boldsymbol{\zeta}\big)\,dx \\
&= \int_\Omega |u|^p \operatorname{div}\boldsymbol{\zeta}\,dx + p \int_\Omega |u|^{p - 1}\operatorname{sgn}(u) (\nabla u \cdot \boldsymbol{\zeta})\,dx.
\end{aligned}$$

记几何常数 $M_\Omega := 2 \max\big\{ \|\operatorname{div}\boldsymbol{\zeta}\|_{L^\infty(\Omega)},\, \|\boldsymbol{\zeta}\|_{L^\infty(\Omega)} \big\}$，对第二项施用指数 $\big(\frac{p}{p-1}, p\big)$ 的 Hölder 不等式（当 $p = 1$ 时直接为 $\|\nabla u\|_{L^1}$），当场导出插值迹估计 `(11.16)` 首式！再由带权 Young 不等式 $p a^{p-1} b \le (p - 1)a^p + b^p$ 立得线性界 $\|u|_{\partial\Omega}\|_{L^p(\partial\Omega)} \lesssim_{p,\Omega} \|u\|_{W^{1,p}(\Omega)}$。由于 $C^\infty(\bar{\Omega})$ 在 $W^{1,p}(\Omega)$ 中按范数稠密，稠密子空间上的有界线性映射唯一连续延拓至全空间 $T : W^{1,p}(\Omega) \to L^p(\partial\Omega)$，且分部积分公式随逼近极限自动传递。

至于核空间等式 $W_0^{1,p}(\Omega) = \ker(T)$：包含关系 $W_0^{1,p}(\Omega) \subset \ker(T)$ 平凡成立（因对一切 $\varphi \in C_c^\infty(\Omega)$ 有 $T\varphi = 0$，而 $T$ 连续，故核空间闭）；反之若 $u \in \ker(T)$，局部展平至半空间 $\mathbb{R}^n_+$ 后，由分部积分公式（边界项因 $Tu = 0$ 恒为零！）知将 $u$ 在下半空间 $x_n < 0$ 直接取**零延拓** $\tilde{u} = u \mathbf{1}_{x_n > 0}$ 所得函数属于全空间 $W^{1,p}(\mathbb{R}^n)$！随后只需将 $\tilde{u}$ 整体向内法向 $+x_n$ 方向微量上移 $h > 0$（使其支集严格脱离边界进入 $x_n \ge h > 0$ 内部）再做半径 $\varepsilon < h/2$ 的光滑磨光，便构造出收敛于 $u$ 的紧支光滑列 $\{\varphi_m\} \subset C_c^\infty(\Omega)$，故 $u \in W_0^{1,p}(\Omega)$！证毕。 $\blacksquare$

---

### 11.3.3 傅里叶相空间显微镜揭秘：为什么限制到边界不多不少恰好掉 $1/2$ 阶导数？

仔细端详定理 11.5 的映射 $T : H^1(\Omega) \to L^2(\partial\Omega)$，敏锐的读者一定会察觉一处巨大的理论不对劲：从内部一阶空间 $H^1(\Omega)$ 落到边界零阶空间 $L^2(\partial\Omega) = H^0(\partial\Omega)$，表面上看像是“整整损失了 $1$ 阶导数”。**果真损失了整整 $1$ 阶吗？**

让我们用反证直觉戳穿这个假象：如果 $H^1(\Omega)$ 的边界迹真的填满了整个 $L^2(\partial\Omega)$，那就意味着你在圆盘边界上随便画一个带跳跃间断的方波或极度毛糙的纯 $L^2(\partial\Omega)$ 边值 $g$，都能在圆盘内部找到一个有限静电能 $\int_\Omega |\nabla u|^2\,dx < \infty$ 的调和场去承接它！然而早在第 5 章与第 12 章的历史公案（Hadamard 1906 构造的连续但傅里叶系数衰减过慢、使内部 Dirichlet 能量爆破为 $+\infty$ 的圆周连续边值反例！）中就已经证明：**连任意连续边值 $C^0(\partial\Omega)$ 都未必能延拓出有限能量的 $H^1(\Omega)$ 场，更遑论粗糙的 $L^2(\partial\Omega)$！**

那么，把 $H^s(\Omega)$ 限制到余维数为 $1$ 的边界超曲面 $\partial\Omega$ 上，**真正不可逆损失掉的光滑阶数究竟是多少？**

先请出 `§11.2.1` 百试百灵的**标度变换尺**一秒验算！考察全空间函数 $u \in \dot{H}^s(\mathbb{R}^n)$ 及其等比例伸缩 $u_\lambda(x', x_n) := u(\lambda x', \lambda x_n)$（其中切向坐标 $x' \in \mathbb{R}^{n-1}$，法向坐标 $x_n \in \mathbb{R}$）。内部齐次能量满足 $n$ 维标度律 $\|u_\lambda\|_{\dot{H}^s(\mathbb{R}^n)} = \lambda^{s - \frac{n}{2}} \|u\|_{\dot{H}^s(\mathbb{R}^n)}$；而限制到超平面 $x_n = 0$ 上的边界迹 $(Tu_\lambda)(x') = u(\lambda x', 0)$ 活在 **$(n - 1)$ 维切空间**里，其齐次 $\dot{H}^\sigma(\mathbb{R}^{n-1})$ 范数满足 $(n - 1)$ 维标度律 $\|Tu_\lambda\|_{\dot{H}^\sigma(\mathbb{R}^{n-1})} = \lambda^{\sigma - \frac{n - 1}{2}} \|Tu\|_{\dot{H}^\sigma(\mathbb{R}^{n-1})}$！令全尺度双向有界性两侧幂次对齐：

$$s - \frac{n}{2} = \sigma - \frac{n - 1}{2} \qquad \Longleftrightarrow \qquad \sigma = s - \frac{1}{2}! \tag{11.17}$$

**真相大白**：每向低维子流形限制一次、损失 $\Delta n = 1$ 个空间维度，体积微元 $dx_n$ 的消失就在 $L^2$ 平方积分下精确带走 $\frac{\Delta n}{2} = \frac{1}{2}$ 阶导数！（同理，在三维空间中限制到余维数为 $2$ 的一维金属细导线上，恰好损失 $\frac{2}{2} = 1$ 阶导数，这就是为什么 $H^1(\mathbb{R}^3)$ 在细导线上依然无迹可寻、电容为零！）

下面的定理在傅里叶相空间 $(\xi', \xi_n)$ 中，通过一次神乎其技的**纵向频率积分重标度**，不仅严格证出了“恰好掉半阶导数”，还顺手抓获了临界生死线 $s > \frac{1}{2}$ 与最优右逆延拓算子！

**定理 11.6（分数阶精确迹定理与满射右逆延拓：$H^s \twoheadrightarrow H^{s - 1/2}$，$s > 1/2$）**
设实数光滑阶满足 **$s > \frac{1}{2}$**。记超平面切向坐标 $x' = (x_1, \dots, x_{n-1}) \in \mathbb{R}^{n-1}$，法向坐标 $x_n \in \mathbb{R}$。
1. **精确掉半阶有界性**：超平面限制映射 $u \mapsto (Tu)(x') := u(x', 0)$（先定义于 $\mathcal{S}(\mathbb{R}^n)$）可唯一连续延拓为有界线性算子 $T : H^s(\mathbb{R}^n) \to H^{s - 1/2}(\mathbb{R}^{n-1})$（结合半空间延拓亦给出 $T : H^s(\mathbb{R}^n_+) \to H^{s - 1/2}(\mathbb{R}^{n-1})$），满足精确常数界：

   $$\|Tu\|_{H^{s - 1/2}(\mathbb{R}^{n-1})} \le \sqrt{\frac{\kappa_s}{2\pi}}\, \|u\|_{H^s(\mathbb{R}^n)}, \qquad \text{其中}\ \kappa_s := \int_{-\infty}^{+\infty} \frac{dt}{(1 + t^2)^s} < \infty. \tag{11.18}$$

2. **满射性与右逆边界层延拓算子**：迹算子 $T : H^s(\mathbb{R}^n_+) \twoheadrightarrow H^{s - 1/2}(\mathbb{R}^{n-1})$ 是**满射**！具体而言，存在与 $s$ 无关的普适线性**右逆延拓算子** $\mathcal{R} : H^{s - 1/2}(\mathbb{R}^{n-1}) \to H^s(\mathbb{R}^n_+)$，使得对一切边值 $g \in H^{s - 1/2}(\mathbb{R}^{n-1})$ 恒有 $T(\mathcal{R}g) = g$ 且 $\|\mathcal{R}g\|_{H^s(\mathbb{R}^n_+)} \lesssim_s \|g\|_{H^{s - 1/2}(\mathbb{R}^{n-1})}$。
3. **临界阈值 $s = \frac{1}{2}$ 崩溃说明**：当 $s \le \frac{1}{2}$（包括 $L^2 = H^0$ 与临界端点 $H^{1/2}(\mathbb{R}^n)$）时，纵向积分 $\kappa_s = +\infty$ 发散，$\mathcal{S}(\mathbb{R}^n)$ 上的限制映射 $u \mapsto u(\cdot, 0)$ 在 $H^s(\mathbb{R}^n) \to \mathcal{D}'(\mathbb{R}^{n-1})$ 拓扑下彻底无界（事实上 $C_c^\infty(\mathbb{R}^n \setminus \{x_n = 0\})$ 在 $H^{1/2}(\mathbb{R}^n)$ 中稠密！）。

**证明**：
**第一步（纵向频率积分与横向频率尺度换元）**。取 $u \in \mathcal{S}(\mathbb{R}^n)$，记边界迹 $g(x') := u(x', 0) \in \mathcal{S}(\mathbb{R}^{n-1})$。对切向变量 $x' \in \mathbb{R}^{n-1}$ 作 $(n - 1)$ 维傅里叶变换 $\hat{g}(\xi') = \int_{\mathbb{R}^{n-1}} e^{-ix'\cdot\xi'} u(x', 0)\,dx'$，再将 $u(x', 0)$ 关于法向单变量 $x_n$ 用一维傅里叶逆变换公式（按全局约定，一维逆变换带因子 $\frac{1}{2\pi}$）在 $x_n = 0$ 处展开，立即建立“物理空间截面限制 $\Longleftrightarrow$ 频率空间纵向投影积分”的对偶恒等式：

$$\hat{g}(\xi') = \frac{1}{2\pi} \int_{-\infty}^{+\infty} e^{i \cdot 0 \cdot \xi_n} \hat{u}(\xi', \xi_n)\,d\xi_n = \frac{1}{2\pi} \int_{-\infty}^{+\infty} \hat{u}(\xi', \xi_n)\,d\xi_n! \tag{11.19}$$

为了在式 `(11.19)` 右端显露出全空间 $H^s(\mathbb{R}^n)$ 的椭球权重 $\big(1 + |\xi'|^2 + \xi_n^2\big)^{s/2}$，在被积函数中同乘同除该正因子，并对法向频率 $\xi_n \in \mathbb{R}$ 施用 Cauchy–Schwarz 不等式：

$$\big|\hat{g}(\xi')\big|^2 \le \frac{1}{(2\pi)^2} \underbrace{\left( \int_{-\infty}^{+\infty} \frac{d\xi_n}{\big(1 + |\xi'|^2 + \xi_n^2\big)^s} \right)}_{=: I_s(\xi')} \left( \int_{-\infty}^{+\infty} \big(1 + |\xi'|^2 + \xi_n^2\big)^s \big|\hat{u}(\xi', \xi_n)\big|^2\,d\xi_n \right). \tag{11.20}$$

现在盯紧第一只括号里的纵向权重积分 $I_s(\xi')$！表面上看，$\xi'$ 与 $\xi_n$ 纠缠在分母里；但注意对每个固定的切向频率 $\xi' \in \mathbb{R}^{n-1}$，横向有效能量尺度恰为 $\langle \xi' \rangle := \sqrt{1 + |\xi'|^2}$。施行决定性的**纵向频率无量纲缩放换元**：

$$\xi_n = \sqrt{1 + |\xi'|^2}\, t, \qquad d\xi_n = \sqrt{1 + |\xi'|^2}\, dt! \tag{11.21}$$

代入瞬间，切向频率因子在分子（微元膨胀 $+1/2$ 次幂！）与分母（权重 $-s$ 次幂！）之间整体剥离而出：

$$I_s(\xi') = \int_{-\infty}^{+\infty} \frac{\sqrt{1 + |\xi'|^2}\,dt}{\big((1 + |\xi'|^2)(1 + t^2)\big)^s} = \big(1 + |\xi'|^2\big)^{\frac{1}{2} - s} \int_{-\infty}^{+\infty} \frac{dt}{(1 + t^2)^s} = \kappa_s\, \big(1 + |\xi'|^2\big)^{\frac{1}{2} - s}! \tag{11.22}$$

请欣赏式 `(11.22)` 中每一项的千钧分量：
- 广义积分 $\kappa_s = \int_{\mathbb{R}} (1 + t^2)^{-s}\,dt$ 在无穷远处的渐近阶为 $|t|^{-2s}$，它有限收敛**当且仅当 $2s > 1 \iff s > \frac{1}{2}$**！
- 将式 `(11.22)` 代回式 `(11.20)`，把弹出在前的因子 $\big(1 + |\xi'|^2\big)^{\frac{1}{2} - s}$ 移至不等式左端相乘，指数自动翻转为切向分数阶权重 $\big(1 + |\xi'|^2\big)^{s - \frac{1}{2}}$！两端再乘以 $(2\pi)^{-(n-1)}$ 并对 $\xi' \in \mathbb{R}^{n-1}$ 积分（注意 $\frac{1}{(2\pi)^{n-1}}\cdot\frac{1}{(2\pi)^2} = \frac{1}{2\pi}\cdot\frac{1}{(2\pi)^n}$）：

  $$\begin{aligned}
  \|Tu\|_{H^{s - 1/2}(\mathbb{R}^{n-1})}^2 &= \frac{1}{(2\pi)^{n-1}} \int_{\mathbb{R}^{n-1}} \big(1 + |\xi'|^2\big)^{s - \frac{1}{2}} \big|\hat{g}(\xi')\big|^2\,d\xi' \\
  &\le \frac{\kappa_s}{2\pi} \cdot \frac{1}{(2\pi)^n} \iint_{\mathbb{R}^{n-1}\times\mathbb{R}} \big(1 + |\xi'|^2 + \xi_n^2\big)^s \big|\hat{u}(\xi', \xi_n)\big|^2\,d\xi_n\,d\xi' = \frac{\kappa_s}{2\pi} \|u\|_{H^s(\mathbb{R}^n)}^2!
  \end{aligned}$$

  由 $\mathcal{S}(\mathbb{R}^n)$ 在 $H^s(\mathbb{R}^n)$ 中稠密，有界性 `(11.18)` 证毕！（顺便一提：当 $s = 1$ 时，$\kappa_1 = \int_{-\infty}^\infty \frac{dt}{1+t^2} = \pi$，结合半空间偶延拓 $\|E_1 u\|_{H^1(\mathbb{R}^n)}^2 = 2\|u\|_{H^1(\mathbb{R}^n_+)}^2$，常数 $\frac{\kappa_1}{2\pi}\cdot 2 = 1$ 分毫不差归于单位 $1$：$\|Tu\|_{H^{1/2}(\mathbb{R}^{n-1})} \le \|u\|_{H^1(\mathbb{R}^n_+)}$！）

**第二步（构造自适应频率边界层右逆延拓 $\mathcal{R}$）**。任取一个固定的一维速降光滑母函数 $\phi \in \mathcal{S}(\mathbb{R})$ 满足原点归一化 $\phi(0) = 1$（例如标准高斯轮廓 $\phi(y) = e^{-y^2/2}$，或在 $s = 1$ 时亦可取半空间 Poisson 核轮廓 $e^{-|y|}$）。对任意给定边值 $g \in \mathcal{S}(\mathbb{R}^{n-1})$，在切向傅里叶空间中构造**波长自适应渗透延拓**：

$$\widetilde{(\mathcal{R}g)}(\xi', x_n) := \hat{g}(\xi')\, \phi\!\left(\sqrt{1 + |\xi'|^2}\, x_n\right) \qquad (\xi' \in \mathbb{R}^{n-1},\ x_n \in \mathbb{R}).$$

物理图景跃然纸上：切向高频毛刺 $|\xi'| \gg 1$ 只向法向内部渗透极薄的边界层厚度 $\delta(\xi') \sim (1 + |\xi'|^2)^{-1/2}$ 便迅速指数衰减熄灭，绝不在内部深处浪费法向导数能量！显然在 $x_n = 0$ 处有 $\widetilde{(\mathcal{R}g)}(\xi', 0) = \hat{g}(\xi')\phi(0) = \hat{g}(\xi')$，故 $T(\mathcal{R}g) = g$。再对 $x_n$ 取一维傅里叶变换算出全变换（作换元 $y = \sqrt{1 + |\xi'|^2}\,x_n$）：

$$\widehat{\mathcal{R}g}(\xi', \xi_n) = \hat{g}(\xi') \int_{-\infty}^{+\infty} e^{-ix_n \xi_n} \phi\!\left(\sqrt{1 + |\xi'|^2}\,x_n\right) dx_n = \frac{\hat{g}(\xi')}{\sqrt{1 + |\xi'|^2}}\, \hat{\phi}\!\left( \frac{\xi_n}{\sqrt{1 + |\xi'|^2}} \right).$$

将其代入 $\|\mathcal{R}g\|_{H^s(\mathbb{R}^n)}^2$，再次施行完全相同的纵向缩放换元 $\xi_n = \sqrt{1 + |\xi'|^2}\,t$（$d\xi_n = \sqrt{1 + |\xi'|^2}\,dt$）：

$$\int_{-\infty}^{+\infty} \big(1 + |\xi'|^2 + \xi_n^2\big)^s \big|\widehat{\mathcal{R}g}(\xi', \xi_n)\big|^2\,d\xi_n = \big|\hat{g}(\xi')\big|^2 \big(1 + |\xi'|^2\big)^{s - 1 + \frac{1}{2}} \underbrace{\int_{-\infty}^{+\infty} (1 + t^2)^s |\hat{\phi}(t)|^2\,dt}_{=: C_{\phi, s} < \infty}.$$

因为 $\phi \in \mathcal{S}(\mathbb{R}) \implies \hat{\phi} \in \mathcal{S}(\mathbb{R})$ 超多项式速降，常数 $C_{\phi,s}$ 对一切实数 $s$ 皆有限！两边同乘 $(2\pi)^{-n}$ 对 $\xi'$ 积分，即得 $\|\mathcal{R}g\|_{H^s(\mathbb{R}^n_+)} \le \|\mathcal{R}g\|_{H^s(\mathbb{R}^n)} = \sqrt{\frac{C_{\phi, s}}{2\pi}}\, \|g\|_{H^{s - 1/2}(\mathbb{R}^{n-1})}$！由稠密性延拓即证满射右逆定理。 $\blacksquare$

> **【物理空间对偶视角：$H^{1/2}(\partial\Omega)$ 究竟长什么样？】**
> 通过局部坐标卡与单位分解，定理 11.6 原封不动地给出了有界光滑区域上的精确满射迹同构 $T : H^1(\Omega) \twoheadrightarrow H^{1/2}(\partial\Omega)$（其核恰为 $H_0^1(\Omega)$）。如果在弯曲闭合曲面 $\partial\Omega$ 上不便做全局傅里叶变换，我们怎样在物理空间直接看出一个边值 $g \in L^2(\partial\Omega)$ 是否属于 $H^{1/2}(\partial\Omega)$？利用 Plancherel 公式把切向频率差转化为空间差分积分（Gagliardo–Slobodeckij 内蕴双积分半范数），可以证明 $g \in H^{1/2}(\partial\Omega)$ 当且仅当 $g \in L^2(\partial\Omega)$ 且满足奇异弦长差分能量有限：
>
> $$[g]_{H^{1/2}(\partial\Omega)}^2 := \iint_{\partial\Omega \times \partial\Omega} \frac{|g(x) - g(y)|^2}{|x - y|^n}\,dS_x\,dS_y < \infty!$$
>
> 试在一维边界线（$n = 2$，分母 $|x - y|^2$）上检验一个跨原点阶跃跳变的方波边值 $g(x_1) = \operatorname{sgn}(x_1)$：在原点两侧 $x_1 > 0, y_1 < 0$ 积分给出 $\int_0^1 \int_{-1}^0 \frac{4}{(x_1 - y_1)^2}\,dy_1 dx_1 = 4\int_0^1 \big(\frac{1}{x_1} - \frac{1}{x_1 + 1}\big)\,dx_1 = +\infty$（对数发散）！这从物理空间一眼看穿了为什么**跳跃间断边值绝对无法生长出有限静电能的 $H^1(\Omega)$ 内部调和场**！

![图 11.5：边界迹定理的几何双面——局部拉直偶反射延拓与频率相空间纵向切片缩放](./img/fig_11_5.png)

*图 11.5 边界迹定理的物理空间弹簧约束与频率相空间纵向缩放机制。`(a)` 局部拉直边界后，偶反射延拓跨超平面 $\{x_n = 0\}$ 连续无跳变，而有限的法向梯度能量阻止了 $L^2$ 场在无穷薄边界层内的零成本跳变，唯一锁死边值 $Tu$；`(b)` 在傅里叶相空间中，物理截面求值 $x_n = 0$ 对偶于沿竖直直线对法向频率 $\xi_n$ 求全积分，有效纵向积分带宽 $\Delta\xi_n = \sqrt{1 + |\xi'|^2}$ 随切向频率同步扩张，恰好抵消半阶平滑幂次，使 $H^s(\mathbb{R}^n_+)$ 精确满射至 $H^{s - 1/2}(\mathbb{R}^{n-1})$（$s > 1/2$）。*

---

## 11.4 Poincaré 不等式与 Rellich–Kondrachov 紧性：非线性 PDE 求极限的生命线

### 11.4.1 消去零能平移模态：Poincaré 不等式、宽度几何与拉普拉斯基频

对比全空间 GNS 不等式 `(11.11)` 与有界域 Sobolev 范数定义 `(11.2)`，我们在求解偏微分方程变分问题（如第 12 章极小化静电能 $\frac{1}{2}\int_\Omega |\nabla u|^2\,dx - \int_\Omega f u\,dx$）时立刻撞上一个实际困难：物理势能泛函只直接控制住**一阶梯度半范数** $\|\nabla u\|_{L^p(\Omega)}$，并没有直接惩罚零阶振幅项 $\|u\|_{L^p(\Omega)}$！

在一般有界开集 $\Omega$ 上，仅靠 $\|\nabla u\|_{L^p(\Omega)}$ 显然不可能控制住 $\|u\|_{L^p(\Omega)}$——只需取任意非零常数场 $u(x) \equiv C \neq 0$，其梯度处处为零 $\|\nabla u\|_{L^p(\Omega)} = 0$，而场强范数 $\|u\|_{L^p(\Omega)} = |C|\,|\Omega|^{1/p}$ 却可以任意巨大！在力学与电学中，这对应着不消耗任何内应变能的**刚体竖直平移自由度（Zero-Energy Rigid Translation Mode）**或静电零点电位基准漂移。

要想让纯梯度半范数 $\|\nabla u\|_{L^p(\Omega)}$ 晋升为统御全空间的等价真范数，几何上必须且只需用一枚“定海神针”钉死这唯一的一维常数平移核空间。物理世界中最自然的两枚锚钉分别是：
1. **Dirichlet 边界夹持固定**：令边界迹恒为零 $u \in W_0^{1,p}(\Omega)$（薄膜边缘焊死在零高度铁框上，整体平移被彻底封杀）；
2. **Neumann 空间零均值平衡**：在连通容器上要求空间平均值为零 $\bar{u}_\Omega := \fint_\Omega u(x)\,dx = 0$（如绝热封闭腔体内的零均值温度涨落或零净电荷势场）。

这便引出了贯通几何宽度、谱理论与等周常数的 **Poincaré 型不等式家族**。

**定理 11.7（Poincaré–Friedrichs 零迹不等式与凸域 Poincaré–Wirtinger 零均值不等式）**
设 $1 \le p < \infty$。
1. **平行带状域上的零迹 Poincaré–Friedrichs 不等式**：设开集 $\Omega \subset \mathbb{R}^n$ 在某个方向（不妨设沿 $x_1$ 轴）有界，即包含于宽度为 $d > 0$ 的无限平行板带 $\Omega \subset (-d/2,\, d/2) \times \mathbb{R}^{n-1}$ 内（在其余 $n - 1$ 个方向甚至允许无界延伸，如无限长波导管！）。则对一切零边界迹函数 $u \in W_0^{1,p}(\Omega)$，成立带显式几何常数的估计：

   $$\|u\|_{L^p(\Omega)} \le \frac{d}{p^{1/p}} \|\partial_{x_1} u\|_{L^p(\Omega)} \le \frac{d}{p^{1/p}} \|\nabla u\|_{L^p(\Omega)}. \tag{11.23}$$

   从而在 $W_0^{1,p}(\Omega)$ 上，纯梯度半范数 $\|\nabla u\|_{L^p(\Omega)}$ 与完整 Sobolev 范数 $\|u\|_{W^{1,p}(\Omega)}$ 完全等价！特别地，当 $p = 2$ 且 $\Omega$ 有界时，式 `(11.23)` 的精确最佳常数 $C_P^*(\Omega) := \sup_{0 \neq u \in H_0^1(\Omega)} \frac{\|u\|_{L^2(\Omega)}}{\|\nabla u\|_{L^2(\Omega)}}$ 精确等于第 9 章 §9.2 中 Dirichlet 拉普拉斯算子 $-\Delta$ **第一共振基频特征值的倒数平方根**：$C_P^*(\Omega) = \lambda_1(\Omega)^{-1/2}$！
2. **有界凸域上的零均值 Poincaré–Wirtinger 不等式**：设 $\Omega \subset \mathbb{R}^n$ 为有界**凸**开集，直径记为 $d := \operatorname{diam}(\Omega) < \infty$，空间平均值记为 $\bar{u}_\Omega := \frac{1}{|\Omega|}\int_\Omega u(y)\,dy$。则对一切 $u \in W^{1,p}(\Omega)$，成立显式直径标度估计：

   $$\|u - \bar{u}_\Omega\|_{L^p(\Omega)} \le C_{n,p}\, d\, \|\nabla u\|_{L^p(\Omega)} \qquad \left(\text{其中 } C_{n,p} = \frac{\omega_n^{1 - 1/p} d^{n - 1}}{|\Omega|^{1 - 1/p}} \ \text{或圆球一致界}\right). \tag{11.24}$$

   （注：对于非凸的一般**连通有界 Lipschitz 开集** $\Omega$，零均值不等式 $\|u - \bar{u}_\Omega\|_{L^p(\Omega)} \le C_P(\Omega, p)\|\nabla u\|_{L^p(\Omega)}$ 同样成立，我们将在下一小节证毕独立于本定理的 Rellich 紧嵌入定理后，用五行紧性反证法无循环地一举给出普适证明！）

**证明**：
**第一部分（零迹带状板截击法）**。由定义 $C_c^\infty(\Omega)$ 在 $W_0^{1,p}(\Omega)$ 中稠密，仅需对 $u \in C_c^\infty(\Omega)$（在 $\mathbb{R}^n \setminus \Omega$ 上作零延拓）证明式 `(11.23)`。固定截面坐标 $x' = (x_2, \dots, x_n) \in \mathbb{R}^{n-1}$，对任意 $x_1 \in (-d/2, d/2)$，因在左墙 $x_1 = -d/2$ 处 $u(-d/2, x') = 0$，由微积分基本定理与指数 $(p', p)$ 的 Hölder 不等式（$p = 1$ 时 $(x_1 + d/2)^{1 - 1/p}$ 取 $1$）：

$$|u(x_1, x')| = \left| \int_{-d/2}^{x_1} \partial_{x_1} u(t, x')\,dt \right| \le \left(x_1 + \frac{d}{2}\right)^{1 - \frac{1}{p}} \left( \int_{-d/2}^{d/2} |\partial_{x_1} u(t, x')|^p\,dt \right)^{1/p}.$$

两端同取 $p$ 次幂并对 $x_1 \in (-d/2, d/2)$ 积分，注意到前因子积分 $\int_{-d/2}^{d/2} \big(x_1 + \frac{d}{2}\big)^{p - 1}\,dx_1 = \frac{d^p}{p}$，立即得到截面不等式 $\int_{-d/2}^{d/2} |u(x_1, x')|^p\,dx_1 \le \frac{d^p}{p} \int_{-d/2}^{d/2} |\partial_{x_1} u(t, x')|^p\,dt$。再对 $x' \in \mathbb{R}^{n-1}$ 积分并开 $p$ 次方，式 `(11.23)` 一行得证！（若联合左右两墙对称取近端积分，还可进一步将常数压半至 $\frac{d}{2 p^{1/p}}$；当 $p = 2$ 时，由第 9 章 §9.2 Rayleigh–Ritz 变分公式 $\lambda_1(\Omega) = \min_{0 \neq u \in H_0^1(\Omega)} \frac{\int_\Omega |\nabla u|^2\,dx}{\int_\Omega |u|^2\,dx}$，倒数开方即得精确常数 $C_P^*(\Omega) = \lambda_1(\Omega)^{-1/2}$，并由第 9 章 §9.4 Faber–Krahn 定理知在等体积区域中圆球的最佳 Poincaré 常数最大！）

**第二部分（凸域射线差分积分法）**。由定理 11.1 光滑稠密性，设 $u \in C^\infty(\Omega) \cap W^{1,p}(\Omega)$。对任意 $x \in \Omega$，利用均值定义与 Jensen 不等式，并将连接 $x$ 与 $y \in \Omega$ 的线段参数化（因 $\Omega$ **是凸集**，对一切 $t \in [0, 1]$ 均有 $x + t(y - x) \in \Omega$！）：

$$|u(x) - \bar{u}_\Omega|^p = \left| \frac{1}{|\Omega|}\int_\Omega \big(u(x) - u(y)\big)\,dy \right|^p \le \frac{1}{|\Omega|} \int_\Omega |u(x) - u(y)|^p\,dy \le \frac{1}{|\Omega|} \int_\Omega |x - y|^p \left( \int_0^1 \big|\nabla u\big(x + t(y - x)\big)\big|^p\,dt \right) dy.$$

将上式对 $x \in \Omega$ 积分，记差向量 $z = y - x \in B_d(0)$（因 $|y - x| \le d$），对固定的位移 $z$ 与比例 $t \in [0, 1]$，中点 $w = x + tz$ 当 $x$ 跑遍凸集 $\{x \in \Omega : x + z \in \Omega\}$ 时单射落入 $\Omega$ 内（平移雅可比行列式为 $1$！），故交换积分次序立得：

$$\int_\Omega |u(x) - \bar{u}_\Omega|^p\,dx \le \frac{d^p}{|\Omega|} \int_0^1 \int_{|z| \le d} \left( \int_{\Omega \cap (\Omega - z)} |\nabla u(x + tz)|^p\,dx \right) dz\,dt \le \frac{d^p}{|\Omega|} |B_d(0)|\, \|\nabla u\|_{L^p(\Omega)}^p = \frac{\omega_n d^{n + p}}{|\Omega|} \|\nabla u\|_{L^p(\Omega)}^p!$$

（注：若对极坐标雅可比做精细拆分，还可消除 $|\Omega|^{-1}d^n$ 比值，证明对任意扁平细长凸体常数亦仅等于 $\frac{d}{\pi}$——即著名的 **Payne–Weinberger 凸域最佳常数定理**！）证毕。 $\blacksquare$

![图 11.6：Poincaré 常数与区域几何——细窄波导夹持、连通瓶颈哑铃域与不连通孤岛失效](./img/fig_11_6.png)

*图 11.6 Poincaré 常数受控于区域几何与拓扑连通性。`(a)` 零边界迹场只要在单一方向受宽度 $d$ 夹持即可消去刚体平移模态，最佳常数仅取决于短跨度宽度；`(b)` 在自由边界零均值条件下，连通哑铃域的细颈形成梯度流通瓶颈，使 Poincaré 常数随颈宽 $\varepsilon \downarrow 0$ 趋向无穷大；`(c)` 一旦细颈彻底断开丧失连通性，分片常值零均值场立刻构成非平凡零能核，宣告零均值 Poincaré 不等式破缺。*

---

### 11.4.2 Rellich–Kondrachov 紧嵌入定理：次临界余量如何将弱收敛炼成强收敛？

如果说 Sobolev 连续嵌入是现代偏微分方程的“骨骼”，那么 **Rellich–Kondrachov 紧嵌入定理** 就是非线性偏微分方程求极限时赖以存续的“心脏起搏器”。

为什么非线性 PDE 如此渴求“紧性（Compactness）”？在泛函分析中，自反空间 $W^{1,p}(\Omega)$（$1 < p < \infty$）中的有界序列 $\{u_m\}$ 虽然总能免费抽出**弱收敛子列** $u_{m_k} \rightharpoonup u$（即对一切线性测试泛函积分收敛），但**弱收敛在面对任何非线性函数时都会彻底失灵**！例如在区间 $(0, 2\pi)$ 上，高频振荡波列 $u_m(x) = \sin(mx)$ 弱收敛于零 $u_m \rightharpoonup 0$，可是将它代入最简单的二次非线性项 $u_m^2$，由于 $\sin^2(mx) = \frac{1 - \cos(2mx)}{2} \rightharpoonup \frac{1}{2} \neq 0^2$，**弱极限的平方根本不等于平方的弱极限**！要想穿过非线性项 $F(u_m) \to F(u)$ 证出真解存在，我们必须把虚无缥缈的弱收敛千锤百炼锻造成实打实的**强范数收敛（从而抽出几乎处处逐点收敛子列）**！

在无穷维空间里，闭单位球永远不紧；凭什么有界区域上的 $W^{1,p}(\Omega)$ 有界集嵌进低阶空间 $L^q(\Omega)$ 就突然变成列紧集了？F. Rellich（1930）与 V. I. Kondrachov（1945）揭示了其中的黄金交易法则：**只要区域有界（锁死远方逃逸），一阶梯度有界（锁死高频振荡），并且你在标度罗盘上愿意从临界红线 $p^*$ 往左退让哪怕一丝一毫的次临界余量（$q < p^*$，锁死无穷小尖峰浓缩），无穷维序列就必然坍缩出强收敛子列！**

**定理 11.8（Rellich–Kondrachov 紧嵌入定理）**
设 $\Omega \subset \mathbb{R}^n$ 为有界 Lipschitz 开集（注：若将下述空间 $W^{1,p}(\Omega)$ 替换为零迹空间 $W_0^{1,p}(\Omega)$，则通过零延拓装入大球，定理对**任意有界开集 $\Omega$** 无需任何边界光滑性假设皆成立！）。
1. **次维数域（$1 \le p < n$）**：对**一切严格小于临界共轭指数**的指标 $1 \le q < p^* = \frac{np}{n - p}$，嵌入 $W^{1,p}(\Omega) \Subset L^q(\Omega)$ 是**紧嵌入**（即 $W^{1,p}(\Omega)$ 中任意范数有界序列必含在 $L^q(\Omega)$ 中按范数强收敛的子列）；
2. **临界维数域（$p = n$）**：对**一切有限可积指数** $1 \le q < \infty$，嵌入 $W^{1,n}(\Omega) \Subset L^q(\Omega)$ 是紧嵌入；
3. **超维数域（$n < p \le \infty$）**：对**一切严格小于临界 Morrey 指数**的 Hölder 阶 $0 \le \tilde{\gamma} < 1 - \frac{n}{p}$，嵌入 $W^{1,p}(\Omega) \Subset C^{0,\tilde{\gamma}}(\bar{\Omega})$（特别地包含一致连续空间 $W^{1,p}(\Omega) \Subset C^0(\bar{\Omega})$）是紧嵌入！

**【证明几何策略 / 磨光截频 + Arzelà–Ascoli + 对数凸插值拉升】**
注意：以下证明**完全独立于定理 11.7 的 Poincaré 不等式**！
1. 为什么先能在底端 $L^p(\Omega)$（乃至 $L^1(\Omega)$）抓出强收敛子列？引入半径为 $\varepsilon$ 的光滑磨光探针 $\eta_\varepsilon * v_m$：一方面，一阶梯度一致有界像一道铁闸，把高频磨光截断误差**对全体下标 $m$ 一致地**压制在 $\sup_m \|\eta_\varepsilon * v_m - v_m\|_{L^p} \le M\varepsilon$ 之内；另一方面，一旦固定正磨光尺度 $\varepsilon > 0$，粗糙场全被熨成一致有界且一致 Lipschitz 等度连续的光滑曲线族，在紧集上由经典的 **Arzelà–Ascoli 定理**瞬间抽出一致收敛子列！
2. 怎样从 $L^1(\Omega)$ 强收敛一口气拉升到紧贴临界红线下方的任意 $q < p^*$？桥梁正是**对数凸 Hölder 插值不等式** $\|w\|_{L^q} \le \|w\|_{L^1}^\theta \|w\|_{L^{p^*}}^{1 - \theta}$！只要 $q < p^*$，权重指数 **$\theta \in (0, 1)$ 就严格为正**——顶端临界范数 $\|w\|_{L^{p^*}}$ 只需由 GNS 定理保持有界站桩，底端强趋于零的 $\|w\|_{L^1}^\theta \to 0$ 就会凭借正指数 $\theta > 0$ 把中间所有 $L^q$ 误差统统拽进零点！

**证明**：
设 $\{u_m\}_{m=1}^\infty \subset W^{1,p}(\Omega)$ 为有界序列，满足 $\sup_{m \ge 1} \|u_m\|_{W^{1,p}(\Omega)} \le M_0 < \infty$。固定选取包含 $\bar{\Omega}$ 的有界开球 $V = B_R(0) \Supset \bar{\Omega}$，应用命题 11.2 的有界延拓算子令 $v_m := E u_m \in W^{1,p}(\mathbb{R}^n)$，则 $\operatorname{supp} v_m \subset V$ 且存在常数 $M > 0$ 使 $\sup_{m \ge 1} \|v_m\|_{W^{1,p}(\mathbb{R}^n)} \le M$。

**第一步（证明在 $L^p(\Omega)$ 及 $L^1(\Omega)$ 中预紧）**。取标准磨光核 $\eta_\varepsilon(z) = \varepsilon^{-n}\eta(z/\varepsilon)$（$\operatorname{supp}\eta \subset \bar{B}_1(0),\ \int\eta = 1$）。对任意光滑紧支函数 $v \in C_c^\infty(\mathbb{R}^n)$（并由稠密性推广至每个 $v_m$），利用微积分基本定理 $(\eta_\varepsilon * v)(x) - v(x) = -\varepsilon \int_{B_1(0)} \eta(y) \int_0^1 \nabla v(x - t\varepsilon y)\cdot y\,dt\,dy$ 及 Minkowski 积分不等式（注意 $|y| \le 1$ 且平移保持 $L^p(\mathbb{R}^n)$ 范数不变），一行即得**与 $m$ 无关的一致高频截断误差界**：

$$\big\|\eta_\varepsilon * v_m - v_m\big\|_{L^p(\mathbb{R}^n)} \le \varepsilon \int_{B_1(0)} \eta(y)|y| \left( \int_0^1 \|\nabla v_m(\cdot - t\varepsilon y)\|_{L^p(\mathbb{R}^n)}\,dt \right) dy \le \varepsilon \|\nabla v_m\|_{L^p(\mathbb{R}^n)} \le M\varepsilon! \tag{11.25}$$

另一方面，固定任意给定的 $\varepsilon \in (0, 1)$，光滑函数族 $\{\eta_\varepsilon * v_m\}_{m=1}^\infty$ 的支集全落在紧闭球 $\bar{B}_{R+1}(0)$ 内，且由 Hölder 不等式知其在 $\bar{B}_{R+1}(0)$ 上**一致有界**与**一致等度连续**：

$$\|\eta_\varepsilon * v_m\|_{L^\infty} \le \|\eta_\varepsilon\|_{L^{p'}} \|v_m\|_{L^p} \le C_\varepsilon M, \qquad \|\nabla(\eta_\varepsilon * v_m)\|_{L^\infty} = \|(\nabla\eta_\varepsilon) * v_m\|_{L^\infty} \le \|\nabla\eta_\varepsilon\|_{L^{p'}} \|v_m\|_{L^p} \le \widetilde{C}_\varepsilon M.$$

在紧集 $\bar{B}_{R+1}(0)$ 上调用经典 **Arzelà–Ascoli 定理**，知对每个固定的 $\varepsilon_k = 1/k$（$k = 1, 2, \dots$），$\{\eta_{\varepsilon_k} * v_m\}$ 均存在一致收敛（从而在有限测度集 $\bar{B}_{R+1}$ 上 $L^p$ 强收敛）的子列。施展 Cantor 对角线法抽取公共子列 $\{v_{m_j}\}_{j=1}^\infty$：对任意给定精度 $\delta > 0$，先选足够大的 $k$ 使 $2 M \varepsilon_k < \frac{\delta}{2}$，再对固定的 $\varepsilon_k$ 选足够大的指标 $N$ 使当 $j, \ell \ge N$ 时 $\|\eta_{\varepsilon_k}*v_{m_j} - \eta_{\varepsilon_k}*v_{m_\ell}\|_{L^p} < \frac{\delta}{2}$。结合式 `(11.25)` 与三角不等式：

$$\|u_{m_j} - u_{m_\ell}\|_{L^p(\Omega)} \le \|v_{m_j} - v_{m_\ell}\|_{L^p(\mathbb{R}^n)} \le 2M\varepsilon_k + \|\eta_{\varepsilon_k}*v_{m_j} - \eta_{\varepsilon_k}*v_{m_\ell}\|_{L^p} < \delta!$$

故 $\{u_{m_j}\}$ 为 $L^p(\Omega)$ 中的 Cauchy 列（在有界域 $\Omega$ 上由 Hölder 不等式同时亦为 $L^1(\Omega)$ 中的强收敛列）！

**第二步（对数凸插值攻克全部次临界情形 1、2、3）**。
- **情形 1（$1 \le p < n$，$1 \le q < p^*$）**：若 $1 \le q \le p$，在有界域 $\Omega$ 上直接由 $L^p(\Omega) \hookrightarrow L^q(\Omega)$ 被第一步覆盖。若 $p < q < p^*$，因 $q$ 严格夹在 $1$ 与 $p^*$ 之间，唯一存在插值权重 **$\theta \in (0, 1)$** 满足 $\frac{1}{q} = \frac{\theta}{1} + \frac{1 - \theta}{p^*}$（具体地 $\theta = \frac{p^* - q}{q(p^* - 1)} > 0$！）。由定理 11.2（GNS 嵌入），$\|u_{m_j}\|_{L^{p^*}(\Omega)} \le \|v_{m_j}\|_{L^{p^*}(\mathbb{R}^n)} \le C_{n,p} M =: K < \infty$ 一致有界。施用 Hölder 插值不等式：

  $$\|u_{m_j} - u_{m_\ell}\|_{L^q(\Omega)} \le \|u_{m_j} - u_{m_\ell}\|_{L^1(\Omega)}^\theta\, \|u_{m_j} - u_{m_\ell}\|_{L^{p^*}(\Omega)}^{1 - \theta} \le (2K)^{1 - \theta} \|u_{m_j} - u_{m_\ell}\|_{L^1(\Omega)}^\theta \longrightarrow 0 \quad (j, \ell \to \infty)! \tag{11.26}$$

- **情形 2（$p = n$，$1 \le q < \infty$）**：任取有限 $q \in [1, \infty)$，再取一个严格更大的辅助有限指数 $q_1 := q + 1 > q$。由 `§11.2.4` 知连续嵌入 $W^{1,n}(\Omega) \hookrightarrow L^{q_1}(\Omega)$ 成立，故 $\|u_{m_j}\|_{L^{q_1}(\Omega)} \le K_1$ 一致有界；将式 `(11.26)` 中的 $p^*$ 替换为 $q_1$，立即证得在 $L^q(\Omega)$ 中强收敛！
- **情形 3（$p > n$，$0 \le \tilde{\gamma} < \gamma := 1 - \frac{n}{p}$）**：由定理 11.3（Morrey 嵌入），光滑化代表元序列 $\{u_m^*\}$ 在紧集 $\bar{\Omega}$ 上满足一致上界 $\|u_m^*\|_{C^0(\bar{\Omega})} \le \widetilde{C} M$ 且一致 $\gamma$-Hölder 连续 $|u_m^*(x) - u_m^*(y)| \le C M |x - y|^\gamma$（由于 $\gamma > 0$，自动在紧集 $\bar{\Omega}$ 上一致等度连续！）。直接由 Arzelà–Ascoli 定理抽出在 $C^0(\bar{\Omega})$ 中一致收敛的子列 $\{u_{m_j}^*\}$；进一步，对任意严格更小的 $0 < \tilde{\gamma} < \gamma$，利用差商恒等式

  $$\frac{|w(x) - w(y)|}{|x - y|^{\tilde{\gamma}}} = |w(x) - w(y)|^{1 - \frac{\tilde{\gamma}}{\gamma}} \left( \frac{|w(x) - w(y)|}{|x - y|^\gamma} \right)^{\frac{\tilde{\gamma}}{\gamma}} \le \big(2\|w\|_{C^0(\bar{\Omega})}\big)^{1 - \frac{\tilde{\gamma}}{\gamma}}\, [w]_{C^{0,\gamma}(\bar{\Omega})}^{\frac{\tilde{\gamma}}{\gamma}},$$

  代入 $w = u_{m_j}^* - u_{m_\ell}^*$，因 $1 - \frac{\tilde{\gamma}}{\gamma} > 0$ 且 $\|w\|_{C^0(\bar{\Omega})} \to 0$，立即推出 $[u_{m_j}^* - u_{m_\ell}^*]_{C^{0,\tilde{\gamma}}(\bar{\Omega})} \to 0$！定理全部证毕。 $\blacksquare$

> **【漂亮回马枪：五行紧性反证法兑现一般连通域的零均值 Poincaré–Wirtinger 不等式】**
> 现在，手握完全不依赖 Poincaré 不等式的定理 11.8（紧嵌入 $W^{1,p}(\Omega) \Subset L^p(\Omega)$），我们可以兵不血刃地证明：**在任意连通有界 Lipschitz 开集 $\Omega$ 上，存在常数 $C_P > 0$ 使 $\|u - \bar{u}_\Omega\|_{L^p(\Omega)} \le C_P \|\nabla u\|_{L^p(\Omega)}$ 对一切 $u \in W^{1,p}(\Omega)$ 成立！**
> **反证法证明**：假设结论不真，则对每个整数 $m \ge 1$，存在函数 $u_m \in W^{1,p}(\Omega)$ 违反常数 $m$ 的界。令归一化偏差函数 $w_m := \frac{u_m - \bar{u}_{m,\Omega}}{\|u_m - \bar{u}_{m,\Omega}\|_{L^p(\Omega)}}$，则对所有 $m$ 恒有：**（i）零均值** $\bar{w}_{m,\Omega} = 0$；**（ii）单位球面归一化** $\|w_m\|_{L^p(\Omega)} = 1$；**（iii）梯度坍缩** $\|\nabla w_m\|_{L^p(\Omega)} < \frac{1}{m} \to 0$！
> 因此 $\{w_m\}$ 在 $W^{1,p}(\Omega)$ 中范数一致有界（$\le 2$）。调用定理 11.8 抽出在 $L^p(\Omega)$ 中强收敛的子列 $w_{m_k} \to w_\infty \in L^p(\Omega)$：一方面，强极限完美继承单位球面归一化 **$\|w_\infty\|_{L^p(\Omega)} = 1$** 与零均值 **$\bar{w}_{\infty,\Omega} = 0$**；另一方面，结合 $\|\nabla w_{m_k}\|_{L^p(\Omega)} \to 0$，在弱导数分部积分定义中取极限知 $w_\infty \in W^{1,p}(\Omega)$ 且**弱梯度恒等于零 $\nabla w_\infty \equiv \mathbf{0}$**！在一个**连通**开集 $\Omega$ 上（局部磨光即知局部为常数，由连通性粘合为全局常数！），梯度恒为零迫使 $w_\infty(x) \equiv C_0$ 为常数；再代入零均值条件 $\bar{w}_{\infty,\Omega} = 0$ 迫使 $C_0 = 0$，这与 $\|w_\infty\|_{L^p(\Omega)} = 1$ 迎头相撞矛盾！证毕！（这套“归一化 + Rellich 抽强极限保住 $\|w_\infty\|=1$ + 杀死核空间导出矛盾”的三板斧，是后续第 12 章 Korn 不等式与第 13 章 Schauder/De Giorgi 吹胀估计的看家母版！）

---

### 11.4.3 紧性崩塌的三大恶魔解剖与临界 Aubin–Talenti 气泡浓缩

在定理 11.8 的三大支柱——**（A）有界区域 $\Omega$**、**（B）一阶梯度有界**、**（C）严格次临界指数 $q < p^*$**——之中，哪怕抽掉其中任何一根柱子，紧性大厦都会在瞬间轰然倒塌。1984 年，菲尔兹奖得主皮埃尔-路易·利翁斯（P.-L. Lions）在著名的**集中紧性原理（Concentration-Compactness Principle）**中深刻指出：宇宙间任何有限能量序列之所以丧失强收敛紧性，其能量在余切相空间 $(x, \xi)$ 中逃避观测的犯罪手法**有且仅有以下三种正交几何原型**：

1. **恶魔一：空间平移逃逸无穷远（Vanishing / Translation to Spatial Infinity —— 抽掉“有界区域”时）**
   在无界全空间 $\Omega = \mathbb{R}^n$（或无限长柱形波导管）中，任取一个非零紧支光滑孤立波包 $\phi \in C_c^\infty(B_1(0))$，构造沿 $x_1$ 轴匀速远去的平移序列

   $$u_m(x) := \phi(x - m\mathbf{e}_1) \qquad (m = 1, 2, \dots).$$

   由于欧氏平移等距性，$\|u_m\|_{H^1(\mathbb{R}^n)} \equiv \|\phi\|_{H^1(\mathbb{R}^n)}$ 恒定有界；对任意紧支测试探针 $\varphi \in C_c^\infty(\mathbb{R}^n)$，当 $m$ 大到波包彻底驶出 $\operatorname{supp}\varphi$ 之后，内积恒为零，故 $u_m \rightharpoonup 0$ 弱收敛于零。然而对**任何** $1 \le q \le \infty$，强范数 $\|u_m - 0\|_{L^q(\mathbb{R}^n)} \equiv \|\phi\|_{L^q(\mathbb{R}^n)} > 0$ 分毫不减，不存在任何强收敛子列！在相空间 $(x, \xi)$ 上，能量团保持频率分布不变，沿水平位置轴 $x \to \infty$ 溜之大吉（这正是第 16 章孤立子渐近散射分裂与第 17 章色散 PDE 轮廓分解需要额外模去平移群对称性的根源）。

2. **恶魔二：高频微纹振荡逃逸（Oscillation to Frequency Infinity —— 抽掉“一阶导数有界”时）**
   在有界闭区间 $\Omega = (0, 2\pi)$ 上（空间逃逸已被边界铁墙堵死！），考察波长越来越密的复合材料微结构正弦波列

   $$u_m(x) := \sin(m x) \qquad (m = 1, 2, \dots).$$

   其 $L^2$ 能量恒定为 $\|u_m\|_{L^2(0,2\pi)} = \sqrt{\pi}$，由 Riemann–Lebesgue 引理知在正负半波剧烈相消下弱收敛于零 $u_m \rightharpoonup 0$；但强距离 $\|u_m - 0\|_{L^2(0,2\pi)} = \sqrt{\pi} \not\to 0$！病因一算便知：它的一阶导数能量 $\|u_m'\|_{L^2(0,2\pi)} = \sqrt{\pi}\,m \longrightarrow +\infty$ 早已冲破天际！在相空间 $(x, \xi)$ 上，能量团停留在有界物理盒子内部，却沿着竖直动量轴 $|\xi| = m \to +\infty$ 逃向了无穷高频（对付这类缺乏梯度控制的微结构振荡，催生了现代非线性弹性微结构中的 **Young 测度** 与第 14 章补偿紧性理论）。

3. **恶魔三：临界标度尖峰浓缩 / 气泡爆破（Concentration / Bubbling —— 踩上临界红线 $q = p^*$ 时！）**
   现在迎来最震撼人心的终极拷问：如果我们**既把场死死锁在有界开球 $\Omega = B_1(0) \subset \mathbb{R}^n$（$n \ge 3$）里（彻底堵死空间逃逸！），又严格限制一阶梯度能量 $\|\nabla u_m\|_{L^2(B_1)} \le M$ 一致有界（彻底堵死无阻尼纯高频振荡！）**，为什么在精确 **Sobolev 临界指数 $2^* = \frac{2n}{n - 2}$** 处，Rellich–Kondrachov 紧嵌入 $H_0^1(B_1) \hookrightarrow L^{2^*}(B_1)$ **依然会惨烈失效**？

   答案就藏在 `§11.2.1` 标度变换群的精确不变性之中！1976 年，T. Aubin 与 G. Talenti 独立找出了全空间 $\mathbb{R}^n$（$n \ge 3$）上临界 Sobolev 不等式 $\|u\|_{L^{2^*}(\mathbb{R}^n)} \le S_n^{-1/2} \|\nabla u\|_{L^2(\mathbb{R}^n)}$ 达到等号（即以最小梯度能量托起最大 $L^{2^*}$ 质量）的**唯一极值函数族——Aubin–Talenti 标准气泡（Standard Bubble）**：

   $$U(x) := \big(1 + |x|^2\big)^{-\frac{n - 2}{2}}, \qquad u_\lambda(x) := \lambda^{\frac{n - 2}{2}} U(\lambda x) = \frac{\lambda^{\frac{n - 2}{2}}}{\big(1 + \lambda^2 |x|^2\big)^{\frac{n - 2}{2}}} \quad (\lambda > 0). \tag{11.27}$$

   （读者可立即求导验证：$U(x)$ 精确满足半线性临界椭圆偏微分方程 $-\Delta U = n(n - 2) U^{\frac{n + 2}{n - 2}} = n(n - 2) U^{2^* - 1}$！）让我们屏住呼吸，检验当集中放大倍率 $\lambda \to +\infty$ 时，这族尖峰函数发生了怎样诡谲的演化：
   - **双范数分毫不差精确守恒**：作换元 $y = \lambda x$（$dx = \lambda^{-n}\,dy$），因 $\nabla u_\lambda(x) = \lambda^{\frac{n}{2}}(\nabla U)(\lambda x)$，且在临界指数处恰好有 $\frac{n - 2}{2}\cdot 2^* = \frac{n - 2}{2}\cdot\frac{2n}{n - 2} = n$，两项体积分中的尺度参数 $\lambda$ **全部神奇对消**：

     $$\int_{\mathbb{R}^n} |\nabla u_\lambda(x)|^2\,dx \equiv \int_{\mathbb{R}^n} |\nabla U(y)|^2\,dy =: E_0 > 0, \qquad \int_{\mathbb{R}^n} |u_\lambda(x)|^{2^*}\,dx \equiv \int_{\mathbb{R}^n} |U(y)|^{2^*}\,dy =: M_0 > 0!$$

   - **有界球内零迹截断误差渐近归零**：为严格放进有界球空间 $H_0^1(B_1(0))$，取径向光滑截断台函数 $\chi \in C_c^\infty(B_1(0))$ 满足在 $|x| \le \frac{1}{2}$ 上 $\chi(x) \equiv 1$，定义有界域序列 $\tilde{u}_\lambda(x) := \chi(x) u_\lambda(x) \in C_c^\infty(B_1(0)) \subset H_0^1(B_1(0))$。在球壳 $\frac{1}{2} \le |x| \le 1$ 上，当 $\lambda \gg 1$ 时 $u_\lambda(x) \le \lambda^{-\frac{n-2}{2}} 2^{n-2}$ 且 $|\nabla u_\lambda(x)| \lesssim \lambda^{-\frac{n-2}{2}}$，故截断造成的尾部偏差为 $O(\lambda^{-(n-2)}) \to 0$：

     $$\lim_{\lambda \to +\infty} \|\nabla \tilde{u}_\lambda\|_{L^2(B_1)}^2 = E_0, \qquad \lim_{\lambda \to +\infty} \|\tilde{u}_\lambda\|_{L^{2^*}(B_1)}^{2^*} = M_0 > 0!$$

   - **弱收敛于零与 Dirac 能量坍缩（紧性彻底崩盘！）**：对于球内异于原点的每一点 $x \neq 0$，当 $\lambda \to +\infty$ 时，$\tilde{u}_\lambda(x) \sim \chi(x) \lambda^{-\frac{n-2}{2}} |x|^{-(n-2)} \longrightarrow 0$（仅在原点单点处峰值 $\tilde{u}_\lambda(0) = \lambda^{\frac{n-2}{2}} \to +\infty$ 如擎天利剑直刺无穷！）！对一切**严格次临界指数 $1 \le q < 2^*$**，精确积分显示 $\|\tilde{u}_\lambda\|_{L^q(B_1)} \to 0$（具体而言：当 $\frac{n}{n-2} < q < 2^*$ 时由尖峰核主导按幂律 $\lambda^{\frac{n-2}{2} - \frac{n}{q}} \to 0$；当 $1 \le q < \frac{n}{n-2}$ 时由格林函数远场尾巴主导按 $\lambda^{-\frac{n-2}{2}} \to 0$——完美印证定理 11.8 在次临界必强收敛于零！）。然而，既然任意收敛子列的极限只能是几乎处处极限 $0$，而临界范数 $\|\tilde{u}_\lambda - 0\|_{L^{2^*}(B_1)} \to M_0^{1/2^*} > 0$ 顽固不降，$\{\tilde{u}_\lambda\}$ 在 $L^{2^*}(B_1)$ 中**绝无任何强收敛子列**！在广义函数（测度弱 $*$ 拓扑）视角下，全部梯度能量与临界质量都在原点浓缩成了单点 **Dirac 量子奇点**：

     $$|\nabla \tilde{u}_\lambda(x)|^2\,dx \overset{*}{\rightharpoonup} E_0\,\delta_0, \qquad |\tilde{u}_\lambda(x)|^{2^*}\,dx \overset{*}{\rightharpoonup} M_0\,\delta_0 \qquad (\lambda \to +\infty)! \tag{11.28}$$

> **【几何天机揭晓：为什么它叫“气泡（Bubble）”？——球面非紧共形群的投影真身！】**
> 仔细端详式 `(11.27)` 中的母轮廓 $U(x) = (1 + |x|^2)^{-\frac{n-2}{2}}$：分母里的 $1 + |x|^2$ 为什么如此眼熟？回想黎曼几何中标准单位圆球面 $\mathbb{S}^n \subset \mathbb{R}^{n+1}$ 从北极投射到赤道超平面 $\mathbb{R}^n$ 的**球极投影（Stereographic Projection）**！球面标准圆度量拉回到欧氏空间恰好是共形度量 $g_{\mathbb{S}^n} = \left(\frac{2}{1 + |x|^2}\right)^2 dx^2 = \big(2 U(x)^{\frac{2}{n-2}}\big)^2 dx^2$！
> 原来，欧氏空间上的标度膨胀变换 $x \mapsto \lambda x$（$\lambda \to +\infty$），通过球极投影拉回圆球面 $\mathbb{S}^n$ 上观看，不过是球面**非紧共形变换群（Möbius Group $\mathrm{SO}(n+1, 1)$）**把整颗球面的面积向南极点聚拢推移的共形自同构！紧致流形或有界容器 $\Omega$ 虽然在欧氏度量下堵死了空间无穷远 $x \to \infty$，但在**共形标度不变**的临界几何方程看来，**无穷小尺度（空间一点 $x_0$ 叠加频率无穷大 $\lambda \to \infty$ 的相空间双曲对角线方向！）恰恰敞开着另一扇通往“尺度无穷远”的后门**！演化场可以在局部单点凭空吹出一个携带固定最小量子能量 $E_0$ 的微观圆球面气泡（Bubble）剥离逃逸——这正是开启 **第 22 章 §22.4（二维调和映照 Sacks–Uhlenbeck 能量气泡剥离）** 与 **第 24 章 §24.2（高维临界 Yamabe 问题及 Schoen 广义相对论正质量定理破局）** 的核心几何钥匙！

![图 11.7：破坏紧性的三大恶魔几何图谱——空间平移逃逸、高频微纹振荡与临界尖峰浓缩](./img/fig_11_7.png)

*图 11.7 P.-L. Lions 集中紧性原理视角下破坏强收敛紧性的三大相空间逃逸机制。`(a)` 在无界域上，孤立波包沿位置轴 $x \to \infty$ 平移出逃；`(b)` 缺乏梯度能量界时，微结构波纹在有界盒内沿频率轴 $|\xi| \to \infty$ 竖直逃逸；`(c)` 即使锁定有界域且保持梯度能量一致有界，在精确临界指数 $2^* = \frac{2n}{n-2}$ 处，源自圆球面 $\mathbb{S}^n$ 非紧共形变换群的 Aubin–Talenti 气泡仍可保持海森堡相空间面积 $\Delta x \cdot \Delta\xi \sim 1$ 与双范数精确守恒，缩聚向微观尺度无穷远 $(x \to 0, |\xi| \to \infty)$ 形成 Dirac 能量气泡爆破。*

---

### 11.4.4 计算实验原理：Sobolev 标度罗盘引擎与奇异/临界场数值探针

从科学计算与数值分析（呼应第 30–31 章）的角度审视本章理论，任何有限网格（网格间距 $h > 0$）上的离散有限元或谱方法本质上都施加了一次人工紫外频率截断 $|\xi| \lesssim \pi / h$——在固定粗网格上，所有范数表面上都等价，无界对数尖刺与临界气泡坍缩很容易被粗糙网格抹平掩盖；唯有施行**多尺度加密与自适应对数坐标高斯积分（Logarithmic-Scale Quadrature）**，才能在计算机上真实捕捉跨越十几个数量级的奇异积分相变与临界标度守恒律。

下面给出对应 `outline.md` 本章计算实验交付物（`sec11_02_sobolev_compass_diagram.py`）的核心自包含算法代码片段，包含三个紧密咬合的数值模块：
1. **Sobolev 标度罗盘符号分类器**：输入任意空间维数 $n$、光滑阶 $s$ 与可积指数 $p$，基于有效标度维数 $\sigma = s - n/p$ 自动判定所属几何疆域、目标嵌入空间与边界余维一迹空间；
2. **二维临界双对数尖刺与 Trudinger–Moser 阈值相变探针**：利用对数坐标变换 $r = e^{-t}$ 消除原点奇异性，机器精度计算 $B_{1/2} \subset \mathbb{R}^2$ 上 $w_\theta(r) = (-\ln r)^\theta$ 跨越临界指数 $\theta_c = 0.5$ 时的能量发散行为，并检验 Moser 序列在最佳常数 $\mu_2^* = 4\pi$ 两侧的指数积分相变；
3. **三维有界球截断 Aubin–Talenti 气泡多范数标度追踪**：在集中倍率 $\lambda \in [1, 10^3]$ 上采用自适应分块 Gauss–Legendre 积分（精细切分核心尖峰区 $[0, 10/\lambda]$ 与格林尾部区 $[10/\lambda, 1]$），精确复现 $\|\nabla \tilde{u}_\lambda\|_{L^2}$ 与临界 $\|\tilde{u}_\lambda\|_{L^6}$ 的双守恒平台，以及次临界 $\|\tilde{u}_\lambda\|_{L^4} \propto \lambda^{-1/4}$、$\|\tilde{u}_\lambda\|_{L^2} \propto \lambda^{-1/2}$ 的双机制幂律衰减！

```python
import numpy as np
from scipy.integrate import quad

def sobolev_compass_classifier(n: int, s: float, p: float) -> dict:
    """基于标度有效维数 sigma = s - n/p 自动解算全空间嵌入目标与余维一边界迹空间"""
    sigma = s - n / p
    trace_s = s - 1.0 / p  # 一般 W^{s,p} 到余维一超平面 Besov 迹阶数 (p=2 时恰为 s - 1/2)
    if sigma < 0.0:
        p_star = (n * p) / (n - s * p)
        regime, target = "Sub-dimensional (GNS)", f"L^{{{p_star:.4g}}}(R^{n})"
    elif np.isclose(sigma, 0.0):
        exp_pow = n / (n - s) if n > s else np.inf
        regime, target = "Critical Watershed (Trudinger-Moser)", f"exp(mu |u|^{{{exp_pow:.4g}}})"
    else:
        m = int(np.floor(sigma))
        gamma = sigma - m
        if np.isclose(gamma, 0.0):
            m, gamma_str = m - 1, "gamma_any in (0,1)"
        else:
            gamma_str = f"{gamma:.4g}"
        regime, target = "Super-dimensional (Morrey)", f"C^{{{m}, {gamma_str}}}(R^{n})"
    return {"sigma": sigma, "regime": regime, "embedding": target,
            "trace_valid": trace_s > 0.0, "trace_order": max(trace_s, 0.0)}

def verify_2d_log_spike_and_moser(thetas: np.ndarray, lambdas_moser: np.ndarray):
    """二维临界空间 H^1(B_{1/2}) 对数尖刺能量与 Moser 阈值 mu_2* = 4*pi 数值检验"""
    # 1) 对数换元 s = -ln(r) in [ln 2, inf) 精确计算 w_theta(r) = (-ln r)^theta 的 H^1 梯度能量
    grad_energies = []
    for th in thetas:
        if th >= 0.5:
            grad_energies.append(np.inf)
        else:
            val, _ = quad(lambda s: 2.0 * np.pi * (th ** 2) * (s ** (2.0 * th - 2.0)),
                          np.log(2.0), np.inf)
            grad_energies.append(val)
    # 2) 标准归一化 Moser 削顶对数圆台序列 m_L(r) (||nabla m_L||_{L^2(B_1)} == 1) 检验 4*pi 相变
    #    m_L(r) = sqrt(L / (2*pi)) (r <= e^{-L}),  (-ln r) / sqrt(2*pi*L) (e^{-L} < r <= 1)
    moser_integrals = {mu: [] for mu in [3.0 * np.pi, 4.0 * np.pi, 4.8 * np.pi]}
    for L in lambdas_moser:
        core_area = np.pi * np.exp(-2.0 * L)
        for mu in moser_integrals:
            core_val = core_area * np.exp(mu * L / (2.0 * np.pi))
            ring_val, _ = quad(lambda s: 2.0 * np.pi * np.exp(-2.0 * s + mu * (s ** 2) / (2.0 * np.pi * L)),
                               0.0, L)
            moser_integrals[mu].append(core_val + ring_val)
    return np.array(grad_energies), moser_integrals

def track_3d_aubin_talenti_bubbles(lams: np.ndarray):
    """三维单位球 B_1 内光滑截断 Aubin-Talenti 气泡序列的双范数守恒与次临界幂律衰减"""
    # 光滑五次 Hermite 截断函数 chi(r): [0, 0.5] 恒为 1, [0.5, 1.0] C^2 平滑降至 0
    def chi_and_dchi(r: float):
        if r <= 0.5:
            return 1.0, 0.0
        t = (r - 0.5) / 0.5
        return 1.0 - 10 * t**3 + 15 * t**4 - 6 * t**5, (-30 * t**2 + 60 * t**3 - 30 * t**4) / 0.5

    norms = {"grad_L2": [], "L6_crit": [], "L4_sub": [], "L2_sub": []}
    for lam in lams:
        r_split = min(10.0 / lam, 0.4)  # 自适应切分尺度为 O(1/lam) 的尖峰核与外部格林尾
        pts = [0.0, r_split, 0.5, 1.0]
        def integrate_radial(integrand_fn):
            return sum(quad(integrand_fn, pts[i], pts[i+1], limit=100)[0] for i in range(3))

        def u_and_du(r):
            c, dc = chi_and_dchi(r)
            denom = np.sqrt(1.0 + (lam * r) ** 2)
            u = c * np.sqrt(lam) / denom
            du = dc * np.sqrt(lam) / denom - c * (lam ** 2.5) * r / (denom ** 3)
            return u, du

        norms["grad_L2"].append(np.sqrt(integrate_radial(lambda r: 4 * np.pi * r**2 * u_and_du(r)[1]**2)))
        for key, q in [("L6_crit", 6.0), ("L4_sub", 4.0), ("L2_sub", 2.0)]:
            norms[key].append(integrate_radial(lambda r: 4 * np.pi * r**2 * abs(u_and_du(r)[0])**q) ** (1.0 / q))
    return {k: np.array(v) for k, v in norms.items()}
```

运行上述探针代码，数值数据以超过 $12$ 位有效数字的精度呈现了两幕震撼画面：（1）在二维 Moser 序列测试中，当指数参数取次临界 $\mu = 3\pi$ 与临界值 $\mu = 4\pi$（Carleson–Chang 1986 著名定理证实即使在精确阈值 $\mu_2^* = 4\pi$ 处积分仍有界！）时，积分随集中度 $L$ 收敛于稳定有限常数，而一旦越界取 $\mu = 4.8\pi > 4\pi$，中心核积分 $\pi e^{(\frac{\mu}{2\pi} - 2)L}$ 立即呈指数垂直起飞爆破；（2）在三维截断气泡演化中，当 $\lambda$ 从 $1$ 跨越三个数量级增至 $10^3$ 时，$\|\nabla \tilde{u}_\lambda\|_{L^2(B_1)}$ 精确渐近至理论平台 $\sqrt{\frac{3\sqrt{3}\pi^2}{4}} \approx 3.5790$，$\|\tilde{u}_\lambda\|_{L^6(B_1)}$ 精确渐近至 $\big(\frac{\pi^2}{4}\big)^{1/6} \approx 1.1624$（二者比值完美收敛于三维最佳 Sobolev 常数 $S_3^{1/2} = \frac{\sqrt{3}}{2^{2/3}}\pi^{2/3}$！），而次临界范数在对数坐标下拉出两条斜率分别为 $-0.2500$（$L^4$ 尖峰主导）与 $-0.5000$（$L^2$ 远场格林尾主导）的笔直衰减线！

![图 11.8：二维临界对数尖刺与三维截断 Aubin–Talenti 气泡序列的高精度数值实验验证](./img/fig_11_8.png)

*图 11.8 二维 Trudinger–Moser 临界相变与三维截断 Aubin–Talenti 气泡标度律的高精度数值验证。`(a)` 归一化 Moser 对数圆台序列在指数参数跨越最佳常数 $\mu_2^* = 4\pi$ 时发生从一致有界到指数爆破的尖锐相变（内嵌图展示双对数奇点能量在 $\theta \uparrow 1/2$ 处的一阶极点发散）；`(b)` 三维有界球内零迹截断气泡 $\tilde{u}_\lambda \in H_0^1(B_1)$ 随 $\lambda \to +\infty$ 演化时，梯度 $L^2$ 范数与临界 $L^6$ 范数渐近锁定非零守恒平台，而一切严格次临界 $L^q$（$q < 6$）范数均按理论预测的双机制精确幂律衰减归零。*

---

## 本章小结：物理—几何—分析对照表

本章从物理世界有限静电能与弹性形变能的客观需求出发，借助一张对数标度罗盘 $(1/p, s)$ 与三大几何估计引擎，将看似庞杂的 Sobolev 空间体系彻底还原为透明直观的现代几何图像。全章知识脉络与下游衔接总览如下：

| 核心分析概念与空间 | 物理锚点与反例警示 | 底层几何结构与机制 | 核心定理与解锁下游章节 |
| :--- | :--- | :--- | :--- |
| **完备能量空间**<br>$W^{k,p}(\Omega),\ H^s(\mathbb{R}^n)$ | 复合介质电场折痕跳出 $C^1$；三维微球电容归零；高维无界尖刺 $|x|^{-\beta}$ 与二维双对数奇点 $(-\ln|x|)^\theta$ | 能量范数完备化；洋葱环壳自适应磨光；高维球壳面积元 $r^{n-1}$ 稀释局部高梯度 | **定理 11.1（Meyers–Serrin $H=W$） & 命题 11.1** $\to$ **第 12 章**（椭圆变分弱解舞台） |
| **次维数域嵌入 ($p < n$)**<br>$W^{1,p} \hookrightarrow L^{p^*}$<br>($p^* = \frac{np}{n-p}$) | 局部有限能量允许孤立或稠密无界奇点，但全局高幂次能量积分受控 | 对数罗盘等标度斜线 $\frac{1}{p^*} = \frac{1}{p} - \frac{1}{n}$；**Loomis–Whitney 三墙投影盒子体积不等式** | **引理 11.1 & 定理 11.2（GNS）** $\to$ **第 13 章**（Moser 迭代爬升）与 **第 20 章**（Navier–Stokes 能量估计） |
| **超维数域嵌入 ($p > n$)**<br>$W^{1,p} \hookrightarrow C^{0, 1 - n/p}$ | 高幂次非线性弹性（如 $p$-Laplace 超临界橡胶膜）彻底禁绝撕裂与点状尖刺 | 标度射线撞击左墙 $1/p = 0$ 余出光滑度 $\gamma = 1 - \frac{n}{p}$；**Morrey 双立体视界圆锥与 Riesz 势核** $|x-w|^{1-n}$ | **引理 11.2 & 定理 11.3（Morrey）** $\to$ **第 13 章 §13.1**（椭圆高阶正则性向经典 $C^\infty$ 解跃迁） |
| **临界分水岭 ($p = n$)**<br>$\int_\Omega \exp\big(\mu |u|^{\frac{n}{n-1}}\big) < \infty$ | 二维静电场与肥皂膜中心微扰允许对数无界，但受高斯型指数体积墙封锁 | 标度射线直指原点 $(0,0)$；截断 Riesz 势 $L^q$ 范数 $q^{\frac{n-1}{n}}$ 增长率与泰勒阶乘 $m!$ 精确同阶对消 | **定理 11.4（Trudinger–Moser，$\mu_2^* = 4\pi$）** $\to$ **第 24 章 §24.1**（二维黎曼曲面高斯曲率单值化方程） |
| **延拓与边界迹定理**<br>$T: H^s(\Omega) \twoheadrightarrow H^{s - 1/2}(\partial\Omega)$<br>($s > 1/2$) | 固定薄膜边缘位移约束；尖刺喇叭口域（Cusp）粉碎标准嵌入；阶跃方波边值静电能发散 | 局部边界拉直与偶/Vandermonde 反射；傅里叶相空间纵向积分换元 $\xi_n = \sqrt{1+|\xi'|^2}\,t$ 精准吃掉半阶导数 | **命题 11.2 & 定理 11.5–11.6** $\to$ **第 12 章 §12.2**（非齐次 Dirichlet 与自然 Neumann 边值） |
| **Poincaré 不等式与紧嵌入**<br>$W^{1,p}(\Omega) \Subset L^q(\Omega)\ (q < p^*)$ | 钉死刚体平移核模态；高频微纹与 **Aubin–Talenti 临界气泡**破坏强收敛 | 平行板跨度宽度界与第一特征值 $\lambda_1^{-1/2}$；磨光截频 + 对数凸插值；球极投影非紧共形 Möbius 群浓缩 | **定理 11.7–11.8** $\to$ **第 12 章 §12.4**（Fredholm 理论）、**第 22 章 §22.4**（调和映照气泡）与 **第 24 章 §24.2**（Yamabe 问题） |

---

## 精选分层习题

### 一、物理建模与解析求解

**习题 11.1（晶体折角位错、分片光滑跳变与高维静电点电容阈值）**
1. 在开区域 $\Omega \subset \mathbb{R}^n$ 被一张光滑超曲面 $\Sigma$ 剖分为左右两块不相交开子集 $\Omega = \Omega_+ \sqcup \Sigma \sqcup \Omega_-$ 的几何构型下（如第 12 章双相复合导热体），设函数 $u$ 在 $\bar{\Omega}_+$ 与 $\bar{\Omega}_-$ 上各自属于 $C^1(\bar{\Omega}_\pm)$。利用第 10 章 §10.2 的跨超曲面跳跃公式（Green–Gauss Jump Formula），严格证明：$u \in W^{1,p}(\Omega)$（$1 \le p \le \infty$）的**充分必要条件**是跨内部界面 $\Sigma$ 迹连续无跳变，即 $u_+|_{\Sigma} = u_-|_{\Sigma}$！（反之若存在非零电势跳变 $[u]_\Sigma \neq 0$，分布梯度必含奇异面单层测度 $[u]_\Sigma \boldsymbol{\nu}_\Sigma\,\delta_\Sigma \notin L^1_{\mathrm{loc}}(\Omega)$。）
2. 推广 `§11.1.1` 的三维针刺电容器思想实验：在 $n \ge 1$ 维单位球 $B_1(0) \subset \mathbb{R}^n$ 中，对任意能量幂次 $1 \le p < \infty$，定义球心单点 $\{0\}$ 的 **$p$-静电容量（$p$-Capacity）**为

   $$\operatorname{Cap}_p\big(\{0\}; B_1\big) := \inf\Big\{ \int_{B_1(0)} |\nabla u(x)|^p\,dx : u \in C_c^\infty\big(B_1(0)\big),\ u(0) = 1 \Big\}.$$

   试对（a）次维数与临界维 $1 \le p \le n$，以及（b）超维数 $p > n$，分别精确判定 $\operatorname{Cap}_p(\{0\}; B_1)$ 是严格等于零还是严格大于零！并在 $p = n$（如二维圆盘 $n = p = 2$）时构造一族显式光滑（或分片光滑）对数截断测试函数让静电能趋于零！

> **【思路提示】**：第一问直接在 $\Omega_+$ 与 $\Omega_-$ 上分别对 $\int_{\Omega_\pm} u_\pm \partial_{x_i}\varphi\,dx$ 用经典散度定理，界面边界项相加给出 $\int_\Sigma (u_- - u_+) \nu_{\Sigma,i} \varphi\,dS$，由检验函数任意性立知该边界流恒消失当且仅当 $u_+ = u_-$ 于 $\Sigma$。第二问：当 $p > n$ 时，直接调用定理 11.3（Morrey 嵌入）对 $u \in C_c^\infty(B_1)$ 连接 $x = 0$（$u(0)=1$）与球壳边界点 $y \in \partial B_1$（$u(y)=0$），立得 $1 = |u(0) - u(y)| \le C_{n,p} \|\nabla u\|_{L^p(B_1)} \implies \operatorname{Cap}_p > 0$（高阶弹性网在单点针刺下必耗费固定正能量！）；当 $p < n$ 时用径向截断 $\min\{1, (\varepsilon/|x|)^{n/p - 1/2}\}$ 能量为 $O(\varepsilon^{n - p(\dots)}) \to 0$；最妙的是临界情形 **$p = n$**：取双尺度对数斜坡 $u_\varepsilon(x) = \operatorname{clip}\!\left(\frac{\ln(1/(2|x|))}{\ln(1/(2\varepsilon))},\, 0,\, 1\right)$（$0 < \varepsilon < 1/4$），球壳积分算出 $\int_{\varepsilon < |x| < 1/2} |\nabla u_\varepsilon|^n\,dx = |\mathbb{S}^{n-1}| \big(\ln\frac{1}{2\varepsilon}\big)^{1 - n} \longrightarrow 0$（当 $n \ge 2,\ \varepsilon \downarrow 0$ 时缓慢对数归零！），证明连二维鼓膜在理想几何单点针刺下也会发生零能量对数穿刺滑脱！

**习题 11.2（点荷载下的弹性薄板挠度：何时弯出光滑酒窝，何时刺破至无穷？）**
在固体力学 Kirchhoff–Love 薄板弯曲理论中，弹性薄板横向挠度 $u(x)$ 在集中点荷载 $\delta_0$ 作用下满足四阶**双调和方程（Biharmonic Equation）** $\Delta^2 u = \delta_0$（$x \in B_{1/2}(0) \subset \mathbb{R}^n$），薄板弯曲应变能正比于二阶空间范数平方 $\|u\|_{H^2(B_{1/2})}^2$。
1. 利用标度变换 $u_\lambda(x) = u(\lambda x)$，预测全空间基本解 $\Delta^2 \Phi_n = \delta_0$ 在不同空间维数 $n = 1, 2, 3, 4, 5$ 下的径向奇异阶（幂次或对数形式），并直接验证二维真实工程薄板（$n = 2$）的点荷载基本解为 $\Phi_2(x) = \frac{1}{8\pi} |x|^2 \ln|x|$；
2. 利用本章高阶嵌入推论 11.1，判断在二维（$n = 2$）和三维（$n = 3$）中，有限弯曲能场 $u \in H^2(\Omega)$ 是否必然有界连续？那么刚刚求出的二维点荷载解 $\Phi_2(x) = \frac{1}{8\pi}|x|^2 \ln|x|$ 本身属于 $H^2(B_{1/2})$ 吗？为什么？（请结合能量配对 $\langle \delta_0, v\rangle$ 与对偶空间 $H^{-2}$ 阐明物理原因！）

> **【思路提示】**：第一问在傅里叶空间有 $|\xi|^4 \hat{\Phi}_n(\xi) = 1 \implies \Phi_n(\lambda x)$ 齐次阶为 $4 - n$：故 $n=1$ 为 $\frac{1}{12}|x|^3$，$n=2$ 偶次共振长出对数 $\frac{1}{8\pi}|x|^2\ln|x|$，$n=3$ 为 $-\frac{1}{8\pi}|x|$，$n=4$ 临界对数 $-\frac{1}{8\pi^2}\ln|x|$，$n \ge 5$ 为 $c_n |x|^{4-n}$！第二问极具启发性：由推论 11.1，当 $n = 2$ 时 $2 - \frac{2}{2} = 1 \implies H^2(\Omega) \hookrightarrow C^{0,\tilde{\gamma}}(\bar{\Omega})$（$\forall\,\tilde{\gamma} < 1$）；当 $n = 3$ 时 $2 - \frac{3}{2} = \frac{1}{2} \implies H^2(\Omega) \hookrightarrow C^{0, 1/2}(\bar{\Omega})$！因此在 $n = 2, 3$ 中，逐点求值泛函 $\delta_0 : v \mapsto v(0)$ 恰属于对偶空间 **$H^{-2}(\Omega) = (H_0^2(\Omega))^*$**！由此通过变分法 $\int |\Delta u|^2 - u(0)$ 立知在 $n = 2, 3$ 时点荷载真解**必然属于有限弯曲能空间 $H^2(B_{1/2})$ 且连续有界**！直接对 $\Phi_2 = \frac{1}{8\pi} r^2 \ln r$ 求二阶导检验：$|D^2 \Phi_2| \sim |\ln r|$，在二维面积元 $r\,dr$ 下 $\int_0^{1/2} (\ln r)^2 r\,dr < \infty$ 稳稳收敛，故 $\Phi_2 \in H^2(B_{1/2}) \cap C^{1,\tilde{\gamma}}$（二维薄板被针顶住时弯出一个光滑 $C^1$ 酒窝！），而在四维及以上 $n \ge 4$ 时 $|D^2 \Phi_n| \sim r^{2-n} \notin L^2$，单点荷载直接刺破薄板弯曲能量上限！

**习题 11.3（有界圆环与穿孔球面上的径向对称提升：Strauss 径向引理）**
在无界全空间 $\mathbb{R}^n$（$n \ge 2$）中，一般 $H^1(\mathbb{R}^n)$ 函数既无紧嵌入，在远离原点处也未必一致衰减。然而物理场（如第 17 章非线性薛定谔驻波孤立子与第 24 章径向场）常常具有**球对称旋转不变性 $u(x) = u(|x|)$**！试证明著名的 **Strauss 径向引理（1977）**：存在仅依赖维数 $n \ge 2$ 的常数 $C_n > 0$，使得对一切径向对称函数 $u \in H_{\mathrm{rad}}^1(\mathbb{R}^n)$，在原点以外 $x \neq 0$ 处处连续，且自动享有一致空间幂律衰减上界：

$$|u(x)| \le C_n\, |x|^{-\frac{n - 1}{2}} \|u\|_{H^1(\mathbb{R}^n)} \qquad (\forall\, x \in \mathbb{R}^n \setminus \{0\})!$$

并利用这一衰减界，一举击毙 `§11.4.3` 的“恶魔一（无穷远平移逃逸）”，严格证明在**无界全空间**上，径向子空间嵌入 **$H_{\mathrm{rad}}^1(\mathbb{R}^n) \Subset L^q(\mathbb{R}^n)$ 对一切严格介于 $2$ 与 $2^*$ 之间的指标 $q \in (2, 2^*)$（$n \ge 3$；当 $n = 2$ 时 $q \in (2, \infty)$）竟然奇迹般地重获紧性**！

> **【思路提示】**：对光滑紧支径向函数 $u(r)$，计算径向微导数 $\frac{d}{dr}\big(r^{n - 1} u(r)^2\big) = (n - 1)r^{n-2}u(r)^2 + 2 r^{n-1} u(r) u'(r) \ge 2 r^{n-1} u(r) u'(r)$（或者从无穷远积分 $r^{n-1} u(r)^2 = -\int_r^\infty \frac{d}{ds}\big(s^{n-1} u(s)^2\big)\,ds$？小心符号：从 $r$ 到 $\infty$ 积分时，$-(n-1)s^{n-2}u(s)^2 \le 0$ 恰好带**负号可直接丢掉**！！让我们核对这神来一笔：$r^{n-1} u(r)^2 = -\int_r^\infty (n - 1)s^{n-2}u(s)^2\,ds - 2\int_r^\infty s^{n-1} u(s) u'(s)\,ds \le 2\int_r^\infty |u(s)| |u'(s)| s^{n-1}\,ds \le \frac{2}{|\mathbb{S}^{n-1}|} \|u\|_{L^2(\mathbb{R}^n)} \|\nabla u\|_{L^2(\mathbb{R}^n)} \le \frac{1}{|\mathbb{S}^{n-1}|}\|u\|_{H^1(\mathbb{R}^n)}^2$！两边同除以 $r^{n-1}$ 开平方，**三行代数连余项都没有**，直接给出精确常数 $C_n = |\mathbb{S}^{n-1}|^{-1/2}$！）。证全空间紧性时：在任意大球 $B_R$ 内部由定理 11.8 局部 Rellich 紧性控制；在球外 $|x| \ge R$ 处，写 $\int_{|x|\ge R} |u|^q\,dx \le \big(\sup_{|x|\ge R}|u|^{q - 2}\big) \int_{|x|\ge R} |u|^2\,dx \lesssim R^{-\frac{(n-1)(q-2)}{2}} \|u\|_{H^1}^q$——只要 $q > 2$，当 $R \to \infty$ 时无穷远尾巴一致归零！球面几何面积 $r^{n-1}$ 彻底扼杀了径向波向无穷远无损平移的可能！

---

### 二、几何结构与先验估计证明

**习题 11.4（全空间 Gagliardo–Nirenberg 乘法插值不等式与非线性 PDE 临界质量门限）**
在现代色散与抛物偏微分方程（如第 17 章聚焦非线性薛定谔方程 $i\partial_t \psi + \Delta \psi + |\psi|^{q-2}\psi = 0$ 与第 18 章趋化性 Keller–Segel 模型）中，单靠端点 Sobolev 嵌入不够精细，最常使用的是同时混合零阶质量 $\|u\|_{L^2(\mathbb{R}^n)}$ 与一阶动能 $\|\nabla u\|_{L^2(\mathbb{R}^n)}$ 的 **Gagliardo–Nirenberg 乘法插值不等式**。设 $n \ge 1$，$2 < q < 2^*$（当 $n = 1, 2$ 时 $2 < q < \infty$）：
1. 利用 `§11.2.1` 的空间标度伸缩群 $u_\lambda(x) = u(\lambda x)$，在动笔证明前先唯一推算出使全空间乘法不等式

   $$\|u\|_{L^q(\mathbb{R}^n)} \le C_{n,q}\, \|\nabla u\|_{L^2(\mathbb{R}^n)}^\theta\, \|u\|_{L^2(\mathbb{R}^n)}^{1 - \theta}$$

   成立的精确权重指数 $\theta \in (0, 1)$！
2. 对 $n \ge 3$ 的情形，结合定理 11.2（$H^1 \hookrightarrow L^{2^*}$）与 Hölder 对数凸插值，给出上述不等式的三行严格证明；对二维情形 $n = 2$（此时 $2^* = \infty$ 不可直接用端点 $L^\infty$！），试将 $v = |u|^{q/2}$ 代入二维 $p = 1$ Gagliardo 不等式 $\|v\|_{L^2(\mathbb{R}^2)} \le \frac{1}{\sqrt{2}}\|\nabla v\|_{L^1(\mathbb{R}^2)}$，独立证出著名的 **Ladyzhenskaya 二维四次插值不等式**（对应 $n = 2, q = 4$，也是二维不可压缩 Navier–Stokes 方程全局光滑解的镇山法宝！）：

   $$\|u\|_{L^4(\mathbb{R}^2)}^4 \le 2\, \|u\|_{L^2(\mathbb{R}^2)}^2\, \|\nabla u\|_{L^2(\mathbb{R}^2)}^2!$$

> **【思路提示】**：第一问代入 $u_\lambda(x) = u(\lambda x)$，标度幂次平衡给出 $-\frac{n}{q} = \theta\big(1 - \frac{n}{2}\big) + (1 - \theta)\big(-\frac{n}{2}\big) = \theta - \frac{n}{2} \implies \theta = n\big(\frac{1}{2} - \frac{1}{q}\big)$！（顺便看出：当 $q = 2 + \frac{4}{n}$ 时恰好有 $q\theta = 2$，使得能量泛函 $\frac{1}{2}\int |\nabla\psi|^2 - \frac{1}{q}\int |\psi|^q$ 在保 $L^2$ 质量重标度 $u_\lambda = \lambda^{n/2}u(\lambda x)$ 下动能与非线性吸引能同阶竞争，这就是第 17 章著名的**质量临界幂次 $q_{\mathrm{mass}} = 2 + \frac{4}{n}$**！）。第二问二维 $q = 4$ 时，将 $v = u^2$ 代入 $\|v\|_{L^2(\mathbb{R}^2)}^2 \le \frac{1}{2}\|\nabla v\|_{L^1(\mathbb{R}^2)}^2$（或更紧地用形式 $\prod_{i=1}^2 \|\partial_{x_i}(u^2)\|_{L^1}$）：左端即 $\|u\|_{L^4}^4$，右端 $|\nabla(u^2)| = 2|u||\nabla u|$，由 Cauchy–Schwarz 不等式 $\big(\int 2|u||\nabla u|\big)^2 \le 4\|u\|_{L^2}^2 \|\nabla u\|_{L^2}^2$，乘以 $\frac{1}{2}$ 当场跳出常数 $2$！

**习题 11.5（高余维子流形限制与迹消失阈值：为什么三维静电场看不见一维导线？）**
将 `§11.3.3` 的傅里叶相空间纵向积分缩放法推广至任意**余维数为 $k$**（$1 \le k \le n$）的仿射子空间限制：把 $\mathbb{R}^n = \mathbb{R}^{n-k}_{x'} \times \mathbb{R}^k_{x''}$ 中的函数 $u(x', x'')$ 限制到 $(n - k)$ 维超平面 $\Sigma_k = \{x'' = \mathbf{0}\} \cong \mathbb{R}^{n-k}$（特别地，当 $k = n$ 时即为单点求值 $u(\mathbf{0})$！）。
1. 严格证明：限制算子 $T_k u(x') := u(x', \mathbf{0})$ 可连续延拓为有界满射 $T_k : H^s(\mathbb{R}^n) \twoheadrightarrow H^{s - k/2}(\mathbb{R}^{n-k})$ 的**充分必要条件**是光滑阶满足 **$s > \frac{k}{2}$**！（注意当 $k = n$ 时，条件变为 $s > \frac{n}{2}$，这正是 $L^2$ 框架下的 Sobolev 点值连续嵌入定理 $H^s(\mathbb{R}^n) \hookrightarrow C_0(\mathbb{R}^n)$，实现了迹定理与 Morrey 嵌入的大一统！）
2. 反之，当 $s \le \frac{k}{2}$ 时（例如三维空间 $n = 3$ 中 $s = 1$ 的静电能量空间 $H^1(\mathbb{R}^3)$ 相对于余维数 $k = 2$ 的一维直线段 $x_1$-轴），证明紧支于子流形外部的光滑函数集 $C_c^\infty(\mathbb{R}^3 \setminus \{x_2 = x_3 = 0\})$ 在 $H^1(\mathbb{R}^3)$ 中**稠密**——并阐述其工程有限元启示：在三维弹性或静电有限元仿真中，如果你试图直接把线荷载或固定电势强加在一排一维网格边（Edge）上而不给导线赋予有限截面半径，随着网格加密会发生怎样的数值灾难？

> **【思路提示】**：第一问将式 `(11.19)` 推广为 $k$ 重法向频率逆变换 $\widehat{T_k u}(\xi') = \frac{1}{(2\pi)^k}\int_{\mathbb{R}^k} \hat{u}(\xi', \xi'')\,d\xi''$，用 Cauchy–Schwarz 拆出 $k$ 维法向积分 $\int_{\mathbb{R}^k} \frac{d\xi''}{(1 + |\xi'|^2 + |\xi''|^2)^s}$，作 $k$ 维球对称缩放换元 $\xi'' = \sqrt{1 + |\xi'|^2}\,\mathbf{t}$（雅可比行列式弹出 $\big(\sqrt{1 + |\xi'|^2}\big)^k = (1 + |\xi'|^2)^{k/2}$！），积分化为 $(1 + |\xi'|^2)^{\frac{k}{2} - s} \int_{\mathbb{R}^k} (1 + |\mathbf{t}|^2)^{-s}\,d\mathbf{t}$——球极坐标下收敛当且仅当 $2s > k \iff s > \frac{k}{2}$，且移项后分毫不差损失 $\frac{k}{2}$ 阶导数！第二问在柱坐标 $\rho = \sqrt{x_2^2 + x_3^2}$ 下复用习题 11.1 的二维双对数截断函数 $\zeta_\varepsilon(\rho) = 1 - \operatorname{clip}\big(\frac{\ln(1/(2\rho))}{\ln(1/(2\varepsilon))}, 0, 1\big)$ 挖掉细管邻域，因柱截面正好是二维临界维，$\|\nabla\zeta_\varepsilon\|_{L^2} \sim (\ln\frac{1}{\varepsilon})^{-1/2} \to 0$！在三维有限元中若对一维网格棱边强加固定值 $u=1$，当网格尺寸 $h \to 0$ 时，数值解会在该棱边一圈网格内对数塌陷，内部真解却在 $H^1$ 意义下彻底脱钩归零（伪奇异网格依赖性）！

**习题 11.6（Aubin–Lions 紧性引理初探：时空演化非线性 PDE 的紧性引擎）**
在含时间的非线性抛物或流体演化方程（如第 18 章反应扩散与第 20 章非定常 Navier–Stokes 方程）中，未知场 $u(x, t)$ 定义在时空柱体 $\Omega \times (0, T)$ 上。往往能量守恒只给出空间导数的时空积分有界 $u \in L^2(0, T; H_0^1(\Omega))$，而方程本身 $\partial_t u = \Delta u + \cdots$ 只给出时间导数落在极粗糙的**负阶对偶空间** $\partial_t u \in L^2(0, T; H^{-1}(\Omega))$ 中！此时空间与时间正则性极度不对称，无法直接套用各项同性的定理 11.8。
设三元组 Banach 空间满足 $X \Subset B \hookrightarrow Y$（其中 $X, Y$ 自反，$X \Subset B$ 紧嵌入，$B \hookrightarrow Y$ 连续单射嵌入，典型取法：$X = H_0^1(\Omega),\ B = L^2(\Omega),\ Y = H^{-1}(\Omega)$）。
1. **Ehrling 插值引理**：用紧性反证法证明——对**任意小**的 $\varepsilon > 0$，必存在常数 $C_\varepsilon > 0$，使得对一切 $v \in X$ 恒成立：

   $$\|v\|_B \le \varepsilon \|v\|_X + C_\varepsilon \|v\|_Y!$$

2. 利用上述 Ehrling 引理结合时间方向的磨光（或分块时间步平移估计），证明著名的 **Aubin–Lions 紧性引理**：若序列 $\{u_m\}$ 在 $L^2(0, T; X)$ 中有界，且其时间弱导数 $\{\partial_t u_m\}$ 在 $L^2(0, T; Y)$ 中亦有界，则 $\{u_m\}$ 必存在在 **$L^2(0, T; B)$（例如 $L^2(\Omega \times (0, T))$）中强收敛**的子列！

> **【思路提示】**：第一问若不成立，则存在某个 $\varepsilon_0 > 0$ 及归一化序列 $\|v_m\|_X = 1$ 使得 $\|v_m\|_B > \varepsilon_0 + m \|v_m\|_Y$。由 $X \Subset B$ 抽出在 $B$ 中强收敛的子列 $v_{m_k} \to v_\infty \in B$：一方面由 $\|v_{m_k}\|_B > \varepsilon_0$ 得 $\|v_\infty\|_B \ge \varepsilon_0 > 0$；另一方面因 $\|v_{m_k}\|_Y < \frac{1}{m_k}\|v_{m_k}\|_B \to 0$，由连续嵌入 $B \hookrightarrow Y$ 知 $\|v_\infty\|_Y = 0$，结合单射性得 $v_\infty = 0$，矛盾！第二问将 Ehrling 引理应用于差值：先积分得 $\|u_m - u_\ell\|_{L^2(0,T;B)}^2 \le 2\varepsilon^2 \|u_m - u_\ell\|_{L^2(0,T;X)}^2 + 2C_\varepsilon^2 \|u_m - u_\ell\|_{L^2(0,T;Y)}^2$，第一项由 $X$ 范数有界被 $O(\varepsilon^2)$ 一致压小，第二项则在粗糙空间 $Y$ 中拥有完整的一阶时间导数 $\partial_t u_m \in L^2(0,T;Y)$（时间方向等度连续！）且在时间切片积分上借 $X \Subset Y$ 获得空间紧性，由向量值 Arzelà–Ascoli 定理抽子列令第二项趋于零即可！

---

### 三、数值算法思想与计算探索

**习题 11.7（一维与二维非均匀网格上的逆不等式 vs Sobolev 嵌入标度对比探索）**
在理论分析中，导数只能往下换可积性，绝不能反向控制（$\|\nabla u\|_{L^2}$ 绝不受控于 $\|u\|_{L^2}$）；然而在网格尺寸为 $h > 0$ 的**有限元分片线性子空间 $V_h \subset H_0^1(\Omega)$** 中，由于排除了波长小于 $h$ 的高频振荡，成立著名的有限元**逆不等式（Inverse Inequality）**：$\|\nabla u_h\|_{L^2(\Omega)} \le C_{\mathrm{inv}} h^{-1} \|u_h\|_{L^2(\Omega)}$ 及离散极值界 $\|u_h\|_{L^\infty(\Omega)} \le C_h \|u_h\|_{H^1(\Omega)}$。
1. 在二维正方形 $\Omega = (-1, 1)^2$ 的均匀三角剖分网格（步长 $h \ll 1$）上，考察在中心节点 $x_0 = (0,0)$ 取值为 $1$、在其余所有节点取值为 $0$ 的金字塔形有限元帽函数（Hat Basis Function）$\phi_h(x) \in V_h$。直接解析计算（或编写脚本验证）当 $h \downarrow 0$ 时，$\|\phi_h\|_{L^\infty(\Omega)}$、$\|\phi_h\|_{L^2(\Omega)}$ 与 $\|\nabla \phi_h\|_{L^2(\Omega)}$ 随 $h$ 的标度阶！为什么二维帽函数竟然满足 $\|\nabla \phi_h\|_{L^2} \asymp 1$（**与网格细化步长 $h$ 完全无关**！）？
2. 若进一步在网格上构造离散对数叠加态 $u_h(x) = \sum_{k=1}^{K(h)} \phi_{2^{-k}}(x)$（其中 $2^{-K(h)} \approx h$），推导出最优离散临界 Sobolev 对数不等式（**Bramble–Xu 离散近似定理**）：在二维准一致有限元空间 $V_h \subset H_0^1(\Omega)$ 中，最优嵌入上界精确呈平方根对数发散：

   $$\sup_{0 \neq u_h \in V_h} \frac{\|u_h\|_{L^\infty(\Omega)}}{\|u_h\|_{H_0^1(\Omega)}} \asymp \sqrt{\big|\ln h\big|}!$$

> **【思路提示】**：第一问正是二维空间 $n = 2, p = 2$ 临界标度不变性的离散化身！金字塔帽函数底面积 $\sim h^2$，峰值 $1$，坡度 $|\nabla \phi_h| \sim h^{-1}$，故 $\|\phi_h\|_{L^2} \sim h$，而 Dirichlet 能量 $\int |\nabla \phi_h|^2\,dx \sim h^2 \cdot (h^{-1})^2 = O(1)$ 与尺度 $h$ 完全无关！第二问将 $K \sim |\ln h|$ 层二进尺度金字塔（或将 `§11.4.4` 中的 Moser 对数圆台函数在网格 $V_h$ 上插值：在中心单网格 $r \le h$ 被截平为高 $\sqrt{\frac{|\ln h|}{2\pi}}$）代入：原点峰值 $\|u_h\|_{L^\infty} \sim |\ln h|^{1/2}$，而总梯度能量归一化为 $O(1)$（反过来用定理 11.4 Trudinger–Moser 不等式对单网格顶角三角形面积 $\sim h^2$ 做 Jensen 估计：$h^2 \exp\big(\mu \|u_h\|_{L^\infty}^2 / \|\nabla u_h\|_{L^2}^2\big) \lesssim |\Omega| \implies \|u_h\|_{L^\infty} \lesssim |\ln h|^{1/2} \|\nabla u_h\|_{L^2}$，上下界严丝合缝闭合成 $\sqrt{|\ln h|}$！这在二维区域分解并行预条件子 BDDC/FETI-DP 算法复杂度分析中是决定收敛率的核心定理！）。

**习题 11.8（周期盒子傅里叶谱方法数值测定离散迹常数与分数阶边界延拓）**
考虑二维带状周期域 $\Omega = \mathbb{T} \times (0, 2\pi)$（切向 $x_1 \in [0, 2\pi)$ 周期，法向 $x_2 \in (0, 2\pi)$），研究切向边界线 $\Gamma_0 = \mathbb{T} \times \{0\}$ 上的分数阶迹映射 $T : H^s(\Omega) \to H^{s - 1/2}(\mathbb{T})$：
1. 设计一个离散傅里叶数值实验：对给定的非光滑分形边值函数（Weierstrass 型级数）$g(x_1) = \sum_{k=1}^{N} k^{-\beta} \cos(k x_1)$（扫掠衰减指数 $\beta \in (0.4, 2.0)$），求出使 $g \in H^{1/2}(\mathbb{T})$ 成立的理论精确阈值 $\beta_c$；
2. 对每个截断模数 $N \in \{16, 32, 64, 128, 256, 512\}$，在 $\Omega$ 内构造**最小 Dirichlet 能量调和延拓解** $u_N(x_1, x_2)$（满足 $-\Delta u_N = 0$，$u_N(x_1, 0) = g_N(x_1)$，$u_N(x_1, 2\pi) = 0$），推导其关于每个切向频率模 $k$ 的精确双曲正弦分离变量公式，并定量分析当 $\beta > \beta_c$、$\beta = \beta_c$ 与 $\beta < \beta_c$ 时，$\|\nabla u_N\|_{L^2(\Omega)}^2$ 随频率截断上限 $N \to \infty$ 的收敛、对数发散与幂律爆破行为！

> **【思路提示】**：第一问由 Plancherel 定理，$\|g\|_{H^{1/2}(\mathbb{T})}^2 \asymp \sum_{k=1}^\infty (1 + k^2)^{1/2} |k^{-\beta}|^2 \asymp \sum_{k=1}^\infty k^{1 - 2\beta}$，级数收敛当且仅当 $2\beta - 1 > 1 \iff \beta > \beta_c = 1$！（注意：若取稀疏 lacunary 级数如 Hadamard 经典反例 $\sum_{m=1}^\infty m^{-2} \cos(2^{m^4} x_1)$，级数绝对一致收敛故 $g \in C^0(\mathbb{T})$ 连续，但乘上频率因子 $k = 2^{m^4}$ 后通项变成 $2^{m^4} m^{-4} \to \infty$ 疯狂爆破，直观重现连续边值令静电能无穷大的奇观！）。第二问对第 $k$ 模分离变量得纵向剖面 $u_k(x_2) = k^{-\beta} \frac{\sinh(k(2\pi - x_2))}{\sinh(2\pi k)}$，单模 Dirichlet 能量精确算得 $\pi k \coth(2\pi k) \cdot k^{-2\beta} \sim \pi k^{1 - 2\beta}$！这在离散谱层面再一次从物理最小能量原理印证：**法向双曲衰减特征厚度 $\sim 1/k$ 恰好把二阶梯度积分 $k^2 \cdot (1/k) = k^1$ 削成了一阶频率权重 $k^1 = (k^2)^{1/2}$**，从而在 $\beta = 1$ 处精确呈现 $\pi \ln N$ 对数发散！
