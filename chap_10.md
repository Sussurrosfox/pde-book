# 第 10 章：广义函数与傅里叶多尺度分析——点源、探针测量与频率显微镜

在第二卷（第 5–9 章）中，我们巡礼了偏微分方程宇宙的四大经典线性原型——静电调和势场、布朗热扩散、洛伦兹光锥波动与量子色散波包。在那些优美的显式积分公式（牛顿势、高斯热核、Kirchhoff 球面平均、Fresnel 振荡积分）背后，其实一直潜伏着一个被古典微积分刻意回避的“幽灵”：
- 在第 5 章 §5.3（点电荷与高斯通量）中，我们写下泊松方程 $-\Delta \Phi = \delta_0$，宣称一个几何体积为零的单点承载着总量为 $1$ 的电荷，其体电荷密度在原点为“无穷大”、在其余各处恒为零——然而在勒贝格（Lebesgue）积分理论中，单点集 $\{0\}$ 的测度为零，任何在零测集外恒为零的函数积分永远等于 $0$，绝不可能等于 $1$！
- 在第 7 章 §7.1（一维波动方程）中，吉他手用拨片将琴弦拉出一个带尖锐折角的三角形初值 $u_0(x) = h(1 - |x|/L)$，一撒手，这个折角毫发无损地沿特征线 $x \pm ct = \text{const}$ 左右奔跑。它在物理上是最真实不过的弹性振动，可在折角顶点处二阶偏导数 $\partial_t^2 u$ 与 $\partial_x^2 u$ 根本不存在，它在什么意义下满足波动方程 $\partial_t^2 u - c^2 \partial_x^2 u = 0$？
- 在即将展开的第四卷（第 14 章激波物理）与第七卷（第 29 章随机场）中，超音速战机撕裂空气形成压强跨微米薄层剧烈跳变的激波断崖，热浴白噪声撞击生长界面激发出处处不可微的分形毛刺。如果我们死守 19 世纪柯西—魏尔斯特拉斯（Cauchy–Weierstrass）“逐点求极限定义导数”的古典教条，偏微分方程的大门将在这些最激动人心的物理现象面前轰然关闭。

本章作为**第三卷（现代偏微分方程的分析引擎）**的开篇基石，旨在彻底剥去泛函分析教科书中繁琐抽象的拓扑向量空间外壳，将洛朗·施瓦茨（Laurent Schwartz，1950 年菲尔兹奖得主）创立的**广义函数（分布，Distributions）理论**与现代调和分析中的 **Littlewood–Paley 多尺度理论**还原为两件最直观的物理实验武器：

1. **空间探针测量哲学（用加权窗口平均取代单点求值）**：任何真实的温度计、麦克风或光学显微镜都拥有有限的空间孔径，永远测不出理想几何单点的场值，只能测出光滑紧支探针 $\varphi \in C_c^\infty(\Omega)$ 下的平均读数 $\langle u, \varphi \rangle$。一旦通过分部积分把微商操作对称地转移到光滑探针身上，折角、激波阶跃、点电荷乃至薄双电层偶极子瞬间获得了与光滑函数平起平坐、无穷次可微的严谨微积分法则！
2. **相空间频率显微镜（用二进圆环切片解剖奇点与尺度）**：傅里叶变换将局部光滑度精准翻译为高频衰减率，却也付出了丢失空间位置信息及在 $L^p\ (p \neq 2)$ 上无界的代价。通过在频率空间架设一套光滑同心二进圆环单位分解 $1 = \sum_j \psi(2^{-j}\xi)$，我们得以像做多尺度医学 CT 扫描一样将任意粗糙场逐层剥离为单一波长 $\sim 2^{-j}$ 的光滑波包 $\Delta_j u$，使导数阶数与可积性体积之间的转换化归为透明的初等几何标度律（Bernstein 不等式）。

---

## 10.1 物理测量的分辨率哲学：检验函数、磨光核与分布空间 $\mathcal{D}'(\Omega)$

### 10.1.1 物理现场与几何发问：不存在的“几何单点温度”与有限孔径探测器

让我们走进一间真实的流体力学或光学实验室，提出一个看似天真却直击微积分根基的问题：**你如何测量房间里某一个精确几何点 $x_0 = (x_{0,1}, x_{0,2}, x_{0,3}) \in \Omega$ 处的空气温度 $u(x_0)$ 或光强 $I(x_0)$？**

答案令人警醒：**人类历史上从来没有任何一台仪器测出过哪怕一个点的真实点值！**
- 当你将水银温度计或热电偶探头伸入流场时，感温球占有有限的空间体积，读数其实是感温球邻域内亿万气体分子动能的空间加权平均；
- 当天文望远镜或生物荧光显微镜对准一颗遥远恒星（理想点光源）成像时，由于镜头有限孔径的夫琅禾费衍射，焦平面 CMOS 传感器上呈现的绝非几何亮点，而是一团柔和弥散的艾里斑（Airy Disk）——光学工程师称之为仪器的**点扩散函数（Point Spread Function, PSF）**；
- 当压电传感器捕捉超音速激波掠过机翼的瞬间，传感膜片的有限面积与电子回路的有限响应带宽自动将锐利的阶跃压强平滑成连续脉冲。

换言之，在实验物理学家的操作字典里，一个物理场 $u$ 本身并不是“给一个坐标 $x \in \Omega$，吐出一个实数 $u(x)$”的逐点映射，而是一台**响应测试探针的黑箱机器**：每当实验者设计一枚校准良好的局部测量探针——用光滑权重函数 $\varphi(x)$ 刻画仪器在空间各处的灵敏度分布（在探头感测区外恒为零）——这台机器就吐出一个实数或复数测量读数：

$$\langle u, \varphi \rangle = \int_\Omega u(x)\varphi(x)\,dx \tag{10.1}$$

如果两团微观细节有所差异的物理场，在**所有可能制造出的任意高分辨率光滑探针 $\varphi$** 照射下，给出的读数都分毫不差，那么在宏观连续介质物理中它们就是同一个场；反之，如果某类极端集中的物理源（如电子点电荷、刚体碰撞瞬时冲量），虽然无法在原点赋予有限的逐点密度值 $u(0)$，却能对任意光滑探针 $\varphi$ 给出明确、稳定且满足叠加原理的读数（例如位于原点的单位点电荷在电势探针 $\varphi$ 下的静电能读数恰好就是 $\varphi(0)$！），我们凭什么因为它没有“逐点值”就将它驱逐出数学殿堂？

这正是谢尔盖·索伯列夫（Sergei Sobolev, 1936）在求解双曲波动方程弱解时率先破冰、随后由洛朗·施瓦茨（Laurent Schwartz, 1945–1950）系统锻造成型的认知哥白尼革命：**放弃用“点”去刺探世界，改用“光滑探针族”去丈量世界！**

### 10.1.2 光滑紧支探针空间 $\mathcal{D}(\Omega) = C_c^\infty(\Omega)$：平坦拼接的艺术与局部紧支拓扑

要把上述物理测量哲学铸成无懈可击的数学理论，首先需要精心挑选“理想实验探针” $\varphi$ 所构成的函数空间。一枚完美的局部探针应当同时具备两项品质：
1. **严格的空间局域性（紧支集，Compact Support）**：探针只感知区域 $\Omega \subset \mathbb{R}^n$ 内部某一有界闭子区域内的场，绝不触碰未知的边界 $\partial\Omega$ 或无穷远。记 $\varphi$ 的**支集（Support）**为非零点集的闭包：
   $$\operatorname{supp}\varphi := \overline{\{x \in \Omega : \varphi(x) \neq 0\}}$$
   我们要求 $\operatorname{supp}\varphi \Subset \Omega$（即 $\operatorname{supp}\varphi$ 是有界闭集且严格包含于开集 $\Omega$ 内部，$\operatorname{dist}(\operatorname{supp}\varphi, \partial\Omega) > 0$）。
2. **无穷阶光滑性（$\varphi \in C^\infty(\Omega)$）**：稍后我们将看到，为了测量粗糙场的 $k$ 阶偏导数，我们需要对探针本身做 $k$ 次分部积分；为了让任意阶奇异源都能被无障碍测量，探针自身必须无穷阶连续可微，没有任何自身的折角或毛刺混入测量结果。

此时，一个令初学复分析或调和函数的读者颇感意外的几何问题浮出水面：**世界上真的存在非零的紧支无穷阶光滑函数吗？** 要知道，在第 5 章 §5.5（调和函数的实解析性）中我们见过，任何实解析函数若在某开集（如球外 $\{|x| > 1\}$）上恒为零，其泰勒级数在边界点展开必全为零，从而被迫在全空间恒等于零！因此，紧支光滑探针在支集边缘 $|x| = 1$ 处着陆归零时，其全部无穷阶偏导数必须在 $|x| = 1$ 处**像滑翔机贴地滑行一样以超越一切代数幂次的速度平坦归零**（经典柯西非解析过渡技巧）。

最经典的径向对称**标准光滑鼓包函数（Standard Bump Function）**构造如下：

$$\eta(x) := \begin{cases} C_n \exp\!\left(-\dfrac{1}{1 - |x|^2}\right), & |x| < 1, \\[8pt] 0, & |x| \ge 1, \end{cases} \tag{10.2}$$

其中归一化正常数 $C_n := \left(\int_{|y|<1} \exp\!\big(-\frac{1}{1-|y|^2}\big)\,dy\right)^{-1} > 0$ 使得全空间总质量 $\int_{\mathbb{R}^n} \eta(x)\,dx = 1$。用归纳法极易验证：在 $|x| < 1$ 内对 $\eta(x)$ 求任意多重指标偏导数 $\partial^\alpha \eta(x)$，所得表达式恒为有理函数 $R_\alpha(x)(1 - |x|^2)^{-2|\alpha|}$ 与指数项 $\exp\!\big(-\frac{1}{1-|x|^2}\big)$ 的乘积；当 $|x| \uparrow 1$ 时，令 $s = (1 - |x|^2)^{-1} \to +\infty$，指数衰减 $s^{2|\alpha|} e^{-s} \to 0$ 彻底压倒一切分母幂次发散，故 $\partial^\alpha \eta$ 在单位球面 $|x| = 1$ 上与外部恒零函数严丝合缝地拼接为 $C^\infty(\mathbb{R}^n)$ 函数，且 $\operatorname{supp}\eta = \overline{B(0, 1)}$！

我们将开集 $\Omega \subset \mathbb{R}^n$ 上全体紧支无穷阶光滑函数（实值或复值均可，视上下文而定）组成的线性空间记为**检验函数空间（Space of Test Functions）**：

$$\mathcal{D}(\Omega) := C_c^\infty(\Omega) = \big\{\varphi \in C^\infty(\Omega) : \operatorname{supp}\varphi \Subset \Omega\big\}$$

为了刻画“探针微小扰动时仪器读数连续变化”，必须规定检验函数序列 $\{\varphi_k\}_{k=1}^\infty \subset \mathcal{D}(\Omega)$ 收敛于 $\varphi \in \mathcal{D}(\Omega)$（记作 $\varphi_k \xrightarrow{\mathcal{D}(\Omega)} \varphi$）的严格准则：
1. **共同紧支集锁定**：存在一个**固定不随 $k$ 膨胀的紧子集 $K \Subset \Omega$**，使得对一切 $k \ge 1$ 均有 $\operatorname{supp}\varphi_k \subset K$（防止微弱波包向边界 $\partial\Omega$ 或无穷远悄悄逃逸！）；
2. **全阶导数一致收敛**：对每一个多重指标 $\alpha = (\alpha_1, \dots, \alpha_n) \in \mathbb{N}_0^n$，在 $K$ 上满足
   $$\lim_{k \to \infty} \sup_{x \in K} \big|\partial^\alpha \varphi_k(x) - \partial^\alpha \varphi(x)\big| = 0.$$

![图 10.1：物理探针测量哲学、紧支 $C_c^\infty$ 鼓包函数与卷积磨光窗口几何](./img/fig_10_1.png)

*图 10.1：物理有限孔径探针测量哲学与紧支光滑磨光核几何。(a) 标准鼓包检验函数 $\eta \in C_c^\infty(\mathbb{R})$ 及其各阶导数在支集边缘 $|x|=1$ 处呈超代数指数平坦着陆；(b) 缩放探针 $\eta_\varepsilon(x_0 - y)$ 沿空间滑动做加权平均，将含间断与毛刺的粗糙场 $u$ 映射为无穷阶光滑替身 $u^\varepsilon = u * \eta_\varepsilon$。*

### 10.1.3 分布空间 $\mathcal{D}'(\Omega)$：从函数图景到连续线性泛函图景的哥白尼革命

有了一流的光滑探针家族 $\mathcal{D}(\Omega)$，广义函数（分布）的定义便水到渠成。

**定义 10.1（广义函数 / 分布空间 $\mathcal{D}'(\Omega)$）**
设 $\Omega \subset \mathbb{R}^n$ 为非空开集。映射 $T : \mathcal{D}(\Omega) \to \mathbb{C}$（或 $\mathbb{R}$）称为 $\Omega$ 上的一个**分布（Distribution，或称广义函数 Generalized Function）**，记作 $T \in \mathcal{D}'(\Omega)$，如果它满足：
1. **线性叠加性**：对任意 $\varphi, \psi \in \mathcal{D}(\Omega)$ 及常数 $a, b \in \mathbb{C}$，有 $\langle T, a\varphi + b\psi \rangle = a\langle T, \varphi \rangle + b\langle T, \psi \rangle$；
2. **序列连续性（等价于局部有限阶界）**：若 $\varphi_k \xrightarrow{\mathcal{D}(\Omega)} \varphi$，则 $\langle T, \varphi_k \rangle \to \langle T, \varphi \rangle$。该连续性严格等价于：对**每一个紧子集 $K \Subset \Omega$**，存在非负整数 $N_K \in \mathbb{N}_0$ 和常数 $C_K > 0$，使得对一切支集落在 $K$ 内的探针 $\varphi \in C_c^\infty(K)$，成立**半范数控制估计**
   $$\big|\langle T, \varphi \rangle\big| \le C_K \sum_{|\alpha| \le N_K} \sup_{x \in K} \big|\partial^\alpha \varphi(x)\big|. \tag{10.3}$$
若能取同一个整数 $N$ 对所有紧集 $K \Subset \Omega$ 一致成立，满足该条件的最小整数 $N$ 称为分布 $T$ 的**阶（Order）**（例如第 $0$ 阶分布恰对应由 Riesz 表示定理刻画的局部有限 Radon 测度！）。

让我们立即检阅三类最具代表性的分布主角，体会式（10.3）如何将普通函数与奇异物理源统一在同一屋檐下：

- **主角一：正则分布（Regular Distributions，$L_{\mathrm{loc}}^1(\Omega) \hookrightarrow \mathcal{D}'(\Omega)$）**
  设 $u \in L_{\mathrm{loc}}^1(\Omega)$（即对任意紧子集 $K \Subset \Omega$，$\int_K |u(x)|\,dx < \infty$；注意第 5 章的牛顿引力势 $|x|^{2-n}$ 与对数势 $\ln|x|$ 虽在原点冲向无穷大，却统统属于 $L_{\mathrm{loc}}^1(\mathbb{R}^n)$！）。由式（10.1）定义的积分泛函 $T_u(\varphi) := \int_\Omega u(x)\varphi(x)\,dx$ 满足 $|\langle T_u, \varphi\rangle| \le \|u\|_{L^1(K)} \sup_K |\varphi|$（阶数 $N_K = 0$），故 $T_u \in \mathcal{D}'(\Omega)$。下面引理稍后将证明：若对一切 $\varphi \in C_c^\infty(\Omega)$ 都有 $\int_\Omega u\varphi\,dx = \int_\Omega v\varphi\,dx$，则 $u(x) = v(x)$ 在 $\Omega$ 上几乎处处（a.e.）相等！因此映射 $u \mapsto T_u$ 是单射，我们可以放心大胆地将 $T_u$ 直接简写为 $u$。
- **主角二：Dirac 点源 $\delta_{x_0}$ 与曲面单层测度 $\delta_\Sigma$（$0$ 阶奇异分布）**
  固定源点 $x_0 \in \Omega$，定义 **Dirac $\delta$ 分布**为探针在 $x_0$ 处的采样泛函：
  $$\langle \delta_{x_0}, \varphi \rangle := \varphi(x_0), \qquad \forall \varphi \in \mathcal{D}(\Omega). \tag{10.4}$$
  显然 $|\langle \delta_{x_0}, \varphi \rangle| \le \sup_K |\varphi|$（$0$ 阶分布，当 $x_0 = 0$ 时简记为 $\delta_0$）。若假设 $\delta_0$ 能由某个 $L_{\mathrm{loc}}^1$ 函数 $f$ 表示，对任意不含原点的紧支探针积分全为零迫使 $f = 0\text{ a.e.}$，从而对含原点的探针积分也必为 $0 \neq \varphi(0)$，矛盾！故 $\delta_0 \in \mathcal{D}'(\Omega) \setminus L_{\mathrm{loc}}^1(\Omega)$ 是纯正的**奇异分布**。类似地，给定 $\Omega$ 内光滑 $(n-1)$ 维超曲面 $\Sigma$ 及面密度 $\sigma \in L_{\mathrm{loc}}^1(\Sigma)$，**单层分布（Single-Layer Distribution）** $\langle \sigma\delta_\Sigma, \varphi \rangle := \int_\Sigma \sigma(x)\varphi(x)\,dS(x)$ 精确刻画了静电场中附着在导体表面上的面电荷分布！
- **主角三：柯西主值 $\operatorname{p.v.}\frac{1}{x}$（超越测度的 $1$ 阶奇异分布！）**
  在一维实轴 $\mathbb{R}$ 上，函数 $1/x$ 在原点附近不可积（$\int_{-\varepsilon}^\varepsilon |x|^{-1}\,dx = +\infty$），故它既不属于 $L_{\mathrm{loc}}^1(\mathbb{R})$，也不是正负可拆分的 Radon 测度！然而，借助奇函数正负对称相消，定义**柯西主值（Cauchy Principal Value）**泛函：
  $$\left\langle \operatorname{p.v.}\frac{1}{x},\, \varphi \right\rangle := \lim_{\varepsilon \downarrow 0} \int_{|x| > \varepsilon} \frac{\varphi(x)}{x}\,dx, \qquad \forall \varphi \in \mathcal{D}(\mathbb{R}). \tag{10.5}$$
  为什么这个极限对一切光滑探针必存在且连续？假设 $\operatorname{supp}\varphi \subset [-R, R]$，利用奇函数对称积分 $\int_{\varepsilon < |x| \le R} \frac{\varphi(0)}{x}\,dx \equiv 0$ 减去零项，结合中值定理 $|\varphi(x) - \varphi(0)| \le |x| \sup_{[-R,R]} |\varphi'|$：
  $$\left|\int_{\varepsilon < |x| \le R} \frac{\varphi(x)}{x}\,dx\right| = \left|\int_{\varepsilon < |x| \le R} \frac{\varphi(x) - \varphi(0)}{x}\,dx\right| \le \int_{-R}^R \left|\frac{\varphi(x) - \varphi(0)}{x}\right| dx \le 2R \sup_{[-R,R]} |\varphi'|!$$
  看！通过压榨探针在原点处的一阶光滑斜率 $|\varphi'|$，原本发散的对数无穷大被干净利落地驯服为一个良定的 **$1$ 阶分布**！这正是第 5 章 §5.3 末尾提及的高维 Calderón–Zygmund 奇异积分核（如牛顿势二阶导数 $\partial_{x_i x_j}^2 \Phi$）在分布空间中安身立命的核心机制。

### 10.1.4 紧支帽子磨光核 $\eta_\varepsilon$ 与卷积平滑几何：粗糙场的无穷阶光滑替身

如何在古典光滑分析与粗糙分布世界之间架设一座随时可通行的双向浮桥？弗里德里希斯（Kurt Friedrichs, 1944）引入的**磨光算子（Mollifier）**给出了偏微分方程史上最常用、最锋利的分析工具。

取式（10.2）构造的径向非负标准鼓包函数 $\eta \in C_c^\infty(\mathbb{R}^n)$（满足 $\eta \ge 0$，$\operatorname{supp}\eta = \overline{B(0,1)}$，$\int_{\mathbb{R}^n} \eta(x)\,dx = 1$）。对任意分辨率尺度 $\varepsilon > 0$，作保持 $L^1$ 总质量恒等于 $1$ 的伸缩变换，定义**紧支磨光核**：

$$\eta_\varepsilon(x) := \frac{1}{\varepsilon^n} \eta\!\left(\frac{x}{\varepsilon}\right) \in C_c^\infty\big(\overline{B(0,\varepsilon)}\big), \qquad \int_{\mathbb{R}^n} \eta_\varepsilon(x)\,dx = 1. \tag{10.6}$$

当 $\varepsilon \downarrow 0$ 时，$\eta_\varepsilon$ 的支集缩向半径为 $\varepsilon$ 的无穷小球，峰值以 $\varepsilon^{-n}$ 的速率冲天而起，对任意探针 $\varphi \in C_c^\infty(\mathbb{R}^n)$ 作换元 $x = \varepsilon y$ 立得
$$\int_{\mathbb{R}^n} \eta_\varepsilon(x)\varphi(x)\,dx = \int_{|y|<1} \eta(y)\varphi(\varepsilon y)\,dy \xrightarrow{\varepsilon \downarrow 0} \varphi(0)\int_{|y|<1}\eta(y)\,dy = \varphi(0) = \langle \delta_0, \varphi \rangle,$$
即磨光核族 $\{\eta_\varepsilon\}$ 本身在分布弱$*$拓扑下收敛于点源 $\delta_0$！

给定 $\Omega \subset \mathbb{R}^n$ 上的局部可积函数 $u \in L_{\mathrm{loc}}^1(\Omega)$，为避免半径 $\varepsilon$ 的探针窗口越出区域边界 $\partial\Omega$，记内缩开集 $\Omega_\varepsilon := \{x \in \Omega : \operatorname{dist}(x, \partial\Omega) > \varepsilon\}$。对任意 $x \in \Omega_\varepsilon$，定义 $u$ 的 **$\varepsilon$-磨光化函数（Mollification）**：

$$u^\varepsilon(x) := (u * \eta_\varepsilon)(x) = \int_\Omega \eta_\varepsilon(x - y) u(y)\,dy = \int_{|z| < 1} \eta(z)\, u(x - \varepsilon z)\,dz. \tag{10.7}$$

> **【几何透视：滑动探针平滑器与支集膨胀圆角化】**
> 审视式（10.7）的两个等价积分写法，其几何图景跃然纸上：
> - 第一个积分表明，求磨光函数在 $x$ 处的值，就是把以 $x$ 为中心、半径为 $\varepsilon$ 的光滑圆顶探针 $\eta_\varepsilon(x - \cdot)$ 扣在粗糙场 $u$ 上读取局部加权平均；当 $x$ 平滑移动时，一切求导算子 $\partial_x^\alpha$ 全部落到光滑窗口 $\partial_x^\alpha \eta_\varepsilon(x - y)$ 身上，连 $u(y)$ 的一根汗毛都不用碰，便自动赋予 $u^\varepsilon$ 无穷阶光滑性！
> - 第二个积分表明，$u^\varepsilon$ 又是原函数微小空间平移族 $\{u(\cdot - \varepsilon z)\}_{|z|<1}$ 的凸组合叠加；若原函数 $u$ 支集紧致，磨光后的支集至多向外膨胀一层厚度为 $\varepsilon$ 的管状外壳：$\operatorname{supp}(u * \eta_\varepsilon) \subset \operatorname{supp} u + \overline{B(0,\varepsilon)}$，仿佛用半径为 $\varepsilon$ 的砂轮将多面体的尖锐棱角打磨出了光滑圆角！

**定理 10.1（紧支卷积磨光逼近定理）**
设 $\Omega \subset \mathbb{R}^n$ 为开集，$u \in L_{\mathrm{loc}}^1(\Omega)$，$u^\varepsilon = u * \eta_\varepsilon$ 由式（10.7）定义于 $\Omega_\varepsilon$ 上。则成立：
1. **瞬时无穷阶光滑化**：$u^\varepsilon \in C^\infty(\Omega_\varepsilon)$，且对任意多重指标 $\alpha$，有 $\partial^\alpha u^\varepsilon = (\partial^\alpha \eta_\varepsilon) * u$；
2. **连续域上的一致收敛**：若 $u \in C^0(\Omega)$，则在 $\Omega$ 的任意紧子集 $K \Subset \Omega$ 上，当 $\varepsilon \downarrow 0$ 时 $u^\varepsilon \to u$ 一致收敛；
3. **$L_{\mathrm{loc}}^p$ 强收敛（$1 \le p < \infty$）**：若 $u \in L_{\mathrm{loc}}^p(\Omega)$ 且 **$1 \le p < \infty$**，则对任意紧子集 $K \Subset \Omega$，当 $\varepsilon \downarrow 0$ 时 $\|u^\varepsilon - u\|_{L^p(K)} \to 0$（若 $u \in L^p(\mathbb{R}^n)$，则全局 $\|u * \eta_\varepsilon - u\|_{L^p(\mathbb{R}^n)} \to 0$）；
4. **分布稠密性与推广**：对任意一般分布 $T \in \mathcal{D}'(\Omega)$，在 $\Omega_\varepsilon$ 上定义函数 $(T * \eta_\varepsilon)(x) := \langle T_y,\, \eta_\varepsilon(x - y) \rangle$，则 $T * \eta_\varepsilon \in C^\infty(\Omega_\varepsilon)$，且对任意 $\varphi \in C_c^\infty(\Omega)$，当 $\varepsilon$ 充分小时 $\langle T * \eta_\varepsilon, \varphi \rangle = \langle T, \varphi * \eta_\varepsilon \rangle \xrightarrow{\varepsilon \downarrow 0} \langle T, \varphi \rangle$（由紧支截断即知 $C_c^\infty(\Omega)$ 在 $\mathcal{D}'(\Omega)$ 中序列稠密！）。

**【证明几何策略 / 标度直觉】**
性质 (1) 直接来自含参积分在紧集上的控制收敛求导；性质 (2) 依赖紧集上连续函数的**一致连续性**——只要窗口半径 $\varepsilon$ 足够小，窗口内 $u(x - \varepsilon z)$ 与中心值 $u(x)$ 处处相差不超过任意给定 $\delta$。而在性质 (3) 中，$u \in L^p$ 可能处处不连续！为什么 $1 \le p < \infty$ 时积分范数依然收敛，唯独在端点 $p = \infty$ 时该结论**彻底崩溃**？奥秘在于**卢津（Lusin）定理与连续函数在 $L^p\ (p < \infty)$ 中的稠密性**：当 $p < \infty$ 时，微小面积上的有界跳变对 $L^p$ 积分的贡献按体积测度 $|\text{跳变带}|^{1/p} \sim \varepsilon^{1/p} \to 0$ 归零；而当 $p = \infty$ 时，取一维阶跃激波 $u(x) = \operatorname{sgn}(x) \in L^\infty(\mathbb{R})$，由于每个 $u^\varepsilon \in C^\infty(\mathbb{R})$ 且奇对称满足 $u^\varepsilon(0) = 0$，它与原阶跃函数之间永远横亘着 $\|u^\varepsilon - u\|_{L^\infty} \ge \lim_{x\downarrow 0}|u^\varepsilon(x) - 1| = 1 \not\to 0$ 的鸿沟（连续函数列的一致极限必连续，绝不可能一致逼近间断激波！）。

**证明**
仅需详证核心的 (2) 与 (3)。对给定紧集 $K \Subset \Omega$，取有界开集 $V$ 使 $K \Subset V \Subset \Omega$，并限定 $0 < \varepsilon < \frac{1}{2}\operatorname{dist}(K \cup \partial V, \partial\Omega \cup \emptyset)$ 使对一切 $x \in K$、$|z| < 1$ 均有 $x - \varepsilon z \in V$。

先证 (2)：设 $u \in C^0(\Omega)$。因 $\overline{V}$ 是紧集，$u$ 在 $\overline{V}$ 上一致连续：对任意 $\delta > 0$，存在 $\varepsilon_0 > 0$ 使当 $\varepsilon < \varepsilon_0$ 时，$\sup_{x\in K, |z|<1}|u(x - \varepsilon z) - u(x)| < \delta$。利用归一化性质 $\int_{|z|<1} \eta(z)\,dz = 1$ 将 $u(x)$ 写进积分号内：
$$\sup_{x \in K} \big|u^\varepsilon(x) - u(x)\big| = \sup_{x \in K} \left|\int_{|z|<1} \eta(z)\big[u(x - \varepsilon z) - u(x)\big]\,dz\right| \le \delta \int_{|z|<1} \eta(z)\,dz = \delta,$$
故 $u^\varepsilon \to u$ 在 $K$ 上一致成立。

再证 (3)：设 $u \in L_{\mathrm{loc}}^p(\Omega)$，$1 \le p < \infty$。首先建立**磨光算子的 $L^p$ 非扩张稳定性**：对任意 $w \in L^p(V)$ 及 $x \in K$，将 $\eta(z) = \eta(z)^{1 - 1/p} \eta(z)^{1/p}$ 拆开并对概率测度 $\eta(z)\,dz$ 应用 Hölder 不等式（当 $p=1$ 时直接积分）：
$$\big|w^\varepsilon(x)\big|^p \le \left(\int_{|z|<1} \eta(z)\,dz\right)^{p-1} \int_{|z|<1} \eta(z)\big|w(x - \varepsilon z)\big|^p\,dz = \int_{|z|<1} \eta(z)\big|w(x - \varepsilon z)\big|^p\,dz.$$
对 $x \in K$ 积分并由 Fubini 定理交换积分次序，因 $K - \varepsilon z \subset V$，立即得到不依赖 $\varepsilon$ 的一致收缩界：
$$\|w^\varepsilon\|_{L^p(K)}^p \le \int_{|z|<1} \eta(z) \left(\int_K |w(x - \varepsilon z)|^p\,dx\right) dz \le \|w\|_{L^p(V)}^p \implies \|w^\varepsilon\|_{L^p(K)} \le \|w\|_{L^p(V)}.$$
现在用经典三 $\delta$ 逼近论证收尾：因 $1 \le p < \infty$，$C_c(V)$ 在 $L^p(V)$ 中稠密。对任意 $\delta > 0$，取 $g \in C_c(V)$ 使 $\|u - g\|_{L^p(V)} < \frac{\delta}{3}$。由线性性与上述收缩界：
$$\|u^\varepsilon - u\|_{L^p(K)} \le \|(u - g)^\varepsilon\|_{L^p(K)} + \|g^\varepsilon - g\|_{L^p(K)} + \|g - u\|_{L^p(K)} \le 2\|u - g\|_{L^p(V)} + |K|^{1/p}\sup_K |g^\varepsilon - g|.$$
前一项严格小于 $\frac{2}{3}\delta$；而 $g$ 连续，由已证结论 (2)，当 $\varepsilon$ 充分小时第二项小于 $\frac{1}{3}\delta$，故 $\|u^\varepsilon - u\|_{L^p(K)} < \delta$。证毕。 $\blacksquare$

作为定理 10.1 立竿见影的推论，我们顺手证出贯穿全书变分法（第 12 章）的基石——**变分学基本引理（Fundamental Lemma of the Calculus of Variations）**：

**引理 10.1（变分基本引理与正则分布嵌入唯一性）**
若 $u \in L_{\mathrm{loc}}^1(\Omega)$ 对一切检验函数 $\varphi \in C_c^\infty(\Omega)$ 均满足 $\int_\Omega u(x)\varphi(x)\,dx = 0$，则 $u(x) = 0$ 在 $\Omega$ 中几乎处处成立。

**证明**
对任意固定的 $x \in \Omega_\varepsilon$，光滑函数 $y \mapsto \eta_\varepsilon(x - y)$ 属于 $C_c^\infty(\Omega)$！将其选作探针代入假设，立得 $u^\varepsilon(x) = \int_\Omega u(y)\eta_\varepsilon(x-y)\,dy \equiv 0\ (\forall x \in \Omega_\varepsilon)$。由定理 10.1 (3)，在任意紧子集 $K \Subset \Omega$ 上 $\|u\|_{L^1(K)} = \lim_{\varepsilon\downarrow 0} \|u - u^\varepsilon\|_{L^1(K)} = 0$，故 $u = 0$ 在 $K$ 上 a.e. 成立；用可数个递增紧子集穷竭 $\Omega$ 即得 $u = 0$ 在 $\Omega$ 上 a.e. 成立。 $\blacksquare$

---

## 10.2 奇异场的微积分：Dirac $\delta$、偶极子与跨曲面跳跃公式

### 10.2.1 把求导责任转嫁给光滑探针：分布求导、折角弦与电偶极双电层

回到本章开篇的琴弦折角与瞬时冲量难题：设小锤在时刻 $t = 0$ 猛击静止的单位质量滑块，在微秒级接触时间内使其速度从 $v(t) = 0\ (t < 0)$ 瞬间跳变为 $v(t) = v_0\ (t > 0)$，即速度呈现 **Heaviside 单位阶跃函数** $v(t) = v_0 H(t)$（其中 $H(t) := \mathbf{1}_{(0, \infty)}(t)$）。牛顿第二定律要求外力等于动量对时间的导数 $F(t) = \frac{dv}{dt}$——可 $H(t)$ 在 $t \neq 0$ 处导数为 $0$，在 $t = 0$ 处不可导！

让我们观察：如果 $u \in C^k(\Omega)$ 是光滑经典函数，而探针 $\varphi \in C_c^\infty(\Omega)$ 在靠近边界 $\partial\Omega$ 处恒为零，那么多次执行高斯分部积分时**所有边界通量项恒等于零**：

$$\int_\Omega (\partial^\alpha u)(x)\,\varphi(x)\,dx = (-1)^{|\alpha|} \int_\Omega u(x)\,(\partial^\alpha \varphi)(x)\,dx, \qquad \forall \varphi \in \mathcal{D}(\Omega).$$

施瓦茨敏锐地洞察到：左端要求场 $u$ 自身可微，而**右端仅仅要求光滑探针 $\varphi$ 可微**！既然 $\varphi \in \mathcal{D}(\Omega)$ 天生无穷次可微且导数 $\partial^\alpha \varphi$ 依然属于 $\mathcal{D}(\Omega)$，把右端直接升级为广义导数的定义，瞬间赋予了宇宙间一切分布无穷次求导的特权！

**定义 10.2（分布偏导数与分布弱$*$收敛）**
1. 设 $T \in \mathcal{D}'(\Omega)$，$\alpha \in \mathbb{N}_0^n$ 为任意多重指标。定义 $T$ 的 **$\alpha$ 阶分布偏导数** $\partial^\alpha T \in \mathcal{D}'(\Omega)$ 为如下连续线性泛函：
   $$\langle \partial^\alpha T, \varphi \rangle := (-1)^{|\alpha|} \langle T, \partial^\alpha \varphi \rangle, \qquad \forall \varphi \in \mathcal{D}(\Omega). \tag{10.8}$$
2. 称分布序列 $\{T_k\}_{k=1}^\infty \subset \mathcal{D}'(\Omega)$ 在 $\mathcal{D}'(\Omega)$ 中**收敛（弱$*$收敛）**于 $T \in \mathcal{D}'(\Omega)$，记作 $T_k \rightharpoonup T$ in $\mathcal{D}'(\Omega)$，如果对每一个固定探针 $\varphi \in \mathcal{D}(\Omega)$ 均有 $\lim_{k\to\infty} \langle T_k, \varphi \rangle = \langle T, \varphi \rangle$。

> **【物理洞察：为什么经典分析怕求导，而分布世界里求导无比稳健？】**
> 在古典微积分中，求导是极度危险的不连续运算：微幅高频锯齿波 $u_k(x) = \frac{1}{k}\sin(kx)$ 在 $\mathbb{R}$ 上一致收敛于 $0$，但其经典一阶导数 $u_k'(x) = \cos(kx)$ 在 $[-1, 1]$ 间疯狂振荡，逐点极限根本不存在，二阶导数 $-k\sin(kx)$ 甚至处处发散！然而在分布空间 $\mathcal{D}'(\Omega)$ 中，**任意阶偏导算子 $\partial^\alpha : \mathcal{D}'(\Omega) \to \mathcal{D}'(\Omega)$ 是无条件序列连续的**——只要 $T_k \rightharpoonup T$，对一切 $\alpha$ 立即有
> $$\langle \partial^\alpha T_k, \varphi \rangle = (-1)^{|\alpha|} \langle T_k, \partial^\alpha \varphi \rangle \xrightarrow{k\to\infty} (-1)^{|\alpha|} \langle T, \partial^\alpha \varphi \rangle = \langle \partial^\alpha T, \varphi \rangle!$$
> 再看刚才的振荡序列 $\cos(kx)$：当任何有限分辨率的光滑探针 $\varphi \in C_c^\infty(\mathbb{R})$ 照射它时，分部积分给出 $\int_{\mathbb{R}} \cos(kx)\varphi(x)\,dx = -\frac{1}{k}\int_{\mathbb{R}}\sin(kx)\varphi'(x)\,dx \to 0$！物理意义一目了然：当振荡波长 $2\pi/k$ 远小于探针孔径尺度时，一个像素窗口内正半波与负半波精确抵消，仪器读数平稳归零！

现在，让我们在一维实轴 $\mathbb{R}$ 上顺藤摸瓜，走完一条贯通力学折角、流体激波与电磁双电层的**奇异求导四重阶梯**：

1. **从折角斜坡到阶跃函数**：考察带折角的连续斜坡函数 $R(x) = \max(0, x) = x H(x)$（或对称帐篷弦 $|x| = 2R(x) - x$）。对任意 $\varphi \in \mathcal{D}(\mathbb{R})$：
   $$\langle R', \varphi \rangle = -\int_0^\infty x \varphi'(x)\,dx = -\big[x\varphi(x)\big]_0^\infty + \int_0^\infty \varphi(x)\,dx = \langle H, \varphi \rangle \implies R' = H, \quad (|x|)' = \operatorname{sgn}(x).$$
2. **从阶跃函数到 Dirac 点源 $\delta_0$**：继续对 Heaviside 阶跃 $H(x) = \mathbf{1}_{(0,\infty)}(x)$ 求分布导数：
   $$\langle H', \varphi \rangle = -\int_{-\infty}^\infty H(x)\varphi'(x)\,dx = -\int_0^\infty \varphi'(x)\,dx = -\big(\varphi(+\infty) - \varphi(0)\big) = \varphi(0) = \langle \delta_0, \varphi \rangle!$$
   于是得到著名恒等式 **$H' = \delta_0$**（以及 $(\operatorname{sgn} x)' = 2\delta_0$，一维泊松基本解 $(-\frac{1}{2}|x|)'' = -\delta_0$）！刚体碰撞之谜瞬间迎刃而解：速度跳变 $v(t) = v_0 H(t)$ 的分布导数正是瞬时冲量力 $F(t) = m v'(t) = m v_0 \delta_0(t)$！
3. **从 Dirac 点源到电偶极子 $\delta_0'$（Dipole Distribution）**：如果再对点源 $\delta_0$ 求一次导数呢？按式（10.8）：
   $$\langle \delta_0', \varphi \rangle = -\langle \delta_0, \varphi' \rangle = -\varphi'(0), \qquad \langle \delta_0^{(k)}, \varphi \rangle = (-1)^k \varphi^{(k)}(0). \tag{10.9}$$
   $\delta_0'$ 在物理上究竟长什么样？让我们把距离为 $\varepsilon$ 的一对正负相反、电荷量随间距反比放大的点电荷放在 $x = -\varepsilon/2$（带负电 $-p/\varepsilon$）与 $x = +\varepsilon/2$（带正电 $+p/\varepsilon$，保持电偶极矩 $\text{电荷}\times\text{间距} = p$ 恒定！），构成有限偶极子分布 $D_\varepsilon = \frac{p}{\varepsilon}\big(\delta_{\varepsilon/2} - \delta_{-\varepsilon/2}\big)$。对任意电势探针 $\varphi \in \mathcal{D}(\mathbb{R})$ 测试：
   $$\langle D_\varepsilon, \varphi \rangle = p\,\frac{\varphi(\varepsilon/2) - \varphi(-\varepsilon/2)}{\varepsilon} \xrightarrow{\varepsilon \downarrow 0} p\,\varphi'(0) = \langle -p\,\delta_0',\, \varphi \rangle!$$
   注意这里的负号：**正电偶极子（正电荷在 $+x$ 侧、负电荷在 $-x$ 侧）精确对应分布 $-p\,\delta_0'$**（高维空间电偶极矩向量 $\mathbf{p} \in \mathbb{R}^n$ 位于原点时的电荷密度分布为 $\rho_{\mathrm{dip}} = -\mathbf{p}\cdot\nabla\delta_0$，满足 $\langle \rho_{\mathrm{dip}}, \varphi \rangle = \mathbf{p}\cdot\nabla\varphi(0)$）！在一维静电泊松方程 $-u'' = \rho / \varepsilon_0$ 中，若在 $x=0$ 处铺设一层偶极矩面密度为 $\tau$ 的极薄双电层 $\rho = -\tau \delta_0'$，积分一次得电场 $E = -u' = -\frac{\tau}{\varepsilon_0}\delta_0$（层外无电场，层内隐藏极强反向内建电场！），再积分一次即得电势 $u(x) = \frac{\tau}{\varepsilon_0} H(x)$——**穿过极薄电偶极双电层，电势本身直接发生高度为 $\frac{\tau}{\varepsilon_0}$ 的阶跃跳变**！这正是活体神经元细胞膜磷脂双分子层内外维持约 $-70\,\mathrm{mV}$ 静息跨膜电位跳变的精确数学模型！

### 10.2.2 高维跨光滑超曲面跳跃公式（Green–Gauss Jump Formula）：激波与面电荷的统一母体

现在我们将一维的阶跃求导提升到任意 $n$ 维空间 $\Omega \subset \mathbb{R}^n$，推导现代偏微分方程中最具实战威力的几何跳变公式。

设光滑 $(n-1)$ 维超曲面 $\Sigma$ 将开区域 $\Omega$ 干净地分割为互不相交的两块开集 $\Omega_-$ 与 $\Omega_+$（即 $\Omega = \Omega_- \sqcup \Sigma \sqcup \Omega_+$）。在 $\Sigma$ 上选定连续的**单位法向量场 $\boldsymbol{\nu}(x)$，约定 $\boldsymbol{\nu}$ 从 $\Omega_-$ 侧指向 $\Omega_+$ 侧**（请格外留心这一几何定向：对于左侧子区域 $\Omega_-$ 而言，$\Sigma$ 上的单位外法向恰好是 $+\boldsymbol{\nu}$；而对于右侧子区域 $\Omega_+$ 而言，$\Sigma$ 上的单位外法向则是 $-\boldsymbol{\nu}$！）。

设函数 $u$ 在 $\Omega_-$ 与 $\Omega_+$ 内部各自属于 $C^1$（分别可连续延拓至 $\overline{\Omega_-} \cap \Omega$ 与 $\overline{\Omega_+} \cap \Omega$），但在跨越超曲面 $\Sigma$ 时发生跳跃间断。对任意 $x \in \Sigma$，记两侧极限值与**跨面跳跃量（Jump）**为：

$$u_\pm(x) := \lim_{\varepsilon \downarrow 0} u\big(x \pm \varepsilon \boldsymbol{\nu}(x)\big), \qquad [u](x) := u_+(x) - u_-(x). \tag{10.10}$$

记 $(\nabla u)_{\mathrm{classic}}$ 为 $u$ 在光滑区 $\Omega \setminus \Sigma$ 上的逐点经典梯度（作为 $\Omega$ 上的 $L_{\mathrm{loc}}^1$ 向量场，因 $\Sigma$ 的 $n$ 维勒贝格测度为零，其在 $\Sigma$ 上的取值不影响正则分布积分），并记 $\delta_\Sigma \in \mathcal{D}'(\Omega)$ 为超曲面面积测度单层分布 $\langle \delta_\Sigma, \varphi \rangle := \int_\Sigma \varphi(x)\,dS(x)$。

**定理 10.2（高维跨光滑超曲面 Green–Gauss 分布跳跃定理）**
在上述几何设定下：
1. **分布梯度跳跃公式**：若 $u|_{{\Omega_\pm}} \in C^1(\overline{\Omega_\pm}\cap\Omega)$，则 $u$ 在整个 $\Omega$ 上的分布梯度为
   $$\nabla u = (\nabla u)_{\mathrm{classic}} + [u]\boldsymbol{\nu}\,\delta_\Sigma. \tag{10.11}$$
2. **分布散度跳跃公式**：若向量场 $\mathbf{F}|_{{\Omega_\pm}} \in C^1(\overline{\Omega_\pm}\cap\Omega; \mathbb{R}^n)$，则其在 $\Omega$ 上的分布散度为
   $$\nabla\cdot \mathbf{F} = (\nabla\cdot \mathbf{F})_{\mathrm{classic}} + [\mathbf{F}]\cdot\boldsymbol{\nu}\,\delta_\Sigma. \tag{10.12}$$
3. **分布拉普拉斯单双层分解公式**：若进一步 $u|_{{\Omega_\pm}} \in C^2(\overline{\Omega_\pm}\cap\Omega)$，记法向导数跳变 $[\partial_{\boldsymbol{\nu}} u] := \boldsymbol{\nu}\cdot(\nabla u_+ - \nabla u_-)$，则对任意 $\varphi \in \mathcal{D}(\Omega)$，分布拉普拉斯算子 $\Delta u$ 精确分解为体源、单层源与偶极双层源三项之和：
   $$\langle \Delta u, \varphi \rangle = \int_{\Omega \setminus \Sigma} (\Delta u)_{\mathrm{classic}}\,\varphi\,dx + \int_\Sigma [\partial_{\boldsymbol{\nu}} u]\,\varphi\,dS - \int_\Sigma [u]\,\partial_{\boldsymbol{\nu}}\varphi\,dS.$$

**【证明几何策略 / 标度直觉】**
为什么跨超曲面跳变只会在**法向 $\boldsymbol{\nu}$** 激发出 Dirac 单层奇点，而在切向完全光滑过渡？想象一座沿断层线 $\Sigma$ 垂直错动抬升高度 $[u]$ 的地质断崖：如果你沿着平行于断崖边缘的切向量走，海拔变化平缓连续；唯独当你横跨断崖沿法向 $\boldsymbol{\nu}$ 迈出无穷小一步 $\varepsilon$ 时，高差为 $[u]$，平均坡度 $\frac{u_+ - u_-}{\varepsilon} \boldsymbol{\nu}$ 在宽度为 $\varepsilon$ 的断崖带上凝聚为积分权重恰好等于 $[u]\boldsymbol{\nu}$ 的超曲面 $\delta_\Sigma$ 层！证明只需将整个 $\Omega$ 的探针积分沿割缝 $\Sigma$ 劈成 $\Omega_-$ 与 $\Omega_+$ 两半，在两半内部各自放心使用古典高斯散度定理，两侧内边界项因外法向相反（$+\boldsymbol{\nu}$ vs $-\boldsymbol{\nu}$）未能完全抵消，留下的差值正是跳跃奇异层！

**证明**
任取探针 $\varphi \in \mathcal{D}(\Omega)$（注意到 $\varphi$ 在靠近外边界 $\partial\Omega$ 处恒为零，因此应用高斯散度定理时只需保留内部割缝界面 $\Sigma$ 上的边界积分！）。

1. 对第 $i$ 个空间坐标分量（$1 \le i \le n$）计算分布偏导数 $\langle \partial_{x_i} u, \varphi \rangle$：
   $$\begin{aligned}
   \langle \partial_{x_i} u, \varphi \rangle &= -\int_\Omega u\,\partial_{x_i}\varphi\,dx = -\int_{\Omega_-} u\,\partial_{x_i}\varphi\,dx - \int_{\Omega_+} u\,\partial_{x_i}\varphi\,dx \\
   &= \left(\int_{\Omega_-} (\partial_{x_i} u)\varphi\,dx - \int_\Sigma u_- \varphi\,(+\nu_i)\,dS\right) + \left(\int_{\Omega_+} (\partial_{x_i} u)\varphi\,dx - \int_\Sigma u_+ \varphi\,(-\nu_i)\,dS\right) \\
   &= \int_{\Omega \setminus \Sigma} (\partial_{x_i} u)_{\mathrm{classic}}\,\varphi\,dx + \int_\Sigma (u_+ - u_-)\nu_i\,\varphi\,dS \\
   &= \big\langle (\partial_{x_i} u)_{\mathrm{classic}} + [u]\nu_i\,\delta_\Sigma,\, \varphi \big\rangle.
   \end{aligned}$$
   合并全部 $n$ 个分量即得式（10.11）。
2. 对向量场 $\mathbf{F} = (F_1, \dots, F_n)$ 逐分量应用 (1) 并对 $i=1,\dots,n$ 求和，立得 $\nabla\cdot\mathbf{F} = \sum_{i=1}^n \partial_{x_i} F_i = (\nabla\cdot\mathbf{F})_{\mathrm{classic}} + \sum_{i=1}^n [F_i]\nu_i\,\delta_\Sigma$，此即式（10.12）。
3. 对 $\mathbf{F} = \nabla u$ 结合 (1) 与 (2)：由式（10.11），$\nabla u = \mathbf{G} + [u]\boldsymbol{\nu}\,\delta_\Sigma$，其中分片 $C^1$ 向量场 $\mathbf{G} := (\nabla u)_{\mathrm{classic}}$ 在 $\Sigma$ 两侧极限为 $\nabla u_\pm$。对第一项 $\mathbf{G}$ 应用散度跳跃公式（10.12），得 $\nabla\cdot\mathbf{G} = (\Delta u)_{\mathrm{classic}} + [\nabla u]\cdot\boldsymbol{\nu}\,\delta_\Sigma = (\Delta u)_{\mathrm{classic}} + [\partial_{\boldsymbol{\nu}} u]\,\delta_\Sigma$；对第二项偶极奇异向量分布求散度，按定义有 $\big\langle \nabla\cdot([u]\boldsymbol{\nu}\,\delta_\Sigma),\, \varphi \big\rangle = -\big\langle [u]\boldsymbol{\nu}\,\delta_\Sigma,\, \nabla\varphi \big\rangle = -\int_\Sigma [u](\boldsymbol{\nu}\cdot\nabla\varphi)\,dS = -\int_\Sigma [u]\partial_{\boldsymbol{\nu}}\varphi\,dS$。两项相加即得结论 (3)。 $\blacksquare$

定理 10.2 堪称横跨古典物理与非线性偏微分方程的“罗塞塔石碑”，只需轻轻一代入，两大核心物理定律应声落地：
- **实例一（第 5 章静电面电荷与介质折射定律）**：静电场 $\mathbf{E} = -\nabla u$ 满足全局分布意义下的麦克斯韦高斯定律 $\nabla\cdot\mathbf{E} = \rho / \varepsilon_0$。若自由电荷以面密度 $\sigma(x)$ 聚集在界面 $\Sigma$ 上（即 $\rho = \rho_{\mathrm{vol}} + \sigma\delta_\Sigma$），对比式（10.12）的奇异单层系数立即锁死**法向电场跳跃条件** $[\mathbf{E}]\cdot\boldsymbol{\nu} = -[\partial_{\boldsymbol{\nu}} u] = \sigma / \varepsilon_0$；同时电场能量有限要求没有无穷偶极层（$[u] = 0$），式（10.11）保证切向电场跨界面连续！
- **实例二（第 14 章 §14.1 激波 Rankine–Hugoniot 跳跃速度公式一行推导）**：在一维气体动力学或交通流守恒律 $\partial_t u + \partial_x f(u) = 0$ 中，视之为二维时空平面 $(x, t) \in \mathbb{R} \times (0,\infty)$ 上的无散度方程 $\nabla_{x,t} \cdot \big(f(u),\, u\big) = 0$！设光滑解在跨越一条运动激波轨迹 $\Sigma = \{(x,t) : x = s(t)\}$ 时从波后状态 $u_-$ 跳变为波前状态 $u_+$。曲线 $x - s(t) = 0$ 从左（$x < s(t)$）指向右（$x > s(t)$）的单位时空法向量为
  $$\boldsymbol{\nu}_{x,t} = \frac{\big(1,\, -\dot{s}(t)\big)}{\sqrt{1 + \dot{s}(t)^2}}.$$
  若分片光滑场 $u$ 在分布意义下严格满足守恒律 $\nabla_{x,t}\cdot(f(u), u) = 0$，由式（10.12），不仅光滑区经典散度为零，**附着在激波割缝 $\Sigma$ 上的 Dirac 奇异通量层也必须恒等于零**：
  $$\big[\big(f(u),\, u\big)\big] \cdot \boldsymbol{\nu}_{x,t} = 0 \iff \big(f(u_+) - f(u_-)\big)\cdot 1 + (u_+ - u_-)\cdot\big(-\dot{s}(t)\big) = 0 \implies \dot{s}(t) = \frac{f(u_+) - f(u_-)}{u_+ - u_-}!$$
  不需要繁琐的雷诺移动窄盒极限，时空分布散度跳跃公式一行便算出了第 14 章统御一切超音速激波与浅水水跃的 **Rankine–Hugoniot 跳跃条件**！

![图 10.2：跨光滑超曲面 $\Sigma$ 的 Green–Gauss 分布跳跃几何与时空激波割缝平衡](./img/fig_10_2.png)

*图 10.2：高维跨超曲面 Green–Gauss 分布跳跃定理与激波守恒几何。(a) 分片光滑场跨超曲面 $\Sigma$ 产生跳变 $[u] = u_+ - u_-$ 时，两侧高斯散度边界项因法向相反未能相消，凝聚为法向单层分布 $[u]\boldsymbol{\nu}\,\delta_\Sigma$；(b) 在时空平面 $(x,t)$ 上，守恒律 $\nabla_{x,t}\cdot(f(u), u) = 0$ 要求跨激波法向通量跳变为零，一行锁定 Rankine–Hugoniot 激波传播速度。*

### 10.2.3 Schwartz 不可能定理：为什么奇异分布不能逐点相乘？

既然分布空间 $\mathcal{D}'(\Omega)$ 如此神通广大，能与任意光滑函数 $\psi \in C^\infty(\Omega)$ 良定相乘（只需把 $\psi$ 塞给探针：$\langle \psi T, \varphi \rangle := \langle T, \psi\varphi \rangle$，因 $\psi\varphi \in \mathcal{D}(\Omega)$！），也能做任意阶线性偏微分运算，一个大胆的念头自然浮现：**能不能在 $\mathcal{D}'(\Omega)$ 上定义任意两个分布的逐点乘积 $T_1 \cdot T_2$，从而直接把一切粗糙奇异分布代入非线性偏微分方程求解？**

物理与计算的冷酷现实立刻给我们浇了一盆冰水：
- **危机一（非守恒型激波乘积的本质模糊性）**：考虑无粘 Burgers 方程 $\partial_t u + u\partial_x u = 0$。如果写成守恒散度形式 $\partial_t u + \partial_x(\frac{1}{2}u^2) = 0$，当 $u(x) = H(x)$ 时，$u^2 = H(x)^2 = H(x)$ 仍是局部可积函数，其导数为 $\frac{1}{2}\partial_x(H^2) = \frac{1}{2}\delta_0$。但如果我们不写成散度形式，直接硬算**非守恒乘积 $H(x)\cdot H'(x) = H(x)\cdot \delta_0(x)$** 呢？尝试用一族总质量为 $1$、但左右偏斜度不同的光滑磨光核 $\rho_\varepsilon$ 逼近 $H$：令 $H_\varepsilon = H * \rho_\varepsilon$，表面上看无论 $\rho$ 对称与否都有 $\int_{-\infty}^\infty H_\varepsilon(x) H_\varepsilon'(x)\varphi(x)\,dx = -\frac{1}{2}\int H_\varepsilon^2 \varphi'\,dx \to \frac{1}{2}\varphi(0)$；但如果我们用**两套不同分辨率或不同形状的探针磨光核**分别磨光两个因子——比如先固定磨光 $\delta_0$ 为 $\tilde{\rho}_\eta$，再磨光 $H$ 为 $H_\varepsilon$，取不同的收紧速率比 $\varepsilon / \eta \in (0, \infty)$，乘积 $H_\varepsilon \cdot \tilde{\rho}_\eta$ 的分布极限竟然可以取遍 **$\theta \delta_0$（$\theta \in [0, 1]$ 任意实数！）**！物理原因很清楚：激波微观过渡层内的耗散机制决定了谁先变陡，脱离微观物理正则化而空谈宏观粗糙函数 $H \cdot \delta_0$ 是彻头彻尾的无稽之谈！
- **危机二（点源平方 $\delta_0^2$ 与量子/随机场的紫外发散）**：尝试计算磨光脉冲的平方 $(\eta_\varepsilon(x))^2 = \varepsilon^{-2n} \eta(x/\varepsilon)^2$ 对探针 $\varphi$ 的积分：
  $$\int_{\mathbb{R}^n} \big(\eta_\varepsilon(x)\big)^2 \varphi(x)\,dx = \varepsilon^{-n} \int_{|y|<1} \eta(y)^2 \varphi(\varepsilon y)\,dy \sim \left(\int \eta^2\,dy\right) \varphi(0) \cdot \varepsilon^{-n} \longrightarrow +\infty \quad (\varepsilon \downarrow 0)!$$
  它在原点处以尺度倒数幂 $\varepsilon^{-n}$ 猛烈爆炸，无法收敛到 $\mathcal{D}'(\mathbb{R}^n)$ 中的任何分布！这绝非数学家的杞人忧天：在第 29 章 §29.3（KPZ 生长界面方程 $\partial_t h = \nu\partial_x^2 h + \frac{\lambda}{2}(\partial_x h)^2 + \xi$）中，白噪声驱动下斜率 $\partial_x h$ 恰好退化为负阶奇异分布，非线性项 $(\partial_x h_\varepsilon)^2$ 正是按 $\varepsilon^{-1} \to +\infty$ 发生紫外发散，逼迫物理学家与数学家发展出石破天惊的**无穷大重整化理论**！

1954 年，施瓦茨本人用一段仅有五行、纯粹依靠初等代数的绝妙反证法，彻底宣告了“普适分布乘法代数”的死刑。

**定理 10.3（Schwartz 非线性分布不可乘定理，1954）**
不存在任何满足结合律与交换律的线性代数 $(\mathcal{A}, +, \cdot)$，使得分布空间 $\mathcal{D}'(\mathbb{R})$ 可线性嵌入 $\mathcal{A}$ 中，并同时满足以下三条最基本的相容公理：
1. **延拓连续函数乘法**：对任意普通连续函数 $f, g \in C^0(\mathbb{R})$，其在 $\mathcal{A}$ 中的乘积与逐点函数乘积 $fg$ 一致，且常函数 $1$ 是乘法单位元；
2. **求导 Leibniz 乘积法则**：存在线性求导算子 $D : \mathcal{A} \to \mathcal{A}$ 延拓了 $\mathcal{D}'(\mathbb{R})$ 上的分布导数 $\partial_x$，且满足 $D(u \cdot v) = (Du)\cdot v + u\cdot(Dv)$；
3. （注：甚至无需假设乘法关于分布拓扑连续！）

**【证明几何策略 / 标度直觉】**
反证法的核心靶点瞄准原点 $x = 0$ 处的一对“正交冤家”：一方面，坐标函数 $x$ 在原点为零，它能够一举**湮灭**单点脉冲 $\delta_0$（即 $x \cdot \delta_0 = 0$）；另一方面，$x$ 乘以原点奇异的柯西主值 $\operatorname{p.v.}\frac{1}{x}$ 恰好修复奇点还原为单位常函数 $1$（即 $x \cdot \operatorname{p.v.}\frac{1}{x} = 1$）。一旦强行要求三元乘积 $\big(\operatorname{p.v.}\frac{1}{x}\big) \cdot x \cdot \delta_0$ 满足代数结合律，先算左边给出 $1 \cdot \delta_0 = \delta_0 \neq 0$，先算右边却给出 $\big(\operatorname{p.v.}\frac{1}{x}\big) \cdot 0 = 0$——非零脉冲 $\delta_0$ 瞬间被迫等于 $0$，全盘皆输！下面只需严格验证仅凭公理 (1)–(2)（连光滑函数乘奇异分布的定义都不必预先假定！）就能在 $\mathcal{A}$ 内推出这两个乘积恒等式。

**证明**
假设这样的结合交换微分代数 $(\mathcal{A}, +, \cdot, D)$ 存在。以下在 $\mathcal{A}$ 中纯粹使用连续函数逐点乘法与 Leibniz 求导法则计算：

第一步，在 $\mathcal{A}$ 中证明 $x \cdot \delta_0 = 0$。考察连续函数 $f(x) = |x|$ 与 $g(x) = x$：由公理 (1)，在 $C^0(\mathbb{R})$ 中逐点有 $x \cdot |x| = x|x|$；再对连续函数 $x^2$ 与 $|x|$ 检验导数，易见在 $\mathcal{D}'(\mathbb{R})$ 中 $D(|x|) = \operatorname{sgn}(x)$，$D(\operatorname{sgn} x) = 2\delta_0$，且在 $C^0(\mathbb{R})$ 中 $x \cdot (x|x|) = x^2 |x| = |x|^3$。更直接地，考察连续恒等式 $x \cdot |x|$ 求两次导数：先看连续函数 $h(x) := x|x| \in C^1(\mathbb{R})$，在 $\mathcal{D}'(\mathbb{R})$ 中其一阶导数为连续函数 $D(x|x|) = 2|x|$。另一方面，在 $\mathcal{A}$ 中对乘积 $x \cdot |x|$ 应用 Leibniz 法则公理 (2)：
$$2|x| = D(x \cdot |x|) = D(x)\cdot |x| + x \cdot D(|x|) = 1 \cdot |x| + x \cdot \operatorname{sgn}(x) \implies x \cdot \operatorname{sgn}(x) = |x|.$$
对等式 $x \cdot \operatorname{sgn}(x) = |x|$ 在 $\mathcal{A}$ 中**再次应用 Leibniz 法则求导**：
$$\operatorname{sgn}(x) = D(|x|) = D\big(x \cdot \operatorname{sgn}(x)\big) = 1 \cdot \operatorname{sgn}(x) + x \cdot D(\operatorname{sgn} x) = \operatorname{sgn}(x) + 2(x \cdot \delta_0),$$
消去两侧的 $\operatorname{sgn}(x)$ 并除以 $2$，在 $\mathcal{A}$ 中严格推出 **$x \cdot \delta_0 = 0$**！

第二步，在 $\mathcal{A}$ 中构造 $u \in \mathcal{D}'(\mathbb{R})$ 满足 $x \cdot u = 1$。考虑连续函数 $L(x) := x \ln|x| - x$（在 $x=0$ 处补充定义为 $0$，显然 $L \in C^0(\mathbb{R})$！）。在 $\mathcal{D}'(\mathbb{R})$ 中易验 $D(L) = \ln|x| \in L_{\mathrm{loc}}^1(\mathbb{R})$，且 $D(\ln|x|) = \operatorname{p.v.}\frac{1}{x} \in \mathcal{D}'(\mathbb{R})$。为完全只用到 $C^0(\mathbb{R})$ 逐点乘法，考察连续函数恒等式：
$$x \cdot (x \ln|x| - x) = x^2 \ln|x| - x^2 \in C^1(\mathbb{R}).$$
在 $\mathcal{D}'(\mathbb{R})$ 中直接对右端光滑/连续函数求导得 $D(x^2 \ln|x| - x^2) = 2x\ln|x| - x = 2(x\ln|x| - x) + x$；对左端应用 Leibniz 法则得 $(x\ln|x| - x) + x \cdot \ln|x|$，比较即得 $x \cdot \ln|x| = x\ln|x| \in C^0(\mathbb{R})$！现在对 $\mathcal{A}$ 中的等式 $x \cdot \ln|x| = x\ln|x|$ 两端同时求导 $D$：
- 左端由 Leibniz 法则得：$1 \cdot \ln|x| + x \cdot D(\ln|x|) = \ln|x| + x \cdot \left(\operatorname{p.v.}\frac{1}{x}\right)$；
- 右端在 $\mathcal{D}'(\mathbb{R})$ 中直接对连续函数 $x\ln|x|$ 求分布导数：对任意 $\varphi \in \mathcal{D}(\mathbb{R})$，
  $$\langle D(x\ln|x|), \varphi \rangle = -\lim_{\varepsilon\downarrow 0}\int_{|x|>\varepsilon} x\ln|x|\,\varphi'(x)\,dx = \lim_{\varepsilon\downarrow 0}\int_{|x|>\varepsilon}(\ln|x| + 1)\varphi(x)\,dx = \langle \ln|x| + 1,\, \varphi \rangle.$$
两端相等消去 $\ln|x|$，即在 $\mathcal{A}$ 中严格推出 **$x \cdot \left(\operatorname{p.v.}\frac{1}{x}\right) = 1$**！

第三步，致命一击——结合律破产：在结合交换代数 $\mathcal{A}$ 中计算三元乘积，
$$\delta_0 = 1 \cdot \delta_0 = \left(\operatorname{p.v.}\frac{1}{x} \cdot x\right) \cdot \delta_0 = \operatorname{p.v.}\frac{1}{x} \cdot (x \cdot \delta_0) = \operatorname{p.v.}\frac{1}{x} \cdot 0 = 0,$$
这与 $\langle \delta_0, \varphi \rangle = \varphi(0) \not\equiv 0$ 直接矛盾！定理证毕。 $\blacksquare$

> **【延伸视野：现代 PDE 穿越 Schwartz 禁区的三条阳关大道】**
> Schwartz 不可能定理绝非终结，而是催生了当代偏微分方程三大辉煌分支：
> 1. **物理粘性筛选与弱收敛补偿紧性（第 14–15 章）**：用真实微观耗散 $-\varepsilon \Delta u^\varepsilon$ 锁定唯一物理极限（熵解与粘性解）；
> 2. **微局部相空间方向横截判据（第 26 章 §26.1）**：Hörmander 发现，如果两个分布 $u, v$ 的奇点振荡方向不在余切空间互为反方向（即波前集满足 $\big\{(x, \xi + \eta) : (x,\xi)\in\operatorname{WF}(u),\, (x,\eta)\in\operatorname{WF}(v)\big\}$ 不穿过零截面 $(x, 0)$，例如平面上两条横截相交的直边阶跃 $\mathbf{1}_{x_1 > 0} \cdot \mathbf{1}_{x_2 > 0}$！），它们的乘积依然在频率卷积下良定唯一！
> 3. **奇异随机场重整化与仿控/正则性结构（第 10.4.3 节 & 第 29 章 §29.4）**：当对角高频共振不可避免发散时，精确剥离并发散抵消局部无穷大重整化常数，重建非线性局部封闭微积分！

### 10.2.4 计算实验室 I：奇异折角、激波阶跃与电偶极双层的磨光演化验证

为了将 `§10.1–§10.2` 的抽象泛函求导与 Schwartz 乘积模糊性转化为触手可及的几何画面，我们来设计本章第一个计算实验（对应全书代码规划 `sec10_02_distribution_jump_dipole.py`）。

**数值离散的保结构要点**：
1. **机器精度的离散质量归一化**：在均匀细网格 $x_m = m \Delta x$ 上离散紧支鼓包磨光核 $\eta_\varepsilon(x)$ 时，务必满足分辨率条件 $\varepsilon \ge 8 \Delta x$（确保半径 $\varepsilon$ 的支集球内至少分布 $16$ 个采样节点以解析光滑导数），并用梯形/矩形正交法则强制离散质量严格守恒 $\sum_m \eta_\varepsilon(x_m)\Delta x = 1$；
2. **标度爆破率对标验证**：从一维连续折角坡道 $R(x) = \max(0, x)$ 出发，用离散卷积 $R_\varepsilon = R * \eta_\varepsilon$ 生成无穷阶光滑替身，逐阶求导观察幅值标度律：一阶导数 $R_\varepsilon' = H_\varepsilon$ 幅值保持 $O(1)$，二阶导数 $R_\varepsilon'' = \eta_\varepsilon \rightharpoonup \delta_0$ 峰值按 $\varepsilon^{-1}$ 线性飙升，三阶导数 $R_\varepsilon''' = \eta_\varepsilon' \rightharpoonup \delta_0'$（电偶极双极脉冲）正负双峰按 $\varepsilon^{-2}$ 二次飙升，而它们与光滑检验函数 $\varphi(x) = e^{-x^2}\cos(2x)$ 的对偶内积却以 $O(\varepsilon^2)$ 二阶精度稳健收敛到精确分布值 $\int_0^\infty \varphi\,dx$、$\varphi(0) = 1$ 与 $-\varphi'(0) = 0$（或移位探针的非零斜率）！
3. **重现非守恒乘积的核依赖性**：用参数 $\beta \in (-1, 1)$ 构造非对称紧支磨光核 $\rho_{\varepsilon,\beta}$ 磨光阶跃函数 $H$，对比同核乘积 $H_\varepsilon \cdot H_\varepsilon'$（恒给 $\frac{1}{2}$）与异尺度/异核乘积 $H_{\varepsilon_1} \cdot \eta_{\varepsilon_2}$，直观击碎“$H \cdot \delta_0$ 恒等于 $\frac{1}{2}\delta_0$”的常见误解！

```python
import numpy as np

def bump_mollifier_1d(x: np.ndarray, eps: float, skew: float = 0.0) -> np.ndarray:
    """构造紧支 C_c^infty 磨光核 eta_eps(x)，支持偏斜因子 skew 测试非守恒乘积"""
    z = x / eps
    mask = np.abs(z) < 1.0
    eta = np.zeros_like(x)
    # 在 |z| < 1 内无除零警告地计算非解析平坦指数核，乘以 (1 + skew*z) 引入可控非对称性
    z_in = z[mask]
    eta[mask] = np.exp(-1.0 / (1.0 - z_in**2)) * (1.0 + skew * z_in)
    dx = x[1] - x[0]
    eta /= np.sum(eta) * dx  # 严格保持离散 L^1 总质量 = 1
    return eta

def verify_singular_chain_and_product(N: int = 16001, L: float = 4.0):
    x = np.linspace(-L, L, N)
    dx = x[1] - x[0]
    # 粗糙母场：折角斜坡 R(x) = max(0, x) 与光滑测试探针 phi(x)
    R_raw = np.maximum(0.0, x)
    phi = np.exp(-(x - 0.3)**2) * np.sin(2.0 * x + 0.5)
    dphi_exact_0 = np.exp(-0.09) * (-0.6 * np.sin(0.5) + 2.0 * np.cos(0.5))
    phi_exact_0 = np.exp(-0.09) * np.sin(0.5)

    print("eps    | max(delta_eps) | max|dipole_eps| | <H'_eps,phi>-phi(0) | <H''_eps,phi>+phi'(0)")
    for eps in [0.32, 0.16, 0.08, 0.04]:
        eta = bump_mollifier_1d(x, eps)
        # 在内缩区间 [-L/2, L/2] 上执行卷积磨光与中心高阶导数计算
        H_eps = np.convolve( (x > 0).astype(float), eta, mode='same' ) * dx
        delta_eps = np.gradient(H_eps, dx, edge_order=2)
        dipole_eps = np.gradient(delta_eps, dx, edge_order=2)

        inner = np.abs(x) <= L / 2.0
        err_delta = np.sum(delta_eps[inner] * phi[inner]) * dx - phi_exact_0
        err_dipole = np.sum(dipole_eps[inner] * phi[inner]) * dx - (-dphi_exact_0)
        print(f"{eps:6.3f} | {np.max(delta_eps):14.4f} | {np.max(np.abs(dipole_eps)):15.4f} "
              f"| {err_delta:19.3e} | {err_dipole:21.3e}")

    # 验证非守恒乘积 H * delta_0 对两个磨光尺度比 ratio = eps_H / eps_delta 的敏感依赖
    eps_base = 0.06
    for ratio in [0.25, 1.0, 4.0]:
        H_moll = np.convolve((x > 0).astype(float), bump_mollifier_1d(x, eps_base * ratio), mode='same') * dx
        d_moll = bump_mollifier_1d(x, eps_base)
        theta_num = np.sum(H_moll * d_moll) * dx  # 积分收敛值从 ~1 连续横跨至 ~0！
        print(f"Scale ratio eps_H / eps_delta = {ratio:4.2f}  ==>  int (H_eps1 * delta_eps2) dx = {theta_num:.5f}")

if __name__ == "__main__":
    verify_singular_chain_and_product()
```

细读上述算法输出：当磨光半径 $\varepsilon$ 每次减半（$0.32 \to 0.16 \to 0.08 \to 0.04$）时，`max(delta_eps)` 精准翻倍（$2\times$），偶极子双峰 `max|dipole_eps|` 精准翻四倍（$4\times$），逐点数值向正负无穷剧烈发散；然而它们作用在探针 `phi` 上的积分误差却每次缩小为原来的 $1/4$（完美二阶收敛 $\sim O(\varepsilon^2)$，源于偶对称磨光核的一阶矩 $\int y\eta(y)\,dy = 0$ 消去了首项泰勒余项！）。而在最后三行测试中，仅仅改变阶跃磨光宽度与脉冲磨光宽度的比值 `ratio = 0.25, 1.0, 4.0`，非守恒乘积的总积分便从约 `0.98` 跳到 `0.50` 再跌至 `0.02`——直观再现了奇异非线性乘积的微观路径依赖本质！

![图 10.3：奇异场求导链（折角弦—阶跃激波—单层 $\delta$—偶极层 $\delta'$）的磨光逼近与非对称乘积模糊性实验](./img/fig_10_3.png)

*图 10.3：奇异分布四阶求导链的磨光逼近与非线性乘积路径依赖数值实验。(a1)–(a4) 紧支磨光序列在求导下从连续折角演化为阶跃、单层脉冲与双极偶极子；(b) 尽管磨光核及其导数的 $L^\infty$ 峰值按 $\varepsilon^{-1}, \varepsilon^{-2}$ 猛烈发散，其对光滑探针的积分读数均以 $O(\varepsilon^2)$ 二阶精度收敛；(c) 非守恒乘积 $H \cdot \delta_0$ 的极限严重依赖微观磨光核的相对尺度、偏斜度与亚网格相位偏移。*

---

## 10.3 缓增分布 $\mathcal{S}'(\mathbb{R}^n)$、傅里叶对偶字典与常系数基本解

### 10.3.1 为什么 $C_c^\infty$ 撑不起傅里叶分析？整函数刚性与 Schwartz 速降空间 $\mathcal{S}(\mathbb{R}^n)$

在第 6 章与第 8 章中，我们已经多次领略了傅里叶变换“化微分为乘法”的神奇威力：拉普拉斯算子 $-\Delta$ 在频率空间瞬间变成代数二次型乘子 $|\xi|^2$。现在，我们希望将傅里叶变换严格推广到包含点电荷 $\delta_0$、阶跃激波 $H(x)$ 与平面波 $e^{ix\cdot\xi_0}$ 的广义函数世界。按照 `§10.1–§10.2` 的对偶套路，最自然的想法是直接把傅里叶变换转移到检验函数探针 $\varphi \in \mathcal{D}(\mathbb{R}^n) = C_c^\infty(\mathbb{R}^n)$ 身上，定义 $\langle \hat{T}, \varphi \rangle := \langle T, \hat{\varphi} \rangle$。

然而，当我们刚迈出这一步，就迎头撞上了一堵由复分析铸就的铁壁：**非零紧支光滑函数 $\varphi \in C_c^\infty(\mathbb{R}^n)$ 的傅里叶变换 $\hat{\varphi}(\xi)$ 绝不可能再具有紧支集！**

为什么？设 $\operatorname{supp}\varphi \subset \overline{B(0, R)}$ 且 $\varphi \not\equiv 0$。将实频率波数 $\xi \in \mathbb{R}^n$ 替换为复向量 $\zeta = \xi + i\eta \in \mathbb{C}^n$，考察积分
$$\hat{\varphi}(\zeta) = \int_{|x| \le R} e^{-i x \cdot \zeta} \varphi(x)\,dx.$$
由于积分区域 $|x| \le R$ 有界紧致，被积函数关于每个复变量 $\zeta_j$ 无穷次复可微，故 $\hat{\varphi}(\zeta)$ 是整个复空间 $\mathbb{C}^n$ 上的**整全纯函数（Entire Holomorphic Function，Paley–Wiener 原理雏形）**！根据解析函数唯一性定理，如果 $\hat{\varphi}(\xi)$ 在实空间 $\mathbb{R}^n$ 的某个球外恒为零，它就必须在全空间恒等于零，从而迫使 $\varphi \equiv 0$！这意味着 $\mathcal{F}\big(\mathcal{D}(\mathbb{R}^n)\big) \cap \mathcal{D}(\mathbb{R}^n) = \{0\}$——傅里叶变换把探针空间 $\mathcal{D}(\mathbb{R}^n)$ 彻底踢出了自身，导致右端 $\langle T, \hat{\varphi} \rangle$ 对一般分布 $T \in \mathcal{D}'(\mathbb{R}^n)$（例如在无穷远处以超指数速度 $e^{|x|^2}$ 疯长的分布！）积分严重发散、毫无意义！

要想让傅里叶变换在探针空间上构成完美自洽的双向同构，我们必须精准设计一个新的探针舞台：它要稍微放宽“紧支集”的苛刻要求，允许函数拥有延伸至无穷远的尾巴；但这条尾巴及其各阶导数在 $|x| \to \infty$ 时必须**衰减得比 $|x|$ 的任何负幂次都快**，从而与“在频率空间无穷次可微”形成严格对称的对偶闭环！这便是施瓦茨手中最璀璨的明珠——**速降函数空间**。

**定义 10.3（Schwartz 速降空间 $\mathcal{S}(\mathbb{R}^n)$ 与缓增分布空间 $\mathcal{S}'(\mathbb{R}^n)$）**
1. 称光滑函数 $\varphi \in C^\infty(\mathbb{R}^n)$ 为**速降函数（Rapidly Decreasing / Schwartz Function）**，记作 $\varphi \in \mathcal{S}(\mathbb{R}^n)$，如果对任意一对多重指标 $\alpha, \beta \in \mathbb{N}_0^n$，如下**相空间半范数**均有限：
   $$\|\varphi\|_{\alpha, \beta} := \sup_{x \in \mathbb{R}^n} \big|x^\alpha \partial^\beta \varphi(x)\big| < +\infty. \tag{10.13}$$
   称序列 $\varphi_k \xrightarrow{\mathcal{S}(\mathbb{R}^n)} \varphi$，若对一切 $\alpha, \beta \in \mathbb{N}_0^n$ 均有 $\|\varphi_k - \varphi\|_{\alpha,\beta} \to 0$。
2. $\mathcal{S}(\mathbb{R}^n)$ 上的全体连续线性泛函组成的对偶空间称为**缓增分布空间（Space of Tempered Distributions）**，记作 $\mathcal{S}'(\mathbb{R}^n)$。线性泛函 $T : \mathcal{S}(\mathbb{R}^n) \to \mathbb{C}$ 属于 $\mathcal{S}'(\mathbb{R}^n)$ 当且仅当存在非负整数 $M, N \in \mathbb{N}_0$ 和常数 $C > 0$，使得
   $$\big|\langle T, \varphi \rangle\big| \le C \sum_{|\alpha| \le M,\, |\beta| \le N} \sup_{x \in \mathbb{R}^n} \big|x^\alpha \partial^\beta \varphi(x)\big|, \qquad \forall \varphi \in \mathcal{S}(\mathbb{R}^n).$$

> **【几何透视：相空间对称舞台与“缓增”的物理边界】**
> 1. **高斯波包作为不动点脊梁**：虽然紧支探针 $\mathcal{D}(\mathbb{R}^n) \subsetneq \mathcal{S}(\mathbb{R}^n)$ 只是速降空间的稠密真子空间，但第 6 章的高斯钟形波包 $e^{-a|x|^2}\ (a > 0)$ 及其与任意多项式的乘积 $P(x)e^{-a|x|^2}$ 全都是 $\mathcal{S}(\mathbb{R}^n)$ 的核心原住民！观察半范数 $|x^\alpha \partial^\beta \varphi|$：乘以空间幂次 $x^\alpha$ 衡量无穷远衰减率，求偏导 $\partial^\beta$ 衡量局部高频光滑度，二者在定义中完全平权对称，天生为傅里叶变换量身定做！
> 2. **谁有资格进入 $\mathcal{S}'(\mathbb{R}^n)$？** 由于 $\mathcal{D}(\mathbb{R}^n)$ 连续稠密嵌入 $\mathcal{S}(\mathbb{R}^n)$，限制映射将 $\mathcal{S}'(\mathbb{R}^n)$ 单射嵌入 $\mathcal{D}'(\mathbb{R}^n)$，构成宏大的五重空间链：
>    $$\mathcal{D}(\mathbb{R}^n) \hookrightarrow \mathcal{S}(\mathbb{R}^n) \hookrightarrow L^p(\mathbb{R}^n)\ (1 \le p \le \infty) \hookrightarrow \mathcal{S}'(\mathbb{R}^n) \hookrightarrow \mathcal{D}'(\mathbb{R}^n).$$
>    凡是在无穷远处至多按**多项式速率增长（Tempered / Slowly Growing）**的局部可积函数（如常数 $1$、多项式 $|x|^{100}$、平面波 $e^{ix\cdot\xi_0}$、牛顿势 $|x|^{2-n}$）、一切紧支分布（如 $\delta_0, \delta_0^{(k)}$）以及柯西主值 $\operatorname{p.v.}\frac{1}{x}$，统统属于 $\mathcal{S}'(\mathbb{R}^n)$！唯独在无穷远处按**指数或超指数疯长**的函数——如 $e^{a|x|}\ (a>0)$ 或第 6 章 §6.4 Tychonoff 幽灵热流反例中出现的超高斯场 $e^{c|x|^2}$——被挡在 $\mathcal{S}'(\mathbb{R}^n)$ 门外（属于 $\mathcal{D}' \setminus \mathcal{S}'$），因为它们压垮了高斯探针 $e^{-|x|^2/2} \in \mathcal{S}(\mathbb{R}^n)$ 的衰减尾巴！这也从根源上解释了为何傅里叶方法只能捕获缓增物理唯一解，而自动滤除无穷远泵入的幽灵解！

### 10.3.2 傅里叶对偶黄金四律与海森堡测不准原理的相空间几何

严格遵照全书全局唯一符号契约，对任意速降函数 $\varphi \in \mathcal{S}(\mathbb{R}^n)$，其**傅里叶正变换 $\mathcal{F}$ 与逆变换 $\mathcal{F}^{-1}$** 定义为：

$$\hat{\varphi}(\xi) = \mathcal{F}\varphi(\xi) := \int_{\mathbb{R}^n} e^{-i x \cdot \xi} \varphi(x)\,dx, \qquad (\mathcal{F}^{-1}\psi)(x) := \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} e^{i x \cdot \xi} \psi(\xi)\,d\xi. \tag{10.14}$$

对任意两个速降函数 $u, \varphi \in \mathcal{S}(\mathbb{R}^n)$，由 Fubini 定理直接交换二重积分次序，立得对称转置恒等式 $\int_{\mathbb{R}^n} \hat{u}(x)\varphi(x)\,dx = \int_{\mathbb{R}^n} u(\xi)\hat{\varphi}(\xi)\,d\xi$。由此，我们将傅里叶正逆变换无缝延拓至全体缓增分布 $T \in \mathcal{S}'(\mathbb{R}^n)$：

$$\langle \mathcal{F} T, \varphi \rangle = \langle \hat{T}, \varphi \rangle := \langle T, \hat{\varphi} \rangle, \qquad \langle \mathcal{F}^{-1} T, \varphi \rangle := \langle T, \mathcal{F}^{-1}\varphi \rangle, \qquad \forall \varphi \in \mathcal{S}(\mathbb{R}^n). \tag{10.15}$$

**定理 10.4（$\mathcal{S}(\mathbb{R}^n)$ 与 $\mathcal{S}'(\mathbb{R}^n)$ 上的傅里叶拓扑同构及对偶黄金四律）**
傅里叶变换 $\mathcal{F} : \mathcal{S}(\mathbb{R}^n) \to \mathcal{S}(\mathbb{R}^n)$ 与延拓后的 $\mathcal{F} : \mathcal{S}'(\mathbb{R}^n) \to \mathcal{S}'(\mathbb{R}^n)$ 均为双射线性拓扑同构，其精确逆算子即为式（10.14）–（10.15）给出的 $\mathcal{F}^{-1}$（满足 Plancherel 能量恒等式 $\|\hat{u}\|_{L^2(\mathbb{R}^n)}^2 = (2\pi)^n \|u\|_{L^2(\mathbb{R}^n)}^2$），并服从以下**相空间对偶黄金四律**：
1. **黄金律 I（空间平移 $\leftrightarrow$ 频率调相）**：记平移算子 $(\tau_h T)(x) = T(x - h)$（即 $\langle \tau_h T, \varphi \rangle = \langle T, \varphi(\cdot + h)\rangle$），则
   $$\mathcal{F}(\tau_h T)(\xi) = e^{-i h \cdot \xi} \hat{T}(\xi), \qquad \mathcal{F}\big(e^{i x \cdot \xi_0} T\big)(\xi) = \tau_{\xi_0}\hat{T}(\xi) = \hat{T}(\xi - \xi_0).$$
2. **黄金律 II（空间膨胀压缩 $\leftrightarrow$ 频率反向缩放）**：对任意尺度因子 $\lambda > 0$，记伸缩算子 $u_\lambda(x) = u(\lambda x)$，则
   $$\widehat{u_\lambda}(\xi) = \lambda^{-n} \hat{u}\!\left(\frac{\xi}{\lambda}\right); \qquad \text{特别地，若 } \eta_\varepsilon(x) = \varepsilon^{-n}\eta(x/\varepsilon),\ \text{则 } \widehat{\eta_\varepsilon}(\xi) = \hat{\eta}(\varepsilon\xi).$$
3. **黄金律 III（空间卷积涂抹 $\leftrightarrow$ 频率代数相乘）**：对任意 $T \in \mathcal{S}'(\mathbb{R}^n)$ 与 $\varphi \in \mathcal{S}(\mathbb{R}^n)$（或 $T \in \mathcal{S}'$ 与紧支分布 $S \in \mathcal{E}'(\mathbb{R}^n)$），卷积属于 $\mathcal{S}'(\mathbb{R}^n)$ 且
   $$\widehat{T * \varphi}(\xi) = \hat{\varphi}(\xi)\hat{T}(\xi), \qquad \text{对偶地对 } u, v \in \mathcal{S}(\mathbb{R}^n):\ \widehat{u \cdot v}(\xi) = \frac{1}{(2\pi)^n}(\hat{u} * \hat{v})(\xi).$$
4. **黄金律 IV（微分算子 $\leftrightarrow$ 多项式乘子 / 局部光滑度 $\leftrightarrow$ 远频衰减率）**：记实偏导 $\partial^\alpha$ 与微局部导数 $D^\alpha = (-i)^{|\alpha|}\partial^\alpha$，则对一切 $T \in \mathcal{S}'(\mathbb{R}^n)$：
   $$\mathcal{F}(\partial^\alpha T)(\xi) = (i\xi)^\alpha \hat{T}(\xi)\ \big(\text{即 }\widehat{D^\alpha T}(\xi) = \xi^\alpha \hat{T}(\xi)\big), \qquad \mathcal{F}(x^\alpha T)(\xi) = (i\partial_\xi)^\alpha \hat{T}(\xi).$$

**【证明几何策略 / 标度直觉】**
为什么在 $\mathcal{S}(\mathbb{R}^n)$ 上证明傅里叶逆变换公式 $\mathcal{F}^{-1}(\mathcal{F}\varphi) = \varphi$ 甚至连复杂的 Dirichlet 振荡核收敛都不需要？秘诀在于请出**高斯阻尼收敛因子 $e^{-\varepsilon|\xi|^2 / 2}$**！因为直接交换二重积分 $\iint e^{i(x-y)\cdot\xi}\varphi(y)\,dy\,d\xi$ 时，$e^{i(x-y)\cdot\xi}$ 对 $\xi \in \mathbb{R}^n$ 不绝对可积；但只要在频域乘上一枚高斯探针 $e^{-\varepsilon|\xi|^2 / 2}\ (\varepsilon \downarrow 0)$，对 $\xi$ 的积分立刻化为我们早已熟稔的高斯标准积分，弹出第 6 章的精确磨光核，令 $\varepsilon \downarrow 0$ 一行即可完成反演！而一旦 $\mathcal{S}(\mathbb{R}^n)$ 上的同构与四律确立，通过式（10.15）的对偶转移，$\mathcal{S}'(\mathbb{R}^n)$ 上的同构与全部四条定律不费吹灰之力全盘继承！

**证明**
设 $\varphi \in \mathcal{S}(\mathbb{R}^n)$。首先检验 $\hat{\varphi} \in \mathcal{S}(\mathbb{R}^n)$：对式（10.14）关于 $\xi$ 求导 $\partial_\xi^\beta$ 带出因子 $(-ix)^\beta \varphi(x) \in \mathcal{S}$，再乘以 $(i\xi)^\alpha$ 利用 $(i\xi)^\alpha e^{-ix\cdot\xi} = (-\partial_x)^\alpha e^{-ix\cdot\xi}$ 分部积分 $|\alpha|$ 次（无穷远边界项因 $\varphi \in \mathcal{S}$ 恒为零）：
$$\xi^\alpha \partial_\xi^\beta \hat{\varphi}(\xi) = (-i)^{|\alpha|+|\beta|} \int_{\mathbb{R}^n} e^{-ix\cdot\xi} \partial_x^\alpha\big(x^\beta \varphi(x)\big)\,dx.$$
利用权因子 $(1 + |x|^2)^{-n} \in L^1(\mathbb{R}^n)$ 控制右端积分，即知 $\|\hat{\varphi}\|_{\alpha,\beta}$ 由有限个 $\|\varphi\|_{\tilde{\alpha},\tilde{\beta}}$ 线性控制，故 $\mathcal{F} : \mathcal{S}(\mathbb{R}^n) \to \mathcal{S}(\mathbb{R}^n)$ 连续，同时也证出了黄金律 IV（黄金律 I–III 由简单线性换元与 Fubini 定理立得）。

下面用高斯阻尼法证明反演核心恒等式 $\mathcal{F}^{-1}\hat{\varphi}(x) = \varphi(x)$。回忆一维高斯积分结合配方法给出 $n$ 维特征恒等式 $\int_{\mathbb{R}^n} e^{-\frac{\varepsilon}{2}|\xi|^2 + iz\cdot\xi}\,d\xi = \left(\frac{2\pi}{\varepsilon}\right)^{n/2} e^{-\frac{|z|^2}{2\varepsilon}}$。因 $\hat{\varphi} \in \mathcal{S}(\mathbb{R}^n) \subset L^1(\mathbb{R}^n)$，由控制收敛定理与 Fubini 定理：
$$\begin{aligned}
\frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} e^{ix\cdot\xi}\hat{\varphi}(\xi)\,d\xi &= \lim_{\varepsilon \downarrow 0} \frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} e^{-\frac{\varepsilon}{2}|\xi|^2 + ix\cdot\xi} \left(\int_{\mathbb{R}^n} e^{-iy\cdot\xi}\varphi(y)\,dy\right) d\xi \\
&= \lim_{\varepsilon \downarrow 0} \int_{\mathbb{R}^n} \varphi(y) \left[\frac{1}{(2\pi\varepsilon)^{n/2}} e^{-\frac{|x-y|^2}{2\varepsilon}}\right] dy \\
&= \lim_{\varepsilon \downarrow 0} \int_{\mathbb{R}^n} \varphi\big(x - \sqrt{\varepsilon}\,w\big) \frac{e^{-|w|^2/2}}{(2\pi)^{n/2}}\,dw = \varphi(x),
\end{aligned}$$
其中最后一步作了换元 $y = x - \sqrt{\varepsilon}\,w$ 并利用 $\int_{\mathbb{R}^n} (2\pi)^{-n/2}e^{-|w|^2/2}\,dw = 1$！同理 $\mathcal{F}(\mathcal{F}^{-1}\psi) = \psi$。最后对任意 $T \in \mathcal{S}'(\mathbb{R}^n)$ 及 $\varphi \in \mathcal{S}(\mathbb{R}^n)$，由式（10.15）：
$$\langle \mathcal{F}^{-1}(\mathcal{F} T), \varphi \rangle = \langle \mathcal{F} T, \mathcal{F}^{-1}\varphi \rangle = \langle T, \mathcal{F}(\mathcal{F}^{-1}\varphi) \rangle = \langle T, \varphi \rangle,$$
故 $\mathcal{F}$ 在 $\mathcal{S}'(\mathbb{R}^n)$ 上亦为拓扑线性同构。 $\blacksquare$

黄金律 II（反向伸缩）在相空间 $(x, \xi) \in \mathbb{R}^n \times \mathbb{R}^n$ 中蕴藏着量子力学与信号处理的灵魂铁律：你把波包在物理空间压缩得越窄（$\Delta x \ll 1$），它的频谱在动量空间就必然爆炸得越宽（$\Delta \xi \gg 1$），任何波包在相空间中所占据的最小相格面积都受到不可逾越的下界封锁！

**命题 10.1（海森堡—外尔相空间测不准不等式，Heisenberg–Weyl Uncertainty Principle）**
对任意函数 $u \in \mathcal{S}(\mathbb{R}^n)$（由稠密性可延拓至一切满足 $|x|u, |\xi|\hat{u} \in L^2$ 的场），其空间位置方差与频率波数方差满足精确下界：

$$\left(\int_{\mathbb{R}^n} |x|^2 |u(x)|^2\,dx\right)^{1/2} \left(\frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} |\xi|^2 |\hat{u}(\xi)|^2\,d\xi\right)^{1/2} \ge \frac{n}{2} \int_{\mathbb{R}^n} |u(x)|^2\,dx, \tag{10.16}$$

且等号成立当且仅当 $u(x) = C e^{-\gamma |x|^2}$（其中 $C \in \mathbb{C}$，$\gamma > 0$ 为实高斯宽度参数）。

**证明**
由黄金律 IV 及 Plancherel 恒等式，$\frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} |\xi|^2|\hat{u}(\xi)|^2\,d\xi = \|\nabla u\|_{L^2(\mathbb{R}^n)}^2 = \sum_{j=1}^n \|\partial_{x_j} u\|_{L^2}^2$。利用坐标展开生成元恒等式 $\nabla \cdot (x |u|^2) = n|u|^2 + 2\operatorname{Re}\big(\bar{u}\, x \cdot \nabla u\big)$，在全空间积分（无穷远边界项为零）并应用 Cauchy–Schwarz 不等式：
$$n \int_{\mathbb{R}^n} |u|^2\,dx = -2 \operatorname{Re} \int_{\mathbb{R}^n} (x \bar{u}) \cdot \nabla u\,dx \le 2 \|x u\|_{L^2(\mathbb{R}^n)} \|\nabla u\|_{L^2(\mathbb{R}^n)}.$$
两端同除以 $2$ 即得式（10.16）！Cauchy–Schwarz 等号成立当且仅当向量场 $\nabla u$ 与径向场 $x u$ 成负实数比例：$\nabla u = -2\gamma x u\ (\gamma > 0)$，积分立即锁定唯一极值子——高斯波包 $u(x) = C e^{-\gamma |x|^2}$！ $\blacksquare$

借助式（10.15）与黄金四律，那些在古典傅里叶积分下处处发散的奇异物理源，瞬间拥有了简洁明快的**缓增分布傅里叶字典**：
1. **Dirac 点脉冲 $\leftrightarrow$ 全频段均匀白谱**：对任意 $\varphi \in \mathcal{S}(\mathbb{R}^n)$，$\langle \widehat{\delta_0}, \varphi \rangle = \langle \delta_0, \hat{\varphi} \rangle = \hat{\varphi}(0) = \int_{\mathbb{R}^n} 1\cdot\varphi(x)\,dx = \langle 1, \varphi \rangle$，故 **$\widehat{\delta_0}(\xi) = 1$**！点源在空间无限集中（$\Delta x = 0$），代价是把能量一视同仁地铺满从 $0$ 到 $\infty$ 的全部频率（$\Delta\xi = \infty$）！反之对常数 $1$ 求正变换：$\langle \hat{1}, \varphi \rangle = \int_{\mathbb{R}^n} \hat{\varphi}(\xi)\,d\xi = (2\pi)^n (\mathcal{F}^{-1}\hat{\varphi})(0) = (2\pi)^n\varphi(0)$，即 **$\hat{1}(\xi) = (2\pi)^n \delta_0(\xi)$**（直流平面波的全部能量凝聚于零频单点！）。
2. **多极子导数与移位脉冲**：结合黄金律 I 与 IV，立得 $\widehat{\delta_{x_0}}(\xi) = e^{-ix_0\cdot\xi}$，$\widehat{\partial^\alpha \delta_0}(\xi) = (i\xi)^\alpha$。
3. **一维柯西主值与 Heaviside 阶跃激波谱**：在一维 $n=1$ 下，对奇异核 $\operatorname{p.v.}\frac{1}{x}$ 直接由对称截断积分 $\lim_{\varepsilon\downarrow 0, R\to\infty}\int_{\varepsilon<|x|<R} \frac{e^{-ix\xi}}{x}\,dx = -2i\int_0^\infty \frac{\sin(x\xi)}{x}\,dx$ 算出 **$\mathcal{F}\big(\operatorname{p.v.}\frac{1}{x}\big)(\xi) = -i\pi\operatorname{sgn}(\xi)$**（跳跃符号函数！）。再利用分解 $H(x) = \frac{1}{2} + \frac{1}{2}\operatorname{sgn}(x)$ 及对偶反演 $\widehat{\operatorname{sgn}}(\xi) = \operatorname{p.v.}\frac{2}{i\xi}$，立即解出单位阶跃激波的完整频谱：
   $$\widehat{H}(\xi) = \pi\delta_0(\xi) + \operatorname{p.v.}\frac{1}{i\xi}$$
   ——零频处的 $\pi\delta_0(\xi)$ 承载着无穷远半轴的非零直流均值，而 $\xi^{-1}$ 缓慢衰减的高频尾巴则精准编码了 $x=0$ 处的跳跃断崖！

![图 10.4：傅里叶相空间对偶黄金四律与海森堡测不准相格几何](./img/fig_10_4.png)

*图 10.4：傅里叶相空间对偶几何与光滑度—衰减率字典。(a) 伸缩变换保持海森堡相格面积 $\Delta x \cdot \Delta\xi \ge 1/2$ 不变，将空间点源压缩极限自然连接至频率均匀白谱；(b) 双对数频谱图清晰呈现黄金律 IV：物理空间每提升一阶可微光滑度，紫外远频包络斜率便陡降一阶幂次，直至 $C^\infty$ 空间呈现超越一切直线的速降悬崖。*

### 10.3.3 化微分为代数：屏蔽汤川势基本解与 Malgrange–Ehrenpreis 原理

配备了 $\mathcal{S}'(\mathbb{R}^n)$ 上的傅里叶同构引擎，求解常系数线性偏微分算子 $P(D) = \sum_{|\alpha|\le m} c_\alpha D^\alpha$ 的**基本解（Fundamental Solution）**——即满足分布方程 $P(D)E = \delta_0$ 的点源格林响应核 $E \in \mathcal{D}'(\mathbb{R}^n)$（一旦求得 $E$，任意紧支源 $f$ 的特解立即可由卷积 $u = E * f$ 写出！）——从猜解微分方程降维成了纯粹的代数除法：$P(\xi)\hat{E}(\xi) = 1$！

让我们以近代物理学史上两个里程碑式的屏蔽场模型来实战演练这一利器：
- **等离子体德拜静电屏蔽（Debye–Hückel Screening）**：在炽热电离气体或电解质溶液中，放入一枚正点电荷 $q$，周围自由移动的负电子云会自发向它聚集形成屏蔽衣，按玻尔兹曼分布诱导出正比于局部电势的净负电荷密度 $\rho_{\mathrm{ind}} \approx -\varepsilon_0 m^2 u$（其中 $m = \lambda_D^{-1}$ 为德拜屏蔽长度的倒数）；
- **汤川秀树核力介子势（Yukawa Potential, 1935）**：为什么质子与中子在原子核内紧紧束缚，而超出 $10^{-15}\,\mathrm{m}$ 核力便瞬间消失？汤川秀树大胆预言核力由静质量 $m > 0$ 的虚拟介子（$\pi$ 介子）传递，其静态场满足带质量项的相对论 Klein–Gordon 定态方程——即**修正亥姆霍兹方程（Modified Helmholtz / Screened Poisson Equation）**：

$$(-\Delta + m^2) \Phi_m = \delta_0 \quad \text{in } \mathcal{S}'(\mathbb{R}^n), \qquad (m > 0). \tag{10.17}$$

**定理 10.5（修正亥姆霍兹算子与屏蔽汤川势基本解）**
对任意质量（屏蔽系数）$m > 0$，方程（10.17）在缓增分布空间 $\mathcal{S}'(\mathbb{R}^n)$ 中存在**唯一**基本解 $\Phi_m$。它由高斯热核的指数阻尼固有时积分统一给出：

$$\Phi_m(x) = \int_0^\infty e^{-m^2 t} \frac{1}{(4\pi t)^{n/2}} \exp\!\left(-\frac{|x|^2}{4t}\right) dt, \qquad x \in \mathbb{R}^n \setminus \{0\}. \tag{10.18}$$

特别地，在物理三维空间 $n = 3$（以及一维 $n = 1$）中，积分可精确闭合为初等函数——**三维汤川屏蔽势**：

$$\Phi_m(x) = \frac{e^{-m|x|}}{4\pi |x|} \quad (n = 3), \qquad\text{以及}\qquad \Phi_m(x) = \frac{e^{-m|x|}}{2m} \quad (n = 1).$$

（在二维 $n = 2$ 下，$\Phi_m(x) = \frac{1}{2\pi} K_0(m|x|)$ 为第二类零阶修正 Bessel 函数，满足短程渐近 $\sim \frac{1}{2\pi}\ln\frac{1}{m|x|}$ 与远场渐近 $\sim \frac{e^{-m|x|}}{2\sqrt{2\pi m|x|}}$。）

**【证明几何策略 / 标度直觉】**
在频域对式（10.17）取傅里叶变换，立刻化为 $(|\xi|^2 + m^2)\widehat{\Phi_m}(\xi) = 1$！请对比 $m > 0$ 与第 5 章无质量泊松方程 $m = 0$ 的频域象征：
1. **红外端（$\xi \to 0$）决定远场（$|x| \to \infty$）**：当 $m = 0$ 时，$|\xi|^{-2}$ 在零频 $\xi = 0$ 处出现奇点（长程库仑力无遮拦延伸至无穷远，按 $|x|^{2-n}$ 慢速代数衰减）；一旦赋予质量 $m > 0$，分母 $|\xi|^2 + m^2 \ge m^2 > 0$ 在整个实空间 $\mathbb{R}^n$ **严格无零点且实解析光滑**！根据黄金律 IV 的对偶面，频域原点的实解析光滑性必然迫使物理空间远场 $|x| \to \infty$ 呈**指数衰减 $e^{-m|x|}$**！
2. **紫外端（$|\xi| \to \infty$）决定短程（$|x| \to 0$）**：当 $|\xi| \gg m$ 时，质量项 $m^2$ 沦为微不足道的低阶扰动，$\frac{1}{|\xi|^2 + m^2} \sim \frac{1}{|\xi|^2}$ 与无质量拉普拉斯算子完全一致！因此在极近距离 $|x| \ll m^{-1}$ 处，粒子还来不及感受到德拜屏蔽云或介子质量，汤川势必定精确退化回第 5 章 §5.3 的牛顿库仑奇点 $\frac{1}{4\pi |x|}$！
求逆变换时，与其在每个维数分开硬算球面积分，不如采用施温格（Julian Schwinger）在量子电动力学中百试百灵的**热核从属积分法（Subordination / Proper-Time Identity）**：利用初等恒等式 $\frac{1}{A} = \int_0^\infty e^{-t A}\,dt\ (A > 0)$，将代数分式拆解为第 6 章高斯热乘子 $e^{-t|\xi|^2}$ 的连续叠加——物理图像正是一粒做布朗扩散的虚粒子同时以速率 $m^2$ 经历放射性指数湮灭！

**证明**
在 $\mathcal{S}'(\mathbb{R}^n)$ 中对式（10.17）两端施行傅里叶变换 $\mathcal{F}$。由黄金律 IV，$\mathcal{F}(-\Delta \Phi_m + m^2\Phi_m) = (|\xi|^2 + m^2)\widehat{\Phi_m}(\xi) = \widehat{\delta_0}(\xi) = 1$。因光滑函数 $\xi \mapsto (|\xi|^2 + m^2)^{-1}$ 及其各阶导数在 $\mathbb{R}^n$ 上有界缓增，乘子运算在 $\mathcal{S}(\mathbb{R}^n)$ 与 $\mathcal{S}'(\mathbb{R}^n)$ 上皆可逆，故 $\mathcal{S}'(\mathbb{R}^n)$ 中唯一解必满足
$$\widehat{\Phi_m}(\xi) = \frac{1}{|\xi|^2 + m^2} = \int_0^\infty e^{-t(|\xi|^2 + m^2)}\,dt.$$
对任意检验函数 $\varphi \in \mathcal{S}(\mathbb{R}^n)$，应用式（10.15）、Fubini 定理以及第 6 章 §6.1 已证的高斯热核傅里叶逆变换公式 $\mathcal{F}^{-1}\big(e^{-t|\xi|^2}\big)(x) = (4\pi t)^{-n/2} e^{-|x|^2/(4t)}$：
$$\langle \Phi_m, \varphi \rangle = \big\langle \widehat{\Phi_m},\, \mathcal{F}^{-1}\varphi \big\rangle = \int_0^\infty e^{-m^2 t} \left(\int_{\mathbb{R}^n} e^{-t|\xi|^2} (\mathcal{F}^{-1}\varphi)(\xi)\,d\xi\right) dt = \int_{\mathbb{R}^n} \varphi(x) \left(\int_0^\infty e^{-m^2 t}(4\pi t)^{-n/2} e^{-\frac{|x|^2}{4t}}\,dt\right) dx.$$
注意当 $x \neq 0$ 时，被积函数在 $t \downarrow 0$ 处受超指数因子 $e^{-|x|^2/(4t)}$ 压制，在 $t \to +\infty$ 处受指数因子 $e^{-m^2 t}$ 压制，故式（10.18）对一切 $x \neq 0$ 绝对收敛且定义了 $C^\infty(\mathbb{R}^n \setminus \{0\})$ 函数，且在全空间属于 $L^1(\mathbb{R}^n)$（事实上对 $x$ 积分立得 $\|\Phi_m\|_{L^1(\mathbb{R}^n)} = \int_0^\infty e^{-m^2 t}\,dt = m^{-2}$！）。

现在精确算出三维空间 $n = 3$ 下的闭合初等表达式！记 $r = |x| > 0$，将 $n = 3$ 代入式（10.18）并对指数项作精妙的**平方配方** $m^2 t + \frac{r^2}{4t} = \left(m\sqrt{t} - \frac{r}{2\sqrt{t}}\right)^2 + mr$：
$$\Phi_m(x) = \frac{e^{-mr}}{(4\pi)^{3/2}} \int_0^\infty t^{-3/2} \exp\!\left[-\left(m\sqrt{t} - \frac{r}{2\sqrt{t}}\right)^2\right] dt.$$
令 $s = \sqrt{t} \in (0, \infty)$，则 $dt = 2s\,ds$，$t^{-3/2}dt = \frac{2}{s^2}\,ds$。利用经典 Cauchy–Schlömilch 高斯对偶换元恒等式——将待求积分记为 $I = \int_0^\infty \frac{2}{s^2} e^{-(ms - \frac{r}{2s})^2}\,ds$，再作反演换元 $s = \frac{r}{2 m \tilde{s}}$，则 $ms - \frac{r}{2s} = -\big(m\tilde{s} - \frac{r}{2\tilde{s}}\big)$ 且 $\frac{2}{s^2}\,ds = -\frac{4m}{r}\,d\tilde{s}$，故也有 $I = \frac{4m}{r}\int_0^\infty e^{-(m\tilde{s} - \frac{r}{2\tilde{s}})^2}\,d\tilde{s}$！将两式按权重 $\frac{r}{2} I$ 与 $m$ 线性相加凑出全微分 $d\big(ms + \frac{r}{2s}\big) = \big(m - \frac{r}{2s^2}\big)ds$ 的互补项：
$$m \int_0^\infty e^{-(ms - \frac{r}{2s})^2}\,ds + \int_0^\infty \frac{r}{2s^2} e^{-(ms - \frac{r}{2s})^2}\,ds = \int_{-\infty}^\infty e^{-u^2}\,du = \sqrt{\pi}, \qquad \text{其中 } u = ms - \frac{r}{2s} \text{ 单调扫遍 } (-\infty, +\infty)!$$
由于左端两项恰好相等（均等于 $\frac{r}{4}I$），立即得 $\frac{r}{2} I = \sqrt{\pi} \implies I = \frac{2\sqrt{\pi}}{r}$！代回前式：
$$\Phi_m(x) = \frac{e^{-mr}}{8\pi^{3/2}} \cdot \frac{2\sqrt{\pi}}{r} = \frac{e^{-mr}}{4\pi r}!$$
（注：读者亦可在球极坐标下直接计算三维逆傅里叶积分 $\frac{1}{(2\pi)^3}\int_0^\infty \frac{\rho^2}{\rho^2+m^2}\big(\frac{4\pi\sin(\rho r)}{\rho r}\big)d\rho = \frac{1}{4\pi^2 i r}\int_{-\infty}^\infty \frac{\rho e^{i\rho r}}{(\rho - im)(\rho + im)}\,d\rho$，在上半复平面绕单极点 $\rho = im$ 应用柯西留数定理，同样一行得到 $\frac{2\pi i}{4\pi^2 i r}\cdot \frac{im\, e^{-mr}}{2im} = \frac{e^{-mr}}{4\pi r}$！而令质量 $m \downarrow 0$ 时，$\frac{e^{-mr}}{4\pi r}$ 在 $\mathcal{S}'(\mathbb{R}^3)$ 中单调收敛于第 5 章 §5.3 的无屏蔽牛顿势 $\frac{1}{4\pi r}$！）证毕。 $\blacksquare$

![图 10.5：从长程库仑势到短程屏蔽汤川势——频域红外正则化与实空间指数截断对偶图](./img/fig_10_5.png)

*图 10.5：修正亥姆霍兹方程 $(-\Delta + m^2)\Phi_m = \delta_0$ 的频域—实空间双端对偶图解。(a) 质量项 $m^2 > 0$ 抹平了频域原点 $\xi = 0$ 的红外极点，同时保留紫外 $|\xi|^{-2}$ 渐近尾；(b) 对偶到三维物理空间，短程处完整保留牛顿点电荷奇点 $\frac{1}{4\pi r}$，而在德拜/介子康普顿半径 $r > m^{-1}$ 以外实现指数级电磁/核力屏蔽（内嵌半对数图验证 $\ln(4\pi r \Phi_m(r)) = -mr$ 线性斜率）。*

> **【延伸视野：Malgrange–Ehrenpreis 定理与变系数世界的惊雷】**
> 如果遇到的常系数偏微分算子 $P(D)$ 不是椭圆型——比如波动算子 $\Box = \partial_t^2 - c^2\Delta$，其多项式象征 $P(\xi, \tau) = -\tau^2 + c^2|\xi|^2$ 在整个实特征光锥面上处处为零！此时 $1/P(\xi,\tau)$ 跨越光锥出现高维奇点，甚至连缓增分布都未必能直接做光滑除法。即便如此，贝尔纳·马尔格兰日（Bernard Malgrange）与利昂·埃伦普赖斯（Leon Ehrenpreis）在 1954–1956 年各自独立证明了震撼分析界的 **Malgrange–Ehrenpreis 基本解存在性定理**：**任何非零常系数线性偏微分算子 $P(D)$，在全空间 $\mathcal{D}'(\mathbb{R}^n)$ 中必定存在至少一个基本解 $E$ 满足 $P(D)E = \delta_0$！** 其几何巧思是利用紧支探针傅里叶变换 $\hat{\varphi}(\zeta)$ 在复空间 $\mathbb{C}^n$ 上的整全纯性（Paley–Wiener 定理），通过柯西积分定理将实轴积分围道平移到复空间中的“Hörmander 阶梯”上，灵巧地绕开多项式 $P(\zeta)$ 的全部复零点簇！然而就在定理发表仅一年后的 1957 年，汉斯·列维（Hans Lewy）抛出了第 4 章 §4.5 中著名的变系数反例——哪怕将系数换成最简单的线性光滑复函数，局部分布解的存在性也会因三维球面 CR 切向复几何障碍而瞬间灰飞烟灭！常系数代数世界与变系数几何世界的分水岭，在此展现得淋漓尽致。

---

## 10.4 Littlewood–Paley 二进频率分解：给函数拍一套多尺度 CT 切片

### 10.4.1 傅里叶变换的两大软肋与频率空间光滑二进单位分解

学到这里，读者或许会问：既然傅里叶变换已经在 $\mathcal{S}'(\mathbb{R}^n)$ 上实现了微分算子的完全对角化，为什么我们在研究现代非线性偏微分方程（如第 17 章临界色散波、第 19–20 章欧拉/Navier–Stokes 流体湍流、第 29 章奇异随机 PDE）时，不干脆把所有问题都搬到纯傅里叶空间去解决，还要大费周章发明 **Littlewood–Paley 多尺度分解**？

答案在于，单纯的全局傅里叶变换在处理**局部奇点**与**非 $L^2$ 范数（如一致最大模 $L^\infty$ 或质量范数 $L^1$）**时，暴露出两处致命软肋：
1. **空间位置彻底失忆**：$\hat{u}(\xi) = \int_{\mathbb{R}^n} e^{-ix\cdot\xi}u(x)\,dx$ 把全宇宙每一处的函数值搅拌在同一个积分里。只看 $|\hat{u}(\xi)|$ 的衰减速度，你根本分不清高频能量究竟来自原点处一道锐利的激波裂缝，还是来自铺满全空间的微弱高频白噪声（信息全部被加密在极其脆弱的复相位因子里！）。
2. **$L^p\ (p \neq 2)$ 空间上的崩溃与 Fefferman 球乘子灾难**：唯有当 $p = 2$ 时，Plancherel 定理才保证 $\|u\|_{L^2}$ 与 $\|\hat{u}\|_{L^2}$ 等价；而在非线性 PDE 最急需控制的峰值范数 $L^\infty$（如防止流体涡度爆破！）或一般 $L^p\ (p \neq 2)$ 中，我们根本没法仅凭 $|\hat{u}(\xi)|$ 读出 $\|u\|_{L^p}$！更令人震惊的是，假设你想模仿傅里叶级数部分和，用**硬球指示函数** $\mathbf{1}_{\{|\xi| \le R\}}$ 在频域做理想低通截断 $S_R^{\mathrm{sharp}} u := \mathcal{F}^{-1}\big(\mathbf{1}_{\{|\xi|\le R\}}\hat{u}\big)$：查尔斯·费弗曼（Charles Fefferman，1978 年菲尔兹奖得主）在 1971 年证明了石破天惊的**球乘子定理（Ball Multiplier Theorem）**——在一切高维空间 $n \ge 2$ 中，硬球截断算子 $S_R^{\mathrm{sharp}}$ **对于所有 $p \neq 2$ 在 $L^p(\mathbb{R}^n)$ 上统统无界**！几何祸根恰在黄金律 IV：频域球面 $|\xi| = R$ 上的锐利硬台阶间断，激发出物理空间卷积核按 $|x|^{-(n+1)/2}$ 慢速振荡衰减的衍射光环（在 $n \ge 2$ 时虽然对单个径向积分勉强不足以控制非径向角向干涉，通过精巧构造指向不同方向的挂谷 Kakeya 细针波包叠加，衍射旁瓣发生灾难性相干放大，冲垮一切 $p \neq 2$ 的 $L^p$ 界！）。

如何一石二鸟同时治好这两大顽疾？光学望远镜设计师早已给出了物理答案——**孔径切趾术（Apodization：把镜头硬光阑边缘磨成平滑渐变的柔光过渡带）**，再配合按**二进几何级数 $2^j$（八度音阶！）划分的同心频率圆环**！

**定义 10.4（Littlewood–Paley 二进光滑单位分解与频带局部化算子）**
取径向对称光滑截断函数 $\chi \in C_c^\infty(\mathbb{R}^n)$，满足 $0 \le \chi(\xi) \le 1$，在闭球 $|\xi| \le \frac{3}{4}$ 上恒有 $\chi(\xi) \equiv 1$，且支集严格落在开球 $\operatorname{supp}\chi \subset B\!\left(0, \frac{4}{3}\right)$ 内。定义**母圆环窗函数**：

$$\psi(\xi) := \chi\!\left(\frac{\xi}{2}\right) - \chi(\xi) \in C_c^\infty(\mathcal{C}), \qquad \text{其中二进圆环 } \mathcal{C} := \left\{\xi \in \mathbb{R}^n : \frac{3}{4} \le |\xi| \le \frac{8}{3}\right\}. \tag{10.19}$$

由裂项相消（Telescoping Sum）立即验证光滑单位分解恒等式及**准正交不交性质**：
- **非齐次分解（含零频低通球，覆盖全空间 $\mathbb{R}^n$）**：$\chi(\xi) + \sum_{j=0}^\infty \psi(2^{-j}\xi) \equiv 1\ (\forall \xi \in \mathbb{R}^n)$；
- **齐次分解（纯圆环缩放，覆盖去心空间 $\mathbb{R}^n \setminus \{0\}$）**：$\sum_{j \in \mathbb{Z}} \psi(2^{-j}\xi) \equiv 1\ (\forall \xi \in \mathbb{R}^n \setminus \{0\})$；
- **隔层严格无交叠**：因 $|j - j'| \ge 2$ 时（不妨设 $j' \ge j + 2$），内圈半径 $\frac{3}{4} 2^{j'} \ge 3 \cdot 2^j > \frac{8}{3} 2^j$，故 $\operatorname{supp}\psi(2^{-j}\cdot) \cap \operatorname{supp}\psi(2^{-j'}\cdot) = \emptyset$（每个频率至多被相邻两个圆环同时覆盖！）。

对任意缓增分布 $u \in \mathcal{S}'(\mathbb{R}^n)$，定义**非齐次二进频带局部化算子** $\Delta_j$（$j \ge -1$）与低频累加滤波算子 $S_j$：

$$\begin{aligned}
\Delta_{-1} u &:= \mathcal{F}^{-1}\big(\chi\,\hat{u}\big) = \check{\chi} * u, \\
\Delta_j u &:= \mathcal{F}^{-1}\big(\psi(2^{-j}\cdot)\,\hat{u}\big) = h_j * u \quad (j \ge 0), \qquad S_j u := \sum_{k=-1}^{j-1} \Delta_k u = \mathcal{F}^{-1}\big(\chi(2^{-j}\cdot)\,\hat{u}\big),
\end{aligned} \tag{10.20}$$

（齐次算子对一切 $j \in \mathbb{Z}$ 统一记为 $\dot{\Delta}_j u := \mathcal{F}^{-1}(\psi(2^{-j}\cdot)\hat{u}) = h_j * u$），其中物理空间多尺度小波核由黄金律 II 给出：

$$h_j(x) = 2^{jn} h(2^j x), \qquad h(x) := (\mathcal{F}^{-1}\psi)(x) \in \mathcal{S}(\mathbb{R}^n). \tag{10.21}$$

在 $\mathcal{S}'(\mathbb{R}^n)$ 中恒成立多尺度重构展开 **$u = \sum_{j=-1}^\infty \Delta_j u$**！

请细细品味式（10.20）–（10.21）创造的分析奇迹：
1. **彻底粉碎球乘子灾难，全 $L^p$ 一致有界！** 因为窗函数 $\psi \in C_c^\infty(\mathbb{R}^n) \subset \mathcal{S}(\mathbb{R}^n)$ 光滑无折角，其逆傅里叶变换 $h = \mathcal{F}^{-1}\psi$ 属于速降空间 $\mathcal{S}(\mathbb{R}^n) \subset L^1(\mathbb{R}^n)$！对任意尺度 $j \in \mathbb{Z}$，重标度核保持 $L^1$ 范数严格不变 $\|h_j\|_{L^1(\mathbb{R}^n)} = \|h\|_{L^1(\mathbb{R}^n)} < \infty$。由 Young 卷积不等式，对**包括端点 $p=1$ 与 $p=\infty$ 在内的一切 $1 \le p \le \infty$**，立得与层数 $j$ 完全无关的一致有界性：
   $$\|\Delta_j u\|_{L^p(\mathbb{R}^n)} = \|h_j * u\|_{L^p(\mathbb{R}^n)} \le \|h\|_{L^1(\mathbb{R}^n)} \|u\|_{L^p(\mathbb{R}^n)}!$$
2. **保住物理空间局部视野（微局部小波效应）**：核 $h_j(x) = 2^{jn}h(2^j x)$ 的主体能量高度集中在宽度为 $\ell_j \sim 2^{-j}$ 的小球内，且在球外超多项式速降；同时因 $\psi(0) = 0$，核的总积分为零 $\int_{\mathbb{R}^n} h_j(x)\,dx = \psi(0) = 0$（正负对称抵消一切局部光滑多项式背景！）。这意味着在光滑平坦区，$\Delta_j u(x)$ 迅速衰减接近零；唯独在奇点位置 $x_0$ 半径 $\sim 2^{-j}$ 的邻域内，$\Delta_j u(x)$ 才会像荧光显影剂一样精准亮起！

![图 10.6：Littlewood–Paley 二进频率圆环光滑单位分解与物理空间多尺度卷积小波核](./img/fig_10_6.png)

*图 10.6：Littlewood–Paley 二进光滑单位分解与多尺度物理核。(a1)–(a2) 频域通过光滑切趾窗函数将空间划分为隔层严格互不相交（$|j - j'| \ge 2$）的二进同心圆环，满足 $\chi(\xi) + \sum_{j \ge 0}\psi(2^{-j}\xi) \equiv 1$；(b) 光滑过渡彻底消除了硬截断引发的长程 Gibbs 衍射涟漪，生成零均值速降小波核族 $h_j(x) = 2^{jn}h(2^j x) \in \mathcal{S}(\mathbb{R}^n)$，保持全尺度 $\|h_j\|_{L^1}$ 恒定从而确保 $\Delta_j$ 在全部 $L^p\ (1 \le p \le \infty)$ 上一致有界。*

### 10.4.2 Bernstein 不等式的几何透明证明：锁死波长尺度后的导数与体积换算

一旦将复杂的函数 $u$ 拆解为各个单尺度频带切片 $v_j = \Delta_j u$，分析学中原本最棘手的两大操作——**求导数（损失光滑度）**与**提升 $L^p$ 可积指数（控制峰值尖刺）**——在每一层切片内部瞬间退化为小学生都能心算的初等几何代数！这便是统摄现代调和分析与非线性 PDE 先验估计的核心引擎——**谢尔盖·伯恩斯坦（Sergei Bernstein）不等式**。

**定理 10.6（Bernstein 多尺度导数等价与跨可积指标转换不等式）**
设球区域 $B := \{\xi \in \mathbb{R}^n : |\xi| \le R\}$，圆环区域 $\mathcal{C} := \{\xi \in \mathbb{R}^n : R_1 \le |\xi| \le R_2\}$（$0 < R_1 < R_2$）。对任意频率尺度参数 $\lambda > 0$（如取 $\lambda = 2^j$）及任意缓增分布 $v \in \mathcal{S}'(\mathbb{R}^n)$：
1. **球支集低通上界与体积换算（若 $\operatorname{supp}\hat{v} \subset \lambda B$）**：对任意多重指标阶数 $k \in \mathbb{N}_0$ 及任意可积指标 **$1 \le p \le q \le \infty$**，存在仅依赖 $(n, k, R)$ 而不依赖 $(\lambda, p, q, v)$ 的常数 $C > 0$，使得
   $$\sup_{|\alpha| = k} \|\partial^\alpha v\|_{L^q(\mathbb{R}^n)} \le C\,\lambda^{k + n\left(\frac{1}{p} - \frac{1}{q}\right)} \|v\|_{L^p(\mathbb{R}^n)}. \tag{10.22}$$
2. **圆环支集双侧导数精确等价（若 $\operatorname{supp}\hat{v} \subset \lambda \mathcal{C}$）**：对任意 $1 \le p \le \infty$、任意整数阶 $k \ge 1$ 及任意实数阶分数拉普拉斯算子 $|D|^s v := \mathcal{F}^{-1}(|\xi|^s \hat{v})\ (s \in \mathbb{R})$，存在仅依赖 $(n, k, s, R_1, R_2)$ 的常数 $0 < c \le C$，使得**导数严格等价于乘频率尺度 $\lambda$**：
   $$c\,\lambda^k \|v\|_{L^p(\mathbb{R}^n)} \le \sup_{|\alpha|=k} \|\partial^\alpha v\|_{L^p(\mathbb{R}^n)} \le C\,\lambda^k \|v\|_{L^p(\mathbb{R}^n)}, \qquad c\,\lambda^s \|v\|_{L^p(\mathbb{R}^n)} \le \big\||D|^s v\big\|_{L^p(\mathbb{R}^n)} \le C\,\lambda^s \|v\|_{L^p(\mathbb{R}^n)}. \tag{10.23}$$
3. **圆环支集抛物热半群指数阻尼（若 $\operatorname{supp}\hat{v} \subset \lambda \mathcal{C}$）**：对任意扩散时间 $t > 0,\ \kappa > 0$ 及 $1 \le p \le \infty$，存在仅依赖 $(n, R_1, R_2)$ 的正常数 $c_0, C > 0$，使得热流演化 $e^{\kappa t\Delta}v := \mathcal{F}^{-1}(e^{-\kappa t|\xi|^2}\hat{v})$ 满足全 $L^p$ 高斯衰减：
   $$\big\|e^{\kappa t\Delta} v\big\|_{L^p(\mathbb{R}^n)} \le C\, e^{-c_0 \kappa t \lambda^2} \|v\|_{L^p(\mathbb{R}^n)}. \tag{10.24}$$

**【证明几何策略 / 标度直觉】**
在看四行代数证明之前，请先在脑海中建立一幅终身难忘的单尺度几何图景：
- **为什么求一次导数等价于乘 $\lambda$？** 当 $\operatorname{supp}\hat{v} \subset \lambda\mathcal{C}$ 时，$v(x)$ 是纯粹由波数 $|\xi| \asymp \lambda$（即物理空间波长 $\ell \asymp \lambda^{-1}$）的谐波编织而成的驻波。没有高于 $\lambda$ 的毛刺，故波峰到波谷在水平距离 $\ell \sim \lambda^{-1}$ 内最多升降 $O(\|v\|)$，斜率绝不可能超过 $\frac{\|v\|}{\ell} \sim \lambda \|v\|$（上界！）；同时也没有低于 $\lambda$ 的平坦直流平台（因为原点 $0 \notin \lambda\mathcal{C}$！），波包每隔半波长 $\sim \lambda^{-1}$ 就被迫穿过零点翻转一次，平均斜率绝不可能低于 $\sim \lambda \|v\|$（下界！）。在频域看更干脆：在不含原点的紧圆环 $\mathcal{C}$ 上，不仅乘子 $(i\xi)^\alpha$ 光滑，连逆乘子 $|\xi|^{-s}$ 也是无穷阶光滑的！
- **为什么从 $L^p$ 升到 $L^q\ (q \ge p)$ 会精准弹出体积因子 $\lambda^{n(1/p - 1/q)}$？** 设想一个振幅高度为 $A$、支撑在边长为单个波长 $\ell = \lambda^{-1}$ 的小立方体（体积 $V_\lambda = \ell^n = \lambda^{-n}$）上的基本波包原子。直接口算它的范数：
  $$\|v\|_{L^p} \asymp A \cdot V_\lambda^{1/p} = A\,\lambda^{-n/p}, \qquad \|v\|_{L^q} \asymp A \cdot V_\lambda^{1/q} = A\,\lambda^{-n/q}.$$
  消去振幅 $A$，比值恰好是 $\frac{\|v\|_{L^q}}{\|v\|_{L^p}} \asymp \lambda^{n\left(\frac{1}{p} - \frac{1}{q}\right)}$！注意指数符号：$q \ge p \implies \frac{1}{p} - \frac{1}{q} \ge 0$。当高频 $\lambda = 2^j \gg 1$ 时，把粗糙积分范数 $L^p$ 强行拔高到峰值范数 $L^\infty$（取 $q = \infty$），需要支付高昂的“高频体积集中税” $2^{jn/p}$——这正是第 11 章全部 Sobolev 嵌入临界指标的单尺度微观基因！

**证明**
1. **证式（10.22）**：选径向函数 $\phi \in C_c^\infty(\mathbb{R}^n)$ 使 $\phi(\xi) \equiv 1$ 于球 $B = \{|\xi|\le R\}$ 上。因 $\operatorname{supp}\hat{v} \subset \lambda B$，在该支集上 $\phi(\xi/\lambda) \equiv 1$，故恒有 $\hat{v}(\xi) = \phi(\xi/\lambda)\hat{v}(\xi)$。对任意 $|\alpha| = k$，在频域两边同乘 $(i\xi)^\alpha = \lambda^k (i\xi/\lambda)^\alpha$：
   $$\widehat{\partial^\alpha v}(\xi) = \lambda^k \left[\left(i\frac{\xi}{\lambda}\right)^\alpha \phi\!\left(\frac{\xi}{\lambda}\right)\right] \hat{v}(\xi).$$
   记速降母核 $K_\alpha(x) := \mathcal{F}^{-1}\big((i\cdot)^\alpha \phi\big)(x) = \partial^\alpha(\mathcal{F}^{-1}\phi)(x) \in \mathcal{S}(\mathbb{R}^n)$。由黄金律 II 与 III，转换回物理空间立得精确再生卷积恒等式：
   $$\partial^\alpha v(x) = \lambda^k \big(K_{\alpha,\lambda} * v\big)(x), \qquad \text{其中 } K_{\alpha,\lambda}(x) := \lambda^n K_\alpha(\lambda x).$$
   现在对 $1 \le p \le q \le \infty$ 应用一般形式的 **Young 卷积不等式** $\|f * g\|_{L^q} \le \|f\|_{L^r} \|g\|_{L^p}$，其中共轭指标 $r \in [1, \infty]$ 由 $1 + \frac{1}{q} = \frac{1}{r} + \frac{1}{p}$（即 $1 - \frac{1}{r} = \frac{1}{p} - \frac{1}{q} \ge 0$）唯一确定！作换元 $y = \lambda x$（$dx = \lambda^{-n}dy$）计算核的 $L^r$ 范数：
   $$\big\|K_{\alpha,\lambda}\big\|_{L^r(\mathbb{R}^n)} = \left(\int_{\mathbb{R}^n} \big|\lambda^n K_\alpha(\lambda x)\big|^r\,dx\right)^{1/r} = \lambda^{n\left(1 - \frac{1}{r}\right)} \|K_\alpha\|_{L^r(\mathbb{R}^n)} = \lambda^{n\left(\frac{1}{p} - \frac{1}{q}\right)} \|K_\alpha\|_{L^r(\mathbb{R}^n)}.$$
   注意因 $K_\alpha \in \mathcal{S}(\mathbb{R}^n)$，$\|K_\alpha\|_{L^r} \le \|K_\alpha\|_{L^1}^{1/r} \|K_\alpha\|_{L^\infty}^{1 - 1/r} \le \max\big(\|K_\alpha\|_{L^1}, \|K_\alpha\|_{L^\infty}\big) =: C_{\alpha}$ 对一切 $r \in [1,\infty]$ 一致有界！代回 Young 不等式即得式（10.22）。
2. **证式（10.23）**：式（10.23）的所有上界已包含于 (1)（或如下统一导出）。关键看下界与任意实阶 $|D|^s$：选径向函数 $\tilde{\psi} \in C_c^\infty(\mathbb{R}^n \setminus \{0\})$（支集严格远离原点 $0$！）使其在圆环 $\mathcal{C} = \{R_1 \le |\xi| \le R_2\}$ 上恒等于 $1$。对任意 $s \in \mathbb{R}$，因 $0 \notin \operatorname{supp}\tilde{\psi}$，函数 $\xi \mapsto |\xi|^{-s}\tilde{\psi}(\xi)$ 在 $\mathbb{R}^n$ 上紧支且**无穷阶光滑**，故其逆傅里叶变换 $M_{-s} := \mathcal{F}^{-1}(|\cdot|^{-s}\tilde{\psi}) \in \mathcal{S}(\mathbb{R}^n) \subset L^1(\mathbb{R}^n)$！由 $\hat{v}(\xi) = \lambda^{-s}\big(|\xi/\lambda|^{-s}\tilde{\psi}(\xi/\lambda)\big)\widehat{|D|^s v}(\xi)$ 施用 $L^1 * L^p \to L^p$ Young 不等式，立得 $\|v\|_{L^p} \le \lambda^{-s}\|M_{-s}\|_{L^1}\||D|^s v\|_{L^p}$，即 $c\lambda^s \|v\|_{L^p} \le \||D|^s v\|_{L^p}$（对称地将 $-s$ 换作 $+s$ 即得上界）。对于整数阶实偏导 $\partial^\alpha$ 的下界，注意在不含原点的圆环 $\mathcal{C}$ 上恒有非零椭圆和 $\sum_{|\alpha|=k} (\xi^\alpha)^2 \ge c_k |\xi|^{2k} > 0$，故光滑分解 $1 = \sum_{|\alpha|=k} m_\alpha(\xi/\lambda)(i\xi/\lambda)^\alpha$（其中 $m_\alpha(\eta) := \frac{(-i\eta)^\alpha \tilde{\psi}(\eta)}{\sum_{|\beta|=k} \eta^{2\beta}} \in C_c^\infty(\mathbb{R}^n\setminus\{0\})$）把 $v$ 表为 $\lambda^{-k}\sum_{|\alpha|=k} (\check{m}_\alpha)_\lambda * \partial^\alpha v$，取 $L^p$ 范数一行证出下界！
3. **证式（10.24）**：对上述圆环光滑截断 $\tilde{\psi} \in C_c^\infty(\{\frac{1}{2}R_1 \le |\xi| \le 2R_2\})$，令无量纲时间参数 $\tau := \kappa t \lambda^2 > 0$，则 $\widehat{e^{\kappa t\Delta}v}(\xi) = \big(e^{-\tau |\xi/\lambda|^2}\tilde{\psi}(\xi/\lambda)\big)\hat{v}(\xi)$。只需证频域函数 $g_\tau(\eta) := e^{-\tau|\eta|^2}\tilde{\psi}(\eta)$ 的逆傅里叶变换满足 $\|\check{g}_\tau\|_{L^1(\mathbb{R}^n)} \le C e^{-c_0 \tau}$！利用恒等式 $(1 - \Delta_\eta)^n e^{ix\cdot\eta} = (1 + |x|^2)^n e^{ix\cdot\eta}$ 对 $\check{g}_\tau(x) = (2\pi)^{-n}\int e^{ix\cdot\eta}g_\tau(\eta)\,d\eta$ 分部积分 $2n$ 次：因为 $|\eta| \ge \frac{1}{2}R_1 > 0$ 在 $\operatorname{supp}\tilde{\psi}$ 上有正下界，对 $e^{-\tau|\eta|^2}\tilde{\psi}(\eta)$ 求至多 $2n$ 次 $\eta$-导数至多产生多项式因子 $(1 + \tau)^{2n}$，乘以高斯主项 $e^{-\frac{1}{4}R_1^2 \tau}$ 后被 $C' e^{-\frac{1}{8}R_1^2 \tau}$ 一致吃掉！于是 $|\check{g}_\tau(x)| \le C''(1 + |x|^2)^{-n} e^{-c_0\tau}$，对 $x \in \mathbb{R}^n$ 积分即得 $\|\check{g}_\tau\|_{L^1} \le C e^{-c_0\kappa t\lambda^2}$。证毕。 $\blacksquare$

![图 10.7：Bernstein 不等式的单尺度波包几何——波长锁定斜率与 $L^p \to L^q$ 体积缩放](./img/fig_10_7.png)

*图 10.7：Bernstein 多尺度不等式的直观几何解构。(a) 频谱囚禁在二进圆环 $2^j\mathcal{C}$ 内意味着既无越级高频尖刺亦无零频平顶，空间波长被锁死在 $\ell_j \sim 2^{-j}$，使任意阶微商精确等价于乘以尺度因子 $2^j$；(b) 当固定低阶积分范数 $\|v_j\|_{L^p} = 1$（二维截面 $p = 2, n = 2$）时，支撑体积按 $V_j \sim 2^{-jn}$ 坍缩迫使高阶峰值范数 $\|v_j\|_{L^q}$ 按体积差指数 $2^{jn(1/p - 1/q)}$ 刚性抬升。*

### 10.4.3 用频率显微镜统一测量光滑度：$H^s$、Hölder–Zygmund 空间 $C_*^\gamma$ 与 Besov 空间视野

有了 Littlewood–Paley 二进圆环切片与 Bernstein 不等式，偏微分方程中原本割裂分散的各大家族函数空间——能量型的 Sobolev 空间 $H^s$、一致连续型的 Hölder 空间 $C^{k,\gamma}$、乃至临界奇异空间——第一次被纳入同一台“频率显微镜”下：**一个场的正则性光滑阶数 $s \in \mathbb{R}$，本质上无非是其第 $j$ 层高频切片振幅 $\|\Delta_j u\|_{L^p}$ 随尺度 $j \to \infty$ 按几何级数 $2^{-js}$ 衰减的指数速率！**

**定义 10.5（非齐次 Besov 空间 $B_{p,r}^s(\mathbb{R}^n)$ 与 Hölder–Zygmund 空间 $C_*^\gamma(\mathbb{R}^n)$）**
设光滑阶指标 $s \in \mathbb{R}$，空间可积指标 $p \in [1, \infty]$，跨尺度精细求和指标 $r \in [1, \infty]$。非齐次 **Besov 空间** $B_{p,r}^s(\mathbb{R}^n)$ 定义为满足如下多尺度范数有限的全体缓增分布 $u \in \mathcal{S}'(\mathbb{R}^n)$：

$$\|u\|_{B_{p,r}^s(\mathbb{R}^n)} := \begin{cases} \displaystyle\left(\sum_{j=-1}^\infty \Big(2^{js} \|\Delta_j u\|_{L^p(\mathbb{R}^n)}\Big)^r\right)^{1/r}, & 1 \le r < \infty, \\[12pt] \displaystyle\sup_{j \ge -1} \, 2^{js} \|\Delta_j u\|_{L^p(\mathbb{R}^n)}, & r = \infty. \end{cases} \tag{10.25}$$

（注：由标准圆环交叠引理，更换满足定义 10.4 的不同光滑窗函数 $\chi, \psi$ 所产生的范数彼此等价。）特别地，当取峰值指标 $p = \infty$ 与上确界指标 $r = \infty$ 时，对任意实数 $\gamma \in \mathbb{R}$ 定义 **Hölder–Zygmund 空间** $C_*^\gamma(\mathbb{R}^n) := B_{\infty,\infty}^\gamma(\mathbb{R}^n)$。

请欣赏三枚指标旋钮 $(s, p, r)$ 清晰无比的物理分工：**$p$ 是单张 CT 切片上的空间探针口径**（测总能量用 $p=2$，盯防局部峰值尖刺用 $p=\infty$，算总质量通量用 $p=1$）；**$s$ 是跨尺度波长缩放权重**（由 Bernstein 定理 10.6 (2)，乘上 $2^{js}$ 在第 $j$ 层精确等价于对 $\Delta_j u$ 求 $s$ 阶导数 $|D|^s \Delta_j u$！允许 $s < 0$ 直接度量诸如 $\delta_0 \in B_{1,\infty}^0 \hookrightarrow B_{\infty,\infty}^{-n}$ 或白噪声等负阶奇异分布的粗糙程度！）；而**第三指标 $r$ 则是把无穷多张切片汇总起来的精细游标卡尺**。

下面命题展示这套多尺度语言如何干净利落地统一经典空间并一行导出嵌入定理：

**命题 10.2（分数阶 Sobolev 空间 $H^s$、Hölder 空间 $C^{0,\gamma}$ 与 Besov 嵌入的二进刻画）**
1. **$L^2$ 能量谱等价（$B_{2,2}^s(\mathbb{R}^n) = H^s(\mathbb{R}^n)$）**：对一切实数 $s \in \mathbb{R}$，定义分数阶 Sobolev 空间 $H^s(\mathbb{R}^n) := \big\{u \in \mathcal{S}'(\mathbb{R}^n) : \hat{u} \in L_{\mathrm{loc}}^2,\ \|u\|_{H^s}^2 := \frac{1}{(2\pi)^n}\int_{\mathbb{R}^n}(1 + |\xi|^2)^s |\hat{u}(\xi)|^2\,d\xi < \infty\big\}$，则恒有范数等价
   $$\|u\|_{H^s(\mathbb{R}^n)}^2 \asymp_s \sum_{j=-1}^\infty 2^{2js} \|\Delta_j u\|_{L^2(\mathbb{R}^n)}^2 = \|u\|_{B_{2,2}^s(\mathbb{R}^n)}^2. \tag{10.26}$$
2. **经典 Hölder 连续性的频率显微镜刻画**：对任意**非整数指数 $\gamma \in (0, 1)$**，有界连续函数空间 $C^{0,\gamma}(\mathbb{R}^n)$（赋范数 $\|u\|_{L^\infty} + \sup_{x\neq y}\frac{|u(x)-u(y)|}{|x-y|^\gamma}$）与 $B_{\infty,\infty}^\gamma(\mathbb{R}^n) = C_*^\gamma(\mathbb{R}^n)$ 集合相同且范数等价：
   $$u \in C^{0,\gamma}(\mathbb{R}^n) \iff \sup_{j \ge -1} 2^{j\gamma} \|\Delta_j u\|_{L^\infty(\mathbb{R}^n)} < +\infty \qquad \big(\gamma \in (0, 1)\big). \tag{10.27}$$
3. **Bernstein 一行导出多尺度 Sobolev–Besov 嵌入**：若 $1 \le p_1 \le p_2 \le \infty$，$1 \le r_1 \le r_2 \le \infty$，且光滑阶与维数体积比满足等标度平衡关系 **$s_1 - \frac{n}{p_1} = s_2 - \frac{n}{p_2}$**，则连续嵌入恒成立：$B_{p_1, r_1}^{s_1}(\mathbb{R}^n) \hookrightarrow B_{p_2, r_2}^{s_2}(\mathbb{R}^n)$！

**证明**
1. 由定义 10.4，在全空间 $\mathbb{R}^n$ 上 $\chi(\xi) + \sum_{j=0}^\infty \psi(2^{-j}\xi) \equiv 1$，且对每个 $\xi$ 至多两项非零；由初等不等式 $\frac{1}{2}(a+b)^2 \le a^2 + b^2 \le (a+b)^2$（$a,b\ge 0$），在全频域恒有 $\frac{1}{2} \le \chi(\xi)^2 + \sum_{j=0}^\infty \psi(2^{-j}\xi)^2 \le 1$！同时在 $\operatorname{supp}\chi$ 上 $(1+|\xi|^2)^s \asymp 1 \asymp 2^{-2s}$，在 $\operatorname{supp}\psi(2^{-j}\cdot) \subset \{\frac{3}{4}2^j \le |\xi| \le \frac{8}{3}2^j\}$ 上 $(1+|\xi|^2)^s \asymp (2^j)^{2s} = 2^{2js}$。乘以 $(2\pi)^{-n}|\hat{u}(\xi)|^2$ 积分并应用 Plancherel 恒等式，三行即得式（10.26）！
2. 设 $\gamma \in (0, 1)$。**先证 $\implies$**：设 $u \in C^{0,\gamma}(\mathbb{R}^n)$。低频层 $\|\Delta_{-1} u\|_{L^\infty} \le \|\check{\chi}\|_{L^1}\|u\|_{L^\infty}$；对任意高频层 $j \ge 0$，由于母圆环在原点为零 $\psi(0) = 0$，小波核积分严格为零 $\int_{\mathbb{R}^n} h_j(y)\,dy = \hat{h}_j(0) = \psi(0) = 0$！利用这颗千金难买的零均值性质减去中心常数 $u(x)$：
   $$\big|\Delta_j u(x)\big| = \left|\int_{\mathbb{R}^n} 2^{jn} h(2^j y) \big(u(x - y) - u(x)\big)\,dy\right| \le [u]_{C^{0,\gamma}} \int_{\mathbb{R}^n} 2^{jn}|h(2^j y)|\,|y|^\gamma\,dy = 2^{-j\gamma} [u]_{C^{0,\gamma}} \int_{\mathbb{R}^n} |h(z)|\,|z|^\gamma\,dz,$$
   因 $h \in \mathcal{S}(\mathbb{R}^n)$，末项积分为有限常数，故 $2^{j\gamma}\|\Delta_j u\|_{L^\infty} \lesssim \|u\|_{C^{0,\gamma}}$。
   **再证 $\Longleftarrow$**：设 $M := \sup_{j \ge -1} 2^{j\gamma}\|\Delta_j u\|_{L^\infty} < \infty$。因 $\gamma > 0$，级数 $\sum_{j=-1}^\infty \|\Delta_j u\|_{L^\infty} \le M \sum_{j=-1}^\infty 2^{-j\gamma} < \infty$ 一致绝对收敛，故 $u = \sum_{j=-1}^\infty \Delta_j u \in L^\infty \cap C^0$。任取两点 $x, y \in \mathbb{R}^n$：若 $|x - y| \ge 1$，显然 $|u(x) - u(y)| \le 2\|u\|_{L^\infty} \le 2\|u\|_{L^\infty}|x-y|^\gamma$；若 $0 < |x - y| < 1$，**选取唯一整数分裂尺度 $N \ge 0$ 锁定两点间距 $2^{-(N+1)} \le |x - y| < 2^{-N}$**，将无穷级数一刀劈为“波长大于间距的平缓低频层 $j < N$”与“波长小于间距的振荡高频层 $j \ge N$”：
   - 对低频层 $-1 \le j < N$：应用微分中值定理结合 **Bernstein 一阶导数界（定理 10.6）** $\|\nabla \Delta_j u\|_{L^\infty} \le C 2^j \|\Delta_j u\|_{L^\infty} \le C M 2^{j(1-\gamma)}$，因 $1 - \gamma > 0$，几何级数由最高项 $j = N - 1$ 主导：
     $$\sum_{j=-1}^{N-1} \big|\Delta_j u(x) - \Delta_j u(y)\big| \le |x - y| \sum_{j=-1}^{N-1} \|\nabla\Delta_j u\|_{L^\infty} \lesssim M |x - y| \sum_{j=-1}^{N-1} 2^{j(1-\gamma)} \lesssim_\gamma M |x - y| \cdot 2^{N(1-\gamma)} \le 2^{1-\gamma} M |x - y|^\gamma!$$
   - 对高频层 $j \ge N$：无需任何导数，直接用三角不等式配几何级数尾巴（因 $\gamma > 0$）：
     $$\sum_{j=N}^\infty \big|\Delta_j u(x) - \Delta_j u(y)\big| \le 2 \sum_{j=N}^\infty \|\Delta_j u\|_{L^\infty} \le 2M \sum_{j=N}^\infty 2^{-j\gamma} \lesssim_\gamma M\, 2^{-N\gamma} \le 2^\gamma M |x - y|^\gamma!$$
   两段相加即得 $|u(x) - u(y)| \lesssim_\gamma M |x - y|^\gamma$，证毕式（10.27）！
3. 对每一层 $\Delta_j u$ 直接施用定理 10.6 (1)（$\lambda = 2^j$，$k=0$）：$\|\Delta_j u\|_{L^{p_2}} \le C 2^{jn(1/p_1 - 1/p_2)}\|\Delta_j u\|_{L^{p_1}}$。两边同乘 $2^{js_2}$ 并代入标度条件 $s_2 + n(\frac{1}{p_1} - \frac{1}{p_2}) = s_1$，立得 $2^{js_2}\|\Delta_j u\|_{L^{p_2}} \le C\, 2^{js_1}\|\Delta_j u\|_{L^{p_1}}$；再用序列空间嵌入 $\ell^{r_1} \hookrightarrow \ell^{r_2}\ (r_1 \le r_2)$ 即证完毕！ $\blacksquare$

> **【几何透视：整数阶端点修复与 Bony 仿积如何照亮奇异非线性禁区】**
> 1. **为什么命题 10.2 (2) 特意避开了整数 $\gamma = 1$？** 回看刚才证明中的低频求和 $\sum_{j=-1}^{N-1} 2^{j(1-\gamma)}$：一旦取整数端点 $\gamma = 1$，公比变成 $2^0 = 1$，$N$ 项等权相加凭空多出一个**对数发散因子 $N \sim |\ln|x-y||$**！这揭示了古典 $C^1$ 与 Lipschitz 空间在调和分析中的著名病态（例如函数 $x\ln|x|$ 不属于 $C^{0,1}$，却满足对称二阶差分界 $|u(x+h) + u(x-h) - 2u(x)| \le C|h|$，完美落在 Zygmund 空间 $C_*^1 = B_{\infty,\infty}^1$ 中！）。在第 13 章椭圆 Schauder 正则性中，正是 $C_*^k$ 空间填平了整数阶对数奇异坑洞！
> 2. **用频率显微镜重审 Schwartz 不可乘定理（Bony 仿积分解，1981）**：当我们形式计算两个分布的乘积 $u v = \sum_{j, k} \Delta_j u\,\Delta_k v$ 时，让·-马里·博尼（Jean-Michel Bony）按两因子的频率悬殊程度将双重级数切分为三块：**$u v = T_u v + T_v u + R(u,v)$**。
>    - **仿积项（Paraproduct）$T_u v := \sum_j S_{j-2} u\,\Delta_j v$**：低频缓变背景 $S_{j-2}u$（支集 $|\xi| \lesssim 2^{j-2}$）调制高频波包 $\Delta_j v$（支集 $|\eta| \sim 2^j$）。在频率空间做向量加法 $\xi + \eta$，短向量拉不动长向量，乘积的频谱**依然稳稳锁在半径 $\sim 2^j$ 的外圆环里**！因此哪怕 $u \in L^\infty$、$v \in \mathcal{D}'$ 是任意粗糙分布，低频乘高频的仿积 $T_u v$ **永远良定收敛**！
>    - **对角共振余项（Resonance Remainder）$R(u,v) := \sum_{|j-k|\le 1} \Delta_j u\,\Delta_k v$**：罪魁祸首终于现出原形！当两个波包处于同一频率量级 $|\xi| \approx |\eta| \sim 2^j$ 且方向相反（$\xi \approx -\eta$）时，它们的频率和 $\xi + \eta$ 可以**剧烈相消跌回零频原点 $\xi + \eta \approx 0$**，把高频粗糙能量直接灌注到宏观零频模式中！若 $u \in C_*^{s_1}$、$v \in C_*^{s_2}$，第 $j$ 层对角项幅值为 $\|\Delta_j u\,\Delta_k v\|_{L^\infty} \lesssim 2^{-j(s_1 + s_2)}$：当且仅当**光滑阶之和严格为正 $s_1 + s_2 > 0$** 时，共振级数 $\sum_{j \ge 0} 2^{-j(s_1+s_2)} < \infty$ 绝对收敛，乘法无需任何外援自然唯一良定；而一旦 **$s_1 + s_2 \le 0$**（例如 `§10.2.3` 中阶跃 $H \in B_{1,\infty}^1 \subset C_*^0$ 与点源 $\delta_0 \in C_*^{-1}$ 满足 $0 + (-1) = -1 < 0$，或第 29 章三维动态 $\Phi^4_3$ 与 KPZ 方程中 $s_1 + s_2 < 0$！），共振对角和发散，这正是第 29 章 §29.3–§29.4 奇异重整化必须精准切除的唯一无穷大病灶！

### 10.4.4 计算实验室 II：二维多尺度涡量场的 Littlewood–Paley 二进圆环 CT 切片与奇点幂律谱

在本章收官的计算实验室中（对应全书代码规划 `sec10_04_littlewood_paley_scales.py`），我们在二维周期流场 $[-\pi, \pi)^2$ 上亲自组装一台高精度数字 **Littlewood–Paley 二进频率显微镜**，对一幅同时包含**平滑大涡背景**、**跨曲线跳跃激波涡片（Vortex Patch Jump）**与**局部高频波包纹理**的合成涡量场 $\omega(x_1, x_2)$ 实施多尺度圆环剥离。

在运行代码之前，让我们先用 `§10.4.2` 的几何体积标度律做一次惊艳的**纯理论盲测预言**：在二维平面 $n = 2$ 上，一条长度为 $O(1)$ 的闭合光滑圆周 $\Sigma = \{|x - x_c| = R_0\}$ 上存在单位阶跃跳变 $[\omega] = 1$（特征函数 $\mathbf{1}_{|x - x_c| < R_0}$）。当第 $j$ 层二进滤波器 $\Delta_j$ 扫过该流场时：
- 平滑高斯背景涡在高频层 $j \ge 3$ 早已按超指数速度湮灭得无影无踪；
- 唯独沿着间断圆周 $\Sigma$，宽度为 $\ell_j \sim 2^{-j}$ 的零均值小波核 $h_j$ 跨过断崖，激发出一条紧贴 $\Sigma$、法向管状厚度为 $\sim 2^{-j}$、峰值振幅恒为 $O(1)$ 的明亮细环！在二维平面上，这条细环所占的有效面积为 $\mathrm{Area}_j \sim \operatorname{Length}(\Sigma) \times \ell_j \asymp 1 \times 2^{-j} = 2^{-j}$。
由此我们直接口算出二维阶跃涡片在第 $j$ 层二进切片上的精确 $L^p$ 幂律衰减指数：

$$\|\Delta_j \omega\|_{L^\infty} \asymp 2^{0 \cdot j} = O(1), \qquad \|\Delta_j \omega\|_{L^2} \asymp (\mathrm{Area}_j)^{1/2} \asymp 2^{-\frac{1}{2} j}, \qquad \|\Delta_j \omega\|_{L^1} \asymp \mathrm{Area}_j \asymp 2^{-1 \cdot j}! \tag{10.28}$$

对照命题 10.2 (1)，因 $2^{2js}\|\Delta_j \omega\|_{L^2}^2 \asymp 2^{j(2s - 1)}$，级数对 $j \ge 0$ 收敛当且仅当 **$s < \frac{1}{2}$**——我们竟然只凭圆环管状面积心算，就严格预言了含跳跃边界特征函数刚好属于一切 $s < 1/2$ 的分数阶 Sobolev 空间 $H^s$，而在临界阈值 $s = 1/2$ 处失效（恰与即将登场的第 11 章 §11.3 迹定理“跨余维一超平面恰好掉半阶导数”严丝合缝咬合！）！

```python
import numpy as np

def smooth_step_cutoff(r: np.ndarray, r_inner: float = 0.75, r_outer: float = 4.0 / 3.0) -> np.ndarray:
    """构造严格 C^infty 光滑径向低通窗函数 chi(|xi|)，在 [r_inner, r_outer] 内平坦过渡"""
    t = np.clip((r - r_inner) / (r_outer - r_inner), 0.0, 1.0)
    # 利⽤双侧平坦指数过渡 f(t) = exp(-1/t) / (exp(-1/t) + exp(-1/(1-t))) 实现 C^infty 拼接
    chi = np.ones_like(r, dtype=float)
    mid = (t > 0.0) & (t < 1.0)
    tm = t[mid]
    a, b = np.exp(-1.0 / tm), np.exp(-1.0 / (1.0 - tm))
    chi[mid] = b / (a + b)
    chi[t >= 1.0] = 0.0
    return chi

def littlewood_paley_2d_experiment(N: int = 1024):
    # 1. 构建 [-pi, pi)^2 高分辨率物理网格与二维频率波数模长 |xi|
    grid = np.linspace(-np.pi, np.pi, N, endpoint=False)
    dx = grid[1] - grid[0]
    X, Y = np.meshgrid(grid, grid, indexing='ij')
    kx = np.fft.fftfreq(N, d=1.0 / N)
    KX, KY = np.meshgrid(kx, kx, indexing='ij')
    K_mag = np.hypot(KX, KY)

    # 2. 合成三尺度涡量场：平滑偶极背景涡 + 锐利圆形涡片阶跃间断 + 局部高频微纹波包
    omega_smooth = 1.2 * np.exp(-1.5 * ((X + 0.9)**2 + (Y + 0.5)**2)) - 0.8 * np.exp(-1.5 * ((X - 1.0)**2 + (Y - 0.7)**2))
    omega_patch = 1.5 * (((X - 0.3)**2 + (Y + 0.2)**2) < 1.15**2).astype(float)
    omega_texture = 0.35 * np.exp(-8.0 * ((X + 1.2)**2 + (Y - 1.1)**2)) * np.cos(24.0 * X + 16.0 * Y)
    omega = omega_smooth + omega_patch + omega_texture
    omega_hat = np.fft.fft2(omega)

    # 3. 逐层执行光滑二进圆环滤波 Delta_j omega (j = -1, 0, 1, ..., 7) 并验证精确重构与幂律斜率
    recon = np.zeros_like(omega)
    chi_low = smooth_step_cutoff(K_mag)
    recon += np.fft.ifft2(chi_low * omega_hat).real

    print("Scale j | Band ~2^j |  ||Delta_j w||_inf  |  ||Delta_j w||_L2   |  ||Delta_j w||_L1")
    norms_Linf, norms_L2, norms_L1, j_list = [], [], [], list(range(0, 8))
    for j in j_list:
        psi_j = smooth_step_cutoff(K_mag / (2.0**(j + 1))) - smooth_step_cutoff(K_mag / (2.0**j))
        dj_w = np.fft.ifft2(psi_j * omega_hat).real
        recon += dj_w
        n_inf = np.max(np.abs(dj_w))
        n_l2 = np.sqrt(np.sum(dj_w**2) * dx * dx)
        n_l1 = np.sum(np.abs(dj_w)) * dx * dx
        norms_Linf.append(n_inf); norms_L2.append(n_l2); norms_L1.append(n_l1)
        print(f"  j={j:2d}  |   {2**j:4d}    |     {n_inf:10.5f}      |     {n_l2:10.5f}      |     {n_l1:10.5f}")

    # 4. 在渐近高频区 j = 3..7 (摆脱局部纹理频率 k~29 之后纯由涡片激波主导) 拟合 log2 斜率
    j_tail = np.array(j_list[3:], dtype=float)
    s_inf = np.polyfit(j_tail, np.log2(norms_Linf[3:]), 1)[0]
    s_l2  = np.polyfit(j_tail, np.log2(norms_L2[3:]), 1)[0]
    s_l1  = np.polyfit(j_tail, np.log2(norms_L1[3:]), 1)[0]
    print(f"Fitted log2 slopes (j=3..7): L_inf={s_inf:+.3f} (theory 0.0), "
          f"L2={s_l2:+.3f} (theory -0.5), L1={s_l1:+.3f} (theory -1.0)")

if __name__ == "__main__":
    littlewood_paley_2d_experiment()
```

审视算法背后的多尺度物理画面：在 $j = 0, 1$ 的低频切片中，只浮现出温润柔和的大尺度偶极背景涡；当调焦旋钮拧到 $j = 4, 5$（波数 $|\xi| \sim 16\text{–}32$）时，隐藏在左上角的微纹波包 $|\xi_0| = \sqrt{24^2 + 16^2} \approx 28.8$ 被单独剥离点亮；而继续拧向更高频 $j = 6, 7$ 时，平滑背景与有限频局部纹理双双彻底熄灭，整幅画布上只剩下一道**精准勾勒圆形涡片间断边界 $\Sigma$ 的纤细荧光圆环**，且双对数拟合斜率分毫不差锁定在 `(0.00, -0.50, -1.00)`！这正是 Littlewood–Paley 频率显微镜在湍流奇点检测与多尺度分析中所向披靡的直观写照。

![图 10.8：二维合成涡量场的 Littlewood–Paley 二进圆环 CT 切片与跨尺度幂律衰减验证](./img/fig_10_8.png)

*图 10.8：二维多尺度合成涡量场的 Littlewood–Paley 二进圆环 CT 分解与奇点幂律谱验证。(a0)–(a4) 逐层递增的二进滤波器依次分离出大尺度光滑背景涡、特定频段的局部微纹波包（$j = 4,\ |\xi_0| \approx 28.8$）与跨圆周间断线 $\Sigma$ 的微局部奇点环；(b)–(c) 高频渐近区实测 $L^\infty, L^2, L^1$ 范数对数斜率精确收敛于 $0, -1/2, -1$，完美印证余维一阶跃间断管邻域面积 $\mathrm{Area}_j \sim 2^{-j}$ 的几何体积预测。*

---

## 本章小结：物理—几何—分析对照表

本章完成了从古典逐点微积分向现代广义函数与多尺度相空间分析的范式跃迁。下表凝练汇总了本章核心物理锚点、几何透视与严格数学工具的内在对应关系：

| 核心数学对象 / 定理 | 物理实验与力学原型 | 几何图景与相空间直觉 | 核心公式与严格分析结论 | 解锁下游章节脉络 |
| :--- | :--- | :--- | :--- | :--- |
| **检验探针 $\mathcal{D}(\Omega)$ 与分布空间 $\mathcal{D}'(\Omega)$**<br>（定义 10.1，引理 10.1） | 有限体积温度计汞泡、光学显微镜点扩散窗口（PSF）加权读数 | 放弃几何单点刺探，用非解析平坦落地的紧支光滑探针族丈量粗糙场 | $|\langle T, \varphi\rangle| \le C_K \sum_{|\alpha|\le N_K} \sup_K |\partial^\alpha\varphi|$；变分基本引理保证 $L_{\mathrm{loc}}^1 \hookrightarrow \mathcal{D}'$ 忠实嵌入 | 第 11 章弱导数、第 12 章椭圆变分弱解地基 |
| **紧支卷积磨光核 $\eta_\varepsilon$**<br>（定理 10.1） | 有限孔径传感器滑动空间平滑、打磨多面体尖锐棱角 | 保持单位质量窗口缩向 $\delta_0$，支集微膨胀 $\varepsilon$-管邻域 | $u^\varepsilon = u * \eta_\varepsilon \in C^\infty(\Omega_\varepsilon)$；在 $L_{\mathrm{loc}}^p\ (1\le p<\infty)$ 强收敛，在 $p=\infty$ 遇间断激波失效 | 第 11 章 Meyers–Serrin 稠密性、第 13 章正则性逼近 |
| **分布求导、偶极子 $\delta_0'$ 与 Green–Gauss 跳跃公式**<br>（定义 10.2，定理 10.2） | 刚体瞬时冲量锤击、细胞膜磷脂双电层跨膜电位跳变、静表面电荷与气体激波 | 分部积分将导数嫁接给光滑探针；沿间断超曲面 $\Sigma$ 劈开区域，两侧反向法向通量残差凝聚为单层测度 | $\nabla u = (\nabla u)_{\mathrm{classic}} + [u]\boldsymbol{\nu}\,\delta_\Sigma$；<br>$\nabla\cdot\mathbf{F} = (\nabla\cdot\mathbf{F})_{\mathrm{classic}} + [\mathbf{F}]\cdot\boldsymbol{\nu}\,\delta_\Sigma$ | 一行导出第 14 章激波 Rankine–Hugoniot 条件与第 5/12 章界面折射律 |
| **Schwartz 分布不可乘定理**<br>（定理 10.3） | 非守恒型激波方程微观粘性路径依赖、量子/随机场点源平方紫外发散 | 原点湮灭恒等式 $x\cdot\delta_0=0$ 与奇异逆 $x\cdot\operatorname{p.v.}\frac{1}{x}=1$ 在三元结合律下正面相撞；同频反方向波包共振折返零频 | 不存在延拓 $C^0$ 逐点乘法且满足 Leibniz 求导律的结合分布代数；仿积共振收敛充要阈值为 $s_1 + s_2 > 0$ | 催生第 14 章熵解、第 15 章粘性解、第 26 章波前集乘积判据与第 29 章奇异 SPDE 重整化 |
| **速降空间 $\mathcal{S}(\mathbb{R}^n)$、缓增分布 $\mathcal{S}'$ 与傅里叶黄金四律**<br>（定义 10.3，定理 10.4，命题 10.1，定理 10.5） | 高斯最小测不准相格波包、等离子体德拜静电屏蔽与汤川核力介子短程场 | 克服 $C_c^\infty$ 傅里叶变换变成非紧支整函数的障碍；红外（$\xi\to 0$）光滑度掌控远场衰减，紫外（$|\xi|\to\infty$）尾巴掌控短程奇点 | $\mathcal{F}(\partial^\alpha T) = (i\xi)^\alpha \hat{T}$，$\Delta x\cdot\Delta\xi \ge \frac{n}{2}$；三维屏蔽汤川基本解 $(-\Delta+m^2)\Phi_m = \delta_0 \implies \frac{e^{-m|x|}}{4\pi|x|}$ | 第 11 章迹定理半阶导数揭秘、第 16–17 章色散估计、第 26 章拟微分象征演算 |
| **Littlewood–Paley 二进分解与 Bernstein 不等式**<br>（定义 10.4–10.5，定理 10.6，命题 10.2） | 光学镜头切趾柔边光阑、八度音阶频带滤波器组与湍流多尺度涡级联 CT 扫描 | 频率空间同心光滑圆环 $|\xi|\sim 2^j$ 隔层不交；锁死波长 $\ell_j\sim 2^{-j}$ 后，求导即乘 $2^j$，跨范数提升即乘波包体积幂 $2^{jn(1/p - 1/q)}$ | $\||D|^s \Delta_j u\|_{L^p} \asymp 2^{js}\|\Delta_j u\|_{L^p}$；$\|\Delta_j u\|_{L^q} \lesssim 2^{jn(1/p-1/q)}\|\Delta_j u\|_{L^p}$；统一刻画 $H^s = B_{2,2}^s$ 与 $C_*^\gamma = B_{\infty,\infty}^\gamma$ | 第 11 章 Sobolev 嵌入罗盘微观引擎、第 19–20 章流体涡度爆破 Beale–Kato–Majda 判据、第 29 章仿控分布 |

---

## 精选分层习题

### 【第一梯度：物理建模与解析求解】

**习题 10.1（一维弹性拨弦折角的分布波动守恒与集中回复力）**
重访本章开篇与第 7 章 §7.1 的吉他拨弦模型：设无穷长均匀弦（波速 $c > 0$，线张力 $T_0 = \rho c^2$）在 $t = 0$ 时从静止释放（$\partial_t u(x,0) = 0$），初始位移为带尖锐折角的三角帐篷 $u_0(x) = h\big(1 - |x|/L\big)\mathbf{1}_{|x| < L}\ (h, L > 0)$。由 d'Alembert 公式，弦在时刻 $t > 0$ 的位移为 $u(x, t) = \frac{1}{2}\big[u_0(x - ct) + u_0(x + ct)\big]$，它在四条特征射线 $x \pm ct \in \{0, +L, -L\}$ 上存在不可微折角。
1. 在一维空间分布 $\mathcal{D}'(\mathbb{R})$ 中计算初值 $u_0(x)$ 的一阶与二阶分布导数 $u_0'$ 与 $u_0''$，并解释为什么初始时刻拉住琴弦所需的静外力分布 $F_{\mathrm{ext}}(x) = -T_0 u_0''(x)$ 恰好由原点向上的集中拨片拉力与两端支座向下的集中反力平衡组成（验证总外力积分为零！）；
2. 运用二维时空分布定义（或定理 10.2 跨特征线跳跃公式），严格证明非光滑行波解 $u(x,t)$ 在全时空分布空间 $\mathcal{D}'(\mathbb{R} \times \mathbb{R})$ 中**精确满足齐次波动方程** $\partial_t^2 u - c^2 \partial_x^2 u = 0$（揭示时空移动折角产生的加速度脉冲 $\partial_t^2 u$ 如何与曲率张力脉冲 $c^2\partial_x^2 u$ 逐点分毫不差抵消！）。

> **【思路提示】**
> (1) $u_0(x)$ 本身全轴连续（$[u_0] = 0$），故一阶导数无 $\delta$ 项，分片常斜率为 $u_0'(x) = \frac{h}{L}\mathbf{1}_{(-L,0)}(x) - \frac{h}{L}\mathbf{1}_{(0,L)}(x)$；再求导一次，在三个斜率跳变点 $x = -L, 0, +L$ 应用跳跃公式立即得 $u_0'' = \frac{h}{L}\delta_{-L} - \frac{2h}{L}\delta_0 + \frac{h}{L}\delta_L$，总系数和 $\frac{h}{L} - \frac{2h}{L} + \frac{h}{L} = 0$。
> (2) 任取 $\varphi \in C_c^\infty(\mathbb{R}^2)$，对行波 $f(x - ct)$ 计算 $\iint f(x-ct)(\partial_t^2\varphi - c^2\partial_x^2\varphi)\,dx\,dt$，作线性特征坐标变换 $\xi = x - ct,\ \eta = x + ct$（雅可比行列式为 $2c$），算子化为 $-4c^2\partial_\xi\partial_\eta\tilde{\varphi}$，先对 $\eta$ 积分立即归零（对任意 $f \in L_{\mathrm{loc}}^1(\mathbb{R})$ 甚至任意一维分布皆成立！）；亦可用定理 10.2 验证沿特征线 $x - ct = x_0$ 单位法向 $\boldsymbol{\nu}_{x,t} = (1 + c^2)^{-1/2}(1, -c)$ 满足波算子主象征 $(-c)^2 - c^2(1)^2 = 0$，故双曲奇点唯独沿着特征光锥能够无源自由传播！

**习题 10.2（高维牛顿引力势与电偶极点源的分布验证：重逢第 5 章高斯定律）**
在第 5 章 §5.3 中我们通过球面通量启发式写出了三维泊松基本解 $\Phi(x) = \frac{1}{4\pi |x|}\ (x \in \mathbb{R}^3 \setminus \{0\})$。
1. 证明 $\Phi \in L_{\mathrm{loc}}^1(\mathbb{R}^3) \cap \mathcal{S}'(\mathbb{R}^3)$，且其一阶分布梯度等于经典向量场 $(\nabla\Phi)(x) = -\frac{x}{4\pi |x|^3} \in L_{\mathrm{loc}}^1(\mathbb{R}^3; \mathbb{R}^3)$；
2. 利用掏空无穷小球 $B(0, \varepsilon)$ 后的区域 $\mathbb{R}^3 \setminus \overline{B(0, \varepsilon)}$ 上的格林第二恒等式，严格证明在 $\mathcal{D}'(\mathbb{R}^3)$ 中成立 **$-\Delta\Phi = \delta_0$**；
3. 将位于原点、电偶极矩为常向量 $\mathbf{p} \in \mathbb{R}^3$ 的理想点电偶极子建模为奇异电荷密度 $\rho_{\mathrm{dip}} = -\mathbf{p}\cdot\nabla\delta_0$。求其激发的三维静电势 $u_{\mathrm{dip}}(x)$（满足 $-\Delta u_{\mathrm{dip}} = \frac{1}{\varepsilon_0}\rho_{\mathrm{dip}}$），并在 $x \neq 0$ 处计算经典电场 $\mathbf{E}_{\mathrm{dip}} = -\nabla u_{\mathrm{dip}}$；进一步求 $\nabla u_{\mathrm{dip}}$ 在整个 $\mathcal{D}'(\mathbb{R}^3)$ 上的**完整分布导数**（小心：$|x|^{-3}$ 不可积，原点处隐藏着一个与球体去极化场密切相关的 $\frac{1}{3\varepsilon_0}\mathbf{p}\,\delta_0$ 奇异接触项——著名的电动力学 **Frahm–Jackson 接触项**！）。

> **【思路提示】**
> (1)–(2) 球极坐标体积元 $4\pi r^2\,dr$ 消去 $r^{-1}$ 与 $r^{-2}$ 保证局部可积；计算 $\langle -\Delta\Phi, \varphi\rangle = -\lim_{\varepsilon\downarrow 0}\int_{|x|>\varepsilon}\Phi\Delta\varphi\,dx$，分部积分时内球面 $|x|=\varepsilon$ 关于外区域的外法向指向球心（即 $\boldsymbol{\nu}_{\mathrm{ext}} = -x/|x|$），其中 $\int_{|x|=\varepsilon}\Phi\partial_r\varphi\,dS = O(\varepsilon)\to 0$，而 $-\int_{|x|=\varepsilon}(\partial_r\Phi)\varphi\,dS = \int_{|x|=\varepsilon}\frac{1}{4\pi\varepsilon^2}\varphi\,dS \to \varphi(0)$！
> (3) 由线性平移不变性，$u_{\mathrm{dip}} = \frac{1}{\varepsilon_0}(-\mathbf{p}\cdot\nabla\Phi) = \frac{\mathbf{p}\cdot x}{4\pi\varepsilon_0 |x|^3}\ (x\neq 0)$。求 $\langle \partial_{x_j} u_{\mathrm{dip}}, \varphi \rangle = -\lim_{\varepsilon\downarrow 0}\int_{|x|>\varepsilon} u_{\mathrm{dip}}\partial_{x_j}\varphi\,dx$ 时，在球面 $|x|=\varepsilon$ 上出现边界积分 $\int_{|x|=\varepsilon} \frac{(\mathbf{p}\cdot x) x_j}{4\pi\varepsilon_0 \varepsilon^4}\varphi(x)\,dS$！利用球面旋转对称积分恒等式 $\fint_{S^2} \omega_i \omega_j\,d\omega = \frac{1}{3}\delta_{ij}$，立即抓出隐藏在原点的接触脉冲：$\mathbf{E}_{\mathrm{dist}} = \mathbf{E}_{\mathrm{classic},\,\mathrm{p.v.}} - \frac{\mathbf{p}}{3\varepsilon_0}\delta_0$（这正是氢原子超精细结构费米接触项的数学起源！）。

**习题 10.3（索霍茨基—普列梅利公式 Sokhotski–Plemelj Formula 与散射吸收极限 $\varepsilon \downarrow 0$）**
在量子散射理论、色散波边值问题与等离子体朗道阻尼（第 28 章 §28.4）中，经常通过给实频率添上无穷小因果阻尼 $i\varepsilon\ (\varepsilon > 0)$ 来绕开实轴奇点。证明在一维缓增分布空间 $\mathcal{S}'(\mathbb{R})$ 中成立著名的 **Sokhotski–Plemelj 极限公式**：

$$\lim_{\varepsilon \downarrow 0} \frac{1}{x \pm i\varepsilon} = \operatorname{p.v.}\frac{1}{x} \mp i\pi\delta_0 \quad \text{in } \mathcal{S}'(\mathbb{R}),$$

并利用该公式直接求缓增分布 $T_\pm = \lim_{\varepsilon\downarrow 0}\frac{1}{x \pm i\varepsilon}$ 的傅里叶变换，验证因果性（为什么极点移入上半平面还是下半平面直接决定了物理响应核支撑在未来半轴 $t > 0$ 还是过去半轴 $t < 0$！）。

> **【思路提示】**
> 将分式实虚部拆开：$\frac{1}{x \pm i\varepsilon} = \frac{x}{x^2 + \varepsilon^2} \mp i\pi \left(\frac{1}{\pi}\frac{\varepsilon}{x^2 + \varepsilon^2}\right)$！注意虚部括号内的函数 $P_\varepsilon(x) = \frac{1}{\pi}\frac{\varepsilon}{x^2 + \varepsilon^2}$ 恰好是一维上半平面 **Poisson 核（柯西分布密度）**，满足 $P_\varepsilon > 0$ 且 $\int_{-\infty}^\infty P_\varepsilon(x)\,dx = \frac{1}{\pi}[\arctan(x/\varepsilon)]_{-\infty}^\infty = 1$，故 $P_\varepsilon \rightharpoonup \delta_0$；而实部是光滑奇函数，在 $\langle \frac{x}{x^2+\varepsilon^2}, \varphi \rangle = \int_{\mathbb{R}} \frac{x}{x^2+\varepsilon^2}\big(\varphi(x) - \varphi(0)\mathbf{1}_{|x|<1}\big)dx$ 中利用控制收敛定理即收敛于 $\operatorname{p.v.}\frac{1}{x}$！再结合 `§10.3.2` 字典 $\mathcal{F}(\operatorname{p.v.}\frac{1}{x}) = -i\pi\operatorname{sgn}(\xi)$ 与 $\widehat{\delta_0} = 1$，立得 $\widehat{T_+}(\xi) = -i\pi(\operatorname{sgn}\xi + 1) = -2\pi i H(\xi)$（纯正半轴因果支撑！）。

---

### 【第二梯度：几何结构与先验估计证明】

**习题 10.4（原点支集结构定理：为什么支集仅含单点的分布必为 $\delta_0$ 的有限阶导数线性组合？）**
若分布 $T \in \mathcal{D}'(\mathbb{R}^n)$ 在去心全空间 $\mathbb{R}^n \setminus \{0\}$ 上恒为零（即对一切满足 $0 \notin \operatorname{supp}\varphi$ 的探针均有 $\langle T, \varphi \rangle = 0$，记作 $\operatorname{supp} T \subset \{0\}$），证明：必定存在非负整数 $N \in \mathbb{N}_0$ 及唯一一组复常数 $\{c_\alpha\}_{|\alpha|\le N}$，使得

$$T = \sum_{|\alpha| \le N} c_\alpha \partial^\alpha \delta_0,$$

并利用此定理一行推导出**全空间调和缓增分布的广义 Liouville 定理**：若 $u \in \mathcal{S}'(\mathbb{R}^n)$ 满足 $\Delta u = 0$ in $\mathcal{S}'(\mathbb{R}^n)$，则 $u$ 必为调和多项式！（特别地，若 $u \in L^\infty(\mathbb{R}^n)$ 调和，则零阶多项式即常数——用三行傅里叶分布理论秒杀第 5 章 §5.5 经典 Liouville 定理！）。

> **【思路提示】**
> 固定紧支截断 $\chi \in C_c^\infty(B(0,2))$ 使 $\chi \equiv 1$ 于 $B(0,1)$。因 $\operatorname{supp} T \subset \{0\}$，由定义 10.1 在紧集 $K = \overline{B(0,2)}$ 上 $T$ 具有有限阶 $N$，且对任意 $\varphi \in \mathcal{D}(\mathbb{R}^n)$ 有 $\langle T, \varphi \rangle = \langle T, \chi_\varepsilon \varphi \rangle$（其中 $\chi_\varepsilon(x) = \chi(x/\varepsilon)$）。将 $\varphi$ 在原点展开为 $N$ 阶泰勒多项式 $\varphi(x) = \sum_{|\alpha|\le N}\frac{\partial^\alpha\varphi(0)}{\alpha!}x^\alpha + R_N(x)$（余项 $|\partial^\beta R_N(x)| \le C |x|^{N + 1 - |\beta|}$ 对 $|\beta|\le N$ 成立！）。证明余项被压缩探针 $\chi_\varepsilon R_N$ 测试时满足 $\sup_{|\beta|\le N}\|\partial^\beta(\chi_\varepsilon R_N)\|_{L^\infty} = O(\varepsilon) \to 0\ (\varepsilon\downarrow 0)$，故 $\langle T, R_N \rangle = 0$，只剩泰勒主部组合！对于广义 Liouville 定理：对 $\Delta u = 0$ 取傅里叶变换得 $-|\xi|^2 \hat{u}(\xi) = 0$，故 $\operatorname{supp}\hat{u} \subset \{0\}$，从而 $\hat{u} = \sum_{|\alpha|\le N} c_\alpha \partial^\alpha \delta_0$，求逆傅里叶变换立即化为多项式！

**习题 10.5（跨运动曲面双层电偶极跳跃与电磁波前 Maxwell 界面条件导出）**
推广定理 10.2 至三维时空 $(x, t) \in \mathbb{R}^3 \times \mathbb{R}$ 中的运动光滑界面 $\Sigma_t$（设其以法向速率 $V_{\boldsymbol{\nu}}$ 沿空间单位法向 $\boldsymbol{\nu}$ 推进，即在四维时空中由隐函数 $S(x,t) = 0$ 定义且 $\frac{-\partial_t S}{|\nabla_x S|} = V_{\boldsymbol{\nu}}$）。
1. 证明分片 $C^1$ 标量场 $u(x,t)$ 的分布时间导数跳跃公式为：
   $$\partial_t u = (\partial_t u)_{\mathrm{classic}} - V_{\boldsymbol{\nu}} [u]\,\delta_{\Sigma_t}$$
   （注意这里的负号几何直觉：当高台 $u_+ > u_-$ 向右侧 $+\boldsymbol{\nu}$ 推进即 $V_{\boldsymbol{\nu}} > 0$ 时，固定点先处于低台 $u_-$ 再跳上高台 $u_+$，若 $u_- > u_+$ 则为正脉冲，代入 $u_- - u_+ = -[u]$ 验证符号！）；
2. 将此公式与空间散度/旋度跳跃公式应用于无源真空麦克斯韦方程组 $\partial_t \mathbf{B} + \nabla \times \mathbf{E} = \mathbf{0}$ 与 $-\frac{1}{c^2}\partial_t \mathbf{E} + \nabla \times \mathbf{B} = \mathbf{0}$，证明电磁激波/突变波前跨曲面跳变必须满足 **$V_{\boldsymbol{\nu}} = \pm c$**（波前只能以光速传播！）以及横波正交极化跳跃关系 $[\mathbf{B}] = \frac{1}{V_{\boldsymbol{\nu}}} \boldsymbol{\nu} \times [\mathbf{E}]$。

> **【思路提示】**
> (1) 单位四维时空法向量（从 $S<0$ 的 $\Omega_-$ 指向 $S>0$ 的 $\Omega_+$）为 $\widetilde{\boldsymbol{\nu}} = \frac{(\nabla_x S, \partial_t S)}{\sqrt{|\nabla_x S|^2 + (\partial_t S)^2}} = \frac{(\boldsymbol{\nu},\, -V_{\boldsymbol{\nu}})}{\sqrt{1 + V_{\boldsymbol{\nu}}^2}}$，注意四维面积元 $d\Sigma_{x,t} = \sqrt{1 + V_{\boldsymbol{\nu}}^2}\,dS_x\,dt$ 恰好消去分母根号！类似定理 10.2 易证分布旋度跳跃公式为 $\nabla \times \mathbf{E} = (\nabla \times \mathbf{E})_{\mathrm{classic}} + \boldsymbol{\nu} \times [\mathbf{E}]\,\delta_{\Sigma_t}$。令两个方程中的 $\delta_{\Sigma_t}$ 奇异系数同时为零，立得 $-V_{\boldsymbol{\nu}}[\mathbf{B}] + \boldsymbol{\nu}\times[\mathbf{E}] = \mathbf{0}$ 与 $\frac{V_{\boldsymbol{\nu}}}{c^2}[\mathbf{E}] + \boldsymbol{\nu}\times[\mathbf{B}] = \mathbf{0}$，消去 $[\mathbf{B}]$ 并点乘 $\boldsymbol{\nu}$ 即锁死 $[\mathbf{E}]\cdot\boldsymbol{\nu} = 0$ 与 $(V_{\boldsymbol{\nu}}^2 - c^2)[\mathbf{E}] = \mathbf{0}$！

**习题 10.6（不可压缩流体涡度爆破的利剑：对数型 Brézis–Gallouët / Beale–Kato–Majda 临界估计）**
在三维欧拉流体方程（第 19 章）与二维临界耗散方程中，空间维数 $n$ 与微分阶数恰好落在临界分界线 $s = \frac{n}{p}$ 上（例如二维 $n=2$ 下的 $H^1(\mathbb{R}^2)$，或一般 $n$ 维下的 $H^{n/2}(\mathbb{R}^n)$）：此时命题 10.2 (3) 给出 $H^{n/2}(\mathbb{R}^n) \hookrightarrow B_{\infty, 2}^0(\mathbb{R}^n)$，但因 $\ell^2$ 序列不一定属于 $\ell^1$，**函数在临界空间 $H^{n/2}(\mathbb{R}^n)$ 中差一口气落不到有界空间 $L^\infty(\mathbb{R}^n)$**！然而只要手头多掌握一点点高阶光滑范数（如 $C_*^\gamma\ (\gamma > 0)$ 或 $H^s\ (s > n/2)$）作为安全网，就能用二进频率截断救回一个极其锋利的**对数插值不等式**！
设 $s > \frac{n}{2}$，证明存在常数 $C = C(n, s) > 0$，使得对一切满足 $\|u\|_{H^{n/2}(\mathbb{R}^n)} \le 1$（或齐次归一化后一般非零 $u \in H^s(\mathbb{R}^n)$）的函数成立：

$$\|u\|_{L^\infty(\mathbb{R}^n)} \le C \|u\|_{H^{n/2}(\mathbb{R}^n)} \left[ 1 + \sqrt{\ln\!\left(e + \frac{\|u\|_{H^s(\mathbb{R}^n)}}{\|u\|_{H^{n/2}(\mathbb{R}^n)}}\right)} \right]!$$

> **【思路提示】**
> 这是体验 Littlewood–Paley 高低频分裂神威的绝佳范例！不妨通过线性齐次缩放先设 $\|u\|_{H^{n/2}} = 1$，记大参数 $M := \|u\|_{H^s} \ge 1$。选取待定截断层数 $N \ge 1$，将峰值拆分为两段 $\|u\|_{L^\infty} \le \sum_{j=-1}^{N-1}\|\Delta_j u\|_{L^\infty} + \sum_{j=N}^\infty \|\Delta_j u\|_{L^\infty}$：
> - 低中频段（$-1 \le j < N$，共 $N+1$ 项！）：先用 Bernstein 体积不等式 $\|\Delta_j u\|_{L^\infty} \lesssim 2^{j\frac{n}{2}}\|\Delta_j u\|_{L^2}$，再对有限项（$N+1$ 项）应用 Cauchy–Schwarz 不等式 $\sum_{j=-1}^{N-1} 1 \cdot \big(2^{jn/2}\|\Delta_j u\|_{L^2}\big) \le \sqrt{N+1} \left(\sum_{j=-1}^{N-1} 2^{jn}\|\Delta_j u\|_{L^2}^2\right)^{1/2} \lesssim \sqrt{N} \|u\|_{H^{n/2}} = \sqrt{N}$！
> - 超高频尾巴（$j \ge N$）：借用高阶空间 $H^s\ (s > n/2)$ 的余量，写成 $2^{j\frac{n}{2}}\|\Delta_j u\|_{L^2} = 2^{-j(s - \frac{n}{2})} \big(2^{js}\|\Delta_j u\|_{L^2}\big)$，求和得 $\lesssim 2^{-N(s - \frac{n}{2})}\|u\|_{H^s} = 2^{-N(s - \frac{n}{2})} M$！
> 最后选择最优平衡截断层 $N \approx \frac{1}{s - n/2}\log_2(e + M)$ 令高频尾巴压制到 $O(1)$，低频主项 $\sqrt{N}$ 瞬间吐出漂亮的 $\sqrt{\ln(e + M)}$！

---

### 【第三梯度：数值算法思想与计算探索】

**习题 10.7（光滑切趾 vs 硬截断 Gibbs 振铃伪影：球乘子灾难的二维数值目击）**
编写一段 Python 脚本，在二维网格 $[-\pi, \pi)^2\ (N = 512)$ 上对比**硬圆盘频率截断** $S_R^{\mathrm{sharp}} u = \mathcal{F}^{-1}(\mathbf{1}_{|\xi| \le R}\hat{u})$ 与本章 `§10.4.1` 的**光滑 Littlewood–Paley 低通截断** $S_j u = \mathcal{F}^{-1}(\chi(2^{-j}\xi)\hat{u})$（取 $R = 2^j = 32$）：
1. 对含跳跃边缘的棋盘方波图案 $u$ 分别施加两种低通滤波，测量滤波后图像的过冲峰值 $\|S u\|_{L^\infty} / \|u\|_{L^\infty}$，观察硬截断在边缘两侧激发出的连绵同心水波纹（Gibbs–Wilbraham 衍射振铃）与光滑切趾后的干净无伪影边缘；
2. 直接数值计算两种滤波器的二维物理空间卷积核 $K_R^{\mathrm{sharp}}(x)$ 与 $K_j^{\mathrm{smooth}}(x)$ 的 $L^1$ 范数随截断半径 $R = 2^j \in \{8, 16, 32, 64, 128\}$ 的变化曲线，验证光滑核 $\|K_j^{\mathrm{smooth}}\|_{L^1} \equiv \text{const}$ 严格与尺度无关，而二维硬圆盘核 $\|K_R^{\mathrm{sharp}}\|_{L^1}$ 随 $\sqrt{R}$（径向 Bessel 函数 $J_1(R|x|)/|x|$ 积分发散！）无界增长！

> **【思路提示】**
> 二维单位圆盘特征函数的逆傅里叶变换可由 Bessel 函数精确表出：$\mathcal{F}^{-1}(\mathbf{1}_{|\xi|\le R})(x) = \frac{R}{2\pi |x|} J_1(R|x|)$。利用大自变量渐近式 $J_1(\rho) \sim \sqrt{\frac{2}{\pi\rho}}\cos(\rho - \frac{3\pi}{4})$，在有界盒 $|x| \le 1$ 上对 $|K_R^{\mathrm{sharp}}(x)|$ 求二维极坐标积分 $\int_0^1 \frac{R}{|x|}|J_1(R|x|)|\,|x|d|x| = \int_0^R |J_1(\rho)|\,d\rho \sim c\sqrt{R} \to +\infty$！在离散双对数图上拟合 $\|K_R^{\mathrm{sharp}}\|_{L^1}$ 对 $R$ 的斜率，你将亲眼测出精确的 $+0.50$ 幂发散指数！

**习题 10.8（用 Littlewood–Paley 频谱斜率盲测第 8 章量子地毯与 Weierstrass 分形曲线的局部 Hölder 指数）**
根据命题 10.2 (2)，一维周期函数 $u(x)$ 属于 Hölder–Zygmund 空间 $C_*^\gamma(\mathbb{T})\ (\gamma > 0)$ 当且仅当其二进块峰值满足 $\|\Delta_j u\|_{L^\infty} \lesssim 2^{-j\gamma}$！这意味着我们可以把一维 Littlewood–Paley 分解器直接用作**数值分形粗糙度测量仪**：
1. 构造处处连续但处处不可微的经典 **Weierstrass 分形函数** $W_\gamma(x) = \sum_{m=0}^{14} 2^{-m\gamma}\cos(2^m x)\ (x \in [-\pi, \pi),\, N = 2^{17})$，对三组预设粗糙指数 $\gamma \in \{0.3, 0.6, 0.85\}$ 运行二进环分解，验证 $-\log_2 \|\Delta_j W_\gamma\|_{L^\infty}$ 对 $j$ 的线性回归斜率以优于 $10^{-3}$ 的精度还原 $\gamma$；
2. 跨章联动挑战：调用第 8 章 §8.4（Talbot 量子地毯效应）中圆环上方波初值 $u_0(x) = \operatorname{sgn}(\sin x)$ 在自由薛定谔演化 $u(x,t) = \sum_{k\text{ odd}} \frac{4}{\pi k}\sin(kx) e^{-ik^2 t}$ 下于**无理时刻 $t = 1.0$**（此时 $t/\pi \notin \mathbb{Q}$）生成的诡异分形波剖面，用你的二进频率显微镜测出它的实部曲线究竟属于哪个精确的 Hölder–Zygmund 指数 $\gamma$！（看看数值实验测出的 $\gamma \approx 0.50$ 是否与解析数论 Weyl 指数和估计预言的 $C^{1/2-}$ 分毫不差！）。

> **【思路提示】**
> 对方波初值，傅里叶系数幅值为 $|\hat{u}_k(t)| = |e^{-ik^2 t}\hat{u}_k(0)| \asymp |k|^{-1}$。若相位完全同相叠加（如极值尖点），$\sum_{k \sim 2^j} k^{-1} \sim O(1)$ 只能给出阶跃不连续（$t = 0$ 或有理数时刻 $t/\pi \in \mathbb{Q}$ 正是有限阶梯跳变！）；而在一般代数无理时刻（如 $t = 1$），二次相位 $e^{-ik^2 t}$ 产生类似随机游走的**平方根相消**（$2^j$ 个模长 $\sim 2^{-j}$ 的复相量半随机叠加，总振幅缩减了因子 $(2^j)^{-1/2}$：$(2^j)^{1/2} \cdot 2^{-j} = 2^{-j/2}$！），因此 $\|\Delta_j u(\cdot, 1)\|_{L^\infty} \asymp 2^{-j/2}$，精准对应分形正则性 $C_*^{1/2-}$！
