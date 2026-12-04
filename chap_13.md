# 第 13 章：椭圆正则性阶梯与 De Giorgi–Nash–Moser 理论——粗糙介质中的自发平滑

在第 12 章中，为了将高斯与黎曼的 Dirichlet 变分原理从 Weierstrass 反例的深渊中拯救出来，我们做出了一次战略性的“空间大撤退”：放弃在经典光滑函数空间 $C^2(\bar{\Omega})$ 中直接搜寻微分方程的解，转而在完备的有限能量 Sobolev 空间 $H^1(\Omega)$ 中寻找满足虚功积分恒等式的**弱解（Weak Solution）**。凭借 Hilbert 空间的弱紧性与能量泛函的凸性弱下半连续（或非对称情形下的 Lax–Milgram 斜投影定理），存在唯一性在一瞬间得到了干净利落的解决。

然而，这场胜利也留下了一朵悬在现代数学物理头顶的巨大乌云：回顾第 11 章 §11.1（弱导数与有限能量尖刺反例），当空间维数 $n \ge 2$ 时，$H^1(\Omega)$ 是一个极其粗糙的舞台——在二维圆盘中它容纳无界发散的双对数奇点 $(-\ln|x|)^\theta\ (0 < \theta < 1/2)$，在三维及以上空间中它更允许形如 $|x|^{-\beta}\ (0 < \beta < \frac{n-2}{2})$ 的尖锐断崖与处处不连续的振荡毛刺！如果物理世界的真实电势场、稳态温度场或肥皂膜曲面仅仅停留在 $H^1$ 弱解层面，那么二阶微分方程 $-\nabla\cdot(A(x)\nabla u) = f$ 在逐点意义下根本不成立，经典物理学大厦岂不是建立在流沙之上？

1900 年 8 月 8 日，大卫·希尔伯特（David Hilbert）在巴黎国际数学家大会上宣读了引领二十世纪数学航向的 23 个著名问题，其中排在分析学最核心位置的**希尔伯特第 19 问题**直指这一灵魂拷问：

> *“正规变分问题的极小解，是否总是必然光滑乃至实解析的？”*

本章将带领读者攀登现代椭圆偏微分方程理论皇冠上最璀璨的四级明珠，完整见证偏微分方程从粗糙能量空间重返经典光滑世界的壮阔史诗：

1. **光滑环境中的 $L^2$ 能量自举阶梯（$H^1 \to H^2 \to H^{k+2} \to C^\infty$）**：当介质系数光滑时，无穷小空间平移对称性迫使导数继承原方程的能量控制。我们将用 Nirenberg **有限步长离散差商 $D_j^h u$** 绕开弱解不可求二阶导数的死结，配合光滑截断帽函数 $\zeta^2(x)$ 与边界拉直坐标变换，一阶接一阶地把 $H^1$ 弱解推上 $C^\infty$ 光滑巅峰。
2. **经典整数阶空间的崩塌与切空间微扰放大镜（Schauder $C^{2,\gamma}$ 与 Calderón–Zygmund $W^{2,p}$）**：我们将显式构造一个震撼的二维调和对数扭曲马鞍反例，揭示**连续源项 $f \in C^0$ 竟然无法保证解属于 $C^2$**！由此阐明分数阶 Hölder 指数 $\gamma \in (0,1)$ 消除奇异积分对数发散的几何机制，并用黎曼流形切空间“冻结常系数”思想建立 Korn–Schauder 先验估计与 $L^p\ (1 < p < \infty)$ 奇异积分分解图景。
3. **希尔伯特第 19 问题的生死绝境与 De Giorgi–Nash–Moser 奇迹（1957–1960）**：面对非线性极小曲面方程，对其求一次导数得到的线性化散度方程系数 $A(x)$ 依赖于未知梯度 $\nabla u$——在突破光滑性之前，**$A(x)$ 仅仅是有界可测矩阵 $L^\infty$，没有任何连续性与可微性**，差商法与冻结系数法双双彻底瘫痪！我们将完整解剖 Moser 正负幂次双翼迭代与 De Giorgi 同心球水平集“剥洋葱”等周衰减两大神技，看穿散度守恒结构如何在极度破碎的砂石介质中强迫温度场自发保持 $C^{0,\gamma}$ Hölder 连续。
4. **高维向量场的拓扑深渊（$n \ge 3$ 椭圆方程组刺猬奇点）**：在本章终曲，我们将亲手构造 De Giorgi（1968）震惊学界的三维耦合椭圆方程组反例 $\mathbf{u}(x) = \frac{x}{|x|}$，揭示标量实轴有序性与高维球面非平凡同伦群 $\pi_{n-1}(S^{n-1}) = \mathbb{Z}$ 之间的拓扑鸿沟，为下游液晶缺陷、调和映照气泡与 Navier–Stokes 偏正则性理论埋下伏笔。

---

## 13.1 能量提升阶梯（$H^1 \to H^2 \to H^{k+2}$）：差商法与截断局部化几何

### 13.1.1 物理现场与几何发问：为什么有限静电能量的锯齿场会自发熨平？

想象一块质地连续缓变的非均匀各向异性导热晶体 $\Omega \subset \mathbb{R}^n$，其热导率张量 $A(x) = (a^{ij}(x))_{1\le i,j\le n}$ 在区域内部光滑可微（$a^{ij} \in C^1(\Omega)$），且满足一致椭圆条件：存在正常数 $0 < \theta \le \Lambda < \infty$，使得对一切 $x \in \Omega$ 与 $\xi \in \mathbb{R}^n$ 成立

$$\theta |\xi|^2 \le \sum_{i,j=1}^n a^{ij}(x)\xi_i \xi_j \le \Lambda |\xi|^2 \tag{13.1}$$

在稳态热源分布 $f \in L^2(\Omega)$ 的驱动下，温度场 $u \in H^1(\Omega)$ 满足第 12 章 §12.2 所建立的散度型椭圆弱形式——对任意检验函数 $v \in H^1_0(\Omega)$：

$$\int_\Omega \left( \sum_{i,j=1}^n a^{ij}(x)\partial_{x_j} u \partial_{x_i} v + \sum_{i=1}^n b^i(x)(\partial_{x_i} u) v + c(x) u v \right) dx = \int_\Omega f v\,dx \tag{13.2}$$

为什么这个最初只在粗糙能量空间 $H^1(\Omega)$ 中找到的弱解，内部绝不可能残留折角或尖峰，而必须自动拥有平方可积的二阶弱导数 $D^2 u \in L^2_{\mathrm{loc}}(\Omega)$？

让我们先在最理想的全空间常系数泊松方程 $-\Delta u = f\ (x \in \mathbb{R}^n)$ 上寻找**诺特对称性直觉**。全空间欧氏几何拥有**空间平移不变性**，其无穷小李代数生成元正是偏导数算子 $\partial_{x_k}\ (k=1,\dots,n)$。假如 $u$ 已经足够光滑且在无穷远处速降，将方程两边沿 $x_k$ 方向无穷小平移求导，得到 $-\Delta(\partial_{x_k} u) = \partial_{x_k} f$；再以 $w = \partial_{x_k} u$ 自身作能量乘子（等价于在原方程中代入检验函数 $v = -\partial_{x_k}^2 u$！）分部积分：

$$\sum_{i=1}^n \int_{\mathbb{R}^n} |\partial_{x_i}\partial_{x_k} u|^2\,dx = \int_{\mathbb{R}^n} \nabla(\partial_{x_k} u)\cdot \nabla(\partial_{x_k} u)\,dx = \int_{\mathbb{R}^n} f (-\partial_{x_k}^2 u)\,dx \le \|f\|_{L^2(\mathbb{R}^n)} \|\partial_{x_k}^2 u\|_{L^2(\mathbb{R}^n)}$$

对 $k = 1,\dots,n$ 求和并用 Cauchy–Schwarz 不等式吸收右端项，一行便能锁定全部二阶混合偏导数的 $L^2$ 能量：$\|D^2 u\|_{L^2(\mathbb{R}^n)} = \|\Delta u\|_{L^2(\mathbb{R}^n)} = \|f\|_{L^2(\mathbb{R}^n)}$！注意这里的几何魔力：拉普拉斯算子 $\Delta u$ 表面上只控制 Hessian 矩阵 $D^2 u$ 的**迹（Trace）**，但由于全空间旋转与平移对称允许混合偏导数自由交换次序 $\int \partial_{x_i}^2 u \partial_{x_k}^2 u\,dx = \int |\partial_{x_i x_k}^2 u|^2\,dx$，迹的平方可积瞬间锁死了整个 Hessian 矩阵每一项的平方可积！

然而，当我们回到有界区域 $\Omega$ 上的真实弱解 $u \in H^1(\Omega)$ 时，这条形式推导立刻撞上**两座看似无解的铁壁**：
1. **正则性“先有鸡还是先有蛋”死锁**：我们只知道 $u \in H^1(\Omega)$，其二阶导数 $-\partial_{x_k}^2 u$ 事先根本不在 $H^1(\Omega)$ 甚至不在 $L^2(\Omega)$ 中，将其代入弱形式（13.2）充当检验函数 $v$ 是完全非法的循环论证！
2. **有界域边界污染**：有界开集 $\Omega$ 破坏了全局平移不变性，一旦分部积分遇到边界 $\partial\Omega$，就会冒出完全失控的高阶边界通量项。

路易·尼伦伯格（Louis Nirenberg）用两把极具几何美感的手术刀同时化解了这两大死结：（1）用始终合法的**有限步长离散差商 $D_k^h u$** 替代非法的无穷小导数 $\partial_{x_k} u$；（2）乘上**光滑截断帽函数的平方 $\zeta^2(x)$** 将视野柔和地隔离在区域内部。

### 13.1.2 离散差商算子 $D_k^h$ 与光滑截断帽函数 $\zeta^2$ 的局部化代数

设 $\{e_1, \dots, e_n\}$ 为 $\mathbb{R}^n$ 的标准正交基。对于局部可积函数 $w \in L^1_{\mathrm{loc}}(\Omega)$、紧包含开子集 $W \Subset \Omega$ 以及满足 $0 < |h| < \operatorname{dist}(W, \partial\Omega)$ 的实步长 $h \neq 0$，定义沿第 $k$ 个坐标方向的**离散差商算子（Difference Quotient）**：

$$D_k^h w(x) := \frac{w(x + h e_k) - w(x)}{h}, \qquad x \in W \tag{13.3}$$

> **【符号警示】** 根据全书全局唯一符号契约，实偏导数一律记为 $\partial_{x_k}$ 或 $\partial^\alpha$，微局部分析带 $-i$ 的算子记为 $D_{x_k} = \frac{1}{i}\partial_{x_k}$；本章中带步长上标的 $D_k^h$ 专指式（13.3）定义的**有限步长离散差商**（$D^h w := (D_1^h w, \dots, D_n^h w)$），只要 $h \neq 0$，它本质上只是平移算子 $(\tau_k^h w)(x) := w(x + h e_k)$ 与恒等算子的线性组合，**绝不降低函数的原有的 Sobolev 光滑阶数**！

下面这条引理将微积分的两大基石（分部积分与乘积法则）完整搬到了离散差商世界，并利用 Hilbert 空间的弱紧性架起了从“一致差商界”通往“真实弱导数”的桥梁。

**引理 13.1（离散微积分字典与弱导数的差商判据）** 设 $\Omega \subset \mathbb{R}^n$ 为开集，$W \Subset \Omega$。
1. **离散分部积分（伴随翻转律）**：若 $w \in L^2(\Omega)$，$v \in L^2(\Omega)$ 且 $\operatorname{supp} v \subset W$，则对一切 $0 < |h| < \operatorname{dist}(W, \partial\Omega)$，有
   $$\int_\Omega w(x)\, D_k^{-h} v(x)\,dx = -\int_\Omega \big(D_k^h w(x)\big)\, v(x)\,dx \tag{13.4}$$
2. **离散 Leibniz 乘积法则**：对同一点列上的函数乘积 $w \phi$，有
   $$D_k^h(w \phi)(x) = w(x + h e_k) D_k^h \phi(x) + \big(D_k^h w(x)\big) \phi(x) \tag{13.5}$$
3. **差商一致有界性等价于 $H^1$ 正则性**：
   - **(i) 正向控制**：若 $w \in H^1(\Omega)$，则对任意 $0 < |h| < \operatorname{dist}(W, \partial\Omega)$，有 $D_k^h w \in L^2(W)$ 且一致成立
     $$\|D_k^h w\|_{L^2(W)} \le \|\partial_{x_k} w\|_{L^2(\Omega)} \tag{13.6}$$
   - **(ii) 逆向攀升**：反之，设 $w \in L^2(\Omega)$。若存在**不依赖于步长 $h$** 的常数 $M > 0$，使得对一切充分小的 $0 < |h| < h_0$ 皆有 $\|D_k^h w\|_{L^2(W)} \le M$，则 $w$ 在 $W$ 内必存在弱偏导数 $\partial_{x_k} w \in L^2(W)$，且满足 $\|\partial_{x_k} w\|_{L^2(W)} \le M$。

**证明**：
式（13.4）仅需在积分 $\int_\Omega w(x)\frac{v(x - h e_k) - v(x)}{-h}\,dx$ 的第一项中作平移换元 $y = x - h e_k$（由 $\operatorname{supp} v \subset W$ 及 $|h| < \operatorname{dist}(W, \partial\Omega)$ 知平移后支集仍严格落在 $\Omega$ 内），即可合并得出。式（13.5）由加减中间项 $w(x+h e_k)\phi(x)$ 直接验证。

对于 **3(i)**，先设 $w \in C^\infty(\Omega) \cap H^1(\Omega)$。由微积分基本定理，对任意 $x \in W$ 有 $D_k^h w(x) = \int_0^1 \partial_{x_k} w(x + t h e_k)\,dt$。应用 Cauchy–Schwarz 不等式与 Fubini 定理交换积分次序：

$$\int_W |D_k^h w(x)|^2\,dx \le \int_0^1 \left( \int_W |\partial_{x_k} w(x + t h e_k)|^2\,dx \right) dt \le \int_0^1 \|\partial_{x_k} w\|_{L^2(\Omega)}^2\,dt = \|\partial_{x_k} w\|_{L^2(\Omega)}^2$$

再由第 11 章光滑函数在 $H^1$ 中的局部稠密性取极限，即证（13.6）对一般 $w \in H^1(\Omega)$ 成立。

对于最关键的 **3(ii)**，取一列步长 $h_m \to 0$。由于序列 $\{D_k^{h_m} w\}$ 在自反 Hilbert 空间 $L^2(W)$ 中按范数一致有界（$\le M$），由第 12 章 §12.1 所用的弱紧性原理（Banach–Alaoglu / Eberlein–Šmulian 定理），存在子列（仍记为 $h_m$）及极限函数 $g \in L^2(W)$，使得 $D_k^{h_m} w \rightharpoonup g$ 在 $L^2(W)$ 中弱收敛。任取光滑检验探针 $\varphi \in C_c^\infty(W)$，当 $|h_m|$ 充分小时应用伴随翻转律（13.4）：

$$\int_W g(x)\varphi(x)\,dx = \lim_{m\to\infty} \int_W \big(D_k^{h_m} w(x)\big)\varphi(x)\,dx = -\lim_{m\to\infty} \int_W w(x) D_k^{-h_m}\varphi(x)\,dx = -\int_W w(x)\partial_{x_k}\varphi(x)\,dx$$

其中最后一步利用了光滑函数的差商一致收敛于经典导数 $D_k^{-h_m}\varphi \to \partial_{x_k}\varphi$。按照弱导数定义，这恰恰说明 $g = \partial_{x_k} w$！最后由弱极限范数的下半连续性立得 $\|\partial_{x_k} w\|_{L^2(W)} = \|g\|_{L^2(W)} \le \liminf_{m\to\infty} \|D_k^{h_m} w\|_{L^2(W)} \le M$。$\blacksquare$

### 13.1.3 内部 $H^2_{\mathrm{loc}}$ 正则性定理与透明化证明

有了引理 13.1，我们立即可以攻克散度型椭圆方程的内部 $H^2$ 提升定理。

**定理 13.1（内部 $H^2$ 能量提升定理）** 设 $\Omega \subset \mathbb{R}^n$ 为开集，算子系数满足 $a^{ij} \in W^{1,\infty}_{\mathrm{loc}}(\Omega)$（例如 $C^1(\Omega)$）及一致椭圆条件（13.1），低阶系数 $b^i, c \in L^\infty_{\mathrm{loc}}(\Omega)$，源项 $f \in L^2_{\mathrm{loc}}(\Omega)$。若 $u \in H^1(\Omega)$ 是方程

$$-\sum_{i,j=1}^n \partial_{x_i}\big(a^{ij}(x)\partial_{x_j} u\big) + \sum_{i=1}^n b^i(x)\partial_{x_i} u + c(x) u = f(x) \quad \text{in } \Omega \tag{13.7}$$

的弱解（满足式 13.2），则必有 $u \in H^2_{\mathrm{loc}}(\Omega)$；且对任意紧包含开集 $V \Subset U \Subset \Omega$，存在仅依赖于 $(n, \theta, \Lambda, V, U, \|a^{ij}\|_{W^{1,\infty}(U)}, \|b^i, c\|_{L^\infty(U)})$ 的常数 $C > 0$，使得

$$\|u\|_{H^2(V)} \le C \big( \|f\|_{L^2(U)} + \|u\|_{L^2(U)} \big) \tag{13.8}$$

**【证明几何策略：为什么检验函数必须选 $-D_k^{-h}(\zeta^2 D_k^h u)$ 且截断函数必须取平方 $\zeta^2$？】**
在正式下笔运算之前，我们先看穿这个著名检验函数 $v = -D_k^{-h}\big(\zeta^2 D_k^h u\big)$ 每一层结构的必然性：
1. **合法性闭环**：因为 $u \in H^1(\Omega)$，有限步长平移不损失导数，故 $D_k^h u \in H^1_{\mathrm{loc}}(\Omega)$；乘上紧支光滑帽函数 $\zeta^2 \in C_c^\infty(W)$ 后支集严格缩入内部；再做一次反向有限步长差商 $-D_k^{-h}$，当 $|h|$ 足够小时 $v$ 依然属于 $H^1_0(\Omega)$，完全合法地代入弱形式（13.2），彻底打破了“先有二阶导数才能测二阶导数”的逻辑死锁！
2. **为什么是 $\zeta^2$ 而不是一次幂 $\zeta$？** 当外层偏导数 $\partial_{x_i}$ 落到 $\zeta^2 D_k^h u$ 上时，主项给出 $\zeta^2 D_k^h \partial_{x_i} u$，在椭圆强制性下产出带权重的主能量 $\theta \int \zeta^2 |D_k^h \nabla u|^2\,dx$；而导数落到截断帽函数上产生的交叉余项为 $2\zeta(\partial_{x_i}\zeta) D_k^h u$。注意这里**恰好保留了一个因子 $\zeta$**！在乘以高阶项 $D_k^h \nabla u$ 时，我们可以将其配对成 $\big(\zeta |D_k^h \nabla u|\big) \cdot \big(|\nabla\zeta| |D_k^h u|\big)$，用带小参数 $\varepsilon$ 的 Young 不等式把 $\varepsilon \int \zeta^2 |D_k^h \nabla u|^2\,dx$ 分毫不差地吞回左侧主能量中！倘若当初只乘一次幂 $\zeta$，交叉项就没有 $\zeta$ 护体，在帽函数边缘 $\zeta \to 0$ 处将永远无法被主项吸收！

**证明**：
在 $V \Subset U$ 之间插入一个中间开集 $W$，使 $V \Subset W \Subset U \Subset \Omega$。再取更精细的过渡开集 $W_1$ 使 $V \Subset W_1 \Subset W$，并选取光滑截断帽函数 $\zeta \in C_c^\infty(W_1)$，满足 $0 \le \zeta \le 1$，在 $V$ 上 $\zeta \equiv 1$，且 $|\nabla\zeta| \le C(V, W_1)$。

**第一步：将低阶项打包归入有效源项。**
记 $\tilde{f} := f - \sum_{i=1}^n b^i \partial_{x_i} u - c u$。由于 $u \in H^1(\Omega)$ 且 $b^i, c \in L^\infty(W)$，$f \in L^2(W)$，立知 $\tilde{f} \in L^2(W)$ 且

$$\|\tilde{f}\|_{L^2(W)} \le \|f\|_{L^2(W)} + C\big(\|\nabla u\|_{L^2(W)} + \|u\|_{L^2(W)}\big) \tag{13.9}$$

此时弱形式（13.2）简化为：对一切 $v \in H^1_0(\Omega)$，有 $\sum_{i,j=1}^n \int_\Omega a^{ij}\partial_{x_j} u \partial_{x_i} v\,dx = \int_\Omega \tilde{f} v\,dx$。

**第二步：代入差商探针并剥离主椭圆能量。**
固定方向 $k \in \{1,\dots,n\}$，对任意满足 $0 < |h| < \frac{1}{2}\min\{\operatorname{dist}(W_1, \partial W), \operatorname{dist}(W, \partial U)\}$ 的步长 $h$，取

$$v := -D_k^{-h}\big(\zeta^2 D_k^h u\big) \in H^1_0(W) \subset H^1_0(\Omega)$$

因有限差商与弱偏导数可交换（$\partial_{x_i} D_k^{-h} = D_k^{-h} \partial_{x_i}$），对弱形式左端 $I_{\mathrm{LHS}}$ 应用引理 13.1(1) 的伴随翻转律（13.4），将 $-D_k^{-h}$ 翻转到 $a^{ij}\partial_{x_j} u$ 身上变为 $+D_k^h$：

$$I_{\mathrm{LHS}} = \sum_{i,j=1}^n \int_W D_k^h\big(a^{ij}\partial_{x_j} u\big)\, \partial_{x_i}\big(\zeta^2 D_k^h u\big)\,dx$$

记平移系数 $a^{ij,h}(x) := a^{ij}(x + h e_k)$。应用离散 Leibniz 乘积法则（13.5）展开 $D_k^h(a^{ij}\partial_{x_j} u) = a^{ij,h} D_k^h \partial_{x_j} u + (D_k^h a^{ij})\partial_{x_j} u$，同时展开 $\partial_{x_i}(\zeta^2 D_k^h u) = \zeta^2 D_k^h \partial_{x_i} u + 2\zeta(\partial_{x_i}\zeta) D_k^h u$，可将 $I_{\mathrm{LHS}} = J_1 + J_2$ 拆分为主项与交换/截断余项：

$$J_1 := \sum_{i,j=1}^n \int_W \zeta^2 a^{ij,h}(x) \big(D_k^h \partial_{x_j} u\big) \big(D_k^h \partial_{x_i} u\big)\,dx \ge \theta \int_W \zeta^2 |D_k^h \nabla u|^2\,dx \tag{13.10}$$

而余项 $J_2$ 包含其余三组乘积：

$$J_2 = \sum_{i,j=1}^n \int_W \Big[ \zeta^2 (D_k^h a^{ij}) (\partial_{x_j} u)(D_k^h \partial_{x_i} u) + 2\zeta(\partial_{x_i}\zeta) a^{ij,h} (D_k^h \partial_{x_j} u)(D_k^h u) + 2\zeta(\partial_{x_i}\zeta)(D_k^h a^{ij})(\partial_{x_j} u)(D_k^h u) \Big] dx$$

注意此处**系数可微性假设 $a^{ij} \in W^{1,\infty}(W)$ 发挥了生死攸关的作用**：它保证差商一致有界 $|D_k^h a^{ij}(x)| \le \|\nabla a^{ij}\|_{L^\infty(W)} \le C$！结合 $|a^{ij,h}| \le \Lambda$，将含高阶差商 $D_k^h \nabla u$ 的因子全部与一个 $\zeta$ 捆绑，利用带参数 Young 不等式 $A B \le \varepsilon A^2 + \frac{1}{4\varepsilon} B^2$（取 $\varepsilon$ 使首项系数恰好为 $\frac{\theta}{4}$）：

$$|J_2| \le \frac{\theta}{4} \int_W \zeta^2 |D_k^h \nabla u|^2\,dx + C \int_{W_1} \big( |\nabla u|^2 + |D_k^h u|^2 \big)\,dx \le \frac{\theta}{4} \int_W \zeta^2 |D_k^h \nabla u|^2\,dx + C \|\nabla u\|_{L^2(W)}^2 \tag{13.11}$$

其中最后一步对 $\|D_k^h u\|_{L^2(W_1)}$ 直接调用了引理 13.1(3i)。

**第三步：估计右端源项积分并完成吸收。**
对于弱形式右端 $I_{\mathrm{RHS}} = -\int_W \tilde{f}\, D_k^{-h}(\zeta^2 D_k^h u)\,dx$，注意括号内的 $\zeta^2 D_k^h u$ 本身属于 $H^1_0(W_1)$，对其应用引理 13.1(3i) 的正向控制 $\|D_k^{-h} w\|_{L^2(W)} \le \|\partial_{x_k} w\|_{L^2(W_1)}$：

$$\begin{aligned}
|I_{\mathrm{RHS}}| &\le \|\tilde{f}\|_{L^2(W)} \big\| D_k^{-h}(\zeta^2 D_k^h u) \big\|_{L^2(W)} \le \|\tilde{f}\|_{L^2(W)} \big\| \partial_{x_k}(\zeta^2 D_k^h u) \big\|_{L^2(W_1)} \\
&\le \|\tilde{f}\|_{L^2(W)} \Big( \|\zeta D_k^h \nabla u\|_{L^2(W)} + 2\|\nabla\zeta\|_{L^\infty} \|D_k^h u\|_{L^2(W_1)} \Big) \\
&\le \frac{\theta}{4} \int_W \zeta^2 |D_k^h \nabla u|^2\,dx + C \big( \|\tilde{f}\|_{L^2(W)}^2 + \|\nabla u\|_{L^2(W)}^2 \big)
\end{aligned} \tag{13.12}$$

联立 $J_1 \le |J_2| + |I_{\mathrm{RHS}}|$，将式（13.11）与（13.12）中的两个 $\frac{\theta}{4}\int_W \zeta^2 |D_k^h \nabla u|^2\,dx$ 移至左端与（13.10）合并，利用 $V$ 上 $\zeta \equiv 1$ 及式（13.9），得到对一切充分小的 $h \neq 0$ 一致成立的能量上界：

$$\frac{\theta}{2} \int_V |D_k^h \nabla u|^2\,dx \le \frac{\theta}{2} \int_W \zeta^2 |D_k^h \nabla u|^2\,dx \le C \big( \|f\|_{L^2(W)}^2 + \|u\|_{H^1(W)}^2 \big)$$

对 $\nabla u$ 的每一个分量应用引理 13.1(3ii) 令 $h \to 0$，立即证得 $\partial_{x_k}\nabla u \in L^2(V)\ (\forall k=1,\dots,n)$，即 $u \in H^2(V)$ 且 $\|u\|_{H^2(V)} \le C(\|f\|_{L^2(W)} + \|u\|_{H^1(W)})$！

**第四步：用 Caccioppoli 内部一阶能量截断消去右端的 $\|\nabla u\|_{L^2(W)}$。**
为了得到式（13.8）纯由 $\|u\|_{L^2(U)}$ 控制的更强估计，再取光滑帽函数 $\eta \in C_c^\infty(U)$ 使 $\eta \equiv 1$ 于 $W$，将 $v = \eta^2 u \in H^1_0(U)$ 代入原弱形式（13.2）：

$$\theta \int_U \eta^2 |\nabla u|^2\,dx \le \sum_{i,j=1}^n \int_U \eta^2 a^{ij}\partial_{x_j} u \partial_{x_i} u\,dx = -2\sum_{i,j=1}^n \int_U \eta u a^{ij}\partial_{x_j} u \partial_{x_i}\eta\,dx + \int_U \big(f - b^i\partial_{x_i} u - c u\big)\eta^2 u\,dx$$

同样用 Young 不等式将右端所有含 $\eta |\nabla u|$ 的项以 $\frac{\theta}{2}\int_U \eta^2 |\nabla u|^2\,dx$ 吸收至左端，即得 $\|\nabla u\|_{L^2(W)} \le C(\|f\|_{L^2(U)} + \|u\|_{L^2(U)})$。代回第三步不等式即完美导出式（13.8）。$\blacksquare$

### 13.1.4 边界拉直几何（Flattening the Boundary）与自举阶梯（Bootstrap Ladder）

内部光滑了，边界 $\partial\Omega$ 附近呢？对于齐次 Dirichlet 边值问题 $L u = f$ 于 $\Omega$，$u \in H^1_0(\Omega)$（即在迹意义下 $u|_{\partial\Omega} = 0$，参见第 11 章 §11.3 迹定理），解能否直到边界都保持在全局 $H^2(\Omega)$ 中？

首先必须敲响**区域几何的警钟**：在第 5 章 §5.1（楔形角域避雷针电场奇点）中我们已经看到，在带有内凹折角 $\theta_0 = \frac{3\pi}{2} > \pi$ 的二维 L 形区域上，调和函数 $u(r,\varphi) = r^{2/3}\sin(\frac{2}{3}\varphi)$ 满足 $-\Delta u = 0 \in C^\infty$ 且在折角边上取零值，$u \in H^1$ 能量有限，但其二阶导数 $|D^2 u| \sim r^{-4/3}$ 满足 $\int_0^1 (r^{-4/3})^2 r\,dr = \int_0^1 r^{-5/3}\,dr = +\infty$，**彻底跌出了 $H^2(\Omega)$**！因此，要想获得全局 $H^2(\Omega)$ 正则性，边界 $\partial\Omega$ 绝不能有向内刺入的凹尖角（通常要求边界光滑 $\partial\Omega \in C^2$，或区域为凸集）。

当 $\partial\Omega \in C^2$ 时，任取边界点 $x_0 \in \partial\Omega$，存在局部保体积 $C^2$ 微分同胚**边界拉直映射** $y = \Phi(x) = (y_1, \dots, y_{n-1}, y_n)$，将邻域 $\Omega \cap B_\rho(x_0)$ 展平为上半球 $B^+_R := \{y \in B_R(0) : y_n > 0\}$，并将弯曲边界片 $\partial\Omega \cap B_\rho(x_0)$ 精确压平到水平超平面 $\{y_n = 0\}$ 上（单位外法向 $\boldsymbol{\nu}$ 对应 $-e_n$ 方向）。在拉直坐标 $y$ 下，散度型椭圆方程保持形式不变且依然一致椭圆，边界条件变为 $u(y', 0) = 0$。

此时，**切向与法向展现出截然不同的几何命运**：
1. **切向自由滑动（先拿下 $n^2 - 1$ 个二阶导数！）**：对于前 $n - 1$ 个水平切向方向 $k \in \{1, \dots, n-1\}$，平移映射 $(y', y_n) \mapsto (y' + h e_k, y_n)$ **始终沿着平坦边界 $\{y_n = 0\}$ 平行滑动，绝不会跨出上半球进入外部无定义区**！更妙的是，既然 $u$ 在 $\{y_n = 0\}$ 上迹为零，其切向差商 $D_k^h u$ 在 $\{y_n = 0\}$ 上迹依然恒为零！从而检验函数 $v = -D_k^{-h}(\zeta^2 D_k^h u)$ 在底面 $\{y_n = 0\}$ 上天然归零，合法属于 $H^1_0(B^+_R)$！原封不动照搬定理 13.1 的差商机器，我们瞬间证明了**除纯法向二阶导数之外的所有切向及切-法混合二阶弱导数皆属于 $L^2$**：
   $$\partial_{y_k y_j}^2 u \in L^2(B^+_{R/2}), \qquad \forall\, k \in \{1, \dots, n-1\},\ j \in \{1, \dots, n\} \tag{13.13}$$
2. **代数反解最后一块拼图——纯法向二阶导数 $\partial_{y_n}^2 u$**：为什么唯独 $k = n$ 不能用差商法？因为沿法向 $e_n$ 平移 $u(y', y_n - h)$ 会一脚踩进区域外部 $y_n < 0$，破坏零边界条件！但请看：在 $n \times n$ 的 Hessian 矩阵 $D^2_y u$ 中，$n^2 - 1$ 个元素都已经在 $L^2(B^+_{R/2})$ 里了，只剩右下角孤零零的一个 $\partial_{y_n}^2 u$！将拉直后的方程（13.7）利用乘积法则在分布空间 $\mathcal{D}'(B^+_{R/2})$ 中展开，单独把 $(i,j) = (n,n)$ 项留在左端，其余已知属于 $L^2$ 的全部项移到右端：
   $$-a^{nn}(y)\,\partial_{y_n}^2 u = f + \sum_{(i,j)\neq(n,n)} a^{ij}\partial_{y_i y_j}^2 u + \sum_{i,j=1}^n (\partial_{y_i} a^{ij})\partial_{y_j} u - \sum_{i=1}^n b^i \partial_{y_i} u - c u \in L^2(B^+_{R/2}) \tag{13.14}$$
   在一致椭圆条件（13.1）中代入法向单位向量 $\xi = e_n$，立即得到 $a^{nn}(y) = \sum_{i,j} a^{ij}(y) e_n^i e_n^j \ge \theta |e_n|^2 = \theta > 0$（几何意义：椭圆算子的任何超平面边界都是**非特征超曲面**，回顾第 4 章 §4.4 Cauchy–Kovalevskaya 定理！）。直接将式（13.14）两边同除以严格远离零的 $-a^{nn}(y)$，最后的堡垒 $\partial_{y_n}^2 u \in L^2(B^+_{R/2})$ 不费吹灰之力宣告攻克！

利用紧致集 $\bar{\Omega}$ 的有限开球覆盖（内部球 + 拉直边界球）与单位分解，并对导数阶数 $m \in \mathbb{N}_0$ 施以数学归纳法（一旦 $u \in H^2$，对原方程求一次实偏导 $\partial_{x_\ell}$ 得到关于 $\partial_{x_\ell} u$ 的新椭圆方程，再次启动 $H^2$ 提升即可获 $H^3$，周而复始！），我们便登上了完整的椭圆能量自举阶梯：

**定理 13.2（全局高阶 $H^{m+2}$ 正则性与 $C^\infty$ 光滑自举阶梯）** 设 $\Omega \subset \mathbb{R}^n$ 为有界开集，$m \in \mathbb{N}_0$。若系数满足 $a^{ij} \in C^{m+1}(\bar{\Omega})$，$b^i, c \in C^m(\bar{\Omega})$，边界光滑度 $\partial\Omega \in C^{m+2}$，且源项 $f \in H^m(\Omega)$，则齐次 Dirichlet 边值问题 $L u = f\ (u \in H^1_0(\Omega))$ 的弱解必满足 $u \in H^{m+2}(\Omega)$，且成立全局能量估计：

$$\|u\|_{H^{m+2}(\Omega)} \le C \big( \|f\|_{H^m(\Omega)} + \|u\|_{L^2(\Omega)} \big) \tag{13.15}$$

特别地（若 $L$ 满足可逆性则由 $\|u\|_{L^2} \le C\|f\|_{L^2}$ 可删去右端 $\|u\|_{L^2}$ 项），若系数、边界 $\partial\Omega$ 与源项 $f$ 皆为 $C^\infty$ 光滑，则 $u \in \bigcap_{m=1}^\infty H^m(\Omega)$；结合第 11 章 §11.2 的 **Morrey 超临界嵌入定理**（当 $m > k + \frac{n}{2}$ 时 $H^m(\Omega) \hookrightarrow C^k(\bar{\Omega})$），弱解自动成为经典无穷阶光滑函数 $u \in C^\infty(\bar{\Omega})$！

> **【几何透视：非线性 PDE 中的“拔着头发离开地球”——自举阶梯（Bootstrap）】**
> 定理 13.2 的归纳机制在半线性椭圆方程中展现出惊人的“正反馈雪崩效应”。以第 11 章次临界幂次非线性泊松方程 $-\Delta u = |u|^{p-1} u$（其中 $n \ge 3$，$1 < p < \frac{n+2}{n-2} = 2^* - 1$ 严格位于 Sobolev 标度罗盘临界红线下方）为例：最初变分法只给你 $u \in H^1_0(\Omega)$。
> 1. 由 Sobolev 嵌入，$u \in L^{2^*}(\Omega)$（$2^* = \frac{2n}{n-2}$）；
> 2. 于是右端非线性源项 $f(u) = |u|^{p-1} u$ 自动落入 $L^{q_0}(\Omega)$，其中 $q_0 = \frac{2^*}{p}$；
> 3. 调用下一节将建立的椭圆 $W^{2, q_0}$ 正则性（定理 13.4），解的光滑度瞬间跃升至 $u \in W^{2, q_0}(\Omega)$；
> 4. 因为 $p < \frac{n+2}{n-2}$ 严格次临界，计算新 Sobolev 嵌入指标发现 $W^{2, q_0} \hookrightarrow L^{r_1}$ 中的可积指数 $r_1$ 比原来的 $2^*$ **严格增长了一截**！代回右端又使 $f(u)$ 更可积，再升二阶导数……如此沿标度罗盘反复弹跳有限步后，$q_k$ 必一跃跨过超维数门槛 $q_k > \frac{n}{2}$，将 $u$ 送入 $C^{0,\gamma} \to C^{2,\gamma} \to C^\infty$！相反，一旦 $p = \frac{n+2}{n-2}$ 精准踩在临界红线上（如第 24 章 §24.2 的 Yamabe 方程！），计算会发现 $r_1 = 2^*$ **原地踏步、增益归零**，自举阶梯瞬间卡死——这正是临界几何 PDE 需要全新工具的根本原因！

![图 13.1：离散差商平移探针、光滑截断帽函数 $\zeta^2(x)$ 与边界拉直切向/法向解耦几何](./img/fig_13_1.png)

*图 13.1：椭圆 $H^2 \to C^\infty$ 能量自举阶梯的三大几何支点。(a) 光滑截断帽平方 $\zeta^2(x)$ 隔绝边界干扰，使有限步长差商探针 $D_k^h u$ 合法测试弱形式；(b) 边界拉直坐标下切向差商沿 $\{y_n = 0\}$ 自由平移保持零迹，唯一缺失的纯法向导数 $\partial_{y_n}^2 u$ 由一致椭圆主项 $a^{nn} \ge \theta > 0$ 代数反解；(c) 次临界半线性椭圆方程在 Sobolev 罗盘上的自举跃升轨迹。*

---

## 13.2 Schauder $C^{2,\gamma}$ 正则性与 Calderón–Zygmund $W^{2,p}$ 奇异积分直觉

### 13.2.1 经典空间的崩塌：为什么连续电荷密度 $f \in C^0$ 激发出无界二阶导数 $u \notin C^2$？

在 §13.1 中，我们借助积分意义下的 $L^2$ 能量空间攀上了高阶导数阶梯。然而，一位坚守十九世纪经典微积分的物理学家很自然会提出一个看似天经地义的猜想：

*“既然静电场泊松方程写作 $-\Delta u = f$，如果我在实验室里布置一团**逐点连续**的电荷密度 $f \in C^0(\bar{\Omega})$，那么解出的电势 $u$ 理所应当拥有逐点连续的二阶偏导数 $u \in C^2(\Omega)$ 吧？毕竟在一维空间 $-u''(x) = f(x)$ 中，$f$ 连续显然等价于 $u''$ 连续！”*

令人震惊的真相是：**只要空间维数 $n \ge 2$，这个猜想彻底错误！**

为什么一维成立而二维立即崩塌？因为在一维中拉普拉斯算子只有孤立的一项 $\partial_x^2 u$；而在二维及以上空间中，$\Delta u = \partial_{x_1}^2 u + \partial_{x_2}^2 u$ 只是 Hessian 矩阵 $D^2 u$ 对角线主曲率的**代数和**！完全可能发生这样一幕几何奇观：曲面沿 $x_1$ 方向的主曲率在原点冲向 $+\infty$，同时沿正交 $x_2$ 方向的主曲率以几乎对称的速率冲向 $-\infty$，两股无穷大曲率在相加求迹时**正负精确对冲抵消**，留下一项在原点连续归零的温和源项 $\Delta u \in C^0$！

下面我们亲手构造并严格验证这个著名的**二维调和对数扭曲马鞍反例**——无需任何高深工具，六行微积分求导便能击碎整数阶 $C^k$ 空间的百年迷梦。

**命题 13.1（连续源项非 $C^2$ 解反例：$f \in C^0 \not\Rightarrow u \in C^2$）** 在二维小圆盘 $\Omega = B_{e^{-2}}(0) \subset \mathbb{R}^2$ 上，记径向距离 $r = |x| = \sqrt{x_1^2 + x_2^2}$，定义函数

$$u(x_1, x_2) := \begin{cases} (x_1^2 - x_2^2) \ln(-\ln r), & 0 < r < e^{-2}, \\ 0, & x = (0, 0). \end{cases} \tag{13.16}$$

则 $u \in C^1(\bar{\Omega}) \cap C^\infty(\bar{\Omega} \setminus \{0\})$，其负拉普拉斯源项 $f(x) := -\Delta u(x)$（在原点延拓为 $f(0) = 0$）在全闭圆盘上**一致连续**（$f \in C^0(\bar{\Omega})$），但 $u$ 的纯二阶偏导数在原点无界发散：沿正 $x_1$ 轴趋近原点时 $\partial_{x_1}^2 u(r, 0) \to +\infty$，$\partial_{x_2}^2 u(r, 0) \to -\infty$，故 **$u \notin C^2(\Omega)$（甚至 $D^2 u \notin L^\infty_{\mathrm{loc}}(\Omega)$）**！

**证明**：
记二阶齐次四极马鞍多项式 $P(x) := x_1^2 - x_2^2$，对数缓增因子 $g(r) := \ln L(r)$，其中 $L(r) := -\ln r > 2$（因 $0 < r < e^{-2}$）。首先注意 $P(x)$ 本身是调和多项式（$\Delta P = 2 - 2 = 0$），且满足欧拉齐次恒等式 $x \cdot \nabla P(x) = 2x_1^2 - 2x_2^2 = 2 P(x)$。

当 $r \downarrow 0$ 时，$|u(x)| \le r^2 \ln(-\ln r) \to 0$；对 $x \neq 0$ 求一阶梯度，利用 $g'(r) = -\frac{1}{r L}$ 得 $|\nabla u(x)| \le 2r \ln L + r^2 \cdot \frac{1}{r L} \to 0$，故置 $\nabla u(0) = \mathbf{0}$ 后确有 $u \in C^1(\bar{\Omega})$。

接着在 $0 < r < e^{-2}$ 上精确计算 $\Delta u = \Delta(P g)$。利用乘积拉普拉斯公式 $\Delta(P g) = (\Delta P) g + 2\nabla P \cdot \nabla g + P \Delta g$，注意 $\nabla g(r) = g'(r)\frac{x}{r}$ 以及二维径向公式 $\Delta g(r) = g''(r) + \frac{1}{r}g'(r)$：

$$\Delta u(x) = 0 + \frac{2 g'(r)}{r}(x \cdot \nabla P) + P(x)\left(g''(r) + \frac{1}{r}g'(r)\right) = P(x)\left(g''(r) + \frac{5}{r}g'(r)\right)$$

对 $g'(r) = -(r L)^{-1}$ 再求一次导数：$g''(r) = (r L)^{-2}(L + r(-r^{-1})) = \frac{1}{r^2 L} - \frac{1}{r^2 L^2}$。代回上式：

$$f(x) = -\Delta u(x) = (x_1^2 - x_2^2)\left( \frac{4}{r^2 (-\ln r)} + \frac{1}{r^2 (-\ln r)^2} \right), \qquad 0 < r < e^{-2} \tag{13.17}$$

奇迹出现了！在式（13.17）中，分子马鞍因子满足 $|x_1^2 - x_2^2| \le r^2$，**恰好将分母中致命的 $r^2$ 完全约掉**，仅剩下分母里的对数因子 $-\ln r \to +\infty$：

$$|f(x)| \le \frac{4}{-\ln |x|} + \frac{1}{(-\ln |x|)^2} \longrightarrow 0 \qquad (|x| \downarrow 0)$$

因此置 $f(0) = 0$ 后，$f \in C^0(\bar{\Omega})$ 在包含原点的整个圆盘上连续（且不难验证在分布意义下 $-\Delta u = f$ 跨原点无点源残差，因为 $\nabla u$ 在原点连续归零）！

然而，让我们沿着正横轴射线 $x = (r, 0)\ (r \downarrow 0)$ 单独考察 $\partial_{x_1}^2 u(r, 0)$！由于在直线 $x_2 = 0$ 上恒有 $u(r, 0) = r^2 \ln(-\ln r)$，直接对 $r$ 求两次导数：

$$\partial_{x_1}^2 u(r, 0) = \frac{d^2}{dr^2}\big(r^2 \ln L\big) = \frac{d}{dr}\left(2r \ln L - \frac{r}{L}\right) = 2\ln(-\ln r) - \frac{3}{-\ln r} - \frac{1}{(-\ln r)^2} \longrightarrow +\infty \quad (r \downarrow 0) \tag{13.18}$$

与此同时，由 $\partial_{x_1}^2 u(r,0) + \partial_{x_2}^2 u(r,0) = -f(r,0) = -\frac{4}{-\ln r} - \frac{1}{(-\ln r)^2}$，立即反解出正交方向的纯二阶导数：

$$\partial_{x_2}^2 u(r, 0) = -2\ln(-\ln r) - \frac{1}{-\ln r} \longrightarrow -\infty \quad (r \downarrow 0) \tag{13.19}$$

两股双对数量级的相反弯曲在原点撕裂了 Hessian 矩阵 $D^2 u$，却在相加为拉普拉斯时悄无声息地湮灭为连续函数！$\blacksquare$

![图 13.2：二维调和对数扭曲马鞍反例——连续拉普拉斯源下的曲率对冲发散与 Hölder 门槛](./img/fig_13_2.png)

*图 13.2：二维调和对数扭曲马鞍反例（命题 13.1）。(a) 四极马鞍因子 $(x_1^2 - x_2^2)$ 调制双对数因子生成的 $C^1$ 曲面；(b) 沿 $x_1$ 轴趋近原点时，两个正交纯二阶导数 $\partial_{x_1}^2 u$ 与 $\partial_{x_2}^2 u$ 呈双对数反向发散至 $\pm\infty$，但其代数和 $\Delta u$ 却连续归零，直观揭示为何 $f \in C^0 \not\Rightarrow u \in C^2$ 以及引入分数阶 Hölder 空间 $C^{0,\gamma}$ 的必然性。*

### 13.2.2 Korn–Schauder 切空间“冻结常系数”摄动法与 $C^{2,\gamma}$ 先验估计

命题 13.1 给了我们一记清醒的当头棒喝：问题出在哪里？请审视反例源项（13.17）在原点附近的连续模：$|f(x) - f(0)| \sim \frac{1}{-\ln|x|}$。它虽然趋于零，但衰减得**实在太慢了**——以至于径向奇异积分 $\int_0^\delta \frac{\omega_f(r)}{r}\,dr \sim \int_0^\delta \frac{dr}{r(-\ln r)} = +\infty$ 发散（违反了 Dini 可积条件）！

回顾第 5 章 §5.3（基本解牛顿势与奇异积分初探），全空间常系数泊松方程 $-\Delta u = f$ 的解由牛顿势卷积 $u = \Phi * f$ 给出。当我们将两个偏导数 $\partial_{x_i x_j}^2$ 直接打在核函数 $\Phi(x-y)$ 上时，奇异积分核

$$K_{ij}(z) := \partial_{z_i z_j}^2 \Phi(z) = \frac{1}{\omega_n} \frac{n z_i z_j - \delta_{ij}|z|^2}{|z|^{n+2}}, \qquad z = x - y \neq 0 \tag{13.20}$$

恰好具备两条决定生死的核心几何性质：
1. **临界齐次标度阶 $-n$**：$|K_{ij}(z)| \lesssim |z|^{-n}$ 恰好踩在 $n$ 维球坐标体积元 $r^{n-1}\,dr$ 可积性的刀锋边缘（$\int_0^R r^{-n} \cdot r^{n-1}\,dr = \int_0^R \frac{dr}{r} = +\infty$ 对数发散！这正是仅靠有界连续模 $\|f\|_{C^0}$ 无法控制 $\|D^2 u\|_{C^0}$ 的根源）。
2. **任意球面上的零均值四极抵消**：在任何球面 $\partial B_r(0)$ 上，由对称性 $\fint_{\partial B_r} z_i z_j\,dS = \frac{r^2}{n}\delta_{ij}$，分子积分恒等于零：
   $$\int_{\partial B_r(0)} K_{ij}(z)\,dS(z) = 0, \qquad \forall\, r > 0 \tag{13.21}$$

正是这条球面零均值性质，允许我们在主值奇异积分中**免费减去中心点值 $f(x)$**：

$$\partial_{x_i x_j}^2 u(x) = -\frac{\delta_{ij}}{n} f(x) + \lim_{\varepsilon \downarrow 0} \int_{|x-y| > \varepsilon} K_{ij}(x - y)\big[ f(y) - f(x) \big]\,dy \tag{13.22}$$

现在，阿图尔·科恩（Arthur Korn, 1909）与尤利乌什·绍德尔（Juliusz Schauder, 1934）引入了**分数阶 Hölder 空间 $C^{k,\gamma}(\bar{\Omega})$**（根据全局符号契约，Hölder 指数统一记为 $\gamma \in (0, 1)$，半范数记为 $[f]_{C^{0,\gamma}(\Omega)} := \sup_{x \neq y \in \Omega} \frac{|f(x) - f(y)|}{|x - y|^\gamma}$）。一旦源项具备幂律连续模 $|f(y) - f(x)| \le [f]_{C^{0,\gamma}} |x - y|^\gamma$，立刻在短程与长程两端同时创造奇迹：
- **紫外（短程 $y \to x$）正则化**：只要 **$\gamma > 0$**，被积函数奇性从不可积的 $|x-y|^{-n}$ 降级为可积的 $|x-y|^{-n+\gamma}$（$\int_0^R r^{\gamma - 1}\,dr = \frac{R^\gamma}{\gamma} < \infty$），彻底斩断了对数发散！
- **红外（长程差分比较）闭合性**：当我们进一步比较两点 $x_1, x_2$（间距 $\delta = |x_1 - x_2|$）处的二阶导数之差 $|\partial_{x_i x_j}^2 u(x_1) - \partial_{x_i x_j}^2 u(x_2)|$ 时，以 $2\delta$ 为半径分割积分域：内球 $|y - x_1| < 2\delta$ 贡献 $O\big(\int_0^{2\delta} r^{\gamma - 1}\,dr\big) = O(\delta^\gamma)$；而在外域 $|y - x_1| \ge 2\delta$ 上，核梯度满足 $|\nabla K_{ij}(z)| \lesssim |z|^{-n-1}$，故 $|K_{ij}(x_1 - y) - K_{ij}(x_2 - y)| \lesssim \delta |x_1 - y|^{-n-1}$，乘上 $|f(y) - f(x_1)| \lesssim |x_1 - y|^\gamma$ 后积分给出
  $$\delta [f]_{C^{0,\gamma}} \int_{2\delta}^\infty r^{-n-1 + \gamma} \cdot r^{n-1}\,dr = \delta [f]_{C^{0,\gamma}} \int_{2\delta}^\infty r^{\gamma - 2}\,dr = \frac{2^{\gamma-1}}{1 - \gamma} [f]_{C^{0,\gamma}}\, \delta^\gamma$$
  请看最后一个积分 $\int_{2\delta}^\infty r^{\gamma - 2}\,dr$！它收敛当且仅当 **$\gamma < 1$**！（这同时解释了为什么端点 Lipschitz 空间 $\gamma = 1$ 依然不封闭：$f \in C^{0,1} \not\Rightarrow u \in C^{2,1}$！）。一举两得：当且仅当 **$0 < \gamma < 1$** 时，常系数拉普拉斯逆算子精准实现 $C^{0,\gamma} \to C^{2,\gamma}$ 的同构闭合！

接下来，面对一般变系数**非散度型**椭圆方程

$$L u := -\sum_{i,j=1}^n a^{ij}(x)\partial_{x_i x_j}^2 u + \sum_{i=1}^n b^i(x)\partial_{x_i} u + c(x) u = f(x) \quad \text{in } \Omega \tag{13.23}$$

其中 $a^{ij}, b^i, c, f \in C^{0,\gamma}(\bar{\Omega})\ (0 < \gamma < 1)$（注意：此处 $a^{ij}$ **没有一阶导数**，根本无法改写为 §13.1 的散度形式！），Schauder 祭出了媲美黎曼几何切空间近似的**局部“冻结常系数”摄动放大镜（Freezing Coefficients）**：

> **【几何透视：黎曼流形切空间近似与微尺度幂律吞噬】**
> 就像在弯曲黎曼流形 $(M, g)$ 上任取一点 $x_0$，只要将显微镜放大到极小半径 $r \ll 1$ 的测地球 $B_r(x_0)$ 内，弯曲度量 $g_{ij}(x)$ 就几乎等同于切空间 $T_{x_0}M$ 上的常系数欧氏度量 $g_{ij}(x_0)$，其偏离误差按幂律 $|g_{ij}(x) - g_{ij}(x_0)| \le [g]_{C^{0,\gamma}} r^\gamma \to 0$ 迅速坍缩！同理，在小球 $B_r(x_0)$ 内将式（13.23）改写为以 $x_0$ 处常矩阵冻结的主算子加上小摄动右端：
> $$L_{x_0} u := -\sum_{i,j=1}^n a^{ij}(x_0)\partial_{x_i x_j}^2 u = \sum_{i,j=1}^n \big(a^{ij}(x) - a^{ij}(x_0)\big)\partial_{x_i x_j}^2 u - \sum_{i=1}^n b^i\partial_{x_i} u - c u + f \tag{13.24}$$
> 左端 $L_{x_0}$ 经正定矩阵线性换元 $A(x_0)^{-1/2} x$ 后就是纯粹的常系数拉普拉斯算子 $-\Delta$！对乘积摄动项计算 $B_r(x_0)$ 上的 $C^{0,\gamma}$ 半范数：
> $$\big[\big(a^{ij}(\cdot) - a^{ij}(x_0)\big)\partial_{x_i x_j}^2 u\big]_{C^{0,\gamma}(B_r)} \le \underbrace{\|a^{ij} - a^{ij}(x_0)\|_{L^\infty(B_r)}}_{\le [a^{ij}]_{C^{0,\gamma}} r^\gamma !}\, [D^2 u]_{C^{0,\gamma}(B_r)} + [a^{ij}]_{C^{0,\gamma}} \|D^2 u\|_{L^\infty(B_r)}$$
> 看清这两项的尺度等级：最高阶半范数 $[D^2 u]_{C^{0,\gamma}(B_r)}$ 前面挂着一个小因子 $[a^{ij}]_{C^{0,\gamma}} r^\gamma$——只需把观测球半径 $r = r_0$ 选得足够小使 $C [a]_{C^{0,\gamma}} r_0^\gamma \le \frac{1}{2}$，这一最高阶未知量就能直接被左端常系数估计吞并！而剩下的 $\|D^2 u\|_{L^\infty}$、$\|\nabla u\|_{C^{0,\gamma}}$ 统统是比 $[D^2 u]_{C^{0,\gamma}}$ 低至少 $\gamma$ 阶的次要量，利用紧插值不等式 $\|D^2 u\|_{L^\infty} \le \varepsilon [D^2 u]_{C^{0,\gamma}} + C_\varepsilon \|u\|_{C^0}$ 亦可悉数吸收！

结合第 5 章极值原理（当 $c(x) \ge 0$ 时直接控制最低阶项 $\|u\|_{C^0(\bar{\Omega})}$）以及连接 $L_0 = -\Delta$ 与 $L_1 = L$ 的**算子参数连续性方法（Method of Continuity：$L_t = (1-t)(-\Delta) + t L,\ t \in [0,1]$）**，我们便抵达了经典椭圆理论的基石：

**定理 13.3（Schauder 全局 $C^{2,\gamma}$ 先验估计与经典可解性定理）** 设 $\Omega \subset \mathbb{R}^n$ 为有界开集，$\gamma \in (0, 1)$，$\partial\Omega \in C^{2,\gamma}$。设算子 $L$（式 13.23）满足一致椭圆条件（13.1），且全体系数 $a^{ij}, b^i, c \in C^{0,\gamma}(\bar{\Omega})$。
1. **（全局先验估计）** 对任意 $u \in C^{2,\gamma}(\bar{\Omega})$，存在仅依赖于 $(n, \gamma, \theta, \Lambda, \Omega, \|a^{ij}, b^i, c\|_{C^{0,\gamma}(\bar{\Omega})})$ 的常数 $C > 0$，使得
   $$\|u\|_{C^{2,\gamma}(\bar{\Omega})} \le C \Big( \|L u\|_{C^{0,\gamma}(\bar{\Omega})} + \|u\|_{C^{2,\gamma}(\partial\Omega)} + \|u\|_{C^0(\bar{\Omega})} \Big) \tag{13.25}$$
2. **（存在唯一性）** 若进一步满足 $c(x) \ge 0$ 于 $\Omega$（此时弱极值原理消去右端 $\|u\|_{C^0(\bar{\Omega})}$ 项），则对任意源项 $f \in C^{0,\gamma}(\bar{\Omega})$ 与边界值 $\varphi \in C^{2,\gamma}(\bar{\Omega})$，Dirichlet 边值问题 $L u = f$ 于 $\Omega$、$u = \varphi$ 于 $\partial\Omega$ 存在**唯一经典解 $u \in C^{2,\gamma}(\bar{\Omega})$**。

*(注：对于散度型方程 $-\nabla\cdot(A(x)\nabla u) = \nabla\cdot\mathbf{F} + f$，同理应用冻结常系数微扰可得**散度型 Schauder $C^{1,\gamma}$ 估计**：只要 $A \in C^{0,\gamma}$ 且 $\mathbf{F} \in C^{0,\gamma}$，弱解即满足 $u \in C^{1,\gamma}$！这正是下一节衔接希尔伯特第 19 问题的关键跳板。)*

### 13.2.3 $L^p\ (1 < p < \infty)$ 奇异积分视角：Calderón–Zygmund 分解与 Riesz 变换

与逐点 Hölder 空间平行，在积分 Sobolev 空间 $W^{2,p}(\Omega)$ 中：已知 $-\Delta u = f \in L^p$，何时能保证全部二阶偏导数 $\|D^2 u\|_{L^p} \le C_p \|f\|_{L^p}$？

在全空间傅里叶相空间中（采用本书唯一约定 $\hat{u}(\xi) = \int_{\mathbb{R}^n} e^{-i x\cdot\xi} u(x)\,dx$），由 $\mathcal{F}(\partial_{x_j} u)(\xi) = i\xi_j \hat{u}(\xi)$ 及 $\mathcal{F}(-\Delta u)(\xi) = |\xi|^2 \hat{u}(\xi)$，二阶偏导数与负拉普拉斯的比值算子 $\partial_{x_j x_k}^2 (-\Delta)^{-1}$ 精确分解为两次 **Riesz 变换** $R_j := \partial_{x_j}(-\Delta)^{-1/2}$ 的复合：

$$\mathcal{F}\big(\partial_{x_j x_k}^2 (-\Delta)^{-1} f\big)(\xi) = -\frac{\xi_j \xi_k}{|\xi|^2} \hat{f}(\xi) = \big(i\tfrac{\xi_j}{|\xi|}\big)\big(i\tfrac{\xi_k}{|\xi|}\big)\hat{f}(\xi) = -\mathcal{F}(R_j R_k f)(\xi) \tag{13.26}$$

- 当 **$p = 2$** 时，零阶齐次傅里叶乘子 $\big|-\frac{\xi_j\xi_k}{|\xi|^2}\big| \le 1$ 有界，Plancherel 恒等式一行秒杀：$\|\partial_{x_j x_k}^2 u\|_{L^2(\mathbb{R}^n)} \le \|f\|_{L^2(\mathbb{R}^n)}$！
- 当处于两个极端端点 **$p = \infty$ 与 $p = 1$** 时，有界性**双双破裂**：$p = \infty$ 的崩溃已由命题 13.1 证实；$p = 1$ 则只需让光滑源 $f_\varepsilon \to \delta_0$ 逼近点电荷（$\|f_\varepsilon\|_{L^1} = 1$），对应解趋向牛顿势 $\Phi$，而 $|D^2 \Phi(x)| \sim |x|^{-n}$ 在原点邻域不可积（$\notin L^1$）！
- 那么中间所有的开区间 **$1 < p < \infty$** 呢？这里没有 Plancherel 定理可用，核函数 $|K_{ij}(x-y)| \sim |x-y|^{-n}$ 又绝对不可积（Young 卷积不等式彻底失效）！

1952 年，阿尔贝托·卡尔德隆（Alberto Calderón）与安东尼·齐格蒙德（Antoni Zygmund）创立了改变现代调和分析面貌的 **Calderón–Zygmund 奇异积分分解理论**，用一幅绝妙的多尺度几何图像攻克了 $1 < p < \infty$：

给定任意高度阈值 $\lambda > 0$，将输入源 $f \in L^1(\mathbb{R}^n)$ 用二进方体网格（Dyadic Cubes）按局部平均高度切割为**“好函数 + 坏函数”** $f = g + b = g + \sum_\ell b_{Q_\ell}$：
1. **好函数（Good Part）$g$**：把高于 $\lambda$ 的尖峰削平为各自小方体 $Q_\ell$ 上的均值，使得 $|g(x)| \le 2^n \lambda$ 处处温顺有界！于是 $\int |g|^2 \le 2^n \lambda \int |g| \lesssim \lambda \|f\|_{L^1}$，好函数自动跳进了 $L^2$ 空间，直接用上面现成的 $L^2$ Plancherel 有界性控制！
2. **坏函数簇（Bad Spikes）$b = \sum_\ell b_{Q_\ell}$**：每个 $b_{Q_\ell} := \big(f - \fint_{Q_\ell} f\big)\mathbf{1}_{Q_\ell}$ 虽然携带着任意高耸的奇异尖峰，但它被严格囚禁在总体积很小（$\sum_\ell |Q_\ell| \le \frac{1}{\lambda}\|f\|_{L^1}$）的互不相交二进方体 $Q_\ell$ 内，而且拥有一条价值连城的护身符——**在各自方体上的积分均值严格为零 $\int_{Q_\ell} b_{Q_\ell}(y)\,dy = 0$**（即物理上的**电中性偶极子**，没有单极净电荷！）！
   当我们站在两倍扩张方体之外（$x \notin 2 Q_\ell$，记 $y_\ell$ 为 $Q_\ell$ 的中心）观测这簇坏尖峰激发的奇异积分场时，正因为 $\int_{Q_\ell} b_{Q_\ell}(y)\,dy = 0$，我们可以**免费减去常数核值 $K_{ij}(x - y_\ell)$**：
   $$\big|(K_{ij} * b_{Q_\ell})(x)\big| = \left|\int_{Q_\ell} \big[K_{ij}(x - y) - K_{ij}(x - y_\ell)\big] b_{Q_\ell}(y)\,dy\right| \lesssim \int_{Q_\ell} \frac{\operatorname{diam}(Q_\ell)}{|x - y_\ell|^{n+1}} |b_{Q_\ell}(y)|\,dy \tag{13.27}$$
   请看分母的幂次：偶极抵消使远场衰减从不可积的 $|x - y_\ell|^{-n}$ **加速提升到了可积的 $|x - y_\ell|^{-(n+1)}$**！对 $x \in \mathbb{R}^n \setminus 2Q_\ell$ 积分立得 $\|K_{ij} * b_{Q_\ell}\|_{L^1(\mathbb{R}^n \setminus 2Q_\ell)} \lesssim \|b_{Q_\ell}\|_{L^1}$，证明坏尖峰在远场的拖尾不会失控蔓延！

这就导出了端点的替代品——**弱 $(1,1)$ 型估计** $|\{|T f| > \lambda\}| \lesssim \frac{1}{\lambda}\|f\|_{L^1}$。再用 Marcinkiewicz 实插值定理在弱 $(1,1)$ 与强 $(2,2)$ 之间插值获 $1 < p \le 2$，最后由算子自伴对偶翻转拿下 $2 < p < \infty$！再结合与 §13.2.2 异曲同工的连续系数局部冻结技巧（此处仅需主系数一致连续 $a^{ij} \in C^0(\bar{\Omega})$，连 Hölder 指数都不需要！），即得现代 $L^p$ 椭圆正则性支柱：

**定理 13.4（Calderón–Zygmund $W^{2,p}$ 正则性定理）** 设 $1 < p < \infty$，$\Omega \subset \mathbb{R}^n$ 为有界开集，$\partial\Omega \in C^{1,1}$。设一致椭圆算子 $L$（式 13.23）的主系数**连续** $a^{ij} \in C^0(\bar{\Omega})$，低阶系数 $b^i, c \in L^\infty(\Omega)$。若 $u \in W^{1,p}_0(\Omega)$（或 $W^{2,p}_{\mathrm{loc}} \cap L^p$）满足 $L u = f \in L^p(\Omega)$，则 $u \in W^{2,p}(\Omega)$，且存在常数 $C_p > 0$（当 $p \downarrow 1$ 或 $p \uparrow \infty$ 时 $C_p \sim \frac{p^2}{p-1} \to +\infty$），使得

$$\|u\|_{W^{2,p}(\Omega)} \le C_p \big( \|f\|_{L^p(\Omega)} + \|u\|_{L^p(\Omega)} \big) \tag{13.28}$$

![图 13.3：Korn–Schauder 切空间“冻结系数”局部放大镜与 Calderón–Zygmund 好/坏函数水平集分解](./img/fig_13_3.png)

*图 13.3：线性椭圆微扰与奇异积分控制的两大几何范式。(a) Korn–Schauder 切空间放大镜：在极小球 $B_{r_0}(x_0)$ 内将 $C^{0,\gamma}$ 变系数冻结为常矩阵 $a^{ij}(x_0)$，余项因携带小因子 $r_0^\gamma$ 被主部吸收；(b) Calderón–Zygmund 分解将 $L^1$ 源拆为有界好函数 $g \in L^2$ 与局部零均值坏尖峰 $b_{Q_\ell}$，偶极正负抵消使 $2Q_\ell$ 外的奇异积分尾迹加速衰减为可积的 $|x - y_\ell|^{-(n+1)}$。*

---

## 13.3 希尔伯特第 19 问题的绝境与曙光：粗糙系数下的 De Giorgi–Nash–Moser 定理

### 13.3.1 巴黎国际数学家大会的百年悬案：从肥皂膜面积泛函到非线性变分正规问题

学完了 §13.1 的 Sobolev 能量阶梯与 §13.2 的 Schauder / Calderón–Zygmund 估计，读者或许会产生一种错觉：*“椭圆正则性理论不是已经大功告成了吗？只要方程系数光滑，任何弱解都能一路自举到 $C^\infty$！”*

恰恰相反——一旦踏入**真实物理世界的非线性变分问题**，前面两节锻造的所有华丽武器会在同一秒钟全部哑火！

让我们回到希尔伯特在 1900 年巴黎大会上提出的**第 19 问题**原型：将一圈光滑弯曲的闭合铁丝浸入肥皂液后提拉出来，表面张力驱动液膜自动收缩为面积最小的曲面 $z = u(x_1, \dots, x_n)$（将在第 22 章 §22.1 深入展开几何曲率理论），即极小化**非线性面积泛函**：

$$\mathcal{A}[u] = \int_\Omega \sqrt{1 + |\nabla u(x)|^2}\,dx \tag{13.29}$$

更一般地，考虑任意**正规（一致凸）非线性变分泛函** $\mathcal{I}[u] = \int_\Omega F(\nabla u(x))\,dx$，其中光滑能量密度 $F : \mathbb{R}^n \to \mathbb{R}$（$F \in C^\infty$ 乃至实解析 $C^\omega$）关于梯度变量 $p = (p_1, \dots, p_n) = \nabla u$ 具有一致正定有界的 Hessian 矩阵（物理意义：材料切线刚度张量处处正定且不退化）：

$$\theta |\xi|^2 \le \sum_{i,j=1}^n \frac{\partial^2 F}{\partial p_i \partial p_j}(p)\,\xi_i \xi_j \le \Lambda |\xi|^2 \qquad (\forall\, p, \xi \in \mathbb{R}^n)$$

（注意：对于肥皂膜能量 $F(p) = \sqrt{1 + |p|^2}$，计算二阶偏导得 $\frac{\partial^2 F}{\partial p_i \partial p_j}(p) = \frac{\delta_{ij}}{\sqrt{1+|p|^2}} - \frac{p_i p_j}{(1+|p|^2)^{3/2}}$，其最小特征值为 $(1+|p|^2)^{-3/2}$；只要我们预先由几何障碍法证得了极小曲面的斜率有界 $|\nabla u| \le M < \infty$，即 $u \in W^{1,\infty}(\Omega)$，它在斜率球 $|p| \le M$ 内便完全满足一致椭圆条件，下界 $\theta = (1+M^2)^{-3/2} > 0$，$\Lambda = 1$！）。

极小点 $u$ 满足非线性欧拉-拉格朗日方程（肥皂膜零平均曲率方程）：

$$\nabla \cdot \big( \nabla_p F(\nabla u(x)) \big) = 0 \quad \text{in } \Omega, \qquad \text{例如}\quad \nabla\cdot\left(\frac{\nabla u}{\sqrt{1 + |\nabla u|^2}}\right) = 0 \tag{13.30}$$

希尔伯特发问：假设我们已经千辛万苦找到了式（13.29）的一个**斜率有界的 Lipschitz 极小解 $u \in W^{1,\infty}(\Omega)$**，它是否必然是 $C^\infty$ 光滑乃至实解析函数？

在二十世纪上半叶的接力冲锋中，数学家们一步步压低了启动自举所需的先验光滑度门槛：
- **谢尔盖·伯恩斯坦（Sergei Bernstein, 1904）**：证明只要预先知道 $u \in C^3(\Omega)$，则二维解必实解析；
- **列昂·利希滕斯坦（Leon Lichtenstein）与埃伯哈德·霍普夫（Eberhard Hopf, 1929–1932）**，结合 **Schauder（1934）** 的 $C^{2,\gamma}$ 估计：将启动门槛大幅压低到了 **$u \in C^{1,\gamma}(\Omega)$**（对某个 $\gamma \in (0,1)$）！

然而，从已知的物理自然空间 **$u \in W^{1,\infty}(\Omega)$（即 $\nabla u \in L^\infty(\Omega)$）** 到自举门槛 **$u \in C^{1,\gamma}(\Omega)$（即 $\nabla u \in C^{0,\gamma}(\Omega)$）** 之间，看似只差了微不足道的 $\gamma$ 阶连续性，却横亘着一道吞噬了整整一代分析学家的**“死亡鸿沟”**！

### 13.3.2 线性化后的“死亡鸿沟”：为什么导数方程卡死在仅有界可测粗糙系数 $A(x) \in L^\infty$？

让我们亲手对非线性方程（13.30）求一次空间导数，看看这道死亡鸿沟究竟长什么模样！

固定任意坐标方向 $k \in \{1, \dots, n\}$，对式（13.30）作步长 $h$ 的离散差商（若先形式上对 $x_k$ 求导则更为一目了然；严格推导只需将微积分基本定理 $G(p^{(2)}) - G(p^{(1)}) = \int_0^1 D_p G((1-t)p^{(1)} + t p^{(2)})\,dt \cdot (p^{(2)} - p^{(1)})$ 应用于 $G = \nabla_p F$ 并令 $h \to 0$ 即可证得 $u \in H^2_{\mathrm{loc}}$）。记一阶偏导数 $v(x) := \partial_{x_k} u(x) \in H^1_{\mathrm{loc}}(\Omega) \cap L^\infty(\Omega)$，链式法则将非线性方程（13.30）精确转化为关于未知梯度分量 $v$ 的**线性散度型一致椭圆方程**：

$$-\sum_{i,j=1}^n \partial_{x_i}\Big( A_{ij}(x)\,\partial_{x_j} v(x) \Big) = 0 \quad \text{in } \Omega, \qquad \text{其中}\quad A_{ij}(x) := \frac{\partial^2 F}{\partial p_i \partial p_j}\big(\nabla u(x)\big) \tag{13.31}$$

请屏住呼吸，仔细端详线性方程（13.31）中的变系数矩阵 $A(x) = (A_{ij}(x))$！
- **假如我们已经知道 $u \in C^{1,\gamma}$**：那么 $\nabla u \in C^{0,\gamma}$，与光滑函数 $D^2_p F$ 复合后系数矩阵 $A_{ij}(x) \in C^{0,\gamma}$！立刻调用 §13.2 的散度型 Schauder 估计，推出解 $v = \partial_{x_k} u \in C^{1,\gamma}$，即 $u \in C^{2,\gamma}$！既然 $u \in C^{2,\gamma}$，代回 $A_{ij}(x)$ 又升级为 $C^{1,\gamma}$，调用定理 13.3 推出 $v \in C^{2,\gamma} \implies u \in C^{3,\gamma} \implies \cdots \implies u \in C^\infty(\Omega)$（甚至实解析）！整架自举云梯瞬间全速运转！
- **但现实是我们手里只有 $u \in W^{1,\infty}(\Omega)$（顶多外加 $u \in H^2_{\mathrm{loc}}$）！** 当空间维数 $n \ge 3$ 时，$\nabla u$ 只是一个属于 $L^\infty(\Omega) \cap H^1_{\mathrm{loc}}(\Omega)$ 的函数——它**既没有逐点连续性，也没有有界的一阶导数**！因此，复合出来的系数矩阵 $A_{ij}(x) = D^2_p F(\nabla u(x))$ 尽管严格满足一致椭圆上下界 $\theta |\xi|^2 \le A(x)\xi\cdot\xi \le \Lambda |\xi|^2$，但在空间依赖性上**仅仅是一个有界可测矩阵 $A_{ij} \in L^\infty(\Omega)$**！

现在试着把我们在 §13.1 与 §13.2 学过的全部工具往方程（13.31）上套：
1. **试套 §13.1 差商能量提升法（定理 13.1）**：崩溃！定理 13.1 第二步估计交换子 $D^h A_{ij}$ 时，硬性要求 $\|\nabla A_{ij}\|_{L^\infty} < \infty$，换算回 $u$ 就是预先要求 $\|D^2 u\|_{L^\infty} < \infty$——这比我们想证的 $C^{1,\gamma}$ 还要强！
2. **试套 §13.2 Korn–Schauder 切空间冻结系数法（定理 13.3）与 Calderón–Zygmund 理论（定理 13.4）**：双双崩溃！冻结系数法命脉系于“在无穷小圆球 $B_r(x_0)$ 内 $|A(x) - A(x_0)| \to 0$”；但对于一般 $L^\infty$ 粗糙函数（想象一块在任意微观尺度下都交错混杂着碎石与钢砂的分形混凝土！），无论把半径 $r$ 缩到 $10^{-100}$ 米，球内的电导率振幅 $\operatorname{osc}_{B_r} A$ 依然是 $O(1)$ 大跳变，切空间近似误差永远吞不掉！
3. **试套第 11 章 Sobolev 嵌入**：在二维 $n = 2$ 时，查尔斯·莫雷（Charles B. Morrey, 1938）曾利用二维共形与调和比较技巧证明了 Dirichlet 能量增长估计 $\int_{B_r} |\nabla v|^2 \le C r^{2\gamma}$，侥幸攻克了二维情形；然而一旦进入我们真实居住的**三维空间 $n \ge 3$**，$v \in H^1$ 仅嵌入 $L^{\frac{2n}{n-2}}$，离连续函数 $C^{0,\gamma}$ 差了十万八千里！

整整二十年间（1938–1957），希尔伯特第 19 问题在三维及高维空间中沦为偏微分方程界公认的绝境。许多人甚至开始怀疑：在高维空间里，非线性变分极小曲面会不会真的长出不可抹平的折痕奇点？

### 13.3.3 1957–1960 三剑客奇迹：无需对系数求一阶导数的自发平滑定理

就在所有人以为线性散度方程 $-\nabla\cdot(A(x)\nabla v) = 0$ 必须依赖系数连续性才能产生光滑解时，1957 年至 1960 年短短三年间，三位风格迥异的数学天才在互不知情的情况下，各自劈开了一条石破天惊的险峰小径，独立证出了同一个震古烁今的奇迹：

- **1957 年，恩尼奥·德乔吉（Ennio De Giorgi，意大利比萨）**：年仅 29 岁的德乔吉完全抛弃了奇异积分与基本解，纯粹依靠函数水平集截断 $(v - k)_+$ 的能量不等式与欧氏球体上的**等周不等式**，像一层层剥洋葱一样证明了振幅在同心收缩球内必然按几何级数衰减，一举彻底解决了任意维数 $n$ 的希尔伯特第 19 问题！
- **1958 年，约翰·纳什（John F. Nash Jr.，美国普林斯顿/MIT）**：刚刚完成黎曼流形等距嵌入壮举的纳什，转战抛物扩散方程 $\partial_t v = \nabla\cdot(A(x,t)\nabla v)$，独创性地引入热核的**物理 Boltzmann 熵 $-\int G \ln G\,dx$ 与一阶矩演化不等式**，独立证出了粗糙系数抛物与椭圆解的局部 Hölder 连续性（当纳什满怀期待冲向菲尔兹奖时，才震惊地获悉大洋彼岸默默无闻的德乔吉早了几个月发表了椭圆证明！）。
- **1960–1961 年，尤尔根·莫泽（Jürgen Moser，美国库朗研究所）**：莫泽敏锐地洞察到德乔吉几何证明背后的纯分析内核，发明了无比精炼优美的**正负幂次乘子 $v^\beta$ 迭代法（Moser Iteration）**，不仅极大简化了连续性证明，更一鼓作气将第 5 章调和函数的经典 **Harnack 不等式**完整推广到了任意粗糙有界可测系数的散度型椭圆方程！

让我们庄严写下这座现代偏微分方程丰碑的精确数学表述：

**定理 13.5（De Giorgi–Nash–Moser 粗糙系数自发平滑与 Harnack 定理）** 设 $\Omega \subset \mathbb{R}^n\ (n \ge 2)$ 为开集，设 $A(x) = (A_{ij}(x))_{1\le i,j\le n} \in L^\infty(\Omega; \mathbb{R}^{n\times n})$ 为**任意可测矩阵函数**（无需任何连续性或可微性假设！），满足一致椭圆与有界条件：存在常数 $0 < \theta \le \Lambda < \infty$，使得对几乎处处 $x \in \Omega$ 及一切 $\xi, \eta \in \mathbb{R}^n$，有

$$\sum_{i,j=1}^n A_{ij}(x)\xi_i \xi_j \ge \theta |\xi|^2, \qquad \left|\sum_{i,j=1}^n A_{ij}(x)\xi_i \eta_j\right| \le \Lambda |\xi|\,|\eta| \tag{13.32}$$

设 $u \in H^1(\Omega)$ 是散度型齐次椭圆方程

$$-\nabla \cdot \big( A(x)\nabla u \big) = 0 \quad \text{in } \Omega \tag{13.33}$$

的弱解（即对一切 $\varphi \in H^1_0(\Omega)$ 成立 $\int_\Omega A(x)\nabla u \cdot \nabla\varphi\,dx = 0$）。则存在**仅依赖于空间维数 $n$ 与椭圆对比度比值 $\Lambda/\theta$**（完全独立于 $A(x)$ 的空间剧烈振荡程度！）的普适常数 $\gamma = \gamma(n, \Lambda/\theta) \in (0, 1)$ 与 $C_H = C_H(n, \Lambda/\theta) > 1$，使得：
1. **（粗糙介质 Harnack 不等式）** 若在球 $B_{4R}(x_0) \subset \Omega$ 内非负 $u \ge 0$ a.e.，则在四分之一同心内球上成立本质上下确界控制：
   $$\underset{B_R(x_0)}{\operatorname{ess\,sup}}\, u \le C_H \underset{B_R(x_0)}{\operatorname{ess\,inf}}\, u \tag{13.34}$$
2. **（局部 Hölder 连续性与振荡幂律衰减）** 经零测集修正后，$u \in C^{0,\gamma}_{\mathrm{loc}}(\Omega)$！且对任意同心球对 $0 < r \le R$（$B_R(x_0) \subset \Omega$），球内本质振幅 $\operatorname{osc}_{B_r(x_0)} u := \underset{B_r(x_0)}{\operatorname{ess\,sup}}\, u - \underset{B_r(x_0)}{\operatorname{ess\,inf}}\, u$ 满足普适尺度衰减律：
   $$\operatorname{osc}_{B_r(x_0)} u \le C \left(\frac{r}{R}\right)^\gamma \operatorname{osc}_{B_R(x_0)} u, \qquad [u]_{C^{0,\gamma}(B_{R/2}(x_0))} \le C R^{-\gamma - \frac{n}{2}} \|u\|_{L^2(B_R(x_0))} \tag{13.35}$$

将定理 13.5 应用于线性化梯度方程（13.31）中的每一个分量 $v = \partial_{x_k} u$：只要 $u \in W^{1,\infty}(\Omega)$，定理 13.5 不问青红皂白直接宣判 $v \in C^{0,\gamma}_{\mathrm{loc}}(\Omega)$，即 **$u \in C^{1,\gamma}_{\mathrm{loc}}(\Omega)$**！刹那间，$W^{1,\infty} \longrightarrow C^{1,\gamma}$ 的死亡鸿沟灰飞烟灭，后续接棒 §13.2 的 Schauder 自举云梯，一路直抵 $C^\infty(\Omega)$ 与实解析 $C^\omega(\Omega)$，希尔伯特第 19 问题圆满告破！

> **【物理洞察：为什么破碎混凝土挡不住温度连续性？兼论散度型与非散度型的双子星宇宙】**
> 1. **通量守恒的物理铁腕**：初看定理 13.5 简直违反直觉——电导率 $A(x)$ 可以在有理数邻域与无理数邻域之间疯狂跳变，甚至呈现处处不连续的随机分形结构，为什么解出来的稳态温度 $u(x)$ 不仅连续，而且严格服从 Hölder 幂律平滑？回想第 12 章 §12.2（散度型弱解与斯涅尔折射）：散度算子 $-\nabla\cdot(A(x)\nabla u) = 0$ 的物理灵魂是**局部热通量严格守恒（无源无汇）**！无论介质在微观上多么支离破碎，穿过任何闭合曲面的总热流必须严格平衡；倘若温度 $u$ 企图在极小尺度球 $B_r$ 内维持剧烈的上下跳变振幅，由于电导率有严格正下界 $\theta > 0$，根据傅里叶导热律这必将在周围同心球壳过渡层内激发出灾难性的焦耳耗散能量 $\int \theta |\nabla u|^2\,dx \to \infty$，直接违背有限能量弱解的极小化本性！注意这也精准划定了光滑上限：在电导率跳变界面上，法向通量 $A\nabla u \cdot \boldsymbol{\nu}$ 连续迫使法向梯度 $\nabla u \cdot \boldsymbol{\nu}$ 发生反比折角跳变，因此粗糙介质中的解一般**最高只能到 $C^{0,\gamma}$，绝不可能达到 $C^1$**（例如一维分片常数导热杆 $-(a(x) u')' = 0 \implies u'(x) = \text{const}/a(x)$ 在跳变点折角不可导，恰为 $C^{0,1} \subset C^{0,\gamma}$！）。
> 2. **非散度粗糙算子的另一片天空（Krylov–Safonov 理论预告）**：如果粗糙系数 $a^{ij}(x) \in L^\infty$ 出现在**非散度型方程** $-\sum_{i,j} a^{ij}(x)\partial_{x_i x_j}^2 u = 0$ 中（例如随机控制与布朗扩散生成元），此时**完全无法分部积分**，能量泛函与 De Giorgi–Nash–Moser 理论全部失效！这一平行难题直到二十年后的 1979–1980 年才由尼古拉·克雷洛夫（Nicolai Krylov）与米哈伊尔·萨福诺夫（Mikhail Safonov）利用凸包接触集上的 Alexandrov–Bakelman–Pucci（ABP）几何极值原理攻克，证出了非散度粗糙椭圆方程同样享有 Harnack 不等式与 $C^{0,\gamma}$ 正则性——那将是打开第 15 章粘性解与第 24 章 §24.4 完全非线性 Monge–Ampère 正则性大门的另一把金钥匙！

![图 13.4：希尔伯特第 19 问题逻辑闭环与椭圆正则性全谱路线图](./img/fig_13_4.png)

*图 13.4：希尔伯特第 19 问题的逻辑闭环与现代椭圆正则性四重奏路线图。De Giorgi–Nash–Moser 定理无需对系数矩阵 $A(x) \in L^\infty$ 求任何导数即可赋予弱解 $C^{0,\gamma}$ 连续性，精准填平了非线性变分问题从斜率有界 $W^{1,\infty}$ 通往 Schauder 自举门槛 $C^{1,\gamma}$ 的历史鸿沟。*

---

## 13.4 Moser 迭代与 De Giorgi 振荡衰减的透明几何解剖

本节我们将彻底拆解黑箱，把二十世纪偏微分方程史上最著名的两套非线性分析引擎——**Moser 正负幂次迭代法**与 **De Giorgi 水平集剥洋葱几何法**——面对面完整呈现在读者眼前。你将惊讶地发现：只要抓住了标度不变性与等周几何的牛鼻子，这两座看似高不可攀的巅峰定理，每一步推导都如水晶般清澈透明！

*(注：为书写简洁，本节以空间维数 $n \ge 3$ 为主展开 Sobolev 临界指数 $2^* = \frac{2n}{n-2}$；对于二维 $n = 2$，只需利用简便的升维技巧——将二维解 $u(x_1, x_2)$ 视作三维柱域上不依赖于 $x_3$ 的三维解，其自动满足三维一致椭圆散度方程，从而三维定理直接蕴含二维定理！)*

### 13.4.1 第一件法宝：截断水平集上的 Caccioppoli 逆向 Poincaré 能量不等式

在普通函数空间里，Poincaré 不等式是用梯度范数 $\|\nabla w\|_{L^2}$ 去控制函数值范数 $\|w\|_{L^2}$，反之绝对不成立（高频振荡函数 $\sin(kx)/k$ 值很小但梯度很大！）。然而，对于椭圆方程的解（或下解），高频锯齿会被能量极小机制强力惩罚，从而涌现出不可思议的**逆向 Poincaré 不等式——外球上的函数值直接锁死内球上的梯度能量**！更关键的是，这个操作对**水平集单侧截断函数 $(u - k)_+ := \max(u - k, 0)$** 依然成立，且全过程对系数矩阵 $A(x)$ **不求哪怕半阶导数**！

**引理 13.2（截断水平集上的 Caccioppoli 能量不等式）** 设 $A(x) \in L^\infty(B_R)$ 满足式（13.32），设 $u \in H^1(B_R)$ 是方程（13.33）在球 $B_R = B_R(x_0)$ 内的**弱下解（Weak Subsolution）**，即对一切非负检验函数 $0 \le \varphi \in H^1_0(B_R)$ 满足

$$\int_{B_R} A(x)\nabla u \cdot \nabla\varphi\,dx \le 0 \tag{13.36}$$

则对任意实截断高度 $k \in \mathbb{R}$ 及任意同心内外半径 $0 < r < R$，非负截断函数 $w := (u - k)_+ \in H^1(B_R)$ 满足

$$\int_{B_r} |\nabla (u - k)_+|^2\,dx \le \frac{16\Lambda^2}{\theta^2 (R - r)^2} \int_{B_R} (u - k)_+^2\,dx \tag{13.37}$$

**证明**：
取径向光滑截断帽函数 $\eta \in C_c^\infty(B_R)$，满足 $0 \le \eta \le 1$，在内球 $B_r$ 上 $\eta \equiv 1$，且过渡环带内的梯度满足 $|\nabla\eta| \le \frac{2}{R - r}$。令检验函数为 $\varphi := \eta^2 w = \eta^2 (u - k)_+ \ge 0$，显然 $\varphi \in H^1_0(B_R)$。由第 11 章弱导数截断链式法则（Stampacchia 引理），在集合 $\{u > k\}$ 上有 $\nabla w = \nabla u$，而在 $\{u \le k\}$ 上几乎处处有 $w = 0$ 且 $\nabla w = \mathbf{0}$！因此展开 $\nabla(\eta^2 w) = \eta^2 \nabla w + 2\eta w \nabla\eta$ 代入下解不等式（13.36）：

$$\int_{B_R} \eta^2 A(x)\nabla w \cdot \nabla w\,dx \le -2 \int_{B_R} \eta w\, A(x)\nabla w \cdot \nabla\eta\,dx$$

对左端使用一致椭圆下界 $\theta |\nabla w|^2$，对右端使用有界上界 $|A\nabla w \cdot \nabla\eta| \le \Lambda |\nabla w|\,|\nabla\eta|$ 并施以 Young 不等式 $2 a b \le \frac{\theta}{2\Lambda} a^2 + \frac{2\Lambda}{\theta} b^2$（配对 $a = \eta |\nabla w|$ 与 $b = w |\nabla\eta|$）：

$$\theta \int_{B_R} \eta^2 |\nabla w|^2\,dx \le 2\Lambda \int_{B_R} (\eta |\nabla w|)(w |\nabla\eta|)\,dx \le \frac{\theta}{2}\int_{B_R} \eta^2 |\nabla w|^2\,dx + \frac{2\Lambda^2}{\theta}\int_{B_R} w^2 |\nabla\eta|^2\,dx$$

将右端首项移至左端相减得 $\frac{\theta}{2}\int_{B_R} \eta^2 |\nabla w|^2\,dx \le \frac{2\Lambda^2}{\theta}\int_{B_R} w^2 |\nabla\eta|^2\,dx$。最后利用 $B_r$ 上 $\eta \equiv 1$ 及 $|\nabla\eta|^2 \le \frac{4}{(R - r)^2}$，两边同乘 $\frac{2}{\theta}$ 即精准导出式（13.37）！$\blacksquare$

### 13.4.2 Moser 正负幂次双翼迭代：从 $L^2$ 均值冲向 $L^\infty$ 峰值与 $\ln u \in \mathrm{BMO}$ 拱桥

现在我们来欣赏莫泽（Jürgen Moser, 1961）证明粗糙系数 Harnack 不等式（13.34）的三步交响曲。

**【证明几何策略：幂次重整化群流与对数奇异桥】**
为什么单靠一次 Sobolev 嵌入 $H^1 \hookrightarrow L^{2^*}$ 到不了 $L^\infty$？因为线性嵌入每次只能把可积指数放大一个固定倍数 **$\chi := \frac{n}{n-2} > 1$**（在三维中 $\chi = 3$）。莫泽的天才发现在于：散度椭圆方程的正解 $u > 0$ 具有**非线性幂次自相似性**——当我们用任意实幂次乘子 $\varphi = \eta^2 u^\beta\ (\beta \neq 0, -1)$ 去测试方程时，复合幂函数 $w = u^{q/2}\ (q = \beta + 1)$ 居然满足几乎一模一样的 Caccioppoli 能量不等式！
1. **右翼正幂次攀登（$q_m = p_0 \chi^m \to +\infty$）**：沿着一列几何级数微幅收缩的同心球链 $B_{2R} = B_{r_0} \supset B_{r_1} \supset \cdots \supset B_R$，每收缩一层球壳，就用 Sobolev 嵌入把 $u$ 的可积指数乘以 $\chi > 1$ 倍；虽然球壳变窄使 Caccioppoli 常数按 $4^m$ 膨胀，但开 $1/q_m = (p_0 \chi^m)^{-1}$ 次方根后，无穷乘积 $\prod_{m=0}^\infty (4^m)^{\chi^{-m}} < \infty$ **完美收敛**！这瞬间将任意低阶平均值 $\big(\fint_{B_{2R}} u^{p_0}\big)^{1/p_0}$ 推上了内球峰值 $\sup_{B_R} u$！
2. **左翼负幂次下探（$q_m = -p_0 \chi^m \to -\infty$）**：对负指数重复同一套迭代，本质上是估计倒数函数 $u^{-1}$ 的峰值，翻转倒数后立即将负幂均值 $\big(\fint_{B_{2R}} u^{-p_0}\big)^{-1/p_0}$ 压在了内球谷底 $\inf_{B_R} u$ 之下！
3. **跨越 $q = 0\ (\beta = -1)$ 鸿沟的对数 $\mathrm{BMO}$ 拱桥**：正幂翼停在 $+p_0$，负幂翼起于 $-p_0$，为什么不能用幂次直接跨过 $q = 0$？因为当 $q = 0$（即 $\beta = -1$）时，$\int u^\beta\,du = \ln u$ 恰好退化为**对数函数**！而恰恰在 $\beta = -1$ 这一奇异点上代入 $\varphi = \eta^2 u^{-1}$，直接算出 $\ln u$ 在任意尺度球 $B_\rho$ 上的梯度能量满足尺度不变界 $\int_{B_\rho} |\nabla(\ln u)|^2\,dx \lesssim \rho^{n-2}$，即 **$\ln u$ 属于有界平均振荡空间 $\mathrm{BMO}$（Bounded Mean Oscillation）**！调用 John–Nirenberg 指数可积引理，对某个小指数 $p_0 > 0$ 立得 $\big(\fint u^{p_0}\big)\big(\fint u^{-p_0}\big) \le C$，左右双翼在空中严丝合缝合拢为 Harnack 不等式 $\sup_{B_R} u \le C_H \inf_{B_R} u$！

下面给出这三步的完整严格推导。设 $u \ge 0$ 是 $B_{4R}(x_0)$ 上的弱解。为确保负幂次与对数求导处处合法，先以严格正解 $u + \varepsilon\ (\varepsilon > 0)$ 代替 $u$（它依然满足同一齐次方程 $-\nabla\cdot(A\nabla(u+\varepsilon)) = 0$！），证毕常数不依赖 $\varepsilon$ 后令 $\varepsilon \downarrow 0$ 即可；故以下直接设 $u \ge \varepsilon > 0$。（注：当右翼正幂次 $q > 2$ 时，为保证 $u^\beta \in H^1_{\mathrm{loc}}$，标准严格做法是对高于截断阈值 $M$ 的部分线性延拓测试函数，因最终常数与 $M$ 无关，令 $M \to \infty$ 单调收敛即得同一不等式，此处直击核心代数结构。）

**第一步：一般幂次 Caccioppoli—Sobolev 单步跳板。**
任取实数 $\beta \notin \{0, -1\}$，记 $q := \beta + 1 \neq 0, 1$，并定义幂函数 $w := u^{q/2}$。对任意同心球 $B_r \subset B_\rho \subset B_{4R}$，取光滑截断函数 $\eta \in C_c^\infty(B_\rho)$ 使 $\eta \equiv 1$ 于 $B_r$ 且 $|\nabla\eta| \le \frac{2}{\rho - r}$。将检验函数 $\varphi = \eta^2 u^\beta$ 代入弱形式 $\int_{B_\rho} A\nabla u \cdot \nabla(\eta^2 u^\beta)\,dx = 0$：

$$\beta \int_{B_\rho} \eta^2 u^{\beta - 1} A(x)\nabla u \cdot \nabla u\,dx = -2 \int_{B_\rho} \eta u^\beta A(x)\nabla u \cdot \nabla\eta\,dx$$

两侧同取绝对值，利用 $\nabla w = \frac{q}{2} u^{\frac{\beta - 1}{2}}\nabla u$（即 $u^{\beta - 1}|\nabla u|^2 = \frac{4}{q^2}|\nabla w|^2$）及椭圆条件（13.32）：

$$\frac{4|\beta|\theta}{q^2} \int_{B_\rho} \eta^2 |\nabla w|^2\,dx \le \frac{4\Lambda}{|q|} \int_{B_\rho} (\eta |\nabla w|)(w |\nabla\eta|)\,dx$$

消去因子 $\frac{4}{|q|}$ 并应用 Young 不等式吸收右端半份梯度项，得到幂函数 $w = u^{q/2}$ 的广义 Caccioppoli 估计：

$$\int_{B_\rho} \eta^2 |\nabla w|^2\,dx \le \frac{4\Lambda^2}{\theta^2}\left(\frac{q}{\beta}\right)^2 \int_{B_\rho} w^2 |\nabla\eta|^2\,dx = \frac{4\Lambda^2}{\theta^2}\left(\frac{q}{q - 1}\right)^2 \int_{B_\rho} w^2 |\nabla\eta|^2\,dx \tag{13.38}$$

对紧支函数 $\eta w \in H^1_0(B_\rho)$ 应用第 11 章 §11.2 的全空间 Sobolev 不等式 $\|\eta w\|_{L^{2\chi}(B_\rho)}^2 \le C_S^2 \|\nabla(\eta w)\|_{L^2(B_\rho)}^2$（其中 $\chi = \frac{n}{n-2} > 1$），展开 $\nabla(\eta w) = \eta\nabla w + w\nabla\eta$ 并代入式（13.38）及 $|\nabla\eta| \le \frac{2}{\rho - r}$：

$$\left( \int_{B_r} u^{\chi q}\,dx \right)^{\frac{1}{\chi}} \le \|\eta w\|_{L^{2\chi}(B_\rho)}^2 \le \frac{C_1}{(\rho - r)^2} \left(1 + \frac{|q|}{|q - 1|}\right)^2 \int_{B_\rho} u^q\,dx \tag{13.39}$$

其中 $C_1 = C_1(n, \Lambda/\theta) > 0$。式（13.39）就是莫泽无往不利的**单步可积性放大器**！

**第二步：正幂次与负幂次双翼同心球链迭代。**
- **正幂翼（$L^{p_0}(B_{2R}) \to L^\infty(B_R)$）**：先固定任意初始正指数 $p_0 > 0$（为避开式 13.39 中 $q = 1$ 的奇点，若给定的 $p_0$ 偶然使某步 $\chi^m p_0$ 靠近 $1$，只需利用 Hölder 不等式将初始指数微调至某个 $p_0' \in (0, p_0]$ 使整条序列 $\chi^m p_0'$ 与 $1$ 保持固定正距离 $|q_m - 1| \ge \delta > 0$ 即可；特别地对 $p_0 = 2$，序列 $q_m = 2\chi^m \ge 2$ 恒满足 $\frac{q_m}{q_m - 1} \le 2$！）。令球半径序列为 $r_m := R(1 + 2^{-m})\ (m = 0, 1, 2, \dots)$，故 $r_0 = 2R$，$r_\infty = R$，相邻球壳厚度为 $r_m - r_{m+1} = R \cdot 2^{-(m+1)}$。对正指数列 $q_m = p_0 \chi^m > 0$，将式（13.39）两边同开 $\frac{1}{q_m} > 0$ 次正幂（不等号方向不变！），并用无量纲球体积归一化积分 $\fint_{B_\rho} f := |B_\rho|^{-1}\int_{B_\rho} f\,dx$ 消除尺度 $R$ 量纲，递推得：
  $$\|u\|_{L^{p_0 \chi^{m+1}}(B_{r_{m+1}})} \le \left( \frac{C_2 \cdot 4^m}{R^2} \right)^{\frac{1}{p_0 \chi^m}} \|u\|_{L^{p_0 \chi^m}(B_{r_m})}$$
  从 $m = 0$ 连乘至无穷大！由于几何级数 $\sum_{m=0}^\infty \frac{1}{\chi^m} = \frac{\chi}{\chi - 1} = \frac{n}{2}$（注意 $R^{-2 \cdot \frac{1}{p_0}\frac{n}{2}} = R^{-n/p_0}$ **分毫不差凑出平均积分 $\fint_{B_{2R}}$ 所需的体积因子 $|B_{2R}|^{-1/p_0}$**！这是标度不变性的神迹！）且加权级数 $\sum_{m=0}^\infty \frac{m}{\chi^m} < \infty$ 绝对收敛，结合 $\lim_{p\to\infty} \|u\|_{L^p(B_R)} = \sup_{B_R} u$，一举证得**莫泽局部有界性估计**：
  $$\sup_{B_R} u \le C(n, \Lambda/\theta, p_0) \left( \fint_{B_{2R}} u^{p_0}\,dx \right)^{\frac{1}{p_0}} \qquad (\forall\, p_0 > 0) \tag{13.40}$$
- **负幂翼（$L^{-p_0}(B_{2R}) \to \inf_{B_R} u$）**：对任意 $p_0 > 0$，取全负指数列 $q_m = -p_0 \chi^m < 0\ (m = 0, 1, \dots)$。注意此时 $q_m < 0$ **天然远离 $+1$**，故因子 $\frac{|q_m|}{|q_m - 1|} = \frac{|q_m|}{|q_m| + 1} < 1$ 永远一致有界！将式（13.39）改写为关于正函数 $v := u^{-1}$ 的正指数 $|q_m|$ 积分 $\big(\int_{B_{r_{m+1}}} v^{\chi |q_m|}\big)^{1/\chi} \le \frac{4 C_1}{(r_m - r_{m+1})^2} \int_{B_{r_m}} v^{|q_m|}$，完全照搬上面正幂翼的连乘收敛，立即得出 $\sup_{B_R} u^{-1} \le C \big(\fint_{B_{2R}} u^{-p_0}\,dx\big)^{1/p_0}$。两边取倒数翻转不等号，即得下确界控制：
  $$\left( \fint_{B_{2R}} u^{-p_0}\,dx \right)^{-\frac{1}{p_0}} \le C(n, \Lambda/\theta, p_0) \inf_{B_R} u \qquad (\forall\, p_0 > 0) \tag{13.41}$$

**第三步：$\beta = -1$ 对数探针导出 $\ln u \in \mathrm{BMO}$ 并合拢 Harnack 不等式。**
对比式（13.40）与式（13.41），只需找到某一个固定的小正数 $p_0 = p_0(n, \Lambda/\theta) > 0$，使得 $\big(\fint_{B_{2R}} u^{p_0}\big)^{1/p_0} \le C \big(\fint_{B_{2R}} u^{-p_0}\big)^{-1/p_0}$！为此，我们在任意子球 $B_\rho(y) \subset B_{2\rho}(y) \subset B_{4R}(x_0)$ 上取光滑帽函数 $\eta \in C_c^\infty(B_{2\rho}(y))$（$B_\rho(y)$ 上 $\eta \equiv 1$，$|\nabla\eta| \le \frac{2}{\rho}$），并将**恰处于正负幂分水岭的奇异检验函数 $\varphi = \eta^2 u^{-1}$（即 $\beta = -1$）**代入弱形式 $\int A\nabla u \cdot \nabla(\eta^2 u^{-1})\,dx = 0$！

令对数场 $w_{\ln} := \ln u$，则 $\nabla w_{\ln} = u^{-1}\nabla u$，且 $\nabla(\eta^2 u^{-1}) = -\eta^2 u^{-2}\nabla u + 2\eta u^{-1}\nabla\eta$。代入弱形式（注意负号移项后变为正定能量！）：

$$\theta \int_{B_{2\rho}} \eta^2 |\nabla w_{\ln}|^2\,dx \le \int_{B_{2\rho}} \eta^2 A\nabla w_{\ln} \cdot \nabla w_{\ln}\,dx = 2\int_{B_{2\rho}} \eta A\nabla w_{\ln} \cdot \nabla\eta\,dx \le \frac{\theta}{2}\int_{B_{2\rho}} \eta^2 |\nabla w_{\ln}|^2\,dx + \frac{2\Lambda^2}{\theta}\int_{B_{2\rho}} |\nabla\eta|^2\,dx$$

移项合并并利用 $\int_{B_{2\rho}} |\nabla\eta|^2\,dx \le \frac{4}{\rho^2}|B_{2\rho}| = C_n \rho^{n-2}$，立得惊人的无量纲梯度估计：

$$\int_{B_\rho(y)} |\nabla(\ln u)|^2\,dx \le C(n, \Lambda/\theta)\, \rho^{n-2} \tag{13.42}$$

在球 $B_\rho(y)$ 上应用尺度化 Poincaré 不等式（记球均值为 $(w_{\ln})_{B_\rho} := \fint_{B_\rho(y)} w_{\ln}\,dx$）与 Cauchy–Schwarz 不等式：

$$\fint_{B_\rho(y)} \big| \ln u - (\ln u)_{B_\rho} \big|\,dx \le C_P \rho \left( \fint_{B_\rho(y)} |\nabla(\ln u)|^2\,dx \right)^{\frac{1}{2}} \le C_* = C_*(n, \Lambda/\theta) \tag{13.43}$$

由于式（13.43）对 $B_{3R}(x_0)$ 内一切球 $B_\rho(y)$ 皆以同一常数 $C_*$ 成立，按照定义，**$\ln u$ 属于有界平均振荡空间 $\mathrm{BMO}(B_{3R})$**！根据著名的 **John–Nirenberg 指数可积性引理**（1961：$\mathrm{BMO}$ 函数的超水平集按指数衰减 $|\{|w - w_B| > t\}| \le C_1 e^{-c_2 t / \|w\|_{\mathrm{BMO}}} |B|$），选定 $p_0 := \frac{c_2}{2 C_*(n, \Lambda/\theta)} > 0$，即有 $\fint_{B_{2R}} e^{p_0 |\ln u - (\ln u)_{B_{2R}}|}\,dx \le C_3$，从而

$$\left( \fint_{B_{2R}} u^{p_0}\,dx \right) \left( \fint_{B_{2R}} u^{-p_0}\,dx \right) = \left( \fint_{B_{2R}} e^{p_0(w_{\ln} - (w_{\ln})_{B_{2R}})}\,dx \right) \left( \fint_{B_{2R}} e^{-p_0(w_{\ln} - (w_{\ln})_{B_{2R}})}\,dx \right) \le C_3^2 \tag{13.44}$$

将式（13.40）、（13.44）与（13.41）三式首尾相接，粗糙介质 Harnack 不等式（13.34）$\sup_{B_R} u \le C_H \inf_{B_R} u$ 水落石出！

最后看 **Harnack 不等式如何四行变魔术般导出 Hölder 连续性（13.35）**：设一般弱解 $u$（未必非负）在 $B_{4R}$ 上的本质上、下确界分别为 $M_4 := \sup_{B_{4R}} u$ 与 $m_4 := \inf_{B_{4R}} u$，在内球 $B_R$ 上分别为 $M_1 := \sup_{B_R} u$ 与 $m_1 := \inf_{B_R} u$。由于常数自动满足散度方程，两个差函数 $M_4 - u \ge 0$ 与 $u - m_4 \ge 0$ **在 $B_{4R}$ 上全是非负弱解**！对它们双双应用 Harnack 不等式（13.34）：

$$\begin{aligned}
M_4 - m_1 &= \sup_{B_R}(M_4 - u) \le C_H \inf_{B_R}(M_4 - u) = C_H (M_4 - M_1), \\
M_1 - m_4 &= \sup_{B_R}(u - m_4) \le C_H \inf_{B_R}(u - m_4) = C_H (m_1 - m_4).
\end{aligned}$$

两式相加：$(M_4 - m_4) + (M_1 - m_1) \le C_H \big[(M_4 - m_4) - (M_1 - m_1)\big]$，移项解出内球振幅与外球振幅之比：

$$\operatorname{osc}_{B_R} u = M_1 - m_1 \le \left(\frac{C_H - 1}{C_H + 1}\right) (M_4 - m_4) = (1 - \theta_H)\operatorname{osc}_{B_{4R}} u, \qquad \theta_H := \frac{2}{C_H + 1} \in (0, 1)$$

沿同心球列 $R_m = 4^{-m} R$ 迭代 $m$ 次，即得 $\operatorname{osc}_{B_r} u \le C \left(\frac{r}{R}\right)^\gamma \operatorname{osc}_{B_R} u$，其中 Hölder 指数为 $\gamma = \frac{-\ln(1 - \theta_H)}{\ln 4} > 0$！$\blacksquare$

![图 13.5：Moser 正负幂次双翼迭代、对数 $\mathrm{BMO}$ 拱桥与同心收缩球链图解](./img/fig_13_5.png)

*图 13.5：莫泽（Moser）证明粗糙系数 Harnack 不等式的双翼迭代与对数 $\mathrm{BMO}$ 拱桥架构。(a) 正幂次与负幂次乘子分别驱动可积指数按公比 $\chi = \frac{n}{n-2}$ 冲向 $\pm\infty$，正中央 $q = 0\ (\beta = -1)$ 奇点则由对数检验函数导出 $\ln u \in \mathrm{BMO}$ 及 John–Nirenberg 引理一举贯通；(b) 同心球壳链按 $r_m = R(1+2^{-m})$ 收缩时，根号指数 $\chi^{-m}$ 彻底驯服了变窄截断梯度带来的 $4^m$ 膨胀因子。*

### 13.4.3 De Giorgi 水平集“剥洋葱”几何：等周过渡层排斥如何锁死振荡衰减？

既然莫泽的证明已经如此简洁，为什么现代几何分析学家（如 Caffarelli、Figalli 等在自由边界与非线性变分理论中）依然将**德乔吉（De Giorgi, 1957）的原始几何剥洋葱法**奉为至高无上的圭臬？因为莫泽方法在跨越 $q = 0$ 时重度依赖线性齐次性与 $\ln u \in \mathrm{BMO}$；而在极小化凸泛函（无需欧拉-拉格朗日方程）、退化抛物方程或自由边界问题中，唯有德乔吉纯粹基于**截断水平集 $(u - k)_+$ 与相对等周几何**的思想依然所向披靡！

下面我们给出德乔吉证明振荡衰减 $\operatorname{osc}_{B_{1/2}} u \le (1 - \theta_*)\operatorname{osc}_{B_2} u$ 的完整透明两步法——不借用任何 $\mathrm{BMO}$ 或 John–Nirenberg 外部引理，完全自给自足！

由方程对空间缩放 $x \mapsto x_0 + R x$ 及值域仿射变换 $u \mapsto a u + b$ 的绝对不变性，不妨归一化在半径为 $2$ 的球 $B_2 = B_2(0)$ 上考察满足 **$-1 \le u(x) \le 1$**（振幅 $\le 2$）的弱解 $u$。观察内球 $B_1$ 上的中位水平面 $\{u = 0\}$：集合 $\{x \in B_1 : u(x) \le 0\}$ 与 $\{x \in B_1 : u(x) \ge 0\}$ 的体积之和至少为 $|B_1|$，故必居其一测度 $\ge \frac{1}{2}|B_1|$。不妨设（否则以 $-u$ 代 $u$）：

$$\big|\{ x \in B_1 : u(x) \le 0 \}\big| \ge \frac{1}{2}|B_1| \tag{13.45}$$

几何图景清晰浮现：在球 $B_1$ 里，**至少有一半体积被死死钉在地面 $u \le 0$ 以下**，离天花板 $u = +1$ 隔着整整 $1$ 个单位的高度差！德乔吉问：在这种情况下，$u$ 还能在更小的核心球 $B_{1/2}$ 里触碰到天花板 $+1$ 吗？

**引理 13.3（De Giorgi 第一引理：临界小 $L^2$ 能量触发逐点削峰）** 存在仅依赖于 $(n, \Lambda/\theta)$ 的严格正常数 $\delta_0 > 0$，使得对 $B_1$ 上的任意弱下解 $w$，只要其正部能量足够微小：

$$\int_{B_1} w_+^2\,dx \le \delta_0 \quad \Longrightarrow \quad \underset{B_{1/2}}{\operatorname{ess\,sup}}\, w \le \frac{1}{2} \tag{13.46}$$

**证明**：
同步构造**收缩球序列** $r_m := \frac{1}{2}(1 + 2^{-m}) \downarrow \frac{1}{2}$ 与**爬升截断高度序列** $k_m := \frac{1}{2}(1 - 2^{-m}) \uparrow \frac{1}{2}\ (m = 0, 1, 2, \dots)$，并记第 $m$ 层超水平集能量为 $U_m := \int_{B_{r_m}} (w - k_m)_+^2\,dx$（注意 $r_0 = 1, k_0 = 0$，故 $U_0 = \int_{B_1} w_+^2\,dx \le \delta_0$）。

记第 $m+1$ 层超水平支集为 $A_{m+1} := \{x \in B_{r_{m+1}} : w(x) > k_{m+1}\}$。
1. **Chebyshev 高度差挤压测度**：凡在 $A_{m+1}$ 中的点，其前一层截断值必大于层间距 $w(x) - k_m > k_{m+1} - k_m = 2^{-(m+2)}$！故在 $B_{r_m} \supset A_{m+1}$ 上积分立得测度受前一层能量压制：
   $$|A_{m+1}| \le 2^{2m+4} \int_{A_{m+1}} (w - k_m)_+^2\,dx \le 16 \cdot 4^m U_m \tag{13.47}$$
2. **Hölder + Sobolev + Caccioppoli 催生超线性幂次 $1 + \frac{2}{n}$**：注意在 $B_{r_{m+1}}$ 上有 $(w - k_{m+1})_+ \le (w - k_m)_+ \cdot \mathbf{1}_{A_{m+1}}$。取中间过渡半径 $\tilde{r}_m = \frac{1}{2}(r_m + r_{m+1})$ 及截断帽函数 $\eta \in C_c^\infty(B_{\tilde{r}_m})$（$B_{r_{m+1}}$ 上 $\eta \equiv 1$，$|\nabla\eta| \lesssim 2^m$），先用 Hölder 不等式拆出 $|A_{m+1}|^{\frac{2}{n}}$，再相继调用 Sobolev 嵌入 $H^1_0 \hookrightarrow L^{\frac{2n}{n-2}}$ 与引理 13.2 的 Caccioppoli 不等式（在 $B_{\tilde{r}_m} \subset B_{r_m}$ 上）：
   $$\begin{aligned}
   U_{m+1} &= \int_{A_{m+1}} (w - k_{m+1})_+^2\,dx \le |A_{m+1}|^{\frac{2}{n}} \left( \int_{B_{r_{m+1}}} (w - k_m)_+^{\frac{2n}{n-2}}\,dx \right)^{\frac{n-2}{n}} \\
   &\le |A_{m+1}|^{\frac{2}{n}} \, C_S^2 \int_{B_{\tilde{r}_m}} \big|\nabla\big(\eta (w - k_m)_+\big)\big|^2\,dx \le |A_{m+1}|^{\frac{2}{n}} \, C_1 4^m \int_{B_{r_m}} (w - k_m)_+^2\,dx
   \end{aligned}$$
   将式（13.47）的 $|A_{m+1}| \le 16 \cdot 4^m U_m$ 代入上式，惊艳的**超线性二次收敛型递推不等式**跃然纸上：
   $$U_{m+1} \le C_0 B^m U_m^{1 + \frac{2}{n}} \qquad \big(\text{其中 } B := 4^{1 + \frac{2}{n}} > 1,\ C_0 = C_0(n, \Lambda/\theta) > 0\big) \tag{13.48}$$
3. **超指数归零归纳**：由于指数 $1 + \frac{2}{n} > 1$ 严格超线性，只需选定初始阈值 $\delta_0 := C_0^{-\frac{n}{2}} B^{-\frac{n^2}{4}} > 0$，令 $\mu := B^{\frac{n}{2}} > 1$，用数学归纳法立证对一切 $m \ge 0$ 皆有 $U_m \le \delta_0 \mu^{-m}$（验证：$U_0 \le \delta_0$，若 $U_m \le \delta_0 \mu^{-m}$，则 $U_{m+1} \le C_0 B^m \delta_0^{1+\frac{2}{n}} \mu^{-m(1+\frac{2}{n})} = \delta_0 \mu^{-(m+1)} \cdot \big[C_0 \delta_0^{\frac{2}{n}} \mu B^m \mu^{-\frac{2m}{n}}\big] = \delta_0 \mu^{-(m+1)} \cdot 1$！）。令 $m \to \infty$，控制收敛定理给出 $\int_{B_{1/2}} (w - \frac{1}{2})_+^2\,dx = \lim_{m\to\infty} U_m = 0$，即在 $B_{1/2}$ 上几乎处处 $w \le \frac{1}{2}$！$\blacksquare$

现在还差最后一步：在初始条件（13.45）中，我们只知道 $\{u > 0\} \cap B_1$ 的测度不超过 $\frac{1}{2}|B_1|$，它**并不小于极小的阈值 $\delta_0$**！怎么把超水平集的测度从 $\frac{1}{2}|B_1|$ 硬生生挤压到 $\delta_0$ 以下？这正是德乔吉惊才绝艳的第二引理——**等周过渡层“剥洋葱”引理**！

**引理 13.4（De Giorgi 第二引理：二进水平集剥洋葱与振荡严格衰减）** 设弱解 $u \in H^1(B_2)$ 满足 $-1 \le u \le 1$ 于 $B_2$，且满足半体积接地条件（13.45）。则对每一整数层 $j \in \mathbb{N}_0$，记渐近逼近天花板 $+1$ 的二进高度序列 $a_j := 1 - 2^{-j}$，超水平集 $E_j := \{x \in B_1 : u(x) > a_j\}$，以及相邻两层之间的**不相交洋葱壳过渡层** $D_j := E_j \setminus E_{j+1} = \{x \in B_1 : 1 - 2^{-j} < u(x) \le 1 - 2^{-(j+1)}\}$。存在普适整数层数 $K = K(n, \Lambda/\theta) \in \mathbb{N}$，使得在核心球 $B_{1/2}$ 内成立

$$\underset{B_{1/2}}{\operatorname{ess\,sup}}\, u \le 1 - 2^{-(K+1)}, \qquad \text{从而}\quad \operatorname{osc}_{B_{1/2}} u \le \big(1 - 2^{-(K+2)}\big)\operatorname{osc}_{B_2} u \tag{13.49}$$

**证明**：
固定第 $j$ 层洋葱壳（高度从 $a_j = 1 - 2^{-j}$ 爬升至 $a_{j+1} = 1 - 2^{-(j+1)}$，层高差为 $a_{j+1} - a_j = 2^{-(j+1)}$），构造被夹在两层之间的斜坡截断函数：

$$v_j(x) := \min\big( (u(x) - a_j)_+,\, 2^{-(j+1)} \big) \in H^1(B_1)$$

观察 $v_j$ 的三项美妙几何特征：
1. **零点锚定过半体积**：因为 $a_j \ge 0$，集合 $\{x \in B_1 : v_j(x) = 0\} = \{u \le a_j\} \supset \{u \le 0\}$ 的测度始终 $\ge \frac{1}{2}|B_1|$！对于 $B_1$ 上任何零点集占至少一半体积的函数 $v \in W^{1,1}(B_1)$，必成立无均值 $L^1$-Poincaré（离散相对等周）不等式 $\|v\|_{L^1(B_1)} \le C_{\mathrm{iso}}(n)\|\nabla v\|_{L^1(B_1)}$！（三行自证：记均值 $\bar{v} = \fint_{B_1} v$，在零点集 $\{v=0\}$ 上积分 $|\bar{v}| = |v - \bar{v}|$ 得 $\frac{1}{2}|B_1|\,|\bar{v}| \le \|v - \bar{v}\|_{L^1(B_1)}$，故 $\|v\|_{L^1(B_1)} \le \|v - \bar{v}\|_{L^1(B_1)} + |B_1|\,|\bar{v}| \le 3\|v - \bar{v}\|_{L^1(B_1)} \le 3 C_P(n)\|\nabla v\|_{L^1(B_1)}$！）。
2. **平台托底上层体积**：在内层 $E_{j+1} = \{u > a_{j+1}\}$ 上，$v_j$ 取满平台高度 $2^{-(j+1)}$，故左端积分下界为 $\|v_j\|_{L^1(B_1)} \ge 2^{-(j+1)} |E_{j+1}|$。
3. **梯度严格锁死在薄洋葱壳 $D_j$ 内**：在 $\{u \le a_j\}$ 与平台区 $\{u > a_{j+1}\}$ 上 $\nabla v_j$ 双双几乎处处为零，故 $\nabla v_j = \nabla u \cdot \mathbf{1}_{D_j}$！对 $D_j$ 应用 Cauchy–Schwarz 不等式，并对外球 $B_2 \supset B_1$ 上的下解 $(u - a_j)_+$ 调用引理 13.2 的 Caccioppoli 不等式（注意在 $B_2$ 上 $u \le 1 \implies (u - a_j)_+ \le 1 - a_j = 2^{-j} = 2 \cdot 2^{-(j+1)}$！）：
   $$\begin{aligned}
   2^{-(j+1)} |E_{j+1}| &\le \|v_j\|_{L^1(B_1)} \le C_{\mathrm{iso}} \int_{D_j} |\nabla u|\,dx \le C_{\mathrm{iso}} |D_j|^{\frac{1}{2}} \left( \int_{B_1} |\nabla(u - a_j)_+|^2\,dx \right)^{\frac{1}{2}} \\
   &\le C_{\mathrm{iso}} |D_j|^{\frac{1}{2}} \cdot \frac{4\Lambda}{\theta(2 - 1)} \left( \int_{B_2} (u - a_j)_+^2\,dx \right)^{\frac{1}{2}} \le C_2 \, |D_j|^{\frac{1}{2}} \cdot 2^{-(j+1)}
   \end{aligned} \tag{13.50}$$

**见证奇迹的时刻到了**：将式（13.50）最左端与最右端的指数小尺度因子 $2^{-(j+1)}$ **直接约掉**，两边平方并对 $j = 0, 1, \dots, K-1$ 连加 $K$ 层！由于包含单调性 $E_K \subset E_{j+1}\ (\forall j \le K-1)$，且所有洋葱壳过渡层 $D_0, D_1, \dots, D_{K-1} \subset B_1$ **两两互不相交**，它们的体积总和绝不可能超过母球体积 $|B_1|$：

$$K \, |E_K|^2 \le \sum_{j=0}^{K-1} |E_{j+1}|^2 \le C_2^2 \sum_{j=0}^{K-1} |D_j| \le C_2^2 |B_1| \quad \Longrightarrow \quad |E_K| \le \frac{C_2 |B_1|^{\frac{1}{2}}}{\sqrt{K}} \tag{13.51}$$

几何直觉一目了然：每一次水平集想要从接地层跨向更高一层而保持顶层体积 $|E_K|$ 不缩水，就必须支付一块正比于 $|E_K|^2$ 的过渡壳体积 $|D_j|$ 以缓和梯度能量；但在有限的单位球 $B_1$ 里，最多只能塞下有限多层这样厚的洋葱皮！

只需选定固定的正整数层数 $K := \left\lceil \frac{C_2^2 |B_1|}{\delta_0^2} \right\rceil + 1$（其中 $\delta_0$ 为引理 13.3 的临界常数），立得 $|E_K| \le \delta_0$！此时考察线性重标度后的顶层残余函数：

$$w_K(x) := 2^K \big( u(x) - (1 - 2^{-K}) \big)$$

作为 $u$ 的正仿射变换，$w_K$ 依然是同一粗糙椭圆方程的弱解；且在 $B_1$ 上，由 $u \le 1$ 知 $(w_K)_+ \le 2^K \cdot 2^{-K} = 1$，并且 $(w_K)_+$ 仅在 $E_K = \{u > 1 - 2^{-K}\}$ 上非零！因此

$$\int_{B_1} (w_K)_+^2\,dx \le \int_{E_K} 1^2\,dx = |E_K| \le \delta_0$$

精准触发引理 13.3！于是在核心球 $B_{1/2}$ 上必有 $w_K \le \frac{1}{2}$ a.e.，还原回 $u$ 即为 $u(x) \le 1 - 2^{-K} + \frac{1}{2}\cdot 2^{-K} = 1 - 2^{-(K+1)}$！结合下界 $u \ge -1$，振幅被硬生生削去了固定比例 $\theta_* = 2^{-(K+2)} > 0$，式（13.49）及整个 De Giorgi 定理彻底得证！$\blacksquare$

![图 13.6：De Giorgi 水平集“剥洋葱”几何——等周过渡层排斥与同心球振荡压缩](./img/fig_13_6.png)

*图 13.6：德乔吉（De Giorgi）水平集“剥洋葱”证明的几何图解。(a) 当 $B_1$ 内至少一半体积位于 $u \le 0$ 时，等周不等式与 Caccioppoli 能量界强迫每一层二进爬升支付正比于 $|E_{j+1}|^2$ 的不相交洋葱壳体积 $|D_j|$，迫使第 $K$ 层超水平集萎缩至 $|E_K| \le \delta_0$ 并在内球 $B_{1/2}$ 内削去峰值；(b) 振幅沿同心收缩球列按几何级数衰减，夹逼出局部 $C^{0,\gamma}$ Hölder 连续锥。*

### 13.4.4 计算实验室：分形粗糙介质中的自发平滑与 De Giorgi 指数实测

为了让读者亲眼见证“极度破碎的电导率介质如何孕育出柔顺光滑的椭圆弱解”，我们针对全书规划的计算实验主题 `sec13_04_de_giorgi_rough_media.py` 阐述数值保结构离散原理与核心算法。

#### 数值离散的物理保结构铁律：为什么粗糙介质必须用调和平均有限体积法？
设二维正方形区域 $\Omega = (-1, 1)^2$ 上给定一幅处处不连续的多尺度分形/白噪声电导率场 $a(x_1, x_2) \in [\theta, \Lambda] = [1.0, 50.0]$（对比度高达 $50:1$，相邻网格单元间随时发生剧烈阶跃跳变），求解 $-\nabla\cdot(a(x)\nabla u) = 0$，Dirichlet 边界赋予马鞍电势 $u|_{\partial\Omega} = x_1^2 - x_2^2$。

若天真地将方程展开为 $-a\Delta u - \nabla a \cdot \nabla u = 0$ 用传统有限差分离散，在跳变界面处差商 $\nabla_h a \sim O(h^{-1})$ 立即发散报错！即便改用算术平均界面电导率 $a_{i+1/2, j}^{\mathrm{arith}} = \frac{1}{2}(a_{i,j} + a_{i+1,j})$，当一侧接近绝缘体（$\theta \ll \Lambda$）时也会严重高估跨界面漏电流，破坏离散弱解收敛阶。正确的**物理保通量离散格式**是**调和平均单元中心有限体积法（Harmonic-Averaged Cell-Centered FVM）**：将两个相邻控制体单元 $(i,j)$ 与 $(i+1,j)$ 看作串联电阻，严格强制交界面处第 12 章 §12.2 的法向热通量连续条件 $q_{i+1/2,j} = -a_{i,j}\frac{u_{\mathrm{face}} - u_{i,j}}{h/2} = -a_{i+1,j}\frac{u_{i+1,j} - u_{\mathrm{face}}}{h/2}$，消去界面未知温度 $u_{\mathrm{face}}$ 后自动导出**调和平均跨面电导率**：

$$a_{i+\frac{1}{2}, j}^{\mathrm{harm}} := \frac{2\, a_{i,j}\, a_{i+1,j}}{a_{i,j} + a_{i+1,j}} \in [\theta, \Lambda] \tag{13.52}$$

由此生成的对称正定五点稀疏刚度矩阵 $K_h$ 严格满足离散极值原理与离散 Caccioppoli 能量守恒，无需对 $a(x)$ 做任何人为磨光即可精确捕捉真实粗糙弱解！下面给出自包含的核心求解与同心圆振荡斜率测量 Python 代码：

```python
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

def solve_rough_elliptic_and_measure_holder(N=512, theta=1.0, Lambda=50.0, seed=2026):
    """在 N×N 精细网格上生成多尺度分形+白噪声粗糙电导率场 a(x)∈[theta, Lambda],
    用调和平均保通量有限体积法求解 -div(a(x) grad u) = 0 并实测原点同心圆 Hölder 指数。"""
    rng = np.random.default_rng(seed)
    h = 2.0 / N
    xc = np.linspace(-1.0 + 0.5 * h, 1.0 - 0.5 * h, N)
    X, Y = np.meshgrid(xc, xc, indexing='ij')

    # 1. 构造处处不连续的多尺度二进棋盘格 + 像素级白噪声粗糙介质 a(x) ∈ [theta, Lambda]
    raw = rng.choice([0.0, 1.0], size=(N, N))
    for scale in (4, 16, 64):
        coarse = rng.uniform(0.0, 1.0, size=(N // scale, N // scale))
        raw += np.kron(coarse, np.ones((scale, scale)))
    # 非线性阈值二值/多值化，保留锐利微观断裂面并严格夹逼在 [theta, Lambda]
    a_field = np.where(np.sin(7.0 * raw) > 0.0, Lambda, theta) * rng.uniform(0.6, 1.0, (N, N))
    a_field = np.clip(a_field, theta, Lambda)

    # 2. 组装调和平均有限体积稀疏线性系统 K_h u_h = rhs (Dirichlet 边值 u = x^2 - y^2)
    ax = 2.0 * a_field[:-1, :] * a_field[1:, :] / (a_field[:-1, :] + a_field[1:, :])
    ay = 2.0 * a_field[:, :-1] * a_field[:, 1:] / (a_field[:, :-1] + a_field[:, 1:])

    diag = np.zeros((N, N))
    rhs = np.zeros((N, N))
    # 内部通量耦合
    diag[:-1, :] += ax; diag[1:, :] += ax
    diag[:, :-1] += ay; diag[:, 1:] += ay
    # 四周物理边界半步长 Ghost/Dirichlet 通量 (距离 h/2 -> 权重 2*a_boundary)
    u_bc_left, u_bc_right = (-1.0)**2 - xc**2, (1.0)**2 - xc**2
    u_bc_bot,  u_bc_top   = xc**2 - (-1.0)**2, xc**2 - (1.0)**2
    diag[0, :]  += 2.0 * a_field[0, :];  rhs[0, :]  += 2.0 * a_field[0, :]  * u_bc_left
    diag[-1, :] += 2.0 * a_field[-1, :]; rhs[-1, :] += 2.0 * a_field[-1, :] * u_bc_right
    diag[:, 0]  += 2.0 * a_field[:, 0];  rhs[:, 0]  += 2.0 * a_field[:, 0]  * u_bc_bot
    diag[:, -1] += 2.0 * a_field[:, -1]; rhs[:, -1] += 2.0 * a_field[:, -1] * u_bc_top

    idx = np.arange(N * N).reshape(N, N)
    rows = np.concatenate([idx.ravel(), idx[:-1,:].ravel(), idx[1:,:].ravel(),
                           idx[:,:-1].ravel(), idx[:,1:].ravel()])
    cols = np.concatenate([idx.ravel(), idx[1:,:].ravel(), idx[:-1,:].ravel(),
                           idx[:,1:].ravel(), idx[:,:-1].ravel()])
    vals = np.concatenate([diag.ravel(), -ax.ravel(), -ax.ravel(), -ay.ravel(), -ay.ravel()])
    K_mat = sp.csc_matrix((vals, (rows, cols)), shape=(N * N, N * N))
    u_sol = spla.spsolve(K_mat, rhs.ravel()).reshape(N, N)

    # 3. 沿同心圆序列 B_r(x_0) 实测振幅 osc_{B_r} u 并做双对数线性回归提取 Hölder 指数
    x0, y0 = 0.25, 0.10  # 取梯度非退化的一般内点避免马鞍驻点二次偶对称高估
    dist = np.hypot(X - x0, Y - y0)
    radii = np.geomspace(4.0 * h, 0.55, 18)
    osc = np.array([u_sol[dist <= r].max() - u_sol[dist <= r].min() for r in radii])
    gamma_emp, intercept = np.polyfit(np.log(radii), np.log(osc), 1)
    return X, Y, a_field, u_sol, radii, osc, gamma_emp
```

运行上述实验会展现出一幕极具视觉冲击力的对比：输入电导率场 `a_field` 犹如杂乱无章的黑白雪花与碎石马赛克，在每一个网格像素边缘发生 $50:1$ 断崖跳变；然而解出的电势曲面 `u_sol` 却宛如一袭被熨平的丝绸马鞍，虽然沿切过材质跳变界的截线上梯度 $\nabla u$ 呈锯齿状折角震荡（印证 $u \notin C^1$），但电势值本身连续柔顺，且在同心圆双对数图 $\ln(\operatorname{osc}_{B_r} u)$ 对 $\ln r$ 上拉出一条笔直的幂律衰减直线，实测斜率 $\hat{\gamma} > 0$ 铁证如山地印证了 De Giorgi–Nash–Moser 振荡衰减定理！

![图 13.7：极端粗糙白噪声/分形介质（50:1 跳变）中椭圆弱解的自发平滑曲面与同心圆振荡幂律标度实测](./img/fig_13_7.png)

*图 13.7：极端粗糙介质中散度椭圆弱解自发平滑的数值实验（`sec13_04_de_giorgi_rough_media.py`）。(a) 含 $50:1$ 像素级随机跳变与多尺度断层的电导率场 $a(x)$；(b) 保通量调和平均有限体积法求出的连续柔顺电势曲面 $u$ 及横截面电势/梯度对比；(c) 同心圆振幅双对数实测验证幂律衰减 $\operatorname{osc}_{B_r} u \lesssim r^\gamma$，涵盖随机分形介质与理论最严苛棋盘格奇异下界。*

---

## 13.5 高维向量场的警钟：De Giorgi 椭圆方程组不连续奇异解反例

### 13.5.1 从标量温度到耦合弹性与液晶场：希尔伯特第 19 问题能推广到向量组吗？

1960 年前后，当 De Giorgi、Nash 与 Moser 彻底征服了任意空间维数 $n$ 的**标量**散度型粗糙椭圆方程之后，整个偏微分方程与几何分析学界沉浸在一片乐观情绪之中。人们极其自然地将目光投向了物理内涵更丰富的**多分量耦合散度型椭圆方程组（Elliptic Systems）**——未知量不再是单一标量温度 $u(x) \in \mathbb{R}$，而是三维弹性体的位移向量 $\mathbf{u}(x) = (u^1(x), \dots, u^N(x))^\top \in \mathbb{R}^N$（回顾第 12 章 §12.4 线性弹性 Lamé–Navier 方程组）或向列相液晶分子的指向矢场：

$$-\sum_{j=1}^N \sum_{\alpha,\beta=1}^n \partial_{x_\alpha}\Big( A_{ij}^{\alpha\beta}(x)\, \partial_{x_\beta} u^j(x) \Big) = 0, \qquad i = 1, \dots, N \tag{13.53}$$

*(注：在本节耦合方程组标准记法中，希腊指标 $\alpha, \beta \in \{1, \dots, n\}$ 专指底空间坐标分量下标，拉丁指标 $i, j \in \{1, \dots, N\}$ 专指目标向量场分量上下标，切勿与多重指标混淆；Hölder 连续指数仍严格记为 $\gamma$。)*

假定四阶刚度张量 $A_{ij}^{\alpha\beta}(x) \in L^\infty(\Omega)$ 对几乎处处 $x \in \Omega$ 满足**最强的一致 Legendre 椭圆条件**——对一切 $N \times n$ 实矩阵 $\xi = (\xi_\alpha^i)$ 皆有

$$\theta |\xi|^2 \le \sum_{i,j=1}^N \sum_{\alpha,\beta=1}^n A_{ij}^{\alpha\beta}(x)\,\xi_\alpha^i \xi_\beta^j \le \Lambda |\xi|^2, \qquad |\xi|^2 := \sum_{i=1}^N \sum_{\alpha=1}^n (\xi_\alpha^i)^2 \tag{13.54}$$

这保证了对应的二次变分能量泛函 $\mathcal{E}[\mathbf{v}] = \frac{1}{2}\int_\Omega A_{ij}^{\alpha\beta}(x)\partial_{x_\beta} v^j \partial_{x_\alpha} v^i\,dx$ 在向量空间 $H^1_0(\Omega; \mathbb{R}^N)$ 上严格凸且强制，从而对任意边界位移唯一存在有限能量弱解 $\mathbf{u} \in H^1(\Omega; \mathbb{R}^N)$。更令人鼓舞的是，早在 1938 年，Morrey 就已经严格证明了：**当底空间维数 $n = 2$ 时，任意分量数 $N \ge 1$ 的一致椭圆方程组弱解确实自动 $C^{0,\gamma}$ 连续！**

于是，从 1957 年到 1968 年整整十一年间，全世界最顶尖的分析学家都在全力冲击“三维及高维（$n \ge 3$）粗糙椭圆方程组的 De Giorgi–Nash–Moser 定理”，企图一举证明非线性超弹性力学与高维向量变分极小解处处光滑。

1968 年 3 月，一声惊雷震碎了所有人的幻梦——投下这枚重磅炸弹的不是别人，正是十一年前亲手开启奇迹的**恩尼奥·德乔吉本人**！在短短三页纸的传世短文《Un esempio di estremali discontinue per un problema variazionale di tipo ellittico》中，德乔吉在三维及一切 $n \ge 3$ 维空间里显式构造了一个对称、有界可测且满足最强一致椭圆条件（13.54）的变分能量泛函，其唯一能量极小解在光滑边界条件下竟然在原点**炸裂出不可消除的拓扑奇点**！

### 13.5.2 刺猬拓扑奇点 $\mathbf{u}(x) = \frac{x}{|x|}$ 的透明构造与逐行验证

为了最直观地洞察高维向量场的断裂机制，我们展示德乔吉反例家族中最具几何震撼力的有界间断原型——**径向单位刺猬向量场（Hedgehog Singularity，由 De Giorgi 1968 与 Giusti–Miranda 1968 发展确立）**。无需任何高深工具，读者仅凭多元微积分便可逐行验算全部细节！

**定理 13.6（高维耦合椭圆方程组刺猬断裂反例，$n \ge 3$）** 设空间维数 **$n \ge 3$**，目标维数 $N = n$，取开单位球 $\Omega = B_1(0) \subset \mathbb{R}^n$。考察从球心向四面八方呈放射状张开的单位**刺猬向量场**：

$$\mathbf{u}(x) := \frac{x}{|x|} = \left(\frac{x_1}{|x|}, \dots, \frac{x_n}{|x|}\right)^\top, \qquad x \in B_1(0) \setminus \{0\} \tag{13.55}$$

并定义 $B_1(0)$ 上的对称四阶刚度张量 $A_{ij}^{\alpha\beta}(x) \in L^\infty(B_1(0))$ 为

$$A_{ij}^{\alpha\beta}(x) := \delta_{ij}\delta_{\alpha\beta} + b_{i\alpha}(x)\, b_{j\beta}(x), \qquad \text{其中}\quad b_{i\alpha}(x) := \delta_{i\alpha} + \frac{2}{n - 2}\,\frac{x_i x_\alpha}{|x|^2} \tag{13.56}$$

则以下三条看似水火不容的性质**同时严格成立**：
1. **（最强对称一致椭圆性）** $A_{ij}^{\alpha\beta}(x) = A_{ji}^{\beta\alpha}(x)$ 有界可测，且对一切矩阵 $\xi \in \mathbb{R}^{n\times n}$ 满足式（13.54），椭圆下界 $\theta = 1$，上界 $\Lambda = n + \left(\frac{n}{n-2}\right)^2 < \infty$（三维 $n = 3$ 时 $\theta = 1, \Lambda = 12$）。
2. **（实解析边值下的唯一全局能量极小弱解）** $\mathbf{u} \in H^1(B_1; \mathbb{R}^n) \cap L^\infty(B_1; \mathbb{R}^n)$，其在球面边界 $\partial B_1(0)$ 上的迹恰好是**无穷阶光滑的线性恒等映射 $\mathbf{u}|_{\partial B_1}(x) = x \in C^\infty(\partial B_1; \mathbb{R}^n)$**！且 $\mathbf{u}$ 是耦合椭圆方程组（13.53）在**整个球 $B_1(0)$（包含原点！）**上的弱解，更是严格凸二次能量泛函
   $$\mathcal{E}[\mathbf{v}] := \frac{1}{2}\int_{B_1(0)} \left[ |\nabla \mathbf{v}|^2 + \left( \operatorname{div}\mathbf{v} + \frac{2}{n - 2}\sum_{i,\alpha=1}^n \frac{x_i x_\alpha}{|x|^2}\partial_{x_\alpha} v^i \right)^2 \right] dx \tag{13.57}$$
   在给定光滑边值 $\mathbf{v}|_{\partial B_1}(x) = x$ 下的**唯一全局极小点**！
3. **（原点拓扑撕裂间断）** 无论对 $\mathbf{u}$ 在任何零测集上如何修改，它在原点 $x = 0$ 处**剧烈间断**：对任意极小半径 $r > 0$，内球振幅恒为满幅常数 $\operatorname{osc}_{B_r(0)} \mathbf{u} \equiv 2$（沿反向射线 $\pm t e_1$ 极限分别为 $\pm e_1$），彻底粉碎了 $n \ge 3$ 维椭圆方程组的内部连续性！

**证明**：
记径向距离 $r = |x|$，单位方向向量 $\omega_i = \frac{x_i}{r}$。

**第一步：验证最强椭圆性（性质 1）。**
对任意矩阵 $\xi = (\xi_\alpha^i) \in \mathbb{R}^{n\times n}$，展开二次型得 $\sum_{i,j,\alpha,\beta} A_{ij}^{\alpha\beta}(x)\xi_\alpha^i \xi_\beta^j = |\xi|^2 + \big(\sum_{i,\alpha} b_{i\alpha}(x)\xi_\alpha^i\big)^2$。由于第二项是一个实数的完全平方（$\ge 0$），下界 $|\xi|^2$（$\theta = 1$）无条件成立！而上界由 Cauchy–Schwarz 不等式给出 $|\xi|^2 + |b(x)|^2 |\xi|^2$，直接计算 $|b(x)|^2 = \sum_{i,\alpha} \big(\delta_{i\alpha} + \frac{2}{n-2}\omega_i\omega_\alpha\big)^2 = n + \frac{4}{n-2} + \frac{4}{(n-2)^2} = (n - 1) + \big(\frac{n}{n-2}\big)^2$，故上界常数为 $\Lambda = n + \big(\frac{n}{n-2}\big)^2$。

**第二步：验证 $H^1(B_1; \mathbb{R}^n)$ 有限能量性与维数门槛 $n \ge 3$。**
在 $x \neq 0$ 处对 $u^j(x) = \frac{x_j}{r}$ 求偏导：

$$\partial_{x_\beta} u^j(x) = \frac{\delta_{j\beta}}{r} - \frac{x_j x_\beta}{r^3} = \frac{1}{r}\big(\delta_{j\beta} - \omega_j \omega_\beta\big) \tag{13.58}$$

平方求和得 $|\nabla \mathbf{u}(x)|^2 = \frac{1}{r^2}\sum_{j,\beta}(\delta_{j\beta} - \omega_j\omega_\beta)^2 = \frac{n - 1}{r^2}$。在 $n$ 维球坐标下积分：

$$\int_{B_1(0)} |\nabla \mathbf{u}(x)|^2\,dx = (n - 1)|S^{n-1}| \int_0^1 \frac{1}{r^2} \cdot r^{n-1}\,dr = (n - 1)|S^{n-1}| \int_0^1 r^{n-3}\,dr = \frac{n - 1}{n - 2}|S^{n-1}| < \infty$$

看清指数 $r^{n-3}$：**恰好当且仅当 $n \ge 3$ 时积分收敛**！（二维 $n = 2$ 时 $\int_0^1 r^{-1}\,dr = +\infty$，刺猬场被无限大的梯度能量直接逐出了 $H^1$ 空间，这也从侧面印证了 Morrey 二维连续性定理的精确性！）。再结合挖心小球表面通量估计 $\big|\int_{\partial B_\varepsilon(0)} \mathbf{u}\,\nu_\beta \varphi\,dS\big| \le C \varepsilon^{n-1} \to 0\ (\varepsilon \downarrow 0)$，式（13.58）确为全球 $B_1(0)$ 上的真实弱导数，$\mathbf{u} \in H^1(B_1; \mathbb{R}^n)$。

**第三步：逐项验算耦合散度方程弱解恒等式（性质 2）。**
先在 $x \neq 0$ 处计算双指标缩并 $\sum_{j,\beta=1}^n b_{j\beta}(x)\partial_{x_\beta} u^j(x)$。注意单位球面切投影矩阵 $(\delta_{j\beta} - \omega_j\omega_\beta)$ 与法向并矢 $\omega_j\omega_\beta$ **严格正交**：$\sum_{j,\beta} \omega_j\omega_\beta(\delta_{j\beta} - \omega_j\omega_\beta) = 1 - 1 = 0$！因此只有 $\delta_{j\beta}$ 项存活：

$$\sum_{j,\beta=1}^n b_{j\beta}(x)\partial_{x_\beta} u^j(x) = \sum_{j,\beta=1}^n \delta_{j\beta} \frac{1}{r}(\delta_{j\beta} - \omega_j\omega_\beta) = \frac{n - 1}{r}$$

由此写出总应力通量张量 $F_i^\alpha(x) := \sum_{j,\beta=1}^n A_{ij}^{\alpha\beta}(x)\partial_{x_\beta} u^j(x)$：

$$F_i^\alpha(x) = \partial_{x_\alpha} u^i(x) + \frac{n - 1}{r}\, b_{i\alpha}(x) = \left(\frac{\delta_{i\alpha}}{r} - \frac{x_i x_\alpha}{r^3}\right) + (n - 1)\left(\frac{\delta_{i\alpha}}{r} + \frac{2}{n - 2}\,\frac{x_i x_\alpha}{r^3}\right) \tag{13.59}$$

利用两个基础散度公式：$\sum_{\alpha=1}^n \partial_{x_\alpha}\big(\frac{\delta_{i\alpha}}{r}\big) = \partial_{x_i}(r^{-1}) = -\frac{x_i}{r^3}$ 以及

$$\sum_{\alpha=1}^n \partial_{x_\alpha}\left(\frac{x_i x_\alpha}{r^3}\right) = \sum_{\alpha=1}^n \left(\frac{\delta_{i\alpha} x_\alpha + x_i \delta_{\alpha\alpha}}{r^3} - \frac{3 x_i x_\alpha^2}{r^5}\right) = \frac{(1 + n - 3)x_i}{r^3} = \frac{(n - 2)x_i}{r^3}$$

我们在 $x \neq 0$ 处直接对式（13.59）求散度 $\sum_{\alpha=1}^n \partial_{x_\alpha} F_i^\alpha(x)$：
- 第一项（标准拉普拉斯 $\Delta u^i$）给出：$-\frac{x_i}{r^3} - \frac{(n - 2)x_i}{r^3} = -\frac{(n - 1)x_i}{r^3}$；
- 第二项（各向异性耦合项）中系数 $\frac{2}{n-2}$ 与导数弹出的 $(n-2)$ **精准约分**：$(n - 1)\big(-\frac{x_i}{r^3} + \frac{2}{n-2}\cdot \frac{(n-2)x_i}{r^3}\big) = +\frac{(n - 1)x_i}{r^3}$！

两项相加**逐点恒等于零**：$\sum_{\alpha=1}^n \partial_{x_\alpha} F_i^\alpha(x) \equiv 0\ (x \neq 0)$！

最后检验原点 $x = 0$ 是否隐藏着 Dirac $\delta_0$ 点源残差：任取光滑检验向量 $\boldsymbol{\varphi} \in C_c^\infty(B_1; \mathbb{R}^n)$，在挖去半径 $\varepsilon > 0$ 小球的环域 $B_1 \setminus B_\varepsilon(0)$ 上分部积分。由于 $|F_i^\alpha(x)| \le \frac{C}{r}$，内球面 $\partial B_\varepsilon(0)$ 上的边界通量积分为

$$\left|\int_{\partial B_\varepsilon(0)} \sum_{i,\alpha=1}^n F_i^\alpha(x)\frac{x_\alpha}{\varepsilon}\varphi^i(x)\,dS(x)\right| \le \frac{C}{\varepsilon}\|\boldsymbol{\varphi}\|_{L^\infty} |\partial B_\varepsilon(0)| = C'|S^{n-1}|\|\boldsymbol{\varphi}\|_{L^\infty}\, \varepsilon^{n - 2} \longrightarrow 0 \quad (\varepsilon \downarrow 0)$$

再次得益于 **$n \ge 3 \implies n - 2 \ge 1 > 0$**，原点边界项消失得无影无踪！故在全球 $B_1(0)$ 上成立弱形式 $\int_{B_1} A_{ij}^{\alpha\beta}\partial_{x_\beta} u^j \partial_{x_\alpha}\varphi^i\,dx = 0$。最后由二次能量 $\mathcal{E}$ 的严格凸性（对任意非零扰动 $\boldsymbol{\varphi} \in H^1_0(B_1;\mathbb{R}^n)$ 有 $\mathcal{E}[\mathbf{u} + \boldsymbol{\varphi}] = \mathcal{E}[\mathbf{u}] + 0 + \frac{1}{2}\int A\nabla\boldsymbol{\varphi}\cdot\nabla\boldsymbol{\varphi} > \mathcal{E}[\mathbf{u}]$），$\mathbf{u}(x) = \frac{x}{|x|}$ 确为全宇宙唯一的全局能量极小点！$\blacksquare$

*(历史补注：在 De Giorgi 1968 年的原始短文中，他选取了另一组有理系数 $b_{i\alpha}(x) = (n-2)\delta_{i\alpha} + n\frac{x_i x_\alpha}{|x|^2}$，对应的弱解形如 $\mathbf{u}(x) = |x|^{-\sigma} x$，其中指数 $\sigma > 1$，在原点甚至**无界冲向无穷大**，连 Moser 局部有界性 $L^2 \to L^\infty$ 都一并击穿！紧接着在同年，Giusti 与 Miranda 巧妙注意到刺猬解满足 $|\mathbf{u}(x)| \equiv 1$，遂将式（13.56）中的粗糙位置因子 $\frac{x_i x_\alpha}{|x|^2}$ 替换为关于未知向量本身的**实解析函数** $\frac{4 u^i u^\alpha}{(1 + |\mathbf{u}|^2)^2}$，在高维构造出了系数**实解析**的拟线性椭圆方程组奇异解，正式宣告向量版希尔伯特第 19 问题在高维彻底不成立！)*

### 13.5.3 几何与拓扑解剖：实轴全序性的丧失、球面同伦群 $\pi_{n-1}(S^{n-1}) = \mathbb{Z}$ 与偏正则性新纪元

面对定理 13.6 这个触目惊心的反例，我们必须追问到底：**究竟是什么几何恶魔，让在标量世界无坚不摧的 De Giorgi–Nash–Moser 定理，一踏入三维向量场就折戟沉沙？**

答案深藏在**实轴代数全序性**与**高维球面拓扑同伦群**的两重决裂之中：

1. **代数层面：标量水平集截断与模长次解性的彻底消亡**
   回顾 §13.4，无论是德乔吉的水平集截断 $(u - k)_+$ 还是莫泽的幂次乘子 $u^\beta$，其全部推演都建立在**一维实数轴 $\mathbb{R}$ 具有全序结构（Total Order）**之上——标量值想要从 $-1$ 变到 $+1$，就必须老老实实穿过中间每一层水平面 $\{u = a_j\}$。
   而在高维目标空间 $\mathbb{R}^n\ (n \ge 3)$ 中，向量没有天然大小顺序！如果有人试图退而求其次，去考察向量模长 $|\mathbf{u}(x)|$，请看我们的刺猬场 $\mathbf{u}(x) = \frac{x}{|x|}$：**它的模长在全球内恒等于常数 $|\mathbf{u}(x)| \equiv 1 \in C^\infty$**，平滑得不能再平滑，却把所有方向剧烈旋转的角向奇点隐藏得干干净净！而一旦耦合张量 $A_{ij}^{\alpha\beta}$ 含有非对角交叉项 $b_{i\alpha} b_{j\beta}$（将散度 $\operatorname{div}\mathbf{u}$ 与径向拉伸捆绑耦合），分量之间互相注入能量，$|\mathbf{u}|$ 甚至不再满足标量下解不等式（相反，如果是对角解耦系 $A_{ij}^{\alpha\beta}(x) = a^{\alpha\beta}(x)\delta_{ij}$，即所谓的 Uhlenbeck 结构，则每个分量或模长重新受控，正则性立刻恢复！）。

2. **物理与拓扑层面：三维体积空洞膨胀划算过刺猬奇点撕裂（$9|B_1| < 14|B_1|$！）**
   让我们算一笔震撼人心的三维（$n = 3$）物理能量账！在单位球面边界 $\partial B_1 = S^2$ 上，给定的光滑边值 $\mathbf{v}|_{\partial S^2}(x) = x$ 将球面映为自身，携带着非平凡的**拓扑绕数（Brouwer 映射度 $\deg = +1 \in \pi_2(S^2) \cong \mathbb{Z}$）**。拓扑学铁律（Brouwer 不动点/无收缩定理）断言：**任何连续延拓进实心球 $\bar{B}_1$ 内部的向量场 $\mathbf{v}$，都绝对无法保持单位模长，必定在球内某处被压缩过零点 $\mathbf{v}(x_*) = \mathbf{0}$！**
   - 考察最自然的光滑线性延拓 $\mathbf{v}_{\mathrm{smooth}}(x) = x \in C^\infty(\bar{B}_1; \mathbb{R}^3)$：它在球内处处连续地将长度压缩至零，为此付出了均匀的体积膨胀散度代价。代入三维（$n=3$，此时 $b_{i\alpha} = \delta_{i\alpha} + 2\omega_i\omega_\alpha$）能量泛函（13.57）精确计算：因 $\partial_{x_\alpha} v^i_{\mathrm{smooth}} = \delta_{i\alpha}$，有 $|\nabla \mathbf{v}_{\mathrm{smooth}}|^2 = 3$，而耦合散度项为 $\sum_{i,\alpha}(\delta_{i\alpha} + 2\omega_i\omega_\alpha)\delta_{i\alpha} = 3 + 2 = 5$！于是光滑场的能量密度恒为 $\frac{1}{2}(3 + 5^2) = 14$，总能量为
     $$\mathcal{E}[\mathbf{v}_{\mathrm{smooth}}] = 14\, |B_1| \approx 58.64 \tag{13.60}$$
   - 反观在原点**撕裂出一个拓扑点缺陷**的刺猬场 $\mathbf{u}_{\mathrm{hedgehog}}(x) = \frac{x}{|x|}$：它拒绝在球内任何一点压缩模长，始终维持 $|\mathbf{u}| = 1$ 以躲避高昂的径向散度惩罚！由式（13.58）与第三步结果，在三维中 $|\nabla \mathbf{u}|^2 = \frac{2}{r^2}$，耦合项仅为 $\frac{2}{r}$，能量密度为 $\frac{1}{2}\big(\frac{2}{r^2} + \frac{4}{r^2}\big) = \frac{3}{r^2}$！在三维球体积元 $4\pi r^2\,dr$（注意 $|S^2| = 4\pi = 3|B_1|$）下，$r^2$ 与 $r^{-2}$ **恰好抵消**，算出总能量仅为
     $$\mathcal{E}[\mathbf{u}_{\mathrm{hedgehog}}] = \int_0^1 \frac{3}{r^2} \cdot 4\pi r^2\,dr = 12\pi = 9\, |B_1| \approx 37.70 \;<\; 14\, |B_1| = \mathcal{E}[\mathbf{v}_{\mathrm{smooth}}] \tag{13.61}$$
   **整整节省了超过 $35\%$ 的总变分能量！** 这就是大自然在三维向列相液晶滴（第 22 章 §22.3）与非线性超弹性固体发生空穴断裂（Cavitation）时的真实物理抉择：当材料强烈抗拒体积压缩而三维球心处的角向弯曲能积分 $\int_0^1 r^{-2}\cdot r^2\,dr$ 又恰好有限时，**在中心扯破一个拓扑刺猬奇点，在能量上远比平滑妥协划算得多！**

> **【通往下游前沿的航标：从全局光滑幻灭到偏正则性（Partial Regularity）的浴火重生】**
> 德乔吉 1968 年的反例非但没有终结椭圆方程组理论，反而催生了当代几何分析最核心的范式——**$\varepsilon$-正则性与偏正则性理论（Morrey, Giusti–Miranda, Giaquinta, Evans）**：尽管高维非线性椭圆系统或几何变分问题无法避免拓扑奇点，但奇点绝不能随意弥漫全空间！只要在某个微观球 $B_r(x_0)$ 上的重标度无量纲能量低于临界量子阈值：$r^{2-n}\int_{B_r(x_0)} |\nabla \mathbf{u}|^2\,dx < \varepsilon_0$，吹胀紧性（Blow-up）就能强迫局部解退化回常系数线性系统从而重获 $C^{1,\gamma}$ 光滑性！结合覆盖引理，这严格锁死了奇异集 $\Sigma$ 的几何体量——例如拟线性椭圆系统与驻定调和映照的奇异集 Hausdorff 维数至多为 **$\dim_{\mathcal{H}}(\Sigma) \le n - 2$**（在三维空间中最多只是孤立点缺陷或一维涡丝线，正如刺猬原点 $\dim_{\mathcal{H}}(\{0\}) = 0 \le 1$！）。这一宏伟思想将在本书后续篇章中屡建奇功：
> - 在 **第 20 章 §20.3** 中，Caffarelli–Kohn–Nirenberg 将其推广至抛物时空柱，证出三维不可压缩 Navier–Stokes 湍流可能存在的爆破奇点集一维抛物 Hausdorff 测度为零；
> - 在 **第 21 章 §21.4** 与 **第 22 章 §22.2–§22.4** 中，它将化身为自由边界奇异集分层、八维 Simons 极小锥维数跃迁与二维调和映照能量气泡剥离的显微镜！

![图 13.8：三维刺猬拓扑奇点 $\mathbf{u}(x) = x/|x|$——能量极小撕裂机制（$9|B_1| < 14|B_1|$）与标量/向量拓扑分水岭](./img/fig_13_8.png)

*图 13.8：高维耦合椭圆方程组的 De Giorgi 刺猬拓扑奇点反例（定理 13.6）。(a1)–(a2) 在三维球面光滑边值 $\mathbf{v}|_{\partial B_1} = x$（拓扑度 $+1$）约束下，球心撕裂的单位刺猬场 $\mathbf{u}(x) = x/|x|$ 规避了径向散度惩罚，其总变分能量 $9|B_1|$ 严格低于光滑线性延拓的 $14|B_1|$，迫使唯一能量极小解自发产生原点间断；(b) 径向球壳能量积分 $\int_0^1 r^{n-3}\,dr$ 揭示了二维全局连续与三维及以上允许拓扑点缺陷的精确维数分水岭。*

---

## 本章小结：物理—几何—分析对照表

本章沿着“系数从光滑降级至极端粗糙、未知量从标量升维至高维耦合向量”的主线，构建了现代椭圆正则性理论的完整坐标系：

| 正则性层级与核心定理 | 控制方程结构与系数门槛 | 物理原型与现象 | 核心几何/分析引擎 | 边界红线与经典反例 | 解锁下游章节 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **$L^2$ 能量自举阶梯**<br>（定理 13.1, 13.2） | 散度型 $-\nabla\cdot(A\nabla u)+\cdots = f$<br>$A \in C^{m+1}$，$\partial\Omega \in C^{m+2}$，$f \in H^m$ | 光滑缓变非均匀晶体稳态导热与静电场 | 空间平移生成元离散化（差商 $D_k^h u$）+ 截断帽平方 $\zeta^2$ + 边界拉直切向滑动/法向代数反解 | 内凹尖角边界（如 L 形域 $r^{2/3}\sin\frac{2\varphi}{3} \notin H^2$）或系数跳变（$u \notin H^2$） | 第 20, 22, 24 章（次临界自举与椭圆预解算子） |
| **Schauder 经典估计**<br>（命题 13.1，定理 13.3） | 非散度/散度型椭圆方程<br>$a^{ij}, f \in C^{0,\gamma}(\bar{\Omega})\ (0<\gamma<1)$ | 连续极化介质电势与经典曲率平衡 | 球面四极零均值抵消 + 黎曼切空间“冻结常系数 $a^{ij}(x_0)$”微尺度 $r^\gamma$ 摄动吸收 | 整数阶空间不封闭：对数扭曲马鞍 $(x_1^2-x_2^2)\ln(-\ln|x|)$ 满足 $\Delta u \in C^0$ 但 $D^2 u$ 无界（$\gamma=0, 1$ 皆失效） | 第 21, 22, 24, 25 章（高阶光滑自举主引擎） |
| **Calderón–Zygmund $L^p$ 理论**<br>（定理 13.4） | 非散度型 $-a^{ij}\partial_{x_i x_j}^2 u = f$<br>$a^{ij} \in C^0(\bar{\Omega})$，$f \in L^p\ (1<p<\infty)$ | 奇异点源簇叠加应力场与流体压强反演 | 傅里叶 Riesz 变换 + 二进方体“好函数削峰 $L^2$ + 坏尖峰零均值偶极远场 $|x|^{-n-1}$ 衰减” | 两个端点 $p = 1$ 与 $p = \infty$ 奇异积分算子双双无界 | 第 20 章（Navier–Stokes 涡量-速度 Biot–Savart 与压强估计） |
| **De Giorgi–Nash–Moser 理论**<br>（定理 13.5，引理 13.2–13.4） | **散度型** $-\nabla\cdot(A(x)\nabla u) = 0$<br>**$A \in L^\infty$ 仅有界可测**（零连续性！） | 砂石/钢纤维破碎混凝土导热、非线性极小曲面斜率方程（Hilbert 第 19 问题） | 截断水平集 Caccioppoli 逆 Poincaré 不等式 + **Moser 正负幂双翼/$\mathrm{BMO}$ 桥** 或 **De Giorgi 等周洋葱壳排斥衰减** | 在材质跳变面上法向梯度折角跳变，最优光滑度锁死在 $C^{0,\gamma}$（一般 $u \notin C^1$） | 第 21, 22, 24, 27 章（非线性几何变分与退化扩散正则性） |
| **高维耦合椭圆系统偏正则性**<br>（定理 13.6） | 耦合系统 $-\partial_{x_\alpha}(A_{ij}^{\alpha\beta}\partial_{x_\beta} u^j)=0$<br>$n \ge 3,\ N \ge 2,\ A \in L^\infty$ | 三维各向异性超弹性空穴撕裂、向列相液晶刺猬缺陷 | 丧失实轴全序截断 + 非平凡球面同伦群 $\pi_{n-1}(S^{n-1}) = \mathbb{Z}$ 驱动局部能量坍缩 | **De Giorgi 刺猬反例 $\mathbf{u}(x) = \frac{x}{|x|} \in H^1(B_1)$**（光滑边值下原点拓扑断裂，$\mathcal{E}=9|B_1| < 14|B_1|$） | 第 20 章 §20.3（NS 偏正则性）、第 22 章 §22.3（液晶调和映照奇异集） |

---

## 精选分层习题

### 【第一梯度：物理建模与解析反例计算】

**习题 13.1（双层复合导热墙的正则性天花板：为什么粗糙散度解进不了 $H^2$ 与 $C^1$？）**
考虑一维区间 $\Omega = (-1, 1)$ 上由左半侧保温砂浆（电导率/热导率 $a_- = 1$）与右半侧高导铜板（$a_+ = 10$）拼接而成的复合导热杆，分片常数系数为 $a(x) = 1\ (x < 0)$，$a(x) = 10\ (x > 0)$。求解无内热源稳态边值问题 $-\frac{d}{dx}\big(a(x)\frac{du}{dx}\big) = 0$，两端固定温度 $u(-1) = 0,\ u(1) = 11$。
1. 利用第 12 章 §12.2 的弱形式（或自然界面通量连续条件）求显式解 $u(x)$，直接验证 $u \in H^1(-1,1) \cap C^{0,1}([-1,1])$（吻合 De Giorgi–Nash–Moser 定理！）。
2. 在广义函数空间 $\mathcal{D}'(-1, 1)$ 中计算二阶分布导数 $\partial_x^2 u$，证明它在界面 $x = 0$ 处含有一个非零 Dirac 点源 $\delta_0$，从而 **$u \notin H^2(-1, 1)$ 且 $u \notin C^1(-1, 1)$**！结合定理 13.1 指出是哪一条假设在此失效。

> **【思路提示】** 在 $(-1,0)$ 与 $(0,1)$ 内 $u$ 皆为线性函数，由 $u(0^-) = u(0^+)$ 与 $1 \cdot u'(0^-) = 10 \cdot u'(0^+)$ 可迅速解得 $u(x) = 10(x+1)\ (x \le 0)$，$u(x) = x + 10\ (x > 0)$。一阶弱导数 $u'(x)$ 在 $x = 0$ 处发生幅度为 $[u']_0 = 1 - 10 = -9$ 的阶跃跳变；由第 10 章 §10.2 跳跃公式立得 $\partial_x^2 u = -9\,\delta_0 \notin L^2(-1,1)$，恰因 $a \notin W^{1,\infty}(-1,1)$ 导致定理 13.1 交换子项 $|D^h a|$ 在界面以 $h^{-1}$ 发散！

**习题 13.2（高维调和对数扭曲反例推广与 Dini 连续可积门槛）**
1. 设空间维数 $n \ge 2$，将命题 13.1 中的二维马鞍多项式替换为 $\mathbb{R}^n$ 上的二阶齐次调和多项式 $P(x) = x_1^2 - x_2^2$（仍满足 $\Delta P = 0$ 与 $x \cdot \nabla P = 2 P$），在小球 $B_{e^{-2}}(0) \subset \mathbb{R}^n$ 上构造 $u(x) = (x_1^2 - x_2^2)\ln(-\ln|x|)$。求 $-\Delta u(x)$ 的精确表达式（注意高维径向拉普拉斯为 $\Delta g(r) = g''(r) + \frac{n-1}{r}g'(r)$），证明在一切维数 $n \ge 2$ 下均有 $\Delta u \in C^0(\bar{B}_{e^{-2}})$ 但 $\partial_{x_1}^2 u(r, 0, \dots, 0) \to +\infty\ (r \downarrow 0)$。
2. **（Dini 正则性判据）** 设 $f \in C^0(\mathbb{R}^n)$ 紧支，其连续模 $\omega_f(r) := \sup_{|x-y|\le r} |f(x) - f(y)|$ 满足 **Dini 可积条件** $\int_0^1 \frac{\omega_f(r)}{r}\,dr < +\infty$（例如一切 Hölder 函数 $\omega_f(r) = C r^\gamma$ 或对数幂 $\omega_f(r) = |\ln r|^{-1-\varepsilon}\ (\varepsilon > 0)$）。利用奇异积分球面零均值表示式（13.22），证明牛顿势 $u = \Phi * f$ 必属于经典光滑空间 **$C^2(\mathbb{R}^n)$**！

> **【思路提示】** 第 1 问模仿命题 13.1 算出 $\Delta(P g) = P(g'' + \frac{n+3}{r}g')$，代入 $g(r)=\ln(-\ln r)$ 后分子 $|x_1^2 - x_2^2| \le r^2$ 依然消去 $r^{-2}$，主项变为 $-\frac{(n+2)(x_1^2-x_2^2)}{r^2(-\ln r)} \to 0$。第 2 问对挖掉小球的逼近势 $u_\varepsilon(x) = \int \Phi(x-y)\eta_\varepsilon(|x-y|)f(y)\,dy$ 求二阶导数，减去 $f(x)$ 后被积函数绝对值受控于 $C |x-y|^{-n}\omega_f(|x-y|)$，换为极坐标恰好化为收敛积分 $C'\int_0^R \frac{\omega_f(r)}{r}\,dr < \infty$，故一致收敛于连续二阶导数！

---

### 【第二梯度：几何结构与先验估计严格证明】

**习题 13.3（带粗糙源项的 Moser 迭代与标度罗盘临界门槛 $q > \frac{n}{2}$）**
考虑非齐次散度型粗糙椭圆方程 $-\nabla\cdot(A(x)\nabla u) = f(x)$ 于 $B_2(0) \subset \mathbb{R}^n\ (n \ge 3)$，其中 $A \in L^\infty$ 满足一致椭圆条件（13.32），源项 $f \in L^q(B_2)$。
1. **（标度罗盘直觉）** 对常系数原型 $-\Delta u = f$ 应用第 11 章 §11.2 的标度缩放 $u_\lambda(x) = u(\lambda x)$，证明要想由 $\|f\|_{L^q}$ 控制 $\|u\|_{L^\infty}$ 并进一步获得 $u \in C^{0,\gamma}$，可积指数 $q$ 必须严格满足超临界条件 **$q > \frac{n}{2}$**；并在 $q = \frac{n}{2}$ 处构造径向反例验证 $u$ 可无界！
2. **（Moser 修正证明）** 当 $q > \frac{n}{2}$ 时，修改 §13.4.2 的正幂次迭代（提示：引入正基座 $\bar{u} := u_+ + k_0$，其中常数基座选为 $k_0 := R^{2 - \frac{n}{q}}\|f\|_{L^q(B_{2R})} > 0$，利用 Hölder 不等式将右端 $\int |f|\eta^2 \bar{u}^\beta\,dx \le \|f\|_{L^q} \|\eta^2 \bar{u}^\beta\|_{L^{q'}}$ 化归为带微调增益指数的幂次迭代），证明局部有界性估计：
   $$\underset{B_1(0)}{\operatorname{ess\,sup}}\, |u| \le C(n, \Lambda/\theta, q) \Big( \|u\|_{L^2(B_2(0))} + \|f\|_{L^q(B_2(0))} \Big)$$

> **【思路提示】** 第 1 问中 $f_\lambda(x) = \lambda^2 (\Delta u)(\lambda x)$，故 $\|f_\lambda\|_{L^q} = \lambda^{2 - n/q}\|f\|_{L^q}$，与 $\|u_\lambda\|_{L^\infty} = \|u\|_{L^\infty}$ 比较，欲使小尺度放大 $\lambda \downarrow 0$ 时高阶源项被压制，必有 $2 - \frac{n}{q} > 0 \iff q > \frac{n}{2}$（当 $q = n/2$ 时，取 $u(x) = \ln(-\ln|x|)$ 可验证 $\Delta u \in L^{n/2}$ 而 $u$ 无界）。第 2 问关键技巧是注意 $\bar{u} \ge k_0 \implies |f|\bar{u}^\beta = \frac{|f|}{k_0} k_0 \bar{u}^\beta \le \frac{|f|}{k_0} \bar{u}^{\beta+1}$，再用指数 $q > n/2$ 的 Hölder 不等式与 Sobolev 插值将 $\int \frac{|f|}{k_0} (\eta w)^2$ 吸收进梯度能量与低阶范数中！

**习题 13.4（粗糙非均质全空间的 Liouville 刚性定理——不求导数的三行证明！）**
在第 5 章 §5.5 中，我们曾利用球面平均值与高阶导数估计证明了常系数调和函数的 Liouville 定理。现在设在**整个欧氏空间 $\mathbb{R}^n$** 上铺满任意杂乱无章的有界可测一致椭圆介质 $A(x) \in L^\infty(\mathbb{R}^n; \mathbb{R}^{n\times n})\ (\theta|\xi|^2 \le A(x)\xi\cdot\xi \le \Lambda|\xi|^2)$——此时既无球面平均性质，又无任何二阶导数！
1. 设 $u \in H^1_{\mathrm{loc}}(\mathbb{R}^n)$ 是全局方程 $-\nabla\cdot(A(x)\nabla u) = 0$ 于 $\mathbb{R}^n$ 的弱解，且在全空间**有界**（$\|u\|_{L^\infty(\mathbb{R}^n)} = M < \infty$）。仅调用定理 13.5 的振荡衰减不等式（13.35），用不超过四行推导证明：**$u$ 在全空间必恒等于常数！**
2. 更进一步，若放宽有界假设为远场亚幂律增长：$\lim_{|x|\to\infty} \frac{|u(x)|}{|x|^{\gamma'}} = 0$，其中 $0 < \gamma' < \gamma(n, \Lambda/\theta)$（$\gamma$ 为定理 13.5 的 De Giorgi–Nash–Moser 指数），证明 $u$ 依然必恒为常数！对比线性函数 $u(x) = x_1$ 说明幂律增长条件的合理性。

> **【思路提示】** 固定任意半径 $r > 0$，任取任意大的外球半径 $R > r$，对同心球对 $B_r(0) \subset B_R(0)$ 应用式（13.35）：$\operatorname{osc}_{B_r(0)} u \le C \left(\frac{r}{R}\right)^\gamma \operatorname{osc}_{B_R(0)} u$。当 $\|u\|_{L^\infty} \le M$ 时，$\operatorname{osc}_{B_R(0)} u \le 2M$；保持 $r$ 固定直接令外球半径 **$R \to +\infty$**，右端 $2 C M r^\gamma R^{-\gamma} \to 0$，故在任意球 $B_r(0)$ 上振幅恒为零！第 2 问同理有 $\operatorname{osc}_{B_R(0)} u = o(R^{\gamma'})$，乘 $R^{-\gamma}$ 后因 $\gamma' < \gamma$ 仍在 $R \to \infty$ 时归零！

**习题 13.5（De Giorgi 1968 原始无界爆破奇异解与二维 Morrey 免疫机制解剖）**
定理 13.6 展示了有界间断的单位刺猬解 $\frac{x}{|x|}$；而在 De Giorgi 1968 年的原始名篇中，他甚至证明了高维椭圆方程组的 $H^1$ 弱解可以**在原点无界冲向无穷大**（连 Moser 局部有界性 $L^2 \to L^\infty$ 都一并失效！）。在单位球 $B_1(0) \subset \mathbb{R}^n$ 上选取对称一致椭圆张量 $A_{ij}^{\alpha\beta}(x) = \delta_{ij}\delta_{\alpha\beta} + b_{i\alpha}(x) b_{j\beta}(x)$，其中取德乔吉配比 $b_{i\alpha}(x) := (n - 2)\delta_{i\alpha} + n\frac{x_i x_\alpha}{|x|^2}$，并试探径向幂次爆破向量场 $\mathbf{u}(x) = |x|^{-a}\frac{x}{|x|} = |x|^{-a-1} x$。
1. 计算 $|\nabla\mathbf{u}(x)|^2$，证明 $\mathbf{u} \in H^1(B_1; \mathbb{R}^n)$ 当且仅当 $a < \frac{n - 2}{2}$；从而若能找到位于开区间 $0 < a < \frac{n - 2}{2}$ 内的弱解指数（这天然要求 $\frac{n - 2}{2} > 0 \iff n \ge 3$！），则 $\mathbf{u}$ 能量有限却在原点无界发散 $|\mathbf{u}(x)| = |x|^{-a} \to +\infty$。
2. 模仿定理 13.6 第三步计算散度方程 $\sum_{\alpha,j,\beta=1}^n \partial_{x_\alpha}(A_{ij}^{\alpha\beta}\partial_{x_\beta} u^j) = 0$，引入对称中心偏移变量 $s := a - \frac{n - 2}{2}$，证明方程神奇地化简为纯二次方程 $\big[1 + 4(n - 1)^2\big]s^2 = \frac{n^2}{4}$，从而解出精确奇异爆破指数：
   $$a_*(n) = \frac{1}{2}\left( n - 2 - \frac{n}{\sqrt{4(n - 1)^2 + 1}} \right)$$
   验证对一切 $n \ge 3$ 均有 $0 < a_*(n) < \frac{n - 2}{2}$（例如三维 $n = 3$ 时 $a_*(3) = \frac{1}{2}\big(1 - \frac{3}{\sqrt{17}}\big) \approx 0.1362 > 0$），而在二维 $n = 2$ 时 $a_*(2) < 0$ 无法产生奇点！

> **【思路提示】** 记 $\omega_j = x_j / r$，求导得 $\partial_{x_\beta} u^j = r^{-a-1}\big[\delta_{j\beta} - (a + 1)\omega_j\omega_\beta\big]$，平方和为 $|\nabla\mathbf{u}|^2 = r^{-2a-2}[(n - 1) + a^2]$，乘 $r^{n-1}\,dr$ 积分收敛当且仅当 $n - 3 - 2a > -1 \iff a < \frac{n - 2}{2}$。代入 $b_{j\beta} = (n - 2)\delta_{j\beta} + n\omega_j\omega_\beta$ 缩并得 $\sum_{j,\beta} b_{j\beta}\partial_{x_\beta} u^j = (n - 1)(n - 2 - 2a) r^{-a-1} = -2(n - 1)s\, r^{-a-1}$；再求一次外散度发现 $\Delta u^i = (a + 1)(a + 1 - n)r^{-a-2}\omega_i = \big(s^2 - \frac{n^2}{4}\big)r^{-a-2}\omega_i$，而耦合项散度恰好给出 $+4(n - 1)^2 s^2 r^{-a-2}\omega_i$！选负根 $s < 0$ 保证 $a_* < \frac{n-2}{2}$ 及挖心球面通量 $\varepsilon^{n - 2 - a_*} \to 0$，检验 $(n - 2)^2[4(n - 1)^2 + 1] > n^2$ 对一切 $n \ge 3$ 成立（$n = 3$ 时 $17 > 9$）即告完成！

---

### 【第三梯度：数值算法思想与计算探索】

**习题 13.6（高对比度棋盘格精确奇异指数与 De Giorgi 下界渐近退化实验）**
在定理 13.5 中，当椭圆对比度 $\kappa := \Lambda / \theta \to +\infty$（例如超导体嵌入绝缘体）时，De Giorgi–Nash–Moser 的普适 Hölder 指数 $\gamma(n, \kappa)$ 会以什么速率退化趋向于 $0$？
1. **（二维四象限棋盘格精确解析解）** 在二维圆盘 $B_1(0) \subset \mathbb{R}^2$ 上，设第 I、III 象限（$x_1 x_2 > 0$）电导率为 $a_1 = \Lambda$，第 II、IV 象限（$x_1 x_2 < 0$）电导率为 $a_2 = \theta$。试探极坐标分离变量奇异解 $u(r, \varphi) = r^\gamma \Phi(\varphi)$，在四个象限内满足 $\Phi''(\varphi) + \gamma^2 \Phi(\varphi) = 0$，并在四条坐标半轴界面 $\varphi \in \{0, \frac{\pi}{2}, \pi, \frac{3\pi}{2}\}$ 上施加电势连续 $[\Phi] = 0$ 与法向通量连续 $[a \Phi'] = 0$。推导最低阶非平凡正特征指数的**精确解析公式**：
   $$\gamma_{\mathrm{exact}}\left(\frac{\Lambda}{\theta}\right) = \frac{4}{\pi}\arctan\sqrt{\frac{\theta}{\Lambda}} \;\sim\; \frac{4}{\pi}\sqrt{\frac{\theta}{\Lambda}} \longrightarrow 0 \qquad \left(\frac{\Lambda}{\theta} \to +\infty\right)$$
   （这证明了粗糙椭圆方程的 Hölder 指数真的可以随对比度增大而任意逼近 $0$！）
2. **（数值复现）** 修改 §13.4.4 的调和平均有限体积求解器，将 `a_field` 设为上述四象限棋盘格，在边界赋予精确迹 $u|_{\partial\Omega} = r^{\gamma_{\mathrm{exact}}}\Phi(\varphi)$，针对 $\Lambda/\theta \in \{1, 4, 16, 64, 256\}$ 实测原点附近的双对数振荡斜率 $\hat{\gamma}$，验证其与解析公式 $\frac{4}{\pi}\arctan\sqrt{\theta/\Lambda}$ 的高度吻合，并对比若错误采用算术平均界面电导率会导致怎样的指数严重失真。

> **【思路提示】** 利用棋盘格关于直线 $\varphi = \frac{\pi}{4}$ 的偶对称性与关于 $\varphi = -\frac{\pi}{4}$ 的奇对称性，可设第 I 象限 $\Phi(\varphi) = \cos\big(\gamma(\varphi - \frac{\pi}{4})\big)$，第 II 象限 $\Phi(\varphi) = A \sin\big(\gamma(\varphi - \frac{3\pi}{4})\big)$。在正 $x_2$ 半轴 $\varphi = \frac{\pi}{2}$ 处联立连续性 $\cos(\frac{\gamma\pi}{4}) = -A\sin(\frac{\gamma\pi}{4})$ 与通量跳跃 $\Lambda \sin(\frac{\gamma\pi}{4}) = \theta A \cos(\frac{\gamma\pi}{4})$，两式相乘消去 $A$ 立得 $\tan^2(\frac{\gamma\pi}{4}) = \frac{\theta}{\Lambda}$，开方即得著名的 Piccinini–Spagnolo 棋盘格精确指数公式！

**习题 13.7（三维刺猬拓扑撕裂的变分梯度流数值目击实验）**
在三维立方体网格 $[-1, 1]^3$（如 $41 \times 41 \times 41$ 节点）上离散定理 13.6 的三维（$n = 3$）二次变分能量泛函：

$$\mathcal{E}[\mathbf{v}] = \frac{1}{2}\int_\Omega \left[ |\nabla \mathbf{v}|^2 + \left( \operatorname{div}\mathbf{v} + 2\sum_{i,\alpha=1}^3 \frac{x_i x_\alpha}{|x|^2 + \epsilon_{\mathrm{reg}}^2}\partial_{x_\alpha} v^i \right)^2 \right] dx$$

（为避免网格恰踩原点除零，取远小于网格步长 $h$ 的数值保护常数 $\epsilon_{\mathrm{reg}} = 10^{-8}$；球外区域 $r \ge 1$ 或立方体边界固定光滑初边值 $\mathbf{v}(x) = \frac{x}{\max(|x|, 1)}$，使单位球 $B_1$ 边界上精确满足 $\mathbf{v}|_{\partial B_1}(x) = x$，并从内部光滑线性初值 $\mathbf{v}^{(0)}(x) = x$ 出发）。用共轭梯度法（CG）或 L-BFGS 极小化离散能量 $\mathcal{E}_h[\mathbf{v}_h]$：
1. 记录迭代过程中单位球 $B_1$ 内的离散总能量 $\mathcal{E}_h / |B_1|$，验证它从初始光滑态的 **$14.0$** 单调暴跌并收敛至刺猬理论极限 **$9.0$**！
2. 绘制过球心直线 $(x_1, 0, 0)$ 上的第一分量剖面 $v^1(x_1, 0, 0)$ 随迭代步数的演化过程，亲眼目击光滑斜线 $v^1 = x_1$ 如何在原点越变越陡，最终撕裂为跳跃幅度等于 $2$ 的阶跃符号函数 $\operatorname{sgn}(x_1)$！

> **【思路提示】** 由于泛函 $\mathcal{E}_h[\mathbf{v}_h]$ 关于内部自由度是严格凸二次函数，其梯度可通过前向差分离散 $\partial_{x_\alpha} v^i$ 后利用自动微分（PyTorch/JAX）或直接显式伴随差分算子五分钟写出，套用 `scipy.sparse.linalg.cg`（Matrix-Free `LinearOperator` 模式，无需显式组装三维巨型矩阵！）仅需百余次迭代即可在数秒内收敛至机器精度，直观重现 1968 年震惊数学史的拓扑断裂现场！
