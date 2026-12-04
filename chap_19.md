# 第 19 章：不可压缩欧拉方程——无穷维测地线、涡量几何与三维拉伸奇点

1508 年前后，列奥纳多·达·芬奇（Leonardo da Vinci）在佛罗伦萨阿尔诺河畔驻足凝视水流冲击木桩激起的层层旋涡，在手稿中画下了人类科学史上第一批精密的多尺度涡旋素描，并写下箴言：“观察水流的旋转运动——大涡裹挟小涡，惯性驱动旋转而重力试图将其抹平。”两个半世纪后的 1757 年，莱昂哈德·欧拉（Leonhard Euler）在柏林科学院院刊发表《流体运动的一般原理》，首次将牛顿第二定律与连续介质不可压缩几何约束联立，写下了统治无粘理想流体演化的偏微分方程组。这是人类继一维弦振动方程之后写出的第二个偏微分方程，却在此后两百六十余年间持续向分析学、微分几何与数学物理投下最深邃的谜题。

从表面上看，不可压缩欧拉方程仅仅是一组不含任何高阶耗散或色散项的一阶拟线性方程组；然而一旦深入其骨髓，三重令人震撼的数学图景便逐层展开：

第一，这里的压力场 $p(x,t)$ 彻底褪去了热力学状态方程的外衣，不再拥有自己的时间演化导数 $\partial_t p$，而是化身为维持无穷维零散度速度子流形的**非局部瞬时 Lagrange 乘子**——流场任何一隅的局部旋转或剪切，都在零时间内通过椭圆格林核重整全空间的压力分布，并在龙卷风与台风中心雕刻出深邃的低压涡眼。

第二，1966 年弗拉基米尔·阿诺德（V. I. Arnold）在纪念傅里叶学会的划时代长文中揭示了一个石破天惊的几何事实：正如太空中自由翻滚的刚体是在三维旋转李群 $\mathrm{SO}(3)$ 上沿左不变黎曼测地线惯性滑行，**整片海洋或大气中无粘理想流体的壮阔涡旋演化，在数学上分毫不差地等价于无穷维保体积微分同胚李群 $\operatorname{SDiff}(\Omega)$ 上关于右不变 $L^2$ 动能度量的黎曼测地线运动**！更令人拍案叫绝的是，阿诺德算出二维环面上 $\operatorname{SDiff}(\mathbb{T}^2)$ 绝大多数截面方向的黎曼曲率严格为负——正是无穷维构型流形的这种双曲马鞍形几何，强迫相邻初始流场测地线按指数速率发散，从纯几何底层给出了洛伦兹“蝴蝶效应”与数值天气预报两周可预报性上限的终极解释。

第三，空间维数从 $n=2$ 迈向 $n=3$ 时，涡量动力学经历了一场从“永恒光滑天堂”到“奇点爆破炼狱”的剧烈相变。在二维平面流中，涡线永远垂直于运动平面，涡量退化为随流体保面积重排的标量守恒量，哪怕初值是不连续的有界涡斑，对数 Lipschitz 速度场的自旋平均效应依然能阻止流线碰撞（Yudovich 定理）；而在三维空间中，涡量方程右端陡然长出非线性的**涡管拉伸项 $(\boldsymbol{\omega}\cdot\nabla)\mathbf{u}$**——当流体微团沿涡线方向拉伸变细时，开尔文环量守恒强迫涡量强度像收臂旋转的花样滑冰运动员一样急剧飙升，反过来诱导更剧烈的应变剪切。这种自发聚焦的正反馈回路究竟能否在有限时间内将光滑速度梯度推向无穷大？从 Beale–Kato–Majda（1984）涡量峰值爆破充要准则，到近年 Elgindi（2021）与侯一钊–罗国伟–陈嘉杰（Luo–Hou 2014, Chen–Hou 2023）借助自相似吹胀分析与计算机辅助严格证明取得的历史性突破，本章将带领读者直抵现代流体数学的最前沿心脏。

---

## 19.1 欧拉方程与不可压缩约束：压力为什么是非局部瞬时响应的 Lagrange 乘子？

### 19.1.1 从水锤效应与低马赫数极限到不可压缩运动学

在日常生活中，当我们拧紧老旧水管的阀门瞬间截断水流时，整根长管道会发出一声沉闷剧烈的金属撞击巨响——工程上称之为“水锤效应”（Water Hammer）。在真实可压缩水中，阀门关闭产生的高压压缩波以水中声速 $c_s \approx 1480\ \mathrm{m/s}$ 向上游传播；然而对于常见的水流速度 $U \sim 1\ \mathrm{m/s}$、特征尺度 $L \sim 1\ \mathrm{m}$ 的水动力学现象（乃至风速 $U \sim 20\ \mathrm{m/s}$ 的对流层大气涡旋），马赫数 $\mathrm{Ma} = U / c_s \ll 1$ 极小。声波穿越整个流场所需的时间 $\tau_{\mathrm{ac}} = L / c_s$ 远小于流体微团自身的翻转对流特征时间 $\tau_{\mathrm{adv}} = L / U$。

让我们在数学上取理想不可压缩极限 $c_s \to +\infty$（即 $\mathrm{Ma} \to 0$）。回顾第 1 章 §1.1（控制体通量平衡与 Reynolds 输运定理）及第 14 章 §14.4（可压缩欧拉气体动力学方程组），设均质理想流体的恒定密度归一化为 $\rho_0 \equiv 1$，空间区域为光滑有界连通开集 $\Omega \subset \mathbb{R}^n$（或全空间 $\mathbb{R}^n$、周期环面 $\mathbb{T}^n$，$n \ge 2$），其边界 $\partial\Omega$ 上的单位外法向量记为 $\boldsymbol{\nu}$。对任意随流体运动的拉格朗日物质控制体 $\mathcal{U}_t = \eta_t(\mathcal{U}_0) \subset \Omega$，不可压缩性意味着流体微团在任意变形下**体积严格守恒**：

$$\frac{d}{dt}\operatorname{Vol}(\mathcal{U}_t) = \frac{d}{dt}\int_{\mathcal{U}_t} 1\,dx = \int_{\mathcal{U}_t} (\nabla\cdot\mathbf{u})\,dx = 0.$$

由于初始控制体 $\mathcal{U}_0$ 任意，这等价于速度场 $\mathbf{u}(x,t) = (u_1, \dots, u_n)^\top$ 在每一点、每一时刻满足**零散度几何约束** $\nabla\cdot\mathbf{u} = 0$。与此同时，无粘理想流体内部不存在切向分子粘性剪切应力，相邻流体微团之间仅通过各向同性的法向静水压力 $p(x,t)$ 相互作用：表面外法向为 $\boldsymbol{\nu}_{\mathcal{U}_t}$ 的物质微元所受周围流体的压力合力为 $-\int_{\partial\mathcal{U}_t} p\,\boldsymbol{\nu}_{\mathcal{U}_t}\,dS = -\int_{\mathcal{U}_t} \nabla p\,dx$。结合第 2 章 §2.1 的随体物质导数 $\frac{D\mathbf{u}}{Dt} = \partial_t \mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u}$ 与刚性固壁的不穿透边界条件（流体只能沿光滑器壁切向自由滑移，法向速度为零），我们得到统治理想流体演化的**不可压缩欧拉方程组（Incompressible Euler Equations）**：

$$\begin{cases}
\partial_t \mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} = -\nabla p, & (x,t) \in \Omega \times (0,T), \\
\nabla\cdot\mathbf{u} = 0, & (x,t) \in \Omega \times (0,T), \\
\mathbf{u}\cdot\boldsymbol{\nu} = 0, & (x,t) \in \partial\Omega \times (0,T), \\
\mathbf{u}(x,0) = \mathbf{u}_0(x), & x \in \Omega.
\end{cases} \tag{19.1}$$

这里约定速度梯度矩阵记号为 $(\nabla\mathbf{u})_{ij} = \partial_{x_j} u_i$，从而对流加速度项写作矩阵向量乘积 $[(\mathbf{u}\cdot\nabla)\mathbf{u}]_i = \sum_{j=1}^n u_j \partial_{x_j} u_i = [(\nabla\mathbf{u})\mathbf{u}]_i$。

初看方程组 $(19.1)$，每一个习惯了双曲守恒律或抛物发展方程的读者都会立即察觉到一个极不寻常的疑点：未知场共有 $n+1$ 个分量 $(u_1, \dots, u_n, p)$，但偏微分方程组中却只有 $n$ 个时间导数 $\partial_t u_1, \dots, \partial_t u_n$，**压力 $p$ 根本没有时间演化方程 $\partial_t p = \cdots$，甚至连初始压力 $p(x,0)$ 都不允许我们在初值中人为指定**！在声速 $c_s \to +\infty$ 的极限下，声波特征光锥（第 4 章 §4.2）张开角趋于 $\pi/2$，压扁成了等时超平面 $\{t = \text{const}\}$。那么，每一时刻的压力场 $p(\cdot, t)$ 究竟是由什么决定的？

### 19.1.2 压力泊松方程：为什么龙卷风与台风的中心必然是深邃低压？

为了揭开压力 $p$ 的真实面纱，我们对动量方程 $\partial_t \mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} = -\nabla p$ 两边对空间变量取散度 $\nabla\cdot$。利用空间导数与时间导数交换以及不可压缩条件 $\nabla\cdot(\partial_t \mathbf{u}) = \partial_t(\nabla\cdot\mathbf{u}) = 0$，时间导数项瞬间归零！再展开非线性对流项的散度：

$$\nabla\cdot\big((\mathbf{u}\cdot\nabla)\mathbf{u}\big) = \sum_{i=1}^n \partial_{x_i}\left(\sum_{j=1}^n u_j \partial_{x_j} u_i\right) = \sum_{i,j=1}^n (\partial_{x_i} u_j)(\partial_{x_j} u_i) + \sum_{j=1}^n u_j \partial_{x_j}\underbrace{(\nabla\cdot\mathbf{u})}_{=\,0}.$$

注意到右端幸存的双重求和恰为速度梯度矩阵平方的迹 $\operatorname{tr}((\nabla\mathbf{u})^2)$，我们立即导出著名的**压力泊松方程（Pressure Poisson Equation）**：

$$-\Delta p = \operatorname{tr}\big((\nabla\mathbf{u})^2\big) = \sum_{i,j=1}^n \partial_{x_i} u_j \partial_{x_j} u_i, \qquad x \in \Omega. \tag{19.2}$$

在有界区域 $\Omega$ 中，椭圆泊松方程 $(19.2)$ 还需要配套边界条件才能唯一确定 $\nabla p$。将动量方程限制到固壁 $\partial\Omega$ 上并与单位外法向 $\boldsymbol{\nu}$ 作内积，由于在 $\partial\Omega$ 上恒有 $\mathbf{u}\cdot\boldsymbol{\nu} = 0$，对时间求导给出 $\partial_t\mathbf{u}\cdot\boldsymbol{\nu} = 0$；同时对切向路径求导（沿切向量 $\mathbf{u} \in T_x\partial\Omega$ 对恒等式 $\mathbf{u}\cdot\boldsymbol{\nu} = 0$ 求方向导数）可得：

$$0 = (\mathbf{u}\cdot\nabla)(\mathbf{u}\cdot\boldsymbol{\nu}) = \big((\mathbf{u}\cdot\nabla)\mathbf{u}\big)\cdot\boldsymbol{\nu} + \mathbf{u}\cdot\big((\mathbf{u}\cdot\nabla)\boldsymbol{\nu}\big).$$

移项代入 $-\nabla p \cdot \boldsymbol{\nu} = ((\mathbf{u}\cdot\nabla)\mathbf{u})\cdot\boldsymbol{\nu}$，便得到了极富微分几何韵味的**压力 Neumann 边界条件**：

$$\frac{\partial p}{\partial\boldsymbol{\nu}} = -\big((\mathbf{u}\cdot\nabla)\mathbf{u}\big)\cdot\boldsymbol{\nu} = \mathbf{u}\cdot\big((\mathbf{u}\cdot\nabla)\boldsymbol{\nu}\big) = -\mathrm{II}_{\partial\Omega}(\mathbf{u}, \mathbf{u}), \qquad x \in \partial\Omega, \tag{19.3}$$

其中 $\mathrm{II}_{\partial\Omega}(\mathbf{v}, \mathbf{w}) := -\big((\mathbf{v}\cdot\nabla)\boldsymbol{\nu}\big)\cdot\mathbf{w}$ 是超曲面 $\partial\Omega$ 关于内法向 $-\boldsymbol{\nu}$ 的**第二基本形式**！公式 $(19.3)$ 的力学图像一目了然：当流体贴着向内弯曲的凹壁（如弯管外侧壁，$\mathrm{II}_{\partial\Omega}(\mathbf{u},\mathbf{u}) < 0$，故 $\partial p/\partial\boldsymbol{\nu} > 0$）高速滑行时，固壁处压力向外递增，正是器壁法向反作用压力梯度 $-\nabla p$ 提供了迫使流体拐弯的向心加速度 $\kappa_n |\mathbf{u}|^2$！

现在让我们细读方程 $(19.2)$ 右端的源项 $\operatorname{tr}((\nabla\mathbf{u})^2)$。将速度梯度张量分解为对称的**应变率张量（Strain-Rate Tensor）** $S$ 与反对称的**自旋/涡量张量（Vorticity Tensor）** $\Lambda$：

$$\nabla\mathbf{u} = S + \Lambda, \qquad S := \frac{1}{2}\big(\nabla\mathbf{u} + (\nabla\mathbf{u})^\top\big), \qquad \Lambda := \frac{1}{2}\big(\nabla\mathbf{u} - (\nabla\mathbf{u})^\top\big).$$

记矩阵的 Frobenius 范数平方为 $|A|^2 = \sum_{i,j} A_{ij}^2 = \operatorname{tr}(A A^\top)$。由于对称矩阵与反对称矩阵乘积的迹恒为零 $\operatorname{tr}(S\Lambda) = 0$，且 $S^\top = S$、$\Lambda^\top = -\Lambda$，我们有：

$$\operatorname{tr}\big((\nabla\mathbf{u})^2\big) = \operatorname{tr}(S^2 + S\Lambda + \Lambda S + \Lambda^2) = \operatorname{tr}(S S^\top) - \operatorname{tr}(\Lambda \Lambda^\top) = |S|^2 - |\Lambda|^2.$$

在三维空间 $n=3$ 中，反对称矩阵 $\Lambda$ 与涡量向量 $\boldsymbol{\omega} = \nabla \times \mathbf{u}$ 一一对应（$\Lambda\mathbf{v} = \frac{1}{2}\boldsymbol{\omega} \times \mathbf{v}$，从而 $|\Lambda|^2 = \frac{1}{2}|\boldsymbol{\omega}|^2$；二维情形亦同，$|\Lambda|^2 = \frac{1}{2}\omega^2$）。于是压力泊松方程 $(19.2)$ 化为极具穿透力的正负源竞争形式：

$$-\Delta p = |S|^2 - |\Lambda|^2 = |S|^2 - \frac{1}{2}|\boldsymbol{\omega}|^2. \tag{19.4}$$

> **【物理洞察：涡心低压、空化气泡与 $Q$-判据】**
> 方程 $(19.4)$ 一举道破了自然界一切涡旋的力学秘密！
> 1. **刚性涡核（低压漏斗）**：在龙卷风柱、热带气旋台风眼或浴缸排水涡的中心区域，流体近似作刚体旋转，纯旋转大于剪切变形，即 $\frac{1}{2}|\boldsymbol{\omega}|^2 > |S|^2$。此时 $(19.4)$ 右端严格为负，即 $\Delta p > 0$——压力 $p$ 在涡核内部是**下调和函数（Subharmonic Function）**！根据第 5 章 §5.2 的调和强极值原理，$p$ 在涡核内绝不可能取得局部极大值，而是向下塌陷出一个深邃的**局部低压中心**。正是四周高气压指向涡心的径向压力梯度力 $-\nabla p$，紧紧拽住高速旋转的气流使其不致因离心力飞散！当水下螺旋桨叶梢涡核转速极高时，涡心压力 $p$ 甚至会跌破水的饱和蒸汽压，使液态水瞬间沸腾拉出一串晶莹剔透的螺旋**空化气泡带（Cavitation Vortex）**；这同样是海豚在水中能吐出稳定空气涡环而不散开的力学依靠。
> 2. **双曲驻点（高压脊）**：反之，当两股相向射流迎头对撞并在驻点处向两侧分流（如局部势流 $\mathbf{u} = (x_1, -x_2)$）时，流场无旋 $\boldsymbol{\omega} = \mathbf{0}$ 而纯拉伸挤压应变 $|S|^2 > 0$，此时 $-\Delta p = |S|^2 > 0$（上调和函数），驻点处自动拱起一座**局部高压山峰**，将迎面冲来的流体推向两侧。
> 3. **现代湍流涡识别的 $Q$-判据**：在计算流体力学中，如何从杂乱的三维流场里精准提取相干涡管？Hunt 等人（1988）提出的经典 **$Q$-判据** 定义 $Q := \frac{1}{2}(|\Lambda|^2 - |S|^2) = \frac{1}{2}\Delta p$，并将涡结构定义为等值面区域 $\{x \in \Omega : Q(x) > 0\}$——其数学本质恰恰是寻找“旋转战胜应变、拉普拉斯压力为正的低压源区”！

在全空间 $\mathbb{R}^n$（$n \ge 3$，假定无穷远处流速速降、背景压力归零）中，借助第 5 章 §5.3 的牛顿势基本解，我们可以将 $(19.2)$ 直接反演为非局部奇异积分表示（对双散度形式 $-\Delta p = \sum_{i,j} \partial_{x_i}\partial_{x_j}(u_i u_j)$ 在小挖球外分部积分）：

$$p(x,t) = \frac{1}{n(n-2)\alpha_n}\int_{\mathbb{R}^n} \frac{\operatorname{tr}\big((\nabla\mathbf{u}(y,t))^2\big)}{|x - y|^{n-2}}\,dy = -\frac{1}{n}|\mathbf{u}(x,t)|^2 + \frac{1}{n\alpha_n}\,\mathrm{P.V.}\int_{\mathbb{R}^n} \frac{n\big[(x-y)\cdot\mathbf{u}(y,t)\big]^2 - |x-y|^2|\mathbf{u}(y,t)|^2}{|x - y|^{n+2}}\,dy = \sum_{i,j=1}^n R_i R_j(u_i u_j),$$

其中 $\alpha_n$ 为 $n$ 维单位球体积，$R_j = \frac{\partial_{x_j}}{\sqrt{-\Delta}}$ 是第 13 章 §13.2 引入的 **Riesz 变换**（主值奇异积分算子，傅里叶乘子为 $\frac{i\xi_j}{|\xi|}$）。这清晰表明：不可压缩流体中的压力 $p(\cdot, t)$ 是当前时刻全局速度场 $\mathbf{u}(\cdot, t)$ 的二次非局部泛函——远方哪怕一只水母摆动触手改变了局部涡量，全空间的压力场都会在同一瞬间 $t$ 同步调整，只为誓死捍卫 $\nabla\cdot\mathbf{u} \equiv 0$ 的体积不可压缩铁律！

### 19.1.3 Leray–Helmholtz 正交投影与投影欧拉演化形式

既然压力梯度 $-\nabla p$ 的唯一职责是消除非线性惯性项 $(\mathbf{u}\cdot\nabla)\mathbf{u}$ 中试图破坏零散度与固壁不穿透条件的“可压缩势流分量”，我们完全可以在函数空间中用几何正交投影将压力彻底消去。

**定义 19.1（无散向量场空间 $L^2_\sigma(\Omega)$ 与梯度势场空间）**
设 $\Omega \subset \mathbb{R}^n$ 为具有光滑边界的有界连通开集（或全空间 $\mathbb{R}^n$、环面 $\mathbb{T}^n$）。定义紧支光滑无散向量场空间 $\mathcal{V}(\Omega) := \{\mathbf{v} \in C_c^\infty(\Omega; \mathbb{R}^n) : \nabla\cdot\mathbf{v} = 0\}$，并定义**平方可积无散向量场闭子空间** $L^2_\sigma(\Omega)$ 为 $\mathcal{V}(\Omega)$ 在标准向量值 Hilbert 空间 $L^2(\Omega; \mathbb{R}^n)$ 范数下的闭包。对于光滑场，它等价于刻画：

$$L^2_\sigma(\Omega) = \big\{\mathbf{u} \in L^2(\Omega; \mathbb{R}^n) : \nabla\cdot\mathbf{u} = 0 \text{ 于 } \mathcal{D}'(\Omega),\ \mathbf{u}\cdot\boldsymbol{\nu}\big|_{\partial\Omega} = 0 \text{ 于 } H^{-1/2}(\partial\Omega)\big\},$$

其中法向迹 $\mathbf{u}\cdot\boldsymbol{\nu}|_{\partial\Omega}$ 由带散度空间 $H(\operatorname{div}; \Omega) = \{\mathbf{u} \in L^2 : \nabla\cdot\mathbf{u} \in L^2\}$ 上的广义 Green–Gauss 恒等式 $\langle \mathbf{u}\cdot\boldsymbol{\nu}, \varphi|_{\partial\Omega}\rangle = \int_\Omega \mathbf{u}\cdot\nabla\varphi\,dx + \int_\Omega (\nabla\cdot\mathbf{u})\varphi\,dx$（$\forall \varphi \in H^1(\Omega)$）良定给出。

**定理 19.1（Helmholtz–Weyl–Leray 正交分解定理）**
向量值 Hilbert 空间 $L^2(\Omega; \mathbb{R}^n)$ 具有如下唯一正交直和分解：

$$L^2(\Omega; \mathbb{R}^n) = L^2_\sigma(\Omega) \overset{\perp}{\oplus} G(\Omega), \qquad G(\Omega) := \big\{\nabla q : q \in H^1_{\mathrm{loc}}(\Omega),\ \nabla q \in L^2(\Omega; \mathbb{R}^n)\big\}$$

（有界光滑区域上 $G(\Omega) = \nabla H^1(\Omega)$）。记 $\mathbb{P} : L^2(\Omega; \mathbb{R}^n) \to L^2_\sigma(\Omega)$ 为到无散闭子空间 $L^2_\sigma(\Omega)$ 上的正交投影算子（称为 **Leray–Helmholtz 投影算子**），$\mathbb{Q} := \mathbf{I} - \mathbb{P}$ 为到梯度子空间 $G(\Omega)$ 上的互补正交投影。则：
1. **变分与椭圆刻画**：对任意 $\mathbf{v} \in L^2(\Omega; \mathbb{R}^n)$，$\mathbb{Q}\mathbf{v} = \nabla q$，其中标量势 $q \in H^1(\Omega)/\mathbb{R}$ 是纯 Neumann 椭圆边值问题
   $$\int_\Omega \nabla q \cdot \nabla\varphi\,dx = \int_\Omega \mathbf{v}\cdot\nabla\varphi\,dx, \qquad \forall \varphi \in H^1(\Omega)$$
   （光滑时即 $\Delta q = \nabla\cdot\mathbf{v}$ 于 $\Omega$，$\partial_{\boldsymbol{\nu}} q = \mathbf{v}\cdot\boldsymbol{\nu}$ 于 $\partial\Omega$）的唯一零均值弱解，且 $\mathbb{P}\mathbf{v} = \mathbf{v} - \nabla q$。
2. **全空间/环面傅里叶乘子刻画**：在 $\mathbb{R}^n$ 或 $\mathbb{T}^n$ 上，$\mathbb{P}$ 是零阶拟微分/奇异积分算子，在傅里叶频率空间（按全局约定 $\hat{\mathbf{v}}(\xi) = \int_{\mathbb{R}^n} e^{-ix\cdot\xi}\mathbf{v}(x)\,dx$）中逐频点将复振幅向量正交投影到波矢超平面 $\xi^\perp$ 上：
   $$\widehat{\mathbb{P}\mathbf{v}}(\xi) = \left(\mathbf{I} - \frac{\xi \otimes \xi}{|\xi|^2}\right)\hat{\mathbf{v}}(\xi), \qquad \xi \in \mathbb{R}^n \setminus \{0\}.$$
3. **Sobolev 与 $L^p$ 有界性**：对一切整数 $k \ge 0$ 及 $1 < p < \infty$，$\mathbb{P}$ 连续地将 $W^{k,p}(\Omega; \mathbb{R}^n)$ 映入自身（特别在 $H^s$ 上 $\|\mathbb{P}\mathbf{v}\|_{H^s(\mathbb{R}^n)} \le \|\mathbf{v}\|_{H^s(\mathbb{R}^n)}$）；但注意在端点空间 $L^\infty$ 与 $C^k$ 上 $\mathbb{P}$ **无界**！

**【证明几何策略】**
为什么“无散切向场”与“梯度势场”天生在 $L^2$ 中正交？这本质上是外微分算子 $d$（梯度）与余微分算子 $\delta = d^*$（负散度）在流形上的伴随对偶性：$\langle \mathbf{u}, \nabla q\rangle_{L^2} = -\int_\Omega (\nabla\cdot\mathbf{u})q\,dx + \int_{\partial\Omega} (\mathbf{u}\cdot\boldsymbol{\nu})q\,dS = 0$。构造分解只需在零均值商空间 $\dot{H}^1(\Omega) = \{q \in H^1(\Omega) : \int_\Omega q\,dx = 0\}$ 上应用第 12 章 §12.3–§12.4 的 Poincaré 不等式与 Riesz 表示定理求出最佳梯度逼近 $\nabla q = \arg\min_{\nabla\varphi \in G(\Omega)} \|\mathbf{v} - \nabla\varphi\|_{L^2}^2$，残差 $\mathbf{u} = \mathbf{v} - \nabla q$ 自动与全体梯度场正交，从而自动无散且贴壁相切！至于 $L^\infty$ 端点无界性，则源于 $\mathbb{P} = \mathbf{I} + R \otimes R$ 包含零阶 Calderón–Zygmund 奇异积分核 $|x-y|^{-n}$，其对有界不连续场的响应会产生对数发散——这一分析细节将在 §19.4 成为区分二维与三维命运的关键伏笔。

**证明**：
设 $\Omega$ 为有界光滑连通开集。考虑闭子空间 $V = \{\varphi \in H^1(\Omega) : \int_\Omega \varphi\,dx = 0\}$。由第 11 章 §11.4 的零均值 Poincaré 不等式 $\|\varphi\|_{L^2(\Omega)} \le C_P \|\nabla\varphi\|_{L^2(\Omega)}$，双线性形式 $a(q, \varphi) := \int_\Omega \nabla q \cdot \nabla\varphi\,dx$ 在 $V$ 上构成等价 Hilbert 内积。对任意给定 $\mathbf{v} \in L^2(\Omega; \mathbb{R}^n)$，泛函 $\ell(\varphi) := \int_\Omega \mathbf{v}\cdot\nabla\varphi\,dx$ 满足 $|\ell(\varphi)| \le \|\mathbf{v}\|_{L^2}\|\nabla\varphi\|_{L^2}$，故由 Riesz 表示定理存在唯一 $q \in V$ 使得对一切 $\varphi \in V$（进而对一切常数平移后的 $\varphi \in H^1(\Omega)$）成立

$$\int_\Omega (\mathbf{v} - \nabla q)\cdot\nabla\varphi\,dx = 0.$$

令 $\mathbf{u} := \mathbf{v} - \nabla q \in L^2(\Omega; \mathbb{R}^n)$。首先取全体紧支检验函数 $\varphi \in C_c^\infty(\Omega) \subset H^1(\Omega)$，上式表明在分布意义下 $\nabla\cdot\mathbf{u} = 0$，从而 $\mathbf{u} \in H(\operatorname{div};\Omega)$。再对任意 $\varphi \in H^1(\Omega)$ 应用广义 Green–Gauss 公式：

$$\langle \mathbf{u}\cdot\boldsymbol{\nu}, \varphi|_{\partial\Omega}\rangle_{H^{-1/2}, H^{1/2}} = \int_\Omega \mathbf{u}\cdot\nabla\varphi\,dx + \int_\Omega (\nabla\cdot\mathbf{u})\varphi\,dx = 0 + 0 = 0.$$

由迹映射 $H^1(\Omega) \to H^{1/2}(\partial\Omega)$ 的满射性（第 11 章 §11.3），立得 $\mathbf{u}\cdot\boldsymbol{\nu}|_{\partial\Omega} = 0$，即 $\mathbf{u} \in L^2_\sigma(\Omega)$，且 $\langle \mathbf{u}, \nabla\tilde{q}\rangle_{L^2} = 0$ 对一切 $\nabla\tilde{q} \in G(\Omega)$ 成立。若另有分解 $\mathbf{v} = \mathbf{u}' + \nabla q'$，正交性给出 $\|\mathbf{u} - \mathbf{u}'\|_{L^2}^2 + \|\nabla(q - q')\|_{L^2}^2 = 0$，唯一性得证。

在全空间 $\mathbb{R}^n$ 上，对 $\nabla\cdot\mathbf{u} = 0$ 取傅里叶变换得 $i\xi\cdot\hat{\mathbf{u}}(\xi) = 0$，而梯度场 $\widehat{\nabla q}(\xi) = i\xi \hat{q}(\xi)$ 平行于波矢 $\xi$。在每个 $\xi \neq 0$ 处，欧氏复空间 $\mathbb{C}^n$ 正交分解为法向直线 $\mathbb{C}\xi$ 与切超平面 $\xi^\perp$，正交投影矩阵恰为 $\mathbf{I} - \frac{\xi\otimes\xi}{|\xi|^2}$。由于矩阵元 $\delta_{jk} - \frac{\xi_j\xi_k}{|\xi|^2}$ 对 $\xi$ 是零次齐次光滑函数（在单位球面 $S^{n-1}$ 上无穷阶光滑），在 $L^2$ 权重 $(1+|\xi|^2)^s$ 下范数不增；对一般 $1 < p < \infty$，由第 13 章 §13.2 的 Mihlin–Calderón–Zygmund 乘子定理及有界域高阶椭圆正则性（第 13 章 §13.1–§13.2，$q \in W^{k+1,p}(\Omega)$），立得 $\mathbb{P}$ 在 $W^{k,p}(\Omega;\mathbb{R}^n)$ 上的有界性。$\blacksquare$

借助 Leray–Helmholtz 投影算子 $\mathbb{P}$，对欧拉方程组 $(19.1)$ 两边作用 $\mathbb{P}$，由于 $\mathbf{u}(\cdot, t) \in L^2_\sigma(\Omega)$ 满足 $\mathbb{P}(\partial_t\mathbf{u}) = \partial_t\mathbf{u}$ 且 $\mathbb{P}(\nabla p) = \mathbf{0}$，不可压缩欧拉方程立即化归为无散空间 $L^2_\sigma(\Omega)$ 上的无压力自治非局部发展方程：

$$\partial_t \mathbf{u} + \mathbb{P}\big((\mathbf{u}\cdot\nabla)\mathbf{u}\big) = \mathbf{0}, \qquad \mathbf{u}(0) = \mathbf{u}_0 \in L^2_\sigma(\Omega). \tag{19.5}$$

更妙的是，对于任意光滑解 $\mathbf{u}$，将 $(19.5)$ 与 $\mathbf{u}$ 本身作 $L^2(\Omega)$ 内积，利用 $\mathbb{P}$ 的自伴性 $\langle \mathbb{P}\mathbf{w}, \mathbf{u}\rangle_{L^2} = \langle \mathbf{w}, \mathbb{P}\mathbf{u}\rangle_{L^2} = \langle \mathbf{w}, \mathbf{u}\rangle_{L^2}$ 以及散度定理：

$$\frac{d}{dt}\left(\frac{1}{2}\int_\Omega |\mathbf{u}(x,t)|^2\,dx\right) = -\int_\Omega \big((\mathbf{u}\cdot\nabla)\mathbf{u}\big)\cdot\mathbf{u}\,dx = -\int_\Omega \mathbf{u}\cdot\nabla\left(\frac{1}{2}|\mathbf{u}|^2\right)dx = \frac{1}{2}\int_\Omega (\nabla\cdot\mathbf{u})|\mathbf{u}|^2\,dx - \frac{1}{2}\int_{\partial\Omega} (\mathbf{u}\cdot\boldsymbol{\nu})|\mathbf{u}|^2\,dS = 0!$$

压力梯度在全流场不做一分一毫的净功，非线性惯性对流也只负责在不同空间尺度与方向之间重新分配能量，流体的**总动能 $E(t) = \frac{1}{2}\|\mathbf{u}(\cdot, t)\|_{L^2(\Omega)}^2 \equiv E(0)$ 严格守恒**！看到“动能恒定 + 投影消去法向约束力 $\nabla p$”这一结构，一个极具启发性的几何联想已在呼之欲出：在经典约束力学（达朗贝尔原理）中，当一个无外力质点在光滑曲面上自由滑行时，动能守恒，且曲面的法向支持力恰好是将自由空间直线惯性运动拉回曲面切空间的法向投影！难道不可压缩欧拉方程 $(19.5)$ 本身就是某个无穷维弯曲曲面上的自由惯性测地线方程吗？

![图 19.1：不可压缩约束下的压力泊松机制与 Leray–Helmholtz 正交投影几何](./img/fig_19_1.png)

*图 19.1 不可压缩约束下的压力泊松机制与 Leray–Helmholtz 正交投影几何。(a) 旋转主导区（$\frac{1}{2}|\boldsymbol{\omega}|^2 > |S|^2$）满足 $\Delta p > 0$，压力呈下调和塌陷形成低压涡心，指向中心的 $-\nabla p$ 提供向心力；(b) 应变主导双曲驻点区（$|S|^2 > \frac{1}{2}|\boldsymbol{\omega}|^2$）满足 $-\Delta p > 0$，形成局部高压峰迫使对撞流线偏转；(c) $L^2(\Omega;\mathbb{R}^n)$ 中的 Helmholtz–Weyl–Leray 正交直和分解与傅里叶空间波矢垂直超平面 $\xi^\perp$ 投影。*

---

## 19.2 Arnold 几何大一统：刚体转动与理想流体同为李群上的测地线！

### 19.2.1 历史的双生谜题：为什么刚体与流体共享“欧拉方程”之名？

翻开经典力学史，欧拉的名字同时冠在两组看似风马牛不相及的方程头上：一组是 §19.1 的理想流体偏微分方程 $(19.1)$；另一组则是描述太空中不受外力矩的刚体（如旋转抛出的网球拍或国际空间站中周期性自发翻转 180 度的“贾尼别科夫蝶形螺母”）绕质心自由转动的**刚体欧拉常微分方程组**：

$$\frac{d\mathbf{M}}{dt} = \mathbf{M} \times \boldsymbol{\Omega}, \qquad \mathbf{M} = \mathbb{I}\boldsymbol{\Omega} \in \mathbb{R}^3,$$

其中 $\boldsymbol{\Omega}(t) \in \mathbb{R}^3$ 是刚体在随体坐标系（Body Frame）下的瞬时角速度，$\mathbb{I} = \operatorname{diag}(I_1, I_2, I_3)$ 是主转动惯量矩阵，$\mathbf{M}$ 是随体角动量。在刚体力学中，刚体在任意时刻 $t$ 的空间姿态由一个正交旋转矩阵 $g(t) \in \mathrm{SO}(3)$ 描述；刚体的总转动动能 $T = \frac{1}{2}\langle \mathbb{I}\boldsymbol{\Omega}, \boldsymbol{\Omega}\rangle$ 定义了三维李群 $\mathrm{SO}(3)$ 上的一套**左不变黎曼度量**（因为在空间固定实验室参考系下先整体旋转一个常矩阵 $h \in \mathrm{SO}(3)$，即左乘 $g(t) \mapsto h g(t)$，随体角速度 $\boldsymbol{\Omega} = g(t)^{-1}\dot{g}(t) \in \mathfrak{so}(3)$ 保持不变！）。最小作用量原理告诉我们：自由刚体的姿态演化曲线 $t \mapsto g(t)$ 精确是 $(\mathrm{SO}(3), \langle\cdot,\cdot\rangle_{\mathrm{left}})$ 上的**黎曼测地线**。

整整两百零九年里，人们以为这两组“欧拉方程”仅仅因为出自同一位数学巨匠之手而重名。直到 1966 年，年仅 28 岁的阿诺德敏锐地洞察到：**如果把刚体的有限维旋转群 $\mathrm{SO}(3)$ 替换为连续介质流体的无穷维保体积重排映射群 $\operatorname{SDiff}(\Omega)$，把“空间实验室对称性（左不变）”对偶翻转为“流体质点重贴标签对称性（右不变）”，刚体翻转与台风旋转竟是同一个李群黎曼测地线定理在两个不同李群上的投影**！

### 19.2.2 保体积微分同胚群 $\operatorname{SDiff}(\Omega)$ 与右不变动能度量

让我们严格搭建阿诺德的几何舞台（在分析上，Ebin 与 Marsden 于 1970 年证明当光滑流形完备化为 Sobolev 微分同胚流形 $\mathcal{D}^s_\mu(\Omega)$，$s > \frac{n}{2}+1$ 时，以下一切几何运算均构成严格光滑的无穷维 Hilbert 流形与光滑测地流喷射场；本节在光滑 Fréchet/Hilbert 框架下直击其透明几何内核）。

设流体占据有界光滑连通区域 $\Omega \subset \mathbb{R}^n$（或紧黎曼流形 $(M,g)$）。在拉格朗日随体视角下，我们在初始时刻 $t=0$ 给每一个流体质点贴上它的初始位置标签 $a \in \Omega$。在时刻 $t$，全体流体质点的新空间位置给出了一个光滑双射 $x = \eta_t(a) : \Omega \to \Omega$。由于流体不可压缩且不穿透边界，映射 $\eta_t$ 将 $\partial\Omega$ 映回 $\partial\Omega$，且处处保持体积微元不变（雅可比行列式 $\det D\eta_t(a) \equiv 1$）。

**定义 19.2（保体积微分同胚群 $\operatorname{SDiff}(\Omega)$ 与右不变 $L^2$ 黎曼度量）**
1. **无穷维构型李群**：全体保持定向与体积元的边界保持光滑微分同胚集合
   $$\operatorname{SDiff}(\Omega) := \big\{\eta \in \operatorname{Diff}(\bar{\Omega}) : \det D\eta(a) \equiv 1\ (\forall a \in \Omega),\ \eta(\partial\Omega) = \partial\Omega\big\}$$
   在映射复合运算 $(\eta \circ \varphi)(a) := \eta(\varphi(a))$ 下构成无穷维群，单位元为恒等映射 $\mathrm{Id}(a) = a$。它自然嵌入环境平坦空间 $L^2(\Omega; \mathbb{R}^n)$ 中。
2. **切空间与李代数 $\mathfrak{sdiff}(\Omega)$**：设 $t \mapsto \eta_t \in \operatorname{SDiff}(\Omega)$ 为过单位元 $\eta_0 = \mathrm{Id}$ 的光滑曲线，记单位元切向量 $\mathbf{v}(a) := \left.\frac{d}{dt}\right|_{t=0}\eta_t(a)$。由第 2 章 §2.1 的 Liouville 行列式求导公式：
   $$0 = \left.\frac{d}{dt}\right|_{t=0} \det D\eta_t(a) = \operatorname{tr}(D\mathbf{v}(a)) = (\nabla\cdot\mathbf{v})(a),$$
   且边界点始终留在 $\partial\Omega$ 上迫使 $\mathbf{v}\cdot\boldsymbol{\nu}|_{\partial\Omega} = 0$。因此，单位元处的切空间（即李代数 $\mathfrak{sdiff}(\Omega) = T_{\mathrm{Id}}\operatorname{SDiff}(\Omega)$）精确是全体切于边界的光滑**无散欧拉向量场空间**：
   $$\mathfrak{sdiff}(\Omega) = \big\{\mathbf{u} \in C^\infty(\bar{\Omega}; \mathbb{R}^n) : \nabla\cdot\mathbf{u} = 0,\ \mathbf{u}\cdot\boldsymbol{\nu}\big|_{\partial\Omega} = 0\big\}.$$
   而在任意构型点 $\eta \in \operatorname{SDiff}(\Omega)$ 处，流形切空间由右平移 $R_\eta(\zeta) = \zeta \circ \eta$ 张成：
   $$T_\eta\operatorname{SDiff}(\Omega) = \big\{\mathbf{V} = \mathbf{u} \circ \eta : \mathbf{u} \in \mathfrak{sdiff}(\Omega)\big\},$$
   物理上，$\mathbf{V}(a) = \dot{\eta}_t(a)$ 是质点 $a$ 的拉格朗日速度，而 $\mathbf{u}(x,t) = \dot{\eta}_t(\eta_t^{-1}(x))$ 正是在空间固定点 $x = \eta_t(a)$ 观测到的**欧拉速度场**！
3. **质点重贴标签对称性与右不变动能度量**：在点 $\eta \in \operatorname{SDiff}(\Omega)$ 的切空间 $T_\eta\operatorname{SDiff}(\Omega)$ 上，用流体的物理总动能定义黎曼内积：
   $$\langle \mathbf{V}_1, \mathbf{V}_2 \rangle_\eta := \int_\Omega \mathbf{V}_1(a) \cdot \mathbf{V}_2(a)\,da, \qquad \forall \mathbf{V}_1, \mathbf{V}_2 \in T_\eta\operatorname{SDiff}(\Omega). \tag{19.6}$$
   对任意固定的保体积重贴标签映射 $\varphi \in \operatorname{SDiff}(\Omega)$，考虑右乘映射 $R_\varphi : \eta \mapsto \eta \circ \varphi$，其切映射为 $(dR_\varphi)_\eta(\mathbf{V}) = \mathbf{V} \circ \varphi$。利用换元公式及 $\det D\varphi(a) \equiv 1$，立即验证：
   $$\big\langle (dR_\varphi)_\eta \mathbf{V}_1,\, (dR_\varphi)_\eta \mathbf{V}_2 \big\rangle_{\eta\circ\varphi} = \int_\Omega \mathbf{V}_1(\varphi(a))\cdot\mathbf{V}_2(\varphi(a))\,da = \int_\Omega \mathbf{V}_1(x)\cdot\mathbf{V}_2(x)\,\det(D\varphi^{-1}(x))\,dx = \langle \mathbf{V}_1, \mathbf{V}_2 \rangle_\eta!$$

> **【几何透视：为什么刚体是左不变，而流体必须是右不变？】**
> 这绝非形式巧合，而是空间观察系与物质内禀对称性的精准对偶！
> - 对**刚体**而言，将刚体在物理空间中整体旋转（**左乘** $g \mapsto h g$）不改变动能，但若在初始刚体内部把一块铁和一块木头互换位置（右乘），转动惯量张量就会改变；因此刚体动能是 $\mathrm{SO}(3)$ 上的**左不变度量**。
> - 对**均质不可压缩流体**而言，容器 $\Omega$ 的几何形状可能是非对称的土豆形（不能对空间作左乘旋转！），但所有流体微团具有完全相同的密度——在 $t=0$ 时刻偷偷将内部流体质点的身份证标签作一次保体积洗牌置换（**右乘** $\eta_t \mapsto \eta_t \circ \varphi$），欧拉速度场 $\mathbf{u}_t = (\dot{\eta}_t \circ \varphi) \circ (\eta_t \circ \varphi)^{-1} = \dot{\eta}_t \circ \eta_t^{-1}$ 连一根毫毛都不会变！这种无穷维**质点重贴标签对称性（Particle Relabeling Symmetry）**迫使动能成为 $\operatorname{SDiff}(\Omega)$ 上的**右不变黎曼度量**；并且按照第 1 章 §1.4 诺特定理的精神，这一无穷维右乘对称群所对应的诺特守恒量，恰恰就是我们将在 §19.3 看到的无穷多个开尔文环量守恒律！

### 19.2.3 Arnold 测地线定理与第二基本形式的透明证明

现在我们可以陈述并证明现代几何流体力学的奠基定理。

**定理 19.2（Arnold 理想流体测地线定理，1966）**
设 $\Omega \subset \mathbb{R}^n$ 为有界光滑连通区域（或环面 $\mathbb{T}^n$）。一条光滑流动映射曲线 $t \mapsto \eta_t \in \operatorname{SDiff}(\Omega)$（$t \in [0,T]$）是黎曼流形 $(\operatorname{SDiff}(\Omega), \langle\cdot,\cdot\rangle)$ 上的**测地线**（即动能作用量泛函 $\mathcal{S}[\eta] = \int_0^T \frac{1}{2}\langle \dot{\eta}_t, \dot{\eta}_t\rangle_{\eta_t}\,dt$ 在固定端点变分下的驻点），当且仅当其诱导的欧拉速度场 $\mathbf{u}(x,t) := \dot{\eta}_t(\eta_t^{-1}(x))$ 满足不可压缩欧拉方程组 $(19.1)$！

进一步地，将 $(\operatorname{SDiff}(\Omega), \langle\cdot,\cdot\rangle)$ 视为平坦环境 Hilbert 空间 $L^2(\Omega; \mathbb{R}^n)$ 的等距嵌入子流形，则任意切向量对 $\mathbf{U} = \mathbf{u}\circ\eta,\, \mathbf{V} = \mathbf{v}\circ\eta \in T_\eta\operatorname{SDiff}(\Omega)$ 的外在**第二基本形式（Second Fundamental Form）**精确为

$$\mathrm{II}_\eta(\mathbf{U}, \mathbf{V}) = \Big(\mathbb{Q}\big((\mathbf{u}\cdot\nabla)\mathbf{v}\big)\Big) \circ \eta = -(\nabla p_{\mathbf{u},\mathbf{v}}) \circ \eta, \tag{19.7}$$

其中 $\mathbb{Q} = \mathbf{I} - \mathbb{P}$ 为定理 19.1 的梯度投影。特别地，流体质点的拉格朗日加速度 $\ddot{\eta}_t = -(\nabla p_t)\circ\eta_t = -\mathrm{II}_{\eta_t}(\dot{\eta}_t, \dot{\eta}_t)$ 处处正交于流形切空间 $T_{\eta_t}\operatorname{SDiff}(\Omega)$！

**【证明几何策略】**
我们给出极其透明的“双视角合一”证明：由于 $(19.6)$ 给出的内积 $\int_\Omega \mathbf{V}_1(a)\cdot\mathbf{V}_2(a)\,da$ 不含显式依赖 $\eta$ 的权重函数，$\operatorname{SDiff}(\Omega)$ 是平坦欧氏空间 $L^2(\Omega; \mathbb{R}^n)$ 的**等距子流形**！在平坦空间中，自由质点的测地线本是匀速直线 $\ddot{\eta}_t = \mathbf{0}$；但一旦质点被限制在弯曲子流形 $\operatorname{SDiff}(\Omega)$ 上运动，黎曼几何的 Gauss 子流形公式告诉我们：内蕴协变导数 $\nabla_{\dot{\eta}_t}\dot{\eta}_t$ 就是环境平坦二阶导数 $\ddot{\eta}_t$ 在切空间 $T_{\eta_t}\operatorname{SDiff}(\Omega)$ 上的正交投影！因此，“内蕴测地线 $\nabla_{\dot{\eta}_t}\dot{\eta}_t = \mathbf{0}$”在几何上只有一句话：**环境加速度 $\ddot{\eta}_t$ 必须完全垂直于切空间 $T_{\eta_t}\operatorname{SDiff}(\Omega)$**！再用右平移拉回单位元，由定理 19.1 知无散切空间的正交补恰为梯度场空间 $\nabla H^1(\Omega)$，压力梯度 $-\nabla p$ 瞬间破茧而出！

**证明**：
设 $t \mapsto \eta_t \in \operatorname{SDiff}(\Omega)$ 为光滑曲线，其欧拉速度场为 $\mathbf{u}(x,t) = \dot{\eta}_t(\eta_t^{-1}(x))$，即恒有复合关系 $\dot{\eta}_t(a) = \mathbf{u}(\eta_t(a), t)$。对时间 $t$ 在环境空间 $L^2(\Omega; \mathbb{R}^n)$ 中应用链式法则再求导一次，得到每个流体质点 $a$ 的拉格朗日加速度：

$$\ddot{\eta}_t(a) = \frac{d}{dt}\big(\mathbf{u}(\eta_t(a), t)\big) = \partial_t \mathbf{u}(\eta_t(a), t) + \big(\dot{\eta}_t(a)\cdot\nabla\big)\mathbf{u}(\eta_t(a), t) = \Big(\partial_t \mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u}\Big)\circ \eta_t(a).$$

现在计算动能作用量 $\mathcal{S}[\eta] = \frac{1}{2}\int_0^T \int_\Omega |\dot{\eta}_t(a)|^2\,da\,dt$ 沿子流形 $\operatorname{SDiff}(\Omega)$ 内部光滑变形族 $(s,t) \mapsto \eta_{t,s} \in \operatorname{SDiff}(\Omega)$（固定端点 $\eta_{0,s} = \eta_0,\, \eta_{T,s} = \eta_T$）的一阶变分。记变分向量场为 $\delta\eta_t(a) := \left.\frac{\partial}{\partial s}\right|_{s=0} \eta_{t,s}(a) \in T_{\eta_t}\operatorname{SDiff}(\Omega)$。由定义 19.2，存在满足 $\delta\mathbf{w}(\cdot, 0) = \delta\mathbf{w}(\cdot, T) = \mathbf{0}$ 的一族无散切向欧拉变分场 $\delta\mathbf{w}(\cdot, t) \in \mathfrak{sdiff}(\Omega)$，使得 $\delta\eta_t = (\delta\mathbf{w}_t) \circ \eta_t$。对时间 $t$ 分部积分并利用保体积换元 $x = \eta_t(a)$（$\det D\eta_t \equiv 1$）：

$$\begin{aligned}
\left.\frac{d}{ds}\right|_{s=0} \mathcal{S}[\eta_{\cdot, s}] &= \int_0^T \int_\Omega \dot{\eta}_t(a) \cdot \partial_t(\delta\eta_t(a))\,da\,dt = -\int_0^T \int_\Omega \ddot{\eta}_t(a) \cdot \delta\eta_t(a)\,da\,dt \\
&= -\int_0^T \int_\Omega \Big[\big(\partial_t\mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u}\big)\circ \eta_t(a)\Big] \cdot \big(\delta\mathbf{w}_t \circ \eta_t(a)\big)\,da\,dt \\
&= -\int_0^T \int_\Omega \big(\partial_t\mathbf{u}(x,t) + (\mathbf{u}\cdot\nabla)\mathbf{u}(x,t)\big) \cdot \delta\mathbf{w}(x,t)\,dx\,dt.
\end{aligned}$$

由于 $\delta\mathbf{w}(\cdot, t)$ 可遍取时间紧支的全体光滑无散切向向量场（其在 $L^2((0,T); L^2_\sigma(\Omega))$ 中稠密），驻点条件 $\delta\mathcal{S}[\eta] = 0$ 成立当且仅当在每一时刻 $t \in (0,T)$，向量场 $\partial_t\mathbf{u}(\cdot, t) + (\mathbf{u}\cdot\nabla)\mathbf{u}(\cdot, t)$ 在 $L^2(\Omega; \mathbb{R}^n)$ 中与整个无散子空间 $L^2_\sigma(\Omega)$ 正交！根据定理 19.1（Helmholtz–Weyl–Leray 正交分解），$(L^2_\sigma(\Omega))^\perp = \nabla H^1(\Omega)$，故这当且仅当存在唯一（差一个时间依赖常数）的标量场 $p(\cdot, t) \in H^1(\Omega)$ 使得

$$\partial_t\mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} = -\nabla p \iff \partial_t\mathbf{u} + \mathbb{P}\big((\mathbf{u}\cdot\nabla)\mathbf{u}\big) = \mathbf{0}.$$

最后验证第二基本形式公式 $(19.7)$。对任意 $\mathbf{u}, \mathbf{v} \in \mathfrak{sdiff}(\Omega)$，将 $\mathbf{V}(\zeta) = \mathbf{v} \circ \zeta$ 视为 $\operatorname{SDiff}(\Omega)$ 上的右不变切向量场，沿过 $\eta$ 且切向量为 $\mathbf{U} = \mathbf{u}\circ\eta$ 的曲线 $\zeta_\tau$ 在平坦环境空间 $L^2(\Omega; \mathbb{R}^n)$ 中求方向导数：

$$\big(D^{\mathrm{amb}}_{\mathbf{U}} \mathbf{V}\big)(a) = \left.\frac{d}{d\tau}\right|_{\tau=0} \mathbf{v}(\zeta_\tau(a)) = \big((\mathbf{u}\cdot\nabla)\mathbf{v}\big)(\eta(a)).$$

将右端通过右平移拉回分解为切向部 $\big(\mathbb{P}((\mathbf{u}\cdot\nabla)\mathbf{v})\big)\circ\eta \in T_\eta\operatorname{SDiff}(\Omega)$ 与法向部 $\big(\mathbb{Q}((\mathbf{u}\cdot\nabla)\mathbf{v})\big)\circ\eta \in (T_\eta\operatorname{SDiff}(\Omega))^\perp$。根据等距嵌入子流形的 Gauss 公式 $D^{\mathrm{amb}}_{\mathbf{U}}\mathbf{V} = \nabla_{\mathbf{U}}\mathbf{V} + \mathrm{II}_\eta(\mathbf{U}, \mathbf{V})$，切向投影给出 Levi-Civita 协变导数 $\nabla_{\mathbf{U}}\mathbf{V} = \big(\mathbb{P}((\mathbf{u}\cdot\nabla)\mathbf{v})\big)\circ\eta$，法向投影恰好给出 $(19.7)$！注意对任意 $\varphi \in H^1(\Omega)$，分部积分给出

$$\int_\Omega \big((\mathbf{u}\cdot\nabla)\mathbf{v}\big)\cdot\nabla\varphi\,dx = -\sum_{i,j=1}^n \int_\Omega u_i v_j \partial_{x_i x_j}^2\varphi\,dx + \int_{\partial\Omega} (\mathbf{u}\cdot\boldsymbol{\nu})(\mathbf{v}\cdot\nabla\varphi)\,dS = -\int_\Omega D^2\varphi(\mathbf{u}, \mathbf{v})\,dx,$$

关于 $\mathbf{u}, \mathbf{v}$ 严格对称，印证了第二基本形式 $\mathrm{II}_\eta(\mathbf{U}, \mathbf{V}) = \mathrm{II}_\eta(\mathbf{V}, \mathbf{U})$ 的对称性与无挠性！$\blacksquare$

定理 19.2 还架起了一座直通第 27 章最优传输理论的奇妙桥梁：在平坦空间 $L^2(\Omega; \mathbb{R}^n)$ 中，如果给你一个任意的可压缩变形映射 $\Phi : \Omega \to \Omega$，它在弯曲子流形 $\operatorname{SDiff}(\Omega)$ 上的最近邻正交投影点 $\eta_* = \arg\min_{\eta \in \operatorname{SDiff}(\Omega)} \|\Phi - \eta\|_{L^2}^2$ 是什么？这恰好将一般映射唯一分解为凸势函数梯度与保体积微分同胚的复合 $\Phi = (\nabla\psi) \circ \eta_*$——这就是第 27 章 §27.1 的 **Brenier 极分解定理**，可看作定理 19.1 无穷小线性正交分解 $\mathbf{v} = \nabla q + \mathbf{u}$ 在非线性大变形群层面的全局指数映射提升！

![图 19.2：Arnold 几何流体力学图景——保体积微分同胚群 $\operatorname{SDiff}(\Omega)$ 上的黎曼测地线与第二基本形式压力约束](./img/fig_19_2.png)

*图 19.2 Arnold 几何流体力学图景：$\operatorname{SDiff}(\Omega)$ 上的黎曼测地线与第二基本形式。理想流体的拉格朗日流映射 $t \mapsto \eta_t$ 在平坦环境空间 $L^2(\Omega;\mathbb{R}^n)$ 的保体积子流形 $\operatorname{SDiff}(\Omega)$ 上沿惯性测地线滑行（内蕴协变加速度 $\nabla_{\dot{\eta}_t}\dot{\eta}_t = \mathbf{0}$）；压力梯度 $-(\nabla p_t)\circ\eta_t$ 精确充当垂直于切空间的流形第二基本形式法向约束力。*

### 19.2.4 负截面曲率与蝴蝶效应：为什么两周之后的天气不可精确预报？

既然理想流体的流动是 $\operatorname{SDiff}(\Omega)$ 上的测地线，一个震撼人心的物理推论便唾手可得：**如果在初始时刻 $t=0$，全球气象卫星对大气初始风场的测量存在一丝微不足道的扰动，两条从极邻近初态出发的流体测地线 $\eta_t^{(1)}$ 与 $\eta_t^{(2)}$ 随着时间推移会保持并肩前行，还是会分道扬镳？**

在黎曼几何中，相邻测地线之间的偏离向量场 $J(t)$ 由著名的 **Jacobi 测地偏离方程** $\nabla_{\dot{\eta}}^2 J + R(J, \dot{\eta})\dot{\eta} = 0$ 控制，其命运完全取决于流形的**截面曲率（Sectional Curvature）** $K$：
- 在**正曲率**流形（如地球球面 $S^2$ 或等惯量刚体群 $\mathrm{SO}(3)$，$K > 0$）上，最初平行出发的测地线会像两条经线在赤道平行、在北极重新交汇一样周期性振荡靠拢，初始误差保持有界；
- 在**负曲率**流形（如双曲马鞍面 $\mathbb{H}^2$，$K < 0$）上，Jacobi 方程变成指数发散方程 $\ddot{y} - |K| v^2 y = 0$，相邻测地线的距离按双曲余弦/指数律 $\|J(t)\| \sim \|J(0)\| e^{\sqrt{|K|}\|\dot{\eta}\| t}$ **灾难性放大**！

1966 年，阿诺德算出了二维周期环面 $\mathbb{T}^2 = (\mathbb{R}/2\pi\mathbb{Z})^2$（面积 $|\mathbb{T}^2| = 4\pi^2$）上保面积微分同胚群 $\operatorname{SDiff}(\mathbb{T}^2)$ 的截面曲率，震惊了整个数学界与气象学界——借助我们在定理 19.2 中导出的平坦环境子流形第二基本形式 $(19.7)$，我们仅用短短几行初等微积分就能严格证出这一不朽结果！

**命题 19.1（Arnold 环面流体群的负截面曲率定理）**
在二维平坦环面 $\mathbb{T}^2 = (\mathbb{R}/2\pi\mathbb{Z})^2$ 上，设 $\boldsymbol{\xi}(x) = \nabla^\perp \cos(k\cdot x) = (-k_2\sin(k\cdot x),\, k_1\sin(k\cdot x))^\top$ 为任意波矢 $k = (k_1, k_2) \in \mathbb{Z}^2 \setminus \{0\}$ 生成的平行信风剪切流（Kolmogorov 稳态欧拉流）。则：
1. 对**一切**切向量 $\boldsymbol{\zeta} \in \mathfrak{sdiff}(\mathbb{T}^2)$（不平行于 $\boldsymbol{\xi}$），由 $(\boldsymbol{\xi}, \boldsymbol{\zeta})$ 张成的二维切平面的黎曼截面曲率恒为**非正数**：$K(\boldsymbol{\xi}, \boldsymbol{\zeta}) \le 0$！
2. 特别地，取另一不共线波矢 $m = (m_1, m_2) \in \mathbb{Z}^2$（即 $k \times m := k_1 m_2 - k_2 m_1 \neq 0$）对应的扰动模态 $\boldsymbol{\zeta}(x) = \nabla^\perp \cos(m\cdot x)$，截面曲率具有精确显式严格负值：
   $$K(\boldsymbol{\xi}, \boldsymbol{\zeta}) = -\frac{(k_1 m_2 - k_2 m_1)^4}{8\pi^2 |k|^2 |m|^2}\left(\frac{1}{|k + m|^2} + \frac{1}{|k - m|^2}\right) < 0! \tag{19.8}$$

**证明**：
由于环面 $\mathbb{T}^2$ 本身具有平坦欧氏度量，无穷维微分同胚环境流形在局部等距于平坦 Hilbert 空间 $L^2(\mathbb{T}^2; \mathbb{R}^2)$（环境黎曼曲率张量 $R^{\mathrm{amb}} \equiv 0$）。根据黎曼几何中等距子流形的 **Gauss 绝妙方程（Gauss Equation）**，在单位元 $\mathrm{Id}$ 处对任意线性无关切向量 $\boldsymbol{\xi}, \boldsymbol{\zeta} \in \mathfrak{sdiff}(\mathbb{T}^2)$ 有：

$$\big\langle R(\boldsymbol{\xi}, \boldsymbol{\zeta})\boldsymbol{\zeta},\, \boldsymbol{\xi}\big\rangle_{L^2} = \big\langle \mathrm{II}_{\mathrm{Id}}(\boldsymbol{\xi}, \boldsymbol{\xi}),\, \mathrm{II}_{\mathrm{Id}}(\boldsymbol{\zeta}, \boldsymbol{\zeta})\big\rangle_{L^2} - \big\|\mathrm{II}_{\mathrm{Id}}(\boldsymbol{\xi}, \boldsymbol{\zeta})\big\|_{L^2}^2, \tag{19.9}$$

其中由 $(19.7)$ 知 $\mathrm{II}_{\mathrm{Id}}(\mathbf{u}, \mathbf{v}) = \mathbb{Q}\big((\mathbf{u}\cdot\nabla)\mathbf{v}\big)$。现在计算信风模态 $\boldsymbol{\xi}(x) = (-k_2, k_1)^\top \sin(k\cdot x)$ 的自对流项：注意到速度方向处处正交于波矢，$\boldsymbol{\xi}(x)\cdot k = (-k_2 k_1 + k_1 k_2)\sin(k\cdot x) \equiv 0$！因此

$$(\boldsymbol{\xi}\cdot\nabla)\boldsymbol{\xi} = (-k_2, k_1)^\top (\boldsymbol{\xi}\cdot k)\cos(k\cdot x) \equiv \mathbf{0} \implies \mathrm{II}_{\mathrm{Id}}(\boldsymbol{\xi}, \boldsymbol{\xi}) \equiv \mathbf{0}!$$

将 $\mathrm{II}_{\mathrm{Id}}(\boldsymbol{\xi}, \boldsymbol{\xi}) = \mathbf{0}$ 代入 Gauss 方程 $(19.9)$，第一项瞬间归零！于是对**任何**切向量 $\boldsymbol{\zeta} \in \mathfrak{sdiff}(\mathbb{T}^2)$，恒有

$$\big\langle R(\boldsymbol{\xi}, \boldsymbol{\zeta})\boldsymbol{\zeta},\, \boldsymbol{\xi}\big\rangle_{L^2} = -\big\|\mathrm{II}_{\mathrm{Id}}(\boldsymbol{\xi}, \boldsymbol{\zeta})\big\|_{L^2(\mathbb{T}^2)}^2 \le 0,$$

性质 1 一行得证！

接下来对 $\boldsymbol{\zeta}(x) = (-m_2, m_1)^\top \sin(m\cdot x)$（$k \times m \neq 0$）精确算出 $\|\mathrm{II}_{\mathrm{Id}}(\boldsymbol{\xi}, \boldsymbol{\zeta})\|_{L^2}^2$。首先算范数平方：$\|\boldsymbol{\xi}\|_{L^2}^2 = |k|^2 \int_{\mathbb{T}^2} \sin^2(k\cdot x)\,dx = 2\pi^2 |k|^2$，同理 $\|\boldsymbol{\zeta}\|_{L^2}^2 = 2\pi^2 |m|^2$，且因 $m \neq \pm k$ 有 $\langle \boldsymbol{\xi}, \boldsymbol{\zeta}\rangle_{L^2} = 0$。其次求混合对流项的散度（注意到 $\boldsymbol{\xi}\cdot m = -k_2 m_1 + k_1 m_2 = k \times m$）：

$$\begin{aligned}
\nabla\cdot\big((\boldsymbol{\xi}\cdot\nabla)\boldsymbol{\zeta}\big) &= \nabla\cdot\Big[(k \times m)(-m_2, m_1)^\top \sin(k\cdot x)\cos(m\cdot x)\Big] \\
&= (k \times m)(-m_2 k_1 + m_1 k_2)\cos(k\cdot x)\cos(m\cdot x) \\
&= -\frac{(k \times m)^2}{2}\Big[\cos\big((k+m)\cdot x\big) + \cos\big((k-m)\cdot x\big)\Big].
\end{aligned}$$

由定理 19.1，$\mathrm{II}_{\mathrm{Id}}(\boldsymbol{\xi}, \boldsymbol{\zeta}) = \nabla q$ 满足 $\Delta q = \nabla\cdot((\boldsymbol{\xi}\cdot\nabla)\boldsymbol{\zeta})$，在傅里叶基底上直接读出势函数

$$q(x) = \frac{(k \times m)^2}{2}\left[\frac{\cos\big((k+m)\cdot x\big)}{|k+m|^2} + \frac{\cos\big((k-m)\cdot x\big)}{|k-m|^2}\right].$$

由于 $k \times m \neq 0$ 蕴含 $k+m \neq \pm(k-m)$ 且二者皆非零，两余弦项梯度在 $L^2(\mathbb{T}^2)$ 中正交，故

$$\big\|\mathrm{II}_{\mathrm{Id}}(\boldsymbol{\xi}, \boldsymbol{\zeta})\big\|_{L^2}^2 = \|\nabla q\|_{L^2}^2 = \frac{(k \times m)^4}{4} \cdot 2\pi^2\left(\frac{1}{|k+m|^2} + \frac{1}{|k-m|^2}\right) = \frac{\pi^2 (k \times m)^4}{2}\left(\frac{1}{|k+m|^2} + \frac{1}{|k-m|^2}\right).$$

将其除以 $\|\boldsymbol{\xi}\|_{L^2}^2 \|\boldsymbol{\zeta}\|_{L^2}^2 = 4\pi^4 |k|^2 |m|^2$，即得公式 $(19.8)$！$\blacksquare$

让我们用阿诺德自己的量纲估算感受 $(19.8)$ 带来的震撼：取正交同尺度模态 $k = (1,0),\, m = (0,1)$，公式 $(19.8)$ 给出 $K = -\frac{1}{8\pi^2} = -\frac{1}{2|\mathbb{T}^2|}$。若大气信风带以特征流速 $v$ 绕地球流动，流体质点绕大尺度环流一周的特征时间为 $T_{\mathrm{turn}} = L / v$（对地球信风约为数周），则测地偏离特征增长率 $\sqrt{|K|}\|\boldsymbol{\xi}\|_{L^2}$ 对应每经过一个特征周转期，初始流体粒子位置的预测误差便放大约 $e^{\pi\sqrt{2}} \approx 85$ 倍；仅仅经过两到三个周期（约两周到一个月），误差便放大 $10^4 \sim 10^5$ 倍，彻底淹没全球尺度！

注意这里一个极其微妙的区分：在二维欧拉流中（我们将在 §19.4 严格证明），**欧拉速度场本身**是稳定的，但代表大气水汽、污染物与气团真实轨迹的**拉格朗日流映射 $\eta_t \in \operatorname{SDiff}(\Omega)$** 却因构型流形的负曲率而表现出剧烈的指数拉伸与折叠——这就是流体力学中著名的**拉格朗日混沌（Lagrangian Chaos）**！即便是在三维空间中一个形式极其简单的稳态解析欧拉解——**Arnold–Beltrami–Childress（ABC）流**

$$\mathbf{u}_{\mathrm{ABC}}(x) = \big(A\sin x_3 + C\cos x_2,\ B\sin x_1 + A\cos x_3,\ C\sin x_2 + B\cos x_1\big)^\top$$

（它满足 $\nabla \times \mathbf{u}_{\mathrm{ABC}} = \mathbf{u}_{\mathrm{ABC}}$，故 $(\mathbf{u}\cdot\nabla)\mathbf{u} = \boldsymbol{\omega}\times\mathbf{u} + \frac{1}{2}\nabla|\mathbf{u}|^2 = \frac{1}{2}\nabla|\mathbf{u}|^2$，自动成为稳态欧拉精确解！），流体质点的轨迹常微分方程 $\dot{x} = \mathbf{u}_{\mathrm{ABC}}(x)$ 也已经呈现出满布相空间的横截同宿缠结与混沌奇异吸引区。

![图 19.3：$\operatorname{SDiff}(\mathbb{T}^2)$ 负截面曲率诱导的测地线指数发散与拉格朗日粒子混沌](./img/fig_19_3.png)

*图 19.3 $\operatorname{SDiff}(\mathbb{T}^2)$ 负截面曲率与拉格朗日混沌。(a) 双曲负曲率几何迫使邻近流体测地线 $\eta_t^{(1)}, \eta_t^{(2)}$ 按指数律发散，构成大气可预报性上限的几何根源；(b) 固定信风模态 $k=(1,0)$ 时命题 19.1 截面曲率 $K(k,m)$ 在波矢平面 $(m_1,m_2)$ 上的严格非正分布；(c) 稳态欧拉精确解 ABC 流在截面 $x_3=0$ 上的 KAM 环面与混沌海及示踪流体斑的指数拉伸折叠。*

---

## 19.3 涡量动力学、Kelvin 环量守恒与 Biot–Savart 非局部重构

### 19.3.1 从机翼起步涡与海豚气泡环看流体演化的真正主角

在 §19.1 中我们看到，速度-压力表述 $(19.1)$ 虽然直观，但非局部的压力梯度 $-\nabla p$ 时刻耦合在方程右端。在真实流体世界里，真正赋予流动生命与形态骨架的物理量并非速度本身，而是流体的局部自转角速度——**涡量（Vorticity）**。

不妨观察两个令人难忘的物理现场：
1. **飞机机翼为什么能产生升力？** 当一架静止在跑道上的客机加速滑跑并拉起机头时，原本环量处处为零的静止空气怎么可能在机翼周围凭空生出提供升力的顺时针环流（茹科夫斯基升力定律 $L = \rho_\infty U_\infty \Gamma$）？如果你在风洞翼型后缘撒入烟雾，就会在机翼启动瞬间清晰目睹一团逆时针旋转的**起步涡（Starting Vortex）**从尖锐后缘脱落并留在了跑道后方——机翼顺时针附着环流与脱落起步涡的环量之和严格保持为零！
2. **海豚的水下空气涡环游戏**：聪明的宽吻海豚能向水中吐出一圈银白色的旋转气泡环（Vortex Ring）。这个没有任何固体骨架支撑的气泡环不仅能像刚性飞盘一样在水中稳健地向前自推进数米，更奇妙的是，当两个同轴同向的涡环一前一后紧随前进时，后方涡环会自动收缩加速、从前方膨胀减速的涡环肚子正中央“嗖”地穿心而过；紧接着角色互换，原本在前的涡环又收缩追上并穿过新前锋，周而复始地上演**双涡环蛙跳（Leapfrogging）**芭蕾！

要统一解释上述奇观，只需对三维不可压缩欧拉动量方程 $\partial_t\mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} = -\nabla p$ 两边取旋度 $\nabla \times$。首先回顾三维矢量分析中极其重要的 **Lamb 向量恒等式**：

$$(\mathbf{u}\cdot\nabla)\mathbf{u} = \boldsymbol{\omega} \times \mathbf{u} + \frac{1}{2}\nabla|\mathbf{u}|^2, \qquad \boldsymbol{\omega} := \nabla \times \mathbf{u}.$$

于是欧拉动量方程等价地改写为旋转形式 $\partial_t\mathbf{u} + \boldsymbol{\omega} \times \mathbf{u} = -\nabla\left(p + \frac{1}{2}|\mathbf{u}|^2\right)$（在定常流 $\partial_t\mathbf{u} = \mathbf{0}$ 下，与 $\mathbf{u}$ 点乘立即给出沿流线伯努利水头 $B := p + \frac{1}{2}|\mathbf{u}|^2$ 守恒！）。现在两边取旋度，由于梯度的旋度恒为零（第 1 章 §1.2 拓扑恒等式 $d^2 = 0$），讨厌的非局部压力 $p$ 连同动能梯度 $\frac{1}{2}\nabla|\mathbf{u}|^2$ 瞬间烟消云散！再展开双旋度 $\nabla \times (\boldsymbol{\omega} \times \mathbf{u})$：

$$\nabla \times (\boldsymbol{\omega} \times \mathbf{u}) = (\mathbf{u}\cdot\nabla)\boldsymbol{\omega} - (\boldsymbol{\omega}\cdot\nabla)\mathbf{u} + \boldsymbol{\omega}\underbrace{(\nabla\cdot\mathbf{u})}_{=\,0} - \mathbf{u}\underbrace{(\nabla\cdot\boldsymbol{\omega})}_{=\,0}.$$

利用不可压缩性 $\nabla\cdot\mathbf{u} = 0$ 与旋度无散性 $\nabla\cdot\boldsymbol{\omega} = \nabla\cdot(\nabla\times\mathbf{u}) \equiv 0$，我们得到了流体力学中最核心的**三维涡量演化方程（Vorticity Transport-Stretching Equation）**：

$$\partial_t \boldsymbol{\omega} + (\mathbf{u}\cdot\nabla)\boldsymbol{\omega} = (\boldsymbol{\omega}\cdot\nabla)\mathbf{u} \quad \Longleftrightarrow \quad \frac{D\boldsymbol{\omega}}{Dt} = (\boldsymbol{\omega}\cdot\nabla)\mathbf{u}. \tag{19.10}$$

注意若引入两个向量场的标准李括号 $[\mathbf{u}, \boldsymbol{\omega}]_{\mathrm{vec}} := (\mathbf{u}\cdot\nabla)\boldsymbol{\omega} - (\boldsymbol{\omega}\cdot\nabla)\mathbf{u}$，方程 $(19.10)$ 竟然浓缩为极其纯粹的几何对易方程：

$$\partial_t \boldsymbol{\omega} + [\mathbf{u}, \boldsymbol{\omega}]_{\mathrm{vec}} = \mathbf{0}!$$

更进一步，利用 §19.1.2 的速度梯度分解 $\nabla\mathbf{u} = S + \Lambda$，由于反对称部作用在自身轴向量上恒为零（$\Lambda\boldsymbol{\omega} = \frac{1}{2}\boldsymbol{\omega}\times\boldsymbol{\omega} = \mathbf{0}$），右端涡拉伸项实质上完全由对称应变率张量 $S$ 掌控：$(\boldsymbol{\omega}\cdot\nabla)\mathbf{u} = (\nabla\mathbf{u})\boldsymbol{\omega} = S\boldsymbol{\omega}$。当应变主轴将流体微团沿涡向量 $\boldsymbol{\omega}$ 方向拉长时，$S\boldsymbol{\omega}$ 使 $|\boldsymbol{\omega}|$ 增大（**涡拉伸 Vortex Stretching**）；当 $S$ 具有垂直于 $\boldsymbol{\omega}$ 的分量时，$S\boldsymbol{\omega}$ 将涡轴方向扳转（**涡倾斜 Vortex Tilting**）。

### 19.3.2 外微分李导数三行证毕 Kelvin 环量定理与 Helmholtz 涡管冻结

在传统流体力学教科书中，证明开尔文（Lord Kelvin, 1869）环量守恒与亥姆霍兹（H. von Helmholtz, 1858）三大涡旋定律往往需要连篇累牍的曲线参数求导与下标张量缩并。然而站在本书第 1 章 §1.2–§1.3 外微分形式与李导数的制高点上，哪怕在任意 $n$ 维弯曲黎曼流形 $(M, g)$ 上，这两大经典基石也不过是 **Cartan 魔术公式 $\mathcal{L}_{\mathbf{u}} = d\iota_{\mathbf{u}} + \iota_{\mathbf{u}} d$ 与外微分幂零律 $d^2 = 0$ 的三行直接推论**！

通过度量张量将速度向量场 $\mathbf{u}$ 降指标为**速度 1-形式** $u^\flat := \sum_{i=1}^n u_i\,dx_i$（在流形上即 $u^\flat(\mathbf{w}) = g(\mathbf{u}, \mathbf{w})$），并定义**涡量 2-形式** $\varpi := d u^\flat = \sum_{1 \le i < j \le n} (\partial_{x_i} u_j - \partial_{x_j} u_i)\,dx_i \wedge dx_j$（在 $\mathbb{R}^2$ 中 $\varpi = \omega\,dx_1 \wedge dx_2$；在 $\mathbb{R}^3$ 中 $\varpi = \iota_{\boldsymbol{\omega}}\,\mathrm{vol} = \omega_1\,dx_2\wedge dx_3 + \omega_2\,dx_3\wedge dx_1 + \omega_3\,dx_1\wedge dx_2$）。让我们在局部坐标中检验李导数 $\mathcal{L}_{\mathbf{u}} u^\flat$：由 Cartan 公式，

$$\begin{aligned}
(\mathcal{L}_{\mathbf{u}} u^\flat)_j &= \big(d(\iota_{\mathbf{u}} u^\flat) + \iota_{\mathbf{u}}(d u^\flat)\big)_j = \partial_{x_j}\big(|\mathbf{u}|^2\big) + \sum_{i=1}^n u_i(\partial_{x_i} u_j - \partial_{x_j} u_i) \\
&= \sum_{i=1}^n u_i \partial_{x_i} u_j + \frac{1}{2}\partial_{x_j}\big(|\mathbf{u}|^2\big) = \Big(\big((\mathbf{u}\cdot\nabla)\mathbf{u}\big)^\flat + \frac{1}{2}d|\mathbf{u}|^2\Big)_j.
\end{aligned}$$

将此恒等式代入欧拉动量方程 $\partial_t u^\flat + ((\mathbf{u}\cdot\nabla)\mathbf{u})^\flat = -dp$，所有度量细节瞬间收纳进一个全微分项（拉格朗日密度函数 $p - \frac{1}{2}|\mathbf{u}|^2$），得到**无坐标微分 1-形式欧拉方程**：

$$(\partial_t + \mathcal{L}_{\mathbf{u}}) u^\flat = -d\left(p - \frac{1}{2}|\mathbf{u}|^2\right)! \tag{19.11}$$

现在，请欣赏外微分几何赋予流体力学的雷霆一击：

**定理 19.3（Kelvin 环量守恒定理与 Helmholtz–Cauchy 涡管冻结定律）**
设 $\mathbf{u} \in C^1([0,T]; C^2(\bar{\Omega}; \mathbb{R}^n))$ 为不可压缩欧拉方程 $(19.1)$ 的光滑解，$\eta_t \in \operatorname{SDiff}(\Omega)$ 为其生成的流体质点流映射（$\partial_t \eta_t = \mathbf{u}_t \circ \eta_t,\, \eta_0 = \mathrm{Id}$）。则：
1. **Kelvin 环量定理**：对流体内部任意随体运动的闭合物质回路 $\gamma_t = \eta_t(\gamma_0)$，速度沿回路的**环量（Circulation）**永恒守恒：
   $$\Gamma(\gamma_t) := \oint_{\gamma_t} \mathbf{u}(\cdot, t)\cdot d\mathbf{x} = \oint_{\gamma_t} u^\flat_t \equiv \oint_{\gamma_0} u^\flat_0 = \Gamma(\gamma_0), \qquad \forall t \in [0,T].$$
2. **涡量 2-形式随体冻结**：涡量 2-形式 $\varpi_t = d u^\flat_t$ 满足精确李输运方程与拉回不变性：
   $$(\partial_t + \mathcal{L}_{\mathbf{u}})\varpi_t = 0 \quad \Longleftrightarrow \quad \eta_t^* \varpi_t = \varpi_0. \tag{19.12}$$
3. **三维 Cauchy 拉格朗日涡量公式与 Helmholtz 涡管拉伸律**：当 $n = 3$ 时，任意时刻空间点 $x = \eta_t(a)$ 处的涡量向量由初始涡量经变形梯度矩阵 $D\eta_t(a)$ 精确线性推前给出：
   $$\boldsymbol{\omega}(\eta_t(a), t) = \big(D\eta_t(a)\big)\boldsymbol{\omega}_0(a). \tag{19.13}$$
   从而：（i）初始无旋的流体微团（$\boldsymbol{\omega}_0(a) = \mathbf{0}$）永远保持无旋；（ii）同一根涡线上的流体质点永远留在同一根涡线上（涡线与涡管像染了颜色的橡皮筋一样**冻结在流体中**随波逐流）；（iii）穿过同一根涡管任意横截面 $\Sigma_t$ 的涡通量 $\iint_{\Sigma_t} \boldsymbol{\omega}\cdot\boldsymbol{\nu}_\Sigma\,dS = \oint_{\partial\Sigma_t} \mathbf{u}\cdot d\mathbf{x} = \Gamma$ 在空间沿管长与时间演化中双双恒定——当不可压缩涡管被拉长 $\lambda$ 倍、横截面积缩小为 $\lambda^{-1}$ 倍时，管内平均涡量强度 $|\boldsymbol{\omega}|$ 必放大 $\lambda$ 倍！

**证明**：
利用流映射拉回与李导数的基本恒等式 $\frac{d}{dt}(\eta_t^* \alpha_t) = \eta_t^*\big((\partial_t + \mathcal{L}_{\mathbf{u}})\alpha_t\big)$（对任意时变微分形式 $\alpha_t$ 成立）：
1. **第一行证 Kelvin 定理**：由闭合曲线无边界 $\partial\gamma_0 = \varnothing$ 及广义 Stokes 定理（第 1 章 §1.2），结合 $(19.11)$：
   $$\frac{d}{dt}\oint_{\gamma_t} u^\flat_t = \frac{d}{dt}\oint_{\gamma_0} \eta_t^* u^\flat_t = \oint_{\gamma_0} \eta_t^*\big((\partial_t + \mathcal{L}_{\mathbf{u}})u^\flat_t\big) = -\oint_{\gamma_t} d\left(p - \frac{1}{2}|\mathbf{u}|^2\right) = 0!$$
2. **第二行证涡量 2-形式冻结**：对外微分 1-形式方程 $(19.11)$ 两边直接作用外微分 $d$。因外微分与时间导数及李导数可交换（$d\mathcal{L}_{\mathbf{u}} = d(d\iota_{\mathbf{u}} + \iota_{\mathbf{u}} d) = d\iota_{\mathbf{u}} d = \mathcal{L}_{\mathbf{u}} d$）且 $d^2 = 0$：
   $$(\partial_t + \mathcal{L}_{\mathbf{u}})\varpi_t = d\big((\partial_t + \mathcal{L}_{\mathbf{u}})u^\flat_t\big) = -d^2\left(p - \frac{1}{2}|\mathbf{u}|^2\right) = 0 \implies \frac{d}{dt}(\eta_t^* \varpi_t) = 0 \implies \eta_t^* \varpi_t = \varpi_0!$$
3. **第三行导出 Cauchy 公式 $(19.13)$**：在 $\mathbb{R}^3$ 中，3-形式体积元 $\mathrm{vol} = dx_1\wedge dx_2\wedge dx_3$ 在保体积流 $\eta_t \in \operatorname{SDiff}(\Omega)$ 下满足 $\eta_t^*\mathrm{vol} = (\det D\eta_t)\,\mathrm{vol} = \mathrm{vol}$，而涡量 2-形式满足内乘关系 $\varpi_t = \iota_{\boldsymbol{\omega}_t}\mathrm{vol}$。根据拉回与内乘的自然变换律 $\eta_t^*(\iota_{\boldsymbol{\omega}_t}\mathrm{vol}) = \iota_{(D\eta_t)^{-1}\boldsymbol{\omega}_t\circ\eta_t}(\eta_t^*\mathrm{vol}) = \iota_{(D\eta_t)^{-1}\boldsymbol{\omega}_t\circ\eta_t}\mathrm{vol}$。由 $(19.12)$ 知此 2-形式恒等于 $\varpi_0 = \iota_{\boldsymbol{\omega}_0}\mathrm{vol}$。因 $\mathrm{vol}$ 非退化，两边消去 $\mathrm{vol}$ 即得 $(D\eta_t(a))^{-1}\boldsymbol{\omega}(\eta_t(a), t) = \boldsymbol{\omega}_0(a)$，左乘 $D\eta_t(a)$ 即证出 $(19.13)$！$\blacksquare$

> **【几何与物理双重彩蛋：涡结拓扑螺度守恒与海陆风斜压破缺】**
> 1. **Moffatt 螺度（Helicity）与打结涡管的拓扑枷锁**：在三维无边界（或切向涡量 $\boldsymbol{\omega}\cdot\boldsymbol{\nu}|_{\partial\Omega}=0$）理想流体中，如果两根闭合涡管像锁链一样互相套连（Hopf Link），或者一根涡管自身打成三叶结（Trefoil Knot），既然涡线冻结在连续微分同胚 $\eta_t$ 下不能互相穿透断裂，这个拓扑纽结数就必定对应一个守恒积分！用 $(19.11)$ 与 $(19.12)$ 计算 3-形式 $u^\flat \wedge \varpi = (\mathbf{u}\cdot\boldsymbol{\omega})\,\mathrm{vol}$ 的随体导数：
>    $$(\partial_t + \mathcal{L}_{\mathbf{u}})(u^\flat \wedge \varpi) = -d\left(p - \frac{1}{2}|\mathbf{u}|^2\right)\wedge \varpi + 0 = -d\left[\left(p - \frac{1}{2}|\mathbf{u}|^2\right)\varpi\right] \quad (\text{因 } d\varpi = d^2 u^\flat = 0)!$$
>    在全空间积分立即得到**总螺度（Helicity）守恒律** $\mathcal{H}(t) := \int_{\mathbb{R}^3} \mathbf{u}\cdot\boldsymbol{\omega}\,dx = \text{const}$（Moffatt, 1969）！当两根环量为 $\Gamma_1, \Gamma_2$ 的细涡管互相缠绕高斯环绕数（Gauss Linking Number）$Lk \in \mathbb{Z}$ 次时，$\mathcal{H} = 2 Lk\,\Gamma_1\Gamma_2$——外微分的 $d^2 = 0$ 直接锁死了流体涡管的纽结拓扑！
> 2. **定理假设失效时的物理反例（斜压扭矩与夏日海风）**：为什么晴朗夏日午后海边原本静止无旋的空气会自发吹起凉爽的海风环流？因为陆地暴晒升温使空气密度变小，此时密度 $\rho(x,t)$ 不再均匀（非正压流体），动量方程右端变为 $-\frac{1}{\rho}\nabla p$！对其取外微分不再为零：$-d(\rho^{-1}dp) = \frac{1}{\rho^2}d\rho \wedge dp \neq 0$！当等密面与等压面斜交时，**斜压扭矩（Baroclinic Torque）** $\frac{1}{\rho^2}\nabla\rho \times \nabla p$ 打破了 Kelvin 定理，源源不断地无中生有创造出驱动海陆风与大洋环流的宏观涡量！

### 19.3.3 Biot–Savart 定律：从涡量场重构速度场的磁学对偶

既然涡量方程 $(19.10)$ 消去了压力 $p$，要使其成为关于 $\boldsymbol{\omega}$ 封闭的自洽演化系统，我们还必须回答逆问题：**已知当前时刻的涡量分布 $\boldsymbol{\omega}(\cdot, t)$，如何唯一还原出无散速度场 $\mathbf{u}(\cdot, t)$？**

这在数学上是第 1 章 §1.3 Hodge 分解的椭圆求逆问题，在物理上则与静磁学中“已知稳恒电流密度 $\mathbf{J}$ 求磁感应强度 $\mathbf{B}$（$\nabla\cdot\mathbf{B}=0,\, \nabla\times\mathbf{B}=\mu_0\mathbf{J}$）”逐字同构！

1. **二维平面流（流函数与对数核重构）**：设 $x = (x_1, x_2)^\top \in \mathbb{R}^2$，零散度条件 $\partial_{x_1} u_1 + \partial_{x_2} u_2 = 0$（在单连通域或无穷远衰减全平面上）保证存在标量**流函数（Stream Function）** $\psi(x,t)$，使得
   $$\mathbf{u}(x,t) = \nabla^\perp \psi(x,t) := \begin{pmatrix} -\partial_{x_2}\psi \\ \partial_{x_1}\psi \end{pmatrix}$$
   （注意此处取物理右手系标准约定：标量涡量 $\omega := \partial_{x_1} u_2 - \partial_{x_2} u_1 = \partial_{x_1}^2\psi + \partial_{x_2}^2\psi = \Delta\psi$，或若令 $\tilde{\psi} = -\psi$ 使 $\mathbf{u} = (\partial_{x_2}\tilde{\psi}, -\partial_{x_1}\tilde{\psi})^\top$ 则 $-\Delta\tilde{\psi} = \omega$；为与椭圆正算子 $-\Delta$ 对齐，本书统一令 $\psi := (-\Delta)^{-1}\omega$，此时 $\mathbf{u} = -\nabla^\perp\psi = (\partial_{x_2}\psi, -\partial_{x_1}\psi)^\top$，读者只需锁定旋转记号 $z^\perp := (-z_2, z_1)^\top$ 的方向：位于原点的正点涡 $\omega = \delta_0 > 0$ 激发逆时针旋转速度场！）。利用第 5 章 §5.3 二维拉普拉斯算子的基本解 $-\Delta\left(-\frac{1}{2\pi}\ln|x|\right) = \delta_0$，对 $\psi(x,t) = -\frac{1}{2\pi}\int_{\mathbb{R}^2} \ln|x-y|\,\omega(y,t)\,dy$ 作用 $(\partial_{x_2}, -\partial_{x_1})^\top$——让我们当场核验逆时针符号：若 $\psi(x) = -\frac{1}{2\pi}\ln|x|$，则 $\nabla\psi = -\frac{x}{2\pi|x|^2}$，要得到逆时针旋转场 $\frac{x^\perp}{2\pi|x|^2} = \frac{(-x_2, x_1)^\top}{2\pi|x|^2}$，恰好是 $-\nabla^\perp\psi = (\partial_{x_2}\psi, -\partial_{x_1}\psi)^\top$！由此得到符号毫厘不差的**二维 Biot–Savart 定律**：

   $$\mathbf{u}(x,t) = \frac{1}{2\pi}\int_{\mathbb{R}^2} \frac{(x - y)^\perp}{|x - y|^2}\,\omega(y,t)\,dy, \qquad z^\perp := (-z_2, z_1)^\top. \tag{19.14}$$

2. **三维空间流（向量势与平方反比核重构）**：在全空间 $\mathbb{R}^3$ 中（设 $\boldsymbol{\omega}$ 紧支或速降且满足无散相容条件 $\nabla\cdot\boldsymbol{\omega} = 0$），引入满足库仑规范 $\nabla\cdot\boldsymbol{\Psi} = 0$ 的**无散向量势** $\boldsymbol{\Psi}(x,t)$ 使得 $\mathbf{u} = \nabla \times \boldsymbol{\Psi}$。利用矢量恒等式 $\nabla \times (\nabla \times \boldsymbol{\Psi}) = \nabla(\nabla\cdot\boldsymbol{\Psi}) - \Delta\boldsymbol{\Psi} = -\Delta\boldsymbol{\Psi}$，速度旋度关系 $\nabla\times\mathbf{u} = \boldsymbol{\omega}$ 精确化为分量解耦的三维泊松方程 $-\Delta\boldsymbol{\Psi} = \boldsymbol{\omega}$！代入第 5 章 §5.3 三维牛顿势基本解 $\boldsymbol{\Psi}(x,t) = \frac{1}{4\pi}\int_{\mathbb{R}^3} \frac{\boldsymbol{\omega}(y,t)}{|x-y|}\,dy$，并对 $x$ 取旋度 $\nabla_x \times \left(\frac{\boldsymbol{\omega}(y)}{|x-y|}\right) = \nabla_x\left(\frac{1}{|x-y|}\right)\times\boldsymbol{\omega}(y) = -\frac{(x-y)\times\boldsymbol{\omega}(y)}{|x-y|^3}$，立得经典的**三维 Biot–Savart 定律**：

   $$\mathbf{u}(x,t) = -\frac{1}{4\pi}\int_{\mathbb{R}^3} \frac{(x - y) \times \boldsymbol{\omega}(y,t)}{|x - y|^3}\,dy = \frac{1}{4\pi}\int_{\mathbb{R}^3} \frac{\boldsymbol{\omega}(y,t) \times (x - y)}{|x - y|^3}\,dy. \tag{19.15}$$

借助右手螺旋定则读解 $(19.15)$，本节开篇的海豚气泡环与双涡环蛙跳之谜豁然开朗：将大拇指顺着环形涡管的涡量切线方向弯曲，四指穿过环心全部指向前方——涡环每一段弧线通过 Biot–Savart 核 $(19.15)$ 在对面弧线处激发的诱导速度都一致朝前，因此单个涡环无需外力就会匀速向前自推进（且环半径越小，距离 $|x-y|$ 越近，自推进速度越快，近似满足开尔文涡环速度公式 $U_{\mathrm{ring}} \approx \frac{\Gamma}{4\pi R}\big(\ln\frac{8R}{\varepsilon} - \frac{1}{4}\big)$）！当两个同向共轴涡环前后同行时，前环在后环处激发向内收缩的径向诱导速度，把后环“捏小”；后环在前环处激发向外扩张的径向诱导速度，把前环“撑大”。变小的后环自推进速度瞬间飙升，一举从变大变慢的前环中心洞穿而出，完美演绎出双涡环周期蛙跳奇观！

![图 19.4：Kelvin 环量守恒、Helmholtz 涡管冻结拉伸与三维双涡环交替穿透“蛙跳”（Leapfrogging）物理机制](./img/fig_19_4.png)

*图 19.4 Kelvin 环量守恒、Helmholtz 涡管拉伸与三维双涡环蛙跳机制。(a) 涡量 2-形式随流体冻结（$\eta_t^*\varpi_t = \varpi_0$），当不可压缩涡管被拉长 $\lambda$ 倍导致截面积缩减为 $\lambda^{-1}$ 倍时，环量守恒强迫涡量强度 $|\boldsymbol{\omega}|$ 成正比放大；(b) 两枚同向共轴涡环通过三维 Biot–Savart 互感交替实现后环缩径加速穿心、前环扩径减速让路的周期蛙跳运动。*

---

## 19.4 二维永恒光滑 vs 三维奇点悬案：Yudovich 定理、BKM 准则与 Hou–Luo 爆破突破

方程 $(19.10)$ 与 Biot–Savart 定律 $(19.14)$–$(19.15)$ 共同组成了一套高度非线性的闭环动力系统。然而，仅仅因为空间维数从 $n=2$ 增加到 $n=3$，这套方程的分析本性便劈裂成了光明与深渊两个截然相反的宇宙。

### 19.4.1 二维流体的永恒光滑天堂：Casimir 守恒族、点涡哈密顿蛙跳与 Yudovich 定理

设流体在三维空间中作纯二维平面运动：$\mathbf{u} = (u_1(x_1, x_2, t),\, u_2(x_1, x_2, t),\, 0)^\top$。此时旋度向量 $\boldsymbol{\omega} = \nabla \times \mathbf{u} = (0,\, 0,\, \omega(x_1, x_2, t))^\top$（其中标量涡量 $\omega = \partial_{x_1} u_2 - \partial_{x_2} u_1$）处处严格指向垂直于流动平面的 $x_3$ 轴，而平面速度场 $\mathbf{u}$ 对 $x_3$ 的偏导数恒等于零 $\partial_{x_3}\mathbf{u} \equiv \mathbf{0}$！将此代入三维涡量方程 $(19.10)$ 右端的涡拉伸项，奇迹降临了：

$$(\boldsymbol{\omega}\cdot\nabla)\mathbf{u} = \omega\,\partial_{x_3}\mathbf{u} \equiv \mathbf{0}!$$

**在二维不可压缩流体中，引发无穷放大的罪魁祸首——涡拉伸项恒等于零！** 二维欧拉方程彻底退化为标量涡量 $\omega(x,t)$ 沿无散速度场的**纯保面积输运方程**：

$$\begin{cases}
\partial_t \omega + \mathbf{u}\cdot\nabla\omega = 0, & (x,t) \in \mathbb{R}^2 \times (0, \infty), \\
\mathbf{u}(x,t) = \dfrac{1}{2\pi}\displaystyle\int_{\mathbb{R}^2} \frac{(x - y)^\perp}{|x - y|^2}\,\omega(y,t)\,dy, & \omega(x,0) = \omega_0(x).
\end{cases} \tag{19.16}$$

这意味着每个流体质点头顶的标量涡量数值终生不变：$\omega(\eta_t(a), t) = \omega_0(a)$！由于 $\det D\eta_t(a) \equiv 1$，不仅总动能守恒，而且对任意连续函数 $\Phi : \mathbb{R} \to \mathbb{R}$（满足 $\Phi(0)=0$），无穷多个 **Casimir 泛函** $\mathcal{C}_\Phi[\omega] := \int_{\mathbb{R}^2} \Phi(\omega(x,t))\,dx$（特别是**拟涡能 Enstrophy** $\frac{1}{2}\int \omega^2\,dx$ 以及从 $p=1$ 直至 $p=\infty$ 的**全部 $L^p$ 范数** $\|\omega(\cdot, t)\|_{L^p(\mathbb{R}^2)} \equiv \|\omega_0\|_{L^p(\mathbb{R}^2)}$）全部永恒守恒！涡量峰值 $\|\omega(t)\|_{L^\infty}$ 连一丝一毫都涨不上去！

在深入严格分析定理之前，先看 $(19.16)$ 一个美妙绝伦的奇异极限——**Kirchhoff–Onsager 点涡哈密顿系统**。设涡量高度集中在 $N$ 个离散点涡上：$\omega(x,t) = \sum_{j=1}^N \Gamma_j \delta\big(x - x^{(j)}(t)\big)$，其中 $\Gamma_j \in \mathbb{R}\setminus\{0\}$ 为第 $j$ 个点涡携带的恒定环量。剔除单个点涡对称旋转核在自身中心产生的零平均自作用项后，由 $(19.14)$ 知每个点涡被其余 $N-1$ 个点涡的叠加速度输运，其轨迹 $x^{(j)}(t) = (x_1^{(j)}(t), x_2^{(j)}(t))^\top \in \mathbb{R}^2$ 精确服从 **Kirchhoff 正则哈密顿方程组**（1876）：

$$\Gamma_j \frac{d x_1^{(j)}}{dt} = \frac{\partial H}{\partial x_2^{(j)}}, \qquad \Gamma_j \frac{d x_2^{(j)}}{dt} = -\frac{\partial H}{\partial x_1^{(j)}}, \qquad H(x^{(1)}, \dots, x^{(N)}) := -\frac{1}{4\pi}\sum_{1 \le j < k \le N} \Gamma_j \Gamma_k \ln\big|x^{(j)} - x^{(k)}\big|! \tag{19.17}$$

请细细品味 $(19.17)$ 的辛几何奇观（对比第 3 章 §3.3）：对于牛顿质点力学，$N$ 个平面粒子需要 $4N$ 维位置-动量相空间；而对于二维理想流体点涡，**物理平面 $(x_1, x_2)$ 本身就是共轭相空间**（横坐标 $x_1^{(j)}$ 与纵坐标 $\Gamma_j x_2^{(j)}$ 互为正则共轭坐标与动量，辛 2-形式即为加权面积元 $\omega_{\mathrm{symp}} = \sum_{j=1}^N \Gamma_j\,dx_1^{(j)} \wedge dx_2^{(j)}$）！由平面平移与旋转对称性（诺特定理），系统自动守恒相互作用哈密顿量 $H$、涡心线性冲量 $\mathbf{P} = \sum_{j=1}^N \Gamma_j x^{(j)}$ 与角冲量 $I = \sum_{j=1}^N \Gamma_j |x^{(j)}|^2$。由此立判：
- **同号双涡旋转**：两个同号点涡（$\Gamma_1, \Gamma_2 > 0$）被角冲量 $\Gamma_1|x^{(1)}|^2 + \Gamma_2|x^{(2)}|^2 = \text{const}$ 与对数能 $H = \text{const}$ 死死锁住间距 $|x^{(1)} - x^{(2)}| \equiv d_0$，永远绕共同涡心作匀速圆周公转；
- **异号涡偶极平移**：两个等强异号点涡（$\Gamma_1 = -\Gamma_2 = \Gamma$）互诱导同向平动速度 $V = \frac{\Gamma}{2\pi d_0}$，携手沿中垂线匀速直线飞驰；
- **四点涡二维蛙跳**：在二维截面中，一个三维轴对称涡环的上下横截面恰是一对异号点涡偶极！因此两对共轴异号点涡（$\Gamma_1 = \Gamma_2 = +\Gamma$ 在上半平面，$\Gamma_3 = \Gamma_4 = -\Gamma$ 对称置于下半平面）在 $N=4$ 可积哈密顿窗口内（当初始展向间距比 $\alpha = y_{\min}/y_{\max} > 3 - 2\sqrt{2} \approx 0.1716$ 时），精确重现了无耗散周期交替穿透的二维“蛙跳”辫子轨道！1949 年拉斯·昂萨格（Lars Onsager）更是利用有界域上点涡相空间总体积有限这一独特性质，预言高能量点涡气具有**负绝对温度统计平衡态**——同号小涡自发聚合成全流场尺度的巨型双极相干大涡，一语道破木星大红斑数百年不散的统计物理天机！

现在回到连续偏微分方程 $(19.16)$ 的严格适定性。如果初值 $\omega_0 \in C_c^\infty(\mathbb{R}^2)$ 光滑，利用 $\|\omega(t)\|_{L^\infty} = \|\omega_0\|_{L^\infty}$ 配合后文 §19.4.2 的对数梯度估计，很容易证明二维光滑解对一切 $t \in [0,\infty)$ 全局保持 $C^\infty$ 光滑（Höldlin 1928, Wolibner 1933）。然而，物理与大气海洋中最常见的却是边界锋利的**涡斑（Vortex Patch）**——例如在一块有界开区域 $D_0 \subset \mathbb{R}^2$ 内涡量恒为常数 $\omega_0 = \mathbf{1}_{D_0}$，区域外恒为零，即初值仅仅满足 $\omega_0 \in L^1(\mathbb{R}^2) \cap L^\infty(\mathbb{R}^2)$，跨边界 $\partial D_0$ 存在跳跃间断！

此时一场严峻的分析危机骤然浮现：根据第 13 章 §13.2（Schauder 与 Calderón–Zygmund 奇异积分理论），速度梯度 $\nabla\mathbf{u} = \nabla\nabla^\perp(-\Delta)^{-1}\omega$ 是二阶 Riesz 变换作用在 $\omega$ 上，**奇异积分算子在端点空间 $L^\infty$ 上无界**！也就是说，$\omega \in L^\infty$ **并不能推出** $\nabla\mathbf{u} \in L^\infty$——速度场 $\mathbf{u}(\cdot, t)$ **不再是 Lipschitz 连续的**！众所周知，常微分方程 $\dot{X}_t = \mathbf{u}(X_t, t)$ 一旦失去 Lipschitz 条件（如 $\dot{x} = \sqrt{|x|}$），经典 Picard–Lindelöf 唯一性定理彻底崩塌，不同流线可能在有限时间内相撞合并或一分为二！

1963 年，苏联数学家维克多·尤多维奇（V. I. Yudovich）完成了二维流体数学史上最漂亮的破局：他证明虽然有界涡量激发的速度场差一口气不到 Lipschitz，但它守住了仅带一个对数因子的 **Log-Lipschitz（准 Lipschitz）防线**，而这微弱的一线生机，恰恰落在 1898 年 Osgood 唯一性判据的收敛积分域内！

**引理 19.1（二维 Biot–Savart 对数 Lipschitz 估计与 Osgood 引理）**
1. **准 Lipschitz 速度界**：设 $\omega \in L^1(\mathbb{R}^2) \cap L^\infty(\mathbb{R}^2)$，由 $(19.14)$ 定义的速度场 $\mathbf{u}$ 有界连续（$\|\mathbf{u}\|_{L^\infty} \le C(\|\omega\|_{L^1} + \|\omega\|_{L^\infty})$），且存在绝对常数 $C > 0$，使得对一切 $x, y \in \mathbb{R}^2$ 成立
   $$|\mathbf{u}(x) - \mathbf{u}(y)| \le C\big(\|\omega\|_{L^1(\mathbb{R}^2)} + \|\omega\|_{L^\infty(\mathbb{R}^2)}\big)\,\phi(|x - y|), \qquad \phi(r) := \begin{cases} 0, & r = 0, \\ r(1 - \ln r), & 0 < r < e^{-1}, \\ r + e^{-1}, & r \ge e^{-1}. \end{cases} \tag{19.18}$$
2. **Osgood 微分不等式**：设非负连续函数 $\rho(t)$ 在 $[0,T]$ 上满足积分不等式 $\rho(t) \le \rho_0 + M\int_0^t \phi(\rho(s))\,ds$。若 $\rho_0 = 0$，则必有 $\rho(t) \equiv 0$；更精确地，当 $0 < \rho_0 \ll 1$ 且在 $\rho(t) < e^{-1}$ 的时间段内，成立**双指数挤压界**：
   $$\rho(t) \le e \cdot (\rho_0 / e)^{e^{-M t}}!$$

**【证明几何策略 / 标度直觉】**
为什么二维核 $K(z) = \frac{z^\perp}{2\pi|z|^2}$ 的差值 $|K(x-z) - K(y-z)|$ 积分只发散出一个 $|\ln|x-y||$？设两点间距 $\delta := |x - y| \ll 1$。将积分域 $\mathbb{R}^2$ 以 $x$ 为圆心像剥洋葱一样切成三层：
- **近场小球 $B_{2\delta}(x)$**：核奇性 $|x-z|^{-1}$ 在二维极坐标下乘面积微元 $r\,dr$ 恰好消去奇点！直接三角不等式给出 $\int_0^{2\delta} r^{-1}\cdot r\,dr = O(\delta)$；
- **远场外层 $|x-z| \ge 1$**：核导数 $|\nabla K(z)| \sim |z|^{-2} \le 1$，中值定理配合 $\|\omega\|_{L^1}$ 给出 $O(\delta)$；
- **中场过渡环带 $2\delta \le |x-z| < 1$**：在此环带内 $|x-z|$ 与 $|y-z|$ 同量级，核导数 $|\nabla K| \sim r^{-2}$ 乘中值位移 $\delta$ 再乘极坐标雅可比 $r\,dr$，恰好积出 $\delta \int_{2\delta}^1 \frac{dr}{r} = \delta \ln\frac{1}{2\delta}$！正是对数函数在零点附近的慢发散使得 $\int_0^{e^{-1}} \frac{dr}{r(1-\ln r)} = \left[-\ln(1-\ln r)\right]_0^{e^{-1}} = +\infty$ 发散——粒子想要走完冲向零距离的路程，需要耗费无穷长的时间！

**证明**：
不妨设 $\delta = |x - y| \in (0, (2e)^{-1})$（当 $\delta \ge (2e)^{-1}$ 时直接用 $2\|\mathbf{u}\|_{L^\infty}$ 控制即可，其中 $\|\mathbf{u}\|_{L^\infty} \le \frac{1}{2\pi}\|\omega\|_{L^\infty}\int_{|z|<1}|z|^{-1}dz + \frac{1}{2\pi}\|\omega\|_{L^1}\sup_{|z|\ge 1}|z|^{-1} \lesssim \|\omega\|_{L^\infty} + \|\omega\|_{L^1}$）。记 $K(z) = \frac{z^\perp}{2\pi|z|^2}$，易算 $|\nabla K(z)| \le \frac{C_0}{|z|^2}$。将 $\mathbf{u}(x) - \mathbf{u}(y) = \int_{\mathbb{R}^2} [K(x-z) - K(y-z)]\omega(z)\,dz$ 拆成三块区域 $I_1 + I_2 + I_3$：
1. 在 $D_1 = \{z : |x-z| < 2\delta\}$ 上（注意到 $|y-z| \le |y-x| + |x-z| < 3\delta$）：
   $$|I_1| \le \|\omega\|_{L^\infty}\left(\int_{|x-z|<2\delta} \frac{dz}{2\pi|x-z|} + \int_{|y-z|<3\delta} \frac{dz}{2\pi|y-z|}\right) = \|\omega\|_{L^\infty}(2\delta + 3\delta) = 5\delta\|\omega\|_{L^\infty}.$$
2. 在 $D_2 = \{z : 2\delta \le |x-z| < 1\}$ 上，连接 $x-z$ 与 $y-z$ 的线段上任一点 $\xi$ 满足 $|\xi| \ge |x-z| - \delta \ge \frac{1}{2}|x-z|$，由微分中值定理 $|K(x-z) - K(y-z)| \le \delta \sup_\xi |\nabla K(\xi)| \le \frac{4C_0 \delta}{|x-z|^2}$，故
   $$|I_2| \le 4C_0 \delta \|\omega\|_{L^\infty} \int_{2\delta \le |x-z| < 1} \frac{dz}{|x-z|^2} = 8\pi C_0 \|\omega\|_{L^\infty}\,\delta\ln\frac{1}{2\delta} \lesssim \|\omega\|_{L^\infty}\,\delta(1 - \ln\delta).$$
3. 在 $D_3 = \{z : |x-z| \ge 1\}$ 上，线段任一点 $|\xi| \ge 1 - \delta > \frac{1}{2}$，故 $|K(x-z) - K(y-z)| \le 4C_0 \delta$，直接提出得 $|I_3| \le 4C_0 \delta \|\omega\|_{L^1}$。
三式相加即证出 $(19.18)$！

再证 Osgood 引理：设 $Y(t) := \rho_0 + M\int_0^t \phi(\rho(s))\,ds$。因 $\phi$ 单调递增且 $\rho(t) \le Y(t)$，当 $Y(t) < e^{-1}$ 时有 $\dot{Y}(t) = M\phi(\rho(t)) \le M Y(t)(1 - \ln Y(t))$。对正值函数作对数变量代换 $Z(t) := 1 - \ln Y(t) > 2$，求导惊奇地化为**纯线性常微分不等式**：

$$\frac{dZ}{dt} = -\frac{\dot{Y}}{Y} \ge -M Z(t) \implies Z(t) \ge Z(0) e^{-Mt} \implies 1 - \ln\rho(t) \ge (1 - \ln\rho_0)e^{-Mt},$$

两边取负指数即得 $\rho(t) \le e \cdot (\rho_0 / e)^{e^{-Mt}}$；令 $\rho_0 \downarrow 0$，因对固定 $t$ 指数 $e^{-Mt} > 0$，立即推出 $\rho(t) \equiv 0$！$\blacksquare$

握有引理 19.1，我们便可一锤定音建立二维理想流体最经典的全局存在唯一性里程碑（先给出涡量输运弱解定义：称 $\omega \in L^\infty([0,\infty); L^1 \cap L^\infty(\mathbb{R}^2))$ 为 $(19.16)$ 的弱解，若对一切检验函数 $\varphi \in C_c^\infty(\mathbb{R}^2 \times [0,\infty))$ 成立 $\int_0^\infty \int_{\mathbb{R}^2} \omega(\partial_t\varphi + \mathbf{u}\cdot\nabla\varphi)\,dx\,dt + \int_{\mathbb{R}^2} \omega_0(x)\varphi(x,0)\,dx = 0$，其中 $\mathbf{u}$ 由 $(19.14)$ 给出）。

**定理 19.4（Yudovich 二维有界涡量全局存在唯一性定理，1963）**
对任意满足 $\omega_0 \in L^1(\mathbb{R}^2) \cap L^\infty(\mathbb{R}^2)$ 的初值，二维不可压缩欧拉方程 $(19.16)$ 在全时间 $[0, \infty)$ 上存在**唯一**的弱解 $\omega \in L^\infty([0,\infty); L^1(\mathbb{R}^2) \cap L^\infty(\mathbb{R}^2))$。并且，速度场 $\mathbf{u}(\cdot, t)$ 生成唯一全局连续保面积流映射 $\eta_t : \mathbb{R}^2 \to \mathbb{R}^2$，在每一时刻 $t > 0$ 具有时间指数衰减的 Hölder 正则性 $\eta_t, \eta_t^{-1} \in C^{0, \gamma(t)}_{\mathrm{loc}}(\mathbb{R}^2)$（其中 $\gamma(t) = e^{-Ct}$）：

$$C_1(t)\,|x - y|^{e^{Ct}} \le |\eta_t(x) - \eta_t(y)| \le C_2(t)\,|x - y|^{e^{-Ct}} \qquad (|x - y| \ll 1), \tag{19.19}$$

弱解精确表示为初始涡量的拉格朗日重排 $\omega(x,t) = \omega_0(\eta_t^{-1}(x))$！

**证明骨架与核心闭合步骤**：
1. **存在性与时间衰减 Hölder 流映射**：用第 10 章 §10.1 的磨光核光滑化初值 $\omega_0^\varepsilon = \rho_\varepsilon * \omega_0 \in C^\infty \cap L^1 \cap L^\infty$，对应光滑解 $\omega^\varepsilon(x,t) = \omega_0^\varepsilon((\eta_t^\varepsilon)^{-1}(x))$ 一致保持 $\|\omega^\varepsilon(t)\|_{L^1} \le \|\omega_0\|_{L^1}$ 与 $\|\omega^\varepsilon(t)\|_{L^\infty} \le \|\omega_0\|_{L^\infty}$。因此由引理 19.1，近似速度族 $\mathbf{u}^\varepsilon$ 关于 $\varepsilon > 0$ 和 $t \ge 0$ **一致满足** Log-Lipschitz 界 $(19.18)$（常数 $M = C(\|\omega_0\|_{L^1} + \|\omega_0\|_{L^\infty})$ 独立于 $\varepsilon$！）。对两条积分轨迹之差 $\rho^\varepsilon(t) = |\eta_t^\varepsilon(x) - \eta_t^\varepsilon(y)|$ 正向与逆向应用引理 19.1(2)，立即得到独立于 $\varepsilon$ 的一致双边 Hölder 连续界 $(19.19)$！由 Arzelà–Ascoli 紧性定理抽出一致收敛极限流 $\eta_t$，令 $\omega(x,t) = \omega_0(\eta_t^{-1}(x))$ 即得全局重排弱解。
2. **唯一性的 Wasserstein / 能量精巧闭环**：设 $\omega^{(1)}, \omega^{(2)}$ 为同一初值的两个有界弱解（为简洁起见设 $\omega_0$ 紧支，故能量差 $\mathbf{w} := \mathbf{u}^{(1)} - \mathbf{u}^{(2)} \in L^2(\mathbb{R}^2)$——因总环量 $\int \omega^{(1)} = \int \omega_0 = \int \omega^{(2)}$ 严格相等，Biot–Savart 核 $(19.14)$ 在无穷远处 $O(|x|^{-1})$ 主项精确相消，余项为 $O(|x|^{-2}) \in L^2(\mathbb{R}^2)$！）。作速度差能量估计：由 $\partial_t\mathbf{w} + (\mathbf{u}^{(1)}\cdot\nabla)\mathbf{w} + (\mathbf{w}\cdot\nabla)\mathbf{u}^{(2)} = -\nabla(p^{(1)} - p^{(2)})$ 与 $\mathbf{w}$ 作 $L^2$ 内积，因 $\nabla\mathbf{u}^{(2)}$ 不是 $L^\infty$，不能直接提 $\|\nabla\mathbf{u}^{(2)}\|_{L^\infty}$！Yudovich 的神来之笔是改用 Calderón–Zygmund $L^p$ 线性增长常数估计：在所有有限指数 $2 \le p < \infty$ 上，奇异积分常数精确按 $p$ 的一次幂增长 $\|\nabla\mathbf{u}^{(2)}\|_{L^p(\mathbb{R}^2)} \le C_0 p\,\|\omega^{(2)}\|_{L^1 \cap L^\infty} =: M_0 p$！利用 Hölder 不等式与有界速度界 $\|\mathbf{w}\|_{L^\infty} \le K$ 插值：
   $$\frac{1}{2}\frac{d}{dt}\|\mathbf{w}\|_{L^2}^2 = -\int_{\mathbb{R}^2} (\mathbf{w}\cdot\nabla)\mathbf{u}^{(2)}\cdot\mathbf{w}\,dx \le \|\nabla\mathbf{u}^{(2)}\|_{L^p} \|\mathbf{w}\|_{L^{\frac{2p}{p-1}}}^2 \le (M_0 p)\left(K^{\frac{2}{p}} \|\mathbf{w}\|_{L^2}^{2 - \frac{2}{p}}\right).$$
   记 $E(t) := \|\mathbf{w}(t)\|_{L^2}^2$。当 $E(t)$ 很小时，在每一时刻动态挑选最优可积指数 $p = -\ln(E(t)/K^2) \ge 2$，使得 $K^{2/p} E^{-1/p} = e$，上式瞬间化为 Osgood 微分不等式 $\dot{E}(t) \le 2 e M_0 E(t)\ln\frac{K^2}{E(t)}$！由 $E(0) = 0$ 及引理 19.1(2)，立即推出 $E(t) \equiv 0 \implies \mathbf{u}^{(1)} \equiv \mathbf{u}^{(2)}$！$\blacksquare$

值得补充两颗璀璨的现代后续明珠：（1）若初始涡斑边界 $\partial D_0 \in C^{1,\gamma}$（$0 < \gamma < 1$）是光滑曲线，随时间推移涡斑会不会长出尖角（Cusp）？1993 年 Chemin（及 Bertozzi–Constantin 几何短证）打破长达数十年的数值猜想，严格证明涡斑边界对一切 $t > 0$ **永远保持 $C^{1,\gamma}$ 光滑**！（2）公式 $(19.19)$ 中的双指数界究竟是证明技术的妥协，还是二维欧拉流真实的极限粗暴度？2014 年 Kiselev 与 Šverák 在单位圆盘 $D \subset \mathbb{R}^2$ 上构造出四象限奇对称光滑初值，利用边界双曲驻点挤压严格证明涡量梯度按**精确双指数速率**增长：$\|\nabla\omega(t)\|_{L^\infty(D)} \ge c_1 \exp(c_2 \exp(c_3 t))$——彻底证实 Yudovich 与经典双指数上界在自然界中**绝对不可改进（Sharp）**！

![图 19.5：二维有界涡斑对数 Lipschitz 速度场的自旋钝化机制与双指数 Osgood 分离几何](./img/fig_19_5.png)

*图 19.5 Yudovich 二维有界涡斑全局唯一性机制与 Kiselev–Šverák 双指数边界挤压。(a) 跨涡斑边界 $\partial D_0$ 涡量跳变诱导对数环带积分 $\delta\ln(1/\delta)$，给出准 Lipschitz 速度模；(b) Osgood 引理保证流线间距虽可按双指数 $|x-y|^{\exp(Ct)}$ 剧烈压缩但有限时间内绝不相撞；(c) 单位圆盘四象限反号对称涡团在固壁驻点处维持恒定双曲挤压，实现双指数梯度增长下界。*

### 19.4.2 三维涡拉伸炼狱：局部 $H^s$ 适定性、Beale–Kato–Majda 准则与自相似奇点突破

一旦踏入真实的三维空间 $n = 3$，涡拉伸项 $(\boldsymbol{\omega}\cdot\nabla)\mathbf{u} = S\boldsymbol{\omega}$ 全面苏醒，二维天堂里的无穷多个 $L^p$ 涡量守恒律在一瞬间全军覆没——除总动能 $\frac{1}{2}\|\mathbf{u}\|_{L^2}^2$ 与总螺度 $\int \mathbf{u}\cdot\boldsymbol{\omega}\,dx$（注意螺度并非正定范数！）之外，我们手里再也没有任何现成的全局高阶先验界！

让我们先看局部光滑解为什么能存活一小段时间。设初值 $\mathbf{u}_0 \in H^s(\mathbb{R}^3; \mathbb{R}^3)$（$\nabla\cdot\mathbf{u}_0 = 0$，整数或实指标 $s > \frac{3}{2} + 1 = \frac{5}{2}$）。对投影欧拉方程 $(19.5)$ 两边作用高阶导数 $\partial^\alpha$（$|\alpha| \le s$）并与 $\partial^\alpha\mathbf{u}$ 作 $L^2(\mathbb{R}^3)$ 内积。表面上看，$(\mathbf{u}\cdot\nabla)\partial^\alpha\mathbf{u}$ 含有 $s+1$ 阶导数，似乎出现了“导数损失”危机；但由于 $\nabla\cdot\mathbf{u} = 0$，最高阶项恰好凑成全散度并在积分下**严格自相抵消**：

$$\int_{\mathbb{R}^3} \big((\mathbf{u}\cdot\nabla)\partial^\alpha\mathbf{u}\big)\cdot\partial^\alpha\mathbf{u}\,dx = \frac{1}{2}\int_{\mathbb{R}^3} \mathbf{u}\cdot\nabla|\partial^\alpha\mathbf{u}|^2\,dx = -\frac{1}{2}\int_{\mathbb{R}^3} (\nabla\cdot\mathbf{u})|\partial^\alpha\mathbf{u}|^2\,dx = 0!$$

于是真正留下来的只有低一阶的 **Kato–Ponce 交换子** $[\partial^\alpha, \mathbf{u}\cdot\nabla]\mathbf{u} := \partial^\alpha\big((\mathbf{u}\cdot\nabla)\mathbf{u}\big) - (\mathbf{u}\cdot\nabla)\partial^\alpha\mathbf{u}$。在莱布尼茨展开中，每一项至多包含某一个因子的一阶导数与另一个因子的 $s$ 阶导数之积，应用 Gagliardo–Nirenberg 插值不等式（第 11 章 §11.2）对 $|\alpha| \le s$ 求和，立得**先验能量交换子估计**：

$$\frac{1}{2}\frac{d}{dt}\|\mathbf{u}(\cdot, t)\|_{H^s(\mathbb{R}^3)}^2 \le C_s \|\nabla\mathbf{u}(\cdot, t)\|_{L^\infty(\mathbb{R}^3)}\,\|\mathbf{u}(\cdot, t)\|_{H^s(\mathbb{R}^3)}^2. \tag{19.20}$$

现在查验第 11 章 §11.2 的 Sobolev–Morrey 嵌入罗盘：在三维空间 $n=3$ 中，何时 $H^s(\mathbb{R}^3) \hookrightarrow W^{1,\infty}(\mathbb{R}^3)$？精确条件是 $s - 1 > \frac{3}{2} \iff s > \frac{5}{2}$！利用 $\|\nabla\mathbf{u}\|_{L^\infty} \le C_{\mathrm{Sob}}\|\mathbf{u}\|_{H^s}$ 代入 $(19.20)$，便闭合出第 2 章 §2.4 熟悉的 Riccati 型微分不等式：

$$\frac{d}{dt}\|\mathbf{u}(t)\|_{H^s} \le C_s' \|\mathbf{u}(t)\|_{H^s}^2 \implies \|\mathbf{u}(t)\|_{H^s} \le \frac{\|\mathbf{u}_0\|_{H^s}}{1 - C_s'\|\mathbf{u}_0\|_{H^s} t}.$$

配合磨光紧性或粒子轨迹不动点迭代，这保证了三维欧拉方程在 $H^s(\mathbb{R}^3)$（$s > 5/2$，或 Hölder 空间 $C^{1,\gamma}(\mathbb{R}^3)$，$\gamma \in (0,1)$）中具有**局部时间存在唯一性**，最小存活寿命下界为 $T_0 \gtrsim \|\mathbf{u}_0\|_{H^s}^{-1}$（相反，若刚好踩在临界边界 $C^1(\mathbb{R}^3)$ 或 $H^{5/2}(\mathbb{R}^3)$ 上，Bourgain 与李东于 2015 年利用高频剪切涡包摄动震撼证明欧拉方程**强不适定**——初值在 $C^1$ 中而解在任意极短瞬间 $t > 0$ 即跳出 $C^1$！）。

然而，Riccati 分母 $1 - C_s'\|\mathbf{u}_0\|_{H^s} t$ 在有限时刻 $T_*$ 归零，究竟只是粗糙 Sobolev 嵌入放缩带来的“狼来了”虚惊，还是真实流场真的发生了灾难性奇点爆破？假如你在超级计算机上监测三维欧拉流，难道要同时监控全部无穷阶 $H^s$ 导数才能确认爆破吗？1984 年，J. T. Beale、加藤敏夫（T. Kato）与 A. Majda 给出了一个干净利落到极致的回答：**一切高阶导数的命运，百分之百系于涡量峰值 $\|\boldsymbol{\omega}(t)\|_{L^\infty}$ 一个物理量的一维时间积分之上**！

**定理 19.5（Beale–Kato–Majda 涡量爆破充要准则，1984）**
设 $s > \frac{5}{2}$，$\mathbf{u} \in C([0, T_*); H^s(\mathbb{R}^3; \mathbb{R}^3))$ 为三维全空间不可压缩欧拉方程 $(19.1)$ 在极大存在区间 $[0, T_*)$（$T_* < \infty$）上的光滑解。则解在有限时刻 $t = T_*$ 发生 $H^s$ 范数爆破（即 $\limsup_{t \uparrow T_*} \|\mathbf{u}(\cdot, t)\|_{H^s(\mathbb{R}^3)} = +\infty$），**当且仅当**涡量的空间最大模在 $[0, T_*)$ 上不可积：

$$\int_0^{T_*} \|\boldsymbol{\omega}(\cdot, t)\|_{L^\infty(\mathbb{R}^3)}\,dt = +\infty! \tag{19.21}$$

换言之，只要在 $[0, T_*)$ 上满足 $\int_0^{T_*} \|\boldsymbol{\omega}(\cdot, t)\|_{L^\infty}\,dt = M < +\infty$，光滑解 $\mathbf{u}$ 就必然可以跨越 $t = T_*$ 光滑延拓到更长的时间区间 $[0, T_* + \delta]$ 上，绝无奇点发生！

**【证明几何策略 / Littlewood–Paley 频率壳层平衡】**
粗看之下，从 $(19.20)$ 到 $(19.21)$ 横亘着一道不可逾越的鸿沟：控制 $(19.20)$ 需要的是完整速度梯度 $\|\nabla\mathbf{u}\|_{L^\infty}$，而 $\nabla\mathbf{u}$ 由 $\boldsymbol{\omega}$ 经零阶 Calderón–Zygmund 奇异积分算子 $\nabla\times(-\Delta)^{-1}\nabla$ 给出——我们在 §19.4.1 刚刚强调过，**奇异积分在 $L^\infty$ 上无界**，单凭 $\|\boldsymbol{\omega}\|_{L^\infty}$ 根本控不住 $\|\nabla\mathbf{u}\|_{L^\infty}$！

Beale、Kato 与 Majda 的破局之剑，正是本书第 10 章 §10.4 锻造的 **Littlewood–Paley 二进频率显微镜**！为什么奇异积分在 $L^\infty$ 上会发散？因为将频率空间切成同心二进圆环 $2^{j-1} \le |\xi| \le 2^{j+1}$ 时，在**每一个单独的二进频带 $\Delta_j$ 上**，奇异积分算子是光滑卷积核，它在 $L^\infty \to L^\infty$ 上**完全有界且算子范数与 $j$ 无关（恒为 $O(1)$）**！所谓端点对数发散，只不过是因为 $N$ 个频带简单相加会累积出 $N \cdot \|\boldsymbol{\omega}\|_{L^\infty}$！至于超越截断波数 $j > N$ 的极高频尾巴，我们手里明明握着待估的高阶范数 $\|\mathbf{u}\|_{H^s}$（$s > 5/2$），它在高频处提供指数级衰减因子 $2^{-(s - 5/2)N}\|\mathbf{u}\|_{H^s}$！令截断层数 $N$ 恰取对数量级 $N \sim \ln(e + \|\mathbf{u}\|_{H^s})$，高频尾巴瞬间被压成常数 $1$，而中频累积只付出一个极其温和的对数代价 $\ln(e + \|\mathbf{u}\|_{H^s})$——这把原本会有限时间爆炸的二次型 $\dot{Y} \le Y^2$ 硬生生降服成了双指数有界的线性对数增长 $\dot{Y} \le \|\boldsymbol{\omega}\|_{L^\infty} Y \ln Y$！

**证明**：
1. **必要性（爆破必伴随涡量积分发散）**：实际上我们甚至可以直接从涡量方程 $(19.10)$ 看出：若 $\int_0^{T_*} \|\nabla\mathbf{u}(t)\|_{L^\infty}\,dt < \infty$，由 $(19.20)$ 与 Grönwall 不等式立知 $\|\mathbf{u}(t)\|_{H^s}$ 在 $[0, T_*)$ 一致有界，与 $T_*$ 为极大存在时刻矛盾；而若要证 $(19.21)$ 的逆否命题（即 $\int_0^{T_*} \|\boldsymbol{\omega}(t)\|_{L^\infty}\,dt < \infty \implies \sup_{t \in [0,T_*)} \|\mathbf{u}(t)\|_{H^s} < \infty$），只需建立如下著名的 **Beale–Kato–Majda 对数 Sobolev 不等式**：

   $$\|\nabla\mathbf{u}\|_{L^\infty(\mathbb{R}^3)} \le C_s\Big(1 + \|\mathbf{u}\|_{L^2(\mathbb{R}^3)} + \|\boldsymbol{\omega}\|_{L^\infty(\mathbb{R}^3)}\ln\big(e + \|\mathbf{u}\|_{H^s(\mathbb{R}^3)}\big)\Big). \tag{19.22}$$

2. **三段频率切片证明 $(19.22)$**：采用第 10 章 §10.4 的非齐次 Littlewood–Paley 分解 $f = \Delta_{-1}f + \sum_{j=0}^\infty \Delta_j f$，其中 $\widehat{\Delta_{-1}f}$ 支集在 $\{|\xi| \le 1\}$，$\widehat{\Delta_j f}$（$j \ge 0$）支集在二进环壳 $\{2^{j-1} \le |\xi| \le 2^{j+1}\}$。待定正整数截断阈值 $N \ge 1$，将 $\nabla\mathbf{u}$ 拆分为低频、中频、高频三部分：
   $$\nabla\mathbf{u} = \Delta_{-1}\nabla\mathbf{u} + \sum_{j=0}^N \Delta_j\nabla\mathbf{u} + \sum_{j=N+1}^\infty \Delta_j\nabla\mathbf{u}.$$
   - **低频块（$j = -1$）**：由第 10 章 §10.4 的 Bernstein 不等式（低频限带函数求导与升可积指标完全免费），$\|\Delta_{-1}\nabla\mathbf{u}\|_{L^\infty(\mathbb{R}^3)} \le C \|\Delta_{-1}\mathbf{u}\|_{L^2(\mathbb{R}^3)} \le C \|\mathbf{u}\|_{L^2(\mathbb{R}^3)}$。
   - **中频壳层（$0 \le j \le N$）**：在不含零频的环壳 $|\xi| \asymp 2^j$ 上，由 Biot–Savart 关系 $\hat{\mathbf{u}}(\xi) = \frac{i\xi \times \hat{\boldsymbol{\omega}}(\xi)}{|\xi|^2}$ 知，$\widehat{\Delta_j\nabla\mathbf{u}}(\xi) = m(\xi)\widehat{\Delta_j\boldsymbol{\omega}}(\xi)$，其中零次齐次矩阵乘子 $m(\xi)$ 在环壳 $\{1/2 \le |\xi| \le 2\}$ 上光滑。由尺度缩放不变性，$\Delta_j\nabla\mathbf{u} = K_j * \boldsymbol{\omega}$ 的卷积核满足 $\|K_j\|_{L^1(\mathbb{R}^3)} = \|K_0\|_{L^1(\mathbb{R}^3)} = C_0 < \infty$（严格独立于 $j$！）。故 Young 卷积不等式给出 $\|\Delta_j\nabla\mathbf{u}\|_{L^\infty} \le C_0 \|\boldsymbol{\omega}\|_{L^\infty}$，对 $j = 0, \dots, N$ 求和得
     $$\left\|\sum_{j=0}^N \Delta_j\nabla\mathbf{u}\right\|_{L^\infty(\mathbb{R}^3)} \le C_0(N + 1)\|\boldsymbol{\omega}\|_{L^\infty(\mathbb{R}^3)}.$$
   - **紫外高频尾（$j > N$）**：在三维空间对 $\Delta_j\nabla\mathbf{u}$ 应用 Bernstein 不等式（$L^2 \to L^\infty$ 付体积标度因子 $2^{\frac{3}{2}j}$，一阶导数 $\nabla$ 付频率因子 $2^j$）：
     $$\|\Delta_j\nabla\mathbf{u}\|_{L^\infty} \le C 2^{\frac{5}{2}j}\|\Delta_j\mathbf{u}\|_{L^2} = C 2^{-\left(s - \frac{5}{2}\right)j}\big(2^{js}\|\Delta_j\mathbf{u}\|_{L^2}\big) \le C 2^{-\left(s - \frac{5}{2}\right)j}\|\mathbf{u}\|_{H^s}.$$
     因 $s > \frac{5}{2}$，等比级数指数收敛：$\sum_{j=N+1}^\infty \|\Delta_j\nabla\mathbf{u}\|_{L^\infty} \le C_s' 2^{-\left(s - \frac{5}{2}\right)N}\|\mathbf{u}\|_{H^s}$！

   现在选取最优频率平衡点 $N := \left\lceil \frac{\ln(e + \|\mathbf{u}\|_{H^s})}{(s - 5/2)\ln 2} \right\rceil \ge 1$，使得 $2^{-(s-5/2)N}\|\mathbf{u}\|_{H^s} \le 1$，三项合并立得对数不等式 $(19.22)$！

3. **双指数能量闭合**：利用动能守恒 $\|\mathbf{u}(t)\|_{L^2} \equiv \|\mathbf{u}_0\|_{L^2}$，将 $(19.22)$ 代回高阶能量估计 $(19.20)$，记 $Y(t) := e + \|\mathbf{u}(t)\|_{H^s}^2$，则有
   $$\frac{d}{dt} Y(t) \le C\big(1 + \|\boldsymbol{\omega}(t)\|_{L^\infty}\ln Y(t)\big) Y(t) \implies \frac{d}{dt}\ln Y(t) \le C + C\|\boldsymbol{\omega}(t)\|_{L^\infty}\ln Y(t).$$
   对 $\ln Y(t)$ 应用标准线性 Grönwall 不等式，只要 $\int_0^{T_*} \|\boldsymbol{\omega}(t)\|_{L^\infty}\,dt = M < \infty$，立即证得全区间一致双指数上界：
   $$\|\mathbf{u}(t)\|_{H^s(\mathbb{R}^3)}^2 \le \big(e + \|\mathbf{u}_0\|_{H^s}^2\big)^{\exp(CM)} \exp\big(CT_* e^{CM}\big) < +\infty, \qquad \forall t \in [0, T_*).$$
   在靠近 $T_*$ 的时刻 $t_1$ 以一致有界范数重新启动局部存在唯一性定理（步长 $\delta > 0$ 一致远离零），解立即平滑跨越 $T_*$！反之，若在 $T_*$ 真正爆破，因 $\|\boldsymbol{\omega}\|_{L^\infty} \le \|\nabla\mathbf{u}\|_{L^\infty} \lesssim \|\mathbf{u}\|_{H^s}$，上式逆否立推 $\int_0^{T_*} \|\boldsymbol{\omega}(t)\|_{L^\infty}\,dt = +\infty$。$\blacksquare$

定理 19.5 指明了通往奇点的唯一关口：将三维涡量方程 $(19.10)$ 与 $\boldsymbol{\omega}$ 点乘除以 $|\boldsymbol{\omega}|$，得到涡量模长沿流线的精确增长率方程：

$$\frac{D}{Dt}|\boldsymbol{\omega}| = (\partial_t + \mathbf{u}\cdot\nabla)|\boldsymbol{\omega}| = \alpha(x,t)\,|\boldsymbol{\omega}|, \qquad \alpha(x,t) := (S\boldsymbol{\xi})\cdot\boldsymbol{\xi}, \quad \boldsymbol{\xi} := \frac{\boldsymbol{\omega}}{|\boldsymbol{\omega}|} \in S^2.$$

由于无散场对称应变矩阵 $S$ 的三个实特征值满足 $\lambda_1 + \lambda_2 + \lambda_3 = \operatorname{tr} S = \nabla\cdot\mathbf{u} = 0$，必有最大拉伸特征值 $\lambda_1 \ge 0$ 与最小压缩特征值 $\lambda_3 \le 0$。只有当涡线单位方向场 $\boldsymbol{\xi}$ 在高涡量核心区持续对齐应变矩阵的第一拉伸主轴 $\mathbf{e}_1$，使拉伸率 $\alpha \sim |\boldsymbol{\omega}|$ 形成二次自催化反馈 $\frac{D}{Dt}|\boldsymbol{\omega}| \sim |\boldsymbol{\omega}|^2$ 时，有限时间奇点才可能诞生！1996 年 Constantin、Fefferman 与 Majda 进一步从三维 Biot–Savart 核导出应变张量的奇异积分精细结构，证明了著名的**几何非线性耗竭定理（Geometric Depletion of Nonlinearity）**：如果在高涡量区域内，涡线方向场 $\boldsymbol{\xi}(x,t)$ 保持空间 Lipschitz 光滑（即相邻涡管平行排列而不发生剧烈扭折聚焦），哪怕涡量再大，Biot–Savart 核中的偶极抵消也会自动令拉伸因子 $\alpha$ 退化消去，绝不可能发生有限时间爆破！

![图 19.6：三维涡拉伸主轴对齐机制与 Beale–Kato–Majda（BKM）准则的频率二进壳层平衡图解](./img/fig_19_6.png)

*图 19.6 三维涡拉伸主轴对齐与 Beale–Kato–Majda 准则的频率壳层平衡机制。(a) 零迹应变场将流体球拉成细长椭球并放大对齐主轴 $\mathbf{e}_1$ 的涡量，唯当涡向场 $\boldsymbol{\xi}$ 空间剧烈扭折时方可突破几何耗竭屏障；(b) Littlewood–Paley 分解将奇异积分在 $L^\infty$ 上的发散隔离为 $N_*$ 个等高二进壳层平台，通过选取对数截断 $N_* \sim \ln(e + \|\mathbf{u}\|_{H^s})$ 压平紫外高频尾，导出 BKM 对数 Sobolev 不等式。*

那么，在真实的三维欧拉方程中，究竟存不存在能够冲破几何耗竭屏障、真正演化出有限时间爆破奇点的解？这一悬置了两个半世纪的世纪难题，终于在过去十年迎来了两座里程碑式的历史性突破！

考察欧拉方程的自然标度变换群（第 1 章 §1.5）：与粘性锁死抛物标度的第 20 章 Navier–Stokes 方程不同，无粘欧拉方程对任意两个独立正参数 $\lambda, \tau > 0$ 都在双参数缩放 $\mathbf{u}_{\lambda,\tau}(x,t) = \frac{\lambda}{\tau}\mathbf{u}\big(\frac{x}{\lambda}, \frac{t}{\tau}\big)$ 下严格不变！因此，若流场在时空点 $(x_*, T_*)$ 附近发生渐近**自相似坍缩爆破（Self-Similar Blow-up）**，其空间聚焦幂指数 $c_l > 0$ 可由非线性特征值问题内禀选定，而速度与涡量剖面呈如下普适自相似律：

$$\mathbf{u}(x,t) = \frac{1}{(T_* - t)^{1 - c_l}}\mathbf{U}\!\left(\frac{x - x_*}{(T_* - t)^{c_l}}\right), \qquad \boldsymbol{\omega}(x,t) = \frac{1}{T_* - t}\boldsymbol{\Omega}\!\left(\frac{x - x_*}{(T_* - t)^{c_l}}\right). \tag{19.23}$$

请看 $(19.23)$ 中涡量振幅前方的幂指数：无论空间坍缩指数 $c_l$ 取何值，时间量纲迫使涡量峰值无一例外地遵循 $\|\boldsymbol{\omega}(\cdot, t)\|_{L^\infty} \asymp \frac{1}{T_* - t}$——这分毫不差地踩在 Beale–Kato–Majda 爆破准则 $(19.21)$ 发散积分 $\int_0^{T_*} \frac{dt}{T_* - t} = +\infty$ 的刀锋临界线上！

1. **无边界全空间 $C^{1,\gamma}(\mathbb{R}^3)$ 自相似奇点（Elgindi, 2021）**：为什么在无旋流（Swirl-free，$u^\theta \equiv 0$）三维轴对称欧拉流中，光滑 $C^\infty$ 初值全局光滑不会爆破（Ukhovskii–Yudovich, 1968：因为角向涡量与轴距之比 $\omega^\theta / r$ 沿流线守恒，锁死了偏离对称轴的涡拉伸！），而一旦把初值光滑度降到略低于 $C^2$ 的 Hölder 空间 $\mathbf{u}_0 \in C^{1,\gamma}(\mathbb{R}^3)$（$0 < \gamma \ll 1$），情况却骤然逆转？普林斯顿大学数学家 Tarek Elgindi（2021, *Annals of Mathematics*）洞察到：当原点附近初值涡量按 $\omega_0 \sim |x|^\gamma$ 分布且 $\gamma > 0$ 充分小时，$\omega^\theta / r \sim r^{\gamma - 1}$ 在对称轴 $r=0$ 处本来就是无界的！更重要的是，在极小的 $\gamma$ 下，复杂的三维非局部 Biot–Savart 奇异积分在径向对数极坐标 $R = |x|^\gamma$ 下发生奇迹般的**局部化渐近解耦**——主阶非局部流函数退化为一个显式秩一径向积分算子 $\frac{1}{\gamma}\int_R^\infty \frac{\Omega(\rho)}{\rho}\,d\rho$，使三维欧拉方程在主阶简化为精确可解的一维自相似 Riccati 爆破剖面，再通过精细椭圆加权范数吸收全部 $O(\gamma)$ 非局部扰动，首次在**无边界全空间 $\mathbb{R}^3$** 上严格证出了有限能量 $C^{1,\gamma}$ 速度初值的有限时间自相似奇点！
2. **有固壁圆柱光滑 $C^\infty$ 初值爆破（Luo–Hou 机制 2014；Chen–Hou 严格证明 2023）**：如果要求初值无穷阶光滑 $\mathbf{u}_0 \in C^\infty(\bar{\Omega})$ 呢？2014 年，加州理工学院侯一钊（Thomas Y. Hou）与罗国伟在高精度自适应数值实验中发现了一个震撼流体力学界的完美爆破陷阱——**侯-罗轴对称固壁角点旋流场景（Hou–Luo Scenario）**：在三维刚性圆柱容器 $\Omega = \{(r, \theta, z) : r \le 1\}$ 中，给定关于水平赤道面 $z = 0$ 满足奇对称的光滑带旋流（With Swirl, $u^\theta \neq 0$）初值。由于器壁 $r = 1$ 不穿透（$u^r|_{r=1} = 0$）且对称面 $z = 0$ 上垂向速度为零（$u^z|_{z=0} = 0$），圆环线 $(r, z) = (1, 0)$ 是一圈**静止双曲驻点环**！在 $z > 0$ 与 $z < 0$ 两侧高速反向旋转的方位角速度 $u^\theta$ 产生强大的径向离心力梯度 $-\partial_z\big((u^\theta)^2/r\big)$，如同重力浮力对流一样驱动上下两对反向旋转的子午面涡卷 $(u^r, u^z)$，源源不断地将流体沿赤道面向外泵出并重重拍击在圆柱固壁角点 $(r,z) = (1,0)$ 上！原本在自由空间中会让涡核滑脱逃逸的对流耗竭效应被刚性器壁 $r=1$ 死死挡住，角点附近的方位角涡量在剧烈双曲挤压拉伸下以超过 $10^8$ 倍的动态跨度锁入精确自相似坍缩轨道！历经近十年艰苦卓绝的分析攻坚，陈嘉杰（Jiajie Chen）与侯一钊（2022–2023）将近似自相似剖面的计算机辅助严格区间算术验证与奇异加权谱间隙能量稳定性分析完美熔于一炉，一举完成了三维光滑 $C^\infty$ 欧拉方程在有界固壁域上有限时间爆破的严格数学证明！

**定理 19.6（三维欧拉方程有限时间奇点现代突破定理：Elgindi 2021；Chen–Hou 2023）**
1. **无边界低正则性爆破（Elgindi）**：存在 $\gamma_0 \in (0, 1)$，使得对任意 $\gamma \in (0, \gamma_0)$，三维全空间 $\mathbb{R}^3$ 上存在具有有限动能的无旋轴对称初值 $\mathbf{u}_0 \in C^{1,\gamma}(\mathbb{R}^3) \cap L^2(\mathbb{R}^3)$（$\boldsymbol{\omega}_0 \in C^{0,\gamma}_c(\mathbb{R}^3)$），其对应的局部唯一解在有限时刻 $T_* < \infty$ 沿原点按自相似律 $(19.23)$ 发生涡量爆破：$\lim_{t \uparrow T_*} (T_* - t)\|\boldsymbol{\omega}(\cdot, t)\|_{L^\infty(\mathbb{R}^3)} > 0$。
2. **有界固壁光滑初值爆破（Chen–Hou）**：在三维圆柱体区域 $\Omega = \{x \in \mathbb{R}^3 : \sqrt{x_1^2 + x_2^2} < 1\}$（带周期或无界轴向）中，存在无穷阶光滑紧支轴对称带旋初值 $\mathbf{u}_0 \in C_c^\infty(\bar{\Omega}; \mathbb{R}^3)$（满足 $\nabla\cdot\mathbf{u}_0 = 0$ 及固壁不穿透条件 $\mathbf{u}_0\cdot\boldsymbol{\nu}|_{\partial\Omega} = 0$），使得三维不可压缩欧拉方程 $(19.1)$ 的唯一光滑解在固壁对称环 $(r, z) = (1, 0)$ 处经有限时间 $T_* < \infty$ 发展出精确渐近自相似爆破奇点！

需要指出的是，在**完全没有固壁阻挡的三维自由全空间 $\mathbb{R}^3$** 中，紧支无穷阶光滑初值 $\mathbf{u}_0 \in C_c^\infty(\mathbb{R}^3; \mathbb{R}^3)$ 的三维不可压缩欧拉解是否会在有限时间内爆破（或借助多尺度涡丝级串发生非自相似爆破），至今仍是悬而未决的头号公开圣杯，并直接关联着第 20 章克雷千禧年 Navier–Stokes 大奖难题的终极走向。

![图 19.7：三维欧拉光滑解有限时间爆破突破——Hou–Luo 轴对称固壁角点旋流自相似坍缩机制](./img/fig_19_7.png)

*图 19.7 Hou–Luo / Chen–Hou 三维轴对称固壁欧拉方程有限时间自相似爆破机制。(a) 刚性圆柱容器内关于 $z=0$ 奇对称的高速反旋流 $u^\theta$；(b) 子午面 $(r,z)$ 切片上，强离心力梯度驱动成对二次流涡卷将角向涡量 $\omega^\theta$ 持续拍向固壁驻点环 $(1,0)$，刚性器壁阻断了对流滑脱耗竭；(c) 在自相似吹胀坐标 $(\xi, \zeta)$ 下，跨越多个尺度量级的归一化涡量等值线精准坍缩至同一自相似奇点剖面。*

---

### 19.4.3 计算实验室：去混淆傅里叶伪谱二维涡合并与四点涡保辛蛙跳

为了将本章抽象的无穷维测地线、涡量重排与哈密顿点涡力学转化为触手可及的计算实验（对应大纲交付课题 `sec19_04_2d_euler_vortex_merger_leapfrog.py`），我们在本小节剖析高保真模拟无粘欧拉方程的两大**保结构计算几何铁律**（详见第 30 章 §30.1–§30.2）：

1. **傅里叶伪谱法中的混淆不稳定性与 Orszag $2/3$ 去混淆法则（2/3-Rule Dealiasing）**：
   在二维周期盒 $\mathbb{T}^2 = [0, 2\pi)^2$ 的 $N \times N$ 均匀网格上求解涡量输运方程 $\partial_t\omega + \mathbf{u}\cdot\nabla\omega = 0$，最高精度的空间离散是**傅里叶伪谱法（Pseudospectral Method）**：在频率空间用精确代数除法解流函数 $\hat{\psi}_k = |\mathbf{k}|^{-2}\hat{\omega}_k$ 并乘 $i\mathbf{k}^\perp$ 算速度与梯度，然后用快速傅里叶逆变换（IFFT）回到物理网格逐点相乘计算非线性对流项 $\mathbf{u}(x)\cdot\nabla\omega(x)$（复杂度从 $O(N^4)$ 降至 $O(N^2\ln N)$）。
   **致命陷阱**：设两个高波数模态 $k_1, k_2 \in (-N/2, N/2)$ 在物理网格上相乘，其真实和波数 $k_1 + k_2$ 若超出奈奎斯特边界 $N/2$，在离散网格采样点上会因 $e^{i(k_1+k_2 - N)x_m} \equiv e^{i(k_1+k_2)x_m}$ **折叠伪装成反向低频模态 $k_1 + k_2 - N$**！在含粘性耗散的方程中高频本就微弱；但在**零粘性欧拉方程**中，涡合并甩出的细丝把大量拟涡能推向高频，折叠回来的伪低频能量与原场同相共振，会在短短数十步内引发灾难性的**混淆数值爆炸（Aliasing Blow-up）**！
   **几何处方（Orszag $2/3$ 截断）**：在每次做非线性乘法前，将外围 $1/3$ 高频环带 $\{\max(|k_x|, |k_y|) \ge N/3\}$ 的傅里叶系数严格置零！这样两个活跃模态 $|k_1|, |k_2| < N/3$ 相乘产生的折叠伪模满足 $|k_1 + k_2 - N| > N - \frac{2}{3}N = \frac{1}{3}N$，恰好全部掉进下一步又会被清零的垃圾缓冲区，**一兵一卒都污染不到活跃核心区 $|k| < N/3$**，实现谱精度无混淆稳定长时演化！

2. **Kirchhoff 点涡蛙跳的保辛隐式中点积分（Symplectic Implicit Midpoint）**：
   模拟四点涡共轴蛙跳 $(19.17)$ 时，点涡每次贴近穿心都会经历强非线性近距离加速。若使用普通四阶显式龙格-库塔（RK4），微小的非辛截断误差会单调累积破坏对数哈密顿量 $H$ 与角冲量 $I = \sum \Gamma_j |x^{(j)}|^2$，算不了十几个周期，两对涡偶极就会失对称散架飞走；而采用二阶**高斯隐式中点格式** $z^{n+1} = z^n + \Delta t\,J\nabla H\big(\frac{z^n + z^{n+1}}{2}\big)$（通过 3–4 次超快不动点迭代收敛），不仅天然是**精确保辛映射**（第 30 章 §30.2），而且由于角冲量 $I(z)$ 是二次齐次型，隐式中点格式在代数上**精确守恒二次不变量 $I(z^{n+1}) \equiv I(z^n)$ 至机器浮点零误差 $10^{-16}$**，万年积分轨道依然稳如磐石！

下面给出浓缩这两大核心机制的自包含 Python 求解核心代码片段：

```python
import numpy as np

def simulate_2d_euler_pseudospectral(N=256, dt=0.01, steps=1600):
    """2/3 去混淆傅里叶伪谱法：求解 [0, 2*pi)^2 上同号双椭圆涡斑螺旋合并"""
    x = np.linspace(0.0, 2.0 * np.pi, N, endpoint=False)
    X, Y = np.meshgrid(x, x, indexing="ij")
    # 初始条件：两团间距 d=1.5、长短轴比 2:1 的同号平滑涡斑（低于合并临界间距）
    r1_sq = ((X - np.pi + 0.75) / 0.35)**2 + ((Y - np.pi) / 0.70)**2
    r2_sq = ((X - np.pi - 0.75) / 0.35)**2 + ((Y - np.pi) / 0.70)**2
    omega = np.exp(-r1_sq**2) + np.exp(-r2_sq**2)
    omega_hat = np.fft.fft2(omega)

    k = np.fft.fftfreq(N, d=1.0 / N)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    K_sq = KX**2 + KY**2
    K_sq[0, 0] = 1.0  # 规避零频除零（流函数零均值规范）
    dealias_mask = (np.abs(KX) < N / 3.0) & (np.abs(KY) < N / 3.0)

    def rhs_hat(w_h):
        w_h = w_h * dealias_mask
        psi_h = w_h / K_sq
        psi_h[0, 0] = 0.0
        # Biot-Savart 谱重构 u = (d_y psi, -d_x psi) 与涡量梯度
        u = np.fft.ifft2(1j * KY * psi_h).real
        v = np.fft.ifft2(-1j * KX * psi_h).real
        wx = np.fft.ifft2(1j * KX * w_h).real
        wy = np.fft.ifft2(1j * KY * w_h).real
        return -np.fft.fft2(u * wx + v * wy) * dealias_mask

    for _ in range(steps):  # 经典四阶 Runge-Kutta 推进谱模态
        k1 = rhs_hat(omega_hat)
        k2 = rhs_hat(omega_hat + 0.5 * dt * k1)
        k3 = rhs_hat(omega_hat + 0.5 * dt * k2)
        k4 = rhs_hat(omega_hat + dt * k3)
        omega_hat = omega_hat + (dt / 6.0) * (k1 + 2*k2 + 2*k3 + k4)
    return np.fft.ifft2(omega_hat).real

def leapfrog_point_vortices_symplectic(dt=0.005, steps=4000):
    """保辛隐式中点法：模拟 Kirchhoff 四点涡共轴交替穿心蛙跳轨道"""
    gamma = np.array([1.0, 1.0, -1.0, -1.0])
    # 两对异号偶极初始纵横比 alpha = 0.5 > 3 - 2*sqrt(2)，落入稳定周期蛙跳相区
    z = np.array([[0.0, 1.0], [0.0, 0.5], [0.0, -1.0], [0.0, -0.5]], dtype=float)
    traj = np.zeros((steps + 1, 4, 2))
    traj[0] = z

    def velocity(pos):
        diff = pos[:, None, :] - pos[None, :, :]          # (4, 4, 2): x_j - x_k
        r2 = np.sum(diff**2, axis=-1) + np.eye(4)         # 对角线加 1 屏蔽自作用
        perp = np.stack([-diff[..., 1], diff[..., 0]], axis=-1)
        vel = np.sum((gamma[None, :, None] * perp) / (2.0 * np.pi * r2[..., None]), axis=1)
        return vel

    for n in range(steps):
        z_next = z + dt * velocity(z)                     # 显式预估初猜
        for _ in range(6):                                # 隐式中点辛不动点迭代
            z_next = z + dt * velocity(0.5 * (z + z_next))
        z = z_next
        traj[n + 1] = z
    return traj
```

仔细研读以上 54 行代码，你可以清晰看到理论与算法严丝合缝的共鸣：在 `simulate_2d_euler_pseudospectral` 中，当两团同号椭圆涡斑的初始质心距小于临界合并阈值（对圆涡斑约为半径的 $3.3$ 倍，Cerretelli–Williamson 判据）时，彼此激发的应变场将椭圆长轴扳向相对方位，激发开尔文波失稳，两颗涡核沿着优美的双螺旋向内拥抱熔合成一颗大涡核，同时向外甩出两条纤细如丝的螺旋涡臂——在此过程中最大涡量 $\|\omega\|_{L^\infty} \approx 1$ 纹丝不动，而涡量梯度则在螺旋缠绕中持续暴涨！而在 `leapfrog_point_vortices_symplectic` 中，隐式中点迭代保证了角冲量误差始终停留在 $10^{-15}$ 量级，上下对称的四条轨迹在平面上编织出周期精确闭合的双股蛙跳辫子花纹！

![图 19.8：数值计算可视化——去混淆伪谱法模拟二维双椭圆涡斑螺旋合并与保辛四点涡蛙跳辫子轨道](./img/fig_19_8.png)

*图 19.8 二维不可压缩欧拉方程的高精度保结构数值实验。(a1–a4) 采用 Orszag $2/3$ 去混淆傅里叶伪谱法（$512^2$ 网格）模拟两团同号超椭圆涡斑的公转、应变桥接、双螺旋合并成核与细丝涡臂甩出全过程，涡量峰值 $\|\omega(t)\|_{L^\infty}$ 严格守恒而涡量梯度剧烈增长；(b1–b2) 采用保辛隐式中点法模拟 Kirchhoff 四点涡哈密顿系统（$\alpha = 0.5$）的周期交替穿心“蛙跳”辫子轨道，二次角冲量 $I$ 精确守恒至机器浮点精度 $10^{-15}$，哈密顿能量 $H$ 无长期数值漂移。*

---

## 本章小结：物理—几何—分析对照表

本章从不可压缩极限下的压力瞬时约束出发，以阿诺德无穷维李群测地线几何为统帅，穿透涡量外微分冻结结构，直至二维全局光滑性与三维涡拉伸自相似奇点的当代最前沿。核心脉络浓缩于下表：

| 核心课题与控制方程 | 物理原型与力学现象 | 微分/度量几何图像 | 核心分析定理与关键机制 | 通往下游章节脉络 |
| :--- | :--- | :--- | :--- | :--- |
| **不可压缩欧拉与压力泊松方程**<br>$\partial_t\mathbf{u}+(\mathbf{u}\cdot\nabla)\mathbf{u}=-\nabla p$<br>$-\Delta p = |S|^2 - \frac{1}{2}|\boldsymbol{\omega}|^2$ | 低马赫数水流、龙卷风/台风低压眼、螺旋桨空化气泡带、驻点高压脊 | $L^2(\Omega;\mathbb{R}^n)=L^2_\sigma\oplus\nabla H^1$ 正交直和；频率波矢超平面 $\xi^\perp$ 正交投影 | **定理 19.1（Helmholtz–Leray 分解）**：压力作为非局部 Riesz 奇异积分 Lagrange 乘子；总动能守恒 | 第 20 章 §20.1–§20.2 Stokes/Chorin 投影与 Leray 弱解空间 |
| **Arnold 几何流体力学**<br>$\nabla_{\dot{\eta}_t}\dot{\eta}_t = \mathbf{0}$ 于 $\operatorname{SDiff}(\Omega)$<br>$\mathrm{II}_\eta = \mathbb{Q}((\mathbf{u}\cdot\nabla)\mathbf{v})\circ\eta$ | 太空自由刚体翻转 vs 大气海洋环流惯性演化；气象两周可预报性上限 | 保体积微分同胚群 $\operatorname{SDiff}(\Omega)$ 右不变动能度量测地线；负截面曲率 $K < 0$ | **定理 19.2 & 命题 19.1**：质点重贴标签对称性；Gauss 子流形方程导出测地线指数发散与拉格朗日混沌 | 第 27 章 §27.1–§27.2 Brenier 极分解与 Wasserstein 概率流形测地线 |
| **涡量输运与 Biot–Savart 重构**<br>$(\partial_t + \mathcal{L}_{\mathbf{u}})\varpi = 0$<br>$\boldsymbol{\omega}(\eta_t(a),t)=(D\eta_t)\boldsymbol{\omega}_0$ | 机翼升力起步涡、花样滑冰收臂加速、海豚水下气泡涡环交替蛙跳 | 外微分 Cartan 公式 $\mathcal{L}_{\mathbf{u}}=d\iota_{\mathbf{u}}+\iota_{\mathbf{u}}d$；涡管随体冻结与纽结螺度拓扑不变量 | **定理 19.3（Kelvin–Helmholtz 定理）**：环量守恒与涡拉伸正比于管长；Hodge 逆算子还原速度 | 第 20 章 §20.4 Prandtl 固壁粘性边界层涡量创生与脱落 |
| **二维欧拉全局正则性**<br>$\partial_t\omega + \mathbf{u}\cdot\nabla\omega = 0$<br>$\Gamma_j \dot{x}^{(j)} = J\nabla_{x^{(j)}} H$ | 木星大红斑逆向级串聚合、双涡斑螺旋合并成核、四点涡周期蛙跳 | 涡拉伸恒零；物理平面即点涡辛相空间 $\sum\Gamma_j dx_1^{(j)}\wedge dx_2^{(j)}$ | **定理 19.4（Yudovich 定理）**：Log-Lipschitz 速度界与 Osgood 引理给出双指数 Hölder 流 $C^{0,e^{-Ct}}$（Kiselev–Šverák 最优性） | 第 28 章 §28.4 无碰撞相空间剪切细丝化；第 30 章 §30.2 保辛数值积分 |
| **三维涡拉伸与有限时间奇点**<br>$\partial_t\boldsymbol{\omega}+(\mathbf{u}\cdot\nabla)\boldsymbol{\omega}=(\boldsymbol{\omega}\cdot\nabla)\mathbf{u}$<br>$\boldsymbol{\omega}\sim(T_*-t)^{-1}\boldsymbol{\Omega}(\frac{x-x_*}{(T_*-t)^{c_l}})$ | 三维龙卷风涡丝剧烈拉伸聚焦、圆柱容器固壁赤道角点旋流坍缩 | 涡轴与应变第一主轴对齐反馈；双参数标度群诱导自相似吹胀切轮廓 | **定理 19.5（BKM 爆破准则）**：$\int_0^{T_*}\|\boldsymbol{\omega}\|_{L^\infty}dt=\infty$；**定理 19.6**：Elgindi $C^{1,\gamma}(\mathbb{R}^3)$ 与 Chen–Hou $C^\infty$ 固壁爆破 | 第 20 章 §20.3–§20.5 三维 Navier–Stokes 超临界标度鸿沟与千禧年难题 |

---

## 精选分层习题

### 【第一梯度：物理建模与解析求解】

**习题 19.1（Rankine 复合龙卷风涡与空化低压精确计算）**
在二维全平面 $\mathbb{R}^2$（或三维柱对称无穷长涡管）中，考虑经典的 **Rankine 复合涡模型**：给定涡核半径 $R > 0$ 与总环量 $\Gamma > 0$，初始标量涡量在圆盘内均匀分布、圆盘外为零：

$$\omega(x) = \begin{cases} \dfrac{\Gamma}{\pi R^2}, & |x| < R, \\ 0, & |x| \ge R. \end{cases}$$

1. 利用二维 Biot–Savart 定律 $(19.14)$（或圆周斯托克斯环量定理）显式求出全平面速度场 $\mathbf{u}(x)$，验证它是二维不可压缩欧拉方程的精确稳态弱解，且 $\mathbf{u}$ 在涡核边界 $|x| = R$ 处连续但梯度存在跳变。
2. 分别计算 $|x| < R$ 与 $|x| > R$ 区域内的对称应变范数 $|S|^2$ 与涡量项 $\frac{1}{2}\omega^2$，验证压力泊松方程 $(19.4)$ 的右端源项在涡核内恒为负、在涡核外恒为正！（为什么 $|x| > R$ 无旋却依然有正源 $|S|^2 > 0$？）
3. 设无穷远处流体静压为 $p_\infty$，流体密度为 $\rho_0$（恢复物理量纲），积分径向欧拉方程求出全空间压力剖面 $p(r)$。证明涡心最低压等于 $p(0) = p_\infty - \frac{\rho_0 \Gamma^2}{4\pi^2 R^2}$（恰好比涡核边缘压力 $p(R)$ 再低一倍动压头！），并据此给出水下螺旋桨叶梢涡发生空化沸腾（$p(0) \le p_{\mathrm{vap}}$）的临界环量阈值 $\Gamma_{\mathrm{crit}}$。

> **【思路提示】**：由旋转对称性设 $\mathbf{u}(x) = u_\theta(r)\mathbf{e}_\theta$（$r = |x|,\, \mathbf{e}_\theta = x^\perp / r$），对半径为 $r$ 的同心圆应用 $\oint_{C_r} \mathbf{u}\cdot d\mathbf{x} = 2\pi r u_\theta(r) = \iint_{B_r}\omega\,dx$ 立得核内刚体旋转 $u_\theta = \frac{\Gamma r}{2\pi R^2}$、核外无旋点涡场 $u_\theta = \frac{\Gamma}{2\pi r}$。在极坐标下核外无旋纯剪切应变 $|S|^2 = \frac{1}{2}\big(\frac{du_\theta}{dr} - \frac{u_\theta}{r}\big)^2 = \frac{\Gamma^2}{2\pi^2 r^4} > 0$，积分径向平衡 $\frac{dp}{dr} = \rho_0 \frac{u_\theta(r)^2}{r}$ 并在 $r=R$ 处连续拼接即得压力漏斗精确曲线。

**习题 19.2（三维 Beltrami 流、ABC 流稳态结构与螺度极值变分原理）**
若三维无散向量场 $\mathbf{u}$ 处处与其自身旋度平行：$\boldsymbol{\omega} = \nabla \times \mathbf{u} = \lambda \mathbf{u}$（其中 $\lambda \in \mathbb{R}\setminus\{0\}$ 为非零常数），则称 $\mathbf{u}$ 为**强 Beltrami 场**。
1. 利用 Lamb 恒等式证明：$\mathbb{T}^3$ 上任意强 Beltrami 场自动是不可压缩欧拉方程 $(19.1)$ 的精确稳态光滑解，并求出对应的压力场 $p(x)$；验证 §19.2.4 中的 Arnold–Beltrami–Childress（ABC）流满足 $\nabla \times \mathbf{u}_{\mathrm{ABC}} = \mathbf{u}_{\mathrm{ABC}}$。
2. 设 $\Omega \subset \mathbb{R}^3$ 为光滑有界单连通（或带亏格）区域。考虑在固定非零螺度约束 $\mathcal{H}[\mathbf{u}] = \int_\Omega \mathbf{u}\cdot(\nabla\times\mathbf{u})\,dx = \mathcal{H}_0$ 下极小化流体总动能 $E[\mathbf{u}] = \frac{1}{2}\int_\Omega |\mathbf{u}|^2\,dx$（$\mathbf{u} \in L^2_\sigma(\Omega) \cap H^1(\Omega)$，满足旋度切壁条件）。引入 Lagrange 乘子推导其欧拉–拉格朗日变分方程，解释为什么等离子体天体物理（Taylor 弛豫假说，如日冕磁环）在微弱耗散下耗尽多余动能但近似守恒磁螺度时，最终必然弛豫到强 Beltrami 力自由场！

> **【思路提示】**：第 1 问由 $\boldsymbol{\omega}\times\mathbf{u} = \lambda\mathbf{u}\times\mathbf{u} = \mathbf{0}$ 立得 $(\mathbf{u}\cdot\nabla)\mathbf{u} = \frac{1}{2}\nabla|\mathbf{u}|^2$，故取伯努利压力 $p = -\frac{1}{2}|\mathbf{u}|^2 + C$ 即满足稳态欧拉方程！第 2 问计算 $\delta\mathcal{H}[\mathbf{u}](\mathbf{w}) = \int_\Omega [\mathbf{w}\cdot(\nabla\times\mathbf{u}) + \mathbf{u}\cdot(\nabla\times\mathbf{w})]\,dx$，分部积分边界项 $(\mathbf{u}\times\mathbf{w})\cdot\boldsymbol{\nu}$，利用切向自由变分投影即导出 $\nabla\times\mathbf{u} = \lambda\mathbf{u}$。

**习题 19.3（四点涡共轴“蛙跳”与逃逸散射的临界分岔比 $\alpha_c = 3 - 2\sqrt{2}$）**
在 Kirchhoff 点涡哈密顿系统 $(19.17)$ 中，考虑关于横轴 $x_2 = 0$ 严格镜像对称的两对单位环量点涡：上半平面两个正点涡位于 $z_1(t) = (x_1(t), y_1(t)),\, z_2(t) = (x_2(t), y_2(t))$（$\Gamma_1 = \Gamma_2 = +1$，$y_1, y_2 > 0$），下半平面两个负点涡位于镜像点 $z_3 = (x_1, -y_1),\, z_4 = (x_2, -y_2)$（$\Gamma_3 = \Gamma_4 = -1$）。设初始时刻两对涡偶极共线排列于纵轴 $x_1(0) = x_2(0) = 0$，半展向高度分别为 $y_1(0) = 1,\, y_2(0) = \alpha \in (0, 1)$。
1. 证明线性冲量 $P_1 = \sum_{j=1}^4 \Gamma_j y_j$ 守恒迫使两个上涡的平均高度满足 $y_1(t) + y_2(t) \equiv 1 + \alpha$。
2. 写出哈密顿量 $H$ 关于相对水平间距 $\xi := x_1 - x_2$ 与半高差 $\eta := \frac{1}{2}(y_1 - y_2)$ 的显式表达式，将相对运动约化为平面 $(\xi, \eta)$ 上的单自由度可积哈密顿等值线！
3. 证明：系统能完成有界周期闭合“蛙跳”（而非两对偶极一快一慢沿横轴无穷远分离 $\xi \to \infty$），当且仅当初始纵横比超过精确临界分岔阈值 $\alpha > \alpha_c := 3 - 2\sqrt{2} \approx 0.17157$！

> **【思路提示】**：展开 $(19.17)$ 中全部 6 个点对距离：两对同号间距平方均为 $\xi^2 + 4\eta^2$（$\Gamma_j\Gamma_k = +1$），两对镜像自偶极间距为 $2y_1, 2y_2$（乘积 $4y_1 y_2 = (1+\alpha)^2 - 4\eta^2$，$\Gamma_j\Gamma_k = -1$），两对交叉异号间距平方均为 $\xi^2 + (y_1+y_2)^2 = \xi^2 + (1+\alpha)^2$（$\Gamma_j\Gamma_k = -1$）。代入 $e^{-4\pi H}$ 立即化简得精确守恒代数式：$\frac{\xi^2 + 4\eta^2}{[(1+\alpha)^2 - 4\eta^2][\xi^2 + (1+\alpha)^2]} \equiv C_0 = \frac{(1-\alpha)^2}{4\alpha(1+\alpha)^2}$！若发生无穷远逃逸 $\xi \to \infty$，左端趋于 $\frac{1}{(1+\alpha)^2 - 4\eta_\infty^2} \ge \frac{1}{(1+\alpha)^2}$；因此当且仅当 $C_0 < \frac{1}{(1+\alpha)^2} \iff (1-\alpha)^2 < 4\alpha \iff \alpha^2 - 6\alpha + 1 < 0$ 时逃逸被能量势垒彻底封死，解出 $\alpha \in (3 - 2\sqrt{2}, 1)$ 即为精确周期蛙跳相区！

---

### 【第二梯度：几何结构与先验估计证明】

**习题 19.4（外微分一行证 Ertel 位涡守恒定理与可压缩正压开尔文定理）**
地球物理流体力学（大气与海洋动力学）的镇山之宝是 **Ertel 位涡守恒定理（Potential Vorticity Conservation, 1942）**。设可压缩无粘非均质流体满足质量守恒 $\partial_t\rho + \nabla\cdot(\rho\mathbf{u}) = 0$、动量方程 $\partial_t\mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} = -\frac{1}{\rho}\nabla p - \nabla\Phi_{\mathrm{grav}}$，且热力学压力仅依赖密度与比熵 $p = p(\rho, s)$，其中比熵 $s(x,t)$ 满足绝热随体守恒 $(\partial_t + \mathbf{u}\cdot\nabla)s = 0$。
1. 仿照 §19.3.2 公式 $(19.11)$，用外微分与李导数证明涡量 2-形式 $\varpi = d u^\flat$ 满足斜压演化方程 $(\partial_t + \mathcal{L}_{\mathbf{u}})\varpi = \frac{1}{\rho^2}d\rho \wedge dp = dT \wedge ds$（利用热力学第一定律焓恒等式 $dh = T\,ds + \frac{1}{\rho}dp$！）。
2. 两边与熵梯度 1-形式 $ds$ 作外积 $\wedge$，利用 $(\partial_t + \mathcal{L}_{\mathbf{u}})ds = d((\partial_t + \mathcal{L}_{\mathbf{u}})s) = 0$ 与 $ds \wedge ds = 0$，在**两行之内**证出 3-形式 $\varpi \wedge ds$ 严格随体冻结：$(\partial_t + \mathcal{L}_{\mathbf{u}})(\varpi \wedge ds) = 0$！再结合连续性方程 $(\partial_t + \mathcal{L}_{\mathbf{u}})(\rho\,\mathrm{vol}) = 0$，直接推出三维 **Ertel 位涡标量** $q_{\mathrm{PV}} := \frac{\boldsymbol{\omega} \cdot \nabla s}{\rho}$ 沿每条流体质点轨迹永恒守恒：$\frac{D q_{\mathrm{PV}}}{Dt} = 0$！（顺带解释：在旋转地球浅水柱中，当气柱越过落基山脉被纵向压扁再拉长时，为何必定激发出下游行星罗斯贝波？）

> **【思路提示】**：由热力学第一定律，焓 $h$ 满足 $dh = T\,ds + \frac{1}{\rho}dp$，故 $-\frac{1}{\rho}dp = T\,ds - dh$。代入速度 1-形式方程得 $(\partial_t + \mathcal{L}_{\mathbf{u}})u^\flat = T\,ds - d\big(h + \Phi_{\mathrm{grav}} - \frac{1}{2}|\mathbf{u}|^2\big)$。两边取外微分 $d$ 立刻消去整个括号，只剩 $(\partial_t + \mathcal{L}_{\mathbf{u}})\varpi = dT \wedge ds$！再外乘 $ds$，因反对称性 $ds \wedge ds \equiv 0$，右端 $dT \wedge ds \wedge ds \equiv 0$ 瞬间归零！最后将 $\varpi \wedge ds = (\boldsymbol{\omega}\cdot\nabla s)\,\mathrm{vol} = q_{\mathrm{PV}}(\rho\,\mathrm{vol})$ 代入李导数莱布尼茨法则即告大功告成。

**习题 19.5（三维应变张量的奇异积分核与 Constantin–Fefferman–Majda 几何抵消）**
在三维全空间 $\mathbb{R}^3$ 中，设光滑紧支无散涡量场为 $\boldsymbol{\omega}(x)$，速度场由三维 Biot–Savart 定律 $(19.15)$ 给出。
1. 对 $(19.15)$ 求空间偏导数（注意在挖去无穷小圆球 $B_\varepsilon(x)$ 的主值积分意义下小心处理边界球面项！），严格证明对称应变率张量 $S(x) = \frac{1}{2}\big(\nabla\mathbf{u}(x) + (\nabla\mathbf{u}(x))^\top\big)$ 具有绝对无局部 $\delta$ 接触项的奇异主值积分表达：
   $$S(x)\mathbf{v} = \frac{3}{8\pi}\,\mathrm{P.V.}\int_{\mathbb{R}^3} \frac{\big[(\hat{y}\times\boldsymbol{\omega}(x-y))\cdot\mathbf{v}\big]\hat{y} + (\hat{y}\cdot\mathbf{v})(\hat{y}\times\boldsymbol{\omega}(x-y))}{|y|^3}\,dy, \qquad \hat{y} := \frac{y}{|y|} \in S^2.$$
2. 将上式代入局部涡拉伸增长率 $\alpha(x) = \big(S(x)\boldsymbol{\xi}(x)\big)\cdot\boldsymbol{\xi}(x)$（其中 $\boldsymbol{\xi}(x) = \boldsymbol{\omega}(x)/|\boldsymbol{\omega}(x)|$），令 $\boldsymbol{\omega}(y) = |\boldsymbol{\omega}(y)|\boldsymbol{\xi}(y)$，验证核分子正比于行列式混合积 $\det\big(\hat{y},\, \boldsymbol{\xi}(x-y),\, \boldsymbol{\xi}(x)\big)(\hat{y}\cdot\boldsymbol{\xi}(x))$！由此给出透明几何证明：**假定在某时刻涡线方向场全局满足一致 Lipschitz 条件 $|\boldsymbol{\xi}(x) - \boldsymbol{\xi}(z)| \le L|x - z|$，则奇异核 $|y|^{-3}$ 被精确抵消一阶奇性降为可积弱奇异核 $|y|^{-2}$，从而无需对数因子即有 $\|\alpha\|_{L^\infty} \le C_0\big(L\|\boldsymbol{\omega}\|_{L^\infty}^{1/2}\|\boldsymbol{\omega}\|_{L^2}^{1/2} + \|\boldsymbol{\omega}\|_{L^2}\big)$（甚至对局部截断直接给出线性增长控制），彻底阻断三维有限时间爆破**！

> **【思路提示】**：第 1 问对 $\partial_{x_j}\int_{\mathbb{R}^3\setminus B_\varepsilon(x)} K_i(x-y, \boldsymbol{\omega}(y))\,dy$ 分离球面边界积分与核导数，注意到反对称涡量部分产生局部常数矩阵 $\frac{1}{2}\boldsymbol{\omega}\times\mathbf{v}$，取对称部 $\frac{1}{2}(\nabla\mathbf{u} + \nabla\mathbf{u}^\top)$ 时球面局部项恰好反对称相消为零！第 2 问注意到当 $\boldsymbol{\xi}(x-y)$ 替换为 $\boldsymbol{\xi}(x)$ 时，$(\hat{y}\times\boldsymbol{\xi}(x))\cdot\boldsymbol{\xi}(x) \equiv 0$！因此可免费减去 $\boldsymbol{\xi}(x)$，将 $|\boldsymbol{\xi}(x-y) - \boldsymbol{\xi}(x)| \le L|y|$ 代入，$|y| / |y|^3 = |y|^{-2}$ 在 $\mathbb{R}^3$ 局部可积，配合定理 19.5（BKM 准则）立得全局光滑性。

---

### 【第三梯度：数值算法思想与计算探索】

**习题 19.6（Orszag $2/3$ 去混淆波矢算术证明与 Arakawa 双守恒雅可比差分格式）**
1. **严格证明 $2/3$ 去混淆规则**：设一维周期区间 $[0, 2\pi)$ 等分为 $N$ 个网格点 $x_m = \frac{2\pi m}{N}$（$m = 0, \dots, N-1$，$N$ 为 6 的倍数）。设两个实三角多项式 $u(x) = \sum_{|p| < M} \hat{u}_p e^{ipx}$ 与 $v(x) = \sum_{|q| < M} \hat{v}_q e^{iqx}$ 仅在波数窗口 $|k| < M$ 内有非零模态。将它们在物理网格上逐点相乘 $w_m = u(x_m)v(x_m)$ 后作离散傅里叶变换得 $\tilde{w}_k = \frac{1}{N}\sum_{m=0}^{N-1} w_m e^{-ik x_m}$。写出 $\tilde{w}_k$ 与真实连续卷积 $\widehat{(uv)}_k = \sum_{p+q=k} \hat{u}_p \hat{v}_q$ 之间的精确混淆关系式，并严格证明：**为使在全体活跃模态 $|k| < M$ 上恒有零混淆误差 $\tilde{w}_k \equiv \widehat{(uv)}_k$，最大允许截断波数的精确上确界恰为 $M = N / 3$**！
2. **Arakawa（荒川昭夫, 1966）能量-拟涡能双守恒有限差分格式探索**：在气象网格模式中若不使用谱方法而使用二阶中心差分计算二维涡量雅可比 $J(\psi, \omega) = \partial_x\psi\partial_y\omega - \partial_y\psi\partial_x\omega$，朴素中心差分 $J^{++}$ 会因非线性混淆在几十天积分后发生“非线性计算失稳”爆炸。验证以下三种等价连续雅可比形式：
   $$J(\psi,\omega) = \partial_x\psi\partial_y\omega - \partial_y\psi\partial_x\omega = \partial_x(\psi\partial_y\omega) - \partial_y(\psi\partial_x\omega) = \partial_y(\omega\partial_x\psi) - \partial_x(\omega\partial_y\psi)$$
   对应的中心差分算子 $J^{++}, J^{+\times}, J^{\times+}$ 的等权平均 $J_{\mathrm{Arakawa}} := \frac{1}{3}(J^{++} + J^{+\times} + J^{\times+})$ 在任意步长网格上同时满足离散反对称求和恒等式 $\sum_{i,j} \psi_{i,j} J_{\mathrm{Arakawa}}(\psi,\omega)_{i,j} \equiv 0$（**离散总动能守恒**）与 $\sum_{i,j} \omega_{i,j} J_{\mathrm{Arakawa}}(\psi,\omega)_{i,j} \equiv 0$（**离散总拟涡能守恒**），从而从根源上杜绝数值爆炸！

> **【思路提示】**：第 1 问利用离散正交恒等式 $\frac{1}{N}\sum_{m=0}^{N-1} e^{i(p+q-k)\frac{2\pi m}{N}} = \sum_{\ell \in \mathbb{Z}} \delta_{p+q-k,\, \ell N}$，得 $\tilde{w}_k = \sum_{p+q=k}\hat{u}_p\hat{v}_q + \sum_{\ell=\pm 1}\sum_{p+q = k + \ell N} \hat{u}_p\hat{v}_q$。要使折叠项对所有 $|k| < M$ 为空集，必须对一切 $|p| < M,\, |q| < M$ 都有 $|p + q| < N - |k|$，即 $(M-1) + (M-1) < N - (M-1) \iff 3M \le N + 2$，渐近精确界即为 $M = N/3$！第 2 问对网格双求和作离散分部移位检验对角与十字邻点互消即可。

**习题 19.7（三维 Taylor–Green 涡伪谱模拟与 BKM 准则数值诊断实验）**
在三维周期盒 $\mathbb{T}^3 = [0, 2\pi)^3$ 中，考虑经典的**三维 Taylor–Green 涡初值**（1937 年 G. I. Taylor 与 A. E. Green 为研究三维涡管拉伸破碎与湍流小尺度生成而提出的高对称基准流）：

$$\mathbf{u}_0(x_1, x_2, x_3) = \big(\sin x_1 \cos x_2 \cos x_3,\ -\cos x_1 \sin x_2 \cos x_3,\ 0\big)^\top.$$

1. 解析验证 $\nabla\cdot\mathbf{u}_0 \equiv 0$（尽管 $u_{0,3} = 0$，由于前两分量依赖 $\cos x_3$，试计算初始涡拉伸项 $(\boldsymbol{\omega}_0\cdot\nabla)\mathbf{u}_0$ 的第三分量并验证其在 $t = 0^+$ 瞬间即激发出强烈的垂向速度 $u_3 \neq 0$，打破二维平面约束！）。
2. 将 §19.4.3 的二维去混淆伪谱代码推广至三维 $N^3$ 网格（如 $N = 128$），采用投影形式 $\widehat{\partial_t\mathbf{u}}(\mathbf{k}) = -\big(\mathbf{I} - \frac{\mathbf{k}\otimes\mathbf{k}}{|\mathbf{k}|^2}\big)\widehat{(\mathbf{u}\times\boldsymbol{\omega})}(\mathbf{k})$ 推进至 $t = 3.5$。同步监测：（i）总动能 $E(t)$ 守恒精度；（ii）三维总拟涡能 $\mathcal{Z}(t) = \frac{1}{2}\|\boldsymbol{\omega}(t)\|_{L^2}^2$ 的爆发式增长；（iii）涡量峰值倒数 $\|\boldsymbol{\omega}(t)\|_{L^\infty}^{-1}$ 随时间的演化曲线，并拟合径向能谱 $E(k,t)$ 的高波数指数解析带宽度 $\delta(t)$（Sulem–Sulem–Frisch 解析条带判据：$E(k,t) \sim k^{-\alpha(t)} e^{-2\delta(t)k}$，只要 $\delta(t) > 0$ 解即实解析无奇点！），亲手体验为什么单看早期的近似线性下降极易误判有限时间奇点，而解析带宽度指数衰减却揭示了三维对称耗竭机制的微妙较量！

> **【思路提示】**：直接求旋度得 $\boldsymbol{\omega}_0 = (\cos x_1\sin x_2\sin x_3,\, \sin x_1\cos x_2\sin x_3,\, -2\cos x_1\cos x_2\cos x_3)^\top$，虽然 $u_{0,3}=0$，但压力泊松方程 $-\Delta p_0 = \operatorname{tr}((\nabla\mathbf{u}_0)^2)$ 生成含 $\cos(2x_3)$ 的压力波，瞬间在 $t > 0$ 推动全三维流动！编程时利用旋转形式 $(\mathbf{u}\cdot\nabla)\mathbf{u} = -\mathbf{u}\times\boldsymbol{\omega} + \nabla(\frac{1}{2}|\mathbf{u}|^2)$ 只需做 6 次而非 9 次三维 IFFT/FFT，并用定理 19.5 的时间积分 $\int_0^t \|\boldsymbol{\omega}(s)\|_{L^\infty}\,ds$ 实时校验网格分辨率上限（当 $\delta(t)$ 跌破网格间距 $2\pi/N$ 时即抵达谱方法可信解析视界）。
