# 第 1 章：从守恒律与变分原理到偏微分方程——连续介质的几何语言

> **“自然界这部伟大的书是用数学语言写成的，而它的字母表则是三角形、圆以及其他几何图形；没有这些几何字母，人类连一个词也读不懂。”**
> ——伽利略·伽利莱（Galileo Galilei），《试金者》（*Il Saggiatore*，1623）

打开任何一部物理学、力学、工程学乃至现代定量生物学与人工智能的文献，偏微分方程（Partial Differential Equations, PDEs）的身影无处不在：从星系旋臂的可压缩磁流体激波、激光谐振腔中的麦克斯韦电磁波、地幔深处的非均质热对流，到肥皂膜自发收缩成的极小曲面、生物体表图灵斑图的化学形态发生，乃至当代扩散生成大模型在高维像素空间中引导概率流演化的 Fokker–Planck 方程。初学者面对浩如烟海、符号各异的方程家族——拉普拉斯方程、热方程、波动方程、薛定谔方程、欧拉与 Navier–Stokes 方程、Monge–Ampère 方程、Ricci 流——往往会产生一种错觉，仿佛每一门学科都在凭空发明一套互不相干的偏导数组合。

本章作为全书的开篇基石，旨在彻底打破这种碎片化的幻觉，揭示一个统摄全局的深刻事实：**在宏观与介观连续介质尺度上，宇宙间绝大多数偏微分方程仅仅发源于两大物理母体——局部控制体上的通量守恒律（Conservation Laws），以及作用量或能量泛函的变分驻点原理（Variational Principles）。**

更进一步，当我们借助现代微分几何的显微镜——**外微分形式（Exterior Differential Forms）**与 **Hodge 星算子（Hodge Star Operator $\star$）**——重新审视这些方程时，原本纠缠在一起的偏导数将自动剥离为泾渭分明的两层结构：
1. **不依赖任何度量的纯拓扑结构**：诸如“穿过闭合曲面的净通量等于内部源的变化率”“无旋场的环量为零”“旋度场的散度为零”，它们由外微分算子 $d$ 与幂零律 $d^2 = 0$ 掌管，即使把空间像橡皮泥一样任意光滑揉捏拉伸也毫发无损；
2. **依赖空间几何标尺与微观材料物理的本构结构**：诸如傅里叶热传导定律、胡克弹性定律、真空与晶体中的电磁介电关系，它们由黎曼/洛伦兹度量 $g$ 及其诱导的 Hodge 星算子 $\star$ 掌管，负责将“沿曲线测量的强度量”正交翻转为“跨曲面穿流的通量”，从而决定方程究竟表现为椭圆平衡、抛物耗散还是双曲波动。

最后，在动手求解任何一个具体的偏微分方程之前，我们还将锻造一把无需解方程即可洞察解的渐近骨架的几何利器——**量纲分析与李群标度变换（Scaling Symmetry Groups）**，亲眼见证如何仅凭几行代数对称性推理，重现英国力学大师 G. I. Taylor 从公开照片推算 1945 年人类首次核试验绝密当量的科学传奇。

---

## 1.1 控制体通量平衡与连续介质假设：从积分守恒到局部偏微分方程

### 1.1.1 物理现场：连续介质假设与守恒量的宏观账本

真实物质在埃米（$10^{-10}\ \mathrm{m}$）尺度上是由离散的原子、分子或等离子体带电粒子组成的，粒子之间充满了真空与剧烈的热涨落碰撞。如果我们执意追踪一杯水中 $10^{25}$ 个水分子各自的牛顿运动轨迹，不仅计算上永无可能，还会淹没在毫无宏观意义的微观热噪声之中。

**连续介质假设（Continuum Hypothesis）**完成了一次伟大的尺度跃迁：只要我们考察的宏观特征尺度 $L$ 远大于微观分子平均自由程 $\ell_{\mathrm{mfp}}$（即无量纲 Knudsen 数 $\mathrm{Kn} = \ell_{\mathrm{mfp}} / L \ll 1$；当 $\mathrm{Kn} \gtrsim 1$ 如稀薄高空大气时，流体力学让位于第 28 章的 Boltzmann 动理学方程），我们就可以围绕每个空间几何点 $x \in \Omega \subset \mathbb{R}^n$ 取一个宏观无穷小、微观却包含亿万个粒子的代表性体积元（Representative Elementary Volume），将离散粒子的质量、动量、热能或电荷平滑平均为定义在开区域 $\Omega \subset \mathbb{R}^n$ 与时间区间 $I \subset \mathbb{R}$ 上的场函数。

在连续介质的世界里，描述任何一种广延物理量（Extensive Quantity，如质量、内能、电荷、化学溶质摩尔数）的演化，只需要在账本上登记三个基本场量——**密度-通量-源项三元组 $(\rho, \mathbf{J}, S)$**：
- **体密度（Volumetric Density）$\rho(x, t) \in \mathbb{R}$**：单位空间体积内储存的物理量（国际单位制量纲 $[\text{物理量}]\cdot L^{-n}$）；
- **通量矢量场（Flux Vector Field）$\mathbf{J}(x, t) \in \mathbb{R}^n$**：单位时间内穿过垂直于流动方向的单位面积的物理量（量纲 $[\text{物理量}]\cdot L^{-(n-1)} T^{-1}$），其方向指向物理量宏观输运的方向；
- **体源汇率（Volumetric Source/Sink Rate）$S(x, t) \in \mathbb{R}$**：由于内部化学反应、放射性衰变、焦耳发热或外场注入，在单位时间、单位体积内净生成（$S > 0$）或净消耗（$S < 0$）的物理量（量纲 $[\text{物理量}]\cdot L^{-n} T^{-1}$）。

要写下这三者之间的收支平衡方程，物理学提供了两种既对立又统一的几何观察视角：**欧拉空间固定视角**与**拉格朗日随体运动视角**。

---

### 1.1.2 欧拉固定控制体与拉格朗日随体视角：雷诺输运几何

设 $\Omega \subset \mathbb{R}^n$ 为连续介质占据的空间区域。第一种方式是模仿站在桥头观测河水流速的水文工程师，在空间中划定一块**位置与形状不随时间改变的固定控制体（Eulerian Control Volume）**$\mathcal{U} \Subset \Omega$，其边界 $\partial\mathcal{U}$ 为分片光滑闭合超曲面，在边界每一点处单位**外法向**记为 $\boldsymbol{\nu}(x)$（本书全局严格以 $\boldsymbol{\nu}$ 表示单位外法向量，保留 $n$ 专指空间维数）。

在时刻 $t$，控制体 $\mathcal{U}$ 内部储存的物理量总和为积分 $\int_{\mathcal{U}} \rho(x, t)\,dx$。在边界 $\partial\mathcal{U}$ 的面积微元 $dS(x)$ 上，由于 $\boldsymbol{\nu}(x)$ 指向控制体**外部**，内积 $\mathbf{J}(x, t)\cdot\boldsymbol{\nu}(x)\,dS(x)$ 度量的恰恰是单位时间内从该微元**流出**控制体 $\mathcal{U}$ 的净速率：当 $\mathbf{J}$ 与外法向 $\boldsymbol{\nu}$ 夹角为锐角时，$\mathbf{J}\cdot\boldsymbol{\nu} > 0$ 代表流失；夹角为钝角时，$\mathbf{J}\cdot\boldsymbol{\nu} < 0$ 代表流入。因此，“控制体内总量的瞬时增长率 = 内部源项净生成率 $-$ 跨边界净流出率”直接写为**欧拉积分守恒律**：

$$\frac{d}{dt} \int_{\mathcal{U}} \rho(x, t)\,dx = -\int_{\partial\mathcal{U}} \mathbf{J}(x, t)\cdot\boldsymbol{\nu}(x)\,dS(x) + \int_{\mathcal{U}} S(x, t)\,dx \tag{1.1}$$

第二种方式则是模仿随波逐流的漂流瓶，追踪同一团物质微元在流场中的变形与迁徙——这便是**拉格朗日随体视角（Lagrangian Material Perspective）**。设连续介质具有宏观运动速度场 $\mathbf{v}(x, t) \in C^1(\Omega \times I; \mathbb{R}^n)$。初始时刻 $t = 0$ 位于物质坐标（标签坐标）$X \in \Omega$ 处的流体质点，在时刻 $t$ 运动到空间位置 $x = \Phi_t(X)$，由如下常微分方程初值问题决定：

$$\frac{\partial}{\partial t}\Phi_t(X) = \mathbf{v}(\Phi_t(X), t), \qquad \Phi_0(X) = X.$$

映射族 $\{\Phi_t\}_{t \in I}$ 称为速度场 $\mathbf{v}$ 生成的**流映射（Flow Map）**。根据常微分方程解对初值的光滑依赖性，只要 $\mathbf{v} \in C^1$，在局部时间区间内 $\Phi_t$ 是局部微分同胚，其雅可比矩阵 $D\Phi_t(X) = \left(\frac{\partial \Phi_t^i(X)}{\partial X_j}\right)_{1\le i,j\le n}$ 在 $t=0$ 处为单位阵 $I_n$，因而雅可比行列式 $J(X, t) := \det D\Phi_t(X)$ 连续保持严格正值 $J(X, t) > 0$。

一团在 $t=0$ 时占据区域 $\mathcal{U}_0$ 的物质，到时刻 $t$ 时演化为随体运动区域 $\mathcal{U}_t = \Phi_t(\mathcal{U}_0)$。当我们对随体移动且不断膨胀扭曲的积分 $\frac{d}{dt}\int_{\mathcal{U}_t} f(x, t)\,dx$ 求导时，导数算子不能简单穿过积分号，因为积分域 $\mathcal{U}_t$ 本身正在随时间膨胀或压缩！解开这一几何耦合的钥匙，是流映射体积微元的著名膨胀公式。

**引理 1.1（Liouville–Euler 体积雅可比演化公式）** 设速度场 $\mathbf{v} \in C^1(\Omega \times I; \mathbb{R}^n)$ 生成光滑流映射 $\Phi_t$，记体积伸缩率 $J(X, t) = \det D\Phi_t(X)$。则对任意物质点 $X$，有：

$$\frac{\partial}{\partial t} J(X, t) = \left(\nabla\cdot\mathbf{v}\right)(\Phi_t(X), t)\, J(X, t), \qquad J(X, 0) = 1. \tag{1.2}$$

> **【证明几何策略】** 雅可比行列式 $J(X,t)$ 度量的是无穷小平行六面体物质微元经过流映射推前后的有向体积倍率。在无穷小时间步 $\Delta t$ 内，映射从 $\Phi_t$ 推进到 $\Phi_{t+\Delta t}(x) = x + \Delta t\,\mathbf{v}(x,t) + O(\Delta t^2)$，切空间上的线性变换复合了 $I_n + \Delta t\,D\mathbf{v}(x,t) + O(\Delta t^2)$。线性代数告诉我们，$\det(I_n + \Delta t\,M) = 1 + \Delta t\,\operatorname{tr}(M) + O(\Delta t^2)$：微元沿各个正交轴的边长伸缩率之和（即速度梯度矩阵的迹 $\operatorname{tr}(D\mathbf{v}) = \nabla\cdot\mathbf{v}$）恰恰决定了体积的一阶相对变化率！

**证明** 记矩阵值函数 $A(t) = D_X \Phi_t(X)$。利用行列式关于矩阵元素的余子式展开微分恒等式 $\frac{d}{dt}\det A(t) = (\det A(t))\operatorname{tr}\!\left(A(t)^{-1}\dot{A}(t)\right)$，我们对流方程 $\partial_t \Phi_t(X) = \mathbf{v}(\Phi_t(X), t)$ 关于物质坐标 $X$ 求空间导数，交换混合偏导数次序并通过链式法则得：

$$\dot{A}(t) = D_X\big(\mathbf{v}(\Phi_t(X), t)\big) = (D_x\mathbf{v})(\Phi_t(X), t)\, D_X\Phi_t(X) = (D_x\mathbf{v})(\Phi_t(X), t)\, A(t).$$

由于在局部存续时间内 $J(X, t) = \det A(t) > 0$，$A(t)$ 可逆，右乘 $A(t)^{-1}$ 得 $\dot{A}(t) A(t)^{-1} = (D_x\mathbf{v})(\Phi_t(X), t)$。利用矩阵迹的循环不变性 $\operatorname{tr}(A^{-1}\dot{A}) = \operatorname{tr}(\dot{A}A^{-1})$，立得：

$$\frac{\partial}{\partial t} J(X, t) = J(X, t)\,\operatorname{tr}\!\big((D_x\mathbf{v})(\Phi_t(X), t)\big) = \left(\sum_{i=1}^n \frac{\partial v_i}{\partial x_i}\right)(\Phi_t(X), t)\, J(X, t),$$

此即式 (1.2)。$\blacksquare$

> **【几何透视】** 引理 1.1 为“散度”（Divergence $\nabla\cdot\mathbf{v}$）赋予了最纯粹的几何定义：散度就是流映射在每一点处的**瞬时对数体积膨胀率** $\nabla\cdot\mathbf{v} = \left.\frac{d}{ds}\right|_{s=0} \ln \det D\Phi_{t+s}\circ\Phi_t^{-1}$。特别地，**不可压缩流体**（第 19 章欧拉方程与第 20 章 Navier–Stokes 方程的主角）满足保体积条件 $J(X, t) \equiv 1$，这与速度场处处无散 $\nabla\cdot\mathbf{v} \equiv 0$ 完全等价！

有了引理 1.1，随体运动积分的求导难题迎刃而解。

**定理 1.1（雷诺输运定理，Reynolds Transport Theorem）** 设 $\mathcal{U}_t = \Phi_t(\mathcal{U}_0)$ 为随速度场 $\mathbf{v} \in C^1$ 演化的有界光滑随体区域，$f \in C^1(\Omega \times I)$ 为任意光滑标量场。则随体总量对时间的变化率满足：

$$\frac{d}{dt}\int_{\mathcal{U}_t} f(x, t)\,dx = \int_{\mathcal{U}_t} \big(\partial_t f + \nabla\cdot(f\mathbf{v})\big)\,dx = \int_{\mathcal{U}_t} \partial_t f(x, t)\,dx + \int_{\partial\mathcal{U}_t} f(x, t)\,\mathbf{v}(x, t)\cdot\boldsymbol{\nu}(x)\,dS(x). \tag{1.3}$$

**证明** 利用流映射变量替换 $x = \Phi_t(X)$，将随时间变化的积分域 $\mathcal{U}_t$ 拉回（Pullback）到静止不变的初始参考域 $\mathcal{U}_0$ 上。由于 $J(X, t) = \det D\Phi_t(X) > 0$，多元积分换元公式给出：

$$\int_{\mathcal{U}_t} f(x, t)\,dx = \int_{\mathcal{U}_0} f(\Phi_t(X), t)\, J(X, t)\,dX.$$

现在积分区域 $\mathcal{U}_0$ 与时间 $t$ 无关！由被积函数的连续可微性，时间导数可以合法移入积分号内，结合乘积求导法则、复合函数链式法则与引理 1.1 的式 (1.2)，计算如下：

$$\begin{aligned}
\frac{d}{dt}\int_{\mathcal{U}_t} f(x, t)\,dx &= \int_{\mathcal{U}_0} \left[\frac{\partial}{\partial t}\big(f(\Phi_t(X), t)\big)\,J(X, t) + f(\Phi_t(X), t)\,\frac{\partial J(X, t)}{\partial t}\right] dX \\
&= \int_{\mathcal{U}_0} \Big[\big(\partial_t f + \mathbf{v}\cdot\nabla f\big)(\Phi_t(X), t) + f(\Phi_t(X), t)(\nabla\cdot\mathbf{v})(\Phi_t(X), t)\Big] J(X, t)\,dX \\
&= \int_{\mathcal{U}_0} \big(\partial_t f + \nabla\cdot(f\mathbf{v})\big)(\Phi_t(X), t)\, J(X, t)\,dX.
\end{aligned}$$

最后再用逆映射 $X = \Phi_t^{-1}(x)$ 将积分推前（Pushforward）回当前空间区域 $\mathcal{U}_t$，即得式 (1.3) 第一个等号；再对空间散度项 $\nabla\cdot(f\mathbf{v})$ 应用高斯散度定理，立得第二个等号。$\blacksquare$

观察式 (1.3) 最右端的两项，其几何图像跃然纸上：随体区域内总量的变化，等于**瞬间冻结边界时内部密度的原地变化率** $\int_{\mathcal{U}_t}\partial_t f\,dx$，加上**运动边界 $\partial\mathcal{U}_t$ 以法向速度 $\mathbf{v}\cdot\boldsymbol{\nu}$ 向外扩张扫掠新空间所吞入的物理量** $\int_{\partial\mathcal{U}_t} f(\mathbf{v}\cdot\boldsymbol{\nu})\,dS$！如果该物理量正是无源流体自身的质量密度 $\rho$（即同一团流体质点总质量永恒不变，$\frac{d}{dt}\int_{\mathcal{U}_t}\rho\,dx = 0$），对比欧拉固定控制体式 (1.1)，立即看出纯随体对流输运的通量正是 $\mathbf{J}_{\mathrm{adv}} = \rho\mathbf{v}$。而在真实连续介质中，即便跨过随体移动的物质界面 $\partial\mathcal{U}_t$，分子热运动或电磁相互作用依然会产生额外的非对流微观扩散/传导通量 $\mathbf{J}_{\mathrm{diff}}$，从而总欧拉通量分解为 $\mathbf{J} = \rho\mathbf{v} + \mathbf{J}_{\mathrm{diff}}$。

---

### 1.1.3 光滑性假设下的局部化过渡与激波弱解伏笔

回到普遍适用的欧拉固定控制体账本式 (1.1)。注意式 (1.1) 对任意形状的检验子区域 $\mathcal{U} \Subset \Omega$ 均成立。要将这个积分恒等式转化为逐点成立的偏微分方程，我们必须额外引入一个分析上绝非平凡的假设——**场量的经典光滑性假设**。

**命题 1.1（从积分守恒律到局部偏微分方程）** 设密度 $\rho \in C^1(\Omega \times I)$，通量场 $\mathbf{J} \in C^1(\Omega \times I; \mathbb{R}^n)$，源项 $S \in C^0(\Omega \times I)$。则欧拉积分守恒律 (1.1) 对一切具有分片光滑边界的有界开子集 $\mathcal{U} \Subset \Omega$ 成立，当且仅当 $(\rho, \mathbf{J}, S)$ 在 $\Omega \times I$ 内逐点满足如下一阶**局部守恒型偏微分方程**：

$$\partial_t \rho(x, t) + \nabla\cdot\mathbf{J}(x, t) = S(x, t). \tag{1.4}$$

**证明** 充分性只需将式 (1.4) 在固定控制体 $\mathcal{U}$ 上积分并对 $\nabla\cdot\mathbf{J}$ 使用高斯散度定理即得式 (1.1)。下证必要性（局部化收缩引理）：因 $\mathcal{U}$ 固定且 $\rho \in C^1$，$\frac{d}{dt}\int_{\mathcal{U}} \rho(x,t)\,dx = \int_{\mathcal{U}} \partial_t\rho(x,t)\,dx$；又因 $\mathbf{J} \in C^1$，高斯散度定理给出 $\int_{\partial\mathcal{U}}\mathbf{J}\cdot\boldsymbol{\nu}\,dS = \int_{\mathcal{U}}\nabla\cdot\mathbf{J}\,dx$。移项合并后，对一切 $\mathcal{U} \Subset \Omega$ 有：

$$\int_{\mathcal{U}} \big(\partial_t\rho + \nabla\cdot\mathbf{J} - S\big)(x, t)\,dx = 0.$$

假设存在某一点 $(x_0, t_0) \in \Omega \times I$ 使得连续函数 $R(x, t) := (\partial_t\rho + \nabla\cdot\mathbf{J} - S)(x, t) \neq 0$，不妨设 $R(x_0, t_0) = 2\delta > 0$。由 $R$ 的连续性，存在充分小的欧氏开球 $\mathcal{U} = B(x_0, r) \Subset \Omega$，使得对一切 $x \in B(x_0, r)$ 均有 $R(x, t_0) \ge \delta > 0$。于是 $\int_{B(x_0, r)} R(x, t_0)\,dx \ge \delta |B(x_0, r)| > 0$，与上述积分为零矛盾！故必有 $R(x, t) \equiv 0$。$\blacksquare$

![图 1.1：欧拉固定控制体通量平衡与拉格朗日随体流映射的几何对偶](./img/fig_1_1.png)

*图 1.1 欧拉固定控制体与拉格朗日随体输运的几何对偶。(a) 空间固定控制体 $\mathcal{U}$ 上的收支账本：物理量变化率由内部源项 $S$ 与穿过边界 $\partial\mathcal{U}$ 的外法向通量 $\mathbf{J}\cdot\boldsymbol{\nu}$ 共同决定；(b) 拉格朗日流映射 $\Phi_t$ 推动物质域演化的雷诺输运机制：无穷小时间 $dt$ 内随体边界向外扩张扫掠出的薄壳体积恰好等于 $(\mathbf{v}\cdot\boldsymbol{\nu})\,dt\,dS$，局部体积膨胀率由散度 $\nabla\cdot\mathbf{v}$ 控制。*

> **【物理洞察：当光滑性崩塌时，谁才是更根本的自然律？】**
> 请格外留意命题 1.1 证明中两处依赖 $C^1$ 光滑性的环节：高斯散度定理与连续余项收缩极限。在超音速战斗机前方的空气**激波（Shock Wave）**、水坝决口的**水跃**或高速公路连环急刹形成的**交通堵塞锋面**上，气体密度、压强与车流密度在几微米或几米的极窄层内发生剧烈阶跃跳变——在宏观连续极限下，$\rho(x,t)$ 与 $\mathbf{J}(x,t)$ 出现跨曲面间断，偏导数 $\partial_t\rho$ 与 $\nabla\cdot\mathbf{J}$ 在间断面上根本不存在，局部偏微分方程 (1.4) 在经典意义下彻底失效！
> 然而，**积分守恒律 (1.1) 依然坚不可摧**，因为它是没有任何可微性前提的基本物理收支账本！在第 2 章 §2.4（特征投影折叠与梯度灾变）、第 10 章 §10.2（跨曲面跳跃公式）以及第 14 章 §14.1（弱解与 Rankine–Hugoniot 跳跃条件）中我们将看到，正是把式 (1.1) 贴紧间断面两侧压扁取极限（或乘光滑检验函数分部积分构造分布弱解），直接裁定出了激波在空间中推进的精确几何速度。**积分守恒律是母体，局部 PDE 只是它在光滑疆域内的微分投影。**

---

### 1.1.4 封闭未定系统的物理钥匙：本构关系如何重塑方程阶数与几何类型

审视局部守恒律 $\partial_t\rho + \nabla\cdot\mathbf{J} = S$：这是一个单独的标量方程，却包含了 $1 + n$ 个未知函数 $(\rho, J_1, \dots, J_n)$！单凭守恒律本身，系统是严重**欠定（Underdetermined）**的——账本只规定了“进出平衡”，却没有规定物质在特定梯度或外力驱动下“愿意流多快”。

为了封闭方程组，必须引入反映特定介质微观物理机制的经验或统计力学定律——**本构关系（Constitutive Relations）**，将未知的通量 $\mathbf{J}$ 表述为状态变量 $\rho$（或温度、电势、位移 $u$）及其偏导数的函数。令人惊叹的是，同一条一阶守恒律式 (1.4)，一旦嫁接上不同机制的本构关系，便立即演化出性格迥异的三大偏微分方程王朝：

1. **纯对流与运动学非线性本构 $\implies$ 一阶双曲输运与守恒律**
   若溶质微粒完全随已知背景流场 $\mathbf{v}(x,t)$ 漂移且无分子扩散，本构律为 $\mathbf{J} = \rho\mathbf{v}$，代入式 (1.4) 得一阶线性输运方程 $\partial_t\rho + \nabla\cdot(\rho\mathbf{v}) = S$（第 2 章 §2.1）。而在单车道高速公路宏观车流模型（Lighthill–Whitham–Richards 模型）中，司机根据前方车辆疏密即时调整车速 $\mathbf{v} = v(\rho)\mathbf{e}_1$（车越密开越慢），通量成为密度的非线性函数 $J(\rho) = \rho v(\rho)$，式 (1.4) 立即闭合为一阶拟线性标量守恒律 $\partial_t\rho + J'(\rho)\partial_x\rho = 0$（第 2 章 §2.3 与第 14 章），孕育出稀疏波与激波奇观。

2. **耗散梯度响应本构（Fourier / Fick / Ohm / Darcy 定律）$\implies$ 二阶抛物扩散与椭圆稳态方程**
   在固体导热中，内能密度与温度 $u(x,t)$ 成正比：$\rho(x,t) = c_p \rho_m u(x,t)$（$c_p$ 为比热容，$\rho_m$ 为质量密度）。1822 年傅里叶（Joseph Fourier）指出，热通量正比于温度梯度的**负值**：
   $$\mathbf{J}(x, t) = -A(x)\nabla u(x, t) \quad \text{（各向同性均匀介质中 }\mathbf{J} = -k_{\mathrm{th}}\nabla u\text{）}, \tag{1.5}$$
   其中热导率张量 $A(x) = (a_{ij}(x))_{1\le i,j\le n}$ 为对称正定矩阵（$\sum_{i,j} a_{ij}(x)\xi_i\xi_j \ge \theta |\xi|^2 > 0$）。式 (1.5) 前方的**负号**绝非无关紧要的约定，它是**热力学第二定律**的数学烙印：热量永远自发从高温区流向低温区（逆梯度下山！）。将式 (1.5) 代入守恒律 (1.4)，一阶导数瞬间升阶为二阶散度型**抛物热传导方程**（第 6 章）：
   $$c_p\rho_m \partial_t u - \nabla\cdot\big(A(x)\nabla u\big) = S(x, t) \quad \xrightarrow{\text{均匀各向同性 }\kappa = \frac{k_{\mathrm{th}}}{c_p\rho_m}} \quad \partial_t u - \kappa\Delta u = f(x, t). \tag{1.6}$$
   倘若把负号误写为正号，我们将得到恶名昭彰、高频误差在任意短时间内指数爆炸的逆向热方程（第 6 章 §6.2）。同理，分子浓度扩散遵循 **Fick 定律** $\mathbf{J} = -D\nabla c$，多孔岩层渗流遵循 **Darcy 定律** $\mathbf{J} = -\frac{K}{\mu}\nabla p$，导电介质稳态电流（$\partial_t\rho_e = 0$）遵循 **Ohm 定律** $\mathbf{J} = -\sigma(x)\nabla u$；当系统达到不随时间演化的定常平衡态（$\partial_t u = 0$）时，式 (1.6) 退化为二阶**椭圆型泊松/散度方程** $-\nabla\cdot(A(x)\nabla u) = S(x)$（第 5 章与第 12 章 §12.2）。

3. **弹性恢复力与惯性耦合本构（Hooke 定律 + 牛顿动量守恒）$\implies$ 二阶双曲波动方程**
   考察一根沿 $x$ 轴放置、线密度为 $\rho_0$、杨氏模量为 $E$ 的细长弹性杆纵振动，记截面纵向位移为 $u(x,t)$。这里的守恒量是**纵向动量密度** $p(x,t) = \rho_0 \partial_t u(x,t)$，而跨越截面的动量通量正是左段对右段的压应力 $J_p = -\sigma(x,t)$。**胡克定律（Hooke's Law）**指出拉应力正比于局部应变（伸长率）：$\sigma(x,t) = E\,\partial_x u(x,t)$。代入动量守恒律 $\partial_t p + \partial_x J_p = F_{\mathrm{ext}}$，立即长出含二阶时间导数的**双曲波动方程**（第 7 章）：
   $$\rho_0 \partial_t^2 u - \partial_x\big(E\,\partial_x u\big) = F_{\mathrm{ext}} \quad \xrightarrow{c = \sqrt{E/\rho_0}\text{ 常数}} \quad \Box u := \partial_t^2 u - c^2 \partial_x^2 u = f(x,t). \tag{1.7}$$
   在这里，时间二阶惯性项 $\partial_t^2 u$ 与空间恢复刚度项 $-c^2\Delta u$ 异号对峙，能量不再像热传导那样耗散归零，而是以特征波速 $c = \sqrt{E/\rho_0}$ 在动能与弹性势能之间往复无损传递。

---

## 1.2 微分形式与广义 Stokes 定理：梯度、旋度与散度的几何大一统

### 1.2.1 几何发问：三维矢量微积分背后的“巧合”与错位

在传统三维欧氏空间 $\mathbb{R}^3$ 的矢量分析课程中，我们学过三个一阶微分算子——标量场的梯度 $\nabla u$、矢量场的旋度 $\nabla\times\mathbf{A}$ 与矢量场的散度 $\nabla\cdot\mathbf{B}$，并背诵过两条著名的零恒等式：

$$\nabla\times(\nabla u) = \mathbf{0}, \qquad \nabla\cdot(\nabla\times\mathbf{A}) = 0, \tag{1.8}$$

以及三大积分定理——曲线上的牛顿-莱布尼茨势差公式、曲面上的开尔文-斯托克斯环量定理、体区域上的高斯散度定理。然而，只要稍微跳出 $\mathbb{R}^3$ 的舒适区，一连串尖锐的几何疑问便接踵而至：
- 为什么式 (1.8) 中两个看似风马牛不相及的算子复合——“旋度套梯度”与“散度套旋度”——全都恒等于零？它们背后是否藏着同一个更基本的算子？
- 到了四维闵可夫斯基时空 $\mathbb{R}^{1,3}$ 或一般 $n$ 维弯曲流形 $M^n$ 上，“叉乘”与“三维旋度矢量”瞬间灰飞烟灭（因为 $n$ 维空间中反对称二阶张量有 $\binom{n}{2} = \frac{n(n-1)}{2}$ 个独立分量，唯独在 $n=3$ 时恰好 $\binom{3}{2} = 3 = n$！），法拉第电磁感应定律与涡量动力学该如何书写？
- 更深一层：计算电场沿导线做功 $\int_\gamma \mathbf{E}\cdot d\mathbf{x}$ 与计算磁感应强度穿过线圈磁通量 $\int_\Sigma \mathbf{B}\cdot\boldsymbol{\nu}\,dS$ 时，传统写法都借用了欧氏点积 $\cdot$ 和单位法向量 $\boldsymbol{\nu}$。可是法拉第电磁感应定律 $\mathcal{E} = -\frac{d\Phi_B}{dt}$ 只关心穿过线圈回路的磁力线根数——哪怕线圈所在的橡胶薄膜被随意拉长扭曲、不赋予任何距离和角度测量标准，磁力线根数依然清晰可数！为什么一个纯粹数根数的拓扑积分，在矢量分析里却被迫写进依赖度量的点积与法向量？

埃利·嘉当（Élie Cartan）在 20 世纪初创立的**外微分形式（Exterior Differential Forms）**一举廓清了这团迷雾：**传统三维矢量分析把本质上截然不同的四种几何测量对象，强行塞进了“标量”和“矢量”两个狭小的抽屉里。**

---

### 1.2.2 流形上的 $k$-微分形式：天生为积分而生的几何测量仪

设 $M$ 为 $n$ 维光滑流形（初学者可先将其想象为开集 $\Omega \subset \mathbb{R}^n$ 或高维空间中的光滑弯曲曲面）。在每一点 $x \in M$，切空间 $T_x M$ 由切向量（无穷小位移箭头 $v = \sum_{i=1}^n v^i \frac{\partial}{\partial x^i}$）张成；其对偶空间——**余切空间（Cotangent Space）**$T_x^* M$ 则由吃进切向量、吐出实数的线性泛函张成，自然基底记为 $\{dx^1, \dots, dx^n\}$，满足对偶配对 $dx^i\!\left(\frac{\partial}{\partial x^j}\right) = \delta^i_j$。

**定义 1.1（外代数与光滑 $k$-微分形式）** 流形 $M$ 上的一个光滑 **$k$-微分形式（$k$-form，$0 \le k \le n$）**$\omega \in \Omega^k(M)$，是在每一点 $x \in M$ 光滑指定一个作用在 $T_x M \times \cdots \times T_x M$（$k$ 个切向量）上的**全反对称 $k$-重线性映射** $\omega_x \in \Lambda^k T_x^* M$：交换任意两个输入切向量的位置，$\omega_x(v_1, \dots, v_k)$ 立即反号。在局部坐标 $(x^1, \dots, x^n)$ 下，利用反对称**楔积（Wedge Product $\wedge$）**，$\omega$ 唯一展开为严格递增指标和：

$$\omega = \sum_{1 \le i_1 < i_2 < \cdots < i_k \le n} \omega_{i_1 \dots i_k}(x)\, dx^{i_1} \wedge dx^{i_2} \wedge \cdots \wedge dx^{i_k}, \qquad \dim \Lambda^k T_x^* M = \binom{n}{k}. \tag{1.9}$$

楔积满足分次反交换律（Graded Anti-commutativity）：若 $\alpha \in \Omega^k(M),\ \beta \in \Omega^\ell(M)$，则

$$\alpha \wedge \beta = (-1)^{k\ell}\, \beta \wedge \alpha. \tag{1.10}$$

特别地，对任意 1-形式 $\alpha \in \Omega^1(M)$，必有 $dx^i \wedge dx^j = -dx^j \wedge dx^i$ 及 $dx^i \wedge dx^i = 0$；当 $k > n$ 时，由鸽巢原理必有两个坐标指标重复，故 $\Omega^k(M) = \{0\}\ (k > n)$。

以物理直觉最丰沛的三维空间 $\mathbb{R}^3$ 为例，四阶微分形式各自拥有鲜活的几何面貌与专属积分维度：
1. **0-形式 $f \in \Omega^0(\mathbb{R}^3)$（维数 $\binom{3}{0}=1$）**：普通光滑标量函数 $f(x)$（如温度、静电势、气压）。它作用在 0 维有向流形（带正负权重的离散点集 $\sum c_a \{p_a\}$）上，测量点值差 $f(q) - f(p)$。
2. **1-形式 $\alpha = \alpha_1 dx^1 + \alpha_2 dx^2 + \alpha_3 dx^3 \in \Omega^1(\mathbb{R}^3)$（维数 $\binom{3}{1}=3$）**：在几何上，余切向量 $\alpha_x$ 并非一根箭头，而是切空间中**一叠有向平行等值薄片（Laminae / Stacks of Hyperplanes）**——薄片越密表示场越强。当一条有向光滑曲线 $\gamma: [a,b] \to M$ 穿过这叠薄片时，线积分
   $$\int_\gamma \alpha := \int_a^b \alpha_{\gamma(s)}\big(\dot{\gamma}(s)\big)\,ds = \int_a^b \sum_{i=1}^n \alpha_i(\gamma(s))\frac{d\gamma^i}{ds}\,ds$$
   纯粹是在**数曲线 $\gamma$ 净刺穿了多少层等值薄片**！电场强度 1-形式 $E = E_1 dx^1 + E_2 dx^2 + E_3 dx^3$（线积分为电动势做功）与热力学微分功都原生居住在 $\Omega^1$ 中，根本不需要任何度量点积。
3. **2-形式 $\beta = B_1 dx^2\wedge dx^3 + B_2 dx^3\wedge dx^1 + B_3 dx^1\wedge dx^2 \in \Omega^2(\mathbb{R}^3)$（维数 $\binom{3}{2}=3$）**：在几何上，2-形式由两组交叉薄片编织成**一束有向蜂窝通量细管（Flux Tubes）**。当一张有向二维曲面 $\Sigma$（参数化为 $\Psi: D \subset \mathbb{R}^2 \to \mathbb{R}^3$，参数 $(u,v)$ 与曲面定向一致）横截这束细管时，面积分
   $$\int_\Sigma \beta := \iint_D \beta_{\Psi(u,v)}\!\left(\frac{\partial\Psi}{\partial u}, \frac{\partial\Psi}{\partial v}\right) du\,dv = \iint_D \left[B_1 \frac{\partial(x^2,x^3)}{\partial(u,v)} + B_2 \frac{\partial(x^3,x^1)}{\partial(u,v)} + B_3 \frac{\partial(x^1,x^2)}{\partial(u,v)}\right] du\,dv$$
   纯粹是在**数穿过有向曲面 $\Sigma$ 的蜂窝通量管净根数**！磁感应强度 $B$、流体通量面形式、力学角动量与辛几何面积形式 $\omega = dp \wedge dq$（第 3 章 §3.3）原生都是 2-形式，而不是真矢量（在空间镜面反射 $x \mapsto -x$ 下，磁场的行为与叉乘双矢量一致，传统物理称之为“轴矢量/赝矢量”，其真身正是 2-形式！）。
4. **3-形式 $\mu = \rho(x)\,dx^1\wedge dx^2\wedge dx^3 \in \Omega^3(\mathbb{R}^3)$（维数 $\binom{3}{3}=1$）**：三维空间中的满维（Top-dimensional）有向体积密度形式，由三组薄片切割成无穷小有向晶格盒子，天然在三维有向控制体 $\mathcal{U}$ 上积分给出总电荷或总质量 $\int_{\mathcal{U}} \mu$。

更重要的是，微分形式拥有切向量场梦寐以求的逆变函子良性质——**光滑拉回（Pullback）**：只要给定任意光滑映射 $\Phi: N \to M$（哪怕 $\dim N \neq \dim M$，映射不可逆甚至退化！），$M$ 上的任意 $k$-形式 $\omega \in \Omega^k(M)$ 都能自然拉回为 $N$ 上的 $k$-形式 $\Phi^*\omega \in \Omega^k(N)$，定义为 $(\Phi^*\omega)_y(w_1, \dots, w_k) := \omega_{\Phi(y)}(d\Phi_y(w_1), \dots, d\Phi_y(w_k))$，且严格保持楔积 $\Phi^*(\alpha\wedge\beta) = (\Phi^*\alpha)\wedge(\Phi^*\beta)$。

---

### 1.2.3 外微分算子 $d$ 与幂零铁律 $d^2 = 0$

现在，我们用唯一一个纯拓扑微分算子统摄梯度、旋度与散度。

**定义 1.2（外微分算子 Exterior Derivative）** 在光滑流形 $M$ 上，存在唯一一族实线性算子 $d: \Omega^k(M) \to \Omega^{k+1}(M)\ (k \ge 0)$，满足以下四条公理：
1. **0-形式全微分**：对任意光滑函数 $f \in \Omega^0(M)$，$df \in \Omega^1(M)$ 为其全微分 $df(v) = v(f)$，局部坐标下 $df = \sum_{i=1}^n \frac{\partial f}{\partial x^i}\,dx^i$；
2. **分次莱布尼茨法则（Graded Leibniz Rule）**：对 $\alpha \in \Omega^k(M),\ \beta \in \Omega^\ell(M)$，
   $$d(\alpha \wedge \beta) = (d\alpha) \wedge \beta + (-1)^k\, \alpha \wedge (d\beta); \tag{1.11}$$
3. **幂零性（Nilpotency / Poincaré 引理正命题）**：对一切光滑微分形式 $\omega$，连续作用两次外微分恒等于零：
   $$d^2 \omega = d(d\omega) \equiv 0; \tag{1.12}$$
4. **自然性（与拉回可交换）**：对任意光滑映射 $\Phi: N \to M$，$\Phi^*(d\omega) = d(\Phi^*\omega)$。

在局部坐标 $(x^1, \dots, x^n)$ 下，由上述公理立即唯一确定 $d$ 对式 (1.9) 的显式计算公式（假设系数 $\omega_{i_1\dots i_k} \in C^1$）：

$$d\omega = \sum_{1 \le i_1 < \cdots < i_k \le n} \sum_{j=1}^n \frac{\partial \omega_{i_1 \dots i_k}}{\partial x^j}\, dx^j \wedge dx^{i_1} \wedge \cdots \wedge dx^{i_k}.$$

为什么对任意 $C^2$ 微分形式必有 $d^2\omega = 0$？代数上只需看一步计算：再求一次外微分将冒出二重和 $\sum_{m=1}^n \sum_{j=1}^n \frac{\partial^2 \omega_I}{\partial x^m \partial x^j}\, dx^m \wedge dx^j \wedge dx^I$。根据二阶连续可微函数混合偏导数的对称性（Clairaut–Schwarz 定理），$\frac{\partial^2 \omega_I}{\partial x^m \partial x^j}$ 关于指标 $(m, j)$ **完全对称**；而楔积因子 $dx^m \wedge dx^j = -dx^j \wedge dx^m$ 关于 $(m, j)$ **完全反对称**！对称张量与反对称张量缩并求和，正负两两精确抵消，结果恒为零！

让我们在三维空间 $\mathbb{R}^3$ 中逐级检验外微分复形（**de Rham 复形**）：

$$0 \longrightarrow \Omega^0(\mathbb{R}^3) \xrightarrow{\;d_0\;} \Omega^1(\mathbb{R}^3) \xrightarrow{\;d_1\;} \Omega^2(\mathbb{R}^3) \xrightarrow{\;d_2\;} \Omega^3(\mathbb{R}^3) \longrightarrow 0 \tag{1.13}$$

- **$k = 0 \to 1$（对应梯度 $\nabla$）**：对 $u \in \Omega^0(\mathbb{R}^3)$，
  $$d_0 u = \partial_1 u\,dx^1 + \partial_2 u\,dx^2 + \partial_3 u\,dx^3.$$
- **$k = 1 \to 2$（对应旋度 $\nabla\times$）**：对 $\alpha = A_1 dx^1 + A_2 dx^2 + A_3 dx^3 \in \Omega^1(\mathbb{R}^3)$，利用 $dx^i \wedge dx^j = -dx^j \wedge dx^i$ 合并同类项：
  $$d_1 \alpha = (\partial_2 A_3 - \partial_3 A_2)\,dx^2\wedge dx^3 + (\partial_3 A_1 - \partial_1 A_3)\,dx^3\wedge dx^1 + (\partial_1 A_2 - \partial_2 A_1)\,dx^1\wedge dx^2.$$
  看！三个系数分毫不差正是旋度 $\nabla\times\mathbf{A}$ 的三个分量！于是 $d_1(d_0 u) = 0$ 翻译成矢量记号就是 $\nabla\times(\nabla u) = \mathbf{0}$！
- **$k = 2 \to 3$（对应散度 $\nabla\cdot$）**：对 $\beta = B_1 dx^2\wedge dx^3 + B_2 dx^3\wedge dx^1 + B_3 dx^1\wedge dx^2 \in \Omega^2(\mathbb{R}^3)$，在对第一项求外微分时只有 $\partial_1 B_1 dx^1$ 与 $dx^2\wedge dx^3$ 不重复，第二项只有 $\partial_2 B_2 dx^2 \wedge dx^3 \wedge dx^1 = +\partial_2 B_2 dx^1\wedge dx^2\wedge dx^3$（偶置换），第三项同理：
  $$d_2 \beta = (\partial_1 B_1 + \partial_2 B_2 + \partial_3 B_3)\,dx^1\wedge dx^2\wedge dx^3 = (\nabla\cdot\mathbf{B})\,dx^1\wedge dx^2\wedge dx^3.$$
  于是 $d_2(d_1\alpha) = 0$ 翻译成矢量记号就是 $\nabla\cdot(\nabla\times\mathbf{A}) = 0$！

谜底彻底揭晓：式 (1.8) 中两条看似孤立的恒等式，根本只是同一条泛宇宙拓扑定律 $d^2 = 0$ 在三维空间相邻两级阶梯上的投影！

---

### 1.2.4 广义 Stokes 大一统定理与“边界的边界为空集”

外微分 $d$ 更深邃的几何灵魂在于：**它是几何取边界算子 $\partial$ 在微分形式空间上的精确伴随对偶**。

设 $M$ 是带分片光滑边界 $\partial M$ 的 $k$ 维有向光滑流形。边界 $\partial M$ 的诱导定向遵循统一的**“外法向优先法则”（Outward-Normal-First Convention）**：在边界点 $p \in \partial M$ 处，切空间 $T_p(\partial M)$ 的一组基底 $(e_1, \dots, e_{k-1})$ 称为正定向基，当且仅当在最前方添上指向 $M$ 外部的横截外向向量 $\nu_{\mathrm{out}}$ 后，$(\nu_{\mathrm{out}}, e_1, \dots, e_{k-1})$ 构成环境流形 $T_p M$ 的正定向基。例如，一维闭区间 $[a, b]$ 右端点 $b$ 处外向为 $+\partial_x$，诱导 $+1$ 号；左端点 $a$ 处外向为 $-\partial_x$，诱导 $-1$ 号，故 $\partial[a, b] = \{+b\} - \{a\}$。二维圆盘逆时针边界的诱导定向恰为逆时针切向（因为 $(\text{径向外向}, \text{逆时针切向})$ 与标准正交基 $(e_1, e_2)$ 同向）。

**定理 1.2（广义 Stokes 定理）** 设 $M$ 为带光滑（或分片光滑）边界 $\partial M$ 的 $k$ 维有向光滑流形（$\partial M$ 赋予外法向优先诱导定向），$\omega \in \Omega_c^{k-1}(M)$ 为紧支集 $C^1$ 类 $(k-1)$-微分形式（当 $M$ 紧致时无需额外紧支假设）。若记 $\iota: \partial M \hookrightarrow M$ 为边界嵌入映射，则有：

$$\int_M d\omega = \int_{\partial M} \iota^*\omega \quad \left(\text{常简记为 } \int_M d\omega = \int_{\partial M} \omega\right). \tag{1.14}$$

若记积分配对为 $\langle M, d\omega\rangle := \int_M d\omega$，则式 (1.14) 化为极其对称的对偶括号：**$\langle M, d\omega\rangle = \langle \partial M, \omega\rangle$**！由此一眼看穿为什么 $d^2 = 0$：对任意 $(k-2)$-形式 $\eta$，$\langle M, d^2\eta\rangle = \langle \partial M, d\eta\rangle = \langle \partial(\partial M), \eta\rangle = 0$——**“外微分的平方为零”（$d^2 = 0$）在几何上完完全全等价于“任何流形边界的边界都是空集”（$\partial^2 M = \varnothing$）：一条有限曲线段的边界是两个孤立端点（无边界），一张曲面片的边界是一圈首尾相接的闭合回路（无端点），一个实心球体的边界是一张封闭球面（无边缘）！**

> **【证明几何策略】** 如何在一般弯曲流形上干净利落地证明式 (1.14)？几何核心在于**微观网格抵消与局部拉平**：把弯曲流形 $M$ 剖分成许多无穷小标准立方体（或利用光滑单位分解将紧支形式 $\omega$ 拆成若干个支集落在单个坐标卡内的小碎片之和）。在每一张坐标卡上，带边界流形局部同胚于标准上半空间 $\mathbb{R}^k_+ = \{x \in \mathbb{R}^k : x^k \le 0\}$（使得向上外法向 $+\partial_{x^k}$ 直接对应外法向优先定向！）。一旦拉回到平坦矩形盒子里，多元积分由 Fubini 定理拆成累次一维积分，在纵向 $x^k$ 上直接应用一维牛顿-莱布尼茨微积分基本定理，非边界坐标方向因紧支集两端全为零自动湮灭，唯有顶盖边界 $\{x^k = 0\}$ 精准吐出右端边界积分！

**证明** **第一步（单位分解局部化）**：因 $\operatorname{supp}(\omega) \subset M$ 紧致，可用有限个与 $M$ 正定向相容的坐标卡 $\{(U_\alpha, \varphi_\alpha)\}_{\alpha=1}^N$ 覆盖 $\operatorname{supp}(\omega)$，其中每个 $\varphi_\alpha(U_\alpha)$ 要么是开集 $\subset \{x \in \mathbb{R}^k : x^k < 0\}$（内部卡），要么是带边界半开集 $\subset \mathbb{R}^k_+ = \{x \in \mathbb{R}^k : x^k \le 0\}$（边界卡，满足 $\varphi_\alpha(U_\alpha \cap \partial M) \subset \{x^k = 0\}$）。取从属于该覆盖的光滑单位分解 $\{\chi_\alpha\}_{\alpha=1}^N$（$\sum_{\alpha=1}^N \chi_\alpha \equiv 1$ 于 $\operatorname{supp}(\omega)$ 上，$\operatorname{supp}(\chi_\alpha) \subset U_\alpha$）。由 $d$ 与积分的线性性，$\omega = \sum_\alpha \chi_\alpha\omega$，只需对落在单一坐标卡内的紧支 $(k-1)$-形式证明定理。

**第二步（标准半空间矩形盒上的逐项验证）**：通过坐标映射 $(\varphi_\alpha^{-1})^*$ 拉回（拉回保持外微分与定向积分），不失一般性设 $M = \mathbb{R}^k_+ = \{(x^1, \dots, x^k) : x^k \le 0\}$，且 $\operatorname{supp}(\omega)$ 包含在有界开立方体 $(-R, R)^{k-1} \times (-R, 0]$ 内。任一 $(k-1)$-形式在 $\mathbb{R}^k$ 中只有 $k$ 个基分量（每次漏掉一个 $dx^j$）：

$$\omega = \sum_{j=1}^k (-1)^{j-1} f_j(x^1, \dots, x^k)\, dx^1 \wedge \cdots \wedge \widehat{dx^j} \wedge \cdots \wedge dx^k,$$

其中记号 $\widehat{dx^j}$ 表示删去第 $j$ 个因子。求外微分时，第 $j$ 项唯有对 $x^j$ 求偏导才能补齐 $dx^j$，且将 $dx^j$ 向右交换 $j-1$ 次回到第 $j$ 号位恰好产生 $(-1)^{j-1}$，与前方的 $(-1)^{j-1}$ 相乘得 $+1$！故：

$$d\omega = \sum_{j=1}^k \frac{\partial f_j}{\partial x^j}\, dx^1 \wedge dx^2 \wedge \cdots \wedge dx^k.$$

利用 Fubini 定理在半立方体 $(-R, R)^{k-1} \times (-R, 0]$ 上逐项积分：
- 当 $1 \le j \le k-1$（平行于边界的切向导数）时，先对变量 $x^j \in (-R, R)$ 积分。因 $\operatorname{supp}(f_j) \subset (-R, R)^{k-1}\times(-R,0]$，在两端点 $x^j = \pm R$ 处 $f_j \equiv 0$，由一维微积分基本定理得 $\int_{-R}^R \frac{\partial f_j}{\partial x^j}\,dx^j = f_j\big|_{x^j=-R}^{x^j=+R} = 0$！
- 当 $j = k$（横截于边界的法向导数）时，先对 $x^k \in (-R, 0]$ 积分。下端点 $x^k = -R$ 落在支集外故 $f_k(\dots, -R) = 0$，唯有顶盖边界 $x^k = 0$ 存活：
  $$\int_{\mathbb{R}^k_+} d\omega = \int_{(-R,R)^{k-1}} \left(\int_{-R}^0 \frac{\partial f_k}{\partial x^k}\,dx^k\right) dx^1\cdots dx^{k-1} = \int_{(-R,R)^{k-1}} f_k(x^1, \dots, x^{k-1}, 0)\,dx^1\cdots dx^{k-1}.$$

**第三步（核对边界诱导定向与拉回）**：考察边界超平面 $\partial\mathbb{R}^k_+ = \{x^k = 0\}$。外法向量为 $+\frac{\partial}{\partial x^k}$。根据外法向优先法则，$(+\frac{\partial}{\partial x^k}, e_1, \dots, e_{k-1})$ 要与标准正定向基 $(\frac{\partial}{\partial x^1}, \dots, \frac{\partial}{\partial x^{k-1}}, \frac{\partial}{\partial x^k})$ 同向，只需把排在首位的 $\frac{\partial}{\partial x^k}$ 跨过 $k-1$ 个向量移到末位，这会产生符号 $(-1)^{k-1}$！也就是说，标准坐标 $(x^1, \dots, x^{k-1})$ 在 $\partial\mathbb{R}^k_+$ 上带有的定向号恰为 $(-1)^{k-1}$。另一方面，限制到 $\{x^k = 0\}$ 时 $dx^k = 0$，故 $\omega$ 的前 $k-1$ 项拉回全为零，仅剩第 $k$ 项：
$$\iota^*\omega = (-1)^{k-1} f_k(x^1, \dots, x^{k-1}, 0)\, dx^1 \wedge \cdots \wedge dx^{k-1}.$$
将此形式在带定向号 $(-1)^{k-1}$ 的边界 $\partial\mathbb{R}^k_+$ 上积分，两个 $(-1)^{k-1}$ 再次相乘得 $+1$：
$$\int_{\partial\mathbb{R}^k_+} \iota^*\omega = (-1)^{k-1}\cdot(-1)^{k-1}\int_{(-R,R)^{k-1}} f_k(x^1,\dots,x^{k-1},0)\,dx^1\cdots dx^{k-1} = \int_{\mathbb{R}^k_+} d\omega.$$
内部坐标卡情形相当于顶盖也不相交（上下两端皆为零），两边均为 $0$。全部碎片求和即证定理 1.2。$\blacksquare$

式 (1.14) 宛如一座宏伟的几何拱门，微积分史上跨越两百年的四大积分公式瞬间归位为它在不同维数 $k$ 下的特例：

| 流形维数 $k$ | 待积形式 $\omega \in \Omega^{k-1}$ | 广义 Stokes 定理 $\int_M d\omega = \int_{\partial M}\omega$ 的经典化身 |
| :--- | :--- | :--- |
| **$k = 1$**（有向曲线 $\gamma$，端点 $p \to q$） | 0-形式 $u(x)$ | **微积分基本定理 / 梯度线积分**：$\int_\gamma \nabla u \cdot d\mathbf{x} = u(q) - u(p)$ |
| **$k = 2$**（平面域 $D \subset \mathbb{R}^2$） | 1-形式 $P\,dx + Q\,dy$ | **格林公式（Green's Theorem）**：$\iint_D (\partial_x Q - \partial_y P)\,dx\,dy = \oint_{\partial D} (P\,dx + Q\,dy)$ |
| **$k = 2$**（三维空间曲面 $\Sigma \subset \mathbb{R}^3$） | 1-形式 $\mathbf{A}\cdot d\mathbf{x}$ | **开尔文–斯托克斯环量定理**：$\iint_\Sigma (\nabla\times\mathbf{A})\cdot\boldsymbol{\nu}_\Sigma\,dS = \oint_{\partial\Sigma} \mathbf{A}\cdot d\mathbf{x}$ |
| **$k = 3$**（三维控制体 $\mathcal{U} \subset \mathbb{R}^3$） | 2-形式 $i_{\mathbf{J}}(dx^1\wedge dx^2\wedge dx^3)$ | **高斯散度定理（Gauss's Theorem）**：$\iiint_{\mathcal{U}} (\nabla\cdot\mathbf{J})\,dx = \iint_{\partial\mathcal{U}} \mathbf{J}\cdot\boldsymbol{\nu}\,dS$ |

![图 1.2：三维空间中 k-微分形式的几何测量图谱与“边界的边界为空”对偶律](./img/fig_1_2.png)

*图 1.2 微分形式的无度量几何图谱与广义 Stokes 定理的微观抵消机制。(a0–a3) 三维空间中 0-形式（点采样）、1-形式（等值片层）、2-形式（蜂窝通量管）与 3-形式（体晶格）分别与 $0, 1, 2, 3$ 维有向流形天然配对积分，无需借助任何黎曼度量；(b) 将有向曲面 $\Sigma$ 剖分为微观面片后，相邻面片在内部公共棱上的边界积分严格反向相消，仅余外围无端点的闭合回路 $\partial\Sigma$（$\partial^2\Sigma = \varnothing$），从几何根源上阐明广义 Stokes 定理与幂零律 $d^2 = 0$。*

---

### 1.2.5 拓扑孔洞的反击与微分形式的李导数输运

既然对一切形式都有 $d(d\eta) = 0$（即**恰当形式 Exact Form** $\omega = d\eta$ 必然是满足 $d\omega = 0$ 的**闭形式 Closed Form**），反过来问：在区域 $\Omega$ 上满足 $d\omega = 0$ 的闭形式（如无旋场 $\nabla\times\mathbf{V} = \mathbf{0}$ 或无散场 $\nabla\cdot\mathbf{B} = 0$），是否一定能写成某个低一阶势形式的外微分 $\omega = d\eta$？

**Poincaré 引理**保证：若区域 $\Omega$ **可缩（Contractible，例如全空间 $\mathbb{R}^n$、凸集或星形开集，内部没有任何孔洞或空腔）**，答案是肯定的。但只要空间拓扑出现“孔洞”，反例便立刻登场！考察挖去原点的穿孔平面 $\Omega = \mathbb{R}^2 \setminus \{(0,0)\}$ 上的著名角度绕数 1-形式（物理上对应无限长直导线周围的磁场或理想点涡速度场）：

$$\omega_{\mathrm{vor}} = \frac{-x_2\,dx^1 + x_1\,dx^2}{x_1^2 + x_2^2} \in \Omega^1\big(\mathbb{R}^2 \setminus \{(0,0)\}\big).$$

直接计算外微分：$d\omega_{\mathrm{vor}} = \left[\frac{\partial}{\partial x^1}\!\left(\frac{x_1}{r^2}\right) - \frac{\partial}{\partial x^2}\!\left(\frac{-x_2}{r^2}\right)\right] dx^1\wedge dx^2 = \frac{(r^2 - 2x_1^2) + (r^2 - 2x_2^2)}{r^4}\,dx^1\wedge dx^2 \equiv 0$！它在 $\Omega$ 上处处严格无旋闭形式。然而，沿绕原点逆时针一周的单位圆 $S^1 = \{(\cos\theta, \sin\theta) : \theta \in [0, 2\pi]\}$ 积分，却得到 $\oint_{S^1} \omega_{\mathrm{vor}} = \int_0^{2\pi} (\sin^2\theta + \cos^2\theta)\,d\theta = 2\pi \neq 0$！假如存在全局光滑标量势 $u \in C^1(\Omega)$ 使 $\omega_{\mathrm{vor}} = du$，由定理 1.2（因 $\partial S^1 = \varnothing$）必有 $\oint_{S^1} du = 0$，矛盾！

这一现象揭示了偏微分方程可解性与流形大范围拓扑之间的深刻纽带：商空间

$$H^k_{\mathrm{dR}}(M) := \frac{\ker\big(d: \Omega^k(M) \to \Omega^{k+1}(M)\big)}{\operatorname{im}\big(d: \Omega^{k-1}(M) \to \Omega^k(M)\big)}$$

称为流形 $M$ 的第 $k$ 阶 **de Rham 上同调群（de Rham Cohomology）**，其维数 $b_k(M) = \dim H^k_{\mathrm{dR}}(M)$（第 $k$ 个 Betti 数）精确计数了流形中无法缩成一点的 $k$ 维拓扑孔洞个数（如二维 $g$ 孔区域 $b_1(\Omega) = g$，三维空腔容器 $b_2(\Omega)$ 等于内部独立封闭空腔数）。这将在下一节 `§1.3` 的 Helmholtz–Hodge 分解与计算实验室中发挥决定性作用。

在本节末尾，我们还顺手收获了 §1.1 雷诺输运定理在任意 $k$ 维随体运动子流形 $\Sigma_t = \Phi_t(\Sigma_0)$（如随流体漂移的闭合涡线 $k=1$、随磁流体运动的磁通曲面 $k=2$）上的终极推广。定义向量场 $\mathbf{v}$ 对 $k$-形式 $\omega$ 的**内缩算子（Interior Product）**$i_{\mathbf{v}}\omega \in \Omega^{k-1}(M)$ 为将 $\mathbf{v}$ 填入第一个槽位：$(i_{\mathbf{v}}\omega)(w_1, \dots, w_{k-1}) := \omega(\mathbf{v}, w_1, \dots, w_{k-1})$。流映射拉回的瞬时变化率 $\mathcal{L}_{\mathbf{v}}\omega := \left.\frac{d}{ds}\right|_{s=0}\Phi_s^*\omega$（**李导数 Lie Derivative**）满足美妙绝伦的 **Cartan 魔术公式（Cartan's Magic Formula）**：

$$\mathcal{L}_{\mathbf{v}}\omega = i_{\mathbf{v}}(d\omega) + d(i_{\mathbf{v}}\omega), \qquad \frac{d}{dt}\int_{\Sigma_t} \omega_t = \int_{\Sigma_t} (\partial_t\omega_t + \mathcal{L}_{\mathbf{v}}\omega_t) = \int_{\Sigma_t} \big(\partial_t\omega_t + i_{\mathbf{v}}(d\omega_t)\big) + \int_{\partial\Sigma_t} i_{\mathbf{v}}\omega_t.$$

当 $k = n$ 时，$\omega_t = f(x,t)\,dx^1\wedge\cdots\wedge dx^n$ 满足 $d\omega_t = 0$（超顶维为零），上式一行退化回定理 1.1 的雷诺输运公式 (1.3)；当 $k = 1$ 且 $\Sigma_t = \gamma_t$ 为闭合曲线（$\partial\gamma_t = \varnothing$）时，它将在第 19 章 §19.3 三行证出理想流体的 **Kelvin 环量守恒定理**；当 $k = 2$ 且 $\omega_t = B$（$dB = \nabla\cdot\mathbf{B}\,dV = 0$）时，它立即给出运动导体回路切割磁感线的动生加感生完整法拉第定律！

---

## 1.3 度量、Hodge 星算子与麦克斯韦方程组的双重几何结构

### 1.3.1 深刻分野：橡皮泥流形上的拓扑定律 vs 依赖标尺的本构桥梁

请回望 `§1.2` 的全部推导：从 $k$-微分形式的积分、外微分 $d$、幂零律 $d^2 = 0$ 到广义 Stokes 定理 $\int_M d\omega = \int_{\partial M}\omega$，我们**自始至终没有引入任何测量长度与角度的黎曼度量 $g$**！这意味着它们是纯粹的**微分拓扑结构**——即便流形 $M$ 是用没有固定刻度的软橡皮泥捏成的，任凭你如何光滑地挤压、拉伸、扭曲，闭形式依然是闭形式，通量守恒账本分毫不差。

让我们用外微分语言重写 `§1.1` 的稳态守恒律 $\nabla\cdot\mathbf{J} = S$：在 $n$ 维有向流形 $M$ 上，跨 $(n-1)$ 维超曲面测量的物理通量天然是一个 **$(n-1)$-形式** $\mathcal{J} \in \Omega^{n-1}(M)$，而单位体积源项天然是一个 **$n$-形式** $\mathcal{S} \in \Omega^n(M)$。稳态守恒律不过是纯拓扑外微分方程：

$$d\mathcal{J} = \mathcal{S} \qquad \left(\text{积分形式：}\int_{\partial\mathcal{U}}\mathcal{J} = \int_{\mathcal{U}}\mathcal{S}\right).$$

另一方面，驱动流动的标量势（温度、电势、水头压强）是一个 **0-形式** $u \in \Omega^0(M)$，其空间变化率（梯度场强）是外微分 **1-形式** $du \in \Omega^1(M)$。现在，几何上的核心症结水落石出：
- 驱动力 $du$ 居住在 **1-形式空间** $\Omega^1(M)$（天然沿一维曲线积分）；
- 响应通量 $\mathcal{J}$ 居住在 **$(n-1)$-形式空间** $\Omega^{n-1}(M)$（天然跨 $(n-1)$ 维超曲面积分）！

当空间维数 $n \ge 3$ 时，$1 \neq n - 1$，$du$ 与 $\mathcal{J}$ 根本生活在不同的线性空间里，绝对不可能写下“$\mathcal{J} = -du$”！然而，二项式系数的对称性告诉我们 $\dim \Lambda^1 T_x^* M = \binom{n}{1} = n = \binom{n}{n-1} = \dim \Lambda^{n-1} T_x^* M$——在每一点处，1-形式空间与 $(n-1)$-形式空间维数严格相等！要搭建一座从 $\Omega^1(M)$ 通往 $\Omega^{n-1}(M)$ 的线性同构桥梁（把“沿法线每米降多少度”翻译成“垂直截面上每平方米流过多少瓦热量”），流形就必须知道**什么叫“垂直正交”、什么叫“单位长度”与“单位面积”**。这座凝聚了全部空间度量几何与介质材料张量的桥梁，正是威廉·霍奇（W. V. D. Hodge）引入的 **Hodge 星算子 $\star$**。

---

### 1.3.2 伪黎曼度量、Hodge 星算子 $\star$ 与各向异性扩散的弯曲几何

设 $(M, g)$ 为 $n$ 维有向伪黎曼流形，局部坐标下度量张量写为 $g = \sum_{i,j=1}^n g_{ij}(x)\,dx^i\otimes dx^j$，其逆矩阵记为 $(g^{ij}(x)) = (g_{ij}(x))^{-1}$，行列式绝对值记为 $|g| := |\det(g_{ij})| > 0$。为同时涵盖空间椭圆/抛物问题与相对论双曲时空问题，设度量 $g$ 具有号差 $(s, n-s)$，即在正交对角化下恰有 $s$ 个负特征值与 $n-s$ 个正特征值：
- **黎曼流形（Riemannian）**：$s = 0$（正定度量，如欧氏空间 $\delta_{ij}$ 或弯曲曲面度量）；
- **洛伦兹时空（Lorentzian）**：$s = 1$，本书全局统一采用**东海岸号差约定 $(-, +, +, \dots, +)$**。

度量 $g$ 首先诱导出唯一与正定向相容的**内蕴体积 $n$-形式** $\operatorname{vol}_g := \sqrt{|g|}\,dx^1\wedge dx^2\wedge\cdots\wedge dx^n \in \Omega^n(M)$；同时在每一点余切空间上诱导出内积 $\langle dx^i, dx^j\rangle_g = g^{ij}(x)$，并由 Gram 行列式自然延拓到全体 $k$-形式空间 $\Lambda^k T_x^* M$：对任意两组 1-形式，定义 $\langle \alpha^1\wedge\cdots\wedge\alpha^k,\, \beta^1\wedge\cdots\wedge\beta^k\rangle_g := \det\big(\langle \alpha^a, \beta^b\rangle_g\big)_{1\le a,b\le k}$。

**定义 1.3（Hodge 星算子、余微分与 Hodge 拉普拉斯算子）** 在 $n$ 维有向伪黎曼流形 $(M, g)$（负惯性指数为 $s$）上：
1. **Hodge 星算子** $\star: \Omega^k(M) \to \Omega^{n-k}(M)\ (0 \le k \le n)$ 定义为逐点唯一满足如下体积配对恒等式的线性同构：
   $$\alpha \wedge (\star\beta) = \langle \alpha, \beta\rangle_g\, \operatorname{vol}_g, \qquad \forall\,\alpha, \beta \in \Omega^k(M). \tag{1.15}$$
   若 $(e^1, \dots, e^n)$ 为余切空间的正定向标准正交余标架（$\langle e^i, e^j\rangle_g = \epsilon_i \delta^{ij}$，$\epsilon_i = \pm 1$），则直观法则为 **“补齐剩余正交方向并乘自身号差”**：对偶基元素满足 $e^1\wedge\cdots\wedge e^k \wedge \star(e^1\wedge\cdots\wedge e^k) = (\epsilon_1\cdots\epsilon_k)\,e^1\wedge\cdots\wedge e^n$，即 $\star(e^1\wedge\cdots\wedge e^k) = (\epsilon_1\cdots\epsilon_k)\,e^{k+1}\wedge\cdots\wedge e^n$。连续作用两次 $\star$ 满足对合恒等式：
   $$\star\star \omega = (-1)^{k(n-k) + s}\,\omega, \qquad \forall\,\omega \in \Omega^k(M). \tag{1.16}$$
2. **余微分算子（Codifferential）**$\delta = d^* : \Omega^k(M) \to \Omega^{k-1}(M)$ 定义为外微分 $d$ 关于全局积分双线性配对 $\langle\langle \eta, \omega\rangle\rangle := \int_M \eta \wedge \star\omega$ 在紧支光滑形式上的形式伴随算子（满足 $\langle\langle d\alpha, \beta\rangle\rangle = \langle\langle \alpha, \delta\beta\rangle\rangle,\ \forall\,\alpha \in \Omega_c^{k-1}(M), \beta \in \Omega_c^k(M)$），其显式代数表达式为：
   $$\delta\omega = (-1)^{n(k+1) + 1 + s}\,\star d \star \omega, \qquad \forall\,\omega \in \Omega^k(M) \quad (\text{规定 } k=0 \text{ 时 }\delta u = 0). \tag{1.17}$$
   由 $d^2 = 0$ 与 $\star\star = \pm\operatorname{Id}$ 立得余微分同样严格幂零：**$\delta^2 \omega \equiv 0$**！
3. **Hodge–de Rham 拉普拉斯算子** $\Delta_H : \Omega^k(M) \to \Omega^k(M)$ 定义为：
   $$\Delta_H := d\delta + \delta d = (d + \delta)^2.$$

让我们亲手核验式 (1.17) 的符号并见证二阶偏微分算子的几何诞生！对任意 $\alpha \in \Omega_c^{k-1}(M)$ 与 $\beta \in \Omega_c^k(M)$，由分次莱布尼茨法则式 (1.11) 有 $d(\alpha \wedge \star\beta) = d\alpha \wedge \star\beta + (-1)^{k-1}\alpha \wedge d\star\beta$。因支集紧致，由广义 Stokes 定理知左边积分为零，故 $\int_M d\alpha\wedge\star\beta = (-1)^k\int_M \alpha\wedge d\star\beta$。对 $(n-k+1)$-形式 $\eta = d\star\beta$ 应用式 (1.16)，注意到 $(n-k+1)(k-1) + k = nk - n + 2k - k^2 + 1 \equiv n(k+1) + 1 \pmod 2$（因 $k - k^2 = k(1-k)$ 恒为偶数！），故 $\eta = (-1)^{n(k+1)+1+s}\star(\star\eta)$，代回积分立即证得式 (1.17)。

**命题 1.2（Laplace–Beltrami 算子与各向异性扩散的内蕴几何）**
1. 在 $n$ 维黎曼流形 $(M, g)$（$s = 0$）上，对标量函数 $u \in \Omega^0(M)$，通量 $(n-1)$-形式为 $\mathcal{J} = -\star du$，其外微分给出 $d(\star du) = (\Delta_g u)\operatorname{vol}_g$，其中 **Laplace–Beltrami 算子**为：
   $$\Delta_g u = \star d \star du = \frac{1}{\sqrt{|g|}}\sum_{i,j=1}^n \frac{\partial}{\partial x^i}\!\left(\sqrt{|g|}\,g^{ij}(x)\frac{\partial u}{\partial x^j}\right), \qquad \Delta_H u = \delta du = -\Delta_g u. \tag{1.18}$$
   在平坦欧氏空间 $(\mathbb{R}^n, \delta_{ij})$ 中，$\Delta_g u = \Delta u = \sum_{i=1}^n \partial_{x_i}^2 u$，而 $\Delta_H u = -\Delta u$ 在紧支函数上正定：$\langle\langle \Delta_H u, u\rangle\rangle = \langle\langle du, du\rangle\rangle = \int_M |\nabla u|_g^2\,\operatorname{vol}_g \ge 0$。
2. 设欧氏区域 $\Omega \subset \mathbb{R}^n\ (n \ge 3)$ 中充满对称正定各向异性导热/导电张量 $A(x) = (a^{ij}(x))_{1\le i,j\le n}$。若在 $\Omega$ 上赋予**材料有效黎曼度量**
   $$g_{ij}(x) := \big(\det A(x)\big)^{\frac{1}{n-2}}\,\big(A(x)^{-1}\big)_{ij},$$
   则严格成立 $\sqrt{|g(x)|}\,g^{ij}(x) = a^{ij}(x)$，从而欧氏空间中的各向异性散度方程 $-\nabla\cdot(A(x)\nabla u) = S(x)$ 逐字等价于弯曲黎曼流形 $(\Omega, g)$ 上的内蕴几何泊松方程 $-d(\star_g du) = S(x)\,dx^1\wedge\cdots\wedge dx^n$！

**证明** （1）对 $du = \sum_{j=1}^n \partial_j u\,dx^j$，验证 $(n-1)$-形式 $\omega = \sum_{i=1}^n (-1)^{i-1}\sqrt{|g|}\big(\sum_{j=1}^n g^{ij}\partial_j u\big)\,dx^1\wedge\cdots\wedge\widehat{dx^i}\wedge\cdots\wedge dx^n$ 满足式 (1.15)：对任意基 1-形式 $dx^m$，$dx^m \wedge \omega = \sqrt{|g|}\big(\sum_{j=1}^n g^{mj}\partial_j u\big)\,dx^1\wedge\cdots\wedge dx^n = \langle dx^m, du\rangle_g\,\operatorname{vol}_g$，故 $\omega = \star du$。对其求外微分，第 $i$ 项仅在对 $x^i$ 求偏导时存活且符号 $(-1)^{i-1}\cdot(-1)^{i-1} = +1$，得 $d(\star du) = \sum_{i,j=1}^n \partial_i(\sqrt{|g|}g^{ij}\partial_j u)\,dx^1\wedge\cdots\wedge dx^n = (\Delta_g u)\operatorname{vol}_g$。因 $s=0$ 时 $\star\operatorname{vol}_g = 1$ 且式 (1.17) 在 $k=1$ 时符号为 $(-1)^{2n+1} = -1$，故 $\Delta_H u = \delta du = -\star d\star du = -\Delta_g u$。
（2）当 $n \ge 3$ 时，对 $g_{ij} = (\det A)^{\frac{1}{n-2}}(A^{-1})_{ij}$ 两边取 $n \times n$ 行列式：$\det g = (\det A)^{\frac{n}{n-2}}(\det A)^{-1} = (\det A)^{\frac{2}{n-2}}$，开方得 $\sqrt{|g|} = (\det A)^{\frac{1}{n-2}}$；再乘逆矩阵 $g^{ij} = (\det A)^{-\frac{1}{n-2}} a^{ij}$，因子 $(\det A)^{\pm\frac{1}{n-2}}$ 完美约消，立得 $\sqrt{|g|}g^{ij} = a^{ij}$！$\blacksquare$

> **【几何透视：二维空间的共形特权】** 细心的读者会问：为什么命题 1.2 第 2 条要求 $n \ge 3$，当维数 $n = 2$ 时分母 $n - 2$ 变成了零？这绝非缺陷，而是第 5 章与第 24 章将大放异彩的**二维共形不变性（Conformal Invariance）**！在二维曲面上将度量放大正函数倍 $\tilde{g} = e^{2w(x)} g$，有 $\sqrt{|\tilde{g}|} = e^{2w}\sqrt{|g|}$ 而 $\tilde{g}^{ij} = e^{-2w}g^{ij}$，两者乘积 $\sqrt{|\tilde{g}|}\tilde{g}^{ij} \equiv \sqrt{|g|}g^{ij}$ **对缩放因子完全免疫**！也就是说，二维空间中 1-形式上的 Hodge 星算子 $\star: \Omega^1 \to \Omega^1$（满足 $\star^2 = -\operatorname{Id}$，恰为切平面逆时针旋转 $90^\circ$ 的复结构算子 $J$！）只依赖角度共形类而不依赖面积尺度。对于一般二维各向异性介质 $A(x)$，只需取归一化幺模度量 $g_{ij} = (\det A)^{1/2}(A^{-1})_{ij}$ 配标量容量权重 $\sigma(x) = \sqrt{\det A(x)}$，本构律即为 $\mathcal{J} = -\sigma(x)\star_g du$。

![图 1.3：黎曼度量与各向异性介质中的 Hodge 星算子正交翻转几何](./img/fig_1_3.png)

*图 1.3 Hodge 星算子作为空间度量与材料本构关系的几何化身。(a) 各向同性欧氏介质中，$\star$ 将温度梯度 1-形式 $du$ 正交翻转为沿径向流出的热通量 $-\star du$；(b) 在主轴倾角 $35^\circ$、导热比 $6:1$ 的层状各向异性晶体中，纯外微分 $du$ 丝毫未变，但本构算子 $\star_A$ 顺应内蕴黎曼度量椭圆 $g_A$ 的共轭正交方向，驱使热通量向高导热晶面强烈偏折。*

---

### 1.3.3 麦克斯韦方程组的四维洛伦兹协变重构：光速如何从时空中涌现

外微分与 Hodge 星算子最震撼人心的物理杰作，莫过于詹姆斯·克拉克·麦克斯韦（James Clerk Maxwell）在 1865 年写下的经典电动力学方程组。在三维国际单位制矢量形式下，真空中的麦克斯韦方程组由四条偏微分方程组成（其中真空介电常数 $\varepsilon_0$ 与磁导率 $\mu_0$ 满足 $\varepsilon_0\mu_0 = c^{-2}$）：

$$\begin{aligned}
&\nabla\cdot\mathbf{B} = 0, \qquad &&\nabla\times\mathbf{E} + \partial_t\mathbf{B} = \mathbf{0}, \\
&\nabla\cdot\mathbf{E} = \frac{\rho}{\varepsilon_0}, \qquad &&\nabla\times\mathbf{B} - \frac{1}{c^2}\partial_t\mathbf{E} = \mu_0\mathbf{j}.
\end{aligned} \tag{1.19}$$

现在，让我们步入赋予东海岸洛伦兹度量 $\eta = \operatorname{diag}(-1, +1, +1, +1)$（维数 $n = 4$，负特征值个数 $s = 1$）的四维闵可夫斯基时空 $\mathbb{R}^{1,3}$，取时空坐标 $(x^0, x^1, x^2, x^3) = (ct, x_1, x_2, x_3)$，正定向时空体积元为 $\operatorname{vol}_\eta = dx^0 \wedge dx^1 \wedge dx^2 \wedge dx^3$。

回顾 `§1.2.2` 的物理观察：电场 $\mathbf{E}$ 在三维空间中原生是做功 1-形式 $E = E_1 dx^1 + E_2 dx^2 + E_3 dx^3$，乘以时间微元 $dt = \frac{1}{c}dx^0$ 便构成时空二维面元冲量；磁场 $\mathbf{B}$ 在三维空间中原生是磁通量 2-形式 $B = B_1 dx^2\wedge dx^3 + B_2 dx^3\wedge dx^1 + B_3 dx^1\wedge dx^2$。将二者合二为一，定义四维时空上的**法拉第电磁场强 2-形式（Faraday 2-form）**$F \in \Omega^2(\mathbb{R}^{1,3})$（$\dim \Lambda^2 T^*\mathbb{R}^{1,3} = \binom{4}{2} = 6$，恰好容纳 $(\mathbf{E}, \mathbf{B})$ 的全部 $3 + 3 = 6$ 个分量！）：

$$F := \frac{1}{c}(E_1\,dx^1 + E_2\,dx^2 + E_3\,dx^3)\wedge dx^0 + B_1\,dx^2\wedge dx^3 + B_2\,dx^3\wedge dx^1 + B_3\,dx^1\wedge dx^2. \tag{1.20}$$

同时，将电荷密度 $\rho$ 与三维电流密度 $\mathbf{j} = (j_1, j_2, j_3)$ 组装成逆变四维电流矢量 $j^\mu = (c\rho, j_1, j_2, j_3)$，用闵可夫斯基度量 $\eta_{\mu\nu}$ 降指标得到四维电流 1-形式 $j_\flat := -c\rho\,dx^0 + j_1\,dx^1 + j_2\,dx^2 + j_3\,dx^3 \in \Omega^1(\mathbb{R}^{1,3})$。

让我们严格按照定义 1.3 的式 (1.15) 计算洛伦兹 Hodge 星算子在时空基底上的作用！由于 $\eta^{00} = -1,\ \eta^{11}=\eta^{22}=\eta^{33}=+1$：
- 对类时 2-形式基元 $dx^1 \wedge dx^0$：内积 $\langle dx^1\wedge dx^0, dx^1\wedge dx^0\rangle_\eta = \eta^{11}\eta^{00} = -1$。又因 $(dx^1\wedge dx^0) \wedge (dx^2\wedge dx^3) = -dx^0\wedge dx^1\wedge dx^2\wedge dx^3 = -\operatorname{vol}_\eta$，对照式 (1.15) 得 **$\star(dx^1 \wedge dx^0) = +dx^2 \wedge dx^3$**（指标 $(1,2,3)$ 循环置换同理）！
- 对类空 2-形式基元 $dx^2 \wedge dx^3$：内积为 $(+1)(+1) = +1$。因 $(dx^2\wedge dx^3)\wedge(dx^0\wedge dx^1) = +\operatorname{vol}_\eta$，故 **$\star(dx^2 \wedge dx^3) = +dx^0 \wedge dx^1 = -dx^1 \wedge dx^0$**（注意这里因洛伦兹负号差冒出的关键负号，验证了式 (1.16) 的 $\star\star F = (-1)^{2\times 2 + 1}F = -F$！）！
- 对 1-形式基元：$\langle dx^0, dx^0\rangle_\eta = -1 \implies \star dx^0 = -dx^1\wedge dx^2\wedge dx^3$；$\langle dx^1, dx^1\rangle_\eta = +1$，因 $dx^1 \wedge (-dx^2\wedge dx^3\wedge dx^0) = +\operatorname{vol}_\eta$，故 $\star dx^1 = -dx^2\wedge dx^3\wedge dx^0$。

将上述法则逐项作用于 $F$ 与 $\mu_0 j_\flat$，瞬间写出**麦克斯韦对偶 2-形式** $\star F \in \Omega^2(\mathbb{R}^{1,3})$ 与**四维电荷-电流源 3-形式** $J := \mu_0 \star j_\flat \in \Omega^3(\mathbb{R}^{1,3})$：

$$\begin{aligned}
\star F &= -(B_1\,dx^1 + B_2\,dx^2 + B_3\,dx^3)\wedge dx^0 + \frac{1}{c}(E_1\,dx^2\wedge dx^3 + E_2\,dx^3\wedge dx^1 + E_3\,dx^1\wedge dx^2), \\
J := \mu_0\star j_\flat &= \mu_0 c\rho\,dx^1\wedge dx^2\wedge dx^3 - \mu_0(j_1\,dx^2\wedge dx^3 + j_2\,dx^3\wedge dx^1 + j_3\,dx^1\wedge dx^2)\wedge dx^0.
\end{aligned} \tag{1.21}$$

**定理 1.3（麦克斯韦电磁方程组的外微分协变形式与光波涌现）** 在四维闵可夫斯基时空 $(\mathbb{R}^{1,3}, \eta)$ 上：
1. 经典麦克斯韦方程组 (1.19) 的全部四个矢量偏微分方程，精确等价于如下两条外微分方程：
   $$dF = 0, \qquad d\star F = J \quad (\text{等价余微分形式：}\delta F = \mu_0 j_\flat). \tag{1.22}$$
2. **电荷守恒的拓扑必然性**：方程 $d\star F = J$ 可解的必要相容条件是 $dJ = d(d\star F) \equiv 0$，展开即为局部电荷连续性方程 $\partial_t\rho + \nabla\cdot\mathbf{j} = 0$。
3. **规范不变性与光速波动方程**：在拓扑可缩时空域上，$dF = 0$ 蕴含存在四维电磁势 1-形式 $A = -\frac{\phi}{c}dx^0 + \sum_{i=1}^3 A_i dx^i$ 使 $F = dA$，且对任意光滑标量函数 $\chi$ 的**规范变换（Gauge Transformation）**$A \mapsto A + d\chi$ 保持 $F$ 绝对不变。选取满足 **Lorenz 规范条件** $\delta A = 0$（即 $\frac{1}{c^2}\partial_t\phi + \nabla\cdot\mathbf{A} = 0$）的势形式，第二组方程 $\delta dA = \mu_0 j_\flat$ 直接化为达朗贝尔波动方程：
   $$\Delta_H A = (d\delta + \delta d)A = \frac{1}{c^2}\Box A = \mu_0 j_\flat \iff \Box A_\mu := \left(\partial_t^2 - c^2\Delta\right)A_\mu = \frac{1}{\varepsilon_0} j_{\flat,\mu},$$
   揭示电磁扰动在真空中以洛伦兹光锥特征速度 $c = (\varepsilon_0\mu_0)^{-1/2}$ 传播！

**证明** 计算 $dF$：纯空间分量 $dx^1\wedge dx^2\wedge dx^3$ 的系数恰为 $\nabla\cdot\mathbf{B}$；混合分量 $dx^2\wedge dx^3\wedge dx^0$ 的系数来自 $\frac{1}{c}(\partial_2 E_3 - \partial_3 E_2)\,dx^2\wedge dx^3\wedge dx^0 + \partial_0 B_1\,dx^0\wedge dx^2\wedge dx^3 = \frac{1}{c}\big[(\nabla\times\mathbf{E})_1 + \partial_t B_1\big]dx^2\wedge dx^3\wedge dx^0$（因 $dx^0$ 跨过两个 1-形式为偶置换 $+1$），其余两分量循环同理，故 $dF = 0$ 完全等价于式 (1.19) 第一行！
同理计算 $d\star F$（只是将式 (1.20) 中的 $\frac{1}{c}\mathbf{E} \mapsto -\mathbf{B}$、$\mathbf{B} \mapsto \frac{1}{c}\mathbf{E}$）：纯空间分量为 $\frac{1}{c}(\nabla\cdot\mathbf{E})\,dx^1\wedge dx^2\wedge dx^3$，令其等于 $J$ 的空间分量 $\mu_0 c\rho$，利用 $\mu_0 c^2 = \varepsilon_0^{-1}$ 即得 $\nabla\cdot\mathbf{E} = \rho/\varepsilon_0$；混合分量 $dx^2\wedge dx^3\wedge dx^0$ 的系数为 $-(\nabla\times\mathbf{B})_1 + \frac{1}{c^2}\partial_t E_1$，令其等于 $J$ 的对应系数 $-\mu_0 j_1$，即得安培-麦克斯韦定律 $\nabla\times\mathbf{B} - \frac{1}{c^2}\partial_t\mathbf{E} = \mu_0\mathbf{j}$！
再算 $dJ$：因 $dx^i \wedge (dx^j\wedge dx^k\wedge dx^0) = -dx^0\wedge dx^1\wedge dx^2\wedge dx^3\ ((i,j,k)\text{ 偶置换})$，负负得正给出 $dJ = \mu_0(\partial_t\rho + \nabla\cdot\mathbf{j})\,\operatorname{vol}_\eta = 0$。最后由式 (1.17)（$n=4, s=1$），对 2-形式有 $\delta F = +\star d\star F = \mu_0\star\star j_\flat = \mu_0 j_\flat$（1-形式的源 3-形式满足 $\star\star = (-1)^{3\times 1 + 1} = +1$）；在平直闵可夫斯基坐标下逐分量展开 $(d\delta + \delta d)A$ 恰为 $-\Delta_\eta A = (\frac{1}{c^2}\partial_t^2 - \Delta)A = \frac{1}{c^2}\Box A$。$\blacksquare$

> **【物理洞察：介质电动力学中的纯拓扑与本构分离】** 在双折射晶体、超材料或弯曲引力场中，麦克斯韦方程组甚至展现得更加透彻：引入电位移 2-形式 $D$ 与磁场强度 1-形式 $H$ 组成激发 2-形式 $G = -H\wedge dt + D$，则无论介质多么复杂、非线性甚至时空弯曲，宏观电磁定律永远分裂为两半——纯拓扑无度量的 **$dF = 0,\ dG = J_{\mathrm{free}}$**，以及唯一编码介质介电张量 $\varepsilon$、磁导率 $\mu$ 与背景时空度量的**本构算子 $G = \star_{\varepsilon,\mu} F$**！这正是第 30 章 §30.3–§30.4 保结构计算电磁学能够消除一切数值伪模的几何命脉。

![图 1.4：四维闵可夫斯基时空中电磁场 2-形式 F 与对偶场 ★F 的光锥结构](./img/fig_1_4.png)

*图 1.4 四维闵可夫斯基时空中电磁 2-形式 $F$、对偶场 $\star F$ 与因果光锥。在东海岸洛伦兹度量 $\eta = \operatorname{diag}(-1,+1,+1,+1)$ 下，Hodge 星算子 $\star$ 将时空类时电面元 $\frac{1}{c}E_i\,dx^i\wedge dx^0$ 与纯空间类空磁面元 $B_k\,dx^i\wedge dx^j$ 跨光锥互相翻转（$\star^2 = -\operatorname{Id}$），将纯拓扑方程 $dF=0$ 与含源本构方程 $d\star F = J$ 耦合激发为沿光锥母线传播的电磁波。*

---

### 1.3.4 Helmholtz–Hodge 正交分解与计算实验室 1.1（DEC 离散流场分解）

回到 $n$ 维紧致无边黎曼流形 $(M, g)$。外微分 $d$ 与余微分 $\delta = d^*$ 满足伴随配对 $\langle\langle d\alpha, \beta\rangle\rangle = \langle\langle \alpha, \delta\beta\rangle\rangle$ 且 $d^2 = 0,\ \delta^2 = 0$。这意味着恰当形式子空间 $\operatorname{im} d$ 与余恰当形式子空间 $\operatorname{im}\delta$ **天然互相正交**：$\langle\langle d\alpha, \delta\gamma\rangle\rangle = \langle\langle d^2\alpha, \gamma\rangle\rangle = 0$！将正交补空间——既无旋（$d\omega = 0$）又无散（$\delta\omega = 0$）的**调和形式空间** $\mathcal{H}^k(M) := \ker d \cap \ker\delta = \ker \Delta_H$（由于 $\langle\langle \Delta_H\omega, \omega\rangle\rangle = \|d\omega\|^2 + \|\delta\omega\|^2$）——拼合起来，就得到了现代几何分析的基石之一：

**定理 1.4（Hodge–Helmholtz 正交分解定理）** 在紧致有向光滑黎曼流形 $(M, g)$ 上，任意光滑 $k$-形式空间 $\Omega^k(M)$ 唯一正交直和分解为：

$$\Omega^k(M) = d\Omega^{k-1}(M) \;\oplus^\perp\; \delta\Omega^{k+1}(M) \;\oplus^\perp\; \mathcal{H}^k(M), \qquad \mathcal{H}^k(M) \cong H^k_{\mathrm{dR}}(M). \tag{1.23}$$

在带光滑边界的有界区域 $\Omega \subset \mathbb{R}^n\ (k = 1)$ 上，若要求散度自由分量与调和分量相切于边界（不穿透条件 $\mathbf{V}\cdot\boldsymbol{\nu}|_{\partial\Omega} = 0$，对于二维流函数即在每个连通边界分支上取常值，且余恰当分量在所有边界分支上流函数恒为零），任意矢量场同样正交分解为 **“无旋梯度势流（源汇驱动）+ 局部无散涡旋流（局部旋度驱动）+ 调和拓扑环流（绕内部孔洞净环量驱动，维数等于孔洞数 $b_1(\Omega) = g$）”**！这一分解在不可压缩流体投影法（第 19 章 §19.1 Leray 投影与第 20 章 Chorin 投影）、地球物理风场反演与计算机图形学网格流场设计中无处不在。

---

#### 【计算实验室 1.1】基于离散外微分（DEC）的多连通流场精确分解（`sec01_03_hodge_helmholtz.py`）

如果直接用中心有限差分在复杂带孔区域上离散梯度和旋度，网格截断误差不仅会破坏 $\nabla\times(\nabla u) = \mathbf{0}$，还会让三个子空间丧失正交性，导致拓扑环流模态严重泄漏！在这里，我们提前一睹第 30 章 §30.3 **离散外微分（Discrete Exterior Calculus, DEC）**的惊人威力：

设二维带 $g$ 个孔洞的多连通区域 $\Omega \subset \mathbb{R}^2$ 被剖分为良态 Delaunay 三角网格 $\mathcal{K} = (V, E, F)$（顶点数 $|V|$、有向棱数 $|E|$、逆时针有向三角面片数 $|F|$）。我们不再把场量全都堆在网格节点上，而是严格遵照 `§1.2.2` 的积分维度分配自由度：
- **离散 0-形式（上链）**$\alpha \in \mathbb{R}^{|V|}$：标量势在顶点处的值；
- **离散 1-形式** $\omega \in \mathbb{R}^{|E|}$：矢量场沿每条有向棱 $e_{ij} = [v_i \to v_j]$ 的线积分 $\omega_e \approx \int_{e_{ij}}\mathbf{V}\cdot d\mathbf{x}$；
- **离散 2-形式** $\beta \in \mathbb{R}^{|F|}$：旋度在每个三角面片上的面积分（等于绕三角形边界三棱的离散环量和！）。

根据广义 Stokes 定理 $\int_e d\alpha = \alpha(v_j) - \alpha(v_i)$ 与 $\int_f d\omega = \sum_{e \in \partial f} \pm \omega_e$，**离散外微分矩阵 $d_0 \in \{-1, 0, +1\}^{|E|\times |V|}$ 与 $d_1 \in \{-1, 0, +1\}^{|F|\times |E|}$ 完全由纯整数拓扑关联号构成，不含任何边长或角度浮点运算！** 因为每个三角形边界都是闭合三边形，矩阵乘积 **$d_1 d_0 \equiv \mathbf{0}_{|F|\times|V|}$ 在整个网格（包括内外所有边界！）上恒等精确为零，浮点误差绝对为零！**

全部度量几何信息则浓缩在对角正定的**离散 Hodge 星矩阵 $\star_1 = \operatorname{diag}(w_1, \dots, w_{|E|})$** 中，其中权重 $w_e = \frac{|e^*|}{|e|} = \frac{1}{2}(\cot\theta_L + \cot\theta_R) > 0$ 是连接相邻三角形外心的对偶 Voronoi 棱长 $|e^*|$ 与原始棱长 $|e|$ 之比（著名的**余切权重 Cotangent Weight**，边棱单侧缺省一个余切项）。在离散内积 $\langle \xi, \eta\rangle_{\star_1} := \xi^\top \star_1 \eta$ 下考察两个子空间：
$$U_{\mathrm{exact}} = \operatorname{im}(d_0) \subset \mathbb{R}^{|E|}, \qquad U_{\mathrm{coexact}} = \operatorname{im}(\star_1^{-1} d_1^\top) \subset \mathbb{R}^{|E|}.$$
对**任意**顶点势 $\alpha \in \mathbb{R}^{|V|}$ 与**任意**面片对偶流函数 $\phi \in \mathbb{R}^{|F|}$，它们的离散内积为：
$$\langle d_0\alpha,\; \star_1^{-1} d_1^\top \phi\rangle_{\star_1} = \alpha^\top d_0^\top \star_1 (\star_1^{-1} d_1^\top \phi) = \alpha^\top (d_1 d_0)^\top \phi \equiv 0!$$
无需任何人工边界修补，正交性达到 $10^{-16}$ 机器精度！更妙的是，由欧拉示性数公式 $|V| - |E| + |F| = \chi(\Omega) = 1 - g$，因连通网格上 $\operatorname{rank}(d_0) = |V| - 1$，带边界平面网格上 $\operatorname{rank}(d_1^\top) = |F|$，正交余留下的离散调和空间 $\mathcal{H}^1_h = \ker(d_1)\cap\ker(d_0^\top\star_1)$ 的维数分毫不差等于：
$$\dim \mathcal{H}^1_h = |E| - (|V| - 1) - |F| = 1 - (|V| - |E| + |F|) = g = b_1(\Omega)\quad\text{（区域内部孔洞个数！）}$$

以下给出自包含的核心 DEC 正交分解算法代码片段（可直接配合 `SciPy` 稀疏线性求解器运行）：

```python
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

def dec_helmholtz_hodge_2d(vertices: np.ndarray, faces: np.ndarray, omega_edge_fn):
    """
    在二维带孔三角网格 (V, E, F) 上执行精确离散外微分 (DEC) Helmholtz-Hodge 正交分解:
    omega = d0 * alpha  (无旋势场) + star1^{-1} * d1^T * phi (局部涡场) + gamma (调和拓扑环流)
    """
    n_verts, n_faces = len(vertices), len(faces)
    # 1. 提取唯一无向棱并按顶点序号升序 (i < j) 赋予标准定向，组装纯整数矩阵 d0, d1
    edge_dict, d1_rows, d1_cols, d1_vals = {}, [], [], []
    cot_weights = []  # 累加每条棱两侧对角的余切权重 0.5 * cot(theta)

    for f_idx, (i0, i1, i2) in enumerate(faces):
        pts = vertices[[i0, i1, i2]]
        # 确保三角面片逆时针正定向
        if np.cross(pts[1] - pts[0], pts[2] - pts[0]) < 0:
            i1, i2 = i2, i1
        tri = [i0, i1, i2]
        for local_k in range(3):
            u, v, opp = tri[local_k], tri[(local_k + 1) % 3], tri[(local_k + 2) % 3]
            e_key, sign = (u, v) if u < v else (v, u), (1.0 if u < v else -1.0)
            if e_key not in edge_dict:
                edge_dict[e_key] = len(edge_dict)
                cot_weights.append(0.0)
            e_idx = edge_dict[e_key]
            d1_rows.append(f_idx); d1_cols.append(e_idx); d1_vals.append(sign)
            # 计算对角顶点 opp 处的余切值 cot(theta) = (a . b) / |a x b|
            vec_a, vec_b = vertices[u] - vertices[opp], vertices[v] - vertices[opp]
            area2 = abs(vec_a[0] * vec_b[1] - vec_a[1] * vec_b[0])
            cot_weights[e_idx] += 0.5 * np.dot(vec_a, vec_b) / max(area2, 1e-14)

    edges = np.array(list(edge_dict.keys()), dtype=int)
    n_edges = len(edges)
    d0 = sp.csr_matrix(
        (np.hstack([-np.ones(n_edges), np.ones(n_edges)]),
         (np.hstack([np.arange(n_edges), np.arange(n_edges)]),
          np.hstack([edges[:, 0], edges[:, 1]]))),
        shape=(n_edges, n_verts)
    )
    d1 = sp.csr_matrix((d1_vals, (d1_rows, d1_cols)), shape=(n_faces, n_edges))
    assert (d1 @ d0).nnz == 0, "拓扑幂零律 d1 * d0 == 0 必须精确成立！"

    # 2. 构造正定对角离散 Hodge 星矩阵 star1 (对极端钝角做微下界保正定保护)
    w1 = np.maximum(np.array(cot_weights), 1e-6)
    star1, inv_star1 = sp.diags(w1), sp.diags(1.0 / w1)

    # 3. 采样输入 1-形式在每条有向棱上的中点 Simpson 线积分
    p0, p1 = vertices[edges[:, 0]], vertices[edges[:, 1]]
    pm, tangents = 0.5 * (p0 + p1), p1 - p0
    omega = np.sum((omega_edge_fn(p0) + 4.0 * omega_edge_fn(pm) + omega_edge_fn(p1)) / 6.0 * tangents, axis=1)

    # 4. 求解无旋势分量: (d0^T * star1 * d0) alpha = d0^T * star1 * omega (固定 alpha[0]=0 消常数核)
    L0 = (d0.T @ star1 @ d0).tolil()
    rhs0 = d0.T @ (w1 * omega)
    L0[0, :], L0[:, 0], L0[0, 0], rhs0[0] = 0.0, 0.0, 1.0, 0.0
    alpha = spla.spsolve(L0.tocsc(), rhs0)
    omega_grad = d0 @ alpha

    # 5. 求解无散局部涡分量: (d1 * star1^{-1} * d1^T) phi = d1 * omega (带边界面片系统严格对称正定)
    L2_dual = (d1 @ inv_star1 @ d1.T).tocsc()
    phi = spla.spsolve(L2_dual, d1 @ omega)
    omega_curl = (1.0 / w1) * (d1.T @ phi)

    # 6. 提取正交残差即为调和拓扑环流 1-形式 (d1 * gamma = 0 且 d0^T * star1 * gamma = 0)
    omega_harm = omega - omega_grad - omega_curl
    return edges, omega, omega_grad, omega_curl, omega_harm, alpha, phi
```

![图 1.5：多连通带孔域上复杂旋涡场的离散外微分（DEC）Helmholtz–Hodge 正交分解](./img/fig_1_5.png)

*图 1.5 二维双孔多连通域上基于离散外微分（DEC）的精确 Helmholtz–Hodge 正交分解。(a) 混合源汇、局部双涡与绕孔环流的输入场及原始–外心对偶网格；(b) 由离散泊松方程解出的无旋势流 $d_0\alpha$；(c) 边界流函数为零的局部无散涡旋场 $\star_1^{-1}d_1^\top\phi$；(d) 正交剩余的二维调和 1-形式 $\omega_{\mathrm{harm}}$，凭借纯整数关联矩阵恒等式 $d_1 d_0 \equiv \mathbf{0}$ 无泄漏地分离出环绕两个拓扑孔洞的净环流模态。*

---

## 1.4 大自然的经济学：最小势能、最小作用量与欧拉–拉格朗日方程

### 1.4.1 物理锚点：从铁丝框肥皂膜到琴弦振动的全局博弈

在 `§1.1–§1.3` 中，我们采用的是“局部会计师”的思维：盯住每一块无穷小控制体，逐点清点进出通量与本构响应。然而，从 17 世纪费马（Pierre de Fermat）提出光走耗时最短路径，到莫佩尔蒂（Maupertuis）、欧拉（Euler）、拉格朗日（Lagrange）与哈密顿（William Rowan Hamilton）建立分析力学，物理学家发现了自然界运行的另一套截然不同却殊途同归的宏大叙事——**变分原理（Variational Principles）**。

把一个扭曲成马鞍状的闭合铁丝框浸入肥皂水中再轻轻提起，附着在铁丝框上的肥皂液膜会在几毫秒内抖动平息，凝固成一张晶莹剔透的光滑曲面。液膜上的每一个水分子并没有拿着尺子去解二阶偏微分方程；整个系统只是在液体表面张力的驱动下，在所有以该铁丝框为边界的无穷多张可能曲面构成的**无穷维构型空间（Configuration Manifold）**中，滑向了总表面能（即曲面总面积）最小的谷底！同理，静电场在导体间自动排布成总静电能极小的构型，弹性悬索自动下垂成重力势能最低的悬链线，而一根两端固定的吉他琴弦在拨动后的动态演化，则是使时空积分上的 **Hamilton 作用量（Action）**取得一阶驻点（Stationary Point）。

---

### 1.4.2 静态平衡变分：无穷维能量地形、欧拉–拉格朗日方程与自然边界条件

设 $\Omega \subset \mathbb{R}^n$ 为有界光滑开区域，标量状态场 $u: \bar{\Omega} \to \mathbb{R}$（例如弹性膜竖直挠度、静电势或稳态序参量）的总势能由局部能量密度 $F(x, z, p): \bar{\Omega} \times \mathbb{R} \times \mathbb{R}^n \to \mathbb{R}$（假定 $F \in C^2$，其中 $z \in \mathbb{R}$ 代入函数值 $u(x)$，$p = (p_1, \dots, p_n) \in \mathbb{R}^n$ 代入梯度向量 $\nabla u(x)$）积分给出：

$$\mathcal{E}[u] := \int_\Omega F\big(x, u(x), \nabla u(x)\big)\,dx. \tag{1.24}$$

在有限维微积分中，可微函数 $f: \mathbb{R}^N \to \mathbb{R}$ 在极值点 $x_*$ 处沿任意方向向量 $v \in \mathbb{R}^N$ 的方向导数 $\left.\frac{d}{d\varepsilon}\right|_{\varepsilon=0} f(x_* + \varepsilon v) = \nabla f(x_*)\cdot v$ 必为零。将这一几何直觉原封不动地搬上无穷维函数空间：我们取真实平衡态 $u$，给它叠加上任意一个光滑微扰检验场 $\varepsilon\varphi(x)$（$\varepsilon \in \mathbb{R}$ 为实小参数，$\varphi$ 扮演无穷维构型流形在点 $u$ 处的**切向量**！），定义 $\mathcal{E}$ 在 $u$ 处沿方向 $\varphi$ 的 **Gâteaux 一阶变分（First Variation）**为：

$$\delta\mathcal{E}[u](\varphi) := \left.\frac{d}{d\varepsilon}\right|_{\varepsilon=0} \mathcal{E}[u + \varepsilon\varphi]. \tag{1.25}$$

若对容许切空间中的一切检验扰动 $\varphi$ 均有 $\delta\mathcal{E}[u](\varphi) = 0$，则称 $u$ 为泛函 $\mathcal{E}$ 的**驻点（Stationary / Critical Point）**。

**定理 1.5（欧拉–拉格朗日方程与本质/自然边界条件二分法）** 设 $u \in C^2(\bar{\Omega})$ 为能量泛函 (1.24) 在对应容许函数类中的局部极小值点（或一般驻点）：
1. **固定边界变分（本质 Dirichlet 边界条件）**：若在容许类中预先强制锁死边界值 $\mathcal{A}_D = \{v \in C^2(\bar{\Omega}) : v|_{\partial\Omega} = g\}$，则容许扰动满足 $\varphi|_{\partial\Omega} = 0$，且 $u$ 必在 $\Omega$ 内部满足二阶**欧拉–拉格朗日偏微分方程（Euler–Lagrange Equation）**：
   $$-\nabla\cdot\Big(\nabla_p F\big(x, u(x), \nabla u(x)\big)\Big) + \frac{\partial F}{\partial z}\big(x, u(x), \nabla u(x)\big) = 0, \qquad x \in \Omega, \tag{1.26}$$
   其中 $\nabla_p F = \left(\frac{\partial F}{\partial p_1}, \dots, \frac{\partial F}{\partial p_n}\right)$。
2. **自由边界变分（自然 Neumann 通量边界条件）**：若边界值不做任何人为预先限制（即容许类为全体 $C^2(\bar{\Omega})$），则驻点 $u$ 不仅在 $\Omega$ 内部满足同一方程 (1.26)，而且在边界 $\partial\Omega$ 上**自动被迫满足无外力自然边界条件**：
   $$\nabla_p F\big(x, u(x), \nabla u(x)\big)\cdot\boldsymbol{\nu}(x) = 0, \qquad x \in \partial\Omega. \tag{1.27}$$
   （若泛函额外包含边界载荷做功项 $-\int_{\partial\Omega} h(x)u(x)\,dS(x)$，则式 (1.27) 右端自动变为 $h(x)$。）

> **【证明几何策略】** 在一阶变分 $\delta\mathcal{E}[u](\varphi)$ 中，扰动以两种面目出现：函数扰动 $\varphi$ 与梯度扰动 $\nabla\varphi$。由于 $\nabla\varphi$ 与 $\varphi$ 相互绑定，我们无法直接宣布它们的系数各自为零。破局之道正是 `§1.2` 的**高斯散度定理（分部积分）**——把作用在未知任意切向量 $\varphi$ 身上的导数 $\nabla$，“乾坤大挪移”转嫁到已知光滑向量场 $\nabla_p F$ 身上（代价是翻转一个负号并吐出一项边界积分）！随后先用紧支光滑突起函数 $\varphi \in C_c^\infty(\Omega)$（边界附近恒为零，彻底屏蔽边界项）锁定内部 PDE (1.26)；当内部项归零后，若边界允许自由摆动，再用集中在边界点附近的局部帽函数锁死式 (1.27)！

**证明** 因 $u, \varphi \in C^2(\bar{\Omega})$ 且 $F \in C^2$，在有界闭集 $\bar{\Omega}$ 上被积函数对 $\varepsilon$ 的偏导数一致连续，可在积分号下对 $\varepsilon$ 求导并在 $\varepsilon = 0$ 求值：

$$\delta\mathcal{E}[u](\varphi) = \int_\Omega \left[\frac{\partial F}{\partial z}\big(x, u, \nabla u\big)\,\varphi(x) + \sum_{i=1}^n \frac{\partial F}{\partial p_i}\big(x, u, \nabla u\big)\,\frac{\partial\varphi}{\partial x_i}(x)\right] dx.$$

利用乘积散度恒等式 $\nabla_p F \cdot \nabla\varphi = \nabla\cdot(\varphi\,\nabla_p F) - \varphi\,\nabla\cdot(\nabla_p F)$ 结合高斯散度定理，将导数从 $\varphi$ 移走：

$$\delta\mathcal{E}[u](\varphi) = \int_\Omega \left[-\nabla\cdot\big(\nabla_p F(x, u, \nabla u)\big) + \frac{\partial F}{\partial z}(x, u, \nabla u)\right]\varphi(x)\,dx + \int_{\partial\Omega} \big(\nabla_p F(x, u, \nabla u)\cdot\boldsymbol{\nu}(x)\big)\varphi(x)\,dS(x) = 0.$$

**第一步（变分法基本引理导出内部方程）**：无论情形 1 还是情形 2，紧支光滑函数空间 $C_c^\infty(\Omega)$ 均属于容许扰动集（因其支集远离 $\partial\Omega$，在 $\partial\Omega$ 上恒为零），此时边界积分消失。设记连续函数 $E(x) := -\nabla\cdot(\nabla_p F) + \partial_z F$。若存在 $x_0 \in \Omega$ 使 $E(x_0) \neq 0$（不妨设 $E(x_0) > 0$），取小开球 $B(x_0, r) \Subset \Omega$ 使 $E|_{B(x_0,r)} \ge c_0 > 0$，并在球内构造标准光滑非负突起函数 $\varphi(x) = \exp\!\left(-\frac{r^2}{r^2 - |x - x_0|^2}\right)\mathbf{1}_{|x-x_0|<r} \in C_c^\infty(\Omega)$。则 $\int_\Omega E(x)\varphi(x)\,dx \ge c_0\int_{B(x_0,r)}\varphi(x)\,dx > 0$，矛盾！故 $E(x) \equiv 0$ 于 $\Omega$ 内，证得式 (1.26)。

**第二步（自由边界导出自然通量条件）**：在情形 2 中，既然内部被积括号已在 $\Omega$ 上恒等于零，一阶变分精确退化为纯边界积分 $\int_{\partial\Omega} (\nabla_p F\cdot\boldsymbol{\nu})\varphi\,dS = 0,\ \forall\,\varphi \in C^2(\bar{\Omega})$。若存在边界点 $y_0 \in \partial\Omega$ 使连续函数 $B(y) := (\nabla_p F\cdot\boldsymbol{\nu})(y) > 0$，取以 $y_0$ 为中心的三维小开球 $B(y_0, \delta)$ 使 $B|_{\partial\Omega \cap B(y_0,\delta)} > 0$，取全空间光滑非负截断帽函数 $\varphi \in C_c^\infty(B(y_0, \delta))$（在 $y_0$ 处严格为正），限制到 $\bar{\Omega}$ 即得 $\int_{\partial\Omega} B(y)\varphi(y)\,dS(y) > 0$，矛盾！故式 (1.27) 处处成立。$\blacksquare$

让我们立即检阅定理 1.5 结出的丰硕物理果实：
- **肥皂膜极小曲面与线性化 Dirichlet 原理**：函数图像 $x_{n+1} = u(x)$ 在 $\mathbb{R}^{n+1}$ 中的诱导黎曼度量矩阵为 $g_{ij} = \delta_{ij} + \partial_i u\,\partial_j u$（秩一摄动行列式 $\det g = 1 + |\nabla u|^2$），故表面张力能正比于面积泛函 $\mathcal{A}[u] = \int_\Omega \sqrt{1 + |\nabla u|^2}\,dx$（这里 $F(p) = \sqrt{1 + |p|^2}$，$\nabla_p F = \frac{p}{\sqrt{1+|p|^2}}$）。代入式 (1.26) 立得第 22 章 §22.1 的**拟线性极小曲面方程** $-\nabla\cdot\left(\frac{\nabla u}{\sqrt{1+|\nabla u|^2}}\right) = 0$（几何意义：平均曲率处处为零！）。而在微幅下垂近似 $|\nabla u| \ll 1$ 下作泰勒展开 $\sqrt{1 + |\nabla u|^2} = 1 + \frac{1}{2}|\nabla u|^2 + O(|\nabla u|^4)$，扣除常数底面积并加上外力载荷密度 $f(x)u(x)$，便得到贯穿全书的二次 **Dirichlet 能量泛函**：
  $$\mathcal{D}[u] = \int_\Omega \left(\frac{1}{2}|\nabla u(x)|^2 - f(x)u(x)\right) dx \quad \xrightarrow{\text{式 (1.26)}} \quad -\Delta u = f.$$
  并且看式 (1.27)：如果薄膜部分边缘套在光滑竖直立柱套环上允许自由上下滑动（无外力自由边界），变分原理自动给出边界垂直正交条件 $\nabla u\cdot\boldsymbol{\nu} = \frac{\partial u}{\partial\boldsymbol{\nu}} = 0$！这解释了为什么在第 12 章有限元与弱解理论中，Dirichlet 条件 $u = g$ 必须强行写进函数空间定义（称为**本质边界条件**），而 Neumann 通量条件 $\partial_{\boldsymbol{\nu}} u = h$ 却无需限制试探空间、纯粹从分部积分中“自然涌现”（称为**自然边界条件**）！

> **【严格数学警示：能量有下界就一定存在 $C^2$ 极小值点吗？】**
> 定理 1.5 的逻辑方向是“**假如**存在光滑极小点 $u \in C^2$，则 $u$ 必满足欧拉–拉格朗日方程”。19 世纪高斯与黎曼曾想当然地认为反方向不证自明：既然非负能量 $\mathcal{E}[u] \ge 0$ 必有有限下确界 $\inf \mathcal{E} \ge 0$，总该有个光滑函数取到这个最小值吧？1870 年，卡尔·魏尔斯特拉斯（Karl Weierstrass）抛出了一枚震惊数学界的反例炸弹：考察闭区间 $[-1, 1]$ 上极其温顺的一维二次泛函
> $$\mathcal{E}_W[u] := \int_{-1}^1 x^2 \big(u'(x)\big)^2\,dx, \qquad u \in C^1([-1, 1]),\quad u(-1) = -1,\ u(1) = +1.$$
> 一方面显然 $\mathcal{E}_W[u] \ge 0$；取光滑函数族 $u_\varepsilon(x) = \frac{\arctan(x/\varepsilon)}{\arctan(1/\varepsilon)}\ (\varepsilon > 0)$，算得 $\mathcal{E}_W[u_\varepsilon] \le \frac{1}{\arctan^2(1/\varepsilon)}\int_{-1}^1 \frac{\varepsilon^2 x^2}{(x^2+\varepsilon^2)^2}\,dx < \frac{2\varepsilon}{\arctan^2(1/\varepsilon)} \to 0\ (\varepsilon \downarrow 0)$，因此下确界精确等于 $\inf \mathcal{E}_W = 0$！然而，假如存在某个 $u \in C^1([-1,1])$ 使 $\mathcal{E}_W[u] = 0$，则在一切 $x \neq 0$ 处必有 $u'(x) = 0$，由 $u'$ 在原点连续知 $u$ 必为全局常数，绝对不可能同时满足 $u(-1) = -1$ 与 $u(1) = +1$！极小化序列 $u_\varepsilon(x)$ 在极限下蜕变成了原点跳变的阶跃符号函数 $\operatorname{sgn}(x)$，逃出了经典光滑空间！正是这一百年危机，直接催生了本书第三卷第 11 章 **Sobolev 弱导数空间**与第 12 章 §12.1 希尔伯特**变分直接法**的伟大诞生。

![图 1.6：无穷维构型流形上的势能谷底极小化与拉格朗日作用量鞍点驻相几何](./img/fig_1_6.png)

*图 1.6 静态最小势能原理与动态 Hamilton 驻相作用量原理的无穷维地形对比。(a) 椭圆型平衡问题对应正定强制的凸能量碗，平衡解 $u_*$ 位于全局谷底；(b) 双曲型波动演化因拉格朗日密度取“动能减势能”，使作用量泛函 $\mathcal{S}[u]$ 在无穷维时空历史流形上呈现向上（时间高频）与向下（空间高频）双向无限延伸的马鞍面，真实波动解位于一阶导数为零的鞍点。*

---

### 1.4.3 动态演化变分：Hamilton 驻相作用量原理与双曲波动鞍点

当我们从静态平衡迈向随时间演化的动力学系统（如弹性弦/膜振动、电磁场演化或相对论标量场）时，大自然极值化的目标不再是“动能加势能”，而是时间区间 $[t_1, t_2]$ 上**动能密度减去势能密度**的时空积分——**Hamilton 作用量泛函（Action Functional）**：

$$\mathcal{S}[u] := \int_{t_1}^{t_2}\int_\Omega \mathcal{L}\big(x, t, u(x,t), \nabla u(x,t), \partial_t u(x,t)\big)\,dx\,dt, \tag{1.28}$$

其中 $\mathcal{L}(x, t, z, p, q)$ 称为**拉格朗日密度（Lagrangian Density）**，$q$ 槽位代入时间导数 $\partial_t u$。以面密度为 $\rho_0$、张力系数为 $\tau_0$ 并置于非线性弹性恢复衬底势 $V(u)$ 上的振动薄膜为例，单位面积动能为 $\frac{1}{2}\rho_0(\partial_t u)^2$，单位面积小挠度拉伸加衬底势能为 $\frac{1}{2}\tau_0|\nabla u|^2 + V(u)$，归一化 $\rho_0 = 1,\ c^2 = \tau_0/\rho_0$ 后：

$$\mathcal{L}(u, \nabla u, \partial_t u) = \frac{1}{2}(\partial_t u)^2 - \frac{c^2}{2}|\nabla u|^2 - V(u). \tag{1.29}$$

**Hamilton 驻相作用量原理**断言：固定初末两个时刻的空间场构型 $u(\cdot, t_1) = u_1,\ u(\cdot, t_2) = u_2$（以及空间边界条件），真实物理演化历史 $u(x, t)$ 是作用量 $\mathcal{S}[u]$ 对一切在 $t = t_1, t_2$ 及 $\partial\Omega$ 处归零的光滑时空微扰 $\varphi \in C_c^\infty(\Omega \times (t_1, t_2))$ 的一阶驻点 $\delta\mathcal{S}[u](\varphi) = 0$。

为什么这里必须严谨地称为**“驻点/鞍点原理”**而非通俗误传的“最小作用量原理”？观察式 (1.29) 中时间导数平方前的 $+1$ 与空间梯度平方前的 $-c^2$：若叠加一个快速时间颤动 $\varphi_k(x,t) = k^{-1/2}\sin(kt)\chi(x,t)$，当 $k\to\infty$ 时 $(\partial_t\varphi_k)^2 \sim k$ 使 $\mathcal{S} \to +\infty$；反之叠加一个细密空间波纹 $\tilde{\varphi}_k(x,t) = k^{-1/2}\sin(k x_1)\chi(x,t)$，当 $k\to\infty$ 时 $-c^2|\nabla\tilde{\varphi}_k|^2 \sim -c^2 k$ 使 $\mathcal{S} \to -\infty$！作用量泛函在无穷维时空构型流形上既无上界也无下界，是一张典型的无穷维**马鞍面（Saddle Surface）**（图 1.6(b)，这与量子力学 Feynman 路径积分 $\int \mathcal{D}u\, e^{\frac{i}{\hbar}\mathcal{S}[u]}$ 在经典极限 $\hbar \to 0$ 下的驻相相长干涉完全同源！）。

将时空合并为 $(n+1)$ 维坐标 $(x^0, x^1, \dots, x^n) = (t, x_1, \dots, x_n)$（时空偏导简记为 $\partial_\mu = \frac{\partial}{\partial x^\mu},\ \mu = 0, 1, \dots, n$），把定理 1.5 的分部积分应用于 $\Omega \times (t_1, t_2)$，立即导出动力学欧拉–拉格朗日算子方程：

$$\operatorname{EL}[u] := -\frac{\partial}{\partial t}\!\left(\frac{\partial\mathcal{L}}{\partial(\partial_t u)}\right) - \nabla\cdot\Big(\nabla_{\nabla u}\mathcal{L}\Big) + \frac{\partial\mathcal{L}}{\partial u} = 0. \tag{1.30}$$

将式 (1.29) 代入式 (1.30)（乘 $-1$ 整理），一举吐出双曲波动方程（$V \equiv 0$）与相对论量子场论的**非线性 Klein–Gordon / Sine–Gordon 方程**（当 $V(u) = \frac{1}{2}m^2 u^2 + \frac{\lambda}{4}u^4$ 或 $1 - \cos u$，见第 7 章与第 16 章 §16.5）：

$$\Box u + V'(u) = \partial_t^2 u - c^2 \Delta u + V'(u) = 0! \tag{1.31}$$

---

### 1.4.4 诺特定理与能量–动量张量：揭破全书“乘子法估计”的物理密码

1918 年，艾米·诺特（Emmy Noether）发表了二十世纪数学物理学最璀璨的定理之一：**作用量泛函的每一个连续单参数李群对称性，都自动且必然对应着偏微分方程解的一条局部散度守恒律！**

在整本教材的后续三十一章中，读者将会无数次遇到偏微分方程分析学家的核心绝技——**乘子法（Multiplier Method）**：对波动方程乘 $\partial_t u$ 积分得到能量守恒，乘 $\nabla u$ 积分得到动量通量，对椭圆/色散方程乘扩张算子 $x\cdot\nabla u + \frac{n-2}{2}u$ 得到 Pohozaev 恒等式与 Morawetz 单调估计，对薛定谔方程乘 $-iu$ 得到质量守恒。传统教材往往把这些乘子当作“祖传神仙凑数技巧”直接塞给学生；而诺特定理将一劳永逸地揭穿底牌——**每一个神奇的分析乘子 $Q$，分毫不差正是原方程某个连续对称变换群在解流形上的无穷小切生成元！**

**定理 1.6（经典场论诺特定理与正则能量–动量张量）** 设时空坐标记为 $x = (x^0, x^1, \dots, x^n) = (t, x_1, \dots, x_n)$，拉格朗日密度为 $\mathcal{L}(x, u, \partial u) \in C^2$。假设单参数光滑变换族 $x^\mu \mapsto \tilde{x}^\mu(s) = x^\mu + s X^\mu(x) + O(s^2)$、$u \mapsto \tilde{u}(s) = u + s\Phi(x, u) + O(s^2)$（$s \in (-\varepsilon, \varepsilon)$）是作用量 $\mathcal{S}[u]$ 的**变分对称性**（或相差一个全散度规范项 $\partial_\mu \Lambda^\mu$），即在无穷小阶上满足作用量不变性：

$$\left.\frac{d}{ds}\right|_{s=0} \Big[\mathcal{L}\big(\tilde{x}(s), \tilde{u}(s), \tilde{\partial}\tilde{u}(s)\big)\,\det\!\Big(\frac{\partial\tilde{x}(s)}{\partial x}\Big)\Big] = \sum_{\mu=0}^n \partial_\mu \Lambda^\mu(x, u).$$

记固定时空点 $x$ 处场截面的**特征演化生成元（Characteristic Multiplier）**为：

$$Q(x, u, \partial u) := \Phi(x, u) - \sum_{\nu=0}^n X^\nu(x)\,\partial_\nu u(x), \tag{1.32}$$

并定义四维/时空 **Noether 守恒流矢量** $J^\mu\ (\mu = 0, 1, \dots, n)$ 为：

$$J^\mu := \frac{\partial\mathcal{L}}{\partial(\partial_\mu u)}\, Q + \mathcal{L}\, X^\mu - \Lambda^\mu. \tag{1.33}$$

则对**任意** $C^2$ 函数 $u(x)$（甚至无需事先是解！），恒有精确算子乘子恒等式：

$$\sum_{\mu=0}^n \partial_\mu J^\mu = \operatorname{EL}[u]\cdot Q, \qquad \text{其中 }\operatorname{EL}[u] = -\sum_{\mu=0}^n \partial_\mu\!\left(\frac{\partial\mathcal{L}}{\partial(\partial_\mu u)}\right) + \frac{\partial\mathcal{L}}{\partial u}. \tag{1.34}$$

特别地，每当 $u$ 是欧拉–拉格朗日方程 $\operatorname{EL}[u] = 0$ 的光滑解时，必满足严格的**局部时空守恒律** $\partial_t J^0 + \nabla\cdot\mathbf{J}_{\mathrm{space}} = 0$！

> **【证明几何策略】** 为什么会出现组合 $Q = \Phi - X^\nu\partial_\nu u$？想象解的图像曲面 $\operatorname{Graph}(u)$ 在 $(x, u)$ 丛空间中沿向量场 $(X, \Phi)$ 平移：水平方向把底座推走了 $s X$，垂直方向把高度抬升了 $s\Phi$；站在原地不动的观察点 $x$ 抬头看新曲面，看到的净垂直高度变化量恰好是 $s(\Phi - X^\nu\partial_\nu u) = s Q$！一旦切换为原地垂直变形 $u \mapsto u + s Q$，计算就退化为纯粹的链式求导加引理 1.1 的雅可比迹公式 $\left.\frac{d}{ds}\right|_{s=0}\det(\frac{\partial\tilde{x}}{\partial x}) = \partial_\mu X^\mu$！

**证明** 在变换 $\tilde{x}^\mu = x^\mu + s X^\mu + O(s^2)$ 下，逆雅可比矩阵展开为 $\frac{\partial x^\lambda}{\partial\tilde{x}^\mu} = \delta^\lambda_\mu - s\,\partial_\mu X^\lambda + O(s^2)$，故导数变换为：
$$\frac{\partial\tilde{u}}{\partial\tilde{x}^\mu} = \big(\partial_\lambda u + s\,\partial_\lambda\Phi + O(s^2)\big)\big(\delta^\lambda_\mu - s\,\partial_\mu X^\lambda + O(s^2)\big) = \partial_\mu u + s\big(\partial_\mu\Phi - (\partial_\mu X^\lambda)\partial_\lambda u\big) + O(s^2).$$
注意到将 $Q = \Phi - X^\lambda\partial_\lambda u$ 对 $x^\mu$ 求导得 $\partial_\mu Q = \partial_\mu\Phi - (\partial_\mu X^\lambda)\partial_\lambda u - X^\lambda\partial_\mu\partial_\lambda u$，即上述一阶修正项恰好等于 $\partial_\mu Q + X^\lambda\partial_\lambda(\partial_\mu u)$！同时体积雅可比行列式对 $s$ 在 $0$ 处的导数为 $\partial_\mu X^\mu$。对对称性假设左边求 $s=0$ 导数（爱因斯坦求和约定对重复上下指标 $\mu,\lambda \in \{0,\dots,n\}$ 求和）：

$$\begin{aligned}
\partial_\mu \Lambda^\mu &= \left[\frac{\partial\mathcal{L}}{\partial x^\lambda} X^\lambda + \frac{\partial\mathcal{L}}{\partial u}\Phi + \frac{\partial\mathcal{L}}{\partial(\partial_\mu u)}\big(\partial_\mu Q + X^\lambda\partial_\lambda\partial_\mu u\big)\right] + \mathcal{L}\,\partial_\mu X^\mu \\
&= \underbrace{\left[\frac{\partial\mathcal{L}}{\partial x^\lambda} + \frac{\partial\mathcal{L}}{\partial u}\partial_\lambda u + \frac{\partial\mathcal{L}}{\partial(\partial_\mu u)}\partial_\lambda(\partial_\mu u)\right]}_{=\,\text{全导数 }\partial_\lambda \mathcal{L}} X^\lambda + \mathcal{L}\,\partial_\mu X^\mu + \frac{\partial\mathcal{L}}{\partial u}\big(\Phi - X^\lambda\partial_\lambda u\big) + \frac{\partial\mathcal{L}}{\partial(\partial_\mu u)}\,\partial_\mu Q \\
&= \partial_\mu\big(\mathcal{L} X^\mu\big) + \frac{\partial\mathcal{L}}{\partial u} Q + \partial_\mu\!\left(\frac{\partial\mathcal{L}}{\partial(\partial_\mu u)} Q\right) - \partial_\mu\!\left(\frac{\partial\mathcal{L}}{\partial(\partial_\mu u)}\right) Q.
\end{aligned}$$

将 $\partial_\mu\Lambda^\mu$ 移到左合并散度，立即得到 $\partial_\mu\!\left(\frac{\partial\mathcal{L}}{\partial(\partial_\mu u)} Q + \mathcal{L} X^\mu - \Lambda^\mu\right) = \left[-\partial_\mu\!\left(\frac{\partial\mathcal{L}}{\partial(\partial_\mu u)}\right) + \frac{\partial\mathcal{L}}{\partial u}\right] Q = \operatorname{EL}[u]\cdot Q$，证毕！$\blacksquare$

请驻足品味恒等式 (1.34) $\partial_\mu J^\mu = \operatorname{EL}[u]\cdot Q$ 的雷霆万钧之力！设介质在时空中均匀定常，即 $\mathcal{L} = \mathcal{L}(u, \partial u)$ 不显含 $(x, t)$，则作用量在全体 $(n+1)$ 个坐标轴方向的**时空刚体平移** $x^\mu \mapsto x^\mu + s\delta^\mu_\nu\ (\Phi = 0,\ \Lambda^\mu = 0)$ 下严格不变！此时对应第 $\nu$ 方向平移的特征乘子正是 **$Q_{(\nu)} = -\partial_\nu u$**，由此一次性锻造出 $(n+1)\times(n+1)$ 阶**正则能量–动量张量（Canonical Energy–Momentum Tensor）**（取负号使 $00$ 分量为正能量）：

$$T^\mu{}_\nu := -J^\mu_{(\nu)} = \frac{\partial\mathcal{L}}{\partial(\partial_\mu u)}\,\partial_\nu u - \delta^\mu_\nu\,\mathcal{L}, \qquad \sum_{\mu=0}^n \partial_\mu T^\mu{}_\nu = \big(-\operatorname{EL}[u]\big)\cdot\partial_\nu u = 0! \tag{1.35}$$

将非线性波动拉格朗日量 (1.29) 代入式 (1.35)：
1. **时间平移不变性（$\nu = 0$，乘子 $Q_{(0)} = -\partial_t u$）$\implies$ 局部机械能守恒律**：
   - 能量密度 $e := T^0{}_0 = (\partial_t u)^2 - \mathcal{L} = \frac{1}{2}(\partial_t u)^2 + \frac{c^2}{2}|\nabla u|^2 + V(u)$（负号全部翻正，动能与势能完美相加！）；
   - 能流密度矢量（声学/波动版坡印廷能流矢量）$P^i := T^i{}_0 = -c^2(\partial_t u)(\partial_{x_i} u)$；
   - 式 (1.34) 给出 $\partial_t e + \nabla\cdot\mathbf{P} = (\Box u + V'(u))\cdot\partial_t u = 0$！这正是第 7 章 §7.4 在截头光锥上证明波动有限传播速度的核心恒等式！
2. **空间平移不变性（$\nu = j \in \{1,\dots,n\}$，乘子 $Q_{(j)} = -\partial_{x_j} u$）$\implies$ 波场动量与辐射压应力守恒律**：
   - 场动量密度 $p_j := T^0{}_j = (\partial_t u)(\partial_{x_j} u)$；
   - 空间 Maxwell/弹性应力张量 $T^i{}_j = -c^2(\partial_{x_i} u)(\partial_{x_j} u) - \delta^i_j\mathcal{L}$，满足 $\partial_t p_j + \sum_{i=1}^n \partial_{x_i} T^i{}_j = 0$（当无时间依赖 $\partial_t u \equiv 0$ 时退化为椭圆方程的静力应力散度恒等式）！
3. **空间膨胀标度对称性与复相位旋转对称性**：当自由无质量波动或临界泊松方程 $-\Delta u = |u|^{\frac{4}{n-2}}u$ 在标度伸缩 $x \mapsto e^s x,\ u \mapsto e^{-\frac{n-2}{2}s}u$ 下作用量不变时，式 (1.32) 给出的特征乘子分毫不差正是 **$Q_{\mathrm{scale}} = -\left(x\cdot\nabla u + \frac{n-2}{2}u\right)$**（第 12/24 章 Pohozaev 非存在性恒等式与第 17 章 Morawetz/Virial 乘子的真身！）；而复值薛定谔场在规范旋转 $u \mapsto e^{-is}u$ 下的特征乘子正是 **$Q_{\mathrm{phase}} = -iu$**（导出量子概率流守恒）！

![图 1.7：诺特定理的对称性流管与局部能量-动量守恒通量的几何锻造](./img/fig_1_7.png)

*图 1.7 诺特定理的几何机制与偏微分方程“乘子法”的对称性总密码。(a) 连续对称变换 $(X^\mu, \Phi)$ 对场截面 $\operatorname{Graph}(u)$ 的推移在固定时空点 $x$ 处等价于纯垂直特征变分 $Q = \Phi - X^\nu\partial_\nu u$；(b) 时间平移、空间平移、标度扩张与相位旋转四类对称性通过同一算子恒等式 $\partial_\mu J^\mu = \operatorname{EL}[u]\cdot Q$ 自动锻造出贯穿全书的能量、动量、Pohozaev/Virial 与质量守恒律。*

---

## 1.5 量纲分析、标度变换群与自相似性：不解方程先知解的骨架

### 1.5.1 物理传奇：G. I. Taylor 如何凭一叠公开杂志照片算出绝密核爆当量？

1945 年 7 月 16 日凌晨 5 时 29 分，人类历史上第一颗原子弹（代号“Trinity”）在美国新墨西哥州阿拉莫戈多沙漠引爆。在冷战铁幕初降的年代，这颗核弹释放的总能量当量 $E_0$ 是美国军方最高等级的国家机密。然而到了 1947 年，美国政府认为单纯公布几张高速摄影火球膨胀照片无伤大雅，便准许朱利安·麦克（J. E. Mack）在大众画报《生活》（*Life*）杂志上发表了一组标有毫秒时间戳（从 $0.10\ \mathrm{ms}$ 到 $62.0\ \mathrm{ms}$）与地面比例尺的火球照片。

远在剑桥大学的英国流体力学巨匠杰弗里·英格拉姆·泰勒爵士（Sir G. I. Taylor，与苏联学者 L. I. Sedov、美国数学家 J. von Neumann 各自独立完成了理论推导）拿到了这本普通杂志。他仅仅用一把直尺量出照片中不同时刻 $t$ 对应的球形激波火球半径 $R(t)$，结合新墨西哥州沙漠空气的常温密度 $\rho_0 \approx 1.25\ \mathrm{kg/m^3}$，在没有超级计算机、甚至无需完整求解三维非线性偏微分方程初边值问题的情况下，于 1950 年公开发表论文，推算出 Trinity 核试验释放的机械能约为 $7.19 \times 10^{13}\ \mathrm{J}$（折合 $1.72$ 万吨 TNT 当量，计入热辐射损失后与数十年后解密的真实总当量约 $2.1$ 万吨 TNT 惊人吻合！），令五角大楼举座皆惊。

Taylor 手中这把未卜先知的魔杖，正是贯穿现代偏微分方程先验估计、临界空间分类与奇点吹胀分析的核心几何武器——**量纲分析（Dimensional Analysis）与李群标度对称性（Scaling Symmetry Groups）**。

---

### 1.5.2 Buckingham $\Pi$ 定理：用单位缩放群砍掉多余自变量

一切客观物理定律都必须独立于人类主观选取的度量衡单位（无论用米还是英尺、秒还是小时，物理现象本身绝不改变）。将这句朴素的哲学翻译为几何语言：**每一个基本物理量纲（如长度 $L$、时间 $T$、质量 $M$、温度 $\Theta$）的单位换算 $D_i \mapsto \lambda_i D_i\ (\lambda_i > 0)$，都生成正实数乘法李群 $(\mathbb{R}_+)^k$ 在全体物理变量空间上的一个对角标度群作用；物理定律的量纲齐次性，精确等价于解流形在该群作用下的不变性！**

**定理 1.7（Buckingham $\Pi$ 定理的几何形式）** 设某一物理规律关联了 $m$ 个正实数物理量 $(q_1, q_2, \dots, q_m)$，其物理量纲由 $k$ 个相互独立的基本量纲 $(D_1, \dots, D_k)$ 表出：$[q_j] = \prod_{i=1}^k D_i^{M_{ij}}$，记 $k \times m$ 阶**量纲指数矩阵**为 $M = (M_{ij})$，其秩为 $r = \operatorname{rank}(M)$。
则线性齐次方程组 $M \mathbf{w} = \mathbf{0}$ 存在 $m - r$ 个线性无关解向量 $\mathbf{w}^{(1)}, \dots, \mathbf{w}^{(m-r)} \in \mathbb{R}^m$，对应构造出 $m - r$ 个功能独立的**无量纲 $\Pi$-不变量**：

$$\Pi_\ell := \prod_{j=1}^m q_j^{w_j^{(\ell)}}, \qquad \ell = 1, 2, \dots, m - r. \tag{1.36}$$

任何满足量纲齐次性的物理关系 $f(q_1, \dots, q_m) = 0$，必可降维约化为仅含 $m - r$ 个无量纲不变量的等价方程 $F(\Pi_1, \dots, \Pi_{m-r}) = 0$！

**证明** 对正物理量取对数坐标 $y_j = \ln q_j \in \mathbb{R}^m$，基本单位缩放 $D_i \mapsto e^{s_i} D_i\ (\mathbf{s} \in \mathbb{R}^k)$ 在对数空间中表现为仿射平移 $\mathbf{y} \mapsto \mathbf{y} + M^\top \mathbf{s}$。量纲齐次条件意味着零点集超曲面 $\Sigma = \{\mathbf{y} : f(e^{y_1}, \dots, e^{y_m}) = 0\}$ 沿着列空间 $\operatorname{im}(M^\top)$（维数为 $r$）平移不变。由线性代数正交直和分解 $\mathbb{R}^m = \operatorname{im}(M^\top) \oplus \ker(M)$，$\Sigma$ 完全由其在正交补空间 $\ker(M)$（维数为 $m - r$，以 $\mathbf{w}^{(1)}, \dots, \mathbf{w}^{(m-r)}$ 为基底）上的投影决定。而 $\mathbf{w}^{(\ell)}\cdot \mathbf{y} = \sum_{j=1}^m w_j^{(\ell)}\ln q_j = \ln \Pi_\ell$，取指数还原即证定理！$\blacksquare$

让我们连续用两个震撼实例，见证定理 1.7 如何在三行代数之内直接锁死偏微分方程基本解的解析骨架！

#### 实例一：$n$ 维全空间热传导基本解（热核）的骨架预测
在 $t = 0$ 时刻将总热量 $Q_0$ 瞬间集中注入 $\mathbb{R}^n$ 原点，求解热扩散方程 $\partial_t u - \kappa\Delta u = 0\ (x \in \mathbb{R}^n, t > 0)$，由热量守恒（定理 1.1）知在一切 $t > 0$ 时刻积分 $\int_{\mathbb{R}^n} u(x, t)\,dx \equiv Q_0$（此处已将比热容归入 $Q_0$，故 $[Q_0] = \Theta L^n$）。
清点关联物理量：由旋转对称性，温度 $u$ 仅依赖于 $(u,\, r = |x|,\, t,\, \kappa,\, Q_0)$ 共 $m = 5$ 个变量，涉及 $k = 3$ 个独立基本量纲 $(L, T, \Theta)$：
$$[u] = \Theta, \qquad [r] = L, \qquad [t] = T, \qquad [\kappa] = L^2 T^{-1}, \qquad [Q_0] = \Theta L^n.$$
量纲矩阵秩 $r = 3$，故只存在 $5 - 3 = 2$ 个独立无量纲组合！肉眼即可写出：
$$\Pi_1 = \frac{|x|}{\sqrt{\kappa t}}, \qquad \Pi_2 = \frac{u\,(\kappa t)^{n/2}}{Q_0}.$$
由定理 1.7，$\Pi_2 = F(\Pi_1)$，一行解出 $n$ 维热核的普适自相似形式（将在第 6 章 §6.1 精确算出 $F(\xi) = (4\pi)^{-n/2} e^{-\xi^2/4}$）：

$$u(x, t) = \frac{Q_0}{(\kappa t)^{n/2}}\, F\!\left(\frac{|x|}{\sqrt{\kappa t}}\right)! \tag{1.37}$$

连一个导数都没算，我们已经获知两大核心物理定律：（1）热扩散特征宽度按抛物律 $|x| \sim \sqrt{\kappa t}$ 扩张；（2）峰值温度按空间维数幂律 $t^{-n/2}$ 衰减！

#### 实例二：Taylor–Sedov 强点爆炸冲击波 $t^{2/5}$ 半径律推导
回到 1945 年 Trinity 核爆现场！在引爆后毫秒至数十毫秒的**强激波阶段**，火球边缘冲击波阵面压强高达数百至数万个大气压，远远超过环境静止空气的初始大气压 $p_0 \approx 10^5\ \mathrm{Pa}$（$p_1 \gg p_0$）。Taylor 敏锐地洞察到：**在这一阶段，环境背景气压 $p_0$ 太过微弱，完全可以从控制参数表中抹去！**（唯有到了晚期冲击波衰减为普通声波时，$p_0$ 才会重新接管并过渡到定常声速 $R \sim c_0 t$。）
于是，球形冲击波半径 $R$ 所依赖的有量纲物理参数只剩下区区 $m = 4$ 个：半径 $R$、时间 $t$、瞬时释放总能量 $E_0$、环境空气初始密度 $\rho_0$（空气绝热指数 $\gamma = c_p / c_v \approx 1.4$ 本身已是无量纲常数）！在基本量纲 $(M, L, T)$ 下：
$$[R] = L, \qquad [t] = T, \qquad [E_0] = M L^2 T^{-2}, \qquad [\rho_0] = M L^{-3}.$$
$m = 4$ 个变量，独立基本量纲数 $r = 3$——由 Buckingham $\Pi$ 定理，只存在 **$4 - 3 = 1$ 个唯一无量纲量 $\Pi$**！设 $\Pi = R\, E_0^{-a} \rho_0^{-b} t^{-c}$ 无量纲：
$$M^0 L^0 T^0 = L^1 \big(M L^2 T^{-2}\big)^{-a} \big(M L^{-3}\big)^{-b} T^{-c} = M^{-a-b}\, L^{1 - 2a + 3b}\, T^{2a - c}.$$
口算三元一次方程组：$-a - b = 0 \implies b = -a$；代入长度指数 $1 - 2a - 3a = 0 \implies a = \frac{1}{5},\ b = -\frac{1}{5}$；代入时间指数 $c = 2a = \frac{2}{5}$！既然只有一个无量纲参数，它必然等于某个仅依赖绝热指数 $\gamma$ 的无量纲常数 $S(\gamma)$：

$$R(t) = S(\gamma)\left(\frac{E_0}{\rho_0}\right)^{1/5} t^{2/5} \iff \log_{10} R(t) = \frac{2}{5}\log_{10} t + \frac{1}{5}\log_{10}\!\left(\frac{S(\gamma)^5 E_0}{\rho_0}\right)! \tag{1.38}$$

这便是名垂青史的 **Taylor–Sedov 五分之二次幂律**！它做出两个惊人预言：（1）把麦克拍摄的照片数据点画在双对数坐标纸 $(\log_{10} t, \log_{10} R)$ 上，所有点必须排列在一条**斜率严格等于 $2/5 = 0.40$** 的直线上；（2）一旦通过自相似常微分方程算出空气 $\gamma = 1.4$ 对应的纯数字系数 $S(1.4) \approx 1.033$（$S(1.4)^5 \approx 1.175$），直接读取直线的纵截距，就能立刻反解出绝密核爆总能量 $E_0 = S(\gamma)^{-5} \rho_0 R(t)^5 t^{-2}$！

---

### 1.5.3 李群单参数标度变换、自相似轨道与临界空间预告

即便在纯数学无量纲化之后的偏微分方程（所有物理常数均已归一化为 $1$）中，标度分析非但没有失效，反而升华为**李群单参数标度对称性（One-Parameter Scaling Group）**。

**定义 1.4（偏微分方程的标度变换群与自相似解）** 给定偏微分方程 $\mathcal{N}[u] = 0$，考察带实指数 $(\alpha, \beta, \gamma)$ 的单参数伸缩变换族 $T_\lambda\ (\lambda > 0)$：

$$u_\lambda(x, t) := \lambda^\alpha\, u\big(\lambda^\beta x,\, \lambda^\gamma t\big), \qquad \lambda > 0. \tag{1.39}$$

1. 若每当 $u(x,t)$ 是 $\mathcal{N}[u] = 0$ 的解时，重标度函数 $u_\lambda(x,t)$ 对一切 $\lambda > 0$ 也自动是该方程的解，则称 $\{T_\lambda\}_{\lambda>0}$ 为方程的**标度对称群**。
2. 若某个特殊解 $u$ 自身位于标度群轨道的**不动点**上，即对一切 $\lambda > 0$ 恒有 $u_\lambda(x, t) \equiv u(x, t)$，则称 $u$ 为该标度群下的**自相似解（Self-Similar Solution）**。在正向演化（$t > 0$，$\gamma > 0$）中，取参数 $\lambda = t^{-1/\gamma}$ 代入 $u(x, t) = \lambda^\alpha u(\lambda^\beta x, \lambda^\gamma t)$，立即将 $(n+1)$ 个自变量的偏微分方程降维约化为仅含 $n$ 个**自相似组合变量** $\xi = x / t^{\beta/\gamma}$ 的轮廓方程：
   $$u(x, t) = t^{-\alpha/\gamma}\, U\!\left(\frac{x}{t^{\beta/\gamma}}\right) \qquad \Big(\text{若围绕有限爆破时刻 } T_* \text{ 坍缩，则以 } (T_* - t) \text{ 取代 } t\Big). \tag{1.40}$$

如何寻找使非线性 PDE 保持不变的指数 $(\alpha, \beta, \gamma)$？方法极其透明：将 $u_\lambda$ 代入方程的每一项，由于 $\partial_{x_i} u_\lambda = \lambda^{\alpha + \beta}(\partial_{x_i} u)$、$\partial_t u_\lambda = \lambda^{\alpha + \gamma}(\partial_t u)$，要求**方程中所有参与竞争的主导项前方弹出的 $\lambda$ 幂次完全相等**！

例如，考察地下天然气渗流或高温辐射热波遵循的**多孔介质方程（Porous Medium Equation，第 27 章）** $\partial_t u = \Delta(u^m)\ (m > 1)$，并附加上总质量守恒 $\int_{\mathbb{R}^n} u(x,t)\,dx = M_0$：
- 左端 $\partial_t u_\lambda$ 弹出幂次 $\lambda^{\alpha + \gamma}$；右端 $\Delta(u_\lambda^m)$ 弹出幂次 $\lambda^{m\alpha + 2\beta}$；质量积分 $\int u_\lambda(x,t)\,dx = \lambda^{\alpha - n\beta}\int u(y,\tau)\,dy$ 不变要求 $\alpha - n\beta = 0$。
- 令 $\beta = 1$（以空间缩放 $\lambda x$ 为基准），立解得 $\alpha = n$，以及 $\gamma = (m - 1)n + 2$！
- 代入式 (1.40)，瞬间预言多孔介质点源扩散轮廓必形如 $u(x, t) = t^{-\frac{n}{(m-1)n+2}} U\!\left(x / t^{\frac{1}{(m-1)n+2}}\right)$（著名的 Barenblatt 自相似紧凑支集渗流解，当 $m \to 1^+$ 时精准退化回式 (1.37) 的热核指数 $-n/2$ 与 $1/2$！）。

> **【几何透视：标度不变范数与非线性 PDE 的生死分水岭】**
> 标度变换 $T_\lambda$ 在现代非线性 PDE 理论（第 11、17、20、22、24 章）中还扮演着“听诊器”的至高角色！假设无源非线性方程拥有唯一确定的标度不变族 $u_\lambda(x, t) = \lambda^\alpha u(\lambda x, \lambda^\gamma t)$（例如第 20 章三维不可压缩 Navier–Stokes 方程 $\partial_t\mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} - \nu\Delta\mathbf{u} + \nabla p = \mathbf{0}$ 唯一保持不变的缩放是 $\alpha = 1, \beta = 1, \gamma = 2$，即 $\mathbf{u}_\lambda(x,t) = \lambda\mathbf{u}(\lambda x, \lambda^2 t)$）。当 $\lambda \gg 1$ 时，图像被挤压到原点的微观精细尺度并大幅拉高尖峰（模拟有限时间奇点爆破！）。此时我们测量物理定律白送给我们的守恒能量范数 $\|u_\lambda\|$ 随 $\lambda$ 的缩放行为 $\|u_\lambda\| = \lambda^\sigma \|u\|$：
> - **次临界（Subcritical，$\sigma > 0$）**：一旦解试图向小尺度集中尖峰（$\lambda\to\infty$），能量范数就会跟着发散，而真实能量是有界的——能量屏障死死封杀了小尺度尖峰，光滑解往往全局存在！
> - **临界（Critical，$\sigma = 0$，即标度不变范数！）**：无论解缩得多尖，能量保持恒定（如第 17 章二维立方激光自聚焦、第 22 章二维调和映照与第 24 章 Yamabe 问题），此时往往涌现出携带量子化能量的自相似**气泡剥离（Bubbling）**！
> - **超临界（Supercritical，$\sigma < 0$）**：当 $\lambda\to\infty$ 时，小尺度剧烈爆破所需要的能量反而趋于零（如三维 Navier–Stokes 动能 $\|\mathbf{u}_\lambda\|_{L^2(\mathbb{R}^3)} = \lambda^{1 - 3/2}\|\mathbf{u}\|_{L^2} = \lambda^{-1/2}\|\mathbf{u}\|_{L^2} \to 0$！），宏观能量守恒对微观奇点彻底失明——这正是百万美元克雷千禧年大奖难题至今屹立不倒的根本几何症结！

---

### 1.5.4 Taylor–Sedov 自相似冲击波精确常微分方程与计算实验室 1.2

为了把式 (1.38) 中唯一的未知无量纲常数 $S(\gamma)$ 算到小数点后任意位，同时看清核爆火球内部的真实气体结构，让我们将可压缩欧拉偏微分方程组投影到自相似坐标 $\xi := r / R(t) \in (0, 1]$ 上！

在球面冲击波内部 $0 < r < R(t)$，理想多方气体（压强 $p$、密度 $\rho$、径向速度 $v$）满足三维球对称无粘可压缩欧拉方程组（第 14 章 §14.4）：

$$\partial_t\rho + \partial_r(\rho v) + \frac{2}{r}\rho v = 0, \qquad \partial_t v + v\,\partial_r v + \frac{1}{\rho}\partial_r p = 0, \qquad (\partial_t + v\,\partial_r)\!\left(\frac{p}{\rho^\gamma}\right) = 0. \tag{1.41}$$

在强冲击波前缘 $r = R(t)$（即 $\xi = 1$，波前推进速度 $U(t) := \dot{R}(t) = \frac{2}{5}\frac{R(t)}{t}$）处，跨间断面的质量、动量与能量积分守恒律（Rankine–Hugoniot 强激波极限 $p_1 \gg p_0$，将在第 14 章推导）锁死了波后紧邻状态：

$$\rho_1 = \frac{\gamma + 1}{\gamma - 1}\rho_0, \qquad v_1 = \frac{2}{\gamma + 1}U(t), \qquad p_1 = \frac{2}{\gamma + 1}\rho_0 U(t)^2. \tag{1.42}$$

看第一式：对于双原子空气 $\gamma = 1.4 = 7/5$，无论核弹有多大，波阵面后方的空气密度永远被瞬间压缩为环境密度的 $\frac{1.4 + 1}{1.4 - 1} = 6$ 倍！按照局部特征尺度引入 Sedov 无量纲轮廓函数 $(V(\xi), G(\xi), Z(\xi))$：

$$v(r, t) = U(t)\,\xi\,V(\xi), \qquad \rho(r, t) = \rho_0\,G(\xi), \qquad p(r, t) = \rho_0 U(t)^2\,\xi^2 G(\xi) Z(\xi). \tag{1.43}$$

这里 Sedov 发现了一个神来之笔的**精确代数能量首次积分**：对任意固定自相似球壳 $0 \le r \le \xi R(t)$，其内部总能量 $\int_0^{\xi R(t)} 4\pi r^2\big(\frac{1}{2}\rho v^2 + \frac{p}{\gamma-1}\big)dr \propto R(t)^3 U(t)^2 \propto t^{6/5}\cdot t^{-6/5} = \text{常数}$！根据定理 1.1 的运动边界雷诺输运定理，球壳边界扩张吞入的能量率 $(\xi U)\mathcal{E}$ 必须逐点精确抵消流体穿过该球面带走的能量通量 $v(\mathcal{E} + p)$，一举消去一个微分方程，直接解出 $Z$ 关于 $V$ 的显式代数式：

$$Z(V) = \frac{(\gamma - 1)V^2(1 - V)}{2(\gamma V - 1)}, \qquad V \in \left(\frac{1}{\gamma},\; \frac{2}{\gamma + 1}\right]. \tag{1.44}$$

将式 (1.43)–(1.44) 代回式 (1.41) 的质量连续方程与绝热熵方程（利用 $\partial_t\xi = -\frac{U}{R}\xi$ 与 $\frac{\dot{U}}{U} = -\frac{3}{2}\frac{U}{R}$），我们得到关于无量纲速度参数 $V$ 的光滑一阶常微分方程组：

$$\left[(3\gamma - 1)V - 5\right]\frac{d\ln\xi}{dV} = (1 - \gamma) - (V - 1)\frac{d\ln Z(V)}{dV}, \qquad \frac{d\ln G}{dV} = -\frac{1 + 3V\,\frac{d\ln\xi}{dV}}{V - 1}, \tag{1.45}$$

从波前初值 $V(1) = \frac{2}{\gamma + 1},\ \ln\xi = 0,\ \ln G = \ln\frac{\gamma + 1}{\gamma - 1}$ 向火球中心 $V \downarrow \frac{1}{\gamma}$（$\xi \downarrow 0$）积分！在中心极限 $\xi \to 0^+$ 处，式 (1.45) 揭示出一个反直觉的物理奇景：密度按幂律 $G(\xi) \propto \xi^{\frac{3}{\gamma-1}} = \xi^{7.5} \to 0$ 抽成近乎绝对真空（绝大部分空气质量都被推挤在紧贴 $\xi = 1$ 的薄壳里！），而中心压强却保持非零正平台（约占波前峰值压强的 $36.6\%$），从而中心气体温度 $T \propto p / \rho \to +\infty$ 炽热无比！最后将解代入总能量守恒积分 $E_0 = \int_0^{R(t)} 4\pi r^2\big(\frac{1}{2}\rho v^2 + \frac{p}{\gamma-1}\big)dr$，即得精确常数：

$$S(\gamma) = \left[\frac{16\pi}{25}\int_0^1 \xi^4 G(\xi)\left(\frac{1}{2}V(\xi)^2 + \frac{Z(V(\xi))}{\gamma - 1}\right) d\xi\right]^{-1/5} \xrightarrow{\gamma = 1.4} S(1.4) = 1.0328\dots \tag{1.46}$$

---

#### 【计算实验室 1.2】李群标度自动求解与 Trinity 核爆自相似积分（`sec01_05_taylor_sedov_scaling.py`）

在数值积分式 (1.45) 时有一个精妙的保结构技巧：当接近火球中心 $V \downarrow \frac{1}{\gamma}$ 时，$\frac{d\ln Z}{dV}$ 中含有奇异极点 $-\frac{\gamma}{\gamma V - 1}$。若引入对数正则化参数 $s := \ln(\gamma V - 1) \in (-\infty,\, \ln\frac{\gamma-1}{\gamma+1}]$，则 $\frac{dV}{ds} = \frac{\gamma V - 1}{\gamma}$ 与极点分子分母**解析对消**，整个右端项在 $(-\infty, s_1]$ 上处处有界光滑，普通四阶龙格–库塔法瞬间算至机器精度！以下给出结合 `SymPy` 符号标度群求解与 Taylor 1950 年原始 Trinity 观测数据的完整验证代码片段：

```python
import sympy as sp_sym
import numpy as np
from scipy.integrate import solve_ivp, simpson

# === 模块 A: 用 SymPy 自动推导三维可压缩爆炸系统的标度变换群指数 ===
lam, a_rho, a_v, a_p, beta, gam_t = sp_sym.symbols('lam a_rho a_v a_p beta gam_t', positive=True)
# 欧拉动量方程 d_t v + v d_r v + (1/rho) d_r p = 0 各主项缩放幂次相等 + 总能量积分 E0 尺度不变 + 背景密度不变(a_rho=0)
eqs_scaling = [
    (a_v - gam_t) - (2 * a_v - beta),          # d_t v  ~  v d_r v
    (2 * a_v - beta) - (a_p - a_rho - beta),   # v d_r v ~ (1/rho) d_r p
    a_rho,                                     # 波前背景空气密度 rho_0 恒定不变 -> a_rho = 0
    a_p + 3 * beta - 0                         # 三维总能量积分 \int p r^2 dr 恒等于 E_0 -> 幂次为 0
]
sol_scale = sp_sym.solve(eqs_scaling + [gam_t - 1], [a_rho, a_v, a_p, beta, gam_t])
# 输出: beta = 2/5 (即 R(t) ~ t^{2/5}!), a_v = -3/5, a_p = -6/5

# === 模块 B: 无奇点对数坐标数值积分 Taylor-Sedov 自相似 ODE (式 1.45-1.46) ===
def solve_taylor_sedov_ode(gamma: float = 1.4):
    s_shock = np.log((gamma - 1.0) / (gamma + 1.0))  # 对应波前 xi = 1, V_1 = 2 / (gamma + 1)
    def rhs_s(s, y):
        V = (1.0 + np.exp(s)) / gamma
        dV_ds = np.exp(s) / gamma
        # 极点 (gamma*V - 1)^{-1} 与 dV_ds 解析精确对消！
        dlnZ_ds = dV_ds * (2.0 / V - 1.0 / (1.0 - V)) - 1.0
        dln_xi_ds = ((1.0 - gamma) * dV_ds - (V - 1.0) * dlnZ_ds) / ((3.0 * gamma - 1.0) * V - 5.0)
        dln_G_ds = -(dV_ds + 3.0 * V * dln_xi_ds) / (V - 1.0)
        return [dln_xi_ds, dln_G_ds]

    s_eval = np.linspace(s_shock, -32.0, 4000)
    sol = solve_ivp(rhs_s, (s_shock, -32.0), [0.0, np.log((gamma + 1.0) / (gamma - 1.0))],
                    t_eval=s_eval, rtol=1e-12, atol=1e-14)
    xi = np.exp(sol.y[0])[::-1]       # 单调递增排列 xi in (0, 1]
    G = np.exp(sol.y[1])[::-1]        # 密度比 rho / rho_0
    V = ((1.0 + np.exp(s_eval)) / gamma)[::-1]
    Z = (gamma - 1.0) * V**2 * (1.0 - V) / (2.0 * (gamma * V - 1.0))
    # 计算无量纲能量积分 I(gamma) 与精确常数 S(gamma)
    integrand = (16.0 * np.pi / 25.0) * (xi**4) * G * (0.5 * V**2 + Z / (gamma - 1.0))
    I_gamma = simpson(integrand, x=xi)
    S_gamma = I_gamma ** (-0.2)
    return xi, V, G, Z, S_gamma

# === 模块 C: 拟合 G. I. Taylor (1950) 论文中的 Trinity 高速摄影实测数据 ===
t_ms = np.array([0.10, 0.24, 0.38, 0.52, 0.66, 0.80, 0.94, 1.08, 1.22, 1.36, 1.50, 1.65, 1.79,
                 1.93, 3.26, 3.53, 3.80, 4.07, 4.34, 4.61, 15.0, 25.0, 34.0, 53.0, 62.0])
R_m  = np.array([11.1, 19.9, 25.4, 28.8, 31.9, 34.2, 36.3, 38.9, 41.0, 42.8, 44.4, 46.0, 46.9,
                 48.7, 59.0, 61.1, 62.9, 64.3, 65.6, 67.3, 106.5, 130.0, 145.0, 175.0, 185.0])
xi, V, G, Z, S_air = solve_taylor_sedov_ode(gamma=1.4)
# 取自相似充分发展的中晚期帧 (t >= 0.38 ms) 反推核爆能量 E_0 (rho_0 = 1.25 kg/m^3, 1 kt TNT = 4.184e12 J)
mask = t_ms >= 0.38
log_intercept = np.mean(np.log10(R_m[mask]) - 0.4 * np.log10(t_ms[mask] * 1e-3))
E0_joules = (10.0 ** (5.0 * log_intercept)) * 1.25 / (S_air ** 5)
yield_kt_tnt = E0_joules / 4.184e12  # 算出 S_air ≈ 1.0328, E0 ≈ 7.19e13 J ≈ 17.2 kt TNT!
```

![图 1.8：李群标度变换轨道、自相似坍缩剖面与 1945 年 Trinity 核试验火球半径 $t^{2/5}$ 标度验证](./img/fig_1_8.png)

*图 1.8 李群标度自相似坍缩、Taylor–Sedov 强冲击波内部结构与 1945 年 Trinity 核爆标度律验证。(a) 不同时刻的膨胀球面冲击波经标度变换后坍缩至单一无量纲曲线；(b) 数值求解可压缩欧拉自相似 ODE 得到的波内归一化密度（波前 6 倍极限压缩与中心抽空）、压强与速度分布（$\gamma = 1.4$）；(c) Trinity 核试验高速摄影测得的 25 组火球半径在跨越近三个数量级的时间窗口内精准落在斜率 $2/5$ 的理论直线上，无损反演出核爆能量当量。*

---

## 本章小结：物理—几何—分析对照表

作为全书的几何与物理总序曲，本章构建了从连续介质宏观实验定律通往现代偏微分方程分析大厦的四座核心桥梁。下表凝练了本章揭示的“物理原型—外微分/变分几何—分析结构—下游章节脉络”全貌：

| 核心维度 | 物理原型与实验锚点 | 几何语言与内蕴结构 | 核心偏微分方程 / 定理形式 | 解锁全书下游章节脉络 |
| :--- | :--- | :--- | :--- | :--- |
| **通量守恒与随体输运**（`§1.1`） | 流体质量收支、热能/溶质对流扩散、交通车流与气体激波 | 欧拉固定控制体 $\mathcal{U}$ 外法向 $\boldsymbol{\nu}$ 通量穿流；拉格朗日流映射 $\Phi_t$ 体积雅可比膨胀 $\dot{J} = (\nabla\cdot\mathbf{v})J$ | 雷诺输运定理 (1.3)；局部守恒律 $\partial_t\rho + \nabla\cdot\mathbf{J} = S$ + 本构律封闭 | 第 2 章（特征编织）、第 6 章（热扩散）、第 14 章（激波弱解）、第 19–20 章（流体） |
| **外微分与拓扑大一统**（`§1.2`） | 静电场环路做功、法拉第磁通量计数、流体环量与涡管 | $k$-微分形式无度量积分；幂零铁律 $d^2 = 0 \leftrightarrow \partial^2 M = \varnothing$；de Rham 上同调孔洞计数 $H^k_{\mathrm{dR}}(M)$ | 广义 Stokes 定理 $\int_M d\omega = \int_{\partial M}\omega$；Cartan 李导数输运 $\mathcal{L}_{\mathbf{v}}\omega = i_{\mathbf{v}}d\omega + d i_{\mathbf{v}}\omega$ | 第 3 章（接触/辛形式）、第 19 章（Kelvin 环量定理）、第 30 章（DEC/FEEC 保结构计算） |
| **度量、Hodge 星与本构律**（`§1.3`） | 层状各向异性晶体导热、真空与介质麦克斯韦电磁波、多连通涡流 | 伪黎曼度量 $g$ 与 Hodge 星算子 $\star: \Omega^k \to \Omega^{n-k}$ 翻转线元为面元；洛伦兹光锥号差 $(-,+,+,+)$ | 各向异性算子 $-d(\star_g du)$；麦克斯韦 $dF=0,\ d\star F = J$；Helmholtz–Hodge 正交分解 | 第 4 章（光锥分类）、第 5 章（调和势）、第 24–25 章（黎曼几何 PDE）、第 30 章（伪模消除） |
| **变分原理与诺特对称性**（`§1.4`） | 肥皂膜极小面积、静电能极小、弹性弦振动 Hamilton 作用量 | 无穷维构型空间凸碗谷底 vs 双曲不定号马鞍面驻点；李群对称生成元乘子 $Q = \Phi - X^\nu\partial_\nu u$ | 欧拉–拉格朗日方程与自然边界条件 $\nabla_p F\cdot\boldsymbol{\nu}=0$；诺特恒等式 $\partial_\mu J^\mu = \operatorname{EL}[u]\cdot Q$ | 第 7 章（波动光锥能量）、第 12 章（变分直接法）、第 17 章（Virial/Morawetz）、第 22 章（极小曲面） |
| **量纲标度与自相似轨道**（`§1.5`） | 点源热扩散、1945 Trinity 原子弹火球膨胀、多孔岩层渗流 | 单位缩放群商流形不变量；单参数标度群 $u_\lambda(x,t) = \lambda^\alpha u(\lambda^\beta x, \lambda^\gamma t)$ 轨道与临界范数 | Buckingham $\Pi$ 定理；Taylor–Sedov $R(t) \propto (E_0 t^2/\rho_0)^{1/5}$；自相似常微分方程约化 | 第 6 章（高斯热核）、第 11 章（Sobolev 标度罗盘）、第 20–25 章（临界气泡与吹胀奇点分析） |

在即将开启的**第 2 章**中，我们将首先聚焦于本章最简洁的一阶守恒与输运方程，走进三维图像空间观看特征向量场如何像梭子一样编织出光滑解曲面，并亲眼目睹非线性波速如何迫使特征投影追尾相交、拉响经典光滑解崩溃的第一声警报。

---

## 精选分层习题

### 第一层：物理建模与解析求解

**习题 1.1（变截面动脉血管中的溶质输运与管壁渗透守恒律）**
设一根沿 $x$ 轴延伸的弹性动脉血管（$x \in (0, L)$），其横截面积随空间位置与心脏搏动时间光滑变化，记为 $A(x, t) > 0$。血液携带着浓度为 $c(x, t)$（单位体积血液中的药物质量）的靶向药物以截面平均纵向流速 $v(x, t)$ 流动，纵向遵循 Fick 扩散定律（扩散系数 $D > 0$）；同时血管内壁周长为 $P(x, t)$，药物跨血管壁向周围组织渗透的单位面积通量遵循星林（Starling）线性渗透律 $q_{\mathrm{wall}} = \gamma_{\mathrm{perm}}\big(c(x, t) - c_{\mathrm{ext}}\big)$（$\gamma_{\mathrm{perm}} > 0, c_{\mathrm{ext}}$ 为常数）。
1. 选取任意固定纵向区间 $[x_1, x_2] \subset (0, L)$ 对应的血管段作为一维欧拉控制体，建立积分药物质量平衡关系，并在光滑性假设下推导出 $c(x, t)$ 满足的局部偏微分方程。
2. 若血液本身不可压缩（密度恒定且管壁对水不渗透），对血液体积本身应用同一控制体守恒律导出面积演化约束 $\partial_t A + \partial_x(A v) = 0$，并利用它将第 1 问的药物守恒型方程化简为非守恒对流-扩散-反应形式。

> **【思路提示】** 在区间 $[x_1, x_2]$ 上，时刻 $t$ 储存的药物总质量为 $\int_{x_1}^{x_2} A(x,t)c(x,t)\,dx$（注意线密度是 $\rho_{1\mathrm{D}} = A c$ 而非单纯的 $c$！）；左右端截面 $x_1, x_2$ 处的总纵向通量为 $J_{1\mathrm{D}}(x,t) = A(x,t)\big(c v - D\partial_x c\big)$，而侧壁渗出构成线汇项 $S_{1\mathrm{D}} = -P(x,t)\gamma_{\mathrm{perm}}(c - c_{\mathrm{ext}})$。在第 2 问中展开 $\partial_t(Ac) + \partial_x(Acv) = c[\partial_t A + \partial_x(Av)] + A(\partial_t c + v\partial_x c)$，体积守恒项整块消零！

**习题 1.2（阿哈罗诺夫–玻姆效应几何原型：螺线管外部的闭形式与非恰当势）**
在三维空间挖去 $x_3$ 轴无限细直螺线管后的多连通区域 $\Omega = \mathbb{R}^3 \setminus \{x_1 = x_2 = 0\}$ 中，设螺线管内部封存着总磁通量 $\Phi_0 \neq 0$，外部磁场处处严格为零（$B = 0 \in \Omega^2(\Omega)$）。考察 $\Omega$ 上的磁矢势 1-形式：

$$A = \frac{\Phi_0}{2\pi}\,\frac{-x_2\,dx^1 + x_1\,dx^2}{x_1^2 + x_2^2} \in \Omega^1(\Omega).$$

1. 用外微分算子直接验证在 $\Omega$ 上处处有 $F = dA = 0$，并计算 $A$ 在标准欧氏度量下的余微分 $\delta A$（验证其是否满足库仑/Lorenz 规范）。
2. 计算 $A$ 沿水平面内环绕 $x_3$ 轴 $m\ (m \in \mathbb{Z})$ 圈的任意光滑闭合回路 $\gamma_m \subset \Omega$ 的线积分 $\oint_{\gamma_m} A$，由此严格证明不存在单值光滑函数 $\chi \in C^1(\Omega)$ 使得 $A = d\chi$，并指出第一 de Rham 上同调群 $H^1_{\mathrm{dR}}(\Omega)$ 的维数。

> **【思路提示】** 注意 $A$ 不含 $x_3$ 与 $dx^3$，外微分计算与 `§1.2.5` 穿孔平面完全一致；在 $\mathbb{R}^3$ 中 $\star dx^1 = dx^2\wedge dx^3,\ \star dx^2 = dx^3\wedge dx^1$，代入式 (1.17) 算出 $\delta A = -\nabla\cdot\mathbf{A} = 0$。第 2 问可在柱坐标 $(r, \theta, z)$ 下注意到在任意不含全圆的单连通扇形区内 $A = \frac{\Phi_0}{2\pi}d\theta$，绕行 $m$ 圈增量为 $m\Phi_0$（量子力学中电子波函数绕螺线管产生可观测相位差 $\frac{q}{\hbar}\oint A = \frac{q\Phi_0}{\hbar}$，此即著名的 Aharonov–Bohm 拓扑量子效应！）。

**习题 1.3（海啸浅水波速、深水重力波色散与多孔渗流的量纲速算）**
不写任何偏微分方程求解步骤，纯粹运用定理 1.7（Buckingham $\Pi$ 定理）推导以下三条著名流体物理定律：
1. 远洋海底地震引发波长 $\lambda$ 远大于海洋深度 $h$（$\lambda \gg h$）的长波海啸，波速 $c$ 仅依赖于重力加速度 $g$ 与水深 $h$（与水的密度 $\rho$ 无关，因惯性力与重力同正比于 $\rho$！）。证明 $c = C_1 \sqrt{g h}$，并估算太平洋平均水深 $h = 4000\ \mathrm{m}$ 时的海啸传播时速（对比喷气式客机巡航速度！）。
2. 当水深无穷大（$h \to \infty$，深水表面重力波，第 8 章 §8.1）时，波长为 $\lambda$ 的正弦波相速度 $c_p$ 仅依赖于 $g$ 与波长 $\lambda$。导出色散关系 $\omega(k) = C_2 \sqrt{g |k|}$（其中波数 $k = 2\pi/\lambda$，角频率 $\omega = c_p |k|$）。
3. 将总体积为 $V_0$ 的高粘度蜂蜜倒在水平光滑玻璃板上，在重力驱动与粘性剪切平衡下向四周缓慢摊开，薄膜半径 $R(t)$ 满足二维薄膜润滑方程 $\partial_t h = \gamma_{\mathrm{grav}}\nabla\cdot(h^3 \nabla h)$（其中 $\gamma_{\mathrm{grav}} = \frac{\rho g}{3\mu}$ 量纲为 $L^{-1} T^{-1}$，总体积 $\iint_{\mathbb{R}^2} h(x,y,t)\,dx\,dy = V_0$ 守恒）。用标度变换群（定义 1.4）精确求出蜂蜜圆饼半径随时间的扩张幂律 $R(t) \propto t^\sigma$ 中的指数 $\sigma$！

> **【思路提示】** 第 1 问 $[g] = L T^{-2}, [h] = L \implies \sqrt{gh}$ 为唯一速度量纲组合，$4000\ \mathrm{m}$ 水深给出 $\sqrt{9.8\times 4000} \approx 198\ \mathrm{m/s} \approx 713\ \mathrm{km/h}$！第 3 问恰为 $n = 2,\ m = 4$ 的多孔介质型方程 $\partial_t h = \frac{\gamma_{\mathrm{grav}}}{4}\Delta(h^4)$，设 $h_\lambda(x,t) = \lambda^\alpha h(\lambda x, \lambda^\gamma t)$，联立二维体积守恒 $\alpha - 2 = 0$ 与 PDE 标度平衡 $\alpha + \gamma = 4\alpha + 2$，解得 $\alpha = 2, \gamma = 8 \implies R(t) \propto t^{1/8}$（摊开得极其缓慢！）。

---

### 第二层：几何结构与先验估计证明

**习题 1.4（球面极坐标下的 Laplace–Beltrami 算子与二维 Hodge 星共形不变性）**
1. 设 $(M, g)$ 为任意二维有向黎曼曲面（$n = 2, s = 0$）。对任意光滑正函数 $w \in C^\infty(M)$ 作共形度量伸缩 $\tilde{g} = e^{2w} g$。严格证明：（a）作用在 1-形式上的 Hodge 星算子严格共形不变：$\star_{\tilde{g}}\alpha = \star_g\alpha\ (\forall\,\alpha \in \Omega^1(M))$，且 $\star_g^2 = -\operatorname{Id}$；（b）二维 Dirichlet 能量泛函 $\mathcal{D}_g[u] = \frac{1}{2}\int_M du \wedge \star_g du = \frac{1}{2}\int_M |\nabla u|_g^2\,\operatorname{vol}_g$ 严格共形不变，而 Laplace–Beltrami 算子满足 $\Delta_{\tilde{g}} u = e^{-2w}\Delta_g u$。
2. 在三维欧氏空间单位球面 $S^2$ 上采用球极经纬坐标 $(\theta, \varphi) \in (0, \pi)\times(0, 2\pi)$，诱导度量为 $g = d\theta\otimes d\theta + \sin^2\theta\,d\varphi\otimes d\varphi$。完全不借助笛卡尔坐标换元，直接计算 $\operatorname{vol}_g$、$\star d\theta$、$\star d\varphi$ 与 $d(\star du)$，在四行之内导出著名的球面拉普拉斯算子公式（第 9 章 §9.1 球谐函数主角）：
   $$\Delta_{S^2} u = \frac{1}{\sin\theta}\frac{\partial}{\partial\theta}\!\left(\sin\theta\,\frac{\partial u}{\partial\theta}\right) + \frac{1}{\sin^2\theta}\frac{\partial^2 u}{\partial\varphi^2}.$$

> **【思路提示】** 第 1 问直接利用定义式 (1.15) $\beta \wedge \star_{\tilde{g}}\alpha = \langle\beta, \alpha\rangle_{\tilde{g}}\operatorname{vol}_{\tilde{g}}$，注意到 1-形式内积乘了 $e^{-2w}$ 而二维面积形式 $\sqrt{\det\tilde{g}}$ 乘了 $e^{+2w}$，完美抵消！第 2 问取正交归一余标架 $e^1 = d\theta,\ e^2 = \sin\theta\,d\varphi$，立刻有 $\star e^1 = e^2 \implies \star d\theta = \sin\theta\,d\varphi$，以及 $\star e^2 = -e^1 \implies \star d\varphi = -\frac{1}{\sin\theta}d\theta$！将两者代入 $\star du = (\partial_\theta u)\sin\theta\,d\varphi - \frac{\partial_\varphi u}{\sin\theta}d\theta$ 再求一次外微分 $d$ 除以 $\sin\theta\,d\theta\wedge d\varphi$ 即一气呵成。

**习题 1.5（真空电磁场 Poynting 能量守恒定律的外微分三行证明）**
在三维空间 $\Omega \subset \mathbb{R}^3$ 中，利用时间-空间分离的外微分记号（电场 1-形式 $E$，电位移 2-形式 $D = \varepsilon_0 \star_3 E$，磁场强度 1-形式 $H = \mu_0^{-1}\star_3 B$，磁感应 2-形式 $B$，自由电流 2-形式 $J_{\mathbf{j}}$，其中 $\star_3$ 为三维欧氏 Hodge 星算子），真空麦克斯韦后三条方程写为 $dE + \partial_t B = 0$ 与 $dH - \partial_t D = J_{\mathbf{j}}$（这里 $d$ 仅对三维空间求外微分）。
1. 定义坡印廷能流（Poynting Flux）2-形式为 $\mathcal{P} := E \wedge H \in \Omega^2(\Omega)$。直接对 $\mathcal{P}$ 应用分次莱布尼茨法则 (1.11) 计算空间外微分 $d\mathcal{P}$，代入上述两条麦克斯韦方程并利用对称性 $E \wedge \partial_t D = \frac{1}{2}\partial_t(E \wedge D)$、$H \wedge \partial_t B = \frac{1}{2}\partial_t(H \wedge B)$，在三行之内证出局部电磁能量守恒律：
   $$\partial_t \left[\frac{1}{2}(E \wedge D + H \wedge B)\right] + d(E \wedge H) = - E \wedge J_{\mathbf{j}}.$$
2. 将上式翻译回传统三维矢量分析记号（指明能量密度 $u_{\mathrm{em}}$、坡印廷矢量 $\mathbf{S} = \mathbf{E}\times\mathbf{H}$ 与焦耳热功率密度 $\mathbf{E}\cdot\mathbf{j}$），并在有界腔体 $\mathcal{U}$ 上应用广义 Stokes 定理给出积分能量收支平衡意义。

> **【思路提示】** 注意 $E \in \Omega^1(\mathbb{R}^3)$，故莱布尼茨法则 (1.11) 给出 $d(E \wedge H) = (dE)\wedge H - E\wedge(dH)$（千万别漏掉 $(-1)^1 = -1$ 这个救命负号！）。将 $dE = -\partial_t B$ 与 $dH = \partial_t D + J_{\mathbf{j}}$ 代入，结合三维 1-形式与 2-形式的楔积交换律 $\alpha \wedge \beta = (-1)^{1\times 2}\beta \wedge \alpha = +\beta \wedge \alpha$ 及 $\langle E, E\rangle \operatorname{vol}_3 = E \wedge \star_3 E$，三行即证！

**习题 1.6（诺特定理实战：从标度变换锻造 Pohozaev 恒等式与超临界非存在性）**
考察有界光滑星形区域 $\Omega \subset \mathbb{R}^n\ (n \ge 3，\text{不妨设对一切 } x \in \partial\Omega \text{ 有 } x\cdot\boldsymbol{\nu}(x) > 0)$ 上的半线性椭圆边值问题：

$$-\Delta u = |u|^{p-1}u \quad (x \in \Omega), \qquad u|_{\partial\Omega} = 0, \tag{1.47}$$

其对应能量泛函为 $\mathcal{E}[u] = \int_\Omega \left(\frac{1}{2}|\nabla u|^2 - \frac{1}{p+1}|u|^{p+1}\right) dx$。
1. 检验全空间伸缩变换 $x \mapsto e^s x,\ u \mapsto e^{-\frac{n-2}{2}s}u$：在什么精确临界指数 $p = p_c$ 下，能量泛函 $\mathcal{E}$ 在全空间上严格标度不变？写出式 (1.32) 对应的诺特标度乘子 $Q(x, u, \nabla u) = -\left(x\cdot\nabla u + \frac{n-2}{2}u\right)$。
2. 对**任意**指标 $p > 1$，将方程 (1.47) 两边同乘上述标度乘子 $x\cdot\nabla u + \frac{n-2}{2}u$ 并在 $\Omega$ 上分部积分（注意在零边界 $u|_{\partial\Omega}=0$ 上梯度平行于外法向：$\nabla u = (\partial_{\boldsymbol{\nu}} u)\boldsymbol{\nu}$，故 $(x\cdot\nabla u)(\partial_{\boldsymbol{\nu}} u) = (x\cdot\boldsymbol{\nu})|\nabla u|^2$！），严格推导出著名的 **Pohozaev 恒等式**：
   $$\left(\frac{n}{p+1} - \frac{n-2}{2}\right)\int_\Omega |u|^{p+1}\,dx = \frac{1}{2}\int_{\partial\Omega} (x\cdot\boldsymbol{\nu})|\nabla u|^2\,dS.$$
3. 由上式一行证明：只要非线性幂指数达到或超过临界 Sobolev 阈值 $p \ge \frac{n+2}{n-2}$（如三维空间 $n=3$ 时 $p \ge 5$），方程 (1.47) 在星形域上**不存在任何非零光滑解 $u \in C^2(\bar{\Omega})$**！

> **【思路提示】** 利用散度恒等式 $\nabla\cdot(x\,G(u)) = n G(u) + G'(u)(x\cdot\nabla u)$ 处理右端非线性项，利用 $\Delta u(x\cdot\nabla u) = \nabla\cdot\big(\nabla u(x\cdot\nabla u) - \frac{1}{2}x|\nabla u|^2\big) + \frac{n-2}{2}|\nabla u|^2$ 处理拉普拉斯项（这正是诺特散度流式 (1.33) 的直接展开！）。当 $p \ge \frac{n+2}{n-2}$ 时左端系数 $\le 0$，而右端因星形条件 $x\cdot\boldsymbol{\nu} > 0$ 非负，迫使边界法向导数 $\partial_{\boldsymbol{\nu}} u \equiv 0$（当 $p > \frac{n+2}{n-2}$ 直接迫使 $\int |u|^{p+1} = 0$；当 $p = \frac{n+2}{n-2}$ 由 $\partial_{\boldsymbol{\nu}} u = 0$ 代回唯一延拓或 $\int |\nabla u|^2 = \int |u|^{p+1}$ 同样推出 $u \equiv 0$）！

---

### 第三层：数值算法思想与计算探索

**习题 1.7（计算几何探索：钝角三角形外心越界危机与 DEC 离散 Hodge 星修正）**
在 `§1.3.4` 计算实验室 1.1 中，离散 1-形式 Hodge 星矩阵的对角元等于余切公式 $w_e = \frac{1}{2}(\cot\theta_L + \cot\theta_R)$。
1. 从初等平面几何证明：连接相邻两个共棱三角形 $\triangle_L, \triangle_R$ **外接圆圆心（Circumcenters）**的有向线段长度（带正负号：当外心退到邻三角形内部越过公共棱时取负值！）除以公共棱长 $|e|$，严格等于 $\frac{1}{2}(\cot\theta_L + \cot\theta_R)$。在什么几何条件下会出现 $w_e < 0$（即非 Delaunay 局部钝角对：$\theta_L + \theta_R > \pi$），它会对离散椭圆算子 $L_0 = d_0^\top \star_1 d_0$ 及离散内积正定性造成什么后果？
2. 动手设计一组二维双圆孔矩形域测试脚本（参考 `sec01_03_hodge_helmholtz.py`）：构造合成矢量场 $\mathbf{V} = \nabla\big(\sin(\pi x)\cos(\pi y)\big) + \nabla^\perp\big(\sin^2(\pi x)\sin^2(\pi y)\mathbf{1}_{\text{hole-zero}}\big) + c_1 \mathbf{h}_1 + c_2 \mathbf{h}_2$，数值检验：（a）无论网格局部多么不均匀，$(d_1 d_0)$ 的最大矩阵元是否恒等于精确 `0.0`；（b）分解出的三个离散 1-形式两两之间的 $\star_1$-内积是否达到 $10^{-15}$ 机器零；（c）对分解后的调和分量 $\omega_{\mathrm{harm}}$ 绕两个内部圆孔边界棱求和，是否精准还原预设的拓扑环量 $(c_1, c_2)$。

> **【思路提示】** 设公共棱长为 $\ell$，在 $\triangle_L$ 中由正弦定理外接圆半径 $R_L = \frac{\ell}{2\sin\theta_L}$，外心到公共棱中点的有向距离为 $R_L\cos\theta_L = \frac{\ell}{2}\cot\theta_L$，两侧相加除以 $\ell$ 立得余切权重！有趣的是，即使个别边 $w_e < 0$，全局刚度矩阵 $d_0^\top \star_1 d_0$ 恰好等于经典一阶有限元（P1 FEM）刚度矩阵故依然对称正定，但对偶涡流方程 $d_1 \star_1^{-1} d_1^\top$ 需要 $\star_1 > 0$，因此工程上总是先做 Delaunay 边翻转（Edge Flipping，保证一切内棱 $\theta_L + \theta_R \le \pi \implies w_e \ge 0$）或采用重心对偶子块质量矩阵（Whitney 1-形式有限元质量矩阵，见第 30 章 §30.4）。

**习题 1.8（数值探索：闪电通道柱面爆炸波与 $d$ 维 Taylor–Sedov 广义标度律）**
自然界的一道雷电在微秒内沿笔直竖直通道释放线能量密度 $E_L$（单位长度释放的焦耳能量，$[E_L] = M L T^{-2}$），在周围密度为 $\rho_0$ 的空气中激发出向外扩张的**二维柱对称强冲击波**（同理，一维平面激波管爆炸释放面能量密度 $E_A$，$[E_A] = M T^{-2}$）。
1. 推广 `§1.5.2` 的量纲分析至一般 $d$ 维空间对称爆炸（$d = 1$ 平面波，$d = 2$ 闪电柱面波，$d = 3$ 核爆球面波；单位 $d$ 维立体角对应的总能量量纲为 $[E_d] = M L^{d-1} T^{-2}$）。证明冲击波半径满足统一幂律：
   $$R_d(t) = S_d(\gamma)\left(\frac{E_d}{\rho_0}\right)^{\frac{1}{d+2}} t^{\frac{2}{d+2}} \quad \Big(\text{闪电柱面波 } d=2 \text{ 恰为抛物线幂律 } R_2(t) \propto t^{1/2}\text{！}\Big).$$
2. 修改计算实验室 1.2 中的 `solve_taylor_sedov_ode` 函数至一般空间维数 $d \in \{1, 2, 3\}$（提示：连续性方程几何散度因子从 $3V$ 变为 $d\cdot V$，$\frac{\dot{U}}{U} / \frac{\dot{R}}{R}$ 从 $-\frac{3}{2}$ 变为 $-\frac{d}{2}$，能量守恒代数积分式 (1.44) **对一切维数 $d$ 完全不变**！），数值计算 $\gamma = 1.4$ 下 $d = 1, 2, 3$ 的无量纲常数 $S_d(1.4)$ 与中心密度幂律指数，对比三条归一化压强剖面 $p(\xi)/p_1$ 的差异。

> **【思路提示】** 在一般维数 $d$ 下，$R_d^d U_d^2 \propto t^{\frac{2d}{d+2}}\cdot t^{-\frac{2d}{d+2}} = \text{const}$ 依然成立，因此跨相似球面 $\xi$ 的局部能量通量平衡方程一字不改，式 (1.44) 的 $Z(V)$ 对 $d=1,2,3$ 完全通用！在式 (1.45) 中只需把绝热方程导出的常数 $-3$ 替换为 $-d$，把连续性方程中的 $3V$ 替换为 $d\cdot V$，合并系数从 $[(3\gamma-1)V - 5]$ 变为 $[(d\gamma - d + 2)V - (d + 2)]$（对 $d=2, \gamma=1.4$ 即 $[2.8 V - 4]$），不到十行代码改动即可打通一维、二维与三维全部强爆炸自相似解！
