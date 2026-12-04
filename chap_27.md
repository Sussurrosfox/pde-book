# 第 27 章：最优传输与 Wasserstein 梯度流——概率空间上的黎曼几何与热流新纪元

在第六卷（第 22–25 章）中，我们见证了偏微分方程如何以热流之手雕刻弯曲流形的几何与拓扑；而在第 26 章中，我们升入余切相空间捕捉波动奇点的传播轨迹。现在，我们将步入 20 世纪末至 21 世纪初偏微分方程、微分几何与统计物理交汇处爆发的一场认知范式大革命——由 Yann Brenier、Robert McCann、Felix Otto、Cédric Villani 与 Alessio Figalli（孕育出两位菲尔兹奖得主的黄金疆域！）共同缔造的**最优传输（Optimal Transport）与 Wasserstein 概率黎曼几何**。

回望本书第 6 章 §6.3 对线性热方程 $\partial_t \rho = \Delta \rho$ 的经典分析，曾潜藏着一个困扰物理学家与数学家百余年的“精神分裂”怪象：在传统泛函分析教科书中，为了把热方程写成最速下降梯度流，人们把它放进平坦 Hilbert 空间 $L^2(\Omega)$ 中，强行构造出所谓的 Dirichlet 能量泛函 $\mathcal{E}_D(\rho) = \frac{1}{2}\int_\Omega |\nabla\rho|^2\,dx$；然而对一团正在经历分子布朗扩散的稀薄气体而言，$\int |\nabla\rho|^2\,dx$ 既不是内能也不是熵，在统计力学中毫无微观物理意义！反过来，真正具备铁打热力学第二定律根基的 **Boltzmann–Gibbs 负熵泛函** $\mathcal{H}(\rho) = \int_\Omega \rho\ln\rho\,dx$，虽然沿热方程单调递减，但若在平坦 $L^2(\Omega)$ 度量下对其取负梯度，得到的却是连总质量都不守恒的荒谬常微分方程 $\partial_t \rho = -\ln\rho - 1$！

为什么大自然最核心的热力学驱动泛函（熵 $\mathcal{H}$）与最基本的宏观耗散方程（热方程 $\partial_t \rho = \Delta \rho$）竟会在欧氏 $L^2$ 空间中擦肩而过？答案石破天惊：**因为人类选错了测量两团物质分布之间距离的几何标尺！** 平坦 $L^2$ 范数 $\|\rho_0 - \rho_1\|_{L^2}$ 测量的是在空间每个固定坐标点上“原地凭空销毁与创生质量”的纵向高度差；而真实物理世界中的连续介质遵循质量守恒，粒子必须脚踏实地在空间中**水平搬运移动**，搬运一团物质穿过距离 $\Delta x$ 所需支付的最小机械功，遵循的是 1781 年蒙日（Gaspard Monge）提出的**最优传输代价**！一旦我们将全体概率密度空间 $\mathcal{P}_2(\Omega)$ 赋予二次最优传输距离 $W_2$ 所诱导的无穷维黎曼度量（**Otto 微积分**），整座耗散偏微分方程与弯曲空间几何的大厦瞬间焕然重光：

1. **从蒙日搬土到 Brenier 凸梯度极分解（`§27.1`）**：将初始沙土堆密度 $\rho_0(x)$ 搬运重塑为防御工事密度 $\rho_1(y)$ 时，二次代价 $|x-y|^2$ 下的最优搬运方案长什么样？通过 Kantorovich 耦合概率测度线性规划松弛与经济影子价格凸对偶，我们将严格证明 **Brenier 定理（1991）**：唯一最优传输映射绝不走交叉冤枉路，必然是某个**凸势函数的梯度 $T(x) = \nabla\varphi(x)$**！将其代入推前体积守恒，当场重逢第 24 章 §24.3–§24.4 的完全非线性椭圆旗舰——**Monge–Ampère 方程 $\rho_1(\nabla\varphi)\det(D^2\varphi) = \rho_0$**，并导出任意向量场分解为“凸势梯度与保体积重排复合”的极分解定理。
2. **概率流形的动力学黎曼几何与位移测地线（`§27.2`）**：连接两个相距甚远的高斯波包时，平坦 $L^2$ 线性插值是左波包原地坍塌消失、右波包凭空长高的“幽灵超距传送”；而 $W_2$ 度量下的 **McCann 位移插值测地线**则是波包保持形状匀速平滑平移！**Benamou–Brenier（2000）流体力学公式**一举将静态搬运距离等价改写为满足连续性方程 $\partial_t\rho + \nabla\cdot(\rho\mathbf{v}) = 0$ 的**最小流体总动能作用量**，自然赋予概率空间 $\mathcal{P}_2(\Omega)$ 无穷维切空间 $\{\nabla\phi\}$ 与密度加权黎曼内积 $\langle\nabla\phi_1, \nabla\phi_2\rangle_{L^2(\rho)}$，与第 19 章 §19.2 的 Arnold 不可压缩欧拉测地线构成完美的黎曼淹没对偶。
3. **Otto 微积分、JKO 变分步进与多孔介质有限传播圆丘（`§27.3`）**：**Jordan–Kinderlehrer–Otto（1998）革命性定理**彻底终结了百年认知错位——线性热方程与过阻尼 Fokker–Planck 方程，分毫不差正是物理 Boltzmann 负熵与自由能在黎曼流形 $(\mathcal{P}_2, W_2)$ 上的最速下降梯度流！更震撼的是，保持 $W_2$ 黎曼度量不动，仅把泛函替换为理想多方气体内能 $\frac{1}{m-1}\int \rho^m\,dx\ (m > 1)$，Otto 梯度流主公式 $\partial_t\rho = \nabla\cdot\big(\rho\nabla\frac{\delta\mathcal{F}}{\delta\rho}\big)$ 一行便自动吐出**非线性退化多孔介质方程 $\partial_t\rho = \Delta(\rho^m)$**！我们将解析推导其 **Barenblatt 自相似紧支圆丘解**，揭示真空处扩散系数归零如何造就有限传播速度与自由边界折角，并亲手编写**一行差分算子都不写**的 Sinkhorn / 分位数 JKO 隐式变分步进求解器。
4. **熵凸性探针与 Lott–Villani–Sturm 综合 Ricci 曲率（`§27.4`）**：在光滑黎曼流形 $(M, g)$ 上沿 $W_2$ 测地线求 Boltzmann 熵的二阶时间导数，Bochner 恒等式奇迹般召唤出内蕴曲率张量，严格证出 **$\operatorname{Ric}_g \ge K g$ 当且仅当熵泛函在 $(\mathcal{P}_2(M), W_2)$ 上沿一切测地线是 $K$-强凸函数**！由于这一凸性不等式无需任何一阶或二阶导数，John Lott、Cédric Villani 与 Karl-Theodor Sturm 得以在分形、圆锥奇点极限与图网络等非光滑度量测度空间上开创了**综合黎曼几何 $\operatorname{CD}(K,N)$** 新纪元，不仅为第 25 章 §25.4 的 Perelman 熵提供深层共鸣，更为第 32 章现代生成式 AI 流匹配大模型奠定了直接的几何基石。

---

## 27.1 从蒙日搬土到 Brenier 极分解定理：最优传输映射为什么必然是凸函数梯度？

### 27.1.1 物理现场与几何发问：蒙日（Monge 1781）筑垒土方调配与非线性映射的三大死结

1781 年，法国大革命爆发前夕，画法几何与微分几何的奠基人加斯帕尔·蒙日（Gaspard Monge）向法兰西皇家科学院提交了一篇充满泥土气息的军事工程论文——《关于挖填土方的备忘录》（*Mémoire sur la théorie des déblais et des remblais*）。在修筑要塞城防工事时，工兵们需要把采土坑区域中的沙土挖起，装上独轮车推往远处的筑垒区堆砌成防御胸墙。设欧氏空间 $\mathbb{R}^n$ 中初始沙土堆的质量密度分布为 $\rho_0(x) \ge 0$（挖方分布），目标防御工事的质量密度分布为 $\rho_1(y) \ge 0$（填方分布）。由于搬运过程中沙土既不会凭空产生也不会中途湮灭，经总质量归一化后，两者均为总质量等于 $1$ 的概率测度：

$$\int_{\mathbb{R}^n} \rho_0(x)\,dx = \int_{\mathbb{R}^n} \rho_1(y)\,dy = 1, \qquad d\mu(x) = \rho_0(x)\,dx,\quad d\nu(y) = \rho_1(y)\,dy$$

工兵指挥官必须制定一份**搬运调度映射** $T: \mathbb{R}^n \to \mathbb{R}^n$，指派原本位于坐标 $x$ 处的无穷小沙土微团全部运往目标坐标 $y = T(x)$ 处卸下。怎样用严格的测度论语言刻画“搬运后恰好堆出目标形状 $\nu$”这一局部质量守恒条件？对于目标工地中的任意一个可测子区域 $B \subset \mathbb{R}^n$，最终落入 $B$ 内的总沙土量 $\nu(B)$，必须严格等于所有目的地位于 $B$ 内的源头区域 $T^{-1}(B) = \{x \in \mathbb{R}^n : T(x) \in B\}$ 中原有的沙土总量 $\mu(T^{-1}(B))$。在现代几何测度论中，这称为映射 $T$ 将源测度 $\mu$ **推前（Pushforward）** 为目标测度 $\nu$，记作 $T_\# \mu = \nu$：

$$\nu(B) = (T_\#\mu)(B) := \mu\big(T^{-1}(B)\big) \qquad (\forall\text{ Borel 集 } B \subset \mathbb{R}^n) \tag{27.1}$$

将特征函数 $\mathbf{1}_B$ 用简单函数逼近并取极限，局部集合体积等式（27.1）完全等价于如下无需切割集合的**对偶检验积分恒等式**：对一切有界连续检验函数 $\zeta \in C_b(\mathbb{R}^n)$（或非负 Borel 函数），恒有

$$\int_{\mathbb{R}^n} \zeta(y)\,d\nu(y) = \int_{\mathbb{R}^n} \zeta\big(T(x)\big)\,d\mu(x) \tag{27.2}$$

特别地，当 $\mu = \rho_0\,dx,\ \nu = \rho_1\,dy$ 且 $T$ 为光滑微分同胚时，在式（27.2）左端作经典多元积分换元 $y = T(x),\ dy = |\det DT(x)|\,dx$，由于检验函数 $\zeta$ 任意，被积函数必须逐点相等，立即导出连续介质拉格朗日**雅可比体积守恒方程**：

$$\rho_1\big(T(x)\big)\, |\det DT(x)| = \rho_0(x) \tag{27.3}$$

> **【几何透视：水平搬运质量 $T_\#\mu = \nu$ 与原地增减高度 $\mu - \nu$ 的哲学决裂】**
> 在本书前三卷的线性偏微分方程理论中，比较两个分布 $\rho_0$ 与 $\rho_1$ 习惯采用线性空间减法 $\rho_1(x) - \rho_0(x)$，并测量其 $L^1$ 或 $L^2$ 范数。这种**纵向思维（Vertical Viewpoint）**把函数图像看作钉死在地板 $x$ 上的竖直柱子，只关心每个位置柱子长高或变矮了多少，完全无视物质在空间不同位置之间的横向迁徙。相反，推前关系 $T_\#\mu = \nu$ 代表了纯粹的**水平拉格朗日思维（Horizontal Viewpoint）**：它通过重排底座空间坐标来移动质量！举例而言，将点源脉冲 $\delta_{x_0}$ 平移至 $\delta_{x_1}$（$x_1 \neq x_0$），纵向全变差范数 $\|\delta_{x_1} - \delta_{x_0}\|_{\mathrm{TV}} \equiv 2$ 对两点相距 $1$ 毫米还是 $1$ 光年麻木不仁；而水平搬运视角立刻敏锐地捕捉到空间位移 $|x_1 - x_0|$！

设将单位质量从 $x$ 搬往 $y$ 所需消耗的运费代价为 $c(x, y)$。蒙日当年考虑的是正比于欧氏路程的摩擦力做功 $c(x,y) = |x - y|$；而在偏微分方程、流体动力学与黎曼几何中，具有无可比拟代数与几何魔力的是与动能同构的**二次距离代价** $c(x,y) = |x - y|^2$（或带二分之一因子的动能习惯 $\frac{1}{2}|x - y|^2$）。由此，二次代价下的**蒙日最优传输问题（Monge Problem）**表述为：在全体保质量推前映射中寻找总搬运功最小者：

$$\inf_{T :\, T_\#\mu = \nu} \int_{\mathbb{R}^n} |x - T(x)|^2\,d\mu(x) \tag{27.4}$$

方程（27.4）看似直白质朴，为何竟在此后整整两百年间令无数分析大师折戟沉沙？用第 12 章 §12.1 变分直接法的X光审视，蒙日形式迎面撞上了**三大致命数学死结**：

1. **容许映射集可能彻底为空（原子不可分裂性）**：假如采土坑只有一个集中的大沙包 $\mu = \delta_0$，而目标要分堆到左右两个哨位 $\nu = \frac{1}{2}\delta_{-e_1} + \frac{1}{2}\delta_{+e_1}$。由于单值函数 $T(0)$ 只能输出唯一一个点，绝无可能把原点处的单位原子一分为二，此时满足 $T_\#\mu = \nu$ 的映射**一个都不存在**，下确界为 $+\infty$！
2. **推前约束极端非线性且非凸**：即便映射存在，若 $T_1$ 与 $T_2$ 都把 $\mu$ 推前为 $\nu$，它们的凸组合 $\frac{1}{2}T_1 + \frac{1}{2}T_2$ 推前出的测度完全偏离 $\nu$！在式（27.3）中，约束包含梯度矩阵的 $n$ 次多项式行列式 $|\det DT(x)|$，在微积分变分法中属于最凶险的非凸约束。
3. **极小化序列缺乏紧性（高频交错混合陷阱）**：考虑一维区间 $[0,1]$ 上均匀沙土 $\mu = dx|_{[0,1]}$ 运往左右分立两堆 $\nu = \frac{1}{2}\delta_{-1} + \frac{1}{2}\delta_{+1}$。我们可以把 $[0,1]$ 切成 $2k$ 个极细小段，奇数段运往 $-1$、偶数段运往 $+1$，构成映射序列 $T_k(x) = \operatorname{sgn}(\sin(2\pi k x))$。每个 $T_k$ 都严格满足 $(T_k)_\#\mu = \nu$，但当 $k \to \infty$ 时，$T_k$ 在弱拓扑下收敛于零函数 $T_\infty(x) \equiv 0$，其推前测度突变为 $\delta_0 \neq \nu$——极限掉出了单值映射空间！

---

### 27.1.2 Kantorovich（1942）线性规划松弛与经济影子价格对偶

打破百年僵局的钥匙，来自苏联数学家、1975 年诺贝尔经济学奖得主康托罗维奇（Leonid Kantorovich）在 1942 年二战列宁格勒围城期间提出的**线性规划松弛思想**：为什么非要强迫位置 $x$ 处的全部沙土只能运往单一地点 $T(x)$？如果允许把 $x$ 处的沙土按任意比例分装到多辆车上、分别发往不同的目的地 $y$，刚才令蒙日问题瘫痪的原子不可分裂与高频振荡极限瞬间迎刃而解！

在数学上，这样一份“允许质量分流”的广义运输方案，精确等价于乘积空间 $\mathbb{R}^n \times \mathbb{R}^n$ 上的一个联合概率测度 $\pi \in \mathcal{P}(\mathbb{R}^n \times \mathbb{R}^n)$：无穷小测度元 $d\pi(x, y)$ 直接记录了“从源头 $x$ 运往目的地 $y$ 的沙土吨数”。为了保证各源头运出的总量等于 $\mu$、各目的地收到的总量等于 $\nu$，$\pi$ 的两个坐标边缘投影（Marginals）必须分别等于 $\mu$ 和 $\nu$。记全体容许**耦合测度（Couplings / Transport Plans）**之集为

$$\Pi(\mu, \nu) := \Big\{ \pi \in \mathcal{P}(\mathbb{R}^n \times \mathbb{R}^n) : (\operatorname{proj}_x)_\#\pi = \mu,\ (\operatorname{proj}_y)_\#\pi = \nu \Big\}$$

其中 $\operatorname{proj}_x(x,y) = x,\ \operatorname{proj}_y(x,y) = y$。用检验函数刻画，$\pi \in \Pi(\mu,\nu)$ 当且仅当对一切 $(\tilde{\varphi}, \tilde{\psi}) \in C_b(\mathbb{R}^n) \times C_b(\mathbb{R}^n)$，恒有线性积分关系 $\iint [\tilde{\varphi}(x) + \tilde{\psi}(y)]\,d\pi(x,y) = \int \tilde{\varphi}\,d\mu + \int \tilde{\psi}\,d\nu$。请注意：**$\Pi(\mu, \nu)$ 永远非空**，因为至少独立乘积测度 $\mu \otimes \nu$（把每处的沙土按目标全局比例均摊到所有工地）必在其中！如果某个耦合恰好集中在单值映射 $y = T(x)$ 的图像上，即 $\pi_T = (\operatorname{Id} \times T)_\#\mu$，它就退回经典的蒙日确定性映射。

**定义 27.1（二阶矩概率空间 $\mathcal{P}_2(\mathbb{R}^n)$ 与二次 Wasserstein 度量 $W_2$）**
记 $\mathcal{P}_2(\mathbb{R}^n)$ 为 $\mathbb{R}^n$ 上全体二阶矩有限的 Borel 概率测度空间：

$$\mathcal{P}_2(\mathbb{R}^n) := \left\{ \mu \in \mathcal{P}(\mathbb{R}^n) : M_2(\mu) := \int_{\mathbb{R}^n} |x|^2\,d\mu(x) < +\infty \right\}$$

对任意 $\mu, \nu \in \mathcal{P}_2(\mathbb{R}^n)$，它们之间的 **2-Wasserstein 距离（Kantorovich–Rubinstein–Wasserstein Metric）** 定义为 Kantorovich 线性最优传输问题的极小值平方根：

$$W_2(\mu, \nu) := \left( \inf_{\pi \in \Pi(\mu, \nu)} \iint_{\mathbb{R}^n \times \mathbb{R}^n} |x - y|^2\,d\pi(x, y) \right)^{1/2} \tag{27.5}$$

当讨论有界开集（或其闭包）$\Omega \subset \mathbb{R}^n$ 上的概率测度时，相应空间简记为 $\mathcal{P}_2(\Omega)$（支集含于 $\bar{\Omega}$ 的概率测度自然二阶矩一致有界）。

Kantorovich 松弛施展了一场化腐朽为神奇的几何魔术：原本在映射空间中高度非凸、非线性的蒙日问题（27.4），在提升到乘积测度空间后，约束集 $\Pi(\mu, \nu)$ 变成了**紧凸集**（由边缘紧性及 Prokhorov 定理保证在测度窄收敛拓扑下紧致），而目标泛函 $\pi \mapsto \iint |x-y|^2\,d\pi$ 变成了关于 $\pi$ 的**纯线性泛函**！利用非负连续截断逼近 $|x-y|^2 = \sup_{R>0} \min(|x-y|^2, R)$ 的窄下半连续性，变分直接法不加任何光滑性假设便立即保证：**式（27.5）中至少存在一个最优耦合测度 $\pi^* \in \Pi(\mu, \nu)$ 取到精确最小值**！不仅如此，借助精妙的“胶合引理（Gluing Lemma）”——若有从 $\mu_1$ 到 $\mu_2$ 的最优耦合 $\pi_{12}$ 与从 $\mu_2$ 到 $\mu_3$ 的最优耦合 $\pi_{23}$，可沿公共中间边缘 $\mu_2$ 的条件概率解体的纤维拼接出三元耦合 $\sigma \in \mathcal{P}(\mathbb{R}^n \times \mathbb{R}^n \times \mathbb{R}^n)$，再对逐点欧氏距离应用 Minkowski 三角不等式，便可严格证出 $(\mathcal{P}_2(\mathbb{R}^n), W_2)$ 是一个**完备可分度量空间**，且 $W_2(\mu_k, \mu) \to 0$ 等价于测度窄收敛加上二阶矩收敛 $\int |x|^2\,d\mu_k \to \int |x|^2\,d\mu$！

既然变成了无穷维线性规划，线性规划的灵魂必然在于它的**对偶问题（Duality）**。借用 Luis Caffarelli 脍炙人口的经济学寓言来理解 Kantorovich 对偶：假定工兵统帅懒得自己调派千万辆独轮车，一家精明的第三方物流巨头主动找上门来承包工程。物流公司不收里程费，而是制定两张价格表——在采土坑 $x$ 处向统帅收购每吨沙土支付（负收费）报价 $-\tilde{\varphi}(x)$（等价于在源头收取装车费 $\tilde{\varphi}(x)$），在筑垒工地 $y$ 处卸下每吨沙土收取卸货费 $\tilde{\psi}(y)$。如果统帅自己派车从 $x$ 直接拉一吨土去 $y$，动能成本为 $\frac{1}{2}|x - y|^2$（此处我们在对偶推导中除以常数 $2$ 采用动能标度 $\frac{1}{2}|x-y|^2$，这样交叉项 $-x\cdot y$ 前恰无多余系数 $2$，最后乘回 $2$ 即得 $W_2^2$！）。为了让统帅找不到任何一条线路自己单干更划算，物流公司的报价单必须在全空间处处满足**无套利竞争不等式**：

$$\tilde{\varphi}(x) + \tilde{\psi}(y) \le \frac{1}{2}|x - y|^2 \qquad (\forall x, y \in \mathbb{R}^n) \tag{27.6}$$

物流公司追求总营收 $\int_{\mathbb{R}^n} \tilde{\varphi}(x)\,d\mu(x) + \int_{\mathbb{R}^n} \tilde{\psi}(y)\,d\nu(y)$ 的最大化。对任意容许运输计划 $\pi \in \Pi(\mu, \nu)$ 与任意满足（27.6）的无套利价格对 $(\tilde{\varphi}, \tilde{\psi})$，两边关于 $d\pi(x,y)$ 积分立即给出平凡的弱对偶下界：

$$\int_{\mathbb{R}^n} \tilde{\varphi}(x)\,d\mu(x) + \int_{\mathbb{R}^n} \tilde{\psi}(y)\,d\nu(y) = \iint_{\mathbb{R}^n\times\mathbb{R}^n} \big(\tilde{\varphi}(x) + \tilde{\psi}(y)\big)\,d\pi(x,y) \le \frac{1}{2}\iint_{\mathbb{R}^n\times\mathbb{R}^n} |x - y|^2\,d\pi(x,y)$$

现在，让我们施展二次代价 $|x - y|^2$ 独一无二的代数魔法！将式（27.6）右端的平方展开为 $\frac{1}{2}|x - y|^2 = \frac{1}{2}|x|^2 + \frac{1}{2}|y|^2 - x \cdot y$。注意前两项 $\frac{1}{2}|x|^2$ 与 $\frac{1}{2}|y|^2$ 对 $\mu, \nu \in \mathcal{P}_2(\mathbb{R}^n)$ 的积分只取决于固定的边缘二阶矩，与耦合方案完全无关！我们将这两项移到左端，定义**凸势变量变换**：

$$\varphi(x) := \frac{1}{2}|x|^2 - \tilde{\varphi}(x), \qquad \psi(y) := \frac{1}{2}|y|^2 - \tilde{\psi}(y) \tag{27.7}$$

移项反转不等号后，无套利价格约束（27.6）瞬间蜕变为凸分析中最经典的**内积对偶不等式**：

$$\varphi(x) + \psi(y) \ge x \cdot y \qquad (\forall x, y \in \mathbb{R}^n) \tag{27.8}$$

为了最大化原物流总报价 $\int \tilde{\varphi}\,d\mu + \int \tilde{\psi}\,d\nu = \frac{1}{2}M_2(\mu) + \frac{1}{2}M_2(\nu) - \big(\int \varphi\,d\mu + \int \psi\,d\nu\big)$，我们应当在满足式（27.8）的前提下让 $\varphi$ 和 $\psi$ **尽可能小**！固定函数 $\varphi$，满足 $\psi(y) \ge x\cdot y - \varphi(x)\ (\forall x)$ 的逐点最小函数，分毫不差正是第 3 章与第 15 章 §15.4 中反复登场的 **Legendre–Fenchel 共轭（凸共轭）**：

$$\varphi^*(y) := \sup_{x \in \mathbb{R}^n} \big( x \cdot y - \varphi(x) \big)$$

既然把 $\psi$ 压低为 $\varphi^*$ 只会让对偶目标更优，接着固定 $\varphi^*$ 再把 $\varphi$ 压低为二次共轭 $(\varphi^*)^*(x) = \sup_{y \in \mathbb{R}^n}(x\cdot y - \varphi^*(y))$，目标值进一步提升或保持不变！而任何一族仿射线性函数 $x \mapsto x\cdot y - \varphi^*(y)$ 的逐点上确界，**必然是一个下半连续真凸函数（Proper Lower Semicontinuous Convex Function）**！这一双共轭紧化技巧（Double Convexification）直接铸就了如下基石定理：

**定理 27.1（二次代价 Kantorovich 强对偶定理）**
设 $\mu, \nu \in \mathcal{P}_2(\mathbb{R}^n)$。则原始最小搬运功与对偶最大报价之间**无对偶间隙（Zero Duality Gap）**，严格相等：

$$\frac{1}{2} W_2^2(\mu, \nu) = \sup_{(\tilde{\varphi}, \tilde{\psi}) \in \mathcal{A}} \left\{ \int_{\mathbb{R}^n} \tilde{\varphi}(x)\,d\mu(x) + \int_{\mathbb{R}^n} \tilde{\psi}(y)\,d\nu(y) \right\} \tag{27.9}$$

其中 $\mathcal{A} = \{(\tilde{\varphi}, \tilde{\psi}) \in L^1(\mu)\times L^1(\nu) : \tilde{\varphi}(x) + \tilde{\psi}(y) \le \frac{1}{2}|x-y|^2\}$。等价地，用式（27.7）的凸势语言改写，存在下半连续凸函数 $\varphi: \mathbb{R}^n \to \mathbb{R} \cup \{+\infty\}$ 及其 Legendre–Fenchel 共轭 $\varphi^*$，使得上确界精确达到，且满足**互补松弛条件（Complementary Slackness）**：对任意最优耦合 $\pi^* \in \Pi(\mu,\nu)$，在 $\pi^*$ 的支撑集 $\operatorname{supp}(\pi^*) \subset \mathbb{R}^n \times \mathbb{R}^n$ 上恒有等号成立：

$$\varphi(x) + \varphi^*(y) = x \cdot y \qquad \text{对 } \pi^*\text{-几乎处处 } (x,y) \text{（乃至全体 } (x,y) \in \operatorname{supp}(\pi^*)\text{）成立！} \tag{27.10}$$

![图 27.1：从蒙日推前映射到 Kantorovich 耦合平面与对偶凸包络几何](./img/fig_27_1.png)

*图 27.1：从蒙日确定性推前到 Kantorovich 耦合松弛与凸共轭对偶几何。（a）当源测度绝对连续时，最优耦合 $\pi^*$ 浓缩在单调递增光滑曲线 $y = \nabla\varphi(x)$ 上；（b）当源测度含 Dirac 原子 $\delta_0$ 时，Kantorovich 耦合在竖直线 $x=0$ 上自动分岔以完成质量拆分；（c）经凸势变换 $\varphi(x) = \frac{1}{2}|x|^2 - \tilde{\varphi}(x)$ 后，无套利价格下包络化为仿射切超平面族的上确界凸函数，切线斜率直接锁定最优搬运目的地。*

---

### 27.1.3 Brenier（1991）极分解定理与重逢 Monge–Ampère 方程

Kantorovich 松弛虽然漂亮地拿下了最优耦合测度 $\pi^*$ 的存在性，但遗留了一个悬念：工兵统帅终究不想把每一铲沙土都拆成概率碎末，**什么时候最优耦合 $\pi^*$ 根本没有发生质量分流，而是百分之百退化回一个唯一确定的经典蒙日搬运映射 $y = T(x)$？这个最优映射又具有怎样的几何灵魂？**

让我们先在一维空间 $n = 1$ 做一次直击本质的热身。假设一维直线上两列工兵分别守在 $x_1 < x_2$，要把两车沙土运往两个坑位 $y_1 < y_2$。共有两种配对方案：“顺序搬运”（$x_1 \to y_1,\ x_2 \to y_2$）与“交叉搬运”（$x_1 \to y_2,\ x_2 \to y_1$）。计算两种方案的二次代价差：

$$|x_1 - y_2|^2 + |x_2 - y_1|^2 - \big(|x_1 - y_1|^2 + |x_2 - y_2|^2\big) = 2(x_2 - x_1)(y_2 - y_1) > 0$$

交叉搬运严格多耗费了 $2(x_2 - x_1)(y_2 - y_1) > 0$ 的冤枉功！因此，一维最优搬运铁律只有六个字：**按序排队，绝不超车**！设 $\mu \in \mathcal{P}_2(\mathbb{R})$ 无原子（连续累积分布函数 $F_\mu(x) := \mu((-\infty, x])$），定义任意目标测度 $\nu \in \mathcal{P}_2(\mathbb{R})$ 的左连续**广义逆分位数函数（Quantile Function）**：

$$Q_\nu(s) := F_\nu^{-1}(s) = \inf\big\{ y \in \mathbb{R} : F_\nu(y) \ge s \big\}, \qquad s \in (0, 1) \tag{27.11}$$

由于按序搬运必须使点 $x$ 左侧的源质量 $F_\mu(x)$ 恰好填满点 $T(x)$ 左侧的目标质量 $F_\nu(T(x))$，唯一单调递增最优传输映射当场显式锁定为 $T(x) = Q_\nu\big(F_\mu(x)\big)$，且一维 2-Wasserstein 距离彻底坍缩为分位数函数在单位区间 $(0,1)$ 上的平坦 $L^2$ 范数！

**引理 27.1（一维最优传输的分位数等距同构公式）**
对任意一维测度 $\mu, \nu \in \mathcal{P}_2(\mathbb{R})$，映射 $\mu \mapsto Q_\mu$ 给出了度量空间 $(\mathcal{P}_2(\mathbb{R}), W_2)$ 到 Hilbert 空间 $L^2((0,1))$ 中单调递增函数闭凸锥的**精确等距嵌入**：

$$W_2^2(\mu, \nu) = \int_0^1 \big| Q_\mu(s) - Q_\nu(s) \big|^2\,ds \tag{27.12}$$

若 $\mu$ 无原子，则 $T(x) = Q_\nu(F_\mu(x))$ 是唯一最优蒙日映射；因为单调递增函数 $T(x)$ 的不定积分 $\varphi(x) = \int_0^x T(z)\,dz$ 必为**凸函数**，一维最优映射自动形如凸函数的导数 $T = \varphi'$！

但在高维空间 $\mathbb{R}^n\ (n \ge 2)$ 中，点与点之间没有天然的左右大小全序，什么叫“不超车、不走交叉冤枉路”？假如三个矿点 $x_1, x_2, x_3$ 排成正三角形，把它们整体原地旋转一个小角度 $\theta$ 运到目标，每条运输线段也互不相交，这是最优搬运吗？**不是！** 旋转包含涡旋剪切，如果改成就近径向微移，总路程平方和更小！高维空间中彻底消灭一切两体交叉与多体闭合环路涡旋冤枉功的条件，是任意有限长循环置换都不划算的**循环单调性（Cyclical Monotonicity）**：$\sum_{i=1}^k |x_i - y_i|^2 \le \sum_{i=1}^k |x_i - y_{i+1}|^2$，展开即 $\sum_{i=1}^k x_i \cdot (y_{i+1} - y_i) \le 0$。Rockafellar 凸分析定理指出：一个集合在 $\mathbb{R}^n \times \mathbb{R}^n$ 中循环单调，**当且仅当它包含在某个凸函数的次微分图 $\partial\varphi$ 之中**！

1987–1991 年，法国偏微分方程大师 Yann Brenier 将这一几何洞察锻造为现代分析史上最优雅的基石定理之一——它不仅一锤定音解决了高维蒙日问题，更石破天惊地打通了最优传输、Monge–Ampère 方程与连续介质向量场分解的任督二脉！

**定理 27.2（Brenier 最优传输定理与向量场极分解定理，1991）**
设 $\mu, \nu \in \mathcal{P}_2(\mathbb{R}^n)$，且源测度 $\mu$ 关于 $n$ 维 Lebesgue 测度绝对连续：$d\mu(x) = \rho_0(x)\,dx$（更一般地，只需假设 $\mu$ 对一切 Hausdorff 维数 $\le n-1$ 的局部 Lipschitz 超曲面赋零测度，简称“不给小集合赋质量”）。则：

1. **（唯一蒙日映射与凸势梯度结构）** Kantorovich 问题（27.5）存在**唯一**最优耦合 $\pi^* \in \Pi(\mu, \nu)$，且它必然由一个 $\mu$-几乎处处唯一确定的蒙日传输映射 $T: \mathbb{R}^n \to \mathbb{R}^n$ 诱导：$\pi^* = (\operatorname{Id} \times T)_\#\mu$。进一步，存在下半连续真凸函数 $\varphi: \mathbb{R}^n \to \mathbb{R} \cup \{+\infty\}$，使得
   $$T(x) = \nabla\varphi(x) \qquad \text{对 } \mu\text{-几乎处处 } x \in \mathbb{R}^n \text{ 成立} \tag{27.13}$$
   反之，若存在下半连续凸函数 $\varphi$ 使 $(\nabla\varphi)_\#\mu = \nu$ 且 $\int |\nabla\varphi|^2\,d\mu < \infty$，则 $T = \nabla\varphi$ 必为从 $\mu$ 到 $\nu$ 的**唯一**最优传输映射！
2. **（重逢椭圆 Monge–Ampère 方程）** 若 $d\nu(y) = \rho_1(y)\,dy$ 且最优凸势 $\varphi \in C^2$ 为严格凸微分同胚，则推前关系 $(\nabla\varphi)_\#(\rho_0\,dx) = \rho_1\,dy$ 等价于 $\varphi$ 满足第 24 章 §24.3–§24.4 的**自然传输边界条件完全非线性椭圆 Monge–Ampère 方程**：
   $$\rho_1\big(\nabla\varphi(x)\big) \det\big(D^2\varphi(x)\big) = \rho_0(x), \qquad D^2\varphi(x) \ge 0 \tag{27.14}$$
3. **（向量场的 Brenier 极分解 Polar Factorization）** 设 $\Omega \subset \mathbb{R}^n$ 为有界开集（为方便归一化 $|\Omega|=1$），$\mathbf{u} \in L^2(\Omega; \mathbb{R}^n)$ 为任意满足非退化条件（即推前测度 $\nu := \mathbf{u}_\#(dx|_\Omega)$ 关于 Lebesgue 测度绝对连续）的向量场。则存在 $\Omega$ 上唯一（差常数）的凸函数 $\varphi$ 与 $dx$-几乎处处唯一的**保体积可测重排映射** $\mathbf{s}: \Omega \to \Omega$（满足 $\mathbf{s}_\#(dx|_\Omega) = dx|_\Omega$，当 $\mathbf{s}$ 光滑可逆时即 $\det D\mathbf{s}(x) \equiv 1$），使得向量场分解为：
   $$\mathbf{u}(x) = \nabla\varphi\big(\mathbf{s}(x)\big) \qquad \text{a.e. } x \in \Omega \tag{27.15}$$

**【证明几何策略】**
为什么源测度 $\mu$ 一旦绝对连续，Kantorovich 耦合 $\pi^*$ 就不可能把一点 $x_0$ 分裂运往两个不同终点 $y_1 \neq y_2$？几何核心只有一句话：**凸函数不可微的折角尖脊集合至多是 $(n-1)$ 维超曲面，体积为零！** 根据定理 27.1 的互补松弛等式（27.10），最优耦合支集上的每一对点 $(x, y)$ 都必须使非负差函数 $z \mapsto \varphi(z) + \varphi^*(y) - z\cdot y \ge 0$ 在 $z = x$ 处触底归零；只要 $\varphi$ 在 $x$ 处可微，触底极小点的一阶梯度条件当场把目的地 $y$ 唯一锁死为切超平面斜率 $\nabla\varphi(x)$！而凸函数局部 Lipschitz，由 Rademacher 定理它在 Lebesgue 几乎处处皆可微——所有可能一分为二的折角奇点全部被绝对连续测度 $\mu$ 精准无视！

**证明**：
**第一步（由互补松弛与 Rademacher 定理三行锁定 $y = \nabla\varphi(x)$）**。
设 $\pi^* \in \Pi(\mu,\nu)$ 为任一最优耦合，$(\varphi, \varphi^*)$ 为定理 27.1 给出的最优共轭凸势对。因 $\varphi \in L^1(\mu)$，在 $\mu$-几乎处处有 $\varphi(x) < +\infty$。在凸集 $\operatorname{int}(\operatorname{dom}\varphi)$ 上凸函数局部 Lipschitz 连续（而凸集边界 $\partial(\operatorname{dom}\varphi)$ 是 $(n-1)$ 维 Lipschitz 超曲面，由假设其 $\mu$-测度为零）。由经典 Rademacher 定理，$\varphi$ 在全空间 Lebesgue 零测集 $N$ 之外处处经典可微；因 $\mu \ll dx$，故 $\mu(N) = 0$。

现在任取一点 $(x_0, y_0) \in \operatorname{supp}(\pi^*)$ 且使得 $x_0 \notin N$（这样的点集具有全 $\pi^*$-测度 $1$，因为 $\pi^*(N \times \mathbb{R}^n) = \mu(N) = 0$）。根据 Young–Fenchel 全局不等式（27.8）与支撑集等式（27.10），考察关于辅助变量 $z \in \mathbb{R}^n$ 的函数 $G(z) := \varphi(z) + \varphi^*(y_0) - z \cdot y_0$：

$$G(z) \ge 0 \quad (\forall z \in \mathbb{R}^n), \qquad \text{且 } G(x_0) = 0$$

这意味着函数 $G(z)$ 在内部可微点 $z = x_0$ 处达到了**全局最小值**！由于 $\varphi$ 在 $x_0$ 处可微，取任意单位方向向量 $\mathbf{e} \in \mathbb{S}^{n-1}$ 与步长 $h > 0$，由 $G(x_0 \pm h\mathbf{e}) - G(x_0) \ge 0$ 除以 $h$ 并令 $h \downarrow 0$，立得 $\nabla\varphi(x_0) \cdot \mathbf{e} - y_0 \cdot \mathbf{e} = 0$。由方向 $\mathbf{e}$ 的任意性，终点 $y_0$ 被铁腕唯一锁死为：

$$y_0 = \nabla\varphi(x_0)$$

于是，$\pi^*$ 的全部质量集中在映射 $T(x) := \nabla\varphi(x)$ 的图像上，即 $\pi^* = (\operatorname{Id}\times\nabla\varphi)_\#\mu$，自然导出 $(\nabla\varphi)_\#\mu = \nu$！

**第二步（逆命题充足性与唯一性）**。
反之，设 $\tilde{\varphi}$ 为任一下半连续凸函数，满足 $(\nabla\tilde{\varphi})_\#\mu = \nu$ 且 $\nabla\tilde{\varphi} \in L^2(\mu)$。对任意竞争耦合 $\pi \in \Pi(\mu, \nu)$，在 $\pi$-几乎处处有 Young–Fenchel 不等式 $\tilde{\varphi}(x) + \tilde{\varphi}^*(y) \ge x \cdot y$；而对点 $x$ 处可微的图像耦合 $\pi_{\nabla\tilde{\varphi}}$，次微分特征保证 $\tilde{\varphi}(x) + \tilde{\varphi}^*(\nabla\tilde{\varphi}(x)) = x \cdot \nabla\tilde{\varphi}(x)$ 精确取等！对 $\pi$ 积分比大小：

$$\iint_{\mathbb{R}^n\times\mathbb{R}^n} x\cdot y\,d\pi(x,y) \le \int_{\mathbb{R}^n} \tilde{\varphi}(x)\,d\mu(x) + \int_{\mathbb{R}^n} \tilde{\varphi}^*(y)\,d\nu(y) = \int_{\mathbb{R}^n} \Big(\tilde{\varphi}(x) + \tilde{\varphi}^*\big(\nabla\tilde{\varphi}(x)\big)\Big)d\mu(x) = \int_{\mathbb{R}^n} x\cdot\nabla\tilde{\varphi}(x)\,d\mu(x)$$

由于 $\iint |x-y|^2\,d\pi = M_2(\mu) + M_2(\nu) - 2\iint x\cdot y\,d\pi$，最大化交叉内积 $\iint x\cdot y\,d\pi$ 精确等价于极小化平方距离！故 $\pi_{\nabla\tilde{\varphi}}$ 必是最优耦合。若另有一最优耦合 $\tilde{\pi}^*$，由第一步它必形如 $(\operatorname{Id}\times\nabla\hat{\varphi})_\#\mu$；同时二者的凸组合 $\frac{1}{2}\pi_{\nabla\tilde{\varphi}} + \frac{1}{2}\tilde{\pi}^*$ 也是最优耦合，故也必须集中在某个单值梯度映射图像上——但除非 $\nabla\tilde{\varphi}(x) = \nabla\hat{\varphi}(x)$ 对 $\mu$-几乎处处 $x$ 成立，否则在 $\nabla\tilde{\varphi}(x) \neq \nabla\hat{\varphi}(x)$ 的正测度集上中点组合耦合把 $x$ 分裂运往两个不同终点，与第一步直接矛盾！这干净利落地证出了最优映射 $T = \nabla\varphi$ 的唯一性。

**第三步（Monge–Ampère 方程与向量场极分解）**。
当 $\varphi \in C^2$ 严格凸时，$D^2\varphi(x) > 0$，故 $|\det D(\nabla\varphi)(x)| = \det(D^2\varphi(x))$，代入雅可比守恒式（27.3）即得 Monge–Ampère 方程（27.14）（一般粗糙密度下的弱解及 $C^{1,\gamma}/W^{2,p}$ 内蕴正则性由第 24 章 §24.3–§24.4 的 Caffarelli 理论保驾护航，习惯上称为 **Brenier 解**）。最后证明极分解（27.15）：记 $\mu = dx|_\Omega$ 为 $\Omega$ 上均匀测度，$\nu = \mathbf{u}_\#\mu$。因假定 $\nu \ll dx$，反过来对“从目标 $\nu$ 运回均匀源 $\mu$”应用第一部分，存在唯一凸势 $\psi$ 使 $(\nabla\psi)_\#\nu = \mu$，其逆最优传输映射为 $\nabla\varphi$（这里 $\varphi = \psi^*$ 满足 $\nabla\psi(\nabla\varphi(z)) = z$ 对 $dx$-a.e. $z \in \Omega$ 成立，且 $(\nabla\varphi)_\#\mu = \nu$）。令 $\mathbf{s}(x) := \nabla\psi(\mathbf{u}(x))$！首先检验保体积性：$\mathbf{s}_\#\mu = (\nabla\psi)_\#(\mathbf{u}_\#\mu) = (\nabla\psi)_\#\nu = \mu$，故 $\mathbf{s}$ 严格保持 $\Omega$ 上的 Lebesgue 体积不变！其次复合 $\nabla\varphi(\mathbf{s}(x)) = \nabla\varphi(\nabla\psi(\mathbf{u}(x))) = \mathbf{u}(x)$（因为 $\mathbf{u}_\#\mu = \nu$，而 $\nabla\varphi\circ\nabla\psi = \operatorname{Id}$ 在 $\nu$-a.e. 处成立）！唯一性由凸梯度推前的唯一性直接保证。$\blacksquare$

> **【物理洞察：定理假设失效时的“书页分叉反例”与无穷小 Helmholtz–Hodge 分解】**
> 1. **奇异低维源测度的反例**：如果违反定理 27.2 中“$\mu$ 不给 $(n-1)$ 维超曲面赋正测度”的假设会发生什么？设二维平面中源测度集中在竖直轴线段上：$\mu = \mathcal{H}^1|_{\{0\}\times[0,1]}$，而目标测度平分在左右两条平行线段上：$\nu = \frac{1}{2}\mathcal{H}^1|_{\{-1\}\times[0,1]} + \frac{1}{2}\mathcal{H}^1|_{\{+1\}\times[0,1]}$。此时最优凸势恰好是折角绝对值屋脊函数 $\varphi(x_1, x_2) = |x_1|$！它的不可微折痕 $\{x_1 = 0\}$ **分毫不差盖住了源测度 $\mu$ 的全部质量**，次微分 $\partial\varphi(0, x_2) = [-1, +1]\times\{0\}$ 张开成区间，最优耦合被迫将每一点水平劈成左右两半，蒙日映射彻底不存在！
> 2. **有限维矩阵极分解到流体分解的桥梁**：在线性代数中，任意可逆矩阵 $A$ 唯一极分解为 $A = P U$（正定对称矩阵 $P$ 乘正交保体积矩阵 $U$）；式（27.15）$\mathbf{u} = \nabla\varphi \circ \mathbf{s}$ 正是它的**非线性无穷维推广**（凸势梯度 $\nabla\varphi$ 拥有对称半正定雅可比矩阵 $D^2\varphi \ge 0$，扮演正定矩阵 $P$；保体积重排 $\mathbf{s}$ 扮演正交矩阵 $U$）！更奇妙的是，对恒等映射作无穷小微扰 $\mathbf{u}_\varepsilon(x) = x + \varepsilon \mathbf{v}(x)$，此时 $\varphi_\varepsilon(x) = \frac{1}{2}|x|^2 + \varepsilon \phi(x)$，$\mathbf{s}_\varepsilon(x) = x + \varepsilon \mathbf{w}(x)$（保体积 $\det(I + \varepsilon D\mathbf{w}) = 1 \implies \nabla\cdot\mathbf{w} = 0$），代入 $\mathbf{u}_\varepsilon = \nabla\varphi_\varepsilon \circ \mathbf{s}_\varepsilon$ 取一阶导数 $O(\varepsilon)$ 项，立即吐出 $\mathbf{v}(x) = \nabla\phi(x) + \mathbf{w}(x)$——**第 1 章 §1.3 与第 19 章 §19.1 著名的线性 Helmholtz–Hodge 正交分解（无旋梯度场 + 无散不可压缩场），不过是 Brenier 非线性极分解在恒等映射切空间上的无穷小影子！**

![图 27.2：Brenier 凸势梯度无旋最优映射与向量场极分解 $\mathbf{u} = \nabla\varphi \circ \mathbf{s}$](./img/fig_27_2.png)

*图 27.2：Brenier 最优传输映射的凸势梯度结构与连续介质极分解定理。（a1–a2）二次代价最优映射 $T = \nabla\varphi$ 由严格凸势曲面生成，网格仅受无旋主轴伸缩而绝不产生交叉或旋转；（b1–b3）任意非退化向量场 $\mathbf{u}$ 唯一极分解为保体积不可压缩涡旋重排 $\mathbf{s}$ 与凸函数梯度 $\nabla\varphi$ 的复合 $\mathbf{u} = \nabla\varphi \circ \mathbf{s}$。*

---

## 27.2 概率空间上的动力学黎曼几何：Benamou–Brenier 公式与位移测地线

### 27.2.1 物理现场与几何发问：两个高斯波包的“幽灵超距传送” vs 平滑位移插值

在拿下了静态距离 $W_2(\mu, \nu)$ 之后，一个充满诱惑力的微分几何问题跃然纸上：既然 $(\mathcal{P}_2(\mathbb{R}^n), W_2)$ 是一个度量空间，那么连接两个概率密度 $\rho_0$ 与 $\rho_1$ 的**最短路径（测地线 Geodesic）**长什么样？

让我们用一个最直观的物理实验来对比两种截然不同的几何宇宙。假设一维长直管道（或三维空间）中，初始时刻 $t=0$ 有一团集中在左侧 $x = -L e_1$ 处、标准差为 $\sigma \ll L$ 的高斯气体云 $\rho_0(x) = (2\pi\sigma^2)^{-n/2} \exp\big(-\frac{|x + L e_1|^2}{2\sigma^2}\big)$；终止时刻 $t=1$ 这团气体出现在右侧远处 $x = +L e_1$ 处：$\rho_1(x) = (2\pi\sigma^2)^{-n/2} \exp\big(-\frac{|x - L e_1|^2}{2\sigma^2}\big)$。

- **在传统平坦 $L^2(\mathbb{R}^n)$（乃至 $L^1$ 或信息几何 Fisher–Rao / KL 散度）空间中**：连接 $\rho_0$ 与 $\rho_1$ 的线性测地线是逐点凸组合
  $$\rho_t^{L^2}(x) = (1 - t)\rho_0(x) + t\rho_1(x), \qquad t \in [0, 1]$$
  请想象你在实验室里看到这一幕会有多么毛骨悚然：在半途 $t = 1/2$ 时，左侧 $-L e_1$ 处的波包原地塌缩到了半高，右侧 $+L e_1$ 处的波包在真空中凭空长出了半高，而在左右之间的宽阔通道 $|x_1| < L/2$ 中，气体密度始终贴近于零——**没有任何一个气体分子真正穿过中间的物理空间，整团物质靠“原地湮灭 + 异地创生”完成了幽灵般的超距传送！** 更致命的是，计算两者的 $L^2$ 距离平方：
  $$\|\rho_1 - \rho_0\|_{L^2}^2 = \|\rho_0\|_{L^2}^2 + \|\rho_1\|_{L^2}^2 - 2\langle \rho_0, \rho_1\rangle_{L^2} = 2(4\pi\sigma^2)^{-n/2}\left(1 - e^{-\frac{L^2}{\sigma^2}}\right)$$
  一旦分离距离 $L \gg \sigma$，指数重叠项 $e^{-L^2/\sigma^2}$ 瞬间归零，$\|\rho_1 - \rho_0\|_{L^2}$ 被死死卡在常数天花板上，对波包移远了 $10$ 米还是 $1000$ 米**彻底丧失距离感知力（梯度消失死区！）**！（读者将在第 32 章看到，这正是早期生成对抗网络与像素 $L^2$ 自编码器生成模糊双影伪像、最终被 Wasserstein 度量与流匹配彻底取代的几何病根！）

- **在 Wasserstein 度量空间 $(\mathcal{P}_2(\mathbb{R}^n), W_2)$ 中**：根据 Brenier 定理 27.2，从 $\rho_0$ 到 $\rho_1$ 的唯一最优搬运映射就是简单的刚体平移 $T(x) = x + 2L e_1 = \nabla\big(\frac{1}{2}|x|^2 + 2L x_1\big)$。在欧氏空间中，把一颗质点从起点 $x$ 以最小总动能 $\int_0^1 |\dot{\gamma}(t)|^2\,dt$ 在单位时间内运到终点 $y = \nabla\varphi(x)$，唯一的欧拉-拉格朗日轨迹当然是**匀速直线运动** $\gamma_x(t) = (1 - t)x + t\nabla\varphi(x)$！1997 年，Robert McCann 据此定义了最优传输理论中最核心的几何构造——**McCann 位移插值（Displacement Interpolation）**：设 $T = \nabla\varphi$ 是从 $\mu_0$ 到 $\mu_1$ 的 Brenier 最优映射，定义插值映射族 $T_t(x) := (1 - t)x + t\nabla\varphi(x)$ 及插值测度轨道：
  $$\mu_t := \big((1 - t)\operatorname{Id} + t\nabla\varphi\big)_\# \mu_0, \qquad t \in [0, 1] \tag{27.16}$$

请注意一个绝妙性质：因为 $\operatorname{Id}(x) = \nabla\big(\frac{1}{2}|x|^2\big)$ 和 $\nabla\varphi(x)$ 都是凸函数的梯度，对任意 $t \in [0, 1]$，插值势函数 $\varphi_t(x) := \frac{1-t}{2}|x|^2 + t\varphi(x)$ 依然是**凸函数**！由定理 27.2 的充分性判据，$T_t = \nabla\varphi_t$ 自动是从 $\mu_0$ 到 $\mu_t$ 的最优传输映射！直接计算任意两时刻 $0 \le s < t \le 1$ 之间的耦合代价：用确定性映射 $T_{s\to t} = T_t \circ T_s^{-1}$ 将 $\mu_s$ 推前至 $\mu_t$，

$$W_2^2(\mu_s, \mu_t) \le \int_{\mathbb{R}^n} |T_t(x) - T_s(x)|^2\,d\mu_0(x) = (t - s)^2 \int_{\mathbb{R}^n} |\nabla\varphi(x) - x|^2\,d\mu_0(x) = (t - s)^2 W_2^2(\mu_0, \mu_1)$$

开方得 $W_2(\mu_s, \mu_t) \le (t - s) W_2(\mu_0, \mu_1)$；若其中有任何一段严格小于号成立，则由三角不等式 $W_2(\mu_0, \mu_1) \le W_2(\mu_0, \mu_s) + W_2(\mu_s, \mu_t) + W_2(\mu_t, \mu_1) < W_2(\mu_0, \mu_1)$ 矛盾！因此全段恒取等号：**$W_2(\mu_s, \mu_t) = |t - s| W_2(\mu_0, \mu_1)$**——位移插值轨道（27.16）是度量空间 $(\mathcal{P}_2(\mathbb{R}^n), W_2)$ 中名副其实的**常速最短测地线**！

回到刚才的双高斯波包实验：将 $T_t(x) = x + 2t L e_1$ 代入式（27.16），测地线密度分毫不差是单峰高斯波包 $\rho_t(x) = (2\pi\sigma^2)^{-n/2} \exp\big(-\frac{|x - (2t-1)L e_1|^2}{2\sigma^2}\big)$——波包保持原有的钟形轮廓，以恒定速度 $2L e_1$ 稳健平滑地滑过整个空间，且 $W_2(\rho_0, \rho_1) = 2L$ 精确忠实地报告了两团物质质心之间的真实物理距离！更一般地，对于两个不同均值与协方差矩阵的高维各向异性高斯分布，我们有以下优美的闭式解析测地线：

**命题 27.1（高维高斯分布族的 Bures–Wasserstein 闭式距离与椭球测地线）**
设 $\mu_0 = \mathcal{N}(\mathbf{m}_0, \Sigma_0)$ 与 $\mu_1 = \mathcal{N}(\mathbf{m}_1, \Sigma_1)$ 为 $\mathbb{R}^n$ 上两个非退化高斯测度（$\Sigma_0, \Sigma_1$ 为对称正定协方差矩阵）。则：
1. 从 $\mu_0$ 到 $\mu_1$ 的唯一 Brenier 线性最优映射为 $T(x) = \mathbf{m}_1 + A(x - \mathbf{m}_0)$，其中对称正定矩阵 $A$ 为
   $$A = \Sigma_0^{-1/2}\big(\Sigma_0^{1/2}\Sigma_1\Sigma_0^{1/2}\big)^{1/2}\Sigma_0^{-1/2} \tag{27.17}$$
2. 二次 Wasserstein 距离平方精确分离为“质心欧氏平移平方 + 协方差椭球 Bures 度量平方”：
   $$W_2^2(\mu_0, \mu_1) = |\mathbf{m}_0 - \mathbf{m}_1|^2 + \operatorname{tr}\Big(\Sigma_0 + \Sigma_1 - 2\big(\Sigma_0^{1/2}\Sigma_1\Sigma_0^{1/2}\big)^{1/2}\Big) \tag{27.18}$$
3. 位移插值测地线 $\mu_t = \mathcal{N}(\mathbf{m}_t, \Sigma_t)$ 处处保持为高斯分布，其中 $\mathbf{m}_t = (1-t)\mathbf{m}_0 + t\mathbf{m}_1$，$\Sigma_t = \big((1-t)I + t A\big)\Sigma_0\big((1-t)I + t A\big)$。

（验证只需注意 $A$ 对称正定故 $T(x) = \nabla\big(\frac{1}{2}(x-\mathbf{m}_0)^\top A(x-\mathbf{m}_0) + \mathbf{m}_1\cdot x\big)$ 为严格凸二次型梯度，且 $A\Sigma_0 A = \Sigma_1$ 保证推前协方差精确等于 $\Sigma_1$，由定理 27.2 唯一性一步证毕！）

![图 27.3：平坦 $L^2$ 线性插值与 Wasserstein $W_2$ 位移测地线的几何对比](./img/fig_27_3.png)

*图 27.3：平坦欧氏 $L^2$ 线性插值与 Wasserstein $W_2$ 位移测地线的对比。（a）$L^2$ 测地线在起止位置原地增减振幅，中间物理空间无任何物质流过；（b）$W_2$ 位移插值驱动波包沿直线匀速水平平移；（c1–c2）二维各向异性高斯分布在 Bures–Wasserstein 测地线下保持单峰椭圆结构平滑平移与主轴形变，彻底消除 $L^2$ 插值的双影分裂伪像。*

---

### 27.2.2 Benamou–Brenier（2000）流体力学变分公式与动量-密度凸重构

McCann 位移插值用的是拉格朗日粒子追踪视角：$x \mapsto X_t(x) = (1-t)x + t\nabla\varphi(x)$。如果我们站在空间固定观测点 $(x, t)$ 用第 1 章 §1.1 的**欧拉流体力学视角（Eulerian Viewpoint）**观察这条测地线，会看到什么偏微分方程？

设插值映射 $X_t$ 在 $t \in (0,1)$ 可逆（由于 $\varphi$ 凸，对一切 $t \in [0, 1)$ 恒有 $D X_t(x) = (1-t)I + t D^2\varphi(x) \ge (1-t)I > 0$，故在中间所有时刻 $t \in (0,1)$ 雅可比矩阵**严格一致正定可逆**，绝不会发生特征线交叉激波！）。在时刻 $t$ 经过空间位置 $y = X_t(x)$ 的流体微团，其瞬时欧拉速度场为 $\mathbf{v}(X_t(x), t) = \dot{X}_t(x) = \nabla\varphi(x) - x$。一方面，既然所有粒子的质量在拉格朗日流 $X_t$ 推前下严格守恒 $\rho(\cdot, t) = (X_t)_\#\rho_0$，对任意紧支光滑时空检验函数求时间导数，自动给出第 1 章 §1.1 的**连续性质量守恒方程** $\partial_t \rho + \nabla\cdot(\rho\mathbf{v}) = 0$；另一方面，由于每个质点做匀速直线运动，其随体物质加速度恒等于零：$\frac{d}{dt}\mathbf{v}(X_t(x), t) = (\partial_t \mathbf{v} + (\mathbf{v}\cdot\nabla)\mathbf{v})(X_t(x), t) = \mathbf{0}$！

2000 年，Jean-David Benamou 与 Yann Brenier 将这一拉格朗日—欧拉转换提升为连接静态最优传输与动态偏微分方程的核心桥梁，证明了二次 Wasserstein 距离平方分毫不差就是连续性方程约束下可压缩无粘流体的**最小总动能作用量（Least Action Principle）**！

**定理 27.3（Benamou–Brenier 流体动力学公式，2000）**
设 $\rho_0, \rho_1 \in \mathcal{P}_2(\mathbb{R}^n)$（或有界光滑凸域 $\Omega$ 上带固壁不穿透无通量边界条件 $\rho\mathbf{v}\cdot\boldsymbol{\nu} = 0$）。则二次 Wasserstein 距离平方精确等于如下时空偏微分方程约束变分问题的极小值：

$$W_2^2(\rho_0, \rho_1) = \inf_{(\rho, \mathbf{v})} \left\{ \int_0^1 \int_{\mathbb{R}^n} |\mathbf{v}(x,t)|^2 \rho(x,t)\,dx\,dt \;\middle|\; \partial_t \rho + \nabla\cdot(\rho\mathbf{v}) = 0,\ \rho(\cdot,0) = \rho_0,\ \rho(\cdot,1) = \rho_1 \right\} \tag{27.19}$$

其中连续性方程 $\partial_t \rho + \nabla\cdot(\rho\mathbf{v}) = 0$ 在 $\mathbb{R}^n \times (0,1)$ 上按第 10 章广义函数（分布）弱意义理解，即对一切光滑空间有界检验函数 $\phi \in C_c^\infty(\mathbb{R}^n \times [0,1])$，满足

$$\int_{\mathbb{R}^n} \phi(x,1)\,d\rho_1(x) - \int_{\mathbb{R}^n} \phi(x,0)\,d\rho_0(x) = \int_0^1 \int_{\mathbb{R}^n} \big(\partial_t \phi + \mathbf{v}\cdot\nabla\phi\big)\,d\rho_t(x)\,dt \tag{27.20}$$

**【证明几何策略】**
这个定理的证明是拉格朗日粒子轨道、Hamilton–Jacobi 粘性解与 Kantorovich 对偶三剑合璧的典范：（1）证“右端 $\le W_2^2$”只需把刚才构造的匀速直线位移插值轨道代入算动能积分，由于粒子走直线且速度恒定，动能积分瞬间还原为起止距离平方；（2）证“右端 $\ge W_2^2$”若假定速度场光滑，可用特征线流加 Jensen 不等式“弯路动能必大于匀速直线动能”秒杀；而为了对一切粗糙测度弱解严格成立，我们直接亮出第 15 章 §15.4 的 **Hamilton–Jacobi 不等式 $\partial_t\phi + \frac{1}{2}|\nabla\phi|^2 \le 0$** 代入弱形式（27.20）配完全平方，三行代数直接打通 Hopf–Lax 公式与 Kantorovich 对偶下界！

**证明**：
**第一步（上界：代入位移插值直线的动能）**。
在一般测度情形下（无需假定 $\rho_0$ 绝对连续），设 $\pi^* \in \Pi(\rho_0, \rho_1)$ 为最优耦合测度。定义线性插值映射 $\Lambda_t(x,y) := (1-t)x + ty$，令测度轨道 $\rho_t := (\Lambda_t)_\#\pi^*$，并通过向量测度推前定义动量测度 $\mathbf{m}_t := \int (y - x)\delta_{\Lambda_t(x,y)}\,d\pi^*(x,y)$。由 Cauchy–Schwarz 不等式，$\mathbf{m}_t$ 关于 $\rho_t$ 绝对连续，其 Radon–Nikodym 导数给出欧拉速度场 $\mathbf{v}_t = \frac{d\mathbf{m}_t}{d\rho_t}$（在粒子不碰撞处即 $\mathbf{v}(\Lambda_t(x,y), t) = y - x$）。对任意光滑 $\phi(x,t)$，由微积分基本定理 $\phi(y,1) - \phi(x,0) = \int_0^1 \frac{d}{dt}\phi(\Lambda_t(x,y), t)\,dt = \int_0^1 [\partial_t\phi + (y-x)\cdot\nabla\phi](\Lambda_t, t)\,dt$，关于 $d\pi^*(x,y)$ 积分即验证 $(\rho_t, \mathbf{v}_t)$ 严格满足连续性弱形式（27.20）！再由条件期望的 Jensen 不等式计算总动能：

$$\int_0^1 \int_{\mathbb{R}^n} |\mathbf{v}_t(z)|^2\,d\rho_t(z)\,dt \le \int_0^1 \iint_{\mathbb{R}^n\times\mathbb{R}^n} |y - x|^2\,d\pi^*(x,y)\,dt = W_2^2(\rho_0, \rho_1)$$

这就证明了式（27.19）右端下确界 $\le W_2^2(\rho_0, \rho_1)$。

**第二步（下界：Hamilton–Jacobi 亚解配完全平方与 Hopf–Lax 对偶）**。
反过来，任取一对满足弱形式（27.20）且总动能有限的容许轨道 $(\rho_t, \mathbf{v}_t)$。任取有界 Lipschitz 初值势函数 $\phi_0 \in C_b^1(\mathbb{R}^n)$，考察第 15 章 §15.4 凸二次哈密顿方程 $\partial_t\phi + \frac{1}{2}|\nabla\phi|^2 = 0$ 的 Hopf–Lax 演化公式：

$$\phi(x, t) := \inf_{z \in \mathbb{R}^n} \left\{ \phi_0(z) + \frac{1}{2t}|x - z|^2 \right\}, \qquad t \in (0, 1]$$

（经标准时空磨光正则化逼近，由于凸性保持单侧不等式，光滑逼近列满足逐点偏微分不等式 $\partial_t\phi^\varepsilon + \frac{1}{2}|\nabla\phi^\varepsilon|^2 \le 0$）。将光滑亚解 $\phi^\varepsilon$ 作为检验函数代入连续性弱形式（27.20），并对交叉项 $\mathbf{v}\cdot\nabla\phi^\varepsilon$ 施展初等配平方不等式 $\mathbf{v}\cdot\nabla\phi^\varepsilon \le \frac{1}{2}|\mathbf{v}|^2 + \frac{1}{2}|\nabla\phi^\varepsilon|^2$：

$$\begin{aligned}
\int_{\mathbb{R}^n} \phi^\varepsilon(x,1)\,d\rho_1(x) - \int_{\mathbb{R}^n} \phi^\varepsilon(x,0)\,d\rho_0(x) &= \int_0^1 \int_{\mathbb{R}^n} \big(\partial_t\phi^\varepsilon + \mathbf{v}\cdot\nabla\phi^\varepsilon\big)\,d\rho_t\,dt \\
&\le \int_0^1 \int_{\mathbb{R}^n} \underbrace{\left(\partial_t\phi^\varepsilon + \frac{1}{2}|\nabla\phi^\varepsilon|^2\right)}_{\le\, 0}\,d\rho_t\,dt + \frac{1}{2}\int_0^1 \int_{\mathbb{R}^n} |\mathbf{v}(x,t)|^2\,d\rho_t\,dt \\
&\le \frac{1}{2}\int_0^1 \int_{\mathbb{R}^n} |\mathbf{v}(x,t)|^2\,d\rho_t\,dt
\end{aligned}$$

令磨光参数 $\varepsilon \downarrow 0$，注意到在 $t = 1$ 时 Hopf–Lax 公式给出 $\phi(y, 1) = \inf_{x\in\mathbb{R}^n}\big\{\phi_0(x) + \frac{1}{2}|x - y|^2\big\}$，即价格对 $\big(-\phi_0(x),\, \phi(y,1)\big)$ 精确满足 Kantorovich 无套利不等式（27.6）！对全体光滑有界初值 $-\phi_0 = \tilde{\varphi}$ 取上确界，引用 Kantorovich 强对偶定理 27.1（式 27.9），左端上确界恰好等于 $\frac{1}{2}W_2^2(\rho_0, \rho_1)$！两边乘以 $2$，立得 $\int_0^1\int |\mathbf{v}|^2\,d\rho_t\,dt \ge W_2^2(\rho_0, \rho_1)$。上下界严丝合缝夹逼相等！$\blacksquare$

> **【计算洞察：动量换元 $\mathbf{m} = \rho\mathbf{v}$ 化非凸流体为严格凸优化的神来之笔】**
> 许多初读公式（27.19）的学者会困惑：在原始变量 $(\rho, \mathbf{v})$ 中，被积函数 $\rho|\mathbf{v}|^2$ 是三次非凸乘积，约束 $\partial_t\rho + \nabla\cdot(\rho\mathbf{v}) = 0$ 又是双线性耦合，怎么可能好算？Benamou 与 Brenier 指出了一个令最优化专家拍案叫绝的坐标变换——放弃速度 $\mathbf{v}$，改用物理守恒变量**密度与动量密度对 $(\rho, \mathbf{m} := \rho\mathbf{v})$**！
> 1. 连续性约束瞬间变成纯粹的**线性仿射超平面**：$\partial_t\rho + \nabla\cdot\mathbf{m} = 0$；
> 2. 动能被积函数化为透视商函数（Perspective Function）$\Theta(\rho, \mathbf{m}) := \frac{|\mathbf{m}|^2}{\rho}$（规定 $\rho=0, \mathbf{m}=\mathbf{0}$ 时为 $0$，$\rho=0, \mathbf{m}\neq\mathbf{0}$ 时为 $+\infty$，$p < 0$ 时为 $+\infty$）。为什么 $\frac{|\mathbf{m}|^2}{\rho}$ 关于 $(\rho, \mathbf{m})$ 是**联合凸函数**？因为它可以写成无穷多族关于 $(\rho, \mathbf{m})$ 纯线性函数的逐点上确界（恰好对偶于抛物面下方的点集 $a + \frac{1}{2}|\mathbf{b}|^2 \le 0$）：
>    $$\frac{|\mathbf{m}|^2}{2\rho} = \sup_{(a, \mathbf{b}) \in \mathbb{R}\times\mathbb{R}^n:\; a + \frac{1}{2}|\mathbf{b}|^2 \le 0} \big(a\rho + \mathbf{b}\cdot\mathbf{m}\big)$$
> 于是，求解高维非线性 Monge–Ampère 最优传输问题，被彻底转化为线性约束下的光滑凸增广拉格朗日分裂优化（ADMM）！

---

### 27.2.3 Otto 黎曼流形结构：概率切空间、加权椭圆逆与可压缩 vs 不可压缩测地线双生花

Benamou–Brenier 公式（27.19）不仅是一条变分定理，更是打开无穷维微分几何宝库的金钥匙。回顾有限维黎曼流形 $(M, g)$ 上两点距离平方的经典能量公式：$d_g^2(p_0, p_1) = \inf_{\gamma} \int_0^1 g_{\gamma(t)}(\dot{\gamma}(t), \dot{\gamma}(t))\,dt$。将此公式与式（27.19）并排对照，德国偏微分方程宗师 Felix Otto 在 2001 年关于多孔介质方程的开创性论文中敏锐地读出了**概率空间 $\mathcal{P}_2(\Omega)$ 的内蕴无穷维黎曼流形结构（Otto Calculus）**！

为清晰展示其几何骨架，设 $\Omega \subset \mathbb{R}^n$ 为光滑有界连通区域（或全空间 $\mathbb{R}^n$），考察处处严格正的光滑概率密度子流形 $\mathcal{P}_+^\infty(\Omega) = \{\rho \in C^\infty(\bar{\Omega}) : \rho > 0,\ \int_\Omega \rho\,dx = 1\}$。一条穿过点 $\rho$ 的光滑曲线 $t \mapsto \rho_t$，在 $t=0$ 处的无穷小切向量是一个密度变化率函数 $s := \left.\partial_t \rho_t\right|_{t=0}$。由于总质量恒为 $1$，切向量必须满足零积分守恒条件 $\int_\Omega s(x)\,dx = 0$。

怎样测量切向量 $s$ 在点 $\rho$ 处的黎曼模长平方 $\|s\|_{T_\rho\mathcal{P}_2}^2$？根据式（27.19），一个密度变化率 $s$ 可以由许许多多满足连续性方程 $-\nabla\cdot(\rho\mathbf{v}) = s$（及边界无通量 $\mathbf{v}\cdot\boldsymbol{\nu} = 0$）的速度场 $\mathbf{v}$ 驱动产生——因为给 $\mathbf{v}$ 任意叠加上一个满足 $\nabla\cdot(\rho\mathbf{w}) = 0$ 的密度加权无散涡旋场 $\mathbf{w}$，密度变化率丝毫不变！按照黎曼淹没（Riemannian Submersion）的商度量法则，切向量 $s$ 的真实模长平方应当取全体驱动速度场的**最小瞬时动能**：

$$\|s\|_{T_\rho\mathcal{P}_2}^2 := \inf_{\mathbf{v}} \left\{ \int_\Omega |\mathbf{v}(x)|^2 \rho(x)\,dx \;\middle|\; -\nabla\cdot(\rho\mathbf{v}) = s \text{ in }\Omega,\ \mathbf{v}\cdot\boldsymbol{\nu} = 0 \text{ on }\partial\Omega \right\}$$

在带权重 Hilbert 空间 $L^2(\Omega, \rho\,dx; \mathbb{R}^n)$ 中做一次简单变分：在仿射子空间 $\{-\nabla\cdot(\rho\mathbf{v}) = s\}$ 中模长最小的元素 $\mathbf{v}^*$，必然正交于齐次核空间 $\mathcal{K}_\rho = \{\mathbf{w} : \nabla\cdot(\rho\mathbf{w}) = 0,\ \mathbf{w}\cdot\boldsymbol{\nu}=0\}$，即对一切 $\mathbf{w} \in \mathcal{K}_\rho$ 有 $\int_\Omega \mathbf{v}^* \cdot \mathbf{w}\,\rho\,dx = 0$。由加权 Helmholtz–Hodge 分解，与全体无散场正交的向量场**充要地是一个标量势函数 $\phi$ 的梯度：$\mathbf{v}^* = \nabla\phi$**！将其代回连续性约束，势函数 $\phi$（差一个无关紧要的加法常数）由如下一致椭圆散度型 Neumann 边值问题唯一确定（第 12 章 §12.4 Fredholm 择一性：因 $\int_\Omega s\,dx = 0$ 正交于常数核，故唯一可解！）：

$$-\nabla\cdot\big(\rho(x)\nabla\phi(x)\big) = s(x) \quad \text{in }\Omega, \qquad \nabla\phi \cdot \boldsymbol{\nu} = 0 \quad \text{on }\partial\Omega \tag{27.21}$$

**定义 27.2（Otto 无穷维概率流形切空间与黎曼内积）**
在光滑正概率密度点 $\rho \in \mathcal{P}_+^\infty(\Omega)$ 处，通过加权椭圆算子同构 $s = -\nabla\cdot(\rho\nabla\phi) \longleftrightarrow \nabla\phi$，概率流形 $\mathcal{P}_2(\Omega)$ 的切空间 $T_\rho\mathcal{P}_2$ 典范同构于势梯度空间 $\overline{\{\nabla\phi : \phi \in C^\infty(\bar{\Omega}),\ \nabla\phi\cdot\boldsymbol{\nu}|_{\partial\Omega}=0\}}^{L^2(\rho)}$。对任意两个切向量 $s_1 = -\nabla\cdot(\rho\nabla\phi_1)$ 与 $s_2 = -\nabla\cdot(\rho\nabla\phi_2)$，**Otto 黎曼度量张量**定义为

$$g_\rho(s_1, s_2) = \langle \nabla\phi_1, \nabla\phi_2 \rangle_{L^2(\rho)} := \int_\Omega \nabla\phi_1(x) \cdot \nabla\phi_2(x)\,\rho(x)\,dx \tag{27.22}$$

请读者将式（27.21）–（27.22）与本书前面两章的重要几何结构做一次跨越全书的宏大串联：
1. **与第 18 章 §18.2 Cahn–Hilliard 负阶范数的关系**：若将式（27.21）中的动态未知密度 $\rho(x)$ 强行冻结为常数背景 $\rho \equiv 1$，则 $-\Delta\phi = s$，内积（27.22）化为 $\int_\Omega |\nabla(-\Delta)^{-1}s|^2\,dx = \|s\|_{\dot{H}^{-1}(\Omega)}^2$。因此，**Wasserstein 度量 $W_2$ 正是自适应加权负一阶齐次 Sobolev 度量 $\dot{H}^{-1}(\rho)$ 在概率流形上的非线性内蕴化**——它懂得在有物质的地方（$\rho > 0$）分配迁移通道，在真空处（$\rho = 0$）自动关闭通道以严防密度跌成非物理负值！
2. **与第 19 章 §19.2 Arnold 不可压缩流体测地线的“双生花对偶”**：考虑区域 $\Omega$ 上的全体光滑微分同胚群 $\operatorname{Diff}(\Omega)$，赋予右于初始参考密度 $\rho_0 \equiv 1/|\Omega|$ 的流体动能黎曼度量。如果我们研究的是**子流形浸入（Riemannian Immersion）**——限制在保体积微分同胚子群 $\operatorname{SDiff}(\Omega) = \{\eta \in \operatorname{Diff}(\Omega) : \eta_\#\rho_0 = \rho_0\}$（单条垂直纤维）上，切空间是无散向量场 $\nabla\cdot\mathbf{u}=0$，测地线方程正是第 19 章 §19.2 的**不可压缩欧拉涡旋方程** $\partial_t\mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} = -\nabla p$！反过来，如果我们考虑推前投影映射 $\Pi: \operatorname{Diff}(\Omega) \to \mathcal{P}_+^\infty(\Omega),\ \eta \mapsto \eta_\#\rho_0$，Otto（2001）证明 $\Pi$ 是一个精确的**黎曼淹没（Riemannian Submersion）**：垂直切空间（沿纤维打转不改变密度）正是加权无散场 $\{\nabla\cdot(\rho\mathbf{w})=0\}$，而与之正交的**水平切空间（Horizontal Subspace）**恰恰是无旋势流场 $\{\nabla\phi\}$！由黎曼几何 O'Neill 水平提升定理，底流形 $(\mathcal{P}_2(\Omega), g_\rho)$ 上的测地线提升到总空间后保持水平无旋，其控制方程正是无压可压缩欧拉—Hamilton–Jacobi 耦合测地线方程组：
   $$\begin{cases} \partial_t \rho + \nabla\cdot(\rho\nabla\phi) = 0, \\[4pt] \partial_t \phi + \dfrac{1}{2}|\nabla\phi|^2 = 0 \end{cases} \tag{27.23}$$
   顺带地，由黎曼淹没的 **O'Neill 曲率公式**（底空间截面曲率等于水平截面曲率加上 $\frac{3}{4}$ 倍水平场李括号垂直分量模长平方！），既然平坦颗粒运动空间曲率为零，底空间 $(\mathcal{P}_2(\Omega), W_2)$（维数 $n \ge 2$ 时）的截面曲率**恒为非负（Nonnegative Sectional Curvature）**——与 $\operatorname{SDiff}(\mathbb{T}^2)$ 导致蝴蝶混沌的负截面曲率形成阴阳两极的绝美对称！

![图 27.4：Arnold–Otto 几何流体力学对偶全图：从微分同胚群 $\operatorname{Diff}(\Omega)$ 到概率流形 $\mathcal{P}_2(\Omega)$ 的黎曼淹没](./img/fig_27_4.png)

*图 27.4：Arnold（1966）与 Otto（2001）几何流体力学大一统对偶图景。总微分同胚群 $\operatorname{Diff}(\Omega)$ 的单条垂直纤维 $\operatorname{SDiff}(\Omega)$ 承载不可压缩无散欧拉涡旋测地线（左窗），而沿推前映射 $\Pi(\eta)=\eta_\#\rho_0$ 向底空间 $\mathcal{P}_2(\Omega)$ 作黎曼淹没后，与纤维正交的水平切空间 $\{\nabla\phi\}$ 投影生成可压缩无旋位移测地线与 Otto 黎曼度量（右窗）。*

---

## 27.3 Otto 微积分与 JKO 定理：热方程与多孔介质方程的真实几何身份！

### 27.3.1 物理现场与认知危机：热方程为什么不该向 Dirichlet 能量低头？

现在，手握概率流形 $(\mathcal{P}_2(\Omega), g_\rho)$ 的无穷维黎曼标尺，让我们回到本章开篇提出的那个震动百年偏微分方程史的核心追问：**宏观热扩散方程 $\partial_t \rho = \kappa \Delta \rho$ 在自然界中究竟在极小化什么物理量？**

在传统线性泛函分析框架下，人们把未知函数 $\rho(\cdot, t)$ 塞进平坦欧氏内积空间 $L^2(\Omega)$（内积 $\langle s_1, s_2\rangle_{L^2} = \int_\Omega s_1 s_2\,dx$）。如果想要凑出线性耗散算子 $\partial_t \rho = \kappa\Delta\rho = -\operatorname{grad}_{L^2}\mathcal{E}(\rho)$，由于平坦 $L^2$ 梯度就是简单的一阶泛函变分导数 $\frac{\delta\mathcal{E}}{\delta\rho}$，我们被迫倒推出人工泛函 $\mathcal{E}_D(\rho) = \frac{\kappa}{2}\int_\Omega |\nabla\rho(x)|^2\,dx$。这套说辞在分析技巧上固然顺手，但在统计物理学面前却漏洞百出：

1. **物理意义的彻底缺席**：想象一盒互不碰撞、各自做独立布朗热运动的稀薄理想气体分子（第 6 章 §6.1 Einstein 扩散模型）。微观上分子之间既没有弹簧拉扯，也没有界面张力，气体根本不知道宏观密度梯度平方 $|\nabla\rho|^2$ 是何物！系统唯一遵循的热力学第二定律驱动力，是微观状态数对数的负值——即 **Boltzmann–Gibbs 负熵（数学凸熵）泛函**：
   $$\mathcal{H}(\rho) := \int_\Omega \rho(x)\ln\rho(x)\,dx \tag{27.24}$$
   若分子处于外保守力场 $-\nabla V(x)$（如重力场或光镊双阱势）与绝对温度正比于扩散率 $\kappa > 0$ 的热浴中，统计物理唯一合法的驱动泛函是**亥姆霍兹自由能（Helmholtz Free Energy）** $\mathcal{F}_{\mathrm{FP}}(\rho) = \int_\Omega \big(V(x)\rho(x) + \kappa\rho(x)\ln\rho(x)\big)\,dx$。
2. **平坦 $L^2$ 度量对自由能的荒诞扭曲**：如果我们诚实地拿着真物理自由能 $\mathcal{F}_{\mathrm{FP}}(\rho)$，却错误地在平坦 $L^2(\Omega)$ 度量下求最速下降流 $\partial_t\rho = -\frac{\delta\mathcal{F}_{\mathrm{FP}}}{\delta\rho} = -V(x) - \kappa(\ln\rho + 1)$，不仅根本得不到二阶扩散算子，而且总质量 $\frac{d}{dt}\int_\Omega \rho\,dx \neq 0$ 当场泄漏，甚至短时间内密度 $\rho$ 就会跌破零线变成负数使对数崩溃！

一言以蔽之：**不是 Boltzmann 熵错了，而是平坦 $L^2$ 度量配不上质量守恒的概率密度！** 让我们立即见证，当把度量切换为式（27.22）定义的 Wasserstein 黎曼度量 $g_\rho$ 时，奇迹如何在一秒钟之内发生。

---

### 27.3.2 Otto 梯度流主公式：一行几何算子统摄耗散扩散家族

回顾微分几何基本定义：在黎曼流形 $(\mathcal{M}, g)$ 上，光滑泛函 $\mathcal{F}: \mathcal{M} \to \mathbb{R}$ 在点 $\rho$ 处的**黎曼梯度向量** $\operatorname{grad}_g \mathcal{F}(\rho) \in T_\rho\mathcal{M}$，由它与任意切向量 $s \in T_\rho\mathcal{M}$ 的内积等于泛函沿 $s$ 的方向导数唯一确定：

$$g_\rho\big(\operatorname{grad}_{W_2}\mathcal{F}(\rho),\, s\big) = D\mathcal{F}(\rho)[s] = \int_\Omega \frac{\delta\mathcal{F}}{\delta\rho}(x)\, s(x)\,dx \qquad (\forall s \in T_\rho\mathcal{P}_2)$$

其中 $\frac{\delta\mathcal{F}}{\delta\rho}(x)$ 是常规 $L^2$ 一阶变分导数（热力学中称为**化学势 Chemical Potential** $\mu_{\mathrm{chem}}(x)$）。现在，将定义 27.2 的概率切向量典范表示 $s = -\nabla\cdot(\rho\nabla\phi)$（边界满足 $\nabla\phi\cdot\boldsymbol{\nu} = 0$）代入右端，并执行一次分部积分（高斯散度定理，边界项因 $\nabla\phi\cdot\boldsymbol{\nu}|_{\partial\Omega} = 0$ 精确归零！）：

$$\int_\Omega \frac{\delta\mathcal{F}}{\delta\rho}(x)\Big(-\nabla\cdot\big(\rho(x)\nabla\phi(x)\big)\Big)\,dx = \int_\Omega \nabla\left(\frac{\delta\mathcal{F}}{\delta\rho}(x)\right) \cdot \nabla\phi(x)\,\rho(x)\,dx$$

请睁大眼睛将上式右端与 Otto 黎曼内积定义式（27.22）$g_\rho(s_{\mathrm{grad}}, s) = \int_\Omega \nabla\phi_{\mathrm{grad}} \cdot \nabla\phi\,\rho\,dx$ 逐字比对！由于测试势梯度 $\nabla\phi$ 任意，梯度切向量对应的速度势正是化学势本身：$\phi_{\mathrm{grad}} = \frac{\delta\mathcal{F}}{\delta\rho}$，从而概率流形上的黎曼梯度切向量显式表为 $\operatorname{grad}_{W_2}\mathcal{F}(\rho) = -\nabla\cdot\Big(\rho\nabla\frac{\delta\mathcal{F}}{\delta\rho}\Big)$！

取负梯度作为演化方向 $\partial_t \rho = -\operatorname{grad}_{W_2}\mathcal{F}(\rho)$，我们便得到了统领现代非平衡态热力学与耗散偏微分方程的 **Otto 梯度流主方程（Otto Master Equation）**：

$$\partial_t \rho = \nabla\cdot\left( \rho\, \nabla\frac{\delta\mathcal{F}}{\delta\rho} \right) \quad \text{in }\Omega\times(0,\infty), \qquad \rho\nabla\frac{\delta\mathcal{F}}{\delta\rho}\cdot\boldsymbol{\nu} = 0 \quad \text{on }\partial\Omega\times(0,\infty) \tag{27.25}$$

> **【物理洞察：达西渗流—爱因斯坦迁移率—连续性守恒的三位一体】**
> 方程（27.25）的物理图像清澈见底，分三步走完整个非平衡态热力学闭环：
> 1. **算化学势**：对总自由能 $\mathcal{F}(\rho)$ 求一阶变分得到每颗粒子感受到的局部热力学势能 $\mu_{\mathrm{chem}} = \frac{\delta\mathcal{F}}{\delta\rho}$；
> 2. **算漂移速度**：粒子在过阻尼粘性介质中顺着负化学势梯度受力滑行，平均欧拉速度为 $\mathbf{v} = -\nabla\frac{\delta\mathcal{F}}{\delta\rho}$（线性响应/达西定律！）；
> 3. **保质量守恒**：质量通量 $\mathbf{J} = \rho\mathbf{v}$ 代入连续性方程 $\partial_t\rho + \nabla\cdot(\rho\mathbf{v}) = 0$，即得式（27.25）！而且沿此演化轨道，自由能的时间耗散率恒等于速度场在 $L^2(\rho)$ 中的动能负值（流形梯度模长平方）：
>    $$\frac{d}{dt}\mathcal{F}(\rho_t) = -\|\operatorname{grad}_{W_2}\mathcal{F}(\rho_t)\|_{T_{\rho_t}\mathcal{P}_2}^2 = -\int_\Omega \left|\nabla\frac{\delta\mathcal{F}}{\delta\rho}\right|^2 \rho_t(x)\,dx \le 0 \tag{27.26}$$

现在，保持底层的 Wasserstein 黎曼几何 $g_\rho$ 分毫不改，我们只需像更换唱机黑胶唱片一样，把不同的物理热力学泛函 $\mathcal{F}(\rho)$ 放进主方程（27.25），四大经典与现代核心偏微分方程便如魔术般依次自动涌现：

1. **纯 Boltzmann 负熵 $\implies$ 线性热方程**：代入式（27.24）的 $\mathcal{H}(\rho) = \int_\Omega \rho\ln\rho\,dx$。一阶变分为 $\frac{\delta\mathcal{H}}{\delta\rho} = \ln\rho + 1$，求空间梯度得 $\nabla\frac{\delta\mathcal{H}}{\delta\rho} = \frac{\nabla\rho}{\rho}$（这正是第 32 章生成式扩散大模型赖以生存的**对数密度分数场 Score Function** $\nabla\ln\rho$ 的负值！）。将其代入主方程（27.25），前方乘上的流形迁移率权重 $\rho$ **分毫不差精确约掉了分母中的 $\rho$**，瞬间将高度非线性的对数奇异项还原为最纯粹的**线性热方程**！
   $$\partial_t \rho = \nabla\cdot\left(\rho\,\frac{\nabla\rho}{\rho}\right) = \nabla\cdot(\nabla\rho) = \Delta\rho \tag{27.27}$$
   同时，耗散律（27.26）给出 $\frac{d}{dt}\mathcal{H}(\rho_t) = -\int_\Omega \frac{|\nabla\rho_t|^2}{\rho_t}\,dx =: -\mathcal{I}(\rho_t)$——我们在第 6 章 §6.3 靠硬凑分部积分算出来的 **Fisher 信息泛函** $\mathcal{I}(\rho)$，其真实几何身份原来正是 **Boltzmann 熵在概率黎曼流形 $(\mathcal{P}_2, W_2)$ 上的梯度模长平方 $\|\operatorname{grad}_{W_2}\mathcal{H}(\rho)\|_{W_2}^2$**！
2. **亥姆霍兹自由能 $\implies$ 线性 Fokker–Planck（Smoluchowski）方程**：代入含外势 $V(x)$ 的自由能 $\mathcal{F}_{\mathrm{FP}}(\rho) = \int_\Omega \big(V(x)\rho + \kappa\rho\ln\rho\big)\,dx$。化学势为 $V + \kappa(\ln\rho + 1)$，主方程（27.25）直接吐出过阻尼朗之万布朗粒子的 **Fokker–Planck 方程**：
   $$\partial_t \rho = \nabla\cdot(\rho\nabla V) + \kappa\Delta\rho = \kappa\nabla\cdot\left(\rho\nabla\ln\frac{\rho}{e^{-V/\kappa}}\right) \tag{27.28}$$
   当耗散率 $\int_\Omega |\nabla(V + \kappa\ln\rho)|^2\rho\,dx = 0$ 时，连通域上必有 $V + \kappa\ln\rho = \text{const}$，唯一全局稳态极小点自动锁定为统计力学正则系综 **Gibbs–Boltzmann 平衡分布** $\rho_\infty(x) = Z^{-1} e^{-V(x)/\kappa}$！
3. **理想气体多方内能 $\implies$ 非线性退化多孔介质方程（PME）**：考虑挤在地下砂岩孔隙中的高密度理想气体，其热力学多方状态方程为压强 $p(\rho) = \rho^m\ (m > 1)$，单位体积等温/绝热压缩内能泛函（数学上亦称 Rényi / Tsallis 幂次熵）为
   $$\mathcal{U}_m(\rho) := \frac{1}{m - 1}\int_{\mathbb{R}^n} \rho(x)^m\,dx \qquad (m > 1) \tag{27.29}$$
   计算一阶化学势（流体比焓）：$\frac{\delta\mathcal{U}_m}{\delta\rho} = \frac{m}{m - 1}\rho^{m-1}$。代入 Otto 主方程（27.25），注意代数恒等式 $\rho\nabla\big(\frac{m}{m-1}\rho^{m-1}\big) = m\rho\cdot\rho^{m-2}\nabla\rho = m\rho^{m-1}\nabla\rho = \nabla(\rho^m)$，一行立即诞生大名鼎鼎的**非线性退化多孔介质方程（Porous Medium Equation, PME）**：
   $$\partial_t \rho = \Delta(\rho^m) = \nabla\cdot\big(m\rho^{m-1}\nabla\rho\big) \qquad (m > 1) \tag{27.30}$$
   （注：当 $m \downarrow 1$ 时，减掉常数质量后 $\frac{\rho^m - \rho}{m - 1} \to \rho\ln\rho$，内能泛函 $\mathcal{U}_m$ 光滑退回 Boltzmann 负熵 $\mathcal{H}$，多孔介质方程也同步退回线性热方程 $\partial_t\rho = \Delta\rho$！）
4. **两体吸引/排斥互作用能 $\implies$ 非局部聚集扩散与趋化 Keller–Segel 方程**：再叠加上对偶核 $W(x - y) = W(y - x)$ 描述的粒子间引力或生物趋化信号吸引势能 $\mathcal{W}(\rho) = \frac{1}{2}\iint_{\mathbb{R}^n\times\mathbb{R}^n} W(x-y)\rho(x)\rho(y)\,dx\,dy$（变分导数为卷积 $W * \rho$），主方程（27.25）立刻给出宏观生物群体聚集/黏菌趋化模型 $\partial_t\rho = \Delta(\rho^m) + \nabla\cdot\big(\rho(\nabla W * \rho)\big)$！

---

### 27.3.3 Jordan–Kinderlehrer–Otto（JKO 1998）隐式变分步进定理：让形式几何化为严格分析铁律

Otto 微积分在形式推导上美得令人窒息，但严谨的偏微分方程学者绝不会止步于形式计算：全体概率测度空间 $\mathcal{P}_2(\mathbb{R}^n)$ 中包含大量带有零密度真空区 $\{\rho = 0\}$ 甚至奇异脉冲的测度，在真空区加权椭圆算子 $-\nabla\cdot(\rho\nabla\phi) = s$ 彻底退化丧失一致椭圆性，此时 $\mathcal{P}_2(\mathbb{R}^n)$ 并**不是**一个拥有光滑图卡的无穷维 Banach 流形！我们凭什么断言热方程或 Fokker–Planck 方程在严格测度论意义下真是自由能在 $(\mathcal{P}_2, W_2)$ 上的梯度流？

1998 年，Richard Jordan、David Kinderlehrer 与 Felix Otto 发表了被尊为现代变分演化 PDE 分水岭的经典论文 *The Variational Formulation of the Fokker–Planck Equation*（简称 **JKO 定理**）。他们借用 Ennio De Giorgi 为一般度量空间设计的**极小化运动（Minimizing Movements）**框架——回顾欧氏空间 $\mathbb{R}^d$ 中常微分梯度流 $\dot{x}(t) = -\nabla F(x(t))$ 的向后隐式欧拉格式 $\frac{x^{k+1} - x^k}{\tau} = -\nabla F(x^{k+1})$，该差分方程等价于每一步求解无导数极小化问题 $x^{k+1} = \operatorname*{arg\,min}_x \big\{ \frac{|x - x^k|^2}{2\tau} + F(x) \big\}$！在这一变分写法中，**切空间与导数全部消失了，唯一需要用到的只有两点间的距离平方 $|x - x^k|^2$ 与泛函值 $F(x)$**！

**定义 27.3（JKO 隐式变分时间步进格式 / Wasserstein 近端算子）**
给定时间步长 $\tau > 0$、驱动泛函 $\mathcal{F}: \mathcal{P}_2(\mathbb{R}^n) \to (-\infty, +\infty]$ 及初始概率分布 $\rho_\tau^0 = \rho_0 \in \mathcal{P}_2(\mathbb{R}^n)$，**JKO 递推变分序列** $\{\rho_\tau^k\}_{k=0}^\infty$ 通过逐步求解如下纯度量空间极小化问题生成：

$$\rho_\tau^{k+1} \in \operatorname*{arg\,min}_{\rho \in \mathcal{P}_2(\mathbb{R}^n)} \left\{ \frac{1}{2\tau} W_2^2(\rho, \rho_\tau^k) + \mathcal{F}(\rho) \right\} \tag{27.31}$$

请仔细端详式（27.31）：大括号里前半项是阻止分布单步跳得太远的“最优传输惯性刹车罚项” $\frac{1}{2\tau}W_2^2(\rho, \rho_\tau^k)$，后半项是催促分布降低热力学势的自由能 $\mathcal{F}(\rho)$——**整条公式里连半个空间偏导数 $\nabla$ 或拉普拉斯 $\Delta$ 的影子都没有**！然而当时间步长 $\tau \downarrow 0$ 时，二阶抛物偏微分算子竟会从这纯零阶的搬运几何中破茧而出！

**定理 27.4（Jordan–Kinderlehrer–Otto 定理，1998）**
设外势 $V \in C^\infty(\mathbb{R}^n)$ 满足 $V(x) \ge 0$ 且 $|\nabla V(x)| \le C(1 + |x|)$，扩散温度系数 $\kappa > 0$，自由能泛函定义为（当 $\rho$ 不关于 $dx$ 绝对连续时规定 $\mathcal{F}_{\mathrm{FP}}(\rho) = +\infty$）：

$$\mathcal{F}_{\mathrm{FP}}(\rho) := \int_{\mathbb{R}^n} \Big( V(x)\rho(x) + \kappa\rho(x)\ln\rho(x) \Big)\,dx$$

设初值 $\rho_0 \in \mathcal{P}_2(\mathbb{R}^n)$ 满足 $\mathcal{F}_{\mathrm{FP}}(\rho_0) < +\infty$。则：
1. 对任意步长 $\tau > 0$ 及每一步 $k \ge 0$，JKO 变分问题（27.31）在 $\mathcal{P}_2(\mathbb{R}^n)$ 中存在**唯一**极小解 $\rho_\tau^{k+1} \ll dx$，且满足单步自由能严格耗散不等式 $\frac{1}{2\tau}W_2^2(\rho_\tau^{k+1}, \rho_\tau^k) + \mathcal{F}_{\mathrm{FP}}(\rho_\tau^{k+1}) \le \mathcal{F}_{\mathrm{FP}}(\rho_\tau^k)$；
2. 定义分片常数时间插值轨道 $\rho_\tau(t) := \rho_\tau^{\lfloor t/\tau \rfloor}\ (t \ge 0)$。当 $\tau \downarrow 0$ 时，对任意有限终时 $T > 0$，$\rho_\tau \to \rho$ 在 $L^1\big((0,T)\times\mathbb{R}^n\big)$ 中强收敛（且对每个时刻 $t \ge 0$ 在 $W_2$ 度量下收敛），其极限 $\rho(x,t)$ 恰为 **Fokker–Planck 方程（27.28）满足初值 $\rho(\cdot,0) = \rho_0$ 的唯一经典光滑解**！

**【证明几何策略】**
没有导数的极小点 $\rho_\tau^{k+1}$ 怎样推导出二阶偏微分方程？如果在传统 $L^2$ 空间作外变分 $\rho_\tau^{k+1} + \varepsilon \eta$，一旦 $\rho_\tau^{k+1}$ 在某处贴近零，加减扰动就会破坏正性，且无法跟 $W_2^2$ 的耦合测度挂钩！JKO 三位作者祭出了几何变分法中的绝世好剑——**内部流形微分同胚推前变分（Inner / Domain Variation）**：不增减高度，而是用紧支光滑向量场 $\boldsymbol{\xi}(y) = \nabla\zeta(y)\ (\zeta \in C_c^\infty(\mathbb{R}^n))$ 生成无穷小空间形变流 $\Phi_\varepsilon(y) = y + \varepsilon\boldsymbol{\xi}(y)$，把极小分布水平推前为 $\rho_\varepsilon := (\Phi_\varepsilon)_\# \rho_\tau^{k+1}$！当计算熵 $\int \rho_\varepsilon\ln\rho_\varepsilon$ 对 $\varepsilon = 0$ 的导数时，雅可比行列式展开 $\ln\det(I + \varepsilon D\boldsymbol{\xi}) = \varepsilon \nabla\cdot\boldsymbol{\xi} + O(\varepsilon^2) = \varepsilon \Delta\zeta + O(\varepsilon^2)$ **兵不血刃地直接把二阶拉普拉斯算子 $\Delta\zeta$ 从体积膨胀率中变了出来**！

**证明（核心骨架完整推导）**：
**第一步（单步存在唯一性与先验能量望远镜界）**。
用高斯背景测度重写负熵：记标准高斯密度 $g(x) = (2\pi)^{-n/2}e^{-|x|^2/2}$，则 $\int \rho\ln\rho\,dx = \mathrm{KL}(\rho \| g) - \frac{n}{2}\ln(2\pi) - \frac{1}{2}M_2(\rho)$。由于相对熵 $\mathrm{KL}(\rho \| g) \ge 0$ 且严格凸、下半连续，而外面的 $-\frac{\kappa}{2}M_2(\rho)$ 在 $\tau$ 充分小时（或任意 $\tau > 0$ 利用三角不等式 $M_2(\rho) \le 2W_2^2(\rho, \rho_\tau^k) + 2M_2(\rho_\tau^k)$ 结合 Jensen 不等式控制负部 $(\rho\ln\rho)_-$）完全被正定的 $\frac{1}{2\tau}W_2^2(\rho, \rho_\tau^k)$ 控制，目标泛函在窄拓扑下强制、下半连续且关于测度线性凸组合严格凸（$W_2^2(\cdot, \rho_\tau^k)$ 凸，$\rho\ln\rho$ 严格凸），故唯一极小点 $\rho_\tau^{k+1}$ 必然存在。将竞争者取为上一步 $\rho = \rho_\tau^k$（此时 $W_2^2 = 0$），立得 $\frac{1}{2\tau}W_2^2(\rho_\tau^{k+1}, \rho_\tau^k) \le \mathcal{F}_{\mathrm{FP}}(\rho_\tau^k) - \mathcal{F}_{\mathrm{FP}}(\rho_\tau^{k+1})$。对 $k = 0, 1, \dots, N-1$ 望远镜累加，得到核心**总动能耗散先验上界**：

$$\frac{1}{2\tau}\sum_{k=0}^{N-1} W_2^2\big(\rho_\tau^{k+1}, \rho_\tau^k\big) \le \mathcal{F}_{\mathrm{FP}}(\rho_0) - \inf_{\mathcal{P}_2}\mathcal{F}_{\mathrm{FP}} \le C_0 < +\infty \tag{27.32}$$

由此对任意两时刻 $0 \le s < t \le T$（相隔 $m \approx \frac{t-s}{\tau}$ 步），由三角不等式与 Cauchy–Schwarz 不等式立得时间 $1/2$-Hölder 等度连续界：

$$W_2\big(\rho_\tau(t), \rho_\tau(s)\big) \le \sum_{k=\lfloor s/\tau\rfloor}^{\lfloor t/\tau\rfloor - 1} W_2(\rho_\tau^{k+1}, \rho_\tau^k) \le \left(m \sum W_2^2(\rho_\tau^{k+1}, \rho_\tau^k)\right)^{1/2} \le \sqrt{2C_0}\,\sqrt{|t - s| + \tau}$$

**第二步（推前流内变分导出离散欧拉-拉格朗日方程——全证明最闪耀的一击！）**。
任取紧支光滑标量测试函数 $\zeta \in C_c^\infty(\mathbb{R}^n)$，令紧支向量场 $\boldsymbol{\xi}(y) := \nabla\zeta(y)$。当 $|\varepsilon|$ 充分小时，$\Phi_\varepsilon(y) := y + \varepsilon\boldsymbol{\xi}(y)$ 是 $\mathbb{R}^n$ 到自身的 $C^\infty$ 微分同胚，其雅可比矩阵为 $D\Phi_\varepsilon(y) = I + \varepsilon D^2\zeta(y)$，行列式满足精确一阶展开：

$$\det D\Phi_\varepsilon(y) = 1 + \varepsilon\operatorname{tr}\big(D^2\zeta(y)\big) + O(\varepsilon^2) = 1 + \varepsilon\Delta\zeta(y) + O(\varepsilon^2)$$

定义推前竞争概率测度 $\rho_\varepsilon := (\Phi_\varepsilon)_\#\rho_\tau^{k+1}$。由换元雅可比公式（27.3），其密度满足 $\rho_\varepsilon(\Phi_\varepsilon(y)) = \frac{\rho_\tau^{k+1}(y)}{\det D\Phi_\varepsilon(y)}$。让我们分别计算式（27.31）中两项在 $\varepsilon = 0$ 处的变化率：

1. **自由能项的精确求导**：利用推前检验积分式（27.2）作变量拉回 $z = \Phi_\varepsilon(y),\ dz = \det D\Phi_\varepsilon(y)\,dy$：
   $$\begin{aligned}
   \mathcal{F}_{\mathrm{FP}}(\rho_\varepsilon) &= \int_{\mathbb{R}^n} V\big(\Phi_\varepsilon(y)\big)\rho_\tau^{k+1}(y)\,dy + \kappa\int_{\mathbb{R}^n} \rho_\tau^{k+1}(y)\ln\left(\frac{\rho_\tau^{k+1}(y)}{\det D\Phi_\varepsilon(y)}\right)\,dy \\
   &= \mathcal{F}_{\mathrm{FP}}(\rho_\tau^{k+1}) + \int_{\mathbb{R}^n} \Big[ V\big(y + \varepsilon\nabla\zeta(y)\big) - V(y) - \kappa\ln\det\big(I + \varepsilon D^2\zeta(y)\big) \Big]\rho_\tau^{k+1}(y)\,dy
   \end{aligned}$$
   请看这鬼斧神工的一幕：麻烦的未知粗糙项 $\rho_\tau^{k+1}\ln\rho_\tau^{k+1}$ 与参数 $\varepsilon$ 完全解耦脱出，所有关于 $\varepsilon$ 的依赖全都落在了已知光滑函数 $V$ 和 $\zeta$ 身上！在积分号下对 $\varepsilon = 0$ 求一阶导数，瞬间得到
   $$\left.\frac{d}{d\varepsilon}\right|_{\varepsilon=0} \mathcal{F}_{\mathrm{FP}}(\rho_\varepsilon) = \int_{\mathbb{R}^n} \Big( \nabla V(y)\cdot\nabla\zeta(y) - \kappa\Delta\zeta(y) \Big)\rho_\tau^{k+1}(y)\,dy \tag{27.33}$$

2. **Wasserstein 距离项的上界导数锁死**：设 $\pi_k^* \in \Pi(\rho_\tau^k, \rho_\tau^{k+1})$ 为连接 $\rho_\tau^k$ 与极小解 $\rho_\tau^{k+1}$ 的最优耦合测度。现将第二个坐标通过 $\Phi_\varepsilon$ 推前，构造耦合测度 $\pi_\varepsilon := (\operatorname{Id}\times\Phi_\varepsilon)_\#\pi_k^*$。显然 $\pi_\varepsilon \in \Pi(\rho_\tau^k, \rho_\varepsilon)$ 是连接 $\rho_\tau^k$ 与 $\rho_\varepsilon$ 的一个合法竞争耦合！因此由 $W_2^2$ 的下确界定义，对一切小 $\varepsilon \in (-\varepsilon_0, \varepsilon_0)$ 恒有单侧上界控制：
   $$\frac{1}{2\tau}W_2^2(\rho_\varepsilon, \rho_\tau^k) - \frac{1}{2\tau}W_2^2(\rho_\tau^{k+1}, \rho_\tau^k) \le \frac{1}{2\tau}\iint_{\mathbb{R}^n\times\mathbb{R}^n} \Big( \big|y + \varepsilon\nabla\zeta(y) - x\big|^2 - |y - x|^2 \Big)\,d\pi_k^*(x,y)$$
   而根据 $\rho_\tau^{k+1}$ 在式（27.31）中的极小性，对一切正负小 $\varepsilon$，总和差必须非负：
   $$0 \le \left[\frac{1}{2\tau}W_2^2(\rho_\varepsilon, \rho_\tau^k) + \mathcal{F}_{\mathrm{FP}}(\rho_\varepsilon)\right] - \left[\frac{1}{2\tau}W_2^2(\rho_\tau^{k+1}, \rho_\tau^k) + \mathcal{F}_{\mathrm{FP}}(\rho_\tau^{k+1})\right]$$
   将上一步的耦合二次展开上界代入右端，令 $\varepsilon \downarrow 0$ 与 $\varepsilon \uparrow 0$ 正反两侧同时除以 $\varepsilon$ 夹逼，一阶系数被迫恒等于零！这立即给出了黄金般的**离散 JKO 欧拉-拉格朗日弱恒等式**：
   $$\frac{1}{\tau}\iint_{\mathbb{R}^n\times\mathbb{R}^n} (y - x)\cdot\nabla\zeta(y)\,d\pi_k^*(x, y) + \int_{\mathbb{R}^n} \Big(\nabla V(y)\cdot\nabla\zeta(y) - \kappa\Delta\zeta(y)\Big)\rho_\tau^{k+1}(y)\,dy = 0 \tag{27.34}$$

**第三步（泰勒展开消去耦合与 $\tau \downarrow 0$ 连续极限）**。
对紧支光滑测试函数 $\zeta$ 在点 $y$ 附近做二阶泰勒展开：$\zeta(x) = \zeta(y) + (x - y)\cdot\nabla\zeta(y) + R_\zeta(x, y)$，其中余项一致满足 $|R_\zeta(x,y)| \le \frac{1}{2}\|D^2\zeta\|_{L^\infty}|x - y|^2$。于是，式（27.34）第一项关于 $d\pi_k^*(x,y)$ 积分精确化为边缘期望差加余项：

$$\iint (y - x)\cdot\nabla\zeta(y)\,d\pi_k^*(x,y) = \int_{\mathbb{R}^n} \zeta(y)\rho_\tau^{k+1}(y)\,dy - \int_{\mathbb{R}^n} \zeta(x)\rho_\tau^k(x)\,dx + \iint R_\zeta(x,y)\,d\pi_k^*(x,y)$$

而余项积分模长不超过 $\frac{1}{2}\|D^2\zeta\|_{L^\infty} \iint |x - y|^2\,d\pi_k^* = \frac{1}{2}\|D^2\zeta\|_{L^\infty} W_2^2(\rho_\tau^{k+1}, \rho_\tau^k)$！现在推广至含时检验函数 $\zeta \in C_c^\infty(\mathbb{R}^n \times [0, T))$，将式（27.34）乘以 $\tau$ 并对所有时间步 $k = 0, 1, \dots$ 求和：左端第一项望远镜错位相减化为离散时间导数，而全部二阶泰勒余项之和由先验能量界（27.32）完美压制为：

$$\sum_{k\ge 0} \frac{1}{2}\|D^2\zeta\|_{L^\infty} W_2^2(\rho_\tau^{k+1}, \rho_\tau^k) \le C_0 \|D^2\zeta\|_{L^\infty}\, \tau \xrightarrow{\tau \downarrow 0} 0\ !$$

结合第一步的 $W_2$ 时间等度连续性（Arzelà–Ascoli 定理）以及熵上界提供的局部弱 $L^1$ 等度可积紧性（Dunford–Pettis 定理），选出子列令 $\tau \downarrow 0$，离散和式（27.34）丝滑收敛为连续分布弱解恒等式：

$$-\int_{\mathbb{R}^n}\zeta(x,0)\rho_0(x)\,dx - \int_0^\infty\int_{\mathbb{R}^n} \partial_t\zeta\,\rho\,dx\,dt + \int_0^\infty\int_{\mathbb{R}^n} \big(\nabla V\cdot\nabla\zeta - \kappa\Delta\zeta\big)\rho\,dx\,dt = 0$$

最后由线性抛物 Fokker–Planck 方程分布弱解的唯一性与内部光滑性（第 6 章 §6.2 与第 13 章正则性），全序列无需选子列整体收敛至唯一光滑解 $\rho(x,t)$（强 $L^1$ 收敛由严格凸熵收敛蕴含范数收敛升级得到）。$\blacksquare$

![图 27.5：JKO 隐式变分步进器在概率流形自由能地形上的近端投影折线轨道](./img/fig_27_5.png)

*图 27.5：JKO 隐式变分运动（Minimizing Movements）在概率流形上的近端投影几何。（a）在高斯参数半平面 $(m, \sigma)$（精确等距于 $W_2$ 度量 $ds_{W_2}^2 = dm^2 + d\sigma^2$）上，每一步 JKO 极小化等价于寻找以 $\rho_\tau^k$ 为球心的距离平方罚圆与自由能等高面的内切触点，自动实现向后隐式欧拉无条件稳定步进；（b）当步长 $\tau \downarrow 0$ 时，分片常数自由能阶梯单调逼近光滑耗散曲线，且 $W_2$ 轨道误差呈现严格 $O(\tau)$ 一阶收敛。*

---

### 27.3.4 非线性退化扩散奇迹：多孔介质方程（PME）的有限传播速度与 Barenblatt 自相似圆丘解

领略了线性 Fokker–Planck 方程的变分重生后，让我们将聚光灯投向式（27.30）导出的**非线性退化多孔介质方程** $\partial_t \rho = \Delta(\rho^m)\ (m > 1)$。在地下油气田开发工程中，当高压天然气注入干燥的多孔砂岩层时，气体质量守恒 $\partial_t\rho + \nabla\cdot(\rho\mathbf{v}) = 0$、岩石孔隙达西渗流阻力定律 $\mathbf{v} = -\nabla p$ 与多方气体状态方程 $p \propto \rho^{m-1}$（注：渗流力学中通过时间缩放归一化常数后即化为 $\partial_t\rho = \Delta(\rho^m)$）共同支配了气团的扩张。

将散度展开写为拟线性抛物形式 $\partial_t\rho = \nabla\cdot\big(D(\rho)\nabla\rho\big)$，有效扩散率 $D(\rho) = m\rho^{m-1}$ 暴露出了它与第 6 章线性热方程（$m=1,\ D \equiv 1$）之间翻天覆地的物理分野：
- 在第 6 章 §6.1–§6.2 的线性热方程中，$D \equiv 1 > 0$ 在全空间一致非退化。哪怕 $t = 0$ 时只在原点滴入一滴紧支墨水 $\rho_0 = M\delta_0$，高斯热核 $\Gamma(x,t) = (4\pi t)^{-n/2}e^{-|x|^2/(4t)}$ 在任意微小的正时刻 $t = 10^{-100}$ 秒后就已经在十亿光年之外严格大于零（**无限传播速度 Infinite Speed of Propagation**）！
- 而在多孔介质方程（$m > 1$）中，一旦到达气体团与外围干燥岩石交界的**真空边缘 $\{\rho = 0\}$**，扩散系数 $D(0) = m \cdot 0^{m-1} = 0$ **当场退化归零**！没有气体密度就没有推挤外围分子的压力，气体前锋绝不可能超指数逃逸到无穷远，而是形成一道泾渭分明、以**严格有限速度（Finite Speed of Propagation）**向外推进的动态自由边界 $\Gamma_t = \partial\{\rho(\cdot,t) > 0\}$！

这团从点源脉冲 $\rho(x, 0) = M \delta_0$ 释放的高压气体，究竟按什么时间幂律向外扩张？轮廓又长什么样？让我们先动用第 1 章 §1.5 的**标度变换群（Scaling Group）**秒算扩张指数，再用 Otto 的 **Wasserstein 谐振子重标度几何**不解一行微分方程直接写出精确解析解！

设点源解具有自相似形式 $\rho(x, t) = t^{-\alpha} F\big(x t^{-\beta}\big)$，记重标度空间变量为 $y = x t^{-\beta}$。
1. **总质量守恒定第一条标度线**：对任意 $t > 0$，$\int_{\mathbb{R}^n} t^{-\alpha} F(x t^{-\beta})\,dx = t^{-\alpha + n\beta}\int_{\mathbb{R}^n} F(y)\,dy \equiv M$ 与时间 $t$ 无关，强迫指数满足 $\alpha = n\beta$！
2. **PDE 平衡定第二条标度线**：左端 $\partial_t\rho$ 的时间尺度幂次为 $t^{-\alpha - 1}$，右端 $\Delta_x(\rho^m)$ 的时间尺度幂次为 $t^{-m\alpha - 2\beta}$。令两幂次严格相等：$-\alpha - 1 = -m\alpha - 2\beta$。将 $\alpha = n\beta$ 代入，一秒钟解出**反常亚扩散标度指数（Anomalous Subdiffusion Exponents）**：
   $$\beta = \frac{1}{n(m - 1) + 2}, \qquad \alpha = \frac{n}{n(m - 1) + 2} \tag{27.35}$$
   请立即检验物理极限：当 $m \to 1^+$ 时，$\beta \to \frac{1}{2},\ \alpha \to \frac{n}{2}$，分毫不差还原第 6 章 §6.1 布朗运动抛物标度 $|x| \sim t^{1/2}$！而对一切多孔介质 $m > 1$，恒有 $0 < \beta < \frac{1}{2}$——非线性真空退化拖慢了扩散步伐，气团半径仅按亚布朗幂律 $R(t) \propto t^{\frac{1}{n(m-1)+2}}$ 缓慢扩张！

接下来求自相似轮廓 $F(y)$。传统做法是代入 PDE 硬解二阶非线性常微分方程；但 Felix Otto（2001）指出了一个美轮美奂的几何捷径：在自相似移动标架 $y = x t^{-\beta}$ 与对数时间 $\tau_{\mathrm{log}} = \ln t$ 下，令 $\rho(x,t) = t^{-n\beta} f(x t^{-\beta}, \ln t)$，直接求导验证重标度密度 $f(y, \tau_{\mathrm{log}})$ 满足的方程恰为：

$$\partial_{\tau_{\mathrm{log}}} f = \Delta_y(f^m) + \beta \nabla_y \cdot (y f) = \nabla_y \cdot \left[ f \nabla_y \left( \frac{m}{m - 1} f^{m-1} + \frac{\beta}{2}|y|^2 \right) \right]$$

看清右端括号里的结构了吗？！重标度后的多孔介质方程，**分毫不差正是“多方内能 $\mathcal{U}_m(f)$ 加上二次谐振子外势 $\int \frac{\beta}{2}|y|^2 f(y)\,dy$”在 $(\mathcal{P}_2, W_2)$ 上的 Otto 梯度流**！向内聚拢的抛物面碗状引力势 $V_{\mathrm{harm}}(y) = \frac{\beta}{2}|y|^2$ 与向外膨胀的多方气体压强精确抗衡，其唯一稳态极小点 $F(y)$ 只需满足“在有气体的区域 $\{F > 0\}$ 内总化学势恒等于常数 $C_0 > 0$，在无气体处 $F = 0$”的流体静力学平衡条件（类似地球大气被重力束缚在有限高度内！）：

$$\frac{m}{m - 1} F(y)^{m-1} + \frac{\beta}{2}|y|^2 = C_0 \quad (\text{当 } F(y) > 0 \text{ 时})$$

移项开 $\frac{1}{m-1}$ 次方并换回原时空坐标 $(x, t)$，一行微分都不用算，直接吐出了苏联力学家 G. I. Barenblatt（1952）与英国物理学家 R. E. Pattle（1959）各自独立发现的非线性偏微分方程里程碑精确解！

**命题 27.2（多孔介质方程的 Barenblatt–Pattle 自相似紧支圆丘解与渐近吸引律）**
对任意维数 $n \ge 1$、多方指数 $m > 1$ 及总质量 $M > 0$，多孔介质方程 $\partial_t\rho = \Delta(\rho^m)$ 以点源 $M\delta_0$ 为初值的唯一非负分布弱解由如下显式紧支函数给出：

$$\rho_{\mathrm{Bar}}(x, t) = t^{-\alpha} \left( C_M - \frac{\beta(m - 1)}{2m}\,\frac{|x|^2}{t^{2\beta}} \right)_+^{\frac{1}{m - 1}}, \qquad (x, t) \in \mathbb{R}^n \times (0, \infty) \tag{27.36}$$

其中 $(z)_+ := \max(z, 0)$，$\alpha, \beta$ 由式（27.35）给出，正常数 $C_M > 0$ 由积分归一化 $\int_{\mathbb{R}^n} \big(C_M - \frac{\beta(m-1)}{2m}|y|^2\big)_+^{\frac{1}{m-1}}\,dy = M$ 唯一确定（显式满足 $C_M \propto M^{\frac{2(m-1)\beta}{1}}$）。该解揭示了退化抛物方程三大标志性几何现象：
1. **精确紧支集与有限传播前锋**：在任意时刻 $t > 0$，气体严格囚禁在半径为 $R(t) = \sqrt{\frac{2m C_M}{\beta(m-1)}}\, t^\beta$ 的闭球 $\overline{B(0, R(t))}$ 内部，球外恒为绝对真空 $\rho_{\mathrm{Bar}} \equiv 0$！
2. **自由边界折角奇点与达西运动律**：在气-固接触前锋 $|x| = R(t)$ 处，密度按幂律 $(R(t) - |x|)_+^{\frac{1}{m-1}}$ 触地。当 $m \ge 2$ 时，$\frac{1}{m-1} \le 1$，密度在自由边界处**甚至不是 $C^1$ 可微的**（如地下水 Boussinesq 渗流 $m = 2$ 时，$\rho_{\mathrm{Bar}}$ 是截断倒置抛物面，触地边缘存在显著的一阶斜率跳变折角！），故经典二阶解根本不存在！但若考察物理**达西压力变量** $P(x,t) := \frac{m}{m-1}\rho_{\mathrm{Bar}}(x,t)^{m-1} = t^{-(m-1)\alpha}\big(C_M - \frac{\beta(m-1)}{2m}|x|^2 t^{-2\beta}\big)_+$，它在气团内部永远是光滑二次抛物面，且直接求导可得前锋法向扩张速度严格服从第 21 章自由边界**达西界面推进律**：
   $$\dot{R}(t) = -\lim_{|x|\uparrow R(t)} \nabla P(x, t) \cdot \boldsymbol{\nu}$$
   其中 $\boldsymbol{\nu} = \frac{x}{|x|}$ 为支撑集球面单位外法向！
3. **万流归宗的大时间自相似吸引性（Otto 2001）**：由于二次囚禁势 $\frac{\beta}{2}|y|^2$ 在 $(\mathcal{P}_2, W_2)$ 上具有严格 $\beta$-测地强凸性，而多方内能 $\mathcal{U}_m$ 在 $m \ge 1 - \frac{1}{n}$ 时测地凸（见下节 `§27.4`），任意总质量同为 $M$、二阶矩有限的一般非负初值 $\rho_0$ 的解 $\rho(x,t)$，在重标度空间中以指数速率 $e^{-\beta \tau_{\mathrm{log}}} = t^{-\beta}$ 向 Barenblatt 圆丘靠拢！

---

### 27.3.5 计算实验室：零差分算子的 Sinkhorn 熵正则化与分位数 JKO 变分步进器

现在，让我们把 JKO 变分原理（27.31）转化为震撼人心的科学计算武器（对应本章计算交付物 `sec27_03_jko_wasserstein_gradient_flow.py`）。

在传统偏微分方程数值计算中，遇到像多孔介质方程 $\partial_t\rho = \Delta(\rho^m)$ 这样含移动折角自由边界与真空退化的强非线性方程，常规有限差分法极易在界面折角处产生非物理负密度振荡（一旦 $\rho < 0$，分数次幂 $\rho^m$ 立即报错崩溃！），或者因人工数值粘性把尖锐自由边界抹成模糊长尾。而基于 JKO 格式（27.31）的**保结构变分时间步进**开辟了一条截然不同的几何康庄大道：**不在空间网格上离散任何偏导数算子 $\partial_x, \Delta$，而是直接离散 Wasserstein 距离 $W_2^2$ 与物理能量泛函 $\mathcal{F}(\rho)$**！在现代计算最优传输中，有两条黄金实现路径：

1. **任意维网格上的 Cuturi（2013）熵正则化与 Sinkhorn 矩阵缩放算法**：在离散网格点 $\{x_i\}_{i=1}^N$ 上，经典 Kantorovich 线性规划 $\min_{\mathbf{P}\mathbf{1}=\mathbf{p},\ \mathbf{P}^\top\mathbf{1}=\mathbf{q}} \sum_{i,j} C_{ij} P_{ij}$（代价矩阵 $C_{ij} = |x_i - x_j|^2$）计算复杂度高达 $O(N^3\ln N)$。Marco Cuturi 引入小参数 $\varepsilon > 0$ 的**熵正则化（Entropic Regularization）**，在目标上添加离散相对熵 $\varepsilon \sum_{i,j} P_{ij}(\ln P_{ij} - 1)$。求拉格朗日极值立即发现最优耦合矩阵必具有双对角缩放结构 $\mathbf{P}_\varepsilon^* = \operatorname{diag}(\mathbf{u})\,\mathbf{K}\,\operatorname{diag}(\mathbf{v})$，其中正高斯核矩阵 $K_{ij} = \exp(-C_{ij}/\varepsilon)$（本质上恰为短时热核！这与第 32 章 §32.4 薛定谔桥完全同构），缩放向量 $(\mathbf{u}, \mathbf{v})$ 只需交替执行纯矩阵-向量乘法的 **Sinkhorn–Knopp 不动点迭代**：
   $$\mathbf{u}^{(\ell+1)} = \mathbf{p} \oslash \big(\mathbf{K}\mathbf{v}^{(\ell)}\big), \qquad \mathbf{v}^{(\ell+1)} = \mathbf{q} \oslash \big(\mathbf{K}^\top\mathbf{u}^{(\ell+1)}\big) \tag{27.37}$$
   在 GPU 上毫秒级即可算出光滑可微的近似传输距离及其关于边缘分布 $\mathbf{p}$ 的对偶梯度，从而直接驱动高维 JKO 步进（Peyré 2015）！

2. **一维空间中的零耗散精确分位数 JKO 步进器（Exact Quantile / Lagrangian JKO Scheme）**：在一维问题中，我们甚至连 $\varepsilon$ 正则化模糊误差都可以彻底消灭！回顾 `§27.1.3` 引理 27.1 的分位数等距同构公式（27.12）：用逆分布函数 $Q(s) = F_\rho^{-1}(s)\ (s \in [0,1])$ 参数化未知概率密度 $\rho$。由于 $F_\rho(Q(s)) = s$，求导得 $\rho(Q(s))\, Q'(s) = 1 \implies \rho(Q(s)) = \frac{1}{Q'(s)}$，且质量元变换为 $\rho(x)\,dx = ds$！将这组精确几何字典代入 JKO 变分问题（27.31）：
   - **惯性距离项彻底平坦化**：$\frac{1}{2\tau}W_2^2(\rho, \rho^k) = \frac{1}{2\tau}\int_0^1 |Q(s) - Q^k(s)|^2\,ds$；
   - **外势能化为分位数坐标求值**：$\int_{\mathbb{R}} V(x)\rho(x)\,dx = \int_0^1 V\big(Q(s)\big)\,ds$；
   - **Boltzmann 负熵与多孔介质内能化为凸导数势垒**：
     $$\mathcal{H}(\rho) = -\int_0^1 \ln\big(Q'(s)\big)\,ds, \qquad \mathcal{U}_m(\rho) = \frac{1}{m - 1}\int_0^1 \big(Q'(s)\big)^{-(m-1)}\,ds$$

把质量区间 $[0, 1]$ 等分为 $N$ 个含固定质量 $\Delta s = 1/N$ 的拉格朗日粒子仓，记仓界节点坐标为单调递增数组 $q_0 < q_1 < \dots < q_N$（每个仓内瞬时重构密度为 $\rho_{i+1/2} = \frac{\Delta s}{q_{i+1} - q_i} > 0$，仓中点位置 $x_{i+1/2} = \frac{1}{2}(q_i + q_{i+1})$）。请看下面的 Python 核心求解器代码：**全程序没有一行空间差分算子，仅用 50 行纯凸优化变分最小化，便同时精确攻克了双势阱 Fokker–Planck 隧穿平衡弛豫与多孔介质 $m=2, 3$ 从方波初值到 Barenblatt 有限边界圆丘的完美演化！**

```python
import numpy as np
from scipy.optimize import minimize

def jko_quantile_stepper(q_init, tau, n_steps, mode="fokker_planck", kappa=0.15, m=2.0):
    """
    一维精确分位数 JKO Wasserstein 梯度流变分步进器 (零空间差分算子!)
    输入: q_init (长度 N+1 的初始单调分位数仓界坐标), 时间步长 tau, 步数 n_steps
    """
    N = len(q_init) - 1
    ds = 1.0 / N
    q_curr = q_init.copy()
    history = [q_curr.copy()]

    for _ in range(n_steps):
        # 定义单步 JKO 目标泛函 J(q) = W_2^2(q, q_curr)/(2*tau) + F(q) 及其精确解析梯度
        def jko_objective_and_grad(q):
            dq = np.diff(q)                      # 各等质量仓宽度 dq_i = q_{i+1} - q_i
            if np.any(dq <= 1e-12):              # 凸对数/负幂天然排斥粒子交叉越界!
                return 1e20, np.zeros_like(q)
            x_mid = 0.5 * (q[:-1] + q[1:])       # 各质量仓中心物理位置
            x_mid_old = 0.5 * (q_curr[:-1] + q_curr[1:])

            # 1. Wasserstein 距离平方项 W_2^2 / (2 * tau)
            w2_term = (0.5 / tau) * np.sum((x_mid - x_mid_old)**2) * ds
            grad_q = np.zeros_like(q)
            g_mid = ((x_mid - x_mid_old) / tau) * ds
            grad_q[:-1] += 0.5 * g_mid
            grad_q[1:]  += 0.5 * g_mid

            # 2. 物理自由能 / 内能泛函项 F(q)
            if mode == "fokker_planck":          # 双阱势 V(x) = (x^2 - 1)^2 + 热熵
                V = (x_mid**2 - 1.0)**2
                dV = 4.0 * x_mid * (x_mid**2 - 1.0)
                f_energy = np.sum(V * ds - kappa * ds * np.log(dq / ds))
                grad_q[:-1] += 0.5 * dV * ds + kappa * ds / dq
                grad_q[1:]  += 0.5 * dV * ds - kappa * ds / dq
            elif mode == "pme":                  # 多孔介质内能 U_m = 1/(m-1) \int \rho^m dx
                rho_cell = ds / dq
                f_energy = (1.0 / (m - 1.0)) * np.sum((rho_cell**(m - 1.0)) * ds)
                g_dq = -(ds**m) * (dq**(-m))     # d/d(dq_i) [ ds^m / ((m-1) dq_i^{m-1}) ]
                grad_q[:-1] -= g_dq
                grad_q[1:]  += g_dq
            return w2_term + f_energy, grad_q

        res = minimize(jko_objective_and_grad, q_curr, jac=True, method="L-BFGS-B",
                       options={"gtol": 1e-9, "maxiter": 400})
        q_curr = res.x
        history.append(q_curr.copy())
    return history
```

细品这段短短几十行的算法逻辑，它天然具备三大令传统欧拉网格算法艳羡不已的**几何保结构美德**：
1. **机器精度绝对保正与质量守恒**：每个单元质量恒定锁死为 $\Delta s = 1/N$；当相邻节点 $q_{i+1} - q_i \downarrow 0$ 时，无论是熵项 $-\ln(q_{i+1}-q_i)$ 还是多孔介质压缩内能 $(q_{i+1}-q_i)^{-(m-1)}$ 都会冲向 $+\infty$ 形成一道**无穷高排斥势垒**，优化器绝无可能让粒子交叉产生负体积或负密度！
2. **无条件能量稳定**：无论步长 $\tau$ 取多大，极小化性质本身严格保证每一步自由能单调递减 $\mathcal{F}(\rho^{k+1}) \le \mathcal{F}(\rho^k)$，彻底摆脱显式抛物差分严苛的 $\Delta t \le \frac{\Delta x^2}{2 D_{\max}}$ CFL 步长枷锁！
3. **自适应追踪移动自由边界折角**：在 `mode="pme"` 模式下，所有节点全部集中分布在非零气体团内部，最左端节点 $q_0(t)$ 与最右端节点 $q_N(t)$ 直接就是多孔介质气团的精确左、右移动自由边界 $\pm R(t)$，无需在外部大片真空区浪费哪怕一个自由度！

![图 27.6：零差分算子 JKO 变分步进数值实验：双势阱 Fokker–Planck 隧穿弛豫与多孔介质 Barenblatt 有限边界圆丘演化](./img/fig_27_6.png)

*图 27.6：无需空间差分算子的纯 JKO 最优传输变分步进数值实验。（a–b）双阱势 $V(x)=(x^2-1)^2$ 中偏置初值通过自由能变分最小化翻越势垒弛豫至双峰 Gibbs 平衡态 $\rho_\infty \propto e^{-V/\kappa}$，分位数精确 JKO 与网格 Sinkhorn JKO 在克拉默斯指数衰减率上高度吻合；（c–d）仅将泛函替换为多方内能 $\frac{1}{m-1}\int \rho^m\,dx$，同一 JKO 优化器自动捕获多孔介质方程（$m=2, 3$）的移动自由边界折角、精确收敛至 Barenblatt–Pattle 自相似圆丘解（式 27.36），并验证亚布朗扩张标度律 $R(t) \propto t^{1/(m+1)}$。*

---

## 27.4 熵凸性重塑弯曲空间：McCann 位移凸性与 Lott–Villani–Sturm 综合 Ricci 曲率

### 27.4.1 物理现场与几何发问：在没有二阶导数的世界里，如何“测量”空间的曲率？

在本章的压轴乐章中，我们将见证最优传输理论回馈纯粹数学与几何分析的一座不朽丰碑——也是 Cédric Villani（2010 年菲尔兹奖）与 Alessio Figalli（2018 年菲尔兹奖）学术皇冠上最耀眼的宝石之一。

回顾第 25 章 §25.1–§25.4 对黎曼几何与 Ricci 流的探索：在一张光滑黎曼流形 $(M^n, g)$ 上，如果我们想知道空间弯曲与否、特别想检验其 **Ricci 曲率张量是否满足下界 $\operatorname{Ric}_g \ge K g$**（其中 $K \in \mathbb{R}$ 为常数），传统微分几何必须走过一条极其奢侈的求导流水线：首先要求度量分量 $g_{ij}(x)$ 至少二阶可微，求一次偏导拼出 Christoffel 联络系数 $\Gamma_{ij}^k$，再求第二次偏导加二次乘积构造黎曼曲率张量 $R_{ijk}^\ell$，最后缩并指标得到 $R_{ij}$。

然而，大自然与现代几何偏微分方程不断把我们推向**失去二阶光滑导数的奇异疆域**：
1. 当第 25 章 §25.3–§25.4 中一列满足 $\operatorname{Ric}_{g_j} \ge K g_j$ 的光滑流形发生局部爆破或塌缩，在 Gromov–Hausdorff 度量下收敛到一个带**圆锥顶点奇点（Cone Singularity）**的极限度量空间 $(X, d, \mathfrak{m})$ 时，圆锥尖点处连切空间都不是欧氏向量空间，二阶导数张量彻底灰飞烟灭！
2. 在固体物理晶格多面体表面、分形谢尔宾斯基垫片（Sierpiński Gasket）、乃至当代数据科学与通信工程中的离散加权图网络上，根本不存在光滑流形坐标卡。

一个震撼灵魂的几何问题随之诞生：**我们能否彻底抛弃联络 $\Gamma_{ij}^k$ 与二阶导数张量，仅仅使用“两点间距离 $d(x,y)$”与“区域体积测度 $\mathfrak{m}(E)$”这两样零阶基本原料，等价刻画出“Ricci 曲率 $\ge K$”的全部几何内涵？**

让我们跟随 Villani 做一个直抵本质的**球面赤道气体云搬运思想实验**！在维数同为 $2$ 的三类常曲率模型空间——正曲率圆球面 $S^2$（$K > 0$）、平坦欧氏平面 $\mathbb{R}^2$（$K = 0$）与负曲率双曲马鞍面 $\mathbb{H}^2$（$K < 0$）上，设时刻 $t=0$ 有一小团均匀气体云 $\mu_0$ 驻留在“北纬 $45^\circ$”某区域，时刻 $t=1$ 要以二次距离最小功将其最优搬运到对称的“南纬 $45^\circ$”区域 $\mu_1$（设起止体积相等 $\operatorname{Vol}(\operatorname{supp}\mu_0) = \operatorname{Vol}(\operatorname{supp}\mu_1) = V_0$）。每个气体微团自然沿着连接南北两端的测地线（球面上即经线大圆弧）匀速行进：

- **在平坦平面 $\mathbb{R}^2$（$K = 0$）上**：所有搬运轨迹是一束完全平行的直线段，气体云在半途 $t = 1/2$ 处的横截体积保持恒定 $\operatorname{Vol}_{1/2} = V_0$；
- **在正曲率球面 $S^2$（$K > 0$）上**：连接北半球与南半球的相邻经线，在跨越中间赤道（$t = 1/2$）时**向外鼓出张开到最大间距**，随后向南半球重新靠拢汇聚！这意味着，气体云在旅途正中央 $t = 1/2$ 处发生了实实在在的**空间体积膨胀**：$\operatorname{Vol}_{1/2} > V_0$！
- **在负曲率马鞍面 $\mathbb{H}^2$（$K < 0$）上**：连接固定端点的测地线束在中途向内收腰挤压，半途体积反而收缩变小：$\operatorname{Vol}_{1/2} < V_0$！

现在，请计算这团气体沿途的数学 Boltzmann 负熵 $\mathcal{H}(\mu_t) = \int_M \rho_t \ln\rho_t\,dV_g$！对于体积为 $\operatorname{Vol}_t$ 的均匀气团，密度 $\rho_t = \frac{1}{\operatorname{Vol}_t}$，故负熵恰等于**对数体积的负值**：

$$\mathcal{H}(\mu_t) = \int_{\operatorname{supp}\mu_t} \frac{1}{\operatorname{Vol}_t}\ln\left(\frac{1}{\operatorname{Vol}_t}\right)\,dV_g = -\ln\operatorname{Vol}_t$$

真相在电光石火间大白于天下：在正曲率球面（$K > 0$）上，因为半途气体云体积向上拱起膨胀（$\operatorname{Vol}_{1/2} > V_0$），取负对数后，熵值 $\mathcal{H}(\mu_{1/2}) = -\ln\operatorname{Vol}_{1/2} < -\ln V_0 = \frac{1}{2}\mathcal{H}(\mu_0) + \frac{1}{2}\mathcal{H}(\mu_1)$ **向下凹陷得比直线插值更深**！换言之：**底流形的正曲率汇聚效应，在无穷维概率空间 $(\mathcal{P}_2(M), W_2)$ 上一字不差地翻译为了 Boltzmann 负熵泛函沿测地线的严格下凸性（Geodesic Convexity）！**

![图 27.7：空间曲率的熵探针几何：正曲率球面、平坦欧氏空间与负曲率马鞍面上测地线束体积膨胀及熵曲线凸性对比](./img/fig_27_7.png)

*图 27.7：用最优传输气体云测量空间内蕴曲率的几何原理。（a1–a3）正曲率球面 $S^2$ 使连接南北半球的测地线束在赤道半途向外鼓胀、体积变大而密度变稀（$\operatorname{Vol}_{1/2} > V_0$）；平坦欧氏平面 $\mathbb{R}^2$ 体积恒定不变；负曲率双曲马鞍面 $\mathbb{H}^2$ 使连接固定端点的测地线束中途收腰浓缩（$\operatorname{Vol}_{1/2} < V_0$）。（b）反映在概率空间 $(\mathcal{P}_2(M), W_2)$ 上，正 Ricci 曲率精确等价于 Boltzmann 负熵 $\mathcal{H}(\mu_t)$ 沿测地线向下强凸凹陷。*

---

### 27.4.2 McCann 位移凸性、Bochner 恒等式与 Ricci 曲率下界等价定理的透明证明

让我们先把这一美妙的物理直觉升华为严格的微分几何定理。早在 1997 年，Robert McCann 在平坦欧氏空间 $\mathbb{R}^n$ 中研究自引力恒星气体云平衡态唯一性时发现：许多在传统线性插值 $(1-t)\rho_0 + t\rho_1$ 下高度非凸的能量泛函（如气体引力互作用能或包含平移对称性的泛函），一旦改沿着式（27.16）的 $W_2$ 位移测地线考察，瞬间展现出绝佳的凸性！

**定义 27.4（Wasserstein 空间上的 $K$-测地凸性 / 位移凸性，McCann 1997）**
设 $(X, d)$ 为完备测地度量空间，泛函 $\mathcal{F}: \mathcal{P}_2(X) \to (-\infty, +\infty]$。对于实参数 $K \in \mathbb{R}$，称 $\mathcal{F}$ 在 $(\mathcal{P}_2(X), W_2)$ 上是 **$K$-测地凸的（$K$-Geodesically Convex / Displacement Convex）**，若对任意两个有效域内的概率测度 $\mu_0, \mu_1 \in \operatorname{dom}(\mathcal{F})$，存在连接它们的常速最短 $W_2$ 测地线 $(\mu_t)_{t\in[0,1]}$，使得对一切 $t \in [0, 1]$ 恒成立：

$$\mathcal{F}(\mu_t) \le (1 - t)\mathcal{F}(\mu_0) + t\mathcal{F}(\mu_1) - \frac{K}{2}\,t(1 - t)\,W_2^2(\mu_0, \mu_1) \tag{27.38}$$

当 $K = 0$ 时简称为**位移凸（Displacement Convex）**。在平坦欧氏空间 $\mathbb{R}^n$ 上，设 $\mu_t = ((1-t)\operatorname{Id} + t\nabla\varphi)_\#\mu_0$，雅可比矩阵 $M_t(x) = (1-t)I + t D^2\varphi(x)$ 为对称正定矩阵。利用矩阵行列式的 $1/n$ 次幂凹不等式（Brunn–Minkowski 几何根基）：

$$\big(\det\big[(1 - t)I + t D^2\varphi(x)\big]\big)^{1/n} \ge (1 - t) + t\big(\det D^2\varphi(x)\big)^{1/n}$$

McCann 证明了欧氏空间泛函 $\mathcal{F}(\rho) = \int_{\mathbb{R}^n} U(\rho(x))\,dx + \int_{\mathbb{R}^n} V(x)\rho(x)\,dx + \frac{1}{2}\iint_{\mathbb{R}^n\times\mathbb{R}^n} W(x-y)\rho(x)\rho(y)\,dx\,dy$ 满足 $K$-位移凸性的黄金判据：
1. 若内能密度 $U(0) = 0$，且函数 $s \mapsto s^n U(s^{-n})$ 在 $(0, \infty)$ 上是**凸且单调非增**的，则内能 $\int U(\rho)\,dx$ 是 $0$-位移凸的！直接检验：**Boltzmann 负熵 $U(\rho) = \rho\ln\rho$**（此时 $s^n(s^{-n}\ln s^{-n}) = -n\ln s$ 严格凸递减！）与**多孔介质内能 $U(\rho) = \frac{1}{m-1}\rho^m$（只要 $m \ge 1 - \frac{1}{n}$）**全部满足 McCann 位移凸条件！
2. 若外势满足 $D^2 V(x) \ge K I$（$K \in \mathbb{R}$）且对称互作用势 $W$ 凸，则总泛函在 $(\mathcal{P}_2(\mathbb{R}^n), W_2)$ 上严格 **$K$-测地凸**！（例如 `§27.3.4` 中的二次谐振子势 $V_{\mathrm{harm}}(y) = \frac{\beta}{2}|y|^2$ 具有 $D^2 V_{\mathrm{harm}} = \beta I$，因此自动赋予多孔介质重标度泛函严格 $\beta$-测地强凸性！）

现在，让我们跨入弯曲的完备连通光滑 $n$ 维黎曼流形 $(M^n, g)$（配备黎曼体积测度 $d\operatorname{Vol}_g = \sqrt{|g|}\,dx$）。在弯曲流形上，推广 Brenier 定理 27.2 的 **McCann 流形最优传输定理（2001）** 指出：若 $\mu_0 = \rho_0\,d\operatorname{Vol}_g$，唯一最优传输映射由黎曼指数映射给出：$T(x) = \exp_x\big(\nabla_g \phi_0(x)\big)$，对应的光滑常速 $W_2$ 测地线 $(\rho_t, \phi_t)_{t\in[0,1]}$ 满足流形版无压欧拉—Hamilton–Jacobi 方程组（对比欧氏式 27.23）：

$$\begin{cases} \partial_t \rho_t + \operatorname{div}_g\big(\rho_t \nabla_g \phi_t\big) = 0, \\[4pt] \partial_t \phi_t + \dfrac{1}{2}|\nabla_g \phi_t|_g^2 = 0 \end{cases} \tag{27.39}$$

我们要计算相对于流形体积元的 Boltzmann 负熵 $\mathcal{H}(\mu_t) = \int_M \rho_t \ln\rho_t\,d\operatorname{Vol}_g$ 沿这条光滑测地线的二阶时间导数 $\frac{d^2}{dt^2}\mathcal{H}(\mu_t)$。请屏息凝视下面这段堪称 21 世纪几何分析最璀璨明珠的七行推导——

首先求一阶导数：利用连续性方程 $\partial_t\rho_t = -\operatorname{div}_g(\rho_t\nabla_g\phi_t)$ 及散度分部积分（设紧支光滑避免无穷远边界项）：

$$\frac{d}{dt}\mathcal{H}(\mu_t) = \int_M (\ln\rho_t + 1)\big(-\operatorname{div}_g(\rho_t\nabla_g\phi_t)\big)\,d\operatorname{Vol}_g = \int_M \frac{\nabla_g\rho_t}{\rho_t}\cdot(\rho_t\nabla_g\phi_t)\,d\operatorname{Vol}_g = -\int_M (\Delta_g\phi_t)\,\rho_t\,d\operatorname{Vol}_g \tag{27.40}$$

接着对式（27.40）再求一次时间导数！注意對任意光滑含时函数 $F(x,t)$，由 $\partial_t\rho_t + \operatorname{div}_g(\rho_t\nabla_g\phi_t) = 0$ 分部积分恒有随体输运求导公式 $\frac{d}{dt}\int_M F\,\rho_t\,d\operatorname{Vol}_g = \int_M \big(\partial_t F + \nabla_g F \cdot \nabla_g\phi_t\big)\rho_t\,d\operatorname{Vol}_g$。将其应用于 $F = -\Delta_g\phi_t$，并立即把式（27.39）第二式的 $\partial_t\phi_t = -\frac{1}{2}|\nabla_g\phi_t|_g^2$ 代入时间偏导项：

$$\begin{aligned}
\frac{d^2}{dt^2}\mathcal{H}(\mu_t) &= -\int_M \Big( \Delta_g(\partial_t\phi_t) + \nabla_g(\Delta_g\phi_t)\cdot\nabla_g\phi_t \Big)\rho_t\,d\operatorname{Vol}_g \\
&= \int_M \left( \frac{1}{2}\Delta_g |\nabla_g\phi_t|_g^2 - \nabla_g(\Delta_g\phi_t)\cdot\nabla_g\phi_t \right)\rho_t\,d\operatorname{Vol}_g
\end{aligned}$$

就在这一刻，黎曼几何的镇山法宝——**Bochner–Weitzenböck 恒等式**（描述弯曲空间上协变导数交换子如何催生 Ricci 曲率的普适公式！）轰然降临：对任意光滑标量场 $\phi \in C^\infty(M)$，恒有逐点恒等式

$$\frac{1}{2}\Delta_g |\nabla_g\phi|_g^2 - g\big(\nabla_g(\Delta_g\phi),\, \nabla_g\phi\big) = |\operatorname{Hess}_g\phi|_{\mathrm{HS}}^2 + \operatorname{Ric}_g(\nabla_g\phi, \nabla_g\phi) \tag{27.41}$$

（读者在欧氏空间 $\mathbb{R}^n$ 中一眼可核验符号：$\frac{1}{2}\Delta(|\nabla\phi|^2) - \nabla(\Delta\phi)\cdot\nabla\phi = \sum_{i,j}(\partial_{x_i x_j}^2\phi)^2 = |D^2\phi|_{\mathrm{HS}}^2 \ge 0$；而在弯曲流形上把三阶协变导数 $\nabla_i\nabla_j\nabla_i\phi$ 交换顺序为 $\nabla_i\nabla_i\nabla_j\phi$ 时，正好额外弹出正号曲率项 $+R_{jk}\nabla^j\phi\nabla^k\phi = +\operatorname{Ric}_g(\nabla_g\phi, \nabla_g\phi)$！）将式（27.41）代回积分，我们得到了惊天地泣鬼神的**熵测地二阶变分精确恒等式**：

$$\frac{d^2}{dt^2}\mathcal{H}(\mu_t) = \int_M \Big( |\operatorname{Hess}_g\phi_t|_{\mathrm{HS}}^2 + \operatorname{Ric}_g(\nabla_g\phi_t, \nabla_g\phi_t) \Big)\rho_t\,d\operatorname{Vol}_g \tag{27.42}$$

**定理 27.5（von Renesse–Sturm 2005 / Cordero-Erausquin–McCann–Schmuckenschläger 2001：Ricci 曲率下界的熵凸性等价定理）**
设 $(M^n, g)$ 为完备连通无边光滑黎曼流形，$K \in \mathbb{R}$ 为给定实常数。则以下两条命题**严格充要等价**：
1. **（经典二阶微分几何条件）** 流形的 Ricci 曲率张量在 $M$ 上处处满足下界 $\operatorname{Ric}_g \ge K g$，即对每一点 $x \in M$ 及任意切向量 $v \in T_x M$，有 $\operatorname{Ric}_g(v, v) \ge K |v|_g^2$；
2. **（零阶最优传输测度几何条件）** 相对体积负熵泛函 $\mathcal{H}(\mu) = \int_M \rho\ln\rho\,d\operatorname{Vol}_g$ 在 Wasserstein 空间 $(\mathcal{P}_2(M), W_2)$ 上是 **$K$-测地凸的**，即满足不等式（27.38）。

**【证明几何策略】**
从 $(1) \implies (2)$ 的方向由恒等式（27.42）顺流而下：因为平方范数 $|\operatorname{Hess}_g\phi_t|_{\mathrm{HS}}^2 \ge 0$ 恒非负，丢掉它后剩下的 $\int \operatorname{Ric}_g(\nabla_g\phi_t, \nabla_g\phi_t)\rho_t\,d\operatorname{Vol}_g \ge K \int |\nabla_g\phi_t|_g^2 \rho_t\,d\operatorname{Vol}_g = K W_2^2(\mu_0, \mu_1)$ 直接给出二阶导数下界 $K W_2^2$！（严格化只需借助流形割迹外的 Jacobi 场行列式凹性绕开非光滑点）。而逆方向 $(2) \implies (1)$ 更是神来之笔：要想从积分和式 $|\operatorname{Hess}_g\phi_0|_{\mathrm{HS}}^2 + \operatorname{Ric}_g(\nabla_g\phi_0, \nabla_g\phi_0) \ge K |\nabla_g\phi_0|_g^2$ 中单独剥离出 $\operatorname{Ric}_g \ge K g$，我们只需在任意目标点 $x_0 \in M$ 的黎曼法坐标系下构造一个“一阶梯度指定为 $v_0$、但**二阶 Hessian 在 $x_0$ 处精确等于零**”的局部纯平移测试势 $\phi_0$，把多余的正项 $|\operatorname{Hess}_g\phi_0(x_0)|_{\mathrm{HS}}^2$ 当场归零，Ricci 曲率便无处遁形！

**证明**：
**充分性 $(1) \implies (2)$**：对光滑无割迹穿过测地线 $(\mu_t)_{t\in[0,1]}$，假定 $\operatorname{Ric}_g \ge K g$。因 Hilbert–Schmidt 范数平方 $|\operatorname{Hess}_g\phi_t|_{\mathrm{HS}}^2 \ge \frac{1}{n}(\Delta_g\phi_t)^2 \ge 0$，由式（27.42）与常速测地动能恒等式 $\int_M |\nabla_g\phi_t|_g^2 \rho_t\,d\operatorname{Vol}_g \equiv W_2^2(\mu_0, \mu_1)$ 立得

$$\frac{d^2}{dt^2}\mathcal{H}(\mu_t) \ge K \int_M |\nabla_g\phi_t|_g^2 \rho_t\,d\operatorname{Vol}_g = K W_2^2(\mu_0, \mu_1)$$

对一维实函数 $h(t) := \mathcal{H}(\mu_t)$ 在 $[0,1]$ 上应用两端边值格林核积分恒等式 $h(t) = (1-t)h(0) + t h(1) - \int_0^1 G(t,s) h''(s)\,ds$（其中非负帐篷核 $G(t,s) = \min(t(1-s), s(1-t)) \ge 0$ 满足 $\int_0^1 G(t,s)\,ds = \frac{1}{2}t(1-t)$），立即得到式（27.38）！（对于穿越割迹的一般概率测度对，Cordero-Erausquin–McCann–Schmuckenschläger 利用最优映射在割迹外几乎处处可微及沿测地线的矩阵 Riccati 比较不等式严格消除了奇异集干扰。）

**必要性 $(2) \implies (1)$**：假设 $\mathcal{H}$ 满足 $K$-测地凸不等式（27.38）。任取一点 $x_0 \in M$ 与任意非零切向量 $v_0 \in T_{x_0}M$。在以 $x_0$ 为原点的黎曼法坐标系 $(y^1, \dots, y^n)$（满足 $g_{ij}(0) = \delta_{ij},\ \Gamma_{ij}^k(0) = 0$）中，选取紧支光滑势函数 $\phi_0 \in C_c^\infty(M)$，使其在小邻域 $B_\delta(x_0)$ 内精确等于线性函数 $\phi_0(y) = \sum_{i=1}^n v_0^i y^i$。由法坐标性质，在原点 $x_0$ 处有：

$$\nabla_g\phi_0(x_0) = v_0, \qquad \operatorname{Hess}_g\phi_0(x_0) = \big(\partial_{y^i y^j}^2\phi_0(0) - \Gamma_{ij}^k(0)\partial_{y^k}\phi_0(0)\big) = 0\ !$$

因为 $\phi_0$ 紧支光滑，存在充分小时间 $\varepsilon_0 > 0$，使得对一切 $t \in [-\varepsilon_0, \varepsilon_0]$，指数推前映射 $T_t(x) = \exp_x(t\nabla_g\phi_0(x))$ 是光滑微分同胚且 $t \mapsto \mu_t := (T_t)_\#\mu_0$ 是严格光滑 $W_2$ 测地线（其中取初始分布为集中在小球 $B_r(x_0)$ 上的均匀概率密度 $\rho_0 = \frac{1}{\operatorname{Vol}_g(B_r(x_0))}\mathbf{1}_{B_r(x_0)}$）。在此测地线上，$K$-测地凸性（27.38）除以 $t^2$ 令 $t \to 0$ 等价于二阶导数下界 $\left.\frac{d^2}{dt^2}\right|_{t=0}\mathcal{H}(\mu_t) \ge K \int_M |\nabla_g\phi_0|_g^2 \rho_0\,d\operatorname{Vol}_g$。代入精确二阶导数公式（27.42）得：

$$\fint_{B_r(x_0)} \Big( |\operatorname{Hess}_g\phi_0(x)|_{\mathrm{HS}}^2 + \operatorname{Ric}_g\big(\nabla_g\phi_0(x), \nabla_g\phi_0(x)\big) \Big)\,d\operatorname{Vol}_g(x) \ge K \fint_{B_r(x_0)} |\nabla_g\phi_0(x)|_g^2\,d\operatorname{Vol}_g(x)$$

令小球半径 $r \downarrow 0$，由连续性收缩到中心点 $x_0$，由于 $\operatorname{Hess}_g\phi_0(x_0) = 0$，第一项彻底消失，当场逼出 $\operatorname{Ric}_g(v_0, v_0) \ge K |v_0|_g^2$！$\blacksquare$

> **【几何透视：与第 25 章 Perelman 膨胀子权重流形及 Bakry–Émery 张量的恢宏共鸣】**
> 如果在光滑黎曼流形上不用纯黎曼体积 $d\operatorname{Vol}_g$，而是仿照第 25 章 §25.4 Perelman 引入膨胀子势函数 $\Psi \in C^\infty(M)$，配备**加权参考测度 $d\mathfrak{m} = e^{-\Psi(x)}\,d\operatorname{Vol}_g(x)$**，考察相对熵 $\mathcal{H}(\mu | \mathfrak{m}) := \int_M \rho\ln\rho\,d\mathfrak{m} = \int_M \rho\ln\left(\frac{d\mu}{d\operatorname{Vol}_g}\right)d\operatorname{Vol}_g + \int_M \Psi\,d\mu$！直接给式（27.42）加上外势项 $\int_M \Psi\,\rho_t\,d\operatorname{Vol}_g$ 的二阶测地导数 $\int_M \operatorname{Hess}_g\Psi(\nabla_g\phi_t, \nabla_g\phi_t)\rho_t\,d\operatorname{Vol}_g$，立即发现：**$\mathcal{H}(\cdot | e^{-\Psi}\operatorname{Vol}_g)$ 是 $K$-测地凸的，当且仅当 Bakry–Émery 广义 Ricci 曲率张量满足 $\operatorname{Ric}_g + \operatorname{Hess}_g\Psi \ge K g$**！
> 请立刻算一个最震撼的特例：在平坦欧氏空间 $(\mathbb{R}^n, \delta_{ij})$（$\operatorname{Ric}_g \equiv 0$）上赋予标准高斯测度 $d\gamma_n(x) = (2\pi)^{-n/2}e^{-|x|^2/2}\,dx$（即 $\Psi(x) = \frac{1}{2}|x|^2 + \frac{n}{2}\ln(2\pi)$）！此时 $\operatorname{Ric}_g + D^2\Psi = 0 + I = 1 \cdot I$——**无界的高维高斯概率空间 $(\mathbb{R}^n, |\cdot|, \gamma_n)$ 竟然拥有与维度 $n$ 完全无关的一致严格正综合 Ricci 曲率 $K = +1$**！这正是百维、百万维统计物理与第 32 章扩散大模型能够逃脱维数灾难、以与维数无关的速率指数收敛的几何总根源！

---

### 27.4.3 开创综合黎曼几何新纪元：Lott–Villani–Sturm $\operatorname{CD}(K,N)$ 空间与泛函不等式大一统

请回头再看一眼定理 27.5 中的式（27.38）：

$$\mathcal{H}(\mu_t | \mathfrak{m}) \le (1 - t)\mathcal{H}(\mu_0 | \mathfrak{m}) + t\mathcal{H}(\mu_1 | \mathfrak{m}) - \frac{K}{2}\,t(1 - t)\,W_2^2(\mu_0, \mu_1)$$

在这条不等式里，出现的所有数学对象只有三个：由底层距离 $d$ 通过式（27.5）定义的 $W_2$、由底层参考测度 $\mathfrak{m}$ 定义的积分熵 $\mathcal{H}(\mu | \mathfrak{m}) = \int_X \rho\ln\rho\,d\mathfrak{m}$（当 $\mu = \rho\mathfrak{m}$ 时），以及实数运算——**光滑结构、坐标卡、切丛、协变导数全部不再被需要！** 2006–2009 年，John Lott 与 Cédric Villani，以及 Karl-Theodor Sturm 独立迈出了跨越时代的惊人一步：**把定理 27.5 的结论反过来提升为一般非光滑度量测度空间上的公理定义！**

**定义 27.5（Lott–Villani–Sturm 综合曲率-维数条件 $\operatorname{CD}(K, \infty)$ 与 $\operatorname{CD}(K, N)$）**
设 $(X, d)$ 为完备可分度量空间，$\mathfrak{m}$ 为 $X$ 上局部有限的非负 Borel 测度。
1. 称度量测度三元组 $(X, d, \mathfrak{m})$ 满足**无维数上界的综合 Ricci 曲率下界条件 $\operatorname{CD}(K, \infty)$**（$K \in \mathbb{R}$），若相对熵泛函 $\mathcal{H}(\cdot | \mathfrak{m})$ 在 $(\mathcal{P}_2(X), W_2)$ 上满足 $K$-测地凸不等式（27.38）。
2. 若在式（27.42）中不盲目丢弃 $|\operatorname{Hess}_g\phi_t|_{\mathrm{HS}}^2$，而是保留有限维数迹下界 $|\operatorname{Hess}_g\phi_t|_{\mathrm{HS}}^2 \ge \frac{1}{N}(\Delta_g\phi_t)^2$（对参数 $N \in [1, \infty)$），通过扭曲 Rényi 熵泛函 $\mathcal{S}_N(\mu | \mathfrak{m}) := -\int_X \rho^{1 - 1/N}\,d\mathfrak{m}$ 融合曲率系数 $K$ 与维数系数 $N$ 的畸变权函数，即定义**综合曲率-维数空间 $\operatorname{CD}(K, N)$**。
3. 若进一步附加空间上的 Cheeger Dirichlet 能量泛函为二次型（即 Sobolev 空间 $W^{1,2}(X, d, \mathfrak{m})$ 为 Hilbert 空间，以剔除光滑切空间为非内积 Banach 范数的 Finsler 流形），则称为满足 Ambrosio–Gigli–Savaré（2014）**黎曼曲率-维数条件 $\operatorname{RCD}(K, N)$**！

这一综合定义瞬间引爆了三大现代几何与偏微分方程核聚变效应：

1. **测度 Gromov–Hausdorff 极限下的绝对稳定性**：这是一切经典微分几何梦寐以求的圣杯！如果一列光滑黎曼流形 $(M_j, d_{g_j}, \operatorname{Vol}_{g_j})$ 满足 $\operatorname{Ric}_{g_j} \ge K g_j$ 与 $\dim M_j \le N$，并按测度 Gromov–Hausdorff 拓扑收敛到一个布满圆锥奇点甚至分形褶皱的非光滑空间 $(X_\infty, d_\infty, \mathfrak{m}_\infty)$，由于 $W_2$ 测地线紧性与相对熵窄下半连续性在极限下坚如磐石，**奇异极限空间 $(X_\infty, d_\infty, \mathfrak{m}_\infty)$ 自动满足 $\operatorname{CD}(K, N)$（及 $\operatorname{RCD}(K, N)$）**！从而，光滑流形上的 **Bishop–Gromov 测地球体积增长比较定理**、正曲率下的 **Bonnet–Myers 紧致直径上界 $\operatorname{diam}(X) \le \pi\sqrt{\frac{N-1}{K}}$**、**Lichnerowicz 拉普拉斯第一特征值谱隙下界 $\lambda_1 \ge \frac{N K}{N-1}$** 以及热核对数 Harnack 不等式，无需任何光滑坐标便原封不动地在奇异极限空间上成立！
2. **热流作为度量梯度流的指数收缩性**：在 $\operatorname{RCD}(K, \infty)$ 空间上，由 JKO 变分格式生成的广义热流半群 $P_t^*\mu_0$ 满足 **演化变分不等式（Evolution Variational Inequality, EVI）**：
   $$\frac{1}{2}\frac{d}{dt} W_2^2(P_t^*\mu_0, \nu) + \frac{K}{2}W_2^2(P_t^*\mu_0, \nu) + \mathcal{H}(P_t^*\mu_0 | \mathfrak{m}) \le \mathcal{H}(\nu | \mathfrak{m}) \qquad (\forall \nu \in \mathcal{P}_2(X)) \tag{27.43}$$
   将两条热流轨道互相代入耦合相加，立得任意两团初始热量在弯曲空间热扩散下的 **Wasserstein 指数收缩/膨胀精确界** $W_2(P_t^*\mu_0, P_t^*\nu_0) \le e^{-Kt} W_2(\mu_0, \nu_0)$！
3. **三行代数一统泛函分析三大不等式（Otto–Villani 2000 定理）**：在传统分析教科书中，Gross 对数 Sobolev 不等式（控制熵耗散速率）与 Talagrand 传输不等式（控制高维概率测度集中现象）曾用极其晦涩繁复的鞅论或超压缩半群技巧分开证明。而在最优传输黎曼几何下，它们不过是“凸函数图像永远位于切线上方”这一初中几何常识的推论！

**命题 27.3（Otto–Villani 2000：正曲率空间上的 HWI、对数 Sobolev 与 Talagrand 三角大一统）**
设概率度量测度空间 $(X, d, \mathfrak{m})$（满足 $\mathfrak{m}(X) = 1$，例如带强凸势 $D^2\Psi \ge K I$ 的加权欧氏空间 $d\mathfrak{m} = e^{-\Psi}\,dx$ 或正曲率闭流形归一化体积）满足 $\operatorname{RCD}(K, \infty)$，其中严格正曲率常数 **$K > 0$**。记相对熵 $\mathcal{H}(\mu|\mathfrak{m}) = \int \rho\ln\rho\,d\mathfrak{m}$ 与相对 Fisher 信息 $\mathcal{I}(\mu|\mathfrak{m}) = \int |\nabla\ln\rho|^2\rho\,d\mathfrak{m}\ (\mu = \rho\mathfrak{m})$。则对任意光滑正概率密度 $\mu = \rho\mathfrak{m} \in \mathcal{P}_2(X)$，以下三条著名泛函不等式同时成立：

1. **（HWI 几何插值不等式）** 连接熵（$H$）、传输距离（$W$）与 Fisher 信息（$I$）的精确桥梁：
   $$\mathcal{H}(\mu | \mathfrak{m}) \le W_2(\mu, \mathfrak{m})\sqrt{\mathcal{I}(\mu | \mathfrak{m})} - \frac{K}{2} W_2^2(\mu, \mathfrak{m}) \tag{27.44}$$
2. **（Bakry–Émery / Gross 对数 Sobolev 不等式 LSI）** 熵被梯度模长平方控制（等价于 Fokker–Planck 流按指数 $e^{-2Kt}$ 收敛到平衡态！）：
   $$\mathcal{H}(\mu | \mathfrak{m}) \le \frac{1}{2K}\,\mathcal{I}(\mu | \mathfrak{m}) \tag{27.45}$$
3. **（Talagrand 二次传输集中不等式）** 最优传输距离被相对熵控制（蕴含高维高斯型亚指数测度集中！）：
   $$W_2(\mu, \mathfrak{m}) \le \sqrt{\frac{2}{K}\,\mathcal{H}(\mu | \mathfrak{m})} \tag{27.46}$$

**证明**：设 $(\mu_t)_{t\in[0,1]}$ 是起点为 $\mu_0 = \mu$、终点为平衡参考测度 $\mu_1 = \mathfrak{m}$ 的常速 $W_2$ 测地线，初速度势为 $\nabla\phi_0$（满足 $\int |\nabla\phi_0|^2\,d\mu = W_2^2(\mu, \mathfrak{m})$）。注意终点处密度恒为 $1$，故 $\mathcal{H}(\mathfrak{m} | \mathfrak{m}) = \int 1\ln 1\,d\mathfrak{m} = 0$！将 $\mu_1 = \mathfrak{m}$ 代入 $K$-测地凸不等式（27.38），移项除以 $t \in (0,1)$：

$$\mathcal{H}(\mu | \mathfrak{m}) \le -\frac{\mathcal{H}(\mu_t | \mathfrak{m}) - \mathcal{H}(\mu_0 | \mathfrak{m})}{t} - \frac{K}{2}(1 - t)W_2^2(\mu, \mathfrak{m})$$

令 $t \downarrow 0$，右端第一项正是负熵沿测地线的初始方向导数负值！在 Otto 黎曼内积下，由链式法则与 Cauchy–Schwarz 不等式：

$$-\left.\frac{d}{dt}\right|_{t=0}\mathcal{H}(\mu_t | \mathfrak{m}) = -\int_X \nabla(\ln\rho)\cdot\nabla\phi_0\,\rho\,d\mathfrak{m} \le \left(\int_X |\nabla\ln\rho|^2\rho\,d\mathfrak{m}\right)^{1/2}\left(\int_X |\nabla\phi_0|^2\rho\,d\mathfrak{m}\right)^{1/2} = \sqrt{\mathcal{I}(\mu|\mathfrak{m})}\, W_2(\mu, \mathfrak{m})$$

代入上式即证出 **HWI 不等式（27.44）**！接着，在式（27.44）右端关于标量 $w = W_2(\mu, \mathfrak{m})$ 使用基本配平方不等式 $w\sqrt{\mathcal{I}} - \frac{K}{2}w^2 = \frac{\mathcal{I}}{2K} - \frac{K}{2}\big(w - \frac{\sqrt{\mathcal{I}}}{K}\big)^2 \le \frac{\mathcal{I}}{2K}$，一行即得**对数 Sobolev 不等式（27.45）**！（沿着 Fokker–Planck 梯度流 $\mu_s$，因耗散律（27.26）给出 $\frac{d}{ds}\mathcal{H}(\mu_s|\mathfrak{m}) = -\mathcal{I}(\mu_s|\mathfrak{m}) \le -2K\mathcal{H}(\mu_s|\mathfrak{m})$，Gronwall 引理立刻导出指数热化速率 $\mathcal{H}(\mu_s|\mathfrak{m}) \le e^{-2Ks}\mathcal{H}(\mu_0|\mathfrak{m})$；再用 Otto–Villani 沿该梯度流轨道对速度模长积分 $\frac{d}{ds}W_2(\mu_0, \mu_s) \le \sqrt{\mathcal{I}(\mu_s|\mathfrak{m})} = \frac{-\dot{\mathcal{H}}}{\sqrt{\mathcal{I}}} \le \sqrt{\frac{1}{2K}}\frac{-\dot{\mathcal{H}}}{\sqrt{\mathcal{H}}} = -\sqrt{\frac{2}{K}}\frac{d}{ds}\sqrt{\mathcal{H}(\mu_s|\mathfrak{m})}$ 从 $s=0$ 积分到 $s=\infty$，一行即证出 **Talagrand 不等式（27.46）**！）$\blacksquare$

![图 27.8：从光滑黎曼流形到奇异圆锥极限的 CD(K,N) 稳定性与 HWI–对数 Sobolev–Talagrand 三角大一统图谱](./img/fig_27_8.png)

*图 27.8：Lott–Villani–Sturm 综合曲率理论的奇点极限稳定性与正曲率泛函不等式三角图谱。（a）光滑正曲率曲面序列 $z_\varepsilon = \alpha\sqrt{r^2+\varepsilon^2}$ 在 $\varepsilon \downarrow 0$ 时曲率向顶点爆破坍缩为不可微欧氏圆锥 $X_\infty$，经典 Ricci 张量失效而零阶 $W_2$ 熵凸性稳定遗传；（b）利用强凸熵曲线在起点与平衡态终点的二次泰勒支撑抛物线，可从纯几何视角一站式推导出 HWI 插值（式 27.44）、对数 Sobolev（式 27.45）与 Talagrand 集中不等式（式 27.46）。*

---

## 本章小结：物理—几何—分析对照表

本章完成了偏微分方程认知视角的一次历史性跃迁：不再把演化的密度场视为平坦函数空间中的孤立向量，而是将其置于由二次最优搬运功构筑的无穷维黎曼流形 $(\mathcal{P}_2(\Omega), W_2)$ 上，从而将线性扩散、非线性渗流与黎曼空间的曲率理论熔铸为一座浑然天成的几何丰碑。

| 核心课题与控制方程 | 物理原型与力学机制 | 概率黎曼几何结构（Otto 微积分） | 核心分析定理与关键技术 |
| :--- | :--- | :--- | :--- |
| **静态最优传输与 Monge–Ampère 方程**<br>$\rho_1(\nabla\varphi)\det(D^2\varphi) = \rho_0$ | 蒙日土方调配最小机械功、自由曲面光学光强重塑、连续介质无旋重排 | 二次代价推前映射 $T = \nabla\varphi$（凸势梯度循环单调性）、向量场极分解 $\mathbf{u} = \nabla\varphi \circ \mathbf{s}$ | **Kantorovich 对偶定理 27.1**（双共轭凸化）与 **Brenier 定理 27.2**（Rademacher 定理锁死单值映射） |
| **动力学传输与无压势流测地线**<br>$\partial_t\rho + \nabla\cdot(\rho\nabla\phi) = 0$<br>$\partial_t\phi + \frac{1}{2}|\nabla\phi|^2 = 0$ | 可压缩无粘尘埃粒子匀速直线惯性滑行、高斯椭球波包平滑平移变形 | **McCann 位移插值** $((1-t)\operatorname{Id}+t\nabla\varphi)_\#\rho_0$；切空间 $\{\nabla\phi\}$ 与加权内积 $\int \nabla\phi_1\cdot\nabla\phi_2\,\rho\,dx$ | **Benamou–Brenier 定理 27.3**（动量换元 $\frac{|\mathbf{m}|^2}{\rho}$ 联合凸化 + Hopf–Lax 亚解配平方对偶） |
| **线性热方程与 Fokker–Planck 方程**<br>$\partial_t\rho = \nabla\cdot(\rho\nabla V) + \kappa\Delta\rho$ | 过阻尼布朗粒子热扩散、双势阱克拉默斯热激活隧穿弛豫至 Gibbs 平衡态 | **亥姆霍兹自由能** $\int (V\rho + \kappa\rho\ln\rho)\,dx$ 在 $(\mathcal{P}_2, W_2)$ 上的最速下降梯度流；耗散率即 Fisher 信息 | **JKO 变分步进定理 27.4**（无导数近端投影 + 微分同胚流内变分雅可比展开生出 $-\kappa\Delta\zeta$） |
| **非线性退化多孔介质方程（PME）**<br>$\partial_t\rho = \Delta(\rho^m)\ (m > 1)$ | 地下干燥砂岩高压天然气渗流、Boussinesq 浅水地下水位扩张 | **理想多方气体内能** $\frac{1}{m-1}\int \rho^m\,dx$ 在同一 $(\mathcal{P}_2, W_2)$ 度量下的 Otto 梯度流 | **Barenblatt 圆丘解（命题 27.2）**（亚布朗标度 $R(t)\sim t^{\frac{1}{n(m-1)+2}}$、有限传播速度与达西界面折角） |
| **弯曲流形熵凸性与综合曲率**<br>$\frac{d^2}{dt^2}\mathcal{H}(\mu_t) \ge K W_2^2(\mu_0, \mu_1)$ | 正曲率球面测地线束赤道散开膨胀降密、高维高斯热浴快速混合集中 | 相对熵沿 $W_2$ 测地线的二阶变分等价刻画 $\operatorname{Ric}_g + \operatorname{Hess}_g\Psi \ge K g$；非光滑 $\operatorname{CD}(K,N)$ 空间 | **Bochner 恒等式（式 27.41）**、**von Renesse–Sturm 定理 27.5** 与 **Otto–Villani HWI/LSI 定理（命题 27.3）** |

**通往下游章节的桥梁**：本章锻造的工具将在后续两章大放异彩——在第 28 章（动理学偏微分方程）中，Boltzmann 负熵 $\iint f\ln f\,dv\,dx$ 从纯位置空间升入位置-速度相空间成为宏观不可逆时间箭头的统帅；而在第 32 章（生成式人工智能背后的 PDE）中，读者将亲眼看到当今最前沿的扩散大模型（Score-Based Diffusion）正是将正向 Fokker–Planck 方程利用对数密度分数场 $\nabla\ln\rho_t$ 改写为连续性概率流 ODE 逆转求解，而席卷图像与视频生成界的**流匹配（Flow Matching）与矫正流（Rectified Flow）**，其核心数学机制正是在高维数据空间中逼近本章 `§27.2` 的 **Benamou–Brenier 最优传输直线测地线**！

---

## 精选分层习题

### 【第一梯度：物理建模与解析求解】

**习题 27.1（一维非均匀搬运映射与平移-缩放分布族的精确 $W_2$ 测地线）**
1. 设一维源密度为半正弦拱形 $\rho_0(x) = \frac{\pi}{2}\sin(\pi x)\mathbf{1}_{[0,1]}(x)$，目标密度为双侧斜坡 $\rho_1(y) = 2|y|\mathbf{1}_{[-1,1]}(y)$。利用引理 27.1 的累积分布与分位数公式，显式求出从 $\rho_0$ 到 $\rho_1$ 的唯一 Brenier 最优传输映射 $T(x)$ 及其对应的凸势函数 $\varphi(x)$，并验证 $T$ 在原点目标真空点 $y=0$ 对应的源点处二阶导数发生何种奇性。
2. 设基准概率密度 $\bar{\rho} \in \mathcal{P}_2(\mathbb{R})$ 满足零均值 $\int_{\mathbb{R}} z\bar{\rho}(z)\,dz = 0$ 与方差 $\sigma_0^2 = \int_{\mathbb{R}} z^2\bar{\rho}(z)\,dz > 0$。考察位置-尺度变换族 $\rho_{m, \sigma}(x) := \frac{1}{\sigma}\bar{\rho}\big(\frac{x - m}{\sigma}\big)$（$m \in \mathbb{R},\ \sigma > 0$）。证明对任意两组参数 $(m_0, \sigma_0^*)$ 与 $(m_1, \sigma_1^*)$，有闭式距离公式 $W_2^2(\rho_{m_0, \sigma_0^*}, \rho_{m_1, \sigma_1^*}) = (m_0 - m_1)^2 + (\sigma_0^* - \sigma_1^*)^2 \sigma_0^2$，且它们之间的 McCann 位移插值测地线严格停留在该位置-尺度族内部！

> **【思路提示】**：第 (1) 问先算 $F_{\rho_0}(x) = \frac{1}{2}(1 - \cos(\pi x))$（$x \in [0,1]$），对 $y \in [-1,0]$ 有 $F_{\rho_1}(y) = \frac{1}{2}(1 - y^2)$，对 $y \in [0,1]$ 有 $F_{\rho_1}(y) = \frac{1}{2}(1 + y^2)$；分 $x \le 1/2$ 与 $x > 1/2$ 令 $F_{\rho_1}(T(x)) = F_{\rho_0}(x)$ 解出分片三角函数映射（注意 $x=1/2$ 附近 $T'(x)$ 发散以跨越目标零密度点 $y=0$！）。第 (2) 问猜测仿射线性递增映射 $T(x) = m_1 + \frac{\sigma_1^*}{\sigma_0^*}(x - m_0) = \nabla\varphi(x)$，因斜率 $\frac{\sigma_1^*}{\sigma_0^*} > 0$ 故 $\varphi$ 严格凸，由定理 27.2 唯一性一步锁定最优映射并展开二阶矩积分。

**习题 27.2（一维与三维多孔介质 Barenblatt 常数精确定值与自由边界等待时间初探）**
考察多孔介质方程 $\partial_t \rho = \Delta(\rho^m)$ 在地下水渗流情形 $m = 2$（Boussinesq 方程 $\partial_t\rho = \Delta(\rho^2)$）下的 Barenblatt 自相似点源解（式 27.36），设总水量归一化为 $M = 1$。
1. 分别对空间维数 $n = 1$ 与 $n = 3$ 算出精确亚扩散指数 $(\alpha, \beta)$、归一化常数 $C_1$ 的闭式数值以及自由边界半径 $R(t)$ 的显式时间函数。
2. 验证在自由边界 $|x| = R(t)$ 内侧，达西压力 $P(x,t) = 2\rho_{\mathrm{Bar}}(x,t)$ 满足精确运动学边界条件 $\dot{R}(t) = -\partial_r P(R(t)^-, t)$。进而思考：若紧支初值在边界处极其平坦，例如一维 $\rho_0(x) = (1 - x^2)_+^2$（在 $x = \pm 1$ 处 $\partial_x (\rho_0) = 0$），在 $t = 0^+$ 瞬间自由边界会立即向外移动还是原地停滞（**等待时间现象 Waiting-Time Phenomenon**）？

> **【思路提示】**：第 (1) 问代入式（27.35）：当 $n=1, m=2$ 时 $\beta = \alpha = \frac{1}{3}$，积分 $\int_{-y_*}^{y_*} \big(C_1 - \frac{1}{12}y^2\big)\,dy = 1$（其中 $y_* = \sqrt{12 C_1}$）即 $\frac{4}{3}C_1\sqrt{12 C_1} = 1$ 解出 $C_1 = \big(\frac{3}{8\sqrt{3}}\big)^{2/3}$；当 $n=3, m=2$ 时 $\beta = \frac{1}{5}, \alpha = \frac{3}{5}$，用球极坐标 $4\pi \int_0^{y_*} \big(C_1 - \frac{1}{20}r^2\big)r^2\,dr = 1$ 解出 $C_1$。第 (2) 问直接由达西界面推进速度 $v_{\boldsymbol{\nu}} = -\nabla P \cdot \boldsymbol{\nu} = -2\partial_x\rho_0(\pm 1) = 0$ 洞察出：因为初始边缘斜率为零，内部流体必须先向边缘堆积把边界斜率推陡到有限折角后，前锋才会启动向外扩张（等待正时间 $t_* > 0$）！

---

### 【第二梯度：几何结构与先验估计证明】

**习题 27.3（不同几何标尺下的同一自由能：对比 $L^2$、$\dot{H}^{-1}$ 与 $W_2$ 三种梯度流）**
设 $\Omega \subset \mathbb{R}^n$ 为光滑有界区域，给定光滑自由能泛函 $\mathcal{E}(u) = \int_\Omega \big(\frac{\varepsilon^2}{2}|\nabla u|^2 + W(u)\big)\,dx$（其中 $W(u) = \frac{1}{4}(u^2-1)^2$ 为双阱势）。
1. 推导并对比 $\mathcal{E}(u)$ 在以下三种黎曼内积下的负梯度流偏微分方程（均配自然零通量边界条件）：（a）平坦 $L^2(\Omega)$ 度量；（b）冻结常数迁移率的齐次负阶对偶 $\dot{H}^{-1}(\Omega)$ 度量；（c）针对非负概率密度 $u = \rho > 0$ 的 Wasserstein $W_2$ 度量（Otto 度量）。
2. 当在 $W_2$ 度量下选取量子 Bohm 势（Fisher 信息泛函）$\mathcal{F}_{\mathrm{DL}}(\rho) = \frac{1}{2}\int_{\mathbb{R}^n} \frac{|\nabla\rho|^2}{\rho}\,dx = 2\int_{\mathbb{R}^n} |\nabla\sqrt{\rho}|^2\,dx$ 时，证明其 Otto 梯度流给出半导体量子漂移扩散中的四阶非线性退化 **Derrida–Lebowitz–Speer–Spohn（DLSS）薄膜方程**：
   $$\partial_t \rho = -\frac{1}{2}\nabla\cdot\left( \rho \nabla\left(\frac{\Delta\sqrt{\rho}}{\sqrt{\rho}}\right) \right)$$

> **【思路提示】**：第 (1) 问先算出 $L^2$ 一阶变分化学势 $\mu_{\mathrm{chem}} = \frac{\delta\mathcal{E}}{\delta u} = -\varepsilon^2\Delta u + W'(u)$，则 $L^2$ 流为二阶 Allen–Cahn $\partial_t u = -\mu_{\mathrm{chem}}$，$\dot{H}^{-1}$ 流为四阶 Cahn–Hilliard $\partial_t u = \Delta\mu_{\mathrm{chem}}$，而 $W_2$ 流为退化四阶薄膜相分离方程 $\partial_t\rho = \nabla\cdot(\rho\nabla\mu_{\mathrm{chem}})$（迁移率 $\rho$ 阻止浓度越过零线！）。第 (2) 问令 $w = \sqrt{\rho}$，对 $\rho + \varepsilon\eta$ 展开 $\sqrt{\rho+\varepsilon\eta} = \sqrt{\rho} + \frac{\varepsilon\eta}{2\sqrt{\rho}}$，分部积分求得 $\frac{\delta\mathcal{F}_{\mathrm{DL}}}{\delta\rho} = -\frac{\Delta\sqrt{\rho}}{\sqrt{\rho}}$，代入 Otto 主方程（27.25）即证。

**习题 27.4（一阶矩平移与二阶矩转动惯量沿 Wasserstein 梯度流的演化与趋化坍缩阈值）**
考察二维平面 $\mathbb{R}^2$ 上生物阿米巴黏菌聚集的抛物-椭圆 **Patlak–Keller–Segel 方程**：
$$\partial_t \rho = \Delta \rho - \chi \nabla\cdot(\rho \nabla c), \qquad -\Delta c = \rho \quad \text{in }\mathbb{R}^2$$
其中总菌群质量记为 $M = \int_{\mathbb{R}^2}\rho(x,t)\,dx > 0$（注意二维泊松基本解为 $c(x) = -\frac{1}{2\pi}\int_{\mathbb{R}^2}\ln|x-y|\rho(y)\,dy$），$\chi > 0$ 为趋化敏感系数。
1. 验证该方程正是对数吸引自由能 $\mathcal{F}_{\mathrm{KS}}(\rho) = \int_{\mathbb{R}^2} \rho\ln\rho\,dx + \frac{\chi}{4\pi}\iint_{\mathbb{R}^2\times\mathbb{R}^2} \ln|x-y|\,\rho(x)\rho(y)\,dx\,dy$ 在 $(\mathcal{P}_2(\mathbb{R}^2), W_2)$ 上的 Otto 梯度流！
2. 考察到原点距离平方泛函（转动惯量）$\mathcal{M}_2(\rho) := \frac{1}{2}\int_{\mathbb{R}^2} |x|^2\rho(x)\,dx = \frac{1}{2}W_2^2(\rho, M\delta_0)$（归一化 $M$ 后）。计算 $\frac{d}{dt}\mathcal{M}_2(\rho_t)$（利用对称双变量交换技巧 $\iint (x - y)\cdot\frac{x - y}{|x - y|^2}\rho(x)\rho(y)\,dx\,dy = M^2$！），证明石破天惊的**二维临界质量恒等式**：
   $$\frac{d}{dt}\int_{\mathbb{R}^2} |x|^2\rho(x,t)\,dx = 4M\left(1 - \frac{\chi M}{8\pi}\right)$$
   由此仿照第 17 章 §17.3 的 Virial 坍缩论证，直接推出：一旦总质量超过**临界阈值 $M > \frac{8\pi}{\chi}$**，任何二阶矩有限的非负光滑解必然在**有限时间 $T_* \le \frac{\int |x|^2\rho_0\,dx}{4M(\chi M/(8\pi) - 1)}$ 内发生中心爆破坍缩（Chemotactic Blow-up）**！

> **【思路提示】**：第 (1) 问计算互作用项一阶变分 $\frac{\delta\mathcal{W}}{\delta\rho}(x) = \frac{\chi}{2\pi}\int \ln|x-y|\rho(y)\,dy = -\chi c(x)$，代入式（27.25）即得原方程。第 (2) 问对 $|x|^2$ 分部积分：扩散项给出 $\int |x|^2\Delta\rho = 4\int \rho = 4M$；趋化吸引项给出 $2\chi\int x\cdot\nabla c\,\rho = -\frac{\chi}{\pi}\iint \frac{x\cdot(x-y)}{|x-y|^2}\rho(x)\rho(y)\,dx\,dy$，将积分变量 $(x,y)$ 对调后取半和，$\frac{x\cdot(x-y) + y\cdot(y-x)}{|x-y|^2} = \frac{|x-y|^2}{|x-y|^2} \equiv 1$，积分瞬间坍缩为 $-\frac{\chi}{2\pi}M^2$！非负二阶矩以负常斜率直线下跌撞穿零线，迫使光滑性在此前消亡！

**习题 27.5（O'Neill 视角下的 $(\mathcal{P}_2(\mathbb{R}^n), W_2)$ 正截面曲率显式计算）**
在一维空间 $n = 1$ 中，引理 27.1 表明 $(\mathcal{P}_2(\mathbb{R}), W_2)$ 等距嵌入平坦 Hilbert 空间 $L^2(0,1)$，故一维 Wasserstein 流形是**零曲率平坦流形**！但在维数 $n \ge 2$ 时，旋转自由度激活了严格正曲率：在二维平面 $\mathbb{R}^2$ 上，考虑标准高斯点 $\rho_0(x) = \frac{1}{2\pi}e^{-|x|^2/2}$ 处的两个切速度势 $\phi_1(x) = x_1 x_2$（双曲鞍面剪切拉伸）与 $\phi_2(x) = \frac{1}{2}(x_1^2 - x_2^2)$（$45^\circ$ 正交方向剪切拉伸）。验证对应的速度场 $\mathbf{v}_i = \nabla\phi_i$ 在欧氏意义下的向量场李括号 $[\mathbf{v}_1, \mathbf{v}_2] = (\mathbf{v}_1\cdot\nabla)\mathbf{v}_2 - (\mathbf{v}_2\cdot\nabla)\mathbf{v}_1$ 非零且恰好是一个非平凡刚体旋转无散涡旋场，由此利用 Otto（2001）黎曼淹没 O'Neill 公式证明该二维切平面张成的截面曲率严格大于零！

> **【思路提示】**：直接求导 $\mathbf{v}_1 = (x_2, x_1)^\top,\ \mathbf{v}_2 = (x_1, -x_2)^\top$，算出李括号 $[\mathbf{v}_1, \mathbf{v}_2](x) = (-2x_2, 2x_1)^\top$，而 $\nabla\cdot(\rho_0 (-2x_2, 2x_1)^\top) = 0$（因为旋转场切于圆对称高斯等高线！），说明 $[\mathbf{v}_1, \mathbf{v}_2]$ 完全落在黎曼淹没的**垂直核空间 $\mathcal{K}_{\rho_0}$** 内！根据 O'Neill 公式，底流形未归一化截面曲率等于 $\frac{3}{4}\big\|\operatorname{Proj}_{\mathcal{K}_{\rho_0}}[\mathbf{v}_1, \mathbf{v}_2]\big\|_{L^2(\rho_0)}^2 = \frac{3}{4}\int_{\mathbb{R}^2} 4|x|^2\rho_0(x)\,dx = 6 > 0$！这从根源上解释了为什么高维高斯协方差矩阵的 Bures–Wasserstein 空间（命题 27.1）是一个严格弯曲的正曲率流形。

---

### 【第三梯度：数值算法思想与计算探索】

**习题 27.6（高维熵正则化 Sinkhorn 对偶与 Schrödinger 桥重缩放稳定性技巧）**
在离散点云 $\{x_i\}_{i=1}^N, \{y_j\}_{j=1}^M \subset \mathbb{R}^n$ 上求解熵正则化最优传输：
$$\min_{\mathbf{P}\in\mathbb{R}_+^{N\times M}:\ \mathbf{P}\mathbf{1}=\mathbf{p},\ \mathbf{P}^\top\mathbf{1}=\mathbf{q}} \sum_{i=1}^N \sum_{j=1}^M C_{ij} P_{ij} + \varepsilon \sum_{i=1}^N \sum_{j=1}^M P_{ij}(\ln P_{ij} - 1)$$
1. 引入边缘约束的 Lagrange 乘子向量 $\mathbf{f} \in \mathbb{R}^N,\ \mathbf{g} \in \mathbb{R}^M$，对每个元素 $P_{ij}$ 求无约束一阶极值导数，严格推导出 $\mathbf{P}^* = \operatorname{diag}(e^{\mathbf{f}/\varepsilon})\,\mathbf{K}\,\operatorname{diag}(e^{\mathbf{g}/\varepsilon})$（其中 $K_{ij} = e^{-C_{ij}/\varepsilon}$）及 Sinkhorn 交替缩放公式（27.37），并证明无约束光滑凹对偶泛函为 $\max_{\mathbf{f},\mathbf{g}} \big\{ \mathbf{f}^\top\mathbf{p} + \mathbf{g}^\top\mathbf{q} - \varepsilon \sum_{i,j} e^{(f_i + g_j - C_{ij})/\varepsilon} \big\}$。
2. 当正则化温度极小（如 $\varepsilon = 10^{-4}$）以追求高精度尖锐传输映射时，直接计算矩阵 $K_{ij} = \exp(-C_{ij}/\varepsilon)$ 会因指数下溢（Underflow）全变成机器浮点数 `0.0` 导致除零崩溃！请利用 `Log-Sum-Exp` 恒等式设计**对数域稳定 Sinkhorn 算法（Log-Domain Stabilized Sinkhorn）**的迭代更新公式。

> **【思路提示】**：第 (1) 问对 $L(\mathbf{P},\mathbf{f},\mathbf{g}) = \sum_{i,j}[C_{ij}P_{ij} + \varepsilon P_{ij}(\ln P_{ij}-1)] - \mathbf{f}^\top(\mathbf{P}\mathbf{1}-\mathbf{p}) - \mathbf{g}^\top(\mathbf{P}^\top\mathbf{1}-\mathbf{q})$ 求 $\frac{\partial L}{\partial P_{ij}} = C_{ij} + \varepsilon\ln P_{ij} - f_i - g_j = 0 \implies P_{ij} = e^{f_i/\varepsilon} e^{-C_{ij}/\varepsilon} e^{g_j/\varepsilon}$，代回边缘等式即得式（27.37）。第 (2) 问不再存储乘性向量 $(\mathbf{u}, \mathbf{v})$，而是直接迭代对偶对数势 $(\mathbf{f}, \mathbf{g})$：行约束 $\sum_j \exp\big(\frac{f_i + g_j - C_{ij}}{\varepsilon}\big) = p_i$ 两边取对数化为 $f_i^{(\ell+1)} = \varepsilon\ln p_i - \varepsilon \operatorname{LSE}_j\big(\frac{g_j^{(\ell)} - C_{ij}}{\varepsilon}\big)$，其中稳定算子 $\operatorname{LSE}(\mathbf{z}) := z_{\max} + \ln\sum_j \exp(z_j - z_{\max})$ 永远确保指数参数 $\le 0$，在任意小 $\varepsilon$ 下彻底杜绝数值上下溢！

**习题 27.7（动手实验：用分位数 JKO 步进器复现多孔介质“双圆丘合并”与等待时间现象）**
基于 `§27.3.5` 给出的 `jko_quantile_stepper` 代码框架，编写实验脚本探索多孔介质方程 $\partial_t\rho = \partial_x^2(\rho^3)$（$m = 3$）的两个经典非线性奇观：
1. **（双气团碰撞合并与渐近对称化）** 取初始分布为左右相隔一段真空区的两座不等高紧支抛物圆丘 $\rho_0(x) = c_1\big(0.25 - (x + 0.8)^2\big)_+ + c_2\big(0.16 - (x - 0.7)^2\big)_+$（归一化总质量为 $1$，注意在两团之间的真空段分位数 $Q_0(s)$ 具有跳跃间断！）。运行 JKO 步进观察左右自由边界如何各自向外爬行、中间真空跳变何时闭合碰撞合并，并绘制长时演化与同质量中心点处单峰 Barenblatt 解析解（式 27.36，质心对齐 $\bar{x}_0 = \int x\rho_0\,dx$）的 $W_2$ 误差衰减双对数图，实测收敛幂律斜率是否吻合理论值 $t^{-\beta}\ (\beta = \frac{1}{4})$。
2. **（边界平坦初值的等待时间实测）** 对紧支初值 $\rho_0^\theta(x) = Z_\theta^{-1}(1 - x^2)_+^\theta$ 分别取 $\theta = \frac{1}{2}$（恰好为 $m=3$ 的 Barenblatt 边界幂次 $\frac{1}{m-1}$）与超平坦幂次 $\theta = 2.0$。追踪最右端自由边界分位数节点 $q_N(t)$ 随小时间 $t \in [0, 0.15]$ 的轨迹，验证 $\theta = \frac{1}{2}$ 在 $t=0$ 立即以有限正速度向外扩张，而 $\theta = 2.0$ 的边界节点在一段正时间区间 $[0, t_*]$ 内纹丝不动（钉死在 $x = 1.0$），直到内部气浪涌到边缘把轮廓推陡成平方根折角后才突然起跑！

> **【思路提示】**：构造含中间真空段的初始分位数数组 $q_{\mathrm{init}}$ 极其简单——只需在高分辨率欧氏网格上算出数值积分累积分布 $F_0(x)$，再用 `np.interp(np.linspace(0, 1, N+1), F_0, x_grid)` 线性反插值（真空段 $F_0$ 水平平坦，反插值自动在跳变点左右正确分配左、右团块最后一颗粒子与第一颗粒子的初始坐标 $q_{i_*} = -0.3,\ q_{i_*+1} = +0.3$！随着 JKO 能量优化推进，该大间距仓的左、右相邻仓膨胀挤压，使真空跳变间距 $q_{i_*+1}(t) - q_{i_*}(t)$ 自然缩小至常规网格间距完成无缝拓扑合并！）。
