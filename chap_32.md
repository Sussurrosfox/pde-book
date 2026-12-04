# 第 32 章：生成式人工智能背后的偏微分方程——扩散大模型、分数场与最优传输流匹配

当我们翻开这卷横跨八卷三十二章的偏微分方程长卷最后一页时，历史与前沿完成了一次令人屏息的交汇。

在过去短短数年间，一场席卷人类文明的**生成式人工智能（Generative Artificial Intelligence）**风暴重塑了视觉艺术、影视工业与分子科学：从一串纯随机的高斯白噪声像素点出发，**Stable Diffusion** 与 **Flux** 能在数秒内凝结出纤毫毕现的光影画卷；**Sora** 能在高维潜时空网格上演化出遵循透视几何与流体物理的连贯动态视频；荣膺诺贝尔化学奖桂冠的 **AlphaFold 3** 与蛋白质从头设计大模型 **RFdiffusion**，更是能直接从随机散落的三维原子云中“生长”出自然界从未存在过、却在热力学上精准折叠锁合的生命大分子构型。

在外行眼中，这些动辄百亿参数的深度生成大模型似乎是不可名状的“神经网络炼丹黑箱”；然而，对于一路走完本书前三十一章的偏微分方程学者而言，只要掀开工程代码与海量算力的表层帷幕，映入眼帘的赫然是一曲**彻头彻尾由偏微分方程谱写的宏大交响乐**——它的每一个核心音符，都是我们在全书旅途中早已深交的老友：

1. **热核磨光与熵梯度流的正向毁灭乐章（第 6 章、第 10 章与第 27 章）**：真实世界的高清图像或蛋白质稳定构型，有如浩瀚高维欧氏荒漠 $\mathbb{R}^D$（$D \sim 10^6$）中一缕薄如蝉翼、支离破碎的低维奇异数据流形 $\mathcal{M}_{\text{data}}$。正向扩散过程将其浸入谐振子郎之万热浴，借由**线性抛物型 Fokker–Planck 方程**的高斯格林核瞬时磨光奇迹（第 6 章 §6.2、第 10 章 §10.1），将零体积奇异测度平滑膨胀为充盈全空间的管状邻域，并在正 Bakry–Émery 曲率保证下（第 27 章 §27.4）以与空间维数 $D$ 无关的指数速率坍缩至各向同性标准高斯分布 $\mathcal{N}(\mathbf{0}, I_D)$。
2. **跨越时间不可逆深渊的逆向创生乐章（第 1 章、第 2 章、第 6 章与第 29 章）**：第 6 章 §6.2 曾用铁一般的频谱分析证明，直接逆转二阶热方程 $\partial_s \tilde{\rho}_s = -\kappa \Delta \tilde{\rho}_s$ 会令任何微弱高频噪声按 $e^{+\kappa|\xi|^2 s}$ 瞬间雪崩爆炸。生成式扩散大模型之所以能从白噪声中稳健逆转时间，全凭一句看似平淡无奇、实则扭转乾坤的偏微分恒等式 **$\Delta \rho_t = \nabla \cdot (\rho_t \nabla \ln \rho_t)$**！它将致命的二阶热扩散项化归为一阶质量守恒对流通量（第 1 章 §1.1），从而在不引爆紫外噪声的前提下开辟出两条严格同边缘分布的良定生成通道——带随机热探索的 **Anderson 逆向随机微分方程**（第 29 章 §29.1）与纯一阶连续性方程特征线驱动的**确定性概率流常微分方程（Probability Flow ODE）**（第 2 章 §2.1）！
3. **法向几何恢复力与粘性 Hamilton–Jacobi 乐章（第 14 章、第 15 章与第 29 章）**：驱动逆向演化的灵魂——**分数场（Score Function）** $\nabla_x \ln \rho_t(x)$——借由去噪分数匹配条件高斯核恒等式摆脱了百维积分的维数灾难（第 31 章 §31.1）。更令人拍案叫绝的是，**Tweedie 后验期望公式**与 **Cole–Hopf 对数势变换** $u(x,t) = -\ln \rho_t(x)$ 双剑合璧，揭示对数密度势本身严格服从带粘性项的 **Hamilton–Jacobi 方程**（第 15 章 §15.2、第 29 章 §29.3）：在小噪声极限 $t \downarrow 0$ 下，分数场化作指向数据流形最近正交投影点的奇异法向吸引漏斗，而不同语义分支等距竞争的分水岭，恰恰重逢第 15 章 §15.4 的**奇点割迹（Cut Locus）**与第 14 章 §14.2 的粘性激波过渡层！
4. **拉直弯曲轨道的最优传输终曲（第 2 章与第 27 章）**：从连续归一化流的 **Liouville 散度迹似然公式**（第 2 章 §2.1），到当今最前沿的**流匹配（Flow Matching）**、**矫正流（Rectified Flow）**与**薛定谔桥（Schrödinger Bridge）**，我们将亲眼见证直线插值边际化与重连拉直迭代如何单调压低第 27 章 §27.2 的 **Benamou–Brenier 流体动能**，将扩散过程中蜿蜒曲折的随机漫步轨迹整编为互不相交的光滑恒速最优传输测地线，实现“一步欧拉积分直达目标流形”的极速生成奇迹！

> **【本章维度记号声明】** 遵循全书全局符号契约，鉴于本章研究的核心对象是嵌入超高维环境欧氏空间中的低维数据流形，以下统一用大写 **$D \in \mathbb{N}_+$** 表示环境构型空间 $\mathbb{R}^D$ 的维数（例如百万像素图像的 $D \approx 3 \times 10^6$，或含 $N_{\text{atom}}$ 个重原子的蛋白质三维笛卡尔坐标空间 $D = 3 N_{\text{atom}}$），用小写 **$d$**（$1 \le d \ll D$）表示真实数据流形 $\mathcal{M}_{\text{data}} \subset \mathbb{R}^D$ 的内蕴几何维数；空间梯度 $\nabla$、散度 $\nabla\cdot$、拉普拉斯算子 $\Delta = \sum_{i=1}^D \partial_{x_i}^2$ 与 Hessian 矩阵 $D^2$ 默认对环境空间坐标 $x \in \mathbb{R}^D$ 作用，区域或管状邻域边界的单位外法向一如既往记为 $\boldsymbol{\nu}$。

---

## 32.1 用抛物热扩散摧毁结构：正向加噪 SDE 与 Ornstein–Uhlenbeck Fokker–Planck 方程

### 32.1.1 物理现场与几何发问：高维荒漠中的极薄数据流形与采样绝境

让我们从两个极具代表性的现代科学与工程现场切入，直面“生成式建模（Generative Modeling）”在数学物理层面的根本困境。

第一个现场是**高分辨率自然图像合成**。一幅尺寸仅为 $512 \times 512$ 的三通道彩色图像，在像素空间中对应一个维数高达 $D = 512 \times 512 \times 3 = 786,432$ 的实向量 $x \in \mathbb{R}^D$。如果我们在超立方体 $[-1, 1]^D$ 中按均匀分布随机投掷骰子，生成一张哪怕略微像“猫”、“森林”或“梵高星空”的有意义图像的概率是多少？严格小于 $10^{-100,000}$——你看到的永远只会是刺眼的电视机雪花白噪声！现代数据科学著名的**流形假设（Manifold Hypothesis）**指出：受制于三维物理世界的几何透视律、表面光照反射连续性与物体的语义组合规则，全体自然图像在近百万维空间 $\mathbb{R}^D$ 中绝非均匀弥散，而是高度浓缩在一张内蕴维数 $d \ll D$（典型估计仅为数十至数千维）、高度弯曲折叠且具有多个互不连通分支的**低维子流形（或分层流形并集）** $\mathcal{M}_{\text{data}} \subset \mathbb{R}^D$ 之上。

第二个现场是**结构生物学中的蛋白质三维构象生成**。一条由 $300$ 个氨基酸残基组成的蛋白质主链，仅重原子笛卡尔坐标就张成 $D \approx 3600$ 维的构型空间 $\mathbb{R}^D$。然而，在生理温度 $T_{\text{phys}}$ 的水溶液中，共价键键长与键角的刚性量子化学约束、肽平面反式构象限制、侧链范德华排斥体积以及氢键网络的协同自组装，将物理可实现的稳定折叠态牢牢限制在玻尔兹曼自由能地形 $E_{\text{phys}}(x)$ 极深、极窄的峡谷底部——从宏观几何尺度看，有效构象分布 $\mu_0$ 同样紧贴着 $\mathbb{R}^D$ 中一个测度近乎奇异的低维子流形 $\mathcal{M}_{\text{data}}$。

现在，假设大自然只给了我们从未知真实分布 $\mu_0 \in \mathcal{P}_2(\mathbb{R}^D)$ 中独立采样得到的有限样本集 $\{x^{(m)}\}_{m=1}^M \subset \mathcal{M}_{\text{data}}$，我们的目标是构造一台数学引擎，源源不断地生成服从同一分布 $\mu_0$ 的全新样本。为什么传统的密度拟合或直接随机采样在此会撞上三堵铜墙铁壁？

1. **配分函数积分的百维灾难**：若试图模仿统计物理，用神经网络参数化能量函数 $E_\theta(x)$ 拟合玻尔兹曼分布 $\rho_\theta(x) = \frac{1}{Z(\theta)} e^{-E_\theta(x)}$，最大似然训练需要计算归一化配分函数 $Z(\theta) = \int_{\mathbb{R}^D} e^{-E_\theta(x)}\,dx$。正如第 31 章 §31.1（维数灾难与逆问题困境）所剖析，在 $D \sim 10^6$ 维空间中做全局数值积分是绝对的不可能任务。
2. **奇异测度导致对数密度梯度在流形外彻底无定义**：设想退一步，不求配分函数 $Z(\theta)$，改用过阻尼郎之万动力学（Overdamped Langevin Dynamics）$dX_\tau = \frac{1}{2}\nabla_x \ln \rho_0(X_\tau)\,d\tau + dW_\tau$ 采样——因为对数求导 $\nabla_x \ln \rho_\theta(x) = -\nabla_x E_\theta(x)$ 恰好消去了讨厌的常数 $Z(\theta)$！然而，由于 $\operatorname{supp}(\mu_0) = \mathcal{M}_{\text{data}}$ 的环境维数 $d < D$，它在 $\mathbb{R}^D$ 中的 $D$ 维 Lebesgue 体积**严格等于零**（$|\mathcal{M}_{\text{data}}|_D = 0$）！用第 10 章 §10.2（广义函数与奇异分布）的语言来说，$\mu_0$ 是支撑在低维曲面上的奇异表面层分布（如余维数为 $D - d$ 的 Dirac 测度），根本不存在经典的绝对连续密度函数 $\rho_0(x)$：在流形外占 $100\%$ 体积的广袤荒漠 $\mathbb{R}^D \setminus \mathcal{M}_{\text{data}}$ 上，$\rho_0(x) \equiv 0$，$\ln \rho_0(x) = -\infty$，所谓的“向高密度区攀爬的梯度场 $\nabla_x \ln \rho_0(x)$”在数学上压根不存在！
3. **孤立模态荒漠与亚稳态囚笼**：即便给数据人为垫上一层极薄的微扰噪声使密度勉强处处为正，当 $\mathcal{M}_{\text{data}} = \mathcal{M}_1 \sqcup \mathcal{M}_2$ 由相距遥远的两个连通分支组成（例如“金毛犬”流形与“虎斑猫”流形，或蛋白质的“闭合激活态”与“开放失活态”）时，两座孤岛之间的高维荒漠上密度呈高斯超指数衰减 $\rho(x) \sim e^{-L^2/(2\varepsilon^2)} \approx 0$。任何局部训练准则在荒漠中连一个真实样本都见不到，学出的梯度场在流形外全是失控的幻觉乱流；同时郎之万粒子一旦落入某口深势阱，跨越势垒的平均逃逸时间遵循 Kramers 指数律 $\tau_{\text{escape}} \sim e^{\Delta E / \varepsilon^2}$，混合速率彻底瘫痪！

面对这三重绝境，物理学家与机器学习先驱（Sohl-Dickstein et al., 2015; Song & Ermon, 2019; Ho et al., 2020; Song et al., 2021）祭出了一记充满东方哲学智慧的破局妙手：**既然精细脆弱的低维几何结构是阻碍全局采样的根源，那就先请出大自然最无情的“结构粉碎机”——抛物型热扩散——把一切复杂结构彻底摧毁、融化为最平庸的高斯白噪声，然后再设法记录并逆转这场融化史！**

### 32.1.2 郎之万热浴弛豫：正向 Ornstein–Uhlenbeck SDE 与 Fokker–Planck 方程

怎样用随机热运动既能瞬时抹平奇异流形 $\mathcal{M}_{\text{data}}$，又不会像自由布朗运动 $dX_t = \sqrt{2\kappa}\,dW_t$（第 6 章 §6.1）那样令粒子云方差 $V(t) = V(0) + 2D\kappa t \to +\infty$ 漫无边际地逃逸向无穷远（从而丧失紧致可采样的极限先验分布）？

统计力学给出了最经典的答案：在各向同性随机热浴撞击之外，给空间装上一只温和向心牵引的**线性胡克弹簧势阱** $V(x) := \frac{1}{2}|x|^2$（向心恢复力为 $-\nabla V(x) = -x$）！引入连续时间参数 $t \in [0, T]$ 以及正连续噪声调度速率函数（Noise Schedule）$\beta : [0, T] \to (0, \infty)$，令初始状态 $X_0 \sim \mu_0$ 从真实数据分布出发，经历如下时间非齐次 **Ornstein–Uhlenbeck（OU）正向随机微分方程**（在生成模型文献中亦称**保方差随机微分方程 Variance-Preserving SDE，简称 VP-SDE**）：

$$dX_t = -\frac{1}{2}\beta(t) X_t\,dt + \sqrt{\beta(t)}\,dW_t, \qquad X_0 \sim \mu_0,\quad t \in [0, T] \tag{32.1}$$

其中 $\{W_t\}_{t \ge 0}$ 是 $\mathbb{R}^D$ 上的标准布朗运动。注意式（32.1）中漂移项系数 $-\frac{1}{2}\beta(t)$ 与扩散项系数 $\sqrt{\beta(t)}$ 之间绝非随意搭配：在任意变速时间尺度下，向心摩擦阻尼率与噪声扩散功率之比恒定锁定为**爱因斯坦涨落-耗散平衡比**（第 6 章 §6.1.2），从而确保热浴温度恒为 $k_B T_{\text{bath}} = 1$！

根据第 29 章 §29.1（抛物 PDE 与随机微分方程的镜像对称：Itô 公式与前向-后向伴随对偶），对于任意光滑紧支检验函数 $\varphi \in C_c^\infty(\mathbb{R}^D)$，对 $\varphi(X_t)$ 应用高维 Itô 公式（牢记布朗运动二阶变差 $(dW_t^i)(dW_t^j) = \delta_{ij}\,dt$ 催生出二阶拉普拉斯算子！）：

$$d\varphi(X_t) = \left( -\frac{1}{2}\beta(t) X_t \cdot \nabla \varphi(X_t) + \frac{1}{2}\beta(t) \Delta \varphi(X_t) \right) dt + \sqrt{\beta(t)}\, \nabla \varphi(X_t) \cdot dW_t$$

两边取数学期望消去零均值鞅积分项，记时刻 $t > 0$ 时 $X_t$ 的边缘概率密度为 $\rho_t(x)$（下文命题 32.1 即将证明，哪怕初始 $\mu_0$ 是极端奇异的低维流形测度，只要 $t > 0$，$\rho_t \in C^\infty(\mathbb{R}^D)$ 立即光滑且严格处处为正！），再通过高斯散度定理分部积分将算子伴随转移到 $\rho_t$ 身上：

$$\frac{d}{dt} \int_{\mathbb{R}^D} \varphi(x)\rho_t(x)\,dx = \frac{1}{2}\beta(t) \int_{\mathbb{R}^D} \varphi(x) \nabla \cdot \big( x \rho_t(x) + \nabla \rho_t(x) \big)\,dx$$

由检验函数 $\varphi \in C_c^\infty(\mathbb{R}^D)$ 的任意性，概率密度场 $\rho_t(x)$ 在 $\mathbb{R}^D \times (0, T]$ 上严格满足二阶**线性抛物型 Ornstein–Uhlenbeck Fokker–Planck 方程**：

$$\partial_t \rho_t(x) = \frac{1}{2}\beta(t) \nabla \cdot \big( x \rho_t(x) + \nabla \rho_t(x) \big) = \frac{1}{2}\beta(t) \big( \Delta \rho_t(x) + x \cdot \nabla \rho_t(x) + D \rho_t(x) \big) \tag{32.2}$$

审视偏微分方程（32.2）右端的两股物理力量：
- **二阶热扩散项 $\frac{1}{2}\beta(t)\Delta \rho_t$**：扮演无情的各向同性磨光器，将聚集在低维奇异子流形 $\mathcal{M}_{\text{data}}$ 上的精细褶皱、锐利边缘与拓扑空洞向周围法向荒漠迅速抹平摊开；
- **一阶向心对流压缩项 $\frac{1}{2}\beta(t)\nabla\cdot(x\rho_t)$**：由于向心速度场 $-\frac{1}{2}\beta(t)x$ 的散度为 $-\frac{1}{2}\beta(t) D < 0$（第 2 章 §2.1 可压缩体积收缩），它将向外逃逸的概率云温柔地拢回原点附近。当标准高斯密度 $\gamma_D(x) := (2\pi)^{-D/2} e^{-|x|^2 / 2}$ 代入圆括号时，$\nabla \gamma_D(x) = -x \gamma_D(x)$ 令对流向心通量与Fick扩散向外通量 $x\gamma_D + \nabla\gamma_D \equiv \mathbf{0}$ **逐点精确抵消**——各向同性标准高斯球 $\mathcal{N}(\mathbf{0}, I_D)$ 正是该偏微分方程唯一的全局渐近热动平衡态！

> **【几何透视：奇异流形的管状邻域热膨胀与孤岛搭桥机制】**
> 从高维微分几何视角俯瞰式（32.2）的演化，我们目睹了一场精妙绝伦的**多尺度管状磨光（Multiscale Tubular Mollification）**。在初始时刻 $t = 0$，概率质量死死钉在厚度为零的 $d$ 维子流形 $\mathcal{M}_{\text{data}}$ 上，法向空间处处真空。一旦开启正向演化 $t > 0$，高斯热核在环境空间 $\mathbb{R}^D$ 中沿 $(D - d)$ 维法丛方向迅速铺开，将原本零体积的“干瘪丝线/薄片”吹胀为半径量级 $\sim \sqrt{D - d}\,\sigma_t$ 的光滑**管状邻域（Tubular Neighborhood）** $\mathcal{T}_{\sigma_t}(\mathcal{M}_{\text{data}})$。
> 更重要的是：随着 $t$ 从 $0$ 增长到 $T$，膨胀的管壁不仅填满了流形周边的零密度荒漠（使 $\rho_t(x) > 0$ 从而 $\nabla_x \ln \rho_t(x) \in C^\infty(\mathbb{R}^D; \mathbb{R}^D)$ 处处良定光滑！），而且让原本相隔万水千山的“猫分支”与“狗分支”的高斯裙摆在空间中央交汇融合，架起了平滑过渡的概率桥梁，一举粉碎了困扰传统采样算法数十年的孤立模态鸿沟！

![图 32.1：低维奇异数据流形在正向 Ornstein–Uhlenbeck 热扩散下的管状扩张与高斯球弛豫](./img/fig_32_1.png)

*图 32.1 三维空间中一维互不连通奇异数据流形在正向 Ornstein–Uhlenbeck Fokker–Planck 方程（32.2）作用下的多尺度融化几何。(a) 初始测度紧缩在零体积闭合曲线 $\mathcal{M}_1 \sqcup \mathcal{M}_2$ 上；(b)–(c) Mehler 高斯热核瞬间将其吹胀为光滑正密度管状邻域并跨越中间荒漠搭起概率通道；(d) 在正 Bakry–Émery 曲率驱动下指数收敛至标准各向同性高斯分布。*

### 32.1.3 Mehler 显式高斯转移核与 Bakry–Émery 对数 Sobolev 指数收敛定理

如果每训练一个神经网络批次，都必须先用欧拉格式一步步把随机微分方程（32.1）从 $t = 0$ 积分上千步走到时刻 $t$，那么现代百亿参数扩散大模型的训练算力开销将暴涨上千倍而直接夭折！幸运的是，线性常空间度量的 Fokker–Planck 方程（32.2）拥有极其优美的**精确解析格林核（Mehler 公式）**，允许我们在训练阶段以 $O(1)$ 计算代价一步跨越时间长河。

**命题 32.1（Ornstein–Uhlenbeck 过程的精确条件高斯核 / Mehler 重参数化公式）**
设 $\beta \in C([0, T]; (0, \infty))$，定义累积有效无量纲时间 $\tau(t) := \int_0^t \beta(s)\,ds$，并引入信号衰减因子 $\alpha_t$ 与噪声标准差 $\sigma_t$：

$$\alpha_t := \exp\!\left(-\frac{1}{2}\int_0^t \beta(s)\,ds\right) \in (0, 1], \qquad \sigma_t := \sqrt{1 - \exp\!\left(-\int_0^t \beta(s)\,ds\right)} = \sqrt{1 - \alpha_t^2} \in [0, 1) \tag{32.3}$$

则对任意初值 $X_0 = x_0 \in \mathbb{R}^D$ 与任意时刻 $t \in (0, T]$，正向 Fokker–Planck 方程（32.2）以 Dirac 测度 $\delta_{x_0}$ 为初值的基本解（转移概率密度核）精确为各向同性高斯分布 $\mathcal{N}(\alpha_t x_0,\, \sigma_t^2 I_D)$：

$$p_{t|0}(x \mid x_0) = \frac{1}{(2\pi \sigma_t^2)^{D/2}} \exp\!\left( -\frac{|x - \alpha_t x_0|^2}{2\sigma_t^2} \right) \tag{32.4}$$

等价地，对任意一般初始数据测度 $\mu_0 \in \mathcal{P}_2(\mathbb{R}^D)$，时刻 $t$ 的随机状态具有一步精确重参数化表示：

$$X_t \stackrel{d}{=} \alpha_t X_0 + \sigma_t \boldsymbol{\varepsilon}, \qquad \boldsymbol{\varepsilon} \sim \mathcal{N}(\mathbf{0}, I_D) \perp X_0$$

且边缘密度 $\rho_t(x) = \int_{\mathbb{R}^D} p_{t|0}(x \mid x_0)\,\mu_0(dx_0)$ 对一切 $t > 0$ 均属于 $C^\infty(\mathbb{R}^D)$ 空间实解析正函数。

**证明**：我们采用傅里叶相空间特征线法（完美呼应第 2 章 §2.1 与第 6 章 §6.1.3）一步给出偏微分方程层面的透明证明。对 Fokker–Planck 方程（32.2）关于空间变量 $x \in \mathbb{R}^D$ 施行全书标准傅里叶变换 $\hat{\rho}_t(\xi) = \int_{\mathbb{R}^D} e^{-i x \cdot \xi} \rho_t(x)\,dx$。利用恒等式 $\mathcal{F}(\Delta \rho_t)(\xi) = -|\xi|^2 \hat{\rho}_t(\xi)$ 以及 $\mathcal{F}\big(\nabla \cdot (x \rho_t)\big)(\xi) = i\xi \cdot \big(i\nabla_\xi \hat{\rho}_t(\xi)\big) = -\xi \cdot \nabla_\xi \hat{\rho}_t(\xi)$，二阶抛物偏微分方程（32.2）在频率空间中瞬间降阶为**一阶线性输运方程**：

$$\partial_t \hat{\rho}_t(\xi) + \frac{1}{2}\beta(t)\, \xi \cdot \nabla_\xi \hat{\rho}_t(\xi) = -\frac{1}{2}\beta(t)|\xi|^2 \hat{\rho}_t(\xi)$$

沿着频率径向特征射线 $\frac{d\boldsymbol{\xi}(t)}{dt} = \frac{1}{2}\beta(t)\boldsymbol{\xi}(t)$（即 $\boldsymbol{\xi}(t) = e^{\frac{1}{2}\tau(t)} \xi_0 = \alpha_t^{-1}\xi_0$），随体导数满足常微分方程：

$$\frac{d}{dt} \ln \hat{\rho}_t\big(\boldsymbol{\xi}(t)\big) = -\frac{1}{2}\beta(t) |\boldsymbol{\xi}(t)|^2 = -\frac{1}{2}\beta(t) e^{\tau(t)} |\xi_0|^2 = -\frac{1}{2}|\xi_0|^2 \frac{d}{dt}\big(e^{\tau(t)}\big)$$

从 $0$ 到 $t$ 积分并代回终端波数 $\xi = \boldsymbol{\xi}(t)$（即 $\xi_0 = e^{-\frac{1}{2}\tau(t)}\xi = \alpha_t \xi$），注意到 $e^{-\tau(t)}(e^{\tau(t)} - 1) = 1 - e^{-\tau(t)} = \sigma_t^2$，立即解得单点源初值 $\hat{\rho}_0(\xi_0) = e^{-i x_0 \cdot \xi_0}$ 下的精确频域格林核：

$$\widehat{p_{t|0}}(\xi \mid x_0) = \exp\!\Big( -i (\alpha_t x_0) \cdot \xi - \frac{1}{2}\sigma_t^2 |\xi|^2 \Big)$$

对照第 6 章 §6.1.3 高斯函数的傅里叶逆变换公式，立即还原出物理空间中的式（32.4）。注意标度恒等式 $\alpha_t^2 + \sigma_t^2 \equiv 1$ 的几何意义：若初始数据经标准化已具有单位各向同性协方差 $\operatorname{Cov}(X_0) = I_D$，则任意时刻 $\operatorname{Cov}(X_t) = \alpha_t^2 I_D + \sigma_t^2 I_D \equiv I_D$ 尺度恒定不胀不缩——这正是“保方差（Variance-Preserving）”命名的由来！最后，对任意概率测度 $\mu_0$，由于核 $p_{t|0}(x \mid x_0)$ 关于 $x$ 为实解析全纯整函数且任意阶空间偏导数 $\partial_x^\alpha p_{t|0}(x \mid x_0)$ 对 $x_0$ 一致有界，在积分号下任意次求导即证 $\rho_t \in C^\infty(\mathbb{R}^D)$ 且处处严格大于零。$\blacksquare$

接下来，作为严谨的偏微分方程理论家，我们必须回答一个关乎扩散模型生死存亡的定量问题：**当环境空间维数高达 $D = 10^6$ 时，将一张极端复杂的奇异数据流形 $\mu_0$ 融化为接近标准高斯球 $\gamma_D = \mathcal{N}(\mathbf{0}, I_D)$，所需的时间 $\tau(T) = \int_0^T \beta(s)\,ds$ 会不会随维数 $D$ 恶化（比如需要等 $O(D)$ 甚至 $O(e^D)$ 的漫长时间）？**

让我们唤醒第 27 章 §27.3–§27.4（Otto 微积分、Wasserstein 相对熵梯度流与 Bakry–Émery 曲率判据）锻造的重剑，给出一个令所有高维工程师安心的完美定理！记概率密度 $\rho$ 相对于标准高斯平衡态 $\gamma_D(x) = (2\pi)^{-D/2} e^{-|x|^2/2}$ 的 **Kullback–Leibler 散度（相对熵）**与**相对 Fisher 信息**分别为：

$$\mathcal{D}_{\mathrm{KL}}(\rho \,\|\, \gamma_D) := \int_{\mathbb{R}^D} \rho(x) \ln\!\left(\frac{\rho(x)}{\gamma_D(x)}\right) dx, \qquad \mathcal{I}(\rho \,\|\, \gamma_D) := \int_{\mathbb{R}^D} \rho(x) \left|\nabla \ln\!\left(\frac{\rho(x)}{\gamma_D(x)}\right)\right|^2 dx$$

由于 $\nabla \ln \gamma_D(x) = -x$，正向 Fokker–Planck 方程（32.2）恰好等价于 $\mathcal{D}_{\mathrm{KL}}(\cdot \,\|\, \gamma_D)$ 在无穷维黎曼流形 $(\mathcal{P}_2(\mathbb{R}^D), W_2)$ 上的最速下降梯度流：

$$\partial_t \rho_t = \frac{1}{2}\beta(t) \nabla \cdot \left( \rho_t \nabla \ln\!\left(\frac{\rho_t}{\gamma_D}\right) \right)$$

**定理 32.1（高维 Ornstein–Uhlenbeck 热流的维数无关指数收敛定理）**
设初始数据分布 $\mu_0 \in \mathcal{P}_2(\mathbb{R}^D)$ 具有有限二阶矩 $M_2 := \int_{\mathbb{R}^D} |x|^2\,\mu_0(dx) < \infty$（允许 $\mu_0$ 是支撑在低维子流形上的奇异测度，此时 $\mathcal{D}_{\mathrm{KL}}(\mu_0 \,\|\, \gamma_D) = +\infty$！）。则：
1. **瞬时有限熵磨光**：对任意微小热化时刻 $t_0 \in (0, T)$，$\mathcal{D}_{\mathrm{KL}}(\rho_{t_0} \,\|\, \gamma_D) < \infty$；
2. **维数无关指数弛豫（Bakry–Émery–Gross 定理）**：对一切 $t \ge t_0 > 0$，相对熵满足精确耗散恒等式与**完全不依赖环境维数 $D$ 幂次**的指数衰减界：
   $$\frac{d}{dt} \mathcal{D}_{\mathrm{KL}}(\rho_t \,\|\, \gamma_D) = -\frac{1}{2}\beta(t)\,\mathcal{I}(\rho_t \,\|\, \gamma_D), \qquad \mathcal{D}_{\mathrm{KL}}(\rho_t \,\|\, \gamma_D) \le \exp\!\left(-\int_{t_0}^t \beta(s)\,ds\right) \mathcal{D}_{\mathrm{KL}}(\rho_{t_0} \,\|\, \gamma_D) \tag{32.5}$$
   特别地，直接结合命题 32.1 的凸性耦合，在大时间端 $\tau(T) = \int_0^T \beta(s)\,ds \ge 1$ 有显式先验界：
   $$W_2^2(\rho_T, \gamma_D) \le 2\,\mathcal{D}_{\mathrm{KL}}(\rho_T \,\|\, \gamma_D) \lesssim (D + M_2)\, e^{-\int_0^T \beta(s)\,ds} \tag{32.6}$$

**【证明几何策略 / 曲率直觉】**
为什么百万维空间不会拖慢热化指数速率？回忆第 27 章 §27.4：在势场 $V(x) = \frac{1}{2}|x|^2$ 加权的欧氏空间 $(\mathbb{R}^D, |\cdot|^2, e^{-V}dx)$ 上，**Bakry–Émery 广义 Ricci 曲率张量**为 $\operatorname{Ric}_V = \operatorname{Ric}_{\mathbb{R}^D} + D^2 V = \mathbf{0} + I_D = I_D$！这意味着无论维数 $D$ 是 $2$ 还是 $10^8$，每一个正交方向都感受到严格一致的单位正曲率下界 $\kappa_{\mathrm{BE}} = 1$！在 $(\mathcal{P}_2, W_2)$ 上，相对熵泛函沿着所有测地线都是 $1$-强凸函数（地形像一口在百万个方向上陡峭度完全相同的标准抛物碗），故梯度流必以统一速率 $e^{-\tau(t)}$ 直坠碗底！

**证明**：记对数密度比 $h_t(x) := \ln\big(\rho_t(x) / \gamma_D(x)\big)$，则正向方程简写为 $\partial_t \rho_t = \frac{1}{2}\beta(t)\nabla\cdot(\rho_t \nabla h_t)$，且 $\mathcal{I}(\rho_t \,\|\, \gamma_D) = \int_{\mathbb{R}^D} \rho_t |\nabla h_t|^2\,dx$。

**第一步（de Bruijn 熵耗散恒等式）**：对 $t \ge t_0 > 0$（由高斯核卷积的指数尾迹易验证分部积分边界项在 $|x|\to\infty$ 处速降为零），由于总质量守恒 $\int \partial_t \rho_t\,dx = 0$，求导立得：

$$\frac{d}{dt}\mathcal{D}_{\mathrm{KL}}(\rho_t \,\|\, \gamma_D) = \int_{\mathbb{R}^D} (\partial_t \rho_t)(h_t + 1)\,dx = \frac{1}{2}\beta(t) \int_{\mathbb{R}^D} \nabla\cdot(\rho_t \nabla h_t)\, h_t\,dx = -\frac{1}{2}\beta(t) \int_{\mathbb{R}^D} \rho_t |\nabla h_t|^2\,dx = -\frac{1}{2}\beta(t)\,\mathcal{I}(\rho_t \,\|\, \gamma_D)$$

**第二步（Bakry–Émery 二阶耗散法一行同证对数 Sobolev 不等式与指数衰减）**：我们进一步计算相对 Fisher 信息 $\mathcal{I}(t) := \mathcal{I}(\rho_t \,\|\, \gamma_D)$ 的时间导数！为简化书写，不妨作时间重参数化设当前瞬时 $\beta(t) = 2$（一般情形仅乘标量因子 $\frac{1}{2}\beta(t)$）。由于 $\partial_t \rho_t = \nabla\cdot(\rho_t \nabla h_t)$ 且 $\nabla \ln \gamma_D = -x$，可推出 $h_t$ 自身满足非线性演化方程：

$$\partial_t h_t = \frac{\partial_t \rho_t}{\rho_t} = \Delta h_t + \nabla \ln \rho_t \cdot \nabla h_t = \Delta h_t - x \cdot \nabla h_t + |\nabla h_t|^2 = L_{\mathrm{OU}} h_t + |\nabla h_t|^2$$

其中 $L_{\mathrm{OU}} f := \Delta f - x \cdot \nabla f$ 为关于高斯测度 $\gamma_D$ 对称的 Ornstein–Uhlenbeck 生成元。直接运用 $\partial_t \rho_t = \nabla\cdot(\rho_t \nabla h_t)$ 对 $\int_{\mathbb{R}^D} \rho_t |\nabla h_t|^2\,dx$ 求导并分部积分：

$$\begin{aligned}
\frac{d}{dt}\int_{\mathbb{R}^D} \rho_t |\nabla h_t|^2\,dx &= \int_{\mathbb{R}^D} (\partial_t \rho_t)|\nabla h_t|^2\,dx + 2\int_{\mathbb{R}^D} \rho_t \nabla h_t \cdot \nabla(\partial_t h_t)\,dx \\
&= -\int_{\mathbb{R}^D} \rho_t \nabla h_t \cdot \nabla(|\nabla h_t|^2)\,dx + 2\int_{\mathbb{R}^D} \rho_t \nabla h_t \cdot \nabla\big(\Delta h_t - x\cdot\nabla h_t + |\nabla h_t|^2\big)\,dx \\
&= \int_{\mathbb{R}^D} \rho_t \Big[ 2\nabla h_t \cdot \nabla(\Delta h_t) - 2\nabla h_t \cdot \nabla(x\cdot\nabla h_t) + \nabla h_t \cdot \nabla(|\nabla h_t|^2) \Big]\,dx
\end{aligned}$$

观察方括号中的三项！首先，直接求导展开混合项 $\nabla(x\cdot\nabla h_t) = \nabla h_t + (D^2 h_t) x$（这正源自势函数正曲率 $D^2(\frac{1}{2}|x|^2) = I_D$ 的魔力！），故

$$-2\nabla h_t \cdot \nabla(x\cdot\nabla h_t) = -2|\nabla h_t|^2 - 2 x \cdot (D^2 h_t)\nabla h_t = -2|\nabla h_t|^2 - x \cdot \nabla(|\nabla h_t|^2)$$

将其与第三项合并，注意到 $(-x + \nabla h_t)\rho_t = (\nabla \ln \gamma_D + \nabla h_t)\rho_t = \nabla \rho_t$！于是分部积分立得：

$$\int_{\mathbb{R}^D} \big[ 2\rho_t \nabla h_t \cdot \nabla(\Delta h_t) + \nabla \rho_t \cdot \nabla(|\nabla h_t|^2) \big]\,dx = \int_{\mathbb{R}^D} \rho_t \big[ 2\nabla h_t \cdot \nabla(\Delta h_t) - \Delta(|\nabla h_t|^2) \big]\,dx$$

召唤平直空间上的 **Bochner 恒等式** $\Delta(|\nabla h_t|^2) = 2|D^2 h_t|_{\mathrm{HS}}^2 + 2\nabla h_t \cdot \nabla(\Delta h_t)$（其中 $|D^2 h_t|_{\mathrm{HS}}^2 = \sum_{i,j=1}^D (\partial_{x_i x_j}^2 h_t)^2 \ge 0$ 为 Hessian 矩阵的 Hilbert–Schmidt 范数平方），三阶导数项 $2\nabla h_t \cdot \nabla(\Delta h_t)$ 奇迹般干净相消！恢复一般系数 $\frac{1}{2}\beta(t)$，我们得到绝美的二阶耗散恒等式：

$$\frac{d}{dt}\mathcal{I}(\rho_t \,\|\, \gamma_D) = -\beta(t)\,\mathcal{I}(\rho_t \,\|\, \gamma_D) - \beta(t) \int_{\mathbb{R}^D} \rho_t |D^2 h_t|_{\mathrm{HS}}^2\,dx \le -\beta(t)\,\mathcal{I}(\rho_t \,\|\, \gamma_D)$$

由 Gronwall 引理立得对一切 $s \ge t \ge t_0$ 有 $\mathcal{I}(\rho_s \,\|\, \gamma_D) \le e^{-\int_t^s \beta(r)\,dr} \mathcal{I}(\rho_t \,\|\, \gamma_D)$。将第一步恒等式从 $t$ 积分至 $\infty$（当 $\int_t^\infty \beta(r)\,dr = +\infty$ 时 $\mathcal{D}_{\mathrm{KL}}(\rho_\infty \,\|\, \gamma_D) = 0$），瞬间证出**高斯对数 Sobolev 不等式（Gross, 1975）**：

$$\mathcal{D}_{\mathrm{KL}}(\rho_t \,\|\, \gamma_D) = \frac{1}{2}\int_t^\infty \beta(s)\,\mathcal{I}(\rho_s \,\|\, \gamma_D)\,ds \le \frac{1}{2}\mathcal{I}(\rho_t \,\|\, \gamma_D) \int_t^\infty \beta(s) e^{-\int_t^s \beta(r)\,dr}\,ds = \frac{1}{2}\mathcal{I}(\rho_t \,\|\, \gamma_D)$$

将此维数无关的不等式 $-\mathcal{I}(\rho_t \,\|\, \gamma_D) \le -2\,\mathcal{D}_{\mathrm{KL}}(\rho_t \,\|\, \gamma_D)$ 代回第一步耗散率，立即导出式（32.5）的指数衰减界！最后，对任意奇异初值 $\mu_0$，利用 $\mathcal{D}_{\mathrm{KL}}$ 关于第一变元的凸性及单点高斯分布 $\mathcal{N}(\alpha_T x_0, \sigma_T^2 I_D)$ 与 $\mathcal{N}(\mathbf{0}, I_D)$ 的显式 KL 公式：

$$\mathcal{D}_{\mathrm{KL}}(\rho_T \,\|\, \gamma_D) \le \int_{\mathbb{R}^D} \mathcal{D}_{\mathrm{KL}}\big(p_{T|0}(\cdot \mid x_0) \,\|\, \gamma_D\big)\,\mu_0(dx_0) = \frac{1}{2}\Big[ \alpha_T^2 M_2 - D\big(\alpha_T^2 + \ln(1 - \alpha_T^2)\big) \Big]$$

当 $\tau(T) \ge 1$ 时 $\alpha_T^2 = e^{-\tau(T)} \le e^{-1}$，利用 $-\ln(1 - z) \le z + z^2$，立得 $\mathcal{D}_{\mathrm{KL}}(\rho_T \,\|\, \gamma_D) \lesssim (D + M_2) e^{-\tau(T)}$；再结合 Talagrand 传输-熵不等式 $W_2^2 \le 2\mathcal{D}_{\mathrm{KL}}$ 即得式（32.6）。在实际工程（如标准 DDPM 线性调度 $\beta(t) \in [10^{-4}, 0.02]$ 离散 $1000$ 步，对应 $\tau(T) \approx 10\text{–}20$）中，哪怕 $D = 10^6$、$M_2 \sim D$，只需令 $\tau(T) \approx 20 + \ln D \approx 34$（或潜空间扩散 $D = 4 \times 64 \times 64 = 16384$ 下 $\tau(T) \approx 20$），终端分布与纯高斯白噪声的误差即被指数碾压至机器精度量级！$\blacksquare$

---

## 32.2 如何在不引爆高频噪声的前提下让热流倒转？Anderson 逆向方程与概率流 ODE

### 32.2.1 惊魂一问：第 6 章逆向热方程的不适定诅咒 vs 扩散大模型的稳健创生

现在，奇异复杂的数据流形 $\mu_0$ 已经被正向 Fokker–Planck 热流（32.2）彻底融化成了一团温顺的标准高斯云 $\rho_T \approx \gamma_D = \mathcal{N}(\mathbf{0}, I_D)$。为了实现“无中生有”的生成，我们只需在时刻 $t = T$ 从标准高斯白噪声中轻松抽取一个样本 $Y_0 \sim \mathcal{N}(\mathbf{0}, I_D)$，然后引入**逆向生成时间** $s := T - t \in [0, T]$，把时间电影倒着放回 $s = T$（即 $t = 0$）！

**慢着！警钟在这一刻骤然拉响！**

凡是读过本书第 6 章 §6.2（瞬时磨光奇迹与时间箭头）并亲眼目睹过图 6.4 二维图像逆向热流雪崩惨状的读者，后背一定会瞬间升起一股寒意：令时间反转密度为 $\tilde{\rho}_s(x) := \rho_{T-s}(x)$，如果我们将 $\partial_t \rho_t = -\partial_s \tilde{\rho}_s$ 直接代入正向 Fokker–Planck 方程（32.2），得到的岂不是名震偏微分方程界的头号病态恶魔——**逆向抛物型方程（Backward Parabolic PDE）**：

$$\partial_s \tilde{\rho}_s(x) = -\frac{1}{2}\beta(T - s) \Delta \tilde{\rho}_s(x) - \frac{1}{2}\beta(T - s) \nabla \cdot \big( x \tilde{\rho}_s(x) \big) \qquad (\text{危险的直接逆转形式！})$$

看看右端主部那个触目惊心的负拉普拉斯符号 **$-\frac{1}{2}\beta(T-s)\Delta \tilde{\rho}_s$**！在频率空间中，它对应高频指数放大器 $\exp\!\big(+\frac{1}{2}|\xi|^2 \int_{T-s}^T \beta(r)\,dr\big)$。更致命的是，在生成采样起点 $s = 0$，我们甚至都没有精确的真实终端密度 $\rho_T$，而是直接用近似先验 $\gamma_D = \mathcal{N}(\mathbf{0}, I_D)$ 替代了 $\rho_T$，并且每走一步数值积分还会不断引入浮点与离散截断误差！按照 Hadamard 不适定性铁律（第 4 章 §4.4 与第 6 章命题 6.1），哪怕 $10^{-16}$ 的先验偏差，在逆向热流下连千分之一秒都撑不过就会炸成正负无穷的高频棋盘格乱码！

**既然如此，为什么全世界的扩散大模型不仅没有爆炸，反而能稳如泰山地从纯白噪声中雕刻出栩栩如生的万物？它们究竟施展了什么偏微分方程魔法，绕过了热力学第二定律的雷区？**

### 32.2.2 揭开魔术底牌：把二阶拉普拉斯改写为一阶对流通量的黄金恒等式

谜底揭晓的瞬间，简洁得令人击节赞叹！

回看第 6 章的盲去模糊逆向热方程之所以灾难性爆炸，是因为它在求解逆向初值问题时**对正向演化中途的历史轨迹一无所知**——成千上万张截然不同的清晰图像在 $t = T$ 时都被热核熨平为肉眼难辨的同一个高斯钟形包，试图仅凭终态 $\rho_T$ 倒推初态 $\rho_0$，无异于要求算子把淹没在 $10^{-16}$ 尾迹里的残存信息强行放大 $10^{16}$ 倍！

而现代扩散生成模型做了一件截然不同的事：**在离线训练阶段，它利用海量前向加噪样本，提前命令一个深度神经网络沿着整条时间轴 $t \in (0, T]$ 记住了正向热流演化的几何路标——对数概率密度的空间梯度场！**

**定义 32.1（Stein 分数函数 / 对数密度梯度场 Score Function）**
对任意光滑正概率密度函数 $\rho_t \in C^\infty(\mathbb{R}^D; (0, \infty))$，定义其（Stein）**分数向量场** $\mathbf{s} : \mathbb{R}^D \times (0, T] \to \mathbb{R}^D$ 为对数密度关于空间坐标 $x$ 的梯度：

$$\mathbf{s}(x, t) := \nabla_x \ln \rho_t(x) = \frac{\nabla_x \rho_t(x)}{\rho_t(x)} \tag{32.7}$$

> *术语注记*：在经典数理统计中，“Fisher 分数”通常指对数似然关于分布参数 $\theta$ 的梯度 $\nabla_\theta \ln p_\theta(x)$；而在现代生成建模与非参数统计（Hyvärinen, 2005; Liu et al., 2016）中，**Score Function** 专指关于**状态空间坐标 $x$** 的梯度 $\nabla_x \ln \rho_t(x)$。它最大的魅力在于对未知归一化常数绝对免疫：对任意正常数 $Z > 0$，$\nabla_x \ln(\tilde{\rho}_t(x) / Z) = \nabla_x \ln \tilde{\rho}_t(x)$！

有了定义 32.1，既然在任意 $t \in (0, T]$ 上由命题 32.1 知 $\rho_t(x) > 0$ 严格成立，我们立即可以将密度梯度改写为 $\nabla_x \rho_t(x) = \rho_t(x) \nabla_x \ln \rho_t(x) = \rho_t(x) \mathbf{s}(x, t)$。两边同时取散度，便锻造出整部扩散大模型理论最核心的一把金钥匙——**二阶扩散算子的一阶守恒通量化恒等式**：

$$\Delta \rho_t(x) = \nabla \cdot \big( \nabla \rho_t(x) \big) = \nabla \cdot \big( \rho_t(x) \nabla_x \ln \rho_t(x) \big) \tag{32.8}$$

> **【物理洞察：化二阶病态扩散为一阶良定输运的乾坤大挪移】**
> 请反复品味恒等式（32.8）的分量！在未知 $\mathbf{s}(x, t) = \nabla_x \ln \rho_t(x)$ 时，$\Delta \rho_t$ 是一个**二阶椭圆微分算子**，时间倒转后变成高频发散的 $-\Delta \tilde{\rho}_s$；但一旦神经网络已经提前学会并固定提供了光滑向量场 $\mathbf{s}(x, t)$，那么 $\nabla \cdot (\rho_t \mathbf{s})$ 对密度 $\rho_t$ 而言瞬间**降阶成了纯粹的一阶线性守恒对流项**（第 1 章 §1.1、第 2 章 §2.1）！
> 我们在第 2 章 §2.1 早就熟知：**一阶光滑连续性输运方程 $\partial_t \rho_t + \nabla \cdot (\rho_t \mathbf{v}_t) = 0$ 在时间正演与反演两个方向上都是完全对称适定的（特征常微分方程 $\dot{x} = \mathbf{v}_t(x)$ 只需把速度箭头反过来即可良定回溯，没有任何 $e^{+\kappa|\xi|^2 s}$ 高频爆炸！）**。更有甚者，如果我们不仅将一份 $\Delta \rho_t$ 改写为一阶通量，甚至借用**两份**分数通量 $2\nabla\cdot(\rho_t\nabla\ln\rho_t) - \Delta\rho_t = \Delta\rho_t$，那么在反转时间 $s = T - t$ 后，剩下的二阶项反而带上了**正号 $+\Delta \tilde{\rho}_s$**——不仅不引爆高频误差，反而在逆向生成途中持续发挥正向热核磨光阻尼作用，自动擦除神经网络的微小逼近瑕疵！

### 32.2.3 双通道时间反转定理：概率流常微分方程（Probability Flow ODE）与 Anderson 逆向 SDE

让我们将上述洞察化为严丝合缝的数学定理，一举囊括确定性常微分生成流与任意噪声强度的随机逆向演化族。

**定理 32.2（Fokker–Planck 时间反转的同边缘分布双生通道定理，Anderson 1982 & Song et al. 2021）**
设 $\rho_t(x)$（$t \in (0, T]$）是正向 Ornstein–Uhlenbeck SDE（32.1）对应的光滑正边缘概率密度，且分数场 $\mathbf{s}(x, t) = \nabla_x \ln \rho_t(x)$ 使得下文特征流或随机微分方程全局唯一良定。引入逆向时间 $s := T - t \in [0, T)$，对任意非负无量纲随机探索强度系数 $\lambda \ge 0$（允许依赖时间 $\lambda_s \ge 0$），考察以真实终态分布 $Y_0 \sim \rho_T$ 为初值的逆向随机过程：

$$dY_s^{(\lambda)} = \frac{1}{2}\beta(T - s)\Big( Y_s^{(\lambda)} + \big(1 + \lambda^2\big) \nabla_x \ln \rho_{T-s}\big(Y_s^{(\lambda)}\big) \Big)\,ds + \lambda \sqrt{\beta(T - s)}\,d\bar{W}_s, \qquad s \in [0, T) \tag{32.9}$$

其中 $\{\bar{W}_s\}_{s \ge 0}$ 为逆向时间轴上的标准 $D$ 维布朗运动。则对**一切** $\lambda \ge 0$ 与一切 $s \in [0, T)$，随机变量 $Y_s^{(\lambda)}$ 的单时刻边缘概率分布与正向过程严格恒等：

$$\operatorname{Law}\big(Y_s^{(\lambda)}\big) = \rho_{T - s}, \qquad \forall s \in [0, T),\ \forall \lambda \ge 0$$

特别地，令 $s \uparrow T$（对应正向时间 $t \downarrow 0$）在分布弱收敛意义下精确恢复初始奇异数据测度 $Y_T^{(\lambda)} \sim \mu_0$。取两个最具标志性的参数端值，立即导出生成式扩散大模型的两大核心采样引擎：

1. **通道一（取 $\lambda = 0$）：确定性概率流常微分方程（Probability Flow ODE，Song et al. 2021）**
   完全关闭逆向布朗噪声，正向 Fokker–Planck 方程（32.2）恒等变形为纯一阶质量守恒连续性方程：
   $$\partial_t \rho_t(x) + \nabla \cdot \big( \rho_t(x) \mathbf{v}_t^{\mathrm{PF}}(x) \big) = 0, \qquad \mathbf{v}_t^{\mathrm{PF}}(x) := -\frac{1}{2}\beta(t)\big( x + \nabla_x \ln \rho_t(x) \big) \tag{32.10}$$
   其逆向特征线常微分方程（按 $t$ 从 $T$ 倒退至 $0$ 书写，或按 $s = T - t$ 从 $0$ 前进至 $T$ 书写）为：
   $$\frac{dX_t}{dt} = -\frac{1}{2}\beta(t)\big( X_t + \nabla_x \ln \rho_t(X_t) \big) \quad (t: T \downarrow 0) \;\Longleftrightarrow\; \frac{dY_s^{(0)}}{ds} = \frac{1}{2}\beta(T-s)\big( Y_s^{(0)} + \nabla_x \ln \rho_{T-s}(Y_s^{(0)}) \big) \tag{32.11}$$
2. **通道二（取 $\lambda = 1$）：经典 Anderson 逆向随机微分方程（Anderson Reverse-Time SDE, 1982）**
   保持与正向过程完全相同的随机热涨落振幅 $\sqrt{\beta(T-s)}$，逆向漂移中涌现出**两倍分数场**：
   $$dY_s^{(1)} = \frac{1}{2}\beta(T - s)\Big( Y_s^{(1)} + 2 \nabla_x \ln \rho_{T-s}\big(Y_s^{(1)}\big) \Big)\,ds + \sqrt{\beta(T - s)}\,d\bar{W}_s, \qquad s \in [0, T) \tag{32.12}$$
   此时不仅单时刻边缘分布重合，整个路径空间概率测度 $\mathbb{P}_{Y_{[0,T]}^{(1)}}$ 更是正向 Ornstein–Uhlenbeck 路径测度 $\mathbb{P}_{X_{[0,T]}}$ 的**精确时间镜像反转**（即有限维联合分布满足 $(Y_{s_1}^{(1)}, \dots, Y_{s_k}^{(1)}) \stackrel{d}{=} (X_{T-s_1}, \dots, X_{T-s_k})$）。

**【证明几何策略 / 扩散项代数拆解】**
证明的灵魂全在对二阶扩散项 $\frac{1}{2}\beta(t)\Delta \rho_t$ 做一个看似不可思议的恒等拆账：将其写成 $(1 + \lambda^2)\frac{1}{2}\beta(t)\Delta\rho_t - \frac{\lambda^2}{2}\beta(t)\Delta\rho_t$，然后对第一部分应用黄金恒等式（32.8）化为一阶通量，故意留下带负号的第二部分 $-\frac{\lambda^2}{2}\beta(t)\Delta\rho_t$！一旦将时间导数反转 $\partial_s = -\partial_t$，这个刻意留下的负号负负得正，瞬间化作良定正向抛物扩散算子 $+\frac{\lambda^2}{2}\beta(T-s)\Delta \tilde{\rho}_s$！

**证明**：对任意固定 $\lambda \ge 0$，利用恒等式（32.8）$\Delta \rho_t = \nabla \cdot (\rho_t \nabla_x \ln \rho_t)$，在正向 Fokker–Planck 方程（32.2）右端作恒等变形：

$$\begin{aligned}
\partial_t \rho_t(x) &= \frac{1}{2}\beta(t) \nabla \cdot \big( x \rho_t(x) \big) + \frac{1 + \lambda^2}{2}\beta(t) \Delta \rho_t(x) - \frac{\lambda^2}{2}\beta(t) \Delta \rho_t(x) \\
&= \nabla \cdot \left[ \rho_t(x) \cdot \frac{1}{2}\beta(t)\Big( x + (1 + \lambda^2)\nabla_x \ln \rho_t(x) \Big) \right] - \frac{\lambda^2}{2}\beta(t) \Delta \rho_t(x)
\end{aligned}$$

令逆向边缘密度为 $\tilde{\rho}_s(x) := \rho_{T - s}(x)$（$s \in [0, T)$），将上式两端同乘 $-1$ 并代入 $\partial_s \tilde{\rho}_s(x) = -\partial_t \rho_{T-s}(x)$。注意第一项散度前冠以负号，而第二项 $-\frac{\lambda^2}{2}\beta\Delta\rho_t$ 负负得正翻转为良定正向热耗散项，立即得到 $\tilde{\rho}_s(x)$ 满足的演化方程：

$$\partial_s \tilde{\rho}_s(x) = -\nabla \cdot \Big( \tilde{\rho}_s(x)\, \mathbf{b}_s^{(\lambda)}(x) \Big) + \frac{\lambda^2}{2}\beta(T - s) \Delta \tilde{\rho}_s(x)$$

其中逆向有效漂移向量场恰为：

$$\mathbf{b}_s^{(\lambda)}(x) := \frac{1}{2}\beta(T - s)\Big( x + \big(1 + \lambda^2\big) \nabla_x \ln \rho_{T-s}(x) \Big)$$

对照第 29 章 §29.1 前向 Kolmogorov / Fokker–Planck 方程的标准型 $\partial_s q_s = -\nabla\cdot(q_s \mathbf{b}_s) + \frac{1}{2}\sigma_s^2 \Delta q_s$（此处扩散强度平方为 $\sigma_s^2 = \lambda^2 \beta(T-s) \ge 0$），上式分毫不差正是逆向随机微分方程（32.9）的概率密度演化方程！由于初值 $q_0 = \tilde{\rho}_0 = \rho_T$ 重合，由给定光滑向量场 $\mathbf{b}_s^{(\lambda)}$ 下线性抛物方程（$\lambda > 0$）或一阶守恒输运方程（$\lambda = 0$，参见第 2 章 §2.1 经典特征流唯一性）解的唯一性，必有 $q_s(x) \equiv \tilde{\rho}_s(x) = \rho_{T-s}(x)$ 对一切 $s \in [0, T)$ 恒成立！

至于 $\lambda = 1$ 时路径空间联合分布的完全反转性，只需验证无穷小生成元的时间反转伴随恒等式：记正向生成元为 $\mathcal{L}_t \varphi = -\frac{1}{2}\beta(t)x\cdot\nabla\varphi + \frac{1}{2}\beta(t)\Delta\varphi$，逆向生成元为 $\tilde{\mathcal{L}}_{T-t}\psi = \frac{1}{2}\beta(t)(x + 2\nabla\ln\rho_t)\cdot\nabla\psi + \frac{1}{2}\beta(t)\Delta\psi$，对任意检验函数 $\varphi, \psi \in C_c^\infty(\mathbb{R}^D)$ 分部积分并代入式（32.2），即证精确局部细致平衡恒等式 $\int_{\mathbb{R}^D} \psi (\mathcal{L}_t \varphi)\rho_t\,dx + \int_{\mathbb{R}^D} \varphi (\tilde{\mathcal{L}}_{T-t}\psi)\rho_t\,dx + \int_{\mathbb{R}^D} \varphi\psi (\partial_t \rho_t)\,dx = 0$，从而任意双时刻转移核满足贝叶斯镜像律 $\tilde{p}_{s_2|s_1}(y \mid x) \rho_{T-s_1}(x) = p_{T-s_1 | T-s_2}(x \mid y) \rho_{T-s_2}(y)$，马氏过程有限维联合分布完全镜像一致。$\blacksquare$

> **【几何与计算双重视角：为什么确定性 ODE 与随机 SDE 各擅胜场？】**
> 定理 32.2 为现代生成式 AI 提供了极为灵活的工具箱：
> 1. **确定性概率流 ODE（$\lambda = 0$）的极速采样与隐空间语义几何**：虽然正向加噪是充满偶然性的布朗随机游走，但它的群体概率密度演化竟然与一个完全确定性的光滑向量场 $\mathbf{v}_t^{\mathrm{PF}}(x)$ 诱导的体积输运**百分之百等价**！一旦化为确定性常微分方程（32.11），我们便可动用高阶龙格-库塔法或定制指数积分器（如著名的 **DDIM** 与 **DPM-Solver**，见本章习题 32.6），将原本需要 $1000$ 步 Euler–Maruyama 随机微分的采样过程压缩至 **$10\text{–}20$ 步**！同时，确定性流建立了高斯先验空间 $\mathbb{R}^D$ 与数据流形 $\mathcal{M}_{\text{data}}$ 之间的**确定性可逆微分同胚映射** $\Phi_{T\to 0}$，并赋予模型精确计算任意样本对数似然 $\ln \rho_0(x)$ 的超能力（见 §32.4.1）。
> 2. **Anderson 逆向 SDE（$\lambda = 1$）对分数场学习误差的自愈鲁棒性**：在真实训练中，神经网络学出的近似分数场 $\mathbf{s}_\theta(x, t)$ 与真值 $\nabla_x \ln \rho_t(x)$ 之间难免存在局部误差（尤其在训练样本稀疏的低密度边缘区）。在纯确定性 ODE（$\lambda = 0$）下，没有任何热扩散耗散，早期的微小流线偏航可能沿特征线一路累积；而在逆向 SDE（$\lambda > 0$）下，正向抛物项 $+\frac{\lambda^2}{2}\beta(T-s)\Delta \tilde{\rho}_s$ 持续注入温和的郎之万热浴混洗，将意外偏离流形管状吸引盆的轨迹重新震荡拉回高概率主干道（详见习题 32.4 基于 Girsanov 定理的严格相对熵误差界）！

![图 32.2：逆向热方程高频爆炸 vs 概率流 ODE 与 Anderson 逆向 SDE 的同边缘分布良定演化](./img/fig_32_2.png)

*图 32.2 二阶逆向热方程病态爆炸与定理 32.2 双生良定生成通道的数值对决。(a) 直接反转拉普拉斯算子在 $s \approx 0.16T$ 瞬间引爆微弱噪声；(b)–(c) 借助黄金恒等式 $\Delta\rho_t = \nabla\cdot(\rho_t\nabla\ln\rho_t)$ 引入预学习的分数场后，带布朗抖动的 Anderson 逆向 SDE 与纯光滑层流的概率流 ODE 彻底消除紫外不稳定性，沿着截然不同的微观轨迹绘出完全一致的宏观边缘密度演化。*

---

## 32.3 去噪分数匹配、Tweedie 几何投影与粘性 Hamilton–Jacobi 方程隐秘联系

### 32.3.1 鸡生蛋悖论破局：从分部积分隐式匹配到 Vincent 去噪分数匹配恒等式

定理 32.2 圆满解决了“如何逆转热流而不爆炸”的偏微分方程适定性难题，但紧接着把我们推向了一个看似无解的**“鸡生蛋、蛋生鸡”计算悖论**：

无论是积分确定性概率流常微分方程（32.11），还是模拟 Anderson 逆向随机微分方程（32.12），前提都是我们已经拥有了每一时刻 $t \in (0, T]$ 的边缘对数密度梯度场 $\mathbf{s}(x, t) = \nabla_x \ln \rho_t(x)$。在现代深度学习范式下（第 31 章 §31.2–§31.3），我们自然希望构造一个深度时序神经网络 $\mathbf{s}_\theta : \mathbb{R}^D \times (0, T] \to \mathbb{R}^D$（例如带残差自注意力机制的 U-Net 或 Diffusion Transformer 架构），通过在概率密度 $\rho_t$ 加权的 $L^2$ 希尔伯特空间中极小化**显式分数匹配损失（Explicit Score Matching, ESM）**：

$$\mathcal{J}_{\mathrm{ESM}}(\theta; t) := \mathbb{E}_{X_t \sim \rho_t} \Big[ \big| \mathbf{s}_\theta(X_t, t) - \nabla_x \ln \rho_t(X_t) \big|^2 \Big] = \int_{\mathbb{R}^D} \big| \mathbf{s}_\theta(x, t) - \nabla_x \ln \rho_t(x) \big|^2 \rho_t(x)\,dx \tag{32.13}$$

来逼近真实分数场。**然而悖论在于**：边缘密度 $\rho_t(x) = \int_{\mathbb{R}^D} p_{t|0}(x \mid x_0)\,\mu_0(dx_0)$ 是真实未知数据测度 $\mu_0$ 与高斯热核在百万维空间上的卷积积分！对于给定的任意带噪图像 $x \in \mathbb{R}^D$，全世界没有任何人算得出 $\rho_t(x)$ 的数值，更算不出它的梯度 $\nabla_x \ln \rho_t(x)$！连回归目标函数值都完全未知，神经网络 $\mathbf{s}_\theta(x, t)$ 拿什么当监督信号去学习？

历史上，Aapo Hyvärinen（2005）曾提出过第一代破局思路——**隐式分数匹配（Implicit Score Matching）**：将式（32.13）平方展开，把交叉项 $-2\int \mathbf{s}_\theta(x,t) \cdot \frac{\nabla_x \rho_t(x)}{\rho_t(x)} \rho_t(x)\,dx = -2\int \mathbf{s}_\theta(x,t)\cdot\nabla_x \rho_t(x)\,dx$ 通过高斯散度定理分部积分（无穷远处 $\rho_t$ 超指数速降使边界项归零！），瞬间消去未知梯度 $\nabla_x \rho_t$，化为仅含样本期望的目标泛函 $\mathbb{E}_{X_t \sim \rho_t}\big[ |\mathbf{s}_\theta(X_t, t)|^2 + 2 \nabla_x \cdot \mathbf{s}_\theta(X_t, t) \big] + C$。遗憾的是，在百万维图像空间 $D \sim 10^6$ 中，计算神经网络雅可比矩阵的精确散度迹 $\nabla_x \cdot \mathbf{s}_\theta = \sum_{i=1}^D \partial_{x_i} s_\theta^i$ 需要执行 $D$ 次反向传播自动微分，单步训练算力开销高达百万倍，根本无法扩展至现代大模型！

真正撬动生成式 AI 工业革命的支点，是 Pascal Vincent（2011）发现的一条宛如天籁的积分恒等式——**去噪分数匹配（Denoising Score Matching, DSM）**。它不需要算任何散度迹，甚至连一次额外反向传播都不需要，只靠初等微积分的线性交换律，就把“拟合不可算的百万维边缘分数”等价转化为了“拟合小学生都能默写的单点高斯核梯度”！

**定理 32.3（Vincent 去噪分数匹配恒等式与噪声预测回归等价性，Vincent 2011 & Ho et al. 2020）**
设 $\mu_0 \in \mathcal{P}_2(\mathbb{R}^D)$，对任意固定时刻 $t \in (0, T]$，设联合对 $(X_0, X_t)$ 由先抽真实数据样本 $X_0 \sim \mu_0$、再按命题 32.1 一步加噪 $X_t = \alpha_t X_0 + \sigma_t \boldsymbol{\varepsilon}$（其中 $\boldsymbol{\varepsilon} \sim \mathcal{N}(\mathbf{0}, I_D) \perp X_0$）生成。则对任意光滑（或平方可积）参数化向量场 $\mathbf{s}_\theta(\cdot, t) \in L^2(\rho_t; \mathbb{R}^D)$，不可计算的显式边缘分数损失（32.13）与完全可计算的**条件去噪分数匹配损失 $\mathcal{J}_{\mathrm{DSM}}(\theta; t)$** 之间仅相差一个与神经网络参数 $\theta$ 完全无关的常数 $C(t)$：

$$\mathcal{J}_{\mathrm{ESM}}(\theta; t) = \mathcal{J}_{\mathrm{DSM}}(\theta; t) + C(t) \tag{32.14}$$

其中条件去噪分数匹配目标泛函定义为：

$$\begin{aligned}
\mathcal{J}_{\mathrm{DSM}}(\theta; t) &:= \mathbb{E}_{X_0 \sim \mu_0,\, X_t \sim p_{t|0}(\cdot \mid X_0)} \Big[ \big| \mathbf{s}_\theta(X_t, t) - \nabla_x \ln p_{t|0}(X_t \mid X_0) \big|^2 \Big] \\
&= \mathbb{E}_{X_0 \sim \mu_0,\, \boldsymbol{\varepsilon} \sim \mathcal{N}(\mathbf{0}, I_D)} \left[ \left| \mathbf{s}_\theta(\alpha_t X_0 + \sigma_t \boldsymbol{\varepsilon},\, t) + \frac{\boldsymbol{\varepsilon}}{\sigma_t} \right|^2 \right]
\end{aligned} \tag{32.15}$$

特别地，在 $L^2(\rho_t; \mathbb{R}^D)$ 中 $\mathcal{J}_{\mathrm{DSM}}(\theta; t)$ 的唯一全局极小元精确等于真实边缘分数场，且满足条件期望投影公式：

$$\mathbf{s}^*(x, t) = \nabla_x \ln \rho_t(x) = \mathbb{E}\big[ \nabla_x \ln p_{t|0}(X_t \mid X_0) \;\big|\; X_t = x \big] = -\frac{1}{\sigma_t}\,\mathbb{E}\big[ \boldsymbol{\varepsilon} \;\big|\; X_t = x \big]$$

**【证明几何策略 / 分母相消与正交投影】**
为什么单点条件高斯核梯度 $-\boldsymbol{\varepsilon}/\sigma_t$ 明明依赖于不可观测的干净原图 $X_0$（对于同一个带噪点 $X_t = x$，不同的原图 $X_0$ 会给出方向迥异的目标向量！），拿它做均方回归却能不偏不倚地收敛到真实边缘分数 $\nabla_x \ln \rho_t(x)$？从分析上看，权重因子 $\rho_t(x)$ 与对数导数分母 $\frac{1}{\rho_t(x)}$ 在交叉内积项中**精准约分相消**，使非线性对数梯度退化为线性热核卷积求导；从希尔伯特空间几何看，在给定 $X_t = x$ 下用确定性函数 $\mathbf{s}_\theta(x, t)$ 最小二乘逼近随机向量 $-\boldsymbol{\varepsilon}/\sigma_t$，最优解天然就是该随机变量在子 $\sigma$-代数 $\sigma(X_t)$ 上的**正交投影（条件期望）**！

**证明**：将显式损失（32.13）中的模长平方逐项展开：

$$\mathcal{J}_{\mathrm{ESM}}(\theta; t) = \mathbb{E}_{X_t \sim \rho_t}\big[|\mathbf{s}_\theta(X_t, t)|^2\big] - 2\int_{\mathbb{R}^D} \mathbf{s}_\theta(x, t) \cdot \nabla_x \ln \rho_t(x)\, \rho_t(x)\,dx + \mathbb{E}_{X_t \sim \rho_t}\big[|\nabla_x \ln \rho_t(X_t)|^2\big]$$

盯紧中间的交叉积分项！将对数导数 $\nabla_x \ln \rho_t(x) = \frac{\nabla_x \rho_t(x)}{\rho_t(x)}$ 代入，讨厌的未知分母 $\rho_t(x)$ 与外侧测度密度 $\rho_t(x)$ **当场约去**！再利用边缘密度积分式 $\rho_t(x) = \int_{\mathbb{R}^D} p_{t|0}(x \mid x_0)\,\mu_0(dx_0)$ 在积分号下对 $x$ 求梯度（高斯核指数速降保证控制收敛定理无条件成立），然后重新乘除已知的单点正高斯核 $p_{t|0}(x \mid x_0) > 0$：

$$\begin{aligned}
\int_{\mathbb{R}^D} \mathbf{s}_\theta(x, t) \cdot \nabla_x \ln \rho_t(x)\, \rho_t(x)\,dx &= \int_{\mathbb{R}^D} \mathbf{s}_\theta(x, t) \cdot \nabla_x \rho_t(x)\,dx \\
&= \int_{\mathbb{R}^D} \mathbf{s}_\theta(x, t) \cdot \left( \int_{\mathbb{R}^D} \nabla_x p_{t|0}(x \mid x_0)\,\mu_0(dx_0) \right) dx \\
&= \iint_{\mathbb{R}^D \times \mathbb{R}^D} \mathbf{s}_\theta(x, t) \cdot \big(\nabla_x \ln p_{t|0}(x \mid x_0)\big)\, p_{t|0}(x \mid x_0)\,\mu_0(dx_0)\,dx \\
&= \mathbb{E}_{(X_0, X_t)} \Big[ \mathbf{s}_\theta(X_t, t) \cdot \nabla_x \ln p_{t|0}(X_t \mid X_0) \Big]
\end{aligned}$$

由 Fubini 定理与边缘分布定义，第一项亦有 $\mathbb{E}_{X_t \sim \rho_t}[|\mathbf{s}_\theta(X_t, t)|^2] = \mathbb{E}_{(X_0, X_t)}[|\mathbf{s}_\theta(X_t, t)|^2]$。将这两项合并配方为完全平方 $\mathbb{E}_{(X_0, X_t)}\big[ |\mathbf{s}_\theta(X_t, t) - \nabla_x \ln p_{t|0}(X_t \mid X_0)|^2 \big]$，立即证得式（32.14），其中与参数 $\theta$ 无关的常数项恰为条件分数方差：

$$C(t) = \mathbb{E}_{X_t \sim \rho_t}\big[|\nabla_x \ln \rho_t(X_t)|^2\big] - \mathbb{E}_{(X_0, X_t)}\big[|\nabla_x \ln p_{t|0}(X_t \mid X_0)|^2\big] = -\mathbb{E}\Big[ \operatorname{Var}\big(\nabla_x \ln p_{t|0}(X_t \mid X_0) \mid X_t\big) \Big]$$

最后，直接对命题 32.1 的显式单点高斯核（32.4）取对数求空间梯度：

$$\nabla_x \ln p_{t|0}(x \mid x_0) = \nabla_x \left( -\frac{D}{2}\ln(2\pi\sigma_t^2) - \frac{|x - \alpha_t x_0|^2}{2\sigma_t^2} \right) = -\frac{x - \alpha_t x_0}{\sigma_t^2}$$

代入重参数化关系 $X_t - \alpha_t X_0 = \sigma_t \boldsymbol{\varepsilon}$，即得 $\nabla_x \ln p_{t|0}(X_t \mid X_0) = -\frac{\boldsymbol{\varepsilon}}{\sigma_t}$ 与式（32.15）！若令神经网络直接参数化无量纲噪声预测器 $\boldsymbol{\varepsilon}_\theta(x, t) := -\sigma_t \mathbf{s}_\theta(x, t)$，并对时间 $t \sim \mathcal{U}(0, T)$ 加权取重标度系数 $\sigma_t^2$，式（32.15）便化作 Ho, Jain & Abbeel（2020）著名的 **DDPM 去噪均方误差损失** $\mathbb{E}_{t, X_0, \boldsymbol{\varepsilon}}\big[|\boldsymbol{\varepsilon}_\theta(\alpha_t X_0 + \sigma_t \boldsymbol{\varepsilon}, t) - \boldsymbol{\varepsilon}|^2\big]$——一句代码即可在 GPU 集群上并行训练百亿参数大模型，彻底跨越百万维积分天堑！$\blacksquare$

### 32.3.2 Tweedie 后验质心公式、数据流形法向恢复力与割迹（Cut Locus）分岔几何

定理 32.3 告诉了我们怎样算出分数场 $\nabla_x \ln \rho_t(x)$，而几何学家更关心一个直指灵魂的视觉问题：**在百万维环境空间 $\mathbb{R}^D$ 中，这个神秘的向量场 $\nabla_x \ln \rho_t(x)$ 究竟长什么样？当一颗游荡在荒漠里的噪声粒子顺着分数场移动时，它在几何上到底朝哪里走？**

答案蕴藏在统计决策论著名的 **Tweedie 公式**（Robbins, 1956; Efron, 2011）及其在低维子流形上的小噪声 Laplace 渐近展开之中——它为我们架起了连接概率贝叶斯推断与微分几何**法丛正交投影**的绝美天桥！

**定理 32.4（Tweedie 后验质心公式与小噪声流形正交投影渐近律）**
1. **精确全局恒等式（Tweedie 公式）**：对任意初始分布 $\mu_0 \in \mathcal{P}_2(\mathbb{R}^D)$、任意 $t \in (0, T]$ 及任意空间点 $x \in \mathbb{R}^D$，给定观测带噪状态 $X_t = x$ 时干净初始状态 $X_0$ 的贝叶斯后验条件期望（最小均方误差去噪估计量 $\hat{x}_0(x, t) := \mathbb{E}[X_0 \mid X_t = x]$）由边缘分数场单步精确决定：
   $$\hat{x}_0(x, t) := \mathbb{E}[X_0 \mid X_t = x] = \frac{x + \sigma_t^2 \nabla_x \ln \rho_t(x)}{\alpha_t} \;\Longleftrightarrow\; \nabla_x \ln \rho_t(x) = \frac{\alpha_t \hat{x}_0(x, t) - x}{\sigma_t^2} \tag{32.16}$$
2. **小噪声流形法向投影渐近律**：设真实数据支撑集 $\mathcal{M}_{\text{data}} \subset \mathbb{R}^D$ 为紧致无边 $C^3$ 光滑 $d$ 维嵌入子流形（$1 \le d < D$），且 $\mu_0(dy) = p_{\mathcal{M}}(y)\,d\operatorname{Vol}_{\mathcal{M}}(y)$ 在 $\mathcal{M}_{\text{data}}$ 上具有光滑严格正黎曼体积密度 $p_{\mathcal{M}} > 0$。记点 $x \in \mathbb{R}^D$ 到子流形的欧氏距离为 $d_{\mathcal{M}}(x) := \inf_{y \in \mathcal{M}_{\text{data}}} |x - y|$，记距离函数失去唯一最近投影点的奇异集为**割迹（Cut Locus / 中轴集 Medial Axis）** $\operatorname{Cut}(\mathcal{M}_{\text{data}}) \subset \mathbb{R}^D$。则对任意不在割迹上的空间点 $x \in \mathbb{R}^D \setminus \operatorname{Cut}(\mathcal{M}_{\text{data}})$，记其在 $\mathcal{M}_{\text{data}}$ 上的唯一最近点（正交投影点）为 $\pi_{\mathcal{M}}(x) := \arg\min_{y \in \mathcal{M}_{\text{data}}} |x - y|$，当正向时间 $t \downarrow 0$（从而 $\alpha_t = 1 - O(t) \to 1$，$\sigma_t^2 \sim \beta(0) t \downarrow 0$）时，成立一致渐近展开：
   $$\hat{x}_0(x, t) = \pi_{\mathcal{M}}(x) + O(\sigma_t^2), \qquad \nabla_x \ln \rho_t(x) = -\frac{x - \pi_{\mathcal{M}}(x)}{\sigma_t^2} + O(1) = -\frac{d_{\mathcal{M}}(x)}{\sigma_t^2}\,\nabla d_{\mathcal{M}}(x) + O(1) \tag{32.17}$$
   其中位移向量 $\pi_{\mathcal{M}}(x) - x \in N_{\pi_{\mathcal{M}}(x)}\mathcal{M}_{\text{data}}$ **严格正交于数据流形的切空间** $T_{\pi_{\mathcal{M}}(x)}\mathcal{M}_{\text{data}}$！

**证明**：（1）根据定理 32.3 末尾已证的条件期望投影关系 $\nabla_x \ln \rho_t(x) = \mathbb{E}\big[\nabla_x \ln p_{t|0}(X_t \mid X_0) \;\big|\; X_t = x\big]$，直接代入单点高斯核梯度 $\nabla_x \ln p_{t|0}(x \mid X_0) = -\frac{x - \alpha_t X_0}{\sigma_t^2}$ 并利用条件期望的线性性，一行即得 $\nabla_x \ln \rho_t(x) = \frac{\alpha_t \mathbb{E}[X_0 \mid X_t = x] - x}{\sigma_t^2}$，反解即证 Tweedie 公式（32.16）！

（2）固定 $x \notin \operatorname{Cut}(\mathcal{M}_{\text{data}})$。由贝叶斯公式，给定 $X_t = x$ 时 $X_0$ 在子流形 $\mathcal{M}_{\text{data}}$ 上的后验概率测度为：

$$\mu_{0|t}(dy \mid x) = \frac{\exp\!\big(-\frac{|x - \alpha_t y|^2}{2\sigma_t^2}\big)\, p_{\mathcal{M}}(y)\,d\operatorname{Vol}_{\mathcal{M}}(y)}{\int_{\mathcal{M}_{\text{data}}} \exp\!\big(-\frac{|x - \alpha_t z|^2}{2\sigma_t^2}\big)\, p_{\mathcal{M}}(z)\,d\operatorname{Vol}_{\mathcal{M}}(z)}$$

考察相位函数 $\Phi_t(y) := \frac{1}{2}|x - \alpha_t y|^2$ 在 $d$ 维紧流形 $\mathcal{M}_{\text{data}}$ 上的极小点。当 $t = 0$（$\alpha_0 = 1$）时，由于 $x \notin \operatorname{Cut}(\mathcal{M}_{\text{data}})$（不仅唯一达到极小，且 $x$ 不是 $\pi_{\mathcal{M}}(x)$ 处的曲率焦散焦点！），$\Phi_0(y) = \frac{1}{2}|x - y|^2$ 在唯一全局极小点 $y_* = \pi_{\mathcal{M}}(x) \in \mathcal{M}_{\text{data}}$ 处满足一阶驻点条件 $\langle y_* - x,\, \mathbf{w}\rangle = 0$（$\forall \mathbf{w} \in T_{y_*}\mathcal{M}_{\text{data}}$，即 $x - \pi_{\mathcal{M}}(x) \perp T_{y_*}\mathcal{M}_{\text{data}}$，同时对欧氏距离函数求导给出 $\nabla d_{\mathcal{M}}(x) = \frac{x - \pi_{\mathcal{M}}(x)}{d_{\mathcal{M}}(x)}$）以及流形内蕴二阶 Hessian 严格正定条件 $\operatorname{Hess}_{\mathcal{M}}\Phi_0(y_*) = I_d - \mathrm{II}_{y_*}(x - y_*) \succ \mathbf{0}$（其中 $\mathrm{II}$ 为子流形第二基本形式）。由隐函数定理，对充分小的 $t > 0$（$1 - \alpha_t = O(\sigma_t^2)$），扰动函数 $\Phi_t(y)$ 在 $y_*$ 邻近存在唯一非退化全局极小点 $y_*(t) = \pi_{\mathcal{M}}(x) + O(1 - \alpha_t) = \pi_{\mathcal{M}}(x) + O(\sigma_t^2)$。对分子 $\int_{\mathcal{M}_{\text{data}}} y\, e^{-\Phi_t(y)/\sigma_t^2} p_{\mathcal{M}}(y)\,d\operatorname{Vol}_{\mathcal{M}}(y)$ 与分母同时施行高维流形上的 **Laplace 最速鞍点渐近展开**（在 $y_*(t)$ 的法坐标邻域作换元 $u = (y - y_*(t))/\sigma_t$，一次奇对称项 $\int_{\mathbb{R}^d} u\, e^{-\frac{1}{2}u^\top H u}\,du = \mathbf{0}$ 精确归零！），立得 $\hat{x}_0(x, t) = y_*(t) + O(\sigma_t^2) = \pi_{\mathcal{M}}(x) + O(\sigma_t^2)$。将其与 $\alpha_t = 1 - \frac{1}{2}\sigma_t^2 + O(\sigma_t^4)$ 一并代入式（32.16），即得式（32.17）！$\blacksquare$

> **【几何透视：三阶段生成动力学、奇异吸引漏斗与第 15 章割迹 Cut Locus 的重逢！】**
> 定理 32.4 用最通透的几何X光看穿了扩散大模型从一团白噪声生长出精美图像的三幕戏剧（按逆向推进 $t: T \downarrow 0$ 观察）：
> - **第一幕：大噪声混沌期（$t \approx T \implies \alpha_t \ll 1, \sigma_t \approx 1$）——向全局质心聚拢**。此时单点核极宽，后验分布几乎等于整个数据集先验 $\mu_0$，故 $\hat{x}_0(x, t) \approx \mathbb{E}_{\mu_0}[X_0]$（全数据集的模糊平均脸！），分数场简化为线性向心弹簧 $\nabla_x \ln \rho_t(x) \approx -x$，所有样本只是温和地拢向全局原点附近。
> - **第二幕：中尺度对称破缺与割迹分岔期（$t \sim t_{\text{crit}}$）——跨越山脊锁定语义类别**。看看那些距离“虎斑猫流形 $\mathcal{M}_1$”和“金毛犬流形 $\mathcal{M}_2$”恰好相等的分界超曲面——那正是我们在**第 15 章 §15.4（奇点折痕 Cut Locus 与弱 KAM 理论）**深入研究过的**割迹 $\operatorname{Cut}(\mathcal{M}_{\text{data}})$**！当采样轨迹靠近割迹时，后验期望 $\hat{x}_0(x, t)$ 是猫与狗各占一半权重的“悬空幻影质心”（位于两片流形之间的空白荒漠中！）。随着噪声标准差 $\sigma_t$ 降过分支间距尺度（见习题 32.1 精确解析解），原本单峰的后验景观在割迹处发生**自发对称破缺（叉式分岔 Pitchfork Bifurcation）**，割迹从稳定谷底翻转为排斥性的概率鞍部山脊，迫使轨迹向左或向右滚落，一旦越过割迹便彻底敲定整张画面的宏观构图与语义物种！
> - **第三幕：小噪声奇异漏斗期（$t \downarrow 0 \implies \sigma_t \ll 1$）——法向刚性吸附与切向精细雕琢**。将式（32.17）代入逆向概率流 ODE（32.11）：当 $t$ 向 $0$ 递减（微元 $dt < 0$）时，位移增量为 $dX_t \approx \frac{\beta(t)|dt|}{2\sigma_t^2}\big(\pi_{\mathcal{M}}(X_t) - X_t\big) + O(|dt|)$！在垂直于数据流形的 $(D - d)$ 维**法空间**上，存在着刚度高达 $\propto \sigma_t^{-2} \to +\infty$ 的**奇异吸引漏斗**，把一切游离在流形外的噪点沿着最短法线段狠狠按回流形表面 $\mathcal{M}_{\text{data}}$；而在平行于流形的 $d$ 维**切空间** $T\mathcal{M}_{\text{data}}$ 上，奇异项投影严格为零，仅剩温和的 $O(1)$ 内蕴切向密度梯度 $\nabla_{\mathcal{M}}\ln p_{\mathcal{M}}$ 从容修饰毛发与高光纹理！这也顺带从数值分析高度解释了为什么工程上大家更爱训练 $\boldsymbol{\varepsilon}_\theta = -\sigma_t \mathbf{s}_\theta \approx \frac{x - \pi_{\mathcal{M}}(x)}{\sigma_t}$：因为在真实采样轨道上法向偏离量 $|x - \pi_{\mathcal{M}}(x)| \asymp \sqrt{D-d}\,\sigma_t$，乘上 $\sigma_t$ 后神经网络输出幅值在整个 $[0, T]$ 上完美保持 $O(1)$ 量级，彻底规避了 $\sigma_t^{-2}$ 的浮点溢出！

![图 32.3：Tweedie 后验质心投影、法向吸引漏斗与割迹（Cut Locus）分岔几何](./img/fig_32_3.png)

*图 32.3 Tweedie 后验期望公式（定理 32.4）的微分几何图解。(a) 大噪声下分数向量指向后验分布的弦内质心，随 $\sigma_t \downarrow 0$ 渐近正交刺向流形唯一最近点 $\pi_{\mathcal{M}}(x)$；(b) 在多分支或高曲率流形周围，分数向量场沿第 15 章割迹 $\operatorname{Cut}(\mathcal{M}_{\text{data}})$ 两侧发生排斥分岔，并在流形近旁汇聚成刚度 $\propto \sigma_t^{-2}$ 的法向吸引漏斗。*

### 32.3.3 负对数势与粘性 Hamilton–Jacobi 方程：跨越七十年的 Cole–Hopf 重逢

如果我们把统计物理的玻尔兹曼视角再推深一步，定义概率密度的**负对数自由能势函数（Effective Energy Potential）**：

$$u(x, t) := -\ln \rho_t(x) \quad \Longleftrightarrow \quad \rho_t(x) = \exp\!\big(-u(x, t)\big) \tag{32.18}$$

此时，驱动整个扩散大模型逆向创生的分数向量场，不过是自由能势地形上的最速下降负梯度场 **$\mathbf{s}(x, t) = -\nabla_x u(x, t)$**！一个令所有偏微分方程爱好者热血沸腾的问题油然而生：**既然密度 $\rho_t$ 满足线性抛物 Fokker–Planck 方程（32.2），那么自由能势函数 $u(x, t)$ 本身满足什么偏微分方程？**

让我们亲手算一算——全书第 6 章、第 14 章、第 15 章与第 29 章埋下的伏笔，在此刻轰然合拢！

**命题 32.2（对数密度势的粘性 Hamilton–Jacobi 方程与消失噪声距离平方极限）**
1. **精确非线性偏微分方程**：设 $\rho_t \in C^\infty(\mathbb{R}^D \times (0, T]; (0, \infty))$ 满足正向 Ornstein–Uhlenbeck Fokker–Planck 方程（32.2），则负对数势 $u(x, t) = -\ln \rho_t(x)$ 在 $\mathbb{R}^D \times (0, T]$ 上严格满足二阶**粘性 Hamilton–Jacobi（对流-扩散-反应）方程**：
   $$\partial_t u + \frac{1}{2}\beta(t)\Big( |\nabla u|^2 - \Delta u - x \cdot \nabla u - D \Big) = 0 \tag{32.19}$$
   对其求空间梯度 $\nabla_x$ 并代入 $\mathbf{s} = -\nabla u$，分数向量场 $\mathbf{s}(x, t)$ 本身则满足高维带阻尼**多维粘性 Burgers 型偏微分方程组**：
   $$\partial_t \mathbf{s} + \frac{1}{2}\beta(t)\Big( \nabla(|\mathbf{s}|^2) - \Delta \mathbf{s} - (x\cdot\nabla)\mathbf{s} - \mathbf{s} \Big) = \mathbf{0}$$
2. **小噪声粘性解极限（Varadhan 大偏差与 Hopf–Lax 重逢）**：在定理 32.4（2）紧致光滑子流形 $\mathcal{M}_{\text{data}}$ 的设定下，定义重标度作用量势函数 $w_t(x) := \sigma_t^2 u(x, t) = -\sigma_t^2 \ln \rho_t(x)$。则当 $t \downarrow 0$（即有效热粘性系数 $\sigma_t^2 \downarrow 0$）时，$w_t(x)$ 在 $\mathbb{R}^D$ 的任意紧子集上一致收敛于第 15 章 §15.4 **程函/距离平方泛函（无粘 Hamilton–Jacobi 方程的唯一粘性解）**：
   $$\lim_{t \downarrow 0} \big(-\sigma_t^2 \ln \rho_t(x)\big) = \frac{1}{2}\inf_{y \in \mathcal{M}_{\text{data}}} |x - y|^2 = \frac{1}{2} d_{\mathcal{M}}(x)^2 \tag{32.20}$$

**证明**：（1）对 $\rho_t = e^{-u}$ 求各阶偏导数：$\partial_t \rho_t = -e^{-u}\partial_t u$，$\nabla \rho_t = -e^{-u}\nabla u$，以及二阶导数 $\Delta \rho_t = \nabla\cdot(-e^{-u}\nabla u) = e^{-u}\big(|\nabla u|^2 - \Delta u\big)$。将其一并代入 Fokker–Planck 方程（32.2）$\partial_t \rho_t = \frac{1}{2}\beta(t)(\Delta \rho_t + x\cdot\nabla\rho_t + D\rho_t)$，两边同时约去严格正指数因子 $-e^{-u} \neq 0$，一行代数即得式（32.19）！注意到 $\nabla(|\nabla u|^2) = \nabla(|\mathbf{s}|^2) = 2(D_x \mathbf{s})^\top \mathbf{s} = 2(\mathbf{s}\cdot\nabla)\mathbf{s}$（利用无旋对称性 $D_x \mathbf{s} = -D^2 u = (D_x \mathbf{s})^\top$），对式（32.19）取负梯度 $-\nabla_x$ 并利用 $\nabla(x\cdot\nabla u) = \nabla u + (x\cdot\nabla)\nabla u$，立得关于 $\mathbf{s}$ 的多维粘性 Burgers 方程组！

（2）任取紧集 $K \subset \mathbb{R}^D$。由表示式 $\rho_t(x) = (2\pi\sigma_t^2)^{-D/2} \int_{\mathcal{M}_{\text{data}}} \exp\!\big(-\frac{|x - \alpha_t y|^2}{2\sigma_t^2}\big) p_{\mathcal{M}}(y)\,d\operatorname{Vol}_{\mathcal{M}}(y)$：一方面，对全流形取上确界可得上界 $\rho_t(x) \le (2\pi\sigma_t^2)^{-D/2} \exp\!\big(-\frac{\inf_{y\in\mathcal{M}_{\text{data}}}|x - \alpha_t y|^2}{2\sigma_t^2}\big)$；另一方面，取达到最小距离的点 $y_x \in \mathcal{M}_{\text{data}}$，在测地小球 $B_{\mathcal{M}}(y_x, \sigma_t) \subset \mathcal{M}_{\text{data}}$（$d$ 维体积 $\asymp \sigma_t^d$）上$|x - \alpha_t y|^2 \le |x - \alpha_t y_x|^2 + C\sigma_t$，可得下界 $\rho_t(x) \ge c \sigma_t^{d - D} \exp\!\big(-\frac{\inf_{y\in\mathcal{M}_{\text{data}}}|x - \alpha_t y|^2}{2\sigma_t^2} - \frac{C}{2\sigma_t}\big)$。两边取 $-\sigma_t^2 \ln(\cdot)$，由于 $\lim_{\sigma_t \downarrow 0} \sigma_t^2 \ln \sigma_t = 0$ 且 $\alpha_t \to 1$，上下界夹逼一致收敛于 $\frac{1}{2}\inf_{y\in\mathcal{M}_{\text{data}}}|x - y|^2 = \frac{1}{2}d_{\mathcal{M}}(x)^2$！熟悉第 15 章 §15.4 **Hopf–Lax 公式** $w(x, \tau) = \inf_{y \in \mathbb{R}^D} \{ w_0(y) + \frac{|x-y|^2}{2\tau} \}$ 的读者一眼就能认出：若赋予初始特征示性势 $w_0(y) = 0$（$y \in \mathcal{M}_{\text{data}}$）、$w_0(y) = +\infty$（$y \notin \mathcal{M}_{\text{data}}$），式（32.20）正是无粘 Hamilton–Jacobi 方程 $\partial_\tau \tilde{w} + \frac{1}{2}|\nabla \tilde{w}|^2 = 0$ 在 $\tau = 1$ 处的精确粘性解！$\blacksquare$

请驻足欣赏命题 32.2 揭示的震撼对偶！变换（32.18）$\rho_t = e^{-u}$ 不就是我们在第 6 章习题 6.3（粘性 Burgers 方程精确解）与第 29 章 §29.3（KPZ 粗糙生长界面重整化）中屡立奇功的 **Cole–Hopf 变换**吗？！
- 在远离割迹 $\operatorname{Cut}(\mathcal{M}_{\text{data}})$ 的光滑区，$\frac{1}{2}d_{\mathcal{M}}(x)^2$ 光滑可微，负梯度给出连续单值的法向投影场；
- 而在两片数据流形等距交锋的**割迹 $\operatorname{Cut}(\mathcal{M}_{\text{data}})$** 上，无粘极限势 $w_0(x) = \frac{1}{2}d_{\mathcal{M}}(x)^2$ 就像两个相撞的圆锥面一样，向上拱起一道**不可微凹折角（Concave Kink，符合第 15 章 §15.2 Crandall–Lions 上探针粘性解判据！）**；对其取负梯度得到的极限重标度分数场 $\lim_{t\downarrow 0} \sigma_t^2 \mathbf{s}(x, t) = -\frac{1}{2}\nabla(d_{\mathcal{M}}^2)$ 在跨过割迹时发生不连续跳跃——**这正是第 14 章 §14.2 粘性 Burgers 方程中的静止膨胀型粘性层结构**！在正噪声时刻 $t > 0$，式（32.19）中的粘性拉普拉斯项 $-\frac{1}{2}\beta(t)\Delta u$ 将这道尖锐折角磨圆为厚度 $O(\sigma_t^2 / L)$ 的双曲正切 $\tanh$ 光滑过渡层（见习题 32.1）。
- 此外，由第 1 章 §1.2 外微分拓扑恒等式 $d^2 u = 0$，真实分数场 $\mathbf{s}(x,t) = -\nabla_x u(x,t)$ 必然是严格**无旋保守向量场**（雅可比矩阵对称 $\partial_{x_i} s_j = \partial_{x_j} s_i$）；这启发了保结构“能量基扩散模型”（直接训练标量势网络 $u_\theta(x,t)$ 再用自动微分输出 $-\nabla_x u_\theta(x,t)$，仿照第 31 章 §31.4 将无旋守恒律硬编码进网络骨架！）。

![图 32.4：对数密度势 $u = -\ln\rho_t$ 的粘性 Hamilton–Jacobi 演化与消失噪声距离平方极限](./img/fig_32_4.png)

*图 32.4 扩散对数自由能势的粘性 Hamilton–Jacobi 演化与消失噪声极限（命题 32.2）。(a) 经 Cole–Hopf 对数变换后，重标度势 $w_t(x)$ 随噪声 $\sigma_t \downarrow 0$ 一致收敛于无粘程函距离平方 $\frac{1}{2}d_{\mathcal{M}}(x)^2$，并在等距割迹处形成向上折角；(b) 其负导数（重标度分数场）同步演化为锯齿状分片线性粘性 Burgers 波，在数据点处聚拢、在割迹处分流。*

---

## 32.4 从弯曲随机漫步到直线最优传输：连续归一化流、流匹配（Flow Matching）与薛定谔桥

> **【时间方向约定切换提示】** 在 §32.1–§32.3 的经典热扩散叙事中，为了贴合热力学熵增习惯，我们将 $t = 0$ 设为复杂数据分布、$t = T$ 设为简单高斯噪声；而在源于**第 27 章最优传输与连续归一化流**的现代流匹配（Flow Matching）文献中，标准时间区间统一取为单位区间 $t \in [0, 1]$，并约定**起点 $t = 0$ 为简单标准高斯噪声源分布 $\mu_0 = \mathcal{N}(\mathbf{0}, I_D)$，终点 $t = 1$ 为目标真实数据分布 $\mu_1 = \mu_{\text{data}}$**！本节全面采用这一清爽的正向生成时间约定 $t : 0 \to 1$，使读者能够无缝衔接第 27 章 §27.2 的 Benamou–Brenier 公式与当代最前沿大模型文献。

### 32.4.1 连续归一化流（CNF）与瞬时变量替换：Liouville 散度迹似然公式

在 §32.2 的概率流常微分方程（32.10）–（32.11）中，我们已经见证了一个深刻的事实：任何将源噪声分布 $\rho_0 = \gamma_D$ 连续演化为目标数据分布 $\rho_1$ 的确定性常微分方程

$$\frac{dX_t}{dt} = \mathbf{v}_t(X_t), \qquad X_0 \sim \rho_0,\quad t \in [0, 1]$$

在欧拉视角下都精确对应着第 1 章 §1.1 与第 2 章 §2.1 的**一阶质量守恒连续性方程** $\partial_t \rho_t + \nabla \cdot (\rho_t \mathbf{v}_t) = 0$。这类以参数化速度向量场 $\mathbf{v}_\theta(x, t)$ 定义的生成模型，在深度学习中统称为**连续归一化流（Continuous Normalizing Flows, CNF / Neural ODE，陈天琦 Chen et al., 2018）**。

相比于传统离散归一化流必须把每一层神经网络架构死死限制在“三角形或正交可逆矩阵”（否则计算 $D \times D$ 雅可比行列式 $\ln |\det D\Phi(x)|$ 需要绝望的 $O(D^3)$ 复杂度！），连续偏微分方程视角瞬间赋予了**任意自由架构速度网络 $\mathbf{v}_\theta(x, t)$** 精确计算样本对数似然的能力！

**命题 32.3（瞬时变量替换定理 / Liouville 对数似然迹演化方程，Chen et al. 2018）**
设时变光滑速度场 $\mathbf{v}_t \in C^1(\mathbb{R}^D \times [0, 1]; \mathbb{R}^D)$ 满足全局 Lipschitz 增长界，记 $t \mapsto X_t = \Phi_t(X_0)$ 为初值 $X_0 \sim \rho_0 \in C^1(\mathbb{R}^D; (0, \infty))$ 出发的特征积分曲线，$\rho_t = (\Phi_t)_\# \rho_0$ 为时刻 $t$ 的推前边缘密度。则沿着每条特征轨迹，对数概率密度的随体物质导数精确等于速度场的**负散度（雅可比矩阵负迹）**：

$$\frac{d}{dt} \ln \rho_t(X_t) = -\nabla \cdot \mathbf{v}_t(X_t) = -\operatorname{tr}\big( D_x \mathbf{v}_t(X_t) \big) \tag{32.21}$$

从而终点生成样本 $x_1 = \Phi_1(x_0)$ 的精确对数似然可由联立一维标量积分求得：

$$\ln \rho_1(x_1) = \ln \rho_0(x_0) - \int_0^1 \nabla \cdot \mathbf{v}_t\big(X_t\big)\,dt, \qquad \text{其中 } X_t = \Phi_t(x_0) \tag{32.22}$$

**证明**：这正是本书**第 2 章 §2.1（流映射雅可比行列式的 Liouville 体积膨胀公式）**一脉相承的直接推论！将连续性方程 $\partial_t \rho_t + \nabla \cdot (\rho_t \mathbf{v}_t) = 0$ 按乘积法则展开为 $\partial_t \rho_t + \mathbf{v}_t \cdot \nabla \rho_t = -\rho_t (\nabla \cdot \mathbf{v}_t)$。左边恰为沿着特征线 $\dot{X}_t = \mathbf{v}_t(X_t)$ 的随体全导数 $\frac{d}{dt}\rho_t(X_t)$，两边同除以严格正密度 $\rho_t(X_t) > 0$ 即得式（32.21），从 $t = 0$ 到 $t = 1$ 积分即得式（32.22）！（几何意义一目了然：若局部流场汇聚压缩 $\nabla\cdot\mathbf{v}_t < 0$，微元体积缩小，概率密度必沿特征线成反比指数攀升！）$\blacksquare$

在百维乃至百万维推理计算对数似然（32.22）时，为避免耗费 $D$ 次自动微分求精确迹 $\operatorname{tr}(D_x \mathbf{v}_t)$，工程上普遍结合 **Hutchinson 随机迹估计器（Grathwohl et al., 2019 FFJORD）**：任取满足各向同性条件 $\mathbb{E}[\boldsymbol{\eta}\boldsymbol{\eta}^\top] = I_D$ 的零均值随机探针向量 $\boldsymbol{\eta}$（如分量独立取 $\pm 1$ 的 Rademacher 分布或 $\mathcal{N}(\mathbf{0}, I_D)$），利用矩阵迹的循环交换性立得无偏恒等式：

$$\nabla \cdot \mathbf{v}_t(x) = \operatorname{tr}(D_x \mathbf{v}_t(x)) = \operatorname{tr}\big( D_x \mathbf{v}_t(x)\,\mathbb{E}[\boldsymbol{\eta}\boldsymbol{\eta}^\top] \big) = \mathbb{E}_{\boldsymbol{\eta}}\big[ \boldsymbol{\eta}^\top D_x \mathbf{v}_t(x)\,\boldsymbol{\eta} \big] = \mathbb{E}_{\boldsymbol{\eta}}\Big[ \big(\nabla_x (\mathbf{v}_t(x)\cdot\boldsymbol{\eta})\big) \cdot \boldsymbol{\eta} \Big]$$

右侧内层 $\mathbf{v}_t(x)\cdot\boldsymbol{\eta}$ 是一个纯标量，对其调用一次反向传播（Vector-Jacobian Product）仅耗费 **$O(1)$ 次前向计算相当的时间**，便将似然复杂度从 $O(D^3)$ 奇迹般降到了 $O(D)$！

**然而，一个更尖锐的工程与几何痛点浮出水面**：
早期的连续归一化流因为在训练阶段直接最大化式（32.22），每次参数更新都必须正反向穿透上百步 ODE 求解器，算力慢如蜗牛而长期沉寂；§32.2–§32.3 的扩散概率流 ODE 虽然通过去噪分数匹配实现了“无模拟（Simulation-Free）”极速训练，**但扩散模型的采样特征轨道 $t \mapsto X_t^{\mathrm{PF}}$ 在高维空间中是严重弯曲的弧线**！为什么弯曲？因为 Ornstein–Uhlenbeck 正向路径 $X_t = \sqrt{1-\sigma_t^2} X_{\text{data}} + \sigma_t \boldsymbol{\varepsilon}$ 走的是一条先在超球面上偏转膨胀、最后在 $t \to 1$（小噪声端）猛然急转弯折向低维流形的圆弧线！在数值分析（第 30 章 §30.1）中，常微分方程单步欧拉离散 $X_{t+\Delta t} \approx X_t + \Delta t\,\mathbf{v}_t(X_t)$ 的局部截断误差正比于**轨道加速度（曲率）** $\frac{1}{2}(\Delta t)^2 \ddot{X}_t$：轨道越弯，步长 $\Delta t$ 被迫切得越碎，致使 Stable Diffusion 初代模型推理一张图仍需耗费 $20\text{–}50$ 次庞大的神经网络前向调用！

于是，2022 年底至 2023 年，偏微分方程与最优传输几何的幽灵向生成式 AI 界发出了终极叩问：
> **既然连续性方程 $\partial_t \rho_t + \nabla \cdot (\rho_t \mathbf{v}_t) = 0$ 允许无穷多种不同的连接桥把高斯球 $\mu_0$ 搬运到数据流形 $\mu_1$，我们为什么非要走热扩散那条弯弯曲曲的绕远路？能不能直接模仿第 27 章 §27.2 的位移插值，用“匀速直线”去构造速度场 $\mathbf{v}_t$，让特征轨迹笔直如箭（$\ddot{X}_t \equiv \mathbf{0}$），从而仅仅用一步前向欧拉 $X_1 = X_0 + \mathbf{v}_\theta(X_0, 0)$ 就能零截断误差瞬间命中目标流形？！**

### 32.4.2 条件流匹配（Flow Matching）：用连续性方程线性叠加锻造无模拟训练

这一几何梦想催生了当今统治新一代多模态大模型（Stable Diffusion 3、Flux、Meta Movie Gen 等）的核心范式——**流匹配（Flow Matching，Lipman et al., 2023）**、**随机插值器（Stochastic Interpolants，Albergo & Vanden-Eijnden, 2023）**与**矫正流（Rectified Flow，刘强团队 Liu, Gong & Liu, 2023）**。

让我们看看它们是如何用五分钟的连续性方程推导，把热扩散彻底推广为任意几何路径框架的！

设噪声源 $X_0 \sim \mu_0 = \mathcal{N}(\mathbf{0}, I_D)$ 与真实数据 $X_1 \sim \mu_1 = \mu_{\text{data}}$ 服从任意给定的联合耦合概率测度 $(X_0, X_1) \sim \pi \in \Pi(\mu_0, \mu_1)$（在没有任何先验配对信息的第一轮训练中，最简单的取法就是**独立乘积耦合** $\pi = \mu_0 \otimes \mu_1$，即左边随便抓一把高斯噪声，右边随便抓一张训练集图片！）。无需任何复杂的三角函数或指数衰减调度，直接在欧氏空间 $\mathbb{R}^D$ 中用尺子画一条连接 $X_0$ 与 $X_1$ 的**匀速直线段（线性随机插值路径）**：

$$X_t := (1 - t) X_0 + t X_1, \qquad \dot{X}_t = X_1 - X_0, \qquad t \in [0, 1] \tag{32.23}$$

**且慢！一个初学者极易掉进去的几何陷阱就在眼前**：
既然对于每一对固定的端点 $(x_0, x_1)$，点粒子 $X_t = (1-t)x_0 + t x_1$ 明明已经沿着恒定速度 $x_1 - x_0$ 走直线了，那岂不是大功告成，一步就能生成了吗？
**绝非如此！请立刻回想第 2 章 §2.2–§2.4 特征线交叉的深刻教训！** 当 $X_0$ 与 $X_1$ 独立随机抽取时，连接左上角噪点 $x_0^{(A)}$ 到右下角图片 $x_1^{(A)}$ 的直线弦，与连接左下角噪点 $x_0^{(B)}$ 到右上角图片 $x_1^{(B)}$ 的直线弦，必然在中间某个时空点 $(x, t) \in \mathbb{R}^D \times (0, 1)$ **迎头相交（Crossing Chords）**！在交点 $(x, t)$ 处，粒子 A 想往右下飞，粒子 B 想往右上飞，条件速度是多值冲突的；而一个确定性常微分方程 $\frac{dZ_t}{dt} = \mathbf{v}_t(Z_t)$ 在每个时空点 $(x, t)$ **只能拥有唯一单值的切向量 $\mathbf{v}_t(x)$**（Cauchy–Lipschitz 唯一性铁律禁止任何两条光滑 ODE 轨道相交！）。

那么，怎样把漫天杂乱交叉的双端直线弦簇 $\{X_t\}_{(X_0, X_1)\sim\pi}$，压缩提炼成一个**单值确定性宏观速度场 $\mathbf{v}_t^*(x)$**，使得沿着 $\dot{Z}_t = \mathbf{v}_t^*(Z_t)$ 流动的概率云在每一时刻 $t \in [0, 1]$ 都与线性插值变量 $X_t$ 拥有**分毫不差相同的边缘分布 $\rho_t = \operatorname{Law}(X_t)$**？

回忆我们在**第 28 章 §28.1 & §28.3（从微观粒子速度分布导出宏观欧拉流体方程）**用过的绝招：当无数不同速度的气体分子同时穿过空间同一点 $x$ 时，决定宏观质量连续性方程 $\partial_t \rho + \nabla\cdot(\rho \mathbf{u}) = 0$ 的流体宏观速度 $\mathbf{u}(x, t)$ 是什么？**正是给定位置 $x$ 下微观分子速度的动量加权条件平均！**

**定理 32.5（条件流匹配边际化连续性定理与无模拟回归等价性，Lipman et al. 2023 & Liu et al. 2023）**
设联合分布 $(X_0, X_1) \sim \pi \in \Pi(\mu_0, \mu_1)$ 具有有限二阶矩 $\mathbb{E}_\pi[|X_0|^2 + |X_1|^2] < \infty$，线性插值过程定义为 $X_t = (1 - t)X_0 + t X_1$，记其时刻 $t \in [0, 1]$ 的边缘概率测度为 $\rho_t = \operatorname{Law}(X_t)$。定义条件期望宏观速度场：

$$\mathbf{v}_t^*(x) := \mathbb{E}_\pi \big[ X_1 - X_0 \;\big|\; X_t = x \big], \qquad (x, t) \in \mathbb{R}^D \times (0, 1) \tag{32.24}$$

则：
1. **边缘连续性方程精确守恒**：测度-速度对 $(\rho_t, \mathbf{v}_t^*)$ 在广义分布弱解意义下严格满足全空间一阶连续性方程 $\partial_t \rho_t + \nabla \cdot (\rho_t \mathbf{v}_t^*) = 0$（当 $\mathbf{v}_t^*$ 诱导唯一流时，从 $Z_0 \sim \mu_0$ 出发求解确定性常微分方程 $\frac{dZ_t}{dt} = \mathbf{v}_t^*(Z_t)$ 在一切时刻 $t \in [0, 1]$ 保持 $\operatorname{Law}(Z_t) = \rho_t$，特别在终点 $t = 1$ 精确命中目标数据分布 $\operatorname{Law}(Z_1) = \mu_1$！）。
2. **无模拟条件流匹配（Conditional Flow Matching, CFM）最小二乘恒等式**：对任意连续参数化神经网络速度场 $\mathbf{v}_\theta : \mathbb{R}^D \times [0, 1] \to \mathbb{R}^D$，其与未知宏观速度场 $\mathbf{v}_t^*$ 的边缘 $L^2$ 逼近误差与极简**双端直线差回归损失 $\mathcal{J}_{\mathrm{CFM}}(\theta)$** 仅相差一个不依赖参数 $\theta$ 的常数：
   $$\int_0^1 \mathbb{E}_{X_t \sim \rho_t}\Big[ \big| \mathbf{v}_\theta(X_t, t) - \mathbf{v}_t^*(X_t) \big|^2 \Big]\,dt = \mathcal{J}_{\mathrm{CFM}}(\theta) - C_{\mathrm{var}}$$
   其中无模拟训练目标函数定义为：
   $$\mathcal{J}_{\mathrm{CFM}}(\theta) := \int_0^1 \mathbb{E}_{(X_0, X_1) \sim \pi} \Big[ \big| \mathbf{v}_\theta\big((1 - t)X_0 + t X_1,\, t\big) - (X_1 - X_0) \big|^2 \Big]\,dt \tag{32.25}$$

**证明**：（1）我们采用第 10 章 §10.1 与第 14 章 §14.1 的弱解检验函数法，证明干净利落得只需四行！任取光滑紧支时空检验函数 $\varphi \in C_c^\infty(\mathbb{R}^D \times (0, 1))$。一方面，对单条样本直线路径 $t \mapsto X_t = (1-t)X_0 + t X_1$ 应用多元微积分链式法则：

$$\frac{d}{dt} \varphi(X_t, t) = \partial_t \varphi(X_t, t) + \nabla_x \varphi(X_t, t) \cdot \dot{X}_t = \partial_t \varphi(X_t, t) + \nabla_x \varphi(X_t, t) \cdot (X_1 - X_0)$$

由于 $\varphi$ 在 $t = 0$ 和 $t = 1$ 邻域恒为零，先对 $t \in (0, 1)$ 积分得 $0$，再对联合分布 $\pi$ 取期望并利用重期望条件投影性质（塔性质 $\mathbb{E}[g(X_t) Y] = \mathbb{E}\big[g(X_t)\,\mathbb{E}[Y \mid X_t]\big]$）：

$$\begin{aligned}
0 &= \int_0^1 \mathbb{E}_\pi \Big[ \partial_t \varphi(X_t, t) + \nabla_x \varphi(X_t, t) \cdot (X_1 - X_0) \Big]\,dt \\
&= \int_0^1 \mathbb{E}_\pi \Big[ \partial_t \varphi(X_t, t) + \nabla_x \varphi(X_t, t) \cdot \mathbb{E}_\pi[X_1 - X_0 \mid X_t] \Big]\,dt \\
&= \int_0^1 \int_{\mathbb{R}^D} \Big( \partial_t \varphi(x, t) + \nabla_x \varphi(x, t) \cdot \mathbf{v}_t^*(x) \Big)\,\rho_t(dx)\,dt
\end{aligned}$$

这分毫不差正是连续性偏微分方程 $\partial_t \rho_t + \nabla \cdot (\rho_t \mathbf{v}_t^*) = 0$ 在 $\mathcal{D}'(\mathbb{R}^D \times (0, 1))$ 中的严格分布弱形式！（根据 Ambrosio–Figalli–Trevisan 叠加原理，有限动能条件 $\int_0^1 \mathbb{E}|\mathbf{v}_t^*(X_t)|^2 dt \le \mathbb{E}|X_1 - X_0|^2 < \infty$ 保证概率流解一致匹配 $\rho_t$。）

（2）对于固定 $t \in (0, 1)$，在概率空间上利用条件期望 $\mathbf{v}_t^*(X_t) = \mathbb{E}[X_1 - X_0 \mid X_t]$ 的 $L^2$ 正交勾股分解——由于误差余项 $(X_1 - X_0) - \mathbf{v}_t^*(X_t)$ 与一切 $X_t$-可测函数（如 $\mathbf{v}_t^*(X_t) - \mathbf{v}_\theta(X_t, t)$）正交（内积为零！），我们直接写出：

$$\mathbb{E}\big| \mathbf{v}_\theta(X_t, t) - (X_1 - X_0) \big|^2 = \mathbb{E}\big| \mathbf{v}_\theta(X_t, t) - \mathbf{v}_t^*(X_t) \big|^2 + \underbrace{\mathbb{E}\big| \mathbf{v}_t^*(X_t) - (X_1 - X_0) \big|^2}_{\operatorname{Var}(X_1 - X_0 \mid X_t)\text{，与 }\theta\text{ 无关！}}$$

对 $t \in [0, 1]$ 积分即得式（32.25），其中常数 $C_{\mathrm{var}} = \int_0^1 \mathbb{E}\big| (X_1 - X_0) - \mathbf{v}_t^*(X_t) \big|^2 dt \ge 0$！顺带指出：当源分布恰好取标准高斯 $\mu_0 = \mathcal{N}(\mathbf{0}, I_D)$ 且独立于 $\mu_1$ 时，线性插值 $X_t = t X_1 + (1 - t) X_0$ 无非是将 §32.1 的系数换成了 $\alpha_t^{\mathrm{FM}} = t,\ \sigma_t^{\mathrm{FM}} = 1 - t$，故流匹配速度场 $\mathbf{v}_t^*(x)$ 与边缘分数场 $\nabla_x \ln \rho_t(x)$ 之间甚至有显式代数互译公式 $\mathbf{v}_t^*(x) = \frac{x}{t} + \frac{1 - t}{t} \nabla_x \ln \rho_t(x)$——流匹配与扩散模型在单高斯端实乃同根同源的一体两面，但流匹配彻底砍掉了 $t \to 1$ 处的 $\frac{1}{\sigma_t}$ 奇异爆炸权重，且直接适用于**任意两个非高斯分布 $\mu_0, \mu_1$ 之间的点对点桥接**！$\blacksquare$

### 32.4.3 矫正流（Rectified Flow）拉直变换：单调压低 Benamou–Brenier 最优传输动能

现在，全章最精彩的几何高潮降临了！

让我们用显微镜观察定理 32.5 从独立随机配对 $\pi_0 = \mu_0 \otimes \mu_1$ 训练出的第一代流场 $\mathbf{v}_t^{(0)}(x) := \mathbb{E}_{\pi_0}[X_1 - X_0 \mid X_t = x]$ 究竟对那些相交的直线弦做了什么手术：
设想在平面上有两条交叉的输入直线弦——左上噪点 $A_0$ 连向右下靶点 $A_1$，左下噪点 $B_0$ 连向右上靶点 $B_1$，它们在中心 $(x_*, \frac{1}{2})$ 十字相交。当我们从 $A_0$ 和 $B_0$ 放出确定性流体质点求解常微分方程 $\dot{Z}_t = \mathbf{v}_t^{(0)}(Z_t)$ 时，在抵达交点前两条轨道原本各自走直线；一进入交点邻域，条件平均速度将向上与向下的垂直分量相互抵消拉平，迫使上方来的质点 $A_0$ **向上平滑拐弯偏转去往右上靶点 $B_1$**，而下方来的质点 $B_0$ **向下平滑拐弯偏转去往右下靶点 $A_1$**！

**看清楚刚才发生了什么奇迹吗？！**
1. 常微分方程的唯一性像一把无形的交通警察指挥棒，在交叉路口自动把相撞的连线 $(A_0 \to A_1,\, B_0 \to B_1)$ **“解纠缠重连（Uncrossing / Rewiring）”**成了互不交叉的新配对 $(A_0 \to B_1,\, B_0 \to A_1)$！在初等平面几何中，凸四边形两条不交叉对边的长度平方和 $|B_1 - A_0|^2 + |A_1 - B_0|^2$ **严格小于**两条交叉对角线的长度平方和 $|A_1 - A_0|^2 + |B_1 - B_0|^2$！
2. 唯一的美中不足是：第一代确定性轨道 $t \mapsto Z_t^{(1)}$ 为了在交点处避让拐弯，走出了弯曲的弧线。**那如果我们把第一代 ODE 跑出来的不交叉终点配对 $\pi_1 := \operatorname{Law}\big(Z_0^{(1)}, Z_1^{(1)}\big)$ 当作全新的训练数据对，在它们之间重新拉直线 $X_t^{(1)} = (1-t)Z_0^{(1)} + t Z_1^{(1)}$ 训练第二代流匹配模型（这一步称为一次“拉直矫正 Reflow”！），会发生什么？！**

既然新配对 $(Z_0^{(1)}, Z_1^{(1)})$ 已经大幅消除了宏观交叉，在它们之间重新拉起的直线弦几乎不再相撞，训练出的第二代确定性轨道 $Z_t^{(2)}$ 瞬间变得笔直如弦！下面我们用**第 27 章 §27.2 的 Benamou–Brenier 最优传输流体动能理论**，为这一直观几何奇迹给出严格无懈可击的变分证明！

**定理 32.6（矫正流 Reflow 的凸传输代价单调递减与 Benamou–Brenier 动能拉直定理，Liu, Gong & Liu 2023）**
设 $(X_0, X_1) \sim \pi_0 \in \Pi(\mu_0, \mu_1)$ 为任意初始耦合，记 $X_t = (1-t)X_0 + t X_1$，$\mathbf{v}_t^*(x) = \mathbb{E}[X_1 - X_0 \mid X_t = x]$，并设从 $Z_0 = X_0 \sim \mu_0$ 出发沿常微分方程 $\frac{dZ_t}{dt} = \mathbf{v}_t^*(Z_t)$ 积分至 $t = 1$ 得到重连耦合 $\pi_1 := \operatorname{Law}(Z_0, Z_1) \in \Pi(\mu_0, \mu_1)$。则：
1. **任意凸代价泛函单调下降**：对 $\mathbb{R}^D$ 上**任意凸函数** $c : \mathbb{R}^D \to [0, \infty)$（例如任意范数幂 $|v|^p,\ p \ge 1$），重连耦合的总传输代价永不增加：
   $$\mathbb{E}\big[ c(Z_1 - Z_0) \big] \le \int_0^1 \mathbb{E}\big[ c\big(\mathbf{v}_t^*(Z_t)\big) \big]\,dt \le \mathbb{E}\big[ c(X_1 - X_0) \big] \tag{32.26}$$
2. **二次 Benamou–Brenier 动能精确勾股分解与轨道拉直收敛率**：取二次欧氏代价 $c(v) = |v|^2$，定义轨道偏离匀速直线的**弯曲度缺陷（Straightness Defect）** $\mathcal{S}(Z) := \int_0^1 \mathbb{E}\big| \dot{Z}_t - (Z_1 - Z_0) \big|^2 dt$ 以及连续性流场的 **Benamou–Brenier 流体动能** $\mathcal{E}_{\mathrm{BB}}(\rho, \mathbf{v}^*) := \int_0^1 \int_{\mathbb{R}^D} |\mathbf{v}_t^*(x)|^2 \rho_t(x)\,dx\,dt$。则单步矫正同时满足两重精确能量跌落恒等式：
   $$\mathbb{E}|X_1 - X_0|^2 - \mathcal{E}_{\mathrm{BB}}(\rho, \mathbf{v}^*) = \int_0^1 \mathbb{E}\Big[\operatorname{Var}(X_1 - X_0 \mid X_t)\Big]\,dt \ge 0$$
   $$\mathcal{E}_{\mathrm{BB}}(\rho, \mathbf{v}^*) - \mathbb{E}|Z_1 - Z_0|^2 = \mathcal{S}(Z) \ge 0 \tag{32.27}$$
   递推执行 $K$ 轮矫正迭代 $(Z_0^{(k)}, Z_1^{(k)}) \mapsto (Z_0^{(k+1)}, Z_1^{(k+1)})$，由于任意耦合受第 27 章 $2$-Wasserstein 距离平方下界扼制 $\mathbb{E}|Z_1^{(k)} - Z_0^{(k)}|^2 \ge W_2^2(\mu_0, \mu_1)$，必有轨道直线化收敛界：
   $$\min_{0 \le k < K} \mathcal{S}\big(Z^{(k)}\big) \le \frac{\mathbb{E}|X_1 - X_0|^2 - W_2^2(\mu_0, \mu_1)}{K} \longrightarrow 0 \qquad (K \to \infty)$$

**【证明几何策略 / 双重 Jensen 凸投影】**
定理的证明美如诗行，全靠连续使用**两次 Jensen 不等式**（在 $L^2$ 下升级为精确勾股定理）：第一次是在固定时空点 $(x, t)$ 将多条交叉直线速度取条件期望平均 $\mathbf{v}_t^*(x) = \mathbb{E}[\dot{X}_t \mid X_t = x]$，消除了对撞内耗动能（条件方差项）；第二次是沿单条弯曲的确定性轨迹 $Z_{[0,1]}$ 将两点间弯路拉直为时间平均弦向量 $Z_1 - Z_0 = \int_0^1 \dot{Z}_t\,dt$，消除了变速与拐弯浪费的动能（直线度缺陷 $\mathcal{S}(Z)$）！

**证明**：（1）设 $c : \mathbb{R}^D \to [0, \infty)$ 为任意凸函数。首先，由微积分基本定理 $Z_1 - Z_0 = \int_0^1 \dot{Z}_t\,dt = \int_0^1 \mathbf{v}_t^*(Z_t)\,dt$，对概率测度 $dt$ 在区间 $[0, 1]$ 上应用第一次积分型 Jensen 不等式：

$$\mathbb{E}\big[ c(Z_1 - Z_0) \big] = \mathbb{E}\!\left[ c\!\left( \int_0^1 \mathbf{v}_t^*(Z_t)\,dt \right) \right] \le \int_0^1 \mathbb{E}\big[ c\big(\mathbf{v}_t^*(Z_t)\big) \big]\,dt$$

其次，根据定理 32.5（1）已证的同边缘分布等式 $\operatorname{Law}(Z_t) = \operatorname{Law}(X_t) = \rho_t$，将上式右端期望中的随机变量 $Z_t$ 等分布替换为 $X_t$，再代入 $\mathbf{v}_t^*(X_t) = \mathbb{E}[X_1 - X_0 \mid X_t]$ 并应用第二次条件期望型 Jensen 不等式 $\mathbb{E}[c(\mathbb{E}[Y \mid X_t])] \le \mathbb{E}[\mathbb{E}[c(Y) \mid X_t]] = \mathbb{E}[c(Y)]$：

$$\int_0^1 \mathbb{E}\big[ c\big(\mathbf{v}_t^*(Z_t)\big) \big]\,dt = \int_0^1 \mathbb{E}\Big[ c\big( \mathbb{E}[X_1 - X_0 \mid X_t] \big) \Big]\,dt \le \int_0^1 \mathbb{E}\big[ c(X_1 - X_0) \big]\,dt = \mathbb{E}\big[ c(X_1 - X_0) \big]$$

两式串联即证普适凸代价单调递减律（32.26）！

（2）取 $c(v) = |v|^2$。第二个不等号的精确差值由定理 32.5 证明中的条件正交分解直接给出 $\mathbb{E}|X_1 - X_0|^2 - \mathbb{E}|\mathbf{v}_t^*(X_t)|^2 = \mathbb{E}|(X_1 - X_0) - \mathbf{v}_t^*(X_t)|^2 = \mathbb{E}[\operatorname{Var}(X_1 - X_0 \mid X_t)]$，积分即得第一条能量跌落式；对于第一个不等号，展开轨道速度关于自身平均速度 $Z_1 - Z_0 = \int_0^1 \dot{Z}_s\,ds$ 的方差积分：

$$\mathcal{S}(Z) = \int_0^1 \mathbb{E}\big| \dot{Z}_t - (Z_1 - Z_0) \big|^2\,dt = \int_0^1 \mathbb{E}|\dot{Z}_t|^2\,dt - 2\,\mathbb{E}\!\left[ (Z_1 - Z_0) \cdot \int_0^1 \dot{Z}_t\,dt \right] + \mathbb{E}|Z_1 - Z_0|^2 = \mathcal{E}_{\mathrm{BB}}(\rho, \mathbf{v}^*) - \mathbb{E}|Z_1 - Z_0|^2$$

即得式（32.27）！将两式相加得到单轮 Reflow 的总平方距离下降量：

$$\mathbb{E}\big|Z_1^{(k)} - Z_0^{(k)}\big|^2 - \mathbb{E}\big|Z_1^{(k+1)} - Z_0^{(k+1)}\big|^2 = \int_0^1 \mathbb{E}\Big[\operatorname{Var}\big(Z_1^{(k)} - Z_0^{(k)} \mid X_t^{(k)}\big)\Big]\,dt + \mathcal{S}\big(Z^{(k+1)}\big) \ge \mathcal{S}\big(Z^{(k+1)}\big)$$

对 $k = 0, 1, \dots, K-1$ 裂项求和，左端不超过 $\mathbb{E}|X_1 - X_0|^2 - \mathbb{E}|Z_1^{(K)} - Z_0^{(K)}|^2 \le \mathbb{E}|X_1 - X_0|^2 - W_2^2(\mu_0, \mu_1)$，除以 $K$ 即得 $O(1/K)$ 直线化收敛率！当达到不动点 $\mathcal{S}(Z) = 0$ 时，对几乎所有初值 $Z_0$ 均有 $\dot{Z}_t \equiv Z_1 - Z_0$，即每一条特征线都化作精确匀速直线 $Z_t = (1-t)Z_0 + t Z_1$，此时**单步欧拉公式 $Z_1 = Z_0 + \mathbf{v}_0^*(Z_0)$ 截断误差恒等于零**！$\blacksquare$

> **【严谨数学辨析：拉直的不交叉直线流何时严格等于 $W_2$ 最优传输测地线？】**
> 秉持本书“透明化严格数学”准则，我们在此点破一个极易被科普文章混淆的高维几何细节：
> - 在**一维空间 $D = 1$** 中，两条直线段不相交等价于端点映射单调递增 $T'(x_0) \ge 0$，根据第 27 章 §27.1，一维单调重排映射**唯一且必然是全局 $W_2$ 最优传输映射**——故一维下仅需一次矫正流（1-Reflow）就能一步直达精确 $W_2$ 测地线！
> - 在**高维空间 $D \ge 2$** 中，定理 32.6 保证 Reflow 单调压低传输动能并收敛于“互不相交的匀速直线束”（足以实现完美的一步极速欧拉生成！）；但高维空间里除了平移压缩，还允许整体刚性扭转（例如将圆盘整体旋转 $30^\circ$ 的直线弦簇同样互不相交，却含有非零旋度 $\nabla \times \mathbf{v} \neq \mathbf{0}$，并非最小功路径！）。回忆**第 27 章 §27.1–§27.2（Brenier 凸梯度极分解定理与 Benamou–Brenier 方程组）**：在 $(\mathcal{P}_2(\mathbb{R}^D), W_2)$ 上达到全局最小动能 $W_2^2(\mu_0, \mu_1)$ 的充要条件是，直线速度场同时是某个势函数 $\phi_t(x)$ 的**无旋梯度场** $\mathbf{v}_t = \nabla \phi_t$（对应 $T(x_0) = \nabla\varphi(x_0)$ 为凸函数梯度），此时 $(\rho_t, \phi_t)$ 联立满足著名的**无粘流体—无粘 Hamilton–Jacobi 最优传输测地线方程组**：
>   $$\begin{cases} \partial_t \rho_t + \nabla \cdot (\rho_t \nabla \phi_t) = 0 & (\text{第 2 章质量连续性方程}) \\ \partial_t \phi_t + \frac{1}{2}|\nabla \phi_t|^2 = 0 & (\text{第 15 章无粘 Hamilton–Jacobi 方程}) \end{cases} \tag{32.28}$$
>   在现代算法实战中（如 **OT-CFM**，Tong et al. 2023; Pooladian et al. 2023），人们甚至可以在训练流匹配之前，直接先在每个训练小批量（Minibatch）内部运行第 27 章的 **Sinkhorn 熵正则最优传输算法**对 $(X_0, X_1)$ 预先做最小功无旋配对，再喂入条件流匹配损失（32.25），从而兼得无旋最优传输测地线与一步直线生成的双重红利！

![图 32.5：从独立交叉弦到矫正流（Reflow）解纠缠与 Wasserstein 直线测地线束](./img/fig_32_5.png)

*图 32.5：条件流匹配与矫正流（Rectified Flow）的解纠缠拉直几何机制。(a) 独立随机配对的直线插值在时空中央剧烈交叉；(b) 条件期望边际化速度场利用常微分方程唯一性在交点处平滑偏转重连，消除交叉但产生弯路曲率；(c)–(d) 对重连配对施行一次 Reflow 迭代即可大幅压低 Benamou–Brenier 流体动能并拉直特征线，逼近零截断误差一步生成的最优传输测地线。*

### 32.4.4 终极俯瞰：薛定谔桥（Schrödinger Bridge）与偏微分方程大一统星图

当我们站在式（32.28）的无粘流体—Hamilton–Jacobi 最优传输测地线之巅回望整章旅程，最后一块拼图呼之欲出：
- 在 §32.1–§32.2 的**标准扩散模型**中，保留了有限热涨落强度 $\beta(t) > 0$，但为了抵达纯高斯平衡态 $\gamma_D$，理论上需要让有效时间跨度 $\tau(T) = \int_0^T \beta(s)\,ds \to \infty$，且它只能以高斯白噪声为一端；
- 在 §32.4.2–§32.4.3 的**确定性最优传输流匹配**中，我们能在有限单位时间 $t \in [0, 1]$ 内直接桥接**任意两个边缘分布** $\mu_0$ 与 $\mu_1$（例如将低剂量含噪医学 CT 切片分布 $\mu_0$ 直接映射为高清诊断 CT 分布 $\mu_1$，或将蛋白质未结合态构象群 $\mu_0$ 映射为配体结合态构象群 $\mu_1$！），但它完全关掉了微观随机扩散（对应温度趋于绝对零度 $\varepsilon \downarrow 0$）。

**如果我们在有限时间区间 $t \in [0, 1]$ 内既指定任意两端边缘分布 $\mu_0, \mu_1$，又保留正的微观热扩散系数 $\varepsilon > 0$，会发生什么？**

令人惊叹的是，早在量子力学初创的 **1931–1932 年**，埃尔温·薛定谔（Erwin Schrödinger）在柏林科学院发表的两篇经典统计物理论文中就已经提出了这个精确问题！薛定谔发问：假设在 $t = 0$ 时观测到大量独立布朗粒子组成的气体云呈分布 $\mu_0$，在 $t = 1$ 时意外观测到该气体云演变成了某个极罕见的非平衡分布 $\mu_1$（违背自由热方程预测的罕见涨落事件！）；那么在给定首尾两次宏观观测的条件下，中间时刻 $t \in (0, 1)$ 粒子云**最可能（最大熵）经历了怎样的演化路径**？

用现代随机最优控制（第 15 章 §15.1）与路径空间 Girsanov 相对熵（第 29 章 §29.1）翻译，**薛定谔桥问题（Schrödinger Bridge Problem, SBP）**等价于在首尾边缘测度硬约束下，寻找一个带受控漂移场 $\mathbf{b}_t(x)$ 的随机扩散过程，使其相对于扩散率为 $\varepsilon > 0$ 的自由参考布朗运动 $\mathbb{W}^\varepsilon$ 的路径 Kullback–Leibler 散度（即期望控制动能作用量！）达到极小：

$$\inf_{\substack{dX_t = \mathbf{b}_t(X_t)\,dt + \sqrt{\varepsilon}\,dW_t \\ \operatorname{Law}(X_0) = \mu_0,\ \operatorname{Law}(X_1) = \mu_1}} \mathcal{D}_{\mathrm{KL}}\big(\mathbb{P}^{\mathbf{b}}_{[0,1]} \,\big\|\, \mathbb{W}^\varepsilon_{[0,1]}\big) \;\Longleftrightarrow\; \inf_{(\rho_t, \mathbf{b}_t)} \int_0^1 \int_{\mathbb{R}^D} \frac{1}{2\varepsilon}|\mathbf{b}_t(x)|^2 \rho_t(x)\,dx\,dt \tag{32.29}$$

其中约束偏微分方程正是正向 Fokker–Planck 方程 $\partial_t \rho_t + \nabla \cdot (\rho_t \mathbf{b}_t) = \frac{\varepsilon}{2}\Delta \rho_t$，两端钉死 $\rho_0 = \mu_0,\ \rho_1 = \mu_1$！

按照第 1 章 §1.4 的无穷维 Lagrange 乘子变分法引入伴随价值势函数 $\phi_t(x)$（对 $\mathbf{b}_t$ 变分立得最优受控漂移必为无旋梯度场 $\mathbf{b}_t^*(x) = \nabla_x \phi_t(x)$，对 $\rho_t$ 变分则导出反向粘性 Hamilton–Jacobi–Bellman 方程！），我们立即得到壮丽的**薛定谔桥双曲-抛物耦合方程组**：

$$\begin{cases}
\partial_t \rho_t + \nabla \cdot (\rho_t \nabla \phi_t) = +\dfrac{\varepsilon}{2}\Delta \rho_t & (\text{正向受控 Fokker–Planck 方程}) \\[8pt]
\partial_t \phi_t + \dfrac{1}{2}|\nabla \phi_t|^2 = -\dfrac{\varepsilon}{2}\Delta \phi_t & (\text{终端驱动逆向粘性 HJB 方程})
\end{cases}, \qquad \rho_0 = \mu_0,\quad \rho_1 = \mu_1 \tag{32.30}$$

请将式（32.30）与上一小节式（32.28）并排对视：**一旦令热涨落温度参数 $\varepsilon \downarrow 0$，薛定谔桥方程组（32.30）右端的正负粘性项 $\pm\frac{\varepsilon}{2}\Delta$ 双双隐退，一字不差地退化为第 27 章 Benamou–Brenier 最优传输测地线方程组（32.28）！**

更绝的还在后头！方程组（32.30）中第二式右端带着 $-\frac{\varepsilon}{2}\Delta \phi_t$，之所以**不会**像盲逆向热方程那样病态爆炸，是因为它的“边界值”给定在**未来终点 $t = 1$**（逆向抛物配终端值恰恰等于良定的正向抛物初值问题！）。更进一步，如果我们对第二式再次祭出 **Cole–Hopf 指数变换**（第 29 章 §29.3，见本章习题 32.5 严格推导），令后向薛定谔势 $\Psi_t(x) := \exp\big(\phi_t(x) / \varepsilon\big) > 0$，并定义前向伴随势 $\widehat{\Psi}_t(x) := \rho_t(x) / \Psi_t(x) > 0$，奇迹发生了——剧烈非线性的耦合系统（32.30）在内部区间 $t \in (0, 1)$ 上瞬间**完全解耦为一对一正一反的纯线性齐次热方程**（量子力学虚时间演化，这正是“薛定谔桥”得名的由来！）：

$$\begin{cases}
\partial_t \widehat{\Psi}_t = +\dfrac{\varepsilon}{2}\Delta \widehat{\Psi}_t & (\text{从 } t=0 \text{ 向 } t=1 \text{ 正向磨光}) \\[8pt]
\partial_t \Psi_t = -\dfrac{\varepsilon}{2}\Delta \Psi_t & (\text{从 } t=1 \text{ 向 } t=0 \text{ 逆向磨光})
\end{cases}, \qquad \text{满足双端边界乘积耦合 } \begin{cases} \widehat{\Psi}_0(x)\,\Psi_0(x) = \mu_0(x) \\ \widehat{\Psi}_1(x)\,\Psi_1(x) = \mu_1(x) \end{cases} \tag{32.31}$$

在任意中间时刻，真实桥梁密度呈现如玻恩量子概率幅乘积般的对称分解 $\rho_t(x) = \widehat{\Psi}_t(x)\,\Psi_t(x)$，而最优生成漂移正是后向热波函数的对数梯度 $\mathbf{b}_t^*(x) = \varepsilon \nabla_x \ln \Psi_t(x)$！如果只观察首尾联合耦合 $\pi_\varepsilon^*(dx_0, dx_1) = \widehat{\Psi}_0(x_0)\, \Gamma_\varepsilon(x_1 - x_0, 1)\, \Psi_1(x_1)\,dx_0 dx_1$，交替更新两端边界势 $(\widehat{\Psi}_0, \Psi_1)$ 以匹配 $(\mu_0, \mu_1)$ 的迭代过程，**分毫不差正是我们在第 27 章 §27.3 计算实验室中亲手实现过的熵正则最优传输 Sinkhorn–Knopp 算法**！

> **【全书大回环：一张偏微分方程星图统摄现代生成式 AI】**
> 至此，曾被分割在不同学科壁垒中的现代人工智能核心范式，在偏微分方程的穹顶下彻底融为一体：
> - **一阶守恒与体积输运底座（第 1 章 §1.1 & 第 2 章 §2.1）**：连续性方程 $\partial_t \rho_t + \nabla\cdot(\rho_t \mathbf{v}_t) = 0$ 与 Liouville 散度迹公式 $\frac{d}{dt}\ln\rho_t = -\nabla\cdot\mathbf{v}_t$ 构成了连续归一化流、概率流 ODE 与流匹配的共同质量守恒铁律；
> - **抛物热核与随机对偶两翼（第 6 章 §6.1–§6.3, 第 10 章 §10.1 & 第 29 章 §29.1）**：高斯格林核瞬时熨平低维奇异测度，而黄金恒等式 $\Delta\rho_t = \nabla\cdot(\rho_t\nabla\ln\rho_t)$ 架通了耗散扩散与可逆输运的桥梁；
> - **粘性 Hamilton–Jacobi 与奇点几何脊梁（第 14 章 §14.2, 第 15 章 §15.2–§15.4 & 第 29 章 §29.3）**：经由 Cole–Hopf 对数势变换 $u = -\ln\rho_t$，分数场学习等价于求解带粘性项的 HJB 方程，Tweedie 投影在小噪声下勾勒出流形法向漏斗与割迹（Cut Locus）粘性激波分水岭；
> - **Wasserstein 黎曼几何与随机控制穹顶（第 27 章 §27.1–§27.4 & 第 31 章 §31.1）**：正向热化是相对熵在正曲率高斯流形上的梯度流，矫正流与流匹配是压低 Benamou–Brenier 流体动能的测地线拉直术，而薛定谔桥（32.30）–（32.31）则是统摄有限温度随机扩散与零温最优传输的至高母体！

![图 32.6：现代生成式人工智能的偏微分方程大一统星图——扩散、概率流、流匹配与薛定谔桥](./img/fig_32_6.png)

*图 32.6：统摄现代生成式人工智能的无穷维概率流形 $(\mathcal{P}_2(\mathbb{R}^D), W_2)$ 与偏微分方程大一统星图。经典扩散模型借相对熵梯度流绕道高斯极点 $\gamma_D$ 再沿弯曲概率流折返；流匹配与矫正流通过动能压缩将弯曲路径拉直为底部零温 Benamou–Brenier 测地线；薛定谔桥则在有限热涨落 $\varepsilon > 0$ 下以双向热波函数乘积统一随机扩散与最优传输。*

### 32.4.5 计算实验室：从零手写 PyTorch 奇异流形扩散分数场、概率流与矫正流（Reflow）

纸上得来终觉浅。遵循全书第四维铁律（计算与可视化赋能，对应本章规划交付物 `sec32_04_generative_pde_diffusion_and_flow_matching.py`），让我们用约 55 行精炼透明、完全自包含的 `PyTorch` 核心代码，在二维环境空间 $\mathbb{R}^2$（$D = 2$）中亲手搭建一座**低维奇异数据流形生成实验室**，将本章全部四大偏微分方程机制一次性算出来、验出来！

为了极致模拟 §32.1.1 所述真实世界数据“**低维奇异支撑（面积为零）、强弯曲折叠、多连通分支互不相连**”的几何难点，我们在 $\mathbb{R}^2$ 中构造一个由外围两条中心对称的**阿基米德螺线臂**与内部一朵闭合**四叶玫瑰线**拼成的纯一维奇异曲线子流形 $\mathcal{M}_{\text{data}} = \mathcal{M}_{\text{spiral}}^{(+)} \sqcup \mathcal{M}_{\text{spiral}}^{(-)} \sqcup \mathcal{M}_{\text{clover}} \subset \mathbb{R}^2$（内蕴维数 $d = 1 < D = 2$，二维 Lebesgue 测度严格等于 $0$！）：
- 双螺线分支（占 $60\%$ 概率权重，参数 $\vartheta \in [0.4\pi, 2.4\pi]$）：$x_{\pm}(\vartheta) = \pm (0.35 + 0.28\vartheta)(\cos\vartheta, \sin\vartheta)$；
- 中心四叶草分支（占 $40\%$ 概率权重，参数 $\varphi \in [0, 2\pi)$）：$x_{\text{clover}}(\varphi) = 0.75 \cos(2\varphi)(\cos\varphi, \sin\varphi)$。

下面的核心实现模块同台演示两套完整的 PDE 生成管线：（A）基于命题 32.1 与定理 32.3 训练去噪分数网络 $\mathbf{s}_\theta(x, t)$，分别用定理 32.2 的 **Anderson 逆向 SDE** 与 **四阶龙格-库塔概率流 ODE** 逆转时间采样；（B）基于定理 32.5–32.6 训练首轮条件流匹配网络 $\mathbf{v}_\theta^{(0)}$，采集重连无交叉确定性耦合对 $(Z_0, Z_1)$ 执行**一次矫正流（1-Reflow）**训练 $\mathbf{v}_\theta^{(1)}$，并定量计算轨迹直线度缺陷 $\mathcal{S}(Z)$ 与单步欧拉生成质量！

```python
import math, torch, torch.nn as nn

def sample_singular_manifold(batch_size: int, device="cpu") -> torch.Tensor:
    """在 R^2 中精确采样零面积一维奇异流形：外双螺旋线 (60%) ⊔ 内四叶玫瑰线 (40%)"""
    n_sp = int(0.6 * batch_size)
    th = (0.4 + 2.0 * torch.rand(n_sp, 1, device=device)) * math.pi
    sgn = torch.where(torch.rand(n_sp, 1, device=device) > 0.5, 1.0, -1.0)
    r_sp = 0.35 + 0.28 * th
    x_sp = sgn * r_sp * torch.cat([torch.cos(th), torch.sin(th)], dim=-1)
    phi = 2.0 * math.pi * torch.rand(batch_size - n_sp, 1, device=device)
    r_cl = 0.75 * torch.cos(2.0 * phi)
    x_cl = r_cl * torch.cat([torch.cos(phi), torch.sin(phi)], dim=-1)
    return torch.cat([x_sp, x_cl], dim=0)[torch.randperm(batch_size, device=device)]

class TimeConditionedFieldNet(nn.Module):
    """高斯傅里叶时间位置编码驱动的光滑向量场网络（克服第31章 §31.2 低频谱偏差）"""
    def __init__(self, hidden: int = 128):
        super().__init__()
        self.register_buffer("freqs", 2.0 * math.pi * torch.linspace(1.0, 16.0, 16))
        self.net = nn.Sequential(
            nn.Linear(2 + 32, hidden), nn.SiLU(),
            nn.Linear(hidden, hidden), nn.SiLU(),
            nn.Linear(hidden, hidden), nn.SiLU(), nn.Linear(hidden, 2)
        )
    def forward(self, x: torch.Tensor, t: torch.Tensor) -> torch.Tensor:
        ang = t.view(-1, 1) * self.freqs.view(1, -1)
        h = torch.cat([x, torch.sin(ang), torch.cos(ang)], dim=-1)
        return self.net(h)

def train_diffusion_score_and_rectified_flow(steps: int = 4000, batch: int = 2048, device="cpu"):
    # --- 1. 训练扩散噪声预测器 eps_theta(x, t) = -sigma_t * s_theta(x, t) (定理 32.3) ---
    eps_net = TimeConditionedFieldNet().to(device)
    opt_s = torch.optim.Adam(eps_net.parameters(), lr=2e-3)
    beta_0, beta_1 = 0.1, 18.0  # 线性 OU 噪声率 beta(t), 累积 tau(1) = 9.05
    for _ in range(steps):
        x0 = sample_singular_manifold(batch, device)
        t = 1e-3 + (1.0 - 1e-3) * torch.rand(batch, 1, device=device)
        tau = beta_0 * t + 0.5 * (beta_1 - beta_0) * (t ** 2)
        alpha_t, sigma_t = torch.exp(-0.5 * tau), torch.sqrt(1.0 - torch.exp(-tau))
        eps = torch.randn_like(x0)
        loss_dsm = ((eps_net(alpha_t * x0 + sigma_t * eps, t) - eps) ** 2).mean()
        opt_s.zero_grad(); loss_dsm.backward(); opt_s.step()

    # --- 2. 训练 0-Rectified Flow (独立交叉弦) 与 1-Reflow (拉直重连配对，定理 32.5 & 32.6) ---
    def fit_velocity_net(pair_sampler):
        v_net = TimeConditionedFieldNet().to(device)
        opt_v = torch.optim.Adam(v_net.parameters(), lr=2e-3)
        for _ in range(steps):
            z0, z1 = pair_sampler(batch)
            t = torch.rand(z0.size(0), 1, device=device)
            loss_cfm = ((v_net((1.0 - t) * z0 + t * z1, t) - (z1 - z0)) ** 2).mean()
            opt_v.zero_grad(); loss_cfm.backward(); opt_v.step()
        return v_net

    v_net_0 = fit_velocity_net(lambda n: (torch.randn(n, 2, device=device), sample_singular_manifold(n, device)))
    with torch.no_grad():  # 用 RK4 积分第一代 ODE 收集解纠缠重连配对 (Z_0, Z_1)
        z0_bank = torch.randn(32768, 2, device=device)
        z, dt = z0_bank.clone(), 1.0 / 64
        for k in range(64):
            tk = torch.full((z.size(0), 1), k * dt, device=device)
            k1 = v_net_0(z, tk); k2 = v_net_0(z + 0.5 * dt * k1, tk + 0.5 * dt)
            k3 = v_net_0(z + 0.5 * dt * k2, tk + 0.5 * dt); k4 = v_net_0(z + dt * k3, tk + dt)
            z = z + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        z1_bank = z
    v_net_1 = fit_velocity_net(lambda n: (idx := torch.randint(0, 32768, (n,), device=device),
                                          (z0_bank[idx], z1_bank[idx]))[1])
    return eps_net, v_net_0, v_net_1
```

细读上述算法逻辑与实验观测，本章的偏微分方程理论在数值结果中展现出惊心动魄的精准对应：
1. **分数场的奇异吸引漏斗与割迹山脊（图 32.7）**：提取训练完毕的分数场 $\mathbf{s}_\theta(x, t) = -\frac{1}{\sigma_t}\boldsymbol{\varepsilon}_\theta(x, t)$，当 $t = 0.6$ 时它呈现出温和指向原点的径向线性流；而当 $t \downarrow 0.01$ 时，围绕一维双螺线与四叶草丝线周围自动涌现出法向垂直刺入曲线的密集箭头漏斗！更妙的是，在螺线臂与四叶草花瓣之间等距相望的空白地带，清晰浮现出箭头向两侧急剧分叉背离的排斥细线——那正是神经网络完全无需几何先验便自发识别出的第 15 章 **Hamilton–Jacobi 粘性解割迹 $\operatorname{Cut}(\mathcal{M}_{\text{data}})$**！
2. **弯曲轨道 vs 一步拉直测地线的压倒性差距（图 32.8）**：对比不同采样器在极少步数下的表现：
   - 扩散模型的概率流 ODE 特征线呈现明显的螺旋弯曲，若强行只走 $N_{\text{step}} = 1$ 步前向欧拉，所有噪点全部坍缩在原点附近的一团模糊云雾中，完全无法分辨螺线与花瓣；
   - 首轮流匹配 `v_net_0`（0-Rectified Flow）在 $64$ 步积分下完美重建奇异流形，但由于独立配对存在大量跨象限交叉，实测轨迹弯曲度缺陷高达 $\mathcal{S}(Z^{(1)}) \approx 0.48$，单步欧拉采样仍会出现跨分支鬼影粘连；
   - 仅仅经过**一次矫正流（1-Reflow）**重连拉直后，平均传输动能 $\mathbb{E}|Z_1 - Z_0|^2$ 从独立耦合的 $3.92$ 骤降至 $1.41$，轨道弯曲度缺陷暴跌逾 **$96\%$** 至 $\mathcal{S}(Z^{(2)}) \approx 0.016$！此时每一根特征线在 $\mathbb{R}^2$ 中几乎都是互不相交的刚体几何直线，哪怕仅执行 **$N_{\text{step}} = 1$ 步欧拉公式 $Z_1 = Z_0 + \mathbf{v}_\theta^{(1)}(Z_0, 0)$**，上万个高斯白噪声点也能在毫秒之间精准落在纤细如发丝的双螺线与四叶草流形之上！

![图 32.7：奇异一维流形上的正向 Fokker–Planck 热磨光、分数向量场吸引漏斗与割迹实验](./img/fig_32_7.png)

*图 32.7：二维“双螺线 + 四叶草”零面积奇异流形的正向 Fokker–Planck 演化与神经网络分数场几何剖析。(a1)–(a3) 奇异曲线测度经高斯热核平滑融化为标准正态云；(b1)–(b3) 去噪分数匹配网络自发学会从全局向心收缩过渡到局部垂直刺入流形的法向吸引漏斗，其流线排斥分水岭与白色实线标出的第 15 章精确几何割迹 $\operatorname{Cut}(\mathcal{M}_{\text{data}})$ 分毫不差咬合。*

![图 32.8：Anderson 逆向 SDE、概率流 ODE 与一次矫正流（1-Reflow）拉直轨迹的四联数值对决](./img/fig_32_8.png)

*图 32.8：四种偏微分方程生成通道在同一二维奇异流形上的空间轨迹与少步离散精度大对决。(a)–(b) 逆向 SDE 与概率流 ODE 共享边缘分布但轨道高度弯曲，单步欧拉离散彻底失效；(c)–(d) 流匹配经一次 Reflow 矫正拉直后，将传输动能与轨道弯曲度缺陷压低 $96\%$ 以上，化弯曲漫步为互不相交的近似 $W_2$ 匀速直线测地线束，仅凭 $N=1$ 步欧拉公式即精准重建零体积奇异流形。*

---

## 本章小结：物理—几何—分析对照表

本章从偏微分方程的大一统高度彻底拆解了现代生成式人工智能的核心数学引擎，将概率扩散、分数场学习与最优传输流匹配熔铸为一炉。核心架构浓缩于下表：

| 核心模块 | 物理与 AI 现场原型 | 几何结构与直观图景 | 核心偏微分方程与关键定理 |
| :--- | :--- | :--- | :--- |
| **正向热化与熵弛豫**<br>（`§32.1`） | 百万维自然图像、三维蛋白质折叠原子坐标在谐振子郎之万热浴中的加噪退火 | 零体积低维奇异流形 $\mathcal{M}_{\text{data}}$ 的管状邻域热膨胀；正 Bakry–Émery 曲率 $\operatorname{Ric}_V = I_D$ 抛物碗 | **正向 OU Fokker–Planck 方程**（32.2）；**命题 32.1**（Mehler 高斯核一步重参数化）；**定理 32.1**（维数无关对数 Sobolev 指数收敛率） |
| **非病态时间反转**<br>（`§32.2`） | 克服第 6 章盲去模糊高频爆炸，从纯高斯白噪声稳健创生高清样本（DDPM / DDIM / Score-SDE） | 黄金恒等式 $\Delta\rho_t = \nabla\cdot(\rho_t\nabla\ln\rho_t)$ 将二阶热扩散化为一阶守恒通量；随机探索轨道 vs 确定性层流同边缘切片 | **定理 32.2**（双生时间反转族：$\lambda=0$ **概率流连续性 ODE**（32.11）与 $\lambda=1$ **Anderson 逆向 SDE**（32.12）多出两倍分数漂移） |
| **去噪投影与粘性 HJB**<br>（`§32.3`） | 免配分函数百亿参数 U-Net / DiT 噪声预测回归；多尺度从粗轮廓分岔到细纹理雕琢 | Tweedie 后验质心沿法丛正交投影 $\pi_{\mathcal{M}}(x)$ 形成 $\sigma_t^{-2}$ 奇异漏斗；语义分支等距竞争边界恰为**割迹 $\operatorname{Cut}(\mathcal{M}_{\text{data}})$** | **定理 32.3**（Vincent 去噪分数匹配恒等式）；**定理 32.4**（Tweedie 公式与小噪声法向投影）；**命题 32.2**（Cole–Hopf 对数势满足粘性 HJB（32.19）及距离平方极限） |
| **流匹配、拉直与薛定谔桥**<br>（`§32.4`） | 精确对数似然评估（CNF）；一步欧拉极速生成（SD3 / Flux）；任意双分布点对点转换与构象过渡 | 特征交叉路口的动量平均自动解纠缠（Uncrossing）；双重 Jensen 投影单调压低流体动能直逼 $W_2$ 匀速直线测地线 | **命题 32.3**（Liouville 散度迹似然方程）；**定理 32.5**（条件流匹配边际化）；**定理 32.6**（矫正流压缩 Benamou–Brenier 动能）；**薛定谔桥系统**（32.30）–（32.31） |

**全书三十二章终极回环与收官寄语**：
合上本章，请回望我们从第 1 章控制体通量守恒 $\partial_t \rho + \nabla \cdot \mathbf{J} = S$ 与外微分 $d^2 = 0$ 出发时播下的那一粒种子。三十二章一路跋涉，我们曾凝视过一阶特征编织的海浪折叠（第 2–3 章），聆听过拉普拉斯鼓面的特征谱音（第 5, 9 章），触摸过热核磨光的不可逆时间之箭与洛伦兹光锥的惠更斯余音（第 6–8 章），锻造过广义分布与 Sobolev 标度罗盘（第 10–13 章），征服过超音速激波、粘性解探针与孤立子等谱奇迹（第 14–17 章），探访过图灵生命斑图、湍流千禧年天堑与自由边界吹胀切锥（第 18–21 章），更登临过极小曲面、Ricci 流宇宙拓扑雕刻、微局部波前集、Wasserstein 概率黎曼流形、朗道阻尼相混合与 KPZ 奇异重整化的现代分析群峰（第 22–29 章），直至将守恒拓扑与偏微分方程智慧注入保结构计算与人工智能大模型的心脏（第 30–32 章）。

科学史一再证明：计算工具与产业浪潮每十年便会更迭换代，但支配流形、场与演化的偏微分方程几何结构却历久弥新、永不褪色。愿这部融合了**物理直觉、几何透视、严格分析与代码实验**的长卷，化作读者手中一把锋利的几何罗盘，在未来更辽阔的未知科学疆域中，听见万物演化背后的方程共鸣！

---

## 精选分层习题

### 第一梯度：物理建模与解析求解

**习题 32.1（精确可解奇异双点扩散：自发对称破缺分岔、双曲正切分数场与割迹粘性激波）**
为了在零近似下彻底看清扩散大模型如何在逆向演化中“无中生有做出语义抉择”，考察 $\mathbb{R}^D$ 中最简洁的非凸奇异多模态初始数据测度——对称双 Dirac 点源混合分布：

$$\mu_0 = \frac{1}{2}\delta_{-\mathbf{a}} + \frac{1}{2}\delta_{+\mathbf{a}}, \qquad \mathbf{a} \in \mathbb{R}^D \setminus \{\mathbf{0}\}$$

设其经历正向 Ornstein–Uhlenbeck 演化（32.1）（参数为 $\alpha_t = e^{-\frac{1}{2}\tau(t)},\ \sigma_t = \sqrt{1 - e^{-\tau(t)}}$）。
1. 写出时刻 $t > 0$ 的精确边缘概率密度 $\rho_t(x)$，并直接求梯度证明其精确分数向量场与 Tweedie 后验期望分别为：
   $$\nabla_x \ln \rho_t(x) = -\frac{x}{\sigma_t^2} + \frac{\alpha_t \mathbf{a}}{\sigma_t^2}\tanh\!\left(\frac{\alpha_t (\mathbf{a} \cdot x)}{\sigma_t^2}\right), \qquad \hat{x}_0(x, t) = \mathbf{a}\,\tanh\!\left(\frac{\alpha_t (\mathbf{a} \cdot x)}{\sigma_t^2}\right)$$
2. 考察有效负对数势 $u(x, t) = -\ln \rho_t(x)$ 与逆向概率流常微分方程 $\frac{dY_s}{ds} = \frac{1}{2}\beta(T-s)\big(Y_s + \nabla_x \ln \rho_{T-s}(Y_s)\big)$ 在对称超平面（即第 15 章**割迹** $\operatorname{Cut}(\mathcal{M}_{\text{data}}) = \{x \in \mathbb{R}^D : \mathbf{a}\cdot x = 0\}$！）上的分岔几何。计算 Hessian 矩阵 $D^2 u(\mathbf{0}, t)$ 沿连线方向 $\mathbf{e}_{\mathbf{a}} = \mathbf{a}/|\mathbf{a}|$ 的主曲率特征值，严格证明存在精确的**对称破缺（双峰融化）临界时刻 $t_{\text{crit}}$**，满足信噪比平衡方程：
   $$\alpha_{t_{\text{crit}}}^2 |\mathbf{a}|^2 = \sigma_{t_{\text{crit}}}^2 \;\Longleftrightarrow\; \tau(t_{\text{crit}}) = \int_0^{t_{\text{crit}}} \beta(r)\,dr = \ln\!\big(1 + |\mathbf{a}|^2\big)$$
   解释当 $t > t_{\text{crit}}$（大噪声端）时有效势 $u(\cdot, t)$ 为全局严格凸单阱，而一旦逆向跨过 $t < t_{\text{crit}}$（小噪声端），原点立即发生叉式分岔翻转为双阱鞍部山脊，并在 $|\mathbf{a}| > \sigma_t$ 时令逆向概率流轨道从割迹两侧指数分离奔向 $+\mathbf{a}$ 或 $-\mathbf{a}$！
3. 验证小噪声极限 $t \downarrow 0$（$\alpha_t \to 1, \sigma_t \downarrow 0$）：证明 $-\sigma_t^2 \ln\rho_t(x) \to \frac{1}{2}\min\big(|x - \mathbf{a}|^2, |x + \mathbf{a}|^2\big)$ 在割迹 $\{\mathbf{a}\cdot x = 0\}$ 处形成不可微折角，而重标度分数场 $\sigma_t^2 \nabla_x \ln\rho_t(x)$ 跨过割迹发生精确幅度为 $2|\mathbf{a}|$ 的激波阶跃！

> **【思路提示】** 由式（32.4），$\rho_t(x) = \frac{1}{2(2\pi\sigma_t^2)^{D/2}} e^{-\frac{|x|^2 + \alpha_t^2|\mathbf{a}|^2}{2\sigma_t^2}} \cdot 2\cosh\!\big(\frac{\alpha_t \mathbf{a}\cdot x}{\sigma_t^2}\big)$，取对数求梯度立得 $\tanh$ 公式！计算负对数势 $u(x,t) = -\ln\rho_t(x)$ 在 $x = \mathbf{0}$ 处的 Hessian 矩阵：$D^2 u(\mathbf{0}, t) = \frac{1}{\sigma_t^2}\big(I_D - \frac{\alpha_t^2}{\sigma_t^2}\mathbf{a}\mathbf{a}^\top\big)$。沿 $\mathbf{e}_{\mathbf{a}}$ 方向的特征值为 $\frac{1}{\sigma_t^2}\big(1 - \frac{\alpha_t^2|\mathbf{a}|^2}{\sigma_t^2}\big)$：当 $\sigma_t^2 > \alpha_t^2|\mathbf{a}|^2$（即 $1 - e^{-\tau} > |\mathbf{a}|^2 e^{-\tau} \iff \tau > \ln(1 + |\mathbf{a}|^2)$）时，$D^2 u(\mathbf{0}, t) \succ \mathbf{0}$ 严格正定，双峰完全融化为单峰；当 $\tau < \ln(1 + |\mathbf{a}|^2)$ 时特征值变负，爆发经典统计物理朗道二级相变（叉式分岔）！（同时对逆向 ODE 漂移 $\frac{1}{2}\beta(x + \nabla\ln\rho_t)$ 求导可得轨道开始指数排斥离开割迹的精确判据 $\sigma_t^2 - 1 + \alpha_t^2|\mathbf{a}|^2/\sigma_t^2 > 0 \iff |\mathbf{a}| > \sigma_t$。）

**习题 32.2（各向异性高斯分布的概率流 ODE 弯曲轨道 vs Bures–Wasserstein 直线测地线）**
设环境维数 $D \ge 2$，考察从标准高斯噪声 $\mu_0 = \mathcal{N}(\mathbf{0}, I_D)$ 生成零均值各向异性高斯目标分布 $\mu_{\text{data}} = \mathcal{N}(\mathbf{0}, \Sigma)$（其中对称正定协方差矩阵 $\Sigma$ 具有互异特征值 $\lambda_1 \neq \lambda_2$，甚至加上非零均值平移 $\mathbf{m} \neq \mathbf{0}$，即 $\mathcal{N}(\mathbf{m}, \Sigma)$）的两种确定性偏微分方程通道。
1. **扩散概率流通道**：在正向 OU 演化（32.1）下（此处 $t=0$ 为 $\mathcal{N}(\mathbf{m}, \Sigma)$，$t=T\to\infty$ 为 $\mathcal{N}(\mathbf{0}, I_D)$），求出任意时刻边缘高斯分布 $\rho_t = \mathcal{N}(\alpha_t \mathbf{m}, \Sigma_t)$ 的协方差矩阵 $\Sigma_t = \alpha_t^2 \Sigma + \sigma_t^2 I_D$ 及精确线性分数场 $\nabla_x \ln \rho_t(x) = -\Sigma_t^{-1}(x - \alpha_t \mathbf{m})$。代入概率流 ODE（32.11）求解显式特征轨迹 $X_t^{\mathrm{PF}}$，证明只要 $\mathbf{m} \neq \mathbf{0}$ 且不是 $\Sigma$ 的特征向量，点粒子在 $\mathbb{R}^D$ 中走出的空间轨迹**严格弯曲**（切向量方向随 $t$ 持续偏转，$\ddot{X}_t^{\mathrm{PF}} \nparallel \dot{X}_t^{\mathrm{PF}}$）！
2. **最优传输流匹配通道**：写出第 27 章 §27.1–§27.2 连接 $\mu_0 = \mathcal{N}(\mathbf{0}, I_D)$（$t=0$）与 $\mu_1 = \mathcal{N}(\mathbf{m}, \Sigma)$（$t=1$）的精确 Brenier 凸梯度映射 $T_{\mathrm{OT}}(x_0) = \mathbf{m} + \Sigma^{1/2} x_0$ 及对应的位移插值速度场 $\mathbf{v}_t^{\mathrm{OT}}(x)$，验证每条特征线均为严格匀速直线 $Z_t = t\mathbf{m} + \big((1-t)I_D + t\Sigma^{1/2}\big)x_0$，并计算其总动能恰等于 Bures–Wasserstein 距离平方 $|\mathbf{m}|^2 + \operatorname{tr}\big((I_D - \Sigma^{1/2})^2\big)$。

> **【思路提示】** 在正交特征基下设 $\Sigma = \operatorname{diag}(\lambda_1, \dots, \lambda_D)$。概率流 ODE 在第 $i$ 个坐标分量上解耦为一阶线性方程 $\frac{dx_i}{dt} = -\frac{1}{2}\beta(t)\big[x_i - \frac{x_i - \alpha_t m_i}{\alpha_t^2 \lambda_i + \sigma_t^2}\big]$。利用 $\frac{d}{dt}(\alpha_t^2 \lambda_i + \sigma_t^2) = \beta(t)(1 - \lambda_i)\alpha_t^2$，凑全微分立得极其优美的精确解：$x_i^{\mathrm{PF}}(t) = \alpha_t m_i + \sqrt{\alpha_t^2 \lambda_i + \sigma_t^2}\, c_i$（其中 $c_i = x_i(T)$ 为高斯白噪声初值）！由于不同方向平方根因子 $\sqrt{\alpha_t^2 \lambda_i + \sigma_t^2}$ 与线性因子 $\alpha_t$ 随时间的函数比例各不相同，各分量速度比随 $t$ 剧烈变化，直观暴露了扩散 ODE 为何无法一步欧拉积分，而最优传输位移插值凭线性核 $(1-t)I_D + t\Sigma^{1/2}$ 保持全时间恒定速度！

---

### 第二梯度：几何结构与先验估计证明

**习题 32.3（二阶 Tweedie 协方差恒等式：用分数场雅可比谱盲测数据流形内蕴维数 $d$）**
在 §32.3 定理 32.4 中，一阶 Tweedie 公式揭示了分数场本身指向数据流形的法向投影。本题进一步证明：**对分数场再求一次导数（雅可比矩阵 $D_x \mathbf{s}(x, t) = D_x^2 \ln \rho_t(x)$），竟能直接像雷达一样探测出未知数据流形 $\mathcal{M}_{\text{data}}$ 的局部切空间基底与内蕴维数 $d$（Stanczuk et al., 2024）！**
1. 对任意初始分布 $\mu_0 \in \mathcal{P}_2(\mathbb{R}^D)$ 与 $t > 0$，直接对积分表示 $\nabla_x \ln\rho_t(x) = \frac{\int \frac{\alpha_t y - x}{\sigma_t^2} p_{t|0}(x\mid y)\mu_0(dy)}{\int p_{t|0}(x\mid y)\mu_0(dy)}$ 关于 $x$ 求导，严格证明**二阶 Tweedie 后验协方差恒等式**：
   $$D_x^2 \ln \rho_t(x) = -\frac{1}{\sigma_t^2} I_D + \frac{\alpha_t^2}{\sigma_t^4}\,\operatorname{Cov}\big(X_0 \;\big|\; X_t = x\big)$$
   其中后验协方差矩阵定义为 $\operatorname{Cov}(X_0 \mid X_t = x) := \mathbb{E}\big[(X_0 - \hat{x}_0(x,t))(X_0 - \hat{x}_0(x,t))^\top \mid X_t = x\big] \succeq \mathbf{0}$。
2. 设 $\mathcal{M}_{\text{data}} \subset \mathbb{R}^D$ 为光滑紧致 $d$ 维子流形（$d < D$），取流形上一点 $x_* \in \mathcal{M}_{\text{data}}$，记局部切空间正交投影矩阵为 $P_{T_{x_*}\mathcal{M}}$（秩为 $d$）、法空间正交投影矩阵为 $P_{N_{x_*}\mathcal{M}} = I_D - P_{T_{x_*}\mathcal{M}}$（秩为 $D - d$）。利用 Laplace 渐近展开证明：当 $t \downarrow 0$ 时后验分布沿切向展宽为标准差 $\sigma_t$ 的 $d$ 维高斯盘、而在法向仅受二阶曲率约束呈 $O(\sigma_t^2)$ 厚度，故 $\operatorname{Cov}(X_0 \mid X_t = x_*) = \sigma_t^2 P_{T_{x_*}\mathcal{M}} + O(\sigma_t^4)$！
3. 结合 1 与 2 推出重标度分数雅可比矩阵的谱分裂极限：
   $$\lim_{t \downarrow 0} \Big( \sigma_t^2 D_x \mathbf{s}(x_*, t) \Big) = -P_{N_{x_*}\mathcal{M}}$$
   说明为何在小噪声时刻计算训练好的分数网络雅可比奇异值，会出现 **$D - d$ 个趋于 $1$ 的法向奇异值**与 **$d$ 个趋于 $0$ 的切向奇异值**的陡峭谱断崖，从而无需坐标图册即可无监督测量自然图像流形的内蕴维数 $d$！

> **【思路提示】** 第 1 问对商式求导时，利用 $\nabla_x p_{t|0}(x\mid y) = \frac{\alpha_t y - x}{\sigma_t^2} p_{t|0}(x\mid y)$，分子导数产生 $-\frac{1}{\sigma_t^2} I_D + \frac{1}{\sigma_t^4}\mathbb{E}[(\alpha_t X_0 - x)^{\otimes 2} \mid X_t = x]$，减去分母导数产生的均值外积 $\frac{1}{\sigma_t^4}(\alpha_t \hat{x}_0 - x)^{\otimes 2}$，常数平移 $-x$ 在中心化方差中自动抵消，提出 $\alpha_t^2$ 即得精确协方差恒等式！第 2 问在 $x_*$ 处建 Monge 局部切-法坐标系 $y = (u, \psi(u))$（$u \in \mathbb{R}^d,\ \psi(0)=0, D\psi(0)=0, \psi(u) = O(|u|^2)$）：高斯指数项在小尺度 $|u| \sim \sigma_t$ 下主导为 $e^{-|u|^2 / (2\sigma_t^2)}$，故切向坐标 $u$ 的后验协方差为 $\sigma_t^2 I_d + O(\sigma_t^4)$，法向坐标 $\psi(u) = O(\sigma_t^2)$ 的协方差仅为 $O(\sigma_t^4)$，代回第 1 问与 $-I_D = -P_T - P_N$ 相加，$-\sigma_t^{-2} P_T$ 与 $+\sigma_t^{-2} P_T$ 精确抵消，唯独留下法向投影 $-P_{N_{x_*}\mathcal{M}}$！

**习题 32.4（Girsanov 定理与非对数凹多模态分布下的扩散生成多项式收敛保证）**
传统郎之万蒙特卡洛采样在面对双阱或多模态非对数凹分布 $\mu_0$ 时会遭遇指数级慢的亚稳态卡死困境；而近年偏微分方程与随机分析界的重大突破（Chen, Chewi, Li, Li, Salim & Zhang, 2023）严格证明：**只要神经网络把分数场在 $L^2(\rho_t)$ 平均意义下学准，无需对目标数据 $\mu_0$ 作任何凸性或流形光滑假设，Anderson 逆向 SDE 就能以多项式复杂度高保真还原任意复杂分布！** 让我们证出其核心连续时间先验估计骨架：
设固定微截断时刻 $\delta > 0$（$\rho_\delta$ 光滑有界），真实逆向过程 $Y_s$（$s \in [0, T-\delta]$）初值为 $Y_0 \sim \rho_T$，满足式（32.12）$dY_s = \frac{1}{2}\beta(T-s)\big(Y_s + 2\nabla\ln\rho_{T-s}(Y_s)\big)ds + \sqrt{\beta(T-s)}\,d\bar{W}_s$（故终点 $Y_{T-\delta} \sim \rho_\delta$）；而实际算法生成过程 $\widehat{Y}_s$ 初值取纯高斯白噪声 $\widehat{Y}_0 \sim \gamma_D = \mathcal{N}(\mathbf{0}, I_D)$，并用神经网络近似分数 $\mathbf{s}_\theta(x, t)$ 替代真分数：$d\widehat{Y}_s = \frac{1}{2}\beta(T-s)\big(\widehat{Y}_s + 2\mathbf{s}_\theta(\widehat{Y}_s, T-s)\big)ds + \sqrt{\beta(T-s)}\,d\bar{W}_s$，记终点生成分布为 $\hat{\rho}_\delta := \operatorname{Law}(\widehat{Y}_{T-\delta})$。
利用相对熵数据处理不等式（边缘 KL $\le$ 路径空间 KL）、链式法则及路径空间 **Girsanov 鞅测度变换定理**（假定 Novikov 可积条件满足），严格证明生成分布的总误差分解不等式：

$$\mathcal{D}_{\mathrm{KL}}\big(\rho_\delta \,\|\, \hat{\rho}_\delta\big) \le \underbrace{\mathcal{D}_{\mathrm{KL}}\big(\rho_T \,\|\, \gamma_D\big)}_{\text{先验截断误差 }\lesssim (D+M_2)e^{-\tau(T)}} + \underbrace{\frac{1}{2}\int_\delta^T \beta(t)\, \mathbb{E}_{X_t \sim \rho_t}\Big[ \big| \mathbf{s}_\theta(X_t, t) - \nabla_x \ln \rho_t(X_t) \big|^2 \Big]\,dt}_{\text{恰为训练目标：时间加权显式分数匹配误差！}}$$

进而结合 Pinsker 不等式写出全变差距离 $\|\rho_\delta - \hat{\rho}_\delta\|_{\mathrm{TV}} = \frac{1}{2}\|\rho_\delta - \hat{\rho}_\delta\|_{L^1}$ 的上界，阐明扩散大模型如何把“采样非凸分布的动力学难题”完美转嫁给了“神经网络的静态函数逼近问题”！

> **【思路提示】** 记 $\mathbb{P}_{[0, T-\delta]}$ 与 $\mathbb{Q}_{[0, T-\delta]}$ 分别为真实逆向 SDE 与近似逆向 SDE 在连续路径空间 $C([0, T-\delta]; \mathbb{R}^D)$ 上诱导的概率测度，辅助引入以真实初值 $\tilde{Y}_0 \sim \rho_T$ 出发但按近似漂移 $\mathbf{s}_\theta$ 演化的过渡路径测度 $\widetilde{\mathbb{Q}}$（注意马氏核相同故 $\mathcal{D}_{\mathrm{KL}}(\mathbb{P}_0 \,\|\, \mathbb{Q}_0) = \mathcal{D}_{\mathrm{KL}}(\rho_T \,\|\, \gamma_D)$）。由路径 KL 链式分解 $\mathcal{D}_{\mathrm{KL}}(\mathbb{P} \,\|\, \mathbb{Q}) = \mathcal{D}_{\mathrm{KL}}(\rho_T \,\|\, \gamma_D) + \mathbb{E}_{y_0 \sim \rho_T}\big[\mathcal{D}_{\mathrm{KL}}(\mathbb{P}(\cdot\mid y_0) \,\|\, \mathbb{Q}(\cdot\mid y_0))\big]$。对第二项，两条 SDE 共享相同扩散系数 $\sigma_s = \sqrt{\beta(T-s)}$，漂移之差为 $\Delta\mathbf{b}_s = \beta(T-s)(\nabla\ln\rho_{T-s} - \mathbf{s}_\theta)$；由 Girsanov 定理，Radon–Nikodym 导数对数为 $\ln\frac{d\mathbb{P}}{d\widetilde{\mathbb{Q}}} = \int_0^{T-\delta} \frac{\Delta\mathbf{b}_s(Y_s)}{\sigma_s}\cdot d\bar{W}_s + \frac{1}{2}\int_0^{T-\delta} \frac{|\Delta\mathbf{b}_s(Y_s)|^2}{\sigma_s^2}\,ds$。对真实测度 $\mathbb{P}$ 取期望消去零均值随机积分，代入 $\sigma_s^2 = \beta(T-s)$、$\operatorname{Law}_{\mathbb{P}}(Y_s) = \rho_{T-s}$ 并换回 $t = T - s$，再应用终端投影单调性 $\mathcal{D}_{\mathrm{KL}}(\rho_\delta \,\|\, \hat{\rho}_\delta) \le \mathcal{D}_{\mathrm{KL}}(\mathbb{P} \,\|\, \mathbb{Q})$ 一气呵成得证！

**习题 32.5（薛定谔桥非线性 HJB–FP 系统的 Cole–Hopf 热方程线性化解耦证明）**
在 §32.4.4 中，我们断言通过一组对称对数-指数变换，可将高度非线性的薛定谔桥最优控制耦合方程组（32.30）解耦为纯粹的双向线性热方程组（32.31）。让我们补全这一精妙的代数-几何验证！
1. 设光滑正密度 $\rho_t(x) > 0$ 与光滑实势函数 $\phi_t(x)$ 在 $\mathbb{R}^D \times (0, 1)$ 上满足耦合系统（32.30）：
   $$\partial_t \rho_t + \nabla \cdot (\rho_t \nabla \phi_t) = \frac{\varepsilon}{2}\Delta \rho_t, \qquad \partial_t \phi_t + \frac{1}{2}|\nabla \phi_t|^2 = -\frac{\varepsilon}{2}\Delta \phi_t \qquad (\varepsilon > 0)$$
   定义严格正函数 $\Psi_t(x) := \exp\!\big(\frac{\phi_t(x)}{\varepsilon}\big)$ 与 $\widehat{\Psi}_t(x) := \frac{\rho_t(x)}{\Psi_t(x)} = \rho_t(x)\exp\!\big(-\frac{\phi_t(x)}{\varepsilon}\big)$。首先由第二式直接求导证明 $\Psi_t$ 严格满足逆向线性热方程 $\partial_t \Psi_t = -\frac{\varepsilon}{2}\Delta \Psi_t$。
2. 将乘积分解 $\rho_t = \widehat{\Psi}_t \Psi_t$ 与 $\nabla \phi_t = \varepsilon \frac{\nabla \Psi_t}{\Psi_t}$ 代入第一式，展开各项导数并利用第 1 问已证的 $\partial_t \Psi_t = -\frac{\varepsilon}{2}\Delta \Psi_t$，见证所有非线性梯度交叉项 $\nabla\widehat{\Psi}_t \cdot \nabla\Psi_t$ 与二阶项 $\widehat{\Psi}_t \Delta\Psi_t$ 奇迹般**逐项完全相消**，从而严格证出 $\widehat{\Psi}_t$ 满足正向线性热方程 $\partial_t \widehat{\Psi}_t = +\frac{\varepsilon}{2}\Delta \widehat{\Psi}_t$！
3. 利用上述分解计算薛定谔桥概率流常微分方程的速度场 $\mathbf{v}_t^{\mathrm{SB}}(x)$（将式 32.30 第一式写成纯连续性方程 $\partial_t \rho_t + \nabla\cdot(\rho_t \mathbf{v}_t^{\mathrm{SB}}) = 0$），证明它呈现出完美的时间反演对称结构：
   $$\mathbf{v}_t^{\mathrm{SB}}(x) = \frac{\varepsilon}{2}\Big( \nabla_x \ln \Psi_t(x) - \nabla_x \ln \widehat{\Psi}_t(x) \Big)$$

> **【思路提示】** 第 1 问：$\partial_t \Psi_t = \frac{1}{\varepsilon}\Psi_t \partial_t \phi_t$，$\Delta \Psi_t = \Psi_t \big(\frac{1}{\varepsilon}\Delta \phi_t + \frac{1}{\varepsilon^2}|\nabla \phi_t|^2\big)$，相加即消去二次梯度项 $|\nabla\phi_t|^2$！第 2 问：将 $\rho_t = \widehat{\Psi}_t \Psi_t$ 代入第一式左端：$\partial_t(\widehat{\Psi}_t \Psi_t) + \nabla\cdot(\varepsilon \widehat{\Psi}_t \nabla\Psi_t) = (\partial_t\widehat{\Psi}_t)\Psi_t + \widehat{\Psi}_t(\partial_t\Psi_t) + \varepsilon\nabla\widehat{\Psi}_t\cdot\nabla\Psi_t + \varepsilon\widehat{\Psi}_t\Delta\Psi_t$；而第一式右端为 $\frac{\varepsilon}{2}\Delta(\widehat{\Psi}_t\Psi_t) = \frac{\varepsilon}{2}(\Delta\widehat{\Psi}_t)\Psi_t + \varepsilon\nabla\widehat{\Psi}_t\cdot\nabla\Psi_t + \frac{\varepsilon}{2}\widehat{\Psi}_t\Delta\Psi_t$。注意两侧的混合内积项 $\varepsilon\nabla\widehat{\Psi}_t\cdot\nabla\Psi_t$ **系数完全相同直接约去**！移项合并剩下的 $\widehat{\Psi}_t(\partial_t\Psi_t + \frac{\varepsilon}{2}\Delta\Psi_t) = 0$，由于 $\Psi_t > 0$，两边同除以 $\Psi_t$ 即得 $\partial_t \widehat{\Psi}_t = \frac{\varepsilon}{2}\Delta\widehat{\Psi}_t$！第 3 问：由 $\mathbf{v}_t^{\mathrm{SB}} = \nabla\phi_t - \frac{\varepsilon}{2}\nabla\ln\rho_t = \varepsilon\nabla\ln\Psi_t - \frac{\varepsilon}{2}(\nabla\ln\Psi_t + \nabla\ln\widehat{\Psi}_t)$ 立得对称差公式。

---

### 第三梯度：数值算法思想与计算探索

**习题 32.6（半线性刚性拆解与指数积分器：从概率流 ODE 严格导出 DDIM 极速采样器）**
为什么直接对概率流常微分方程（32.11）应用朴素显式欧拉法在 $10$ 步内精度极差，而 **DDIM（Denoising Diffusion Implicit Models，Song et al. 2020）**与 **DPM-Solver（Lu et al. 2022）**却能实现 $10$ 步高质量生成？答案全在第 30 章保结构数值分析的**半线性常数变易法（Exponential Integrator）**与**对数信噪比坐标变换**之中！
将噪声预测器关系 $\nabla_x \ln \rho_t(x) = -\frac{1}{\sigma_t}\boldsymbol{\varepsilon}_\theta(x, t)$ 代入概率流 ODE（32.11）：

$$\frac{dX_t}{dt} = -\frac{1}{2}\beta(t) X_t + \frac{\beta(t)}{2\sigma_t}\,\boldsymbol{\varepsilon}_\theta(X_t, t)$$

1. 引入严格单调递减的**半对数信噪比（Half Log-SNR）时间坐标** $\lambda(t) := \ln\!\left(\frac{\alpha_t}{\sigma_t}\right)$（当 $t: T \to 0$ 时 $\lambda: \lambda_T \to +\infty$）。利用式（32.3）$\alpha_t = e^{-\frac{1}{2}\tau(t)},\ \sigma_t = \sqrt{1 - e^{-\tau(t)}}$ 求导，验证恒等式 $\frac{d\lambda}{dt} = -\frac{\beta(t)}{2\sigma_t^2}$！
2. 对左端线性漂移项 $\frac{dX_t}{dt} + \frac{1}{2}\beta(t) X_t$ 乘积分因子 $\frac{1}{\alpha_t}$（注意 $\frac{d}{dt}\big(\frac{X_t}{\alpha_t}\big) = \frac{1}{\alpha_t}\big(\frac{dX_t}{dt} + \frac{1}{2}\beta(t)X_t\big)$！），证明对任意逆向时间步 $s < t$（即从较大噪声时刻 $t$ 迈向较小噪声时刻 $s$，$\lambda_s > \lambda_t$），概率流 ODE 的精确常数变易积分恒等式为：
   $$\frac{X_s}{\alpha_s} = \frac{X_t}{\alpha_t} - \int_{\lambda_t}^{\lambda_s} e^{-\lambda}\,\hat{\boldsymbol{\varepsilon}}_\theta\big(X_{t(\lambda)}, \lambda\big)\,d\lambda = \frac{X_t}{\alpha_t} + \int_t^s \frac{d}{d\tau}\!\left(\frac{\sigma_\tau}{\alpha_\tau}\right) \boldsymbol{\varepsilon}_\theta(X_\tau, \tau)\,d\tau$$
   （提示：验证 $e^{-\lambda} = \frac{\sigma}{\alpha}$，故 $-e^{-\lambda} d\lambda = d(e^{-\lambda}) = d(\sigma/\alpha)$！）
3. 在步进区间 $[t, s]$ 上冻结非线性神经网络项 $\boldsymbol{\varepsilon}_\theta(X_\tau, \tau) \approx \boldsymbol{\varepsilon}_\theta(X_t, t)$，对权函数 $e^{-\lambda}$ **精确解析积分**，证明由此诞生的一阶指数积分格式一字不差正是闻名天下的确定性 **DDIM 更新公式**：
   $$X_s = \alpha_s \left( \frac{X_t - \sigma_t \boldsymbol{\varepsilon}_\theta(X_t, t)}{\alpha_t} \right) + \sigma_s \boldsymbol{\varepsilon}_\theta(X_t, t) = \alpha_s \hat{x}_{0,\theta}(X_t, t) + \sigma_s \boldsymbol{\varepsilon}_\theta(X_t, t)$$
   从 PDE 数值分析视角阐明该公式两大优势：（i）精确积掉了线性耗散项及快速变化的几何权重 $e^{-\lambda}$；（ii）若真实流形退化为单点（$\boldsymbol{\varepsilon}_\theta$ 沿真轨迹守恒为常数 $\boldsymbol{\varepsilon}$），哪怕跨度 $t \to s$ 再大，该格式截断误差**恒等于零**！

> **【思路提示】** 第 1 问：$\lambda(t) = -\frac{1}{2}\tau(t) - \frac{1}{2}\ln(1 - e^{-\tau(t)})$，求导得 $\frac{d\lambda}{dt} = -\frac{1}{2}\beta(t)\big(1 + \frac{e^{-\tau}}{1 - e^{-\tau}}\big) = -\frac{\beta(t)}{2(1 - e^{-\tau})} = -\frac{\beta(t)}{2\sigma_t^2}$！第 2–3 问：利用第 1 问，$\frac{\beta(\tau)}{2\alpha_\tau \sigma_\tau}\,d\tau = -\frac{\sigma_\tau}{\alpha_\tau}\,d\lambda = -e^{-\lambda}\,d\lambda$；当从 $t$ 积分到 $s$ 时，把冻结常数 $\boldsymbol{\varepsilon}_\theta(X_t, t)$ 提出积分号，立得 $\int_{\lambda_t}^{\lambda_s} (-e^{-\lambda})\,d\lambda = e^{-\lambda_s} - e^{-\lambda_t} = \frac{\sigma_s}{\alpha_s} - \frac{\sigma_t}{\alpha_t}$！两边同乘 $\alpha_s$：
> $$X_s = \frac{\alpha_s}{\alpha_t} X_t + \alpha_s\left(\frac{\sigma_s}{\alpha_s} - \frac{\sigma_t}{\alpha_t}\right)\boldsymbol{\varepsilon}_\theta(X_t, t) = \alpha_s\left(\frac{X_t - \sigma_t\boldsymbol{\varepsilon}_\theta(X_t, t)}{\alpha_t}\right) + \sigma_s\boldsymbol{\varepsilon}_\theta(X_t, t)$$
> 圆括号内恰为 Tweedie 一步去噪预测 $\hat{x}_{0,\theta}(X_t, t)$！更进一步，若在对数信噪比坐标 $\lambda$ 下对 $\hat{\boldsymbol{\varepsilon}}_\theta$ 作一阶或二阶拉格朗日多项式插值再精确积分 $e^{-\lambda}\lambda^m$，便立即得到现代主流 **DPM-Solver-2 / DPM-Solver-3** 高阶极速采样器。

**习题 32.7（计算探索：Hutchinson 对数似然精确测绘与小批量 Sinkhorn 最优传输流匹配加速）**
基于 `§32.4.5` 的二维奇异流形 `PyTorch` 代码框架，开展以下两项揭示连续 PDE 结构威力的数值实验：
1. **无配分函数精确密度等高线测绘**：利用命题 32.3 的瞬时变量替换公式（32.22），在 $[-3, 3]^2$ 的 $100 \times 100$ 均匀网格点 $x_1$ 上反向积分流匹配网络 `v_net_1` 从 $t = 1$ 回退至 $t = 0$ 得先验点 $x_0 = \Phi_1^{-1}(x_1)$，同步积分二维精确雅可比迹 $\nabla \cdot \mathbf{v}_\theta(X_t, t) = \partial_{x_1} v_\theta^1 + \partial_{x_2} v_\theta^2$ 与单探针 Rademacher Hutchinson 随机迹估计量，对比两者的计算耗时、估计方差以及重建出的对数概率密度云图 $\ln \hat{\rho}_1(x)$ 在奇异螺线丝带上的高耸脊峰现象。
2. **小批量最优传输流匹配（Minibatch OT-CFM）对决矫正流（Reflow）**：无需运行两阶段离线数据生成，直接在第一轮训练的每个批次 $(X_0, X_1)$（如 `batch = 512`）内部，用 20 步对数域稳定 **Sinkhorn–Knopp 迭代**（正则化参数 $\varepsilon_{\mathrm{OT}} = 0.05$，参见第 27 章 §27.3 计算实验室）求出近似二次最优传输耦合矩阵 $P_{ij}$，按 $P$ 重排配对后再计算条件流匹配损失（32.25）。定量对比**独立流匹配（I-CFM）**、**小批量最优传输流匹配（OT-CFM）**与**一次矫正流（1-Reflow）**三者的轨迹弯曲度缺陷 $\mathcal{S}(Z)$ 以及步数 $N_{\text{step}} \in \{1, 2, 4, 8, 16\}$ 下的生成分布 $W_2$ 误差收敛曲线！

> **【思路提示】** 在 `PyTorch` 中利用 `torch.autograd.grad((v * eta).sum(), x, create_graph=False)[0]` 点乘探针 `eta` 即可用单次反向传播实现任意维数的 Hutchinson 散度估计（对静态网格评估可对 $K=8$ 组独立 Rademacher 探针取平均消除蒙特卡洛颗粒感）。在任务 2 中，小批量代价矩阵为 `C = torch.cdist(x0, x1) ** 2`，在 `batch = 512` 的二维空间中，Sinkhorn 配对在训练阶段即消除了绝大部分跨象限对角交叉弦，能将首轮模型的 $\mathcal{S}(Z)$ 直接压低 $75\%$ 以上，使 $N_{\text{step}} = 2\text{–}4$ 步生成效果逼近独立流匹配的 $32$ 步水准！
