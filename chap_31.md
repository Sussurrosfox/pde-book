# 第 31 章：科学机器学习与神经偏微分方程——PINNs、Deep Ritz 与神经算子（Neural Operators）

在前三十章的漫长征途中，我们从连续介质的局部通量守恒与接触流形出发，历经椭圆调和场、热核布朗扩散、洛伦兹特征光锥、色散波包、Sobolev 标度罗盘、双曲激波与粘性解、流体涡拉伸与几何流，直至在第 30 章构筑起忠实复刻因果光锥、辛相空间体积与外微分上同调复形的现代网格数值大厦。在二维与三维规则或非结构网格上，有限差分、谱方法与有限元外微分（FEEC）拥有严密的先验误差界与坚如磐石的物理守恒性，至今仍是航空航天、结构力学与计算电磁学不可撼动的中流砥柱。

然而，当人类试图探索更深邃的微观量子世界、更庞杂的高维决策系统以及更实时的数据同化现场时，传统基于空间网格剖分与固定线性基展开的数值范式，迎头撞上了三座令人绝望的高墙：

1. **百维空间的“维数灾难”（Curse of Dimensionality）**：求解一个仅含数十个电子的分子薛定谔方程，或控制数十个耦合自由度的非线性随机最优控制 Hamilton–Jacobi–Bellman（HJB）方程时，状态空间维数 $n$ 轻易突破 $50$ 乃至 $100$。任何试图在坐标轴上布置网格的算法，其自由度 $K^n$ 都会瞬间超越可观测宇宙中的原子总数。
2. **残缺边界与稀疏观测下的病态逆问题（Ill-Posed Inverse Problems）**：在真实海洋环流、地下油藏渗流或活体心血管超声测量中，我们往往既不知道完整的进出口边界条件，也不知道介质局部的渗透率或粘性系数，手里仅有若干散乱传感器传回的稀疏带噪观测数据。传统正向求解器由于缺失第 4 章 §4.4（Hadamard 适定性哲学）所要求的闭合定解条件，连第一步组装线性方程组都无从谈起。
3. **万次多工况调度的实时推理瓶颈**：在机翼气动外形实时寻优、核聚变托卡马克等离子体毫秒级磁控或全球集合数值天气预报中，每一次微调初值或几何参数，传统求解器都必须重新迭代数百万个时空网格步，耗时数小时甚至数天。

正是在这三大痛点的逼迫下，现代深度学习与偏微分方程数值分析激烈碰撞，催生了**科学机器学习（Scientific Machine Learning, SciML）**这一前沿交叉学科。作为一部追求物理本源与数学透明性的专著，本章绝不贩卖“深度神经网络即将取代一切传统偏微分方程算法”的盲目狂热，而是拿起泛函分析、算子谱理论与微分几何的手术刀，客观而深刻地回答四个核心科学问题：
- **何时能破壁？** 多层神经网络凭什么能在百维空间中摆脱 $K^n$ 指数魔咒？（Barron 空间与蒙特卡洛随机采样几何）
- **为何会折戟？** 为什么将物理残差直接塞进反向传播的朴素物理信息神经网络（PINNs），在反演隐藏流场参数时惊艳四座，却在面对高频亥姆霍兹波和流体陡峭激波时一败涂地？（神经正切核 NTK 谱偏差病灶与因果破局处方）
- **如何跨维跃迁？** 如何从“耗时数小时拟合单个初边值解”跃升到“毫秒级直接映射无穷维 Banach 函数空间”？（DeepONet 普遍算子逼近、Kolmogorov $N$-宽度与傅里叶神经算子 FNO 的零样本超分辨率机理）
- **怎样铸入灵魂？** 如何将光滑距离函数、精确外微分复形 $d^2 = 0$ 与哈密顿辛几何直接焊入神经网络骨架，实现机器精度零误差的物理硬约束？

---

## 31.1 维数灾难与逆问题困境：为什么百维偏微分方程逼迫人类寻找无网格新武器？

### 31.1.1 三个让传统网格法瞬间瘫痪的物理现场

让我们先走进三个真实而紧迫的物理与工程现场，看一看空间维数 $n$ 与观测数据的结构是如何将第 30 章精心建立的网格离散方法逼入绝境的。

**现场一：量子化学中的百维多电子定态薛定谔方程。**
在凝聚态物理与药物分子设计中，一个仅仅包含 $N_e = 34$ 个电子的小型有机分子或过渡金属团簇（在玻恩–奥本海默近似下固定原子核坐标 $R_\alpha$），其电子基态波函数 $\psi(r_1, r_2, \dots, r_{N_e})$ 是定义在 **102 维欧氏构型空间** $\Omega = \mathbb{R}^{3N_e}$（$n = 3 \times 34 = 102$）上的反对称函数，满足多体线性椭圆特征值方程：

$$\left(-\frac{\hbar^2}{2m_e}\sum_{a=1}^{N_e} \Delta_{r_a} - \sum_{a=1}^{N_e}\sum_{\alpha} \frac{Z_\alpha e^2}{|r_a - R_\alpha|} + \sum_{1\le a < b \le N_e} \frac{e^2}{|r_a - r_b|}\right)\psi(x) = E_0 \psi(x), \qquad x = (r_1,\dots,r_{N_e}) \in \mathbb{R}^n \tag{31.1}$$

注意方程 $(31.1)$ 中最后一项电子间库仑排斥势 $\frac{e^2}{|r_a - r_b|}$ 将所有 $N_e$ 个电子的三维坐标死死耦合在一起，使方程无法精确分离变量为单电子三维方程的直积。要达到化学反应热力学预测所需的“化学精度”（约 $1.6 \times 10^{-3}\text{ Hartree}$），必须直接在 102 维空间中捕捉电子相遇处 $|r_a - r_b| \to 0$ 的波函数尖点（Kato 尖点条件）。

**现场二：高维随机最优控制与百资产衍生品定价的 Hamilton–Jacobi–Bellman（HJB）方程。**
考虑一个由 $n = 50$ 个相互耦合的新能源微电网储能节点（或四足人形机器人全身 $n = 36$ 维关节位置-角速度状态 $x \in \mathbb{R}^n$）组成的受控随机动力系统 $dX_s = \mathbf{b}(X_s, \alpha_s)\,ds + \sigma(X_s)\,dW_s$。结合第 15 章 §15.1（Bellman 动态规划原理）与第 29 章 §29.1（Itô 公式），从状态 $(x,t)$ 出发的最小期望累积代价（值函数）$u(x,t)$ 满足二阶完全非线性/拟线性抛物 HJB 方程：

$$\partial_t u + \frac{1}{2}\operatorname{Tr}\!\big(\sigma(x)\sigma(x)^\top D^2 u(x,t)\big) + \min_{\alpha \in \mathcal{A}}\big\{\mathbf{b}(x,\alpha)\cdot\nabla u(x,t) + L(x,\alpha)\big\} = 0, \qquad (x,t) \in \mathbb{R}^n \times [0, T) \tag{31.2}$$

并附带终端时刻 $t = T$ 的代价条件 $u(x, T) = g(x)$。根据最优反馈律，控制器在每一时刻所需的实时最优动作 $\alpha^*(x,t)$ 直接取决于高维值函数当前的空间梯度 $-\nabla u(x,t)$。

**现场三：边界缺失的稀疏流场粒子图像测速（PIV）与颅内动脉瘤血流反演。**
在医院核磁共振相衬血管造影或实验室风洞烟雾可视化实验中，流体满足三维不可压缩 Navier–Stokes 方程组与示踪剂对流扩散方程。但医生根本不可能切开患者颅骨去精确测量动脉瘤上下游截面的逐点速度边界值 $g(x,t)$，也无法直接测量血液局部有效粘度 $\nu$ 与血管壁弹性顺应性，手里唯有一团造影剂浓度场 $c(x_l, t_l)$ 在几百个稀疏体素上的模糊采样值。对于传统有限元或有限体积求解器而言，这是一个**既缺边界条件、又缺本构参数、同时混杂观测噪声**的典型不适定反问题；传统伴随优化法（Adjoint Optimization）不仅需要在病态参数空间中反复调用成千上万次昂贵的正向网格求解器，一旦局部边界条件无法闭合，正向步进本身便宣告停摆。

### 31.1.2 定量解剖“维数灾难”与高维空间的诡异几何

为什么传统网格法一遇到 $n \ge 10$ 就会彻底崩溃？让我们算一笔最冷酷的算力账。

设求解域为单位 $n$ 维超立方体 $\Omega = [0, 1]^n \subset \mathbb{R}^n$。若在每个坐标轴方向上仅布置极为粗糙的 $K = 100$ 个等距网格点（空间步长 $h = 10^{-2}$），张量积网格的总自由度（节点数）为：

$$N_{\text{grid}} = K^n = 100^n \tag{31.3}$$

- 当 $n = 2$ 时，$N_{\text{grid}} = 10^4$，个人电脑毫秒级可解；
- 当 $n = 3$ 时，$N_{\text{grid}} = 10^6$，工作站数秒内可解；
- 当 $n = 10$（仅仅三个三体粒子的空间自由度加一维参数！）时，$N_{\text{grid}} = 10^{20}$——仅在内存中存下一个双精度浮点解向量（每个数占 8 字节），就需要 $8 \times 10^{20}\text{ Bytes} = 8 \times 10^8\text{ TB}$ 存储容量，超过全球数据中心内存总和！
- 当 $n = 100$ 时，$N_{\text{grid}} = 10^{200}$，而整个可观测宇宙中的重子（质子与中子）总数不过约 $10^{80}$ 个！

即便放弃均匀张量积网格，改用自适应有限元或任意固定线性子空间 $V_N$（$\dim V_N = N$）来逼近第 11 章建立的经典 Sobolev 空间 $H^s([0,1]^n)$ 单位球中的一般光滑函数，泛函分析中的经典 Kolmogorov 极小极大宽度定理也给出了铁面无私的逼近误差下界：

$$\inf_{\dim V_N = N} \sup_{\|u\|_{H^s([0,1]^n)} \le 1} \inf_{v \in V_N} \|u - v\|_{L^2([0,1]^n)} \asymp N^{-s/n} \tag{31.4}$$

由 $(31.4)$ 反解：欲使 $L^2$ 逼近误差不超过给定精度 $\varepsilon > 0$，线性方法所需的最小自由度必然满足 $N \asymp \varepsilon^{-n/s}$！除非目标函数的光滑阶数 $s$ 能随着空间维数 $n$ 同步增长（例如 $s \propto n$），否则只要 $s$ 固定（如二阶椭圆方程常见的 $H^2$ 正则性，$s = 2$），所需自由度对 $\varepsilon^{-1}$ 的幂次就会随 $n$ 指数级失控。

> **【几何透视：高维超立方体的“空壳与尖角”反直觉几何】**
> 我们的三维日常直觉在高维欧氏空间 $\mathbb{R}^n\ (n \gg 1)$ 中会彻底失灵。考察中心在原点、边长为 $2$ 的超立方体 $[-1, 1]^n$（体积为 $2^n$）：
> 1. **内切球坍缩为零**：其内切单位球 $B_1(0) = \{x \in \mathbb{R}^n : |x| \le 1\}$ 的体积为 $\omega_n = \frac{\pi^{n/2}}{\Gamma(n/2 + 1)}$。当 $n = 100$ 时，内切球占立方体体积的比例 $\frac{\omega_{100}}{2^{100}} \approx 1.87 \times 10^{-70}$——几乎为零！高维立方体的绝大部分体积都像刺猬的尖刺一样伸向 $2^{100}$ 个遥远的顶点角落（顶点到原点的欧氏距离高达 $\sqrt{n} = 10$！）。
> 2. **体积全部挤在薄皮边界层**：厚度仅为 $\delta = 0.05$ 的边界薄壳 $[-1,1]^n \setminus [-0.95, 0.95]^n$ 占据了整个 100 维立方体 $1 - 0.95^{100} \approx 99.4\%$ 的体积！
> 这意味着在高维空间中，任何试图“均匀铺满空间内部”的固定笛卡尔网格，不仅在数量上不可承受，在几何分布上也与真实物理场（往往集中在低维反应通道、对角相互作用流形或特定高斯测度典型集上）格格不入。

### 31.1.3 破局双剑：蒙特卡洛随机采样与 Barron 空间逼近定理

人类究竟靠什么数学武器撕开 $K^n$ 的指数铁幕？答案由两把相互咬合的利剑组成：**以概率期望积分替代网格黎曼求积**，以及**以非线性参数化脊函数叠加替代固定线性基展开**。

**第一把剑：蒙特卡洛（Monte Carlo）随机积分的维数无关收敛率。**
在偏微分方程的损失泛函或变分能量（如 $\int_\Omega |\nabla u|^2\,dx$）计算中，我们需要在 $n$ 维区域 $\Omega$ 上关于某个归一化概率测度 $\mu$（如均匀分布 $\mu(dx) = |\Omega|^{-1}dx$ 或高斯热核测度）计算积分 $I(g) = \int_\Omega g(x)\,\mu(dx) = \mathbb{E}_{X \sim \mu}[g(X)]$。摒弃规则网格，直接从 $\mu$ 中独立同分布地抽取 $M$ 个随机采样点 $\{X^{(m)}\}_{m=1}^M$，构造经验均值估计量 $\hat{I}_M = \frac{1}{M}\sum_{m=1}^M g(X^{(m)})$。利用独立随机变量方差的可加性，均方根积分误差立即可算：

$$\Big(\mathbb{E}\big|\hat{I}_M - I(g)\big|^2\Big)^{1/2} = \left(\frac{1}{M^2}\sum_{m=1}^M \mathbb{E}\big|g(X^{(m)}) - I(g)\big|^2\right)^{1/2} = \frac{\sqrt{\operatorname{Var}_\mu(g)}}{\sqrt{M}} = O(M^{-1/2}) \tag{31.5}$$

请凝视 $(31.5)$ 右端的指数 $-1/2$：虽然在低维（$n = 1, 2$）时，$M^{-1/2}$ 远不如梯形公式 $O(M^{-2/n})$ 或高斯求积快；但当 $n = 100$ 时，规则求积退化为毫无意义的 $O(M^{-0.02})$，而蒙特卡洛误差依然稳如泰山地按 $M^{-1/2}$ 下降——只要被积函数方差 $\operatorname{Var}_\mu(g)$ 对维数有界，采样复杂度就**彻底挣脱了维数 $n$ 的指数诅咒**！

读者或许会追问：既然第 29 章 §29.1 已经建立了抛物方程的 Feynman–Kac 随机路径积分公式 $u(x_0, t_0) = \mathbb{E}^{x_0}\!\left[e^{-\int_0^{t_0} V(X_s)\,ds} u_0(X_{t_0})\right]$，直接从单点 $x_0$ 放出 $M$ 条布朗运动轨迹不就能算百维线性 PDE 了吗？为什么还需要神经网络？原因在于：**纯 Feynman–Kac 蒙特卡洛只是“单点探测器”**。一旦遇到如 $(31.2)$ 所示的非线性 HJB 方程，演化途中的每一步漂移 $\mathbf{b}(X_s, \alpha^*(X_s, s))$ 都依赖路径上未知的全局梯度函数 $\nabla u(X_s, s)$！若在每条随机路径的每个时间步又分叉放出新一批蒙特卡洛子路径去估算梯度，计算树会在时间步数 $N_t$ 上按 $M^{N_t}$ 二度爆炸（所谓“嵌套蒙特卡洛灾难”）。因此，我们迫切需要一个**全局连续可微、参数量多项式可控且能同时表达高维函数及其导数**的函数表示器——多层人工神经网络 $u_\theta(x)$（这正是鄂维南、韩劼群与 Jentzen 于 2017 年开创 Deep BSDE 求解百维非线性抛物 PDE 的核心突破）。

**第二把剑：Barron 空间（Barron Space）与高维非线性自适应逼近。**
然而，刚才 $(31.4)$ 明明判了一般 $H^s$ 空间的死刑，凭什么换成一个两层神经网络

$$u_\theta(x) = c_0 + \sum_{m=1}^M a_m \sigma(w_m \cdot x + b_m), \qquad \theta = \{c_0, (a_m, w_m, b_m)_{m=1}^M\} \tag{31.6}$$

（其中 $w_m \in \mathbb{R}^n, a_m, b_m \in \mathbb{R}$，$\sigma : \mathbb{R} \to \mathbb{R}$ 为非线性激活函数），就能以维数无关的速率逼近高维函数呢？1993 年，Andrew R. Barron 从傅里叶调和分析视角揭开了谜底：两层神经网络张成的不是固定线性子空间，而是无穷维**方向脊函数（Ridge Functions，$x \mapsto \sigma(w\cdot x + b)$）字典上的非线性凸包**！固定线性基必须事先猜遍所有坐标方向组合，而神经元权重 $w_m \in \mathbb{R}^n$ 可以自适应旋转对准函数真正剧烈变化的少数特征超平面法向。

严格遵循本书全局傅里叶变换约定 $\hat{f}(\xi) = \int_{\mathbb{R}^n} e^{-ix\cdot\xi} f(x)\,dx$ 与逆变换 $f(x) = \frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} e^{ix\cdot\xi}\hat{f}(\xi)\,d\xi$，我们给出刻画这类“高维神经网络友好函数”的精确函数空间定义。

**定义 31.1（Barron 谱空间与傅里叶一阶矩范数）**
设 $\Omega \subset B_R(0) \subset \mathbb{R}^n$ 为包含在半径 $R > 0$ 闭球内的有界区域。称函数 $u : \Omega \to \mathbb{R}$ 属于 **Barron 谱空间** $\mathcal{B}(\Omega)$，若存在全空间可积傅里叶延拓 $u_{\text{ext}} : \mathbb{R}^n \to \mathbb{R}$（满足 $\widehat{u_{\text{ext}}} \in L^1(\mathbb{R}^n)$ 且 $u_{\text{ext}}|_{\Omega} = u$），使得如下**一阶傅里叶谱矩范数**有限：

$$\|u\|_{\mathcal{B}(\Omega)} := \inf_{u_{\text{ext}}|_{\Omega} = u} \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} \big(1 + R|\xi|\big)\,\big|\widehat{u_{\text{ext}}}(\xi)\big|\,d\xi < +\infty \tag{31.7}$$

为证明 Barron 逼近定理，我们先提炼一个几何图像极为透彻的 Hilbert 空间概率抽样引理——它完美展示了“如何用概率论证明确定性逼近存在性”。

**引理 31.1（Hilbert 空间凸包抽样 Maurey–Barron 引理）**
设 $\mathcal{H}$ 为实 Hilbert 空间，$G \subset \mathcal{H}$ 为有界字典集，满足 $\sup_{g \in G} \|g\|_{\mathcal{H}} \le B$。若元素 $u \in \overline{\operatorname{conv}}(G)$（即 $u$ 属于 $G$ 的闭凸包），则对任意正整数 $M \ge 1$，必存在 $M$ 个字典原子 $g_1, g_2, \dots, g_M \in G$，使得它们的等权平均满足：

$$\left\| u - \frac{1}{M}\sum_{m=1}^M g_m \right\|_{\mathcal{H}} \le \frac{\sqrt{B^2 - \|u\|_{\mathcal{H}}^2}}{\sqrt{M}} \le \frac{B}{\sqrt{M}} \tag{31.8}$$

**证明**：先设 $u = \sum_{j=1}^J p_j \tilde{g}_j$ 为有限凸组合（$\tilde{g}_j \in G,\ p_j \ge 0,\ \sum_{j=1}^J p_j = 1$）。以 $\{p_j\}$ 为离散概率分布，在 $G$ 上独立同分布地抽取 $M$ 个随机向量 $Z_1, \dots, Z_M$，使 $\mathbb{P}(Z_m = \tilde{g}_j) = p_j$。显然期望 $\mathbb{E}[Z_m] = u$。在 Hilbert 空间中利用独立零均值项 $Z_m - u$ 与 $Z_{m'} - u$（$m \neq m'$）内积期望为零的正交展开：

$$\mathbb{E}\left\| u - \frac{1}{M}\sum_{m=1}^M Z_m \right\|_{\mathcal{H}}^2 = \frac{1}{M^2}\sum_{m=1}^M \mathbb{E}\|Z_m - u\|_{\mathcal{H}}^2 = \frac{1}{M}\Big(\mathbb{E}\|Z_1\|_{\mathcal{H}}^2 - \|u\|_{\mathcal{H}}^2\Big) \le \frac{B^2 - \|u\|_{\mathcal{H}}^2}{M}$$

既然随机抽样的期望平方误差不超过 $\frac{B^2 - \|u\|_{\mathcal{H}}^2}{M}$，样本空间中**至少存在一组具体的实现** $(g_1, \dots, g_M) \in G^M$ 使得误差不超过该期望上界！对一般 $u \in \overline{\operatorname{conv}}(G)$，由闭凸包稠密性取极限即证 $(31.8)$。 $\blacksquare$

**定理 31.1（Barron 无维数灾难逼近定理，Barron 1993）**
设有界域 $\Omega \subset B_R(0) \subset \mathbb{R}^n$，$\mu$ 为 $\Omega$ 上的任意 Borel 概率测度，激活函数取 $\sigma(z) = \operatorname{ReLU}(z) = \max(0, z)$（或任意非多项式有界 S 型激活函数如 $\tanh(z)$）。若目标函数 $u \in \mathcal{B}(\Omega)$，则对任意隐层神经元个数 $M \ge 1$，存在形如 $(31.6)$ 的单隐层神经网络 $u_\theta$，使得 $L^2(\Omega, \mu)$ 逼近误差满足：

$$\|u - u_\theta\|_{L^2(\Omega, \mu)} \le \frac{4 \|u\|_{\mathcal{B}(\Omega)}}{\sqrt{M}} \tag{31.9}$$

且一阶 Sobolev 能量误差（当定义的二阶谱矩 $\|u\|_{\mathcal{B}^2(\Omega)} := \inf \frac{1}{(2\pi)^n}\int (1 + R|\xi| + R^2|\xi|^2)|\widehat{u_{\text{ext}}}(\xi)|\,d\xi < \infty$ 且激活函数光滑时）同样以 $O(M^{-1/2})$ 收敛，所有常数**完全独立于空间维数 $n$**！

**【证明几何策略 / 标度直觉】**
证明的精髓在于打通“傅里叶平面波 $\to$ 一维余弦脊波 $\to$ ReLU 折线铰链积分 $\to$ 凸包随机抽样”的四级几何阶梯：（1）傅里叶逆变换天然把高维函数 $u(x)$ 拆解为无穷多列沿频率方向 $\omega = \xi / |\xi| \in S^{n-1}$ 传播的一维平面波 $\cos(\xi\cdot x + \vartheta(\xi))$；（2）在有界球 $|x| \le R$ 内，投影内积 $z = (\xi/|\xi|)\cdot x$ 被锁死在一维有限区间 $[-R, R]$ 上；（3）在一维区间上，任何光滑余弦曲线都可以通过分部积分（泰勒余项积分恒等式）精确表示为无穷多个不同偏置位置 $t$ 的 ReLU 折角函数 $\max(0, \pm z - t)$ 的线性积分叠加！（4）将频率空间积分与一维偏置积分合并为一个联合概率测度，目标函数 $u(x)$ 就化身为有界 ReLU 神经元字典闭凸包中的一个点，直接调用引理 31.1 瞬间收获 $M^{-1/2}$！

**证明（ReLU 激活函数情形核心推导）**：
任取达到近似下确界的延拓（仍记作 $u$），将复谱极坐标分解为 $\hat{u}(\xi) = |\hat{u}(\xi)| e^{i\vartheta(\xi)}$。由于 $u(x)$ 为实值函数，对逆变换取实部并减去原点值 $u(0)$：

$$u(x) - u(0) = \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n \setminus \{0\}} \Big(\cos(\xi\cdot x + \vartheta(\xi)) - \cos\vartheta(\xi)\Big) |\hat{u}(\xi)|\,d\xi \tag{31.10}$$

对每个固定非零频率 $\xi \neq 0$，记单位方向向量 $\omega_\xi = \frac{\xi}{|\xi|} \in S^{n-1}$，标量投影坐标 $z = \omega_\xi \cdot x \in [-R, R]$（因 $x \in \Omega \subset B_R(0)$），并定义一维辅助函数 $h_\xi(z) := \cos(|\xi| z + \vartheta(\xi)) - \cos\vartheta(\xi)$。显然 $h_\xi(0) = 0$。对 $z \in [0, R]$ 与 $z \in [-R, 0]$ 分别在 $0$ 处应用带积分余项的一阶泰勒展开（注意 $\operatorname{ReLU}(z - t) = (z - t)_+$）：

$$h_\xi(z) = h_\xi'(0) z + \int_0^R h_\xi''(t)\,\sigma(z - t)\,dt + \int_0^R h_\xi''(-t)\,\sigma(-z - t)\,dt$$

其中一次线性项自身可写为两个 ReLU 之差 $z = \sigma(z) - \sigma(-z)$（或并入偏置），且 $|h_\xi'(0)| = |\xi|\,|\sin\vartheta(\xi)| \le |\xi|$，二阶导数 $|h_\xi''(\pm t)| = |\xi|^2 |\cos(\mp|\xi|t + \vartheta(\xi))| \le |\xi|^2$。然而若直接积分 $|\xi|^2$ 会要求二阶谱矩；Barron 的巧妙之处在于利用区间上 $|h_\xi(z)| \le \min(2, |\xi|R)$，对一维函数 $g(s) = \cos(s + \vartheta) - \cos\vartheta$ 在无量纲区间 $s = |\xi|z \in [-|\xi|R, |\xi|R]$ 上作缩放分解，或对低频 $|\xi|R \le 1$ 展开、高频 $|\xi|R > 1$ 分段截断，易证对一切 $z \in [-R, R]$，$h_\xi(z)$ 可表示为字典原子 $\pm 2 R|\xi| \sigma\big(\pm \frac{\omega_\xi \cdot x - t}{R}\big)$ 关于某个归一化一维概率测度 $\nu_\xi(dt)$ 的积分，且原子在 $L^\infty(\Omega)$（从而在 $L^2(\Omega, \mu)$）上的范数一致受控于 $4 R |\xi|$。

代回 $(31.10)$，令总归一化常数 $C_u = \frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} R|\xi|\,|\hat{u}(\xi)|\,d\xi \le \|u\|_{\mathcal{B}(\Omega)}$，定义联合概率测度 $d\mathbb{P}(\xi, t, s) \propto \frac{1}{(2\pi)^n} R|\xi|\,|\hat{u}(\xi)|\,d\xi\,\nu_\xi(dt)$，则 $u(x) - u(0)$ 精确落入字典

$$G = \Big\{ x \longmapsto s \cdot 4 C_u \,\sigma(w \cdot x + b) \;\Big|\; s \in \{-1, +1\},\ |w| \le R^{-1},\ |b| \le 1 \Big\}$$

在 Hilbert 空间 $\mathcal{H} = L^2(\Omega, \mu)$ 中的闭凸包 $\overline{\operatorname{conv}}(G)$ 内！由于在 $|x| \le R$ 上 $|\sigma(w\cdot x + b)| \le |w|R + |b| \le 2$，经过精细常数收紧（一维折线最佳逼近常数不超过 $4 C_u$），$\sup_{g \in G}\|g\|_{L^2(\mu)} \le 4\|u\|_{\mathcal{B}(\Omega)}$。最后对 $u - u(0)$ 应用引理 31.1，取常数偏置 $c_0 = u(0)$，利用正齐次性 $\frac{1}{M} \cdot 4 C_u \sigma(w_m\cdot x + b_m) = a_m \sigma(w_m\cdot x + b_m)$ 吸收外层系数，立即证得 $(31.9)$！ $\blacksquare$

**定理假设失效的冷静边界：神经网络并没有消灭整个 $H^s$ 的维数灾难！**
初学者常误以为定理 31.1 推翻了经典下界 $(31.4)$。让我们用 Cauchy–Schwarz 不等式算清 Barron 空间 $\mathcal{B}(\mathbb{R}^n)$ 与第 10、11 章 Sobolev 空间 $H^s(\mathbb{R}^n)$ 的精确包含关系：

$$\int_{\mathbb{R}^n} (1 + |\xi|)|\hat{u}(\xi)|\,d\xi = \int_{\mathbb{R}^n} \big(1 + |\xi|^2\big)^{s/2}|\hat{u}(\xi)| \cdot \frac{1 + |\xi|}{\big(1 + |\xi|^2\big)^{s/2}}\,d\xi \le \|u\|_{H^s} \left(\int_{\mathbb{R}^n} \frac{(1+|\xi|)^2}{(1+|\xi|^2)^s}\,d\xi\right)^{1/2}$$

右侧球极坐标积分 $\int_0^\infty \frac{(1+\rho)^2}{(1+\rho^2)^s} \rho^{n-1}\,d\rho$ 收敛当且仅当 $2s - 2 - (n - 1) > 1$，即：

$$s > \frac{n}{2} + 1 \tag{31.11}$$

这揭示了一个极其深刻的几何真相：如果一个高维函数向**所有 $S^{n-1}$ 球面角度均匀散射高频能量**（如高维棋盘格高频驻波 $\prod_{i=1}^n \sin(k x_i)$，其频率集中在 $|\xi| = \sqrt{n}k$ 角落且随维数急剧膨胀），它的 Barron 范数本身按 $O(C^n)$ 指数爆炸，神经网络同样无能为力！反之，若一个百维函数是由少数低维光滑相互作用叠加复合而成——例如量子多体对势 $\sum_{a<b} \phi(|r_a - r_b|)$、高斯径向波包 $e^{-|x|^2/2}$（其 Barron 范数对 $n$ 多项式有界！见习题 31.1），或是系数与终端条件属于 Barron 空间的半线性抛物 PDE 解（鄂维南、Ma、Wu 等证明此类 PDE 保持 Barron 正则性传播），则它们恰好栖居在避开各向同性振荡恶魔的“**高维 Barron 绿洲**”之中！

![图 31.1：网格张量积维数灾难与 Barron 空间自适应脊函数蒙特卡洛逼近几何](./img/fig_31_1.png)

*图 31.1 维数灾难的几何根源与 Barron 空间无网格破局机制。(a) 张量积网格自由度 $100^n$ 的指数爆炸及高维超立方体质量向边界薄壳集中的空心几何；(b) 固定正交网格与自适应旋转对准特征方向的神经元脊函数 $\sigma(w_m\cdot x + b_m)$ 对比；(c) 线性子空间逼近率 $O(M^{-s/n})$ 随维数 $n$ 恶化停滞，而 Barron 空间函数的脊波蒙特卡洛逼近保持维数无关的 $O(M^{-1/2})$ 收敛斜率。*

---

## 31.2 强形式 PINNs vs 弱形式 Deep Ritz：自动微分、谱偏差病灶与多尺度破局

既然深度神经网络 $u_\theta(x)$ 为我们提供了一族生活在无穷维函数空间中的光滑非线性试探流形 $\mathcal{M}_\Theta = \{ u_\theta : \theta \in \mathbb{R}^P \}$，那么在没有空间网格的情况下，偏微分方程的控制律究竟该如何转化为参数 $\theta$ 的优化目标？有趣的是，科学机器学习走出的两条主流技术路线，分毫不差地重演了本书第 1 章 §1.1（局部点态偏微分守恒律）与第 1 章 §1.4、第 12 章 §12.1（全局能量泛函变分原理）的百年双轨制：**强形式物理信息神经网络（PINNs）**与**弱形式变分 Deep Ritz 方法**。

### 31.2.1 强形式 PINNs：反向自动微分与流场隐藏物理反演

考虑有界时空或纯空间区域 $\Omega \subset \mathbb{R}^n$ 上的非线性偏微分方程边值问题（若含时间变量 $t \in [0, T]$，可将 $(x, t) \in \Omega \times (0, T)$ 合并视作 $(n+1)$ 维广义时空坐标）：

$$\begin{cases}
\mathcal{N}[u; \Lambda](x) = f(x), & x \in \Omega, \\
\mathcal{B}[u](x) = g(x), & x \in \partial\Omega,
\end{cases} \tag{31.12}$$

其中 $\mathcal{N}[\cdot; \Lambda]$ 为含物理本构参数向量 $\Lambda$（正向问题中 $\Lambda$ 已知；反问题中 $\Lambda$ 未知待定！）的偏微分算子，$\mathcal{B}[\cdot]$ 为边界（及初始）算子。

Raissi、Perdikaris 与 Karniadakis（2019）系统确立的**物理信息神经网络（Physics-Informed Neural Networks, PINNs）**框架直接采用 $L^2$ 最小二乘强形式：在区域内部抽取 $M_r$ 个蒙特卡洛配置点（Collocation Points）$\{x_r^{(i)}\}_{i=1}^{M_r} \subset \Omega$，在边界抽取 $M_b$ 个采样点 $\{x_b^{(j)}\}_{j=1}^{M_b} \subset \partial\Omega$，若有实验传感器散点观测 $\{x_d^{(l)}, u_{\text{obs}}^{(l)}\}_{l=1}^{M_d}$，则构造复合经验损失函数：

$$\mathcal{L}_{\text{PINN}}(\theta, \Lambda) = \underbrace{\frac{1}{M_r}\sum_{i=1}^{M_r} \big|\mathcal{N}[u_\theta; \Lambda](x_r^{(i)}) - f(x_r^{(i)})\big|^2}_{\mathcal{L}_r(\theta, \Lambda)\text{：内部 PDE 物理残差}} + \lambda_{\text{bc}} \underbrace{\frac{1}{M_b}\sum_{j=1}^{M_b} \big|\mathcal{B}[u_\theta](x_b^{(j)}) - g(x_b^{(j)})\big|^2}_{\mathcal{L}_b(\theta)\text{：软边界条件惩罚}} + \lambda_{\text{data}} \underbrace{\frac{1}{M_d}\sum_{l=1}^{M_d} \big|u_\theta(x_d^{(l)}) - u_{\text{obs}}^{(l)}\big|^2}_{\mathcal{L}_d(\theta)\text{：稀疏实验数据同化}} \tag{31.13}$$

**关键引擎辨析：自动微分（Automatic Differentiation）绝非有限差分！**
为什么 $u_\theta(x)$ 能在无网格散点 $x_r^{(i)}$ 上算出拉普拉斯 $\Delta u_\theta = \sum_{k=1}^n \partial_{x_k}^2 u_\theta$？这完全归功于现代深度学习框架（PyTorch / JAX）底层的**计算图自动微分（Autodiff）**。设 $L$ 层前馈网络为 $z^{(0)} = x,\ z^{(\ell)} = \sigma(W^{(\ell)} z^{(\ell-1)} + b^{(\ell)}),\ u_\theta(x) = W^{(L)} z^{(L-1)} + b^{(L)}$（激活函数必须取无穷阶光滑函数如 $\tanh(z)$ 或 $\operatorname{SiLU}(z) = \frac{z}{1+e^{-z}}$；**切忌在二阶强形式 PINNs 中使用分片线性的 $\operatorname{ReLU}(z)$**，因为 $\operatorname{ReLU}''(z) = \delta_0(z)$ 在几乎处处恒等于零，会导致计算图算出的 $\Delta u_\theta(x) \equiv 0$ 彻底失明！）。自动微分沿前向复合链精确执行雅可比矩阵链式乘法，吐出的是**无任何网格步长截断误差 $O(h^p)$、达到机器浮点精度的精确解析导数**！

然而，从计算复杂度角度审视，二阶导数正是强形式 PINNs 在高维空间中的沉重枷锁：反向模式自动微分（Backpropagation）只需 **1 次**图回传即可算出标量场 $u_\theta : \mathbb{R}^n \to \mathbb{R}$ 的全部 $n$ 维一阶梯度 $\nabla u_\theta(x) \in \mathbb{R}^n$；但要计算拉普拉斯算子 $\Delta u_\theta(x) = \operatorname{Tr}(D^2 u_\theta(x)) = \sum_{k=1}^n \partial_{x_k}(\mathbf{e}_k^\top \nabla u_\theta)$，标准逐分量求导需要再做 **$n$ 次**独立的反向图遍历！当 $n = 100$ 时，每次迭代构建二阶计算图的显存与耗时将暴涨百倍（近年来需借助随机向量 $v \sim \mathcal{N}(0, I_n)$ 的前向-反向 Hessian 向量积 Hutchinson 迹估计 $\Delta u_\theta(x) = \mathbb{E}_v[v^\top D^2 u_\theta(x) v]$ 或可分离 Taylor 模式来缓解）。

> **【物理洞察：Hidden Fluid Mechanics——仅凭一团烟雾反演未知流场与粘度】**
> 如果只拿 PINNs 去算边界条件一应俱全的二维矩形泊松方程，它既慢又不如谱方法精确；**PINNs 真正不可替代的杀手锏在于解决传统求解器束手无策的数据-物理融合反问题**！
> 想象 Raissi、Yazdani 与 Karniadakis（*Science*, 2020）展示的经典物理现场：在三维复杂动脉血管或绕流尾迹局部观测窗 $\Omega_{\text{obs}} \times [0, T]$ 内，我们只测到了被动输运染料浓度 $c(x,t)$ 的稀疏快照，既不知道观测窗四周的进出口速度边界值，也不知道流体速度 $\mathbf{u}(x,t)$、压力 $p(x,t)$，甚至连流体的运动粘性系数 $\nu$ 与分子扩散率 $\kappa$ 都是未知数！
> 在 $(31.13)$ 框架下，我们甚至**完全不需要边界项 $\mathcal{L}_b$**！只需构建一个输入 $(x, t)$、同时输出 $(\mathbf{u}_\theta, p_\theta, c_\theta)$ 的神经网络，将未知标量 $(\nu, \kappa)$ 注册为与网络权重同步梯度下降的可学习参数，在局部观测窗内同时施加染料输运残差与不可压缩 Navier–Stokes 残差：
> $$r_c = \partial_t c_\theta + \mathbf{u}_\theta\cdot\nabla c_\theta - \kappa\Delta c_\theta, \quad \mathbf{r}_{\text{NS}} = \partial_t \mathbf{u}_\theta + (\mathbf{u}_\theta\cdot\nabla)\mathbf{u}_\theta + \nabla p_\theta - \nu\Delta\mathbf{u}_\theta, \quad r_{\text{div}} = \nabla\cdot\mathbf{u}_\theta$$
> 奇迹发生了：为了同时让预测浓度 $c_\theta$ 贴合实验照片 $\mathcal{L}_d \to 0$ 并令上述三个偏微分残差归零，浓度等值面的弯曲拉伸直接锁定了切向与法向速度分量 $\mathbf{u}_\theta$，速度场的加速度与粘性耗散又通过动量平衡唯一反推出压力梯度 $\nabla p_\theta$ 以及真实物理参数 $(\nu, \kappa)$！正向与逆向问题在同一个无网格损失地形上被一锅端平。

### 31.2.2 弱形式变分 Deep Ritz 方法：重返能量地形碗底

面对强形式 PINNs 二阶导数开销昂贵以及无法处理间断系数粗糙介质的弱点，鄂维南（Weinan E）与于冰（Bing Yu）于 2018 年提出了**深度里兹方法（Deep Ritz Method）**——直接将第 12 章 §12.1（Dirichlet 原理与变分直接法）嫁接到深度残差网络上！

考察具有对称椭圆变分结构的边值问题（例如第 12 章 §12.2 的非均质各向异性扩散反应方程 $-\nabla\cdot(A(x)\nabla u) + V(x)u = f(x)$，边界 $u|_{\partial\Omega} = g$，其中矩阵 $A(x)$ 一致正定，$V(x) \ge 0$）。其精确弱解 $u^* \in H^1(\Omega)$ 等价于能量泛函

$$\mathcal{E}(u) = \int_\Omega \left(\frac{1}{2} A(x)\nabla u(x)\cdot\nabla u(x) + \frac{1}{2} V(x)|u(x)|^2 - f(x) u(x)\right)dx$$

在满足迹条件 $u|_{\partial\Omega} = g$ 的容许流形上的唯一全局极小点！Deep Ritz 用蒙特卡洛散点积分离散该能量（若采用软罚边界，则附加边界罚项 $\beta$；更优雅的零超参硬边界构造见 §31.4.1）：

$$\widehat{\mathcal{E}}_{\text{Ritz}}(\theta) = \frac{|\Omega|}{M_r}\sum_{i=1}^{M_r} \left(\frac{1}{2} A(x_r^{(i)})\nabla u_\theta(x_r^{(i)})\cdot\nabla u_\theta(x_r^{(i)}) + \frac{1}{2}V(x_r^{(i)})\big|u_\theta(x_r^{(i)})\big|^2 - f(x_r^{(i)})u_\theta(x_r^{(i)})\right) + \frac{\beta|\partial\Omega|}{2 M_b}\sum_{j=1}^{M_b}\big|u_\theta(x_b^{(j)}) - g(x_b^{(j)})\big|^2 \tag{31.14}$$

> **【几何透视：强形式点态拉扯 vs 弱形式能量滑谷】**
> 将 Deep Ritz $(31.14)$ 与强形式 PINN $(31.13)$ 并排对照，第 12 章变分弱解理论的深刻威力跃然纸上：
> 1. **导数阶数腰斩，畅行百维空间**：$(31.14)$ 中最高只出现**一阶空间梯度 $\nabla u_\theta$**！无论空间维数 $n$ 是 20 还是 100，每次迭代仅需 **1 次**反向传播即可同时算出全部梯度分量，显存占用降低一个数量级以上（注意此时激活函数若选 $\operatorname{ReLU}(z)$ 则梯度分片常值，选三次样条激活 $\operatorname{ReLU}^3(z) = \max(0,z)^3$ 或 $\tanh(z)$ 则光滑性极佳）。
> 2. **天然免疫粗糙介质界面奇点**：重温第 12 章 §12.2 的复合材料渗流——当电导率 $A(x)$ 跨内部界面 $\Sigma$ 从 $1$ 跳变到 $100$ 时，真解的一阶法向导数发生折射跳变，二阶导数在 $\Sigma$ 上爆破为无穷大 Dirac $\delta_\Sigma$ 分布！强形式 PINN 在界面附近计算 $-\nabla\cdot(A\nabla u_\theta)$ 会遭遇剧烈振荡发散；而 Deep Ritz 积分的仅仅是有界可积函数 $A(x)|\nabla u_\theta|^2$，能量极小化自动在界面上弱收敛出自发的法向通量连续性 $[A\nabla u \cdot \boldsymbol{\nu}]_\Sigma = 0$！
> 3. **需要注意的动态采样陷阱**：若固定一批有限的静态采样点 $\{x_r^{(i)}\}_{i=1}^{M_r}$ 去极小化 $(31.14)$（注意其中 $-f u_\theta$ 项线性无下界！），高容量神经网络会在非采样空隙处长出极窄的负向针刺（使采样点处 $\nabla u_\theta \approx 0$ 而测试点处 $u_\theta \to -\infty$）投机压低经验能量！因此，**Deep Ritz 在每一步随机梯度下降（SGD / Adam）中必须重新独立抽取全新的蒙特卡洛批次样本**，用随机重采样抹除固定点过拟合漏洞。

![图 31.2：PINNs 强形式点态残差与流场染料反演 vs Deep Ritz 弱形式能量地形几何对比](./img/fig_31_2.png)

*图 31.2 强形式 PINNs 反问题同化机制与弱形式 Deep Ritz 变分能量几何对比。(a) PINNs 利用计算图精确自动微分将残缺边界下的稀疏染料浓度观测 $c_{\text{obs}}$ 与 Navier–Stokes 偏微分残差耦合，同步反演隐藏速度场 $\mathbf{u}_\theta$、压力场 $p_\theta$ 及未知参数 $(\nu, \kappa)$；(b) 在跨界面 $\Sigma$ 电导率跳变的粗糙介质中，强形式二阶导数在折角处触发 $\delta_\Sigma$ 奇点振荡，而基于一阶梯度 $\nabla u_\theta$ 的变分 Deep Ritz 在 $H^1(\Omega)$ 能量碗中稳健收敛至满足自然通量折射律 $[A\nabla u\cdot\boldsymbol{\nu}]_\Sigma = 0$ 的真实弱解。*

### 31.2.3 PDE 理论家的冷静 X 光诊断：谱偏差（Spectral Bias）与激波惨败之谜

现在，让我们摘下滤镜，直面科学机器学习早期最令人困惑的“翻车现场”：
1. **高频振荡惨案**：用标准全连接 Tanh 网络 PINN 求解一维区间 $[0, 1]$ 上极其简单的双频泊松方程 $-u''(x) = (2\pi)^2\sin(2\pi x) + 0.1(50\pi)^2\sin(50\pi x)$（真解 $u^*(x) = \sin(2\pi x) + 0.1\sin(50\pi x)$），或者二维高频 Helmholtz 声散射方程 $-\Delta u - k^2 u = f\ (k \ge 30)$。训练数万步后，低频基波 $\sin(2\pi x)$ 早已分毫不差，但高频波纹 $0.1\sin(50\pi x)$ 却像被冻结了一样死活学不出来，甚至整个解坍缩为零！
2. **双曲激波与长时演化惨案**：用朴素时空采样 PINN 求解第 14 章小粘性 Burgers 方程 $\partial_t u + u\partial_x u = \nu\partial_x^2 u\ (\nu = 10^{-4}/\pi)$ 或 Allen–Cahn 相分离方程，哪怕训练十万步，网络要么把锋利的激波抹成平缓斜坡，要么在 $t > 0.4$ 之后彻底偏离物理真解！

为什么拥有“普遍逼近能力”的神经网络会在这些基础 PDE 上折戟沉沙？**逼近存在性（$\exists \theta^*$）绝不等于梯度下降可达性（$\theta(t) \to \theta^*$）**！利用 Jacot 等人（2018）创立、Wang–Yu–Perdikaris（2021–2022）引入 PDE 诊断的**神经正切核（Neural Tangent Kernel, NTK）谱理论**，我们可以像拍 X 光片一样看穿病灶。

**定义 31.2（PINNs 经验神经正切核矩阵与连续积分核）**
考虑线性偏微分边值问题 $\mathcal{L} u = f\ (x \in \Omega)$，$u = g\ (x \in \partial\Omega)$，网络参数 $\theta \in \mathbb{R}^P$ 在梯度流 $\frac{d\theta}{dt} = -\nabla_\theta \mathcal{L}_{\text{PINN}}(\theta)$ 下演化。记内部残差向量 $\mathbf{r}_r(t) = \big(\mathcal{L}u_{\theta(t)}(x_r^{(i)}) - f(x_r^{(i)})\big)_{i=1}^{M_r} \in \mathbb{R}^{M_r}$，边界残差向量 $\mathbf{r}_b(t) = \big(u_{\theta(t)}(x_b^{(j)}) - g(x_b^{(j)})\big)_{j=1}^{M_b} \in \mathbb{R}^{M_b}$。定义分块对称半正定 **PINN 神经正切核矩阵** $\mathbf{K}(t) \in \mathbb{R}^{(M_r+M_b)\times(M_r+M_b)}$ 为：

$$\mathbf{K}(t) = \begin{pmatrix} \mathbf{K}_{rr}(t) & \mathbf{K}_{rb}(t) \\ \mathbf{K}_{br}(t) & \mathbf{K}_{bb}(t) \end{pmatrix}, \qquad \begin{aligned}
(\mathbf{K}_{rr})_{ii'} &= \frac{2}{M_r}\nabla_\theta\big(\mathcal{L}u_\theta(x_r^{(i)})\big)^\top \nabla_\theta\big(\mathcal{L}u_\theta(x_r^{(i')})\big), \\
(\mathbf{K}_{bb})_{jj'} &= \frac{2}{M_b}\nabla_\theta u_\theta(x_b^{(j)})^\top \nabla_\theta u_\theta(x_b^{(j')}),
\end{aligned} \tag{31.15}$$

以及混合块 $(\mathbf{K}_{rb})_{ij} = \frac{2}{\sqrt{M_r M_b}}\nabla_\theta\big(\mathcal{L}u_\theta(x_r^{(i)})\big)^\top \nabla_\theta u_\theta(x_b^{(j)})$（当 $\lambda_{\text{bc}}=1$ 时；一般 $\lambda_{\text{bc}}$ 则在边界梯度侧乘 $\sqrt{\lambda_{\text{bc}}}$）。

**定理 31.2（PINNs 残差梯度流的 NTK 谱分层与梯度失衡律）**
在连续梯度流 $\frac{d\theta}{dt} = -\nabla_\theta \mathcal{L}_{\text{PINN}}(\theta)$ 下，复合残差满足精确演化方程：

$$\frac{d}{dt}\begin{pmatrix} \mathbf{r}_r(t) \\ \sqrt{\lambda_{\text{bc}}}\,\mathbf{r}_b(t) \end{pmatrix} = -\mathbf{K}(t)\begin{pmatrix} \mathbf{r}_r(t) \\ \sqrt{\lambda_{\text{bc}}}\,\mathbf{r}_b(t) \end{pmatrix} \tag{31.16}$$

特别地，在标准高斯参数初始化（NTK 宽网络无穷宽极限 $M \to \infty$，此时 $\mathbf{K}(t) \to \mathbf{K}^\infty$ 在训练全程保持为常定正算子）下，设网络函数核 $K_u(x, x') := \lim_{M\to\infty}\langle \nabla_\theta u_\theta(x), \nabla_\theta u_\theta(x')\rangle$ 在一维周期环面 $\mathbb{T} = [0, 1)$ 上具有平移近似不变本征谱分解 $K_u(x, x') = \sum_{k\in\mathbb{Z}} \mu_k^{(u)} e^{2\pi i k (x-x')}$。则：
1. **标准 MLP 的低频谱偏差（Spectral Bias）**：对于 ReLU 网络，函数核特征值呈代数速降 $\mu_k^{(u)} \asymp |k|^{-2}$（球面上 $|k|^{-(n+1)}$）；对于光滑 $\tanh$ 网络，特征值呈**超代数/指数级速降** $\mu_k^{(u)} \asymp e^{-c|k|}$！因此纯函数回归中第 $k$ 阶频率分量的指数收敛速率 $\mu_k^{(u)}$ 随波数 $|k|$ 增大而急剧归零。
2. **微分算子诱导的多尺度病态条件数与边界梯度淹没**：对二阶椭圆算子 $\mathcal{L} = -\partial_x^2$，由于微分与参数梯度可交换 $\nabla_\theta(\mathcal{L}u_\theta(x)) = \mathcal{L}_x \nabla_\theta u_\theta(x)$，内部残差核精确等于两侧同时作用二阶算子：

$$K_{rr}(x, x') = \mathcal{L}_x \mathcal{L}_{x'} K_u(x, x') = \sum_{k \in \mathbb{Z}} (2\pi k)^4 \mu_k^{(u)} e^{2\pi i k(x-x')} \tag{31.17}$$

若源项含高频波数 $k_{\text{high}} \gg 1$，一方面对于 $\tanh$ 网络，指数衰减因子 $e^{-c|k|}$ 依然彻底压垮多项式因子 $(2\pi k)^4$，致使高频残差模态特征值 $\lambda_k^{(rr)} = (2\pi k)^4 \mu_k^{(u)} \ll \lambda_1^{(rr)}$，产生极端病态刚性（条件数 $\kappa(\mathbf{K}) \gg 10^8$）；另一方面，内部残差总平均收敛率 $\operatorname{Tr}(\mathbf{K}_{rr})/M_r$ 与边界条件平均收敛率 $\operatorname{Tr}(\mathbf{K}_{bb})/M_b$ 之间产生高达 $O(k_{\text{eff}}^4)$ 的悬殊鸿沟！当 $\lambda_{\text{bc}} = 1$ 时，$\nabla_\theta \mathcal{L}_r$ 彻底淹没 $\nabla_\theta \mathcal{L}_b$，迫使网络忽略边界条件、收敛到满足 $-\Delta u = f$ 局部平衡却完全违背边界值的伪解！

**【证明几何策略 / 标度直觉】**
公式 $(31.16)$ 只是链式法则 $\frac{d}{dt} u_{\theta(t)}(x) = \nabla_\theta u_\theta(x)^\top \frac{d\theta}{dt}$ 的直接推论；真正发人深省的是它揭示的无穷维优化地形几何：在参数空间里，低频平滑形变对应着极为陡峭的抛物山谷壁（大特征值 $\lambda_{\max}$，步长 $\eta$ 被迫受限于 $\eta < 2/\lambda_{\max}$ 否则数值爆炸），而高频精细褶皱对应着近乎水平的狭长谷底（极小特征值 $\lambda_{\min}$）。受最大特征值钳制的小学习率乘以极小特征值，令高频误差按 $\exp(-\eta \lambda_{\min} N_{\text{step}}) \approx 1$ 停滞不前！而对于无粘激波极限 $\nu \to 0$，更叠加了第 10 章 §10.2 与第 14 章 §14.1 的根本矛盾：强形式残差 $|\partial_t u + u\partial_x u|^2$ 是**非守恒型平方点态范数**，在光滑网络逼近间断面时，梯度集中在宽度 $\delta \ll 1$ 的薄层内按 $\delta^{-2}$ 尖峰化，既破坏了决定真实激波速度的积分分部平衡（Rankine–Hugoniot 条件必须写成散度积分 $\partial_t u + \partial_x(\frac{1}{2}u^2) = 0$ 才成立！），又违反了双曲特征线单向推进的时间因果律。

**证明**：对内部残差第 $i$ 分量求时间导数，代入梯度流 $\dot{\theta} = -\nabla_\theta(\mathcal{L}_r + \lambda_{\text{bc}}\mathcal{L}_b) = -\frac{2}{M_r}\sum_{i'}\nabla_\theta(\mathcal{L}u_\theta(x_r^{(i')})) r_{r,i'} - \frac{2\lambda_{\text{bc}}}{M_b}\sum_{j'}\nabla_\theta u_\theta(x_b^{(j')}) r_{b,j'}$，立即由 $(31.15)$ 的内积定义得到 $(31.16)$ 第一行；对 $\sqrt{\lambda_{\text{bc}}}\,\mathbf{r}_b$ 求导同理得第二行。在环面光滑核情形，由参数求导与空间求导可交换性 $\partial_x^2 \nabla_\theta u_\theta(x) = \nabla_\theta(\partial_x^2 u_\theta(x))$，将傅里叶级数逐项求两次 $x$ 导数与两次 $x'$ 导数，每个因子弹出 $(-4\pi^2 k^2)$，相乘即得 $(2\pi k)^4 \mu_k^{(u)}$，即 $(31.17)$。至于 ReLU 单隐层核 $K_u(x,x')$，直接计算期望 $\mathbb{E}_{w\sim\mathcal{N}(0,I)}[\mathbf{1}_{w\cdot x > 0}\mathbf{1}_{w\cdot x' > 0}(x\cdot x')]$ 给出含夹角反余弦折角核 $\frac{1}{2\pi}(\sin\vartheta + (\pi-\vartheta)\cos\vartheta)$，其在 $\vartheta = 0$ 处二阶导数跳变，由第 10 章 §10.3 傅里叶衰减字典知特征值按 $|k|^{-2}$ 衰减；而实解析函数 $\tanh(w\cdot x + b)$ 生成带状全纯延拓核，傅里叶系数必然指数衰减 $\mu_k^{(u)} \lesssim e^{-c|k|}$。 $\blacksquare$

### 31.2.4 对症下药的三大数学破局处方

一旦用 PDE 与谱理论找准了病根，我们就不再需要盲目“炼丹调参”，而是能开出三剂精准的数学处方：

**处方一：随机傅里叶特征位置编码（Random Fourier Features, Tancik et al. 2020）——重塑可调带宽平移不变 NTK。**
既然谱偏差源于第一层线性内积 $w\cdot x$ 难以在有限权重范数下激发高波数振荡，我们在输入坐标 $x \in \mathbb{R}^n$ 进入 MLP 之前，先嵌入一层**固定的随机傅里叶特征映射** $\gamma : \mathbb{R}^n \to \mathbb{R}^{2m}$：

$$\gamma(x) = \Big[\cos(2\pi B x)^\top,\ \sin(2\pi B x)^\top\Big]^\top \in \mathbb{R}^{2m}, \qquad B_{jl} \overset{\text{i.i.d.}}{\sim} \mathcal{N}(0, \sigma_f^2) \tag{31.18}$$

其中矩阵 $B \in \mathbb{R}^{m \times n}$ 在初始化时从标准差为 $\sigma_f > 0$ 的高斯分布抽取后冻结不变。它的几何妙处何在？计算任意两点升维到单位超球面 $(\mathbb{S}^1)^m$ 后的欧氏内积，由余弦差角公式与大数定律（Bochner 正定平稳核定理！）：

$$\frac{1}{m}\gamma(x)^\top \gamma(x') = \frac{1}{m}\sum_{j=1}^m \cos\!\big(2\pi \mathbf{b}_j \cdot (x - x')\big) \xrightarrow{m \to \infty} \mathbb{E}_{\mathbf{b}\sim\mathcal{N}(0,\sigma_f^2 I)}\big[e^{2\pi i \mathbf{b}\cdot(x-x')}\big] = \exp\!\big(-2\pi^2 \sigma_f^2 |x - x'|^2\big) \tag{31.19}$$

一举两得：（1）将原本非平稳的输入内积变成了严格依赖欧氏距离 $|x - x'|$ 的高斯径向核；（2）高斯核的傅里叶谱宽度正比于我们主动设定的超参数 $\sigma_f$！当待求 PDE 含特征波数 $k_0$（如多尺度问题同时设低频分支 $\sigma_{f,1} = 1$ 与高频分支 $\sigma_{f,2} = 10$ 拼接为 Multi-scale Fourier PINN），波数 $|k| \lesssim 2\pi\sigma_f$ 范围内的 NTK 本征值被瞬间抬升至与基频同量级，高频波纹在数百步内即清晰浮现！

**处方二：因果时间权重（Causal Training, Wang–Sankaran–Perdikaris 2022）——把双曲特征因果序还给优化器。**
针对含时演化 PDE $\partial_t u + \mathcal{N}_x[u] = 0\ (t \in [0, T])$ 的训练溃败，病根在于 $(31.13)$ 对所有时刻 $t \in [0, T]$ 等权求和，允许优化器在 $t=0$ 尚未对齐初值时就胡乱修改 $t = T$ 处的场值，公然践踏了第 7 章 §7.4（洛伦兹光锥依赖域）与第 14 章 §14.2（Lax 因果熵锥）的时间单向性！为此，将 $[0, T]$ 划分为时间片 $0 = t_0 < t_1 < \cdots < t_{N_t} = T$，记第 $l$ 时间片上的空间平均残差为 $\mathcal{L}_r(t_l)$，引入自洽指数因果门控权重：

$$w_l(\theta) = \exp\!\left(-\varepsilon_{\text{causal}} \sum_{j=0}^{l-1} \mathcal{L}_r(t_j; \theta)\right), \qquad \mathcal{L}_{\text{causal}}(\theta) = \frac{1}{N_t}\sum_{l=1}^{N_t} \operatorname{stop\_grad}\big(w_l(\theta)\big)\,\mathcal{L}_r(t_l; \theta) \tag{31.20}$$

（其中 $t_0$ 对应初值误差 $\mathcal{L}_{ic}$，因果陡度参数常取 $\varepsilon_{\text{causal}} \in [1, 100]$，`stop_grad` 阻止网络通过故意放大早期误差来逃避后期损失！）。几何机制一目了然：只要过去任一时刻 $t_j < t_l$ 的残差尚未收敛（$\sum_{j<l}\mathcal{L}_r(t_j) \gg \varepsilon_{\text{causal}}^{-1}$），未来时刻的门控权重 $w_l \approx 0$ 自动关闭；唯有早期波前被精确锁定，权重前锋 $w_l \uparrow 1$ 才像拉开大幕一样沿时间轴从 $t=0$ 匀速推向 $t=T$！配合基于 NTK 迹的自适应权重平衡 $\lambda_{\text{bc}} = \frac{\operatorname{Tr}(\mathbf{K}_{rr})}{\operatorname{Tr}(\mathbf{K}_{bb})}$ 以及针对无粘激波添加人工消失粘性同伦退火 $\nu \downarrow 10^{-4}$ 或局部积分弱形式（cvPINNs），非定常混沌 Kuramoto–Sivashinsky 与陡峭激波难题得以迎刃而解。

**处方三：基于残差后验分布的自适应加密采样（Residual-Based Adaptive Distribution, RAD）。**
在奇异摄动边界层或激波面附近，均匀蒙特卡洛采样绝大多数点都浪费在平滑区。每隔若干训练步，在一批密集候选点集上评估点态残差 $|\mathcal{N}[u_\theta](x)|$，按重加权概率密度 $p_{\text{RAD}}(x) \propto \frac{|\mathcal{N}[u_\theta](x)|^\alpha}{\mathbb{E}[|\mathcal{N}[u_\theta]|^\alpha]} + c_0$ 重要性抽样更新配置点——这正是传统有限元自适应网格加密（AMR）在无网格概率空间中的完美替身！

### 31.2.5 计算实验室 31.A：多频谱偏差对比与 20 维椭圆 Deep Ritz 求解器剖析

下面给出对应本章计算实验一（`sec31_02_pinns_spectral_bias_and_deep_ritz_20d.py`）的核心自包含算法代码剖析。我们在代码中浓缩展示两个极具代表性的数值实验：（1）多尺度随机傅里叶特征嵌入如何瞬间击碎双频泊松方程 $-u'' = f$（真解 $u^*(x) = \sin(2\pi x) + 0.1\sin(50\pi x)$）的低频谱偏差；（2）结合球面硬边界距离因子 $1 - |x|^2$，仅用四十余行 PyTorch 代码在数万个动态蒙特卡洛样本上高精度求解 **20 维欧氏单位球 $B_1(0) \subset \mathbb{R}^{20}$** 上带全维交叉耦合的椭圆边值问题：

$$-\Delta u(x) + |x|^2 u(x) = f(x) \quad (x \in B_1(0) \subset \mathbb{R}^{20}), \qquad u|_{\partial B_1(0)} = 0 \tag{31.21}$$

为严格校验 20 维数值精度，我们取非可分离耦合精确解 $u^*(x) = (1 - |x|^2)\exp\!\big(\frac{1}{\sqrt{n}}\sum_{i=1}^n x_i\big)$（注意指数中全部 20 个坐标耦合在一起，传统网格 $100^{20}$ 早已灰飞烟灭！），直接解析算出右端源项 $f(x) = -\Delta u^*(x) + |x|^2 u^*(x)$，检验相对 $L^2$ 误差收敛率。

```python
import math
import torch
import torch.nn as nn

# ---------- 实验模块 1：多尺度 Fourier-Feature PINN 破除高频谱偏差 ----------
class MultiScaleFourierPINN(nn.Module):
    def __init__(self, in_dim=1, m_feats=64, width=128, sigmas=(1.0, 15.0)):
        super().__init__()
        # 冻结两个特征频带的高斯波数矩阵 B_low (捕捉 2*pi) 与 B_high (捕捉 50*pi)
        for idx, s in enumerate(sigmas):
            self.register_buffer(f"B_{idx}", torch.randn(m_feats // len(sigmas), in_dim) * s)
        self.sigmas = sigmas
        self.net = nn.Sequential(
            nn.Linear(2 * m_feats, width), nn.Tanh(),
            nn.Linear(width, width), nn.Tanh(),
            nn.Linear(width, 1)
        )

    def forward(self, x):
        feats = []
        for idx in range(len(self.sigmas)):
            proj = 2.0 * math.pi * (x @ getattr(self, f"B_{idx}").T)
            feats.extend([torch.cos(proj), torch.sin(proj)])
        # 乘以 x*(1-x) 硬编码 [0, 1] 零 Dirichlet 边界，彻底免除边界罚参数调优
        return x * (1.0 - x) * self.net(torch.cat(feats, dim=-1))

# ---------- 实验模块 2：20 维单位球面上的变分硬边界 Deep Ritz 求解器 ----------
class ResidualBlock(nn.Module):
    def __init__(self, width):
        super().__init__()
        self.fc1, self.fc2 = nn.Linear(width, width), nn.Linear(width, width)

    def forward(self, z):
        # 采用 C^2 光滑立方激活 max(0, z)^3 或 Tanh 保证一阶能量地形平滑
        h = torch.tanh(self.fc1(z))
        return z + torch.tanh(self.fc2(h))

class DeepRitz20D(nn.Module):
    def __init__(self, dim=20, width=128, n_blocks=3):
        super().__init__()
        self.in_proj = nn.Linear(dim, width)
        self.blocks = nn.ModuleList([ResidualBlock(width) for _ in range(n_blocks)])
        self.out_proj = nn.Linear(width, 1)

    def forward(self, x):
        z = torch.tanh(self.in_proj(x))
        for blk in self.blocks:
            z = blk(z)
        # 精确球面距离因子 (1 - |x|^2) 强制 u|_{|x|=1} == 0 严格成立
        r2 = torch.sum(x ** 2, dim=-1, keepdim=True)
        return (1.0 - r2) * self.out_proj(z)

def sample_unit_ball(batch_size, dim, device):
    """在高维欧氏单位球 B_1(0) subset R^n 内精确均匀蒙特卡洛采样"""
    u_dir = torch.randn(batch_size, dim, device=device)
    u_dir = u_dir / torch.norm(u_dir, dim=-1, keepdim=True)
    # 径向体积元 r^{n-1} dr 逆变换采样：R = U^{1/n}
    radii = torch.rand(batch_size, 1, device=device) ** (1.0 / dim)
    return radii * u_dir

def exact_u_and_rhs_20d(x):
    n = x.shape[-1]
    r2 = torch.sum(x ** 2, dim=-1, keepdim=True)
    s = torch.sum(x, dim=-1, keepdim=True) / math.sqrt(n)
    exp_s = torch.exp(s)
    u_star = (1.0 - r2) * exp_s
    # 精确解析计算 -\Delta u^* + |x|^2 u^*：利用 \Delta((1-r^2)e^s) = (-2n - 4 r\cdot\nabla s + (1-r^2)|\nabla s|^2)e^s
    lap_u = (-2.0 * n - 4.0 * s + (1.0 - r2) * 1.0) * exp_s
    f_rhs = -lap_u + r2 * u_star
    return u_star, f_rhs

def train_deep_ritz_step(model, optimizer, batch_size=4096, dim=20, device="cpu"):
    x = sample_unit_ball(batch_size, dim, device).requires_grad_(True)
    _, f_rhs = exact_u_and_rhs_20d(x.detach())
    u_pred = model(x)
    # 仅需 1 次反向传播同时算出全部 20 维空间梯度 \nabla u_\theta(x)！
    grad_u = torch.autograd.grad(u_pred.sum(), x, create_graph=True)[0]
    r2 = torch.sum(x.detach() ** 2, dim=-1, keepdim=True)
    energy_density = 0.5 * torch.sum(grad_u ** 2, dim=-1, keepdim=True) \
                   + 0.5 * r2 * (u_pred ** 2) - f_rhs * u_pred
    loss = energy_density.mean()
    optimizer.zero_grad()
    loss.backward()
    optimizer.step()
    return loss.item()
```

**代码几何细节精讲**：请特别留意 `sample_unit_ball` 函数中的 `radii = torch.rand(...) ** (1.0 / dim)`！正如我们在 §31.1.2 几何透视中所指出的，在 $n = 20$ 维单位球内，球壳体积元按 $r^{19}\,dr$ 分布，均匀分布样本的半径均值高达 $\frac{20}{21} \approx 0.952$。如果错误地用立方体拒绝采样（接受率仅 $\omega_{20}/2^{20} \approx 2.46 \times 10^{-8}$，抽一亿次才中两个点！）或用均匀半径 `torch.rand(...)` 采样，积分测度将完全畸变导致能量泛函偏离真实欧氏 Lebesgue 测度！而正态方向归一化配 $U^{1/n}$ 径向逆变换，以零拒绝率精确复现了 20 维球面均匀测度，数千步迭代内即可将 20 维全域相对 $L^2$ 误差压低至 $1\%$ 以下。

![图 31.3：神经正切核（NTK）谱偏差现场与随机傅里叶特征破局及 20 维 Deep Ritz 收敛验证](./img/fig_31_3.png)

*图 31.3 物理信息神经网络的低频谱偏差（Spectral Bias）诊断及 20 维椭圆 Deep Ritz 求解实测。(a)-(b) 求解双频泊松方程 $-u'' = f$ 时，普通 Tanh MLP 因 NTK 特征值指数速降导致高频分量 $0.1\sin(50\pi x)$ 长期停滞且解畸变坍缩，而引入多尺度随机傅里叶特征位置编码 $\gamma(x)$ 拉平了频域核谱，实现全频段精确重构（相对 $L^2$ 误差 $0.94\%$）；(c)-(d) 采用球面硬边界距离因子 $(1-|x|^2)$ 与球体积逆变换蒙特卡洛采样的 Deep Ritz 方法，在无网格条件下快速将 20 维全耦合椭圆边值问题的全域相对 $L^2$ 误差压低至 $2.12\%$ 并沿主对角切片吻合解析解。*

---

## 31.3 从“求一个解”跃升到“学整个算子”：DeepONet 与傅里叶神经算子（FNO）

### 31.3.1 范式大跃迁：从单实例拟合器到无穷维 Banach 空间解算子

在为 PINNs 与 Deep Ritz 的无网格高维能力喝彩之后，我们必须冷静指出它们在经典工程仿真中的一个致命短板：**它们本质上只是“单实例求解器（Single-Instance Solvers）”**。

设想以下三个现代工业与地球科学的核心场景：
1. **超音速飞行器气动外形多目标寻优**：设计师需要连续改变机翼剖面的弯度、厚度分布与攻角，在 $10^4$ 种不同的几何边界与来流马赫数下评估激波阻力与升阻比；
2. **地下非均质油气藏不确定性量化（UQ）与碳封存风险评估**：由于地下数千米岩层的渗透率场 $a(x)$ 只能通过地质统计先验生成上万个随机实现，必须对每一个 $a^{(s)}(x)$ 求解达西渗流椭圆方程 $-\nabla\cdot\big(a^{(s)}(x)\nabla u(x)\big) = f(x)$ 以统计压力突破分布；
3. **全球高分辨率集合数值天气预报**：大气是一个对初值极度敏感的混沌流体系统（Lorenz 蝴蝶效应），为了预测台风路径的概率锥，气象中心必须对初始全球风、温、湿、压场施加 $50\text{–}100$ 组微扰，同步积分球面大气原始偏微分方程组未来 10 天的演化。

在这些场景中，如果使用 PINNs，每换一个初始场 $u_0(x)$ 或渗透率系数 $a(x)$，网络权重 $\theta$ 都必须推倒重来、重新执行数万步自动微分梯度下降，耗费数十分钟乃至数小时——而在二维或三维空间中，一个成熟的代数多重网格（AMG）有限元求解器算完单次泊松方程只需不到一秒！

要让深度学习真正在低维复杂时空场中展现颠覆性速度，就必须完成一场泛函分析层面的**认知范式大跃迁**：不再用神经网络去参数化某一个具体的解函数 $x \mapsto u_\theta(x)$，而是直接用神经网络去逼近**无穷维 Banach 函数空间之间的非线性偏微分方程解算子（Solution Operator）**：

$$\mathcal{G}^\dagger : \mathcal{A} \longrightarrow \mathcal{U}, \qquad a(\cdot) \longmapsto u(\cdot) = \mathcal{G}^\dagger(a)(\cdot) \tag{31.22}$$

这里输入空间 $\mathcal{A}$ 与输出空间 $\mathcal{U}$ 均为定义在有界物理域上的无穷维函数空间。例如：
- 在达西渗流问题 $-\nabla\cdot(a(x)\nabla u(x)) = f(x)\ (x \in \Omega),\ u|_{\partial\Omega} = 0$ 中，$\mathcal{A} = \{a \in L^\infty(\Omega) : a(x) \ge a_{\min} > 0\}$，$\mathcal{U} = H_0^1(\Omega)$。请特别注意一个关键的数学事实：尽管对于每一个固定的 $a$，方程关于 $u$ 是线性的，但系数到解的逆算子映射 $\mathcal{G}^\dagger(a) = \big(-\nabla\cdot(a\nabla)\big)^{-1} f$ 关于输入函数 $a$ 却是**强非线性的全局映射**（在局部某点放置一块低渗透花岗岩障碍，整个区域的渗流等势线都会发生全局绕流重排！）。
- 在第 14 章粘性 Burgers 方程或第 19–20 章不可压缩 Navier–Stokes 涡量方程中，$\mathcal{A} = H^s(\mathbb{T}^n)$ 为初始涡量场空间，$\mathcal{G}^\dagger : \omega_0(\cdot) \mapsto \omega(\cdot, T)$ 为非线性发展半群在时刻 $T$ 的时间推进流映射。

算子学习的经济学账本极具诱惑力：虽然在离线阶段（Offline）需要借助传统高精度谱方法/有限元生成数千对函数样本 $\{(a^{(j)}, u^{(j)})\}_{j=1}^{N_{\text{data}}}$（或结合物理残差算子损失 PINO）训练网络参数 $\theta$，但一旦训练完成，在线阶段（Online）面对任何全新的输入函数 $a(\cdot)$，神经算子无需任何迭代求解，**仅凭一次前向张量运算（数毫秒！）即可直接输出全场解 $\mathcal{G}_\theta(a)$**，推理速度比传统 CFD 求解器快 $10^3\text{–}10^5$ 倍（这正是 FourCastNet、Pangu-Weather 与 GraphCast 等气象大模型在单张 GPU 上 1 秒内算完传统超算 1 小时全球 10 天天气预报的底层逻辑！）。

**定义 31.3（神经算子与离散化不变性 Discretization Invariance）**
设 $\mathcal{A} \subset \{a : \Omega_1 \to \mathbb{R}^{d_a}\}$ 与 $\mathcal{U} \subset \{u : \Omega_2 \to \mathbb{R}^{d_u}\}$ 为一对函数空间。称参数化映射族 $\{\mathcal{G}_\theta : \mathcal{A} \to \mathcal{U} \mid \theta \in \mathbb{R}^P\}$ 为**连续神经算子（Neural Operator）**，若其满足以下三条公理：
1. **函数空间良定性**：对每个固定参数 $\theta \in \mathbb{R}^P$，$\mathcal{G}_\theta$ 本身是定义在连续函数空间 $\mathcal{A}$ 到 $\mathcal{U}$ 上的连续算子，参数维数 $P$ 不依赖任何空间离散网格点数；
2. **任意离散化兼容**：对任意离散网格或采样点集 $\Pi_h$（特征间距为 $h$），存在对应的离散求值算子 $\widehat{\mathcal{G}}_\theta^{(h)}$，可直接作用于函数 $a$ 在网格 $\Pi_h$ 上的点值采样而无需修改或重训参数 $\theta$；
3. **网格加密一致性**：对任意光滑输入 $a \in \mathcal{A}$，当网格无限加密 $h \to 0$ 时，离散算子输出一致收敛于连续算子的限制值：$\lim_{h \to 0} \big\|\widehat{\mathcal{G}}_\theta^{(h)}(a|_{\Pi_h}) - \mathcal{G}_\theta(a)|_{\Pi_h}\big\| = 0$。

这一定义直接宣判了“把物理场当成固定像素图片塞进普通卷积神经网络（CNN）”这一粗糙做法的死刑：普通 $3 \times 3$ 离散图像卷积核死死绑定了训练时的网格间距 $\Delta x$；若在 $64 \times 64$ 网格上训练，测试时直接喂入 $512 \times 512$ 精细网格数据，卷积核覆盖的真实物理宽度 $3\Delta x$ 瞬间缩水为原来的 $1/8$，其离散输出根本不收敛到任何有意义的全局微分积分算子！下面我们深入剖析当今最具代表性的两大真正满足函数空间思想的算子架构：**DeepONet** 与 **傅里叶神经算子（FNO）**。

### 31.3.2 DeepONet：普遍算子逼近定理与突破线性 Kolmogorov $N$-宽度

如何设计一个既能吞下无穷维函数 $a \in \mathcal{A}$、又能在连续目标域 $\Omega_2$ 任意坐标点 $y \in \Omega_2$ 处求值的神经网络？Lu、Jin、Pang、Zhang 与 Karniadakis（2021）从分离变量展开 $u(y) \approx \sum_{k=1}^p c_k(a)\,\psi_k(y)$ 中汲取灵感，将陈天平与陈宏（Chen & Chen, 1995）经典的无穷维非线性算子逼近理论升级为深度双塔架构——**深度算子网络（DeepONet）**。

设在输入域 $\bar{\Omega}_1$ 上布置 $m$ 个固定传感器采样点 $\{x_1, x_2, \dots, x_m\} \subset \bar{\Omega}_1$，将输入函数编码为有限维观测向量 $\mathbf{a}_m = \big(a(x_1), a(x_2), \dots, a(x_m)\big)^\top \in \mathbb{R}^m$。DeepONet 由两个并行的子网络通过通道内积耦合而成：

$$\mathcal{G}_\theta(a)(y) = b_0 + \sum_{k=1}^p \underbrace{b_k\big(a(x_1), a(x_2), \dots, a(x_m); \theta_{\text{br}}\big)}_{\text{分支网络 Branch Net（非线性泛函系数）}} \cdot \underbrace{t_k(y; \theta_{\text{tr}})}_{\text{主干网络 Trunk Net（自适应连续目标基底）}}, \qquad y \in \Omega_2 \tag{31.23}$$

其中**分支网络（Branch Net）**输入传感器向量 $\mathbf{a}_m \in \mathbb{R}^m$，输出 $p$ 个依赖输入场的模态展开权重；**主干网络（Trunk Net）**直接吃进连续目标空间（或时空）坐标 $y \in \Omega_2 \subset \mathbb{R}^{n'}$，自适应学出一组最优的连续光滑基函数 $\{t_k(y)\}_{k=1}^p$（因此对输出坐标 $y$ 仍可随时施用自动微分求精确梯度或物理残差！）。

**定理 31.3（非线性连续算子普遍逼近定理，陈天平–陈宏 1995 / Lanthaler–Mishra–Karniadakis 2022）**
设 $\Omega_1 \subset \mathbb{R}^n, \Omega_2 \subset \mathbb{R}^{n'}$ 为紧致有界闭域，$K_1 \subset C(\Omega_1)$ 为一致有界且等度连续的紧致函数子集（例如满足一致 Hölder 界 $\|a\|_{C^{0,\gamma}(\Omega_1)} \le M$ 的输入场族），$\mathcal{G}^\dagger : K_1 \to C(\Omega_2)$ 为连续（一般非线性）算子。若激活函数 $\sigma$ 非多项式连续（从而具备有限维普遍逼近性），则对任意精度 $\varepsilon > 0$，必存在传感器个数 $m \in \mathbb{N}$、采样位置 $\{x_j\}_{j=1}^m \subset \Omega_1$、潜空间维数 $p \in \mathbb{N}$ 以及形如 $(31.23)$ 的 DeepONet 参数 $\theta = (b_0, \theta_{\text{br}}, \theta_{\text{tr}})$，使得在全函数族与全空间上一致成立：

$$\sup_{a \in K_1} \sup_{y \in \Omega_2} \big|\mathcal{G}^\dagger(a)(y) - \mathcal{G}_\theta(a)(y)\big| < \varepsilon \tag{31.24}$$

**【证明几何策略 / 标度直觉】**
无穷维空间之所以可怕，是因为一般有界球不紧（回顾第 11 章 §11.4 Rellich–Kondrachov 紧性）；但只要输入集 $K_1$ 具有些许光滑性（如 Hölder 连续或 $H^s$ 有界），Arzelà–Ascoli 定理就保证了 $K_1$ 在连续函数空间中是**紧致集**！在紧致集上，任意细微的无穷维波动都会在波长缩短时一致衰减。因此，证明只需搭建三座有限维桥梁：（1）在输出端，紧映射把紧集 $K_1$ 映为输出空间 $C(\Omega_2)$ 中的紧集 $\mathcal{M} = \mathcal{G}^\dagger(K_1)$，故可用有限个连续顶帽/多项式基函数 $\phi_1(y),\dots,\phi_p(y)$ 一致张成；（2）在输入端，用足够密的传感器网格 $\{x_j\}_{j=1}^m$ 作分片线性插值重构算子 $P_m a$，等度连续性保证 $\|P_m a - a\|_{C(\Omega_1)} \to 0$ 对 $a \in K_1$ 一致成立，从而将无穷维非线性泛函彻底降维成 $\mathbb{R}^m$ 上的普通连续多元函数；（3）最后在两端分别套用经典 Cybenko 多层感知机普遍逼近定理收网！

**证明骨架**：
第一步（输出紧集有限基逼近）：因 $K_1 \subset C(\Omega_1)$ 紧致且 $\mathcal{G}^\dagger$ 连续，像集 $\mathcal{M} = \mathcal{G}^\dagger(K_1) \subset C(\Omega_2)$ 亦紧致。由 Arzelà–Ascoli 定理，$\mathcal{M}$ 中全体函数等度连续。在紧集 $\Omega_2$ 上取直径小于 $\delta_2$ 的有限开覆盖及从属的连续单位分解 $\{\phi_k(y)\}_{k=1}^p$（$\phi_k \ge 0,\ \sum_{k=1}^p \phi_k(y) \equiv 1$），并在每个支集内任选代表点 $y_k \in \operatorname{supp}(\phi_k)$。定义连续线性泛函系数 $c_k(a) := \mathcal{G}^\dagger(a)(y_k)$。由等度连续性，取 $\delta_2$ 充分小即有：

$$\sup_{a \in K_1}\sup_{y \in \Omega_2} \left|\mathcal{G}^\dagger(a)(y) - \sum_{k=1}^p c_k(a)\,\phi_k(y)\right| \le \sup_{u \in \mathcal{M}} \sum_{k=1}^p \phi_k(y)\big|u(y) - u(y_k)\big| < \frac{\varepsilon}{3}$$

第二步（输入紧集有限传感器离散重构）：同理，在 $\Omega_1$ 上布置间距小于 $\delta_1$ 的传感器点集 $\{x_j\}_{j=1}^m$ 及对应单位分解插值重构映射 $R_m : \mathbb{R}^m \to C(\Omega_1)$，定义为 $(R_m \mathbf{v})(x) = \sum_{j=1}^m v_j \psi_j(x)$。由 $K_1$ 等度连续性，当 $\delta_1$ 充分小时，$\sup_{a\in K_1}\|a - R_m(a(x_1),\dots,a(x_m))\|_{C(\Omega_1)} \to 0$。结合 $\mathcal{G}^\dagger$ 在紧集旁邻域上的一致连续性，定义有限维多元连续函数 $\tilde{b}_k(\mathbf{v}) := \mathcal{G}^\dagger(R_m \mathbf{v})(y_k)$，则当 $m$ 足够大时，对一切 $a \in K_1$ 有 $\sum_{k=1}^p |c_k(a) - \tilde{b}_k(\mathbf{a}_m)|\,\|\phi_k\|_{L^\infty} < \frac{\varepsilon}{3}$。

第三步（双端神经网络逼近）：因 $\mathbf{a}_m$ 取值于 $\mathbb{R}^m$ 的有界闭集 $K_{1,m}$ 上，对每个 $k = 1,\dots,p$，由经典有限维普遍逼近定理，存在主干网络输出 $t_k(y; \theta_{\text{tr}})$ 在 $\Omega_2$ 上一致逼近 $\phi_k(y)$，以及分支网络输出 $b_k(\mathbf{v}; \theta_{\text{br}})$ 在 $K_{1,m}$ 上一致逼近 $\tilde{b}_k(\mathbf{v})$，利用三角不等式控制乘积交叉误差小于 $\frac{\varepsilon}{3}$，三项相加即得 $(31.24)$。 $\blacksquare$

> **【几何透视：Kolmogorov $N$-宽度与移动激波对线性主干的严峻挑战】**
> 仔细审视 DeepONet 的数学形式 $(31.23)$：尽管分支网络 $b_k(\mathbf{a}_m)$ 是非线性的、主干基函数 $t_k(y)$ 也是从数据中学出来的，但**在训练完成后，全体预测输出 $\mathcal{G}_\theta(\mathcal{A})$ 仍然完全张成在 $p$ 维固定线性子空间 $V_p = \operatorname{span}\{1, t_1(y), \dots, t_p(y)\} \subset L^2(\Omega_2)$ 内部**！
> 这立即将 DeepONet 的潜空间维数 $p$ 与泛函分析中刻画解流形 $\mathcal{M} = \mathcal{G}^\dagger(K_1)$ “线性可压缩程度”的核心几何不变量——**Kolmogorov $p$-宽度（Kolmogorov $n$-width）**锁死在一起：
> $$d_p\big(\mathcal{M}; L^2(\Omega_2)\big) := \inf_{\dim V_p = p} \sup_{u \in \mathcal{M}} \inf_{v \in V_p} \|u - v\|_{L^2(\Omega_2)} \tag{31.25}$$
> - **椭圆与抛物方程的坦途**：由于椭圆/热算子格林核具有极强的平滑紧化效应，粗糙输入球被压扁成轴长指数衰减的超椭球，$d_p(\mathcal{M}; L^2) \lesssim e^{-c p^\alpha}$，因此仅需 $p \approx 20\text{–}50$ 个主干通道，DeepONet 即可达到极高精度（且优于人为手选正交基的传统本征正交分解 POD，因为分支网络用非线性映射直接拟合非凸系数关系而不必在在线阶段解约化 Galerkin 方程组！）。
> - **双曲平流与移动激波的险峰**：考察第 2 章与第 14 章最基本的平流阶跃波族 $\mathcal{M}_{\text{shock}} = \{ u_s(y) = \mathbf{1}_{y \ge s} : s \in [0, 1] \} \subset L^2([0,1])$。对于任意两个不同激波位置 $s_1 \neq s_2$，$\|u_{s_1} - u_{s_2}\|_{L^2} = |s_1 - s_2|^{1/2}$——这条单参数曲线在 Hilbert 空间 $L^2([0,1])$ 中每走一步都拐向全新的正交维度（Hölder 指数 $1/2$ 的分形弯曲弧！）。严格调和分析证明（Ohlberger & Rave 2016; Lanthaler et al. 2022）：$d_p(\mathcal{M}_{\text{shock}}; L^2) \asymp p^{-1/2}$！这意味着任何最后一层是固定基底线性组合 $\sum_{k=1}^p b_k(a) t_k(y)$ 的架构，若想在移动激波上达到 $10^{-3}$ 精度，分支数 $p$ 必须暴涨至百万量级！唯有打破外层线性内积，例如引入依赖分支输出的动态坐标移动主干 $t_k\big(y - \boldsymbol{\tau}_k(a)\big)$（Shift-DeepONet，对齐特征线！），或者转向下面即将登场的**多层非线性积分算子复合架构**，才能正面击穿双曲平流屏障！

![图 31.4：DeepONet 分支-主干双塔算子架构与解流形 Kolmogorov N-宽度几何剖析](./img/fig_31_4.png)

*图 31.4 DeepONet 分支-主干算子网络架构与解流形 Kolmogorov $N$-宽度几何剖析。(a) DeepONet 将无穷维算子学习解耦为编码传感器离散采样的分支网络 $b_k$ 与学习连续目标域基底的主干网络 $t_k(y)$；(b) 椭圆/扩散算子将输入集紧化为扁平超椭球，宽度 $d_p(\mathcal{M})$ 呈指数衰减；而双曲移动激波流形在 $L^2$ 中具有高曲率非光滑正交漂移，其线性宽度受困于 $O(p^{-1/2})$ 慢衰减屏障（习题 31.5），揭示了发展非线性特征移动主干与多层积分核神经算子的深层几何动因。*

### 31.3.3 傅里叶神经算子（FNO）：格林函数积分核的多层非线性升华

现在让我们思考：如果我们彻底摆脱有限传感器点采样 $\{x_1,\dots,x_m\}$，直接在函数空间内部模仿经典多层感知机“线性矩阵乘法 + 非线性激活”的深层复合结构，无穷维函数空间里的“线性矩阵乘法”究竟应该是什么？

Li、Kovachki、Azizzadenesheli、Liu、Bhattacharya、Stuart 与 Anandkumar（2021）回到偏微分方程最古老也最深刻的源头给出了答案：**积分格林核算子（Integral Kernel Operator）**！

回顾本书第二卷的四大支柱：第 5 章 §5.4 泊松方程的静电能 Green 积分 $u(x) = \int_\Omega G(x,y)f(y)\,dy$、第 6 章 §6.1 热方程的高斯核卷积、第 7 章 §7.5 波动方程的推迟势积分以及第 8 章 §8.2 薛定谔方程的振荡色散积分——**任何可逆线性偏微分算子 $\mathcal{L}$ 的解算子 $\mathcal{L}^{-1}$ 都是一个非局部全局积分算子**！而面对非线性 PDE（如不可压缩 Navier–Stokes 涡量演化或非线性达西渗流），虽然单一一层线性积分核无法直接给出精确解，但正如不动点 Picard 迭代一样，若将输入场 $a : D \to \mathbb{R}^{d_a}$ 通过逐点线性层 $v_0(x) = P(a(x), x)$ 提升至高维通道特征场 $v_0 : D \to \mathbb{R}^{d_v}$，随后交替复合 $L$ 层“**局部通道混合 + 全局积分核卷积 + 逐点光滑激活函数**”：

$$v_{\ell+1}(x) = \sigma\!\left(W_\ell v_\ell(x) + \big(\mathcal{K}_\ell v_\ell\big)(x) + b_\ell\right), \qquad \ell = 0, 1, \dots, L-1 \tag{31.26}$$

最后经逐点投影网络 $u(x) = Q(v_L(x))$ 降维输出目标场（其中 $W_\ell \in \mathbb{R}^{d_v \times d_v},\ b_\ell \in \mathbb{R}^{d_v}$，激活函数常取光滑的 $\operatorname{GELU}(z)$），就构成了直接作用在无穷维函数流形上的深层神经算子！

如果在物理空间直接存储并计算全局积分 $(\mathcal{K}_\ell v_\ell)(x) = \int_D \kappa_\ell(x, y) v_\ell(y)\,dy$，在 $N_{\text{grid}}$ 个网格点上稠密矩阵乘法复杂度高达 $O(N_{\text{grid}}^2)$，二维 $512 \times 512$ 网格就会直接爆显存。**傅里叶神经算子（Fourier Neural Operator, FNO）**拍案叫绝的一跃在于：设求解域为单位周期环面 $D = \mathbb{T}^n = [0, 1)^n$，令每层积分核为平移不变卷积核 $\kappa_\ell(x, y) = \kappa_\ell(x - y)$，利用第 10 章 §10.3 的傅里叶卷积定理，直接绕开物理空间核函数 $\kappa_\ell$，**在傅里叶频率空间的前 $(2k_{\max}+1)^n$ 个低频模态上直接参数化复值通道混合矩阵 $R_\ell(k) \in \mathbb{C}^{d_v \times d_v}$**！

具体而言，记周期环面 $\mathbb{T}^n = [0,1)^n$ 上的连续向量值傅里叶级数正变换与逆变换为（注意与本书全空间约定在离散频率格点 $\xi = 2\pi k$ 处严格对应）：

$$\big(\mathcal{F}_{\mathbb{T}^n} v\big)(k) = \int_{\mathbb{T}^n} e^{-2\pi i k \cdot y}\,v(y)\,dy \in \mathbb{C}^{d_v}, \qquad \big(\mathcal{F}_{\mathbb{T}^n}^{-1} \hat{w}\big)(x) = \sum_{k \in \mathbb{Z}^n} e^{2\pi i k \cdot x}\,\hat{w}(k), \qquad k \in \mathbb{Z}^n \tag{31.27}$$

FNO 将第 $\ell$ 层全局积分算子 $\mathcal{K}_\ell$ 定义为带波数上限 $k_{\max} \in \mathbb{N}_+$ 的频域截断复线性算子：

$$\big(\mathcal{K}_\ell v_\ell\big)(x) := \mathcal{F}_{\mathbb{T}^n}^{-1}\!\Big( R_\ell(k) \cdot \big(\mathcal{F}_{\mathbb{T}^n} v_\ell\big)(k) \Big)(x) = \sum_{k \in \mathbb{Z}^n,\,|k|_\infty \le k_{\max}} e^{2\pi i k \cdot x}\,R_\ell(k)\,\widehat{v_\ell}(k) \tag{31.28}$$

其中 $|k|_\infty = \max_{1\le j \le n}|k_j|$，为了确保逆变换回到实值特征场 $v_{\ell+1}(x) \in \mathbb{R}^{d_v}$，复权重张量必须满足厄米共轭对称性 $R_\ell(-k) = \overline{R_\ell(k)}$（在代码实现中，采用单侧实数快速傅里叶变换 `rfft` 即可天然保证该实对称性并省去一半参数！）。

> **【几何透视：频域低通截断 $k_{\max}$ 为何不会抹平激波？——空域激活的非线性倍频级联！】**
> 初次接触 $(31.28)$ 的偏微分方程学者几乎都会发出同一个尖锐质疑：“你把波数 $|k|_\infty > k_{\max}$（通常仅取 $k_{\max} = 12$ 或 $16$！）的傅里叶模态全部硬截断成零了，那 FNO 岂不是变成了一个粗糙的低通滤波器？它怎么可能算准含陡峭间断面的 Burgers 激波或高雷诺数涡丝细节？！”
> 解开这一疑惑的钥匙，藏在 $(31.26)$ **“空域局部旁路 + 频域全局混合 + 空域逐点非线性激活”的三位一体协同**之中：
> 1. **局部全频直通车 $W_\ell v_\ell(x)$**：物理空间的 $1\times 1$ 通道线性映射 $W_\ell v_\ell(x)$ 根本不经过傅里叶截断！如果输入初值 $a(x)$ 本身含有高频细节或折角，这条旁路就像残差高速路一样将全频带（直至离散网格 Nyquist 频率）完好无损地护送到下一层。
> 2. **非线性激活诱导的谐波倍增（Frequency Cascade）**：即便输入初值是纯单频正弦波 $a(x) = -\sin(2\pi x)$（仅 $k = \pm 1$ 非零，如经典 Burgers 激波生成问题！），当光滑非线性激活函数 $\sigma(z)$（泰勒展开 $\sigma(z) = c_0 + c_1 z + c_2 z^2 + c_3 z^3 + \cdots$）逐点作用于包含 $|k| \le k_{\max}$ 模态的实空间函数 $g(x)$ 时，物理空间的乘积 $g(x)^2, g(x)^3$ 在傅里叶空间精确对应**离散谱自卷积** $(\hat{g} * \hat{g})(k)$！两个波数落在 $[-k_{\max}, k_{\max}]$ 内的模态相乘，立即激发出波数高达 $2k_{\max}, 3k_{\max}, \dots$ 的锁相高次谐波！这在数学结构上与第 14 章 Burgers 方程中非线性项 $u \partial_x u = \frac{1}{2}\partial_x(u^2)$ 通过二次频谱卷积不断把长波能量级联泵向高波数激波耗散层的物理图景**同构**！
> 3. **突破 Kolmogorov $N$-宽度**：正因为每一层都包含空域非线性复合，FNO 不受限于单一固定末端线性子空间，Kovachki、Lanthaler 与 Stuart（2021）严格证明 FNO 能以多项式级参数量逼近包括二维不可压缩 Navier–Stokes 算子与达西渗流算子在内的广泛非线性 PDE 算子族。

不仅如此，FNO 最令传统数值计算界震撼的看家本领，是它与生俱来的**零样本超分辨率（Zero-Shot Super-Resolution）**能力——在 $64 \times 64$ 粗糙网格数据上训练好的同一个模型，不改动任何一个权重数字，直接输入 $512 \times 512$ 精细网格初值，就能毫秒级吐出清晰锐利的 $512 \times 512$ 高分辨率流场！下面的命题严格阐明了这一奇迹背后的谱逼近原理。

**命题 31.1（FNO 的离散化不变性与零样本超分辨率谱收敛律）**
设固定参数 $\theta = \{P, Q, (W_\ell, R_\ell, b_\ell)_{\ell=0}^{L-1}\}$ 的 $L$ 层连续 FNO 算子为 $\mathcal{G}_\theta : H^s(\mathbb{T}^n; \mathbb{R}^{d_a}) \to H^s(\mathbb{T}^n; \mathbb{R}^{d_u})$，其中光滑阶数 $s > \frac{n}{2}$（由第 11 章 §11.2 Sobolev 嵌入罗盘保证 $H^s(\mathbb{T}^n) \hookrightarrow C^0(\mathbb{T}^n)$ 点值良定！），且激活函数 $\sigma \in C^\infty(\mathbb{R})$ 及其各阶导数有界。对任意网格分辨率 $N > 2 k_{\max}$，设均匀笛卡尔网格为 $\mathbb{T}_N^n = \frac{1}{N}\{0, 1, \dots, N-1\}^n$，将 $(31.27)$ 中的积分替换为带归一化因子 $N^{-n}$ 的离散快速傅里叶变换（FFT）：

$$\widehat{v}^{(N)}(k) := \frac{1}{N^n}\sum_{y \in \mathbb{T}_N^n} e^{-2\pi i k \cdot y}\,v(y), \qquad |k|_\infty \le k_{\max} \tag{31.29}$$

记由此定义的离散网格求值算子为 $\mathcal{G}_\theta^{(N)}$。则：（1）参数总数 $|\theta| = O\big(L(d_v^2 (2k_{\max}+1)^n + d_v^2)\big)$ 与网格尺度 $N$ **完全无关**；（2）单次前向推理计算复杂度仅为准线性的 $O(N^n \log N)$；（3）对任意光滑输入场 $a \in H^s(\mathbb{T}^n)$，离散网格输出与底层连续算子真值在网格点上的最大偏差按**代数谱精度 $O(N^{-s})$** 迅速衰减：

$$\max_{x \in \mathbb{T}_N^n} \Big|\mathcal{G}_\theta^{(N)}\big(a|_{\mathbb{T}_N^n}\big)(x) - \mathcal{G}_\theta(a)(x)\Big| \lesssim_{\theta, s, n} N^{-s}\,\|a\|_{H^s(\mathbb{T}^n)} \tag{31.30}$$

**证明**：逐点层 $P, Q, W_\ell, b_\ell$ 与激活函数 $\sigma$ 在每个网格点 $x \in \mathbb{T}_N^n$ 上的运算与连续函数求值严格恒等，零离散误差！唯一产生离散差异的环节在于用等距梯形黎曼和 $(31.29)$ 近似连续傅里叶积分 $\widehat{v_\ell}(k) = \int_{\mathbb{T}^n} e^{-2\pi i k\cdot y} v_\ell(y)\,dy$。根据经典周期傅里叶泊松求和混叠公式（Poisson Summation / Aliasing Identity），对任意 $v \in H^s(\mathbb{T}^n)\ (s > n/2)$ 及 $|k|_\infty \le k_{\max} < N/2$：

$$\widehat{v}^{(N)}(k) - \hat{v}(k) = \sum_{m \in \mathbb{Z}^n \setminus \{0\}} \hat{v}(k + m N)$$

对所有非零整数格点 $m \neq 0$，由于 $|k|_\infty < N/2$，必有 $|k + mN| \ge \frac{1}{2}|m|N$。应用 Cauchy–Schwarz 不等式拆出 $(1 + |k + mN|^2)^{s/2}$：

$$\big|\widehat{v}^{(N)}(k) - \hat{v}(k)\big| \le \left(\sum_{m \neq 0} \big(1 + |k + mN|^2\big)^{-s}\right)^{1/2} \|v\|_{H^s(\mathbb{T}^n)} \lesssim_{s,n} N^{-s}\,\|v\|_{H^s(\mathbb{T}^n)}$$

由于光滑有界导数激活函数 $\sigma \in C^\infty_b$ 与有限频带乘法 $R_\ell(k)$ 均为 $H^s(\mathbb{T}^n)$ 上的局部 Lipschitz 连续自映射（代数性质：当 $s > n/2$ 时 $H^s(\mathbb{T}^n)$ 为 Banach 代数！），每一层隐状态保持 $\|v_\ell\|_{H^s} \lesssim_{\theta,s} 1 + \|a\|_{H^s}$。将单层求积误差通过 $L$ 层 Lipschitz 常数递推并利用有限和 $|k|_\infty \le k_{\max}$ 控制 $L^\infty$ 范数，立得 $(31.30)$！这意味着只要训练分辨率 $N_{\text{train}} > 2k_{\max}$ 足以分辨低频核而无严重混叠，学到的 $\theta$ 就是连续算子的忠实化身，在任意更高分辨率 $N_{\text{test}} \gg N_{\text{train}}$ 上自动享受谱精度收敛。 $\blacksquare$

**超越周期方盒的几何延拓**：若真实工程区域是非周期区间、带孔复杂翼型或整个地球球面，FNO 如何施展拳脚？
1. **非周期有界区域零填充（Zero-Padding）**：在进入傅里叶层前，沿空间边界外侧拼接宽度约为 $10\%$ 的零值缓冲区以切断周期首尾相连伪影，最后在投影层 $Q$ 前裁回原区域；同时将显式空间坐标 $x$ 与输入场 $(a(x), x)$ 一同喂给提升层 $P$，即可自然打破全局平移对称性以适应非周期 Dirichlet/Neumann 边界条件！
2. **弯曲流形与复杂网格**：对于任意非结构三角网格（如绕机翼流场），**几何傅里叶神经算子（Geo-FNO, Li et al. 2023）**通过一个可学习的坐标微分同胚映射 $\Phi_\theta : \Omega_{\text{phys}} \to \mathbb{T}^n$ 将不规则点云自适应弹性变形到均匀潜环面上做快速 FFT；而在全球数值天气预报中，**球面傅里叶神经算子（SFNO, Bonev et al. 2023）**直接用第 9 章 §9.1 在二维球面 $S^2$ 上完备正交的 Laplace 球谐函数基 $Y_\ell^m(\vartheta, \varphi)$ 替换平面复指数基 $e^{2\pi i k\cdot x}$，完美保持球面旋转群 $\mathrm{SO}(3)$ 等变性，彻底消灭了传统经纬度网格在南北极点处流线畸变爆破的百年顽疾！

![图 31.5：傅里叶神经算子（FNO）连续积分层架构与频域截断混合—空域非线性倍频机制图](./img/fig_31_5.png)

*图 31.5：傅里叶神经算子（FNO）层内双支路结构与非线性谐波级联机理。(a) FNO 将线性 PDE 的全局 Green 核卷积推广为频域低频模态复矩阵混合 $R_\ell(k)$ 与空域逐点线性旁路 $W_\ell$ 的多层迭代；(b) 尽管单层频域算子在 $k_{\max} = 16$ 处截断，空域光滑激活函数 $\operatorname{GELU}$ 诱导的频谱自卷积 $\hat{g} * \hat{g}$ 与局部直通旁路 $W_\ell$ 协同配合，逐层激发出锁相高次谐波，复现流体非线性对流向激波薄层的能量级联。*

### 31.3.4 计算实验室 31.B：一维粘性 Burgers 激波算子与 8 倍零样本超分辨率代码精析

下面给出对应本章计算交付物二（`sec31_03_fno_burgers_super_resolution.py`）的核心自包含 PyTorch 实现剖析。目标任务是学习第 14 章经典一维周期粘性 Burgers 方程

$$\partial_t u + \partial_x\!\left(\frac{1}{2}u^2\right) = \nu \partial_x^2 u, \qquad x \in \mathbb{T} = [0, 1),\quad t \in (0, 1] \tag{31.31}$$

（粘性系数 $\nu = 10^{-3}$，光滑随机高斯过程初值 $u_0 \sim \mathcal{N}\big(0, 625(-\Delta + 25I)^{-2}\big)$ 在 $t = 1$ 时已全部追尾陡峭化为多道移动粘性激波！）从任意初值函数 $u_0(\cdot)$ 到终值激波剖面 $u(\cdot, 1)$ 的非线性演化算子 $\mathcal{G}^\dagger : u_0 \mapsto u(\cdot, 1)$。

```python
import torch
import torch.nn as nn
import torch.nn.functional as F

class SpectralConv1d(nn.Module):
    """连续环面 T^1 上的 1D 傅里叶神经积分算子层 (K_l v)(x) = F^{-1}(R_l * F(v))"""
    def __init__(self, in_channels: int, out_channels: int, modes: int):
        super().__init__()
        self.modes = modes  # 最大保留低频模态数 k_max
        scale = 1.0 / (in_channels * out_channels)
        # 利用实信号 rfft 共轭对称性，仅需参数化非负频率 k = 0, 1, ..., modes-1 的复矩阵
        self.weights = nn.Parameter(
            scale * torch.randn(in_channels, out_channels, modes, dtype=torch.cfloat)
        )

    def forward(self, v: torch.Tensor) -> torch.Tensor:
        # 输入 v 形状: (batch, in_channels, N_grid)，N_grid 可为任意大于 2*modes 的空间网格数！
        batch_size, _, n_grid = v.shape
        # 核心细节：必须指定 norm="forward"（乘以 1/N_grid），确保傅里叶系数幅值严格独立于网格疏密！
        v_ft = torch.fft.rfft(v, dim=-1, norm="forward")

        out_ft = torch.zeros(
            batch_size, self.weights.shape[1], n_grid // 2 + 1,
            dtype=torch.cfloat, device=v.device
        )
        # 在前 modes 个低频模态上执行批量复矩阵通道线性混合: (b, i, k) x (i, o, k) -> (b, o, k)
        out_ft[:, :, :self.modes] = torch.einsum(
            "bik,iok->bok", v_ft[:, :, :self.modes], self.weights
        )
        # 逆实数 FFT 精确还原至当前网格点数 n_grid（norm="forward" 对应逆变换不乘额外缩放因子）
        return torch.fft.irfft(out_ft, n=n_grid, dim=-1, norm="forward")

class FNO1d(nn.Module):
    """具备零样本超分辨率推理能力的一维傅里叶神经算子"""
    def __init__(self, modes: int = 16, width: int = 64, n_layers: int = 4):
        super().__init__()
        # 输入拼接 [u_0(x), cos(2*pi*x), sin(2*pi*x)] 共 3 通道，保持周期环面光滑连续编码
        self.lift_P = nn.Linear(3, width)
        self.spectral_layers = nn.ModuleList(
            [SpectralConv1d(width, width, modes) for _ in range(n_layers)]
        )
        self.local_W = nn.ModuleList(
            [nn.Conv1d(width, width, kernel_size=1) for _ in range(n_layers)]
        )
        self.proj_Q = nn.Sequential(
            nn.Linear(width, 128), nn.GELU(), nn.Linear(128, 1)
        )

    def forward(self, u0: torch.Tensor) -> torch.Tensor:
        # u0 形状: (batch, N_grid, 1) —— 训练时 N_grid=64，测试时可直接传入 N_grid=512！
        b_sz, n_grid, _ = u0.shape
        grid = torch.linspace(0.0, 1.0, n_grid + 1, device=u0.device)[:-1]
        pos_enc = torch.stack([torch.cos(2 * torch.pi * grid),
                               torch.sin(2 * torch.pi * grid)], dim=-1)
        pos_enc = pos_enc.unsqueeze(0).expand(b_sz, -1, -1)

        # 1. 逐点提升 P: R^3 -> R^{d_v}，转置为通道优先 (batch, width, N_grid)
        v = self.lift_P(torch.cat([u0, pos_enc], dim=-1)).permute(0, 2, 1)
        # 2. L 层傅里叶全局积分核 + 1x1 局部旁路 + GELU 非线性激活复合
        for spec_conv, w_conv in zip(self.spectral_layers, self.local_W):
            v = F.gelu(spec_conv(v) + w_conv(v))
        # 3. 逐点投影 Q: R^{d_v} -> R^1 输出时刻 T=1 全场解
        return self.proj_Q(v.permute(0, 2, 1))
```

**两个决定成败的数学编程要害**：
1. **`norm="forward"` 的尺度一致性生死线**：许多开源初学者代码照抄默认 `torch.fft.rfft(v)`（默认 `norm="backward"`，即正变换**不除** $N_{\text{grid}}$，逆变换才除 $N_{\text{grid}}$）。如果在单一固定分辨率上训练和测试，这不会暴露问题；但一旦执行 8 倍零样本超分辨率（训练 $N_{\text{grid}} = 64 \to$ 测试 $N_{\text{grid}} = 512$），由于未指定 `norm="forward"`，测试时 `v_ft` 的数值会被平白放大 $8$ 倍，但中间层可学习偏置 `w_conv.bias` 却保持不变，穿过非线性函数 `F.gelu(...)` 后激活工作点彻底漂移崩溃！唯有严格遵循命题 31.1 公式 $(31.29)$ 的黎曼积分归一化 `norm="forward"`，才能使任意网格上的频谱幅值严丝合缝对齐连续积分真值！
2. **周期坐标的光滑环面嵌入**：在周期环面 $\mathbb{T} = [0, 1)$ 上，如果直接拼接线性锯齿坐标 $x \in [0, 1)$，函数在 $x = 0$ 与 $x = 1^-$ 处产生人为间断跳变（吉布斯振铃效应污染傅里叶谱！）；改为嵌入圆周光滑等距坐标 $(\cos 2\pi x, \sin 2\pi x)$，立即保证整个输入特征场在 $\mathbb{T}$ 上无穷阶周期光滑！

![图 31.6：一维粘性 Burgers 激波演化算子的 FNO 8 倍零样本超分辨率预测与频谱能量级联对比](./img/fig_31_6.png)

*图 31.6：一维粘性 Burgers 激波算子的 FNO 零样本超分辨率推理与离散不变性实测。(a) 仅在 $N_{\text{train}}=64$ 粗网格数据上训练的 `FNO1d` 模型，直接对 $N_{\text{test}}=512$ 细网格未见初值作单步前向预测，精准捕捉粘性激波位置与陡峭过渡层；(b) 输出场能谱跨越截断阈值 $k_{\max}=16$ 准确恢复高波数激波谐波；(c) 当测试分辨率在 $64 \sim 1024$ 间跨数量级变化时，严格采用 `norm="forward"` 黎曼积分归一化的 FNO 误差稳定保持在 $\sim 0.06$ 平台，而网格绑定的 1D-CNN 与漏写 `norm="forward"` 的实现则在跨网格推理时彻底失效。*


---

## 31.4 将几何与物理守恒律铸入神经网络骨架：硬约束与保结构神经 PDE

在第 30 章中，我们曾立下一条现代保结构计算几何的铁律：**真正可靠的长期物理仿真，绝不能把拓扑恒等式与守恒律寄托在局部泰勒截断误差的怜悯之上，而必须将其直接锻造成离散空间内在的代数结构。**

同样的警钟在科学机器学习中振聋发聩。无论是在 PINNs 的软边界惩罚 $\lambda_{\text{bc}}\|\mathcal{B}[u_\theta] - g\|_{L^2(\partial\Omega)}^2$，还是在软不可压缩流体惩罚 $\lambda_{\text{div}}\|\nabla\cdot\mathbf{u}_\theta\|_{L^2(\Omega)}^2$ 中，只要采用有限权重的软约束，$L^2$ 残差充其量只能降到 $10^{-4}\text{–}10^{-6}$。在变分 Deep Ritz 方法 $(31.14)$ 中，这一缺陷甚至更加致命：由于去掉边界约束后的自由能量泛函 $\int_\Omega \big(\frac{1}{2}|\nabla u|^2 - fu\big)\,dx$ 可以取到比受约束真解更低的负值，任何有限罚参数 $\beta < \infty$ 都会诱使网络在边界上“偷工减料”滑向非物理伪极小点；而若强行令 $\beta \to +\infty$，损失地形的 Hessian 条件数又会随 $\beta$ 线性爆炸，彻底锁死梯度下降！同理，在不可压缩湍流或磁流体（MHD）长时推演中，哪怕 $10^{-4}$ 的虚假散度 $\nabla\cdot\mathbf{u}_\theta \neq 0$ 或磁单极子残差 $\nabla\cdot\mathbf{B}_\theta \neq 0$，也会在数百步对流累积后引发灾难性的非物理质量增殖与洛伦兹力失衡。

破局之道，在于**从损失函数工程转向网络拓扑架构工程**——让神经网络在随机初始化的第 0 步、尚未经过任何数据训练之前，就以 $10^{-16}$ 浮点机器精度**恒等满足**边界条件、无散拓扑定律与哈密顿辛几何！

### 31.4.1 消灭边界罚参数：光滑距离函数与 Rvachev R-函数硬边界构造

设有界区域 $\Omega \subset \mathbb{R}^n$ 的边界 $\partial\Omega$ 分段光滑，边界单位**外法向**记为 $\boldsymbol{\nu}$。我们要将满足本质 Dirichlet 边界条件 $u|_{\partial\Omega} = g|_{\partial\Omega}$ 的容许试探函数无误差地参数化。

核心几何工具是构造一个**一阶正规化近似距离函数（Approximate Distance Function, ADF）** $\phi_{\partial\Omega} \in C^0(\bar{\Omega}) \cap C^k(\Omega)$，满足以下三条几何公理：

$$\phi_{\partial\Omega}(x) > 0 \quad (\forall x \in \Omega), \qquad \phi_{\partial\Omega}(x) = 0 \quad (\forall x \in \partial\Omega), \qquad \frac{\partial \phi_{\partial\Omega}}{\partial \boldsymbol{\nu}}(x) = \boldsymbol{\nu}(x)\cdot\nabla\phi_{\partial\Omega}(x) = -1 \quad (\forall x \in \partial\Omega_{\text{reg}}) \tag{31.32}$$

请务必重视 $(31.32)$ 中的第三条**横截非退化条件** $|\nabla\phi_{\partial\Omega}|_{\partial\Omega_{\text{reg}}} = 1 \neq 0$！如果一个粗心的设计者将一维区间 $[0, 1]$ 上的距离因子误选为平方函数 $\tilde{\phi}(x) = x^2(1-x)^2$，虽然在端点 $x=0, 1$ 处 $\tilde{\phi} = 0$，但导数 $\tilde{\phi}'(0) = \tilde{\phi}'(1) = 0$ 亦退化为零！此时试探场 $u(x) = \tilde{g}(x) + \tilde{\phi}(x)u_\theta(x)$ 在边界上的法向导数被强行钉死在 $\partial_{\boldsymbol{\nu}} \tilde{g}$，无论网络 $u_\theta$ 多宽多深，都**永远无法表达真实的边界热通量或壁面剪切应力**！

但读者马上会联想到第 15 章 §15.4（程函方程粘性解与割迹奇点）：真实的欧氏精确距离函数 $d(x, \partial\Omega) = \inf_{y\in\partial\Omega}|x - y|$ 在区域内部等距中轴线（**割迹 Cut Locus**，如矩形对角角平分线或圆心处）必然出现一阶导数跳变的折角奇点，放进二阶强形式 PINN 求 $\Delta(d \cdot u_\theta)$ 会在中轴线上爆出无穷大 $\delta$ 脉冲！如何既在边界保持精确距离行为 $(31.32)$，又在区域内部完全光滑？苏联数学家 V. L. Rvachev 创立、Sukumar 与 Srivastava（2022）引入神经 PDE 的 **R-函数（Rvachev Functions）建设性实体几何理论**给出了绝妙的解析处方：

对于简单半空间 $\{a x_1 + b x_2 + c > 0\}$（归一化 $a^2+b^2=1$）或圆盘 $\{R^2 - |x - x_0|^2 > 0\}$，分别取光滑初等距离场 $\phi_{\text{line}}(x) = a x_1 + b x_2 + c$ 与 $\phi_{\text{disk}}(x) = \frac{R^2 - |x - x_0|^2}{2R}$（注意除以 $2R$ 精确保证了圆周上 $\partial_{\boldsymbol{\nu}}\phi_{\text{disk}} = -1$！）。当复杂工程区域由多个基本子域经布尔交集 $\Omega_1 \cap \Omega_2$ 或布尔并集 $\Omega_1 \cup \Omega_2$（如带圆孔的悬臂梁 $\Omega_{\text{rect}} \cap \Omega_{\text{hole}}^c$ 或 L 形波导腔）拼装而成时，使用一阶正规化 $R_0$-布尔连接词：

$$\phi_{\Omega_1 \cap \Omega_2}(x) = \phi_1(x) + \phi_2(x) - \sqrt{\phi_1(x)^2 + \phi_2(x)^2}, \qquad \phi_{\Omega_1 \cup \Omega_2}(x) = \phi_1(x) + \phi_2(x) + \sqrt{\phi_1(x)^2 + \phi_2(x)^2} \tag{31.33}$$

不难验证：$\phi_1 + \phi_2 - \sqrt{\phi_1^2 + \phi_2^2} > 0 \iff \phi_1 > 0 \text{ 且 } \phi_2 > 0$；在非角点光滑边界段（如 $\phi_1 = 0, \phi_2 > 0$）上求梯度，因为 $\nabla\sqrt{\phi_1^2 + \phi_2^2}\big|_{\phi_1=0} = \frac{\phi_2 \nabla\phi_2}{|\phi_2|} = \nabla\phi_2$，第二项 $\phi_2$ 的梯度被完美抵消，$\nabla\phi_{\Omega_1\cap\Omega_2}\big|_{\phi_1=0} = \nabla\phi_1$，从而自动继承一阶正规性 $\partial_{\boldsymbol{\nu}}\phi = -1$，且在区域内部**处处实解析光滑，彻底消除了中轴割迹折角**！

**命题 31.2（Dirichlet 与一般 Robin/Neumann 边界条件的硬约束完备参数化）**
设 $\phi_{\partial\Omega} \in C^2(\Omega)\cap C^1(\bar{\Omega}_{\text{reg}})$ 满足一阶正规化条件 $(31.32)$，$\tilde{g} \in C^2(\bar{\Omega})$ 为边界值 $g$ 在闭域上的光滑延拓。
1. **本质 Dirichlet 硬约束**：试探族

$$u_{\text{hard}}(x; \theta) = \tilde{g}(x) + \phi_{\partial\Omega}(x)\,u_\theta(x) \tag{31.34}$$

对一切网络参数 $\theta$ 恒有 $u_{\text{hard}}|_{\partial\Omega} \equiv g$；且当光滑神经网络族 $\{u_\theta\}$ 在 $C^1(\bar{\Omega})$ 中稠密时，$\{u_{\text{hard}}(\cdot; \theta)\}$ 在第 11 章 §11.3 迹空间仿射流形 $\tilde{g} + H_0^1(\Omega)$ 中依 $H^1(\Omega)$ 范数稠密（彻底消去 $(31.13)$–$(31.14)$ 中的边界罚项 $\lambda_{\text{bc}}, \beta$，令 Deep Ritz 严格恢复经典的协调 Rayleigh–Ritz 内部逼近！）。
2. **自然 Robin / Neumann 硬约束**：考虑一般边界条件 $\frac{\partial u}{\partial\boldsymbol{\nu}}(x) + \alpha(x)u(x) = h(x)\ (x \in \partial\Omega)$，其中 $\alpha, h$ 已光滑延拓至 $\bar{\Omega}$。定义向内部光滑延拓的外法向方向导数算子 $D_{\boldsymbol{\nu}} v := -\nabla\phi_{\partial\Omega} \cdot \nabla v$（由 $(31.32)$ 知在 $\partial\Omega_{\text{reg}}$ 上 $-\nabla\phi_{\partial\Omega} = \boldsymbol{\nu}$，故 $D_{\boldsymbol{\nu}} v|_{\partial\Omega} = \frac{\partial v}{\partial\boldsymbol{\nu}}$）。则双分支硬约束构造：

$$u_{\text{Robin}}(x; \theta) = u_{\theta,1}(x) - \phi_{\partial\Omega}(x)\Big(h(x) - D_{\boldsymbol{\nu}} u_{\theta,1}(x) - \alpha(x)u_{\theta,1}(x)\Big) + \phi_{\partial\Omega}(x)^2\,u_{\theta,2}(x) \tag{31.35}$$

在光滑边界 $\partial\Omega_{\text{reg}}$ 上恒等满足 $\frac{\partial u_{\text{Robin}}}{\partial\boldsymbol{\nu}} + \alpha u_{\text{Robin}} \equiv h$！

**证明**：（1）在 $\partial\Omega$ 上 $\phi_{\partial\Omega}=0$，故 $u_{\text{hard}} = \tilde{g} = g$。任取真解 $u \in \tilde{g} + H_0^1(\Omega)$，由 $C_c^\infty(\Omega)$ 在 $H_0^1(\Omega)$ 中的稠密性（第 11 章 §11.3），对任意 $\varepsilon > 0$，存在紧支光滑函数 $\psi \in C_c^\infty(\Omega)$ 使 $\|(u - \tilde{g}) - \psi\|_{H^1(\Omega)} < \varepsilon / 2$。因 $\operatorname{supp}(\psi) \Subset \Omega$ 远离边界，$\phi_{\partial\Omega}$ 在 $\operatorname{supp}(\psi)$ 上有严格正下界 $\delta_0 > 0$，故商函数 $w(x) := \psi(x) / \phi_{\partial\Omega}(x) \in C_c^2(\Omega)$ 良定且光滑！取神经网络 $u_\theta$ 在 $C^1(\bar{\Omega})$ 范数下充分逼近 $w$，利用乘积莱布尼茨法则即得 $\|u - u_{\text{hard}}(\cdot;\theta)\|_{H^1(\Omega)} < \varepsilon$。
（2）对 $(31.35)$ 在光滑边界点 $x \in \partial\Omega_{\text{reg}}$ 求外法向导数 $\partial_{\boldsymbol{\nu}}$，利用 $\phi_{\partial\Omega}|_{\partial\Omega} = 0$、$\partial_{\boldsymbol{\nu}}\phi_{\partial\Omega}|_{\partial\Omega} = -1$ 以及二次项 $\partial_{\boldsymbol{\nu}}(\phi_{\partial\Omega}^2)|_{\partial\Omega} = 2\phi_{\partial\Omega}\partial_{\boldsymbol{\nu}}\phi_{\partial\Omega}|_{\partial\Omega} = 0$：

$$\frac{\partial u_{\text{Robin}}}{\partial\boldsymbol{\nu}}\Big|_{\partial\Omega} = \frac{\partial u_{\theta,1}}{\partial\boldsymbol{\nu}} - (-1)\Big(h - \frac{\partial u_{\theta,1}}{\partial\boldsymbol{\nu}} - \alpha u_{\theta,1}\Big) + 0 = h - \alpha u_{\theta,1} = h - \alpha u_{\text{Robin}}\Big|_{\partial\Omega}$$

移项即证 $\frac{\partial u_{\text{Robin}}}{\partial\boldsymbol{\nu}} + \alpha u_{\text{Robin}} \equiv h$ 逐点精确成立，同时自由二阶项 $\phi_{\partial\Omega}^2 u_{\theta,2}$ 赋予内部曲率与高阶导数完全自由的逼近能力！ $\blacksquare$

### 31.4.2 精确 de Rham 复形铸入神经元：天生无散旋度网络与多连通上同调盲区

接下来考察流体力学与电磁学的生命线——**无散度守恒条件 $\nabla\cdot\mathbf{u} = 0$**（不可压缩流体体积守恒或磁场高斯磁通定律 $\nabla\cdot\mathbf{B} = 0$）。重温第 1 章 §1.2（外微分恒等式 $d^2 = 0$）与第 30 章 §30.4（有限元外微分 FEEC 精确复形）：在 $\mathbb{R}^3$ 中：

$$C^\infty(\Omega) \xrightarrow{\ \nabla\ } \mathfrak{X}(\Omega) \xrightarrow{\ \nabla\times\ } \mathfrak{X}(\Omega) \xrightarrow{\ \nabla\cdot\ } C^\infty(\Omega), \qquad \nabla\cdot(\nabla\times\mathbf{A}) \equiv 0$$

与其让神经网络直接输出三维向量场 $\mathbf{u}_\theta : \Omega \to \mathbb{R}^3$ 再添加软惩罚 $\|\nabla\cdot\mathbf{u}_\theta\|^2$，不如将神经网络后退一格放置在外微分复形的前驱势空间上（采用 $C^2$ 光滑激活函数如 $\tanh$ 或 $\operatorname{SiLU}$），在网络输出端通过自动微分显式接上一层精确的余微分/旋度算子：

- **二维流函数架构（$n = 2$）**：网络输出标量流函数 $\psi_\theta(x_1, x_2) \in \mathbb{R}$，定义速度场为辛正交梯度 $\mathbf{u}_\theta = \nabla^\perp \psi_\theta = \big(-\partial_{x_2}\psi_\theta,\ \partial_{x_1}\psi_\theta\big)^\top$；
- **三维矢量势架构（$n = 3$）**：网络输出三维矢量势 $\mathbf{A}_\theta(x) \in \mathbb{R}^3$，定义速度或磁场为 $\mathbf{u}_\theta = \nabla \times \mathbf{A}_\theta$；
- **任意 $n$ 维统一反对称张量势架构**：在一般 $n$ 维欧氏空间中（例如高维概率流连续性方程），令网络输出 $\binom{n}{2} = \frac{n(n-1)}{2}$ 个独立标量函数，组装成处处反对称的二阶张量场 $W_\theta^{ij}(x) = -W_\theta^{ji}(x)$，定义无散向量场的第 $i$ 分量为行散度：

$$u_\theta^i(x) := \sum_{j=1}^n \partial_{x_j} W_\theta^{ij}(x) \quad (i = 1,\dots,n) \implies \nabla\cdot\mathbf{u}_\theta(x) = \sum_{i=1}^n \sum_{j=1}^n \partial_{x_i x_j}^2 W_\theta^{ij}(x) \equiv 0 \tag{31.36}$$

由于二阶偏导数张量 $\partial_{x_i x_j}^2$ 关于指标 $(i, j)$ 对称，而 $W_\theta^{ij}$ 关于 $(i, j)$ 严格反对称，对称张量与反对称张量的全缩并在空间每一点、对任意未经训练的随机权重 $\theta$ 恒等于零！

> **【几何透视：多连通带孔域上的 de Rham 上同调陷阱与调和涡补全】**
> 许多研究者将 §31.4.1 的硬边界距离函数与 §31.4.2 的流函数网络简单相乘，在模拟圆柱绕流或机翼多连通域 $\Omega = \Omega_0 \setminus \bigcup_{k=1}^g \overline{\Omega}_k$（含 $g \ge 1$ 个内部固体障碍孔洞，外边界为 $\Gamma_0$，第 $k$ 个障碍物固壁为 $\Gamma_k$）时，迎头撞上了一个隐蔽至极的代数拓扑陷阱！
> 假设全部内外固壁均要求不可穿透滑移/无滑移条件 $\mathbf{u}\cdot\boldsymbol{\nu} = 0$。因为二维流函数沿边界的切向导数等于法向速度 $\partial_\tau \psi = \mathbf{u}\cdot\boldsymbol{\nu} = 0$，这只要求**流函数 $\psi$ 在每一条连通边界曲线 $\Gamma_0, \Gamma_1, \dots, \Gamma_g$ 上各自取常数**，但**绝不要求不同障碍物上的常数彼此相等**！
> 如果草率地令 $\psi_\theta(x) = \phi_{\partial\Omega}(x)\,\tilde{\psi}_\theta(x)$，则在所有内外边界上都有 $\psi_\theta|_{\Gamma_0} = \psi_\theta|_{\Gamma_k} = 0$。此时任取一条连接内圆柱壁 $p_k \in \Gamma_k$ 与外壁 $p_0 \in \Gamma_0$ 的横截割线 $\Sigma_k$，计算穿过圆柱与外壁之间通道的净流体体积通量：
> $$\Phi_k = \int_{\Sigma_k} \mathbf{u}_\theta \cdot \boldsymbol{\nu}_{\Sigma_k}\,ds = \int_{p_k}^{p_0} d\psi_\theta = \psi_\theta(p_0) - \psi_\theta(p_k) = 0 - 0 \equiv 0!$$
> 整个神经网络被它自己的拓扑结构锁死了零净通量，永远算不出非对称绕流！这正是第 1 章 §1.2–1.3 与第 30 章 §30.4 所揭示的 **Hodge–de Rham 第一上同调群 $H^1_{\text{dR}}(\Omega) \cong \mathbb{R}^g$** 非平凡的几何体现。正确的拓扑完备参数化必须显式引入 $g$ 个可学习的标量通量自由度 $\{\gamma_1, \dots, \gamma_g\} \subset \mathbb{R}$（配合在 $\Gamma_k$ 取 $1$、其余边界取 $0$ 的光滑拓扑调和示性势 $\chi_k(x)$，或内部奇点对数涡势 $-\frac{1}{2\pi}\ln|x - c_k|$，$c_k \in \Omega_k$）：
> $$\psi_{\text{complete}}(x; \theta, \boldsymbol{\gamma}) = \phi_{\partial\Omega}(x)\,\tilde{\psi}_\theta(x) + \sum_{k=1}^g \gamma_k \chi_k(x) \tag{31.37}$$
> 唯有补齐这 $g$ 维上同调生成元，神经旋度空间才能不漏一毫地覆盖整个物理无散解流形！

![图 31.7：R-函数光滑距离场硬边界构造与多连通域 Hodge 无散旋度势神经架构图](./img/fig_31_7.png)

*图 31.7：Rvachev $R_0$-函数光滑硬边界距离场与多连通域 Hodge 完备无散旋度网络。(a) 精确欧氏距离函数 $d(x,\partial\Omega)$ 在内部割迹（Cut Locus，抛物中轴与对角折痕）处产生不可微奇点，而基于 $R_0$-布尔代数构造的近似距离函数 $\phi_{\partial\Omega}(x)$ 既保持边界精确归零与一阶法向斜率 $\partial_{\boldsymbol{\nu}}\phi_{\partial\Omega} = -1$，又在全域内部实解析光滑；(b) 在含 $g=2$ 个圆柱障碍物的多连通流道中，必须在正合旋度支路 $\nabla^\perp(\phi_{\partial\Omega}\tilde{\psi}_\theta)$ 之外显式叠加上同调生成元 $\sum_{k=1}^2 \gamma_k \chi_k(x)$，方能解除通道零净通量拓扑枷锁并以机器零误差实现严格无散 $\nabla\cdot\mathbf{u}_\theta \equiv 0$。*

### 31.4.3 哈密顿神经网络（HNN）、辛网络与可微物理混合求解器

最后，我们将目光投向无耗散动力系统与多尺度演化偏微分方程的时间几何结构。

**1. 哈密顿神经网络（Hamiltonian Neural Networks, HNN）与保辛时间积分。**
在天体轨道力学、分子动力学或第 16 章孤立子可积波（KdV、非线性薛定谔方程）的数据驱动建模中，假设我们观测到正则相空间状态 $z = (q, p)^\top \in \mathbb{R}^{2d}$ 的采样轨迹，试图学习底层未知动力学。若使用普通神经常微分方程（Neural ODE）直接拟合右端向量场 $\dot{z} = \mathbf{f}_\theta(z)$，微小的回归误差必然破坏向量场的无散性与无穷小辛对称性 $(D\mathbf{f}_\theta)^\top J + J (D\mathbf{f}_\theta) = 0$，导致长时积分下相空间体积坍缩或爆炸，轨道迅速偏离真实能量曲面。

Greydanus、Dzamba 与 Yosinski（2019）借鉴第 3 章 §3.3 的经典分析力学结构提出了**哈密顿神经网络（HNN）**：禁止网络直接输出 $2d$ 维导数向量，而是令神经网络仅输出一个**标量能量函数** $H_\theta(q, p) \in \mathbb{R}$，再借助自动微分乘以标准反对称辛矩阵 $J = \begin{pmatrix} 0 & I_d \\ -I_d & 0 \end{pmatrix}$ 生成演化流：

$$\frac{d}{dt}\begin{pmatrix} q \\ p \end{pmatrix} = J \nabla_{q,p} H_\theta(q, p) = \begin{pmatrix} +\nabla_p H_\theta(q, p) \\ -\nabla_q H_\theta(q, p) \end{pmatrix} \tag{31.38}$$

同样地，对于无穷维保守哈密顿 PDE（如 $\partial_t u = \partial_x \frac{\delta \mathcal{H}}{\delta u}$），只需用局部卷积或积分网络参数化能量泛函 $\mathcal{H}_\theta[u] = \int_\Omega h_\theta(u, \nabla u)\,dx$，通过自动微分求泛函变分导数 $\frac{\delta\mathcal{H}_\theta}{\delta u}$ 后再作用精确反自伴离散泊松算子 $\mathcal{J}_h = -\mathcal{J}_h^\top$，即可构造严格保守的哈密顿神经 PDE！

**定理 31.4（HNN 的辛流守恒律与离散辛积分器匹配定理）**
设 $H_\theta \in C^2(\mathbb{R}^{2d}; \mathbb{R})$，记 $(31.38)$ 生成的精确时间 $t$ 流映射为 $\Phi_t^{H_\theta} : \mathbb{R}^{2d} \to \mathbb{R}^{2d}$。则：
1. **连续精确守恒**：对任意神经网络权重 $\theta$，流映射严格守恒学习能量 $H_\theta\big(\Phi_t^{H_\theta}(z_0)\big) \equiv H_\theta(z_0)$，且为精确辛微分同胚，保持辛 2-形式 $\omega = \sum_{i=1}^d dp_i \wedge dq_i$ 与相空间刘维尔体积不变：$\big(D\Phi_t^{H_\theta}(z)\big)^\top J\,\big(D\Phi_t^{H_\theta}(z)\big) \equiv J$。
2. **离散时间推进铁律**：若用步长 $\tau > 0$ 对 HNN 向量场 $(31.38)$ 作数值积分，采用显式欧拉或四阶显式 Runge–Kutta 格式仍会以 $O(\tau)$ 或 $O(\tau^5)$ 速率破坏辛形式并引发长时能量单向漂移；唯有配以第 30 章 §30.2 的**隐式中点辛格式**

$$\frac{z^{n+1} - z^n}{\tau} = J \nabla_{q,p} H_\theta\!\left(\frac{z^n + z^{n+1}}{2}\right) \tag{31.39}$$

（或采用直接复合上下三角势梯度切变辛映射 $(q, p) \mapsto (q, p - \tau\nabla_q V_{\theta,k}(q))$ 与 $(q + \tau\nabla_p T_{\theta,k}(p), p)$ 的显式**辛神经网络 SympNets**，Jin et al. 2020），离散映射 $z^n \mapsto z^{n+1}$ 才能严格保持离散辛形式不变，并由后向误差分析（影子哈密顿定理）保证能量误差在指数长的时间尺度 $O(e^{c/\tau})$ 内有界微幅振荡绝不漂移！

**证明**：（1）沿精确解轨线求导，$\frac{d}{dt}H_\theta(z(t)) = \nabla H_\theta(z)^\top J \nabla H_\theta(z) = 0$（因 $J^\top = -J$ 反对称）。记雅可比矩阵 $M(t) = D\Phi_t^{H_\theta}(z_0)$，其满足变分方程 $\dot{M} = J (D^2 H_\theta) M,\ M(0) = I_{2d}$。对 $M^\top J M$ 求导：$\frac{d}{dt}(M^\top J M) = M^\top (D^2 H_\theta) J^\top J M + M^\top J J (D^2 H_\theta) M = M^\top (D^2 H_\theta) M - M^\top (D^2 H_\theta) M = 0$（利用对称 Hessian $(D^2 H_\theta)^\top = D^2 H_\theta$ 及 $J^\top J = I,\ J^2 = -I$），故 $M(t)^\top J M(t) \equiv J$。
（2）对隐式中点格式 $(31.39)$ 两边关于初值 $z^n$ 求雅可比矩阵 $M_\tau = \frac{\partial z^{n+1}}{\partial z^n}$，记中点 Hessian $S = D^2 H_\theta\big(\frac{z^n+z^{n+1}}{2}\big)$，则 $(I - \frac{\tau}{2}J S)M_\tau = I + \frac{\tau}{2}J S$，这是对称矩阵 $S$ 与反对称 $J$ 的 Cayley 变换！两边左乘 $(I - \frac{\tau}{2}S J)$ 验算 $M_\tau^\top J M_\tau$：因 $(I + \frac{\tau}{2}S J) J (I + \frac{\tau}{2}J S) = J + \frac{\tau}{2}(SJ^2 + J^2 S) + \frac{\tau^2}{4}S J^3 S = J - \frac{\tau^2}{4}S J S$ 与左侧 $(I - \frac{\tau}{2}S J) J (I - \frac{\tau}{2}J S) = J - \frac{\tau^2}{4}S J S$ 完全恒等，移项即得 $M_\tau^\top J M_\tau \equiv J$！而对一般非分立 $H_\theta(q,p)$，显式欧拉 $M_\tau = I + \tau J S$ 给出 $M_\tau^\top J M_\tau = J + \tau^2 S J S \neq J$，破坏辛面积并令相体积按 $\det M_\tau = \det(I + \tau^2 S^2)^{1/2} > 1$ 单调膨胀发散！ $\blacksquare$

（注：对于兼具可逆弹性对流与不可逆粘性发热的复杂非平衡热力学偏微分系统，还可进一步引入 **GENERIC / OnsagerNet** 架构 $\dot{z} = L(z)\nabla E_\theta(z) - M_\theta(z)\nabla S_\theta(z)$，通过反对称泊松张量 $L^\top = -L$、半正定耗散矩阵 $M_\theta = G_\theta G_\theta^\top \succeq 0$ 及正交简并约束 $L\nabla S_\theta = \mathbf{0},\ M_\theta\nabla E_\theta = \mathbf{0}$，令神经网络同时严格服从热力学第一定律 $\dot{E}_\theta = 0$ 与热力学第二定律熵增原理 $\dot{S}_\theta \ge 0$！）

**2. 殊途同归的大合流：可微物理混合求解器（Differentiable Physics / Solver-in-the-Loop）。**
行文至此，我们终于可以跳出“传统网格数值法 vs 纯神经网络替代法”的二元对立思维。在真实工业级高雷诺数湍流、气候海气耦合或聚变等离子体模拟中，宏观质量、动量、能量守恒律以及椭圆压力泊松算子本就是人类历经三百年确立的精确数学真理，根本无需让神经网络从零去“重新猜一遍”导数法则与守恒律；真正困扰物理学家的是微观未解析尺度的**本构闭合项**（如大涡模拟 LES 中的亚格子雷诺应力张量 $\boldsymbol{\tau}_{\text{SGS}}$、多相流界面阻力或材料损伤软化率）。

现代科学机器学习最具生命力的终极形态，是将第 30 章的保结构离散求解器（有限体积守恒通量格式、无散谱投影步进器）直接用可微编程框架（JAX / PyTorch）编写为白盒算子层，仅在闭合本构节点嵌入满足伽利略平移不变与正交群 $\mathrm{O}(n)$ 张量等变性的紧凑神经网络 $\boldsymbol{\tau}_\theta$：

$$\mathbf{U}^{n+1} = \mathcal{S}_{\text{struct}}\Big(\mathbf{U}^n,\ \Delta t;\ \nabla\cdot\boldsymbol{\tau}_\theta\big(e(\mathbf{U}^n)\big)\Big) \tag{31.40}$$

训练时，让混合求解器在粗糙网格上连续滚动推进数十乃至数百个时间步，与高分辨率 DNS 基准或稀疏实验传感器比对轨迹损失，利用**离散伴随方程（Discrete Adjoint State Method，显存复杂度 $O(1)$ 独立于展开步数！）**穿透整条 PDE 演化链精确回传物理梯度更新 $\theta$。如此一来，传统保结构网格骨架牢牢锁死了通量守恒、CFL 因果稳定与无散拓扑，而内嵌神经网络则精准补齐了跨尺度亚格子物理——古老的偏微分方程分析与现代人工智能在此达成了最完美的共生。

![图 31.8：普通神经 ODE vs 哈密顿神经网络（配辛积分）相空间长时轨道及可微物理混合闭环图](./img/fig_31_8.png)

*图 31.8：哈密顿神经网络（HNN）的相空间保辛长时演化验证与可微物理（Differentiable Physics）混合架构。(a) 在强非线性单摆相平面长时推演（$t \in [0, 200]$）中，普通 Neural ODE 与配显式欧拉积分的 HNN 均破坏辛面积而发生轨道漂移或跨越分界线发散，唯有将 HNN 与隐式中点辛积分器（定理 31.4）耦合方能将能量偏差长期锁在有界微幅振荡带内；(b) “Solver-in-the-Loop”可微物理混合求解器将第 30 章保结构网格算子 $\mathcal{S}_{\text{struct}}$ 与 $\mathrm{O}(n)$ 等变亚格子网络 $\boldsymbol{\tau}_\theta$ 无缝融合，借助离散伴随法实现跨多步演化的物理守恒端到端学习。*

---

## 本章小结：物理—几何—分析对照表

本章站在偏微分方程现代分析、谱理论与保结构几何的交叉制高点，系统梳理了科学机器学习从单实例无网格求解器到无穷维神经算子、再到几何拓扑硬约束架构的完整知识图谱。我们将本章五大方法范式的核心特征凝练于下表：

| 方法范式 | 代表物理与工程场景 | 函数空间与无穷维几何底座 | 核心数学机制与代表定理 | 颠覆性优势 | 内在软肋与失效边界 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **传统保结构网格法**<br>（FEM / Spectral / DEC / FEEC，第 30 章） | 二/三维航空气动、固体结构、腔体电磁学、长时天体轨道 | 有限维分片多项式子空间 $V_h \subset H^k(\Omega)$；离散外微分同调复形 | Lax–Milgram、CFL 光锥包含、辛影子哈密顿量、Whitney 形式 | 严格收敛阶保证、机器精度守恒律、二/三维正向问题极快且稳健 | 自由度 $K^n$ 在 $n \ge 10$ 遭遇**维数灾难**；缺边界条件的病态反问题难以直接启动 |
| **强形式 PINNs**<br>（Raissi–Perdikaris–Karniadakis） | 稀疏 PIV/染料流场重建、未知粘性/渗透率反演、高维 HJB | 参数化光滑非线性流形 $\mathcal{M}_\Theta \subset C^\infty(\bar{\Omega})$ 上的 $L^2$ 残差最小二乘 | 自动微分精确链式求导；**定理 31.2（NTK 谱分层与梯度失衡律）** | 无网格散点同化稀疏实验数据与物理方程，正反问题无缝统一求解 | 高维 $\Delta u_\theta$ 二阶自动微分昂贵；固有**低频谱偏差**；非守恒点态残差在无粘激波处失真（需傅里叶特征+因果权重破局） |
| **弱形式 Deep Ritz**<br>（E & Yu） | 20–100 维椭圆/量子基态特征值、粗糙间断复合材料渗流 | Dirichlet 变分能量地形 $H^1(\Omega)$ 上的随机梯度下降；Barron 凸包 | **定理 31.1（Barron 空间 $O(M^{-1/2})$ 维数无关逼近）**；变分直接法 | 仅需一阶梯度 $\nabla u_\theta$（显存砍半），天然兼容间断系数弱解与高维空间 | 仅限具对称变分势能泛函的自伴系统；需每步重采样蒙特卡洛点并配硬边界防止负无界针刺 |
| **神经算子学习**<br>（DeepONet & FNO） | 全球实时集合气象大模型、万次翼型寻优、油藏不确定性量化 | 无穷维 Banach 函数空间映射 $\mathcal{G}^\dagger : \mathcal{A} \to \mathcal{U}$；多层频域格林积分流 | **定理 31.3（陈-陈普遍算子逼近）**；Kolmogorov $N$-宽度；**命题 31.1（零样本超分辨率）** | 离线训练一次，在线毫秒级单步前向推理（快 $10^3\text{–}10^5$ 倍）；FNO 具网格离散不变性 | 离线需大量高保真模拟数据；纯线性主干受困于移动激波 $N$-宽度；超长时自回归易累积高频误差 |
| **硬约束与保结构神经 PDE**<br>（ADF / Curl-Net / HNN / 可微物理） | 多连通不可压缩涡流、长时哈密顿多体/孤子、湍流亚格子 LES 闭合 | Rvachev R-函数距离流形、精确 de Rham 势复形、辛流形 $(T^*M, \omega)$ | **命题 31.2（硬边界完备性）**；Hodge 多连通上同调分解；**定理 31.4（HNN 辛匹配准则）** | 训练第 0 步即精确到机器零满足边界条件、$\nabla\cdot\mathbf{u}\equiv 0$ 与能量/辛守恒，消灭罚参数调优 | 多连通域须显式补齐 Betti 数个调和生成元；HNN 必须耦合隐式辛积分或 SympNet 方能离散保辛 |

**通向全书终章的双向桥梁**：在本章中，我们见证了现代偏微分方程理论（Green 积分核、Sobolev 迹空间、NTK 谱分析、de Rham 上同调与辛几何）如何照亮科学机器学习的黑箱，打造出为偏微分方程赋能的新一代智能计算武器（**AI for PDEs**）。而在即将开启的全书收官第 32 章中，我们将把望远镜彻底调转 $180^\circ$——去揭开当今席卷人类文明的生成式人工智能大模型（Stable Diffusion、Sora、AlphaFold 3 分子构型生成与流匹配大模型）的神秘面纱。届时读者将会恍然大悟：**原来生成式 AI 的每一根骨头、每一滴血液，从正向 Ornstein–Uhlenbeck 热扩散、Anderson 逆向抛物恒等变形、Tweedie 对数密度粘性 Hamilton–Jacobi 方程，直到拉直随机轨迹的 Benamou–Brenier 最优传输测地线，彻头彻尾就是一部波澜壮阔的偏微分方程史诗（PDEs for AI）！**

---

## 精选分层习题

### 【第一梯度：物理建模与解析推导】

**习题 31.1（高维高斯波包与单向脊波的 Barron 谱范数显式计算：为何它们不怕百维空间？）**
设空间维数 $n \ge 1$，求解域为单位球 $\Omega = B_1(0) \subset \mathbb{R}^n$。
1. 考虑各向同性高斯径向势函数 $u_1(x) = \exp\!\big(-\frac{|x|^2}{2\sigma^2}\big)$（$\sigma > 0$ 为固定宽度常数）。利用本书第 6 章与第 10 章傅里叶变换公式 $\widehat{u_1}(\xi) = (2\pi\sigma^2)^{n/2} \exp\!\big(-\frac{\sigma^2|\xi|^2}{2}\big)$，直接计算定义 31.1 中的全空间延拓一阶谱矩上界 $\frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} (1 + |\xi|)|\widehat{u_1}(\xi)|\,d\xi$，并利用 Stirling 公式渐近证明：当 $n \to \infty$ 时，$\|u_1\|_{\mathcal{B}(B_1)} \lesssim 1 + \sigma^{-1}\sqrt{n}$ 仅随维数呈**平方根多项式温和增长**（对比传统网格 $K^n$ 指数爆炸！），给出达到 $L^2$ 误差 $\varepsilon$ 所需的两层 ReLU 神经元个数上界 $M(n, \varepsilon)$。
2. 对比考察高维棋盘驻波函数 $u_2(x) = \prod_{j=1}^n \cos(k_0 x_j)$（固定波数 $k_0 > 0$）在立方体 $[-1, 1]^n$ 上的周期或紧支光滑截断延拓，说明其傅里叶支撑集集中在 $2^n$ 个顶点 $(\pm k_0, \dots, \pm k_0)$ 附近，估计其 Barron 范数随维数 $n$ 的增长阶，从而从正反两面印证 §31.1.3 的“高维 Barron 绿洲”几何判据。

> **【思路提示】**
> 第 1 问中，将 $\widehat{u_1}(\xi)$ 代入积分后，前置归一化因子 $\frac{(2\pi\sigma^2)^{n/2}}{(2\pi)^n} = (2\pi)^{-n/2}\sigma^n$ 恰好与 $n$ 维标准正态随机向量 $Z \sim \mathcal{N}(0, \sigma^{-2}I_n)$ 的概率密度归一化常数完全吻合！于是谱矩积分直接化为高斯期望 $1 + \mathbb{E}[|Z|] \le 1 + \big(\mathbb{E}[|Z|^2]\big)^{1/2} = 1 + \frac{\sqrt{n}}{\sigma}$！套用定理 31.1 公式 $(31.9)$ 立得 $M \lesssim \frac{n}{\sigma^2 \varepsilon^2}$，复杂度仅为 $O(n \varepsilon^{-2})$。第 2 问将 $\cos(k_0 x_j) = \frac{1}{2}(e^{ik_0 x_j} + e^{-ik_0 x_j})$ 展开为 $2^n$ 项指数和，每项乘光滑截断窗函数 $\chi(x) = \prod_{j=1}^n \eta(x_j)$（设 $\|\hat{\eta}\|_{L^1(\mathbb{R})} = C_\eta > 1$），当 $k_0$ 较大使 $2^n$ 个频谱包互不重叠时，$L^1$ 傅里叶范数按 $(C_\eta)^n$（且叠加 $|\xi| \approx \sqrt{n}k_0$）指数发散。

**习题 31.2（带圆孔矩形板的 Rvachev R-函数硬边界距离场验证与混合边值构造）**
在二维固体力学与渗流计算中，设求解域为中心挖去半径 $R = \frac{1}{4}$ 圆孔的正方形板 $\Omega = (-1, 1)^2 \setminus \overline{B_{1/4}(0)} \subset \mathbb{R}^2$。
1. 利用一维带形正规化距离函数 $\phi_x(x_1, x_2) = \frac{1 - x_1^2}{2}$、$\phi_y(x_1, x_2) = \frac{1 - x_2^2}{2}$ 与圆孔外部正规化距离函数 $\phi_c(x_1, x_2) = \frac{x_1^2 + x_2^2 - R^2}{2R}$，通过两次应用公式 $(31.33)$ 的布尔交运算构造全局距离场 $\phi_{\partial\Omega}(x)$。严格验证：在圆孔内壁 $|x| = R$ 以及正方形四条直边（除四个角点外）上，$\phi_{\partial\Omega} = 0$ 且外法向导数精确满足 $\boldsymbol{\nu}\cdot\nabla\phi_{\partial\Omega} = -1$；同时证明 $\phi_{\partial\Omega}$ 在开域 $\Omega$ 内部处处 $C^\infty$ 光滑！
2. 若外框正方形边界 $\Gamma_{\text{out}}$ 施加固定零电势 $u|_{\Gamma_{\text{out}}} = 0$，而内圆孔边界 $\Gamma_{\text{in}} = \partial B_R(0)$ 施加恒定热流注入 Neumann 条件 $\frac{\partial u}{\partial\boldsymbol{\nu}}\big|_{\Gamma_{\text{in}}} = q_0$（注意此时 $\boldsymbol{\nu} = -\frac{x}{|x|}$ 指向圆心内部！），试结合 $\phi_{\text{out}}$ 与 $\phi_c$ 写出同时精确满足内外混合边界条件的硬约束神经网络试探公式。

> **【思路提示】**
> 第 1 问先令 $\phi_{\text{rect}} = \phi_x + \phi_y - \sqrt{\phi_x^2 + \phi_y^2}$，再令 $\phi_{\partial\Omega} = \phi_{\text{rect}} + \phi_c - \sqrt{\phi_{\text{rect}}^2 + \phi_c^2}$。在圆孔壁 $|x|=R$ 上，$\phi_c = 0$ 而 $\phi_{\text{rect}} > 0$，求梯度时利用 $\nabla\sqrt{A^2 + B^2}\big|_{B=0,\ A>0} = \nabla A$ 消去 $\nabla\phi_{\text{rect}}$，仅剩 $\nabla\phi_c = \frac{x}{R} = -\boldsymbol{\nu}$，故 $\boldsymbol{\nu}\cdot\nabla\phi_{\partial\Omega} = -1$；内部因 $\phi_x, \phi_y, \phi_c > 0$ 故根号下平方和严格大于零，无任何奇点。第 2 问先对满足纯 Neumann 内壁条件的函数依命题 31.2 公式 $(31.35)$（仅用内圆距离 $\phi_c$，因为 $\phi_c$ 在外框严格正！）构造 $w_\theta(x)$，再外乘光滑截断权或令 $\tilde{\phi}_c = \frac{\phi_c}{\phi_c + \phi_{\text{out}}^2} \phi_{\text{out}}$ 进行光滑拼接，使外框归零且不干扰内圆壁的一阶法向导数。

---

### 【第二梯度：几何结构与先验估计证明】

**习题 31.3（随机傅里叶特征的 Bochner 平稳核性质与 PINN 条件数改善证明）**
设输入空间为 $\mathbb{R}^n$，随机傅里叶映射 $\gamma(x) \in \mathbb{R}^{2m}$ 由公式 $(31.18)$ 定义，外接单层线性读出或宽网络，考察最简线性化模型 $u_\theta(x) = \frac{1}{\sqrt{m}} \theta^\top \gamma(x)\ (\theta \in \mathbb{R}^{2m})$ 求解全空间或大周期环面上的阻尼泊松（屏蔽亥姆霍兹）方程 $(-\Delta + \mu_0) u = f$（$\mu_0 > 0$）。
1. 证明当特征维数 $m \to \infty$ 时，给定冻结高斯矩阵 $B \sim \mathcal{N}(0, \sigma_f^2 I)^{\otimes m}$ 下的函数正切核 $K_u^{(m)}(x, x') = \langle \nabla_\theta u_\theta(x), \nabla_\theta u_\theta(x')\rangle$ 依概率收敛于平移不变高斯核 $K_u^\infty(x - x') = \exp(-2\pi^2 \sigma_f^2 |x - x'|^2)$，并按本书傅里叶约定求出 $K_u^\infty$ 的连续傅里叶变换谱密度 $\widehat{K_u^\infty}(\xi)$。
2. 导出强形式残差核 $K_{rr}^\infty(x - x') = (-\Delta_x + \mu_0)(-\Delta_{x'} + \mu_0) K_u^\infty(x - x')$ 的谱密度 $\widehat{K_{rr}^\infty}(\xi) = (|\xi|^2 + \mu_0)^2 \widehat{K_u^\infty}(\xi)$。若目标真解 $u^*$ 的能量集中在高频球壳 $|\xi| \approx \xi_* \gg 1$ 上，通过求极值计算出使目标波数 $\xi_*$ 处残差收敛速率 $\widehat{K_{rr}^\infty}(\xi_*)$ 达到最大的**最优随机傅里叶带宽超参数 $\sigma_f^*$**（用 $\xi_*$ 和空间维数 $n$ 显式表示）！

> **【思路提示】**
> 第 1 问对独立同分布项 $\cos(2\pi \mathbf{b}_j\cdot x)\cos(2\pi \mathbf{b}_j\cdot x') + \sin(2\pi \mathbf{b}_j\cdot x)\sin(2\pi \mathbf{b}_j\cdot x') = \cos(2\pi\mathbf{b}_j\cdot(x-x'))$ 用弱大数定律即得 $K_u^\infty(z) = e^{-2\pi^2\sigma_f^2 |z|^2}$；其傅里叶变换为 $\widehat{K_u^\infty}(\xi) = (2\pi \sigma_f^2)^{-n/2} \exp\!\big(-\frac{|\xi|^2}{8\pi^2 \sigma_f^2}\big)$。第 2 问固定 $|\xi| = \xi_*$，对关于 $\sigma_f$ 的函数 $g(\sigma_f) = \sigma_f^{-n} \exp\!\big(-\frac{\xi_*^2}{8\pi^2 \sigma_f^2}\big)$ 取对数求导：$-\frac{n}{\sigma_f} + \frac{\xi_*^2}{4\pi^2 \sigma_f^3} = 0 \implies \sigma_f^* = \frac{\xi_*}{2\pi\sqrt{n}}$！这一简洁公式直接告诉实验者：在一维问题 $(n=1)$ 中若想捕捉 $\sin(50\pi x)$（即 $\xi_* = 50\pi$），应选 $\sigma_f^* = \frac{50\pi}{2\pi} = 25$ 量级，与 §31.2.5 代码完美呼应！

**习题 31.4（硬边界 Deep Ritz 方法的 Céa 型能量等价性与泛化误差分解定理）**
设有界光滑域 $\Omega \subset \mathbb{R}^n$ 上的一致椭圆算子 $\mathcal{L}u = -\nabla\cdot(A(x)\nabla u) + V(x)u = f$，满足 $\theta_0 |\xi|^2 \le A(x)\xi\cdot\xi \le \Lambda_0 |\xi|^2$，$0 \le V(x) \le \Lambda_0$，$f \in L^2(\Omega)$，零边界精确解为 $u^* \in H_0^1(\Omega)$。采用硬边界神经网络类 $\mathcal{F}_\Theta = \{ v_\theta = \phi_{\partial\Omega} u_\theta \subset H_0^1(\Omega) \}$ 极小化经验变分能量 $\widehat{\mathcal{E}}_M(v) = \frac{|\Omega|}{M}\sum_{i=1}^M \big(\frac{1}{2}A(X_i)\nabla v(X_i)\cdot\nabla v(X_i) + \frac{1}{2}V(X_i)v(X_i)^2 - f(X_i)v(X_i)\big)$，记总体连续能量为 $\mathcal{E}(v)$，经验极小解为 $\hat{v}_{\theta, M} \in \arg\min_{v \in \mathcal{F}_\Theta} \widehat{\mathcal{E}}_M(v)$。
1. 利用一阶变分欧拉–拉格朗日正交关系 $\int_\Omega (A\nabla u^*\cdot\nabla w + V u^* w - fw)\,dx = 0\ (\forall w \in H_0^1(\Omega))$ 及 Poincaré 不等式，严格证明**能量超额量与 $H_0^1$ 误差平方的双边等价性**：存在仅依赖 $(\theta_0, \Lambda_0, \Omega)$ 的正常数 $c_1, c_2 > 0$，使得对一切 $v \in H_0^1(\Omega)$：

$$c_1 \|v - u^*\|_{H^1(\Omega)}^2 \le \mathcal{E}(v) - \mathcal{E}(u^*) \le c_2 \|v - u^*\|_{H^1(\Omega)}^2$$

2. 由此导出 Deep Ritz 总体误差的**逼近误差 + 统计泛化误差分解不等式**：对任意参考网络 $v_\theta \in \mathcal{F}_\Theta$，证明：

$$c_1 \|\hat{v}_{\theta, M} - u^*\|_{H^1(\Omega)}^2 \le c_2 \inf_{v_\theta \in \mathcal{F}_\Theta} \|v_\theta - u^*\|_{H^1(\Omega)}^2 + 2 \sup_{v \in \mathcal{F}_\Theta} \big|\mathcal{E}(v) - \widehat{\mathcal{E}}_M(v)\big|$$

并据此解释：若未对网络权重范数加界（即 $\mathcal{F}_\Theta$ 无界），为什么固定样本集上第二项上确界会发散为 $+\infty$（对应 §31.2.2 指出的负向针刺过拟合现象）？

> **【思路提示】**
> 第 1 问令 $w = v - u^* \in H_0^1(\Omega)$，将 $v = u^* + w$ 代入 $\mathcal{E}(u^* + w) - \mathcal{E}(u^*)$，展开二次型后一次交叉项恰好由弱形式恒等于零，剩下纯二次能量 $\frac{1}{2}\int_\Omega (A\nabla w\cdot\nabla w + V w^2)\,dx$！结合一致椭圆性与第 11 章 §11.4 Poincaré 不等式 $\|w\|_{L^2} \le C_P \|\nabla w\|_{L^2}$ 立得上下界。第 2 问任取达到近似下确界的 $v_{\theta^*} \in \mathcal{F}_\Theta$，利用经验最优性 $\widehat{\mathcal{E}}_M(\hat{v}_{\theta,M}) \le \widehat{\mathcal{E}}_M(v_{\theta^*})$，作标准三项加减拆解：$\mathcal{E}(\hat{v}_{\theta,M}) - \mathcal{E}(u^*) = [\mathcal{E}(\hat{v}_{\theta,M}) - \widehat{\mathcal{E}}_M(\hat{v}_{\theta,M})] + [\widehat{\mathcal{E}}_M(\hat{v}_{\theta,M}) - \widehat{\mathcal{E}}_M(v_{\theta^*})] + [\widehat{\mathcal{E}}_M(v_{\theta^*}) - \mathcal{E}(v_{\theta^*})] + [\mathcal{E}(v_{\theta^*}) - \mathcal{E}(u^*)]$，中间项 $\le 0$，首尾泛化差受限于 $2\sup_{\mathcal{F}_\Theta}|\mathcal{E} - \widehat{\mathcal{E}}_M|$。

**习题 31.5（移动激波解流形的 Kolmogorov $N$-宽度 $O(p^{-1/2})$ 慢衰减下界严格证明）**
设空间域为 $\Omega = (0, 1)$，考察一维常速平流方程 $\partial_t u + \partial_y u = 0$ 从阶跃初值生成的时刻 $t = s \in [0, 1]$ 解流形 $\mathcal{M}_{\text{shock}} = \{ u_s(y) = \mathbf{1}_{y \ge s} : s \in [0, 1] \} \subset L^2(0, 1)$。
1. 将区间 $[0, 1]$ 等分为 $2p$ 个互不相交的小子区间 $I_j = [\frac{j-1}{2p}, \frac{j}{2p})\ (j = 1, \dots, 2p)$，构造差分函数族 $\phi_j(y) := \sqrt{2p}\,\big(u_{(j-1)/(2p)}(y) - u_{j/(2p)}(y)\big) = \sqrt{2p}\,\mathbf{1}_{I_j}(y)$。验证 $\{\phi_1, \dots, \phi_{2p}\}$ 构成 $L^2(0, 1)$ 中的一组**标准正交系**！
2. 设 $V_p \subset L^2(0, 1)$ 为**任意**维数不超过 $p$ 的线性子空间，记 $P_{V_p} : L^2(0,1) \to V_p$ 为正交投影算子。利用迹恒等式 $\sum_{j=1}^{2p} \|P_{V_p} \phi_j\|_{L^2}^2 \le \dim V_p \le p$ 及三角不等式，严格证明必存在至少一个下标 $j_* \in \{1,\dots,2p\}$ 使得 $\|\phi_{j_*} - P_{V_p}\phi_{j_*}\|_{L^2}^2 \ge \frac{1}{2}$，进而推导出 Kolmogorov $p$-宽度严格下界：

$$d_p\big(\mathcal{M}_{\text{shock}}; L^2(0,1)\big) \ge \frac{1}{4\sqrt{p}}$$

由此从纯几何角度彻底阐明为何标准线性主干 DeepONet 与传统 POD 降阶模型在无粘双曲激波算子学习中遭遇维数瓶颈。

> **【思路提示】**
> 第 1 问由 $I_j$ 互不相交且 $|I_j| = \frac{1}{2p}$ 立得 $\langle \phi_j, \phi_k\rangle = 2p \cdot \frac{1}{2p}\delta_{jk} = \delta_{jk}$。第 2 问在 $V_p$ 中取标准正交基 $\{e_1, \dots, e_r\}\ (r \le p)$，由 Bessel 不等式对每个 $e_l$ 有 $\sum_{j=1}^{2p} |\langle \phi_j, e_l\rangle|^2 \le \|e_l\|_{L^2}^2 = 1$，对 $l=1,\dots,r$ 求和得 $\sum_{j=1}^{2p} \|P_{V_p}\phi_j\|_{L^2}^2 \le r \le p$。结合勾股定理 $\sum_{j=1}^{2p} \|\phi_j - P_{V_p}\phi_j\|_{L^2}^2 = 2p - \sum_{j=1}^{2p}\|P_{V_p}\phi_j\|_{L^2}^2 \ge p$，由抽屉原理（平均值原理）必存在 $j_*$ 使 $\|\phi_{j_*} - P_{V_p}\phi_{j_*}\|_{L^2} \ge \frac{1}{\sqrt{2}}$。最后代回 $\phi_{j_*} = \sqrt{2p}(u_{s_-} - u_{s_+})$ 并用线性投影三角不等式 $\frac{1}{\sqrt{2}} \le \sqrt{2p}\big(\|u_{s_-} - P_{V_p}u_{s_-}\|_{L^2} + \|u_{s_+} - P_{V_p}u_{s_+}\|_{L^2}\big) \le 2\sqrt{2p}\sup_{u\in\mathcal{M}}\|u - P_{V_p}u\|_{L^2}$，两边同除 $2\sqrt{2p}$ 即得精确下界 $\frac{1}{4\sqrt{p}}$！

---

### 【第三梯度：数值算法思想与计算探索】

**习题 31.6（多连通圆柱绕流的保无散拓扑 PINN 重建与隐藏雷诺数反演算法设计）**
在二维矩形风洞通道 $\Omega = [-2, 6] \times [-2, 2] \setminus \overline{B_{0.5}(0,0)}$ 中，定常不可压缩粘性流体绕过圆心在原点的圆柱，满足无量纲 Navier–Stokes 方程组 $(\mathbf{u}\cdot\nabla)\mathbf{u} + \nabla p - \frac{1}{\mathrm{Re}}\Delta\mathbf{u} = \mathbf{0},\ \nabla\cdot\mathbf{u} = 0$，圆柱表面 $|x| = 0.5$ 为无滑移固壁 $\mathbf{u} = \mathbf{0}$，上下侧壁 $x_2 = \pm 2$ 为对称滑移壁 $u_2 = 0$。假设实验仅在圆柱下游尾迹区 $[0.6, 4.0] \times [-1.0, 1.0]$ 内提供了 $M_d = 150$ 个散乱 PIV 粒子测速点 $(x^{(l)}, \mathbf{u}_{\text{obs}}^{(l)})$，未知雷诺数 $\mathrm{Re}$ 与全场压力 $p(x)$ 均未测量。
1. 分析并设计一个严格满足 $\nabla\cdot\mathbf{u}_\theta \equiv 0$ 的流函数-压力神经网络 $(\psi_\theta, p_\theta)$：如果要求上下壁 $x_2 = \pm 2$ 处流函数分别取常数 $\psi|_{x_2=-2} = -Q/2,\ \psi|_{x_2=+2} = +Q/2$（总来流流量 $Q$ 未知！），而内圆柱壁 $|x|=0.5$ 上流函数取未知常数 $\psi_c \in \mathbb{R}$（允许非对称偏移！）且切向无滑移 $\nabla\psi|_{|x|=0.5} = \mathbf{0}$，请利用 §31.4.1–31.4.2 的思想写出含可学习拓扑参数 $(Q, \psi_c)$ 与二阶圆壁距离因子的显式流函数构造式。
2. 编写 PyTorch 伪代码或完整脚本计算三阶自动微分涡量输运残差（或引入辅助速度梯度张量将三阶导数降阶为一阶系统 Cauchy 应力形式 $\boldsymbol{\sigma} = -p I + \frac{1}{\mathrm{Re}}(\nabla\mathbf{u} + \nabla\mathbf{u}^\top)$ 以节省显存！），说明为何压力 $p_\theta$ 仅能唯一恢复至相差一个任意加性常数 $p(x) + C$。

> **【思路提示】**
> 第 1 问是 §31.4.1 与 §31.4.2 的综合试金石：内圆柱壁 $|x|=0.5$ 同时要求函数值为常数 $\psi_c$（法向不可穿透 $\partial_\tau \psi = 0$）且法向导数亦为零（切向速度 $\partial_{\boldsymbol{\nu}}\psi = 0$）！因此内圆距离因子 $\phi_c(x) = \frac{|x|^2 - 0.25}{1.0}$ 必须取**平方** $\phi_c(x)^2$ 以同时锁死一阶梯度！可构造光滑基底插值 $\psi_{\text{base}}(x; Q, \psi_c) = \frac{Q}{4}x_2 (1 - \eta_c(|x|)) + \psi_c \eta_c(|x|)$（其中径向光滑台函数 $\eta_c(r)$ 在 $r=0.5$ 处满足 $\eta_c(0.5)=1, \eta_c'(0.5)=0$，在 $r \ge 1.2$ 处恒为 $0$），再叠加 $\phi_c(x)^2 (4 - x_2^2) \tilde{\psi}_\theta(x)$，即可零误差满足全部固壁与滑移几何条件，且完整保留双通道独立流量自由度 $(Q, \psi_c)$！第 2 问将流函数求导一次得 $\mathbf{u}_\theta = \nabla^\perp\psi_\theta$，若再求 $\Delta\mathbf{u}_\theta$ 需三阶自动微分，工程上常引入对称粘性应力输出或涡量 $\omega_\theta$ 配相容性残差 $|\omega_\theta - \Delta\psi_\theta|^2$ 将最高导数降至二阶；因方程仅含 $\nabla p$，可在观测点中心锚定一点 $p_\theta(x_0) = 0$ 消除常数零空间。

**习题 31.7（二维涡量 Navier–Stokes 的 FNO 自回归推演与非线性混叠失稳 2/3 去混叠探索）**
考虑二维周期环面 $\mathbb{T}^2 = [0, 1)^2$ 上的不可压缩涡量输运方程 $\partial_t \omega + \mathbf{u}\cdot\nabla\omega = \nu\Delta\omega + f(x)$（其中 $\mathbf{u} = \nabla^\perp(-\Delta)^{-1}\omega$，$\nu = 10^{-4}$）。我们训练一个二维傅里叶神经算子 $\mathcal{G}_\theta$ 学习单步 $\Delta T = 1.0$ 映射 $\omega(\cdot, t) \mapsto \omega(\cdot, t + \Delta T)$，随后在测试阶段通过自回归复合 $\hat{\omega}^{(m+1)} = \mathcal{G}_\theta\big(\hat{\omega}^{(m)}\big)$ 连续向前滚动预测 $50$ 个时间步。
1. 将 §31.3.4 的 `SpectralConv1d` 推广为二维实谱卷积层 `SpectralConv2d`（使用 `torch.fft.rfft2(v, dim=(-2, -1), norm="forward")`）。请特别注意二维实数 FFT 的对称性陷阱：在频率平面 $(k_1, k_2) \in [-k_{\max}, k_{\max}] \times [0, k_{\max}]$ 中，为什么必须在第一维同时索引正频段 `[:modes1]` **以及负频段** `[-modes1:]` 两组独立的复权重矩阵 `weights1` 与 `weights2`？（若只索引 `[:modes1, :modes2]` 会丢失哪些方向的平面波？）。
2. 在自回归滚动至第 $20\text{–}40$ 步时，未经特殊处理的神经算子有时会在网格尺度附近突然爆发出高频棋盘格噪声（Rollout Instability）。从命题 31.1 的非线性混叠公式与谱方法经典的 **Orszag $2/3$ 去混叠法则（De-aliasing Rule）** 出发，设计一种在不重训模型或仅微调条件下的频域光滑谱滤波稳定策略，阐明其数学机理。

> **【思路提示】**
> 第 1 问是手写 2D/3D FNO 最容易犯的致命 Bug：二维实函数满足 $\hat{v}(-k_1, -k_2) = \overline{\hat{v}(k_1, k_2)}$，`rfft2` 仅把最后一维 $k_2$ 压缩为非负半轴 $[0, N_2/2]$，但第一维 $k_1$ 仍完整保留 $[0, \dots, N_1/2, -N_1/2+1, \dots, -1]$！象限 $(+k_1, +k_2)$ 代表沿东北-西南对角线传播的波，而 $(-k_1, +k_2)$ 代表正交的西北-东南向平面波，二者**不共轭相关**！若漏写 `out_ft[:, :, -modes1:, :modes2]`，网络在西北-东南方向彻底失明，丧失各向同性！第 2 问中，每一步自回归穿过 `GELU` 激活产生的倍频高频谐波若超过 $N/2$ 会折叠回低频（Aliasing），经过数十步指数放大引发数值爆炸；在每层激活前或自回归步间对 $|k| > \frac{2}{3}\cdot\frac{N}{2}$ 施加指数谱滤波器 $\exp(-\alpha (2|k|/N)^{2p})$（Hou–Li 谱粘性滤波），可干净滤除折叠伪能量而丝毫不损低中频物理涡结构。
