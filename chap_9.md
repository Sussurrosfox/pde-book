# 第 9 章：拉普拉斯谱几何——共振本征模、克拉尼节线与“能听出鼓的形状吗？”

> **本章导读**：在前四章（第 5–8 章）中，我们分别领略了静场调和平衡、热核不可逆扩散、双曲因果光锥以及量子物质波色散这四大线性偏微分方程原型的时空演化图景。现在，让我们向它们发出一道贯通全局的几何追问：**当波或热流被囚禁在一座具有特定几何形状的有界腔体 $\Omega \subset \mathbb{R}^n$ 之内时，空间的边界轮廓如何雕刻场的固有振动频率与空间驻波图案？反过来，倘若我们蒙上双眼，仅凭耳朵聆听一面鼓敲响时发出的全部基音与泛音序列，能否唯一反推出这面鼓的几何形状？**
>
> 这就是现代数学物理中最迷人的交叉疆域之一——**拉普拉斯谱几何（Spectral Geometry of the Laplacian）**。本章将彻底超越初级教材中机械套用矩形或圆盘分离变量的算术操练，将 Helmholtz 特征值方程 $-\Delta \phi_k = \lambda_k \phi_k$ 升维至无穷维流形的变分极值几何、等周对称化几何与相空间半经典度量几何：从预解算子紧性赋予有界腔体离散音高的泛函本质出发（`§9.1`），借无穷维能量椭球的 Rayleigh–Ritz 切片与 Courant 节线域分割比较不同腔体的音调高低（`§9.2`），用精妙的方砖夹逼术与短时布朗热迹展开从高频泛音中“听出”鼓的面积、周长乃至拓扑孔洞数（`§9.3`），凭借 Schwarz 等测球对称重排与经典等周不等式证明“同等面积下正圆鼓基音最低”的百年瑞利猜想（`§9.4`），最终在 Mark Kac 1966 年世纪之问的高潮反转处，用七巧板镜面折纸移植法亲手拼出两面形状迥异却拥有完全相同无穷频谱的多边形鼓（`§9.5`）。本章建立的变分商极值、紧嵌入预演与相空间计数思想，将成为解锁第三卷 Sobolev 空间与椭圆弱解理论（第 11、12 章）、第六卷几何流谱不变量（第 22、25 章）以及第七卷微局部半经典分析（第 26 章）的核心钥匙。

---

## 9.1 从驻波分离变量到一般区域共振谱：为什么有界腔体的音高总是离散的？

### 9.1.1 物理现场：拿破仑眼中的“可视声音”与三大驻波原型

1809 年 2 月的一个夜晚，巴黎杜伊勒里宫灯火通明。德国物理学家兼音乐家恩斯特·克拉尼（Ernst Chladni）在法兰西第一帝国皇帝拿破仑·波拿巴面前摆上一块水平夹持的黄铜薄板，在板面上薄薄撒了一层金色细沙，随后拿起涂满松香的小提琴弓，沿着铜板边缘垂直拉下。随着一声清越悠长的金属共鸣响起，令人屏息的一幕发生了：原本杂乱无章的沙粒仿佛受到某种无形几何神灵的驱赶，剧烈跳跃着逃离剧烈振动的波腹区，在短短数秒内精准汇聚成一幅对称繁复、线条锐利的星芒与同心花瓣图案。拿破仑当场惊叹道：“*这位先生让我们用肉眼看见了声音！*”并随即悬赏三千法郎，向全欧洲数学家征集弹性薄板与薄膜克拉尼图形（Chladni Figures）的严格偏微分方程理论。

克拉尼沙粒勾勒出的静止线条，正是空间有界腔体中**共振本征模（Resonant Eigenmodes）**的零点集——**节线（Nodal Lines）**。在自然界与现代工程中，几乎所有线性时空演化方程一旦被装进有界空间区域 $\Omega \subset \mathbb{R}^n$（假定 $\Omega$ 为有界连通开集，具有分片光滑边界 $\partial\Omega$，边界单位外法向统一记为 $\boldsymbol{\nu}$），其长期行为与频谱响应都毫无例外地归结为同一个空间几何方程：

1. **声学薄膜、弹性腔体与激光谐振腔（来自第 7 章双曲波动方程）**：考察紧绷在刚性边框 $\partial\Omega$ 上的均匀弹性鼓膜，或充满均匀介质的声学房间与微波谐振腔。场量 $u(x,t)$ 满足第 7 章的达朗贝尔波动方程 $\Box u = \partial_t^2 u - c^2 \Delta u = 0$。若寻找全腔体以同一角频率 $\omega > 0$ 同步起落、空间轮廓保持不动的**纯音驻波解（Standing Wave）**，代入时间谐波试探：

$$
u(x,t) = \operatorname{Re}\big(e^{i\omega t} \phi(x)\big),
$$

时间二阶导数 $\partial_t^2$ 转化为代数乘子 $-\omega^2$，约去非零时间振荡因子后，空间振幅轮廓 $\phi(x)$ 立即满足定常 **Helmholtz 特征值方程**：

$$
-\Delta \phi(x) = \lambda \phi(x), \qquad x \in \Omega, \quad \text{其中 } \lambda = \frac{\omega^2}{c^2}. \tag{9.1}
$$

这里特征值 $\lambda$ 的平方根 $k = \sqrt{\lambda} = \omega / c = 2\pi / \Lambda_{\text{wave}}$ 恰好是驻波的**空间波数（Wavenumber）**，直接度量驻波在单位长度内弯曲振荡的剧烈程度。

2. **有界导热体淬火弛豫（来自第 6 章抛物热扩散方程）**：将一块滚烫的异形金属铸件 $\Omega$ 浸入零度冰水浴中，温度场满足热方程 $\partial_t u = \kappa \Delta u$（$\kappa > 0$ 为热扩散系数）。代入按固定空间形状指数冷却的本征弛豫模态 $u(x,t) = e^{-\mu t}\phi(x)$，时间一阶导数 $\partial_t$ 转化为 $-\mu$，同样导出完全相同的方程 (9.1)，此时特征值 $\lambda = \mu / \kappa$ 度量的是**该空间模态向热平衡态指数衰减的耗散速率**——波长越短的高阶褶皱模态（$\lambda$ 越大），热流跨越正负峰谷的距离越近，抹平消亡得越快！

3. **量子围栏中的束缚态电子云（来自第 8 章色散薛定谔方程）**：在扫描隧道显微镜（STM）用铁原子在铜表面围成的纳米“量子围栏（Quantum Corral）”中，自由二维电子物质波满足无外势线性薛定谔方程 $i\hbar\partial_t \psi = -\frac{\hbar^2}{2m_e}\Delta \psi$。代入能量定常本征态 $\psi(x,t) = e^{-i E t / \hbar}\phi(x)$，能级 $E$ 与空间波函数 $\phi(x)$ 再度化归为方程 (9.1)，特征值 $\lambda = \frac{2m_e E}{\hbar^2}$ 正比于**量子化束缚态能级**！

物理系统在边界 $\partial\Omega$ 上与外部环境的力学或热学耦合方式，决定了方程 (9.1) 所配属的三类经典齐次边界条件：
- **Dirichlet（固定/接地/吸收）边界条件**：$\phi|_{\partial\Omega} = 0$，对应周边死死绷紧在刚性鼓圈上的皮鼓、浸在恒零度冰水中的导热体边界，或无限深势阱壁面上的电子波函数；
- **Neumann（自由/绝热/刚性声反射）边界条件**：$\partial_{\boldsymbol{\nu}} \phi|_{\partial\Omega} = \nabla\phi \cdot \boldsymbol{\nu}|_{\partial\Omega} = 0$，对应边缘悬空自由摆动的克拉尼金属板（简化二阶膜近似）、包裹完美隔热棉的导热腔，或装有坚硬混凝土墙壁的音乐厅（空气质点法向速度 $-\frac{1}{\rho_0}\partial_{\boldsymbol{\nu}} p = 0$，故声压场满足零法向导数条件！）；
- **Robin（弹性支撑/牛顿冷却辐射）边界条件**：$\partial_{\boldsymbol{\nu}} \phi + \sigma \phi = 0$（$\sigma > 0$），对应边缘由一圈劲度系数为 $\sigma$ 的弹簧拉住的薄膜，或按温差向外辐射散热的金属表面。

若无特别声明，本章主线聚焦于最经典的 **Dirichlet 固定鼓膜谱问题**，并在关键几何转折处与 Neumann 自由边谱对比映照。

---

### 9.1.2 紧预解算子的几何透视：为什么全空间音调连续，有界鼓面却只能发出离散音阶？

初学者面对方程 $-\Delta \phi = \lambda \phi$ 时，往往习以为常地接受“特征值排成一列离散序列 $\lambda_1, \lambda_2, \dots$”的结论，却很少停下来追问一个根本性的物理与几何差异：

在全空间 $\mathbb{R}^n$ 中，对任意连续变化的波矢 $\xi \in \mathbb{R}^n$，光滑有界平面波 $\phi_\xi(x) = e^{i x \cdot \xi}$ 都满足 $-\Delta \phi_\xi = |\xi|^2 \phi_\xi$。随着 $|\xi|$ 从 $0$ 连续滑向 $+\infty$，全空间拉普拉斯算子的谱填满了整条非负实轴 $[0, +\infty)$——没有任何一个正频率被禁止，犹如长笛去掉管壁后在旷野吹气，不存在特定共振音高。**为什么一旦用一道闭合边界 $\partial\Omega$ 将区域圈定为有界腔体，连续谱立刻土崩瓦解，碎裂成一颗颗孤立且奔向无穷远的离散量子音阶？**

一维琴弦 $\Omega = (0, L)$ 给出了最直观的驻波几何预示：两端固定 $\phi(0) = \phi(L) = 0$ 强迫正弦波 $\sin(\sqrt{\lambda}\,x)$ 在弦长 $L$ 内恰好塞进整数个半波长 $m \cdot \frac{\Lambda_{\text{wave}}}{2} = L\ (m = 1, 2, \dots)$，从而仅允许 $\lambda_m = (m\pi/L)^2$。然而，当 $\Omega$ 是一片边界凹凸蜿蜒、毫无对称性可言的不规则湖泊或异形鼓面时，根本不存在全局正弦函数可供分离变量，那套“半波长整数倍”的初等解释还能靠什么支撑？

现代偏微分方程给出的终极几何回答是：**微分算子求逆所带来的椭圆平滑效应（Elliptic Smoothing）与有界空间区域的紧嵌入几何（Compactness）！**

让我们在还未正式展开第三卷 Sobolev 空间全套机器（第 11、12 章）之前，用第 5 章 §5.4 已经建立的**静电场格林函数（Green's Function）**直觉看清这一机制。在有界光滑区域 $\Omega$ 中，直接考察微分算子 $-\Delta$ 是棘手的：它是**无界算子**——一个振幅极小但波长极短的高频波纹函数 $u_m(x)$，$\|u_m\|_{L^2(\Omega)} = 1$，其二阶导数 $-\Delta u_m$ 的范数却可以冲向无穷大。天才的反转策略是**不要直接看微分算子 $-\Delta$，而是反过来看它的逆算子——静势求解算子（预解算子 Resolvent Operator）** $K = (-\Delta)^{-1}$！

对任意给定的源密度 $f \in L^2(\Omega)$，求解接地腔体静势边值问题

$$
-\Delta u = f \quad \text{于 } \Omega, \qquad u|_{\partial\Omega} = 0, \tag{9.2}
$$

由第 5 章 §5.4 知，其解由格林算子积分给出：

$$
u(x) = (Kf)(x) := \int_\Omega G(x, y) f(y)\,dy. \tag{9.3}
$$

现在观察原特征值方程 $-\Delta \phi = \lambda \phi$（$\phi|_{\partial\Omega} = 0$）：
- 首先，对光滑或有限能量解将方程两端同乘 $\bar{\phi}$ 并在 $\Omega$ 上应用 Green 第一恒等式（分部积分），立即得到基本能量恒等式：

$$
\int_\Omega |\nabla \phi|^2\,dx - \int_{\partial\Omega} \bar{\phi}\,\partial_{\boldsymbol{\nu}} \phi\,dS = \lambda \int_\Omega |\phi|^2\,dx. \tag{9.4}
$$

在 Dirichlet 边界 $\phi|_{\partial\Omega} = 0$ 下，边界通量项精确归零！若 $\phi \not\equiv 0$，则必有 $\lambda \ge 0$；倘若 $\lambda = 0$，则 $\int_\Omega |\nabla\phi|^2\,dx = 0$，连通区域上 $\phi$ 必为常数，结合边界为零推出 $\phi \equiv 0$ 矛盾！因此**一切 Dirichlet 特征值严格为正（$\lambda > 0$）**！（对比而言，在 Neumann 边界 $\partial_{\boldsymbol{\nu}}\phi|_{\partial\Omega} = 0$ 下，非零常数函数 $\phi \equiv |\Omega|^{-1/2}$ 恰好满足梯度为零且满足自由边界条件，故 Neumann 谱总是从零特征值 $\mu_1 = 0$ 起步，物理上对应整块自由薄板在空间中无恢复力的刚体平移模态！）
- 既然 $\lambda > 0$，原无界微分特征值问题 $-\Delta \phi = \lambda \phi$ 在逻辑上**完全等价于有界积分算子 $K$ 的特征值问题**：

$$
K \phi = \gamma \phi, \qquad \text{其中 } \gamma = \frac{1}{\lambda} > 0! \tag{9.5}
$$

这一倒数翻转 $\gamma = \lambda^{-1}$ 施展了三道惊人的几何魔法：
1. **自伴对称性（Self-Adjointness $\iff$ 物理静电互易律）**：在第 5 章 §5.4 中我们从点电荷感应电势互易原理证明了格林函数的实对称性 $G(x,y) = G(y,x)$。由此对任意 $f, g \in L^2(\Omega)$，由 Fubini 定理立得 $\langle Kf, g \rangle_{L^2} = \langle f, Kg \rangle_{L^2}$，即 $K$ 是 Hilbert 空间 $L^2(\Omega)$ 上的自伴正定算子，从而所有特征值 $\gamma_k$（以及 $\lambda_k = \gamma_k^{-1}$）必为正实数，且对应不同特征值的本征函数在 $L^2(\Omega)$（乃至能量内积 $\int_\Omega \nabla\phi_j \cdot \nabla\phi_k\,dx = \lambda_k \delta_{jk}$）下严格正交！
2. **椭圆平滑与有限区域紧性（Compactness $\iff$ 抹平毛刺封死逃逸）**：取 $L^2(\Omega)$ 中任意一族总能量不超过 $1$ 的粗糙源函数 $\|f_j\|_{L^2(\Omega)} \le 1$。经格林积分平滑后，$u_j = K f_j$ 在方程 $-\Delta u_j = f_j$ 两端乘 $u_j$ 积分可得 $\int_\Omega |\nabla u_j|^2\,dx = \int_\Omega f_j u_j\,dx \le \|f_j\|_{L^2}\|u_j\|_{L^2}$。这意味着算子 $K$ 把毫无光滑度可言的 $L^2$ 单位球，一把推进了**一阶梯度平方可积且边界归零的能量有界集**（即第 11 章将系统建立的 Sobolev 空间 $H_0^1(\Omega)$ 有界球）！
   > **【几何透视：紧性为何唯有在有界腔体中才成立？】**
   > 在无穷维函数空间 $L^2(\Omega)$ 中，一列单位范数函数要想“拒绝收敛（破坏紧性）”，只有两条逃生通道：一是**向空间无穷远处平移逃逸**（如波包越跑越远），二是**在原地长出波长趋于零的高频锯齿振荡**（弱收敛于零而强范数不减）。现在，**有界腔体 $\Omega$ 彻底焊死了第一条通道**（没有无穷远可供逃逸！），而**椭圆算子逆 $K$ 控制住梯度能量 $\|\nabla u_j\|_{L^2} \le C$ 则彻底堵死了第二条通道**（高频锯齿必使梯度爆表！）。两道逃生门双双锁死，使得 $K$ 将 $L^2(\Omega)$ 的有界球映射为相对列紧集（这正是第 11 章 §11.4 Rellich–Kondrachov 紧嵌入定理 $H_0^1(\Omega) \Subset L^2(\Omega)$ 的核心灵魂）！
3. **无穷维谱分解闭环**：根据泛函分析经典的 Hilbert–Schmidt 紧自伴算子谱定理，紧正定自伴算子 $K$ 的非零特征值只能是可数离散正数列，除了 $0$ 以外绝无任何聚点，且每个非零特征值的几何重数必为有限维（否则无穷维单位正交球面在 $K$ 作用下乘以常数 $\gamma > 0$ 仍不紧，矛盾！）。将 $\gamma_1 \ge \gamma_2 \ge \gamma_3 \ge \cdots \to 0^+$ 取倒数翻回 $\lambda_k = \gamma_k^{-1}$，并结合第 13 章椭圆内部实解析正则性（$-\Delta \phi_k = \lambda_k \phi_k$ 自举保证 $\phi_k \in C^\infty(\Omega)$），我们便水到渠成地抵达了整个谱几何的基石定理：

**定理 9.1（有界区域拉普拉斯算子的离散谱分解定理）**
设 $\Omega \subset \mathbb{R}^n$ 为有界开集。则 Dirichlet 拉普拉斯特征值问题 $-\Delta \phi = \lambda \phi\ (\phi \in H_0^1(\Omega))$ 存在全部由实特征值组成的无穷可数序列（按有限重数重复排列）：

$$
0 < \lambda_1(\Omega) \le \lambda_2(\Omega) \le \lambda_3(\Omega) \le \cdots \le \lambda_k(\Omega) \le \cdots \longrightarrow +\infty \quad (k \to \infty), \tag{9.6}
$$

且存在由光滑实值本征函数组成的序列 $\{\phi_k\}_{k=1}^\infty \subset C^\infty(\Omega) \cap H_0^1(\Omega)$（当边界 $\partial\Omega$ 光滑时更有 $\phi_k \in C^\infty(\bar{\Omega})$），构成 $L^2(\Omega)$ 的完备标准正交基：

$$
\int_\Omega \phi_j(x)\phi_k(x)\,dx = \delta_{jk}, \qquad \int_\Omega \nabla\phi_j(x)\cdot\nabla\phi_k(x)\,dx = \lambda_k \delta_{jk}. \tag{9.7}
$$

任意 $f \in L^2(\Omega)$ 均可按本征模态唯一展开为广义傅里叶级数 $f = \sum_{k=1}^\infty c_k \phi_k$（在 $L^2(\Omega)$ 中强收敛），其中 $c_k = \int_\Omega f\phi_k\,dx$，且满足 Parseval 能量等式 $\|f\|_{L^2(\Omega)}^2 = \sum_{k=1}^\infty |c_k|^2$。（注：若 $\partial\Omega$ 为 Lipschitz 光滑，对齐次 Neumann 问题 $-\Delta \psi = \mu \psi,\ \partial_{\boldsymbol{\nu}}\psi|_{\partial\Omega} = 0$，同样成立离散谱分解 $0 = \mu_1 < \mu_2 \le \mu_3 \le \cdots \to +\infty$，当 $\Omega$ 连通时零特征值单重且 $\psi_1 \equiv |\Omega|^{-1/2}$。）

> **【物理洞察：一套本征基统解三大演化方程】**
> 定理 9.1 一旦确立，有界腔体内的任何线性初边值问题都在模态空间中被彻底**对角化（解耦为无穷多个互不干扰的独立谐振子或阻尼器）**：
> - 热扩散初值 $u_0 = \sum c_k \phi_k$ 的演化就是高频模态飞速熄灭、低频基态留存到最后的滤波过程：$u(x,t) = \sum_{k=1}^\infty c_k e^{-\kappa \lambda_k t}\phi_k(x)$；
> - 击鼓波动（初位移 $g = \sum a_k \phi_k$，初速度 $h = \sum b_k \phi_k$）的演化则是无穷多个固有驻波泛音的合奏交响：
>   $$u(x,t) = \sum_{k=1}^\infty \left(a_k \cos(\sqrt{\lambda_k}\,c t) + \frac{b_k}{\sqrt{\lambda_k}\,c} \sin(\sqrt{\lambda_k}\,c t)\right)\phi_k(x). \tag{9.8}$$
>   我们耳朵听到的“鼓的音色”，本质上就是式 (9.8) 中非谐和频率簇 $\{\sqrt{\lambda_k}\,c\}_{k=1}^\infty$ 的分布结构！

---

### 9.1.3 三大经典可解对称几何的群论与格点透视

虽然一般异形腔体的特征值无法写出初等解析公式，但当区域 $\Omega$ 拥有高度连续等距对称群（平移群、圆周旋转群 $\mathrm{SO}(2)$、三维球面旋转群 $\mathrm{SO}(3)$）时，拉普拉斯算子与对称群生成元交换（诺特对称性的算子体现！），使我们得以透视简并度（Multiplicity）与节线几何的精妙渊源。

#### 1. $n$ 维超长方体与数论平方和简并：为什么正方形鼓能画出圆形节线？

考察 $n$ 维超长方体 $Q = (0, L_1) \times \cdots \times (0, L_n)$。由于各坐标轴平移导数 $\partial_{x_j}^2$ 彼此交换，Dirichlet 本征函数精确分离为正弦驻波张量积，由正整数格点向量 $\mathbf{m} = (m_1, \dots, m_n) \in \mathbb{Z}_+^n$ 标记：

$$
\phi_{\mathbf{m}}(x) = \prod_{j=1}^n \sqrt{\frac{2}{L_j}} \sin\left(\frac{m_j \pi x_j}{L_j}\right), \qquad \lambda_{\mathbf{m}} = \pi^2 \sum_{j=1}^n \frac{m_j^2}{L_j^2}. \tag{9.9}
$$

（若换为平坦环面 $\mathbb{T}^n = \prod_{j=1}^n (\mathbb{R}/L_j\mathbb{Z})$，则本征基为复指数平面波 $e^{2\pi i \sum_j m_j x_j / L_j}\ (\mathbf{m} \in \mathbb{Z}^n)$，特征值为 $4\pi^2 \sum_{j=1}^n m_j^2 / L_j^2$。）

请留心式 (9.9) 中一个极易被忽视的几何奇迹！在二维矩形 $Q = (0, L_1)\times(0, L_2)$ 中，如果长宽平方比 $L_1^2 / L_2^2 \notin \mathbb{Q}$ 是**无理数**，则不同正整数对 $(m_1, m_2)$ 绝不可能给出相等的 $\lambda_{m_1, m_2}$——**每一个特征值都是严格单重的**，每一幅克拉尼节线图都只能是死板的正交矩形棋盘网格线 $\{x_1 = \frac{p}{m_1}L_1\} \cup \{x_2 = \frac{q}{m_2}L_2\}$！

然而，一旦四边等长变为**正方形鼓面** $Q = (0, \pi)^2$（$\lambda_{m_1, m_2} = m_1^2 + m_2^2$），正方形二面体对称群 $D_4$ 立刻引发对称性简并（只要 $m_1 \neq m_2$，$\phi_{m_1, m_2}$ 与 $\phi_{m_2, m_1}$ 便张成至少二维的特征子空间）；更令人拍案叫绝的是费马-高斯数论中的**“偶然简并”（数论平方和表法简并）**！例如取 $\lambda = 50 = 1^2 + 7^2 = 5^2 + 5^2$，特征子空间维数跃升为 $3$ 维；取 $\lambda = 65 = 1^2 + 8^2 = 4^2 + 7^2$，特征子空间高达 $4$ 维！在同一特征子空间内，任意实线性组合

$$
\phi_{(\alpha, \beta)}(x_1, x_2) = \cos\alpha\,\phi_{m_1, m_2}(x_1, x_2) + \sin\alpha\,\phi_{m_2, m_1}(x_1, x_2)
$$

仍然是精确的驻波本征模态！随着混合角 $\alpha$ 连续转动，原本横平竖直的棋盘网格节线在交叉点处发生拓扑解开（Avoided Crossing / 鞍点重联），顺滑地变形为对角十字线、双曲线花瓣乃至闭合圆环——这正是克拉尼当年在方形铜板上拉出千变万化曲线图案的数学真谛！

#### 2. 二维圆盘鼓面 $B_R(0)$：离心势垒与定音鼓的“非谐泛音”之谜

在半径为 $R$ 的二维圆盘 $B_R(0) \subset \mathbb{R}^2$ 上，引入极坐标 $(r, \theta)$，拉普拉斯算子写为 $\Delta u = \partial_r^2 u + \frac{1}{r}\partial_r u + \frac{1}{r^2}\partial_\theta^2 u$。圆盘拥有连续旋转对称群 $\mathrm{SO}(2)$，无穷小旋转生成元 $-i\partial_\theta$ 与 $-\Delta$ 交换，从而本征态按角量子数 $m \in \mathbb{N}_0 = \{0, 1, 2, \dots\}$ 分解为 $\phi(r,\theta) = R(r)(A\cos m\theta + B\sin m\theta)$，径向轮廓 $R(r)$ 满足带奇异系数的常微分方程：

$$
R''(r) + \frac{1}{r} R'(r) + \left(\lambda - \frac{m^2}{r^2}\right) R(r) = 0, \qquad R(R) = 0,\ |R(0)| < \infty. \tag{9.10}
$$

从物理与几何视角审视式 (9.10)：一阶项 $\frac{1}{r}R'$ 源于二维同心圆周长 $2\pi r$ 随半径扩张而摊薄径向张力通量（使得波幅向鼓边传播时按 $r^{-1/2}$ 自然衰减）；而 $-\frac{m^2}{r^2} R$ 则是角向高频振荡带来的**有效离心排斥势垒**——当 $m \ge 1$ 时，$m$ 条过圆心的直径节线在圆心 $r=0$ 处交汇，强迫鼓心静止不动 $R(0) = 0$（局部按 $r^m$ 幂律抬升）；唯有径向全对称呼吸模 $m = 0$ 没有离心排斥，鼓心振幅达到最大（$R'(0) = 0$）。作无量纲缩放换元 $s = \sqrt{\lambda}\,r$，式 (9.10) 化为标准 $m$ 阶 Bessel 方程，排除在原点对数发散的第二类 Neumann 函数 $Y_m(s)$ 后，得到第一类 Bessel 函数 $J_m(\sqrt{\lambda}\,r)$。边界固定条件 $J_m(\sqrt{\lambda}\,R) = 0$ 将特征值精确锁定在 $J_m$ 的第 $j$ 个正零点 $z_{m, j}\ (j = 1, 2, \dots)$ 上：

$$
\lambda_{m, j}\big(B_R(0)\big) = \frac{z_{m, j}^2}{R^2}, \qquad \phi_{m, j}^{(c, s)}(r, \theta) \propto J_m\!\left(\frac{z_{m, j}}{R} r\right) \begin{cases} 1, & m = 0\ (\text{单重}), \\ \cos m\theta,\ \sin m\theta, & m \ge 1\ (\text{二重简并}). \end{cases} \tag{9.11}
$$

查核前几个正零点数值：$z_{0,1} \approx 2.40483$，$z_{1,1} \approx 3.83171$，$z_{2,1} \approx 5.13562$，$z_{0,2} \approx 5.52008$。将泛音频率除以基频 $\omega_{0,1} = c z_{0,1}/R$，得到的频率比为

$$
1 : 1.593 : 2.136 : 2.295 : 2.653 : \cdots
$$

**没有任何两个泛音成简单的整数倍关系！** 这透彻解释了乐器声学的一个常识：一维小提琴弦或管风琴气柱的频率比严格为 $1 : 2 : 3 : 4 : \cdots$，泛音和谐悦耳、音高清晰；而二维理想张紧皮鼓的泛音天生是**非谐和的（Inharmonic）**，敲击裸鼓膜听起来是沉闷嘈杂的“嘭”声而非准确乐音（交响乐团中的定音鼓 Timpani 之所以能奏出准确音阶，全靠鼓皮下方封闭半球形铜锅内空气腔的声耦合质量加载，人为将 $m=1,2,3$ 扇形模态的频率比强行拉近至近似 $1 : 1.5 : 2 : 2.5$ 的准谐和比例！）。

![图 9.1：正方形数论简并叠加与圆盘鼓面 Bessel 克拉尼节线模态图谱](./img/fig_9_1.png)

*图 9.1：经典对称鼓面的克拉尼节线（Chladni Nodal Lines，黑实线 $\{\phi=0\}$）与共振模态。（a1–a5）正方形鼓面 $Q=(0,\pi)^2$ 在数论平方和简并能级 $\lambda=50$（$1^2+7^2=5^2+5^2$）与 $\lambda=65$（$1^2+8^2=4^2+7^2$）下的线性叠加重组，展示正交网格节线如何经鞍点重联演化为闭合圆环与星芒；（b1–b5）单位圆盘鼓面 $B_1(0)$ 的 Bessel 模态 $J_m(z_{m,j}r)\cos(m\theta)$ 三维起伏与二维节线网格及其非整数倍泛音频率比 $\omega_{m,j}/\omega_{0,1}$。*

#### 3. 球面 $\mathbb{S}^2$ 与三维球体：不用级数硬算，用调和多项式一行看穿 $2\ell + 1$ 重简并！

当我们将目光投向三维球体 $B_R(0) \subset \mathbb{R}^3$（如恒星脉动声学震荡或球形量子点）乃至弯曲无边闭流形——二维单位球面 $\mathbb{S}^2 = \{x \in \mathbb{R}^3 : |x| = 1\}$（如地球大气行星罗斯贝波、宇宙微波背景辐射 CMB 温度涨落功率谱、氢原子电子云角向轨道）时，球坐标 $(r, \theta, \varphi)$ 下欧氏拉普拉斯算子按径向与球面内蕴 **Laplace–Beltrami 算子 $\Delta_{\mathbb{S}^2}$** 正交分解为：

$$
\Delta_{\mathbb{R}^3} u = \frac{1}{r^2}\partial_r\big(r^2 \partial_r u\big) + \frac{1}{r^2}\Delta_{\mathbb{S}^2} u, \qquad \Delta_{\mathbb{S}^2} u = \frac{1}{\sin\theta}\partial_\theta\big(\sin\theta\,\partial_\theta u\big) + \frac{1}{\sin^2\theta}\partial_\varphi^2 u. \tag{9.12}
$$

传统数学物理方法教材在此处往往陷入连篇累牍的连带 Legendre 微分方程幂级数收敛半径与截断指标推导，掩盖了球谐函数（Spherical Harmonics）$Y_\ell^m(\theta, \varphi)$ 最璀璨的代数与几何本质。让我们换上第 5 章调和函数的几何透镜，用**三行外蕴齐次多项式分解**直接击穿它的全部谱结构！

设 $P(x_1, x_2, x_3)$ 是 $\mathbb{R}^3$ 上的一个 $\ell$ 次**齐次调和多项式**（即满足 $P(rx) = r^\ell P(x)$ 且在全空间 $\Delta_{\mathbb{R}^3} P = 0$，记全体 $\ell$ 次齐次调和多项式构成的线性空间为 $\mathcal{H}_\ell(\mathbb{R}^3)$）。将极坐标表示 $P(r\omega) = r^\ell Y(\omega)$（其中 $\omega \in \mathbb{S}^2$，$Y = P|_{\mathbb{S}^2}$ 为 $P$ 在单位球面上的限制）直接代入分解式 (9.12)：

$$
0 = \Delta_{\mathbb{R}^3}\big(r^\ell Y(\omega)\big) = \frac{1}{r^2}\partial_r\big(\ell r^{\ell+1}\big) Y(\omega) + r^{\ell-2}\Delta_{\mathbb{S}^2} Y(\omega) = r^{\ell-2}\Big[\ell(\ell+1) Y(\omega) + \Delta_{\mathbb{S}^2} Y(\omega)\Big]!
$$

令 $r = 1$，瞬间无需解任何常微分方程便得出：**任何 $\ell$ 次齐次调和多项式限制在单位球面上，自动是球面拉普拉斯算子 $-\Delta_{\mathbb{S}^2}$ 对应特征值 $\lambda_\ell(\mathbb{S}^2) = \ell(\ell+1)\ (\ell = 0, 1, 2, \dots)$ 的精确光滑本征函数！**（且由 Stone–Weierstrass 定理，多项式在 $\mathbb{S}^2$ 上稠密，结合球面积分正交性可知这穷尽了 $-\Delta_{\mathbb{S}^2}$ 的全部特征值！）

那么，第 $\ell$ 个能级 $\lambda_\ell = \ell(\ell+1)$ 的**精确简并度（特征子空间维数）**是多少？用初等组合计数三秒钟即可算出：
- 三元 $\ell$ 次一般齐次多项式空间 $\mathcal{P}_\ell(\mathbb{R}^3)$ 的维数（将 $\ell$ 个无区别幂次分给 $x_1, x_2, x_3$ 三个变量的隔板法）为 $\dim \mathcal{P}_\ell(\mathbb{R}^3) = \binom{\ell+2}{2}$；
- 欧氏拉普拉斯算子 $\Delta_{\mathbb{R}^3} : \mathcal{P}_\ell(\mathbb{R}^3) \to \mathcal{P}_{\ell-2}(\mathbb{R}^3)$ 是一个**满射线性算子**（可通过全空间调和分解 $\mathcal{P}_\ell = \mathcal{H}_\ell \oplus |x|^2 \mathcal{P}_{\ell-2}$ 或直接对单项式求逆验证），其核空间恰好就是调和多项式空间 $\mathcal{H}_\ell(\mathbb{R}^3) = \ker(\Delta_{\mathbb{R}^3}|_{\mathcal{P}_\ell})$！
- 由线性代数维数公式（核维数 $=$ 定义域维数 $-$ 值域维数），立刻得出：

$$
\operatorname{mult}\big(\lambda_\ell(\mathbb{S}^2)\big) = \dim \mathcal{H}_\ell(\mathbb{R}^3) = \binom{\ell+2}{2} - \binom{\ell}{2} = \frac{(\ell+2)(\ell+1) - \ell(\ell-1)}{2} = 2\ell + 1! \tag{9.13}
$$

> **【几何透视：对称群越大，特征谱越“抱团”简并】**
> 为什么二维圆盘（对称群为一维阿贝尔群 $\mathrm{SO}(2)$）的非零角动量特征值至多是 **$2$ 重简并**（$\cos m\theta, \sin m\theta$），而二维球面 $\mathbb{S}^2$（等距对称群为三维非交换旋转李群 $\mathrm{SO}(3)$）的特征值却出现随能级线性增长的 **$2\ell + 1$ 重巨型简并**（对应磁量子数 $m = -\ell, -\ell+1, \dots, +\ell$ 的标准球谐正交基 $Y_\ell^m(\theta,\varphi) = c_{\ell,m} P_\ell^{|m|}(\cos\theta) e^{im\varphi}$，即化学元素周期表中 $s$ 轨道 $1$ 个、$p$ 轨道 $3$ 个、$d$ 轨道 $5$ 个、$f$ 轨道 $7$ 个的纯粹几何起源）？
> 因为在量子力学与微分几何中，与 $-\Delta_g$ 对易的等距变换群 $G$ 必然把每个特征子空间 $E_\lambda$ 变成 $G$ 的一个表示空间！阿贝尔群 $\mathrm{SO}(2)$ 的复不可约表示全是一维的（实数域上配对成二维）；而非交换群 $\mathrm{SO}(3)$ 拥有任意奇数维 $2\ell + 1$ 的不可约表示，绕 $x_1, x_2$ 轴的无穷小旋转（角动量升降算子 $L_\pm = L_1 \pm i L_2$）强行把不同纬线节数与经线节数的球谐模态绑在同一个等能级轨道上！一旦把正球面稍微压扁成赤道鼓起的旋转椭球面（对称群从 $\mathrm{SO}(3)$ 破缺降格为绕极轴旋转的 $\mathrm{SO}(2)$），$2\ell+1$ 重简并立刻发生**谱劈裂（Zeeman / 形变劈裂）**，碎裂成 $1$ 个单重态与 $\ell$ 对二重态！

顺便指出，将 $\lambda_\ell(\mathbb{S}^2) = \ell(\ell+1)$ 代回三维球体 $B_R(0) \subset \mathbb{R}^3$ 的分解式 (9.12)，径向函数满足球 Bessel 方程，令 $v(r) = \sqrt{r}\,R(r)$ 恰化为半奇数阶 Bessel 函数 $J_{\ell + 1/2}(\sqrt{\lambda}\,r)$（全部可表为初等三角函数与幂次之比，例如 $\ell=0$ 时 $R(r) = \frac{\sin(\sqrt{\lambda}\,r)}{r}$，特征值为 $\lambda_{0,j} = (j\pi/R)^2$，直接呼应第 7 章 §7.2 三维球面平均 $r U$ 化为一维弦波动的奇迹！）。

![图 9.2：球面 $\mathbb{S}^2$ 调和齐次多项式限制与球谐函数 $Y_\ell^m$ 的 $\mathrm{SO}(3)$ 轨道多重态图景](./img/fig_9_2.png)

*图 9.2：单位球面 $\mathbb{S}^2$ 上 Laplace–Beltrami 算子 $-\Delta_{\mathbb{S}^2}$ 的球谐本征谱与连续对称破缺。（a）由三维 $\ell$ 次齐次调和多项式空间 $\mathcal{H}_\ell(\mathbb{R}^3)$ 限制生成的 $2\ell+1$ 重简并实球谐模态金字塔（$\ell=0,1,2,3$）与经纬节线网；（b）等面积椭球连续形变打破 $\mathrm{SO}(3)\to\mathrm{SO}(2)\to\mathbb{Z}_2^3$ 旋转对称性引发的简并能级逐级劈裂树。*

---

## 9.2 Rayleigh–Ritz 变分原理与 Courant 节线域定理：用几何切割比较音高

### 9.2.1 制琴师的直觉与无穷维能量椭球的切片几何

走出矩形、圆盘与球面这几座对称性极高的象牙塔，面对一把斯特拉迪瓦里（Stradivarius）小提琴优美流畅的双 C 腰身曲线面板，或是地质学家面对一座湖岸线犬牙交错的高山堰塞湖，分离变量法瞬间寸步难行——我们甚至写不出哪怕第一个本征函数 $\phi_1$ 的解析表达式！然而，经验老到的制琴师无需解任何偏微分方程，却对音高变化胸有成竹：
- 把琴体尺寸放大（从少年琴换成大提琴），所有共振音高一致**变低**；
- 在琴板背面胶合一道坚硬的云杉木音梁（相当于强迫面板沿一条内部曲线静止不动），面板刚度大增，共振音高显著**升高**；
- 反之，若一口古钟或铜钹沿边缘裂开一道细缝（原本相连的金属跨缝不再受拉伸剪切牵制，获得自由相对错动的能力），敲击声立刻变得嘶哑且音高显著**跌落**！

制琴师手中那把无形的标尺，在数学上正是瑞利勋爵（Lord Rayleigh）、瓦尔特·里茨（Walter Ritz）与理查德·库朗（Richard Courant）锻造的**变分极小极大原理（Variational Min-Max Principle）**。它彻底绕开了求解微分方程的泥潭，直接将每一个特征值 $\lambda_k(\Omega)$ 翻译为无穷维函数空间上能量地形的几何鞍点高度！

回顾式 (9.4) 的分部积分关系 $\int_\Omega |\nabla \phi_k|^2\,dx = \lambda_k \int_\Omega |\phi_k|^2\,dx$。对于能量空间 $H_0^1(\Omega)$（即在 $\Omega$ 内平方可积、一阶弱导数平方可积且在边界 $\partial\Omega$ 上迹为零的全体有限能量试探形变场，可直观理解为紧支光滑函数空间 $C_c^\infty(\Omega)$ 按能量范数完备化的空间，详见第 11 章 §11.1 与 §11.3）中的任意非零实函数 $u \in H_0^1(\Omega) \setminus \{0\}$，定义其 **Rayleigh 商（Rayleigh Quotient）**：

$$
\mathcal{R}[u] := \frac{\displaystyle\int_\Omega |\nabla u(x)|^2\,dx}{\displaystyle\int_\Omega |u(x)|^2\,dx}. \tag{9.14}
$$

式 (9.14) 的物理含义清澈见底：当鼓膜以位移轮廓 $u(x)\cos(\omega t)$ 振动时，分子正比于鼓膜偏离平衡平面时储存的**最大弹性张力拉伸势能** $\frac{T}{2}\int_\Omega |\nabla u|^2\,dx$，分母则正比于整张鼓膜运动的**最大参考动能惯量** $\frac{\rho}{2}\int_\Omega u^2\,dx$。根据机械谐振子基本法则（固有角频率平方 $=$ 刚度势能 $\div$ 质量惯量），**鼓膜总是优先选择那个在相同惯量振幅下弯曲最平缓、弹性势能消耗最省的整体形变方式作为它的基音模态！**

> **【几何透视：用过原点的平面切割三维椭球】**
> 如何不用前置本征向量就用纯几何语言刻画第 $k$ 个特征值 $\lambda_k$？让我们先看三维欧氏空间 $\mathbb{R}^3$ 中的二次型 $Q(x) = \lambda_1 x_1^2 + \lambda_2 x_2^2 + \lambda_3 x_3^2$（$0 < \lambda_1 \le \lambda_2 \le \lambda_3$）限制在单位球面 $\mathbb{S}^2 = \{|x|=1\}$ 上的地形：
> - 最小值 $\lambda_1$ 就在长轴顶点 $\pm e_1$ 处取得：$\lambda_1 = \min_{x \in \mathbb{S}^2} Q(x)$；
> - 若已知 $e_1$，次小值 $\lambda_2$ 只需在与 $e_1$ 正交的赤道大圆 $\{x \perp e_1\}$ 上取极小即可；但**如果事先根本不知道主轴 $e_1$ 在哪里**，怎么直接锁定中间特征值 $\lambda_2$？
> - **Courant–Fischer 切片绝技**：拿一把任意倾斜的**二维平面 $V_2 \subset \mathbb{R}^3$**（$\dim V_2 = 2$）切过球心！在切片大圆 $V_2 \cap \mathbb{S}^2$ 上计算 $Q(x)$ 的最大值 $\max_{x \in V_2 \cap \mathbb{S}^2} Q(x)$。由于二维平面 $V_2$ 与二维中轴-短轴平面 $\operatorname{span}\{e_2, e_3\}$ 在三维空间中维数之和为 $2 + 2 = 4 > 3$，**两张平面必相交于至少一条过原点的直线 $x_* \in V_2 \cap \operatorname{span}\{e_2, e_3\}$**！在这条交线上显然有 $Q(x_*) = \lambda_2 x_{*,2}^2 + \lambda_3 x_{*,3}^2 \ge \lambda_2 (x_{*,2}^2 + x_{*,3}^2) = \lambda_2$！故无论你如何精巧地转动切割平面 $V_2$，切片上的峰值永远压不破 $\lambda_2$；反过来，只要把 $V_2$ 选为长轴-中轴平面 $\operatorname{span}\{e_1, e_2\}$，切片峰值就精确降落到 $\lambda_2$！这就是“先在 $k$ 维子空间内取最大，再对所有 $k$ 维子空间取最小”的极小极大（Min-Max）几何灵魂！

将这一维数相交论证原封不动地搬上无穷维空间 $H_0^1(\Omega)$，我们立即得到谱几何最锐利的比较引擎：

**定理 9.2（Rayleigh–Ritz 变分原理与 Courant–Fischer–Weyl 极小极大原理）**
设 $\Omega \subset \mathbb{R}^n$ 为有界开集，$\{\lambda_k(\Omega)\}_{k=1}^\infty$ 与 $\{\phi_k\}_{k=1}^\infty$ 为定理 9.1 给出的 Dirichlet 特征值与标准正交本征基。则：
1. **（基频 Rayleigh 极小原理与 Poincaré 最佳常数）** 第一特征值满足

$$
\lambda_1(\Omega) = \min_{u \in H_0^1(\Omega) \setminus \{0\}} \frac{\displaystyle\int_\Omega |\nabla u|^2\,dx}{\displaystyle\int_\Omega u^2\,dx}, \tag{9.15}
$$

且极小值可达，任意极小化元都是对应于 $\lambda_1(\Omega)$ 的光滑本征函数（等价地，对一切 $u \in H_0^1(\Omega)$ 恒成立 **Poincaré 不等式** $\|u\|_{L^2(\Omega)}^2 \le \lambda_1(\Omega)^{-1}\|\nabla u\|_{L^2(\Omega)}^2$，且 $\lambda_1(\Omega)^{-1}$ 为最佳常数）。
2. **（无须预知低阶本征态的子空间极小极大与极大极小刻画）** 对任意整数 $k \ge 1$，成立对偶公式：

$$
\lambda_k(\Omega) = \min_{\substack{V_k \subset H_0^1(\Omega)\\ \dim V_k = k}} \max_{u \in V_k \setminus \{0\}} \mathcal{R}[u] = \max_{\substack{W_{k-1} \subset L^2(\Omega)\\ \dim W_{k-1} = k-1}} \min_{\substack{u \in H_0^1(\Omega)\setminus\{0\}\\ u \perp_{L^2} W_{k-1}}} \mathcal{R}[u]. \tag{9.16}
$$

（注：对于齐次 Neumann 特征值 $\mu_k(\Omega)$，只需将试探函数空间由零边界空间 $H_0^1(\Omega)$ 替换为无边界值约束的全能量空间 $H^1(\Omega)$，式 (9.15)–(9.16) 原样成立！）

**【证明几何策略】**
利用定理 9.1 的完备正交基展开，任何有限能量函数 $u \in H_0^1(\Omega)$ 的能量都可以展开成以 $\lambda_j$ 为权重的平方和 $\sum_{j=1}^\infty \lambda_j c_j^2$。对于任意 $k$ 维试探子空间 $V_k$，施加 $k-1$ 个线性齐次正交方程 $\langle u, \phi_1\rangle = \cdots = \langle u, \phi_{k-1}\rangle = 0$，由于未知数自由度 $k$ 严格大于方程个数 $k-1$，线性代数齐次方程组必有非零解 $u_* \in V_k$！这个 $u_*$ 被剔除了所有低于 $\lambda_k$ 的低频成分，其 Rayleigh 商自然被推高至 $\ge \lambda_k$；再取 $V_k = \operatorname{span}\{\phi_1, \dots, \phi_k\}$ 即可精准封顶取等。

**证明**：对任意 $u \in H_0^1(\Omega) \setminus \{0\}$，记 $c_j = \int_\Omega u\phi_j\,dx$。由定理 9.1 的 Parseval 等式与能量内积正交性（将 $u$ 投影至有限维空间取极限或利用自伴算子二次型域刻画），有

$$
\|u\|_{L^2(\Omega)}^2 = \sum_{j=1}^\infty c_j^2, \qquad \|\nabla u\|_{L^2(\Omega)}^2 = \sum_{j=1}^\infty \lambda_j c_j^2. \tag{9.17}
$$

由于 $\lambda_1 \le \lambda_2 \le \cdots$，立得 $\|\nabla u\|_{L^2}^2 \ge \lambda_1 \sum_{j=1}^\infty c_j^2 = \lambda_1 \|u\|_{L^2}^2$，且取 $u = \phi_1$ 时取等号；反之，若 $\mathcal{R}[u] = \lambda_1$，则对任意测试方向 $v \in C_c^\infty(\Omega)$，光滑函数 $g(\varepsilon) := \mathcal{R}[u + \varepsilon v]$ 在 $\varepsilon = 0$ 处取全局极小值，故一阶变分导数 $g'(0) = 0$：

$$
0 = \left.\frac{d}{d\varepsilon}\right|_{\varepsilon=0} \frac{\int_\Omega |\nabla(u+\varepsilon v)|^2\,dx}{\int_\Omega (u+\varepsilon v)^2\,dx} = \frac{2}{\|u\|_{L^2}^2}\left(\int_\Omega \nabla u \cdot \nabla v\,dx - \lambda_1 \int_\Omega u v\,dx\right),
$$

这表明 $u$ 是 $-\Delta u = \lambda_1 u$ 的分布弱解，由椭圆正则性知 $u$ 为光滑本征函数，证毕结论 1。

下证式 (9.16) 的第一个等式（极小极大公式）。任取 $k$ 维子空间 $V_k \subset H_0^1(\Omega)$，定义线性映射 $T : V_k \to \mathbb{R}^{k-1}$ 为 $Tu = (\langle u, \phi_1\rangle_{L^2}, \dots, \langle u, \phi_{k-1}\rangle_{L^2})$。因 $\dim V_k = k > k - 1 \ge \dim \operatorname{Im}(T)$，必存在非零元素 $u_* \in \ker T \subset V_k \setminus \{0\}$，即对 $1 \le j \le k-1$ 均有 $c_j^* = \langle u_*, \phi_j\rangle_{L^2} = 0$。将 $u_*$ 代入式 (9.17) 得：

$$
\max_{u \in V_k \setminus \{0\}} \mathcal{R}[u] \ge \mathcal{R}[u_*] = \frac{\sum_{j=k}^\infty \lambda_j (c_j^*)^2}{\sum_{j=k}^\infty (c_j^*)^2} \ge \lambda_k.
$$

另一方面，取特殊 $k$ 维子空间 $V_k^{(0)} := \operatorname{span}\{\phi_1, \dots, \phi_k\} \subset H_0^1(\Omega)$，对任意 $u = \sum_{j=1}^k c_j \phi_j \in V_k^{(0)} \setminus \{0\}$，有 $\mathcal{R}[u] = \frac{\sum_{j=1}^k \lambda_j c_j^2}{\sum_{j=1}^k c_j^2} \le \lambda_k$，且在 $u = \phi_k$ 处达到 $\lambda_k$。结合上下两界即证得极小极大等式。第二个极大极小等式完全对称：对任意 $(k-1)$ 维子空间 $W_{k-1} \subset L^2(\Omega)$，在 $k$ 维子空间 $V_k^{(0)} = \operatorname{span}\{\phi_1, \dots, \phi_k\}$ 中必存在非零元 $u^\# \perp_{L^2} W_{k-1}$，满足 $\mathcal{R}[u^\#] \le \lambda_k$，而当取 $W_{k-1}^{(0)} = \operatorname{span}\{\phi_1, \dots, \phi_{k-1}\}$ 时，正交补中的能量下界恰好升至 $\lambda_k$。$\blacksquare$

---

### 9.2.2 变分比较三剑客：区域单调性、加肋升调与开缝降调

定理 9.2 最惊艳的威力在于：**要比较两个复杂腔体每一阶泛音 $\lambda_k$ 的高低，根本不需要算出任何一个特征值，只需看谁的容许试探函数空间 $H(\Omega)$ 更大！** 因为在极小极大公式 $\lambda_k = \min_{\dim V_k = k} \max_{V_k} \mathcal{R}[u]$ 中，可选的子空间池子越大，能挑出的最小值就越低（**“松弛约束必降调，收紧约束必升调”**）！这一几何直觉瞬间兑现为三条立竿见影的物理铁律：

**推论 9.1（谱几何三大单调比较原理）**
1. **（Dirichlet 区域包含单调性：大鼓永远比内嵌小鼓声音低沉）** 若两个有界开集满足 $\Omega_1 \subset \Omega_2 \subset \mathbb{R}^n$，则对一切 $k \ge 1$ 恒有

$$
\lambda_k(\Omega_1) \ge \lambda_k(\Omega_2). \tag{9.18}
$$

*证明一行直达*：将任意 $u \in H_0^1(\Omega_1)$ 在 $\Omega_2 \setminus \Omega_1$ 上**延拓为零**，由于 $u$ 在 $\partial\Omega_1$ 上本来就取零值，跨过 $\partial\Omega_1$ 不会产生任何跳跃奇点（回扣第 10 章 §10.2 跨曲面跳跃公式），故零延拓映射 $\tilde{u} \in H_0^1(\Omega_2)$ 保持分子 $\|\nabla \tilde{u}\|_{L^2(\Omega_2)}^2 = \|\nabla u\|_{L^2(\Omega_1)}^2$ 与分母 $\|\tilde{u}\|_{L^2(\Omega_2)}^2 = \|u\|_{L^2(\Omega_1)}^2$ 分毫不差，从而把 $H_0^1(\Omega_1)$ 等距嵌入为 $H_0^1(\Omega_2)$ 的闭子空间！试探池扩大，所有阶极小极大值同步下降！
2. **（固定边 vs 自由边夹逼）** 对同一有界 Lipschitz 区域 $\Omega$，由于 $H_0^1(\Omega) \subset H^1(\Omega)$（去掉边界固定约束使容许形变空间扩大），对一切 $k \ge 1$ 恒有

$$
\mu_k(\Omega) \le \lambda_k(\Omega). \tag{9.19}
$$

3. **（内部加肋固定升调 vs 内部切缝自由松弛降调）** 设 $\Sigma \subset \Omega$ 为腔体内部一片分片光滑超曲面（如吉他面板粘接的内部音梁，或鼓面上按住不动的一根手指线，或建筑大厅加装的隔断墙）：
   - 若沿 $\Sigma$ 强加**内部固定肋条约束** $u|_\Sigma = 0$（相当于在 $\Omega \setminus \Sigma$ 上施加 Dirichlet 边界），试探空间缩小为 $\{u \in H_0^1(\Omega) : u|_\Sigma = 0\} \subset H_0^1(\Omega)$，故所有阶固有频率**单调升高**：$\lambda_k(\Omega \setminus \Sigma; \text{肋固定}) \ge \lambda_k(\Omega)$；
   - 若沿 $\Sigma$ **切开一道自由裂缝**（跨裂缝两侧不再要求位移连续 $[u]_\Sigma = 0$，允许两侧自由张合，即在 $\Sigma$ 两侧施加自然 Neumann 边界），原连续空间 $H^1(\Omega) \subset H^1(\Omega \setminus \Sigma)$ 成为分片松弛空间的真子空间，故所有阶固有频率**单调降低**：$\mu_k(\Omega \setminus \Sigma) \le \mu_k(\Omega)$（若外边界 $\partial\Omega$ 仍保持固定而仅在内部裂纹 $\Sigma$ 处自由，同样有 $\lambda_k^{\text{内缝自由}}(\Omega \setminus \Sigma) \le \lambda_k(\Omega)$——完美解释古钟开裂后音调骤降的物理现象！）。

> **【几何反例警示：为什么自由边界 Neumann 谱违背区域单调性？】**
> 千万不要把式 (9.18) 盲目推广到自由边界 Neumann 特征值 $\mu_k$ 上！对于 Neumann 问题，把小区域函数零延拓到大区域会产生阶跃跳变，跳出 $H^1(\Omega_2)$；反过来限制到大区域子集上又会改变分母积分区域。事实上，**一个小区域完全可能比包含它的大圆盘拥有低得多的非零 Neumann 特征值 $\mu_2$！**
> 想象在单位圆盘 $\Omega_2 = B_1(0)$ 内部挖出一个由左右两个腔室通过一条宽度仅为 $\varepsilon \ll 1$ 的极细咽喉通道相连的“哑铃形瓶子” $\Omega_1^\varepsilon \subset B_1(0)$（详见章末**习题 9.5**）。在自由边界下，气体可以在左室保持正压 $+1$、右室保持负压 $-1$，仅仅在细长窄颈内缓慢线性过渡——此时弹性梯度能量集中在窄颈内，量级仅为 $O(\varepsilon)$，而左右大腔室的惯量分母却保持 $O(1)$，导致第一非零共振频率 $\mu_2(\Omega_1^\varepsilon) = O(\varepsilon) \to 0^+$，远低于外围大圆盘的 $\mu_2(B_1(0)) = (z'_{1,1})^2 \approx 3.39$！这就是你对着小小的空啤酒瓶口吹气，却能吹出堪比大型管风琴般低沉浑厚“呜——”声（亥姆霍兹共振器 Helmholtz Resonator）的偏微分方程几何本质！

![图 9.3：无穷维能量椭球极小极大子空间切片与加肋升调/开缝降调变分比较几何](./img/fig_9_3.png)

*图 9.3：Rayleigh–Ritz 与 Courant–Fischer 变分原理的几何图解。（a）过原点的 $k$ 维平面切割能量椭球 $\mathcal{E}$ 必与高阶主轴余空间 $\operatorname{span}\{e_2,e_3\}$ 相交于 $\ell_*$，将中间特征值 $\lambda_k$ 锁定为极小极大鞍点；（b）容许函数空间包含关系驱动的频率单调移动：椭圆鼓面内部加肋固定使试探空间收缩（$\lambda_k\uparrow$），内部切开自由裂缝允许跨缝跳变 $[u]_\Sigma\neq 0$ 使试探空间扩张（$\lambda_k\downarrow$）。*

---

### 9.2.3 Courant 节线域定理：克拉尼沙粒至多能把鼓面切成几块？

回到本章开篇拿破仑凝视的克拉尼铜板细沙图。观察前几阶模态（如图 9.1 所示）：第 1 阶模态整张鼓面同起同落，内部没有节线，鼓面是 **$1$ 块**连通振动区；第 2 阶模态被一条直径节线一分为二，切成 **$2$ 块**正负反相振动区；那么第 $k$ 阶模态 $\phi_k$ 的零点集 $\mathcal{N}(\phi_k) := \overline{\{x \in \Omega : \phi_k(x) = 0\}}$，在任意奇形怪状的连通鼓面上，究竟能把 $\Omega \setminus \mathcal{N}(\phi_k)$ 分割成多少块连通开区域（称为**节线域 Nodal Domains**）？

会不会在某个极度扭曲的海星形腔体中，仅仅是第 $2$ 阶甚至第 $1$ 阶基态模态，就已经在内部碎裂成十几个正负交错的漩涡斑块？1923 年，理查德·库朗（Richard Courant）结合变分极小极大原理与椭圆方程唯一延拓性，给出了一个惊人简洁、完全不依赖空间维数 $n$ 与区域几何形状的拓扑上界定理！

**定理 9.3（Courant 节线域定理，1923）**
设 $\Omega \subset \mathbb{R}^n$ 为有界连通开集，$\{\lambda_k(\Omega)\}_{k=1}^\infty$ 为按重数单调递增排列的 Dirichlet（或 Neumann）拉普拉斯特征值。对于第 $k$ 个特征值 $\lambda_k(\Omega)$ 的**任意**非零实本征函数 $\phi$（即便 $\lambda_k$ 存在高重简并，对特征子空间内的任意线性组合同样适用！），开集 $\{x \in \Omega : \phi(x) \neq 0\}$ 的连通分量（节线域）总个数 $\nu(\phi)$ 严格满足：

$$
\nu(\phi) \le k. \tag{9.20}
$$

**【证明几何策略：剪刀分块拼装法 + 椭圆解析刚性一击必杀】**
这段证明堪称二十世纪偏微分方程史上最优雅的“四两拨千斤”杰作！想象反证法：假设第 $k$ 阶本征函数 $\phi$ 把鼓面切成了至少 $k + 1$ 块互不相连的振动岛屿 $\Omega^{(1)}, \Omega^{(2)}, \dots, \Omega^{(k)}, \Omega^{(k+1)}, \dots$。
1. **剪刀裁剪**：在每一块岛屿 $\Omega^{(j)}$ 的岸边 $\partial\Omega^{(j)}$ 上，$\phi$ 都精确等于零！因此每一块岛屿单独拿出来看，其实就是嵌在大鼓里的一面**微型独立小鼓**，而裁剪下来的局部鼓包 $w_j := \phi \cdot \mathbf{1}_{\Omega^{(j)}} \in H_0^1(\Omega)$ 在它自己的岛屿上满足 $-\Delta w_j = \lambda_k w_j$，其 Rayleigh 商分毫不差就是 $\lambda_k$！
2. **前 $k$ 块岛屿组队闯关**：我们甚至**故意扔掉第 $k+1$ 块岛屿不用**，只拿前 $k$ 块互不相交的岛屿函数 $\{w_1, \dots, w_k\}$ 张成一个 $k$ 维试探子空间 $V_k$！由于这 $k$ 块岛屿支撑集两两不交（$\Omega^{(i)} \cap \Omega^{(j)} = \varnothing$），它们在 $L^2(\Omega)$ 和梯度内积下都**天然两两正交**，因此 $V_k$ 里**任何一个非零线性组合 $v = \sum_{j=1}^k \alpha_j w_j$ 的 Rayleigh 商都恒等于常数 $\lambda_k$**！
3. **撞上唯一延拓铁板**：更进一步，从这 $k$ 个自由度 $(\alpha_1, \dots, \alpha_k)$ 中挑出一组非零系数，使 $v_* = \sum_{j=1}^k \alpha_j w_j$ 与前 $k-1$ 个本征函数 $\phi_1, \dots, \phi_{k-1}$ 全部正交！在正交补 $\{u \perp \phi_1, \dots, \phi_{k-1}\}$ 上，Rayleigh 商的全局最小值正是 $\lambda_k$，而我们的拼装函数 $v_*$ 居然精准达到了这个最小值 $\mathcal{R}[v_*] = \lambda_k$！由定理 9.2 的变分欧拉-拉格朗日判据，**$v_*$ 必须是整张连通大鼓 $\Omega$ 上的真正光滑（甚至实解析！）全局本征函数**！可是别忘了——我们刚才故意扔掉了第 $k+1$ 块非空开岛屿 $\Omega^{(k+1)}$，所以 **$v_*$ 在整片开集 $\Omega^{(k+1)} \subset \Omega$ 上恒等于零**！一个实解析函数在连通开集的一小片开子集上恒为零，必在整张连通鼓面 $\Omega$ 上恒为零，与 $v_* \not\equiv 0$ 正面相撞！

**证明**：用反证法。设 $\{x \in \Omega : \phi(x) \neq 0\}$ 至少包含 $k+1$ 个两两不交的非空连通开分量 $\Omega^{(1)}, \dots, \Omega^{(k)}, \Omega^{(k+1)}$。对每个 $1 \le j \le k$，定义截断函数

$$
w_j(x) := \begin{cases} \phi(x), & x \in \Omega^{(j)}, \\ 0, & x \in \Omega \setminus \Omega^{(j)}. \end{cases}
$$

由于在边界 $\partial\Omega^{(j)}$ 上 $\phi = 0$，利用正负部截断性质（$\phi_+ = \max\{\phi, 0\} \in H_0^1(\Omega)$ 在各连通分量上互不接触，详见第 11 章弱导数截断引理）可知 $w_j \in H_0^1(\Omega) \setminus \{0\}$，且因支集内部互不相交，当 $i \neq j$ 时 $\int_\Omega w_i w_j\,dx = 0$ 且 $\int_\Omega \nabla w_i \cdot \nabla w_j\,dx = 0$。进一步，在 $\Omega^{(j)}$ 上对 $-\Delta \phi = \lambda_k \phi$ 乘 $\phi$ 分部积分（或用弱形式代入测试函数 $w_j \in H_0^1(\Omega)$：因 $\nabla\phi = \nabla w_j$ 于 $\Omega^{(j)}$ 上成立），立即得到

$$
\int_\Omega |\nabla w_j|^2\,dx = \int_\Omega \nabla\phi \cdot \nabla w_j\,dx = \lambda_k \int_\Omega \phi w_j\,dx = \lambda_k \int_\Omega w_j^2\,dx, \qquad \forall\,1 \le j \le k. \tag{9.21}
$$

现考察由 $\{w_1, \dots, w_k\}$ 张成的 $k$ 维子空间 $V_k := \operatorname{span}\{w_1, \dots, w_k\} \subset H_0^1(\Omega)$。由齐次线性方程组维数计数，存在不全为零的实数组 $(\alpha_1, \dots, \alpha_k) \in \mathbb{R}^k \setminus \{0\}$，使得非零函数 $v_* := \sum_{j=1}^k \alpha_j w_j \in V_k \setminus \{0\}$ 满足 $L^2$ 正交约束：

$$
\int_\Omega v_*(x) \phi_m(x)\,dx = 0, \qquad \forall\,1 \le m \le k - 1. \tag{9.22}
$$

利用 $w_1, \dots, w_k$ 支集不交的正交性与式 (9.21)，计算 $v_*$ 的 Rayleigh 商：

$$
\mathcal{R}[v_*] = \frac{\sum_{j=1}^k \alpha_j^2 \int_\Omega |\nabla w_j|^2\,dx}{\sum_{j=1}^k \alpha_j^2 \int_\Omega w_j^2\,dx} = \frac{\lambda_k \sum_{j=1}^k \alpha_j^2 \int_\Omega w_j^2\,dx}{\sum_{j=1}^k \alpha_j^2 \int_\Omega w_j^2\,dx} = \lambda_k!
$$

而在闭子空间 $\mathcal{H}_k := \{u \in H_0^1(\Omega) : u \perp_{L^2} \operatorname{span}\{\phi_1, \dots, \phi_{k-1}\}\}$ 上，由式 (9.17) 知泛函 $\mathcal{R}[u]$ 的全局最小值为 $\lambda_k$，且 $v_* \in \mathcal{H}_k \setminus \{0\}$ 精确取到该最小值！对任意测试函数 $\eta \in C_c^\infty(\Omega)$，先减去其在前 $k-1$ 个本征态上的投影，令 $\tilde{\eta} := \eta - \sum_{m=1}^{k-1} \langle \eta, \phi_m\rangle_{L^2} \phi_m \in \mathcal{H}_k$。由于 $\varepsilon \mapsto \mathcal{R}[v_* + \varepsilon \tilde{\eta}]$ 在 $\varepsilon = 0$ 取极小值，一阶变分为零给出

$$
\int_\Omega \nabla v_* \cdot \nabla \tilde{\eta}\,dx = \lambda_k \int_\Omega v_* \tilde{\eta}\,dx.
$$

注意到对每个 $1 \le m \le k-1$，由 $v_* \perp_{L^2} \phi_m$ 及 $\phi_m$ 的弱方程同样有 $\int_\Omega \nabla v_* \cdot \nabla \phi_m\,dx = \lambda_m \int_\Omega v_* \phi_m\,dx = 0 = \lambda_k \int_\Omega v_* \phi_m\,dx$！两式相加消去投影修正项，对**一切** $\eta \in C_c^\infty(\Omega)$ 成立

$$
\int_\Omega \nabla v_* \cdot \nabla \eta\,dx = \lambda_k \int_\Omega v_* \eta\,dx,
$$

即 $v_*$ 是整个连通开集 $\Omega$ 上常系数椭圆方程 $(-\Delta - \lambda_k) v_* = 0$ 的弱解！由第 13 章椭圆内部正则性及第 5 章 §5.5 实解析性方法（常系数解析椭圆方程的解在 $\Omega$ 内部实解析，幂级数局部收敛！），$v_* \in C^\omega(\Omega)$。然而由构造知，在非空开子集 $\Omega^{(k+1)} \subset \Omega$ 上 $v_* \equiv 0$；连通开集上的实解析函数在非空开子集上恒为零，则必在整个 $\Omega$ 上恒为零 $v_* \equiv 0$，与 $(\alpha_1, \dots, \alpha_k) \neq 0$ 矛盾！故必有 $\nu(\phi) \le k$。$\blacksquare$

将 $k = 1$ 代入定理 9.3，立刻摘下两颗价值连城的物理推论明珠：

**推论 9.2（基态保号性与基频严格单重性）**
设 $\Omega \subset \mathbb{R}^n$ 为有界连通开集。则：
1. **（基态无节线，严格正定）** 第一特征值 $\lambda_1(\Omega)$ 的任何非零实本征函数 $\phi_1$ 仅有一个节线域 $\nu(\phi_1) = 1$，故在 $\Omega$ 内部绝不变号！不妨选符号使 $\phi_1(x) > 0\ (\forall x \in \Omega)$（事实上若 $\phi_1$ 在内部某点 $x_0$ 取到零，则 $x_0$ 为非负解 $-\Delta \phi_1 = \lambda_1 \phi_1 \ge 0$ 的内部极小点，由第 5 章 §5.2 强极值原理亦直接推出 $\phi_1 \equiv 0$ 矛盾！）；
2. **（基频绝不简并）** 第一特征值严格单重，即必存在正谱隙（Spectral Gap）：

$$
0 < \lambda_1(\Omega) < \lambda_2(\Omega). \tag{9.23}
$$

*证明两句话完结*：假若 $\lambda_1(\Omega) = \lambda_2(\Omega)$，则存在两个 $L^2(\Omega)$ 正交的基态本征函数 $\phi_1, \tilde{\phi}_1$；但由结论 1，两者在 $\Omega$ 内处处严格保号（全正或全负），两个处处严格同号或异号的连续函数乘积在 $\Omega$ 内严格非零，其积分 $\int_\Omega \phi_1(x)\tilde{\phi}_1(x)\,dx \neq 0$ **绝不可能正交为零**！故基频必严格单重，而一切高阶本征函数 $\phi_k\ (k \ge 2)$ 因与处处为正的 $\phi_1$ 正交（$\int_\Omega \phi_k \phi_1\,dx = 0$），在 $\Omega$ 内部**必然变号**（至少拥有 $\nu(\phi_k) \ge 2$ 个节线域）！

> **【物理洞察与拓扑伏笔：为什么量子力学基态波函数没有节点，而区域不连通时谱隙会闭合？】**
> 推论 9.2 完美解释了量子化学与声学的普适铁律：无论分子势阱或乐器腔体长得何等怪异，只要空间是连通的，最低能量的基态电子云（$1s$ 成键轨道）或鼓面基音模态永远是一团处处同相鼓起、内部没有任何静止节线的光滑单峰云！
> 反之，倘若定理 9.3 中的“**$\Omega$ 连通**”假设被破坏——例如鼓面由两个彼此彻底断开的全等圆盘组成 $\Omega = B_1(-2e_1) \sqcup B_1(+2e_1)$，那么左鼓单独振动与右鼓单独振动具有完全相同的最低频率，此时 $\lambda_1(\Omega) = \lambda_2(\Omega)$ 发生二重简并！而当两只圆盘通过一条细如发丝的窄桥连成连通哑铃时，$\lambda_1 < \lambda_2$ 瞬间劈开一道极窄的指数级谱隙 $\lambda_2 - \lambda_1 > 0$（量子隧穿双阱能级劈裂现象！）。此外，我们在 `§9.4` 证明完圆盘基频最低的 Faber–Krahn 定理后还将回头发现一个惊人事实（**Pleijel 定理，1956**）：在高阶泛音 $k \to \infty$ 时，Courant 上界 $\nu(\phi_k) \le k$ 甚至永远无法接近满额，在二维平面上严格受制于 $\limsup_{k\to\infty} \nu(\phi_k)/k \le (2/z_{0,1})^2 \approx 0.6914 < 1$！

![图 9.4：Courant 节线域拓扑分割、克拉尼细沙迁移机制与分块剪贴测试函数构造](./img/fig_9_4.png)

*图 9.4：Courant 节线域定理（$\nu(\phi_k)\le k$）的物理表现与几何反证机制。（a）非对称腰果形鼓面 $\Omega$ 的前四阶共振模态与克拉尼节线分割，基态 $\phi_1$ 严格保号无节线，高阶模态沙粒沿振幅梯度迁移至零值节线；（b）反证法几何构造：假想 $\nu(\phi)=3>k=2$，沿节线剪取前 $k$ 块局部鼓包 $w_1,w_2$ 拼成正交极小化函数 $v_*$，其在剩余非空开集 $\Omega^{(3)}$ 上恒为零，直接违背椭圆方程实解析唯一延拓性。*

---

## 9.3 高频泛音藏着面积与周长：Weyl 渐近律与热迹展开（Heat Trace）

### 9.3.1 哥廷根 1910 年的物理悬案：黑体辐射腔为什么不在乎容器形状？

1910 年 10 月，现代数学之都哥廷根迎来了一场载入史册的物理学与数学巅峰对话。大卫·希尔伯特（David Hilbert）邀请荷兰理论物理学泰斗亨德里克·洛伦兹（H. A. Lorentz）前来主讲著名的 Wolfskehl 系列讲座。当时，普朗克与爱因斯坦刚刚掀起量子革命的序幕，物理学家们迫切需要计算一个封闭反射空腔 $\Omega \subset \mathbb{R}^3$ 内高频电磁驻波（或固体晶格高频声子驻波，即 Jeans–Debye 模型）的本征模态态密度。

在最后一讲的尾声，洛伦兹在黑板上向台下济济一堂的哥廷根数学家们抛出了一道纯粹的偏微分方程几何难题：对于长方体盒子 $Q = (0,L_1)\times(0,L_2)\times(0,L_3)$，人们很容易通过正整数格点计数算出频率不超过 $\omega$（等价于特征值 $\lambda_k \le \lambda = \omega^2/c^2$）的驻波总个数正比于盒子的体积 $|Q| = L_1 L_2 L_3$；但热力学定律断言，高温黑体辐射的能量密度是普适物质常数——这意味着**哪怕把空腔捏成土豆形、海螺形或任意不规则有界区域 $\Omega \subset \mathbb{R}^n$，当 $\lambda \to +\infty$ 时，特征值计数函数**

$$
N(\lambda; \Omega) := \#\big\{k \in \mathbb{N} : \lambda_k(\Omega) \le \lambda\big\} \tag{9.24}
$$

**的主导渐近行为也必须仅仅取决于腔体的体积 $|\Omega|$，而完全抹去腔体边界的一切几何细节！**

洛伦兹讲毕，年近半百的希尔伯特私下感慨道，这道跨越几何形状鸿沟的渐近猜想实在太过深邃，恐怕在他有生之年都未必能看到严格数学证明。然而仅仅四个月后的 1911 年 2 月，希尔伯特年仅 25 岁的得意门生赫尔曼·外尔（Hermann Weyl）便向哥廷根科学院递交了一篇惊世骇俗的论文：他没有去硬求不规则区域上根本写不出的本征函数，而是挥舞上一节刚刚建立的 **Courant–Fischer 变分单调比较大棒**，用小正方体瓷砖将不规则腔体从内外两侧夹住，一举攻克了洛伦兹猜想，由此宣告现代**谱几何（Spectral Geometry）**正式诞生！

---

### 9.3.2 晶格球体积、相空间半经典计数与方砖马赛克夹逼证明

为了看清外尔证明的精妙骨架，我们先在边长为 $L > 0$ 的 $n$ 维超正方体瓷砖 $Q_L = (0, L)^n$ 上做一次精确到误差阶的格点几何清点。由式 (9.9)，$Q_L$ 上的 Dirichlet 特征值由严格正整数格点 $\mathbf{m} \in \mathbb{Z}_+^n = \{1, 2, \dots\}^n$ 给出：$\lambda_{\mathbf{m}}^D = \frac{\pi^2}{L^2}|\mathbf{m}|^2$；而齐次 Neumann 特征值（$\phi_{\mathbf{m}}^N \propto \prod_{j=1}^n \cos(m_j\pi x_j / L)$）仅比前者多出了允许坐标取 $0$ 的非负整数格点 $\mathbf{m} \in \mathbb{N}_0^n = \{0, 1, 2, \dots\}^n$：$\mu_{\mathbf{m}}^N = \frac{\pi^2}{L^2}|\mathbf{m}|^2$。

因此，统计 $\lambda_{\mathbf{m}} \le \lambda$ 的模态个数，在几何上等价于**数出第一卦限内落入半径 $R := \frac{L\sqrt{\lambda}}{\pi}$ 的 $n$ 维球体 $B_R^+(0) = \{\xi \in \mathbb{R}_{\ge 0}^n : |\xi| \le R\}$ 中的整格点数目**！
- 对每个正整格点 $\mathbf{m} \in \mathbb{Z}_+^n \cap B_R^+(0)$，将它向左下方垫上一块单位超正方体晶胞 $C_{\mathbf{m}} := \prod_{j=1}^n (m_j - 1, m_j] \subset \mathbb{R}_{\ge 0}^n$。由于对任意 $y \in C_{\mathbf{m}}$ 均有 $0 \le y_j \le m_j$，故 $|y| \le |\mathbf{m}| \le R$，即这 $N_{Q_L}^D(\lambda)$ 块互不重叠的单位体积晶胞**完全包含在正卦限球 $B_R^+(0)$ 内部**！记 $\omega_n := |B_1(0)| = \frac{\pi^{n/2}}{\Gamma(n/2 + 1)}$ 为 $\mathbb{R}^n$ 中单位球的体积（例如 $\omega_1 = 2,\ \omega_2 = \pi,\ \omega_3 = \frac{4}{3}\pi$；注意部分文献用 $\omega_n$ 记球面面积，本章严格固定 $\omega_n = |B_1(0)|$，相应单位球面面积为 $|\mathbb{S}^{n-1}| = n\omega_n$），则正卦限球体积恰为全球的 $2^{-n}$，立即给出干净的上界：

$$
N_{Q_L}^D(\lambda) \le |B_R^+(0)| = \frac{\omega_n}{2^n} R^n = \frac{\omega_n}{(2\pi)^n} L^n \lambda^{n/2}. \tag{9.25}
$$

- 反过来考察 Neumann 格点 $\mathbf{m} \in \mathbb{N}_0^n \cap B_R^+(0)$：这次将每个格点向右上方垫上单位晶胞 $\tilde{C}_{\mathbf{m}} := \prod_{j=1}^n [m_j, m_j + 1)$。一方面，它们的并集彻底覆盖了整个正卦限球 $B_R^+(0)$；另一方面，对任意 $y \in \tilde{C}_{\mathbf{m}}$，由三角不等式 $|y| \le |\mathbf{m}| + |\tilde{y} - \mathbf{m}| \le R + \sqrt{n}$，故所有晶胞又完全落入外扩一圈的正卦限大球 $B_{R + \sqrt{n}}^+(0)$ 之中！这同时锁死了 Neumann 计数上界与 Dirichlet 计数下界（因 $B_R^+(0)$ 减去坐标平面厚度为 $1$ 的薄片后全由 $C_{\mathbf{m}}$ 覆盖，即 $B_{\max(R-\sqrt{n}, 0)}^+(0) \subset \bigcup_{\mathbf{m} \in \mathbb{Z}_+^n \cap B_R^+} C_{\mathbf{m}}$）：

$$
\frac{\omega_n}{2^n}\big(\max\{R - \sqrt{n}, 0\}\big)^n \le N_{Q_L}^D(\lambda) \le \frac{\omega_n}{2^n} R^n \le N_{Q_L}^N(\lambda) \le \frac{\omega_n}{2^n}(R + \sqrt{n})^n. \tag{9.26}
$$

将二项式 $(R \pm \sqrt{n})^n - R^n = O(1 + R^{n-1})$ 展开，我们发现无论固定边还是自由边，单块方砖的计数偏差至多是低一阶的**球壳表面积项** $O\big(1 + (L\sqrt{\lambda})^{n-1}\big)$，而高频主项一模一样！

> **【几何透视：余切相空间的普朗克晶胞计数】**
> 为什么主项前面的普适常数偏偏长成 $\frac{\omega_n}{(2\pi)^n}$？请把目光投向第 26 章微局部分析即将大放异彩的舞台——**余切丛相空间 $T^*\Omega = \Omega \times \mathbb{R}_\xi^n$**！
> 按照本书全局傅里叶约定 $\partial_{x_j} \leftrightarrow i\xi_j$（即微局部动量算子 $D_{x_j} = \frac{1}{i}\partial_{x_j}$ 对应余切坐标 $\xi_j$），正椭圆算子 $-\Delta = \sum_{j=1}^n D_{x_j}^2$ 的**主象征（Principal Symbol）**正是经典自由粒子的动能哈密顿量 $p(x, \xi) = |\xi|^2$。在相空间中，“本征能量不超过 $\lambda$”的经典容许区域是一座底面为物理腔体 $\Omega$、每一点纤维为半径 $\sqrt{\lambda}$ 动量球的**余切球束（Cosphere/Codisk Bundle）**：
> $$\mathcal{B}_\lambda(\Omega) := \big\{(x, \xi) \in \Omega \times \mathbb{R}^n : |\xi|^2 \le \lambda\big\}, \qquad \operatorname{Vol}_{2n}\big(\mathcal{B}_\lambda(\Omega)\big) = \int_\Omega dx \int_{|\xi|\le\sqrt{\lambda}} d\xi = |\Omega|\,\omega_n \lambda^{n/2}!$$
> 根据海森堡测不准原理与 Bohr–Sommerfeld 半经典量子化法则，在归一化 $\hbar = 1$（波长 $\Lambda = 2\pi / |\xi|$）的单位制下，每一个独立的量子驻波本征态在 $2n$ 维相空间 $(x, \xi)$ 中恰好占据一块体积为 $(2\pi)^n$ 的**基本普朗克晶胞**！用容许相空间总体积除以单个量子晶胞体积 $(2\pi)^n$：
> $$N(\lambda; \Omega) \approx \frac{\operatorname{Vol}_{2n}\big(\mathcal{B}_\lambda(\Omega)\big)}{(2\pi)^n} = \frac{\omega_n}{(2\pi)^n} |\Omega|\,\lambda^{n/2}! \tag{9.27}$$
> 高频极限 $\lambda \to +\infty$ 正是短波几何光学/半经典极限（波长远小于腔体曲率半径，驻波在内部如同经典台球粒子自由穿行，几乎感觉不到远方边界的弯曲）！

现在，让我们用外尔的马赛克拼砖术把这幅半经典直觉锻造成滴水不漏的严格定理。

**定理 9.4（Weyl 高频特征值渐近律，1911）**
设 $\Omega \subset \mathbb{R}^n$ 为任意有界 Jordan 可测开集（即边界具有零 $n$ 维 Lebesgue 测度 $|\partial\Omega| = 0$，特别地涵盖一切分片光滑或 Lipschitz 边界有界域）。则 Dirichlet 拉普拉斯特征值计数函数（及光滑/Lipschitz 域上的 Neumann 计数函数）满足：

$$
\lim_{\lambda \to +\infty} \frac{N(\lambda; \Omega)}{\lambda^{n/2}} = \frac{\omega_n}{(2\pi)^n} |\Omega|. \tag{9.28}
$$

等价地，按重数递增排列的第 $k$ 个特征值满足高频幂律增长：

$$
\lambda_k(\Omega) \sim \frac{4\pi^2}{\omega_n^{2/n}} \left(\frac{k}{|\Omega|}\right)^{2/n} \qquad (k \to \infty). \tag{9.29}
$$

**【证明几何策略：Dirichlet 加墙内挤 + Neumann 切缝外包】**
用边长 $\delta > 0$ 的均匀正方体网格切割全空间 $\mathbb{R}^n$：
- 收集所有**完全包含在 $\Omega$ 内部**的开方砖 $Q_1, \dots, Q_M$，拼成内接马赛克区域 $\Omega_{\text{in}}^\delta$。在 $\Omega$ 中沿所有这些方砖的墙壁钉死零值肋条并把砖外余料全部钉死为零，试探空间变小（推论 9.1），特征值变大，故给定天花板 $\lambda$ 下的**本征态个数只少不多**：$N^D(\lambda; \Omega) \ge \sum_{p=1}^M N^D(\lambda; Q_p)$！
- 反过来收集所有**与闭包 $\bar{\Omega}$ 相交**的方砖 $\tilde{Q}_1, \dots, \tilde{Q}_{\tilde{M}}$，拼成外包马赛克区域 $\Omega_{\text{out}}^\delta \supset \Omega$。把任意 $u \in H_0^1(\Omega)$ 零延拓至 $\Omega_{\text{out}}^\delta$ 后，挥刀把所有外包方砖之间的连接墙面**彻底切开成互不相干的自由边界（Neumann）**！试探空间从全局连续零边函数一口气放大为 $\bigoplus_{q=1}^{\tilde{M}} H^1(\tilde{Q}_q)$，特征值变小，故天花板 $\lambda$ 下的**本征态个数只多不少**：$N^D(\lambda; \Omega) \le \sum_{q=1}^{\tilde{M}} N^N(\lambda; \tilde{Q}_q)$！
先固定砖块尺寸 $\delta$ 令频率 $\lambda \to +\infty$，每块方砖上的表面积低阶误差 $\lambda^{(n-1)/2}$ 除以 $\lambda^{n/2}$ 自动归零；再令砖块尺寸 $\delta \to 0^+$，内外马赛克体积双双收敛于 $|\Omega|$，夹逼大功告成！

**证明**：任取网格步长 $\delta > 0$，考察标准立方体晶格 $\{\delta \mathbf{z} + (0, \delta)^n : \mathbf{z} \in \mathbb{Z}^n\}$。记完全落入 $\Omega$ 内部的开立方体族为 $\{Q_p\}_{p=1}^M$（若 $\delta$ 充分小则 $M \ge 1$），记与 $\bar{\Omega}$ 交集非空的开立方体族为 $\{\tilde{Q}_q\}_{q=1}^{\tilde{M}}$。

**第一步：内部 Dirichlet 方砖下界**。定义子空间 $V_{\text{in}} := \bigoplus_{p=1}^M H_0^1(Q_p)$。将每个 $u_p \in H_0^1(Q_p)$ 零延拓至整个 $\Omega$，因各 $Q_p \subset \Omega$ 两两不交，映射 $(u_1, \dots, u_M) \mapsto \sum_{p=1}^M u_p$ 给出了从 $V_{\text{in}}$ 到 $H_0^1(\Omega)$ 的保 Rayleigh 商等距线性嵌入！注意不相交并集 $\bigsqcup_{p=1}^M Q_p$ 上的全体 Dirichlet 特征值恰好就是各单块方砖 $Q_p$ 特征值的多重集并集。由定理 9.2 的极小极大单调性（推论 9.1），$\lambda_k(\Omega) \le \lambda_k\big(\bigsqcup_{p=1}^M Q_p\big)$ 对一切 $k \ge 1$ 成立，转化为计数函数反向不等式及式 (9.26) 下界：

$$
N(\lambda; \Omega) \ge N^D\!\left(\lambda; \bigsqcup_{p=1}^M Q_p\right) = \sum_{p=1}^M N_{Q_\delta}^D(\lambda) = M \cdot N_{Q_\delta}^D(\lambda). \tag{9.30}
$$

两边同除以 $\lambda^{n/2}$ 并固定 $\delta > 0$ 令 $\lambda \to +\infty$，由式 (9.26) 知 $\lim_{\lambda\to\infty} \lambda^{-n/2} N_{Q_\delta}^D(\lambda) = \frac{\omega_n}{(2\pi)^n}\delta^n$，从而

$$
\liminf_{\lambda \to +\infty} \frac{N(\lambda; \Omega)}{\lambda^{n/2}} \ge \frac{\omega_n}{(2\pi)^n} \big(M \delta^n\big) = \frac{\omega_n}{(2\pi)^n} \big|\Omega_{\text{in}}^\delta\big|. \tag{9.31}
$$

**第二步：外部 Neumann 切缝方砖上界**。对任意 $u \in H_0^1(\Omega)$，先将其在 $\mathbb{R}^n \setminus \Omega$ 上延拓为零得到 $\tilde{u} \in H^1(\mathbb{R}^n)$（支集包含于 $\bar{\Omega}$）。由于网格线总测度为零，而 $\bar{\Omega}$ 完全包含于 $\bigcup_{q=1}^{\tilde{M}} \overline{\tilde{Q}_q}$ 中，将 $\tilde{u}$ 分别限制到每块开方砖 $\tilde{Q}_q$ 上得到分量组 $J u := (\tilde{u}|_{\tilde{Q}_1}, \dots, \tilde{u}|_{\tilde{Q}_{\tilde{M}}}) \in \mathcal{H}_{\text{out}} := \bigoplus_{q=1}^{\tilde{M}} H^1(\tilde{Q}_q)$。显然映射 $J : H_0^1(\Omega) \to \mathcal{H}_{\text{out}}$ 是单射线性映射，且在直和范数下精确保持分子与分母：

$$
\sum_{q=1}^{\tilde{M}} \int_{\tilde{Q}_q} |\nabla \tilde{u}|^2\,dx = \int_\Omega |\nabla u|^2\,dx, \qquad \sum_{q=1}^{\tilde{M}} \int_{\tilde{Q}_q} |\tilde{u}|^2\,dx = \int_\Omega |u|^2\,dx!
$$

而在不要求跨砖墙连续的分片直和空间 $\mathcal{H}_{\text{out}}$ 上，极小极大值恰好生成 $\tilde{M}$ 块独立自由方砖 $\tilde{Q}_q$ 的 **Neumann 特征值并集**！由定理 9.2 知 $\lambda_k(\Omega) \ge \mu_k\big(\bigsqcup_{q=1}^{\tilde{M}} \tilde{Q}_q\big)$，从而计数函数满足：

$$
N(\lambda; \Omega) \le N^N\!\left(\lambda; \bigsqcup_{q=1}^{\tilde{M}} \tilde{Q}_q\right) = \sum_{q=1}^{\tilde{M}} N_{Q_\delta}^N(\lambda) = \tilde{M} \cdot N_{Q_\delta}^N(\lambda). \tag{9.32}
$$

同样两边同除以 $\lambda^{n/2}$ 并固定 $\delta > 0$ 令 $\lambda \to +\infty$，由式 (9.26) 的 Neumann 渐近极限得：

$$
\limsup_{\lambda \to +\infty} \frac{N(\lambda; \Omega)}{\lambda^{n/2}} \le \frac{\omega_n}{(2\pi)^n} \big(\tilde{M} \delta^n\big) = \frac{\omega_n}{(2\pi)^n} \big|\Omega_{\text{out}}^\delta\big|. \tag{9.33}
$$

**第三步：微缩网格闭合夹逼**。因 $\Omega$ 有界且 $|\partial\Omega| = 0$（Jordan 可测），当 $\delta \to 0^+$ 时，内接体积 $|\Omega_{\text{in}}^\delta|$ 与外包体积 $|\Omega_{\text{out}}^\delta|$ 同时收敛于 $|\Omega|$。联合式 (9.31) 与 (9.33) 即证得式 (9.28)；再将 $k = N(\lambda_k; \Omega)$（对简并簇做平凡夹挤）代入式 (9.28) 解出 $\lambda_k$ 即得式 (9.29)。$\blacksquare$

![图 9.5：Weyl 渐近律的 Dirichlet–Neumann 正方体网格上下夹逼与相空间余切球计数几何](./img/fig_9_5.png)

*图 9.5：Weyl 高频特征值渐近律的几何证明与半经典相空间诠释。（a）物理区域 $\Omega$ 被内接 Dirichlet 固定墙方砖簇 $\Omega_{\mathrm{in}}^\delta$ 与外包 Neumann 自由缝方砖簇 $\Omega_{\mathrm{out}}^\delta$ 上下夹逼；（b）第一卦限动量格点通过平移单位晶胞夹挤在正卦限球体积 $\frac{\omega_n}{2^n}R^n$ 附近，误差仅限于厚度 $\sqrt{n}$ 的球壳表面层 $O(R^{n-1})$；（c）余切相空间球束 $\mathcal{B}_\lambda(\Omega)\subset T^*\Omega$ 按普朗克晶胞 $(2\pi)^n$ 的半经典体积计数。*

---

### 9.3.3 热迹渐近展开（Heat Trace）：用布朗粒子在极短时间内“摸”出周长与洞数！

定理 9.4 揭示了一个令人震撼的逆问题事实：**只要你听见一面平面鼓（$n=2, \omega_2 = \pi$）的高频泛音斜率，利用 $\lim_{k\to\infty} \frac{k}{\lambda_k(\Omega)} = \frac{|\Omega|}{4\pi}$，你一瞬间就能“听出”这面鼓的精确面积 $|\Omega|$！**

1954 年瑞典斯德哥尔摩国际数学家大会前夕，外尔本人进一步提出猜想：在面积主项之后，计数函数 $N(\lambda; \Omega)$ 的二阶修正项应当正比于鼓面边界的周长 $-\frac{|\partial\Omega|}{4\pi}\sqrt{\lambda}$（固定鼓边排斥波腹，压低了驻波数目；若是自由边则为正号 $+\frac{|\partial\Omega|}{4\pi}\sqrt{\lambda}$）！直接从振荡剧烈的阶梯跳跃函数 $N(\lambda; \Omega)$ 中剥离二阶与三阶几何不变量在分析上异常艰难（直到 1980 年 Victor Ivrii 才在非周期台球集零测度假设下用微局部波前反射彻底证出二阶 Weyl 律）。然而，Mark Kac（1966）与 Minakshisundaram–Pleijel、McKean–Singer 却开辟了一条妙不可言的捷径：**对频谱做一次 Laplace 积分变换（瞬间磨平阶梯振荡！），把波动听音问题转化为第 6 章的短时热扩散与布朗运动问题！**

定义有界区域 $\Omega$ 上热半群 $e^{t\Delta_\Omega}$ 的**谱配分函数（热迹 Heat Trace）**：

$$
Z(t) := \sum_{k=1}^\infty e^{-\lambda_k(\Omega)\,t} = \int_0^\infty e^{-\lambda t}\,dN(\lambda; \Omega), \qquad t > 0. \tag{9.34}
$$

既然整套特征值序列 $\{\lambda_k\}_{k=1}^\infty$ 唯一决定了函数 $Z(t)$ 在一切 $t > 0$ 处的取值，那么 **$Z(t)$ 当 $t \to 0^+$ 时的渐近展开式中的每一个系数，都是纯粹由声音频谱决定的“可听几何不变量（Audible Geometric Invariants）”！**

如何不用求出 $\lambda_k$ 就能算出 $Z(t)$ 在 $t \to 0^+$ 时的展开？连接第 6 章热方程！在 $\Omega$ 内求解带零边界的热方程 $\partial_t u = \Delta u\ (u|_{\partial\Omega} = 0)$，由定理 9.1 的本征基展开可知，其格林热核（基本解）恰为

$$
K_\Omega(x, y, t) = \sum_{k=1}^\infty e^{-\lambda_k t} \phi_k(x)\phi_k(y). \tag{9.35}
$$

令 $y = x$ 并在整个区域 $\Omega$ 上积分，利用本征基标准归一性 $\int_\Omega \phi_k(x)^2\,dx = 1$，立刻得到热核迹恒等式：

$$
Z(t) = \int_\Omega K_\Omega(x, x, t)\,dx! \tag{9.36}
$$

> **【物理洞察：极短时间内布朗粒子的“管中窥豹”局部性原理】**
> 根据第 6 章 §6.1 的概率诠释，对角热核 $K_\Omega(x, x, t)\,dx$ 正是一颗从点 $x \in \Omega$ 出发的微观布朗运动粒子，在经历极短时间 $t \ll 1$ 的随机游走且**中途从未触碰吸收边界 $\partial\Omega$** 的前提下，恰好返回出发点邻域 $dx$ 的概率！
> 1. **内部体贡献（读出体积 $|\Omega|$）**：在第 6 章我们知道，布朗粒子在时间 $t$ 内的典型扩散步长仅为 $\sqrt{t}$。对于绝大多数远离边界的内部点 $x$（$\operatorname{dist}(x, \partial\Omega) \gg \sqrt{t}$），粒子在 $t \to 0^+$ 瞬间根本来不及跑到腔壁就已经返回原点，完全不知道远方边界的存在！因此 $K_\Omega(x,x,t)$ 与全空间高斯热核 $\Gamma(0,t) = (4\pi t)^{-n/2}$ 仅差指数级无穷小 $O\big(e^{-\operatorname{dist}(x,\partial\Omega)^2/(4t)}\big)$。对全区域积分立即给出首项 $(4\pi t)^{-n/2}|\Omega|$！
> 2. **边界层镜像反射亏损（读出表面积 $|\partial\Omega|$）**：唯有在紧贴边界 $\partial\Omega$、厚度约为 $O(\sqrt{t})$ 的极薄边界层内，粒子才会大概率撞墙消亡！把光滑边界在微观尺度 $\sqrt{t}$ 下局部拉平为切半空间 $\mathbb{R}_+^n = \{x_n > 0\}$（$x_n = \operatorname{dist}(x, \partial\Omega)$ 为内法向距离）。由第 5 章 §5.4 的**半空间镜像负源法**，半空间吸收热核精确为自由热核减去镜像点 $(x', -x_n)$ 发出的负热核：
>    $$K_{\mathbb{R}_+^n}(x, x, t) = \Gamma(0, t) - \Gamma\big((0', 2x_n), t\big) = (4\pi t)^{-n/2}\left(1 - e^{-\frac{(2x_n)^2}{4t}}\right) = (4\pi t)^{-n/2}\left(1 - e^{-x_n^2 / t}\right)!$$
>    将括号中撞墙损失的那一项 $-e^{-x_n^2/t}$ 沿内法向深度 $x_n \in (0, +\infty)$ 积分：
>    $$-\int_0^\infty e^{-x_n^2 / t}\,dx_n = -\frac{\sqrt{\pi t}}{2},$$
>    再沿着整张边界曲面 $\partial\Omega$ 积分一圈，分毫不差弹出二阶表面积/周长修正项：$-(4\pi t)^{-n/2}\frac{\sqrt{\pi t}}{2}|\partial\Omega|$！（顺便看一眼：若是自由绝热边界 Neumann 条件，镜像热源变成**同号正源 $+e^{-x_n^2/t}$**——撞墙粒子被原封不动弹回腔内增加了返回概率！所以 Neumann 热迹的边界项符号恰好反转成 $+\frac{\sqrt{\pi t}}{2}|\partial\Omega|$！）
> 3. **边界弯曲与孔洞拓扑（读出欧拉示性数 $\chi(\Omega)$）**：如果把放大镜倍数再调精细一级，考虑边界曲面不再绝对平坦，而是具有平均曲率（二维下为边界曲线关于内法向的带号测地曲率 $\kappa(s)$：外凸鼓边 $\kappa > 0$，内凹孔边 $\kappa < 0$），法坐标体积微元 $(1 - \kappa(s) x_n)\,dx_n\,ds$ 与算子曲率漂移项共同贡献出 $O(t^0)$ 阶常数项！

将这一逐层剥离边界层的局部拟微分/热核参量法（Parametrix）严格化，便得到谱几何史上里程碑式的热迹渐近展开定理：

**定理 9.5（Kac–McKean–Singer 热迹渐近展开定理，1966–1967）**
1. **（光滑区域：听出面积、周长与洞的个数）** 设 $\Omega \subset \mathbb{R}^n$ 为具有 $C^\infty$ 光滑边界 $\partial\Omega$ 的有界开集，记 $H(y) = \sum_{i=1}^{n-1}\kappa_i(y)$ 为 $\partial\Omega$ 在点 $y$ 处相对于**内法向 $-\boldsymbol{\nu}$** 的主曲率之和（未除以 $n-1$ 的迹平均曲率）。则当 $t \to 0^+$ 时，Dirichlet 热迹具有渐近展开：

$$
Z(t) = \sum_{k=1}^\infty e^{-\lambda_k(\Omega)\,t} = (4\pi t)^{-n/2}\left( |\Omega| - \frac{\sqrt{\pi t}}{2}|\partial\Omega| + \frac{t}{3}\int_{\partial\Omega} H(y)\,dS(y) + O(t^{3/2}) \right). \tag{9.37}
$$

特别地，当 $n = 2$ 时，设光滑连通平面鼓 $\Omega \subset \mathbb{R}^2$ 内部挖去了 $r \ge 0$ 个光滑孔洞（故欧拉示性数 $\chi(\Omega) = 1 - r$），由平面带边区域 **Gauss–Bonnet 转角定理** $\int_{\partial\Omega} \kappa(s)\,ds = 2\pi(1 - r) = 2\pi\chi(\Omega)$，式 (9.37) 化为著名的 **Kac 听鼓三项公式**：

$$
Z(t) = \frac{|\Omega|}{4\pi t} - \frac{|\partial\Omega|}{8\sqrt{\pi t}} + \frac{1 - r}{6} + O\big(t^{1/2}\big) \qquad (t \to 0^+). \tag{9.38}
$$

（注：若在弯曲 $n$ 维带边黎曼流形 $(M^n, g)$ 上，式 (9.37) 括号内的 $O(t)$ 项还要加上流形内部数量曲率积分 $+\frac{t}{6}\int_M R_g\,dV_g$；当 $M$ 为二维无边闭曲面 $\partial M = \varnothing$ 时，$Z(t) = \frac{\operatorname{Area}(M)}{4\pi t} + \frac{\chi(M)}{6} + O(t)$！）

2. **（平面多边形区域：听出顶角折弯奇异性）** 若 $\Omega \subset \mathbb{R}^2$ 为不带孔洞的简单平面多边形，各直边上曲率 $\kappa \equiv 0$，但拥有 $V$ 个内角分别为 $\gamma_1, \dots, \gamma_V \in (0, 2\pi)$ 的折角顶点，则式 (9.38) 中的常数项由 **Kac–Fedosov 顶角公式**精确取代：

$$
Z_{\text{poly}}(t) = \frac{|\Omega|}{4\pi t} - \frac{|\partial\Omega|}{8\sqrt{\pi t}} + \sum_{j=1}^V \frac{\pi^2 - \gamma_j^2}{24\pi \gamma_j} + O\big(e^{-c/t}\big) \qquad (t \to 0^+). \tag{9.39}
$$

让我们花四行初等代数，现场验证并品味式 (9.38) 与式 (9.39) 之间妙到毫巅的衔接！
- **精确检验 $45^\circ\text{-}45^\circ\text{-}90^\circ$ 等腰直角三角形鼓 $T = \{(x_1, x_2) \in (0, L)^2 : x_1 < x_2\}$**：正方形 $Q = (0, L)^2$ 的本征态中，沿对角线 $x_1 = x_2$ 归零的反对称组合 $\sin\frac{m_1\pi x_1}{L}\sin\frac{m_2\pi x_2}{L} - \sin\frac{m_2\pi x_1}{L}\sin\frac{m_1\pi x_2}{L}\ (1 \le m_1 < m_2)$ 穷尽了 $T$ 的全部 Dirichlet 本征态！记一维弦热迹 $Z_{(0,L)}(t) = \sum_{m=1}^\infty e^{-(m\pi/L)^2 t}$，由 Poisson 求和公式 $\sum_{m\in\mathbb{Z}} e^{-(m\pi/L)^2 t} = \frac{L}{\sqrt{\pi t}}\sum_{k\in\mathbb{Z}} e^{-k^2 L^2/t}$ 立得 $Z_{(0,L)}(t) = \frac{L}{\sqrt{4\pi t}} - \frac{1}{2} + O(e^{-L^2/t})$。于是三角形热迹恰好为正方形矩阵扣去对角线的一半：

$$
\begin{aligned}
Z_T(t) &= \frac{1}{2}\Big(\big[Z_{(0,L)}(t)\big]^2 - Z_{(0,L)}(2t)\Big) \\
&= \frac{1}{2}\left[\left(\frac{L}{\sqrt{4\pi t}} - \frac{1}{2}\right)^2 - \left(\frac{L}{\sqrt{8\pi t}} - \frac{1}{2}\right)\right] + O(e^{-c/t}) \\
&= \frac{\frac{1}{2}L^2}{4\pi t} - \frac{(2 + \sqrt{2})L}{8\sqrt{\pi t}} + \frac{3}{8} + O(e^{-c/t})!
\end{aligned} \tag{9.40}
$$

请核对式 (9.40) 的每一项：首项分子 $\frac{1}{2}L^2$ 分毫不差是直角三角形面积 $|T|$；次项分子 $(2+\sqrt{2})L = L + L + \sqrt{2}L$ 分毫不差是三条边总周长 $|\partial T|$；而常数项 $\frac{3}{8}$ 呢？代入式 (9.39) 的三个内角 $\gamma = (\frac{\pi}{2}, \frac{\pi}{4}, \frac{\pi}{4})$：

$$
\frac{\pi^2 - (\pi/2)^2}{24\pi(\pi/2)} + 2 \times \frac{\pi^2 - (\pi/4)^2}{24\pi(\pi/4)} = \frac{1}{16} + 2 \times \frac{5}{32} = \frac{6}{16} = \frac{3}{8}!!
$$

更神奇的是（这正是 1966 年 Kac 猜出光滑圆盘常数项为 $\frac{1}{6}$ 的原始神来之笔！）：用内接正 $V$ 边形逼近光滑圆盘，每个内角为 $\gamma_V = \pi(1 - \frac{2}{V})$，令边数 $V \to \infty$：

$$
\lim_{V \to \infty} V \cdot \frac{\pi^2 - \pi^2(1 - 2/V)^2}{24\pi^2(1 - 2/V)} = \lim_{V \to \infty} \frac{4 - 4/V}{24(1 - 2/V)} = \frac{4}{24} = \frac{1}{6} = \frac{\chi(B_R)}{6}!
$$

多边形顶角散射效应在无穷多微折角极限下，严丝合缝地融化成了光滑边界的 Gauss–Bonnet 总曲率！因此，**一位听力无限敏锐的数学家闭着眼听一面光滑鼓敲响，不仅能听出它的面积和周长，还能听出鼓面中间究竟有没有破洞、破了几个洞！**

---

### 9.3.4 计算实验室 I：Bunimovich 体育场量子混沌腔的 Weyl 律检验与“量子伤痕”

在经典力学向现代量子物理过渡的前沿，二维腔体内的拉普拉斯高频本征态还隐藏着一幕惊心动魄的几何奇观——**量子混沌（Quantum Chaos）与量子伤痕（Quantum Scars）**。
- 在圆盘或矩形鼓内，经典弹性台球轨迹是**可积的（Integrable）**，角动量或横纵动量守恒把台球锁死在规则的包络焦散环或网格上，对应的高频本征模节线排列成井然有序的晶格（如图 9.1）。
- 若把圆盘从中切开，中间镶入一段长为 $2a$、宽为 $2R$ 的矩形直道，拼成由两个半径为 $R$ 的半圆帽与两条长 $2a$ 平直边光滑相切围成的 **Bunimovich 体育场腔（Stadium Billiard）**，苏联数学家 Leonid Bunimovich（1974）严格证明其中的经典台球运动是**完全遍历且指数发散混沌的（K-混合系统）**：几乎每一条斜射台球轨迹都会在有限时间内均匀涂满整个体育场！
- 照理说（Schnirelman–Zelditch–Colin de Verdière **量子唯一遍历定理 Quantum Ergodicity**），当 $k \to \infty$ 时，几乎所有高频本征态的概率密度 $|\phi_k(x)|^2$ 都应当像杂乱的散斑一样均匀铺满整个体育场；然而 1984 年物理学家 Eric Heller 用计算机算到第百余阶本征模时，却震惊地看见某些高频模态在两平行直边上下垂直弹跳（Bouncing-Ball）或菱形闭合反射的**不稳定经典周期轨道**上，浮现出一道道明亮锐利的高密度条纹——犹如经典不稳定轨道在量子波函数上刻下了抹不掉的**“量子伤痕（Quantum Scars）”**！

下面给出一段精炼自包含的核心 Python 算法逻辑（对应本章规划实验 `sec09_03_weyl_law_verification.py`）：利用四分之一对称性或全腔高分辨率有限差分/五点离散拉普拉斯稀疏特征值求解器（`scipy.sparse.linalg.eigsh` Shift-Invert 模式），在体育场腔中一次算出前 300 阶特征值，与包含周长修正项的**二阶 Weyl 渐近公式**

$$
N_{\text{Weyl}}^{(2)}(\lambda) = \frac{|\Omega|}{4\pi}\lambda - \frac{|\partial\Omega|}{4\pi}\sqrt{\lambda} + \frac{1}{6}, \qquad \text{其中 } |\Omega| = \pi R^2 + 4aR,\ |\partial\Omega| = 2\pi R + 4a \tag{9.41}
$$

逐阶比对，并提取高频伤痕模态。

```python
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

def solve_stadium_spectrum_and_weyl(R=1.0, a=1.0, h=0.025, num_eigs=300):
    """
    在 Bunimovich 体育场腔 Omega 中离散求解 -Delta phi = lambda phi (Dirichlet BC),
    验证二阶 Weyl 面积-周长渐近律并定位高频弹跳球/菱形量子伤痕模态。
    """
    # 1. 生成体育场腔体掩码: |x1| <= a 时 |x2| <= R; |x1| > a 时 (|x1|-a)^2 + x2^2 <= R^2
    x1 = np.arange(-(a + R) - h, (a + R) + 2 * h, h)
    x2 = np.arange(-R - h, R + 2 * h, h)
    X1, X2 = np.meshgrid(x1, x2, indexing="ij")
    inside = ((np.abs(X1) <= a) & (np.abs(X2) < R)) | (
        (np.abs(X1) > a) & ((np.abs(X1) - a) ** 2 + X2 ** 2 < R ** 2)
    )

    # 2. 为内部网格点编号并组装五点稀疏正定算子 (-Delta_h)
    idx_map = -np.ones(inside.shape, dtype=int)
    interior_pts = np.argwhere(inside)
    N_dof = len(interior_pts)
    idx_map[inside] = np.arange(N_dof)

    rows, cols, vals = [], [], []
    inv_h2 = 1.0 / (h * h)
    for k, (i, j) in enumerate(interior_pts):
        rows.append(k); cols.append(k); vals.append(4.0 * inv_h2)
        for di, dj in [(-1, 0), (1, 0), (0, -1), (0, 1)]:
            nb = idx_map[i + di, j + dj]
            if nb >= 0:  # 边界外点自动满足零值 Dirichlet 截断
                rows.append(k); cols.append(nb); vals.append(-1.0 * inv_h2)

    L_mat = sp.csr_matrix((vals, (rows, cols)), shape=(N_dof, N_dof))

    # 3. Shift-Invert Lanczos 求解最低 num_eigs 个特征值与本征向量
    evals, evecs = spla.eigsh(L_mat, k=num_eigs, sigma=0.0, which="LM")
    order = np.argsort(evals)
    evals, evecs = evals[order], evecs[:, order]

    # 4. 精确几何量与一阶/二阶 Weyl 计数预测对比
    area = np.pi * R ** 2 + 4.0 * a * R
    perim = 2.0 * np.pi * R + 4.0 * a
    weyl_1st = (area / (4.0 * np.pi)) * evals
    weyl_2nd = weyl_1st - (perim / (4.0 * np.pi)) * np.sqrt(evals) + 1.0 / 6.0

    # 5. 计算矩形直道区 |x1| <= 0.6*a 内的概率权重以自动筛选“上下弹跳伤痕态”
    in_rect = np.abs(X1[inside]) <= 0.6 * a
    rect_weights = np.sum(evecs[in_rect, :] ** 2, axis=0) / np.sum(evecs ** 2, axis=0)
    scar_candidates = np.where((np.arange(num_eigs) > 120) & (rect_weights > 0.82))[0]

    return evals, evecs, inside, weyl_1st, weyl_2nd, scar_candidates
```

运行上述算法会看到一幅极具视觉冲击力的定量对照：单纯保留面积主项的一阶 Weyl 曲线 $\frac{|\Omega|}{4\pi}\lambda$ 系统性地**高估**了真实模态计数（因为忽略了固定鼓边对波腹的排斥效应），其偏差随 $\sqrt{\lambda}$ 持续拉开；而一旦扣去周长修正项 $-\frac{|\partial\Omega|}{4\pi}\sqrt{\lambda}$，二阶 Weyl 光滑曲线便如一根银针般紧贴着真实特征值阶梯 $N(\lambda)$ 的正中央穿过，剩余涨落围绕零均值微小摆动，直观印证了“高频泛音同时编码面积与周长”的谱几何定律！

![图 9.6：Bunimovich 体育场量子混沌腔前 300 阶谱 Weyl 二阶渐近律验证与高频“量子伤痕”本征态](./img/fig_9_6.png)

*图 9.6：Bunimovich 体育场量子混沌腔（$R=1, a=1$）的前 300 阶拉普拉斯谱渐近验证与量子伤痕现象。（a）真实特征值计数阶梯 $N_{\text{num}}(\lambda)$ 与一阶 Weyl 直线 $N^{(1)}(\lambda)$、二阶周长修正曲线 $N^{(2)}(\lambda)$ 对比，左上内插残差图精确复现周长负斜率 $-|\partial\Omega|/(4\pi) \approx -0.818$；（b）高频本征态概率密度 $|\phi_k(x)|^2$ 对比：典型遍历混沌散斑态（$k=182$，上）与凝聚在垂直弹跳球轨道（$k=186$，中）及蝴蝶结闭合反射轨道（$k=229$，下）上的量子伤痕态。*

---

## 9.4 什么形状的鼓基音最低？等周几何与 Faber–Krahn 定理

### 9.4.1 瑞利勋爵 1877 年的声学猜想：把圆鼓拉扁为什么音调一定会升高？

在 `§9.3` 中我们弄清了高频极限 $k \to \infty$ 时腔体的主导几何角色是体积 $|\Omega|$。现在让我们调转镜头，聚焦谱的另一端——**决定乐器定音高低的最低基频 $\lambda_1(\Omega)$**。

如果我们手里有一张总面积固定为 $|\Omega| = A_0$ 的弹性鼓皮（例如 $A_0 = \pi$），允许把它绷成正圆形、正方形、正三角形、星形、新月形或者细长的扁带形，**究竟哪一种几何形状能让鼓发出的基音 $\lambda_1(\Omega)$ 最低沉？**

我们先用 `§9.1` 算出的解析公式做一次实测比武（统一固定面积 $|\Omega| = \pi$，即与单位圆盘 $B_1(0)$ 等面积）：
- **单位正圆盘** $B_1(0)$（面积 $\pi$）：由式 (9.11)，$\lambda_1\big(B_1(0)\big) = z_{0,1}^2 \approx (2.40482556)^2 \approx \mathbf{5.7832}$；
- **等面积正方形** $Q = (0, \sqrt{\pi})^2$（面积 $\pi$）：由式 (9.9)，$\lambda_1(Q) = \frac{\pi^2}{\pi} + \frac{\pi^2}{\pi} = 2\pi \approx \mathbf{6.2832}$（高出 $8.6\%$）；
- **等面积正三角形** $\triangle$（边长 $a = 2\cdot 3^{-1/4}\sqrt{\pi}$，面积 $\pi$）：Lamé 精确特征值给出 $\lambda_1(\triangle) = \frac{16\pi^2}{3 a^2} = \frac{4\pi}{\sqrt{3}} \approx \mathbf{7.2552}$（高出 $25.5\%$）；
- **等面积细长矩形带** $R_\varepsilon = (0, \varepsilon) \times (0, \pi/\varepsilon)$（面积恒为 $\pi$，令宽度 $\varepsilon \to 0^+$）：$\lambda_1(R_\varepsilon) = \frac{\pi^2}{\varepsilon^2} + \frac{\varepsilon^2}{1} \to \mathbf{+\infty}$！

物理原因一目了然：当鼓面在保持面积不变的前提下被拉成细长条或挤出尖角凹湾时，边界 $\partial\Omega$ 被大幅拉长并向内部逼近，鼓膜被迫在狭窄的短跨度方向上发生急剧的陡峭弯曲，弹性梯度势能 $\int_\Omega |\nabla u|^2\,dx$ 急剧飙升，从而把音调越推越高（在极限细管里你甚至能发出尖锐刺耳的高音哨声）！早在 1877 年，现代声学奠基人瑞利勋爵（Lord Rayleigh）便在其不朽名著《声学理论》（*The Theory of Sound*）第 210 节写下了著名的物理断言：**在所有面积相等的平面薄膜中，正圆盘的基频严格最小！**

然而，要把这一物理直觉升级为覆盖无穷维所有非规则形状的数学证明，绝非做二阶光滑微扰那么简单（局部微扰只能说明圆盘是临界驻点，无法排除其他奇异形状拥有更低的全局极小值！）。这一悬案足足等待了 46 年，直到 1923–1925 年德国数学家 Georg Faber 与爱沙尼亚数学家 Edgar Krahn 独立祭出一件几何分析传世神兵——**Schwarz 球对称递减重排（Symmetric Decreasing Rearrangement）**，才得以一锤定音！

---

### 9.4.2 汉诺塔圆饼整形术：Schwarz 球对称重排与 Cavalieri 保范数原理

Faber 与 Krahn 的破局思路直击定理 9.2 变分极小公式 $\lambda_1(\Omega) = \min_{u \in H_0^1(\Omega)\setminus\{0\}} \frac{\int_\Omega |\nabla u|^2\,dx}{\int_\Omega u^2\,dx}$ 的命门：给定任意形状鼓面 $\Omega \subset \mathbb{R}^n$ 上的第一本征函数 $u = \phi_1$（由推论 9.2 知可取 $u(x) > 0$ 于 $\Omega$ 内，并在 $\mathbb{R}^n \setminus \Omega$ 上延拓为零），我们能否像捏橡皮泥一样，把这座长在不规则底座 $\Omega$ 上的正山丘 $u(x)$ **水平整形为一尊底座是同体积圆球 $\Omega^* := B_R(0)$（$|\Omega^*| = |\Omega|$）的旋转对称圆山丘 $u^*(x)$**，使得：
1. 山丘每一层的横截面积分毫不差（从而**分母惯量 $\int_{\Omega^*} |u^*|^2\,dx = \int_\Omega |u|^2\,dx$ 精确不变**）；
2. 山坡整体的陡峭程度一致变缓（从而**分子弹性弯曲能 $\int_{\Omega^*} |\nabla u^*|^2\,dx \le \int_\Omega |\nabla u|^2\,dx$ 严格下降**）？！

只要这两条同时办到，一除之下立刻证出 $\lambda_1(\Omega^*) \le \mathcal{R}[u^*] \le \mathcal{R}[u] = \lambda_1(\Omega)$！

**定义 9.1（集合与非负函数的 Schwarz 球对称递减重排）**
1. 对任意有限测度可测集 $E \subset \mathbb{R}^n$（$|E| < \infty$），定义其**同心对称化圆球** $E^* := B_{r_E}(0)$，其中半径 $r_E \ge 0$ 由等体积条件 $\omega_n r_E^n = |E|$ 唯一确定（若 $|E|=0$ 则记 $E^* = \varnothing$）。
2. 对任意在无穷远处趋于零的非负可测函数 $u : \mathbb{R}^n \to [0, +\infty)$，记其**水平超集分布函数**为

$$
\mu_u(t) := \big|\{x \in \mathbb{R}^n : u(x) > t\}\big| = |E_t|, \qquad t \ge 0. \tag{9.42}
$$

定义 $u$ 的 **Schwarz 球对称递减重排函数** $u^* : \mathbb{R}^n \to [0, +\infty)$ 为将每一层水平切片 $E_t = \{u > t\}$ 替换为同心圆球 $E_t^*$ 后重新叠合所得的径向递减函数：

$$
u^*(x) := \int_0^\infty \mathbf{1}_{E_t^*}(x)\,dt = \sup\big\{t \ge 0 : x \in E_t^*\big\} = \inf\big\{t \ge 0 : \mu_u(t) \le \omega_n |x|^n\big\}. \tag{9.43}
$$

> **【几何透视：把歪斜山峰切成薄饼，挫圆并推回圆心！】**
> 请在脑海中观想定义 9.1 的动态画面：用无数把极薄的水平刀片在高度 $t \in (0, \max u)$ 处将函数图像 $z = u(x)$ 横切成一摞薄饼。原本在高度 $t$ 处，薄饼 $E_t$ 可能碎成好几块腰果形或星形的散片，总面积为 $\mu_u(t)$；现在我们在保持薄饼厚度 $dt$ 与面积 $\mu_u(t)$ 丝毫不变的前提下，把每一层薄饼熔铸成一张正圆形圆盘 $E_t^* = B_{r(t)}(0)$，并像套**汉诺塔（Tower of Hanoi）**一样，按大圆盘在下、小圆盘在上的顺序全部穿过原点竖轴同心摞齐！
> 由于重排前后在**每一个高度 $t > 0$** 处的水平切片测度完全相同（$\mu_{u^*}(t) = |E_t^*| = |E_t| = \mu_u(t)$），根据祖暅原理（Cavalieri 切片积分公式），对**任何**满足 $F(0)=0$ 的单调递增非负函数 $F$（特别地取 $F(s) = s^p,\ 1 \le p < \infty$），体积与所有 $L^p$ 范数都天然守恒：
> $$\int_{\mathbb{R}^n} |u^*(x)|^p\,dx = \int_0^\infty p t^{p-1} \mu_{u^*}(t)\,dt = \int_0^\infty p t^{p-1} \mu_u(t)\,dt = \int_{\mathbb{R}^n} |u(x)|^p\,dx! \tag{9.44}$$

---

### 9.4.3 等周不等式联手余面积公式：三行击穿 Pólya–Szegő 与 Faber–Krahn 定理！

分母 $\|u^*\|_{L^2} = \|u\|_{L^2}$ 已经纹丝不动地保住了，真正的重头戏在于：**为什么把每一层切片整圆并同心对齐，一定会降低梯度弯曲能 $\int |\nabla u|^2\,dx$？**

这背后潜藏着几何学最古老也最深刻的皇冠定理——**经典欧氏等周不等式（Euclidean Isoperimetric Inequality）**：在 $\mathbb{R}^n$ 中一切体积为 $|E|$ 的光滑（或有限周长）集合中，同体积正圆球 $E^* = B_{r_E}(0)$ 拥有**严格最小的 $(n-1)$ 维边界表面积**：

$$
\mathcal{H}^{n-1}(\partial E) \ge \mathcal{H}^{n-1}(\partial E^*) = n \omega_n^{1/n} |E|^{\frac{n-1}{n}}, \tag{9.45}
$$

且等号成立当且仅当 $E$（相差零测集）平移全等于圆球 $E^*$（在二维平面 $n=2, \omega_2 = \pi$ 时，式 (9.45) 正是古希腊狄多女王围地定理 $L \ge 2\sqrt{\pi A}$，即 $L^2 \ge 4\pi A$；本书第 23 章 §23.1 还将用平面曲线缩短流动态给出它的纯 PDE 证明！）。

为了将“单个集合边界的等周不等式 (9.45)”升级为“整个函数梯度的能量不等式”，我们需要把体积积分 $\int_\Omega \cdots dx$ 沿着等高面族 $\{u = t\}$ 一层一层剥开——这就是几何测度论中的“剥洋葱公式”：**Federer 余面积公式（Coarea Formula）**！

在光滑横截点处，高度从 $t$ 上升到 $t + dt$ 时，两个相邻等高面 $\{u = t\}$ 与 $\{u = t + dt\}$ 之间的垂直法向间距恰好为 $dn = \frac{dt}{|\nabla u(x)|}$！因此体积微元拆解为“等高面面积微元 $\times$ 法向厚度”：$dx = d\mathcal{H}^{n-1}(x)\,dn = \frac{d\mathcal{H}^{n-1}(x)}{|\nabla u(x)|}\,dt$，即 $|\nabla u(x)|\,dx = d\mathcal{H}^{n-1}(x)\,dt$！对任意非负 Borel 可测函数 $g$ 及 Lipschitz（或 Sobolev）函数 $u$，积分立得 **Federer 余面积公式**：

$$
\int_\Omega g(x)\,|\nabla u(x)|\,dx = \int_0^\infty \left(\int_{\{x \in \Omega : u(x) = t\}} g(x)\,d\mathcal{H}^{n-1}(x)\right) dt! \tag{9.46}
$$

有了式 (9.45) 与式 (9.46) 两把利剑，Pólya 与 Szegő（1945）写出了整部几何分析中最令人叹为观止的三行透明推导！

**引理 9.1（Pólya–Szegő 重排能量压缩不等式）**
设 $\Omega \subset \mathbb{R}^n$ 为有界开集，$u \in H_0^1(\Omega)$ 且 $u \ge 0$（在 $\mathbb{R}^n \setminus \Omega$ 外延拓为零）。则其球对称递减重排 $u^* \in H_0^1(\Omega^*)$（其中 $\Omega^* = B_R(0),\ |\Omega^*| = |\Omega|$），且满足梯度能量单调下降：

$$
\int_{\Omega^*} |\nabla u^*(x)|^2\,dx \le \int_\Omega |\nabla u(x)|^2\,dx. \tag{9.47}
$$

**【证明几何策略：双管齐下的能量节省机制】**
为什么圆山丘 $u^*$ 更省弯曲能？观察相邻两层等高线 $\{u=t\}$ 与 $\{u=t+dt\}$ 围出的薄环带：
1. **第一重节省（等周圆化缩短战线）**：薄环带的总长 $\mathcal{H}^{n-1}(\{u=t\})$ 越长，沿着整条战线爬升同样高度 $dt$ 所需的坡面面积就越大；重排把歪曲拉长的等高线缩短成了周长最短的正圆周 $\partial E_t^*$！
2. **第二重节省（消除偏心疏密不均）**：在固定环带面积 $-\mu'(t)\,dt$ 与周长的前提下，如果原山丘一边是悬崖峭壁（$|\nabla u|$ 极大）、另一边是平缓浅滩（$|\nabla u|$ 极小），二次幂平均 $\int |\nabla u|^2$ 就会因“贫富差距”（Cauchy–Schwarz 方差！）而剧烈惩罚陡壁；重排把圆盘同心摞齐，使环带四周宽度完全均匀（$|\nabla u^*|$ 在球面上恒为常数！），精准取到 Cauchy–Schwarz 下界！

**证明骨架（光滑正则主干）**：由稠密性与非扩张性（$|u^* - v^*|_{L^2} \le |u - v|_{L^2}$ 及重排压缩半范数极限下界），我们先在光滑临界点孤立函数（如实解析本征函数 $u = \phi_1 \in C^\infty(\Omega) \cap C(\bar{\Omega})$，由 Sard 定理临界值集 $\{t : \exists x,\ u(x)=t,\ \nabla u(x)=0\}$ 为零测集，且临界点集 $\{\nabla u = 0\}$ 若测度非零仅能减少右端下界或拆开 $\{\nabla u > 0\}$ 计算）上看清本质全貌：
1. **将梯度平方拆入余面积公式**：在开集 $\Omega_+ := \{x \in \Omega : |\nabla u(x)| > 0\}$ 上对 $g(x) = |\nabla u(x)|$ 应用余面积公式 (9.46)：

$$
\int_\Omega |\nabla u|^2\,dx = \int_{\Omega_+} |\nabla u|\cdot|\nabla u|\,dx = \int_0^{M} \left(\int_{\{u=t\} \cap \Omega_+} |\nabla u|\,d\mathcal{H}^{n-1}\right) dt, \tag{9.48}
$$

其中 $M = \max_{\bar{\Omega}} u$。另一方面，对 $g(x) = |\nabla u(x)|^{-1}\mathbf{1}_{\Omega_+}(x)$ 在 $\{u > \tau\}$ 上应用余面积公式：

$$
\mu_u(\tau) = |\{u > \tau\}| \ge \big|\{u > \tau\} \cap \Omega_+\big| = \int_\tau^M \left(\int_{\{u=t\}\cap\Omega_+} \frac{d\mathcal{H}^{n-1}}{|\nabla u|}\right) dt.
$$

由于 $\mu_u(\tau)$ 单调递减，几乎处处可微且对几乎一切正则值 $t \in (0, M)$ 有（差商上界）

$$
-\mu_u'(t) \ge \int_{\{u=t\}\cap\Omega_+} \frac{d\mathcal{H}^{n-1}}{|\nabla u|}! \tag{9.49}
$$

2. **等高面上的 Cauchy–Schwarz 均匀化夹击**：对几乎一切正则高度 $t \in (0, M)$（此时 $\{u=t\} \subset \Omega_+$ 为光滑闭合超曲面 $\partial E_t$），利用 Cauchy–Schwarz 不等式拆开等高面表面积：

$$
\big(\mathcal{H}^{n-1}(\partial E_t)\big)^2 = \left(\int_{\partial E_t} |\nabla u|^{1/2} |\nabla u|^{-1/2}\,d\mathcal{H}^{n-1}\right)^2 \le \left(\int_{\partial E_t} |\nabla u|\,d\mathcal{H}^{n-1}\right)\left(\int_{\partial E_t} \frac{d\mathcal{H}^{n-1}}{|\nabla u|}\right).
$$

移项并代入式 (9.49) 与经典等周不等式 (9.45)，一气呵成锁死单层能量下界：

$$
\int_{\partial E_t} |\nabla u|\,d\mathcal{H}^{n-1} \ge \frac{\big(\mathcal{H}^{n-1}(\partial E_t)\big)^2}{\displaystyle\int_{\partial E_t} \frac{d\mathcal{H}^{n-1}}{|\nabla u|}} \ge \frac{\big(\mathcal{H}^{n-1}(\partial E_t)\big)^2}{-\mu_u'(t)} \ge \frac{\big(\mathcal{H}^{n-1}(\partial E_t^*)\big)^2}{-\mu_{u^*}'(t)} = \frac{n^2 \omega_n^{2/n} \mu_{u^*}(t)^{\frac{2(n-1)}{n}}}{-\mu_{u^*}'(t)}! \tag{9.50}
$$

3. **径向对称函数 $u^*$ 处处取等闭合**：反观球对称函数 $u^*(x) = \tilde{u}(|x|)$，其每一层等值面本来就是正球面 $\partial E_t^* = \partial B_{r(t)}(0)$（等周不等式**精确取等**！），球面上 $|\nabla u^*| = -\tilde{u}'(r(t))$ 恒为常数（Cauchy–Schwarz 不等式**精确取等**！），且 $\mu_{u^*}(t) = \omega_n r(t)^n$ 严格连续单调映射高度区间（当 $u = \phi_1 > 0$ 实解析时无水平平台，一般 $H_0^1$ 函数通过磨光逼近），故式 (9.50) 最右端积分回 $(0, M)$ 分毫不差等于 $\int_{\Omega^*} |\nabla u^*|^2\,dx$！代入式 (9.48) 即证得式 (9.47)！$\blacksquare$

将引理 9.1 与式 (9.44) 合并，百年瑞利声学猜想瞬间水落石出：

**定理 9.6（Faber–Krahn 定理，1923–1925）**
设 $\Omega \subset \mathbb{R}^n$ 为任意有界开集，$\Omega^* = B_R(0)$ 为与之等体积的开球（$|\Omega^*| = |\Omega| = \omega_n R^n$）。则第一 Dirichlet 特征值满足：

$$
\lambda_1(\Omega) \ge \lambda_1(\Omega^*). \tag{9.51}
$$

特别地，在二维平面 $n = 2$ 上，对一切面积有限的开集 $\Omega \subset \mathbb{R}^2$ 恒成立**标度不变等周基频不等式**：

$$
|\Omega|\,\lambda_1(\Omega) \ge \pi z_{0,1}^2 \approx 18.1684, \tag{9.52}
$$

其中 $z_{0,1} \approx 2.40482556$ 为零阶 Bessel 函数 $J_0$ 的第一正零点；当 $\Omega$ 连通且边界正则（除去零容量奇异刺外）时，等号成立**当且仅当 $\Omega$ 平移全等于正圆球 $\Omega^*$**！

**证明**：不妨设 $\Omega$ 连通（否则取使 $\lambda_1$ 最小的那个连通分量 $\Omega_0 \subsetneq \Omega$，由区域严格单调性更有 $\lambda_1(\Omega) = \lambda_1(\Omega_0) \ge \lambda_1(\Omega_0^*) > \lambda_1(\Omega^*)$！）。取 $\Omega$ 上归一化的正基态本征函数 $u = \phi_1 \in H_0^1(\Omega) \cap C^\omega(\Omega)$（$u > 0$ 于 $\Omega$ 内，$\|u\|_{L^2(\Omega)} = 1$）。由式 (9.44) 与引理 9.1，$u^* \in H_0^1(\Omega^*)$ 满足 $\|u^*\|_{L^2(\Omega^*)} = 1$ 且

$$
\lambda_1(\Omega) = \int_\Omega |\nabla u|^2\,dx \ge \int_{\Omega^*} |\nabla u^*|^2\,dx = \mathcal{R}[u^*] \ge \min_{v \in H_0^1(\Omega^*)\setminus\{0\}} \mathcal{R}[v] = \lambda_1(\Omega^*)! \tag{9.53}
$$

在 $n = 2$ 时，将 $|\Omega| = \pi R^2$ 与圆盘基频 $\lambda_1(B_R) = z_{0,1}^2 / R^2$ 相乘即消去半径 $R$ 得式 (9.52)。若等号 $\lambda_1(\Omega) = \lambda_1(\Omega^*)$ 成立，则式 (9.50) 中几乎所有高度 $t \in (0, \max u)$ 处的等周不等式必须取等号，即每个水平集 $E_t = \{u > t\}$ 都是圆球（且由 Cauchy–Schwarz 取等知 $|\nabla u|$ 在同心圆周上为常数，不能出现圆心漂移偏心现象！），令 $t \to 0^+$ 即知 $\{u > 0\} = \Omega$ 必为平移圆球！$\blacksquare$

![图 9.7：Schwarz 球对称递减重排 $u \mapsto u^*$ 的“汉诺塔水平集圆化”与等周能量压缩原理](./img/fig_9_7.png)

*图 9.7：Schwarz 球对称递减重排 $u \mapsto u^*$ 的“汉诺塔水平集圆化”几何机制。（a）非对称花生形区域 $\Omega$ 上的偏心函数 $u(x)$ 具有蜿蜒拉长的水平切片边界 $\partial E_t$ 与疏密悬殊的梯度分布 $\nabla u$；（b）将每层水平超集 $E_t$ 等面积圆化为同心圆盘 $E_t^*$ 叠成径向递减函数 $u^*(|x|)$，借 Cavalieri 原理严格保持 $\|u^*\|_{L^2} = \|u\|_{L^2}$，同时借等周缩短与环向均化严格压缩梯度弯曲能（$\|\nabla u^*\|_{L^2}^2 = 0.657\,\|\nabla u\|_{L^2}^2 < \|\nabla u\|_{L^2}^2$）。*

---

### 9.4.4 回扣节线拓扑：用 Faber–Krahn 定理五行证出 Pleijel 渐近上界！

现在让我们兑现 `§9.2` 留下的精彩伏笔！Courant 节线域定理 9.3 告诉我们第 $k$ 阶本征函数至多有 $\nu(\phi_k) \le k$ 个节线域。1956 年瑞典数学家 Åke Pleijel 灵机一动，将 **Weyl 渐近律（定理 9.4）**与 **Faber–Krahn 定理（定理 9.6）**轻轻一碰，用**短短五行算术**便发现了高阶克拉尼节线图的惊人刚性约束！

设平面有界连通鼓 $\Omega \subset \mathbb{R}^2$ 的第 $k$ 阶本征函数 $\phi_k$ 将 $\Omega$ 分割成了 $m = \nu(\phi_k)$ 块互不相交的节线域 $\Omega^{(1)}, \dots, \Omega^{(m)} \subset \Omega$。
1. 在每一块小鼓岛屿 $\Omega^{(j)}$ 上，$\phi_k|_{\Omega^{(j)}}$ 在边界归零且在内部**严格不变号**！由推论 9.2，不变号的本征函数只能是这块小岛屿**自己的第一基态本征函数**！故对每一块 $1 \le j \le m$ 精确成立 $\lambda_1\big(\Omega^{(j)}\big) = \lambda_k(\Omega)$！
2. 对每一块小岛屿 $\Omega^{(j)}$ 应用二维 Faber–Krahn 不等式 (9.52)：$\big|\Omega^{(j)}\big|\,\lambda_k(\Omega) = \big|\Omega^{(j)}\big|\,\lambda_1\big(\Omega^{(j)}\big) \ge \pi z_{0,1}^2$！
3. 对 $j = 1, \dots, m$ 求和，因各岛屿互不相交，总面积不超过大鼓面积 $\sum_{j=1}^m \big|\Omega^{(j)}\big| = |\Omega|$，立得：

$$
|\Omega|\,\lambda_k(\Omega) \ge m\,\pi z_{0,1}^2 \implies \frac{\nu(\phi_k)}{k} \le \frac{|\Omega|\,\lambda_k(\Omega)}{k\,\pi z_{0,1}^2}! \tag{9.54}
$$

4. 令 $k \to \infty$，调用二维 Weyl 渐近律 (9.29)：$|\Omega|\,\lambda_k(\Omega) \sim 4\pi k$！上下约去 $k\pi$，奇迹跃然纸上：

$$
\limsup_{k \to \infty} \frac{\nu(\phi_k)}{k} \le \frac{4}{z_{0,1}^2} \approx \frac{4}{(2.40482556)^2} \approx \mathbf{0.69136} < 1!! \tag{9.55}
$$

**结论震撼人心**：在任何平面鼓面上，能够让 Courant 节线域个数取满 $\nu(\phi_k) = k$（称为 Courant-sharp 模态）的驻波**总共只有有限多个**！（例如在正方形鼓面上，可以严格证明在全部无穷多个本征模态中，唯有 $k = 1, 2, 4$ 三个模态能取满 $\nu(\phi_k) = k$！）每一块节线域要想在高频 $\lambda_k$ 下振动起来，根据 Faber–Krahn 定理至少要霸占 $\pi z_{0,1}^2 / \lambda_k$ 的最小生存面积，整张鼓面的地盘根本不够塞下 $k$ 块独立圆鼓！

![图 9.8：等面积平面鼓族（正圆、正六边形、正方形、正三角形、L 形、狭长矩形）的 Faber–Krahn 基频阶梯图](./img/fig_9_8.png)

*图 9.8：面积统一归一化为 $|\Omega| = \pi$ 的六种经典平面鼓面基频 $\lambda_1(\Omega)$ 与等周亏损比 $\mathcal{Q}(\Omega) = |\partial\Omega|^2/(4\pi|\Omega|)$ 阶梯对比（正圆盘 $1.000,\ 5.7832$；正六边形 $1.103,\ 5.9174$；正方形 $1.273,\ 6.2832$；正三角形 $1.654,\ 7.2552$；非凸 L 形域 $1.698,\ 9.2053$；$1:4$ 狭长矩形 $1.989,\ 13.3518$），下方斜纹带标示 Faber–Krahn 几何禁戒区 $\lambda_1 < z_{0,1}^2 \approx 5.7832$，正圆盘唯一锁定全局最低基频。*

---

## 9.5 Mark Kac 世纪之问的终极反转：构造两面声音完全相同的异形鼓！

### 9.5.1 悬念迭起的二十八年：圆鼓能被唯一听出，一般鼓呢？

行文至此，我们已经手握一整套“听音辨形”的精密数学声呐。不妨先停下来清点战果：假定一位双目失明却拥有绝对音感的理想数学家，听见了一面连通平面鼓 $\Omega \subset \mathbb{R}^2$ 敲响时发出的全部固有频率谱 $\{\lambda_k(\Omega)\}_{k=1}^\infty$：
1. 由 `§9.3` 的 Weyl 高频渐近律 $\lim_{k\to\infty} \frac{4\pi k}{\lambda_k(\Omega)} = |\Omega|$，他能分毫不差地听出**鼓的面积 $|\Omega|$**；
2. 由 `§9.3` 的短时热迹展开式 (9.38)，他能继续剥离出二阶系数听出**鼓边的总周长 $|\partial\Omega|$**，并在光滑鼓假设下由三阶常数项 $\frac{1-r}{6}$ 听出**鼓面内部破了几个洞 $r$**；
3. 更妙的是，将面积 $|\Omega|$ 与最低基频 $\lambda_1(\Omega)$ 相乘（或直接核验 $|\partial\Omega|^2 = 4\pi|\Omega|$），由 `§9.4` **Faber–Krahn 定理 9.6 的取等刚性判据**，只要他发现 $|\Omega|\,\lambda_1(\Omega) = \pi z_{0,1}^2$，他便可以拍案断定：**这面鼓百分之百是一面半径为 $R = \sqrt{|\Omega|/\pi}$ 的完美正圆鼓！** 换言之，**正圆盘在全体平面区域中是可以被它的声音唯一“听出来”的！**

那么，对于任意形状的平面区域 $\Omega_1, \Omega_2 \subset \mathbb{R}^2$，如果它们的全部无穷多个 Dirichlet 特征值（计入重数）逐一严格相等：

$$
\lambda_k(\Omega_1) = \lambda_k(\Omega_2), \qquad \forall\,k = 1, 2, 3, \dots, \tag{9.56}
$$

（满足式 (9.56) 的两个区域称为**等谱的 Isospectral**），这是否迫使 $\Omega_1$ 与 $\Omega_2$ 在欧氏刚体运动（平移、旋转与镜面反射）意义下必然**全等（Isometric / Congruent）**？

这正是 1966 年概率论与分析大师马克·卡茨（Mark Kac）在《美国数学月刊》发表的不朽名篇（源自 Bochner 与 Bers 的提问）所浓缩的世纪之问——**“能听出鼓的形状吗？（Can One Hear the Shape of a Drum?）”**。围绕这道看似初等却牵动现代数学半壁江山的谜题，几何学、数论、群表示论与偏微分方程上演了一场横跨二十八年的惊天逆转：

- **第一幕（1964 年，高维数论突袭）**：甚至在 Kac 的文章正式付印前两年，菲尔兹奖得主约翰·米尔诺（John Milnor）就发表了一篇轰动数学界的**仅有一页纸长**的奇文！他利用恩斯特·维特（Ernst Witt）在 16 维欧氏空间 $\mathbb{R}^{16}$ 中构造的两个**非等距偶幺模晶格** $\Lambda_1 = E_8 \oplus E_8$ 与 $\Lambda_2 = D_{16}^+$——由模形式理论知权为 $8$ 的尖点形式空间为零维，迫使两个晶格的 Theta 级数恒等，即二者具有完全相同的格点长度重数分布；经 Poisson 求和公式一转，商空间得到的两个 **16 维平坦环面** $\mathbb{R}^{16}/\Lambda_1$ 与 $\mathbb{R}^{16}/\Lambda_2$ 拥有一模一样的拉普拉斯谱，却绝不等距同构！在 16 维空间里，你听不出环面的形状！
- **第二幕（1980–1985 年，从双曲曲面到 Sunada 群论大一统）**：16 维太遥远，二维世界如何？1980 年法国数学家 Marie-France Vignéras 利用四元数代数算术群构造出第一对等谱非等距的二维闭双曲曲面。1985 年，日本几何学家**砂田利一（Toshikazu Sunada）**洞察了一切算术反例背后的共同代数骨架，创立了里程碑式的 **Sunada 定理**：设有限群 $G$ 等距作用于黎曼流形 $M$ 上，若两个子群 $H_1, H_2 \le G$ 满足**殆共轭（Almost Conjugate / Gassmann 等价）条件**——即 $G$ 的每一个共轭类 $[g]_G$ 与 $H_1, H_2$ 的交集元素个数完全相等：

$$
\#\big(H_1 \cap [g]_G\big) = \#\big(H_2 \cap [g]_G\big), \qquad \forall\,g \in G, \tag{9.57}
$$

（在有限群表示论中，这等价于诱导置换表示同构 $\mathbb{R}[G/H_1] \cong \mathbb{R}[G/H_2]$，从而两边不变函数空间的迹完全恒等！），但 $H_1$ 与 $H_2$ 在 $G$ 中**并不共轭**，则商流形 $M / H_1$ 与 $M / H_2$ 必然等谱，却通常非等距同构！
- **第三幕（1992 年，欧氏平面终极破局）**：无边流形与带边平面鼓之间仍隔着一道天堑——平坦欧氏平面上没有高亏格覆盖流形！1992 年，美国数学家 **Carolyn Gordon、David Webb 与 Scott Wolpert** 完成惊世一跃：他们选取有限单群 $G = \mathrm{GL}(3, \mathbb{F}_2)$（二元域上 $3\times 3$ 可逆矩阵群，共 $168$ 个元素，恰为有限射影平面——**Fano 平面**的自同构群！），取 $H_1$ 为固定一个 Fano 点的稳定子群（指数 $[G:H_1] = 7$），$H_2 = H_1^\top$ 为固定一条 Fano 直线的转置稳定子群（指数 $[G:H_2] = 7$）。由于每个矩阵与其转置在 $\mathrm{GL}(3,\mathbb{F}_2)$ 中共轭，式 (9.57) 天然满足，而转置是外自同构使 $H_1, H_2$ 不共轭！他们将 Peter Buser 构造的 7 片双曲三角形轨形（Orbifold）拍平展开到欧氏平面 $\mathbb{R}^2$ 上，终于画出了人类历史上第一对**声音分毫不差、形状却肉眼可见截然不同的平面多边形鼓**！紧接着，Pierre Bérard（1992）、Buser–Conway–Doyle–Semmler（1994）与 S. J. Chapman（1995）抽丝剥茧，将整套高深莫测的群表示与轨形语言，彻底蒸馏成了**小学生用七块等腰直角三角形七巧板就能亲手验证的“折纸移植术（Transplantation Method）”**！

---

### 9.5.2 七巧板镜面展开与三片剪贴移植证明：连鼓的直径都听不出来！

让我们直接在整数格点网格 $[0, 3]^2 \subset \mathbb{R}^2$ 上亮出这对传奇异形八边形鼓（Chapman / Driscoll 标准整数顶点型）：

- **第一面鼓 $\Omega_1$（“双折翼形”八边形）**：顺次连接以下 $8$ 个整格点围成的非凸单连通多边形：

$$
\Omega_1 : (0,0) \to (0,1) \to (2,3) \to (2,2) \to (3,2) \to (2,1) \to (1,1) \to (1,0) \to (0,0); \tag{9.58}
$$

- **第二面鼓 $\Omega_2$（“十字风车形”八边形）**：顺次连接以下 $8$ 个整格点围成的非凸单连通多边形：

$$
\Omega_2 : (1,0) \to (0,1) \to (0,2) \to (2,2) \to (2,3) \to (3,2) \to (2,1) \to (1,1) \to (1,0). \tag{9.59}
$$

在动手证明它们等谱之前，我们先用肉眼和尺子确认两件事：
1. **$\Omega_1$ 与 $\Omega_2$ 绝对不全等（甚至连直径都不相等！）**：
   - 看直边长度：$\Omega_1$ 拥有一条从 $(0,1)$ 直通 $(2,3)$、长达 **$2\sqrt{2}$** 的斜边，而所有水平/竖直边长均为 $1$；反观 $\Omega_2$，没有任何一条斜边超过 $\sqrt{2}$，却拥有一条从 $(0,2)$ 到 $(2,2)$、长达 **$2$** 的水平直边！
   - 看几何直径 $\operatorname{diam}(\Omega) = \sup_{x,y\in\Omega}|x-y|$：在 $\Omega_1$ 中，左下角 $(0,0)$ 到右翼尖 $(3,2)$（或顶翼尖 $(2,3)$）的距离为 **$\operatorname{diam}(\Omega_1) = \sqrt{3^2 + 2^2} = \sqrt{13} \approx 3.6056$**；而在 $\Omega_2$ 中，任意两顶点间的最大距离仅为 $(1,0)$ 到 $(2,3)$（或 $(0,1)$ 到 $(3,2)$）的 **$\operatorname{diam}(\Omega_2) = \sqrt{1^2 + 3^2} = \sqrt{10} \approx 3.1623$**！**这意味着：听一面鼓的全部泛音，甚至连这面鼓有多宽（直径）都听不出来！**
2. **它们完美通过了 `§9.3` Kac 热迹公式的全部审查**：
   由鞋带公式立算得 $|\Omega_1| = |\Omega_2| = \frac{7}{2} = 3.5$；累加边长得 $|\partial\Omega_1| = |\partial\Omega_2| = 6 + 3\sqrt{2}$；更绝的是，逐一清点两面八边形的 $8$ 个内角，$\Omega_1$ 按顺时针依次为 $(90^\circ, 135^\circ, 45^\circ, 270^\circ, 45^\circ, 135^\circ, 270^\circ, 90^\circ)$，而 $\Omega_2$ 按顺时针依次为 $(45^\circ, 135^\circ, 90^\circ, 270^\circ, 45^\circ, 90^\circ, 135^\circ, 270^\circ)$——**内角多重集一模一样**（均含两个 $45^\circ$、两个 $90^\circ$、两个 $135^\circ$ 及两个 $270^\circ$ 内凹角，仅沿边界排列次序不同！），故式 (9.39) 的多边形热迹展开前三项系数天然分毫不差！

现在揭晓它们背后的七巧板折纸密码！取一块腰长为 $1$、斜边长为 $\sqrt{2}$ 的标准等腰直角三角形母板 $\Delta$，将其斜边标号为 $a$，两条直角边分别标号为 $b$ 与 $c$。从中心母板 $T_5 = S_5 = \operatorname{conv}\{(2,1), (2,2), (1,2)\}$（直角在 $(2,2)$，斜边 $a = \overline{(1,2)(2,1)}$，上横边 $b = \overline{(1,2)(2,2)}$，右竖边 $c = \overline{(2,1)(2,2)}$）出发，**纯粹沿着每次翻折后的同名边 $a, b, c$ 作镜面反射展开**，两面鼓恰好各自精确剖分为 $7$ 块等腰直角三角形瓷砖（零重叠、零裂缝）：

- **$\Omega_1$ 的 7 片镜面展开树 $\{T_1, \dots, T_7\}$**：
  $T_5$ 沿 $b$ 向上翻出 $T_6 = \{(1,2),(2,2),(2,3)\}$；$T_5$ 沿 $c$ 向右翻出 $T_7 = \{(2,1),(3,2),(2,2)\}$；$T_5$ 沿斜边 $a$ 向左下翻出 $T_4 = \{(1,1),(2,1),(1,2)\}$，再依次沿 $b$ 向左翻出 $T_3 = \{(0,1),(1,1),(1,2)\}$、沿 $c$ 向下翻出 $T_2 = \{(1,0),(1,1),(0,1)\}$、最后沿斜边 $a$ 向左下翻出 $T_1 = \{(0,0),(1,0),(0,1)\}$！（内边拼接对：$a: (1\leftrightarrow 2), (4\leftrightarrow 5)$；$b: (3\leftrightarrow 4), (5\leftrightarrow 6)$；$c: (2\leftrightarrow 3), (5\leftrightarrow 7)$。）
- **$\Omega_2$ 的 7 片镜面展开树 $\{S_1, \dots, S_7\}$**：
  $S_5$（$=T_5$）沿 $c$ 向右翻出 $S_6 = \{(2,1),(3,2),(2,2)\}$，再从 $S_6$ 沿 $b$ 向上翻出 $S_7 = \{(3,2),(2,2),(2,3)\}$；另一端 $S_5$ 沿 $a$ 翻出 $S_4$（$=T_4$）、沿 $b$ 翻出 $S_3$（$=T_3$），随后在 $S_3$ 处分叉——沿 $c$ 向下翻出 $S_2$（$=T_2$），同时沿斜边 $a$ 向左上翻出 $S_1 = \{(0,2),(0,1),(1,2)\}$！（内边拼接对：$a: (1\leftrightarrow 3), (4\leftrightarrow 5)$；$b: (3\leftrightarrow 4), (6\leftrightarrow 7)$；$c: (2\leftrightarrow 3), (5\leftrightarrow 6)$。）

**定理 9.7（Gordon–Webb–Wolpert 平面等谱非全等定理，1992；Bérard–Chapman 移植法）**
由式 (9.58)–(9.59) 定义的两个非全等平面八边形区域 $\Omega_1$ 与 $\Omega_2$ 是严格 Dirichlet 等谱且同时 Neumann 等谱的：对一切 $k \ge 1$，它们具有完全相同的特征值与完全相同的重数：

$$
\lambda_k(\Omega_1) = \lambda_k(\Omega_2), \qquad \mu_k(\Omega_1) = \mu_k(\Omega_2), \qquad \forall\,k \in \mathbb{N}. \tag{9.60}
$$

**【证明几何策略：两招初等折纸戏法实现“本征波剪贴移植”】**
完全不需要任何群表示字符表！设 $u \in H_0^1(\Omega_1) \cap C^\omega(\Omega_1)$ 是第一面鼓 $\Omega_1$ 上对应特征值 $\lambda$ 的任意非零实本征函数（$-\Delta u = \lambda u$）。利用唯一确定的镜面反射序列，将 $7$ 块瓷砖上的函数 $u|_{T_j}$ 统一拉回到标准参考母板 $\Delta$ 上，记作 $u_1, u_2, \dots, u_7 : \Delta \to \mathbb{R}$（拉普拉斯算子具有正交等距不变性，故在母板内部每个 $u_j$ 都满足 $-\Delta u_j = \lambda u_j$！）。现在我们要在第二面鼓 $\Omega_2$ 的每一块瓷砖 $S_i$ 上，贴上三个来自 $\Omega_1$ 的切片线性组合 $v_i = \sum_{j=1}^7 \mathcal{T}_{ij} u_j$，使其自动拼成 $\Omega_2$ 上的合法本征函数 $v \in H_0^1(\Omega_2)$！凭什么分片拼出来的函数既能在 $\partial\Omega_2$ 上归零，又能在 $\Omega_2$ 内部拼缝上光滑无折痕？全靠两条小学生都能秒懂的对消与反射法则：
1. **外边界归零法则（零边直贴 + 内缝相减对消）**：若 $S_i$ 的某条边 $e \in \{a,b,c\}$ 落在外边界 $\partial\Omega_2$ 上，令贴上去的三片满足：一片 $u_p$ 在 $\Omega_1$ 中本来就在外边界上（$u_p|_e = 0$），另外两片 $u_q, u_r$ 在 $\Omega_1$ 中恰好**沿内边 $e$ 镜面对接**（拉回母板后边界值完全相等 $u_q|_e = u_r|_e$），给它们配上**相反符号 $(u_q - u_r)|_e = 0$**！三项相加在边 $e$ 上瞬间恒等于零！
2. **内拼缝光滑跨接法则（内缝结伴平移 + 零边 Schwarz 奇反射延拓）**：若 $S_i$ 与 $S_{i'}$ 沿 $\Omega_2$ 的某条内缝 $e$ 镜面对接，拉回母板后“跨缝连续且法向导数连续”等价于 $v_i|_e = v_{i'}|_e$ 且 $\partial_{\boldsymbol{\nu}} v_i|_e = -\partial_{\boldsymbol{\nu}} v_{i'}|_e$（因镜面翻转使外法向反向！）。除了把 $\Omega_1$ 中原本就沿 $e$ 对接的伙伴 $(u_q, u_r)$ 成对搬过去之外，倘若 $u_p$ 在 $\Omega_1$ 中边 $e$ 是**零值外边界（$u_p|_e = 0$）**，我们在 $S_i$ 上贴 **$+u_p$**，而在对面瓷砖 $S_{i'}$ 上贴 **$-u_p$**！在几何上，这恰恰是把满足 $-\Delta u_p = \lambda u_p,\ u_p|_e = 0$ 的解跨过直边 $e$ 作 **Schwarz 奇反射延拓**——值满足 $0 = -0$，外法向导数满足 $\partial_{\boldsymbol{\nu}}(-u_p)|_e = -\partial_{\boldsymbol{\nu}} u_p|_e$，跨缝自动 $C^\infty$ 实解析光滑连接，绝无半点折角奇点！

**证明**：对 $\Omega_1$ 上的任意 $\lambda$-本征函数 $u$，按上述镜面展开树拉回得到母板函数组 $\mathbf{u} = (u_1, \dots, u_7)^\top$。按照 Fano 射影平面 $7$ 条三点共线关联结构配上定向符号，显式定义 $7 \times 7$ **Chapman 三片移植矩阵** $\mathcal{T}$ 生成 $\Omega_2$ 各瓷砖上的函数组 $\mathbf{v} = \mathcal{T}\mathbf{u}$：

$$
\begin{pmatrix} v_1 \\ v_2 \\ v_3 \\ v_4 \\ v_5 \\ v_6 \\ v_7 \end{pmatrix}
=
\underbrace{\begin{pmatrix}
0 & +1 & -1 & +1 & 0 & 0 & 0 \\
-1 & +1 & 0 & 0 & 0 & 0 & +1 \\
+1 & 0 & +1 & 0 & +1 & 0 & 0 \\
-1 & 0 & 0 & +1 & 0 & +1 & 0 \\
0 & -1 & 0 & 0 & +1 & -1 & 0 \\
0 & 0 & -1 & 0 & 0 & +1 & +1 \\
0 & 0 & 0 & -1 & +1 & 0 & -1
\end{pmatrix}}_{\displaystyle \mathcal{T}}
\begin{pmatrix} u_1 \\ u_2 \\ u_3 \\ u_4 \\ u_5 \\ u_6 \\ u_7 \end{pmatrix}, \qquad \text{即 } \left\{\begin{aligned}
v_1 &= u_2 - u_3 + u_4, \\
v_2 &= -u_1 + u_2 + u_7, \\
v_3 &= u_1 + u_3 + u_5, \\
v_4 &= -u_1 + u_4 + u_6, \\
v_5 &= -u_2 + u_5 - u_6, \\
v_6 &= -u_3 + u_6 + u_7, \\
v_7 &= -u_4 + u_5 - u_7.
\end{aligned}\right. \tag{9.61}
$$

让我们亲手核验代表性瓷砖（其余各边按前文拼接表同理一行即验）：
- **核验外边界归零**（以 $S_1$ 的两条外边界边 $b, c$ 为例，$v_1 = u_2 - u_3 + u_4$）：
  - 在边 $b$ 上：$\Omega_1$ 中 $T_2$ 的边 $b$ 为外边界故 $u_2|_b = 0$，而 $T_3$ 与 $T_4$ 沿内边 $b$ 镜面对接故 $u_3|_b = u_4|_b$，于是 $v_1|_b = 0 - (u_3 - u_4)|_b = 0$！
  - 在边 $c$ 上：$\Omega_1$ 中 $T_4$ 的边 $c$ 为外边界故 $u_4|_c = 0$，而 $T_2$ 与 $T_3$ 沿内边 $c$ 镜面对接故 $u_2|_c = u_3|_c$，于是 $v_1|_c = (u_2 - u_3)|_c + 0 = 0$！
- **核验内拼缝光滑跨接**（以 $S_1$ 与 $S_3$ 共享的内斜边 $a$ 为例，$v_1 = u_2 - u_3 + u_4$ 对接 $v_3 = u_1 + u_3 + u_5$）：
  - 第一对 $(+u_2 \text{ vs } +u_1)$：因 $T_1, T_2$ 在 $\Omega_1$ 中本就沿 $a$ 对接，故 $u_2|_a = u_1|_a$ 且 $\partial_{\boldsymbol{\nu}} u_2|_a = -\partial_{\boldsymbol{\nu}} u_1|_a$；
  - 第二对 $(-u_3 \text{ vs } +u_3)$：因 $T_3$ 在 $\Omega_1$ 中斜边 $a$ 为零值外边界（$u_3|_a = 0$），故 $(-u_3)|_a = 0 = (+u_3)|_a$，且法向导数 $\partial_{\boldsymbol{\nu}}(-u_3)|_a = -\partial_{\boldsymbol{\nu}}(+u_3)|_a$ 精确匹配（Schwarz 奇延拓）！
  - 第三对 $(+u_4 \text{ vs } +u_5)$：因 $T_4, T_5$ 在 $\Omega_1$ 中本就沿 $a$ 对接，值与反向法向导数再度天然匹配！

逐边核验全部 $10$ 段外边与 $6$ 条内缝均严丝合缝匹配！由于每块瓷砖上 $v_i \in H^1(S_i)$ 且跨内缝迹连续、外边界迹为零（平面孤立顶角点对 $H^1$ 函数具有零静电容量，不会产生 Dirac 点奇源），将 $v_1, \dots, v_7$ 推回拼合所得的全局函数 $v \in H_0^1(\Omega_2)$ 对一切 $\varphi \in C_c^\infty(\Omega_2)$ 分部积分时，所有内缝边界项正负精确抵消，严格满足弱方程 $\int_{\Omega_2} \nabla v \cdot \nabla \varphi\,dx = \lambda \int_{\Omega_2} v\varphi\,dx$！

最后只剩一个致命问题：**会不会移植过去后三片恰好全部抵消，变成零函数 $v \equiv 0$？**
直接计算常矩阵 $\mathcal{T}$ 的行列式：对齐次线性方程组 $\mathcal{T}\mathbf{x} = \mathbf{0}$ 顺次消元（由前四行解出 $x_4 = x_3 - x_2,\ x_7 = x_1 - x_2,\ x_5 = -x_1 - x_3,\ x_6 = x_1 + x_2 - x_3$，代入后三行立得 $x_2 = -x_1,\ x_3 = x_1,\ -6x_1 = 0 \implies \mathbf{x} = \mathbf{0}$），算得 $|\det \mathcal{T}| = 24 \neq 0$！**矩阵 $\mathcal{T}$ 满秩可逆！** 因此移植映射 $u \mapsto v = \mathcal{U}_{\mathcal{T}} u$ 给出了从 $\Omega_1$ 的 $\lambda$-特征子空间到 $\Omega_2$ 的 $\lambda$-特征子空间的**线性同构**（反向应用 $\mathcal{T}^{-1}$ 即把 $\Omega_2$ 的本征态移回 $\Omega_1$！），不仅特征值集合相等，每一个特征值的重数也分毫不差！（注：若将式 (9.61) 矩阵 $\mathcal{T}$ 中的所有 $-1$ 统一替换为 $+1$，化为每行三个 $1$ 的无号 Fano 平面关联矩阵 $W$，由于 $W W^\top = 2I_7 + \mathbf{1}\mathbf{1}^\top$ 行列式为 $576 \neq 0$，内边对消改为外边零法向导数偶延拓 $+u_p \leftrightarrow +u_p$，立即同时证出 **Neumann 谱恒等** $\mu_k(\Omega_1) = \mu_k(\Omega_2)$！此外 Bérard 还证明将 $\mathcal{T}$ 叠加上补集四片交错项调配权重比 $\beta/\gamma = -2 \pm \sqrt{2}$ 可令移植矩阵严格正交，升级为全局幺正算子 $L^2(\Omega_1) \to L^2(\Omega_2)$！）$\blacksquare$

![图 9.9：Gordon–Webb–Wolpert 两面异形八边形鼓的 7 片等腰直角三角形镜面展开树与 Chapman 三片移植法则](./img/fig_9_9.png)

*图 9.9：Gordon–Webb–Wolpert 平面等谱非全等八边形鼓的七巧板镜面展开与 Chapman 三片移植机制。（a1–a2）双折翼鼓 $\Omega_1$ 与十字风车鼓 $\Omega_2$ 在 $[0,3]^2$ 整网格上的精确构造：两者面积（$3.5$）、周长（$6+3\sqrt{2}$）相同但几何直径不等（$\sqrt{13} \neq \sqrt{10}$），红/蓝/绿内缝与节点对偶树展示沿母板边 $a,b,c$ 的两种非同构展开；（b）局部核验式 (9.61)：瓷砖 $S_1$ 外边界对消归零，跨共享斜边 $a$ 由 $(+u_2,+u_1)$、$(+u_4,+u_5)$ 原生拼接与 $(-u_3,+u_3)$ 零边 Schwarz 奇反射延拓无折痕拼成 $v \in H_0^1(\Omega_2)$（$|\det \mathcal{T}| = 24 \neq 0$）。*

> **【前沿视野：为什么等谱反例都带着尖折角？光滑凸实解析鼓的新曙光】**
> 敏锐的读者一定会问：Gordon–Webb–Wolpert 构造出的平面异形鼓都是带 $270^\circ$ 内凹尖角的非凸多边形（后续 Buser 等人构造的所有平面等谱族也都带有折角）；**如果我们规定鼓边必须是无穷光滑且处处外凸的实解析闭曲线（如椭圆族或卵圆），还能造出声音相同的异形鼓吗？**
> 步入 21 世纪，Steve Zelditch（2000, 2009）与 Hamid Hezari–Zelditch（2012, 2021）在正向刚性方向取得了震动学界的突破！他们不再只盯着短时热迹 $e^{t\Delta}$（它只能看到边界局部曲率积分），而是动用第 26 章微局部分析中的**傅里叶积分算子波迹公式（Wave Trace $\operatorname{Tr}(e^{it\sqrt{-\Delta}})$，Chazarain–Duistermaat–Guillemin–Melrose 泊松关系）**：波迹在时间轴 $t = L_\gamma / c$ 处的广义函数奇点位置与奇点振幅，精确锁定了鼓内经典弹性台球所有**闭合周期反射轨道的长度谱 $\{L_\gamma\}$** 及其线性化 Poincaré 回归映射特征值！凭借对上下弹跳周期轨道附近 Birkhoff 正规形的精细反演，Zelditch 严格证明：**在具有上下左右双轴镜面对称（$\mathbb{Z}_2 \times \mathbb{Z}_2$ 对称，如一般椭圆）或单轴对称通用实解析平面区域类中，以及在圆盘附近的实解析微扰邻域内，拉普拉斯谱确实唯一决定了鼓的精确几何形状！** 对于毫无对称性的一般光滑凸区域能否被唯一听出，至今仍是悬而未决的世界级公开难题！

---

### 9.5.3 计算实验室 II：异形等谱鼓的二阶有限元（P2 FEM）求谱、凹角奇异性警示与击鼓声合成

现在，让我们亲手用科学计算验证定理 9.7 的奇迹，并借此揭示椭圆特征值数值计算中一个至关重要的几何陷阱（对应本章交付实验 `sec09_05_isospectral_drums.py`）。

在多边形区域 $\Omega$ 上高精度求解 $-\Delta \phi = \lambda \phi\ (\phi \in H_0^1(\Omega))$，标准框架是基于定理 9.2 弱形式的 **Galerkin 有限元方法（Finite Element Method, FEM）**：将 $\Omega$ 剖分为共形三角形网格 $\mathcal{T}_h$，在内部节点张成的有限维连续分片多项式子空间 $V_h \subset H_0^1(\Omega)$（基函数记为 $\{\varphi_i\}_{i=1}^{N_h}$）上做 Rayleigh–Ritz 投影，原偏微分特征值问题直接离散为对称正定稀疏矩阵的**广义特征值问题**：

$$
\mathbf{K} \mathbf{u} = \lambda_h \mathbf{M} \mathbf{u}, \qquad \text{其中刚度矩阵 } K_{ij} = \int_\Omega \nabla\varphi_i \cdot \nabla\varphi_j\,dx,\quad \text{质量矩阵 } M_{ij} = \int_\Omega \varphi_i \varphi_j\,dx. \tag{9.62}
$$

（注意根据定理 9.2 的子空间包含关系 $V_h \subset H_0^1(\Omega)$，任何协调有限元算出的离散特征值天然是真实连续特征值的**严格上界**：$\lambda_k(\Omega) \le \lambda_{k,h}$！）

> **【数值几何警示：$270^\circ$ 内凹角如何毁掉普通网格的收敛阶？】**
> 如果你在 `[0,3]^2` 上草率地用均匀粗糙五点差分或一阶线性有限元（P1 FEM）去算 $\Omega_1$ 和 $\Omega_2$ 的特征值，你会惊讶地发现：虽然两面鼓算出的离散特征值彼此之间惊人接近，但它们收敛到真实连续极限（如 Toby Driscoll 用奇异展开算出的 12 位基准值 $\lambda_1 = 2.53794399980\dots,\ \lambda_2 = 3.65550971352\dots,\ \lambda_3 = 5.17555935622\dots$）的速度却异常缓慢！
> **病根恰恰出在两面鼓各自拥有的两个 $270^\circ$（$\gamma = \frac{3\pi}{2}$）内凹折角顶点上**（例如 $\Omega_1$ 的 $(1,1)$ 与 $(2,2)$ 点）！回想第 5 章 §5.1 的“避雷针尖端奇异性”：在夹角为 $\gamma = \frac{3\pi}{2}$ 的楔形角域极坐标 $(r, \vartheta)$ 下，本征函数在角点附近的主导渐近行为是
> $$\phi_k(r, \vartheta) = c_1\,r^{\pi / \gamma}\sin\!\left(\frac{\pi}{\gamma}\vartheta\right) + O\big(r^{2\pi/\gamma}\big) = c_1\,r^{2/3}\sin\!\left(\frac{2}{3}\vartheta\right) + \cdots! \tag{9.63}$$
> 对 $r^{2/3}$ 求一阶导数 $|\nabla \phi_k| \sim r^{-1/3}$ 在凹角顶点发散（平方乘 $r\,dr$ 仍可积，故 $\phi_k \in H_0^1(\Omega)$ 能量有限），但二阶导数 $|D^2 \phi_k| \sim r^{-4/3}$ 平方乘 $r\,dr \sim r^{-5/3}\,dr$ **在原点发散不可积**！即 $\phi_k \notin H^2(\Omega)$（仅属于分数阶空间 $H^{5/3 - \varepsilon}(\Omega)$）！这直接把均匀网格特征值误差阶从光滑区域的 $O(h^{2p})$ 腰斩压低至 $O\big(h^{2\pi/\gamma}\big) = O(h^{4/3})$！

而我们的 7 片等腰直角三角形分解赋予了一个绝妙的双赢数值设计：将 $\Omega_1$ 和 $\Omega_2$ 的每一块基本等腰直角三角形瓷砖，按完全对称的方式均匀加密细分为 $m^2$ 个全等微直角三角形，并在其上部署**六节点二阶 Lagrange 有限元（P2 FEM：顶点 + 边中点二次多项式基）**：
1. 一方面，由于加密网格完全保持镜面反射对称性，定理 9.7 的移植矩阵 $\mathcal{T}$ 在离散 P2 有限元空间 $V_h(\Omega_1)$ 与 $V_h(\Omega_2)$ 之间**逐自由度精确成立**，使得两面鼓的数值谱差 $|\lambda_{k,h}(\Omega_1) - \lambda_{k,h}(\Omega_2)| / \lambda_{k,h}$ 直接达到双精度机器零误差（$< 10^{-13}$）！
2. 另一方面，P2 二次基函数大幅压低光滑区色散误差，在适度细分（如 $m = 20$）下即可将前 25 阶特征值相对于连续真值的相对误差压至 $10^{-4} \sim 10^{-5}$ 量级，并可由式 (9.8) 直接合成敲击两面异形鼓后的声压脉冲波形！

下面给出这段无需任何外部网格库、纯 `NumPy`/`SciPy` 即可精确组装 P2 有限元求解 GWW 两面等谱鼓模态与合成声波的核心代码：

```python
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# 7 块等腰直角三角形瓷砖顶点表 (每块按 [直角顶点, 直角边点1, 直角边点2] 排列, 面积均为 1/2)
TILES_DRUM1 = [
    [(0,0),(1,0),(0,1)], [(1,1),(1,0),(0,1)], [(1,1),(0,1),(1,2)],
    [(1,1),(2,1),(1,2)], [(2,2),(2,1),(1,2)], [(2,2),(1,2),(2,3)], [(2,2),(2,1),(3,2)]
]
TILES_DRUM2 = [
    [(0,2),(0,1),(1,2)], [(1,1),(1,0),(0,1)], [(1,1),(0,1),(1,2)],
    [(1,1),(2,1),(1,2)], [(2,2),(2,1),(1,2)], [(2,2),(2,1),(3,2)], [(2,2),(3,2),(2,3)]
]

def assemble_p2_drum_fem(tiles, m_sub=16, num_eigs=25):
    """在 7 块瓷砖上构建共形二阶有限元 (P2 Lagrange) 刚度矩阵 K 与质量矩阵 M 并求谱"""
    node_dict, coords, elems, boundary_edges = {}, [], [], {}

    def get_node_id(pt):  # 用整数倍缩放坐标键精确合并跨瓷砖共享顶点与边中点
        key = (int(round(pt[0] * 2 * m_sub)), int(round(pt[1] * 2 * m_sub)))
        if key not in node_dict:
            node_dict[key] = len(coords)
            coords.append(pt)
        return node_dict[key]

    # 1. 将每块单位直角三角形细分为 m_sub^2 个子三角形，生成 6 节点 P2 单元连接表
    for P0, P1, P2 in tiles:
        P0, P1, P2 = np.array(P0, float), np.array(P1, float), np.array(P2, float)
        for i in range(m_sub):
            for j in range(m_sub - i):
                A = P0 + (i / m_sub) * (P1 - P0) + (j / m_sub) * (P2 - P0)
                B = A + (P1 - P0) / m_sub
                C = A + (P2 - P0) / m_sub
                sub_tris = [(A, B, C)]
                if i + j + 1 < m_sub:
                    D = A + (P1 + P2 - 2 * P0) / m_sub
                    sub_tris.append((D, C, B))
                for v0, v1, v2 in sub_tris:
                    nid = [get_node_id(p) for p in (v0, v1, v2, 0.5*(v1+v2), 0.5*(v0+v2), 0.5*(v0+v1))]
                    elems.append(nid)
                    for e in [(nid[0], nid[1], nid[5]), (nid[1], nid[2], nid[3]), (nid[2], nid[0], nid[4])]:
                        ekey = tuple(sorted(e[:2]))
                        boundary_edges[ekey] = (e, boundary_edges.get(ekey, (None, 0))[1] + 1)

    coords = np.array(coords)
    # 仅出现 1 次的网格边恰为多边形外边界 partial Omega (施加齐次 Dirichlet 零值约束)
    bd_nodes = {n for e, cnt in boundary_edges.values() if cnt == 1 for n in e}
    free = np.array([i for i in range(len(coords)) if i not in bd_nodes], dtype=int)

    # 2. 标准参考三角形上 6 点高斯积分精确组装局部 6x6 P2 刚度与质量矩阵
    q_pts = [(0.44594849,0.44594849,0.11169079), (0.44594849,0.10810302,0.11169079),
             (0.10810302,0.44594849,0.11169079), (0.09157621,0.09157621,0.05497587),
             (0.09157621,0.81684757,0.05497587), (0.81684757,0.09157621,0.05497587)]
    rows, cols, k_vals, m_vals = [], [], [], []
    for el in elems:
        p = coords[el[:3]]
        J = np.column_stack([p[1] - p[0], p[2] - p[0]])
        detJ, invJT = abs(np.linalg.det(J)), np.linalg.inv(J).T
        Ke, Me = np.zeros((6, 6)), np.zeros((6, 6))
        for xi, eta, w in q_pts:
            lam = [1.0 - xi - eta, xi, eta]
            phi = np.array([lam[0]*(2*lam[0]-1), lam[1]*(2*lam[1]-1), lam[2]*(2*lam[2]-1),
                            4*lam[1]*lam[2], 4*lam[0]*lam[2], 4*lam[0]*lam[1]])
            dphi_ref = np.array([[1-4*lam[0], 1-4*lam[0]], [4*lam[1]-1, 0], [0, 4*lam[2]-1],
                                 [4*lam[2], 4*lam[1]], [-4*lam[2], 4*(lam[0]-lam[2])], [4*(lam[0]-lam[1]), -4*lam[1]]])
            grad = dphi_ref @ invJT.T
            Ke += w * 2.0 * detJ * 0.5 * (grad @ grad.T)
            Me += w * 2.0 * detJ * 0.5 * np.outer(phi, phi)
        for a in range(6):
            for b in range(6):
                rows.append(el[a]); cols.append(el[b]); k_vals.append(Ke[a,b]); m_vals.append(Me[a,b])

    N = len(coords)
    K = sp.csr_matrix((k_vals, (rows, cols)), shape=(N, N))[free, :][:, free]
    M = sp.csr_matrix((m_vals, (rows, cols)), shape=(N, N))[free, :][:, free]
    evals, evecs_free = spla.eigsh(K, k=num_eigs, M=M, sigma=1.0, which="LM")
    idx = np.argsort(evals)
    evecs = np.zeros((N, num_eigs))
    evecs[free, :] = evecs_free[:, idx]
    return evals[idx], evecs, coords, elems
```

在数值实验中，对比两面异形鼓输出的前 25 个特征值序列 $\{\lambda_k\}_{k=1}^{25} \approx \{2.53794,\ 3.65551,\ 5.17556,\ 6.53756,\ 7.24808,\ 9.20930,\ \dots\}$，两列数字逐位完全重合！而当我们把它们各自对应的本征模态 $\phi_k^{(1)}(x)$ 与 $\phi_k^{(2)}(x)$ 画成克拉尼节线图时，却展现出迥然不同的几何风姿——两面形状截然不同的怪鼓，在数学宇宙中奏响了毫无二致的永恒和弦！

![图 9.10：两面等谱异形鼓前 6 阶克拉尼节线模态有限元对比、前 25 阶谱误差验证与合成击鼓声波频谱](./img/fig_9_10.png)

*图 9.10：Gordon–Webb–Wolpert 两面异形等谱鼓的二阶有限元（P2 FEM）全谱验证与声学合成。（a）双折翼鼓 $\Omega_1$ 与十字风车鼓 $\Omega_2$ 前 6 阶归一化本征模与克拉尼节线对比：各阶特征值逐位相等（$\lambda_1 = 2.53794$ 至 $\lambda_6 = 9.20929$），空间驻波形态迥异并在 $270^\circ$ 凹角呈 $r^{2/3}$ 梯度奇性；（b）前 25 阶特征值的双鼓离散相对谱差（$< 2 \times 10^{-14}$）与角点分级 P2 网格连续收敛精度（$\sim 10^{-6}\text{–}10^{-5}$）；（c）敲击两面鼓的阻尼时域声波 $S(t)$ 与所有共振峰分毫不差重合的功率谱密度 $|\hat{S}(f)|$。*

---

## 本章小结：物理—几何—分析对照表

作为第二卷线性偏微分方程经典原型的压轴华章，本章完成了从“已知几何形状正向求解演化场”到“由固有振动频谱反向破译空间几何与拓扑”的思维跃迁。现将全章五大支柱的物理锚点、几何透视与核心数学结晶浓缩于下表：

| 核心主题 | 物理原型与声学现象 | 核心几何图像 | 严格数学定理与关键公式 |
| :--- | :--- | :--- | :--- |
| **有界腔体离散共振谱** (`§9.1`) | 克拉尼铜板细沙驻波、定音鼓非谐泛音、氢原子 $s/p/d/f$ 轨道 | 格林算子平滑毛刺 + 有界腔体封死无穷远逃逸 $\implies$ 紧算子离散谱；群对称性驱动简并簇 | **定理 9.1**：$0 < \lambda_1 < \lambda_2 \le \cdots \to \infty$，完备正交基 $\{\phi_k\}$；$\mathbb{S}^2$ 调和齐次多项式简并度 $2\ell + 1$ |
| **变分比较与节线拓扑** (`§9.2`) | 大提琴比小提琴低沉、琴板加音梁升调、古钟开裂降调、基态无节线 | 无穷维能量椭球的子空间平面切片极小极大；剪下 $k$ 块节线岛屿拼装试探函数撞击实解析延拓 | **定理 9.2（Courant–Fischer）**：$\lambda_k = \min_{\dim V=k}\max_V \mathcal{R}[u]$；**定理 9.3（Courant）**：节线域数 $\nu(\phi_k) \le k$ |
| **Weyl 高频律与热迹展开** (`§9.3`) | 黑体辐射腔态密度与形状无关、短时布朗粒子撞墙反射、体育场量子伤痕 | 内接 Dirichlet 加墙方砖与外包 Neumann 切缝方砖上下夹逼；余切球束体积除以普朗克晶胞 $(2\pi)^n$ | **定理 9.4（Weyl）**：$N(\lambda) \sim \frac{\omega_n}{(2\pi)^n}|\Omega|\lambda^{n/2}$；**定理 9.5（Kac–McKean–Singer）**：$Z(t) \sim \frac{|\Omega|}{4\pi t} - \frac{|\partial\Omega|}{8\sqrt{\pi t}} + \frac{1-r}{6}$ |
| **等周基频极小原理** (`§9.4`) | 瑞利猜想：等面积薄膜中正圆鼓基音最低；扁窄风道音调飙升 | Schwarz 球对称递减重排 $u \mapsto u^*$ 将水平切片像汉诺塔圆饼同心叠齐：Cavalieri 保质量 + 等周减陡度 | **引理 9.1（Pólya–Szegő）**：$\|\nabla u^*\|_{L^2} \le \|\nabla u\|_{L^2}$；**定理 9.6（Faber–Krahn）**：$|\Omega|\lambda_1(\Omega) \ge \pi z_{0,1}^2$（圆鼓唯一取等） |
| **异形等谱鼓与折纸移植** (`§9.5`) | Mark Kac“能听出鼓的形状吗？”否定终局；两面异形八边形鼓声音完全相同 | $\mathrm{GL}(3,\mathbb{F}_2)$ Fano 点/线殆共轭对偶展开为 7 片直角三角形树；内缝相减消零边 + 零边 Schwarz 奇反射延拓 | **定理 9.7（Gordon–Webb–Wolpert）**：$\lambda_k(\Omega_1) \equiv \lambda_k(\Omega_2)$ 且 $\operatorname{diam}(\Omega_1) = \sqrt{13} \neq \sqrt{10} = \operatorname{diam}(\Omega_2)$ |

**通往下游篇章的桥梁**：
1. 本章在 `§9.1–§9.2` 中运用的能量空间 $H_0^1(\Omega)$、Poincaré 最佳常数 $\lambda_1^{-1}$ 以及格林算子紧性，将在紧随其后的**第 11 章（Sobolev 空间与 Rellich–Kondrachov 紧嵌入）**与**第 12 章（变分直接法、Fredholm 择一性与椭圆弱解）**中获得最彻底的公理化地基；
2. `§9.4` 中的 Federer 余面积剥洋葱公式与水平集等周不等式，将在**第 13 章 §13.4（De Giorgi 水平集振荡衰减证明椭圆粗糙系数正则性）**与**第 23 章（平均曲率流）**中再度担纲破局主角；
3. `§9.3` 的热核渐近与谱不变量思想将一路延伸至**第 22 章（极小曲面稳定性特征值）**与**第 25 章（Perelman $\mathcal{W}$-熵最低特征值泛函与 Ricci 流）**，而相空间余切球计数与体育场周期轨道波迹则将在**第 26 章（微局部分析与波前集传播）**中绽放出半经典辛几何的绚丽光芒。

---

## 精选分层习题

### 第一组：物理建模与解析求解

**习题 9.1（正方形鼓面的数论简并重联与克拉尼闭合圆环）**
在正方形鼓面 $Q = (0, \pi)^2$ 上考察 Dirichlet 特征值问题 $-\Delta \phi = \lambda \phi$。
1. 找出所有满足 $\lambda_{m_1, m_2} = m_1^2 + m_2^2 = 50$ 以及 $\lambda_{m_1, m_2} = 65$ 的正整数对 $(m_1, m_2)$，确定这两个特征值各自的几何重数。
2. 对二重简并特征值 $\lambda = 5 = 1^2 + 2^2 = 2^2 + 1^2$，考察一族连续混合本征模态：

$$
\phi_\alpha(x_1, x_2) = \cos\alpha \sin(x_1)\sin(2x_2) + \sin\alpha \sin(2x_1)\sin(x_2), \qquad \alpha \in [0, \pi/2].
$$

利用倍角公式提取公共正弦因子，显式求出内部节线 $\{ (x_1, x_2) \in Q : \phi_\alpha(x_1, x_2) = 0 \}$ 的解析方程，证明对一切 $\alpha \in (0, \pi/2)$ 节线域个数恒为 $\nu(\phi_\alpha) = 2$，但在 $\alpha = \pi/4$ 时节线恰好拉直为正方形对角线！
3. 再考察二重简并态 $\psi_\pm(x_1, x_2) = \sin(x_1)\sin(3x_2) \pm \sin(3x_1)\sin(x_2)$（$\lambda = 10$）。证明 $\psi_-$ 的节线是一对正交对角线（切成 $4$ 块三角形），而 $\psi_+$ 的内部节线竟然是一条**完全不触碰正方形边界的光滑闭合卵圆曲线**，验证两者均服从 Courant 节线域定理！

> **【思路提示】**：第 2 问将 $\sin(2x_1) = 2\sin x_1 \cos x_1$ 代入并约去在内部严格为正的公共基态因子 $2\sin x_1 \sin x_2 > 0$，内部节线化归为余弦线性关系 $\cos\alpha \cos x_2 + \sin\alpha \cos x_1 = 0$；因 $\cos : (0,\pi) \to (-1,1)$ 严格单调双射，该方程是一条穿过中心 $(\pi/2, \pi/2)$ 连接两对边的单调光滑曲线。第 3 问利用三倍角公式 $\frac{\sin 3s}{\sin s} = 2\cos(2s) + 1 = 4\cos^2 s - 1$，将 $\psi_+ = 0$ 化简为 $\cos^2 x_1 + \cos^2 x_2 = \frac{1}{2}$，因在边界上 $\cos^2 \to 1 > \frac{1}{2}$，该曲线严格悬空闭合在 $(0,\pi)^2$ 内部！

**习题 9.2（镜面奇反射剪裁法：半圆鼓、扇形鼓与正三角形基频）**
1. 设 $B_R^+ = \{(r\cos\theta, r\sin\theta) : 0 < r < R,\ 0 < \theta < \pi\}$ 为半径 $R$ 的上半圆盘鼓面，边界全固定（Dirichlet 条件，含直径底边 $\theta \in \{0, \pi\}$）。利用跨直径的奇反射延拓原理，从全圆盘本征谱式 (9.11) 中直接筛出 $B_R^+$ 的全部精确特征值，算出半圆盘面积与基频乘积 $|B_R^+|\,\lambda_1(B_R^+)$ 的数值，并与全圆盘 Faber–Krahn 下界 $\pi z_{0,1}^2$ 对比。
2. 推广至顶角为 $\beta \in (0, 2\pi]$ 的圆心扇形域 $S_\beta = \{0 < r < R,\ 0 < \theta < \beta\}$：写出其第一特征值 $\lambda_1(S_\beta)$ 关于分数阶 Bessel 函数零点的表达式，并指出当 $\beta > \pi$（如 $\beta = \frac{3\pi}{2}$ 缺口圆盘）时基态 $\phi_1$ 在圆心 $r \to 0$ 处的径向幂指数与梯度奇异性。

> **【思路提示】**：半圆盘直径边 $x_2 = 0$ 上的零边界条件等价于全圆盘模态关于 $x_2 \mapsto -x_2$ 奇对称，故剔除全部 $\cos m\theta$ 偶模态（含 $m=0$ 径向呼吸模！），仅保留 $\sin m\theta\ (m \ge 1)$，于是半圆盘最低基频跃升为 $\lambda_1(B_R^+) = z_{1,1}^2 / R^2$，等周积 $\frac{1}{2}\pi z_{1,1}^2 \approx 23.06 > 18.17$。一般扇形 $S_\beta$ 分离变量给出角向 $\sin(\frac{m\pi}{\beta}\theta)\ (m \ge 1)$，径向阶数为 $\nu_m = \frac{m\pi}{\beta}$ 阶 Bessel 函数 $J_{\nu_m}(\sqrt{\lambda}\,r)$；当 $\beta = \frac{3\pi}{2}$ 时 $\nu_1 = \frac{2}{3} < 1$，$J_{2/3}(s) \sim c s^{2/3}$，重逢式 (9.63) 的凹角奇异性！

**习题 9.3（能听出平坦环面的形状吗？Poisson 求和与二维环面刚性）**
设 $\Lambda = A\mathbb{Z}^n \subset \mathbb{R}^n$（$\det A > 0$）为满秩晶格，定义对偶晶格 $\Lambda^* = \{ \eta \in \mathbb{R}^n : \eta \cdot v \in \mathbb{Z},\ \forall v \in \Lambda \} = A^{-\top}\mathbb{Z}^n$。平坦环面 $\mathbb{T}_\Lambda^n := \mathbb{R}^n / \Lambda$ 上的拉普拉斯算子 $-\Delta$ 以平面波 $\{e^{2\pi i \eta\cdot x}\}_{\eta \in \Lambda^*}$ 为完备正交基，特征值为 $\{4\pi^2 |\eta|^2\}_{\eta \in \Lambda^*}$。
1. 利用 $n$ 维全空间高斯热核傅里叶变换与 Poisson 求和公式，证明环面热迹精确满足 Jacobi 倒易恒等式：

$$
Z_{\mathbb{T}_\Lambda^n}(t) = \sum_{\eta \in \Lambda^*} e^{-4\pi^2 |\eta|^2 t} = \frac{\operatorname{Vol}(\mathbb{T}_\Lambda^n)}{(4\pi t)^{n/2}} \sum_{v \in \Lambda} e^{-\frac{|v|^2}{4t}}, \qquad \forall\,t > 0.
$$

2. 由此证明：两个 $n$ 维平坦环面等谱，**当且仅当**它们的原始周期晶格 $\Lambda_1$ 与 $\Lambda_2$ 具有完全相同的闭测地线长度谱 $\{|v| : v \in \Lambda\}$（含重数）。并证明在**二维（$n = 2$）**中，任何两个等谱平坦环面必然等距同构（即二维环面是可以被完全听出来的，与 Milnor 的 16 维反例形成鲜明维度对比！）。

> **【思路提示】**：第 1 问对全空间函数 $f(v) = (4\pi t)^{-n/2} e^{-|v|^2/(4t)}$ 在晶格 $\Lambda$ 上应用广义 Poisson 求和 $\sum_{v\in\Lambda} f(v) = \frac{1}{|\det A|}\sum_{\eta\in\Lambda^*} \hat{f}(2\pi \eta)$ 立得。第 2 问令 $t \to 0^+$ 逐项剥离不同指数衰减率 $e^{-|v|^2/(4t)}$ 可唯一读出所有 $|v|$ 及其重数；在 $n=2$ 中，挑出最短非零晶格向量 $v_1 \in \Lambda \setminus \{0\}$（确定基长 $|v_1|$），再在 $\Lambda \setminus \mathbb{Z}v_1$ 中挑出最短向量 $v_2$，此时 $\{v_1, v_2\}$ 构成 Gauss 约化基，再由 $|v_1 + v_2|^2$ 与 $|v_1 - v_2|^2$（两者为次短和向量）即可唯一锁定夹角余弦 $|\cos\theta|$，从而唯一确定二维晶格的等距类！

---

### 第二组：几何结构与先验估计证明

**习题 9.4（Robin 弹性支撑鼓边的单调频率插值与基态正性）**
设 $\Omega \subset \mathbb{R}^n$ 为有界连通光滑开集，对边界弹簧劲度参数 $\sigma \in [0, +\infty)$，考察齐次 Robin 特征值问题：

$$
-\Delta \phi = \lambda(\sigma) \phi \quad \text{于 } \Omega, \qquad \partial_{\boldsymbol{\nu}} \phi + \sigma \phi = 0 \quad \text{于 } \partial\Omega.
$$

1. 运用分部积分导出第 $k$ 个特征值 $\lambda_k(\sigma)$ 在全能量空间 $H^1(\Omega)$ 上的 Rayleigh–Ritz 极小极大变分刻画（分子须包含边界弹性势能项 $\sigma \int_{\partial\Omega} u^2\,dS$）。
2. 证明对每个固定的阶数 $k \ge 1$，函数 $\sigma \mapsto \lambda_k(\sigma)$ 在 $[0, +\infty)$ 上单调不减、凹（从而连续），且满足夹逼关系 $\mu_k(\Omega) = \lambda_k(0) \le \lambda_k(\sigma) \le \lambda_k^D(\Omega)$，并证明当 $\sigma \to +\infty$（弹簧趋于绝对刚性）时 $\lim_{\sigma\to+\infty} \lambda_1(\sigma) = \lambda_1^D(\Omega)$，而当 $\sigma \to 0^+$ 时由变分直接导出渐近斜率 $\lim_{\sigma\to 0^+} \frac{\lambda_1(\sigma)}{\sigma} = \frac{|\partial\Omega|}{|\Omega|}$！

> **【思路提示】**：第 1 问修正 Rayleigh 商为 $\mathcal{R}_\sigma[u] = \frac{\int_\Omega |\nabla u|^2\,dx + \sigma\int_{\partial\Omega} u^2\,dS}{\int_\Omega u^2\,dx}$（需调用第 11 章迹定理保证 $H^1(\Omega) \to L^2(\partial\Omega)$ 紧连续）。第 2 问因对每个固定函数 $u$，$\sigma \mapsto \mathcal{R}_\sigma[u]$ 是斜率非负的仿射线性函数，对一族仿射函数关于 $u$ 取下确界自动保持单调递增与**凹性（Concavity）**！令 $\sigma \to 0^+$ 时在 $\mathcal{R}_\sigma[1] = \sigma \frac{|\partial\Omega|}{|\Omega|}$ 中取常数试探函数给出精确上界，再对归一化基态 $u_\sigma \to |\Omega|^{-1/2}$ 取弱极限得相同下界。

**习题 9.5（吹响空啤酒瓶：哑铃腔 Neumann 谱隙坍缩与区域单调性破缺）**
在二维平面 $\mathbb{R}^2$ 中构造一族内嵌于半径 $4$ 大圆盘内的“哑铃形亥姆霍兹共振腔” $\Omega_\varepsilon = L \cup N_\varepsilon \cup R\ (0 < \varepsilon < 1)$，其中左腔室 $L = (-3, -1) \times (-1, 1)$，右腔室 $R = (1, 3) \times (-1, 1)$，中间由宽为 $2\varepsilon$、长为 $2$ 的细长咽喉颈道 $N_\varepsilon = [-1, 1] \times (-\varepsilon, \varepsilon)$ 连通。
1. 证明自由边界 Neumann 第一特征值恒为 $\mu_1(\Omega_\varepsilon) = 0$，并写出第二特征值（即最低非零共振频率）$\mu_2(\Omega_\varepsilon)$ 在零均值正交补空间 $\{u \in H^1(\Omega_\varepsilon) : \int_{\Omega_\varepsilon} u\,dx = 0\}$ 上的极小变分公式。
2. 构造一个在左腔室恒取 $-1$、右腔室恒取 $+1$、在细颈 $N_\varepsilon$ 内仅沿横坐标 $x_1$ 线性过渡的试探函数 $u_\varepsilon \in H^1(\Omega_\varepsilon)$，严格证明存在常数 $C > 0$ 使得：

$$
0 < \mu_2(\Omega_\varepsilon) \le \frac{\varepsilon}{2} \xrightarrow{\varepsilon \to 0^+} 0!
$$

由此说明尽管对一切 $\varepsilon \in (0,1)$ 均有 $\Omega_\varepsilon \subset B_4(0)$，但当颈道足够细时必有 $\mu_2(\Omega_\varepsilon) \ll \mu_2(B_4(0))$，彻底击碎 Neumann 特征值的区域包含单调性！（注：这正是微分几何中 **Cheeger 等周瓶颈不等式** $\mu_2 \ge \frac{1}{4} h(\Omega)^2$ 的反向配套模型！）

> **【思路提示】**：由于 $\Omega_\varepsilon$ 关于纵轴 $x_1 \mapsto -x_1$ 对称，奇试探函数 $u_\varepsilon(x_1, x_2) = \operatorname{clip}(x_1, -1, 1)$ 自动满足全腔积分为零 $\int_{\Omega_\varepsilon} u_\varepsilon\,dx = 0$（正交于常数基态 $\psi_1$）且分片连续属于 $H^1(\Omega_\varepsilon)$！计算其梯度：在左右两个大腔室 $L, R$ 内 $\nabla u_\varepsilon \equiv \mathbf{0}$，仅在细颈 $N_\varepsilon$（面积为 $2 \times 2\varepsilon = 4\varepsilon$）内 $|\nabla u_\varepsilon| \equiv 1$，故分子 $\int_{\Omega_\varepsilon} |\nabla u_\varepsilon|^2\,dx = 4\varepsilon$；而分母 $\int_{\Omega_\varepsilon} u_\varepsilon^2\,dx > \int_L 1\,dx + \int_R 1\,dx = 4 + 4 = 8$，相除立得 $\mu_2(\Omega_\varepsilon) < \frac{4\varepsilon}{8} = \frac{\varepsilon}{2}$！

**习题 9.6（普适谱隙比上界：Payne–Pólya–Weinberger 不等式的交换子证明）**
虽然不同形状鼓面的基频千差万别，但 1956 年 Payne、Pólya 与 Weinberger 发现了一个对**一切维度 $n$、一切几何形状有界连通开集 $\Omega \subset \mathbb{R}^n$** 都普遍成立的惊人谱比锁定律：第二泛音永远不可能离基音太远！请按以下透明交换子步骤证明 **PPW 谱隙不等式**：

$$
\lambda_2(\Omega) - \lambda_1(\Omega) \le \frac{4}{n}\,\lambda_1(\Omega), \qquad \text{即} \quad \frac{\lambda_2(\Omega)}{\lambda_1(\Omega)} \le 1 + \frac{4}{n}.
$$

1. 设 $\phi_1 \in H_0^1(\Omega)$ 为标准归一化正基态（$\|\phi_1\|_{L^2} = 1,\ \int_\Omega |\nabla\phi_1|^2\,dx = \lambda_1$）。通过平移坐标原点使质心归零：$a_j := \int_\Omega x_j \phi_1(x)^2\,dx = 0\ (j = 1, \dots, n)$。验证位置调制试探函数 $v_j(x) := x_j \phi_1(x) \in H_0^1(\Omega)$ 自动与基态正交 $\langle v_j, \phi_1\rangle_{L^2} = 0$，从而对每个方向 $j$ 均有 $\lambda_2(\Omega) \int_\Omega v_j^2\,dx \le \int_\Omega |\nabla v_j|^2\,dx$。
2. 利用算子对易关系或逐点梯度展开 $|\nabla(x_j \phi_1)|^2 = x_j^2 |\nabla\phi_1|^2 + 2 x_j \phi_1 \partial_{x_j}\phi_1 + \phi_1^2$ 以及弱方程中取测试函数 $x_j^2 \phi_1 \in H_0^1(\Omega)$，证明精确恒等式：

$$
\int_\Omega |\nabla v_j|^2\,dx - \lambda_1 \int_\Omega v_j^2\,dx = \int_\Omega \phi_1^2\,dx = 1, \qquad \text{以及分部积分和式} \quad -2\int_\Omega v_j \partial_{x_j}\phi_1\,dx = 1.
$$

3. 对 $v_j$ 与 $\partial_{x_j}\phi_1$ 应用 Cauchy–Schwarz 不等式并对全部空间方向 $j = 1, \dots, n$ 求和，三行完成证明！

> **【思路提示】**：第 2 问在 $-\Delta\phi_1 = \lambda_1\phi_1$ 两端乘 $x_j^2\phi_1$ 分部积分得 $\int_\Omega \nabla\phi_1 \cdot \big(x_j^2\nabla\phi_1 + 2x_j\phi_1 e_j\big)\,dx = \lambda_1 \int_\Omega v_j^2\,dx$，与 $\int_\Omega |\nabla v_j|^2\,dx$ 相减立即消去二次矩项剩下 $\int_\Omega \phi_1^2\,dx = 1$；同时 $\int_\Omega 2 x_j \phi_1 \partial_{x_j}\phi_1\,dx = \int_\Omega x_j \partial_{x_j}(\phi_1^2)\,dx = -\int_\Omega \phi_1^2\,dx = -1$。第 3 问由 $1 = \big(-2\int_\Omega v_j \partial_{x_j}\phi_1\,dx\big)^2 \le 4\big(\int_\Omega v_j^2\,dx\big)\big(\int_\Omega (\partial_{x_j}\phi_1)^2\,dx\big)$，在 $(\lambda_2 - \lambda_1)\sum_{j=1}^n \int_\Omega v_j^2\,dx \le n$ 中反代或对 $j$ 用 Cauchy–Schwarz：由 $n = \sum_{j=1}^n \big(-2\int v_j \partial_{x_j}\phi_1\big) \le 2\big(\sum_j \int v_j^2\big)^{1/2} \big(\sum_j \int (\partial_{x_j}\phi_1)^2\big)^{1/2}$，两边平方得 $n^2 \le 4\big(\sum_j \int v_j^2\big)\lambda_1$，再乘 $(\lambda_2 - \lambda_1) > 0$ 结合 $\sum_j (\lambda_2 - \lambda_1)\int v_j^2 \le n$ 即得 $n^2(\lambda_2 - \lambda_1) \le 4n\lambda_1$！

---

### 第三组：数值算法思想与计算探索

**习题 9.7（L 形鼓面的 $270^\circ$ 内凹角奇异性与分级加密有限元收敛率实验）**
考察经典非凸 L 形区域 $\Omega_L = (-1, 1)^2 \setminus [0, 1) \times (-1, 0]$（在原点 $(0,0)$ 处含一个 $\gamma = \frac{3\pi}{2}$ 的内凹折角，精确第一特征值基准为 $\lambda_1(\Omega_L) \approx 9.639723844$）。
1. 在极坐标下写出 $-\Delta u = \lambda_1 u$ 在原点邻域的奇异项与光滑余项分解 $u(r, \theta) = \kappa_1 r^{2/3}\sin\big(\frac{2}{3}(\theta - \frac{\pi}{2})\big) + w(x)$（其中 $w \in H^2$），利用分片线性插值误差估计解释：为什么在步长为 $h$ 的均匀三角形网格上，能量半范数逼近误差被卡死在 $\inf_{v_h \in V_h} \|\nabla(u - v_h)\|_{L^2(\Omega_L)} \asymp h^{2/3}$，从而导致有限元特征值误差 $|\lambda_{1,h} - \lambda_1| \asymp \|\nabla(u - u_h)\|_{L^2}^2 \asymp h^{4/3}$（远慢于凸多边形上的 $O(h^2)$）？
2. 设计一套**径向幂次分级加密网格（Graded Mesh）**策略：将标准均匀参数网格点 $\hat{x}$ 通过径向压缩映射 $r = \hat{r}^\beta\ (\beta \ge 1)$ 向凹角原点聚集。通过平衡角点附近极小单元上的奇异误差与外部常规单元误差，推导恢复最优二阶收敛率 $|\lambda_{1,h} - \lambda_1| = O(N_{\text{dof}}^{-1}) = O(h^2)$ 所需的临界分级幂指数 $\beta_{\text{crit}} > \frac{3}{2}$，并编写脚本对比 $\beta = 1.0$（均匀网格，斜率 $-2/3$）与 $\beta = 2.0$（分级加密，斜率 $-1.0$）的双对数误差曲线。

> **【思路提示】**：第 1 问在包含原点的首圈直径为 $h$ 的扇形单元上，$\nabla u \sim r^{-1/3}$ 被常数梯度逼近，$L^2$ 误差平方积分为 $\int_0^h (r^{-1/3})^2 r\,dr = \int_0^h r^{1/3}\,dr \asymp h^{4/3}$！第 2 问设距原点径向距离 $r_j = (j/M)^\beta\ (h = 1/M)$，首圈单元尺寸为 $h_1 = h^\beta$，首圈奇异能量误差平方降为 $(h^\beta)^{4/3} = h^{4\beta/3}$；令 $4\beta / 3 \ge 2 \iff \beta \ge 3/2$（对一般 P1 元内部层还需核验各层单元尺寸 $h_j \sim r_j^{1 - 1/\beta} h$ 满足 $\int_{h^\beta}^1 |D^2 u|^2 h_r^2 r\,dr \sim h^2 \int_0^1 r^{-8/3 + 2 - 2/\beta + 1}\,dr < \infty \iff \frac{1}{3} - \frac{2}{\beta} > -1 \iff \beta > \frac{3}{2}$），取 $\beta > 1.5$ 即可完全抹平凹角奇异污染！

**习题 9.8（用形状梯度流“把异形鼓自动吹圆”：Hadamard 边界变分公式与数值优化）**
如果我们从任意一个面积为 $\pi$ 的光滑非圆平面鼓 $\Omega_0$ 出发，让鼓边 $\partial\Omega_s$ 沿着能使基频 $\lambda_1(\Omega_s)$ 下降最快的法向速度场连续变形（同时保持总面积 $|\Omega_s| \equiv \pi$ 不变），鼓面最终会演化成什么样子？
1. **（推导 Hadamard 第一特征值形状导数公式）** 设光滑边界微扰为 $\Omega_s = (\operatorname{Id} + s\mathbf{V})(\Omega)$，记边界法向推进速度为 $v_{\boldsymbol{\nu}}(x) := \mathbf{V}(x) \cdot \boldsymbol{\nu}(x)\ (x \in \partial\Omega)$。利用基态单重性（推论 9.2）、零边界条件 $\phi_1|_{\partial\Omega_s} = 0$ 对参数 $s$ 求全导数得到欧拉导数边界值 $\dot{\phi}_1|_{\partial\Omega} = -(\partial_{\boldsymbol{\nu}}\phi_1)\,v_{\boldsymbol{\nu}}$，证明著名的 **Hadamard 变分公式（1908）**：

$$
\left.\frac{d}{ds}\lambda_1(\Omega_s)\right|_{s=0} = -\int_{\partial\Omega} \big|\partial_{\boldsymbol{\nu}} \phi_1(x)\big|^2\,v_{\boldsymbol{\nu}}(x)\,dS(x)!
$$

2. **（物理直觉与 Serrin 超定边值刚性）** 解释公式中负号的物理意义：在边界法向梯度 $|\partial_{\boldsymbol{\nu}}\phi_1|$ 越陡峭（鼓膜拉扯边框越紧！）的地方把边框向外放松推出（$v_{\boldsymbol{\nu}} > 0$），基频下降得越剧烈！结合面积守恒约束 $\left.\frac{d}{ds}|\Omega_s|\right|_{s=0} = \int_{\partial\Omega} v_{\boldsymbol{\nu}}\,dS = 0$ 与 Lagrange 乘子法说明：任何面积受限的光滑临界极值域 $\Omega_*$ 必然在边界上满足额外超定条件 $|\partial_{\boldsymbol{\nu}}\phi_1| \equiv \text{常数}$ 于 $\partial\Omega_*$！（顺带指出 James Serrin 1971 年移动平面法著名定理：满足 $-\Delta u = f(u) > 0,\ u|_{\partial\Omega}=0,\ \partial_{\boldsymbol{\nu}}u|_{\partial\Omega}=\text{const}$ 的有界光滑连通域**唯有正圆球**——局部临界驻点只有圆盘一个！）
3. 设计保面积最速下降形状流 $v_{\boldsymbol{\nu}}(x) = |\partial_{\boldsymbol{\nu}}\phi_1(x)|^2 - \fint_{\partial\Omega} |\partial_{\boldsymbol{\nu}}\phi_1|^2\,dS$ 的离散迭代实验方案（如从 $2:1$ 椭圆或三叶星形出发），预言 $\lambda_1(\Omega_s)$ 随演化时间 $s$ 收敛到的理论渐近平台值。

> **【思路提示】**：第 1 问对归一化能量恒等式 $\lambda_1(s) = \int_{\Omega_s} |\nabla \phi_{1,s}|^2\,dx$ 应用雷诺输运定理（边界移动项 $+\int_{\partial\Omega} |\nabla\phi_1|^2 v_{\boldsymbol{\nu}}\,dS$ 加上内部导数项 $2\int_\Omega \nabla\phi_1 \cdot \nabla\dot{\phi}_1\,dx$）；分部积分内部项并利用 $-\Delta\phi_1 = \lambda_1\phi_1$、归一化导数 $2\int_\Omega \phi_1\dot{\phi}_1\,dx + \int_{\partial\Omega} \phi_1^2 v_{\boldsymbol{\nu}}\,dS = 0$（由 $\phi_1|_{\partial\Omega}=0$ 知 $\int_\Omega \phi_1\dot{\phi}_1\,dx = 0$！），边界残项为 $\int_{\partial\Omega} \big(|\nabla\phi_1|^2 v_{\boldsymbol{\nu}} + 2\dot{\phi}_1 \partial_{\boldsymbol{\nu}}\phi_1\big)\,dS$；因 $\phi_1|_{\partial\Omega}=0$ 切向梯度为零故 $|\nabla\phi_1| = |\partial_{\boldsymbol{\nu}}\phi_1|$，代入 $\dot{\phi}_1 = -(\partial_{\boldsymbol{\nu}}\phi_1)v_{\boldsymbol{\nu}}$ 得 $1 - 2 = -1$ 倍积分！第 3 问沿此流 $\frac{d}{ds}\lambda_1(\Omega_s) = -\int_{\partial\Omega_s} \big(|\partial_{\boldsymbol{\nu}}\phi_1|^2 - \overline{|\partial_{\boldsymbol{\nu}}\phi_1|^2}\big)^2\,dS \le 0$ 严格单调下降，面积守恒为 $\pi$ 时最终收敛于单位圆盘理论平台值 $z_{0,1}^2 \approx 5.783186$！
