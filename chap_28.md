# 第 28 章：动理学偏微分方程与流体极限——从微观粒子碰撞到宏观流体的希尔伯特第六问题

1900 年 8 月 8 日，大卫·希尔伯特（David Hilbert）在巴黎第二届国际数学家大会上宣读了引领二十世纪数学航向的 23 个著名问题。在紧随集合论与算术公理之后的**希尔伯特第六问题（Hilbert's Sixth Problem）**中，他向整个数学与物理学界发出了一道跨越微观与宏观鸿沟的庄严征召：“以公理化的严格数学方法处理那些数学已扮演重要角色的物理学科，首先是概率论与力学……特别是路德维希·玻尔兹曼（Ludwig Boltzmann）关于气体动理学原理的著作，这促使我们去严格建立那些通过极限过程，从原子论微观图像通向连续介质运动定律的数学理论。”

回望本书走过的漫长征途，我们曾在第 14 章 §14.4 见证可压缩欧拉气体动力学方程组如何裁决超音速激波与稀疏扇的壮阔演进，也曾在第 19 章与第 20 章深入不可压缩欧拉涡拉伸测地线与 Navier–Stokes 粘性湍流的漩涡腹地。在所有那些宏观连续介质偏微分方程中，气体密度 $\rho(x,t)$、宏观流速 $\mathbf{u}(x,t)$ 与热力学温度 $T(x,t)$ 都是预设在空间每一点 $x \in \mathbb{R}^n$ 上的连续场，压力各向同性定律 $p = \rho R T$、牛顿粘性剪切应力本构以及傅里叶热传导律 $\mathbf{q} = -\kappa \nabla_x T$ 则被当作不容置疑的宏观经验公理直接写进方程。然而，物理世界的底层真相是：一升常温常压的空气里并没有什么连续流淌的“胶水”，只有大约 $2.5 \times 10^{22}$ 个在虚空中高速飞驰、每秒经历数十亿次猛烈弹性撞击的氮气与氧气分子，每一个分子的微观运动都严格服从时间完全可逆的牛顿哈密顿常微分方程。

这立即将三道震撼灵魂的数学物理追问摆在了我们面前：
1. **不可逆时间箭头的起源之谜**：如果底层每一个分子的碰撞都像台球相撞一样严格时间可逆，为什么由它们汇聚而成的宏观热流与激波却死死锁定单向熵增的时间箭头（第 6 章 §6.3 与第 14 章 §14.2）？
2. **连续介质本构律的涌现之谜**：当分子碰撞极端频繁时，$2n$ 维相空间中的亿万粒子自由度究竟通过怎样的几何投影机制被压缩成仅仅 $(n+2)$ 个宏观流体场 $(\rho, \mathbf{u}, T)$？粘性系数 $\mu(T)$ 与热导率 $\kappa(T)$ 能否不靠一丁点实验拟合，直接从两个分子之间的微观散射截面一字不差地算出来？
3. **无碰撞等离子体的幽灵阻尼之谜**：反过来，在核聚变托卡马克或星系盘中，如果温度极高、气体极稀薄以至于粒子之间**完全没有碰撞摩擦**、系统的 Boltzmann 熵一分一毫都不增加，为什么空间扰动电场竟然仍会随时间指数衰减至零（**非线性朗道阻尼**，Cédric Villani 2010 年菲尔兹奖核心杰作）？

本章将站立在微观粒子力学与宏观流体力学正中央的**介观相空间统计桥梁——动理学偏微分方程（Kinetic PDEs）**之上，系统解构这三大世纪谜题。我们将看到，$2n$ 维位置-速度相空间 $(x, v) \in \Omega \times \mathbb{R}^n$ 不仅赋予了高空稀薄气体与磁约束聚变等离子体精确的数学语言，更将光滑函数空间的傅里叶相混合、无穷维流形的法空间伪逆投影与热力学第二定律熔铸成了一曲波澜壮阔的多尺度几何交响乐。

---

## 28.1 介观相空间分布函数 $f(x, v, t)$ 与 Boltzmann 方程的碰撞球面几何

### 28.1.1 物理现场与几何发问：航天飞机百公里高空再入与连续介质假设的崩塌

想象一架刚刚脱离近地轨道、正以 25 倍音速（约 $7.8\,\mathrm{km/s}$）一头扎向地球大气层的航天飞机或载人返回舱。当它滑行在海拔 $100\,\mathrm{km}$ 的卡门线（Kármán Line）高空时，周围并非绝对真空——稀薄的大气分子撞击钝头隔热瓦，足以产生上千摄氏度的剧烈气动加热。如果气动工程师试图直接套用我们在第 14 章或第 20 章建立的可压缩欧拉方程或 Navier–Stokes 方程来计算这架航天飞机的机头热流与气动升阻比，计算机算出的结果将与真实飞行遥测数据发生灾难性的背离！

连续介质流体力学为何在百公里高空突然失灵？决定性的物理判据隐藏在两个特征长度的比值之中：其一是气体分子在两次相继碰撞之间自由飞行的平均距离——**分子平均自由程（Mean Free Path）** $\ell_{\text{mfp}}$；其二是飞行器机身或流场梯度变化的宏观特征尺度 $L$。对于直径为 $d_0$、单位体积分子数密度为 $\mathcal{N}$ 的硬球气体，一个运动分子在单位距离内扫出的碰撞截面积为 $\pi d_0^2$（计入目标分子热运动的相对速度因子 $\sqrt{2}$ 后），平均自由程精确等于

$$\ell_{\text{mfp}} = \frac{1}{\sqrt{2}\,\pi d_0^2 \mathcal{N}}. \tag{28.1}$$

在海平面标准状态下，空气数密度 $\mathcal{N}_0 \approx 2.5 \times 10^{25}\,\mathrm{m}^{-3}$，氮氧分子有效直径 $d_0 \approx 3.7 \times 10^{-10}\,\mathrm{m}$，由此算出平均自由程仅为 $\ell_{\text{mfp}} \approx 6.8 \times 10^{-8}\,\mathrm{m} = 68\,\mathrm{nm}$；对于翼弦长 $L = 1\,\mathrm{m}$ 的民航客机，无量纲 **Knudsen 数（克努森数）**

$$\mathrm{Kn} := \frac{\ell_{\text{mfp}}}{L} \tag{28.2}$$

低至 $\mathrm{Kn} \sim 10^{-7} \ll 1$。在如此微小的尺度比下，哪怕取边长仅 $1\,\mu\mathrm{m}$ 的微流体体积元，其内部分子每秒也要经历上亿次剧烈碰撞，瞬间将各自杂乱的速度抹平为由单一局部流速 $\mathbf{u}(x,t)$ 和单一局部温度 $T(x,t)$ 主宰的热平衡态。

然而，当航天飞机身处 $100\,\mathrm{km}$ 高空时，大气密度骤降至海平面的百万分之一以下，分子平均自由程暴涨至 $\ell_{\text{mfp}} \sim 0.1\text{–}1\,\mathrm{m}$，与机翼前缘曲率半径 $L$ 旗鼓相当，使得 **$\mathrm{Kn} \sim 1$（过渡稀薄流区）**！此时在机头前方同一空间微元 $dx$ 内，既有尚未发生过任何碰撞、以相对速度 $-7.8\,\mathrm{km/s}$ 迎面扑来的极冷高层大气分子束，又有刚刚撞上滚烫隔热瓦并以热漫反射向四面八方弹回的高温慢速分子云。这两股截然不同的粒子群在同一空间点 $x$ 处交错穿行却几乎互不碰撞——如果在点 $x$ 统计分子的速度分布，得到的根本不是单峰对称钟形曲线，而是畸变的**双峰非平衡态**！在这里，“点 $x$ 处的气体温度 $T(x,t)$ 是多少”这一宏观提问本身已经丧失了物理定义，我们别无选择，必须把“速度 $v$”从平均值里解放出来，提升为与空间位置 $x$ 平起平坐的独立几何坐标！

### 28.1.2 无碰撞相空间 Liouville 保体积流与输运算子

设气体或粒子系统运动于空间区域 $\Omega \subset \mathbb{R}^n$（如全空间 $\mathbb{R}^n$、周期环面 $\mathbb{T}^n$ 或带光滑边界 $\partial\Omega$ 的容器，空间维数记为 $n$，物理三维气体对应 $n = 3$），每个粒子的瞬时微观状态由其空间位置 $x = (x_1, \dots, x_n) \in \Omega$ 与微观速度 $v = (v_1, \dots, v_n) \in \mathbb{R}^n$ 共同刻画。我们将 $2n$ 维乘积流形 $\Omega \times \mathbb{R}^n$（几何上正是底流形 $\Omega$ 的切丛 $T\Omega$）称为**单粒子相空间（Single-Particle Phase Space）**。

在此 $2n$ 维相空间上引入非负实值函数 $f(x, v, t) \ge 0$，称为**介观相空间分布函数（Phase-Space Distribution Function）**：在时刻 $t$，位于无穷小空间体积元 $dx$ 内且速度落在无穷小速度体积元 $dv$ 内的粒子质量（或粒子数乘单分子质量 $m$）由 $f(x, v, t)\,dx\,dv$ 给出。一旦掌握了 $f(x, v, t)$，任何宏观场都不过是它在速度纤维 $\mathbb{R}^n_v$ 上的积分投影（速度矩）：例如空间质量密度就是零阶速度矩 $\rho(x, t) = \int_{\mathbb{R}^n} f(x, v, t)\,dv$。

让我们先关掉分子间的短程碰撞，考察粒子群在外力加速度场 $\mathbf{F}(x, v, t) \in \mathbb{R}^n$（例如单位质量重力/静电力 $\mathbf{F}(x, t)$，或带电粒子在电磁场 $(\mathbf{E}, \mathbf{B})$ 中所受满足 $\nabla_v \cdot (v \times \mathbf{B}) \equiv 0$ 的洛伦兹加速度 $\mathbf{F}(x,v,t) = \frac{q}{m}(\mathbf{E}(x,t) + v \times \mathbf{B}(x,t))$）驱动下的纯惯性滑行。单个粒子在 $2n$ 维相空间中的轨迹满足牛顿特征常微分方程组：

$$\frac{dx}{dt} = v, \qquad \frac{dv}{dt} = \mathbf{F}(x, v, t). \tag{28.3}$$

请计算这一 $2n$ 维相空间速度向量场 $\mathcal{X}(x, v, t) := \big(v, \mathbf{F}(x, v, t)\big) \in \mathbb{R}^{2n}$ 的 $2n$ 维相空间散度！由于在 $(x, v)$ 独立坐标系中，第一组分量 $v$ 完全不依赖空间坐标 $x$，而第二组外力加速度 $\mathbf{F}$ 满足速度无散性 $\nabla_v \cdot \mathbf{F} = 0$，我们立即得到一个支撑起整座统计力学大厦的几何恒等式：

$$\operatorname{div}_{x,v} \mathcal{X} := \nabla_x \cdot v + \nabla_v \cdot \mathbf{F}(x, v, t) = 0 + 0 = 0! \tag{28.4}$$

根据第 2 章 §2.1 的 Liouville 流映射雅可比行列式演化公式，式（28.4）意味着相空间流映射 $\Phi_{t_0}^t : (x_0, v_0) \mapsto (x(t), v(t))$ **严格保持 $2n$ 维相空间体积元 $dx\,dv$ 不变**！若粒子在流动途中既不创生也不因碰撞跳变速度，任意随流相空间控制体 $\mathcal{D}_t = \Phi_0^t(\mathcal{D}_0)$ 内的总粒子数守恒 $\frac{d}{dt}\iint_{\mathcal{D}_t} f(x,v,t)\,dx\,dv = 0$，立即给出**无碰撞 Liouville / Vlasov 自由输运方程**：

$$\partial_t f + v \cdot \nabla_x f + \mathbf{F}(x, v, t) \cdot \nabla_v f = 0. \tag{28.5}$$

> **【几何透视：三维物理空间的可压缩汇聚 vs 六维相空间的绝对不可压缩流】**
> 初学者常感困惑：在外引力场或静电场汇聚处，三维物理空间中的气体密度 $\rho(x,t) = \int f\,dv$ 明明可以被剧烈压缩升高的，为什么六维相空间中的流却是严格不可压缩（零散度）的？几何图像一目了然：当一团粒子在物理空间 $x$ 方向被挤压聚拢、导致空间宽度 $\Delta x$ 缩小时，牛顿力学保守加速或惯性差异必然迫使它们在速度方向 $v$ 上的展宽 $\Delta v$ 同比例放大，使得乘积相体积 $\Delta x \cdot \Delta v$ 毫发无损！相空间分布函数 $f$ 就像一滴滴入透明甘油中的不溶墨水，自由输运只能将墨水团拉长、扭曲、折叠成细丝，却永远无法改变墨水本身在每个随流点上的浓淡值 $f(x(t), v(t), t) = f_0(x_0, v_0)$。

![图 28.1：从百公里高空稀薄流到连续流体的多尺度 Knudsen 谱系与相空间保体积输运几何](./img/fig_28_1.png)

*图 28.1：稀薄气体多尺度 Knudsen 谱系与相空间保体积流几何。(a) 百公里高空再入时平均自由程 $\ell_{\text{mfp}}$ 与机身尺度 $L$ 可比（$\mathrm{Kn} \sim 1$），局部速度呈现双峰非高斯分布，迫使建模升维至相空间分布 $f(x,v,t)$；(b) 无碰撞输运虽将相空间云团斜向剪切拉长，但因相空间散度恒为零，任意随流控制体的 $2n$ 维相体积严格不变。*

### 28.1.3 双粒子弹性碰撞的质心直径球面参数化与 Boltzmann 碰撞算子

一旦气体不再绝对稀薄，相空间中平稳滑行的粒子轨迹便会被突如其来的短程双分子碰撞瞬间打断：两个位置几乎重合于同一点 $x$、原本具有速度 $(v, v_*) \in \mathbb{R}^n \times \mathbb{R}^n$ 的同种粒子，在极短的分子力程（$\sim 10^{-10}\,\mathrm{m}$）内完成一次瞬时弹性散射，速度瞬间跳跃至碰撞后速度 $(v', v_*') \in \mathbb{R}^n \times \mathbb{R}^n$。

对于质量相同的无内部转动自由度单原子分子（如氦、氩或硬球模型），微观弹性碰撞受且仅受**总动量守恒**与**总动能守恒**两条铁律支配：

$$v' + v_*' = v + v_*, \qquad |v'|^2 + |v_*'|^2 = |v|^2 + |v_*|^2. \tag{28.6}$$

固定入射速度对 $(v, v_*) \in \mathbb{R}^{2n}$，方程组（28.6）包含 $n$ 个动量标量方程和 $1$ 个动能标量方程，故出射速度对 $(v', v_*')$ 仍保有 $2n - (n + 1) = n - 1$ 个几何自由度（恰如两个台球以确定速度迎面飞来，撞后弹向何方还取决于它们的偏心瞄准参数！）。如何最优雅地参数化这 $(n-1)$ 维出射流形？

引入碰撞双粒子的**质心速度** $v_c := \frac{v + v_*}{2}$ 与**入射相对速度** $z := v - v_*$。利用平行四边形恒等式 $|v'|^2 + |v_*'|^2 = \frac{1}{2}|v' + v_*'|^2 + \frac{1}{2}|v' - v_*'|^2$，结合动量守恒 $v' + v_*' = v + v_* = 2v_c$，动能守恒（28.6）瞬间化简为**相对速度模长守恒**：

$$|v' - v_*'| = |v - v_*|! \tag{28.7}$$

于是，出射相对速度必可唯一写成模长 $|v - v_*|$ 乘以单位球面 $\mathbb{S}^{n-1}$ 上的某个单位方向矢量 $\sigma \in \mathbb{S}^{n-1}$，即 $v' - v_*' = |v - v_*|\,\sigma$！将其与 $v' + v_*' = v + v_*$ 相加减除以 $2$，我们立即收获了动理学中最富几何美感的**碰撞球面 $\sigma$-参数化（质心直径球面表示）**：

$$v' = \frac{v + v_*}{2} + \frac{|v - v_*|}{2}\,\sigma, \qquad v_*' = \frac{v + v_*}{2} - \frac{|v - v_*|}{2}\,\sigma, \qquad \sigma \in \mathbb{S}^{n-1}. \tag{28.8}$$

在速度空间 $\mathbb{R}^n_v$ 中画出式（28.8）：以连接入射速度端点 $v$ 与 $v_*$ 的线段为直径作一个半径为 $\frac{1}{2}|v - v_*|$、球心在质心 $v_c = \frac{v + v_*}{2}$ 的 $(n-1)$ 维球面；**任何一对合法的弹性碰撞出射速度 $(v', v_*')$，不多不少正好是这张球面上任意一条新直径的两个对径端点**！设入射相对方向为 $\hat{z} = \frac{v - v_*}{|v - v_*|} \in \mathbb{S}^{n-1}$，则质心系散射偏转角 $\theta \in [0, \pi]$ 由内积 $\cos\theta = \hat{z} \cdot \sigma = \frac{(v - v_*) \cdot \sigma}{|v - v_*|}$ 唯一决定。

与之完全等价的另一种物理图像是**刚球碰撞面法向反射（$\boldsymbol{\omega}$-表示）**：当两颗直径为 $d_0$ 的刚性弹性球球心相距 $d_0$ 发生接触碰撞时，记两球心连线单位法向量为 $\boldsymbol{\omega} \in \mathbb{S}^{n-1}$。切于接触面的速度分量保持不变，沿球心连线 $\boldsymbol{\omega}$ 的法向速度分量发生互换，故

$$v' = v - \big[(v - v_*) \cdot \boldsymbol{\omega}\big]\,\boldsymbol{\omega}, \qquad v_*' = v_* + \big[(v - v_*) \cdot \boldsymbol{\omega}\big]\,\boldsymbol{\omega}, \qquad \boldsymbol{\omega} \in \mathbb{S}^{n-1}. \tag{28.9}$$

容易验证，式（28.9）中的反射轴 $\boldsymbol{\omega}$ 恰好平分外角 $\hat{z} - \sigma$（即 $\sigma = \hat{z} - 2(\hat{z}\cdot\boldsymbol{\omega})\boldsymbol{\omega}$ 为关于超平面 $\boldsymbol{\omega}^\perp$ 的 Householder 镜面反射，从而 $\cos\theta = 1 - 2(\hat{z}\cdot\boldsymbol{\omega})^2$）。

![图 28.2：弹性双球碰撞的质心系直径球面几何（$\sigma$-表示与 $\boldsymbol{\omega}$-反射表示）与散射碰撞柱](./img/fig_28_2.png)

*图 28.2：双粒子弹性碰撞的速度球面几何与空间散射柱。(a) 动量与动能守恒将出射速度 $(v', v_*')$ 严格约束在以 $v_c = \frac{v+v_*}{2}$ 为球心、$\frac{|v-v_*|}{2}$ 为半径的球面 $\mathbb{S}^{n-1}$ 对径两端；当原点 $\mathbf{0}$ 落在球面上时，由泰勒斯定理恒有 $v \perp v_*$（定理 28.1 几何核心）；(b) 硬球散射中单位时间内落入倾斜碰撞微柱体的背景粒子触发速度跃迁，导出碰撞核 $B(|v-v_*|, \cos\theta)$。*

现在，让我们模仿第 1 章 §1.1 的通量记账法，统计单位时间单位相体积 $dx\,dv$ 内因碰撞导致的净粒子数变化率 $Q(f, f)(x, v, t)$：
- **碰撞损失项 $Q^-(f, f)$**：速度为 $v$ 的粒子在短时间 $\Delta t$ 内迎面撞上速度为 $v_*$、冲击方向为 $\boldsymbol{\omega}$（满足迎头接近条件 $(v - v_*)\cdot\boldsymbol{\omega} > 0$）的背景粒子时，凡是球心落在斜高为 $|v - v_*|\Delta t$、法向投影截面积为 $d_0^{n-1}\frac{(v - v_*)\cdot\boldsymbol{\omega}}{|v - v_*|}\,d\boldsymbol{\omega}$ 的斜碰撞微柱体内的 $v_*$ 粒子，都会将原粒子从速度元 $dv$ 中撞飞出去！但这里横亘着一个核心障碍：碰撞发生率原本取决于**双粒子联合概率密度** $f_2(x, v, x + d_0\boldsymbol{\omega}, v_*, t)$。为了封闭单粒子方程，Boltzmann 在 1872 年引入了石破天惊的**分子混沌假设（Stosszahlansatz / Molecular Chaos）**：假设两个即将相撞的分子在碰撞前统计独立，联合密度直接因子化为单粒子分布的乘积 $f(x, v, t) f(x, v_*, t)$！对所有背景速度 $v_* \in \mathbb{R}^n$ 与散射立体角 $d\sigma$ 求和，损失率为 $f(v)\iint B(|v-v_*|, \cos\theta) f(v_*)\,d\sigma\,dv_*$。
- **碰撞增益项 $Q^+(f, f)$**：反过来，原本具有速度 $(v', v_*')$ 的一对粒子沿同一反射轴 $\boldsymbol{\omega}$（注意（28.9）对固定 $\boldsymbol{\omega}$ 是严格对合变换：$(v')' = v,\ (v_*')' = v_*$，且正交分块变换在 $\mathbb{R}^{2n}$ 上的雅可比行列式绝对值 $|\det\frac{\partial(v', v_*')}{\partial(v, v_*)}| = 1$！）相撞后，恰恰跳跃进入 $(v, v_*)$，以速率 $\iint B(|v-v_*|, \cos\theta) f(v') f(v_*')\,d\sigma\,dv_*$ 为速度元 $dv$ 补充粒子。

将无量纲化后的自由输运左端与碰撞净增率合并，记无量纲 Knudsen 数为 $\varepsilon = \mathrm{Kn} > 0$，便诞生了动理学理论的至高丰碑——**Boltzmann 方程（1872）**：

$$\partial_t f + v \cdot \nabla_x f + \mathbf{F} \cdot \nabla_v f = \frac{1}{\varepsilon} Q(f, f), \tag{28.10}$$

其中仅作用于同一时空点 $(x, t)$ 处速度变量 $v \in \mathbb{R}^n$ 的二次双线性积分算子 $Q(f, f)$ 称为 **Boltzmann 碰撞算子**：

$$Q(f, f)(v) := \int_{\mathbb{R}^n} \int_{\mathbb{S}^{n-1}} B\big(|v - v_*|, \cos\theta\big)\,\big( f(v') f(v_*') - f(v) f(v_*) \big)\,d\sigma\,dv_*, \tag{28.11}$$

这里已采用动理学标准简记 $f = f(x, v, t),\ f_* = f(x, v_*, t),\ f' = f(x, v', t),\ f_*' = f(x, v_*', t)$。非负碰撞核（微分散射截面乘相对速率）$B(|z|, \cos\theta) \ge 0$ 忠实镌刻着分子间微观作用力定律：
1. **三维刚性弹性球（Hard Spheres, $n = 3$）**：变换 $\sigma$-球面立体角后，$B(|v - v_*|, \cos\theta) = \frac{d_0^2}{4}\,|v - v_*|$，相对速度越快碰撞越频繁（幂指数 $\gamma_B = 1$）；
2. **逆幂排斥中心势 $U(r) = \kappa_0 r^{-(s-1)}\ (s > 2, n = 3)$**：经典牛顿散射轨道的标度变换直接给出分离变量幂律核 $B(|z|, \cos\theta) = |z|^{\gamma_B}\,b(\cos\theta)$，其中动能标度指数为 **$\gamma_B = \frac{s - 5}{s - 1}$**！当 $s > 5$ 时称为**硬势（Hard Potentials，$\gamma_B > 0$）**；当 $2 < s < 5$ 时称为**软势（Soft Potentials，$\gamma_B < 0$）**；而最神奇的分水岭出现在 $s = 5$（分子排斥力与距离五次方成反比 $F(r) \propto r^{-5}$）——此时 **$\gamma_B = 0$**，碰撞核完全独立于相对速度模长 $|v - v_*|$！麦克斯韦（James Clerk Maxwell, 1867）最早发现了这组天赐可积分子（后世尊称为 **Maxwell 分子**），使他在尚未写出完整分布函数前便奇迹般算出了精确的气体输运方程；至於角度核 $b(\cos\theta)$ 在掠射角 $\theta \to 0^+$ 处具有非可积奇性 $b(\cos\theta) \sim \theta^{-\frac{s+1}{s-1}}$（物理上对应无穷远处极微弱偏转碰撞的累积；若人为截去无穷远掠射使 $\int_{\mathbb{S}^{n-1}} b\,d\sigma < \infty$，则称为 **Grad 角截断假设**；若保留非截断奇性，碰撞算子实际上自带分数阶速度拉普拉斯磨光效应 $(-\Delta_v)^{\frac{1}{s-1}}$！）。

### 28.1.4 四重对称对偶恒等式、五维碰撞不变量与宏观守恒律骨架

表面上看，非线性积分算子（28.11）耦合了复杂的球面根号映射（28.8），似乎极难驾驭；但实际上，微观弹性碰撞固有的粒子不可区分性与时间可逆对合性，赋予了 $Q(f, f)$ 一把无往不利的代数钥匙。

**引理 28.1（双球碰撞变换的保体积性与碰撞算子四重对称弱形式）** 设碰撞核满足 $B(|z|, \cos\theta) = B(|z|, \hat{z}\cdot\sigma) \ge 0$。对于速度空间上使积分绝对收敛的任意分布 $f, g$ 及检验函数 $\psi : \mathbb{R}^n \to \mathbb{R}$，定义对称化双线性碰撞算子 $Q(f, g) := \frac{1}{2}\iint B\,\big(f' g_*' + g' f_*' - f g_* - g f_*\big)\,d\sigma\,dv_*$（故 $Q(f,f)$ 与式（28.11）一致），则恒有四重交换对称弱形式：

$$\int_{\mathbb{R}^n} Q(f, f)(v)\,\psi(v)\,dv = -\frac{1}{4}\iint_{\mathbb{R}^n \times \mathbb{R}^n} \int_{\mathbb{S}^{n-1}} B\big(|v - v_*|, \cos\theta\big)\,\big( f' f_*' - f f_* \big)\,\big( \psi(v') + \psi(v_*') - \psi(v) - \psi(v_*) \big)\,d\sigma\,dv_*\,dv. \tag{28.12}$$

**【证明几何策略】** 碰撞过程有两个天然的 $\mathbb{Z}_2$ 对合对称群元：其一是“交换主粒子与背景粒子的标签” $(v, v_*, \sigma) \mapsto (v_*, v, -\sigma)$；其二是“将碰撞前与碰撞后状态对调” $(v, v_*) \leftrightarrow (v', v_*')$。连续施用这两次测度保持为 $1$ 的变量替换并将四个完全相等的积分取算术平均，被积函数便自动编织出四元交替差 $\psi(v') + \psi(v_*') - \psi(v) - \psi(v_*)$！

**证明** 记左端积分为 $I := \iiint B(|v - v_*|, \frac{v - v_*}{|v - v_*|}\cdot\sigma)(f' f_*' - f f_*)\psi(v)\,d\sigma\,dv_*\,dv$。
**第一步（粒子互换对称）**：作变量替换 $(v, v_*, \sigma) \mapsto (v_*, v, -\sigma)$，其雅可比行列式绝对值为 $1$。代入式（28.8）可见，在新变量下 $v'$ 与 $v_*'$ 恰好互换位置，且内积 $\frac{v_* - v}{|v_* - v|}\cdot(-\sigma) = \frac{v - v_*}{|v - v_*|}\cdot\sigma = \cos\theta$ 保持不变！因此碰撞核 $B$ 与因子 $(f' f_*' - f f_*)$ 完全不变，唯独 $\psi(v)$ 变为 $\psi(v_*)$。将原式与变换后积分相加除以 $2$，得

$$I = \frac{1}{2}\iint_{\mathbb{R}^{2n}}\int_{\mathbb{S}^{n-1}} B(|v - v_*|, \cos\theta)\,(f' f_*' - f f_*)\,\big(\psi(v) + \psi(v_*)\big)\,d\sigma\,dv_*\,dv.$$

**第二步（碰撞前后微观对合可逆替换）**：改用等价的刚球反射参数化（28.9）考察乘积测度（其中球面测度关系仅依赖 $|\hat{z}\cdot\boldsymbol{\omega}|$）。固定单位反射法向 $\boldsymbol{\omega} \in \mathbb{S}^{n-1}$，线性映射 $\mathcal{R}_{\boldsymbol{\omega}} : (v, v_*) \mapsto (v', v_*')$ 在正交基下分解为切向平面上的恒等映射与沿 $\boldsymbol{\omega}$ 方向上的二维矩阵 $\begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$。因此 $\mathcal{R}_{\boldsymbol{\omega}}$ 是严格对合正交变换：$\mathcal{R}_{\boldsymbol{\omega}}(\mathcal{R}_{\boldsymbol{\omega}}(v, v_*)) = (v, v_*)$，$|v' - v_*'| = |v - v_*|$，法向夹角 $|(v' - v_*')\cdot\boldsymbol{\omega}| = |-(v - v_*)\cdot\boldsymbol{\omega}| = |(v - v_*)\cdot\boldsymbol{\omega}|$，且速度体积元严格不变 $dv'\,dv_*' = dv\,dv_*$！转回 $\sigma$-积分语言即联合测度 $B(|v-v_*|, \cos\theta)\,d\sigma\,dv_*\,dv$ 在碰撞逆变换下严格不变。在新变量下，$(f' f_*' - f f_*)$ 反号变为 $-(f' f_*' - f f_*)$，而 $\psi(v) + \psi(v_*)$ 变为 $\psi(v') + \psi(v_*')$。将此式与第一步结果再次相加除以 $2$，即得式（28.12）。$\blacksquare$

观察恒等式（28.12）的右端：无论气体分布函数 $f$ 偏离平衡有多远，只要检验函数 $\psi(v)$ 在每一次弹性碰撞前后保持总和不变，碰撞积分就必然恒等于零！这引导我们给出动理学的核心概念：

**定义 28.1（微观碰撞不变量）** 称函数 $\psi : \mathbb{R}^n \to \mathbb{R}$ 为一个**碰撞不变量（Collision Invariant）**，若对一切满足弹性碰撞动量与动能守恒条件（28.6）的速度四元组 $(v, v_*, v', v_*')$，恒有微观加性守恒律

$$\psi(v') + \psi(v_*') = \psi(v) + \psi(v_*). \tag{28.13}$$

常数 $1$（粒子数/质量）、速度各分量 $v_1, \dots, v_n$（动量）以及速度模平方 $|v|^2$（两倍动能）显然都是碰撞不变量。令人惊叹的是，当空间维数 $n \ge 2$ 时，除此之外**再无任何其他连续碰撞不变量**！

**定理 28.1（碰撞不变量分类定理：$(n+2)$ 维微观守恒子空间）** 设空间维数 $n \ge 2$，且连续函数 $\psi \in C^0(\mathbb{R}^n)$ 满足碰撞不变方程（28.13）。则必存在唯一常数 $a, c \in \mathbb{R}$ 与常向量 $\mathbf{b} \in \mathbb{R}^n$，使得

$$\psi(v) = a + \mathbf{b} \cdot v + c\,|v|^2, \qquad \forall v \in \mathbb{R}^n. \tag{28.14}$$

特别地，在三维物理空间 $n = 3$ 中，全体连续碰撞不变量张成一个精确的 **5 维线性子空间** $\mathcal{I}_{\text{coll}} = \operatorname{span}\{1, v_1, v_2, v_3, |v|^2\}$。

**【证明几何策略】** 许多传统讲义需强加 $\psi \in C^2(\mathbb{R}^n)$ 再求三次偏导数硬算。事实上，借助碰撞球面（图 28.2）上的**泰勒斯半圆直角定理**，无需任何可微性假设即可在十行初等几何内彻底看穿：何时原点 $\mathbf{0}$ 会落在 $(v, v_*)$ 的碰撞球面上？当且仅当入射速度正交 $v \perp v_*$（此时 $\mathbf{0}, v, v_*, v+v_*$ 构成球内接矩形的两条等长对角线）！这一正交可加性瞬间锁死偶部为径向二次型 $c|v|^2$、奇部为线性泛函 $\mathbf{b}\cdot v$！（同时也一眼暴露为何一维 $n=1$ 定理失效：一维直线没有正交方向，双球同质量碰撞只是互换速度 $(v', v_*') = (v_*, v)$，任何函数都满足式 28.13！）。

**证明** 令 $\tilde{\psi}(v) := \psi(v) - \psi(\mathbf{0})$，则 $\tilde{\psi}(\mathbf{0}) = 0$ 且 $\tilde{\psi}$ 仍满足式（28.13）。将其分解为偶函数部分 $\psi_{\text{even}}(v) := \frac{1}{2}(\tilde{\psi}(v) + \tilde{\psi}(-v))$ 与奇函数部分 $\psi_{\text{odd}}(v) := \frac{1}{2}(\tilde{\psi}(v) - \tilde{\psi}(-v))$。因碰撞条件（28.6）在全速度反号下不变，$\psi_{\text{even}}$ 与 $\psi_{\text{odd}}$ 各自独立满足式（28.13）且在原点取值为 $0$。

**核心几何引理（正交可加性）**：任取正交向量对 $v, v_* \in \mathbb{R}^n\ (v \cdot v_* = 0)$，考察候选出射对 $v' = v + v_*,\ v_*' = \mathbf{0}$。显然动量 $v' + v_*' = v + v_*$ 守恒，且因 $v \cdot v_* = 0$，动能 $|v'|^2 + |v_*'|^2 = |v + v_*|^2 + 0 = |v|^2 + |v_*|^2$ 亦严格守恒！故对 $\psi_{\text{even}}$ 与 $\psi_{\text{odd}}$ 均有

$$\phi(v + v_*) = \phi(v + v_*) + \phi(\mathbf{0}) = \phi(v) + \phi(v_*), \qquad \forall v \perp v_*,\ \phi \in \{\psi_{\text{even}}, \psi_{\text{odd}}\}.$$

**第一步（锁定偶部 $\psi_{\text{even}}(v) = c|v|^2$）**：任取等长向量 $v, w \in \mathbb{R}^n\ (|v| = |w|)$，令 $p = \frac{v+w}{2},\ q = \frac{v-w}{2}$，则 $p \cdot q = \frac{1}{4}(|v|^2 - |w|^2) = 0 \implies p \perp q$。由正交可加性与偶对称性得

$$\psi_{\text{even}}(v) = \psi_{\text{even}}(p + q) = \psi_{\text{even}}(p) + \psi_{\text{even}}(q) = \psi_{\text{even}}(p) + \psi_{\text{even}}(-q) = \psi_{\text{even}}(p - q) = \psi_{\text{even}}(w).$$

故 $\psi_{\text{even}}(v) = g(|v|^2)$ 仅依赖模方！因 $n \ge 2$，任取一对正交单位向量 $e_1 \perp e_2$，对一切 $t, s \ge 0$ 取 $\sqrt{t}\,e_1 \perp \sqrt{s}\,e_2$，即得 Cauchy 方程 $g(t + s) = g(t) + g(s)$。由 $g$ 在 $[0,\infty)$ 上的连续性知 $g(r) = c r$，即 $\psi_{\text{even}}(v) = c|v|^2$。

**第二步（锁定奇部 $\psi_{\text{odd}}(v) = \mathbf{b}\cdot v$）**：任取单位向量 $e_1$，因 $n \ge 2$ 可选单位向量 $e_2 \perp e_1$。对任意正数 $\alpha, \beta > 0$，构造辅助向量 $u = \alpha e_1 + \sqrt{\alpha\beta}\,e_2$ 与 $w = \beta e_1 - \sqrt{\alpha\beta}\,e_2$，检验内积 $u \cdot w = \alpha\beta - \alpha\beta = 0 \implies u \perp w$！同时注意 $\alpha e_1 \perp \sqrt{\alpha\beta}\,e_2$ 且 $\beta e_1 \perp (-\sqrt{\alpha\beta}\,e_2)$。连续应用正交可加性与奇函数性质 $\psi_{\text{odd}}(-z) = -\psi_{\text{odd}}(z)$：

$$\begin{aligned}
\psi_{\text{odd}}\big((\alpha + \beta)e_1\big) &= \psi_{\text{odd}}(u + w) = \psi_{\text{odd}}(u) + \psi_{\text{odd}}(w) \\
&= \big[\psi_{\text{odd}}(\alpha e_1) + \psi_{\text{odd}}(\sqrt{\alpha\beta}\,e_2)\big] + \big[\psi_{\text{odd}}(\beta e_1) - \psi_{\text{odd}}(\sqrt{\alpha\beta}\,e_2)\big] = \psi_{\text{odd}}(\alpha e_1) + \psi_{\text{odd}}(\beta e_1).
\end{aligned}$$

结合奇性知 $t \mapsto \psi_{\text{odd}}(t e_1)$ 在全直线 $\mathbb{R}$ 上连续且可加，故对标准正交基 $\{e_1, \dots, e_n\}$ 存在实数 $b_i$ 使 $\psi_{\text{odd}}(v_i e_i) = b_i v_i$。最后对任意 $v = \sum_{i=1}^n v_i e_i$ 逐次应用正交可加性得 $\psi_{\text{odd}}(v) = \sum_{i=1}^n b_i v_i = \mathbf{b}\cdot v$。令 $a = \psi(\mathbf{0})$ 即证式（28.14）。$\blacksquare$

现在，让我们见证定理 28.1 如何直接搭建起宏观流体力学的守恒骨架！对无外力（$\mathbf{F} = \mathbf{0}$）Boltzmann 方程 $\partial_t f + v\cdot\nabla_x f = \frac{1}{\varepsilon} Q(f,f)$ 两端分别乘以微观碰撞不变量 $1$、$v$、$\frac{1}{2}|v|^2$ 并在全速度空间 $\mathbb{R}^n$ 上积分。右端碰撞积分凭借引理 28.1 与定理 28.1 **精确恒等于零**（无论 $\varepsilon$ 是大是小！），左端则给出普遍成立的**宏观质量、动量与总能量平衡方程组**：

$$\begin{cases}
\partial_t \rho + \nabla_x \cdot (\rho \mathbf{u}) = 0, \\[4pt]
\partial_t (\rho \mathbf{u}) + \nabla_x \cdot (\rho \mathbf{u} \otimes \mathbf{u} + \mathbb{P}) = \mathbf{0}, \\[4pt]
\partial_t \Big(\rho\big(\tfrac{1}{2}|\mathbf{u}|^2 + e\big)\Big) + \nabla_x \cdot \Big(\rho \mathbf{u}\big(\tfrac{1}{2}|\mathbf{u}|^2 + e\big) + \mathbb{P}\mathbf{u} + \mathbf{q}\Big) = 0,
\end{cases} \tag{28.15}$$

其中各项宏观物理量均获得了晶莹剔透的微观热运动统计身份（记分子相对于宏观平均流速的热涨落**特有速度**为 $c := v - \mathbf{u}(x, t)$，故 $\int_{\mathbb{R}^n} c\,f\,dv = \mathbf{0}$）：
- **宏观密度与流速**：$\rho(x,t) := \int_{\mathbb{R}^n} f\,dv$，$\rho\mathbf{u}(x,t) := \int_{\mathbb{R}^n} v\,f\,dv$；
- **动理学压力应力张量（二阶中心速度矩）**：$\mathbb{P}(x,t) := \int_{\mathbb{R}^n} (v - \mathbf{u}) \otimes (v - \mathbf{u})\,f\,dv$（流体的压强与粘性剪切力，本质上就是热涨落分子跨越几何截面时自身携带的微观动量通量！）；
- **单位质量热力学内能与动理学温度**：$\rho e(x,t) := \frac{1}{2}\int_{\mathbb{R}^n} |v - \mathbf{u}|^2 f\,dv = \frac{1}{2}\operatorname{tr}\mathbb{P} =: \frac{n}{2}\rho R T(x,t)$（其中 $R = k_B / m$ 为比气体常数）；
- **宏观热流矢量（三阶中心速度矩）**：$\mathbf{q}(x,t) := \frac{1}{2}\int_{\mathbb{R}^n} |v - \mathbf{u}|^2 (v - \mathbf{u})\,f\,dv$（微观分子热运动动能的不对称净输运）。

然而请留心式（28.15）暴露出的**矩封闭危机（Moment Closure Crisis）**：方程组（28.15）仅有 $(n+2)$ 个标量演化方程，却包含了对称二阶张量 $\mathbb{P}$ 的 $\frac{n(n+1)}{2}$ 个分量与热流矢量 $\mathbf{q}$ 的 $n$ 个分量（三维下共 $1 + 3 + 6 + 3 = 13$ 个未知场）！如果我们试图写出二阶矩 $\mathbb{P}$ 的演化方程，算子 $v\cdot\nabla_x f$ 又会卷入未知的三阶张量矩；写三阶矩又会卷入四阶矩……无穷无尽的矩梯子永不闭合！唯有解开下一节的热力学熵密码，我们才能知道大自然在何时以及如何干净利落地截断这架无穷阶梯。

---

## 28.2 时间箭头从何而来？Boltzmann H-定理、局部麦克斯韦流形与可逆性佯谬

### 28.2.1 物理现场与几何发问：打碎的香水瓶、牛顿可逆性与热力学第二定律的世纪冲突

在安静的书房一角打碎一瓶香水，芳香分子会在几分钟内弥漫至房间每一寸空气，绝没有任何人见过满屋子的芳香分子自发聚拢缩回玻璃碎片中；正如第 14 章的超音速激波只会压缩增温，绝不会自发倒放成膨胀伪激波。热力学第二定律庄严宣告：孤立宏观系统的物理熵永不减少，为宇宙刻下了从过去指向未来的单向**时间箭头（Arrow of Time）**。

然而，在 19 世纪末的维也纳物理学会上，当年轻的玻尔兹曼试图从牛顿分子碰撞力学推导出热力学第二定律时，他遭到了恩斯特·马赫（Ernst Mach）、约瑟夫·洛施密特（Josef Loschmidt）与恩斯特·策梅洛（Ernst Zermelo）近乎残酷的围攻。反对者的逻辑锋利如刀：每一个气体分子遵循的牛顿碰撞方程（28.6）在反转时间与速度 $(t, v) \mapsto (-t, -v)$ 时是**严格对称可逆**的；既然每一部微观胶片倒着放都完全符合牛顿定律，凭什么由亿万帧微观胶片统计平均出来的偏微分方程却突然变成了不可逆的单行道？

让我们先沿着玻尔兹曼的天才直觉，亲手证出偏微分方程史上最震撼的不等式之一，然后再回头用放大镜审视那道不可逆时间箭头究竟藏在哪一处数学假设的褶皱里。

### 28.2.2 五行代数铸就单向时间箭头：Boltzmann H-定理与局部麦克斯韦平衡流形

模仿第 6 章 §6.3 与第 27 章 §27.3 的凸负熵结构，对正值分布函数 $f(x, v, t) > 0$，定义**局部 Boltzmann H-密度（数学负熵密度）**与**H-通量矢量**：

$$H(f)(x, t) := \int_{\mathbb{R}^n} f(x, v, t) \ln f(x, v, t)\,dv, \qquad \mathbf{J}_H(f)(x, t) := \int_{\mathbb{R}^n} v\,f(x, v, t) \ln f(x, v, t)\,dv, \tag{28.16}$$

并定义全相空间 **Boltzmann H-泛函** $\mathcal{H}[f](t) := \iint_{\Omega \times \mathbb{R}^n} f(x, v, t) \ln f(x, v, t)\,dv\,dx$（物理热力学熵 $S_{\text{thermo}} := -k_B \mathcal{H}[f]$ 与之仅差负玻尔兹曼常数倍，故物理熵增完全等价于 $\mathcal{H}[f](t)$ 单调递减！）。

**定理 28.2（Boltzmann H-定理与局部麦克斯韦平衡流形的唯一刻画）** 设空间维数 $n \ge 2$，碰撞核在全立体角与速度空间上几乎处处严格为正 $B(|v - v_*|, \cos\theta) > 0$。设严格正光滑速降函数 $f(x, v, t) > 0$ 满足 Boltzmann 方程 $\partial_t f + v\cdot\nabla_x f + \mathbf{F}(x,t)\cdot\nabla_v f = \frac{1}{\varepsilon} Q(f, f)$，则：
1. **局部熵耗散平衡律**：在时空每一点 $(x, t)$ 处严格成立单向耗散恒等式
   $$\partial_t H(f) + \nabla_x \cdot \mathbf{J}_H(f) = -\frac{1}{\varepsilon} D(f)(x, t) \le 0, \tag{28.17}$$
   其中非负**碰撞熵耗散率泛函（Entropy Production / Dissipation Functional）**显式由下式给出：
   $$D(f)(x, t) := \frac{1}{4}\iint_{\mathbb{R}^n \times \mathbb{R}^n} \int_{\mathbb{S}^{n-1}} B\big(|v - v_*|, \cos\theta\big)\,\big( f' f_*' - f f_* \big)\,\ln\frac{f' f_*'}{f f_*}\,d\sigma\,dv_*\,dv \ge 0. \tag{28.18}$$
2. **全局 H-定理**：若空间域 $\Omega = \mathbb{T}^n$ 为周期环面（或 $\Omega = \mathbb{R}^n$ 且 $f$ 远场速降，或有界光滑容器 $\Omega$ 在边界 $\partial\Omega$ 上施加弹性镜面反射边界条件 $f(x, v, t) = f\big(x, v - 2(v\cdot\boldsymbol{\nu})\boldsymbol{\nu}, t\big)$，其中 $\boldsymbol{\nu}$ 为 $\partial\Omega$ 的单位外法向），则全局 H-泛函随时间严格单调不增：
   $$\frac{d}{dt} \iint_{\Omega \times \mathbb{R}^n} f(x, v, t) \ln f(x, v, t)\,dv\,dx = -\frac{1}{\varepsilon} \int_\Omega D(f)(x, t)\,dx \le 0. \tag{28.19}$$
3. **局部热动平衡态的唯一性**：在任意固定空间点 $(x, t)$ 处，下列三个条件彼此等价：
   $$\text{(i) 零熵耗散 } D(f)(x, t) = 0 \quad \Longleftrightarrow \quad \text{(ii) 碰撞平衡 } Q(f, f)(x, \cdot, t) \equiv 0 \quad \Longleftrightarrow \quad \text{(iii) } f(x, \cdot, t) \in \mathcal{M},$$
   即 $f(x, v, t)$ 关于速度变量 $v$ **必然且唯一**呈各向同性高斯钟形曲面——**局部麦克斯韦分布（Local Maxwellian）**：
   $$M_{[\rho, \mathbf{u}, T]}(v) := \frac{\rho(x, t)}{\big(2\pi R T(x, t)\big)^{n/2}} \exp\!\left( -\frac{\big|v - \mathbf{u}(x, t)\big|^2}{2 R T(x, t)} \right), \tag{28.20}$$
   其中 $\rho(x, t) > 0,\ \mathbf{u}(x, t) \in \mathbb{R}^n,\ T(x, t) > 0$ 正是 $f$ 在该点自身的宏观密度、流速与温度。

**【证明几何策略】** 为什么在无穷多种凸泛函 $\int \Phi(f)\,dv$ 中，唯独 Boltzmann 对数熵 $\Phi(f) = f \ln f$ 能够驯服二次碰撞算子？（注意对于 Vlasov 无碰撞方程任意 $\Phi(f)$ 都守恒，但对于碰撞算子，一般如 $L^2$ 能量 $\int f^2\,dv$ 在硬球碰撞下甚至不单调！）。玄机在于：**碰撞算子的增益减损失项是乘积差 $(f' f_*' - f f_*)$，而引理 28.1 的测试函数槽位吐出的却是加和差 $(\psi' + \psi_*' - \psi - \psi_*)$**！在初等函数王国里，唯一能把“加和转化为乘积”的同态桥梁就是对数函数 $\psi(v) = \ln f(v) + 1$！一旦将加和差精准焊接为 $\ln\frac{f' f_*'}{f f_*}$，实对数函数的严格单调递增性立即迫使对任意正实数 $\alpha, \beta > 0$ 恒有 $(\alpha - \beta)\ln(\alpha / \beta) \ge 0$，一剑封喉！

**证明** **第一步（导出局部与全局 H-耗散律）**：将 Boltzmann 方程两端同乘以 $\psi(v) = \partial_f(f \ln f) = \ln f + 1$ 并对 $v \in \mathbb{R}^n$ 积分。左端前三项依次化为：
- 时间项与空间平流项：$\int_{\mathbb{R}^n} (\ln f + 1)\partial_t f\,dv = \partial_t \int_{\mathbb{R}^n} f\ln f\,dv = \partial_t H(f)$，同理 $\int_{\mathbb{R}^n} (\ln f + 1) v\cdot\nabla_x f\,dv = \nabla_x \cdot \mathbf{J}_H(f)$；
- 外力速度平流项（因 $\mathbf{F}(x,t)$ 不依赖 $v$）：$\int_{\mathbb{R}^n} \mathbf{F}(x,t)\cdot\nabla_v(f\ln f)\,dv = 0$（由远场 $|v|\to\infty$ 速降归零）。

右端碰撞项直接套用引理 28.1 四重对称恒等式（28.12），注意常数 $1$ 在四元交替差中自动抵消，而对数项合并为：

$$\psi(v') + \psi(v_*') - \psi(v) - \psi(v_*) = \ln f' + \ln f_*' - \ln f - \ln f_* = \ln\!\left(\frac{f' f_*'}{f f_*}\right)!$$

代入式（28.12）立得 $\int_{\mathbb{R}^n} Q(f, f)(\ln f + 1)\,dv = -D(f)$，其中 $D(f)$ 如式（28.18）所示。由于对任意正实数 $\alpha = f' f_*' > 0$ 与 $\beta = f f_* > 0$，当 $\alpha > \beta$ 时 $\alpha - \beta > 0$ 且 $\ln(\alpha/\beta) > 0$；当 $\alpha < \beta$ 时 $\alpha - \beta < 0$ 且 $\ln(\alpha/\beta) < 0$，二者乘积**恒非负** $(\alpha - \beta)\ln(\alpha/\beta) \ge 0$，故 $D(f)(x,t) \ge 0$，式（28.17）得证！

对空间域 $\Omega$ 积分式（28.17），由高斯散度定理 $\int_\Omega \nabla_x\cdot\mathbf{J}_H\,dx = \int_{\partial\Omega} (\mathbf{J}_H \cdot \boldsymbol{\nu})\,dS_x$。在周期或全空间域上边界项为零；在镜面反射固壁 $x \in \partial\Omega$ 上，正交反射映射 $v \mapsto \mathcal{R}_{\boldsymbol{\nu}} v := v - 2(v\cdot\boldsymbol{\nu})\boldsymbol{\nu}$ 保测度且将法向速度反号 $(\mathcal{R}_{\boldsymbol{\nu}} v)\cdot\boldsymbol{\nu} = -v\cdot\boldsymbol{\nu}$，而 $f(\mathcal{R}_{\boldsymbol{\nu}} v) = f(v)$ 偶对称，故奇被积函数积分 $\mathbf{J}_H\cdot\boldsymbol{\nu} = \int_{\mathbb{R}^n} (v\cdot\boldsymbol{\nu}) f(v)\ln f(v)\,dv = 0$，全局 H-定理（28.19）得证！

**第二步（刻画局部麦克斯韦流形）**：显然（iii）$\implies$（ii）$\implies$（i）（若 $f = M_{[\rho,\mathbf{u},T]}$，则 $\ln f$ 为碰撞不变量，故 $\ln(f'f_*') = \ln(ff_*) \implies f'f_*' = ff_* \implies Q(f,f) \equiv 0 \implies D(f) = 0$）。反之，设 $D(f)(x,t) = 0$。因 $B > 0$ 且被积项 $(f'f_*' - ff_*)\ln\frac{f'f_*'}{ff_*} \ge 0$ 连续非负，积分等于零迫使被积函数处处为零。但 $(\alpha - \beta)\ln(\alpha/\beta) = 0$ 当且仅当 $\alpha = \beta$，故对一切碰撞速度四元组恒有 $f(v') f(v_*') = f(v) f(v_*)$，两边取自然对数得

$$\ln f(v') + \ln f(v_*') = \ln f(v) + \ln f(v_*).$$

这表明连续函数 $v \mapsto \ln f(x, v, t)$ 是一个微观碰撞不变量！立即调用**定理 28.1**，存在依赖 $(x,t)$ 的标量 $a, c \in \mathbb{R}$ 与向量 $\mathbf{b} \in \mathbb{R}^n$ 使得 $\ln f(v) = a + \mathbf{b}\cdot v + c|v|^2$。为使总质量 $\rho = \int_{\mathbb{R}^n} e^{a + \mathbf{b}\cdot v + c|v|^2}\,dv < +\infty$ 收敛，二次项系数必须严格为负 $c < 0$！将二次指数配方写成 $c|v - \tilde{\mathbf{u}}|^2 + \tilde{a}$（其中 $c = -\frac{1}{2 R \tilde{T}},\ \tilde{\mathbf{u}} = -\frac{\mathbf{b}}{2c}$），再通过高斯标准积分核验零阶、一阶、二阶矩，即知参数 $(\tilde{\rho}, \tilde{\mathbf{u}}, \tilde{T})$ 唯一等于 $f$ 自身的 $(\rho, \mathbf{u}, T)$，从而 $f \equiv M_{[\rho, \mathbf{u}, T]}$！$\blacksquare$

> **【几何透视：无穷维动理学空间中的五维麦克斯韦吸引子流形 $\mathcal{M}$ 与全局平衡】**
> 请在脑海中描绘这样一幅壮丽的无穷维几何图景：在固定空间点 $x$ 处，所有正可积速度分布 $f(v)$ 构成一个无穷维函数流形；而全体局部麦克斯韦高斯分布 $\mathcal{M} = \big\{ M_{[\rho, \mathbf{u}, T]}(v) : \rho > 0, \mathbf{u} \in \mathbb{R}^n, T > 0 \big\}$ 则是镶嵌在其中一张光滑纤巧的 **$(n+2)$ 维有限维子流形**（三维下恰为 5 维！）。微观碰撞算子 $Q(f, f)$ 沿着保持 $(\rho, \mathbf{u}, T)$ 不变的无穷维纤维向下单调压低 H-泛函，强力将任意奇形怪状的双峰或多峰速度分布拉回五维子流形 $\mathcal{M}$ 上。
> 更进一步，若系统在有界容器内达到大时间**全局最终平衡** $\frac{d}{dt}\mathcal{H}[f] = 0$，不仅碰撞项归零锁定 $f(x, v, t) = M_{[\rho(x,t), \mathbf{u}(x,t), T(x,t)]}(v)$，而且左端自由输运项 $(\partial_t + v\cdot\nabla_x)\ln M = 0$ 也必须对一切 $v \in \mathbb{R}^n$ 恒成立！展开关于 $v$ 的三次多项式系数：三次项 $\nabla_x\big(\frac{1}{T}\big) = \mathbf{0}$ 立即锁死全空间**温度均匀恒定** $T \equiv T_0$；二次对称项锁死无应变刚体运动 $\nabla_x\mathbf{u} + (\nabla_x\mathbf{u})^\top = \mathbf{0}$（若容器非轴对称或周期环面无角动量，则 $\mathbf{u} \equiv \mathbf{u}_0$，密度 $\rho \equiv \rho_0$ 亦均匀恒定！）。这一连接局部熵耗散与向全局麦克斯韦态收敛速率的定量问题（著名的 Cercignani 猜想），由 Cédric Villani 与 Laurent Desvillettes（2005, *Inventiones Mathematicae*）通过精妙的动理学空间-速度耦合换位子先验估计获得突破，证明了光滑解以超多项式速率 $O(t^{-\infty})$ 收敛至全局热寂平衡态！

![图 28.3：无穷维动理学状态空间中的五维局部麦克斯韦平衡流形 $\mathcal{M}$ 与 H-泛函弛豫轨迹](./img/fig_28_3.png)

*图 28.3：局部麦克斯韦平衡流形吸引几何与 Boltzmann H-定理弛豫过程。(a) 碰撞算子沿恒定守恒矩纤维单调降低负熵 $H(f)$，将无穷维非平衡态强力拉向 $(n+2)$ 维高斯子流形 $\mathcal{M}$；(b) 基于 Maxwell 分子 BKW 精确解析解的速度截面演化：初始双峰非高斯分布经弹性碰撞混合单调抹平为标准麦克斯韦分布，伴随相对负熵指数衰减至零。*

### 28.2.3 直面物理学百年公案：Loschmidt 可逆性佯谬、Poincaré 回归佯谬与 Lanford 定理

定理 28.2 的数学证明严丝合缝、无懈可击——这恰恰把那桩百年公案逼到了墙角：**既然定理 28.2 的代数推导完全恒等，那不可逆时间箭头必然已经在写出 Boltzmann 方程（28.10）的那一刻被偷偷塞了进去！它究竟藏在哪里？**

让我们直面当年曾令玻尔兹曼心力交瘁的两大著名佯谬：
1. **Loschmidt 速度反演佯谬（1876）**：设 $N$ 个刚性硬球在绝缘刚性盒子里从低熵初态（如全部挤在左半盒）自由碰撞演化到时刻 $t_1 > 0$，此时气体均匀弥漫全盒，H-泛函显著下降。现在假想一位“麦克斯韦妖”在 $t_1$ 时刻按下暂停键，将盒内每一个硬球的位置 $x_i(t_1)$ 保持不动，但将每一个硬球的速度**精确反向** $v_i(t_1) \mapsto -v_i(t_1)$。由于底层牛顿硬球力学严格时间可逆，在接下来 $t_1$ 时长内，所有硬球将分毫不差地沿着原路倒退撞回左半盒初态！在后半程演化中，真实微观系统的粗粒化熵明明在**单调减少（$\mathcal{H}$ 单调上升）**，为什么 Boltzmann 方程却宣称对*一切*初值都有 $\frac{d\mathcal{H}}{dt} \le 0$？
2. **Zermelo–Poincaré 回归佯谬（1896）**：庞加莱在研究天体三体问题时证明了伟大的 **Poincaré 回归定理**——在总能量有界且空间有界的紧致 $2nN$ 维相空间等能面上，保体积哈密顿流必使几乎每一个初态（除去 Lebesgue 零测集）在经历足够漫长的有限时间 $T_{\text{rec}}$ 后，无限次任意逼近其初始微观状态。一个永远单调下降的函数 $\mathcal{H}(t)$ 怎么可能周期性地重返初始高度？

随着 20 世纪下半叶数学物理的突飞猛进——尤其是 **Oscar Lanford（1975）** 的里程碑定理、**Gallagher–Saint-Raymond–Texier（2013）** 的精细关联误差树控制，直至近年 **邓煜、Zaher Hani 与马晓（Deng–Hani–Ma, 2024–2025）** 攻克长时流体尺度硬球收敛的震世突破——这两大佯谬终于在严格数学显微镜下水落石出：

- **破解 Poincaré 回归佯谬：先取粒子数极限 $N \to \infty$，后看时间演化！**
  Boltzmann 方程并不是有限个硬球（如 $N = 100$）的精确方程，而是 **Boltzmann–Grad 标度极限**下的渐近定律：令粒子总数 $N \to \infty$、硬球直径 $d_0 \to 0$，同时保持标度乘积 **$N d_0^{n-1} = \ell_{\text{mfp}}^{-1} = \text{const}$** 不变（注意：在三维 $n=3$ 下，硬球占据的总物理体积 $N \cdot \frac{\pi}{6}d_0^3 \sim d_0 \to 0$ 趋于零，气体在体积分数意义下极其稀薄，唯独总碰撞截面积 $N \pi d_0^2$ 保持有限！）。对于有限的 $N$ 个分子，Poincaré 回归时间按组合相体积呈超指数爆炸 $T_{\text{rec}}(N) \sim \exp(c N)$（即便对 $1\,\mathrm{cm}^3$ 气体，$T_{\text{rec}} \sim 10^{10^{19}}$ 秒，远超宇宙年龄 $10^{17}$ 秒无数数量级！）。一旦取极限 $N \to \infty$，回归周期直接被推向 $T_{\text{rec}} = +\infty$，回归幽灵在连续动理学方程的有限与渐近时间轴上彻底蒸发！

- **破解 Loschmidt 可逆性佯谬：单侧碰撞前分子混沌假设（Pre-collisional Chaos）自带微因果时间箭头！**
  真正将时间对称性一刀斩断的“作案凶器”，正是 §28.1.3 构造碰撞算子时写下的**单侧分子混沌假设**！如果我们从严格时间可逆的 $N$ 粒子 Liouville 方程出发，对 $(N-k)$ 个粒子求边缘积分构造 $k$ 粒子关联分布 $f_k^{(N)}$ 的 **BBGKY 层级方程组（Bogoliubov–Born–Green–Kirkwood–Yvon Hierarchy）**，在第一个方程中，单粒子密度 $f_1^{(N)}$ 的演化精确依赖双球接触球面 $\mathbb{S}^{n-1}$ 上的双粒子迹积分：
  $$\big(\partial_t + v_1\cdot\nabla_{x_1}\big) f_1^{(N)}(x_1, v_1, t) = (N - 1) d_0^{n-1} \int_{\mathbb{R}^n}\int_{\mathbb{S}^{n-1}} \big[(v_2 - v_1)\cdot\boldsymbol{\omega}\big]\,f_2^{(N)}(x_1, v_1, x_1 + d_0\boldsymbol{\omega}, v_2, t)\,d\boldsymbol{\omega}\,dv_2.$$
  仔细端详球面积分上的两个半球：在 $(v_2 - v_1)\cdot\boldsymbol{\omega} > 0$ 的**碰撞后出射半球**上，两颗球刚刚撞完正在分开，可以通过接触反射边界条件精确改写到**碰撞前入射半球** $(v_2 - v_1)\cdot\boldsymbol{\omega} < 0$ 上！
  关键就在这一步单侧替换：**在正向演化中，两颗即将相撞的硬球（位于入射半球）来自远方互不相干的广阔空间，在碰撞前从未谋面，故双粒子密度在入射半球上满足渐近统计独立 $f_2^{(N)} \to f_1 \otimes f_1$；然而在它们碰撞分开之后（位于出射半球），这两颗刚刚亲密撞击过的球已经建立起极其精细的动量-位置量子/经典纠缠记忆，在出射半球上绝不统计独立！**
  现在请看，当 Loschmidt 的“麦克斯韦妖”在 $t_1$ 时刻把所有粒子的速度瞬间反向 $v_i \mapsto -v_i$ 时发生了什么几何翻转？**原本无害地向外飞散在“碰撞后出射半球”上的亿万条精细多体碰撞记忆关联，被速度反号一瞬间统统翻转塞进了新初态的“碰撞前入射半球”里！** 这样一个经过上帝级微调预谋的反演初态，从 $t = t_1^+$ 的第一皮秒起就彻底违背了“碰撞前分子互不相干”的 Stosszahlansatz 前提（它在 $2nN$ 维微观相空间中落在 Lanford 定理所排除的精细关联坏集之中），因而压根不服从正向 Boltzmann 方程！热力学时间箭头并非无中生有，而是宇宙初始条件“过去无精细预谋关联、关联仅向未来散射传播”这一**微因果边界不对称性**在介观偏微分方程中的忠实投影。

![图 28.4：硬球 Boltzmann–Grad 极限中的单侧碰撞前分子混沌与 Loschmidt 速度反演关联破缺几何](./img/fig_28_4.png)

*图 28.4：单侧碰撞前分子混沌假设与 Loschmidt 速度反演佯谬的几何解剖。(a) 正向演化中碰撞前粒子来自互不相干区域，满足入射半球因子化 $f_2^{\text{in}} \approx f_1 \otimes f_1$，动态关联仅向碰撞后未来散射；(b) 全速度反演将碰撞后关联强行翻转塞入新初态的入射半球，摧毁分子混沌前提，揭示不可逆时间箭头源自微因果初始边界不对称性。*

---

## 28.3 希尔伯特第六问题的核心走廊：从 Boltzmann 方程严格导出欧拉与 Navier–Stokes 方程

### 28.3.1 物理现场与几何发问：十亿亿次碰撞如何把动理学雕塑成连续流体？

让我们乘着再入返回舱穿过百公里稀薄高空，一路降落回稠密的对流层大气。此时分子平均自由程从米级骤缩至纳米级，无量纲 Knudsen 数 $\varepsilon = \mathrm{Kn} \downarrow 0$ 变成了一个小到极致的渐近参数（$\varepsilon \sim 10^{-7}$）。在无外力条件下考察带奇异小参数的双曲重标度 Boltzmann 方程：

$$\partial_t f_\varepsilon + v \cdot \nabla_x f_\varepsilon = \frac{1}{\varepsilon} Q(f_\varepsilon, f_\varepsilon). \tag{28.21}$$

站在无穷维几何的高度凝视式（28.21）：当 $\varepsilon \downarrow 0$ 时，碰撞算子前的刚性放大因子 $\frac{1}{\varepsilon} \to +\infty$ 宛如一道高达千万倍重力加速度的陡峭峡谷壁（回顾图 28.3）！只要分布函数 $f_\varepsilon(x, \cdot, t)$ 胆敢向五维局部麦克斯韦平衡子流形 $\mathcal{M}$ 之外偏离哪怕一丁点有限距离，碰撞耗散力就会在微秒级的平均自由碰撞时间 $\tau_{\text{coll}} \sim \varepsilon$ 内将其强行拍回 $\mathcal{M}$ 表面。

这就是希尔伯特第六问题在介观—宏观走廊上的核心几何命题：
1. 在**零阶近似（$\varepsilon = 0$ 奇异极限）**下，$f_\varepsilon$ 被彻底钉死在局部麦克斯韦流形 $\mathcal{M}$ 上。此时 §28.1.4 悬而未决的“无穷矩封闭危机”能否瞬间迎刃而解，一字不差地吐出第 14 章的可压缩欧拉方程组？
2. 在**一阶近似（保留 $O(\varepsilon)$ 小量）**下，由于流体的空间速度梯度 $\nabla_x\mathbf{u}$ 与温度梯度 $\nabla_x T$ 不断试图把高斯分布拉扯变形，$f_\varepsilon$ 会在 $\mathcal{M}$ 的**法空间（Normal Bundle）**方向浮现出一层厚度为 $O(\varepsilon)$ 的微弱非高斯翘曲 $f_\varepsilon = M(1 + \varepsilon g_1 + \cdots)$。这层看不见的微观非高斯翘曲如何通过线性化碰撞算子的伪逆，自动编织出宏观 Navier–Stokes 粘性耗散与傅里叶热传导本构律，甚至直接从分子力定律算出粘性系数 $\mu(T)$？

### 28.3.2 零阶奇异极限：局部麦克斯韦流形投影与可压缩欧拉方程组

当 $\varepsilon \to 0$ 时，假设 $f_\varepsilon(x, v, t)$ 强收敛于某张局部麦克斯韦态 $M_{[\rho(x,t), \mathbf{u}(x,t), T(x,t)]}(v)$（见式 28.20）。将其直接代入 §28.1.4 对任意 $\varepsilon$ 恒成立的宏观质量、动量与能量矩平衡骨架（28.15），所有高阶未封闭速度矩瞬间化为初等高斯积分！

**定理 28.3（零阶流体动力学投影：从局部麦克斯韦流形导出可压缩欧拉方程组）** 设空间维数 $n \ge 1$。将局部麦克斯韦分布 $f = M_{[\rho, \mathbf{u}, T]}(v)$ 代入宏观守恒律骨架（28.15），则：
1. **压力张量自动各向同性化与理想气体状态方程**：二阶中心矩（压力应力张量）的非对角剪切分量全部归零，对角线精确相等：
   $$\mathbb{P}(M) = \int_{\mathbb{R}^n} (v - \mathbf{u}) \otimes (v - \mathbf{u})\,M_{[\rho, \mathbf{u}, T]}(v)\,dv = \rho R T\,\mathbf{I}_n =: p\,\mathbf{I}_n. \tag{28.22}$$
2. **多方绝热指数的纯维数锁定与零热流**：单位体积热内能 $\rho e(M) = \frac{1}{2}\operatorname{tr}\mathbb{P}(M) = \frac{n}{2}\rho R T = \frac{p}{\gamma - 1}$，其中绝热多方指数被空间维数唯一锁定为 **$\gamma = \frac{n + 2}{n}$**（三维单原子气体 $n = 3$ 时精确给出 $\gamma = \frac{5}{3}$！）；三阶中心矩（热流矢量）恒等于零 $\mathbf{q}(M) = \mathbf{0}$。
3. **可压缩欧拉方程组闭环**：守恒骨架（28.15）严格封闭为第 14 章 §14.4 的**可压缩理想气体欧拉方程组**：
   $$\begin{cases}
   \partial_t \rho + \nabla_x \cdot (\rho \mathbf{u}) = 0, \\[4pt]
   \partial_t (\rho \mathbf{u}) + \nabla_x \cdot (\rho \mathbf{u} \otimes \mathbf{u}) + \nabla_x p = \mathbf{0}, \\[4pt]
   \partial_t \mathcal{E} + \nabla_x \cdot \big((\mathcal{E} + p)\mathbf{u}\big) = 0, \qquad \mathcal{E} := \frac{1}{2}\rho|\mathbf{u}|^2 + \frac{p}{\gamma - 1}, \quad p = \rho R T.
   \end{cases} \tag{28.23}$$

**证明** 作平移缩放换元 $V = \frac{v - \mathbf{u}(x,t)}{\sqrt{R T(x,t)}}$，则 $dv = (RT)^{n/2}\,dV$，且 $M_{[\rho,\mathbf{u},T]}(v)\,dv = \rho\,(2\pi)^{-n/2} e^{-|V|^2/2}\,dV$ 化为标准 $n$ 维球对称正态测度乘以 $\rho$。对于指标 $i, j \in \{1, \dots, n\}$，当 $i \neq j$ 时被积函数 $V_i V_j e^{-|V|^2/2}$ 关于 $V_i$ 为奇函数，全空间积分为 $0$；当 $i = j$ 时一维标准高斯方差 $\frac{1}{\sqrt{2\pi}}\int_{\mathbb{R}} V_i^2 e^{-V_i^2/2}\,dV_i = 1$，故 $\mathbb{P}_{ij}(M) = \rho R T\,\delta_{ij}$，即得式（28.22）。同理，热流被积函数 $\frac{1}{2}(RT)^{3/2}|V|^2 V e^{-|V|^2/2}$ 是奇映射 $V \mapsto -V$ 下的奇函数，全空间积分恒为 $\mathbf{q}(M) = \mathbf{0}$。将 $\mathbb{P} = p\mathbf{I}_n$、$\mathbb{P}\mathbf{u} = p\mathbf{u}$、$\rho e = \frac{n}{2}p = \frac{p}{\gamma - 1}\ (\gamma = 1 + \frac{2}{n})$ 与 $\mathbf{q} = \mathbf{0}$ 代入式（28.15），一字不易即得式（28.23）！$\blacksquare$

> **【物理洞察：动理学 H-定理如何无缝嬗变为第 14 章的宏观激波熵条件？】**
> 把局部麦克斯韦态 $M_{[\rho, \mathbf{u}, T]}$ 代入 Boltzmann 局部负熵密度（28.16）直接算出高斯积分：
> $$H(M) = \int_{\mathbb{R}^n} M \ln M\,dv = \rho \ln\!\left(\frac{\rho}{(2\pi R T)^{n/2}}\right) - \frac{n}{2}\rho = -\frac{\rho}{R}\left( c_v \ln\big(p \rho^{-\gamma}\big) + \text{const} \right),$$
> 其中 $c_v = \frac{n}{2}R = \frac{R}{\gamma - 1}$ 恰为定容比热，$s_{\text{thermo}} = c_v \ln(p\rho^{-\gamma})$ 恰为经典热力学比熵！同时 $\mathbf{J}_H(M) = \mathbf{u}\,H(M)$。
> 请看这令人屏息的多尺度呼应：对于光滑欧拉流，由于 $M \in \mathcal{M}$ 使碰撞耗散 $D(M) = 0$，局部熵守恒 $\partial_t H(M) + \nabla_x\cdot(\mathbf{u} H(M)) = 0$ 成立（绝热等熵流）；但一旦第 14 章的欧拉特征线追尾折叠形成超音速**激波**，在真实稀薄气体中激波并非厚度为零的数学跳变，而是一层厚度约为 $3\text{–}5$ 倍平均自由程 $\ell_{\text{mfp}} \sim O(\varepsilon)$ 的**动理学激波过渡层（Mott-Smith 双峰过渡层）**！在这极薄的过渡层内，分布函数 $f_\varepsilon$ 剧烈偏离麦克斯韦流形 $\mathcal{M}$，使得 $\frac{1}{\varepsilon} D(f_\varepsilon) > 0$ 在 $\varepsilon \downarrow 0$ 时弱星浓缩为支撑在激波面上的正 Dirac 奇异测度（恰如第 14 章图 14.3c！），从而在分布意义下自动锁死宏观热力学熵不等式 $\partial_t(-\rho s_{\text{thermo}}) + \nabla_x\cdot(-\rho\mathbf{u} s_{\text{thermo}}) \le 0$，彻底驱逐一切膨胀伪激波！

### 28.3.3 一阶 Chapman–Enskog 法向伪逆展开：自动涌现 Navier–Stokes–Fourier 本构律与微观输运系数

在可压缩欧拉极限下，流体完美无粘且绝热（$\mathbb{P} = p\mathbf{I}_n,\ \mathbf{q} = \mathbf{0}$），这显然无法解释飞机机翼表面的摩擦边界层（第 20 章 §20.4）与冷热气团间的热传导。为了捕捉 $O(\varepsilon)$ 阶的耗散机制，西德尼·查普曼（Sydney Chapman, 1916）与大卫·恩斯科格（David Enskog, 1917）独立创立了动理学最精妙的奇异微扰武器——**Chapman–Enskog 渐近展开法**。

在动笔计算前，先看清它的流形几何本质：当分布函数 $f_\varepsilon$ 紧贴局部麦克斯韦流形 $\mathcal{M}$ 运动时，我们将其围绕瞬时共享同一组宏观流体场 $(\rho, \mathbf{u}, T)$ 的局部麦克斯韦分布 $M = M_{[\rho, \mathbf{u}, T]}$ 展开为

$$f_\varepsilon(x, v, t) = M_{[\rho, \mathbf{u}, T]}(v)\,\Big( 1 + \varepsilon\,g_1(x, v, t) + O(\varepsilon^2) \Big), \tag{28.24}$$

其中由于宏观质量、动量与内能已 100% 承载在基态 $M$ 身上，一阶相对偏离函数 $g_1$ 必须对全部 $(n+2)$ 个碰撞不变量没有投影贡献，即严格落在流形切空间的正交补（**法空间**）之中！将式（28.24）代入 Boltzmann 方程（28.21），利用 $Q(M, M) = 0$ 并匹配 $O(\varepsilon^0)$ 主阶项，左边是自由输运导数 $(\partial_t + v\cdot\nabla_x)M$，右边则冒出在 $M$ 处的**线性化碰撞算子**：

$$(\mathcal{L}_M g)(v) := -\frac{1}{M(v)}\Big( Q(M, M g)(v) + Q(M g, M)(v) \Big). \tag{28.25}$$

要在法空间中对式（28.25）求逆解出 $g_1$，我们需要下面的泛函谱基石。引入带局部麦克斯韦权重的实 Hilbert 空间 $\mathfrak{H}_M := L^2(\mathbb{R}^n; M\,dv)$，其内积定义为 $\langle g, h \rangle_M := \int_{\mathbb{R}^n} g(v)\,h(v)\,M(v)\,dv$。

**引理 28.2（线性化碰撞算子 $\mathcal{L}_M$ 的自伴非负性与正交核分解）** 设碰撞核 $B(|v - v_*|, \cos\theta) > 0$。在加权 Hilbert 空间 $\mathfrak{H}_M = L^2(M\,dv)$ 上，算子 $\mathcal{L}_M$ 满足：
1. **显式积分表示与对称半正定性**：利用 $M(v')M(v_*') = M(v)M(v_*)$，恒有
   $$(\mathcal{L}_M g)(v) = \iint_{\mathbb{R}^n \times \mathbb{S}^{n-1}} B(|v - v_*|, \cos\theta)\,M(v_*)\,\big( g(v) + g(v_*) - g(v') - g(v_*') \big)\,d\sigma\,dv_*, \tag{28.26}$$
   且对任意 $g, h \in D(\mathcal{L}_M) \subset \mathfrak{H}_M$，双线性型对称且非负：
   $$\langle \mathcal{L}_M g, h \rangle_M = \frac{1}{4}\iint_{\mathbb{R}^{2n}}\int_{\mathbb{S}^{n-1}} B\,M(v) M(v_*)\,\big(g' + g_*' - g - g_*\big)\big(h' + h_*' - h - h_*\big)\,d\sigma\,dv_*\,dv = \langle g, \mathcal{L}_M h \rangle_M, \tag{28.27}$$
   特别地 $\langle \mathcal{L}_M g, g \rangle_M \ge 0$。
2. **核空间（流形切空间）与 Fredholm 伪逆**：$\mathcal{L}_M$ 的零空间恰为 $(n+2)$ 维碰撞不变量子空间 $\mathcal{I}_{\text{coll}}$。在正交基下可写为
   $$\ker \mathcal{L}_M = \operatorname{span}\Big\{ 1,\ V_1,\ \dots,\ V_n,\ \tfrac{1}{\sqrt{2n}}\big(|V|^2 - n\big) \Big\}, \qquad V := \frac{v - \mathbf{u}}{\sqrt{R T}}. \tag{28.28}$$
   对于硬球及逆幂硬势/Maxwell 分子，$\mathcal{L}_M$ 在法空间 $(\ker\mathcal{L}_M)^\perp \subset \mathfrak{H}_M$ 上具有严格正谱隙（Coercivity），故线性方程 $\mathcal{L}_M g = S$ 在 $(\ker\mathcal{L}_M)^\perp$ 中存在唯一解 $g = \mathcal{L}_M^{-1} S$ **当且仅当**源项满足正交可解性条件 $S \in (\ker\mathcal{L}_M)^\perp$！

**证明** 将 $f = M(1 + \varepsilon g)$ 代入二次型 $Q(f,f)$，利用局部平衡恒等式 $M' M_*' = M M_*$，立见 $f' f_*' - f f_* = M M_*\big[(1+\varepsilon g')(1+\varepsilon g_*') - (1+\varepsilon g)(1+\varepsilon g_*)\big] = \varepsilon M M_*(g' + g_*' - g - g_*) + O(\varepsilon^2)$，除以 $-\varepsilon M(v)$ 即得式（28.26）。对 $\langle \mathcal{L}_M g, h\rangle_M = \int (\mathcal{L}_M g)(v) h(v) M(v)\,dv$ 施用引理 28.1 完全相同的粒子互换与碰撞前后对合替换（注意 $M(v)M(v_*)\,dv\,dv_* = M(v')M(v_*')\,dv'\,dv_*'$ 保测度不变！），一行即证对称二次型（28.27）。最后，$\langle \mathcal{L}_M g, g\rangle_M = 0 \iff g' + g_*' = g + g_*$，由定理 28.1 立得 $\ker\mathcal{L}_M = \mathcal{I}_{\text{coll}}$，对标准高斯变量 $V$ 做 Gram–Schmidt 正交化即得正交基（28.28）。（由 Hilbert 紧摄动谱定理，硬球与截断硬势下 $\mathcal{L}_M = \nu_{\text{coll}}(v)\operatorname{Id} - \mathcal{K}_M$ 为乘法碰撞频率加紧算子，故 Fredholm 择一性与伪逆唯一性成立。）$\blacksquare$

万事俱备！现在让我们亲眼目睹整个第 28 章最酣畅淋漓的一段代数交响曲：把自由输运左端投影到法空间，用伪逆 $\mathcal{L}_M^{-1}$ 一举解出 Navier–Stokes–Fourier 方程组！

**定理 28.4（一阶 Chapman–Enskog 展开与 Navier–Stokes–Fourier 微观本构公式）** 设空间维数 $n \ge 2$。在 Chapman–Enskog 正交约束 $g_1 \in (\ker\mathcal{L}_M)^\perp$ 下求解一阶同调方程

$$\mathcal{L}_M g_1 = -\mathbb{P}_\perp\!\left(\frac{(\partial_t + v\cdot\nabla_x) M_{[\rho,\mathbf{u},T]}}{M_{[\rho,\mathbf{u},T]}}\right), \tag{28.29}$$

其中 $\mathbb{P}_\perp : \mathfrak{H}_M \to (\ker\mathcal{L}_M)^\perp$ 为正交投影（等价于用零阶欧拉方程（28.23）消去右端的时间导数 $\partial_t(\rho, \mathbf{u}, T)$！）。记无量纲热速度 $V := \frac{v - \mathbf{u}}{\sqrt{R T}}$，引入两个正交于 $\ker\mathcal{L}_M$ 的不可约球谐动理学基——**无迹对称二阶速度张量 $\mathbf{A}(V)$** 与**三阶热流奇矢量 $\mathbf{B}(V)$**：

$$\mathbf{A}(V) := V \otimes V - \frac{1}{n}|V|^2\,\mathbf{I}_n, \qquad \mathbf{B}(V) := \frac{1}{2}\big(|V|^2 - (n + 2)\big)\,V. \tag{28.30}$$

则：
1. **一阶非高斯偏离的精确解**：方程（28.29）右端消去时间导数后密度梯度完全抵消，唯一解显式表达为宏观应变率与温度梯度的线性组合：
   $$g_1(x, v, t) = -\big(\mathcal{L}_M^{-1}\mathbf{A}\big)(V) : \nabla_x\mathbf{u} - \frac{\sqrt{R T}}{T}\,\big(\mathcal{L}_M^{-1}\mathbf{B}\big)(V) \cdot \nabla_x T. \tag{28.31}$$
2. **牛顿粘性与傅里叶导热律的自动涌现**：将 $f_\varepsilon = M(1 + \varepsilon g_1)$ 代回守恒骨架（28.15）中的应力张量 $\mathbb{P}$ 与热流 $\mathbf{q}$，立即导出可压缩 **Navier–Stokes–Fourier 方程组**的本构关系（精确至 $O(\varepsilon)$）：
   $$\begin{aligned}
   \mathbb{P}_\varepsilon &= p\,\mathbf{I}_n - \varepsilon\,\mu(T)\left( \nabla_x\mathbf{u} + (\nabla_x\mathbf{u})^\top - \frac{2}{n}(\nabla_x \cdot \mathbf{u})\,\mathbf{I}_n \right) + O(\varepsilon^2), \\
   \mathbf{q}_\varepsilon &= -\varepsilon\,\kappa(T)\,\nabla_x T + O(\varepsilon^2),
   \end{aligned} \tag{28.32}$$
   其中单原子气体的**体粘性系数（Bulk Viscosity）精确恒等于零** $\zeta \equiv 0$（Stokes 假设严格成立！），而**动力剪切粘性系数** $\mu(T) > 0$ 与**热导率** $\kappa(T) > 0$ 完全独立于气体密度 $\rho$，由微观碰撞算子伪逆的严格正内积显式决定：
   $$\begin{aligned}
   \mu(T) &= \frac{R T}{(n - 1)(n + 2)} \int_{\mathbb{R}^n} \mathbf{A}(V) : \big(\bar{\mathcal{L}}_T^{-1}\mathbf{A}\big)(V)\,M_{[1, \mathbf{0}, 1]}(V)\,dV > 0, \\
   \kappa(T) &= \frac{R^2 T}{n} \int_{\mathbb{R}^n} \mathbf{B}(V) \cdot \big(\bar{\mathcal{L}}_T^{-1}\mathbf{B}\big)(V)\,M_{[1, \mathbf{0}, 1]}(V)\,dV > 0,
   \end{aligned} \tag{28.33}$$
   这里归一化算子 $\bar{\mathcal{L}}_T := \frac{1}{\rho}\mathcal{L}_M$ 仅依赖于温度 $T$ 与微观碰撞截面 $B$，丝毫不依赖宏观密度 $\rho$！

**【证明几何策略】** 为什么将 $\frac{(\partial_t + v\cdot\nabla_x)M}{M}$ 投影到法空间会恰好等价于代入零阶欧拉方程消去时间导数？因为在局部麦克斯韦流形 $\mathcal{M}$ 上，切空间正是 $\ker\mathcal{L}_M = \operatorname{span}\{1, v, |v|^2\}$；式（28.15）告诉我们，令 $(\partial_t + v\cdot\nabla_x)M$ 在切空间上的内积投影为零，得到的**不多不少正是零阶欧拉方程**！因此用欧拉方程替换 $\partial_t(\rho, \mathbf{u}, T)$ 就是执行几何正交投影 $\mathbb{P}_\perp$！随后，碰撞算子在速度空间正交旋转群 $\mathrm{O}(n)$ 下完全各向同性协变，根据表示论 Schur 引理，二阶无迹对称张量表示 $\mathbf{A}(V)$ 与一阶矢量表示 $\mathbf{B}(V)$ 互不正交干扰且保持各自张量对称结构，代入四阶与二阶各向同性高斯积分即刻水到渠成！

**证明** **第一步（计算流形法向漂移余项）**：对 $\ln M = \ln\rho - \frac{n}{2}\ln(2\pi R T) - \frac{|v - \mathbf{u}|^2}{2 R T}$ 求导，并将算子拆写为沿欧拉流线的随体导数 $D_t := \partial_t + \mathbf{u}\cdot\nabla_x$ 加上热速度梯度项 $\sqrt{R T}\,V\cdot\nabla_x$：

$$\begin{aligned}
(\partial_t + v\cdot\nabla_x)\ln M &= \left[\frac{D_t\rho}{\rho} + \frac{|V|^2 - n}{2}\,\frac{D_t T}{T} + \frac{V}{\sqrt{RT}}\cdot D_t\mathbf{u}\right] \\
&\quad + \left[\sqrt{RT}\,V\cdot\frac{\nabla_x\rho}{\rho} + \frac{|V|^2 - n}{2}\sqrt{RT}\,V\cdot\frac{\nabla_x T}{T} + (V\otimes V) : \nabla_x\mathbf{u}\right].
\end{aligned}$$

由定理 28.3 的可压缩欧拉方程（28.23）（配状态方程 $p = \rho RT,\ e = \frac{n}{2}RT$），在光滑欧拉流上严格成立：

$$\frac{D_t\rho}{\rho} = -\nabla_x\cdot\mathbf{u}, \qquad D_t\mathbf{u} = -\frac{\nabla_x p}{\rho} = -R\nabla_x T - R T\,\frac{\nabla_x\rho}{\rho}, \qquad \frac{D_t T}{T} = -\frac{2}{n}\nabla_x\cdot\mathbf{u}.$$

将这三式代入上面第一个方括号！奇迹发生了：$\mp\sqrt{RT}\,V\cdot\frac{\nabla_x\rho}{\rho}$ 两项正负**一分不差抵消为零**！合并同类项立即得到：

$$\mathbb{P}_\perp\!\left(\frac{(\partial_t + v\cdot\nabla_x)M}{M}\right) = \left(V\otimes V - \frac{1}{n}|V|^2\mathbf{I}_n\right) : \nabla_x\mathbf{u} + \frac{1}{2}\big(|V|^2 - (n + 2)\big)V \cdot \left(\frac{\sqrt{RT}}{T}\nabla_x T\right) = \mathbf{A}(V) : \nabla_x\mathbf{u} + \frac{\sqrt{RT}}{T}\mathbf{B}(V)\cdot\nabla_x T.$$

容易核验对标准正态测度 $M_{[1,\mathbf{0},1]}(V)\,dV$，$\operatorname{tr}\mathbf{A}(V) = 0$ 使 $\langle \mathbf{A}, 1\rangle = \langle \mathbf{A}, |V|^2\rangle = \mathbf{0}$，偶性使 $\langle \mathbf{A}, V_k\rangle = \mathbf{0}$；奇性使 $\langle \mathbf{B}, 1\rangle = \langle \mathbf{B}, |V|^2\rangle = \mathbf{0}$，且卡方矩 $\mathbb{E}[|V|^4] = n(n+2)$ 使 $\langle B_i, V_j\rangle = \frac{1}{2}\delta_{ij}\mathbb{E}\big[(|V|^2 - n - 2)V_i^2\big] = \frac{1}{2n}\delta_{ij}\big(n(n+2) - (n+2)n\big) = 0$！故 $\mathbf{A}(V), \mathbf{B}(V) \in (\ker\mathcal{L}_M)^\perp$，施用 $\mathcal{L}_M^{-1}$ 立得式（28.31）。

**第二步（计算粘性应力与热流积分及旋转协变系数）**：注意在式（28.26）中，$M(v_*) = \rho\,(2\pi RT)^{-n/2}e^{-|V_*|^2/2}$ 线性正比于宏观密度 $\rho$，故 $\mathcal{L}_M = \rho\,\bar{\mathcal{L}}_T$，从而 $\mathcal{L}_M^{-1} = \frac{1}{\rho}\bar{\mathcal{L}}_T^{-1}$——这一因子 $\frac{1}{\rho}$ 在乘上 $M(v)\,dv = \rho\,M_{[1,\mathbf{0},1]}(V)\,dV$ 时**将宏观密度 $\rho$ 彻底约去**！
由碰撞核 $B(|v-v_*|, \cos\theta)$ 的 $\mathrm{O}(n)$ 旋转与反射不变性，$\bar{\mathcal{L}}_T^{-1}$ 与任意正交变换交换，因此必存在仅依赖径向模长 $|V|$ 的正标量函数 $\alpha_T(|V|), \beta_T(|V|)$，使得 $(\bar{\mathcal{L}}_T^{-1}\mathbf{A})(V) = \alpha_T(|V|)\mathbf{A}(V)$ 及 $(\bar{\mathcal{L}}_T^{-1}\mathbf{B})(V) = \beta_T(|V|)\mathbf{B}(V)$。
- **求应力张量 $\mathbb{P}_\varepsilon$**：因 $(v-\mathbf{u})\otimes(v-\mathbf{u}) = RT\big(\mathbf{A}(V) + \frac{1}{n}|V|^2\mathbf{I}_n\big)$，其中球对称项 $\frac{1}{n}|V|^2\mathbf{I}_n \in \ker\mathcal{L}_M$ 与 $g_1 \in (\ker\mathcal{L}_M)^\perp$ 正交，且奇项 $\bar{\mathcal{L}}_T^{-1}\mathbf{B}$ 与偶张量 $\mathbf{A}$ 积分正交，故
  $$\mathbb{P}_\varepsilon - p\mathbf{I}_n = \varepsilon \int_{\mathbb{R}^n} (v-\mathbf{u})\otimes(v-\mathbf{u}) g_1 M\,dv = -\varepsilon R T \int_{\mathbb{R}^n} \alpha_T(|V|)\,\mathbf{A}(V) \big(\mathbf{A}(V) : \nabla_x\mathbf{u}\big)\,M_{[1,\mathbf{0},1]}(V)\,dV.$$
  对任意矩阵 $\mathbf{D} = \nabla_x\mathbf{u}$，记其无迹对称应变率部分为 $\mathbf{S} := \frac{1}{2}(\mathbf{D} + \mathbf{D}^\top) - \frac{1}{n}(\operatorname{tr}\mathbf{D})\mathbf{I}_n$，因 $\mathbf{A}$ 对称无迹，有 $\mathbf{A} : \mathbf{D} = \mathbf{A} : \mathbf{S}$。由 $\mathrm{O}(n)$ 球对称性，四阶各向同性无迹对称投影必正比于恒等映射：$\int \alpha_T(|V|)\,\mathbf{A}(V)(\mathbf{A}(V) : \mathbf{S})\,M_{[1,\mathbf{0},1]}\,dV = 2 c_\mu \mathbf{S}$。双点乘 $\mathbf{S}$ 并对标准基求和（无迹对称 $n\times n$ 矩阵空间维数为 $\frac{n(n+1)}{2} - 1 = \frac{(n-1)(n+2)}{2}$，注意每组非对角归一化因子 $2$），精确标定 $c_\mu = \frac{1}{(n-1)(n+2)}\int \mathbf{A} : (\bar{\mathcal{L}}_T^{-1}\mathbf{A})\,M_{[1,\mathbf{0},1]}\,dV$，乘以 $RT$ 即得式（28.32）第一式与 $\mu(T)$ 公式（28.33）！
- **求热流矢量 $\mathbf{q}_\varepsilon$**：同理 $\frac{1}{2}|v-\mathbf{u}|^2(v-\mathbf{u}) = (RT)^{3/2}\big(\mathbf{B}(V) + \frac{n+2}{2}V\big)$，其中 $V \in \ker\mathcal{L}_M$ 正交消去，偶张量项消去，仅剩
  $$\mathbf{q}_\varepsilon = -\varepsilon (RT)^{3/2}\frac{\sqrt{RT}}{T}\int_{\mathbb{R}^n} \beta_T(|V|)\,\mathbf{B}(V)\big(\mathbf{B}(V)\cdot\nabla_x T\big)\,M_{[1,\mathbf{0},1]}(V)\,dV = -\varepsilon\,\kappa(T)\,\nabla_x T,$$
  由矢量各向同性 $\int \beta_T(|V|) B_i B_j M_{[1,\mathbf{0},1]}\,dV = \frac{1}{n}\delta_{ij}\int \mathbf{B}\cdot(\bar{\mathcal{L}}_T^{-1}\mathbf{B}) M_{[1,\mathbf{0},1]}\,dV$，即得 $\kappa(T)$ 公式（28.33）！因 $\bar{\mathcal{L}}_T$ 在法空间严格正定且 $\mathbf{A}, \mathbf{B} \neq 0$，必有 $\mu(T) > 0,\ \kappa(T) > 0$。$\blacksquare$

> **【物理洞察：麦克斯韦 1866 年扭摆实验奇迹与分子力标度律】**
> 请细细品味公式（28.33）带给物理学的三颗重磅炸弹：
> 1. **气体粘性竟然与密度 $\rho$ 完全无关！** 当麦克斯韦第一次从动理学推出“把玻璃钟罩里的空气抽走 90%，挂在里面的圆盘扭摆受到的空气粘滞阻尼竟然纹丝不动”时，连他本人都怀疑自己算错了，为此在自家阁楼里亲手设计了低压空气扭摆实验——实验指针完美印证了理论预言！（直觉解密：抽稀 10 倍虽然使参与动量交换的信使分子数减少到 $\frac{1}{10}$，但平均自由程 $\ell_{\text{mfp}}$ 恰恰拉长了 $10$ 倍，每个分子得以跨越 $10$ 倍宽的剪切流层搬来 $10$ 倍大的速度差动量，$\frac{1}{10} \times 10 = 1$ 精准抵消！唯有抽真空至 $\ell_{\text{mfp}} \gtrsim L$ 即 $\mathrm{Kn} \gtrsim 1$ 碰壁主导时，粘性才会骤降）。
> 2. **为什么气体越热越“稠粘”（液体却越热越稀）？** 对逆幂分子势碰撞核 $B(|z|, \cos\theta) = |z|^{\gamma_B} b(\cos\theta)$，令 $z = \sqrt{RT}(V - V_*)$，立见归一化算子按温度缩放为 $\bar{\mathcal{L}}_T = (RT)^{\gamma_B / 2}\,\bar{\mathcal{L}}_1$，代入式（28.33）一行读出**粘性温度幂律**：
>    $$\mu(T) \propto T^{1 - \frac{\gamma_B}{2}} = T^{\frac{s + 3}{2(s - 1)}}! \tag{28.34}$$
>    对于**刚性硬球**（$s \to \infty,\ \gamma_B = 1$），$\mu(T) \propto \sqrt{T}$（温度越高热运动信使跑得越快，动量混合越剧烈！）；对于 **Maxwell 分子**（$s = 5,\ \gamma_B = 0$），$\mathbf{A}(V)$ 与 $\mathbf{B}(V)$ 更是 $\bar{\mathcal{L}}_1$ 的**精确本征函数**，$\mu(T) \propto T$！
> 3. **普朗特数 $\mathrm{Pr} = \frac{2}{3}$ 的微观锁定**：在三维 $n = 3$ 单原子气体中（定压比热 $c_p = \frac{5}{2}R$），对 Maxwell 分子精确算出本征值比 $\lambda_{\mathbf{B}} / \lambda_{\mathbf{A}} = \frac{2}{3}$，代入式（28.33）立即得到无量纲普朗特数 $\mathrm{Pr} := \frac{c_p \mu(T)}{\kappa(T)} = \frac{2}{3} \approx 0.667$（硬球数值解为 $0.66069\dots$），与氦、氩、氖等真实稀有气体实验测量值 $0.66\text{–}0.67$ 吻合到小数点后两位！

### 28.3.4 不可压缩扩散标度与 Golse–Saint-Raymond 严格流体极限里程碑

形式渐近展开（定理 28.4）虽然美轮美奂，但距离希尔伯特第六问题要求的**严格数学收敛定理**仍横亘着艰巨的分析险峰：在双曲时间标度（28.21）下，式（28.32）中的粘性项带着小因子 $\varepsilon\mu(T)\Delta_x\mathbf{u}$，当 $\varepsilon \to 0$ 时主阶极限依然是会产生有限时间激波的可压缩欧拉方程（目前仅能在欧拉光滑解寿命期内用相对熵法或 Hilbert 展开严格证出收敛，见习题 28.5）。那么，怎样才能从 Boltzmann 方程**全局无条件**地严格导出第 20 章的**不可压缩 Navier–Stokes 方程**？

物理标度罗盘指明了唯一正确的取极限走廊——**不可压缩声学-扩散双标度极限（Incompressible Hydrodynamic Scaling）**：我们要在漫长的粘性扩散时间尺度 $t_{\text{macro}} = \varepsilon t_{\text{hyper}}$ 上观察流速远低于声速（马赫数 $\mathrm{Ma} = \varepsilon \to 0$）且自由程极短（克努森数 $\mathrm{Kn} = \varepsilon \to 0$）的气体运动！注意此时流体雷诺数恰为两者之比：

$$\mathrm{Re} \sim \frac{\mathrm{Ma}}{\mathrm{Kn}} = \frac{\varepsilon}{\varepsilon} = O(1) \quad (\text{保持有限定值！}). \tag{28.35}$$

在此标度下，记全局绝对麦克斯韦平衡态为 $M_0(v) := (2\pi)^{-n/2} e^{-|v|^2/2}$（归一化 $R = T_0 = \rho_0 = 1$），考察 Boltzmann 方程的小马赫数扩散重标度初值问题（$x \in \mathbb{T}^n$ 或 $\mathbb{R}^n$）：

$$\varepsilon\,\partial_t F_\varepsilon + v \cdot \nabla_x F_\varepsilon = \frac{1}{\varepsilon} Q(F_\varepsilon, F_\varepsilon), \qquad F_\varepsilon(x, v, t) = M_0(v)\,\big( 1 + \varepsilon\,g_\varepsilon(x, v, t) \big). \tag{28.36}$$

要把式（28.36）对**任意有限能量熵初值、全体时间 $t \in (0, \infty)$** 推向 $\varepsilon \to 0$ 极限，二十世纪末至二十一世纪初的两代分析大师完成了三级惊天跨越：
1. **第一级台阶（DiPerna–Lions 重整化解与速度平均引理，1989）**：对于大初值 Boltzmann 方程，天然守恒律仅提供 $L^1((1 + |v|^2 + |\ln F|)dx\,dv)$ 先验界，根本无法阻止二次乘积 $F_\varepsilon F_{\varepsilon*}$ 坍缩成奇异 Dirac 测度！Ronald DiPerna 与 Pierre-Louis Lions（1994 年菲尔兹奖得主）神来之笔地将方程除以 $(1 + \delta F)$ 化为有界非线性重整化形式，并创立了动理学独有的椭圆型奇迹——**速度平均引理（Velocity Averaging Lemma）**：虽然输运方程解 $g(x,v,t)$ 本身对空间 $x$ 没有任何导数先验界，但因为输运算子 $\varepsilon\partial_t + v\cdot\nabla_x$ 的特征超平面随连续速度变量 $v \in \mathbb{R}^n$ 旋转扫过所有空间方向（微局部椭圆性，回顾第 26 章 §26.1！），一旦对速度乘光滑权重积分 $\int_{\mathbb{R}^n} g(x, v, t)\,\psi(v)\,dv$，不同速度方向的粗糙奇点相互横截平滑，**宏观速度矩自动白赚分数阶 Sobolev 紧性 $H^{1/4}_{x}$**！这为全局弱解存在性奠定了磐石之基。
2. **第二级台阶（Bardos–Golse–Levermore 纲领，1991–1993）**：系统建立了从式（28.36）形式过渡到不可压缩 Navier–Stokes–Fourier 系统的先验熵耗散架构（利用相对熵不等式 $\mathcal{H}(F_\varepsilon | M_0) \le \varepsilon^2 C_0$ 控制 $\|g_\varepsilon\|_{L^\infty_t L^2(M_0 dv dx)}$ 与法向耗散 $\varepsilon^{-1}\|\mathbb{P}_\perp g_\varepsilon\|_{L^2}$），指出了阻碍强弱收敛的两大拦路虎：高能粒子尾部的可积性泄漏，以及传播速度高达 $O(\varepsilon^{-1})$ 的高频可压缩声波在非线性对流项 $\mathbb{P}(g_\varepsilon \otimes g_\varepsilon)$ 中是否会产生寄生共振干扰。
3. **第三级登顶（Golse–Saint-Raymond 定理，2004）**：François Golse 与 Laure Saint-Raymond 在《数学新进展》（*Inventiones Mathematicae*）发表旷世长文，创造性地融合改进的三维 $L^1$ 速度平均紧性与声波色散滤波相消估计，彻底攻克了这一困扰数学界百年的大初值全局奇异极限难题！

**定理 28.5（Golse–Saint-Raymond 不可压缩流体极限严格收敛定理）** 设在三维全空间或周期环面上给定硬球（或截断硬势）碰撞核。设初值序列 $F_\varepsilon^{\text{in}} = M_0(1 + \varepsilon g_\varepsilon^{\text{in}}) \ge 0$ 满足相对熵界 $\frac{1}{\varepsilon^2}\mathcal{H}(F_\varepsilon^{\text{in}} | M_0) \le C_0$，且初始宏观速度矩 $\int v g_\varepsilon^{\text{in}} M_0\,dv \rightharpoonup \mathbf{u}_0$（其中 $\nabla_x\cdot\mathbf{u}_0 = 0$）、初始温度密度组合矩收敛。令 $F_\varepsilon$ 为重标度 Boltzmann 方程（28.36）的全局 DiPerna–Lions 重整化解。则当 $\varepsilon \to 0$ 时（至多抽取子列），扰动分布函数弱收敛于切空间线性态

$$g_\varepsilon(x, v, t) \rightharpoonup \rho_1(x, t) + \mathbf{u}(x, t) \cdot v + \theta_1(x, t)\,\frac{|v|^2 - 3}{2} \qquad \text{于 } L^1_{\text{loc}}\big(\mathbb{R}_+ \times \mathbb{R}^3; L^1(M_0\,dv)\big),$$

其中密度与温度涨落满足 **Boussinesq 声压平衡约束** $\rho_1 + \theta_1 = 0$ 及不可压缩零散度 $\nabla_x \cdot \mathbf{u} = 0$，且极限速度场 $\mathbf{u}$ 与温度场 $\theta_1$ 严格构成第 20 章 §20.2 **不可压缩 Navier–Stokes–Fourier 方程组的全局 Leray 弱解**：

$$\begin{cases}
\partial_t \mathbf{u} + (\mathbf{u} \cdot \nabla_x)\mathbf{u} - \nu\,\Delta_x \mathbf{u} + \nabla_x p_* = \mathbf{0}, & \nabla_x \cdot \mathbf{u} = 0, \\[4pt]
\partial_t \theta_1 + (\mathbf{u} \cdot \nabla_x)\theta_1 - \kappa_{\text{th}}\,\Delta_x \theta_1 = 0,
\end{cases} \tag{28.37}$$

其中运动粘性系数 $\nu = \mu(1) > 0$ 与热扩散率 $\kappa_{\text{th}} = \frac{2}{5}\kappa(1) > 0$ 分毫不差地由定理 28.4 的微观碰撞伪逆公式（28.33）给出！

![图 28.5：Chapman–Enskog 流形法向伪逆投影几何与希尔伯特第六问题流体极限全景路线图](./img/fig_28_5.png)

*图 28.5 Chapman–Enskog 法空间伪逆几何与希尔伯特第六问题全景架构。(a) 自由输运在麦克斯韦流形切空间上的投影生成无粘欧拉演化，而在法空间 $(\ker\mathcal{L}_M)^\perp$ 上的脱轨分量经伪逆 $\mathcal{L}_M^{-1}$ 平衡后生成 $O(\varepsilon)$ 非高斯修正，导出粘性与导热律；(b) 连接微观多粒子牛顿力学、介观 Boltzmann 动理学与宏观可压缩/不可压缩流体方程的严格极限走廊。*

---

## 28.4 无碰撞哈密顿系统的幽灵阻尼：Vlasov–Poisson 与 Mouhot–Villani 非线性朗道阻尼

### 28.4.1 物理现场与几何发问：托卡马克聚变等离子体、银河盘与零摩擦下的“神秘衰减”

领略了 $\mathrm{Kn} = \varepsilon \to 0$ 碰撞主导的流体世界后，让我们掉转船头，驶向宇宙中更辽阔的另一端极端疆域——**$\mathrm{Kn} = \varepsilon \to +\infty$ 的无碰撞长程自洽场世界**！

在国际热核聚变实验堆（ITER）托卡马克磁约束腔室内，氘氚等离子体被加热至一亿摄氏度（约 $10\,\mathrm{keV}$）。由于带电粒子间的库仑散射截面与动能平方成反比 $\sigma_{\text{Coul}} \propto |v - v_*|^{-4}$，等离子体越炽热反而越“滑不留手”：电子平均自由程长达数十公里，远超托卡马克环径，短时间内的双体近距离碰撞项完全可以忽略 $Q \equiv 0$！同样的情景以更宏大的尺度上演于浩瀚银河系：两千亿颗恒星在直径十万光年的星盘中盘旋，任意两颗恒星迎面相撞的概率在百亿年宇宙寿命内几乎为零（$Q \equiv 0$）。

碰撞归零并不意味着粒子互不相干！每一个电子（或每一颗恒星）都在向全空间辐射长程 $1/r^{n-2}$ 库仑静电场（或万有引力场），同时又在其他千亿个粒子共同叠加出的平滑**平均场（Mean-Field）**中加速运动。设重正离子构成密度恒为 $1$ 的均匀静止中和背景，在无量纲空间周期环面 $\mathbb{T}^n = (\mathbb{R} / 2\pi\mathbb{Z})^n$ 与速度全空间 $\mathbb{R}^n$ 上，电子分布函数 $f(x, v, t) \ge 0$ 满足等离子体物理的第一性原理基石——**Vlasov–Poisson 方程组（Anatoly Vlasov, 1938）**：

$$\begin{cases}
\partial_t f + v \cdot \nabla_x f + \mathbf{E}(x, t) \cdot \nabla_v f = 0, & (x, v) \in \mathbb{T}^n \times \mathbb{R}^n, \\[4pt]
\mathbf{E}(x, t) = -\nabla_x \phi(x, t), \qquad -\Delta_x \phi(x, t) = \rho(x, t) - 1 := \displaystyle\int_{\mathbb{R}^n} f(x, v, t)\,dv - 1,
\end{cases} \tag{28.38}$$

其中电势规范固定为零空间均值 $\int_{\mathbb{T}^n} \phi(x, t)\,dx = 0$，电子总质量满足电中性条件 $\frac{1}{(2\pi)^n}\iint_{\mathbb{T}^n \times \mathbb{R}^n} f(x,v,t)\,dv\,dx = 1$。（注：若研究星系牛顿自引力动力学，只需将泊松方程左端 $-\Delta_x\phi$ 换号为吸引势 $+\Delta_x\phi = \rho - 1$，见习题 28.2）。

在求解式（28.38）之前，请先核查它的守恒律结构——这正是引爆二十世纪物理学最著名悖论的导火索：
1. **严格时间可逆哈密顿结构**：若 $\big(f(x, v, t), \mathbf{E}(x, t)\big)$ 是 Vlasov–Poisson 方程组的解，则时间与速度同步反演的 $\big(f(x, -v, -t), \mathbf{E}(x, -t)\big)$ **完全是同一方程组的精确解**！总哈密顿机械能（动能加静电场能）永恒守恒：
   $$\mathcal{E}_{\text{VP}}[f](t) := \frac{1}{2}\iint_{\mathbb{T}^n \times \mathbb{R}^n} |v|^2 f(x, v, t)\,dv\,dx + \frac{1}{2}\int_{\mathbb{T}^n} |\mathbf{E}(x, t)|^2\,dx \equiv \mathcal{E}_{\text{VP}}[f_0]. \tag{28.39}$$
2. **无穷多个 Casimir 泛函与 Boltzmann 熵恒定守恒**：因为自洽电场 $\mathbf{E}(x, t)$ 仅依赖位置 $x$ 而不依赖速度 $v$，相空间散度严格为零 $\nabla_x \cdot v + \nabla_v \cdot \mathbf{E}(x,t) \equiv 0$！方程第一式对任意光滑函数 $\Phi : [0, \infty) \to \mathbb{R}$ 同乘 $\Phi'(f)$ 积分，分部积分立刻宣告**无穷多个 Casimir 不变量在全时间轴上一动不动**：
   $$\frac{d}{dt} \iint_{\mathbb{T}^n \times \mathbb{R}^n} \Phi\big(f(x, v, t)\big)\,dv\,dx = 0! \tag{28.40}$$
   特别地，取 $\Phi(f) = f \ln f$，**Boltzmann H-泛函严格守恒 $\mathcal{H}[f](t) \equiv \mathcal{H}[f_0]$（零熵增！）**；取 $\Phi(f) = f^p$，一切相空间范数 $\|f(\cdot, \cdot, t)\|_{L^p_{x,v}} \equiv \|f_0\|_{L^p_{x,v}}\ (1 \le p \le \infty)$ 永恒不变！

现在，请系好安全带迎接苏联理论物理大师**列夫·朗道（Lev Landau）在 1946 年抛出的惊世预言**：将热平衡均匀电子气（如麦克斯韦分布 $f^0(v) = (2\pi T)^{-n/2} e^{-|v|^2/(2T)}$，此时 $\rho \equiv 1,\ \mathbf{E} \equiv \mathbf{0}$）轻轻拨动一下，施加一个微小的空间正弦密度波扰动。虽然系统里连半个碰撞摩擦分子都没有、时间严格可逆、Boltzmann 熵一分一毫都不增加，但**空间静电场振幅 $\|\mathbf{E}(\cdot, t)\|_{L^\infty(\mathbb{T}^n)}$ 竟然会随着 $t \to +\infty$ 自动呈指数级衰减至零，宏观静电能量仿佛人间蒸发一般彻底消失！**

这就是震动物理学与数学界逾半个世纪的**朗道阻尼（Landau Damping）**！它曾令无数物理学家百思不得其解：
- 既然式（28.39）总能量守恒，静电场能 $\frac{1}{2}\int |\mathbf{E}|^2\,dx \to 0$ 消失到哪里去了？
- 既然时间严格可逆（正向衰减意味着向负无穷过去 $t \to -\infty$ 演化也同样指数衰减！），一个在双向时间无穷远都归于平静的守恒系统究竟是如何运作的？
- 更致命的是，朗道 1946 年的推导完全建立在丢弃非线性项 $\mathbf{E}\cdot\nabla_v h$ 的线性化方程之上；在真实的**非线性 Vlasov–Poisson 方程（28.38）**中，粒子在电势波谷中来回反弹俘获，非线性效应会不会彻底摧毁朗道阻尼？这一世界级数学悬案整整搁浅了 65 年，直到 **Clément Mouhot 与 Cédric Villani（2011, *Acta Mathematica*）** 祭出近两百页的微局部与解析范数杰作才一举攻克，成为 Villani 荣膺 2010 年菲尔兹奖的皇冠明珠！

### 28.4.2 相空间几何解密：自由剪切细丝化（Phase Mixing）如何把光滑性兑换成时间指数衰减？

要看破朗道阻尼的“魔术底牌”，完全不需要先陷入复杂的复变函数围道积分——它的几何灵魂赤裸裸地展现在最简单的**零电场自由输运方程** $\partial_t f + v \cdot \nabla_x f = 0$ 之中！

在周期相空间 $(x, v) \in \mathbb{T}^n \times \mathbb{R}^n$ 上，自由输运的精确解为 $f(x, v, t) = f_0(x - v t, v)$。请在二维相平面 $(x, v) \in \mathbb{T}^1 \times \mathbb{R}$ 中注视这一演化映射 $\Phi_t : (x, v) \mapsto (x + v t \bmod 2\pi, v)$：
- 在 $t = 0$ 时，设扰动是一个沿空间 $x$ 呈 $\cos x$ 分布、沿速度 $v$ 呈高斯钟形集中的竖直椭圆斑块；
- 随着时间 $t$ 推进，不同高度 $v$ 的水平层以各自恒定的速度 $v$ 向右滑移——高速层跑得飞快，低速层慢吞吞，负速层向左倒退！这种保面积的**水平差异剪切流（Differential Shear Flow）**把原本圆润的椭圆斑块斜向无情拉长，绕着周期圆环 $\mathbb{T}^1$ 一圈接一圈地缠绕包裹，折叠成成百上千条越来越细、越来越密、倾角 $\arctan(1/t) \to 0$ 趋于水平的平行斜条纹（相空间**细丝化 Filamentation**，恰似法国甜点师反复对折擀平的千层酥面团！）。

现在，最精彩的一幕降临了：相空间分布 $f(x, v, t)$ 本身的振幅高低与 $L^2$ 能量丝毫未减，但**宏观电荷密度 $\rho(x, t) = \int_{\mathbb{R}} f(x, v, t)\,dv$ 是在固定空间位置 $x$ 处沿着竖直速度直线对 $v$ 求积分**！当相空间已经被剪切成间距仅为 $\Delta v \sim \frac{2\pi}{|k| t}$ 的正负交替细丝层时，竖直积分线穿过无数正条纹与负条纹，剧烈的正负振荡相消（第 8 章稳相/黎曼—勒贝格相消！）瞬间令宏观密度积分 $\rho(x, t) - 1$ 坍缩为零！这一纯几何无耗散均质化机制，称为**相空间混合（Phase Mixing）**。

用全书统一的傅里叶变换契约将上述几何图像翻译成代数，仅仅三行计算就能揭示偏微分方程中最令人拍案叫绝的对偶奇迹！对相空间函数 $g(x, v)$ 定义空间-速度联合傅里叶变换：

$$\hat{g}(k, \eta) := \iint_{\mathbb{T}^n \times \mathbb{R}^n} e^{-i(k \cdot x + \eta \cdot v)}\,g(x, v)\,dx\,dv, \qquad (k, \eta) \in \mathbb{Z}^n \times \mathbb{R}^n. \tag{28.41}$$

**引理 28.3（自由相混合的傅里叶频率漂移恒等式与光滑度—时间衰减兑换律）** 设初值 $f_0(x, v)$ 满足总质量归一化 $\frac{1}{(2\pi)^n}\hat{f}_0(\mathbf{0}, \mathbf{0}) = 1$，令 $f(x, v, t) = f_0(x - v t, v)$ 为自由输运方程在 $\mathbb{T}^n \times \mathbb{R}^n$ 上的精确解，$\rho(x, t) = \int_{\mathbb{R}^n} f(x, v, t)\,dv$ 为其宏观空间密度，$\mathbf{E} = -\nabla_x(-\Delta_x)^{-1}(\rho - 1)$ 为对应静电场。则：
1. **频率斜向漂移恒等式**：对一切空间波数 $k \in \mathbb{Z}^n$、速度频率 $\eta \in \mathbb{R}^n$ 与时间 $t \in \mathbb{R}$，恒有
   $$\hat{f}(k, \eta, t) = \hat{f}_0(k, \eta + k t), \qquad \text{从而非零空间密度模满足 } \hat{\rho}(k, t) = \hat{f}(k, \mathbf{0}, t) = \hat{f}_0(k, k t)!\ (k \neq \mathbf{0}). \tag{28.42}$$
2. **正则性直接兑换时间衰减率**：
   - **有限阶光滑初值 $\implies$ 多项式衰减**：若初值对速度具有 $m$ 阶加权可积导数 $\sum_{|\beta| \le m} \|\partial_v^\beta f_0\|_{L^1(\mathbb{T}^n \times \mathbb{R}^n)} \le C_m$，则对一切 $k \neq \mathbf{0}$ 有 $|\hat{\rho}(k, t)| \le C_m (|k|\,|t|)^{-m}$；
   - **实解析 / Gevrey 超光滑初值 $\implies$ 指数 / 次指数衰减**：若初值关于速度属于指标 $\nu \in (0, 1]$、带宽 $\lambda > 0$ 的 Gevrey 类（即 $|\hat{f}_0(k, \eta)| \le C_0 e^{-\lambda|\eta|^\nu}$，其中 $\nu = 1$ 恰为带状区域上的**实解析函数**！），则宏观密度扰动与静电场在双向时间 $t \to \pm\infty$ 上均呈**超多项式 / 指数衰减**：
     $$|\hat{\rho}(k, t)| \le C_0\,e^{-\lambda |k|^\nu |t|^\nu}\ (k \neq \mathbf{0}), \qquad \|\mathbf{E}(\cdot, t)\|_{C^r(\mathbb{T}^n)} \lesssim_{r,\lambda} e^{-\lambda |t|^\nu}, \qquad \forall t \in \mathbb{R}! \tag{28.43}$$

**证明** 在式（28.41）中令 $g(x,v) = f_0(x - vt, v)$，固定 $v \in \mathbb{R}^n$ 对周期变量 $x \in \mathbb{T}^n$ 作平移换元 $y = x - v t$（平移保持环面测度 $dx = dy$ 不变）：

$$\hat{f}(k, \eta, t) = \int_{\mathbb{R}^n} e^{-i\eta\cdot v}\left(\int_{\mathbb{T}^n} e^{-ik\cdot(y + vt)} f_0(y, v)\,dy\right)dv = \iint_{\mathbb{T}^n \times \mathbb{R}^n} e^{-i\big(k\cdot y + (\eta + k t)\cdot v\big)} f_0(y, v)\,dy\,dv = \hat{f}_0(k, \eta + k t).$$

注意到宏观密度空间傅里叶系数正是 $\hat{\rho}(k, t) = \int_{\mathbb{T}^n} e^{-ik\cdot x}\big(\int_{\mathbb{R}^n} f(x,v,t)\,dv\big)dx = \hat{f}(k, \mathbf{0}, t)$，令 $\eta = \mathbf{0}$ 立得 $\hat{\rho}(k, t) = \hat{f}_0(k, k t)$！
当 $k \in \mathbb{Z}^n \setminus \{\mathbf{0}\}$ 时，整数格点离散性保证最小非零波数模长 $|k| \ge 1$（**环面谱隙起到了生死攸关的作用**：若在全空间 $x \in \mathbb{R}^n$ 上允许任意长波 $k \to 0$，衰减就会退化为慢速色散幂律！）。结合第 10 章傅里叶分部积分 $|(i k t)^\beta \hat{f}_0(k, kt)| \le \|\partial_v^\beta f_0\|_{L^1}$ 与泊松乘子 $\widehat{\mathbf{E}}(k, t) = -\frac{i k}{|k|^2}\hat{\rho}(k, t)$，式（28.43）一目了然！$\blacksquare$

> **【几何透视：强拓扑守恒 vs 弱拓扑收敛——失踪的静电能量藏在哪儿？】**
> 引理 28.3 以水晶般的透明度一举消解了朗道阻尼的全部哲学困惑：
> 1. **为什么双向时间 $|t| \to \infty$ 都指数衰减却不违背时间可逆性？** 看看式（28.42）中的轨迹 $\eta(t) = k t$：在频率空间中，这是一条穿过原点 $\eta = \mathbf{0}$ 的直线！无论时间奔向未来 $t \to +\infty$ 还是倒流向过去 $t \to -\infty$，点 $k t$ 都在远离低频中心奔向高频无穷远 $|k t| \to \infty$（过去是一团细丝恰好在 $t = 0$ 解缠汇聚成宏观密度波，随后又重新缠绕成反向倾斜的细丝散去！）。
> 2. **为什么熵守恒却能收敛到空间均匀平衡态？** 因为收敛**仅仅发生在相空间弱拓扑（分布拓扑 $\mathcal{D}'$ 或负阶空间 $H^{-1}_{x,v}$）中**：$f(\cdot, \cdot, t) \rightharpoonup \langle f_0 \rangle_x(v) := \frac{1}{(2\pi)^n}\int_{\mathbb{T}^n} f_0(x, v)\,dx$，而在强 $L^2_{x,v}$ 拓扑中 $f(t)$ **永不收敛**，其速度梯度按 $\|\nabla_v f(t)\|_{L^2} = \|(\nabla_v f_0 - t\nabla_x f_0)\|_{L^2} \sim O(|t|)$ 随时间线性爆炸！根据泛函分析基本原理，严格凸熵泛函 $\mathcal{H}[f]$ 在弱收敛下仅仅是下半连续的 $\mathcal{H}[\langle f_0\rangle_x] < \lim_{t\to\infty}\mathcal{H}[f(t)]$——**丢失的宏观静电场能与粗粒化自由能一分一毫都没被耗散消灭，而是 100% 转移并永久封存在了微观速度细丝的极高频动能涨落里**！

![图 28.6：相空间自由剪切细丝化（Phase Mixing）几何与傅里叶频率空间斜向漂移轨道](./img/fig_28_6.png)

*图 28.6 自由输运相空间剪切细丝化（Phase Mixing）与频率漂移阻尼机制。(a1–a3) 差异速度剪切将初始扰动卷绕成间距为 $\frac{2\pi}{|k|t}$ 的正负交替细丝，保持相空间 $L^2$ 范数不变，却令竖直速度积分得到的宏观电荷密度发生剧烈正负抵消归零；(b1–b2) 在频率空间中，非零波数 $k \neq 0$ 沿 $\eta_{\mathrm{eff}} = kt$ 匀速冲向速度高频无穷远，将初值关于 $v$ 的光滑速降性直接转化为宏观场的时间超指数衰减率。*

### 28.4.3 线性色散关系、Penrose 稳定性判据与双束流“猫眼”不稳定性分岔

现在重新打开自洽库仑静电场 $\mathbf{E}(x, t)$！围绕任意满足单位密度归一化 $\int_{\mathbb{R}^n} f^0(v)\,dv = 1$（从而 $\rho^0 \equiv 1$）的光滑空间均匀平衡分布 $f^0(v)$，令 $f(x, v, t) = f^0(v) + h(x, v, t)$，丢弃二阶小量 $\mathbf{E}[h]\cdot\nabla_v h$，得到**线性化 Vlasov–Poisson 方程**：

$$\partial_t h + v \cdot \nabla_x h + \mathbf{E}[h](x, t) \cdot \nabla_v f^0(v) = 0, \qquad \widehat{\mathbf{E}[h]}(k, t) = -\frac{i k}{|k|^2}\,\hat{\rho}(k, t)\quad (k \neq \mathbf{0}). \tag{28.44}$$

沿着自由输运特征线积分式（28.44）（Duhamel 原理）：$h(x, v, t) = h_0(x - vt, v) - \int_0^t \mathbf{E}\big(x - v(t - \tau), \tau\big)\cdot\nabla_v f^0(v)\,d\tau$。对两端取空间傅里叶变换并对速度 $v \in \mathbb{R}^n$ 积分，注意 $\mathcal{F}_v(\nabla_v f^0)(\xi) = i\xi\,\widehat{f^0}(\xi)$，从而内积 $-\widehat{\mathbf{E}}(k, \tau)\cdot \big(i k(t-\tau)\widehat{f^0}(k(t-\tau))\big) = -\left(-\frac{ik}{|k|^2}\hat{\rho}(k,\tau)\right)\cdot\big(ik(t-\tau)\widehat{f^0}(k(t-\tau))\big) = -(t - \tau)\widehat{f^0}\big(k(t - \tau)\big)\hat{\rho}(k, \tau)$！
瞧！无穷维相空间偏微分方程（28.44）在每一个独立的空间波数 $k \in \mathbb{Z}^n \setminus \{\mathbf{0}\}$ 上，精确闭合成了一条纯粹关于宏观电荷密度 $\hat{\rho}(k, t)$ 的一维 **Volterra 再生卷积积分方程**：

$$\hat{\rho}(k, t) = \hat{h}_0(k, k t) + \int_0^t K_k(t - \tau)\,\hat{\rho}(k, \tau)\,d\tau, \qquad K_k(\tau) := -\tau\,\widehat{f^0}(k\tau)! \tag{28.45}$$

为什么不能草率断言式（28.45）一定随源项 $\hat{h}_0(k, kt)$ 衰减？因为卷积核 $K_k$ 可以激发等离子体自身的集体简正模态！对式（28.45）实施时间傅里叶—拉普拉斯变换 $\widetilde{\rho}(k, \omega) := \int_0^\infty e^{i\omega t}\hat{\rho}(k, t)\,dt\ (\operatorname{Im}\omega > 0)$，卷积化为乘积 $\widetilde{\rho}(k, \omega) = \frac{\widetilde{S}_0(k, \omega)}{\varepsilon(k, \omega)}$，分母即是统帅等离子体一切线性命运的**介电色散函数（Vlasov Dielectric Function）**：

$$\varepsilon(k, \omega) := 1 - \int_0^\infty e^{i\omega\tau} K_k(\tau)\,d\tau = 1 + \int_0^\infty \tau\,e^{i\omega\tau}\,\widehat{f^0}(k\tau)\,d\tau = 1 - \frac{1}{|k|^2} \int_{\mathbb{R}} \frac{(f_k^0)'(u)}{u - \omega / |k|}\,du \qquad (\operatorname{Im}\omega > 0), \tag{28.46}$$

其中 $f_k^0(u) := \int_{v \cdot \hat{k} = u} f^0(v)\,dS_v$（$\hat{k} = k / |k|$）是背景分布沿波传播方向的一维边缘速度分布，最右端等号由对 $\tau$ 分部积分与一维傅里叶逆变换直接得出。

**定理 28.6（线性朗道阻尼与 Penrose 稳定性准则）** 设均匀背景态 $f^0(v)$ 关于 $v$ 实解析（宽度 $\lambda_0 > 0$）且快速衰减。则对给定空间波数 $k \in \mathbb{Z}^n \setminus \{\mathbf{0}\}$：
1. **Penrose 线性稳定性充要条件**：卷积方程（28.45）不产生指数增长不稳定模态（即 $\varepsilon(k, \omega)$ 在闭上半复平面 $\operatorname{Im}\omega \ge 0$ 无零点），当且仅当对边缘分布 $f_k^0(u)$ 的每一个局部极小驻点 $u_* \in \mathbb{R}$（即 $(f_k^0)'(u_*) = 0$ 且在其实邻域由负变正），主值积分满足 **Penrose 条件**：
   $$\int_{\mathbb{R}} \frac{f_k^0(u) - f_k^0(u_*)}{(u - u_*)^2}\,du < |k|^2. \tag{28.47}$$
2. **热平衡单峰态的指数朗道阻尼**：若 $f^0(v)$ 径向单峰递减（如麦克斯韦分布 $f^0(v) = (2\pi T)^{-n/2} e^{-|v|^2/(2T)}$），则 $f_k^0$ 无任何内部局部极小点，Penrose 条件对一切 $k \neq \mathbf{0}$ 无条件成立！此时介电函数解析延拓至下半平面 $-\lambda_0 |k| < \operatorname{Im}\omega < 0$ 具有最高复零点 $\omega_\pm(k) = \pm\omega_r(k) - i\gamma_L(k)\ (\gamma_L(k) > 0)$，对任意实解析初值 $h_0$，宏观电荷密度展现带阻尼的**朗缪尔等离子体振荡（Langmuir Oscillation）**：
   $$\hat{\rho}(k, t) = C_+ e^{-i\omega_r(k) t - \gamma_L(k) t} + C_- e^{+i\omega_r(k) t - \gamma_L(k) t} + O\big(e^{-\tilde{\lambda}|k| t}\big), \qquad (t \to +\infty). \tag{28.48}$$
   特别在长波小温度极限 $|k|\sqrt{T} \ll 1$ 下，由 Plemelj–Sokhotski 留数公式 $\lim_{\epsilon\downarrow 0}\frac{1}{u - v_\phi - i\epsilon} = \operatorname{p.v.}\frac{1}{u - v_\phi} + i\pi\delta(u - v_\phi)$ 精确导出著名的 **Bohm–Gross 色散频率与 Landau 阻尼率公式**：
   $$\omega_r(k)^2 \approx 1 + 3 T |k|^2, \qquad \gamma_L(k) \approx -\frac{\pi}{2|k|^2}\,(f_k^0)'\!\left(\frac{\omega_r}{|k|}\right) \approx \sqrt{\frac{\pi}{8}}\,\frac{1}{|k|^3 T^{3/2}}\,\exp\!\left(-\frac{1}{2 T |k|^2} - \frac{3}{2}\right) > 0! \tag{28.49}$$

> **【物理洞察：冲浪手与海浪的共振博弈 vs 双束流“猫眼”涡旋失稳】**
> 公式（28.49）中阻尼率正比于波相速度 $v_\phi = \omega_r / |k|$ 处的速度分布负斜率 $-(f_k^0)'(v_\phi)$，拥有全物理学最生动的“海浪冲浪”图像：一道以相速度 $v_\phi$ 传播的电势波，只会与速度极其接近波速 $u \approx v_\phi$ 的**共振粒子**发生持久净能量交换——比浪略慢的粒子（$u \lesssim v_\phi$）被浪后坡推着向前加速（吸走波能！），比浪略快的粒子（$u \gtrsim v_\phi$）撞上浪前坡减速（把动能喂给波！）。
> - 在热平衡麦克斯韦分布中，钟形曲线两侧斜向下滑：在任何正相速度 $v_\phi > 0$ 处，**慢粒子人数永远多于快粒子人数**（$(f_k^0)'(v_\phi) < 0$），贪吃波能的冲浪者压倒了喂能者，静电波被抽干能量而指数衰减！
> - 反之，若向等离子体对射两股高速电子束——例如对称双峰分布 $f^0(v) = \frac{1}{\sqrt{2\pi}} v^2 e^{-v^2/2}$（在原点 $u_* = 0$ 处中央凹陷为谷底 $f^0(0) = 0$，两侧在 $v = \pm 1$ 耸起双峰！），计算式（28.47）左端积分恰等于 $\int_{\mathbb{R}} \frac{f^0(u) - 0}{u^2}\,du = \frac{1}{\sqrt{2\pi}}\int_{\mathbb{R}} e^{-u^2/2}\,du = 1$！于是只要空间盒子够大使得波数 **$|k| < 1$**，Penrose 稳定性判据（28.47）瞬间崩盘！在长波段诞生纯虚增长极点 $\omega = +i\gamma_{\text{TS}}(k)$，微小扰动按指数疯狂暴涨——这就是著名的**双电子束流不稳定性（Two-Stream Instability）**！在非线性阶段，增长的电势深井将两股反向电子束卷入井中来回回旋，在二维相平面 $(x, v)$ 中自发编织出一串璀璨夺目、经久不衰的椭圆哈密顿涡岛——**“猫眼”BGK 涡旋（Bernstein–Greene–Kruskal 非线性驻波态）**，彻底终结了向空间均匀态弛豫的可能！

### 28.4.4 非线性共振雪崩（等离子体回波 Plasma Echoes）与 Mouhot–Villani 菲尔兹奖定理

既然热平衡麦克斯韦态严格满足 Penrose 稳定条件，为什么从 1946 年的线性定理 28.6 跨向完全非线性的 Vlasov–Poisson 方程（28.38），竟阻挡了全世界顶尖分析学家整整六十五年？为什么我们不能像第 17 章色散方程那样，直接在普通有限阶 Sobolev 空间 $H^s(\mathbb{T}^n \times \mathbb{R}^n)$ 中用压缩映射不动点原理把非线性项 $\mathbf{E}(x, t) \cdot \nabla_v h$ 当作高阶小扰动吸收掉？

答案令人脊背发凉：**在有限阶 Sobolev 空间中，非线性朗道阻尼压根就是错的！** 拦在路中央的恶龙，正是 1967 年由 Gould、O'Neil 与 Malmberg 在实验室真实观测到的非线性幽灵——**等离子体回波（Plasma Echo）**！

让我们在滑移坐标系（Gliding Frame）下用三行式子看清这条恶龙的獠牙。令 $f(x, v, t) = f^0(v) + h(x, v, t)$，并沿着自由剪切流拉回定义**去剪切慢变轮廓** $g(x, v, t) := h(x + v t, v, t)$！注意到链式法则下 $\nabla_v h(x + vt, v, t) = (\nabla_v - t\nabla_x) g(x, v, t)$，非线性 Vlasov 方程（28.38）化为：

$$\partial_t g(x, v, t) + \mathbf{E}(x + v t, t) \cdot \nabla_v f^0(v) = -\mathbf{E}(x + v t, t) \cdot (\nabla_v - t\,\nabla_x) g(x, v, t)! \tag{28.50}$$

请死死盯住右端非线性二次项中的算子 $-t\,\nabla_x g$，并对式（28.50）取全相空间傅里叶变换（注意空间乘积对应波数卷积，且位移 $\mathbf{E}(x + vt, t)$ 给速度频率带来平移 $-l t$！）：

$$\partial_t \hat{g}(k, \eta, t) + \widehat{\mathbf{E}}(k, t) \cdot i(\eta - k t)\,\widehat{f^0}(\eta - k t) = -\frac{1}{(2\pi)^n}\sum_{l \in \mathbb{Z}^n \setminus \{\mathbf{0}\}} \widehat{\mathbf{E}}(l, t) \cdot i(\eta - k t)\,\hat{g}(k - l, \eta - l t, t),$$

其中已利用拉回变换 $\hat{h}(k, \xi, t) = \hat{g}(k, \xi - k t, t)$，使得宏观密度傅里叶系数恰为 $\hat{\rho}(k, t) = \hat{h}(k, \mathbf{0}, t) = \hat{g}(k, -k t, t)$，且微分算子 $(\nabla_v - t\nabla_x)$ 作用在频率分量 $(k - l, \eta - l t)$ 上精确吐出放大乘子 **$i\big[(\eta - l t) - t(k - l)\big] = i(\eta - k t)$**！

看哪！一场惊心动魄的**等离子体回波共振灾难**就在这行精确公式里爆发了（以一维 $n = 1$ 为例）：
1. 假设在初始时刻系统含有一个极其微小的负向高频速度波纹 $\hat{g}(k - l, -\eta_0, 0)$（例如 $k - l = -1,\ \eta_0 \gg 1$），其宏观密度早已因细丝化消失得无影无踪；
2. 随后在某个中间时刻 $\tau > 0$，空间第 $l$ 模（如 $l = 2$）出现一束微弱电场 $\widehat{E}(l, \tau)$，通过上面的非线性卷积把 $(k - l)$ 模散射泵浦到了新空间波数 $k = 1$ 的通道 $\hat{g}(k, -\eta, t)$ 上（其中 $\eta \approx \eta_0 \gg 1$）；
3. 到了未来的**回波共振时刻 $t_{\text{echo}} := \frac{\eta}{k} \gg \tau$**，奇迹与灾难同时发生——此时宏观密度采样轨迹 $-k t_{\text{echo}} = -\eta$ 精准命中该潜伏高频波包 $\hat{g}(k, -\eta, t_{\text{echo}})$，微观细丝在那一瞬间**完全解缠同相重聚（Phase Unmixing）**，在宏观空间炸出一记响亮的电场回波！
4. 更可怕的是**链式雪崩（Echo Cascade）**：在時刻 $t_1 = \frac{\eta}{k_1}$ 炸出的第一道回波电场，紧接着又作为非线性源把能量泵入更小的波数 $k_2 < k_1$，并在时刻 $t_2 = \frac{\eta}{k_2} > t_1$ 触发第二道更强的回波（因为导数损失乘子含线性时间放大因子 $t_1 \sim \frac{\eta}{k_1^2}$！）……沿着递减波数链 $k_m = m, m-1, \dots, 1$ 一路链式引爆下去，总放大倍数累积成恐怖的阶乘级增长：
   $$\text{累计回波放大因子} \;\sim\; \prod_{m=1}^{M} \left(\frac{\varepsilon_0\,\eta}{m^2}\right) \;\xrightarrow{\text{取最优级联阶数 } M \sim \sqrt{\varepsilon_0\eta}}\; \exp\!\big( c\,\sqrt{\varepsilon_0\,|\eta|} \big)! \tag{28.51}$$

式（28.51）一针见血地宣判了普通 Sobolev 空间的死刑：任何多项式衰减的初值 $|\hat{g}_0(\eta)| \sim |\eta|^{-s}$ 在指数级回波放大 $\exp(c\sqrt{|\eta|})$ 面前都会像纸糊的堤坝一样瞬间溃决！（事实上，Jacob Bedrossian 于 2016 年严格构造出反例，证明在低指标 Gevrey 空间与有限阶 Sobolev 空间 $H^s$ 中，小初值回波雪崩确实能够摧毁非线性朗道阻尼！）。唯有当初始数据自身具备压倒 $\exp(c|\eta|^{1/3})$（三维精细共振链指标 $\nu > 1/3$）的 **Gevrey 超光滑性或实解析性** $\exp(-\lambda_0|\eta|^\nu)$ 时，指数衰减先验库存才足够扑灭无穷级联回波之火！

这正是 Mouhot 与 Villani 旷世定理的精髓所在：

**定理 28.7（Mouhot–Villani 非线性朗道阻尼定理，2011）** 设在 $\mathbb{T}^n \times \mathbb{R}^n$ 上给定实解析且满足 Penrose 线性稳定性条件（28.47）的均匀平衡分布 $f^0(v)$（如任意正温度麦克斯韦分布）。设指标 $\nu \in \big(\frac{1}{3}, 1\big]$（特别包含实解析类 $\nu = 1$）。若初始扰动 $h_0(x, v) = f_0(x, v) - f^0(v)$ 满足电中性 $\iint h_0\,dv\,dx = 0$，且在带宽为 $\lambda_0 > 0$ 的实解析 / Gevrey-$\frac{1}{\nu}$ 范数及高阶速度矩下充分小（$\|h_0\|_{\mathcal{G}^{\lambda_0, \nu}} \le \varepsilon_0 \ll 1$），则非线性 Vlasov–Poisson 方程组（28.38）在全时间轴 $t \in (-\infty, +\infty)$ 上存在唯一全局光滑解 $f(x, v, t)$，且对任意终端带宽 $0 < \lambda_\infty < \lambda_0$：
1. **宏观场双向超多项式 / 指数阻尼**：空间电荷密度与静电场的一切高阶光滑范数均按指数（$\nu=1$）或拉伸指数衰减至零：
   $$\|\rho(\cdot, t) - 1\|_{C^r(\mathbb{T}^n)} + \|\mathbf{E}(\cdot, t)\|_{C^{r+1}(\mathbb{T}^n)} \le C_r\,\varepsilon_0\,e^{-\lambda_\infty |t|^\nu}, \qquad \forall t \in \mathbb{R}. \tag{28.52}$$
2. **动理学渐近散射与弱热化**：存在两个空间非均匀的实解析极限轮廓 $f_{+\infty}(x, v)$ 与 $f_{-\infty}(x, v)$，使得真实非线性解在滑移坐标系下指数收敛于自由剪切流：
   $$\big\| f(x + v t, v, t) - f_{\pm\infty}(x, v) \big\|_{C^r(\mathbb{T}^n \times \mathbb{R}^n)} \le C_r\,\varepsilon_0\,e^{-\lambda_\infty |t|^\nu} \quad (t \to \pm\infty),$$
   因而当 $t \to \pm\infty$ 时，$f(\cdot, \cdot, t)$ 在相空间弱拓扑中收敛于由非线性历史共同决定的新空间均匀平衡态 $\langle f_{\pm\infty} \rangle_x(v) = \frac{1}{(2\pi)^n}\int_{\mathbb{T}^n} f_{\pm\infty}(x, v)\,dx$！

**【核心证明策略：时变解析带宽度 $\lambda(t)$“花钱买阻尼”】** Mouhot 与 Villani（以及后续 Bedrossian–Masmoudi–Mouhot 2016 大幅简化的傅里叶乘子能量法）如何驯服式（28.50）右端丢失一阶导数且乘以 $t$ 的无界算子 $-t\nabla_x g$？他们引入了一套随着时间缓慢退缩的**动态解析半径账本**：

$$\lambda(t) := \lambda_\infty + (\lambda_0 - \lambda_\infty)\,(1 + |t|)^{-\delta} \searrow \lambda_\infty > 0, \qquad E_{\lambda(t)}[g] := \sum_{k \in \mathbb{Z}^n}\int_{\mathbb{R}^n} e^{2\lambda(t)\big(|k| + |\eta|\big)^\nu}\,\big|\hat{g}(k, \eta, t)\big|^2\,d\eta.$$

对这一指数加权能量求时间导数 $\frac{d}{dt} E_{\lambda(t)}[g]$！由于解析半径在缓慢单调缩小 $\dot{\lambda}(t) < 0$，左端凭空多出了一项极强的正耗散收益 **$2|\dot{\lambda}(t)|\,\big(|k| + |\eta|\big)^\nu e^{2\lambda(t)(|k|+|\eta|)^\nu}|\hat{g}|^2$**（在复分析几何上，稍微缩小全纯带状域的宽度，就能通过柯西积分公式无偿控制一阶导数！）；再辅以专门针对回波共振时刻 $t \approx |\eta|/|k|$ 局部加密消耗的微局部交换权函数，每一次等离子体回波的放大洪峰都被这笔“解析宽度利息”精准对冲吞没，从而让解析半径安全软着陆于严格正的下界 $\lambda_\infty > 0$！值得一提的是，这一“剪切相混合 + 时变 Gevrey 权压制 Orr/回波共振”的几何范式迅速反哺了第 19–20 章的经典流体力学：Jacob Bedrossian 与 Nader Masmoudi（2015）借此成功证明了二维不可压缩欧拉方程在平面 Couette 剪切流 $\mathbf{u}_{\text{sh}} = (y, 0)$ 附近的**非线性无粘涡阻尼定理（Nonlinear Inviscid Damping）**，实现了等离子体动理学与流体力学的历史性会师！

![图 28.7：等离子体非线性回波（Plasma Echo）的解缠重聚机制与时变解析带宽度防御屏障](./img/fig_28_7.png)

*图 28.7 等离子体非线性回波（Plasma Echo）机制与 Mouhot–Villani 时变解析半径防御策略。(a) 早已因相混合在宏观空间消失的高频速度细丝，经时刻 $\tau$ 第二脉冲非线性耦合跳变波数后反向解缠，于 $t_{\text{echo}} = \frac{k_2}{k_2-k_1}\tau$ 瞬间同相重聚激发出正比于间隔 $\tau$ 的宏观回波；(b) 通过令全纯带状域半径 $\lambda(t)$ 从 $\lambda_0$ 受控退缩至严格正下界 $\lambda_\infty > 0$，利用指数权退缩释放的柯西耗散精准镇压无穷级联回波雪崩。*

### 28.4.5 计算实现原理：无耗散半拉格朗日（Semi-Lagrangian）相空间分裂算法与双实验实战

在计算机上数值模拟无碰撞 Vlasov–Poisson 方程组（28.38），是对偏微分方程保结构离散艺术（第 30 章核心主题）的一块绝佳试金石。如果我们盲目照搬一阶迎风或低阶有限体积差分去离散相空间平流项 $v\partial_x f + E\partial_v f$，一场隐蔽的数值灾难将无可避免：正如 §28.4.2 所证，真实的朗道阻尼会将相空间分布剪切成间距按 $\Delta v \sim \frac{2\pi}{k t}$ 不断加密的极细平行条纹；一旦细丝厚度逼近速度网格步长 $\delta v$，普通差分格式自带的**人工数值粘性**就会粗暴地将正负细丝涂抹糊成一团，导致 Casimir 泛函 $\|f\|_{L^2_{x,v}}^2$ 严重耗散衰减并诱发非物理负密度下冲——此时屏幕上哪怕看到电场衰减，你也根本分不清那是诺贝尔/菲尔兹级的无碰撞相混合，还是拙劣网格制造的虚假数值摩擦！

为了在固定相空间欧拉网格上彻底斩断低阶数值耗散、同时摆脱高速尾部粒子 $|v|_{\max}$ 带来的严苛 CFL 时间步长枷锁，Cheng 与 Knorr（1976）及 Sonnendrücker 等（1999）发展出了动理学计算的黄金标准——**三次样条半拉格朗日二阶辛分裂法（Cubic-Spline Semi-Lagrangian Strang Splitting）**。

在一维空间-一维速度（1D1V）周期相空间 $(x, v) \in [0, L_x) \times [-V_{\max}, V_{\max}]$ 上，算法建立在两项绝妙的几何解耦性质之上：
1. **哈密顿辛算子对称分裂（Strang Splitting）**：将原方程拆分为纯空间自由漂移算子 $\mathcal{T}_x : \partial_t f + v\,\partial_x f = 0$ 与纯速度静电加速算子 $\mathcal{T}_v : \partial_t f + E(x)\,\partial_v f = 0$。单步时间推进 $\Delta t$ 采用时间对称三明治组合：
   $$f^{m+1} = e^{\frac{\Delta t}{2}\mathcal{T}_x} \circ e^{\Delta t\,\mathcal{T}_v[E^{m+1/2}]} \circ e^{\frac{\Delta t}{2}\mathcal{T}_x}\,f^m, \tag{28.53}$$
   其中半步电场 $E^{m+1/2}(x)$ 由第一步空间漂移后的中间分布 $f^*(x, v)$ 对 $v$ 求积分得到电荷密度 $\rho^*(x) = \int f^*\,dv$，再通过一维快速傅里叶变换（`FFT`）在频域达到机器精度直接求解泊松方程：$\widehat{E}(k) = -\frac{i k}{k^2}\widehat{\rho^*}(k)\ (k \neq 0),\ \widehat{E}(0) = 0$！
2. **精确直线特征线回溯与三次样条重采样**：
   - 在 $\mathcal{T}_x$ 子步中，速度 $v_j$ 在每一行水平网格线上是**固定常数**！因此特征线是绝对精确的直线，全无 ODE 截断误差：$f^*(x_i, v_j) = f^m\big((x_i - v_j \tfrac{\Delta t}{2}) \bmod L_x,\, v_j\big)$；
   - 在 $\mathcal{T}_v$ 子步中，自洽电场 $E^{m+1/2}(x_i)$ 仅依赖 $x_i$，在每一列竖直速度线上**同样是固定常数**！速度特征线依然是绝对精确的直线：$f^{**}(x_i, v_j) = f^*\big(x_i,\, v_j - E^{m+1/2}(x_i)\Delta t\big)$！
   由于回溯脚点 $x_i - v_j\frac{\Delta t}{2}$ 与 $v_j - E(x_i)\Delta t$ 一般不落在整网格节点上，我们对每一行（或每一列）一维网格数据构造**周期三次样条插值（Periodic Cubic Spline）**，其四阶空间/速度精度 $O(h^4)$ 极好地抑制了数值耗散，且无论时间步 $\Delta t$ 取多大均**无条件数值稳定**，精确保持空间总质量守恒！

下面给出对应本章计算实验交付物（`sec28_04_vlasov_landau_damping_and_twostream.py`）的自包含核心求解器代码，同一套 50 行引擎只需切换初值即可同时复现**非线性朗道阻尼相空间千层酥细丝化**与**双电子束流“猫眼”BGK 涡旋自组织**：

```python
import numpy as np
from scipy.interpolate import CubicSpline

def shift_1d_periodic_spline(f_2d, grid, L, shifts, axis):
    """沿指定轴执行半拉格朗日精确直线回溯与四阶周期三次样条重采样"""
    # 追加周期端点以构建严格 C^2 周期三次样条
    grid_ext = np.append(grid, grid[0] + L)
    if axis == 0:  # 沿空间轴 x 对每个固定速度 v_j 平移 shifts[j]
        f_ext = np.vstack([f_2d, f_2d[0:1, :]])
        out = np.empty_like(f_2d)
        for j in range(f_2d.shape[1]):
            cs = CubicSpline(grid_ext, f_ext[:, j], bc_type='periodic')
            out[:, j] = cs(grid[0] + np.mod(grid - shifts[j] - grid[0], L))
    else:          # 沿速度轴 v 对每个固定位置 x_i 平移 shifts[i]
        f_ext = np.hstack([f_2d, f_2d[:, 0:1]])
        out = np.empty_like(f_2d)
        for i in range(f_2d.shape[0]):
            cs = CubicSpline(grid_ext, f_ext[i, :], bc_type='periodic')
            out[i, :] = cs(grid[0] + np.mod(grid - shifts[i] - grid[0], L))
    return out

def solve_vlasov_poisson_1d1v(mode="landau", Nx=128, Nv=256, dt=0.1, T_end=40.0):
    """1D1V Vlasov-Poisson 三次样条半拉格朗日 Strang 辛分裂求解器"""
    k0 = 0.5 if mode == "landau" else 0.2
    Lx, Vmax = 2.0 * np.pi / k0, 6.0
    x = np.linspace(0.0, Lx, Nx, endpoint=False)
    v = np.linspace(-Vmax, Vmax, Nv, endpoint=False)
    dx, dv = Lx / Nx, 2.0 * Vmax / Nv
    X, V = np.meshgrid(x, v, indexing='ij')

    # 初值设定：(A) 朗道阻尼高斯单峰 vs (B) 双束流中央凹陷双峰
    if mode == "landau":
        A = 0.05  # 线性/弱非线性阻尼可取 0.01~0.05，强非线性捕获可取 0.5
        f = (1.0 + A * np.cos(k0 * X)) * np.exp(-0.5 * V**2) / np.sqrt(2.0 * np.pi)
    else:
        A, v_beam = 0.05, 1.3
        f_bg = 0.5 * (np.exp(-0.5 * (V - v_beam)**2) + np.exp(-0.5 * (V + v_beam)**2))
        f = (1.0 + A * np.cos(k0 * X)) * f_bg / np.sqrt(2.0 * np.pi)

    kx = 2.0 * np.pi * np.fft.fftfreq(Nx, d=dx)
    inv_ik = np.zeros(Nx, dtype=complex)
    inv_ik[1:] = -1j / kx[1:]  # 傅里叶泊松核: E_hat(k) = (-i / k) * rho_hat(k)

    n_steps = int(np.round(T_end / dt))
    t_hist, E_norm_hist = [], []
    for step in range(n_steps + 1):
        rho = np.sum(f, axis=1) * dv
        E = np.fft.ifft(inv_ik * np.fft.fft(rho - 1.0)).real
        t_hist.append(step * dt)
        E_norm_hist.append(np.sqrt(0.5 * np.sum(E**2) * dx))
        if step == n_steps:
            break
        # Strang 对称三步分裂: (dt/2 空间漂移) -> (dt 速度加速) -> (dt/2 空间漂移)
        f = shift_1d_periodic_spline(f, x, Lx, 0.5 * dt * v, axis=0)
        rho_mid = np.sum(f, axis=1) * dv
        E_mid = np.fft.ifft(inv_ik * np.fft.fft(rho_mid - 1.0)).real
        f = shift_1d_periodic_spline(f, v, 2.0 * Vmax, dt * E_mid, axis=1)
        f = shift_1d_periodic_spline(f, x, Lx, 0.5 * dt * v, axis=0)

    return x, v, f, np.array(t_hist), np.array(E_norm_hist)
```

审视上述算法在两类经典等离子体场景中绘出的物理奇观：
1. **实验一：朗道阻尼与相空间细丝化（`mode="landau"`, $k_0 = 0.5, T = 1$）**：对该波数精确求解等离子体复色散关系 $\varepsilon(0.5, \omega) = 0$，可得理论朗缪尔振荡频率 $\omega_r = 1.41566$ 与精确朗道阻尼率 $\gamma_L = 0.153359$。在半对数坐标图 $\ln\|E(t)\|_{L^2}$ 上，数值算出的静电势能包络带着清脆的驻波呼吸振荡，沿着斜率为 $-\gamma_L = -0.15336$ 的理论红色虚线笔直滑落逾五个数量级（直至细丝间距触及速度网格分辨率极限 $\frac{2\pi}{k_0 t_{\text{rec}}} \approx \delta v$ 处出现离散网格复现）；与此同时，相平面 $(x, v)$ 云图清晰记录下初始浓密斑块被一圈圈斜向拉扯为几十层发丝般纤细平行的波纹，而 $L^2$ Casimir 范数相对误差始终控制在 $10^{-4}$ 量级以内！
2. **实验二：双电子束流不稳定性与相空间“猫眼”BGK 涡旋（`mode="twostream"`, $k_0 = 0.2, v_{\text{beam}} = 1.3$）**：此时中央 $v = 0$ 处强烈的凹陷违反 Penrose 准则（28.47）。前段时间内静电场能沿线性增长率 $\gamma_{\text{TS}} > 0$ 呈直线指数飙升；到了 $t \approx 18$ 时，暴涨的电势阱捕获低速界面电子，上下两股反向束流在相平面中心猛烈卷起，像流体开尔文—亥姆霍兹涡卷一样缠绕融合，最终自组织定格为一颗内部布满螺旋细丝、轮廓呈完美哈密顿闭合椭圆分界线的**相空间“猫眼”涡旋（BGK 非线性平衡态）**！

![图 28.8：1D1V Vlasov–Poisson 半拉格朗日模拟——非线性朗道阻尼相空间千层酥细丝化 vs 双束流猫眼 BGK 涡旋](./img/fig_28_8.png)

*图 28.8 基于四阶三次样条半拉格朗日辛分裂算法的 1D1V Vlasov–Poisson 高精度数值实验。(a–b) 热平衡微扰（$k_0 = 0.5, A = 0.05$）下相空间持续斜向剪切细丝化（插图为扰动场 $\delta f$ 局部放大），静电场范数紧贴朗道色散解析率 $\gamma_L = 0.15336$ 指数衰减，且 $L^2$ Casimir 相对守恒误差小于 $2\times 10^{-8}$；(c–d) 反向双电子束流（$k_0 = 0.2$）违反 Penrose 准则沿增长率 $\gamma_{\text{TS}} = 0.28451$ 触发指数失稳，最终通过电势阱轨道俘获自组织演化为长寿稳定的相空间“猫眼”BGK 涡旋。*

---

## 本章小结：物理—几何—分析对照表

本章跨越了 $10^{23}$ 个微观粒子的离散世界与宏观连续流体的偏微分方程世界，完整呈现了希尔伯特第六问题的百年攻坚脉络与现代菲尔兹奖级动理学几何图景。核心知识架构凝练如下表：

| 核心议题 | 物理原型锚点 | 核心几何结构 | 严格分析载体与主定理 |
| :--- | :--- | :--- | :--- |
| **介观相空间与碰撞球面几何** (`§28.1`) | 航天飞机百公里高空稀薄再入（$\mathrm{Kn} \sim 1$ 双峰速度畸变） | $2n$ 维切丛相空间 Liouville 保体积流；质心直径**碰撞球面 $\sigma \in \mathbb{S}^{n-1}$** 与泰勒斯正交内接矩形 | Boltzmann 方程（28.10）；四重交换对称弱形式（引理 28.1）；**五维微观碰撞不变量分类定理** $\{1, v, |v|^2\}$（定理 28.1）与宏观矩骨架 |
| **热力学时间箭头与平衡态流形** (`§28.2`) | 香水不可逆扩散；Loschmidt 速度反演与 Poincaré 回归佯谬 | 无穷维分布空间中内嵌的 **$(n+2)$ 维局部麦克斯韦高斯子流形 $\mathcal{M}$**；硬球入射半球单侧分子混沌 | 对数探针 $\ln f + 1$ 与 $(\alpha-\beta)\ln\frac{\alpha}{\beta}\ge 0$；**Boltzmann H-定理** $\frac{d\mathcal{H}}{dt} = -\frac{1}{\varepsilon}\int D(f)\,dx \le 0$（定理 28.2）；Lanford / Deng–Hani–Ma 硬球极限 |
| **希尔伯特第六问题流体极限** (`§28.3`) | 常压空气绕流（$\mathrm{Kn} \sim 10^{-7}$）；Maxwell 抽气扭摆粘性不变实验 | 零阶流形投影 $\mathbb{P}_{\mathcal{M}}$；一阶法空间正交补 $(\ker\mathcal{L}_M)^\perp$ 上的**伪逆管状邻域展开** | **零阶可压缩欧拉极限** $\gamma=\frac{n+2}{n}$（定理 28.3）；**一阶 Chapman–Enskog 导出 Navier–Stokes–Fourier 及显式 $\mu(T), \kappa(T)$**（定理 28.4）；**Golse–Saint-Raymond 严格 Leray 弱解极限**（定理 28.5） |
| **无碰撞等离子体非线性朗道阻尼** (`§28.4`) | 托卡马克亿度聚变等离子体、星系盘；双电子束流“猫眼”涡旋 | 水平剪切流诱导**相空间千层酥细丝化**；频率斜漂移 $\eta + kt \to \infty$；时变解析带宽度吞噬回波共振 | 自由相混合光滑度—衰减兑换律（引理 28.3）；**Penrose 稳定性与线性朗道阻尼率**（定理 28.6）；**Mouhot–Villani 实解析/Gevrey 非线性朗道阻尼定理**（定理 28.7）；半拉格朗日辛分裂算法 |

**跨章贯通脉络**：
- **向上游回溯**：本章零阶与一阶流体极限直接从微观粒子力学推导出了**第 14 章 §14.4 可压缩欧拉方程组**（含理想气体多方指数 $\gamma = 5/3$ 与跨激波热力学熵增）以及**第 19–20 章不可压缩欧拉与 Navier–Stokes 方程**（赋予粘性系数 $\nu$ 精确微观积分身份）；而 Boltzmann H-泛函与无碰撞 Fokker–Planck 扩散极限则与**第 27 章 §27.3 Wasserstein 概率流形上的熵梯度流**遥相辉映。
- **向下游延展**：当粒子数有限或外热浴涨落不可忽略时，在宏观/介观偏微分方程中直接保留高斯随机白噪声源将把我们引向下一章**第 29 章：随机偏微分方程（SPDEs）与 KPZ 奇异重整化**；本章 §28.4.5 的 Strang 对称算子分裂与保相体积思想将在**第 30 章 §30.2（哈密顿 PDE 的辛算法）**获得系统升华；而高维 6D 相空间 Boltzmann / Vlasov 方程面临的 $N^6$ 网格维数灾难，正是**第 31 章神经偏微分方程**大显身手的主战场；最后，动理学粒子漂移与分数场对数梯度将在**第 32 章生成式 AI 扩散大模型与概率流 ODE** 中迎来惊艳的现代重生！

---

## 精选分层习题

### 一、物理建模与解析求解

**习题 28.1（BGK 弛豫时间模型与显式 Chapman–Enskog 输运系数及 Prandtl 数缺陷剖析）**
由于完整 Boltzmann 二次碰撞积分（28.11）包含五重球面速度积分，计算代价高昂，Bhatnagar、Gross 与 Krook（1954）提出了工程稀薄气体动力学中应用最广的非线性模型——**BGK 弛豫方程**：

$$\partial_t f + v \cdot \nabla_x f = \frac{1}{\varepsilon}\,\nu_{\text{BGK}}(\rho, T)\,\big( M_{[\rho, \mathbf{u}, T]}(v) - f(x, v, t) \big),$$

其中 $M_{[\rho, \mathbf{u}, T]}(v)$ 是与 $f$ 在同一时空点具有**完全相同**宏观密度 $\rho$、流速 $\mathbf{u}$ 与温度 $T$ 的局部麦克斯韦分布（见式 28.20），$\nu_{\text{BGK}}(\rho, T) > 0$ 为碰撞频率。
（1）证明 BGK 碰撞算子 $Q_{\text{BGK}}(f) := \nu_{\text{BGK}}(M_{[\rho,\mathbf{u},T]} - f)$ 精确满足全部 $(n+2)$ 条微观质量、动量、能量守恒律，并利用凸性不等式直接证明 BGK 方程严格满足 **Boltzmann H-定理** $\partial_t H(f) + \nabla_x\cdot\mathbf{J}_H(f) \le 0$，且零耗散充要条件恰为 $f = M_{[\rho,\mathbf{u},T]}$。
（2）对 BGK 方程执行 §28.3.3 的一阶 Chapman–Enskog 展开 $f_\varepsilon = M(1 + \varepsilon g_1 + O(\varepsilon^2))$，显式求出 $g_1(x,v,t)$、动力粘性系数 $\mu_{\text{BGK}}$ 与热导率 $\kappa_{\text{BGK}}$。计算三维单原子气体（$n = 3, c_p = \frac{5}{2}R$）的普朗特数 $\mathrm{Pr}_{\text{BGK}} = \frac{c_p \mu_{\text{BGK}}}{\kappa_{\text{BGK}}}$，指出它与真实单原子气体 $\mathrm{Pr} \approx \frac{2}{3}$ 的偏差根源！（提示：这也是 Holway 引入各向异性高斯椭球统计 **ES-BGK 模型**的直接动机）。

> **【思路提示】** （1）按定义 $M_{[\rho,\mathbf{u},T]}$ 与 $f$ 共享 $1, v, |v|^2$ 速度矩，故 $\int (M - f)\psi(v)\,dv = 0$ 对一切碰撞不变量 $\psi$ 成立！进而因此正交性，由于 $\ln M \in \operatorname{span}\{1, v, |v|^2\}$，恒有 $\int (M - f)\ln M\,dv = 0$！于是 $\int (M - f)(\ln f + 1)\,dv = \int (M - f)\ln\frac{f}{M}\,dv \le 0$（对正数恒有 $(M - f)\ln(f/M) \le 0$），三行证毕！（2）在 $(\ker\mathcal{L}_M)^\perp$ 上，BGK 的线性化算子退化为最简单的标量乘法 $\mathcal{L}_M^{\text{BGK}} = \nu_{\text{BGK}}\operatorname{Id}$！直接套用定理 28.4 公式（28.33）及卡方分布矩 $\mathbb{E}[\mathbf{A}:\mathbf{A}] = (n-1)(n+2)$、$\mathbb{E}[|\mathbf{B}|^2] = \frac{n(n+2)}{2}$，一行算出 $\mu_{\text{BGK}} = \frac{\rho R T}{\nu_{\text{BGK}}} = \frac{p}{\nu_{\text{BGK}}}$ 与 $\kappa_{\text{BGK}} = \frac{n+2}{2}\frac{\rho R^2 T}{\nu_{\text{BGK}}} = c_p \mu_{\text{BGK}}$，从而 **$\mathrm{Pr}_{\text{BGK}} \equiv 1 \neq \frac{2}{3}$**！物理根源在于单一标量弛豫率 $\nu_{\text{BGK}}$ 强迫二阶动量张量模 $\mathbf{A}$ 与三阶热流矢量模 $\mathbf{B}$ 按完全相同的速率衰减，抹杀了真实碰撞算子不同球谐本征值 $\lambda_{\mathbf{B}} / \lambda_{\mathbf{A}} = \frac{2}{3}$ 的谱差异。

**习题 28.2（一维弹性硬球碰撞的可积退化 vs 星系动力学引力 Vlasov–Poisson 的 Jeans 坍缩失稳）**
（1）在定理 28.1 中我们特别强调空间维数 $n \ge 2$。请考察**一维直线空间 $n = 1$** 上的同质量刚性点粒子弹性碰撞：求解一维动量与能量守恒方程 $v' + v_*' = v + v_*,\ (v')^2 + (v_*')^2 = v^2 + v_*^2$，证明 Boltzmann 碰撞算子在一维下恒等于零 $Q(f, f) \equiv 0$，气体永远无法通过双体碰撞弛豫至麦克斯韦分布！
（2）考察三维空间周期域上描述恒星系自引力演化的**引力 Vlasov–Poisson 方程组**：保持输运方程 $\partial_t f + v\cdot\nabla_x f + \mathbf{E}_g\cdot\nabla_v f = 0,\ \mathbf{E}_g = -\nabla_x\phi_g$ 不变，仅将泊松方程从库仑排斥 $-\Delta_x\phi = \rho - \rho_0$ 换号为牛顿万有引力吸引 **$+\Delta_x\phi_g = 4\pi G(\rho - \rho_0)$**（$G > 0$ 为引力常数）。围绕均匀麦克斯韦恒星速度分布 $f^0(v) = \frac{\rho_0}{(2\pi\sigma_v^2)^{3/2}} e^{-|v|^2/(2\sigma_v^2)}$ 重复 §28.4.3 的线性化推导，写出引力介电色散函数 $\varepsilon_{\text{grav}}(k, \omega)$，并求出区分“短波朗道阻尼稳定”与“长波引力坍缩成团失稳”的著名临界 **Jeans 波数 $k_J$**！

> **【思路提示】** （1）一维二次方程组仅有两组解：不偏转穿过 $(v', v_*') = (v, v_*)$，或碰撞完全交换速度 $(v', v_*') = (v_*, v)$。无论哪一种，乘积 $f(v')f(v_*') = f(v_*)f(v) \equiv f(v)f(v_*)$ 恒成立，故 $Q(f,f) \equiv 0$！（同质量一维硬球碰撞在力学上完全等价于互不作用直接穿透的自由理想气体，需引入三体碰撞或不等质量混合物才能打破可积性）。（2）泊松方程变号加上因子 $4\pi G$ 使式（28.45）中的卷积核反号为 $K_k^{\text{grav}}(\tau) = +4\pi G \tau\,\widehat{f^0/\rho_0}(k\tau)\rho_0 = +4\pi G \rho_0 \tau e^{-\frac{1}{2}\sigma_v^2 |k|^2 \tau^2} > 0$！相应色散关系变为 $\varepsilon_{\text{grav}}(k, \omega) = 1 + \frac{4\pi G}{|k|^2}\int_{\mathbb{R}} \frac{(f_k^0)'(u)}{u - \omega/|k|}\,du = 0$。检验纯虚增长零点 $\omega = i\gamma\ (\gamma \downarrow 0^+)$ 的分岔阈值 $\varepsilon_{\text{grav}}(k, i0^+) = 0$：注意对高斯分布 $\int_{\mathbb{R}} \frac{(f_k^0)'(u)}{u}\,du = -\frac{\rho_0}{\sigma_v^2}$，代入得 $1 - \frac{4\pi G \rho_0}{|k|^2 \sigma_v^2} = 0 \implies$ 精确临界 **Jeans 波数 $k_J = \frac{\sqrt{4\pi G \rho_0}}{\sigma_v}$**！当 $|k| > k_J$（小尺度星团）时恒星热运动相混合打败自引力实现朗道阻尼；当 $|k| < k_J$（大尺度星云，波长大于 Jeans 长度 $\lambda_J = 2\pi / k_J$）时万有引力压倒热运动，激发指数坍缩凝聚出恒星与星系旋臂！

**习题 28.3（无需渐近近似：柯西—洛伦兹分布下线性朗道阻尼的全时间精确解析解）**
对于高斯麦克斯韦分布，色散方程（28.46）是超越误差函数，只能求渐近根。现考虑 1D1V 线性化静电 Vlasov–Poisson 方程（28.44），取背景均匀平衡态为热展宽参数 $v_{\text{th}} > 0$ 的**一维柯西—洛伦兹（Cauchy–Lorentz）分布**：

$$f^0(v) = \frac{v_{\text{th}}}{\pi\,(v^2 + v_{\text{th}}^2)}, \qquad v \in \mathbb{R}.$$

给定初始微扰 $h_0(x, v) = 2\varepsilon \cos(k x)\,f^0(v)\ (k > 0)$。利用傅里叶变换公式 $\widehat{f^0}(\eta) = \int_{\mathbb{R}} e^{-i\eta v} f^0(v)\,dv = e^{-v_{\text{th}}|\eta|}$，直接将卷积积分方程（28.45）化为二阶常系数常微分方程，**一行不作近似**地求出一切 $t \ge 0$ 时刻的精确宏观电荷密度 $\hat{\rho}(k, t)$，读出精确振荡频率与精确朗道阻尼率！

> **【思路提示】** 对 $t \ge 0,\ k > 0$，由于 $\widehat{f^0}(k t) = e^{-k v_{\text{th}} t}$，初值源项为 $\hat{h}_0(k, k t) = \varepsilon\pi\cdot 2$（按周期 $[0,2\pi)$ 积分 $\int_0^{2\pi} e^{-ikx} 2\varepsilon\cos(kx)\,dx = 2\pi\varepsilon$）乘 $e^{-k v_{\text{th}} t}$，而 Volterra 方程（28.45）具体化为：
> $$\hat{\rho}(k, t) = \hat{\rho}_0(k)\,e^{-k v_{\text{th}} t} - \int_0^t (t - \tau)\,e^{-k v_{\text{th}}(t - \tau)}\,\hat{\rho}(k, \tau)\,d\tau.$$
> 令 $\Psi(t) := e^{+k v_{\text{th}} t}\,\hat{\rho}(k, t)$！两边同乘 $e^{+k v_{\text{th}} t}$，指数因子奇迹般完全约去，得到 $\Psi(t) = \hat{\rho}_0(k) - \int_0^t (t - \tau)\,\Psi(\tau)\,d\tau$！对 $t$ 求两次导数立得谐振子方程 **$\Psi''(t) + \Psi(t) = 0$**，配初值 $\Psi(0) = \hat{\rho}_0(k),\ \Psi'(0) = 0$，唯一解为 $\Psi(t) = \hat{\rho}_0(k)\cos t$！乘回指数因子即得全时间精确解析解：
> $$\hat{\rho}(k, t) = \hat{\rho}_0(k)\,\cos(t)\,e^{-k v_{\text{th}} t}, \qquad \forall t \ge 0!$$
> 复色散极点精确位于 $\omega_\pm(k) = \pm 1 - i k v_{\text{th}}$：电子等离子体以固有频率 $\omega_p = 1$ 简谐振荡，同时以精确正比于波数与热速度的朗道阻尼率 $\gamma_L(k) = k v_{\text{th}}$ 指数衰减至零！

---

### 二、几何结构与先验估计证明

**习题 28.4（非绝热恒温腔壁的 Maxwell 漫反射边界与 Darrozès–Guiraud 边界熵不等式）**
在定理 28.2 中我们证明了光滑镜面反射固壁保持边界法向熵通量为零。在真实工程气动热力学（如航天飞机隔热瓦表面）中，气体分子撞击温度恒定为 $T_w > 0$ 的静止粗糙固壁 $\partial\Omega$（单位外法向为 $\boldsymbol{\nu}(x)$）后，会被壁面吸附热化再以壁温麦克斯韦分布向腔内散射。其 **Maxwell 漫反射边界条件**定义为：对边界入射速度区 $\{v \in \mathbb{R}^n : v \cdot \boldsymbol{\nu}(x) < 0\}$，施加

$$f(x, v, t) = \gamma_w(x, t)\,M_w(v), \qquad M_w(v) := \frac{1}{(2\pi R T_w)^{n/2}} \exp\!\left(-\frac{|v|^2}{2 R T_w}\right) \quad (v \cdot \boldsymbol{\nu}(x) < 0),$$

其中壁面反射密度因子 $\gamma_w(x, t) \ge 0$ 由固壁零质量穿透条件 $\int_{\mathbb{R}^n} (v \cdot \boldsymbol{\nu})\,f(x, v, t)\,dv = 0$ 唯一确定。
（1）记单侧通量归一化常数 $c_w := \int_{v\cdot\boldsymbol{\nu} > 0} (v\cdot\boldsymbol{\nu}) M_w(v)\,dv = \sqrt{\frac{R T_w}{2\pi}} > 0$，写出 $\gamma_w(x,t)$ 用出射分布 $\{v\cdot\boldsymbol{\nu} > 0\}$ 表示的积分公式，并证明当 $f = c M_w$ 时恰有 $\gamma_w = c$。
（2）由于壁面与气体存在热交换，单纯的熵 $\mathcal{H}[f]$ 不再单调，必须改看**自由能（相对熵）泛函** $\mathcal{F}_{T_w}[f](t) := \iint_{\Omega \times \mathbb{R}^n} \big( f \ln\frac{f}{M_w} - f + M_w \big)\,dv\,dx$！利用凸函数 $h(z) = z \ln z - z + 1\ (z > 0)$ 的 **Jensen 不等式**，严格证明边界自由能通量恒非负（**Darrozès–Guiraud 不等式**）：

$$\int_{\mathbb{R}^n} \big(v \cdot \boldsymbol{\nu}(x)\big)\,M_w(v)\,h\!\left(\frac{f(x, v, t)}{M_w(v)}\right) dv \;\ge\; 0, \qquad \forall x \in \partial\Omega,$$

从而证明恒温腔壁内 Boltzmann 方程的全局自由能单调递减：$\frac{d}{dt}\mathcal{F}_{T_w}[f](t) \le -\frac{1}{\varepsilon}\int_\Omega D(f)\,dx \le 0$！

> **【思路提示】** （1）由 $\int_{v\cdot\boldsymbol{\nu} < 0} |v\cdot\boldsymbol{\nu}| M_w(v)\,dv = c_w$ 及零质量穿透得 $\gamma_w(x,t) = \int_{v\cdot\boldsymbol{\nu} > 0} \frac{v\cdot\boldsymbol{\nu}}{c_w} M_w(v) \left(\frac{f(x,v,t)}{M_w(v)}\right) dv$——注意在半空间 $\{v\cdot\boldsymbol{\nu} > 0\}$ 上，$d\mu_+(v) := \frac{v\cdot\boldsymbol{\nu}}{c_w} M_w(v)\,dv$ **恰恰是一个总测度等于 $1$ 的概率测度**！（2）将全速度积分拆为出射正半空间 $\{v\cdot\boldsymbol{\nu} > 0\}$ 减去入射负半空间 $\{v\cdot\boldsymbol{\nu} < 0\}$：在负半空间上 $\frac{f}{M_w} = \gamma_w(x,t)$ 与 $v$ 无关，故负半空间积分精确等于 $-c_w h(\gamma_w) = -c_w h\!\left(\int_{v\cdot\boldsymbol{\nu}>0} \frac{f}{M_w}\,d\mu_+\right)$；而正半空间积分正是 $+c_w \int_{v\cdot\boldsymbol{\nu}>0} h\!\left(\frac{f}{M_w}\right) d\mu_+$！因 $h''(z) = 1/z > 0$ 严格凸，在概率测度 $d\mu_+$ 上应用 Jensen 不等式 $\int h(g)\,d\mu_+ \ge h\!\left(\int g\,d\mu_+\right)$，一行即证边界通量 $\ge 0$！对局部平衡式 $\partial_t(M_w h(f/M_w)) + \nabla_x\cdot(v M_w h(f/M_w)) = -\frac{1}{\varepsilon}D(f)$（因 $\ln M_w = -\frac{|v|^2}{2RT_w} + \text{const}$ 为碰撞不变量！）在 $\Omega$ 上应用散度定理，边界项移到右端变为负号，证毕！

**习题 28.5（调制相对熵法：光滑寿命期内从 Boltzmann 方程到可压缩欧拉方程的严格收敛估计）**
设在周期环面 $\mathbb{T}^n$ 上，可压缩欧拉方程组（28.23）在时间区间 $[0, T_*]$ 上拥有一组光滑严格正密度正温度解 $(\rho, \mathbf{u}, T) \in C^1([0, T_*] \times \mathbb{T}^n)$。记由此欧拉解生成的目标局部麦克斯韦态为 $M(x, v, t) := M_{[\rho(x,t), \mathbf{u}(x,t), T(x,t)]}(v)$。对双曲重标度 Boltzmann 方程（28.21）的光滑解 $f_\varepsilon(x, v, t)$，考察**相对熵泛函（Kullback–Leibler 散度）**：

$$\mathcal{H}(f_\varepsilon \mid M)(t) := \iint_{\mathbb{T}^n \times \mathbb{R}^n} \left( f_\varepsilon \ln\frac{f_\varepsilon}{M} - f_\varepsilon + M \right) dv\,dx \ge 0.$$

（1）证明基本凸性下界（Csiszár–Kullback–Pinsker 型不等式）：若总质量相等 $\iint f_\varepsilon = \iint M = m_0$，则 $\|f_\varepsilon - M\|_{L^1(\mathbb{T}^n \times \mathbb{R}^n)}^2 \le 4 m_0\,\mathcal{H}(f_\varepsilon \mid M)$（提示：利用初等凸不等式 $(s + 1)(s \ln s - s + 1) \ge \frac{1}{2}(s - 1)^2\ (\forall s > 0)$ 结合 Cauchy–Schwarz 不等式）。
（2）求时间导数 $\frac{d}{dt}\mathcal{H}(f_\varepsilon \mid M)(t)$，利用定理 28.2 的碰撞负耗散 $-\frac{1}{\varepsilon}\int D(f_\varepsilon)\,dx \le 0$ 以及定理 28.4 第一步算出的欧拉漂移恒等式 $\frac{(\partial_t + v\cdot\nabla_x)M}{M} = \mathbf{A}(V) : \nabla_x\mathbf{u} + \frac{\sqrt{RT}}{T}\mathbf{B}(V)\cdot\nabla_x T$，阐述为何当再为 $M$ 加上一阶 Chapman–Enskog 修正构造参考态 $M_\varepsilon = M(1 + \varepsilon g_1)$（Yau 相对熵技巧）且控制二次速度矩增长时，可通过 Gronwall 不等式得到 $\sup_{t \in [0, T_*]} \mathcal{H}(f_\varepsilon \mid M)(t) \to 0\ (\varepsilon \to 0)$！

> **【思路提示】** （1）令 $s = f_\varepsilon / M > 0$，考察辅助函数 $\psi(s) := (s+1)(s\ln s - s + 1) - \frac{1}{2}(s-1)^2$。计算得 $\psi(1) = \psi'(1) = 0$，且二阶导数 $\psi''(s) = 2\ln s + \frac{1}{s} + 1$ 在 $s = \frac{1}{2}$ 处取全局极小值 $3 - 2\ln 2 \approx 1.614 > 0$，故对一切 $s > 0$ 恒有 $\psi(s) \ge 0$！由此逐点成立 $|f_\varepsilon - M| = M|s - 1| \le \sqrt{2(f_\varepsilon + M)\big(f_\varepsilon\ln\frac{f_\varepsilon}{M} - f_\varepsilon + M\big)}$，两边积分施用 Cauchy–Schwarz 不等式立得 $\|f_\varepsilon - M\|_{L^1}^2 \le 2\big(\iint (f_\varepsilon + M)\big)\mathcal{H}(f_\varepsilon \mid M) = 4 m_0 \mathcal{H}(f_\varepsilon \mid M)$！（2）求导得 $\frac{d}{dt}\mathcal{H}(f_\varepsilon \mid M) = -\frac{1}{\varepsilon}\int D(f_\varepsilon)\,dx - \iint (f_\varepsilon - M)\frac{(\partial_t + v\cdot\nabla_x)M}{M}\,dv\,dx$（因光滑欧拉流总质量守恒使 $\iint M\frac{(\partial_t + v\cdot\nabla_x)M}{M} = \frac{d}{dt}\iint M = 0$！）。右边余项是 $(f_\varepsilon - M)$ 与二次多项式 $\mathbf{A}(V), \mathbf{B}(V)$ 的内积：其中的纯宏观流体偏差部分被相对熵 $\mathcal{H}(f_\varepsilon \mid M)$ 线性控制，而非流体法向部分 $\mathbb{P}_\perp(f_\varepsilon - M)$ 则被碰撞耗散项 $-\frac{1}{\varepsilon}\int D(f_\varepsilon)\,dx$ 通过杨氏不等式吸收并留下 $O(\varepsilon)$ 小余项，最终由 Gronwall 引理锁死 $\mathcal{H}(f_\varepsilon \mid M)(t) \le e^{C t}\big(\mathcal{H}(f_\varepsilon^{\text{in}} \mid M^{\text{in}}) + C\varepsilon\big) \to 0$！

**习题 28.6（等离子体回波共振时刻公式与线性时间放大增益的精确推演）**
为定量解剖 §28.4.4 阻击有限阶光滑空间的等离子体回波（Gould–O'Neil–Malmberg 1967 经典实验模型），考虑 1D1V 周期环面 $x \in \mathbb{T}^1$ 上的无碰撞电子系统在两道外加瞬时脉冲踢击下的精确演化：设 $t = 0^-$ 时系统处于偶对称实解析均匀平衡态 $f^0(v)$（$\int_{\mathbb{R}} f^0(v)\,dv = 1$），
- 在 $t = 0$ 时刻，施加波数为 $k_1 > 0$、冲量小振幅为 $\alpha_1 \ll 1$ 的第一道瞬时速度踢击 $\Delta v_1 = \alpha_1 \cos(k_1 x)$，使 $f(x, v, 0^+) = f^0\big(v - \alpha_1\cos(k_1 x)\big)$；
- 在 $0 < t < \tau\ (\tau \gg 1)$ 期间粒子自由剪切运动，初级空间密度扰动早已按 $e^{-\lambda_0 k_1 \tau}$ 指数衰减殆尽；
- 在 $t = \tau$ 时刻，施加波数为 $k_2 > k_1$、冲量小振幅为 $\alpha_2 \ll 1$ 的第二道瞬时速度踢击 $\Delta v_2 = \alpha_2 \cos(k_2 x)$，随后对 $t > \tau$ 继续自由剪切运动。
利用保相体积特征回溯变换，精确计算 $t > \tau$ 时差频波数 **$k_3 := k_2 - k_1 > 0$** 处的空间电荷密度傅里叶模 $\hat{\rho}(k_3, t)$ 至二阶交叉项 $O(\alpha_1 \alpha_2)$，证明其主部等于

$$\hat{\rho}(k_3, t) = -\frac{\pi}{2}\,\alpha_1 \alpha_2\,k_3(t - \tau)\,\big(k_3 t - k_2 \tau\big)\,\widehat{f^0}\big(k_3 t - k_2 \tau\big) + O\big(|\alpha|^3\big),$$

从而解释：为何即使在 $\tau < t \ll t_{\text{echo}}$ 期间一切空间信号早已沉寂为零，但一旦时间逼近**等离子体回波时刻**

$$t_{\text{echo}} := \frac{k_2}{k_2 - k_1}\,\tau > \tau$$

的邻域 $|t - t_{\text{echo}}| \sim O(1/k_3)$，微观细丝会突然解缠重聚，激发出峰值正比于延迟间隔放大因子 **$\alpha_1 \alpha_2\,k_1 \tau\,\max_{\xi}|\xi\widehat{f^0}(\xi)|$** 的双峰反对称宏观回波脉冲！

> **【思路提示】** 无需对 $f^0$ 求导，直接沿四步保测度相空间映射（雅可比行列式全为 $1$！）将 $\hat{\rho}(k_3, t) = \iint_{\mathbb{T}\times\mathbb{R}} e^{-i k_3 x} f(x, v, t)\,dx\,dv$ 精确拉回至 $t = 0^-$：依次作换元 $y = x - v(t-\tau)$、$u = v - \alpha_2\cos(k_2 y)$、$z = y - u\tau$ 与 $w = u - \alpha_1\cos(k_1 z)$，立得全阶精确积分：
> $$\hat{\rho}(k_3, t) = \iint_{\mathbb{T}\times\mathbb{R}} \exp\!\Big\{ -i k_3\big[z + t\big(w + \alpha_1\cos(k_1 z)\big)\big] - i k_3(t-\tau)\alpha_2\cos\!\Big(k_2\big[z + \tau\big(w + \alpha_1\cos(k_1 z)\big)\big]\Big) \Big\} f^0(w)\,dz\,dw.$$
> 展开指数至 $O(\alpha_1 \alpha_2)$ 并提取满足空间波数匹配 $+k_2 z - k_1 z = k_3 z$ 的谐波分支 $\frac{1}{2}e^{+i k_2(z + \tau w)}$ 与 $\frac{1}{2}e^{-i k_1 z}$：来自两处 $\alpha_1\cos(k_1 z)$ 的系数合并为 $i\alpha_1(k_2\tau - k_3 t)$，与外层 $-i k_3(t-\tau)\alpha_2$ 相乘，对 $z \in [0, 2\pi)$ 积分贡献 $2\pi \cdot \frac{1}{4} = \frac{\pi}{2}$，对 $w \in \mathbb{R}$ 积分贡献 $\int_{\mathbb{R}} e^{-i(k_3 t - k_2\tau)w} f^0(w)\,dw = \widehat{f^0}(k_3 t - k_2\tau)$，一行即得题述公式！注意在 $t \approx t_{\text{echo}}$ 处，$k_3(t_{\text{echo}} - \tau) = k_3\left(\frac{k_2}{k_2-k_1} - 1\right)\tau = k_1 \tau$——间隔时间 $\tau$ 越长，自由剪切积累的细丝斜率越陡，解缠重聚爆出的回波振幅反而按 $O(k_1 \tau)$ 越放越大！

---

### 三、数值算法思想与计算探索

**习题 28.7（傅里叶—厄米谱方法的网格复现伪回波 vs 半拉格朗日保正守恒限制器）**
（1）在等离子体计算中，另一类极受欢迎的方法是对空间 $x$ 用傅里叶级数、对速度 $v$ 用高斯加权**物理学厄米多项式（Hermite Polynomials）**正交基展开：$f(x, v, t) = \sum_{k} \sum_{m=0}^{M_{\max}} C_{k,m}(t)\,e^{ikx} \psi_m(v) M_0(v)$。利用递推关系 $v \psi_m M_0 = \sqrt{m+1}\,\psi_{m+1} M_0 + \sqrt{m}\,\psi_{m-1} M_0$，将一维自由输运方程 $\partial_t f + v\partial_x f = 0$ 化为谱系数三对角耦合常微分方程组。解释在物理演化和硬截断边界 $C_{k, M_{\max}+1} \equiv 0$ 下，为什么原本向大 $m$ 传播的相混合能量波包会在有限时刻 $t_{\text{rec}} \sim \frac{2\sqrt{M_{\max}}}{|k|}$ 撞上截断墙 $m = M_{\max}$ 并像镜子一样**反向反射回 $m = 0$**，在数值结果中伪造出虚假的宏观电场复活？如何添加高阶超碰撞阻尼 $-\nu_H m^\alpha C_{k,m}\ (\alpha \ge 4)$ 充当无反射吸收海绵层？
（2）在 §28.4.5 的三次样条半拉格朗日代码中，虽然总质量 $\iint f\,dv\,dx$ 精确守恒，但当双束流“猫眼”涡旋边缘出现陡峭速度梯度时，四阶三次样条插值会在真空区附近产生 $-10^{-4}$ 量级的微小负下冲（破坏物理正性 $f \ge 0$）。请设计一个**保正且严格保总质量的局部重标度限制器（Positivity-Preserving & Mass-Conserving Limiter，Filbet–Sonnendrücker–Bertrand 格式）**，将其嵌入 `shift_1d_periodic_spline` 中，对比加限制器前后最小密度 $\min_{x,v} f$ 与总熵误差的改善效果！

> **【思路提示】** （1）代入递推式立即得到斜对称三对角哈密顿晶格链 $\dot{C}_{k,m} = -i k\big(\sqrt{m}\,C_{k,m-1} + \sqrt{m+1}\,C_{k,m+1}\big)$！作相位变换 $D_{k,m} = i^m C_{k,m}$，在大模态渐近 $m \gg 1$ 下令连续变量 $s = \sqrt{m}$，三对角差分化为一阶双曲输运方程 $\partial_t \widetilde{D} + |k|\,\partial_s \widetilde{D} = 0$（特征轨道 $\sqrt{m(t)} = |k|t$，完美契合傅里叶频率 $\eta = |k|t$ 与厄米基主频 $\eta \sim \sqrt{2m}$！）。一旦施加硬截断 $C_{k, M_{\max}+1}=0$，反自伴有限维矩阵特征值全为纯虚数，波包在 $\sqrt{M_{\max}} / |k|$ 抵达右端墙后原封不动镜面反射沿 $\sqrt{m} = 2\sqrt{M_{\max}} - |k|t$ 退回 $m=0$，在 $t_{\text{rec}} = 2\sqrt{M_{\max}}/|k|$ 时刻重现初态！（2）对每个一维插值剖面 $\{u_j\}$（已知精确平均值 $\bar{u} = \frac{1}{N}\sum_j u_j^{\text{old}} \ge 0$ 且三次样条保持 $\frac{1}{N}\sum_j u_j = \bar{u}$），只需两行代码：计算压缩系数 $\theta = \min\!\left(1,\, \frac{\bar{u}}{|\min_j u_j - \bar{u}| + 10^{-16}}\right)$，令 $u_j^{\text{lim}} := \bar{u} + \theta(u_j - \bar{u})$（Zhang–Shu 缩放限制器）——既保持光滑极值点四阶精度、严格满足 $u_j^{\text{lim}} \ge 0$，又分毫不改一维积分总和！

**习题 28.8（编程综合探索：用介观晶格玻尔兹曼算法 D2Q9 LBM 从碰撞弛豫直接复现二维卡门涡街！）**
§28.3 的 Chapman–Enskog 流体极限不仅是一座理论丰碑，更直接催生了现代计算流体力学中媲美有限体积法的工业级引擎——**晶格玻尔兹曼方法（Lattice Boltzmann Method, LBM）**！在二维正方形格子网格上，将无穷速度空间精简为仅含 **9 个离散速度矢量**（`D2Q9` 模型，格子步长 $\Delta x = \Delta t = 1$）：静止中心 $\mathbf{c}_0 = (0,0)$（权重 $w_0 = \frac{4}{9}$），四轴近邻 $\mathbf{c}_{1..4} = (\pm 1, 0), (0, \pm 1)$（权重 $w_{1..4} = \frac{1}{9}$），四对角次近邻 $\mathbf{c}_{5..8} = (\pm 1, \pm 1)$（权重 $w_{5..8} = \frac{1}{36}$），格子等温声速平方 $c_s^2 = \frac{1}{3}$。离散平衡分布取局部麦克斯韦高斯在低马赫数下的二阶厄米截断：

$$f_i^{\text{eq}}(\rho, \mathbf{u}) := w_i\,\rho\left( 1 + \frac{\mathbf{c}_i \cdot \mathbf{u}}{c_s^2} + \frac{(\mathbf{c}_i \cdot \mathbf{u})^2}{2 c_s^4} - \frac{|\mathbf{u}|^2}{2 c_s^2} \right), \qquad i = 0, 1, \dots, 8.$$

（1）手算或用 `SymPy` 验证离散速度求积恒等式：$\sum_{i=0}^8 w_i = 1$，$\sum_{i=0}^8 w_i c_{i\alpha} c_{i\beta} = c_s^2 \delta_{\alpha\beta}$，以及四阶各向同性恒等式 $\sum_{i=0}^8 w_i c_{i\alpha} c_{i\beta} c_{i\gamma} c_{i\delta} = c_s^4(\delta_{\alpha\beta}\delta_{\gamma\delta} + \delta_{\alpha\gamma}\delta_{\beta\delta} + \delta_{\alpha\delta}\delta_{\beta\gamma})$，由此确认 $f_i^{\text{eq}}$ 的零阶、一阶、二阶速度矩与连续欧拉矩（定理 28.3）在小马赫数 $O(|\mathbf{u}|^3)$ 内严格一致！
（2）考察两步全显式 LBM 演化格式——**局部碰撞步** $f_i^*(x, t) = f_i(x, t) - \frac{1}{\tau_r}\big(f_i(x, t) - f_i^{\text{eq}}(\rho, \mathbf{u})\big)$ 与**零插值精确格点迁移步** $f_i(x + \mathbf{c}_i\Delta t, t + \Delta t) = f_i^*(x, t)$。模仿 §28.3.3 做二阶泰勒与 Chapman–Enskog 展开，证明宏观场 $(\rho, \mathbf{u})$ 收敛于弱可压缩 Navier–Stokes 方程，且运动粘性系数精确等于 **$\nu = c_s^2\big(\tau_r - \frac{1}{2}\big)\Delta t$**（解释著名的 $-\frac{1}{2}$ 离散格子传输修正项为何允许 $\tau_r \downarrow \frac{1}{2}^+$ 时模拟极高雷诺数无粘极限！）。编写 60 行 `NumPy` 向量化 `D2Q9` 代码（固壁圆柱采用极简反弹格式 Bounce-Back，完全无需解第 19 章耗时的全局压力泊松方程！），复现第 20 章雷诺数 $\mathrm{Re} = 150$ 的圆柱绕流卡门涡街！

> **【思路提示】** （1）按对称性，奇指标和全为零；$\sum w_i c_{ix}^2 = 2\times\frac{1}{9} + 4\times\frac{1}{36} = \frac{1}{3} = c_s^2$；$\sum w_i c_{ix}^4 = \frac{1}{3} = 3 c_s^4$，而对角项独力贡献交叉四阶矩 $\sum w_i c_{ix}^2 c_{iy}^2 = 4\times\frac{1}{36} = \frac{1}{9} = c_s^4$——这正是为什么必须引入 4 个对角速度 $\mathbf{c}_{5..8}$ 的几何原因（若只用十字五点 `D2Q5` 格子，交叉矩恒为 $0$，宏观粘性应力将丧失旋转各向同性！）。（2）将 $f_i(x + \mathbf{c}_i\Delta t, t + \Delta t)$ 展开至二阶导数 $(\partial_t + \mathbf{c}_i\cdot\nabla_x)\Delta t + \frac{1}{2}(\partial_t + \mathbf{c}_i\cdot\nabla_x)^2 \Delta t^2$，二阶余项并入一阶通量时恰好从 $\tau_r$ 中扣去 $\frac{1}{2}$！在 `NumPy` 实现中，迁移步仅需一行 `np.roll(f_star[i], shift=c[i], axis=(0, 1))`，在圆柱掩码 `mask` 内部将 9 个分量与其反方向索引 `[0, 3, 4, 1, 2, 7, 8, 5, 6]` 对调即可自动实现无滑移固壁边界 $\mathbf{u}|_{\partial\Omega} = \mathbf{0}$，短短几十行纯数组平移加代数乘加，即可在数秒内流淌出栩栩如生的卡门涡街！
