# 第 2 章：一阶线性与拟线性方程——输运、特征编织与交通流激波初探

春汛时节，化工厂意外泄漏的一团荧光示踪染料顺着蜿蜒的江河奔涌而下：在宽阔平缓的河段，染料云团几乎保持着初始轮廓匀速漂移；而当河道骤然收窄或汇入漩涡辐合带时，水流的挤压又令局部浓度陡然飙升。傍晚高峰期的环城高速公路上，明明前方没有任何交通事故、也没有路障施工，原本畅通的车流中却会莫名其妙地凝结出一道刹车尾灯连成一片的“**幽灵堵车波（Phantom Traffic Jam）**”——每一辆汽车都在拼命向前行驶，这道拥堵高密度波峰却鬼魅般地沿着车流**向后倒退传播**！再把目光投向夏日海滩：远海涌来的平缓正弦状涌浪在冲上浅滩时，浪峰跑得比浪谷更快，波面前坡越逼越陡，最终在某一精确时刻切线彻底竖直，光滑的水面翻折卷曲成悬空的“S”形水舌并轰然崩塌为洁白浪花（**波浪破碎 Wave Breaking**）。甚至在当今最前沿的生成式人工智能大模型（第 32 章 §32.2（Anderson 逆向方程与概率流 ODE））中，从一团高维高斯白噪声生成一幅逼真画作的过程，本质上也不过是沿着神经网络学得的向量场求解一阶连续性输运方程，将概率云团平滑搬运至低维数据流形之上。

上述跨越环境流体力学、交通工程、海洋波浪与人工智能的鲜活现象，共同汇聚到了偏微分方程演化宇宙的第一座核心基石——**一阶线性与拟线性偏微分方程（First-Order Linear and Quasilinear PDEs）**。

在许多传统教材中，一阶偏微分方程往往被简化为一堆机械枯燥的变量代换与常微分方程消元技巧；学生虽然能照猫画虎地算出通解公式，却对“为什么偏微分方程可以降维成常微分方程”“初值条件在什么时候会突然失效”“为什么完全光滑的初值会在有限时间内自发炸裂出无穷大导数”感到一头雾水。本章的核心使命，正是追随蒙日（Gaspard Monge）、阿诺德（V. I. Arnold）与惠瑟姆（G. B. Whitham）的几何传统，彻底剥去代数消元的迷雾，将一阶偏微分方程还原为**图像空间 $\mathbb{R}^n_x \times \mathbb{R}_u$ 中沿着特征向量场积分曲线“编织”超曲面的几何构造艺术**。站在这一几何制高点上，我们将亲眼目睹：只要波的传播速度依赖于解自身的振幅（拟线性耦合），原本平行的特征底投影直线就会在时空中斜向追逐并相交；尽管高维图像空间中的编织曲面依旧完美光滑，它向物理时空底平面的投影却不可避免地发生**多值折叠与尖点突变**——这一“梯度灾变”既宣告了经典光滑解的终结，也为第 14 章激波弱解与第 15 章粘性解的盛大登场拉开了历史帷幕。

---

## 2.1 线性输运方程与随体导数：沿着流线读出命运

### 2.1.1 常系数平流与时空倾斜直线族：毫发无损的波形平移

让我们从宇宙中最纯粹的运动原型出发：一条笔直长河中水流以恒定速度向量 $\mathbf{b} = (b_1, \dots, b_n) \in \mathbb{R}^n$ 均匀流动（在一维河道中即为常数流速 $b \in \mathbb{R}$）。假设河水中溶解了某种不发生化学衰变、且分子热运动扩散极弱（即忽略第 1 章 §1.1 中的 Fick 扩散通量）的被动示踪剂（如荧光素染料或微细悬浮花粉），记其在空间位置 $x \in \mathbb{R}^n$、时刻 $t \in \mathbb{R}$ 的浓度为 $u(x, t)$。

回顾第 1 章 §1.1（控制体通量平衡与连续介质假设），在无源无汇（$S \equiv 0$）的连续介质中，示踪剂的质量通量纯粹由水流平流携带给出：$\mathbf{J}(x, t) = u(x, t)\mathbf{b}$。将其代入局部质量守恒律 $\partial_t u + \nabla \cdot \mathbf{J} = 0$，由于流速 $\mathbf{b}$ 是空间常向量（$\nabla \cdot \mathbf{b} = 0$），散度算子直接穿透 $\mathbf{b}$，立即生长出**常系数线性输运方程（Constant-Coefficient Linear Transport / Advection Equation）**：

$$\partial_t u(x, t) + \mathbf{b} \cdot \nabla u(x, t) = 0 \qquad (x \in \mathbb{R}^n,\ t > 0), \tag{2.1}$$

并赋予初始时刻 $t = 0$ 的空间浓度分布 $u(x, 0) = u_0(x)$，其中 $u_0 \in C^1(\mathbb{R}^n)$。

方程 `(2.1)` 左端各项具有极其鲜明的物理量纲与竞争含义：$\partial_t u$（量纲 $[u]/T$）是固定站在河岸上的**欧拉观察者（Eulerian Observer）**看到的局部浓度随时间的变化率；而 $\mathbf{b} \cdot \nabla u$（速度 $L/T$ 乘空间梯度 $[u]/L$，量纲同样为 $[u]/T$）则刻画了上游不同浓度的水团流经该观察点所引发的**平流迁移率**。

如果我们换一种视角——不再站在岸边守株待兔，而是跳上一叶无动力小舟，随波逐流地沿着质点轨道

$$x(t) = x_0 + t\mathbf{b} \qquad (x_0 \in \mathbb{R}^n)$$

顺水漂流，那么小舟上的**拉格朗日随体观察者（Lagrangian Observer）**测量到的浓度时间变化率，由多元微积分链式法则恰好为：

$$\frac{d}{dt} u(x_0 + t\mathbf{b}, t) = \partial_t u(x_0 + t\mathbf{b}, t) + \frac{dx(t)}{dt} \cdot \nabla u(x_0 + t\mathbf{b}, t) = \big(\partial_t u + \mathbf{b} \cdot \nabla u\big)\big|_{(x_0 + t\mathbf{b}, t)} = 0! \tag{2.2}$$

> **【物理洞察：随体导数（Material Derivative）的本质】**
> 算子 $D_t := \partial_t + \mathbf{b} \cdot \nabla$（在一般流场 $\mathbf{v}(x,t)$ 中为 $\partial_t + \mathbf{v} \cdot \nabla$）正是连续介质力学灵魂般的**物质导数 / 随体导数**。偏微分方程 `(2.1)` 说穿了只有一句话：“**每一滴水珠都死死锁住它出发时携带的浓度数值，沿途分毫不增、分毫不减。**”

既然沿着时空空间 $\mathbb{R}^n_x \times \mathbb{R}_t$ 中每一根斜率固定的倾斜直线 $\mathcal{C}_{x_0} := \{(x_0 + t\mathbf{b}, t) : t \in \mathbb{R}\}$（称为方程 `(2.1)` 的**特征线 Characteristic Lines**），函数 $u$ 保持常值 $u(x_0 + t\mathbf{b}, t) = u(x_0, 0) = u_0(x_0)$，那么要想知道任意给定未来时空点 $(x, t)$ 处的浓度 $u(x, t)$，只需逆着水流方向回溯时间 $t$，找到这滴水珠在 $t = 0$ 时刻的“出生地” $x_0 = x - t\mathbf{b}$！于是，无需任何高深工具，我们一行便读出了常系数输运方程 Cauchy 问题的唯一光滑解：

$$u(x, t) = u_0(x - t\mathbf{b}). \tag{2.3}$$

从几何上看，在 $(n+1)$ 维时空 $\mathbb{R}^n \times [0, \infty)$ 中，向量 $(\mathbf{b}, 1) \in \mathbb{R}^{n+1}$ 张成了一族严格平行的倾斜直线簇；初始波形 $u_0(x)$ 就像一件刚性雕塑，被这族平行轨道在空间中以恒定速度 $\mathbf{b}$ 毫发无损地平移了位移 $t\mathbf{b}$——既没有振幅衰减，也没有波形展宽或畸变。不仅如此，即使初值 $u_0$ 在某点 $x_*$ 存在折角乃至阶跃间断（例如一团边界锐利的墨水滴），这一奇点也会原封不动地沿着特征线 $x(t) = x_* + t\mathbf{b}$ 向未来传播（这正是第 4 章 §4.1 特征超曲面传播奇点与第 26 章相空间波前集奇点传播定律的最简雏形）。

![图 2.1：常系数平流方程的时空平行特征线簇与波形刚性平移](./img/fig_2_1.png)

*图 2.1 常系数线性平流方程 $\partial_t u + b\partial_x u = 0$ 的时空特征几何与波形刚性平移。**(a)** 三个连续时刻 $t = 0, 1, 2$ 的空间浓度剖面 $u(x, t) = u_0(x - bt)$，无论光滑波峰还是不可微尖角均毫发无损地等距右移；**(b)** 时空平面 $(x, t)$ 中斜率恒为 $1/b$ 的平行特征直线簇，任意时空点 $(x, t)$ 的解值由逆流回溯起点 $x_0 = x - bt$ 唯一锁定。*

---

### 2.1.2 变系数可压缩流场与 Liouville 体积演化定理：散度如何主宰密度积聚？

真实自然界中的风场、洋流或工业管道流场绝少是处处均匀的常向量。设空间区域 $\mathbb{R}^n$ 中给定一个随空间与时间平滑变化的已知速度场 $\mathbf{v}(x, t) \in C^1(\mathbb{R}^n \times \mathbb{R}; \mathbb{R}^n)$。此时，一个极具迷惑性却至关重要的物理分野立刻浮出水面——**被动标量平流（Non-conservative Advection）**与**守恒密度输运（Conservative Continuity Equation）**绝不是同一个方程！

让我们仔细辨析这两个物理场景：
1. **水团的“身份标签 / 颜色 / 绝热位温” $u(x, t)$**：如果流体质点在运动过程中不与外界交换热量，每一粒流体微元依然保持其自身的温度值不变。因此随体导数为零：
   $$\partial_t u + \mathbf{v}(x, t) \cdot \nabla u = 0. \tag{2.4}$$
2. **可压缩流场中的“物质质量密度 / 气溶胶数密度 / 概率密度” $\rho(x, t)$**：单位体积内包含的粒子总数 $\rho(x, t)$ 必须服从第 1 章 §1.1 的通量守恒律 $\partial_t \rho + \nabla \cdot (\rho \mathbf{v}) = 0$！利用散度乘积法则 $\nabla \cdot (\rho \mathbf{v}) = \mathbf{v} \cdot \nabla \rho + (\nabla \cdot \mathbf{v})\rho$ 将其展开，我们得到**变系数线性守恒输运方程（连续性方程 Continuity Equation）**：
   $$\partial_t \rho + \nabla \cdot \big(\rho \mathbf{v}(x, t)\big) = 0 \qquad \Longleftrightarrow \qquad \partial_t \rho + \mathbf{v}(x, t) \cdot \nabla \rho = -\big(\nabla \cdot \mathbf{v}(x, t)\big)\, \rho. \tag{2.5}$$

请凝视式 `(2.5)` 右端多出来的那一项 $-\big(\nabla \cdot \mathbf{v}(x, t)\big)\rho$！为什么仅仅因为速度场散度 $\nabla \cdot \mathbf{v} < 0$（流场向内辐合汇聚），即使没有任何外部化学源生成新粒子，物质密度 $\rho$ 沿着流线也会发生**指数级暴涨积聚**？反之，当 $\nabla \cdot \mathbf{v} > 0$（流场向外膨胀发散）时，密度又会沿着流线指数稀释衰减？

代数展开只告诉了我们“是这样”，而微分几何中的**流映射体积演化定律（Liouville 公式）**则能让我们一眼看穿背后的物理图像：**总质量 $\delta M = \rho \, \delta V$ 死死守恒，当可压缩流场把无穷小随体控制体的体积 $\delta V(t)$ 挤压缩小时，装在里面的粒子无处可逃，单位体积密度 $\rho(t) = \delta M / \delta V(t)$ 必然精准地按体积倒数反比飙升！**

为了将这一几何直觉铸造为严格定理，考察速度场 $\mathbf{v}(x, t)$ 生成的**拉格朗日流映射（Lagrangian Flow Map）** $\Phi_t : \mathbb{R}^n \to \mathbb{R}^n$：对每个初始物质坐标（拉格朗日标签）$x_0 \in \mathbb{R}^n$，定义轨迹 $X(t) = \Phi_t(x_0)$ 为如下常微分方程初值问题的解：

$$\begin{cases} \dfrac{d}{dt} \Phi_t(x_0) = \mathbf{v}\big(\Phi_t(x_0), t\big), \\[6pt] \Phi_0(x_0) = x_0. \end{cases} \tag{2.6}$$

当 $\mathbf{v} \in C^1(\mathbb{R}^n \times \mathbb{R}; \mathbb{R}^n)$ 且满足关于空间变量的全局线性增长界 $|\mathbf{v}(x, t)| \lesssim 1 + |x|$ 时，经典常微分方程 Picard–Lindelöf 理论与光滑依赖性定理保证：对一切 $t \in \mathbb{R}$，$\Phi_t : \mathbb{R}^n \to \mathbb{R}^n$ 是全局 $C^1$ 微分同胚（可逆且逆映射 $\Phi_t^{-1}$ 亦 $C^1$ 光滑），其空间雅可比矩阵 $D\Phi_t(x_0) = \left( \frac{\partial \Phi_t^i(x_0)}{\partial x_{0, j}} \right)_{1 \le i, j \le n}$ 刻画了无穷小物质立方体随流动的线性拉伸、旋转与体积缩放。

**引理 2.1（流映射雅可比行列式的 Liouville 体积演化公式）**
设速度场 $\mathbf{v} \in C^1(\mathbb{R}^n \times \mathbb{R}; \mathbb{R}^n)$ 生成全局 $C^1$ 流映射族 $\{\Phi_t\}_{t \in \mathbb{R}}$，记雅可比行列式 $J(x_0, t) := \det\big(D\Phi_t(x_0)\big)$。则 $J(x_0, t)$ 关于时间 $t$ 可微，满足一阶线性常微分方程

$$\frac{d}{dt} \det\big(D\Phi_t(x_0)\big) = \big(\nabla \cdot \mathbf{v}\big)\big(\Phi_t(x_0), t\big)\, \det\big(D\Phi_t(x_0)\big), \qquad J(x_0, 0) = 1, \tag{2.7}$$

从而对一切 $(x_0, t) \in \mathbb{R}^n \times \mathbb{R}$ 恒有严格保向正性：

$$\det\big(D\Phi_t(x_0)\big) = \exp\left( \int_0^t (\nabla \cdot \mathbf{v})\big(\Phi_\tau(x_0), \tau\big)\, d\tau \right) > 0. \tag{2.8}$$

**【证明几何策略 / 标度直觉】**
如果直接对 $n \times n$ 行列式的 $n!$ 项全排列硬求导，下标将乱作一团。最通透的几何证法是利用**无穷小时间推进的半群分解**：从时刻 $t$ 到 $t + \varepsilon$，流体微团已经在位置 $x = \Phi_t(x_0)$ 处，接下来的极短时间 $\varepsilon$ 内，流映射不过是在当前位置上复合了一次微小的近恒等形变 $x \mapsto x + \varepsilon \mathbf{v}(x, t) + o(\varepsilon)$。而在单位矩阵 $I$ 附近，线性代数最基本的几何常识告诉我们：边长为 $1$ 的单位超立方体各边沿第 $i$ 轴微伸长 $\varepsilon \partial_{x_i} v_i$（非对角剪切项只把方块推斜成平行多面体，体积改变量是二阶无穷小 $O(\varepsilon^2)$！），故新体积精确等于 $\prod_{i=1}^n (1 + \varepsilon \partial_{x_i} v_i) = 1 + \varepsilon \sum_{i=1}^n \partial_{x_i} v_i + O(\varepsilon^2) = 1 + \varepsilon (\nabla \cdot \mathbf{v}) + O(\varepsilon^2)$！用行列式乘法定理将这两个变形相乘，一行即可拿下任意维数的 Liouville 公式。

**证明**：
首先对常微分方程 `(2.6)` 两端关于初始坐标 $x_0$ 求偏导数（由于 $\mathbf{v} \in C^1$，混合偏导数可交换次序），由复合函数链式法则得雅可比矩阵满足矩阵变分方程：

$$\frac{d}{dt} D\Phi_t(x_0) = D\mathbf{v}\big(\Phi_t(x_0), t\big)\, D\Phi_t(x_0), \qquad D\Phi_0(x_0) = I_n, \tag{2.9}$$

其中 $D\mathbf{v}(x, t) = (\partial_{x_j} v_i(x, t))_{n \times n}$ 为速度梯度矩阵，其迹恰为空间散度 $\operatorname{tr}(D\mathbf{v}) = \sum_{i=1}^n \partial_{x_i} v_i = \nabla \cdot \mathbf{v}$。

现固定 $t \in \mathbb{R}$，对无穷小时间增量 $\varepsilon \to 0$ 作一阶泰勒展开：

$$D\Phi_{t+\varepsilon}(x_0) = D\Phi_t(x_0) + \varepsilon D\mathbf{v}\big(\Phi_t(x_0), t\big) D\Phi_t(x_0) + o(\varepsilon) = \Big( I_n + \varepsilon D\mathbf{v}\big(\Phi_t(x_0), t\big) + o(\varepsilon) \Big) D\Phi_t(x_0).$$

注意在 $t=0$ 时 $\det(D\Phi_0) = \det(I_n) = 1$；先在可逆开区间（满足 $\det(D\Phi_t(x_0)) \neq 0$）内两边取行列式，由行列式乘法性质 $\det(AB) = \det(A)\det(B)$ 以及单位矩阵附近行列式的迹展开式 $\det(I_n + \varepsilon M + o(\varepsilon)) = 1 + \varepsilon \operatorname{tr}(M) + o(\varepsilon)$，立得：

$$\begin{aligned}
\det\big(D\Phi_{t+\varepsilon}(x_0)\big) &= \det\Big( I_n + \varepsilon D\mathbf{v}\big(\Phi_t(x_0), t\big) + o(\varepsilon) \Big)\, \det\big(D\Phi_t(x_0)\big) \\
&= \Big( 1 + \varepsilon \operatorname{tr} D\mathbf{v}\big(\Phi_t(x_0), t\big) + o(\varepsilon) \Big) \det\big(D\Phi_t(x_0)\big) \\
&= \det\big(D\Phi_t(x_0)\big) + \varepsilon \big(\nabla \cdot \mathbf{v}\big)\big(\Phi_t(x_0), t\big) \det\big(D\Phi_t(x_0)\big) + o(\varepsilon).
\end{aligned}$$

移项除以 $\varepsilon$ 并令 $\varepsilon \to 0$，即证得式 `(2.7)`。对标量齐次线性常微分方程 `(2.7)` 直接积分并代入初值 $J(x_0, 0) = 1$，立即给出指数公式 `(2.8)`。由于实指数函数恒严格为正，$J(x_0, t) > 0$ 在全时间轴 $\mathbb{R}$ 上自动延续成立，绝不会在有限时间内穿过零点退化。$\blacksquare$

手握 Liouville 公式 `(2.7)`，变系数守恒输运方程 `(2.5)` 的结构瞬间变得晶莹剔透！

**定理 2.1（变系数守恒输运方程的拉格朗日流解与质量推前守恒定理）**
设速度场 $\mathbf{v} \in C^1(\mathbb{R}^n \times \mathbb{R}; \mathbb{R}^n)$ 满足 $|\mathbf{v}(x, t)| \lesssim 1 + |x|$，初值密度 $\rho_0 \in C^1(\mathbb{R}^n)$。则守恒连续性方程 Cauchy 问题

$$\begin{cases} \partial_t \rho + \nabla \cdot \big(\rho \mathbf{v}(x, t)\big) = 0, & (x, t) \in \mathbb{R}^n \times \mathbb{R}, \\[4pt] \rho(x, 0) = \rho_0(x), & x \in \mathbb{R}^n \end{cases} \tag{2.10}$$

存在唯一的全局经典解 $\rho \in C^1(\mathbb{R}^n \times \mathbb{R})$。沿任意流线 $x = \Phi_t(x_0)$，密度与流映射雅可比行列式的乘积严格守恒：

$$\rho\big(\Phi_t(x_0), t\big)\, \det\big(D\Phi_t(x_0)\big) = \rho_0(x_0), \tag{2.11}$$

等价地在欧拉坐标 $(x, t)$ 下显式表示为：

$$\rho(x, t) = \frac{\rho_0\big(\Phi_t^{-1}(x)\big)}{\det\big(D\Phi_t(\Phi_t^{-1}(x))\big)} = \rho_0\big(\Phi_t^{-1}(x)\big)\, \exp\left( -\int_0^t (\nabla \cdot \mathbf{v})\big(\Phi_\tau(\Phi_t^{-1}(x)), \tau\big)\, d\tau \right). \tag{2.12}$$

此外，对任意有界可测初始物质域 $\mathcal{U}_0 \subset \mathbb{R}^n$ 及其随体演化域 $\mathcal{U}_t := \Phi_t(\mathcal{U}_0)$，随体总质量永恒不变：

$$\int_{\mathcal{U}_t} \rho(x, t)\, dx = \int_{\mathcal{U}_0} \rho_0(x_0)\, dx_0. \tag{2.13}$$

**证明**：
设 $\rho \in C^1(\mathbb{R}^n \times \mathbb{R})$ 为 `(2.10)` 的任意经典解。固定初始点 $x_0 \in \mathbb{R}^n$，考察乘积函数 $m(t) := \rho(\Phi_t(x_0), t) \det(D\Phi_t(x_0))$。利用链式法则、方程 `(2.5)` 以及引理 2.1 的式 `(2.7)` 对时间 $t$ 求导：

$$\begin{aligned}
\frac{d}{dt}\Big[ \rho\big(\Phi_t(x_0), t\big) \det\big(D\Phi_t(x_0)\big) \Big] &= \Big( \partial_t \rho + \mathbf{v} \cdot \nabla \rho \Big)\Big|_{(\Phi_t(x_0), t)} \det\big(D\Phi_t(x_0)\big) + \rho\big(\Phi_t(x_0), t\big) \Big( (\nabla \cdot \mathbf{v})\, \det(D\Phi_t) \Big) \\
&= \Big( \partial_t \rho + \mathbf{v} \cdot \nabla \rho + (\nabla \cdot \mathbf{v})\rho \Big)\Big|_{(\Phi_t(x_0), t)} \det\big(D\Phi_t(x_0)\big) \\
&= \big(\partial_t \rho + \nabla \cdot (\rho \mathbf{v})\big)\Big|_{(\Phi_t(x_0), t)} \det\big(D\Phi_t(x_0)\big) = 0.
\end{aligned}$$

因此 $m(t) \equiv m(0) = \rho_0(x_0) \cdot 1 = \rho_0(x_0)$，这证得了沿特征线的唯一性与恒等式 `(2.11)`；由 $\Phi_t$ 的全局微分同胚性令 $x_0 = \Phi_t^{-1}(x)$ 并代入式 `(2.8)` 即得显式解 `(2.12)`。反之，若由 `(2.12)` 定义 $\rho(x, t)$（当 $\mathbf{v}$ 仅 $C^1$ 时，$D\Phi_t$ 先验仅为连续函数，但注意到式 `(2.12)` 第二个等号右端仅含 $\Phi_t^{-1} \in C^1$ 与连续函数 $\nabla \cdot \mathbf{v}$ 复合后的积分，故可直接验证或由光滑逼近知 $\rho \in C^1$ 严格满足 `(2.10)`）。最后，在积分 $\int_{\Phi_t(\mathcal{U}_0)} \rho(x, t)\, dx$ 中作微分同胚变量替换 $x = \Phi_t(x_0)$，面积/体积元变换为 $dx = |\det D\Phi_t(x_0)|\, dx_0 = \det(D\Phi_t(x_0))\, dx_0$，代入式 `(2.11)` 立即证得质量推前守恒式 `(2.13)`（在现代测度论与第 27 章最优传输语言中，这记作推前测度恒等式 $\rho(\cdot, t)\mathcal{L}^n = (\Phi_t)_\# (\rho_0 \mathcal{L}^n)$）。$\blacksquare$

> **【几何透视：从不可压缩流体到现代生成式 AI 的对数似然方程】**
> 定理 2.1 一石三鸟地串起了整部偏微分方程史的三座高峰：
> 1. **不可压缩流（$\nabla \cdot \mathbf{v} \equiv 0$）**：此时 $\det(D\Phi_t) \equiv 1$，流映射 $\Phi_t$ 是**保体积微分同胚**（第 19 章 §19.2 Arnold 无穷维测地线流形 $\operatorname{SDiff}(\Omega)$ 的元素！），守恒方程 `(2.5)` 与非守恒平流方程 `(2.4)` 完全重合，一切 $L^p$ 范数 $\|\rho(\cdot, t)\|_{L^p} = \|\rho_0\|_{L^p}$ 永恒不变；
> 2. **粗糙速度场反例警钟**：定理 2.1 的基石是 $\mathbf{v}$ 对空间变量 Lipschitz 连续（保证流线常微分方程 `(2.6)` 解唯一）。若速度场降低正则性至仅 Hölder 连续——例如一维反例 $v(x) = \operatorname{sgn}(x)|x|^{1/2}$，在原点 $x=0$ 处流线发生非唯一分岔（Peano 现象：$X(t) = \pm \frac{1}{4}(t - t_0)_+^2$ 可随时从静止启动！），经典流映射瞬间崩溃！如何在仅有 Sobolev 正则性 $\mathbf{v} \in W^{1,p}$ 的粗糙流场中拯救输运方程唯一性，催生了 1989 年菲尔兹奖得主 P.-L. Lions 与 R. DiPerna 创立的**重整化解理论（DiPerna–Lions Theory）**；
> 3. **连续归一化流（CNF）瞬时变量替换公式**：对式 `(2.11)` 取对数再求时间导数，即得对数密度沿轨迹演化的迹公式 $\frac{d}{dt}\ln\rho(\Phi_t(x_0), t) = -(\nabla \cdot \mathbf{v})(\Phi_t(x_0), t)$。这正是第 32 章 §32.4（连续归一化流与流匹配）之所以无需计算昂贵的 $O(D^3)$ 百万维雅可比行列式、仅靠无偏估计一阶散度就能精确计算生成图像概率似然的数学心脏！

![图 2.2：变系数可压缩流映射的流管收缩与 Liouville 雅可比体积-密度反比律](./img/fig_2_2.png)

*图 2.2 变系数连续性方程 $\partial_t \rho + \nabla\cdot(\rho\mathbf{v}) = 0$ 的流管演化与 Liouville 体积—密度反比几何。**(a)** 在负散度辐合流场（$\nabla\cdot\mathbf{v} < 0$）中，随体物质微团 $\mathcal{U}_t = \Phi_t(\mathcal{U}_0)$ 的体积按雅可比行列式 $\det D\Phi_t = \exp(\int_0^t \nabla\cdot\mathbf{v}\,d\tau)$ 指数收缩，守恒粒子群被迫拥挤使局部密度 $\rho$ 按体积倒数反比飙升；**(b)** 在零散度不可压缩流场（$\nabla\cdot\mathbf{v} \equiv 0$）中，微团虽受剧烈剪切变形但严格保面积（$\det D\Phi_t \equiv 1$），沿流线密度恒定不变。*

---

### 2.1.3 物理与生物建模实战：年龄结构种群动力学与管道反应对流

一阶线性方程绝非只能被动搬运初值；当特征线撞上区域边界，或者流体微团沿途伴随生化反应源汇时，特征线法能以外科手术般的精准度切分不同物理机制的影响域。我们来看两个极具代表性的真实系统。

#### 实例一：McKendrick–von Foerster 年龄结构人口方程与特征分界线

在传染病学、细胞增殖动力学与人口统计学中，不同年龄个体的死亡率与生育率天差地别，单纯统计总人口的常微分方程完全无力刻画老龄化波峰或婴儿潮的推移。引入**年龄变量** $a \ge 0$ 与时间 $t \ge 0$，记 $\varrho(a, t)$ 为时刻 $t$ 的**年龄密度函数**（使得年龄介于 $[a_1, a_2]$ 之间的个体总数为 $\int_{a_1}^{a_2} \varrho(a, t)\, da$；此处采用 $\varrho$ 以严格区分空间维数 $n$）。

生理学上最朴素却铁面无私的定律是：**时间每流逝 $\Delta t$ 秒，每个存活个体的生理年龄也严格增长 $\Delta a = \Delta t$ 秒**（即“年龄流速”恒为 $da/dt = 1$）！设年龄为 $a$ 的个体在时刻 $t$ 的瞬时死亡率系数为 $\mu(a, t) \ge 0$，生育率系数为 $\beta(a, t) \ge 0$。对年龄区间 $[a, a + \Delta a]$ 应用第 1 章 §1.1 的通量平衡（流入通量 $\varrho(a, t) \cdot 1$ 减去流出通量 $\varrho(a+\Delta a, t) \cdot 1$ 再减去区间内死亡损耗），令 $\Delta a \to 0$ 即得著名的 **McKendrick–von Foerster 方程**（定义在第一象限 $a > 0, t > 0$ 上）：

$$\begin{cases}
\partial_t \varrho(a, t) + \partial_a \varrho(a, t) = -\mu(a, t)\, \varrho(a, t), & a > 0,\ t > 0, \\[6pt]
\varrho(0, t) = B(t) := \displaystyle\int_0^\infty \beta(a, t)\, \varrho(a, t)\, da, & t > 0 \quad (\text{新生儿非局部边界条件}), \\[8pt]
\varrho(a, 0) = \varrho_0(a), & a \ge 0 \quad (\text{初始人口年龄金字塔}).
\end{cases} \tag{2.14}$$

在年龄—时间象限 $(a, t) \in [0, \infty) \times [0, \infty)$ 中，特征线方程为 $\frac{da}{dt} = 1$，即一族倾角 $45^\circ$ 的平行直线 $a - t = \text{const}$。沿着任意一条特征线参数化 $(a(s), t(s)) = (a_0 + s, t_0 + s)$，偏微分方程化为一阶线性衰减常微分方程 $\frac{d}{ds}\varrho = -\mu(a_0+s, t_0+s)\varrho$。

美妙的几何现象出现了——**过原点的主对角特征线 $a = t$ 将整个第一象限一刀劈成了命运截然不同的两大区域**：
- **存量世代区（$a \ge t$）**：沿着特征线往回追溯，它在 $t = 0$ 时撞上正半年龄轴 $a_0 = a - t \ge 0$！这批人在初始普查时刻 $t=0$ 就已经活在世上（当时年龄为 $a - t$），其密度完全由初值 $\varrho_0$ 乘沿途存活概率唯一锁定：
  $$\varrho(a, t) = \varrho_0(a - t)\, \exp\left( -\int_0^t \mu(a - t + \tau, \tau)\, d\tau \right) \qquad (a \ge t). \tag{2.15a}$$
- **新生世代区（$0 \le a < t$）**：沿着特征线往回追溯，尚未退到 $t=0$ 就先在时刻 $t_b = t - a > 0$ 撞上了左边界年龄零轴 $a = 0$！这批人是在初始时刻之后新出生的世代（出生时刻恰为 $t - a$），其密度由出生那一刻的新生儿边界通量 $B(t - a)$ 乘从 $0$ 岁长到 $a$ 岁的存活概率给出：
  $$\varrho(a, t) = B(t - a)\, \exp\left( -\int_0^a \mu(\sigma, t - a + \sigma)\, d\sigma \right) \qquad (0 \le a < t). \tag{2.15b}$$

注意：倘若初始人口金字塔与初始生育率在原点不满足相容衔接条件 $\varrho_0(0) = \int_0^\infty \beta(a, 0)\varrho_0(a)\, da$，那么新旧两代人的分界跳跃间断就会永远骑在特征分界线 $a = t$ 上向高龄推移！进一步将 `(2.15a)`–`(2.15b)` 代回式 `(2.14)` 的非局部出生边界积分，未知二元偏微分方程瞬间精确归结为关于单一时间函数 $B(t)$ 的经典 **Lotka–Volterra 更新积分方程（Renewal Integral Equation）**，从而彻底解耦求解。

#### 实例二：非均匀流速管道反应器中的对流—衰减—分布式注入

考虑横截面积恒定、流速 $v(x) > 0$（随管道局部加热膨胀而缓慢变化）的一维平推流化学反应器（或接纳沿途排污口的河段），反应物浓度 $c(x, t)$ 满足带线性一级降解速率 $k(x) \ge 0$ 与外源注入率 $S(x, t)$ 的非齐次线性方程：

$$\partial_t c + v(x)\partial_x c + k(x)c = S(x, t) \qquad (x \in \mathbb{R},\ t > 0), \qquad c(x, 0) = c_0(x). \tag{2.16}$$

引入**走时坐标（Travel-Time Coordinate）** $\tau(x) := \int_0^x \frac{d\xi}{v(\xi)}$（表示流体质点从基准点 $0$ 漂流到 $x$ 所需的物理时间，$\tau'(x) = 1/v(x) > 0$），特征曲线在 $(x, t)$ 平面上正是弯曲曲线族 $t - \tau(x) = \text{const}$。沿着质点轨迹 $\frac{dX}{ds} = v(X(s))$（从 $s=0$ 处的 $X(0) = x_0$ 演化到 $s=t$ 处的 $X(t) = x$），方程 `(2.16)` 化为线性非齐次常微分方程 $\frac{d}{ds}c(X(s), s) + k(X(s))c(X(s), s) = S(X(s), s)$。乘以积分因子（反应衰减核）积分，立即得到兼具齐次初值记忆与沿途源项累积（Duhamel 叠加原理的流线版！）的精确表示：

$$c(x, t) = c_0\big(X(0; x, t)\big) e^{-\int_0^t k(X(s; x, t))\, ds} + \int_0^t S\big(X(s; x, t), s\big) e^{-\int_s^t k(X(\eta; x, t))\, d\eta}\, ds, \tag{2.17}$$

其中 $X(s; x, t) = \tau^{-1}(\tau(x) - (t - s))$ 表示在时刻 $t$ 抵达位置 $x$ 的那滴液体在过去时刻 $s \in [0, t]$ 途经的上游坐标。公式 `(2.17)` 清晰地展示出：每一个历史时刻 $s$ 在上游点 $X(s; x, t)$ 注入的微元污染量 $S\, ds$，都会沿着同一条特征流线漂向下游，并在剩余漂流时段 $[s, t]$ 内经历指数衰减 $e^{-\int_s^t k\, d\eta}$ 后准时汇聚于观测点 $(x, t)$。

---

## 2.2 拟线性方程的几何真身：三维空间中向量场编织解曲面

### 2.2.1 法向量正交恒等式：把偏微分方程翻译为切向量场相切条件

现在，让我们迈出从线性世界通往非线性世界的决定性一步。在 `§2.1` 中，特征线的空间速度完全由外加背景流场 $\mathbf{v}(x, t)$ 预先给定，与未知函数 $u$ 的大小毫无瓜葛；而在真实的气体声波、浅水长波、交通车流乃至色散光学包络中，**波自身振幅 $u$ 的高低会直接改变局部介质的传播速度**！

考察空间区域 $\Omega \subset \mathbb{R}^n$ 上最一般的一阶**拟线性偏微分方程（First-Order Quasilinear PDE）**。为了获得最鲜明的三维空间几何视觉，我们先聚焦于两个自变量 $(x, y) \in \Omega \subset \mathbb{R}^2$ 的标准形式（随后无缝推广至任意 $n$ 维）：

$$a(x, y, u)\, \partial_x u + b(x, y, u)\, \partial_y u = c(x, y, u), \tag{2.18}$$

或者在一般 $n$ 维空间坐标 $x = (x_1, \dots, x_n) \in \Omega \subset \mathbb{R}^n$ 下写作：

$$\sum_{i=1}^n a_i(x, u)\, \partial_{x_i} u = c(x, u) \qquad \Longleftrightarrow \qquad \mathbf{a}(x, u) \cdot \nabla u = c(x, u), \tag{2.19}$$

其中系数 $\mathbf{a}(x, z) = (a_1(x, z), \dots, a_n(x, z))$ 与右端项 $c(x, z)$ 是定义在扩展图像空间开集 $\mathcal{D} \subset \mathbb{R}^n_x \times \mathbb{R}_z$ 上的已知 $C^1$ 函数（注意：在演化问题中，只需将最后一个自变量 $x_n$ 或 $y$ 指认为时间变量 $t$，并取对应系数 $a_n \equiv 1$，式 `(2.19)` 就涵盖了 $\partial_t u + \sum_{i=1}^{n-1} a_i(x', t, u)\partial_{x_i} u = c(x', t, u)$）。之所以称为“**拟线性（Quasilinear）**”，是因为最高阶（一阶）偏导数 $\nabla u$ 依然呈**一次线性组合**出现，唯独其组合系数 $\mathbf{a}(x, u)$ 与源项 $c(x, u)$ 允许任意非线性地依赖于未知函数值 $u$ 本身。

怎样一眼看穿式 `(2.18)` 或 `(2.19)` 的几何本质？千万不要把 $u(x, y)$ 仅仅想成一个代数映射，而请把它升格为三维图像空间 $\mathbb{R}^3_{x, y, z}$ 中的一张二维光滑**解曲面（Integral / Solution Surface）**：

$$\mathcal{M}_u = \operatorname{Graph}(u) := \big\{ (x, y, z) \in \mathbb{R}^3 : (x, y) \in \Omega,\ z = u(x, y) \big\}.$$

由隐函数形式 $G(x, y, z) := u(x, y) - z = 0$ 可知，在解曲面 $\mathcal{M}_u$ 上任意一点 $P = (x, y, u(x, y))$ 处，曲面的切平面 $T_P \mathcal{M}_u$ 由三维法向量

$$\mathbf{N}(x, y) := \nabla_{x, y, z} G = \big(\partial_x u(x, y),\, \partial_y u(x, y),\, -1\big) \in \mathbb{R}^3 \setminus \{\mathbf{0}\}$$

唯一确定（在 $n$ 维情形下，超曲面 $\operatorname{Graph}(u) \subset \mathbb{R}^{n+1}$ 的法向量为 $\mathbf{N}(x) = (\nabla u(x), -1) \in \mathbb{R}^{n+1}$，因其第 $(n+1)$ 分量恒为 $-1 \neq 0$，法向量永远非零，图像超曲面绝无垂直折叠）。

此时，只需将拟线性方程 `(2.18)` 右端的 $c(x, y, u)$ 移到左端，整条偏微分方程瞬间化为一个令人拍案叫绝的三维欧氏内积正交恒等式：

$$a(x, y, u)\partial_x u + b(x, y, u)\partial_y u - c(x, y, u) = 0 \quad \Longleftrightarrow \quad \big(a(x, y, u),\, b(x, y, u),\, c(x, y, u)\big) \cdot \big(\partial_x u,\, \partial_y u,\, -1\big) = 0! \tag{2.20}$$

一个向量与曲面的法向量 $\mathbf{N}$ 内积为零，在几何上意味着什么？**意味着该向量必然躺在这张曲面的切平面 $T_P \mathcal{M}_u$ 之内！**

**定义 2.1（特征向量场与特征曲线）**
对于开集 $\mathcal{D} \subset \mathbb{R}^n_x \times \mathbb{R}_z$ 上的一阶拟线性方程 $\mathbf{a}(x, u) \cdot \nabla u = c(x, u)$（假设在所论区域内 $(\mathbf{a}(x, z), c(x, z)) \neq \mathbf{0}$），定义 $(n+1)$ 维图像空间 $\mathcal{D}$ 上的**特征向量场（Characteristic Vector Field）**为：

$$\mathbf{V}(x, z) := \big(a_1(x, z),\, \dots,\, a_n(x, z),\, c(x, z)\big) = \big(\mathbf{a}(x, z),\, c(x, z)\big) \in \mathbb{R}^{n+1}. \tag{2.21}$$

特征向量场 $\mathbf{V}$ 在图像空间 $\mathcal{D} \subset \mathbb{R}^{n+1}$ 中的积分曲线——即满足自治常微分方程组

$$\frac{dx}{ds} = \mathbf{a}(x(s), z(s)), \qquad \frac{dz}{ds} = c(x(s), z(s)) \tag{2.22}$$

的光滑空间曲线 $s \mapsto (x(s), z(s)) \in \mathcal{D}$——称为该拟线性方程的**特征曲线（Characteristic Curves，或空间特征线）**；而特征曲线向 $n$ 维底空间 $\mathbb{R}^n_x$ 的自然投影 $s \mapsto x(s) \in \Omega$ 则称为**特征底投影（Projected Characteristics / Base Characteristics）**。

正交恒等式 `(2.20)` 赋予了我们如下统摄全局的几何字典：

> **【几何透视：解曲面即是特征流线的编织物】**
> 光滑函数 $u \in C^1(\Omega)$ 是一阶拟线性方程 `(2.19)` 的解，**当且仅当在图像超曲面 $\mathcal{M}_u = \operatorname{Graph}(u) \subset \mathbb{R}^{n+1}$ 的每一点 $P = (x, u(x))$ 处，已知的特征向量 $\mathbf{V}(P)$ 都严格相切于 $\mathcal{M}_u$（即 $\mathbf{V}(P) \in T_P \mathcal{M}_u$）！**
> 根据常微分方程流形不变性基本引理，一个光滑向量场处处相切于某子流形，等价于从该子流形上任一点出发的特征积分曲线整条都严丝合缝地贴在该子流形内部。换言之，**拟线性偏微分方程的一切解曲面，无一例外都是由图像空间中的一族特征曲线像竹篾或丝线一样并排“编织”而成的流不变曲面！**

借助这本几何字典，一阶方程的三大层级差异也顿时一目了然：
1. **线性方程**（$\mathbf{a} = \mathbf{a}(x)$，$c = d(x)u + f(x)$）与**半线性方程**（$\mathbf{a} = \mathbf{a}(x)$，$c = c(x, u)$）：水平分量 $\frac{dx}{ds} = \mathbf{a}(x)$ 根本不含高度 $z$！因此底空间 $\mathbb{R}^n_x$ 上的特征底投影曲线网是**预先焊死、与初值高低无关**的，非线性项 $c(x, u)$ 仅仅影响沿着固定底投影向上攀爬的高度演化 $\frac{dz}{ds} = c(x(s), z)$（至多发生类似 $\dot{z} = z^2$ 的振幅无穷大爆破，绝不会发生特征底投影交叉！）；
2. **真拟线性方程**（$\mathbf{a} = \mathbf{a}(x, z)$ 实质依赖高度 $z$）：在图像空间 $\mathbb{R}^{n+1}$ 中，$\mathbf{V}(x, z)$ 依然是一个规规矩矩的单值光滑向量场，空间特征曲线在 $\mathbb{R}^{n+1}$ 中由于常微分方程解的唯一性**永远不可能相交**！然而，不同高度 $z_1 \neq z_2$ 处的特征向量 $(\mathbf{a}(x, z_1), c(x, z_1))$ 与 $(\mathbf{a}(x, z_2), c(x, z_2))$ 指向不同的水平方向——当把互不相交的空间丝线投影到底空间 $\mathbb{R}^n_x$ 时，高处的快线与低处的慢线便会在底平面上斜向交叉重叠，这正是本节与 `§2.3`–`§2.4` 一切激波奇观的总根源！（对比第 3 章 §3.2：若进一步走到完全非线性方程 $F(x, u, \nabla u) = 0$，连三维图像空间中的单一向量场 $\mathbf{V}$ 都不复存在，必须升维至 $(2n+1)$ 维接触射丛 $J^1(\mathbb{R}^n)$ 方能重获单值特征流！）

![图 2.3：三维图像空间中特征向量场编织解曲面与法向量正交几何](./img/fig_2_3.png)

*图 2.3 一阶拟线性方程 $a\partial_x u + b\partial_y u = c$ 的三维特征编织几何。方程等价于特征向量 $\mathbf{V} = (a, b, c)$ 与解曲面法向量 $\mathbf{N} = (\partial_x u, \partial_y u, -1)$ 处处正交（$\mathbf{V}\cdot\mathbf{N} = 0$），故 $\mathbf{V}$ 恒躺在切平面 $T_P\mathcal{M}_u$ 内；从横截于特征底投影的初始曲线 $\Gamma$ 出发，积分曲线簇像织布梭线一样流淌编织出光滑解曲面 $\mathcal{M}_u$。*

---

### 2.2.2 织布机上的 Cauchy 问题：横截性条件与局部存在唯一性定理

明白了“解曲面由特征曲线编织而成”，求解一阶拟线性方程的 **Cauchy 初边值问题**在几何上就变成了极富画面感的织布机操作：
设在底空间 $\Omega \subset \mathbb{R}^n$ 内给定一张光滑的 $(n-1)$ 维初始超曲面 $\Gamma_0$（当 $n=2$ 时，$\Gamma_0$ 就是平面 $(x, y)$ 上的一条光滑初始曲线），其参数表示为 $\sigma = (\sigma_1, \dots, \sigma_{n-1}) \mapsto x_0(\sigma) \in \Gamma_0$（$\sigma \in U \subset \mathbb{R}^{n-1}$，秩 $\operatorname{rank} Dx_0(\sigma) = n - 1$），并在 $\Gamma_0$ 上指定光滑初值函数 $u|_{\Gamma_0} = \varphi$，记 $\varphi(\sigma) := \varphi(x_0(\sigma))$。

在 $(n+1)$ 维图像空间 $\mathcal{D} \subset \mathbb{R}^n_x \times \mathbb{R}_z$ 中，这组初值条件精确抬升为一个 $(n-1)$ 维光滑**初始子流形（Cauchy 流形 / 经线框）**：

$$\Gamma := \Big\{ \big(x_0(\sigma),\, \varphi(\sigma)\big) : \sigma \in U \subset \mathbb{R}^{n-1} \Big\} \subset \mathcal{D}. \tag{2.23}$$

现在启动织布机：以 $\Gamma$ 上的每一个点 $(x_0(\sigma), \varphi(\sigma))$ 为起点，沿着特征向量场 $\mathbf{V} = (\mathbf{a}, c)$ 放出一条特征曲线 $(X(\sigma, s), Z(\sigma, s))$，满足特征常微分方程组：

$$\begin{cases}
\dfrac{\partial X}{\partial s}(\sigma, s) = \mathbf{a}\big(X(\sigma, s), Z(\sigma, s)\big), & X(\sigma, 0) = x_0(\sigma), \\[8pt]
\dfrac{\partial Z}{\partial s}(\sigma, s) = c\big(X(\sigma, s), Z(\sigma, s)\big), & Z(\sigma, 0) = \varphi(\sigma).
\end{cases} \tag{2.24}$$

当参数 $(\sigma_1, \dots, \sigma_{n-1}, s)$ 在 $U \times (-\varepsilon, \varepsilon) \subset \mathbb{R}^n$ 内变动时，空间映射 $(\sigma, s) \mapsto (X(\sigma, s), Z(\sigma, s)) \in \mathbb{R}^{n+1}$ 扫出了一片候选的 $n$ 维特征编织薄片！但这里隐藏着一个致命的关键问题：**这片参数薄片真的能写成底空间坐标 $x = (x_1, \dots, x_n)$ 上的单值光滑函数图像 $z = u(x)$ 吗？**

想象一下织布机：如果梭子飞行的方向（特征底投影向量 $\mathbf{a}$）与预先绷好的经线 $\Gamma_0$ **横截相交**（不贴着经线走），梭子每次往返就能把线拉开，顺利织出一张具有面积的二维布匹；反之，如果梭子恰好顺着经线 $\Gamma_0$ 的切线方向滑行，无论来回滑多少趟，丝线都只是原地叠在一根一维细线上，根本拉不出二维曲面！这一定性直觉直接提炼为偏微分方程理论中无处不在的**非特征 / 横截性条件**。

**定义 2.2（非特征超曲面与横截性条件 Transversality Condition）**
设 $(n-1)$ 维光滑超曲面 $\Gamma_0 \subset \Omega \subset \mathbb{R}^n$ 在点 $x_0 = x_0(\sigma^*) \in \Gamma_0$ 处的单位法向量记为 $\boldsymbol{\nu}_0(x_0) \in \mathbb{R}^n$，初值为 $\varphi(\sigma^*)$。称 Cauchy 初值对 $(\Gamma_0, \varphi)$ 在点 $\sigma^*$ 处满足**非特征条件（或横截性条件）**，如果特征底投影向量 $\mathbf{a}(x_0, \varphi(\sigma^*))$ 不躺于 $\Gamma_0$ 的切空间 $T_{x_0}\Gamma_0$ 内，即：

$$\mathbf{a}\big(x_0(\sigma^*), \varphi(\sigma^*)\big) \cdot \boldsymbol{\nu}_0\big(x_0(\sigma^*)\big) \neq 0, \tag{2.25}$$

或者等价地，用局部参数坐标 $\sigma = (\sigma_1, \dots, \sigma_{n-1})$ 的 $n-1$ 个线性无关切向量 $\frac{\partial x_0}{\partial \sigma_1}, \dots, \frac{\partial x_0}{\partial \sigma_{n-1}}$ 表示为 $n \times n$ 雅可比行列式非零：

$$\Delta_{\mathrm{trans}}(\sigma^*) := \det \begin{pmatrix}
\dfrac{\partial x_0}{\partial \sigma_1}(\sigma^*) & \cdots & \dfrac{\partial x_0}{\partial \sigma_{n-1}}(\sigma^*) & \mathbf{a}\big(x_0(\sigma^*), \varphi(\sigma^*)\big)
\end{pmatrix}_{n \times n} \neq 0. \tag{2.26}$$

特别地，在二维平面 $(x, y) \in \mathbb{R}^2$ 中，设初始曲线为 $\sigma \mapsto (x_0(\sigma), y_0(\sigma))$，横截性条件 `(2.26)` 化为极其直观的二阶行列式判据：

$$x_0'(\sigma^*)\, b\big(x_0(\sigma^*), y_0(\sigma^*), \varphi(\sigma^*)\big) - y_0'(\sigma^*)\, a\big(x_0(\sigma^*), y_0(\sigma^*), \varphi(\sigma^*)\big) \neq 0. \tag{2.27}$$

**定理 2.2（一阶拟线性方程 Cauchy 问题的特征编织局部存在唯一性定理）**
设系数 $\mathbf{a} \in C^k(\mathcal{D}; \mathbb{R}^n)$、$c \in C^k(\mathcal{D}; \mathbb{R})$（整数 $k \ge 1$），初始超曲面参数化 $x_0 \in C^k(U; \Omega)$ 与初值函数 $\varphi \in C^k(U; \mathbb{R})$ 在某点 $\sigma^* \in U$ 处满足 $(x_0(\sigma^*), \varphi(\sigma^*)) \in \mathcal{D}$ 及横截性条件 `(2.26)`。则存在点 $x^* := x_0(\sigma^*) \in \Omega$ 在 $\mathbb{R}^n$ 中的一个开邻域 $W \subset \Omega$，使得拟线性 Cauchy 问题

$$\begin{cases}
\mathbf{a}(x, u) \cdot \nabla u = c(x, u), & x \in W, \\[4pt]
u\big(x_0(\sigma)\big) = \varphi(\sigma), & x_0(\sigma) \in \Gamma_0 \cap W
\end{cases} \tag{2.28}$$

在 $W$ 内存在**唯一**的经典解 $u \in C^k(W)$。并且该解在参数邻域上由特征流 `(2.24)` 通过逆映射 $(\sigma, s) = \Psi(x) := X^{-1}(x)$ 显式给出：$u(x) = Z\big(\Psi(x)\big)$。

**【证明几何策略 / 标度直觉】**
定理的证明只有三个严丝合缝的几何齿轮：（1）**流形编织（ODE 流存在性）**：由常微分方程解对初值与参数的 $C^k$ 光滑依赖性，特征方程组 `(2.24)` 在 $(\sigma^*, 0)$ 附近织出一张光滑参数映射 $(\sigma, s) \mapsto (X(\sigma, s), Z(\sigma, s))$；（2）**底投影展开（逆映射定理）**：底坐标映射 $X(\sigma, s)$ 在初始面 $s=0$ 处的空间雅可比矩阵，前 $n-1$ 列正是初始超曲面的切标架 $\partial_{\sigma_j} x_0$，最后一列恰为特征推进速度 $\partial_s X|_{s=0} = \mathbf{a}(x_0, \varphi)$！横截性条件 `(2.26)` 刚好保证这 $n$ 个向量线性无关，从而逆映射定理允许我们将局部坐标从曲纹特征网格 $(\sigma, s)$ 光滑反解回欧氏笛卡尔坐标 $x$；（3）**相切验算与唯一性锁定**：链式法则立即确认 $Z(X^{-1}(x))$ 沿着 $s$ 方向的变化率自动满足偏微分方程，而任何其他 $C^1$ 解的图像一旦包含 $\Gamma$，由于特征向量场与其相切，常微分方程唯一性就迫使它的图像在局部与这张特征编织面分毫不差地重合！

**证明**：
**第一步（构造局部特征坐标微分同胚）**。由于 $\mathbf{a}, c, x_0, \varphi$ 均属于 $C^k$（$k \ge 1$），根据常微分方程组 `(2.24)` 的局部存在唯一性及对初值参数的 $C^k$ 光滑依赖定理，存在 $\sigma^*$ 在 $U$ 中的开邻域 $U_1$ 及实数 $\varepsilon > 0$，使得式 `(2.24)` 在圆柱域 $Q := U_1 \times (-\varepsilon, \varepsilon) \subset \mathbb{R}^n$ 上存在唯一解 $(X(\sigma, s), Z(\sigma, s)) \in C^k(Q; \mathcal{D})$。

考察底空间坐标映射 $X : Q \to \mathbb{R}^n$，$(\sigma_1, \dots, \sigma_{n-1}, s) \mapsto X(\sigma, s)$。在基准点 $(\sigma^*, 0)$ 处计算其 $n \times n$ 雅可比矩阵：由于 $X(\sigma, 0) = x_0(\sigma)$，对 $1 \le j \le n-1$ 有 $\frac{\partial X}{\partial \sigma_j}(\sigma^*, 0) = \frac{\partial x_0}{\partial \sigma_j}(\sigma^*)$；而由 `(2.24)` 第一式有 $\frac{\partial X}{\partial s}(\sigma^*, 0) = \mathbf{a}(x_0(\sigma^*), \varphi(\sigma^*))$。因此，

$$\det D_{\sigma, s} X(\sigma^*, 0) = \det \begin{pmatrix} \dfrac{\partial x_0}{\partial \sigma_1}(\sigma^*) & \cdots & \dfrac{\partial x_0}{\partial \sigma_{n-1}}(\sigma^*) & \mathbf{a}\big(x_0(\sigma^*), \varphi(\sigma^*)\big) \end{pmatrix} = \Delta_{\mathrm{trans}}(\sigma^*) \neq 0.$$

由多元微积分**逆映射定理（Inverse Function Theorem）**，存在 $(\sigma^*, 0)$ 的缩小开邻域 $Q_0 = U_0 \times (-\delta, \delta) \subset Q$（可取 $U_0$ 连通且对每个 $\sigma \in U_0$ 区间 $\{s : (\sigma, s) \in Q_0\}$ 为包含 $0$ 的开区间）以及 $x^* = x_0(\sigma^*)$ 在 $\Omega$ 中的开邻域 $W := X(Q_0)$，使得 $X : Q_0 \to W$ 是 $C^k$ 微分同胚。记其 $C^k$ 逆映射为

$$\Psi = (\boldsymbol{\sigma}, S) : W \to Q_0, \qquad x \longmapsto \big(\sigma_1(x), \dots, \sigma_{n-1}(x), s(x)\big),$$

满足恒等式 $X(\boldsymbol{\sigma}(x), S(x)) = x$（$\forall x \in W$）以及 $\Psi(x_0(\sigma)) = (\sigma, 0)$（$\forall \sigma \in U_0$）。

**第二步（验证存在性）**。在开集 $W$ 上定义函数

$$u(x) := Z\big(\boldsymbol{\sigma}(x), S(x)\big) \qquad (x \in W).$$

因为 $Z \in C^k(Q_0)$ 且 $\Psi \in C^k(W; Q_0)$，复合函数满足 $u \in C^k(W)$。首先检验初值条件：对任意 $x_0(\sigma) \in \Gamma_0 \cap W$（若记 $\Gamma_0$ 为局部嵌入子流形，缩小 $W$ 可使 $\Gamma_0 \cap W = x_0(U_0)$），有

$$u\big(x_0(\sigma)\big) = Z\big(\Psi(x_0(\sigma))\big) = Z(\sigma, 0) = \varphi(\sigma).$$

其次检验偏微分方程：对任意 $x \in W$，令 $(\sigma, s) = \Psi(x) \in Q_0$，则对参数 $s$ 附近的值 $\tau$ 有恒等式 $u(X(\sigma, \tau)) = Z(\sigma, \tau)$。两端在 $\tau = s$ 处对 $\tau$ 求导，左端应用链式法则、右端代入特征方程 `(2.24)`：

$$\frac{\partial Z}{\partial \tau}(\sigma, s) = \frac{d}{d\tau}\Big|_{\tau=s} u\big(X(\sigma, \tau)\big) = \nabla u\big(X(\sigma, s)\big) \cdot \frac{\partial X}{\partial \tau}(\sigma, s) = \nabla u(x) \cdot \mathbf{a}\big(x, Z(\sigma, s)\big) = \mathbf{a}\big(x, u(x)\big) \cdot \nabla u(x).$$

另一方面，由 `(2.24)` 第二式知左端恰好等于 $c(X(\sigma, s), Z(\sigma, s)) = c(x, u(x))$！两式相等，即证 $\mathbf{a}(x, u(x)) \cdot \nabla u(x) = c(x, u(x))$ 在 $W$ 内处处成立。

**第三步（证明唯一性）**。设 $\tilde{u} \in C^1(W)$ 是同一 Cauchy 问题 `(2.28)` 在 $W$ 内的任意另一个经典解。任取一点 $x \in W$，记其对应的特征坐标为 $(\sigma, s) = \Psi(x) \in Q_0$。因为 $Q_0 = U_0 \times (-\delta, \delta)$ 对时间纤维星形连通，整条底投影线段 $\{X(\sigma, \tau) : \tau \text{ 介于 } 0 \text{ 与 } s \text{ 之间}\}$ 完全包含在 $W$ 内部。考察定义在该闭区间上的光滑空间曲线 $(\tilde{X}(\tau), \tilde{Z}(\tau))$，它是如下自治常微分方程初值问题的唯一解：

$$\frac{d\tilde{X}}{d\tau} = \mathbf{a}(\tilde{X}, \tilde{Z}), \qquad \frac{d\tilde{Z}}{d\tau} = c(\tilde{X}, \tilde{Z}), \qquad \big(\tilde{X}(0), \tilde{Z}(0)\big) = \big(x_0(\sigma), \varphi(\sigma)\big). \tag{2.29}$$

一方面，$(X(\sigma, \tau), Z(\sigma, \tau))$ 显然满足 `(2.29)`。另一方面，先取底空间常微分方程 $\frac{d\hat{x}}{d\tau} = \mathbf{a}\big(\hat{x}(\tau), \tilde{u}(\hat{x}(\tau))\big)$、$\hat{x}(0) = x_0(\sigma)$（右端是 $\hat{x}$ 的 $C^1$ 函数！），令 $\hat{z}(\tau) := \tilde{u}(\hat{x}(\tau))$，利用 $\tilde{u}$ 满足偏微分方程 `(2.28)` 求导得：

$$\frac{d\hat{z}}{d\tau} = \nabla \tilde{u}(\hat{x}(\tau)) \cdot \frac{d\hat{x}}{d\tau} = \mathbf{a}\big(\hat{x}(\tau), \tilde{u}(\hat{x}(\tau))\big) \cdot \nabla \tilde{u}(\hat{x}(\tau)) = c\big(\hat{x}(\tau), \tilde{u}(\hat{x}(\tau))\big) = c\big(\hat{x}(\tau), \hat{z}(\tau)\big),$$

且初值 $\hat{z}(0) = \tilde{u}(x_0(\sigma)) = \varphi(\sigma)$。这意味着曲线 $(\hat{x}(\tau), \hat{z}(\tau))$ 同样是 $C^k$ 自治常微分方程组 `(2.29)` 的解！由 Picard–Lindelöf 唯一性定理，在共同存在区间上必有 $(\hat{x}(\tau), \tilde{u}(\hat{x}(\tau))) \equiv (X(\sigma, \tau), Z(\sigma, \tau))$。取 $\tau = s$，即得 $\tilde{u}(x) = \tilde{u}(X(\sigma, s)) = Z(\sigma, s) = u(x)$。唯一性得证！$\blacksquare$

---

### 2.2.3 当横截性破缺时：无解矛盾与无穷多解分岔的几何解剖

数学中最深刻的洞察往往诞生于“定理假设失效的那一瞬间”。如果横截性条件 `(2.26)` 被破坏——即初始超曲面 $\Gamma_0$ 恰好与特征底投影相切（称为**特征初值曲面 Characteristic Initial Hypersurface**），究竟会发生什么灾难？

让我们在二维平面 $(x, y) \in \mathbb{R}^2$ 上用最透明的模型方程 $\partial_x u = 1$（特征向量场为恒定向量 $\mathbf{V} = (1, 0, 1)$，空间特征曲线全都是平行于 $(x, z)$ 平面的 $45^\circ$ 爬升直线：$x = x_0 + s,\ y = y_0,\ z = z_0 + s$，特征底投影为水平直线族 $y = \text{const}$）做一次X光解剖，观察三种典型的横截性破缺形态：

1. **相容性冲突导致彻底无解（No Solution）**：
   设初始曲线选在水平特征底投影轴 $\Gamma_0 = \{(x, 0) : x \in \mathbb{R}\}$ 上（其切向量 $(1, 0)$ 与特征底投影 $(a, b) = (1, 0)$ 完全共线，行列式 $\Delta_{\mathrm{trans}} \equiv 0$！），并给定初值 $u(x, 0) = \varphi(x) = x^2$。抬升到三维空间 $\mathbb{R}^3$，初始曲线为抛物线 $\Gamma = \{(\sigma, 0, \sigma^2)\}$，其切向量 $(1, 0, 2\sigma)$ 在除 $\sigma = 1/2$ 外的每一点都与特征向量 $\mathbf{V} = (1, 0, 1)$ 不平行！偏微分方程要求沿直线 $y = 0$ 必须有 $\partial_x u(x, 0) = 1$，而初值却强行规定 $\partial_x u(x, 0) = 2x$——两者迎头相撞，在 $\Gamma_0$ 的任何开邻域内**不存在任何 $C^1$ 解**。

2. **特征曲线重合导致无穷多解分岔（Infinitely Many Solutions / Characteristic Seam）**：
   仍在同一条特征底投影轴 $\Gamma_0 = \{(x, 0) : x \in \mathbb{R}\}$ 上，若将初值改为精准匹配的线性增长 $u(x, 0) = \varphi(x) = x$，则三维初始曲线 $\Gamma = \{(\sigma, 0, \sigma)\}$ **本身就是 $\mathbf{V} = (1, 0, 1)$ 的一整条空间特征曲线**！此时沿着 $\Gamma$ 出发流出的特征线只是在 $\Gamma$ 自身上原地滑行，完全无法向 $y \neq 0$ 的两侧铺开。结果如何？对**任意**满足 $g(0) = 0$ 的光滑函数 $g \in C^\infty(\mathbb{R})$（有无穷多个函数自由度！），函数族
   $$u_g(x, y) = x + g(y)$$
   都处处满足 $\partial_x u_g = 1$ 且在 $y=0$ 处满足 $u_g(x, 0) = x$！从几何上看，无穷多张截然不同的光滑解曲面像书页绕着书脊旋转一样，沿着公共的**特征缝（Characteristic Seam）** $\Gamma$ 横截分岔或相切粘接——这再次印证了：**特征线是信息流动与不同光滑区域拼接的天然“拉链”**。

3. **单点相切擦掠导致的平方根折叠奇点（Characteristic Grazing Fold）**：
   如果横截性并非整条曲线恒破缺，而是仅仅在**孤立一点**相切呢？考察方程 $y \partial_x u + \partial_y u = 0$（特征底投影为水平抛物线族 $x - \frac{1}{2}y^2 = C$，在顶点 $y = 0$ 处切线竖直平行于 $y$ 轴），在纵轴 $\Gamma_0 = \{(0, y) : y \in \mathbb{R}\}$ 上赋光滑初值 $u(0, y) = y$。计算式 `(2.27)` 的横截行列式：$x_0'(y)b - y_0'(y)a = 0 \cdot 1 - 1 \cdot y = -y$，仅在原点 $(0, 0)$ 一点处退化为零！从点 $(0, \sigma, \sigma)$ 发出的特征曲线为 $x = \sigma s + \frac{1}{2}s^2,\ y = \sigma + s,\ z = \sigma$。消去 $s = y - \sigma$ 得 $x = \frac{1}{2}(y^2 - \sigma^2)$，即 $\sigma^2 = y^2 - 2x$！
   惊人的一幕发生了：
   - 在抛物线右侧半域 $\{2x > y^2\}$ 内，$\sigma^2 < 0$ 无实特征线抵达（**阴影真空区：无解**）；
   - 在抛物线左侧半域 $\{2x < y^2\}$ 内，同时跑出上下两支光滑解 $u_\pm(x, y) = \pm \sqrt{y^2 - 2x}$（$y > 0$ 时接 $+ \sqrt{y^2 - 2x}$，$y < 0$ 时接 $-\sqrt{y^2 - 2x}$），而在包络折痕 $2x = y^2$ 上梯度 $|\nabla u| \to \infty$ 发散，三维光滑马鞍柱面在此处垂直向下折叠，根本无法在原点 $(0, 0)$ 的任何开邻域内拼成一个单值连续可微解！

![图 2.4：横截性条件破缺时的几何退化——无解冲突与特征缝无穷多解分岔](./img/fig_2_4.png)

*图 2.4 横截性条件 $\mathbf{a}\cdot\boldsymbol{\nu}_0 \neq 0$ 破缺时的三类典型几何退化。**(a)** 初值曲线落在特征底投影上方但空间斜率与 $\mathbf{V}$ 不相容，特征线困在同一竖直面内互相冲突导致无解；**(b)** 初值曲线自身恰为一根完整空间特征曲线，无穷多张光滑解曲面以 $\Gamma$ 为公共书脊分岔张开；**(c)** 特征底投影在原点单点相切擦掠初值轴，诱发阴影无解区（$2x > y^2$）与平方根双值曲面垂直折叠（$2x < y^2$）。*

---

## 2.3 速度依赖振幅的非线性效应：无粘 Burgers 方程与交通流 LWR 模型

### 2.3.1 从紧盯前车的司机心理到宏观车流守恒律：LWR 模型与 Burgers 方程

在领略了三维图像空间特征编织的普适框架后，让我们走进日常生活中最触手可及的非线性波动实验室——**单向无匝道高速公路上的宏观车流演化**。1955 年至 1956 年，流体力学大师 M. J. Lighthill、G. B. Whitham 与 P. I. Richards 独立提出了一套震撼交通工程界的连续介质理论（简称 **LWR 交通流模型**）：只要把成百上千辆汽车看作一维可压缩“交通流体”，公路上一切匪夷所思的堵车波与绿灯疏散律便能被一条一阶拟线性偏微分方程精确预言！

设沿一维公路坐标 $x \in \mathbb{R}$、时刻 $t \ge 0$ 的**宏观车辆密度**为 $\rho(x, t)$（量纲：辆/千米），**宏观平均车速**为 $v(x, t) \ge 0$（量纲：千米/小时）。在没有进出匝道源汇的路段上，汽车既不会凭空蒸发也不会无中生有，单位时间内驶过截面 $x$ 的**车流通量（Traffic Flux）** $Q(x, t) = \rho(x, t) v(x, t)$（量纲：辆/小时）严格服从第 1 章 §1.1 的一维局部守恒律：

$$\partial_t \rho + \partial_x Q = 0. \tag{2.30}$$

方程 `(2.30)` 含两个未知场 $(\rho, v)$，尚需一条刻画人类驾驶员群体行为的**物理本构关系**使其封闭。想想你自己在高速上开车的直觉反应：当深夜空旷无车（$\rho \to 0$）时，你会踩油门以道路最高自由限速 $v_{\max} > 0$ 畅快巡航；当前方车辆越来越密集时，为防追尾你不得不减速保持安全车距；一旦密度达到首尾保险杠相接的**完全拥堵饱和密度（Jam Density）** $\rho_{\max} > 0$（约每车道 $140\text{–}160$ 辆/千米），所有车辆彻底瘫痪停摆（$v = 0$）。1935 年交通学家 B. D. Greenshields 基于实测数据提出了最经典的线性速度—密度本构律：

$$v = V(\rho) := v_{\max}\left( 1 - \frac{\rho}{\rho_{\max}} \right) \qquad (0 \le \rho \le \rho_{\max}). \tag{2.31}$$

于是，车流通量 $Q(\rho)$ 成为密度的开口向下抛物线（交通工程称为**基本图 Fundamental Diagram**）：

$$Q(\rho) = \rho V(\rho) = v_{\max}\, \rho \left( 1 - \frac{\rho}{\rho_{\max}} \right). \tag{2.32}$$

观察这条抛物线：空路（$\rho = 0$）无车可过故 $Q = 0$；堵死（$\rho = \rho_{\max}$）车动不了故同样 $Q = 0$；唯有在半满临界密度 $\rho_c = \frac{1}{2}\rho_{\max}$ 处，公路才达到最大通行容量 $Q_{\max} = \frac{1}{4}\rho_{\max} v_{\max}$！

现在将通量本构 `(2.32)` 代入守恒律 `(2.30)`，对光滑车流剖面应用链式法则 $\partial_x Q(\rho) = Q'(\rho)\partial_x \rho$，立刻生长出一阶拟线性 **LWR 运动学交通波方程**：

$$\partial_t \rho + c(\rho)\, \partial_x \rho = 0, \qquad \text{其中 } c(\rho) := Q'(\rho) = v_{\max}\left( 1 - \frac{2\rho}{\rho_{\max}} \right)! \tag{2.33}$$

> **【物理洞察：单车行驶速度 $V(\rho)$ vs 交通波传播速度 $c(\rho)$ 的惊天分野】**
> 初学者面对式 `(2.33)` 最容易掉进的思维陷阱，就是把特征波速 $c(\rho)$ 误认为汽车本身的速度 $V(\rho)$！请看两者的精确关系：$c(\rho) = V(\rho) + \rho V'(\rho) = V(\rho) - \frac{v_{\max}}{\rho_{\max}}\rho \le V(\rho)$。
> 在单向高速公路上，每一辆汽车永远只往前开（$V(\rho) \ge 0$，绝无司机挂倒挡飙车！）；但密度扰动信号的传播速度 $c(\rho)$ 等于通量抛物线 $Q(\rho)$ 的**切线斜率**：
> - 在**畅通自由流区**（$0 \le \rho < \frac{1}{2}\rho_{\max}$），$c(\rho) > 0$，微小车流波动顺着车流向前传播，但比单车慢；
> - 在**拥堵过饱和区**（$\frac{1}{2}\rho_{\max} < \rho \le \rho_{\max}$），斜率翻负 **$c(\rho) < 0$**！这意味着前车轻点一下刹车引发的高密度扰动，会通过“后车见红灯跟着踩刹车”的链式反应，以最高达 $-v_{\max}$ 的速度**逆着车流向上游滚滚倒退**——这正是高速公路“幽灵堵车波”向后蔓延的数学真相！

更妙的是，如果我们直接以局部运动学波速本身作为新的未知标量场，作线性仿射变换

$$u(x, t) := c\big(\rho(x, t)\big) = v_{\max}\left( 1 - \frac{2\rho(x, t)}{\rho_{\max}} \right) \in [-v_{\max}, v_{\max}], \tag{2.34}$$

对式 `(2.33)` 两端同乘常数 $-\frac{2v_{\max}}{\rho_{\max}}$，所有道路参数瞬间洗尽铅华，凝聚为整个非线性偏微分方程界最著名、最凝练的典范模型——**无粘 Burgers 方程（Inviscid Burgers Equation，或称 Hopf 方程）**：

$$\partial_t u + u\, \partial_x u = 0 \qquad \Longleftrightarrow \qquad \partial_t u + \partial_x \left( \frac{1}{2} u^2 \right) = 0. \tag{2.35}$$

这短短三个字母组成的方程，既是流体力学动量对流项 $(\mathbf{u}\cdot\nabla)\mathbf{u}$ 剥离压力与粘性后的一维骨架（由 J. M. Burgers 于 1948 年作为湍流简化模型深入研究，更早可追溯至泊松 1808 年与黎曼 1860 年的有限振幅声波理论），也是检验一切非线性波动与激波算法的“氢原子模型”。

---

### 2.3.2 直线特征族的隐式解构造：为什么直线也能编出非线性风暴？

让我们用 `§2.2` 的特征编织机器剖析一般一维纯标量拟线性守恒方程 $\partial_t u + c(u)\partial_x u = 0$（对无粘 Burgers 方程 `(2.35)` 取 $c(u) = u$ 即可），赋初值 $u(x, 0) = u_0(x)$。

在三维图像空间 $\mathbb{R}^3(x, t, u)$ 中，以时间 $t$ 直接充当特征曲线的参数（因为 $t$ 的导数系数恒为 $1$），特征向量场为 $\mathbf{V}(x, t, u) = \big(c(u), 1, 0\big)$。注意它的第三个分量 $0$！特征常微分方程组 `(2.24)` 简化到了极致：

$$\frac{dx}{dt} = c(u), \qquad \frac{du}{dt} = 0, \qquad \big(x(0), u(0)\big) = \big(x_0, u_0(x_0)\big). \tag{2.36}$$

这里藏着一个初看不可思议的几何奇迹：
- 由第二式 $\frac{du}{dt} = 0$ 可知，沿着每一根空间特征曲线，高度 $u(t) \equiv u_0(x_0)$ **严格保持常数**；
- 既然高度 $u$ 不变，代入第一式便知水平速度 $\frac{dx}{dt} = c\big(u_0(x_0)\big)$ **沿着同一根特征线也是彻头彻尾的常数**！

积分立得：无粘 Burgers 方程（及任何 $\partial_t u + c(u)\partial_x u = 0$）在底时空平面 $(x, t)$ 上的**每一条特征底投影全都是笔直的欧氏直线**：

$$x = X(x_0, t) := x_0 + t\, c\big(u_0(x_0)\big), \qquad u\big(X(x_0, t), t\big) = u_0(x_0). \tag{2.37}$$

对无粘 Burgers 方程 $c(u) = u$，只须将 $x_0 = x - t u(x, t)$ 代回第二式，光滑解便满足优美对称的**隐式函数方程**：

$$u(x, t) = u_0\big( x - t\, u(x, t) \big). \tag{2.38}$$

既然特征线全都是直线，它跟 `§2.1.1` 的线性平流方程 $u_t + b u_x = 0$ 到底有什么本质区别？区别就在斜率！在线性方程中，所有直线的倒斜率 $dx/dt \equiv b$ 完全一致，组成互不相交的平行铁轨；而在无粘 Burgers 方程中，**每根特征直线的倾斜度 $dx/dt = u_0(x_0)$ 直接听命于它起点处背负的初始振幅 $u_0(x_0)$**——振幅 $u$ 越大的波峰倾倒得越平缓（向右跑得越快），振幅越小的波谷越陡立（跑得越慢甚至向左倒退）！正是这种“高矮快慢不一”的直线编织，在交通路口导演了冰火两重天的物理戏剧。

---

### 2.3.3 红绿灯口的两极命运：绿灯稀疏扇张开 vs 急刹压缩波追尾

让我们把摄像机架设在高速公路坐标原点 $x = 0$ 的信号灯路口，对比两种截然相反的日常交通现场。

#### 现场 A：红灯变绿灯瞬间——特征扇形张开与平滑稀疏波（Rarefaction Wave）

设 $t < 0$ 时原点 $x = 0$ 处亮着红灯：灯后半轴 $x < 0$ 排满了首尾相接的静止长龙，车流密度达到极值 $\rho_- = \rho_{\max}$（对应 Burgers 波速 $u_- = c(\rho_{\max}) = -v_{\max} < 0$）；灯前半轴 $x > 0$ 空无一车，密度 $\rho_+ = 0$（对应 Burgers 波速 $u_+ = c(0) = +v_{\max} > 0$）。在 $t = 0$ 时刻，**红灯骤然变绿**！

先看平滑过渡近似：若初始过渡带在 $[-\delta, \delta]$ 内将 $u_0(x)$ 从 $-v_{\max}$ 光滑单调递增连接至 $+v_{\max}$（$u_0'(x) \ge 0$），会发生什么？
- 在左侧排队区 $x_0 < -\delta$，特征直线全部以斜率 $dx/dt = -v_{\max}$ 向左上方倾斜：$x = x_0 - v_{\max} t$；
- 在右侧空路区 $x_0 > \delta$，特征直线全部以斜率 $dx/dt = +v_{\max}$ 向右上方倾斜：$x = x_0 + v_{\max} t$；
- 在中间过渡带 $[-\delta, \delta]$ 内，随着 $x_0$ 右移，$u_0(x_0)$ 从 $-v_{\max}$ 连续增大到 $+v_{\max}$，特征直线像一把徐徐打开的中国折扇一样**向外发散张开**，彼此永远不会相交！

现在令过渡宽度收缩至理想阶跃极限 $\delta \downarrow 0$。从原点 $(0, 0)$ 两侧发出的左右特征线在楔形时空区域 $\mathcal{W} := \{(x, t) : t > 0,\ -v_{\max} t < x < v_{\max} t\}$ 之间拉开了一片空白扇区；而折扇极限恰好由从原点 $(0, 0)$ 辐射出的连续直线束 $x / t = \xi \in [-v_{\max}, v_{\max}]$ 完美填满！沿着每根射线 $x = \xi t$，波速恒为 $u(x, t) = \xi = x/t$。利用变换 `(2.34)` 反解回物理车流密度 $\rho = \frac{\rho_{\max}}{2}(1 - u / v_{\max})$，我们得到了交通流经典的**中心稀疏波扇（Centered Rarefaction Fan）**解析公式：

$$\rho(x, t) = \begin{cases}
\rho_{\max}, & x \le -v_{\max} t \quad (\text{尚未感知绿灯的静止车队}), \\[6pt]
\dfrac{\rho_{\max}}{2}\left( 1 - \dfrac{x}{v_{\max} t} \right), & -v_{\max} t < x < v_{\max} t \quad (\text{扇形平滑加速疏散区}), \\[8pt]
0, & x \ge v_{\max} t \quad (\text{头车尚未抵达的前方空路}).
\end{cases} \tag{2.39}$$

让我们算一笔每个老司机都深有体会的明白账：**如果你排在红灯后面距离停止线 $L > 0$ 米的位置（初始单车坐标 $X_{\mathrm{car}}(0) = -L < 0$），绿灯亮起后你要苦等多久才能松开刹车起步？**
请看式 `(2.39)` 第一行与第二行的分界特征线 $x = -v_{\max} t$！这道“起步解锁波”以速度 $-v_{\max}$ 从停止线向车队尾部传播，传到你所在位置 $-L$ 所需的精确等待时间为：

$$t_{\mathrm{wait}} = \frac{L}{v_{\max}}! \tag{2.40}$$

举例而言，若道路自由限速 $v_{\max} = 72\ \mathrm{km/h} = 20\ \mathrm{m/s}$，你排在第 $25$ 辆车（距路口 $L = 150\ \mathrm{m}$），哪怕前车司机全部零延迟反应，绿灯亮起整整 **$7.5$ 秒**之内你面前的车流密度依然死死锁在 $\rho_{\max}$，你纹丝不动！直到 $t = t_{\mathrm{wait}}$ 时刻起步波扫过你的车头，你的单车运动轨迹 $X_{\mathrm{car}}(t)$ 开始满足拉格朗日质点速度方程：

$$\frac{d X_{\mathrm{car}}}{dt} = V\Big( \rho\big(X_{\mathrm{car}}(t), t\big) \Big) = \frac{v_{\max}}{2}\left( 1 + \frac{X_{\mathrm{car}}(t)}{v_{\max} t} \right), \qquad X_{\mathrm{car}}(t_{\mathrm{wait}}) = -L.$$

注意这是一个一阶线性欧拉型常微分方程：两端乘积分因子 $t^{-1/2}$ 化为 $\frac{d}{dt}\big(t^{-1/2} X_{\mathrm{car}}(t)\big) = \frac{1}{2} v_{\max} t^{-1/2}$，结合初值 $X_{\mathrm{car}}(L/v_{\max}) = -L$ 一行积分即得**绿灯排队车辆的精确加速轨迹**：

$$X_{\mathrm{car}}(t) = v_{\max} t - 2\sqrt{L v_{\max} t} \qquad (t \ge L / v_{\max}), \tag{2.41}$$

它何时真正驶过信号灯停止线 $X_{\mathrm{car}}(t_{\mathrm{cross}}) = 0$？令右端为零，竟算出了 $t_{\mathrm{cross}} = \frac{4L}{v_{\max}} = 4\, t_{\mathrm{wait}}$（在刚才的例子中需要整整 $30$ 秒，刚好在黄灯变红灯前惊险压线通过）！单凭一条一阶拟线性 PDE，日常通勤的时间密码分秒不差地跃然纸上。

#### 现场 B：高速巡航遭遇前方急刹慢车——特征汇聚追尾与压缩陡峭化

现在把场景倒转过来：上游路段 $x < 0$ 车辆稀少（低密度 $\rho_-$），大家以较高波速 $u_- = c(\rho_-)$ 飞驰而来；下游路段 $x > 0$ 因观景或爬坡积压了高密度慢速车群 $\rho_+ > \rho_-$（对应较低甚至为负的特征波速 $u_+ = c(\rho_+) < u_-$）。

此时在时空平面 $(x, t)$ 上画出特征直线簇 `(2.37)`：左侧特征线斜率平缓向右疾驰（$dx/dt = u_-$ 大），右侧特征线陡峭迟缓甚至向左倒退（$dx/dt = u_+$ 小）。**后方快特征线气势汹汹地追赶前方慢特征线**！随着时间推进，原本宽缓的密度爬升坡面被两侧夹击挤压得越来越窄、越来越陡，最终两条携带不同密度值 $\rho_- \neq \rho_+$ 的特征直线在有限时刻硬生生撞在同一个时空坐标 $(x, t)$ 上——追尾压缩风暴（激波前兆）不可避免地爆发了！

![图 2.5：高速公路红绿灯启停的物理奇观——绿灯稀疏波扇与急刹压缩追尾对比](./img/fig_2_5.png)

*图 2.5：LWR 宏观交通流模型的基本图与红绿灯口两极非线性波动力学。**(a)** Greenshields 通量抛物线 $Q(\rho)$：当 $\rho > \frac{1}{2}\rho_{\max}$ 时，单车行驶速度 $V(\rho)$（割线斜率）仍恒正，而密度信号特征波速 $c(\rho) = Q'(\rho)$（切线斜率）翻转为负；**(b)** 红灯变绿灯瞬间，特征线呈折扇形发散生成平滑中心稀疏波，排在距路口 $L$ 处的车辆必先静止等待 $t_{\mathrm{wait}} = L/v_{\max}$ 方能起步加速；**(c)** 高速车流遭遇前方高密度慢车时，正负斜率特征线迎头汇聚相交，驱动压缩波前有限时间陡立破裂。*

#### 计算实验室 2.1：环形公路红绿灯与“幽灵堵车波”反向传播数值模拟

在真实计算实验中（对应本章计算主题 `sec02_03_traffic_light_simulation.py`），如果我们在长度为 $L_{\mathrm{ring}}$ 的周期环形公路上追踪已形成陡峭梯度的压缩堵车波，绝不能使用天真的非守恒差分近似 $\partial_t \rho + c(\rho)\partial_x \rho \approx 0$，而必须离散原始积分守恒律 `(2.30)`：将环路划分为 $M$ 个宽度为 $\Delta x = L_{\mathrm{ring}} / M$ 的控制体网格单元，用界面数值通量 $F_{j+1/2}^k$ 平衡单元平均值演化

$$\rho_j^{k+1} = \rho_j^k - \frac{\Delta t}{\Delta x}\Big( F_{j+1/2}^k - F_{j-1/2}^k \Big). \tag{2.42}$$

对于开口向下（严格凹）的 LWR 通量抛物线 $Q(\rho)$，物理信息在畅通区（$\rho < \rho_c$）向右传、在拥堵区（$\rho > \rho_c$）向左传，精确捕捉特征因果方向的 **Godunov 迎风数值通量**（第 14 章 §14.4 与第 30 章 §30.1 将深入剖析其 Riemann 解几何根基）具有极其优雅的极值闭式：

$$F^{\mathrm{God}}(\rho_L, \rho_R) = \begin{cases}
\min_{\rho \in [\rho_L, \rho_R]} Q(\rho) = \min\big(Q(\rho_L),\, Q(\rho_R)\big), & \text{若 } \rho_L \le \rho_R \text{（压缩迎风）}, \\[6pt]
\max_{\rho \in [\rho_R, \rho_L]} Q(\rho) = \begin{cases} Q(\rho_c), & \rho_R < \rho_c < \rho_L, \\ \max\big(Q(\rho_L),\, Q(\rho_R)\big), & \text{其他}, \end{cases} & \text{若 } \rho_L > \rho_R \text{（稀疏跨峰）}.
\end{cases} \tag{2.43}$$

在此欧拉密度场上同步放置 $N_{\mathrm{cars}}$ 辆拉格朗日测试车，通过周期线性插值读取当前位置密度并积分 $\dot{X}_m(t) = V\big(\rho(X_m(t), t)\big)$，即可同屏见证“单车滚滚向前，堵车波滚滚向后”的震撼视觉对比：

```python
import numpy as np

def simulate_lwr_ring_traffic(L_ring=1000.0, M=400, T_end=120.0, v_max=20.0, rho_max=0.15):
    """环形公路 LWR 交通流 Godunov 守恒有限体积求解与拉格朗日单车轨迹同步追踪"""
    dx = L_ring / M
    x = (np.arange(M) + 0.5) * dx
    rho_c = 0.5 * rho_max
    flux = lambda r: v_max * r * (1.0 - r / rho_max)

    # 初值：高密度背景叠加一处局部扰动鼓包（诱发向后倒退的幽灵堵车波）
    rho = 0.62 * rho_max + 0.28 * rho_max * np.exp(-((x - 0.55 * L_ring) / 65.0) ** 2)
    dt = 0.45 * dx / v_max  # 严格遵守 CFL 因果条件: v_max * dt / dx <= 1
    steps = int(np.ceil(T_end / dt))

    # 均匀撒放 24 辆追踪测试车，记录时空轨迹
    car_x = np.linspace(0.0, L_ring, 24, endpoint=False)
    rho_hist, car_hist = [rho.copy()], [car_x.copy()]

    for _ in range(steps):
        rho_L = rho
        rho_R = np.roll(rho, -1)  # 周期边界右邻单元 i+1
        f_L, f_R = flux(rho_L), flux(rho_R)

        # 凹通量抛物线 Q(rho) 的精确 Godunov 界面通量公式 (2.43)
        f_comp = np.minimum(f_L, f_R)
        f_rare = np.where((rho_R < rho_c) & (rho_c < rho_L), flux(rho_c), np.maximum(f_L, f_R))
        F_half = np.where(rho_L <= rho_R, f_comp, f_rare)

        # 守恒通量差分更新单元密度 (2.42)
        rho = rho - (dt / dx) * (F_half - np.roll(F_half, 1))

        # 周期线性插值局部车速 V(rho)，推进单车拉格朗日位置
        x_ext = np.concatenate(([x[-1] - L_ring], x, [x[0] + L_ring]))
        rho_ext = np.concatenate(([rho[-1]], rho, [rho[0]]))
        v_cars = v_max * (1.0 - np.interp(car_x, x_ext, rho_ext) / rho_max)
        car_x = (car_x + dt * v_cars) % L_ring

        rho_hist.append(rho.copy())
        car_hist.append(car_x.copy())

    return x, np.linspace(0.0, steps * dt, steps + 1), np.array(rho_hist), np.array(car_hist)
```

![图 2.6：环形公路“幽灵堵车波”反向传播的特征线簇与单车轨迹数值模拟](./img/fig_2_6.png)

*图 2.6：环形公路上“幽灵堵车波”自发陡化与反向传播的 Godunov 守恒有限体积数值模拟。**(a)** 时空密度热力图叠加 24 辆测试车的真实行驶轨迹（白线）：每一辆车始终正向行驶（$dX_m/dt > 0$），在穿越高密度暗红带时减速缓行、驶出后重新加速，而高密度拥堵波本身则以负速度向上游持续倒退；**(b)** 三个时刻的空间密度剖面，展示光滑高斯密度扰动如何演化为“后缘陡峭激波 + 前缘平缓稀疏波”的非对称锯齿波形。*

---

## 2.4 特征投影折叠、梯度灾变与精确破裂时间公式

### 2.4.1 沿特征追踪斜率演化：Riccati 爆破方程与精确破裂时刻 $T_*$

在 `§2.3.3` 中我们定性地看到，当快波在后、慢波在前时，特征线互相追赶并挤压波形。作为严谨的数学家与物理学家，我们绝不满足于定性描述——我们要精确拷问：**对于任意给定的光滑初值 $u_0 \in C^1(\mathbb{R})$，无粘 Burgers 方程 $\partial_t u + u\partial_x u = 0$ 的经典光滑解究竟能存活多久？它会在哪一个分秒不差的精确时刻、哪一个空间位置发生怎样的奇点爆破？**

让我们从**欧拉微分追踪（Riccati 方程法）**与**拉格朗日流映射雅可比退化法**两个互补视角双管齐下，彻底算穿这一非线性核心机制。

假设 $u \in C^2(\mathbb{R} \times [0, T))$ 是无粘 Burgers 方程 $\partial_t u + u\partial_x u = 0$ 的光滑解。为了监测波形的陡峭程度，我们对整个偏微分方程关于空间变量 $x$ 求一次偏导数：

$$\partial_t (\partial_x u) + u\, \partial_x (\partial_x u) + (\partial_x u)^2 = 0. \tag{2.44}$$

现在跳上从初始点 $x_0 \in \mathbb{R}$ 出发的特征直线 $x(t) = x_0 + t u_0(x_0)$，定义沿着这条特征线随体观测到的**局部波面斜率**

$$q(t) := \partial_x u\big(x(t), t\big), \qquad q(0) = u_0'(x_0).$$

注意到式 `(2.44)` 左端前两项之和 $\partial_t(\partial_x u) + u\partial_x(\partial_x u)$ 恰恰是斜率场 $\partial_x u$ 沿着特征速度 $\dot{x} = u$ 的随体全导数 $\frac{dq}{dt}$！于是，复杂的偏微分方程瞬间坍缩为一条中学生也能口算积分的自治非线性 **Riccati 常微分方程**：

$$\frac{dq}{dt} = -q^2, \qquad q(0) = u_0'(x_0)! \tag{2.45}$$

分离变量 $-\frac{dq}{q^2} = dt$ 并积分（当 $q(0) = 0$ 时显然恒有 $q(t) \equiv 0$），立得沿每根特征线的**精确斜率演化公式**：

$$q(t) = \partial_x u\big(x_0 + t u_0(x_0), t\big) = \frac{u_0'(x_0)}{1 + t\, u_0'(x_0)}. \tag{2.46}$$

> **【几何透视：斜率爆破与拉格朗日雅可比挤压是同一枚硬币的两面！】**
> 甚至不需要假设 $u \in C^2$ 去求二阶导数 `(2.44)`，只要 $u_0 \in C^1(\mathbb{R})$，直接对特征底坐标映射 $X(x_0, t) = x_0 + t u_0(x_0)$ 关于初始标签 $x_0$ 求偏导，就得到一维流映射的**拉格朗日空间雅可比因子**：
> $$\frac{\partial X}{\partial x_0}(x_0, t) = 1 + t\, u_0'(x_0). \tag{2.47}$$
> 对恒等式 $u\big(X(x_0, t), t\big) = u_0(x_0)$ 两端关于 $x_0$ 应用链式法则 $\partial_x u(X, t)\cdot \partial_{x_0} X = u_0'(x_0)$，一除便原封不动地复现了式 `(2.46)`！这个分母 $1 + t u_0'(x_0)$ 的几何身份实在太清晰了：它度量了初始相距无穷小距离 $\delta x_0$ 的两根相邻特征线在时刻 $t$ 的水平间距之比 $\delta X(t) / \delta x_0 = 1 + t u_0'(x_0)$。当分母归零时，相邻特征线挤压碰撞为间距零，承载有限高度差 $\delta u_0 = u_0'(x_0)\delta x_0 \neq 0$ 的坡面被挤成了零水平宽度，斜率 $\delta u / \delta X$ 必然垂直竖立冲向 $-\infty$！

对于更一般的一维拟线性方程 $\partial_t u + c(u)\partial_x u = 0$（其中 $c \in C^1(\mathbb{R})$），完全相同的链式法则对 $X(x_0, t) = x_0 + t c(u_0(x_0))$ 给出 $\partial_{x_0} X = 1 + t\, c'(u_0(x_0))u_0'(x_0)$，或者记有效加权斜率 $w(t) := c'(u_0(x_0))\partial_x u(x(t), t)$ 同样满足 $\dot{w} = -w^2$。让我们把这一完整发现总结为严格定理。

**定理 2.3（无粘 Burgers 方程全局光滑判据与有限时间梯度灾变精确公式）**
设初值 $u_0 \in C^1(\mathbb{R})$ 且其导数 $u_0'$ 下方有界（例如 $u_0 \in C_b^1(\mathbb{R})$ 或具紧支集）。考察无粘 Burgers 方程 Cauchy 问题

$$\partial_t u + u\, \partial_x u = 0 \quad (x \in \mathbb{R},\ t > 0), \qquad u(x, 0) = u_0(x). \tag{2.48}$$

则以下二分律严格成立：
1. **单调非减初值的全局光滑解与膨胀衰减律**：问题 `(2.48)` 在全半空间 $\mathbb{R} \times [0, \infty)$ 上存在全局经典解 $u \in C^1(\mathbb{R} \times [0, \infty))$，**当且仅当**初值在 $\mathbb{R}$ 上处处单调非减（即 $\forall x_0 \in \mathbb{R},\ u_0'(x_0) \ge 0$）。此时对一切 $t > 0$，斜率恒保持非负且享受不依赖初值陡度的普适时间反比膨胀上界：
   $$0 \le \partial_x u(x, t) \le \frac{1}{t} \qquad (\forall x \in \mathbb{R},\ t > 0). \tag{2.49}$$
2. **含下坡段初值的有限时间梯度灾变（Gradient Catastrophe）**：只要初值存在哪怕一处严格下坡斜率（即 $m_* := \inf_{x_0 \in \mathbb{R}} u_0'(x_0) < 0$），定义精确**破裂时刻（Breaking Time）**为：
   $$T_* := \frac{-1}{\inf_{x_0 \in \mathbb{R}} u_0'(x_0)} = \frac{1}{|m_*|} \in (0, \infty). \tag{2.50}$$
   则 `(2.48)` 在时间条带 $\mathbb{R} \times [0, T_*)$ 内存在唯一的经典光滑解 $u \in C^1(\mathbb{R} \times [0, T_*))$，其振幅保持永恒有界 $\|u(\cdot, t)\|_{L^\infty(\mathbb{R})} = \|u_0\|_{L^\infty(\mathbb{R})}$；但当 $t \uparrow T_*$ 时，空间负梯度下确界精准发散爆破：
   $$\lim_{t \uparrow T_*} \inf_{x \in \mathbb{R}} \partial_x u(x, t) = -\infty, \tag{2.51}$$
   故不存在任何跨越 $t = T_*$ 延拓的 $C^1$ 经典解。特别地，若 $u_0 \in C^3(\mathbb{R})$ 在某点 $x_* \in \mathbb{R}$ 达到最小负斜率 $u_0'(x_*) = \min_{\mathbb{R}} u_0' = m_* < 0$，则 $x_*$ 必为初值波形的最陡下坡拐点（$u_0''(x_*) = 0,\ u_0'''(x_*) \ge 0$），梯度首次爆破的精确时空坐标为 $(x_{\mathrm{cusp}}, T_*) = \big(x_* + T_* u_0(x_*),\, T_*\big)$。

> *注（一般波速推广）*：对于一般拟线性守恒律 $\partial_t u + c(u)\partial_x u = 0$，只需将式 `(2.50)` 中的 $u_0'(x_0)$ 替换为复合波速梯度 $\frac{d}{dx_0}c\big(u_0(x_0)\big) = c'(u_0(x_0))u_0'(x_0)$，精确破裂时刻即为 $T_* = \frac{-1}{\inf_{x_0} [c'(u_0(x_0))u_0'(x_0)]}$（当该下确界为负时）。

**【证明几何策略 / 标度直觉】**
在动笔写证明前，先用第 1 章 §1.5 的**标度变换罗盘**看一眼方程 $\partial_t u + u\partial_x u = 0$：保持方程不变的时空缩放群为 $u_\lambda(x, t) = \lambda^{\alpha-1} u(\lambda^\alpha x, \lambda t)$。若固定振幅高度不变（取 $\alpha = 1$，即双曲标度 $u_\lambda(x, t) = u(\lambda x, \lambda t)$，物理上把初始波形横向压缩 $\lambda$ 倍变陡），则振幅范数 $\|u_\lambda\|_{L^\infty} = \|u\|_{L^\infty}$ 丝毫不变，而梯度范数 $\|\partial_x u_\lambda\|_{L^\infty} = \lambda \|\partial_x u\|_{L^\infty}$ 放大了 $\lambda$ 倍，恰好把爆破时间缩短为 $T_*/\lambda$，严丝合缝匹配 $T_* \propto \|\partial_x u_0\|_{L^\infty}^{-1}$ 的量纲幂次！
在严格分析层面，唯一需要小心验证的全局拓扑细节是：局部雅可比恒正 $\partial_{x_0} X(x_0, t) = 1 + t u_0'(x_0) > 0$ 不仅给出局部可逆，对一维实轴映射 $x_0 \mapsto X(x_0, t)$ 更是直接保证了**全局严格单调递增性与满射性**（只要排除两端趋于有限渐近值的情形），从而一举锁死 $[0, T_*)$ 上的全局 $C^1$ 微分同胚！

**证明**：
**第一步（$[0, T_*)$ 上的全局特征微分同胚构造，其中若 $m_* \ge 0$ 则约定 $T_* = +\infty$）**。
固定任意时刻 $t \in [0, T_*)$。首先证明映射 $\Phi_t : \mathbb{R} \to \mathbb{R}$，$\Phi_t(x_0) := X(x_0, t) = x_0 + t u_0(x_0)$ 是 $\mathbb{R}$ 到自身的全局 $C^1$ 微分同胚：
- 当 $t = 0$ 时 $\Phi_0 = \operatorname{Id}_{\mathbb{R}}$ 显然成立；下设 $0 < t < T_*$。
- 若 $m_* = \inf u_0' \ge 0$，则对一切 $x_0 \in \mathbb{R}$ 有 $\Phi_t'(x_0) = 1 + t u_0'(x_0) \ge 1 > 0$；
- 若 $m_* < 0$，因 $0 < t < T_* = -1/m_*$，存在正下界 $\delta_t := 1 + t m_* = 1 - t/T_* > 0$，使得对一切 $x_0 \in \mathbb{R}$ 均有
  $$\Phi_t'(x_0) = 1 + t u_0'(x_0) \ge 1 + t m_* = \delta_t > 0. \tag{2.52}$$
无论是哪种情形，$\Phi_t \in C^1(\mathbb{R})$ 的导数都有一致正下界 $\Phi_t'(x_0) \ge \min(1, \delta_t) > 0$！由微分中值定理，不仅 $\Phi_t$ 在整个 $\mathbb{R}$ 上严格单调递增（单射），而且当 $x_0 \to \pm\infty$ 时必有 $\Phi_t(x_0) \to \pm\infty$，结合连续函数介值定理知 $\Phi_t(\mathbb{R}) = \mathbb{R}$（满射）。再由一维逆函数定理，其逆映射 $\Phi_t^{-1} : \mathbb{R} \to \mathbb{R}$ 在每个固定时刻 $C^1$ 光滑；进一步考察二维映射 $\widetilde{\Phi}(x_0, t) := (x_0 + t u_0(x_0), t)$，其二维雅可比行列式在 $\mathbb{R} \times [0, T_*)$ 上处处等于 $1 + t u_0'(x_0) > 0$ 且双射到 $\mathbb{R} \times [0, T_*)$，故逆映射 $x_0(x, t) := \Phi_t^{-1}(x)$ 属于 $C^1(\mathbb{R} \times [0, T_*))$。

**第二步（经典解存在唯一性与精确梯度公式）**。
在条带 $\mathbb{R} \times [0, T_*)$ 上定义 $u(x, t) := u_0\big(\Phi_t^{-1}(x)\big) \in C^1(\mathbb{R} \times [0, T_*))$。对恒等式 $\Phi_t^{-1}(x) + t\, u_0\big(\Phi_t^{-1}(x)\big) = x$ 分别关于 $x$ 和 $t$ 求偏导，解得：

$$\partial_x \big(\Phi_t^{-1}(x)\big) = \frac{1}{1 + t u_0'(\Phi_t^{-1}(x))}, \qquad \partial_t \big(\Phi_t^{-1}(x)\big) = \frac{-u_0(\Phi_t^{-1}(x))}{1 + t u_0'(\Phi_t^{-1}(x))}.$$

代入复合函数求导法则，对任意 $(x, t) \in \mathbb{R} \times [0, T_*)$（记 $x_0 = \Phi_t^{-1}(x)$）立得：

$$\partial_x u(x, t) = \frac{u_0'(x_0)}{1 + t u_0'(x_0)}, \qquad \partial_t u(x, t) = \frac{-u_0(x_0) u_0'(x_0)}{1 + t u_0'(x_0)} = -u(x, t)\, \partial_x u(x, t), \tag{2.53}$$

即 $\partial_t u + u\partial_x u = 0$ 严格成立，且 $\sup_{x \in \mathbb{R}} |u(x, t)| = \sup_{x_0 \in \mathbb{R}} |u_0(x_0)|$。反之，若 $\tilde{u} \in C^1(\mathbb{R} \times [0, T))$ 是任意经典解，对任意 $x_0 \in \mathbb{R}$，沿着曲线 $\gamma(t)$（满足 $\dot{\gamma} = \tilde{u}(\gamma(t), t),\ \gamma(0)=x_0$）有 $\frac{d}{dt}\tilde{u}(\gamma(t), t) = 0 \implies \tilde{u}(\gamma(t), t) = u_0(x_0) \implies \dot{\gamma}(t) = u_0(x_0) \implies \gamma(t) = x_0 + t u_0(x_0) = \Phi_t(x_0)$！这证明在任何经典解存活的区间 $[0, T)$ 内必有 $\tilde{u}(\Phi_t(x_0), t) = u_0(x_0)$：不仅锁死了 $[0, T_*)$ 内的唯一性，更直接推出——一旦某时刻 $t$ 存在经典解，则两端对 $x_0$ 求导必有 $\partial_x \tilde{u}(\Phi_t(x_0), t)\big(1 + t u_0'(x_0)\big) = u_0'(x_0)$！

**第三步（膨胀上界与破裂时刻爆破验证）**。
- 若 $\forall x_0,\ u_0'(x_0) \ge 0$，则 $T_* = +\infty$，式 `(2.53)` 给出对一切 $t > 0$：
  $$0 \le \partial_x u(x, t) = \frac{u_0'(x_0)}{1 + t u_0'(x_0)} \le \frac{u_0'(x_0)}{t u_0'(x_0)} = \frac{1}{t}$$
  （当 $u_0'(x_0) = 0$ 时分子为零自然 $\le 1/t$），证得单侧斜率衰减界 `(2.49)`（这正是第 14 章 §14.3 Oleinik 熵斜率界在光滑膨胀波上的原型！）。
- 若 $m_* = \inf_{\mathbb{R}} u_0' < 0$，对任意给定的大数 $M > 0$，取点 $x_\varepsilon \in \mathbb{R}$ 使 $u_0'(x_\varepsilon) < m_* + \varepsilon < 0$（选充分小的 $\varepsilon > 0$ 使 $T_\varepsilon := -1/u_0'(x_\varepsilon) = \frac{1}{|u_0'(x_\varepsilon)|}$ 任意逼近 $T_* = 1/|m_*|$）。当 $t \in (0, T_*)$ 趋近 $T_*$ 时，由函数 $r \mapsto \frac{r}{1 + tr}$ 在 $(-1/t, \infty)$ 上的严格单调递增性，有
  $$\inf_{x \in \mathbb{R}} \partial_x u(x, t) = \inf_{x_0 \in \mathbb{R}} \frac{u_0'(x_0)}{1 + t u_0'(x_0)} = \frac{m_*}{1 + t m_*} = \frac{-1}{T_* - t} \xrightarrow{t \uparrow T_*} -\infty!$$
  如果经典 $C^1$ 解 $\tilde{u}$ 能存活至某个 $T > T_*$，则取一点 $\bar{x}_0$ 使 $u_0'(\bar{x}_0) < -1/T < 0$，在时刻 $\bar{t} := -1/u_0'(\bar{x}_0) \in [T_*, T)$ 处代入第二步恒等式 $\partial_x \tilde{u}(\Phi_{\bar{t}}(\bar{x}_0), \bar{t})\big(1 + \bar{t} u_0'(\bar{x}_0)\big) = u_0'(\bar{x}_0)$，左端因括号归零等于 $0$，右端却等于 $u_0'(\bar{x}_0) < 0$，荒谬矛盾！最后，若 $u_0 \in C^3(\mathbb{R})$ 在 $x_*$ 达到极小值 $m_*$，微积分极值一阶、二阶必要条件立即给出 $u_0''(x_*) = 0$ 与 $u_0'''(x_*) \ge 0$（因 $u_0''$ 的导数为 $u_0'''$，即 $u_0'$ 关于 $x_*$ 的二阶导数 $(u_0')''(x_*) = u_0'''(x_*) \ge 0$），且爆破沿特征线 $x(t) = x_* + t u_0(x_*)$ 在 $t = T_*$ 率先触发。定理证毕！$\blacksquare$

---

### 2.4.2 三维空间中的“S”形海浪卷曲曲面与惠特尼尖点投影折叠几何

当时间跨越破裂时刻 $t > T_*$ 之后，偏微分方程的世界究竟发生了什么？难道特征编织曲面在三维空间里被炸得粉碎了吗？

**恰恰相反——三维图像空间 $\mathbb{R}^3(x, t, u)$ 中的特征编织曲面连一根头发丝都没有断，它对一切 $t \in [0, \infty)$ 永远保持 $C^\infty$ 完美光滑！**

让我们亲手算出这张参数曲面 $\Sigma \subset \mathbb{R}^3(x, t, u)$ 的微分几何性质。设 $u_0 \in C^\infty(\mathbb{R})$，由式 `(2.37)` 定义全局空间直纹面映射 $\mathbf{R} : \mathbb{R}^2 \to \mathbb{R}^3$：

$$\mathbf{R}(x_0, t) := \big( x_0 + t u_0(x_0),\, t,\, u_0(x_0) \big) \qquad \big((x_0, t) \in \mathbb{R} \times [0, \infty)\big). \tag{2.54}$$

首先检查单射性：若 $\mathbf{R}(x_1, t_1) = \mathbf{R}(x_2, t_2)$，先比对第二分量得 $t_1 = t_2 =: t$；再比对第三分量得 $u_0(x_1) = u_0(x_2)$；最后代入第一分量 $x_1 + t u_0(x_1) = x_2 + t u_0(x_2)$，消去相等项立得 $x_1 = x_2$！所以 $\mathbf{R}$ 是全局单射，曲面绝无自交。
接着计算它的两个参数切向量及其叉乘（曲面三维法向量）：

$$\frac{\partial \mathbf{R}}{\partial x_0} = \big( 1 + t u_0'(x_0),\, 0,\, u_0'(x_0) \big), \qquad \frac{\partial \mathbf{R}}{\partial t} = \big( u_0(x_0),\, 1,\, 0 \big),$$

$$\frac{\partial \mathbf{R}}{\partial x_0} \times \frac{\partial \mathbf{R}}{\partial t} = \Big( -u_0'(x_0),\, u_0(x_0) u_0'(x_0),\, 1 + t u_0'(x_0) \Big)! \tag{2.55}$$

请死死盯住式 `(2.55)` 右端的三个分量：这个叉积向量什么时候会变成零向量 $(0, 0, 0)$？要想第三分量 $1 + t u_0'(x_0) = 0$，前提必须是 $u_0'(x_0) = -1/t \neq 0$；可是一旦 $u_0'(x_0) \neq 0$，它的第一分量 $-u_0'(x_0) = +1/t$ 就**严格非零**！
这意味着：**对一切 $(x_0, t) \in \mathbb{R} \times [0, \infty)$，三维法向量永远非零，$\Sigma = \mathbf{R}(\mathbb{R} \times [0, \infty))$ 是 $\mathbb{R}^3(x, t, u)$ 中一张彻头彻尾、处处正则光滑的二维嵌入子流形！**

那么，所谓的“梯度灾变 $u_x \to -\infty$”在三维空间里到底是什么几何动作？再看式 `(2.55)` 的第三个分量（即曲面法向量在竖直轴 $\mathbf{e}_u = (0, 0, 1)$ 上的投影）：
- 当 $t < T_*$ 时，第三分量 $1 + t u_0'(x_0) > 0$，曲面各点切平面都不垂直于底面 $(x, t)$，从正上方往下做正交投影 $\pi : (x, t, u) \mapsto (x, t)$ 是一对一的微分同胚；
- 在 $t = T_*$ 的破裂瞬间，在最陡拐点特征线 $x_0 = x_*$ 处，第三分量 $1 + T_* u_0'(x_*) = 0$——**光滑曲面 $\Sigma$ 在该点处的切平面恰好旋转到了与底面 $(x, t)$ 严格垂直（$90^\circ$ 竖立）的姿态**！
- 当 $t > T_*$ 时，在区间 $\{x_0 : 1 + t u_0'(x_0) < 0\}$ 上，法向量第三分量翻转为负（曲面肚皮朝上翻折了过来！），整张光滑曲面在固定时间切片上卷曲成了像夏威夷冲浪海浪一样的**悬空“S”形三值翻折波形（Overturning Wave）**！

在底平面 $(x, t)$ 上，投影奇点集 $\partial_{x_0} X(x_0, t) = 1 + t u_0'(x_0) = 0$ 描绘出了这片三值折叠阴影区的左右边界曲线——也即特征直线簇 $x - t u_0(x_0) - x_0 = 0$ 的**包络焦散线（Fold Envelope / Caustic Curve）**：

$$t_{\mathrm{env}}(x_0) = -\frac{1}{u_0'(x_0)}, \qquad x_{\mathrm{env}}(x_0) = x_0 - \frac{u_0(x_0)}{u_0'(x_0)} \qquad \big(u_0'(x_0) < 0\big). \tag{2.56}$$

让我们在最陡拐点 $x_*$（设一般非退化情形 $u_0'(x_*) = -m < 0$，$u_0''(x_*) = 0$，$u_0'''(x_*) = \kappa > 0$，对应 $T_* = 1/m$）附近作泰勒展开，看看这条折叠包络线长什么模样！记 $\xi := x_0 - x_*$，则 $u_0(x_* + \xi) = u_0(x_*) - m\xi + \frac{\kappa}{6}\xi^3 + O(\xi^4)$，$u_0'(x_* + \xi) = -m + \frac{\kappa}{2}\xi^2 + O(\xi^3)$。代入式 `(2.56)` 第一式得时间增量：

$$t_{\mathrm{env}}(x_* + \xi) - T_* = \frac{1}{m - \frac{\kappa}{2}\xi^2 + O(\xi^3)} - \frac{1}{m} = \frac{\kappa}{2m^2}\xi^2 + O(\xi^3) \ge 0.$$

再代入第二式，并变换到跟随破点特征速度 $u_0(x_*)$ 匀速漂移的伽利略坐标 $\tilde{x} := x - \big(x_* + t u_0(x_*)\big)$（注意在 $\xi = 0$ 处 $\tilde{x} = 0$）：

$$\tilde{x}_{\mathrm{env}}(x_* + \xi) = \xi + t_{\mathrm{env}}(x_* + \xi)\Big( -m\xi + \frac{\kappa}{6}\xi^3 + O(\xi^4) \Big) = -\frac{\kappa}{3m}\xi^3 + O(\xi^4)!$$

从上面两式中消去参数 $\xi$，一条微分拓扑与突变理论中鼎鼎大名的**惠特尼半三次尖点曲线（Whitney Semicubical Cusp）**赫然诞生：

$$\Big( x - x_* - t\, u_0(x_*) \Big)^2 = \frac{8\, |u_0'(x_*)|^4}{9\, u_0'''(x_*)}\, (t - T_*)^3 + O\big((t - T_*)^4\big) \qquad (t \ge T_*). \tag{2.57}$$

> **【物理洞察：大海的浪花为什么能卷曲翻折，而空气密度和车流密度却必须劈出激波断崖？】**
> 几何已经把真相摊在了桌面上：在尖点楔形区内部，每一个时空点 $(x, t)$ 头顶上方都悬着曲面的三层分支 $u_{\mathrm{top}} > u_{\mathrm{mid}} > u_{\mathrm{bot}}$！
> - 对于浅滩上的**自由表面水波**，高度 $z = u(x, t)$ 代表真实三维物理空间里的水气分界面几何高度——同一个水平位置 $x$ 上方完全允许出现“水底一层水、中间一层空气、上面一层飞溅水舌”的三值卷曲浪管（直到重力拉垮水舌砸进水面）！
> - 但是，对于可压缩气体中的**物质密度** $\rho(x, t)$ 或高速公路上的**汽车密度** $\rho(x, t)$，空间同一点 $x$ 在同一时刻 $t$ 怎么可能同时拥有三个不同的密度数值？！单值物理量的铁律逼迫大自然在 $t > T_*$ 后放弃微分形式 `(2.35)`（因为光滑性已死，链式法则失效！），退守到第 1 章 §1.1 最原始的**积分质量守恒律**，在三值“S”形曲面的正中央用一把锋利的竖直剃刀截断，劈出一道左右削峰填谷面积相等的单值跳跃断崖——这正是我们将在第 14 章 §14.1（弱解、Rankine–Hugoniot 跳跃条件与等面积法则）全面征服的**激波（Shock Wave）**！

#### 计算实验室 2.2：三维“S”形卷曲海浪曲面与底面惠特尼尖点包络精确绘制算法

为了在科学可视化中完美呈现上述几何奇观（对应本章核心计算交付物 `sec02_04_burgers_surface_folding.py`），切忌在固定欧拉 $(x, t)$ 网格上硬解单值偏微分方程（那会把多值“S”曲面直接抹掉或算炸！），而应当直接采用式 `(2.54)` 的**拉格朗日特征参数网格** $(x_0, t) \mapsto \mathbf{R}(x_0, t)$ 编织三维光滑曲面，并利用式 `(2.56)` 精确叠加三维折叠脊线与底面惠特尼尖点焦散线：

```python
import numpy as np

def compute_burgers_folding_geometry(x0_lim=(-3.5, 4.5), t_max=2.4, nx0=240, nt=80):
    """计算高斯脉冲初值下无粘 Burgers 方程的三维光滑卷曲海浪曲面与底面尖点焦散包络"""
    # 初值 u_0(x_0) = exp(-x_0^2) 及其解析一阶导数 u_0'(x_0) = -2 x_0 exp(-x_0^2)
    u0 = lambda s: np.exp(-s ** 2)
    du0 = lambda s: -2.0 * s * np.exp(-s ** 2)

    # 精确理论最陡下坡拐点: u_0''(x_*) = (4 x_*^2 - 2) exp(-x_*^2) = 0 => x_* = 1 / sqrt(2)
    x_star = 1.0 / np.sqrt(2.0)
    T_star = -1.0 / du0(x_star)             # T_* = sqrt(e / 2) ≈ 1.1658
    x_cusp = x_star + T_star * u0(x_star)   # x_cusp = sqrt(2) ≈ 1.4142

    # 1. 拉格朗日参数网格编织三维光滑“S”形翻折曲面 R(x_0, t) = (X, T, U)
    s_grid = np.linspace(x0_lim[0], x0_lim[1], nx0)
    t_grid = np.linspace(0.0, t_max, nt)
    S, T = np.meshgrid(s_grid, t_grid)
    U = u0(S)
    X = S + T * U
    jacobian = 1.0 + T * du0(S)             # 负值区即为三维曲面悬空内折的中层分支!

    # 2. 解析参数化底面 (x, t) 惠特尼尖点折叠包络双支曲线 (t_env <= t_max)
    s_pos = np.linspace(0.05, 2.5, 800)     # 下坡区间 x_0 > 0 上 du0(s) < 0
    t_env = -1.0 / du0(s_pos)
    mask = t_env <= t_max
    s_fold, t_fold = s_pos[mask], t_env[mask]
    x_fold, u_fold = s_fold + t_fold * u0(s_fold), u0(s_fold)

    return (X, T, U, jacobian), (x_fold, t_fold, u_fold), (x_cusp, T_star, u0(x_star))
```

对于上述高斯脉冲初值 $u_0(x) = e^{-x^2}$，读者可以心算检验：导数 $u_0'(x) = -2x e^{-x^2}$ 在拐点 $x_* = \frac{1}{\sqrt{2}}$ 处达到最小负斜率 $u_0'(x_*) = -\sqrt{\frac{2}{e}}$，从而精确破裂时刻为 $T_* = \sqrt{\frac{e}{2}} \approx 1.1658$，尖点诞生位置恰好是无比整洁的无理数 $x_{\mathrm{cusp}} = \frac{1}{\sqrt{2}} + \sqrt{\frac{e}{2}}\cdot e^{-1/2} = \sqrt{2} \approx 1.4142$！

![图 2.7：三维空间 (x,t,u) 中无粘 Burgers 方程的光滑“S”形海浪卷曲曲面与底平面尖点包络投影](./img/fig_2_7.png)

*图 2.7：无粘 Burgers 方程 $\partial_t u + u\partial_x u = 0$ 在高斯初值 $u_0(x) = e^{-x^2}$ 下的三维光滑卷曲曲面与底面尖点投影折叠几何。**(a)** 在三维图像空间 $\mathbb{R}^3(x,t,u)$ 中，特征直线编织的曲面 $\Sigma$ 对一切 $t \ge 0$ 保持处处光滑，仅在越过精确破裂时刻 $T_* = -1/\min u_0' = \sqrt{e/2}$ 后向内翻折出珊瑚橙色中层分支；向底面 $(x,t)$ 正交投影时，折叠边缘包络出以 $(\sqrt{2}, \sqrt{e/2})$ 为顶点的鲜红色惠特尼尖点焦散线及三值重叠楔区；**(b)** $t = 0,\ T_*,\ 2.2$ 三个时刻的截面波形演化，展示从光滑单值峰经切线竖直灾变到“S”形海浪三值卷曲的全过程。*

---

## 2.5 首次积分法与相空间守恒量：高维特征动力系统几何

### 2.5.1 对称特征微分式与首次积分：守恒量等值超曲面的横截锁定

在 `§2.2` 中，我们通过参数积分曲线 $(X(\sigma, s), Z(\sigma, s))$ 给出了给定 Cauchy 初值问题的局部唯一解构造；而在物理学与微分几何的大量高维问题中，我们更渴望揭示特征动力系统背后的**全局几何对称性与守恒律**，一口气写出方程不依赖特定初值的**一般通解族（General Solution）**。这正是拉格朗日（J.-L. Lagrange）与雅可比发展的**首次积分法（Method of First Integrals）**的用武之地。

统一记扩展图像空间中的点为 $z = (z_1, \dots, z_n, z_{n+1}) := (x_1, \dots, x_n, u) \in \mathcal{D} \subset \mathbb{R}^{n+1}$，特征向量场为 $\mathbf{V}(z) = \big(a_1(x, u), \dots, a_n(x, u), c(x, u)\big) \in C^1(\mathcal{D}; \mathbb{R}^{n+1} \setminus \{\mathbf{0}\})$。特征常微分方程组 $\frac{dz_i}{ds} = V_i(z)$（$1 \le i \le n+1$）消去人工引入的流参数 $ds$ 后，常被写成古典而紧凑的**对称特征微分比形式（Lagrange 对称方程）**：

$$\frac{dx_1}{a_1(x, u)} = \frac{dx_2}{a_2(x, u)} = \cdots = \frac{dx_n}{a_n(x, u)} = \frac{du}{c(x, u)} \quad (= ds). \tag{2.58}$$

> **【符号解读警示】**：式 `(2.58)` 并非初等分式除法（当某个分母 $a_j(x, u) = 0$ 时，约定其对应的分子微元 $dx_j = 0$），它的严格几何含义是 $(n+1)$ 维切向量 $(dx_1, \dots, dx_n, du)$ 与特征向量 $\mathbf{V}(x, u)$ **共线成比例**。在实际求解中，它启发我们寻找适当的乘子组合 $(\lambda_1, \dots, \lambda_{n+1})$，利用合分比恒等式 $\frac{\sum_{i=1}^n \lambda_i dx_i + \lambda_{n+1} du}{\sum_{i=1}^n \lambda_i a_i + \lambda_{n+1} c} = ds$：一旦所选乘子恰好与 $\mathbf{V}$ 正交（使分母 $\sum_{i=1}^n \lambda_i a_i + \lambda_{n+1} c \equiv 0$），分子便自动归零 $\sum_{i=1}^n \lambda_i dx_i + \lambda_{n+1} du = 0$，若该 1-形式恰为某势函数 $d\Psi$ 的全微分，便瞬间捕获一个沿特征流恒定不变的守恒量！

让我们用流形上的李导数语言严格定义这一概念。

**定义 2.3（首次积分与函数独立性）**
设开集 $\mathcal{D} \subset \mathbb{R}^{n+1}$ 上给定处处非零的 $C^1$ 特征向量场 $\mathbf{V}(z)$。
1. 函数 $\Psi \in C^1(\mathcal{D}; \mathbb{R})$ 称为特征动力系统 $\dot{z} = \mathbf{V}(z)$ 在 $\mathcal{D}$ 上的一个**首次积分（First Integral / 守恒量）**，如果 $\Psi$ 沿着 $\mathbf{V}$ 的每一条积分曲线均保持常值（且在任何开子集上不退化为平凡常数）。
2. 一组首次积分 $\Psi_1, \dots, \Psi_m \in C^1(\mathcal{D})$（$1 \le m \le n$）称为在 $\mathcal{D}$ 上**函数独立（Functionally Independent）**，如果在每一点 $z \in \mathcal{D}$ 处，它们的 $(n+1)$ 维全空间梯度向量 $\nabla_z \Psi_1(z), \dots, \nabla_z \Psi_m(z) \in \mathbb{R}^{n+1}$ 线性无关，即 $m \times (n+1)$ 雅可比矩阵处处满秩：
   $$\operatorname{rank} D_z \boldsymbol{\Psi}(z) = \operatorname{rank} \frac{\partial(\Psi_1, \dots, \Psi_m)}{\partial(x_1, \dots, x_n, u)} = m \qquad (\forall z \in \mathcal{D}). \tag{2.59}$$

对复合函数 $s \mapsto \Psi(z(s))$ 求导，立即给出首次积分的一阶线性齐次偏微分方程判据：

**命题 2.1（首次积分的李导数正交判据）**
函数 $\Psi \in C^1(\mathcal{D})$ 是特征系统 `(2.58)` 的守恒量，当且仅当 $\Psi$ 沿着 $\mathbf{V}$ 的**李导数（方向导数）**在 $\mathcal{D}$ 上恒等于零：

$$\mathcal{L}_{\mathbf{V}} \Psi(x, u) := \mathbf{V}(x, u) \cdot \nabla_{x, u} \Psi(x, u) = \sum_{i=1}^n a_i(x, u)\, \frac{\partial \Psi}{\partial x_i} + c(x, u)\, \frac{\partial \Psi}{\partial u} = 0. \tag{2.60}$$

现在请闭目构想 $(n+1)$ 维图像空间 $\mathbb{R}^{n+1}$ 中的高维叶状结构（Foliation）几何！
在 $(n+1)$ 维空间中，单条特征积分曲线是一维流形，它的余维数（Codimension）恰好是 $(n+1) - 1 = n$！
- 找到 **第 $1$ 个**非退化首次积分 $\Psi_1(x, u) = C_1$，相当于在 $\mathbb{R}^{n+1}$ 中切出了一族 $n$ 维等值超曲面，特征曲线被迫贴在这张超曲面上游走；
- 找到 **第 $2$ 个**与 $\Psi_1$ 函数独立的首次积分 $\Psi_2(x, u) = C_2$，两张法向量线性无关的 $n$ 维超曲面**横截相交（Transverse Intersection）**，交集维数降为 $n - 1$；
- 依此类推，一旦集齐整整 **$n$ 个函数独立的首次积分** $\Psi_1(x, u) = C_1, \dots, \Psi_n(x, u) = C_n$，$n$ 张等值超曲面的横截交集精确收缩为一维曲线——**分毫不差地把每一条特征曲线死死夹持锁定在交线槽内**！

既然任意解曲面都是由一族（$(n-1)$ 维参数族）特征曲线编织而成，那么挑选哪些特征曲线来拼成解曲面，就等价于在 $n$ 个特征标签常数 $(C_1, \dots, C_n) \in \mathbb{R}^n$ 之间施加**任意一条光滑超曲面约束关系 $\Phi(C_1, \dots, C_n) = 0$**！

**定理 2.4（由 $n$ 个独立首次积分构造拟线性方程一般通解定理）**
设 $\mathbf{V}(x, u) = (\mathbf{a}(x, u), c(x, u)) \in C^1(\mathcal{D}; \mathbb{R}^{n+1} \setminus \{\mathbf{0}\})$，且在开集 $\mathcal{D} \subset \mathbb{R}^n_x \times \mathbb{R}_u$ 上已知特征系统的 $n$ 个函数独立的首次积分 $\boldsymbol{\Psi} = (\Psi_1, \dots, \Psi_n) \in C^1(\mathcal{D}; \mathbb{R}^n)$（满足满秩条件 `(2.59)` 与正交条件 `(2.60)`）。则：
1. **隐式生成解定理**：任取定义在值域开集 $\boldsymbol{\Psi}(\mathcal{D}) \subset \mathbb{R}^n$ 上的函数 $\Phi \in C^1(\boldsymbol{\Psi}(\mathcal{D}); \mathbb{R})$。若点 $(x^*, u^*) \in \mathcal{D}$ 满足隐式代数方程
   $$\Phi\big( \Psi_1(x, u),\, \Psi_2(x, u),\, \dots,\, \Psi_n(x, u) \big) = 0, \tag{2.61}$$
   且在该点处关于未知变量 $u$ 的全偏导数非零：
   $$\frac{\partial}{\partial u}\Big[ \Phi\big(\boldsymbol{\Psi}(x, u)\big) \Big]\Big|_{(x^*, u^*)} = \sum_{k=1}^n \frac{\partial \Phi}{\partial C_k}\big(\boldsymbol{\Psi}(x^*, u^*)\big)\, \frac{\partial \Psi_k}{\partial u}(x^*, u^*) \neq 0, \tag{2.62}$$
   则由隐函数定理在 $x^*$ 的某开邻域 $W \subset \mathbb{R}^n$ 内唯一解出的函数 $u = u(x) \in C^1(W)$ 必为一阶拟线性偏微分方程 $\mathbf{a}(x, u) \cdot \nabla u = c(x, u)$ 的经典解。
2. **完备覆盖性（通解定理）**：反之，设 $u \in C^1(\Omega)$ 是 $\mathbf{a}(x, u) \cdot \nabla u = c(x, u)$ 的任意经典解，则在任一点 $x^* \in \Omega$（满足 $(x^*, u(x^*)) \in \mathcal{D}$）的充分小开邻域 $W \subset \Omega$ 内，必存在一个梯度处处非零的光滑函数 $\Phi \in C^1$，使得 $z = u(x)$ 在 $W$ 上由隐式关系 `(2.61)` 精确定义且满足非退化条件 `(2.62)`。

**【证明几何策略 / 标度直觉】**
为什么隐式方程 $\Phi(\Psi_1, \dots, \Psi_n) = 0$ 解出来的 $u(x)$ 一定满足偏微分方程？从外微分与线性代数正交补的角度看简直美如天籁：在 $\mathbb{R}^{n+1}$ 的每一点处，$n$ 个线性无关的梯度向量 $\{\nabla_z \Psi_1, \dots, \nabla_z \Psi_n\}$ 张成了一个 $n$ 维超平面；因为 $\mathbf{V} \cdot \nabla_z \Psi_k = 0$（$\forall k=1,\dots,n$），非零向量 $\mathbf{V}$ 正是这个 $n$ 维梯度超平面的**唯一一维正交补方向**！而复合函数 $F(x, u) := \Phi(\boldsymbol{\Psi}(x, u))$ 的全梯度 $\nabla_z F = \sum_{k=1}^n \frac{\partial\Phi}{\partial C_k} \nabla_z \Psi_k$ 是这 $n$ 个梯度的线性组合，因而必然也与 $\mathbf{V}$ 正交：$\mathbf{V} \cdot \nabla_z F = 0$！再用隐函数求导公式 $\partial_{x_i} u = - \partial_{x_i} F / \partial_u F$ 一代，偏微分方程便水到渠成！

**证明**：
**（1）证明隐式解满足偏微分方程**。记复合函数 $F(x, u) := \Phi\big(\Psi_1(x, u), \dots, \Psi_n(x, u)\big) \in C^1(\mathcal{D})$。由条件 $F(x^*, u^*) = 0$ 及 $\partial_u F(x^*, u^*) \neq 0$，根据多元隐函数定理，存在 $x^*$ 的开邻域 $W$ 与唯一函数 $u \in C^1(W)$ 满足 $u(x^*) = u^*$，且在 $W$ 上恒有 $F(x, u(x)) = 0$ 及 $\partial_u F(x, u(x)) \neq 0$。对 $F(x, u(x)) = 0$ 关于 $x_i$（$1 \le i \le n$）求导得

$$\frac{\partial F}{\partial x_i}(x, u(x)) + \frac{\partial F}{\partial u}(x, u(x))\, \partial_{x_i} u(x) = 0 \quad \implies \quad \partial_{x_i} u(x) = -\frac{\partial_{x_i} F(x, u(x))}{\partial_u F(x, u(x))}. \tag{2.63}$$

另一方面，利用链式法则与每个 $\Psi_k$ 满足的李导数恒等式 `(2.60)`，在任意点 $(x, u) \in \mathcal{D}$ 处计算：

$$\sum_{i=1}^n a_i(x, u) \frac{\partial F}{\partial x_i} + c(x, u) \frac{\partial F}{\partial u} = \sum_{k=1}^n \frac{\partial \Phi}{\partial C_k}(\boldsymbol{\Psi}) \left( \sum_{i=1}^n a_i \frac{\partial \Psi_k}{\partial x_i} + c \frac{\partial \Psi_k}{\partial u} \right) = \sum_{k=1}^n \frac{\partial \Phi}{\partial C_k}(\boldsymbol{\Psi}) \cdot 0 = 0.$$

将 $u = u(x)$ 代入上式，两边同除以非零因子 $-\partial_u F(x, u(x))$ 并利用式 `(2.63)`，立得 $\sum_{i=1}^n a_i(x, u(x)) \partial_{x_i} u(x) - c(x, u(x)) = 0$，证毕第一部分。

**（2）证明任意经典解均可局部表为 `(2.61)`**。设 $u \in C^1(\Omega)$ 为经典解，记 $z^* = (x^*, u(x^*)) \in \mathcal{D}$。考察辅助函数 $G(x, z_{n+1}) := z_{n+1} - u(x)$（定义在 $\Omega \times \mathbb{R}$ 与 $\mathcal{D}$ 的交集上）。在图像流形 $\mathcal{M}_u = \{G = 0\}$ 上，其全梯度为 $\nabla_z G = (-\nabla u(x), 1)$。由于 $u$ 满足偏微分方程，在 $z^*$ 处有 $\mathbf{V}(z^*) \cdot \nabla_z G(z^*) = -\mathbf{a}(x^*, u(x^*)) \cdot \nabla u(x^*) + c(x^*, u(x^*)) = 0$！
同时，由首次积分条件知 $n$ 个线性无关向量 $\nabla_z \Psi_1(z^*), \dots, \nabla_z \Psi_n(z^*)$ 也全部与非零向量 $\mathbf{V}(z^*)$ 正交。而在 $(n+1)$ 维欧氏空间 $\mathbb{R}^{n+1}$ 中，非零向量 $\mathbf{V}(z^*)$ 的正交补子空间 $\mathbf{V}(z^*)^\perp$ 维数**恰好为 $n$**！因此，$\nabla_z G(z^*)$ 必然落在 $\{\nabla_z \Psi_1(z^*), \dots, \nabla_z \Psi_n(z^*)\}$ 张成的 $n$ 维空间内，特别地，$(n+1) \times (n+1)$ 方阵 $\frac{\partial(\Psi_1, \dots, \Psi_n, G)}{\partial(x_1, \dots, x_n, z_{n+1})}(z^*)$ 行列式为零，但前 $n$ 行秩为 $n$。更直接地，将映射 $\boldsymbol{\Psi}$ 限制在 $n$ 维光滑图像流形 $\mathcal{M}_u$ 上，即定义映射 $\widetilde{\boldsymbol{\Psi}} : \Omega \to \mathbb{R}^n$，$\widetilde{\boldsymbol{\Psi}}(x) := \boldsymbol{\Psi}(x, u(x))$。
注意到一个关键秩计算：在 $\mathbb{R}^{n+1}$ 中，$\mathbf{V}(z^*) \neq \mathbf{0}$ 切于 $\mathcal{M}_u$ 且满足 $D_z \boldsymbol{\Psi}(z^*) \mathbf{V}(z^*) = \mathbf{0}$，故一维核空间 $\ker D_z \boldsymbol{\Psi}(z^*) = \operatorname{span}\{\mathbf{V}(z^*)\} \subset T_{z^*}\mathcal{M}_u$！由线性映射维数公式，$D_z \boldsymbol{\Psi}(z^*)$ 限制在 $n$ 维切空间 $T_{z^*}\mathcal{M}_u$ 上的秩必为 $n - 1$，即 $\operatorname{rank} D_x \widetilde{\boldsymbol{\Psi}}(x^*) = n - 1$！
由常秩定理（Submersion / Constant Rank Theorem），在 $x^*$ 的充分小开邻域 $W$ 上，像集 $\widetilde{\boldsymbol{\Psi}}(W)$ 含于 $\mathbb{R}^n$ 中某张光滑 $(n-1)$ 维嵌入超曲面 $\{\Phi(C_1, \dots, C_n) = 0\}$ 内（其中 $\nabla_C \Phi(\boldsymbol{\Psi}(z^*)) \neq \mathbf{0}$）。于是复合函数 $F(x, z_{n+1}) := \Phi(\boldsymbol{\Psi}(x, z_{n+1}))$ 在 $W$ 的图像 $\{z_{n+1} = u(x)\}$ 上恒为零：$F(x, u(x)) \equiv 0$。最后验证 $\partial_{z_{n+1}} F(z^*) \neq 0$：假设不然，$\partial_{z_{n+1}} F(z^*) = 0$，则由 $F(x, u(x)) \equiv 0$ 求导得 $\partial_{x_i} F(z^*) + \partial_{z_{n+1}} F(z^*)\partial_{x_i} u(x^*) = 0 \implies \nabla_x F(z^*) = \mathbf{0}$，从而全梯度 $\nabla_z F(z^*) = D_z \boldsymbol{\Psi}(z^*)^\top \nabla_C \Phi = \mathbf{0}$；但 $D_z \boldsymbol{\Psi}(z^*)$ 行满秩为 $n$，这迫使 $\nabla_C \Phi = \mathbf{0}$，矛盾！故 `(2.62)` 严格成立，定理完整得证。$\blacksquare$

![图 2.8：两个独立首次积分等值曲面横截相交锁定特征曲线与一般通解构造](./img/fig_2_8.png)

*图 2.8：首次积分等值超曲面横截相交锁定特征曲线与一般通解几何构造（以旋转方程 $(y-u)\partial_x u + (u-x)\partial_y u = x-y$ 为例）。**(a)** 两个函数独立的首次积分等值面 $\Psi_1 = x+y+u = C_1$（琥珀平面）与 $\Psi_2 = x^2+y^2+u^2 = C_2$（青蓝球面）横截相交，其一维交线精确锁定绕对角轴旋转的空间特征圆周，特征向量 $\mathbf{V}$ 指向两法梯度张成平面的正交补方向；**(b)** 穿过初值线 $\Gamma$ 的单参数特征圆弧族受函数关系 $\Psi_2 - \Psi_1^2 = 0$ 约束，在 $x+y>0$ 上无缝编织出光滑解曲面 $u(x,y) = -xy/(x+y)$。*

---

### 2.5.2 高维几何与物理算例精解：欧拉齐次标度场与三维轴对称旋转曲面

让我们将定理 2.4 锻造的锋利几何手术刀投入两道贯通分析与微分几何的经典名题，体验“不硬算偏导、一眼洞穿解流形”的畅快淋漓。

#### 范例 2.1：欧拉齐次函数定理与标度膨胀生成元（重逢第 1 章 §1.5）

在剔除坐标超平面 $\{x_n = 0\}$ 的开半空间 $\Omega = \{x \in \mathbb{R}^n : x_n > 0\}$ 上，求解线性齐次标度偏微分方程：

$$\sum_{i=1}^n x_i\, \partial_{x_i} u = m\, u \qquad (m \in \mathbb{R} \text{ 为给定实常数}). \tag{2.64}$$

**几何与代数双解析**：
写出对称特征微分式 `(2.58)`：

$$\frac{dx_1}{x_1} = \frac{dx_2}{x_2} = \cdots = \frac{dx_n}{x_n} = \frac{du}{m u} \quad (= ds).$$

在图像空间 $\mathbb{R}^n_x \times \mathbb{R}_u$ 中积分特征曲线 $x_i(s) = x_{i,0} e^s$，$u(s) = u_0 e^{ms}$：令 $\lambda := e^s > 0$，这正是第 1 章 §1.5 中的**单参数标度变换群轨道** $(x, u) \mapsto (\lambda x, \lambda^m u)$！
配对前 $n-1$ 个分式与 $\frac{dx_n}{x_n}$ 积分，立刻得到 $n - 1$ 个度量**空间射线方向角**的首次积分：

$$\Psi_1(x, u) = \frac{x_1}{x_n},\quad \Psi_2(x, u) = \frac{x_2}{x_n},\quad \dots,\quad \Psi_{n-1}(x, u) = \frac{x_{n-1}}{x_n};$$

再配对最后一个分式 $\frac{du}{mu} = \frac{dx_n}{x_n}$ 积分 $\ln|u| - m\ln x_n = \text{const}$，得到第 $n$ 个度量**标度缩放不变量**的首次积分：

$$\Psi_n(x, u) = \frac{u}{x_n^m}.$$

显然前 $n-1$ 个梯度只含 $(x_1, \dots, x_{n-1}, x_n)$ 且对角非零，而 $\partial_u \Psi_n = x_n^{-m} \neq 0$，故 $n$ 个首次积分严格函数独立！由定理 2.4，一般通解满足 $\Phi\big(\frac{x_1}{x_n}, \dots, \frac{x_{n-1}}{x_n}, \frac{u}{x_n^m}\big) = 0$，显式解出 $u$ 即为任意 $m$ 次正齐次函数（Euler 齐次定理的充要形式）：

$$u(x_1, \dots, x_n) = x_n^m\, F\left( \frac{x_1}{x_n},\, \frac{x_2}{x_n},\, \dots,\, \frac{x_{n-1}}{x_n} \right), \qquad \forall F \in C^1(\mathbb{R}^{n-1}). \tag{2.65}$$

#### 范例 2.2：三维对角轴刚体旋转特征流与空间圆周编织

求解二维拟线性偏微分方程及如下 Cauchy 初值问题：

$$(y - u)\, \partial_x u + (u - x)\, \partial_y u = x - y, \qquad u(x, 0) = 0 \quad (x > 0). \tag{2.66}$$

**几何破译**：
初看系数 $(y-u), (u-x), (x-y)$ 互相耦合得让人头皮发麻；但一旦写出三维图像空间 $\mathbb{R}^3(x, y, u)$ 中的特征向量场，三维欧氏叉乘结构跃然纸上：

$$\mathbf{V}(x, y, u) = \big( y - u,\, u - x,\, x - y \big) = (x, y, u) \times (1, 1, 1)! \tag{2.67}$$

原来，$\mathbf{V}$ 不过是整个三维空间绕着主对角线轴 $\boldsymbol{\omega} = (1, 1, 1)$ 做**定轴刚体匀速旋转**的速度场！既然是绕轴刚体旋转，哪两个几何量在旋转过程中绝对不变？第一是沿着转轴方向的投影高度 $(1, 1, 1) \cdot (x, y, u)$，第二是到原点的欧氏球半径平方 $|(x, y, u)|^2$！
果不其然，在对称微分式 $\frac{dx}{y - u} = \frac{dy}{u - x} = \frac{du}{x - y}$ 中：
1. 取乘子 $(1, 1, 1)$，分母 $(y - u) + (u - x) + (x - y) \equiv 0 \implies dx + dy + du = 0 \implies$ **正交平面守恒量** $\Psi_1(x, y, u) = x + y + u = C_1$；
2. 取乘子 $(x, y, u)$，分母 $x(y - u) + y(u - x) + u(x - y) \equiv 0 \implies x\, dx + y\, dy + u\, du = 0 \implies$ **同心球面守恒量** $\Psi_2(x, y, u) = x^2 + y^2 + u^2 = C_2$。

每一条特征曲线都是平面 $x + y + u = C_1$ 与球面 $x^2 + y^2 + u^2 = C_2$ 横截相交切出的**空间圆周**（正是图 2.8 所展示的几何构型）！
现在代入正半轴初值曲线 $\Gamma = \{(\sigma, 0, 0) : \sigma > 0\}$：
- 先验横截性：在 $(x, y, u) = (\sigma, 0, 0)$ 处，底投影向量 $(a, b) = (0, -\sigma)$ 垂直穿过正 $x$ 轴（行列式 $1 \cdot (-\sigma) - 0 = -\sigma \neq 0$），局部必有唯一光滑解！
- 代入两个首次积分锁定曲线关系：在 $\Gamma$ 上有 $C_1 = \Psi_1(\sigma, 0, 0) = \sigma > 0$ 且 $C_2 = \Psi_2(\sigma, 0, 0) = \sigma^2$。消去参数 $\sigma$，立即得到两条首次积分之间的精确约束方程 **$C_2 = C_1^2$**（且 $C_1 > 0$）！
- 将 $\Psi_1, \Psi_2$ 代回 $C_2 = C_1^2$：
  $$x^2 + y^2 + u^2 = (x + y + u)^2 = x^2 + y^2 + u^2 + 2(xy + yu + xu) \quad \Longleftrightarrow \quad xy + (x + y)u = 0!$$

消去恒同平方项后，复杂的球面旋转奇迹般化简为显式有理光滑解（一张双曲抛物面 / 扭转直纹锥面）：

$$u(x, y) = -\frac{xy}{x + y}! \tag{2.68}$$

请注意这张旋转曲面在哪里发生投影奇点：虽然初值射线 $\Gamma$ 绕轴 $(1, 1, 1)$ 旋转整圈织出的三维圆锥面在除顶点外处处光滑，但当旋转到直线 $x + y = 0$ 上方时，锥面切平面垂直竖立，分母 $x + y \to 0$ 引爆无穷间断——局部经典解的最大光滑存在域精确止步于半平面 $\{x + y > 0\}$（在该半平面内 $\Psi_1 = x + y - \frac{xy}{x+y} = \frac{x^2 + xy + y^2}{x + y} > 0$ 恒成立）！

---

### 2.5.3 计算几何方法论凝练：特征追踪法与通量守恒迎风格式的分野

在本章行将收尾之际，让我们站在“理论—几何—计算”融合的高度，总结一阶偏微分方程数值求解的两条黄金铁律（这亦是通往第 14 章激波计算与第 30 章 §30.1 保结构数值方法的桥梁）：

1. **特征因果锥不可违背（CFL 几何定律前瞻）**：
   无论是线性平流方程 $\partial_t u + b\partial_x u = 0$（设 $b > 0$）还是非线性守恒律，信息严格顺着特征方向从上游往下游单向流动。若在空间步长 $\Delta x$、时间步长 $\Delta t$ 的网格上错用顺风差分（用下游点 $x_{j+1}$ 推算 $x_j$）或对称中心差分配显式欧拉，或者时间步迈得太大使得物理特征回溯点 $x_j - b\Delta t$ 跳出了离散模板 $[x_{j-1}, x_j]$ 之外（违反 **Courant–Friedrichs–Lewy 条件** $\frac{|b|\Delta t}{\Delta x} \le 1$），数值解将在短短几十步内引发灾难性的高频锯齿振荡爆炸。

2. **光滑区与折叠后的生死分水岭——严禁对激波使用非守恒离散格式！**
   在破裂时刻 $t < T_*$ 之前，微分形式 $\partial_t u + u\partial_x u = 0$ 与守恒散度形式 $\partial_t u + \partial_x(\frac{1}{2}u^2) = 0$ 完全等价，拉格朗日特征追踪法（如 `§2.4.2` 代码）甚至毫无数值耗散地给出机器精度解。
   然而，一旦 $t > T_*$ 特征投影折叠，倘若有人图省事，对非守恒拟线性形式直接写一阶迎风差分（设 $u_j^k \ge 0$）：
   $$u_j^{k+1} = u_j^k - \frac{\Delta t}{\Delta x}\, u_j^k \big( u_j^k - u_{j-1}^k \big) \qquad (\text{致命错误的非守恒离散！}), \tag{2.69}$$
   请用三行心算检验它在经典追尾阶跃初值（$j \le 0$ 时 $u_j^0 = 1$；$j \ge 1$ 时 $u_j^0 = 0$）上的表现：
   - 对所有 $j \le 0$：$u_j^0 - u_{j-1}^0 = 1 - 1 = 0 \implies u_j^1 = 1$；
   - 对所有 $j \ge 1$：因为乘在前面的系数恰好是 **$u_j^0 = 0$**，故 $u_j^0(u_j^0 - u_{j-1}^0) = 0 \cdot (0 - u_{j-1}^0) = 0 \implies u_j^1 = 0$！
   天哪！无论时间推进多少万步，式 `(2.69)` 算出来的间断面都像被钉子钉死在 $j=0$ 原地一动不动（**伪波速 $= 0$**），而真实物理质量守恒要求的激波推进速度（第 14 章 §14.1 Rankine–Hugoniot 公式）明明是 $\dot{s} = \frac{\frac{1}{2}(1^2 - 0^2)}{1 - 0} = \frac{1}{2}$！原因一目了然：对 `(2.69)` 关于全体网格点 $j$ 求和，非线性交叉项无法裂项相消，离散总质量 $\Delta x \sum_j u_j^k$ 根本不守恒！唯有像 `§2.3.3` 式 `(2.42)` 那样严格采用**通量差分守恒型格式（Conservative Flux-Difference Form）** $u_j^{k+1} = u_j^k - \frac{\Delta t}{\Delta x}(F_{j+1/2}^k - F_{j-1/2}^k)$，相邻单元界面流出的质量才分毫不差地等于流入右邻单元的质量，从而在大尺度网格上自动逼近正确的物理激波速度（Lax–Wendroff 定理）。

---

## 本章小结：物理—几何—分析对照表

本章从随水漂流的被动示踪剂出发，沿着特征向量场的几何丝线一步步编织出一阶线性与拟线性偏微分方程的宏伟画卷，并在高速公路车流与海浪卷曲的非线性碰撞中亲历了经典光滑解的有限时间梯度灾变。下表凝练了本章全部核心模型的物理原型、几何结构与数学定理对照：

| 方程类型与标准形式 | 典型物理 / 生物 / AI 原型 | 核心几何图像 | 关键分析结论与精确公式 | 下游章节衔接脉络 |
| :--- | :--- | :--- | :--- | :--- |
| **常系数线性平流**<br>$\partial_t u + \mathbf{b}\cdot\nabla u = 0$ | 均匀河流水流染料迁移、无色散刚性波包传播 | 时空 $\mathbb{R}^{n+1}$ 中斜率恒定的平行倾斜直线簇 | 全局保形平移解 $u(x,t) = u_0(x - t\mathbf{b})$；初始间断沿特征直线永恒传播 | 第 4 章 §4.1 特征面弱间断<br>第 26 章 相空间奇点传播 |
| **变系数守恒连续性方程**<br>$\partial_t \rho + \nabla\cdot(\rho\mathbf{v}(x,t)) = 0$ | 可压缩大气气溶胶积聚、年龄结构人口演化、生成式 AI 概率流 ODE | 流映射 $\Phi_t$ 挤压/膨胀随体控制体体积，雅可比 $\det D\Phi_t$ 满足 Liouville 公式 | **定理 2.1**：$\rho(\Phi_t(x_0),t)\det D\Phi_t(x_0) = \rho_0(x_0)$；散度 $\nabla\cdot\mathbf{v}<0$ 触发密度指数积聚 | 第 19 章 不可压缩欧拉保体积流<br>第 27 章 Wasserstein 最优传输<br>第 32 章 §32.2/§32.4 流匹配与 CNF |
| **一般一阶拟线性方程**<br>$\mathbf{a}(x,u)\cdot\nabla u = c(x,u)$ | 非均匀耦合反应输运、轴对称旋转波面、欧拉标度不变场 | 特征向量场 $\mathbf{V}=(\mathbf{a},c)$ 处处相切于图像流形 $\operatorname{Graph}(u)$；$n$ 个独立首次积分等值面横截锁定特征线 | **定理 2.2 & 2.4**：在横截性条件 $\mathbf{a}\cdot\boldsymbol{\nu}_0 \neq 0$ 下局部唯一 $C^k$ 解存在；特征相切时出现无解或无穷多解分岔 | 第 3 章 §3.2 射丛接触结构与 Monge 锥<br>第 4 章 §4.4 Cauchy–Kovalevskaya 定理 |
| **LWR 交通流与无粘 Burgers**<br>$\partial_t u + u\partial_x u = 0$<br>$\partial_t \rho + Q'(\rho)\partial_x \rho = 0$ | 高速公路红绿灯稀疏疏散、“幽灵堵车波”反向传播、浅水长波破碎前兆 | 空间特征直线高度越高斜率越缓：上坡段扇形张开（稀疏波），下坡段汇聚交叉；三维曲面卷曲成光滑“S”海浪，底投影现惠特尼尖点 | **定理 2.3**：沿特征斜率服从 Riccati 方程 $\dot{q}=-q^2$；全局光滑 $\iff u_0'\ge 0$（衰减界 $u_x \le 1/t$）；含负斜率时在精确时刻 $T_* = -1/\inf u_0'$ 发生梯度灾变 | 第 14 章 §14.1–§14.3 弱解、Rankine–Hugoniot 激波与 Lax 熵条件<br>第 15 章 粘性解折角<br>第 16 章 KdV 色散阻止破碎形成孤子 |

---

## 精选分层习题

### 第一梯度：物理建模与解析求解

**习题 2.1（可压缩辐合流场中的气溶胶峰值积聚计算）**
考虑一维大气辐合带中的线性守恒连续性方程（模拟冷暖锋交界处悬浮微粒向汇合线 $x = 0$ 聚集）：
$$\partial_t \rho + \partial_x \big( -\gamma x\, \rho \big) = 0 \qquad (x \in \mathbb{R},\ t > 0), \qquad \rho(x, 0) = \rho_0(x) = \frac{M_0}{\sqrt{\pi} L}\, e^{-x^2 / L^2},$$
其中辐合率常数 $\gamma > 0$，初始总质量为 $M_0 > 0$，特征宽度为 $L > 0$。
1. 求解拉格朗日流映射 $X(t) = \Phi_t(x_0)$，直接计算雅可比因子 $\partial_{x_0}\Phi_t(x_0)$ 并验证一维 Liouville 公式 `(2.7)`；
2. 利用定理 2.1 写出欧拉密度分布 $\rho(x, t)$ 的显式解析解，证明任意时刻全空间总质量 $\int_{\mathbb{R}} \rho(x, t)\, dx \equiv M_0$ 严格守恒，并指出当 $t \to +\infty$ 时 $\rho(\cdot, t)$ 在分布意义下收敛于何种奇异极限（对比非守恒方程 $\partial_t u - \gamma x\partial_x u = 0$ 的峰值演化差异！）。

> **【思路提示】**：流线常微分方程 $\dot{X} = -\gamma X$ 给出收缩映射 $\Phi_t(x_0) = x_0 e^{-\gamma t}$，故雅可比因子为 $e^{-\gamma t}$，精确匹配一维空间散度 $\partial_x(-\gamma x) = -\gamma$。代入式 `(2.12)` 可得 $\rho(x, t) = e^{\gamma t} \rho_0(x e^{\gamma t})$：高斯钟形波的半宽按 $L(t) = L e^{-\gamma t}$ 指数收窄，峰值按 $e^{\gamma t}$ 指数飙升，大时间极限逼近质量为 $M_0$ 的 Dirac $\delta$ 测度 $M_0 \delta_0(x)$；而非守恒平流解 $u(x, t) = u_0(x e^{\gamma t})$ 宽度虽同样收窄，峰值却恒定锁死在 $u_0(0)$，总积分按 $e^{-\gamma t}$ 衰减归零。

**习题 2.2（红绿灯定时切换与队列尾端轨迹追踪）**
在单向笔直公路上采用 Greenshields 线性本构 LWR 模型 `(2.31)`–`(2.33)`。设 $x = 0$ 处信号灯在 $t < 0$ 时长期为绿灯且道路上游持续输入均匀畅通车流 $\rho_0 < \frac{1}{2}\rho_{\max}$；在 $t = 0$ 时刻信号灯突然变为**红灯**（强制停止线左侧紧邻处车速清零、密度跃升至 $\rho_{\max}$），持续红灯时长 $T_{\mathrm{red}} > 0$ 后重新恢复绿灯。
1. 在 $0 < t < T_{\mathrm{red}}$ 红灯期间，在 $(x, t)$ 平面上分别画出区域 $x < 0$ 内上游来车特征线簇与停止线静止拥堵特征线簇的倾斜方向，说明为什么在队列尾部必然产生特征线相交追尾；
2. 利用宏观车辆总数守恒（即在队列尾端位置 $x = -L_{\mathrm{queue}}(t)$ 的移动控制体上平衡来车输入通量 $Q(\rho_0)$ 与静止存储密度差 $\rho_{\max} - \rho_0$），推导红灯期间排队队伍尾端向后延伸的速度 $\dot{L}_{\mathrm{queue}}$，并与运动学波速 $|c(\rho_{\max})| = v_{\max}$ 比较大小。

> **【思路提示】**：在 $x < 0$ 上游畅通区 $\rho_0 < \frac{1}{2}\rho_{\max}$，特征速度 $c(\rho_0) = v_{\max}(1 - 2\rho_0/\rho_{\max}) > 0$ 向右上方倾斜冲向路口；而在停止线后方积压区 $\rho = \rho_{\max}$，特征速度 $c(\rho_{\max}) = -v_{\max} < 0$ 向左上方倒退，两族特征线迎头相撞！在微小时间 $\Delta t$ 内，若队列尾端向后退了 $\Delta L$，这段原本装有 $\rho_0 \Delta L$ 辆车的路面现在塞满了 $\rho_{\max} \Delta L$ 辆车，净增车辆 $(\rho_{\max} - \rho_0)\Delta L$ 必须恰好等于上游驶入的车辆数 $Q(\rho_0)\Delta t = v_{\max}\rho_0(1 - \rho_0/\rho_{\max})\Delta t$！两边消去因子 $(1 - \rho_0/\rho_{\max})$，竟得出无比简洁的队列倒退速度 $\dot{L}_{\mathrm{queue}} = v_{\max} \frac{\rho_0}{\rho_{\max}} < v_{\max}$（恰为第 14 章 §14.1 Rankine–Hugoniot 割线斜率的直接物理推导！）。

**习题 2.3（首次积分法求解空间螺旋剪切拟线性方程）**
利用 `§2.5` 的对称特征微分式与两个独立首次积分，求解如下二维拟线性 Cauchy 问题，并指明经典光滑解的最大存在开区域：
$$x\, \partial_x u + y\, \partial_y u = u^2, \qquad \text{初值给定在直线 } \Gamma_0 = \{(x, 1) : x \in \mathbb{R}\} \text{ 上：} u(x, 1) = \frac{1}{1 + x^2}.$$

> **【思路提示】**：首先检验 $\Gamma_0$ 上的横截性：$\Gamma_0$ 法向量为 $\boldsymbol{\nu}_0 = (0, 1)$，$\mathbf{a}(x, 1, u) \cdot \boldsymbol{\nu}_0 = (x, 1)\cdot(0, 1) = 1 \neq 0$，处处严格横截！由对称方程 $\frac{dx}{x} = \frac{dy}{y} = \frac{du}{u^2}$（在 $y > 0, u \neq 0$ 邻域），前两项给出射线比守恒量 $\Psi_1(x, y, u) = \frac{x}{y}$，后两项分离变量 $-\frac{du}{u^2} = \frac{dy}{y}$ 给出 $\Psi_2(x, y, u) = \frac{1}{u} + \ln y$（适用于上半平面 $y > 0$）。在初值线 $y = 1$ 上，$\Psi_1 = x$，$\Psi_2 = \frac{1}{u(x, 1)} + 0 = 1 + x^2 = 1 + \Psi_1^2$。代回即得 $\frac{1}{u} + \ln y = 1 + \left(\frac{x}{y}\right)^2$，解出 $u(x, y) = \frac{y^2}{y^2(1 - \ln y) + x^2}$。注意虽然底特征射线永不相交（半线性结构！），高度 ODE $\frac{du}{ds} = u^2$ 仍在有限参数处触发振幅无穷爆破：分母 $y^2(1 - \ln y) + x^2 = 0$ 在曲线 $y \ge e,\ x = \pm y\sqrt{\ln y - 1}$ 上归零，从而最大连通光滑存在域为 $\{(x, y) \in \mathbb{R}^2 : y > 0,\ y^2(1 - \ln y) + x^2 > 0\}$。

---

### 第二梯度：几何结构与先验估计证明

**习题 2.4（阻尼耗散对抗非线性陡峭化：阻尼 Burgers 方程的临界爆破阈值定理）**
在真实浅水波底摩擦或辐射气体声波中，非线性陡峭化往往受到线性摩擦阻尼（系数 $\alpha > 0$）的抑制，控制方程为**阻尼 Burgers 方程（Damped Burgers Equation）**：
$$\partial_t u + u\, \partial_x u + \alpha\, u = 0 \qquad (x \in \mathbb{R},\ t > 0), \qquad u(x, 0) = u_0(x) \in C_b^1(\mathbb{R}).$$
1. 写出三维空间中的特征常微分方程组，解出显式特征轨迹 $X(x_0, t)$ 与振幅衰减律 $u(X(x_0, t), t)$，说明此时底空间特征线为何变成了指数趋于竖直渐近线的弯曲曲线；
2. 记沿特征线的空间斜率 $q(t) := \partial_x u(X(x_0, t), t)$，对偏微分方程关于 $x$ 求导，导出 $q(t)$ 满足的非齐次修正 Riccati 常微分方程并求出其解析解；
3. **严格证明亚临界全局光滑 vs 超临界有限时间爆破相变定理**：
   - 若初始最陡下坡斜率温和满足 $\inf_{x_0 \in \mathbb{R}} u_0'(x_0) \ge -\alpha$，则阻尼摩擦彻底击败非线性压缩，方程在全时间轴 $[0, \infty)$ 上存在唯一全局经典光滑解 $u \in C^1(\mathbb{R} \times [0, \infty))$！
   - 若初始负斜率突破临界阈值 $\inf_{x_0 \in \mathbb{R}} u_0'(x_0) =: m_* < -\alpha$，则光滑解必在精确有限时刻
     $$T_*(\alpha) = -\frac{1}{\alpha} \ln\left( 1 + \frac{\alpha}{m_*} \right) = \frac{1}{\alpha} \ln\left( \frac{|m_*|}{|m_*| - \alpha} \right) \in (0, \infty)$$
     发生梯度灾变 $\inf_x \partial_x u(\cdot, t) \to -\infty$，且验证无阻尼极限 $\lim_{\alpha \downarrow 0} T_*(\alpha) = \frac{1}{|m_*|}$ 精确回到定理 2.3 的式 `(2.50)`！

> **【思路提示】**：特征系统 $\dot{u} = -\alpha u \implies u(t) = u_0(x_0) e^{-\alpha t}$，代入 $\dot{X} = u$ 积分得弯曲特征线 $X(x_0, t) = x_0 + \frac{1 - e^{-\alpha t}}{\alpha} u_0(x_0)$（当 $t \to \infty$ 时水平总漂移封顶于 $x_0 + u_0(x_0)/\alpha$，故若斜率不够陡，追赶者在撞上前车之前就已经耗尽动能停下了！）。对 PDE 求 $x$-导数得 $\partial_t u_x + u\partial_x u_x + u_x^2 + \alpha u_x = 0$，即 Bernoulli/Riccati 方程 $\dot{q} = -q^2 - \alpha q$（亦可直接算拉格朗日雅可比 $\partial_{x_0} X = 1 + \frac{1 - e^{-\alpha t}}{\alpha} u_0'(x_0)$！）。由于 $\frac{1 - e^{-\alpha t}}{\alpha}$ 在 $[0, \infty)$ 上严格递增且值域恰为 $[0, 1/\alpha)$，分母 $1 + \frac{1 - e^{-\alpha t}}{\alpha} u_0'(x_0)$ 在 $[0, \infty)$ 上有零点当且仅当 $\inf u_0' < -\alpha$！

**习题 2.5（高维守恒输运方程的 $L^p$ 能量—散度平衡恒等式）**
设速度场 $\mathbf{v} \in C_b^1(\mathbb{R}^n \times [0, T]; \mathbb{R}^n)$，初值 $\rho_0 \in C_c^1(\mathbb{R}^n)$。在不依赖显式拉格朗日流映射公式 `(2.12)` 的前提下（纯欧拉乘子法演练，为第三卷能量估计热身！），对守恒连续性方程 $\partial_t \rho + \nabla \cdot (\rho \mathbf{v}) = 0$ 及被动标量方程 $\partial_t u + \mathbf{v} \cdot \nabla u = 0$ 证明如下精确 $L^p$（$1 \le p < \infty$）演化恒等式：
$$\frac{d}{dt} \int_{\mathbb{R}^n} |u(x, t)|^p\, dx = \int_{\mathbb{R}^n} (\nabla \cdot \mathbf{v})\, |u(x, t)|^p\, dx, \qquad \frac{d}{dt} \int_{\mathbb{R}^n} |\rho(x, t)|^p\, dx = -(p - 1) \int_{\mathbb{R}^n} (\nabla \cdot \mathbf{v})\, |\rho(x, t)|^p\, dx.$$
由此解释：为什么对守恒密度 $\rho$ 而言，$p = 1$（总质量）无条件守恒而与 $\nabla \cdot \mathbf{v}$ 符号无关；而当 $p > 1$ 时，流场膨胀（$\nabla \cdot \mathbf{v} > 0$）严格压低 $\|\rho(\cdot, t)\|_{L^p}$？若 $\|\nabla \cdot \mathbf{v}(\cdot, t)\|_{L^\infty(\mathbb{R}^n)} \le K$，试用 Grönwall 不等式导出 $\|\rho(\cdot, t)\|_{L^p}$ 的先验指数增长界，并在 $p \to \infty$ 极限下导出 $\|\rho(\cdot, t)\|_{L^\infty} \le e^{Kt} \|\rho_0\|_{L^\infty}$。

> **【思路提示】**：紧支集初值在有界速度场下保持紧支集，分部积分无无穷远边界项。在方程两端同乘幂次光滑逼近乘子 $p |\rho|^{p-2}\rho$（先设 $p \ge 2$，或用 $(|\rho|^2 + \varepsilon)^{p/2 - 1}\rho$ 取 $\varepsilon \downarrow 0$），利用链式法则 $p|\rho|^{p-2}\rho\, \nabla \cdot (\rho \mathbf{v}) = p|\rho|^{p-2}\rho (\mathbf{v} \cdot \nabla \rho) + p(\nabla \cdot \mathbf{v})|\rho|^p = \mathbf{v} \cdot \nabla(|\rho|^p) + p(\nabla \cdot \mathbf{v})|\rho|^p$，再对第一项分部积分 $\int \mathbf{v} \cdot \nabla(|\rho|^p)\, dx = -\int (\nabla \cdot \mathbf{v})|\rho|^p\, dx$，两项合并系数恰好为 $p - 1$！随后令 $E_p(t) := \|\rho(\cdot, t)\|_{L^p}^p$，由绝对值估值立即得 $\dot{E}_p \le (p-1)K E_p \implies \|\rho(t)\|_{L^p} \le e^{\frac{p-1}{p} K t} \|\rho_0\|_{L^p}$，令 $p \to \infty$ 即得 $L^\infty$ 界。

**习题 2.6（高维拟线性无压惯性对流矢量方程 $\partial_t \mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} = \mathbf{0}$ 的矩阵 Riccati 奇点准则）**
将一维无粘 Burgers 方程推广至 $n$ 维无压气体/粉尘宇宙学结构形成模型（Zel'dovich 煎饼坍缩近似）：设无压力流体速度向量场 $\mathbf{u}(x, t) = (u_1, \dots, u_n)^\top \in C^2(\mathbb{R}^n \times [0, T); \mathbb{R}^n)$ 满足耦合方程组
$$\partial_t \mathbf{u} + (\mathbf{u} \cdot \nabla)\mathbf{u} = \mathbf{0}, \qquad \mathbf{u}(x, 0) = \mathbf{u}_0(x) \in C_b^2(\mathbb{R}^n; \mathbb{R}^n).$$
1. 证明质点自由惯性滑行特征线为 $\Phi_t(x_0) = x_0 + t \mathbf{u}_0(x_0)$，并验证沿轨迹的速度空间梯度矩阵 $M(t) := D\mathbf{u}(\Phi_t(x_0), t)$（其 $(i, j)$ 元为 $\partial_{x_j} u_i$）满足**矩阵 Riccati 方程** $\frac{dM}{dt} = -M^2$，从而解为 $M(t) = \big(I_n + t D\mathbf{u}_0(x_0)\big)^{-1} D\mathbf{u}_0(x_0)$；
2. 设初始速度梯度矩阵 $D\mathbf{u}_0(x_0)$ 在每一点的所有特征值集合记为 $\sigma(D\mathbf{u}_0(x_0)) \subset \mathbb{C}$。证明：经典 $C^1$ 解首次发生梯度爆破的充要条件是 $\bigcup_{x_0 \in \mathbb{R}^n} \big(\sigma(D\mathbf{u}_0(x_0)) \cap (-\infty, 0)\big) \neq \emptyset$（即存在**严格负实数特征值**！纯虚旋转涡旋特征值 $\pm i\omega$ 永远不会引发坍缩，反而抑制坍缩！），并写出用最小负实特征值表达的精确爆破时刻 $T_*$。

> **【思路提示】**：对第 $i$ 个分量方程 $\partial_t u_i + \sum_k u_k \partial_{x_k} u_i = 0$ 关于 $x_j$ 求偏导，得到 $\partial_t(\partial_j u_i) + \sum_k u_k \partial_k(\partial_j u_i) + \sum_k (\partial_j u_k)(\partial_k u_i) = 0$，第三项按矩阵乘法定义恰为 $(M^2)_{ij}$！在拉格朗日视角下，映射 $\Phi_t(x_0) = x_0 + t \mathbf{u}_0(x_0)$ 的雅可比行列式为 $\det(I_n + t D\mathbf{u}_0(x_0)) = \prod_{\ell=1}^n (1 + t \lambda_\ell(x_0))$。共轭复特征值对 $(1 + t(\alpha + i\beta))(1 + t(\alpha - i\beta)) = (1 + t\alpha)^2 + t^2\beta^2 > 0$（只要 $\beta \neq 0$ 永不为零！直观上强刚体旋转离心效应阻止了质点汇聚撞向圆心！），故行列式归零当且仅当存在实负特征值 $\lambda_\ell(x_0) < 0$，精确破裂时刻为 $T_* = \frac{-1}{\inf \{ \lambda \in (-\infty, 0) : \exists x_0,\ \lambda \in \sigma(D\mathbf{u}_0(x_0)) \}}$。

---

### 第三梯度：数值算法思想与计算探索

**习题 2.7（非守恒格式伪波速灾难的理论诊断与数值实验对比）**
考察无粘 Burgers 方程 $\partial_t u + \partial_x(\frac{1}{2}u^2) = 0$ 在区间 $[-1, 2]$ 上配平滑阶跃逼近初值 $u_0(x) = \frac{1}{2}\big( 3 - \tanh(20 x) \big)$（左端渐近 $u_- = 2$，右端渐近 $u_+ = 1 > 0$，全程 $u > 0$）。
1. 用定理 2.3 算出该光滑初值发生梯度灾变的精确时刻 $T_*$；在 $t > T_*$ 后，根据总质量积分守恒 $\frac{d}{dt}\int_{-L}^L u(x, t)\, dx = \frac{1}{2}u(-L, t)^2 - \frac{1}{2}u(L, t)^2 = \frac{1}{2}(2^2 - 1^2) = \frac{3}{2}$，推导连接左态 $u_- = 2$ 与右态 $u_+ = 1$ 的真实物理激波移动速度 $\dot{s}_{\mathrm{true}}$；
2. 编写一段简短数值对比实验（网格数 $M = 300$，取 CFL 数 $0.5$ 算至 $t = 1.0$）：同屏对比**守恒迎风格式** $u_j^{k+1} = u_j^k - \frac{\Delta t}{\Delta x}\big(\frac{1}{2}(u_j^k)^2 - \frac{1}{2}(u_{j-1}^k)^2\big)$ 与 `§2.5.3` 中的**非守恒迎风格式** `(2.69)` $u_j^{k+1} = u_j^k - \frac{\Delta t}{\Delta x} u_j^k(u_j^k - u_{j-1}^k)$。观察在 $t < T_*$ 与 $t > T_*$ 两个阶段两条数值曲线是否重合，并定量测量 $t = 1.0$ 时非守恒格式产生的错误波前位置偏差！

> **【思路提示】**：$u_0'(x) = -10 \operatorname{sech}^2(20x)$ 在 $x_* = 0$ 处达到最小值 $-10$，故极短时间 $T_* = 0.1$ 即破裂！在 $t > 0.1$ 后，若阶跃位置按速度 $\dot{s}$ 右移，区间总质量增长率为 $(u_- - u_+)\dot{s} = (2 - 1)\dot{s} = \dot{s}$，对比边界净流入率 $\frac{3}{2}$ 立即锁定真实激波速度 $\dot{s}_{\mathrm{true}} = 1.5$（在 $t = 1.0$ 时波前应抵达 $x \approx 1.5$）。在数值实验中你会清晰看到：$t < 0.1$ 时两种格式几乎完全重合；一旦越过 $T_* = 0.1$，守恒格式精准以速度 $1.5$ 推进，而非守恒格式相当于对修正权重 $u \partial_x u$ 丢失了跨激波能量跳变项，波前明显滞后偏慢且总质量持续亏空！

**习题 2.8（二维旋转涡流拉伸测试：半拉格朗日特征回溯法 vs 一阶欧拉迎风耗散）**
在计算流体力学与气象数值预报中，如何在二维变形涡旋流场中长时间输运陡峭物质界面而不被数值粘性抹平是一道经典试金石（**LeVeque 变形流旋转圆盘测试**）。在正方形域 $\Omega = [0, 1]^2$ 上考虑时间周期可逆无散度流场（周期 $T = 2$）：
$$\mathbf{v}(x, y, t) = \cos\left(\frac{\pi t}{T}\right) \Big( \sin^2(\pi x)\sin(2\pi y),\ -\sin(2\pi x)\sin^2(\pi y) \Big).$$
1. 验证对一切 $t$ 恒有空间零散度 $\nabla \cdot \mathbf{v}(x, y, t) \equiv 0$ 以及固壁不穿透边界条件 $\mathbf{v} \cdot \boldsymbol{\nu}|_{\partial\Omega} = 0$；利用流场在 $t = T/2 = 1$ 前后速度精确反号（$\cos(\pi t/2)$ 变号！）的时间反演对称性，证明在周期终点 $t = T = 2$ 时，被动标量方程 $\partial_t u + \mathbf{v}\cdot\nabla u = 0$ 的**精确解析解必分毫不差地复原任意初值**：$u(x, y, T) \equiv u_0(x, y)$！
2. 设初值为圆心 $(0.5, 0.75)$、半径 $0.15$ 的高斯陡边圆斑。设计基于 `(2.2)` 逆向特征追踪的**半拉格朗日算法（Semi-Lagrangian Method）**：在每个时间步 $t_k \to t_{k+1}$，从网格点 $\mathbf{x}_{i,j}$ 沿二阶中点法逆向回溯流线起点 $\mathbf{x}_* \approx \mathbf{x}_{i,j} - \Delta t\, \mathbf{v}\big(\mathbf{x}_{i,j} - \frac{\Delta t}{2}\mathbf{v}(\mathbf{x}_{i,j}, t_{k+1}),\, t_{k+1/2}\big)$，再用双三次样条插值求 $u^k(\mathbf{x}_*)$。分析为何半拉格朗日法不受显式 CFL 步长限制，并对比它在 $t = 1$（圆斑被剧烈拉伸成细长螺旋丝带）与 $t = 2$（复原圆斑）时的峰值保持精度显著优于一阶欧拉迎风差分。

> **【思路提示】**：直接求导 $\partial_x v_1 = 2\pi \cos(\frac{\pi t}{T}) \sin(\pi x)\cos(\pi x)\sin(2\pi y) = \pi \cos(\frac{\pi t}{T})\sin(2\pi x)\sin(2\pi y) = -\partial_y v_2$，故 $\nabla\cdot\mathbf{v} \equiv 0$；在四条边界 $x \in \{0, 1\}$ 上 $v_1 = 0$、$y \in \{0, 1\}$ 上 $v_2 = 0$，故法向通量 $\mathbf{v}\cdot\boldsymbol{\nu} = 0$。令时间重标度参数 $\tau(t) := \frac{T}{\pi}\sin(\frac{\pi t}{T})$，流线方程化为自治不可压缩哈密顿系统 $\frac{d\mathbf{X}}{d\tau} = \mathbf{v}_0(\mathbf{X})$，在 $t = T$ 时 $\tau(T) = 0 = \tau(0)$，所有流体质点沿原路倒带精确回到出发点 $\Phi_T = \operatorname{Id}_\Omega$！一阶欧拉迎风格式隐含 $O(\Delta x)$ 人工扩散，在 $t=1$ 细丝化阶段就把峰值磨掉一半且不可逆转；而三次样条半拉格朗日法直接逼近保值映射 $u^{k+1}(\mathbf{x}) = u^k(\Phi_{t_k \leftarrow t_{k+1}}(\mathbf{x}))$，耗散误差仅源于高阶 $O(\Delta x^4 / \Delta t)$ 插值余项。
