# 第 3 章：完全非线性一阶方程——接触几何、辛流形与几何光学焦散

夏日正午滚烫的柏油公路尽头，明明干燥无水的路面却浮现出一汪倒映着蓝天与远车幻影的“积水”——这是近地面高温低密度空气令太阳光线向上弯曲造成的**下现蜃景（Inferior Mirage）**；清晨阳光斜射入一只圆形白瓷咖啡杯，原本均匀平行的光束在杯壁反射后并未杂乱散开，而是在深色液面上凝聚成一道璀璨夺目、带有锋利内折尖角的**肾形亮线（Nephroid Caustic）**；狂风掠过起伏山脊时，森林火灾的燃烧前锋以随坡度与风向剧烈变化的各向异性速度向外吞噬，在山谷交汇处碰撞出奇异的折角锋面；而在更深邃的理论物理地基上，从牛顿与拉格朗日的经典质点轨道，到薛定谔物质波方程的半经典极限，宇宙万物的运动无一例外地受控于作用量波前的推进定律。

当我们把这些跨越光学、力学与前沿几何的物理现象提炼为数学语言时，它们共同指向了一阶偏微分方程家族中最具统摄力的终极形态——**完全非线性一阶偏微分方程（Fully Nonlinear First-Order PDEs）**：

$$F(x, u(x), \nabla u(x)) = 0 \qquad (x \in \Omega \subset \mathbb{R}^n).$$

回顾第 2 章 §2.2（拟线性方程的特征编织几何），对于拟线性方程 $\mathbf{a}(x, u) \cdot \nabla u = c(x, u)$，导数 $\nabla u$ 仅以**一次线性组合**的形式出现。这赋予了它极为初等的几何图像：在 $(n+1)$ 维图像空间 $\mathbb{R}^n_x \times \mathbb{R}_u$ 的每一点 $(x, u)$ 处，方程直接钉死了一根唯一的特征向量 $(\mathbf{a}(x,u), c(x,u))$，解曲面不过是由这族空间流线像织布机梭子一样编织而成的二维或高维曲面。然而，一旦迈入本章的完全非线性世界——哪怕面对外观最简洁的几何光学**程函方程（Eikonal Equation）** $|\nabla u(x)|^2 = n(x)^2$——导数分量平方和的非线性耦合彻底粉碎了上述初等图景：在底空间同一点 $x_0$ 处，满足 $|\nabla u(x_0)| = n(x_0)$ 的切超平面法方向不再唯一，而是张成了一整圈连续旋转的单参数（或 $(n-1)$ 维）无穷多方向！在 $(n+1)$ 维图像空间里，你再也找不到一个先验给定的单值切向量场去直接积分出解曲面。

究竟应该去哪里寻找完全非线性方程背后真正的特征向量场？19 世纪的数学巨匠 Monge、Hamilton、Jacobi、Lie 与 Darboux 开辟、并由 20 世纪大师阿诺德（V. I. Arnold）锻造成型的现代几何纲领给出了石破天惊的答案：**不要停留在 $(n+1)$ 维函数图像空间里盲人摸象，而要把“位置 $x$、高度 $u$ 与无穷小切平面斜率 $p = \nabla u$”统统升格为平等独立的坐标，跃升至 $(2n+1)$ 维一阶射丛接触流形 $J^1(\mathbb{R}^n)$ 与 $2n$ 维余切丛辛流形 $T^*\mathbb{R}^n$！** 在高维接触与辛相空间中，一切扑朔迷离的非线性包络瞬间舒展为极其规整的**接触特征流与经典哈密顿正则流**；而真实物理世界中波前的折叠、折角激波的创生以及炫目的光学焦散亮斑，不过是高维光滑 **Legendre / Lagrange 子流形**向低维物理空间做自然投影时不可避免的“视觉折痕”。

---

## 3.1 几何光学与惠更斯包络：从费马最短光程到程函方程

### 3.1.1 物理现场：非均匀介质中的海市蜃楼与费马变分原理

为什么光在均匀真空中走直线，而在烈日炙烤的沙漠公路或深海声道（SOFAR Channel）中却会走出优美的弧线？1662 年，皮埃尔·德·费马（Pierre de Fermat）提出了一条贯通几何光学与变分法的最高法则——**费马最短时间原理（Fermat's Principle of Least Time）**：光从空间一点 $x_0$ 传播到另一点 $x$ 所沿着的真实几何光线轨迹，必使传播总耗时在所有邻近可容许路径中取驻值（局部极小值）。

让我们在空间开区域 $\Omega \subset \mathbb{R}^n$（在真实三维光学空间中 $n=3$，平面光学截面中 $n=2$）内将这一物理原理精确化。设真空光速为 $c_0$，非均匀各向同性透明介质在点 $x \in \Omega$ 处的局部光传播速率为 $c(x) > 0$。按照光学传统，引入无量纲**折射率场（Refractive Index）** $n(x) := \frac{c_0}{c(x)} > 0$。

> **【符号防混警示】**：在本节及涉及几何光学的物理模型中，遵照光学经典惯例，带自变量的函数记号 $n(x) \in C^\infty(\Omega; (0,\infty))$ 专指介质折射率（等价于重标度慢度场，即走过单位欧氏距离所需的光程时间），切勿与不带自变量的空间维数 $n \in \mathbb{N}_+$ 或区域边界 $\partial\Omega$ 上的单位外法向向量 $\boldsymbol{\nu}$ 混淆。

考虑连接起点 $x_0 \in \Omega$ 与任一目标点 $x \in \Omega$ 的光滑（或分片 $C^1$）参数曲线 $\gamma : [s_0, s_1] \to \Omega$，满足 $\gamma(s_0) = x_0$，$\gamma(s_1) = x$。光脉冲沿曲线微元 $d\ell = |\dot{\gamma}(s)|\,ds$ 行进所需的时间微元为 $dt = \frac{d\ell}{c(\gamma(s))} = \frac{1}{c_0} n(\gamma(s)) |\dot{\gamma}(s)|\,ds$。为隐去常数因子 $c_0$（即取光速单位制 $c_0 = 1$），定义曲线 $\gamma$ 的**光程泛函（Optical Path Length Functional）**为

$$J[\gamma] := \int_{s_0}^{s_1} n(\gamma(s))\, |\dot{\gamma}(s)|\, ds. \tag{3.1}$$

注意泛函 `(3.1)` 的被积函数对速度向量 $\dot{\gamma}$ 具有正齐次一次标度不变性，因而光程仅依赖于路径的几何轨迹而与参数化快慢无关。从物理上看，折射率 $n(x)$ 实质上是赋予区域 $\Omega$ 的一套**共形黎曼度量（Optical Conformal Metric）** $g_{\mathrm{opt}} = n(x)^2 (dx_1^2 + \cdots + dx_n^2)$，费马光线正是该光学黎曼流形 $(\Omega, g_{\mathrm{opt}})$ 上的**测地线（Geodesics）**！

现在，让我们把目光从“单根孤立光线”转向“从光源 $x_0$ 同时向四面八方涌出的光波前”。假设在 $t = 0$ 时刻点源 $x_0$ 发出一次瞬时闪光，定义点 $x \in \Omega$ 处的**首达光程函数（Eikonal / Optical Arrival-Time Function）**为所有连接 $x_0$ 到 $x$ 的路径光程的下确界：

$$u(x) := \inf_{\substack{\gamma \in C_{\mathrm{pw}}^1([0,1]; \Omega) \\ \gamma(0)=x_0,\ \gamma(1)=x}} \int_0^1 n(\gamma(s))\, |\dot{\gamma}(s)|\, ds. \tag{3.2}$$

在任意时刻 $t > 0$，光脉冲刚好抵达的空间点集构成水平超曲面 $\Sigma_t := \{x \in \Omega : u(x) = t\}$，称为**等相波前（Wavefront）**。我们要追问的核心问题是：这个由全局变分极小值定义出来的标量场 $u(x)$，在局部满足怎样的偏微分方程？

事实上，在严格证明变分推导之前，我们还可以从第 7 章波动光学的**高频几何光学极限（WKB 渐近展开）**一眼窥见端倪。光波在非均匀介质中服从标量波动方程 $\partial_t^2 \psi - \frac{1}{n(x)^2}\Delta \psi = 0$（已取 $c_0 = 1$）。当光波长极短、角频率 $\omega \to +\infty$ 时，代入快速振荡波包试探解（WKB Ansatz）

$$\psi(x, t) = A(x)\, e^{i\omega (u(x) - t)},$$

其中实函数 $u(x)$ 为空间相位（程函），$A(x)$ 为缓变振幅。直接求导计算：

$$\partial_t^2 \psi = -\omega^2 A e^{i\omega(u - t)}, \qquad \Delta \psi = \left( -\omega^2 |\nabla u|^2 A + i\omega (2\nabla u \cdot \nabla A + A \Delta u) + \Delta A \right) e^{i\omega(u - t)}.$$

将其代入波动方程并按大参数 $\omega$ 的幂次整理，最高阶 $O(\omega^2)$ 主导项的系数必须恒等于零！消去非零振幅 $A(x)$，瞬间涌现出几何光学的基石——**程函方程（Eikonal Equation，“Eikonal”源自希腊语 $\varepsilon\iota\kappa\omega\nu$，意为“图像”）**：

$$|\nabla u(x)|^2 = n(x)^2 \qquad \Longleftrightarrow \qquad |\nabla u(x)| = n(x). \tag{3.3}$$

### 3.1.2 惠更斯次波包络与各向异性极线对偶几何

早在 1678 年，克里斯蒂安·惠更斯（Christiaan Huygens）在《论光》（*Traité de la Lumière*）中提出了一个比代数求导直观百倍的几何演化图像——**惠更斯包络原理（Huygens' Envelope Principle）**：当前时刻 $t$ 波前 $\Sigma_t$ 上的每一点 $x$，都可视为激发下一时刻波动的次级点波源；经过无穷小时间 $\Delta t > 0$ 后，从 $\Sigma_t$ 各点发出的无穷小局部次波面（Elementary Wavelets）的**外公切包络面（Envelope）**，精确构成了下一时刻的宏观波前 $\Sigma_{t+\Delta t}$。

让我们用透明的微积分与凸几何语言，将费马原理 `(3.2)`、程函方程 `(3.3)` 与惠更斯包络原理彻底融为一炉。

**定义 3.1（等相波前与局部惠更斯速度指示球）**
设 $u \in C^1(\Omega)$ 且梯度处处非零 $\nabla u(x) \neq \mathbf{0}$。对任意 $t > 0$，水平集 $\Sigma_t = \{x \in \Omega : u(x) = t\}$ 构成光滑 $(n-1)$ 维超曲面，称为时刻 $t$ 的**几何波前**。在各向同性折射率 $n(x)$ 介质中，点 $x \in \Omega$ 处的**局部惠更斯速度球**定义为切空间 $T_x\Omega \cong \mathbb{R}^n$ 中的闭欧氏球：

$$\mathcal{B}_x := \left\{ \mathbf{v} \in \mathbb{R}^n : |\mathbf{v}| \le \frac{1}{n(x)} \right\},$$

其边界球面 $\partial\mathcal{B}_x = \{ \mathbf{v} : n(x)|\mathbf{v}| = 1 \}$ 表示点源 $x$ 在单位时间内向外辐射的无穷小次波前（光速指示面）。

**定理 3.1（费马极值原理、惠更斯包络与程函方程等价定理）**
设折射率 $n \in C^1(\Omega; (0, \infty))$，且首达光程函数 $u(x)$（由式 `(3.2)` 定义）在某开子集 $U \subset \Omega \setminus \{x_0\}$ 内属于 $C^2(U)$。则：
1. **程函偏微分方程**：$u(x)$ 在 $U$ 内严格满足程函方程 $|\nabla u(x)| = n(x)$；
2. **波前—光线正交性**：若极值光线 $\gamma$ 在 $U$ 内以欧氏弧长 $\sigma$ 参数化（即 $|\frac{d\gamma}{d\sigma}| = 1$），则光线切方向处处指向波前法向梯度方向：

$$\frac{d\gamma}{d\sigma} = \frac{\nabla u(\gamma(\sigma))}{|\nabla u(\gamma(\sigma))|} = \frac{\nabla u(\gamma(\sigma))}{n(\gamma(\sigma))};$$

3. **光线弯曲欧拉–拉格朗日方程**：极值光线 $\gamma(\sigma)$ 满足二阶常微分方程

$$\frac{d}{d\sigma}\left( n(\gamma(\sigma)) \frac{d\gamma}{d\sigma} \right) = \nabla n(\gamma(\sigma)). \tag{3.4}$$

特别地，光线总是朝着折射率更高（光速更慢）的一侧弯曲！

**【证明几何策略 / 标度直觉】**
为什么全局下确界 $u(x)$ 局部一求导就会变成 $|\nabla u| = n(x)$？核心桥梁在于**局部动态规划（即惠更斯次波竞赛）**：站在当前波前点 $x$ 处，任何方向的微位移 $x + \varepsilon \mathbf{v}$（其中 $\mathbf{v} \in \partial\mathcal{B}_x$ 落在单位局部速度球面上，光程耗费恰好为 $\varepsilon$）所抵达的新位置，其真实首达光程 $u(x + \varepsilon\mathbf{v})$ 绝不可能超过“先花 $u(x)$ 走到 $x$、再花 $\varepsilon$ 直走 $\varepsilon\mathbf{v}$”的接力耗时 $u(x) + \varepsilon$！这给出所有方向上的单侧上界 $\nabla u(x)\cdot\mathbf{v} \le 1$；而唯有真实极值光线穿出的那个**最优相切方向 $\mathbf{v}_*$** 实现了零损耗接力，取到等号 $\nabla u(x)\cdot\mathbf{v}_* = 1$。在欧氏球面上，线性泛函 $\mathbf{v} \mapsto \nabla u \cdot \mathbf{v}$ 的最大值点正是梯度自身的方向——柯西–施瓦茨不等式取等条件瞬间同时锁死了 $|\nabla u| = n(x)$ 与光线正交性！

**证明**：
**第一步（任意试探方向的上界：次可加性）**。任取 $x \in U$ 及单位速度球面上的向量 $\mathbf{v} \in \partial\mathcal{B}_x$（满足 $|\mathbf{v}| = \frac{1}{n(x)}$）。当 $\varepsilon > 0$ 充分小时，考虑从 $x$ 到 $x + \varepsilon\mathbf{v}$ 的直线段 $\eta(s) = x + s\mathbf{v}$，$s \in [0, \varepsilon]$。由式 `(3.2)` 首达光程的下确界定义，将任意一条从 $x_0$ 到 $x$ 的近优路径与直线段 $\eta$ 拼接，立即得到三角不等式：

$$u(x + \varepsilon\mathbf{v}) \le u(x) + \int_0^\varepsilon n(x + s\mathbf{v}) |\mathbf{v}|\, ds.$$

移项除以 $\varepsilon$ 并令 $\varepsilon \downarrow 0$，利用 $u \in C^1(U)$ 及 $n$ 的连续性，得

$$\nabla u(x) \cdot \mathbf{v} \le n(x)|\mathbf{v}| = 1 \qquad (\forall\, \mathbf{v} \in \partial\mathcal{B}_x).$$

特别地，若 $\nabla u(x) \neq \mathbf{0}$，代入与梯度同向的向量 $\mathbf{v} = \frac{\nabla u(x)}{n(x)|\nabla u(x)|} \in \partial\mathcal{B}_x$，立即推出 $|\nabla u(x)| \le n(x)$。

**第二步（沿真实极值光线的等号与正交性）**。设 $\gamma$ 是抵达点 $x = \gamma(\sigma_0)$ 的一条极值光线（以弧长 $\sigma$ 参数化，$|\frac{d\gamma}{d\sigma}| = 1$）。由费马最优路径的子段最优性（若某子段非最优，替换该子段即可严格缩短全路径光程），对充分小的 $\Delta\sigma > 0$ 必有恒等式：

$$u(\gamma(\sigma_0)) - u(\gamma(\sigma_0 - \Delta\sigma)) = \int_{\sigma_0 - \Delta\sigma}^{\sigma_0} n(\gamma(\sigma))\, d\sigma.$$

两端同除以 $\Delta\sigma$ 并令 $\Delta\sigma \downarrow 0$，左侧由链式法则收敛于 $\nabla u(x) \cdot \frac{d\gamma}{d\sigma}(\sigma_0)$，右侧收敛于 $n(x)$。结合柯西–施瓦茨不等式与第一步已证的 $|\nabla u(x)| \le n(x)$，我们得到夹逼链：

$$n(x) = \nabla u(x) \cdot \frac{d\gamma}{d\sigma}(\sigma_0) \le |\nabla u(x)| \cdot \left|\frac{d\gamma}{d\sigma}(\sigma_0)\right| = |\nabla u(x)| \le n(x)!$$

上述不等式链处处取等号！由柯西–施瓦茨不等式取等的充要条件，必有 $|\nabla u(x)| = n(x)$（证毕性质 1），且单位切向量 $\frac{d\gamma}{d\sigma}(\sigma_0)$ 必与 $\nabla u(x)$ 正向共线，即 $\frac{d\gamma}{d\sigma} = \frac{\nabla u(\gamma)}{n(\gamma)}$（证毕性质 2）。由于 $\nabla u(x)$ 正交于等相面 $\Sigma_{u(x)}$ 的一切切向量，几何光线在各向同性介质中严格正交于波前！

**第三步（导出光线弯曲方程）**。由性质 2 知 $n(\gamma(\sigma))\frac{d\gamma}{d\sigma} = \nabla u(\gamma(\sigma))$。因 $u \in C^2(U)$，对弧长 $\sigma$ 求导并利用 Hessian 矩阵对称性 $\partial_{x_j}\partial_{x_i} u = \partial_{x_i}\partial_{x_j} u$，计算第 $i$ 个分量：

$$\frac{d}{d\sigma}\left( n(\gamma) \frac{d\gamma_i}{d\sigma} \right) = \sum_{j=1}^n \big(\partial_{x_j}\partial_{x_i} u(\gamma)\big) \frac{d\gamma_j}{d\sigma} = \sum_{j=1}^n \big(\partial_{x_i}\partial_{x_j} u(\gamma)\big) \frac{\partial_{x_j} u(\gamma)}{n(\gamma)} = \frac{1}{2 n(\gamma)} \partial_{x_i}\left( |\nabla u|^2 \right)(\gamma).$$

最后将程函方程 $|\nabla u|^2 = n^2$ 代入右端：$\frac{1}{2n}\partial_{x_i}(n^2) = \partial_{x_i} n(\gamma)$，即得向量方程 `(3.4)`。证毕。 $\blacksquare$

> **【物理洞察：海市蜃楼与斯涅尔折射定律的一行破译】**
> 观察光线方程 `(3.4)`：设夏日柏油路面上方折射率仅随高度 $x_n$ 递增（热空气贴地密度低，$n(x_n)$ 下小上大，故 $\nabla n = (0, \dots, 0, n'(x_n))$ 竖直向上）。此时方程 `(3.4)` 的水平分量给出 $\frac{d}{d\sigma}(n(x_n) \frac{d\gamma_1}{d\sigma}) = 0$，即 $n(x_n)\cos\theta(\sigma) = \text{const}$（其中 $\theta$ 为光线与水平面的倾角）——这正是连续分层介质中的**斯涅尔定律（Snell's Law）**！而竖直分量给出 $\frac{d}{d\sigma}(n \frac{d\gamma_n}{d\sigma}) = n'(x_n) > 0$，迫使向下斜射的太阳光线在触地前平滑转弯向上翘起射入人眼，大脑按直线反推视线，便在地面下方看到了天空的虚像！

更进一步，如果光进入**双折射晶体（如冰洲石 Calcite）**，或者森林山火在强风与陡坡上蔓延，介质就变成了**各向异性（Anisotropic）**的：点 $x$ 在单位时间内发出的局部次波面 $\partial\mathcal{W}_x = \{\mathbf{v} \in \mathbb{R}^n : \| \mathbf{v} \|_{F_x} = 1\}$ 不再是正圆球面，而是一个椭球面甚至偏心凸曲面（Finsler 度量单位球）！此时定理 3.1 第一步中的极值竞赛变为在一般严格凸曲面 $\partial\mathcal{W}_x$ 上极大化线性函数 $\mathbf{v} \mapsto p \cdot \mathbf{v}$（记波法向慢度向量 $p := \nabla u(x)$）：

$$\sup_{\|\mathbf{v}\|_{F_x} = 1} (p \cdot \mathbf{v}) = 1 \qquad \Longleftrightarrow \qquad \| \nabla u(x) \|_{F_x^*} = 1, \tag{3.5}$$

其中 $\|\cdot\|_{F_x^*}$ 是切范数 $\|\cdot\|_{F_x}$ 的**对偶范数（Dual Norm）**。看看此时极值切触点 $\mathbf{v}_* \in \partial\mathcal{W}_x$ 的几何位置吧：在凸曲面 $\partial\mathcal{W}_x$ 上使 $p \cdot \mathbf{v}$ 达到最大值的点 $\mathbf{v}_*$，其支撑切超平面的外法向才平行于 $p = \nabla u(x)$！由于椭球面切平面的法向并不指向椭球中心，**在各向异性介质中，承载能量的真实光线速度方向 $\mathbf{v}_*$ 与等相波前 $\Sigma_t$ 不再正交**，而是满足极点–极线对偶关系 $p \cdot \mathbf{v}_* = 1$！这一看似微小的“波法向 $p$（余切向量）与光线速度 $\mathbf{v}$（切向量）分家”现象，正是通向下一节射丛与余切丛几何的第一把金钥匙。

![图 3.1：非均匀介质费马光线弯曲与各向同性/各向异性惠更斯次波包络对比](./img/fig_3_1.png)

*图 3.1：费马最短光程光线与惠更斯次波包络的几何对偶。(a) 在近地面折射率 $n(x_2)$ 随高度递增的介质中，费马光线向高折射率侧平滑上弯，球形惠更斯次波 $\partial\mathcal{B}_x$ 的外公切包络推进宏观波前 $\Sigma_{t+\Delta t}$，光线处处正交于等相面；(b) 在各向异性双折射介质中，局部惠更斯速度指示面变为椭球 $\partial\mathcal{W}_x$，极值切触条件 $p \cdot \mathbf{v}_* = 1$ 导致承载能量的真实光线速度 $\mathbf{v}_*$（切向量）偏离波前法向动量 $p = \nabla u$（余切向量）。*

---

## 3.2 一阶射丛 $J^1(\mathbb{R}^n)$、接触结构与 Monge 特征锥

### 3.2.1 升维破局：从函数图像空间到 $(2n+1)$ 维接触流形

现在回到一般完全非线性一阶偏微分方程：

$$F(x, u, \nabla u) = 0, \qquad x = (x_1, \dots, x_n) \in \Omega \subset \mathbb{R}^n. \tag{3.6}$$

让我们用几何显微镜对比第 2 章与本章的根本分野。在 $(n+1)$ 维底图像空间 $\mathbb{R}^n_x \times \mathbb{R}_u$ 中，过固定点 $(x_0, u_0)$ 且斜率为 $p = (p_1, \dots, p_n) \in \mathbb{R}^n$ 的非竖直切超平面 $\Pi_{(x_0, u_0)}(p)$ 由线性方程给出：

$$u - u_0 = p \cdot (x - x_0) = \sum_{i=1}^n p_i (x_i - x_{0,i}),$$

其无穷小位移形式为 $du = p \cdot dx$，超平面法向量为 $(p, -1) \in \mathbb{R}^{n+1}$。

- 当方程是**拟线性**的 $\mathbf{a}(x_0, u_0) \cdot p - c(x_0, u_0) = 0$ 时，它可以写成内积 $(\mathbf{a}(x_0, u_0),\, c(x_0, u_0)) \cdot (p, -1) = 0$。这意味着：无论斜率 $p$ 怎么变，所有满足方程的可容许切超平面 $\Pi_{(x_0, u_0)}(p)$ **全都包含同一根固定直线**——即由特征向量 $\mathbf{V} = (\mathbf{a}, c)$ 张成的直线！它们就像一本书绕着固定书脊 $\mathbf{V}$ 翻动的书页。
- 然而，当方程是**完全非线性**的（例如程函方程 $|p|^2 = n(x_0)^2$，或抛物面型方程 $p_n = \frac{1}{2}(p_1^2 + \cdots + p_{n-1}^2)$）时，满足 $F(x_0, u_0, p) = 0$ 的法向量 $(p, -1)$ 不再落在一个平面内，对应的切超平面族 $\Pi_{(x_0, u_0)}(p)$ 不再共有一根公共书脊直线，而是在切空间 $T_{(x_0, u_0)}\mathbb{R}^{n+1}$ 中围绕原点旋转滚动，包络出一座圆锥面！

既然在 $(x, u)$ 空间里同一点汇聚了无穷多个斜率 $p$，强行把它们挤压在同一个点 $(x_0, u_0)$ 上必然导致多值混叠。索菲斯·李（Sophus Lie）提出了现代微分几何中最具革命性的解耦思想：**把无穷小切平面元素 $(x, u, p)$ 本身看作新空间里的一个点！**

**定义 3.2（一阶射丛 $J^1(\mathbb{R}^n)$ 与标准接触结构）**
$\mathbb{R}^n$ 上实值函数的**一阶射空间（1-Jet Space / 1-Jet Bundle）**定义为 $(2n+1)$ 维光滑流形

$$J^1(\mathbb{R}^n) := \mathbb{R}^n_x \times \mathbb{R}_u \times \mathbb{R}^n_p = \left\{ (x, u, p) : x \in \mathbb{R}^n,\ u \in \mathbb{R},\ p \in \mathbb{R}^n \right\}.$$

流形 $J^1(\mathbb{R}^n)$ 上天然携带一个全局处处非零的光滑微分 1-形式——**Cartan–Darboux 标准接触 1-形式（Standard Contact 1-Form）**：

$$\alpha := du - p \cdot dx = du - \sum_{i=1}^n p_i\, dx_i. \tag{3.7}$$

在每一点 $z = (x, u, p) \in J^1(\mathbb{R}^n)$ 处，$\alpha_z$ 的零空间在 $(2n+1)$ 维切空间中切出一个 $2n$ 维超平面

$$\mathcal{C}_z := \ker \alpha_z = \left\{ (\delta x, \delta u, \delta p) \in T_z J^1(\mathbb{R}^n) : \delta u = \sum_{i=1}^n p_i\, \delta x_i \right\},$$

光滑超平面场 $\mathcal{C} = \{\mathcal{C}_z\}_{z \in J^1(\mathbb{R}^n)}$ 称为 $J^1(\mathbb{R}^n)$ 上的**标准接触分布（Contact Distribution）**。

为什么要给 $\alpha = du - p\cdot dx = 0$ 起名为“接触条件”？请看它的几何含义：在点 $(x, u, p)$ 处，切向量 $(\delta x, \delta u, \delta p)$ 允许斜率坐标 $\delta p$ 任意自由变化，但强制高度变化 $\delta u$ 与水平位移 $\delta x$ 的比值精确等于当前点所记录的斜率坐标 $p$！换句话说，如果你在三维射空间 $J^1(\mathbb{R}) = \mathbb{R}^3(x, u, p)$ 中沿 $p$ 轴方向行走，接触平面 $\ker(du - p\,dx)$ 会随着坐标 $p$ 的增大而像螺旋桨叶片一样不停地倾斜扭转！

这种“随坐标 $p$ 扭转”的几何特性带来了一个惊人的拓扑后果——接触超平面场 $\mathcal{C}$ 是**最大程度不可积（Maximally Non-integrable）**的：在 $J^1(\mathbb{R}^n)$ 中，绝对不存在任何一张 $2n$ 维超曲面能处处与接触平面场 $\mathcal{C}$ 相切！

**命题 3.1（接触分布的最大不可积性与积分流形维数上限）**
设 $\alpha = du - \sum_{i=1}^n p_i\,dx_i$ 为 $J^1(\mathbb{R}^n)$ 上的标准接触 1-形式。则：
1. 其外微分 2-形式为

$$d\alpha = \sum_{i=1}^n dx_i \wedge dp_i, \tag{3.8}$$

且 $(2n+1)$-形式 $\alpha \wedge (d\alpha)^n = n!\, du \wedge (dx_1 \wedge dp_1) \wedge \cdots \wedge (dx_n \wedge dp_n)$ 在 $J^1(\mathbb{R}^n)$ 上处处非零（即 $\alpha$ 是严格意义下的接触形式，且 $d\alpha|_{\mathcal{C}_z}$ 在每个 $2n$ 维接触超平面 $\mathcal{C}_z$ 上都是非退化辛双线性形式）；
2. 任何处处相切于接触分布 $\mathcal{C}$ 的光滑浸入子流形 $\mathcal{N} \subset J^1(\mathbb{R}^n)$（即满足拉回形式 $\alpha|_{\mathcal{N}} = 0$），其维数必满足

$$\dim \mathcal{N} \le n.$$

**证明**：
1. 利用第 1 章 §1.2（外微分运算律与 $d^2 = 0$），直接对 $\alpha = du - \sum_{i=1}^n p_i\,dx_i$ 求外微分：因 $d(du) = 0$ 且 $d(p_i\,dx_i) = dp_i \wedge dx_i = -dx_i \wedge dp_i$，立即得到 $d\alpha = \sum_{i=1}^n dx_i \wedge dp_i$。进一步计算 $n$ 重外积 $(d\alpha)^n$：由于不同指标的 2-形式 $\omega_i := dx_i \wedge dp_i$ 两两可交换（$\omega_i \wedge \omega_j = \omega_j \wedge \omega_i$）且 $\omega_i \wedge \omega_i = 0$，展开多项式仅保留全排列项，得 $(d\alpha)^n = n!\, \omega_1 \wedge \cdots \wedge \omega_n$。再左楔乘 $\alpha = du - p\cdot dx$，其中 $p_i\,dx_i$ 与已含 $dx_i$ 的项外积归零，故 $\alpha \wedge (d\alpha)^n = n!\, du \wedge \omega_1 \wedge \cdots \wedge \omega_n \neq 0$。这同时表明在切子空间 $\mathcal{C}_z = \operatorname{span}\{\partial_{x_i} + p_i\partial_u,\, \partial_{p_i}\}_{i=1}^n$ 上，$d\alpha|_{\mathcal{C}_z}$ 的矩阵具有标准非退化反对称块结构。
2. 设子流形 $\iota: \mathcal{N} \hookrightarrow J^1(\mathbb{R}^n)$ 满足 $\iota^*\alpha = 0$。两边再次取外微分并利用拉回与外微分可交换性 $\iota^*(d\alpha) = d(\iota^*\alpha)$，必有

$$\iota^*(d\alpha) = 0!$$

这意味着在任一点 $z \in \mathcal{N}$ 处，切子空间 $T_z\mathcal{N}$ 不仅落在 $2n$ 维空间 $\mathcal{C}_z$ 内，而且非退化反对称双线性形式 $\Omega_z := d\alpha|_{\mathcal{C}_z}$ 限制在 $T_z\mathcal{N} \times T_z\mathcal{N}$ 上恒等于零（即 $T_z\mathcal{N}$ 是辛向量空间 $(\mathcal{C}_z, \Omega_z)$ 的**各向同性子空间 Isotropic Subspace**）。在线性代数中，设 $T_z\mathcal{N}$ 的正交辛补为 $(T_z\mathcal{N})^{\perp_\Omega} := \{v \in \mathcal{C}_z : \Omega_z(v, w) = 0,\ \forall w \in T_z\mathcal{N}\}$。由于 $\Omega_z$ 在 $2n$ 维空间 $\mathcal{C}_z$ 上非退化，秩-零化度定理给出 $\dim T_z\mathcal{N} + \dim (T_z\mathcal{N})^{\perp_\Omega} = 2n$；而 $\iota^*(d\alpha) = 0$ 等价于 $T_z\mathcal{N} \subset (T_z\mathcal{N})^{\perp_\Omega}$，从而 $2\dim T_z\mathcal{N} \le 2n$，即 $\dim \mathcal{N} \le n$。证毕。 $\blacksquare$

命题 3.1 揭示了一个美妙绝伦的刚性事实：在 $(2n+1)$ 维射丛 $J^1(\mathbb{R}^n)$ 中，能够贴合接触平面的最大积分流形恰好是 **$n$ 维**的！这不多不少，正好等于底空间 $\mathbb{R}^n$ 的维数！

**定义 3.3（1-射截面升腾与 Legendre 子流形）**
1. 给定开集 $\Omega \subset \mathbb{R}^n$ 上的经典光滑函数 $u \in C^2(\Omega)$，映射

$$j^1 u : \Omega \to J^1(\mathbb{R}^n), \qquad x \longmapsto (x,\, u(x),\, \nabla u(x))$$

的像集 $\mathcal{L}_u := j^1 u(\Omega)$ 是 $J^1(\mathbb{R}^n)$ 中的光滑 $n$ 维子流形，称为函数 $u$ 的**一阶射图像（1-Jet Graph）**。显然在其上有 $(j^1 u)^*\alpha = du(x) - \nabla u(x)\cdot dx \equiv 0$。
2. 更一般地，$J^1(\mathbb{R}^n)$ 中任何满足接触条件 $\alpha|_{\mathcal{L}} = 0$ 的**极大维数（即 $n$ 维）光滑浸入子流形** $\mathcal{L} \subset J^1(\mathbb{R}^n)$，统称为 **Legendre 子流形（Legendrian Submanifold）**。

> **【几何透视：Arnold 如何用 Legendre 子流形拯救“死掉”的经典解？】**
> 传统微积分偏执地要求解必须是单值函数 $u = u(x)$，这就好比强迫 $J^1(\mathbb{R}^n)$ 中的 $n$ 维子流形 $\mathcal{L}$ 向底空间 $\mathbb{R}^n_x$ 投影时处处不能折叠。一旦波前汇聚、特征线交叉，$\mathcal{L}$ 在射空间中优雅地竖起转弯，投影映射 $(x, u, p) \mapsto x$ 的雅可比行列式变为零，单值函数 $u(x)$ 瞬间崩溃（导数爆破或多值翻折）！但在 Arnold 的接触几何视野里：**高维空间 $J^1(\mathbb{R}^n)$ 中的 $n$ 维 Legendre 子流形 $\mathcal{L}$ 依然无限光滑、完美无瑕！** 偏微分方程 $F(x, u, p) = 0$ 在 $J^1(\mathbb{R}^n)$ 中切出一张 $2n$ 维光滑超曲面 $\mathcal{E}_F := \{F(x, u, p) = 0\}$，**“求解一阶偏微分方程”的几何本质，就是在 $2n$ 维方程流形 $\mathcal{E}_F$ 内部寻找一张 $n$ 维 Legendre 子流形 $\mathcal{L} \subset \mathcal{E}_F$！**

![图 3.2：一阶射丛 $J^1(\mathbb{R})$ 接触平面螺旋场与 Legendre 子流形升腾几何](./img/fig_3_2.png)

*图 3.2：一阶射空间 $J^1(\mathbb{R})$ 的接触平面场扭转结构与奇异波前的光滑升腾消解。标准接触 1-形式 $\alpha = du - p\,dx$ 的零空间平面 $\mathcal{C}_z = \ker(du - p\,dx)$ 随斜率坐标 $p$ 变化而螺旋扭转；一维波前即使在 $(x, u)$ 图像平面中折叠产生半三次尖点奇点，升腾至三维接触流形 $J^1(\mathbb{R})$ 后仍舒展为处处切于接触平面、切向量永不归零的光滑 Legendre 曲线 $\mathcal{L} \subset J^1(\mathbb{R})$（其在 $(x, p)$ 平面上投影为光滑抛物折叠曲线）。*

### 3.2.2 对偶切超平面包络与 Monge 特征锥

为了把高维射空间 $\mathcal{E}_F \subset J^1(\mathbb{R}^n)$ 中的几何图像拉回熟悉的 $(n+1)$ 维图像空间 $\mathbb{R}^n_x \times \mathbb{R}_u$ 加以直观凝视，法国几何学之父加斯帕尔·蒙日（Gaspard Monge，1807）研究了固定点 $(x_0, u_0)$ 处满足方程 $F(x_0, u_0, p) = 0$ 的全体接触超平面在切空间 $T_{(x_0, u_0)}\mathbb{R}^{n+1}$ 中包络出的几何图形。

设在点 $(x_0, u_0)$ 处，方程 $F(x_0, u_0, p) = 0$ 对动量/斜率变量 $p$ 非退化，即梯度 $\nabla_p F(x_0, u_0, p) \neq \mathbf{0}$。此时可容许斜率集

$$S_{(x_0, u_0)} := \left\{ p \in \mathbb{R}^n : F(x_0, u_0, p) = 0 \right\}$$

是 $\mathbb{R}^n_p$ 中的一张光滑 $(n-1)$ 维超曲面。对每一个 $p \in S_{(x_0, u_0)}$，它在切空间 $T_{(x_0, u_0)}\mathbb{R}^{n+1} = \{(\Delta x, \Delta u) \in \mathbb{R}^n \times \mathbb{R}\}$ 中对应一张过原点的 $n$ 维线性切超平面 $\Pi(p) := \{ (\Delta x, \Delta u) : \Delta u - p \cdot \Delta x = 0 \}$。当参数 $p$ 跑遍 $(n-1)$ 维曲面 $S_{(x_0, u_0)}$ 时，这族超平面包络出的锥面就是著名的 **Monge 特征锥（Monge Cone）**！

**命题 3.2（Monge 特征锥包络方程与母线方向公式）**
设 $F(x_0, u_0, \cdot) \in C^1(\mathbb{R}^n)$ 在零点集 $S_{(x_0, u_0)}$ 上满足 $\nabla_p F(x_0, u_0, p) \neq \mathbf{0}$。则切超平面族 $\{\Pi(p) : p \in S_{(x_0, u_0)}\}$ 在切空间 $T_{(x_0, u_0)}\mathbb{R}^{n+1}$ 中的包络锥面 $\mathcal{K}_{(x_0, u_0)}$ 由如下参数化方程组确定（其中 $\lambda \in \mathbb{R}$ 为沿锥母线的齐次标度参数）：

$$\begin{cases}
\Delta x = \lambda\, \nabla_p F(x_0, u_0, p), \\[4pt]
\Delta u = \lambda\, p \cdot \nabla_p F(x_0, u_0, p), \\[4pt]
F(x_0, u_0, p) = 0.
\end{cases} \tag{3.9}$$

换言之，对每一个满足方程的斜率 $p \in S_{(x_0, u_0)}$，切超平面 $\Pi(p)$ 沿着**特征母线方向向量**

$$\mathbf{v}_{\mathrm{Monge}}(p) := \big( \nabla_p F(x_0, u_0, p), \; p \cdot \nabla_p F(x_0, u_0, p) \big) \in \mathbb{R}^n \times \mathbb{R}$$

与 Monge 锥 $\mathcal{K}_{(x_0, u_0)}$ 相切！因此，光滑曲面 $u = u(x)$ 是一阶非线性方程 $F(x, u, \nabla u) = 0$ 的经典解，几何上当且仅当在每一点 $(x_0, u_0) = (x_0, u(x_0))$ 处，解曲面的切超平面与该点处的 Monge 特征锥 $\mathcal{K}_{(x_0, u_0)}$ 沿着某一条母线相切。

**证明**：
按照经典微分几何包络面的定义，点 $(\Delta x, \Delta u) \in T_{(x_0, u_0)}\mathbb{R}^{n+1}$ 落在超平面族 $G(\Delta x, \Delta u; p) := \Delta u - p \cdot \Delta x = 0$（约束在流形 $F(x_0, u_0, p) = 0$ 上）的包络面上，当且仅当它本身位于超平面 $\Pi(p)$ 上（即 $\Delta u = p \cdot \Delta x$），且对曲面 $S_{(x_0, u_0)}$ 上过点 $p$ 的**任意切向量** $\delta p \in T_p S_{(x_0, u_0)}$，无穷小邻近超平面的一阶变分为零：

$$\nabla_p G(\Delta x, \Delta u; p) \cdot \delta p = -\Delta x \cdot \delta p = 0 \qquad \big(\forall\, \delta p \text{ 满足 } \nabla_p F(x_0, u_0, p) \cdot \delta p = 0\big).$$

由于 $\nabla_p F(x_0, u_0, p) \neq \mathbf{0}$，超平面 $T_p S_{(x_0, u_0)} = [\nabla_p F(x_0, u_0, p)]^\perp$ 的法空间是一维的。上述正交蕴含关系 $[\nabla_p F]^\perp \subset [\Delta x]^\perp$ 成立当且仅当存在实数 Lagrange 乘子 $\lambda \in \mathbb{R}$，使得

$$\Delta x = \lambda\, \nabla_p F(x_0, u_0, p).$$

将其代回接触超平面方程 $\Delta u = p \cdot \Delta x$，立即得出 $\Delta u = \lambda\, p \cdot \nabla_p F(x_0, u_0, p)$，从而完整导出包络锥参数方程 `(3.9)`。反过来，若光滑解 $u(x)$ 在 $x_0$ 处梯度为 $p_0 = \nabla u(x_0) \in S_{(x_0, u_0)}$，则其切超平面恰为 $\Pi(p_0)$，必包含母线 $\lambda \mathbf{v}_{\mathrm{Monge}}(p_0) \subset \mathcal{K}_{(x_0, u_0)}$ 并沿该母线与 $\mathcal{K}_{(x_0, u_0)}$ 内切。证毕。 $\blacksquare$

让我们用两个鲜明实例来检验公式 `(3.9)` 的威力：
1. **退化检验（重逢第 2 章拟线性方程）**：取 $F(x, u, p) = \mathbf{a}(x, u) \cdot p - c(x, u) = 0$。则 $\nabla_p F = \mathbf{a}(x_0, u_0)$ 与 $p$ 无关，且在 $F=0$ 上 $p \cdot \nabla_p F = \mathbf{a}(x_0, u_0) \cdot p = c(x_0, u_0)$ 也与 $p$ 无关！代入 `(3.9)` 得 $(\Delta x, \Delta u) = \lambda (\mathbf{a}(x_0, u_0), c(x_0, u_0))$——**整座圆锥彻底坍缩成了单独一根直线**！这就是为什么第 2 章不需要升入 $J^1(\mathbb{R}^n)$ 就能直接在 $(x, u)$ 空间看见单值特征向量场的原因：拟线性方程恰好是 Monge 锥开口角缩为零的极限退化特例！
2. **圆锥检验（几何光学程函方程）**：取二维程函方程 $F(x_1, x_2, u, p_1, p_2) = \frac{1}{2}(p_1^2 + p_2^2 - n(x_0)^2) = 0$。此时 $\nabla_p F = (p_1, p_2)$，且在 $F=0$ 上 $p \cdot \nabla_p F = p_1^2 + p_2^2 = n(x_0)^2$。代入 `(3.9)` 得 $\Delta x_1 = \lambda p_1$，$\Delta x_2 = \lambda p_2$，$\Delta u = \lambda n(x_0)^2$。消去参数 $(p_1, p_2)$ 与 $\lambda$：

$$(\Delta x_1)^2 + (\Delta x_2)^2 = \lambda^2 (p_1^2 + p_2^2) = \lambda^2 n(x_0)^2 = \frac{1}{n(x_0)^2} (\Delta u)^2!$$

在三维图像空间 $(\Delta x_1, \Delta x_2, \Delta u)$ 中，Monge 锥正是一座半顶角正切值为 $\frac{1}{n(x_0)} = c(x_0)$ 的**标准正圆光锥**！任何程函方程的解曲面在每一点都必须像一顶帐篷一样，以等于局部光速倒数 $n(x_0)$ 的倾角紧贴着当地的 Monge 光锥生长！

![图 3.3：拟线性单根特征轴 vs 完全非线性对偶切平面族包络出的 Monge 特征锥](./img/fig_3_3.png)

*图 3.3：拟线性方程与完全非线性方程在切空间中的对偶包络对比。(a) 拟线性方程对斜率 $p$ 呈线性约束，全体可容许切平面 $\Pi(p)$ 共有一根旋转轴，Monge 锥退化为单根特征直线 $\mathbf{V} = (\mathbf{a}, c)$；(b) 完全非线性程函方程 $|p| = n(x_0)$ 约束了一族单参数切平面，它们在切空间 $T_{(x_0, u_0)}\mathbb{R}^3$ 中滚动包络出非退化的 Monge 特征锥 $\mathcal{K}_{(x_0, u_0)}$，任一经典解在每一点必沿某条母线 $\mathbf{v}_{\mathrm{Monge}}(p_0) = (\nabla_p F, p_0\cdot\nabla_p F)$ 与当地 Monge 锥相切。*

---

## 3.3 特征带方程与辛几何：Hamilton–Jacobi 方程中的“波粒二象性”雏形

### 3.3.1 从接触外微分直接生长出 Charpit–Lagrange 特征带方程

在 `§3.2` 中，我们将求解一阶完全非线性方程 $F(x, u, \nabla u) = 0$ 彻底几何化为：**在 $(2n+1)$ 维射空间 $J^1(\mathbb{R}^n)$ 的 $2n$ 维方程超曲面 $\mathcal{E}_F = \{F(x, u, p) = 0\}$ 内，编织出一张满足接触条件 $\alpha|_{\mathcal{L}} = 0$ 的 $n$ 维 Legendre 子流形 $\mathcal{L}$。**

接下来的核心问题是：在 $2n$ 维流形 $\mathcal{E}_F$ 上，有没有一个像第 2 章那样天然存在的**一维特征向量场 $\mathbf{X}_F$**，使得只要把 $(n-1)$ 维初始数据沿着它的积分曲线推动，就能自动拉出一张 $n$ 维 Legendre 子流形？

在许多传统教材中，特征常微分方程组是通过对 $F(x, u(x), \nabla u(x)) = 0$ 强行求偏导、再硬凑二阶混合偏导数相等 $\partial_{x_i x_j}^2 u = \partial_{x_j x_i}^2 u$ 变魔术般消元拼凑出来的，初学者往往知其然而不知其所以然。现在，借助第 1 章 §1.2 的外微分工具与 `§3.2` 的接触形式 $\alpha = du - p\cdot dx$，我们可以在**完全不求任何二阶导数**的前提下，让特征向量场从接触几何本身水落石出地生长出来！

让我们在流形 $\mathcal{E}_F = \{F(x, u, p) = 0\}$ 上寻找一个切向量场

$$\mathbf{X}_F = \dot{x} \cdot \partial_x + \dot{u}\, \partial_u + \dot{p} \cdot \partial_p = \sum_{i=1}^n \dot{x}_i \frac{\partial}{\partial x_i} + \dot{u} \frac{\partial}{\partial u} + \sum_{i=1}^n \dot{p}_i \frac{\partial}{\partial p_i},$$

它必须同时满足两个纯粹的几何要求：
1. **自身位于接触分布内**：$\iota_{\mathbf{X}_F}\alpha = \alpha(\mathbf{X}_F) = \dot{u} - p \cdot \dot{x} = 0$，即 $\dot{u} = p \cdot \dot{x}$；
2. **沿着它的流动保持 $\mathcal{E}_F$ 上的接触分布不变**（从而把初始接触积分子流形推前成接触积分子流形）：即在切空间 $T\mathcal{E}_F \cap \ker\alpha$ 上，$\mathbf{X}_F$ 落在外微分 2-形式 $d\alpha$ 的退化核方向（特征方向）内！

我们来算一算这两个几何条件意味着什么。一方面，由式 `(3.8)` 知 $d\alpha = \sum_{i=1}^n dx_i \wedge dp_i$，将向量场 $\mathbf{X}_F$ 内乘进去，直接得到 1-形式：

$$\iota_{\mathbf{X}_F} d\alpha = \sum_{i=1}^n \big( dx_i(\mathbf{X}_F)\, dp_i - dp_i(\mathbf{X}_F)\, dx_i \big) = \dot{x} \cdot dp - \dot{p} \cdot dx.$$

另一方面，在超曲面 $\mathcal{E}_F = \{F = 0\}$ 上，函数 $F$ 恒为零，故其全微分 $dF$ 限制在 $T\mathcal{E}_F$ 上恒为零。我们将 $dF$ 中的 $du$ 用接触形式恒等式 $du = \alpha + p \cdot dx$ 替换：

$$dF = \nabla_x F \cdot dx + (\partial_u F)\, du + \nabla_p F \cdot dp = (\nabla_x F + p\, \partial_u F) \cdot dx + \nabla_p F \cdot dp + (\partial_u F)\, \alpha.$$

请凝视上面这两行 1-形式！在子空间 $T\mathcal{E}_F \cap \ker\alpha$（其上 $dF = 0$ 且 $\alpha = 0$）上，线性组合 $(\nabla_x F + p\,\partial_u F)\cdot dx + \nabla_p F \cdot dp$ **恒等于零**！因此，要使 $\iota_{\mathbf{X}_F} d\alpha$ 在 $T\mathcal{E}_F \cap \ker\alpha$ 上恒等于零，最自然（至多差一个非零重参数化标量因子）的选择就是令这两个 1-形式逐项相等：

$$\iota_{\mathbf{X}_F} d\alpha = dF - (\partial_u F)\, \alpha \qquad \Longleftrightarrow \qquad -\dot{p} \cdot dx + \dot{x} \cdot dp = (\nabla_x F + p\, \partial_u F) \cdot dx + \nabla_p F \cdot dp!$$

逐一比对独立余切基 $\{dx_1, \dots, dx_n, dp_1, \dots, dp_n\}$ 前的系数，连同接触条件 $\dot{u} = p \cdot \dot{x}$，著名的 $(2n+1)$ 维 **Charpit–Lagrange 特征带常微分方程组（Characteristic Strip Equations）** 便一字不差地跃然纸上：

$$\begin{cases}
\dfrac{dx}{ds} = \nabla_p F(x, u, p), \\[8pt]
\dfrac{du}{ds} = p \cdot \nabla_p F(x, u, p), \\[8pt]
\dfrac{dp}{ds} = -\nabla_x F(x, u, p) - p\, \partial_u F(x, u, p).
\end{cases} \tag{3.10}$$

> **【双重视角互证：经典光滑解的 Hessian 对称性检验】**
> 如果已知 $u \in C^2(\Omega)$ 是 $F(x, u(x), \nabla u(x)) = 0$ 的经典光滑解，沿着由 $\frac{dx}{ds} = \nabla_p F(x, u(x), \nabla u(x))$ 定义的底空间曲线 $x(s)$，其升腾轨迹 $p(s) := \nabla u(x(s))$ 是否真的满足式 `(3.10)` 第三式？让我们求一次导验证：对 $F(x, u(x), \nabla u(x)) = 0$ 关于 $x_k$ 求偏导，得
>
> $$\partial_{x_k} F + (\partial_u F)\, \partial_{x_k} u + \sum_{j=1}^n (\partial_{p_j} F)\, \partial_{x_k x_j}^2 u = 0.$$
>
> 利用 $C^2$ 函数 Hessian 矩阵 $D^2 u$ 的对称性 $\partial_{x_k x_j}^2 u = \partial_{x_j}(\partial_{x_k} u) = \partial_{x_j} p_k$，上式最后一项正好化为沿特征速度 $\dot{x}_j = \partial_{p_j} F$ 的方向导数 $\sum_{j=1}^n \dot{x}_j \partial_{x_j} p_k = \frac{dp_k}{ds}$！移项即得 $\frac{dp_k}{ds} = -\partial_{x_k} F - p_k \partial_u F$。可见，接触流形上外微分 $d^2 u = 0$（隐藏在 $d\alpha = dx \wedge dp$ 中）正是经典微积分二阶偏导可交换性 $D^2 u = (D^2 u)^\top$ 的无坐标几何化身！

同时请注意一个至关重要的守恒律：沿着特征带方程 `(3.10)` 的任意解曲线，计算函数 $F(x(s), u(s), p(s))$ 对参数 $s$ 的导数：

$$\begin{aligned}
\frac{d}{ds} F(x(s), u(s), p(s)) &= \nabla_x F \cdot \dot{x} + (\partial_u F)\, \dot{u} + \nabla_p F \cdot \dot{p} \\
&= \nabla_x F \cdot \nabla_p F + (\partial_u F)(p \cdot \nabla_p F) - \nabla_p F \cdot (\nabla_x F + p\, \partial_u F) \equiv 0!
\end{aligned}$$

这验证了向量场 $\mathbf{X}_F$ 确实处处相切于方程超曲面 $\mathcal{E}_F$：只要起点落在 $\mathcal{E}_F$ 上（即 $F(x(0), u(0), p(0)) = 0$），整条特征轨迹便永远被锁死在 $\mathcal{E}_F$ 上！

**定义 3.4（Charpit–Lagrange 特征带）**
常微分方程组 `(3.10)` 在射空间 $J^1(\mathbb{R}^n)$ 中满足 $F(x(s), u(s), p(s)) = 0$ 的每一条积分曲线 $s \mapsto (x(s), u(s), p(s))$ 称为方程 $F = 0$ 的一条**特征带（Characteristic Strip）**。在三维图像空间 $(x_1, x_2, u)$ 的几何想象中，它不仅是一条空间曲线 $(x(s), u(s))$，更是一条沿着该曲线串起一排无穷小接触切平面小叶片 $p(s)$ 的“扭转鳞片丝带”，且曲线在每一点的切向量 $(\dot{x}, \dot{u}) = (\nabla_p F, p\cdot\nabla_p F)$ 恰好是 `§3.2` 命题 3.2 中当地 Monge 特征锥的切母线！

现在，我们可以严格建立一阶完全非线性 Cauchy 问题的局部存在唯一性主定理。设 $\Gamma \subset \Omega$ 是一张光滑 $(n-1)$ 维初始超曲面，由开集 $U' \subset \mathbb{R}^{n-1}$ 上的光滑浸入 $y' = (y_1, \dots, y_{n-1}) \mapsto g(y') \in \Gamma$ 参数化，其上给定光滑初值函数 $u|_{\Gamma} = \varphi(y')$。

要在 $\Gamma$ 上启动特征带，我们首先需要把 $(n-1)$ 维底数据 $(g(y'), \varphi(y'))$ 升腾为射空间 $\mathcal{E}_F$ 中的一条 $(n-1)$ 维初始接触带 $\tilde{\Gamma}_0 = \{(g(y'), \varphi(y'), p_0(y'))\}$。初始斜率 $p_0(y') \in \mathbb{R}^n$ 必须同时满足 $n$ 个代数方程构成的**相容性与方程约束系统**：

$$\begin{cases}
p_0(y') \cdot \partial_{y_k} g(y') = \partial_{y_k} \varphi(y') \qquad (k = 1, \dots, n-1), \\[4pt]
F\big(g(y'),\, \varphi(y'),\, p_0(y')\big) = 0.
\end{cases} \tag{3.11a}$$

注意：前 $n-1$ 个线性方程锁死了 $p_0$ 在初值面 $\Gamma$ 切空间方向上的投影，而第 $n$ 个非线性方程 $F = 0$ 用来决定 $p_0$ 沿 $\Gamma$ 法向的分量！（例如对程函方程 $|\nabla u|^2 = n^2$，给定初始波前 $\Gamma$ 上 $u = 0$，则切向导数为零，$p_0 = \pm n(g(y')) \boldsymbol{\nu}(y')$ 恰有两个实根，分别对应向两侧法向传播的两束光波！）选定其中一个光滑解分支 $p_0(y')$ 后，为保证特征投影在 $\Gamma$ 附近可逆，要求在点 $y'_0 \in U'$ 处满足**非特征横截性条件（Non-characteristic Transversality Condition）**：

$$\det \Big[ \partial_{y_1} g(y'_0),\; \dots,\; \partial_{y_{n-1}} g(y'_0),\; \nabla_p F\big(g(y'_0), \varphi(y'_0), p_0(y'_0)\big) \Big] \neq 0, \tag{3.11b}$$

其几何意义一目了然：特征带的底空间投影初速度 $\dot{x}(0) = \nabla_p F$ 严格横截穿出初值超曲面 $\Gamma$，绝不贴着 $\Gamma$ 滑行！

**定理 3.2（完全非线性一阶 Cauchy 问题局部存在唯一性与接触闭合定理）**
设 $F \in C^2(J^1(\Omega))$，$g \in C^2(U'; \Omega)$，$\varphi \in C^2(U')$。假设在某点 $y'_0 \in U'$ 处给定了满足相容方程 `(3.11a)` 的初始斜率 $p_0(y'_0)$，且在该点满足非特征横截性条件 `(3.11b)`。则：
1. 在 $y'_0$ 的某小邻域 $V' \subset U'$ 上存在唯一确定的光滑初始斜率分支 $p_0 \in C^1(V'; \mathbb{R}^n)$ 满足 `(3.11a)`；
2. 由初始流形 $\tilde{\Gamma}_0 = \{(g(y'), \varphi(y'), p_0(y')) : y' \in V'\}$ 出发积分特征带方程组 `(3.10)` 所扫出的 $n$ 维流形 $\mathcal{L} = \{\Phi_s(g(y'), \varphi(y'), p_0(y')) : y' \in V',\ |s| < \varepsilon\}$ 是 $\mathcal{E}_F$ 内的光滑 **Legendre 子流形**（即 $\alpha|_{\mathcal{L}} \equiv 0$）；
3. 在点 $x_0 = g(y'_0)$ 的某小开邻域 $W \subset \Omega$ 内，底投影 $(y', s) \mapsto x(y', s)$ 是 $C^1$ 微分同胚，从而唯一确定了 Cauchy 问题 $F(x, u, \nabla u) = 0$、$u|_{\Gamma \cap W} = \varphi$（且 $\nabla u(x_0) = p_0(y'_0)$）的经典光滑解 $u \in C^2(W)$。

**【证明几何策略 / 核心难点透视】**
初学者最容易忽视的逻辑鸿沟在这里：把 $(n-1)$ 维初始带沿着特征 ODE 推出去，固然通过反函数定理得到了底空间函数 $u(x) := U(y'(x), s(x))$ 和向量场 $p(x) := P(y'(x), s(x))$，而且已知 $F(x, u(x), p(x)) \equiv 0$。**但凭什么保证推出来的独立坐标 $p(x)$ 真的恰好等于函数 $u(x)$ 的真实空间梯度 $\nabla u(x)$？！** 在纵向特征方向 $\partial_s$ 上，$\partial_s U = P \cdot \partial_s X$ 是特征方程自带的；但在横向初值参数方向 $\partial_{y_k}$ 上，随着 $s$ 演化，切带会不会扭歪脱节导致 $\partial_{y_k} U \neq P \cdot \partial_{y_k} X$？传统分析证明需要写满两页二阶导数交叉求导；而在接触几何视角下，这等价于检验拉回 1-形式 $\alpha|_{\mathcal{L}}$ 是否恒为零——利用 **Cartan 李导数魔术公式 $\mathcal{L}_{\mathbf{X}_F}\alpha = d(\iota_{\mathbf{X}_F}\alpha) + \iota_{\mathbf{X}_F}d\alpha$**，仅需 5 行一阶线性齐次 ODE 唯一性即可一剑封喉！

**证明**：
**第一步（隐函数定理确定光滑初始带与局部底空间坐标）**。记映射 $\mathcal{G}(y', p) := \big(p \cdot \partial_{y_1} g(y') - \partial_{y_1}\varphi(y'), \dots, p \cdot \partial_{y_{n-1}} g(y') - \partial_{y_{n-1}}\varphi(y'), F(g(y'), \varphi(y'), p)\big) \in \mathbb{R}^n$。其关于 $p$ 在 $(y'_0, p_0(y'_0))$ 处的 $n \times n$ 雅可比矩阵各行恰为 $\partial_{y_1} g^\top, \dots, \partial_{y_{n-1}} g^\top, (\nabla_p F)^\top$，其行列式由非特征条件 `(3.11b)` 非零！故由隐函数定理，在 $y'_0$ 的邻域 $V'$ 内存在唯一 $C^1$ 映射 $p_0(y')$ 使 $\mathcal{G}(y', p_0(y')) \equiv \mathbf{0}$。

接着，对每个 $y' \in V'$，以 $(g(y'), \varphi(y'), p_0(y'))$ 为 $s=0$ 初值求解 $C^1$ 向量场 `(3.10)`，由常微分方程解对初值的光滑依赖性定理，在 $V' \times (-\varepsilon, \varepsilon)$ 上得到 $C^1$ 流映射 $(y', s) \mapsto (X(y',s), U(y',s), P(y',s))$（且关于 $s$ 是 $C^2$ 的）。由于在 $(y'_0, 0)$ 处，$\partial_{y_k} X(y'_0, 0) = \partial_{y_k} g(y'_0)$，而 $\partial_s X(y'_0, 0) = \nabla_p F(g(y'_0), \varphi(y'_0), p_0(y'_0))$，映射 $(y', s) \mapsto X(y', s)$ 在 $(y'_0, 0)$ 处的雅可比行列式恰好再次等于横截行列式 `(3.11b)` $\neq 0$！由反函数定理，缩小 $V'$ 与 $\varepsilon$ 后，$(y', s) \mapsto x = X(y', s)$ 是映上 $x_0$ 某开邻域 $W \subset \Omega$ 的 $C^1$ 微分同胚。

**第二步（接触闭合引理：用李导数证明 $P = \nabla_x U$）**。令 $\Psi(y', s) := (X(y',s), U(y',s), P(y',s)) = \Phi_s(\Psi(y', 0))$，其中 $\Phi_s$ 为特征向量场 $\mathbf{X}_F$ 的流映射。考察射空间接触 1-形式 $\alpha = du - p \cdot dx$ 拉回到参数域 $V' \times (-\varepsilon, \varepsilon)$ 上的 1-形式：

$$\Psi^*\alpha = \big(\partial_s U - P \cdot \partial_s X\big)\, ds + \sum_{k=1}^{n-1} A_k(y', s)\, dy_k, \qquad A_k(y', s) := \partial_{y_k} U(y', s) - P(y', s) \cdot \partial_{y_k} X(y', s).$$

由特征方程 `(3.10)` 第二式与第一式，$\partial_s U - P \cdot \partial_s X \equiv 0$，故 $ds$ 分量恒为零。我们只需证明对一切 $k = 1, \dots, n-1$，横向误差函数 $A_k(y', s) \equiv 0$！
利用 Cartan 魔术公式计算 $\alpha$ 沿特征向量场 $\mathbf{X}_F$ 的李导数：因 $\iota_{\mathbf{X}_F}\alpha = 0$，且前已导出 $\iota_{\mathbf{X}_F} d\alpha = dF - (\partial_u F)\alpha$，故在流形 $J^1(\Omega)$ 上恒有

$$\mathcal{L}_{\mathbf{X}_F} \alpha = d(\iota_{\mathbf{X}_F}\alpha) + \iota_{\mathbf{X}_F} d\alpha = dF - (\partial_u F)\, \alpha.$$

因为整张浸入流形 $\Psi(V' \times (-\varepsilon, \varepsilon))$ 都落在水平集 $\{F = 0\}$ 内（前已验证沿流 $F \equiv 0$），拉回形式满足 $\Psi^*(dF) = d(F \circ \Psi) = d(0) \equiv 0$！于是将上式拉回并作用于坐标基向量 $\frac{\partial}{\partial y_k}$，由李导数的流定义 $\frac{\partial}{\partial s}(\Phi_s^*\alpha) = \Phi_s^*(\mathcal{L}_{\mathbf{X}_F}\alpha)$，立刻得到关于 $A_k(y', s)$ 的线性齐次常微分方程：

$$\frac{\partial}{\partial s} A_k(y', s) = -\partial_u F\big(\Psi(y', s)\big)\, A_k(y', s)!$$

而在初始时刻 $s = 0$，由初始带相容条件 `(3.11a)` 第一式，$A_k(y', 0) = \partial_{y_k}\varphi(y') - p_0(y') \cdot \partial_{y_k} g(y') = 0$！由线性常微分方程初值问题解的唯一性（或直接积分 $A_k(y',s) = A_k(y',0)\exp(-\int_0^s \partial_u F\,d\tau)$），必有

$$A_k(y', s) \equiv 0 \qquad (\forall\, (y', s) \in V' \times (-\varepsilon, \varepsilon),\ k = 1, \dots, n-1).$$

因此 $\Psi^*\alpha \equiv 0$，即 $dU = P \cdot dX$ 在 $V' \times (-\varepsilon, \varepsilon)$ 上恒成立！

**第三步（光滑解升级与唯一性）**。在 $W$ 上定义 $u(x) := U(y'(x), s(x))$ 及 $p(x) := P(y'(x), s(x)) \in C^1(W; \mathbb{R}^n)$。由第二步恒等式 $dU = P \cdot dX$ 复合逆微分同胚知 $du(x) = p(x) \cdot dx$，这意味着 $\nabla u(x) = p(x) \in C^1(W; \mathbb{R}^n)$，从而自动提升正则性得 $u \in C^2(W)$！同时 $F(x, u(x), \nabla u(x)) = F(\Psi(y'(x), s(x))) \equiv 0$，且在 $\Gamma \cap W$（对应 $s=0$）上有 $u(g(y')) = \varphi(y')$。至于局部唯一性：任何满足 $\nabla\tilde{u}(x_0) = p_0(y'_0)$ 的 $C^2$ 解 $\tilde{u}$，前已证明其射升腾沿着特征曲线必满足同一个常微分方程组 `(3.10)` 且初值相同，由 $C^1$ 向量场 ODE 唯一性知其在 $W$ 内必与 $u$ 完全重合。证毕。 $\blacksquare$

![图 3.4：Charpit–Lagrange 特征带鳞片丝带编织与横截 Cauchy 初值升腾几何](./img/fig_3_4.png)

*图 3.4：Charpit–Lagrange 特征带编织光滑解曲面的几何图景。底面初值曲线 $\Gamma$ 连同相容切平面斜率 $p_0(y_1)$ 升腾为初始接触带 $\tilde{\Gamma}_0$；在非特征横截条件 $\dot{x}(0) = \nabla_p F \notin T\Gamma$ 下，每一点射出一条携带无穷小切面叶片的特征带 $(x(s), u(s), p(s))$。接触形式李导数闭合性质 $\mathcal{L}_{\mathbf{X}_F}\alpha = -(\partial_u F)\alpha \implies A_1 \equiv 0$ 保证了相邻特征带的切面叶片在演化全程横向无缝共面咬合（$dU = P\cdot dX$），编织出光滑解曲面 $u = u(x_1, x_2)$。*

### 3.3.2 余切丛辛流形与 Hamilton–Jacobi 方程：经典粒子的波前密码

现在，让我们见证数学物理史上最波澜壮阔的一次会师。1833–1834 年，年仅二十八岁的爱尔兰奇才威廉·罗恩·哈密顿（William Rowan Hamilton）在统一几何光学与牛顿分析力学时发现，经典力学中的最小作用量函数 $S(x, t)$（参见第 1 章 §1.4）满足如下不含未知函数 $S$ 显式项的特殊一阶完全非线性演化方程——**Hamilton–Jacobi 方程**：

$$\partial_t S(x, t) + H\big(x, \nabla_x S(x, t), t\big) = 0, \qquad (x, t) \in \mathbb{R}^n \times (0, T), \tag{3.12}$$

其中光滑函数 $H(x, p, t)$ 称为系统的**哈密顿量（Hamiltonian，在保守力学系统中即总机械能 $H(x,p) = \frac{|p|^2}{2m} + V(x)$）**。

让我们把方程 `(3.12)` 视为 $(n+1)$ 维时空 $(x, t) \in \mathbb{R}^{n+1}$ 上的一阶方程 $F(x, t, S, p, p_t) := p_t + H(x, p, t) = 0$（其中 $p = \nabla_x S \in \mathbb{R}^n$ 为空间正则动量，$p_t = \partial_t S \in \mathbb{R}$ 为时间共轭能量变量），直接代入刚刚证明的 Charpit–Lagrange 特征带方程 `(3.10)`！注意此处最美妙的简化：由于方程中不显含未知函数 $S$，偏导数 **$\partial_S F \equiv 0$**！于是：
1. 时间坐标演化为 $\frac{dt}{ds} = \partial_{p_t} F = 1$，故特征参数 $s$ 直接等同于物理时间 $t$；
2. 空间坐标 $x(t)$ 与正则动量 $p(t)$ 的演化方程与作用量 $S(t)$ **彻底解耦**，封闭在 $2n$ 维**余切丛相空间（Cotangent Bundle Phase Space）** $T^*\mathbb{R}^n \cong \mathbb{R}^n_x \times \mathbb{R}^n_p$ 上，一字不差地化为**经典力学 Hamilton 正则方程组（Hamilton's Canonical Equations）**！
3. 而作用量 $S(t)$ 的演化方程 $\frac{dS}{dt} = p \cdot \dot{x} + p_t \cdot \dot{t} = p \cdot \nabla_p H(x,p,t) - H(x,p,t)$，其右端恰恰正是经典力学的**拉格朗日函数（Lagrangian）** $L(x, \dot{x}, t)$！

我们将这组统摄经典力学与几何光学的方程郑重写出：

$$\begin{cases}
\dfrac{dx}{dt} = \nabla_p H(x, p, t), \\[8pt]
\dfrac{dp}{dt} = -\nabla_x H(x, p, t),
\end{cases}
\qquad \text{且沿轨道有} \quad \frac{d}{dt} S(x(t), t) = p(t) \cdot \dot{x}(t) - H\big(x(t), p(t), t\big). \tag{3.13}$$

在微分几何层面，由于未知函数高度坐标 $S$ 的耦合消失，$(2n+1)$ 维射丛 $J^1(\mathbb{R}^n)$ 沿着竖直轴 $\mathbb{R}_S$ 投影降维到了偶数维流形——$2n$ 维**余切丛辛流形 $(T^*\mathbb{R}^n, \omega)$**。在余切丛 $T^*\mathbb{R}^n$ 上，天然存在着**刘维尔重言 1-形式（Liouville Tautological 1-Form）** $\theta := p \cdot dx = \sum_{i=1}^n p_i\,dx_i$，其外微分给出了全书全局契约约定的**标准辛 2-形式（Canonical Symplectic 2-Form）**：

$$\omega := d\theta = dp \wedge dx := \sum_{i=1}^n dp_i \wedge dx_i = -d\alpha|_{T^*\mathbb{R}^n}.$$

显然 $\omega$ 是闭形式（$d\omega = d^2\theta = 0$）且处处非退化（$\frac{(-1)^{n(n-1)/2}}{n!}\omega^n = dx_1\wedge\cdots\wedge dx_n \wedge dp_1\wedge\cdots\wedge dp_n$ 为标准相空间体积元）。对任意不含时哈密顿函数 $H \in C^2(T^*\mathbb{R}^n)$，正则方程组 `(3.13)` 定义的哈密顿向量场 $X_H := \nabla_p H \cdot \partial_x - \nabla_x H \cdot \partial_p$ 由无坐标内积恒等式唯一刻画：

$$\iota_{X_H} \omega = \sum_{i=1}^n \big( \dot{p}_i\, dx_i - \dot{x}_i\, dp_i \big) = -\nabla_x H \cdot dx - \nabla_p H \cdot dp = -dH.$$

**定理 3.3（余切丛辛流保结构性与 Lagrange 子流形演化定理）**
设 $H \in C^2(T^*\mathbb{R}^n)$ 生成完备的哈密顿相流映射族 $\{\Phi_t\}_{t \in \mathbb{R}} : T^*\mathbb{R}^n \to T^*\mathbb{R}^n$。则：
1. **能量守恒**：哈密顿函数 $H$ 沿着每条正则轨道严格守恒，即 $H \circ \Phi_t = H$；
2. **辛变换与刘维尔体积守恒**：对任意时刻 $t \in \mathbb{R}$，流映射保辛结构不变 $\Phi_t^* \omega = \omega$（称为**正则辛微分同胚 Symplectomorphism**），从而严格保持 $2n$ 维相空间刘维尔体积元 $\Phi_t^*(\omega^n) = \omega^n$（连接第 28 章无碰撞动理学与第 30 章 §30.2 保辛数值积分算法）；
3. **Lagrange 子流形全局光滑延拓**：设初值 $S_0 \in C^2(\mathbb{R}^n)$，其梯度图像 $L_0 := \{(x, \nabla S_0(x)) : x \in \mathbb{R}^n\} \subset T^*\mathbb{R}^n$ 是满足 $\omega|_{L_0} = 0$ 的 $n$ 维 **Lagrange 子流形（Lagrangian Submanifold）**。则对**一切时间 $t \in \mathbb{R}$**（无论底空间投影是否已经折叠交叉！），演化后的子流形 $L_t := \Phi_t(L_0)$ 始终是 $T^*\mathbb{R}^n$ 中光滑的 $n$ 维 Lagrange 子流形（$\omega|_{L_t} = 0$）！

**【证明几何策略】**
在代数坐标里验证雅可比矩阵满足辛群关系 $(D\Phi_t)^\top J (D\Phi_t) = J$ 相当繁琐，但动用第 1 章 §1.2 外微分 $d^2 = 0$ 与 Cartan 魔术公式，证明 $\frac{d}{dt}(\Phi_t^*\omega) = 0$ 只需短短两行！而一旦 $\omega$ 被流永久冻结保持，初始梯度图像上“混合偏导相等 $\partial_{x_i} p_j = \partial_{x_j} p_i \iff \omega|_{L_0} = 0$”的无旋拓扑属性便随流永恒传递到任意大时间 $t$！

**证明**：
1. 直接由反对称性计算：$\frac{d}{dt}(H \circ \Phi_t) = dH(X_H) = -\omega(X_H, X_H) = 0$。
2. 对拉回辛形式 $\Phi_t^*\omega$ 关于时间 $t$ 求导，应用 Cartan 公式及闭形式性质 $d\omega = 0$、$\iota_{X_H}\omega = -dH$：

$$\frac{d}{dt}\big(\Phi_t^* \omega\big) = \Phi_t^*\big( \mathcal{L}_{X_H}\omega \big) = \Phi_t^*\big( d(\iota_{X_H}\omega) + \iota_{X_H} d\omega \big) = \Phi_t^*\big( -d(dH) + 0 \big) \equiv 0!$$

因 $\Phi_0 = \operatorname{Id}$ 有 $\Phi_0^*\omega = \omega$，故对一切 $t \in \mathbb{R}$ 恒有 $\Phi_t^*\omega = \omega$。两边取 $n$ 重外积即得 $\Phi_t^*(\omega^n) = (\Phi_t^*\omega)^n = \omega^n$。
3. 对初值梯度流形 $\iota_0 : x \mapsto (x, \nabla S_0(x)) \in L_0$，计算拉回形式：

$$\iota_0^*\omega = \sum_{i=1}^n d(\partial_{x_i} S_0) \wedge dx_i = \sum_{i,j=1}^n (\partial_{x_j}\partial_{x_i} S_0)\, dx_j \wedge dx_i = 0 \qquad (\text{因 } D^2 S_0 \text{ 对称而 } dx_j \wedge dx_i \text{ 反对称}).$$

故 $\omega|_{L_0} = 0$。因 $\Phi_t$ 是全局微分同胚，$L_t = \Phi_t(L_0)$ 始终是光滑嵌入的 $n$ 维子流形，且由性质 2 知在 $L_t$ 上 $\omega|_{L_t} = (\Phi_{-t}^*\omega)|_{L_t} = \omega|_{L_0} \circ d\Phi_{-t} = 0$，即 $L_t$ 永远是光滑 Lagrange 子流形。证毕。 $\blacksquare$

> **【物理洞察：雅可比名言与薛定谔量子力学的诞生前夜】**
> 卡尔·雅可比（C. G. J. Jacobi）在将哈密顿光学–力学对偶推向巅峰时揭示了一个震撼物理学界的真相：**牛顿力学中质量为 $m$ 的经典质点在势场 $V(x)$ 中的运动轨道 $\dot{x} = \frac{p}{m}, \dot{p} = -\nabla V(x)$，不折不扣正是经典作用量偏微分方程 $\partial_t S + \frac{|\nabla S|^2}{2m} + V(x) = 0$ 等相波前的特征光线（双特征带 Bicharacteristics）！** 当时十九世纪的物理学家认为这只是把质点力学改写成波动语言的精巧数学戏法；然而九十年后的 1926 年，埃尔温·薛定谔（Erwin Schrödinger）正是凝视着这张几何光学 $\leftrightarrow$ 波动光学的对照表，果断猜想：既然几何光学程函方程只是高频电磁波在波长 $\lambda \to 0$ 时的短波近似，那么经典力学 Hamilton–Jacobi 方程也必定是某种微观“物质波” $\psi(x,t) = A(x,t) e^{\frac{i}{\hbar} S(x,t)}$ 在普朗克常数 $\hbar \to 0$ 时的半经典近似！把经典动量 $p = \nabla_x S$ 逆推替换为微分算子 $\frac{\hbar}{i}\nabla_x = \hbar D_x$，把 $-\partial_t S$ 替换为 $i\hbar\partial_t$，**线性薛定谔波动方程 $i\hbar\partial_t \psi = -\frac{\hbar^2}{2m}\Delta\psi + V(x)\psi$ 就此诞生**！我们在本书第 8 章 §8.2（线性薛定谔色散波包）与第 26 章 §26.3–§26.4（傅里叶积分算子与 Hörmander 奇点传播定理）中，将彻底完成这一从经典光线到量子波包的宏伟闭环。

---

## 3.4 凸对偶、Legendre 变换与 Hopf–Lax 显式包络几何

### 3.4.1 切超平面复原凸曲面：Legendre–Fenchel 共轭对偶定理

在 `§3.3` 的式 `(3.13)` 中，我们看到作用量沿特征轨道的变化率为 $\dot{S} = p \cdot \dot{x} - H(x, p, t)$。在经典力学中，人们既可以用切丛上的速度向量 $v = \dot{x} \in T_x\mathbb{R}^n$ 写出拉格朗日能量 $L(v)$，也可以用余切丛上的动量余向量 $p \in T_x^*\mathbb{R}^n$ 写出哈密顿能量 $H(p)$。连接切空间速度 $v$ 与余切空间动量 $p$ 的几何桥梁是什么？答案是凸分析与偏微分方程中最具魔力的对偶操作——**Legendre–Fenchel 变换（Legendre–Fenchel Transform）**。

它的核心几何直觉极其朴素：**一张光滑凸曲面 $z = H(p)$ 不仅可以用“点集坐标 $(p, H(p))$”来逐点描绘，还可以等价地用包裹在它下方的全体“支撑切超平面族（斜率 $v$ 与纵截距 $-L(v)$）”的包络来完整复原！**

**定义 3.5（超线性凸函数与 Legendre–Fenchel 共轭变换）**
设哈密顿函数 $H : \mathbb{R}^n \to \mathbb{R}$ 满足：
1. **凸性（Convexity）**：对一切 $p, q \in \mathbb{R}^n$ 及 $\theta \in [0, 1]$，有 $H(\theta p + (1-\theta)q) \le \theta H(p) + (1-\theta)H(q)$；
2. **超线性强制性（Superlinearity / Coercivity）**：当动量趋于无穷时，$H(p)$ 比任何线性函数增长更快，即

$$\lim_{|p| \to \infty} \frac{H(p)}{|p|} = +\infty.$$

定义 $H$ 的 **Legendre–Fenchel 共轭函数（拉格朗日量 Lagrangian）** $L = H^* : \mathbb{R}^n \to \mathbb{R}$ 为

$$L(v) = H^*(v) := \sup_{p \in \mathbb{R}^n} \big\{ p \cdot v - H(p) \big\} \qquad (v \in \mathbb{R}^n). \tag{3.14}$$

让我们一眼看穿式 `(3.14)` 的几何图像！在 $(p, z) \in \mathbb{R}^n \times \mathbb{R}$ 空间中，给定一个斜率向量 $v \in \mathbb{R}^n$，考察斜率为 $v$、纵轴截距为 $-c$ 的仿射超平面 $z = p \cdot v - c$。我们要把这个平面从极低处向上平移抬升，直到它**刚刚好从下方触碰到凸图像 $z = H(p)$ 且绝不穿透到图像上方**。不穿透意味着对所有 $p \in \mathbb{R}^n$ 都有 $p \cdot v - c \le H(p)$，即 $c \ge p \cdot v - H(p)$；刚刚好触碰意味着截距负值 $c$ 取满足该不等式的最小值 $c_{\min} = \sup_{p} \{p \cdot v - H(p)\} = L(v)$！

由此，定义式 `(3.14)` 直接蕴含了对一切 $(p, v) \in \mathbb{R}^n \times \mathbb{R}^n$ 普适成立的**广义 Fenchel–Young 不等式**：

$$p \cdot v \le H(p) + L(v). \tag{3.15}$$

**定理 3.4（Legendre–Fenchel 对偶对合定理：$L^* = H$ 与斜率映射互逆）**
设 $H : \mathbb{R}^n \to \mathbb{R}$ 为凸且超线性的连续函数，$L = H^*$ 由式 `(3.14)` 定义。则：
1. **良定性、凸性与超线性遗传**：对每个 $v \in \mathbb{R}^n$，式 `(3.14)` 右端的上确界必在某个有界点 $p_* \in \mathbb{R}^n$ 处取到有限最大值；且 $L : \mathbb{R}^n \to \mathbb{R}$ 同样是实值、凸且超线性的连续函数；
2. **对合复原恒等式（Biconjugation $H^{**} = H$）**：对偶之对偶精确回到自身，即

$$H(p) = L^*(p) := \sup_{v \in \mathbb{R}^n} \big\{ p \cdot v - L(v) \big\} \qquad (\forall\, p \in \mathbb{R}^n); \tag{3.16}$$

3. **严格凸光滑情形下的梯度微分同胚互逆**：若进一步假设 $H \in C^2(\mathbb{R}^n)$ 且处处严格正定凸（即 Hessian 矩阵 $D^2 H(p) > 0$），则 $L \in C^2(\mathbb{R}^n)$ 亦严格正定凸，梯度映射 $\nabla_p H : \mathbb{R}^n_p \to \mathbb{R}^n_v$ 是全局 $C^1$ 微分同胚，其逆映射恰为 $\nabla_v L$：

$$v = \nabla_p H(p) \quad \Longleftrightarrow \quad p = \nabla_v L(v) \quad \Longleftrightarrow \quad p \cdot v = H(p) + L(v),$$

且两者的二阶曲率矩阵在对应点处互逆：$D^2 L(v) = \big[ D^2 H(p) \big]^{-1}$。

**【证明几何策略】**
为什么 $L(v)$ 必然是凸函数？因为对每个固定的 $p$，$v \mapsto p \cdot v - H(p)$ 是一张线性超平面，而**任意一族仿射超平面的逐点上包络（Supremum）在几何上天然是凸集的上边界（凸函数）**！反过来，为什么 $L^*(p)$ 不会丢失信息而能 100% 还原 $H(p)$？因为凸函数 $H$ 的上方图 $\operatorname{epi}(H) := \{(p, z) : z \ge H(p)\}$ 是闭凸集，由几何分离定理（支撑超平面存在性），凸曲面上每一点 $(p_0, H(p_0))$ 至少有一张支撑超平面从下方精确托住它，绝不会像凹陷坑洼那样被切线悬空架桥抹掉！

**证明**：
1. 固定任意 $v \in \mathbb{R}^n$。由 $H$ 的超线性强制性，存在半径 $R > 0$ 使得当 $|p| > R$ 时 $\frac{H(p)}{|p|} > |v| + 1$，于是 $p \cdot v - H(p) \le |p||v| - (|v|+1)|p| = -|p| < -R$。结合连续函数在紧球 $\overline{B_R(0)}$ 上必取最大值，知 $\sup_{p \in \mathbb{R}^n} \{p\cdot v - H(p)\}$ 有限且在紧集内达到最大值。
对任意 $v_1, v_2 \in \mathbb{R}^n$ 及 $\theta \in [0, 1]$，利用上确界的次可加性：

$$\begin{aligned}
L(\theta v_1 + (1-\theta)v_2) &= \sup_{p} \Big\{ \theta\big(p\cdot v_1 - H(p)\big) + (1-\theta)\big(p\cdot v_2 - H(p)\big) \Big\} \\
&\le \theta \sup_{p}\{p\cdot v_1 - H(p)\} + (1-\theta)\sup_{p}\{p\cdot v_2 - H(p)\} = \theta L(v_1) + (1-\theta)L(v_2),
\end{aligned}$$

故 $L$ 是凸函数（有限维空间上处处有限的凸函数自动局部 Lipschitz 连续）。再证 $L$ 超线性：任取大常数 $M > 0$，对任意 $v \neq \mathbf{0}$，在定义式 `(3.14)` 中特意挑取试探动量 $p = M \frac{v}{|v|}$（模长恒为 $M$），得

$$L(v) \ge \left(M \frac{v}{|v|}\right) \cdot v - H\!\left(M \frac{v}{|v|}\right) \ge M|v| - \max_{|q|=M} H(q).$$

两边除以 $|v|$ 并令 $|v| \to \infty$，得 $\liminf_{|v|\to\infty} \frac{L(v)}{|v|} \ge M$。由 $M > 0$ 的任意性即证 $\lim_{|v|\to\infty} \frac{L(v)}{|v|} = +\infty$。

2. 证对合式 $L^*(p_0) = H(p_0)$。一方面，由 Fenchel–Young 不等式 `(3.15)`，对任意 $v \in \mathbb{R}^n$ 均有 $p_0 \cdot v - L(v) \le H(p_0)$，取关于 $v$ 的上确界立即得 $L^*(p_0) \le H(p_0)$。
另一方面，因上方图 $\operatorname{epi}(H) \subset \mathbb{R}^{n+1}$ 是闭凸集，在其边界点 $(p_0, H(p_0))$ 处必存在非竖直支撑超平面（次梯度存在定理）：即存在斜率向量 $v_0 \in \mathbb{R}^n$ 使得对一切 $p \in \mathbb{R}^n$ 有

$$H(p) \ge H(p_0) + v_0 \cdot (p - p_0) \qquad \Longleftrightarrow \qquad p_0 \cdot v_0 - H(p_0) \ge p \cdot v_0 - H(p).$$

对右端关于 $p \in \mathbb{R}^n$ 取上确界，即得 $p_0 \cdot v_0 - H(p_0) \ge L(v_0)$，移项得 $H(p_0) \le p_0 \cdot v_0 - L(v_0) \le \sup_v \{p_0 \cdot v - L(v)\} = L^*(p_0)$。双向夹逼证毕 $L^*(p_0) = H(p_0)$！

3. 当 $H \in C^2(\mathbb{R}^n)$ 且 $D^2 H(p) > 0$ 时，固定 $v$，严格凹函数 $p \mapsto p \cdot v - H(p)$ 的最大值点 $p_*(v)$ 唯一且由临界点一阶导数为零条件 $v - \nabla_p H(p_*) = \mathbf{0}$ 唯一刻画。因雅可比矩阵 $D(\nabla_p H) = D^2 H > 0$ 处处可逆，结合超线性保证无穷远原像趋于无穷（固有映射 Proper Map），由 Hadamard 全局反函数定理知 $\nabla_p H$ 是 $\mathbb{R}^n$ 到自身的 $C^1$ 微分同胚。将 $L(v) = p_*(v) \cdot v - H(p_*(v))$ 对 $v$ 求梯度：

$$\nabla_v L(v) = p_*(v) + (Dp_*(v))^\top \big(v - \nabla_p H(p_*(v))\big) = p_*(v) + \mathbf{0} = (\nabla_p H)^{-1}(v)!$$

再对恒等式 $\nabla_v L(\nabla_p H(p)) = p$ 求一次导数，链式法则直接给出 $D^2 L(v) D^2 H(p) = I_n$。证毕。 $\blacksquare$

让我们熟记三组贯穿全书的核心 Legendre 对偶字典：
- **牛顿自由质点与二次型**：$H(p) = \frac{1}{2}|p|^2 \Longleftrightarrow L(v) = \frac{1}{2}|v|^2$（唯一自对偶不动点！）；更一般地，幂次哈密顿量 $H(p) = \frac{1}{r}|p|^r$（$r > 1$）精确对偶于共轭指标幂次 $L(v) = \frac{1}{r^*}|v|^{r^*}$（其中 $\frac{1}{r} + \frac{1}{r^*} = 1$，恰为第 11 章 Hölder 共轭指数的变分本源！）。
- **爱因斯坦狭义相对论自由粒子**：能量–动量关系 $H(p) = c\sqrt{m^2 c^2 + |p|^2}$ 满足凸性与渐近线性（注意不满足超线性！斜率上限为光速 $c$）。算出的拉格朗日量为 $L(v) = -mc^2\sqrt{1 - |v|^2/c^2}$（当 $|v| \le c$），而一旦超光速 $|v| > c$ 则上确界发散为 $L(v) = +\infty$——**Legendre 对偶自动把相对论因果光速铁律 $|v| \le c$ 编码成了无穷大能量屏障**！
- **几何光学齐次一次程函极限**：令静质量 $m \downarrow 0$，得 $H(p) = c|p|$。由于它正齐次一次，当 $|v| \le c$ 时 $\sup_p \{p\cdot v - c|p|\} = 0$，当 $|v| > c$ 时为 $+\infty$，即退化为闭光球指示函数 $L(v) = \chi_{\{|v|\le c\}}(v)$。

![图 3.5：Legendre–Fenchel 凸对偶支撑超平面几何与斜率互逆图解](./img/fig_3_5.png)

*图 3.5 Legendre–Fenchel 凸对偶变换的支撑超平面几何与斜率互逆性。`(a)` 对给定速度斜率 $v_0$，拉格朗日量 $L(v_0) = \sup_p\{v_0 p - H(p)\}$ 几何上等于从下方托住上方图 $\operatorname{epi}(H)$ 的支撑切线在纵轴上的负截距，切触点满足 $v_0 = \nabla_p H(p_*)$；`(b)` 全体仿射函数 $v \mapsto p\cdot v - H(p)$ 的上包络生成凸共轭 $L(v)$，其切线斜率逆向复原动量 $p_* = \nabla_v L(v_0)$（右下小图对比非凸双阱函数经二次共轭自动拉平为下凸包 $\tilde{H}^{**} = \operatorname{conv}(\tilde{H})$）。*

### 3.4.2 最小作用量直线竞赛与 Hopf–Lax 下包络公式推导

现在考察全空间上哈密顿量仅依赖动量（空间平移不变介质）的 Hamilton–Jacobi 初值问题：

$$\begin{cases}
\partial_t u(x, t) + H\big(\nabla u(x, t)\big) = 0, & (x, t) \in \mathbb{R}^n \times (0, \infty), \\[4pt]
u(x, 0) = u_0(x), & x \in \mathbb{R}^n,
\end{cases} \tag{3.17}$$

其中 $H : \mathbb{R}^n \to \mathbb{R}$ 凸且超线性，$u_0 : \mathbb{R}^n \to \mathbb{R}$ 全局 Lipschitz 连续。

由 `§3.3` 的正则方程 `(3.13)`，因 $\nabla_x H \equiv \mathbf{0}$，动量沿每条特征线都是常数 $\dot{p} = \mathbf{0} \implies p(s) \equiv p_0$，空间轨迹全都是**匀速直线** $\dot{x} = \nabla_p H(p_0) = v$！然而正如第 2 章 §2.4（无粘 Burgers 梯度灾变）所预示的那样，哪怕初值 $u_0 \in C_c^\infty(\mathbb{R}^n)$ 光滑无比，不同起点 $y$ 发出的特征直线 $x(t) = y + t\nabla_p H(\nabla u_0(y))$ 也必然会在有限时间内交叉碰撞！一旦多条特征线同时抵达同一个时空点 $(x, t)$，每个竞争者都在高喊自己携带的作用量值，解函数 $u(x, t)$ 究竟应该听谁的？

变分最小作用量原理与惠更斯包络几何异口同声地给出了裁决——**价低者得（取下包络 Infimum）**！

让我们从两个互补视角瞬间导出这一里程碑式的显式解公式：
1. **变分路径拉直视角（Jensen 不等式）**：由式 `(3.13)` 积分知，连接任意初始点 $\gamma(0) = y$ 与终点 $\gamma(t) = x$ 的路径总作用量为 $u_0(y) + \int_0^t L(\dot{\gamma}(s))\,ds$。既然 $L$ 是空间无关的**凸函数**，对任意满足 $\gamma(0)=y, \gamma(t)=x$ 的光滑曲线 $\gamma$，直接应用凸函数的 **Jensen 积分不等式**：

$$\frac{1}{t} \int_0^t L\big(\dot{\gamma}(s)\big)\, ds \ge L\!\left( \frac{1}{t} \int_0^t \dot{\gamma}(s)\, ds \right) = L\!\left( \frac{x - y}{t} \right)!$$

等号恰好在匀速直线路径 $\gamma_*(s) = y + \frac{s}{t}(x - y)$（恒定速度 $v = \frac{x-y}{t}$）处达到！因此，无穷维路径空间上的变分极小化瞬间降维成了对起点 $y \in \mathbb{R}^n$ 的有限维极小化！
2. **基本解 Monge 锥下包络视角**：固定初始点 $y \in \mathbb{R}^n$，函数 $w_y(x, t) := u_0(y) + t L\!\left(\frac{x-y}{t}\right)$ 在 $t > 0$ 光滑区域满足 $\nabla_x w_y = \nabla_v L\!\left(\frac{x-y}{t}\right)$，且 $\partial_t w_y = L(v) - v \cdot \nabla_v L(v) = -H(\nabla_v L(v)) = -H(\nabla_x w_y)$！也就是说，**$w_y(x, t)$ 正是从初始顶点 $(y, u_0(y))$ 向上张开的一座精确满足 PDE 的基本作用量锥（抛物碗）**！将所有起点 $y \in \mathbb{R}^n$ 发出的抛物碗放在一起取**逐点下包络**，便诞生了著名的 **Hopf–Lax 公式（Hopf–Lax Formula）**：

$$u(x, t) := \inf_{y \in \mathbb{R}^n} \left\{ u_0(y) + t L\!\left( \frac{x - y}{t} \right) \right\} \qquad (x \in \mathbb{R}^n,\ t > 0). \tag{3.18}$$

**定理 3.5（Hopf–Lax 动态规划半群、全局 Lipschitz 正则性与折角解定理）**
设 $H : \mathbb{R}^n \to \mathbb{R}$ 凸且超线性，$L = H^*$，初值 $u_0 : \mathbb{R}^n \to \mathbb{R}$ 全局 Lipschitz 连续，满足 $|u_0(x) - u_0(y)| \le K |x - y|$（$\forall x, y \in \mathbb{R}^n$）。则由 Hopf–Lax 公式 `(3.18)` 定义的函数 $u(x, t)$ 具有如下全局性质：
1. **动态规划半群恒等式（Dynamic Programming Semigroup）**：对一切 $x \in \mathbb{R}^n$ 及 $0 < s < t$，从 $0$ 演化到 $t$ 精确等价于先演化到中间时刻 $s$ 再继续演化 $t - s$：

$$u(x, t) = \inf_{z \in \mathbb{R}^n} \left\{ u(z, s) + (t - s)\, L\!\left( \frac{x - z}{t - s} \right) \right\}; \tag{3.19}$$

2. **全局时空 Lipschitz 连续性与初值保持**：存在仅依赖 $K$ 与 $H$ 的常数 $C_K > 0$，使得对一切 $x, \tilde{x} \in \mathbb{R}^n$ 及 $t, \tilde{t} > 0$（含 $t \downarrow 0$ 延拓 $u(x,0)=u_0(x)$），有

$$|u(x, t) - u(\tilde{x}, \tilde{t})| \le K |x - \tilde{x}| + C_K |t - \tilde{t}|;$$

3. **几乎处处满足偏微分方程**：由 Rademacher 定理，$u$ 在 $\mathbb{R}^n \times (0, \infty)$ 内几乎处处可微；且在 $u$ 的**每一个可微点** $(x, t) \in \mathbb{R}^n \times (0, \infty)$ 处，必精确成立

$$\partial_t u(x, t) + H\big(\nabla u(x, t)\big) = 0.$$

**【证明几何策略 / 标度直觉】**
这个定理的证明是现代非线性 PDE 分析美学的典范，完全不需要假设 $H$ 或 $u_0$ 二阶光滑！
- 第一，为什么空间 Lipschitz 常数 $K$ 一点都不膨胀？通过变量代换 $w = x - y$ 把待求点 $x$ 移进 $u_0(x - w)$ 中，初值的 $K$-Lipschitz 性质直接通过下确界差估计遗传给一切时刻 $t > 0$！
- 第二，在任意可微点 $(x, t)$ 处如何不求二阶导数就算出 $\partial_t u + H(\nabla u) = 0$？**靠半群恒等式 `(3.19)` 做“单向射线试探 + 最优切触回溯”双向夹逼**！一方面，沿着**任意选定速度 $v \in \mathbb{R}^n$** 向前跨一小步 $(x + hv, t + h)$，半群下确界给出 $u(x+hv, t+h) \le u(x, t) + h L(v)$，除以 $h \downarrow 0$ 立即对一切 $v$ 给出 $\partial_t u + v\cdot\nabla u - L(v) \le 0$，取上确界即得 $\partial_t u + H(\nabla u) \le 0$！另一方面，沿着真正实现 `(3.18)` 最小值的那条**最优历史特征线**向后退一小步，等号保持不变，直接给出反向不等式 $\partial_t u + H(\nabla u) \ge 0$！

**证明**：
**第一步（证明动态规划半群恒等式 `(3.19)`）**。固定 $x \in \mathbb{R}^n$ 和 $0 < s < t$。
先证“$\le$”：任取 $z \in \mathbb{R}^n$。因 $u_0$ Lipschitz 且 $L$ 超线性，定义 $u(z, s)$ 的下确界必在某点 $y_* \in \mathbb{R}^n$ 取到最小值，即 $u(z, s) = u_0(y_*) + s L\!\left(\frac{z - y_*}{s}\right)$。利用 $\frac{x - y_*}{t} = \frac{s}{t}\left(\frac{z - y_*}{s}\right) + \frac{t - s}{t}\left(\frac{x - z}{t - s}\right)$ 及 $L$ 的凸性：

$$t L\!\left(\frac{x - y_*}{t}\right) \le s L\!\left(\frac{z - y_*}{s}\right) + (t - s) L\!\left(\frac{x - z}{t - s}\right).$$

两边同加 $u_0(y_*)$，左端不小于 $u(x, t)$，右端恰为 $u(z, s) + (t - s)L\!\left(\frac{x - z}{t - s}\right)$。对 $z \in \mathbb{R}^n$ 取下确界即得 $u(x, t) \le \text{右端}$。
再证“$\ge$”：设 $y_0 \in \mathbb{R}^n$ 为使 $u(x, t)$ 达到最小值的起点，即 $u(x, t) = u_0(y_0) + t L\!\left(\frac{x - y_0}{t}\right)$。在连接 $y_0$ 与 $x$ 的直线段上按时间比例截取分点 $z_0 := \frac{s}{t} x + \left(1 - \frac{s}{t}\right) y_0$，则惊奇地发现两段速度完全相等：

$$\frac{z_0 - y_0}{s} = \frac{x - y_0}{t} = \frac{x - z_0}{t - s}!$$

于是由 $u(z_0, s) \le u_0(y_0) + s L\!\left(\frac{z_0 - y_0}{s}\right)$，得

$$\inf_{z \in \mathbb{R}^n}\left\{ u(z, s) + (t - s) L\!\left(\frac{x - z}{t - s}\right) \right\} \le u(z_0, s) + (t - s) L\!\left(\frac{x - z_0}{t - s}\right) \le u_0(y_0) + t L\!\left(\frac{x - y_0}{t}\right) = u(x, t).$$

双向不等式合一，完美证出半群性质 `(3.19)`！

**第二步（证明时空全局 Lipschitz 连续性）**。在式 `(3.18)` 中作平移换元 $w = x - y$，改写为 $u(x, t) = \inf_{w \in \mathbb{R}^n} \big\{ u_0(x - w) + t L(w/t) \big\}$。对任意 $x, \tilde{x} \in \mathbb{R}^n$，利用 $|\inf A_w - \inf B_w| \le \sup_w |A_w - B_w|$ 及 $u_0$ 的 $K$-Lipschitz 条件，一行即得空间 Lipschitz 界：

$$|u(x, t) - u(\tilde{x}, t)| \le \sup_{w \in \mathbb{R}^n} |u_0(x - w) - u_0(\tilde{x} - w)| \le K |x - \tilde{x}|.$$

接着估计 $u(x, t) - u_0(x)$：一方面取 $y = x$ 得 $u(x, t) \le u_0(x) + t L(\mathbf{0})$；另一方面对任意 $y$，由 $u_0(y) \ge u_0(x) - K|x - y|$，有

$$u_0(y) + t L\!\left(\frac{x - y}{t}\right) \ge u_0(x) - t \left( K \left|\frac{x - y}{t}\right| - L\!\left(\frac{x - y}{t}\right) \right) \ge u_0(x) - t \sup_{v \in \mathbb{R}^n}\big\{ K|v| - L(v) \big\} = u_0(x) - t \max_{|p| \le K} H(p).$$

令 $C_K := \max\big\{ |L(\mathbf{0})|,\, \max_{|p| \le K} |H(p)| \big\} < \infty$，则 $|u(x, t) - u_0(x)| \le C_K t$。对一般时刻 $0 < s < t$，因 $u(\cdot, s)$ 仍具有完全相同的空间 Lipschitz 常数 $K$！将上式应用于半群公式 `(3.19)`（把 $s$ 当作新初始时刻），立即得到 $|u(x, t) - u(x, s)| \le C_K (t - s)$。由三角不等式证毕性质 2。

**第三步（在可微点验证 PDE）**。设 $(x, t) \in \mathbb{R}^n \times (0, \infty)$ 是 $u$ 的一个全可微点。
1. 任取试探速度向量 $v \in \mathbb{R}^n$ 及小正数 $h > 0$。在半群公式 `(3.19)` 中（将 $(t, s)$ 取为 $(t+h, t)$，目标点取为 $x + hv$，中间点取 $z = x$），得

$$u(x + hv, t + h) \le u(x, t) + h L(v) \implies \frac{u(x + hv, t + h) - u(x, t)}{h} \le L(v).$$

令 $h \downarrow 0$，因 $u$ 在 $(x, t)$ 可微，左端极限恰为方向导数 $\partial_t u(x, t) + v \cdot \nabla u(x, t)$。故对一切 $v \in \mathbb{R}^n$ 均有 $\partial_t u(x, t) + \big(v \cdot \nabla u(x, t) - L(v)\big) \le 0$。对 $v \in \mathbb{R}^n$ 取上确界并应用对合定理 `(3.16)` $L^* = H$，得

$$\partial_t u(x, t) + H\big(\nabla u(x, t)\big) \le 0.$$

2. 反过来，设 $y_* \in \mathbb{R}^n$ 使 $u(x, t) = u_0(y_*) + t L\!\left(\frac{x - y_*}{t}\right)$ 达到最小值，记最优速度 $v_* := \frac{x - y_*}{t}$。对充分小的 $h \in (0, t)$，记后退点 $z_h := x - h v_* = \frac{t - h}{t} x + \frac{h}{t} y_*$，则 $\frac{z_h - y_*}{t - h} = v_*$！于是由 $u(z_h, t - h) \le u_0(y_*) + (t - h) L(v_*)$，相减得

$$u(x, t) - u(x - h v_*, t - h) \ge \big[ u_0(y_*) + t L(v_*) \big] - \big[ u_0(y_*) + (t - h) L(v_*) \big] = h L(v_*).$$

两端同除以 $h$ 并令 $h \downarrow 0$，利用 $u$ 在 $(x, t)$ 的可微性，得 $\partial_t u(x, t) + v_* \cdot \nabla u(x, t) \ge L(v_*)$，即

$$0 \le \partial_t u(x, t) + \big( v_* \cdot \nabla u(x, t) - L(v_*) \big) \le \partial_t u(x, t) + \sup_{v \in \mathbb{R}^n}\big\{ v \cdot \nabla u(x, t) - L(v) \big\} = \partial_t u(x, t) + H\big(\nabla u(x, t)\big).$$

结合上下两个不等式，立即证得 $\partial_t u(x, t) + H(\nabla u(x, t)) = 0$！证毕。 $\blacksquare$

> **【几何透视：为什么凹陷谷底会被瞬间抹圆，而凸起山峰却保持锋利折角？】**
> 让我们用一维平方哈密顿方程 $\partial_t u + \frac{1}{2}(u_x)^2 = 0$（对应 $L(v) = \frac{1}{2}v^2$）检验两个互为镜像的折角初值，亲眼目睹非线性方向不对称性的震撼奇观！（注意：若对 $x$ 求导令 $p = u_x$，则 $p$ 满足第 2 章 §2.3 的无粘 Burgers 方程 $\partial_t p + p\partial_x p = 0$！）
> 1. **向下尖谷初值 $u_0(x) = +|x|$（凸折角）**：代入 Hopf–Lax 公式 $u(x,t) = \min_{y \in \mathbb{R}} \big\{ |y| + \frac{(x-y)^2}{2t} \big\}$。求导极小化立即算出精确解：
>
> $$u(x, t) = \begin{cases} \dfrac{x^2}{2t}, & |x| \le t, \\[6pt] |x| - \dfrac{t}{2}, & |x| > t. \end{cases}$$
>
> **奇迹发生了**：原本在原点不可微的 V 字尖谷，在 $t > 0$ 的一瞬间就被原点抛物碗 $w_0(x,t) = \frac{x^2}{2t}$ **彻底抹平圆化成了全局 $C^1$ 光滑函数**！原因何在？因为左侧斜率 $p_- = -1$ 向左跑（$\dot{x} = -1$），右侧斜率 $p_+ = +1$ 向右跑（$\dot{x} = +1$），中间打开了一个扇形真空区 $|x| \le t$，由稀疏波斜率 $p(x,t) = x/t$ 平滑填满！
> 2. **向上尖峰初值 $u_0(x) = -|x|$（凹折角 / 帐篷）**：代入同一公式 $u(x,t) = \min_{y \in \mathbb{R}} \big\{ -|y| + \frac{(x-y)^2}{2t} \big\}$，算出的精确解却是：
>
> $$u(x, t) = -|x| - \frac{t}{2} \qquad (\forall\, x \in \mathbb{R},\ t > 0)!$$
>
> **尖峰折角永久存活，丝毫没有被抹平！** 因为左侧斜率 $p_- = +1$ 向右冲，右侧斜率 $p_+ = -1$ 向左冲，两侧特征线在 $x = 0$ 处**迎头相撞**！在 $x = 0$ 处，式 `(3.18)` 恰好存在**两个并列第一的最优起点** $y_\pm = \pm t$，两座抛物碗在此横向切交，切出一道不可微的向上屋脊折痕（对应斜率 $p = u_x$ 发生从 $+1$ 到 $-1$ 的向下激波跳变，完美契合第 14 章 §14.2 的 Lax 熵条件，并构成第 15 章 §15.2 粘性解“允许上切探针、禁止下切折角”半凹性铁律的几何源头）！如果我们错误地把公式 `(3.18)` 中的 $\inf_y$ 换成 $\sup_y$，情况就会完全颠倒，制造出违背物理因果律的伪膨胀激波解！

### 3.4.3 计算实验原理：Hopf–Lax 下包络算法与折角演化模拟

从保结构计算几何（呼应第 30 章）的角度看，求解含折角奇点的 Hamilton–Jacobi 方程 `(3.17)` 若直接采用中心有限差分逼近 $\nabla u$，在向上折角（梯度跳变激波）附近必将触发严重的非物理振荡甚至发散。而 Hopf–Lax 公式 `(3.18)` 将非线性 PDE 演化精确转化为**热带半环（Tropical Min-Plus Semiring，$(\mathbb{R}\cup\{+\infty\}, \min, +)$）上的下卷积运算**！在离散空间网格 $\{x_i\}_{i=1}^N$ 上，不仅可以通过向量化矩阵广播实现零数值耗散、零相位误差的精确机器精度求解，而且当 $H(p) = \frac{1}{2}|p|^2$ 时，配方法

$$u_0(y) + \frac{|x - y|^2}{2t} = \frac{|x|^2}{2t} - \frac{1}{t}\sup_{y} \left\{ x \cdot y - \left(\frac{|y|^2}{2} + t u_0(y)\right) \right\}$$

揭示：**Hopf–Lax 演化在代数上精确等价于一次离散 Legendre–Fenchel 凸共轭变换**（利用抛物线包络栈或分治单调队列可在严格 $O(N)$ 线性时间复杂度内精确算出全局包络，与快速傅里叶变换 FFT 异曲同工）！

下面给出一段精炼自包含的核心算法 Python 代码（对应 `outline.md` 计算实验主题 `sec03_04_hopf_lax_envelope.py` 的核心求解逻辑），同时计算非光滑双峰双谷初值的精确 Hopf–Lax 下包络演化、最优起点回溯映射 $y_*(x, t)$（用于精准定位多值竞争折痕集 Cut Locus）以及相空间 $(x, p)$ 光滑 Lagrange 曲线的折叠对比：

```python
import numpy as np

def hopf_lax_1d_exact(x_grid: np.ndarray, y_grid: np.ndarray,
                      u0_vals: np.ndarray, t: float, power_r: float = 2.0):
    """
    精确计算一维幂次哈密顿方程 u_t + (1/r)|u_x|^r = 0 的 Hopf-Lax 下包络解
    参数:
        x_grid  : 观测空间网格 (M,)
        y_grid  : 初始源点采样网格 (N,)
        u0_vals : 初值数组 u_0(y_grid) (N,)
        t       : 演化时刻 t > 0
        power_r : 哈密顿幂指数 r > 1，对偶拉格朗日指数 r* = r / (r - 1)
    返回:
        u_t     : 时刻 t 的精确下包络解 u(x, t) (M,)
        y_star  : 每个 x 对应的最小作用量起点坐标 y_*(x, t) (M,)
        p_t     : 沿最优特征光线传来的空间斜率 p(x, t) = nabla_v L((x - y_*)/t) (M,)
    """
    if t <= 0.0:
        return u0_vals.copy(), x_grid.copy(), np.gradient(u0_vals, x_grid)

    r_star = power_r / (power_r - 1.0)
    # 构造二维相对速度矩阵 V_{ij} = (x_i - y_j) / t, 维度 (M, N)
    vel_matrix = (x_grid[:, None] - y_grid[None, :]) / t
    # 计算基本作用量锥族 W_{ij} = u_0(y_j) + t * (1 / r*) * |V_{ij}|^{r*}
    action_cones = u0_vals[None, :] + (t / r_star) * np.abs(vel_matrix) ** r_star

    # 热带半环下包络极小化 (Infimum Envelope)
    min_indices = np.argmin(action_cones, axis=1)
    u_t = action_cones[np.arange(len(x_grid)), min_indices]
    y_star = y_grid[min_indices]

    # 由 Legendre 斜率互逆公式 p = nabla_v L(v_*) = |v_*|^{r* - 2} * v_* 提取单侧动量
    v_opt = (x_grid - y_star) / t
    p_t = np.sign(v_opt) * (np.abs(v_opt) ** (r_star - 1.0))
    return u_t, y_star, p_t

# 示例：含“向上凹尖峰 (折角存活)”与“向下凸尖谷 (瞬间稀疏抛物圆化)”的复合初值测试
x = np.linspace(-3.0, 3.0, 1201)
y = np.linspace(-4.5, 4.5, 3601)
u0 = lambda s: 0.8 * (np.abs(s - 1.0) - np.abs(s + 1.0)) + 0.9 * s + 0.5
u_snap, y_opt, p_snap = hopf_lax_1d_exact(x, y, u0(y), t=0.65, power_r=2.0)
# 最优起点 y_opt(x) 发生宏观跳跃的位置即为双路径等作用量碰撞折痕 (Cut Locus / Shock)!
```

研读上述算法中的 `y_star` 数组可以收获一个极具启发性的几何判据：在 $u(x, t)$ 光滑的区域（包括由尖谷抹平生成的抛物稀疏扇区，此时 `y_star` 死死钉在尖谷顶点 $y = 1.0$ 处连续停留！），映射 $x \mapsto y_*(x, t)$ 单调连续；而当 $x$ 跨过某一点 $x_{\mathrm{shock}}$ 时，如果 `y_star` 从左侧很远的起点 $y_-$ **突然跳跃**到右侧很远的起点 $y_+$，说明这两条来自不同源点的特征光线在同一时刻携带完全相同的作用量在此正面碰撞——这一点 $x_{\mathrm{shock}}$ 正是波前折角（激波折痕 Cut Locus）的精确藏身之处！

![图 3.6：Hopf–Lax 下包络数值实验——非光滑波前的尖谷圆化、尖峰碰撞与相空间折叠](./img/fig_3_6.png)

*图 3.6 Hopf–Lax 下包络公式的数值实验与非光滑初值方向不对称演化。`(a)` $t = 0.65$ 时基本作用量抛物碗族的下包络构造：右侧向下凹陷的 V 形凸尖谷被顶点单只抛物碗瞬间平滑展开为 $C^1$ 抛物弧，而左侧向上拱起的 A 形凹尖峰因两侧抛物碗横截竞争保留锋利折角；`(b)` 时空 $(x, t)$ 特征线簇展示稀疏扇张开与特征线冲入折痕集（Cut Locus）消亡的因果单向性及后期与稀疏扇的非线性弯曲交互；`(c)` 余切相平面 $(x, p)$ 中光滑折叠多值 Lagrange 曲线经下包络麦克斯韦等面积截断，转化为满足 Oleinik 半凹斜率上界 $p_x \le 1/t$ 的单值熵激波剖面。*

---

## 3.5 波前奇点与焦散分类：为什么阳光会在水底聚成锋利的亮线？

### 3.5.1 光强为何发散？WKB 振幅输运守恒与拉格朗日投影雅可比坍缩

在 `§3.4` 中，我们从“首达最小作用量”单值函数的视角看到：当特征线交叉后，取下包络会截断多值分支并留下一道连续不可微的折角。然而在真实的光学、声学与水波世界里，多条光线穿过焦点后并不会凭空湮灭，而是继续向前穿插叠加，在地面、水底或杯壁内交织出令人目眩神迷的明亮曲线网——**焦散（Caustics，词源来自希腊语 $\kappa\alpha\upsilon\sigma\tau\iota\kappa\acute{o}\varsigma$，意为“能够灼烧之物”，古希腊阿基米德正是利用凹面镜汇聚阳光的焦散效应点燃战船）**。

一个根本性的物理发问摆在面前：太阳洒向游泳池水面的光强原本处处均匀，为什么仅仅经过一层柔和光滑的正弦水波折射，水底就没有变成均匀柔和的明暗渐变，反而聚拢成**边缘像刀锋一样锐利、亮度高出背景十余倍的亮线网络**？

答案就藏在 `§3.1` 波动方程高频渐近展开 $\psi(x, t) = A(x)\, e^{i\omega(u(x) - t)}$ 的**次高阶 $O(\omega^1)$ 项**中！回顾 `§3.1.1` 对 $\Delta\psi$ 的展开式：最高阶 $O(\omega^2)$ 项为零给出了程函方程 $|\nabla u|^2 = n(x)^2$；而紧随其后的 $O(\omega^1)$ 纯虚部系数也必须恒等于零：

$$2 \nabla u(x) \cdot \nabla A(x) + A(x)\, \Delta u(x) = 0.$$

将上式两边同乘振幅 $A(x)$，利用乘积散度法则 $\nabla \cdot (A^2 \nabla u) = 2 A \nabla A \cdot \nabla u + A^2 \Delta u$，瞬间化为一个漂亮无比的**光能流无散守恒律（Amplitude Transport Equation）**：

$$\nabla \cdot \Big( A(x)^2\, \nabla u(x) \Big) = 0! \tag{3.20}$$

它的几何与物理意义清晰得令人屏息！记局部光能流密度（Poynting 矢量标量版）为 $\mathbf{J}(x) := A(x)^2 \nabla u(x) = n(x) A(x)^2 \mathbf{e}_{\mathrm{ray}}(x)$，其中 $\mathbf{e}_{\mathrm{ray}} = \frac{\nabla u}{n(x)}$ 是单位光线切向量，局部光强为 $I(x) := n(x) A(x)^2$。在 `§3.3` 定理 3.2 建立的特征光线参数坐标 $(y', s) \mapsto x(y', s)$ 下（设特征参数满足 $\partial_s x = \nabla_p F = \nabla u$，其中 $F = \frac{1}{2}(|p|^2 - n(x)^2) = 0$），取初始波前 $\Gamma_0$ 上的一小块面元 $dy'$，沿着从它发出的细光线管（Ray Tube）追踪到参数 $s$ 处，应用第 2 章 §2.1 的 **Liouville 流映射雅可比体积膨胀公式**：

$$\frac{\partial}{\partial s} \ln \big| J(y', s) \big| = (\nabla \cdot \nabla u)\big(x(y', s)\big) = \Delta u\big(x(y', s)\big), \qquad J(y', s) := \det \frac{\partial x(y', s)}{\partial(y'_1, \dots, y'_{n-1}, s)}.$$

将 $\Delta u = \frac{\partial}{\partial s}\ln|J|$ 代入振幅输运方程 $2\frac{\partial A}{\partial s} + A \Delta u = 0$（注意 $\nabla u \cdot \nabla A = \frac{\partial A}{\partial s}$），我们立即得到沿每根光线严格成立的**几何光学光强反比雅可比定律**：

$$\frac{\partial}{\partial s}\Big( A(y', s)^2\, \big|J(y', s)\big| \Big) = 0 \qquad \Longleftrightarrow \qquad A(y', s)^2 = A(y', 0)^2 \left| \frac{J(y', 0)}{J(y', s)} \right|! \tag{3.21}$$

**破案了！** 在余切丛辛相空间 $T^*\mathbb{R}^n$ 中，由定理 3.3 知，承载波前状态的 $n$ 维 Lagrange 子流形 $\mathcal{L}$ 永远光滑展开，没有任何奇点；然而当我们将 $\mathcal{L}$ 沿着竖直动量纤维投影回物理空间 $\pi : (x, p) \mapsto x$ 时，一旦相邻光线发生汇聚交叉，投影映射的雅可比行列式便会在某些超曲面上退化归零：**$J(y', s) = 0$**！在 $J(y', s) = 0$ 的点集上，一束具有有限截面积的光线管被几何投影无限挤压成零面积，由守恒公式 `(3.21)`，**几何光学近似下的振幅 $A \propto |J|^{-1/2} \to +\infty$、光强 $I \propto |J|^{-1} \to +\infty$ 发生灾难性发散**！这片在物理空间中亮度暴涨的投影奇点包络面，就是**焦散（Caustic）**！（注：在真实有限波长 $\lambda = 2\pi c_0 / \omega > 0$ 的波动光学中，当 $J \to 0$ 时缓变振幅假设失效，$\Delta A$ 衍射项重新登场救场，把无穷大截断为有限但极亮的 **Airy 衍射条纹峰 $\propto \omega^{1/3}$** 或 **Pearcey 尖点衍射峰 $\propto \omega^{1/2}$**，详见第 8 章 §8.3 稳相法退化驻点分析。）

### 3.5.2 燕尾波前与尖点焦散：Arnold–Whitney 接触与辛投影奇点分类

既然波前折叠与焦散亮线都是高维光滑子流形的“投影阴影”，一个深刻的几何问题随之而来：随便晃动水杯或扰动水面波纹，水底焦散亮线和空中波前到底能长成什么形状？会不会冒出千奇百怪、毫无规律的任意奇点？

惠特尼（Hassler Whitney，1955）与阿诺德（V. I. Arnold，1972）创立的**奇点与突变理论（Singularity & Catastrophe Theory，拉格朗日与勒让德奇点分类 $A_k, D_k, E_k$）**给出了震撼人心的普适刚性回答：**在微小光滑扰动不消失的“结构稳定（Structurally Stable / Generic）”意义下，二维平面与三维空间中能够稳定观测到的波前奇点与焦散奇点只有屈指可数的几种标准代数几何形态！**

**定义 3.6（拉格朗日投影、焦散集与勒让德波前投影）**
1. **拉格朗日映射与焦散集（Caustic Set）**：设 $L \subset (T^*\mathbb{R}^n, dp \wedge dx)$ 是光滑 $n$ 维 Lagrange 子流形，自然底投影 $\pi|_{L} : L \to \mathbb{R}^n_x$，$(x, p) \mapsto x$ 称为**拉格朗日映射**。使切映射 $d(\pi|_{L})$ 不满秩（雅可比行列式为零）的临界点在底空间 $\mathbb{R}^n_x$ 中的像集 $\mathcal{C}(L) := \{ \pi(z) : z \in L,\ \operatorname{rank} d(\pi|_L)_z < n \}$ 称为**焦散集**。
2. **勒让德映射与几何波前（Wavefront）**：设 $\tilde{\mathcal{L}} \subset (J^1(\mathbb{R}^n), du - p\cdot dx)$ 是光滑 $n$ 维 Legendre 子流形，消去斜率坐标的底图像投影 $\tilde{\pi}|_{\tilde{\mathcal{L}}} : \tilde{\mathcal{L}} \to \mathbb{R}^n_x \times \mathbb{R}_u$，$(x, u, p) \mapsto (x, u)$ 的像集 $W(\tilde{\mathcal{L}})$（或等光程截面 $\{u = t\}$）称为**多值几何波前**。

让我们亲手算出低维世界中最核心的两种普适奇点标准型——**半三次抛物线尖点（Cusp，$A_3$ 焦散）**与**燕尾波前（Swallowtail Wavefront）**，让抽象的奇点分类变成触手可及的精确解析曲线！

**定理 3.6（通用焦散与波前折叠的局部解析标准型定理）**
1. **一维相空间折叠与燕尾波前突变（1D Legendrian Catastrophe）**：设一维演化 Hamilton–Jacobi 方程 $\partial_t u + \frac{1}{2}(u_x)^2 = 0$ 在余切相平面 $T^*\mathbb{R} = \mathbb{R}^2(x, p)$ 中的光滑 Lagrange 曲线 $L_t$ 在特征汇聚临界时刻 $t_*$ 附近经平移重标度后由动量 $p$ 参数化为三次展开标准型 $x(p, \tau) = -p^3 + \tau p$（其中 $\tau := t - t_*$ 为跨临界相对时间参数，源于初始曲线 $x_0(p) = -p^3 - t_* p$ 经自由剪切流 $x = x_0(p) + t p$ 精确演化而得）。则升腾至射空间 $J^1(\mathbb{R})$ 的 Legendre 曲线投影到图像平面 $(x, u)$ 上的精确多值波前参数方程为：

$$\begin{cases}
x(p, \tau) = -p^3 + \tau p, \\[6pt]
u(p, \tau) = -\dfrac{3}{4} p^4 + \dfrac{\tau}{2} p^2
\end{cases} \qquad (p \in \mathbb{R}). \tag{3.22}$$

- 当 $\tau < 0$（临界前 $t < t_*$）时，$\partial_p x = -3p^2 + \tau < 0$，映射 $p \mapsto x$ 严格单调可逆，波前 $u = u(x)$ 为全局单值 $C^\infty$ 光滑曲线；
- 当 $\tau = 0$（临界瞬间 $t = t_*$）时，波前退化为 $u = -\frac{3}{4} x^{4/3} \in C^{1, 1/3}(\mathbb{R})$（一阶导数连续、二阶导数在原点发散至 $-\infty$）；
- 当 $\tau > 0$（过临界后 $t > t_*$）时，波前自发翻折为三值**燕尾曲线（Swallowtail Curve）**：在 $p_{\mathrm{cusp}} = \pm\sqrt{\tau/3}$ 处向上拱出两枚对称的半三次抛物线**尖点（Cusps，$u_{\mathrm{cusp}} = +\frac{\tau^2}{12}$）**，而左右下垂两翼在对称轴 $x = 0$（对应 $p_{\mathrm{cross}} = \pm\sqrt{\tau}$，高度 $u_{\mathrm{cross}} = -\frac{\tau^2}{4} < 0$）处横向自交！切掉上方非物理燕尾小三角环后的下包络分支，恰好重现 `§3.4` 在 $(0, -\frac{\tau^2}{4})$ 处携带单一屋脊折角的 Hopf–Lax 物理首达波前！

2. **二维平面凹波前聚焦与尖点焦散（2D Focal Cusp Caustic）**：在二维均匀光学介质 $n(x_1, x_2) \equiv 1$ 中，设 $t = 0$ 时的初始波前是一段开口向上、原点曲率为 $\kappa > 0$ 的光滑抛物弧 $\Gamma_0 : y_2 = \frac{\kappa}{2} y_1^2$，光波向上方凹侧（$+x_2$ 方向）传播。则：
- 全体法向几何光线的包络线（即焦散集 $\mathcal{C}$，在微分几何中也称曲线 $\Gamma_0$ 的**渐屈线 Evolute**）是一条顶点位于近轴焦点 $F_0 = (0, \frac{1}{\kappa})$、向上张开的精确**半三次抛物线尖点焦散（Semicubical Parabola Cusp）**：

$$\mathcal{C} : \quad x_1(y_1) = -\kappa^2 y_1^3, \qquad x_2(y_1) = \frac{1}{\kappa} + \frac{3}{2}\kappa y_1^2 \qquad \Longleftrightarrow \qquad 27\kappa\, x_1^2 = 8\big(\kappa x_2 - 1\big)^3! \tag{3.23}$$

- 当 $0 < t < \frac{1}{\kappa}$ 时，等光程波前 $\Sigma_t$ 光滑无奇点；当 $t > \frac{1}{\kappa}$ 穿过焦点后，每一时刻的波前 $\Sigma_t$ 都精确翻折成一枚**平面燕尾波前**，且燕尾左右两枚移动尖点的轨迹分毫不差地沿着静止的半三次焦散亮线 `(3.23)` 向前滑行！

**【证明几何策略】**
这两条结果把接触条件 $du = p \cdot dx$ 的几何约束力展现得淋漓尽致！为什么相空间光滑曲线 $x = p^3 + \tau p$ 投影成 $(x, u)$ 时，在 $\partial_p x = 0$ 的驻点处不会形成光滑圆弧掉头，而必定长出尖锐如针的 $3/2$ 次尖点？因为接触关系强制 $\partial_p u = p\, \partial_p x$！**每当水平速度 $\partial_p x$ 过零变号时，竖直速度 $\partial_p u$ 被迫在同一瞬间同步过零变号**——切向量 $(\partial_p x, \partial_p u)$ 在一瞬间缩为零向量并反向折回，这正是半三次尖点 $(s^2, s^3)$ 诞生的普适接触机制！

**证明**：
1. 在 $J^1(\mathbb{R})$ 中，Legendre 曲线满足接触形式拉回为零：$du - p\,dx = 0$。将 $x(p, \tau) = -p^3 + \tau p$ 对固定 $\tau$ 求微分得 $dx = (-3p^2 + \tau)\,dp$，代入 $du = p\,dx$ 并积分（取平移常数使 $u(0,\tau)=0$）：

$$u(p, \tau) = \int_0^p q(-3q^2 + \tau)\, dq = -\frac{3}{4} p^4 + \frac{\tau}{2} p^2,$$

即得式 `(3.22)`（亦可进一步减去时间积分项 $\frac{1}{2}p^2 \tau$ 验证其精确满足 $\partial_\tau u + \frac{1}{2}p^2 = 0$：事实上若包含原点随时间下沉项 $u_{\mathrm{full}}(p,\tau) = -\frac{3}{4}p^4 + \frac{\tau}{2}p^2$，对固定 $\tau$ 其空间形状完全相同）。当 $\tau > 0$ 时，速度向量 $(\partial_p x, \partial_p u) = (-3p^2 + \tau)(1, p)$ 恰在 $p_\pm = \pm\sqrt{\tau/3}$ 处同时归零。在 $p_+$ 附近令 $p = p_+ + \delta$，泰勒展开给出 $\Delta x = -3p_+ \delta^2 + O(\delta^3)$，而偏离切线高度为 $\Delta u - p_+ \Delta x = \int_{p_+}^{p_+ + \delta} (q - p_+)(-3q^2 + \tau)\,dq = -2p_+ \delta^3 + O(\delta^4)$，呈现标准半三次尖点奇点 $(\Delta u - p_+\Delta x)^2 \propto (-\Delta x)^3$！再由偶对称性 $u(-p,\tau) = u(p,\tau)$ 与奇对称性 $x(-p,\tau) = -x(p,\tau)$，左右两翼的非平凡自交点必落在对称轴 $x(p,\tau) = p(\tau - p^2) = 0$（$p \neq 0$）上，即 $p_{\mathrm{cross}} = \pm\sqrt{\tau}$。此时自交点高度为 $u(\pm\sqrt{\tau}, \tau) = -\frac{3}{4}\tau^2 + \frac{1}{2}\tau^2 = -\frac{\tau^2}{4} < 0$，严格低于中间倒悬圆弧顶 $u(0,\tau) = 0$ 与两枚上指尖点 $u_{\mathrm{cusp}} = +\frac{\tau^2}{12} > 0$。取逐点下包络（Infimum）即沿高度 $-\frac{\tau^2}{4}$ 剪去整个燕尾小环，留下斜率从左翼 $+\sqrt{\tau}$ 跳变至右翼 $-\sqrt{\tau}$ 的半凹折角！

2. 考察二维抛物波前 $\Gamma_0 : \mathbf{g}(y_1) = (y_1,\, \frac{\kappa}{2}y_1^2)$。切向量为 $\mathbf{g}'(y_1) = (1, \kappa y_1)$，故指向上方凹侧的单位法向量为

$$\mathbf{N}(y_1) = \frac{(-\kappa y_1,\, 1)}{\sqrt{1 + \kappa^2 y_1^2}}.$$

因介质均匀 $n \equiv 1$，程函光线为沿法向匀速推进的直线族，时刻 $t > 0$ 的等光程波前 $\Sigma_t$（平行曲线）精确参数化为：

$$\mathbf{x}(y_1, t) = \mathbf{g}(y_1) + t \mathbf{N}(y_1) = \left( y_1 - \frac{\kappa t y_1}{\sqrt{1 + \kappa^2 y_1^2}},\; \frac{\kappa}{2} y_1^2 + \frac{t}{\sqrt{1 + \kappa^2 y_1^2}} \right).$$

对固定 $t$ 求关于参数 $y_1$ 的切向量：利用 $\frac{d}{dy_1}\mathbf{N}(y_1) = -\frac{\kappa}{(1 + \kappa^2 y_1^2)^{3/2}}(1, \kappa y_1) = -\kappa(y_1)\mathbf{g}'(y_1)$（其中 $\kappa(y_1) := \frac{\kappa}{(1 + \kappa^2 y_1^2)^{3/2}}$ 正是抛物线在点 $y_1$ 处的精确曲率！），一行算出：

$$\frac{\partial \mathbf{x}}{\partial y_1}(y_1, t) = \left( 1 - \frac{\kappa t}{(1 + \kappa^2 y_1^2)^{3/2}} \right) (1, \kappa y_1)!$$

而 $\frac{\partial \mathbf{x}}{\partial t} = \mathbf{N}(y_1)$ 与 $(1, \kappa y_1)$ 正交非零！因此，拉格朗日投影雅可比行列式 $J(y_1, t) = 0$ 当且仅当光程 $t$ 精确等于初始波前在该点的曲率半径：

$$t = t_*(y_1) := \frac{1}{\kappa(y_1)} = \frac{(1 + \kappa^2 y_1^2)^{3/2}}{\kappa}!$$

将 $t = t_*(y_1)$ 代回光线方程 $\mathbf{x}(y_1, t)$，平方根因子奇迹般彻底约消：

$$\begin{cases}
x_1(y_1) = y_1 - (1 + \kappa^2 y_1^2) y_1 = -\kappa^2 y_1^3, \\[6pt]
x_2(y_1) = \dfrac{\kappa}{2} y_1^2 + \dfrac{1 + \kappa^2 y_1^2}{\kappa} = \dfrac{1}{\kappa} + \dfrac{3}{2}\kappa y_1^2!
\end{cases}$$

消去 $y_1^2 = \frac{2}{3\kappa}(x_2 - \frac{1}{\kappa})$ 立得 $27\kappa x_1^2 = 8(\kappa x_2 - 1)^3$，即式 `(3.23)`！同时可见：当 $t < \frac{1}{\kappa}$ 时，对一切 $y_1$ 均有 $t < t_*(y_1)$，$\partial_{y_1}\mathbf{x} \neq \mathbf{0}$，波前 $\Sigma_t$ 光滑；当 $t > \frac{1}{\kappa}$ 时，方程 $t_*(y_1) = t$ 恰有两个对称非零根 $y_{1,\pm}(t) = \pm \frac{1}{\kappa}\sqrt{(\kappa t)^{2/3} - 1}$，在 $y_{1,\pm}(t)$ 处 $\partial_{y_1}\mathbf{x} = \mathbf{0}$，波前 $\Sigma_t$ 翻折成燕尾形，且两枚尖点的坐标 $\mathbf{x}(y_{1,\pm}(t), t)$ 恰好落在焦散曲线 `(3.23)` 上！证毕。 $\blacksquare$

![图 3.7：余切丛光滑 Lagrange 子流形投影退化——燕尾波前与半三次尖点焦散](./img/fig_3_7.png)

*图 3.7 光滑拉格朗日/勒让德子流形投影退化生成的燕尾波前与尖点焦散。`(a)` 一维射空间 $J^1(\mathbb{R})$ 中的光滑 Legendre 曲线向 $(x, p)$ 投影为三次折叠曲线，向 $(x, u)$ 投影则形成带两枚半三次尖点（$A_3$ Cusps）与一处自交点的燕尾波前（蓝色下包络截去燕尾环即得 Hopf–Lax 单值折角弱解）；`(b)` 二维凹抛物波前 $\Gamma_0$ 的法向光线簇包络出半三次抛物线尖点焦散 $\mathcal{C}: 27\kappa x_1^2 = 8(\kappa x_2 - 1)^3$，穿过近轴焦点 $F_0 = (0, 1/\kappa)$ 后的等光程波前翻折为移动燕尾，其双尖点严格沿焦散线滑行。*

### 3.5.3 咖啡杯肾形线、水底光网与计算光线追踪实验室

掌握了定理 3.6 的奇点武器，我们终于可以正面解开章首提出的自然界三大焦散奇观，并构建高精度的保结构光线追踪数值实验室。

**命题 3.3（阳光照射圆形咖啡杯壁的肾形焦散线 Nephroid 精确方程）**
设半径为 $R > 0$ 的圆形杯壁右半圆弧为 $\Gamma_{\mathrm{cup}} = \{ (R\cos\theta, R\sin\theta) : \theta \in [-\frac{\pi}{2}, \frac{\pi}{2}] \}$，其上单位**外法向**（指向杯壁外侧）为 $\boldsymbol{\nu}(\theta) = (\cos\theta, \sin\theta)$。一束沿 $+x_1$ 轴水平向右传播的均匀平行阳光（入射单位方向 $\mathbf{d}_{\mathrm{in}} = (1, 0)$）照射在杯壁内侧发生镜面反射。则：
1. 在角度 $\theta$ 处反射后的单位光线方向向量为 $\mathbf{d}_{\mathrm{out}}(\theta) = (-\cos 2\theta,\, -\sin 2\theta)$；
2. 全体一次反射光线在杯内包络出的焦散亮线是一条在近轴焦点 $(\frac{R}{2}, 0)$ 处带有一枚锐利内指尖点的外摆线——**肾形线（Nephroid）**，其精确参数方程与六次代数隐式方程分别为：

$$\begin{cases}
x_1(\theta) = \dfrac{R}{4}\big(3\cos\theta - \cos 3\theta\big), \\[8pt]
x_2(\theta) = \dfrac{R}{4}\big(3\sin\theta - \sin 3\theta\big) = R\sin^3\theta,
\end{cases}
\qquad \left( x_1^2 + x_2^2 - \frac{R^2}{4} \right)^3 = \frac{27 R^4}{64}\, x_2^2! \tag{3.24}$$

**证明**：
由几何光学反射定律（等价于费马连接边界反射点最短光程的一阶变分驻点条件：切向动量连续，法向动量反向），入射单位向量 $\mathbf{d}_{\mathrm{in}} = (1, 0)$ 在单位外法向为 $\boldsymbol{\nu} = (\cos\theta, \sin\theta)$ 的内反射镜面上的反射单位向量为：

$$\mathbf{d}_{\mathrm{out}}(\theta) = \mathbf{d}_{\mathrm{in}} - 2\big(\mathbf{d}_{\mathrm{in}} \cdot \boldsymbol{\nu}(\theta)\big)\boldsymbol{\nu}(\theta) = \big(1 - 2\cos^2\theta,\; -2\sin\theta\cos\theta\big) = (-\cos 2\theta,\; -\sin 2\theta).$$

于是，从反射点 $(R\cos\theta, R\sin\theta)$ 出发走过欧氏距离 $s \ge 0$ 后的反射光线簇映射为：

$$\mathbf{x}(\theta, s) = \big( R\cos\theta - s\cos 2\theta,\; R\sin\theta - s\sin 2\theta \big).$$

（顺带注意：若从垂直于入射光的左侧基准平面 $x_1 = -R$ 起算总光程 $\ell$，入射段已走过光程 $R + R\cos\theta$，故总光程为 $\ell = R(1 + \cos\theta) + s$，等光程反射波前只需代入 $s = \ell - R(1 + \cos\theta)$ 即可精确绘出！）
计算反射光线映射 $(\theta, s) \mapsto \mathbf{x}(\theta, s)$ 的 $2 \times 2$ 雅可比行列式：

$$\begin{aligned}
\det \frac{\partial(x_1, x_2)}{\partial(\theta, s)} &= \det \begin{bmatrix} -R\sin\theta + 2s\sin 2\theta & -\cos 2\theta \\ R\cos\theta - 2s\cos 2\theta & -\sin 2\theta \end{bmatrix} \\
&= R(\sin\theta\sin 2\theta + \cos\theta\cos 2\theta) - 2s(\sin^2 2\theta + \cos^2 2\theta) = R\cos(2\theta - \theta) - 2s = R\cos\theta - 2s.
\end{aligned}$$

令雅可比行列式为零，立即解得每根反射光线抵达焦散包络面的精确反射后聚焦距离：**$s_*(\theta) = \frac{R}{2}\cos\theta \ge 0$**！将其代回 $\mathbf{x}(\theta, s)$，利用积化和差恒等式 $\cos\theta\cos 2\theta = \frac{1}{2}(\cos 3\theta + \cos\theta)$ 与倍角展开 $\cos\theta\sin 2\theta = 2\sin\theta\cos^2\theta = 2\sin\theta(1-\sin^2\theta)$：

$$x_1(\theta) = R\cos\theta - \frac{R}{4}(\cos 3\theta + \cos\theta) = \frac{R}{4}(3\cos\theta - \cos 3\theta), \qquad x_2(\theta) = R\sin\theta(1 - \cos^2\theta) = R\sin^3\theta.$$

最后消参检验隐式方程：因 $(3\cos\theta - \cos 3\theta)^2 + (3\sin\theta - \sin 3\theta)^2 = 10 - 6\cos 2\theta = 4 + 12\sin^2\theta$，故 $x_1^2 + x_2^2 = \frac{R^2}{4} + \frac{3R^2}{4}\sin^2\theta$，移项立方得 $(x_1^2 + x_2^2 - \frac{R^2}{4})^3 = \frac{27}{64}R^6 \sin^6\theta = \frac{27 R^4}{64} x_2^2$。证毕。 $\blacksquare$

> **【延伸视野：水底舞动光网与宇宙爱因斯坦十字引力透镜】**
> 同样的拉格朗日投影奇点原理，在从池塘到百亿光年宇宙深空的尺度上奏响着同一首几何交响曲：
> 1. **游泳池底的舞动光网（Dancing Caustics）**：微风吹皱的池面 $z = h(x_1, x_2, t)$ 相当于一块平滑起伏的随机相位折射板。阳光穿过水面后，在二维池底平面上的焦散集在结构稳定意义下**只能由一维折叠亮线（$A_2$ Fold）与零维三线交汇尖点（$A_3$ Cusp）编织而成**！你绝不会在随机波动的池底看到所有光线聚成孤立亮点的“完美球面透镜焦点”，因为完美点聚焦在奇点空间中具有无穷余维数，任何一丁点非轴对称水波扰动都会瞬间把点焦点撕裂张开成带尖点的闭合曲线网！
> 2. **宇宙引力透镜与爱因斯坦十字（Einstein Ring & Einstein Cross）**：在广义相对论弱场近似下，前景星系引力场等效于空间渐变折射率 $n(x) = 1 - \frac{2\Phi_{\mathrm{grav}}(x)}{c^2}$。若前景星系严格球对称且与背景类星体完全共轴，退化轴对称性使远方光线聚成完美的**爱因斯坦环（Einstein Ring）**；但真实星系总带有椭率或邻近星系潮汐四极矩扰动——正如水波撕裂点焦点一样，轴对称点焦散瞬间在观测天球平面上退简并张开为一颗拥有**四枚对称尖点的星形线（Astroid，钻石焦散）**！当背景类星体落在这颗钻石焦散内部时，地球上的望远镜沿着四条不同的费马极值光线同时看到同一个类星体的**四个明亮虚像**（著名的“爱因斯坦十字” Q2237+0305，实即燕尾/脐点多分支投影在宇宙学尺度上的辉煌实证！）。

#### 保结构双特征光线追踪计算原理与代码实现

在科学计算中，如何高精度模拟复杂连续渐变折射率介质（如大气温度梯度海市蜃楼或 Luneburg 球透镜）中的双特征光线簇、等光程燕尾波前与焦散包络？

诀窍在于**选对哈密顿函数的代数形式**！如果我们把程函方程写成 $F_1(x, p) = |p| - n(x) = 0$，虽然参数就是物理时间，但 $|p|$ 含有平方根且动能与势能未分离；反之，若在零水平集上乘以等价非零因子改取**二次型光学哈密顿量**：

$$H(x, p) := \frac{1}{2}\Big( |p|^2 - n(x)^2 \Big) = 0, \tag{3.25}$$

奇迹立即发生：此时的双特征正则方程 `(3.13)` 化为**完全可分离变量的标准牛顿力学哈密顿系统**（其中有效势能为 $V_{\mathrm{eff}}(x) = -\frac{1}{2}n(x)^2$）：

$$\frac{dx}{ds} = \nabla_p H = p, \qquad \frac{dp}{ds} = -\nabla_x H = \frac{1}{2}\nabla\big(n(x)^2\big) = n(x)\nabla n(x), \qquad \frac{du}{ds} = p \cdot \dot{x} = |p|^2 = n(x)^2!$$

因为动能 $\frac{1}{2}|p|^2$ 仅依赖 $p$、势能 $-\frac{1}{2}n(x)^2$ 仅依赖 $x$，我们无需使用有能量耗散漂移的普通欧拉或 RK4 算法，而是可以直接动用**二阶显式保辛 Störmer–Verlet（蛙跳）几何积分器**（详见第 30 章 §30.2）：它在离散网格上严格保持辛 2-形式 $dp \wedge dx$ 不变，使约束残差 $H(x_k, p_k) \approx 0$ 在上万步积分后依然锁死在极小有界带内，同步积分光程 $u_k$ 即可零失真捕捉波前折叠成燕尾的每一个细节！

下面给出对应 `outline.md` 计算实验主题 `sec03_05_coffee_cup_caustics.py` 的核心双模块计算代码（模块一：圆形咖啡杯反射光线簇与移动燕尾波前解析参数生成；模块二：连续渐变折射率海市蜃楼透镜的二阶保辛双特征光线与等光程波前追踪器）：

```python
import numpy as np

def coffee_cup_wavefronts_and_nephroid(R: float = 1.0, num_rays: int = 400,
                                       optical_paths: tuple = (1.1, 1.4, 1.7, 2.0, 2.3)):
    """
    计算圆形咖啡杯内壁 (x1^2 + x2^2 = R^2, x1 >= 0) 反射平行光线的肾形焦散与等光程燕尾波前
    """
    theta = np.linspace(-0.49 * np.pi, 0.49 * np.pi, num_rays)
    # 1. 反射点 r(theta) 与利用外法向 nu = (cos theta, sin theta) 算出的反射方向 d_out
    r_wall = np.stack([R * np.cos(theta), R * np.sin(theta)], axis=-1)
    d_out = np.stack([-np.cos(2.0 * theta), -np.sin(2.0 * theta)], axis=-1)

    # 2. 精确肾形焦散线 (Nephroid, 公式 3.24)
    nephroid = np.stack([
        0.25 * R * (3.0 * np.cos(theta) - np.cos(3.0 * theta)),
        R * (np.sin(theta) ** 3)
    ], axis=-1)

    # 3. 截取不同总光程 ell 处的反射波前 (自然展现燕尾自交与尖点滑行!)
    wavefronts = {}
    for ell in optical_paths:
        s_after_refl = ell - R * (1.0 + np.cos(theta))
        valid = s_after_refl >= 0.0
        wavefronts[ell] = r_wall[valid] + s_after_refl[valid, None] * d_out[valid]
    return r_wall, d_out, nephroid, wavefronts


def symplectic_eikonal_ray_tracer(x0: np.ndarray, p0: np.ndarray,
                                  n_and_grad_fn, ds: float = 0.005, steps: int = 800):
    """
    基于可分离哈密顿量 H(x,p) = 0.5*(|p|^2 - n(x)^2) 的二阶保辛 Störmer-Verlet 双特征光线追踪器
    参数:
        x0, p0        : 初始射线位置 (N, 2) 与满足 |p0| = n(x0) 的初始慢度动量 (N, 2)
        n_and_grad_fn : 返回折射率 n(x) (N,) 与梯度 nabla n(x) (N, 2) 的函数
    返回:
        traj_x, traj_p, traj_u : 光线轨迹 (steps+1, N, 2), 动量与累积光程 (steps+1, N)
    """
    N = x0.shape[0]
    traj_x = np.zeros((steps + 1, N, 2))
    traj_p = np.zeros((steps + 1, N, 2))
    traj_u = np.zeros((steps + 1, N))
    x, p, u = x0.copy(), p0.copy(), np.zeros(N)
    traj_x[0], traj_p[0] = x, p

    n_val, grad_n = n_and_grad_fn(x)
    force = n_val[:, None] * grad_n  # -nabla_x H = n(x) * nabla n(x)

    for k in range(1, steps + 1):
        # 半步动量踢 (Kick) -> 整步位置漂移与中点光程累加 (Drift) -> 半步动量踢 (Kick)
        p_half = p + 0.5 * ds * force
        x_next = x + ds * p_half
        u_next = u + ds * np.sum(p_half ** 2, axis=-1)  # du/ds = |p|^2

        n_val, grad_n = n_and_grad_fn(x_next)
        force = n_val[:, None] * grad_n
        p_next = p_half + 0.5 * ds * force

        x, p, u = x_next, p_next, u_next
        traj_x[k], traj_p[k], traj_u[k] = x, p, u
    return traj_x, traj_p, traj_u
```

![图 3.8：圆形咖啡杯肾形焦散线（Nephroid）与海市蜃楼连续渐变折射率焦散光线追踪](./img/fig_3_8.png)

*图 3.8 保结构双特征光线追踪下的自然界焦散奇观：咖啡杯肾形线与海市蜃楼视界。`(a)` 平行光束经圆形杯壁 $\Gamma_{\mathrm{cup}}$（外法向 $\boldsymbol{\nu}(\theta)$）内侧反射后，光线管雅可比退化包络出在 $(\frac{R}{2}, 0)$ 处带内指尖点的六次代数肾形焦散线（Nephroid），等光程波前 $\Sigma_\ell$（青色）折叠成滑行燕尾；`(b)` 采用二阶保辛 Störmer–Verlet 算法积分热边界层渐变折射率介质 $n(x_2)$ 的双特征正则方程，向上弯曲折返的光线簇包络出明亮的海市蜃楼焦散视界，清晰划分出光学暗影禁区与双路径虚像干涉区（波前 $\Sigma_u$ 在视界处同步折叠）。*

---

## 本章小结：物理—几何—分析对照表

本章沿着 V. I. Arnold 的现代几何纲领，将一阶完全非线性偏微分方程从枯燥的偏导消元彻底升华为接触流形与辛流形上的子流形编织与投影奇点科学。核心脉络汇总如下：

| 物理原型与控制方程 | 射丛 / 相空间几何结构 | 核心数学定理与解析工具 | 奇点形态与下游章节接口 |
| :--- | :--- | :--- | :--- |
| **几何光学程函方程**<br>$|\nabla u(x)| = n(x)$<br>及各向异性 $\| \nabla u \|_{F_x^*} = 1$ | 光学共形度量 $n(x)^2 dx^2$ 测地线；局部惠更斯速度球面 $\partial\mathcal{W}_x$ 与对偶慢度面极线配极 | **定理 3.1**：费马最短光程 $\Leftrightarrow$ 惠更斯外公切包络 $\Leftrightarrow$ 程函方程与斯涅尔弯曲定律 `(3.4)` | 光线汇聚处特征投影退化 $\to$ **第 4 章 §4.2**（双曲特征光锥）与 **第 24 章 §24.4**（自由曲面光学 Monge–Ampère 设计） |
| **一般完全非线性一阶方程**<br>$F(x, u, \nabla u) = 0$ | $(2n+1)$ 维一阶射丛 $J^1(\mathbb{R}^n)$；接触 1-形式 $\alpha = du - p\cdot dx$；切超平面族包络 **Monge 特征锥** `(3.9)` | **命题 3.1–3.2 & 定理 3.2**：接触最大不可积性（$\dim\mathcal{L}\le n$）；Charpit–Lagrange 特征带 `(3.10)` 与李导数接触闭合引理 | 横截性破缺或底投影折叠时经典单值解终结，高维 **Legendre 子流形** 依然光滑！ |
| **经典力学 Hamilton–Jacobi**<br>$\partial_t S + H(x, \nabla_x S, t) = 0$ | $2n$ 维余切丛辛流形 $(T^*\mathbb{R}^n, \omega = dp\wedge dx)$；双特征正则流 $\dot{x}=\nabla_p H,\ \dot{p}=-\nabla_x H$ | **定理 3.3**：辛形式守恒 $\Phi_t^*\omega = \omega$、刘维尔体积守恒与 **Lagrange 子流形** $L_t = \Phi_t(L_0)$ 全局光滑性 | 半经典极限 $e^{iS/\hbar}$ $\to$ **第 8 章 §8.2**（薛定谔波包）、**第 26 章 §26.3–§26.4**（FIO 与奇点传播）及 **第 30 章 §30.2**（辛算法） |
| **空间齐次凸哈密顿演化**<br>$\partial_t u + H(\nabla u) = 0$ | 凸函数上方图支撑超平面族对偶；基本解作用量碗族的热带半环下包络（Infimum Envelope） | **定理 3.4 & 定理 3.5**：Legendre–Fenchel 对合 $H^{**}=H$；**Hopf–Lax 公式** `(3.18)`、动态规划半群与全局 Lipschitz 解 | 凹折角碰撞存活（半凹屋脊）、凸尖谷瞬间稀疏抹圆 $\to$ **第 14 章 §14.2**（熵激波）与 **第 15 章 §15.2–§15.4**（粘性解与割迹 Cut Locus） |
| **高频波振幅输运与光学焦散**<br>$\nabla\cdot(A^2\nabla u) = 0$ | 光滑 Lagrange / Legendre 子流形自然投影 $\pi: (x,p)\mapsto x$ 的秩退化临界值集 $J = \det\frac{\partial x}{\partial y} = 0$ | **定理 3.6 & 命题 3.3**：光强反比雅可比定律 $I \propto |J|^{-1}$；**燕尾波前** `(3.22)`、半三次尖点焦散 `(3.23)` 与咖啡杯**肾形线** `(3.24)` | 有限波长衍射正则化 $\to$ **第 8 章 §8.3–§8.4**（稳相法退化曲率与 Airy 波包） |

---

## 精选分层习题

### 一、物理建模与解析求解

**习题 3.1（沙漠柏油路海市蜃楼的圆弧光线与全反射焦散高度）**
设二维竖直平面 $(x_1, x_2) \in \mathbb{R} \times [0, \frac{1}{\beta})$ 中，近地面空气受烈日炙烤膨胀变稀，使局部光速近地快、高空慢，按高度 $x_2$ 线性递减：$c(x_1, x_2) = c_0 (1 - \beta x_2)$（对应无量纲折射率 $n(x_2) = \frac{1}{1 - \beta x_2}$ 随高度递增，常数 $\beta > 0$，地面位于 $x_2 = 0$）。
1. 利用 `§3.1` 费马光线方程 `(3.4)`（或水平平移不变性导出的连续斯涅尔守恒量 $n(x_2)\cos\theta = k$，其中 $\theta$ 为光线切向与水平轴 $+x_1$ 的夹角），严格证明该介质中的所有非竖直几何光线在物理平面 $(x_1, x_2)$ 上全都是**向上弯曲的精确圆弧**，并求出圆心所在的水平基准线纵坐标！
2. 设观测者眼睛位于高度 $H_0 \in (0, \frac{1}{\beta})$ 处，向远处斜下方以俯角 $\theta_0 \in (0, \frac{\pi}{2})$ 望去。求使逆向追踪的视线光线在触碰滚烫柏油路面 $x_2 = 0$ 之前恰好能平滑向上弯曲折返射向天空（从而在路面上看到蓝天“积水”虚像！）的最大临界俯角 $\theta_{\mathrm{crit}}$。

> **【思路提示】**：在第一问中，由水平平移对称性知 $n(x_2)\frac{dx_1}{d\sigma} = n(x_2)\cos\theta(\sigma) = k > 0$，故 $\cos\theta = k(1 - \beta x_2)$。对弧长 $\sigma$ 求导并代入 $\frac{dx_2}{d\sigma} = \sin\theta$：$-\sin\theta \frac{d\theta}{d\sigma} = -k\beta \sin\theta \implies$ 曲率 $\frac{d\theta}{d\sigma} = +k\beta > 0$ 为严格正常数！这证明每条光线都是半径 $R = \frac{1}{k\beta}$、开口向上的圆弧，且由 $x_2(\theta) = \frac{1}{\beta} - R\cos\theta$ 知所有光线圆心整齐排列在高空水平线 $x_2 = \frac{1}{\beta}$ 上！在第二问中，光线最低折返点对应水平切向 $\theta = 0$，要求最低点高度 $x_{2,\min} \ge 0$ 等价于 $n(H_0)\cos\theta_0 = n(x_{2,\min})\cos 0 = \frac{1}{1 - \beta x_{2,\min}} \ge 1$，立即解得 $\cos\theta_0 \ge 1 - \beta H_0$，故临界俯角为 $\theta_{\mathrm{crit}} = \arccos(1 - \beta H_0)$！

**习题 3.2（Clairaut 完全非线性方程：切超平面族通解与奇异包络解）**
考察 $\mathbb{R}^n$ 上经典的 **Clairaut 一阶偏微分方程**：

$$u(x) = x \cdot \nabla u(x) + g\big(\nabla u(x)\big),$$

其中 $g \in C^2(\mathbb{R}^n)$ 为严格凸且超线性的已知光滑函数。
1. 将方程改写为 $F(x, u, p) = x \cdot p + g(p) - u = 0$，写出其 $(2n+1)$ 维 Charpit–Lagrange 特征带方程组 `(3.10)`，证明沿每条特征带必有 $\frac{dp}{ds} \equiv \mathbf{0}$，从而导出一族含 $n$ 个自由常数向量 $c \in \mathbb{R}^n$ 的仿射超平面经典解族（全积分 Complete Integral）$u_c(x) = c \cdot x + g(c)$。
2. 对上述超平面族 $\{u_c(x)\}_{c \in \mathbb{R}^n}$ 关于参数 $c$ 求包络曲面 $u_{\mathrm{env}}(x)$，证明 $u_{\mathrm{env}}(x) = -g^*(-x)$（其中 $g^*$ 为 $g$ 的 Legendre–Fenchel 共轭），验证 $u_{\mathrm{env}}$ 同样精确满足原 Clairaut 方程，并解释从射丛 $J^1(\mathbb{R}^n)$ 角度看为什么 $u_{\mathrm{env}}$ 对应的 Legendre 子流形不能由特征带横截积分单独某一条超平面得到（奇异积分 Singular Integral）！

> **【思路提示】**：在第一问中计算 $\nabla_x F = p$，$\partial_u F = -1$，代入 `(3.10)` 第三式奇迹般对消：$\frac{dp}{ds} = -p - p(-1) = \mathbf{0}$！但注意 $\nabla_p F = x + \nabla_p g(p)$：若在包络流形 $x + \nabla_p g(p) = \mathbf{0}$ 上，特征速度 $\dot{x} = \nabla_p F \equiv \mathbf{0}$ 发生驻点退化！在 $J^1(\mathbb{R}^n)$ 中，奇异解正是特征向量场 $\mathbf{X}_F$ 在 $\mathcal{E}_F$ 上的平衡点流形 $\{x = -\nabla_p g(p),\ u = g(p) - p\cdot\nabla_p g(p)\}$，它本身恰好构成一张光滑 $n$ 维 Legendre 子流形！

**习题 3.3（狂风中的森林山火蔓延：偏心椭圆惠更斯次波与各向异性程函方程）**
平坦草地上有一处点状火源在 $t = 0$ 点燃。若无风时火焰向四周等速推进速率为 $c_0 > 0$，现吹起恒定水平风场 $\mathbf{w} \in \mathbb{R}^2$（设风速 $|\mathbf{w}| < c_0$，否则逆风方向火线无法向后推进），使每一点在单位时间内激发的局部火线次波面变成被风整体吹偏的圆周 $\partial\mathcal{W} = \{ \mathbf{v} \in \mathbb{R}^2 : |\mathbf{v} - \mathbf{w}| = c_0 \}$。
1. 利用 `§3.1.2` 的极值支撑超平面原理 $\sup_{\mathbf{v} \in \partial\mathcal{W}} (p \cdot \mathbf{v}) = 1$（其中 $p = \nabla u(x)$，$u(x)$ 为火焰首达时刻），导出山火首达时间 $u(x)$ 满足的各向异性程函偏微分方程！
2. 求出点源起火（$u(0) = 0$）在时刻 $t > 0$ 的真实宏观火线前锋 $\Sigma_t = \{u(x) = t\}$，并在图上标出某点处火线外法向 $\frac{\nabla u}{|\nabla u|}$ 与真实火焰射线传播方向 $\mathbf{v}_*$ 的夹角偏差。

> **【思路提示】**：令 $\mathbf{v} = \mathbf{w} + c_0 \mathbf{e}$（$|\mathbf{e}| = 1$），则 $\sup_{|\mathbf{e}|=1} p \cdot (\mathbf{w} + c_0\mathbf{e}) = p \cdot \mathbf{w} + c_0 |p| = 1$，故各向异性程函方程为 $c_0 |\nabla u(x)| + \mathbf{w} \cdot \nabla u(x) = 1$！注意要求 $|p|\cdot c_0 = 1 - p\cdot\mathbf{w} > 0$（由 $|\mathbf{w}| < c_0$ 自动保证）。求点源解时，可将方程改写为含时波前演化或直接检验偏心圆锥函数 $u(x)$ 满足 $|x - u(x)\mathbf{w}| = c_0 u(x)$（两边平方解二次方程正根！），直观印证波法向 $p$ 与射线方向 $\mathbf{v}_* = \mathbf{w} + c_0 \frac{p}{|p|}$ 因风矢量 $\mathbf{w}$ 叠加而不再共线。

---

### 二、几何结构与先验估计证明

**习题 3.4（接触变换与射丛上的几何 Legendre 对偶同胚）**
在 $(2n+1)$ 维一阶射丛 $J^1(\mathbb{R}^n)$ 中，考察著名的**几何 Legendre 接触变换** $\mathcal{T} : J^1(\mathbb{R}^n) \to J^1(\mathbb{R}^n)$：

$$(X, U, P) = \mathcal{T}(x, u, p) := \big( p,\; p \cdot x - u,\; x \big).$$

1. 直接计算拉回接触形式 $\mathcal{T}^*(dU - P \cdot dX)$，证明它与原接触形式 $\alpha = du - p \cdot dx$ 仅差一个负号（即 $\mathcal{T}^*\alpha = -\alpha$），从而 $\mathcal{T}$ 严格保持接触超平面分布 $\ker\alpha$ 与全体 Legendre 子流形不变，且 $\mathcal{T} \circ \mathcal{T} = \operatorname{Id}$！
2. 利用该接触变换，将一阶完全非线性偏微分方程 $u - x \cdot \nabla u = f\big(x_1 + \partial_{x_1} u,\, \partial_{x_2} u\big)$（$x \in \mathbb{R}^2$）在对偶坐标 $(X, U, P)$ 下化简为关于对偶函数 $U(X)$ 的一阶拟线性/线性方程，体会“在原空间折叠多值的波前，在对偶动量空间可能展平为单值光滑函数 $U(X)$”的消奇点威力！

> **【思路提示】**：利用外微分莱布尼茨律计算 $dU - P \cdot dX = d(p \cdot x - u) - x \cdot dp = (p \cdot dx + x \cdot dp - du) - x \cdot dp = -(du - p \cdot dx) = -\alpha$，一行即证！对于第二问，代入 $x = P = \nabla_X U(X)$、$\nabla_x u = X$ 及 $x \cdot \nabla_x u - u = U(X)$，原方程瞬间降阶退化为关于 $U(X)$ 的拟线性甚至线性一阶方程 $-U = f(P_1 + X_1, X_2) = f(\partial_{X_1} U + X_1, X_2)$！

**习题 3.5（余切丛辛流形上的 Poisson 括号、李导数与诺特守恒量）**
在配备标准辛形式 $\omega = \sum_{i=1}^n dp_i \wedge dx_i$ 的余切丛 $T^*\mathbb{R}^n$ 上，对任意两个光滑可观测量 $f, g \in C^\infty(T^*\mathbb{R}^n)$，定义其 **Poisson 括号（Poisson Bracket）**为：

$$\{f, g\} := \omega(X_f, X_g) = \sum_{i=1}^n \left( \frac{\partial f}{\partial x_i}\frac{\partial g}{\partial p_i} - \frac{\partial f}{\partial p_i}\frac{\partial g}{\partial x_i} \right)$$

（注意符号约定：此处由 `§3.3.2` 中 $\iota_{X_f}\omega = -df \implies X_f = \nabla_p f \cdot \partial_x - \nabla_x f \cdot \partial_p$ 唯一确定，使得 $df(X_g) = \nabla_x f \cdot \nabla_p g - \nabla_p f \cdot \nabla_x g = \{f, g\}$！）。
1. 证明沿哈密顿流 $\Phi_t^H$ 的演化恒等式 $\frac{d}{dt}(f \circ \Phi_t^H) = \{f, H\} \circ \Phi_t^H$，由此给出函数 $f$ 为系统守恒量的充要条件 $\{f, H\} = 0$；
2. 证明向量场交换子恒等式 $[X_f, X_g] = -X_{\{f, g\}}$（连接第 26 章 §26.2 拟微分算子主象征交换子定理！）；
3. 若光学折射率 $n(x) = n(|x|)$ 具有球对称旋转不变性（例如地球分层大气或光纤截面），利用角动量分量 $L_{ij}(x, p) := x_i p_j - x_j p_i$ 与光学哈密顿量 $H(x, p) = \frac{1}{2}(|p|^2 - n(|x|)^2)$ 的 Poisson 括号为零，导出球对称分层介质中的 **Bouguer 光线折射守恒定律**：$r\, n(r) \sin\psi = \text{const}$（其中 $r = |x|$，$\psi$ 为光线与径向矢径 $x$ 的夹角）。

> **【思路提示】**：在第一问中直接由定义 $\frac{d}{dt}(f \circ \Phi_t^H) = df(X_H) = -\omega(X_f, X_H) = \omega(X_H, X_f)$（核对反对称号：$df(X_H) = \nabla_x f \cdot \nabla_p H - \nabla_p f \cdot \nabla_x H = \{f, H\}$！）。第二问利用恒等式 $\iota_{[X_f, X_g]}\omega = \mathcal{L}_{X_f}(\iota_{X_g}\omega) - \iota_{X_g}(\mathcal{L}_{X_f}\omega) = \mathcal{L}_{X_f}(-dg) - 0 = -d(dg(X_f)) = -d\{g, f\} = d\{f, g\} = -\iota_{X_{\{f,g\}}}\omega$，由 $\omega$ 非退化立得 $[X_f, X_g] = -X_{\{f,g\}}$！第三问注意到 $|x \wedge p| = |x||p|\sin\psi$，而在零能面 $H = 0$ 上 $|p| = n(r)$，角动量模长守恒直接给出 $r n(r)\sin\psi = \text{const}$！

**习题 3.6（Hopf–Lax 解的普适半凹性估计 Semiconcavity 与 Oleinik 熵界）**
设 $H \in C^2(\mathbb{R}^n)$ 满足一致严格凸性 $D^2 H(p) \ge \theta I_n > 0$（常数 $\theta > 0$），初值 $u_0 : \mathbb{R}^n \to \mathbb{R}$ **仅仅假设有界或 Lipschitz 连续（完全不需要假设 $u_0$ 二阶可微甚至不需要 $C^1$！）**。设 $u(x, t)$ 由 Hopf–Lax 公式 `(3.18)` 给出。
1. 证明对偶拉格朗日函数 $L = H^*$ 的 Hessian 矩阵具有一致上界：$D^2 L(v) \le \frac{1}{\theta} I_n$；
2. 固定任意 $t > 0$、$x \in \mathbb{R}^n$ 及位移向量 $z \in \mathbb{R}^n$，证明二阶中心差分单侧上界（**一致半凹性估计 Semiconcavity**）：

$$u(x + z, t) - 2 u(x, t) + u(x - z, t) \le \frac{|z|^2}{\theta t}!$$

并解释这一单侧二阶上界如何定量刻画了 `§3.4.2` 的几何现象：任何时刻 $t > 0$，$u(\cdot, t)$ 减掉光滑二次抛物面 $\frac{|x|^2}{2\theta t}$ 后必为**严格意义下的凹函数**——从而只允许存在向上拱起的屋脊折角（$D^2 u$ 含负无穷 Dirac 测度），绝对禁止出现任何向下凹陷的尖谷折角！（在一维情形下取 $p = u_x$，这正是第 14 章 §14.3 著名的 **Oleinik 单侧熵不等式** $\partial_x p(x, t) \le \frac{1}{\theta t}$！）

> **【思路提示】**：第一问由定理 3.4 的 $D^2 L(v) = [D^2 H(p)]^{-1}$ 立得特征值上界 $1/\theta$。第二问妙不可言：对中间点 $u(x, t)$ 取达到最小值的最优起点 $y_* \in \mathbb{R}^n$，使 $u(x, t) = u_0(y_*) + t L\!\left(\frac{x - y_*}{t}\right)$；而在估计 $u(x \pm z, t)$ 时，**故意不取它们各自的最优起点，而是统统强行代入同一个竞争起点 $y_*$**！于是 $u(x+z, t) + u(x-z, t) - 2u(x, t) \le t \Big[ L\!\left(\frac{x - y_* + z}{t}\right) + L\!\left(\frac{x - y_* - z}{t}\right) - 2 L\!\left(\frac{x - y_*}{t}\right) \Big]$——初值 $u_0(y_*)$ 被彻底相减消掉，一点粗糙度都不留！再对 $L$ 作二阶泰勒展开代入 $D^2 L \le \frac{1}{\theta} I_n$，三行证毕！

---

### 三、数值算法思想与计算探索

**习题 3.7（Maxwell 鱼眼透镜与 Luneburg 球透镜的保辛光线追踪验证）**
光学史上存在两款神奇的连续渐变折射率圆球透镜（设半径 $R = 1$）：
- **Maxwell 鱼眼透镜（1854）**：全平面折射率 $n_{\mathrm{Max}}(x) = \frac{2}{1 + |x|^2}$，从空间任一点 $x_0$ 向四面八方发出的所有光线，竟无一例外全部在对径共轭点 $-x_0 / |x_0|^2$ 处实现零像差完美重聚（无尖点焦散退化为理想点焦点，其背后几何本质是球面 $S^2$ 球极投影等距同构！）；
- **Luneburg 透镜（1944，现代隐身战机雷达龙勃透镜反射器原理）**：单位圆盘 $|x| \le 1$ 内折射率 $n_{\mathrm{Lun}}(x) = \sqrt{2 - |x|^2}$（圆外 $n \equiv 1$），任何一束从左侧射入单位圆的平行光线，在圆内弯曲后**全部精确聚焦在右侧圆周边界同一点 $(1, 0)$ 上**！

请基于 `§3.5.3` 的保辛 Störmer–Verlet 双特征积分器设计数值实验方案：
1. 推导上述两种折射率对应的有效势能力场 $-\nabla_x H = \frac{1}{2}\nabla(n(x)^2)$ 的显式解析表达式（惊奇发现 Luneburg 透镜在圆盘内的双特征方程竟然是纯线性的简谐振子 $\ddot{x} = -x$！）；
2. 分析若改用一阶显式欧拉格式积分 Maxwell 鱼眼透镜中的闭合圆周光线（如 $|x_0| = 1$ 沿切向发射），经过 50 圈后光线半径与哈密顿约束残差 $|H(x_k, p_k)|$ 会发生怎样的系统性失真，并与二阶 Störmer–Verlet 格式的长期保结构性质进行定量对比。

> **【思路提示】**：对 Luneburg 透镜，在 $|x| < 1$ 内 $n(x)^2 = 2 - |x|^2 \implies \frac{1}{2}\nabla(n^2) = -x$，故双特征方程为 $\frac{d^2 x}{ds^2} = -x$，所有光线在圆内都是椭圆弧！设平行光线在 $(- \cos\theta, \sin\theta)$ 入射，初动量 $p(0) = (1, 0)$（满足 $|p(0)|^2 = 1 = 2 - (\cos^2\theta + \sin^2\theta) = n^2$），解为 $x_1(s) = -\cos\theta \cos s + \sin s$，$x_2(s) = \sin\theta \cos s$——当 $s = \frac{\pi}{2}$ 时，**无论入射角 $\theta$ 是多少**，恒有 $x_1(\frac{\pi}{2}) = 1,\ x_2(\frac{\pi}{2}) = 0$！显式欧拉在相空间中放大面积元 $\det(I + ds\, J D^2 H) > 1$，使圆形轨道单调螺旋外扩逃逸，而辛格式保持闭合周期轨道稳定呼吸。

**习题 3.8（从 $O(N^2)$ 到严格 $O(N)$：快速 Legendre–Fenchel 变换求解 Hopf–Lax 包络）**
在 `§3.4.3` 的示范代码中，直接构造 $N \times N$ 作用量矩阵求最小值需要 $O(N^2)$ 内存与算力（若在二维 $1000 \times 1000$ 网格上直接广播则需要 $10^{12}$ 次运算而内存溢出！）。考察二次哈密顿方程 $\partial_t u + \frac{1}{2}|\nabla u|^2 = 0$：
1. 证明二维（及 $n$ 维）Hopf–Lax 公式具有**精确坐标维数分裂性质（Dimensional Splitting without Splitting Error）**：

$$\inf_{(y_1, y_2) \in \mathbb{R}^2} \left\{ u_0(y_1, y_2) + \frac{(x_1 - y_1)^2 + (x_2 - y_2)^2}{2t} \right\} = \inf_{y_2 \in \mathbb{R}} \left\{ \left( \inf_{y_1 \in \mathbb{R}} \left\{ u_0(y_1, y_2) + \frac{(x_1 - y_1)^2}{2t} \right\} \right) + \frac{(x_2 - y_2)^2}{2t} \right\};$$

2. 设计一维网格 $\{x_i\}_{i=1}^N$ 上的**抛物线下包络单调栈算法（Monotone Parabola Envelope Stack，亦称计算几何中的欧氏距离变换算法）**：利用任意两只不同顶点抛物碗 $w_{y_a}(x) = c_a + \frac{(x - y_a)^2}{2t}$ 与 $w_{y_b}(x) = c_b + \frac{(x - y_b)^2}{2t}$（$y_a < y_b$）**至多相交一次**（交点横坐标 $x_{ab} = \frac{y_a + y_b}{2} + t\frac{c_b - c_a}{y_b - y_a}$）的单调交叉性质，说明如何在**严格 $O(N)$ 步**内算出全体网格点上的精确 Hopf–Lax 解（进而结合第一问在严格 $O(N_1 N_2)$ 线性时间内精确求解二维无网格振荡折角波前！）。

> **【思路提示】**：按递增顺序遍历候选起点 $y_1 < y_2 < \cdots < y_N$，维护一个在某区间上真正能充当下包络冠军的抛物碗栈 $[y_{i_1}, y_{i_2}, \dots, y_{i_k}]$ 及其相邻分界交点 $x_{i_1, i_2} < \cdots < x_{i_{k-1}, i_k}$。每当新加入 $y_{\mathrm{new}}$ 时，算出它与栈顶抛物碗 $y_{i_k}$ 的交点 $x_{i_k, \mathrm{new}}$：若 $x_{i_k, \mathrm{new}} \le x_{i_{k-1}, i_k}$，说明旧栈顶抛物碗 $y_{i_k}$ 在所有位置都被 $y_{i_{k-1}}$ 和 $y_{\mathrm{new}}$ 联手压在上方、永远不可能夺冠，直接将其弹出栈顶！由于每个起点最多入栈一次、出栈一次，均摊复杂度严格为 $O(N)$！
