# 第 17 章：高维非线性色散方程——标度临界性、Strichartz 相空间限制与自聚焦坍缩

> *“在一维完全可积系统的精致温室之外，高维物理世界是一座没有无穷守恒律庇护的修罗场。在这里，色散效应拼命把波包向无穷远拆散摊薄，非线性自吸引效应则企图把能量向单个空间点挤压引爆；而裁决这场跨尺度生死博弈的最高法官，正是标度变换群与相空间超曲面的高斯曲率。”*

在第 16 章中，我们领略了非线性偏微分方程宇宙中最具秩序感的一幕：在一维空间里，Korteweg–de Vries（KdV）方程、Sine–Gordon 方程以及一维立方聚焦非线性薛定谔方程（1D Cubic NLS）凭借 Lax 对等谱变形与无穷多个对合守恒律，将相空间牢牢锁死在不变环面上。无论初始水丘或光脉冲经历多么剧烈的碰撞，它们既不会像第 14 章的无粘气体那样折叠破裂成激波，也不会在局部坍缩成无穷大奇点，而是化作一列永生不灭的孤立子从容穿过彼此。

然而，一旦我们将空间维数从 $n=1$ 推向真实的二维横截面（$n=2$）与三维物理空间（$n=3$），完全可积性的魔法便骤然消散。高维非线性薛定谔方程（Nonlinear Schrödinger Equation, NLS）与非线性波动方程（Nonlinear Wave Equation, NLW）不再拥有无穷多个高阶微分守恒量；诺特定理（第 1 章 §1.4）留给我们的唯余最基本的**质量守恒**、**动量守恒**与**哈密顿能量守恒**。脱离了可积约束的庇护后，高维非线性色散场展现出远比一维世界惊心动魄的动力学图景：一束在光纤（$n=1$）中能够稳定传输数千公里的强激光脉冲，一旦射入三维大块玻璃或空气介质（横截面 $n=2$），只要输入功率越过一道毫厘不差的临界门槛，光斑就会在短短几厘米内自我坍缩成针尖般的等离子体细丝，瞬间击穿光学晶体；一团冷却到纳开尔文温区的玻色–爱因斯坦凝聚态原子云，只需通过外磁场将原子间等效散射长度从正值微调为负值，整团物质波便会猛烈内爆并喷射出原子流（物理学家戏称为“玻色新星” Bosenova）。

为了在缺乏精确求解公式的高维荒原中建立严格的数学秩序，以 Jean Bourgain、Carlos Kenig、Frank Merle 与陶哲轩（Terence Tao）等学者为代表的现代调和分析与偏微分方程学派，锻造出了一套深刻融合对称性、微分几何与多尺度分析的核心方法论。本章将沿着四条逻辑主线系统展开这套现代利器：
1. **标度罗盘定乾坤（`§17.1`）**：利用保持方程不变的自然标度变换群，测试已知守恒量在精细尺度 $\lambda \to \infty$ 下的强弱演化，一举划定次临界、质量临界、能量临界与超临界的物理版图；
2. **相空间曲率换可积性（`§17.2`）**：揭示自由色散演化如何在时空频率空间中将傅里叶支集钉死在具有非零曲率的抛物面或光锥上，结合 Stein–Tomas 限制几何、$TT^*$ 对偶技巧与分数次积分导出 **Strichartz 时空混合范数估计**，以此驱动局部适定性压缩不动点；
3. **转动惯量凹性与自聚焦坍缩（`§17.3`）**：在聚焦吸引情形下推导 **Glassey Virial 恒等式**，用开口向下的抛物线几何一锤定音证明负能量光滑解的有限时间爆破，并精确解剖二维激光自聚焦中的 Weinstein 最佳常数与 **Townes 基态孤子阈值**；
4. **径向扩张单调流与集中紧性前沿（`§17.4`–`§17.5`）**：在散焦排斥情形下构造 **Morawetz 径向乘子恒等式**证明远场渐近自由化（散射），并登高瞭望 21 世纪攻克能量临界难题的 **Kenig–Merle 集中紧性与极小爆破元素刚性纲领**。

---

## 17.1 标度律即是命运：次临界、质量临界、能量临界与超临界的物理版图

### 17.1.1 三个高维物理现场：超冷原子凝聚、强激光成丝与相对论标量场

在动笔写下抽象的幂次非线性项之前，我们先走进三个横跨量子物理、非线性光学与相对论场论的真实实验现场，看清高维非线性色散方程中每一项的物理身世与竞争指向。

**现场一：超冷原子玻色–爱因斯坦凝聚态（BEC）与 Gross–Pitaevskii 方程**  
当数百万个稀薄碱金属玻色子（如 $^{87}\mathrm{Rb}$、$^{23}\mathrm{Na}$ 或 $^7\mathrm{Li}$）在磁光阱中被激光与蒸发冷却至绝对零度以上百亿分之一开尔文（$\sim 100\,\mathrm{nK}$）时，单个原子的热德布罗意波长膨胀至超越原子平均间距，几乎所有玻色子雪崩式地跌入同一个单粒子量子基态，凝聚成一团宏观尺度可见的“超级原子物质波” $\psi(x,t)$。在低温稀薄极限下，两体短程范德瓦尔斯相互作用可用费米赝势 $V_{\mathrm{int}}(x-y) = g\,\delta(x-y)$ 精确等效，耦合常数 $g = \frac{4\pi\hbar^2 a_s}{m}$ 完全由原子质量 $m$ 与 $s$-波散射长度 $a_s$ 决定。在零外势自由空间中，多体哈密顿量的平均场 Hartree 变分驻点给出三维 **Gross–Pitaevskii（GP）方程**：

$$
i\hbar \partial_t \psi + \frac{\hbar^2}{2m}\Delta \psi = g |\psi|^2 \psi, \qquad (x,t) \in \mathbb{R}^3 \times \mathbb{R}.
$$

实验物理学家最美妙的调控旋钮在于 **Feshbach 磁共振**：外加偏置磁场可以连续改变散射长度 $a_s$ 的大小乃至正负号！
- 当 $a_s > 0$（如常态 $^{87}\mathrm{Rb}$，对应 $g > 0$）时，原子间表现为**有效硬球排斥**，凝聚体倾向于向外膨胀摊平，与量子动能色散项 $\frac{\hbar^2}{2m}\Delta\psi$ 携手抑制高密度堆积，这称为**散焦（Defocusing）机制**；
- 当 $a_s < 0$（如 $^7\mathrm{Li}$ 或经 Feshbach 共振反转后的 $^{85}\mathrm{Rb}$，对应 $g < 0$）时，原子间表现为**有效相互吸引**，密度越高的区域势阱越深，吸引周围更多物质波向中心汇聚，与量子色散展宽展开针锋相对的拉锯战，这称为**聚焦（Focusing）机制**。2001 年 JILA 实验室的 Wieman 团队正是将 $^{85}\mathrm{Rb}$ 凝聚体的 $a_s$ 瞬间调为负值，亲眼目睹了物质波云在几毫秒内剧烈向心坍缩爆炸的“Bosenova”奇观。

**现场二：兆瓦级强激光在 Kerr 介质中的自聚焦成丝（Optical Kerr Self-Focusing）**  
考虑一束角频率为 $\omega_0$、波数为 $k_0 = n_0 \omega_0 / c$ 的单色强激光沿纵向光轴 $z$ 射入各向同性电介质（空气、水或熔融石英玻璃）。将电场实部表为慢变复包络调制 $\mathbf{E}(x,y,z,t) = \operatorname{Re}\big\{\psi(x,y,z)e^{i(k_0 z - \omega_0 t)}\big\}\mathbf{e}_x$。在强光场作用下，介质原子电子云发生非谐极化，折射率不再是常数 $n_0$，而是随局部光强 $|\psi|^2$ 线性抬升（光学 Kerr 效应）：

$$
n_{\mathrm{opt}}(\psi) = n_0 + n_2 |\psi|^2, \qquad n_2 > 0.
$$

这一公式藏着一个极其直观的几何光学陷阱：高斯激光束中心轴线处光强 $|\psi|^2$ 最大，因而中心折射率最高、光波相速度 $c/n_{\mathrm{opt}}$ 最慢；而光束边缘光强弱、折射率低、相速度更快！原本平坦的等相波前在穿过介质时，中心滞后、边缘超前，波前向内凹陷弯曲——**强激光束竟在均匀玻璃内部自己给自己雕刻出了一枚连续汇聚的凸透镜**！在傍轴近似（$|\partial_z^2 \psi| \ll k_0 |\partial_z \psi|$）下，三维亥姆霍兹方程约化为以纵向传播距离 $z$ 扮演“演化时间”、二维横截面 $(x,y) \in \mathbb{R}^2$ 扮演空间变量的二维立方聚焦 NLS：

$$
2i k_0 \partial_z \psi + (\partial_x^2 + \partial_y^2)\psi + 2 k_0^2 \frac{n_2}{n_0}|\psi|^2 \psi = 0.
$$

这里横向拉普拉斯 $\Delta_\perp \psi = (\partial_x^2 + \partial_y^2)\psi$ 代表试图把光斑扩大的夫琅禾费衍射，而 $+|\psi|^2\psi$ 代表试图把光斑箍缩成一点的 Kerr 自聚焦。为什么第 16 章 §16.5 的一维光纤（$n=1$）中衍射总能稳稳拉住自聚焦形成稳定光孤子，而二维横截面（$n=2$）中光束一旦超过临界功率就必然坍缩击穿介质？答案就藏在稍后即将揭晓的维数标度律之中。

**现场三：相对论非线性标量场（NLW）**  
在粒子物理与宇宙学中，配备幂次自相互作用势 $V(\phi) = \frac{\mu}{p+1}|\phi|^{p+1}$ 的实值或复值相对论标量场，在东海岸洛伦兹号差 $(-,+,+,\dots,+)$ 与光速归一化 $c=1$ 下满足半线性波动方程：

$$
\Box u + \mu |u|^{p-1}u = 0, \qquad \Box = \partial_t^2 - \Delta, \quad (x,t) \in \mathbb{R}^n \times \mathbb{R}.
$$

特别是在四维闵可夫斯基时空（空间维数 $n=3$）中，四次自耦合势 $V(\phi) = \frac{\lambda}{4}\phi^4$（希格斯场原型，对应 $p=3$）与六次自耦合势 $V(\phi) = \frac{\lambda}{6}\phi^6$（对应 $p=5 = 1 + \frac{4}{3-2}$）构成了量子场论可重整化分类的经典分界线。

---

### 17.1.2 统一模型、诺特守恒量与自然标度变换群

将上述物理系统的物理常数无量纲归一化后，我们聚焦于全空间 $\mathbb{R}^n$（$n \ge 1$）上的**幂次半线性薛定谔方程（Power-type NLS）**初值问题：

$$
\left\{
\begin{aligned}
&i\partial_t u + \Delta u = \mu |u|^{p-1} u, \qquad (x,t) \in \mathbb{R}^n \times \mathbb{R}, \\
&u(x,0) = u_0(x), \qquad\qquad\quad\ \, x \in \mathbb{R}^n,
\end{aligned}
\right. \tag{17.1}
$$

其中 $u : \mathbb{R}^n \times \mathbb{R} \to \mathbb{C}$ 为复值波场，非线性幂指数 $p > 1$，符号参数 $\mu \in \{+1, -1\}$ 严格区分两类相反的物理机制：
- **$\mu = +1$（散焦排斥 Defocusing）**：方程可写为量子力学标准形式 $i\partial_t u = (-\Delta + |u|^{p-1})u$，非线性项充当正的排斥势垒，与正椭圆动能算子 $-\Delta \ge 0$ 符号协同；
- **$\mu = -1$（聚焦吸引 Focusing）**：方程化为 $i\partial_t u + \Delta u + |u|^{p-1}u = 0$，即 $i\partial_t u = (-\Delta - |u|^{p-1})u$，非线性项充当随振幅加深而自我强化的负吸引势阱，与 $-\Delta$ 迎面相撞。

依据第 1 章 §1.4 的诺特定理，方程 (17.1) 是无穷维辛流形上的哈密顿系统，其三大基本连续对称性自动生成三个不随时间变化的守恒泛函（对充分光滑速降的解成立）：

1. **$U(1)$ 规范相位旋转对称性** $u \mapsto e^{i\theta}u$ $\implies$ **质量（或总粒子数/光束总功率）守恒**：
   $$
   M(u(t)) := \int_{\mathbb{R}^n} |u(x,t)|^2\,dx = M(u_0); \tag{17.2}
   $$
   （验证：将方程 (17.1) 乘以 $\bar{u}$ 取虚部，由 $\operatorname{Im}(\bar{u}\Delta u) = \nabla\cdot\operatorname{Im}(\bar{u}\nabla u)$ 及实值性 $\operatorname{Im}(\mu |u|^{p+1}) = 0$ 积分即得 $\frac{d}{dt}M(u(t)) = 0$。）

2. **空间平移对称性** $u(x,t) \mapsto u(x - x_0, t)$ $\implies$ **总线性动量守恒**：
   $$
   \mathbf{P}(u(t)) := \operatorname{Im}\int_{\mathbb{R}^n} \bar{u}(x,t)\nabla u(x,t)\,dx = \mathbf{P}(u_0); \tag{17.3}
   $$

3. **时间平移对称性** $u(x,t) \mapsto u(x, t - t_0)$ $\implies$ **哈密顿总能量守恒**：
   $$
   E(u(t)) := \int_{\mathbb{R}^n} \left( \frac{1}{2}|\nabla u(x,t)|^2 + \frac{\mu}{p+1}|u(x,t)|^{p+1} \right) dx = E(u_0). \tag{17.4}
   $$
   （验证：将方程 (17.1) 乘以 $\partial_t \bar{u}$ 取实部，注意到 $\operatorname{Re}(i|\partial_t u|^2) = 0$，分部积分给出 $-\frac{d}{dt}\int \frac{1}{2}|\nabla u|^2\,dx = \frac{d}{dt}\int \frac{\mu}{p+1}|u|^{p+1}\,dx$，移项即证 $\frac{d}{dt}E(u(t)) = 0$。）

除了保持质量或能量守恒的等距对称群之外，纯幂次方程 (17.1) 还拥有一项威力无穷的非等距对称性——**自然标度变换群（Natural Scaling Group）**（第 1 章 §1.5）。设想我们对空间坐标放大 $\lambda > 0$ 倍：由于线性薛定谔主部 $i\partial_t + \Delta$ 中一阶时间导数必须与二阶空间导数同阶缩放，时间坐标必须按抛物律放大 $\lambda^2$ 倍，即 $(x,t) \mapsto (\lambda x, \lambda^2 t)$。令待定振幅缩放为 $u_\lambda(x,t) = \lambda^\alpha u(\lambda x, \lambda^2 t)$，代入方程 (17.1) 检验各项的 $\lambda$ 幂次：

$$
i\partial_t u_\lambda + \Delta u_\lambda = \lambda^{\alpha + 2}(i\partial_t u + \Delta u)(\lambda x, \lambda^2 t), \qquad \mu |u_\lambda|^{p-1}u_\lambda = \lambda^{p\alpha}\mu\big(|u|^{p-1}u\big)(\lambda x, \lambda^2 t).
$$

令左右两端幂指数严格相等 $\alpha + 2 = p\alpha$，立即唯一解出 $\alpha = \frac{2}{p-1}$！由此得到保持 NLS 方程 (17.1) 解集合严格不变的单参数标度群：

$$
u_\lambda(x,t) := \lambda^{\frac{2}{p-1}} u(\lambda x, \lambda^2 t), \qquad \lambda > 0. \tag{17.5}
$$

让我们细细品味变换 (17.5) 的物理动作：当参数 $\lambda \gg 1$ 趋向无穷大时，若原初值 $u_0(x)$ 是一个空间宽度为 $O(1)$、振幅为 $O(1)$、寿命为 $T$ 的标准波包，则重标度后的解 $u_\lambda$ 就变成了一个**空间宽度被挤压至极微观尺度 $\lambda^{-1} \ll 1$、峰值振幅暴涨至 $\lambda^{\frac{2}{p-1}} \gg 1$、而演化寿命被急剧浓缩至 $\lambda^{-2}T \ll 1$ 的尖峰脉冲**！

---

### 17.1.3 临界 Sobolev 指数 $s_c$ 与五重命运分水岭

现在提出整个现代非线性色散 PDE 最核心的发问：**当一个波形试图沿着方程允许的自然标度轨道 (17.5) 向微观尺度 $\lambda \to \infty$ 无限挤压尖峰化（即试图制造局部奇点爆破）时，我们手头仅有的质量守恒 $M(u)$ 与能量守恒 $E(u)$ 究竟能不能拦住它？**

为统一丈量不同阶导数的缩放尺度，我们计算重标度初值 $u_{0,\lambda}(x) = \lambda^{\frac{2}{p-1}}u_0(\lambda x)$ 在齐次 Sobolev 空间 $\dot{H}^s(\mathbb{R}^n)$（其范数由傅里叶变换定义为 $\|f\|_{\dot{H}^s}^2 = (2\pi)^{-n}\int_{\mathbb{R}^n} |\xi|^{2s}|\hat{f}(\xi)|^2\,d\xi$，参见第 10 章 §10.3 与第 11 章 §11.2）下的范数变化。利用傅里叶伸缩律 $\widehat{u_{0,\lambda}}(\xi) = \lambda^{\frac{2}{p-1}-n}\hat{u}_0(\lambda^{-1}\xi)$ 并作换元 $\eta = \lambda^{-1}\xi$（$d\xi = \lambda^n d\eta$），一行积分即可算出：

$$
\|u_{0,\lambda}\|_{\dot{H}^s(\mathbb{R}^n)} = \lambda^{s + \frac{2}{p-1} - \frac{n}{2}} \|u_0\|_{\dot{H}^s(\mathbb{R}^n)}. \tag{17.6}
$$

令幂指数归零，一个统摄全局的特征数破茧而出：

**定义 17.1（NLS 标度临界 Sobolev 指数）**  
对 $n$ 维空间中的 $p$ 次幂非线性薛定谔方程 (17.1)（$p > 1$），称实数

$$
s_c := \frac{n}{2} - \frac{2}{p-1} \tag{17.7}
$$

为该方程的**标度临界正则性指数（Scaling-Critical Sobolev Index）**。齐次空间 $\dot{H}^{s_c}(\mathbb{R}^n)$ 是唯一一个使初值范数在自然标度群 (17.5) 下严格尺度不变（$\|u_{0,\lambda}\|_{\dot{H}^{s_c}} \equiv \|u_0\|_{\dot{H}^{s_c}}$）的 $L^2$ 型 Sobolev 空间。

> **【几何透视：双曲 NLW 与抛物 NLS 共享同一个空间临界指数 $s_c$】**  
> 若对相对论半线性波动方程 $\Box u + \mu |u|^{p-1}u = 0$ 施以双曲等比例时空缩放 $(x,t) \mapsto (\lambda x, \lambda t)$，由于 $\Box = \partial_t^2 - \Delta$ 仍是二阶齐次微分算子，保持方程不变的标度变换为 $u_\lambda(x,t) = \lambda^{\frac{2}{p-1}}u(\lambda x, \lambda t)$。此时初值对 $(u_0, u_1) = (u(\cdot,0), \partial_t u(\cdot,0))$ 在能量型积空间 $\dot{H}^s(\mathbb{R}^n) \times \dot{H}^{s-1}(\mathbb{R}^n)$ 中的范数同样按 $\lambda^{s - s_c}$ 缩放，其中 $s_c = \frac{n}{2} - \frac{2}{p-1}$ 与 (17.7) 分毫不差！区别仅在于：波动方程不守恒 $L^2$ 质量，其相对论能量对应 $s=1$（能量临界指数同为 $p = 1 + \frac{4}{n-2}$），而洛伦兹光锥共形对称性则对应半阶导数 $s_c = \frac{1}{2}$ 处的**共形临界指数** $p_{\mathrm{conf}} = 1 + \frac{4}{n-1}$。

将守恒质量 $M(u) = \|u\|_{L^2}^2 = \|u\|_{\dot{H}^0}^2$（对应 $s=0$）与守恒能量 $E(u)$（动能项对应 $s=1$，且势能项 $\int |u_\lambda|^{p+1}\,dx = \lambda^{\frac{2(p+1)}{p-1}-n}\int |u|^{p+1}\,dx = \lambda^{2(1-s_c)}\int |u|^{p+1}\,dx$ 与动能项 $\|\nabla u_\lambda\|_{L^2}^2$ 具有**完全相同的缩放幂次**！）代入 (17.6)，我们立即得到两把标尺随压缩倍数 $\lambda \to \infty$ 的精确响应关系：

$$
M(u_\lambda) = \lambda^{-2 s_c} M(u), \qquad E(u_\lambda) = \lambda^{2(1 - s_c)} E(u). \tag{17.8}
$$

对照公式 (17.8) 中 $\lambda$ 的指数正负，高维 NLS 方程的全部非线性版图瞬间被切分为疆界分明的五大物理区域：

1. **质量次临界区（Mass-Subcritical）：$s_c < 0 \iff 1 < p < 1 + \frac{4}{n}$**  
   此时 $-2s_c > 0$。当波形向精细尺度挤压（$\lambda \to \infty$）时，建造一个符合方程标度律的微观尖峰所需消耗的质量 $M(u_\lambda) = \lambda^{-2s_c}M(u) \to +\infty$ 趋向无穷大！反过来看，真实解的质量 $M(u(t)) \equiv M(u_0) < \infty$ 永远固定有限，因此**哪怕在聚焦吸引（$\mu = -1$）情形下，仅靠质量守恒就能彻底封死自相似尖峰坍缩的通道**！例如第 16 章 §16.5 的一维光纤立方 NLS（$n=1, p=3 < 1 + \frac{4}{1} = 5$，$s_c = -\frac{1}{2} < 0$）就安稳地坐落在这一温床中，任意 $H^1(\mathbb{R})$ 光脉冲永远全局光滑存在，绝不爆破。

2. **质量临界红线（Mass-Critical / $L^2$-Critical）：$s_c = 0 \iff p = 1 + \frac{4}{n}$**  
   此时 $M(u_\lambda) \equiv M(u)$ 严格尺度不变！把一个给定波包在空间中压缩一万倍、振幅抬高至 $\lambda^{n/2}$ 倍，它的总质量竟然分文不增！质量守恒在大尺度与极微观尺度之间失去了对尺度的分辨力。其最著名的物理化身正是 $n=2, p=3$ 的**二维立方 Kerr 激光自聚焦方程**（以及 $n=1$ 五次 NLS、$n=3$ 的 $p=7/3$ NLS）。正如我们将在 `§17.3` 严格证明的那样：在聚焦情形下，此时涌现出一个极其锐利的**基态质量阈值 $\|Q\|_{L^2}$**——初值质量低于它则色散获胜全局铺开，高于它则非线性获胜引发有限时间针尖坍缩！

3. **质量超临界—能量次临界过渡带（Intercritical）：$0 < s_c < 1 \iff 1 + \frac{4}{n} < p < 1 + \frac{4}{n-2}$（当 $n=1,2$ 时上界为 $+\infty$）**  
   此时 $-2s_c < 0$ 而 $2(1-s_c) > 0$。随着 $\lambda \to \infty$，微观尖峰的质量 $M(u_\lambda) \to 0$（质量守恒已无力阻止局部坍缩！），但微观尖峰所需的能量 $E(u_\lambda) = \lambda^{2(1-s_c)}E(u) \to +\infty$ 仍趋向无穷！最典型的代表是 $n=3, p=3$（$s_c = \frac{1}{2}$）的**三维玻色–爱因斯坦凝聚 GP 方程**。在这一区域，符号 $\mu = \pm 1$ 造成了天壤之别的命运分岔：
   - 若为**散焦排斥（$\mu = +1$）**，正定能量守恒 $\|\nabla u(t)\|_{L^2}^2 \le 2E(u_0) < \infty$ 构筑起一道铜墙铁壁，任何微观尖峰因耗能无穷大而被彻底禁止，任意有限能量初值必全局光滑存在并最终散射；
   - 若为**聚焦吸引（$\mu = -1$）**，能量 $E(u)$ 中动能与负势能异号相减！波包可以一边让梯度 $|\nabla u|\to\infty$，一边让负势能 $-\frac{1}{p+1}\int |u|^{p+1}\to -\infty$ 精确买单，从而保持总能量 $E(u_0)$ 恒定不变地滑向有限时间爆破（这正是 $^{85}\mathrm{Rb}$ 凝聚体 Bosenova 内爆的数学根源！）。

4. **能量临界悬崖（Energy-Critical / $\dot{H}^1$-Critical）：$s_c = 1 \iff p = 1 + \frac{4}{n-2} = \frac{n+2}{n-2}$（$n \ge 3$）**  
   注意 $p+1 = \frac{2n}{n-2} = 2^*$ 恰好踩在第 11 章 §11.2 Rellich–Kondrachov 紧嵌入刚刚破裂的 **Sobolev 临界嵌入指数**上！最著名的实例是三维五次方程 $i\partial_t u + \Delta u = \mu |u|^4 u$（$n=3, p=5$）与四维三次方程（$n=4, p=3$）。此时 $E(u_\lambda) \equiv E(u)$ 精确尺度不变：**即便是在散焦排斥（$\mu = +1$）、动能 $\|\nabla u(t)\|_{L^2}^2 \le 2E(u_0)$ 全局有界的绝佳情形下，初等能量估计也无法排除有限份能量向无穷小尺度 $\lambda^{-1} \to 0$ 浓缩成“能量气泡（Energy Bubble）”而引发奇点的可能性！** 攻克这一临界悬崖耗费了调和分析学界近二十年的心血（详见 `§17.5`）。

5. **能量超临界荒原（Energy-Supercritical）：$s_c > 1 \iff p > \frac{n+2}{n-2}$（$n \ge 3$）**  
   此时连能量也在精细尺度下退化变弱：$E(u_\lambda) = \lambda^{2(1-s_c)}E(u) \to 0$（$\lambda \to \infty$）！这意味着理论上波包只需分出无穷小的一丁点能量，就足以在微观尺度上喂养出一个振幅无穷大的爆破尖刺，所有已知守恒律在紫外高频端全面失明（与第 20 章三维 Navier–Stokes 千禧年难题同属超临界硬骨头）。事实上，Merle–Raphaël–Rodnianski–Szeftel（2022）的里程碑工作已严格证明，即使在散焦排斥（$\mu = +1$）的能量超临界区（如高维特定超临界幂次），光滑球对称初值竟然也能通过类流体可压缩内爆机制自发产生有限时间爆破！

> **【物理洞察：紫外精细尺度下“谁是老大”的摄动判据】**  
> 陶哲轩将上述标度分类凝练为一句极富物理直觉的格言：**在给定守恒范数 $\dot{H}^s$ 的约束下，比较 $s$ 与 $s_c$ 的大小，等价于询问在极短波长、极短时间的紫外微观尺度上，究竟是线性色散算子 $\Delta u$ 主导，还是非线性相互作用 $|u|^{p-1}u$ 主导。** 当 $s > s_c$（次临界）时，尺度越细小，受守恒律压制的振幅增长越追不上二阶导数 $\Delta$ 的放大，微观世界由线性色散统治，非线性只是温顺的低阶微扰；当 $s = s_c$（临界）时，线性色散与非线性作用在所有尺度上势均力敌、寸步不让；当 $s < s_c$（超临界）时，尺度越小非线性越凶猛，线性色散沦为无力回天的旁观者。

![图 17.1：非线性薛定谔方程的标度相图与临界分水岭版图](./img/fig_17_1.png)

*图 17.1：非线性薛定谔方程 $i\partial_t u + \Delta u = \mu |u|^{p-1}u$ 的标度临界分类版图。(a) 维数—幂次 $(n,p)$ 相图：质量临界线 $p=1+4/n$ 与能量临界线 $p=1+4/(n-2)$ 将非线性色散世界划分为五大动力学疆域，同为三次非线性（$p=3$）时随维数从 $n=1$ 升至 $n=2, 3, 4$ 依次跨越质量次临界、质量临界、过渡带直至能量临界；(b) 三维空间（$n=3$）中临界 Sobolev 指数 $s_c(p)$ 与守恒律阶数 $s=0, 1$ 的几何交点。*

![图 17.2：同一波形沿自然标度轨道压缩时的质量与能量演化对比](./img/fig_17_2.png)

*图 17.2：自然标度变换群轨道与精细尺度守恒量成本对比。(a) 波包沿保持方程不变的标度轨道向微观尺度 $\lambda \to \infty$ 挤压尖峰化；(b) 三维空间（$n=3$）中建造微观尖峰所需的归一化能量 $E(u_\lambda)/E(u_1)$ 随 $\lambda$ 的幂律演化：次临界区（$s_c < 1$）尖峰成本冲向无穷大从而被有限守恒能量封杀，临界线（$s_c = 1, p=5$）成本恒定不变打开气泡浓缩通道，超临界区（$s_c > 1, p=7$）尖峰成本反而衰减归零。*

---

## 17.2 相空间曲率换取可积性：Strichartz 估计与局部适定性压缩映射

### 17.2.1 低正则性求解的壁垒：单一时刻幺正算子的“零增益”困境

划清标度版图后，我们的第一项严格数学任务是证明：给定物理上自然的有限质量初值 $u_0 \in L^2(\mathbb{R}^n)$ 或有限能量初值 $u_0 \in H^1(\mathbb{R}^n)$，初值问题 (17.1) 至少在一段短时间 $[0,T]$ 内存在唯一的解。

按照第 6 章 §6.4 与第 8 章 §8.2 的常数变易法（Duhamel 原理），微分方程 (17.1) 在分布意义下等价于积分方程

$$
u(t) = \Phi(u)(t) := e^{it\Delta} u_0 - i\mu \int_0^t e^{i(t-s)\Delta}\big(|u(s)|^{p-1}u(s)\big)\,ds, \tag{17.9}
$$

其中 $e^{it\Delta}$ 是第 8 章 §8.2 详细研究过的自由线性薛定谔幺正传播群。如果我们试图模仿常微分方程 Picard 定理，直接在固定时间切片的能量空间 $C([0,T]; H^1(\mathbb{R}^n))$ 中对映射 $\Phi$ 施展 Banach 压缩不动点原理，立刻就会在三维物理空间（$n=3$）撞上一堵高墙！

以三维 BEC 的三次方程（$n=3, p=3$）为例：为估计积分项在 $H^1(\mathbb{R}^3)$ 中的范数，由于任意单一时刻 $s \mapsto t$ 上传播子 $e^{i(t-s)\Delta}$ 仅仅是 $H^1(\mathbb{R}^3)$ 上的等距同构（既不损失也不增益任何导数或可积性！），我们被迫直接在固定时刻估计非线性项 $\||u(s)|^2 u(s)\|_{H^1(\mathbb{R}^3)}$。求一次空间梯度产生 $|u|^2 |\nabla u|$，若想用 $\|\nabla u\|_{L^2}$ 控制它，就需要把 $|u|^2$ 提出 $L^\infty(\mathbb{R}^3)$ 范数；然而第 11 章 §11.2 的 Sobolev 标度罗盘早已发出警告：**在三维空间中，$H^1(\mathbb{R}^3)$ 最多只能嵌入到 $L^6(\mathbb{R}^3)$，绝不嵌入 $L^\infty(\mathbb{R}^3)$（如光滑截断的 $|x|^{-1/3} \in H^1(\mathbb{R}^3)$ 在原点发散至无穷大）！** 更糟的是，哪怕只看 $L^2(\mathbb{R}^n)$ 初值，单一时刻算子 $e^{it\Delta}$ 除了 $\|e^{it\Delta}u_0\|_{L^2} = \|u_0\|_{L^2}$ 之外，对任何 $r > 2$ 都无法给出形如 $\|e^{it\Delta}u_0\|_{L^r(\mathbb{R}^n)} \lesssim \|u_0\|_{L^2(\mathbb{R}^n)}$ 的固定时刻增益——因为时间可逆性允许我们取 $t_0 > 0$ 时刻一个高度局域化的尖刺函数 $f \in L^2$（其 $L^r$ 范数任意巨大），然后倒推回初值 $u_0 := e^{-it_0\Delta}f$（其 $L^2$ 范数依然为 $1$），那么正演到 $t = t_0$ 那一瞬间，$e^{it_0\Delta}u_0 = f$ 就会精准重聚爆发！

就在固定时刻估计山穷水尽之际，物理直觉为我们点亮了一盏明灯：**由于不同波长的德布罗意平面波群速度 $\mathbf{v}_g = 2\xi$ 各不相同，一列 $L^2$ 波包固然可以在预先编排好的某一个孤立时刻 $t_0$ 发生相位同相重聚，但它绝不可能在一段连续的时间区间内一直维持聚焦状态！** 在 $t_0$ 之前它必须从四面八方奔赴汇聚，在 $t_0$ 之后它又立刻分道扬镳散向远方。这意味着：如果我们不再死盯着单一时刻的空间范数，而是把**时间与空间捆绑起来求混合积分范数**

$$
\|F\|_{L^q_t(I; L^r_x(\mathbb{R}^n))} := \left( \int_I \left( \int_{\mathbb{R}^n} |F(x,t)|^r\,dx \right)^{\frac{q}{r}} dt \right)^{\frac{1}{q}},
$$

自由色散演化就一定能把“时间轴上的短暂驻留”兑换成“空间上显著提高的可积指数 $r > 2$”！

---

### 17.2.2 相空间几何解构：弯曲抛物面限制定理与 Knapp 波包管

为什么时空整体积分能够凭空生出更高的可积性？1975 年，Peter Tomas 与 Elias Stein 揭示了隐藏在傅里叶相空间 $(\xi, \tau) \in \mathbb{R}^n \times \mathbb{R}$ 中的绝美几何本质——**超曲面的非零高斯曲率**。

按照全局符号契约，记自由线性解 $u(x,t) = (e^{it\Delta}u_0)(x) = \frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} e^{i(x\cdot\xi - t|\xi|^2)}\hat{u}_0(\xi)\,d\xi$。我们对 $(x,t) \in \mathbb{R}^n \times \mathbb{R}$ 同时取 $(n+1)$ 维时空傅里叶变换 $\widetilde{u}(\xi,\tau) := \iint_{\mathbb{R}^n\times\mathbb{R}} e^{-i(x\cdot\xi + t\tau)}u(x,t)\,dx\,dt$，利用 $\int_{\mathbb{R}} e^{-it(\tau + |\xi|^2)}\,dt = 2\pi\delta(\tau + |\xi|^2)$，立得

$$
\widetilde{e^{it\Delta}u_0}(\xi,\tau) = 2\pi\,\hat{u}_0(\xi)\,\delta(\tau + |\xi|^2). \tag{17.10}
$$

公式 (17.10) 给出了自由薛定谔波场最纯粹的几何肖像：**在 $(n+1)$ 维时空频率相空间中，任何自由薛定谔解的傅里叶变换都被严格钉死在开口向下的旋转抛物面**

$$
\Sigma_{\mathrm{NLS}} := \left\{ (\xi, \tau) \in \mathbb{R}^n \times \mathbb{R} : \tau = -|\xi|^2 \right\} \tag{17.11}
$$

**这一零测度光滑超曲面之上！**

通过 Plancherel 对偶视角，估计自由波包在物理时空中的混合可积性 $\|e^{it\Delta}u_0\|_{L^q_t L^r_x} \lesssim \|u_0\|_{L^2_\xi}$，完全对偶等价于调和分析中著名的**傅里叶限制问题（Fourier Restriction Problem）**：给定物理时空中的一个可积外源 $F \in L^{q'}_t L^{r'}_x(\mathbb{R}^{n+1})$（例如各向同性情形 $q'=r' < 2$），尽管第 10 章与 Hausdorff–Young 不等式告诉我们 $\widetilde{F}(\xi,\tau)$ 整体上只属于某个 $L^s(\mathbb{R}^{n+1})$ 函数类（对任意零测度集可以随意修改函数值！），我们居然能够把 $\widetilde{F}$ **合法且连续地限制到零测度超曲面 $\Sigma$ 上**，使得限制迹满足 $\|\widetilde{F}|_{\Sigma_{\mathrm{NLS}}}\|_{L^2(d\xi)} \lesssim \|F\|_{L^{q'}_t L^{r'}_x}$！

为了看清**曲率**在这里扮演的决定性角色，请对比三张截然不同的超曲面：
1. **零曲率平坦超平面 $\Sigma_{\mathrm{flat}} = \{\tau = 0\}$**：对应完全不色散的平凡驻定方程 $\partial_t u = 0$，其解 $u(x,t) \equiv u_0(x)$ 在时间方向丝毫不衰减，对任何 $q < \infty$ 都有 $\|u\|_{L^q_t(\mathbb{R}; L^r_x)} = +\infty$！在对偶端，若取 $F(x,t) = \varphi(x)\psi(t/R)$ 并令时间宽度 $R \to \infty$，$\widetilde{F}$ 在 $\tau=0$ 平面上无限堆积，限制定理对一切 $q' > 1$ 彻底崩溃。
2. **处处严格弯曲的薛定谔抛物面 $\Sigma_{\mathrm{NLS}} = \{\tau = -|\xi|^2\}$**：其关于 $\xi$ 的 Hessian 矩阵为 $-2I_n$，$n$ 个主曲率在每一点全都不为零！在相空间叠加视角下，携带不同空间频率 $\xi$ 的平面波法向量 $\mathbf{N}(\xi) \propto (2\xi, 1)$ 指向四面八方互不共线，致使它们的波前在物理时空中发生横截相交而非平行重叠，相长干涉只能在极小体积内短暂维持。特别是当各向同性指数取 $q = r$ 时，对偶卷积测度 $(d\sigma * d\sigma)(\xi,\tau)$ 因抛物面高斯曲率非零而均匀摊薄，精确诞生经典的 **Stein–Tomas 抛物面限制不等式** $\|e^{it\Delta}u_0\|_{L^{\frac{2(n+2)}{n}}_{t,x}(\mathbb{R}^{n+1})} \lesssim \|u_0\|_{L^2(\mathbb{R}^n)}$！
3. **半弯曲的相对论特征光锥 $\Sigma_{\mathrm{NLW}} = \{\tau = \pm|\xi|\}$**：对应线性波动方程 $\Box u = 0$。光锥在球面角向拥有 $(n-1)$ 个非零主曲率，但**沿着从锥顶发出的径向母线方向曲率恒为零**（同方向不同频率的声波/光波以完全相同的光速 $c=1$ 结伴同行，绝不色散拉开！）。少掉这一个主曲率方向，立即使波动方程的色散衰减从薛定谔的 $|t|^{-n/2}$ 降格为 $|t|^{-\frac{n-1}{2}}$（第 7 章 §7.2），其时空可积性增益也相应按有效维数 $(n-1)$ 折算！

我们甚至无需动用任何重型计算，仅凭在弯曲抛物面 $\Sigma_{\mathrm{NLS}}$ 上切下一小块“球帽”作不确定性原理测试——即调和分析著名的 **Knapp 极值波包构造（Knapp Cap Example）**——就能一眼推导出所有可能的 $(q,r)$ 指标关系：

在抛物面 $\tau = -|\xi|^2$ 原点附近切取半径为 $\delta > 0$ 的频率小圆帽 $\mathcal{C}_\delta = \{(\xi,\tau) \in \Sigma_{\mathrm{NLS}} : |\xi| \le \delta\}$。正是因为抛物面以二次曲率向下弯曲，这块横向跨度为 $\Delta\xi \sim \delta$（体积 $\sim \delta^n$）的曲面片，在纵向时间频率轴上的厚度仅为 $\Delta\tau \sim \delta^2$！取 $\hat{u}_0(\xi)$ 为支集在 $|\xi|\le \delta$ 上的光滑特征函数，则：
- 初值质量范数为 $\|u_0\|_{L^2_x} \asymp \|\hat{u}_0\|_{L^2_\xi} \asymp \delta^{n/2}$；
- 在物理时空中，由傅里叶测不准原理（第 10 章 §10.3），相位 $x\cdot\xi - t|\xi|^2$ 在满足 $|x| \ll \delta^{-1}$ 且 $|t| \ll \delta^{-2}$ 的细长**时空波包管** $\mathcal{T}_\delta = B_{\delta^{-1}}(0) \times (-\delta^{-2}, \delta^{-2})$ 内部几乎不发生振荡抵消，此时振幅恒有 $|e^{it\Delta}u_0(x)| \asymp \delta^n$！
- 将该波包管代入时空混合范数下界，要求 $\|e^{it\Delta}u_0\|_{L^q_t L^r_x} \lesssim \|u_0\|_{L^2_x}$ 对任意大小尺度 $\delta \to 0$ 与 $\delta \to \infty$ 一致成立，必须有

$$
\delta^n \cdot \big(\delta^{-n}\big)^{\frac{1}{r}} \cdot \big(\delta^{-2}\big)^{\frac{1}{q}} \lesssim \delta^{\frac{n}{2}} \quad (\forall \delta > 0) \iff \frac{2}{q} + \frac{n}{r} = \frac{n}{2}!
$$

这一完全由抛物面二次弯曲厚度 $\Delta\tau \sim (\Delta\xi)^2$ 决定的标度等式，精确刻画了薛定谔算子的全部可容许指数族。

![图 17.3：傅里叶相空间弯曲抛物面限制几何、Knapp 波包管与光锥曲率对比](./img/fig_17_3.png)

*图 17.3：Strichartz 时空估计的傅里叶相空间限制几何。(a) 自由薛定谔解的时空傅里叶变换支集落在处处严格弯曲的旋转抛物面 $\tau = -|\xi|^2$ 上，半径 $\delta$ 的 Knapp 频率帽因二次法曲率被压缩在厚度为 $\delta^2$ 的切平板内；(b) 物理时空中对偶波包管的尺寸 $(\delta^{-1})^n \times \delta^{-2}$ 直接锁死薛定谔可容许条件 $\frac{2}{q} + \frac{n}{r} = \frac{n}{2}$，不同频率波包因群速度发散仅能短暂横截相交；(c) 相对论波动光锥 $\tau = |\xi|$ 沿径向母线曲率退化为零，使有效色散维数从 $n$ 降为 $n-1$。*

---

### 17.2.3 $TT^*$ 对偶技巧与 Strichartz 估计的透明化证明

现在我们将上述相空间几何直觉转化为无懈可击的分析定理。

**定义 17.2（薛定谔可容许指数对）**  
设空间维数 $n \ge 1$。实数指标对 $(q, r)$ 称为 **$n$ 维薛定谔可容许对（Schrödinger Admissible Pair）**，若满足

$$
2 \le q, r \le \infty, \qquad \frac{2}{q} + \frac{n}{r} = \frac{n}{2}, \qquad (q, r, n) \neq (2, \infty, 2). \tag{17.12}
$$

特别地：（1）$(q,r) = (\infty, 2)$ 对应平凡的质量守恒 $L^\infty_t L^2_x$；（2）$(q,r) = \left(\frac{2(n+2)}{n}, \frac{2(n+2)}{n}\right)$ 是时空对称的 Stein–Tomas 对角指数（如 $n=1$ 为 $L^6_{t,x}$，$n=2$ 为 $L^4_{t,x}$，$n=3$ 为 $L^{10/3}_{t,x}$）；（3）当 $n \ge 3$ 时，$(q,r) = \left(2, \frac{2n}{n-2}\right) = (2, 2^*)$ 称为 **Keel–Tao 端点可容许对**（而二维下 $(2,\infty,2)$ 因二维稳相核对数共振而精确失效，这是 Montgomery-Smith 1998 年构造随机相位反例证实的著名维数异常）。

回顾第 8 章 §8.2 的两个基石性质：自由算子在 $L^2(\mathbb{R}^n)$ 上幺正等距 $\|e^{it\Delta}f\|_{L^2_x} = \|f\|_{L^2_x}$，同时由显式振荡高斯核 $(4\pi i t)^{-n/2}e^{i|x|^2/(4t)}$ 直接读出逐点色散衰减 $\|e^{it\Delta}f\|_{L^\infty_x} \le (4\pi |t|)^{-n/2}\|f\|_{L^1_x}$。对任意 $2 \le r \le \infty$ 及其共轭指数 $r' = \frac{r}{r-1} \in [1,2]$（满足 $\frac{1}{r} = \frac{1-\theta}{2} + \frac{\theta}{\infty}$，其中插值参数 $\theta = 1 - \frac{2}{r}$），应用 Riesz–Thorin 复插值定理即得如下插值衰减引理：

**引理 17.1（自由薛定谔传播子的固定时间差衰减）**  
对任意 $2 \le r \le \infty$ 及一切 $t \neq 0$，算子 $e^{it\Delta}$ 从 $L^{r'}(\mathbb{R}^n)$ 有界映入 $L^r(\mathbb{R}^n)$，且满足

$$
\|e^{it\Delta} f\|_{L^r_x(\mathbb{R}^n)} \le (4\pi |t|)^{-n\left(\frac{1}{2} - \frac{1}{r}\right)} \|f\|_{L^{r'}_x(\mathbb{R}^n)}. \tag{17.13}
$$

注意当 $(q,r)$ 满足可容许关系 (17.12) 时，公式 (17.13) 中的时间衰减幂指数分毫不差正是 $n\left(\frac{1}{2}-\frac{1}{r}\right) = \frac{2}{q}$！以此为桥梁，我们给出贯穿整章的 **Strichartz 估计**（由 Strichartz 1977 对对角线 $q=r$ 首证，Ginibre–Velo 1985、Yajima 1987、Cazenave–Weissler 1988 推广至一般非端点对，Keel–Tao 1998 攻克 $n\ge 3$ 端点 $q=2$）：

**定理 17.1（自由与非齐次薛定谔方程的 Strichartz 估计）**  
设 $n \ge 1$，$I \subset \mathbb{R}$ 为包含时刻 $0$ 的任意时间区间（有限或全实轴 $\mathbb{R}$）。对任意两个薛定谔可容许指数对 $(q,r)$ 与 $(\tilde{q}, \tilde{r})$，存在仅依赖于 $(n, q, r, \tilde{q}, \tilde{r})$ 而**完全独立于区间长度 $|I|$** 的常数 $C > 0$，使得以下三条时空先验估计成立：
1. **齐次自由演化估计**：对任意 $u_0 \in L^2(\mathbb{R}^n)$，
   $$
   \|e^{it\Delta} u_0\|_{L^q_t(I; L^r_x(\mathbb{R}^n))} \le C \|u_0\|_{L^2_x(\mathbb{R}^n)}; \tag{17.14}
   $$
2. **对偶伴随叠加估计**：对任意时空源项 $F \in L^{\tilde{q}'}_t(I; L^{\tilde{r}'}_x(\mathbb{R}^n))$，
   $$
   \left\| \int_I e^{-is\Delta} F(\cdot, s)\,ds \right\|_{L^2_x(\mathbb{R}^n)} \le C \|F\|_{L^{\tilde{q}'}_t(I; L^{\tilde{r}'}_x(\mathbb{R}^n))}; \tag{17.15}
   $$
3. **非齐次推迟 Duhamel 估计**：
   $$
   \left\| \int_0^t e^{i(t-s)\Delta} F(\cdot, s)\,ds \right\|_{L^q_t(I; L^r_x(\mathbb{R}^n))} \le C \|F\|_{L^{\tilde{q}'}_t(I; L^{\tilde{r}'}_x(\mathbb{R}^n))}. \tag{17.16}
   $$

**【证明几何策略】**  
为什么直接估算 $\|e^{it\Delta}u_0\|_{L^q_t L^r_x}$ 很难下手？因为非二次空间 $L^q_t L^r_x$ 不是希尔伯特空间，没法直接展开内积利用不同时刻的正交相消；反观定义域 $L^2_x(\mathbb{R}^n)$ 却是完美的希尔伯特空间！泛函分析中的 **$TT^*$ 对偶绝技**教导我们：考察线性算子 $T : L^2_x \to L^q_t L^r_x$（定义为 $(Tu_0)(t) = e^{it\Delta}u_0$），它的形式伴随算子 $T^* : L^{q'}_t L^{r'}_x \to L^2_x$ 正是时间反向回溯叠加 $T^* F = \int_{\mathbb{R}} e^{-is\Delta}F(s)\,ds$。根据算子范数恒等式 $\|T\|^2 = \|T^*\|^2 = \|T T^*\|$，证明 $T$ 有界**完全等价于证明复合算子 $T T^* : L^{q'}_t L^{r'}_x \to L^q_t L^r_x$ 有界**！而展开 $(T T^* F)(t) = \int_{\mathbb{R}} e^{i(t-s)\Delta} F(s)\,ds$ 后，每个历史时刻 $s$ 对当前时刻 $t$ 的影响直接受到引理 17.1 核衰减 $|t-s|^{-2/q}$ 的压制。当 $q > 2$ 时，时间轴上的奇异卷积核 $|t-s|^{-2/q}$ 恰好落在一维 **Hardy–Littlewood–Sobolev（HLS）分数次积分不等式**的精确管辖范围内，三步即可打通全局！最后对于带因果截断 $0 < s < t$ 的推迟积分 (17.16)，在非端点情形 $q, \tilde{q} > 2$ 下总有 $q > 2 > \tilde{q}'$，直接调用调和分析中优雅的二进时间切块 **Christ–Kiselev 引理**，就能从全时间积分有界性无损推导出因果半三角形积分有界性。下面给出非端点核心情形（$q, \tilde{q} > 2$）的完整透明证明。

**证明（非端点情形 $q, \tilde{q} > 2$；当 $q=\infty$ 或 $\tilde{q}=\infty$ 时由能量等距性直接验证）**  
**第一步：计算伴随算子 $T^*$ 与复合核 $T T^*$。**  
不失一般性先取 $I = \mathbb{R}$（一般区间 $I$ 只需将 $F$ 在 $I$ 外延拓为零）。对测试函数 $u_0 \in \mathcal{S}(\mathbb{R}^n)$ 与 $F \in C_c^\infty(\mathbb{R}\times\mathbb{R}^n)$，利用 $e^{it\Delta}$ 在 $L^2_x$ 上的幺正性 $(e^{it\Delta})^* = e^{-it\Delta}$ 及 Fubini 定理：

$$
\langle T u_0, F \rangle_{L^2_{t,x}} = \int_{\mathbb{R}} \langle e^{it\Delta} u_0, F(t) \rangle_{L^2_x}\,dt = \left\langle u_0, \int_{\mathbb{R}} e^{-is\Delta} F(s)\,ds \right\rangle_{L^2_x} = \langle u_0, T^* F \rangle_{L^2_x}.
$$

因此 $T^* F = \int_{\mathbb{R}} e^{-is\Delta}F(s)\,ds$，且复合算子显式表为 $(T T^* F)(t) = \int_{\mathbb{R}} e^{i(t-s)\Delta}F(s)\,ds$。

**第二步：用引理 17.1 与一维 HLS 不等式锁死 $\|T T^*\|_{L^{q'}_t L^{r'}_x \to L^q_t L^r_x}$。**  
固定时刻 $t \in \mathbb{R}$，由 Minkowski 积分不等式将空间 $L^r_x$ 范数移入时间积分号内，并对每一时刻差 $t-s$ 施用引理 17.1 及可容许条件 $n\left(\frac{1}{2}-\frac{1}{r}\right) = \frac{2}{q}$：

$$
\|(T T^* F)(t)\|_{L^r_x} \le \int_{\mathbb{R}} \big\|e^{i(t-s)\Delta} F(s)\big\|_{L^r_x}\,ds \le (4\pi)^{-\frac{2}{q}} \int_{\mathbb{R}} \frac{\|F(s)\|_{L^{r'}_x}}{|t - s|^{2/q}}\,ds. \tag{17.17}
$$

记非负时间标量函数 $g(s) := \|F(s)\|_{L^{r'}_x} \in L^{q'}_t(\mathbb{R})$。因为 $2 < q < \infty$，故 $\frac{2}{q} \in (0,1)$，且共轭指数满足指标平衡恒等式

$$
1 + \frac{1}{q} = \frac{1}{q'} + \frac{2}{q} \quad \left(\text{因为 } \frac{1}{q'} = 1 - \frac{1}{q}\right)!
$$

这分毫不差正是一维 **Hardy–Littlewood–Sobolev 分数次积分定理**（Riesz 势 $I_\alpha g = |\cdot|^{\alpha-1} * g$ 在 $\alpha = 1 - \frac{2}{q} \in (0,1)$ 时从 $L^{q'}(\mathbb{R})$ 到 $L^q(\mathbb{R})$ 的有界性，其弱型与 Marcinkiewicz 插值证明与第 11 章 §11.2 同源）的临界幂次！故对 (17.17) 两端取 $L^q_t(\mathbb{R})$ 范数立即得到

$$
\|T T^* F\|_{L^q_t L^r_x} \le C_{q} \|g\|_{L^{q'}_t} = C_{q} \|F\|_{L^{q'}_t L^{r'}_x}. \tag{17.18}
$$

由希尔伯特对偶原理，对一切 $F$ 有 $\|T^* F\|_{L^2_x}^2 = \langle T T^* F, F\rangle_{L^2_{t,x}} \le \|T T^* F\|_{L^q_t L^r_x}\|F\|_{L^{q'}_t L^{r'}_x} \le C_q \|F\|_{L^{q'}_t L^{r'}_x}^2$，开方即得对偶估计 (17.15)；再由对偶性 $\|T u_0\|_{L^q_t L^r_x} = \sup_{\|F\|_{L^{q'}_t L^{r'}_x}\le 1} |\langle u_0, T^* F\rangle_{L^2_x}| \le C_q^{1/2}\|u_0\|_{L^2_x}$ 同时证出齐次估计 (17.14)！

**第三步：解耦混合可容许对并借 Christ–Kiselev 引理导出推迟估计 (17.16)。**  
对任意两对可容许指标 $(q,r)$ 与 $(\tilde{q}, \tilde{r})$，全时间双线性算子 $\mathcal{B}F(t) := \int_{\mathbb{R}} e^{i(t-s)\Delta}F(s)\,ds = T\big(\tilde{T}^* F\big)$ 可以拆成经过中间希尔伯特空间 $L^2_x(\mathbb{R}^n)$ 的两步串联：$L^{\tilde{q}'}_t L^{\tilde{r}'}_x \xrightarrow{\tilde{T}^*} L^2_x \xrightarrow{T} L^q_t L^r_x$！串联 (17.15) 与 (17.14) 立知无截断算子有界：

$$
\left\| \int_{\mathbb{R}} e^{i(t-s)\Delta} F(s)\,ds \right\|_{L^q_t L^r_x} = \big\| T(\tilde{T}^* F) \big\|_{L^q_t L^r_x} \le C \|\tilde{T}^* F\|_{L^2_x} \le C^2 \|F\|_{L^{\tilde{q}'}_t L^{\tilde{r}'}_x}.
$$

对于实际 Duhamel 公式中带因果半序 $s \in [0,t]$ 的截断算子 $\mathcal{R}F(t) = \int_{-\infty}^t K(t,s)\tilde{F}(s)\,ds$（其中 $\tilde{F}(s) = \mathbf{1}_{[0,\infty)}(s)F(s)$ 对 $t>0$），由于 $q > 2$ 且 $\tilde{q} > 2 \implies \tilde{q}' < 2$，严格不等式 **$q > \tilde{q}'$** 自动成立！依据 Christ–Kiselev 引理（将积分域 $\{(s,t) : s < t\}$ 按输入能量等分作 Whitney 二进不相交矩形分解 $\bigcup_{j,k} I_{j,k} \times J_{j,k}$，利用 $\ell^{\tilde{q}'} \hookrightarrow \ell^q$ 的凸和严格增益收敛几何级数），任何从 $L^{\tilde{q}'}_t X$ 有界映入 $L^q_t Y$（$q > \tilde{q}'$）的积分核自动保持下三角截断有界性。证毕！ $\blacksquare$

> **【注记：端点情形 $q = 2$ 的双线性攻关】**  
> 当 $n \ge 3$ 且 $q = \tilde{q} = 2$（此时 $r = 2^* = \frac{2n}{n-2}$，时间衰减 $|t-s|^{-1}$ 踩在奇异积分临界线上，HLS 不等式与 $q > \tilde{q}'$ 双双失效！）时，Keel 与 Tao（1998）将双线性形式 $\iint \langle e^{-is\Delta}F(s), e^{-it\Delta}G(t)\rangle\,ds\,dt$ 按时间间隔 $|t-s| \sim 2^j$ 作二进分解，利用 $L^2$ 幺正性与 $L^1 \to L^\infty$ 衰减在实插值空间上作非对角阵正交性阻尼求和优化，完美补齐了所有 $n \ge 3$ 的端点拼图。

---

### 17.2.4 Picard 压缩映射实战：能量次临界与临界的局部适定性

手握定理 17.1 这柄重剑，先前在三维空间寸步难行的 Duhamel 不动点迭代顿时迎刃而解！观察其精妙之处：我们不再奢望用 $H^1$ 去控制 $L^\infty$，而是专门挑选一对与非线性幂次 $p$ **量身咬合**的可容许对 $(q,r)$，让空间可积指数直接取为 $r = p+1$！

**定理 17.2（能量次临界 NLS 的 $H^1$ 局部适定性与爆破二择一准则，Tsutsumi / Cazenave–Weissler）**  
设空间维数 $n \ge 1$，非线性幂次处于能量次临界范围 $1 < p < 1 + \frac{4}{n-2}$（当 $n=1,2$ 时为 $1 < p < \infty$），符号 $\mu \in \{+1, -1\}$。对任意初值 $u_0 \in H^1(\mathbb{R}^n)$：
1. **局部存在唯一性**：存在仅依赖于 $(\|u_0\|_{H^1(\mathbb{R}^n)}, n, p)$ 的正时间 $T = T(\|u_0\|_{H^1}) > 0$，使得初值问题 (17.1) 在压缩工作空间
   $$
   X_T := C\big([0,T]; H^1(\mathbb{R}^n)\big) \cap L^q_t\big([0,T]; W^{1, p+1}(\mathbb{R}^n)\big), \qquad q := \frac{4(p+1)}{n(p-1)} \tag{17.19}
   $$
   中存在唯一强解 $u$，且对任意薛定谔可容许对 $(\gamma, \rho)$ 均有 $u \in L^\gamma_t([0,T]; W^{1,\rho}_x(\mathbb{R}^n))$；解连续依赖于初值，并在 $[0,T]$ 上严格保持质量守恒 (17.2) 与能量守恒 (17.4)。
2. **极大存在时间与爆破二择一准则（Blowup Alternative）**：将解向正时间方向极大延拓至 $[0, T_{\max})$，则必有如下二者居其一：
   - 要么解正向全局存在（$T_{\max} = +\infty$）；
   - 要么解在有限时间发生梯度爆破（$T_{\max} < +\infty$，且必有 $\lim_{t \uparrow T_{\max}} \|\nabla u(t)\|_{L^2(\mathbb{R}^n)} = +\infty$）。
3. **两类无条件全局存在推论**：若属于**散焦情形**（$\mu = +1$，全范围 $1 < p < 1 + \frac{4}{n-2}$），或属于**聚焦但质量次临界情形**（$\mu = -1$ 且 $1 < p < 1 + \frac{4}{n}$），则对一切 $u_0 \in H^1(\mathbb{R}^n)$ 恒有 $T_{\max} = +\infty$，解全局存在！

**【证明几何策略】**  
为什么选取空间指数 $r = p+1$ 如此天衣无缝？首先检查可容许性：因 $1 < p < \frac{n+2}{n-2}$，故 $2 < p+1 < \frac{2n}{n-2}$，代入 $\frac{2}{q} + \frac{n}{p+1} = \frac{n}{2}$ 算出 $q = \frac{4(p+1)}{n(p-1)} > 2$，$(q, p+1)$ 是一对合法的非端点薛定谔可容许对！其次看对偶空间指数 $r' = \frac{p+1}{p}$：其倒数满足恒等拆分

$$
\frac{1}{r'} = \frac{p}{p+1} = \frac{p-1}{p+1} + \frac{1}{p+1} = \frac{p-1}{r} + \frac{1}{r}! \tag{17.20}
$$

这意味着在估计非线性梯度 $|u|^{p-1}|\nabla u|$ 的 $L^{r'}_x$ 范数时，空间 Hölder 不等式把它严丝合缝地拆成了 $\|u\|_{L^{p+1}_x}^{p-1} \|\nabla u\|_{L^{p+1}_x}$——前者直接被固定时刻的 Sobolev 嵌入 $H^1(\mathbb{R}^n) \hookrightarrow L^{p+1}(\mathbb{R}^n)$ 吃掉，后者正好落在工作空间 $X_T$ 的时空 Strichartz 范数里，**全程没有丢失哪怕一丝一毫的导数**！更妙的是，因为能量次临界保证了时间共轭指数差 $\frac{1}{q'} - \frac{1}{q} = 1 - \frac{2}{q} > 0$，时间 Hölder 不等式会自动吐出一个正幂次因子 $T^{1 - 2/q}$，只需把时间窗口 $T$ 取得充分小，就能轻松把非线性增益压到 $\frac{1}{2}$ 以下形成严格压缩映射！

**证明**  
**第一步：闭球自映射估计。** 赋空间 $X_T$ 以完备范数 $\|u\|_{X_T} := \|u\|_{L^\infty_t([0,T]; H^1_x)} + \|u\|_{L^q_t([0,T]; W^{1,p+1}_x)}$。因为 $\Delta$ 与一阶导数 $\nabla$ 可交换，对 Duhamel 算子 $\Phi(u)$ 本身及其空间梯度 $\nabla \Phi(u)$ 同时应用定理 17.1（外侧取 $(\infty, 2)$ 与 $(q, p+1)$，内侧取 $(\tilde{q}, \tilde{r}) = (q, p+1)$），得

$$
\|\Phi(u)\|_{X_T} \le C_0 \|u_0\|_{H^1_x} + C_0 \big\| |u|^{p-1}u \big\|_{L^{q'}_t([0,T]; W^{1, \frac{p+1}{p}}_x)}. \tag{17.21}
$$

利用复幂函数链式法则 $\big|\nabla(|u|^{p-1}u)\big| \le p |u|^{p-1}|\nabla u|$、空间指数拆分 (17.20) 的 Hölder 不等式以及次临界 Sobolev 嵌入 $\|u(t)\|_{L^{p+1}_x} \le C_{\mathrm{Sob}}\|u(t)\|_{H^1_x}$，对每个固定时刻 $t \in [0,T]$ 有

$$
\big\| |u(t)|^{p-1} u(t) \big\|_{W^{1, \frac{p+1}{p}}_x} \le p \|u(t)\|_{L^{p+1}_x}^{p-1} \|u(t)\|_{W^{1,p+1}_x} \le p C_{\mathrm{Sob}}^{p-1} \|u\|_{L^\infty_t H^1_x}^{p-1} \|u(t)\|_{W^{1,p+1}_x}.
$$

接着对时间区间 $[0,T]$ 取 $L^{q'}_t$ 范数！注意到时间指数差为

$$
\theta := \frac{1}{q'} - \frac{1}{q} = 1 - \frac{2}{q} = 1 - \frac{n(p-1)}{2(p+1)} = \frac{4 - (n-2)(p-1)}{2(p+1)} > 0 \quad \left(\text{因 } p < 1 + \frac{4}{n-2}\right)! \tag{17.22}
$$

在 $[0,T]$ 上对常数 $1$ 与 $\|u(t)\|_{W^{1,p+1}_x}$ 施用时间 Hölder 不等式，立得关键幂律增益：

$$
\big\| |u|^{p-1}u \big\|_{L^{q'}_t([0,T]; W^{1,\frac{p+1}{p}}_x)} \le C_1 T^\theta \|u\|_{L^\infty_t H^1_x}^{p-1} \|u\|_{L^q_t W^{1,p+1}_x} \le C_1 T^\theta \|u\|_{X_T}^p. \tag{17.23}
$$

取半径 $R := 2 C_0 \|u_0\|_{H^1_x}$，在闭球 $B_R = \{u \in X_T : \|u\|_{X_T} \le R\}$ 上，只要令 $T > 0$ 满足 $C_0 C_1 T^\theta R^{p-1} \le \frac{1}{2}$，就有 $\|\Phi(u)\|_{X_T} \le \frac{R}{2} + \frac{R}{2} = R$，即 $\Phi(B_R) \subset B_R$。

**第二步：差分压缩性与爆破二择一。** 注意到虽然当 $1 < p < 2$ 时导数映射 $u \mapsto |u|^{p-1}\nabla u$ 本身仅是 $(p-1)$-Hölder 连续而非 Lipschitz 连续，但在**不带导数的较弱度量** $d(u,v) := \|u - v\|_{L^\infty_t L^2_x} + \|u - v\|_{L^q_t L^{p+1}_x}$ 下，闭球 $(B_R, d)$ 依然构成完备度量空间（由 Fatou 引理与弱紧性验证闭性），且基本不等式 $\big||u|^{p-1}u - |v|^{p-1}v\big| \le p(|u|^{p-1} + |v|^{p-1})|u - v|$ 完全一致地给出

$$
d\big(\Phi(u), \Phi(v)\big) \le C_2 T^\theta \big(\|u\|_{X_T}^{p-1} + \|v\|_{X_T}^{p-1}\big) d(u,v) \le 2 C_2 R^{p-1} T^\theta d(u,v).
$$

进一步缩小 $T = c\big(1 + \|u_0\|_{H^1_x}\big)^{-\frac{p-1}{\theta}}$ 使压缩因子 $\le \frac{1}{2}$，Banach 压缩不动点定理保证唯一不动点 $u \in B_R \subset X_T$！由于局部推进步长 $T(\|u(t_0)\|_{H^1})$ 仅受控于当时的 $H^1$ 范数，若 $T_{\max} < +\infty$ 而 $\liminf_{t\uparrow T_{\max}}\|u(t)\|_{H^1} < \infty$，便可从靠近 $T_{\max}$ 的时刻出发以固定正步长越过 $T_{\max}$ 导出矛盾；结合质量守恒 $\|u(t)\|_{L^2} \equiv \|u_0\|_{L^2}$，必有 $\lim_{t\uparrow T_{\max}}\|\nabla u(t)\|_{L^2} = +\infty$。光滑正则化逼近配合局部适定连续性给出守恒律 (17.2) 与 (17.4)。

**第三步：证全局存在推论 3。**  
- 若 $\mu = +1$（散焦），能量守恒 (17.4) 直接给出 $\frac{1}{2}\|\nabla u(t)\|_{L^2}^2 \le E(u(t)) = E(u_0) < \infty$，梯度范数恒有界，故 $T_{\max} = +\infty$；
- 若 $\mu = -1$ 且 $1 < p < 1 + \frac{4}{n}$（质量次临界），调用第 11 章 §11.2 的 Gagliardo–Nirenberg 插值不等式

  $$
  \|u\|_{L^{p+1}(\mathbb{R}^n)}^{p+1} \le C_{\mathrm{GN}} \|\nabla u\|_{L^2(\mathbb{R}^n)}^{\frac{n(p-1)}{2}} \|u\|_{L^2(\mathbb{R}^n)}^{p+1 - \frac{n(p-1)}{2}}. \tag{17.24}
  $$

  因为 $p < 1 + \frac{4}{n}$，梯度幂指数严格小于二次：$\sigma := \frac{n(p-1)}{2} < 2$！将质量守恒 $\|u(t)\|_{L^2} = \|u_0\|_{L^2}$ 代入能量下界并施以带 $\varepsilon$ 的 Young 不等式（对共轭对 $\frac{2}{\sigma}$ 与 $\frac{2}{2-\sigma}$）：

  $$
  \frac{1}{2}\|\nabla u(t)\|_{L^2}^2 = E(u_0) + \frac{1}{p+1}\|u(t)\|_{L^{p+1}}^{p+1} \le E(u_0) + \frac{1}{4}\|\nabla u(t)\|_{L^2}^2 + C\big(\|u_0\|_{L^2}\big),
  $$

  移项即锁死先验界 $\|\nabla u(t)\|_{L^2}^2 \le 4 E(u_0) + 4 C(\|u_0\|_{L^2})$，全局绝不可能爆破！证毕。 $\blacksquare$

> **【临界警示：当 $\theta = 0$ 时寿命不再只看范数大小，而要看初值的几何集中轮廓！】**  
> 如果把质量临界指数 $p = 1 + \frac{4}{n}$（在 $L^2$ 空间求解）或能量临界指数 $p = 1 + \frac{4}{n-2}$（在 $\dot{H}^1$ 空间求解）代入 (17.22)，显式时间幂次瞬间归零 $\theta = 0$！这并非方法失效，而是精确反映了自然标度不变性：既然 $u_{0,\lambda}$ 的临界范数不变但爆破时间按 $\lambda^{-2} \to 0$ 任意缩短，局部存在时间 $T$ **绝不可能仅由临界范数 $\|u_0\|_{\dot{H}^{s_c}}$ 的数值决定**！取而代之的是（Cazenave–Weissler 1990）：固定给定初值 $u_0 \in L^2(\mathbb{R}^n)$，由定理 17.1 知自由演化满足 $\|e^{it\Delta}u_0\|_{L^{\frac{2(n+2)}{n}}_{t,x}(\mathbb{R}\times\mathbb{R}^n)} \le C\|u_0\|_{L^2} < \infty$；由勒贝格控制收敛定理，只要时间区间 $[0,T]$ 足够短（取决于 $u_0$ 的频率分布轮廓！），就能使自由演化尾部小量 $\|e^{it\Delta}u_0\|_{L^{\frac{2(n+2)}{n}}_{t,x}([0,T]\times\mathbb{R}^n)} < \delta_{\mathrm{crit}}$ 充分小，从而依然完成压缩映射！这一机制顺带奉送了一个极有威力的推论——**临界小初值全局散射定理**：只要初值临界范数充分小 $\|u_0\|_{\dot{H}^{s_c}} \ll 1$，即使在全时间轴 $I = \mathbb{R}$ 上也能一步完成压缩映射，不论聚焦还是散焦，微弱初值统统全局存在并渐近散射为自由线性波！

---

## 17.3 当自吸引打败色散：Virial 转动惯量恒等式与激光有限时间坍缩爆炸

### 17.3.1 量子转动惯量与空间膨胀生成元：Glassey Virial 二阶恒等式

在定理 17.2 中我们看到，对于聚焦吸引情形（$\mu = -1$），一旦非线性幂次跨过质量临界门槛 $p \ge 1 + \frac{4}{n}$，Gagliardo–Nirenberg 不等式 (17.24) 中梯度的幂指数 $\frac{n(p-1)}{2} \ge 2$ 便压过了动能二次项，致使守恒能量 $E(u_0)$ 与质量 $M(u_0)$ 再也无法联手封住 $\|\nabla u(t)\|_{L^2}$ 的上界。一个关乎物理实在的核心问题摆在面前：**先验上界的失效，究竟只是我们分析不等式不够精细的技术遗憾，还是大自然真的会在有限时间内把光滑激光束或物质波撕裂坍缩成无穷大奇点？**

早在精确数学证明诞生之前，非线性光学先驱 Chiao–Garmire–Townes（1964）、Kelley（1965）、Vlasov–Petrishchev–Talanov（1971）与等离子体物理学家 Zakharov（1972）就已经洞察到了捕捉坍缩的绝妙宏观探针；1977 年，Robert Glassey 将其锻造为偏微分方程史上最简洁震撼的爆破判据之一。其核心思想是：既然我们无法求得高维非线性波包 $u(x,t)$ 的显式解，不妨退一步追踪波包质量分布在空间中的**二阶中心矩（空间方差 / 量子转动惯量）**

$$
V(t) := \int_{\mathbb{R}^n} |x|^2 |u(x,t)|^2\,dx. \tag{17.25}
$$

从几何上看，$R_{\mathrm{rms}}(t) = \sqrt{V(t) / M(u_0)}$ 度量了激光光斑或原子凝聚云的均方根有效半径：若波包向远场色散铺开，则 $V(t) \to +\infty$；反之，若非线性自透镜效应把全部能量狠狠箍向坐标原点，则 $V(t)$ 必然急剧缩水趋向于 $0$！

为了在自然的函数框架下对 $V(t)$ 求两次时间导数，引入带二次空间矩的有限方差能量空间

$$
\Sigma := \left\{ f \in H^1(\mathbb{R}^n) : |x|f \in L^2(\mathbb{R}^n) \right\}.
$$

可以标准验证（以高斯截断权重 $|x|^2 e^{-\varepsilon |x|^2}$ 乘方程作先验能量估计后令 $\varepsilon \downarrow 0$）：若初值 $u_0 \in \Sigma$，则定理 17.2 所给的局部强解在整个存在区间 $[0, T_{\max})$ 上保持 $u(t) \in C([0, T_{\max}); \Sigma)$，从而 $V(t) \in C^2([0, T_{\max}))$。现在我们来计算 $V'(t)$ 与 $V''(t)$，见证代数奇迹的发生。

> **【几何透视：诺特概率流与共形膨胀生成元的联姻】**  
> 在计算之前先看透算子结构：求一阶导数 $V'(t)$ 时，利用的是 $U(1)$ 规范对称性导出的局部质量连续性方程 $\partial_t(|u|^2) + \nabla\cdot\mathbf{J} = 0$，其中量子概率流（Madelung 流体动量密度）为 $\mathbf{J} = 2\operatorname{Im}(\bar{u}\nabla u)$。将 $|x|^2$ 对散度分部积分后，$V'(t) = 2\int x\cdot\mathbf{J}\,dx$ 恰好变成径向位置向量 $x$ 与局部动量流的内积——测量波包整体是在向外膨胀（$V' > 0$）还是向内收缩（$V' < 0$）！更深一层看，算子 $-i\big(x\cdot\nabla + \frac{n}{2}\big)$ 正是保持 $L^2(\mathbb{R}^n)$ 范数不变的**空间膨胀群 $u \mapsto \lambda^{n/2}u(\lambda x)$ 的无穷小自伴生成元**。因此，再求一次时间导数 $V''(t)$ 实质上就是在计算**哈密顿算子与空间膨胀生成元的量子力学海森堡换位子**（即经典力学克劳修斯 Virial 位力定理的量子场论化身）！

**引理 17.2（Glassey Virial 转动惯量恒等式）**  
设 $u \in C([0, T_{\max}); \Sigma)$ 为 NLS 方程 (17.1) 的局部强解，则对一切 $t \in [0, T_{\max})$，空间方差 $V(t)$ 满足一阶恒等式

$$
V'(t) = 4\operatorname{Im}\int_{\mathbb{R}^n} \bar{u}(x,t)\big(x\cdot\nabla u(x,t)\big)\,dx, \tag{17.26}
$$

以及二阶 **Glassey Virial 恒等式**：

$$
\begin{aligned}
V''(t) &= 8\int_{\mathbb{R}^n} |\nabla u(x,t)|^2\,dx + \frac{4n(p-1)\mu}{p+1}\int_{\mathbb{R}^n} |u(x,t)|^{p+1}\,dx \\
&= 16 E(u_0) + \frac{4\mu\big(n(p-1) - 4\big)}{p+1}\int_{\mathbb{R}^n} |u(x,t)|^{p+1}\,dx.
\end{aligned} \tag{17.27}
$$

特别地，在**聚焦吸引情形（$\mu = -1$）**下，(17.27) 化为

$$
V''(t) = 16 E(u_0) - \frac{4\big(n(p-1) - 4\big)}{p+1}\int_{\mathbb{R}^n} |u(x,t)|^{p+1}\,dx. \tag{17.28}
$$

**证明**  
光滑速降解族在 $\Sigma$ 中稠密，故仅需对光滑速降解完成微分运算（再由局部适定连续性取极限）。由方程 $\partial_t u = i\Delta u - i\mu |u|^{p-1}u$，直接计算质量密度时间导数：

$$
\partial_t\big(|u|^2\big) = 2\operatorname{Re}(\bar{u}\partial_t u) = -2\operatorname{Im}(\bar{u}\Delta u) = -2\nabla\cdot\operatorname{Im}(\bar{u}\nabla u).
$$

将其乘以 $|x|^2$ 并在 $\mathbb{R}^n$ 上分部积分（利用 $\nabla(|x|^2) = 2x$），立得一阶公式 (17.26)。

为求二阶导数，对 $\frac{1}{4}V'(t) = \operatorname{Im}\int_{\mathbb{R}^n} \bar{u}(x\cdot\nabla u)\,dx$ 关于 $t$ 求导，并对第二项利用散度公式 $\nabla\cdot(x\bar{u}) = n\bar{u} + x\cdot\nabla\bar{u}$ 分部积分消去 $\nabla\partial_t u$：

$$
\begin{aligned}
\frac{1}{4}V''(t) &= \operatorname{Im}\int_{\mathbb{R}^n} \Big[ \partial_t\bar{u}\,(x\cdot\nabla u) + \bar{u}\,(x\cdot\nabla\partial_t u) \Big] dx \\
&= \operatorname{Im}\int_{\mathbb{R}^n} \Big[ \partial_t\bar{u}\,(x\cdot\nabla u) - (x\cdot\nabla\bar{u})\,\partial_t u \Big] dx - n\operatorname{Im}\int_{\mathbb{R}^n} \bar{u}\,\partial_t u\,dx.
\end{aligned}
$$

注意到复数恒等式 $\operatorname{Im}(z - \bar{z}) = 2\operatorname{Im}(z)$（取 $z = \partial_t\bar{u}(x\cdot\nabla u)$），且 $\operatorname{Im}(\bar{u}\partial_t u) = -\operatorname{Im}(u\partial_t\bar{u})$，上式优雅地合并为全部含 $\partial_t\bar{u}$ 的单一表达式：

$$
\frac{1}{4}V''(t) = \operatorname{Im}\int_{\mathbb{R}^n} \partial_t\bar{u}\,\big(2 x\cdot\nabla u + n u\big)\,dx. \tag{17.29}
$$

（看！括号里的 $2x\cdot\nabla u + nu$ 正是两倍空间膨胀对称生成元！）将共轭方程 $\partial_t\bar{u} = -i\Delta\bar{u} + i\mu |u|^{p-1}\bar{u}$ 代入 (17.29)，虚部因因子 $-i$ 与 $+i$ 自动转为实部积分，拆分为动能项 $I_{\mathrm{kin}}$ 与势能项 $I_{\mathrm{pot}}$：

1. **动能项 Pohozaev 分部积分**：
   $$
   \begin{aligned}
   I_{\mathrm{kin}} &= -\operatorname{Re}\int_{\mathbb{R}^n} \Delta\bar{u}\,\big(2x_j\partial_j u + n u\big)\,dx \\
   &= \operatorname{Re}\int_{\mathbb{R}^n} \partial_k\bar{u}\,\Big( 2\delta_{jk}\partial_j u + 2x_j\partial_{kj}^2 u + n\partial_k u \Big) dx \\
   &= (n + 2)\int_{\mathbb{R}^n} |\nabla u|^2\,dx + \int_{\mathbb{R}^n} x_j\,\partial_j\big(|\nabla u|^2\big)\,dx = \big(n + 2 - n\big)\int_{\mathbb{R}^n} |\nabla u|^2\,dx = 2\int_{\mathbb{R}^n} |\nabla u|^2\,dx!
   \end{aligned}
   $$
   维度 $n$ 在动能项中竟然一正一负抵消得干干净净，只留下恒正的 $2\|\nabla u\|_{L^2}^2$（正体现自由量子波包纯粹向外的色散膨胀离心力）！

2. **非线性势能项分部积分**：利用 $2\operatorname{Re}\big(|u|^{p-1}\bar{u}\nabla u\big) = \frac{2}{p+1}\nabla(|u|^{p+1})$，
   $$
   I_{\mathrm{pot}} = \mu \int_{\mathbb{R}^n} \left[ \frac{2}{p+1} x\cdot\nabla\big(|u|^{p+1}\big) + n |u|^{p+1} \right] dx = \mu\left(n - \frac{2n}{p+1}\right)\int_{\mathbb{R}^n} |u|^{p+1}\,dx = \frac{n(p-1)\mu}{p+1}\int_{\mathbb{R}^n} |u|^{p+1}\,dx.
   $$

将 $I_{\mathrm{kin}} + I_{\mathrm{pot}}$ 乘以 $4$ 即得 (17.27) 第一行；再利用能量守恒 $8\int |\nabla u|^2\,dx = 16 E(u_0) - \frac{16\mu}{p+1}\int |u|^{p+1}\,dx$ 消去梯度积分，立即化出 (17.27) 第二行与聚焦公式 (17.28)。证毕！ $\blacksquare$

请凝视聚焦恒等式 (17.28) 右端括号里的因子 $n(p-1) - 4$：
- 当且仅当方程恰好处于**质量临界线 $p = 1 + \frac{4}{n}$** 时，$n(p-1) - 4 \equiv 0$！此时无论波包在演化中途扭曲成什么复杂的形状，非线性积分项都恒等消失，$V''(t) \equiv 16 E(u_0)$ 成为绝对常数，空间方差走出一条**毫厘不差的精确二次抛物线** $V(t) = V(0) + V'(0)t + 8 E(u_0)t^2$！（其背后隐藏着质量临界 NLS 独有的**伪共形变换群对称性**，详见下文式 (17.38) 与习题 17.2。）
- 而当方程处于质量超临界区 $p > 1 + \frac{4}{n}$ 时，$n(p-1) - 4 > 0$，右端积分项非但不会帮色散踩刹车，反而额外附加上一个严格负的下拽加速度！

---

### 17.3.2 开口向下的抛物线宿命：负能量光滑解的有限时间坍缩定理

有了引理 17.2，证明有限时间爆破就变成了连中学生都能看穿的抛物线几何：

**定理 17.3（Glassey 负能量有限时间自聚焦坍缩定理，1977）**  
设聚焦 NLS 方程（$\mu = -1$）的非线性幂次满足 $1 + \frac{4}{n} \le p < 1 + \frac{4}{n-2}$（当 $n=1,2$ 时为 $p \ge 1 + \frac{4}{n}$）。设非零初值 $u_0 \in \Sigma = H^1(\mathbb{R}^n) \cap L^2(|x|^2 dx)$ 满足下列任一聚焦条件：
1. **负能量条件**：$E(u_0) < 0$；
2. **零能量向内汇聚条件**：$E(u_0) = 0$ 且初始径向动量 $V'(0) < 0$；
3. **正能量强透镜预聚焦条件**：$E(u_0) > 0$ 且 $V'(0) < -4\sqrt{2 E(u_0) V(0)}$（例如在激光入射端加一块强会聚二次相位透镜 $u_0(x) = e^{-i\kappa |x|^2}\phi(x)$，$\kappa \gg 1$）。

则局部光滑强解的极大正向存在时间**必然严格有限（$T_{\max} < +\infty$）**，且在趋近坍缩时刻时发生梯度爆破：

$$
\lim_{t \uparrow T_{\max}} \|\nabla u(t)\|_{L^2(\mathbb{R}^n)} = +\infty, \qquad \lim_{t \uparrow T_{\max}} \|u(t)\|_{L^\infty(\mathbb{R}^n)} = +\infty.
$$

**【证明几何策略】**  
假设光滑解能够活到无穷远（$T_{\max} = +\infty$）。由于 $n(p-1) - 4 \ge 0$，引理 17.2 给出二阶微分不等式 $V''(t) \le 16 E(u_0)$。在条件 1–3 下，$V(t)$ 被上方一条**开口向下（或斜向下插入横轴）的二次抛物线** $P(t) := V(0) + V'(0)t + 8 E(u_0)t^2$ 死死压住！只要时间走到抛物线的正实根 $t_* > 0$，就会迫使非负方差 $0 \le V(t_*) \le P(t_*) = 0$ 撞穿横轴！但量子力学的**海森堡–外尔测不准原理（Heisenberg–Weyl Uncertainty Principle）**决不允许一团质量非零的有限梯度波包缩成一个零体积几何点：对 $M(u) = \int |u|^2\,dx$ 用 $\frac{1}{n}\nabla\cdot x = 1$ 分部积分并施用 Cauchy–Schwarz 不等式，立得普适几何下界

$$
M(u_0) = \int_{\mathbb{R}^n} |u|^2\,dx = -\frac{2}{n}\operatorname{Re}\int_{\mathbb{R}^n} \bar{u}(x\cdot\nabla u)\,dx \le \frac{2}{n}\sqrt{V(t)}\,\|\nabla u(t)\|_{L^2(\mathbb{R}^n)}. \tag{17.30}
$$

不等式 (17.30) 如同一道双刃铡刀：只要解在 $[0, t_*]$ 上光滑存在，一方面 $\|\nabla u(t)\|_{L^2} < \infty$ 严格禁止 $V(t)$ 触碰零点；另一方面若 $V(t) \downarrow 0$，则 $\|\nabla u(t)\|_{L^2} \ge \frac{n M(u_0)}{2\sqrt{V(t)}} \to +\infty$ 本身就已经提前引爆了梯度奇点！

**证明**  
采用反证法，假设极大存在时间 $T_{\max} = +\infty$。由 $p \ge 1 + \frac{4}{n}$ 知 $4(n(p-1) - 4) \ge 0$，故在一切 $t \ge 0$ 上对 (17.28) 略去非正的第二项得

$$
V''(t) \le 16 E(u_0), \qquad \forall t \ge 0.
$$

在 $[0,t]$ 上积分两次，得到抛物线比较上界：

$$
0 \le V(t) \le P(t) := V(0) + V'(0)t + 8 E(u_0) t^2, \qquad \forall t \ge 0. \tag{17.31}
$$

逐一核验三种情形下二次多项式 $P(t)$ 在 $(0, +\infty)$ 内的根：
- 情形 1（$E(u_0) < 0$）：二次项系数 $8E(u_0) < 0$，开口严格向下，而常数项 $V(0) > 0$，故 $P(t)$ 必有唯一正根 $t_* = \frac{-V'(0) - \sqrt{V'(0)^2 - 32 E(u_0)V(0)}}{16 E(u_0)} > 0$，当 $t > t_*$ 时 $P(t) < 0$；
- 情形 2（$E(u_0) = 0, V'(0) < 0$）：$P(t) = V(0) + V'(0)t$ 为斜率为负的直线，在 $t_* = -V(0)/V'(0) > 0$ 后变为负数；
- 情形 3（$E(u_0) > 0, V'(0) < -4\sqrt{2E(u_0)V(0)}$）：对称轴 $-V'(0)/(16E(u_0)) > 0$ 位于正半轴，且判别式 $\Delta_P = V'(0)^2 - 32 E(u_0)V(0) > 0$，故在正半轴两根之间满足 $P(t_*) < 0$。

上述三种情形均给出某个有限时刻 $t_* > 0$ 使得 $0 \le V(t_*) \le P(t_*) \le 0$（取首个零点则 $V(t_*) = 0$）。然而由海森堡不等式 (17.30) 及初值非零 $M(u_0) > 0$，在 $t = t_*$ 处有 $0 < M(u_0) \le \frac{2}{n}\sqrt{0}\cdot\|\nabla u(t_*)\|_{L^2} = 0$，荒谬！因此假设不成立，必有 $T_{\max} \le t_* < +\infty$。由定理 17.2 的爆破二择一准则知 $\lim_{t\uparrow T_{\max}}\|\nabla u(t)\|_{L^2} = +\infty$；至于峰值振幅，若 $\limsup_{t\uparrow T_{\max}}\|u(t)\|_{L^\infty}$ 反而有界，则由方程直接对能量或梯度做 Gronwall 估计将推知 $\|\nabla u(t)\|_{L^2}$ 在有限区间有界，矛盾（同理也可由 Gagliardo–Nirenberg 插值与 Strichartz 估计直接推出 $\|u(t)\|_{L^\infty} \to +\infty$）。证毕！ $\blacksquare$

> **【深度辨析：真实爆破时刻 $T_{\max}$ 处方差 $V(T_{\max})$ 一定等于零吗？】**  
> 初学者极易犯一个概念误区，以为定理 17.3 说明波包的全部质量都在 $T_{\max}$ 时刻缩成了原点以致 $V(T_{\max}) = 0$。**恰恰相反，对绝大多数一般初值而言，真实坍缩发生在抛物线触底之前（$T_{\max} < t_*$），且 $V(T_{\max}) > 0$！** 物理图像非常清晰：当强激光束向中心自聚焦时，并不需要把整束激光百分之百的能量全塞进针尖里——它只需要在光斑核心剥离出一小团携带临界质量（见下文 Townes 质量 $\|Q\|_{L^2}$）的浓缩核冲向无穷大引爆 $H^1$ 奇点，而外围剩余的光环（Radiative Halo）依然悠闲地散布在有限半径处，贡献严格为正的转动惯量 $V(T_{\max}) > 0$！一旦核心在 $T_{\max} < t_*$ 率先引爆，$\nabla u$ 不再属于 $L^2$，经典薛定谔方程与 Virial 二阶导数公式在 $T_{\max}$ 那一瞬间立刻失效，抛物线 $P(t)$ 只是为最大存活寿命提供了一个简洁的几何天花板 $T_{\max} \le t_*$。

![图 17.4：Glassey Virial 转动惯量抛物线凹性界与海森堡测不准禁区几何](./img/fig_17_4.png)

*图 17.4：Glassey Virial 有限时间坍缩的抛物线比较几何与海森堡测不准壁垒。(a) 当 $E(u_0) < 0$ 时，二阶微分不等式 $V''(t) \le 16 E(u_0) < 0$ 将方差曲线压在开口向下的抛物线 $P(t)$ 下方；由于核心仅需聚集临界质量即可引爆梯度奇点而外围残留光环，一般光滑解在抛物线触零之前的 $T_{\max} < t_*$（此时 $V(T_{\max}) > 0$）便已发生爆破；(b) $(\sqrt{V}, \|\nabla u\|_{L^2})$ 相平面上的海森堡测不准双曲线禁区彻底封死了有限梯度解触碰 $V = 0$ 的可能。*

---

### 17.3.3 二维激光 Kerr 自聚焦的生死门槛：Weinstein 最佳常数与 Townes 基态孤子

现在我们将镜头对准 `§17.1.1` 提出的工程光学核心模型——**二维立方聚焦 NLS**（$n=2, p=3$，质量临界 $s_c = 0$）：

$$
i\partial_t u + \Delta u + |u|^2 u = 0, \qquad (x,t) \in \mathbb{R}^2 \times \mathbb{R}, \tag{17.32}
$$

其守恒质量（激光横截面总功率）为 $M(u) = \int_{\mathbb{R}^2}|u|^2\,dx$，守恒哈密顿能量为

$$
E(u) = \int_{\mathbb{R}^2} \left( \frac{1}{2}|\nabla u|^2 - \frac{1}{4}|u|^4 \right) dx. \tag{17.33}
$$

实验激光工程师最关心的问题不是能量正负，而是**输入激光功率 $M(u_0) = \|u_0\|_{L^2}^2$ 的安全上限**：究竟多高功率的激光束穿过蓝宝石镜片时绝对不会自聚焦打坏镜片？

答案系于方程 (17.32) 的驻波平衡态（Standing Wave）$u(x,t) = e^{it} Q(x)$。代入 (17.32) 消去时间谐波因子 $e^{it}$，实包络 $Q(x)$ 满足二维半线性椭圆本征方程：

$$
-\Delta Q + Q = |Q|^2 Q, \qquad x \in \mathbb{R}^2. \tag{17.34}
$$

由变分极小化结合第 9 章 §9.4 的 Schwarz 球对称递减重排与椭圆常微分方程唯一性定理（Chiao–Garmire–Townes 1964 物理发现，Berestycki–Lions 1983 存在性，Kwong 1989 严格唯一性），方程 (17.34) 在 $H^1(\mathbb{R}^2)$ 中除去空间平移外存在**唯一的光滑严格正、径向对称单调递减并在无穷远指数衰减（$Q(r) \sim c r^{-1/2}e^{-r}$）的基态解 $Q = Q(|x|)$**，光学界尊称为 **Townes 孤子（Townes Soliton / Townes Profile）**。

让我们用两行精妙的 **Pohozaev 变分恒等式**算出 Townes 基态 $Q$ 的动能、势能与总能量之间的精确比例：
1. 将椭圆方程 (17.34) 两端乘以 $Q$ 在 $\mathbb{R}^2$ 上积分，分部积分得
   $$
   \|\nabla Q\|_{L^2(\mathbb{R}^2)}^2 + \|Q\|_{L^2(\mathbb{R}^2)}^2 = \|Q\|_{L^4(\mathbb{R}^2)}^4;
   $$
2. 将 (17.34) 两端乘以空间膨胀探针 $x\cdot\nabla Q$ 在二维平面 $\mathbb{R}^2$（注意 $n=2$！）上分部积分：因为 $\int_{\mathbb{R}^2} \nabla Q\cdot\nabla(x\cdot\nabla Q)\,dx = \left(1 - \frac{2}{2}\right)\|\nabla Q\|_{L^2}^2 \equiv 0$（二维 Dirichlet 能量共形尺度不变！），故动能项神奇消失，仅剩质量与四次项直接对话：
   $$
   0 - \frac{2}{2}\|Q\|_{L^2(\mathbb{R}^2)}^2 = -\frac{2}{4}\|Q\|_{L^4(\mathbb{R}^2)}^4 \implies \|Q\|_{L^4(\mathbb{R}^2)}^4 = 2\|Q\|_{L^2(\mathbb{R}^2)}^2!
   $$

联立两式，瞬间解出 Townes 基态的三位一体黄金恒等式：

$$
\|\nabla Q\|_{L^2(\mathbb{R}^2)}^2 = \|Q\|_{L^2(\mathbb{R}^2)}^2 = \frac{1}{2}\|Q\|_{L^4(\mathbb{R}^2)}^4, \qquad \text{从而 } E(Q) = \frac{1}{2}\|\nabla Q\|_{L^2}^2 - \frac{1}{4}\|Q\|_{L^4}^4 \equiv 0! \tag{17.35}
$$

Townes 孤子 $Q$ 的哈密顿总能量不多不少**精确等于零**！1983 年，Michael Weinstein 进一步揭示：Townes 孤子 $Q$ 正是二维临界 Gagliardo–Nirenberg 不等式的精确极值函数，由此一锤定音划出了二维激光自聚焦的精确功率阈值：

**定理 17.4（Weinstein 最佳常数与 Townes 孤子质量阈值定理，1983）**  
设 $Q \in H^1(\mathbb{R}^2)$ 为方程 (17.34) 的唯一正径向 Townes 基态（数值精确质量为 $\|Q\|_{L^2(\mathbb{R}^2)}^2 \approx 11.700896$，即 $\|Q\|_{L^2(\mathbb{R}^2)} \approx 3.420657$）。
1. **最佳二维 Gagliardo–Nirenberg 不等式**：对一切非零 $u \in H^1(\mathbb{R}^2)$，成立精确上界
   $$
   \|u\|_{L^4(\mathbb{R}^2)}^4 \le \frac{2}{\|Q\|_{L^2(\mathbb{R}^2)}^2} \|u\|_{L^2(\mathbb{R}^2)}^2 \|\nabla u\|_{L^2(\mathbb{R}^2)}^2, \tag{17.36}
   $$
   且等号成立当且仅当 $u(x) = \alpha e^{i\theta} Q\big(\lambda(x - x_0)\big)$（$\alpha > 0, \lambda > 0, \theta \in \mathbb{R}, x_0 \in \mathbb{R}^2$）。
2. **亚阈值全局光滑存在性（$\|u_0\|_{L^2} < \|Q\|_{L^2}$）**：若初值质量严格低于 Townes 阈值，即 $\|u_0\|_{L^2(\mathbb{R}^2)} < \|Q\|_{L^2(\mathbb{R}^2)}$，则对任意 $u_0 \in H^1(\mathbb{R}^2)$，对应强解的能量恒正且梯度一致有界：
   $$
   \frac{1}{2}\left( 1 - \frac{\|u_0\|_{L^2(\mathbb{R}^2)}^2}{\|Q\|_{L^2(\mathbb{R}^2)}^2} \right) \|\nabla u(t)\|_{L^2(\mathbb{R}^2)}^2 \le E(u_0), \qquad \forall t \in \mathbb{R}, \tag{17.37}
   $$
   故解在全时间轴 $t \in (-\infty, +\infty)$ 上**全局光滑存在**（且由 Dodson 2015 定理知在 $L^2$ 意义下向远场自由散射！）。
3. **阈值的绝对尖锐性（$\|u_0\|_{L^2} \ge \|Q\|_{L^2}$）**：
   - 恰在阈值 $\|u_0\|_{L^2} = \|Q\|_{L^2}$ 处，除永恒驻波 $e^{it}Q(x)$ 外，对任意给定的有限爆破时刻 $T > 0$，存在显式**伪共形坍缩爆破解**
     $$
     S_T(x,t) := \frac{1}{T - t} \exp\left( -i\frac{|x|^2}{4(T - t)} + \frac{i}{T - t} \right) Q\left( \frac{x}{T - t} \right), \qquad t < T, \tag{17.38}
     $$
     满足 $\|S_T(\cdot, t)\|_{L^2(\mathbb{R}^2)} \equiv \|Q\|_{L^2(\mathbb{R}^2)}$，但在 $t \uparrow T$ 时空间尺度以 $(T-t)$ 线性坍缩为零，$\|\nabla S_T(\cdot, t)\|_{L^2} \asymp (T-t)^{-1} \to +\infty$，质量密度浓缩为原点处的 Dirac 奇点 $|S_T(x,t)|^2 \rightharpoonup \|Q\|_{L^2}^2 \delta_0(x)$！
   - 对任意超阈值质量 $m > \|Q\|_{L^2}$，只需取缩放振幅初值 $u_0(x) = (m/\|Q\|_{L^2}) Q(x) \in \Sigma$，即有 $\|u_0\|_{L^2} = m$ 且 $E(u_0) = \frac{1}{2}\left(\frac{m^2}{\|Q\|_{L^2}^2} - \frac{m^4}{\|Q\|_{L^2}^4}\right)\|Q\|_{L^2}^2 < 0$，由定理 17.3 立知必在有限时间内坍缩爆炸！

**【证明与物理评注】**  
定理 17.4 的核心在于极小化尺度与振幅双不变的 Weinstein 商泛函

$$
J(u) := \frac{\|u\|_{L^2(\mathbb{R}^2)}^2 \|\nabla u\|_{L^2(\mathbb{R}^2)}^2}{\|u\|_{L^4(\mathbb{R}^2)}^4}.
$$

利用 Schwarz 球对称递减重排 $u^*$（第 9 章 §9.4：保持 $L^2$ 与 $L^4$ 范数不变而压低 $\|\nabla u^*\|_{L^2} \le \|\nabla u\|_{L^2}$）消去平移逃逸自由度，再用尺度和振幅归一化固定 $\|u_k\|_{L^2} = 1, \|\nabla u_k\|_{L^2} = 1$，径向 Strauss 引理 $|u_k(r)| \le C r^{-1/2}\|u_k\|_{H^1}$ 赋予径向子空间紧嵌入 $H^1_{\mathrm{rad}}(\mathbb{R}^2) \Subset L^4(\mathbb{R}^2)$，确保极小点 $u_* > 0$ 必能达到！对极小点写出欧拉–拉格朗日变分方程 $\delta J(u_*) = 0$，经常数重标度后恰好化为 Townes 方程 (17.34)；代入 (17.35) 即算出最小值 $\min J = J(Q) = \frac{\|Q\|_{L^2}^2 \|Q\|_{L^2}^2}{2\|Q\|_{L^2}^2} = \frac{1}{2}\|Q\|_{L^2}^2$，倒过来就是不等式 (17.36)！将 (17.36) 代入能量表达式 $E(u) = \frac{1}{2}\|\nabla u\|_{L^2}^2 - \frac{1}{4}\|u\|_{L^4}^4$ 并结合质量守恒 $\|u(t)\|_{L^2} = \|u_0\|_{L^2}$，一行代数即得强制下界 (17.37)。至于显式解 (17.38)，它直接由质量临界 NLS 的**伪共形反演对称性（Pseudo-Conformal Symmetry）**——若 $v(y,s)$ 解 (17.32)，则 $u(x,t) = (T-t)^{-n/2}e^{-i\frac{|x|^2}{4(T-t)}} v\big(\frac{x}{T-t}, \frac{1}{T-t}\big)$ 亦严格解 $n$ 维质量临界聚焦 NLS（习题 17.2）——作用在行进相位孤子 $v(y,s) = e^{is}Q(y)$ 上浑然天成！

更令人拍案叫绝的是后续的现代突破：Frank Merle（1993）证明在阈值 $\|u_0\|_{L^2} = \|Q\|_{L^2}$ 上，除去平移、相位、标度变换后，**$S_T(x,t)$ 是宇宙间唯一的有限时间爆破解**！但它像立在针尖上的铅笔一样不稳定；当激光输入功率略微超出阈值（$\|Q\|_{L^2} < \|u_0\|_{L^2} < \|Q\|_{L^2} + \alpha_0$）时，Galina Perelman（2001）与 Merle–Raphaël（2003–2006）耗费数百页精细谱分析严格证明了困扰光学界三十年的**普适对数–对数坍缩律（Log-Log Law）**：稳定的真实激光光斑以略快于自相似抛物律 $(T-t)^{-1/2}$ 的普适速率向 Townes 核心坍缩：

$$
\|\nabla u(t)\|_{L^2(\mathbb{R}^2)} \asymp \left( \frac{\ln|\ln(T_{\max} - t)|}{T_{\max} - t} \right)^{\frac{1}{2}}, \qquad t \uparrow T_{\max}! \tag{17.39}
$$

---

### 17.3.4 计算实验原理：Petviashvili 重整化基态迭代与保结构分裂谱坍缩模拟

为了在计算机屏幕上亲眼目睹定理 17.4 揭示的“相差几个百分点的质量，命运却有云泥之别”的物理奇观，我们来剖析本章核心计算实验（对应 `sec17_03_2d_nls_townes_collapse.py`）背后的两大数值算法支柱。

**支柱一：为什么朴素不动点迭代算不出 Townes 孤子？Petviashvili 稳定化重整化因子！**  
为高精度求取椭圆方程 $(1 - \Delta)Q = Q^3$ 的基态 $Q(x,y)$，最自然的想法是在傅里叶空间写 Picard 迭代 $Q_{k+1} = (1 - \Delta)^{-1}(Q_k^3)$，即 $\widehat{Q_{k+1}}(\xi) = (1 + |\xi|^2)^{-1}\widehat{Q_k^3}(\xi)$。然而动手一算就会发现：无论初值猜得多准，迭代几步后要么指数爆炸到 $\infty$，要么迅速衰减成恒零解 $0$！原因何在？在不动点 $Q$ 处沿纯振幅伸缩方向 $Q \mapsto (1+\varepsilon)Q$ 线性化该映射：左边线性逆算子是一次齐次的 $(1+\varepsilon)Q$，右边三次幂却是三次齐次的 $(1+\varepsilon)^3 Q \approx (1 + 3\varepsilon)Q$——映射沿径向振幅方向具有**严格大于 $1$ 的不稳定本征值 $\lambda_1 = 3 > 1$**！

1976 年，苏联物理学家 V. I. Petviashvili 发明了一个神来之笔：在每一步迭代末尾乘上一个自动校准振幅标度的无量纲泛函幂次因子（称为 **Petviashvili 稳定化因子**）：

$$
M_k := \frac{\langle (1 - \Delta)Q_k, Q_k \rangle_{L^2}}{\langle Q_k^p, Q_k \rangle_{L^2}} = \frac{\int (1 + |\xi|^2)|\widehat{Q_k}(\xi)|^2\,d\xi}{(2\pi)^n \int |Q_k(x)|^{p+1}\,dx}, \qquad Q_{k+1} := M_k^{\gamma} (1 - \Delta)^{-1}(Q_k^p). \tag{17.40}
$$

在真解 $Q$ 处显然有 $M(Q) = 1$。那么指数 $\gamma$ 该取多少？将试探扰动 $Q_k = c Q$ 代入右端，算得 $M_k = c^{1-p}$，从而 $Q_{k+1} = c^{(1-p)\gamma + p} Q$！令振幅误差幂指数**彻底清零** $(1-p)\gamma + p = 0$，立即解出最优超收敛指数

$$
\gamma_{\mathrm{opt}} = \frac{p}{p - 1} \qquad \left(\text{对三次方程 } p = 3 \text{ 恰为 } \gamma_{\mathrm{opt}} = \frac{3}{2}!\right).
$$

这一幂次因子瞬间把原本发散的主本征值 $p = 3$ 精确压成 $0$，而其余所有正交谱本征值均落在单位圆内，使二维 FFT 迭代在短短 30 步内将残差压至机器精度 $10^{-14}$，算出 $\|Q\|_{L^2}^2 = 11.70089598\dots$！

**支柱二：保质量辛分裂谱格式（Strang Split-Step Fourier）与动态重标度思想**  
求解动力学演化 $i\partial_t u = (-\Delta - |u|^2)u$ 时，若采用普通显式龙格–库塔格式，不仅受制于极其苛刻的色散稳定性条件 $\Delta t \lesssim (\Delta x)^2$，更致命的是数值耗散会人为篡改总质量 $\|u\|_{L^2}^2$——对于紧贴临界阈值 $\|Q\|_{L^2}$ 的模拟而言，哪怕 $1\%$ 的虚假质量流失也会把本该坍缩的光束变成色散伪解！

为此我们采用二阶对称 **Strang 时间算子分裂傅里叶伪谱法**（第 30 章保结构算法的经典范例）：将单步演化 $\Delta t$ 拆成“半步自由色散 $\to$ 整步非线性局部调相 $\to$ 半步自由色散”三明治对称结构：
1. **自由色散半步** $i\partial_t u + \Delta u = 0$：在二维 FFT 频率空间中乘以纯单位模相位因子 $\hat{u}(\xi) \leftarrow e^{-i\frac{\Delta t}{2}|\xi|^2}\hat{u}(\xi)$，严格保持离散 Plancherel 质量不变；
2. **非线性 Kerr 整步** $i\partial_t u + |u|^2 u = 0$：注意在这步中局部模长 $|u(x)|^2$ 自身完全守恒（$\partial_t |u|^2 = 0$）！故该非线性常微分方程在每个物理格点上拥有**零截断误差的精确解析解** $u(x) \leftarrow \exp\big(i \Delta t |u(x)|^2\big) u(x)$，逐点模长丝毫不变！

两个幺正子流复合而成的 Strang 算子在离散层面上实现了**机器精度级（$\sim 10^{-15}$）的严格质量守恒与时间反演对称性**。而当超阈值解逼近爆破时刻、峰值暴涨数千倍导致固定网格分辨率不足时，前沿数值研究进一步引入以当前峰值倒数定义局部尺度 $L(t) := \|\nabla Q\|_{L^2} / \|\nabla u(t)\|_{L^2}$ 的**动态重标度方法（Dynamic Rescaling Method，McLaughlin–Papanicolaou–Sulem–Sulem 1986）**，变换到随波包同步收缩的放大镜坐标系 $\xi = x / L(t)$ 与重参数化慢时间 $\tau = \int_0^t L(s)^{-2}ds$ 中，把有限时间奇点拉长到 $\tau \to +\infty$，从而能在 $10^{10}$ 倍聚焦倍率下精准捕获对数–对数律 (17.39)。

下面给出可直接研读的精炼自包含核心算法实现逻辑（纯算法结构展示）：

```python
import numpy as np

def compute_townes_and_evolve(N=256, L_box=12.0, dt=1e-3, n_steps=1800):
    # 1. 构建二维周期计算域 [-L_box, L_box)^2 与精确傅里叶波数网格
    dx = 2.0 * L_box / N
    x = np.linspace(-L_box, L_box, N, endpoint=False)
    X, Y = np.meshgrid(x, x, indexing='ij')
    R2 = X**2 + Y**2
    k = np.fft.fftfreq(N, d=dx) * 2.0 * np.pi
    KX, KY = np.meshgrid(k, k, indexing='ij')
    K2 = KX**2 + KY**2

    # 2. Petviashvili 重整化不动点迭代求解 Townes 基态 (-Delta + 1)Q = Q^3
    Q = 2.0 * np.exp(-0.5 * R2)
    inv_helmholtz = 1.0 / (1.0 + K2)
    for _ in range(60):
        Q_hat = np.fft.fft2(Q)
        Q3_hat = np.fft.fft2(Q**3)
        num = np.sum((1.0 + K2) * np.abs(Q_hat)**2) / (N**2)
        den = np.sum(Q**4)
        M_factor = (num / den) ** 1.5          # 最优稳定化幂次 gamma = p/(p-1) = 3/2
        Q_next = M_factor * np.real(np.fft.ifft2(inv_helmholtz * Q3_hat))
        if np.max(np.abs(Q_next - Q)) < 1e-13:
            Q = Q_next
            break
        Q = Q_next

    mass_Q = np.sum(Q**2) * dx**2              # 验证 ||Q||_{L^2}^2 ≈ 11.700896

    # 3. Strang 二阶对称分裂谱演化对比：亚阈值 (0.98||Q||) vs 超阈值 (1.05||Q||)
    lin_half = np.exp(-0.5j * dt * K2)
    results = {}
    for label, scale in [('subcritical_0.98', 0.98), ('supercritical_1.05', 1.05)]:
        u = (scale * Q).astype(np.complex128)
        peaks, virials = [], []
        for _ in range(n_steps):
            peaks.append(np.max(np.abs(u)))
            virials.append(np.sum(R2 * np.abs(u)**2) * dx**2)
            # 对称三明治分裂：半步色散 -> 整步非线性精确调相 -> 半步色散
            u = np.fft.ifft2(lin_half * np.fft.fft2(u))
            u = np.exp(1.0j * dt * np.abs(u)**2) * u
            u = np.fft.ifft2(lin_half * np.fft.fft2(u))
        results[label] = (u, np.array(peaks), np.array(virials))
    return X, Y, Q, mass_Q, results
```

![图 17.5：二维立方聚焦 NLS 基态 Townes 孤子径向剖面与亚临界/超阈值激光演化三维对比](./img/fig_17_5.png)

*图 17.5 二维立方聚焦 NLS（光学 Kerr 自聚焦模型）的 Townes 孤子阈值分岔数值实验。(a) 经 Petviashvili 重整化迭代精确求出的径向基态 Townes 孤子 $Q(r)$（$Q(0)\approx 2.206,\ \|Q\|_{L^2}^2\approx 11.701,\ E(Q)=0$）及等质量等方差高斯近似对照；(b) 当输入振幅下调 $2\%$（$\|u_0\|_{L^2}=0.98\|Q\|_{L^2},\ E>0$）时，衍射压倒 Kerr 自吸引，光斑平滑展宽衰减；(c) 当输入振幅上调 $5\%$（$\|u_0\|_{L^2}=1.05\|Q\|_{L^2},\ E<0$）时，自聚焦效应引发雪崩式向心成丝，形成针尖奇峰并伴随外围残余光环。*

![图 17.6：Townes 阈值两侧演化光斑的峰值振幅与 Virial 方差抛物线数值验证](./img/fig_17_6.png)

*图 17.6 Townes 阈值两侧演化的中心峰值追踪与 Glassey Virial 恒等式高精度数值验证。(a) 中心振幅 $|u(0,t)|$ 演化对比（$0.98Q$ 衰减、$1.00Q$ 驻波守恒、$1.05Q$ 在 $T_{\max}\approx 1.54$ 处陡峭爆破），内嵌小图显示二阶保结构分裂格式的机器精度质量守恒检验；(b) 数值空间方差 $V_{\mathrm{num}}(t)$（实线）在光滑存在区间内与解析抛物线 $V(0)+8E(u_0)t^2$（空心圆圈与虚线）严格重合，并实证超阈值解在抛物线零点 $t_*\approx 1.70$ 之前的 $T_{\max}\approx 1.54$（此时 $V(T_{\max})\approx 2.73>0$）已提前完成核心奇点坍缩。*

---

## 17.4 散焦排斥与远场自由化：Morawetz 单调性恒等式与非线性散射

### 17.4.1 全局存在之后的终极追问：渐近完全性与非线性散射

现在我们将相互作用开关拨回**散焦排斥（$\mu = +1$）**，考察方程

$$
i\partial_t u + \Delta u = |u|^{p-1} u, \qquad (x,t) \in \mathbb{R}^n \times \mathbb{R}, \tag{17.41}
$$

对应具有正散射长度 $a_s > 0$ 的排斥型 $^{87}\mathrm{Rb}$ 玻色–爱因斯坦凝聚体或热散焦光学介质。在能量次临界范围 $1 < p < 1 + \frac{4}{n-2}$ 内，定理 17.2 的第三款已经借助恒正哈密顿能量

$$
E(u(t)) = \int_{\mathbb{R}^n} \left( \frac{1}{2}|\nabla u(x,t)|^2 + \frac{1}{p+1}|u(x,t)|^{p+1} \right) dx = E(u_0)
$$

轻而易举排除了任何有限时间爆破（$T_{\max} = +\infty$）。但对于追求彻底理解演化命运的数学物理学家来说，“解不死”仅仅是故事的起点，真正深刻的大时间动力学追问在于：

**当时间 $t \to \pm\infty$ 趋向无穷远未来与过去时，非线性波包 $u(x,t)$ 会展现出怎样的大尺度渐近行为？** 它会不会在局部残留下一团永远不散开的振荡能量疙瘩（类似第 16 章 §16.5 的呼吸子 Breather），或者保持某种缓慢的非线性自耦合调制？还是说，由于动能色散与正压强排斥的双重向外推挤，波包密度 $|u(x,t)|$ 会摊薄得如此彻底，以至于非线性自相互作用项 $|u|^{p-1}u$ 在大时间下完全熄灭，**让一头高度非线性的演化解在无穷远处返璞归真，渐近蜕变为一列纯粹的自由线性薛定谔物质波**？

这一现象在量子场论与现代色散 PDE 中称为**渐近完全性（Asymptotic Completeness）**或**非线性散射（Nonlinear Scattering）**：

**定义 17.3（$H^1$ 渐近自由化 / 非线性散射）**  
设 $u \in C(\mathbb{R}; H^1(\mathbb{R}^n))$ 为非线性薛定谔方程 (17.1) 的全局解。若存在两个渐近自由态（散射轮廓）$u_+, u_- \in H^1(\mathbb{R}^n)$，使得当 $t \to \pm\infty$ 时非线性演化轨道与自由线性演化轨道在能量范数意义下渐近重合：

$$
\lim_{t \to +\infty} \big\| u(t) - e^{it\Delta} u_+ \big\|_{H^1(\mathbb{R}^n)} = 0, \qquad \lim_{t \to -\infty} \big\| u(t) - e^{it\Delta} u_- \big\|_{H^1(\mathbb{R}^n)} = 0, \tag{17.42}
$$

则称解 $u$ 在 $H^1(\mathbb{R}^n)$ 中**向远场正向与负向散射（Scatters as $t \to \pm\infty$）**。利用 $e^{it\Delta}$ 在 $H^1(\mathbb{R}^n)$ 上的幺正等距性，(17.42) 等价于相互作用绘景轮廓 $f(t) := e^{-it\Delta}u(t)$ 在 $H^1(\mathbb{R}^n)$ 中当 $t \to \pm\infty$ 时存在强极限 $u_\pm$！

如何才能证出散射？观察 Duhamel 公式变形 $e^{-it\Delta}u(t) = u_0 - i\int_0^t e^{-is\Delta}\big(|u(s)|^{p-1}u(s)\big)\,ds$：要证明右端广义积分在 $t \to +\infty$ 时在 $H^1$ 中绝对收敛，**核心瓶颈在于必须拿下一条横跨整个无穷时间轴 $t \in (-\infty, +\infty)$ 的全局时空可积性先验界**（如 $\|u\|_{L^q_t(\mathbb{R}; L^r_x)} < \infty$），证明波包绝不在任何有限区域长时间逗留！

---

### 17.4.2 径向扩张乘子几何：为什么用线性距离 $|x|$ 取代二次权重 $|x|^2$？

既然上一节的 Glassey Virial 恒等式 (17.27) 在散焦 $\mu = +1$ 时给出恒正加速度 $V''(t) = 8\|\nabla u\|_{L^2}^2 + \frac{4n(p-1)}{p+1}\|u\|_{L^{p+1}}^{p+1} > 0$，我们能不能直接把 $V''(t)$ 从 $-\infty$ 到 $+\infty$ 积分来提取全局时空先验界呢？

试一下就会立刻发现**二次权重 $a(x) = |x|^2$ 在大时间问题上有两个致命软肋**：
1. 要求初值满足额外空间衰减 $|x|u_0 \in L^2$，跳出了纯粹的物理能量空间 $H^1(\mathbb{R}^n)$；
2. 更致命的是，一阶导数 $V'(t) = 4\operatorname{Im}\int \bar{u}(x\cdot\nabla u)\,dx$ 中的乘子向量场 $\nabla(|x|^2) = 2x$ 在无穷远处无界增长！随着波包向外扩散，$|V'(t)| \lesssim \sqrt{V(t)}\|\nabla u\|_{L^2} \sim C t$ 随时间线性发散，$\int_{-T}^T V''(t)\,dt = V'(T) - V'(-T) \to +\infty$ 根本给不出有限上界！

1968 年，纽约大学库朗研究所的女性数学泰斗 **Cathleen Synge Morawetz** 在研究带障碍物的非线性 Klein–Gordon 方程时，提出了一记名垂青史的几何妙招（后由 Lin–Strauss 1978 移植到非线性薛定谔方程）：**把无界增长的二次抛物面权重 $|x|^2$，换成斜率处处有界的线性圆锥距离函数 $a(x) := |x|$！**

让我们算一算一般光滑实值径向权重函数 $a(x)$ 所生成的局部径向动量泛函

$$
M_a(t) := 2\operatorname{Im}\int_{\mathbb{R}^n} \bar{u}(x,t)\,\nabla a(x)\cdot\nabla u(x,t)\,dx \tag{17.43}
$$

的时间导数，看看权重 $a(x) = |x|$ 究竟隐藏着怎样天造地设的黎曼几何正定性！

**引理 17.3（一般权重局部 Virial–Morawetz 动量变化率恒等式）**  
设 $a \in C^4(\mathbb{R}^n; \mathbb{R})$ 且各阶导数满足适当增长控制使积分收敛，则 NLS 方程 (17.1) 的光滑速降解满足精确恒等式：

$$
\frac{d}{dt} M_a(t) = 4\int_{\mathbb{R}^n} \partial_j\bar{u}\,(\partial_{jk}^2 a)\,\partial_k u\,dx - \int_{\mathbb{R}^n} (\Delta^2 a)|u|^2\,dx + \frac{2(p-1)\mu}{p+1}\int_{\mathbb{R}^n} (\Delta a)|u|^{p+1}\,dx, \tag{17.44}
$$

其中隐式求和遍历 $j,k = 1,\dots,n$，$\Delta^2 a = \Delta(\Delta a)$ 为双拉普拉斯算子。

**证明**  
完全平行于引理 17.2（取 $a(x) = |x|^2$ 时 $\nabla a = 2x$，$M_{|x|^2}(t) = V'(t)$，可随时核对常数！）。对 (17.43) 求时间导数，并将第二项 $\int \bar{u}(\nabla a\cdot\nabla\partial_t u)\,dx = -\int (\nabla\bar{u}\cdot\nabla a + \bar{u}\Delta a)\partial_t u\,dx$ 分部积分：

$$
\frac{d}{dt}M_a(t) = 2\operatorname{Im}\int_{\mathbb{R}^n} \big[ \partial_t\bar{u}(\nabla a\cdot\nabla u) - (\nabla a\cdot\nabla\bar{u})\partial_t u \big] dx - 2\operatorname{Im}\int_{\mathbb{R}^n} (\Delta a)\bar{u}\partial_t u\,dx = \operatorname{Im}\int_{\mathbb{R}^n} \partial_t\bar{u}\,\big(4\nabla a\cdot\nabla u + 2(\Delta a)u\big)\,dx.
$$

代入 $\partial_t\bar{u} = -i\Delta\bar{u} + i\mu |u|^{p-1}\bar{u}$：
- **非线性部分**：利用 $4\operatorname{Re}(|u|^{p-1}\bar{u}\nabla u) = \frac{4}{p+1}\nabla(|u|^{p+1})$ 分部积分，得 $\mu\left(-\frac{4}{p+1} + 2\right)\int (\Delta a)|u|^{p+1}\,dx = \frac{2(p-1)\mu}{p+1}\int (\Delta a)|u|^{p+1}\,dx$；
- **线性色散部分**：计算 $\operatorname{Re}\int \big[-4\Delta\bar{u}(\partial_j a\,\partial_j u) - 2(\Delta a)u\Delta\bar{u}\big] dx$。对第一项做一次分部积分：
  $$
  4\operatorname{Re}\int \partial_k\bar{u}\,\partial_k(\partial_j a\,\partial_j u)\,dx = 4\int \partial_k\bar{u}\,(\partial_{jk}^2 a)\,\partial_j u\,dx + 2\int \partial_j a\,\partial_j(|\nabla u|^2)\,dx = 4\int \partial_j\bar{u}\,(\partial_{jk}^2 a)\,\partial_k u\,dx - 2\int (\Delta a)|\nabla u|^2\,dx;
  $$
  对第二项做分部积分：
  $$
  -2\operatorname{Re}\int (\Delta a)u\Delta\bar{u}\,dx = 2\int (\Delta a)|\nabla u|^2\,dx + 2\operatorname{Re}\int \nabla(\Delta a)\cdot(u\nabla\bar{u})\,dx.
  $$
  两式相加，$\mp 2\int (\Delta a)|\nabla u|^2\,dx$ **分毫不差正负抵消**！最后利用 $2\operatorname{Re}(u\nabla\bar{u}) = \nabla(|u|^2)$ 对剩余项再分部积分一次：$\int \nabla(\Delta a)\cdot\nabla(|u|^2)\,dx = -\int (\Delta^2 a)|u|^2\,dx$，完美拼出 (17.44)！ $\blacksquare$

> **【几何透视：当 $a(x) = |x|$ 且维数 $n \ge 3$ 时，四重正定性的奇迹同盟！】**  
> 现在把圆锥距离 $a(x) = |x|$ 代入引理 17.3（严格证明时使用光滑双曲面逼近 $a_\varepsilon(x) = \sqrt{|x|^2 + \varepsilon^2}$ 后令 $\varepsilon \downarrow 0$），在三维及更高维空间 $n \ge 3$ 的散焦（$\mu = +1$）方程中，整整四个几何性质严丝合缝地站到了同一阵营：
> 1. **梯度有界性**：$\nabla(|x|) = \frac{x}{|x|}$ 是模长恒为 $1$ 的单位径向向外法向量场！因此由 Cauchy–Schwarz 不等式，对一切时刻 $t \in \mathbb{R}$，局部径向动量**永远被固定 $H^1$ 能量质量封顶**：
>    $$
>    |M_{|x|}(t)| \le 2\|u(t)\|_{L^2(\mathbb{R}^n)} \|\nabla u(t)\|_{L^2(\mathbb{R}^n)} \le 2\sqrt{2 E(u_0) M(u_0)} < \infty! \tag{17.45}
>    $$
> 2. **同心球面曲率半正定性**：Hessian 矩阵 $D^2(|x|) = \frac{1}{|x|}\left(I_n - \frac{x\otimes x}{|x|^2}\right)$ 正是半径为 $|x|$ 的同心球面的第二基本形式！它在径向为零，在球面切平面上恒正，精确提取出**角向动能密度** $\partial_j\bar{u}(\partial_{jk}^2|x|)\partial_k u = \frac{|\nabla_{\!S} u|^2}{|x|} \ge 0$（其中 $\nabla_{\!S} u = \nabla u - \frac{x}{|x|}(\frac{x}{|x|}\cdot\nabla u)$）！
> 3. **球面面积膨胀正散度**：$\Delta(|x|) = \nabla\cdot\left(\frac{x}{|x|}\right) = \frac{n-1}{|x|} > 0$（$n \ge 2$），乘上排斥非线性正系数 $\mu = +1$，给出严格正的势能冲刷项 $\frac{2(n-1)(p-1)}{p+1}\frac{|u|^{p+1}}{|x|} > 0$！
> 4. **三维牛顿势分布奇点与高维双调和正性**：计算 $-\Delta^2(|x|) = -\Delta\left(\frac{n-1}{|x|}\right)$！
>    - 当 **$n = 3$** 时，由第 5 章与第 10 章熟知的三维拉普拉斯基本解 $\Delta\left(\frac{1}{|x|}\right) = -4\pi\delta_0(x)$，有 $-\Delta^2(|x|) = -\Delta\left(\frac{2}{|x|}\right) = +8\pi\delta_0(x) \ge 0$！
>    - 当 **$n \ge 4$** 时，直接求导得 $-\Delta^2(|x|) = +\frac{(n-1)(n-3)}{|x|^3} > 0$！
>    （唯独一维 $n=1$ 与二维 $n=2$ 时 $-\Delta^2(|x|)$ 不具非负性，这解释了为何低维散射比三维更微妙！）

---

### 17.4.3 Lin–Strauss 散焦 Morawetz 不等式、交互 Morawetz 与三维散射证明

将上述四重几何正定性在全时间轴 $[-T, T]$ 上积分并令 $T \to +\infty$，单调增加且上下有界的函数 $M_{|x|}(t)$ 立即吐出全局可积性定理：

**定理 17.5（散焦 NLS 的 Morawetz 估计、交互 Morawetz 与三维渐近散射）**  
设空间维数 $n \ge 3$，散焦 NLS 方程 (17.41)（$\mu = +1$）的幂次满足 $1 < p < 1 + \frac{4}{n-2}$，初值 $u_0 \in H^1(\mathbb{R}^n)$。
1. **经典中心 Morawetz 不等式（Lin–Strauss 1978）**：全局解 $u$ 在全时空 $\mathbb{R} \times \mathbb{R}^n$ 上满足一致先验界（当 $n=3$ 时）：
   $$
   \int_{-\infty}^{+\infty} \int_{\mathbb{R}^3} \frac{|\nabla_{\!S} u(x,t)|^2}{|x|}\,dx\,dt + 2\pi \int_{-\infty}^{+\infty} |u(0,t)|^2\,dt + \frac{p-1}{p+1}\int_{-\infty}^{+\infty}\int_{\mathbb{R}^3} \frac{|u(x,t)|^{p+1}}{|x|}\,dx\,dt \le \|u_0\|_{L^2(\mathbb{R}^3)} \sup_{t\in\mathbb{R}}\|\nabla u(t)\|_{L^2(\mathbb{R}^3)}; \tag{17.46}
   $$
   当 $n \ge 4$ 时，中间项替换为 $\frac{(n-1)(n-3)}{4}\iint_{\mathbb{R}\times\mathbb{R}^n} \frac{|u(x,t)|^2}{|x|^3}\,dx\,dt$，第三项系数含 $(n-1)/2$。推论：**散焦方程 (17.41) 绝不存在任何非零有限能量驻波 $e^{i\omega t}\phi(x)$ 或时间周期呼吸子解！**
2. **三维平移不变交互 Morawetz 估计（I-team：Colliander–Keel–Staffilani–Takaoka–Tao 2004）**：当 $n = 3$ 时，解本身满足不带任何空间原点退化权重的纯 $L^4_{t,x}$ 时空先验界：
   $$
   \|u\|_{L^4_{t,x}(\mathbb{R}\times\mathbb{R}^3)}^4 = \int_{-\infty}^{+\infty}\int_{\mathbb{R}^3} |u(x,t)|^4\,dx\,dt \le C \|u_0\|_{L^2(\mathbb{R}^3)}^3 \sup_{t\in\mathbb{R}} \|\nabla u(t)\|_{L^2(\mathbb{R}^3)}. \tag{17.47}
   $$
3. **三维能量次临界渐近完全性（如三维排斥 BEC 方程 $p=3$）**：当 $n=3$ 且 $\frac{7}{3} < p < 5$（涵盖全部质量超临界至能量次临界范围，特别是物理最重要的三次 Gross–Pitaevskii 方程 $p=3$）时，任意 $u_0 \in H^1(\mathbb{R}^3)$ 所生成的全局解必在 $t \to \pm\infty$ 时向自由线性薛定谔波渐近散射（满足定义 17.3 的式 (17.42)）！

**【证明几何策略】**  
第 1 款只需用光滑双曲面 $a_\varepsilon(x) = \sqrt{|x|^2 + \varepsilon^2}$ 逼近圆锥 $|x|$：在三维空间 $n=3$ 中，直接求径向散度得 $\Delta a_\varepsilon(x) = \frac{2|x|^2 + 3\varepsilon^2}{(|x|^2+\varepsilon^2)^{3/2}} > 0$，再求一次三维拉普拉斯算出 $-\Delta^2 a_\varepsilon(x) = \frac{15\varepsilon^4}{(|x|^2 + \varepsilon^2)^{7/2}} > 0$ 处处严格为正且全空间积分恒等于 $8\pi$（即 $-\Delta^2 a_\varepsilon$ 恰为 $8\pi\delta_0(x)$ 的标准非负光滑磨光核！），代入引理 17.3 积分并令 $\varepsilon \downarrow 0$ 即可。

而第 2 款 I-team 的**交互 Morawetz 估计（Interaction Morawetz Estimate）**则是 21 世纪色散分析的一座丰碑！为什么经典估计 (17.46) 距离直接证出一般非径向初值的散射还差一口气？因为 (17.46) 分母里带着 $|x|$：万一有一小团波包沿着某条未知的弯曲轨迹 $x(t)$ 逃向无穷远 $|x(t)| \to \infty$，固定在原点 $0$ 的权重 $\frac{1}{|x|}$ 就会鞭长莫及！如果球对称初值 $u_0(x) = u_0(|x|)$ 被锁死在原点周围，Lin–Strauss 早在 1978 年就证出了散射；但对于一般非对称波包，怎么知道它的核心跑到哪里去了呢？I-team 给出了惊才绝艳的回答：**让波包自己给自己当坐标原点！** 把原点的 $8\pi\delta_0(x)$ 升级为双粒子乘积空间 $\mathbb{R}^3_x \times \mathbb{R}^3_y$ 上的**相对距离权重 $|x - y|$**，用波包在 $y$ 点的自身质量密度 $|u(y,t)|^2$ 对以 $y$ 为中心的 Morawetz 动量做加权平均，考察双粒子交互泛函

$$
M_{\mathrm{int}}(t) := 2\operatorname{Im}\iint_{\mathbb{R}^3 \times \mathbb{R}^3} |u(y,t)|^2\,\bar{u}(x,t)\frac{x - y}{|x - y|}\cdot\nabla_x u(x,t)\,dx\,dy! \tag{17.48}
$$

当对 $M_{\mathrm{int}}(t)$ 求时间导数时（同时对 $|u(y,t)|^2$ 使用连续性方程 $\partial_t|u(y)|^2 = -2\nabla_y\cdot\operatorname{Im}(\bar{u}\nabla u)(y)$，利用牛顿第三定律反对称性把角向动量与交叉项配成非负的 Cauchy–Schwarz 完全平方！），原本固定在原点的点值项 $8\pi\int |u(0,t)|^2\,dt$ 瞬间化身为全空间平移不变卷积 $\iint 8\pi\delta(x-y)|u(y,t)|^2 |u(x,t)|^2\,dx\,dy = 8\pi \int_{\mathbb{R}^3} |u(x,t)|^4\,dx$，一举斩获全时空 $L^4_{t,x}$ 界 (17.47)！下面我们完整演示第 1 款以及如何从 (17.47) 优雅证出三维 GP 方程（$p=3$）的渐近散射（一般 $\frac{7}{3} < p < 5$ 同理插值即得）。

**证明（第 1 款与第 3 款核心散射闭合）**  
**第一步：证经典 Morawetz 估计 (17.46)。**  
在 $n=3$ 中取光滑权重 $a_\varepsilon(x) = \sqrt{|x|^2 + \varepsilon^2}$（$\varepsilon > 0$）。直接微分验证得 $|\nabla a_\varepsilon| = \frac{|x|}{\sqrt{|x|^2+\varepsilon^2}} \le 1$，$D^2 a_\varepsilon(x) \ge \frac{1}{\sqrt{|x|^2+\varepsilon^2}}\left(I_3 - \frac{x\otimes x}{|x|^2}\right) \ge 0$，$\Delta a_\varepsilon(x) = \frac{2|x|^2 + 3\varepsilon^2}{(|x|^2+\varepsilon^2)^{3/2}} > 0$，以及 $-\Delta^2 a_\varepsilon(x) = \frac{15\varepsilon^4}{(|x|^2 + \varepsilon^2)^{7/2}} > 0$（注意 $\int_{\mathbb{R}^3} \frac{15}{(|y|^2+1)^{7/2}}\,dy = 4\pi\int_0^\infty \frac{15 r^2}{(r^2+1)^{7/2}}\,dr = 8\pi$，故 $-\Delta^2 a_\varepsilon$ 恰为 $8\pi\delta_0$ 的正定光滑磨光核！）。在引理 17.3 式 (17.44) 中取 $\mu = +1$ 并在 $[-T, T]$ 上对时间积分：

$$
\begin{aligned}
\int_{-T}^T \int_{\mathbb{R}^3} &\left[ \frac{4|\nabla_{\!S} u|^2}{\sqrt{|x|^2+\varepsilon^2}} + \frac{15\varepsilon^4 |u|^2}{(|x|^2+\varepsilon^2)^{7/2}} + \frac{2(p-1)}{p+1}\frac{2|x|^2+3\varepsilon^2}{(|x|^2+\varepsilon^2)^{3/2}}|u|^{p+1} \right] dx\,dt \\
&\le M_{a_\varepsilon}(T) - M_{a_\varepsilon}(-T) \le 4\|u_0\|_{L^2}\sup_{t\in\mathbb{R}}\|\nabla u(t)\|_{L^2}.
\end{aligned}
$$

先对连续函数 $u(\cdot, t)$ 令 $\varepsilon \downarrow 0$（应用 Fatou 引理与磨光核收敛），再令 $T \to +\infty$ 并两边同除以 $4$，即得 (17.46)！若存在非零驻波 $u(x,t) = e^{i\omega t}\phi(x)$，则左端第三项在无穷时间积分下发散为 $+\infty$，矛盾。

**第二步：由交互 Morawetz 界 $\|u\|_{L^4_{t,x}(\mathbb{R}\times\mathbb{R}^3)} < \infty$ 证三维三次散焦 GP 方程（$p=3$）的 $H^1$ 散射。**  
由质量与能量守恒，解在全实轴上一致有界：$\sup_{t\in\mathbb{R}}\|u(t)\|_{H^1(\mathbb{R}^3)} \le M_E < \infty$。又由三维 Sobolev 嵌入 $H^1(\mathbb{R}^3) \hookrightarrow L^2(\mathbb{R}^3) \cap L^6(\mathbb{R}^3) \hookrightarrow L^4(\mathbb{R}^3)$，立知 $\|u\|_{L^\infty_t(\mathbb{R}; L^4_x(\mathbb{R}^3))} \le C M_E < \infty$！将其与交互 Morawetz 全局界 $\|u\|_{L^4_{t,x}(\mathbb{R}\times\mathbb{R}^3)} < \infty$ 作几何平均插值，对任意时间子区间 $I \subset \mathbb{R}$ 有

$$
\|u\|_{L^8_t(I; L^4_x(\mathbb{R}^3))} \le \|u\|_{L^4_{t,x}(I\times\mathbb{R}^3)}^{\frac{1}{2}} \|u\|_{L^\infty_t(I; L^4_x(\mathbb{R}^3))}^{\frac{1}{2}} \le C M_E^{\frac{1}{2}} \|u\|_{L^4_{t,x}(I\times\mathbb{R}^3)}^{\frac{1}{2}}. \tag{17.49}
$$

现在选取三维非端点薛定谔可容许指数对 $(q,r) = \left(\frac{8}{3}, 4\right)$（核验：$\frac{2}{8/3} + \frac{3}{4} = \frac{3}{4} + \frac{3}{4} = \frac{3}{2} = \frac{n}{2}$！），其对偶指数为 $(q', r') = \left(\frac{8}{5}, \frac{4}{3}\right)$。观察三次非线性导数项 $|u|^2(1+|\nabla|)|u|$ 在时空 Hölder 拆分下的完美闭合：
- 空间指数：$\frac{1}{4} + \frac{1}{4} + \frac{1}{4} = \frac{3}{4} = \frac{1}{4/3}$；
- 时间指数：$\frac{1}{8} + \frac{1}{8} + \frac{3}{8} = \frac{5}{8} = \frac{1}{8/5}$！

于是在任意区间 $I = [t_a, t_b]$ 上应用定理 17.1 的 Strichartz 估计与 (17.49)：

$$
\begin{aligned}
\|u\|_{L^{8/3}_t(I; W^{1,4}_x)} &\le C_0 \|u(t_a)\|_{H^1_x} + C_0 \big\| |u|^2 u \big\|_{L^{8/5}_t(I; W^{1,4/3}_x)} \\
&\le C_0 M_E + C_1 \|u\|_{L^8_t(I; L^4_x)}^2 \|u\|_{L^{8/3}_t(I; W^{1,4}_x)} \\
&\le C_0 M_E + C_2 M_E \|u\|_{L^4_{t,x}(I\times\mathbb{R}^3)} \|u\|_{L^{8/3}_t(I; W^{1,4}_x)}.
\end{aligned} \tag{17.50}
$$

因为全局积分 $\iint_{\mathbb{R}\times\mathbb{R}^3}|u|^4\,dx\,dt < \infty$，我们可以将全时间轴 $\mathbb{R}$ 切分为**有限多个**首尾相连的区间 $\mathbb{R} = \bigcup_{k=1}^K I_k$，使得在每一段 $I_k$ 上都有 $C_2 M_E \|u\|_{L^4_{t,x}(I_k\times\mathbb{R}^3)} \le \frac{1}{2}$！在每一段上把 (17.50) 右端最后一项移到左端吸收，即得 $\|u\|_{L^{8/3}_t(I_k; W^{1,4}_x)} \le 2 C_0 M_E$；对有限个区间 $k = 1,\dots,K$ 求和，一举证出全局导数时空有界性：

$$
\|u\|_{L^{8/3}_t(\mathbb{R}; W^{1,4}_x(\mathbb{R}^3))} \le 2 K^{3/8} C_0 M_E < \infty! \tag{17.51}
$$

最后检验散射轮廓 $f(t) := e^{-it\Delta}u(t) = u_0 - i\int_0^t e^{-is\Delta}\big(|u(s)|^2 u(s)\big)\,ds$ 的 Cauchy 收敛性：对任意 $t_2 > t_1 \to +\infty$，应用定理 17.1 的对偶伴随估计 (17.15)（取 $(\tilde{q}, \tilde{r}) = (\frac{8}{3}, 4)$）：

$$
\big\| f(t_2) - f(t_1) \big\|_{H^1_x} = \left\| \int_{t_1}^{t_2} e^{-is\Delta}\big(|u|^2 u\big)\,ds \right\|_{H^1_x} \le C_2 M_E \|u\|_{L^4_{t,x}([t_1,t_2]\times\mathbb{R}^3)} \|u\|_{L^{8/3}_t(\mathbb{R}; W^{1,4}_x)} \xrightarrow{t_1, t_2 \to +\infty} 0!
$$

完备空间 $H^1(\mathbb{R}^3)$ 中的 Cauchy 性保证极限 $u_+ := \lim_{t\to+\infty} e^{-it\Delta}u(t) \in H^1(\mathbb{R}^3)$ 存在，用幺正算子 $e^{it\Delta}$ 推回即证 $\lim_{t\to+\infty}\|u(t) - e^{it\Delta}u_+\|_{H^1} = 0$（$t \to -\infty$ 完全同理）。证毕！ $\blacksquare$

![图 17.7：散焦 NLS 的径向扩张 Morawetz 乘子几何与远场渐近线性自由化散射图景](./img/fig_17_7.png)

*图 17.7 散焦 NLS 的 Morawetz 径向扩张几何与远场渐近自由化（散射）。(a) 经典中心乘子 $\nabla(|x|)=x/|x|$（灰虚线）与双粒子交互乘子 $\nabla_x(|x-y|)=(x-y)/|x-y|$（橙实线）及球面切向梯度投影 $\nabla_{S_{x-y}}u$ 对比，后者以自身物质波密度为排斥中心消除平移逃逸盲区；(b) 三维散焦三次 Gross–Pitaevskii 方程在相互作用绘景下的轮廓 $|e^{-it\Delta}u(t)|$ 随时间迅速冻结收敛于渐近自由态 $|u_+|$（内嵌小图为 $\dot{H}^1/H^1$ 相对误差单调衰减曲线）。*

---

## 17.5 前沿瞭望：能量临界集中紧性与极小爆破元素刚性纲领（Kenig–Merle）

### 17.5.1 临界悬崖上的双生恶魔：标度气泡浓缩与交互 Morawetz 的次临界鸿沟

走完能量次临界的全景画卷后，让我们登临本章的最高峰，俯瞰曾困扰非线性分析学界整整一代人的世纪险峰——三维（及一般 $n \ge 3$ 维）**能量临界五次非线性薛定谔方程**（$s_c = 1, p = 1 + \frac{4}{n-2}$，在 $n=3$ 时为 $p=5$）：

$$
i\partial_t u + \Delta u = \mu |u|^4 u, \qquad (x,t) \in \mathbb{R}^3 \times \mathbb{R}, \tag{17.52}
$$

及其相对论孪生兄弟——三维能量临界五次波动方程 $\Box u + \mu |u|^4 u = 0$。在自然能量空间 $\dot{H}^1(\mathbb{R}^3)$ 中，保持方程 (17.52) 不变的标度变换群 (17.5) 化为

$$
u_\lambda(x,t) = \lambda^{\frac{1}{2}} u(\lambda x, \lambda^2 t), \qquad \lambda > 0. \tag{17.53}
$$

对 (17.52) 作局部 Strichartz 压缩映射分析（`§17.2.4` 末段注记）可知：控制全局存在性与渐近散射的唯一尺度不变时空范数是 $L^{10}_{t,x}(\mathbb{R}\times\mathbb{R}^3)$（一般维数为 $L^{\frac{2(n+2)}{n-2}}_{t,x}$）——只要证明 $\|u\|_{L^{10}_{t,x}([0,T_{\max})\times\mathbb{R}^3)} < \infty$，解就不会在 $T_{\max}$ 爆破且当 $T_{\max}=+\infty$ 时必在 $\dot{H}^1(\mathbb{R}^3)$ 中自由散射！

然而，哪怕是在能量恒正的**散焦排斥（$\mu = +1$）**情形下，尽管哈密顿能量

$$
E(u(t)) = \int_{\mathbb{R}^3} \left( \frac{1}{2}|\nabla u(x,t)|^2 + \frac{1}{6}|u(x,t)|^6 \right) dx = E(u_0)
$$

无条件锁住了梯度范数 $\|\nabla u(t)\|_{L^2} \le \sqrt{2 E(u_0)}$，通往全局存在与散射的道路却同时被两尊恶魔堵死：

1. **紧性破裂与微观气泡浓缩恶魔**：正如 `§17.1.3` 所揭示，在能量临界线上 $E(u_\lambda) \equiv E(u)$！单凭能量有界根本无法阻止解在某个时空点 $(x_*, T_*)$ 附近沿着标度轨道 $\lambda(t) \to +\infty$ 自发挤压出一个携带有限能量 $\varepsilon_0 > 0$ 的微观尖峰（正如第 11 章 §11.4 Rellich 紧嵌入在 $2^* = 6$ 处因气泡浓缩失效！），从而在保持总能量一分不涨的前提下令局部存在步长归零引爆奇点！
2. **先验估计的标度错位鸿沟**：也许你会问，上一节威力无穷的 I-team 交互 Morawetz 估计 $\|u\|_{L^4_{t,x}}^4 \lesssim \|u_0\|_{L^2}^3 \sup_t \|\nabla u\|_{L^2}$ 能不能救场？代进标度变换 (17.53) 一算便知其痛处：$\|u_\lambda\|_{L^4_{t,x}} = \lambda^{-3/4}\|u\|_{L^4_{t,x}}$！当波包向高频精细尺度浓缩（$\lambda \to \infty$）时，$L^4_{t,x}$ 范数自动缩水趋向于 $0$，而真正要命的临界散射范数 $\|u_\lambda\|_{L^{10}_{t,x}} \equiv \|u\|_{L^{10}_{t,x}}$ 却纹丝不动！所有经典的单调乘子恒等式在纯能量空间 $\dot{H}^1(\mathbb{R}^3)$ 中都差了分毫却如隔天涯的标度幂次！

1999 年，菲尔兹奖得主 **Jean Bourgain** 率先在球对称初值情形撕开了第一道突破口，创立了震撼学界的**能量尺度归纳法（Induction on Energy）**；随后在 2008 年，**I-team 五人组（Colliander–Keel–Staffilani–Takaoka–Tao）** 在《数学年刊》（*Annals of Mathematics*）发表了长达近百页的鸿篇巨制，通过连续归纳最小反例能量阈值、借助 Littlewood–Paley 频率截断（第 10 章 §10.4）追踪局部频率中心 $N(t)$ 与空间中心 $x(t)$，并动用频率局域化交互 Morawetz 估计，彻底证出了三维一般非径向散焦五次 NLS 对任意有限能量初值的全局光滑存在与渐近散射！

---

### 17.5.2 Kenig–Merle 集中紧性—刚性三步破局大纲（2006–2008）

如果说散焦情形还可以靠能量恒正步步为营，那么对于能量可正可负、确实存在有限时间爆破解的**聚焦能量临界方程（$\mu = -1$）**

$$
i\partial_t u + \Delta u + |u|^{\frac{4}{n-2}} u = 0, \qquad E(u) = \int_{\mathbb{R}^n} \left( \frac{1}{2}|\nabla u|^2 - \frac{n-2}{2n}|u|^{\frac{2n}{n-2}} \right) dx, \tag{17.54}
$$

又该如何厘清全局散射与坍缩爆破的分界线？2006 年至 2008 年，**Carlos Kenig 与 Frank Merle** 将 Pierre-Louis Lions 的椭圆变分集中紧性原理与 Bahouri–Gérard / Keraani 的色散气泡分解锻造成一套极具几何美感与普适统治力的三步反证法架构——**“集中紧性 + 刚性定理”路线图（Concentration-Compactness / Rigidity Road Map）**，不仅一举攻克了聚焦能量临界 NLS 与 NLW，更成为过去二十年间横扫数十类临界色散方程的标准母版！

在进入路线图之前，先认识能量临界世界里的“守门神”——取代 `§17.3.3` Townes 孤子 $Q$ 的**零频驻态椭圆气泡（Aubin–Talenti Extremal Bubble）**。令时间振荡频率 $\omega = 0$，方程 (17.54) 的正径向静态解满足临界椭圆方程 $-\Delta W = W^{\frac{n+2}{n-2}}$（这正是第 24 章 §24.2 平坦空间 Yamabe 方程！），其显式解析解为：

$$
W(x) := \left( 1 + \frac{|x|^2}{n(n-2)} \right)^{-\frac{n-2}{2}} \qquad \left(\text{当 } n = 3 \text{ 时为 } W(x) = \left(1 + \frac{|x|^2}{3}\right)^{-\frac{1}{2}}\right). \tag{17.55}
$$

请仔细对比能量临界气泡 $W$ 与质量临界 Townes 孤子 $Q$ 的两处深刻差异：
1. $Q(r)$ 在无穷远指数衰减故属于 $L^2$，而三维气泡 $W(r) \sim \sqrt{3}\,r^{-1}$ 按代数幂律缓慢衰减，导致 **$\int_{\mathbb{R}^3}|W|^2\,dx = +\infty$（$W \notin L^2(\mathbb{R}^3)$，只属于纯齐次能量空间 $\dot{H}^1(\mathbb{R}^3)$！）**；
2. Townes 孤子总能量为零 $E(Q) = 0$，而对 $-\Delta W = W^{2^*-1}$ 乘以 $W$ 积分给出 $\|\nabla W\|_{L^2}^2 = \|W\|_{L^{2^*}}^{2^*}$，代入 (17.54) 立知 Aubin–Talenti 气泡携带**严格为正的量子化临界能量**：
   $$
   E(W) = \left( \frac{1}{2} - \frac{n-2}{2n} \right) \|\nabla W\|_{L^2(\mathbb{R}^n)}^2 = \frac{1}{n}\|\nabla W\|_{L^2(\mathbb{R}^n)}^2 > 0! \tag{17.56}
   $$
   并且由 Aubin（1976）与 Talenti（1976）著名的等周重排定理，$W$ 恰好达到临界 Sobolev 不等式 $\|u\|_{L^{2^*}} \le C_{\mathrm{AT}}\|\nabla u\|_{L^2}$ 的精确最佳常数！

现在，请欣赏 Kenig–Merle 三步几何反证法的雷霆逻辑（以 $n=3,4,5$ 聚焦径向情形或散焦一般情形为例）：

- **第一步：小能量散射基准与临界能量上确界 $E_c$ 的定义**  
  在能量空间 $\dot{H}^1(\mathbb{R}^n)$ 中，当 $\|\nabla u_0\|_{L^2} \ll 1$ 充分小时，由能量强制性知 $\|\nabla u_0\|_{L^2}^2 \asymp E(u_0)$，且临界局部 Strichartz 压缩映射保证小初值全局存在并满足散射界 $\|u\|_{L^{\frac{2(n+2)}{n-2}}_{t,x}(\mathbb{R}\times\mathbb{R}^n)} < \infty$。于是可以定义“保证一切亚阈值解全部全局存在并散射”的最大临界能量门槛 $E_c$（在聚焦情形下限制于梯度在势阱内侧 $\|\nabla u_0\|_{L^2} < \|\nabla W\|_{L^2}$ 的区域）：
  $$
  E_c := \sup\left\{ E > 0 : \forall u_0 \in \dot{H}^1 \text{ 满足 } \|\nabla u_0\|_{L^2} < \|\nabla W\|_{L^2} \text{ 且 } E(u_0) < E,\ \text{必有 } \|u\|_{L^{\frac{2(n+2)}{n-2}}_{t,x}(I_{\max})} < \infty \right\}.
  $$
  我们的终极目标是证明 **$E_c = E(W)$**（在散焦情形下则无势阱限制，目标是证 $E_c = +\infty$）。**反证假设目标不成立，即假设 $0 < E_c < E(W)$！**

- **第二步：色散非线性气泡分解与“极小爆破元素（Critical Element）”的紧致提取**  
  既然 $E_c < E(W)$ 是安全区与爆破区的分界点，就必然存在一列逼近分界线的坏初值序列 $\{u_{0,k}\}_{k=1}^\infty$，满足 $E(u_{0,k}) \to E_c$，$\|\nabla u_{0,k}\|_{L^2} < \|\nabla W\|_{L^2}$，但对应的演化解时空散射范数全线崩溃 $\|u_k\|_{L^{\frac{2(n+2)}{n-2}}_{t,x}} = +\infty$！  
  如果在有界域椭圆问题中，我们会取弱极限；但在全空间非紧标度群与时间色散群作用下，序列 $\{u_{0,k}\}$ 可能分裂成好几团尺度各异、位置失散、聚焦时刻错开的波包！此时动用 **Bahouri–Gérard / Keraani 线性色散轮廓分解定理（Linear Profile Decomposition）**，可将初值序列精确拆解为若干个渐近正交的多尺度气泡与色散余项之和：
  $$
  u_{0,k}(x) = \sum_{j=1}^J \lambda_{j,k}^{\frac{n-2}{2}} \big(e^{it_{j,k}\Delta}\phi^j\big)\big(\lambda_{j,k}(x - x_{j,k})\big) + w_k^J(x), \tag{17.57}
  $$
  其中不同气泡的尺度比或时空距离在 $k\to\infty$ 时彼此彻底分离，迫使动能与哈密顿能量满足渐近毕达哥拉斯正交解耦：$E(u_{0,k}) = \sum_{j=1}^J E\big(e^{it_{j,k}\Delta}\phi^j\big) + E(w_k^J) + o_k(1)$（且在势阱内侧 $\|\nabla u_{0,k}\|_{L^2} < \|\nabla W\|_{L^2}$ 内由 Aubin–Talenti 最佳常数保证每一份非零轮廓的能量严格为正！）。  
  **最精彩的一剑封喉出现了**：假如有两个或更多个非零气泡（$J \ge 2$），那么正能量相加等于 $E_c$ 就迫使**每一个单独气泡的能量都严格小于临界值 $E_c$**！根据 $E_c$ 的上确界定义，每一个严格低于 $E_c$ 的非线性气泡演化自己都是温顺散射的（$\|v^j\|_{L^{\frac{2(n+2)}{n-2}}_{t,x}} < \infty$）；而由于它们的时空支撑彼此远离互不干涉，非线性微扰稳定性引理表明把几个温顺散射波叠加在一起也照样有限散射，根本不可能拼出无穷大的 $\|u_k\|_{L^{\frac{2(n+2)}{n-2}}_{t,x}} = +\infty$！  
  **矛盾迫使多气泡分裂彻底破产——宇宙间只允许唯一一个主气泡存活（$J = 1$），且线性色散余项 $w_k^1 \to 0$ 必须在能量上彻底归零！** 对这唯一留存的单气泡取极限，我们竟凭空萃取出了一个活在刀锋 $E(u_c) = E_c < E(W)$ 上的完美幽灵解——**极小爆破元素（Critical Element）$u_c(t)$**！它不仅自身散射失败（$\|u_c\|_{L^{\frac{2(n+2)}{n-2}}_{t,x}(I_{\max})} = +\infty$），而且因为在任何时刻 $t \in I_{\max}$ 一旦它敢向远场辐射哪怕一丁点自由色散能量，剩下的核心能量就会跌破 $E_c$ 导致整体散射矛盾，所以 **$u_c(t)$ 在整个生命期内半点辐射都不敢漏出，扣除瞬时缩放尺度 $\lambda(t) > 0$ 与平移中心 $x(t)$ 后的轨道集合**
  $$
  \mathcal{K} := \left\{ \lambda(t)^{-\frac{n-2}{2}} u_c\big(\lambda(t)^{-1} x + x(t),\, t\big) : t \in I_{\max} \right\} \subset \dot{H}^1(\mathbb{R}^n) \tag{17.58}
  $$
  **在 $\dot{H}^1(\mathbb{R}^n)$ 中具有列紧性（Precompactness）！** 换言之，任何假想的最小反例都必然是一个永远自我囚禁、像孤立子一样紧致的“无辐射准孤子”！

- **第三步：刚性定理（Rigidity Theorem）——用局域化 Virial 铡刀处决极小爆破元素！**  
  既然极小反例 $u_c(t)$ 的重标度轨道 $\mathcal{K}$ 紧致（意味着一致地把几乎全部 $\dot{H}^1$ 能量锁在半径 $\sim R/\lambda(t)$ 的动态球内，无穷远尾迹一致任意小！），先前在一般 $\dot{H}^1$ 空间因无穷远发散而没法直接用的 **Glassey Virial 恒等式 (`§17.3`)** 瞬间满血复活！用光滑空间截断球权重 $\chi_R(x) = R^2 \phi(|x|/R)$ 代入引理 17.3 的局部动量公式 (17.44)：在球内部 $|x| \le R$ 它精确重现二次 Virial 二阶导数 $8\int \big(|\nabla u_c|^2 - |u_c|^{2^*}\big)dx$，而由于轨道紧致性，球壳过渡区 $R \le |x| \le 2R$ 上的截断误差可以被压得任意微小！  
  与此同时，因为 $E(u_c) = E_c < E(W)$ 且 $\|\nabla u_c(t)\|_{L^2} < \|\nabla W\|_{L^2}$，Aubin–Talenti 变分势阱强制性严格保证被积主项具有一致正下界：
  $$
  \int_{\mathbb{R}^n} \big( |\nabla u_c(t)|^2 - |u_c(t)|^{\frac{2n}{n-2}} \big) dx \ge \delta_0 \|\nabla u_c(0)\|_{L^2}^2 > 0!
  $$
  一边是截断一阶动量 $|M_{\chi_R}(t)| \lesssim R \|\nabla u_c\|_{L^2}\|u_c\|_{L^2(|x|\le 2R)} \lesssim R^2 \|\nabla u_c\|_{L^2}^2$（由 Hardy 不等式 $\int \frac{|u|^2}{|x|^2}dx \lesssim \int |\nabla u|^2 dx$，彻底摆脱了全局 $L^2$ 质量假设！），另一边其时间导数却恒大于严格正常数 $c_0 > 0$——只要对足够长的时间积分（或在有限时间自相似坍缩情形利用重标度排除 $\lambda(t)\to\infty$），恒正增长率必然冲破有界天花板！**唯一的出路只能是 $u_c \equiv 0$，与 $E(u_c) = E_c > 0$ 正面相撞！** 反证法大功告成！

我们将 Kenig–Merle 这一里程碑式的分类成果凝练为本章压轴定理（后经 Killip–Visan 2010 利用双通道尺度排斥彻底推广至 $n \ge 5$ 非径向情形，Dodson 2019 完成四维非径向情形）：

**定理 17.6（聚焦能量临界 NLS 的 Aubin–Talenti 势阱二分定理，Kenig–Merle 2006）**  
设空间维数 $n \in \{3, 4, 5\}$，初值 $u_0 \in \dot{H}^1(\mathbb{R}^n)$（当 $n=3,4$ 时设 $u_0$ 径向对称，$n \ge 5$ 对任意非径向初值均成立）的哈密顿能量严格低于静态气泡阈值：

$$
E(u_0) < E(W) = \frac{1}{n}\|\nabla W\|_{L^2(\mathbb{R}^n)}^2. \tag{17.59}
$$

则由最佳 Sobolev 不等式，初值梯度必严格避开临界球面 $\|\nabla u_0\|_{L^2} \neq \|\nabla W\|_{L^2}$，且方程 (17.54) 的全部解严格分裂为两个互不相交的不变动力学分支：
1. **亚临界梯度分支（$\|\nabla u_0\|_{L^2} < \|\nabla W\|_{L^2}$）**：解在全时间 $t \in (-\infty, +\infty)$ 上全局存在，满足全局临界时空界 $\|u\|_{L^{\frac{2(n+2)}{n-2}}_{t,x}(\mathbb{R}\times\mathbb{R}^n)} < \infty$，并在 $\dot{H}^1(\mathbb{R}^n)$ 中向正负无穷远时刻渐近散射为自由线性薛定谔波！
2. **超临界梯度分支（$\|\nabla u_0\|_{L^2} > \|\nabla W\|_{L^2}$）**：若进一步 $u_0 \in L^2(\mathbb{R}^n)$（或径向有限方差），则解在正负两个时间方向上均在**有限时间内发生坍缩爆破**（$T_{\max} < +\infty$ 且 $T_{\min} > -\infty$）！

> **【现代视野：从孤子分解猜想到几何气泡共鸣】**  
> 站在定理 17.6 的肩膀上，21 世纪非线性色散 PDE 迎来了群星璀璨的黄金时代：Benjamin Dodson（2012–2019）引入长程原子型 Morawetz 估计，彻底解决了任意维数 $n \ge 1$ 质量临界 NLS 在 $\|u_0\|_{L^2} < \|Q\|_{L^2}$ 下的非径向全局散射猜想；而对于能量超过气泡阈值 $E(u_0) \ge E(W)$ 的复杂世界，Duyckaerts–Kenig–Merle 与 Jendrej–Lawrie 等人近年成功攻克了径向能量临界波动方程著名的**孤立子分解猜想（Soliton Resolution Conjecture）**——证明无论初始波场多么狂暴混乱，在趋近爆破时刻或无穷远时间时，任何有界能量解最终都必定自我净化分解为**有限个按不同尺度同心嵌套的 Aubin–Talenti 气泡 $W$ 叠加一列自由辐射线性波**！  
> 读者将在第六卷第 22 章 §22.4（二维调和映照 Sacks–Uhlenbeck 拓扑球面气泡剥离）与第 24 章 §24.2（高维共形几何 Yamabe 问题与广义相对论正质量定理排斥气泡）中再次听到完全同构的数学交响乐：**无论是强激光成丝、液晶缺陷浓缩还是黎曼流形曲率爆破，大自然在标度临界点制造奇点的唯一模具，永远是那枚对称而刚性的变分极值气泡！**

![图 17.8：Kenig–Merle 集中紧性多尺度气泡分解与能量临界阈值分岔全景图](./img/fig_17_8.png)

*图 17.8 Kenig–Merle 集中紧性纲领与三维聚焦能量临界 NLS（$p=5$）的势阱二分相图。(a) Bahouri–Gérard 色散轮廓分解将逼近序列拆解为尺度分离气泡，利用亚阈值散射排斥多气泡分裂从而萃取出零辐射紧致极小反例 $\mathcal{K}$，再以局域化 Virial 刚性将其消灭；(b) $(\|\nabla u\|_{L^2}/\|\nabla W\|_{L^2},\ E(u)/E(W))$ 相平面上，Aubin–Talenti 最佳 Sobolev 包络线 $\tilde{Y}_{\min}=\frac{3}{2}\tilde{X}^2-\frac{1}{2}\tilde{X}^6$ 在静态气泡 $W$ 处拱起势垒，将 $E<E(W)$ 区域永久隔离为左侧全局散射区与右侧有限时间爆破区。*

---

## 本章小结：物理—几何—分析对照表

本章从一维可积孤立子世界迈入高维非线性色散场，系统构建了以**自然标度群、相空间曲率限制、局部动量单调乘子与集中紧性气泡分解**为四大支柱的现代非线性色散分析体系。下表凝练了各核心模块的物理锚点、几何图像与分析定理：

| 核心主题与方程机制 | 典型物理与工程原型 | 核心几何图像与对称生成元 | 关键分析不等式与主定理 | 下游章节共鸣脉络 |
| :--- | :--- | :--- | :--- | :--- |
| **标度临界分类**<br>$s_c = \frac{n}{2} - \frac{2}{p-1}$ | 光纤脉冲（$s_c<0$）、二维 Kerr 激光（$s_c=0$）、三维超冷原子 BEC（$s_c=\frac{1}{2}$）、五次标量场（$s_c=1$） | 自然标度群轨道 $u_\lambda(x,t) = \lambda^{\frac{2}{p-1}}u(\lambda x, \lambda^2 t)$ 在紫外极限 $\lambda\to\infty$ 下守恒量的缩放斜率 | 质量缩放 $M(u_\lambda)=\lambda^{-2s_c}M(u)$；<br>能量缩放 $E(u_\lambda)=\lambda^{2(1-s_c)}E(u)$ | 第 20 章 Navier–Stokes 超临界标度鸿沟（$s_c=\frac{1}{2}$ vs $L^2$ 能量） |
| **相空间限制与局部适定**<br>$e^{it\Delta}: L^2_x \to L^q_t L^r_x$ | 德布罗意物质波不同群速度分量的瞬时重聚与强制色散离析 | 傅里叶相空间弯曲旋转抛物面 $\{\tau = -|\xi|^2\}$ 的非零高斯曲率与 Knapp 测不准波包管 $\frac{2}{q}+\frac{n}{r}=\frac{n}{2}$ | $TT^*$ 对偶 + HLS 分数次积分导出 **Strichartz 估计**（定理 17.1）；Picard 压缩映射导出 $H^1$ 局部适定性（定理 17.2） | 第 26 章微局部分析相空间特征流形传播几何 |
| **聚焦吸引与有限时间坍缩**<br>$\mu = -1,\ p \ge 1 + \frac{4}{n}$ | 兆瓦级激光自聚焦成丝击穿晶体；$^7\mathrm{Li}/^{85}\mathrm{Rb}$ 吸引凝聚体 Bosenova 内爆 | 空间膨胀生成元 $-i(x\cdot\nabla + \frac{n}{2})$ 驱动量子转动惯量 $V(t) = \int |x|^2|u|^2$ 沿开口向下抛物线坠落 | **Glassey Virial 恒等式** $V'' \le 16 E(u_0)$ 证负能量必有限时间爆破（定理 17.3）；**Weinstein–Townes 基态质量阈值** $\|Q\|_{L^2}$（定理 17.4） | 第 30 章保质量辛分裂谱格式与奇点动态重标度计算 |
| **散焦排斥与远场散射**<br>$\mu = +1,\ n \ge 3$ | $^{87}\mathrm{Rb}$ 排斥凝聚体解除磁阱后的自由膨胀飞行成像 | 单位径向扩张场 $\nabla(|x|) = \frac{x}{|x|}$ 的同心球面正曲率与 $-\Delta^2(|x|) = 8\pi\delta_0 \ge 0$；双粒子相对坐标交互中心 | **Lin–Strauss / I-team 交互 Morawetz 估计** $\|u\|_{L^4_{t,x}} < \infty$ 证三维渐近自由化散射 $u(t) \approx e^{it\Delta}u_\pm$（定理 17.5） | 第 28 章动理学自由输运相位混合色散衰减 |
| **能量临界集中紧性**<br>$p = 1 + \frac{4}{n-2}\ (s_c=1)$ | 三维五次色散场与四维闵可夫斯基临界相对论标量场 $\Box u \pm |u|^4 u = 0$ | 无穷维能量势阱鞍点处的静态 **Aubin–Talenti 极值气泡** $W(x)$ 与扣除标度平移后的紧致准孤子轨道 $\mathcal{K}$ | Bahouri–Gérard 多尺度气泡分解 + 局域化 Virial 刚性证 **Kenig–Merle 势阱二分定理**（定理 17.6） | 第 22 章调和映照能量气泡剥离、第 24 章共形临界 Yamabe 问题 |

---

## 精选分层习题

### 【第一梯度：物理建模与解析求解】

**习题 17.1（三维超冷原子 BEC 的无量纲化、标度指数与特征坍缩判据）**  
含有 $N$ 个质量为 $m$ 的玻色原子的凝聚体宏观波函数 $\psi(x,t)$（归一化为 $\int_{\mathbb{R}^3}|\psi(x,t)|^2\,dx = N$）满足自由空间三维 Gross–Pitaevskii 方程

$$
i\hbar\partial_t \psi + \frac{\hbar^2}{2m}\Delta \psi = \frac{4\pi\hbar^2 a_s}{m}|\psi|^2 \psi, \qquad (x,t) \in \mathbb{R}^3 \times \mathbb{R},
$$

其中 $a_s \in \mathbb{R}\setminus\{0\}$ 为可通过 Feshbach 磁共振调节的 $s$-波散射长度。
1. 选取特征空间长度尺度 $\ell_0 > 0$，引入无量纲坐标 $\tilde{x} = x/\ell_0$、无量纲时间 $\tilde{t} = t/t_0$ 与无量纲波函数 $u(\tilde{x}, \tilde{t}) = \alpha \psi(x,t)$，确定 $(t_0, \alpha)$ 使得方程化为标准形式 (17.1)（$n=3, p=3, \mu = \operatorname{sgn}(a_s)$），并用 $(N, |a_s|, \ell_0)$ 表出无量纲初值质量 $M(u_0) = \int_{\mathbb{R}^3}|u_0(\tilde{x})|^2\,d\tilde{x}$。
2. 计算该三维三次方程的标度临界指数 $s_c$，解释为何在吸引情形（$a_s < 0$）下，即使保持固定总原子数 $N$ 不变，仅将初始高斯原子云 $\psi_0(x) = N^{1/2}(\pi\sigma^2)^{-3/4}e^{-|x|^2/(2\sigma^2)}$ 的初始空间宽度 $\sigma$ 压缩到某个临界半径 $\sigma_{\mathrm{cr}}(N, |a_s|)$ 以下，凝聚体就必然发生有限时间 Bosenova 坍缩爆炸，并求出使 $E(u_0) < 0$ 的精确临界宽度 $\sigma_{\mathrm{cr}}$。

> **【思路提示】**  
> （1）对比时间导数与拉普拉斯系数令 $\frac{\hbar}{t_0} = \frac{\hbar^2}{2m\ell_0^2} \implies t_0 = \frac{2m\ell_0^2}{\hbar}$；再对比非线性系数令 $\frac{4\pi\hbar^2 |a_s|}{m\alpha^2} = \frac{\hbar^2}{2m\ell_0^2} \implies \alpha = \sqrt{8\pi |a_s|\ell_0}$，此时无量纲质量为 $M(u_0) = \alpha^2 \ell_0^{-3} N = \frac{8\pi |a_s| N}{\ell_0}$（注意它反比于长度尺度 $\ell_0$，直接印证 $s_c = \frac{3}{2} - 1 = \frac{1}{2} > 0$ 时 $M(u_\lambda) = \lambda^{-1}M(u)$ 的标度律！）。（2）将高斯初值代入聚焦能量泛函 $E(\psi_0)$，利用三维高斯积分 $\int_{\mathbb{R}^3} e^{-|x|^2/\sigma^2}\,dx = (\pi\sigma^2)^{3/2}$ 与 $\int_{\mathbb{R}^3} e^{-2|x|^2/\sigma^2}\,dx = (\pi\sigma^2/2)^{3/2}$ 显式算出动能 $\propto \sigma^{-2}$ 与吸引势能 $\propto -N|a_s|\sigma^{-3}$：因为 $\sigma \to 0$ 时三次反比负势能跑赢二次反比动能，令 $E(\psi_0) < 0$ 立得 $\sigma < \sigma_{\mathrm{cr}} = \sqrt{\frac{2}{\pi}}\,N|a_s|$，随后直接调用定理 17.3 获证有限时间坍缩。

---

**习题 17.2（质量临界 NLS 的伪共形变换群与显式阈值爆破解推导）**  
考虑一般 $n \ge 1$ 维质量临界非线性薛定谔方程 $i\partial_s v + \Delta_y v = \mu |v|^{\frac{4}{n}} v$，$(y,s) \in \mathbb{R}^n \times \mathbb{R}$。定义**伪共形变换（Pseudo-Conformal Transformation）**算子 $\mathcal{C}$：对任意固定实数 $T \in \mathbb{R}$，令

$$
u(x,t) = (\mathcal{C}v)(x,t) := \frac{1}{(T - t)^{n/2}} \exp\left( -i\frac{|x|^2}{4(T - t)} \right) v\left( \frac{x}{T - t},\, \frac{1}{T - t} \right), \qquad t < T.
$$

1. 通过逐项求偏导直接验证恒等式：
   $$
   \big(i\partial_t u + \Delta_x u - \mu |u|^{\frac{4}{n}}u\big)(x,t) = \frac{1}{(T - t)^{\frac{n}{2} + 2}} \exp\left( -i\frac{|x|^2}{4(T - t)} \right) \big(i\partial_s v + \Delta_y v - \mu |v|^{\frac{4}{n}}v\big)\left(\frac{x}{T-t}, \frac{1}{T-t}\right).
   $$
   指出为何非线性幂指数**唯有精确等于 $p = 1 + \frac{4}{n}$** 时右端指数才能完美提公因式闭合。
2. 当 $\mu = -1$ 且 $n = 2$ 时，将变换 $\mathcal{C}$ 作用在驻波解 $v(y,s) = e^{is}Q(y)$ 上导出定理 17.4 中的显式爆破解 $S_T(x,t)$（式 (17.38)），并精确计算其哈密顿能量 $E(S_T)$ 与空间方差曲线 $V(S_T(t)) = \int_{\mathbb{R}^2}|x|^2 |S_T(x,t)|^2\,dx$，解释它为何恰好实现“零残余光环、全部质量在 $t=T$ 坍缩进原点使 $V(T)=0$”的极端情形。

> **【思路提示】**  
> （1）记 $\tau(t) = (T-t)^{-1}$（满足 $\tau' = \tau^2$），$y = \tau x$，相位 $\Theta(x,t) = -\frac{1}{4}\tau |x|^2$。关键抵消发生在：一方面 $i\partial_t(e^{i\Theta}) = -\partial_t\Theta\,e^{i\Theta} = +\frac{1}{4}\tau^2|x|^2 e^{i\Theta}$，恰好与 $\Delta_x(e^{i\Theta})$ 中的 $-|\nabla_x\Theta|^2 e^{i\Theta} = -\frac{1}{4}\tau^2|x|^2 e^{i\Theta}$ 相消；另一方面振幅因子求时间导数产生 $+i\frac{n}{2}\tau^{\frac{n}{2}+1}v$ 与 $i\Delta_x\Theta = -i\frac{n}{2}\tau$ 相消，链式法则空间移位 $i\tau^2 x\cdot\nabla_y v$ 与交叉梯度 $2i\nabla_x\Theta\cdot(\tau\nabla_y v) = -i\tau^2 x\cdot\nabla_y v$ 相消！仅剩 $\tau^{\frac{n}{2}+2}e^{i\Theta}(i\partial_s v + \Delta_y v)$，而 $|u|^{p-1}u$ 给出的幂次是 $\tau^{\frac{n}{2}p}$，令 $\frac{n}{2}p = \frac{n}{2} + 2 \iff p = 1 + \frac{4}{n}$！（2）作换元 $y = \frac{x}{T-t}$ 直接算出 $V(S_T(t)) = (T-t)^2 \int_{\mathbb{R}^2}|y|^2 Q(y)^2\,dy$，求两次导数对比 $V'' = 16 E$（利用 $E(Q)=0$）验证 $E(S_T) = \frac{1}{8}\|yQ\|_{L^2}^2 > 0$ 且 $V'(0) = -2T\|yQ\|_{L^2}^2 < 0$，判别式恰好为零 $V'(0)^2 - 32 E(S_T)V(0) = 0$，即抛物线恰好在 $t=T$ 与横轴相切归零！

---

### 【第二梯度：几何结构与先验估计证明】

**习题 17.3（特征光锥的零曲率母线与波动方程 Strichartz 可容许指数的 Knapp 几何推导）**  
在线性波动方程 $\Box u = \partial_t^2 u - \Delta u = 0$（$(x,t) \in \mathbb{R}^n \times \mathbb{R}$，$n \ge 2$）中，正向单频波演化由半波算子 $u(x,t) = (e^{it\sqrt{-\Delta}}f)(x)$ 给出，其时空傅里叶支集落在上半光锥面 $\Sigma_{\mathrm{cone}} = \{(\xi,\tau) \in \mathbb{R}^n\times\mathbb{R} : \tau = |\xi|\}$ 上。考虑如下波动型混合范数估计：

$$
\big\| e^{it\sqrt{-\Delta}} f \big\|_{L^q_t(\mathbb{R}; L^r_x(\mathbb{R}^n))} \lesssim \|f\|_{\dot{H}^\gamma(\mathbb{R}^n)}, \qquad (2 \le q, r \le \infty).
$$

1. **全空间标度检验**：对初值作双曲标度伸缩 $f_\lambda(x) = f(\lambda x)$（对应解 $u_\lambda(x,t) = u(\lambda x, \lambda t)$），令 $\lambda \to 0$ 与 $\lambda \to \infty$，导出指标 $(q, r, \gamma)$ 必须满足的第一条齐次标度关系：$\frac{1}{q} + \frac{n}{r} = \frac{n}{2} - \gamma$。
2. **光锥薄片 Knapp 波包检验**：由于光锥沿径向母线 $\mathbf{e}_1 = (1,0,\dots,0)$ 方向曲率为零，在频率空间围绕点 $\xi_0 = (1, 0, \dots, 0)$ 切取一块**径向长 $\Delta\xi_1 \sim 1$、横向 $(n-1)$ 个正交角向宽 $\Delta\xi_\perp \sim \delta \ll 1$** 的细长光锥瓦片 $\mathcal{P}_\delta$！计算该瓦片偏离切超平面 $\tau - \xi_1 = 0$ 的最大厚度 $\Delta(\tau - \xi_1)$，利用测不准原理找出物理时空中沿特征光线 $x_1 = t$ 传播的扁平波包管在 $|t| \lesssim T_\delta$ 内的三维尺寸，代入估计式令 $\delta \downarrow 0$，严格导出著名的**波动可容许曲率条件**：
   $$
   \frac{1}{q} + \frac{n - 1}{2 r} \le \frac{n - 1}{4}!
   $$
   对比薛定谔可容许条件 $\frac{2}{q} + \frac{n}{r} = \frac{n}{2}$，阐述少掉一个主曲率如何改变时空增益公式。

> **【思路提示】**  
> （1）直接按换元计算 $\|u_\lambda\|_{L^q_t L^r_x} = \lambda^{-\frac{1}{q}-\frac{n}{r}}\|u\|_{L^q_t L^r_x}$ 与 $\|f_\lambda\|_{\dot{H}^\gamma} = \lambda^{\gamma - \frac{n}{2}}\|f\|_{\dot{H}^\gamma}$，幂次相等立得第一式。（2）在 $\xi_1 \in [1,2], |\xi_\perp| \le \delta$ 上对光锥高度展开：$\tau - \xi_1 = \sqrt{\xi_1^2 + |\xi_\perp|^2} - \xi_1 = \frac{|\xi_\perp|^2}{\sqrt{\xi_1^2+|\xi_\perp|^2}+\xi_1} \asymp \delta^2$！将积分相位改写为 $(x_1 - t)\xi_1 + x_\perp\cdot\xi_\perp - t(\tau - \xi_1)$：为使三项相位均不超过 $O(1)$ 不发生振荡相消，物理时空波包管允许 $|x_1 - t| \lesssim 1$（纵向厚度 $O(1)$）、$|x_\perp| \lesssim \delta^{-1}$（横向 $(n-1)$ 维宽度 $\delta^{-1}$）且 $|t| \lesssim \delta^{-2}$（传播寿命 $\delta^{-2}$）！在瓦片 $\mathcal{P}_\delta$（体积 $1 \cdot \delta^{n-1} = \delta^{n-1}$，中心频率 $|\xi|\sim 1$）上取光滑 $\hat{f}$，则 $\|f\|_{\dot{H}^\gamma} \asymp \delta^{\frac{n-1}{2}}$，而在波包管上 $|u(x,t)| \asymp \delta^{n-1}$，积分体积为 $(1 \cdot \delta^{-(n-1)})^{1/r} \cdot (\delta^{-2})^{1/q}$。代入不等式得 $\delta^{(n-1) - \frac{n-1}{r} - \frac{2}{q}} \lesssim \delta^{\frac{n-1}{2}}$，令 $\delta \downarrow 0$ 迫使指数非负，除以 $2$ 即得 $\frac{1}{q} + \frac{n-1}{2r} \le \frac{n-1}{4}$！

---

**习题 17.4（一般维数驻波 Pohozaev 恒等式与稳定/不稳定孤立波判据）**  
考察 $n \ge 1$ 维聚焦幂次 NLS 方程 $i\partial_t u + \Delta u + |u|^{p-1}u = 0$（$1 < p < \frac{n+2}{n-2}$）的正径向驻波 $u(x,t) = e^{i\omega t}\phi_\omega(x)$（$\omega > 0$），其中 $\phi_\omega \in H^1(\mathbb{R}^n)$ 满足椭圆方程

$$
-\Delta \phi_\omega + \omega \phi_\omega = \phi_\omega^p, \qquad x \in \mathbb{R}^n.
$$

1. 分别用乘子 $\phi_\omega$ 与空间膨胀乘子 $x\cdot\nabla \phi_\omega$ 测试该椭圆方程并分部积分，证明动能、质量与势能满足精确代数比例关系：
   $$
   \|\nabla \phi_\omega\|_{L^2}^2 : \omega \|\phi_\omega\|_{L^2}^2 : \|\phi_\omega\|_{L^{p+1}}^{p+1} = n(p-1) : \big(4 - (n-2)(p-1)\big) : 2(p+1),
   $$
   并由此解释为何一旦进入能量临界或超临界范围 $p \ge \frac{n+2}{n-2}$（$n \ge 3$），对任何 $\omega > 0$ 都**绝不存在非零的 $H^1(\mathbb{R}^n)$ 驻波解**（Pohozaev 不存在性定理）！
2. 利用标度关系 $\phi_\omega(x) = \omega^{\frac{1}{p-1}}\phi_1(\sqrt{\omega}\,x)$，计算驻波质量 $M(\phi_\omega) = \|\phi_\omega\|_{L^2}^2$ 关于频率 $\omega > 0$ 的导数 $\frac{d}{d\omega}M(\phi_\omega)$ 及驻波哈密顿能量 $E(\phi_\omega)$ 的正负号，验证著名物理判据（Vakhitov–Kolokolov 轨道稳定性准则）：$\frac{d}{d\omega}M(\phi_\omega) > 0 \iff E(\phi_\omega) < 0 \iff p < 1 + \frac{4}{n}$（质量次临界孤子轨道稳定，质量超临界孤子强不稳定！）。

> **【思路提示】**  
> （1）第一式直接给出 $\|\nabla\phi_\omega\|_{L^2}^2 + \omega\|\phi_\omega\|_{L^2}^2 = \|\phi_\omega\|_{L^{p+1}}^{p+1}$；第二式利用 $\int \nabla\phi_\omega\cdot\nabla(x\cdot\nabla\phi_\omega)dx = \frac{2-n}{2}\|\nabla\phi_\omega\|_{L^2}^2$（注意号差：$-\int \Delta\phi_\omega(x\cdot\nabla\phi_\omega) = \frac{2-n}{2}\|\nabla\phi_\omega\|_{L^2}^2$）导出 $\frac{n-2}{2}\|\nabla\phi_\omega\|_{L^2}^2 + \frac{n}{2}\omega\|\phi_\omega\|_{L^2}^2 = \frac{n}{p+1}\|\phi_\omega\|_{L^{p+1}}^{p+1}$。两元一次方程组消元即得三者连比！当 $(n-2)(p-1) \ge 4$ 时中间比例项 $\le 0$，迫使 $\omega\|\phi_\omega\|_{L^2}^2 \le 0 \implies \phi_\omega \equiv 0$！（2）代换算出 $M(\phi_\omega) = \omega^{\frac{2}{p-1} - \frac{n}{2}} M(\phi_1) = \omega^{-s_c} M(\phi_1)$，求导立见指数 $-s_c > 0 \iff p < 1 + \frac{4}{n}$；同时由连比算出 $E(\phi_\omega) = \frac{n(p-1) - 4}{2 n(p-1)}\|\nabla\phi_\omega\|_{L^2}^2$，在 $p < 1 + \frac{4}{n}$ 时严格为负，在 $p = 1 + \frac{4}{n}$ 时恰为零，在 $p > 1 + \frac{4}{n}$ 时严格为正（鞍点山脊）！

---

**习题 17.5（三维双粒子交互 Morawetz 估计的核心对易代数）**  
设 $u \in C(\mathbb{R}; \mathcal{S}(\mathbb{R}^3))$ 为三维散焦 NLS 方程 $i\partial_t u + \Delta u = |u|^{p-1}u$（$p > 1$）的光滑解。记局部质量密度 $\rho(y,t) = |u(y,t)|^2$，局部动量密度 $\mathbf{p}(y,t) = 2\operatorname{Im}\big(\bar{u}(y,t)\nabla u(y,t)\big)$（满足 $\partial_t\rho + \nabla\cdot\mathbf{p} = 0$）。考察 `§17.4.3` 定义的双粒子交互动量泛函（式 (17.48)）：

$$
M_{\mathrm{int}}(t) = \iint_{\mathbb{R}^3 \times \mathbb{R}^3} \rho(y,t)\,\frac{x - y}{|x - y|} \cdot \mathbf{p}(x,t)\,dx\,dy.
$$

1. 证明对一切 $t \in \mathbb{R}$，$|M_{\mathrm{int}}(t)| \le \|u_0\|_{L^2(\mathbb{R}^3)}^3 \|\nabla u(t)\|_{L^2(\mathbb{R}^3)}$。
2. 对 $M_{\mathrm{int}}(t)$ 求时间导数：当时间导数落在 $x$ 变量的 $\mathbf{p}(x,t)$ 上时直接调用引理 17.3（以 $y$ 为平移原点）；当时间导数落在 $y$ 变量的 $\rho(y,t)$ 上时利用 $\partial_t\rho(y) = -\nabla_y\cdot\mathbf{p}(y)$ 分部积分。证明来自两变量的角向梯度项与动量交叉项满足 Cauchy–Schwarz 非负性：
   $$
   \iint_{\mathbb{R}^3\times\mathbb{R}^3} \left[ 4\rho(y)\frac{|\nabla_{\!S_{x-y}} u(x)|^2}{|x-y|} - \mathbf{p}(y)\cdot D^2(|x-y|)\,\mathbf{p}(x) \right] dx\,dy \ge 0,
   $$
   并由此完整导出定理 17.5 的平移不变 $L^4_{t,x}$ 交互 Morawetz 不等式 (17.47)！

> **【思路提示】**  
> （1）利用 $\big|\frac{x-y}{|x-y|}\big| = 1$，$\int \rho(y)dy = \|u_0\|_{L^2}^2$，以及 $\int |\mathbf{p}(x)|dx \le 2\|u\|_{L^2}\|\nabla u\|_{L^2}$ 即得上界。（2）利用对称化技巧交换哑指标 $x \leftrightarrow y$，将第一项重写为 $\iint \frac{2}{|x-y|}\big(\rho(y)|P^\perp \nabla u(x)|^2 + \rho(x)|P^\perp \nabla u(y)|^2\big) dx\,dy$，其中 $P^\perp = I_3 - \frac{(x-y)\otimes(x-y)}{|x-y|^2}$ 是正交于连线 $x-y$ 的二维投影算子（注意 $D^2(|x-y|) = \frac{1}{|x-y|}P^\perp$！）。因为 $|P^\perp \mathbf{p}(x)| = |2\operatorname{Im}(\bar{u}(x)P^\perp\nabla u(x))| \le 2\sqrt{\rho(x)}\,|P^\perp\nabla u(x)|$，由均值不等式 $2ab \le a^2 + b^2$ 立知被积式恒大于等于 $\frac{1}{2|x-y|}\big|\sqrt{\rho(y)/\rho(x)}P^\perp\mathbf{p}(x) - \sqrt{\rho(x)/\rho(y)}P^\perp\mathbf{p}(y)\big|^2 \ge 0$！剩余的 $-\Delta_x^2(|x-y|) = 8\pi\delta(x-y)$ 项直接收缩为 $8\pi\int_{\mathbb{R}^3} \rho(x,t)^2\,dx = 8\pi\|u(t)\|_{L^4_x}^4$，在时间轴上积分即告完成！

---

### 【第三梯度：数值算法思想与计算探索】

**习题 17.6（Petviashvili 算子的谱线性化分析与高维孤子收敛率实验）**  
对于椭圆基态问题 $\mathcal{L}_0 Q := (1 - \Delta)Q = Q^p$（$x \in \mathbb{R}^n$，$1 < p < \frac{n+2}{n-2}$），考察带一般参数 $\gamma \in \mathbb{R}$ 的 Petviashvili 迭代算子

$$
\mathcal{G}_\gamma(u) := \left( \frac{\langle \mathcal{L}_0 u, u \rangle_{L^2}}{\langle |u|^{p-1}u, u \rangle_{L^2}} \right)^\gamma \mathcal{L}_0^{-1}\big(|u|^{p-1}u\big).
$$

1. 在正径向基态真解 $Q$ 处计算 $\mathcal{G}_\gamma$ 沿任意实扰动方向 $h \in H^1_{\mathrm{rad}}(\mathbb{R}^n)$ 的 Fréchet 导数 $D\mathcal{G}_\gamma(Q)[h]$。已知自伴算子 $\mathcal{L}_+ := 1 - \Delta - p Q^{p-1}$ 在径向子空间 $L^2_{\mathrm{rad}}(\mathbb{R}^n)$ 上有且仅有一个负特征值（即 $\mathcal{L}_0^{-1}(p Q^{p-1}\cdot)$ 有且仅有一个严格大于 $1$ 的特征值 $\lambda_1 = p$，对应本征向量恰为 $Q$ 自身！其余特征值全部满足 $0 < \lambda_2 \le \lambda_3 \le \cdots < 1$）。证明：特征向量 $Q$ 关于内积 $\langle \mathcal{L}_0 \cdot, \cdot\rangle$ 正交分解下，$D\mathcal{G}_\gamma(Q)$ 在 $\operatorname{span}\{Q\}$ 上的特征值恰为 $p - (p-1)\gamma$，而在正交补空间 $Q^\perp$ 上恒等于 $\mathcal{L}_0^{-1}(p Q^{p-1}\cdot)$！由此定出使迭代局部收敛的充要参数区间 $\gamma \in \big(1, \frac{p+1}{p-1}\big)$ 及超收敛最优点 $\gamma_{\mathrm{opt}} = \frac{p}{p-1}$。
2. 编写简短脚本，在二维网格上针对 $p=3$ 分别测试 $\gamma = 0.9$（发散）、$\gamma = 1.2$（振荡慢收敛）、$\gamma = 1.5$（单调极速收敛）与 $\gamma = 2.1$（周期倍化振荡发散）的残差对数曲线，验证上述谱半径预测。

> **【思路提示】**  
> 利用 $\langle \mathcal{L}_0 Q, Q\rangle = \langle Q^p, Q\rangle$，对分式泛函 $M(Q+\varepsilon h)$ 关于 $\varepsilon$ 在 $0$ 处求导：分子导数为 $2\langle \mathcal{L}_0 Q, h\rangle$，分母导数为 $(p+1)\langle Q^p, h\rangle = (p+1)\langle \mathcal{L}_0 Q, h\rangle$，故 $\frac{d}{d\varepsilon}\big|_{\varepsilon=0} M(Q+\varepsilon h)^\gamma = \gamma(2 - p - 1)\frac{\langle \mathcal{L}_0 Q, h\rangle}{\langle \mathcal{L}_0 Q, Q\rangle} = -(p-1)\gamma \frac{\langle \mathcal{L}_0 Q, h\rangle}{\langle \mathcal{L}_0 Q, Q\rangle}$！结合 $\mathcal{L}_0^{-1}(p Q^{p-1}h)$，立得 $D\mathcal{G}_\gamma(Q)[h] = p\mathcal{L}_0^{-1}(Q^{p-1}h) - (p-1)\gamma \frac{\langle \mathcal{L}_0 Q, h\rangle}{\langle \mathcal{L}_0 Q, Q\rangle} Q$。代入 $h = Q$ 得特征值 $p - (p-1)\gamma$，令 $|p - (p-1)\gamma| < 1$ 解得 $1 < \gamma < \frac{p+1}{p-1}$，而对满足 $\langle \mathcal{L}_0 Q, h\rangle = 0$ 的正交模第二项恒为零，特征值全在 $(0, \lambda_2) \subset (0,1)$ 内！

---

**习题 17.7（超越固定网格极限：二维自聚焦坍缩的动态重标度方程推导与探索）**  
在 `§17.3.4` 的固定欧拉网格伪谱模拟中，当超阈值激光解 $u(x,t)$ 的峰值增长超过网格 Nyquist 频率上限 $k_{\max} = \pi/\Delta x$ 时，会出现高频混叠失真。为追踪坍缩核心长达十个数量级的放大过程，引入动态缩放尺度 $L(t) > 0$、重标度空间变量 $\xi := \frac{x}{L(t)} \in \mathbb{R}^2$ 与重标度慢时间 $\tau := \int_0^t \frac{ds}{L(s)^2}$，令

$$
u(x,t) = \frac{1}{L(t)} v\big(\xi, \tau\big).
$$

1. 将上述变换代入二维立方聚焦 NLS 方程 $i\partial_t u + \Delta_x u + |u|^2 u = 0$，证明重标度场 $v(\xi,\tau)$ 满足带径向对流伸缩项的演化方程：
   $$
   i\partial_\tau v + \Delta_\xi v + |v|^2 v + i a(\tau)\big(v + \xi\cdot\nabla_\xi v\big) = 0,
   $$
   其中无量纲坍缩速率参数定义为 $a(\tau) := -\frac{1}{L}\frac{dL}{d\tau} = -L(t)\frac{dL}{dt}$，并验证反自伴算子 $v + \xi\cdot\nabla_\xi v = \frac{1}{2}\big(\nabla_\xi\cdot(\xi v) + \xi\cdot\nabla_\xi v\big)$ 严格保持重标度质量 $\|v(\cdot,\tau)\|_{L^2(\mathbb{R}^2)} \equiv \|u_0\|_{L^2(\mathbb{R}^2)}$ 守恒。
2. 说明如果在数值计算中通过锁定梯度范数恒为常数 $\|\nabla_\xi v(\cdot, \tau)\|_{L^2(\mathbb{R}^2)} \equiv \|\nabla Q\|_{L^2(\mathbb{R}^2)}$ 来实时代数反解 $a(\tau)$，为何纯幂律自相似坍缩 $L(t) \sim \sqrt{2 a_0 (T-t)}$ 对应常数 $a(\tau) \equiv a_0 > 0$，而真实的 Merle–Raphaël 对数–对数律 (17.39) 则表现为 $a(\tau) \sim \frac{\pi}{\ln \tau} \downarrow 0$（$\tau \to +\infty$）的极慢绝热衰减！

> **【思路提示】**  
> （1）利用链式法则 $\partial_t\tau = L^{-2}$ 与 $\partial_t\xi = -\frac{L_t}{L}\xi$，计算 $\partial_t u = -L^{-2}L_t v + L^{-1}\big(L^{-2}\partial_\tau v - \frac{L_t}{L}\xi\cdot\nabla_\xi v\big) = L^{-3}\big[\partial_\tau v + a(\tau)(v + \xi\cdot\nabla_\xi v)\big]$（其中 $a(\tau) = -L L_t = -L_\tau / L$！注意在二维下 $v + \xi\cdot\nabla_\xi v = \frac{1}{2}\nabla_\xi\cdot(\xi v) + \frac{1}{2}\xi\cdot\nabla_\xi v$ 恰好是 $L^2(\mathbb{R}^2)$ 反自伴空间伸缩生成元 $(1 + \xi\cdot\nabla_\xi)v$，确保 $\frac{d}{d\tau}\|v(\cdot,\tau)\|_{L^2(\mathbb{R}^2)}^2 \equiv 0$ 质量依然严格守恒！）。乘以 $i L^3$ 加上 $L^3 \Delta_x u = \Delta_\xi v$ 与 $L^3 |u|^2 u = |v|^2 v$ 即得精确动态重标度方程：$i\partial_\tau v + \Delta_\xi v + |v|^2 v + i a(\tau)(v + \xi\cdot\nabla_\xi v) = 0$！（2）对锁定约束 $\frac{d}{d\tau}\int |\nabla_\xi v|^2 d\xi = 0$ 代入方程即可导出 $a(\tau)$ 的显式泛函积分公式；若 $a(\tau) \sim c/\ln\tau$，积分 $-\ln L = \int^\tau \frac{c}{\ln s}ds \sim \frac{c\tau}{\ln\tau}$ 并代回 $T - t = \int_\tau^\infty L(s)^2 ds$ 即可还原出 $\sqrt{\frac{\ln|\ln(T-t)|}{T-t}}$ 的渐近起源！
