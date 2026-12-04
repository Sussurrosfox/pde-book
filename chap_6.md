# 第 6 章：热方程与扩散过程——布朗运动、熵增不可逆性与热核平滑几何

在第 5 章中，我们领略了拉普拉斯方程与泊松方程所统治的**椭圆世界**：那里没有时间的流逝，静电场与稳态温度场在闭合边界的约束下瞬间达成全局平衡，展现出刚性的调和对称性。而在即将到来的第 7 章，我们将踏入波动方程所主宰的**双曲世界**：琴弦振动与电磁波严格恪守洛伦兹因果光锥，能量以有限速率传播，时间轴向过去与向未来完全对称可逆。

本章聚焦于偏微分方程宇宙中承前启后的第三大线性原型——**抛物型热传导与扩散方程（Heat and Diffusion Equation）**：

$$\partial_t u - \kappa \Delta u = 0$$

表面上看，它仅仅是在拉普拉斯算子前添上了一阶时间导数 $\partial_t u$，然而这看似微小的一笔，却彻底改写了物理场的时空几何与统计宿命，揭开了自然界三大令人震撼的数学物理图景：

1. **微观随机性与宏观确定性的天然脐带**：热方程绝非仅仅属于连续介质热力学。当我们追踪一粒悬浮在液体中受亿万水分子随机撞击而永不停歇抖动的花粉（布朗运动），在唯一自洽的**抛物时空缩放极限 $\Delta x \sim \sqrt{\Delta t}$** 下，无数条处处不可微的锯齿状随机轨迹在统计系综意义下精确涌现出平滑确定的高斯热核！
2. **瞬时实解析磨光与热力学时间箭头**：哪怕初始温度分布如锯齿般粗糙、处处间断，只要正向时间走过哪怕 $t = 10^{-100}$ 秒，热核卷积瞬间将整个空间场熨平为无穷阶光滑乃至实解析函数。硬币的另一面则是残酷的**单向不可逆性**：一旦试图逆转时间箭矢（逆向热方程 $\partial_t v = -\kappa \Delta v$），频率空间中的高斯阻尼器瞬间翻转为超指数放大器，哪怕 $10^{-16}$ 的微小高频扰动也会在眨眼间引发雪崩式爆炸。打碎的鸡蛋无法自动复原、滴入清水的墨水永不自行聚拢，其偏微分方程本质正在于此。
3. **无限传播速度与超指数尾迹的微妙博弈**：抛物型方程的特征超平面退化为等时面 $\{t = \text{const}\}$，局部点热源的影响在理论上瞬间传遍全宇宙，但其强度受高斯因子 $e^{-|x|^2/(4\kappa t)}$ 压制而极度微弱。正是这一高斯尾迹，精准划定了有界因果性的边界：一旦在无穷远处以超越 $e^{a|x|^2}$ 的功率向内泵入热浪，即便初值恒为零、内部无热源，有限空间中也会凭空涌现出非零的“幽灵热流”（Tychonoff 反例）。

---

## 6.1 从醉汉漫步到连续扩散：随机游走、Einstein 关系与抛物标度导出热核

### 6.1.1 物理现场与几何发问：花粉的永恒颤栗与宏观通量律的交汇

1827 年夏天，英国植物学家罗伯特·布朗（Robert Brown）在显微镜下观察悬浮于水滴中的紫罗兰花粉微粒时，目睹了一幕令他困惑终生的景象：这些直径仅数微米的微粒仿佛拥有某种不知疲倦的生命力，在原地做着毫无规则、永不停止的折线抖动。即便换成死寂百年的岩石粉末甚至古埃及斯芬克斯石像的碎屑，这种狂乱的微观舞蹈依然丝毫不减。

整整七十八年后，1905 年——阿尔伯特·爱因斯坦（Albert Einstein）的“奇迹年”——这位年仅 26 岁的专利局职员发表了题为《论热的分子运动论所要求的静止液体中悬浮小粒子的运动》的划时代论文。在那个连不少顶尖物理学家（如马赫与奥斯特瓦尔德）仍将“原子与分子”视作纯粹数学虚构的时代，爱因斯坦敏锐地意识到：无需追踪单次水分子碰撞那无法求解的天文数字级牛顿力学方程，只需对微粒在微小时间步内的随机位移做概率条件平均，布朗粒子的宏观概率密度 $p(x,t)$ 必然服从与傅里叶（Joseph Fourier, 1822）金属热传导一模一样的偏微分方程！更惊人的是，粒子的均方位移并不像匀速运动那样与时间 $t$ 成正比，而是精确正比于时间的平方根：$\sqrt{\langle |X_t - X_0|^2 \rangle} \propto \sqrt{t}$。三年后，让·佩兰（Jean Perrin）通过精密测量乳胶微粒的随机轨迹验证了这一标度律，历史性地算出了阿伏伽德罗常数，为原子真实存在性钉下了最后一块铁证。

我们不禁要从几何与分析的根基处发问：
- 在第 1 章 §1.1（控制体通量平衡与连续介质假设）中，宏观热方程源自能量守恒律 $\partial_t e + \nabla \cdot \mathbf{q} = 0$ 与经验本构律——Fourier 热传导定律 $\mathbf{q} = -k_{\text{th}} \nabla u$（或溶质扩散的 Fick 定律 $\mathbf{J} = -\kappa \nabla \rho$）的结合；而在微观离散格点上，一个每次只知道等概率向相邻格点盲目迈步的“醉汉”，没有任何宏观梯度的感知能力，为何其群体密度会自动生长出拉普拉斯算子 $\Delta u$？
- 当我们将晶格步长 $h \to 0$、时间步长 $\tau \to 0$ 取连续极限时，为什么双曲波的线性缩放 $h \propto \tau$ 会让粒子寸步难行，唯有**抛物标度律 $h^2 \propto \tau$** 才能提炼出非平凡的物理世界？

### 6.1.2 格点随机游走主方程与抛物缩放极限 $\Delta x \sim \sqrt{\Delta t}$

让我们在 $n$ 维欧氏空间中铺设一张均匀正交晶格 $h\mathbb{Z}^n = \{ (k_1 h, \dots, k_n h) : k_i \in \mathbb{Z} \}$，其中空间步长为 $h > 0$，标准正交基记为 $\{e_1, \dots, e_n\}$。每隔离散时间步 $\tau > 0$，位于格点 $x \in h\mathbb{Z}^n$ 处的粒子独立、等概率地向 $2n$ 个最近邻格点 $x \pm h e_i\ (i=1,\dots,n)$ 中的某一个跳跃一步（每条通道的转移概率均为 $\frac{1}{2n}$）。

记 $p(x, t)$ 为时刻 $t \in \tau \mathbb{N}_0$ 粒子恰好落在格点 $x$ 处的概率（或除以晶格体积元 $h^n$ 后的概率密度）。由全概率公式——时刻 $t + \tau$ 出现在 $x$ 处的粒子，必定是在时刻 $t$ 位于 $2n$ 个相邻格点之一并恰好朝 $x$ 迈出一步——我们立即写出**离散随机游走主方程（Master Equation）**：

$$p(x, t + \tau) = \frac{1}{2n} \sum_{i=1}^n \big[ p(x + h e_i, t) + p(x - h e_i, t) \big] \tag{6.1}$$

假定随着网格不断加密（$h \downarrow 0,\ \tau \downarrow 0$），离散密度函数逼近某个光滑宏观场 $u(x, t)$。将式（6.1）两侧在 $(x, t)$ 处作光滑泰勒展开：
- 左端对时间展开至二阶：
  $$u(x, t + \tau) = u(x, t) + \tau \partial_t u(x, t) + O(\tau^2)$$
- 右端对第 $i$ 个空间坐标偶对称项展开至四阶（注意奇数阶导数 $\pm h \partial_{x_i} u$ 与 $\pm \frac{h^3}{6}\partial_{x_i}^3 u$ 因左右对称跳跃而**精确相消**！）：
  $$u(x + h e_i, t) + u(x - h e_i, t) = 2 u(x, t) + h^2 \partial_{x_i}^2 u(x, t) + O(h^4)$$

对 $i = 1, \dots, n$ 求和并除以 $2n$，主项 $\frac{1}{2n} \sum_{i=1}^n 2 u(x,t) = u(x,t)$ 与左端首项完美抵消！移项并同除以时间步长 $\tau$，得到离散演化残差关系：

$$\partial_t u(x, t) + O(\tau) = \left( \frac{h^2}{2n\tau} \right) \sum_{i=1}^n \partial_{x_i}^2 u(x, t) + O\left(\frac{h^4}{\tau}\right)$$

审视右端主项前的比例系数 $\frac{h^2}{2n\tau}$，我们迎面撞上了尺度的三岔路口：

1. **双曲定速缩放（$h / \tau = c \in (0, \infty)$ 保持固定）**：如果我们按照经典弹道粒子的思维，让微观步速保持为有限常数 $c$，则 $\frac{h^2}{2n\tau} = \frac{c}{2n} h \to 0$！取极限后宏观方程退化为死气沉沉的 $\partial_t u = 0$，粒子群被永远冻结在初始位置！为什么会这样？因为粒子每一步向正负方向跳跃的概率严格相等，无偏独立随机步的代数和产生剧烈的**正负抵消**（大数定律令平均漂移速度为零，中心极限定理令 $N = t/\tau$ 步后的净位移标准差仅为 $\sqrt{N} h = \sqrt{t/\tau} \cdot c\tau = c\sqrt{t \tau} \to 0$）。在无偏随机碰撞下，有限的微观瞬时速率根本无法在宏观时间里积累出可见位移！
2. **超扩散发散缩放（$h^2 / \tau \to \infty$）**：步长相对于时间步过大，粒子群的方差在任意微小时间内发散至无穷大，连续极限崩溃。
3. **临界抛物扩散缩放（Einstein 标度律）**：唯有当空间步长的平方与时间步长保持严格同阶，即令

$$\lim_{\substack{h \downarrow 0, \tau \downarrow 0}} \frac{h^2}{2n\tau} = \kappa \in (0, \infty)$$

固定为正常数时，$O(\tau) \to 0$ 且高阶余项 $O(h^4 / \tau) = O(\kappa h^2) \to 0$ 同步归零，离散主方程（6.1）水落石出地收敛于宏观**热方程（扩散方程）**：

$$\partial_t u - \kappa \Delta u = 0, \qquad (x, t) \in \mathbb{R}^n \times (0, \infty) \tag{6.2}$$

其中正常数 $\kappa > 0$（量纲为 $[\kappa] = L^2 T^{-1}$，国际单位 $\mathrm{m^2/s}$）在传热学中称为**热扩散率**（Thermal Diffusivity，$\kappa = \frac{k_{\text{th}}}{\rho c_p}$，即热导率除以体积热容），在统计物理与化学动力学中称为**扩散系数**（Diffusion Coefficient）。在爱因斯坦 1905 年的推导中，对于绝对温度 $T$、动力粘度 $\mu$ 的流体中半径为 $a$ 的球形悬浮微粒，热运动能量 $k_B T$ 与 Stokes 粘滞摩擦阻力 $6\pi \mu a$ 的涨落-耗散平衡直接给出了著名的 **Einstein–Smoluchowski 关系**：

$$\kappa = \frac{k_B T}{6\pi \mu a}$$

> **【几何透视：处处不可微的布朗轨道与抛物时空视野】**
> 抛物标度关系 $\frac{h^2}{2n\tau} = \kappa$ 隐藏着一个惊心动魄的微观几何推论：在取连续极限 $\tau \downarrow 0$ 的过程中，单步表观速率为
> $$v_{\text{micro}} = \frac{h}{\tau} = \sqrt{\frac{2n\kappa}{\tau}} \longrightarrow +\infty \quad (\tau \downarrow 0)$$
> 这正是诺伯特·维纳（Norbert Wiener, 1923）严格构造连续布朗运动轨道 $t \mapsto W_t(\omega)$ 时发现的几何奇观：**几乎每一条布朗运动样本路径都是全时间连续、却处处不可微的分形锯齿曲线**，其局部时间 Hölder 连续指数最高只能达到 $\gamma = \frac{1}{2} - \varepsilon$（即 $|\Delta X_t| \asymp \sqrt{\kappa \Delta t}$）！这也预示着，当我们对随机过程 $f(W_t)$ 作链式求导时，二阶泰勒项 $\frac{1}{2} D^2 f \cdot (\Delta W_t)^{\otimes 2} \sim O(\Delta t)$ 绝不消失，而是精准转化为二阶拉普拉斯算子 $\frac{1}{2}\Delta f\,dt$——这正是第 29 章 §29.1（Itô 公式与 Feynman–Kac 路径积分）的几何基石。而在宏观时空图 $(x,t)$ 上，双曲波的能量沿斜率恒定的直线光锥 $|x| = c t$ 传播，而热扩散的主体质量则笼罩在开口向上的**抛物视野包络 $|x| \lesssim \sqrt{\kappa t}$** 之内：在极短瞬间 $t \ll 1$，抛物线切线近乎水平（$\frac{d}{dt}\sqrt{\kappa t} = \frac{\sqrt{\kappa}}{2\sqrt{t}} \to +\infty$），展现出迅猛的短程抹平能力；而在漫长时间 $t \gg 1$，抛物线增长显著放缓，扩散比声波推进慢得多！

![图 6.1：微观格点随机游走与抛物时空标度视野](./img/fig_6_1.png)

*图 6.1：微观离散随机游走的抛物标度极限与宏观时空视野几何。(a) 唯有保持 Einstein 扩散标度 $\frac{h^2}{2n\tau} = \kappa$，离散对称随机游走才收敛于连续而处处不可微的布朗运动轨道，其边缘分布逼近高斯热核 $\Gamma(x, 1)$；(b) 热扩散抛物视野 $|x| \sim \sqrt{2\kappa t}$ 在短时横向极速铺开（切于特征超平面 $t=0$），长时则被线性双曲光锥 $|x| = ct$ 超越。*

### 6.1.3 双向铸造高斯热核：标度李群自相似轨道 vs 傅里叶相空间解耦

为了求解任意初始温度分布的演化，根据线性叠加原理，核心任务是找出时刻 $t = 0$ 在坐标原点集中释放一单位热量（即初始分布为 Dirac 脉冲 $u(x,0) = \delta_0(x)$，其严格广义函数语言将在第 10 章 §10.2 系统展开）所激发的时空响应——**热方程基本解（高斯热核）** $\Gamma(x, t)$。

下面我们分别从**实空间标度对称性几何**与**频率空间傅里叶对偶分析**两条截然不同的路径出发，见证高斯钟形曲面如何作为唯一宿命水落石出。

#### 路径一：抛物标度变换群与散度型自相似约化（实空间几何路）

回顾第 1 章 §1.5（量纲分析、标度变换群与自相似性），在没有任何外部特征长度或特征时间的全空间 $\mathbb{R}^n \times (0, \infty)$ 中，基本解 $\Gamma(x,t)$ 必须同时服从以下两项基本物理与对称约束：
1. **总热量（总概率）守恒律**：对热方程 $\partial_t \Gamma = \kappa \Delta \Gamma$ 在全空间积分，假定无穷远处热通量 $|\nabla \Gamma| \to 0$ 速降，散度定理保证总积分随时间恒定不变，并由单位点源归一化为 $1$：
   $$\int_{\mathbb{R}^n} \Gamma(x, t)\,dx = 1, \qquad \forall t > 0$$
2. **抛物标度对称群不变性**：考察单参数时空缩放变换 $(x, t) \mapsto (\lambda x, \lambda^2 t)\ (\lambda > 0)$。若 $u(x,t)$ 满足热方程（6.2），则对任意幂指数 $\alpha \in \mathbb{R}$，重标度场 $u_\lambda(x,t) := \lambda^\alpha u(\lambda x, \lambda^2 t)$ 满足
   $$\partial_t u_\lambda(x,t) - \kappa \Delta_x u_\lambda(x,t) = \lambda^{\alpha + 2} \big(\partial_\tau u - \kappa \Delta_y u\big)\big|_{y = \lambda x,\, \tau = \lambda^2 t} = 0$$
   故它依然是热方程的解！进一步要求该标度变换同时保持单位总热量积分不变（作积分换元 $y = \lambda x$，$dy = \lambda^n dx$）：
   $$1 = \int_{\mathbb{R}^n} \Gamma_\lambda(x, t)\,dx = \lambda^{\alpha - n} \int_{\mathbb{R}^n} \Gamma(y, \lambda^2 t)\,dy = \lambda^{\alpha - n}$$
   要使上式对一切 $\lambda > 0$ 恒成立，标度指数被唯一锁死为 **$\alpha = n$**！

既然点源问题没有内禀尺度，唯一的基本解必为该单参数群的不动点（自相似解）：$\Gamma(\lambda x, \lambda^2 t) = \lambda^{-n} \Gamma(x, t)$。特别地，选取动态缩放因子 $\lambda = (\kappa t)^{-1/2}$ 消去显式时间维度，定义无量纲**抛物相似坐标** $\eta := \frac{x}{\sqrt{\kappa t}} \in \mathbb{R}^n$，则基本解必然具有自相似轮廓：

$$\Gamma(x, t) = (\kappa t)^{-n/2} g\left(\frac{x}{\sqrt{\kappa t}}\right)$$

让我们把这一拟设代入热方程（6.2）求无量纲轮廓函数 $g(\eta)$！计算时间与空间偏导数：
$$\partial_t \Gamma = (\kappa t)^{-n/2 - 1} \kappa \left[ -\frac{n}{2} g(\eta) - \frac{1}{2} \eta \cdot \nabla_\eta g(\eta) \right], \qquad \kappa \Delta_x \Gamma = \kappa (\kappa t)^{-n/2 - 1} \Delta_\eta g(\eta)$$
消去公因子 $\kappa (\kappa t)^{-n/2 - 1}$，$(n+1)$ 维时空偏微分方程一步坍缩为 $\eta \in \mathbb{R}^n$ 上的椭圆常系数轮廓方程。更妙的是，利用恒等式 $\nabla_\eta \cdot (\eta g) = n g + \eta \cdot \nabla_\eta g$，该方程天然呈现完美的**散度守恒形式**：

$$\Delta_\eta g + \frac{1}{2}\eta \cdot \nabla_\eta g + \frac{n}{2} g = \nabla_\eta \cdot \left( \nabla_\eta g + \frac{1}{2}\eta g \right) = 0 \tag{6.3}$$

再结合拉普拉斯算子的欧氏正交旋转不变性（第 5 章 §5.2），点源响应必为径向对称函数 $g(\eta) = \tilde{g}(r)$（其中 $r = |\eta|$）。对散度方程（6.3）在半径为 $r$ 的球 $B(0,r)$ 上应用高斯散度定理，得到球面总通量 $\omega_n r^{n-1}\big(\tilde{g}'(r) + \frac{1}{2}r \tilde{g}(r)\big) = \text{const}$；令 $r \downarrow 0^+$ 立即知该常数为 $0$！于是二阶方程直接降为一阶可分离变量常微分方程：

$$\nabla_\eta g(\eta) + \frac{1}{2}\eta g(\eta) = \mathbf{0} \quad \Longrightarrow \quad \nabla_\eta \big(\ln g(\eta)\big) = -\frac{1}{2}\eta \quad \Longrightarrow \quad g(\eta) = C_n e^{-|\eta|^2 / 4}$$

最后，将 $g(\eta)$ 代回总热量归一化条件 $\int_{\mathbb{R}^n} g(\eta)\,d\eta = 1$，利用著名的一维高斯积分 $\int_{-\infty}^{+\infty} e^{-s^2 / 4}\,ds = 2\sqrt{\pi}$，拆分为 $n$ 个一维累次积分：

$$1 = C_n \int_{\mathbb{R}^n} e^{-|\eta|^2 / 4}\,d\eta = C_n \prod_{j=1}^n \left(\int_{-\infty}^{+\infty} e^{-\eta_j^2 / 4}\,d\eta_j\right) = C_n (4\pi)^{n/2} \quad \Longrightarrow \quad C_n = (4\pi)^{-n/2}$$

代回 $\eta = x/\sqrt{\kappa t}$，高斯热核真身跃然纸上！

#### 路径二：傅里叶变换相空间对角化（频率分析路）

现在换上频率显微镜。遵循全书全局傅里叶变换约定，对空间变量 $x \in \mathbb{R}^n$ 施行傅里叶变换 $\hat{u}(\xi, t) = \int_{\mathbb{R}^n} e^{-i x\cdot\xi} u(x,t)\,dx$。由于求导算子 $\partial_{x_j}$ 在频率空间转化为代数乘法 $i\xi_j$，拉普拉斯算子 $\Delta$ 直接对角化为负二次型乘子 $-|\xi|^2$！耦合全空间的偏微分方程（6.2）瞬间解耦为关于每个波矢 $\xi \in \mathbb{R}^n$ 的独立常微分方程：

$$\partial_t \hat{\Gamma}(\xi, t) = -\kappa |\xi|^2 \hat{\Gamma}(\xi, t), \qquad \hat{\Gamma}(\xi, 0) = \mathcal{F}(\delta_0)(\xi) = \int_{\mathbb{R}^n} e^{-ix\cdot\xi}\delta_0(x)\,dx = 1$$

积分立得频率空间热核（高斯低通滤波器）：

$$\hat{\Gamma}(\xi, t) = e^{-\kappa |\xi|^2 t}, \qquad t > 0$$

施行傅里叶逆变换并在指数上作复数配方（利用复分析 Cauchy 积分定理，一维整函数 $e^{-\kappa t z^2}$ 在复平面水平带域内沿实轴平移虚部 $-\frac{i x_j}{2\kappa t}$ 积分值不变）：

$$\begin{aligned}
\Gamma(x, t) &= \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} e^{i x\cdot\xi - \kappa |\xi|^2 t}\,d\xi = \prod_{j=1}^n \left( \frac{1}{2\pi} \int_{-\infty}^{+\infty} \exp\left[ -\kappa t \left(\xi_j - \frac{i x_j}{2\kappa t}\right)^2 - \frac{x_j^2}{4\kappa t} \right] d\xi_j \right) \\
&= \prod_{j=1}^n \left( \frac{e^{-x_j^2 / (4\kappa t)}}{2\pi} \sqrt{\frac{\pi}{\kappa t}} \right) = \frac{1}{(4\pi \kappa t)^{n/2}} \exp\left(-\frac{|x|^2}{4\kappa t}\right)
\end{aligned}$$

两条道路在终点严丝合缝地汇合！我们将此核心数学对象正式确立为定义。

**定义 6.1（高斯热核 / 热方程基本解）** 称定义在 $\mathbb{R}^n \times (0, \infty)$ 上的函数

$$\Gamma(x, t) := \frac{1}{(4\pi \kappa t)^{n/2}} \exp\left(-\frac{|x|^2}{4\kappa t}\right) \tag{6.4}$$

为 $n$ 维热算子 $\partial_t - \kappa \Delta$ 的**基本解**或**高斯热核（Gauss–Weierstrass Heat Kernel）**（当 $t \le 0$ 时约定延拓为 $\Gamma(x,t) = 0$，仅在原点 $(0,0)$ 处具有奇点）。它天然享有以下四大基石结构性质：
1. **严格正定与高斯概率诠释**：对一切 $x \in \mathbb{R}^n$ 和 $t > 0$，恒有 $\Gamma(x,t) > 0$；在概率论中，$\Gamma(\cdot, t)$ 恰好是协方差矩阵为 $2\kappa t I_n$ 的 $n$ 维中心正态分布 $\mathcal{N}(\mathbf{0}, 2\kappa t I_n)$ 的概率密度函数，其均方位移 $\int_{\mathbb{R}^n} |x|^2 \Gamma(x,t)\,dx = 2n\kappa t$。
2. **质量守恒归一性**：对一切 $t > 0$，$\int_{\mathbb{R}^n} \Gamma(x,t)\,dx = 1$。
3. **卷积半群律（Chapman–Kolmogorov 恒等式）**：对任意 $t > 0, s > 0$，空间卷积满足
   $$\big(\Gamma(\cdot, t) * \Gamma(\cdot, s)\big)(x) = \int_{\mathbb{R}^n} \Gamma(x - y, t)\Gamma(y, s)\,dy = \Gamma(x, t + s)$$
   （在频率空间仅需一行验证：$\widehat{\Gamma(\cdot, t) * \Gamma(\cdot, s)}(\xi) = e^{-\kappa|\xi|^2 t} \cdot e^{-\kappa|\xi|^2 s} = e^{-\kappa|\xi|^2(t+s)} = \hat{\Gamma}(\xi, t+s)$！在随机过程中，这代表马尔可夫粒子先游走时间 $s$ 到达中间点 $y$、再继续独立游走时间 $t$ 抵达 $x$ 的全概率路径积分。）
4. **外围速降集中性**：对任意固定的正距离 $\delta > 0$，球外尾迹积分随 $t \downarrow 0^+$ 以超指数速率坍缩为零：
   $$\lim_{t \downarrow 0^+} \int_{|x| \ge \delta} \Gamma(x, t)\,dx = \lim_{t \downarrow 0^+} \frac{1}{(4\pi)^{n/2}} \int_{|\eta| \ge \delta / \sqrt{\kappa t}} e^{-|\eta|^2 / 4}\,d\eta = 0$$

### 6.1.4 计算实现原理 I：十万布朗粒子蒙特卡洛追踪与热核密度场对撞

为了亲眼见证微观随机性与宏观偏微分方程的完美统一，我们在计算实验（对应 `sec06_01_brownian_heat_kernel.py`）中考察二维平面 $\mathbb{R}^2$ 上的**非对称双点源扩散问题**：设初始时刻在 $x^{(1)} = (-1.0, -0.4)$ 处投放权重 $w_1 = 0.65$ 的粒子群，在 $x^{(2)} = (1.2, 0.6)$ 处投放权重 $w_2 = 0.35$ 的粒子群（总质量 $w_1 + w_2 = 1$）。

由线性叠加原理，宏观热方程在时刻 $t > 0$ 的精确解析解为双高斯热核的凸组合：
$$u_{\text{exact}}(x, t) = w_1 \Gamma(x - x^{(1)}, t) + w_2 \Gamma(x - x^{(2)}, t)$$
而在微观侧，我们完全不解任何偏微分方程网格，而是释放 $M = 10^5$ 个互不通信的独立布朗粒子，按权重分配初始坐标 $X_0^{(m)}$，并使用精确匹配高斯增量分布的 **Euler–Maruyama 随机步进格式**推进 $K = T / \Delta t$ 步：
$$X_{k+1}^{(m)} = X_k^{(m)} + \sqrt{2\kappa \Delta t}\,\mathbf{Z}_k^{(m)}, \qquad \mathbf{Z}_k^{(m)} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(\mathbf{0}, I_2)$$
注意，由于独立高斯随机变量之和依然严格服从高斯分布，对于自由布朗运动而言，上述离散格式在每个时刻 $t_k = k\Delta t$ 甚至**不存在任何时间离散截断误差**，唯独受限于有限粒子数 $M$ 带来的 $O(M^{-1/2})$ 蒙特卡洛统计涨落！核心计算逻辑如下：

```python
import numpy as np

def simulate_brownian_vs_heat_kernel(
    M: int = 100_000, kappa: float = 0.25, T: float = 0.8, dt: float = 0.005, seed: int = 42
):
    """二维非对称双点源布朗粒子云模拟与精确热核解析解对比核心算法"""
    rng = np.random.default_rng(seed)
    n_steps = int(round(T / dt))
    # 1. 按权重 (0.65, 0.35) 初始化 10^5 个微观粒子在两个非对称源点
    m1 = int(0.65 * M)
    pos = np.empty((M, 2), dtype=np.float64)
    pos[:m1] = np.array([-1.0, -0.4])
    pos[m1:] = np.array([1.2, 0.6])

    # 2. 抛物标度随机游走步进：dX = sqrt(2 * kappa * dt) * Z
    sigma_step = np.sqrt(2.0 * kappa * dt)
    for _ in range(n_steps):
        pos += sigma_step * rng.standard_normal((M, 2))

    # 3. 统计二维网格经验概率密度直方图 (面积归一化)
    edges = np.linspace(-4.0, 4.0, 81)
    hist_density, x_edges, y_edges = np.histogram2d(
        pos[:, 0], pos[:, 1], bins=[edges, edges], density=True
    )
    xc = 0.5 * (x_edges[:-1] + x_edges[1:])
    yc = 0.5 * (y_edges[:-1] + y_edges[1:])
    XX, YY = np.meshgrid(xc, yc, indexing="ij")

    # 4. 计算精确高斯热核叠加解析解 u(x, T)
    def heat_kernel_2d(dx, dy, t):
        return np.exp(-(dx**2 + dy**2) / (4.0 * kappa * t)) / (4.0 * np.pi * kappa * t)

    u_exact = 0.65 * heat_kernel_2d(XX + 1.0, YY + 0.4, T) + \
              0.35 * heat_kernel_2d(XX - 1.2, YY - 0.6, T)
    l1_err = np.sum(np.abs(hist_density - u_exact)) * (edges[1] - edges[0])**2
    return pos, XX, YY, hist_density, u_exact, l1_err
```

随着粒子数 $M$ 的增加，杂乱无章的粒子散点云统计出的经验直方图等高线，与光滑偏微分方程双峰融合等高线严丝合缝地重叠在一起（典型网格 $L^1$ 统计误差低于 $1.5 \times 10^{-2}$），直观印证了大数定律与中心极限定理如何在混沌的随机碰撞之上雕刻出精密的偏微分方程几何！

![图 6.2：高斯热核的自相似坍缩与二维双源布朗粒子云核密度验证](./img/fig_6_2.png)

*图 6.2：高斯热核的标度自相似坍缩与二维布朗粒子系综数值验证。(a1)–(a2) 不同时刻的一维热核经抛物李群重标度后精确坍缩至唯一自相似高斯轮廓 $g(\eta) = (4\pi)^{-1/2} e^{-\eta^2/4}$；(b) 从非对称双点源释放 $10^5$ 个互不通信的布朗粒子（青/红折线为 4 条微观样本路径），在 $T = 0.8$ 时刻的统计核密度等高线（白虚线）与宏观热方程双峰融合解析解（金实线）高度吻合。*

---

## 6.2 瞬时磨光奇迹与时间箭头：为什么打碎的鸡蛋和扩散的墨水无法倒流？

### 6.2.1 物理现场与几何发问：锯齿的瞬间消融与历史追凶的绝境

想象一块刚刚从激光切割机下取出的复合材料板，其初始温度分布 $u_0(x)$ 极端粗糙：不仅在拼接缝处存在断崖式的阶跃跳变，局部还密布着分形毛刺般的剧烈起伏（例如处处连续却处处不可导的 Weierstrass 函数，甚至仅仅是一个局部可积的粗糙函数 $u_0 \in L^1(\mathbb{R}^n)$）。在双曲波动方程的世界里，这些阶跃跳变与折角奇点会原封不动地沿着特征线永远奔跑下去；然而在热传导的世界里，只要接通时间的开关，哪怕只流逝了比普朗克时间还要短暂的 $t = 10^{-100}$ 秒，整块材料上每一个点的温度函数瞬间褪去一切棱角，变成无穷阶可微（$C^\infty$）甚至可以局部展开为收敛泰勒级数的**空间实解析函数**！在计算机视觉与尺度空间理论（Scale-Space Theory）中，工程师们正是利用热方程的这一神技，把待处理的含噪图像作为初值 $u_0(x_1, x_2)$ 演化微小时间 $t = \sigma^2 / 2$，实现著名的**各向同性高斯模糊（Gaussian Blur）**。

然而，大自然赋予热流如此强悍的“抹平神力”，必定在时间的反方向索取同样惨烈的代价。假设一位刑侦法医试图根据案发数小时后平滑的尸体温度分布精确反推每一处皮肤最初的受热图样，或者一位图像工程师试图把高斯模糊后的照片沿着热方程**倒着积分回 $t = 0$**（盲去模糊逆问题），他们会惊恐地发现：无论网格切得多细、测量仪器精度有多高，数值解在倒退寥寥数步之内就会炸裂成正负无穷交替的棋盘格乱码！

为什么正向热流能创造无中生有的光滑性，而逆向热流却连一丝微尘般的误差都无法容忍？让我们用严格的卷积分析与频率相空间几何揭开时间箭头的底牌。

### 6.2.2 全空间 Cauchy 问题与瞬时实解析磨光定理

考察全空间热方程初值问题（Cauchy 问题）：

$$\begin{cases} \partial_t u - \kappa \Delta u = 0, & (x, t) \in \mathbb{R}^n \times (0, \infty), \\ u(x, 0) = u_0(x), & x \in \mathbb{R}^n. \end{cases}$$

将初始温度场 $u_0(y)$ 看作分布在空间各点 $y \in \mathbb{R}^n$、强度为 $u_0(y)\,dy$ 的无穷多个微观 Dirac 点热源的连续拼接，利用平移不变性与线性叠加原理，我们立即写出**高斯热核卷积表示公式（Poisson–Weierstrass 积分）**：

$$u(x, t) = \big(\Gamma(\cdot, t) * u_0\big)(x) = \frac{1}{(4\pi \kappa t)^{n/2}} \int_{\mathbb{R}^n} \exp\left(-\frac{|x - y|^2}{4\kappa t}\right) u_0(y)\,dy \tag{6.5}$$

**定理 6.1（热核瞬时 $C^\infty$ 实解析磨光定理与超压缩导数衰减估计）** 设初始数据 $u_0 \in L^p(\mathbb{R}^n)$（其中 $1 \le p \le \infty$），由卷积公式（6.5）定义的函数 $u(x,t)$ 具有如下性质：
1. **瞬时无穷阶光滑与精确导数衰减**：对一切 $t > 0$，$u \in C^\infty\big(\mathbb{R}^n \times (0, \infty)\big)$ 严格满足经典热方程 $\partial_t u - \kappa \Delta u = 0$；且对任意时间导数阶数 $k \in \mathbb{N}_0$、空间多重指标 $\alpha = (\alpha_1, \dots, \alpha_n) \in \mathbb{N}_0^n$ 及满足 $1 \le p \le q \le \infty$ 的可积指标对，成立精确的 $L^p\text{–}L^q$ 磨光衰减估计（特取 $q = \infty$ 即为**超压缩性 Ultracontractivity**）：
   $$\|\partial_t^k \partial^\alpha u(\cdot, t)\|_{L^q(\mathbb{R}^n)} \le C_{n,p,q,k,\alpha}\, (\kappa t)^{-\frac{n}{2}\left(\frac{1}{p} - \frac{1}{q}\right) - k - \frac{|\alpha|}{2}} \|u_0\|_{L^p(\mathbb{R}^n)} \tag{6.6}$$
2. **瞬时空间实解析性**：对每一个固定的正时刻 $t > 0$，空间映射 $x \mapsto u(x, t)$ 在整个 $\mathbb{R}^n$ 上是**实解析的（Real Analytic）**，甚至可唯一全纯延拓为整个复空间 $\mathbb{C}^n$ 上的整函数（Entire Function）。
3. **初值逼近连续性**：
   - 若 $u_0 \in C_b(\mathbb{R}^n)$（有界连续），则对每一点 $x_0 \in \mathbb{R}^n$，$\lim_{(x,t) \to (x_0, 0^+)} u(x,t) = u_0(x_0)$（若 $u_0$ 在 $\mathbb{R}^n$ 上有界一致连续，则按 $L^\infty$ 范数一致收敛）；
   - 若 $1 \le p < \infty$ 且 $u_0 \in L^p(\mathbb{R}^n)$，则按 $L^p$ 范数强收敛：$\lim_{t \downarrow 0^+} \|u(\cdot, t) - u_0\|_{L^p(\mathbb{R}^n)} = 0$。

**【证明几何策略 / 量纲标度直觉】**
为什么根本不可微的粗糙初值 $u_0 \in L^p$ 卷积之后能随意求导？几何秘诀在于**导数责任的完美转嫁**：在卷积积分 $\int \Gamma(x-y, t) u_0(y)\,dy$ 中，空间与时间变量 $(x,t)$ 完全落在热核 $\Gamma(x-y, t)$ 身上，粗糙的 $u_0(y)$ 站在积分号里纹丝不动！当 $t > 0$ 脱离零点后，高斯核 $e^{-|x-y|^2/(4\kappa t)}$ 乘以任意高次多项式在无穷远处依然超指数速降，允许我们毫无阻碍地将微分算子 $\partial_t^k \partial_x^\alpha$ 交换进积分号内直接作用于热核。至于估计式（6.6）中看似复杂的幂指数，纯粹是由**量纲与抛物标度**一锤定音：特征扩散长度是 $\ell(t) = \sqrt{\kappa t}$，每求一阶空间导数 $\partial_{x_j}$ 除以一次 $\ell(t)$（贡献 $(\kappa t)^{-1/2}$），每求一阶时间导数 $\partial_t = \kappa \Delta$ 除以两次 $\ell(t)$（贡献 $(\kappa t)^{-1}$），而从 $L^p$ 范数提升到更高的 $L^q$ 范数则由 Young 卷积不等式在尺度体积 $\ell(t)^n = (\kappa t)^{n/2}$ 上贡献 $(\kappa t)^{-\frac{n}{2}(\frac{1}{p} - \frac{1}{q})}$！最后，空间实解析性源于高斯函数 $e^{-z^2}$ 在复平面实轴邻域带内的全纯受控性。

**证明**：
**第一步（光滑性、满足方程与标度导数估计）**：固定任意紧时间区间 $[t_1, t_2] \subset (0, \infty)$。对任意多重指标 $\alpha$ 和整数 $k$，由归纳法易见热核的高阶偏导数具有显式结构：
$$\partial_t^k \partial_x^\alpha \Gamma(z, t) = (\kappa t)^{-\frac{n}{2} - k - \frac{|\alpha|}{2}} P_{k, \alpha}\!\left(\frac{z}{\sqrt{\kappa t}}\right) \exp\left(-\frac{|z|^2}{4\kappa t}\right)$$
其中 $P_{k,\alpha}(\eta)$ 是次数为 $2k + |\alpha|$ 的多元多项式（与一维 Hermite 多项式直接相关）。由于对任意正数 $r > 0$，函数 $|\eta|^m e^{-|\eta|^2 / 4}$ 在 $\mathbb{R}^n$ 上有界且属于一切 $L^r(\mathbb{R}^n)$，令 $\frac{1}{r} = 1 + \frac{1}{q} - \frac{1}{p} \in [0, 1]$（因 $1 \le p \le q \le \infty$），计算热核导数的 $L^r$ 范数（换元 $z = \sqrt{\kappa t}\,\eta,\ dz = (\kappa t)^{n/2} d\eta$）：
$$\|\partial_t^k \partial^\alpha \Gamma(\cdot, t)\|_{L^r(\mathbb{R}^n)} = (\kappa t)^{-\frac{n}{2} - k - \frac{|\alpha|}{2}} (\kappa t)^{\frac{n}{2r}} \left\| P_{k,\alpha}(\eta) e^{-|\eta|^2/4} \right\|_{L^r_\eta} = C_{n,p,q,k,\alpha}\, (\kappa t)^{-\frac{n}{2}\left(\frac{1}{p} - \frac{1}{q}\right) - k - \frac{|\alpha|}{2}}$$
由于在 $[t_1, t_2]$ 上上述被积控制核关于 $t$ 一致属于 $L^{p'}(\mathbb{R}^n)$（其中 $\frac{1}{p} + \frac{1}{p'} = 1$），由 Hölder 不等式与控制收敛定理，积分号下求导完全合法：
$$\partial_t^k \partial^\alpha u(x,t) = \int_{\mathbb{R}^n} \partial_t^k \partial_x^\alpha \Gamma(x - y, t) u_0(y)\,dy = \big((\partial_t^k \partial^\alpha \Gamma(\cdot, t)) * u_0\big)(x)$$
直接应用 Young 卷积不等式 $\|K * u_0\|_{L^q} \le \|K\|_{L^r} \|u_0\|_{L^p}$ 立即证得式（6.6）；再因对 $t > 0$ 有 $(\partial_t - \kappa \Delta)\Gamma(x-y, t) \equiv 0$，立得 $(\partial_t - \kappa \Delta)u = 0$。

**第二步（空间全纯延拓与实解析性）**：固定 $t > 0$，将实空间坐标 $x \in \mathbb{R}^n$ 替换为复向量 $z = x + i w \in \mathbb{C}^n\ (x, w \in \mathbb{R}^n)$，考察复积分
$$U(z, t) := \frac{1}{(4\pi \kappa t)^{n/2}} \int_{\mathbb{R}^n} \exp\left(-\frac{\sum_{j=1}^n (z_j - y_j)^2}{4\kappa t}\right) u_0(y)\,dy$$
展开复平方实部：$\operatorname{Re}\sum_{j=1}^n (x_j - y_j + i w_j)^2 = |x - y|^2 - |w|^2$！于是在任意有界复球 $|x| \le R,\ |w| \le R$ 内，被积函数的模被精确控制为
$$\left| \exp\left(-\frac{\sum_{j=1}^n (z_j - y_j)^2}{4\kappa t}\right) \right| = \exp\left(+\frac{|w|^2}{4\kappa t}\right) \exp\left(-\frac{|x - y|^2}{4\kappa t}\right) \le e^{\frac{R^2}{4\kappa t}} \exp\left(-\frac{(|y| - R)_+^2}{4\kappa t}\right)$$
右端关于 $y \in \mathbb{R}^n$ 依然是超指数速降函数（属于 $L^1 \cap L^\infty$），与 $u_0 \in L^p$ 的乘积一致可积！由多元复分析 Morera 定理或积分号下全纯求导 $\frac{\partial U}{\partial \bar{z}_j} = 0$，$U(\cdot, t)$ 是整个 $\mathbb{C}^n$ 上的全纯整函数，限制回实空间 $\mathbb{R}^n$ 自然处处实解析。

**第三步（$t \downarrow 0^+$ 时的初值恢复）**：利用热核单位积分恒等式 $\int_{\mathbb{R}^n} \Gamma(x-y, t)\,dy = 1$，将差值写为局部与远场的叠加：
$$u(x, t) - u_0(x_0) = \int_{\mathbb{R}^n} \Gamma(x - y, t) \big[ u_0(y) - u_0(x_0) \big]\,dy = \int_{|y - x_0| < \delta} (\cdots)\,dy + \int_{|y - x_0| \ge \delta} (\cdots)\,dy =: I_1 + I_2$$
若 $u_0 \in C_b(\mathbb{R}^n)$，任给 $\varepsilon > 0$，先由 $u_0$ 在 $x_0$ 处的连续性取 $\delta > 0$ 使 $|y - x_0| < \delta$ 时 $|u_0(y) - u_0(x_0)| < \frac{\varepsilon}{2}$，于是对一切 $(x, t)$ 恒有 $|I_1| \le \frac{\varepsilon}{2} \int_{\mathbb{R}^n} \Gamma(x-y, t)\,dy = \frac{\varepsilon}{2}$；再限制 $|x - x_0| < \frac{\delta}{2}$，此时 $|y - x_0| \ge \delta$ 蕴含 $|x - y| \ge |y - x_0| - |x - x_0| > \frac{\delta}{2}$，由定义 6.1 性质 4 的外围集中性，当 $t \downarrow 0^+$ 充分小时，
$$|I_2| \le 2\|u_0\|_{L^\infty} \int_{|z| > \delta / 2} \Gamma(z, t)\,dz < \frac{\varepsilon}{2}$$
合并得 $|u(x,t) - u_0(x_0)| < \varepsilon$。至于 $u_0 \in L^p\ (1 \le p < \infty)$ 的情形，利用 $C_c^\infty(\mathbb{R}^n)$ 在 $L^p(\mathbb{R}^n)$ 中的稠密性与热核压缩性 $\|\Gamma(\cdot, t) * v\|_{L^p} \le \|\Gamma(\cdot, t)\|_{L^1} \|v\|_{L^p} = \|v\|_{L^p}$（经典的 $3\varepsilon$ 稠密逼近论证）即证。$\blacksquare$

> **【物理洞察：两个必须厘清的经典误区——时间非解析性与超光速尾迹佯谬】**
> 1. **空间实解析 $\neq$ 时间实解析！** 定理 6.1 保证了固定时刻 $t>0$ 时解对空间坐标 $x$ 是实解析的，但热方程的解对**时间坐标 $t$ 一般绝不是实解析的**！事实上，由于 $\partial_t^k u = \kappa^k \Delta^k u$，结合椭圆空间导数柯西估计 $|\Delta^k u| \lesssim C^k (2k)!$，时间 $k$ 阶导数按 $|\partial_t^k u| \lesssim \widetilde{C}^k (k!)^2$ 增长（属于 **Gevrey-2 类**，而非实解析要求的 $C^k k!$）。这在物理因果律上是生死攸关的：倘若温度对时间 $t$ 也是实解析函数，那么一块在前一小时始终处于恒温零度（$u(x, t) \equiv 0,\ t \in [0, 1]$）的铁块，在 $t = 1$ 小时整突然从远处边界受热升温，实解析函数的唯一延拓性就会荒谬地强迫它在 $t > 1$ 也永远保持零度！正是时间方向退化为 Gevrey-2 光滑而非实解析，才允许新的边界热信号在任意时刻随时介入而不篡改历史。
> 2. **无限传播速度违背狭义相对论吗？** 若初值 $u_0 \ge 0$ 仅在地球上一间实验室内非零（紧支集），由式（6.5）中指数核处处严格为正，在 $t = 10^{-9}$ 秒后，仙女座星系（$|x| \approx 2.5 \times 10^{22}\,\mathrm{m}$）处的解析解确实严格满足 $u(x, t) > 0$！但这绝不意味着真实热量超光速传播：代入空气热扩散率 $\kappa \approx 2 \times 10^{-5}\,\mathrm{m^2/s}$，高斯指数因子约为 $\exp(-10^{58})$——比全宇宙基本粒子总数的倒数还要微小亿万个数量级！这纯粹是 Fourier 定律忽略了分子碰撞有限弛豫时间 $\tau_{\text{rel}} \sim 10^{-10}\,\mathrm{s}$（将双曲型 Cattaneo 电报方程 $\tau_{\text{rel}} \partial_t^2 u + \partial_t u = \kappa \Delta u$ 作 $\tau_{\text{rel}} \to 0$ 奇异极限，见第 4 章 §4.2）所留下的数学渐近幻影。

![图 6.3：热核瞬时 $C^\infty$ 磨光奇迹与频率空间超指数衰减滤波器](./img/fig_6_3.png)

*图 6.3：热核卷积的瞬时实解析磨光效应与频率空间不可逆机制。(a) 含阶跃断崖、折角与高频毛刺的粗糙初值 $u_0$ 在 $t = 0.0015$ 瞬间即化为无穷阶光滑曲线；(b) 在对数频谱图上，正向演化乘子 $e^{-\kappa|\xi|^2 t}$ 按二次抛物线将高频分量压入 $10^{-16}$ 浮点噪声层下，而逆向演化乘子 $e^{+\kappa|\xi|^2 t}$ 则将微弱高频误差呈超指数引爆。*

### 6.2.3 逆向热方程 $\partial_t v = -\kappa \Delta v$ 与时间箭头的偏微分方程本质

现在让我们正面迎战时间倒流问题。假定热传导过程已从 $t=0$ 演化至终值时刻 $T > 0$，我们观测到终态温度场 $g(x) = u(x, T)$，试图反演历史过程。引入逆向回溯时间 $s = T - t \in [0, T]$，令 $v(x, s) := u(x, T - s)$，则链式法则 $\partial_s v = -\partial_t u$ 将正向热方程翻转为**逆向热方程（Backward Heat Equation）**：

$$\partial_s v + \kappa \Delta v = 0 \quad \Longleftrightarrow \quad \partial_s v = -\kappa \Delta v \tag{6.7}$$

在第 4 章 §4.4（Hadamard 适定性哲学）中我们学过，一个偏微分方程定解问题称为**适定的（Well-posed）**，必须同时满足三条铁律：（1）解存在；（2）解唯一；（3）**解在合理函数空间拓扑下连续依赖于初边值数据**（因为任何真实物理测量或计算机浮点存储都必然伴随微小误差 $\delta g$）。逆向热方程在第（1）条和第（3）条上遭遇了毁灭性的双重滑铁卢！

1. **存在性的崩塌（光滑性单向门）**：由定理 6.1，任何能够回溯到 $s = T$（即真实初值 $t=0$）的逆向热方程解，其在观测时刻 $s = 0$（即 $t = T$）的数据 $g(x) = u(x, T)$ **必须预先是全空间实解析函数**！如果你随便给出一张哪怕是 $C^\infty$ 光滑但带紧支集（因而不是实解析！）的观测剖面 $g \in C_c^\infty(\mathbb{R}^n) \setminus \{0\}$，逆向热方程在**任意微小的回溯时间段 $[0, \varepsilon)$ 上根本不存在解**！
2. **连续依赖性的彻底毁灭（高频噪声雪崩）**：哪怕给定的真实数据 $g$ 确实来自某个完美光滑的历史初值，一旦叠加哪怕一丝微不可察的高频测量噪声，解就会瞬间失控。

**命题 6.1（逆向热方程在任意有限阶 Sobolev 空间 $H^m$ 中的灾难性不适定）** 考察有界区间 $\Omega = (0, \pi)$ 上带齐次 Dirichlet 边界条件 $v(0,t) = v(\pi, t) = 0$ 的逆向热方程 $\partial_t v = -\kappa \partial_x^2 v$。对任意给定的高阶光滑范数阶数 $m \in \mathbb{N}_0$、任意微小的正时间 $t_0 > 0$ 以及任意巨大的放大倍数 $M > 0$，总存在光滑初值扰动 $v_k(\cdot, 0) \in C^\infty([0,\pi])$，使得初值范数比任意仪器精度还要小，而 $t_0$ 时刻的最弱 $L^2$ 范数却超过 $M$：

$$\|v_k(\cdot, 0)\|_{H^m(0,\pi)} \longrightarrow 0, \qquad \text{但} \qquad \|v_k(\cdot, t_0)\|_{L^2(0,\pi)} \longrightarrow +\infty \quad (k \to \infty)$$

**证明**：直接利用区间 $(0,\pi)$ 上 $-\partial_x^2$ 的正交特征函数族 $\{\sin(kx)\}_{k=1}^\infty$ 构造单模精确解序列：
$$v_k(x, t) := \frac{1}{k^{m+1}} \sin(kx)\, e^{+\kappa k^2 t}, \qquad k = 1, 2, 3, \dots$$
显然 $\partial_t v_k = \kappa k^2 v_k = -\kappa \partial_x^2 v_k$，且满足零边界条件。在初始时刻 $t = 0$，其 $H^m$ Sobolev 范数为
$$\|v_k(\cdot, 0)\|_{H^m(0,\pi)}^2 = \sum_{j=0}^m \|\partial_x^j v_k(\cdot, 0)\|_{L^2(0,\pi)}^2 = \frac{\pi}{2} \sum_{j=0}^m \frac{k^{2j}}{k^{2m+2}} \le \frac{\pi (m+1)}{2 k^2} \longrightarrow 0 \quad (k \to \infty)$$
然而，只要走过哪怕 $t_0 = 10^{-6}$ 秒的正时间，指数增长以绝对优势吞噬一切多项式分母：
$$\|v_k(\cdot, t_0)\|_{L^2(0,\pi)} = \sqrt{\frac{\pi}{2}}\, \frac{e^{+\kappa k^2 t_0}}{k^{m+1}} \longrightarrow +\infty \quad (k \to \infty)$$
例如取 $\kappa = 1,\ t_0 = 0.01,\ m = 0$，仅在中等频率波数 $k = 100$ 处，放大倍数就高达 $e^{100} \approx 2.68 \times 10^{43}$！这意味着 IEEE 754 双精度浮点数末位 $10^{-16}$ 的舍入误差，在一步之内就会冲破 $10^{+27}$！$\blacksquare$

#### 频率空间的几何透视与 Tikhonov 变分正则化处方

用傅里叶变换审视正演与反演，不可逆性的几何图像清澈见底：正向热算子 $S(T) : u_0 \mapsto u(\cdot, T)$ 在频率空间是高斯乘法算子 $\widehat{S(T)u_0}(\xi) = e^{-\kappa |\xi|^2 T} \hat{u}_0(\xi)$。它把初始信号中代表锐利边缘与精细纹理的大波数分量（$|\xi| \gg (\kappa T)^{-1/2}$）压缩到了机器噪声地板 $\delta_{\text{noise}}$ 以下——**宏观热平衡抹去微观记忆的过程，在数学上就是高频傅里叶信息在噪声海洋中的不可逆湮灭**！

当我们面对含噪观测 $g_\delta = S(T) u_0 + \eta_{\text{noise}}$（其中白噪声频谱 $|\hat{\eta}_{\text{noise}}(\xi)| \approx \varepsilon$ 在所有频率上平坦分布）时，朴素直接逆演试图乘以无界逆算子 $e^{+\kappa|\xi|^2 T}$：
$$\hat{u}_{\text{naive}}(\xi) = e^{+\kappa|\xi|^2 T} \hat{g}_\delta(\xi) = \hat{u}_0(\xi) + \underbrace{\varepsilon e^{+\kappa|\xi|^2 T}}_{\text{高频灾难雪崩！}}$$
在现代反问题与科学计算中，驯服这头怪兽的标准武器是 Andrey Tikhonov（正是 §6.4 构造幽灵热流反例的同一位苏联数学大师！）提出的 **Tikhonov 变分正则化（Tikhonov Regularization）**：放弃盲目精确拟合含噪数据，转而在保真残差与初值能量（或梯度能量）惩罚之间寻求最优平衡：

$$u_{0, \alpha} := \underset{w \in L^2(\mathbb{R}^n)}{\arg\min} \left\{ \|S(T)w - g_\delta\|_{L^2(\mathbb{R}^n)}^2 + \alpha \|w\|_{L^2(\mathbb{R}^n)}^2 \right\}$$

其中 $\alpha > 0$ 为正则化参数（根据 Morozov 偏差原理通常取 $\alpha \asymp \delta_{\text{noise}}^2$）。利用 Plancherel 恒等式 $\|\hat{f}\|_{L^2}^2 = (2\pi)^n \|f\|_{L^2}^2$ 将泛函转入频率空间逐点配平方求极小，一阶欧拉条件 $(e^{-2\kappa|\xi|^2 T} + \alpha)\hat{u}_{0,\alpha}(\xi) = e^{-\kappa|\xi|^2 T}\hat{g}_\delta(\xi)$ 立即给出稳健的**正则化频域反演滤波器**：

$$\hat{u}_{0, \alpha}(\xi) = \frac{e^{-\kappa|\xi|^2 T}}{e^{-2\kappa|\xi|^2 T} + \alpha}\, \hat{g}_\delta(\xi) = \frac{1}{1 + \alpha e^{+2\kappa|\xi|^2 T}} \cdot \big(e^{+\kappa|\xi|^2 T}\hat{g}_\delta(\xi)\big)$$

看清这枚滤波器的精妙几何机制了吗？
- 在**低频信噪比高区**（$e^{-2\kappa|\xi|^2 T} \gg \alpha$）：因子 $\frac{1}{1 + \alpha e^{2\kappa|\xi|^2 T}} \approx 1$，滤波器忠实执行精确逆向热演化 $e^{+\kappa|\xi|^2 T}$，完美恢复大中尺度几何轮廓；
- 在**高频噪声主导区**（$e^{-2\kappa|\xi|^2 T} \ll \alpha$）：分母由 $\alpha$ 托底，滤波乘子平滑衰减为 $\frac{1}{\alpha} e^{-\kappa|\xi|^2 T} \to 0$，果断斩断高频噪声的指数雪崩通道！（值得一提的是，在第 32 章 §32.2 中我们将看到，现代 AI 生成式扩散大模型之所以能奇迹般“逆转热扩散”从纯高斯白噪声生成高清图像而绝不爆炸，正是因为神经网络学习了对数密度梯度分数场 $\nabla_x \ln \rho_t$，将病态的二阶逆向拉普拉斯算子恒等变形为良定平滑的一阶概率流输运常微分方程！）

### 6.2.4 计算实现原理 II：二维图像逆向热流雪崩爆炸 vs Tikhonov 频域反演

结合本章第二项计算实验（对应 `sec06_02_backward_heat_illposedness.py`），我们在二维周期正方形 $[0, 2\pi)^2$（$N \times N = 128 \times 128$ 像素网格）上构造一幅边缘如刀削般锐利的类二维码几何测试图案 $u_0$，先用二维快速傅里叶变换（FFT）精确执行正向热扩散模糊至 $T = 0.008$（$\kappa = 1.0$），仅混入接近双精度机器极限的极微弱高斯扰动 $\sigma_{\text{noise}} = 10^{-12}$（肉眼与常规指标下与无噪图像完全无法分辨），随后同屏对比**直接伪谱逆向推进**与 **Tikhonov 正则化反演**的天壤之别：

```python
import numpy as np

def backward_heat_deblurring_experiment(
    u0: np.ndarray, kappa: float = 1.0, T: float = 0.008,
    noise_std: float = 1e-12, alpha_reg: float = 1e-18, seed: int = 0
):
    """二维热方程正向高斯模糊、直接逆向推进雪崩爆炸与 Tikhonov 正则化反演"""
    N = u0.shape[0]
    rng = np.random.default_rng(seed)
    # 构造二维周期傅里叶波数平方网格 |xi|^2 (匹配全局傅里叶约定区间 [0, 2*pi))
    freq = np.fft.fftfreq(N, d=1.0 / N)
    KX, KY = np.meshgrid(freq, freq, indexing="ij")
    k_sq = KX**2 + KY**2

    # 1. 正向热核精确频域演化 u(x, T) 并注入 10^-12 极微弱浮点级白噪声
    forward_mult = np.exp(-kappa * k_sq * T)
    u_blur = np.fft.ifft2(forward_mult * np.fft.fft2(u0)).real
    g_delta = u_blur + rng.normal(0.0, noise_std, size=u0.shape)
    g_hat = np.fft.fft2(g_delta)

    # 2. 直接逆向热方程推进 (哪怕只倒退 35% 的时间步 s = 0.35 * T 也会彻底爆炸!)
    s_explode = 0.35 * T
    u_naive_backward = np.fft.ifft2(np.exp(+kappa * k_sq * s_explode) * g_hat).real

    # 3. Tikhonov 变分正则化全程反演至 s = T (即恢复 t = 0 初值)
    tikhonov_filter = forward_mult / (forward_mult**2 + alpha_reg)
    u_tikhonov = np.fft.ifft2(tikhonov_filter * g_hat).real
    return u_blur, g_delta, u_naive_backward, u_tikhonov
```

数值现象极具视觉冲击力：当 $N=128$ 时最高奈奎斯特波数 $|\xi|_{\max}^2 = 2 \times 64^2 = 8192$，在 $T=0.008$ 下正向衰减因子为 $e^{-65.5} \approx 3.6 \times 10^{-29}$。哪怕仅将含 $10^{-12}$ 噪声的图像直接逆向回退 $35\%$ 的路程（$s = 0.35 T$），高频放大倍数已达 $e^{+22.9} \approx 9.1 \times 10^9$；若回退至全程 $s = T$，幅值直接飙升至 $10^{+16}$ 彻底淹没在剧烈振荡的高频雪花之中！而 Tikhonov 滤波器则在斩断 $|k| \gtrsim 48$ 病态紫外模态的同时，清晰复原了全部几何方块的边缘与内部结构。

![图 6.4：时间箭头的数值现场——正向热扩散模糊、直接逆向高频雪崩爆炸与 Tikhonov 正则化反演](./img/fig_6_4.png)

*图 6.4：二维热扩散模糊与逆向反演不适定性数值实验。(a)–(b) 锐利几何图案经正向热流演化 $T=0.008$ 后平滑模糊并混入 $10^{-12}$ 微弱噪声；(c) 直接求解逆向热方程回退至 $s = 0.5T$ 时，高频白噪声已被指数放大引发雪崩崩溃；(d)–(e) Tikhonov 正则化在信噪比交叉波数 $|\xi|_c \approx 50.9$ 处精准截断紫外放大，稳健重建初始几何特征。*

---

## 6.3 抛物柱面极值原理、能量耗散与 Boltzmann 熵泛函单调性

### 6.3.1 物理现场与几何发问：为什么最高温度被禁止出现在内部，却被允许出现在“顶盖”？

设想一根长度为 $L$ 的均匀金属棒 $\Omega = (0, L)$，内部没有任何发热源或吸热汇。在初始时刻 $t = 0$，我们赋予它某种起伏不平的温度分布 $u(x, 0) = u_0(x)$；在随后的时间段 $t \in (0, T]$ 内，通过水浴控温器人为调控棒两端的边界温度 $u(0, t) = g_1(t),\ u(L, t) = g_2(t)$。热力学第二定律的常识告诉我们（开尔文勋爵的表述）：热量只会自发地从高温处流向低温处，绝不会无中生有地在金属棒内部自发聚集出一个比初始最高温和两端历史最高温还要滚烫的“孤立热岛”。

然而，当我们试图把第 5 章 §5.2（调和函数强极值原理）的椭圆几何图景直接照搬到时空柱体 $\Omega \times (0, T)$ 上时，一个尖锐的几何差异立即浮出水面：
- 对于二维稳态拉普拉斯方程 $-\Delta_{x,y} u = 0$，矩形区域 $\Omega \times (0, T)$ 的四个边——底边、左边、右边与**顶边**——地位完全平等，最大值必须老老实实待在完整的闭合拓扑边界 $\partial(\Omega \times (0, T))$ 上；
- 但对于一维热方程 $\partial_t u - \kappa \partial_x^2 u = 0$，顶边 $\Omega \times \{T\}$ 代表**终末观测时刻**！假如金属棒最初冰冷（$u_0 \equiv 0$），我们在 $t \in (0, T)$ 期间对两端持续加热后再微微降温，完全有可能在终止观测的那一瞬间 $t = T$，金属棒正中央的温度恰好是当时全棒最高点，甚至是某种边界操控下在开放顶盖 $\Omega \times \{T\}$ 上达到峰值！更重要的是，**未来时刻 $t > T$ 的边界哪怕被投入炼钢炉，也绝不可能穿越时间倒流回来抬高 $t \le T$ 时段内的温度最大值**！

因果律的单向性迫使我们重新定义与抛物算子相匹配的几何边界。

### 6.3.2 抛物边界因果几何与弱极值原理

**定义 6.2（抛物柱体与抛物边界）** 设 $\Omega \subset \mathbb{R}^n$ 为有界开集，$T > 0$。定义包含顶盖开切片的**抛物柱体（Parabolic Cylinder）**与剔除顶盖的**抛物边界（Parabolic Boundary）**分别为：

$$\Omega_T := \Omega \times (0, T], \qquad \partial_p \Omega_T := \overline{\Omega_T} \setminus \Omega_T = \big(\bar{\Omega} \times \{0\}\big) \cup \big(\partial\Omega \times (0, T]\big) \tag{6.8}$$

同时记函数空间 $C_1^2(\Omega_T)$ 为在 $\Omega_T$ 内对时间一阶连续可微（在顶盖 $t = T$ 处理解为向过去取左导数 $\partial_t u(x, T) = \lim_{h \downarrow 0^+} \frac{u(x, T) - u(x, T-h)}{h}$）、对空间二阶连续可微的函数全体。

> **【几何透视：单侧时间导数与剔除顶盖的微积分根源】**
> 为什么极值判据能够自动穿透开顶盖 $\Omega \times \{T\}$ 而无需顶盖边界数据？假设光滑函数 $v \in C_1^2(\Omega_T) \cap C(\overline{\Omega_T})$ 在某个**非抛物边界点** $(x_0, t_0) \in \Omega_T$ 达到全局最大值：
> - 由于 $x_0 \in \Omega$ 是空间内点，空间极值条件给出梯度为零 $\nabla v(x_0, t_0) = \mathbf{0}$，且空间 Hessian 矩阵半负定 $D^2 v(x_0, t_0) \le 0$，取迹立得 $\Delta v(x_0, t_0) \le 0$；
> - 若 $0 < t_0 < T$ 是时间开区间内点，自然有 $\partial_t v(x_0, t_0) = 0$；**妙就妙在即便最大值恰好落在顶盖 $t_0 = T$ 上**，由于对一切过去时刻 $t < T$ 均有 $v(x_0, t) \le v(x_0, T)$，差商 $\frac{v(x_0, T) - v(x_0, t)}{T - t} \ge 0$ 依然迫使单侧左导数满足 **$\partial_t v(x_0, T) \ge 0$**（温度在抵达顶盖前只能处于爬坡或持平状态，绝不可能正在下坡）！
> 合并两项，无论 $t_0 < T$ 还是 $t_0 = T$，只要极大点落在 $\Omega_T$ 内，必有不等式链：
> $$\partial_t v(x_0, t_0) - \kappa \Delta v(x_0, t_0) \ge 0$$
> 这恰恰与严格热下解条件 $\partial_t v - \kappa \Delta v < 0$ 正面相撞！唯一阻碍直接证毕的，仅仅是非严格下解 $\partial_t u - \kappa \Delta u \le 0$ 可能出现“两边都等于零”的临界平局——而破除平局只需轻轻压上一根时间线性斜坡！

**定理 6.2（抛物弱极值原理与初边值比较稳定性）** 设 $\Omega \subset \mathbb{R}^n$ 为有界开集，$u \in C_1^2(\Omega_T) \cap C(\overline{\Omega_T})$。
1. **热下解最大值原理**：若在 $\Omega_T$ 内满足 $\partial_t u - \kappa \Delta u \le 0$，则必有
   $$\max_{\overline{\Omega_T}} u = \max_{\partial_p \Omega_T} u \tag{6.9}$$
2. **热上解最小值原理**：若在 $\Omega_T$ 内满足 $\partial_t u - \kappa \Delta u \ge 0$（将 $-u$ 视为下解），则 $\min_{\overline{\Omega_T}} u = \min_{\partial_p \Omega_T} u$。
3. **比较原理与 $L^\infty$ 连续依赖性**：若 $u_1, u_2 \in C_1^2(\Omega_T) \cap C(\overline{\Omega_T})$ 满足 $(\partial_t - \kappa\Delta)u_1 \le (\partial_t - \kappa\Delta)u_2$ 于 $\Omega_T$ 且在 $\partial_p\Omega_T$ 上 $u_1 \le u_2$，则在全柱体 $\overline{\Omega_T}$ 上恒有 $u_1 \le u_2$。特别地，有界区域 Dirichlet 初边值问题 $\partial_t u - \kappa\Delta u = f(x,t)$ 的经典解**唯一**，且同源两解满足先验稳定界：
   $$\|u_1 - u_2\|_{L^\infty(\Omega_T)} \le \|u_1 - u_2\|_{L^\infty(\partial_p \Omega_T)}$$

**证明**：仅需证结论 1（结论 2、3 由线性作差 $w = u_1 - u_2 - \|u_1 - u_2\|_{L^\infty(\partial_p\Omega_T)}$ 立即推出）。
对任意微小的正参数 $\varepsilon > 0$，引入**时间线性阻尼扰动函数**：
$$u^\varepsilon(x, t) := u(x, t) - \varepsilon t, \qquad (x, t) \in \overline{\Omega_T}$$
由于 $\overline{\Omega_T}$ 是 $\mathbb{R}^{n+1}$ 中的有界闭集（紧集），连续函数 $u^\varepsilon$ 必在某点 $(x_\varepsilon, t_\varepsilon) \in \overline{\Omega_T}$ 达到全局最大值。我们断言必有 $(x_\varepsilon, t_\varepsilon) \in \partial_p \Omega_T$：
倘若不然，假定 $(x_\varepsilon, t_\varepsilon) \in \Omega_T = \Omega \times (0, T]$。一方面，如前所述极值微积分判据强制给出 $\partial_t u^\varepsilon(x_\varepsilon, t_\varepsilon) \ge 0$ 且 $\Delta u^\varepsilon(x_\varepsilon, t_\varepsilon) \le 0$，故
$$\big(\partial_t u^\varepsilon - \kappa \Delta u^\varepsilon\big)(x_\varepsilon, t_\varepsilon) \ge 0$$
但另一方面，直接对定义式作用热算子，利用假设 $\partial_t u - \kappa \Delta u \le 0$ 却得到严格负号：
$$\big(\partial_t u^\varepsilon - \kappa \Delta u^\varepsilon\big)(x_\varepsilon, t_\varepsilon) = \big(\partial_t u - \kappa \Delta u\big)(x_\varepsilon, t_\varepsilon) - \varepsilon \le -\varepsilon < 0$$
矛盾！因此最大值点只能落在抛物边界 $(x_\varepsilon, t_\varepsilon) \in \partial_p \Omega_T$ 上。于是对任意 $(x, t) \in \overline{\Omega_T}$，结合 $t \le T$ 及 $t_\varepsilon \ge 0$，有
$$u(x, t) = u^\varepsilon(x, t) + \varepsilon t \le \max_{\overline{\Omega_T}} u^\varepsilon + \varepsilon T = \max_{\partial_p \Omega_T} u^\varepsilon + \varepsilon T \le \max_{\partial_p \Omega_T} u + \varepsilon T$$
对左端关于 $(x,t) \in \overline{\Omega_T}$ 取极大值，再令扰动参数 $\varepsilon \downarrow 0^+$，立得 $\max_{\overline{\Omega_T}} u \le \max_{\partial_p \Omega_T} u$；反向不等式由 $\partial_p \Omega_T \subset \overline{\Omega_T}$ 平凡成立。$\blacksquare$

### 6.3.3 梨形抛物热球平均值与强极值原理

弱极值原理告诉我们“柱体内的温度超不过抛物边界的最高温 $M$”，但它尚未回答更精细的几何问题：**如果柱体内部某一点 $(x_0, t_0) \in \Omega_T$ 的温度恰好追平了全局最高温 $M$，解还能有起伏吗？**

在第 5 章 §5.2 中，调和函数的强极值原理仰仗欧氏同心球 $B(x_0, r)$ 上的平均值恒等式——因为欧氏球面正是牛顿势基本解 $\Phi(x - x_0)$ 的等势面！那么在抛物时空中，伴随逆向热核 $\Gamma(x_0 - y, t_0 - s)$（固定观测顶点 $(x_0, t_0)$，向历史时刻 $s < t_0$ 回溯）的等值面长成什么模样？令 $\Gamma(x_0 - y, t_0 - s) = r^{-n}$，取对数整理即得 L. Nirenberg（1953）与 L. C. Evans 推广的**抛物热球（Heat Ball）**：

$$E(x_0, t_0; r) := \left\{ (y, s) \in \mathbb{R}^{n+1} : s < t_0,\ \Gamma(x_0 - y, t_0 - s) \ge \frac{1}{r^n} \right\} = \left\{ s < t_0 : |x_0 - y|^2 \le 2n\kappa(t_0 - s) \ln\!\left(\frac{r^2}{4\pi\kappa(t_0 - s)}\right) \right\} \tag{6.10}$$

仔细端详这颗热球 $E(x_0, t_0; r)$ 的迷人几何造型：它的时间范围落在过去区间 $s \in \big[t_0 - \frac{r^2}{4\pi\kappa},\ t_0\big)$ 内，最底端在 $s = t_0 - \frac{r^2}{4\pi\kappa}$ 处圆润封底，随着 $s \uparrow t_0^-$ 向上收拢，顶端以水平抛物相切姿态精准悬挂在时空顶点 $(x_0, t_0)$ 的正下方——活脱脱一颗倒悬于历史长河中的**梨形水滴**！通过与第 5 章球面导数法平行的散度分部积分（对缩放半径求导 $\frac{d}{dr}$），可以严格导出优美的加权**热球平均值定理**与**抛物强极值原理**。

**定理 6.3（抛物热球平均值与强极值原理，Nirenberg）** 设 $\Omega \subset \mathbb{R}^n$ 为连通开集，$u \in C_1^2(\Omega_T) \cap C(\overline{\Omega_T})$。
1. **热球平均值性质**：若 $\partial_t u - \kappa \Delta u \le 0$（热下解），则对一切满足 $\overline{E(x_0, t_0; r)} \subset \Omega_T$ 的热球，恒有次平均值不等式（当 $\partial_t u - \kappa \Delta u = 0$ 时取精确等号！）：
   $$u(x_0, t_0) \le \frac{1}{4 r^n} \iint_{E(x_0, t_0; r)} u(y, s)\, \frac{|x_0 - y|^2}{\kappa^2 (t_0 - s)^2}\,dy\,ds$$
   其中非负核权重满足归一化恒等式 $\frac{1}{4 r^n} \iint_{E(x_0, t_0; r)} \frac{|x_0 - y|^2}{\kappa^2 (t_0 - s)^2}\,dy\,ds \equiv 1$。
2. **抛物强极值原理**：若热下解 $\partial_t u - \kappa\Delta u \le 0$ 在内部（或顶盖）某点 $(x_0, t_0) \in \Omega_T$ 达到全局最大值 $M := \max_{\overline{\Omega_T}} u$，则 $u$ 在**整个过去子柱体**上必恒等于常数 $M$：
   $$u(x, t) \equiv M, \qquad \forall (x, t) \in \bar{\Omega} \times [0, t_0]$$

**【核心证明骨架与因果警示】**
一旦握有热球次平均值不等式，证明强极值原理与椭圆情形同样水到渠成：若 $u(x_0, t_0) = M$，由于在热球内恒有 $M - u(y, s) \ge 0$ 且核权重 $\frac{|x_0 - y|^2}{(t_0 - s)^2}$ 仅在中心竖直线 $y = x_0$ 上为零（测度为零），积分平均值 $M = u(x_0, t_0) \le M$ 立即强迫整个梨形热球 $E(x_0, t_0; r)$ 内处处 $u(y,s) \equiv M$！随后，用一串向过去倾斜重叠的微小热球链加上水平空间连通分段链，即可将恒等性质传播至一切严格早于 $t_0$ 的点 $\Omega \times (0, t_0)$，再由连续性铺满闭柱体 $\bar{\Omega} \times [0, t_0]$。

**但请务必警惕一个极易犯错的因果陷阱**：椭圆强极值原理说“一点取最大则全区域恒为常数”，而抛物强极值原理**只锁定过去 $[0, t_0]$，绝不锁定未来 $(t_0, T]$**！举一个最鲜活的物理反例：设金属棒在前半段时间 $t \in [0, t_0]$ 初温与两端水温全都是 $0^\circ\mathrm{C}$，故在 $t \in [0, t_0]$ 上 $u \equiv 0$；从 $t = t_0$ 时刻起，我们在棒两端接入冰盐制冷剂使其降温为 $g(t) = -(t - t_0)^2 \le 0\ (t \in [t_0, T])$。由弱极值原理，全时段 $\overline{\Omega_T}$ 的最大值确实是 $M = 0$，且在内部点 $(x_0, t_0)$ 达到了该最大值 $M = 0$；它在过去 $[0, t_0]$ 确实恒等于 $0$，但在未来 $(t_0, T]$ 内棒内温度严格跌成负数，绝非常数！未来边界的制冷或升温无法被过去的极值点束缚，这正是时间单向因果律在强极值原理上镌刻的烙印。

![图 6.5：抛物柱面 $\Omega_T$ 的因果几何、抛物边界 $\partial_p \Omega_T$ 与梨形抛物热球 $E(x_0, t_0; r)$](./img/fig_6_5.png)

*图 6.5：抛物柱体的因果边界几何与强极值原理热球机制。(a) 抛物边界 $\partial_p \Omega_T = (\bar{\Omega}\times\{0\}) \cup (\partial\Omega\times(0,T])$ 仅由初始底盘与历史侧壁组成（外法向为 $\boldsymbol{\nu}$），未来顶盖 $\Omega \times \{T\}$ 保持因果开放；(b) 伴随逆向热核超水平集构成的倒悬梨形热球 $E(x_0, t_0; r)$ 驱动强极值原理：内部极值点 $(x_0, t_0)$ 仅能将常数状态 $u \equiv M$ 单向锁死在过去子柱体 $t \le t_0$ 内，而无法束缚 $t > t_0$ 的未来演化。*

### 6.3.4 能量耗散与 Boltzmann 熵泛函单调性：从平坦 $L^2$ 到概率流形梯度流

极值原理追踪的是温度峰值的逐点挤压（$L^\infty$ 几何），而积分守恒与耗散律则从全局泛函地形的高度俯瞰热演化的不可逆下山轨迹。

考察光滑有界区域 $\Omega \subset \mathbb{R}^n$（外法向记为 $\boldsymbol{\nu}$）上的光滑解 $u(x, t)$。最常见的两类物理齐次边界条件分别对应完全不同的热力学孤立方式：
- **齐次 Dirichlet 边界** $u|_{\partial\Omega} = 0$：边界浸没在无穷大零度恒温热库中，热量不断跨边界流失；
- **齐次 Neumann（绝热无通量）边界** $\nabla u \cdot \boldsymbol{\nu}\big|_{\partial\Omega} = 0$：边界包裹完美绝热层，跨边界热流（或扩散粒子流）恒为零，从而总热量（总质量）严格守恒：
  $$\frac{d}{dt} \int_\Omega u(x, t)\,dx = \kappa \int_\Omega \Delta u\,dx = \kappa \int_{\partial\Omega} \nabla u \cdot \boldsymbol{\nu}\,dS = 0 \quad \Longrightarrow \quad \int_\Omega u(x,t)\,dx \equiv M_0$$

**定理 6.4（$L^2$ 能量耗散与 Boltzmann 负熵—Fisher 信息单调律）** 设 $\Omega \subset \mathbb{R}^n$ 为光滑有界连通开集，$u \in C^\infty(\bar{\Omega} \times [0, \infty))$ 为热方程 $\partial_t u - \kappa \Delta u = 0$ 的解。
1. **$L^2$ 能量与 Dirichlet 能量双重耗散恒等式**：若 $u$ 满足齐次 Dirichlet 边界 $u|_{\partial\Omega} = 0$ 或齐次 Neumann 边界 $\nabla u \cdot \boldsymbol{\nu}|_{\partial\Omega} = 0$，则必有
   $$\frac{d}{dt} \left( \frac{1}{2} \int_\Omega u(x, t)^2\,dx \right) = -\kappa \int_\Omega |\nabla u(x, t)|^2\,dx \le 0 \tag{6.11}$$
   以及二阶梯度能耗散：
   $$\frac{d}{dt} \left( \frac{1}{2} \int_\Omega |\nabla u(x, t)|^2\,dx \right) = -\kappa \int_\Omega (\Delta u(x, t))^2\,dx \le 0$$
2. **热力学第二定律（Boltzmann 负熵单调下降与 Fisher 信息耗散）**：设 $u(x, t) > 0$ 为满足绝热边界条件 $\nabla u \cdot \boldsymbol{\nu}|_{\partial\Omega} = 0$（或全空间 $\mathbb{R}^n$ 上无穷远速降）且归一化总质量 $\int_\Omega u(x,t)\,dx = 1$ 的严格正概率密度场。定义数学上的严格凸**负熵泛函（Boltzmann $H$-Functional）** $\mathcal{H}(u) := \int_\Omega u \ln u\,dx$（物理热力学熵为 $S_{\text{Boltz}}(u) = -k_B \mathcal{H}(u)$），则其时间导数恒等于负的 **Fisher 信息泛函** $\mathcal{I}(u) := \int_\Omega \frac{|\nabla u|^2}{u}\,dx$：
   $$\frac{d}{dt} \int_\Omega u(x, t) \ln u(x, t)\,dx = -\kappa \int_\Omega \frac{|\nabla u(x, t)|^2}{u(x, t)}\,dx = -4\kappa \int_\Omega \big|\nabla \sqrt{u(x, t)}\big|^2\,dx \le 0 \tag{6.12}$$
   且耗散率归零当且仅当 $\nabla u \equiv \mathbf{0}$，即系统抵达空间均匀热动平衡态 $u_\infty \equiv \frac{1}{|\Omega|}$！

**【证明几何策略：测试乘子的对称性密码】**
在式（6.11）中，两边同乘 $u$ 分部积分对应幅度标度变换 $u \mapsto e^\varepsilon u$ 的生成元；乘以 $-\Delta u = -\frac{1}{\kappa}\partial_t u$ 则对应第 1 章 §1.4 时间平移生成元，揭示热方程在平坦 $L^2$ 内积下正是 Dirichlet 弯曲能 $\mathcal{E}_D(u) = \frac{\kappa}{2}\int_\Omega |\nabla u|^2\,dx$ 的最速下降流！而在式（6.12）中，乘子 $\ln u + 1 = \frac{\delta \mathcal{H}}{\delta u}$ 恰恰是 Boltzmann 负熵泛函的一阶变分（化学势），严格正性 $u > 0$（可由强极值原理保证：只要非负初值 $u_0 \ge 0$ 不恒为零，在任意 $t > 0$ 时 $u(x,t) > 0$ 处处成立！）确保分母与对数完全光滑合法。

**证明**：
1. 在热方程 $\partial_t u = \kappa \Delta u$ 两端同乘 $u$ 并在 $\Omega$ 上积分，应用散度分部积分公式（Green 第一恒等式）：
   $$\frac{d}{dt}\left(\frac{1}{2}\int_\Omega u^2\,dx\right) = \int_\Omega u\,\partial_t u\,dx = \kappa \int_\Omega u\,\Delta u\,dx = \kappa \int_{\partial\Omega} u (\nabla u \cdot \boldsymbol{\nu})\,dS - \kappa \int_\Omega |\nabla u|^2\,dx$$
   无论 $u|_{\partial\Omega} = 0$ 还是 $\nabla u \cdot \boldsymbol{\nu}|_{\partial\Omega} = 0$，边界曲面积分恒等于零，立得式（6.11）。同理，用 $\partial_t u$ 乘方程两边积分：
   $$-\kappa \int_\Omega (\Delta u)^2\,dx = -\int_\Omega \partial_t u\,\Delta u\,dx = -\int_{\partial\Omega} \partial_t u (\nabla u \cdot \boldsymbol{\nu})\,dS + \int_\Omega \nabla(\partial_t u) \cdot \nabla u\,dx = \frac{d}{dt}\left(\frac{1}{2}\int_\Omega |\nabla u|^2\,dx\right)$$
   （因 $u|_{\partial\Omega}=0 \implies \partial_t u|_{\partial\Omega}=0$，边界项再次归零！）顺带一提，能量等式（6.11）给出了**不依赖极值原理的第二种唯一性证明**：若两解初边值相同，其差 $w = u_1 - u_2$ 满足 $\frac{d}{dt}\int_\Omega w^2\,dx = -2\kappa \int_\Omega |\nabla w|^2\,dx \le 0$，结合 $w(\cdot, 0) = 0$ 立即锁死 $\|w(\cdot, t)\|_{L^2} \equiv 0$！更进一步，结合第 9 章 §9.2 的 Poincaré 不等式 $\|\nabla u\|_{L^2}^2 \ge \lambda_1 \|u\|_{L^2}^2$（Dirichlet 情形）或零均值 Poincaré 不等式 $\|\nabla(u - \bar{u})\|_{L^2}^2 \ge \mu_1 \|u - \bar{u}\|_{L^2}^2$（Neumann 情形），Gronwall 不等式直接给出向平衡态收敛的精确指数速率 $\|u(t) - u_\infty\|_{L^2} \le e^{-\kappa \lambda_1 t}\|u_0 - u_\infty\|_{L^2}$！
2. 对严格正解 $u(x,t) > 0$ 求凸泛函 $\mathcal{H}(u) = \int_\Omega u \ln u\,dx$ 的时间导数，代入 $\partial_t u = \kappa \Delta u$ 并利用绝热边界 $\nabla u \cdot \boldsymbol{\nu}|_{\partial\Omega} = 0$ 分部积分：
   $$\begin{aligned}
   \frac{d}{dt} \int_\Omega u \ln u\,dx &= \int_\Omega \partial_t u \,(\ln u + 1)\,dx = \kappa \int_\Omega (\Delta u)(\ln u + 1)\,dx \\
   &= \kappa \int_{\partial\Omega} (\ln u + 1)(\nabla u \cdot \boldsymbol{\nu})\,dS - \kappa \int_\Omega \nabla u \cdot \nabla(\ln u + 1)\,dx \\
   &= -\kappa \int_\Omega \frac{|\nabla u|^2}{u}\,dx = -4\kappa \int_\Omega \big|\nabla \sqrt{u}\big|^2\,dx \le 0
   \end{aligned}$$
   最后一个等号来自链式法则 $\nabla \sqrt{u} = \frac{\nabla u}{2\sqrt{u}}$。由于 $\Omega$ 连通且 $u > 0$，右端为零当且仅当 $\nabla u \equiv \mathbf{0}$，结合总质量为 $1$ 即得唯一稳态 $u_\infty \equiv |\Omega|^{-1}$。$\blacksquare$

> **【几何透视：通往 21 世纪菲尔兹奖前沿的伏笔——热方程到底是谁的梯度流？】**
> 仔细品味定理 6.4 中的两条耗散律，一个困扰了数学物理学家百余年的深层谜题浮出水面：对于一团扩散的理想气体密度 $\rho(x, t)$，Dirichlet 能量 $\frac{1}{2}\int |\nabla\rho|^2\,dx$ 在统计热力学里毫无物理意义，真正代表自由能的明明是 Boltzmann 负熵 $\mathcal{H}(\rho) = \int \rho \ln \rho\,dx$；可若在普通平坦 $L^2$ 空间中对 $\mathcal{H}(\rho)$ 求梯度流，得到的却是荒谬的 $\partial_t \rho = -(\ln \rho + 1)$，根本不是热方程 $\partial_t \rho = \kappa \Delta \rho$！
> 直到 1998 年，Richard Jordan、David Kinderlehrer 与 Felix Otto（JKO 定理，本书第 27 章 §27.3 的绝对主角！）给出了震撼数学界的几何解答：**问题不在于能量泛函选错了，而在于底空间的黎曼度量选错了！** 概率密度演变是通过“水平搬运质量”而非“原地增减高度”进行的。一旦将全体概率密度空间 $\mathcal{P}_2(\Omega)$ 赋予最优传输 **Wasserstein 度量 $W_2$**，利用恒等变形
> $$\partial_t \rho = \kappa \Delta \rho = \kappa \nabla \cdot \left( \rho \nabla \ln \rho \right) = \nabla \cdot \left( \rho \nabla \frac{\delta (\kappa \mathcal{H})}{\delta \rho} \right)$$
> 线性热方程完完全全就是**物理热力学熵在弯曲概率流形 $(\mathcal{P}_2, W_2)$ 上的最速下降黎曼梯度流**，而式（6.12）右端的 Fisher 信息 $\mathcal{I}(\rho)$ 恰恰是熵梯度向量场在 $W_2$ 黎曼度量下的范数平方 $\|\operatorname{grad}_{W_2} \mathcal{H}(\rho)\|_{T_\rho \mathcal{P}_2}^2$！仅仅四年后（2002 年），Grigori Perelman 正是将共轭热方程的 Boltzmann 熵与 Fisher 信息推广到动态演化的黎曼流形上构造出单调 $\mathcal{W}$-泛函（第 25 章 §25.4），一举攻克了百年庞加莱猜想！

![图 6.6：扩散的双重耗散几何——$L^2$ 能量衰减与概率流形上的 Boltzmann 负熵—Fisher 信息单调流](./img/fig_6_6.png)

*图 6.6：热扩散的能量耗散与 Boltzmann 熵梯度流几何。(a) 在绝热边界 $\nabla u\cdot\boldsymbol{\nu}=0$ 下，非平衡密度向均匀稳态演化时 $L^2$ 偏差能 $\mathcal{E}_{L^2}(t)$ 与 Boltzmann 相对负熵 $\mathcal{H}(u(t))$ 严格单调递减，负熵下降斜率精确等于负 Fisher 信息 $-\kappa\mathcal{I}(u)$；(b) 在赋予 Wasserstein 度量 $W_2$ 的概率流形 $(\mathcal{P}_2(\Omega), W_2)$ 上，线性热方程正是物理热力学负熵泛函的最速下降黎曼梯度流。*

---

## 6.4 非齐次热源 Duhamel 原理、Tychonoff 幽灵热流反例与金融期权变换

### 6.4.1 外热源脉冲切片与 Duhamel 半群叠加原理

在真实工程与自然现象中，热扩散往往伴随着持续不断的体热源注入——如电磁感应加热炉内的涡流焦耳热、核反应堆芯的中子裂变释热，或是大气层内随昼夜变化的太阳辐射吸收。考察全空间非齐次热方程初值问题：

$$\begin{cases} \partial_t u - \kappa \Delta u = f(x, t), & (x, t) \in \mathbb{R}^n \times (0, \infty), \\ u(x, 0) = u_0(x), & x \in \mathbb{R}^n. \end{cases} \tag{6.13}$$

如何不必重新发明轮子，直接借用齐次热方程的解算子来写出非齐次问题的精确解？法国数学物理学家让-马里·杜哈梅（Jean-Marie Duhamel, 1834）提出了一条贯穿整个线性与非线性演化偏微分方程（第 7 章波动、第 8 章薛定谔、第 17 章色散与第 20 章 Navier–Stokes 温和解！）的普适几何法则——**Duhamel 原理（算子常数变易法）**。

让我们用算子半群语言一眼看穿它的物理图景：记齐次热核卷积传播算子为
$$\big(S(t) w\big)(x) := \big(\Gamma(\cdot, t) * w\big)(x) = \int_{\mathbb{R}^n} \Gamma(x - y, t) w(y)\,dy, \qquad t > 0$$
并约定 $S(0) = I$（恒等算子）。在形式算子微积分中，方程 $\partial_t u = \kappa \Delta u + f(t)$ 等价于一阶线性算子常微分方程 $\frac{du}{dt} - A u = f(t)$（其中无穷小生成元 $A = \kappa \Delta$ 生成单参数压缩半群 $S(t) = e^{tA}$）。在历史时刻 $\tau \in [0, t]$ 至 $\tau + d\tau$ 的无穷小切片内，外源瞬间向系统注入了一份微元温度场脉冲 $d w_\tau = f(\cdot, \tau)\,d\tau$；注入完毕后，这份微元热量在剩余的漫长岁月 $t - \tau$ 里自由扩散磨光，抵达观测时刻 $t$ 时恰好演变为 $S(t - \tau) f(\cdot, \tau)\,d\tau$！把初始余温 $S(t)u_0$ 与 $[0, t]$ 历史长河中所有微元脉冲的余波积分累加，便得到**Duhamel 公式**：

$$u(x, t) = \big(S(t) u_0\big)(x) + \int_0^t \big(S(t - \tau) f(\cdot, \tau)\big)(x)\,d\tau = \int_{\mathbb{R}^n} \Gamma(x - y, t) u_0(y)\,dy + \int_0^t \int_{\mathbb{R}^n} \Gamma(x - y, t - \tau) f(y, \tau)\,dy\,d\tau \tag{6.14}$$

**定理 6.5（非齐次热方程的 Duhamel 表示定理）** 设 $u_0 \in C_b(\mathbb{R}^n)$，源项 $f \in C_1^2(\mathbb{R}^n \times [0, \infty))$ 且 $f$ 及其至多二阶空间导数、一阶时间导数在 $\mathbb{R}^n \times [0, T]$ 上有界（或具有紧支集 $f \in C_c^{2,1}(\mathbb{R}^n \times [0, \infty))$）。则由式（6.14）定义的函数 $u \in C_1^2(\mathbb{R}^n \times (0, \infty)) \cap C(\mathbb{R}^n \times [0, \infty))$ 严格满足非齐次热方程（6.13）及初值条件 $u(\cdot, 0) = u_0$。

**【证明微妙处预警：切莫在奇异积分上限处盲目求导！】**
初学者验证式（6.14）时最容易踩进一个陷阱：直接对积分号应用含参变量微积分莱布尼茨公式，把 $\tau = t$ 代入被积核写出“$\int \Gamma(x-y, 0)f(y,t)\,dy$”——但 $\Gamma(x-y, t-\tau)$ 在 $\tau \uparrow t$ 时主峰值按 $(t-\tau)^{-n/2} \to +\infty$ 奇异发散，它的导数 $|\partial_t \Gamma| + |\partial_x^2 \Gamma| \asymp (t-\tau)^{-n/2 - 1}$ 在 $\tau = t$ 附近**根本不可积**！透明化解这一奇异性的黄金手法是：**先通过平移换元 $s = t - \tau, z = x - y$ 把微分算子转嫁到光滑源项 $f(x-z, t-s)$ 身上，求完导数后再分部积分还原回热核，让小球边界在 $s = \varepsilon \downarrow 0^+$ 时精准吐出 Dirac 点值 $f(x, t)$！**

**证明**：齐次部分 $S(t)u_0$ 已由定理 6.1 证毕，故不妨设 $u_0 \equiv 0$，专心考察体积势部分 $v(x, t) := \int_0^t \int_{\mathbb{R}^n} \Gamma(x - y, t - \tau) f(y, \tau)\,dy\,d\tau$。
首先，由于对一切 $s > 0$ 有 $\int_{\mathbb{R}^n} \Gamma(z, s)\,dz = 1$，立得 $|v(x, t)| \le t \|f\|_{L^\infty} \to 0\ (t \downarrow 0^+)$，初值连续恢复成立。
其次，作时空平移变量代换 $z = x - y,\ s = t - \tau$，将 $v(x,t)$ 改写为
$$v(x, t) = \int_0^t \int_{\mathbb{R}^n} \Gamma(z, s) f(x - z, t - s)\,dz\,ds$$
此时 $(x, t)$ 出现在光滑有界导数函数 $f$ 内部及外层积分上限 $t$ 处，而 $\Gamma(z, s) \ge 0$ 对空间可积且总积分为 $1$！直接应用莱布尼茨求导法则与积分号下求导，完全合法地算出：
$$\partial_t v(x, t) = \int_{\mathbb{R}^n} \Gamma(z, t) f(x - z, 0)\,dz + \int_0^t \int_{\mathbb{R}^n} \Gamma(z, s) \partial_t f(x - z, t - s)\,dz\,ds$$
$$\kappa \Delta_x v(x, t) = \int_0^t \int_{\mathbb{R}^n} \Gamma(z, s) \kappa \Delta_x f(x - z, t - s)\,dz\,ds$$
注意 $\partial_t f(x-z, t-s) = -\partial_s f(x-z, t-s)$ 且 $\Delta_x f(x-z, t-s) = \Delta_z f(x-z, t-s)$。为将导数移回热核 $\Gamma(z, s)$ 以利用热方程抵消，必须避开 $s = 0$ 处的奇点，为此将时间积分在微小阈值 $\varepsilon \in (0, t)$ 处切分为 $[\varepsilon, t]$ 与 $(0, \varepsilon)$ 两段：
$$\big(\partial_t - \kappa \Delta_x\big) v(x, t) = \int_{\mathbb{R}^n} \Gamma(z, t) f(x - z, 0)\,dz + I_\varepsilon + J_\varepsilon$$
其中短时尾段满足 $|J_\varepsilon| \le \int_0^\varepsilon \int_{\mathbb{R}^n} \Gamma(z, s) \big(\|\partial_t f\|_{L^\infty} + \kappa \|\Delta f\|_{L^\infty}\big)\,dz\,ds \le C \varepsilon \to 0\ (\varepsilon \downarrow 0^+)$！而在远离奇点的正则段 $s \in [\varepsilon, t]$ 上，$\Gamma(z, s)$ 无穷阶光滑且无穷远超指数速降，放心地对空间分部积分两次、对时间 $s$ 应用牛顿–莱布尼茨公式：
$$\begin{aligned}
I_\varepsilon &= \int_\varepsilon^t \int_{\mathbb{R}^n} \Gamma(z, s) \big(-\partial_s - \kappa \Delta_z\big) f(x - z, t - s)\,dz\,ds \\
&= \int_\varepsilon^t \int_{\mathbb{R}^n} \underbrace{\big(\partial_s \Gamma - \kappa \Delta_z \Gamma\big)(z, s)}_{\equiv\, 0}\, f(x - z, t - s)\,dz\,ds - \left[ \int_{\mathbb{R}^n} \Gamma(z, s) f(x - z, t - s)\,dz \right]_{s = \varepsilon}^{s = t} \\
&= \int_{\mathbb{R}^n} \Gamma(z, \varepsilon) f(x - z, t - \varepsilon)\,dz - \int_{\mathbb{R}^n} \Gamma(z, t) f(x - z, 0)\,dz
\end{aligned}$$
看！$- \int \Gamma(z, t) f(x - z, 0)\,dz$ 与前面求导外上限冒出的首项**一正一负精准抵消**！合并后令 $\varepsilon \downarrow 0^+$，由热核在 $\varepsilon \downarrow 0^+$ 时的 Dirac 逼近性质（定理 6.1 结论 3）：
$$\big(\partial_t - \kappa \Delta_x\big) v(x, t) = \lim_{\varepsilon \downarrow 0^+} \int_{\mathbb{R}^n} \Gamma(z, \varepsilon) f(x - z, t - \varepsilon)\,dz = f(x, t)$$
证毕！$\blacksquare$

### 6.4.2 全空间唯一性的惊天陷阱：Tychonoff 幽灵热流反例与 $e^{a|x|^2}$ 精确边界

在 §6.3 中，我们依靠有界柱面 $\Omega_T$ 的侧壁边界条件和能量积分轻松锁定了解的唯一性。现在回到**无边界的全空间 $\mathbb{R}^n \times [0, T]$**：在 §6.2 定理 6.1 中，我们用热核卷积公式 $u = \Gamma(\cdot, t) * u_0$ 构造了 Cauchy 问题的一个光滑解；**但全空间热方程的解果真唯一吗？** 换句话说，如果整片无穷大空间在 $t = 0$ 时处于绝对冰封零度 $u(x, 0) \equiv 0$，且内部没有任何热源（$\partial_t u - \kappa \Delta u = 0$），难道还有可能凭空冒出一个不全为零的光滑温度场 $u(x, t)$ 吗？

1935 年，苏联拓扑学与偏微分方程巨匠安德烈·吉洪诺夫（Andrey Nikolayevich Tychonoff，即 Tikhonov）投下了一枚震惊分析学界的重磅炸弹：**答案竟然是肯定的！如果不对空间无穷远 $|x| \to \infty$ 处的增长速度加以约束，全空间热方程初值问题存在无穷多个无穷阶光滑的非零“幽灵解”！**

#### 显式构造 Tychonoff 幽灵热流反例

为看得一清二楚，考察一维标准热方程 $\partial_t u - \partial_x^2 u = 0$（设 $\kappa = 1$；高维情形只需令 $u(x_1, \dots, x_n, t) := u_{\text{1D}}(x_1, t)$ 即可）。我们尝试用空间偶次幂级数来“逆向驱动时间导数”：

$$u_{\text{Tych}}(x, t) := \sum_{k=0}^\infty g^{(k)}(t) \frac{x^{2k}}{(2k)!} \tag{6.15}$$

假定级数允许逐项求导，看看会发生什么代数魔术！对时间求一阶导数，第 $k$ 项变为 $g^{(k+1)}(t) \frac{x^{2k}}{(2k)!}$；对空间求二阶导数，$k = 0$ 常数项 $g(t)$ 被湮灭，而 $k \ge 1$ 的第 $k$ 项求导两次后降阶为 $g^{(k)}(t) \frac{x^{2k-2}}{(2k-2)!}$，作指标平移 $m = k - 1$ 恰好也是 $\sum_{m=0}^\infty g^{(m+1)}(t) \frac{x^{2m}}{(2m)!}$——**形式上对任意光滑函数 $g(t)$，该级数自动满足 $\partial_t u_{\text{Tych}} \equiv \partial_x^2 u_{\text{Tych}}$**！

为了让初值 $u_{\text{Tych}}(x, 0) \equiv 0$ 对一切 $x \in \mathbb{R}$ 成立，我们需要在 $t = 0$ 处有 $g^{(k)}(0) = 0\ (\forall k \ge 0)$，但当 $t > 0$ 时 $g(t) \neq 0$（从而在原点处温度 $u_{\text{Tych}}(0, t) = g(t) > 0$ 非零！）。实解析函数做不到这一点，但我们在微积分中熟知的平坦光滑函数族可以！不过要小心：著名的 $e^{-1/t}$ 导数增长稍快（$k$ 阶导数含 $(2k)!$，收敛半径有限），只需将幂次稍微加大为 $\beta = 2$，选取 Cauchy 型 Gevrey 函数：

$$g(t) := \begin{cases} \exp(-t^{-2}), & t > 0, \\ 0, & t \le 0. \end{cases}$$

我们来给出**完全初等、零模糊常数的严格收敛性证明**：固定任意实时刻 $t > 0$，将 $g$ 延拓为右半复平面全纯函数 $g(z) = e^{-z^{-2}}$，并在复平面上取以 $t$ 为圆心、半径为 $r = \frac{t}{2}$ 的闭圆盘。圆周 $|z - t| = \frac{t}{2}$ 上的点可写为 $z = t\big(1 + \frac{1}{2}e^{i\varphi}\big) = \rho e^{i\psi}$，显然模上界为 $\rho \le \frac{3}{2}t$，辐角上界为 $|\psi| \le \arcsin\big(\frac{1}{2}\big) = \frac{\pi}{6}$！因此 $z^{-2} = \rho^{-2} e^{-2i\psi}$ 的实部严格满足
$$\operatorname{Re}(z^{-2}) = \rho^{-2} \cos(2\psi) \ge \left(\frac{3}{2} t\right)^{-2} \cos\left(\frac{\pi}{3}\right) = \frac{2}{9 t^2} > 0$$
于是在整个圆周 $|z - t| = \frac{t}{2}$ 上，全纯函数模被锁死为 $|g(z)| = e^{-\operatorname{Re}(z^{-2})} \le \exp\big(-\frac{2}{9t^2}\big)$！直接套用单复变 Cauchy 高阶导数积分公式，对一切 $t > 0$ 和一切 $k \in \mathbb{N}_0$ 立得显式界：
$$|g^{(k)}(t)| = \left| \frac{k!}{2\pi i} \oint_{|z-t| = t/2} \frac{g(z)}{(z - t)^{k+1}}\,dz \right| \le \frac{2^k k!}{t^k} \exp\left(-\frac{2}{9 t^2}\right)$$
再结合初等阶乘不等式 $(2k)! = 2^k k! \prod_{j=1}^k (2j-1) \ge 2^k (k!)^2$（因对一切 $j \ge 1$ 均有 $2j - 1 \ge j$），级数（6.15）通项的绝对值被指数级数优控：
$$\left| g^{(k)}(t) \frac{x^{2k}}{(2k)!} \right| \le \frac{2^k k!}{2^k (k!)^2} \left(\frac{x^2}{t}\right)^k \exp\left(-\frac{2}{9 t^2}\right) = \frac{1}{k!} \left(\frac{x^2}{t}\right)^k \exp\left(-\frac{2}{9 t^2}\right)$$
对 $k = 0, 1, 2, \dots$ 求和，对一切 $x \in \mathbb{R}$ 与 $t > 0$ 得到收敛上界：
$$|u_{\text{Tych}}(x, t)| \le \sum_{k=0}^\infty \left| g^{(k)}(t) \frac{x^{2k}}{(2k)!} \right| \le \exp\left( \frac{x^2}{t} - \frac{2}{9 t^2} \right)$$
在任意有界空间带 $|x| \le R$ 上，当 $t \downarrow 0^+$ 时，$\frac{R^2}{t} - \frac{2}{9t^2} \to -\infty$ 超指数归零！同理对级数求任意阶时空偏导数后仍在全平面 $\mathbb{R}^2$ 内一致绝对收敛。因此，$u_{\text{Tych}} \in C^\infty(\mathbb{R}^2)$ 处处严格满足 $\partial_t u_{\text{Tych}} - \partial_x^2 u_{\text{Tych}} = 0$，在 $t \le 0$ 整条历史半平面上恒等于零 $u_{\text{Tych}}(x, 0) \equiv 0$，却在 $t > 0$ 的每一瞬间于原点处魔术般升温至 $u_{\text{Tych}}(0, t) = e^{-t^{-2}} > 0$！

> **【物理洞察：幽灵热量究竟从何而来？——无限传播速度与高斯尾迹的拔河】**
> 难道能量守恒律破产了吗？绝非如此！仔细看上面的振幅界 $\exp\big(\frac{x^2}{t} - \frac{2}{9t^2}\big)$：当时间刚刚开启 $t \downarrow 0^+$ 时，指数中 $x^2$ 前的增长率系数 $\frac{1}{t} \to +\infty$ 急剧发散！这意味着在空间无穷远处 $|x| \to \infty$，$u_{\text{Tych}}(x, t)$ 正在经历幅度高达**超二次指数级**的剧烈正负交替振荡（注意它必须正负变号！因为 D. V. Widder 于 1944 年证明了著名的**正解唯一性定理**：只要限制温度非负 $u(x, t) \ge 0$，哪怕不加任何无穷远增长界假设，全空间热方程的解也绝对唯一！原因是不允许负温抵消时，无穷远处的巨量正热包在 $t \downarrow 0$ 时必在远处留下正初值，无法隐藏）。
> 但在允许正负振荡的一般实值解中，全空间没有侧壁关门，而热方程的传播速度又是**无穷大**！一个魔鬼站在距离原点极其遥远的 $x = L \gg 1$ 处，以超越高斯热核衰减倒数 $\exp\big(+\frac{L^2}{4\kappa t}\big)$ 的恐怖功率向内泵入热浪并精巧安排相位抵消 $t=0$ 痕迹；尽管热核在旅途中按 $\exp\big(-\frac{L^2}{4\kappa t}\big)$ 拼命压制，但“无穷远超二次指数输入 $\times$ 高斯二次指数衰减 $= O(1)$”，两股极端力量对撞后瞬间在原点凝结出有限温度！

一旦看穿了这场拔河的胜负手在于**二次指数门槛 $\exp(a|x|^2)$**，Tychonoff 同年证明的正面唯一性定理便顺理成章地展现出无与伦比的精确性。

**定理 6.6（Tychonoff 二次指数增长唯一性定理）** 设 $u_1, u_2 \in C_1^2(\mathbb{R}^n \times (0, T]) \cap C(\mathbb{R}^n \times [0, T])$ 均为全空间热方程 $\partial_t u - \kappa \Delta u = 0$ 的解，具有相同的初值 $u_1(\cdot, 0) = u_2(\cdot, 0)$，且存在正常数 $A > 0,\ a > 0$，使得两解在全空间时间层上满足**二次指数增长约束**：

$$|u_i(x, t)| \le A \exp\big(a |x|^2\big), \qquad \forall (x, t) \in \mathbb{R}^n \times [0, T],\ i = 1, 2 \tag{6.16}$$

则在 $\mathbb{R}^n \times [0, T]$ 上恒有 $u_1(x, t) \equiv u_2(x, t)$。（特别地，一切有界函数、多项式增长函数乃至单指数增长函数 $e^{C|x|}$——如稍后的金融期权价格——全部安全落在此唯一性保护伞下！）

**【证明几何策略：用“有限时间聚焦爆破核”筑起无穷远防火墙】**
要在无界空间 $\mathbb{R}^n$ 上借用有界柱体弱极值原理（定理 6.2），我们需要在大球面 $|x - x_0| = R \to \infty$ 处竖起一道高度压倒 $e^{a|x|^2}$、而在检测中心 $x_0$ 处任意微小的热方程正障碍解 $\varepsilon \Phi(x, t)$。去哪里找一个按 $e^{+c|x|^2}$ 正指数增长的热方程精确解呢？答案就在基本解公式（6.4）的解析对称性里！在热核 $(4\pi\kappa t)^{-n/2} e^{-|x|^2/(4\kappa t)}$ 中，将时间 $t$ 替换为负向倒计时 $-(T_1 - t)$：时间求导 $\partial_t$ 多出一个负号，指数项 $+\frac{|x|^2}{4\kappa(T_1 - t)}$ 也翻转为正号，正负同变之下，它竟然分毫不差仍是**正向热方程的精确光滑正解**！只需把爆破奇点 $T_1$ 选得充分小使 $\frac{1}{4\kappa T_1} > a$，这道防火墙就能在大半径处轻松吞没待测解，再分段步进铺满任意长的 $[0, T]$！

**证明**：令 $w := u_1 - u_2$，则 $w(\cdot, 0) \equiv 0$，$(\partial_t - \kappa\Delta)w = 0$，且满足 $|w(x, t)| \le 2A e^{a|x|^2}$。
**第一步（构造聚焦爆破障碍核）**：固定任意待测空间点 $x_0 \in \mathbb{R}^n$。对稍后选定的爆破时刻参数 $T_1 > 0$，在时间段 $t \in [0, T_1)$ 上定义正光滑函数：

$$\Phi(x, t) := (T_1 - t)^{-n/2} \exp\left( +\frac{|x - x_0|^2}{4\kappa(T_1 - t)} \right), \qquad (x, t) \in \mathbb{R}^n \times [0, T_1) \tag{6.17}$$

直接求导核验热算子作用：
$$\partial_t \Phi = \left[ \frac{n}{2(T_1 - t)} + \frac{|x - x_0|^2}{4\kappa(T_1 - t)^2} \right] \Phi, \qquad \kappa \Delta_x \Phi = \kappa \sum_{j=1}^n \left[ \frac{1}{2\kappa(T_1 - t)} + \frac{(x_j - x_{0,j})^2}{4\kappa^2(T_1 - t)^2} \right] \Phi$$
两者恒等相消，即在 $\mathbb{R}^n \times [0, T_1)$ 上严格成立 $\partial_t \Phi - \kappa \Delta \Phi \equiv 0$！

**第二步（短时间步 $[0, \tau_0]$ 上的大球截断极值夹逼）**：选取 $T_1 := \frac{1}{8\kappa a} > 0$，并取固定正步长 $\tau_0 := \min\big(T, \frac{T_1}{2}\big) = \min\big(T, \frac{1}{16\kappa a}\big)$。对一切 $t \in [0, \tau_0]$，有 $T_1 - t \le T_1$，故防火墙的二次指数增长系数严格压过 $a$ 的两倍：
$$\frac{1}{4\kappa(T_1 - t)} \ge \frac{1}{4\kappa T_1} = 2a > a$$
任给微小正数 $\varepsilon > 0$，在有界圆柱 $Q_R := B(x_0, R) \times (0, \tau_0]$ 上考察一对辅助热方程解 $v_\pm(x, t) := \pm w(x, t) - \varepsilon \Phi(x, t)$：
- 在圆柱底面 $t = 0$ 上，$w(x, 0) = 0$，故 $v_\pm(x, 0) = -\varepsilon \Phi(x, 0) < 0$；
- 在圆柱侧壁 $|x - x_0| = R$（$t \in (0, \tau_0]$）上，利用初等三角平方不等式 $|x|^2 \le (|x - x_0| + |x_0|)^2 \le \frac{3}{2} R^2 + 3|x_0|^2$，有
  $$v_\pm(x, t) \le 2A \exp\left(\frac{3}{2} a R^2 + 3a|x_0|^2\right) - \varepsilon T_1^{-n/2} \exp\big(2a R^2\big)$$
  由于 $2a > \frac{3}{2}a$，只要将截断半径 $R = R(\varepsilon, x_0)$ 取得充分大，负向的 $2a R^2$ 指数项必压倒正向项使侧壁上一致满足 $v_\pm(x, t) \le 0$！

于是 $v_\pm$ 在有界抛物边界 $\partial_p Q_R$ 上处处 $\le 0$。对有界柱体 $Q_R$ 应用定理 6.2（抛物弱极值原理），立得在整个 $Q_R$ 内 $v_\pm \le 0$！特取中心线 $x = x_0$，对一切 $t \in [0, \tau_0]$ 有
$$|w(x_0, t)| \le \varepsilon \Phi(x_0, t) = \varepsilon (T_1 - t)^{-n/2} \le \varepsilon (T_1 / 2)^{-n/2}$$
固定 $(x_0, t)$ 令 $\varepsilon \downarrow 0^+$，即证得 $w(x_0, t) = 0$。由 $x_0 \in \mathbb{R}^n$ 的任意性，$w \equiv 0$ 在第一层时间片 $\mathbb{R}^n \times [0, \tau_0]$ 上恒成立！

**第三步（固定步长有限次接力推进）**：至关重要的一点是，上述推进步长 $\tau_0 = \min\big(T, \frac{1}{16\kappa a}\big)$ **仅依赖于全局常数 $\kappa$ 和 $a$，与幅值常数 $A$ 完全无关**！若 $\tau_0 < T$，以 $t = \tau_0$ 为新起点（此时 $w(\cdot, \tau_0) \equiv 0$），完全重复第二步即可将 $w \equiv 0$ 推进至 $[\tau_0, \min(T, 2\tau_0)]$；至多经过 $N = \lceil 16\kappa a T \rceil$ 步有限次接力，便严格覆盖整个时间段 $\mathbb{R}^n \times [0, T]$！$\blacksquare$

![图 6.7：Duhamel 半群脉冲叠加几何与 Tychonoff 超二次指数幽灵热流反例](./img/fig_6_7.png)

*图 6.7：非齐次热源的 Duhamel 半群叠加几何与全空间 Tychonoff 幽灵热流反例。(a) 连续外热源等价于各历史时刻瞬时脉冲 $f(x,\tau)\,d\tau$ 经剩余时间热半群 $S(t-\tau)$ 磨光后的线性叠加；(b) 初值恒为零且无内部热源的 Tychonoff 光滑解 $u_{\text{Tych}}(x,t)$：无穷远处超二次指数级正负振荡热浪凭借无限传播速度瞬间穿透至原点产生非零温度 $e^{-t^{-2}}$，反衬出二次指数唯一性防火墙 $\Phi(x,t)$ 与界 $|u| \le A e^{a|x|^2}$ 的绝对精确性。*

### 6.4.3 跨界华章：从花粉随机游走到华尔街——Black–Scholes 期权定价方程与对数时空拉直

热方程与布朗运动的联姻不仅奠定了现代统计物理的基石，更在二十世纪下半叶掀起了一场席卷全球金融市场的数学革命。早在 1900 年（甚至比爱因斯坦 1905 年的布朗运动论文还要早五年！），庞加莱的博士生路易·巴舍利耶（Louis Bachelier）就在其博士论文《投机理论》中首次尝试用连续随机游走为巴黎证券交易所的期权定价。1973 年，费希尔·布莱克（Fischer Black）、迈伦·斯科尔斯（Myron Scholes）与罗伯特·默顿（Robert Merton）引入几何布朗运动与动态无套利对冲思想，导出了著名的 **Black–Scholes 期权定价偏微分方程**（荣膺 1997 年诺贝尔经济学奖）。令人拍案叫绝的是，这个看似充满金融术语的变系数方程，经过一次自然的几何坐标拉直，骨子里完完全全就是本章的一维常数热方程！

#### 动态 $\Delta$-对冲消去风险偏好与 Black–Scholes 方程的诞生

考察一份以行权价 $K > 0$、到期日 $T > 0$ 挂钩某只无分红股票价格 $S_t > 0$ 的**欧式看涨期权（European Call Option）**：在到期时刻 $t = T$，持有人有权在股价高于 $K$ 时按 $K$ 买入获利，否则放弃行权，故终值收益函数是带有折角奇点的分段线性函数：
$$V(S, T) = \max(S - K, 0) =: (S - K)_+$$
由于股票涨跌按百分比复利计算，市场标准模型假设股价 $S_t$ 服从**几何布朗运动（Geometric Brownian Motion）**：
$$dS_t = \mu S_t\,dt + \sigma S_t\,dW_t$$
其中 $\mu \in \mathbb{R}$ 为投资者争议不休的股票主观期望年化收益率，$\sigma > 0$ 为可由市场客观测量的**波动率（Volatility）**，$W_t$ 为 §6.1 中的一维标准布朗运动。

在时刻 $t < T$，期权的公允价值 $V = V(S_t, t)$ 应当是多少？精妙绝伦的物理级操作登场了：回顾 §6.1.2 的抛物标度核心法则，布朗增量满足 $|\Delta W_t| \sim \sqrt{\Delta t}$，其平方 $(dW_t)^2 = dt$ 与一阶时间微元严格同阶！因此将光滑价值函数 $V(S_t, t)$ 作泰勒展开至 $O(dt)$ 阶（即第 29 章 §29.1 的 Itô 链式法则），必须保留二阶空间曲率项 $\frac{1}{2}\partial_S^2 V \cdot (dS_t)^2 = \frac{1}{2}\sigma^2 S_t^2 \partial_S^2 V\,dt$：
$$dV = \left( \partial_t V + \mu S \partial_S V + \frac{1}{2}\sigma^2 S^2 \partial_S^2 V \right) dt + \sigma S \partial_S V\,dW_t$$
现在构造一个“买入 1 份期权、同时做空 $\Delta_{\text{BS}}$ 股正股”的动态对冲投资组合 $\Pi_t = V(S_t, t) - \Delta_{\text{BS}} S_t$。在无穷小时间步 $dt$ 内，组合价值变化为
$$d\Pi_t = dV - \Delta_{\text{BS}}\,dS_t = \left( \partial_t V + \frac{1}{2}\sigma^2 S^2 \partial_S^2 V + \mu S (\partial_S V - \Delta_{\text{BS}}) \right) dt + \sigma S (\partial_S V - \Delta_{\text{BS}})\,dW_t$$
只要实时动态选取对冲比率 **$\Delta_{\text{BS}} := \partial_S V(S_t, t)$**，不仅随机抖动项 $dW_t$ 被连根拔除，连同不可观测的主观期望收益率 $\mu$ 也随之灰飞烟灭！既然组合 $\Pi_t$ 在局部瞬间完全消除了随机风险，根据金融市场**无套利原理（No-Arbitrage Principle）**，它的瞬时回报率必须严格等于银行无风险恒定利率 $r \ge 0$，即 $d\Pi_t = r \Pi_t\,dt = r(V - S\partial_S V)\,dt$。移项整理，便诞生了举世闻名的 **Black–Scholes 偏微分方程**：

$$\partial_t V + \frac{1}{2}\sigma^2 S^2 \partial_S^2 V + r S \partial_S V - r V = 0, \qquad (S, t) \in (0, \infty) \times [0, T) \tag{6.18}$$

> **【几何透视：为什么带终值条件的 Black–Scholes 方程不是病态逆向热方程？】**
> 初看式（6.18）配终值条件 $V(S, T) = (S - K)_+$，不少人会大吃一惊：给定 $t = T$ 的终值往过去 $t < T$ 求解，难道不会像 §6.2.3 的逆向热方程一样高频爆炸吗？仔细看二阶导数的正负号！式（6.18）写的是 $\partial_t V = -\frac{1}{2}\sigma^2 S^2 \partial_S^2 V + \cdots$——它在日历正时间 $t$ 下本身就是逆向抛物算子，因此当我们引入**距离到期的剩余时间 $\tau := T - t \in [0, T]$** 向过去折算时，$\partial_\tau = -\partial_t$ 瞬间把二阶主部翻转回正号 $+\frac{1}{2}\sigma^2 S^2 \partial_S^2$！在金融因果律中，“未来到期日确定的折角合约收益 $(S-K)_+$ 向今日传播平滑折现”，恰恰对应物理上适定磨光的**正向热扩散过程**！到期日行权价 $S = K$ 处的尖锐折角，只要提前哪怕一秒钟（$t < T$），立刻被市场波动率热核磨光成一条光滑凸曲线！

#### 几何坐标拉直三部曲与精确求解

观察方程（6.18）的空间微分算子 $S^2 \partial_S^2$ 与 $S \partial_S$：它们具有乘法伸缩不变性 $S \mapsto \lambda S$（Euler 等维算子），这是因为正半轴乘法群 $(\mathbb{R}_+, \times)$ 通过对数映射同构于全直线加法群 $(\mathbb{R}, +)$！循此几何线索，三步初等变换即可剥去全部变系数与一阶漂移外壳：

1. **对数货币度变换（拉直乘法流形）**：令无量纲对数价格 $x := \ln(S / K) \in (-\infty, +\infty)$（即 $S = K e^x$），剩余时间 $\tau := T - t \in [0, T]$，记 $\widetilde{V}(x, \tau) := V(K e^x, T - \tau)$。由链式法则 $S\partial_S = \partial_x$ 及 $S^2 \partial_S^2 = S\partial_S(S\partial_S) - S\partial_S = \partial_x^2 - \partial_x$，式（6.18）瞬间褪去变系数，化为全空间 $\mathbb{R}$ 上的常系数对流-反应-扩散方程：
   $$\partial_\tau \widetilde{V} = \frac{1}{2}\sigma^2 \partial_x^2 \widetilde{V} + \left(r - \frac{1}{2}\sigma^2\right) \partial_x \widetilde{V} - r \widetilde{V}, \qquad \widetilde{V}(x, 0) = K(e^x - 1)_+$$
   （注意一阶漂移中多出的 $-\frac{1}{2}\sigma^2$ 正是对数凹函数在布朗平方涨落下的曲率漂移修正！）
2. **货币折现与风险中性随流坐标平移**：为了同时消去零阶贴现项 $-r\widetilde{V}$ 与一阶匀速对流项 $+\big(r - \frac{1}{2}\sigma^2\big)\partial_x \widetilde{V}$，只需剥离无风险复利折现因子 $e^{-r\tau}$，并跳上以速度 $-\big(r - \frac{1}{2}\sigma^2\big)$ 匀速滑行的伽利略移动标架（见第 2 章 §2.1 随体输运几何）：令新空间坐标 $y := x + \big(r - \frac{1}{2}\sigma^2\big)\tau$，设
   $$\widetilde{V}(x, \tau) = e^{-r\tau} U\Big(x + \big(r - \tfrac{1}{2}\sigma^2\big)\tau,\ \tau\Big)$$
   求导代入立见一阶导数与零阶项完美对消，$U(y, \tau)$ 严格满足扩散系数为 $\kappa = \frac{1}{2}\sigma^2$ 的**一维标准齐次热方程**：
   $$\partial_\tau U - \frac{1}{2}\sigma^2 \partial_y^2 U = 0, \qquad U(y, 0) = K(e^y - 1)_+$$
3. **高斯热核卷积积分与唯一性闭环**：首先注意初值增长界 $0 \le U(y, 0) \le K e^y \le K e^{\frac{1}{2}y^2 + \frac{1}{2}}$ 远低于二次指数门槛 $e^{a y^2}$，由定理 6.6（Tychonoff 唯一性定理），满足自然线性增长约束 $0 \le V(S, t) \le S$ 的无套利期权价格在全市场上**严格唯一**！直接将 $\kappa = \frac{1}{2}\sigma^2$（即 $4\kappa\tau = 2\sigma^2\tau$）代入高斯热核卷积公式（6.5）：
   $$U(y, \tau) = \frac{K}{\sqrt{2\pi \sigma^2 \tau}} \int_0^{+\infty} \exp\left(-\frac{(y - \xi)^2}{2\sigma^2 \tau}\right) (e^\xi - 1)\,d\xi$$
   作标准正态换元 $z = \frac{y - \xi}{\sigma\sqrt{\tau}}$（当 $\xi$ 从 $0$ 扫至 $+\infty$ 时，$z$ 从上限 $d_2 := \frac{y}{\sigma\sqrt{\tau}}$ 扫至 $-\infty$），将积分拆为两项并在第一项指数上配方 $-\frac{1}{2}z^2 - \sigma\sqrt{\tau}\,z = -\frac{1}{2}(z + \sigma\sqrt{\tau})^2 + \frac{1}{2}\sigma^2\tau$：
   $$U(y, \tau) = \frac{K e^{y + \frac{1}{2}\sigma^2\tau}}{\sqrt{2\pi}} \int_{-\infty}^{d_2} e^{-\frac{1}{2}(z + \sigma\sqrt{\tau})^2}\,dz - \frac{K}{\sqrt{2\pi}} \int_{-\infty}^{d_2} e^{-\frac{1}{2}z^2}\,dz$$
   在第一项积分中平移 $\zeta = z + \sigma\sqrt{\tau}$，积分上限升为 $d_1 := d_2 + \sigma\sqrt{\tau}$；再乘回折现因子 $e^{-r\tau}$，注意到 $e^{-r\tau} \cdot K e^{y + \frac{1}{2}\sigma^2\tau} = K \exp\big(\ln(S/K)\big) = S$，我们便水到渠成地导出了现代金融工程的镇山之宝——**Black–Scholes 期权定价公式**：

$$V(S, t) = S\,\Phi(d_1) - K e^{-r(T - t)}\,\Phi(d_2) \tag{6.19}$$

其中 $\Phi(z) := \frac{1}{\sqrt{2\pi}} \int_{-\infty}^z e^{-\zeta^2 / 2}\,d\zeta$ 为标准正态累积分布函数，两个特征阈值分别为：

$$d_1 = \frac{\ln(S / K) + \left(r + \frac{1}{2}\sigma^2\right)(T - t)}{\sigma\sqrt{T - t}}, \qquad d_2 = d_1 - \sigma\sqrt{T - t} = \frac{\ln(S / K) + \left(r - \frac{1}{2}\sigma^2\right)(T - t)}{\sigma\sqrt{T - t}}$$

求偏导甚至可验证动态对冲比率恰好就是简洁优雅的正态概率 $\Delta_{\text{BS}} = \partial_S V(S, t) = \Phi(d_1) \in (0, 1)$！从显微镜下颤栗的花粉，到傅里叶滚烫的铁环，再到华尔街瞬息万变的期权交易大厅，同一枚高斯热核跨越两个世纪完成了壮丽的数学物理大一统。

![图 6.8：从随机股价到标准热方程——Black–Scholes 期权定价的对数时空拉直变换与光滑价值曲面](./img/fig_6_8.png)

*图 6.8：Black–Scholes 期权定价偏微分方程的几何拉直变换与热核磨光解。(a) 对数价格与风险中性随流坐标变换 $(S, t) \mapsto (y, \tau)$ 将正半轴上的变系数对流扩散算子精确化归为常系数标准热方程 $\partial_\tau U = \frac{1}{2}\sigma^2 \partial_y^2 U$；(b) 到期日具有折角奇点的收益函数 $(S-K)_+$ 经波动率热核向过去折算后瞬时磨光为严格凸的期权价值曲线（上），其斜率给出平滑过渡的动态无风险对冲比率 $\Delta_{\text{BS}} = \Phi(d_1)$（下）。*

---

## 本章小结：物理—几何—分析对照表

本章围绕抛物型偏微分方程的典范——热传导与扩散方程 $\partial_t u - \kappa \Delta u = 0$，构建了从微观离散随机过程到宏观无穷维泛函几何的完整知识闭环。核心脉络浓缩于下表：

| 核心维度 | 物理原型与控制机制 | 几何结构与直观图像 | 核心定理与分析界标 |
| :--- | :--- | :--- | :--- |
| **微观起源与基本解**<br>（`§6.1`） | 悬浮花粉布朗运动、格点对称随机游走、Fourier/Fick 扩散律、Einstein 关系 $\kappa = \frac{k_B T}{6\pi\mu a}$ | 抛物缩放极限 $\Delta x \sim \sqrt{\Delta t}$（轨道处处不可微 $C^{1/2-}$）；标度李群不变轮廓 $\eta = x/\sqrt{\kappa t}$；抛物视野锥 | **高斯热核** $\Gamma(x,t) = (4\pi\kappa t)^{-n/2} e^{-\frac{|x|^2}{4\kappa t}}$；质量归一性与 Chapman–Kolmogorov 卷积半群律 |
| **磨光效应与时间箭头**<br>（`§6.2`） | 淬火金属锯齿温度场瞬时圆滑化、图像高斯模糊 vs 盲去模糊与历史热源反演崩溃 | 频率空间高斯低通滤波器 $e^{-\kappa|\xi|^2 t}$ 瞬时碾碎高频毛刺；逆向乘子 $e^{+\kappa|\xi|^2 t}$ 引爆紫外白噪声 | **定理 6.1**（瞬时 $C^\infty$ 空间实解析磨光与 $L^p\text{–}L^q$ 衰减估计，时间仅 Gevrey-2）；**命题 6.1**（逆向热方程 $H^m$ 不适定）与 Tikhonov 正则化 |
| **因果极值与熵增耗散**<br>（`§6.3`） | 无内源导体无局部热点、未来加热不改写历史、孤立热浴能量衰减与 Boltzmann 热力学熵增 | 剔除开放未来顶盖的**抛物边界** $\partial_p \Omega_T$；倒悬梨形**抛物热球** $E(x_0,t_0;r)$；平坦 $L^2$ vs 概率流形 $(\mathcal{P}_2, W_2)$ 最速下降流 | **定理 6.2 & 6.3**（弱/强极值原理：强极值仅锁定过去 $t \le t_0$！）；**定理 6.4**（$L^2$ 能量与 Boltzmann 负熵耗散率 $=$ 负 Fisher 信息 $-\kappa\mathcal{I}(u)$） |
| **外源叠加、幽灵反例与跨界变换**<br>（`§6.4`） | 连续热源脉冲积累；无穷远超指数振荡热泵击穿全空间；金融衍生品动态 $\Delta$-对冲无套利定价 | 算子半群 $S(t-\tau)$ 历史切片积分；无限传播速度与高斯尾迹拔河、聚焦爆破防火墙 $\Phi(x,t)$；乘法群对数拉直 $x = \ln(S/K)$ | **定理 6.5**（Duhamel 公式）；**Tychonoff 反例**与**定理 6.6**（$|u| \le A e^{a|x|^2}$ 二次指数唯一性精确边界）；**Black–Scholes 公式** |

**通往下游章节的辐射航道**：
- 本章的高斯热核作为光滑逼近 Dirac $\delta_0$ 的典范，将直接开启**第 10 章（`§10.1–§10.3` 广义函数磨光核与缓增分布傅里叶分析）**，并在**第 9 章（`§9.3` 热核迹展开“听音辨鼓”）**中连接谱几何与流形面积周长不变量；
- 在热扩散之上耦合局部化学反应或流体平流，将生长出**第 18 章（反应扩散行波与图灵生物斑图）**、**第 20 章（Navier–Stokes 粘性耗散与边界层）**与**第 21 章（冰水融化 Stefan 自由边界与美式期权障碍问题）**；
- 将线性热算子推广为浸入曲面外蕴曲率或黎曼度量内蕴曲率的几何演化，将引领我们攀登**第 23 章（平均曲率流与 Huisken 逆向热核单调性）**及**第 25 章（Ricci 流、Perelman 共轭热方程熵与庞加莱猜想）**的几何分析巅峰；
- 而本章揭示的布朗标度、Boltzmann 负熵—Fisher 信息耗散与时间反转难题，将在**第 27 章（`§27.3` Wasserstein 概率流形上的 Otto 梯度流）**、**第 29 章（随机偏微分方程与 Feynman–Kac 公式）**及全书收官**第 32 章（生成式 AI 扩散大模型分数场逆向方程）**中奏响现代数学与人工智能的最强音！

---

## 精选分层习题

### 第一梯度：物理建模与解析求解

**习题 6.1（大地四季温度波的地下渗透与百年酒窖的“反季恒温”之谜）**
将地球表层土壤理想化为半无限深均匀介质 $x \in [0, \infty)$（$x$ 为距地表竖直深度），热扩散率为 $\kappa > 0$。地表温度随昼夜或四季作简谐周期变化：$u(0, t) = T_0 + A \cos(\omega t)$（其中 $T_0$ 为年平均气温，$A > 0$ 为年温差振幅，$\omega = \frac{2\pi}{T_{\text{year}}}$ 为角频率），且深层地底温度有界 $\sup_{x > 0, t \in \mathbb{R}} |u(x, t)| < \infty$。
1. 利用复指数拟设 $u(x, t) = T_0 + \operatorname{Re}\big[ W(x) e^{i\omega t} \big]$ 将一维热方程 $\partial_t u = \kappa \partial_x^2 u$ 化为关于复振幅 $W(x)$ 的常微分方程，结合无穷深处有界条件，求得时间周期稳态精确解：
   $$u(x, t) = T_0 + A \exp\left(-\frac{x}{\delta}\right) \cos\left(\omega t - \frac{x}{\delta}\right), \qquad \delta := \sqrt{\frac{2\kappa}{\omega}}$$
2. 阐明特征长度 $\delta$（热穿透趋肤深度）的物理意义。取典型干燥土壤热扩散率 $\kappa \approx 5.0 \times 10^{-7}\,\mathrm{m^2/s}$，分别估算**昼夜温差波**（周期 $24\,\mathrm{h}$）与**四季年温差波**（周期 $365\,\mathrm{d}$）的穿透深度 $\delta$，定量计算在多深的地下酒窖中会出现“酷暑时最凉爽、严冬时最温暖”（相位恰好滞后 $\pi$）且振幅衰减至地表 $e^{-\pi} \approx 4.3\%$ 的绝佳藏酒环境？

> **【思路提示】** 代入后得 $W''(x) = \frac{i\omega}{\kappa} W(x)$。注意复数平方根 $\sqrt{i} = e^{i\pi/4} = \frac{1 + i}{\sqrt{2}}$，故两个特征根为 $\pm \frac{1 + i}{\delta}$；剔除随 $x \to +\infty$ 指数爆炸的 $+\frac{1}{\delta}$ 分支，唯一保留 $W(x) = A e^{-(1+i)x/\delta}$。相位滞后角为 $\Delta\phi(x) = x / \delta$，令 $x_* = \pi \delta = \sqrt{\frac{2\pi^2 \kappa}{\omega}} = \sqrt{\pi \kappa T_{\text{period}}}$，代入年周期 $T_{\text{year}} \approx 3.15 \times 10^7\,\mathrm{s}$ 可算出酒窖反季深度约为 $x_* \approx 4.4\,\mathrm{m}$！

**习题 6.2（半空间冷壁与绝热壁的热核镜像法及布朗粒子首达时 Lévy 分布）**
考察一维半直线 $x \in (0, \infty)$ 上的热方程 $\partial_t u - \kappa \partial_x^2 u = 0\ (t > 0)$，初值为 $u(x, 0) = u_0(x)\ (x > 0)$。
1. 仿照第 5 章 §5.4 静电场镜像电荷法，分别利用奇延拓与偶延拓构造**齐次冷壁（Dirichlet 吸收边界）** $u(0, t) = 0$ 与**完美绝热壁（Neumann 反射边界）** $\partial_x u(0, t) = 0$ 的半空间热核 $G_D(x, y, t)$ 与 $G_N(x, y, t)$，写出各自的积分表示解。
2. 设一粒布朗粒子在 $t = 0$ 时从 $y = x_0 > 0$ 出发，一旦触碰原点冷壁 $x = 0$ 即被瞬间吸收（故时刻 $t$ 仍存活于 $(0, \infty)$ 内的概率为 $P_{\text{surv}}(t) = \int_0^\infty G_D(x, x_0, t)\,dx$）。对 $P_{\text{surv}}(t)$ 求负时间导数 $-\frac{d}{dt} P_{\text{surv}}(t)$（利用热方程转化为原点边界热通量 $\kappa \partial_x G_D(0, x_0, t)$！），导出首次击中边界时刻 $\tau_{\text{hit}}$ 的精确概率密度函数（**Lévy 逆高斯分布**）：
   $$f_{\tau_{\text{hit}}}(t) = \frac{x_0}{\sqrt{4\pi \kappa t^3}} \exp\left(-\frac{x_0^2}{4\kappa t}\right) \quad (t > 0)$$
   并验证 $\int_0^\infty f_{\tau_{\text{hit}}}(t)\,dt = 1$（粒子以概率 $1$ 必在有限时间内撞壁），但期望等待时间 $\mathbb{E}[\tau_{\text{hit}}] = \int_0^\infty t f_{\tau_{\text{hit}}}(t)\,dt = +\infty$！解释这一概率重尾奇观的几何成因。

> **【思路提示】** 奇延拓给出 $G_D(x, y, t) = \Gamma(x - y, t) - \Gamma(x + y, t)$，偶延拓给出 $G_N(x, y, t) = \Gamma(x - y, t) + \Gamma(x + y, t)$。计算存活概率导数：$-\frac{d}{dt}\int_0^\infty G_D(x, x_0, t)\,dx = -\kappa \int_0^\infty \partial_x^2 G_D(x, x_0, t)\,dx = \kappa \partial_x G_D(0, x_0, t) = -2\kappa \partial_x \Gamma(-x_0, t)$，直接求导即得 $t^{-3/2}$ 幂律重尾核。由于粒子可向右侧无穷无尽广阔的 $(0, +\infty)$ 游荡极长时间才折返，大时间尾迹 $t^{-3/2}$ 虽可积但乘以 $t$ 后按 $t^{-1/2}$ 发散！

**习题 6.3（非线性激波与热磨光的精确化合：粘性 Burgers 方程与 Cole–Hopf 变换）**
在第 2 章 §2.3–§2.4 中，无粘 Burgers 方程 $\partial_t u + u \partial_x u = 0$ 会不可避免地发生特征线追尾折叠与梯度爆破；若引入分子粘性扩散系数 $\nu > 0$，则得到流体力学著名的**粘性 Burgers 方程**：
$$\partial_t u + u \partial_x u = \nu \partial_x^2 u, \qquad (x, t) \in \mathbb{R} \times (0, \infty)$$
1. 引入速度势函数 $\phi(x, t) = \int_{-\infty}^x u(y, t)\,dy$（即 $\partial_x \phi = u$），写出 $\phi$ 满足的粘性 Hamilton–Jacobi 方程（假定无穷远处速降消去积分常数）。
2. 施行非线性指数变换（**Cole–Hopf 变换**，1950–1951）：
   $$\psi(x, t) := \exp\left( -\frac{\phi(x, t)}{2\nu} \right) = \exp\left( -\frac{1}{2\nu} \int_{-\infty}^x u(y, t)\,dy \right)$$
   严格证明：只要 $u$ 满足非线性粘性 Burgers 方程，严格正函数 $\psi(x, t) > 0$ 就奇迹般满足**一维线性齐次热方程** $\partial_t \psi = \nu \partial_x^2 \psi$！反之，由线性热核卷积解出 $\psi(x, t) = (\Gamma_\nu(\cdot, t) * \psi_0)(x)$ 后，通过 $u(x, t) = -2\nu \frac{\partial_x \psi(x, t)}{\psi(x, t)}$ 可写出任意光滑有界初值下粘性 Burgers 方程全局光滑唯一解的显式积分公式（彻底阻止有限时间梯度灾变！）。

> **【思路提示】** 对粘性 Burgers 方程从 $-\infty$ 到 $x$ 积分得 $\partial_t \phi + \frac{1}{2}(\partial_x \phi)^2 = \nu \partial_x^2 \phi$。计算 $\partial_t \psi = -\frac{1}{2\nu}\psi \partial_t \phi$ 与 $\partial_x^2 \psi = \psi \big[ -\frac{1}{2\nu}\partial_x^2 \phi + \frac{1}{4\nu^2}(\partial_x \phi)^2 \big]$，观察二次梯度项 $\frac{1}{4\nu}(\partial_x \phi)^2 \psi$ 在 $\partial_t \psi - \nu \partial_x^2 \psi$ 中分毫不差精确抵消！该变换将在第 14 章粘性消失激波极限 $\nu \downarrow 0$（Laplace 最速鞍点近似导出 Hopf–Lax 公式）与第 29 章 §29.3 KPZ 随机界面重整化中发挥决定性威力。

---

### 第二梯度：几何结构与先验估计证明

**习题 6.4（不解方程直读扩散几何：空间矩守恒与均方位移 Einstein 定律）**
设 $u(x, t)$ 为全空间 $\mathbb{R}^n \times [0, \infty)$ 上热方程 $\partial_t u - \kappa \Delta u = 0$ 的非负光滑速降解（对每个 $t \ge 0$，$u(\cdot, t) \in \mathcal{S}(\mathbb{R}^n)$），归一化总质量 $\int_{\mathbb{R}^n} u_0(x)\,dx = 1$。**完全不借助热核显式公式**，仅通过对偏微分方程乘多项式权函数分部积分：
1. 证明零阶总质量矩 $M_0(t) = \int_{\mathbb{R}^n} u(x,t)\,dx$ 与一阶质心位置矢量矩 $\mathbf{M}_1(t) = \int_{\mathbb{R}^n} x u(x,t)\,dx$ 随时间恒定守恒。
2. 计算二阶转动惯量（方差）矩 $V(t) := \int_{\mathbb{R}^n} |x - \mathbf{M}_1(0)|^2 u(x, t)\,dx$ 的时间导数，证明其满足严格线性膨胀律：
   $$\frac{d}{dt} V(t) = 2n\kappa \quad \Longrightarrow \quad V(t) = V(0) + 2n\kappa t$$
   从而对任意形状的初始粒子云给出普适的宏观 Einstein 均方扩散公式！

> **【思路提示】** 不妨平移坐标使初始质心 $\mathbf{M}_1(0) = \mathbf{0}$。乘以 $x_j$ 分部积分两次：$\frac{d}{dt}\int x_j u\,dx = \kappa \int x_j \Delta u\,dx = \kappa \int (\Delta x_j) u\,dx = 0$。乘以 $|x|^2$ 分部积分两次：利用恒等式 $\Delta(|x|^2) = \sum_{i=1}^n \partial_{x_i}^2 (x_i^2) = 2n$，立得 $\frac{d}{dt}\int |x|^2 u\,dx = \kappa \int \Delta(|x|^2) u\,dx = 2n\kappa \int u\,dx = 2n\kappa$！三行分部积分胜过冗长高斯积分。

**习题 6.5（能量对数凸性与逆向热方程的条件稳定性 / 后向唯一延拓定理）**
在 §6.2 命题 6.1 中我们看到，无先验约束的逆向热方程极端不适定。然而物理直觉追问：**如果有两个热演化历史 $u_1, u_2$ 在终末时刻 $t = T$ 的温度场完全重合 $u_1(\cdot, T) \equiv u_2(\cdot, T)$，它们在过去 $t \in [0, T)$ 是否必然完全相同（Backward Uniqueness）？若终态测量误差 $\|u_1(T) - u_2(T)\|_{L^2} \le \delta$ 极小，且已知初态物理总能量不超标 $\|u_1(0) - u_2(0)\|_{L^2} \le M$，能否挽救中间时刻的连续依赖性？**
设 $\Omega \subset \mathbb{R}^n$ 为光滑有界区域，$w \in C^\infty(\bar{\Omega} \times [0, T])$ 满足正向热方程 $\partial_t w - \kappa \Delta w = 0$ 及齐次边界 $w|_{\partial\Omega} = 0$。若 $w$ 不恒为零，则能量 $E(t) := \int_\Omega w(x, t)^2\,dx > 0$。
1. 求 $E(t)$ 的一阶与二阶时间导数，验证 $E'(t) = -2\kappa \int_\Omega |\nabla w|^2\,dx$ 以及 $E''(t) = 4\kappa^2 \int_\Omega (\Delta w)^2\,dx$。
2. 利用分部积分与 Cauchy–Schwarz 不等式证明 $\ln E(t)$ 在 $[0, T]$ 上是**凸函数**（Agmon–Nirenberg 对数凸性法）：
   $$\frac{d^2}{dt^2} \big(\ln E(t)\big) = \frac{E''(t) E(t) - \big(E'(t)\big)^2}{E(t)^2} \ge 0$$
3. 由凸函数弦不等式 $\ln E(t) \le \big(1 - \frac{t}{T}\big)\ln E(0) + \frac{t}{T}\ln E(T)$，导出著名的 **Hadamard 三圆型 Hölder 条件稳定插值估计**：
   $$\|w(\cdot, t)\|_{L^2(\Omega)} \le \|w(\cdot, 0)\|_{L^2(\Omega)}^{1 - \frac{t}{T}}\, \|w(\cdot, T)\|_{L^2(\Omega)}^{\frac{t}{T}}, \qquad \forall t \in (0, T)$$
   说明该式如何一行同时证出**后向唯一延拓性**（$E(T) = 0 \implies E(t) \equiv 0$）以及带先验能量界 $M$ 时中间时刻 $0 < t < T$ 按 $\delta^{t/T}$ 恢复的 Hölder 稳定性！

> **【思路提示】** 计算 $E'(t) = 2\int_\Omega w \partial_t w\,dx = 2\kappa \int_\Omega w \Delta w\,dx = -2\kappa \int_\Omega |\nabla w|^2\,dx$；对 $E'(t)$ 再求导，利用 $\partial_t(\nabla w) = \nabla(\partial_t w)$ 分部积分得 $E''(t) = -4\kappa \int_\Omega \nabla w \cdot \nabla(\partial_t w)\,dx = 4\kappa \int_\Omega (\Delta w)\partial_t w\,dx = 4\kappa^2 \int_\Omega (\Delta w)^2\,dx$。于是分子中 $\big(E'(t)\big)^2 = 4\kappa^2 \big(\int_\Omega w \Delta w\,dx\big)^2 \le 4\kappa^2 \big(\int_\Omega w^2\,dx\big)\big(\int_\Omega (\Delta w)^2\,dx\big) = E(t) E''(t)$，一步柯西不等式直捣黄龙！注意当 $t \downarrow 0^+$ 时 Hölder 指数 $t/T \downarrow 0$，稳定界退化消失，与 §6.2 初值全恢复不适定性完美自洽。

**习题 6.6（几何分析宗师名篇初探：平直空间上的 Li–Yau 抛物梯度估计与 Harnack 不等式）**
1986 年，李伟光（Peter Li）与丘成桐（Shing-Tung Yau）发现了黎曼流形热方程石破天惊的对数凹型梯度估计（成为后来 Hamilton 与 Perelman 研究 Ricci 流的核心分析利器）。让我们在欧氏空间 $\mathbb{R}^n \times (0, T]$ 上亲手证出这颗明珠的平直原型！设 $u(x, t) > 0$ 是热方程 $\partial_t u - \kappa \Delta u = 0$ 的严格正光滑有界解（或具备温和增长控制），令对数温度 $f(x, t) := \ln u(x, t)$。
1. 验证 $f$ 满足非线性粘性 Hamilton–Jacobi 方程：$\partial_t f - \kappa \Delta f = \kappa |\nabla f|^2$（检验高斯热核 $\Gamma(x, t)$ 时，$\Delta \ln \Gamma$ 恰好等于什么？正是 $-\frac{n}{2\kappa t}$！）。
2. 受热核精确等号启发，定义辅助标量函数 $F(x, t) := t \big( |\nabla f|^2 - \frac{1}{\kappa}\partial_t f \big) = -t \Delta f$。对 $F$ 作用抛物算子 $\partial_t - \kappa \Delta$，利用平直 Bochner 恒等式 $\Delta(|\nabla f|^2) = 2|D^2 f|^2 + 2\nabla f \cdot \nabla(\Delta f)$ 及迹不等式 $|D^2 f|^2 \ge \frac{1}{n}(\Delta f)^2$，证明 $F$ 满足带阻尼漂移的微分不等式：
   $$\big(\partial_t - \kappa \Delta\big) F \le 2\kappa \nabla f \cdot \nabla F + \frac{F}{t} - \frac{2\kappa}{n t} F^2 = 2\kappa \nabla f \cdot \nabla F - \frac{2\kappa}{n t} F \left( F - \frac{n}{2\kappa} \right)$$
   由此结合极值原理（注意 $F(x, 0) = 0$）推导出逐点 **Li–Yau 微分 Harnack 不等式**：
   $$\frac{|\nabla u(x, t)|^2}{u(x, t)^2} - \frac{\partial_t u(x, t)}{\kappa u(x, t)} = -\Delta(\ln u)(x, t) \le \frac{n}{2\kappa t}, \qquad \forall (x, t) \in \mathbb{R}^n \times (0, T]$$
3. 对任意满足 $0 < t_1 < t_2 \le T$ 的两点 $(x_1, t_1)$ 与 $(x_2, t_2)$，沿着连接两点的时空直线段 $\gamma(s) = \big(x_1 + \frac{s - t_1}{t_2 - t_1}(x_2 - x_1),\ s\big)\ (s \in [t_1, t_2])$ 对 $\frac{d}{ds} \ln u(\gamma(s))$ 积分，利用二次型极值不等式 $\nabla f \cdot \dot{\gamma} - \kappa |\nabla f|^2 \le \frac{|\dot{\gamma}|^2}{4\kappa}$ 一行积分导出最佳常数**抛物 Harnack 不等式**：
   $$u(x_1, t_1) \le u(x_2, t_2) \left(\frac{t_2}{t_1}\right)^{n/2} \exp\left( \frac{|x_2 - x_1|^2}{4\kappa (t_2 - t_1)} \right)$$
   解释为何抛物 Harnack 不等式**必须等待一段正向延迟时间 $t_2 > t_1$** 才能用后一时刻的值控制前一时刻的值（对比第 5 章 §5.5 椭圆同心球无需时间延迟）！

> **【思路提示】** 第 2 问中直接对 $-\Delta f = \frac{1}{\kappa}\partial_t f - |\nabla f|^2$ 作用 $\partial_t - \kappa\Delta$：利用求导交换可得 $(\partial_t - \kappa\Delta)(-\Delta f) = -\Delta(\kappa|\nabla f|^2) = -2\kappa |D^2 f|^2 - 2\kappa \nabla f \cdot \nabla(\Delta f) \le -\frac{2\kappa}{n}(\Delta f)^2 + \frac{2\kappa}{t}\nabla f \cdot \nabla F$，乘以 $t$ 并加上 $\partial_t t \cdot (-\Delta f) = \frac{F}{t}$ 立得目标不等式！在 $F$ 达到正最大值且超过 $\frac{n}{2\kappa}$ 处，$\nabla F = \mathbf{0},\ \partial_t F \ge 0,\ \Delta F \le 0$，但右端严格 $< 0$ 引发矛盾（无界域可配截断函数严密化）。第 3 问物理直观：假如在 $t_1$ 时刻 $x_2$ 极远处突然投放巨量点热源 $\delta_{x_3}$，同一时刻 $t_1$ 在不同点比值可任意悬殊，必须经过正向时间 $t_2 - t_1 > 0$ 让热量按高斯核扩散抵达 $x_2$，才能建立下界控制！

---

### 第三梯度：数值算法思想与计算探索

**习题 6.7（保结构数值视角：显式抛物刚性枷锁 vs Crank–Nicolson 伪振荡陷阱）**
在均匀空间网格 $x_j = j \Delta x$、时间步 $t_m = m \Delta t$ 上离散一维热方程 $\partial_t u = \kappa \partial_x^2 u$，定义无量纲**抛物网格比** $\mu := \frac{\kappa \Delta t}{(\Delta x)^2}$。记二阶中心差分算子为 $\delta_x^2 U_j^m = U_{j+1}^m - 2 U_j^m + U_{j-1}^m$。
1. **显式前向欧拉格式（FTCS）**：$U_j^{m+1} = U_j^m + \mu \delta_x^2 U_j^m = (1 - 2\mu) U_j^m + \mu (U_{j+1}^m + U_{j-1}^m)$。
   - 从**离散弱极值原理**角度证明：当且仅当 $\mu \le \frac{1}{2}$ 时，右端系数全部非负，构成凸组合（精确等价于 §6.1 带停留概率的随机游走！），从而保证 $\min_k U_k^0 \le U_j^m \le \max_k U_k^0$；
   - 代入离散傅里叶单模 $U_j^m = G(\theta)^m e^{i j \theta}$（相角 $\theta = \xi \Delta x \in [-\pi, \pi]$），求放大因子 $G_{\text{FE}}(\theta) = 1 - 4\mu \sin^2(\theta/2)$，说明一旦违背 $\Delta t \le \frac{(\Delta x)^2}{2\kappa}$（即 $\mu > \frac{1}{2}$），锯齿高频模 $\theta = \pi$ 如何像逆向热方程一样按 $|G(\pi)|^m > 1$ 交替变号指数爆炸！定量感叹抛物刚性（Stiffness）：空间网格加密 $10$ 倍，显式时间步被迫缩减 $100$ 倍（在 $n$ 维空间则为 $\mu \le \frac{1}{2n}$）！
2. **隐式欧拉（BTCS）vs 二阶 Crank–Nicolson（CN）梯形格式**：
   $$U_j^{m+1} - U_j^m = \frac{\mu}{2}\big(\delta_x^2 U_j^{m+1} + \delta_x^2 U_j^m\big)$$
   求出两者的频域放大因子 $G_{\text{BE}}(\theta) = \frac{1}{1 + 4\mu \sin^2(\theta/2)}$ 与 $G_{\text{CN}}(\theta) = \frac{1 - 2\mu \sin^2(\theta/2)}{1 + 2\mu \sin^2(\theta/2)}$。证明两者对**任意大步长 $\mu > 0$** 均无条件 $L^2$ 稳定（$|G(\theta)| \le 1$）；但深刻剖析：当面临不连续方波初值（如金属淬火或数字期权定价）且取大时间步 $\mu \gg 1$ 时，为什么精度更高的二阶 Crank–Nicolson 格式反而在间断点附近激发出剧烈的**非物理正负锯齿伪振荡**（甚至算出负绝对温度！），而一阶隐式欧拉（$L$-稳定且满足离散 M-矩阵极值原理）却能平滑保正？（衔接第 30 章 §30.1 保结构数值分析）。

> **【思路提示】** 聚焦最高奈奎斯特锯齿波模 $\theta = \pi$ 在大网格比 $\mu \gg 1$ 下的渐近行为：真解的高频模满足 $e^{-\kappa (\pi/\Delta x)^2 \Delta t} = e^{-\pi^2 \mu} \approx 0$（一步之内理应彻底磨光清零！）；隐式欧拉满足 $\lim_{\mu\to\infty} G_{\text{BE}}(\pi) = \lim_{\mu\to\infty}\frac{1}{1+4\mu} = 0$（具备 **L-稳定性**，忠实复刻高频瞬时磨光，且系数矩阵 $I - \mu D_2$ 为严格对角占优 M-矩阵，逆矩阵元素全正，严格保正保极值！）；而 Crank–Nicolson 却有 $\lim_{\mu\to\infty} G_{\text{CN}}(\pi) = \lim_{\mu\to\infty}\frac{1 - 2\mu}{1 + 2\mu} = -1$！阶跃初值富含的高频锯齿模不仅完全没有衰减，反而在每一步乘以 $-1$ 来回翻转正负号，酿成持久不散的振铃伪影！工程实战中常采用“前两步半步长隐式欧拉磨平初值奇点 + 后续 Crank–Nicolson 保二阶精度”的 **Rannacher 时间步进策略**完美兼顾两者。

**习题 6.8（计算探索：十维一篮子期权的维数灾难与 Feynman–Kac 蒙特卡洛破局）**
在现代金融衍生品市场中，常见的**算术平均一篮子看涨期权（Basket Call Option）**同时挂钩 $n = 10$ 只具有相关性的科技股价格 $\mathbf{S}_t = (S_{1,t}, \dots, S_{n,t}) \in \mathbb{R}_+^n$，到期收益为 $V(\mathbf{S}, T) = \big(\frac{1}{n}\sum_{i=1}^n S_i - K\big)_+$。在风险中性测度下，对数价格向量 $X_{i, t} = \ln S_{i, t}$ 满足十维常系数相关抛物偏微分方程：
$$\partial_t u + \frac{1}{2} \sum_{i,j=1}^n \Sigma_{ij} \partial_{x_i x_j}^2 u + \sum_{i=1}^n \left(r - \frac{1}{2}\sigma_i^2\right) \partial_{x_i} u - r u = 0, \qquad u(\mathbf{x}, T) = \left(\frac{1}{n}\sum_{i=1}^n e^{x_i} - K\right)_+$$
其中协方差矩阵 $\Sigma_{ij} = \rho_{ij} \sigma_i \sigma_j$ 对称正定。
1. 定量评估若在十维超立方体网格上每维仅取 $100$ 个节点求解上述 PDE，所需的双精度内存字节数（体会第 31 章 §31.1 的**维数灾难 Curse of Dimensionality**）。
2. 利用协方差矩阵的 Cholesky 下三角分解 $\Sigma = L L^\top$，证明该十维抛物 PDE 在 $(\mathbf{x}_0, 0)$ 处的唯一解精确等于多维高斯热核期望（Feynman–Kac 表示）：
   $$u(\mathbf{x}_0, 0) = e^{-r T}\, \mathbb{E}_{\mathbf{Z} \sim \mathcal{N}(\mathbf{0}, I_n)} \left[ \left( \frac{1}{n} \sum_{i=1}^n S_{i,0} \exp\!\Big( (r - \tfrac{1}{2}\sigma_i^2)T + \sqrt{T}\,(L \mathbf{Z})_i \Big) - K \right)_+ \right]$$
3. 编写一段矢量化 NumPy 脚本（设置参数 $n = 10,\ S_{i,0} = 100,\ K = 100,\ r = 0.05,\ \sigma_i = 0.25,\ T = 1.0$，两两相关系数 $\rho_{ij} = 0.5\ (i\neq j)$），实现标准蒙特卡洛采样与**对偶变量方差缩减法（Antithetic Variates：将每组随机向量 $\mathbf{Z}$ 与对称反向向量 $-\mathbf{Z}$ 成对平均，一阶抵消奇对称噪声！）**，测试样本数 $M \in \{10^3, 10^4, 10^5, 10^6\}$ 下的标准误收敛阶 $O(M^{-1/2})$ 及方差缩减倍率。

> **【思路提示】** 十维网格总节点数为 $100^{10} = 10^{20}$，仅存一个双精度数组就需 $8 \times 10^{20}\,\text{Bytes} \approx 8 \times 10^8\,\text{TB}$，远超全人类存储总和！而利用线性变换 $\mathbf{Y} = L\mathbf{Z}$ 将标准正态热核推前为协方差 $\Sigma$ 的多维高斯热核（算子 $\sum \Sigma_{ij}\partial_{i j}^2$ 在基底变换 $\mathbf{x} = L\tilde{\mathbf{x}}$ 下化为标准拉普拉斯 $\Delta_{\tilde{\mathbf{x}}}$！），蒙特卡洛估计量的中心极限定理方差仅取决于被积函数自身的方差 $\operatorname{Var}(g(\mathbf{Z})) / M$，收敛速率 $M^{-1/2}$ **与空间维数 $n$ 完全脱钩**！对偶变量 $\frac{1}{2}[g(\mathbf{Z}) + g(-\mathbf{Z})]$ 由于单调增收益函数在 $\mathbf{Z}$ 与 $-\mathbf{Z}$ 下呈强负相关 $\operatorname{Cov}(g(\mathbf{Z}), g(-\mathbf{Z})) < 0$，通常无需额外矩阵分解即可将方差直接砍掉 $70\%\text{–}85\%$。
