# 第 24 章：共形几何、Yamabe 问题与 Monge–Ampère 完全非线性几何方程

在第 22 章与第 23 章中，我们研究的对象是浸入在平坦欧氏空间 $\mathbb{R}^{n+1}$ 中的肥皂膜极小曲面与按平均曲率演化的运动超曲面——在那里，曲面的弯曲依赖于外部背景空间的参照，属于**外蕴几何（Extrinsic Geometry）**的范畴。从本章开始，我们将迈出一场向微分几何心脏地带进发的伟大跨越：一方面，让外部容器彻底隐退，把黎曼度量张量 $g_{ij}(x)$ 本身推上偏微分方程的未知数席位，追问如何通过局部伸缩空间标尺把崎岖流形的**内蕴曲率（Intrinsic Curvature）**熨平为常数；另一方面，直面二阶偏微分算子中最桀骜不驯的终极形态——当二阶偏导数不再线性相加，而是全部乘进一个 $n \times n$ 行列式时，几何与物理将如何重新定义椭圆性与弱解。

表面上看，天体物理中的黑洞时空初值构造、纯粹数学中的流形制服化定理，与现代汽车矩阵式 LED 前照灯及极紫外光刻机的非球面透镜切削工艺风马牛不相及；但在偏微分方程的X光透视下，它们共享着同一条“用椭圆方程重塑空间度量与面积映射”的几何脊梁：

1. **二维闭曲面的共形制服化与 Gauss–Bonnet 拓扑铁律（`§24.1`）**：为什么航海家墨卡托（Mercator）能画出一张保持所有航向夹角不变的世界地图，却不得不把格陵兰岛放大到与非洲一样大？在紧致二维黎曼曲面 $(\Sigma, g)$ 上按 $\tilde{g} = e^{2u} g$ 局部缩放标尺时，高斯曲率遵循优美的半线性椭圆方程 $-\Delta_g u + K_g = K_{\tilde{g}} e^{2u}$。对其积分瞬间撞上 **Gauss–Bonnet 拓扑守恒律 $\int_\Sigma K_{\tilde{g}}\,dA_{\tilde{g}} = 2\pi\chi(\Sigma)$**！我们将看到，常负曲率情形（亏格 $\mathfrak{g} \ge 2$）因非线性项符号优良而化为严格凸变分坦途；而正曲率球面 $(S^2, g_0)$ 却踩在 Moser–Trudinger 指数可积不等式的刀锋上，受制于 6 维非紧 Möbius 共形变换群驱动的气泡浓缩与 **Kazdan–Warner 恒等式阻碍**。
2. **高维 Yamabe 临界悬崖与广义相对论正质量定理的跨界救援（`§24.2`）**：在维数 $n \ge 3$ 的闭流形上（如广义相对论双黑洞并合初始类空超曲面的 Lichnerowicz 约束方程），巧妙选取共形幂次 $\tilde{g} = u^{\frac{4}{n-2}}g\ (u > 0)$ 能够奇迹般消去一阶梯度平方项，导出纯幂次 **Yamabe 方程**。然而右端非线性幂指数 $\frac{n+2}{n-2} = 2^* - 1$ 分毫不差踩在第 11 章 §11.4 Rellich 紧性刚刚破裂的 **Sobolev 临界红线**上！我们将完整重现 Yamabe（1960）因忽略局部尖峰气泡漏洞而功亏一篑、Trudinger（1968）与 Aubin（1976）借外尔曲率张量在 $n \ge 6$ 压低全局能量阈值、最终由 Richard Schoen（1984）将格林函数渐近展开解读为渐近平坦引力时空并动用**广义相对论正质量定理**一剑封喉的百年数学史诗。
3. **完全非线性椭圆之王 Monge–Ampère 方程与 Alexandrov 几何弱解（`§24.3`）**：当超曲面 $z = u(x)$ 指定高斯曲率时，控制方程跃升为完全非线性 **Monge–Ampère 方程 $\det(D^2 u) = f(x, u, \nabla u)$**。其主象征线性化矩阵正是 Hessian 的余子式矩阵 $\operatorname{cof}(D^2 u)$——它并**不是无条件椭圆的**，唯有限制在**严格凸函数锥 $\{D^2 u > 0\}$** 上才正定椭圆，一旦踏入马鞍面便瞬间异化为双曲波动方程！针对折角圆锥顶点处二阶导数完全失效的困境，我们将引入 A. D. Alexandrov 天才的**次微分法映射（Subdifferential）面积推前测度 $\mu_u(E) = |\partial u(E)|$**，无需一次求导便精确捕获圆锥尖点的曲率 $\delta_0$，并用平行超平面推升几何给出 Alexandrov 极值原理的透明证明。
4. **现代自由曲面定制光斑光学与 Caffarelli 仿射不变正则性（`§24.4`）**：如何设计一块光滑自由曲面透镜，将均匀 LED 光束无损折射投射到屏幕上拼出一幅清晰的几何徽标？斯涅尔折射定律配能量守恒将其精确化归为**带自然传输边界条件的 Monge–Ampère 方程 $I_2(\nabla u)\det(D^2 u) = I_1$**！我们将剖析非紧仿射群 $\operatorname{SL}(n,\mathbb{R})$ 引发的 **Pogorelov 柱状折痕奇点反例**，领略菲尔兹/阿贝尔奖级宗师 Luis Caffarelli 如何用 **John 椭球引理**对扁平水平截面做仿射重归一化，重建 $C^{1,\gamma}$ 与 $C^{2,\gamma}$ 内部光滑性，最后亲手编写 Legendre 对偶半离散优化与三维斯涅尔光线追踪算法，让定制光斑在计算接收屏上真实浮现。

---

## 24.1 二维曲面的制服化（Uniformization）：高斯曲率方程与 Gauss–Bonnet 拓扑铁律

### 24.1.1 物理现场与几何发问：从墨卡托航海海图到共形度量的曲率雕刻

1569 年，弗兰德斯制图学家墨卡托（Gerardus Mercator）为了帮助远洋水手在平坦羊皮纸上用直尺画出恒向航线，发明了人类历史上最著名的地图投影——**墨卡托共形投影**。水手们惊喜地发现，海图上任意两条航线的夹角与真实地球球面上的夹角分毫不差（**保角性 / 共形性 Conformality**）；但代价是高纬度地区的局部比例尺被剧烈拉长：在赤道附近实际面积仅为非洲十四分之一的格陵兰岛，在海图上竟然膨胀得与整个非洲大陆旗鼓相当，而在南北两极处比例尺更发散至无穷大！

为什么自高斯（C. F. Gauss, 1827 *Theorema Egregium*“绝妙定理”）以来，没有任何制图师能够画出一张既保持角度又保持局部距离不变（等距同构）的世界地图？反过来问一个更宏大的几何偏微分方程问题：**给定任意一张凹凸不平、像土豆或多孔面包圈一样弯曲的二维紧致无边光滑流形 $(\Sigma, g)$，我们能否只允许在每一点各向同性地放大或缩小局部标尺（即保持所有切向量夹角不变的共形变换），把整张曲面的高斯曲率彻底熨平为一个处处相等的常数？**

让我们把这个制图学操作写成精确的微分几何方程。在二维黎曼流形 $(\Sigma, g)$ 上，所谓**共形度量变形（Conformal Metric Deformation）**，是指用一个处处严格正的光滑缩放因子乘以原度量张量。由于缩放因子恒正，将其写为指数形式最为自然：

$$\tilde{g} = e^{2u} g, \qquad u \in C^\infty(\Sigma) \tag{24.1}$$

在这一变换下，切空间 $T_p\Sigma$ 中任意两个非零切向量 $X, Y$ 的夹角余弦 $\frac{\tilde{g}(X,Y)}{\sqrt{\tilde{g}(X,X)\tilde{g}(Y,Y)}} = \frac{g(X,Y)}{\sqrt{g(X,X)g(Y,Y)}}$ 严格不变；无穷小线元长度按 $ds_{\tilde{g}} = e^{u} ds_g$ 伸缩；而二维面积元 $dA_g = \sqrt{|g|}\,dx_1\wedge dx_2$ 则因 $\det(\tilde{g}_{ij}) = \det(e^{2u} g_{ij}) = e^{4u}\det(g_{ij})$ 按指数规律缩放：

$$dA_{\tilde{g}} = e^{2u}\, dA_g \tag{24.2}$$

新度量 $\tilde{g}$ 的高斯曲率 $K_{\tilde{g}}$ 与原度量高斯曲率 $K_g$ 及对数标尺场 $u(x)$ 之间服从什么偏微分方程？回忆第 4 章 §4.3 与第 5 章 §5.1 的二维复分析桥梁：在任意二维黎曼曲面的每一点邻域内，总存在局部**等温坐标系（Isothermal Coordinates）** $(x_1, x_2)$，使得原度量本身局部表为欧氏度量的共形倍数：

$$g = e^{2\varphi(x_1, x_2)}\big(dx_1^2 + dx_2^2\big)$$

根据全书全局符号契约，Laplace–Beltrami 算子 $\Delta_g w = \frac{1}{\sqrt{|g|}}\partial_{x_i}\big(\sqrt{|g|}g^{ij}\partial_{x_j} w\big)$ 在此等温坐标下因 $\sqrt{|g|} = e^{2\varphi}$ 与 $g^{ij} = e^{-2\varphi}\delta^{ij}$ 相乘恰好抵消内部权重：

$$\Delta_g w = \frac{1}{e^{2\varphi}}\sum_{i=1}^2 \partial_{x_i}\big(e^{2\varphi}\cdot e^{-2\varphi}\partial_{x_i} w\big) = e^{-2\varphi}\Delta w \tag{24.3}$$

其中 $\Delta = \partial_{x_1}^2 + \partial_{x_2}^2$ 是标准二维欧氏拉普拉斯算子！（顺带揭示了一个唯有二维空间 $n=2$ 才享有的几何特权：二维 Dirichlet 能量 $\int |\nabla_g w|_g^2\,dA_g = \int e^{-2\varphi}|\nabla w|^2 \cdot e^{2\varphi}\,dx = \int |\nabla w|^2\,dx$ 是**精确共形不变的**，这正是第 22 章 §22.4 调和映照气泡在二维涌现的根源！）在等温坐标下直接计算 Christoffel 符号与黎曼曲率张量，经典高斯公式给出原度量的高斯曲率为

$$K_g = -e^{-2\varphi}\Delta \varphi \tag{24.4}$$

现在叠加上共形变形 $\tilde{g} = e^{2u} g = e^{2(\varphi + u)}(dx_1^2 + dx_2^2)$！同一个坐标 $(x_1, x_2)$ 对新度量 $\tilde{g}$ 依然是等温坐标，只需将式（24.4）中的 $\varphi$ 替换为 $\varphi + u$，立得

$$K_{\tilde{g}} = -e^{-2(\varphi + u)}\Delta(\varphi + u) = e^{-2u}\Big(-e^{-2\varphi}\Delta u - e^{-2\varphi}\Delta\varphi\Big) = e^{-2u}\big(-\Delta_g u + K_g\big)$$

将 $e^{2u}$ 乘到右端，局部等温坐标的辅助函数 $\varphi$ 彻底隐去，化为一个在整张流形 $\Sigma$ 上内在良定的全局**二维共形高斯曲率方程（Gaussian Curvature Equation）**：

$$-\Delta_g u + K_g = K_{\tilde{g}}\, e^{2u} \tag{24.5}$$

> **【物理洞察：墨卡托海图不可等距性的三行 PDE 判决】**
> 假如有人声称把半径为 $1$ 的标准地球球面 $S^2$（$K_g \equiv +1$）的一块开区域**等距地**平铺到了平坦海图（$K_{\tilde{g}} \equiv 0$）上，那就意味着缩放因子恒为 $1$（即 $u \equiv 0$）且同时满足式（24.5）：$-\Delta_g(0) + 1 = 0 \cdot e^0 \implies 1 = 0$，当场荒谬绝伦！退一步允许比例尺变化（$u \not\equiv 0$，如墨卡托投影），令 $K_{\tilde{g}} = 0$，则比例尺对数 $u$ 被迫服从泊松方程 $-\Delta_g u = -1$。但在紧致无边的完整地球球面 $S^2$ 上对 $-\Delta_g u = -1$ 积分，左端散度积分为 $0$，右端却为 $-4\pi \neq 0$——因此哪怕只要求保角，整颗地球也绝无可能无奇点地展平在一张有限比例尺的海图上，两极比例尺 $e^u \to +\infty$ 的爆破正是拓扑对制图师下达的终审裁决！

---

### 24.1.2 Gauss–Bonnet 拓扑铁律与三类常曲率宇宙的分流

既然整颗球面铺不平，那么一张给定的紧致连通无边可定向二维曲面 $(\Sigma, g)$（拓扑上完全由它的“洞的个数”即**亏格 $\mathfrak{g} \in \{0, 1, 2, \dots\}$** 唯一分类，欧拉示性数为 $\chi(\Sigma) = 2 - 2\mathfrak{g}$），究竟允许被共形熨平为哪种常高斯曲率 $K_{\tilde{g}} \equiv \kappa_0 \in \mathbb{R}$？

对高斯曲率方程（24.5）在闭曲面 $\Sigma$ 上关于原面积元 $dA_g$ 积分。由于无边闭流形上散度项积分为零（$\int_\Sigma \Delta_g u\,dA_g = 0$），结合面积元变换律 $e^{2u}\,dA_g = dA_{\tilde{g}}$，我们不费吹灰之力便看出**总曲率积分是一个绝对的共形不变量**，并由著名的 **Gauss–Bonnet 定理**直接锁死在拓扑示性数上：

$$\int_\Sigma K_{\tilde{g}}\,dA_{\tilde{g}} = \int_\Sigma K_{\tilde{g}} e^{2u}\,dA_g = \int_\Sigma \big(-\Delta_g u + K_g\big)\,dA_g = \int_\Sigma K_g\,dA_g = 2\pi \chi(\Sigma) = 4\pi(1 - \mathfrak{g}) \tag{24.6}$$

若要求新度量具有常高斯曲率 $K_{\tilde{g}} \equiv \kappa_0$，则式（24.6）化为 $\kappa_0 \operatorname{Area}_{\tilde{g}}(\Sigma) = 2\pi\chi(\Sigma)$。由于总面积 $\operatorname{Area}_{\tilde{g}}(\Sigma) = \int_\Sigma e^{2u}\,dA_g > 0$，常数曲率 $\kappa_0$ 的正负号被曲面的拓扑亏格铁腕裁定为**三大平行宇宙**（庞加莱–克贝单值化定理 Poincaré–Koebe Uniformization Theorem 的微分几何化身）：

1. **平坦宇宙（亏格 $\mathfrak{g} = 1$，环面 $\mathbb{T}^2$，$\chi(\Sigma) = 0$）**：必有 $\kappa_0 = 0$！此时式（24.5）彻底退化为**线性**泊松方程
   $$-\Delta_g u = -K_g \tag{24.7}$$
   根据第 12 章 §12.4（Fredholm 择一性与闭流形/纯 Neumann 可解判据），算子 $-\Delta_g$ 的零空间仅含常数函数，方程（24.7）有解当且仅当右端项与常数正交：$\int_\Sigma (-K_g)\,dA_g = 0$——而 Gauss–Bonnet 公式 $\int_\Sigma K_g\,dA_g = 2\pi \chi(\mathbb{T}^2) = 0$ **天然保证了该正交相容条件恒成立**！再由第 13 章 §13.1–§13.2 的椭圆正则性阶梯，立即得出：任何奇形怪状的甜甜圈度量（其在外侧呈正曲率凸面、内圈呈负曲率马鞍面），都存在唯一（差一个整体缩放常数）光滑共形因子 $e^{2u}$，将其外凸与内凹完美拉平为处处曲率为零的平坦度量！
2. **双曲宇宙（高亏格多孔曲面 $\mathfrak{g} \ge 2$，$\chi(\Sigma) = 2 - 2\mathfrak{g} < 0$）**：必有 $\kappa_0 < 0$（不妨经整体常数缩放归一化取 $K_{\tilde{g}} \equiv -1$），方程化为非线性指数恢复型椭圆 PDE：
   $$-\Delta_g u + e^{2u} = -K_g \tag{24.8}$$
3. **球面宇宙（亏格 $\mathfrak{g} = 0$，拓扑球面 $S^2$，$\chi(\Sigma) = 2 > 0$）**：必有 $\kappa_0 > 0$（归一化取 $K_{\tilde{g}} \equiv +1$），方程化为非线性指数聚焦型椭圆 PDE：
   $$-\Delta_g u + K_g = e^{2u} \tag{24.9}$$

请仔细凝视方程（24.8）与方程（24.9）中指数项 $e^{2u}$ 前方那个看似微不足道的**正负号反转**！在偏微分方程的世界里，这个符号差异犹如天堂与悬崖之别：在双曲方程（24.8）中，$+e^{2u}$ 与椭圆主部 $-\Delta_g u$ 同号（如同将粒子束缚在越拉越紧的指数弹簧碗底，变分泛函严格凸）；而在球面方程（24.9）中，移到左端的 $-e^{2u}$ 与 $-\Delta_g u$ 异号（如同自引力坍缩对抗动能扩散，变分泛函向 $-\infty$ 敞开缺口）。接下来两小节，我们将亲历这两种截然相反的分析命运。

---

### 24.1.3 常负曲率（$\chi(\Sigma) < 0$）的严格凸变分坦途

让我们首先用第 11 章与第 12 章建立的现代变分直接法，给出高亏格闭曲面常负曲率制服化定理一个干净利落、完全自包含的严格证明（历史上由 Melvyn Berger 于 1971 年首次用纯 PDE 变分法证出，绕开了经典复分析万有覆盖空间与 Fuchs 群的繁复构造）。

**定理 24.1（高亏格闭曲面的常负曲率共形制服化定理）** 设 $(\Sigma, g)$ 是欧拉示性数 $\chi(\Sigma) < 0$（即亏格 $\mathfrak{g} \ge 2$）的紧致连通无边光滑二维黎曼流形。则在 $\Sigma$ 上存在**唯一**的光滑函数 $u \in C^\infty(\Sigma)$ 满足常负曲率方程（24.8），使得共形度量 $\tilde{g} = e^{2u} g$ 在 $\Sigma$ 上处处具有常高斯曲率 $K_{\tilde{g}} \equiv -1$，且总面积恒等于 $\operatorname{Area}_{\tilde{g}}(\Sigma) = 2\pi|\chi(\Sigma)| = 4\pi(\mathfrak{g} - 1)$。

**【证明几何策略 / 标度与凸性直觉】**
方程 $-\Delta_g u + e^{2u} + K_g = 0$ 是无穷维 Sobolev 空间 $H^1(\Sigma)$ 上能量泛函

$$\mathcal{J}_-[u] := \int_\Sigma \left( \frac{1}{2}|\nabla_g u|_g^2 + K_g u + \frac{1}{2}e^{2u} \right) dA_g \tag{24.10}$$

的欧拉–拉格朗日驻点方程。有两个关键几何问题需要攻克：
第一，指数函数 $e^{2u}$ 增长快于任何多项式，在二维空间 $n = 2$ 中 $H^1(\Sigma)$ **并不嵌入 $L^\infty(\Sigma)$**（第 11 章 §11.1 双对数无界尖刺反例），泛函 $\mathcal{J}_-[u]$ 在 $H^1(\Sigma)$ 上 überhaupt 是否有限良定？救星正是第 11 章 §11.2 处于临界分水岭 $p = n = 2$ 上的 **Moser–Trudinger 指数可积定理**：对任意 $w \in H^1(\Sigma)$，都有 $e^{2w} \in L^1(\Sigma)$（事实上对任意实数 $\beta \in \mathbb{R}$ 均有 $\int_\Sigma e^{\beta w}\,dA_g \le C(\Sigma,g) \exp\big(C' \beta^2 \|\nabla_g w\|_{L^2}^2 + \beta \bar{w}\big) < \infty$）！
第二，如何保证极小化序列不会整体向 $+\infty$ 或 $-\infty$ 滑脱（即强制性 Coercivity）？把 $u$ 拆分为空间平均值 $\bar{u} := \frac{1}{A_0}\int_\Sigma u\,dA_g$（记 $A_0 = \operatorname{Area}_g(\Sigma)$）与零均值振荡部 $v := u - \bar{u}$。振荡部 $v$ 由 Poincaré 不等式被梯度能 $\frac{1}{2}\|\nabla_g v\|_{L^2}^2$ 牢牢锁死；而平均值 $\bar{u} \in \mathbb{R}$ 所感受到的有效势能恰为 $\big(\int_\Sigma K_g\,dA_g\big)\bar{u} + \frac{1}{2}e^{2\bar{u}}\int_\Sigma e^{2v}\,dA_g$！请注意拓扑示性数 $\int_\Sigma K_g\,dA_g = 2\pi\chi(\Sigma) = -2\pi|\chi(\Sigma)| < 0$ 的神来之笔：**当 $\bar{u} \to -\infty$ 时，负斜率线性项 $-2\pi|\chi(\Sigma)|\bar{u} \to +\infty$ 筑起左壁；当 $\bar{u} \to +\infty$ 时，由 Jensen 不等式保底的正指数项 $\frac{1}{2}A_0 e^{2\bar{u}} \to +\infty$ 筑起陡峭右壁！** 左右两道铁壁将能量地形合围成一只完美的严格凸大碗，存在性与唯一性一举兼得！

**证明** 分四步推进：

**第一步：良定性与 $H^1(\Sigma)$ 强制性下界。**
由二维紧流形上的 Moser–Trudinger 不等式（第 11 章 §11.2），对任意 $u \in H^1(\Sigma)$ 均有 $e^{2u} \in L^1(\Sigma)$，故 $\mathcal{J}_- : H^1(\Sigma) \to \mathbb{R}$ 处处有限。记 $A_0 = \operatorname{Area}_g(\Sigma) > 0$，将任意 $u \in H^1(\Sigma)$ 正交分解为 $u = \bar{u} + v$，其中 $\bar{u} = \frac{1}{A_0}\int_\Sigma u\,dA_g \in \mathbb{R}$，$\int_\Sigma v\,dA_g = 0$。
一方面，由闭流形零均值子空间上的 Poincaré 不等式（第 11 章 §11.4，最佳常数由第一非零特征值 $\lambda_1(\Sigma, g) > 0$ 给出），有 $\|v\|_{L^2(\Sigma)}^2 \le \lambda_1^{-1}\|\nabla_g v\|_{L^2(\Sigma)}^2 = \lambda_1^{-1}\|\nabla_g u\|_{L^2(\Sigma)}^2$。利用带小参数 $\varepsilon = \frac{\lambda_1}{4}$ 的 Cauchy–Schwarz 不等式处理线性曲率交叉项：

$$\begin{aligned}
\int_\Sigma K_g u\,dA_g &= \bar{u}\int_\Sigma K_g\,dA_g + \int_\Sigma K_g v\,dA_g \\
&\ge 2\pi\chi(\Sigma)\,\bar{u} - \frac{\|K_g\|_{L^2}^2}{\lambda_1} - \frac{\lambda_1}{4}\|v\|_{L^2(\Sigma)}^2 \ge -2\pi|\chi(\Sigma)|\,\bar{u} - \frac{1}{4}\|\nabla_g u\|_{L^2(\Sigma)}^2 - C_1
\end{aligned}$$

另一方面，由于实指数函数 $t \mapsto e^{2t}$ 严格凸且 $\frac{1}{A_0}\int_\Sigma v\,dA_g = 0$，对概率测度 $\frac{dA_g}{A_0}$ 应用 Jensen 不等式立得 $\frac{1}{A_0}\int_\Sigma e^{2v}\,dA_g \ge e^{0} = 1$，从而

$$\frac{1}{2}\int_\Sigma e^{2u}\,dA_g = \frac{1}{2}e^{2\bar{u}}\int_\Sigma e^{2v}\,dA_g \ge \frac{A_0}{2}e^{2\bar{u}}$$

将两式合并代回式（24.10），得到全局强制估计：

$$\mathcal{J}_-[u] \ge \frac{1}{4}\|\nabla_g u\|_{L^2(\Sigma)}^2 + \Big(\frac{A_0}{2}e^{2\bar{u}} - 2\pi|\chi(\Sigma)|\,\bar{u}\Big) - C_1 \tag{24.11}$$

考察一维实函数 $\psi(s) := \frac{A_0}{2}e^{2s} - 2\pi|\chi(\Sigma)|s$：因 $|\chi(\Sigma)| > 0$ 且 $A_0 > 0$，当 $s \to -\infty$ 和 $s \to +\infty$ 时均有 $\psi(s) \to +\infty$（事实上 $\psi$ 在唯一驻点 $s_* = \frac{1}{2}\ln\frac{2\pi|\chi(\Sigma)|}{A_0}$ 取全局最小值，且 $\psi(s) \ge c_0 |s| - C_2$）。结合 $\|u\|_{H^1(\Sigma)}^2 = A_0 |\bar{u}|^2 + \|v\|_{L^2}^2 + \|\nabla_g u\|_{L^2}^2 \le A_0 |\bar{u}|^2 + (1 + \lambda_1^{-1})\|\nabla_g u\|_{L^2}^2$，式（24.11）严格保证了 $\mathcal{J}_-$ 在 $H^1(\Sigma)$ 上有有限下确界 $m_0 := \inf_{H^1(\Sigma)} \mathcal{J}_- > -\infty$，且任何极小化序列 $\{u_k\}$ 必在 $H^1(\Sigma)$ 中一致有界：$\|u_k\|_{H^1(\Sigma)} \le M$！

**第二步：弱收敛与严格凸下半连续性证出极小元存在唯一。**
由 Hilbert 空间 $H^1(\Sigma)$ 的自反弱紧性与 Rellich–Kondrachov 紧嵌入（第 11 章 §11.4），抽取子列（仍记为 $u_k$）使得 $u_k \rightharpoonup u_*$ 弱收敛于 $H^1(\Sigma)$、$u_k \to u_*$ 强收敛于 $L^2(\Sigma)$ 且在 $\Sigma$ 上几乎处处逐点收敛 $u_k(x) \to u_*(x)$。于是：
- 梯度平方范数在弱收敛下满足下半连续性：$\int_\Sigma |\nabla_g u_*|_g^2\,dA_g \le \liminf_{k\to\infty} \int_\Sigma |\nabla_g u_k|_g^2\,dA_g$；
- 线性项由 $L^2$ 强收敛直接通过极限：$\int_\Sigma K_g u_k\,dA_g \to \int_\Sigma K_g u_*\,dA_g$；
- 非负指数项 $\frac{1}{2}e^{2u_k} > 0$ 由几乎处处收敛与 **Fatou 引理**立即给出（甚至无需动用高阶一致可积性！）：
  $$\int_\Sigma \frac{1}{2}e^{2u_*}\,dA_g \le \liminf_{k\to\infty} \int_\Sigma \frac{1}{2}e^{2u_k}\,dA_g$$

三项相加得 $\mathcal{J}_-[u_*] \le \liminf_{k\to\infty} \mathcal{J}_-[u_k] = m_0$，故 $u_* \in H^1(\Sigma)$ 取到全局极小值！至于**唯一性**：对任意两个不同的弱解 $u_1 \not\equiv u_2 \in H^1(\Sigma)$，做差并乘以测试函数 $(u_1 - u_2)$ 分部积分（或直接考察泛函二阶导数），利用严格单调性 $(e^{2u_1} - e^{2u_2})(u_1 - u_2) > 0\ (\forall u_1 \neq u_2)$：

$$\int_\Sigma |\nabla_g(u_1 - u_2)|_g^2\,dA_g + \int_\Sigma \big(e^{2u_1} - e^{2u_2}\big)(u_1 - u_2)\,dA_g = 0$$

两项皆非负，迫使 $\nabla_g(u_1 - u_2) \equiv 0$ 且 $e^{2u_1} \equiv e^{2u_2}$，即 $u_1 \equiv u_2$！

**第三步：Moser–Trudinger 自举攀升至 $C^\infty(\Sigma)$。**
由于对一切 $p < \infty$，Moser–Trudinger 不等式保证对任意微扰方向 $\varphi \in C^\infty(\Sigma)$ 均有 $e^{2u_*} \in L^p(\Sigma)$（因 $(e^{2u_*})^p = e^{2p u_*} \in L^1(\Sigma)$！），控制收敛定理允许在极小点 $u_*$ 处计算一阶变分 $\left.\frac{d}{dt}\right|_{t=0}\mathcal{J}_-[u_* + t\varphi] = 0$，证出 $u_*$ 是方程 $-\Delta_g u_* = -K_g - e^{2u_*}$ 的弱解。既然右端源项 $-K_g - e^{2u_*} \in L^p(\Sigma)\ (\forall 1 < p < \infty)$，调用第 13 章 §13.2 的 Calderón–Zygmund $L^p$ 估计（取 $p > 2$）立得 $u_* \in W^{2,p}(\Sigma) \hookrightarrow C^{1,\gamma}(\Sigma)$，进而源项 $-K_g - e^{2u_*} \in C^{1,\gamma}(\Sigma)$；再启动 Schauder $C^{2,\gamma}$ 自举阶梯逐级攀升，即得 $u_* \in C^\infty(\Sigma)$。$\blacksquare$

---

### 24.1.4 球面正曲率陷阱：Möbius 非紧对称群、Moser–Trudinger 临界不等式与 Kazdan–Warner 阻碍

现在，让我们转身踏入 $\chi(\Sigma) = 2 > 0$ 的**球面正曲率雷区**。在标准圆球面 $(S^2, g_0)$（半径为 $1$，$K_{g_0} \equiv 1$，总面积 $\operatorname{Area}_{g_0}(S^2) = 4\pi$）上，更一般地提出著名的 **Nirenberg 指定高斯曲率问题（Nirenberg Problem）**：给定球面上一个光滑函数 $K(x) \in C^\infty(S^2)$（满足 $\max_{S^2} K > 0$），何时存在共形度量 $\tilde{g} = e^{2u} g_0$ 使其高斯曲率恰好等于 $K(x)$，即求解

$$-\Delta_{g_0} u + 1 = K(x)\, e^{2u} \qquad \text{于 } S^2 \tag{24.12}$$

哪怕退回最简单的常正曲率情形 $K(x) \equiv 1$（此时平凡解 $u \equiv 0$ 显然存在），如果我们试图模仿定理 24.1 通过极小化变分泛函去寻找解，就会立即遭遇一场惊心动魄的**对称性滑脱危机**！

在总面积归一化约束 $\int_{S^2} K(x) e^{2u}\,dA_{g_0} = 4\pi$ 下，方程（24.12）对应的标度不变变分泛函为

$$\mathcal{J}_K[u] := \frac{1}{2}\int_{S^2} |\nabla_{g_0} u|_{g_0}^2\,dA_{g_0} + \int_{S^2} u\,dA_{g_0} - 2\pi \ln\left(\frac{1}{4\pi}\int_{S^2} K(x) e^{2u}\,dA_{g_0}\right) \tag{24.13}$$

请看当 $K(x) \equiv 1$ 时，$\mathcal{J}_1[u]$ 是否有下界？这不再像双曲情形（24.11）那样唾手可得，因为 $-2\pi \ln\int e^{2u}$ 带着**负号**，疯狂拉扯能量向下坠落！唯有依靠 Moser（1971）与 Onofri（1982）在二维圆球面上建立的**精确最佳常数 Moser–Trudinger–Onofri 不等式**：对一切 $u \in H^1(S^2)$，恒有

$$\ln\left(\frac{1}{4\pi}\int_{S^2} e^{2u}\,dA_{g_0}\right) \le \frac{1}{4\pi}\int_{S^2} |\nabla_{g_0} u|_{g_0}^2\,dA_{g_0} + \frac{1}{4\pi}\int_{S^2} 2u\,dA_{g_0} \tag{24.14}$$

（若改记 $w = 2u$ 即 $\tilde{g} = e^w g_0$，则首项系数写为经典的 $\frac{1}{16\pi}\int_{S^2}|\nabla_{g_0} w|^2\,dA_{g_0}$）。将式（24.14）两边同乘 $2\pi$ 移项，刚好证明球面泛函精确非负：$\mathcal{J}_1[u] \ge 0$！然而这绝不是定理 24.1 那种向四周高高翘起的严格凸碗底，而是踩在悬崖刀锋上的临界平衡——为什么右端梯度系数 $\frac{1}{4\pi}$ 一丝一毫都不能再减小？让我们用球极投影揭开背后的对称性真相！

通过从南极 $(0,0,-1)$ 向赤道复平面 $\mathbb{C} \cong \mathbb{R}^2$ 作**球极投影（Stereographic Projection，第 5 章 §5.4）** $z = \frac{x_1 + i x_2}{1 + x_3}$，标准圆球面度量表为 $g_0 = \frac{4}{(1 + |z|^2)^2}|dz|^2$。在复平面上实施单纯的欧氏缩放变换 $\phi_\lambda(z) = \lambda z\ (\lambda > 0)$，它对应球面上把全空间经纬网推向北极（当 $\lambda \to +\infty$ 时）或南极（当 $\lambda \downarrow 0$ 时）的 **Möbius 共形微分同胚**！由于 $\phi_\lambda$ 是光滑微分同胚，拉回度量 $\tilde{g}_\lambda := \phi_\lambda^* g_0$ 与原度量 $g_0$ 全局等距，故其高斯曲率**依然处处恒等于 $K_{\tilde{g}_\lambda} \equiv 1$**，总面积依然恒等于 $4\pi$！直接写出其共形因子：

$$\phi_\lambda^* g_0 = \frac{4\lambda^2}{(1 + \lambda^2 |z|^2)^2}|dz|^2 = \left(\frac{\lambda(1 + |z|^2)}{1 + \lambda^2 |z|^2}\right)^2 g_0 =: e^{2 u_\lambda(z)} g_0 \tag{24.15}$$

每一个 $u_\lambda\ (\lambda \in (0, \infty))$ 都是非线性方程 $-\Delta_{g_0} u + 1 = e^{2u}$ 的**精确光滑解**！这意味着泛函的一阶变分沿着整条单参数轨道 $\lambda \in (0, \infty)$ 恒等于零，从而 $\mathcal{J}_1[u_\lambda] \equiv \mathcal{J}_1[0] = 0$ 在全体 6 维非紧 **Möbius 共形变换群 $\operatorname{Conf}(S^2) \cong \operatorname{PSL}(2, \mathbb{C})$** 轨道上保持绝对水平常数。事实上，在球极坐标下显式积分即可验证两项发散大数的精确对冲：

$$\frac{1}{2}\int_{S^2} |\nabla_{g_0} u_\lambda|_{g_0}^2\,dA_{g_0} = 2\pi\left(\frac{\lambda^2 + 1}{\lambda^2 - 1}\ln\lambda^2 - 2\right) = -\int_{S^2} u_\lambda\,dA_{g_0} \longrightarrow +\infty \quad (\lambda \to +\infty) \tag{24.16}$$

只要把式（24.14）中的梯度系数 $\frac{1}{4\pi}$ 哪怕压低一丝一毫变成 $\frac{1}{4\pi} - \delta$，代入集中序列 $u_\lambda\ (\lambda \to \infty)$ 就会令泛函瞬间跌向 $-\infty$！

请看当 $\lambda \to +\infty$ 时，光滑解族 $u_\lambda$ 在几何上发生了什么？除了原点 $z = 0$（北极）处 $u_\lambda(0) = \ln\lambda \to +\infty$ 刺出一根冲天尖针外，在球面上其余所有点 $z \neq 0$ 处均有 $u_\lambda(z) \approx -\ln\lambda + \ln\big(\frac{1+|z|^2}{|z|^2}\big) \to -\infty$，面积密度 $e^{2u_\lambda}\,dA_{g_0}$ 收敛到集中在单一点的 Dirac 测度 $4\pi \delta_{\text{北极}}$！因为 Möbius 群 $\operatorname{PSL}(2, \mathbb{C})$ 是**非紧李群**，极小化序列可以沿着这条平坦山谷毫无阻力地滑向无穷远，发生**共形气泡浓缩（Bubbling）**。

更震撼的是，一旦目标曲率 $K(x)$ 不再是常数（哪怕 $K(x)$ 在整颗球面上处处严格大于零，完美符合 Gauss–Bonnet 必要条件！），这条非紧 Möbius 滑道甚至会直接摧毁解的存在性！1974 年，Jerry Kazdan 与 Frank Warner 发现了如下石破天惊的积分阻碍恒等式：

**命题 24.1（Kazdan–Warner 共形阻碍恒等式，1974）** 设标准单位球面 $S^2 = \{x = (x_1, x_2, x_3) \in \mathbb{R}^3 : |x| = 1\}$ 配备诱导圆球度量 $g_0$。若 $u \in C^2(S^2)$ 是指定高斯曲率方程 $-\Delta_{g_0} u + 1 = K(x) e^{2u}$ 的解，则目标曲率函数 $K \in C^1(S^2)$ 必须严格满足三个一阶积分平衡条件：

$$\int_{S^2} \langle \nabla_{g_0} K(x),\, \nabla_{g_0} x_i \rangle_{g_0}\, e^{2u(x)}\,dA_{g_0}(x) = 0, \qquad i = 1, 2, 3 \tag{24.17}$$

特别地，对于任何沿 $x_3$ 轴严格单调的光滑正函数——例如哪怕只对常数 $1$ 加上无穷小线性倾斜微扰 **$K(x) = 1 + \varepsilon x_3\ (0 < |\varepsilon| < 1)$**（它在 $S^2$ 上处处严格为正 $1 - |\varepsilon| \le K(x) \le 1 + |\varepsilon|$！），方程 $-\Delta_{g_0} u + 1 = (1 + \varepsilon x_3)e^{2u}$ 在 $S^2$ 上**不存在任何光滑解**！

**【证明几何策略 / 诺特对称性直觉】**
这个神秘的恒等式（24.17）绝非凭空拼凑，它正是我们在全书第 1 章与第 13 章反复强调的**诺特对称性（Noether Symmetry）生成元乘子法**在球面上的杰作！沿着第 $i$ 个坐标轴方向的无穷小 Möbius 共形膨胀，在球面上的生成元向量场恰为第一球谐函数 $x_i\ (i=1,2,3)$ 的梯度共形 Killing 场 $X_i := \nabla_{g_0} x_i$（满足 $-\Delta_{g_0} x_i = 2 x_i$ 以及黎曼共变海森关系 $\operatorname{Hess}_{g_0} x_i = -x_i g_0$！）。当 $K \equiv 1$ 时，泛函沿 $X_i$ 平移严格不变；当 $K(x)$ 非均匀时，在驻点 $u$ 处沿 $X_i$ 推动能量气泡求一阶导数必须为零，而唯有 $K(x)$ 破坏了共形对称性，从而直接逼出 $\nabla_{g_0} K \cdot X_i$ 的积分平衡律！

**证明** 固定 $i \in \{1, 2, 3\}$，用共形变换生成元内积乘子 $\langle \nabla_{g_0} u, \nabla_{g_0} x_i \rangle_{g_0}$ 乘以方程 $-\Delta_{g_0} u + 1 = K e^{2u}$ 并在 $S^2$ 上积分。
首先计算右端项的分部积分：注意 $\nabla_{g_0}(e^{2u}) = 2 e^{2u}\nabla_{g_0} u$，故

$$\begin{aligned}
\int_{S^2} K e^{2u} \langle \nabla_{g_0} u, \nabla_{g_0} x_i \rangle_{g_0}\,dA_{g_0} &= \frac{1}{2}\int_{S^2} K \langle \nabla_{g_0}(e^{2u}), \nabla_{g_0} x_i \rangle_{g_0}\,dA_{g_0} \\
&= -\frac{1}{2}\int_{S^2} e^{2u} \Big( \langle \nabla_{g_0} K, \nabla_{g_0} x_i \rangle_{g_0} + K \Delta_{g_0} x_i \Big) dA_{g_0}
\end{aligned}$$

回忆单位球面 $S^2 \subset \mathbb{R}^3$ 上坐标限制函数 $x_i$ 是 $\ell = 1$ 阶球谐函数（第 9 章 §9.1，$-\Delta_{S^n} x_i = n x_i$ 在 $n=2$ 时给出 **$\Delta_{g_0} x_i = -2 x_i$**），且其共变海森张量恒满足 **$\operatorname{Hess}_{g_0} x_i = -x_i g_0$**（因为欧氏空间线性函数二阶导数为零，投影到单位球面上只剩第二基本形式法向分量 $-\langle \nabla_{\mathbb{R}^3} x_i, x \rangle g_0 = -x_i g_0$！）。代入 $\Delta_{g_0} x_i = -2x_i$，上式化为

$$\int_{S^2} K e^{2u} \langle \nabla_{g_0} u, \nabla_{g_0} x_i \rangle_{g_0}\,dA_{g_0} = -\frac{1}{2}\int_{S^2} \langle \nabla_{g_0} K, \nabla_{g_0} x_i \rangle_{g_0} e^{2u}\,dA_{g_0} + \int_{S^2} K e^{2u} x_i\,dA_{g_0} \tag{24.18}$$

接着计算方程左端两项与 $\langle \nabla_{g_0} u, \nabla_{g_0} x_i \rangle_{g_0}$ 的乘积积分（这相当于球面上的 Pohozaev–Rellich 恒等式）：
1. 常数项 $1$ 的积分：$\int_{S^2} 1 \cdot \langle \nabla_{g_0} u, \nabla_{g_0} x_i \rangle_{g_0}\,dA_{g_0} = -\int_{S^2} u \Delta_{g_0} x_i\,dA_{g_0} = 2\int_{S^2} u x_i\,dA_{g_0}$。
2. 主项 $-\Delta_{g_0} u$ 的积分：应用球面上的 Bochner 梯度恒等式（在 $S^2$ 上 $\operatorname{Ric}_{g_0} = K_{g_0} g_0 = g_0$）以及 $\operatorname{Hess}_{g_0} x_i = -x_i g_0$：
   $$\begin{aligned}
   \operatorname{div}_{g_0}\left( \langle \nabla_{g_0} u, \nabla_{g_0} x_i \rangle_{g_0} \nabla_{g_0} u - \frac{1}{2}|\nabla_{g_0} u|_{g_0}^2 \nabla_{g_0} x_i \right) &= \Delta_{g_0} u \langle \nabla_{g_0} u, \nabla_{g_0} x_i \rangle_{g_0} + \operatorname{Hess}_{g_0} x_i(\nabla_{g_0} u, \nabla_{g_0} u) - \frac{1}{2}|\nabla_{g_0} u|_{g_0}^2 \Delta_{g_0} x_i \\
   &= \Delta_{g_0} u \langle \nabla_{g_0} u, \nabla_{g_0} x_i \rangle_{g_0} - x_i |\nabla_{g_0} u|_{g_0}^2 + x_i |\nabla_{g_0} u|_{g_0}^2 \\
   &= \Delta_{g_0} u \langle \nabla_{g_0} u, \nabla_{g_0} x_i \rangle_{g_0}
   \end{aligned}$$
   **两项梯度平方乘以 $x_i$ 在二维正好一正一负奇迹般完全抵消**（二维能量共形不变性的局部代数体现）！在无边闭球面 $S^2$ 上对全散度积分立得：
   $$\int_{S^2} (-\Delta_{g_0} u) \langle \nabla_{g_0} u, \nabla_{g_0} x_i \rangle_{g_0}\,dA_{g_0} = 0!$$

最后，用原方程乘以 $x_i$ 在 $S^2$ 上积分，又有 $\int_{S^2} K e^{2u} x_i\,dA_{g_0} = \int_{S^2} (-\Delta_{g_0} u + 1)x_i\,dA_{g_0} = \int_{S^2} \big(-u \Delta_{g_0} x_i + x_i\big)\,dA_{g_0} = 2\int_{S^2} u x_i\,dA_{g_0} + 0$（奇函数 $x_i$ 在 $S^2$ 上积分为 $0$）！将其代回式（24.18），左端积分 $2\int_{S^2} u x_i\,dA_{g_0}$ 与右端第二项分毫不差消去，直接证得 Kazdan–Warner 恒等式（24.17）！

现在检验 $K(x) = 1 + \varepsilon x_3\ (\varepsilon \neq 0)$：此时 $\nabla_{g_0} K = \varepsilon \nabla_{g_0} x_3$，代入 $i = 3$ 的式（24.17）得

$$0 = \varepsilon \int_{S^2} |\nabla_{g_0} x_3|_{g_0}^2\, e^{2u}\,dA_{g_0} = \varepsilon \int_{S^2} (1 - x_3^2)\, e^{2u}\,dA_{g_0}$$

但在除南北两极（$x_3 = \pm 1$，零测集）以外的整颗球面上，$1 - x_3^2 > 0$ 且 $e^{2u} > 0$，被积函数几乎处处严格同号，积分绝不可能等于零！矛盾证毕。（注：对于常曲率 $K \equiv 1$，即球面单值化问题 $-\Delta_{g_0} u + K_g = e^{2u}$，$\nabla_{g_0} 1 \equiv 0$ 自动满足阻碍条件，可通过先用 Möbius 变换将面积质心“钉死”在球心 $\int_{S^2} x_i e^{2u}\,dA_{g_0} = 0$，将 Onofri 不等式最佳常数从 $\frac{1}{4\pi}$ 实质改善为 Aubin 压缩常数 $\frac{1}{8\pi} + \delta$，从而封堵气泡逃逸并证出存在性；张圣容 S.-Y. Alice Chang 与 Paul Yang 等更基于临界点无穷远能量跳变发展了辉煌的球面指定曲率变分度理论！）$\blacksquare$

![图 24.1：二维闭曲面的共形制服化三分图景与球面 Möbius 气泡浓缩 / Kazdan–Warner 滑脱机制](./img/fig_24_1.png)

*图 24.1：二维闭曲面的共形制服化与球面 Kazdan–Warner 阻碍几何。(a1)–(a3) Gauss–Bonnet 定理按拓扑亏格将常曲率度量划分为球面正曲率、环面零曲率与高亏格常负曲率三大类；(b1) 球面非紧 Möbius 共形变换群驱动面积向北极浓缩生成气泡；(b2) 单调微扰曲率 $K(x)=1+\varepsilon x_3$ 打破共形平衡，使能量沿气泡浓缩方向单调滑落而彻底丧失临界点。*

---

## 24.2 高维 Yamabe 问题与广义相对论的跨界救援

### 24.2.1 物理锚点与神奇幂次：从黑洞并合初始数据到 Yamabe 共形拉普拉斯方程

当我们从二维曲面迈入三维及更高维空间（$n \ge 3$）时，黎曼曲率张量 $\operatorname{Rm}_g$ 的独立分量数在每一点按 $\frac{1}{12}n^2(n^2-1)$ 急剧暴涨（三维有 $6$ 个分量，四维有 $20$ 个分量），而共形缩放 $\tilde{g} = e^{2w} g$ 手里依然**只有一个标量未知函数 $w(x)$**！显然，一个标量函数绝无可能把整个曲率张量或 Ricci 张量的全部 $6$ 个分量同时变成常数；唯一在自由度个数（$1$ 个标量对 $1$ 个标量！）上精准匹配的几何不变量，是将曲率张量两次缩并得到的**数量曲率（Scalar Curvature）** $R_g = g^{ij} R_{ij}$（其几何意义是流形上无穷小球体积偏离欧氏球体积的首阶亏损率：$\frac{\operatorname{Vol}_g(B_r(p))}{\operatorname{Vol}_{\mathbb{R}^n}(B_r(0))} = 1 - \frac{R_g(p)}{6(n+2)}r^2 + O(r^4)$）。

这不仅是一个纯粹几何学的自然发问，更直接矗立在**爱因斯坦广义相对论数值黑洞物理学**的最前线！当引力波天文学家（如 LIGO–Virgo 合作组）用超级计算机模拟两个旋转黑洞螺旋并合时，第一步必须先在初始时刻 $t = 0$ 的三维类空超曲面 $(M^3, g_{\text{phys}})$ 上构造合法的初始时空几何。爱因斯坦场方程禁止人们随便捏造三维初值度量：即使在最简洁的时间对称（瞬时静止，外曲率 $K_{ij} \equiv 0$）情形下，哈密顿能量约束方程也铁面无私地要求三维空间的数量曲率必须平衡物质能量密度 $\rho_{\text{matter}} \ge 0$：

$$R_{g_{\text{phys}}} = \frac{16\pi G}{c^4} \rho_{\text{matter}} \qquad (\text{真空黑洞外部区域 } R_{g_{\text{phys}}} \equiv 0!) \tag{24.19}$$

1944 年，法国数学物理学家 André Lichnerowicz 提出天才的**共形初值方法**：先自由给定一个容易写出的猜测背景度量 $g$（例如平坦欧氏空间挖去两个穿孔），再寻找正共形缩放因子把数量曲率精确调整到目标值！同样地，1960 年日本数学家山边英彦（Hidehiko Yamabe）作为通往庞加莱猜想的跳板，正式提出了名垂青史的 **Yamabe 问题**：

> **【Yamabe 问题】** *给定任意维数 $n \ge 3$ 的紧致连通无边光滑黎曼流形 $(M^n, g)$，是否存在与 $g$ 共形的度量 $\tilde{g} \in [g]$，使其数量曲率 $R_{\tilde{g}}$ 在整个流形 $M$ 上恒等于常数？*

让我们来推导 $n \ge 3$ 维共形变形下的数量曲率变换公式，见证偏微分方程史上最令人拍案叫绝的一次代数消元。若先沿袭二维习惯令 $\tilde{g} = e^{2w} g$，直接利用缩放度量下 Christoffel 符号的变化量 $\tilde{\Gamma}_{ij}^k - \Gamma_{ij}^k = \delta_i^k \partial_j w + \delta_j^k \partial_i w - g_{ij} g^{k\ell}\partial_\ell w$ 求导并缩并，算出的数量曲率关系式为：

$$R_{\tilde{g}} = e^{-2w}\Big( R_g - 2(n-1)\Delta_g w - (n-1)(n-2)|\nabla_g w|_g^2 \Big) \tag{24.20}$$

请看最后那一项 $-(n-1)(n-2)|\nabla_g w|_g^2$：在二维 $n = 2$ 时因子 $(n-2) = 0$ 使它自然隐身，从而给出了清爽的线性主部 $-\Delta_g w$；但在一切高维 $n \ge 3$ 中，这个讨厌的一阶梯度平方非线性项顽固盘踞在方程里！

怎样才能一刀切掉 $|\nabla_g w|_g^2$，让微分算子恢复纯线性自伴的优美姿态？试探幂函数代换 $e^{2w} = u^p\ (u > 0)$，即 $w = \frac{p}{2}\ln u$！根据链式求导法则：

$$\nabla_g w = \frac{p}{2}\frac{\nabla_g u}{u}, \qquad \Delta_g w = \frac{p}{2}\left(\frac{\Delta_g u}{u} - \frac{|\nabla_g u|_g^2}{u^2}\right)$$

将其代入式（24.20）括号内部，收集所有含 $\frac{|\nabla_g u|_g^2}{u^2}$ 的项，其总系数为：

$$-2(n-1)\left(-\frac{p}{2}\right) - (n-1)(n-2)\frac{p^2}{4} = p(n-1)\left[ 1 - \frac{n-2}{4}p \right]$$

令方括号等于零！唯一非零解跃然纸上：**$p = \frac{4}{n-2}$**（在三维广义相对论 $n = 3$ 中恰为 Lichnerowicz 四次方缩放 $\tilde{g} = u^4 g$）！在此唯一黄金幂次

$$\tilde{g} = u^{\frac{4}{n-2}} g, \qquad u > 0 \tag{24.21}$$

之下，所有一阶梯度平方项消失得无影无踪！将式（24.20）整理移项（注意 $u^{-p} \cdot u = u^{1-p}$ 乘以 $u^{p}$ 或同乘 $u^{\frac{n+2}{n-2}}$：因 $e^{-2w} = u^{-\frac{4}{n-2}}$，式（24.20）给出 $R_{\tilde{g}} = u^{-\frac{4}{n-2}}\big(R_g - \frac{4(n-1)}{n-2}\frac{\Delta_g u}{u}\big) = u^{-\frac{n+2}{n-2}}\big(-\frac{4(n-1)}{n-2}\Delta_g u + R_g u\big)$），瞬间诞生了几何分析的核心算子——**共形拉普拉斯算子（Conformal Laplacian）** $L_g$ 与 **Yamabe 方程**：

$$L_g u := -\frac{4(n-1)}{n-2}\Delta_g u + R_g u = R_{\tilde{g}}\, u^{\frac{n+2}{n-2}}, \qquad u > 0 \tag{24.22}$$

（在三维时间对称爱因斯坦约束问题（24.19）中，加入外曲率无迹剪切项 $\sigma_{ij}$ 后，同理得到著名的 **Lichnerowicz 方程** $-8\Delta_g u + R_g u - |\sigma|_g^2 u^{-7} - \frac{16\pi G}{c^4}\rho u^5 = 0$，它正是现代数值相对论每次启动黑洞模拟前必解的非线性椭圆基石！）

---

### 24.2.2 临界指数悬崖、Yamabe 不变量与 1960 年的气泡浓缩惊魂

Yamabe 在 1960 年洞察到，常数量曲率方程（24.22）拥有极其自然的广义相对论变分起源：在保持新度量总体积 $\operatorname{Vol}_{\tilde{g}}(M) = \int_M dV_{\tilde{g}} = \int_M u^{\frac{2n}{n-2}}\,dV_g = 1$ 的约束下，共形类 $[g] = \{u^{\frac{4}{n-2}}g : 0 < u \in C^\infty(M)\}$ 上的归一化**希尔伯特–爱因斯坦总曲率作用量（Einstein–Hilbert Action）**恰好化为 $H^1(M)$ 上的 **Yamabe 商（Yamabe Quotient）**：

$$\mathcal{Q}_g[u] := \frac{\displaystyle \int_M R_{\tilde{g}}\,dV_{\tilde{g}}}{\big(\operatorname{Vol}_{\tilde{g}}(M)\big)^{\frac{n-2}{n}}} = \frac{\displaystyle \int_M \left( \frac{4(n-1)}{n-2}|\nabla_g u|_g^2 + R_g u^2 \right) dV_g}{\left(\displaystyle \int_M |u|^{\frac{2n}{n-2}}\,dV_g\right)^{\frac{n-2}{n}}} \tag{24.23}$$

定义流形共形类 $[g]$ 的内蕴共形不变量——**Yamabe 常数（Yamabe Invariant of $[g]$）**（记 $c_n := \frac{4(n-1)}{n-2}$）：

$$\Lambda(M, [g]) := \inf_{0 \not\equiv u \in H^1(M)} \mathcal{Q}_g[u] \tag{24.24}$$

> **【几何透视：共形协变性为何必与 Sobolev 临界指数 $2^* = \frac{2n}{n-2}$ 锁死？】**
> 看看式（24.23）分母中的可积指数 $\frac{2n}{n-2}$ 以及式（24.22）右端的非线性幂次 $\frac{n+2}{n-2}$！为什么大自然偏偏选出这两个数字，分毫不差正好撞上第 11 章 §11.2 推导出的 **Sobolev 临界嵌入指数 $2^* = \frac{2n}{n-2}$**（以及能量临界幂次 $2^* - 1 = \frac{n+2}{n-2}$，对比第 17 章 §17.1 能量临界波动方程）？
> 这绝非数字巧合，而是**标度变换对称性（Scaling Symmetry）的必然宿命**！在流形局部平坦切空间 $\mathbb{R}^n$ 上，将度量放大 $\lambda^2$ 倍等价于作欧氏坐标重标度 $x \mapsto \lambda x$。无量纲泛函 $\frac{\int R_{\tilde{g}}\,dV_{\tilde{g}}}{(\operatorname{Vol}_{\tilde{g}})^{(n-2)/n}}$ 对度量的整体缩放与局部无量纲坐标缩放完全不变：分子 $\int |\nabla u|^2\,dx$ 的长度量纲为 $L^{n-2}$，因此分母 $\|u\|_{L^q}^2$ 要想拥有完全相同的长度量纲 $L^{n-2}$，必须满足 $\big(L^n\big)^{2/q} = L^{n-2} \iff q = \frac{2n}{n-2} = 2^*$！换言之，**正是几何上的共形尺度不变性本身，亲手杀死了 Rellich–Kondrachov 紧嵌入！**

由紧流形上的 Sobolev 不等式 $\|u\|_{L^{2^*}(M)}^2 \le C(M,g)\big(\|\nabla_g u\|_{L^2(M)}^2 + \|u\|_{L^2(M)}^2\big)$ 以及 Hölder 不等式 $\int_M |R_g| u^2\,dV_g \le \|R_g\|_{L^\infty} (\operatorname{Vol}_g(M))^{2/n} \|u\|_{L^{2^*}(M)}^2$，立知 $\Lambda(M, [g]) > -\infty$ 总是有限实数。若存在正函数 $u \in H^1(M)$ 达到下确界 $\mathcal{Q}_g[u] = \Lambda(M, [g])$，其欧拉–拉格朗日方程便是常数量曲率 Yamabe 方程 $L_g u = \Lambda(M, [g]) u^{\frac{n+2}{n-2}}$（当 $\|u\|_{L^{2^*}} = 1$ 时）。

1960 年，Yamabe 设计了一条极为自然的**次临界正则化逼近路线**：将分母临界指数 $2^* = \frac{2n}{n-2}$ 稍微调低一点点，换为次临界指数 $q \in (2, 2^*)$，考察次临界泛函

$$\mathcal{Q}_{g, q}[u] := \frac{\displaystyle \int_M \left( c_n |\nabla_g u|_g^2 + R_g u^2 \right) dV_g}{\left(\displaystyle \int_M |u|^{q}\,dV_g\right)^{\frac{2}{q}}}, \qquad 2 < q < 2^* = \frac{2n}{n-2} \tag{24.25}$$

只要 $q < 2^*$，第 11 章 §11.4 的 Rellich–Kondrachov 紧嵌入 $H^1(M) \Subset L^q(M)$ 便满血复活！用变分直接法（并对极小元取绝对值 $|u_q| \in H^1(M)$，不增梯度能量而保分母不变，再由第 13 章 §13.1 次临界自举阶梯与强极值原理）三分钟就能严格证出：对每一个 $q \in (2, 2^*)$，总存在严格正光滑极小元 $u_q \in C^\infty(M)$（归一化 $\|u_q\|_{L^q(M)} = 1$），满足次临界椭圆方程

$$-\frac{4(n-1)}{n-2}\Delta_g u_q + R_g u_q = \Lambda_q\, u_q^{q - 1}, \qquad \Lambda_q = \inf_{H^1(M)\setminus\{0\}} \mathcal{Q}_{g,q} \tag{24.26}$$

接下来只需令 $q \uparrow 2^*$ 取极限！Yamabe 在 1960 年的论文中断言：当 $q \uparrow 2^*$ 时，极小元序列 $\{u_q\}$ 满足一致上界 $\|u_q\|_{L^\infty(M)} \le C$（一旦有了 $L^\infty$ 一致界，线性椭圆估计立刻护送 $u_q$ 光滑收敛到非零正极限解！）。所有人都以为问题已被彻底终结——直到 8 年后的 1968 年，年轻的澳大利亚数学家 Neil Trudinger 在研读该证明时惊出冷汗：**Yamabe 的一致 $L^\infty$ 先验估计是错的！**

为什么在临界红线 $q \uparrow 2^*$ 处，$\|u_q\|_{L^\infty}$ 会失控冲顶？让我们把标准圆球面 $(S^n, g_{S^n})$（其数量曲率 $R_{g_{S^n}} = n(n-1)$）经球极投影展平到欧氏空间 $\mathbb{R}^n$！高维球极投影下圆球度量表为 $g_{S^n} = \left(\frac{2}{1 + |x|^2}\right)^2 dx^2 = U_{1,0}(x)^{\frac{4}{n-2}} dx^2$；如同 §24.1.4 的二维球面一样，对 $\mathbb{R}^n$ 实施以任意中心 $x_0 \in \mathbb{R}^n$、任意精细尺度 $\lambda > 0$ 为参数的共形膨胀变换，立即生成欧氏空间临界 Yamabe 方程

$$-\frac{4(n-1)}{n-2}\Delta U_{\lambda, x_0} = n(n-1)\, U_{\lambda, x_0}^{\frac{n+2}{n-2}} \qquad \text{于 } \mathbb{R}^n \tag{24.27}$$

的显式精确解族——即名震分析学界的 **Aubin–Talenti 临界气泡（Standard Bubble）**：

$$U_{\lambda, x_0}(x) := \left( \frac{2\lambda}{\lambda^2 + |x - x_0|^2} \right)^{\frac{n-2}{2}}, \qquad \lambda > 0,\ x_0 \in \mathbb{R}^n \tag{24.28}$$

让我们算清这簇气泡携带的能量与峰值高度：
1. 对一切 $\lambda > 0$，由于 $( \mathbb{R}^n \cup \{\infty\}, U_{\lambda, x_0}^{\frac{4}{n-2}} dx^2 )$ 全部等距于半径为 $1$ 的标准单位圆球面 $(S^n, g_{S^n})$，其总体积恒等于 $\int_{\mathbb{R}^n} U_{\lambda, x_0}^{\frac{2n}{n-2}}\,dx = \operatorname{Vol}(S^n) =: \sigma_n$（例如 $n=3$ 时 $\sigma_3 = 2\pi^2$），而其欧氏 Yamabe 商恒等于圆球面的 Yamabe 常数（根据 Aubin 1976 与 Talenti 1976 定理，它恰对应欧氏全空间最佳 Sobolev 嵌入常数！）：
   $$\mathcal{Q}_{\mathbb{R}^n}[U_{\lambda, x_0}] \equiv \Lambda(S^n, [g_{S^n}]) = n(n-1)\big(\operatorname{Vol}(S^n)\big)^{\frac{2}{n}} \tag{24.29}$$
2. 然而当浓缩尺度 $\lambda \downarrow 0$ 时，气泡中心峰值 **$U_{\lambda, x_0}(x_0) = \left(\frac{2}{\lambda}\right)^{\frac{n-2}{2}} \longrightarrow +\infty$** 猛烈冲向无穷大，而在所有 $x \neq x_0$ 处 $U_{\lambda, x_0}(x) \sim (2\lambda)^{\frac{n-2}{2}} |x - x_0|^{2-n} \to 0$！它在 $H^1$ 中弱收敛于**零函数 $0$**，全部 $L^{2^*}$ 质量与梯度能量浓缩在单点 $x_0$ 化作一缕青烟（Dirac 气泡）蒸发殆尽！在圆球面 $(S^n, g_{S^n})$ 本身上，由于非紧共形群 $\operatorname{Conf}(S^n) \cong \mathrm{SO}_0(n+1, 1)$ 的存在，Yamabe 方程的解集根本不是紧集，$\|u\|_{L^\infty}$ 先验界从根本上就不可能无条件成立！

![图 24.2：Sobolev 临界悬崖上的 Aubin–Talenti 气泡序列 $U_{\lambda, 0}$——能量守恒与尖峰坍缩几何](./img/fig_24_2.png)

*图 24.2：Sobolev 临界指数 $2^* = \frac{2n}{n-2}$ 处的 Aubin–Talenti 气泡浓缩机制。(a) 球面共形缩放投影到平坦切空间形成中心聚集波包；(b) 三维标准气泡族 $U_{\lambda,0}$ 在 $\lambda \downarrow 0$ 时中心振幅发散、处处趋于零函数，却保持梯度 $L^2$ 能量与 $L^6$ 体积分毫不变，直观揭示 Yamabe（1960）一致有界断言失效与 Rellich 紧性破裂的几何本质。*

---

### 24.2.3 Trudinger–Aubin 严格不等式判据与外尔曲率局部试探波包（$n \ge 6$）

既然气泡浓缩是唯一阻碍次临界序列 $\{u_q\}$ 收敛的恶魔，而每一个逃逸气泡至少要拐走一份标准球面的量子化门槛能量 $\Lambda(S^n, [g_{S^n}])$（正如第 22 章 §22.4 二维调和映照气泡每次至少拐走 $4\pi$ 能量！），Trudinger（1968）与 Thierry Aubin（1976）敏锐地抓住了破局的命门：**只要能把流形 $(M, g)$ 的全局最小能量压低到标准球面能量之下，极小化序列就根本“买不起”哪怕一个气泡！**

**定理 24.2（Trudinger–Aubin 严格能量阈值紧性判据，1968–1976）** 设 $(M^n, g)\ (n \ge 3)$ 是任意紧致无边光滑黎曼流形。
1. **普适球面天花板**：任何闭流形的 Yamabe 常数永远不超过同维标准圆球面的 Yamabe 常数：
   $$\Lambda(M, [g]) \le \Lambda(S^n, [g_{S^n}]) = n(n-1)\big(\operatorname{Vol}(S^n)\big)^{\frac{2}{n}} \tag{24.30}$$
2. **反气泡存在性判据**：若严格不等式
   $$\Lambda(M, [g]) < \Lambda(S^n, [g_{S^n}]) \tag{24.31}$$
   成立，则次临界极小元序列 $\{u_q\}_{q \uparrow 2^*}$ 必一致满足 $\|u_q\|_{L^\infty(M)} \le C$，从而存在子列在 $C^\infty(M)$ 中强收敛到一个严格正光滑极小元 $u \in C^\infty(M)$，使得 $\tilde{g} = u^{\frac{4}{n-2}}g$ 具有常数量曲率 $R_{\tilde{g}} \equiv \Lambda(M, [g])$！

**【证明几何策略 / 吹胀放大镜直觉】**
为什么式（24.30）对宇宙间一切弯曲流形无条件成立？因为任何光滑流形在无穷小显微镜下看起来都是平坦欧氏空间！在任意一点 $p \in M$ 建立黎曼法坐标系 $x = (x^1, \dots, x^n)$，其中度量满足 $g_{ij}(x) = \delta_{ij} + O(|x|^2)$。把上一小节的标准气泡 $U_{\lambda, 0}(x)$ 乘以一个在半径 $2\rho$ 球内截断的光滑帽函数 $\eta(x)$ 栽种到 $p$ 点邻域：当浓缩尺度 $\lambda \downarrow 0$ 时，气泡几乎百分之百缩在无穷小平坦中心，弯曲曲率项 $R_g u^2$ 因低阶体积尺度 $O(\lambda^2)$（$n \ge 3$ 时 $\int_{B_\rho} U_{\lambda,0}^2 \lesssim \lambda^2 |\ln\lambda|$）趋于零，故 $\lim_{\lambda \downarrow 0} \mathcal{Q}_g[\eta U_{\lambda, 0}] = \mathcal{Q}_{\mathbb{R}^n}[U_{1,0}] = \Lambda(S^n)$，一行证毕 $\Lambda(M,[g]) \le \Lambda(S^n)$！

反过来，若已知严格不等式 $\Lambda(M, [g]) < \Lambda(S^n)$，假设次临界解 $u_q$（设 $\int_M u_q^q\,dV_g = 1$）的最大值 $M_q := \max_{x \in M} u_q(x) = u_q(p_q) \to +\infty$ 发生爆破！围绕峰值点 $p_q$ 启动**标度吹胀显微镜（Blow-up Analysis）**：选取自然重标度半径 $r_q := M_q^{-\frac{q-2}{2}} \to 0$，在 $p_q$ 的法坐标下定义放大函数

$$v_q(y) := M_q^{-1} u_q(r_q y), \qquad |y| < \frac{\rho}{r_q} \longrightarrow +\infty \tag{24.32}$$

按照构造，$0 < v_q(y) \le v_q(0) = 1$！代回次临界方程（24.26）算标度：$\Delta_y v_q(y) = M_q^{-1} r_q^2 (\Delta_x u_q)(r_q y)$，而右端幂次项系数恰为 $M_q^{-1} r_q^2 \cdot M_q^{q-1} = M_q^{q-2} r_q^2 \equiv 1$，曲率扰动项 $r_q^2 R_g(r_q y) v_q(y) \to 0$！由椭圆 Schauder 内部紧性，$v_q$ 在 $\mathbb{R}^n$ 的任意紧子集上 $C^2$ 收敛到一个满足 $0 < v_\infty(y) \le v_\infty(0) = 1$ 的全空间非平凡正整解：

$$-\frac{4(n-1)}{n-2}\Delta v_\infty = \Lambda(M, [g])\, v_\infty^{\frac{n+2}{n-2}} \qquad \text{于 } \mathbb{R}^n \tag{24.33}$$

立即收获两大捷报：
- **Trudinger（1968）率先攻克一切非正 Yamabe 常数流形 $\Lambda(M,[g]) \le 0$**：当 $\Lambda(M,[g]) < 0$ 时，先取 $L_g$ 的第一正本征函数做一次预共形缩放使背景曲率 $R_g < 0$ 处处为负，则在次临界方程（24.26）的最大值点 $p_q$ 处 $-\Delta_g u_q(p_q) \ge 0$ 直接锁死一致上界 $M_q^{q-2} \le \frac{\min |R_g|}{|\Lambda_q|}$；当 $\Lambda(M,[g]) = 0$ 时则退化为线性正本征函数，二者皆绝不爆破！
- **正曲率情形 $\Lambda(M,[g]) > 0$**：对全空间极限气泡 $v_\infty$ 应用高维欧氏最佳 Sobolev 不等式（24.29），因 $-\frac{4(n-1)}{n-2}\int_{\mathbb{R}^n} |\nabla v_\infty|^2 + \Lambda(M,[g])\int_{\mathbb{R}^n} v_\infty^{2^*} = 0$，有
  $$\Lambda(S^n) \le \frac{c_n \int_{\mathbb{R}^n} |\nabla v_\infty|^2\,dy}{\big(\int_{\mathbb{R}^n} v_\infty^{2^*}\,dy\big)^{2/2^*}} = \Lambda(M, [g])\left(\int_{\mathbb{R}^n} v_\infty^{2^*}\,dy\right)^{1 - \frac{2}{2^*}}$$
  而由 Fatou 引理与 Hölder 不等式，极限气泡带走的总质量满足 $\int_{\mathbb{R}^n} v_\infty^{2^*}\,dy \le \liminf_{q\uparrow 2^*} \int_M u_q^q\,dV_g \cdot (\operatorname{Vol}_g)^{\dots} = 1$（归一化 $\operatorname{Vol}_g(M)=1$ 下），直接推出 **$\Lambda(S^n) \le \Lambda(M,[g])$**，与严格假设 $\Lambda(M,[g]) < \Lambda(S^n)$ 迎头相撞！$\blacksquare$

定理 24.2 将整个 Yamabe 问题浓缩成一道纯粹的变分不等式冲锋战：**对任何不与圆球面共形等价的闭流形 $(M^n, g)$，如何构造出一个精巧的测试函数 $u_\lambda$，使得 $\mathcal{Q}_g[u_\lambda] < \Lambda(S^n)$？**

1976 年，Aubin 对截断气泡测试波包 $u_\lambda(x) = \eta(x) U_{\lambda, 0}(x)$ 展开了极为精细的高阶曲率泰勒解剖！为了剥离掉纯共形缩放带来的虚假曲率噪声，可在任选点 $p \in M$ 预先对度量做一次局部共形平整化（Lee–Parker **共形法坐标系 Conformal Normal Coordinates**：在点 $p$ 处令 $\det g_{ij}(x) \equiv 1 + O(|x|^N)$，这迫使 $R_g(p) = 0$、$\nabla R_g(p) = 0$ 且 $\Delta_g R_g(p) = \frac{1}{6}|W_g(p)|^2$，其中 $W_g$ 是度量共形不变的**外尔曲率张量 Weyl Conformal Tensor**——它在 $n \ge 4$ 时度量流形偏离局部共形平坦的程度！）。当维数 **$n \ge 6$** 且流形不是局部共形平坦（即存在某点 $p \in M$ 使 $W_g(p) \neq 0$）时，Aubin 算出当 $\lambda \downarrow 0$ 时的渐近展开：

$$\mathcal{Q}_g[\eta U_{\lambda, 0}] = \left\{ \begin{aligned}
&\Lambda(S^n) - \alpha_n |W_g(p)|^2\, \lambda^4 + o(\lambda^4), \qquad && n \ge 7, \\
&\Lambda(S^6) - \alpha_6 |W_g(p)|^2\, \lambda^4 |\ln\lambda| + O(\lambda^4), \qquad && n = 6,
\end{aligned} \right. \tag{24.34}$$

其中维度常数 $\alpha_n > 0$ 严格为正！看着式（24.34）中那个美妙的负号 $-\alpha_n |W_g(p)|^2 \lambda^4 < 0$：只要取足够小的浓缩参数 $\lambda > 0$，外尔曲率的弯曲效应立即把测试波包的 Yamabe 商拉到 $\Lambda(S^n)$ 下方！Aubin 一举攻克了所有 **维数 $n \ge 6$ 且非局部共形平坦** 的闭流形！

然而，就在胜利看似触手可及之际，Aubin 的局部波包战术在最后两块阵地上**撞上了绝望的铜墙铁壁**：
1. **局部共形平坦流形（Locally Conformally Flat, $W_g \equiv 0$，包括全部三维流形因 $n=3$ 时外尔张量恒为零，但由 Cotton 张量取代，更致命的是如 $S^{n-1}\times S^1$ 等真正局部共形平坦流形）**：在每一点 $p$ 的小邻域内，度量本来就可以共形变成平坦欧氏空间 $\delta_{ij}$！任何支集缩在小邻域 $B_{2\rho}(p)$ 里的局部测试函数，看到的都跟圆球面 $S^n$ 的一片局部一模一样，局部泰勒展开到第一万阶也挖不出任何负修正项！
2. **低维空间 $n = 3, 4, 5$ 的尾迹截断灾难**：即便在 $n = 4, 5$ 中某点 $W_g(p) \neq 0$，请算一算帽函数 $\eta(x)$ 在外环 $B_{2\rho}\setminus B_\rho$ 处强行将气泡尾巴 $U_{\lambda, 0}(r) \sim (2\lambda)^{\frac{n-2}{2}} r^{2-n}$ 砍断归零所付出的**截断梯度惩罚**！在外环 $r \asymp \rho$ 处，$|\nabla(\eta U_{\lambda, 0})|^2 \sim \lambda^{n-2}$！
   - 当 $n \ge 7$ 时，$\lambda^{n-2} = \lambda^5, \lambda^6, \dots \ll \lambda^4$，截断误差比外尔曲率收益 $-\alpha_n|W_g|^2 \lambda^4$ 更小，无伤大雅；
   - **当 $n = 3, 4, 5$ 时，截断误差高达 $+\beta_\rho \lambda^{n-2} = O(\lambda^1), O(\lambda^2), O(\lambda^3)$，比微弱的 $\lambda^4$ 局部曲率项大出整整一到三个数量级，而且符号恒为正（增加能量）！** 粗暴的局部截断彻底淹没了一切局部曲率信号！

为什么高维行得通、偏偏我们置身的真实物理空间维数 $n = 3$ 和四维时空 $n = 4$ 卡死了？整整八年间（1976–1984），几何分析界束手无策。

---

### 24.2.4 Schoen（1984）的绝世神来之笔：格林函数渐近平坦时空与正质量定理一剑封喉

1984 年，年仅 34 岁的理查德·舍恩（Richard Schoen）发表了震动整个数学物理界的传奇论文 *Conformal deformation of a Riemannian metric to constant scalar curvature*，用一记跨越纯粹微分几何与爱因斯坦引力理论的惊天绝杀，彻底终结了 Yamabe 问题！

Schoen 的第一个洞察直击要害：**既然在低维 $n = 3, 4, 5$ 和局部共形平坦流形中，用光滑帽函数把气泡尾巴 $r^{2-n}$ 硬生生砍为零会招致不可承受的正截断误差 $O(\lambda^{n-2})$，那就绝对不要把它砍成零——而是让局部气泡的 $r^{2-n}$ 尾巴顺滑地“嫁接”到整张流形全局共形拉普拉斯算子 $L_g$ 的基本解（格林函数 $G_p$）上去！**

设 $(M^n, g)$（$n \in \{3, 4, 5\}$ 或局部共形平坦）不与圆球面共形等价，且不妨设 $\Lambda(M,[g]) > 0$（因为 $\Lambda(M,[g]) \le 0$ 已被 Trudinger 解决）。此时算子 $L_g = -c_n \Delta_g + R_g$ 是严格正定自伴椭圆算子，故对任选基点 $p \in M$，存在唯一的全局正格林函数 $G_p \in C^\infty(M \setminus \{p\})$，在分布意义下满足

$$L_g G_p = -\frac{4(n-1)}{n-2}\Delta_g G_p + R_g G_p = (n-2)\omega_n c_n\, \delta_p \tag{24.35}$$

（这里归一化常数选得使欧氏首项系数恰好为 $1$，其中 $\omega_n = |S^{n-1}|$）。在以 $p$ 为原点的共形法坐标系（当 $W_g \equiv 0$ 时度量在局部甚至可共形取为精确欧氏平坦度量 $g_{ij} = \delta_{ij}$！）中，回顾第 5 章 §5.3–§5.4 牛顿势与腔壁感应电势的分解：当 $r = |x| \to 0$ 时，奇异基本解 $G_p(x)$ 展开为主奇异核 $r^{2-n}$ 加上光滑全局背景余项！在维数 $n = 3, 4, 5$ 或局部共形平坦情形下，局部曲率修正高阶极小，使展开式呈现出水晶般澄澈的结构：

$$G_p(x) = r^{2-n} + A(p) + O(r), \qquad r = |x| \to 0 \tag{24.36}$$

其中常数项 **$A(p) \in \mathbb{R}$**（如同静电接地腔体中心点电荷激发出的全局感应电势常数！）不再是局部泰勒系数，而是携带着**整张紧流形 $M$ 全局拓扑与几何信息**的指纹！

现在，Schoen 在小过渡球壳 $r \in [\rho, 2\rho]$ 上，把内侧（$r \le \rho$）的重标度标准气泡 $(2\lambda)^{\frac{n-2}{2}}\big(\frac{1}{\lambda^2 + r^2}\big)^{\frac{n-2}{2}} \approx (2\lambda)^{\frac{n-2}{2}} r^{2-n}$ 与外侧（$r \ge 2\rho$）的同幅格林尾迹 $(2\lambda)^{\frac{n-2}{2}} G_p(x)$ 光滑焊接成全局测试函数 $\Psi_{\lambda, \rho}(x)$！因为内外两侧的主项 $(2\lambda)^{\frac{n-2}{2}} r^{2-n}$ **一模一样**，原本致命的截断阶跃误差瞬间归零；而在外侧区域 $M \setminus B_{2\rho}(p)$ 上，$L_g G_p = 0$ 使体能量化为内球面 $\partial B_\rho(p)$ 上的边界通量积分 $\int_{\partial B_\rho} G_p \partial_\nu G_p\,dS$！将式（24.36）代入该球面通量：$\big(r^{2-n} + A(p)\big)\cdot \big(-(n-2)r^{1-n}\big) = -(n-2)r^{3-2n} - (n-2)A(p) r^{1-n}$，乘以球面积 $\omega_n r^{n-1}$ 后，$r^{1-n}\cdot r^{n-1} = 1$ **恰好给出与半径无关的常数项修正**！精确收集首阶项（先取 $\lambda \ll \rho \ll 1$），Schoen 算出了石破天惊的全局能量展开公式：

$$\mathcal{Q}_g[\Psi_{\lambda, \rho}] = \Lambda(S^n, [g_{S^n}]) - \gamma_n\, A(p)\, \lambda^{n-2} + o(\lambda^{n-2}) \qquad (\gamma_n > 0) \tag{24.37}$$

全场屏息凝神——请看式（24.37）！原本在低维兴风作浪的坏阶次 $\lambda^{n-2}$，如今非但不再是破坏性的截断噪声，反而摇身一变成为承载全局常数 $-A(p)$ 的主力战车！**只要能证明常数 $A(p) > 0$ 严格为正，立得 $\mathcal{Q}_g[\Psi_{\lambda,\rho}] < \Lambda(S^n)$，Yamabe 问题当场告破！**

可凭什么一个椭圆算子格林函数展开里的零阶常数 $A(p)$ 必然是正数？！单靠纯偏微分方程极值原理根本证不出 $A(p) > 0$（事实上在圆球面 $(S^n, g_{S^n})$ 上用共形法坐标拉平北极邻域后，格林函数就是精确的 $r^{2-n} + 0$，此时 $A(p) = 0$！）。

就在这里，Schoen 挥出了二十世纪几何分析最华丽的一剑——**把刺穿一点的紧致流形 $M \setminus \{p\}$ 赋予格林函数共形放大度量，直接翻译成一个广义相对论渐近平坦引力宇宙！**

在穿孔流形 $M \setminus \{p\}$ 上定义完备共形吹胀度量：

$$\hat{g} := G_p^{\frac{4}{n-2}}\, g \tag{24.38}$$

这具新度量 $\hat{g}$ 具有两条不可思议的物理属性：
1. **全宇宙真空零局部能量密度**：在除奇点 $p$ 以外的整个空间 $M \setminus \{p\}$ 上，因为 $L_g G_p = 0$，直接套用共形数量曲率公式（24.22）（将 $u$ 取为 $G_p$），立即得到新度量的数量曲率在全空间**恒等于零：$R_{\hat{g}} \equiv 0$**！在爱因斯坦场方程（24.19）的字典里，这意味着这个宇宙处处是局部物质能量密度为零（满足非负主能量条件 $R_{\hat{g}} \ge 0$）的纯引力场！
2. **奇点 $p$ 被吹胀成渐近平坦的空间无穷远，且 $A(p)$ 正是宇宙的总引力质量（ADM 质量）！** 当 $x \to p$（$r = |x| \to 0$）时，$G_p(x) \sim r^{2-n} \to +\infty$ 将无穷小穿孔吹胀成喇叭口无穷远端。实施第 5 章 §5.4 的**开尔文球面反演坐标变换（Kelvin Inversion）** $y = \frac{x}{|x|^2}$，令远场半径 $R := |y| = \frac{1}{r} \to +\infty$！由于欧氏线元在反演下满足 $\sum_{i=1}^n (dx^i)^2 = R^{-4}\sum_{i=1}^n (dy^i)^2$，将其与格林函数展开（24.36）的 $\frac{4}{n-2}$ 次幂相乘：
   $$\begin{aligned}
   \hat{g} &= \Big( R^{n-2} + A(p) + O(R^{-1}) \Big)^{\frac{4}{n-2}} \cdot \Big( R^{-4}\delta_{ij} + O(R^{-6}) \Big) dy^i dy^j \\
   &= R^4\left( 1 + \frac{A(p)}{R^{n-2}} + O(R^{1-n}) \right)^{\frac{4}{n-2}} R^{-4}\delta_{ij}\,dy^i dy^j \\
   &= \left( 1 + \frac{4}{n-2}\frac{A(p)}{|y|^{n-2}} + O(|y|^{1-n}) \right)\delta_{ij}\,dy^i dy^j, \qquad |y| \to +\infty \tag{24.39}
   \end{aligned}$$
   **$R^4$ 与 $R^{-4}$ 分毫不差完全抵消！** 请将三维（$n = 3$）时的远场度量 $\hat{g}_{ij}(y) = \big(1 + \frac{4 A(p)}{|y|} + O(|y|^{-2})\big)\delta_{ij}$ 与广义相对论中质量为 $m$ 的史瓦西黑洞（Schwarzschild Spacetime）各向同性空间切片度量 $\big(1 + \frac{m}{2|y|}\big)^4 \delta_{ij} = \big(1 + \frac{2m}{|y|} + O(|y|^{-2})\big)\delta_{ij}$ 逐项对照！两者如出一辙——常数 $A(p)$ 只差一个正比例系数就是这个渐近平坦时空的 **Arnowitt–Deser–Misner（ADM）总引力质量 $m_{\mathrm{ADM}} = \frac{2(n-1)}{n-2}A(p)$**（在 $n=3$ 时 $m_{\mathrm{ADM}} = 2 A(p)$）！

而就在五年之前的 1979 年，Schoen 本人与丘成桐（Shing-Tung Yau）刚刚利用极小超曲面变分稳定性（紧接着 Edward Witten 于 1981 年利用旋量 Dirac 算子和谐波旋量分部积分）证明了广义相对论中最深刻的基石定理——**正质量定理（Positive Mass Theorem）**：

> **【广义相对论正质量定理（Schoen–Yau 1979, Witten 1981）】** *任何局部物质能量密度非负（$R_{\hat{g}} \ge 0$）的完备渐近平坦黎曼流形 $(M^n_{\mathrm{AF}}, \hat{g})$，其无穷远总引力质量必满足 **$m_{\mathrm{ADM}} \ge 0$**（即不存在总质量为负的反引力孤立系统！）；并且等号 **$m_{\mathrm{ADM}} = 0$ 成立当且仅当该空间全局等距于空无一物的平坦欧氏空间 $(\mathbb{R}^n, \delta)$**！*

逻辑链条在电光火石间合拢：如果 $A(p) = 0$，正质量定理的刚性部分断言 $(M \setminus \{p\}, \hat{g})$ 全局等距于平坦欧氏空间 $(\mathbb{R}^n, \delta)$，把无穷远单点 $\{p\}$ 重新紧化回去便意味着原流形 $(M, g)$ 与标准圆球面 $(S^n, g_{S^n})$ 共形微分同胚！因此，对一切不共形等价于圆球面的紧流形，**必然严格有 $A(p) > 0$**，代入式（24.37）立即锁定 $\Lambda(M, [g]) < \Lambda(S^n)$！

**定理 24.3（Yamabe–Trudinger–Aubin–Schoen 定理，1960–1984）** 在任意维数 $n \ge 3$ 的紧致连通无边光滑黎曼流形 $(M^n, g)$ 上，总存在严格正光滑函数 $u \in C^\infty(M)$ 在共形类 $[g]$ 中极小化 Yamabe 商 $\mathcal{Q}_g[u] = \Lambda(M, [g])$，从而共形度量 $\tilde{g} = u^{\frac{4}{n-2}} g$ 在 $M$ 上处处具有**常数量曲率**！进一步地，$\Lambda(M, [g]) \le \Lambda(S^n, [g_{S^n}])$，且等号成立**当且仅当** $(M^n, g)$ 与标准圆球面 $(S^n, g_{S^n})$ 共形微分同胚。

> **【延伸视野：高维 Yamabe 解集紧性与 24 维的维数惊雷！】**
> 既然圆球面以外的闭流形都满足 $\Lambda(M,[g]) < \Lambda(S^n)$，极小元不会爆破，那么常数量曲率方程（24.22）的**全体正光滑解（包括非极小的鞍点解！）**是否构成 $C^2(M)$ 中的紧集？Schoen 曾猜想：对一切非共形圆球面的闭流形，全体单位体积常数量曲率共形度量集都是紧的！令人震惊的是，正如第 22 章 §22.2 极小曲面 Bernstein 定理在 $n = 8$ 突然崩塌一样，历经二十余年攻坚，Khuri–Marques–Schoen（2009）证明了在**维数 $3 \le n \le 24$** 时（假设正质量定理）解集确实**严格紧致**；然而 Simon Brendle（2008）与 Brendle–Marques（2009）竟然在 **维数 $n \ge 25$** 的光滑闭流形上显式构造出了多项式外尔张量退化点，使高能量鞍点解序列激发出无穷串爆破气泡——**紧性恰恰在第 25 维轰然破裂**！偏微分方程与高维空间几何之间微妙入骨的纠缠，在此展现得淋漓尽致。

![图 24.3：Schoen 正质量破局图解——局部气泡嫁接格林函数尾迹与 Kelvin 反演渐近平坦引力时空 $(M \setminus \{p\}, \hat{g})$](./img/fig_24_3.png)

*图 24.3：Schoen（1984）运用广义相对论正质量定理攻克低维与局部共形平坦 Yamabe 问题的几何路线。(a) 将局部 Aubin–Talenti 气泡平滑焊接至全局共形格林函数 $G_p$，消除粗暴截断误差并提取全局常数项 $A(p)$；(b) 赋予穿孔流形吹胀度量 $\hat{g} = G_p^{4/(n-2)}g$，将穿孔点 $p$ 反演展平为无穷远渐近平坦端面，由 $R_{\hat{g}}\equiv 0$ 与正质量定理锁定 $A(p) \propto m_{\mathrm{ADM}} > 0$，从而严格压低 $\Lambda(M,[g]) < \Lambda(S^n)$。*

---

## 24.3 完全非线性椭圆旗舰：Monge–Ampère 方程、高斯曲率与 Alexandrov 广义几何解

### 24.3.1 从外蕴高斯曲率到完全非线性 Monge–Ampère 方程：为什么唯独凸锥才是椭圆世界？

在前两节中，我们通过共形伸缩度量标尺研究了内蕴数量曲率：尽管二维高斯曲率方程（24.5）与高维 Yamabe 方程（24.22）具有惊心动魄的临界非线性项，但它们的最高阶二阶导数部分依然是温顺的**线性**拉普拉斯算子 $-\Delta_g u$（半线性椭圆方程）。现在，让我们把目光投向二阶偏微分方程皇冠上最险峻的山峰——**完全非线性偏微分方程（Fully Nonlinear PDEs）**，其当之无愧的旗舰原型，正是诞生于 18 世纪末蒙日（Gaspard Monge, 1784）与安培（André-Marie Ampère, 1820）研究曲面微分几何时的 **Monge–Ampère 方程**。

回到欧氏空间 $\mathbb{R}^{n+1}$ 中由光滑函数图像张成的超曲面 $\Gamma_u = \{(x, u(x)) : x \in \Omega \subset \mathbb{R}^n\}$。在第 22 章 §22.1 中，肥皂膜表面张力平衡要求超曲面的 $n$ 个主曲率**算术平均（迹）**为零（平均曲率 $H = \frac{1}{n}(\kappa_1 + \cdots + \kappa_n) = 0$），导出了关于二阶导数线性的拟线性极小曲面方程。如果我们改问一个刚度强得多的几何问题：**指定超曲面在每一点处的 $n$ 个主曲率乘积——即高斯–克罗内克曲率（Gauss–Kronecker Curvature） $K(x) = \kappa_1(x)\kappa_2(x)\cdots\kappa_n(x)$（例如受气压支撑的凸穹顶壳体，或将一块平整金属板冲压成指定外凸曲率的曲面），高度函数 $u(x)$ 服从什么偏微分方程？**

让我们用最直观的**高斯球面法映射（Gauss Map）面积比几何**三行写出公式，无需陷入繁琐的第二基本形式指标丛林！在 $\Gamma_u$ 每一点 $(x, u(x))$ 处，指向斜上方的单位法向量为

$$\mathbf{N}(x) = \frac{\big(-\nabla u(x),\, 1\big)}{\sqrt{1 + |\nabla u(x)|^2}} \in S^n_+ \subset \mathbb{R}^{n+1}$$

根据高斯曲率的内蕴/外蕴几何定义，$K(x)$ 恰为高斯映射 $\mathbf{N} : \Gamma_u \to S^n_+$ 将无穷小曲面片 $d\sigma_u = \sqrt{1 + |\nabla u(x)|^2}\,dx$ 推前到单位上半球面 $S^n_+$ 上所张开的**有向立体角面积元 $d\omega(\mathbf{N})$ 与原曲面面积元 $d\sigma_u$ 之比**！为了算清立体角 $d\omega(\mathbf{N})$，从球心 $(0,\dots,0)$ 出发将上半球面 $S^n_+$ 沿径向中心投影（Gnomonic Projection）到北极切超平面 $\{z = 1\}$ 上：点 $\mathbf{N} = \frac{(-p, 1)}{\sqrt{1 + |p|^2}}$ 刚好落在切平面坐标 $p = \nabla u(x) \in \mathbb{R}^n$ 处！中心投影下单位球面立体角密度为熟知的 $\frac{dp}{(1 + |p|^2)^{(n+1)/2}}$，而换元 $p = \nabla u(x)$ 的雅可比行列式正是 Hessian 矩阵 $D^2 u = (\partial_{x_i x_j}^2 u)_{1\le i,j\le n}$ 的行列式 $\det(D^2 u(x))\,dx$！将立体角元除以曲面面积元 $\sqrt{1 + |\nabla u|^2}\,dx$，瞬间导出超曲面高斯曲率方程：

$$K(x) = \frac{d\omega(\mathbf{N})}{d\sigma_u} = \frac{\det\big(D^2 u(x)\big)}{\big(1 + |\nabla u(x)|^2\big)^{\frac{n+2}{2}}} \tag{24.40}$$

将其推广为更一般右端项，便得到标准完全非线性 **Monge–Ampère 方程**：

$$\det\big(D^2 u(x)\big) = f\big(x, u(x), \nabla u(x)\big), \qquad x \in \Omega \subset \mathbb{R}^n \tag{24.41}$$

请看左端算子 $F(D^2 u) := \det(D^2 u)$：二阶偏导数不再像拉普拉斯算子那样平起平坐地相加，而是 $n$ 个二阶偏导数纠缠相乘！在二维平面 $n = 2$ 上，它展开为 $\partial_{x_1}^2 u\,\partial_{x_2}^2 u - (\partial_{x_1 x_2}^2 u)^2 = f$；在三维空间 $n = 3$ 上则是六项三次乘积的代数和。

这里立刻跳出一个关乎方程生死的根本发问：**在第 4 章 §4.2 的分类体系中，Monge–Ampère 方程 $\det(D^2 u) = f(x) > 0$ 是椭圆型偏微分方程吗？**

答案令人警醒：**孤立地看方程本身，它根本不是无条件椭圆的！它的椭圆性完全取决于解函数 $u$ 自身所处的几何函数锥！**

让我们严格计算完全非线性算子 $F(M) = \det M$ 在某光滑解 $u \in C^2(\Omega)$ 处沿无穷小微扰 $w \in C_c^\infty(\Omega)$ 的一阶变分线性化算子（主象征生成元）。由线性代数著名的 **Jacobi 行列式求导恒等式**，对任意可逆矩阵 $M$ 与微扰矩阵 $H$，有 $\left.\frac{d}{ds}\right|_{s=0}\det(M + sH) = \operatorname{tr}\big((\operatorname{cof} M)^\top H\big)$，其中 $\operatorname{cof} M := (\det M) M^{-\top}$ 是代数余子式构成的**伴随余子式矩阵（Cofactor Matrix）**。因 Hessian 矩阵 $D^2 u$ 对称，线性化二阶微分算子精确表为：

$$\mathcal{L}_u w := \left.\frac{d}{ds}\right|_{s=0} \det\big(D^2 u + s D^2 w\big) = \sum_{i,j=1}^n A^{ij}(x)\,\partial_{x_i x_j}^2 w, \qquad A(x) := \operatorname{cof}\big(D^2 u(x)\big) \tag{24.42}$$

按照第 4 章 §4.2 的定义，完全非线性方程 $F(D^2 u) = f$ 在解 $u$ 处称为**（退化）椭圆的**，当且仅当其线性化系数矩阵 $A(x) = \operatorname{cof}(D^2 u(x))$ 正定（或半正定）（注意为匹配全书 $-\Delta \ge 0$ 椭圆正算子约定，可将方程等价写为 $-\det(D^2 u) + f = 0$，其负线性化算子 $-\mathcal{L}_u$ 正定当且仅当 $\operatorname{cof}(D^2 u) > 0$）。在正交主轴坐标系下将对称矩阵 $D^2 u(x)$ 对角化为特征值（近似主曲率）$\operatorname{diag}(\lambda_1, \lambda_2, \dots, \lambda_n)$，则余子式矩阵 $\operatorname{cof}(D^2 u(x))$ 同时对角化，其第 $k$ 个特征值恰为其余 $(n-1)$ 个主曲率的乘积：

$$\mu_k(x) = \prod_{j \neq k} \lambda_j(x) = \frac{\det\big(D^2 u(x)\big)}{\lambda_k(x)}, \qquad k = 1, \dots, n \tag{24.43}$$

仔细审视式（24.43），三幅截然不同的几何画卷豁然洞开：

**命题 24.2（Monge–Ampère 方程的凸锥椭圆性铁律与双曲蜕变陷阱）** 设 $u \in C^2(\Omega)$ 满足 $\det(D^2 u(x)) = f(x)$。
1. **严格凸函数锥上的正定椭圆性（$f(x) > 0$）**：若 $u$ 是**严格凸函数**（即 $D^2 u(x) > 0$，所有特征值 $\lambda_1, \dots, \lambda_n > 0$），则余子式矩阵 $\operatorname{cof}(D^2 u(x))$ 的所有特征值 $\mu_k > 0$，方程在 $u$ 处是**严格椭圆的**！（注：在偶维数 $n = 2m$ 下，若 $u$ 严格凹 $D^2 u < 0$，亦有 $\det(D^2 u) > 0$，此时 $\operatorname{cof}(D^2 u) < 0$ 负定，令 $\tilde{u} = -u$ 即化归严格凸函数；而在奇维数 $n = 2m+1$ 下严格凹函数满足 $\det(D^2 u) < 0$）。
2. **二维负高斯曲率马鞍面上的双曲蜕变（$n = 2,\ f(x) < 0$）**：在二维中 $\operatorname{cof}\begin{pmatrix} u_{11} & u_{12} \\ u_{12} & u_{22} \end{pmatrix} = \begin{pmatrix} u_{22} & -u_{12} \\ -u_{12} & u_{11} \end{pmatrix}$，其行列式 $\det(\operatorname{cof} D^2 u) = \det(D^2 u) = f(x) < 0$！此时两个特征值 $\lambda_1 > 0 > \lambda_2$ 异号，算子瞬间蜕变为**双曲型波动算子**！其实特征曲线（满足主象征 $u_{22} dx_2^2 + \dots \iff d^2 u(dx) = 0$）正是马鞍曲面上法曲率为零的**渐近线网（Asymptotic Curves）**（直接呼应第 16 章 §16.5 常负曲率伪球面导出双曲型 Sine–Gordon 孤子方程！）。
3. **高维正右端项下的伪椭圆洛伦兹陷阱（$n \ge 3,\ f(x) > 0$）**：当空间维数 $n \ge 3$ 时，**仅仅要求右端项 $f(x) > 0$ 根本不足以保证椭圆性！** 例如在三维空间 $n = 3$ 中取二次马鞍函数 $u(x_1, x_2, x_3) = \frac{1}{2}(x_1^2 - x_2^2 - x_3^2)$：$D^2 u = \operatorname{diag}(1, -1, -1)$ 满足 $\det(D^2 u) = 1\cdot(-1)\cdot(-1) = +1 > 0$，但其余子式矩阵为 $\operatorname{cof}(D^2 u) = \operatorname{diag}(+1, -1, -1)$，具有 $(+, -, -)$ 洛伦兹时空号差，是一个彻头彻尾的**三维双曲波动方程**！

> **【几何透视：把函数限制在凸锥里求解——几何约束与 PDE 类型的共生】**
> 命题 24.2 给出了完全非线性几何 PDE 的第一条黄金戒律：在研究椭圆型 Monge–Ampère 方程 $\det(D^2 u) = f > 0$ 时，**“$u$ 是凸函数（$D^2 u \ge 0$）”绝不是求解之后附赠的性质，而是必须写进未知函数空间定义里的先验几何通行证**！一旦离开凸函数锥 $\mathcal{C}(\Omega)$（这在牛顿迭代数值计算中极易因步长过大而意外发生！），椭圆极值原理与光滑正则性将在瞬间灰飞烟灭。

![图 24.4：Monge–Ampère 算子的余子式椭圆锥 $\{D^2 u > 0\}$——正曲率碗面（椭圆）vs 负曲率马鞍面（双曲特征渐近网）](./img/fig_24_4.png)

*图 24.4：Monge–Ampère 方程 $\det(D^2 u) = f$ 的算子类型几何肖像（命题 24.2）。(a) 严格凸曲面的高斯球面法映射雅可比；(b) 三维特征值空间中 $\lambda_1\lambda_2\lambda_3 = 1$ 的四叶曲面，揭示唯有限制在正凸锥 $\{D^2 u > 0\}$ 上线性化余子式矩阵 $\operatorname{cof}(D^2 u)$ 才正定椭圆，其余正行列式分支皆具洛伦兹双曲号差；(c) 二维负曲率马鞍面蜕变为双曲方程，其两组实特征曲线恰为曲面上的直纹渐近线。*

---

### 24.3.2 无需二阶导数的几何奇迹：次微分法映射 $\partial u$ 与 Alexandrov 测度弱解

明确了未知函数必须居住在凸函数空间 $\mathcal{C}(\Omega)$ 中之后，第二个严峻挑战接踵而至：当右端项 $f$ 不光滑（例如点光源或分片常数密度），或者在证明存在性的极限过程中，一列光滑凸函数 $\{u_k\}$ 一致收敛到一个带有尖顶或折棱的一般凸函数 $u \in \mathcal{C}(\Omega)$（比如倒立的冰激凌圆锥 $u(x) = k|x|$，或埃及金字塔多面体）时，二阶导数 $D^2 u$ 在尖点与棱线上根本不存在，我们该**如何定义 $\det(D^2 u) = f$ 的弱解**？

请注意，第 10 章与第 12 章百试百灵的“乘光滑检验函数 $\varphi \in C_c^\infty(\Omega)$ 分部积分”套路在这里遭遇滑铁卢：虽然二维行列式可勉强改写为散度 $\partial_{x_1}(u_{x_1} u_{x_2 x_2}) - \partial_{x_2}(u_{x_1} u_{x_1 x_2})$，但在一般维数 $n \ge 3$ 下，当 $u$ 仅是连续凸函数（由凸性自动局部 Lipschitz，即 $\nabla u \in L^\infty_{\mathrm{loc}}$，但二阶分布导数只是测度而非函数！）时，$n$ 个测度的乘积在 Schwartz 分布意义下（第 10 章 §10.2 不可能定理）**完全没有代数定义**！

20 世纪苏联几何学派巨擘亚历山德罗夫（A. D. Alexandrov, 1942–1958）没有在导数符号里打转，而是回归式（24.40）背后的立体角/斜率体积本源，创造了一套美得令人窒息的**纯几何无导数弱解理论**！

先看光滑严格凸函数 $u \in C^2(\Omega)$（$D^2 u > 0$）：由于 $u$ 严格凸，其梯度映射 $x \mapsto p = \nabla u(x)$ 是从 $\Omega$ 到斜率空间 $\mathbb{R}^n$ 的单射微分同胚！因此对 $\Omega$ 内**任意** Borel 子集 $E \subset \Omega$，多元微积分换元雅可比公式直接表明：

$$\int_E \det\big(D^2 u(x)\big)\,dx = \int_{\nabla u(E)} 1\,dp = \big|\nabla u(E)\big| \tag{24.44}$$

请把式（24.44）大声读出来：**$\det(D^2 u)$ 在集合 $E$ 上的积分，不多不少，正好等于 $E$ 上所有切超平面斜率向量在 $\mathbb{R}^n$ 中扫出的 $n$ 维欧氏体积（Lebesgue 测度）！**

哪怕凸函数 $u$ 在某点 $x_0$ 长出了尖角（不可微），它虽然没有唯一的切超平面，但拥有一整束从下方稳稳托住它的**支撑超平面（Supporting Hyperplanes，第 3 章 §3.4）**！把所有支撑超平面的斜率收集起来，梯度映射就自然延拓成了集值映射！

**定义 24.1（凸函数次微分法映射 $\partial u$、Monge–Ampère 测度 $\mu_u$ 与 Alexandrov 广义解）** 设 $\Omega \subset \mathbb{R}^n$ 为开集，$u : \Omega \to \mathbb{R}$ 为连续凸函数。
1. **次微分法映射（Subdifferential / Normal Mapping）**：在任意点 $x_0 \in \Omega$ 处，定义 $u$ 的次微分为全体全局支撑超平面斜率构成的闭凸集：
   $$\partial u(x_0) := \Big\{ p \in \mathbb{R}^n : u(x) \ge u(x_0) + p \cdot (x - x_0),\ \forall x \in \Omega \Big\} \tag{24.45}$$
   （注：由于 $u$ 在凸集或局部邻域上为凸函数，局部支撑条件与全局支撑条件完全等价；在 $u$ 可微点处 $\partial u(x_0) = \{\nabla u(x_0)\}$ 退化为单点集）。对任意子集 $E \subset \Omega$，记其斜率像集为 $\partial u(E) := \bigcup_{x \in E} \partial u(x) \subset \mathbb{R}^n$。
2. **Monge–Ampère 测度**：定义集函数
   $$\mu_u(E) := \big|\partial u(E)\big| \qquad (\forall \text{ Borel 集 } E \subset \Omega) \tag{24.46}$$
   其中 $|\cdot|$ 表示 $\mathbb{R}^n$ 上的 $n$ 维 Lebesgue 测度。可以严格证明 $\mu_u$ 是 $\Omega$ 上的一个局部有限正 Borel 根测度！
3. **Alexandrov 广义几何解**：给定非负 Borel 测度 $\nu$（特别地，对可积非负函数 $f \in L^1(\Omega), f \ge 0$，取 $d\nu = f(x)\,dx$），称凸函数 $u$ 为方程 $\det(D^2 u) = \nu$ 在 $\Omega$ 内的 **Alexandrov 解**，若作为 Borel 测度恒有 $\mu_u = \nu$，即对一切 Borel 集 $E \subset \Omega$ 成立 $|\partial u(E)| = \nu(E)$。

> **【几何透视：为什么不同点共享同一个斜率不会破坏测度的可数可加性？】**
> 敏锐的读者一定会问：如果凸函数图像上有一段平坦折线段（比如圆柱槽底或金字塔棱边），两个不同点 $x_1 \neq x_2$ 可能拥有同一张支撑超平面（即 $\partial u(x_1) \cap \partial u(x_2) \neq \emptyset$），这会不会导致将不交集合并起来时斜率重叠、使 $\mu_u(E_1 \cup E_2) < \mu_u(E_1) + \mu_u(E_2)$ 破坏测度可加性？
> 答案展现了对偶几何的极致精巧！何时斜率 $p \in \mathbb{R}^n$ 会同时属于两个不同点 $x_1 \neq x_2$ 的次微分 $\partial u(x_1) \cap \partial u(x_2)$？根据第 3 章 §3.4 的 **Legendre–Fenchel 对偶变换** $u^*(p) := \sup_{x \in \Omega}(p\cdot x - u(x))$，$p \in \partial u(x_i) \iff x_i \in \partial u^*(p)$！因此，若同一个 $p$ 对应不止一个原像点 $x_1 \neq x_2$，则对偶凸函数 $u^*$ 在点 $p$ 处必然包含整条线段 $[x_1, x_2] \subset \partial u^*(p)$，这意味着 **$u^*$ 在点 $p$ 处不可微**！然而 $u^*$ 本身是凸函数（局部 Lipschitz 连续），根据实分析 **Rademacher 定理**，局部 Lipschitz 函数不可微点的全体在 $\mathbb{R}^n$ 中是一个 **$n$ 维 Lebesgue 零测集**！换言之，所有发生斜率重叠的“坏斜率”合起来总体积严格等于 $0$，从而 $\mu_u$ 毫厘不差满足测度可数可加性！

让我们立刻拿最经典的**尖顶圆锥面 $u(x) = k |x|\ (k > 0,\ x \in B_1(0) \subset \mathbb{R}^n)$** 来试剑，体验 Alexandrov 定义无需二阶导数的威力：
- **在除顶点以外的光滑锥面 $x \in B_1(0) \setminus \{0\}$ 上**：$u$ 处处光滑可微，$\nabla u(x) = k \frac{x}{|x|}$ 全部落在半径为 $k$ 的 $(n-1)$ 维球面 $\partial B_k(0) \subset \mathbb{R}^n$ 上！因为二维/高维球壳在 $\mathbb{R}^n$ 中的 **$n$ 维体积恒等于零**（$|\partial B_k(0)| = 0$，几何上圆锥侧面沿母线方向是直纹可展曲面，径向主曲率为 $0$，故高斯曲率处处为 $0$！），立得 $\mu_u(B_1(0) \setminus \{0\}) = 0$！
- **在唯一不可微的圆锥尖顶 $x = 0$ 处**：哪些斜率 $p \in \mathbb{R}^n$ 满足 $k|x| \ge 0 + p\cdot x\ (\forall x)$？由 Cauchy–Schwarz 不等式，这当且仅当 $|p| \le k$！也就是说，顶点单点集的次微分像集恰好填满了**整颗半径为 $k$ 的实心闭球** $\partial u(0) = \bar{B}_k(0)$！于是圆锥的 Monge–Ampère 测度精确等于集中在原点的 Dirac 点质量：
  $$\mu_{k|x|} = \big|\bar{B}_k(0)\big|\,\delta_0 = \frac{\omega_n}{n} k^n\,\delta_0 \tag{24.47}$$
  没有求过哪怕一次二阶导数，一顶圆锥尖角所凝聚的全部高斯曲率便被精确称量出来！（顺带一提，当右端项 $f \in C^0(\Omega)$ 连续且严格正时，可以证明凸函数 $u$ 是 Alexandrov 测度解**当且仅当**它是第 15 章 §15.2 意义下用光滑凸探针测试的 **Crandall–Lions 粘性解**，两大现代广义解框架在此殊途同归！）

---

### 24.3.3 平行超平面推升几何：Alexandrov 极值原理与比较唯一性

在线性椭圆理论（第 5 章与第 13 章）中，极值原理是支撑唯一性与先验估计的擎天柱。对于连二阶导数都不存在的 Alexandrov 凸几何解，极值原理不仅没有削弱，反而升华为一个极其优美且带有显式几何常数的**圆锥体积夹逼不等式**——这不仅是 Monge–Ampère 理论的基石，更是后来非散度型粗糙系数线性椭圆方程 **Alexandrov–Bakelman–Pucci（ABP）极值原理**的直接母体！

**定理 24.4（Alexandrov 凸函数几何极值原理）** 设 $\Omega \subset \mathbb{R}^n$ 是有界凸开集，直径记为 $D := \operatorname{diam}(\Omega)$。若连续凸函数 $u \in C^0(\bar{\Omega})$ 在边界上满足 $u|_{\partial\Omega} = 0$（由凸性知在 $\Omega$ 内 $u \le 0$），则对区域内部任意一点 $x_0 \in \Omega$，其下陷深度 $|u(x_0)| = -u(x_0)$ 严格受全局 Monge–Ampère 总质量与点到边界距离 $\operatorname{dist}(x_0, \partial\Omega)$ 的乘积控制：

$$\big|u(x_0)\big|^n \le \frac{n}{|B_1^{(n-1)}|}\, (\operatorname{diam}\Omega)^{n-1}\, \operatorname{dist}(x_0, \partial\Omega)\, \mu_u(\Omega) \tag{24.48}$$

其中 $|B_1^{(n-1)}|$ 为 $(n-1)$ 维单位球体积（如二维 $n = 2$ 时 $|B_1^{(1)}| = 2$，系数为 $1$；三维 $n = 3$ 时 $|B_1^{(2)}| = \pi$，系数为 $\frac{3}{\pi}$）。

**【证明几何策略 / 倒置圆锥与平行平面下推法】**
想象把一块弹性凸布袋口绷在水平边框 $\partial\Omega \times \{0\}$ 上，在内部点 $x_0$ 处向下拽到深度 $u(x_0) = -M < 0$。以顶点 $(x_0, -M)$ 为尖端、以水平边界 $\partial\Omega \times \{0\}$ 为底口，张开一顶**倒置几何棱锥 $\mathcal{K}$**！由凸性，真实凸曲面 $z = u(x)$ 必然整体悬在棱锥 $\mathcal{K}$ 下方（或相贴）。现在，任取一张在尖端 $(x_0, -M)$ 从下方托住棱锥 $\mathcal{K}$ 的支撑超平面 $z = \ell_p(x)$，将这张平面保持斜率 $p$ 不变**平行向下平移**，直到它即将脱离凸曲面 $z = u(x)$ 的最后一刹那！既然在边界 $\partial\Omega$ 上 $u = 0 \ge \ell_p$，最后接触点 $\bar{x}$ **绝对不可能跑去边界，必定落在开集 $\Omega$ 内部**！这意味着棱锥尖端张开的**整束斜率 $\partial\mathcal{K}(x_0)$ 百分之百被凸曲面内部的次微分集 $\partial u(\Omega)$ 吞入腹中**！尤其当 $x_0$ 紧贴某侧边界（距离 $d \ll D$）时，棱锥在朝向最近边界的那一侧壁面变得近乎垂直陡峭，斜率在法向一口气横跨 $[0, M/d]$ 的巨大区间，迫使 $|\partial\mathcal{K}(x_0)| \propto \frac{M^n}{d D^{n-1}} \le \mu_u(\Omega)$，一行锁定式（24.48）！

**证明** 若 $u(x_0) = 0$ 则不等式平凡成立。下设 $M := -u(x_0) > 0$，记 $d := \operatorname{dist}(x_0, \partial\Omega) > 0$，并在紧边界 $\partial\Omega$ 上取距离 $x_0$ 最近的点 $z_* \in \partial\Omega$，使 $|z_* - x_0| = d$。
由于 $\Omega$ 是凸集且 $z_* \in \partial\Omega$，由凸集支撑超平面定理，在 $z_*$ 处存在指向 $\Omega$ 外部的单位外法向量 $\boldsymbol{\nu} \in S^{n-1}$，使得对一切 $x \in \bar{\Omega}$ 成立 $(x - z_*)\cdot\boldsymbol{\nu} \le 0$。结合 Cauchy–Schwarz 不等式 $(z_* - x_0)\cdot\boldsymbol{\nu} \le |z_* - x_0||\boldsymbol{\nu}| = d$，对一切 $x \in \bar{\Omega}$ 恒有单侧投影上界：

$$(x - x_0)\cdot\boldsymbol{\nu} = (x - z_*)\cdot\boldsymbol{\nu} + (z_* - x_0)\cdot\boldsymbol{\nu} \le 0 + d = d \tag{24.49}$$

作正交旋转坐标系使外法向对齐第一坐标轴 $\boldsymbol{\nu} = e_1$，将任意斜率向量写为 $p = (p_1, p') \in \mathbb{R} \times \mathbb{R}^{n-1}$。在斜率空间 $\mathbb{R}^n$ 中考察如下显式半圆锥体：

$$\Sigma_M := \Big\{ p = (p_1, p') \in \mathbb{R}^n : p_1 > 0,\;\; p_1 d + |p'| D < M \Big\} \tag{24.50}$$

任取 $p \in \Sigma_M$，构造过点 $(x_0, -M)$ 的仿射线性函数 $\ell_p(x) := -M + p\cdot(x - x_0)$。对边界上任意点 $x \in \partial\Omega$，由式（24.49）有 $x_1 - x_{0,1} \le d$，且因 $p_1 > 0$ 有 $p_1(x_1 - x_{0,1}) \le p_1 d$；同时横向距离满足 $|x' - x_0'| \le |x - x_0| \le D$。于是对一切 $x \in \partial\Omega$：

$$\ell_p(x) = -M + p_1(x_1 - x_{0,1}) + p'\cdot(x' - x_0') \le -M + p_1 d + |p'| D < 0 = u(x)$$

即在紧集边界 $\partial\Omega$ 上严格有 $u - \ell_p > 0$，而在内部点 $x_0 \in \Omega$ 处 $u(x_0) - \ell_p(x_0) = -M - (-M) = 0$！因此连续函数 $u - \ell_p$ 在 $\bar{\Omega}$ 上的全局最小值 $\min_{\bar{\Omega}}(u - \ell_p) \le 0$ 必然在某个**内部点 $\bar{x} \in \Omega$** 处取到！在该极小点 $\bar{x}$ 处，对一切 $x \in \Omega$ 成立 $u(x) - \ell_p(x) \ge u(\bar{x}) - \ell_p(\bar{x})$，展开即为 $u(x) \ge u(\bar{x}) + p\cdot(x - \bar{x})$，故 **$p \in \partial u(\bar{x}) \subset \partial u(\Omega)$**！

这证明了整座斜率半圆锥完全包含在次微分像集中：$\Sigma_M \subset \partial u(\Omega)$！直接用切片积分算出半圆锥 $\Sigma_M$ 的 $n$ 维体积（对固定的 $p_1 \in (0, M/d)$，截面 $\{|p'| < \frac{M - p_1 d}{D}\}$ 是半径为 $\frac{M - p_1 d}{D}$ 的 $(n-1)$ 维球）：

$$\mu_u(\Omega) = \big|\partial u(\Omega)\big| \ge |\Sigma_M| = \int_0^{M/d} |B_1^{(n-1)}| \left(\frac{M - p_1 d}{D}\right)^{n-1} dp_1 = \frac{|B_1^{(n-1)}|}{n} \frac{M^n}{d\, D^{n-1}}$$

整理移项即得精确不等式（24.48）！$\blacksquare$

请注意式（24.48）带来的两大立竿见影的威力：
第一，若总质量 $\mu_u(\Omega) < \infty$，当内部点 $x_0 \to \partial\Omega$ 趋近边界时，$\operatorname{dist}(x_0, \partial\Omega) \to 0$ 强迫 $|u(x_0)| \lesssim \operatorname{dist}(x_0, \partial\Omega)^{1/n} \to 0$，天然给出了边界附近的 **$C^{0, 1/n}$ 一致连续模估计**！
第二，把上述平行平面下推技巧用在两个凸解的差集上，三行即可证出完全非线性 Dirichlet 边值问题的**比较原理与唯一性**！

**推论 24.1（Alexandrov 测度比较原理与唯一性）** 设 $\Omega \subset \mathbb{R}^n$ 为有界开集，$u, v \in C^0(\bar{\Omega})$ 为两个连续凸函数。若在边界上满足 $u|_{\partial\Omega} \ge v|_{\partial\Omega}$，且在 $\Omega$ 内作为 Borel 测度满足 **$\mu_u \le \mu_v$**（注意方向：正曲率测度越大，凸碗向下凹陷得越深！），则在全区域 $\bar{\Omega}$ 上必有 **$u \ge v$**！特别地，Dirichlet 问题 $\mu_u = \nu$ 于 $\Omega$、$u|_{\partial\Omega} = g$ 在连续凸函数类中至多存在唯一解（当 $\Omega$ 有界严格凸、$\nu(\Omega) < \infty$ 且 $g \in C^0(\partial\Omega)$ 时，通过多面体 Dirac 测度逼近与一致极限紧性可严格证出**唯一 Alexandrov 解必存在**！）。

**证明** 反证法：假设 $\max_{\bar{\Omega}}(v - u) > 0$。取充分大半径 $R > \sup_{x\in\Omega}|x|$ 及充分小正数 $\delta > 0$，构造微扰严格凸函数 $\tilde{v}(x) := v(x) + \delta(|x|^2 - R^2)$，使得在 $\partial\Omega$ 上仍有 $\tilde{v} \le v \le u$，而在内部某处仍满足 $\max_{\bar{\Omega}}(\tilde{v} - u) > 0$。考察非空开子集 $G := \{x \in \Omega : \tilde{v}(x) > u(x)\} \subset \Omega$：在边界 $\partial G$ 上有 $u = \tilde{v}$，而在 $G$ 内部有 $u < \tilde{v}$。
任取 $x_0 \in G$ 及任意斜率 $p \in \partial \tilde{v}(x_0)$，仿射支撑函数 $\ell(x) := \tilde{v}(x_0) + p\cdot(x - x_0)$ 在 $\partial G$ 上满足 $\ell \le \tilde{v} = u$，而在 $x_0 \in G$ 处满足 $\ell(x_0) = \tilde{v}(x_0) > u(x_0)$。故 $u - \ell$ 在紧集 $\bar{G}$ 上的最小值必在内部点 $\bar{x} \in G$ 取到；因 $u$ 在整个 $\Omega$ 上是凸函数，$u$ 在开邻域 $G$ 内点 $\bar{x}$ 处的局部支撑超平面自动是全局支撑超平面，即 $p \in \partial u(\bar{x}) \subset \partial u(G)$！于是 $\partial\tilde{v}(G) \subset \partial u(G)$，取体积得 $\mu_{\tilde{v}}(G) \le \mu_u(G)$。
但另一方面，$\tilde{v} = v + \delta(|x|^2 - R^2)$ 叠加了二次强凸项 $\delta|x|^2$（其 Hessian 为 $2\delta I$）：用磨光光滑凸函数列 $v_\varepsilon \to v$ 结合 Minkowski 行列式不等式 $\det(D^2 v_\varepsilon + 2\delta I) \ge \det(D^2 v_\varepsilon) + (2\delta)^n$ 取弱极限，必有 $\mu_{\tilde{v}}(G) \ge \mu_v(G) + (2\delta)^n |G|$。因非空开集体积 $|G| > 0$ 且 $\mu_v(G) \ge \mu_u(G)$，得出 $\mu_{\tilde{v}}(G) > \mu_u(G)$，与 $\mu_{\tilde{v}}(G) \le \mu_u(G)$ 矛盾！$\blacksquare$

![图 24.5：Alexandrov 次微分法映射 $\partial u$ 的斜率面积推前几何与圆锥支撑超平面极值包络](./img/fig_24_5.png)

*图 24.5：Alexandrov 次微分几何弱解与极值原理。(a) 凸圆锥尖顶处的支撑超平面扇簇在斜率空间扫出实心球体积 $\mu_{k|x|} = |B_k|\delta_0$，而侧壁零高斯曲率区仅映为零测球壳；(b) 倒置比较棱锥 $\mathcal{K}$ 尖端的支撑平面族 $\Sigma_M$ 平行下推后必在内部点 $\bar{x} \in \Omega$ 触碰凸曲面 $u$，由斜率半圆锥体积包含关系直接导出 Alexandrov 极值原理（定理 24.4）。*

---

## 24.4 几何光学自由曲面设计与 Caffarelli 仿射不变正则性

### 24.4.1 物理与工程现场：从车灯与光刻机定制光斑到自然传输边界 Monge–Ampère 方程

如果说 19 世纪的几何学家研究 Monge–Ampère 方程是为了理解抽象曲面的高斯曲率，那么在 21 世纪的高端光电工业中，它已经成为每天都在精密数控光学车床上运行的**核心生产力引擎**！

试想两项极具代表性的现代光学逆问题（**非成像自由曲面光学设计 Freeform Illumination Optics**）：
- **智能矩阵汽车 LED 前照灯**：一颗毫米级 LED 芯片发出的初始光强呈中心亮边缘暗的类高斯分布 $I_1(x)$，工程设计师需要切削出一块毫无旋转对称性的光滑透明非球面透镜表面 $z = h(x_1, x_2)$，将全部光线**零损耗**地折射投射到前方 $25$ 米处的路面接收屏上，既要在车道内铺出均匀矩形亮毯，又要在迎面来车驾驶员眼睛位置精准掏出一块黑暗防眩光“暗槽”！
- **极紫外（EUV）芯片光刻机匀光照明与激光定制光斑**：将激光器输出的高斯圆斑无损重塑为环形光瞳或复杂的芯片掩模定制图案 $I_2(y)$（如果像传统投影仪那样用遮光板挡掉不需要的光，不仅浪费绝大部分激光功率，还会瞬间烧毁遮光片！）。

让我们从第 3 章 §3.1 的几何光学定律出发，亲手推导出这块神奇透镜表面所服从的偏微分方程！设在水平孔径域 $\Omega \subset \mathbb{R}^2$ 上，一束沿竖直方向 $\mathbf{s}_{\mathrm{in}} = (0, 0, 1) \in \mathbb{R}^3$ 传播的准直平行光束从折射率为 $\eta_{\mathrm{opt}} > 1$（为严格遵守全书符号契约，避免与空间维数 $n$ 混淆，此处统一以 $\eta_{\mathrm{opt}}$ 记光学玻璃折射率，如有机硅胶或石英玻璃 $\eta_{\mathrm{opt}} \approx 1.5$）的平凸自由曲面透镜底面垂直射入，在玻璃内部不发生偏折，抵达上表面自由轮廓 $z = h(x_1, x_2)$ 时折射进入空气（折射率为 $1$），最终投射到上方高度 $z = L$（远场距离 $L \gg \operatorname{diam}\Omega,\ |h|$）的水平接收屏 $\Omega^* \subset \mathbb{R}^2$ 上。

1. **矢量斯涅尔折射定律（Vector Snell's Law）与梯度光线映射**：
   透镜上表面 $z = h(x)$ 指向空气一侧的单位法向量为 $\boldsymbol{\nu}_{\mathrm{lens}}(x) = \frac{(-\nabla h(x),\, 1)}{\sqrt{1 + |\nabla h(x)|^2}}$。根据费马最短光程原理，光波跨越玻璃–空气界面时切向光学动量连续，即折射出射单位光线向量 $\mathbf{s}_{\mathrm{out}} \in S^2$ 满足 $\eta_{\mathrm{opt}}\mathbf{s}_{\mathrm{in}} - \mathbf{s}_{\mathrm{out}} = \gamma_{\mathrm{opt}}\boldsymbol{\nu}_{\mathrm{lens}}$。在典型的远场准直/近轴缓变斜率机制（$|\nabla h| \ll 1$）下，$\boldsymbol{\nu}_{\mathrm{lens}} \approx (-\nabla h(x), 1)$，$\gamma_{\mathrm{opt}} \approx \eta_{\mathrm{opt}} - 1$，从而出射光线的水平偏折分量精确正比于透镜厚度负梯度的反向（注意：当透镜中央厚边缘薄如凸透镜 $h(x) = h_0 - \frac{|x|^2}{2f}$ 时，$\nabla h(x) = -\frac{x}{f}$ 指向中心，光线向内汇聚！）：
   $$\mathbf{s}_{\mathrm{out},\perp}(x) \approx (\eta_{\mathrm{opt}} - 1)\nabla h(x)$$
   光线穿过距离 $L$ 后落在接收屏 $\{z = L\}$ 上的平面落点坐标 $y = (y_1, y_2) \in \Omega^*$ 为：
   $$y(x) = x + L(\eta_{\mathrm{opt}} - 1)\nabla h(x) = \nabla u(x) \tag{24.51}$$
   其中我们引入了凸**光学势函数（Optical Potential）**：
   $$u(x) := \frac{1}{2}|x|^2 + L(\eta_{\mathrm{opt}} - 1)\, h(x) \tag{24.52}$$
   （注：即使完全不做小斜率近轴近似，在严格三维非近轴远场反射镜天线与折射透镜问题中，汪徐家 Xu-Jia Wang 1996 与 Glimm–Oliker 2003 证明光线映射精确对应球面上的广义对数型成本函数 $c(x,y) = -\ln(1 - \kappa x\cdot y)$ 最优传输，方程主部依然是纯粹的完全非线性 Monge–Ampère 行列式！）

2. **辐射度学光子能量守恒与第二类自然传输边界条件**：
   在孔径面任取无穷小光束管截面 $dx = dx_1 dx_2$，其携带的入射光功率为 $I_1(x)\,dx$。在无吸收损耗条件下，这束光全部落在接收屏上的对应像元 $dy = \big|\det D y(x)\big|\,dx = \big|\det(D^2 u(x))\big|\,dx$ 内，激发目标辐照度 $I_2(y(x))\,dy$。要求所有离开孔径 $\Omega$ 的光线恰好不重不漏铺满目标屏幕区域 $\Omega^*$（全局总能量守恒 $\int_\Omega I_1(x)\,dx = \int_{\Omega^*} I_2(y)\,dy$），且要求光线在抵达屏幕前不发生交叉折叠（对应选择凸势分支 $D^2 u > 0$！），我们得到了美妙绝伦的**自由曲面光学 Monge–Ampère 第二边值问题（Optimal Transport Boundary Value Problem）**：

   $$\left\{ \begin{aligned}
   I_2\big(\nabla u(x)\big)\,\det\big(D^2 u(x)\big) &= I_1(x), \qquad && x \in \Omega, \\
   \nabla u(\Omega) &= \Omega^*, \qquad && u \text{ 为凸函数}.
   \end{aligned} \right. \tag{24.53}$$

请品味式（24.53）中那个前所未见的边界条件 **$\nabla u(\Omega) = \Omega^*$**！这里既没有像 Dirichlet 条件那样固定透镜边缘的厚度 $u|_{\partial\Omega}$，也没有像线性 Neumann 条件那样固定法向导数 $\partial_{\boldsymbol{\nu}} u$，而是要求**梯度映射把整个源区域 $\Omega$ 全局满射到目标区域 $\Omega^*$ 上**（当解光滑时等价于将边界映为边界 $\nabla u(\partial\Omega) = \partial\Omega^*$）！正如我们将在第 27 章 §27.1 深入揭示的那样，这正是二次搬运代价下将源概率测度 $I_1(x)\,dx$ 最省力地搬运成目标测度 $I_2(y)\,dy$ 的 **Brenier 最优传输方程**——大自然的光线折射定律与蒙日搬土最优经济学，在同一个完全非线性几何方程里实现了跨世纪拥抱！

![图 24.6：现代自由曲面透镜定制光斑光学原理——斯涅尔折射偏折、光线管能量守恒与最优传输边界映射 $\nabla u(\Omega) = \Omega^*$](./img/fig_24_6.png)

*图 24.6：自由曲面定制光斑光学逆问题的 Monge–Ampère 几何建模。准直光束 $I_1(x)$ 经透镜自由表面 $z=h(x)$ 按斯涅尔定律偏折至接收屏 $y = \nabla u(x)$；无穷小光线管截面缩放比由 Hessian 行列式 $\det(D^2 u)$ 精确掌管，配合全局无损包裹条件 $\nabla u(\Omega) = \Omega^*$ 构成最优传输型完全非线性边值问题。*

---

### 24.4.2 奇点警钟与仿射重整化奇迹：Pogorelov 折痕反例 vs Caffarelli 正则性哲学

现在，光学工程师拿着设计方程（24.53）向数学家提出了一个关乎生死的加工制造问题：**如果入射光源 $I_1$ 与目标图案 $I_2$ 都是光滑严格正函数，解出来的凸透镜表面 $u(x)$ 一定处处 $C^2$ 光滑可微吗？会不会在透镜中间突然长出一道锋利的折痕棱线（导致数控金刚石车刀无法连续切削，或激发出刺眼的杂散焦散亮纹）？**

假如你凭第 13 章线性椭圆方程 $-\Delta u = f$ 的直觉脱口而出：“右端项 $C^\infty$ 光滑且严格正，内部解当然 $C^\infty$ 光滑！”——那你将重重跌进完全非线性几何最深邃的陷阱！

为什么 $-\Delta u = f$ 与 $\det(D^2 u) = f$ 的正则性机制有着天壤之别？看一眼两者的**几何对称群**：
- 拉普拉斯算子 $\Delta u = \operatorname{tr}(D^2 u)$ 的对称群是**紧致的正交旋转群 $\mathrm{O}(n)$**！正交旋转绝不改变球的扁率，任何方向都被一视同仁地控制。
- 而 Monge–Ampère 算子 $\det(D^2 u)$ 享有一个庞大得吓人的**非紧特殊线性仿射群 $\mathrm{SL}(n, \mathbb{R})$ 对称性**！对任意行列式等于 $1$ 的可逆矩阵 $A \in \mathbb{R}^{n\times n}$（$\det A = 1$，例如在三维中把 $x_1$ 轴拉长 $10^6$ 倍，同时把 $x_2, x_3$ 轴各压扁 $10^{-3}$ 倍！），令 $v(y) := u(A y)$，链式法则给出 $D^2_y v(y) = A^\top (D^2_x u)(Ay) A$，取行列式立得：
  $$\det\big(D^2_y v(y)\big) = (\det A)^2 \det\big(D^2_x u(Ay)\big) = \det\big(D^2_x u(Ay)\big)! \tag{24.54}$$

因为 $\mathrm{SL}(n, \mathbb{R})$ 是**非紧李群**，矩阵 $D^2 u$ 可以在保持乘积 $\lambda_1 \lambda_2 \cdots \lambda_n = 1$ 丝毫不变的前提下，让其中一个方向的主曲率退化跌向 $0$（沿该方向拉直成一条平坦折沟），同时让垂直方向的主曲率飙升至 $+\infty$（长出尖锐的 V 形或幂次折痕）！1971 年，苏联几何大师波戈列洛夫（A. V. Pogorelov）在维数 $n \ge 3$ 中亲手造出了这一震惊学界的奇异解：

**命题 24.3（Pogorelov 内部折痕奇异解反例，$n \ge 3$，1971）** 在维数 $n \ge 3$ 的欧氏空间 $\mathbb{R}^n$ 中，将坐标记为 $(x_1, x') \in \mathbb{R} \times \mathbb{R}^{n-1}$，$r := |x'|$。考察指数 $\beta := 2 - \frac{2}{n} \in (1, 2)$（例如三维空间 $n = 3$ 时 $\beta = \frac{4}{3}$），在细圆柱域 $\Omega_\delta := (-\delta, \delta) \times B_1^{(n-1)}(0)$（取 $0 < \delta < \sqrt{\frac{n-2}{3n-2}}$）上定义函数：

$$u(x_1, x') := (1 + x_1^2)\, |x'|^{2 - \frac{2}{n}} \tag{24.55}$$

则 $u \in C^{1, 1-\frac{2}{n}}(\bar{\Omega}_\delta)$ 是 $\Omega_\delta$ 上的连续凸函数，且在 Alexandrov 测度（及粘性解）意义下精确满足完全光滑且严格正的实解析右端项方程：

$$\det\big(D^2 u(x_1, x')\big) = f(x_1) := 2\beta^{n-1}(1 + x_1^2)^{n-2}\Big[(\beta - 1) - (\beta + 1)x_1^2\Big] \in C^\infty(\bar{\Omega}_\delta), \qquad f(x_1) \ge c_0 > 0! \tag{24.56}$$

**然而，$u$ 在整条中心轴线段 $\{x' = 0\} \cap \Omega_\delta$ 上二阶导数处处无界发散（$|D^2_{x'} u| \sim |x'|^{-2/n} \to +\infty$），即 $u \notin C^2(\Omega_\delta)$ 甚至在 $n=3$ 时 $u \notin W^{2,p}\ (p \ge \frac{9}{2})$！**

**证明** 先在轴外光滑区 $r = |x'| > 0$ 计算 Hessian 行列式。利用关于 $x' \in \mathbb{R}^{n-1}$ 的旋转对称性，只需在点 $x' = (r, 0, \dots, 0)$ 处求导：
- 在 $(x_1, x_2)$ 二维子平面内，$\partial_{x_1}^2 u = 2 r^\beta$，交叉导数 $\partial_{x_1 x_2}^2 u = 2\beta x_1 r^{\beta - 1}$，径向二阶导数 $\partial_{x_2}^2 u = \beta(\beta - 1)(1 + x_1^2) r^{\beta - 2}$；
- 在其余 $(n-2)$ 个正交角向方向 $k = 3, \dots, n$ 上，所有交叉导数为零，纯二阶导数全等于 $\partial_{x_k}^2 u = \frac{1}{r}\partial_r u = \beta(1 + x_1^2) r^{\beta - 2}$！

于是 $D^2 u$ 呈极其清爽的分块对角阵！$(x_1, x_2)$ 块的行列式为 $2\beta r^{2\beta - 2}\big[(\beta - 1)(1 + x_1^2) - 2\beta x_1^2\big] = 2\beta r^{2\beta - 2}\big[(\beta - 1) - (\beta + 1)x_1^2\big]$；乘以后面 $(n-2)$ 个对角特征值 $\big[\beta(1 + x_1^2) r^{\beta - 2}\big]^{n-2}$——请看径向距离 $r$ 的总幂次：

$$(2\beta - 2) + (n - 2)(\beta - 2) = n\beta - 2n + 2 = n\left(2 - \frac{2}{n}\right) - 2n + 2 \equiv 0!$$

**所有含 $r$ 的奇异幂次分毫不差全部抵消为 $r^0 = 1$！** 当 $n \ge 3$ 时 $\beta - 1 = 1 - \frac{2}{n} = \frac{n-2}{n} > 0$，故在 $|x_1| < \delta < \sqrt{\frac{\beta-1}{\beta+1}} = \sqrt{\frac{n-2}{3n-2}}$ 内，$D^2 u > 0$ 严格正定且 $f(x_1) \ge c_0 > 0$！最后还需检验奇异中心轴 $L_0 := (-\delta, \delta) \times \{0\}$ 是否会像圆锥尖顶那样偷偷窝藏额外的 Dirac 奇异测度？答案是**完全没有**！因为 $\beta = 2 - \frac{2}{n} > 1$，函数 $u$ 在整条轴线 $L_0$ 上**处处一阶连续可微且梯度恒为零** $\nabla u(x_1, 0) = (0, \mathbf{0})$！故整条奇异轴线的次微分像集退化为单点集 $\partial u(L_0) = \{\mathbf{0}\}$，其 $n$ 维体积 $|\{\mathbf{0}\}| = 0$，从而 $\mu_u = f(x_1)\,dx$ 在整个圆柱域 $\Omega_\delta$ 内精确成立！$\blacksquare$

> **【物理与几何震撼：边界奇点竟然能顺着直线贯穿椭圆方程的内部！】**
> 回顾第 5 章与第 13 章，线性椭圆方程 $-\Delta v = f \in C^\infty$ 拥有绝对的**内部局部光滑性**——哪怕边界值 $v|_{\partial\Omega}$ 粗糙得像锯齿阶跃函数，只要往区域内部走哪怕一微米，解立刻变得 $C^\infty$ 光滑！
> 为什么 Pogorelov 反例（24.55）打破了这条铁律？看看 $u(x_1, x')$ 在中心轴 $x' = 0$ 上的取值：**$u(x_1, 0) \equiv 0$**！一张水平支撑平面 $z = 0$ 与凸曲面 $z = u$ 的接触集 $\{u = 0\}$ 不是一个孤立点，而是一条**两端直抵圆柱上下底面边界 $(\pm\delta, 0) \in \partial\Omega_\delta$ 的贯穿直线段**！正是边界 $(\pm\delta, 0)$ 处仅具 $C^{1, 1-2/n}$ 正则性的捏拢奇点，顺着这条退化零曲率直线段一路畅通无阻地传进了区域正中心！而在二维 $n = 2$ 中，$\beta = 2 - \frac{2}{2} = 1$ 使 $(1+x_1^2)|x_2|$ 在 $|x_2|=0$ 处变成折棱，立即在轴线上激发出正线密度测度，无法满足光滑右端项——这解释了为何二维空间 $n = 2$ 天然免疫 Pogorelov 内部折痕（Aleksandrov–Heinz 二维严格凸定理）！

同样地，在 §24.4.1 的光学定制光斑与最优传输问题（24.53）中，Luis Caffarelli（1992）揭示了一个更具物理画面感的奇点判据：**如果目标屏幕光斑区域 $\Omega^*$ 不是凸集（例如哑铃形或月牙形，中间凹进去一块暗区），哪怕入射孔径 $\Omega$ 是完美圆盘且 $I_1, I_2 \equiv 1$ 均匀恒定，光学势 $u(x)$ 也必然在圆盘内部撕裂出一条梯度跳变的折痕棱线（把原本相邻的光线一刀劈开，分别折射投向哑铃的两端以跨过中间禁区）！**

那么，怎样才能彻底封杀 Pogorelov 贯穿线段与非凸撕裂，让自由曲面透镜重获丝滑如镜的 $C^{2,\gamma}$ 光滑度？1990–1992 年间，当代偏微分方程泰斗 **Luis Caffarelli** 连发数篇传世名作，用一套被誉为“完全非线性仿射几何微积分”的绝技一举奠定了 Monge–Ampère 正则性大厦（并成为其荣获沃尔夫奖与 2023 年阿贝尔奖的核心代表作）：

**定理 24.5（Caffarelli 内部与传输边界正则性定理，1990–1992）**
1. **严格凸性破除贯穿线段**：设 $\Omega \subset \mathbb{R}^n$ 有界凸，$u \in C^0(\bar{\Omega})$ 是满足 $0 < \lambda \le f(x) \le \Lambda$ 的 Alexandrov 凸解 $\mu_u = f\,dx$。
   - **Dirichlet 情形**：若边界 $\partial\Omega$ 严格凸且边值恒为零 $u|_{\partial\Omega} = 0$（或一般边值光滑度跨过 Pogorelov 门槛 $g \in C^{1,\beta}$ 且 $\beta > 1 - \frac{2}{n}$），则 $u$ 与任何仿射支撑超平面的接触集 $\{u = \ell\}$ **绝不可能包含连接边界的直线段**，必须在内部退化为孤立单点——即 $u$ 在 $\Omega$ 内**严格凸**！
   - **光学/最优传输自然边界情形（24.53）**：设源密度 $I_1 \in C^{0,\gamma}(\bar{\Omega})$ 与目标密度 $I_2 \in C^{0,\gamma}(\bar{\Omega}^*)$ 皆有正上下界。只要**目标区域 $\Omega^*$ 是有界凸集**，则内部绝无折痕撕裂，$u$ 在 $\Omega$ 内部严格凸且满足局部光滑性！（若 $\Omega, \Omega^*$ 皆为 $C^2$ 一致凸域，则 $u \in C^{2,\gamma}(\bar{\Omega})$ 直达边界全局光滑！）
2. **从严格凸攀升至高阶光滑（$C^{1,\gamma} \to W^{2,p} \to C^{2,\gamma}$）**：一旦凸解 $u$ 在开集 $\Omega$ 内**严格凸**：
   - 若仅知可测有界右端项 $0 < \lambda \le f \le \Lambda$，则自动有 **$u \in C^{1,\gamma}_{\mathrm{loc}}(\Omega)$**（梯度 Hölder 连续，彻底消灭折角棱线！）；
   - 若 $f \in C^0(\Omega)$ 连续，则对任意 $1 < p < \infty$ 自动有 Calderón–Zygmund 估计 **$u \in W^{2,p}_{\mathrm{loc}}(\Omega)$**；
   - 若 $f \in C^{0,\gamma}(\Omega)\ (0 < \gamma < 1)$，则自动有 Schauder 经典光滑性 **$u \in C^{2,\gamma}_{\mathrm{loc}}(\Omega)$**（进而当 $f \in C^\infty$ 时自举至 $u \in C^\infty(\Omega)$）！

**【核心几何证明思想解剖：Monge–Ampère 水平截面与 John 椭球仿射重归一化】**
为什么第 13 章 §13.4 的 De Giorgi–Nash–Moser 同心欧氏球收缩法 $B_r(x_0)$ 在 $\det(D^2 u) = f$ 面前寸步难行，而 Caffarelli 却能化腐朽为神奇？
请想象在严格凸解 $u$ 的内部点 $x_0$ 处，取一张支撑超平面 $\ell_{x_0}(x) = u(x_0) + p_0\cdot(x - x_0)$，向上抬高一个小高度 $h > 0$ 水平切出一块碗口凸切片——称为 **Monge–Ampère 截面（Section）**：

$$S_h(x_0) := \Big\{ x \in \Omega : u(x) < \ell_{x_0}(x) + h \Big\} \tag{24.57}$$

由于 $u$ 严格凸且无贯穿边界线段，当 $h \downarrow 0$ 时，$S_h(x_0)$ 紧包含于 $\Omega$ 内部并收缩向单点 $\{x_0\}$。**但致命困难在于**：由于算子受非紧仿射群 $\mathrm{SL}(n,\mathbb{R})$ 支配，在尚未证明 $D^2 u$ 有界之前，小尺度截面 $S_h(x_0)$ **根本不像是圆球，而可能是一根长宽比高达 $10^8 : 1$ 的极度扁平雪茄或薄饼**！如果你傻乎乎地往一根细雪茄里塞欧氏圆球 $B_r(x_0)$，圆球半径只能卡在最短轴上，长轴方向的信息完全失控！

Caffarelli 的神来之笔是：**既然方程自己具有仿射不变性（24.54），那就顺水推舟，用凸几何的 Fritz John 椭球引理（1948）把每层扁雪茄截面重新拉成标准圆球！**
1. **John 椭球夹逼**：凸几何基本定理断言，对 $\mathbb{R}^n$ 中任意有界凸体 $S_h$（经质心或极值点平衡后），总存在唯一的最大内接椭球（**John 椭球 $E_h$**），使得凸体被同心夹在 $1$ 倍与 $n$ 倍椭球之间：
   $$E_h \subset S_h(x_0) \subset n\, E_h \tag{24.58}$$
2. **仿射重归一化（Affine Renormalization）**：取可逆仿射线性变换 $T_h$ 将椭球 $E_h$ 精确映为单位圆球 $B_1(0) = T_h(E_h)$！在新坐标 $y = T_h x$ 与匹配尺度高度缩放下定义重归一化凸函数：
   $$\tilde{u}_h(y) := \frac{u(T_h^{-1} y) - \ell_{x_0}(T_h^{-1} y) - h}{\big|\det T_h\big|^{-2/n}} \tag{24.59}$$
   奇迹发生了！首先，新定义域 $\tilde{S}_h := T_h(S_h(x_0))$ 满足 **$B_1(0) \subset \tilde{S}_h \subset B_n(0)$**——不论原截面 $S_h(x_0)$ 被压得多扁多瘦，拉回后的 $\tilde{S}_h$ 永远是一只胖乎乎、圆滚滚的良态凸域！其次，由式（24.54）的行列式链式法则，分子分母中的 $|\det T_h|^{-2/n}$ **精确抵消了坐标拉伸雅可比因子**，使得 $\tilde{u}_h$ 在 $\tilde{S}_h$ 上满足完全相同的上下界方程 $\lambda \le \det(D^2_y \tilde{u}_h) \le \Lambda$ 且边界值 $\tilde{u}_h|_{\partial\tilde{S}_h} = 0$！最后，套用定理 24.4 的 Alexandrov 极值原理与内球障碍比较，立即推出归一化深度 $|\min_{\tilde{S}_h} \tilde{u}_h| \asymp_{n,\lambda,\Lambda} 1$（即原截面体积精确满足标度律 $|S_h(x_0)| \asymp h^{n/2}$！）。
3. **形状圆润度传递与二次抛物面逼近**：在这个永远圆润的归一化舞台 $\tilde{S}_h$ 上，紧性论证证明截面在高度减半 $\tilde{S}_{1/2}$ 时严格内缩脱离边界，迭代传递回原空间便锁死了 $C^{1,\gamma}$ 正则性与斜率倍增性质；更进一步，当 $f(x) \approx f(x_0) = 1$ 连续微扰时，重归一化问题逼近常右端项方程 $\det(D^2 w) = 1\ (w|_{\partial\tilde{S}} = 0)$，而 Pogorelov 内部 $C^2$ 先验估计保证常右端项解光滑接近标准二次抛物面 $\frac{1}{2}|y|^2$——这意味着二进尺度序列 $h_k = 2^{-k}$ 对应的仿射拉伸矩阵 $T_{h_k}$ 彼此不再剧烈旋转或无限压扁，而是收敛到一个固定正定矩阵，一举将椭球截面还原为经典二阶泰勒展开（$W^{2,p}$ 与 $C^{2,\gamma}$ 正则性）！

![图 24.7：Pogorelov 柱状折痕奇点反例与 Caffarelli John 椭球仿射重归一化 $T_h : S_h(x_0) \to \tilde{S}$ 几何](./img/fig_24_7.png)

*图 24.7：非紧仿射对称群 $\mathrm{SL}(n,\mathbb{R})$ 下的奇点生成与 Caffarelli 重归一化破局。(a) Pogorelov 三维反例（命题 24.3）：纵向曲率归零与横向曲率爆炸精准互抵使 $\det(D^2 u) > 0$ 保持光滑，边界奇点沿贯穿直线段传入中心；(b) Caffarelli 正则性核心几何（定理 24.5）：抛弃失配的欧氏圆球，利用 John 椭球夹逼与保行列式仿射变换 $T_h$ 将极度扁平的水平截面 $S_h(x_0)$ 拉回一致圆润域 $\tilde{S}_h$，逐尺度锁死 $C^{1,\gamma}$ 与 $C^{2,\gamma}$ 光滑性。*

---

### 24.4.3 计算实验室：保凸单调离散、Legendre 对偶半离散优化与自由曲面定制光斑光线追踪

理论证明了光滑凸自由曲面透镜的存在唯一性，但当我们坐到计算机前求解光学设计问题（24.53）时，如果天真地套用二阶中心有限差分模板直接离散 $\partial_{x_1}^2 u\,\partial_{x_2}^2 u - (\partial_{x_1 x_2}^2 u)^2 = f$ 再跑牛顿迭代，程序往往在第 2 步就会发生灾难性的数值崩溃！背后的几何病根有二：
1. **逃离凸锥双曲爆炸**：标准有限差分没有任何机制约束中间迭代步 $u^{(k)}$ 留在离散凸函数锥内；一旦某个网格节点处的离散 Hessian 偶然冒出一个负特征值，命题 24.2 的双曲蜕变瞬间触发，线性化雅可比矩阵奇异不定，牛顿步飞向无穷远！
2. **违背 Barles–Souganidis 单调收敛铁律**：对于带折角或强各向异性的完全非线性椭圆方程，经典 9 点差分模板在旋转 $45^\circ$ 的扁椭球方向上对混合导数 $\partial_{x_1 x_2}^2 u$ 丧失离散极值单调性（Degenerate Ellipticity），会收敛到违背 Alexandrov 测度的锯齿伪解！

现代保结构计算几何提供了两条无懈可击的求解大道：
- **路线一（Dirichlet 边值问题：Oberman 宽模板方向单调格式）**：利用半正定对称矩阵的 **Hadamard 正交标架极小极大恒等式**，将行列式算子精确重写为所有正交方向纯二阶方向导数乘积的下确界：
  $$\det^+\big(D^2 u(x)\big) = \min_{\{\mathbf{e}_1, \dots, \mathbf{e}_n\} \in \mathrm{O}(n)} \prod_{k=1}^n \max\big(\partial_{\mathbf{e}_k \mathbf{e}_k}^2 u(x),\, 0\big) \tag{24.60}$$
  （当正交基 $\{\mathbf{e}_k\}$ 恰好转到 $D^2 u$ 的主曲率特征方向时取等号！）。在包含多层邻居节点的宽模板（Wide Stencil）网格上用纯正向二阶中心差商离散 $\partial_{\mathbf{e}_k \mathbf{e}_k}^2 u$，自动满足严格单调性与凸锥截断，无条件收敛于唯一 Alexandrov/粘性解！
- **路线二（光学自然传输边界问题 `sec24_04_freeform_lens_caustic_design.py`：Kantorovich–Brenier 凹对偶变分法）**：针对自由曲面透镜方程（24.53），直接消去棘手的非线性边界条件 $\nabla u(\Omega) = \Omega^*$，转向第 3 章 §3.4 与第 27 章 §27.1 的 **Legendre 对偶凹极大化原理**！在目标屏幕 $\Omega^*$ 上引入对偶势函数 $\psi(y)$，最大化严格凹泛函：
  $$\mathcal{D}[\psi] := \int_\Omega u_\psi(x)\, I_1(x)\,dx + \int_{\Omega^*} \psi(y)\, I_2(y)\,dy, \qquad u_\psi(x) := \max_{y \in \Omega^*}\big( x\cdot y - \psi(y) \big) \tag{24.61}$$
  请欣赏式（24.61）堪称天衣无缝的保几何结构属性：
  1. **百分百内蕴保凸**：无论参数 $\psi$ 怎么取，$u_\psi(x)$ 作为一族仿射超平面的逐点上确界，**在每一步迭代中都天然是全局凸函数**，绝对不可能踏出椭圆凸锥半步！同时其梯度 $\nabla u_\psi(x) = \arg\max_{y \in \Omega^*}(x\cdot y - \psi(y)) \in \Omega^*$ **天然把所有光线百分百锁在目标屏幕 $\Omega^*$ 内部**！
  2. **梯度即是光子通量差**：将目标屏幕离散为像素点列 $\{y_j\}_{j=1}^M$（目标通量 $w_j = I_2(y_j)\Delta A_y$），并引入微小的物理衍射尺度平滑参数 $\varepsilon > 0$（对数和指数光滑包络 $u_{\psi,\varepsilon}(x) = \varepsilon \ln \sum_{j=1}^M \exp\big(\frac{x\cdot y_j - \psi_j}{\varepsilon}\big)$，对应半离散最优传输的熵正则化对偶），泛函 $\mathcal{D}_\varepsilon[\psi]$ 关于第 $j$ 个像素势 $\psi_j$ 的偏导数恰好是**该像素期望接收的光通量减去当前实际折射落入该像素的光通量**！调用拟牛顿 `L-BFGS` 优化器，数十步即可收敛至全局唯一最优自由曲面！

下面给出完整自包含的核心算法实现：先通过凹对偶 L-BFGS 反演计算出将圆形高斯 LED 光束重塑为“双环星徽 + 偏心亮核”定制图案的自由曲面透镜高度场 $h(x_1, x_2)$，随后**抛开一切近轴近似**，发射 $2 \times 10^5$ 条蒙特卡洛几何光子，严格按**三维非线性矢量斯涅尔折射定律**追踪每条光线穿过透镜曲面后的屏幕落点！

```python
import numpy as np
from scipy.optimize import minimize

def design_freeform_lens_and_raytrace(N_src=64, N_trg=64, L_dist=20.0, eta_opt=1.5):
    """
    基于 Legendre 凹对偶变分法求解自然传输边界 Monge-Ampere 方程:
        I_2(grad u) * det(D^2 u) = I_1,   grad u(Omega) = Omega*
    并通过独立的三维精确矢量斯涅尔折射蒙特卡洛光线追踪验证定制光斑成像。
    """
    # 1. 构建源孔径网格 [-1, 1]^2 (高斯准直光束 I_1) 与目标屏网格 [-1, 1]^2 (定制星环图案 I_2)
    xs = np.linspace(-1.0, 1.0, N_src)
    X1, X2 = np.meshgrid(xs, xs, indexing="ij")
    X_pts = np.column_stack([X1.ravel(), X2.ravel()])           # (M_s, 2)
    R_s2 = X_pts[:, 0]**2 + X_pts[:, 1]**2
    I1 = np.exp(-1.5 * R_s2) * (R_s2 <= 1.0) + 1e-4             # 圆形孔径高斯入射光强
    mu_src = I1 / np.sum(I1)                                    # 归一化源光子概率权重

    ys = np.linspace(-1.0, 1.0, N_trg)
    Y1, Y2 = np.meshgrid(ys, ys, indexing="ij")
    Y_pts = np.column_stack([Y1.ravel(), Y2.ravel()])           # (M_t, 2)
    # 定制非轴对称目标图案: 外亮环 + 三叶星芒调制 + 偏心亮斑 (加正底光保证严格凸性)
    R_t = np.hypot(Y_pts[:, 0], Y_pts[:, 1])
    Theta_t = np.arctan2(Y_pts[:, 1], Y_pts[:, 0])
    ring = np.exp(-((R_t - 0.62 - 0.08 * np.cos(3 * Theta_t)) / 0.11)**2)
    core = 1.2 * np.exp(-((Y_pts[:, 0] - 0.18)**2 + (Y_pts[:, 1] + 0.12)**2) / 0.035)
    I2 = 0.08 + ring + core
    nu_trg = I2 / np.sum(I2)                                    # 归一化目标光斑通量权重

    # 2. 半离散熵正则化 Legendre 凸对偶泛函极小化 (直接最小化正凸泛函 D_eps[psi])
    eps = 1.8e-3                                                # 衍射级光滑包络温度
    XY_dot = X_pts @ Y_pts.T                                    # 预计算内积矩阵 (M_s, M_t)

    def dual_obj_and_grad(psi):
        psi_zero = psi - np.mean(psi)                           # 消除整体常数平移核空间
        scaled = (XY_dot - psi_zero[None, :]) / eps
        s_max = np.max(scaled, axis=1, keepdims=True)
        exp_s = np.exp(scaled - s_max)
        sum_exp = np.sum(exp_s, axis=1, keepdims=True)
        u_eps = eps * (s_max[:, 0] + np.log(sum_exp[:, 0]))     # 保凸光滑包络 u_psi(x)
        P_trans = exp_s / sum_exp                               # 软传输概率核 P_{ij}
        recv_flux = P_trans.T @ mu_src                          # 当前实际落入各目标像素的光通量
        dual_val = float(np.dot(u_eps, mu_src) + np.dot(psi_zero, nu_trg))
        grad_dual = nu_trg - recv_flux                          # 当 recv_flux < nu_trg 时梯度为正，L-BFGS 下降步调低 psi_j!
        return dual_val, grad_dual

    psi0 = 0.5 * np.sum(Y_pts**2, axis=1)                       # 初值对应恒等平行无偏折平透镜
    res = minimize(dual_obj_and_grad, psi0, method="L-BFGS-B", jac=True,
                   options={"maxiter": 200, "gtol": 1e-8})

    # 3. 由精确 Legendre 包络恢复凸光学势 u(x) 与三维自由曲面透镜厚度剖面 h(x_1, x_2)
    psi_opt = res.x - np.mean(res.x)
    u_grid = np.max(XY_dot - psi_opt[None, :], axis=1).reshape(N_src, N_src)
    h_lens = (u_grid - 0.5 * (X1**2 + X2**2)) / (L_dist * (eta_opt - 1.0))
    h_lens -= np.min(h_lens) - 0.2                              # 保证透镜最小边缘正厚度

    # 4. 独立验证: 20 万条光子精确三维矢量斯涅尔定律 (Vector Snell's Law) 折射光线追踪
    dh_dx1, dh_dx2 = np.gradient(h_lens, xs, xs, edge_order=2)
    norm_len = np.sqrt(1.0 + dh_dx1**2 + dh_dx2**2)
    nu_lens = np.stack([-dh_dx1 / norm_len, -dh_dx2 / norm_len, 1.0 / norm_len], axis=-1)

    rng = np.random.default_rng(42)
    idx_rays = rng.choice(len(mu_src), size=200_000, p=mu_src)
    ix, iy = np.unravel_index(idx_rays, (N_src, N_src))
    dx = xs[1] - xs[0]
    ray_x = np.column_stack([X1[ix, iy] + rng.uniform(-0.5*dx, 0.5*dx, len(ix)),
                             X2[ix, iy] + rng.uniform(-0.5*dx, 0.5*dx, len(ix)),
                             h_lens[ix, iy]])
    nu_r = nu_lens[ix, iy]                                      # 采样点处外法向 nu_lens
    c1 = nu_r[:, 2:3]                                           # s_in = (0,0,1) 与 nu_lens 内积
    c2 = np.sqrt(np.clip(1.0 - eta_opt**2 * (1.0 - c1**2), 0.0, None))
    s_out = np.array([0.0, 0.0, eta_opt]) + (c2 - eta_opt * c1) * nu_r  # 精确三维斯涅尔折射向量
    t_hit = (L_dist - ray_x[:, 2:3]) / s_out[:, 2:3]
    screen_hits = ray_x[:, :2] + t_hit * s_out[:, :2]           # 接收屏 z = L_dist 真实落点云!
    return X1, X2, h_lens, u_grid, I2.reshape(N_trg, N_trg), screen_hits
```

仔细研读这段不足 60 行的代码，它浓缩了现代计算几何 PDE 的精髓：
- 在第 2 步优化循环中，`grad_dual = nu_trg - recv_flux` 赋予了抽象伴随梯度栩栩如生的物理直觉：如果目标图案上某颗星芒像素偏暗（`recv_flux < nu_trg`，即 `grad_dual > 0`），拟牛顿下降步立即自动调低该像素的对偶势 $\psi_j$，使其对应的支撑超平面向上抬升，在孔径面上抢占更大的 Laguerre 原像面积以汇聚更多光子！
- 在第 4 步验证环节中，我们**完全脱开了设计阶段所用的近轴近似公式（24.51）**，直接对计算出的三维透镜曲面 $z = h(x_1, x_2)$ 求真实曲面外法向 $\boldsymbol{\nu}_{\mathrm{lens}}$，用精确非线性矢量斯涅尔公式追踪 20 万颗随机光子的折射轨迹。当距离比 $L / \operatorname{diam}\Omega \ge 10$ 时，接收屏上的蒙特卡洛光子直方图与预设的三叶星环偏心亮核图像丝丝入扣；而透镜表面本身在肉眼看来竟如一块温润平滑的水晶薄片，将复杂的图像密码全部编码在微米级的曲率起伏 $\det(D^2 u)$ 之中！

![图 24.8：自由曲面透镜“星环徽标”定制光斑数值实验——反演透镜表面剖面、Laguerre 传输网格与百万条三维斯涅尔光线追踪成像](./img/fig_24_8.png)

*图 24.8：基于 Legendre 对偶 Monge–Ampère 求解器的自由曲面透镜定制光斑设计与三维斯涅尔光线追踪验证。(a) 高斯入射光束与最优传输面积变形网格；(b) 反演所得光滑非对称自由曲面透镜厚度剖面 $h(x_1, x_2)$；(c) 预设非轴对称三叶星环与偏心亮核目标图案 $I_2(y)$；(d) 独立发射百万条光子经精确三维矢量斯涅尔折射在 $z=20$ 接收屏上生成的真实光斑直方图及对偶梯度收敛曲线，完美印证理论模型与保凸数值算法的精确性。*

---

## 本章小结：物理—几何—分析对照表

本章完成了从“内蕴共形数量曲率指定（半线性临界椭圆 PDE）”到“外蕴高斯曲率与光学面积重映射（完全非线性椭圆 PDE）”的壮阔跨越。四大核心板块的物理、几何与分析脉络总结如下：

| 核心主题与代表定理 | 控制偏微分方程 | 物理与工程原型 | 核心几何结构与对称群 | 临界障碍 / 经典奇异反例 | 解锁下游章节 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **二维曲面共形制服化**<br>（定理 24.1，命题 24.1） | $\tilde{g} = e^{2u} g$：<br>$-\Delta_g u + K_g = K_{\tilde{g}} e^{2u}$ | 墨卡托保角航海地图投影、二维量子引力 Liouville 场论 | 等温坐标共形不变 Dirichlet 能、**Gauss–Bonnet 拓扑守恒律** $\int_\Sigma K_{\tilde{g}}\,dA_{\tilde{g}} = 2\pi\chi(\Sigma)$ | $\chi < 0$ 严格凸无阻碍；球面 $S^2\ (\chi=2)$ 受 **6 维非紧 Möbius 群**与 **Kazdan–Warner 阻碍**（如 $K = 1+\varepsilon x_3$ 无解！）制约 | 第 25 章 §25.1（二维 Hamilton–Chow Ricci 流指数圆化） |
| **高维 Yamabe 问题**<br>（定理 24.2，定理 24.3） | $\tilde{g} = u^{\frac{4}{n-2}} g\ (n\ge 3)$：<br>$-\frac{4(n-1)}{n-2}\Delta_g u + R_g u = R_{\tilde{g}} u^{\frac{n+2}{n-2}}$ | 广义相对论双黑洞初值 **Lichnerowicz 约束方程** | 黄金幂次消去 $|\nabla_g w|^2$、外尔共形张量 $W_g$、穿孔格林吹胀渐近平坦宇宙 $(M\setminus\{p\}, G_p^{\frac{4}{n-2}}g)$ | 踩死 **Sobolev 临界悬崖 $2^* = \frac{2n}{n-2}$**（Aubin–Talenti 气泡浓缩）；靠**广义相对论正质量定理 $A(p) > 0$** 破局（$n \ge 25$ 全解集紧性破裂！） | 第 25 章（高维内蕴几何曲率演化对比） |
| **Monge–Ampère 几何弱解**<br>（命题 24.2，定义 24.1，定理 24.4） | $\det(D^2 u) = f(x, u, \nabla u)$<br>测度形式：$|\partial u(E)| = \nu(E)$ | 凸壳体高斯曲率指定、点光源圆锥棱镜折射 | 余子式线性化矩阵 $\operatorname{cof}(D^2 u)$、**严格凸锥 $\{D^2 u > 0\}$**、次微分支撑斜率体积推前、倒置圆锥平行平面下推 | 脱离凸锥立即蜕变为**双曲波动方程**（如马鞍面或三维 $(+,-,-)$ 号差）；圆锥尖顶凝聚 Dirac 曲率 $\mu_{k|x|} = \frac{\omega_n}{n}k^n\delta_0$ | 第 27 章 §27.1（一般概率测度间的弱最优传输） |
| **自由曲面光学与仿射正则性**<br>（命题 24.3，定理 24.5） | $I_2(\nabla u)\det(D^2 u) = I_1$<br>自然传输边界 $\nabla u(\Omega) = \Omega^*$ | 矩阵式汽车 LED 防眩前照灯、EUV 光刻机定制光斑整形、气象半地转锋面 | **非紧仿射群 $\mathrm{SL}(n,\mathbb{R})$ 不变性**、Monge–Ampère 水平截面 $S_h(x_0)$、**Fritz John 椭球仿射重归一化**、Legendre 凹对偶 | **Pogorelov 贯穿直线折痕反例** $(1+x_1^2)|x'|^{2-2/n} \notin C^2\ (n\ge 3)$；非凸目标屏 $\Omega^*$ 引发光线撕裂折痕 | 第 27 章 §27.1–§27.4（Brenier 定理、Otto 微积分与综合曲率） |

> **【通往下游章节的桥梁】**
> 1. 在本章前半部分，我们看到在 $n \ge 3$ 维流形上单靠一个标量共形因子 $u^{\frac{4}{n-2}} g$ 只能把**数量曲率 $R_{\tilde{g}}$** 变成常数，却无力控制完整的 Ricci 张量与截面曲率（不足以区分三维拓扑流形并证明庞加莱猜想！）。在紧接的 **第 25 章（Ricci 流与几何化纲领）** 中，Richard Hamilton 与 Grigori Perelman 将彻底解放全部 $\frac{1}{2}n(n+1)$ 个度量分量，让整个度量张量按非线性热流 $\partial_t g_{ij} = -2 R_{ij}$ 动态演化，登顶三维几何化的终极巅峰！
> 2. 在本章 §24.4 中惊艳亮相的自然传输边界方程 $I_2(\nabla u)\det(D^2 u) = I_1$，将在 **第 27 章（最优传输与 Wasserstein 梯度流）** 中迎来华丽转身——从静态光学透镜化身为无穷维概率密度流形 $(\mathcal{P}_2, W_2)$ 上的黎曼测地线方程，揭示热方程与多孔介质方程作为热力学熵梯度流的真实几何身份！

---

## 精选分层习题

### 【第一梯度：物理建模与解析求解】

**习题 24.1（等温坐标高斯曲率公式推导与圆球面 / Poincaré 双曲圆盘的显式共形解）**
1. 设二维平面开集上的黎曼度量为等温形式 $g = e^{2\varphi(x_1, x_2)}(dx_1^2 + dx_2^2)$。直接计算其 Christoffel 符号 $\Gamma_{ij}^k = \frac{1}{2}g^{k\ell}(\partial_i g_{j\ell} + \partial_j g_{i\ell} - \partial_\ell g_{ij})$（验证非零分量仅为 $\pm \partial_{x_1}\varphi, \pm \partial_{x_2}\varphi$），并由高斯曲率定义 $K_g = \frac{R_{1212}}{\det g}$ 独立推出基本恒等式（24.4）：$K_g = -e^{-2\varphi}\Delta\varphi$。
2. 在平坦平面或圆盘（背景度量 $g_{\mathrm{Euc}} = dx_1^2 + dx_2^2$，$K_{g_{\mathrm{Euc}}} = 0$）上考察径向对称函数 $u(x) = f(r)\ (r = |x|)$，分别求解常正曲率 Liouville 方程 $-\Delta u = e^{2u}\ (K_{\tilde{g}} = +1)$ 与常负曲率双曲方程 $-\Delta u = -e^{2u}\ (K_{\tilde{g}} = -1)$：
   - 验证 $u_+(x) = \ln\left(\frac{2\lambda}{1 + \lambda^2 |x|^2}\right)\ (\lambda > 0)$ 在全平面 $\mathbb{R}^2$ 上精确满足 $-\Delta u_+ = e^{2u_+}$，且总积分 $\int_{\mathbb{R}^2} e^{2u_+}\,dx = 4\pi$ 恰为标准单位圆球面面积！
   - 验证 $u_-(x) = \ln\left(\frac{2}{1 - |x|^2}\right)$ 在单位开圆盘 $\mathbb{D} = \{|x| < 1\}$ 上精确满足 $-\Delta u_- = -e^{2u_-}$（即著名的 **Poincaré 双曲圆盘模型** $\tilde{g}_- = \frac{4}{(1-|x|^2)^2}(dx_1^2 + dx_2^2)$），并利用极值原理证明：**全平面 $\mathbb{R}^2$ 上不存在任何光滑全局解满足 $-\Delta u = -e^{2u}$（Osserman–Keller 爆破定理：常负曲率度量必在有限边界处自行吹胀形成完备无穷远视界！）**。

> **【思路提示】** 第 1 问注意 $g_{11} = g_{22} = e^{2\varphi},\ g_{12}=0$，故 $\Gamma_{11}^1 = \Gamma_{12}^2 = -\Gamma_{22}^1 = \partial_{x_1}\varphi$，$\Gamma_{22}^2 = \Gamma_{12}^1 = -\Gamma_{11}^2 = \partial_{x_2}\varphi$，代入 $R_{1212} = g_{11}\big(-\partial_{x_1}\Gamma_{22}^1 - \partial_{x_2}\Gamma_{12}^1 + \dots\big)$ 平方项刚好全消，只剩 $-e^{2\varphi}(\partial_{x_1}^2\varphi + \partial_{x_2}^2\varphi)$。第 2 问对径向拉普拉斯 $\Delta\ln h(r) = \frac{h h'' - (h')^2}{h^2} + \frac{h'}{r h}$ 直接验证即可；证全平面无常负曲率整解时，只需在任意大圆盘 $B_R(0)$ 上令重标度 Poincaré 解 $v_R(x) := \ln\big(\frac{2R}{R^2 - |x|^2}\big)$（满足 $-\Delta v_R = -e^{2v_R}$ 且在 $|x| \to R^-$ 时 $v_R \to +\infty$！）充当上障碍函数：在 $u - v_R$ 的内部最大值点处由 $-\Delta(u - v_R) + (e^{2u} - e^{2v_R}) = 0$ 立得 $u(x) \le v_R(x)$，固定 $x$ 令 $R \to +\infty$ 得出 $u(x) \le -\infty$ 矛盾！

**习题 24.2（高维共形拉普拉斯黄金幂次验证与 Aubin–Talenti 气泡能量计算）**
1. 设维数 $n \ge 3$，在欧氏空间 $\mathbb{R}^n$ 上直接对 Aubin–Talenti 气泡族 $U_{\lambda, 0}(x) = \left(\frac{2\lambda}{\lambda^2 + |x|^2}\right)^{\frac{n-2}{2}}$ 求径向二阶导数 $\Delta U_{\lambda, 0}(r) = U'' + \frac{n-1}{r}U'$，严格验证其对一切 $\lambda > 0$ 满足临界 Yamabe 方程（24.27）：
   $$-\frac{4(n-1)}{n-2}\Delta U_{\lambda, 0} = n(n-1)\, U_{\lambda, 0}^{\frac{n+2}{n-2}}$$
2. 利用高维球极极坐标积分恒等式 $\int_0^\infty \frac{r^{n-1}}{(1 + r^2)^n}\,dr = \frac{1}{2}\operatorname{Beta}\big(\frac{n}{2}, \frac{n}{2}\big)$ 以及单位球面面积公式 $\operatorname{Vol}(S^n) = \int_{\mathbb{R}^n} \left(\frac{2}{1 + |x|^2}\right)^n dx$，显式计算 $\int_{\mathbb{R}^n} |\nabla U_{\lambda, 0}|^2\,dx$ 与 $\left(\int_{\mathbb{R}^n} U_{\lambda, 0}^{\frac{2n}{n-2}}\,dx\right)^{\frac{n-2}{n}}$，验证二者均严格独立于浓缩参数 $\lambda > 0$，且其 Yamabe 商恒等于式（24.29）给出的 $\Lambda(S^n, [g_{S^n}]) = n(n-1)\big(\operatorname{Vol}(S^n)\big)^{2/n}$。

> **【思路提示】** 记 $s = \lambda^2 + r^2$，则 $U = (2\lambda)^{\frac{n-2}{2}} s^{-\frac{n-2}{2}}$，$\partial_r U = -(n-2)(2\lambda)^{\frac{n-2}{2}} r s^{-\frac{n}{2}}$，代入 $\frac{1}{r^{n-1}}\partial_r(r^{n-1}\partial_r U)$ 并利用 $r^2 = s - \lambda^2$ 拆项：$-(n-2)\big[n s^{-\frac{n}{2}} - n r^2 s^{-\frac{n+2}{2}}\big] = -(n-2)n\lambda^2 s^{-\frac{n+2}{2}}$，乘以 $-\frac{4(n-1)}{n-2}$ 后 $(2\lambda)^2$ 与 $(2\lambda)^{\frac{n-2}{2}}$ 正好合并为 $(2\lambda)^{\frac{n+2}{2}}$！第 2 问甚至无需硬算 Beta 函数：直接将第 1 问的方程两边同乘 $U_{\lambda, 0}$ 在 $\mathbb{R}^n$ 上分部积分（注意远场边界通量 $r^{n-1}\cdot r^{2-n}\cdot r^{1-n} = r^{2-n} \to 0$ 消失！），一行得到 $\frac{4(n-1)}{n-2}\int_{\mathbb{R}^n}|\nabla U_{\lambda,0}|^2\,dx = n(n-1)\int_{\mathbb{R}^n} U_{\lambda,0}^{2^*}\,dx = n(n-1)\operatorname{Vol}(S^n)$，代入商式即证！

---

### 【第二梯度：几何结构与先验估计严格证明】

**习题 24.3（高维圆球面上的 Kazdan–Warner 阻碍推广与旋转对称单调曲率无解定理）**
将命题 24.1 从二维球面推广至任意高维标准圆球面 $(S^n, g_{S^n})\ (n \ge 3)$ 上的**指定数量曲率问题（Prescribed Scalar Curvature Problem）**：寻找正光滑函数 $u > 0$ 使 $\tilde{g} = u^{\frac{4}{n-2}}g_{S^n}$ 具有给定数量曲率 $R(x) \in C^1(S^n)$，即求解
$$-\frac{4(n-1)}{n-2}\Delta_{g_{S^n}} u + n(n-1) u = R(x)\, u^{\frac{n+2}{n-2}} \qquad \text{于 } S^n$$
1. 利用球面坐标限制函数 $x_i\ (i = 1, \dots, n+1)$ 在 $(S^n, g_{S^n})$ 上满足 $-\Delta_{g_{S^n}} x_i = n x_i$ 与 $\operatorname{Hess}_{g_{S^n}} x_i = -x_i g_{S^n}$，模仿命题 24.1 用共形 Killing 乘子 $\langle \nabla_{g_{S^n}} u, \nabla_{g_{S^n}} x_i \rangle + \frac{n-2}{2} u \cdot (-n x_i)\cdot \big(-\frac{1}{n}\big) = \langle \nabla_{g_{S^n}} u, \nabla_{g_{S^n}} x_i \rangle - \frac{n-2}{2} x_i u$（提示：此即共形膨胀李导数在 $\frac{n-2}{2}$ 权重密度上的无穷小生成元！）乘以方程分部积分，证明高维 Kazdan–Warner 必要条件：
   $$\int_{S^n} \langle \nabla_{g_{S^n}} R(x),\, \nabla_{g_{S^n}} x_i \rangle_{g_{S^n}}\, u(x)^{\frac{2n}{n-2}}\,dV_{g_{S^n}}(x) = 0, \qquad i = 1, \dots, n+1$$
2. 由此证明：若 $R(x) = f(x_{n+1})$ 是仅依赖于高度坐标 $x_{n+1} \in [-1, 1]$ 的非常数单调光滑函数（即对一切 $t \in (-1, 1)$ 有 $f'(t) \ge 0$ 且不恒为零），则无论 $f$ 是否处处严格为正，上述高维指定数量曲率方程在 $S^n$ 上**绝无正光滑解**！

> **【思路提示】** 记 $g = g_{S^n}$。先算右端：$\int R u^{\frac{n+2}{n-2}}\big(\langle \nabla u, \nabla x_i \rangle + \frac{n-2}{2n} u \Delta x_i\big) = \frac{n-2}{2n}\int R \big(\langle \nabla(u^{2^*}), \nabla x_i \rangle + u^{2^*}\Delta x_i\big) = -\frac{n-2}{2n}\int \langle \nabla R, \nabla x_i \rangle u^{2^*}$！再算左端：验证散度恒等式 $\operatorname{div}_g\big(\langle \nabla u, \nabla x_i\rangle \nabla u - \frac{1}{2}|\nabla u|^2 \nabla x_i\big) = \Delta u \langle \nabla u, \nabla x_i\rangle + \frac{n-2}{2}x_i |\nabla u|^2$，结合分部积分 $\int (-\Delta u)(-x_i u) = \int \big(-x_i|\nabla u|^2 - \frac{1}{2}\langle \nabla(u^2), \nabla x_i\rangle\big) = \int \big(-x_i|\nabla u|^2 - \frac{n}{2}x_i u^2\big)$，按权重配比恰好使 $|\nabla u|^2 x_i$ 与 $u^2 x_i$ 两项全部精密归零！第 2 问代入 $\langle \nabla_g f(x_{n+1}), \nabla_g x_{n+1}\rangle = f'(x_{n+1})(1 - x_{n+1}^2) \ge 0$ 且在开带域上严格大于零，$u > 0$ 立即导出积分严格大于零矛盾！

**习题 24.4（金字塔多面体的 Alexandrov 测度精确计算与非严格凸域边界不连续反例）**
1. 在二维正方形区域 $\Omega = (-1, 1)^2 \subset \mathbb{R}^2$ 上考察倒置四棱锥（埃及金字塔）凸函数 $u(x_1, x_2) := \max(|x_1|, |x_2|) - 1$（边界值 $u|_{\partial\Omega} = 0$，中心极小值 $u(0,0) = -1$）。
   - 分别求出四个光滑三角侧面、四条对角折棱线段 $\{|x_1| = |x_2| > 0\}$ 以及中心顶点 $(0,0)$ 处的次微分集合 $\partial u(x_0)$；
   - 据此算出 $\mu_u$ 在 $\Omega$ 内的精确 Borel 测度表达式，并检验它与定理 24.4 的二维 Alexandrov 极值不等式 $|u(0,0)|^2 \le \frac{2}{2}\operatorname{diam}(\Omega) \operatorname{dist}(0, \partial\Omega)\mu_u(\Omega)$ 相容！
2. **（为什么 Dirichlet 存在性定理要求区域 $\Omega$ 严格凸？）** 若去掉区域严格凸假设，改在带平直边的正方形 $\Omega = (-1, 1)^2$ 上给定光滑边值：在上下平直边 $x_2 = \pm 1$ 上令 $g(x_1, \pm 1) = 1 - x_1^2$（严格向上拱起的凹抛物线），在左右边 $x_1 = \pm 1$ 上令 $g(\pm 1, x_2) = 0$。证明：无论内部测度 $\nu \ge 0$ 如何给定，**在 $\bar{\Omega}$ 上都不存在任何连续凸函数 $u \in C^0(\bar{\Omega})$ 满足边界条件 $u|_{\partial\Omega} = g$！**（揭示边界曲率退化平坦处，凸包络解必然在边界发生向上跳变脱离！）

> **【思路提示】** 第 1 问中四个三角面斜率分别为常向量 $(\pm 1, 0), (0, \pm 1)$（单点零面积）；对角棱线如 $x_1 = x_2 > 0$ 的次微分为连接 $(1,0)$ 与 $(0,1)$ 的一维线段（二维面积仍为 $0$！）；唯独原点 $(0,0)$ 的支撑斜率集是以 $(\pm 1, 0), (0, \pm 1)$ 为顶点的实心菱形 $\{|p_1| + |p_2| \le 1\}$，面积等于 $2$！故 $\mu_u = 2\,\delta_{(0,0)}$，代入极值原理左端 $1^2 = 1 \le 1 \cdot 2\sqrt{2} \cdot 1 \cdot 2 = 4\sqrt{2}$ 成立。第 2 问只需将连续凸函数 $u \in C^0(\bar{\Omega})$ 取极限限制到平直顶边线段 $x_2 = 1,\ x_1 \in [-1, 1]$ 上：由于线段连接的两端点及中点均可由内部点逼近，限制函数 $x_1 \mapsto u(x_1, 1)$ **必须是闭区间 $[-1,1]$ 上的一维凸函数**！从而必满足中点凸不等式 $u(0, 1) \le \frac{1}{2}u(-1,1) + \frac{1}{2}u(1,1) = 0$，这与给定边值 $g(0, 1) = 1 > 0$ 正面冲突，一行即证连续凸解绝无可能存在（而在严格凸圆盘上，连接任意两边界点的开弦严格落在区域内部，故任意连续边值皆可无冲突贴合！）！

**习题 24.5（Pogorelov 最佳边界光滑门槛 $C^{1,\beta}\ (\beta > 1 - \frac{2}{n})$ 与接触线段排除证明）**
命题 24.3 展示了边界光滑度恰为 $C^{1, 1-\frac{2}{n}}$ 时，奇点可沿贯穿线段传入圆柱内部。现在证明 Caffarelli 严格凸定理中最佳门槛的锐利性：设 $\Omega \subset \mathbb{R}^n\ (n \ge 3)$ 有界凸，连续凸函数 $u \in C^0(\bar{\Omega})$ 在 $\Omega$ 内满足 Alexandrov 不等式 **$\mu_u \ge \lambda\,dx\ (\lambda > 0)$**。假设存在一条仿射线性函数 $\ell(x)$（不妨经减去 $\ell$ 并旋转坐标设 $\ell \equiv 0$，故在 $\bar{\Omega}$ 上 $u \ge 0$），使得接触集 $\{u = 0\}$ 包含一条两端均抵达边界 $\partial\Omega$ 的贯穿直线段 $I = [-a, a] \times \{\mathbf{0}\} \subset \bar{\Omega}\ ((\pm a, \mathbf{0}) \in \partial\Omega)$。
1. 固定任意大于临界值的指数 $\beta > 1 - \frac{2}{n}$。若边界值 $g = u|_{\partial\Omega}$ 在端点 $(\pm a, \mathbf{0})$ 处满足 $C^{1,\beta}$ 上界估计：对边界邻域点有 $u(\pm a, x') \le C_0 |x'|^{1 + \beta}$（因在 $(\pm a, \mathbf{0})$ 处 $u \ge 0$ 取极小，切向梯度为零），利用凸性在线段方向插值证明：在整个内部柱体 $Q_r := (-a, a) \times B_r^{(n-1)}(\mathbf{0}) \cap \Omega$ 上一致有 $0 \le u(x_1, x') \le C_0 r^{1+\beta}$！
2. 考察窄柱体 $Q_r\ (r \downarrow 0)$ 上的次微分斜率集 $\partial u(Q_{r/2})$，利用凸函数的局部 Lipschitz 斜率界 $|\partial_{x_1} p| \lesssim \frac{\sup_{Q_r} u}{a}$，估计 $|\partial u(Q_{r/2})|$ 关于小半径 $r$ 的上界幂次，并与下界 $\mu_u(Q_{r/2}) \ge \lambda |Q_{r/2}| \asymp \lambda a r^{n-1}$ 比较，在 $r \downarrow 0$ 时直接导出矛盾！（一剑封杀所有 $C^{1,\beta}\ (\beta > 1 - \frac{2}{n})$ 边值下的内部贯穿折痕！）

> **【思路提示】** 第 1 问若 $\Omega$ 在 $(\pm a, \mathbf{0})$ 横截，对小 $r$，过 $(x_1, x')$ 平行 $x_1$ 轴的弦交 $\partial\Omega$ 于两端点 $(a_\pm(x'), x')$，其中 $u \le C_1 |x'|^{1+\beta}$，由一维凸性立即得 $u(x_1, x') \le C_1 r^{1+\beta}$。第 2 问极其漂亮：对任意 $(x_1, x') \in [-a/2, a/2] \times B_{r/2}^{(n-1)}$ 及任意支撑斜率 $p = (p_1, p') \in \partial u(x_1, x')$：
> - 沿纵向 $e_1$ 移至 $(\pm \frac{3}{4}a, x') \in Q_r$：由 $C_1 r^{1+\beta} \ge u(\pm \frac{3}{4}a, x') \ge u(x_1, x') + p_1(\pm \frac{3}{4}a - x_1) \ge 0 + \frac{a}{4}|p_1|$，得 **$|p_1| \le \frac{4 C_1}{a} r^{1+\beta}$**！
> - 沿横向 $\frac{p'}{|p'|}$ 移出距离 $\frac{r}{2}$ 到达 $Q_r$ 外壁：同理得 $\frac{r}{2}|p'| \le C_1 r^{1+\beta} \implies$ **$|p'| \le 2 C_1 r^\beta$**！
> 于是斜率像集 $\partial u\big([-\frac{a}{2}, \frac{a}{2}]\times B_{r/2}\big)$ 被关进长宽分别为 $O(r^{1+\beta})$ 与 $O(r^\beta)^{n-1}$ 的小扁盒里，其 $n$ 维体积上界为 $O\big(r^{1+\beta + (n-1)\beta}\big) = O(r^{1 + n\beta})$！与下界 $\lambda a c_{n-1} (r/2)^{n-1}$ 对比：$r^{n-1} \lesssim r^{1 + n\beta}$ 在 $r \downarrow 0$ 时要求 $1 + n\beta \le n - 1 \iff \beta \le \frac{n-2}{n} = 1 - \frac{2}{n}$！一旦 $\beta > 1 - \frac{2}{n}$，立即矛盾！

---

### 【第三梯度：数值算法思想与计算探索】

**习题 24.6（为什么标准 9 点差分在各向异性凸曲面上违背单调性？——Oberman 宽模板格式分析）**
在二维均匀网格 $h \mathbb{Z}^2$ 上离散完全非线性算子 $F(D^2 u) = \det(D^2 u)$。
1. 若直接采用标准二阶中心差分离散 $u_{x_1 x_1}, u_{x_2 x_2}$ 以及四角 4 点混合差分离散 $u_{x_1 x_2} \approx \frac{u_{i+1,j+1} + u_{i-1,j-1} - u_{i+1,j-1} - u_{i-1,j+1}}{4h^2}$，对光滑测试函数 $u(x_1, x_2) = \frac{1}{2}(x_1 + x_2)^2 + \frac{\varepsilon}{2}(x_1 - x_2)^2\ (0 < \varepsilon \ll 1)$（主轴旋转 $45^\circ$ 的强各向异性严格凸抛物面），计算离散算子关于对角相邻节点 $u_{i+1, j+1}$ 的偏导数 $\frac{\partial F_h}{\partial u_{i+1, j+1}}$，证明当 $\varepsilon < 1$（实算精确阈值！）时该偏导数**符号变反（破坏退化椭圆单调性 $\frac{\partial (-F_h)}{\partial u_{\text{neighbor}}} \le 0$）**！
2. 证明式（24.60）中的二维 Hadamard 正交标架公式：对任意半正定 $2 \times 2$ 实对称矩阵 $M \ge 0$，恒有 $\det M = \min_{\theta \in [0, \pi/2)} (\mathbf{e}_\theta^\top M \mathbf{e}_\theta)(\mathbf{e}_{\theta+\pi/2}^\top M \mathbf{e}_{\theta+\pi/2})$（其中 $\mathbf{e}_\theta = (\cos\theta, \sin\theta)^\top$）。说明在整数格点模板半径 $K$（包含方向向量 $(p, q) \in \mathbb{Z}^2,\ \gcd(p,q)=1,\ p^2+q^2 \le K^2$）上用纯二阶方向差商离散式（24.60）时，空间网格步长误差 $O(h^2)$ 与角度离散分辨率误差 $O(d\theta^2) \sim O(K^{-2})$ 之间如何平衡选取最优宽模板半径 $K \asymp h^{-1/2}$。

> **【思路提示】** 第 1 问中在给定点处 $u_{x_1 x_1} = u_{x_2 x_2} = 1 + \varepsilon$，混合导数 $u_{x_1 x_2} = 1 - \varepsilon > 0$！对离散算子 $F_h = D_{11}^h u \cdot D_{22}^h u - (D_{12}^h u)^2$ 求关于右上角节点 $u_{i+1,j+1}$ 的偏导数，只有 $- (D_{12}^h u)^2$ 含有 $u_{i+1,j+1}$，故 $\frac{\partial F_h}{\partial u_{i+1,j+1}} = -2 D_{12}^h u \cdot \frac{1}{4h^2} = -\frac{1-\varepsilon}{2h^2} < 0$（而正确单调椭圆格式要求增加任意邻居节点的值只能使正算子 $F_h$ **增大**即 $\frac{\partial F_h}{\partial u_{\text{neighbor}}} \ge 0$！只要 $u_{x_1 x_2} \neq 0$，四角混合差分就必然在某对对角邻居上出现负权重！）。第 2 问将 $M$ 在特征基下写为 $\operatorname{diag}(\lambda_1, \lambda_2)$，设 $\mathbf{e}_\theta$ 与第一主轴夹角为 $\phi$，则两正交方向瑞利商乘积为 $(\lambda_1\cos^2\phi + \lambda_2\sin^2\phi)(\lambda_1\sin^2\phi + \lambda_2\cos^2\phi) = \lambda_1\lambda_2 + \frac{1}{4}(\lambda_1 - \lambda_2)^2\sin^2(2\phi) \ge \lambda_1\lambda_2 = \det M$，且误差恰好是角度偏差平方 $O(\Delta\phi^2)$！长步长 $\sqrt{p^2+q^2} h \sim K h$ 的泰勒截断误差为 $O((Kh)^2)$，令 $(Kh)^2 \asymp K^{-2}$ 即得经典最佳平衡尺度 $K \asymp h^{-1/2}$（总相容阶 $O(h)$）！

**习题 24.7（非凸月牙/双斑目标屏的光线撕裂实验——亲眼目击 Caffarelli 非凸正则性破裂！）**
修改 `§24.4.3` 的自由曲面透镜求解与光线追踪脚本 `design_freeform_lens_and_raytrace`：保持源孔径 $\Omega$ 上光滑均匀的圆形高斯光束 $I_1(x)$ 完全不变，但将目标屏幕上的光斑分布 $I_2(y)$ 替换为**严格非凸（甚至不连通）且背景绝对全黑（去掉 `0.08` 正底光，改为 `1e-7`）的分离双月牙 / 左右双圆斑图案**（例如两个分别以 $(\pm 0.55, 0)$ 为中心、半径为 $0.22$ 的高对比度孤立亮圆盘，中间横亘着宽达 $0.66$ 的绝对黑暗禁区！）。
1. 运行半离散 Legendre 对偶求解器（可将熵平滑温度逐步降温至 $\varepsilon = 5 \times 10^{-4}$），绘制反演出的光学势 $u(x_1, x_2)$、透镜高度场 $h(x_1, x_2)$ 及其离散曲率跳变图 $|D^2_h u|$。观察在透镜中轴线 $x_1 = 0$ 处长出了怎样一条肉眼可见的**屋脊状折棱（$\partial_{x_1} h$ 发生阶跃跳变！）**？
2. 对比两场三维斯涅尔光线追踪实验：（a）直接在带折棱的精确透镜 $h$ 上追迹 20 万条光线；（b）模拟数控车刀有限圆角半径，先对透镜表面 $h$ 施加宽度 $\sigma = 0.05$ 的高斯平滑滤波磨圆折棱，再追迹 20 万条光线。观察在平滑磨圆后，原本全黑的双圆斑中间禁区里突然冒出了怎样一道无法消除的**寄生亮桥伪影（Stray Light Bridge）**？从定理 24.5 与拓扑连通性的角度给出严格的物理解释！

> **【思路提示】** 这是工业汽车防眩光远光灯设计中最著名的痛点！源孔径 $\Omega$ 是连通圆盘，如果透镜表面 $h \in C^2(\bar{\Omega})$ 处处光滑，则折射映射 $x \mapsto y(x)$ 是**连续映射**；根据点集拓扑基本定理，**连通集在连续映射下的像集必然连通**！因此，一块真正 $C^2$ 光滑的透镜在拓扑上**绝对不可能**把一束连续光斑干净利落地拆成两块完全断开、中间零光强的独立光斑！数学上，Caffarelli 对偶理论精确预言：非凸/不连通目标支撑集迫使凸势 $u(x)$ 退化出一条一维奇异折痕，左半透镜斜率跳向 $-0.55$、右半透镜斜率跳向 $+0.55$；一旦机械加工把这道棱线磨圆，过渡带上的连续法向变化就必然扫过中间角度，在两个光斑之间拉出一道刺眼的寄生焦散亮线！
