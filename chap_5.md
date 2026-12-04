# 第 5 章：拉普拉斯与泊松方程——静电场、调和刚性与共形双曲几何

> “在偏微分方程的广袤宇宙中，如果说双曲波动方程掌管着因果律与时间的传递，抛物热方程刻画着熵增与遗忘的不可逆性，那么拉普拉斯方程便是纯粹空间平衡态的至高法典——它没有时间刻度，却以正交旋转对称性与无穷维刚性，在瞬息之间将边界的每一丝扰动编织成全局和谐的几何曲面。”

在第一卷的探索中，我们从两个不同的制高点瞥见了二阶椭圆偏微分方程的身影：在第 1 章 §1.3 与 §1.4（外微分 Hodge 结构与最小势能原理）中，拉普拉斯算子 $\Delta u = \sum_{i=1}^n \partial_{x_i}^2 u$ 作为外微分与余微分的复合（$-\Delta u\,dx = -d\star du$），同时也是 Dirichlet 能量泛函 $\frac{1}{2}\int_\Omega |\nabla u|^2\,dx$ 在无穷维函数空间中下降到谷底时的欧拉–拉格朗日算子；在第 4 章 §4.2 与 §4.4（余切空间主象征分类与 Hadamard 适定性哲学）中，负拉普拉斯算子 $-\Delta$ 的主象征 $\sigma_p(x,\xi) = |\xi|^2$ 在实余切空间 $\mathbb{R}^n \setminus \{0\}$ 上严格正定，这意味着**它不存在任何实特征波前超曲面**——奇点既无法在空间内部驻留，也无法沿特定射线单向传播，椭圆方程天生要求闭合的区域边界 $\partial\Omega$ 来共同锁定内部解。

作为本书第二卷（四大经典线性原型）的开篇，本章将彻底摒弃传统教材中“死记格林公式—硬凑辅助函数—机械验算积分”的枯燥套路。我们将把**泊松方程（Poisson's Equation）** $-\Delta u = f$ 与**拉普拉斯方程（Laplace's Equation）** $\Delta u = 0$ 还原为**真空与导体静电场、无旋势流、共形映射与 Poincaré 双曲几何**的交响曲：
- 从物理现场看，为什么法拉第金属笼的凸角深处风平浪静，而避雷针的锋利尖端却必定引发电晕击穿（`§5.1`）？
- 从欧氏对称性看，为什么仅仅凭借空间各向同性的球面通量平均，就能强迫调和曲面处处呈现主曲率异号相消的“马鞍态”，绝不允许内部鼓起哪怕一座微小的局部山峰（`§5.2`）？
- 从空间维数看，为什么单凭点电荷球面高斯总通量守恒，就能在三行之内解释二维世界为何是对数势 $-\frac{1}{2\pi}\ln|x|$，而三维及高维世界为何是幂次反比牛顿势 $|x|^{2-n}$（`§5.3`）？
- 从几何变换看，接地金属腔壁上的静电感应负电荷如何赋予抽象的 Green 函数鲜活的物理生命，而单位圆盘上的 Poisson 核又如何从 Poincaré 双曲几何的 Möbius 等距变换群与 Busemann 极限圆中一跃而出（`§5.4`）？
- 最终，我们将见证椭圆平滑效应的终极奇迹：一个仅仅二阶可微的调和函数，为何自动是无穷阶光滑乃至实解析的，甚至在整个欧氏空间 $\mathbb{R}^n$ 上只要有界就必定退化为常数（`§5.5`）？

---

## 5.1 调和函数的物理三重奏与二维复分析共形桥梁

### 5.1.1 物理三重奏：静电场、稳态热传导与不可压缩无旋势流

为什么截然不同的经典物理分支——电动力学、热力学、流体力学与弹性薄膜力学——在系统抵达宏观平衡时，不约而同地收敛向同一个偏微分方程？答案深藏在第 1 章 §1.1–§1.3 揭示的“**拓扑守恒律 + 度量本构律**”二元结构之中。让我们并列审视这组跨越尺度的物理三重奏：

**第一乐章：真空与介质中的静电场。** 在无磁场的静态电荷分布区域 $\Omega \subset \mathbb{R}^n$（物理空间 $n=3$，长直柱对称截面 $n=2$）中，电场强度矢量场 $\mathbf{E}(x)$ 同时受控于两条麦克斯韦静态定律：其一是静电环路定理 $\nabla \times \mathbf{E} = \mathbf{0}$（用微分形式语言即 1-形式 $E^\flat$ 满足闭条件 $d E^\flat = 0$），在单连通区域内这保证了**静电势** $u(x)$ 的存在性，使得电场指向电势下降最陡的方向 $\mathbf{E} = -\nabla u$；其二是高斯通量定律，即穿过任意闭合控制体 $\mathcal{U} \Subset \Omega$ 边界（单位外法向记为 $\boldsymbol{\nu}$）的电位移通量等于其包围的自由电荷总量：

$$\int_{\partial\mathcal{U}} \mathbf{E} \cdot \boldsymbol{\nu}\,dS = \frac{1}{\varepsilon_0}\int_{\mathcal{U}} \rho(x)\,dx.$$

应用高斯散度定理将左端化为体积分 $\int_{\mathcal{U}} \nabla\cdot\mathbf{E}\,dx$，并将本构梯度关系 $\mathbf{E} = -\nabla u$ 代入，由于控制体 $\mathcal{U}$ 任意小，立刻生长出**泊松方程**：

$$-\Delta u(x) = f(x), \qquad x \in \Omega, \tag{5.1}$$

其中拉普拉斯算子 $\Delta u = \nabla\cdot(\nabla u) = \sum_{i=1}^n \partial_{x_i}^2 u$，源项 $f(x) = \rho(x)/\varepsilon_0$ 正比于体电荷密度。注意本书全局遵循分析学正椭圆算子符号契约：**$-\Delta$ 是非负算子**，这与正电荷（$f > 0$）激发局部向上拱起的电势峰（$-\Delta u > 0$，二阶导数平均为负）严丝合缝对应！而在无自由电荷的真空腔体（$\rho \equiv 0$）中，方程 `(5.1)` 化简为**拉普拉斯方程** $\Delta u = 0$。从第 1 章 §1.4 的变分视角看，若将导体系边界电势固定为 $u|_{\partial\Omega} = g$，真实静电势场 $u$ 恰恰是把整个空间的**静电 Dirichlet 自由能泛函**降到最低谷的唯一平衡态：

$$\mathcal{E}[u] = \int_\Omega \left(\frac{1}{2}|\nabla u(x)|^2 - f(x) u(x)\right)dx. \tag{5.2}$$

**第二乐章：傅里叶稳态热平衡与肥皂膜微挠度。** 考察导热系数为常数 $\kappa > 0$ 的均匀各向同性固体 $\Omega$，内部含有稳定发热功率密度 $Q(x)$（如核燃料棒或通电芯片焦耳热）。根据 Fourier 热传导本构定律，热流密度矢量为 $\mathbf{J} = -\kappa \nabla u$，其中 $u(x)$ 表示温度场。当散热与产热历经漫长演化达到**不随时间变化的稳态（Steady State，$\partial_t u \equiv 0$）**时，任意控制体流入与流出的净热通量必与内部发热精准抵消：$\nabla\cdot\mathbf{J} = Q(x)$，即 $-\Delta u = Q(x)/\kappa$。无内热源（$Q \equiv 0$）时，$\Delta u = 0$ 宣告每一点的温度都不偏不倚地处于周围环境温度的完全平衡之中。同样地，把一根扭曲的闭合铁丝框浸入肥皂液提拉出一张极小面积液膜 $z = u(x_1, x_2)$，其精确表面积泛函为 $\mathcal{A}[u] = \int_\Omega \sqrt{1 + |\nabla u|^2}\,dx$（我们将在第 22 章 §22.1 深入剖析其非线性几何）；当铁丝框起伏平缓、薄膜斜率极小（$|\nabla u| \ll 1$）时，泰勒展开 $\sqrt{1 + |\nabla u|^2} \approx 1 + \frac{1}{2}|\nabla u|^2$ 使面积极小化直接退化为极小化公式 `(5.2)` 中的 Dirichlet 能量，弹性小挠度薄膜高度因此同样满足拉普拉斯方程 $\Delta u = 0$（承受微弱均匀重力或气压差 $p$ 时则满足泊松方程 $-\Delta u = p/\sigma$，$\sigma$ 为表面张力系数）。

**第三乐章：二维不可压缩无旋理想势流。** 在低马赫数亚音速空气动力学（如机翼低速巡航绕流，对比第 4 章 §4.2–§4.3 的跨音速与超音速流）或理想流体水动力学中，设平面定常流场为 $\mathbf{v}(x,y) = (v_1(x,y), v_2(x,y))$。流体**不可压缩**意味着处处散度为零 $\partial_x v_1 + \partial_y v_2 = 0$；流体**无旋（无涡）**意味着标量涡量处处为零 $\partial_x v_2 - \partial_y v_1 = 0$。在单连通区域上，无旋条件给出**速度势（Velocity Potential）** $\phi(x,y)$，使得 $\mathbf{v} = \nabla\phi = (\partial_x\phi, \partial_y\phi)$；而不可压缩无散条件（二维下即 1-形式 $-v_2\,dx + v_1\,dy$ 闭）同时给出**流函数（Stream Function）** $\psi(x,y)$，使得 $v_1 = \partial_y\psi,\ v_2 = -\partial_x\psi$。将同一速度场的两种表达等置，我们当场捕获了连接偏微分方程与复变函数论的黄金纽带——**Cauchy–Riemann 方程组**：

$$\partial_x \phi = \partial_y \psi, \qquad \partial_y \phi = -\partial_x \psi. \tag{5.3}$$

对公式 `(5.3)` 交叉求导消元（设 $\phi,\psi \in C^2$），立即得出 $\Delta \phi = \partial_x^2\phi + \partial_y^2\phi = 0$ 且 $\Delta \psi = \partial_x^2\psi + \partial_y^2\psi = 0$！

> **【物理洞察：等势线与流线的天然正交对偶】**
> 流函数 $\psi$ 的等值线 $\psi(x,y) = C_1$ 满足切向量与 $\nabla\psi = (-v_2, v_1)$ 正交，即切向量平行于流速 $\mathbf{v} = (v_1, v_2)$——因此 $\psi = \text{const}$ 就是流体质点真实滑行的**流线（Streamlines）**（在静电场中则对应**电力线/电场线**），任何两条流线之间夹着的体积流量恒等于流函数之差 $\Delta\psi$，固体机翼或圆柱外壁天然就是某条固定流线 $\psi = 0$！与此同时，由 Cauchy–Riemann 方程 `(5.3)` 直接计算梯度内积与模长：
>
> $$\nabla\phi \cdot \nabla\psi = \partial_x\phi\,\partial_x\psi + \partial_y\phi\,\partial_y\psi = \partial_y\psi\,\partial_x\psi - \partial_x\psi\,\partial_y\psi = 0, \qquad |\nabla\phi| = |\nabla\psi| = |\mathbf{v}|.$$
>
> 这表明：**等势线族 $\{\phi = c_1\}$ 与流线族 $\{\psi = c_2\}$ 在速度非零的每一点不仅严格相互垂直，而且当取相等步长 $\delta\phi = \delta\psi = \varepsilon \ll 1$ 时，它们将整个二维平面精细编织成一张由无穷小正方格组成的“等温正交场网（Isothermal Orthogonal Flow Net）”！** 流线越密集挤压的地方，小正方形边长越短，流速（或电场强度）$|\nabla\phi|$ 就按反比剧烈飙升。

### 5.1.2 复分析共形桥梁：正交流网与茹科夫斯基机翼绕流

先给出全章贯穿始终的核心概念定义：

**定义 5.1（调和函数与共轭调和函数）** 设 $\Omega \subset \mathbb{R}^n$ 为开集。若实值函数 $u \in C^2(\Omega)$ 在 $\Omega$ 内处处满足拉普拉斯方程 $\Delta u = \sum_{i=1}^n \partial_{x_i}^2 u = 0$，则称 $u$ 为 $\Omega$ 上的**调和函数（Harmonic Function）**。特别地，在二维平面 $\Omega \subset \mathbb{R}^2 \cong \mathbb{C}$（记 $z = x + iy$）中，若一对二阶连续可微实函数 $(\phi, \psi)$ 满足 Cauchy–Riemann 方程组 `(5.3)`，则复函数 $F(z) = \phi(x,y) + i\psi(x,y)$ 是 $\Omega$ 上的**全纯函数（Holomorphic Function）**（流体力学中称为**复势 Complex Potential**），并称 $\psi$ 为 $\phi$ 的**共轭调和函数（Harmonic Conjugate）**。

二维拉普拉斯算子之所以比三维及以上维数拥有更丰沛的解析武器，根源在于实平面上的正交二次型 $x^2 + y^2 = (x+iy)(x-iy)$ 可以在复数域内分解为两个线性因子的乘积。引入 Wirtinger 复偏导算子：

$$\partial_z = \frac{1}{2}\left(\partial_x - i\partial_y\right), \qquad \partial_{\bar{z}} = \frac{1}{2}\left(\partial_x + i\partial_y\right),$$

直接展开即可验证二维拉普拉斯算子的精确因子分解恒等式：$\Delta = \partial_x^2 + \partial_y^2 = 4\partial_z\partial_{\bar{z}}$。这一简洁的代数分解直接孕育了二维调和函数的**共形不变性（Conformal Invariance）**：

**命题 5.1（二维拉普拉斯算子的全纯共形变换律）** 设 $w = F(z) = \xi(x,y) + i\eta(x,y)$ 是从复平面开集 $\Omega \subset \mathbb{C}$ 映入 $\widetilde{\Omega} \subset \mathbb{C}$ 的全纯函数，且 $u(\xi,\eta) \in C^2(\widetilde{\Omega})$。则复合函数 $\tilde{u}(x,y) := u(\xi(x,y), \eta(x,y))$ 在 $\Omega$ 上满足：

$$\Delta_{x,y} \tilde{u}(z) = |F'(z)|^2 \, (\Delta_{\xi,\eta} u)\bigl(F(z)\bigr). \tag{5.4}$$

特别地，若 $u$ 在靶区域 $\widetilde{\Omega}$ 上调和（$\Delta_{\xi,\eta} u = 0$），则无论全纯映射 $F$ 将边界扭曲伸缩得多么剧烈，拉回函数 $\tilde{u} = u \circ F$ 在原区域 $\Omega$ 上**依然严格调和**！

**证明** 利用链式法则与全纯条件 $\partial_{\bar{z}} F = 0$（从而共轭函数满足 $\partial_z \overline{F} = \overline{\partial_{\bar{z}} F} = 0$，$\partial_{\bar{z}}\overline{F} = \overline{F'(z)}$），在复坐标 $(w, \bar{w})$ 下对 $\tilde{u}(z,\bar{z}) = u(F(z), \overline{F(z)})$ 逐次施用 $\partial_{\bar{z}}$ 与 $\partial_z$：

$$\begin{aligned}
\Delta_{x,y}\tilde{u} &= 4\partial_z\Bigl(\partial_{\bar{z}} \bigl(u(F(z), \overline{F(z)})\bigr)\Bigr) = 4\partial_z\Bigl( (\partial_{\bar{w}} u)(F(z)) \, \overline{F'(z)} \Bigr) \\
&= 4 (\partial_w \partial_{\bar{w}} u)(F(z)) \, F'(z)\overline{F'(z)} = |F'(z)|^2 \, (\Delta_{\xi,\eta} u)\bigl(F(z)\bigr).
\end{aligned}$$

命题得证。$\blacksquare$

> **【几何透视：共形映射为何唯独偏爱二维？】**
> 从黎曼几何视角审视公式 `(5.4)`：全纯映射在导数非零处（$F'(z) \neq 0$）局部保角且各向同性地缩放长度，拉回度量满足 $F^*(d\xi^2 + d\eta^2) = |F'(z)|^2(dx^2 + dy^2)$。它把 $(\xi,\eta)$ 平面上的无穷小正方格流网旋转并等比例缩放 $|F'(z)|^{-1}$ 倍，映射回 $(x,y)$ 平面上**依然是正方格流网**，因此势与流的正交平衡毫发无损！
> 在航空工程史上，俄罗斯空气动力学先驱茹科夫斯基（N. E. Joukowski，1910）正是利用分式全纯变换 $w = F(z) = z + \frac{a^2}{z}$，将简单易解的“单位圆盘外部均匀绕流（带环量涡）”复势一键推前为**前缘浑圆、后缘尖锐的茹科夫斯基机翼截面绕流**，精准算出了飞机机翼的升力公式！然而，千万不可把这种幸运推广到三维空间：法国几何学家刘维尔（J. Liouville，1850）证明了惊人的**高维共形刚性定理**——当空间维数 $n \ge 3$ 时，$\mathbb{R}^n$ 开集上一切局部保角（共形）光滑映射仅仅局限在一个有限维李群（即由平移、旋转、均匀伸缩与**球面反演**生成的 $\frac{(n+1)(n+2)}{2}$ 维 Möbius 变换群）之内！高维拉普拉斯算子不再享受任意全纯变换下的不变性，唯独球面反演需要乘上一个精妙的幂次权重 $|x|^{2-n}$ 才能拯救调和性——这正是我们在 `§5.4.2` 即将邂逅的 **Kelvin 变换**，也是第 24 章 §24.1–§24.2（二维制服化定理与高维共形 Yamabe 方程）的核心几何伏笔。

![图 5.1：共轭调和正交场网与茹科夫斯基机翼绕流共形变换](./img/fig_5_1.png)

*图 5.1：二维共轭调和函数的等温正交场网与茹科夫斯基机翼共形变换。（a）$z$ 平面偏心圆盘绕流的等势线（蓝色虚线 $\phi = \text{const}$）与流线（品红实线 $\psi = \text{const}$）构成处处垂直的正交方格网；（b）经全纯映射 $w = z + a^2/z$ 保角变换后，无穷小正方格缩放 $|F'(z)|$ 倍仍保持正交方格，上表面网格挤压对应高速低压升力区，后缘 $w = 2a$ 满足 Kutta 平滑流出条件，直观印证二维拉普拉斯算子的共形不变性。*

### 5.1.3 避雷针为什么必须是尖的？角域分离变量与内凹奇点爆破

在第 4 章 §4.2 中我们得知，椭圆算子在区域**内部**具有极强的光滑化倾向。但是，当静电场遇到带有尖锐棱角或裂缝的金属导体**边界**时，会发生什么戏剧性的物理突变？

让我们走进雷雨云笼罩下的真实物理现场：1752 年富兰克林发明避雷针，工程师们早已熟知两条看似相反的铁律——其一，若想保护精密仪器免受强电场干扰，将其放进金属盒（法拉第笼）的**内部凸拐角**处，那里电场微弱得近乎为零；其二，避雷针顶端或高压电极若存在一根向外突刺的**尖针**（对外部空气区域而言，金属针尖包络出的是张角接近 $360^\circ = 2\pi$ 的**内凹角域**！），哪怕总电压不高，针尖表面附近的空气也会率先被强电场电离击穿，迸发出紫蓝色的电晕放电火花！**为什么仅仅改变边界折角的凹凸张角，电场强度就会在“清零死角”与“无穷大奇点”之间发生天翻地覆的相变？**

我们用严格而透明的数学在三分钟内揭晓谜底。考察二维平面上以原点 $r=0$ 为顶点的扇形楔角空气区域：

$$\Omega_\theta = \bigl\{(r\cos\varphi,\, r\sin\varphi) \in \mathbb{R}^2 : 0 < r < R,\ 0 < \varphi < \theta\bigr\},$$

其中楔角张开弧度 $\theta \in (0, 2\pi]$ 是刻画导体几何的唯一核心参数：
- 当 $0 < \theta < \pi$ 时，$\Omega_\theta$ 是**凸角域**（对应金属空腔内部的直角墙角 $\theta = \pi/2$ 或锐角凹槽）；
- 当 $\theta = \pi$ 时，$\Omega_\pi$ 是**光滑平直边界**上半圆盘；
- 当 $\pi < \theta \le 2\pi$ 时，导体金属占据余集夹角 $2\pi - \theta < \pi$ 向空气内部楔入，$\Omega_\theta$ 是**非凸内凹角域（Re-entrant Corner）**！例如建筑外墙直角拐角对应 $\theta = \frac{3\pi}{2}$（L 形区域），而厚度趋于零的半无限薄金属片边缘或锋利避雷针尖端则对应极限裂纹角 $\theta = 2\pi$！

设构成角域两壁的金属导体表面 $\varphi = 0$ 与 $\varphi = \theta$ 均良好接地（静电势恒为零：$u(r,0) = u(r,\theta) = 0$），远场圆弧 $r = R$ 上由雷云感应维持光滑非零正电势分布 $u(R,\varphi) = g(\varphi) \ge 0$（$g \not\equiv 0$）。在无空间电荷的空气域 $\Omega_\theta$ 内，电势 $u(r,\varphi)$ 满足极坐标下的二维拉普拉斯方程：

$$\Delta u = \partial_r^2 u + \frac{1}{r}\partial_r u + \frac{1}{r^2}\partial_\varphi^2 u = 0, \qquad (0 < r < R,\ 0 < \varphi < \theta). \tag{5.5}$$

我们既可以直接用分离变量试探 $u(r,\varphi) = \mathcal{R}(r)\Theta(\varphi)$，也可以直接调用命题 5.1 的共形魔法——幂映射 $w = F(z) = z^{\pi/\theta} = r^{\pi/\theta} e^{i\frac{\pi}{\theta}\varphi}$ 将张角为 $\theta$ 的楔形域 $\Omega_\theta$ 保角展平为张角为 $\pi$ 的上半圆盘 $\Omega_\pi$！在上半圆盘实轴边界 $\operatorname{Im} w = 0$ 上电势为零，全纯奇延拓给出正弦傅里叶级数展开。排除在顶点 $r \to 0$ 处电势无界发散（无穷静电能，物理不可实现）的负幂分支 $r^{-k\pi/\theta}$ 后，$\Omega_\theta$ 内任意有限能量静电势精确展开为本征角域模态的叠加：

$$u(r,\varphi) = \sum_{k=1}^\infty A_k \left(\frac{r}{R}\right)^{\frac{k\pi}{\theta}} \sin\left(\frac{k\pi}{\theta}\varphi\right), \qquad A_k = \frac{2}{\theta}\int_0^\theta g(\varphi)\sin\left(\frac{k\pi}{\theta}\varphi\right)d\varphi. \tag{5.6}$$

由于远场电势 $g(\varphi) \ge 0$ 且不恒为零，被积函数在 $(0,\theta)$ 上严格保号，故**第一主模态系数严格为正：$A_1 > 0$**！当观测点逼近导体尖端 $r \to 0^+$ 时，高阶项 $k \ge 2$ 以更快幂次衰减，尖端邻域的电势轮廓与**电场强度模长** $|\mathbf{E}| = |\nabla u| = \sqrt{(\partial_r u)^2 + r^{-2}(\partial_\varphi u)^2}$ 完全由 $k=1$ 主导项统治：

$$u_1(r,\varphi) = A_1 \left(\frac{r}{R}\right)^{\frac{\pi}{\theta}} \sin\left(\frac{\pi}{\theta}\varphi\right) \implies |\nabla u(r,\varphi)| = \frac{\pi A_1}{\theta R^{\pi/\theta}}\, r^{\frac{\pi}{\theta} - 1} + O\left(r^{\frac{2\pi}{\theta}-1}\right) \quad (r \to 0^+). \tag{5.7}$$

凝视幂指数 $\beta(\theta) := \frac{\pi}{\theta} - 1$，整个静电边界几何与现代椭圆正则性理论的三重画卷豁然洞开：

1. **凸角屏蔽区（$0 < \theta < \pi \implies \frac{\pi}{\theta} - 1 > 0$）**：当 $r \to 0^+$ 时，$|\nabla u(r,\varphi)| \propto r^{\frac{\pi}{\theta}-1} \to 0$！例如法拉第金属盒内部的直角角落 $\theta = \pi/2$，电势按 $r^2\sin(2\varphi) = 2xy$ 二次平坦趋零，电场强度按 $|\nabla u| \propto r^1 \to 0$ 线性熄灭；角落越尖窄（$\theta \ll \pi$），等势线越难以挤入深谷，形成天然的静电屏蔽死角。
2. **平直光滑区（$\theta = \pi \implies \frac{\pi}{\theta} - 1 = 0$）**：主导项 $u_1 \propto r\sin\varphi = y$，边界处电场强度收敛到有限非零常数 $|\nabla u(0)| = \frac{A_1}{R} > 0$，等势线平行均匀排列，解在直至边界上无穷阶光滑。
3. **内凹尖端奇异爆破区（$\pi < \theta \le 2\pi \implies -\frac{1}{2} \le \frac{\pi}{\theta} - 1 < 0$）**：此时电势本身 $u \propto r^{\pi/\theta}$ 依然连续趋于零（仅满足 Hölder 连续性 $u \in C^{0, \pi/\theta}(\overline{\Omega_\theta})$），但导数幂指数变成了**严格负数**！
   - 在建筑外拐角或 L 形波导内凹直角处（$\theta = \frac{3\pi}{2}$），$u_1 \propto r^{2/3}\sin(\frac{2}{3}\varphi)$，电场强度按 $|\nabla u| \propto r^{-1/3} \to +\infty$ 奇异发散；
   - 在半无限薄导体片边缘或锋利避雷针尖端处（$\theta = 2\pi$），$u_1 \propto r^{1/2}\sin(\frac{1}{2}\varphi)$，电场强度按最猛烈的平方根倒数律 **$|\nabla u| \propto r^{-1/2} \to +\infty$** 冲向无穷大！（这也同步解释了固体力学断裂理论中著名的模式 III 裂纹尖端应力强度因子 $r^{-1/2}$ 奇异性！）

> **【几何透视：有限能量 $H^1$ 与二阶导数 $H^2$ 决裂的第一现场】**
> 许多初学者会疑惑：既然避雷针尖端电场 $|\nabla u| \sim r^{\pi/\theta - 1}$ 冲向了无穷大，总静电能公式 `(5.2)` 会不会也变成无穷大而违背能量守恒？让我们在极坐标面元 $dx\,dy = r\,dr\,d\varphi$ 下检验尖端小邻域 $r \in (0,\delta)$ 内的静电能量积分与二阶导数（Hessian $D^2 u \sim r^{\pi/\theta - 2}$）平方积分：
>
> $$\int_0^\delta |\nabla u|^2 \, r\,dr \propto \int_0^\delta r^{2\left(\frac{\pi}{\theta}-1\right) + 1}\,dr = \int_0^\delta r^{\frac{2\pi}{\theta} - 1}\,dr < +\infty \quad (\text{因 } \frac{2\pi}{\theta} - 1 \ge 0 > -1),$$
>
> $$\int_0^\delta |D^2 u|^2 \, r\,dr \propto \int_0^\delta r^{2\left(\frac{\pi}{\theta}-2\right) + 1}\,dr = \int_0^\delta r^{\frac{2\pi}{\theta} - 3}\,dr = +\infty \quad (\text{当 } \theta \ge \pi \text{ 时指数 } \le -1\text{，当 } \theta > \pi \text{ 时严格发散！}).$$
>
> 这是一个足以震撼每一位分析学家的深刻计算：**大自然只要求总静电能有限（即第 11 章 §11.1 的 Sobolev 能量空间 $u \in H^1(\Omega_\theta)$），对一切张角 $\theta \in (0, 2\pi]$ 该能量积分都完美收敛！但只要区域出现内凹折角 $\theta > \pi$，哪怕右端源项 $f \equiv 0$、边界初值全为零，真实物理解也会当场跌出古典光滑空间 $C^1(\overline{\Omega_\theta})$ 乃至二阶 Sobolev 空间 $H^2(\Omega_\theta)$！** 这正是为什么在第 13 章 §13.1–§13.2 建立全局椭圆边界正则性（$f \in L^2 \implies u \in H^2(\Omega)$）时，数学家绝非吹毛求疵，而是被迫受物理铁律约束，必须假设区域边界 $C^2$ 光滑或区域为**凸集**！

### 5.1.4 计算实验室：内凹角域与避雷针尖端电场奇点的有限差分验证

为了亲眼目睹等势线如何在避雷针尖端密集挤压并精确测出公式 `(5.7)` 预言的奇异标度指数 $\frac{\pi}{\theta} - 1$，我们在二维笛卡尔网格上设计静电场边值问题的稀疏矩阵有限差分实验（对应计算脚本主题 `sec05_01_lightning_rod_singularity.py`）。

在均匀步长 $h$ 的正方形网格点 $(x_i, y_j) = (ih, jh)$ 上，对拉普拉斯算子采用经典二阶中心差分五点模板：

$$-(\Delta_h u)_{i,j} := \frac{4 u_{i,j} - u_{i+1,j} - u_{i-1,j} - u_{i,j+1} - u_{i,j-1}}{h^2} = 0.$$

从物理与几何保结构角度看，该离散算子之所以高度可靠，是因为它精确保持了**离散平均值性质** $u_{i,j} = \frac{1}{4}(u_{i+1,j} + u_{i-1,j} + u_{i,j+1} + u_{i,j-1})$，对应的刚度矩阵是对称正定不可约对角占优 M-矩阵，无条件满足离散强极值原理，绝不会在尖端附近诱发虚假非物理数值振荡。为了在有限网格上以高精度捕捉 $r \to 0$ 的幂律斜率，我们对齐网格节点使凹角顶点与开缝避雷针针尖精确落在整格点 $(0,0)$ 上，组装稀疏线性系统 `scipy.sparse.linalg.spsolve` 直接求解，并沿角平分线 $\varphi = \theta/2$ 提取梯度模长做双对数（log-log）线性回归。核心求解算法逻辑如下：

```python
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

def solve_corner_electrostatics(N=401, mode="slit"):
    """
    在 [-1, 1]^2 笛卡尔网格上求解内凹角域静电场 Laplace 边值问题
    mode="L_shape": 挖去第四象限 (x>0, y<0)，内凹张角 theta = 3*pi/2，理论奇异指数 -1/3
    mode="slit":    沿正半轴 (x>=0, y=0) 插入接地避雷针薄片，张角 theta = 2*pi，理论奇异指数 -1/2
    """
    x = np.linspace(-1.0, 1.0, N)
    h = x[1] - x[0]
    X, Y = np.meshgrid(x, x, indexing="ij")
    R, Phi = np.hypot(X, Y), np.mod(np.arctan2(Y, X), 2.0 * np.pi)

    # 标记活跃内部未知节点 active 与接地导体掩码 conductor
    on_outer_box = (np.abs(X) == 1.0) | (np.abs(Y) == 1.0)
    if mode == "L_shape":
        conductor = (X >= 0.0) & (Y <= 0.0)
        theta = 1.5 * np.pi
    else:  # 避雷针接地开缝薄片 y = 0, x >= 0
        conductor = (Y == 0.0) & (X >= 0.0)
        theta = 2.0 * np.pi

    active = (~on_outer_box) & (~conductor)
    idx_map = -np.ones((N, N), dtype=int)
    idx_map[active] = np.arange(np.sum(active))

    # 远场外框施加匹配首阶渐近行为的非负平滑边值 g >= 0，导体壁电势恒为 0
    u_bc = np.zeros((N, N))
    u_bc[on_outer_box & (~conductor)] = (R[on_outer_box & (~conductor)] ** (np.pi / theta)) * \
                                        np.sin(np.pi * Phi[on_outer_box & (~conductor)] / theta)

    # 组装五点离散负拉普拉斯稀疏矩阵 A * u_in = b
    rows, cols, vals = [], [], []
    b = np.zeros(np.sum(active))
    active_ij = np.argwhere(active)
    for k, (i, j) in enumerate(active_ij):
        rows.append(k); cols.append(k); vals.append(4.0)
        for ni, nj in ((i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)):
            nb = idx_map[ni, nj]
            if nb >= 0:
                rows.append(k); cols.append(nb); vals.append(-1.0)
            else:
                b[k] += u_bc[ni, nj]

    A = sp.csr_matrix((vals, (rows, cols)), shape=(len(b), len(b)))
    u = u_bc.copy()
    u[active] = spla.spsolve(A, b)

    # 中心差分恢复电场强度模长 |E| = |grad u|（避开开缝上下侧跨缝差分）
    Ex, Ey = np.gradient(u, h, h)
    E_mag = np.hypot(Ex, Ey)
    return X, Y, u, E_mag, theta
```

在这段精炼的代码中，当 `mode="L_shape"`（$\theta = 3\pi/2$）与 `mode="slit"`（$\theta = 2\pi$）分别运行时，远离针尖几个网格步长至外框之前的惯性标度区间 $r \in [5h, 0.4]$ 内，$\ln|\nabla u|$ 对 $\ln r$ 的数值测量点列笔直地落在斜率为 $-0.333$ 与 $-0.500$ 的解析直线上，直观印证了尖端放电奇点的几何必然性。

![图 5.2：内凹折角与避雷针尖端静电场奇点及双对数标度验证](./img/fig_5_2.png)

*图 5.2：边界折角几何对静电场奇异性的决定性操控及有限差分标度验证。（a）L 形内凹拐角（$\theta = 3\pi/2$）与（b）开缝避雷针尖端（$\theta = 2\pi$）的等势线挤压、电力线分布与场强 $\log_{10}|\nabla u|$ 云图；（c）沿角平分线的双对数标度实测曲线，精确复现公式 `(5.7)` 的临界相变律 $|\nabla u| \sim r^{\pi/\theta - 1}$：凸直角（$\theta=\pi/2$）场强线性屏蔽熄灭，凹角与尖端呈幂律奇异爆破。*

---

## 5.2 旋转对称性的魔力：平均值定理、强极值原理与 Hopf 边界引理

离开复杂的边界棱角回到区域 $\Omega \subset \mathbb{R}^n$ 的内部，调和函数立刻展现出令人叹为观止的平滑与守序品格。这一切奇迹的源泉，都可以归结为一个最朴素的几何事实：**拉普拉斯算子 $\Delta$ 是二阶微分算子中唯一（相差常数倍）具有欧氏平移与正交旋转不变性的算子！**

### 5.2.1 欧氏旋转不变性与球面通量恒等式

任取正交变换矩阵 $O \in \mathrm{O}(n)$（满足 $O^\top O = I_n$）和平移向量 $x_0 \in \mathbb{R}^n$，对复合函数 $v(x) = u(x_0 + Ox)$ 求 Hessian 矩阵，链式法则给出 $D^2 v(x) = O^\top (D^2 u)(x_0 + Ox) O$。由于矩阵的迹在正交相似变换下严格不变，我们立即得到：

$$\Delta v(x) = \operatorname{tr}\bigl(D^2 v(x)\bigr) = \operatorname{tr}\Bigl(O^\top (D^2 u)(x_0 + Ox) O\Bigr) = \operatorname{tr}\bigl((D^2 u)(x_0 + Ox)\bigr) = (\Delta u)(x_0 + Ox).$$

既然方程 $\Delta u = 0$ 在以任意点 $x \in \Omega$ 为球心的所有空间方向上绝对平等、毫无偏袒，那么点值 $u(x)$ 理应与以 $x$ 为中心的同心球面 $\partial B(x,r)$ 上的所有邻居取值存在着某种刚性的平衡关系。

为书写严密统一，我们在此固定全章的球体几何常数记号：记 $\mathbb{R}^n$ 中单位球面 $S^{n-1} = \partial B(0,1)$ 的 $(n-1)$ 维表面积为 **$\omega_n := |S^{n-1}| = \frac{2\pi^{n/2}}{\Gamma(n/2)}$**（从而一维 $\omega_1 = 2$，二维圆周长 $\omega_2 = 2\pi$，三维球面积 $\omega_3 = 4\pi$），半径为 $r$ 的球面面积为 $|\partial B(x,r)| = \omega_n r^{n-1}$；由锥体积积分 $\int_0^r \omega_n \rho^{n-1}\,d\rho = \frac{\omega_n}{n} r^n$，单位球 $B(0,1)$ 的 $n$ 维体积恰为 $|B(0,1)| = \frac{\omega_n}{n}$，半径为 $r$ 的球体积为 $|B(x,r)| = \frac{\omega_n}{n} r^n$。同时采用标准积分平均斜杠记号 $\fint_E f := \frac{1}{|E|}\int_E f$。

固定内点 $x \in \Omega$，对满足 $\overline{B(x,R)} \subset \Omega$ 的任意半径 $r \in (0, R]$，考察 $u \in C^2(\Omega)$ 在球面 $\partial B(x,r)$ 上的**球面平均值函数** $\phi(r)$：

$$\phi(r) := \fint_{\partial B(x,r)} u(y)\,dS(y) = \frac{1}{\omega_n r^{n-1}}\int_{\partial B(x,r)} u(y)\,dS(y) = \frac{1}{\omega_n}\int_{\partial B(0,1)} u(x + r z)\,dS(z). \tag{5.8}$$

请注意公式 `(5.8)` 最右端这一步看似不起眼、实则点石成金的几何缩放换元 $y = x + rz$（$z \in \partial B(0,1)$）：如果直接对左端的积分区域 $\partial B(x,r)$ 求关于半径 $r$ 的导数，运动曲面求导会显得繁琐；但拉回到**固定的单位球面 $\partial B(0,1)$** 后，半径 $r$ 仅仅作为被积函数内部的参数出现，求导与积分瞬间自由交换！

**引理 5.1（Euler–Poisson–Darboux 球面通量导数恒等式）** 设 $u \in C^2(\Omega)$ 且 $\overline{B(x,R)} \subset \Omega$，则球面平均值函数 $\phi(r)$ 在 $(0,R]$ 上连续可微，满足 $\lim_{r\to 0^+} \phi(r) = u(x)$，且其径向导数恒等于球体内部拉普拉斯平均值的 $\frac{r}{n}$ 倍：

$$\phi'(r) = \frac{1}{\omega_n r^{n-1}}\int_{B(x,r)} \Delta u(y)\,dy = \frac{r}{n}\fint_{B(x,r)} \Delta u(y)\,dy. \tag{5.9}$$

**证明** 在公式 `(5.8)` 最右端的固定积分域 $\partial B(0,1)$ 上对 $r$ 求导，利用链式法则 $\frac{\partial}{\partial r} u(x+rz) = \nabla u(x+rz)\cdot z$。注意到在真实球面 $y = x + rz \in \partial B(x,r)$ 上，单位向量 $z = \frac{y-x}{r}$ 分毫不差正是球面的**单位外法向 $\boldsymbol{\nu}(y)$**！将其换元拉回球面 $\partial B(x,r)$ 并调用高斯散度定理，三行即成：

$$\begin{aligned}
\phi'(r) &= \frac{1}{\omega_n}\int_{\partial B(0,1)} \nabla u(x+rz)\cdot z\,dS(z) = \frac{1}{\omega_n r^{n-1}}\int_{\partial B(x,r)} \nabla u(y)\cdot \boldsymbol{\nu}(y)\,dS(y) \\
&= \frac{1}{\omega_n r^{n-1}}\int_{B(x,r)} \Delta u(y)\,dy = \frac{r}{n} \left(\frac{n}{\omega_n r^n}\int_{B(x,r)} \Delta u(y)\,dy\right) = \frac{r}{n}\fint_{B(x,r)} \Delta u(y)\,dy.
\end{aligned}$$

再由 $u$ 在 $x$ 点的连续性，当 $r \to 0^+$ 时被积函数 $u(x+rz)$ 在紧集 $\partial B(0,1)$ 上一致收敛于常数 $u(x)$，故 $\lim_{r\to 0^+} \phi(r) = u(x)$。证毕。$\blacksquare$

> **【物理洞察：球面膨胀速度等于内部总源强】**
> 公式 `(5.9)` 的物理含义透明如水晶：在稳态热传导或静电场中，$-\nabla u \cdot \boldsymbol{\nu}$ 是流出球面 $\partial B(x,r)$ 的热通量（或电通量）。如果球体内部没有热源或电荷（$\Delta u = 0$），穿过球面的净总通量必为零，因此无论你把测量球面吹大还是缩小，球面上的平均温度 $\phi(r)$ 连一丝一毫都不能改变，永远锁死在球心初值 $\phi(0^+) = u(x)$ 上！反之，若球内到处是吸热汇（$\Delta u \ge 0$，称为**下调和函数 Subharmonic Function**，因其图像位于同边值调和膜之下），热量必须从球外向球心涌入（$\nabla u\cdot\boldsymbol{\nu} \ge 0$），球面平均温度便随半径 $r$ 单调递增 $\phi'(r) \ge 0$，中心点温度必然不高于周围球面的平均值！

由引理 5.1 顺水推舟，我们立即收获刻画调和函数本质的**平均值定理**：

**定理 5.2（调和函数的球面/球体平均值性质及逆定理）**
1. **（正定理）** 若 $u \in C^2(\Omega)$ 在 $\Omega$ 上调和（$\Delta u = 0$），则对任意满足 $\overline{B(x,r)} \subset \Omega$ 的球 $B(x,r)$，中心点值严格等于球面平均值与实心球体平均值：
   $$u(x) = \fint_{\partial B(x,r)} u(y)\,dS(y) = \fint_{B(x,r)} u(y)\,dy.$$
   更一般地，若 $u \in C^2(\Omega)$ 满足 $\Delta u \ge 0$（下调和），则 $\phi(r)$ 单调不减，从而 $u(x) \le \fint_{\partial B(x,r)} u\,dS$ 且 $u(x) \le \fint_{B(x,r)} u\,dy$；若 $\Delta u \le 0$（上调和），上述不等号全部反向。
2. **（逆定理）** 反之，若 $u \in C^2(\Omega)$ 对每个满足 $\overline{B(x,r)} \subset \Omega$ 的球都满足球面平均值性质 $u(x) = \fint_{\partial B(x,r)} u\,dS$，则 $u$ 在 $\Omega$ 内必为调和函数（事实上，即便仅假定 $u \in C^0(\Omega)$ 满足球面平均值性质，无需事先假设可微，$u$ 也自动属于 $C^\infty(\Omega)$ 且调和，参见本章习题 5.4）。

**证明** （1）当 $\Delta u \ge 0$ 时，由引理 5.1 知对一切 $\rho \in (0,r]$ 有 $\phi'(\rho) \ge 0$，故 $u(x) = \lim_{\rho\to 0^+} \phi(\rho) \le \phi(r) = \fint_{\partial B(x,r)} u\,dS$。为过渡到实心球体平均值，只需按同心洋葱壳将实心球积分拆解为球面积分对半径 $\rho \in (0,r)$ 的叠合（极坐标余面积公式）：

$$\int_{B(x,r)} u(y)\,dy = \int_0^r \left(\int_{\partial B(x,\rho)} u(y)\,dS(y)\right)d\rho = \int_0^r \omega_n \rho^{n-1} \phi(\rho)\,d\rho \ge u(x)\int_0^r \omega_n \rho^{n-1}\,d\rho = |B(x,r)|\,u(x).$$

两边同除以球体积 $|B(x,r)|$ 即得 $u(x) \le \fint_{B(x,r)} u\,dy$。当 $\Delta u = 0$ 时，$\phi'(\rho) \equiv 0 \implies \phi(\rho) \equiv u(x)$，上述不等式全部取等号。
（2）若对一切小球有 $\phi(r) \equiv u(x)$，则 $\phi'(r) \equiv 0$。若在某点 $x_0 \in \Omega$ 处 $\Delta u(x_0) \neq 0$（不妨设 $\Delta u(x_0) > 0$），因 $\Delta u \in C^0(\Omega)$，必存在充分小半径 $r_0 > 0$ 使在 $B(x_0, r_0)$ 上处处有 $\Delta u(y) > 0$。代入公式 `(5.9)` 得 $\phi'(r_0) = \frac{r_0}{n}\fint_{B(x_0,r_0)} \Delta u\,dy > 0$，与 $\phi'(r_0) = 0$ 矛盾！故在 $\Omega$ 内处处有 $\Delta u = 0$。$\blacksquare$

### 5.2.2 线性极小马鞍面几何与强极值原理

在写下极值原理的严格证明之前，让我们先在脑海中勾勒调和函数图像 $z = u(x_1, \dots, x_n)$ 在 $\mathbb{R}^{n+1}$ 空间中的立体几何姿态。

假如一张光滑曲面 $z = u(x)$ 在区域内部某点 $x_0 \in \Omega$ 鼓起了一座局部山峰（局部极大值），那么在山顶处切平面必然水平：$\nabla u(x_0) = \mathbf{0}$，此时图像曲面在 $x_0$ 处的 $n$ 个正交**主曲率** $\kappa_1, \kappa_2, \dots, \kappa_n$ 恰好就是二阶导数 Hessian 实对称矩阵 $D^2 u(x_0)$ 的 $n$ 个特征值！山峰朝各个方向都向下弯曲，意味着所有特征值非正 $\kappa_i \le 0$（若严格鼓起则至少一个 $\kappa_i < 0$）。然而，拉普拉斯方程 $\Delta u(x_0) = \operatorname{tr}(D^2 u(x_0)) = \sum_{i=1}^n \kappa_i = 0$ 却立下了一道冷酷的几何平衡铁律：**调和曲面在任何驻点处的平均曲率恒为零！** 如果它在 $x_1$ 方向向下拱起弯曲（$\kappa_1 < 0$），为了把曲率总和拉回零，它就**必须在某个正交方向 $x_j$ 上以等量曲率向上翘起（$\kappa_j > 0$）**——就像一张绷紧在扭曲马镫框上的肥皂膜，每一点都是双向反向弯曲的**马鞍面（Saddle Surface，在二维下高斯曲率 $K = \det(D^2 u) = u_{xx}u_{yy} - u_{xy}^2 = -u_{xx}^2 - u_{xy}^2 \le 0$ 处处非正！）**。马鞍面上骑手前后翘起、左右下垂，绝无可能凭空隆起一个封闭的制高点！

不仅如此，哪怕退一步考虑退化的“平顶山峰”（所有二阶导数恰巧同时为零 $\kappa_i = 0$，单纯靠二阶导数检验无法排除），球体平均值性质也能像多米诺骨牌一样把这片平顶无限蔓延至整个连通区域：

![图 5.3：调和曲面的马鞍主曲率平衡与球面平均极值传播链](./img/fig_5_3.png)

*图 5.3：强极值原理的双重几何诠释。（a）调和曲面 $u(x_1, x_2) = (x_1^2 - x_2^2)/2$ 在驻点处的主曲率之和恒为零（$\kappa_1 + \kappa_2 = 0$），一侧下弯必伴随正交侧等量上翘成马鞍面，彻底封死局部山峰（右上插图）；（b）若内点 $x_0$ 达到全局上确界 $M$，实心球平均性质迫使整颗球 $B(x_0,r_0)$ 恒等于 $M$，并借重叠球链传染铺满整个连通区域 $\Omega$。*

**定理 5.3（强极值原理与弱极值原理，Strong & Weak Maximum Principles）** 设 $\Omega \subset \mathbb{R}^n$ 为**连通**开集，$u \in C^2(\Omega)$ 为下调和函数（即在 $\Omega$ 内满足 $\Delta u \ge 0$）。
1. **（内部强极值原理）** 若存在某个内点 $x_0 \in \Omega$，使得 $u(x_0) = M := \sup_{x\in\Omega} u(x)$（即 $u$ 在区域内部达到了全局上确界），则 $u$ 在整个连通区域 $\Omega$ 上**恒等于常数 $M$**！
2. **（有界域弱极值原理）** 若进一步设 $\Omega$ 有界且 $u \in C^2(\Omega) \cap C^0(\bar{\Omega})$，则 $u$ 必定在闭合边界 $\partial\Omega$ 上取到其全局最大值：
   $$\max_{x\in\bar{\Omega}} u(x) = \max_{x\in\partial\Omega} u(x).$$
3. **（调和双侧极值原理与连续依赖性）** 若 $u \in C^2(\Omega)\cap C^0(\bar{\Omega})$ 在有界连通域 $\Omega$ 内调和（$\Delta u = 0$），对 $u$ 与 $-u$ 同时应用上述结论可知：除非 $u$ 是常数，否则 $u$ 的全局最大值与全局最小值都**严格只能在边界 $\partial\Omega$ 上取得**；特别地，对同方程 $-\Delta u_1 = -\Delta u_2 = f$ 的任意两个解，其内部最大误差受边界最大误差完全控制（**Dirichlet 问题唯一性与 $L^\infty$ 稳定性**）：
   $$\|u_1 - u_2\|_{L^\infty(\Omega)} = \|u_1 - u_2\|_{L^\infty(\partial\Omega)}.$$

**【证明几何策略】** 为什么不需要任何复杂的偏导数硬算就能证出强极值原理？核心武器是**实心球体积平均值与点集拓扑连通性的联姻**！如果最高海拔为 $M$ 的点 $x_0$ 周围哪怕有一小块邻域比 $M$ 矮了一丁点，整个实心球 $B(x_0,r)$ 的平均海拔就会被严格拉低到 $M$ 以下，直接违背下调和不等式 $M = u(x_0) \le \fint_{B(x_0,r)} u$！这迫使最高点集 $\Sigma = \{x\in\Omega : u(x)=M\}$ 既是相对闭集（连续性），又是开集（球平均传染），在连通空间 $\Omega$ 中除了铺满全集别无选择。注意连通性假设不可或缺：若 $\Omega = B_1(0) \cup B_1(5e_1)$ 是两个互不相交的孤立房间，一间保持 $100^\circ\mathrm{C}$、另一间保持 $0^\circ\mathrm{C}$ 当然处处调和且非常数！

**证明** （1）设存在 $x_0 \in \Omega$ 使 $u(x_0) = M = \sup_\Omega u < +\infty$。定义达到最大值 $M$ 的水平集 $\Sigma := \{x \in \Omega : u(x) = M\}$。首先，按假设 $x_0 \in \Sigma$，故 $\Sigma \neq \varnothing$；其次，因 $u \in C^0(\Omega)$，$\Sigma = u^{-1}(\{M\})$ 在 $\Omega$ 的子空间拓扑下是**相对闭集**。
下面证明 $\Sigma$ 同时是**开集**：任取一点 $\bar{x} \in \Sigma$，取充分小半径 $r > 0$ 使 $\overline{B(\bar{x}, r)} \subset \Omega$。由定理 5.2 的下调和球平均不等式及 $u(y) \le M$，有：

$$M = u(\bar{x}) \le \fint_{B(\bar{x}, r)} u(y)\,dy \le \fint_{B(\bar{x}, r)} M\,dy = M \implies \int_{B(\bar{x}, r)} \bigl(M - u(y)\bigr)\,dy = 0.$$

注意到被积函数 $M - u(y) \ge 0$ 在开球 $B(\bar{x},r)$ 上连续且非负！一个非负连续函数的积分等于零，当且仅当该函数处处恒为零（否则若某点处 $M - u(y_1) > 0$，连续性保证一小块邻域内严格正，积分必严格大于零）。因此对一切 $y \in B(\bar{x}, r)$ 皆有 $u(y) = M$，即整颗开球 $B(\bar{x}, r) \subset \Sigma$，故 $\Sigma$ 是开集！
由于 $\Omega$ 是连通开集，其中唯一既开又相对闭的非空子集只能是全集 $\Sigma = \Omega$，即 $u \equiv M$。
（2）当 $\Omega$ 有界且 $u \in C^0(\bar{\Omega})$ 时，紧集 $\bar{\Omega}$ 上的连续函数必在某点 $x_* \in \bar{\Omega} = \Omega \cup \partial\Omega$ 达到最大值 $M = \max_{\bar{\Omega}} u$。若 $x_* \in \partial\Omega$，结论已成立；若 $x_* \in \Omega$，对 $x_*$ 所在的连通分支 $\Omega_0$ 应用（1）知 $u$ 在 $\Omega_0$ 上恒等于 $M$，由连续性延拓至非空边界 $\partial\Omega_0 \subset \partial\Omega$ 上仍有 $u = M$，故 $\max_{\partial\Omega} u = M$。
（3）令 $w = u_1 - u_2$，则 $\Delta w = -f - (-f) = 0$。对调和函数 $w$ 与 $-w$ 在 $\bar{\Omega}$ 上分别应用（2），立得 $\max_{\bar{\Omega}} |w| = \max_{\partial\Omega} |w|$。证毕。$\blacksquare$

回望第 4 章 §4.4 Hadamard 的椭圆 Cauchy 反例（单侧边界高频扰动 $\frac{1}{k}\sin(kx)$ 在内部指数爆炸为 $\frac{1}{k}\sinh(ky)$），定理 5.3（3）给出了最圆满的几何回应：一旦把单侧开口边界合拢为**包围整个区域的闭合边界 $\partial\Omega$** 并指定 Dirichlet 电势，指数增长分支在远处边界上无处藏身，任何频率的边界测量误差 $\varepsilon$ 在区域内部都被死死压制在 $\varepsilon$ 以内，存在性之外的**唯一性与连续依赖性**瞬间坚如磐石！

### 5.2.3 Hopf 边界点引理：内切球壁垒与严格非零法向通量

强极值原理告诉我们：非常数下调和函数 $u$（$\Delta u \ge 0$）的最大值点 $x_0$ 一定被“挤”到了区域边界 $\partial\Omega$ 上，对于内部所有点 $x \in \Omega$ 都有严格不等式 $u(x) < u(x_0)$。如果我们沿着单位外法向 $\boldsymbol{\nu}(x_0)$ 从腔体内部走向边界极大点 $x_0$，单侧极限显然保证外法向导数非负：$\frac{\partial u}{\partial\boldsymbol{\nu}}(x_0) \ge 0$。

然而，在自由边界问题（第 21 章）、静电感应正性分析（`§5.4.1`）以及几何流（第 22–23 章）中，仅仅知道“$\ge 0$”远远不够——我们需要铁板钉钉的**严格正号 $\frac{\partial u}{\partial\boldsymbol{\nu}}(x_0) > 0$**！从物理直觉想：既然房间内部有吸热汇或处于无源平衡（$\Delta u \ge 0$），全屋最烫的一点 $x_0$ 出现在墙壁上，且屋内每一点都比 $x_0$ 冷，那么热量必定正源源不断地穿过 $x_0$ 从墙外往屋里灌入，墙壁法向温度梯度怎么可能恰好退化成零（水平相切）呢？1927 年，德国数学家 Eberhard Hopf（以及独立发现的 Oleinik）通过精妙绝伦的**内切球高斯壁垒法**证明了这一深刻定性事实。

**定理 5.4（Hopf 边界点引理，Hopf Boundary Point Lemma）** 设 $\Omega \subset \mathbb{R}^n$ 为开集，函数 $u \in C^2(\Omega) \cap C^0(\bar{\Omega})$ 在 $\Omega$ 内满足下调和条件 $\Delta u \ge 0$。假设边界点 $x_0 \in \partial\Omega$ 满足如下两个条件：
1. **（严格局部极大性）** 对一切内点 $x \in \Omega$，均有严格不等式 $u(x) < u(x_0)$；
2. **（几何内球条件，Interior Sphere Condition）** 存在一颗完全含于区域内部的开球 $B(y, R) \subset \Omega$，它在边界上恰好与 $\partial\Omega$ 内切于 $x_0$（即 $x_0 \in \partial B(y, R)$ 且 $\overline{B(y,R)} \cap \partial\Omega = \{x_0\}$）。

若 $u$ 在 $x_0$ 处沿外法向 $\boldsymbol{\nu} = \frac{x_0 - y}{R}$（或任何指向球外横截方向）存在单侧方向导数（例如 $u \in C^1(\Omega \cup \{x_0\})$），则必有严格正不等式：

$$\frac{\partial u}{\partial\boldsymbol{\nu}}(x_0) := \lim_{h \to 0^+} \frac{u(x_0) - u(x_0 - h\boldsymbol{\nu})}{h} > 0.$$

进一步，若 $\Omega$ 连通且仅假设 $u(x) \le u(x_0)$（$\forall x \in \Omega$），则要么 $u$ 在 $\Omega$ 上恒为常数，要么仍有 $\frac{\partial u}{\partial\boldsymbol{\nu}}(x_0) > 0$。

**【证明几何策略 / 壁垒探针思想】** 为什么定理 5.2 的球面平均法在边界点 $x_0$ 突然失灵了？因为以边界点 $x_0$ 为球心的球总会有一半伸到区域 $\Omega$ 外面去！Hopf 的神来之笔在于：**在区域内部塞进一颗紧贴 $x_0$ 的内切球 $B(y, R) \subset \Omega$，并挖掉同心内核构成环形球壳 $A := B(y, R) \setminus \overline{B(y, R/2)}$**。在这个环形球壳上，内圈球面 $|x-y| = R/2$ 完全悬在 $\Omega$ 内部，由于连续函数 $u$ 在紧集内圈球面上严格小于 $u(x_0)$，那里天然留出了一道正的高度落差 $\delta = u(x_0) - \max_{\partial B(y,R/2)} u > 0$！我们只需在球壳 $A$ 上手工锻造一个径向辅助函数（**壁垒函数 Barrier**）：

$$v(x) := e^{-\lambda |x-y|^2} - e^{-\lambda R^2}, \qquad x \in \bar{A}, \tag{5.10}$$

它在外圈球面 $|x-y|=R$（含切点 $x_0$）上恒为零，在内圈球面 $|x-y|=R/2$ 上严格大于零，而在切点 $x_0$ 处向外的斜率严格负（$\frac{\partial v}{\partial\boldsymbol{\nu}}(x_0) < 0$）。只要把指数衰减参数 $\lambda > 0$ 调得足够大，指数函数的强烈径向下凸弯曲就会战胜高维球面面积扩散阻力，迫使 $\Delta v > 0$ 在整个球壳 $A$ 上成立！于是组合函数 $w = u + \varepsilon v$ 依然下调和（$\Delta w \ge 0$），并在球壳内外两条边界上都被压在 $u(x_0)$ 之下——弱极值原理立刻保证 $u(x) \le u(x_0) - \varepsilon v(x)$ 在 $x_0$ 内侧成立，如同一把坚硬的斜楔从下方将 $u$ 顶起，彻底封死了 $u$ 在 $x_0$ 处水平着陆的可能！

![图 5.4：Hopf 边界引理的内切球径向壁垒构造与尖角失效反例](./img/fig_5_4.png)

*图 5.4：Hopf 边界点引理的内切球壁垒几何与凸角反例。（a）在满足内球条件的边界极大点 $x_0$ 内侧构造环形球壳 $A = B(y,R)\setminus\overline{B(y,R/2)}$ 与强下调和指数壁垒 $v(x) = e^{-\lambda|x-y|^2} - e^{-\lambda R^2}$，从上方压迫真实解 $u$ 以严格正斜率撞向边界；（b）在凸直角 $\theta = \pi/2$ 顶点处无法塞入任何内切球，$u = -2x_1 x_2$ 在极大点 $x_0=(0,0)$ 处法向导数退化为零，印证内球条件的几何必要性。*

**证明** 在内切球壳 $A = \{x \in \mathbb{R}^n : R/2 < |x-y| < R\} \subset B(y,R) \subset \Omega$ 上考察公式 `(5.10)` 定义的平滑径向函数 $v(x)$。对每个坐标分量 $i = 1,\dots,n$ 求一阶与二阶偏导：

$$\partial_{x_i} v(x) = -2\lambda(x_i - y_i)e^{-\lambda|x-y|^2}, \qquad \partial_{x_i}^2 v(x) = \bigl(4\lambda^2(x_i - y_i)^2 - 2\lambda\bigr)e^{-\lambda|x-y|^2}.$$

对 $i = 1,\dots,n$ 求和，注意到在球壳 $A$ 上处处有 $|x-y| > R/2$：

$$\Delta v(x) = \bigl(4\lambda^2 |x-y|^2 - 2n\lambda\bigr)e^{-\lambda|x-y|^2} \ge \lambda\bigl(\lambda R^2 - 2n\bigr)e^{-\lambda|x-y|^2}.$$

固定选取实常数 $\lambda := \frac{4n}{R^2} > 0$，则在球壳 $A$ 内处处严格有 $\Delta v(x) > 0$！
接下来在球壳 $A$ 的两层闭合边界 $\partial A = \partial B(y, R) \cup \partial B(y, R/2)$ 上核验函数 $w_\varepsilon(x) := u(x) + \varepsilon v(x)$（待定小常数 $\varepsilon > 0$）的边界上界：
1. 在**外球面** $x \in \partial B(y, R)$ 上：按构造 $v(x) = e^{-\lambda R^2} - e^{-\lambda R^2} = 0$。同时 $\partial B(y,R) \setminus \{x_0\} \subset \Omega$，由条件 1 知对一切 $x \in \partial B(y,R)$ 皆有 $w_\varepsilon(x) = u(x) \le u(x_0)$。
2. 在**内球面** $x \in \partial B(y, R/2)$ 上：由于紧集 $\partial B(y, R/2) \subset \Omega$ 完全位于区域内部，连续函数 $u$ 在其上达到的最大值必严格小于 $u(x_0)$，即间隙 $\delta := u(x_0) - \max_{\partial B(y,R/2)} u > 0$。在内球面上 $v(x) = e^{-\lambda R^2/4} - e^{-\lambda R^2} > 0$ 为正数，故只需选定充分小的正数：
   $$\varepsilon := \frac{\delta}{e^{-\lambda R^2/4} - e^{-\lambda R^2}} > 0,$$
   即保证在内球面 $\partial B(y, R/2)$ 上同样有 $w_\varepsilon(x) \le (u(x_0) - \delta) + \delta = u(x_0)$！

现在，在有界球壳 $A$ 上，$\Delta w_\varepsilon = \Delta u + \varepsilon \Delta v \ge 0 + 0 = 0$，且在全边界 $\partial A$ 上 $w_\varepsilon \le u(x_0) = w_\varepsilon(x_0)$。对下调和函数 $w_\varepsilon$ 在 $\bar{A}$ 上施用定理 5.3（2）的弱极值原理，可知对球壳内一切点 $x \in A$ 恒有 $u(x) + \varepsilon v(x) \le u(x_0)$。
特别地，取沿单位外法向 $\boldsymbol{\nu} = \frac{x_0 - y}{R}$ 向内退回步长 $h \in (0, R/2)$ 的径向线段点 $x = x_0 - h\boldsymbol{\nu} \in A$（注意 $v(x_0) = 0$），移项除以 $h > 0$ 得差商不等式：

$$\frac{u(x_0) - u(x_0 - h\boldsymbol{\nu})}{h} \ge -\varepsilon \, \frac{v(x_0) - v(x_0 - h\boldsymbol{\nu})}{h}.$$

令 $h \to 0^+$ 取极限，立即得出严格正下界：

$$\frac{\partial u}{\partial\boldsymbol{\nu}}(x_0) \ge -\varepsilon \nabla v(x_0)\cdot \boldsymbol{\nu} = \varepsilon \cdot 2\lambda R e^{-\lambda R^2} > 0!$$

若仅设 $u(x) \le u(x_0)$ 且 $u$ 在连通域 $\Omega$ 上非常数，由定理 5.3（1）强极值原理知在 $\Omega$ 内部绝不可能有任何点达到最大值 $u(x_0)$，从而自动回到条件 1 的严格不等式 $u(x) < u(x_0)$。证毕。$\blacksquare$

> **【几何反例警钟：凸角与凹角在边界理论中的对偶宿命！】**
> 许多读者读完 Hopf 引理后会问：“**内球条件**真的是本质几何限制，还是纯粹为了方便构造函数 $v$ 的技术性假设？”请立刻把目光移回我们在 `§5.1.3` 刚刚算出的楔形角域精确解！
> 在凸直角扇形域 $\Omega_{\pi/2} = \{(x_1, x_2) : x_1 > 0, x_2 > 0, x_1^2 + x_2^2 < 1\}$ 上考察非常数调和函数 $u(x_1, x_2) = -2 x_1 x_2 = -r^2 \sin(2\varphi)$。在扇形域内部处处有 $u(x_1, x_2) < 0$，而在直角尖端原点 $x_0 = (0,0) \in \partial\Omega_{\pi/2}$ 处达到全局严格最大值 $u(0,0) = 0$！然而直接计算梯度 $\nabla u(x_1, x_2) = (-2x_2, -2x_1)$，在尖端 $(0,0)$ 处**沿任何射入扇形内部的方向导数全都等于零：$\nabla u(0,0) = (0,0)$**，Hopf 引理的严格正斜率结论彻底失效！为什么？正是因为 $90^\circ$ 凸尖角太窄了，任何半径 $R > 0$ 的圆球只要想在内部接触顶点 $(0,0)$，它的两侧圆弧就必然刺穿坐标轴伸到区域外面去——**内球条件在凸尖角处几何破缺！**
> 把 `§5.1.3` 与 `§5.2.3` 合在一起，我们看到了一幅惊心动魄的椭圆边界对偶图景（对于光滑 $C^2$ 边界，每一点既有内切球又有外切球，天下太平）：
> - **凸折角（$\theta < \pi$，有外切球、无内切球）**：梯度在角顶被过度压平至零 $|\nabla u| \sim r^{\pi/\theta - 1} \to 0$，光滑性完好，但 **Hopf 严格非零边界引理破产**；
> - **内凹折角（$\theta > \pi$，有内切球、无外切球）**：内切球畅通无阻，不仅外法向斜率大于零，甚至矫枉过正冲向无穷大 $|\nabla u| \sim r^{\pi/\theta - 1} \to +\infty$，**边界 $C^1 / H^2$ 光滑正则性破产**！

作为 Hopf 引理立竿见影的威力展示，考虑光滑有界连通绝热腔体 $\Omega$（$C^2$ 边界自然处处满足内球条件）上的**纯 Neumann 边值问题**：$-\Delta u = f$（$x \in \Omega$），$\frac{\partial u}{\partial\boldsymbol{\nu}} = g$（$x \in \partial\Omega$）。若 $u_1, u_2 \in C^2(\Omega)\cap C^1(\bar{\Omega})$ 都是经典解，差函数 $w = u_1 - u_2$ 在 $\Omega$ 内调和且满足齐次绝热边界 $\frac{\partial w}{\partial\boldsymbol{\nu}}|_{\partial\Omega} = 0$。假如 $w$ 不是常数，由强极值原理 $w$ 必在某边界点 $x_0 \in \partial\Omega$ 严格大于内部一切点；但 Hopf 引理（定理 5.4）当场断定 $\frac{\partial w}{\partial\boldsymbol{\nu}}(x_0) > 0$，与绝热条件 $\frac{\partial w}{\partial\boldsymbol{\nu}}(x_0) = 0$ 正面相撞！由此三句话便严格证出：**连通光滑区域上 Neumann 泊松方程的经典解在相差一个任意加法常数的意义下唯一**（物理上静电势零点可任意平移，而电场 $-\nabla u$ 绝对唯一；至于解存在的总通量相容条件 $\int_\Omega f\,dx + \int_{\partial\Omega} g\,dS = 0$，将在第 12 章 §12.4 Fredholm 择一性中从共振正交补高度彻底解决）。

---

## 5.3 点电荷与高斯通量：基本解为什么在二维是对数而在三维是反比？

在 `§5.2` 中我们摸清了无源调和方程 $\Delta u = 0$ 的脾性；现在我们向平静的空间投入电荷与热源，正面求解全空间 $\mathbb{R}^n$ 上的**非齐次泊松方程** $-\Delta u(x) = f(x)$。按照线性叠加原理（其严格广义函数语言将在第 10 章 §10.2–§10.3 全面展开），任意连续分布的电荷体密度 $f(y)$ 都可以看作无穷多个无穷小“点电荷” $f(y)\,dy\,\delta_y(x)$ 的空间积分拼合。因此，整座势论大厦的拱顶石只有一个问题：**在原点 $x = 0$ 放置一颗总电量为 $+1$ 的理想单位点电荷，它在 $n$ 维全空间激发的静电势 $\Phi(x)$ 长什么样？**

### 5.3.1 抛弃盲猜常微分方程：从球面高斯总通量守恒一眼读出基本解

用分布记号写下单位点电荷方程：

$$-\Delta \Phi(x) = \delta_0(x), \qquad x \in \mathbb{R}^n. \tag{5.11}$$

许多传统教材在此处的做法令人沮丧：先在挖去原点的空间 $\mathbb{R}^n \setminus \{0\}$ 上设径向函数 $\Phi(x) = \psi(|x|)$，写出二阶常微分方程 $\psi''(r) + \frac{n-1}{r}\psi'(r) = 0$ 解出两族常数，最后再大费周章地用分部积分反推古怪的归一化常数 $\frac{1}{(n-2)\omega_n}$。这种倒果为因的算术掩盖了背后最壮丽的物理与几何真相！事实上，结合第 1 章 §1.5 的**标度变换群**与**高斯球面总通量守恒**，无需解任何二阶常微分方程，我们一眼就能直接读出全部维数下的精确基本解：

> **【标度直觉：为什么 $n=2$ 是全宇宙的对数分水岭？】**
> 先做一秒钟量纲标度测试：在空间伸缩变换 $x \mapsto \lambda x$（$\lambda > 0$）下，Dirac 点源代表着总积分为 $1$ 的密度（$\int_{\mathbb{R}^n} \delta_0(x)\,dx = 1$），因此换元给出重标度性质 $\delta_0(\lambda x) = \lambda^{-n} \delta_0(x)$；与此同时，二阶导数算子缩放两次给出 $\Delta_x \bigl(\Phi(\lambda x)\bigr) = \lambda^2 (\Delta\Phi)(\lambda x)$。要想让方程 $-\Delta\Phi = \delta_0$ 在尺度伸缩下保持不变，电势 $\Phi$ 的标度幂指数 $\beta$（即 $\Phi(\lambda x) = \lambda^\beta \Phi(x)$）必须精确满足：
>
> $$\beta - 2 = -n \implies \beta = 2 - n \iff \Phi(\lambda x) = \lambda^{2-n}\Phi(x)! \tag{5.12}$$
>
> 看！当 $n = 3$ 时，$\beta = -1 \implies \Phi(x) \propto |x|^{-1}$（牛顿万有引力势与库仑静电势！）；当 $n = 1$ 时，$\beta = +1 \implies \Phi(x) \propto |x|$；唯独当空间维数恰好等于 **$n = 2$** 时，临界标度指数撞上了零 **$\beta = 2 - 2 = 0$**！非常数径向函数不可能严格满足 $\Phi(\lambda x) = \Phi(x)$，标度不变性遂退化为“伸缩转化成加法平移”的对数律 $\Phi(\lambda x) = \Phi(x) - C\ln\lambda$，直接宣告二维电势必然是对数函数 $\ln|x|$！

现在，让我们用**球面高斯通量定律**直接算出精确系数，连一丝待定常数都不留！

由于原点处的点电荷 $\delta_0$ 与算子 $-\Delta$ 在正交旋转群 $\mathrm{O}(n)$ 下均严格不变，点源激发的电势必为纯径向函数 $\Phi(x) = \psi(r)$（其中 $r = |x| > 0$），对应的径向电场强度矢量为 $\mathbf{E}(x) = -\nabla\Phi(x) = -\psi'(r)\frac{x}{r}$。任取半径 $r > 0$ 的同心球体 $B(0,r)$ 包围原点，将点电荷方程 `(5.11)` 在 $B(0,r)$ 上积分：因为原点 $0 \in B(0,r)$ 永远被包在球内，**无论球面半径 $r$ 是微米尺度还是光年尺度，穿过球面 $\partial B(0,r)$ 向外流出的总电通量恒等于总电荷量 $+1$！** 注意球面单位外法向恰为 $\boldsymbol{\nu}(x) = \frac{x}{r}$，高斯散度定理一步给出：

$$1 = \int_{B(0,r)} (-\Delta\Phi)\,dx = \int_{\partial B(0,r)} (-\nabla\Phi(x))\cdot\boldsymbol{\nu}(x)\,dS(x) = -\psi'(r)\cdot |\partial B(0,r)| = -\psi'(r)\,\omega_n r^{n-1}. \tag{5.13}$$

看！由于球面表面积随半径按 $\omega_n r^{n-1}$ 膨胀，固定总量为 $1$ 的电力线被均匀摊薄在球面上，径向电场强度别无选择，必须严格等于球面积的倒数：

$$-\psi'(r) = \frac{1}{\omega_n r^{n-1}} \iff \psi'(r) = -\frac{1}{\omega_n r^{n-1}}. \tag{5.14}$$

对一阶导数公式 `(5.14)` 关于半径 $r$ 直接求一次初等原函数（当 $n \ge 3$ 时选取无穷远处参考零电势 $\lim_{r\to\infty}\psi(r) = 0$；当 $n=2$ 时选取单位圆 $r=1$ 处为零电势参考点），基本解全貌应声落地：

**定义 5.2（拉普拉斯算子的基本解 / 牛顿势核）** 在 $\mathbb{R}^n$（$n \ge 1$）中，定义于 $\mathbb{R}^n \setminus \{0\}$（$n=1$ 时全实轴连续）上的函数：

$$\Phi(x) := \begin{cases}
-\dfrac{1}{2}|x|, & n = 1, \\[8pt]
-\dfrac{1}{2\pi}\ln |x|, & n = 2, \\[10pt]
\dfrac{1}{(n-2)\omega_n |x|^{n-2}} = \dfrac{1}{n(n-2)|B(0,1)|\,|x|^{n-2}}, & n \ge 3
\end{cases} \tag{5.15}$$

称为负拉普拉斯算子 $-\Delta$ 的**基本解（Fundamental Solution）**。特别在三维物理空间 $n=3$ 中，$\omega_3 = 4\pi$，$\Phi(x) = \frac{1}{4\pi |x|}$ 即经典的库仑–牛顿反比势。对于紧支函数 $f$，卷积积分

$$u(x) = (\Phi * f)(x) := \int_{\mathbb{R}^n} \Phi(x-y) f(y)\,dy \tag{5.16}$$

称为源密度 $f$ 生成的**牛顿势（Newtonian Potential，$n=2$ 时亦称对数势 Logarithmic Potential）**。

> **【几何透视：跨维度势阱的物理直观】**
> 为什么二维基本解 $-\frac{1}{2\pi}\ln|x|$ 既在原点冲向 $+\infty$，又在无穷远处跌向 $-\infty$，根本无法做到在无穷远处归零？把二维平面想象成嵌入三维空间 $\mathbb{R}^3$ 中沿 $x_3$ 轴无限延伸的**均匀带电无限长直导线**的横截面！三维中导线每一点贡献 $\frac{1}{4\pi\sqrt{r^2 + x_3^2}}$，沿无穷长直线积分发散，因为当你后退到两倍距离 $2r$ 时，视野张角内看到的导线长度也翻了一倍，导致二维圆周长 $2\pi r$ 增长得太慢（仅按 $r^1$ 一次方增长），电场 $1/(2\pi r)$ 积分成了无界的对数井！而在一维世界 $n=1$（两端无限长绝热细杆中心放一点热源），“零维球面”只剩左右两个端点 $\{-r, +r\}$（$\omega_1 = 2$），面积根本不随距离扩大，热流向左右各分一半恒为 $\frac{1}{2}$ 不衰减，温度剖面因此是一座笔直的折线帐篷 $-\frac{1}{2}|x|$！唯有当空间维数 $n \ge 3$ 时，高维球面面积 $\omega_n r^{n-1}$ 至少按平方级扩张，迅速稀释电力线，才允许宇宙在无穷远处拥有一片宁静的零电势真空背景。

![图 5.5：点电荷高斯球面通量稀释机制与跨维度基本解势阱对比](./img/fig_5_5.png)

*图 5.5：高斯通量守恒驱动的基本解维数分岔与主值消奇机制。（a）穿过任意同心球面的总电通量恒为 $1$，空间维数决定的球面积增长率 $\omega_n r^{n-1}$ 直接锁定场强按 $r^{1-n}$ 衰减；（b）一至四维基本解径向势剖面对比，展现 $n=2$ 对数无界性与 $n\ge 3$ 渐近平坦性的本质差异（内嵌图：二阶导数核 $\partial_{x_i x_j}^2\Phi \sim |x|^{-n}$ 的四叶球面零均值对称性与掏空小球主值积分）。*

### 5.3.2 二阶导数的微妙奇异性：掏空小球、主值积分与 Calderón–Zygmund 预演

既然猜出了公式 `(5.16)` 的牛顿势卷积 $u = \Phi * f$，它真的严格满足 $-\Delta u(x) = f(x)$ 吗？初学者最容易犯下的致命错误，就是想当然地把拉普拉斯算子直接塞进积分号内部写下“$-\Delta u(x) = \int_{\mathbb{R}^n} (-\Delta_x \Phi)(x-y) f(y)\,dy$”——慢着！在 $y \neq x$ 的所有地方 $\Delta_x \Phi(x-y) \equiv 0$，而在单点 $y = x$ 处核函数奇异爆破，如果鲁莽地逐点求导，你岂不是算出了“$0$”？！

让我们用极坐标体积元 $dy = r^{n-1}\,dr\,dS$ 精确检验基本解 $\Phi(x)$（$n \ge 2$）及其一阶、二阶偏导数在原点 $x = 0$ 附近的局部可积性。对 $x \neq 0$ 直接求导（注意 $n=2$ 与 $n \ge 3$ 的一阶导数合并为完全统一的表达式！）：

$$\partial_{x_i}\Phi(x) = -\frac{x_i}{\omega_n |x|^n}, \qquad \partial_{x_i x_j}^2 \Phi(x) = \frac{n x_i x_j - |x|^2 \delta_{ij}}{\omega_n |x|^{n+2}} \qquad (x \neq 0). \tag{5.17}$$

审视这三级奇异阶数与 $n$ 维球体积元 $r^{n-1}\,dr$ 的生死博弈：
1. **势核本身** $|\Phi(x)| \sim r^{2-n}$（或 $|\ln r|$）：乘以 $r^{n-1}$ 后为 $r^1$（或 $r|\ln r|$），在原点极其温和地绝对可积，$\Phi \in L_{\mathrm{loc}}^1(\mathbb{R}^n)$；
2. **一阶导数（电场核）** $|\partial_{x_i}\Phi(x)| \le \frac{1}{\omega_n} r^{1-n}$：乘以球面积因子 $r^{n-1}$ 后恰好抵消为常数 $O(1)$，$\int_{B(0,1)} |\nabla\Phi(x)|\,dx < +\infty$，依然属于 $L_{\mathrm{loc}}^1(\mathbb{R}^n)$！因此**一阶偏导数可以合法地直接穿过积分号求在 $\Phi$ 上**：$\partial_{x_i} u = (\partial_{x_i}\Phi) * f$。
3. **二阶导数（电场梯度 / 潮汐张量核）** $|\partial_{x_i x_j}^2\Phi(x)| \sim r^{-n}$：乘以 $r^{n-1}$ 后变成 $\frac{1}{r}$，径向积分 $\int_\varepsilon^1 \frac{dr}{r} = \ln\frac{1}{\varepsilon} \to +\infty$ **对数发散，彻底跌出了局部绝对可积空间 $L_{\mathrm{loc}}^1(\mathbb{R}^n)$！**

二阶导数核虽然绝对值不可积，但大自然赋予了它一项救命的对称奇迹：观察公式 `(5.17)` 的分子 $n x_i x_j - |x|^2\delta_{ij}$，它在任意同心球面 $\partial B(0,r)$ 上的**球面正负振荡积分严格抵消为零**：

$$\int_{\partial B(0,1)} \bigl(n z_i z_j - \delta_{ij}\bigr)\,dS(z) = n\cdot \frac{\omega_n}{n}\delta_{ij} - \omega_n \delta_{ij} = 0!$$

因此，只要我们以对称圆球 $B(x,\varepsilon)$ 为手术刀掏空奇点再令 $\varepsilon \to 0^+$（即取 **Cauchy 主值积分 Principal Value**，记作 $\operatorname{p.v.}\int$），配合源函数 $f$ 的一点点连续性模（如 Hölder 连续性 $f \in C_c^{0,\gamma}(\mathbb{R}^n),\ \gamma \in (0,1]$），正负对称抵消就能驯服 $|x-y|^{-n}$ 的临界奇性，同时从掏空小球的紧缩球面上精确挤出一项局部接触源项！

**定理 5.5（全空间牛顿势求解定理与二阶导数主值分解）**
1. 设 $f \in C_c^2(\mathbb{R}^n)$，则牛顿势 $u = \Phi * f$ 属于 $C^2(\mathbb{R}^n)$，且在 $\mathbb{R}^n$ 上处处严格满足经典泊松方程 $-\Delta u(x) = f(x)$。
2. 更精细地，无需假设 $f$ 二阶可微，只要设 $f \in C_c^{0,\gamma}(\mathbb{R}^n)$（其中 Hölder 指数 $\gamma \in (0,1]$，即 $|f(y)-f(x)| \le L|y-x|^\gamma$），牛顿势 $u = \Phi * f$ 依然属于 $C^2(\mathbb{R}^n)$，满足 $-\Delta u = f$，且其任意二阶偏导数由如下**退极化接触项 + Cauchy 主值奇异积分公式**精确给出（设 $\operatorname{supp} f \Subset B(0,R)$）：
   $$\begin{aligned}
   \partial_{x_i x_j}^2 u(x) &= -\frac{\delta_{ij}}{n} f(x) + \operatorname{p.v.}\int_{\mathbb{R}^n} \partial_{x_i x_j}^2 \Phi(x-y)\,f(y)\,dy \\
   &= -\frac{\delta_{ij}}{n} f(x) + \int_{B(x, 2R)} \frac{n(x_i-y_i)(x_j-y_j) - |x-y|^2\delta_{ij}}{\omega_n |x-y|^{n+2}}\bigl(f(y) - f(x)\bigr)\,dy.
   \end{aligned} \tag{5.18}$$

**【证明几何策略】** 证明（1）最轻巧的办法是利用卷积交换律 $u(x) = \int_{\mathbb{R}^n} \Phi(y) f(x-y)\,dy$，先把导数挪到光滑函数 $f$ 身上保证 $u \in C^2$，再在挖掉小球 $\mathbb{R}^n \setminus B(0,\varepsilon)$ 的区域上分部积分把导数倒回 $\Phi(y)$，让原点处的高斯球面通量公式 `(5.13)` 自动吐出 $f(x)$！而要看清公式 `(5.18)` 中神奇的 $-\frac{\delta_{ij}}{n}f(x)$ 是怎么冒出来的，只需对一阶导数积分在挖孔区域 $B_R \setminus B(x,\varepsilon)$ 上做一次散度分部积分：内球面 $\partial B(x,\varepsilon)$ 的法向投影积分恰恰贡献了各向同性球腔退极化张量 $-\frac{\delta_{ij}}{n}f(x)$！

**证明** （1）设 $f \in C_c^2(\mathbb{R}^n)$，由换元 $z = x - y$ 知 $u(x) = \int_{\mathbb{R}^n} \Phi(z) f(x-z)\,dz$。因 $\Phi \in L_{\mathrm{loc}}^1(\mathbb{R}^n)$ 且 $f$ 紧支二阶连续可微，控制收敛定理允许直接对 $x$ 求两次导数得 $u \in C^2(\mathbb{R}^n)$ 且 $\Delta u(x) = \int_{\mathbb{R}^n} \Phi(z)\Delta_x f(x-z)\,dz = \int_{\mathbb{R}^n} \Phi(z)\Delta_z f(x-z)\,dz$。
固定 $x \in \mathbb{R}^n$，取大半径 $R_0 > 0$ 使 $\operatorname{supp}_z f(x-\cdot) \Subset B(0, R_0)$，对任意小半径 $\varepsilon \in (0, R_0)$ 考察挖孔球壳 $A_\varepsilon := B(0, R_0) \setminus \overline{B(0, \varepsilon)}$：

$$\Delta u(x) = \lim_{\varepsilon \to 0^+} \int_{A_\varepsilon} \Phi(z)\Delta_z f(x-z)\,dz.$$

在 $A_\varepsilon$ 上施用格林第二恒等式（分部积分两次），注意在 $A_\varepsilon$ 内部 $\Delta\Phi(z) \equiv 0$，外球面 $\partial B(0,R_0)$ 上 $f(x-z)$ 及其导数全为零，而内球面 $\partial B(0,\varepsilon)$ 相对于球壳 $A_\varepsilon$ 的单位外法向指向原点：**$\boldsymbol{\nu}_{A_\varepsilon}(z) = -\frac{z}{\varepsilon}$**！于是：

$$\int_{A_\varepsilon} \Phi(z)\Delta_z f(x-z)\,dz = \int_{\partial B(0,\varepsilon)} \left(\Phi(z)\frac{\partial f(x-z)}{\partial\boldsymbol{\nu}_{A_\varepsilon}} - f(x-z)\frac{\partial\Phi}{\partial\boldsymbol{\nu}_{A_\varepsilon}}(z)\right)dS(z).$$

当 $\varepsilon \to 0^+$ 时，第一项模长受 $|\Phi(\varepsilon)|\,\|\nabla f\|_{L^\infty}\,\omega_n\varepsilon^{n-1}$ 控制（$n=2$ 时为 $O(\varepsilon|\ln\varepsilon|)$，$n\ge 3$ 时为 $O(\varepsilon)$），一致趋于 $0$；第二项中沿向内法向 $\boldsymbol{\nu}_{A_\varepsilon} = -\frac{z}{\varepsilon}$ 的导数正是 $\nabla\Phi(z)\cdot\left(-\frac{z}{\varepsilon}\right) = -\psi'(\varepsilon) = +\frac{1}{\omega_n \varepsilon^{n-1}}$（由公式 `(5.14)`），代入即化为球面平均值：

$$\Delta u(x) = -\lim_{\varepsilon\to 0^+} \frac{1}{\omega_n \varepsilon^{n-1}}\int_{\partial B(0,\varepsilon)} f(x-z)\,dS(z) = -f(x) \iff -\Delta u(x) = f(x).$$

（2）先对光滑函数 $f \in C_c^2(\mathbb{R}^n)$（支集含于 $B(0,R)$，考察 $|x| < R$）推导公式 `(5.18)`：因 $\partial_{x_i}\Phi \in L_{\mathrm{loc}}^1$，有 $\partial_{x_i} u(x) = \int_{\mathbb{R}^n} \partial_{x_i}\Phi(x-y)f(y)\,dy = \int_{B(x,2R)} \partial_{z_i}\Phi(z) f(x-z)\,dz$，再对 $x_j$ 求导并用 $-\partial_{z_j} f(x-z) = \partial_{y_j}f(y)$ 换回 $y$：

$$\partial_{x_i x_j}^2 u(x) = \lim_{\varepsilon\to 0^+} \int_{B(x,2R)\setminus \overline{B(x,\varepsilon)}} \partial_{x_i}\Phi(x-y)\,\partial_{y_j} f(y)\,dy.$$

在球壳 $\Omega_\varepsilon = B(x,2R)\setminus \overline{B(x,\varepsilon)}$ 上对 $\partial_{y_j}$ 分部积分（外球面 $|y-x|=2R$ 处 $f(y)=0$，内球面 $\partial B(x,\varepsilon)$ 的区域外法向为 $\boldsymbol{\nu}_{\Omega_\varepsilon}(y) = \frac{x-y}{\varepsilon}$，且 $-\partial_{y_j}\partial_{x_i}\Phi(x-y) = \partial_{x_i x_j}^2\Phi(x-y)$）：

$$\begin{aligned}
\int_{\Omega_\varepsilon} \partial_{x_i}\Phi(x-y)\,\partial_{y_j} f(y)\,dy &= \int_{\Omega_\varepsilon} \partial_{x_i x_j}^2 \Phi(x-y) f(y)\,dy + \int_{\partial B(x,\varepsilon)} \left(-\frac{x_i - y_i}{\omega_n \varepsilon^n}\right) f(y) \left(\frac{x_j - y_j}{\varepsilon}\right)dS(y) \\
&= \int_{\varepsilon < |x-y| < 2R} \partial_{x_i x_j}^2\Phi(x-y)\bigl(f(y)-f(x)\bigr)\,dy - \frac{1}{\omega_n}\int_{\partial B(0,1)} z_i z_j f(x+\varepsilon z)\,dS(z),
\end{aligned}$$

其中第二行利用了核 $\partial_{x_i x_j}^2\Phi$ 在同心球壳 $\varepsilon < |x-y| < 2R$ 上积分为零的性质扣除了常数 $f(x)$。令 $\varepsilon \to 0^+$，右端球面积分收敛于 $-f(x)\frac{1}{\omega_n}\int_{\partial B(0,1)} z_i z_j\,dS(z) = -\frac{\delta_{ij}}{n}f(x)$；而第一项被积函数满足 Hölder 消奇性估计：

$$\left|\partial_{x_i x_j}^2\Phi(x-y)\bigl(f(y)-f(x)\bigr)\right| \le \frac{n+1}{\omega_n |x-y|^n} \cdot L|x-y|^\gamma = \frac{(n+1)L}{\omega_n}\,|x-y|^{-n+\gamma} \in L^1(B(x,2R)),$$

因为指数 $-n + \gamma > -n$ 严格突破了可积红线！对一般 $f \in C_c^{0,\gamma}(\mathbb{R}^n)$，用标准光滑磨光列 $f_m \in C_c^\infty$ 逼近并利用上述一致绝对可积控制取极限，即知 $u \in C^2(\mathbb{R}^n)$ 且公式 `(5.18)` 精确成立。对公式 `(5.18)` 两边求迹 $i=j$ 求和，注意主值核的迹为 $n|x-y|^2 - n|x-y|^2 = 0$，接触项求和恰为 $-\sum_{i=1}^n \frac{1}{n}f(x) = -f(x)$，完美重现 $-\Delta u(x) = f(x)$！$\blacksquare$

> **【现代分析前哨：为什么连续电荷密度 $f \in C^0$ 保不住二阶导数连续 $u \in C^2$？】**
> 请仔细回味公式 `(5.18)` 最后那一步精妙绝伦的消奇性估计：为了把不可积的 $|x-y|^{-n}$ 拉回可积边缘之内，我们动用了 Hölder 连续性 $|f(y)-f(x)| \lesssim |x-y|^\gamma$（$\gamma > 0$）！假如仅仅假定源密度 $f \in C_c^0(\mathbb{R}^n)$ 连续而不具备任何正幂次 Hölder 模（例如连续性模只按缓慢对数率 $1/|\ln|x-y||$ 衰减），被积函数 $|x-y|^{-n}/|\ln|x-y||$ 在原点积分依然发散（$\int_0^{1/2} \frac{dr}{r|\ln r|} = +\infty$）！事实上，在第 13 章 §13.2 中我们将构造显式反例证明：**存在紧支连续源 $f \in C_c^0(\mathbb{R}^2)$，其牛顿势 $u = \Phi * f$ 的二阶导数 Hessian $D^2 u$ 在原点无界爆破！** 这一令人震惊的现象揭示了古典整数阶空间 $C^k$ 的先天缺陷，直接催生了现代偏微分方程的两大支柱——**Schauder $C^{2,\gamma}$ 正则性理论**与 **Calderón–Zygmund $L^p$（$1 < p < \infty$）奇异积分算子理论**。

---

## 5.4 静电感应接地腔体：Green 函数、反射对称与圆盘 Möbius 双曲几何

全空间牛顿势 $\Phi * f$ 解决了无边无际真空中的电势计算。但在真实实验室和工程设备中，我们总是在一个**有界闭合腔体 $\Omega \subset \mathbb{R}^n$** 内部求解边值问题：

$$\begin{cases}
-\Delta u(x) = f(x), & x \in \Omega, \\
u(x) = g(x), & x \in \partial\Omega.
\end{cases}$$

能否将全空间的基本解 $\Phi(y-x)$ 裁剪改造为适应特定腔体形状 $\Omega$ 的“定制版基本解”？这便是英国自学成才的磨坊主数学家乔治·格林（George Green，1828）献给数学物理界的不朽杰作——**Green 函数**。

### 5.4.1 Green 恒等式与接地金属腔体中的感应负电荷

设 $\Omega \subset \mathbb{R}^n$ 是具有 $C^2$ 光滑边界的有界连通开集，边界单位外法向记为 $\boldsymbol{\nu}$。对任意 $u, v \in C^2(\bar{\Omega})$，对乘积向量场 $u\nabla v$ 施用高斯散度定理即得**格林第一恒等式** $\int_\Omega (\nabla u\cdot\nabla v + u\Delta v)\,dx = \int_{\partial\Omega} u\frac{\partial v}{\partial\boldsymbol{\nu}}\,dS$；交换 $u,v$ 相减消去对称梯度内积，即得**格林第二恒等式**：

$$\int_\Omega \bigl(u\Delta v - v\Delta u\bigr)\,dy = \int_{\partial\Omega} \left(u\frac{\partial v}{\partial\boldsymbol{\nu}} - v\frac{\partial u}{\partial\boldsymbol{\nu}}\right)dS(y).$$

固定腔体内部任一观测点 $x \in \Omega$，取充分小半径 $\varepsilon > 0$ 使 $\overline{B(x,\varepsilon)} \subset \Omega$。在挖去奇异小球的区域 $\Omega_\varepsilon := \Omega \setminus \overline{B(x,\varepsilon)}$ 上，令 $v(y) := \Phi(y-x)$（对 $y \in \Omega_\varepsilon$ 严格满足 $\Delta_y v = 0$），施用格林第二恒等式并令 $\varepsilon \to 0^+$。完全仿照定理 5.5（1）在内球面 $\partial B(x,\varepsilon)$ 上的极限计算（内球面朝向球心的法向通量积分精确挑出 $+u(x)$），立得任意 $C^2(\bar{\Omega})$ 函数的**格林第三恒等式（边界-内部积分表示公式）**：

$$u(x) = \int_\Omega \Phi(y-x)\bigl(-\Delta u(y)\bigr)\,dy + \int_{\partial\Omega} \left(\Phi(y-x)\frac{\partial u}{\partial\boldsymbol{\nu}_y}(y) - u(y)\frac{\partial_y\Phi(y-x)}{\partial\boldsymbol{\nu}_y}\right)dS(y). \tag{5.19}$$

仔细打量公式 `(5.19)`：为什么它还**不是** Dirichlet 边值问题的求解公式？因为它的右端同时出现了边界电势 $u|_{\partial\Omega} = g$ 和**事先未知的边界法向电场 $-\frac{\partial u}{\partial\boldsymbol{\nu}_y}\big|_{\partial\Omega}$**！（由第 4 章 §4.4 Hadamard 不适定原理与 `§5.2.2` 极值唯一性，我们无权在边界上人为指定 $\frac{\partial u}{\partial\boldsymbol{\nu}}$，它是由内部源 $f$ 与边界值 $g$ 唯一决定的从属量！）

如何不动声色地从公式 `(5.19)` 中彻底抹去未知的 $\frac{\partial u}{\partial\boldsymbol{\nu}_y}$ 项？观察到只要找到一个关于变量 $y \in \Omega$ **无源光滑调和**的修正函数 $\phi^x(y)$（满足 $\Delta_y \phi^x(y) = 0$，$y \in \Omega$），则对 $u(y)$ 与 $\phi^x(y)$ 在整个无奇点区域 $\Omega$ 上直接施用格林第二恒等式有：

$$0 = \int_\Omega \phi^x(y)\bigl(-\Delta u(y)\bigr)\,dy + \int_{\partial\Omega} \left(\phi^x(y)\frac{\partial u}{\partial\boldsymbol{\nu}_y}(y) - u(y)\frac{\partial\phi^x}{\partial\boldsymbol{\nu}_y}(y)\right)dS(y).$$

用公式 `(5.19)` 减去上式，只要我们精确命令修正函数 $\phi^x(y)$ 在腔壁边界 $y \in \partial\Omega$ 上等于点源电势 $\Phi(y-x)$，括号里讨厌的 $\bigl(\Phi(y-x) - \phi^x(y)\bigr)\frac{\partial u}{\partial\boldsymbol{\nu}_y}$ 就自动归零消失了！

**定义 5.3（Dirichlet Green 函数）** 给定光滑有界连通开集 $\Omega \subset \mathbb{R}^n$ 及内点 $x \in \Omega$，若 $\phi^x \in C^2(\Omega)\cap C^1(\bar{\Omega})$ 是如下光滑调和边值问题的唯一解：

$$\begin{cases}
\Delta_y \phi^x(y) = 0, & y \in \Omega, \\
\phi^x(y) = \Phi(y - x), & y \in \partial\Omega,
\end{cases}$$

则称二元函数

$$G(x, y) := \Phi(y - x) - \phi^x(y), \qquad (x, y \in \bar{\Omega},\ x \neq y)$$

为区域 $\Omega$ 上负拉普拉斯算子的 **Dirichlet Green 函数**。用分布语言简记，对固定的 $x \in \Omega$，$G(x,\cdot)$ 满足 $-\Delta_y G(x,y) = \delta_x(y)$（$y \in \Omega$）且 $G(x,y) = 0$（$y \in \partial\Omega$）。

> **【物理洞察：接地法拉第腔壁上的感应负电荷与静电互易律】**
> 切勿把修正项 $-\phi^x(y)$ 当作纯代数的减法凑数——在实验物理中，它拥有触手可及的真实肉身！
> 想象 $\Omega$ 是一个四周包裹着完美导电金属壳 $\partial\Omega$ 的空腔，我们将金属外壁用导线接入大地（强制边界电势恒为零：$G|_{\partial\Omega} = 0$）。现在，用绝缘细丝把一颗电量为 $+1$ 的正点电荷悬置在腔内 $x$ 点处：
> 1. 这颗点电荷自身发出裸库仑电势 $\Phi(y-x)$；
> 2. 为了维持金属壳等势为零，大地中的自由电子瞬间被正电荷吸引，纷纷涌上金属内壁 $\partial\Omega$，在腔壁各处 $y \in \partial\Omega$ 形成一层非均匀的**负感应面电荷密度 $\sigma_x(y)$**！由于腔体内部没有其他自由电荷，这层腔壁感应负电荷在腔内激发的附加电势必须在 $\Omega$ 内处处调和，且在腔壁上恰好抵消 $+\Phi(y-x)$——**它分毫不差就是 $-\phi^x(y)$**！
> 3. 根据静电学高斯边界跳变条件，导体表面感应面电荷密度等于法向电场 $\mathbf{E}\cdot(-\boldsymbol{\nu}_y) = \frac{\partial G(x,y)}{\partial\boldsymbol{\nu}_y} = \sigma_x(y)$。更有甚者，倘若问：“把单位电荷放在 $x$ 点在 $y$ 点测得的电势 $G(x,y)$，与把单位电荷改放在 $y$ 点而在 $x$ 点测得的电势 $G(y,x)$ 谁大谁小？”物理学中的**麦克斯韦–亥姆霍兹静电互易定理（Electrostatic Reciprocity）**立刻回答：两者在任何奇形怪状的腔体里都必然分毫不差地相等！

让我们把这份直觉凝练为严谨优美的数学定理：

**定理 5.6（Green 表示公式、严格正性与互易对称性）** 设 $\Omega \subset \mathbb{R}^n$ 为具有 $C^2$ 边界的有界连通开集，其 Green 函数 $G(x,y)$ 具有如下核心性质：
1. **（表示公式与边界感应电荷核）** 若 $u \in C^2(\bar{\Omega})$ 满足 $-\Delta u = f$（$x \in \Omega$）及 $u|_{\partial\Omega} = g$，则对一切 $x \in \Omega$ 有：
   $$u(x) = \int_\Omega G(x,y) f(y)\,dy - \int_{\partial\Omega} g(y)\frac{\partial G(x,y)}{\partial\boldsymbol{\nu}_y}\,dS(y). \tag{5.20}$$
2. **（严格内部正性与腔壁负感应电荷定理）** 对任意互异内点 $x, y \in \Omega$（$x \neq y$），恒有**严格正不等式 $G(x,y) > 0$**；对任意 $x \in \Omega$ 与腔壁点 $y \in \partial\Omega$，**Poisson 边值核** $K(x,y) := -\frac{\partial G(x,y)}{\partial\boldsymbol{\nu}_y} > 0$ 严格为正，且总感应电荷守恒：$\int_{\partial\Omega} K(x,y)\,dS(y) = 1$（即腔壁总感应电荷 $\int_{\partial\Omega} \sigma_x(y)\,dS(y) = -1$，完美屏蔽内部 $+1$ 电荷！）。
3. **（互易对称性）** 对一切互异内点 $x, y \in \Omega$（$x \neq y$），恒有对称恒等式：
   $$G(x, y) = G(y, x). \tag{5.21}$$

**证明** （1）由公式 `(5.19)` 减去 $\phi^x$ 的格林恒等式并代入 $G(x,y)|_{y\in\partial\Omega} = 0$，即得公式 `(5.20)`。特别取常数调和函数 $u \equiv 1$（此时 $f \equiv 0, g \equiv 1$）代入公式 `(5.20)`，立得 $-\int_{\partial\Omega} \frac{\partial G(x,y)}{\partial\boldsymbol{\nu}_y}\,dS(y) = 1$。
（2）固定 $x \in \Omega$。当 $y \to x$ 时，$\phi^x(y)$ 保持有界而基本解 $\Phi(y-x) \to +\infty$（对一切 $n \ge 2$ 皆成立！），因此必存在充分小半径 $r_0 > 0$，使得在小去心球 $B(x, r_0)\setminus\{x\}$ 内处处有 $G(x,y) > 0$。考察挖孔连通域 $\Omega_{r_0} := \Omega \setminus \overline{B(x, r_0)}$：函数 $y \mapsto G(x,y)$ 在 $\Omega_{r_0}$ 上光滑调和，在外边界 $\partial\Omega$ 上恒为 $0$，在内球面 $\partial B(x, r_0)$ 上严格大于 $0$。对 $-G(x,\cdot)$ 在 $\Omega_{r_0}$ 上施用强极值原理（定理 5.3），知在 $\Omega_{r_0}$ 内部处处严格有 $G(x,y) > 0$！由于 $r_0 > 0$ 任意小，故对一切 $y \in \Omega\setminus\{x\}$ 恒有 $G(x,y) > 0$。
再固定任一边界点 $y_0 \in \partial\Omega$：因在挖孔域 $\Omega_{r_0}$ 内 $-G(x,y) < 0 = -G(x, y_0)$，下调和函数 $-G(x,\cdot)$ 在 $C^2$ 光滑边界点 $y_0$ 达到严格最大值 $0$（$C^2$ 边界自动满足内球条件！），直接调用 **Hopf 边界点引理（定理 5.4）** 立得 $\frac{\partial(-G(x,\cdot))}{\partial\boldsymbol{\nu}_y}(y_0) > 0 \iff K(x, y_0) = -\frac{\partial G(x, y_0)}{\partial\boldsymbol{\nu}_y} > 0$！
（3）任取互异两点 $x \neq y \in \Omega$，取充分小 $\varepsilon \in \bigl(0, \frac{1}{3}|x-y|\bigr)$ 使两颗闭球 $\overline{B(x,\varepsilon)}$ 与 $\overline{B(y,\varepsilon)}$ 互不相交且均含于 $\Omega$。记 $v(z) := G(x,z)$，$w(z) := G(y,z)$。在双挖孔腔体 $\Omega_\varepsilon := \Omega \setminus \bigl(\overline{B(x,\varepsilon)} \cup \overline{B(y,\varepsilon)}\bigr)$ 上，$\Delta v = \Delta w = 0$，且在外边界 $\partial\Omega$ 上 $v = w = 0$！对 $v, w$ 在 $\Omega_\varepsilon$ 上施用格林第二恒等式，外边界积分完全消失，只剩两颗内球面通量之和为零（内球面指向球心的单位法向记为 $\boldsymbol{\nu}_{\text{in}}$）：

$$\int_{\partial B(x,\varepsilon)} \left(v\frac{\partial w}{\partial\boldsymbol{\nu}_{\text{in}}} - w\frac{\partial v}{\partial\boldsymbol{\nu}_{\text{in}}}\right)dS(z) + \int_{\partial B(y,\varepsilon)} \left(v\frac{\partial w}{\partial\boldsymbol{\nu}_{\text{in}}} - w\frac{\partial v}{\partial\boldsymbol{\nu}_{\text{in}}}\right)dS(z) = 0.$$

令 $\varepsilon \to 0^+$：在第一颗小球面 $\partial B(x,\varepsilon)$ 上，$w(z) = G(y,z)$ 在 $z=x$ 处光滑无奇点，而奇异函数 $v(z) = \Phi(z-x) - \phi^x(z)$ 的向心通量完全重复 `(5.19)` 的极限，精准挑出 $-w(x) = -G(y,x)$；完全对称地，第二颗小球面 $\partial B(y,\varepsilon)$ 精准挑出 $+v(y) = +G(x,y)$！故 $-G(y,x) + G(x,y) = 0 \iff G(x,y) = G(y,x)$。注意这一深刻对称性使得公式 `(5.20)` 中关于第二变量求导的 $G(x,y)$ 自动关于观测点 $x$ 也是光滑调和函数！证毕。$\blacksquare$

### 5.4.2 镜像电荷法与球面 Kelvin 反演：显式构造半空间与球体 Poisson 核

对于一般不规则区域 $\Omega$，求解调和修正项 $\phi^x$ 本身和原方程一样困难（Green 函数的核心理论价值在于定性正性与积分算子先验估计）；但一旦区域具备**反射对称性**，静电镜像法（Method of Images）就能像魔术一样凭空变出显式解析解！

**实例一：上半空间 $\mathbb{R}_+^n = \{x = (x', x_n) \in \mathbb{R}^{n-1}\times\mathbb{R} : x_n > 0\}$ 的平面镜反射。**
设水平超平面 $\{x_n = 0\}$ 是一块无限大接地导电平板，正电荷 $+1$ 位于上方 $x = (x', x_n)$（$x_n > 0$）。怎样在上方无新电荷的前提下让底板 $y_n = 0$ 电势处处归零？只需在地下镜面对称位置 $\tilde{x} := (x', -x_n) \notin \mathbb{R}_+^n$ 放一颗电量为 $-1$ 的虚拟**镜像负电荷**！因为底板上的任意点 $y = (y', 0)$ 到真电荷与假电荷的欧氏距离严格相等 $|y - x| = |y - \tilde{x}| = \sqrt{|y'-x'|^2 + x_n^2}$，而假电荷位于区域外部（故 $y \mapsto \Phi(y - \tilde{x})$ 在整个上半空间 $\mathbb{R}_+^n$ 内光滑调和！），两者相减立即给出上半空间 Green 函数 $G_{\mathbb{R}_+^n}(x,y) = \Phi(y-x) - \Phi(y-\tilde{x})$。
注意底板 $\partial\mathbb{R}_+^n = \{y_n = 0\}$ 指向区域外部（下方）的**单位外法向为 $\boldsymbol{\nu}_y = (0,\dots,0, -1) = -e_n$**，故 $-\frac{\partial}{\partial\boldsymbol{\nu}_y} = +\frac{\partial}{\partial y_n}$。代入一阶导数公式 `(5.17)` 在 $y_n = 0$ 处求值：

$$K_{\mathbb{R}_+^n}(x, y') = \left.\frac{\partial G_{\mathbb{R}_+^n}(x,y)}{\partial y_n}\right|_{y_n=0} = \left.\left(-\frac{y_n - x_n}{\omega_n |y-x|^n} + \frac{y_n + x_n}{\omega_n |y-\tilde{x}|^n}\right)\right|_{y_n=0} = \frac{2 x_n}{\omega_n \bigl(|x' - y'|^2 + x_n^2\bigr)^{n/2}}. \tag{5.22}$$

这便是大名鼎鼎的**上半空间 Poisson 核**（在调和分析中亦即半群算子 $e^{-x_n\sqrt{-\Delta_{x'}}}$ 的卷积核！）。对有界连续边值 $g \in C_b(\mathbb{R}^{n-1})$，卷积积分 $u(x', x_n) = \int_{\mathbb{R}^{n-1}} K_{\mathbb{R}_+^n}(x, y') g(y')\,dy'$ 给出了上半空间有界调和延拓的唯一显式解。

**实例二：圆球体 $B(0, R) \subset \mathbb{R}^n$ 与阿波罗尼奥斯球面 Kelvin 反演。**
如果把平直金属板弯成半径为 $R$ 的球壳 $\partial B(0,R)$，把单位正电荷 $+1$ 放在偏离球心的点 $x \in B(0,R)\setminus\{0\}$，还能在球外找一颗单独的镜像负电荷把整张弯曲球面上的电势同时抵消为零吗？

古希腊几何学家阿波罗尼奥斯（Apollonius of Perga）早在两千两百年前就发现了隐藏在圆球里的比例秘密：一条封闭球面不仅是“到定点距离相等”的轨迹，它同时也是**“到球内点 $x$ 与球外反演共轭点 $x^*$ 的距离之比恒为常数”的轨迹（阿波罗尼奥斯球面）**！具体而言，定义关于球面 $\partial B(0,R)$ 的**几何球面反演映射（Spherical Inversion）**：

$$x \longmapsto x^* := \frac{R^2}{|x|^2} x \qquad (x \in \mathbb{R}^n \setminus \{0\}).$$

它沿着同一条过原点的射线，把球内点 $0 < |x| < R$ 甩到球外 $|x^*| = \frac{R^2}{|x|} > R$（满足反演半径乘积 $|x|\cdot|x^*| = R^2$），并逐点固定球面 $\partial B(0,R)$。对于球面上**任意一点** $y \in \partial B(0,R)$（即 $|y|^2 = R^2$），利用余弦内积展开一步验证相似三角形边长比恒等式：

$$\begin{aligned}
\frac{|x|^2}{R^2}|y - x^*|^2 &= \frac{|x|^2}{R^2}\left(|y|^2 - 2 y\cdot \frac{R^2}{|x|^2}x + \frac{R^4}{|x|^4}|x|^2\right) \\
&= \frac{|x|^2}{R^2} R^2 - 2 y\cdot x + R^2 = |x|^2 - 2 x\cdot y + |y|^2 = |y - x|^2 \\
&\Longleftrightarrow \quad |y - x^*| = \frac{R}{|x|}\,|y - x| \qquad (\forall y \in \partial B(0,R))! \tag{5.23}
\end{aligned}$$

更深刻的是，开尔文勋爵（Lord Kelvin / William Thomson，1845）意识到球面反演虽然在高维 $n \ge 3$ 中由于非均匀缩放因子无法直接保持复合函数调和，但只要乘上精确匹配基本解衰减幂次的共形权重 $\left(\frac{R}{|x|}\right)^{n-2}$，定义 **Kelvin 变换（Kelvin Transform）**：

$$\mathcal{K}[u](x) := \left(\frac{R}{|x|}\right)^{n-2} u\left(\frac{R^2}{|x|^2}x\right), \tag{5.24}$$

就能在高维欧氏空间中完美复活调和不变性！

**引理 5.7（Kelvin 变换的调和共形协变律）** 设 $u$ 在开集 $\Omega \subset \mathbb{R}^n \setminus \{0\}$ 上二阶连续可微，$\Omega^* = \{x^* : x \in \Omega\}$ 为其球面反演像集，则对一切 $x \in \Omega^*$ 有：

$$\Delta\bigl(\mathcal{K}[u]\bigr)(x) = \left(\frac{R}{|x|}\right)^{n+2} (\Delta u)\left(\frac{R^2}{|x|^2}x\right). \tag{5.25}$$

特别地，$u$ 在 $\Omega$ 上调和当且仅当其 Kelvin 变换 $\mathcal{K}[u]$ 在反演区域 $\Omega^*$ 上调和！（此工具亦可将无界外区域无穷远点 $\infty$ 紧化拉回原点 $0$，详见习题 5.5）。

**证明** 采用极坐标球面分解 $x = r\omega$（$r = |x| > 0,\ \omega \in S^{n-1}$），反演点 $x^* = \rho\omega$（其中 $\rho = \frac{R^2}{r}$）与 $x$ 处在同一单位射线方向 $\omega$ 上！因此拉普拉斯算子极坐标分解 $\Delta = \partial_r^2 + \frac{n-1}{r}\partial_r + \frac{1}{r^2}\Delta_{S^{n-1}}$ 中的球面角度算子 $\Delta_{S^{n-1}}$ 丝毫不受反演影响，立即满足：

$$\frac{1}{r^2}\Delta_{S^{n-1}}\bigl(\mathcal{K}[u]\bigr) = \frac{R^{n-2}}{r^n}\Delta_{S^{n-1}} u(\rho\omega) = \left(\frac{R}{r}\right)^{n+2}\frac{1}{(R^2/r)^2}\Delta_{S^{n-1}} u = \left(\frac{R}{r}\right)^{n+2}\frac{1}{\rho^2}\Delta_{S^{n-1}} u.$$

对于一维径向导数部分，记 $v(r,\omega) = R^{n-2} r^{2-n} u(\rho,\omega)$，利用链式法则 $\partial_r = -\frac{R^2}{r^2}\partial_\rho = -\frac{\rho}{r}\partial_\rho$ 直接求散度型径向导数 $r^{1-n}\partial_r(r^{n-1}\partial_r v)$：

$$r^{n-1}\partial_r v = r^{n-1}\Bigl(-(n-2)R^{n-2}r^{1-n} u - R^{n-2}r^{2-n}\frac{\rho}{r}\partial_\rho u\Bigr) = -R^{n-2}\bigl((n-2)u + \rho\partial_\rho u\bigr).$$

注意到内层括号再次求导时 $(n-2)\partial_\rho u + \partial_\rho u = (n-1)\partial_\rho u$ 恰好凑齐高维径向阻尼系数：

$$\partial_r\bigl(r^{n-1}\partial_r v\bigr) = R^{n-2}\frac{\rho^2}{R^2}\bigl((n-1)\partial_\rho u + \rho\partial_\rho^2 u\bigr) = R^{n-4}\rho^3\left(\partial_\rho^2 u + \frac{n-1}{\rho}\partial_\rho u\right).$$

两边同除以 $r^{n-1}$ 并将 $\rho^3 = R^6 r^{-3}$ 代入，径向项同样弹出完全一致的前置幂因子 $\left(\frac{R}{r}\right)^{n+2}$，与角度项相加即证得公式 `(5.25)`！$\blacksquare$

![图 5.6：接地导体腔感应电荷互易对称性与阿波罗尼奥斯球面 Kelvin 反演](./img/fig_5_6.png)

*图 5.6：Green 函数的静电感应物理图像与球体 Kelvin 反演构造。（a）接地金属腔内 $x$ 点正电荷诱导腔壁非均匀负电荷层 $\sigma_x(y) < 0$，静电能量互易性保证 $G(x,y)=G(y,x)$；（b）球内点 $x$ 与球外 Kelvin 反演共轭点 $x^* = \frac{R^2}{|x|^2}x$ 构成相似三角形 $\triangle Oxy \sim \triangle Oyx^*$，使缩放镜像电荷精准将整张阿波罗尼奥斯球面 $|y|=R$ 锁定为零电势面。*

有了阿波罗尼奥斯比例律 `(5.23)`，球体 $B(0,R)$ 的 Green 函数唾手可得：只需在球外反演点 $x^* = \frac{R^2}{|x|^2}x \notin \overline{B(0,R)}$ 放置一颗电量按比例缩减为 $-\left(\frac{R}{|x|}\right)^{n-2}$ 的镜像负电荷（对 $n=2$ 则附加常数 $-\frac{1}{2\pi}\ln\frac{|x|}{R}$），两者统一合并为对一切维数 $n \ge 2$ 通用的**球体 Green 函数**（当 $x=0$ 时取连续极限 $\Phi(y) - \Phi(R)$）：

$$G_{B_R}(x, y) = \Phi(y - x) - \Phi\left(\frac{|x|}{R}(y - x^*)\right), \qquad x \in B(0,R)\setminus\{0\},\ y \in \overline{B(0,R)}\setminus\{x\}. \tag{5.26}$$

让我们在球面 $|y| = R$ 上沿单位外法向 $\boldsymbol{\nu}_y = \frac{y}{R}$ 求一次法向导数，见证代数消元的极致和谐：利用公式 `(5.17)` 与球面恒等式 $\frac{|x|}{R}|y - x^*| = |y - x|$，对 $y_i$ 求偏导并在 $|y|=R$ 处求值：

$$\begin{aligned}
\left.\partial_{y_i} G_{B_R}(x,y)\right|_{|y|=R} &= -\frac{y_i - x_i}{\omega_n |y-x|^n} + \frac{|x|}{R}\cdot\frac{\frac{|x|}{R}(y_i - x_i^*)}{\omega_n \left(\frac{|x|}{R}|y-x^*|\right)^n} \\
&= \frac{-(y_i - x_i) + \frac{|x|^2}{R^2}\left(y_i - \frac{R^2}{|x|^2}x_i\right)}{\omega_n |y-x|^n} = -\frac{R^2 - |x|^2}{\omega_n R^2}\,\frac{y_i}{|x - y|^n}!
\end{aligned}$$

看！分子中原本杂乱的 $x_i$ 项居然正负一分不差地完全抵消，只留下纯径向向量 $y_i$！将其与球面单位外法向 $\boldsymbol{\nu}_y = \frac{y}{R}$ 作内积（注意 $y \cdot \frac{y}{R} = \frac{R^2}{R} = R$），立即诞生经典的**球体 Poisson 积分公式**：

**定理 5.8（球体 Poisson 积分公式与 Dirichlet 存在唯一性）** 设边界函数 $g \in C^0\bigl(\partial B(0,R)\bigr)$ 连续，定义球内积分函数：

$$u(x) := \frac{R^2 - |x|^2}{\omega_n R}\int_{\partial B(0,R)} \frac{g(y)}{|x - y|^n}\,dS(y), \qquad x \in B(0,R), \tag{5.27}$$

则 $u \in C^\infty\bigl(B(0,R)\bigr)$ 在开球 $B(0,R)$ 内严格调和（$\Delta u = 0$），且当内点 $x$ 以任意角度趋向任意球面边界点 $x_0 \in \partial B(0,R)$ 时，一致满足 $\lim_{x \to x_0} u(x) = g(x_0)$。因此，补充边界定义 $u|_{\partial B(0,R)} = g$ 后，$u \in C^\infty(B(0,R))\cap C^0(\overline{B(0,R)})$ 是球体上 Dirichlet 问题的唯一解。

**证明** **第一步（内部光滑调和性）**：对任意内点 $x \in B(0,R)$ 与球面点 $y \in \partial B(0,R)$，严格有分母下界 $|x-y| \ge R - |x| > 0$，被积核 $K_{B_R}(x,y) = \frac{R^2-|x|^2}{\omega_n R |x-y|^n}$ 关于 $x \in B(0,R)$ 无穷阶光滑，允许任意次偏导穿过积分号。由对称性 $G_{B_R}(x,y) = G_{B_R}(y,x)$，对固定的 $y \in \partial B(0,R)$，$x \mapsto G_{B_R}(x,y)$ 在 $B(0,R)$ 内光滑调和，对其参数 $y$ 求方向导数 $-\frac{\partial}{\partial\boldsymbol{\nu}_y}$ 与内部算子 $\Delta_x$ 交换，故 $\Delta_x K_{B_R}(x,y) = 0 \implies \Delta u(x) = 0$。
**第二步（边界连续逼近恒等核性质）**：回顾定理 5.6（2），Poisson 核具有两条黄金性质：（i）严格正性 $K_{B_R}(x,y) > 0$（因 $|x| < R$）；（ii）单位总质量归一化 $\int_{\partial B(0,R)} K_{B_R}(x,y)\,dS(y) = 1$（由常值调和函数 $1$ 的精确再现给出）。此外还有（iii）**远场尖峰集中性**：固定 $x_0 \in \partial B(0,R)$ 及任意小邻域半径 $\delta > 0$，对远离 $x_0$ 的球面区域 $|y - x_0| \ge \delta$，只要内点满足 $|x - x_0| < \frac{\delta}{2}$，三角不等式给出 $|x - y| \ge |y - x_0| - |x - x_0| > \frac{\delta}{2}$，于是分子因子 $R^2 - |x|^2 = (R+|x|)(R-|x|) \le 2R|x - x_0| \to 0$ 压制远场核一致趋零！
任给 $\varepsilon > 0$，由 $g$ 在紧球面上的连续性，存在 $\delta > 0$ 使当 $|y - x_0| < \delta$ 时 $|g(y) - g(x_0)| < \frac{\varepsilon}{2}$。利用归一化性质将常数 $g(x_0)$ 写进积分，拆分为近场球冠与远场余集估计：

$$\begin{aligned}
|u(x) - g(x_0)| &= \left|\int_{\partial B(0,R)} K_{B_R}(x,y)\bigl(g(y) - g(x_0)\bigr)\,dS(y)\right| \\
&\le \int_{|y-x_0|<\delta} K_{B_R}(x,y)\frac{\varepsilon}{2}\,dS(y) + 2\|g\|_{L^\infty}\int_{|y-x_0|\ge\delta} \frac{R^2 - |x|^2}{\omega_n R (\delta/2)^n}\,dS(y) \\
&\le \frac{\varepsilon}{2}\cdot 1 + \frac{4\|g\|_{L^\infty} R^{n-1}}{(\delta/2)^n}|x - x_0|.
\end{aligned}$$

只需令 $|x - x_0| < \min\left\{\frac{\delta}{2},\ \frac{\varepsilon (\delta/2)^n}{8\|g\|_{L^\infty} R^{n-1} + 1}\right\}$，即有 $|u(x) - g(x_0)| < \varepsilon$！唯一性已由定理 5.3（3）极值原理保证。证毕。$\blacksquare$

### 5.4.3 几何彩蛋：Poincaré 双曲圆盘 Möbius 等距群与 Busemann 极限圆核

在二维复平面单位圆盘 $\mathbb{D} = \{z = r e^{i\theta} \in \mathbb{C} : |z| < 1\}$（$n=2, R=1, \omega_2 = 2\pi$）上，将余弦定理 $|e^{i\varphi} - r e^{i\theta}|^2 = 1 - 2r\cos(\theta - \varphi) + r^2$ 代入公式 `(5.27)`，我们重逢了复分析与傅里叶级数中最经典的**单位圆盘 Poisson 核**：

$$P(z, e^{i\varphi}) := \frac{1 - |z|^2}{|e^{i\varphi} - z|^2} = \frac{1 - r^2}{1 - 2r\cos(\theta - \varphi) + r^2} = \operatorname{Re}\left(\frac{e^{i\varphi} + z}{e^{i\varphi} - z}\right), \qquad u(z) = \frac{1}{2\pi}\int_0^{2\pi} P(z, e^{i\varphi}) g(e^{i\varphi})\,d\varphi. \tag{5.28}$$

现在，让我们跳出静电镜像的代数框架，揭开一个令无数几何学家心醉神迷的秘密：**如果你从未学过基本解，也从未求过任何法向导数，你能否仅凭非欧双曲几何的对称性，徒手在两行内变出 Poisson 核公式 `(5.28)`？**

答案是响亮的**能**！赋予开单位圆盘 $\mathbb{D}$ 著名的 **Poincaré 双曲黎曼度量**（常负高斯曲率 $K \equiv -1$，参见第 24 章 §24.1）：

$$ds_{\mathbb{H}}^2 = \frac{4 |dz|^2}{(1 - |z|^2)^2}.$$

在这个奇异的非欧世界里，光速/标尺随着靠近圆周边界 $|z| \to 1^-$ 而收缩，使得圆周 $\partial\mathbb{D}$ 成了永远走不到的**双曲无穷远理想边界（Ideal Boundary at Infinity）**。根据命题 5.1，圆盘上全体保向双曲等距变换（同时也是圆盘到自身的双全纯共形自同构群 $\operatorname{Aut}(\mathbb{D}) \cong \mathrm{PSU}(1,1)$）由**分式线性 Möbius 变换**给出。特别地，固定任一内点 $z \in \mathbb{D}$，如下 Möbius 等距映射精准地将圆心 $0$ 搬运到内点 $z$（同时将圆周 $\partial\mathbb{D}$ 双射映回圆周 $\partial\mathbb{D}$）：

$$T_z(w) := \frac{w + z}{1 + \bar{z} w}, \qquad \text{其逆映射为}\quad T_z^{-1}(\zeta) = \frac{\zeta - z}{1 - \bar{z}\zeta} \qquad (w, \zeta \in \overline{\mathbb{D}}). \tag{5.29}$$

现在见证双曲对称性的三步魔术：
1. 在双曲圆心 $0$ 点，旋转对称性（定理 5.2）告诉我们：任何调和函数在圆心的值就是圆周边界均匀弧长测度的算术平均：$v(0) = \frac{1}{2\pi}\int_{\partial\mathbb{D}} v(\xi)\,|d\xi|$；
2. 对圆盘上任意调和函数 $u$，由于 $T_z$ 是全纯映射，复合拉回函数 $v(w) := u\bigl(T_z(w)\bigr)$ 在 $\mathbb{D}$ 上**依然严格调和**（命题 5.1）！在 $w = 0$ 处求值，注意到 $v(0) = u\bigl(T_z(0)\bigr) = u(z)$：
   $$u(z) = v(0) = \frac{1}{2\pi}\int_{\partial\mathbb{D}} g\bigl(T_z(\xi)\bigr)\,|d\xi|;$$
3. 在圆周积分中作边界变量代换 $\zeta = T_z(\xi) \in \partial\mathbb{D} \iff \xi = T_z^{-1}(\zeta)$，弧长微元变换雅可比因子直接求一次复导数（注意在单位圆周 $|\zeta|=1$ 上恒有 $|1 - \bar{z}\zeta| = |\bar{\zeta}\zeta - \bar{z}\zeta| = |\zeta|\cdot|\bar{\zeta}-\bar{z}| = |\zeta - z|$！）：
   $$|d\xi| = \left|\bigl(T_z^{-1}\bigr)'(\zeta)\right|\,|d\zeta| = \left|\frac{(1-\bar{z}\zeta) - (\zeta - z)(-\bar{z})}{(1 - \bar{z}\zeta)^2}\right|\,|d\zeta| = \frac{1 - |z|^2}{|\zeta - z|^2}\,|d\zeta| = P(z, \zeta)\,|d\zeta|!$$

代回积分号，**不求一次偏导、不解一个方程，圆盘 Poisson 积分公式 `(5.28)` 原封不动跃然纸上！**

> **【几何透视：Poisson 核就是双曲平面波（Busemann 极限圆）！】**
> 这绝不仅仅是一个聪明的算术捷径，它一举揭穿了 Poisson 核的真实几何身份：
> 1. **推前谐波测度**：当你站在圆盘内部偏心点 $z$ 环顾四周时，沿着双曲测地线向四面八方均匀射出光线（或释放做双曲布朗运动的随机粒子，第 6 章），这些光线抵达无穷远边界 $\partial\mathbb{D}$ 时的落点密度，恰好就是圆心均匀测度 $\frac{|d\xi|}{2\pi}$ 经 Möbius 等距变换 $T_z$ **推前（Pushforward）**后的边界密度 $\frac{1}{2\pi}P(z,\zeta)\,|d\zeta|$——越靠近 $z$ 一侧的圆弧，双曲视角张得越宽，感应电荷（或击中概率）$P(z,\zeta)$ 就越密集！
> 2. **双曲平面波与极限圆（Horocycles）**：在平直欧氏空间 $\mathbb{R}^n$ 中，沿单位方向 $\zeta \in S^{n-1}$ 传播的指数调和波是 $e^{x\cdot\zeta}$，其等值面是正交于平行光线的欧氏超平面 $\{x\cdot\zeta = c\}$。而在弯曲的双曲圆盘 $(\mathbb{D}, ds_{\mathbb{H}}^2)$ 中，固定无穷远理想边界点 $\zeta = e^{i\varphi} \in \partial\mathbb{D}$，考察 Poisson 核的等值线簇 $\mathcal{H}_k(\zeta) := \{z \in \mathbb{D} : P(z,\zeta) = k\}$（$k > 0$）：化简 $\frac{1-|z|^2}{|\zeta - z|^2} = k \iff \left|z - \frac{k}{k+1}\zeta\right|^2 = \left(\frac{1}{k+1}\right)^2$，它们竟然是一族**在理想边界点 $\zeta$ 处与单位圆内切的欧氏圆**！在双曲几何中，这族内切圆正是大名鼎鼎的**极限圆（Horocycles）**——它们处处正交于所有射向同一点 $\zeta$ 的双曲测地圆弧！记 $b_\zeta(z) := \ln\frac{|\zeta-z|^2}{1-|z|^2}$ 为从原点到过 $z$ 点的极限圆的带符号双曲距离（**Busemann 函数**），则 **Poisson 核精确等于双曲空间中的指数平面波：$P(z,\zeta) = e^{-b_\zeta(z)}$**！欧氏傅里叶分析与非欧双曲调和分析在此实现了跨越百年的灵魂共振。

### 5.4.4 计算实验室：圆盘方波边值平滑与 Möbius 变换驱动的感应电荷分布

为了直观展现椭圆算子“边界锯齿断裂、内部瞬时解析马鞍平滑”的视觉反差，以及 Möbius 等距变换如何动态重排边界感应电荷密度与极限圆波前（对应计算脚本主题 `sec05_04_poisson_mobius_disk.py`），我们给出单位圆盘极坐标网格上的高精度数值积分与双曲几何变换实现逻辑。

考虑单位圆周 $\partial\mathbb{D}$ 上具有四处剧烈跳跃间断的交替方波电势 $g(\varphi) = \operatorname{sgn}(\cos 2\varphi)$（在四个象限扇弧上交替取 $+1$ 与 $-1$）。当内点 $z = r e^{i\theta}$ 非常逼近圆周（如 $r = 0.995$）时，Poisson 核 $P(r, \theta-\varphi)$ 变成宽度为 $O(1-r)$、峰值高达 $\frac{1+r}{1-r} \approx 400$ 的尖锐近似 $\delta$ 脉冲，直接做粗糙矩形数值求积会产生伪吉布斯（Gibbs）采样失真。为此，我们利用周期梯形法则对光滑周期函数具有**谱精度指数收敛**的优势，在精细圆周采样（或直接借助解析反正切和 / 共轭 Möbius 变换采样）上重构内部三维马鞍调和曲面，并同步追踪点电荷 $z_0$ 沿径向移动时的边界感应电荷分布：

```python
import numpy as np

def poisson_disk_and_mobius_lab(nr=80, ntheta=256, nquad=2048):
    """
    计算单位圆盘上方波间断边值 g(phi) = sgn(cos(2*phi)) 的 Poisson 调和延拓曲面，
    以及 Möbius 等距变换 T_z(w) = (w + z)/(1 + conj(z)*w) 推前的边界感应电荷核与极限圆。
    """
    # 1. 构造圆周高精度求积节点与四象限交替方波电势 (+1 / -1)
    phi = np.linspace(0.0, 2.0 * np.pi, nquad, endpoint=False)
    dphi = 2.0 * np.pi / nquad
    g_boundary = np.where(np.cos(2.0 * phi) >= 0.0, 1.0, -1.0)

    # 2. 构造圆盘内部极坐标网格 (r <= 0.992 避开边界 0/0 未定式，r=1 处由极限拼接)
    r = np.linspace(0.0, 0.992, nr)
    theta = np.linspace(0.0, 2.0 * np.pi, ntheta)
    R, Theta = np.meshgrid(r, theta, indexing="ij")

    # 3. 向量化计算 Poisson 核张量并利用归一化消去近边界数值求积漂移
    diff_angle = Theta[:, :, None] - phi[None, None, :]          # (nr, ntheta, nquad)
    r_col = R[:, :, None]
    P_kernel = (1.0 - r_col**2) / (1.0 - 2.0 * r_col * np.cos(diff_angle) + r_col**2)
    # 归一化离散核权重保证常数函数精确守恒 = 1
    weights = P_kernel * dphi / (2.0 * np.pi)
    weights /= np.sum(weights, axis=-1, keepdims=True)
    U_saddle = np.sum(weights * g_boundary[None, None, :], axis=-1)

    # 4. Möbius 等距映射推前均匀圆周射线与 Busemann 极限圆 (Horocycles)
    z0 = 0.65 * np.exp(1j * np.pi / 6.0)                         # 偏心内部点电荷位置
    rays_origin = np.exp(1j * np.linspace(0.0, 2.0 * np.pi, 24, endpoint=False))
    pushed_boundary_pts = (rays_origin + z0) / (1.0 + np.conj(z0) * rays_origin)
    induced_charge_density = -((1.0 - np.abs(z0)**2) / np.abs(np.exp(1j * phi) - z0)**2) / (2.0 * np.pi)

    return R * np.cos(Theta), R * np.sin(Theta), U_saddle, z0, pushed_boundary_pts, induced_charge_density
```

观察输出的调和曲面 `U_saddle`：尽管边界圆周上的电势像悬崖一样在 $+1$ 与 $-1$ 之间四次垂直跳变，只要向圆盘内部迈入哪怕 $10^{-3}$ 的距离，曲面立刻褪去一切棱角，舒展成一张光滑柔顺的经典四瓣马鞍面（在圆心处由对称性精确归零 $U(0,0) = 0$，高斯曲率处处为负）！而在 `pushed_boundary_pts` 中，原本在圆心处等角度均匀分布的 $24$ 条射线，经 Möbius 变换 $T_{z_0}$ 推到圆周上后，如磁铁吸附般密集簇拥在靠近 $z_0$ 的圆弧一侧，与连续感应面电荷密度曲线 `induced_charge_density` 的波峰严丝合缝对应。

![图 5.7：单位圆盘方波边值 Poisson 平滑马鞍面与 Poincaré 双曲 Möbius 极限圆](./img/fig_5_7.png)

*图 5.7：单位圆盘 Poisson 核的瞬时平滑效应与 Poincaré 双曲几何诠释。（a）圆周四象限方波间断电势经 Poisson 积分后在内部瞬时磨光为实解析四瓣马鞍曲面；（b）Möbius 双曲等距变换 $T_{z_0}$ 将圆心均匀射线推前为向 $z_0$ 近侧汇聚的双曲测地线簇（外环橙色包络为对应的边界感应电荷密度 $P(z_0, e^{i\varphi})$），而固定理想边界点 $\zeta_0$ 时的核等值线恰构成内切于 $\zeta_0$ 的双曲极限圆（Horocycles）波前族。*

---

## 5.5 调和函数的惊人刚性：导数估计、Harnack 不等式、实解析性与 Liouville 定理

在前面四节中，我们已经领略了调和函数“内部无山峰、球心等于平均、边值核瞬时平滑”的温和一面。本节将把这些性质推向极致，揭示椭圆偏微分方程最震撼人心的特质——**刚性（Rigidity）**。在一阶输运方程（第 2 章）或双曲波动方程（第 7 章）中，你可以随意捏造一个紧支光滑鼓包，让它在局部隆起而在远处恒等于零；但在拉普拉斯方程统治的平衡态宇宙里，一处微小的局部信息竟然锁死了整个空间的全局命运！

### 5.5.1 正调和函数的尺度锁链：Harnack 不等式

让我们先提出一个极具物理画面感的问题：假设一座密闭无热源的恒温实验室 $\Omega$ 内充满了绝对温度 $u(x) > 0$（单位：开尔文 $\mathrm{K}$）的稳态空气（或满足 $\Delta u = 0$ 的正溶质浓度 $u \ge 0$）。在远离冰冷或滚烫外墙 $\partial\Omega$ 的房间中央紧致区域 $K \Subset \Omega$ 里，有没有可能左边桌角处的绝对温度高达 $1000\,\mathrm{K}$，而紧挨着右边一米处的绝对温度却跌到接近绝对零度的 $10^{-6}\,\mathrm{K}$？

物理直觉断然否定：倘若没有热源与热汇的阻隔，高温区向四周均匀辐射热流，绝不允许近邻区域维持悬殊的数量级反差！1887 年德国数学家 Axel Harnack 从球体 Poisson 公式中提炼出了这一精确的比例锁链。

**定理 5.9（球体精确 Harnack 不等式与一般紧集 Harnack 不等式）**
1. **（单球精确双侧界）** 设 $u \in C^2\bigl(B(x_0, R)\bigr) \cap C^0\bigl(\overline{B(x_0, R)}\bigr)$ 在球 $B(x_0, R)$ 内调和且**处处非负**（$u \ge 0$）。则对严格小同心球内的任意点 $x \in B(x_0, r)$（$0 \le r < R$），恒有精确比例估计：
   $$\frac{R^{n-2}(R - r)}{(R + r)^{n-1}}\, u(x_0) \le u(x) \le \frac{R^{n-2}(R + r)}{(R - r)^{n-1}}\, u(x_0). \tag{5.30}$$
2. **（一般连通域紧子集 Harnack 不等式）** 设 $\Omega \subset \mathbb{R}^n$ 为连通开集，$K \Subset \Omega$ 为任意紧致连通子集（或任意紧子集）。则存在一个**仅依赖维数 $n$、区域 $\Omega$ 与紧集 $K$ 的几何位置，而完全不依赖函数 $u$ 本身**的正常数 $C = C(n, \Omega, K) \ge 1$，使得对 $\Omega$ 上**一切非负调和函数 $u \ge 0$**，恒有：
   $$\sup_{x \in K} u(x) \le C\, \inf_{x \in K} u(x). \tag{5.31}$$

**【证明几何策略】** 为什么必须加上**非负假设 $u \ge 0$**？只要看最简单的变号调和函数 $u(x_1, x_2) = x_1$：它在原点取 $0$，在旁边取正数，最大值与最小值之比根本无法用正数控制！一旦有了 $u(y) \ge 0$，球体 Poisson 公式 `(5.27)` 中的正核被积项就可以直接放大缩小分母距离 $|x - y|$，把任意偏心点 $x$ 的权重比精准换算成圆心均匀平均值 $u(x_0)$！随后在一般区域 $\Omega$ 内，用一串像锁链一样首尾重叠的小圆球把紧集 $K$ 中的最高点与最低点串联起来，每跨过一颗圆球放大常数倍，有限步传递即锁定全局上下界之比！

**证明** （1）不妨对稍小半径 $\rho \in (r, R)$ 的闭球 $\overline{B(x_0, \rho)}$ 应用定理 5.8 的球体 Poisson 公式 `(5.27)`，最后令 $\rho \to R^-$（从而无需事先假设 $u$ 在外边界 $\partial B(x_0,R)$ 连续，结论对开球 $B(x_0, R)$ 上的一切非负调和函数自动成立！）。不妨平移坐标设 $x_0 = 0$，记 $|x| = s \le r < \rho$。对于球面点 $y \in \partial B(0, \rho)$，三角不等式给出精确欧氏距离夹逼：

$$\rho - s \le |y - x| \le \rho + s.$$

因为边界上**处处有 $u(y) \ge 0$** 且 $\rho^2 - s^2 = (\rho - s)(\rho + s) > 0$，我们可以在积分号内部保号放缩非负项 $\frac{u(y)}{|x-y|^n}$：

$$\frac{\rho - s}{\rho + s}\cdot\frac{1}{\rho^{n-2}}\left(\frac{1}{\omega_n \rho^{n-1}}\int_{\partial B(0,\rho)} u(y)\,dS(y)\right) \le \frac{\rho^2 - s^2}{\omega_n \rho}\int_{\partial B(0,\rho)} \frac{u(y)}{|x-y|^n}\,dS(y) \le \frac{\rho + s}{\rho - s}\cdot\frac{1}{\rho^{n-2}}\left(\frac{1}{\omega_n \rho^{n-1}}\int_{\partial B(0,\rho)} u(y)\,dS(y)\right).$$

注意到圆括号内的球面平均根据定理 5.2 分毫不差等于圆心点值 $u(0)$，中间项等于 $u(x)$，再注意函数 $s \mapsto \frac{\rho+s}{\rho-s}$ 单调递增（用 $s \le r$ 放大上界、压低下界）并令 $\rho \to R^-$，公式 `(5.30)` 当场得证！
（2）在公式 `(5.30)` 中特别取 $r = R/2$：对任意同处于半半径球 $B(x_0, R/2)$ 内的两点 $x, y$，有 $u(x) \le \frac{R^{n-2}(3R/2)}{(R/2)^{n-1}} u(x_0) = 3\cdot 2^{n-2} u(x_0)$ 且 $u(y) \ge \frac{R^{n-2}(R/2)}{(3R/2)^{n-1}} u(x_0) = 3^{1-n} 2^{n-2} u(x_0)$，相除消去 $u(x_0)$ 得单球比值界：

$$\sup_{B(x_0, R/2)} u \le 3^n \inf_{B(x_0, R/2)} u \qquad \bigl(\forall B(x_0, R) \subset \Omega\bigr).$$

对于一般连通开集 $\Omega$ 中的紧集 $K \Subset \Omega$，记边界正距离 $d := \operatorname{dist}(K, \partial\Omega) > 0$（若 $\Omega = \mathbb{R}^n$ 则任取 $d=1$）。若 $K$ 连通，开球族 $\{B(z, d/4) : z \in K\}$ 覆盖紧集 $K$，由有限覆盖定理存在有限个球 $B_1, \dots, B_m$（其中 $B_j = B(z_j, d/4)$，两倍同心球 $B(z_j, d/2) \subset \Omega$）覆盖 $K$；对 $K$ 中实现最大值与最小值的两点 $x_{\max}, x_{\min}$，由连通性可从这 $m$ 颗球中选出一条不重复的相邻相交球链 $B_{j_1}, B_{j_2}, \dots, B_{j_\ell}$（$\ell \le m$，$B_{j_k}\cap B_{j_{k+1}} \neq \varnothing$）连接两点。在相邻两球交集中任取中转点 $w_k \in B_{j_k}\cap B_{j_{k+1}}$，逐级传递单球 $3^n$ 倍估计，至多传递 $m$ 步即得 $\max_K u \le 3^{nm} \min_K u$！（若紧集 $K$ 不连通，因 $\Omega$ 道路连通，先用有限条紧道路将 $K$ 并成更大的紧连通集 $\widetilde{K} \Subset \Omega$，常数 $C$ 对 $\widetilde{K}$ 成立故对子集 $K$ 自然成立）。证毕。$\blacksquare$

Harnack 不等式顺手揭示了一条强极值原理的镜像版本：如果在连通域 $\Omega$ 上非负调和函数 $u \ge 0$ 在**某一个内点**触碰到了零 $u(x_0) = 0$，那么对任意包含 $x_0$ 的紧集 $K$，$\sup_K u \le C \cdot 0 = 0 \implies u \equiv 0$！此外，定理 5.9 仅仅依赖 Poisson 公式吗？在第 13 章 §13.4 中我们将看到更令人震撼的 **Moser Harnack 定理**：即便介质极度粗糙不均匀（$-\nabla\cdot(A(x)\nabla u) = 0$，$A(x)$ 处处跳跃不可微，完全写不出 Poisson 公式！），单凭椭圆能量结构与迭代球链，常数 $C$ 照样屹立不倒！

### 5.5.2 内部高阶导数球估计：无穷小曲率受控于宏观 $L^1$ 平均

现在考虑一般（允许变号）的调和函数 $u$。在多元微积分中，一个振幅有界 $|v(x)| \le 1$ 的光滑函数（例如高频驻波 $v(x) = \sin(kx_1)$）可以拥有任意巨大的梯度 $|\nabla v| = k \gg 1$ 和更高阶导数 $k^m$。为什么调和函数在远离边界的区域内部绝不可能发生这种高频剧烈抖动？

> **【证明几何策略 / 标度与分部积分消去】**
> 诀窍在于两条性质的完美咬合：第一，常系数拉普拉斯算子与偏导数可交换 $\Delta(\partial_{x_i} u) = \partial_{x_i}(\Delta u) = 0$，因此**调和函数的任意阶偏导数依然是调和函数**，同样享受定理 5.2 的实心球体平均值公式！第二，对导数 $\partial_{x_i} u$ 在半径为 $\rho$ 的实心球 $B(y, \rho)$ 上取体积平均时，**高斯散度定理把体积内部的导数一脚踢到了外球面 $\partial B(y,\rho)$ 上的无导数点值积分**：
>
> $$\partial_{x_i} u(y) = \frac{1}{|B(y,\rho)|}\int_{B(y,\rho)} \partial_{z_i} u(z)\,dz = \frac{n}{\omega_n \rho^n}\int_{\partial B(y,\rho)} u(z)\nu_i(z)\,dS(z)!$$
>
> 算一算量纲：球面积 $\omega_n \rho^{n-1}$ 除以球体积 $\frac{\omega_n}{n}\rho^n$，分毫不差剩下一个纯几何尺度因子 **$\frac{n}{\rho}$**，完全抹平了一阶导数！把外球半径 $r$ 切分成 $k$ 层厚度为 $\frac{r}{2k}$ 的同心洋葱圈逐层向内剥离，任意 $k$ 阶无穷小偏导数就统统臣服于宏观球体上的 $L^1$ 积分平均值之下！

**定理 5.10（调和函数的内部高阶导数 Cauchy 估计）** 设 $u$ 在开集 $\Omega \subset \mathbb{R}^n$ 上调和，球 $B(x_0, r) \subset \Omega$。则对任意多重指标 $\alpha = (\alpha_1, \dots, \alpha_n)$（记阶数 $k = |\alpha| \ge 0$），中心点处的 $k$ 阶偏导数满足如下尺度不变内估计：

$$\left|\partial^\alpha u(x_0)\right| \le \frac{C_k}{r^{n+k}}\,\|u\|_{L^1(B(x_0, r))} \le \frac{(2nk)^k}{r^k}\,\|u\|_{L^\infty(B(x_0, r))}, \qquad \text{其中}\quad C_k = \frac{2^n n}{\omega_n}(2nk)^k \quad (k \ge 1;\ C_0 = \frac{n}{\omega_n}). \tag{5.32}$$

**证明** 先证 $k = 0$ 及基础一阶跳步引理：若 $v$ 在 $B(y, \rho)$ 上光滑调和（或对 $B(y,\rho')$ 取极限 $\rho'\to\rho^-$），由定理 5.2 实心球平均公式与三角不等式立得 $|v(y)| \le \frac{n}{\omega_n \rho^n}\|v\|_{L^1(B(y,\rho))}$（即 $k=0$ 情形）；同时对调和函数 $\partial_{x_i} v$（先对光滑圆盘 Poisson 表示知 $u \in C^\infty(\Omega)$，高阶导数皆光滑调和！）应用上述散度定理边界转化式，利用 $|\nu_i(z)| \le 1$ 及 $|\partial B(y,\rho)| = \omega_n \rho^{n-1}$ 立得**单步降阶界**：

$$\left|\partial_{x_i} v(y)\right| = \frac{n}{\omega_n \rho^n}\left|\int_{\partial B(y,\rho)} v(z)\nu_i(z)\,dS(z)\right| \le \frac{n}{\omega_n \rho^n}\cdot \omega_n \rho^{n-1}\,\sup_{\partial B(y,\rho)} |v| \le \frac{n}{\rho}\,\|v\|_{L^\infty(B(y,\rho))}.$$

现在对一般阶数 $k = |\alpha| \ge 1$，将球 $B(x_0, r)$ 由外向内分为两段：
**第一段（$L^1 \to L^\infty$ 平均磨平，耗去外半圈半径 $r/2$）**：对内半球 $z \in B(x_0, r/2)$ 中的任意一点，以 $z$ 为心、半径为 $r/2$ 的球完全落在原球内：$B(z, r/2) \subset B(x_0, r)$。对 $u$ 在 $B(z, r/2)$ 上应用 $k=0$ 平均值估计：

$$|u(z)| \le \frac{n}{\omega_n (r/2)^n}\int_{B(z, r/2)} |u(w)|\,dw \le \frac{2^n n}{\omega_n r^n}\,\|u\|_{L^1(B(x_0, r))} \implies \|u\|_{L^\infty(B(x_0, r/2))} \le \frac{2^n n}{\omega_n r^n}\,\|u\|_{L^1(B(x_0, r))}.$$

**第二段（$k$ 层同心球壳迭代降阶，耗去内半圈半径 $r/2$）**：将多重指标拆写为 $k$ 次单偏导的复合 $\partial^\alpha = \partial_{x_{i_1}}\partial_{x_{i_2}}\cdots\partial_{x_{i_k}}$，定步长 $\rho := \frac{r}{2k}$，考察同心嵌套球列 $B_j := B(x_0, j\rho)$（$j = 0, 1, \dots, k$，注意 $B_k = B(x_0, r/2)$）。由于对任意 $y \in B_{j-1}$ 皆有 $B(y, \rho) \subset B_j$，反复施用单步降阶界 $k$ 次：

$$\left|\partial^\alpha u(x_0)\right| \le \frac{n}{\rho}\sup_{B_1}\left|\partial_{x_{i_2}\cdots x_{i_k}}^{k-1} u\right| \le \left(\frac{n}{\rho}\right)^2 \sup_{B_2}\left|\partial_{x_{i_3}\cdots x_{i_k}}^{k-2} u\right| \le \cdots \le \left(\frac{n}{\rho}\right)^k \|u\|_{L^\infty(B_k)} = \left(\frac{2nk}{r}\right)^k \|u\|_{L^\infty(B(x_0, r/2))}.$$

将第一段的 $L^1$ 控制式代入最右端（以及直接用 $\|u\|_{L^\infty(B_{r/2})} \le \|u\|_{L^\infty(B_r)}$），公式 `(5.32)` 全盘告捷！$\blacksquare$

![图 5.8：Harnack 同心重叠球链与内部导数 Cauchy 估计的尺度漏斗](./img/fig_5_8.png)

*图 5.8：调和函数定量刚性估计的两大几何引擎。（a）紧子集 $K \Subset \Omega$ 上的重叠圆球锁链逐级传递单球 Harnack 比例界，禁止正调和函数在内部出现悬殊塌陷；（b）同心洋葱球壳迭代利用散度定理将中心点 $k$ 阶偏导数转化为大球 $L^1$ 积分（左），当允许外球半径 $r \to +\infty$ 无限扩张时，尺度分母 $1/r$ 形成收敛漏斗将梯度彻底压平为零，直观导出 Liouville 刚性定理（右）。*

### 5.5.3 三大刚性推论：实解析性、Liouville 定理与孤立可去奇点定理

握住内部导数估计 `(5.32)` 这把尚方宝剑，调和函数三大传世刚性定理有如摧枯拉朽般接连涌现！

**定理 5.11（调和函数的内部实解析性与唯一延拓原理）** 设 $u \in C^2(\Omega)$ 在开集 $\Omega \subset \mathbb{R}^n$ 上调和，则 $u$ 在 $\Omega$ 内自动是**实解析函数（Real Analytic，$u \in C^\omega(\Omega)$）**，即在每一点 $x_0 \in \Omega$ 的某个开球邻域内，$u(x)$ 严格等于其收敛的多元泰勒幂级数展开！
特别地（**唯一延拓性 Unique Continuation**）：若连通开集 $\Omega$ 上的调和函数 $u$ 在哪怕一粒微尘般微小的非空开子集 $V \subset \Omega$ 上恒为零（甚至仅在某一点 $x_0$ 处所有阶偏导数全为零 $\partial^\alpha u(x_0) = 0,\ \forall \alpha$），则必有 **$u \equiv 0$ 遍及整个连通区域 $\Omega$**！

**证明** 任取 $x_0 \in \Omega$，选定半径 $r > 0$ 使 $B(x_0, r) \subset \Omega$。对任意近邻点 $x \in B(x_0, \rho)$（待定收敛半径 $\rho \in (0, r/2)$），对一维光滑切片函数 $g(t) := u\bigl(x_0 + t(x - x_0)\bigr)$（$t \in [0,1]$）写出带拉格朗日余项的 $N-1$ 阶泰勒公式：

$$u(x) - \sum_{|\alpha| \le N-1} \frac{\partial^\alpha u(x_0)}{\alpha!}(x - x_0)^\alpha = \frac{g^{(N)}(\theta)}{N!} = \frac{1}{N!}\sum_{i_1,\dots,i_N=1}^n \partial_{x_{i_1}\cdots x_{i_N}}^N u(z)\prod_{m=1}^N (x_{i_m} - x_{0,i_m}),$$

其中中值点 $z = x_0 + \theta(x - x_0) \in B(x_0, \rho) \subset B(x_0, r/2)$（$\theta \in (0,1)$）。因为 $B(z, r/2) \subset B(x_0, r)$，对点 $z$ 施用半径为 $r/2$ 的定理 5.10 估计 `(5.32)`，并注意指数级数展开中单取第 $N$ 项恒有初等不等式 $e^N = \sum_{m=0}^\infty \frac{N^m}{m!} > \frac{N^N}{N!} \iff \frac{N^N}{N!} < e^N$，同时多重求和共有 $n^N$ 项且每项 $|x_i - x_{0,i}| < \rho$：

$$\begin{aligned}
\left|\frac{g^{(N)}(\theta)}{N!}\right| &\le \frac{n^N \rho^N}{N!} \cdot \left(\frac{2nN}{r/2}\right)^N \|u\|_{L^\infty(B(z, r/2))} \\
&\le \|u\|_{L^\infty(B(x_0, r))} \cdot \frac{N^N}{N!}\left(\frac{4 n^2 \rho}{r}\right)^N < \|u\|_{L^\infty(B(x_0, r))}\left(\frac{4 n^2 e \rho}{r}\right)^N!
\end{aligned}$$

只需固定取小邻域半径 $\rho := \frac{r}{8 n^2 e} > 0$，括号内的公比便严格小于 $\frac{1}{2}$，余项以几何级数 $O(2^{-N}) \to 0$（$N \to \infty$）一致趋于零，$u$ 在 $B(x_0, \rho)$ 内精确展开为绝对一致收敛的幂级数！
进而，设 $\Omega$ 连通，考察全阶导数消失集 $Z := \{x \in \Omega : \partial^\alpha u(x) = 0,\ \forall \alpha \ge 0\}$：由各阶偏导连续性，$Z = \bigcap_\alpha (\partial^\alpha u)^{-1}(\{0\})$ 是相对闭集；而若 $x_0 \in Z$，上述泰勒级数在 $B(x_0, \rho)$ 内系数全为零故恒等于零，整颗球 $B(x_0, \rho) \subset Z$，故 $Z$ 亦为开集！连通性立判：一旦 $Z \neq \varnothing$，必有 $Z = \Omega \implies u \equiv 0$。$\blacksquare$

> **【物理与几何震撼：椭圆全局全息性 vs 双曲因果局域性】**
> 定理 5.11 划出了一条深刻无比的物理哲学鸿沟：如果你在一间安静的大厅里拍一下手（第 7 章波动方程），声波球壳扫过之后，大厅局部重新归于绝对死寂（$u \equiv 0$），但这绝不意味着远处没有正在奔跑的声波，也绝不禁止光滑测试函数 $C_c^\infty(\Omega)$ 局部凸起而外部恒零；然而在静电场与稳态引力场（拉普拉斯方程）中，**任何非零调和场都像一张全息胶片——哪怕你只在指甲盖大小的一块真空区域 $V$ 里测出了绝对零电势（$u|_V \equiv 0$），全宇宙所有连通真空区域里的场就必定恒等于零！**

接下来，如果我们把观测圆球的半径 $r$ 推向无穷大 $r \to +\infty$，内部导数分母上的 $r^k$ 会带来怎样的宇宙级裁决？

**定理 5.12（Liouville 刚性定理及其单侧有界、多项式增长分类）** 设 $u \in C^2(\mathbb{R}^n)$ 是定义在整个欧氏全空间 $\mathbb{R}^n$ 上的整调和函数（Entire Harmonic Function）。
1. **（经典与单侧 Liouville 定理）** 若 $u$ 在 $\mathbb{R}^n$ 上有界（$\|u\|_{L^\infty(\mathbb{R}^n)} \le M$），甚至**仅仅单侧有下界**（存在实常数 $M$ 使对一切 $x \in \mathbb{R}^n$ 有 $u(x) \ge -M$，完全不限制其向上增长！），则 $u$ 在整个 $\mathbb{R}^n$ 上**必恒为常数**！
2. **（代数增长刚性分类）** 若存在常数 $C > 0$ 与非负整数 $m \in \mathbb{N}_0$，使得对一切 $x \in \mathbb{R}^n$ 有多项式增长控制 $|u(x)| \le C(1 + |x|^m)$，则 $u(x)$ 必定是一个**总次数不超过 $m$ 的调和多项式**！

**证明** （1）若双侧有界 $|u| \le M$，任取一点 $x_0 \in \mathbb{R}^n$ 和任意大半径 $r > 0$，由定理 5.10 的 $k=1$ 界得 $|\partial_{x_i} u(x_0)| \le \frac{2n}{r}\|u\|_{L^\infty(B(x_0,r))} \le \frac{2nM}{r}$。令 $r \to +\infty$ 立得 $\nabla u(x_0) = \mathbf{0}$，因 $x_0$ 任意，故 $u \equiv \text{const}$！
更强地，若仅知单侧有下界 $u(x) \ge -M$，构造非负整调和函数 $v(x) := u(x) + M \ge 0$。固定任意点 $x \in \mathbb{R}^n$，取任意大球半径 $R > |x|$，在 $B(0, R)$ 上直接调用**精确 Harnack 不等式 `(5.30)`**（其中 $x_0 = 0, r = |x|$）：

$$\frac{R^{n-2}(R - |x|)}{(R + |x|)^{n-1}}\, v(0) \le v(x) \le \frac{R^{n-2}(R + |x|)}{(R - |x|)^{n-1}}\, v(0).$$

固定 $x$ 令外球半径 $R \to +\infty$，左右两端有理分式的极限**双双精确收敛于 $1 \cdot v(0)$**！夹逼定理一行给出 $v(x) = v(0) \implies u(x) = u(0)$（$\forall x \in \mathbb{R}^n$）！
（2）设 $|u(x)| \le C(1 + |x|^m)$。固定任意点 $x_0 \in \mathbb{R}^n$，任取阶数为 $k = m + 1$ 的多重指标 $|\alpha| = m + 1$。在大球 $B(x_0, r)$ 上有 $\|u\|_{L^\infty(B(x_0, r))} \le C\bigl(1 + (|x_0| + r)^m\bigr)$。代入定理 5.10 估计 `(5.32)` 并令 $r \to +\infty$：

$$\left|\partial^\alpha u(x_0)\right| \le \frac{(2n(m+1))^{m+1}}{r^{m+1}}\cdot C\bigl(1 + (|x_0| + r)^m\bigr) = O\left(\frac{1}{r}\right) \xrightarrow{r \to +\infty} 0!$$

因此在 $\mathbb{R}^n$ 上一切 $m+1$ 阶偏导数恒等于零，由泰勒展开（定理 5.11）知 $u$ 必为次数不超过 $m$ 的实系数多项式。证毕。$\blacksquare$

（不妨与第 22 章 §22.2 的非线性极小曲面 **Bernstein 定理**遥相呼应：线性调和函数必须加上单侧界才能排除一次仿射斜面 $u(x) = \mathbf{a}\cdot x + b$ 之外的马鞍多项式如 $x_1^2 - x_2^2$；而非线性肥皂膜面积泛函在低维 $n \le 7$ 中如此刚硬，以至于**不加任何无穷远增长假设**，全空间光滑极小曲面图都只能是平凡超平面，直到八维空间 $\mathbb{R}^8$ 才横空出世打破刚性的 Simons 奇异锥！）

最后，让我们用基本解壁垒回答静电势的局部排障问题：如果在去心球 $B(0, R)\setminus\{0\}$ 内调和的函数 $u(x)$ 在原点 $x = 0$ 没有明确定义，它需要表现得多温和，才能保证原点那里其实并没有藏着点电荷或电偶极子，从而可以光滑修补？

**定理 5.13（孤立奇点可去性定理，Removable Singularity Theorem）** 设 $n \ge 2$，$u \in C^2\bigl(B(0,R)\setminus\{0\}\bigr)$ 在去心开球内调和。若当 $x \to 0$ 时，$u(x)$ 的增长速度**严格慢于基本解 $\Phi(x)$**（特别地，若 $u$ 在原点附近有界则显然满足）：

$$u(x) = o\bigl(|\Phi(x)|\bigr) \quad (x \to 0) \qquad \Bigl(\text{即 } n=2 \text{ 时 } \lim_{x\to 0}\frac{u(x)}{\ln(1/|x|)} = 0;\ \ n \ge 3 \text{ 时 } \lim_{x\to 0} |x|^{n-2} u(x) = 0\Bigr), \tag{5.33}$$

则原点 $0$ 是**可去奇点**：存在全开球 $B(0,R)$ 上的光滑调和函数 $\tilde{u} \in C^\infty\bigl(B(0,R)\bigr)$，使得在 $B(0,R)\setminus\{0\}$ 上 $\tilde{u}(x) \equiv u(x)$！

**【证明几何策略】** 物理图像一针见血：能够支撑原点奇点的最微弱球对称静电源就是单位点电荷 $\delta_0$，其电势恰为 $\Phi(x)$（而更高阶电偶极子 $\partial_{x_i}\delta_0$ 电势按 $|x|^{1-n}$ 更快爆破！）。既然 $u(x)$ 比最轻的点电荷势 $\Phi(x)$ 还要微弱，原点处根本容不下哪怕 $10^{-100}$ 库仑的点电荷！只需取出半半径球面 $\partial B(0, r)$ 上的真值，用球体 Poisson 公式铺一张毫无奇点的光滑调和膜 $v(x)$，再用微弱缩放的点电荷势 $\pm\varepsilon\Phi(x)$ 在环形挖孔球壳 $B(0,r)\setminus\overline{B(0,\delta)}$ 上做上下夹逼壁垒，令孔径 $\delta \to 0^+$ 再令电量 $\varepsilon \to 0^+$，$u$ 便不得不与光滑膜 $v$ 完全重合！

**证明** 固定任一内半径 $r \in (0, R)$。由于 $u$ 在光滑球面 $\partial B(0,r)$ 上连续，根据定理 5.8（Poisson 积分公式），存在唯一的函数 $v \in C^\infty\bigl(B(0,r)\bigr)\cap C^0\bigl(\overline{B(0,r)}\bigr)$ 满足 $\Delta v = 0$（在 $B(0,r)$ 内）且在球面 $\partial B(0,r)$ 上严格有 $v = u$。下面只需证明在去心球 $B(0,r)\setminus\{0\}$ 上恒有 $w(x) := u(x) - v(x) = 0$。
由于 $v$ 在原点连续有界，差函数 $w$ 在 $B(0,r)\setminus\{0\}$ 上调和、在外球面 $|x|=r$ 上恒为 $0$，且在原点附近依然满足次基本解增长条件 `(5.33)`：$w(x) = o\bigl(|\Phi(x)|\bigr)$（$x \to 0$）。构造在去心闭球上严格为正、在外球面 $|x|=r$ 上归零的径向调和壁垒函数：

$$\Psi_r(x) := \Phi(x) - \Phi(r e_1) > 0 \qquad \bigl(0 < |x| < r\bigr).$$

任给任意小的正数 $\varepsilon > 0$，由 $w(x)/\Psi_r(x) \to 0$（$x \to 0$），对一切充分小的内孔半径 $\delta \in (0, \delta_\varepsilon)$，在内球面 $|x| = \delta$ 上恒有 $|w(x)| \le \varepsilon \Psi_r(x)$；同时在外球面 $|x| = r$ 上有 $|w(x)| = 0 = \varepsilon \Psi_r(x)$。在有界环形球壳 $A_\delta := B(0,r)\setminus\overline{B(0,\delta)}$ 上对调和函数 $\pm w - \varepsilon\Psi_r$ 施用弱极值原理（定理 5.3），得知对固定点 $x \in B(0,r)\setminus\{0\}$（取 $\delta < |x|$）恒有：

$$|w(x)| \le \varepsilon \Psi_r(x).$$

固定点 $x \neq 0$，令任意参数 $\varepsilon \to 0^+$，立得 $w(x) = 0 \iff u(x) = v(x)$！补充定义 $u(0) := v(0)$，由于 $r \in (0,R)$ 任意，便得到了整个 $B(0,R)$ 上的光滑调和延拓。条件 `(5.33)` 精确不可减弱：基本解 $\Phi(x)$ 本身恰为 $O(|\Phi(x)|)$，它在原点确实携带不可抹去的 $\delta_0$ 点源奇点！证毕。$\blacksquare$

---

## 本章小结：物理—几何—分析对照表

本章围绕拉普拉斯与泊松方程 $-\Delta u = f$，将静电势、流体共形网格、欧氏球面对称性、阿波罗尼奥斯球面反演与 Poincaré 双曲几何熔铸为一套浑然天成的几何分析语言。核心知识图谱总结如下表：

| 核心数学对象 / 方程 | 物理现场原型 | 核心几何图像与对称机制 | 核心定理与分析威力 |
| :--- | :--- | :--- | :--- |
| **二维调和与共轭调和**<br>$\Delta\phi = \Delta\psi = 0$<br>$F(z) = \phi + i\psi$ | 静电场等势线/电力线、二维无旋不可压缩机翼绕流 | 等温正交小方格流网 $\nabla\phi\perp\nabla\psi$；全纯映射局部保角缩放 $\Delta(u\circ F) = |F'|^2(\Delta u)\circ F$ | **命题 5.1**：全纯拉回保调和性；茹科夫斯基机翼变换 |
| **角域分离变量模态**<br>$u_1 = r^{\pi/\theta}\sin(\frac{\pi}{\theta}\varphi)$ | 法拉第金属盒内凸死角 vs 避雷针尖端电晕击穿 | 凸角（$\theta<\pi$）等势线排斥；内凹角/开缝（$\theta>\pi$）等势线剧烈挤压浓缩 | 有限能量 $u\in H^1$ 下，凹角场强 $\|\nabla u\|\sim r^{\pi/\theta-1}\to\infty$ 破坏 $C^1/H^2$ 边界正则性 |
| **球面通量平均与极值**<br>$\phi'(r) = \frac{r}{n}\fint_{B_r}\Delta u$ | 无热源平衡腔体球壳净热流为零 | $\mathrm{O}(n)$ 正交旋转不变性；主曲率异号抵消 $\sum \kappa_i = 0$ 的负高斯曲率马鞍面 | **定理 5.2–5.3**：平均值定理与强/弱极值原理；闭合边界 Dirichlet 唯一性与 $L^\infty$ 稳定性 |
| **内切球指数壁垒**<br>$v = e^{-\lambda|x-y|^2}-e^{-\lambda R^2}$ | 最热墙壁点必有严格向内净热通量灌入；绝热腔体电势唯一 | 光滑边界极大点内侧塞入相切球 $B(y,R)$，径向强凸壁垒托底（凸尖角无内球则失效！） | **定理 5.4（Hopf 引理）**：$\frac{\partial u}{\partial\boldsymbol{\nu}}(x_0) > 0$；Neumann 唯一性与感应面电荷严格保号 |
| **基本解与牛顿势**<br>$-\Delta\Phi = \delta_0$<br>$u = \Phi * f$ | 真空单位点电荷激发的库仑电势与连续体电荷叠加 | 穿过任意球面总电通量恒为 $1$，被球面积 $\omega_n r^{n-1}$ 稀释 $\implies$ $n=2$ 对数势、$n\ge 3$ 反比势 | **定理 5.5**：二阶导数核 $\|x\|^{-n}$ 球面平均为零，掏空小球导出接触项 $-\frac{\delta_{ij}}{n}f$ + Cauchy 主值积分 |
| **Green 函数与 Poisson 核**<br>$G(x,y) = \Phi(y-x)-\phi^x(y)$ | 接地金属腔内点电荷 + 腔壁负感应电荷层 $\sigma_x = \frac{\partial G}{\partial\boldsymbol{\nu}_y} < 0$ | 麦克斯韦静电互易对称；阿波罗尼奥斯球面 Kelvin 反演 $x^* = \frac{R^2}{\|x\|^2}x$；Poincaré 圆盘 Möbius 等距推前与极限圆 | **定理 5.6–5.8**：$G(x,y)=G(y,x)>0$；半空间与球体显式 Poisson 公式瞬时平滑连续边值 |
| **调和刚性四重奏**<br>Harnack / Cauchy / Liouville | 稳态绝对温度无悬殊深谷；真空无源场全息锁定 | 重叠球链比例传递；同心洋葱球壳将无穷小偏导化为宏观边界积分，$r\to\infty$ 压平梯度 | **定理 5.9–5.13**：Harnack 不等式、内部高阶导数球估计、实解析唯一延拓、单侧有界 Liouville 定理、可去奇点定理 |

**通往下游章节的脉络指引**：本章建立的势论与调和刚性是贯通全书后半程的枢纽——在紧接的**第 6 章**中，我们将看到拉普拉斯算子作为微观布朗粒子随机游走的无穷小生成元，稳态调和函数恰是热扩散演化的终极归宿；在**第 9 章**中，腔体共振驻波 $-\Delta\phi_k = \lambda_k\phi_k$ 将开启“听音辨鼓”的谱几何画卷；在**第 10–13 章**中，针对粗糙复合介质 $-\nabla\cdot(A(x)\nabla u)=f$ 与非规则边界，我们将用广义函数、Sobolev 能量空间 $H^1$、Lax–Milgram 变分投影以及 De Giorgi–Nash–Moser 水平集迭代，把本章依赖显式球面公式的性质推广至现代非线性分析前沿；而在**第 21、22、24 章**中，Hopf 壁垒、极小曲面平均曲率、Kelvin 共形反演与临界指数将直接化身为自由边界吹胀、肥皂膜气泡剥离与广义相对论 Yamabe 问题的核心引擎！

---

## 精选分层习题

### 【第一梯度：物理建模与解析求解】

**习题 5.1（茹科夫斯基共形机翼与后缘尖点场强消除——Kutta 条件）**
在复平面 $\mathbb{C}\setminus\overline{\mathbb{D}}$ 上考察速度为 $U_\infty > 0$、攻角为 $\alpha \in (0, \pi/2)$ 且携带环量 $\Gamma \in \mathbb{R}$ 的单位圆柱不可压缩无旋绕流，其复势为：

$$F_{\text{disk}}(z) = U_\infty\left(z e^{-i\alpha} + \frac{e^{i\alpha}}{z}\right) - \frac{i\Gamma}{2\pi}\ln z, \qquad |z| > 1.$$

1. 验证实部速度势 $\phi = \operatorname{Re} F_{\text{disk}}$ 与虚部流函数 $\psi = \operatorname{Im} F_{\text{disk}}$（虽然 $\ln z$ 多值，但其梯度与圆周流线单值！）在 $|z| > 1$ 上调和，且单位圆周 $|z| = 1$ 恰好是一条固定固体壁流线 $\psi = \text{const}$。
2. 施用茹科夫斯基共形变换 $w = J(z) = z + \frac{1}{z}$，证明它将单位圆周 $|z|=1$ 压扁为实轴上的双面薄平板机翼 $[-2, 2]$，其中 $z = 1 \mapsto w = 2$ 为锋利的机翼后缘尖端（张角 $\theta = 2\pi$！）。
3. 利用复速度变换链式法则 $v_x - i v_y = \frac{d F_{\text{disk}}}{dz} \big/ J'(z)$，证明：由于 $J'(1) = 0$，对于一般环量 $\Gamma$，流体绕过后缘尖端 $w = 2$ 时流速模长 $|\nabla_{w}\phi|$ 会像 `§5.1.3` 避雷针尖端一样按 $|w-2|^{-1/2} \to \infty$ 奇异爆破！进一步求出**唯一能精准抵消 $J'(1)=0$ 零点、使后缘流速保持有限平滑流出**的物理环量值 $\Gamma_{\text{Kutta}}$（这正是空气动力学著名的**茹科夫斯基–库塔升力条件**！）。

> **【思路提示】** 在 $|z|=1$ 上令 $z = e^{i\theta}$，计算 $z e^{-i\alpha} + e^{i\alpha}/z = 2\cos(\theta-\alpha)$ 为纯实数，且 $\ln(e^{i\theta}) = i\theta$ 乘 $-i\Gamma/(2\pi)$ 亦为纯实数，故虚部 $\psi|_{|z|=1} \equiv 0$！求导得 $J'(z) = 1 - z^{-2} = \frac{(z-1)(z+1)}{z^2}$ 在后缘 $z=1$ 有一阶零点；要想商函数 $\frac{F_{\text{disk}}'(z)}{J'(z)}$ 在 $z \to 1$ 时有界，分子 $F_{\text{disk}}'(1) = U_\infty(e^{-i\alpha} - e^{i\alpha}) - \frac{i\Gamma}{2\pi} = -i\left(2U_\infty\sin\alpha + \frac{\Gamma}{2\pi}\right)$ 必须精准等于零，当场锁定升力环量 $\Gamma_{\text{Kutta}} = -4\pi U_\infty \sin\alpha$！

**习题 5.2（法拉第金属窄槽指数屏蔽效应：为什么微波炉门金属网能挡住外部场？）**
考察二维半无限深导电接地狭槽通道 $\Omega = \{(x, y) \in \mathbb{R}^2 : x > 0,\ 0 < y < h\}$，上下两块金属槽壁接地：$u(x,0) = u(x,h) = 0$（$\forall x > 0$），槽口 $x = 0$ 处暴露于外部电势 $u(0,y) = g(y) \in C^0([0,h])$（满足 $g(0)=g(h)=0$），且要求无穷深处电势有界（$\sup_{\Omega} |u| < \infty$）。
1. 利用分离变量法与定理 5.12 思想排除沿 $x \to +\infty$ 指数爆炸的非物理模态，写出狭槽内部有界调和解的精确级数展开式。
2. 证明槽内深处的电场强度满足惊人的**超距指数衰减估计**：$|\nabla u(x,y)| \le C \|g\|_{L^2(0,h)}\, e^{-\frac{\pi x}{h}}$（当 $x \ge h$ 时）！据此定量计算：若金属屏蔽板厚度 $x = 3h$（槽深仅为孔宽的 3 倍），外部静电场穿透到另一侧时衰减到了原来的多少分之一？

> **【思路提示】** 纵向边界 $u(x,0)=u(x,h)=0$ 锁定正弦本征函数族 $\sin\left(\frac{k\pi y}{h}\right)$（$k=1,2,\dots$），代入 $\partial_x^2 u + \partial_y^2 u = 0$ 得横向方程 $X_k''(x) - \left(\frac{k\pi}{h}\right)^2 X_k(x) = 0$。有界性剔除 $e^{+k\pi x/h}$，仅存衰减支 $e^{-k\pi x/h}$。主衰减率由最低频 $k=1$ 控制：$e^{-3\pi} \approx 8.07 \times 10^{-5}$（衰减超过一万两千倍！），完美诠释法拉第网孔屏蔽的数学本质。

**习题 5.3（接地导体球外的点电荷感应总电量与静电镜像吸引力）**
在三维空间 $\mathbb{R}^3$ 中，设半径为 $R$ 的实心金属导体球 $\overline{B(0,R)}$ 接地（表面电势恒为 $0$），在**球外无界真空区域** $\Omega_{\text{ext}} = \mathbb{R}^3 \setminus \overline{B(0,R)}$ 中的点 $x_0$（$|x_0| = d > R$）放置一颗电量为 $+q > 0$ 的点电荷，且无穷远处电势趋于零。
1. 运用阿波罗尼奥斯球面反演恒等式 `(5.23)`，确定位于球内 $B(0,R)$ 的虚拟镜像电荷位置 $x_0^*$ 与镜像电量 $q^*$，写出球外真空区域 $\Omega_{\text{ext}}$ 的精确静电势 $u(x)$。
2. 计算金属球表面 $\partial B(0,R)$ 上的感应面电荷密度 $\sigma(y) = -\varepsilon_0 \frac{\partial u}{\partial\boldsymbol{\nu}_{\text{sphere}}}(y)$（此处取指向真空的球外法向 $\frac{y}{R}$），并通过球面积分证明：**接地导体球从大地吸取的总感应负电量并不等于 $-q$，而是精确等于 $Q_{\text{ind}} = -\frac{R}{d}q$**！解释其余 $\left(1 - \frac{R}{d}\right)q$ 条电力线去了哪里，并求出导体球对点电荷施加的库仑吸引力大小。

> **【思路提示】** 在球外区域 $\Omega_{\text{ext}}$ 中，球内反演点 $x_0^* = \frac{R^2}{d^2}x_0 \in B(0,R)$ 位于求解域外部，故其库仑势在 $\Omega_{\text{ext}}$ 上光滑调和！由 $|y - x_0^*| = \frac{R}{d}|y - x_0|$（$|y|=R$），令 $q^* = -\frac{R}{d}q$ 即可使 $\frac{q}{4\pi\varepsilon_0 |y-x_0|} + \frac{q^*}{4\pi\varepsilon_0 |y-x_0^*|} = 0$ 在球面上处处成立。对球面外法向通量直接应用高斯定理（包围球内的虚拟总电荷恰为 $q^*$！），一秒钟无需硬算积分即得 $Q_{\text{ind}} = q^* = -\frac{R}{d}q$，其余电力线逃逸向无穷远真空！点电荷所受真实导体吸引力等价于位于 $x_0^*$ 处的假电荷 $q^*$ 对 $x_0$ 处真电荷 $+q$ 的库仑引力：$F = \frac{q |q^*|}{4\pi\varepsilon_0 |x_0 - x_0^*|^2} = \frac{q^2 R d}{4\pi\varepsilon_0 (d^2 - R^2)^2}$。

---

### 【第二梯度：几何结构与先验估计证明】

**习题 5.4（Weyl 正则性引理的球面旋转磨光证明：弱调和必实解析！）**
在现代椭圆偏微分方程中（提前衔接第 10 章 §10.1 与第 13 章），假设局部可积粗糙函数 $u \in L_{\mathrm{loc}}^1(\Omega)$ 根本不知道是否连续或可微，仅在广义分布意义下满足**弱调和条件**：

$$\int_\Omega u(x)\,\Delta\varphi(x)\,dx = 0, \qquad \forall \varphi \in C_c^\infty(\Omega).$$

选取径向对称光滑紧支磨光核 $\eta \in C_c^\infty\bigl(B(0,1)\bigr)$（即 $\eta(x) = \tilde{\eta}(|x|) \ge 0$ 且 $\int_{B(0,1)} \eta(x)\,dx = 1$），定义尺度磨光序列 $u_\varepsilon(x) := (u * \eta_\varepsilon)(x) = \int_{B(0,\varepsilon)} \varepsilon^{-n}\eta(y/\varepsilon) u(x-y)\,dy$（对 $x \in \Omega_\varepsilon := \{z\in\Omega : \operatorname{dist}(z,\partial\Omega) > \varepsilon\}$）。
1. 证明每个光滑函数 $u_\varepsilon \in C^\infty(\Omega_\varepsilon)$ 都是严格经典调和函数（$\Delta u_\varepsilon = 0$）。
2. **核心几何步**：对任意满足 $0 < \varepsilon_1, \varepsilon_2 < \operatorname{dist}(x, \partial\Omega)$ 的两个不同磨光尺度，利用 $\eta$ 的**径向旋转对称性**与定理 5.2（球面平均值性质），证明一个惊人的恒等式：**$u_{\varepsilon_1}(x) \equiv u_{\varepsilon_2}(x)$**（光滑磨光值居然完全不依赖模糊半径 $\varepsilon$！）由此导出 $u$ 在除去一个零测集后直接等于光滑实解析调和函数！（这便是赫尔曼·外尔 Hermann Weyl 1940 年著名的 **Weyl 引理**）。

> **【思路提示】** （1）对固定的 $x \in \Omega_\varepsilon$，测试函数 $y \mapsto \eta_\varepsilon(x-y) \in C_c^\infty(\Omega)$，故 $\Delta_x u_\varepsilon(x) = \int_\Omega u(y)\Delta_x\eta_\varepsilon(x-y)\,dy = \int_\Omega u(y)\Delta_y\eta_\varepsilon(x-y)\,dy = 0$。（2）既然 $u_{\varepsilon_1}$ 是经典调和函数，它在任意同心球面 $\partial B(x, \rho)$ 上的平均值都恒等于中心点值 $u_{\varepsilon_1}(x)$！用极坐标将卷积展开：$(u_{\varepsilon_1} * \eta_{\varepsilon_2})(x) = \int_0^{\varepsilon_2} \varepsilon_2^{-n}\tilde{\eta}(\rho/\varepsilon_2) \left(\int_{\partial B(x,\rho)} u_{\varepsilon_1}(y)\,dS(y)\right)d\rho = u_{\varepsilon_1}(x) \int_{B(0,\varepsilon_2)} \eta_{\varepsilon_2}(z)\,dz = u_{\varepsilon_1}(x)$！由卷积对称交换律 $(u*\eta_{\varepsilon_1})*\eta_{\varepsilon_2} = (u*\eta_{\varepsilon_2})*\eta_{\varepsilon_1}$，对称地它也等于 $u_{\varepsilon_2}(x)$！再由 Lebesgue 微分定理 $u_\varepsilon \to u$（a.e.），证毕！

**习题 5.5（三维外区域无穷远紧化：Kelvin 变换、外问题唯一性与单极远场渐近展开）**
设 $K \subset \mathbb{R}^n$（$n \ge 3$）是包含原点的有界闭集（如一块带电导体障碍物），考察无界外部真空区域 $\Omega_{\text{ext}} := \mathbb{R}^n \setminus K$ 上的调和函数 $u \in C^2(\Omega_{\text{ext}}) \cap C^0(\overline{\Omega_{\text{ext}}})$。
1. 为什么在无界外区域 $\Omega_{\text{ext}}$ 上，定理 5.3（2）的弱极值原理不能直接套用？构造 $\Omega_{\text{ext}} = \mathbb{R}^3 \setminus \overline{B(0,1)}$ 上满足边界值 $u|_{\partial B(0,1)} \equiv 0$ 却非零的有界调和函数反例！
2. 若补充物理无穷远衰减条件 **$\lim_{|x|\to\infty} u(x) = 0$**，对 $u$ 施用关于单位球面的 Kelvin 变换 $v(y) := |y|^{2-n} u\bigl(y/|y|^2\bigr)$（引理 5.7），将无穷远邻域映为有界去心球 $B(0, r_0)\setminus\{0\}$。证明 $v(y)$ 在原点 $y = 0$ 满足定理 5.13 的**孤立可去奇点条件** $v(y) = o(|y|^{2-n})$（$y\to 0$）！
3. 借助延拓后的光滑调和函数 $\tilde{v}(y)$ 在原点处的泰勒展开 $\tilde{v}(y) = \tilde{v}(0) + \nabla\tilde{v}(0)\cdot y + O(|y|^2)$，反推证明外区域 Dirichlet 问题在附加 $\lim_{|x|\to\infty} u(x) = 0$ 下的唯一性，并导出高维静电场在无穷远处的精确**多极矩展开（Multipole Expansion）**首两项：
   $$u(x) = \frac{Q}{|x|^{n-2}} + \frac{\mathbf{p}\cdot x}{|x|^n} + O\left(\frac{1}{|x|^n}\right) \qquad (|x| \to \infty),$$
   其中常数 $Q = \tilde{v}(0)$ 正比于系统总电荷单极矩，向量 $\mathbf{p} = \nabla\tilde{v}(0)$ 正比于电偶极矩！

> **【思路提示】** （1）反例直接取 $u(x) = 1 - |x|^{2-n}$（$n=3$ 时为 $1 - \frac{1}{|x|}$）：在 $|x|=1$ 处为 $0$，在 $|x|>1$ 处严格正且有界 $<1$，因为无穷远处充当了隐藏的“外边界”！（2）令 $x = y/|y|^2$，当 $y \to 0$ 时 $|x| = |y|^{-1} \to \infty$，故 $|y|^{n-2} v(y) = |y|^{n-2}\cdot |y|^{2-n} u(y/|y|^2) = u(x) \to 0$，分毫不差命中定理 5.13 条件 `(5.33)`！因此 $v$ 在 $y=0$ 光滑可去！（3）在有界域内结合 $\lim_{|x|\to\infty} u(x) = 0$ 用大球截断即可证唯一性；将 $\tilde{v}(y) = \tilde{v}(0) + \nabla\tilde{v}(0)\cdot y + O(|y|^2)$ 代回 $u(x) = |x|^{2-n}\tilde{v}(x/|x|^2)$，一秒钟跳出 $|x|^{2-n}$ 单极项与 $\frac{\mathbf{p}\cdot x}{|x|^n}$ 偶极项！

**习题 5.6（对数梯度估计与几何分析中的 Cheng–Yau 思想初探）**
在黎曼流形几何分析（如第 24–25 章）中，往往没有显式 Poisson 公式可用，丘成桐（S.-T. Yau，1975）开创了直接估计正调和函数**对数梯度 $|\nabla \ln u| = \frac{|\nabla u|}{u}$** 的强大传统。让我们在欧氏球 $B(x_0, R) \subset \mathbb{R}^n$ 上预演这一神技：
1. 设 $u > 0$ 在 $B(x_0, R)$ 内严格正且调和。通过对球体 Poisson 积分公式 `(5.27)` 在球心 $x = x_0$ 处直接求梯度 $\nabla_x u(x_0)$，证明精确单点对数梯度界：
   $$\left|\nabla \ln u(x_0)\right| = \frac{|\nabla u(x_0)|}{u(x_0)} \le \frac{n}{R}!$$
2. 仅凭上式：（i）令 $R \to \infty$ 一行重证正调和函数的 Liouville 定理；（ii）对连通开集 $\Omega$ 内连接两点 $x, y$ 的光滑曲线 $\gamma: [0,1] \to \Omega$ 沿弧长积分 $\ln\frac{u(x)}{u(y)} = \int_0^1 \nabla\ln u(\gamma(t))\cdot \dot{\gamma}(t)\,dt$，无需重叠球链覆盖，直接导出紧集 Harnack 不等式 $\sup_K u \le e^{\frac{n L}{d}} \inf_K u$（其中 $L$ 为测地路径长，$d = \operatorname{dist}(K, \partial\Omega)$）！

> **【思路提示】** 平移设 $x_0 = 0$。对 $K_{B_R}(x,y) = \frac{R^2-|x|^2}{\omega_n R |x-y|^n}$ 关于 $x$ 求梯度并在 $x = 0$ 处求值（注意 $|0 - y| = R$，且 $\nabla_x\bigl(|x-y|^{-n}\bigr)\big|_{x=0} = +n R^{-n-2} y$）：$\nabla_x K_{B_R}(0,y) = \frac{n y}{\omega_n R^{n+1}}$！由于 $u(y) > 0$ 且 $|y| = R$，取模进入积分号立得 $|\nabla u(0)| \le \frac{n}{R}\left(\frac{1}{\omega_n R^{n-1}}\int_{\partial B(0,R)} u(y)\,dS(y)\right) = \frac{n}{R} u(0)$！沿距边界至少 $d$ 的路径积分，$|\nabla\ln u(\gamma(t))| \le \frac{n}{d}$，取指数瞬间给出指数清晰显式的几何 Harnack 常数！

---

### 【第三梯度：数值算法思想与计算探索】

**习题 5.7（离散拉普拉斯算子的截断误差阶与 L 形凹角奇异污染效应）**
回顾 `§5.1.4` 在步长为 $h$ 的正方形网格上使用的五点离散负拉普拉斯算子 $-(\Delta_h u)_{i,j} = h^{-2}(4u_{i,j} - u_{i+1,j} - u_{i-1,j} - u_{i,j+1} - u_{i,j-1})$。
1. **（离散强极值原理与二阶精度证明）** 假设 $u \in C^4(\bar{\Omega})$ 光滑，利用四阶泰勒展开证明局部截断误差满足 $-(\Delta_h u)(x_i,y_j) - (-\Delta u)(x_i,y_j) = -\frac{h^2}{12}(\partial_x^4 u + \partial_y^4 u) + O(h^4)$；并结合离散弱极值原理，通过构造离散抛物壁垒函数 $W_{i,j} = \frac{1}{4}\bigl((x_i-x_c)^2 + (y_j-y_c)^2\bigr)$（满足 $-\Delta_h W = -1$），严格证明在光滑解假设下全局最大模误差满足二阶收敛阶：$\|u_h - u\|_{L^\infty} \le \frac{\operatorname{diam}(\Omega)^2}{96} h^2 \|\partial_x^4 u + \partial_y^4 u\|_{L^\infty}$！
2. **（凹角奇点对全局收敛阶的降维打击）** 在 `§5.1.4` 的 L 形内凹角域（$\theta = 3\pi/2$）上，精确解主部为 $u_{\text{exact}}(r,\varphi) = r^{2/3}\sin\left(\frac{2}{3}\varphi\right)$（它在外边界上取精确真值作为 Dirichlet 条件）。请解释：为什么此时四阶导数 $|\partial^4 u_{\text{exact}}| \sim r^{-10/3}$ 在凹角顶点附近爆炸会导致上述 $O(h^2)$ 证明崩溃？编程在网格序列 $N = 33, 65, 129, 257, 513$ 上实测全局最大误差 $E_\infty(h) = \|u_h - u_{\text{exact}}\|_{L^\infty}$，验证数值收敛阶从 $2.0$ 暴跌至分数阶 **$2/3 \approx 0.667$**，并探讨局部径向分级加密网格（Graded Mesh）如何恢复高阶精度。

> **【思路提示】** （1）一维中心差分 $h^{-2}(u(x+h)-2u(x)+u(x-h)) = u''(x) + \frac{h^2}{12}u^{(4)}(\xi)$，二维相加即得截断误差；对误差网格函数 $e_h = u_h - u$，有 $|\Delta_h e_h| \le M_4 h^2 / 12$，故 $\Delta_h\bigl(\pm e_h + \frac{M_4 h^2}{12}(W - \max W)\bigr) \ge 0$ 在内部成立且在边界 $\le 0$，离散极值原理立判 $|e_h| \le \frac{M_4 h^2}{12}\max W$。（2）在距离凹角第一个网格点 $r \sim h$ 处，精确解本身只有 $O(h^{2/3})$ 量级，五点模板在角点邻域无法分辨 $r^{2/3}$ 的分数幂奇性，产生局部 $O(h^{2/3})$ 误差并通过调和传播污染内部！若对网格作幂次坐标拉伸使近角步长 $h_{\text{local}} \sim h^3$，即可补偿恢复 $O(h^2)$ 精度。

**习题 5.8（无网格蒙特卡洛球面跳跃法 Walk-on-Spheres：打破高维维数灾难！）**
假如我们要在**十维空间 $\mathbb{R}^{10}$** 中一个复杂光滑几何体 $\Omega$ 内部的某一点 $x_0 \in \Omega$ 计算拉普拉斯方程 $\Delta u = 0$（$u|_{\partial\Omega} = g$）的值：传统有限差分或有限元哪怕每个维度只切 $100$ 个网格点，总未知数也将高达 $100^{10} = 10^{20}$ 个，全世界超级计算机内存加起来都瞬间爆仓（即**维数灾难 Curse of Dimensionality**，第 31 章核心议题）！
然而，1956 年数学家 Mervin Muller 基于本章**定理 5.2（球面平均值性质）**发明了惊才绝艳的无网格随机算法——**球面行走法（Walk-on-Spheres, WoS）**：
1. **（算法无偏性原理）** 从起点 $X_0 = x_0 \in \Omega$ 出发，计算它到边界的最近欧氏距离 $d_0 = \operatorname{dist}(X_0, \partial\Omega) > 0$（从而最大内切开球 $B(X_0, d_0) \subset \Omega$）。在球面 $\partial B(X_0, d_0)$ 上按均匀球面概率分布随机抽取下一个落点 $X_1$；再以 $X_1$ 为球心、$d_1 = \operatorname{dist}(X_1, \partial\Omega)$ 为半径画最大内切球随机跳到球面点 $X_2$……如此迭代，一旦某步 $d_k < \varepsilon_{\text{tol}}$（如 $10^{-5}$，进入边界 $\varepsilon_{\text{tol}}$-薄壳），即停止并读取最近边界点值 $g(\tilde{X}_k)$！运用条件数学期望的全期望公式与定理 5.2，证明在理想极限下随机轨道终点期望严格等于精确解：**$\mathbb{E}[g(X_\tau)] = u(x_0)$**！
2. **（编程探索）** 编写一段 30 行 Python 代码（利用 $n$ 维标准高斯随机向量除以模长 $\mathbf{Z}/|\mathbf{Z}|$ 生成 $S^{n-1}$ 上的均匀随机方向！），在五维空间 $\mathbb{R}^5$ 的球壳或双球并集区域上，针对已知解析调和多项式 $u(x) = x_1^2 - x_2^2 + 2 x_3 x_4 - x_5$ 模拟 $M = 10^4$ 条球面跳跃轨迹估计单点值 $u(x_0)$，验证估计误差按蒙特卡洛统计律 $O(M^{-1/2})$ 收敛而与空间维数 $n$ 几乎无关！（这也是现代计算机图形学光线追踪与神经 PDE 求解器的网红核心算法，同时完美预告第 6 章布朗运动与调和测度的深层等价！）。

> **【思路提示】** （1）由定理 5.2，对固定的 $X_k$，下一步均匀分布在球面 $\partial B(X_k, d_k)$ 上，故条件期望满足鞅（Martingale）守恒性质：$\mathbb{E}[u(X_{k+1}) \mid X_k] = \fint_{\partial B(X_k, d_k)} u(y)\,dS(y) = u(X_k)$！递推即得 $\mathbb{E}[u(X_k)] = u(x_0)$；由有界调和函数连续性，停时进入 $\varepsilon_{\text{tol}}$-边界层时偏差受连续性模 $O(\omega_g(\varepsilon_{\text{tol}}))$ 控制，且平均步数仅按对数级 $O\bigl(|\ln\varepsilon_{\text{tol}}|\bigr)$ 极快终止！（2）在 Python 中，`z = np.random.randn(n); dir_vec = z / np.linalg.norm(z)` 即严格服从 $\mathrm{O}(n)$ 旋转不变的单位球面均匀分布，无需任何球坐标雅可比变换！
