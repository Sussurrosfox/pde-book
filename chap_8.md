# 第 8 章：色散波与线性薛定谔方程——物质波包、群速度与量子地毯

> “水波中最迷人的一幕莫过于此：当你盯着远处由阵风激起的一小簇波浪时，你会看见每一朵细小的浪花从波群尾部悄然诞生，一路向前穿过整个波群，在波群前端化作平静的水面；而承载着能量的波群整体，却只以单个浪花一半的速度从容前行。”
> —— 瑞利男爵（Lord Rayleigh, *Theory of Sound*, 1877）

在前三章中，我们依次巡礼了偏微分方程古典殿堂的三大支柱：**椭圆型拉普拉斯方程**（第 5 章，全空间无实特征锥、静场瞬时平衡与极值刚性）、**抛物型热传导方程**（第 6 章，布朗运动随机抹平、无穷阶解析磨光与热力学熵增时间箭头）以及**双曲型波动方程**（第 7 章，洛伦兹因果光锥、有限传播速度与奇维强惠更斯原理）。许多十九世纪传承至今的基础教材在讲完这三类二阶实系数原型后便匆匆收笔，仿佛线性偏微分方程的物理版图已然完备。

然而，一旦我们将目光投向真实的海洋表面、跨洋光纤通信以及微观量子世界，一个无法归入上述三者的新主角便赫然登场——**色散波方程（Dispersive Wave Equations）**。如果从“能量是否守恒（时间可逆性）”与“不同频率跑速是否相同（波形保持性）”两个正交维度俯瞰线性演化方程，色散方程恰好填补了逻辑矩阵中最耐人寻味的第四象限：

1. **双曲非色散波**（如一维弦波 $\partial_t^2 u - c^2\partial_x^2 u = 0$）：**能量守恒 + 全频同速**。行波 $f(x-ct)$ 的高频锯齿与低频轮廓以完全相同的速度 $c$ 齐步前进，既不损失能量，也不改变波形。
2. **抛物耗散扩散**（如热方程 $\partial_t u - \kappa\Delta u = 0$）：**能量耗散 + 高频湮灭**。傅里叶乘子 $e^{-\kappa|\xi|^2 t}$ 将高频振荡按实指数无情吞噬，时间严格单向不可逆。
3. **色散演化波**（如自由薛定谔方程 $i\partial_t u + \Delta u = 0$、线性 KdV/Airy 方程 $\partial_t u + \partial_x^3 u = 0$）：**能量严格守恒（时间完全可逆！）+ 不同波长跑速分离**。傅里叶乘子 $e^{-it\omega(\xi)}$ 的模长恒等于 $1$，没有任何一丁点能量被摩擦耗散；然而由于色散曲面 $\tau = \omega(\xi)$ 具有**非零曲率**，不同波数的简谐分量以截然不同的速度各奔东西，原本聚集在一起的波包在广阔空间中被拉伸、拆解与摊薄，从而在不损耗总能量的前提下呈现出局部振幅按幂律 $t^{-n/2}$ 衰减乃至局部正则性瞬时提升的奇观！

本章将以**余切频率空间中色散曲面的微分几何曲率**为主线，从池塘水纹与战舰尾迹的宏观流体奇观出发，深入剖析自由物质波的 Fresnel 振荡核、色散摊薄与 Kato 局部平滑效应，提炼出用曲率掌控渐近演化的稳相法（Method of Stationary Phase），并在章末揭开两件令人拍案叫绝的现代物理数学珍宝——无外力自发沿抛物线加速转弯的 **Airy 波包**，以及有界周期圆环上由数论高斯和编织出的 **Talbot 量子分形地毯**。这些思想不仅直接构成了第 16 章孤立子可积系统与第 17 章高维非线性色散坍缩/散射理论的基石，更是第 26 章微局部分析相空间奇点传播的绝佳前奏。

---

## 8.1 相速度 vs 群速度：为什么池塘波包里的小波纹总在穿过波包本身？

### 8.1.1 池塘涟漪与战舰尾迹：两个困扰十九世纪物理学家的日常谜题

让我们先来到静谧的湖畔做两个肉眼可见的实验。

第一个实验：向深水池塘中央投下一颗石子。在最初的剧烈水花平息后，向外扩散的并不是一道孤立的单峰水墙，而是一圈具有一定径向宽度的环形**波包（Wavepacket）**，波包内部嵌着七八道起伏的小波纹。如果你目不转睛地盯住波包最外侧（最前端）的某一道波峰，不出两秒钟你就会惊讶地发现——这道波峰在向前推进的同时迅速变矮，最终溜进前方的平静水面消失得无影无踪！与此同时，在波包最内侧（最后端）原本平坦的水面上，一道新的小波峰凭空隆起，加速追赶并穿过波包中心达到最高峰，随后重蹈前辈覆辙在波包前缘湮灭。换言之，**单个波峰的前进速度居然比承载波能的波包整体速度快了整整一倍**！更古怪的是，假如你改用一根极细的钓鱼线轻点水面激起波长小于 $1.7\,\text{cm}$ 的微弱毛细涟漪（Capillary Ripples），现象恰好倒转过来：细密的小波纹反而跑得比波包慢，不断从波包前端诞生、向后端滑落消失。

第二个实验则更加震撼：在风平浪静的深水海面上，无论是一只以 $0.5\,\text{m/s}$ 悠闲划水的野鸭，一艘以 $5\,\text{m/s}$ 巡航的渔船，还是一艘以 $15\,\text{m/s}$ 破浪疾驰的十万吨级核动力航空母舰，只要从高空俯拍它们身后的 V 字形水波尾迹，拿量角器测量 V 字形两条外边界亮纹之间的张角——尽管船体尺寸跨越四个数量级、航速相差三十倍，这个 V 字形尾迹的**半顶角竟然恒定锁死在同一个神秘常数 $\Theta_{\mathrm{K}} \approx 19.47^\circ$（总张角 $38.94^\circ$）**！回忆第 4 章 `§4.2`（双曲特征锥与马赫锥几何），超音速战机激波马赫锥的半顶角满足 $\sin\Theta_{\mathrm{Mach}} = c/U$，飞得越快锥角越尖锐；为什么深水船尾波却完全无视航速 $U$ 与重力加速度 $g$ 的大小，在全宇宙的一切深水海洋中雕刻出分毫不差的 $19.47^\circ$ 几何夹角？

解开这两个谜题的同一把钥匙，正是色散关系曲面的梯度与曲率。

### 8.1.2 色散曲面、相速度与群速度的微分几何字典

考察全空间 $(x,t) \in \mathbb{R}^n \times \mathbb{R}$ 上的常系数线性偏微分方程 $P(\partial_t, \partial_x) u = 0$。按照全局傅里叶约定，我们将单色平面波试探解

$$
u(x, t) = A\, e^{i(x \cdot \xi - \omega t)}, \qquad \xi \in \mathbb{R}^n \setminus \{0\},\ \omega \in \mathbb{C}
\tag{8.1}
$$

代入原方程，其中 $\xi = (\xi_1, \dots, \xi_n)$ 为空间**波矢（Wavevector）**，其模长 $|\xi| = \frac{2\pi}{\lambda}$ 为波数（单位长度内包含 $2\pi$ 相位的个数，$\lambda$ 为波长），方向单位向量 $\frac{\xi}{|\xi|} \in S^{n-1}$ 指向等相位波面的法向传播方向；$\omega$ 则为时间**角频率（Angular Frequency）**。微分算子作用在指数函数上自动代数化为多项式方程 $P(-i\omega, i\xi) = 0$，从中解出的函数分支 $\omega = \omega(\xi)$ 刻画了系统允许存在的所有简谐本征模式。

- 若存在某个分支使得 $\operatorname{Im}\omega(\xi) > 0$，平面波振幅按 $e^{\operatorname{Im}\omega(\xi) t}$ 指数疯长，系统发生**线性不稳定性**（这正是第 18 章 `§18.3` 图灵斑图失稳与第 28 章双束流等离子体失稳的温床）；
- 若 $\operatorname{Im}\omega(\xi) < 0$（例如热方程 $\partial_t u = \kappa\Delta u$ 给出 $-i\omega = -\kappa|\xi|^2 \implies \omega(\xi) = -i\kappa|\xi|^2$），平面波按 $e^{-\kappa|\xi|^2 t}$ 纯衰减而无振荡传播，系统呈现**耗散性（Dissipation）**；
- 若 $\omega(\xi) \in \mathbb{R}$ 对一切实波矢 $\xi$ 恒为**实值函数**，则每个傅里叶模式的模长 $|e^{-i\omega(\xi) t}| \equiv 1$ 永恒不变。此时时空余切空间 $\mathbb{R}^n_\xi \times \mathbb{R}_\tau$ 中的超曲面

$$
\Sigma_\omega := \big\{ (\xi, \tau) \in \mathbb{R}^n \times \mathbb{R} : \tau = \omega(\xi) \big\}
\tag{8.2}
$$

成为掌控波动命运的核心几何对象。我们由此建立如下严格定义。

**定义 8.1（色散关系、相速度、群速度与色散曲率张量）** 设线性演化方程的平面波模式（式 (8.1)）在开集 $U \subset \mathbb{R}^n \setminus \{0\}$ 上确定光滑实值映射 $\omega : U \to \mathbb{R}$，称 $\tau = \omega(\xi)$ 为该分支的**色散关系（Dispersion Relation）**，其图像 $\Sigma_\omega$ 称为**色散曲面（Dispersion Surface）**。对于任意波矢 $\xi \in U$：
1. **相速度（Phase Velocity）** 定义为等相位超平面 $x\cdot\xi - \omega(\xi) t = \text{const}$ 沿波矢法向 $\frac{\xi}{|\xi|}$ 推进的几何速度：

$$
\mathbf{v}_p(\xi) := \frac{\omega(\xi)}{|\xi|} \frac{\xi}{|\xi|} = \frac{\omega(\xi)}{|\xi|^2}\xi.
\tag{8.3}
$$

2. **群速度（Group Velocity）** 定义为频率函数对波矢的梯度向量：

$$
\mathbf{v}_g(\xi) := \nabla_\xi \omega(\xi) = \left( \frac{\partial \omega}{\partial \xi_1}(\xi), \dots, \frac{\partial \omega}{\partial \xi_n}(\xi) \right).
\tag{8.4}
$$

3. 频率函数的对称二阶导数矩阵（严格遵循全局记号，以 $D_\xi^2$ 专指频率空间 Hessian 矩阵）

$$
D_\xi^2 \omega(\xi) := \left( \frac{\partial^2 \omega}{\partial \xi_j \partial \xi_k}(\xi) \right)_{1 \le j, k \le n} = D_\xi \mathbf{v}_g(\xi)
\tag{8.5}
$$

称为**色散曲率张量（Dispersion Curvature Tensor）**。若在 $U$ 上 $D_\xi^2 \omega(\xi) \not\equiv 0$，称该波动系统是**色散的（Dispersive）**；若进一步对处处 $\xi \in U$ 有 $\det D_\xi^2 \omega(\xi) \neq 0$（即色散曲面 $\Sigma_\omega$ 的高斯-克罗内克曲率处处非零），则称其满足**强色散（或非退化色散）条件**。

> **【几何透视：光锥的“零径向曲率”与抛物面的“全秩曲率”】**
> 初学者常把“相速度随波数变化”当作色散的唯一判据，但高维微分几何揭示了一个更为本质的区分——**色散曲面的主曲率秩（Rank of $D_\xi^2 \omega$）**！
> - 考察 $n$ 维经典声波/电磁波方程 $\Box u = \partial_t^2 u - c^2 \Delta u = 0$。其正频分支 $\omega_+(\xi) = c|\xi|$ 是正齐次一次函数，色散曲面 $\Sigma_{\omega_+}$ 是顶点在原点的**洛伦兹对偶圆锥**。由欧拉齐次函数定理，$\mathbf{v}_g(\xi) = c\frac{\xi}{|\xi|} = \mathbf{v}_p(\xi)$，且色散曲率张量为
>   $$D_\xi^2 \omega_+(\xi) = \frac{c}{|\xi|}\left(I_n - \frac{\xi \otimes \xi}{|\xi|^2}\right).$$
>   在一维 $n=1$ 时，$D_\xi^2 \omega_+ \equiv 0$，波包绝不展宽；而在高维 $n \ge 2$ 时，沿着径向母线方向 $\xi$ 有 $D_\xi^2 \omega_+(\xi)\,\xi = \mathbf{0}$（**径向主曲率恒为零**：同一方向上的不同波长永远同速前进，从而允许第 7 章 `§7.2` 中刀锋般锐利的球面波前存在！），但在垂直于 $\xi$ 的 $n-1$ 个球面切方向上，圆锥却拥有 $n-1$ 个非零主曲率 $c/|\xi|$！正是这 $n-1$ 个角度方向的曲率把能量在球壳上拉开，造就了第 7 章波动方程 $t^{-(n-1)/2}$ 的几何摊薄率。
> - 反观**自由线性薛定谔方程** $i\partial_t u + \Delta u = 0$，代入式 (8.1) 立即给出 $\omega(\xi) = |\xi|^2$。其色散曲面 $\tau = |\xi|^2$ 是一张光滑的**旋转椭圆抛物面**！此时 $\mathbf{v}_p(\xi) = \xi$，而 $\mathbf{v}_g(\xi) = \nabla_\xi(|\xi|^2) = 2\xi = 2\mathbf{v}_p(\xi)$；更关键的是，$D_\xi^2 \omega(\xi) = 2 I_n$ 在**全部 $n$ 个正交方向（包括径向波数方向！）都严格正定满秩**，$\det D_\xi^2 \omega(\xi) = 2^n > 0$。不仅不同角度的波矢分道扬镳，连朝同一个方向奔跑的长波与短波也在径向被强行撕开！多出来的这第 $n$ 个径向弯曲维度，恰好把波动方程的 $t^{-(n-1)/2}$ 衰减升级为薛定谔方程标志性的 **$t^{-n/2}$ 全维色散衰减**！

让我们一鼓作气将物理学中最核心的几类波动原型纳入这张几何图谱：

1. **相对论 Klein–Gordon 物质波** $\partial_t^2 u - c^2 \Delta u + \mu^2 c^4 u = 0$（静止质量参数 $\mu > 0$）：正频色散关系为 $\omega_+(\xi) = c\sqrt{|\xi|^2 + \mu^2 c^2}$，色散曲面是一叶**严格凸双曲面**。注意此时相速度模长 $|\mathbf{v}_p| = c\sqrt{1 + \mu^2 c^2/|\xi|^2} > c$ **恒超光速**，而群速度模长 $|\mathbf{v}_g| = \frac{c|\xi|}{\sqrt{|\xi|^2 + \mu^2 c^2}} < c$ **严格亚光速**！超光速的只是毫无信息承载能力的无限长单色相位波纹，真正传递能量与信号的群速度始终被锁在相对论因果光锥内部；且 $\det D_\xi^2 \omega_+(\xi) = c^n \mu^2 c^2 (|\xi|^2 + \mu^2 c^2)^{-(n+2)/2} > 0$ 处处满秩。
2. **一维线性 KdV（Airy）长波方程** $\partial_t u + \partial_x^3 u = 0$：代入 $e^{i(\xi x - \omega t)}$ 得 $-i\omega + (i\xi)^3 = -i(\omega + \xi^3) = 0$，即 $\omega(\xi) = -\xi^3$。相速度 $v_p(\xi) = -\xi^2 \le 0$，群速度 $v_g(\xi) = -3\xi^2 = 3 v_p(\xi) \le 0$，二阶导数 $\omega''(\xi) = -6\xi$ 在长波极限 $\xi = 0$ 处出现**三次拐点曲率退化**！
3. **重力-毛细表面水波（Gravity-Capillary Water Waves）**：设密度为 $\rho$、表面张力系数为 $\sigma$ 的无粘无旋不可压缩流体静深为 $h_0$，水平坐标 $x = (x_1, x_2) \in \mathbb{R}^2$。在流体域 $-h_0 < z < 0$ 内求解三维拉普拉斯势流方程 $\Delta_{x,z}\phi = 0$（满足池底不可穿透条件 $\partial_z\phi|_{z=-h_0}=0$ 及自由表面 $z=0$ 处的线性化运动学条件与 Young–Laplace 表面张力压强条件），即可精确导出表面水波的全频段色散公式：

$$
\omega(\xi) = \sqrt{\left(g|\xi| + \frac{\sigma}{\rho}|\xi|^3\right)\tanh(|\xi| h_0)}, \qquad \xi \in \mathbb{R}^2 \setminus \{0\}.
\tag{8.6}
$$

式 (8.6) 宛如一部微缩的流体力学百科全书：
- 在**浅水长波极限**（$|\xi|h_0 \ll 1$，忽略表面张力）下，$\tanh(|\xi|h_0) = |\xi|h_0 - \frac{1}{3}(|\xi|h_0)^3 + \cdots$，开方展开得 $\omega(\xi) \approx \sqrt{gh_0}|\xi|\left(1 - \frac{1}{6}h_0^2|\xi|^2\right)$——主项是非色散浅水波速 $c_0 = \sqrt{gh_0}$，次项恰好浮现出三次 KdV/Airy 负色散修正！
- 在**深水重力波区间**（水深远大于波长 $|\xi|h_0 \gg 1$，故 $\tanh(|\xi|h_0) \approx 1$；同时波长远大于毛细临界尺度 $\lambda_c = 2\pi\sqrt{\frac{\sigma}{\rho g}} \approx 1.73\,\text{cm}$，表面张力可略）：色散关系简化为凹漏斗曲面

$$
\omega(\xi) = \sqrt{g|\xi|}, \qquad \mathbf{v}_p(\xi) = \sqrt{\frac{g}{|\xi|}}\frac{\xi}{|\xi|}, \qquad \mathbf{v}_g(\xi) = \frac{1}{2}\sqrt{\frac{g}{|\xi|}}\frac{\xi}{|\xi|} = \frac{1}{2}\mathbf{v}_p(\xi).
\tag{8.7}
$$

群速度严格等于相速度的一半（$|\mathbf{v}_g| < |\mathbf{v}_p|$，物理学称为**正常色散 Normal Dispersion**）！波长越长的涌浪跑得越快，所以远洋台风中心激起的百米长波总是比短碎浪提前一两天抵达海岸，成为渔民熟知的“无风三尺浪”风暴前兆。
- 在**深水微尺度毛细波区间**（波长 $\lambda \ll 1.73\,\text{cm}$，$|\xi| \gg \sqrt{\rho g/\sigma}$）：$\omega(\xi) \approx \sqrt{\frac{\sigma}{\rho}}|\xi|^{3/2}$，求导得 $\mathbf{v}_g(\xi) = \frac{3}{2}\mathbf{v}_p(\xi)$（$|\mathbf{v}_g| > |\mathbf{v}_p|$，称为**反常色散 Anomalous Dispersion**）！短波反而跑在长波前面，这完美解释了为何细钓线激起的极细水纹会出现在扰动前方且波纹不断向波包尾部退行。

![图 8.1：色散曲面几何肖像与群速度法向量映射](./img/fig_8_1.png)

*图 8.1 色散超曲面 $\Sigma_\omega = \{\tau = \omega(\xi)\}$ 的微分几何分类与群速度映射。(a) 双曲波动圆锥沿径向母线曲率为零，同向不同波长齐步推进（$\mathbf{v}_g = \mathbf{v}_p$）；(b) 自由薛定谔旋转抛物面在全部 $n$ 个方向严格正弯曲（$D_\xi^2 \omega = 2I_n$），切平面法向为 $(-\mathbf{v}_g, 1)$，群速度恒为相速度两倍；(c) 深水重力-毛细水波色散曲面由内侧凹漏斗正常色散区（$|\mathbf{v}_g| < |\mathbf{v}_p|$）经拐点圆环 $|\xi| = k_*$ 翻转为外侧上翘反常色散区（$|\mathbf{v}_g| > |\mathbf{v}_p|$），并标出最小相速度波长 $\lambda_p \approx 1.73\,\text{cm}$ 圆环。*

### 8.1.3 从双频拍频到窄带高斯波包：包络输运与曲率展宽定理

为什么承载波包能量的速度必然是梯度 $\nabla_\xi \omega(\xi_0)$ 而非相速度 $\mathbf{v}_p(\xi_0)$？最简明的物理初体验来自一维**双频拍频（Beats）**：将两个振幅相同、波数微差 $2\delta\xi$ 的平面波相加，利用三角和差化积恒等式：

$$
e^{i[(\xi_0 - \delta\xi)x - \omega(\xi_0 - \delta\xi)t]} + e^{i[(\xi_0 + \delta\xi)x - \omega(\xi_0 + \delta\xi)t]} = 2\cos\!\left(\delta\xi\left(x - \frac{\omega(\xi_0+\delta\xi)-\omega(\xi_0-\delta\xi)}{2\delta\xi}t\right)\right) e^{i[\xi_0 x - \bar{\omega} t]}.
$$

当 $\delta\xi \to 0$ 时，右侧高频载波 $e^{i(\xi_0 x - \omega(\xi_0)t)}$ 依然以相速度 $v_p = \omega(\xi_0)/\xi_0$ 振荡推进，但外层决定振幅高低的慢变余弦包络（即吉他调音时听到的“嗡—嗡—”拍频鼓包！）却严格沿着直线 $x - \omega'(\xi_0) t = \text{const}$ 移动！

对于高维空间中真正在局部聚集能量的光滑波包，我们用傅里叶积分展开严格刻画其双尺度演化：

**命题 8.1（窄带调制波包的群速度输运与色散曲率展宽律）** 设 $\omega \in C^4(U)$ 为光滑实色散关系，$A_0 \in \mathcal{S}(\mathbb{R}^n)$ 为速降光滑包络轮廓。给定中心波矢 $\xi_0 \in U$ 及小带宽参数 $0 < \varepsilon \ll 1$，考察初始窄带调制波包

$$
u_0^\varepsilon(x) = \varepsilon^{n/2} A_0(\varepsilon x)\, e^{i x \cdot \xi_0}, \qquad \|u_0^\varepsilon\|_{L^2(\mathbb{R}^n)} = \|A_0\|_{L^2(\mathbb{R}^n)}.
\tag{8.8}
$$

记线性色散演化解为 $u^\varepsilon(x,t) = \frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} e^{i(x\cdot\xi - \omega(\xi) t)} \widehat{u_0^\varepsilon}(\xi)\,d\xi$。则在慢变包络坐标 $X = \varepsilon(x - \mathbf{v}_g(\xi_0) t)$ 与慢变色散时间 $T = \varepsilon^2 t$ 下，成立如下两阶段精确渐近行为：
1. **第一阶段（群速度刚性平移，$0 \le |t| \ll \varepsilon^{-2}$）**：在跨越 $O(\varepsilon^{-1})$ 个包络宽度的长距离传播时间内，波包轮廓保持初始形状 $A_0$ 不变，整体以群速度 $\mathbf{v}_g(\xi_0) = \nabla_\xi \omega(\xi_0)$ 匀速平移：

$$
u^\varepsilon(x,t) = \varepsilon^{n/2} A_0\big(\varepsilon(x - \mathbf{v}_g(\xi_0) t)\big)\, e^{i(x\cdot\xi_0 - \omega(\xi_0) t)} + O\big(\varepsilon^{n/2 + 2}|t|\big) \quad (L^\infty_x).
\tag{8.9}
$$

2. **第二阶段（色散曲率主导的薛定谔包络展宽，$|t| \sim \varepsilon^{-2}$）**：当传播时间推进至 $t = T/\varepsilon^2$（$T = O(1)$）时，定义有效包络函数 $A(X, T)$ 满足以**色散曲率矩阵 $D_\xi^2 \omega(\xi_0)$ 为各向异性质量张量的有效线性薛定谔方程**：

$$
i\partial_T A + \frac{1}{2}\operatorname{tr}\!\big(D_\xi^2 \omega(\xi_0)\, D_X^2 A\big) = 0, \qquad A(X, 0) = A_0(X),
\tag{8.10}
$$

其中 $\operatorname{tr}(D_\xi^2 \omega(\xi_0) D_X^2 A) = \sum_{j,k=1}^n \frac{\partial^2 \omega}{\partial\xi_j \partial\xi_k}(\xi_0)\frac{\partial^2 A}{\partial X_j \partial X_k}$。此时一致成立

$$
\sup_{x \in \mathbb{R}^n} \Big| u^\varepsilon(x,t) - \varepsilon^{n/2} A\big(\varepsilon(x - \mathbf{v}_g(\xi_0)t),\, \varepsilon^2 t\big)\, e^{i(x\cdot\xi_0 - \omega(\xi_0)t)} \Big| \lesssim_{A_0, \omega} \varepsilon^{n/2 + 1}(1 + |T|).
\tag{8.11}
$$

**【证明标度直觉】** 空间宽度为 $\varepsilon^{-1}$ 的宽大波包，根据海森堡测不准对偶原理，其傅里叶变换集中在中心波矢 $\xi_0$ 周围半径仅 $O(\varepsilon)$ 的微小频率球内！在半径 $\varepsilon$ 的小球上，弯曲的色散曲面 $\Sigma_\omega$ 首先被其**一阶切超平面** $\omega(\xi_0) + \mathbf{v}_g(\xi_0)\cdot(\xi-\xi_0)$ 逼近（一次相移在物理空间对应平移算子 $x \mapsto x - \mathbf{v}_g t$），误差为 $O(\varepsilon^2 |t|)$；当时间长到 $|t| \sim \varepsilon^{-2}$ 使二次偏差累积到 $O(1)$ 弧度时，切平面与真实色散曲面之间的**二阶密切抛物面（即 Hessian 曲率二次型 $\frac{1}{2}(\xi-\xi_0)\cdot D_\xi^2\omega(\xi_0)(\xi-\xi_0)$）**接管演化——这就解释了为什么**薛定谔方程绝不仅仅是微观量子力学的专属方程，它同时是一切宏观弱色散窄带波包（海洋涌浪包络、光纤激光脉冲、等离子体波包）在群速度随动参考系下的普适包络控制方程**！

**证明** 计算初值（式 (8.8)）的傅里叶变换：令 $y = \varepsilon x$，则

$$
\widehat{u_0^\varepsilon}(\xi) = \int_{\mathbb{R}^n} e^{-ix\cdot(\xi - \xi_0)} \varepsilon^{n/2} A_0(\varepsilon x)\,dx = \varepsilon^{-n/2} \widehat{A_0}\!\left(\frac{\xi - \xi_0}{\varepsilon}\right).
$$

在逆傅里叶积分中实施重标度频率换元 $\eta = \frac{\xi - \xi_0}{\varepsilon}$（即 $\xi = \xi_0 + \varepsilon\eta$，$d\xi = \varepsilon^n d\eta$），提取载波因子 $e^{i(x\cdot\xi_0 - \omega(\xi_0)t)}$，立即得到精确恒等式：

$$
u^\varepsilon(x,t) = \varepsilon^{n/2} e^{i(x\cdot\xi_0 - \omega(\xi_0)t)} \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} \exp\!\Big(i\varepsilon x\cdot\eta - it\big[\omega(\xi_0 + \varepsilon\eta) - \omega(\xi_0)\big]\Big) \widehat{A_0}(\eta)\,d\eta.
$$

将 $\omega(\xi_0 + \varepsilon\eta)$ 在 $\xi_0$ 处按泰勒公式展开至三阶余项（在大频率 $|\eta| \ge \delta/\varepsilon$ 处由于 $A_0 \in \mathcal{S}(\mathbb{R}^n)$ 使 $\widehat{A_0}(\eta) = O(|\eta|^{-N})$ 对任意 $N$ 超多项式速降，其尾部积分贡献为 $O(\varepsilon^N)$）：

$$
\omega(\xi_0 + \varepsilon\eta) - \omega(\xi_0) = \varepsilon \mathbf{v}_g(\xi_0)\cdot\eta + \frac{\varepsilon^2}{2} \eta \cdot D_\xi^2 \omega(\xi_0)\eta + \varepsilon^3 R_3(\eta, \varepsilon), \qquad |R_3(\eta,\varepsilon)| \lesssim |\eta|^3.
$$

将展开式代入指数，注意到 $\varepsilon x\cdot\eta - \varepsilon t \mathbf{v}_g(\xi_0)\cdot\eta = X\cdot\eta$ 且 $\varepsilon^2 t = T$，指数相位化为 $i X\cdot\eta - i\frac{T}{2}\eta\cdot D_\xi^2 \omega(\xi_0)\eta - i\varepsilon T R_3(\eta,\varepsilon)$。另一方面，对有效薛定谔方程 (8.10) 关于 $X$ 取傅里叶变换得 $\partial_T \widehat{A}(\eta, T) = -\frac{i}{2}\big(\eta\cdot D_\xi^2\omega(\xi_0)\eta\big)\widehat{A}(\eta, T)$，故 $\widehat{A}(\eta, T) = e^{-i\frac{T}{2}\eta\cdot D_\xi^2\omega(\xi_0)\eta}\widehat{A_0}(\eta)$。利用基本不等式 $|e^{-i\theta} - 1| \le |\theta|$ 比较两者的积分被积函数，即得

$$
\big|u^\varepsilon(x,t) - \varepsilon^{n/2} A(X,T) e^{i(x\cdot\xi_0 - \omega(\xi_0)t)}\big| \lesssim \varepsilon^{n/2} \int_{|\eta|\le \delta/\varepsilon} \varepsilon |T| |\eta|^3 |\widehat{A_0}(\eta)|\,d\eta + O(\varepsilon^N) \lesssim \varepsilon^{n/2+1}|T|,
$$

此即式 (8.11)；而在短时间 $|T| = \varepsilon^2 |t| \ll 1$ 下直接用 $|e^{-i\frac{T}{2}\eta\cdot D_\xi^2\omega(\xi_0)\eta} - 1| \lesssim \varepsilon^2 |t| |\eta|^2$ 估计即得式 (8.9)。 $\blacksquare$

这一命题彻底揭开了本节开篇第一个池塘谜题：在深水波包中，$v_p = 2 v_g$，在以群速度 $v_g$ 随波包同步移动的观测者眼中，载波相位为 $\xi_0(x - 2v_g t) = \xi_0(x_{\text{rel}} - v_g t)$——内部小波峰正以净相对速度 $+v_g$ 源源不断地从包络后缘 $X \ll -1$ 驶入包络中心 $X = 0$，被钟形包络函数 $|A_0(X)|$ 调制放大后，再驶向包络前缘 $X \gg 1$ 归于沉寂！

![图 8.2：深水波包内小波纹穿行奇观：相速度与群速度的时空条纹几何](./img/fig_8_2.png)

*图 8.2 深水重力波包（$\omega = \sqrt{gk}$）中相速度与群速度的分离演化。(a) $t = 0, 4, 8, 12\,\text{s}$ 四个时刻的一维波包快照：红色圆点追踪的单个载波波峰以相速度 $v_p$ 从包络后翼诞生、行至中心登顶并在前翼消逝，而虚线高斯包络仅以群速度 $v_g = \frac{1}{2}v_p$ 推进；(b) $(x,t)$ 时空干涉条纹图中，斜率平缓一倍的等相位波脊不断斜穿陡峭的半高全宽（FWHM）能量传播管道。*

### 8.1.4 开尔文船尾波定理：为什么鸭子与航母划出完全相同的 $19.47^\circ$ 尾迹？

现在，让我们用群速度几何一举攻克开尔文勋爵（Lord Kelvin, William Thomson, 1887）流芳百世的深水船尾波之谜。

设平静无垠的深水海面位于水平平面 $(x_1, x_2) \in \mathbb{R}^2$，一艘船（可视作移动点扰动源）以恒定速率 $U > 0$ 沿 $+x_1$ 轴正方向匀速航行。选取固定在船体上的**随船平移参考系**，使当前时刻 $t = 0$ 船体恰好位于坐标原点 $(0,0)$，则过去时刻 $-\tau$（$\tau > 0$ 为波龄）船体所处的历史位置在当前船体参考系中位于负半轴点 $P_\tau = (-U\tau, 0)$。

船体在划破水面时激发出各个方向角 $\varphi \in (-\frac{\pi}{2}, \frac{\pi}{2})$、各种波数 $k = |\xi| > 0$ 的深水重力平面波 $\xi = k(\cos\varphi, \sin\varphi)$（这里 $\varphi$ 为波矢 $\xi$ 与航向 $+x_1$ 的夹角）。在浩瀚的连续频谱海洋中，绝大多数频率激发的波纹互相杂乱干涉抵消，唯独满足**稳态驻波同步条件（Stationary Crest Condition）**的波分量能够与船保持相对静止、形成稳定的随船尾迹图案：船速向量 $\mathbf{U} = (U, 0)$ 在波矢传播方向 $(\cos\varphi, \sin\varphi)$ 上的投影速度，必须恰好等于该波自身的**相速度** $v_p(k) = \sqrt{g/k}$！即：

$$
U \cos\varphi = v_p(k) = \sqrt{\frac{g}{k}} \iff k(\varphi) = \frac{g}{U^2 \cos^2\varphi}, \qquad \varphi \in \left(-\frac{\pi}{2}, \frac{\pi}{2}\right).
\tag{8.12}
$$

公式 (8.12) 揭示了色散介质与非色散介质的分水岭：在声学非色散介质中相速度 $c$ 是死的常数，只有当 $U > c$ 时 $\cos\varphi = c/U$ 才有唯一解；而在深水重力波中，相速度 $\sqrt{g/k}$ 遍历 $(0, +\infty)$，**无论船速 $U$ 多么缓慢（哪怕是一只慢悠悠的鸭子！），在每一个偏角 $\varphi \in (-\pi/2, \pi/2)$ 上都精准存在唯一一个波长 $\lambda(\varphi) = \frac{2\pi U^2}{g}\cos^2\varphi$ 能与船速达成相位同步**！

接下来是决定全局几何形态的神来之笔：**船在 $\tau$ 秒前经过历史点 $P_\tau = (-U\tau, 0)$ 时辐射出的方向为 $\varphi$ 的共振波能，在这 $\tau$ 秒内跑到了哪里？**
根据命题 8.1，波能绝不是以相速度 $v_p(\varphi) = U\cos\varphi$ 传播，而是沿着方向 $(\cos\varphi, \sin\varphi)$ 以**群速度**

$$
v_g(\varphi) = \frac{1}{2} v_p\big(k(\varphi)\big) = \frac{1}{2} U \cos\varphi
\tag{8.13}
$$

向外辐射了距离 $v_g(\varphi)\tau = \frac{1}{2}U\tau\cos\varphi$！将这一辐射位移叠加在发射点 $P_\tau = (-U\tau, 0)$ 上，我们立即写出波龄为 $\tau$、波矢偏角为 $\varphi$ 的波能团在当前随船坐标系中的精确位置：

$$
\begin{cases}
x_1(\tau, \varphi) = -U\tau + \left(\dfrac{1}{2}U\tau\cos\varphi\right)\cos\varphi = -U\tau\!\left(1 - \dfrac{1}{2}\cos^2\varphi\right) = -\dfrac{3}{4}U\tau + \dfrac{1}{4}U\tau\cos 2\varphi, \\[8pt]
x_2(\tau, \varphi) = \left(\dfrac{1}{2}U\tau\cos\varphi\right)\sin\varphi = \dfrac{1}{4}U\tau\sin 2\varphi.
\end{cases}
\tag{8.14}
$$

请凝视式 (8.14) 右端关于二倍角 $2\varphi \in (-\pi, \pi)$ 的参数方程——消去角度 $2\varphi$，一个令人屏息的初等几何奇迹跃然纸上！

**定理 8.1（开尔文深水船尾波恒定夹角与尖点焦散定理，Kelvin 1887）** 在线性深水重力波色散关系 $\omega(\xi) = \sqrt{g|\xi|}$ 下，由沿 $+x_1$ 轴以任意恒定速度 $U > 0$ 匀速航行的点扰动源激起的稳态尾迹具有如下不依赖于 $U$ 与 $g$ 的普适几何结构：
1. **群速度能量圆族与 $19.47^\circ$ 恒定包络锥**：对于任意固定的历史波龄 $\tau > 0$，满足相位同步条件（式 (8.12)）的全部波矢分量在当前时刻的能量落点轨迹（式 (8.14)）严格构成一个圆心在 $C_\tau = \left(-\frac{3}{4}U\tau, 0\right)$、半径为 $R_\tau = \frac{1}{4}U\tau$ 的**阿波罗尼斯式能量圆**：

$$
\left(x_1 + \frac{3}{4}U\tau\right)^2 + x_2^2 = \left(\frac{1}{4}U\tau\right)^2.
\tag{8.15}
$$

当 $\tau$ 遍历 $(0, +\infty)$ 时，这族位似圆的公共切线包络构成以船位原点为顶点、向船后负半轴张开的对称 V 字形扇区，其半顶角 $\Theta_{\mathrm{K}}$ 恒为宇宙常数：

$$
\sin\Theta_{\mathrm{K}} = \frac{R_\tau}{|C_\tau|} = \frac{\frac{1}{4}U\tau}{\frac{3}{4}U\tau} = \frac{1}{3} \implies \Theta_{\mathrm{K}} = \arcsin\!\left(\frac{1}{3}\right) \approx 19.4712^\circ \quad \text{（总尾迹张角 } 2\Theta_{\mathrm{K}} \approx 38.9424^\circ\text{）}.
\tag{8.16}
$$

2. **横波、散波双族干涉与半三次尖点焦散（Cusp Caustics）**：在开尔文扇区 $|x_2| \le \frac{1}{2\sqrt{2}}(-x_1)$（因 $\tan\Theta_{\mathrm{K}} = \frac{1}{2\sqrt{2}}$）内部，每一条等相位波峰曲线 $\xi(\varphi)\cdot x = -\Phi_0$（常数相位 $\Phi_0 > 0$）由参数方程

$$
x_1(\varphi) = -\frac{U^2 \Phi_0}{4g}(5\cos\varphi - \cos 3\varphi), \qquad x_2(\varphi) = \frac{U^2 \Phi_0}{4g}(\sin\varphi + \sin 3\varphi), \qquad \varphi \in \left(-\frac{\pi}{2}, \frac{\pi}{2}\right)
\tag{8.17}
$$

给出，并在临界波矢偏角 $\varphi_* = \pm\arctan\frac{1}{\sqrt{2}} \approx \pm 35.26^\circ$（恰落在边界射线 $x_2 / (-x_1) = \pm \tan\Theta_{\mathrm{K}} = \pm \frac{1}{2\sqrt{2}}$ 上！）处发生奇异尖点折返，自然分裂为两套交织的波系：
   - **横波系（Transverse Waves，$|\varphi| < 35.26^\circ$）**：波峰弧线近似垂直横跨航迹中轴线 $x_2 = 0$，在中轴线上波长恰为 $\lambda_0 = \frac{2\pi U^2}{g}$；
   - **散波系（Diverging / Feather Waves，$35.26^\circ < |\varphi| < 90^\circ$）**：波峰呈羽状斜向外侧延展，与横波在两条 $\pm 19.47^\circ$ 开尔文边界射线上汇合成高振幅半三次尖点包络链！

**证明** 第 1 部分已由式 (8.14) 直接平方相加导出式 (8.15)：从原点 $(0,0)$ 向圆心在 $(-\frac{3}{4}U\tau, 0)$、半径为 $\frac{1}{4}U\tau$ 的圆引两条切线，切线与负半轴 $-x_1$ 夹角的正弦值即为对边（圆半径 $R_\tau$）比斜边（圆心距 $|C_\tau|$），速度 $U$ 与时间 $\tau$ 在分子分母中同时约去，精确锁死 $\sin\Theta_{\mathrm{K}} = \frac{1}{3}$！

现证第 2 部分。计算式 (8.14) 点处的瞬时相位值 $\Psi(\tau, \varphi) = \xi(\varphi)\cdot x(\tau, \varphi)$：将 $k(\varphi) = \frac{g}{U^2\cos^2\varphi}$ 代入，得

$$
\xi(\varphi)\cdot x(\tau, \varphi) = \frac{g}{U^2\cos^2\varphi}\big(\cos\varphi\, x_1(\tau,\varphi) + \sin\varphi\, x_2(\tau,\varphi)\big) = \frac{g}{U^2\cos^2\varphi}\!\left(-U\tau\cos\varphi + \frac{1}{2}U\tau\cos\varphi\right) = -\frac{g\tau}{2U\cos\varphi}.
$$

令该相位等于常数 $-\Phi_0$（例如波峰对应 $\Phi_0 = 2\pi m,\ m \in \mathbb{N}_+$），解出波龄 $\tau(\varphi) = \frac{2U\Phi_0}{g}\cos\varphi$。将其回代至式 (8.14)，利用三倍角恒等式 $\cos^3\varphi = \frac{1}{4}(3\cos\varphi + \cos 3\varphi)$ 与 $\cos^2\varphi\sin\varphi = \frac{1}{4}(\sin\varphi + \sin 3\varphi)$ 化简：

$$
\begin{aligned}
x_1(\varphi) &= -\frac{U^2\Phi_0}{g}\cos\varphi\,(2 - \cos^2\varphi) = -\frac{U^2\Phi_0}{4g}(5\cos\varphi - \cos 3\varphi), \\
x_2(\varphi) &= \frac{U^2\Phi_0}{g}\cos^2\varphi\sin\varphi = \frac{U^2\Phi_0}{4g}(\sin\varphi + \sin 3\varphi),
\end{aligned}
$$

即得式 (8.17)！（顺带核验了三倍角系数恰为 $\frac{1}{4}$。）对参数 $\varphi$ 求切向量导数：

$$
x_1'(\varphi) = \frac{U^2\Phi_0}{g}\sin\varphi\,(2 - 3\cos^2\varphi), \qquad x_2'(\varphi) = \frac{U^2\Phi_0}{g}\cos\varphi\,(3\cos^2\varphi - 2).
$$

可见在开区间 $(-\frac{\pi}{2}, \frac{\pi}{2})$ 内，$x_1'(\varphi)$ 与 $x_2'(\varphi)$ 拥有**完全相同的零点** $3\cos^2\varphi_* - 2 = 0 \iff \tan\varphi_* = \pm\frac{1}{\sqrt{2}}$（即 $\varphi_* \approx \pm 35.264^\circ$），且在该点处二阶导数 $(x_1''(\varphi_*), x_2''(\varphi_*)) \neq (0,0)$，故曲线在 $\varphi = \varphi_*$ 处形成标准的**半三次抛物线尖点（Semicubical Cusp）**！最后核算出尖点与负半轴夹角 $\beta(\varphi) = \arctan\frac{x_2(\varphi)}{-x_1(\varphi)}$ 的极值：

$$
\tan\beta(\varphi) = \frac{\cos\varphi\sin\varphi}{2 - \cos^2\varphi} = \frac{\tan\varphi}{1 + 2\tan^2\varphi}.
$$

由均值不等式 $1 + 2\tan^2\varphi \ge 2\sqrt{2}|\tan\varphi|$，立得 $|\tan\beta(\varphi)| \le \frac{1}{2\sqrt{2}} \iff |\sin\beta(\varphi)| \le \frac{1}{\sqrt{1 + 8}} = \frac{1}{3}$，等号成立当且仅当 $\tan\varphi = \pm\frac{1}{\sqrt{2}}$！这证明每一条等相位曲线的左右两枚尖点都分毫不差地钉在两条 $\pm 19.47^\circ$ 开尔文包络射线上。 $\blacksquare$

> **【物理洞察：什么时候 $19.47^\circ$ 定律会被打破？】**
> 定理 8.1 的铁律建立在 $\omega(\xi) = \sqrt{g|\xi|}$ 之上，而它的比率 $v_g / v_p \equiv 1/2$ 直接来自幂指数 $\omega \propto |\xi|^{\alpha}$ 中的 $\alpha = 1/2$（读者不妨口算验证：若广义色散关系为 $\omega(\xi) = C|\xi|^\alpha$ 且 $0 < \alpha < 1$，则同样构造出的能量圆半径与圆心距之比为 $\frac{\alpha}{2-\alpha}$！）。在真实航海中有两种极端情形会打破 $19.47^\circ$：
> 1. **浅水航道超临界航行**（水深 $h_0$ 有限且深度弗劳德数 $\mathrm{Fr}_h = U/\sqrt{gh_0} > 1$）：最长波的极限相速度被封顶在 $\sqrt{gh_0} < U$，中轴横波因无法跟上船速而彻底消失，尾迹退化为类似超音速马赫锥的纯散波 V 字激波，半顶角随航速增加按 $\arcsin(1/\mathrm{Fr}_h)$ 变窄！
> 2. **超高速快艇表观窄尾迹（Rabaud–Moisy 2013 效应）**：当快艇以极高船体弗劳德数 $\mathrm{Fr}_L = U/\sqrt{g L} \gg 1$（$L$ 为船长）掠过深水时，共振横波波长 $\lambda_0 = 2\pi U^2 / g \gg L$ 远大于船身尺寸，体积微小的船体无法有效激发如此长波段的能量，能量谱集中在高波数大偏角散波上，导致肉眼可见的最高波幅亮脊向内收缩（表观角按 $\mathrm{Fr}_L^{-1}$ 变窄），尽管无穷远处的几何外包络依然是 $19.47^\circ$！

#### 计算实验原理：二维傅里叶色散积分与辐射阻尼因果核

如何在计算机上不借助任何人工射线追踪、纯粹从流体偏微分方程出发直接复现整幅开尔文船尾波场？设移动压强源 $P(x_1 - Ut, x_2)$（如高斯船壳载荷 $P_0 e^{-(x_1^2 + x_2^2)/(2\ell^2)}$）作用在深水表面。在线性化深水势流方程中引入无穷小 Rayleigh 辐射阻尼 $\varepsilon \downarrow 0^+$ 以强制执行“扰动只能向未来与下游传播”的因果边界条件，转入随船平移坐标系后，水面高程 $\eta(x_1, x_2)$ 的二维傅里叶变换由如下代数预解式精确给出：

$$
\widehat{\eta}(\xi_1, \xi_2) = -\frac{|\xi|\,\widehat{P}(\xi_1, \xi_2)}{\rho\,\big[g|\xi| - (\xi_1 U + i\varepsilon)^2\big]}, \qquad |\xi| = \sqrt{\xi_1^2 + \xi_2^2}.
\tag{8.18}
$$

注意分母实部零点 $g|\xi| - (\xi_1 U)^2 = 0$ 正是开尔文同步轨迹（式 (8.12)），而虚部 $-2i\varepsilon \xi_1 U$ 将复平面极点推移至下半平面，使得留数贡献严格落在船后半平面 $x_1 < 0$！下面给出核心数值合成算法：

```python
import numpy as np

def kelvin_ship_wake_2d(Nx=2048, Ny=1024, Lx=120.0, Ly=60.0,
                        U=3.0, g=9.81, ell=0.6, eps=0.035):
    """
    通过二维深水重力波色散预解核 (式 8.18) 合成移动点源的开尔文船尾波场。
    船位于坐标 (x1=0, x2=0) 并沿 +x1 航行，尾迹自然展布于负半轴 x1 < 0。
    """
    # 构造随船物理网格 (船偏置于右侧 x1 = 0, 留出充裕下游尾迹区 [-0.85*Lx, 0.15*Lx])
    x1 = np.linspace(-0.85 * Lx, 0.15 * Lx, Nx, endpoint=False)
    x2 = np.linspace(-0.5 * Ly, 0.5 * Ly, Ny, endpoint=False)
    X1, X2 = np.meshgrid(x1, x2, indexing="ij")

    # 严格匹配全局傅里叶约定: 波矢网格 xi = 2*pi * fftfreq
    xi1 = 2.0 * np.pi * np.fft.fftfreq(Nx, d=Lx / Nx)
    xi2 = 2.0 * np.pi * np.fft.fftfreq(Ny, d=Ly / Ny)
    XI1, XI2 = np.meshgrid(xi1, xi2, indexing="ij")
    K = np.hypot(XI1, XI2)

    # 高斯船体表面压强谱 P_hat(xi) = exp(-0.5 * ell^2 * |xi|^2)
    P_hat = np.exp(-0.5 * (ell ** 2) * (K ** 2))

    # 深水色散预解核 + Rayleigh 微阻尼因果极点偏移 (xi1 * U + i * eps)^2
    denom = g * K - (XI1 * U + 1j * eps) ** 2
    eta_hat = -K * P_hat / denom
    eta_hat[0, 0] = 0.0  # 扣除零频静水平均值

    # 逆傅里叶变换还原物理空间波面高程 (补偿离散网格相位平移)
    phase_shift = np.exp(-1j * (XI1 * x1[0] + XI2 * x2[0]))
    dx1, dx2 = Lx / Nx, Ly / Ny
    eta = np.real(np.fft.ifft2(eta_hat * phase_shift)) / (dx1 * dx2)
    return X1, X2, eta
```

![图 8.3：开尔文船尾波的几何包络圆族与二维色散数值波场模拟](./img/fig_8_3.png)

*图 8.3 开尔文深水船尾波的几何包络机理与二维色散数值模拟。(a) 历史发射点 $P_\tau(-U\tau, 0)$ 激起的同步波能因 $v_g = \frac{1}{2}v_p$ 聚集于圆心在 $C_\tau(-\frac{3}{4}U\tau, 0)$、半径为 $R_\tau = \frac{1}{4}U\tau$ 的能量圆族上，直角三角形 $\triangle O T_\tau C_\tau$ 严格锁死与航速无关的半顶角 $\Theta_{\mathrm{K}} = \arcsin(1/3) \approx 19.47^\circ$，等相位曲线在此折叠为连接蓝色横波与橙色散波的半三次尖点；(b) 基于二维傅里叶预解核（式 (8.18)）合成的深水波面高程 $\eta(x_1, x_2)$，清晰再现弧形横波、羽状散波及贴合 $\beta = -19.47^\circ$ 理论虚线的焦散亮脊。*

---

## 8.2 自由线性薛定谔方程：虚时间热核、幺正守恒与局部振幅衰减

### 8.2.1 德布罗意物质波与“仅差一个虚数单位 $i$”的平行宇宙

1924 年，路易·德布罗意（Louis de Broglie）在博士论文中写下了物理学史上最具诗意的对偶公式：既然光子兼具波动性与粒子性（能量 $E = \hbar\omega$，动量 $\mathbf{p} = \hbar\xi$，其中 $\hbar$ 为约化普朗克常数），那么质量为 $m$ 的自由电子也必定伴随一束物质波！在非相对论经典力学中，自由粒子的动能-动量关系是一张抛物面 $E = \frac{|\mathbf{p}|^2}{2m}$；将普朗克-德布罗意对应代入平面波 $e^{i(x\cdot\xi - \omega t)}$，立即锁死物质波的色散关系 $\hbar\omega = \frac{\hbar^2 |\xi|^2}{2m}$。注意到 $-i\omega$ 来自算子 $i\partial_t$，而 $\hbar^2|\xi|^2$ 来自负拉普拉斯算子 $-\hbar^2\Delta$，薛定谔（Erwin Schrödinger, 1926）由此写下了统治微观量子世界的自由演化方程 $i\hbar\partial_t \psi = -\frac{\hbar^2}{2m}\Delta\psi$。

通过无量纲时间重标度 $t \mapsto \frac{\hbar}{2m}t$，我们得到现代偏微分方程分析中最标准的**自由线性薛定谔方程（Free Linear Schrödinger Equation）**初值问题：

$$
\begin{cases}
i\partial_t u + \Delta u = 0, & (x, t) \in \mathbb{R}^n \times \mathbb{R}, \\
u(x, 0) = u_0(x), & x \in \mathbb{R}^n,
\end{cases}
\tag{8.19}
$$

其中未知波函数 $u : \mathbb{R}^n \times \mathbb{R} \to \mathbb{C}$ 为**复值标量场**，根据玻恩（Max Born）概率诠释，$|u(x,t)|^2\,dx$ 代表时刻 $t$ 在体积元 $dx$ 内探测到粒子的概率。

请将式 (8.19) 改写为 $\partial_t u = i\Delta u$，并与第 6 章的热方程 $\partial_t v = \Delta v$ 并排对照：两者的代数外观**仅仅相差一个虚数单位 $i$**！然而，在无穷维函数空间上，这个因子 $i$ 就像把向量场旋转了整整 $90^\circ$——原本在热方程中直指能量谷底的**最速下降负梯度流**（实负半轴特征值 $-\lambda \le 0$，强阻尼不可逆收缩半群），瞬间变成了沿着等能量球面切向永恒巡游的**无穷维哈密顿辛流**（纯虚轴特征值 $-i\lambda$，时间双向可逆幺正群）！

让我们通过对称性生成元乘子法（呼应第 1 章诺特守恒律哲学）检验这一巨变：
1. **$U(1)$ 规范相位旋转不变性与概率流守恒**：方程 (8.19) 在全局复相位旋转 $u \mapsto e^{i\theta} u$（$\theta \in \mathbb{R}$）下不变。将方程两端乘以共轭波函数 $\bar{u}$ 并取虚部，利用 $\operatorname{Im}(\bar{u}\Delta u) = \nabla\cdot\operatorname{Im}(\bar{u}\nabla u) - \operatorname{Im}(|\nabla u|^2) = \nabla\cdot\operatorname{Im}(\bar{u}\nabla u)$，立即导出局域**量子概率连续性方程**：

$$
\partial_t |u|^2 + \nabla \cdot \mathbf{J}(u) = 0, \qquad \mathbf{J}(u) := 2\operatorname{Im}(\bar{u}\nabla u).
\tag{8.20}
$$

其中量子概率流密度 $\mathbf{J}(u)$ 若代入模-相分解 $u = \sqrt{\rho}\,e^{iS}$，恰好化为流体力学通量 $\mathbf{J} = \rho\,(2\nabla S)$（Madelung 量子流体变换：局部相位梯度的两倍 $2\nabla S$ 正是局部群速度！）。对全空间积分即得**$L^2$ 质量（总概率）永恒守恒**：

$$
\|u(\cdot, t)\|_{L^2(\mathbb{R}^n)} = \|u_0\|_{L^2(\mathbb{R}^n)}, \qquad \forall t \in \mathbb{R}.
\tag{8.21}
$$

2. **全阶 Sobolev 能量守恒与幺正演化群**：对式 (8.19) 关于空间变量取傅里叶变换，得到常微分方程 $\partial_t \hat{u}(\xi, t) = -i|\xi|^2 \hat{u}(\xi, t)$，故对任意 $t \in \mathbb{R}$（无论未来 $t > 0$ 还是过去 $t < 0$！）唯一解由傅里叶乘子算子 $U(t) = e^{it\Delta}$ 给出：

$$
\widehat{e^{it\Delta} u_0}(\xi) = e^{-it|\xi|^2} \hat{u}_0(\xi), \qquad \forall \xi \in \mathbb{R}^n,\ t \in \mathbb{R}.
\tag{8.22}
$$

由于 $|e^{-it|\xi|^2}| \equiv 1$，由 Plancherel 恒等式 $\|\hat{f}\|_{L^2}^2 = (2\pi)^n \|f\|_{L^2}^2$ 知，不仅 $L^2$ 范数守恒，而且对任意实数阶 $s \in \mathbb{R}$ 的 Sobolev 空间 $H^s(\mathbb{R}^n)$（赋范 $\|f\|_{H^s}^2 = (2\pi)^{-n}\int_{\mathbb{R}^n} (1+|\xi|^2)^s |\hat{f}(\xi)|^2\,d\xi$），$\{e^{it\Delta}\}_{t\in\mathbb{R}}$ 均构成**单参数强连续幺正群（Unitary Group）**：$\|e^{it\Delta}u_0\|_{H^s} \equiv \|u_0\|_{H^s}$，且逆算子就是时间反演（加上共轭）$(e^{it\Delta})^{-1} = e^{-it\Delta}$！对比第 6 章 `§6.2` 逆向热方程灾难性的高频指数爆炸，薛定谔方程在频率空间既不抹杀高频毛刺，也不在时间倒流时引爆噪声。

3. **伽利略助推对称与伪共形透镜变换（Pseudo-Conformal Inversion）**：除空间平移、旋转与抛物标度变换 $u_\lambda(x,t) = u(\lambda x, \lambda^2 t)$ 外，自由薛定谔方程还拥有两条极具物理威力的精确隐藏对称性（直接计算导数即可验证）：
   - **伽利略变换（Galilean Boost）**：若 $u(x,t)$ 是解，则对任意速度向量 $\mathbf{v} \in \mathbb{R}^n$，载波调制平移解

$$
u_{\mathbf{v}}(x,t) := e^{i\left(\frac{1}{2}\mathbf{v}\cdot x - \frac{1}{4}|\mathbf{v}|^2 t\right)} u(x - \mathbf{v}t, t)
\tag{8.23}
$$

依然严格满足 $i\partial_t u_{\mathbf{v}} + \Delta u_{\mathbf{v}} = 0$（完美印证频率空间移位 $\xi_0 = \frac{1}{2}\mathbf{v}$ 激发出群速度 $2\xi_0 = \mathbf{v}$！）。
   - **Appell–Niederer 伪共形反演（光学透镜变换）**：若 $u(y,s)$ 是解，则对一切 $t \neq 0$，函数

$$
\mathcal{C}[u](x,t) := (it)^{-n/2} e^{i\frac{|x|^2}{4t}}\, u\!\left(\frac{x}{t}, -\frac{1}{t}\right)
\tag{8.24}
$$

（其中规定主值分支 $(it)^{-n/2} := |t|^{-n/2} e^{-i\frac{n\pi}{4}\operatorname{sgn}(t)}$）亦严格满足 $(i\partial_t + \Delta_x)\mathcal{C}[u] = 0$！注意：将最平庸的常数解 $u \equiv (4\pi)^{-n/2}$ 代入式 (8.24)，竟然不费吹灰之力直接吐出了自由薛定谔方程的基本解！

### 8.2.2 复时间 Wick 旋转与 Fresnel 振荡积分核

为严格导出物理空间中的卷积积分核并看清它与热核的血缘纽带，我们在复时间右半平面 $\mathbb{C}_+ = \{ \tau = \varepsilon + it \in \mathbb{C} : \varepsilon > 0,\ t \in \mathbb{R} \}$ 上考察全纯半群 $e^{\tau\Delta}$。当 $\operatorname{Re}\tau = \varepsilon > 0$ 时，$e^{-\tau|\xi|^2} \in \mathcal{S}(\mathbb{R}^n_\xi)$ 具有高斯实指数衰减，由第 6 章 `§6.1` 高斯傅里叶变换公式（对正实参数解析延拓至 $\operatorname{Re}\tau > 0$）得：

$$
\frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} e^{ix\cdot\xi - (\varepsilon + it)|\xi|^2}\,d\xi = \big(4\pi(\varepsilon + it)\big)^{-n/2} \exp\!\left(-\frac{|x|^2}{4(\varepsilon + it)}\right),
\tag{8.25}
$$

这里复幂次 $(\varepsilon + it)^{-n/2}$ 取右半平面标准主值分支（当 $\varepsilon > 0, t=0$ 时为正实数）。现在令实部正则化阻尼 $\varepsilon \downarrow 0^+$，将复时间参数从正实轴绕原点逆时针（$t>0$）或顺时针（$t<0$）旋转 $90^\circ$ 贴向虚轴 $\tau = it$（量子场论中著名的逆向 **Wick 旋转**）：

**命题 8.2（自由薛定谔传播子的虚时间延拓与 Fresnel 卷积表示）** 对任意 $t \in \mathbb{R} \setminus \{0\}$，定义自由薛定谔基本解（Fresnel 核）为

$$
K_t(x) := (4\pi i t)^{-n/2} e^{i\frac{|x|^2}{4t}} = (4\pi |t|)^{-n/2} e^{-i\frac{n\pi}{4}\operatorname{sgn}(t)} e^{i\frac{|x|^2}{4t}}, \qquad x \in \mathbb{R}^n.
\tag{8.26}
$$

1. 若初值 $u_0 \in L^1(\mathbb{R}^n) \cap L^2(\mathbb{R}^n)$，则对一切 $t \neq 0$，由式 (8.22) 定义的 $L^2$ 幺正演化解在几乎处处（实为处处连续有界函数）具有显式卷积表示：

$$
(e^{it\Delta} u_0)(x) = (K_t * u_0)(x) = (4\pi i t)^{-n/2} \int_{\mathbb{R}^n} e^{i\frac{|x-y|^2}{4t}} u_0(y)\,dy.
\tag{8.27}
$$

2. **高斯物质波包的显式色散与线性啾频（Chirp）**：取初始宽度为 $\sigma > 0$ 的高斯波包 $u_0(x) = \exp\!\left(-\frac{|x|^2}{2\sigma^2}\right)$，则其精确演化解为

$$
u(x,t) = \left(1 + \frac{2it}{\sigma^2}\right)^{-n/2} \exp\!\left( -\frac{|x|^2}{2\sigma(t)^2} + i\frac{t\,|x|^2}{\sigma^4\left(1 + \frac{4t^2}{\sigma^4}\right)} \right), \qquad \sigma(t) := \sigma\sqrt{1 + \frac{4t^2}{\sigma^4}}.
\tag{8.28}
$$

**证明** 先设 $u_0 \in \mathcal{S}(\mathbb{R}^n)$。对任意 $\varepsilon > 0$ 与 $t \neq 0$，由 Fubini 定理与式 (8.25) 有

$$
\frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} e^{ix\cdot\xi - (\varepsilon+it)|\xi|^2} \hat{u}_0(\xi)\,d\xi = \big(4\pi(\varepsilon + it)\big)^{-n/2} \int_{\mathbb{R}^n} \exp\!\left(-\frac{|x-y|^2}{4(\varepsilon + it)}\right) u_0(y)\,dy.
$$

令 $\varepsilon \downarrow 0^+$：左端由于 $|e^{-(\varepsilon+it)|\xi|^2}\hat{u}_0(\xi)| \le |\hat{u}_0(\xi)| \in L^1(\mathbb{R}^n)$，由控制收敛定理逐点（且在 $L^2_x$ 中）收敛于 $(e^{it\Delta}u_0)(x)$；右端由于 $|\varepsilon + it| \ge |t| > 0$ 且 $\operatorname{Re}\!\left(\frac{|x-y|^2}{4(\varepsilon+it)}\right) = \frac{\varepsilon |x-y|^2}{4(\varepsilon^2 + t^2)} \ge 0$，被积函数模长一致受控于可积函数 $(4\pi|t|)^{-n/2}|u_0(y)| \in L^1(\mathbb{R}^n_y)$！再应用一次 Lebesgue 控制收敛定理，右端逐点收敛于 $(K_t * u_0)(x)$。对一般 $u_0 \in L^1 \cap L^2$，取速降序列 $\{u_{0,k}\} \subset \mathcal{S}(\mathbb{R}^n)$ 在 $L^1 \cap L^2$ 中逼近 $u_0$：左端在 $L^2$ 中收敛，右端在 $L^\infty$ 中一致收敛，极限在几乎处处必相等。最后，将高斯初值 $\hat{u}_0(\xi) = (2\pi\sigma^2)^{n/2} e^{-\frac{1}{2}\sigma^2|\xi|^2}$ 代入式 (8.22)，只需将指数改写为 $-(\frac{1}{2}\sigma^2 + it)|\xi|^2$ 并直接套用式 (8.25)（取 $\varepsilon = \frac{1}{2}\sigma^2 > 0$），整理实部与虚部即得式 (8.28)。 $\blacksquare$

> **【几何透视：处处不衰减的基本解如何实现收敛？】**
> 请仔细端详薛定谔基本解 $K_t(x) = (4\pi i t)^{-n/2} e^{i|x|^2/(4t)}$ 与热核 $\Gamma(x,t) = (4\pi t)^{-n/2} e^{-|x|^2/(4t)}$ 的惊人反差：
> - 热核 $\Gamma(\cdot, t)$ 在远场 $|x| \to \infty$ 按高斯钟形超指数速降，$\|\Gamma(\cdot, t)\|_{L^1(\mathbb{R}^n)} \equiv 1$ 是完美的概率密度核；
> - 薛定谔核的模长 $|K_t(x)| \equiv (4\pi |t|)^{-n/2}$ **在全空间每一点都完全相等，到无穷远处丝毫不衰减**，因而 $K_t \notin L^1(\mathbb{R}^n)$！那为什么广义 Fresnel 积分 $\int_{\mathbb{R}^n} K_t(x)\,dx = 1$ 依然在振荡意义下成立？因为相位 $\theta(x) = \frac{|x|^2}{4t}$ 的局部空间频率 $\nabla_x \theta(x) = \frac{x}{2t}$ 随 $|x|$ 线性飙升！越往外走，实部 $\cos\!\left(\frac{|x|^2}{4t}\right)$ 与虚部 $\sin\!\left(\frac{|x|^2}{4t}\right)$ 的正负波瓣挤得越密，相邻正半波与负半波的面积以极高精度互相抵消（正如菲涅耳光学衍射环带理论）。
> - 再看高斯波包精确解 (8.28) 揭示的物理图景：初始越狭窄的波包（$\sigma$ 越小，动量不确定度 $\Delta\xi \sim 1/\sigma$ 越大！），在大时间 $|t| \gg \sigma^2$ 下的空间展宽速度 $\sigma(t) \approx \frac{2|t|}{\sigma}$ **反而越迅猛**！与此同时，波包内部自动演化出二次啾频相位 $e^{i\frac{|x|^2}{4t}}$：局部波矢 $\nabla\theta \approx \frac{x}{2t}$ 说明**高频快波已经冲到了波包前锋 $|x|$ 大处，而低频慢波留在了原点附近**——波包就像一场马拉松比赛，发令枪响后快慢选手按配速自然拉开队列！

![图 8.4：复时间平面 Wick 旋转：从高斯热核扩散抹平到 Fresnel 核振荡摊薄](./img/fig_8_4.png)

*图 8.4 连接热扩散与量子色散的复时间桥梁及动力学行为分野。(a) 复右半平面 $\tau = \varepsilon + it$ 上的边界极限（$\varepsilon \downarrow 0^+$）与 $-90^\circ$ 逆向 Wick 旋转将正实轴高斯耗散半群 $e^{\varepsilon\Delta}$ 延拓为虚轴幺正群 $e^{it\Delta}$；(b) $t = 0.5$ 时热核 $\Gamma(x,t)$ 依靠远场指数速降实现可积，而模长恒定为 $(4\pi t)^{-1/2}$ 的 Fresnel 核 $\operatorname{Re} K_t(x)$ 依靠线性加密的二次啾频相位正负抵消实现广义收敛；(c) 面对同一双高斯初值 $|u_0|^2$，热流抹平结构并耗散 $L^2$ 范数，薛定谔流则在严格保持总 $L^2$ 概率面积的同时激发出中央双缝物质波干涉条纹。*

### 8.2.3 核心色散估计与 Riesz–Thorin 插值簇：摊薄而非耗散！

既然自由薛定谔方程严格保守 $L^2$ 总能量 $\|u(t)\|_{L^2} \equiv \|u_0\|_{L^2}$，它的振幅究竟衰减不衰减？答案取决于你用哪把尺子去量！

**定理 8.2（自由薛定谔群的 $L^1 \to L^\infty$ 色散衰减与 Riesz–Thorin 插值簇）** 对任意空间维数 $n \ge 1$ 及任意非零时刻 $t \in \mathbb{R} \setminus \{0\}$：
1. **端点色散上界**：对一切 $u_0 \in L^1(\mathbb{R}^n)$，$e^{it\Delta} u_0$（由稠密延拓定义）属于 $L^\infty(\mathbb{R}^n) \cap C_0(\mathbb{R}^n)$，且满足精确最佳常数不等式：

$$
\|e^{it\Delta} u_0\|_{L^\infty(\mathbb{R}^n)} \le (4\pi |t|)^{-n/2} \|u_0\|_{L^1(\mathbb{R}^n)}.
\tag{8.29}
$$

2. **$L^{p'} \to L^p$ 对偶插值衰减簇**：对任意可积指标 $p \in [2, \infty]$ 及其 Hölder 共轭指标 $p' \in [1, 2]$（满足 $\frac{1}{p} + \frac{1}{p'} = 1$），算子 $e^{it\Delta}$ 将 $L^{p'}(\mathbb{R}^n)$ 连续映入 $L^p(\mathbb{R}^n)$，且满足

$$
\|e^{it\Delta} u_0\|_{L^p(\mathbb{R}^n)} \le (4\pi |t|)^{-n\left(\frac{1}{2} - \frac{1}{p}\right)} \|u_0\|_{L^{p'}(\mathbb{R}^n)}, \qquad \forall t \neq 0.
\tag{8.30}
$$

**【证明几何策略 / 量纲标度直觉】** 为什么局部峰值必须按 $|t|^{-n/2}$ 下降，又如何与 $L^2$ 守恒相容？不妨在心里摆放一块体积为 $V(t) \sim |t|^n$、高度为 $H(t)$ 的矩形薄饼：当波包在 $n$ 维空间中各向同性地以特征速度向外铺开时，支撑体积随时间按 $V(t) \propto |t|^n$ 膨胀。要使 $L^2$ 能量积分 $\int |u|^2\,dx \sim H(t)^2 V(t) \equiv \text{const}$ 永恒不变，波包高度就**必须**按 $H(t) \propto V(t)^{-1/2} \sim |t|^{-n/2}$ 摊薄！代回一般 $L^p$ 范数检验：$\|u(t)\|_{L^p} \sim H(t) V(t)^{1/p} \sim |t|^{-n/2 + n/p} = |t|^{-n(\frac{1}{2}-\frac{1}{p})}$——量纲标度一行便预言了式 (8.30) 的精确幂指数！

**证明** 先取 $u_0 \in \mathcal{S}(\mathbb{R}^n)$。对任意 $x \in \mathbb{R}^n$ 及 $t \neq 0$，直接对命题 8.2 的 Fresnel 积分公式 (8.27) 取绝对值：由于 $|e^{i|x-y|^2/(4t)}| = 1$ 且 $|(4\pi i t)^{-n/2}| = (4\pi |t|)^{-n/2}$，三角不等式一行给出

$$
\big|(e^{it\Delta} u_0)(x)\big| \le (4\pi |t|)^{-n/2} \int_{\mathbb{R}^n} \big|e^{i\frac{|x-y|^2}{4t}}\big|\,|u_0(y)|\,dy = (4\pi |t|)^{-n/2} \|u_0\|_{L^1(\mathbb{R}^n)}.
$$

展开 $|x-y|^2 = |x|^2 - 2x\cdot y + |y|^2$，可将式 (8.27) 改写为 $(e^{it\Delta}u_0)(x) = (4\pi i t)^{-n/2} e^{i\frac{|x|^2}{4t}} \mathcal{F}\!\left(e^{i\frac{|\cdot|^2}{4t}} u_0\right)\!\left(\frac{x}{2t}\right)$；由经典 Riemann–Lebesgue 引理（$L^1$ 函数的傅里叶变换属于无穷远趋于零的连续函数空间 $C_0(\mathbb{R}^n)$），对一般 $u_0 \in L^1(\mathbb{R}^n)$ 按稠密性一致逼近即证得 $e^{it\Delta}u_0 \in C_0(\mathbb{R}^n)$ 及式 (8.29)。（注：取紧支逼近 Dirac $\delta_0$ 的正函数序列可知常数 $(4\pi|t|)^{-n/2}$ 不可改进。）

再证第 2 部分：固定 $t \neq 0$，线性算子 $T = e^{it\Delta}$ 同时在两个端点空间对上有界：
- 端点 $\theta = 0$：由式 (8.21) 幺正性，$\|T\|_{L^2 \to L^2} = 1$；
- 端点 $\theta = 1$：由式 (8.29)，$\|T\|_{L^1 \to L^\infty} \le (4\pi |t|)^{-n/2}$。

对任意 $p \in [2, \infty]$，令插值参数 $\theta = 1 - \frac{2}{p} \in [0, 1]$，则

$$
\frac{1}{p'} = 1 - \frac{1}{p} = \frac{1 - \theta}{2} + \frac{\theta}{1}, \qquad \frac{1}{p} = \frac{1 - \theta}{2} + \frac{\theta}{\infty}.
$$

直接应用调和分析中的 **Riesz–Thorin 复插值定理**，算子范数满足对数凸性上界 $\|T\|_{L^{p'} \to L^p} \le \|T\|_{L^2 \to L^2}^{1-\theta} \|T\|_{L^1 \to L^\infty}^{\theta} \le (4\pi |t|)^{-n\theta/2} = (4\pi |t|)^{-n(\frac{1}{2}-\frac{1}{p})}$，式 (8.30) 得证。 $\blacksquare$

**反例警示（为什么 $p < 2$ 时绝对不可能有 $L^{p'} \to L^p$ 映射？）**：初学者常问：能不能对 $1 \le p < 2$ 也得到 $\|e^{it\Delta}u_0\|_{L^p} \lesssim \|u_0\|_{L^p}$ 甚至 $\|u_0\|_{L^{p'}}$？**绝无可能！** 利用时间完全可逆性，取原点附近光滑紧支非零初值 $\varphi \in C_c^\infty(\mathbb{R}^n)$，令 $u_0 = e^{-it_0\Delta}\varphi$（$t_0 > 0$ 为固定未来时刻）。由于 $\varphi \in \mathcal{S}$，$\hat{u}_0(\xi) = e^{it_0|\xi|^2}\hat{\varphi}(\xi) \in \mathcal{S}$，故 $u_0 \in \mathcal{S}(\mathbb{R}^n) \subset \bigcap_{1 \le q \le \infty} L^q(\mathbb{R}^n)$；但是若把高斯波包在时刻 $t_0$ 反向散焦拉宽 $R \gg 1$ 倍作为初值，在 $t = t_0$ 时刻所有四面八方的波分量会像倒放电影一样**精准向原点汇聚坍缩（时间反演聚焦！）**，使原本弥散在体积 $R^n$ 上微弱宽广的场瞬间浓缩成尖峰，$L^1$ 范数从 $O(R^{n/2})$ 剧烈缩减至 $O(1)$，反向看即从 $t=0$ 到 $t=t_0$ 令 $L^1$ 范数膨胀了 $O(R^{n/2}) \to \infty$ 倍！事实上，Hörmander（1960）严格证明了：**乘子 $e^{-it|\xi|^2}$（$t \neq 0$）在 $L^p(\mathbb{R}^n) \to L^p(\mathbb{R}^n)$ 上有界当且仅当 $p = 2$**！

### 8.2.4 色散带来的意外馈赠：Kato 局部 $1/2$ 阶导数平滑效应

在 `§8.2.1` 中我们刚刚斩钉截铁地指出：对于粗糙初值 $u_0 \in L^2(\mathbb{R}^n) \setminus H^\varepsilon(\mathbb{R}^n)$，由于 $|e^{-it|\xi|^2}| \equiv 1$，在任何时刻 $t \neq 0$ 解的全局 Sobolev 正则性丝毫不会改善，即 $u(\cdot, t) \notin H^\varepsilon(\mathbb{R}^n)$——这似乎表明色散方程像双曲波动方程一样“毫无磨光能力”。

然而在 1980 年代，加藤敏夫（Tosio Kato，针对 KdV 方程）以及 Constantin–Saut、Sjölin 与 Vega（独立针对薛定谔方程）发现了一个颠覆直觉的现象：虽然全局空间积分下光滑性一分未涨，但只要你把目光锁定在**任意有界空间窗口 $B_R \subset \mathbb{R}^n$** 内并对时间平方积分，仅属 $L^2$ 的粗糙初值在几乎每一个时刻 $t$ 竟然自动在局部白赚了**整整半阶空间导数** $u(\cdot, t) \in H^{1/2}_{\text{loc}}(\mathbb{R}^n)$！

**【证明物理策略：高频过客的“穿窗驻留时间”反比律】** 没有热核粘性耗散，这多出来的 $1/2$ 阶导数是从哪儿变出来的？答案就在色散群速度 $\mathbf{v}_g(\xi) = 2\xi$！想象你在原点附近架设一台直径为 $2R$ 的局部高速摄像机窗口 $B_R$。初值 $u_0 \in L^2$ 中既包含低频平缓波，也包含极其粗糙毛刺的高频波（$|\xi| \gg 1$）。如果所有频率跑得一样慢，高频毛刺就会赖在窗口 $B_R$ 里久久不走；但在薛定谔方程中，**波数越高的毛刺跑得越快**（群速度 $|\mathbf{v}_g| = 2|\xi|$）！因此，频率为 $\xi$ 的波包穿过直径 $2R$ 的观测窗所需的**驻留时间（Transit Time）**仅为

$$
\Delta t(\xi) \sim \frac{2R}{|\mathbf{v}_g(\xi)|} = \frac{R}{|\xi|}!
$$

当你对观测窗内的半阶导数能量 $\big||D_x|^{1/2} u\big|^2 \sim |\xi| |\hat{u}_0(\xi)|^2$ 关于全部时间 $t \in \mathbb{R}$ 积分时，每个频率模式有效逗留在窗内的时间权重 $\Delta t(\xi) \sim |\xi|^{-1}$ 恰好把因子 $|\xi|$ 完美约掉：$|\xi| \cdot \Delta t(\xi) \sim |\xi| \cdot |\xi|^{-1} = O(1)$！粗糙毛刺并没有被消灭，它们只是跑得太快，以至于在任何有限地盘里都来不及长时间制造混乱！

在一维情形下，这一物理直觉可以化为一段仅需五行、连空间截断窗都不需要的傅里叶抛物线换元证明：

**定理 8.3（自由薛定谔方程的 Kato 局部 $1/2$ 阶导数平滑定理）** 定义分数阶导数乘子算子 $|D_x|^{1/2}$ 为 $\widehat{|D_x|^{1/2} f}(\xi) := |\xi|^{1/2} \hat{f}(\xi)$。
1. **一维精确迹恒等式与一致平滑界（$n = 1$）**：对任意 $u_0 \in L^2(\mathbb{R})$，自由薛定谔解 $u(x,t) = (e^{it\partial_x^2} u_0)(x)$ 对**每一个**固定空间点 $x \in \mathbb{R}$ 满足

$$
\int_{-\infty}^{\infty} \big|(|D_x|^{1/2} u)(x, t)\big|^2\,dt \le \|u_0\|_{L^2(\mathbb{R})}^2.
\tag{8.31}
$$

特别地，若 $\hat{u}_0$ 仅支在正频半轴 $(0, \infty)$（或负频半轴）上，则对一切 $x \in \mathbb{R}$ 成立精确等式 $\int_{\mathbb{R}} \big|(|D_x|^{1/2}u)(x,t)\big|^2\,dt = \frac{1}{2}\|u_0\|_{L^2(\mathbb{R})}^2$；对任意有界区间 $I \subset \mathbb{R}$，成立 $\int_{\mathbb{R}} \|u(\cdot, t)\|_{\dot{H}^{1/2}(I)}^2\,dt \lesssim |I| \|u_0\|_{L^2(\mathbb{R})}^2$，从而对几乎处处 $t \in \mathbb{R}$ 有 $u(\cdot, t) \in H^{1/2}_{\text{loc}}(\mathbb{R})$！
2. **高维加权局部平滑估计（$n \ge 1$，Constantin–Saut / Sjölin / Vega）**：对任意维数 $n \ge 1$ 及任意衰减幂次 $\delta > \frac{1}{2}$，记日本括号 $\langle x\rangle := (1 + |x|^2)^{1/2}$，则对一切 $u_0 \in L^2(\mathbb{R}^n)$ 成立

$$
\int_{-\infty}^{\infty} \int_{\mathbb{R}^n} \langle x\rangle^{-2\delta} \big|(|D_x|^{1/2} e^{it\Delta} u_0)(x)\big|^2\,dx\,dt \lesssim_{n, \delta} \|u_0\|_{L^2(\mathbb{R}^n)}^2.
\tag{8.32}
$$

**证明** 我们完整给出第 1 部分透明绝伦的证明，并点明第 2 部分的高维正交换子乘子机制。
先取 $u_0 \in \mathcal{S}(\mathbb{R})$，固定任意空间观测点 $x \in \mathbb{R}$。将一维傅里叶逆变换积分拆分为正频 $\xi > 0$ 与负频 $\xi < 0$ 两支，并在两支上分别做**色散抛物线换元 $\omega = \xi^2 \in (0, \infty)$**（此时 $d\omega = 2|\xi|\,d\xi = 2\omega^{1/2}\,d\xi$，故关键雅可比因子 $|\xi|^{1/2}\,d\xi = \frac{1}{2}\omega^{-1/4}\,d\omega$ 恰好吸收半阶导数！）：

$$
\begin{aligned}
(|D_x|^{1/2} u)(x, t) &= \frac{1}{2\pi} \int_0^\infty e^{ix\xi} e^{-it\xi^2} \xi^{1/2}\hat{u}_0(\xi)\,d\xi + \frac{1}{2\pi}\int_{-\infty}^0 e^{ix\xi} e^{-it\xi^2} |\xi|^{1/2}\hat{u}_0(\xi)\,d\xi \\
&= \frac{1}{2\pi} \int_{-\infty}^\infty e^{-it\omega} F_x(\omega)\,d\omega,
\end{aligned}
$$

其中函数 $F_x(\omega)$ 在 $\omega \le 0$ 时取零，在 $\omega > 0$ 时定义为

$$
F_x(\omega) := \frac{1}{2}\omega^{-1/4}\Big( e^{ix\sqrt{\omega}}\,\hat{u}_0(\sqrt{\omega}) + e^{-ix\sqrt{\omega}}\,\hat{u}_0(-\sqrt{\omega}) \Big).
$$

请看：对于固定的 $x$，$(|D_x|^{1/2}u)(x, t)$ 关于时间变量 $t$ **纯粹就是单变量函数 $F_x(\omega)$ 的一维傅里叶逆变换**（在 $t \mapsto -t$ 反射下）！对时间变量 $t \in \mathbb{R}$ 应用一维 Plancherel 恒等式 $\int_{\mathbb{R}} |\mathcal{F}^{-1} F_x(-t)|^2\,dt = \frac{1}{2\pi}\int_{\mathbb{R}} |F_x(\omega)|^2\,d\omega$，结合基本不等式 $|a + b|^2 \le 2(|a|^2 + |b|^2)$，再沿 $\omega = \xi^2$ 换回波数变量（注意 $\omega^{-1/2}\,d\omega = 2\,d\xi$）：

$$
\begin{aligned}
\int_{-\infty}^\infty \big|(|D_x|^{1/2} u)(x,t)\big|^2\,dt &= \frac{1}{2\pi} \int_0^\infty \frac{1}{4}\omega^{-1/2} \Big| e^{ix\sqrt{\omega}}\,\hat{u}_0(\sqrt{\omega}) + e^{-ix\sqrt{\omega}}\,\hat{u}_0(-\sqrt{\omega}) \Big|^2 d\omega \\
&\le \frac{1}{4\pi} \int_0^\infty \omega^{-1/2} \Big( |\hat{u}_0(\sqrt{\omega})|^2 + |\hat{u}_0(-\sqrt{\omega})|^2 \Big)\,d\omega \\
&= \frac{1}{2\pi} \int_0^\infty \Big( |\hat{u}_0(\xi)|^2 + |\hat{u}_0(-\xi)|^2 \Big)\,d\xi = \frac{1}{2\pi}\int_{-\infty}^\infty |\hat{u}_0(\xi)|^2\,d\xi = \|u_0\|_{L^2(\mathbb{R})}^2!
\end{aligned}
$$

由稠密性延拓至全体 $u_0 \in L^2(\mathbb{R})$ 即证式 (8.31)（且当 $\operatorname{supp}\hat{u}_0 \subset (0,\infty)$ 时交叉项恒为零，无需放缩因子 $2$，直接得精确等式 $\frac{1}{2}\|u_0\|_{L^2}^2$）。

对于高维 $n \ge 2$ 的式 (8.32)，由于球面频率参数无法单射化为单一标量 $\omega = |\xi|^2$，现代分析采用**正交换子局部 Virial 乘子法**（这正是第 17 章 `§17.4` Morawetz 单调性恒等式与第 26 章 `§26.4` Hörmander 微局部奇点传播的共同原型）：选取有界径向扩张向量场 $\boldsymbol{\Phi}(x) = \nabla\psi(x)$（其中凸势 $\psi(x)$ 满足 $D^2\psi(x) \gtrsim \langle x\rangle^{-2\delta}$ 有界且一阶导数 $\boldsymbol{\Phi} \in L^\infty$），构造自伴动量局部探针算子 $A = \frac{1}{2i}(\boldsymbol{\Phi}(x)\cdot\nabla + \nabla\cdot\boldsymbol{\Phi}(x))$（若进一步复合算子 $|D_x|^{-1/2}$ 以调节阶数，令 $\widetilde{A} = |D_x|^{-1/2} A |D_x|^{-1/2} \in \mathcal{L}(L^2, L^2)$ 为 $L^2$ 有界算子）。对能量期望 $\frac{d}{dt}\langle \widetilde{A} u(t), u(t)\rangle_{L^2}$ 求导，薛定谔演化给出海森堡运动方程

$$
\frac{d}{dt}\langle \widetilde{A} u, u\rangle_{L^2} = \langle [i\Delta, \widetilde{A}] u, u\rangle_{L^2}.
$$

在微局部主象征层面，拉普拉斯象征 $-|\xi|^2$ 与探针象征 $|\xi|^{-1}\boldsymbol{\Phi}(x)\cdot\xi$ 的泊松括号主项恰好是正定二次型 $2|\xi|^{-1} \xi \cdot D^2\psi(x)\xi \gtrsim \langle x\rangle^{-2\delta}|\xi|$！对 $t \in [-T, T]$ 积分后，左端边界项 $\big|\langle \widetilde{A}u(\pm T), u(\pm T)\rangle\big| \le \|\widetilde{A}\|_{\mathcal{L}(L^2)} \|u_0\|_{L^2}^2$ 一致受初始 $L^2$ 能量控制，右端正交换子主项则直接压住时空半阶导数积分（式 (8.32)）。 $\blacksquare$

![图 8.5：Riesz–Thorin 色散插值三角形与 Kato 局部 1/2 阶平滑效应的穿窗驻留几何](./img/fig_8_5.png)

*图 8.5：自由薛定谔演化的对偶可积插值几何与 Kato 局部平滑物理机制。(a) Riesz–Thorin 插值在幺正守恒顶点 $(1/2, 1/2)$ 与极端摊薄顶点 $(1, 0)$ 之间架起连续色散估计桥；(b) 由于群速度正比于波数 $|\mathbf{v}_g| = 2|\xi|$，粗糙高频波包穿过有界窗口 $B_R$ 的驻留时间与 $|\xi|$ 成反比，使局部时间平方积分自动抵消半阶导数权重，实现无耗散系统的局部 $1/2$ 阶正则性提升。*

---

## 8.3 稳相法（Method of Stationary Phase）的几何灵魂：曲率决定衰减

### 8.3.1 当精确高斯核不复存在：一般色散波的大时间渐近之问

在 `§8.2` 中，我们之所以能一行写出自由薛定谔方程的基本解 $K_t(x) = (4\pi it)^{-n/2} e^{i|x|^2/(4t)}$ 并轻松导出 $t^{-n/2}$ 色散衰减，似乎仰仗了一个极其特殊的代数巧合——二次相位 $e^{-it|\xi|^2}$ 的傅里叶逆变换恰好是可精确配方的 Fresnel 高斯积分。

一旦跨入更广阔的物理世界——面对深水重力波 $\omega(\xi) = \sqrt{g|\xi|}$、相对论 Klein–Gordon 物质波 $\omega(\xi) = \sqrt{|\xi|^2 + m^2}$、铁磁自旋波或晶格声子色散 $\omega(\xi) = 2\sin(\xi/2)$——通解只能写成一般傅里叶振荡积分：

$$
u(x, t) = \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} e^{i(x \cdot \xi - t\omega(\xi))} \hat{u}_0(\xi)\,d\xi = \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} e^{it\Phi(\xi; v)} \hat{u}_0(\xi)\,d\xi,
\tag{8.33}
$$

其中我们引入观测射线速度向量 $v := \frac{x}{t} \in \mathbb{R}^n$，并将时空联合相位改写为单参数快速振荡形式：

$$
\Phi(\xi; v) := v \cdot \xi - \omega(\xi), \qquad t \to +\infty.
\tag{8.34}
$$

对于超越代数函数 $\omega(\xi)$，式 (8.33) 根本不存在初等解析原函数！然而开尔文勋爵（1887）与庞加莱（Henri Poincaré）洞察到一个支配一切高频波动现象的普适原理——**稳相原理（Principle of Stationary Phase）**：当大参数 $t \to +\infty$ 时，$e^{it\Phi(\xi; v)}$ 在频率空间绝大多数区域以周期 $O(t^{-1})$ 疯狂正负振荡，光滑振幅 $\hat{u}_0(\xi)$ 在相邻正半波与负半波上的取值几乎相等，导致积分以超多项式精度正负湮灭；**唯独在相位停止变化的临界驻点（Stationary Point）**

$$
\nabla_\xi \Phi(\xi_*; v) = 0 \iff \nabla_\xi \omega(\xi_*) = \frac{x}{t} = v
\tag{8.35}
$$

的小邻域内，振荡骤然放缓、同相相长干涉得以幸存！

请品味式 (8.35) 令人拍案叫绝的物理图像：站在远方位置 $x$、于漫长等待时间 $t$ 之后抬头观测的实验家，看到的不再是一锅混杂所有波长的乱粥，而是**唯独挑选出群速度 $\mathbf{v}_g(\xi_*) = \nabla_\xi \omega(\xi_*)$ 恰好等于行程比 $x/t$ 的那一束特定波长 $\xi_*$**！空间与时间本身充当了一台天然的棱镜分光计，将混叠在初值 $\hat{u}_0(\xi)$ 里的不同频率分量按群速度大小精准投递到各自专属的时空射线 $x = \mathbf{v}_g(\xi_*) t$ 上。

### 8.3.2 非稳相超多项式湮灭与非退化稳相主定理

我们先用微分算子分部积分严格证明“非驻点处一片死寂”：

**引理 8.1（非稳相快速抵消引理，Non-Stationary Phase Lemma）** 设紧支光滑振幅 $a \in C_c^\infty(\mathbb{R}^n)$，实值相位函数 $\phi \in C^\infty(U)$（其中开集 $U \supset \operatorname{supp} a$）在支集上处处无驻点：

$$
\inf_{\xi \in \operatorname{supp} a} |\nabla_\xi \phi(\xi)| = c_0 > 0.
$$

则对任意正整数 $N \in \mathbb{N}$，振荡积分 $I(t) := \int_{\mathbb{R}^n} e^{it\phi(\xi)} a(\xi)\,d\xi$ 满足超多项式速降界：

$$
|I(t)| \le C_N |t|^{-N}, \qquad \forall |t| \ge 1,
\tag{8.36}
$$

其中常数 $C_N$ 仅依赖 $N, n, c_0, |\operatorname{supp}a|$ 以及 $\phi$ 在 $\operatorname{supp}a$ 上的前 $N+1$ 阶导数上界与 $a$ 的前 $N$ 阶导数上界。

**证明** 既然在 $\operatorname{supp}a$ 上 $|\nabla_\xi\phi|^2 \ge c_0^2 > 0$，我们可以利用梯度向量场本身构造一阶线性微分算子

$$
L := \frac{1}{i|\nabla_\xi \phi(\xi)|^2} \nabla_\xi \phi(\xi) \cdot \nabla_\xi, \qquad \text{使得 } L\big(e^{it\phi(\xi)}\big) = t\, e^{it\phi(\xi)} \implies e^{it\phi(\xi)} = \frac{1}{t} L\big(e^{it\phi(\xi)}\big).
\tag{8.37}
$$

记 $L$ 在分部积分下的形式转置算子为 $L^{\mathsf{T}}$，即对任意光滑紧支函数 $f$ 有 $L^{\mathsf{T}} f(\xi) = i \nabla_\xi \cdot \left(\frac{\nabla_\xi\phi(\xi)}{|\nabla_\xi\phi(\xi)|^2} f(\xi)\right)$。由于 $a$ 紧支于 $U$ 内，边界项恒为零，连续分部积分 $N$ 次立得

$$
I(t) = \frac{1}{t^N} \int_{\mathbb{R}^n} L^N\big(e^{it\phi(\xi)}\big)\, a(\xi)\,d\xi = \frac{1}{t^N} \int_{\mathbb{R}^n} e^{it\phi(\xi)} (L^{\mathsf{T}})^N a(\xi)\,d\xi.
$$

两边取绝对值，因 $|e^{it\phi(\xi)}| = 1$ 且 $(L^{\mathsf{T}})^N a$ 仅涉及 $\phi$ 至多 $N+1$ 阶导数、$a$ 至多 $N$ 阶导数以及分母 $|\nabla_\xi\phi|^{2N} \ge c_0^{2N}$，即得 $|I(t)| \le |t|^{-N} \|(L^{\mathsf{T}})^N a\|_{L^1}$，证毕。 $\blacksquare$

现在转入真正产生主导波场的驻点邻域。为什么只要色散曲面曲率非退化（$\det D_\xi^2 \omega(\xi_*) \neq 0$），$n$ 维色散波的振幅就**必然**按 $t^{-n/2}$ 衰减，且前因子恰好反比于 $|\det D_\xi^2 \omega(\xi_*)|^{1/2}$？在动用分析工具之前，让我们先给出一个一眼看穿本质的**纯微分几何光线管能量守恒推导**！

> **【证明几何策略：群速度高斯映射的雅可比体积膨胀 = 色散曲率！】**
> 考察频率空间中以驻点 $\xi_*$ 为中心的一块无穷小波矢立方体 $d\xi$。根据 Plancherel 定理，这块频率元携带的守恒波能量等于 $\frac{1}{(2\pi)^n} |\hat{u}_0(\xi_*)|^2\,d\xi$。
> 经过漫长时间 $t \gg 1$ 后，这簇波矢各按自己的群速度向外奔跑，落入物理空间点 $x(\xi) = t\,\mathbf{v}_g(\xi) = t\,\nabla_\xi \omega(\xi)$ 周围的一块空间体积元 $dx$ 内！计算映射 $\xi \mapsto x = t\,\nabla_\xi \omega(\xi)$ 的雅可比体积拉伸比：
> $$dx = \left|\det \frac{\partial x}{\partial \xi}(\xi_*)\right| d\xi = t^n \big|\det D_\xi \mathbf{v}_g(\xi_*)\big|\,d\xi = t^n \big|\det D_\xi^2 \omega(\xi_*)\big|\,d\xi!$$
> 令物理体积元内的波能量 $|u(x,t)|^2\,dx$ 等于初始频率元携带的能量 $\frac{1}{(2\pi)^n}|\hat{u}_0(\xi_*)|^2\,d\xi$，两边约去 $d\xi$ 并开平方：
> $$|u(x,t)|^2 \cdot t^n \big|\det D_\xi^2 \omega(\xi_*)\big| \approx \frac{1}{(2\pi)^n}|\hat{u}_0(\xi_*)|^2 \implies |u(x,t)| \approx (2\pi t)^{-n/2} \big|\det D_\xi^2 \omega(\xi_*)\big|^{-1/2} |\hat{u}_0(\xi_*)|!$$
> **真相大白！** 所谓的“色散衰减”，几何上不多不少正是频率空间到速度空间的梯度映射（等价于色散超曲面 $\Sigma_\omega$ 的高斯法映射）对体积元的雅可比拉伸！曲率 $|\det D_\xi^2 \omega|$ 越大，相邻频率的群速度张角越开，同一束能量被泼洒到的空间地盘 $dx$ 越大，局部振幅就越微弱；反之，一旦高斯曲率退化为零（$\det D_\xi^2 \omega(\xi_*) = 0$），无穷多条频率射线挤压折叠到同一处空间体积，雅可比行列式归零，能量就会堆积爆发出异常明亮的**焦散波脊（Caustics）**！

下面我们将这一几何洞察升华为带精确复相位（Maslov 指标相位）与余项阶估计的严格定理：

**定理 8.4（高维非退化稳相定理与色散波大时间渐近轮廓）**
1. **局部非退化稳相展开**：设 $a \in C_c^\infty(\mathbb{R}^n)$，实相位 $\phi \in C^\infty(\mathbb{R}^n)$ 在 $\operatorname{supp} a$ 内有**唯一**驻点 $\xi_*$（即 $\nabla_\xi\phi(\xi_*) = 0$），且该点处 Hessian 矩阵非奇异：$\det D_\xi^2 \phi(\xi_*) \neq 0$。记 $\operatorname{sgn} D_\xi^2 \phi(\xi_*) := n_+ - n_-$ 为对称矩阵 $D_\xi^2 \phi(\xi_*)$ 的惯性号差（正特征值个数减去负特征值个数）。则当 $t \to +\infty$ 时成立渐近公式：

$$
\int_{\mathbb{R}^n} e^{it\phi(\xi)} a(\xi)\,d\xi = (2\pi)^{n/2} t^{-n/2} \big|\det D_\xi^2 \phi(\xi_*)\big|^{-1/2} e^{it\phi(\xi_*) + i\frac{\pi}{4}\operatorname{sgn} D_\xi^2 \phi(\xi_*)} a(\xi_*) + O\big(t^{-n/2 - 1}\big).
\tag{8.38}
$$

2. **色散方程的大时间远场渐近轮廓**：将其应用于一般色散波（式 (8.33)，其中 $\Phi(\xi; v) = \frac{x}{t}\cdot\xi - \omega(\xi)$，故 $D_\xi^2 \Phi(\xi_*) = -D_\xi^2 \omega(\xi_*)$）。若对给定射线速度 $v = x/t$，方程 $\nabla_\xi \omega(\xi) = v$ 在 $\operatorname{supp}\hat{u}_0$ 内存在唯一解 $\xi_* = \xi_*(v)$ 且 $\det D_\xi^2 \omega(\xi_*) \neq 0$，则当 $t \to +\infty$ 时：

$$
u(x, t) = (2\pi t)^{-n/2} \big|\det D_\xi^2 \omega(\xi_*)\big|^{-1/2} e^{i(x\cdot\xi_* - t\omega(\xi_*)) - i\frac{\pi}{4}\operatorname{sgn} D_\xi^2 \omega(\xi_*)}\, \hat{u}_0(\xi_*) + O\big(t^{-n/2 - 1}\big).
\tag{8.39}
$$

**证明** 利用单位分解将积分拆为驻点 $\xi_*$ 的充分小开球邻域 $B_\delta(\xi_*)$ 与外部无驻点区：由引理 8.1，外部积分对一切 $N$ 为 $O(t^{-N})$，完全淹没在 $O(t^{-n/2-1})$ 余项中，故不妨设 $\operatorname{supp} a \subset B_\delta(\xi_*)$。

在 $B_\delta(\xi_*)$ 内应用微分拓扑中的 **Morse 引理（光滑二次标准型化简定理）**：既然 $\nabla_\xi \phi(\xi_*) = 0$ 且对称矩阵 $H := D_\xi^2 \phi(\xi_*)$ 可逆，存在从 $B_\delta(\xi_*)$ 到原点某邻域 $V \subset \mathbb{R}^n$ 的光滑微分同胚 $\eta = \Psi(\xi)$，满足 $\Psi(\xi_*) = 0$、原点处雅可比矩阵 $D\Psi(\xi_*) = I_n$（故 $|\det D\Psi^{-1}(0)| = 1$），且将弯曲相位精确拉直为纯二次型：

$$
\phi\big(\Psi^{-1}(\eta)\big) = \phi(\xi_*) + \frac{1}{2}\eta \cdot H \eta, \qquad \forall \eta \in V.
\tag{8.40}
$$

（注：Morse 引理仅凭泰勒积分余项 $\phi(\xi) - \phi(\xi_*) = \frac{1}{2}(\xi-\xi_*)\cdot Q(\xi)(\xi-\xi_*)$ 配对称矩阵平方根逆映射即可初等构造。）将变量替换为 $\eta = \Psi(\xi)$，记新光滑紧支振幅为 $\tilde{a}(\eta) := a(\Psi^{-1}(\eta)) |\det D\Psi^{-1}(\eta)| \in C_c^\infty(V)$（注意 $\tilde{a}(0) = a(\xi_*)$），则原积分精确化归为二次 Fresnel 积分：

$$
\int_{\mathbb{R}^n} e^{it\phi(\xi)} a(\xi)\,d\xi = e^{it\phi(\xi_*)} \int_{\mathbb{R}^n} e^{i\frac{t}{2}\eta \cdot H \eta}\, \tilde{a}(\eta)\,d\eta.
$$

用正交矩阵将实对称可逆矩阵 $H$ 对角化为 $\operatorname{diag}(\mu_1, \dots, \mu_n)$（其中 $\prod_{j=1}^n |\mu_j| = |\det H|$，$\sum_{j=1}^n \operatorname{sgn}\mu_j = \operatorname{sgn} H$）。模仿命题 8.2 对一维 Fresnel 积分 $\int_{\mathbb{R}} e^{i\frac{t}{2}\mu_j \eta_j^2} e^{-i\eta_j \zeta_j}\,d\eta_j = \left(\frac{2\pi}{t|\mu_j|}\right)^{1/2} e^{i\frac{\pi}{4}\operatorname{sgn}\mu_j} e^{-i\frac{\zeta_j^2}{2t\mu_j}}$ 连乘 $n$ 次，由 Plancherel 对偶恒等式 $\int \overline{\hat{g}}\,\hat{h} = (2\pi)^n \int \bar{g}\,h$（对 $\varepsilon \downarrow 0^+$ 正则化极限）立得精确频率对偶表示：

$$
\int_{\mathbb{R}^n} e^{i\frac{t}{2}\eta \cdot H \eta}\, \tilde{a}(\eta)\,d\eta = (2\pi)^{n/2} t^{-n/2} |\det H|^{-1/2} e^{i\frac{\pi}{4}\operatorname{sgn} H} \cdot \frac{1}{(2\pi)^n} \int_{\mathbb{R}^n} e^{-i\frac{\zeta \cdot H^{-1}\zeta}{2t}} \widehat{\tilde{a}}(\zeta)\,d\zeta.
$$

最后观察右端关于对偶变量 $\zeta$ 的积分：利用基本泰勒界 $\big|e^{-i\frac{\zeta\cdot H^{-1}\zeta}{2t}} - 1\big| \le \frac{|\zeta\cdot H^{-1}\zeta|}{2t} \le \frac{\|H^{-1}\||\zeta|^2}{2t}$ 以及傅里叶逆变换在原点取值公式 $\frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} \widehat{\tilde{a}}(\zeta)\,d\zeta = \tilde{a}(0) = a(\xi_*)$，因 $\tilde{a} \in C_c^\infty$ 保证 $|\zeta|^2 \widehat{\tilde{a}}(\zeta) \in L^1(\mathbb{R}^n_\zeta)$，立即将上式右端展开为 $a(\xi_*) + O(t^{-1})$！乘以前面的 $t^{-n/2}$ 因子即证得式 (8.38)；将 $\phi(\xi) = \frac{x}{t}\cdot\xi - \omega(\xi)$（故 $H = -D_\xi^2\omega(\xi_*)$，$\operatorname{sgn} H = -\operatorname{sgn} D_\xi^2\omega(\xi_*)$）连同系数 $(2\pi)^{-n}$ 代入，即得式 (8.39)。 $\blacksquare$

> **【物理洞察：超冷原子“飞行时间（Time-of-Flight）”动量显微镜】**
> 让我们把自由薛定谔方程 $\omega(\xi) = |\xi|^2$ 代入定理 8.4 的公式 (8.39) 做一次现场核验：驻点 $\nabla_\xi(|\xi|^2) = 2\xi_* = \frac{x}{t} \implies \xi_* = \frac{x}{2t}$；行列式 $|\det(2I_n)| = 2^n$，号差 $\operatorname{sgn}(2I_n) = +n$，驻点相位 $x\cdot\frac{x}{2t} - t\frac{|x|^2}{4t^2} = \frac{|x|^2}{4t}$。式 (8.39) 瞬间化为：
> $$u(x, t) = (4\pi i t)^{-n/2} e^{i\frac{|x|^2}{4t}}\, \hat{u}_0\!\left(\frac{x}{2t}\right) + O\big(t^{-n/2 - 1}\big)! \tag{8.41}$$
> 这不仅是数学渐近公式，它更是斩获 2001 年诺贝尔物理学奖的**玻色-爱因斯坦凝聚态（BEC）吸收成像实验**的核心测量原理！在绝对零度附近束缚于微米级磁光阱中的原子云太小，光学镜头根本看不清其内部动量分布；实验物理学家的做法是**突然关掉磁光阱势场**，让物质波在真空中按自由薛定谔方程膨胀几十毫秒（大时间 $t$），再打一束激光拍下原子空间密度分布 $|u(x,t)|^2 \approx (4\pi t)^{-n} \big|\hat{u}_0\!\left(\frac{x}{2t}\right)\big|^2$——色散演化自动把看不见的微观傅里叶动量谱 $\hat{u}_0(\xi)$ 原原本本地放大投影成了肉眼可见的宏观空间照片！

### 8.3.3 当曲率退化为零：折叠焦散、Airy 过渡律与海洋涌浪前锋

如果定理 8.4 中的非退化条件崩溃——即在某个特殊波矢 $\xi_*$ 处色散曲面的高斯曲率归零 $\det D_\xi^2 \omega(\xi_*) = 0$，会发生什么？式 (8.39) 分母中的 $|\det D_\xi^2 \omega(\xi_*)|^{-1/2}$ 趋向无穷大，宣告 $t^{-n/2}$ 衰减律彻底失效！

从驻点积分窗口的几何宽度看，原因一清二楚：在一维非退化情形 $\phi''(\xi_*) \neq 0$ 下，相位偏离不超过 $O(1)$ 弧度的同相干涉区间满足 $t |\phi''(\xi_*)| (\Delta\xi)^2 \lesssim 1 \implies \Delta\xi \sim t^{-1/2}$；而一旦二阶导数退化为零 $\phi''(\xi_*) = 0$ 但三阶导数非零 $\phi'''(\xi_*) \neq 0$（色散曲线的**拐点 Inflection Point**，即几何光学与突变理论中最基本的 **Whitney 折叠焦散 Fold Caustic**），同相窗口判据变为

$$
t |\phi'''(\xi_*)| (\Delta\xi)^3 \lesssim 1 \implies \Delta\xi \sim t^{-1/3} \gg t^{-1/2}!
$$

更宽的同相频率窗口意味着多得多的平面波在时空射线 $x = \omega'(\xi_*) t$ 上紧密抱团、拒绝离散，从而激发出比周围普通色散区高出 $t^{1/6}$ 倍的明亮波峰前锋！

**命题 8.3（一维折叠退化驻点与 Airy $t^{-1/3}$ 焦散修正律）** 设一维色散关系 $\omega \in C^\infty(\mathbb{R})$ 在拐点波数 $\xi_*$ 处满足 $\omega''(\xi_*) = 0$ 且 $\omega'''(\xi_*) \neq 0$（从而群速度 $v_g(\xi) = \omega'(\xi)$ 在 $\xi_*$ 处取得局部极值 $v_* := \omega'(\xi_*)$）。
1. **焦散射线上的反常慢衰减**：沿临界极值群速度射线 $x = v_* t$，相位 $\Phi(\xi; v_*)$ 在 $\xi_*$ 处发生三阶接触退化，振幅以反常幂律 **$t^{-1/3}$** 缓慢衰减：

$$
u(v_* t, t) = \left(\frac{2}{t|\omega'''(\xi_*)|}\right)^{1/3} \operatorname{Ai}(0)\, e^{it(v_* \xi_* - \omega(\xi_*))} \hat{u}_0(\xi_*) + O\big(t^{-2/3}\big),
\tag{8.42}
$$

其中 $\operatorname{Ai}(0) = \frac{1}{2\pi}\int_{-\infty}^\infty \cos(\eta^3/3)\,d\eta = \frac{1}{3^{2/3}\Gamma(2/3)} \approx 0.35503$。（更一般地，Van der Corput 引理指出：若相位在驻点处的首个非零导数阶数为 $m \ge 2$，则积分衰减率为 $t^{-1/m}$！）
2. **跨焦散锋面的一致 Airy 过渡轮廓**：在临界射线 $x = v_* t$ 附近尺度为 $O(t^{1/3})$ 的过渡层内，波场呈现经典的“阴影侧指数寂静—焦散脊高耸主峰—照明侧双波拍频振荡”非对称轮廓：

$$
u(x, t) \sim \left(\frac{2}{t|\omega'''(\xi_*)|}\right)^{1/3} \operatorname{Ai}\!\left( \operatorname{sgn}\big(-\omega'''(\xi_*)\big) \frac{x - v_* t}{\big(\frac{1}{2}t|\omega'''(\xi_*)|\big)^{1/3}} \right) e^{i(x\xi_* - t\omega(\xi_*))} \hat{u}_0(\xi_*).
\tag{8.43}
$$

**证明骨架** 在 $\xi_*$ 附近将 $x\xi - t\omega(\xi)$ 按 $\xi - \xi_*$ 展开至三阶项：$x\xi_* - t\omega(\xi_*) + (x - v_* t)(\xi - \xi_*) - \frac{t}{6}\omega'''(\xi_*)(\xi - \xi_*)^3 + O(t(\xi-\xi_*)^4)$。做标度换元 $\eta = \operatorname{sgn}(-\omega'''(\xi_*)) \left(\frac{t|\omega'''(\xi_*)|}{2}\right)^{1/3}(\xi - \xi_*)$，三次项精确归一化为 $+\frac{1}{3}\eta^3$，一次项化为无量纲偏离坐标 $Z \cdot \eta$，除以 $2\pi$ 后主项积分 $\frac{1}{2\pi}\int_{\mathbb{R}} e^{i(Z\eta + \eta^3/3)}\,d\eta$ 恰为下面 `§8.4` 即将深入研究的 Airy 函数 $\operatorname{Ai}(Z)$，在 $x = v_* t$（即 $Z = 0$）处取值即得式 (8.42)（余项利用四阶项在 $|\eta| \lesssim t^{\delta}$ 内的尺度 $t \cdot (t^{-1/3})^4 = t^{-1/3}$ 估计给出 $O(t^{-2/3})$）。 $\blacksquare$

大自然中随处可见命题 8.3 的壮丽杰作：
- 在 `§8.1` 的重力-毛细水波色散曲线（式 (8.6)）中，长重力波段群速度随波数递减，短毛细波段群速度随波数递增，两者交界处（水面上波长 $\lambda_* \approx 4.4\,\text{cm}$）必然存在一个**最小群速度极值点 $\omega''(k_*) = 0$**（拐点），水滴落入静水时最慢的滞后波环恰好是一道异常清晰的 Airy 焦散环；
- 在定理 8.1 的开尔文船尾波中，两条 $\pm 19.47^\circ$ 边界射线正是横波驻点与散波驻点合并湮灭的折叠焦散线（沿尾迹距离 $|x|$ 按 $|x|^{-1/3}$ 衰减，远亮于扇区内部按 $|x|^{-1/2}$ 衰减的普通波纹！）；
- 雨后天际的 **$42^\circ$ 彩虹与内侧附属虹（Supernumerary Arcs）**，同样是阳光经球形雨滴一次内反射后偏向角取得极值（曲率退化折叠焦散）所激发的巨幅光学 Airy 条纹（事实上，乔治·艾里爵士 Sir George Biddell Airy 1838 年正是为了解释彩虹附属虹而首次引入了 $\operatorname{Ai}$ 函数！）。

![图 8.6：稳相法的曲率机制与退化驻点处的 Airy 焦散条纹涌现](./img/fig_8_6.png)

*图 8.6：稳相法的曲率裁剪机制与三阶拐点退化处的 Airy 焦散过渡。(a) 在非退化驻点 $\xi_*$ 处，色散曲率 $|\omega''(\xi_*)|$ 决定二次相位抛物线开口胖瘦，将有效积分锁死在 $\Delta\xi \sim t^{-1/2}$ 窗口内；(b) 当曲率归零（$\omega''(\xi_*)=0,\ \omega'''(\xi_*)\neq 0$）时，窗口扩张为 $t^{-1/3}$，空间波形呈现从阴影区指数寂静跨过焦散亮脊进入双波干涉附属条纹的普适 Airy 轮廓。*

---

## 8.4 线性色散波的奇异宝藏：Airy 自加速波包与 Talbot 量子地毯效应

学完前三节，读者心中很容易建立起一套看似无懈可击的“线性色散波常识”：在无外势自由空间中，薛定谔波包一定沿着直线匀速移动并不断展宽变矮；而在有界容器里，粗糙波包散开反弹后只会杂乱无章地混叠在一起。

本节将用两个石破天惊的精确数学定理彻底击碎这两种刻板印象，展示最纯粹的常系数线性色散算子内部竟暗藏着堪比魔术的几何与数论奇观！

### 8.4.1 无外力自发沿抛物线加速转弯的 Berry–Balazs Airy 波包

让我们先正式认识上一节焦散过渡层中登场的 **Airy 函数**。考察全直线上一维线性三阶色散方程（线性化 KdV 方程）的基本解初值问题：

$$
\partial_t v + \partial_x^3 v = 0, \qquad v(x, 0) = \delta_0(x), \qquad (x, t) \in \mathbb{R} \times (0, \infty).
\tag{8.44}
$$

取空间傅里叶变换：因 $\mathcal{F}(\partial_x^3 v)(\xi) = (i\xi)^3 \hat{v}(\xi) = -i\xi^3 \hat{v}(\xi)$ 且 $\widehat{\delta_0}(\xi) \equiv 1$，故 $\partial_t \hat{v} = i\xi^3 \hat{v} \implies \hat{v}(\xi, t) = e^{it\xi^3}$。在逆变换积分中作自相似标度换元 $\eta = (3t)^{1/3}\xi$（保持方程不变且守恒总积分 $\int_{\mathbb{R}} v\,dx = 1$ 的唯一标度！），立即得到自相似基本解：

$$
E(x, t) = \frac{1}{2\pi} \int_{-\infty}^\infty e^{i(x\xi + t\xi^3)}\,d\xi = (3t)^{-1/3} \operatorname{Ai}\!\left(\frac{x}{(3t)^{1/3}}\right),
\tag{8.45}
$$

其中振荡积分（在广义函数意义下或将积分路径两端向复平面扇区 $\arg\eta \in (\frac{\pi}{6}, \frac{\pi}{3}) \cup (\frac{2\pi}{3}, \frac{5\pi}{6})$ 微折后绝对收敛）定义为：

$$
\operatorname{Ai}(z) := \frac{1}{2\pi} \int_{-\infty}^\infty \exp\!\left(i\left(z\eta + \frac{1}{3}\eta^3\right)\right) d\eta, \qquad z \in \mathbb{R}.
\tag{8.46}
$$

对积分号下求导两次，注意到 $(\partial_z^2 - z) e^{i(z\eta + \eta^3/3)} = -(\eta^2 + z) e^{i(z\eta + \eta^3/3)} = i\frac{d}{d\eta}\!\left(e^{i(z\eta + \eta^3/3)}\right)$ 为全导数，立知 $\operatorname{Ai}(z)$ 是整函数且严格满足二阶常微分 **Airy 方程**：

$$
\operatorname{Ai}''(z) - z\,\operatorname{Ai}(z) = 0, \qquad \widehat{\operatorname{Ai}}(\xi) = e^{i\frac{1}{3}\xi^3}.
\tag{8.47}
$$

套用 `§8.3` 的稳相分析审视相位 $\phi(\eta) = z\eta + \frac{1}{3}\eta^3$（驻点方程 $\eta^2 = -z$）：
- 当 $z \to +\infty$ 时，无实驻点（复鞍点位于纯虚轴 $\eta = +i\sqrt{z}$），最速下降法给出超指数倏逝尾 $\operatorname{Ai}(z) \sim \frac{1}{2\sqrt{\pi} z^{1/4}} e^{-\frac{2}{3}z^{3/2}}$；
- 当 $z \to -\infty$ 时，冒出对称双实驻点 $\eta_\pm = \pm\sqrt{|z|}$（曲率 $|\phi''(\eta_\pm)| = 2\sqrt{|z|}$），定理 8.4 两项叠加给出代数慢衰减啾频振荡尾：

$$
\operatorname{Ai}(-|z|) = \frac{1}{\sqrt{\pi}\,|z|^{1/4}} \sin\!\left(\frac{2}{3}|z|^{3/2} + \frac{\pi}{4}\right) + O\big(|z|^{-7/4}\big), \qquad |z| \to +\infty.
\tag{8.48}
$$

1979 年，迈克尔·贝里（Michael Berry）与南多尔·巴拉兹（Nándor Balazs）在《美国物理学杂志》上发表了一篇短短四页却震惊量子力学界的论文：如果把与**三阶色散**绑定的 Airy 函数 $\operatorname{Ai}(x)$，直接拿来当作**二阶色散**自由一维薛定谔方程 $i\partial_t u + \partial_x^2 u = 0$（空间处处真空，外力势场 $V(x) \equiv 0$！）的初始物质波函数，会发生什么？

借助式 (8.47) 中美妙绝伦的立方相位傅里叶变换 $\widehat{\operatorname{Ai}}(\xi) = e^{i\frac{1}{3}\xi^3}$，我们只需**三行初等立方配方**便能见证奇迹！

**命题 8.4（无衍射自加速 Berry–Balazs Airy 波包及其有限能量截断解）** 考察全直线无外势自由薛定谔方程 $i\partial_t u + \partial_x^2 u = 0$（$(x,t) \in \mathbb{R}\times\mathbb{R}$）：
1. **理想无衍射抛物自加速解**：对任意标度参数 $B > 0$，初值 $u_0(x) = \operatorname{Ai}(Bx)$ 生成全局光滑精确解：

$$
u_B(x, t) = \operatorname{Ai}\!\big(B(x - B^3 t^2)\big)\, \exp\!\left(i B^2 t\left(B x - \frac{2}{3}B^3 t^2\right)\right).
\tag{8.49}
$$

其概率密度 $|u_B(x,t)|^2 = \big|\operatorname{Ai}(B(x - B^3 t^2))\big|^2$ 在全部时间 $t \in \mathbb{R}$ 内**保持波形丝毫不展宽（完全免疫色散摊薄！）**，且全部波瓣在毫无外力的真空中沿着抛物线轨道 $x(t) = B^3 t^2 + x_0$ 以恒定加速度 $a = 2B^3 > 0$ 自发向右转弯加速！
2. **有限能量指数截断 Airy 光束（Siviloglou–Christodoulides, 2007）**：由于式 (8.48) 表明 $|\operatorname{Ai}(-|z|)|^2 \sim \frac{1}{\pi |z|^{1/2}}$ 在 $z \to -\infty$ 处不可积（$\operatorname{Ai} \notin L^2(\mathbb{R})$），引入正实数阻尼孔径因子 $\varepsilon > 0$ 构造速降有限能量初值 $u_0^\varepsilon(x) := \operatorname{Ai}(x)\,e^{\varepsilon x} \in \mathcal{S}(\mathbb{R}) \subset L^1(\mathbb{R})\cap L^2(\mathbb{R})$（为清晰起见取 $B = 1$）。则其唯一 $L^2$ 幺正演化解具有封闭解析表达式：

$$
u^\varepsilon(x, t) = \operatorname{Ai}\!\big(x - t^2 + 2i\varepsilon t\big)\, \exp\!\big(\varepsilon(x - 2t^2)\big)\, \exp\!\left(i\left(t x - \frac{2}{3}t^3 + \varepsilon^2 t\right)\right).
\tag{8.50}
$$

在准无衍射有效区间 $|t| \ll \varepsilon^{-1/2}$ 内，式 (8.50) 的主亮峰依然紧贴抛物线 $x = t^2$ 自加速弯曲且几乎不展宽；然而其全局量子力学质心与平均动量满足严格的**静止守恒律**：

$$
\langle D_x \rangle(t) \equiv 0, \qquad \langle x \rangle(t) := \frac{\int_{\mathbb{R}} x\,|u^\varepsilon(x,t)|^2\,dx}{\int_{\mathbb{R}} |u^\varepsilon(x,t)|^2\,dx} \equiv \langle x \rangle(0), \qquad \forall t \in \mathbb{R}!
\tag{8.51}
$$

**证明** 先证 $B = 1$ 时的式 (8.49)（一般 $B > 0$ 由抛物标度变换 $u_B(x,t) = u_1(Bx, B^2 t)$ 立即得出）。当 $u_0(x) = \operatorname{Ai}(x)$ 时，在缓增分布 $\mathcal{S}'(\mathbb{R})$ 中有 $\hat{u}(\xi, t) = e^{-it\xi^2} \widehat{\operatorname{Ai}}(\xi) = \exp\!\left(i\left(\frac{1}{3}\xi^3 - t\xi^2\right)\right)$。在指数上实施**三次完全立方配方**消去二次色散项 $-t\xi^2$：

$$
\frac{1}{3}\xi^3 - t\xi^2 = \frac{1}{3}(\xi - t)^3 - t^2 \xi + \frac{1}{3}t^3.
$$

代回傅里叶逆变换并作平移换元 $\eta = \xi - t$（即 $\xi = \eta + t$）：

$$
\begin{aligned}
u_1(x, t) &= \frac{1}{2\pi} \int_{-\infty}^\infty \exp\!\left( i(x - t^2)(\eta + t) + i\frac{1}{3}\eta^3 + i\frac{1}{3}t^3 \right) d\eta \\
&= \exp\!\left(i t\left(x - \frac{2}{3}t^2\right)\right) \frac{1}{2\pi} \int_{-\infty}^\infty \exp\!\left(i(x - t^2)\eta + i\frac{1}{3}\eta^3\right) d\eta = \operatorname{Ai}(x - t^2)\, e^{it\left(x - \frac{2}{3}t^2\right)}!
\end{aligned}
$$

（直接代入微分方程求导亦立即验证：令 $z = x-t^2,\ \theta = tx - \frac{2}{3}t^3$，则 $(i\partial_t + \partial_x^2) u_1 = [\operatorname{Ai}''(z) - (x - t^2)\operatorname{Ai}(z)] e^{i\theta} = 0$！）

次证第 2 部分：由于整函数解 $u_1(x,t)$ 的系数为常数，我们在伽利略助推对称公式 (8.23) 中直接形式解析延拓取**纯虚速度 $v = -2i\varepsilon$**！在 $t=0$ 时，$e^{i(\frac{1}{2}vx)} u_1(x,0) = e^{\varepsilon x}\operatorname{Ai}(x) = u_0^\varepsilon(x)$（对 $x \to +\infty$，因 $\operatorname{Ai}(x) \sim e^{-\frac{2}{3}x^{3/2}}$ 超越一切线性指数 $e^{\varepsilon x}$；对 $x \to -\infty$，$e^{\varepsilon x}$ 指数衰减压倒振荡尾，故 $u_0^\varepsilon \in \mathcal{S}(\mathbb{R})$！）；在任意 $t \in \mathbb{R}$ 时，将 $v = -2i\varepsilon$ 代入式 (8.23) 整理指数即得古典光滑速降解 (8.50)。最后计算初值的傅里叶变换：

$$
\widehat{u_0^\varepsilon}(\xi) = \int_{-\infty}^\infty e^{-ix(\xi + i\varepsilon)} \operatorname{Ai}(x)\,dx = \exp\!\left(\frac{i}{3}(\xi + i\varepsilon)^3\right) = \exp\!\left(\frac{1}{3}\varepsilon^3 - \varepsilon\xi^2 + i\left(\frac{1}{3}\xi^3 - \varepsilon^2\xi\right)\right).
$$

请看模长平方 $\big|\widehat{u_0^\varepsilon}(\xi)\big|^2 = e^{\frac{2}{3}\varepsilon^3 - 2\varepsilon\xi^2}$——它关于波数 $\xi$ **竟然是严格偶对称的高斯函数**！因此平均动量 $\langle D_x \rangle(t) = (2\pi \|u_0^\varepsilon\|_{L^2}^2)^{-1} \int_{\mathbb{R}} \xi\,|\widehat{u_0^\varepsilon}(\xi)|^2\,d\xi \equiv 0$，由量子力学 Ehrenfest 定理 $\frac{d}{dt}\langle x\rangle(t) = 2\langle D_x\rangle(t) = 0$，总质心 $\langle x\rangle(t)$ 在全部时间内纹丝不动！ $\blacksquare$

> **【几何透视：自加速并非外力推拉，而是直线光线族的抛物焦散包络！】**
> 既然没有任何外力，且每个动量分量都做匀速直线运动，为什么主波峰会画出一道优美的抛物线 $x = t^2$？
> 让我们追踪 $t=0$ 时位于负半轴 $y < 0$ 处的振荡长尾 $\operatorname{Ai}(y)$（式 (8.48)）：在局部位置 $y < 0$ 处，瞬时相位 $\frac{2}{3}(-y)^{3/2}$ 的局部空间梯度给出了该处发射出的局部波数 $\xi(y) = +\sqrt{-y}$（取向右传播分支），其对应的自由薛定谔群速度为 $v_g(y) = 2\xi(y) = 2\sqrt{-y}$。于是，初始时刻从每个点 $y < 0$ 出发的能量严格沿着**欧氏匀速直线**行进：
> $$x(t; y) = y + 2\sqrt{-y}\, t, \qquad y < 0.$$
> 现在求这族单参数直线在 $(x,t)$ 时空平面上的**几何包络线（Envelope）**！对参数 $y$ 求偏导令其为零：$0 = \frac{\partial x}{\partial y} = 1 - \frac{t}{\sqrt{-y}} \implies \sqrt{-y} = t \implies y = -t^2$；代回直线方程立即得到包络线 $x_{\text{env}}(t) = -t^2 + 2t\cdot t = +t^2$！
> 谜底豁然开朗：**根本没有任何单个量子粒子在转弯加速！** 抛物线上的高耸主瓣在每一瞬间都是由早先从负半轴不同远点 $y = -t^2$ 发出的新鲜直线光线接力汇聚而成的**动态焦散包络脊**！在理想无截断情形（$\varepsilon = 0$）下，无穷远处的长尾像一座取之不尽的能量水库，源源不断地向右侧抛物包络线输送补给，使其永不衰减；而一旦加上有限能量孔径截断（$\varepsilon > 0$），一方面右侧主峰弯曲向右的同时左侧弥散尾翼反向铺展，使总质心精确钉死在原处（式 (8.51)），另一方面当 $t \gg \varepsilon^{-1/2}$ 耗尽波长库存（$|y| \sim \varepsilon^{-1}$）后，焦散接力中断，光束最终乖乖服从定理 8.2 按 $t^{-1/2}$ 正常色散铺平！2007 年，Siviloglou 与 Christodoulides 在光学实验室仅用一块液晶空间光调制器给高斯激光束印上立方相位 $e^{i\xi^3/3}$ 做透镜傅里叶变换，便成功在空气中制造出了能“绕过障碍物转弯且自愈合”的 **Airy 弯曲激光束**，如今已广泛应用于超分辨光片显微成像与微粒光学操控。

![图 8.7：无外力自加速的 Berry–Balazs Airy 波包：直线光线族包络与有限能量截断质心守恒](./img/fig_8_7.png)

*图 8.7：自由薛定谔方程 Berry–Balazs 自加速 Airy 波包的焦散包络本质与质心守恒。(a) 时空密度演化显示主亮瓣在真空中沿抛物线 $x = t^2$ 自发加速偏转，叠加的青色特征射线族揭示该曲线实为初始负半轴振荡尾发出的匀速直线光线群的切触包络；(b) 有限能量指数截断解（$\varepsilon = 0.08$）在不同时刻的密度切片：右侧主峰加速右弯的同时左侧长尾反向展宽，使全局量子质心（红色垂线）严格静止不动，完美契合埃伦费斯特动量守恒定律。*

### 8.4.2 周期圆环上的 Talbot 复现奇迹：二次高斯和与量子分形地毯

在全空间 $\mathbb{R}^n$ 中，色散衰减与 Kato 局部平滑之所以能够实现，依赖一个隐含的拓扑前提：**无穷远处敞开着无边无际的虚空，允许跑得快的高频波一去不复返地散逸（Radiation to Infinity）**。

如果把这束色散波关进一个没有摩擦耗散的有界封闭流形——例如一维周期圆环 $\mathbb{T} := \mathbb{R} / (2\pi\mathbb{Z})$（即将区间 $[0, 2\pi]$ 首尾相接，等价于在无限硬壁方势阱中来回弹性反射），会发生什么？高频波再快也逃不出圆环，它们绕环飞奔一圈又一圈，与慢速低频波成千上万次迎头相撞、循环干涉！

考察圆环 $\mathbb{T}$ 上的自由线性薛定谔初值问题：

$$
\begin{cases}
i\partial_t u + \partial_x^2 u = 0, & (x, t) \in \mathbb{T} \times \mathbb{R}, \\
u(x, 0) = u_0(x), & x \in \mathbb{T}.
\end{cases}
\tag{8.52}
$$

将任意初值 $u_0 \in L^2(\mathbb{T})$ 展开为复傅里叶级数 $u_0(x) = \sum_{k \in \mathbb{Z}} c_k e^{ikx}$，其中傅里叶系数 $c_k = \frac{1}{2\pi}\int_0^{2\pi} u_0(y) e^{-iky}\,dy$。由于 $\partial_x^2(e^{ikx}) = -k^2 e^{ikx}$，唯一 $L^2(\mathbb{T})$ 幺正演化解精确写为：

$$
u(x, t) = \sum_{k \in \mathbb{Z}} c_k\, e^{i(kx - k^2 t)}.
\tag{8.53}
$$

一眼扫过时间相位因子 $e^{-ik^2 t}$，所有整数平方 $k^2 \in \mathbb{Z}$ 的算术结构立刻带来第一个惊喜：
- **完全量子复现（Exact Quantum Revival）**：当时间走到 $t = T_{\mathrm{T}} := 2\pi$（称为 **Talbot 复现周期**）的任意整数倍时，对一切整数 $k \in \mathbb{Z}$ 均有 $e^{-2\pi i k^2} = 1$，故 **$u(x, 2\pi) \equiv u_0(x)$**！哪怕初值是一道带有尖锐悬崖间断的粗糙方波，中途被打得粉身碎骨，一到 $t = 2\pi$ 便分毫不差地原地复活！
- **半周期反演平移复现**：当时间走到一半 $t = \pi$ 时，注意整数平方与整数本身具有完全相同的奇偶性（$k^2 \equiv k \pmod 2$）！因此 $e^{-i\pi k^2} = (-1)^{k^2} = (-1)^k = e^{-i\pi k}$，代入式 (8.53) 立得

$$
u(x, \pi) = \sum_{k \in \mathbb{Z}} c_k\, e^{ik(x - \pi)} = u_0(x - \pi)!
\tag{8.54}
$$

波包同样 100% 完好重聚，但位置整体绕圆环平移了半圈 $\pi$！这在物理史上精准对应英国科学家亨利·福克斯·塔尔博特（Henry Fox Talbot）于 **1836 年**发现的近场衍射光学奇观：用单色平行光照射等间距周期光栅，在光栅后方无需任何透镜，每隔特定距离就会自发浮现出光栅条纹的清晰自成像，且半周期处条纹恰好错位半格（因为傍轴单色光束沿光轴 $z$ 的空间衍射方程 $2ik_0 \partial_z E + \partial_x^2 E = 0$ 在数学上与式 (8.52) 同构，传播距离 $z$ 就是时间 $t$！）。

真正的风暴隐藏在 $0 < t < 2\pi$ 之间的稠密时刻里！当初值 $u_0$ 是分片常数阶跃方波（如特征函数 $u_0(x) = \mathbf{1}_{[\frac{\pi}{2}, \frac{3\pi}{2}]}(x)$）时，时间参数 $\frac{t}{2\pi}$ 究竟是**有理数**还是**无理数**，竟能将偏微分方程的解劈成两个恍若隔世的几何宇宙！为此，我们先引入高斯在《算术研究》（1801）中锻造的经典数论武器：

**定义 8.2（广义二次高斯和，Generalized Quadratic Gauss Sum）** 对正整数模 $q \in \mathbb{N}_+$ 及整数 $a, b \in \mathbb{Z}$，定义归一化的广义二次高斯和为有限单位根指数和：

$$
G(a, b; q) := \frac{1}{q} \sum_{r = 0}^{q - 1} \exp\!\left( 2\pi i\, \frac{a r^2 + b r}{q} \right).
\tag{8.55}
$$

**定理 8.5（圆环薛定谔方程的分式 Talbot 复现与有理/无理二分现象，Oskolkov 1992 / Berry–Klein 1996 / Kapitanski–Rodnianski 1999）** 考察圆环薛定谔方程 (8.52)：
1. **有理时刻的有限高斯和拷贝公式**：设时间落入 Talbot 周期的既约有理分式点 $t = 2\pi\frac{p}{q}$（其中 $p \in \mathbb{Z},\ q \in \mathbb{N}_+,\ \gcd(p, q) = 1$）。则圆环传播子核精确坍缩为 $q$ 个等距 Dirac $\delta$ 脉冲的组合，对**任意**初值 $u_0 \in L^2(\mathbb{T})$ 恒成立有限平移叠加表示：

$$
u\!\left(x, 2\pi\frac{p}{q}\right) = \sum_{\ell = 0}^{q - 1} G(-p, \ell; q)\, u_0\!\left(x - \frac{2\pi\ell}{q}\right).
\tag{8.56}
$$

2. **高斯和权重的数论奇偶二分律**：当 $\gcd(p, q) = 1$ 时，式 (8.56) 中各平移拷贝的复权重模长严格服从如下数论二分结构（总模方和恒为 $\sum_{\ell=0}^{q-1} |G(-p,\ell;q)|^2 = 1$）：
   - 若分母 **$q$ 为奇数**，则**全部 $q$ 个**平移拷贝等幅显现，对每一个 $\ell \in \{0, \dots, q-1\}$ 均有

$$
\big|G(-p, \ell; q)\big| = \frac{1}{\sqrt{q}};
\tag{8.57}
$$

   - 若分母 **$q$ 为偶数**，则恰好有**一半（$q/2$ 个）拷贝因相消干涉精确归零**，另一半以幅值 $\sqrt{2/q}$ 显现：当 $q \equiv 0 \pmod 4$ 时仅在偶数指标 $\ell$ 处 $|G(-p,\ell;q)| = \sqrt{2/q}$（奇数 $\ell$ 处为 $0$）；当 $q \equiv 2 \pmod 4$ 时仅在奇数指标 $\ell$ 处 $|G(-p,\ell;q)| = \sqrt{2/q}$（偶数 $\ell$ 处为 $0$）！
   特别地，若 $u_0$ 为分片常数阶梯函数（如方波），则在**一切有理时刻 $t/(2\pi) \in \mathbb{Q}$，解 $u(\cdot, t)$ 依然是至多含 $O(q)$ 个台阶的分片常数阶梯函数**！
3. **无理时刻的连续分形蜕变**：设初值 $u_0 \in \mathrm{BV}(\mathbb{T})$ 为有界变差函数（例如含有限个非零跳跃间断点的方波，$c_k = \frac{1}{2\pi ik}\sum_j \Delta_j u_0\, e^{-ik x_j} + O(k^{-2})$）。则对**一切**无理时刻 $\frac{t}{2\pi} \notin \mathbb{Q}$，初始跳跃悬崖全部瞬间愈合，解 $u(\cdot, t) \in C^0(\mathbb{T})$ **在圆环上处处连续**！更进一步，对几乎处处无理时刻（如一切代数无理数 $\frac{t}{2\pi}$，含黄金分割比等），一旦 $u_0$ 存在至少一个跳跃间断点，实部与虚部曲线便同时退化为**处处连续但处处不可微的分形曲线**（精确隶属 Hölder 类 $\bigcap_{\gamma < 1/2} C^{0,\gamma}(\mathbb{T})$，图像分形盒维数 $D_B = \frac{3}{2}$）！

**【证明几何与数论策略】** 为什么有理时刻 $t = 2\pi\frac{p}{q}$ 能把无穷傅里叶级数瞬间砍成至多 $q$ 项有限和？秘诀在于**模 $q$ 同余类的算术周期性**！在无穷求和 $\sum_{k \in \mathbb{Z}} e^{ikx - 2\pi i \frac{p}{q}k^2}$ 中，将整数波数按余数分解为 $k = m q + r$（$m \in \mathbb{Z},\ r \in \{0, \dots, q-1\}$），展开平方 $(mq + r)^2 = m^2 q^2 + 2mqr + r^2$ 后前两项乘以 $\frac{2\pi p}{q}$ 全是 $2\pi$ 的整数倍！二次色散相位对商数 $m$ 彻底“失明”，内层关于 $m \in \mathbb{Z}$ 的无穷级数退化为线性等距相位和 $\sum_{m\in\mathbb{Z}} e^{imqx}$——由泊松求和公式，这恰恰是一把间距为 $\frac{2\pi}{q}$ 的 **Dirac 梳子（Dirac Comb）**！而在无理时刻 $\alpha = \frac{t}{2\pi} \notin \mathbb{Q}$，$k^2\alpha \bmod 1$ 在单位圆周上遍历稠密伪随机漫步（Weyl 等分布与二次指数和平方根抵消 $\big|\sum_{k=1}^N e^{i(kx - k^2 t)}\big| \lesssim N^{1/2+\varepsilon}$），分部求和配以方波系数的 $1/k$ 衰减恰好跨过一致收敛门槛使跳跃抹平为连续函数，却又差半阶导数无法可微，完美复刻黎曼著名处处不可微函数 $\sum_{k=1}^\infty \frac{1}{k^2}\sin(k^2 \tau)$ 的对偶分形机制！

**证明** 我们完整证明精妙的第 1、2 部分，并给出第 3 部分无理时刻连续性的核心分部求和机制。
在分布空间 $\mathcal{D}'(\mathbb{T})$ 中考察传播子核 $K_t^{\mathbb{T}}(x) := \sum_{k \in \mathbb{Z}} e^{ikx - ik^2 t}$，使得 $u(x,t) = \frac{1}{2\pi} (K_t^{\mathbb{T}} * u_0)(x)$。当 $t = 2\pi\frac{p}{q}$ 时，令 $k = mq + r$（$m \in \mathbb{Z},\ 0 \le r \le q-1$），由于

$$
\frac{p}{q}(mq + r)^2 = p q m^2 + 2 p r m + \frac{p r^2}{q} \equiv \frac{p r^2}{q} \pmod{1},
$$

指数因子 $e^{-2\pi i \frac{p}{q}k^2} = e^{-2\pi i \frac{p r^2}{q}}$ 仅依赖余数 $r$！拆分双重求和并调用圆环上的泊松求和恒等式 $\sum_{m \in \mathbb{Z}} e^{imqx} = \frac{2\pi}{q}\sum_{\ell=0}^{q-1} \delta_{\mathbb{T}}\!\left(x - \frac{2\pi\ell}{q}\right)$（两端对任意测试模 $e^{-ikx}$ 积分立证相等）：

$$
\begin{aligned}
K_{2\pi p/q}^{\mathbb{T}}(x) &= \sum_{r=0}^{q-1} e^{-2\pi i\frac{p r^2}{q}} e^{irx} \left(\sum_{m \in \mathbb{Z}} e^{imqx}\right) \\
&= \frac{2\pi}{q} \sum_{\ell=0}^{q-1} \left( \sum_{r=0}^{q-1} \exp\!\left(2\pi i\,\frac{-p r^2 + \ell r}{q}\right) \right) \delta_{\mathbb{T}}\!\left(x - \frac{2\pi\ell}{q}\right) = 2\pi \sum_{\ell=0}^{q-1} G(-p, \ell; q)\,\delta_{\mathbb{T}}\!\left(x - \frac{2\pi\ell}{q}\right).
\end{aligned}
$$

将其与 $u_0$ 作圆环卷积 $\frac{1}{2\pi}(K_{2\pi p/q}^{\mathbb{T}} * u_0)(x)$，即一字不差证出式 (8.56)！

现计算模长平方 $|G(-p, \ell; q)|^2$：将式 (8.55) 与其复共轭相乘，对求和指标作模 $q$ 移位代换 $r \equiv s + h \pmod q$（此时 $r^2 - s^2 \equiv 2sh + h^2 \pmod q$）：

$$
\big|G(-p, \ell; q)\big|^2 = \frac{1}{q^2} \sum_{h=0}^{q-1} \exp\!\left(2\pi i\,\frac{-p h^2 + \ell h}{q}\right) \left( \sum_{s=0}^{q-1} \exp\!\left(-2\pi i\,\frac{2 p h}{q} s\right) \right).
\tag{8.58}
$$

内层几何级数求和是单位根正交筛：当且仅当 $q \mid 2ph$ 时内层和等于 $q$，否则严格等于 $0$！既然 $\gcd(p, q) = 1$：
- **若 $q$ 为奇数**：则 $\gcd(2p, q) = 1$，故 $q \mid 2ph$ 在 $0 \le h \le q-1$ 内仅有唯一解 $h = 0$！式 (8.58) 瞬间坍缩为单项 $\frac{1}{q^2} \cdot 1 \cdot q = \frac{1}{q}$，开方即得式 (8.57)！
- **若 $q$ 为偶数**：因 $\gcd(p,q)=1$ 故 $p$ 必为奇数，从而 $q \mid 2ph \iff \frac{q}{2} \mid h$，在 $0 \le h \le q-1$ 内恰有两个解 $h = 0$ 与 $h = \frac{q}{2}$！代入式 (8.58) 得

$$
\big|G(-p, \ell; q)\big|^2 = \frac{1}{q}\left[ 1 + \exp\!\left(2\pi i\left(-\frac{p q}{4} + \frac{\ell}{2}\right)\right) \right] = \frac{1}{q}\Big[ 1 + (-1)^{\ell - p(q/2)} \Big].
$$

当 $q \equiv 0 \pmod 4$ 时，$q/2$ 为偶数，$(-1)^{\ell - p(q/2)} = (-1)^\ell$，故偶 $\ell$ 得 $\frac{2}{q}$、奇 $\ell$ 得 $0$；当 $q \equiv 2 \pmod 4$ 时，$q/2$ 与 $p$ 均为奇数，乘积 $p(q/2)$ 为奇数，$(-1)^{\ell - p(q/2)} = -(-1)^\ell$，故奇 $\ell$ 得 $\frac{2}{q}$、偶 $\ell$ 得 $0$！第 2 部分全部证毕。

对于第 3 部分的无理时刻连续性（Oskolkov 定理核心步）：因 $u_0 \in \mathrm{BV}(\mathbb{T})$ 可分解为光滑绝对连续部与有限个锯齿阶跃函数之和，核心归结为证明经典锯齿级数 $\sum_{k=1}^\infty \frac{1}{k} e^{i(kx - k^2 t)}$ 在 $\frac{t}{2\pi} \notin \mathbb{Q}$ 时关于 $x \in \mathbb{T}$ 一致收敛！由外尔（Hermann Weyl, 1916）二次三角和一致等分布引理，当 $\frac{t}{2\pi}$ 为无理数时，部分和 $S_N(x, t) := \sum_{k=1}^N e^{i(kx - k^2 t)}$ 对一切 $x \in \mathbb{T}$ 一致满足次线性增长 $\sup_{x \in \mathbb{T}} |S_N(x, t)| = o(N)$（当 $N \to \infty$；若 $\frac{t}{2\pi}$ 满足标准丢番图无理逼近条件，更有高斯-哈代-李特尔伍德平方根界 $|S_N(x,t)| \lesssim_\varepsilon N^{1/2+\varepsilon}$！）。对余项做阿贝尔分部求和：

$$
\sum_{k=M}^N \frac{1}{k} e^{i(kx - k^2 t)} = \frac{S_N(x,t)}{N} - \frac{S_{M-1}(x,t)}{M} + \sum_{k=M}^{N-1} S_k(x,t)\left(\frac{1}{k} - \frac{1}{k+1}\right).
$$

给定任意 $\delta > 0$，当 $M$ 充分大时 $|S_k(x,t)| \le \delta k$，上式模长一致小于 $2\delta + \sum_{k=M}^{N-1} \frac{\delta}{k+1}$——进一步用二进分块结合 $L^2$ 尾能量或对于丢番图无理数直接由 $\sum k^{1/2+\varepsilon - 2} < \infty$ 绝对一致收敛（一般无理数由 Oskolkov 连分数渐近分数逼近引理完成精细估计），立即保证连续函数列的一致极限处处连续，而高频尾能量按 $k^{-1/2}$ 标度恰好锁定 $C^{1/2-}$ 分形粗糙度！ $\blacksquare$

如果把式 (8.53) 算出的时空概率密度 $|u(x,t)|^2$ 在矩形画布 $(x, t) \in [0, 2\pi] \times [0, 2\pi]$ 上绘制成二维高分辨率热力图，一幅令人叹为观止的几何织锦便展现在眼前——物理学家 Berry、Marzoli 与 Schleich（1996, 2001）将其命名为**“量子地毯（Quantum Carpet）”**：
- 在所有低分母水平切片 $t = 2\pi\frac{p}{q}$（如 $t = \pi,\ \frac{2\pi}{3},\ \frac{\pi}{2},\ \frac{2\pi}{5}$）上，地毯呈现出整齐排列的量子化明暗方格阵列；
- 更奇妙的是，地毯上纵横交错着无数条笔直的暗色斜向“运河（Canals）”与亮色脊线！它们的来历同样可以用稳相思想一眼看破：在局部波数 $k$ 与 $k'$ 相邻干涉处，相位差 $(k-k')x - (k^2 - k'^2)t = (k-k')[x - (k+k')t]$ 沿着具有**整数群速度斜率**的直线族 $x - m t = \text{const}$（$m \in \mathbb{Z}$）保持恒定，不同有理斜率共振线在时空环面上交汇编织出这幅无穷多尺度的自相似挂毯！

#### 计算实验原理：零数值色散的谱空间精确时间推进

在数值模拟色散方程（尤其是含跳跃间断初值的量子地毯）时，若盲目采用二阶空间中心有限差分 $\frac{u_{j+1} - 2u_j + u_{j-1}}{\Delta x^2}$，离散色散关系将从精确抛物线 $\omega(k) = k^2$ 严重扭曲为正弦曲线 $\omega_{\Delta x}(k) = \frac{4}{\Delta x^2}\sin^2\!\left(\frac{k\Delta x}{2}\right)$——不仅彻底破坏整数平方 $k^2$ 的数论同余周期性（导致有理时刻分式 Talbot 阶梯被伪振荡淹没），还会使高频群速度变慢甚至停滞（详见第 30 章 `§30.1` 频谱色散分析）！

反之，在周期圆环 $\mathbb{T}$ 上采用**傅里叶精确谱演化器（Spectral Unitary Propagator）**：利用快速傅里叶变换（FFT）在 $O(N\log N)$ 复杂度内提取模态系数 $c_k$，在任意目标时刻 $t$ 直接乘以精确幺正相位因子 $e^{-ik^2 t}$ 再逆变换回物理网格，**不仅时间步长完全不受任何 CFL 条件限制（一步即可直跳任意时刻 $t$！），而且机器精度下严格保持离散 $L^2$ 范数守恒与 $k^2$ 数论相位结构**！下面给出渲染量子地毯及有理/无理切片的核心实现代码：

```python
import numpy as np

def talbot_quantum_carpet_solver(Nx=4096, Nt=1024):
    """
    圆环 T = [0, 2*pi) 上自由薛定谔方程 i u_t + u_xx = 0 的精确傅里叶谱求解器:
    计算方波初值的时空量子地毯密度 |u(x,t)|^2，并提取有理阶梯与无理分形时刻切片。
    """
    x = np.linspace(0.0, 2.0 * np.pi, Nx, endpoint=False)
    # 构造带跳跃间断的对称方波初值 u0(x) = 1_{[pi/2, 3*pi/2]}(x)
    u0 = np.where((x >= 0.5 * np.pi) & (x <= 1.5 * np.pi), 1.0, 0.0).astype(np.complex128)

    # 整数波数向量 k in {-Nx/2, ..., Nx/2 - 1} 与初始傅里叶谱
    k = np.fft.fftfreq(Nx, d=1.0 / Nx)  # 在区间长度 2*pi 下恰为精确整数波数 k
    u0_hat = np.fft.fft(u0)
    k_sq = k ** 2

    # 1. 向量化合成全周期 [0, 2*pi] 上的量子地毯时空场 (Nt x Nx)
    t_grid = np.linspace(0.0, 2.0 * np.pi, Nt)
    propagator = np.exp(-1j * np.outer(t_grid, k_sq))
    u_carpet = np.fft.ifft(propagator * u0_hat[None, :], axis=1)
    density_carpet = np.abs(u_carpet) ** 2

    # 2. 精确提取任意指定时刻切片: 有理时刻 (q=3, q=6) vs 黄金分割无理时刻
    phi_golden = 0.5 * (1.0 + np.sqrt(5.0))
    t_slices = {
        "rational_q3": 2.0 * np.pi * (1.0 / 3.0),          # 奇分母 q=3: 3拷贝等幅阶梯
        "rational_q6": 2.0 * np.pi * (1.0 / 6.0),          # 偶分母 q=6: 奇位移阶梯复现
        "irrational_golden": 2.0 * np.pi / (phi_golden ** 2) # 无理时刻: 连续不可微 D=3/2 分形
    }
    slices = {
        name: np.fft.ifft(u0_hat * np.exp(-1j * k_sq * t_val))
        for name, t_val in t_slices.items()
    }
    return x, t_grid, density_carpet, slices
```

![图 8.8：周期圆环上的 Talbot 量子地毯：有理时刻高斯和阶梯复现与无理时刻分形切片](./img/fig_8_8.png)

*图 8.8：周期圆环 $\mathbb{T}$ 上自由薛定谔演化的 Talbot 量子地毯与有理/无理分形二分奇观。(a) 方波初值在一个完整 Talbot 周期 $[0, 2\pi]$ 内的概率密度时空织锦 $|u(x,t)|^2$；(b)–(c) 在有理分式时刻 $t = 2\pi p/q$，传播核坍缩为 Dirac 梳，解由二次高斯和驱动生成精确的分片常数阶梯；(d) 在黄金分割无理时刻 $t = (3-\sqrt{5})\pi$，跳跃间断奇迹般愈合，波形蜕变为处处连续但处处不可微的 $D_B = 3/2$ 量子分形曲线。*

---

## 本章小结：物理—几何—分析对照表

作为本书第二卷线性偏微分方程原型版图的收官之作（与第 9 章谱几何交相辉映），本章彻底揭示了**色散方程**何以在不损失一毫一厘总能量的哈密顿幺正框架内，纯粹依靠余切频率空间曲面的几何弯曲实现局部摊薄、局部磨光、焦散汇聚与数论分形复现。下表将本章建立的“物理—几何—分析”三位一体字典凝练汇总：

| 核心维度 / 原型对象 | 物理实例与可观测现象 | 余切/相空间几何结构 | 核心分析定理与标度律 | 解锁下游章节脉络 |
| :--- | :--- | :--- | :--- | :--- |
| **一般色散平面波与窄带波包**（`§8.1`） | 池塘波包内小波纹以两倍速穿行消长；光纤激光脉冲色散展宽；远洋风暴长涌浪先行 | 色散超曲面 $\tau = \omega(\xi)$ 的法向斜率给出群速度 $\mathbf{v}_g = \nabla_\xi\omega$，二阶密切抛物面给出曲率张量 $D_\xi^2 \omega(\xi)$ | **命题 8.1**：一阶时间 $|t|\ll \varepsilon^{-2}$ 沿 $\mathbf{v}_g(\xi_0)$ 刚性平移；二阶时间 $|t|\sim \varepsilon^{-2}$ 包络服从有效薛定谔方程 | 第 16 章 `§16.5` 光纤包络孤子（NLS）慢变调制推导；第 26 章双特征射线流 |
| **深水重力波与开尔文尾迹** $\omega(\xi)=\sqrt{g|\xi|}$（`§8.1`） | 鸭子、快艇与航母在深水海面划出完全相同的 $38.94^\circ$ V 字羽状尾迹 | 相位同步锁死波数 $k = \frac{g}{U^2\cos^2\varphi}$，$v_g = \frac{1}{2}v_p$ 使等龄波能落入位似圆族 $(x_1+\frac{3}{4}U\tau)^2 + x_2^2 = (\frac{1}{4}U\tau)^2$ | **定理 8.1**：圆族公切线包络锁死半顶角 $\Theta_{\mathrm{K}} = \arcsin(1/3) \approx 19.47^\circ$；横波与散波在 $\varphi_* = \pm 35.26^\circ$ 汇合成半三次尖点焦散 | 第 26 章 `§26.3` 傅里叶积分算子与拉格朗日流形投影奇点 |
| **自由线性薛定谔方程** $i\partial_t u + \Delta u = 0$（`§8.2`） | 自由电子德布罗意物质波演化；磁光阱释放玻色-爱因斯坦凝聚态（BEC）自由膨胀 | 复时间平面逆向 Wick 旋转 $\tau = \varepsilon + it \to it$；抛物面 $\omega = |\xi|^2$ 具有全秩恒定正曲率 $D_\xi^2 \omega = 2I_n$ | **命题 8.2 & 定理 8.2**：Fresnel 核 $K_t = (4\pi it)^{-n/2}e^{i|x|^2/(4t)}$；$H^s$ 幺正守恒配对 $\|e^{it\Delta}u_0\|_{L^p} \lesssim |t|^{-n(\frac{1}{2}-\frac{1}{p})}\|u_0\|_{L^{p'}}$（$p\ge 2$） | 第 10 章傅里叶乘子；第 17 章 `§17.2` Strichartz 时空相空间限制估计与散射理论 |
| **Kato 局部平滑效应**（`§8.2`） | 无耗散色散介质中高频粗糙涨落极速穿离有限观测窗，局部瞬时变光滑 | 高频模式群速度 $|\mathbf{v}_g| = 2|\xi|$ 导致有界窗口 $B_R$ 驻留时间 $\Delta t(\xi) \sim R/|\xi|$；径向膨胀向量场正交换子 | **定理 8.3**：一维逐点迹界 $\||D_x|^{1/2}u(x,\cdot)\|_{L^2_t} \le \|u_0\|_{L^2_x}$；高维加权界 $\|\langle x\rangle^{-\delta}|D_x|^{1/2}u\|_{L^2_{t,x}} \lesssim \|u_0\|_{L^2}$ | 第 17 章 `§17.4` Morawetz 单调乘子；第 26 章 `§26.4` Hörmander 正交换子奇点传播 |
| **稳相法与退化焦散修正**（`§8.3`） | BEC 飞行时间动量显微镜；雨后 $42^\circ$ 笛卡尔彩虹与附属虹；水滴最小群速度滞后波环 | 群速度高斯映射 $\xi \mapsto \nabla_\xi\omega(\xi)$ 的雅可比体积拉伸比 $|\det D_\xi^2 \omega(\xi_*)|$；曲率归零处折叠焦散 | **定理 8.4 & 命题 8.3**：非退化驻点按 $t^{-n/2}|\det D_\xi^2\omega|^{-1/2}$ 衰减；一维三阶拐点退化放缓为 $t^{-1/3}$ Airy 过渡轮廓 | 第 16 章长时色散辐射尾；第 26 章微局部驻相象征演算 |
| **Airy 自加速波包与圆环 Talbot 量子地毯**（`§8.4`） | 真空无衍射抛物转弯激光束；光学光栅近场 Talbot 自成像与冷原子波导量子复现 | 直线光线族 $x = y + 2\sqrt{-y}\,t$ 的抛物线切触包络 $x=t^2$；圆环整数平方 $k^2 \bmod q$ 同余周期性与 Dirac 梳 | **命题 8.4 & 定理 8.5**：有限能量截断下质心严格静止；有理时刻 $t=2\pi\frac{p}{q}$ 化为二次高斯和阶梯拷贝，无理时刻化为连续处处不可微 $D_B = 3/2$ 分形 | 第 9 章有界流形离散谱；第 16 章 KdV 孤子与色散平衡；第 30 章保幺正辛谱算法 |

---

## 精选分层习题

### 【第一梯度：物理建模与解析求解】

**习题 8.1（昆虫凌波微步的隐身速度阈值：重力-毛细水波的极值相速度与极值群速度）**
在洁净静水表面（密度 $\rho = 1.00\times 10^3\,\text{kg/m}^3$，表面张力系数 $\sigma = 7.28\times 10^{-2}\,\text{N/m}$，重力加速度 $g = 9.81\,\text{m/s}^2$），深水条件（$|\xi|h_0 \gg 1$）下的重力-毛细波色散关系由式 (8.6) 简化为 $\omega(k) = \sqrt{gk + \frac{\sigma}{\rho}k^3}$（其中 $k = |\xi| > 0$）。
1. 求相速度 $v_p(k) = \omega(k)/k$ 在 $(0, +\infty)$ 上的全局最小值 $v_{p,\min}$ 及其对应的临界波长 $\lambda_p = 2\pi/k_p$（算出具体物理数值）。由此从式 (8.12) 的稳态同步条件解释：**为什么水黾（Water Strider）等水生昆虫只要滑行速度低于 $23.1\,\text{cm/s}$，就不会在水面上激起任何稳态波纹尾迹（从而避免向捕食者暴露行踪）？**
2. 证明色散曲线 $\omega(k)$ 存在唯一拐点 $k_* \in (0, k_p)$（即 $\omega''(k_*) = 0$），求出无量纲比值 $k_* / k_p$ 的精确根式解及最小群速度 $v_{g,\min} = \omega'(k_*)$ 的具体数值，并说明当微小石子落入静水时，以 $v_{g,\min}$ 扩张的最内侧边界环在远场大时间按 $t$ 的什么幂次衰减。

> **【思路提示】** 第 1 问：将 $v_p(k) = \sqrt{\frac{g}{k} + \frac{\sigma}{\rho}k}$ 平方后直接应用均值不等式，等号在 $k_p = \sqrt{\rho g/\sigma}$ 处成立，$v_{p,\min} = (4g\sigma/\rho)^{1/4}$；若移动源速率 $U < v_{p,\min}$，则对一切偏角 $\varphi$ 均有 $U\cos\varphi \le U < \min_k v_p(k)$，稳相驻波方程无实根！第 2 问：引入无量纲波数 $\kappa = k/k_p$，令 $\tilde{\omega}(\kappa) = \sqrt{\kappa + \kappa^3}$，直接求二阶导数分子得二次方程 $3\kappa^4 + 6\kappa^2 - 1 = 0$，解出唯一正根 $\kappa_* = \sqrt{\frac{2}{\sqrt{3}} - 1} \approx 0.3933$（对应波长 $\lambda_* \approx 4.40\,\text{cm}$，$v_{g,\min} \approx 17.8\,\text{cm/s}$）。注意在二维平面径向扩散中，角度方向给出稳相因子 $t^{-1/2}$，而径向波数在拐点 $k_*$ 处二阶导数退化给出命题 8.3 的因子 $t^{-1/3}$，两者相乘总振幅按 $t^{-1/2} \cdot t^{-1/3} = t^{-5/6}$（慢于普通水波区的 $t^{-1}$！）衰减。

**习题 8.2（量子力学海森堡测不准下界与自由高斯波包的啾频相关性）**
设 $u \in \mathcal{S}(\mathbb{R}^n)$ 且满足概率归一化 $\|u\|_{L^2(\mathbb{R}^n)} = 1$。
1. 对实积分恒等式 $\int_{\mathbb{R}^n} \nabla\cdot(x |u(x)|^2)\,dx = 0$ 展开应用 Cauchy–Schwarz 不等式，严格证明 $n$ 维海森堡位置-动量不确定性不等式：

$$
\|x u\|_{L^2(\mathbb{R}^n)} \|\nabla u\|_{L^2(\mathbb{R}^n)} \ge \frac{n}{2},
$$

并证明等号成立**当且仅当**存在正常数 $\alpha > 0$ 与复常数 $C$ 使得 $u(x) = C e^{-\alpha |x|^2}$（纯实指数高斯态，相位必为常数！）。
2. 对命题 8.2 中的初始最小不确定度高斯波包 $u_0(x) = (\pi\sigma^2)^{-n/4} e^{-|x|^2/(2\sigma^2)}$，利用自由薛定谔演化解式 (8.28) 显式计算任意时刻 $t \in \mathbb{R}$ 的乘积 $\|x u(\cdot, t)\|_{L^2} \|\nabla u(\cdot, t)\|_{L^2}$。为什么 $t = 0$ 时它恰好取到下界 $\frac{n}{2}$，而一旦 $t \neq 0$ 尽管依然是高斯模长轮廓，不确定度乘积却严格增大为 $\frac{n}{2}\sqrt{1 + 4t^2/\sigma^4}$？

> **【思路提示】** 第 1 问：注意到 $\nabla\cdot(x|u|^2) = n|u|^2 + 2\operatorname{Re}(x\cdot \bar{u}\nabla u)$，积分得 $\frac{n}{2} = -\operatorname{Re}\langle x u, \nabla u\rangle_{L^2} \le |\langle x u, \nabla u\rangle_{L^2}| \le \|xu\|_{L^2}\|\nabla u\|_{L^2}$。要取等号，不仅要求向量场 $\nabla u$ 与 $x u$ 逐点复线性相关 $\nabla u = -\lambda x u$，还必须满足内积为负实数（虚部 $\operatorname{Im}\langle xu, \nabla u\rangle = 0 \implies \operatorname{Im}\lambda = 0$ 且 $\lambda = 2\alpha > 0$）！第 2 问：动量范数 $\|\nabla u(t)\|_{L^2} \equiv \|\nabla u_0\|_{L^2}$ 守恒，而位置宽度随 $\sigma(t) = \sigma\sqrt{1 + 4t^2/\sigma^4}$ 膨胀；从第 1 问取等条件看，$t \neq 0$ 时式 (8.28) 演化出了非平凡二次啾频相位 $e^{i\beta(t)|x|^2}$，破坏了“实比例系数”条件——位置 $x$ 与局部动量 $2\beta x$ 产生了经典正相关协方差！

---

### 【第二梯度：几何结构与先验估计证明】

**习题 8.3（伽利略共形生成元 $J(t) = x + 2it\nabla$、伪共形守恒律与 $L^p$ 无界性反例）**
考察全空间自由薛定谔算子 $\mathcal{L} := i\partial_t + \Delta$。
1. 定义含时一阶向量微分算子 $J(t) := x + 2it\nabla = (x_1 + 2it\partial_{x_1}, \dots, x_n + 2it\partial_{x_n})$。验证算子精确对易关系 $[\mathcal{L}, J(t)] = 0$，以及代数分解恒等式

$$
J(t) f(x) = 2it\, e^{i\frac{|x|^2}{4t}} \nabla\!\left( e^{-i\frac{|x|^2}{4t}} f(x) \right), \qquad \forall t \neq 0.
$$

由此证明：若 $u_0 \in L^2(\mathbb{R}^n)$ 且 $|x|u_0 \in L^2(\mathbb{R}^n)$，则解 $u(t) = e^{it\Delta}u_0$ 对一切 $t \in \mathbb{R}$ 满足**伪共形动量守恒律** $\|J(t) u(t)\|_{L^2(\mathbb{R}^n)} = \|x u_0\|_{L^2(\mathbb{R}^n)}$，并在 $n=1$ 时结合一维 Gagliardo–Nirenberg 不等式 $\|v\|_{L^\infty(\mathbb{R})}^2 \le 2\|v\|_{L^2(\mathbb{R})}\|v'\|_{L^2(\mathbb{R})}$，不借助基本解卷积直接证出衰减界 $\|u(t)\|_{L^\infty(\mathbb{R})} \le |t|^{-1/2} \|u_0\|_{L^2}^{1/2} \|x u_0\|_{L^2}^{1/2}$！
2. 固定非零时刻 $t_0 > 0$ 及指标 $1 \le p < 2$。构造一列高斯型光滑初值 $\{u_{0,R}\}_{R \ge 1} \subset \mathcal{S}(\mathbb{R}^n)$，使得 $\sup_{R \ge 1} \|u_{0,R}\|_{L^p(\mathbb{R}^n)} < \infty$，但当 $R \to \infty$ 时 $\|e^{it_0\Delta} u_{0,R}\|_{L^p(\mathbb{R}^n)} \to +\infty$（从而严格证伪 $p < 2$ 时 $e^{it_0\Delta}$ 在 $L^p \to L^p$ 上的有界性；再由对偶性一并证伪 $p > 2$ 时的 $L^p \to L^p$ 有界性）。

> **【思路提示】** 第 1 问：直接对测试函数展开 $(i\partial_t + \Delta)(x f + 2it\nabla f)$，利用 $\Delta(x f) = x\Delta f + 2\nabla f$ 与 $i\partial_t(2it\nabla f) = -2\nabla f + 2it\nabla(i\partial_t f)$ 见证 $\pm 2\nabla f$ 完美对消！既然 $J(t)u(t)$ 仍满足自由薛定谔方程且初值 $J(0)u(0) = x u_0$，由 $L^2$ 幺正守恒立得 $\|J(t)u(t)\|_{L^2} = \|x u_0\|_{L^2}$。令 $v(x,t) = e^{-i|x|^2/(4t)} u(x,t)$，则 $|v| = |u|$ 且 $2|t|\|\partial_x v\|_{L^2} = \|J(t)u\|_{L^2} = \|x u_0\|_{L^2}$，代入一维 Gagliardo–Nirenberg 不等式即成！第 2 问：连啾频聚焦都无需动用，最朴素的窄高斯波包色散展宽本身便足以撑爆 $L^p$（$1 \le p < 2$）范数！直接取宽度为 $\sigma = R^{-1}$ 的窄高斯序列 $u_{0,R}(x) := R^{n/p} e^{-R^2 |x|^2 / 2}$，其初始范数 $\|u_{0,R}\|_{L^p(\mathbb{R}^n)} = (2\pi/p)^{\frac{n}{2p}}$ 与 $R$ 完全无关；代入精确解式 (8.28)，当 $R \to \infty$ 时，在 $t = t_0 > 0$ 处空间宽度剧烈膨胀至 $\sigma(t_0) = R^{-1}\sqrt{1 + 4t_0^2 R^4} \asymp 2t_0 R$，振幅因子缩为 $R^{n/p}(1 + 4t_0^2 R^4)^{-n/4} \asymp (2t_0)^{-n/2} R^{\frac{n}{p} - n}$，故演化后范数 $\|e^{it_0\Delta} u_{0,R}\|_{L^p(\mathbb{R}^n)} \asymp R^{\frac{n}{p} - n} \cdot \sigma(t_0)^{n/p} \asymp R^{n\left(\frac{2}{p} - 1\right)}$——只要 $1 \le p < 2$，指数 $\frac{2}{p} - 1 > 0$，令 $R \to \infty$ 立即发散至 $+\infty$！再由伴随算子对偶性 $(e^{it_0\Delta})^* = e^{-it_0\Delta}$，立知对一切 $2 < q \le \infty$ 算子在 $L^q \to L^q$ 上同样无界。

**习题 8.4（一维线性 KdV 方程的 $t^{-1/3}$ 衰减与整整 $1$ 阶导数的 Kato 局部平滑恒等式！）**
考察一维全直线上线性三阶色散初值问题 $\partial_t u + \partial_x^3 u = 0$，$u(x,0) = u_0(x)$（$(x,t) \in \mathbb{R}\times\mathbb{R}$）。
1. 利用 `§8.4.1` 导出的自相似基本解 $E(x,t) = (3t)^{-1/3}\operatorname{Ai}(x/(3t)^{1/3})$（$t > 0$）以及式 (8.48) 给出的 Airy 函数在全直线 $\mathbb{R}$ 上的全局有界性 $\|\operatorname{Ai}\|_{L^\infty(\mathbb{R})} < \infty$，证明 $L^1 \to L^\infty$ 与 $L^{p'} \to L^p$（$2 \le p \le \infty$）色散衰减估计：

$$
\|u(\cdot, t)\|_{L^p(\mathbb{R})} \le C_p |t|^{-\frac{1}{3}\left(1 - \frac{2}{p}\right)} \|u_0\|_{L^{p'}(\mathbb{R})}, \qquad \forall t \neq 0.
$$

2. 模仿定理 8.3 的时间傅里叶 Plancherel 方法，利用三次色散关系 $\omega(\xi) = -\xi^3$ 在**整条实轴 $\mathbb{R} \to \mathbb{R}$ 上构成全局严格单调双射**这一绝佳性质，证明：对一切 $u_0 \in L^2(\mathbb{R})$ 及**每一个**空间点 $x \in \mathbb{R}$，无需任何正负频拆分或不等式放缩，恒成立**精确局部一阶导数平滑恒等式**：

$$
\int_{-\infty}^{\infty} |\partial_x u(x, t)|^2\,dt = \frac{1}{3}\|u_0\|_{L^2(\mathbb{R})}^2!
$$

并从群速度 $v_g(\xi) = -3\xi^2$ 推算高频波穿窗驻留时间 $\Delta t(\xi)$，解释为何三阶色散方程局部白赚了 $1$ 阶导数，而二阶薛定谔方程只赚到 $1/2$ 阶导数（一般 $m$ 阶色散算子局部白赚 $\frac{m-1}{2}$ 阶导数！）。

> **【思路提示】** 第 1 问：由全局有界性 $|E(x,t)| \le \|\operatorname{Ai}\|_{L^\infty} (3|t|)^{-1/3}$，Young 卷积不等式立得 $L^1 \to L^\infty$ 界，再与 $\|u(t)\|_{L^2} = \|u_0\|_{L^2}$ 做 Riesz–Thorin 插值（权重 $\theta = 1 - 2/p$）即得幂次 $-\frac{1}{3}(1-2/p)$。第 2 问：写出 $\partial_x u(x,t) = \frac{1}{2\pi}\int_{\mathbb{R}} e^{i(x\xi + t\xi^3)} (i\xi)\hat{u}_0(\xi)\,d\xi$，全局双射换元 $\tau = \xi^3 \in \mathbb{R}$，则 $\xi = \tau^{1/3}$ 且 $d\xi = \frac{1}{3}|\tau|^{-2/3} d\tau$，被积振幅为 $\frac{i}{3}|\tau|^{-1/3}\operatorname{sgn}(\tau) e^{ix\tau^{1/3}}\hat{u}_0(\tau^{1/3})$；对时间 $t$ 用 Plancherel 定理平方积分后因子 $\frac{1}{9}|\tau|^{-2/3} d\tau = \frac{1}{3}d\xi$，一行算出精确常数 $\frac{1}{3}$！物理上 $m$ 阶色散 $\omega \sim \xi^m$ 的群速度 $\sim |\xi|^{m-1}$，穿窗时间 $\Delta t \sim |\xi|^{-(m-1)}$，时间平方积分乘上 $|\xi|^{m-1}$ 恰好赚取 $\frac{m-1}{2}$ 阶导数。

**习题 8.5（相对论 Klein–Gordon 方程的双曲面曲率与因果锥内 $t^{-n/2}$ 稳相渐近）**
设质量参数 $m > 0$，光速归一化为 $c = 1$，考察 $\mathbb{R}^n \times (0, \infty)$ 上的 Klein–Gordon 初值问题 $\partial_t^2 u - \Delta u + m^2 u = 0$，$u(x,0) = 0$，$\partial_t u(x,0) = g(x) \in C_c^\infty(\mathbb{R}^n)$。
1. 用傅里叶变换写出精确解 $u(x,t) = \operatorname{Im}\left[\frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} e^{i(x\cdot\xi - t\sqrt{|\xi|^2 + m^2})} \frac{-\hat{g}(\xi)}{\sqrt{|\xi|^2 + m^2}}\,d\xi\right]$（注意验证 $t=0$ 处导数符号！），并计算正频双曲面 $\omega(\xi) = \sqrt{|\xi|^2 + m^2}$ 的色散曲率张量 $D_\xi^2 \omega(\xi)$ 及其行列式 $\det D_\xi^2 \omega(\xi)$。
2. 固定观测射线速度向量 $v = x/t \in \mathbb{R}^n$。证明：当 $|v| > 1$（类空区，洛伦兹光锥外部）时稳相方程 $\nabla_\xi\omega(\xi) = v$ 无解（结合有限传播速度实则 $u$ 在支撑平移光锥外恒为零）；当 $|v| < 1$（严格类时区，光锥内部）时，存在唯一驻点 $\xi_*(v) = \frac{m v}{\sqrt{1 - |v|^2}}$，并应用定理 8.4 导出光锥内部给定射线 $x = vt$（$|v| \le 1 - \delta$）上的大时间 $t^{-n/2}$ 主导渐近项（对比第 7 章无质量波动方程 $m=0$ 的 $t^{-(n-1)/2}$ 衰减与奇维内部清零惠更斯现象，体会静止质量 $m > 0$ 如何赋予径向色散曲率并打破强惠更斯原理！）。

> **【思路提示】** 第 1 问：注意 $\frac{\sin(t\omega)}{\omega} = -\frac{1}{\omega}\operatorname{Im}(e^{-it\omega})$；求导得 $\nabla_\xi\omega = \frac{\xi}{\omega}$，$D_\xi^2\omega(\xi) = \frac{1}{\omega}\left(I_n - \frac{\xi\otimes\xi}{\omega^2}\right)$。在以 $\frac{\xi}{|\xi|}$ 为第一基向量的正交标架下，$D_\xi^2\omega$ 对角化为 $\operatorname{diag}\!\left(\frac{m^2}{\omega^3}, \frac{1}{\omega}, \dots, \frac{1}{\omega}\right)$（请看：当 $m \to 0$ 时径向特征值 $\frac{m^2}{\omega^3} \to 0$ 退化回波动光锥！而只要 $m > 0$，该特征值严格为正！），连乘即得 $\det D_\xi^2\omega(\xi) = m^2 (|\xi|^2 + m^2)^{-(n+2)/2} > 0$。第 2 问：由 $\frac{\xi_*}{\sqrt{|\xi_*|^2+m^2}} = v$ 平方解出 $|\xi_*|^2 = \frac{m^2|v|^2}{1-|v|^2}$，此时 $\omega(\xi_*) = \frac{m}{\sqrt{1-|v|^2}}$，驻点相位 $t(v\cdot\xi_* - \omega(\xi_*)) = -m t\sqrt{1 - |v|^2} = -m\sqrt{t^2 - |x|^2}$（恰为闵可夫斯基固有时 $\tau_{\text{proper}} = \sqrt{t^2 - |x|^2}$！），代入式 (8.39) 即可写出极其优美的相对论协变渐近公式。

**习题 8.6（四分之一 Talbot 时刻的正交相位拷贝与高斯和手算实践）**
考察圆环 $\mathbb{T} = \mathbb{R}/(2\pi\mathbb{Z})$ 上的自由薛定谔方程 $i\partial_t u + \partial_x^2 u = 0$。
1. 取四分之一 Talbot 复现时刻 $t = \frac{\pi}{2} = 2\pi\cdot\frac{1}{4}$（即 $p = 1, q = 4$）。利用式 (8.55) 逐一手算出 $\ell = 0, 1, 2, 3$ 四个广义二次高斯和 $G(-1, \ell; 4)$ 的精确复数值，从而证明对**任意**初值 $u_0 \in L^2(\mathbb{T})$ 恒有：

$$
u\!\left(x, \frac{\pi}{2}\right) = \frac{1 - i}{2}\,u_0(x) + \frac{1 + i}{2}\,u_0(x - \pi).
$$

2. 假设初值 $u_0(x)$ 与其半圈平移 $u_0(x - \pi)$ 的支集存在重叠（从而 $|u(x, \pi/2)|^2$ 展开时会出现交叉干涉项）。直接验证上述公式自动保证 $\|u(\cdot, \pi/2)\|_{L^2(\mathbb{T})}^2 = \|u_0\|_{L^2(\mathbb{T})}^2$，并解释两个复系数 $\frac{1-i}{2}$ 与 $\frac{1+i}{2}$ 在复平面上的几何夹角如何消除全局交叉积分！

> **【思路提示】** 第 1 问：直接按 $r = 0, 1, 2, 3$ 求和，利用 $r^2 \equiv 0, 1, 0, 1 \pmod 4$，故 $e^{-i\frac{\pi}{2}r^2}$ 依次取 $1, -i, 1, -i$；乘上 $e^{i\frac{\pi}{2}\ell r}$ 求和即得 $G(-1,0;4) = \frac{1-i}{2}$，$G(-1,2;4) = \frac{1+i}{2}$，$G(-1,1;4) = G(-1,3;4) = 0$（印证定理 8.5 中 $q \equiv 0 \pmod 4$ 偶位存活、奇位消光！）。第 2 问：注意两个权重复数的内积 $\left(\frac{1-i}{2}\right)\overline{\left(\frac{1+i}{2}\right)} = \frac{(1-i)^2}{4} = -\frac{i}{2}$ 是**纯虚数**（两者在复平面严格正交，相位差 $90^\circ$）！而积分 $\int_{\mathbb{T}} u_0(x)\overline{u_0(x-\pi)}\,dx$ 在周期平移 $y = x - \pi$（注意 $x - 2\pi \equiv x$）下满足共轭对称，实为**实数**！纯虚权重乘以实空间互相关积分再取两倍实部 $2\operatorname{Re}\!\left(-\frac{i}{2} \int u_0(x)\overline{u_0(x-\pi)}\,dx\right) \equiv 0$，交叉能量恒为零！

---

### 【第三梯度：数值算法思想与计算探索】

**习题 8.7（为什么显式欧拉必死而 Crank–Nicolson 永生？薛定谔差分格式的幺正性与伪色散分析）**
在周期网格 $x_j = j\Delta x$（$j = 0, \dots, N-1$）上，记二阶中心差分算子为 $(D_h^2 U)_j := \frac{U_{j+1} - 2U_j + U_{j-1}}{\Delta x^2}$。我们比较求解 $i\partial_t u + \partial_x^2 u = 0$ 的三种时间步进格式（时间步长 $\Delta t > 0$）：
- 格式 A（显式前向欧拉）：$\frac{U^{n+1} - U^n}{\Delta t} = i D_h^2 U^n$；
- 格式 B（隐式后向欧拉）：$\frac{U^{n+1} - U^n}{\Delta t} = i D_h^2 U^{n+1}$；
- 格式 C（Crank–Nicolson 隐式中点凯莱变换）：$\frac{U^{n+1} - U^n}{\Delta t} = \frac{i}{2} D_h^2\big(U^{n+1} + U^n\big)$。

1. 代入离散傅里叶模态 $U_j^n = \big(g(k)\big)^n e^{ik x_j}$，分别求出三种格式的放大因子 $g_{\mathrm{A}}(k), g_{\mathrm{B}}(k), g_{\mathrm{C}}(k)$ 及其模长 $|g(k)|$。证明：**无论把时间步长 $\Delta t$ 取得多么微小，显式欧拉格式 A 对一切非零频率都无条件指数发散（$|g_{\mathrm{A}}(k)| > 1$），隐式欧拉格式 B 都人为耗散吞噬量子概率（$|g_{\mathrm{B}}(k)| < 1$），唯独 Crank–Nicolson 格式 C 对任意 $\Delta t > 0$ 恒满足 $|g_{\mathrm{C}}(k)| \equiv 1$（离散幺正严格守恒！）**。
2. 尽管格式 C 完美保 $L^2$ 范数，但请写出其等效离散色散关系 $\omega_{\mathrm{CN}}(k) := -\frac{\arg g_{\mathrm{C}}(k)}{\Delta t}$，与连续真实色散 $\omega(k) = k^2$ 作泰勒对比，求出最高波数 $k_{\max} = \frac{\pi}{\Delta x}$（锯齿网格模）处的离散群速度 $\omega'_{\mathrm{CN}}(k_{\max})$！由此解释：用有限差分模拟方波初值时，为什么在跳跃间断后方总会拖出一串根本不往前走的原地驻留高频伪涟漪？

> **【思路提示】** 第 1 问：记实数 $\lambda_h(k) := \frac{4}{\Delta x^2}\sin^2\!\left(\frac{k\Delta x}{2}\right) \ge 0$，则 $D_h^2 e^{ikx_j} = -\lambda_h(k) e^{ikx_j}$。立得 $g_{\mathrm{A}} = 1 - i\Delta t\lambda_h$（模方 $1 + (\Delta t\lambda_h)^2 > 1$，虚轴切线外漂！），$g_{\mathrm{B}} = (1 + i\Delta t\lambda_h)^{-1}$（模方 $< 1$，内缩耗散！），而 $g_{\mathrm{C}} = \frac{1 - \frac{i}{2}\Delta t\lambda_h}{1 + \frac{i}{2}\Delta t\lambda_h}$ 恰为将实数映上复单位圆的 **Cayley 幺正变换**，分子分母互为复共轭故 $|g_{\mathrm{C}}(k)| \equiv 1$！第 2 问：$\omega_{\mathrm{CN}}(k) = \frac{2}{\Delta t}\arctan\!\left(\frac{1}{2}\Delta t\lambda_h(k)\right) = k^2\left(1 - \frac{1}{12}k^2\Delta x^2 - \frac{1}{12}k^4 \Delta t^2 + \cdots\right)$；在奈奎斯特边界 $k_{\max} = \pi/\Delta x$ 处，$\lambda_h'(k_{\max}) = \frac{2}{\Delta x}\sin(\pi) = 0 \implies \omega'_{\mathrm{CN}}(k_{\max}) = 0$！真实薛定谔方程中跑得最快（$v_g = 2\pi/\Delta x$）的锯齿高频波，在有限差分网格上群速度竟然被彻底冻死为零，滞留在间断点原地形成顽固的数值色散伪影（这正是本章 `§8.4.2` 坚持采用傅里叶谱方法的核心原因，详见第 30 章 `§30.1`）。

**习题 8.8（计算探索：二维有限能量自弯曲 Airy 光束与圆对称“突然自聚焦”环形波包）**
将一维 Berry–Balazs Airy 波包推广至二维横截面平面 $(x_1, x_2) \in \mathbb{R}^2$ 上傍轴光学薛定谔方程 $i\partial_t u + (\partial_{x_1}^2 + \partial_{x_2}^2) u = 0$：
1. 利用空间分离变量性质，写出二维有限能量乘积初值 $u_0(x_1, x_2) = \operatorname{Ai}(x_1)e^{\varepsilon x_1}\,\operatorname{Ai}(x_2)e^{\varepsilon x_2}$（取 $\varepsilon = 0.08$）在 $t \ge 0$ 时的精确解析解，说明主亮斑在三维空间 $(x_1, x_2, t)$ 中沿着哪条空间抛物线轨迹弯曲加速，并说明如果我们在 $t = 0$ 时人为用一个不透明圆盘遮挡抹去主亮瓣（测试 Airy 光束著名的**“自愈合 Self-Healing”**特性！），为什么演化片刻后主亮瓣会在下游重新自动生长出来？
2. 设计二维 FFT 谱演化实验探索圆对称径向 Airy 环形初值 $v_0(r) = \operatorname{Ai}(r_0 - r)\,e^{\varepsilon(r_0 - r)}$（其中 $r = \sqrt{x_1^2 + x_2^2}$，大半径 $r_0 = 15$，$\varepsilon = 0.05$）：从 `§8.4.1` 的焦散光线几何预测这圈空心圆环在 $t > 0$ 时如何沿抛物径向轨迹 $r(t) \approx r_0 - t^2$ 向圆心同步内缩，并在临界时刻 $t_{\text{focus}} \approx \sqrt{r_0}$ 爆发式汇聚成高强度轴上焦点（光学界著名的 **Abruptly Autofocusing Beam**，即使在线性介质中也能在抵达靶点前保持低强度、抵达瞬间猛烈聚焦！）。

> **【思路提示】** 第 1 问：若 $u_0(x_1, x_2) = f_0(x_1) g_0(x_2)$，由于 $\Delta = \partial_{x_1}^2 + \partial_{x_2}^2$ 两正交方向算子对易，精确解即为两个一维解式 (8.50) 的乘积 $u(x_1, x_2, t) = u^\varepsilon(x_1, t) u^\varepsilon(x_2, t)$，主亮斑沿对角抛物线 $(x_1(t), x_2(t)) = (t^2, t^2)$ 以加速度 $2\sqrt{2}$ 偏转！至于“遮挡自愈合”几何机制：由图 8.7(a) 的直线焦散包络原理，$t > t_1$ 时刻位于主峰 $x = t^2$ 处的能量并非来自 $t=0$ 时的旧主峰 $y \approx 0$，而是来自 $t=0$ 时位于负半轴深处 $y = -t^2 \ll 0$ 的振荡侧瓣直线传播补给！因此遮挡 $y \approx 0$ 的主峰丝毫无损下游来自远方侧瓣的焦散重建！第 2 问：外环 $r \approx r_0$ 朝向圆心内侧摆放 Airy 主瓣，所有径向方位角 $\theta \in [0, 2\pi)$ 的抛物弯曲包络同步指向轴心 $r = 0$，结合二维圆环向心收缩的几何面积浓缩因子 $r^{-1/2}$，在 $t \approx \sqrt{r_0}$ 处实现线性无非线性介质下的峰值强度数十倍跃升。
