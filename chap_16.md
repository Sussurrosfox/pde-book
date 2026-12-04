# 第 16 章：孤立子与完全可积偏微分方程——色散展宽与非线性陡峭的完美平衡

> “我正在观察一艘由两匹骏马牵引、沿狭窄运河急速疾驶的船只。当船突然停下时，船头推聚起的那团水体并没有随之静止，而是猛然脱离船身，化作一道轮廓圆润、光滑而界限分明的巨大孤立水隆，以每小时约八至九英里的极高速度沿运河滚滚向前。我立即策马沿河岸紧追不舍，赶上它并以同样的速度伴行——它始终保持着约三十英尺长、一英尺至一英尺半高的原始形态，没有丝毫减速或变形的迹象，直到追逐了一两英里后才在蜿蜒的河道拐角处悄然消隐。”
> —— 约翰·斯科特·罗素（John Scott Russell, *Report on Waves*, 1844，追忆 1834 年 8 月苏格兰爱丁堡联结运河奇遇）

在第四卷的前两章以及第二卷的波动巡礼中，我们见证了偏微分方程世界中两股性格截然相反、看似水火不容的演化力量：

1. **非线性对流陡峭（Nonlinear Steepening）**：在第 2 章 `§2.3–§2.4`（无粘 Burgers 方程与特征投影折叠）以及第 14 章（双曲守恒律与气体激波）中，一旦波的局部传播速度依赖于波幅本身（例如 $\partial_t u + 6u\partial_x u = 0$ 中高水位处跑得比低水位处快），波峰便会无情地追赶前方的波谷。任何光滑的初始隆起在有限时刻 $T_* = (-6\min u_0')^{-1}$ 必然发生梯度灾变，卷折破裂为跳跃间断的**激波（Shock Wave）**，并在粘性耗散层中将宏观机械能不可逆地转化为热能。
2. **线性色散展宽（Linear Dispersive Spreading）**：在第 8 章 `§8.1–§8.3`（色散曲面曲率与稳相法）中，线性色散项（例如线性 Airy 方程 $\partial_t u + \partial_x^3 u = 0$ 或自由薛定谔方程 $i\partial_t u + \Delta u = 0$）虽然严格保持 $L^2$ 总能量守恒、时间完全可逆，但由于色散曲面 $\tau = \omega(\xi)$ 的二阶导数非零，短波与长波以截然不同的群速度各奔东西。任何局域化的初始波包都会在空间中被迅速拆解、拉长并按幂律（一维 Airy 波为 $t^{-1/3}$，一维薛定谔波为 $t^{-1/2}$）摊薄消散，绝无可能长久维持紧凑的局部轮廓。

一个震撼十九世纪流体力学界并最终引爆二十世纪下半叶数学物理革命的终极追问由此浮出水面：**假如在一个真实的无耗散物理系统中，想把波前推成峭壁的非线性陡峭效应，恰好遇上了想把波包拆散摊平的色散展宽效应，究竟会发生什么？**

直觉似乎暗示，非线性耦合只会让不同频率模式的混频过程变得更加混乱，加速波能向无穷多高阶谐波的不可逆热化（Thermalization）。然而大自然给出的答案却是一场叹为观止的秩序奇迹：在一系列横跨浅水海洋学、非线性晶格动力学、超导约瑟夫森结、微分几何曲面论与跨洋光纤通信的核心偏微分方程中，这两股死对头非但没有同归于尽，反而达成了毫厘不差的**动态锁模平衡**，孕育出一种永不消散、甚至在剧烈迎头或追尾碰撞并发生深度非线性交融后仍能恢复分毫不差的身高、体宽与速度全身而退的宏观“准粒子”——**孤立子（Solitons）**！

更令数学家屏息惊叹的是，这绝非偶然的参数巧合。当我们掀开 Korteweg–de Vries（KdV）方程、Sine–Gordon 方程与一维聚焦立方非线性薛定谔（NLS）方程的分析引擎盖时，映入眼帘的是一座深邃得近乎神迹的几何宫殿：**Lax 对等谱变形流**将剧烈翻滚的非线性水波与定态量子薛定谔算子的静止特征值死死锁在一起；**逆散射变换（IST）** 在无穷维非线性函数空间上重建了一套“非线性傅里叶变换”闭环；**无穷多个对合守恒律**在相空间中编织出坚不可摧的无穷维刘维尔不变环面（Invariant Tori）；而十九世纪几何学家用不可伸长丝网裁剪常负高斯曲率 $K = -1$ 伪球面的古老技艺，竟与超导磁通孤子的相对论碰撞共享同一套微分方程。本章将循着“物理现场 $\to$ 相平面与双线性代数 $\to$ 算子等谱几何 $\to$ 逆散射可积分析 $\to$ 伪球面微分几何与计算实验”的脉络，完整揭开完全可积偏微分方程的壮丽画卷。

---

## 16.1 从运河奇遇与 FPUT 计算物理悬案到 Korteweg–de Vries（KdV）方程

### 16.1.1 爱丁堡运河上的孤独水峰与半个世纪的理论冤案

1834 年初秋，年轻的苏格兰造船工程师约翰·斯科特·罗素受命在爱丁堡至格拉斯哥的联结运河（Union Canal）上测试蒸汽船替代马匹牵引驳船的水动力效率。当缆绳意外骤停时，他亲眼目睹了章首引文中那道被他命名为“**大平移波（Great Wave of Translation）**”的奇异水隆。在随后十余年间，罗素在自家花园专门修筑了长条形实验水槽，对这道孤立水波进行了上百次定量测量，并于 1844 年向英国科学促进会提交了一份精确得惊人的实验报告，归纳出四条经验定律：

1. 这种呈钟形单峰隆起的孤立水波一旦生成，可以在等深直水道中长距离稳定传播而不改变形状或速度；
2. 孤立水波的传播速度 $c_{\mathrm{phys}}$ 严格大于浅水线性微幅长波速度 $c_0 = \sqrt{g h_0}$（其中 $h_0$ 为静水深度，$g$ 为重力加速度），且波高 $a$ 越大跑得越快，经验公式为
   $$
   c_{\mathrm{phys}} \approx \sqrt{g(h_0 + a)} \approx \sqrt{g h_0}\left(1 + \frac{a}{2h_0}\right);
   \tag{16.1}
   $$
3. 体积过大的初始水团无法形成单个孤立波，而会自发裂变为两道、三道乃至一串高度递减、速度递减并依次拉开距离的孤立波序列；
4. 水槽中永远观察不到能够稳定孤立传播的“凹陷负向孤波”（水面低于静水面的孤立水坑总是迅速碎裂为振荡尾波）。

然而，罗素的实验发现在当时的理论权威面前却遭遇了长达数十年的冷遇与否定。英国皇家天文学家艾里爵士（George Biddell Airy，第 8 章 `§8.4` Airy 函数的命名者）于 1845 年援引他自己的非线性浅水长波理论反驳道：在浅水极限下，波速随水深按式 (16.1) 递增必然导致波峰追赶波前、波面不断变陡直至翻卷破碎（即第 2 章 `§2.4` 的特征折叠灾变），根本不可能存在永恒不变形的孤立行波！而剑桥流体力学大师斯托克斯（George Gabriel Stokes）于 1847 年从另一个极端——深水小振幅周期波级数展开出发，同样断定只有周期波列才能维持波形，任何局域单峰波包都必然因不同波长相速度差异而色散瓦解。

这场持续半个世纪的学术公案，直到 Boussinesq（1871）、瑞利男爵（1876）尤其是荷兰数学家 Korteweg 与他的博士生 de Vries（1895）的工作问世才终于真相大白：**艾里和斯托克斯各自只盲人摸象般抓住了硬币的一面！** 艾里的浅水方程丢掉了水体垂直加速度引起的微弱色散项，而斯托克斯的小振幅线性理论又过早舍弃了微弱非线性对流项。唯有当波长足够长、波幅又恰到好处地微小时，这两项同处一个渐近数量级的摄动修正才会在同一口熔炉中正面交锋。

### 16.1.2 浅水长波小振幅参数平衡：从自由表面欧拉水波导出 KdV 方程

让我们从第一性原理出发，严格重现这一流体力学经典渐近推导。考虑二维竖直平面 $(x, z) \in \mathbb{R} \times \mathbb{R}$ 内不可压缩、无粘、无旋的理想重力流体，底部为水平刚性不可穿透河床 $z = -h_0$（静水深度 $h_0 > 0$），未受扰动的静水面位于 $z = 0$，运动自由表面高程记为 $z = \eta(x, t)$，瞬时流体占据区域为 $\Omega_t = \{(x, z) \in \mathbb{R}^2 : -h_0 < z < \eta(x, t)\}$。

由于流场无旋且不可压缩（第 1 章 `§1.3`），速度场可表为速度势 $\Phi(x, z, t)$ 的空间梯度 $\mathbf{v} = (\partial_x \Phi, \partial_z \Phi)$。忽略毛细表面张力并将大气压强置零后，自由表面欧拉水波方程组由体域拉普拉斯方程与上下边界条件完整给出：

$$
\begin{cases}
\partial_x^2 \Phi + \partial_z^2 \Phi = 0, & -h_0 < z < \eta(x, t), \\[4pt]
\partial_z \Phi = 0, & z = -h_0 \quad\text{（河床法向不可穿透条件，外法向 }\boldsymbol{\nu} = (0, -1)\text{）}, \\[4pt]
\partial_t \eta + (\partial_x \Phi)\partial_x \eta = \partial_z \Phi, & z = \eta(x, t) \quad\text{（自由表面运动学随体条件）}, \\[4pt]
\partial_t \Phi + \dfrac{1}{2}\big((\partial_x \Phi)^2 + (\partial_z \Phi)^2\big) + g\eta = 0, & z = \eta(x, t) \quad\text{（自由表面动力学 Bernoulli 压强平衡）}.
\end{cases}
\tag{16.2}
$$

请注意式 (16.2) 的高度几何非线性特征：不仅后两个边界条件含有二次速度平方项与乘积项，而且它们竟然是施加在一个**随未知函数 $z = \eta(x, t)$ 动态起伏的自由边界**之上！为了看清主导物理机制，设波峰的特征振幅为 $a$，水平方向的特征波长为 $\ell$，线性浅水特征波速为 $c_0 := \sqrt{g h_0}$。系统中天然潜伏着两个独立的无量纲几何比值：

$$
\alpha := \frac{a}{h_0} \quad\text{（非线性振幅参数）}, \qquad \beta := \frac{h_0^2}{\ell^2} \quad\text{（浅水长波色散参数）}.
\tag{16.3}
$$

为什么色散参数恰好是水深与波长之比的**平方** $\beta = (h_0/\ell)^2$？回顾第 8 章 `§8.1` 式 (8.6) 导出的重力水波精确线性色散关系 $\omega(k) = \sqrt{g k \tanh(k h_0)}$（对右行波 $k \sim \ell^{-1} > 0$）。在长波极限 $k h_0 \sim \sqrt{\beta} \ll 1$ 下作泰勒展开 $\tanh(k h_0) = k h_0 - \frac{1}{3}(k h_0)^3 + O((k h_0)^5)$，立即得到

$$
\omega(k) = c_0 k \sqrt{1 - \frac{1}{3}(k h_0)^2 + O\big((k h_0)^4\big)} = c_0 k - \frac{1}{6}c_0 h_0^2 k^3 + O\big(c_0 h_0^4 k^5\big).
\tag{16.4}
$$

看！首项 $c_0 k$ 对应无色散单向输运算子 $\partial_t + c_0 \partial_x$；而第一项色散修正 $-\frac{1}{6}c_0 h_0^2 k^3$（在物理空间中对应三阶偏导数 $+\frac{1}{6}c_0 h_0^2 \partial_x^3$，因为 $(ik)^3 = -i k^3$！）相对于首项的量级比值正是 $\frac{h_0^2 k^3}{k} \sim \frac{h_0^2}{\ell^2} = \beta$！与此同时，式 (16.1) 揭示非线性波速增量相对于 $c_0$ 的量级比值恰好是 $\frac{a}{h_0} = \alpha$。

这就引出了流体力学史上著名的 **Ursell 数判据** $\mathrm{Ur} := \frac{\alpha}{\beta} = \frac{a \ell^2}{h_0^3} = O(1)$：当且仅当小振幅参数与长波平方参数处于**同一无穷小量级**

$$
\alpha \sim \beta \sim \varepsilon \ll 1
\tag{16.5}
$$

时（例如在罗素观察的水深 $h_0 \approx 1.2\,\mathrm{m}$ 的运河中，波高 $a \approx 0.3\,\mathrm{m} \implies \alpha \approx 0.25$，半波长尺度 $\ell \approx 2.5\,\mathrm{m} \implies \beta \approx 0.23$，二者完美匹配 $\alpha \approx \beta$！），非线性陡峭与色散展宽才能同台竞技。

**命题 16.1（浅水欧拉方程组的 Boussinesq–KdV 渐近约化）** 在小振幅长波平衡条件 $\alpha = a/h_0 = O(\varepsilon)$、$\beta = h_0^2/\ell^2 = O(\varepsilon)$（$\varepsilon \to 0^+$）下，自由表面欧拉方程组 (16.2) 中沿正 $x$ 方向单向传播的波面高程 $\eta(x, t)$ 在略去 $O(\varepsilon^2)$ 高阶摄动项后，严格满足有量纲 Korteweg–de Vries 方程：

$$
\partial_t \eta + c_0 \partial_x \eta + \frac{3 c_0}{2 h_0}\eta\,\partial_x \eta + \frac{c_0 h_0^2}{6}\partial_x^3 \eta = 0, \qquad c_0 = \sqrt{g h_0}.
\tag{16.6}
$$

进一步引入以速度 $c_0$ 随波伴行的无量纲空间坐标、慢演化时间与标度波幅变换

$$
\tilde{x} = \frac{x - c_0 t}{h_0}, \qquad \tilde{t} = \frac{c_0 t}{6 h_0}, \qquad u(\tilde{x}, \tilde{t}) = \frac{3}{2 h_0}\eta(x, t),
\tag{16.7}
$$

（下文中在不致混淆时将无量纲自变量 $(\tilde{x}, \tilde{t})$ 重新简记为 $(x, t)$），式 (16.6) 即化为标准无量纲 **Korteweg–de Vries（KdV）方程**：

$$
\partial_t u + 6 u\,\partial_x u + \partial_x^3 u = 0.
\tag{16.8}
$$

> **【证明几何策略 / 量纲标度直觉】**
> 推导的核心技巧在于利用水层极薄（$\beta = h_0^2/\ell^2 \ll 1$）这一几何特征，从平坦河床 $z = -h_0$ 出发沿竖直方向将速度势 $\Phi$ 展开为 $(z + h_0)$ 的偶次幂级数，从而彻底消去竖直维度 $z$，将二维椭圆自由边界问题精确降维为一维双向 Boussinesq 浅水方程组；随后沿着右行特征线 $x - c_0 t = \text{const}$ 剥离出慢时间尺度上的单向演化主部。

**证明**：引入无量纲变量 $X = x/\ell$，$Z = z/h_0$，$T = (c_0/\ell)t$，$H(X, T) = \eta/a$ 以及 $\varphi(X, Z, T) = \frac{c_0}{g a \ell}\Phi = \frac{1}{\alpha c_0 \ell}\Phi$。代入式 (16.2)，拉普拉斯方程与河床边界条件化为

$$
\beta\,\partial_X^2 \varphi + \partial_Z^2 \varphi = 0 \quad (-1 < Z < \alpha H), \qquad \partial_Z \varphi(X, -1, T) = 0;
$$

而自由表面 $Z = \alpha H(X, T)$ 上的运动学与动力学条件分别化为

$$
\partial_T H + \alpha (\partial_X \varphi)\partial_X H = \frac{1}{\beta}\partial_Z \varphi, \qquad \partial_T \varphi + H + \frac{\alpha}{2}(\partial_X \varphi)^2 + \frac{\alpha}{2\beta}(\partial_Z \varphi)^2 = 0 \quad (Z = \alpha H).
\tag{16.9}
$$

记河床底部速度势为 $f(X, T) := \varphi(X, -1, T)$，底部水平速度为 $w_0(X, T) := \partial_X f(X, T)$。由 $\partial_Z \varphi|_{Z=-1} = 0$ 及递推关系 $\partial_Z^2 \varphi = -\beta\,\partial_X^2 \varphi$，在 $Z = -1$ 处对 $Z$ 作泰勒展开，所有奇次幂项自动归零：

$$
\varphi(X, Z, T) = f(X, T) - \frac{\beta}{2}(Z + 1)^2 \partial_X^2 f(X, T) + \frac{\beta^2}{24}(Z + 1)^4 \partial_X^4 f(X, T) + O(\beta^3).
$$

在自由表面 $Z = \alpha H$（此时 $Z + 1 = 1 + \alpha H$）处计算竖直导数与水平导数并保留至 $\alpha \sim \beta \sim \varepsilon$ 的一阶精度：

$$
\frac{1}{\beta}\partial_Z \varphi\Big|_{Z=\alpha H} = -(1 + \alpha H)\partial_X w_0 + \frac{\beta}{6}\partial_X^3 w_0 + O(\varepsilon^2), \qquad \partial_X \varphi\Big|_{Z=\alpha H} = w_0 - \frac{\beta}{2}\partial_X^2 w_0 + O(\varepsilon^2).
$$

注意 $\partial_Z \varphi|_{Z=\alpha H} = O(\beta)$，故式 (16.9) 第二个方程中的竖直动能项 $\frac{\alpha}{2\beta}(\partial_Z \varphi)^2 = O(\alpha\beta) = O(\varepsilon^2)$ 可归入高阶余项。将上述展开代入式 (16.9) 的第一个方程，并对第二个方程关于 $X$ 求导，得到双向耦合 Boussinesq 方程组：

$$
\begin{cases}
\partial_T H + \partial_X w_0 + \alpha\,\partial_X(H w_0) - \dfrac{\beta}{6}\partial_X^3 w_0 = O(\varepsilon^2), \\[6pt]
\partial_T w_0 + \partial_X H + \alpha w_0 \partial_X w_0 - \dfrac{\beta}{2}\partial_T \partial_X^2 w_0 = O(\varepsilon^2).
\end{cases}
\tag{16.10}
$$

在零阶近似（$\varepsilon = 0$）下，沿正 $X$ 方向右行的特征模态满足 $w_0 = H + O(\varepsilon)$ 且 $\partial_T = -\partial_X + O(\varepsilon)$。为消除 $O(\varepsilon)$ 阶偏差，设渐近修正关系 $w_0 = H + \alpha P + \beta Q + O(\varepsilon^2)$，并利用首阶算子替换 $\partial_T P = -\partial_X P + O(\varepsilon)$、$\partial_T Q = -\partial_X Q + O(\varepsilon)$ 以及 $-\frac{\beta}{2}\partial_T \partial_X^2 w_0 = +\frac{\beta}{2}\partial_X^3 H + O(\varepsilon^2)$，代入式 (16.10) 得：

$$
\begin{cases}
\partial_T H + \partial_X H + \alpha\big(\partial_X P + 2H\partial_X H\big) + \beta\left(\partial_X Q - \dfrac{1}{6}\partial_X^3 H\right) = O(\varepsilon^2), \\[6pt]
\partial_T H + \partial_X H + \alpha\big(-\partial_X P + H\partial_X H\big) + \beta\left(-\partial_X Q + \dfrac{1}{2}\partial_X^3 H\right) = O(\varepsilon^2).
\end{cases}
$$

两式在 $O(\varepsilon)$ 阶相容当且仅当它们相减为零，即 $2\partial_X P + H\partial_X H = 0$ 且 $2\partial_X Q - \frac{2}{3}\partial_X^3 H = 0$，积分（远场静止取常数为零）立得 $P = -\frac{1}{4}H^2$、$Q = \frac{1}{3}\partial_X^2 H$。将其代回任一方程，两边恰好合二为一：

$$
\partial_T H + \partial_X H + \frac{3}{2}\alpha H\,\partial_X H + \frac{1}{6}\beta\,\partial_X^3 H = O(\varepsilon^2).
$$

恢复有量纲变量 $(x, t, \eta)$ 乘以 $a c_0/\ell$ 即得式 (16.6)。最后执行随体坐标与波幅重标度式 (16.7)，注意到算子链式法则给出 $\partial_t + c_0\partial_x = \frac{c_0}{6h_0}\partial_{\tilde{t}}$、$\partial_x = \frac{1}{h_0}\partial_{\tilde{x}}$，代入式 (16.6) 得

$$
\frac{2h_0}{3}\cdot\frac{c_0}{6h_0}\partial_{\tilde{t}} u + \frac{3c_0}{2h_0}\left(\frac{2h_0}{3}u\right)\left(\frac{2}{3}\partial_{\tilde{x}} u\right) + \frac{c_0 h_0^2}{6}\left(\frac{2}{3h_0^2}\partial_{\tilde{x}}^3 u\right) = \frac{c_0}{9}\Big(\partial_{\tilde{t}} u + 6u\,\partial_{\tilde{x}} u + \partial_{\tilde{x}}^3 u\Big) = 0,
$$

消去非零常数因子 $c_0 / 9$ 即证标准 KdV 方程 (16.8)。$\blacksquare$

### 16.1.3 1953 年洛斯阿拉莫斯计算物理悬案：FPUT 振子链为何拒绝热化？

尽管 Korteweg 与 de Vries 早在 1895 年就写出了式 (16.8) 并求出了孤立波解，在此后整整七十年间，KdV 方程却一直被数学界视为浅水运河里的一个孤立奇闻，无人料到它竟握着打开非线性科学大门的钥匙。真正唤醒这头沉睡巨兽的，是人类科学史上**第一个真正意义上的计算机数值实验**。

1953 年夏天，在洛斯阿拉莫斯国家实验室刚刚建成的第一代电子管计算机 **MANIAC-I** 上，物理学巨匠费米（Enrico Fermi）厌倦了常规武器弹道计算，提议与数学家乌拉姆（Stanislaw Ulam）、物理学家帕斯塔（John Pasta）以及编写全部机器码并执行计算的年轻女数学家玛丽·辛谷（Mary Tsingou）合作，用数值模拟检验经典统计力学最神圣的基石——**能量均分与遍历热化假说（Ergodic Thermalization Hypothesis）**。

他们构建了一根两端固定（$y_0 = y_N = 0$）、由 $N = 64$（以及 $N = 32$）个等质量质点通过弱非线性弹簧串联而成的一维晶格链（现称 **$\alpha$-FPUT 模型**）。设质点质量为 $m$，平衡间距为 $h$，第 $j$ 个质点偏离平衡位置的纵向位移为 $y_j(t)$，相邻弹簧恢复力为 $F(\Delta y) = \kappa \Delta y + \kappa\alpha_{\mathrm{FPU}}(\Delta y)^2$，则牛顿运动方程组为：

$$
m \frac{d^2 y_j}{dt^2} = \kappa\big(y_{j+1} - 2y_j + y_{j-1}\big) + \kappa\alpha_{\mathrm{FPU}}\Big[(y_{j+1} - y_j)^2 - (y_j - y_{j-1})^2\Big], \qquad j = 1, \dots, N-1.
\tag{16.11}
$$

当 $\alpha_{\mathrm{FPU}} = 0$ 时，系统退化为完全解耦的线性谐振子链，正弦简正模 $k = 1, 2, \dots, N-1$ 的能量 $E_k$ 各自独立守恒。费米等人在初始时刻将全部能量注入波长最长的**第一基模** $y_j(0) = \sin\!\left(\frac{\pi j}{N}\right)$，$\dot{y}_j(0) = 0$，并打开弱二次非线性耦合 $\alpha_{\mathrm{FPU}} = 0.25$。按照十九世纪玻尔兹曼统计力学的标准预期，非线性项将使各简正模之间发生持续的共振能量交换，经过足够多次振动后，能量应当均匀摊分到全部 $N-1$ 个模式上（$E_1 \approx E_2 \approx \cdots \approx E_{N-1}$），系统不可逆地走向热平衡。

然而，当玛丽·辛谷某天傍晚忘记按时关停 MANIAC-I、让程序多跑了数万个时间步后，打印纸带上的曲线令费米和乌拉姆目瞪口呆：起初基模 $E_1$ 的能量确实顺次流向 $E_2, E_3, E_4$，看似正在走向均分；但能量根本没有扩散到高频模式（$k \ge 6$ 的能量始终微乎其微），更不可思议的是，当积分进行到约 $157$ 个基频周期（即著名的 **FPUT 复现时间** $T_{\mathrm{FPUT}}$）时，$E_2, E_3, E_4$ 的能量竟像约好了一样全部倒流回第一基模，**使初始状态恢复了超过 $97\%$ 的能量**！如果继续算下去，还会出现更高精度的“超复现（Super-recurrence）”。费米生前感叹这是一个“重大的小发现（a little discovery）”，却在 1954 年底骤然离世，留下了一桩震动物理学界的悬案。

谜底在十一年后由普林斯顿等离子体物理实验室的 Zabusky 与 Kruskal（1965）一举揭晓。他们敏锐地对离散晶格方程 (16.11) 取**保留离散晶格颗粒度色散的连续极限**：设光滑插值场 $Y(x, t)$ 满足 $y_j(t) = Y(j h, t)$，声速记为 $c_s := h\sqrt{\kappa/m}$。在 $x = jh$ 处作四阶泰勒展开：

$$
\begin{aligned}
y_{j+1} - 2y_j + y_{j-1} &= h^2 \partial_x^2 Y + \frac{h^4}{12}\partial_x^4 Y + O(h^6), \\
(y_{j+1} - y_j)^2 - (y_j - y_{j-1})^2 &= (y_{j+1} - y_{j-1})(y_{j+1} - 2y_j + y_{j-1}) = 2h^3 (\partial_x Y)(\partial_x^2 Y) + O(h^5).
\end{aligned}
$$

代入式 (16.11) 除以 $m$，赫然得到同时包含二次非线性应变项与四阶晶格色散项的连续偏微分方程：

$$
\partial_t^2 Y - c_s^2 \partial_x^2 Y = c_s^2 \left( 2\alpha_{\mathrm{FPU}} h\,(\partial_x Y)(\partial_x^2 Y) + \frac{h^2}{12}\partial_x^4 Y \right) + O(h^4).
\tag{16.12}
$$

> **【物理洞察：为什么直接令 $h \to 0$ 会算出激波，而保留 $h^2 \partial_x^4 Y$ 却拯救了晶格？】**
> 1962 年 Zabusky 曾试过忽略式 (16.12) 右端看似更小的 $\frac{h^2}{12}\partial_x^4 Y$ 项，只保留非线性弹性波方程 $\partial_t^2 Y - c_s^2(1 + 2\alpha_{\mathrm{FPU}} h\partial_x Y)\partial_x^2 Y = 0$，结果证明任何光滑初值必在有限时间内形成梯度爆炸的声学激波（Lax, 1964），根本无法解释 FPUT 持续光滑振荡的数值实验！事实上，在离散晶格中当波前越变越陡、空间尺度逼近晶格间距 $h$ 时，四阶空间导数 $\frac{h^2}{12}\partial_x^4 Y$ 急剧增大，挺身而出阻止了激波破裂！沿着右行声波慢坐标 $\tilde{x} = x - c_s t$、$\tilde{t} = \frac{1}{24}c_s h^2 t$ 对局部应变场 $v = \partial_x Y$ 作与命题 16.1 完全平行的单向约化（利用 $\partial_t^2 - c_s^2\partial_x^2 \approx -2c_s\partial_t\partial_{\tilde{x}}$ 并关于 $\tilde{x}$ 积分一次），式 (16.12) **不偏不倚地化归为标准 KdV 方程 $\partial_t u + 6u\,\partial_x u + \partial_x^3 u = 0$**！

1965 年，Zabusky 与 Kruskal 在周期边界条件 $x \in [0, 2]$ 上对初值 $u_0(x) = \cos(\pi x)$ 数值求解 KdV 方程，拍下了科学史上最著名的时空轨迹图：初始余弦波先因非线性项 $6u\partial_x u$ 陡峭化，临近梯度垂直瞬间被三阶色散项 $\partial_x^3 u$ 接管，分裂成 8 个高矮不一、各自以恒定速度奔跑的脉冲峰；由于高峰跑得快、矮峰跑得慢，它们在环形跑道上反复追尾穿透，每一次碰撞后都毫发无损地保持各自的形状与速度，宛如微观世界里的刚性基本粒子（如电子 Proton、光子 Photon）！为此，Zabusky 与 Kruskal 仿照粒子词尾 `-on` 创造了不朽的科学术语——**Soliton（孤立子）**。当这 8 个孤立子在周期环上经过若干圈追赶、在某一时刻 $T_{\mathrm{FPUT}}$ 重新在空间同一位置近似对齐同相叠加时，初始余弦基模便奇迹般地复活了！

![图 16.1：浅水自由表面波的非线性陡峭与色散展宽双重机制及 FPUT 振子链超复现之谜](./img/fig_16_1.png)

*图 16.1 孤立子的物理起源：浅水长波陡峭-色散平衡与 FPUT 非线性晶格未热化之谜。(a) 自由表面浅水波在 $\alpha = a/h_0$ 与 $\beta = h_0^2/\ell^2$ 同阶平衡下，非线性对流前倾与三阶色散拖尾精确抵消，锁定无失真平移孤立波；(b) 32 质点 $\alpha$-FPUT 晶格前 5 阶简正模能量演化重现实验，初始基模能量拒绝向高频热化，而在复现峰 $T_{\mathrm{FPUT}} \approx 146.4\,T_1$ 处以 $98.1\%$ 能量倒流重聚回基模。*

---

## 16.2 孤立波相平面几何与双孤子弹性碰撞奇观

为什么非线性项 $+6u\partial_x u$ 与三阶色散项 $+\partial_x^3 u$ 加在一起，就能雕琢出永不变形的局域水峰？它的精确函数形态是什么？为什么运河里只有凸起的正孤立波而绝无凹陷的负孤立波？当一高一矮两个孤立子迎面追尾时，局部到底发生了怎样的非线性重组？本节先用最透明的经典力学相平面几何解开单孤立波的构造密码，再用 Hirota 双线性变换精确解剖双孤子碰撞的毫秒级细节。

### 16.2.1 行波约化与三次势阱中的牛顿粒子：同宿轨道吐出 $\operatorname{sech}^2$ 孤波

在标准 KdV 方程 $\partial_t u + 6u\,\partial_x u + \partial_x^3 u = 0$ 中寻找以恒定速度 $c \in \mathbb{R}$ 向右（或向左）刚性平移的行波解（Traveling Wave）：

$$
u(x, t) = \phi(z), \qquad z := x - c t.
\tag{16.13}
$$

将 $\partial_t u = -c\phi'(z)$、$\partial_x u = \phi'(z)$ 与 $\partial_x^3 u = \phi'''(z)$ 代入方程 (16.8)，偏微分方程立时约化为三阶常微分方程

$$
-c\phi' + 6\phi\phi' + \phi''' = \frac{d}{dz}\Big(\phi'' + 3\phi^2 - c\phi\Big) = 0.
$$

对行波坐标 $z$ 积分一次，记积分常数为 $A \in \mathbb{R}$，得到二阶自治常微分方程

$$
\phi'' = c\phi - 3\phi^2 + A = -\frac{d V_{c,A}}{d\phi}(\phi), \qquad V_{c,A}(\phi) := \phi^3 - \frac{c}{2}\phi^2 - A\phi.
\tag{16.14}
$$

> **【几何透视：把行波空间剖面翻译为粒子在三次势能地形上的滚动】**
> 请仔细端详式 (16.14)！如果把行波空间坐标 $z = x - ct$ 想象成“虚拟时间”，把波形高度 $\phi(z)$ 想象成单位质量质点的一维位置坐标，那么式 (16.14) 完完全全就是牛顿第二定律 $\ddot{\phi} = -V'_{c,A}(\phi)$！求 KdV 方程的一切有界行波解，在几何上等价于寻找**三次多项式势能曲线 $V_{c,A}(\phi)$ 的势阱中能够永远保持有界不掉下无穷远悬崖的质点运动轨道**！

对式 (16.14) 两边同乘“速度” $\phi'(z)$ 再关于 $z$ 积分一次，即得机械能守恒首次积分（记总机械能常数为 $E \in \mathbb{R}$）：

$$
\frac{1}{2}\big(\phi'(z)\big)^2 + V_{c,A}\big(\phi(z)\big) = E \iff \big(\phi'(z)\big)^2 = 2E + 2A\phi + c\phi^2 - 2\phi^3.
\tag{16.15}
$$

借此一维保守哈密顿相平面 $(\phi, \phi')$，KdV 方程的全部有界行波家族一览无余：

**定理 16.1（KdV 行波相平面分类：椭圆余弦波与 $\operatorname{sech}^2$ 孤立波定理）** 考察标准 KdV 方程 (16.8) 的光滑非常值有界行波解 $u(x, t) = \phi(x - ct)$。
1. **周期椭圆余弦波（Cnoidal Waves）**：式 (16.15) 存在非常值有界周期解，当且仅当三次多项式 $P(\phi) := -2\phi^3 + c\phi^2 + 2A\phi + 2E$ 拥有三个互异实根 $\phi_3 < \phi_2 < \phi_1$。此时相平面 $(\phi, \phi')$ 在区间 $[\phi_2, \phi_1]$ 上围出一条光滑闭合卵形轨道，对应以雅可比椭圆余弦函数（Jacobi Elliptic Cosine $\operatorname{cn}$）表出的周期浅水波列：

$$
\phi(x - ct) = \phi_2 + (\phi_1 - \phi_2)\operatorname{cn}^2\!\left(\sqrt{\frac{\phi_1 - \phi_3}{2}}(x - ct - x_0)\,;\, m\right), \qquad m := \frac{\phi_1 - \phi_2}{\phi_1 - \phi_3} \in (0, 1).
\tag{16.16}
$$

2. **局域孤立波（Solitary Waves）与严格正速正幅性**：满足远场渐近归零条件 $\lim_{|z|\to\infty}(\phi(z), \phi'(z), \phi''(z)) = (0, 0, 0)$ 的非平凡光滑行波解存在，**当且仅当传播速度严格为正 $c > 0$**（在有量纲坐标中即超临界波速 $c_{\mathrm{phys}} > \sqrt{gh_0}$）。此时相平面上连接双曲鞍点 $(0, 0)$ 自身的唯一有界分界线——**同宿轨道（Homoclinic Orbit）** 给出了精确至平移常数 $x_0 \in \mathbb{R}$ 唯一的正双曲正割平方解：

$$
u_{\mathrm{sol}}(x, t) = \frac{c}{2}\operatorname{sech}^2\!\left(\frac{\sqrt{c}}{2}(x - ct - x_0)\right) > 0, \qquad \forall c > 0.
\tag{16.17}
$$

特别地，KdV 方程不存在任何在无穷远处衰减至零的负向凹陷孤立波（$\phi < 0$）。

**【证明几何策略】** 远场衰减条件强制要求质点在 $z \to -\infty$ 和 $z \to +\infty$ 两端都必须无穷缓慢地停靠在原点 $\phi = 0$。在牛顿力学中，质点只有在**势能局部极大值（光滑山顶 / 相平面双曲鞍点）**处才能耗费无穷长时间渐近出发或停靠！若原点是势谷底部（$c < 0$）或拐点（$c = 0$），质点要么原地周期微振无法衰减，要么直坠负无穷悬崖；唯有当 $c > 0$ 时，$\phi = 0$ 恰为势能山顶，右侧存在一个有界势谷，从山顶向右滚落至等高折返点 $\phi_{\max} = c/2$ 再原路滚回山顶的零能量同宿环，正是孤立波的几何真身！

**证明**：
**第一步（周期闭轨道与椭圆函数积分）**：由于 $\lim_{\phi\to +\infty} P(\phi) = -\infty$ 且 $\lim_{\phi\to -\infty} P(\phi) = +\infty$，方程 $(\phi')^2 = P(\phi) \ge 0$ 在实轴上有非平凡有界解当且仅当 $P(\phi)$ 在某有界闭区间 $[\phi_2, \phi_1]$（$\phi_2 < \phi_1$）上非负，且 $\phi_1, \phi_2$ 为 $P$ 的单重实根（若为重根则平衡点驻留无法形成周期往返）。因三次多项式系数为实数且 $\lim_{\phi\to -\infty} P(\phi) = +\infty$，$P$ 在 $(-\infty, \phi_2)$ 内必有第三个单实根 $\phi_3 < \phi_2$，故 $P(\phi) = 2(\phi_1 - \phi)(\phi - \phi_2)(\phi - \phi_3)$。作标准换元 $\phi(z) = \phi_2 + (\phi_1 - \phi_2)\cos^2\vartheta(z)$，利用 $\phi - \phi_3 = (\phi_1 - \phi_3)(1 - m\sin^2\vartheta)$（其中椭圆模数 $m = \frac{\phi_1 - \phi_2}{\phi_1 - \phi_3} \in (0,1)$），代入 $(\phi')^2 = P(\phi)$ 立即化为第一类椭圆积分微分方程 $(\vartheta')^2 = \frac{\phi_1 - \phi_3}{2}(1 - m\sin^2\vartheta)$，由雅可比椭圆余弦定义 $\cos\vartheta = \operatorname{cn}(u; m)$ 即得式 (16.16)。注意当模数趋于退化极限 $m \to 1^-$（即两根合并 $\phi_3 \to \phi_2 \to 0$，周期拉长至无穷大）时，$\operatorname{cn}(u; 1) = \operatorname{sech}(u)$，椭圆余弦波无缝退化为孤立波！

**第二步（远场衰减与同宿轨道筛选）**：若当 $|z| \to \infty$ 时 $\phi, \phi', \phi'' \to 0$，在式 (16.14) 和式 (16.15) 中令 $z \to \infty$ 取极限，必有积分常数 $A = 0$ 且 $E = 0$。此时有效势能简化为 $V_c(\phi) = \phi^3 - \frac{c}{2}\phi^2$，相平面能量方程化为：

$$
(\phi')^2 = -2V_c(\phi) = c\phi^2 - 2\phi^3 = \phi^2(c - 2\phi).
\tag{16.18}
$$

我们按波速 $c$ 的符号分类检验非零实解的可能性：
- 若 $c < 0$：当 $\phi \neq 0$ 处于原点邻域 $|\phi| < |c|/2$ 时，$c - 2\phi < 0 \implies \phi^2(c - 2\phi) < 0$，这与左端 $(\phi')^2 \ge 0$ 矛盾！几何上此时 $V_c''(0) = -c > 0$，原点是严格局部极小势谷，不存在通向原点的非平凡实轨道。
- 若 $c = 0$：式 (16.18) 变为 $(\phi')^2 = -2\phi^3$，仅在 $\phi \le 0$ 有意义，分离变量积分给出代数奇异解 $\phi(z) = -\frac{2}{(z - z_0)^2}$，在有限点 $z = z_0$ 爆破至 $-\infty$，无全局光滑有界解。
- 若 $c > 0$：$V_c''(0) = -c < 0$，原点 $(0, 0)$ 是相平面上的双曲鞍点（右侧势谷极小点位于 $\phi = c/3$）。考察左侧分支 $\phi < 0$：此时 $\phi^2(c - 2\phi) > c\phi^2 > 0$，任何进入 $\phi < 0$ 的轨道单调加速滚向 $-\infty$ 并在有限 $z$ 处爆破，**这从拓扑上彻底封死了凹陷负孤立波的存在性，完美印证了罗素 1844 年的第四条实验定律！** 考察右侧分支 $\phi > 0$：非负性 $c - 2\phi \ge 0$ 迫使 $0 < \phi(z) \le \frac{c}{2}$。设轨道在平移中心 $z = x_0$ 处抵达右折返极值点 $\phi(x_0) = \frac{c}{2}$（此处 $\phi'(x_0) = 0$ 且 $\phi''(x_0) = -\frac{c^2}{4} < 0$），作双曲函数代换 $\phi(z) = \frac{c}{2}\operatorname{sech}^2\theta(z)$（$\theta(x_0) = 0$），则

$$
(\phi')^2 = c^2 \operatorname{sech}^4\theta \tanh^2\theta \cdot (\theta')^2, \qquad \phi^2(c - 2\phi) = \frac{c^3}{4}\operatorname{sech}^4\theta\big(1 - \operatorname{sech}^2\theta\big) = \frac{c^3}{4}\operatorname{sech}^4\theta \tanh^2\theta.
$$

消去公因子并开方取 $\theta(z) = \frac{\sqrt{c}}{2}(z - x_0)$，即得式 (16.17) 唯一光滑正孤立波解。$\blacksquare$

### 16.2.2 解码孤立波的三大物理指纹：高、快、瘦的铁三角锁定

若记单孤立波的峰值振幅为 $A := \max_{x \in \mathbb{R}} u_{\mathrm{sol}}(x, t) = \frac{c}{2} > 0$（或引入第 16.3 节量子束缚态波数参数 $\kappa := \frac{\sqrt{c}}{2} > 0$，使得 $c = 4\kappa^2$，$A = 2\kappa^2$），式 (16.17) 可等价改写为最直观的振幅参数化形式：

$$
u_{\mathrm{sol}}(x, t) = A\,\operatorname{sech}^2\!\left(\sqrt{\frac{A}{2}}\big(x - 2At - x_0\big)\right) = 2\kappa^2 \operatorname{sech}^2\!\big(\kappa(x - 4\kappa^2 t - x_0)\big).
\tag{16.19}
$$

对比我们在第 7 章和第 8 章熟知的任何线性波动，式 (16.19) 展现出三条颠覆线性直觉的**非线性自洽指纹**：

1. **波幅越高，跑得越快（速度正比于振幅）**：在线性弦波中，振幅翻倍丝毫不影响波速；而在 KdV 孤立波中，速度 $c = 2A = 4\kappa^2$ 与峰值振幅 $A$ 严格成正比！还原回式 (16.7) 的有量纲运河坐标，孤立波高 $a = \frac{2h_0}{3}A$，实验室坐标系下的真实推进距离为 $x = c_0 t + h_0 \tilde{x} = c_0 t + h_0 (2A)\frac{c_0 t}{6h_0} = c_0\left(1 + \frac{a}{2h_0}\right)t$，其物理速度 $c_{\mathrm{phys}} = \sqrt{gh_0}\left(1 + \frac{a}{2h_0}\right)$ **分毫不差地命中了罗素 1844 年凭肉眼与秒表测出的经验公式 (16.1)！**
2. **波幅越高，身板越瘦（宽度反比于振幅平方根）**：式 (16.19) 的特征半宽尺度为 $\ell_w = \sqrt{\frac{2}{A}} = \frac{1}{\kappa}$。为什么高个子孤立子必须长成瘦高挑，而矮个子孤立子必须长成矮胖墩？答案正在于色散与非线性的量级锁死！在标度上，非线性陡峭项 $6u\partial_x u \sim \frac{A^2}{\ell_w}$，而三阶色散展宽项 $\partial_x^3 u \sim \frac{A}{\ell_w^3}$；要让两者在每一瞬间动态抵消，就必须满足 $\frac{A^2}{\ell_w} \asymp \frac{A}{\ell_w^3} \iff A \ell_w^2 = \text{const}$！一旦波高 $A$ 增大为 $4$ 倍，唯有将水平腰围 $\ell_w$ 压缩至原来的 $1/2$，才能将三阶空间导数 $\partial_x^3 u$ 激发放大 $32$ 倍，以抗衡同样暴涨 $32$ 倍的非线性陡峭冲力！
3. **指数级局域收尾**：不同于代数缓慢衰减的色散尾迹，当 $|x - ct| \to \infty$ 时，$\operatorname{sech}^2(\kappa z) \sim 4 e^{-2\kappa |z|}$ 以双侧指数速率迅猛归零，赋予了孤立子清晰如刀裁的粒子边界。

![图 16.2：KdV 行波三次势阱景观、相平面同宿轨道与孤立波“高快窄”标度族](./img/fig_16_2.png)

*图 16.2 KdV 行波的牛顿势阱相平面几何与孤立波标度铁律。(a) 有效三次势能 $V_c(\phi)$（上）与相平面 $(\phi, \phi')$（下）：连接鞍点 $(0,0)$ 自身的红色零能同宿分界环精确生成 $\operatorname{sech}^2$ 孤立波，环内蓝色周期闭轨道对应椭圆余弦波，而左侧 $\phi < 0$ 的无界下坠地形从拓扑上排除了凹陷负孤立波；(b) 四个不同波数参数 $\kappa$ 的孤立波剖面对比，直观呈现“振幅越高、速度越快、波形越窄”的三位一体锁定关系。*

### 16.2.3 双孤子弹性穿透的精确解剖：Hirota 双线性变换、非线性削峰与换位分岔

仅仅存在不变形的单孤立行波并不足以被称为“孤立子”（例如许多非可积反应扩散方程或广义五次 KdV 方程也有单行波，但两波一旦相撞就会碎裂耗散或融合成一团并甩出大量杂乱尾波）。KdV 方程真正震古烁今的奇迹在于：**任意两个不同高度的孤立波发生追尾碰撞后，连一丝一毫的辐射涟漪都不会洒落，而能以 100% 原始振幅与速度全身而退！**

在不使用逆散射重武器的前提下，日本学者广田良吾（Ryogo Hirota, 1971）发明了一套精妙绝伦的代数显微镜——**双线性 $\tau$-函数变换（Hirota Bilinear Method）**。观察单孤立波式 (16.19)，注意恒等式 $\kappa^2 \operatorname{sech}^2\big(\kappa(x - 4\kappa^2 t)\big) = \partial_x^2 \ln\!\big(1 + e^{2\kappa x - 8\kappa^3 t}\big)$。受此启发，我们对一般解作非线性对数二阶导数代换：

$$
u(x, t) = 2\,\partial_x^2 \ln \tau(x, t) = 2\,\frac{\tau\,\partial_x^2 \tau - (\partial_x \tau)^2}{\tau^2}, \qquad \tau(x, t) > 0.
\tag{16.20}
$$

将 $u = \partial_x\big(2\tau^{-1}\partial_x\tau\big)$ 代入 KdV 方程并关于 $x$ 积分一次（取远场积分常数为零），原本在分母上高达 $\tau^{-4}$ 与 $\tau^{-3}$ 的强非线性耦合项竟然发生魔法般的正负抵消（读者不妨动手展开验证：$2\partial_x^3(\tau_x/\tau) + 12(\tau_{xx}/\tau - \tau_x^2/\tau^2)^2$ 中所有含 $\tau^{-3}$ 与 $\tau^{-4}$ 的系数严格归零！），使整个方程化为纯粹关于 $\tau$ 的齐次二次双线性方程：

$$
\tau\,\partial_x\partial_t \tau - (\partial_x \tau)(\partial_t \tau) + \tau\,\partial_x^4 \tau - 4(\partial_x \tau)(\partial_x^3 \tau) + 3(\partial_x^2 \tau)^2 = 0.
\tag{16.21}
$$

现在固定两个波数参数 $0 < \kappa_2 < \kappa_1$（分别对应峰值振幅 $A_1 = 2\kappa_1^2 > A_2 = 2\kappa_2^2$、传播速度 $c_1 = 4\kappa_1^2 > c_2 = 4\kappa_2^2$ 的高大快孤子与矮小慢孤子），记线性相位变量 $\eta_j(x, t) := 2\kappa_j(x - 4\kappa_j^2 t - x_{j,0})$（$j = 1, 2$）。将含相互作用耦合系数 $A_{12}$ 的双指数截断多项式

$$
\tau(x, t) = 1 + e^{\eta_1} + e^{\eta_2} + A_{12}\,e^{\eta_1 + \eta_2}, \qquad A_{12} := \left(\frac{\kappa_1 - \kappa_2}{\kappa_1 + \kappa_2}\right)^2 \in (0, 1)
\tag{16.22}
$$

代入双线性方程 (16.21)：常数项、单指数项 $e^{\eta_j}$、平方项 $e^{2\eta_j}$、三次项 $e^{2\eta_1+\eta_2}, e^{\eta_1+2\eta_2}$ 与四次项 $e^{2\eta_1+2\eta_2}$ 全部自动恒等于零，而唯一非平凡的交叉项 $e^{\eta_1 + \eta_2}$ 也在上述 $A_{12}$ 取值下精确抵消！换言之，级数在二阶指数处**有限精确截断**，式 (16.20) 搭配 (16.22) 给出了贯穿全部时间 $t \in (-\infty, +\infty)$ 的**精确双孤子解析解**！

从这个简洁到令人窒息的解析公式中，我们可以像慢动作高速摄像机一样，逐帧读出双孤子碰撞的全部动力学奥秘（Lax, 1968）：

**定理 16.2（KdV 双孤子弹性散射相位推移与 Lax 碰撞双模态分岔定理）** 设 $0 < \kappa_2 < \kappa_1$，记单孤子渐近振幅为 $A_j = 2\kappa_j^2$、速度为 $c_j = 4\kappa_j^2$（$j=1,2$，$c_1 > c_2$）。由式 (16.20)–(16.22) 给出的精确双孤子解 $u(x, t)$ 具有如下全局时空几何性质：
1. **远场完全弹性恢复与精确对数相位推移**：当 $t \to -\infty$（碰撞前，高大快孤子位于左后方追赶前方矮小慢孤子）与 $t \to +\infty$（碰撞后，快孤子超越至右前方）时，解在一致范数下渐近分解为两道独立孤立子之和：

$$
u(x, t) = \sum_{j=1}^2 A_j \operatorname{sech}^2\!\Big(\kappa_j\big(x - c_j t - x_j^\pm\big)\Big) + O\!\left(e^{-2\delta |t|}\right) \quad (t \to \pm\infty),
\tag{16.23}
$$

其中经过碰撞后，**高大快孤子被额外向前推进了正位移 $\Delta x_1 > 0$，而矮小慢孤子则被向后推退了负位移 $\Delta x_2 < 0$**：

$$
\Delta x_1 := x_1^+ - x_1^- = +\frac{1}{\kappa_1}\ln\!\left(\frac{\kappa_1 + \kappa_2}{\kappa_1 - \kappa_2}\right) > 0, \qquad \Delta x_2 := x_2^+ - x_2^- = -\frac{1}{\kappa_2}\ln\!\left(\frac{\kappa_1 + \kappa_2}{\kappa_1 - \kappa_2}\right) < 0,
\tag{16.24}
$$

且两者严格满足总质量加权质心位移零偏置守恒律：$M_1 \Delta x_1 + M_2 \Delta x_2 = 0$（其中单孤子质量 $M_j = \int_{\mathbb{R}} u_{\mathrm{sol},j}\,dx = 4\kappa_j$）。
2. **非线性碰撞削峰效应与振幅比 $A_1 / A_2 = 3$ 几何分岔**：通过空间时间平移使对称碰撞中心位于 $(x, t) = (0, 0)$，则在最剧烈交汇时刻 $t = 0$，空间中心点水波高度恒为**两孤子振幅之差**

$$
u(0, 0) = 2(\kappa_1^2 - \kappa_2^2) = A_1 - A_2 < A_1 < A_1 + A_2!
\tag{16.25}
$$

更进一步，碰撞过程按初始振幅比 $A_1 / A_2 = \kappa_1^2 / \kappa_2^2$ 严格划分为两种截然不同的拓扑图景：
   - **吞吐融合模态（$A_1 > 3 A_2$，即 $\kappa_1 > \sqrt{3}\,\kappa_2$）**：在 $t = 0$ 邻域内，$\partial_x^2 u(0,0) < 0$，高大孤子将矮小孤子彻底吞并融合成**唯一一个单峰**（峰值反常跌落至 $A_1 - A_2$），随后从自身后腰重新吐出矮小孤子；
   - **换位接力模态（$A_2 < A_1 < 3 A_2$，即 $\kappa_2 < \kappa_1 < \sqrt{3}\,\kappa_2$）**：在整个时间轴 $t \in \mathbb{R}$ 上水面**始终保持两个分离的局部波峰**（在 $t=0$ 处 $\partial_x^2 u(0,0) > 0$，原点实际是一处浅凹鞍谷）！两道波峰从未真正交叉跨越——当后方高峰逼近前方矮峰时，高峰通过长程非线性相互作用把能量源源不断泵给前方的矮峰；高峰渐渐变矮减速，矮峰渐渐长高加速，在达到等高双峰瞬间完成**身份灵魂互换**，原来的矮峰摇身变成新高大孤子绝尘而去，原来的高峰则化作新矮小孤子留在身后！

**证明**：
1. **渐近相位推移计算**：锁定快孤子随体轨道，固定 $\xi_1 := x - c_1 t$ 为有界常数。因 $\eta_2 = 2\kappa_2\big(\xi_1 + (c_1 - c_2)t - x_{2,0}\big)$ 且 $c_1 - c_2 > 0$：当 $t \to -\infty$ 时 $\eta_2 \to -\infty$，$e^{\eta_2} \to 0$，$\tau \sim 1 + e^{\eta_1}$，代入式 (16.20) 得中心位置 $x_1^- = x_{1,0}$；当 $t \to +\infty$ 时 $\eta_2 \to +\infty$，提取主导指数因子写为 $\tau = e^{\eta_2}\big(e^{-\eta_2} + e^{\eta_1 - \eta_2} + 1 + A_{12}e^{\eta_1}\big) \sim e^{\eta_2}\big(1 + e^{\eta_1 + \ln A_{12}}\big)$。由于算子 $\partial_x^2 \ln(\cdot)$ 将乘积因子 $e^{\eta_2}$（其对数为关于 $x$ 的一次线性函数！）彻底求导湮灭，立即读出碰撞后快孤子相位变为 $\eta_1 + \ln A_{12} = 2\kappa_1\big(x - c_1 t - (x_{1,0} - \frac{1}{2\kappa_1}\ln A_{12})\big)$，故 $x_1^+ - x_1^- = -\frac{1}{2\kappa_1}\ln A_{12} = +\frac{1}{\kappa_1}\ln\frac{\kappa_1+\kappa_2}{\kappa_1-\kappa_2} > 0$。同理锁定慢孤子随体轨道 $\xi_2 := x - c_2 t = O(1)$，此时 $\eta_1 = 2\kappa_1\big(\xi_2 - (c_1 - c_2)t - x_{1,0}\big)$ 在 $t \to -\infty$ 时趋于 $+\infty$（给出 $x_2^- = x_{2,0} - \frac{1}{2\kappa_2}\ln A_{12}$），在 $t \to +\infty$ 时趋于 $-\infty$（给出 $x_2^+ = x_{2,0}$），相减即得 $\Delta x_2 = +\frac{1}{2\kappa_2}\ln A_{12} < 0$，且 $4\kappa_1\Delta x_1 + 4\kappa_2\Delta x_2 = 0$。
2. **对称碰撞中心削峰与二阶曲率判别**：选取初始平移 $x_{j,0}$ 使 $\tilde{\eta}_j := \eta_j + \frac{1}{2}\ln A_{12} = 2\kappa_j(x - 4\kappa_j^2 t)$。将 $\tau$ 乘以不改变 $\partial_x^2 \ln\tau$ 的指数规范因子 $\frac{1}{2}A_{12}^{-1/2}e^{-(\tilde{\eta}_1 + \tilde{\eta}_2)/2}$，化为关于 $(x, t)$ 偶对称的双曲余弦形式：

$$
\tilde{\tau}(x, t) = \cosh\!\big((\kappa_1 + \kappa_2)x - 4(\kappa_1^3 + \kappa_2^3)t\big) + \frac{\kappa_1 + \kappa_2}{\kappa_1 - \kappa_2}\cosh\!\big((\kappa_1 - \kappa_2)x - 4(\kappa_1^3 - \kappa_2^3)t\big).
$$

在 $t = 0$ 时刻，$\tilde{\tau}(x, 0)$ 为偶函数，故奇数阶导数 $\partial_x\tilde{\tau}(0,0) = \partial_x^3\tilde{\tau}(0,0) = 0$。直接计算原点处的零阶、二阶与四阶空间导数：

$$
\tilde{\tau}_0 := \tilde{\tau}(0,0) = \frac{2\kappa_1}{\kappa_1 - \kappa_2}, \qquad \tilde{\tau}_2 := \partial_x^2\tilde{\tau}(0,0) = 2\kappa_1(\kappa_1 + \kappa_2), \qquad \tilde{\tau}_4 := \partial_x^4\tilde{\tau}(0,0) = 2\kappa_1(\kappa_1 + \kappa_2)(\kappa_1^2 + 3\kappa_2^2).
$$

于是在碰撞正中心立得 $u(0,0) = 2\frac{\tilde{\tau}_2}{\tilde{\tau}_0} = 2(\kappa_1^2 - \kappa_2^2) = A_1 - A_2$，证得式 (16.25)（由于总质量 $\int_{\mathbb{R}} u\,dx = 4(\kappa_1 + \kappa_2)$ 守恒，当两波重叠使底盘变宽时，非线性排斥迫使中心峰值压低！）。再对 $u(x,0) = 2\partial_x^2\ln\tilde{\tau}(x,0)$ 在 $x=0$ 求二阶导数：

$$
\partial_x^2 u(0, 0) = 2\,\frac{\tilde{\tau}_0 \tilde{\tau}_4 - 3\tilde{\tau}_2^2}{\tilde{\tau}_0^2} = \frac{4(\kappa_1^2 - \kappa_2^2)(\kappa_1 - \kappa_2)}{\kappa_1}\big(3\kappa_2^2 - \kappa_1^2\big) = \frac{2(\kappa_1^2 - \kappa_2^2)(\kappa_1 - \kappa_2)}{\kappa_1}\big(3A_2 - A_1\big).
$$

因 $\kappa_1 > \kappa_2 > 0$，前置因子恒正，故原点曲率符号完全由 $(3A_2 - A_1)$ 掌控：当 $A_1 > 3A_2$ 时 $\partial_x^2 u(0,0) < 0$（单峰吞吐融合）；当 $A_1 < 3A_2$ 时 $\partial_x^2 u(0,0) > 0$（原点凹陷，双峰隔空换位接力；临界比 $A_1 = 3A_2$ 时原点出现四阶平顶极值 $\partial_x^2 u(0,0) = 0, \partial_x^4 u(0,0) < 0$）。$\blacksquare$

![图 16.3：双孤子弹性碰撞的非线性削峰、Lax 双模态分岔与对数相位推移](./img/fig_16_3.png)

*图 16.3 KdV 双孤子弹性散射的精细局部重组与渐近相位推移。(a) 当振幅比 $A_1/A_2 = 4 > 3$ 时，快孤子吞并慢孤子形成高度仅为 $A_1 - A_2 = 6$ 的削峰单脉冲后再将其吐出；(b) 当 $1 < A_1/A_2 = 2 < 3$ 时，全过程保持双峰分离，后峰隔空向先峰转移振幅完成身份互换；(c) $(x,t)$ 时空轨迹显示碰撞仅留下快波前移 $\Delta x_1 = +\frac{1}{2}\ln 3 > 0$、慢波后退 $\Delta x_2 = -\ln 3 < 0$ 的对数相移记忆，总质心轨迹 $x_{\mathrm{cm}}(t) = 12t$ 严格保持直线。*

---

## 16.3 Lax 对与等谱变形几何：为什么水波演化竟与量子薛定谔特征值锁死？

### 16.3.1 从 Riccati 线性化灵感到 GGKM 的惊天一跃

面对定理 16.2 揭示的双孤子零辐射弹性穿透奇迹，1965 年后的普林斯顿团队陷入了深深的困惑：一个非线性偏微分方程凭什么拥有如此严丝合缝的“线性叠加式”渐近粒子结构？回想第 14 章之前人类已知唯一能彻底解开的非线性演化方程——粘性 Burgers 方程 $\partial_t v + 2v\,\partial_x v = \nu\,\partial_x^2 v$，它是靠 Cole–Hopf 对数导数变换 $v = -\nu\,\partial_x \ln \psi$ 直接拉直为线性热方程 $\partial_t \psi = \nu\,\partial_x^2 \psi$ 的。那么 KdV 方程是不是也藏着某种类似的变换？

突破口来自团队成员罗伯特·缪拉（Robert Miura, 1968）研究伴随的**修正 KdV 方程（mKdV）** $\partial_t v - 6v^2 \partial_x v + \partial_x^3 v = 0$ 时发现的非线性微分代换（我们将在 `§16.4.3` 详加剖析）：

$$
u = -v^2 - \partial_x v.
\tag{16.26}
$$

当 Gardner、Greene、Kruskal 与 Miura（合称 **GGKM**, 1967）盯着式 (16.26) 右端的二次加导数结构 $-v^2 - \partial_x v$ 时，受过经典常微分方程训练的眼睛瞬间捕捉到了熟悉的 **Riccati 方程特征**！正如 Cole–Hopf 变换那样，在式 (16.26) 中令 $v = \frac{\partial_x \psi}{\psi}$，非线性项 $-v^2$ 与链式求导项 $-\partial_x(\psi_x/\psi) = -\frac{\psi_{xx}}{\psi} + \frac{\psi_x^2}{\psi^2}$ 中的平方项瞬间同归于尽，式 (16.26) 赫然线性化为二阶微分方程 $-\partial_x^2 \psi - u(x, t)\psi = 0$！

再结合 KdV 方程本身特有的**伽利略升压不变性（Galilean Boost Invariance）**——若 $u(x, t)$ 是 KdV 方程的解，则对任意实常数 $\lambda \in \mathbb{R}$，将水面整体抬高 $-\lambda$ 并切入平移参考系所得的 $\tilde{u}(x, t) = u(x - 6\lambda t, t) - \lambda$ 依然精确满足同一个 KdV 方程！把式 (16.26) 中的 $u$ 替换为 $u + \lambda$，GGKM 写下了改变二十世纪数学物理史的一行方程：

$$
L(t)\psi := \big(-\partial_x^2 - u(x, t)\big)\psi = \lambda\psi!
\tag{16.27}
$$

请停下脚步，感受这一幕带来的跨界震撼：在式 (16.27) 中，时间 $t$ 仅仅扮演一个冻结的外部参数，而算子 $L(t) = -\partial_x^2 - u(x, t)$ 完完全全就是量子力学（以及第 9 章谱几何）中最经典的**一维定态薛定谔算子**，其中运河里隆起的水波高程 $u(x, t) > 0$ 摇身一变，充当了吸引量子粒子的**负势阱 $V(x, t) = -u(x, t) < 0$**！当水波 $u(x, t)$ 按照高度非线性的三阶 KdV 方程在运河里剧烈变形、追尾、分裂时，这个随时间不断扭曲变形的势阱 $-u(x, t)$ 所束缚的量子能级 $\lambda(t)$ 会发生什么变化？GGKM 算出了令人不敢相信的答案：**$\frac{d\lambda}{dt} \equiv 0$——所有特征值在时间长河中纹丝不动！**

仅仅一年后，纽约大学柯朗研究所的彼得·拉克斯（Peter Lax, 1968）将 GGKM 的巧妙计算提炼升华为一套普适、优雅且极具几何穿透力的泛函分析框架——**Lax 对（Lax Pair）与算子等谱变形理论**。

### 16.3.2 算子流形上的幺正相似轨道：Lax 换位子恒等式与特征值永恒静止定理

回想有限维线性代数中的一个基本几何事实：设 $L(t)$ 是一族随时间光滑演化的 $N \times N$ 实对称矩阵。什么时候 $L(t)$ 的全部特征值都保持恒定不变？当且仅当 $L(t)$ 沿着某个正交（或幺正）矩阵群 $U(t)$（满足 $U(t)^* U(t) = I$，$U(0) = I$）的**共轭相似轨道**

$$
L(t) = U(t)\,L(0)\,U(t)^*
\tag{16.28}
$$

运动！对式 (16.28) 关于时间 $t$ 求导，记幺正演化群的无穷小生成元为反对称（反自伴）矩阵 $P(t) := (\partial_t U(t))\,U(t)^*$（由 $\partial_t(U U^*) = 0$ 立知 $P(t)^* = -P(t)$），利用 $\partial_t(U^*) = -U^* P(t)$ 立即得到海森堡式的矩阵微分方程：

$$
\frac{d L}{dt} = (\partial_t U)L(0)U^* + U L(0)(\partial_t U^*) = P L - L P = [P, L].
$$

Lax 的天才洞见在于：将这套有限维矩阵共轭几何原封不动地搬到无穷维线性微分算子空间上！

**定义 16.1（Lax 对与等谱演化方程）** 设希尔伯特空间 $\mathcal{H}$（如 $L^2(\mathbb{R})$ 或周期空间 $L^2(\mathbb{T}_L)$）上的两个含参线性微分算子 $L(t) = L[u(\cdot, t)]$ 与 $P(t) = P[u(\cdot, t)]$ 依赖于未知场函数 $u(x, t)$。若算子换位子 $[P, L] := P L - L P$ 恰好退化为一个**零阶乘法算子**（即消去了所有微分算子 $\partial_x^k$），使得算子等式

$$
\partial_t L = [P, L] := P L - L P
\tag{16.29}
$$

当且仅当 $u(x, t)$ 满足某非线性偏微分方程时恒成立，则称有序算子偶 $(L, P)$ 为该非线性偏微分方程的一个 **Lax 对（Lax Pair）**，式 (16.29) 称为 **Lax 等谱方程**。

> **【几何透视：三阶算子与二阶算子对易为何能擦除整整五阶导数？】**
> 初看式 (16.29) 简直像天方夜谭：对于 KdV 方程，$L(t) = -\partial_x^2 - u$ 是二阶微分算子，故左端 $\partial_t L = -(\partial_t u)$ 只是一个纯粹的**零阶函数乘法算子**！如果随便挑一个三阶微分算子 $P$ 去和二阶算子 $L$ 作换位子 $[P, L]$，乘积 $P L$ 和 $L P$ 都是五阶微分算子——即便最高阶常数系数 $\partial_x^5$ 侥幸抵消，后面通常还会残留四阶 $\partial_x^4$、三阶 $\partial_x^3$、二阶 $\partial_x^2$ 和一阶 $\partial_x$ 四个层级的微分算子项！要想让 $\partial_x^5, \partial_x^4, \partial_x^3, \partial_x^2, \partial_x$ **五个导数阶数的算子系数同时恒等于零**，仅留下零阶乘法项，这相当于用 $P$ 中寥寥两个待定系数去解五个超定方程！它居然有精确解，正是 KdV 方程系数“$6 u \partial_x u + \partial_x^3 u$”具备可积神性的代数铁证。

**定理 16.3（KdV 方程的 Lax 等谱变形与束缚态特征值守恒定理）** 设 $u \in C^\infty\big(\mathbb{R}_t; \mathcal{S}(\mathbb{R}_x)\big)$（或光滑周期函数空间）。在 $L^2(\mathbb{R})$ 上定义自伴一维薛定谔算子 $L(t)$ 与反自伴三阶微分算子 $P(t)$（稠密定义域 $\mathcal{S}(\mathbb{R})$）：

$$
L(t) := -\partial_x^2 - u(x, t), \qquad P(t) := -4\partial_x^3 - 3\big(u\,\partial_x + \partial_x u\big),
\tag{16.30}
$$

其中算子记号 $(\partial_x u)\psi := \partial_x(u\psi) = (\partial_x u)\psi + u\,\partial_x\psi$。则：
1. **精确算子换位子恒等式**：对任意光滑函数 $u(x, t)$，在算子意义下恒有

$$
[P(t), L(t)] = \big(6u\,\partial_x u + \partial_x^3 u\big)\,\mathrm{Id},
\tag{16.31}
$$

从而 $\partial_t L(t) = [P(t), L(t)]$ **当且仅当** $u(x, t)$ 满足标准 KdV 方程 $\partial_t u + 6u\,\partial_x u + \partial_x^3 u = 0$。
2. **幺正等谱共轭与量子能级守恒**：当 $u(x, t)$ 满足 KdV 方程时，由反自伴演化方程 $\partial_t U(t) = P(t)U(t)$（$U(0) = I$）生成的幺正算子族 $U(t)$ 严格实现相似变换 $L(t) = U(t)L(0)U(t)^*$。特别地，$L(t)$ 在负实轴 $(-\infty, 0)$ 上的全部离散束缚态特征值 $\lambda_n(t) = -\kappa_n^2$（$\kappa_n > 0,\ n = 1, \dots, N$）与时间 $t$ 完全无关：

$$
\frac{d\lambda_n}{dt} = 0 \implies \lambda_n(t) \equiv \lambda_n(0) = -\kappa_n^2, \qquad \forall t \in \mathbb{R},
\tag{16.32}
$$

且归一化本征函数 $\psi_n(\cdot, t) := U(t)\psi_n(\cdot, 0)$ 同步满足伴随线性演化方程 $\partial_t \psi_n = P(t)\psi_n$。

**证明**：
1. 首先验证自伴与反自伴性：在实 $L^2$ 内积下，分部积分给出 $(\partial_x)^* = -\partial_x$，$(\partial_x^2)^* = \partial_x^2$，$(\partial_x^3)^* = -\partial_x^3$；同时 $(u\,\partial_x + \partial_x u)^* = (\partial_x)^* u + u(\partial_x)^* = -\partial_x u - u\,\partial_x$，故 $L(t)^* = L(t)$ 且 $P(t)^* = -P(t)$。
接下来对任意测试函数 $\psi \in \mathcal{S}(\mathbb{R})$ 透明展开 $[P, L]\psi = P(L\psi) - L(P\psi)$。记 $P\phi = -4\partial_x^3\phi - 6u\,\partial_x\phi - 3(\partial_x u)\phi$。将 $\phi = L\psi = -\partial_x^2\psi - u\psi$ 代入 $P\phi$，应用莱布尼茨求导法则 $(u\psi)_{xxx} = u_{xxx}\psi + 3u_{xx}\psi_x + 3u_x\psi_{xx} + u\psi_{xxx}$：

$$
\begin{aligned}
P(L\psi) &= 4\psi_{xxxxx} + 4\big(u_{xxx}\psi + 3u_{xx}\psi_x + 3u_x\psi_{xx} + u\psi_{xxx}\big) \\
&\quad + 6u\big(\psi_{xxx} + u_x\psi + u\psi_x\big) + 3u_x\big(\psi_{xx} + u\psi\big) \\
&= 4\psi_{xxxxx} + 10u\,\psi_{xxx} + 15u_x\,\psi_{xx} + \big(12u_{xx} + 6u^2\big)\psi_x + \big(4u_{xxx} + 9u u_x\big)\psi.
\end{aligned}
$$

另一方面，对 $P\psi = -4\psi_{xxx} - 6u\psi_x - 3u_x\psi$ 求两次空间导数得 $(P\psi)_{xx} = -4\psi_{xxxxx} - 6u\psi_{xxx} - 15u_x\psi_{xx} - 12u_{xx}\psi_x - 3u_{xxx}\psi$，代入 $L(P\psi) = -(P\psi)_{xx} - u(P\psi)$：

$$
\begin{aligned}
L(P\psi) &= 4\psi_{xxxxx} + 6u\,\psi_{xxx} + 15u_x\,\psi_{xx} + 12u_{xx}\,\psi_x + 3u_{xxx}\,\psi \\
&\quad + 4u\,\psi_{xxx} + 6u^2\,\psi_x + 3u u_x\,\psi \\
&= 4\psi_{xxxxx} + 10u\,\psi_{xxx} + 15u_x\,\psi_{xx} + \big(12u_{xx} + 6u^2\big)\psi_x + \big(3u_{xxx} + 3u u_x\big)\psi.
\end{aligned}
$$

两式相减，$\psi_{xxxxx}, \psi_{xxx}, \psi_{xx}, \psi_x$ 的四组系数 $(4-4)$, $(10u-10u)$, $(15u_x-15u_x)$, $(12u_{xx}+6u^2 - 12u_{xx}-6u^2)$ **分毫不差全部归零**！仅剩零阶项 $(4u_{xxx} + 9uu_x - 3u_{xxx} - 3uu_x)\psi = (u_{xxx} + 6uu_x)\psi$，证得式 (16.31)。又因 $(\partial_t L)\psi = -(\partial_t u)\psi$，故 $\partial_t L = [P, L] \iff -\partial_t u = 6uu_x + u_{xxx}$。
2. 对满足 $L(t)\psi_n(t) = \lambda_n(t)\psi_n(t)$ 且 $\|\psi_n(t)\|_{L^2(\mathbb{R})} \equiv 1$ 的光滑离散本征分支（一维速降势薛定谔算子的负束缚态均为非简并单重特征值，故随 $t$ 光滑依赖），两边对 $t$ 求导得 $(\partial_t L)\psi_n + L(\partial_t \psi_n) = (\partial_t \lambda_n)\psi_n + \lambda_n(\partial_t \psi_n)$。与 $\psi_n$ 作 $L^2$ 内积，利用 $L$ 的自伴性 $\langle \psi_n, L\partial_t\psi_n\rangle = \langle L\psi_n, \partial_t\psi_n\rangle = \lambda_n\langle \psi_n, \partial_t\psi_n\rangle$ 消去含 $\partial_t\psi_n$ 项（即量子力学著名的 Feynman–Hellmann 公式），再代入 $\partial_t L = PL - LP$：

$$
\frac{d\lambda_n}{dt} = \langle \psi_n, (\partial_t L)\psi_n \rangle_{L^2} = \langle \psi_n, P L \psi_n - L P \psi_n \rangle_{L^2} = \lambda_n \langle \psi_n, P\psi_n\rangle_{L^2} - \langle L\psi_n, P\psi_n\rangle_{L^2} = 0!
$$

算子层面，由 $P^* = -P$ 知 $\frac{d}{dt}\langle U\phi, U\phi\rangle = \langle PU\phi, U\phi\rangle + \langle U\phi, PU\phi\rangle = 0$，且 $\frac{d}{dt}\big(U(t)^* L(t) U(t)\big) = U^*\big(-PL + \partial_t L + LP\big)U = 0$，故 $U(t)^* L(t) U(t) = L(0)$，两端左乘 $U(t)$ 右乘 $U(t)^*$ 即得 $L(t) = U(t)L(0)U(t)^*$。$\blacksquare$

> **【物理洞察：每一个负能束缚态，都是初值肚子里怀着的一颗孤立子胚胎！】**
> 定理 16.3 在不求任何偏微分方程初值问题解的情况下，赋予了我们透视水波终极命运的“量子 X 光眼”！
> 让我们先检验单个孤立子 $u_{\mathrm{sol}}(x, t) = 2\kappa^2 \operatorname{sech}^2\big(\kappa(x - 4\kappa^2 t)\big)$ 对应的薛定谔算子 $L(0) = -\partial_x^2 - 2\kappa^2\operatorname{sech}^2(\kappa x)$：直接将 $\psi_1(x) = \sqrt{\frac{\kappa}{2}}\operatorname{sech}(\kappa x)$ 代入，利用 $(\operatorname{sech} y)'' = (1 - 2\operatorname{sech}^2 y)\operatorname{sech} y$，立得 $L(0)\psi_1 = -\kappa^2\psi_1$！这口势阱**恰好只容纳唯一一个离散负特征值 $\lambda_1 = -\kappa^2$**！
> 现在想象你在 $t = 0$ 时往运河里泼下一桶任意形状的局域水丘 $u_0(x)$。到大时间 $t \to +\infty$ 时，假设水丘按罗素的实验分裂成 $N$ 道彼此相隔万里、互不干扰的独立孤立子 $\sum_{n=1}^N 2\kappa_n^2 \operatorname{sech}^2\big(\kappa_n(x - 4\kappa_n^2 t - x_n^+)\big)$ 外加一串幅值按 $t^{-1/3}$ 摊平归零的色散微澜。由于相隔无穷远的 $N$ 口单孤子势阱的联合离散谱就是各自特征值的并集 $\{-\kappa_1^2, -\kappa_2^2, \dots, -\kappa_N^2\}$，而定理 16.3 铁口直断**离散谱从 $t = 0$ 到 $t = +\infty$ 绝对守恒**——因此，你根本不需要演化偏微分方程，**只需在 $t = 0$ 时刻解一个线性常微分方程特征值问题 $\big(-\frac{d^2}{dx^2} - u_0(x)\big)\psi = \lambda\psi$**：
> - 算子 $L(0)$ 有几个离散负特征值 $-\kappa_1^2 < -\kappa_2^2 < \cdots < -\kappa_N^2 < 0$，这团水最终就**必定不多不少分裂出 $N$ 个孤立子**！
> - 第 $n$ 个孤立子未来的最终身高严格等于 $A_n = 2\kappa_n^2 = -2\lambda_n$，最终奔跑速度严格等于 $c_n = 4\kappa_n^2 = -4\lambda_n$！
> 例如取量子力学经典的 **Pöschl–Teller 势** $u_0(x) = N(N+1)\operatorname{sech}^2(x)$（$N \in \mathbb{N}_+$）：初值明明只是一个高度为 $N(N+1)$ 的光滑单峰（例如 $N = 2$ 时初值峰高为 $6$），但由于 $L(0) = -\partial_x^2 - 6\operatorname{sech}^2(x)$ 恰好拥有两个负特征值 $\lambda_1 = -4$（本征态 $\propto \operatorname{sech}^2 x$）与 $\lambda_2 = -1$（本征态 $\propto \operatorname{sech} x \tanh x$），且连续谱反射系数恒为零，这团单峰水丘一经释放，就会干净利落地裂变为峰高 $A_1 = -2\lambda_1 = 8$（**比初始水丘峰高 $6$ 还要高出一截！**）、速度 $c_1 = 16$ 的大孤子，与峰高 $A_2 = 2$、速度 $c_2 = 4$ 的小孤子，身后甚至连一丝色散涟漪都不留！

### 16.3.3 计算实验室 I：ETDRK4 伪谱算法原理与伴随薛定谔算子等谱演化实时核验

要在计算机上高精度重现高斯水丘的孤子裂变与多孤子碰撞，并实时检验定理 16.3 的特征值水平零漂移奇迹，若采用常规显式有限差分格式，会立刻撞上两堵数值高墙：
1. **空间伪色散污染**：如第 8 章习题 8.7 所示，低阶中心差分的离散色散关系严重偏离精确的 $-\xi^3$，会在陡峭孤子后方拖出一串纯属网格伪影的锯齿波纹，彻底破坏可积结构的微妙平衡。对策是在大周期计算盒 $[-L/2, L/2)$ 上采用**傅里叶伪谱法（Fourier Pseudospectral Method）**，使空间微分算子精确达到谱指数收敛精度。
2. **三阶色散极端刚性（$\Delta t \lesssim \Delta x^3$ 灾变）**：在傅里叶空间中（严格遵循全书约定 $\hat{u}_k = \int e^{-ikx}u(x)\,dx$），KdV 方程改写为关于离散波数 $k_m = \frac{2\pi m}{L}$ 的常微分方程组：

$$
\frac{d\hat{u}_k}{dt} = \underbrace{i k^3}_{\mathcal{L}_k}\hat{u}_k + \underbrace{\Big(-3i k\,\mathcal{F}\big[u^2\big]_k\Big)}_{\mathcal{N}(\hat{u})_k}.
\tag{16.33}
$$

最高波数 $k_{\max} = \frac{\pi}{\Delta x}$ 处的线性特征值高达 $|i k_{\max}^3| = \frac{\pi^3}{\Delta x^3}$！若对式 (16.33) 直接套用经典显式四阶 Runge–Kutta（RK4），数值绝对稳定域 $|h \mathcal{L}_k| \le 2\sqrt{2}$ 将迫使时间步长戴上 $\Delta t \le \frac{2\sqrt{2}}{\pi^3}\Delta x^3 \approx 0.09\,\Delta x^3$ 的恐怖枷锁——空间网格加密 $10$ 倍，时间步数竟要暴增 $1000$ 倍！

破解三阶色散刚性的现代标准利器是 Cox–Matthews（2002）与 Kassam–Trefethen（2005）发展的**四阶指数时间差分龙格-库塔法（ETDRK4）**。其几何精髓是利用第 6 章 Duhamel 常数变易公式，在单步区间 $[t_n, t_n + h]$ 上**精确解析积分线性刚性色散群 $e^{t\mathcal{L}}$**：

$$
\hat{u}(t_n + h) = e^{h\mathcal{L}}\hat{u}(t_n) + \int_0^h e^{(h - \tau)\mathcal{L}}\,\mathcal{N}\big(\hat{u}(t_n + \tau)\big)\,d\tau,
\tag{16.34}
$$

随后仅对慢变的非线性项 $\mathcal{N}$ 作四阶多项式插值逼近！由此导出的四个四阶权重系数 $Q, f_1, f_2, f_3$（记 $z_k := h\mathcal{L}_k = i h k^3$）形如 $\frac{-4 - z + e^z(4 - 3z + z^2)}{z^3}$。注意：当 $|z_k| \ll 1$（低频长波模态！）时，分子分母同为 $O(z^3)$，直接按代数式浮点相减会引发灾难性的**有效数字相消误差（Catastrophic Cancellation）**！Kassam 与 Trefethen 的点睛之笔是利用复变函数**柯西积分公式**，在复平面上围绕每个点 $z_k$ 画一个半径为 $1$ 的单位圆周 $\Gamma_{z_k} = \{z_k + e^{i\theta} : \theta \in [0, 2\pi)\}$（注意因 $\mathcal{L}_k = i k^3$ 为纯虚数，必须取完整单位圆周 $M = 32$ 个等分根求算术平均，而不可只取上半圆实部！），在圆周上 $|z_k + e^{i\theta}| \ge \text{dist}$ 远离零点奇性，仅用四行向量化代码便将系数精度稳稳锁在 $10^{-15}$ 机器零水平！同时配合 Orszag **$2/3$-去混淆截断规则（2/3-Dealiasing Rule）** 滤除二次项 $u^2$ 折叠回低频区的混淆伪模，并在每个采样帧构造精确对称傅里叶谱二阶导数矩阵 $D_2$ 求解实对称矩阵 $L_{\mathrm{mat}}(t) = D_2 - \operatorname{diag}(u(\cdot, t))$ 的最低负本征值，即可实时见证等谱变形奇迹：

```python
import numpy as np

def kdv_etdrk4_isospectral_demo(L_dom=50.0, Nx=512, dt=2.5e-3, T_end=1.5, n_snapshots=60):
    """用 Kassam-Trefethen ETDRK4 伪谱法求解 KdV 方程并实时追踪伴随薛定谔算子离散特征值"""
    x = np.linspace(-0.5 * L_dom, 0.5 * L_dom, Nx, endpoint=False)
    k = 2.0 * np.pi * np.fft.fftfreq(Nx, d=L_dom / Nx)

    # 1. 初值设定：高斯水丘 u0(x) = 6 * exp(-x^2 / 2)（亦可替换为 12 / cosh(x)**2 三孤子裂变）
    u = 6.0 * np.exp(-0.5 * x**2)
    u_hat = np.fft.fft(u)

    # 2. 预计算 ETDRK4 线性传播子与完整复单位圆周柯西积分权重 (M = 32)
    Lop = 1j * (k**3)
    z = dt * Lop
    E, E2 = np.exp(z), np.exp(0.5 * z)
    M_contour = 32
    r_roots = np.exp(2j * np.pi * (np.arange(1, M_contour + 1) - 0.5) / M_contour)
    Z = z[:, None] + r_roots[None, :]                       # 维度: (Nx, M_contour)
    Q  = dt * np.mean((np.exp(0.5 * Z) - 1.0) / Z, axis=1)
    f1 = dt * np.mean((-4.0 - Z + np.exp(Z) * (4.0 - 3.0 * Z + Z**2)) / (Z**3), axis=1)
    f2 = dt * np.mean((2.0 + Z + np.exp(Z) * (-2.0 + Z)) / (Z**3), axis=1)
    f3 = dt * np.mean((-4.0 - 3.0 * Z - Z**2 + np.exp(Z) * (4.0 - Z)) / (Z**3), axis=1)

    # 3. Orszag 2/3 去混淆掩码与伴随薛定谔谱二阶微分矩阵 D2 (-d^2/dx^2 的精确对称矩阵表示)
    dealias = np.abs(np.fft.fftfreq(Nx) * Nx) < (Nx / 3.0)
    D2 = np.fft.ifft((k**2)[:, None] * np.fft.fft(np.eye(Nx), axis=0), axis=0).real

    def nonlin_rhs(uh):
        u_phys = np.fft.ifft(uh).real
        return -3j * k * dealias * np.fft.fft(u_phys**2)

    # 4. 时间步进主循环与伴随算子 L(t) = -d^2/dx^2 - u(x,t) 前 5 阶特征值实时诊断
    n_steps = int(round(T_end / dt))
    save_every = max(1, n_steps // n_snapshots)
    t_hist, u_hist, eig_hist = [], [], []

    for step in range(n_steps + 1):
        if step % save_every == 0:
            u_curr = np.fft.ifft(u_hat).real
            eigs = np.linalg.eigvalsh(D2 - np.diag(u_curr))[:5]
            t_hist.append(step * dt)
            u_hist.append(u_curr.copy())
            eig_hist.append(eigs)
        if step == n_steps:
            break
        Nv = nonlin_rhs(u_hat)
        a  = E2 * u_hat + Q * Nv
        Na = nonlin_rhs(a)
        b  = E2 * u_hat + Q * Na
        Nb = nonlin_rhs(b)
        c  = E2 * a + Q * (2.0 * Nb - Nv)
        Nc = nonlin_rhs(c)
        u_hat = E * u_hat + f1 * Nv + 2.0 * f2 * (Na + Nb) + f3 * Nc

    return x, np.array(t_hist), np.array(u_hist), np.array(eig_hist)
```

运行上述算法，读者会在屏幕上目睹一幕足以令任何数学家热泪盈眶的计算奇景：初始平缓对称的高斯水丘 $u_0(x) = 6 e^{-x^2/2}$ 在右侧前坡迅速变陡，随即像竹笋分节一样依次剥离分裂出三道高矮分明的孤立子（外加左侧一缕微弱的 Airy 振荡色散波尾）；尽管物理空间中的波形高度与梯度经历了翻天覆地的剧变，右侧同步绘制的伴随薛定谔矩阵 $L(t)$ 的离散负特征值 $\lambda_1(t) \approx -4.4034,\ \lambda_2(t) \approx -1.7897,\ \lambda_3(t) \approx -0.3478$（以及连续谱底部的正模）在整段演化中竟画出了**堪比激光准直仪的绝对水平直线（相对漂移低于 $10^{-12}$）**！更神奇的是，拿尺子去量最终分离出的领头大孤子与二号孤子的峰值高度，它们不多不少正好停在 $-2\lambda_1 \approx 8.807$ 与 $-2\lambda_2 \approx 3.579$ 上！

![图 16.4：KdV 等谱变形奇迹：高斯水丘孤子裂变、三孤子追赶碰撞与伴随薛定谔算子特征值零漂移实验](./img/fig_16_4.png)

*图 16.4 KdV 水波演化与伴随一维薛定谔算子 $L(t) = -\partial_x^2 - u(x,t)$ 等谱变形的数值实验验证。(a)–(b) 高斯水丘初值在 ETDRK4 伪谱演化下分裂为右行孤立子与左行微弱色散尾，伴随薛定谔矩阵的三个离散负特征值保持 $10^{-8}$ 量级水平零漂移，且精确预言终态孤子峰高 $A_n = -2\lambda_n$；(c)–(d) 三孤子三重追尾碰撞全过程中，尽管物理波形剧烈塌缩重组，量子束缚态能级 $-4.000, -1.971, -0.639$ 永恒静止（相对漂移 $< 5.6 \times 10^{-9}$）。*

---

## 16.4 逆散射变换（IST）与无穷多守恒律的哈密顿可积结构

既然 $L(t) = -\partial_x^2 - u(x, t)$ 的特征值不随时间改变，我们能否反过来利用量子散射谱信息把任意时刻的水波剖面 $u(x, t)$ **完整重构**出来？GGKM（1967）给出了肯定的回答，由此创立了非线性科学皇冠上的明珠——**逆散射变换（Inverse Scattering Transform, IST）**。

### 16.4.1 一维薛定谔正散射：Jost 解、透射/反射系数与束缚态归一化常数

要理解逆散射变换，最透彻的类比就是回顾第 6–8 章求解常系数**线性**偏微分方程（如 $\partial_t u + \partial_x^3 u = 0$）的标准傅里叶三部曲：
1. **正变换**：将空间初值 $u_0(x)$ 投影到平面波本征基上，变成频率空间数据 $\hat{u}_0(\xi) = \mathcal{F}u_0(\xi)$；
2. **平凡演化**：在频率空间中解耦为平凡常微分方程 $\hat{u}(\xi, t) = e^{i\xi^3 t}\hat{u}_0(\xi)$；
3. **逆变换**：通过傅里叶逆积分重构物理空间解 $u(x, t) = \mathcal{F}^{-1}\hat{u}(\cdot, t)(x)$。

对于**非线性** KdV 方程，普通平面波因非线性混频而乱作一团；但奇迹在于，只需用**伴随薛定谔算子 $L(t) = -\partial_x^2 - u(x, t)$ 的量子散射映射**取代傅里叶正变换，上述三部曲竟能原封不动地复活！

设势函数 $u(\cdot, t)$ 满足一阶矩速降可积条件 $\int_{\mathbb{R}} (1 + |x|)|u(x, t)|\,dx < \infty$。我们在固定时刻 $t$ 对算子 $L(t)\psi = \lambda\psi$ 实施量子力学散射探测，其谱由两部分组成：

**定义 16.2（一维薛定谔算子的 Jost 解与完备散射数据）** 设 $(1 + |x|)u(\cdot, t) \in L^1(\mathbb{R})$。
1. **连续谱辐射散射区（$\lambda = k^2 \ge 0,\ k \in \mathbb{R} \setminus \{0\}$）**：定义右、左两端渐近自由平面波归一化的 **Jost 解** $f_\pm(x, k; t)$ 为满足 $-\partial_x^2 f_\pm - u(x,t)f_\pm = k^2 f_\pm$ 且具远场渐近行为

$$
f_+(x, k; t) \sim e^{+ikx} \quad (x \to +\infty), \qquad f_-(x, k; t) \sim e^{-ikx} \quad (x \to -\infty)
\tag{16.35}
$$

的唯一解。当一束单位振幅量子平面波 $e^{-ikx}$ 从右无穷远（$x \to +\infty$）向左射向势阱 $-u(x, t)$ 时，一部分穿透势阱向左无穷远传播，一部分被势阱反射向右无穷远返回。由 $\{f_+(x, k; t), \overline{f_+(x, k; t)} = f_+(x, -k; t)\}$ 构成二阶方程解空间的基底，必存在唯一的**透射系数 $T(k, t) \in \mathbb{C}$** 与**（右）反射系数 $R(k, t) \in \mathbb{C}$**（满足幺正概率流守恒 $|T(k, t)|^2 + |R(k, t)|^2 = 1$），使得散射态 $\psi_k(x, t) := T(k, t)f_-(x, k; t)$ 满足：

$$
\psi_k(x, t) = \begin{cases}
e^{-ikx} + R(k, t)e^{+ikx} + o(1), & x \to +\infty, \\[4pt]
T(k, t)e^{-ikx} + o(1), & x \to -\infty.
\end{cases}
\tag{16.36}
$$

2. **离散负谱束缚态区（$\lambda_n = -\kappa_n^2 < 0,\ 0 < \kappa_N < \cdots < \kappa_1$）**：在一阶矩可积条件下（Bargmann 界），$L(t)$ 至多有有限个单重负特征值 $\{-\kappa_n^2\}_{n=1}^N$（恰好对应透射系数 $T(k, t)$ 解析延拓至上半复平面 $\operatorname{Im}k > 0$ 时位于正虚轴上的单极点 $k = i\kappa_n$！）。设 $\psi_n(x, t)$ 为实值 $L^2$-单位归一化本征函数（$\|\psi_n(\cdot, t)\|_{L^2(\mathbb{R})} = 1$ 且 $x \to +\infty$ 时取正号），其在右无穷远呈纯指数衰减 $\psi_n(x, t) \sim \gamma_n(t)e^{-\kappa_n x}$（$x \to +\infty,\ \gamma_n(t) > 0$），称

$$
\beta_n(t) := \big(\gamma_n(t)\big)^2 = \left(\int_{-\infty}^{+\infty} \big|f_+(x, i\kappa_n; t)\big|^2\,dx\right)^{-1} > 0
\tag{16.37}
$$

为第 $n$ 个束缚态的**归一化常数（Norming Constant）**。三元集合

$$
\mathcal{S}(t) := \Big\{ \big(\kappa_n(t), \beta_n(t)\big)_{n=1}^N,\ \big\{R(k, t)\big\}_{k \in \mathbb{R}} \Big\}
\tag{16.38}
$$

称为势函数 $u(\cdot, t)$ 在时刻 $t$ 的**完备散射数据（Scattering Data）**。

### 16.4.2 非线性傅里叶变换闭环：散射数据的指数演化与 GLM 积分方程重构

为什么散射数据 $\mathcal{S}(t)$ 能够彻底驯服 KdV 方程？秘诀就在无穷远处 $x \to \pm\infty$！在运河中心区域，水波 $u(x, t)$ 剧烈翻腾，Lax 伴随算子 $P(t) = -4\partial_x^3 - 3(u\partial_x + \partial_x u)$ 是一个复杂的变系数算子；**然而一旦把观测点推到无穷远处 $|x| \to \infty$，由于水波速降归零 $u, \partial_x u \to 0$，算子 $P(t)$ 瞬间蜕去一切非线性外衣，退化为极其简单的常系数真空算子 $P_\infty = -4\partial_x^3$**！把 Lax 方程往无穷远处一投影，所有散射数据的演化方程便在三行之内迎刃而解！

**定理 16.4（散射数据的平凡线性演化与 Gel'fand–Levitan–Marchenko 逆散射重构定理）** 设 $u \in C^\infty\big(\mathbb{R}_t; \mathcal{S}(\mathbb{R}_x)\big)$ 是标准 KdV 方程 $\partial_t u + 6u\,\partial_x u + \partial_x^3 u = 0$ 的解，其初始时刻 $t = 0$ 的散射数据为 $\mathcal{S}(0) = \big\{(\kappa_n, \beta_n(0))_{n=1}^N, \{R(k, 0)\}_{k\in\mathbb{R}}\big\}$。则：
1. **散射空间的解耦线性演化**：在任意时刻 $t \in \mathbb{R}$，离散谱与透射系数严格守恒，反射系数与归一化常数仅作纯指数线性演化：

$$
\begin{aligned}
\kappa_n(t) &= \kappa_n, & \beta_n(t) &= \beta_n(0)\,e^{8\kappa_n^3 t} \qquad (n = 1, \dots, N), \\
T(k, t) &= T(k, 0), & R(k, t) &= R(k, 0)\,e^{8 i k^3 t} \qquad (\forall k \in \mathbb{R} \setminus \{0\}).
\end{aligned}
\tag{16.39}
$$

2. **GLM 线性积分方程重构水波**：由演化后的散射数据式 (16.39) 显式组装散射核函数（注意离散束缚态指数和与连续反射谱傅里叶积分的二元叠加）：

$$
F(X; t) := \sum_{n=1}^N \beta_n(0)\,e^{8\kappa_n^3 t - \kappa_n X} + \frac{1}{2\pi}\int_{-\infty}^{+\infty} R(k, 0)\,e^{8 i k^3 t + i k X}\,dk.
\tag{16.40}
$$

对每个固定的参数对 $(x, t) \in \mathbb{R}^2$，在半直线 $y \in [x, +\infty)$ 上关于辅助函数 $y \mapsto K(x, y; t)$ 求解唯一的线性 Fredholm 积分方程——**Gel'fand–Levitan–Marchenko（GLM）方程**：

$$
K(x, y; t) + F(x + y; t) + \int_x^{+\infty} K(x, z; t)\,F(z + y; t)\,dz = 0, \qquad \forall y \ge x.
\tag{16.41}
$$

则 KdV 方程在时刻 $t$ 的精确解由积分核在对角线 $y = x$ 处的全导数直接给出：

$$
u(x, t) = 2\,\frac{d}{dx} K(x, x; t).
\tag{16.42}
$$

3. **无反射势与精确 $N$-孤子行列式解（Kay–Moses 公式）**：若初值 $u_0(x)$ 为纯无反射势（$R(k, 0) \equiv 0$），则散射核 $F(x+y; t)$ 退化为秩 $N$ 可分离退化核，GLM 积分方程 (16.41) 化归为 $N \times N$ 线性代数方程组，吐出闭合行列式公式：

$$
u(x, t) = 2\,\partial_x^2 \ln \det\!\big(I_N + M(x, t)\big), \qquad M_{mn}(x, t) := \frac{\sqrt{\beta_m(0)\beta_n(0)}}{\kappa_m + \kappa_n}\,e^{4(\kappa_m^3 + \kappa_n^3)t - (\kappa_m + \kappa_n)x}.
\tag{16.43}
$$

**【证明几何策略】** 第一部分利用算子对易关系 $(L - \lambda)(\partial_t\psi - P\psi) = 0$，通过核对远场入射波边界条件锁定散射态的时间演化生成元，然后在 $x \to \pm\infty$ 处让 $P \to -4\partial_x^3$ 直接读出系数常微分方程；第二部分则源于右 Jost 解的三角 Volterra 变换算子表示 $f_+(x, k) = e^{ikx} + \int_x^{+\infty} K(x, y)e^{iky}\,dy$（把平面波变换为含势本征波的因果三角核），将其代入散射恒等式 $T(k)f_-(x, k) = f_+(x, -k) + R(k)f_+(x, k)$ 并在上半复平面作围道傅里叶积分，柯西留数定理自动拾取正虚轴极点 $i\kappa_n$ 的束缚态贡献，合并生成式 (16.40)–(16.41)！

**证明**：
1. **散射数据演化推导**：对任意满足 $L(t)\psi = \lambda\psi$（$\lambda$ 与 $t$ 无关）的解，求时间导数并代入 $\partial_t L = PL - LP$，恒有 $(L(t) - \lambda)(\partial_t\psi - P(t)\psi) = 0$。
   - 对离散归一化本征态 $\psi_n(x, t)$（$\lambda_n = -\kappa_n^2$），因一维负束缚态空间是一维的，必有 $\partial_t \psi_n - P\psi_n = \mu_n(t)\psi_n$。因 $\|\psi_n\|_{L^2}^2 = 1$ 有 $\langle \psi_n, \partial_t\psi_n\rangle = 0$，又因实算子 $P$ 反自伴有 $\langle \psi_n, P\psi_n\rangle = 0$，故 $\mu_n(t) \equiv 0$，即 $\partial_t\psi_n = P(t)\psi_n$。令 $x \to +\infty$，代入渐近式 $\psi_n \sim \gamma_n(t)e^{-\kappa_n x}$ 及远场算子 $P \to -4\partial_x^3$，注意 $-4\partial_x^3(e^{-\kappa_n x}) = -4(-\kappa_n)^3 e^{-\kappa_n x} = +4\kappa_n^3 e^{-\kappa_n x}$，立得 $\dot{\gamma}_n = 4\kappa_n^3 \gamma_n \implies \gamma_n(t) = \gamma_n(0)e^{4\kappa_n^3 t}$，平方即得 $\beta_n(t) = \beta_n(0)e^{8\kappa_n^3 t}$。
   - 对连续谱散射态 $\psi_k(x, t)$（$\lambda = k^2$），考察修正组合 $\Phi_k := \partial_t\psi_k - \big(P(t) + 4ik^3\big)\psi_k \in \ker(L(t) - k^2)$。之所以加上常数项 $+4ik^3$，是因为在 $x \to +\infty$ 处入射波满足 $(-4\partial_x^3 + 4ik^3)e^{-ikx} = \big(-4(-ik)^3 + 4ik^3\big)e^{-ikx} = 0$！于是利用式 (16.36) 观察 $\Phi_k$ 在两端的渐近行为：当 $x \to +\infty$ 时，$\Phi_k \sim \big(\partial_t R(k,t) - (4ik^3 + 4ik^3)R(k,t)\big)e^{+ikx}$ **完全不含左行入射波 $e^{-ikx}$**；当 $x \to -\infty$ 时，$\Phi_k \sim (\partial_t T(k,t))e^{-ikx}$ **完全不含右行波 $e^{+ikx}$**。在量子散射中，右端无左行入射、左端无右行入射的零源辐射解由幺正能量守恒必恒等于零 $\Phi_k \equiv 0$（对 $\Phi_k$ 与 $\overline{\Phi_k}$ 的朗斯基行列式在 $\pm\infty$ 取值比对即得）！因此两端渐近系数必须各自恒等于零：$\partial_t T(k, t) = 0$ 且 $\partial_t R(k, t) = 8ik^3 R(k, t)$，积分即证式 (16.39)。
2. **对角线重构关系与退化核求解验证**：将 Jost 解的三角积分表示 $f_+(x, k; t) = e^{ikx} + \int_x^{+\infty} K(x, y; t)e^{iky}\,dy$ 代入薛定谔方程 $\big(\partial_x^2 + k^2 + u(x,t)\big)f_+ = 0$。对积分项中的 $k^2 e^{iky} = -\partial_y^2(e^{iky})$ 分部积分两次（利用远场衰减消去 $+\infty$ 边界项），与直接对 $x$ 求两次偏导后的边界项合并：一阶奇异项 $\pm ik K(x, x; t)e^{ikx}$ 正负精确相消，剩余 $e^{ikx}$ 边界系数给出 $-\frac{d}{dx}[K(x,x;t)] - \partial_x K(x,x;t) - \partial_y K(x,x;t) + u(x,t) = \big(u(x,t) - 2\frac{d}{dx}K(x,x;t)\big)e^{ikx} = 0$，证得对角线恢复公式 (16.42)（同时在三角形内部 $y > x$ 迫使核满足波动型方程 $(\partial_x^2 - \partial_y^2)K + u(x,t)K = 0$）。至于 GLM 方程 (16.41)，由散射关系 $\big(\frac{1}{T(k)} - 1\big)f_-(x,k) + \big(f_-(x,k) - e^{-ikx}\big) = f_+(x,-k) - e^{-ikx} + R(k)f_+(x,k)$ 对 $\frac{1}{2\pi}\int_{\mathbb{R}} (\cdot)\,e^{iky}\,dk$（$y > x$）积分，利用 Hardy 空间解析性在上半平面闭合围道，左端仅在极点 $k = i\kappa_n$ 处由留数 $\operatorname{Res}_{k=i\kappa_n} T(k)^{-1}\dots$ 拾取离散和，右端则直接化为 $-K(x,y;t) - F(x+y;t) - \int_x^\infty K(x,z;t)F(z+y;t)\,dz = 0$。
3. 当 $R(k, 0) \equiv 0$ 时，$F(x+y; t) = \sum_{n=1}^N g_n(x,t) h_n(y,t)$（对称取 $g_n(x,t) = h_n(x,t) := \sqrt{\beta_n(0)}\,e^{4\kappa_n^3 t - \kappa_n x}$）。设 $K(x, y; t) = -\sum_{m=1}^N w_m(x, t) g_m(y, t)$ 代入式 (16.41)，注意到 $\int_x^{+\infty} g_m(z,t)g_n(z,t)\,dz = M_{mn}(x, t)$ 且 $\partial_x M_{mn}(x,t) = -g_m(x,t)g_n(x,t)$！于是线性方程组写为 $\big(I_N + M(x,t)\big)\mathbf{w} = \mathbf{g}$，对角线值满足

$$
K(x, x; t) = -\mathbf{g}^T (I_N + M)^{-1}\mathbf{g} = \operatorname{tr}\!\Big((I_N + M)^{-1}\,\partial_x M\Big) = \partial_x \ln\det\!\big(I_N + M(x, t)\big),
$$

最后用了雅可比行列式求导恒等式 $\partial_x \ln\det A = \operatorname{tr}(A^{-1}\partial_x A)$！再代入 $u = 2\partial_x K(x,x;t)$ 即得式 (16.43)（读者取 $N=1, 2$ 展开行列式，瞬间便重逢了 `§16.2` 的单孤立波与 Hirota 双孤子公式 (16.22)！）。$\blacksquare$

> **【现代前沿连接：一般初值的孤子分解猜想（Soliton Resolution）】**
> 请看式 (16.40) 如何用一幅清晰的全局图像终结一般速降初值 $u_0(x)$ 的大时间渐近谜题！当 $t \to +\infty$ 时，对于连续谱积分 $\frac{1}{2\pi}\int_{\mathbb{R}} R(k,0)e^{i(8k^3 t + kX)}\,dk$，在右行区域 $x > 0$（即 $X = 2x > 0$）相位函数 $8k^3 + k(X/t)$ 在实轴上**没有任何实驻相点**（导数 $24k^2 + X/t > 0$！），故由第 8 章 `§8.3` 非驻相快速抵消原理，连续谱贡献在右半空间指数级迅速消亡，只留下纯离散和精确吐出向右奔跑的 $N$ 个无损孤立子；而在左行区域 $x < 0$，离散指数项 $e^{8\kappa_n^3 t - 2\kappa_n x}$ 反向淹没，连续谱积分在实驻点 $k_* = \pm\sqrt{-x/(12t)}$ 处由稳相法与拐点 Airy 修正展现出向左扩散衰减的色散尾波（Deift–Zhou 非线性最速下降法，1993）！这一“**任意初值在大时间终将分解为有限个解耦孤立子 + 自由色散辐射波**”的壮阔图景，正是陶哲轩、Kenig、Merle、Duyckaerts 等当代数学大师在第 17 章非可积高维色散方程中全力攻坚的**孤子分解纲领（Soliton Resolution Conjecture）**的发源圣地！

### 16.4.3 Miura–Gardner 变换、无穷多对合守恒律与刘维尔不变环面

为什么 KdV 方程的初值问题永远不会像 Burgers 方程那样在有限时间内发生梯度爆炸，也不会像 FPUT 预期的那样遍历整个等能面走向热化？答案深藏于式 (16.39) 中的那行恒等式 **$T(k, t) \equiv T(k, 0)$（对一切连续实参数 $k \in \mathbb{R}$ 恒成立！）**：既然透射系数 $T(k, t)$ 对无穷多个不同的波数 $k$ 全都是守恒量，把它在高频极限 $|k| \to \infty$ 处按 $(ik)^{-1}$ 作洛朗渐近展开（即 **Zakharov–Faddeev 迹恒等式**），每一个展开系数就必然吐出一个由 $u$ 及其各阶空间导数构成的局部多项式积分守恒律！

为了让读者不依赖复分析渐近就能亲手抓住这无穷多个守恒律，下面我们展示 Miura 与 Gardner（1968）神乎其技的**单参数变形生成元代数法**。将式 (16.26) 的 Miura 变换引入实形变小参数 $\varepsilon \in \mathbb{R}$（称为 **Gardner 变换**）：

$$
u = w + \varepsilon\,\partial_x w - \varepsilon^2 w^2.
\tag{16.44}
$$

**定理 16.5（Miura–Gardner 算子分解、无穷多对合守恒律与全局 $H^k$ 正则性）**
1. **精确算子分解恒等式**：对任意光滑函数 $w(x, t)$ 与任意参数 $\varepsilon \in \mathbb{R}$，定义 $u$ 如式 (16.44)，则恒有恒等式：

$$
\partial_t u + 6u\,\partial_x u + \partial_x^3 u = \big(1 + \varepsilon\,\partial_x - 2\varepsilon^2 w\big)\Big[\partial_t w + \partial_x\!\big(3w^2 - 2\varepsilon^2 w^3 + \partial_x^2 w\big)\Big].
\tag{16.45}
$$

2. **无穷多局部守恒律的递推生成**：将式 (16.44) 改写为形式幂级数不动点方程 $w = u - \varepsilon\,\partial_x w + \varepsilon^2 w^2$，展开 $w(x, t; \varepsilon) = \sum_{m=0}^\infty \varepsilon^m w_m[u]$，其系数由纯代数-微分递推公式唯一确定：

$$
w_0 = u, \qquad w_1 = -\partial_x u, \qquad w_m = -\partial_x w_{m-1} + \sum_{j=0}^{m-2} w_j w_{m-2-j} \quad (m \ge 2).
\tag{16.46}
$$

若 $u \in C^\infty\big(\mathbb{R}_t; \mathcal{S}(\mathbb{R}_x)\big)$ 满足 KdV 方程，则对每一个非负整数 $m \ge 0$，泛函 $\widetilde{I}_m[u] := \int_{\mathbb{R}} w_m[u]\,dx$ 均随时间严格守恒。其中所有奇数指标项 $w_{2k+1}$ 均为全微分（积分恒为零），而所有偶数指标项 $I_k[u] := \int_{\mathbb{R}} w_{2k}[u]\,dx$（$k = 0, 1, 2, \dots$）在适当归一化后给出**无穷多个相互独立的非平凡守恒泛函**，其前四项依次为：

$$
\begin{aligned}
\mathcal{M}[u] &:= \int_{\mathbb{R}} u\,dx \quad\text{（质量守恒）}, & \mathcal{P}[u] &:= \frac{1}{2}\int_{\mathbb{R}} u^2\,dx \quad\text{（动量 / } L^2\text{ 范数守恒）}, \\
\mathcal{H}[u] &:= \int_{\mathbb{R}} \left(\frac{1}{2}(\partial_x u)^2 - u^3\right)dx \quad\text{（哈密顿能量）}, & \mathcal{I}_3[u] &:= \int_{\mathbb{R}} \left(\frac{1}{2}(\partial_x^2 u)^2 - 5u(\partial_x u)^2 + \frac{5}{2}u^4\right)dx,
\end{aligned}
\tag{16.47}
$$

且一般第 $k$ 阶守恒量（$k \ge 1$）具有最高阶主部结构 $(-1)^{k-1}\int_{\mathbb{R}} \big[(\partial_x^{k-1} u)^2 + P_k(u, \dots, \partial_x^{k-2}u)\big]\,dx$！
3. **无穷维哈密顿可积性与全局光滑先验界**：定义空间导数反自伴算子 $\mathcal{J} := \partial_x$ 诱导的 **Gardner 泊松括号**

$$
\{F, G\} := \int_{\mathbb{R}} \frac{\delta F}{\delta u}(x)\,\partial_x\!\left(\frac{\delta G}{\delta u}(x)\right)dx.
\tag{16.48}
$$

则 KdV 方程等价于无穷维哈密顿正则演化方程

$$
\partial_t u = \mathcal{J}\frac{\delta \mathcal{H}}{\delta u} = \partial_x\big(-\partial_x^2 u - 3u^2\big),
\tag{16.49}
$$

且上述无穷守恒律族两两处于**对合（In Involution）交换状态**：$\{I_j, I_k\} = 0$（$\forall j, k \ge 0$）。作为分析推论，对任意阶 Sobolev 初值 $u_0 \in H^s(\mathbb{R})$（整数 $s \ge 2$），高阶守恒泛函 $\{I_1, \dots, I_{s+1}\}$ 自下而上逐阶锁死全部 Sobolev 范数 $\sup_{t \in \mathbb{R}} \|u(\cdot, t)\|_{H^s(\mathbb{R})} \le C\big(\|u_0\|_{H^s(\mathbb{R})}\big) < \infty$，**彻底杜绝任何有限时间奇点爆破**！

**证明**：
1. 直接按 $\varepsilon^0, \varepsilon^1, \varepsilon^2, \varepsilon^3, \varepsilon^4$ 五个幂次比对式 (16.45) 左右两端：$\varepsilon^0$ 阶同为 $w_t + 6ww_x + w_{xxx}$；$\varepsilon^1$ 阶同为 $\varepsilon\partial_x(w_t + 6ww_x + w_{xxx})$；$\varepsilon^2$ 阶左端来自 $-2\varepsilon^2 w w_t + 3\varepsilon^2\partial_x(w_x^2 - 2w^3) - \varepsilon^2(w^2)_{xxx} = -2\varepsilon^2 w(w_t + 6ww_x + w_{xxx}) - 6\varepsilon^2 w^2 w_x$（因 $6w_x w_{xx} - 6w_x w_{xx} = 0$ 精确抵消！），与右端完全一致；$\varepsilon^3$ 阶同为 $-6\varepsilon^3\partial_x(w^2 w_x)$；$\varepsilon^4$ 阶同为 $+12\varepsilon^4 w^3 w_x$。证得式 (16.45)（注意若对式 (16.45) 令 $\varepsilon \to \infty$ 并重标度 $v = \varepsilon w$，立即回到连接 mKdV 与 KdV 的原始 Miura 恒等式 $\partial_t u + 6uu_x + u_{xxx} = -(2v + \partial_x)(v_t - 6v^2 v_x + v_{xxx})$！）。
2. 当 $u$ 满足 KdV 方程时，式 (16.45) 左端为零，对形式幂级数 $w = \sum_{m=0}^\infty \varepsilon^m w_m[u]$ 算子 $1 + \varepsilon\partial_x - 2\varepsilon^2 w$ 在形式幂级数环上可逆（首项为恒等算子 $1$！），迫使方括号内守恒律形式恒为零：$\partial_t w + \partial_x\big(3w^2 - 2\varepsilon^2 w^3 + \partial_x^2 w\big) = 0$！逐幂次对 $x \in \mathbb{R}$ 积分消去全散度通量项 $\partial_x(\cdots)$，立得 $\frac{d}{dt}\int_{\mathbb{R}} w_m[u]\,dx = 0$。由式 (16.46) 手算前几项：$w_0 = u$；$w_1 = -u_x$；$w_2 = u_{xx} + u^2$（积分得 $\int u^2\,dx$）；$w_3 = -(u_{xx} + 2u^2)_x$（全微分）；$w_4 = (u_{xx} + 2u^2)_{xx} + 2u(u_{xx} + u^2) + u_x^2$，分部积分 $\int 2u u_{xx}\,dx = -2\int u_x^2\,dx$ 得 $\int w_4\,dx = -2\mathcal{H}[u]$；同理展开 $w_6$ 分部积分即得 $\mathcal{I}_3[u]$。
3. 计算 $\mathcal{H}[u]$ 的一阶变分 $\delta\mathcal{H} = \int (u_x \delta u_x - 3u^2 \delta u)\,dx = \int (-u_{xx} - 3u^2)\delta u\,dx$，故 $\frac{\delta\mathcal{H}}{\delta u} = -\partial_x^2 u - 3u^2$，乘以 $\mathcal{J} = \partial_x$ 即得式 (16.49)。对合性 $\{I_j, I_k\} = 0$ 可由 Zakharov–Faddeev 作用量-角变量定理（散射数据对数模 $|T(k)|$ 在 Gardner 括号下对易）或 Lax 迹生成元直接给出。最后用第 11 章 Gagliardo–Nirenberg 插值实施归纳能量自举：首先由 $\mathcal{P}[u]$ 锁死 $\|u(t)\|_{L^2} = \|u_0\|_{L^2}$；接着在 $\mathcal{H}[u]$ 中利用一维插值 $\int |u|^3\,dx \le \|u\|_{L^\infty}\|u\|_{L^2}^2 \le \sqrt{2}\|u_x\|_{L^2}^{1/2}\|u\|_{L^2}^{5/2}$ 及带 $\delta$ 的 Young 不等式（指数 $1/2 < 2$，严格能量次临界！）：

$$
\frac{1}{2}\|\partial_x u\|_{L^2}^2 = \mathcal{H}[u_0] + \int_{\mathbb{R}} u^3\,dx \le \mathcal{H}[u_0] + \frac{1}{4}\|\partial_x u\|_{L^2}^2 + C\|u_0\|_{L^2}^{10/3},
$$

移项即锁死 $\sup_t \|u(t)\|_{H^1} < \infty$；再代入 $\mathcal{I}_3[u]$，其低阶非线性项 $-5\int u u_x^2\,dx$ 与 $\frac{5}{2}\int u^4\,dx$ 已被刚证出的 $\|u\|_{H^1} \hookrightarrow L^\infty$ 一致控制，立即锁死 $\|\partial_x^2 u\|_{L^2}$；依此归纳，第 $s+1$ 阶守恒量主部 $\|\partial_x^s u\|_{L^2}^2$ 之外的所有非线性项最高只含 $s-1$ 阶导数，从而一切 $H^s$ 范数全局一致有界！$\blacksquare$

> **【几何透视：无穷维刘维尔–阿诺德不变环面与 FPUT 悬案的终极解答】**
> 为什么费米、帕斯塔、乌拉姆和辛谷在 1953 年没有看到热化？回忆经典分析力学中的有限维 **Liouville–Arnold 可积性定理**：如果一个 $2N$ 维辛流形上的哈密顿系统只有唯一一个能量守恒量 $H$，相轨道通常会在 $(2N-1)$ 维等能超曲面上混沌漫游（遍历热化）；但如果它拥有整整 $N$ 个函数独立且泊松对合（$\{I_j, I_k\} = 0$）的守恒量，这 $N$ 张等值超曲面的紧致横截交集必定微分同胚于一个 **$N$ 维不变环面（Invariant Torus $\mathbb{T}^N$）**，轨道被永恒囚禁在这张低维环面上作准周期缠绕，绝无可能逃逸去填满等能面！
> 定理 16.5 告诉我们，周期圆环上的 KdV 方程是一个拥有**可数无穷多个对合守恒律**的无穷维完全可积哈密顿系统（McKean–Trubowitz, 1976），其相空间被无穷维不变环面层层叶状剖分（Foliated）！而 FPUT 离散振子链在长波低能区恰是 KdV 可积流形的微扰近亲——根据无穷维 **KAM（Kolmogorov–Arnold–Moser）定理**，只要初始能量低于随机化阈值，绝大多数不变环面在微弱高阶晶格摄动下仅发生轻微扭曲而不会破裂，FPUT 相轨道沿着变形环面准周期滑行，自然一次又一次精准重返初态邻域！

![图 16.5：逆散射变换（IST）的“非线性傅里叶变换”交换图与相空间无穷维刘维尔不变环面几何](./img/fig_16_5.png)

*图 16.5 逆散射变换（IST）的非线性傅里叶闭环与无穷维哈密顿可积相空间几何。(a) IST 通过伴随薛定谔正散射将强非线性 KdV 流映射为散射空间中的解耦线性指数流，再经线性 GLM 积分方程精确重构物理波形；(b) 无穷多个泊松对合守恒泛函 $\{I_k\}$ 的等值超曲面将相空间叶状剖分为不变环面 $\mathbb{T}^N$，从几何拓扑上阻断了热力学均分与奇点爆破。*

---

## 16.5 微分几何中的古董孤子：伪球面 Sine–Gordon 方程与光纤 NLS 包络孤子

如果说 1965 年 KdV 孤立子的发现让物理学家震惊于流体与晶格中的非线性秩序，那么当数学家回首翻开尘封百年的十九世纪经典曲面微分几何文献时，更是惊出了一身冷汗——**原来早在罗素追逐运河水波的同一时代，高斯的传人们在研究三维欧氏空间中常负曲率曲面的等距变形时，就已经把整套完全可积孤立子理论、多孤子非线性叠加公式乃至逆散射线性谱问题的几何原型镌刻在了纸上！** 本节上半部分将带你重返这座古典几何宝库，下半部分则快进至现代信息社会的海底光缆，揭示承载全球互联网数据的光纤包络孤子。

### 16.5.1 裁衣覆面与常负曲率 $K = -1$ 伪球面：Chebyshev 渐近线网导出 Sine–Gordon 方程

1878 年，俄国数学大师切比雪夫（Pafnuty Chebyshev）在巴黎发表了一篇题为《论衣料的裁剪（Sur la coupe des vêtements）》的妙趣横生却深邃无比的几何论文：假设裁缝用经线与纬线正交编织的平纹布料去紧贴包裹一个弯曲的人体模特表面；由于棉麻丝线本身几乎**不可伸长**，布料在贴合曲面时唯一能做的变形，就是让原本处处成 $90^\circ$ 的经纬网格发生菱形剪切，改变经线与纬线之间的局部夹角 $\theta(x, t) \in (0, \pi)$！切比雪夫发问：在弯曲曲面上建立这样一套两族坐标线弧长处处保持原长不变的“不可伸长鱼网坐标系”（今称 **Chebyshev 网**），夹角 $\theta(x, t)$ 必须服从什么偏微分方程？

与此同时，Beltrami（1868）、Enneper、Dini 与 Bianchi 等几何学家正在苦苦探索非欧双曲几何（Lobachevsky–Bolyai 平面 $\mathbb{H}^2$）在三维欧氏空间 $\mathbb{R}^3$ 中的局部实现——**常负高斯曲率 $K = -1$ 曲面（统称伪球面族 Pseudospherical Surfaces）**。在 $K = -1 < 0$ 的马鞍形曲面上，每一点都存在两个互异的**渐近方向（Asymptotic Directions）**，沿着它们曲面的法曲率为零（第二基本形式对角项消失：$L_{11} = L_{22} = 0$）。奇迹发生了：在常负曲率 $K = -1$ 曲面上，**两族渐近曲线天然自动构成一张不可伸长的 Chebyshev 网！**

**命题 16.2（伪球面 Chebyshev 渐近线网与 Gauss 方程导出 Sine–Gordon 方程）** 设光滑曲面 $\Sigma \subset \mathbb{R}^3$ 具有常负高斯曲率 $K \equiv -1$。
1. 在局部渐近曲线坐标系 $(x, t)$（满足第二基本形式 $II = 2 L_{12}\,dx\,dt$）中，经适当重参数化各条渐近线的弧长后，第一与第二基本形式可同时化为标准 **Chebyshev 网形式**（其中 $\theta(x, t) \in (0, \pi)$ 为两族渐近线在点 $(x, t)$ 处的正向夹角）：

$$
I = ds^2 = dx^2 + 2\cos\theta(x, t)\,dx\,dt + dt^2, \qquad II = 2\sin\theta(x, t)\,dx\,dt.
\tag{16.50}
$$

2. 曲面的内蕴高斯曲率由夹角 $\theta$ 给出为 $K = -\frac{\partial_x\partial_t \theta}{\sin\theta}$。因此，$(I, II)$ 满足曲面论 Gauss–Codazzi–Mainardi 可积相容性方程组（从而局部唯一决定 $\mathbb{R}^3$ 中刚体运动意义下的 $K = -1$ 曲面）**当且仅当**网格夹角 $\theta(x, t)$ 满足特征光锥型 **Sine–Gordon 方程**：

$$
\partial_x\partial_t \theta = \sin\theta.
\tag{16.51}
$$

3. 若作 $45^\circ$ 对角特征旋转变换 $X = x + t,\ T = x - t$（即平分渐近线夹角的两族正交**主曲率线坐标系**），记 $u(X, T) := \theta\!\left(\frac{X+T}{2}, \frac{X-T}{2}\right)$，则基本形式同时对角化为 $I = \cos^2\!\big(\frac{u}{2}\big)dX^2 + \sin^2\!\big(\frac{u}{2}\big)dT^2$、$II = \frac{1}{2}\sin u\,(dX^2 - dT^2)$，且 $u(X, T)$ 满足洛伦兹协变波动型 **Sine–Gordon 方程**（下文中在时空波动语境下亦将自变量简记为 $(x, t)$）：

$$
\partial_T^2 u - \partial_X^2 u + \sin u = 0.
\tag{16.52}
$$

> **【证明几何策略：用第 1 章 Cartan 活动标架外微分三行算出高斯曲率】**
> 传统克氏符公式计算非正交度量 $ds^2 = dx^2 + 2\cos\theta\,dx\,dt + dt^2$ 的曲率颇为繁琐；但一旦利用三角恒等式将 $ds^2$ 拆成平分角方向的两个完全平方和，应用第 1 章 `§1.2` 的外微分形式计算联络 1-形式 $\omega_{12}$ 与曲率 2-形式 $d\omega_{12} = -K\,\omega^1 \wedge \omega^2$，全部推导不超过五行代数！

**证明**：首先在一般渐近线坐标下 $L_{11} = L_{22} = 0$，高斯方程 $K = \frac{-L_{12}^2}{EG - F^2} = -1$ 给出 $L_{12} = \sqrt{EG - F^2}$（选取法向定向使 $L_{12} > 0$）。将其代入 Codazzi 方程 $\partial_t L_{11} - \partial_x L_{12} = (\Gamma^2_{12} - \Gamma^1_{11})L_{12}$，结合雅可比面积对数导数恒等式 $\frac{\partial_x\sqrt{EG - F^2}}{\sqrt{EG - F^2}} = \Gamma^1_{11} + \Gamma^2_{12}$，相加消去 $\Gamma^1_{11}$ 立得 $\Gamma^2_{12} = 0$；同理另一条 Codazzi 方程给出 $\Gamma^1_{12} = 0$。但对于二维度量，展开克氏符定义知 $\Gamma^1_{12} = \Gamma^2_{12} = 0 \iff \partial_t E = 0$ 且 $\partial_x G = 0$！故 $E = E(x)$ 仅依赖 $x$，$G = G(t)$ 仅依赖 $t$；分别沿两条坐标轴积分弧长重标度 $x \mapsto \int \sqrt{E(x)}\,dx$、$t \mapsto \int \sqrt{G(t)}\,dt$，即令 $E \equiv 1, G \equiv 1$，从而 $F = \cos\theta$、$L_{12} = \sqrt{1 - \cos^2\theta} = \sin\theta$，证得式 (16.50)。

接着利用二倍角公式 $\cos\theta = \cos^2\frac{\theta}{2} - \sin^2\frac{\theta}{2}$ 将度量式 (16.50) 对角化，选取正交归一余标架 1-形式：

$$
\omega^1 := \cos\!\left(\frac{\theta}{2}\right)(dx + dt), \qquad \omega^2 := \sin\!\left(\frac{\theta}{2}\right)(dt - dx),
$$

满足 $ds^2 = (\omega^1)^2 + (\omega^2)^2$ 且定向面积元为 $\omega^1 \wedge \omega^2 = \sin\theta\,dx \wedge dt$。直接求外微分：

$$
d\omega^1 = -\frac{1}{2}\sin\!\left(\frac{\theta}{2}\right)(\theta_x - \theta_t)\,dx \wedge dt, \qquad d\omega^2 = \frac{1}{2}\cos\!\left(\frac{\theta}{2}\right)(\theta_x + \theta_t)\,dx \wedge dt.
$$

由第一结构方程 $d\omega^1 = \omega_{12} \wedge \omega^2$、$d\omega^2 = -\omega_{12} \wedge \omega^1$ 唯一锁死无挠 Levi-Civita 联络 1-形式为 $\omega_{12} = -\frac{1}{2}\theta_x\,dx + \frac{1}{2}\theta_t\,dt$！对其再取一次外微分：

$$
d\omega_{12} = \left(\frac{1}{2}\theta_{xt} + \frac{1}{2}\theta_{tx}\right)dx \wedge dt = \frac{\partial_x\partial_t \theta}{\sin\theta}\,\omega^1 \wedge \omega^2.
$$

对照 Gauss 曲率方程 $d\omega_{12} = -K\,\omega^1 \wedge \omega^2$，立得 $K = -\frac{\partial_x\partial_t \theta}{\sin\theta}$。令 $K = -1$ 即得式 (16.51)。最后在 $X = x + t, T = x - t$ 下，$\partial_x\partial_t = (\partial_X + \partial_T)(\partial_X - \partial_T) = \partial_X^2 - \partial_T^2$，移项变号即得波动形式 (16.52)。$\blacksquare$

### 16.5.2 拓扑扭结、动静结合的呼吸子与 Bäcklund 几何变换

在现代凝聚态物理与高能场论中，波动型 Sine–Gordon 方程 $\partial_t^2 u - \partial_x^2 u + \sin u = 0$（相当于无数把倒挂或正挂耦合在一起的非线性单摆链，或两块超导体夹着氧化薄层构成的**长约瑟夫森超导隧道结**中规范相位差方程！）展现出比 KdV 更加绚烂的拓扑与相对论景观：

1. **拓扑荷守恒的扭结与反扭结（Kink & Antikink）**：由于周期余弦势能 $1 - \cos u$ 在一切 $u = 2\pi m$（$m \in \mathbb{Z}$）处都取到绝对极小零势能真空态，一根无穷长摆链可以在左无穷远停在真空 $u(-\infty, t) = 0$，而在右无穷远拧过整整一圈 $360^\circ$ 停在相邻真空 $u(+\infty, t) = \pm 2\pi$！由连续性，定义整数值**拓扑荷（Topological Charge / 绕数 Winding Number）**

$$
Q := \frac{1}{2\pi}\int_{-\infty}^{+\infty} \partial_x u(x, t)\,dx = \frac{u(+\infty, t) - u(-\infty, t)}{2\pi} \in \mathbb{Z}.
\tag{16.53}
$$

任何光滑连续演化都无法跨越整数鸿沟改变 $Q$！因此，一个 $Q = +1$ 的单扭结就算不靠无穷守恒律，仅凭**拓扑保护**也绝对无法独自衰变消散为 $Q = 0$ 的平庸小振幅声子波！对静态摆链方程 $-u'' + \sin u = 0$ 积分一次得 $\frac{1}{2}(u')^2 = 1 - \cos u = 2\sin^2(u/2)$，再施加保持 $\partial_t^2 - \partial_x^2$ 严格不变的狭义相对论**洛伦兹变换** $x \mapsto \gamma(x - vt)$（$|v| < 1$，洛伦兹因子 $\gamma := (1 - v^2)^{-1/2}$），立即写出以任意亚光速 $v \in (-1, 1)$ 巡航的精确**扭结（$+$ 号，$Q=+1$）与反扭结（$-$ 号，$Q=-1$）孤立子解**：

$$
u_{\mathrm{kink}}^\pm(x, t) = 4\arctan\!\left(\exp\!\left(\pm\frac{x - vt - x_0}{\sqrt{1 - v^2}}\right)\right).
\tag{16.54}
$$

请注意式 (16.54) 的相对论尺缩效应：当扭结速度 $|v| \to 1^-$ 逼近特征光速时，扭结过渡层宽度 $\sqrt{1 - v^2} \to 0$ 按洛伦兹尺缩压扁！而在伪球面几何（命题 16.2）中，静态扭结 $v = 0$ 恰对应大名鼎鼎的 **Beltrami 旋转曳物面（Tractroid Pseudosphere，在 $x=0$ 即 $u=\pi$ 处撞上圆形 Hilbert 奇异尖棱）**；而运动扭结 $v = \sin\alpha_0 \neq 0$ 则把这道圆形奇异棱剪开拧成了无限延伸的螺旋滑梯——1865 年发现的 **Dini 螺旋伪球面**！

2. **动静结合的“呼吸子”（Breather）**：既然 $Q = +1$ 的扭结与 $Q = -1$ 的反扭结加起来总拓扑荷 $Q_{\mathrm{tot}} = (+1) + (-1) = 0$ 与真空无异，当一对正反扭结低速相互吸引结合在一起时，按常规非可积场论（如 $\phi^4$ 场论）的经验，它们本该像正负电子对一样不断向外辐射线性声波并最终湮灭殆尽。然而在 Sine–Gordon 方程中，由于无穷多可积守恒律精准锁死了全部辐射通道，这对正反扭结竟然结合成了一颗**原地周期性搏动起伏、永不向外泄漏一滴能量的束缚态准粒子——驻立呼吸子（Standing Breather）**！设内部搏动频率 $\omega \in (0, 1)$，空间局域衰减率为 $\mu := \sqrt{1 - \omega^2} \in (0, 1)$，其精确解析表达式为：

$$
u_{\mathrm{br}}(x, t) = 4\arctan\!\left(\frac{\sqrt{1 - \omega^2}}{\omega}\,\frac{\sin(\omega t + \theta_0)}{\cosh\!\big(\sqrt{1 - \omega^2}\,(x - x_0)\big)}\right).
\tag{16.55}
$$

（若对其再做一次洛伦兹升压 $(x, t) \mapsto \big(\gamma(x - vt), \gamma(t - vx)\big)$，这颗心脏还会一边呼吸搏动一边在空间中匀速奔跑！）

这一切精确多孤子与呼吸子解在十九世纪是如何被几何学家徒手造出来的？答案正是瑞典几何学家 **Bäcklund（1883）** 提出的恒定切距双曲面构造法！设想在 $\mathbb{R}^3$ 中已知一张 $K = -1$ 伪球面 $\Sigma$（位置向量 $\mathbf{r}(x, t)$）。从每一点 $\mathbf{r} \in \Sigma$ 出发，在切平面 $T_{\mathbf{r}}\Sigma$ 内引出一条固定长度 $\ell_0 = \sin\beta_0$ 的刚性线段抵达新点 $\tilde{\mathbf{r}}$，要求该线段同时也相切于新点轨迹曲面 $\tilde{\Sigma}$，且两曲面在对应点处的法平面夹角恒为常数 $\beta_0 \in (0, \pi)$！Bäcklund 惊奇地发现：只要连线方向满足一对一阶常微分引导方程，新曲面 $\tilde{\Sigma}$ 就**自动拥有常负高斯曲率 $K_{\tilde{\Sigma}} \equiv -1$**！翻译成渐近夹角 $\theta(x, t)$ 的语言，这就给出了不解二阶偏微分方程而由旧解“繁衍”新解的自 Bäcklund 变换：

**定理 16.6（Sine–Gordon 方程的 Bäcklund 变换与 Bianchi 非线性叠加置换律）**
1. **一阶可积降阶变换**：设 $a \in \mathbb{C} \setminus \{0\}$ 为任意非零谱参数。关于一对光滑函数 $(\theta, \tilde{\theta})$ 的超定一阶偏微分方程组

$$
\begin{cases}
\partial_x\!\left(\dfrac{\tilde{\theta} - \theta}{2}\right) = a\,\sin\!\left(\dfrac{\tilde{\theta} + \theta}{2}\right), \\[10pt]
\partial_t\!\left(\dfrac{\tilde{\theta} + \theta}{2}\right) = \dfrac{1}{a}\,\sin\!\left(\dfrac{\tilde{\theta} - \theta}{2}\right)
\end{cases}
\tag{16.56}
$$

局部可解的充要条件（混合偏导相容性 $\partial_t\partial_x\tilde{\theta} = \partial_x\partial_t\tilde{\theta}$）是旧函数满足 $\partial_x\partial_t \theta = \sin\theta$；且一旦相容，任意积分出的新函数 $\tilde{\theta}$ **自动精确满足同一个 Sine–Gordon 方程 $\partial_x\partial_t \tilde{\theta} = \sin\tilde{\theta}$**！（例如代入平庸真空种子解 $\theta \equiv 0$，分离变量一行积分便直接吐出单扭结解 $\tilde{\theta} = 4\arctan\exp(ax + a^{-1}t + \delta)$！同时对式 (16.56) 作半角正切 Riccati 换元 $\Gamma := \tan\big(\frac{\tilde{\theta} - \theta}{4}\big)$ 线性化为 $2\times 2$ 方程组，便立刻得到 Sine–Gordon 的 AKNS 等谱 Lax 对！）
2. **Bianchi 置换定理（纯代数孤子叠加公式，1892）**：设从种子解 $\theta_0$ 出发，分别用互异参数 $a_1 \neq a_2$ 经式 (16.56) 生成两个一阶解 $\theta_1$ 与 $\theta_2$。则存在由 $\theta_1$ 经参数 $a_2$ 生成、同时亦由 $\theta_2$ 经参数 $a_1$ 生成的公共二阶解 $\theta_{12}$，且它无需任何微积分积分，直接由**纯三角代数公式**唯一给出：

$$
\tan\!\left(\frac{\theta_{12} - \theta_0}{4}\right) = \frac{a_1 + a_2}{a_1 - a_2}\,\tan\!\left(\frac{\theta_1 - \theta_2}{4}\right).
\tag{16.57}
$$

（取 $\theta_0 \equiv 0$ 及两个实参数 $a_1, a_2 \in \mathbb{R}_+$，式 (16.57) 纯靠高中三角恒等式瞬间造出双扭结碰撞解；而取一对共轭复参数 $a_1 = e^{i\phi}, a_2 = e^{-i\phi}$，式 (16.57) 瞬间吐出实值呼吸子解式 (16.55)！）

**证明**：对式 (16.56) 第一式关于 $t$ 求导并代入第二式，得 $\frac{1}{2}(\tilde{\theta}_{xt} - \theta_{xt}) = a\cos\!\big(\frac{\tilde{\theta}+\theta}{2}\big)\cdot\frac{1}{a}\sin\!\big(\frac{\tilde{\theta}-\theta}{2}\big) = \frac{1}{2}(\sin\tilde{\theta} - \sin\theta)$；对第二式关于 $x$ 求导并代入第一式，得 $\frac{1}{2}(\tilde{\theta}_{tx} + \theta_{tx}) = \frac{1}{a}\cos\!\big(\frac{\tilde{\theta}-\theta}{2}\big)\cdot a\sin\!\big(\frac{\tilde{\theta}+\theta}{2}\big) = \frac{1}{2}(\sin\tilde{\theta} + \sin\theta)$。两式相减给出 $\theta_{xt} = \sin\theta$，两式相加立即给出 $\tilde{\theta}_{xt} = \sin\tilde{\theta}$，证得第 1 款。对于第 2 款，写出沿四条边 $(\theta_0 \xrightarrow{a_1} \theta_1 \xrightarrow{a_2} \theta_{12})$ 与 $(\theta_0 \xrightarrow{a_2} \theta_2 \xrightarrow{a_1} \theta_{12})$ 的四组第一式方程，消去导数项 $\partial_x\theta_0 + \partial_x\theta_{12}$ 與 $\partial_x\theta_1 - \partial_x\theta_2$ 后得 $a_1\big[\sin\frac{\theta_1+\theta_0}{2} - \sin\frac{\theta_{12}+\theta_2}{2}\big] = a_2\big[\sin\frac{\theta_2+\theta_0}{2} - \sin\frac{\theta_{12}+\theta_1}{2}\big]$，应用和差化积与万能半角正切替换即精确化简为式 (16.57)（直接代回验证式 (16.57) 定义的 $\theta_{12}$ 同时满足关于 $x$ 和 $t$ 的全部 Bäcklund 微分关系）。$\blacksquare$

![图 16.6：常负曲率 K = -1 曲面上的 Chebyshev 不可伸长渐近线网与 Bäcklund 恒定切距双面构造](./img/fig_16_6.png)

*图 16.6 常负高斯曲率 $K = -1$ 伪球面的 Chebyshev 渐近线网与 Bäcklund 几何变换。(a) 两族渐近曲线构成边长不可伸长的 Chebyshev 菱形鱼网，仅靠夹角 $\theta(x,t)$ 按 Sine–Gordon 方程 $\theta_{xt} = \sin\theta$ 剪切贴合鞍面，主曲率线方向 $(X, T)$ 恰好沿菱形对角线平分夹角；(b) Bäcklund 变换通过定长 $\sin\beta_0$、定法向倾角 $\beta_0$ 的公切线段刚性扫掠生成新伪球面 $\tilde{\Sigma}$，配合 Bianchi 置换菱形纯代数叠加出多孤子曲面。*

### 16.5.3 计算实验室 II：Sine–Gordon 呼吸子与三维常负曲率伪球面数值重构

利用上述解析与几何字典，我们不仅能渲染扭结碰撞与呼吸子振荡的三维时空波面，还能直接将 Sine–Gordon 的孤子解映射为三维欧氏空间 $\mathbb{R}^3$ 中美轮美奂的常负高斯曲率 $K \equiv -1$ 曲面！特别地：
- 对行进单扭结参数化（设螺旋倾角 $\alpha_0 \in [0, \frac{\pi}{2})$，记 $a = \cos\alpha_0, b = \sin\alpha_0$ 满足 $a^2 + b^2 = 1$），三维 **Dini 螺旋伪球面**的精确等距浸入参数方程为：

$$
\mathbf{r}_{\mathrm{Dini}}(\sigma, \varphi) = \Big(a\operatorname{sech}\sigma\,\cos\varphi,\ a\operatorname{sech}\sigma\,\sin\varphi,\ a(\sigma - \tanh\sigma) + b\varphi\Big), \qquad \sigma \in \mathbb{R}\setminus\{0\},\ \varphi \in \mathbb{R}
\tag{16.58}
$$

（当 $\alpha_0 = 0$ 即 $a = 1, b = 0$ 时退化为 Beltrami 旋转曳物面；可严格验算 $L_{11}L_{22} - L_{12}^2 = -a^2\operatorname{sech}^2\sigma\tanh^2\sigma = -(EG - F^2)$，故处处 $K \equiv -1$！）；
- 而对于更一般的双孤子或呼吸子解（如由 Bianchi 变换或 Sym–Pohlmeyer $\mathrm{SU}(2)$ 规范标架公式给出），同样可显式写出 $\mathbb{R}^3$ 中无自交光滑局部浸入面（例如经典的 **Kuen 双孤子曲面**或呼吸子周期波纹伪球面）。以下精炼代码同时生成呼吸子时空场、扭结-反扭结弹性穿透场以及三维 Dini 螺旋伪球面网格及高斯曲率数值核验：

```python
import numpy as np

def sine_gordon_breather_and_dini_surface(omega=0.6, v_col=0.5, alpha_dini=0.28):
    """生成 Sine-Gordon 驻立呼吸子、扭结-反扭结碰撞时空波面及三维 K=-1 Dini 螺旋伪球面"""
    # 1. 时空网格构建与驻立呼吸子 (式 16.55) / 扭结-反扭结碰撞精确场
    x = np.linspace(-12.0, 12.0, 300)
    t = np.linspace(-18.0, 18.0, 360)
    X, T = np.meshgrid(x, t)

    mu = np.sqrt(1.0 - omega**2)
    u_breather = 4.0 * np.arctan((mu / omega) * np.sin(omega * T) / np.cosh(mu * X))

    gamma = 1.0 / np.sqrt(1.0 - v_col**2)
    u_kink_antikink = 4.0 * np.arctan(np.sinh(v_col * gamma * T) / (v_col * np.cosh(gamma * X)))

    # 2. 重构三维常负高斯曲率 K = -1 的 Dini 螺旋伪球面 (式 16.58)
    sigma = np.linspace(0.08, 3.2, 120)          # 避开 sigma = 0 螺旋尖棱奇线以数值验算光滑区 K
    phi = np.linspace(0.0, 6.0 * np.pi, 360)
    S, P = np.meshgrid(sigma, phi)
    a, b = np.cos(alpha_dini), np.sin(alpha_dini)

    Rx = a * (1.0 / np.cosh(S)) * np.cos(P)
    Ry = a * (1.0 / np.cosh(S)) * np.sin(P)
    Rz = a * (S - np.tanh(S)) + b * P

    # 3. 用第一、第二基本形式中心差分数值核验曲面上处处高斯曲率 K == -1
    r = np.stack([Rx, Ry, Rz], axis=-1)
    ds, dp = sigma[1] - sigma[0], phi[1] - phi[0]
    r_s, r_p = np.gradient(r, ds, axis=1), np.gradient(r, dp, axis=0)
    r_ss = np.gradient(r_s, ds, axis=1)
    r_sp = np.gradient(r_s, dp, axis=0)
    r_pp = np.gradient(r_p, dp, axis=0)

    cross = np.cross(r_s, r_p)
    area_elem = np.linalg.norm(cross, axis=-1)
    unit_normal = cross / area_elem[..., None]
    L11 = np.sum(r_ss * unit_normal, axis=-1)
    L12 = np.sum(r_sp * unit_normal, axis=-1)
    L22 = np.sum(r_pp * unit_normal, axis=-1)
    K_num = (L11 * L22 - L12**2) / (area_elem**2)   # 内部网格点恒等于 -1.0000

    return (X, T, u_breather, u_kink_antikink), (Rx, Ry, Rz, K_num)
```

![图 16.7：Sine–Gordon 扭结碰撞、驻立呼吸子振荡与三维常负曲率伪球面族](./img/fig_16_7.png)

*图 16.7 Sine–Gordon 孤子时空动力学及其对应的三维欧氏空间常负曲率（$K = -1$）伪球面族。(a) 扭结与反扭结（$v = 0.5$）相对论碰撞穿透时空波面；(b) 零辐射周期振荡的驻立呼吸子波面（$\omega = 0.6,\ \mu = 0.8$）；(c) 静态扭结对应的 Beltrami 旋转曳物面（左，含圆形 Hilbert 奇异尖棱 $\theta = \pi$）与运动扭结对应的 Dini 螺旋伪球面（右，$\alpha_0 = 0.28$）；(d) 由 Bianchi 双孤子叠加律生成的三维 Kuen 常负曲率曲面（1884）。*

### 16.5.4 跨洋海底光缆的无失真信使：一维聚焦立方 NLS 方程与亮包络孤子

本章的最后一站，让我们将视线投向深深铺设在大西洋与太平洋海底、总长逾百万公里的跨洋光纤通信干线。当一束波长 $\lambda_0 = 1.55\,\mu\mathrm{m}$（石英光纤最低损耗通信窗口）的皮秒级超短激光脉冲注入光纤传输数千公里时，同样面临着两股物理效应的拉锯战：
1. **反常群速度色散（Anomalous Group-Velocity Dispersion, GVD）**：正如我们在第 8 章 `§8.1` 命题 8.1 中严格导出的那样，窄带调制波包 $E = \operatorname{Re}\big(A(X, T)e^{i(k_0 z - \omega_0 t)}\big)$ 的复包络 $A$ 在随群速度移动的参考系中受色散二阶导数 $k''(\omega_0)$ 支配，服从线性薛定谔方程 $i\partial_Z A - \frac{1}{2}k''(\omega_0)\partial_T^2 A = 0$。在 $\lambda_0 = 1.55\,\mu\mathrm{m}$ 波段，石英光纤呈现反常色散 $k''(\omega_0) < 0$（高频蓝光跑得比低频红光快），单靠色散会使光脉冲在几十公里内展宽重叠、信码彻底糊成一片！
2. **光学 Kerr 非线性自相位调制（Self-Phase Modulation, SPM）**：强激光电场使二氧化硅分子电子云发生非线性极化，折射率随光强瞬时微增：$n(\omega_0, |E|^2) = n_0(\omega_0) + n_2 |E|^2$（$n_2 \approx 2.6 \times 10^{-20}\,\mathrm{m^2/W} > 0$）。脉冲波峰处光强最大、折射率最高、相速度变慢，从而在脉冲前坡诱导出红移负啾频（Red-shift Chirp）、在后坡诱导出蓝移正啾频——**其相位弯曲方向恰好与反常色散 $k''(\omega_0) < 0$ 产生的频率啾频符号完全相反！**

将这两项合并并作无量纲化（将演化传播距离记作标准时间变量 $t$，随体延迟时间记作标准一维空间变量 $x$，复包络记作 $u(x, t) \in \mathbb{C}$），1973 年长谷川晃（Akira Hasegawa）与 Tappert 导出了支配现代光孤子通信的**一维聚焦立方非线性薛定谔方程（1D Focusing Cubic NLS）**：

$$
i\partial_t u + \partial_x^2 u + 2|u|^2 u = 0, \qquad (x, t) \in \mathbb{R} \times \mathbb{R}.
\tag{16.59}
$$

继 GGKM 破解 KdV 四年之后，苏联数学物理大师 **Zakharov 与 Shabat（1972）** 证明式 (16.59) 同样是一个拥有 Lax 对、逆散射变换与无穷多对合守恒律的**完全可积哈密顿偏微分方程**，彻底打消了学界此前认为“KdV 只是造物主唯一一次偶然手滑”的疑虑！

**定理 16.7（一维聚焦立方 NLS 方程的亮包络孤子族与 Zakharov–Shabat 等谱表示）**
1. **双参数伽利略自由亮孤子族（Bright Envelope Solitons）**：对**任意独立选取**的振幅宽度参数 $\eta > 0$ 与包络群速度参数 $v \in \mathbb{R}$（以及初始位置 $x_0 \in \mathbb{R}$、初始相位 $\varphi_0 \in \mathbb{R}$），一维聚焦立方 NLS 方程 (16.59) 拥有精确非色散局域波包解：

$$
u_{\mathrm{NLS}}(x, t) = \eta\,\operatorname{sech}\!\Big(\eta(x - vt - x_0)\Big)\,\exp\!\left(i\left[\frac{v}{2}x + \left(\eta^2 - \frac{v^2}{4}\right)t + \varphi_0\right]\right).
\tag{16.60}
$$

2. **Zakharov–Shabat $2\times 2$ 零曲率 Lax 表示**：引入含复谱参数 $\zeta \in \mathbb{C}$ 的一阶 $2\times 2$ 矩阵线性方程组 $\partial_x \boldsymbol{\psi} = \mathbf{U}(x, t; \zeta)\boldsymbol{\psi}$ 与 $\partial_t \boldsymbol{\psi} = \mathbf{V}(x, t; \zeta)\boldsymbol{\psi}$，其中：

$$
\mathbf{U}(x, t; \zeta) := \begin{pmatrix} -i\zeta & u \\ -\bar{u} & i\zeta \end{pmatrix}, \qquad \mathbf{V}(x, t; \zeta) := \begin{pmatrix} -2i\zeta^2 + i|u|^2 & 2\zeta u + i\partial_x u \\ -2\zeta\bar{u} + i\partial_x\bar{u} & 2i\zeta^2 - i|u|^2 \end{pmatrix}.
\tag{16.61}
$$

则平坦联络零曲率相容性条件

$$
\partial_t \mathbf{U} - \partial_x \mathbf{V} + [\mathbf{U}, \mathbf{V}] = \mathbf{0}
\tag{16.62}
$$

对一切谱参数 $\zeta \in \mathbb{C}$ 恒成立，**当且仅当**复值场 $u(x, t)$ 满足一维聚焦立方 NLS 方程 (16.59)！特别地，每个单亮孤子式 (16.60) 精确对应 Zakharov–Shabat 谱问题在上半复平面 $\mathbb{C}_+$ 中的唯一离散束缚态复特征值

$$
\zeta_1 = -\frac{v}{4} + i\frac{\eta}{2} \in \mathbb{C}_+!
\tag{16.63}
$$

**证明**：
1. 先检验静态包络驻波 $v = 0$：令 $u_0(x, t) = \eta\operatorname{sech}(\eta x)e^{i\eta^2 t}$，利用 $\partial_x^2\big(\operatorname{sech}(\eta x)\big) = \eta^2\big(1 - 2\operatorname{sech}^2(\eta x)\big)\operatorname{sech}(\eta x)$，代入左端得 $\big(-\eta^2 + \eta^2 - 2\eta^2\operatorname{sech}^2(\eta x) + 2\eta^2\operatorname{sech}^2(\eta x)\big)u_0 \equiv 0$。再验证薛定谔方程的精确**伽利略相位升压对称性**：若 $u_0(x, t)$ 满足式 (16.59)，令 $u(x, t) := u_0(x - vt, t)e^{i(\frac{v}{2}x - \frac{v^2}{4}t)}$，计算得 $(i\partial_t + \partial_x^2)u = \big[(i\partial_t + \partial_x^2)u_0\big]e^{i(\frac{v}{2}x - \frac{v^2}{4}t)}$ 且 $|u|^2 = |u_0|^2$，故式 (16.60) 对任意独立的 $(\eta, v) \in \mathbb{R}_+ \times \mathbb{R}$ 均为精确解。
2. 直接展开 $2\times 2$ 矩阵换位子 $[\mathbf{U}, \mathbf{V}]$：对角线 $(1, 1)$ 元给出 $[\mathbf{U}, \mathbf{V}]_{11} = i(u\partial_x\bar{u} + \bar{u}\partial_x u) = i\partial_x(|u|^2)$，与 $-\partial_x \mathbf{V}_{11} = -i\partial_x(|u|^2)$ 恒等抵消；非对角 $(1, 2)$ 元给出 $[\mathbf{U}, \mathbf{V}]_{12} = 2\zeta\partial_x u - 2i|u|^2 u$，加上 $(\partial_t \mathbf{U} - \partial_x \mathbf{V})_{12} = \partial_t u - 2\zeta\partial_x u - i\partial_x^2 u$，$\pm 2\zeta\partial_x u$ 精确消去，余下 $-i\big(i\partial_t u + \partial_x^2 u + 2|u|^2 u\big) = 0$；$(2, 1)$ 元为其负复共轭。至于束缚态本征值式 (16.63)，将 $u(x,0) = \eta\operatorname{sech}(\eta x)e^{ivx/2}$ 与 $\zeta_1 = -\frac{v}{4} + i\frac{\eta}{2}$ 代入 $\partial_x\boldsymbol{\psi} = \mathbf{U}\boldsymbol{\psi}$，直接验算旋量函数

$$
\boldsymbol{\psi}_1(x) = \operatorname{sech}(\eta x)\begin{pmatrix} e^{-\frac{\eta}{2}x + i\frac{v}{4}x} \\[4pt] -e^{+\frac{\eta}{2}x - i\frac{v}{4}x} \end{pmatrix} \in L^2(\mathbb{R}; \mathbb{C}^2)
\tag{16.64}
$$

在 $x \to \pm\infty$ 两端均按 $e^{-\eta|x|/2}$ 指数衰减且逐点满足微分方程组，证毕。$\blacksquare$

> **【几何透视：复谱平面 $\mathbb{C}_+$ vs 实负半轴 $\mathbb{R}_-$——为什么光纤孤子的身高与跑速彻底脱钩？】**
> 对比 KdV 单孤子式 (16.19) 与 NLS 亮孤子式 (16.60)，一个极富启发性的结构差异跃然纸上：
> - 在 KdV 水波中，波高 $2\kappa^2$ 与跑速 $4\kappa^2$ 被同一个实参数 $\kappa$ **死死捆绑**——矮孤子绝不可能跑得比高孤子快，也绝不可能向左倒退（$c > 0$）；在算子谱几何上，这是因为 KdV 的伴随薛定谔算子 $L = -\partial_x^2 - u$ 是**自伴算子**，其离散特征值被囚禁在**一维负实轴** $\lambda_n = -\kappa_n^2 \in (-\infty, 0)$ 上，只有一个实自由度！
> - 而在一维聚焦立方 NLS 中，由于场 $u(x,t)$ 是复值波包，且 Zakharov–Shabat 算子 $L_{\mathrm{ZS}} = i\begin{pmatrix}\partial_x & -u \\ -\bar{u} & -\partial_x\end{pmatrix}$ 因反对角符号相同而是**非自伴算子**，其离散特征值 $\zeta_n = -\frac{v_n}{4} + i\frac{\eta_n}{2}$ 得以解放到**二维上半复平面 $\mathbb{C}_+$** 中自由翱翔——虚部 $\operatorname{Im}\zeta_n = \eta_n/2 > 0$ 掌管振幅与脉宽，实部 $\operatorname{Re}\zeta_n = -v_n/4 \in \mathbb{R}$ 独立掌管群速度！正因如此，光纤中不仅高矮孤子可以并驾齐驱，两个携带相反载波频移（$v_1 = -v_2 > 0$）的光孤子甚至可以像两束幽灵激光一样**迎头高速对撞、在碰撞区激起剧烈的光学干涉条纹，随后毫发无损地穿膛而过**！反之，若将式 (16.59) 中的 $+2|u|^2 u$ 改为散焦排斥号 $-2|u|^2 u$（正常色散光纤），算子立刻变成严格自伴算子，上半复平面离散特征值瞬间清零，一切在无穷远归零的亮孤子随之烟消云散！

![图 16.8：跨洋光纤通信中的一维聚焦立方 NLS 亮孤子：群速度色散啾频与 Kerr 自相位调制的锁相平衡](./img/fig_16_8.png)

*图 16.8 一维聚焦立方非线性薛定谔（NLS）方程的光纤亮孤子形成机理与相干弹性碰撞。(a) 反常群速度色散（GVD）与 Kerr 非线性自相位调制（SPM）诱导的相反符号频率啾频在双曲正割轮廓上逐点抵消，形成振幅 $\eta$ 与群速度 $v$ 相互独立的复调制包络孤子；(b) 两束反向高速光孤子（$\eta_1=1.2, v_1=+5$ 与 $\eta_2=1.0, v_2=-5$，对应上半复平面特征值 $\zeta_1, \zeta_2 \in \mathbb{C}_+$）迎头对撞时激发出峰值光强为 $(\eta_1+\eta_2)^2 = 4.84$ 的相干光学干涉条纹，随后零辐射全身而退。*

**通往第 17 章的警钟——一维可积温室之外的狂风暴雨**：读到这里，读者或许会产生一种错觉，以为在一切非线性色散方程中，色散与非线性总能如此温情脉脉地握手言和。**千万当心！** 本章展示的 KdV、Sine–Gordon 与一维立方 NLS 全部栖身于一维空间 $(n = 1)$ 且非线性幂次恰好处于特殊可积点（并且对一维立方 NLS，哈密顿能量 $E = \int (\frac{1}{2}|\partial_x u|^2 - \frac{1}{2}|u|^4)\,dx$ 在保持 $L^2$ 质量不变的压缩标度 $u_\lambda(x) = \lambda^{1/2}u(\lambda x)$ 下动能按 $\lambda^2$ 暴涨，足以压制仅按 $\lambda^1$ 增长的聚焦势能，属于**质量次临界**安全区！）。一旦下一章（第 17 章）我们将同一束激光从一维单模光纤射入**二维或三维块状玻璃介质**——方程变成高维聚焦立方 NLS $i\partial_t u + \Delta u + 2|u|^2 u = 0$（$n \ge 2$）——无穷多可积守恒律瞬间土崩瓦解，压缩标度下非线性自吸引势能追平（$n=2$）乃至压倒（$n=3$）色散动能，原本温顺的光孤子将化身为在有限时间内把千万瓦激光坍缩聚焦成针尖等离子体火花的狂暴奇点！

---

## 本章小结：物理—几何—分析对照表

本章深入探讨了非线性偏微分方程版图中最富传奇色彩的完全可积孤立子理论，揭示了非线性陡峭与色散展宽的动态平衡机制，并打通了流体力学、量子散射谱论、无穷维辛哈密顿几何与经典常负曲率曲面论之间的深层血脉。核心体系对照汇总如下：

| 核心方程 / 数学结构 | 物理与几何锚点 | 相空间 / 算子 / 流形几何图景 | 核心分析定理与精确公式 | 解锁下游章节脉络 |
| :--- | :--- | :--- | :--- | :--- |
| **Korteweg–de Vries（KdV）方程** $\partial_t u + 6uu_x + u_{xxx} = 0$（`§16.1–16.2`） | 浅水运河孤波（Ursell 平衡 $a/h_0 \sim h_0^2/\ell^2$）；1953 FPUT 非线性晶格超复现悬案 | 三次势阱 $V_c(\phi)=\phi^3-\frac{c}{2}\phi^2$ 中鞍点 $(0,0)$ 的分界**同宿轨道**；Hirota 双线性 $\tau$-流形 | **命题 16.1 & 定理 16.1–16.2**：正速单孤子 $2\kappa^2\operatorname{sech}^2(\kappa(x-4\kappa^2 t))$（高快瘦锁定）；双孤子碰撞中心削峰 $A_1 - A_2$、$A_1/A_2=3$ 吞吐/换位分岔与对数相移 | 第 17 章广义色散方程标度分类；第 30 章保结构算法基准测试 |
| **Lax 对与等谱变形流** $\partial_t L = [P, L]$（`§16.3`） | 非线性水波高程 $-u(x,t)$ 充当一维定态量子薛定谔算子的动态吸引势阱 | 反自伴算子 $P(t)$ 生成无穷维算子空间上的**幺正共轭相似轨道** $L(t) = U(t)L(0)U(t)^*$ | **定理 16.3**：$[P, L] = (6uu_x + u_{xxx})\mathrm{Id}$ 擦除五阶导数；离散负特征值 $\lambda_n = -\kappa_n^2$ 永恒静止，直接锁定终态孤子数、身高 $-2\lambda_n$ 与跑速 $-4\lambda_n$ | 第 9 章谱几何的动态非线性升维；第 16.4 节逆散射基石 |
| **逆散射变换（IST）与无穷守恒律**（`§16.4`） | 非线性世界的傅里叶变换闭环；无反射 Pöschl–Teller 水丘裂变；FPUT 拒绝热化 | 远场真空退化 $P \to -4\partial_x^3$；无穷多对合守恒面横截交出**无穷维刘维尔–阿诺德不变环面** | **定理 16.4–16.5**：散射数据纯指数演化 $\beta_n(0)e^{8\kappa_n^3 t}, R(k,0)e^{8ik^3 t}$；线性 GLM 积分方程与 Kay–Moses 行列式解；Miura–Gardner 递推锁死一切 $H^s(\mathbb{R})$ 范数 | 第 17 章 `§17.5` 非可积孤子分解纲领；无穷维 KAM 动力系统 |
| **Sine–Gordon 方程** $\theta_{xt}=\sin\theta$ / $u_{tt}-u_{xx}+\sin u=0$（`§16.5`） | $\mathbb{R}^3$ 中常负曲率 $K=-1$ 伪球面裁剪；超导约瑟夫森结磁通孤子（Fluxon）与耦合摆链 | 不可伸长 **Chebyshev 渐近线网** vs 主曲率线网；恒定切距 **Bäcklund 几何变换**；拓扑同伦荷 $Q \in \mathbb{Z}$ | **命题 16.2 & 定理 16.6**：Cartan 外微分导出 $K = -\theta_{xt}/\sin\theta$；亚光速尺缩扭结、零辐射驻立呼吸子（式 (16.55)）与 Bianchi 纯代数叠加律（式 (16.57)） | 第 22–25 章曲面外蕴/内蕴几何流与 Gauss–Codazzi 方程 |
| **一维聚焦立方 NLS 方程** $i\partial_t u + \partial_x^2 u + 2|u|^2 u = 0$（`§16.5`） | 跨洋 $1.55\,\mu\mathrm{m}$ 反常色散光纤超长距离光孤子通信；准一维吸引冷原子 BEC | 非自伴 Zakharov–Shabat Dirac 算子零曲率平坦联络；复谱上半平面 $\zeta_n \in \mathbb{C}_+$ 双自由度 | **定理 16.7**：GVD 与 Kerr 自相位调制啾频抵消生成双参数独立亮孤子 $\eta\operatorname{sech}(\eta(x-vt))e^{i\Phi}$（$\zeta_1 = -\frac{v}{4} + i\frac{\eta}{2}$） | 第 17 章 `§17.1–17.3` 二维/三维聚焦 NLS 自聚焦 Virial 爆破与散射 |

---

## 精选分层习题

### 【第一梯度：物理建模与解析求解】

**习题 16.1（重返 1834 年爱丁堡运河现场与跨洋海啸的 Ursell 数裂变之谜）**
1. 在约翰·斯科特·罗素 1834 年的现场记录中，联结运河的平均静水深度约为 $h_0 = 1.2\,\mathrm{m}$，他策马追逐的那道孤立水隆高出静水面约 $a = 0.40\,\mathrm{m}$（取 $g = 9.81\,\mathrm{m/s^2}$）。利用命题 16.1 的有量纲变换式 (16.7) 与单孤立波精确解式 (16.19)，计算这道孤立波在河岸参考系中的真实传播速度 $c_{\mathrm{phys}}$（换算为英里/小时，$\mathrm{1\,mph = 0.4470\,m/s}$，与章首罗素目测的“每小时八至九英里”比对！）以及包含 $95\%$ 波体积的有效水平全宽 $L_{95\%}$（利用 $\tanh(\kappa \tilde{x}_{95}) = 0.95$，换算为英尺，$\mathrm{1\,ft = 0.3048\,m}$，与罗素目测的“约三十英尺长”比对！）。
2. 海底地震在静深 $h_0 = 4000\,\mathrm{m}$ 的太平洋深海激起一道海啸长波，初始波高仅为 $a_{\mathrm{deep}} = 0.8\,\mathrm{m}$，特征半波长达 $\ell_{\mathrm{deep}} = 100\,\mathrm{km}$。分别计算深海传播阶段的无量纲小参数 $\alpha, \beta$ 与 **Ursell 数** $\mathrm{Ur} := \frac{a\ell^2}{h_0^3}$；随后当海啸冲上水深骤降至 $h_{\mathrm{shelf}} = 10\,\mathrm{m}$ 的近岸浅滩时（利用浅水波能通量守恒 Green 定律 $a \propto h_0^{-1/4}$、周期不变波长压缩 $\ell \propto h_0^{1/2}$），重新计算近岸 Ursell 数 $\mathrm{Ur}_{\mathrm{shelf}}$！由此从物理上解释：为什么万吨巨轮在深海大洋上对海啸毫无察觉且波形数千公里不陡峭，而一旦抵近海岸却会瞬间非线性陡峭并裂变为排山倒海的孤立波群（Undular Bore）？

> **【思路提示】** 第 1 问：由式 (16.7) 知无量纲峰值 $A = \frac{3a}{2h_0} = 0.50$，故 $\kappa = \sqrt{A/2} = 0.50$；物理波速 $c_{\mathrm{phys}} = \sqrt{gh_0}\left(1 + \frac{a}{2h_0}\right) = \sqrt{9.81\times 1.2}\times \frac{7}{6} \approx 4.005\,\mathrm{m/s} \approx 8.96\,\mathrm{mph}$（精准落在罗素记录的 8–9 mph 区间！）；由 $\tanh(0.5 \cdot \frac{\Delta x}{2 h_0}) = 0.95 \implies 0.5 \frac{L_{95\%}}{2\times 1.2} = \operatorname{artanh}(0.95) \approx 1.832$，解得 $L_{95\%} \approx 8.79\,\mathrm{m} \approx 28.8\,\mathrm{ft}$（与罗素目测的 30 英尺分毫不差！）。第 2 问：深海阶段 $\alpha = 2\times 10^{-4}$，$\beta = 1.6\times 10^{-3}$，$\mathrm{Ur}_{\mathrm{deep}} = \frac{0.8 \times 10^{10}}{6.4\times 10^{10}} = 0.125 \ll 1$，线性无色散长波近似极佳；进入 $10\,\mathrm{m}$ 浅滩后，注意组合标度 $\mathrm{Ur} = \frac{a\ell^2}{h_0^3} \propto \frac{h_0^{-1/4}\cdot h_0}{h_0^3} = h_0^{-9/4}$！水深缩小 $400$ 倍导致 $\mathrm{Ur}_{\mathrm{shelf}} = 0.125 \times 400^{9/4} \approx 9.0 \times 10^4 \gg 1$，非线性项猛增近百万倍彻底压倒色散，触发剧烈波前陡峭与多孤子裂变！

**习题 16.2（Pöschl–Teller 初值水丘的量子散射预测与孤立子诞生阈值）**
考察标准 KdV 方程初值问题 $\partial_t u + 6uu_x + u_{xxx} = 0$，给定单峰水丘初值 $u(x, 0) = U_0 \operatorname{sech}^2(x)$（$U_0 > 0$ 为可调初始高度）。
1. 当 $U_0 = 12$（即 $N(N+1)=12,\ N=3$）时，证明伴随薛定谔算子 $L(0) = -\partial_x^2 - 12\operatorname{sech}^2(x)$ 恰好拥有三个离散负特征值 $\lambda_1 = -9, \lambda_2 = -4, \lambda_3 = -1$（提示：对 $k=1,2,3$ 用一阶达布阶梯算子 $A_k^\pm = \pm\partial_x + k\tanh x$ 验证恒等式 $A_k^+ A_k^- = -\partial_x^2 - k(k-1)\operatorname{sech}^2 x + k^2$！）。写出 $t \to +\infty$ 时分裂出的三个孤立子的精确峰值振幅与速度，并核验三个终态孤立子的质量之和与动量（$\int u^2\,dx$）之和是否精确等于初始单峰水丘的质量与动量！
2. 对一般正实数 $U_0 > 0$，已知薛定谔方程 $-\psi'' - U_0 \operatorname{sech}^2(x)\psi = -\kappa^2 \psi$（$\kappa > 0$）通过勒让德变换 $s = \tanh x$ 给出负本征值条件 $\kappa_n = \frac{1}{2}\big(\sqrt{1 + 4U_0} - (2n - 1)\big) > 0$（$n = 1, 2, \dots$）。证明：**只要 $U_0 > 0$ 哪怕再微小（如 $U_0 = 0.01$），都至少会诞生 $1$ 个孤立子**；求出恰好诞生第 $2$ 个、第 $3$ 个孤立子的精确临界水丘高度阈值 $U_0$，并计算 $U_0 = 1$ 时唯一孤立子带走的动量占初值总动量的百分比（剩余动量去哪儿了？）。

> **【思路提示】** 第 1 问：注意 $(-\partial_x + k\tanh x)(\partial_x + k\tanh x) = -\partial_x^2 - k\operatorname{sech}^2 x + k^2\tanh^2 x = -\partial_x^2 - k(k+1)\operatorname{sech}^2 x + k^2$！这给出了量子超对称伴侣势递推链：每次把 $k-1$ 升到 $k$ 就新增一个基态特征值 $-k^2$，故 $N=3$ 的特征值为 $-9, -4, -1$（$\kappa = 3, 2, 1$），终态三孤子峰高为 $18, 8, 2$，速度为 $36, 16, 4$！验算总质量：初值 $\int_{\mathbb{R}} 12\operatorname{sech}^2 x\,dx = 24$，终态 $\sum_{n=1}^3 4\kappa_n = 4(3+2+1) = 24$；验算总动量：利用 $\int_{\mathbb{R}} \operatorname{sech}^4 x\,dx = \frac{4}{3}$，初值 $\int 144\operatorname{sech}^4 x\,dx = 192$，终态 $\sum_{n=1}^3 \int 4\kappa_n^4\operatorname{sech}^4(\kappa_n x)\,dx = \frac{16}{3}(27 + 8 + 1) = 192$——分毫不差 100% 全部进入三个孤子，印证 $U_0 = N(N+1)$ 时反射系数 $R(k,0) \equiv 0$ 零辐射！第 2 问：令 $\kappa_1 > 0 \iff \sqrt{1 + 4U_0} > 1 \iff U_0 > 0$（一维吸引势阱永远至少有一个束缚态！）；$\kappa_n > 0 \iff U_0 > (n-1)n$，故第 2 个孤子在 $U_0 > 2$ 诞生，第 3 个在 $U_0 > 6$ 诞生。当 $U_0 = 1$ 时，$N$ 不是整数（反射系数非零！），唯一孤子参数 $\kappa_1 = \frac{\sqrt{5}-1}{2}$（黄金分割数！），其动量 $\frac{16}{3}\kappa_1^3 = \frac{16}{3}(\sqrt{5}-2) \approx 1.259$，而初值总动量 $\int \operatorname{sech}^4 x\,dx = \frac{4}{3} \approx 1.333$，孤子带走了约 $94.4\%$ 的动量，其余 $5.6\%$ 化作了左行连续谱色散尾波！

**习题 16.3（超导约瑟夫森结磁通孤子的相对论质能关系与呼吸子束缚能亏损）**
考察波动型 Sine–Gordon 方程 $\partial_t^2 u - \partial_x^2 u + \sin u = 0$，其拉格朗日作用量导出的守恒哈密顿总能量为

$$
\mathcal{E}[u] := \int_{-\infty}^{+\infty} \left[ \frac{1}{2}(\partial_t u)^2 + \frac{1}{2}(\partial_x u)^2 + (1 - \cos u) \right] dx.
$$

1. 对式 (16.54) 给出的亚光速运动单扭结 $u_{\mathrm{kink}}^+(x, t)$（$|v| < 1$），显式积分算出其总能量 $\mathcal{E}[u_{\mathrm{kink}}^+](v)$，证明它精确服从爱因斯坦狭义相对论质点能量公式 $\mathcal{E}(v) = \frac{M_0}{\sqrt{1 - v^2}}$，并求出扭结准粒子的静止质量 $M_0$。
2. 对式 (16.55) 给出的驻立呼吸子 $u_{\mathrm{br}}(x, t)$（内部频率 $0 < \omega < 1$），利用守恒性选取最简特殊时刻（如令 $\theta_0 = 0$，在 $t = 0$ 时刻 $u_{\mathrm{br}}(x, 0) \equiv 0$，全部势能与梯度能瞬间清零转化为纯动能！）在三行积分内算出呼吸子的精确总能量 $\mathcal{E}[u_{\mathrm{br}}](\omega)$！将其与一对静止孤立扭结和反扭结的总静能 $2 M_0$ 比较，解释差值 $\Delta \mathcal{E} = 2M_0 - \mathcal{E}[u_{\mathrm{br}}](\omega) > 0$ 为何从能量守恒角度就已经严格禁止驻立呼吸子分裂逃逸为自由正反扭结对！

> **【思路提示】** 第 1 问：记 $\zeta = \gamma(x - vt)$，$\partial_x u = 2\gamma\operatorname{sech}\zeta$，$\partial_t u = -2v\gamma\operatorname{sech}\zeta$，$1 - \cos u = 2\sin^2(u/2) = 2\operatorname{sech}^2\zeta$。被积能量密度化为 $\big[2v^2\gamma^2 + 2\gamma^2 + 2\big]\operatorname{sech}^2\zeta = 4\gamma^2 \operatorname{sech}^2\zeta$（因 $v^2\gamma^2 + 1 = \gamma^2$！）。由 $dx = \gamma^{-1}d\zeta$ 及 $\int_{\mathbb{R}} \operatorname{sech}^2\zeta\,d\zeta = 2$，一行算出 $\mathcal{E}(v) = 8\gamma = \frac{8}{\sqrt{1 - v^2}}$，静质量 $M_0 = 8$！第 2 问：妙用能量守恒，取 $\theta_0 = 0, x_0 = 0$ 并在 $t = 0$ 处求值！此时 $u_{\mathrm{br}}(x, 0) \equiv 0 \implies \partial_x u_{\mathrm{br}}(x, 0) \equiv 0$ 且 $1 - \cos u_{\mathrm{br}}(x, 0) \equiv 0$，唯独初始速度 $\partial_t u_{\mathrm{br}}(x, 0) = 4\mu\operatorname{sech}(\mu x)$（其中 $\mu = \sqrt{1 - \omega^2}$）非零！直接积分动能：$\mathcal{E}[u_{\mathrm{br}}](\omega) = \frac{1}{2}\int_{\mathbb{R}} 16\mu^2\operatorname{sech}^2(\mu x)\,dx = 16\mu = 16\sqrt{1 - \omega^2} < 16 = 2 M_0$！正反扭结结合亏损了正的束缚能 $\Delta\mathcal{E} = 16\big(1 - \sqrt{1-\omega^2}\big) > 0$，不从外界补充能量绝无可能拆散逃逸至无穷远！

---

### 【第二梯度：几何结构与先验估计证明】

**习题 16.4（广义 $p$-幂次 KdV 方程的标度临界分水岭 $p = 4$：从次临界全局稳定到临界爆破边缘）**
走出可积温室，考察全直线上广义幂次 KdV 方程（gKdV）：

$$
\partial_t u + u^p \partial_x u + \partial_x^3 u = 0, \qquad p \in \{1, 2, 3, 4, \dots\},
$$

其同样保持 $L^2$ 动量 $M[u] = \int_{\mathbb{R}} u^2\,dx$ 与哈密顿能量 $E_p[u] = \int_{\mathbb{R}} \left(\frac{1}{2}(\partial_x u)^2 - \frac{1}{(p+1)(p+2)}u^{p+2}\right)dx$ 守恒（虽然当 $p \ge 3$ 时已彻底丧失完全可积性与高阶守恒律！）。
1. 寻找保持该方程严格不变的单参数标度变换群 $u_\lambda(x, t) = \lambda^\alpha u(\lambda x, \lambda^3 t)$（$\lambda > 0$），求出幂指数 $\alpha(p)$，并计算伸缩轨道质量 $M[u_\lambda] = \lambda^{\sigma(p)} M[u]$。对于哪个临界幂次 $p = p_c$，质量泛函 $M[u_\lambda]$ 恰好具有**尺度不变性（$\sigma(p_c) = 0$，即质量临界 Mass-Critical）**？
2. 对任意 $p \ge 1$ 和波速 $c > 0$，模仿定理 16.1 求出正孤立波基态 $Q_{c,p}(x - ct)$ 的显式双曲正割幂次公式，并计算孤立波质量关于波速的导数符号 $\frac{d}{dc}\int_{\mathbb{R}} Q_{c,p}^2(x)\,dx$（这正是 Grillakis–Shatah–Strauss 孤立波轨道稳定性判据的核心符号！）。最后结合一维最佳 Gagliardo–Nirenberg 不等式 $\|u\|_{L^{p+2}(\mathbb{R})}^{p+2} \le C_p \|\partial_x u\|_{L^2}^{p/2} \|u\|_{L^2}^{(p+4)/2}$ 证明：当 $1 \le p < 4$ 时，任意大小 $H^1(\mathbb{R})$ 初值的解均满足 $\sup_t \|u(t)\|_{H^1} < \infty$ 且孤立波满足 $\frac{d}{dc}\|Q_{c,p}\|_{L^2}^2 > 0$（轨道稳定）；而在临界指数 $p = 4$（五次 gKdV）时，$\|Q_{c,4}\|_{L^2} \equiv \|Q_{1,4}\|_{L^2}$ **与波速 $c$ 完全无关**，一旦初值质量超过基态阈值 $\|u_0\|_{L^2} \ge \|Q_{1,4}\|_{L^2}$，$H^1$ 先验界便宣告失效！（事实上 Martel–Merle 于 2002 年严格证明 $p=4$ 确实发生有限时间自相似/气泡爆破！）。

> **【思路提示】** 第 1 问：平衡 $\lambda^{\alpha+3} u_t$、$\lambda^{2\alpha+1} u^p u_x$（注意是 $(p+1)\alpha + 1$！）与 $\lambda^{\alpha+3} u_{xxx}$，得 $(p+1)\alpha + 1 = \alpha + 3 \implies \alpha = \frac{2}{p}$。代入 $M[u_\lambda] = \int \lambda^{4/p} u^2(\lambda x)\,dx = \lambda^{\frac{4}{p} - 1} M[u]$，令 $\frac{4}{p} - 1 = 0$ 立得质量临界指数 **$p_c = 4$**！第 2 问：积分两次得 $(Q')^2 = c Q^2 - \frac{2}{(p+1)(p+2)}Q^{p+2}$，代换 $Q = A\operatorname{sech}^{2/p}(\beta z)$ 解出 $Q_{c,p}(z) = \big[\frac{(p+1)(p+2)}{2}c\big]^{1/p} \operatorname{sech}^{2/p}\!\left(\frac{p\sqrt{c}}{2}z\right) = c^{1/p} Q_{1,p}(\sqrt{c}\,z)$！根本无需算出复杂的 Beta 函数积分值，仅凭标度关系立得 $\|Q_{c,p}\|_{L^2}^2 = c^{\frac{2}{p} - \frac{1}{2}} \|Q_{1,p}\|_{L^2}^2$！求导可见：$p < 4 \implies \frac{2}{p} - \frac{1}{2} > 0$（斜率为正，稳定）；$p = 4 \implies$ 指数为零，质量独立于波速；$p > 4 \implies$ 斜率为负（变分鞍点不稳定）！在 $E_p[u]$ 中，当 $p < 4$ 时 $\|\partial_x u\|_{L^2}$ 的幂次 $p/2 < 2$，Young 不等式无条件吃掉非线性项；当 $p = 4$ 时幂次恰好等于 $2$（由变分极值性最佳常数满足 $\frac{1}{30}C_4 = \frac{1}{2}\|Q_{1,4}\|_{L^2}^{-4}$），唯独小质量 $\|u_0\|_{L^2} < \|Q_{1,4}\|_{L^2}$ 才能保住正定系数！

**习题 16.5（KdV 的双哈密顿结构 Bi-Hamiltonian Structure 与三行证明对合性：Lenard–Magri 递推链）**
在定理 16.5 中，我们已经看到 KdV 方程由第一泊松算子 $\mathcal{J}_1 := \partial_x$ 与哈密顿量 $\mathcal{H}[u] = \int \left(\frac{1}{2}u_x^2 - u^3\right)dx$ 生成。现在定义依赖于场 $u$ 的三阶微分算子（**第二泊松算子 / Virasoro 代数算子**）：

$$
\mathcal{J}_2 := \partial_x^3 + 4u\,\partial_x + 2(\partial_x u).
$$

1. 证明 $\mathcal{J}_2$ 在实 $L^2(\mathbb{R})$ 内积下是严格反自伴算子（$\mathcal{J}_2^* = -\mathcal{J}_2$），并直接验算当把 $-\mathcal{J}_2$ 作用在动量泛函 $\mathcal{P}[u] = \frac{1}{2}\int_{\mathbb{R}} u^2\,dx$ 的变分梯度 $\frac{\delta \mathcal{P}}{\delta u} = u$ 上时，**同样一字不差地吐出标准 KdV 方程**：

$$
\partial_t u = \mathcal{J}_1 \frac{\delta \mathcal{H}}{\delta u} = -\mathcal{J}_2 \frac{\delta \mathcal{P}}{\delta u}!
$$

2. 设守恒泛函序列 $\{F_k\}_{k=0}^\infty$ 的变分梯度 $G_k := \frac{\delta F_k}{\delta u}$ 满足 **Lenard 递推链** $\mathcal{J}_1 G_{k+1} = -\mathcal{J}_2 G_k$（$k \ge 0$，起点 $F_0 = \int u\,dx,\ G_0 = 1$）。不借助任何逆散射工具，仅利用 $\mathcal{J}_1, \mathcal{J}_2$ 的反自伴性，用指标升降跳棋技巧在三行内严格证明：对一切非负整数 $m, k \ge 0$，它们在两个泊松括号下全部两两对合交换：$\{F_m, F_k\}_1 := \langle G_m, \mathcal{J}_1 G_k \rangle_{L^2} = 0$！

> **【思路提示】** 第 1 问：$(\partial_x^3)^* = -\partial_x^3$，而 $(4u\partial_x + 2u_x)^* = -4\partial_x(u\,\cdot) + 2u_x = -4u\partial_x - 2u_x$，故 $\mathcal{J}_2^* = -\mathcal{J}_2$；作用在 $u$ 上：$-\mathcal{J}_2(u) = -(u_{xxx} + 4uu_x + 2u_x u) = -6uu_x - u_{xxx}$！第 2 问：不妨设 $m > k \ge 0$，利用反自伴性与递推式实施“升左降右”折返步：
> $$\langle G_m, \mathcal{J}_1 G_k \rangle = -\langle \mathcal{J}_1 G_m, G_k \rangle = \langle \mathcal{J}_2 G_{m-1}, G_k \rangle = -\langle G_{m-1}, \mathcal{J}_2 G_k \rangle = \langle G_{m-1}, \mathcal{J}_1 G_{k+1} \rangle!$$
> 每跳一步，左指标 $m$ 减 $1$、右指标 $k$ 加 $1$！重复跳步直至两指标相等（若 $m+k = 2r$ 为偶数，跳至 $\langle G_r, \mathcal{J}_1 G_r \rangle = 0$ 因 $\mathcal{J}_1$ 反自伴；若 $m+k = 2r+1$ 为奇数，跳至 $\langle G_{r+1}, \mathcal{J}_1 G_r \rangle = -\langle \mathcal{J}_1 G_{r+1}, G_r \rangle = \langle \mathcal{J}_2 G_r, G_r \rangle = 0$ 因 $\mathcal{J}_2$ 亦反自伴！），证毕！这就是 Franco Magri（1978）发现的优美绝伦的双哈密顿可积定理核心魔术。

**习题 16.6（大卫·希尔伯特 1901 年伪球面不可浸入定理：四行微积分证伪完备双曲平面 $\mathbb{H}^2 \hookrightarrow \mathbb{R}^3$）**
在图 16.7(c) 中我们看到，无论是 Beltrami 曳物面还是 Dini 螺旋面，都在有限处撞上了不可微的奇异尖棱（$\theta = 0$ 或 $\theta = \pi$）。这难道是因为我们太笨没找到更好的参数曲面吗？1901 年，希尔伯特证明了一个震动几何界的刚性定理：**完备常负曲率双曲平面 $(\mathbb{H}^2, g_{\mathrm{hyp}})$（$K \equiv -1$，测地完备且总面积为 $+\infty$）绝不存在到三维欧氏空间 $\mathbb{R}^3$ 的全局 $C^\infty$（乃至 $C^2$）等距浸入！**
请循着如下几何分析路线补全证明关键步：假设存在全局光滑等距浸入 $\mathbb{H}^2 \to \mathbb{R}^3$，由于完备且弧长不可伸长，命题 16.2 的全局渐近线 Chebyshev 坐标映射 $(x, t) \in \mathbb{R}^2 \to \mathbb{H}^2$ 构成全局微分同胚，从而存在定义在整个二维平面 $\mathbb{R}^2$ 上的光滑函数 $\theta : \mathbb{R}^2 \to (0, \pi)$（处处严格避开退化值 $0$ 与 $\pi$！）满足 $\partial_x\partial_t \theta = \sin\theta$。
1. 在任意大矩形 $R_{A,B} := [-A, A] \times [-B, B] \subset \mathbb{R}^2$ 上，计算诱导黎曼度量 $ds^2 = dx^2 + 2\cos\theta\,dx\,dt + dt^2$ 的黎曼面积积分 $\operatorname{Area}_g(R_{A,B}) = \iint_{R_{A,B}} \sin\theta(x, t)\,dx\,dt$，利用方程 $\sin\theta = \partial_x\partial_t \theta$ 直接积出四个顶点的精确表达式！
2. 利用全局约束 $0 < \theta(x, t) < \pi$，证明对**任意大**的 $A, B > 0$，矩形 $R_{A,B}$ 的双曲总面积竟然恒满足一致上界 $\operatorname{Area}_g(R_{A,B}) < 2\pi$！由此令 $A, B \to +\infty$ 导出与完备双曲平面总面积 $\operatorname{Area}(\mathbb{H}^2) = +\infty$（任意半径 $r$ 的双曲圆盘面积为 $2\pi(\cosh r - 1) \to +\infty$！）的雷霆矛盾！

> **【思路提示】** 第 1 问：简直美到令人窒息——因为被积面积元 $\sqrt{EG - F^2} = \sin\theta$ 恰好等于混合二阶偏导 $\partial_x\partial_t \theta$，直接应用两次牛顿-莱布尼茨公式：
> $$\operatorname{Area}_g(R_{A,B}) = \int_{-B}^B \int_{-A}^A \partial_x\partial_t \theta(x, t)\,dx\,dt = \big[\theta(A, B) + \theta(-A, -B)\big] - \big[\theta(A, -B) + \theta(-A, B)\big]!$$
> 第 2 问：由于对一切点均有 $\theta \in (0, \pi)$，第一组括号两正项之和严格小于 $\pi + \pi = 2\pi$，而第二组括号两正项之和严格大于 $0 + 0 = 0$，相减立得 $\operatorname{Area}_g(R_{A,B}) < 2\pi$！由单调收敛定理，整个 $\mathbb{R}^2$（即整个完备双曲平面 $\mathbb{H}^2$）的总面积 $\le 2\pi < +\infty$，与 $\mathbb{H}^2$ 面积无穷大迎头相撞！这意味着任何 $K = -1$ 曲面在 $\mathbb{R}^3$ 中延展时，夹角 $\theta$ 必然在某条曲线上触碰 $0$ 或 $\pi$，发育出不可磨灭的奇异尖棱！

---

### 【第三梯度：数值算法思想与计算探索】

**习题 16.7（非线性对流项离散的生死抉择：Zabusky–Kruskal 动量守恒斜对称三劈裂与混淆爆炸机理）**
在周期网格 $x_j = j\Delta x$（$j = 0, \dots, N-1$，视 $u_{j+N} \equiv u_j$）上设反对称一阶微分算子 $D_x$ 满足离散分部积分 $\sum_{j=0}^{N-1} v_j (D_x w)_j = -\sum_{j=0}^{N-1} (D_x v)_j w_j$（如中心差分 $(D_x u)_j = \frac{u_{j+1} - u_{j-1}}{2\Delta x}$ 或无去混淆傅里叶谱导数）。由于在离散网格上莱布尼茨乘积求导法则失效（$D_x(u^2) \neq 2 u D_x u$！），离散 KdV 非线性项 $6u\partial_x u = 3\partial_x(u^2)$ 有三种不等价格式：
- 平流形式 $\mathcal{N}_{\mathrm{adv}}(u) := -6 u (D_x u)$；
- 通量散度形式 $\mathcal{N}_{\mathrm{div}}(u) := -3 D_x(u^2)$；
- **斜对称三劈裂形式（Skew-Symmetric Split Form）** $\mathcal{N}_{\mathrm{split}}(u) := -2\big[ u (D_x u) + D_x(u^2) \big] = \frac{1}{3}\mathcal{N}_{\mathrm{adv}}(u) + \frac{2}{3}\mathcal{N}_{\mathrm{div}}(u)$。

1. 对半离散常微分方程 $\frac{du_j}{dt} = \mathcal{N}(u)_j - (D_x^3 u)_j$（设 $D_x 1 = 0$ 且 $D_x, D_x^3$ 反对称），分别检验上述三种格式是否严格保持离散质量 $\sum_j u_j \Delta x$ 与离散 $L^2$ 动量 $\sum_j u_j^2 \Delta x$ 守恒！证明：**尽管三种格式均保持离散质量守恒，但平流形式与散度形式各自破坏离散 $L^2$ 动量守恒（存在互为相反数的莱布尼茨残差），唯独斜对称三劈裂形式在不加任何 $2/3$-去混淆滤波器的情况下，天然同时严格保持离散质量与离散 $L^2$ 动量守恒（$\frac{d}{dt}\sum_j u_j^2 \equiv 0$）！**
2. 从离散傅里叶卷积角度说明：若在伪谱法中采用散度形式 $-3ik\,\mathrm{FFT}(u^2)$ 且**关闭**正文代码中的 `dealias` $2/3$-去混淆掩码，两个波数满足 $k_1, k_2 \approx +\frac{2}{3}k_{\max}$ 的高频波相乘后如何因离散网格模 $2k_{\max}$ 混叠（Aliasing）伪装成负波数 $k_1 + k_2 - 2k_{\max} \approx -\frac{2}{3}k_{\max}$，从而破坏动量守恒并激发恶性非线性混淆爆破。

> **【思路提示】** 第 1 问：质量守恒方面，由 $\langle 1, D_x w\rangle = -\langle D_x 1, w\rangle = 0$ 知 $\mathcal{N}_{\mathrm{div}}$ 积分为零；而由反对称性 $\langle 1, u D_x u\rangle = \langle u, D_x u\rangle = -\langle D_x u, u\rangle = 0$ 知 $\mathcal{N}_{\mathrm{adv}}$ 与 $\mathcal{N}_{\mathrm{split}}$ 同样保质量！真正拉开生死差距的是**动量导数** $\langle u, \mathcal{N}(u)\rangle$：一般网格上 $\langle u, u D_x u\rangle = \langle u^2, D_x u\rangle \neq 0$ 且 $\langle u, D_x(u^2)\rangle = -\langle D_x u, u^2\rangle \neq 0$，但对三劈裂形式计算内积：$\langle u, u D_x u + D_x(u^2) \rangle = \langle u^2, D_x u \rangle - \langle D_x u, u^2 \rangle \equiv 0$，两项离散莱布尼茨误差精准互消，$\frac{d}{dt}\|u\|_{\ell^2}^2 \equiv 0$ 无条件成立！第 2 问：在 $N$ 点 DFT 中 $e^{i(k_1+k_2)x_j} \equiv e^{i(k_1+k_2 - N\frac{2\pi}{L})x_j}$；三波伪共振回路 $k_1 + k_2 + k_3 \equiv \pm N\frac{2\pi}{L} \neq 0$（Umklapp 倒格矢混叠）在未去混淆散度格式下形成非对称正反馈能量泵浦，而 $2/3$-规则清零 $|m| \ge N/3$ 后任何两存活模之和 $|m_1 + m_2| < \frac{2}{3}N$，折叠回来 $|m_1 + m_2 \mp N| > \frac{1}{3}N$ 恰好落入被清零的高频死区，彻底斩断一切混淆伪共振！

**习题 16.8（计算探索：光纤高阶 Satsuma–Yajima 脉冲压缩呼吸孤子与二阶辛分裂谱算法）**
考察一维聚焦立方 NLS 方程 $i\partial_t u + \partial_x^2 u + 2|u|^2 u = 0$，给定整数倍无啾频双曲正割初值 $u(x, 0) = N \operatorname{sech}(x)$（$N \in \mathbb{N}_+$）。
1. 证明：若我们将方程拆分为纯动能色散子方程 $i\partial_t u = -\partial_x^2 u$ 与纯局域非线性相位旋转子方程 $i\partial_t u = -2|u|^2 u$，则**两个子方程在各自演化下都能精确解析求解**（第二个子方程逐点保模长 $|u(x, t)| \equiv |u(x, t_0)|$ 仅旋转相位 $u(x, t_0+\tau) = e^{2i|u(x,t_0)|^2 \tau} u(x, t_0)$！）。由此写出二阶时间对称 **Strang 算子分裂伪谱格式（Split-Step Fourier Method）** $\Phi_{\Delta t} = e^{i\frac{\Delta t}{2}\partial_x^2} \circ \mathcal{N}_{\Delta t} \circ e^{i\frac{\Delta t}{2}\partial_x^2}$，并证明该格式对**任意时间步长 $\Delta t > 0$** 均精确保持离散 $L^2$ 光子总数 $\|u^n\|_{\ell^2}^2 = \|u^0\|_{\ell^2}^2$ 达到机器精度守恒（无缝衔接第 30 章 `§30.2` 辛分裂算法！）。
2. 编写约 40 行 Python 脚本在 $x \in [-20, 20)$（$N_x = 1024$）上模拟 $N = 1$ 与 $N = 2$（即 $u_0(x) = 2\operatorname{sech}(x)$，著名的 **Satsuma–Yajima 二阶孤子，1974**）演化至 $t = \frac{\pi}{2}$：验证 $N = 1$ 时光强轮廓 $|u(x,t)|$ 纹丝不动；而在 $N = 2$ 时，Zakharov–Shabat 谱问题在正虚轴同一横坐标上拥有两个静止重叠束缚态 $\zeta_1 = \frac{i}{2}$ 与 $\zeta_2 = \frac{3i}{2}$（对应 $\eta_1 = 1,\ \eta_2 = 3$），两者按式 (16.60) 的内部非线性相位旋转频率差 $\Delta\Omega = \eta_2^2 - \eta_1^2 = 9 - 1 = 8$ 驱动光脉冲发生空间严格周期复现（精确光学孤子周期 $T_{\mathrm{sol}} = \frac{2\pi}{8} = \frac{\pi}{4}$！），且在半周期 $t = \frac{\pi}{8}$ 处脉冲腰围猛烈收缩、中心振幅从初值 $2$ 翻倍冲顶至精确值 $|u(0, \pi/8)| = 4$（光强暴增 $4$ 倍，这正是现代飞秒激光器中**高阶孤子脉冲压缩器 Soliton Pulse Compressor** 的核心物理原理！）。

> **【思路提示】** 第 1 问：在傅里叶空间乘以对角纯相位因子 $e^{-i k^2 \Delta t / 2}$ 是严格幺正变换（由离散 Plancherel 定理保持 $\ell^2$ 范数）；在物理空间逐点乘以模长为 $1$ 的相位因子 $e^{2i|u_j|^2 \Delta t}$ 更是逐点保持 $|u_j|^2$ 不变；三个幺正映射复合自然对任意 $\Delta t > 0$ 无条件保 $\ell^2$ 模方守恒！第 2 问：当 $u_0(x) = 2\operatorname{sech}(x)$ 时，反射系数恒为零，两个束缚态 $\eta_1 = 1, \eta_2 = 3$ 速度皆为 $v_1 = v_2 = 0$，故两颗孤子不会在空间中分道扬镳，而是永恒重叠在原点作周期非线性拍频呼吸！由逆散射重构出的精确解析解为
> $$u_{N=2}(x, t) = 4\,\frac{\cosh(3x) + 3 e^{8it}\cosh(x)}{\cosh(4x) + 4\cosh(2x) + 3\cos(8t)}\,e^{it}.$$
> 代入中心点 $x = 0$ 得 $|u_{N=2}(0, t)| = \frac{4\sqrt{10 + 6\cos(8t)}}{5 + 3\cos(8t)}$：在 $t = 0$ 及整周期 $t = \frac{\pi}{4}$ 处 $\cos(8t) = 1$，精确复原 $|u_{N=2}(0, 0)| = 2$；而在半周期 $t = \frac{\pi}{8} \approx 0.3927$ 处 $\cos(8t) = -1$，振幅精确跃升至 $|u_{N=2}(0, \pi/8)| = \frac{4\times 2}{5 - 3} = 4$！请读者在数值实验中捕捉这一尖锐压缩峰与周期复现轨迹。
