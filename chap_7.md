# 第 7 章：波动方程——琴弦、洛伦兹光锥与惠更斯原理的维数之谜

> **本章导读**：在前两章中，我们领略了第二卷线性偏微分方程家族的前两座丰碑：第 5 章的拉普拉斯方程描绘了超越时间的静电与调和平衡，任何边界微扰都会以无穷大速度瞬时重塑全域；第 6 章的热方程刻画了微观布朗粒子驱动的不可逆熵增，哪怕初值充满锯齿折角，经过无穷小时间也会被高斯热核瞬间磨光为实解析曲面，代价是历史信息在高频端永久湮灭。
>
> 现在，我们踏入截然不同的第三大原型疆域——**双曲型波动方程（Wave Equation）** $\Box u = \partial_t^2 u - c^2 \Delta u = 0$。在这里，时间不再是单向流逝的耗散箭头，而是与空间交织成号差为 $(-, +, \dots, +)$ 的**洛伦兹时空（Lorentzian Spacetime）**。没有能量耗散，没有瞬时磨光，也没有超距作用：每一道脉冲、每一处折角奇点都严格锁死在以波速 $c$ 张开的**因果光锥（Light Cone）**上忠实传播。更令人惊叹的是，波动方程隐藏着整个数学物理学中最迷人的维数奇观——**为什么我们生活在三维空间中，才能彼此清晰交谈、聆听交响乐，而在二维扁平世界中连打一通电话都会被无尽的回响尾音彻底淹没？** 本章将以洛伦兹光锥为几何脊梁，从一维琴弦的特征平行四边形出发，经由球面平均法、Hadamard 圆柱投影降维几何与截头后向光锥散度定理，直至运动点源的多普勒频移与超光速契伦科夫辐射锥，层层揭开波动世界的几何奥秘。

---

## 7.1 一维波动方程：特征平行四边形、行波分解与边界反射几何

### 物理现场与几何发问：拨动的吉他弦与敲击的钢琴弦为何余韵迥异？

在音乐厅里，吉他手用指尖勾起琴弦某一点再松手（**拨弦**），与钢琴家按下琴键驱动包着毛毡的小木槌猛击琴弦（**击弦**），激励的是完全相同的弹性钢弦，但传感器记录下的弦位移演化却呈现出截然不同的拓扑形态：拨弦松手后，初始的三角形凸起迅速一分为二，化作两个半高的小三角波包向左右两端飞驰而去，两波包之间的弦段瞬间恢复为**绝对平直静止**；然而当钢琴木槌在一小段弦上敲出局部瞬时初速度后，尽管两个波前同样以波速 $c$ 向左右分开，波前扫过的中间弦段却**再也没有回到零位**，而是隆起为一座不断向两侧拓宽的平坦高原！

为什么同样满足一维波动方程的紧支初值扰动，一个在波前过后归于沉寂，另一个却留下永久的平台位移？当这两列行波撞上琴枕（固定端）或套在光滑竖杆上的自由滑环（自由端）时，反射波形的相位翻转又遵循怎样的时空几何法则？

### 弹性弦变分建模、算子因式分解与特征网格

设一根均匀弹性细弦沿 $x$ 轴绷紧，线质量密度为常数 $\rho_0 > 0$，水平恒定张力为 $T_0 > 0$。考虑弦在垂直方向上的微小横向位移 $u(x,t)$，满足小斜率近似 $|\partial_x u| \ll 1$。我们既可以像第 1 章 §1.1（控制体通量平衡与连续介质假设）那样对无穷小弦段 $[x, x+\Delta x]$ 列写横向动量守恒 $T_0 \partial_x u(x+\Delta x, t) - T_0 \partial_x u(x,t) = \rho_0 \Delta x\,\partial_t^2 u$，也可以沿着第 1 章 §1.4（最小作用量原理与欧拉–拉格朗日方程）的几何路径，写出弦在时间区间 $[t_1, t_2]$ 内的 Hamilton 作用量泛函（动能减去弹性伸长势能）：

$$
\mathcal{S}[u] = \int_{t_1}^{t_2} \int_{\mathbb{R}} \left[ \frac{1}{2}\rho_0 (\partial_t u)^2 - \frac{1}{2}T_0 \left(\sqrt{1 + (\partial_x u)^2} - 1\right)T_0^{-1}\cdot T_0 \right] dx\,dt \approx \int_{t_1}^{t_2} \int_{\mathbb{R}} \left( \frac{1}{2}\rho_0 (\partial_t u)^2 - \frac{1}{2}T_0 (\partial_x u)^2 \right) dx\,dt. \tag{7.1}
$$

注意式 $(7.1)$ 中动能项与势能项之间的**相对负号**——这正是双曲演化算子区别于第 5 章椭圆 Dirichlet 能量 $\frac{1}{2}\int |\nabla u|^2\,dx$ 的变分基因：波动并非寻找能量的谷底极小点，而是在无穷维相空间中围绕鞍点作惯性振荡。对 $\mathcal{S}[u]$ 取一阶变分 $\delta \mathcal{S}[u] = 0$ 并分部积分，立即导出**一维齐次波动方程**：

$$
\Box u := \partial_t^2 u - c^2 \partial_x^2 u = 0, \qquad c := \sqrt{\frac{T_0}{\rho_0}} > 0. \tag{7.2}
$$

核验参数量纲：张力 $[T_0] = \mathrm{M L T^{-2}}$，线密度 $[\rho_0] = \mathrm{M L^{-1}}$，故 $[T_0 / \rho_0] = \mathrm{L^2 T^{-2}}$，常数 $c = \sqrt{T_0/\rho_0}$ 恰好具有纯正的速度量纲 $\mathrm{L T^{-1}}$（弦绷得越紧、质量越轻，波速越快；同理，弹性细杆纵波与风琴管空气声波也满足完全相同的方程，其中 $c$ 分别替换为杨氏模量波速 $\sqrt{E/\rho_0}$ 与绝热声速 $\sqrt{\gamma p_0/\rho_0}$）。

在一维空间（$n=1$）中，达朗贝尔算子 $\Box = \partial_t^2 - c^2 \partial_x^2$ 享有高维空间望尘莫及的代数特权——它可以像初中平方差公式一样，分解为两个常系数一阶输运算子的乘积：

$$
\Box u = (\partial_t - c\partial_x)(\partial_t + c\partial_x) u = 0. \tag{7.3}
$$

回顾第 2 章 §2.1（线性输运方程与随体导数），算子 $\partial_t + c\partial_x$ 沿向右倾斜的直线 $x - ct = \text{const}$ 求方向导数，而 $\partial_t - c\partial_x$ 沿向左倾斜的直线 $x + ct = \text{const}$ 求方向导数。这自然引导我们在时空平面 $\mathbb{R}^2_{x,t}$ 中引入**特征坐标（零锥坐标 / 光锥坐标）**：

$$
\xi = x - ct, \qquad \eta = x + ct \qquad \Longleftrightarrow \qquad x = \frac{\eta + \xi}{2}, \qquad t = \frac{\eta - \xi}{2c}. \tag{7.4}
$$

由复合函数链式法则，$\partial_x = \partial_\xi + \partial_\eta$，$\partial_t = -c\partial_\xi + c\partial_\eta$，代入式 $(7.2)$ 将二阶波动算子瞬间化简为混合偏导数标准型（对照第 4 章 §4.3 二维双曲标准型）：

$$
\partial_t^2 u - c^2 \partial_x^2 u = -4c^2 \frac{\partial^2 \tilde{u}}{\partial \xi \partial \eta} = 0, \qquad \tilde{u}(\xi, \eta) := u\left(\frac{\eta+\xi}{2}, \frac{\eta-\xi}{2c}\right). \tag{7.5}
$$

对 $\partial_\xi (\partial_\eta \tilde{u}) = 0$ 先对 $\xi$ 积分得 $\partial_\eta \tilde{u}(\xi, \eta) = G'(\eta)$，再对 $\eta$ 积分立即得到一切 $C^2$ 解的**行波叠加通解**：

$$
u(x, t) = F(x - ct) + G(x + ct), \tag{7.6}
$$

其中 $F(\xi)$ 是保持波形分毫不差以速度 $c$ 向右平移的**右行波（Right-traveling Wave）**，$G(\eta)$ 是以速度 $c$ 向左平移的**左行波（Left-traveling Wave）**。

> **【几何透视：特征平行四边形与无需二阶导数的弱恒等式】**
> 两族特征直线 $\{x - ct = \text{const}\}$ 与 $\{x + ct = \text{const}\}$ 将闵可夫斯基时空 $\mathbb{R}^{1+1}$ 编织成一张斜交的“洛伦兹菱形网格”。在这张网格上，波动方程卸下了全部微分学伪装，还原为一条纯粹的初等几何对角线法则。

**引理 7.1（一维波动方程的特征平行四边形恒等式）** 设 $u \in C^2(\mathcal{U})$ 在时空开集 $\mathcal{U} \subset \mathbb{R}^2_{x,t}$ 内满足 $\partial_t^2 u - c^2 \partial_x^2 u = 0$。任取四条边皆由特征线 $x \mp ct = \text{const}$ 围成的闭特征平行四边形 $ABCD \subset \mathcal{U}$（其中 $A, C$ 为一组对角顶点，$B, D$ 为另一组对角顶点），必有恒等式：

$$
u(A) + u(C) = u(B) + u(D). \tag{7.7}
$$

**证明** 在特征坐标 $(\xi, \eta)$ 下，特征平行四边形 $ABCD$ 恰好是一个坐标轴平行的矩形 $[\xi_1, \xi_2] \times [\eta_1, \eta_2]$，其四个顶点依次对应 $A(\xi_1, \eta_1)$、$B(\xi_2, \eta_1)$、$C(\xi_2, \eta_2)$、$D(\xi_1, \eta_2)$。在矩形上对式 $(7.5)$ 应用重积分微积分基本定理：

$$
0 = \int_{\eta_1}^{\eta_2} \int_{\xi_1}^{\xi_2} \frac{\partial^2 \tilde{u}}{\partial \xi \partial \eta}\,d\xi\,d\eta = \tilde{u}(\xi_2, \eta_2) - \tilde{u}(\xi_1, \eta_2) - \tilde{u}(\xi_2, \eta_1) + \tilde{u}(\xi_1, \eta_1),
$$

移项即得 $u(A) + u(C) = u(B) + u(D)$。值得注意的是，式 $(7.7)$ 完全不涉及 $u$ 的任何导数——哪怕初值是带尖角的连续折线（如吉他拨弦初态 $g \notin C^1$），只要将满足平行四边形恒等式 $(7.7)$ 的连续函数定义为广义积分弱解，行波分解式 $(7.6)$ 依然逐点成立！ $\blacksquare$

### d'Alembert 公式、依赖区间与拨弦/击弦之谜的终极解答

现在求解全直线 $\mathbb{R}$ 上的 Cauchy 初值问题：

$$
\begin{cases}
\partial_t^2 u - c^2 \partial_x^2 u = 0, & x \in \mathbb{R},\ t > 0, \\
u(x, 0) = g(x), \quad \partial_t u(x, 0) = h(x), & x \in \mathbb{R}.
\end{cases} \tag{7.8}
$$

**定理 7.1（d'Alembert 行波分解与显式初值公式）** 若初始位移 $g \in C^2(\mathbb{R})$，初始速度 $h \in C^1(\mathbb{R})$，则初值问题 $(7.8)$ 在 $\mathbb{R} \times [0, \infty)$ 上存在唯一的经典解 $u \in C^2(\mathbb{R} \times [0, \infty))$，由 **d'Alembert 公式**唯一给出：

$$
u(x, t) = \frac{1}{2}\big[g(x - ct) + g(x + ct)\big] + \frac{1}{2c}\int_{x - ct}^{x + ct} h(y)\,dy. \tag{7.9}
$$

此外，解在任意有限时间层 $[0, T]$ 上连续依赖于初值：对任意有界区间，若初值扰动满足 $\|\delta g\|_{L^\infty} + \|\delta h\|_{L^\infty} \to 0$，则对应解满足 $\|\delta u(\cdot, t)\|_{L^\infty} \le \|\delta g\|_{L^\infty} + t\|\delta h\|_{L^\infty} \to 0$，故 Cauchy 问题在 Hadamard 意义下全局适定。

**【证明几何策略】** 既可通过行波通解 $F(x)+G(x)=g(x)$ 与 $-cF'(x)+cG'(x)=h(x)$ 联立积分求解，也可直接利用引理 7.1 的特征平行四边形作几何切割：从未来观测点 $C(x, t)$ 向过去发出两条后向特征线，分别交初始轴 $\{t=0\}$ 于 $D(x-ct, 0)$ 与 $B(x+ct, 0)$，并在下半平面补齐对称顶点（或沿特征三角形应用格林公式），瞬间锁定 $u(x,t)$。

**证明** **第一步（唯一性与必然性）**：设 $u \in C^2$ 是 $(7.8)$ 的解，则由式 $(7.6)$ 存在 $F, G \in C^2(\mathbb{R})$ 使得 $u(x,t) = F(x-ct) + G(x+ct)$。代入 $t=0$ 处的两个初值条件得：

$$
F(x) + G(x) = g(x), \qquad -c F'(x) + c G'(x) = h(x).
$$

对第二式从任意基准点 $0$ 积分到 $x$，得 $-F(x) + G(x) = \frac{1}{c}\int_0^x h(y)\,dy + C_0$（其中 $C_0 = G(0) - F(0)$）。将两式相加、相减解出单向行波剖面：

$$
F(\xi) = \frac{1}{2}g(\xi) - \frac{1}{2c}\int_0^\xi h(y)\,dy - \frac{C_0}{2}, \qquad G(\eta) = \frac{1}{2}g(\eta) + \frac{1}{2c}\int_0^\eta h(y)\,dy + \frac{C_0}{2}. \tag{7.10}
$$

将 $\xi = x - ct$ 与 $\eta = x + ct$ 代回 $u(x,t) = F(x-ct) + G(x+ct)$，任意常数 $\mp C_0/2$ 精确抵消，两段定积分合并为 $\frac{1}{2c}\int_{x-ct}^{x+ct} h(y)\,dy$，即得式 $(7.9)$，同时证得解的唯一性。

**第二步（存在性与光滑度核验）**：当 $g \in C^2(\mathbb{R})$ 且 $h \in C^1(\mathbb{R})$ 时，原函数 $H_0(z) := \int_0^z h(y)\,dy \in C^2(\mathbb{R})$，故式 $(7.9)$ 右端是 $x \pm ct$ 的 $C^2$ 函数组合，直接求导立即验证 $\partial_t^2 u = c^2 \partial_x^2 u$ 以及 $u(x,0)=g(x)$、$\partial_t u(x,0) = \frac{c}{2}[-g'(x)+g'(x)] + \frac{1}{2c}[c h(x) - (-c)h(x)] = h(x)$。连续依赖性估计直接对式 $(7.9)$ 取三角不等式与积分估值即得。 $\blacksquare$

从 d'Alembert 公式 $(7.9)$ 中，我们立刻读出双曲波动与椭圆、抛物方程分道扬镳的三大核心物理特征：

1. **有限因果依赖区间与影响锥**：点 $(x_0, t_0)$ 处的振幅 $u(x_0, t_0)$ **仅仅**取决于 $t=0$ 时刻闭区间 $\mathcal{D}(x_0, t_0) = [x_0 - ct_0, x_0 + ct_0]$ 内的初值（具体而言，仅依赖于两端点处的初位移 $g(x_0 \pm ct_0)$ 与整段区间上的初速度积分），区间外哪怕发生惊天海啸，在时刻 $t_0$ 前也绝不可能影响到 $x_0$！对偶地，初始点 $y_0$ 处的局部扰动只能影响到向未来张开的扇形**影响锥（Cone of Influence）** $\mathcal{I}(y_0) = \{ (x,t) : t \ge 0,\ |x - y_0| \le ct \}$。
2. **奇点的永恒忠实输运（无磨光效应）**：对比第 6 章 §6.2（热核瞬时解析磨光），在式 $(7.9)$ 中，若初始位移 $g$ 在 $x_*$ 处有一个不可导折角或二阶导数跳变，该奇点绝不会被抹平，而是精确分裂为两半，沿着两条特征射线 $x - ct = x_*$ 与 $x + ct = x_*$ 永恒传播；与此同时，初始速度 $h$ 由于经过了一次空间积分 $\int_{x-ct}^{x+ct} h(y)\,dy$，其正则性**自动提升一阶**（例如不连续的方波锤击速度 $h \in L^\infty$ 生成连续折线位移 $u \in C^{0,1}$）。
3. **拨弦 vs 击弦之谜水落石出**：设初值支集皆紧缩在 $[-a, a]$ 内。
   - **吉他拨弦**（$g(x) = b(1 - |x|/a)_+,\ h(x) \equiv 0$）：当 $t > a/c$ 时，对于夹在两个远去波包之间的弦段 $|x| < ct - a$，两端点 $x - ct < -a$ 与 $x + ct > a$ 均已跳出 $\operatorname{supp} g$，故 $u(x,t) = 0 + 0 = 0$，弦段彻底恢复死寂！
   - **钢琴击弦**（$g(x) \equiv 0,\ h(x) = v_0 \mathbf{1}_{[-a,a]}(x)$）：当 $t > a/c$ 且 $|x| < ct - a$ 时，积分区间 $[x - ct, x + ct]$ **完整吞没了整个锤击区 $[-a, a]$**！于是式 $(7.9)$ 给出：
     $$
     u(x, t) = \frac{1}{2c}\int_{-a}^a h(y)\,dy = \frac{I_{\mathrm{tot}}}{2c}, \qquad I_{\mathrm{tot}} := \int_{\mathbb{R}} h(y)\,dy = 2a v_0 \neq 0. \tag{7.11}
     $$
     只要木槌注入的净总冲量 $\rho_0 I_{\mathrm{tot}} \neq 0$，一维无界弦在波前扫过之后必然永久残留高度为 $\frac{I_{\mathrm{tot}}}{2c}$ 的平坦位移高原！（在真实钢琴中，两端固定琴枕会在毫秒之后把反相反射波送回中央，将这座高原抵消并转化为周期驻波，这便引出了下面的边界反射几何。）

![图 7.1：一维波动方程的特征平行四边形、依赖区间与拨弦/击弦波形演化对比](./img/fig_7_1.png)

*图 7.1 一维波动方程的因果特征几何与两类典型激励演化。$(a)$ 时空平面 $(x,t)$ 中的特征平行四边形恒等式 $u(A)+u(C)=u(B)+u(D)$、有限依赖区间 $\mathcal{D}(x_0,t_0)$ 与影响锥 $\mathcal{I}(y_0)$；$(b)$ 吉他拨弦（紧支三角初位移 $g$、零初速 $h=0$）分裂为左右两列半幅行波，中间弦段彻底归零；$(c)$ 钢琴锤击弦（零初位移 $g=0$、局部正初速脉冲 $h\ge 0$）经空间积分后在两道波前之间拉出永久残留的平坦位移高原 $I_{\mathrm{tot}}/(2c)$。*

### 半无界弦的边界反射：奇偶镜像延拓与特征折线

当弦局限在半空间 $x \in (0, \infty)$ 并在端点 $x=0$ 处受到物理约束时，向左奔跑的行波 $G(x + ct)$ 在 $t = x/c$ 时刻撞击边界 $x=0$。与其硬解偏微分边值问题，不如借用第 5 章 §5.4（半空间静电镜像法）的对称思想，在虚拟负半轴 $x < 0$ 上放置一列**镜像波包（Image Wave）**与真实入射波在 $x=0$ 处精准对冲！

**命题 7.1（半无界弦的固定端与自由端镜像反射公式）** 设半直线 $(0, \infty)$ 上一维波动方程 $\partial_t^2 u - c^2 \partial_x^2 u = 0$ 给定光滑相容初值 $u(x,0)=g(x)$，$\partial_t u(x,0)=h(x)$（$x \ge 0$）。在因果反射区 $0 \le x < ct$ 内（而在尚未感受到边界存在的远场区 $x \ge ct$ 内，解仍由原式 $(7.9)$ 给出）：

1. **固定端（Dirichlet 边界 $u(0, t) = 0$，如吉他琴枕锁死）**：对 $g, h$ 作跨 $x=0$ 的**奇延拓** $g_{\mathrm{odd}}(-x) = -g(x)$，$h_{\mathrm{odd}}(-x) = -h(x)$，得反相反射解：
   $$
   u(x, t) = \frac{1}{2}\big[g(x + ct) - g(ct - x)\big] + \frac{1}{2c}\int_{ct - x}^{x + ct} h(y)\,dy, \qquad (0 \le x < ct). \tag{7.12}
   $$
2. **自由端（Neumann 边界 $\partial_x u(0, t) = 0$，如轻质滑环无摩擦套在竖直光滑细杆上，横向切向力 $T_0 \partial_x u(0,t) = 0$）**：对 $g, h$ 作跨 $x=0$ 的**偶延拓** $g_{\mathrm{even}}(-x) = g(x)$，$h_{\mathrm{even}}(-x) = h(x)$，得同相反射解：
   $$
   u(x, t) = \frac{1}{2}\big[g(x + ct) + g(ct - x)\big] + \frac{1}{2c}\left( \int_0^{x + ct} h(y)\,dy + \int_0^{ct - x} h(y)\,dy \right), \qquad (0 \le x < ct). \tag{7.13}
   $$

**证明** 仅需核验奇/偶延拓后的全空间 d'Alembert 解自动满足 $x=0$ 处的边界条件与区间化简。在情形 1 中，因 $g_{\mathrm{odd}}, h_{\mathrm{odd}}$ 为奇函数，当 $0 \le x < ct$ 时，$x - ct = -(ct - x) < 0$，故 $g_{\mathrm{odd}}(x - ct) = -g(ct - x)$；而速度积分拆分为 $\int_{-(ct-x)}^{ct-x} h_{\mathrm{odd}}(y)\,dy + \int_{ct-x}^{x+ct} h(y)\,dy$，前一段对称区间上奇函数积分为零，立得式 $(7.12)$（亦可直接在左顶点 $A(0, t - x/c)$ 抵靠纵轴的特征平行四边形上应用引理 7.1，由 $u(A)=0$ 导出 $u(x,t) = u(B) + u(D) - 0$）。在情形 2 中，偶函数满足 $\partial_x u_{\mathrm{even}}(0, t) = 0$，将 $\int_{-(ct-x)}^0 h_{\mathrm{even}}(y)\,dy = \int_0^{ct-x} h(y)\,dy$ 代入即得式 $(7.13)$。 $\blacksquare$

> **【物理洞察：撞墙翻身 vs 自由端翻倍爬高】**
> 观察一列正波峰 $G(x+ct)$（设 $h\equiv 0$）向左撞向 $x=0$：在**固定端**式 $(7.12)$ 中，边界不动如山，弦对墙面施加向上拉力的同时遭到墙面向下的牛顿第三定律反冲力，迫使波峰翻转为负波谷 $-g(ct - x)$ 向右折返（**半波损失 / $\pi$ 相位跃变**）；而在**自由端**式 $(7.13)$ 中，滑环没有上方弦段拽住它，入射波的全部动能集中在端点转化为势能，令端点振幅在波峰抵达瞬间飙升至 $u(0, t) = g(ct)$（注意初始正弦/高斯波包拆成左右各 $1/2$，故在 $x=0$ 处两列 $1/2$ 同相叠加恢复全高，相当于**入射行波振幅的整整 2 倍**！这正是海啸长波拍击垂直海岸防波堤时水位骤然翻倍爬高的线性波动机制）。

![图 7.2：半无界弦的边界反射几何——固定端奇延拓反相反射 vs 自由端偶延拓同相反射](./img/fig_7_2.png)

*图 7.2 半无界弦边界反射的奇偶镜像延拓几何。左侧灰色虚线区 $x<0$ 为镜像延拓区，右侧实线区 $x\ge 0$ 为真实物理弦：$(a)$ 固定端 $u(0,t)=0$ 下奇延拓负镜像波穿过边界，使入射波峰经历半波损失（$\Delta\phi=\pi$）翻转为反射波谷；$(b)$ 自由端 $\partial_x u(0,t)=0$ 下偶延拓正镜像波同相汇合，在碰撞瞬间 $t=x_c/c$ 将边界滑环抬升至入射行波振幅的 $2$ 倍，随后原样同相折返。*

---

## 7.2 三维与高维奇维波动：球面平均法、Kirchhoff 公式与聚焦奇点

### 物理现场与几何发问：为什么高维达朗贝尔算子不能直接因式分解？

当我们从一维琴弦迈入真实的三维空气声场或电磁辐射场 $\Omega = \mathbb{R}^n$（$n \ge 2$），试图求解高维波动方程 Cauchy 问题：

$$
\begin{cases}
\Box u := \partial_t^2 u - c^2 \Delta u = 0, & (x, t) \in \mathbb{R}^n \times (0, \infty), \\
u(x, 0) = g(x), \quad \partial_t u(x, 0) = h(x), & x \in \mathbb{R}^n,
\end{cases} \tag{7.14}
$$

立刻迎头撞上一堵代数高墙：**高维波动算子 $\partial_t^2 - c^2(\partial_{x_1}^2 + \cdots + \partial_{x_n}^2)$ 在实标量局部偏微分算子环中根本无法因式分解！** 若强行尝试 $(\partial_t - c\sum a_i \partial_{x_i})(\partial_t + c\sum a_i \partial_{x_i})$，展开后要求 $a_i^2 = 1$ 且交叉项 $a_i a_j + a_j a_i = 0\ (i \neq j)$，这在标量实数或复数域中绝无可能实现。（顺带一提，1928 年青年物理学家保罗·狄拉克正是为了强行对三维相对论波动算子开平方，才破天荒地令系数 $a_i$ 取为反对易矩阵 $\gamma_i \gamma_j + \gamma_j \gamma_i = 2\delta_{ij} I$，从而一举发现了描写自旋 $1/2$ 电子的 Dirac 旋量方程！而在标量分析中，若在傅里叶空间因式分解为 $(\partial_t - ic\sqrt{-\Delta})(\partial_t + ic\sqrt{-\Delta})$，算子 $\sqrt{-\Delta}$ 则是第 26 章 §26.3 将要深入研究的非局部拟微分算子。）

既然无法在笛卡尔单方向上拆解，高维空间靠什么对称性破局？答案与第 5 章 §5.2（调和函数球面平均值性质）一脉相承：**拉普拉斯算子 $\Delta$ 具有完美的正交旋转群 $\mathrm{O}(n)$ 不变性！** 尽管一般初值 $g(x), h(x)$ 毫无球对称性可言，但只要围绕任意选定的观测点 $x \in \mathbb{R}^n$ 对解 $u(\cdot, t)$ 取**同心球面平均**，一切角度方向的复杂起伏都会在旋转积分中抵消，将 $(n+1)$ 维偏微分方程硬生生压缩回只含半径 $r$ 与时间 $t$ 的 $(1+1)$ 维径向波动方程！

### 球面平均算子与 Euler–Poisson–Darboux 径向约化

记单位球面 $S^{n-1} = \partial B(0,1) \subset \mathbb{R}^n$ 的 $(n-1)$ 维表面积为 $|S^{n-1}| = \frac{2\pi^{n/2}}{\Gamma(n/2)}$（特别地，$n=2$ 时 $|S^1| = 2\pi$；$n=3$ 时 $|S^2| = 4\pi$）。

**定义 7.1（高维同心球面平均算子）** 对任意连续函数 $f \in C(\mathbb{R}^n)$、观测中心 $x \in \mathbb{R}^n$ 及半径 $r > 0$，定义 $f$ 以 $x$ 为球心、$r$ 为半径的**球面平均值**为：

$$
M_f(x; r) := \fint_{\partial B(x, r)} f(y)\,dS(y) = \frac{1}{|S^{n-1}| r^{n-1}} \int_{\partial B(x, r)} f(y)\,dS(y) = \fint_{S^{n-1}} f(x + r\omega)\,dS(\omega). \tag{7.15}
$$

利用最后一个积分表达式（其中 $\omega \in S^{n-1}$），定义自然延拓至一切实数 $r \in \mathbb{R}$：由于以 $-\omega$ 替换 $\omega$ 保持球面测度 $dS(\omega)$ 不变，立即看出 **$r \mapsto M_f(x; r)$ 天然是关于 $r \in \mathbb{R}$ 的偶函数**（$M_f(x; -r) = M_f(x; r)$），且在 $r = 0$ 处精确还原中心点值：

$$
M_f(x; 0) = f(x), \qquad \left.\frac{\partial}{\partial r} M_f(x; r)\right|_{r=0} = 0 \quad (\text{若 } f \in C^1). \tag{7.16}
$$

因此，如果我们能解出未知波场 $u(y,t)$ 的球面平均值 $U(x; r, t) := M_{u(\cdot, t)}(x; r)$，只需令半径收缩至球心 $r \to 0^+$，就能像收网捕鱼一样一举擒获中心点真实波场 $u(x,t) = U(x; 0, t)$！

**引理 7.2（Euler–Poisson–Darboux 球面平均方程）** 设 $u \in C^2(\mathbb{R}^n \times [0, \infty))$ 是 $n$ 维波动方程 $(7.14)$ 的解，记 $U(x; r, t) := M_{u(\cdot, t)}(x; r)$，$G(x; r) := M_g(x; r)$，$H(x; r) := M_h(x; r)$。则对任意固定的中心 $x \in \mathbb{R}^n$，函数 $(r, t) \mapsto U(x; r, t) \in C^2(\mathbb{R} \times [0, \infty))$ 关于 $r$ 为偶函数，并满足 $(1+1)$ 维 **Euler–Poisson–Darboux（EPD）方程**：

$$
\begin{cases}
\partial_t^2 U - c^2 \left( \partial_r^2 U + \dfrac{n - 1}{r}\partial_r U \right) = 0, & r > 0,\ t > 0, \\[8pt]
U(x; r, 0) = G(x; r), \quad \partial_t U(x; r, 0) = H(x; r), & r \ge 0.
\end{cases} \tag{7.17}
$$

**【证明几何策略】** 将变动球面 $\partial B(x,r)$ 拉回固定单位球面 $S^{n-1}$ 对 $r$ 求导，此时径向导数转化为球面外法向通量积分 $\int_{\partial B(x,r)} \nabla u \cdot \boldsymbol{\nu}\,dS$；应用高斯散度定理把表面通量收拢为球体内部拉普拉斯积分 $\int_{B(x,r)} \Delta u\,dy$，再借助波动方程将空间曲率 $\Delta u$ 偷换为时间加速度 $c^{-2}\partial_t^2 u$！

**证明** 对 $U(x; r, t) = \fint_{S^{n-1}} u(x + r\omega, t)\,dS(\omega)$ 关于 $r > 0$ 求偏导，注意到球面 $\partial B(x, r)$ 在点 $y = x + r\omega$ 处的单位外法向恰好是 $\boldsymbol{\nu}(y) = \omega = \frac{y - x}{r}$，由高斯散度定理得：

$$
\partial_r U(x; r, t) = \fint_{S^{n-1}} \nabla u(x + r\omega, t) \cdot \omega\,dS(\omega) = \frac{1}{|S^{n-1}| r^{n-1}} \int_{\partial B(x, r)} \nabla u(y, t) \cdot \boldsymbol{\nu}(y)\,dS(y) = \frac{1}{|S^{n-1}| r^{n-1}} \int_{B(x, r)} \Delta u(y, t)\,dy.
$$

将两侧同乘球面积因子 $r^{n-1}$，再对 $r$ 求导一次，利用球体积分沿径向分层求导公式 $\frac{\partial}{\partial r}\int_{B(x,r)} F(y)\,dy = \int_{\partial B(x,r)} F(y)\,dS(y)$ 及原方程 $\Delta u = c^{-2}\partial_t^2 u$，得：

$$
\partial_r \big(r^{n-1} \partial_r U\big) = \frac{1}{|S^{n-1}|} \int_{\partial B(x, r)} \Delta u(y, t)\,dS(y) = \frac{r^{n-1}}{c^2} \fint_{\partial B(x, r)} \partial_t^2 u(y, t)\,dS(y) = \frac{r^{n-1}}{c^2} \partial_t^2 U(x; r, t).
$$

展开左端 $r^{n-1}\partial_r^2 U + (n-1)r^{n-2}\partial_r U$ 并同除以 $r^{n-1}$，即得式 $(7.17)$（在 $r \to 0^+$ 处由洛必达法则或偶函数泰勒展开知 $\lim_{r\to 0}\frac{\partial_r U}{r} = \partial_r^2 U(x;0,t)$，故全直线 $C^2$ 光滑）。 $\blacksquare$

### 三维空间的代数奇迹：Kirchhoff 公式推导

端详 EPD 方程 $(7.17)$ 中的径向拉普拉斯算子 $\partial_r^2 U + \frac{n-1}{r}\partial_r U$：由于阻尼状几何曲率项 $\frac{n-1}{r}\partial_r U$ 的存在，它对一般维数 $n$ 并非标准一维弦方程。然而，**当空间维数恰好为我们栖居的三维世界 $n = 3$ 时**，一道石破天惊的微积分恒等式点亮了全局：

$$
\partial_r^2 U + \frac{2}{r}\partial_r U = \frac{1}{r}\,\partial_r^2 \big(r U\big) ! \tag{7.18}
$$

为什么唯独 $n=3$ 时乘以一次幂 $r$ 就能彻底抹平曲率项？背后的物理直觉极其深刻：在三维空间中，球壳表面积按 $4\pi r^2$ 扩张；由于球面波总能量守恒，能量密度必按 $r^{-2}$ 摊薄，而能量密度正比于**振幅的平方**，因此三维球面波的振幅天然按 $r^{-1}$ 衰减！一旦我们顺应几何规律，用重标度振幅 $\tilde{U}(x; r, t) := r U(x; r, t)$ 剥离掉 $r^{-1}$ 的球面面积摊薄因子，$\tilde{U}$ 就应当像一维弦波一样无衰减传播！

果不其然，将 $n=3$ 与式 $(7.18)$ 代入引理 7.2，令 $\tilde{U}(x; r, t) := r U(x; r, t)$，立刻发现 $\tilde{U}$ 严格满足半直线 $r > 0$ 上的**固定端一维波动方程**：

$$
\begin{cases}
\partial_t^2 \tilde{U} - c^2 \partial_r^2 \tilde{U} = 0, & r > 0,\ t > 0, \\
\tilde{U}(x; 0, t) = 0, & t \ge 0, \\
\tilde{U}(x; r, 0) = r G(x; r), \quad \partial_t \tilde{U}(x; r, 0) = r H(x; r), & r \ge 0.
\end{cases} \tag{7.19}
$$

更妙的是，由于 $G(x; r)$ 和 $H(x; r)$ 本身关于 $r \in \mathbb{R}$ 是光滑偶函数，乘以 $r$ 之后的初值 $\tilde{G}(r) := r G(x; r)$ 与 $\tilde{H}(r) := r H(x; r)$ **天然就是全直线 $\mathbb{R}$ 上的光滑奇函数**，无需任何人工拼接便完美契合 §7.1 命题 7.1 的固定端奇延拓条件！

**定理 7.2（三维波动方程的 Kirchhoff 公式）** 设 $n = 3$，且初值满足 $g \in C^3(\mathbb{R}^3)$，$h \in C^2(\mathbb{R}^3)$（注意正则性阶数比一维高一阶！）。则三维 Cauchy 问题 $(7.14)$ 存在唯一的经典解 $u \in C^2(\mathbb{R}^3 \times [0, \infty))$，由 **Kirchhoff 球面积分公式**给出：

$$
\begin{aligned}
u(x, t) &= \partial_t \left( t \fint_{\partial B(x, ct)} g(y)\,dS(y) \right) + t \fint_{\partial B(x, ct)} h(y)\,dS(y) \\
&= \fint_{\partial B(x, ct)} \Big[ t h(y) + g(y) + \nabla g(y) \cdot (y - x) \Big] dS(y) \\
&= \frac{1}{4\pi c^2 t^2} \int_{\partial B(x, ct)} \Big[ t h(y) + g(y) + \nabla g(y) \cdot (y - x) \Big] dS(y).
\end{aligned} \tag{7.20}
$$

**证明** 固定 $x \in \mathbb{R}^3$ 及 $t > 0$。对充分小的半径 $0 < r < ct$，直接对一维固定端问题 $(7.19)$ 应用命题 7.1 的公式 $(7.12)$，得：

$$
r U(x; r, t) = \tilde{U}(x; r, t) = \frac{1}{2}\Big[ (ct + r)G(x; ct + r) - (ct - r)G(x; ct - r) \Big] + \frac{1}{2c}\int_{ct - r}^{ct + r} \rho H(x; \rho)\,d\rho.
$$

将上式两边同除以 $r$ 并令 $r \to 0^+$，左端由式 $(7.16)$ 收敛于 $\lim_{r\to 0^+} U(x; r, t) = u(x, t)$；右端第一项恰为函数 $\rho \mapsto \rho G(x; \rho)$ 在 $\rho = ct$ 处的中心差商极限，第二项由积分中值定理给出被积函数在 $\rho = ct$ 处的值：

$$
\begin{aligned}
u(x, t) &= \left.\frac{\partial}{\partial \rho}\big(\rho G(x; \rho)\big)\right|_{\rho = ct} + \frac{1}{2c} \cdot 2 \cdot (ct) H(x; ct) \\
&= \partial_t \big( t G(x; ct) \big) + t H(x; ct).
\end{aligned}
$$

将 $G(x; ct) = \fint_{S^2} g(x + ct\omega)\,dS(\omega)$ 代入并对 $t$ 求导：

$$
\partial_t \left( t \fint_{S^2} g(x + ct\omega)\,dS(\omega) \right) = \fint_{S^2} \big[ g(x + ct\omega) + ct\,\nabla g(x + ct\omega) \cdot \omega \big] dS(\omega).
$$

换回球面变量 $y = x + ct\omega \in \partial B(x, ct)$（此时 $ct\omega = y - x$，球面积 $|S^2|(ct)^2 = 4\pi c^2 t^2$），即得式 $(7.20)$。最后验证光滑性：在球面坐标 $y = x + ct\omega$ 下，式 $(7.20)$ 第二行显式含有 $\nabla g(x + ct\omega)$ 与 $h(x + ct\omega)$；要使 $u(x, t)$ 对 $(x, t)$ 二阶连续可微，恰好要求 $\nabla g \in C^2$（即 $g \in C^3(\mathbb{R}^3)$）且 $h \in C^2(\mathbb{R}^3)$。直接对单位球面积分表达式求偏导（利用高斯散度定理把 $\Delta_x g$ 转回球心）即可核验 $u$ 确实满足 $\Box u = 0$ 及初值条件。 $\blacksquare$

那么更高维的奇数维空间 $n = 5, 7, 9, \dots$ 呢？奇迹并未止步于三维！经典的 **Darboux–Tedone 径向脱壳恒等式**表明，只要 $n = 2k + 1 \ge 3$ 为奇数，微分算子 $\left(\frac{1}{r}\partial_r\right)^{k-1}\big(r^{2k-1} U\big)$ 总能像剥洋葱一样精准剥去全部径向曲率项，将 $n$ 维 EPD 方程精确映射为一维波动方程！

**命题 7.2（任意高维奇维空间的径向微分脱壳公式）** 设空间维数 $n = 2k + 1 \ge 3$（$k \in \mathbb{N}_+$）为奇数，初值满足 $g \in C^{k+2}(\mathbb{R}^n)$，$h \in C^{k+1}(\mathbb{R}^n)$。记双阶乘 $(n-2)!! = 1 \cdot 3 \cdot 5 \cdots (n-2)$，则 $n$ 维波动方程 $(7.14)$ 的唯一经典解由球面平均的局部高阶时间导数给出：

$$
u(x, t) = \frac{1}{(n - 2)!!} \left[ \partial_t \left(\frac{1}{t}\partial_t\right)^{\frac{n-3}{2}} \left( t^{n-2} \fint_{\partial B(x, ct)} g(y)\,dS(y) \right) + \left(\frac{1}{t}\partial_t\right)^{\frac{n-3}{2}} \left( t^{n-2} \fint_{\partial B(x, ct)} h(y)\,dS(y) \right) \right]. \tag{7.21}
$$

**证明思路** 对 $k$ 作数学归纳法直接验证算子交换恒等式：对任意光滑函数 $U(r)$，令 $W_k(r) := \left(\frac{1}{r}\partial_r\right)^{k-1}\big(r^{2k-1} U(r)\big)$，则 $\partial_r^2 W_k = \left(\frac{1}{r}\partial_r\right)^{k-1}\left[ r^{2k-1}\left(\partial_r^2 U + \frac{2k}{r}\partial_r U\right) \right]$（例如 $n=5, k=2$ 时，$W_2 = r^2 U_r + 3r U$，两端展开同为 $r^2 U_{rrr} + 7r U_{rr} + 8 U_r$）。由于 $U$ 关于 $r$ 为偶函数，$W_k(r)$ 必为奇函数，且泰勒首项系数给出 $\lim_{r\to 0^+} \frac{W_k(r)}{r} = 1 \cdot 3 \cdots (2k-1) U(0) = (n-2)!!\,U(0)$。对 $W_k$ 应用一维奇延拓 d'Alembert 公式并取 $r \to 0^+$ 极限即得式 $(7.21)$。 $\blacksquare$

### 聚焦奇点（导数损失）与远场几何衰减：高维波动的两大震撼现象

对比一维 d'Alembert 公式 $(7.9)$ 与三维 Kirchhoff 公式 $(7.20)$（及高维奇维公式 $(7.21)$），表面看都是初值在特征集上的平均，实则暗藏两处颠覆直觉的深刻几何分野：

**第一大奇观：球面汇聚波的聚焦爆破与“导数损失”（Loss of Derivatives）**。
在一维弦上，若 $h \equiv 0$，d'Alembert 公式给出 $\|u(\cdot, t)\|_{L^\infty} \le \|g\|_{L^\infty}$，且 $g \in C^0 \implies u(\cdot, t) \in C^0$，连续性阶数分毫不损。但在三维 Kirchhoff 公式 $(7.20)$ 中，初位移居然带着**一阶空间梯度 $\nabla g(y)\cdot(y-x)$** 直接登场（而在 $n$ 维奇维公式 $(7.21)$ 中更含有 $g$ 的 $\frac{n-1}{2}$ 阶导数）！这绝非证明技巧粗糙所致，而是实打实的**几何波聚焦效应（Wave Focusing）**：

设想在三维空间中取 $h \equiv 0$，并在半径 $R_0 > 0$ 的球壳邻域内布置一圈径向对称初位移 $g(y) = \varphi(|y|)$。由式 $(7.20)$ 在球心 $x = 0$ 处的精确取值（此时球面上 $y - 0 = y$，$|y| = ct$，$\nabla g(y) \cdot y = ct\,\varphi'(ct)$），球心振幅的时间演化极其简洁：

$$
u(0, t) = \varphi(ct) + ct\,\varphi'(ct) ! \tag{7.22}
$$

细品式 $(7.22)$ 的千钧之力：
1. **光滑窄脉冲的巨幅放大**：哪怕 $\varphi$ 无穷阶光滑且最大高度仅为 $\|\varphi\|_{L^\infty} = 1$，只要球壳脉冲宽度窄至 $\varepsilon \ll R_0$，其陡坡斜率便高达 $|\varphi'| \sim \varepsilon^{-1}$。当全向球壳波在 $t_* = R_0 / c$ 时刻同时向球心 $x=0$ 挤压汇聚时，原本分散在面积 $4\pi R_0^2$ 上的波能量向体积趋零的球心集中，令球心振幅瞬间飙升至 $|u(0, t_*)| \approx \frac{R_0}{\varepsilon} \gg 1$！医学上的体外冲击波碎石术（利用椭球反射镜把声波聚焦于肾结石一点将其震碎）、激光惯性约束核聚变内爆以及水中气泡坍缩发光的“声致发光（Sonoluminescence）”现象，正是利用这一三维球面聚焦放大机制。
2. **连续有界初值自发诞生无界奇点**：更惊人的是，若取 $g(y) = \chi(|y|)\big||y| - R_0\big|^{1/2}$（其中 $\chi$ 为紧支光滑截断函数），则初值 $g \in C^{0, 1/2}(\mathbb{R}^3)$ 全局 Hölder 连续且一致有界；然而 $\varphi'(\rho) \sim \pm \frac{1}{2}|\rho - R_0|^{-1/2}$ 在 $\rho = R_0$ 处发散，导致在聚焦时刻 $t_* = R_0 / c$，球心振幅 $|u(0, t_*)| = +\infty$ **直接爆破为无界奇点**！这宣告：在高维空间（$n \ge 2$）中，$C^k$ 或 $L^\infty$ 范数根本压不住波动算子的几何聚焦——唯有转向平方可积的 $L^2$ 能量空间（即第 11 章 §11.1 的 Sobolev 空间 $H^1 \times L^2$，因为球心单点高尖峰乘上体积元 $r^2 dr$ 后总能量依然守恒有限！），才能建立跨越聚焦奇点的稳健适定性框架。

**第二大奇观：远场振幅的幂律衰减 $\|u(\cdot, t)\|_{L^\infty} \lesssim t^{-\frac{n-1}{2}}$**。
聚焦是向内收缩的短暂辉煌，一旦球面波穿过球心继续向外膨胀至远场（$t \to +\infty$），几何扩张便接管命运。设初值 $(g, h) \in C_c^\infty(B(0, R))$ 紧支于半径 $R$ 的球内。在三维下（$n=3$），当 $ct > |x| + R$ 时，$\partial B(x, ct) \cap B(0, R) = \varnothing$，解恒为零；而在波壳区 $|ct - |x|| \le R$ 内，球面 $\partial B(x, ct)$ 与半径 $R$ 的源球相交截出的球冠面积至多为 $O(R^2)$（不随 $t$ 增长！）。在 Kirchhoff 公式 $(7.20)$ 中，积分号内 $|t h(y)| \le t\|h\|_{L^\infty}$，$|\nabla g(y)\cdot(y-x)| \le ct\|\nabla g\|_{L^\infty}$，乘以前方球面积分母 $\frac{1}{4\pi c^2 t^2}$ 与积分面积 $O(R^2)$，立即给出大时间一致衰减界：

$$
\|u(\cdot, t)\|_{L^\infty(\mathbb{R}^3)} \lesssim_{R} \frac{1}{t}\Big( \|h\|_{L^\infty} + c\|\nabla g\|_{L^\infty} + \frac{1}{t}\|g\|_{L^\infty} \Big) = O(t^{-1}), \qquad (t \to +\infty). \tag{7.23}
$$

在一般 $n$ 维空间中，波壳 $ct - R \le |x| \le ct + R$ 的空间体积按 $|S^{n-1}|(ct)^{n-1}(2R) \sim t^{n-1}$ 增长；为维持第 7.4 节将证明的总能量 $\int_{\mathbb{R}^n} (u_t^2 + c^2|\nabla u|^2)\,dx \equiv E_0$ 守恒，波振幅必然按体积平方根的倒数衰减：

$$
\|u(\cdot, t)\|_{L^\infty(\mathbb{R}^n)} \lesssim_{g,h} (1 + t)^{-\frac{n-1}{2}}. \tag{7.24}
$$

请铭记指数 $-\frac{n-1}{2}$（一维不衰减 $t^0$，二维衰减 $t^{-1/2}$，三维衰减 $t^{-1}$）与下一章第 8 章 §8.2 自由薛定谔色散方程衰减率 $t^{-n/2}$ 之间微妙的**半阶幂次之差**：薛定谔波由于不同频率跑速不同，波包在全部 $n$ 个空间方向上同时散开（体积 $\sim t^n$）；而非色散的声波与光波所有频率同速齐步走，径向厚度永远锁死为 $2R$，仅靠 $(n-1)$ 维球面横向扩张摊薄能量！这一时间衰减率正是第 17 章 §17.2 建立非线性波动方程 Strichartz 估计与大时间散射理论的基石。

![图 7.3：三维球面平均的同心球壳几何与向心汇聚波的球心聚焦奇点](./img/fig_7_3.png)

*图 7.3 三维 Kirchhoff 球面积分几何与向心汇聚波的球心聚焦奇点（对比一维无聚焦守恒）。$(a)$ 观测点 $x$ 的影响球壳 $\partial B(x,ct)$ 截取初值支集与梯度 $\nabla g$；$(b)$ 三维球壳初值（$R_0=2.5,\ \delta=0.15$，初幅 $1.0$）向球心汇聚时，面积收缩与式 `(7.22)` 中的导数项 $ct\varphi'(ct)$ 令球心振幅暴涨逾 $14$ 倍（右上角内插图展示球心演化 $u(0,t)$），直观诠释高维波动方程的“导数损失”现象；$(c)$ 相同剖面在一维波动方程下振幅始终不超过 $1.0$。*

---

## 7.3 Hadamard 降维法与惠更斯原理的维数奇观：为什么二维世界没法打电话？

### 物理现场与几何发问：清脆的拍手声 vs 池塘里连绵不绝的涟漪

请在脑海中对比两个司空见惯的生活场景：
- **场景 A（三维空气）**：在空旷无回音的原野上，你用力拍一下手掌。站在百米外的朋友会在约 $0.3$ 秒后听到“啪”的一声清脆短促的响声；声波前缘扫过他耳膜的那一瞬间极其锐利，而一旦脉冲后缘离开耳膜，他周围的空气压强立即恢复**绝对死寂**——正因如此，人类说话时前一个音节不会拖泥带水地污染后一个音节，莫扎特的交响乐才不会糊成一团噪音。
- **场景 B（二维水面）**：向平静的池塘中央投下一颗小石子（哪怕忽略水深色散，考虑绷紧的二维巨型橡胶鼓膜）。一圈圆形波峰以速度 $c$ 向外荡开；然而当主波峰早已越过岸边的一片浮萍之后，浮萍所在的鼓膜**并没有立刻恢复水平静止**，而是紧接着陷入一片深凹的负向盆地，随后缓慢地向零位回升，拖出一条绵延不绝的**尾迹（Wake / Reverberation）**！

为什么在奇数维 $n = 3, 5, 7, \dots$ 中，紧支脉冲走过之处“片甲不留、干净利落”，而在偶数维 $n = 2, 4, 6, \dots$ 中，任何波动都会留下挥之不去的幽灵尾音？在 §7.2 的径向 EPD 方程 $(7.17)$ 中，我们已经嗅到一丝端倪：当 $n = 2$ 时，径向算子 $\partial_r^2 U + \frac{1}{r}\partial_r U$ 带的是奇数分之一系数，无论乘以 $r$ 的任何整数次幂（如 $r^{1/2} U$ 会冒出离心势能项 $+\frac{1}{4r^2}r^{1/2}U$！），都无法通过有限次微分脱壳化为一维弦方程！

法国数学大师雅克·阿达马（Jacques Hadamard）没有在二维极坐标泥潭里硬拼特殊函数，而是施展了一记令后世叹为观止的几何神来之笔——**Hadamard 降维法（Method of Descent）**：解不出二维方程？那就把它**升回我们已经彻底征服的三维空间**去看！

### Stokes 对偶引理与 Hadamard 圆柱投影降维推导

在实施降维之前，先提炼一条适用于一切维数常系数波动方程的代数简化工具，使我们只需计算初速度项积分便可自动收获初位移项公式。

**引理 7.3（Stokes 位移–速度时间导数对偶引理）** 设算子 $h \mapsto S(t)[h]$ 表示齐次波动方程 $\Box v = 0$ 在零初位移 $v(\cdot, 0) = 0$、初速度 $\partial_t v(\cdot, 0) = h$ 下的解映射（速度传播子）。若 $g$ 比 $h$ 多一阶光滑度，则以 $u(\cdot, 0) = g$、$\partial_t u(\cdot, 0) = h$ 为初值的完整解恒可表为：

$$
u(x, t) = \partial_t \Big( S(t)[g](x) \Big) + S(t)[h](x). \tag{7.25}
$$

**证明** 记 $w(x, t) := S(t)[g](x)$（满足 $\Box w = 0,\ w|_{t=0} = 0,\ \partial_t w|_{t=0} = g$），令 $u_1 := \partial_t w$。因常系数算子 $\Box$ 与 $\partial_t$ 可交换，$\Box u_1 = \partial_t(\Box w) = 0$。检验 $t = 0$ 初值：$u_1(x, 0) = \partial_t w(x, 0) = g(x)$；而 $\partial_t u_1(x, 0) = \partial_t^2 w(x, 0) = c^2 \Delta w(x, 0) = c^2 \Delta(0) = 0$！由线性叠加原理，$u = u_1 + S(t)[h]$ 恰满足全部初值条件。 $\blacksquare$

现在启动 **Hadamard 降维几何引擎**。设 $u(x_1, x_2, t)$ 是二维平面 $\mathbb{R}^2$ 上波动方程 $\big(\partial_t^2 - c^2(\partial_{x_1}^2 + \partial_{x_2}^2)\big) u = 0$ 的解，初值为 $g(x_1, x_2)$ 与 $h(x_1, x_2)$。我们在三维欧氏空间 $\mathbb{R}^3$ 中引入第三个虚拟竖直坐标 $x_3 \in \mathbb{R}$，定义柱面延拓函数：

$$
\bar{u}(x_1, x_2, x_3, t) := u(x_1, x_2, t), \qquad \bar{g}(x_1, x_2, x_3) := g(x_1, x_2), \qquad \bar{h}(x_1, x_2, x_3) := h(x_1, x_2).
$$

由于 $\partial_{x_3}^2 \bar{u} \equiv 0$，$\bar{u}$ **千真万确是三维波动方程 $\partial_t^2 \bar{u} - c^2(\partial_{x_1}^2 + \partial_{x_2}^2 + \partial_{x_3}^2)\bar{u} = 0$ 的精确解**！

> **【几何透视：一道竖直闪电为何轰鸣不止？】**
> 这一升维操作在三维物理空间中意味着什么？二维平面原点附近的一个紧支圆形水滴扰动 $\operatorname{supp} h \subset B_2(0, \delta)$，升入三维空间后不再是一个小球，而是变成了一根**沿竖直 $x_3$ 轴从地心直通苍穹、无穷延伸的发光圆柱体 $B_2(0, \delta) \times \mathbb{R}$**——就像暴风雨夜里一道笔直劈落大地的长条闪电！
>
> 站在地面观测点 $(x_1, x_2, 0)$ 的你在时刻 $t$ 听到的声音，按照三维 Kirchhoff 公式 $(7.20)$，严格来自以你为球心、$ct$ 为半径的三维球壳 $\partial B_3((x_1, x_2, 0), ct)$。在 $t_0 = |x'|/c$ 时刻，球壳最先触碰到闪电柱的柱脚 $(0,0,0)$，你听到第一声炸雷；然而当 $t \gg t_0$ 时，虽然地面圆环早已越过柱脚，但向高空膨胀的三维球壳**仍在斜上方与斜下方高度 $y_3 = \pm\sqrt{c^2 t^2 - |x' - y'|^2}$ 处源源不断地切割那根无限长闪电柱**！高处闪电在同一初始瞬间 $t=0$ 发出的雷声，因为走了斜边冤枉路，在漫长的后续时间里络绎不绝地迟到传入你的耳朵，化作轰隆不绝的滚雷尾音！把这只三维球壳与无穷长柱体的交集垂足投影回水平面 $\{x_3 = 0\}$，空心三维球面恰好坍缩成了**二维实心圆盘 $\overline{B_2(x', ct)}$**！

将上述几何图像逐字翻译为重积分换元，二维波动方程的精确解公式便水落石出。

**定理 7.3（二维波动方程的 Poisson 圆盘积分公式）** 设 $n = 2$，初值满足 $g \in C^3(\mathbb{R}^2)$，$h \in C^2(\mathbb{R}^2)$。则二维波动方程 $(7.14)$ 在 $\mathbb{R}^2 \times (0, \infty)$ 上的唯一经典解由 **Poisson 公式**给出：

$$
u(x, t) = \frac{1}{2\pi c}\,\partial_t \left( \int_{B(x, ct)} \frac{g(y)}{\sqrt{c^2 t^2 - |x - y|^2}}\,dy \right) + \frac{1}{2\pi c} \int_{B(x, ct)} \frac{h(y)}{\sqrt{c^2 t^2 - |x - y|^2}}\,dy, \tag{7.26}
$$

其中积分遍及以 $x = (x_1, x_2)$ 为圆心、$ct$ 为半径的**二维实心开圆盘** $B(x, ct) \subset \mathbb{R}^2$。

**证明** 由引理 7.3，只需对 $g \equiv 0$ 的情形计算速度传播项 $S(t)[h](x)$，再叠加 $\partial_t S(t)[g](x)$ 即可。固定水平面上的点 $\bar{x} = (x_1, x_2, 0) \in \mathbb{R}^3$，对其柱面延拓 $\bar{u}(x_1, x_2, 0, t) = u(x, t)$ 应用三维 Kirchhoff 公式 $(7.20)$：

$$
S(t)[h](x) = \frac{t}{4\pi c^2 t^2} \int_{\partial B_3(\bar{x}, ct)} h(y_1, y_2)\,dS(\bar{y}).
$$

将三维球面 $\partial B_3(\bar{x}, ct) = \{ (y, y_3) \in \mathbb{R}^2 \times \mathbb{R} : |y - x|^2 + y_3^2 = c^2 t^2 \}$ 沿赤道切分为上半球面 $y_3 = +\sqrt{c^2 t^2 - |y - x|^2}$ 与下半球面 $y_3 = -\sqrt{c^2 t^2 - |y - x|^2}$，二者均以二维圆盘 $B(x, ct) = \{ y \in \mathbb{R}^2 : |y - x| < ct \}$ 为底面投影参数域。计算半球面图像的曲面面积元雅可比因子：因 $\nabla_y y_3 = \mp \frac{y - x}{\sqrt{c^2 t^2 - |y - x|^2}}$，故

$$
dS(\bar{y}) = \sqrt{1 + |\nabla_y y_3|^2}\,dy = \sqrt{1 + \frac{|y - x|^2}{c^2 t^2 - |y - x|^2}}\,dy = \frac{ct}{\sqrt{c^2 t^2 - |x - y|^2}}\,dy.
$$

注意到被积函数 $h(y)$ 不依赖于 $y_3$，上下两个半球面的积分完全相等（贡献因子 $2$），代入化简：

$$
S(t)[h](x) = \frac{1}{4\pi c^2 t} \cdot 2 \int_{B(x, ct)} h(y)\,\frac{ct}{\sqrt{c^2 t^2 - |x - y|^2}}\,dy = \frac{1}{2\pi c} \int_{B(x, ct)} \frac{h(y)}{\sqrt{c^2 t^2 - |x - y|^2}}\,dy.
$$

尽管核函数在圆周边缘 $|x - y| = ct$ 处带有弱奇性 $(c^2 t^2 - r^2)^{-1/2}$，但极坐标积分 $\int_0^{ct} (c^2 t^2 - r^2)^{-1/2} r\,dr = ct < \infty$ 绝对可积；若先作线性缩放换元 $y = x + ct z\ (z \in B(0,1))$，积分化为固定单位圆盘上的光滑含参积分 $\frac{t}{2\pi}\int_{B(0,1)} \frac{h(x + ct z)}{\sqrt{1 - |z|^2}}\,dz$，从而可直接对 $x, t$ 求偏导并应用引理 7.3 得到完整公式 $(7.26)$。 $\blacksquare$

![图 7.4：Hadamard 降维法的三维柱面几何解密——为什么二维世界充满挥之不去的尾迹？](./img/fig_7_4.png)

*图 7.4 Hadamard 降维法的三维几何图解：为什么二维波动违背强惠更斯原理？$(a)$ 将二维平面 $\{y_3=0\}$ 上的局部扰动 $B_2(0,\delta)$ 升维为沿 $y_3$ 轴无穷延伸的柱状波源 $B_2(0,\delta)\times\mathbb{R}$。当 $ct > |x|+\delta$ 时，尽管三维球壳 $\partial B_3(\bar{x},ct)$ 的赤道在水平面上早已越过原点，但球壳在上下高空 $y_{3,\pm}=\pm\sqrt{c^2 t^2 - |x-y|^2}$ 处仍在持续切割无穷长柱源，信号沿斜边 $r_{3\mathrm{D}}=ct$ 源源不断迟到抵达 $\bar{x}$；$(b)$ 将三维球面垂向投影回水平面，空心球面坍缩为二维 Poisson 公式 `(7.26)` 中的实心积分圆盘 $B_2(x,ct)$。*

### 二维尾迹的精确解剖与惠更斯原理的全维数版图

借助 Poisson 公式 $(7.26)$，我们不仅知道二维波有尾迹，甚至能精准算出**尾迹的正负号与大时间渐近衰减率**！设初值 $g, h \in C_c^\infty(B(0, R))$ 紧支于原点附近。固定任意观测点 $x \in \mathbb{R}^2$，考察波前早已远去的大时间极限 $ct \gg |x| + R$：此时对一切 $y \in B(0, R) \subset B(x, ct)$，有 $\frac{|x - y|}{ct} \ll 1$，展开分母 $\big(c^2 t^2 - |x - y|^2\big)^{-1/2} = \frac{1}{ct}\left(1 + O\big(\frac{|x-y|^2}{c^2 t^2}\big)\right)$ 代入式 $(7.26)$：

$$
\begin{aligned}
u(x, t) &= \frac{1}{2\pi c}\,\partial_t \left[ \frac{1}{ct}\int_{\mathbb{R}^2} g(y)\,dy + O(t^{-3}) \right] + \frac{1}{2\pi c^2 t}\int_{\mathbb{R}^2} h(y)\,dy + O(t^{-3}) \\
&= \frac{\int_{\mathbb{R}^2} h(y)\,dy}{2\pi c^2\, t} - \frac{\int_{\mathbb{R}^2} g(y)\,dy}{2\pi c^2\, t^2} + O(t^{-3}), \qquad (ct \gg |x| + R).
\end{aligned} \tag{7.27}
$$

请看式 $(7.27)$ 第二项前方那个石破天惊的**负号**！如果我们在静止水面上轻轻提起一小团正向高斯水丘再松手（$g \ge 0,\ \int g > 0,\ h \equiv 0$），在正向环形波峰扫过观测点之后，尾迹区的振幅并非单调从正侧降回零，而是**必然跌破水平面变成负值凹陷** $-\frac{\int g}{2\pi c^2 t^2} < 0$，然后再以 $t^{-2}$ 的幂律极其缓慢地爬回零位（这恰是保证全平面质量/动量平衡的弹性过冲反弹）！而若有净初冲量 $\int h > 0$，尾迹更以缓慢得令人绝望的 $O(t^{-1})$ 幂律拖尾！

至此，我们可以将克里斯蒂安·惠更斯（Christiaan Huygens, 1690）的次波包络思想严格划分为两个层级，一统全维数波动版图：

**定理 7.4（惠更斯原理的维数二分法定理）** 对全空间 $\mathbb{R}^n$（$n \ge 1$）上的常系数波动方程 $\Box u = 0$，设初值 $(g, h) \in C_c^\infty(B(0, R))$：

1. **弱惠更斯原理（有限传播速度 / 前向波前锐利性，对一切 $n \ge 1$ 恒成立）**：任意点 $(x, t)$ 的解仅依赖于实心闭球 $\overline{B(x, ct)}$ 内的初值；在波前尚未抵达的外部区域 $|x| > ct + R$，解严格恒等于零 $u(x, t) \equiv 0$。
2. **强惠更斯原理（Huygens' Principle in the Strong Sense / 后向波缘锐利无尾迹性，当且仅当 $n \ge 3$ 为奇数时无条件成立！）**：
   - **当 $n = 3, 5, 7, \dots$（大于 1 的一切奇数维）**：点 $(x, t)$ 的解**仅仅**依赖于空心球面壳 $\partial B(x, ct)$ 邻域上的初值及其有限阶导数；一旦内侧后缘越过观测点（即 $|x| < ct - R$，或等价地 $t > \frac{|x| + R}{c}$），解**瞬间严格归零 $u(x, t) \equiv 0$**，信号前后缘皆干净利落，毫无尾音残留！
   - **当 $n = 2, 4, 6, \dots$（一切偶数维）**：从相邻奇数维 $n + 1$ 实施 Hadamard 柱面降维后，空心球面 $\partial B_{n+1}(x, ct)$ 投影坍缩为实心球体 $B_n(x, ct)$；只要初值积分非退化，在波壳过后的光锥内部 $|x| < ct - R$ 永远存在按幂律衰减的非零涟漪尾迹！
   - **当 $n = 1$（唯一的奇数维叛徒！）**：由 d'Alembert 公式 $(7.9)$，点 $(x, t)$ 对初位移 $g$ 虽仅依赖两点 $\{x - ct, x + ct\} = \partial B_1(x, ct)$，但对初速度 $h$ 却依赖于整段实心区间 $[x - ct, x + ct] = \overline{B_1(x, ct)}$！当 $|x| < ct - R$ 时，$u(x, t) \equiv \frac{1}{2c}\int_{\mathbb{R}} h(y)\,dy$——除非初速度总冲量恰好为零 $\int_{\mathbb{R}} h = 0$，否则必残留常数平台尾迹！

> **【延伸几何视野：傅里叶分数阶拉普拉斯与弯曲时空的引力波尾音】**
> 从第 10 章 §10.3 的傅里叶空间回望，维数奇偶之谜同样一目了然：方程 $\partial_t^2 \hat{u} + c^2|\xi|^2 \hat{u} = 0$ 的速度传播核在频率空间是 $\frac{\sin(ct|\xi|)}{c|\xi|}$。在三维极坐标逆傅里叶变换中，球面积分元自带因子 $|\xi|^{n-1}\sin\theta\,d|\xi|d\theta$：当 $n \ge 3$ 为奇数时，$|\xi|^{n-2}$ 是偶次幂或与 $\sin(|\xi|r\cos\theta)$ 积分消去 $|\xi|$ 后化为 $e^{\pm i ct|\xi|}$ 的多项式导数，逆变换精确坍缩为球壳 Dirac $\delta(|x| - ct)$ 的局部导数；而当 $n$ 为偶数时，径向残留半整数次幂 $|\xi|^{(n-3)/2}$，对应**非局部的分数阶拉普拉斯算子**，将奇点涂抹至整个光锥内部！更深邃的是 **Hadamard 猜想**：在四维闵可夫斯基时空（$3+1$ 维）中，一旦引入爱因斯坦广义相对论的时空曲率（如黑洞背景度量 $g_{\mu\nu}$），光波与引力波便会被时空曲率本身背向散射，导致**强惠更斯原理在弯曲时空中破缺**，激发出著名的双黑洞并合后期幂律“引力波尾迹（Price's Law Tails）”！

### 计算实验室：二维涟漪尾迹 vs 三维清脆脉冲的保结构数值实验

在编写数值求解器验证二维与三维径向波演化（对应交付物 `sec07_03_huygens_2d_vs_3d.py` 及聚焦实验 `sec07_02_wave_focusing_singularity.py`）时，必须严守两条双曲计算几何铁律：
1. **CFL（Courant–Friedrichs–Lewy, 1928）因果稳定条件**：若采用空间步长 $\Delta r$ 与时间步长 $\Delta t$ 的显式三层中心差分，网格点 $(r_j, t_{m+1})$ 的**数值依赖锥**斜率为 $\frac{\Delta r}{\Delta t}$。要让数值算法捕获得到真实的物理波信息，**数值依赖域必须完整包住物理洛伦兹光锥**，即 $\frac{\Delta r}{\Delta t} \ge c \iff \mathrm{CFL} := \frac{c\Delta t}{\Delta r} \le 1$（在 $n$ 维均匀笛卡尔网格上则为 $\frac{c\Delta t}{\Delta x} \le \frac{1}{\sqrt{n}}$）！一旦违背 $\mathrm{CFL} > 1$，物理特征线逃出差分模板之外，高频网格误差将在十几个时间步内指数爆炸！
2. **原点 $r = 0$ 奇性消除与时间可逆辛蛙跳（Störmer–Verlet Leapfrog）**：径向拉普拉斯 $\Delta_r u = \partial_r^2 u + \frac{n-1}{r}\partial_r u$ 在球心 $r=0$ 处分母为零；但由球对称偶函数性质 $\partial_r u(0, t) = 0$ 及洛必达法则 $\lim_{r\to 0} \frac{\partial_r u}{r} = \partial_r^2 u(0, t)$，球心处精确满足 **$\Delta_r u(0, t) = n\,\partial_r^2 u(0, t) \approx \frac{2n\big(u_1 - u_0\big)}{\Delta r^2}$**！时间推进选用对称二阶蛙跳格式 $u^{m+1} = 2u^m - u^{m-1} + (c\Delta t)^2 \Delta_{r,h} u^m$，它天然是第 30 章将系统阐述的**时间可逆辛积分器**，零人工数值粘性，能历经数千步不损失丝毫振幅精度。

```python
import numpy as np

def simulate_radial_wave(dim: int, mode: str = "huygens",
                         R_max: float = 8.0, Nr: int = 1600,
                         T_end: float = 5.0, c: float = 1.0, cfl: float = 0.5):
    """
    n 维球对称波动方程 u_tt = c^2 (u_rr + (n-1)/r * u_r) 辛蛙跳求解器
    dim  : 空间维数 n (如 n=1, 2, 3)
    mode : 'huygens' (原点紧支高斯脉冲对比尾迹) 或 'focusing' (球壳初值向球心聚焦)
    """
    dr = R_max / Nr
    dt = cfl * dr / c
    Nt = int(np.ceil(T_end / dt))
    r = np.linspace(0.0, R_max, Nr + 1)

    # 1. 构造光滑初值 u(r,0) = g(r), u_t(r,0) = 0
    if mode == "huygens":
        sigma = 0.22
        u_curr = np.exp(-(r / sigma) ** 2)       # 原点高斯水丘/气压脉冲
    elif mode == "focusing":
        R0, width = 2.5, 0.15
        u_curr = np.exp(-((r - R0) / width) ** 2) # 半径 R0 处的窄球壳初值
    else:
        raise ValueError("mode must be 'huygens' or 'focusing'")

    def radial_laplacian(u: np.ndarray) -> np.ndarray:
        lap = np.zeros_like(u)
        # 球心 r=0: 利用偶对称 u_{-1} = u_1 与洛必达极限 Delta u(0) = n * u_rr(0)
        lap[0] = 2.0 * dim * (u[1] - u[0]) / (dr ** 2)
        # 内部网格点 r_j > 0: 二阶中心差分
        u_rr = (u[2:] - 2.0 * u[1:-1] + u[:-2]) / (dr ** 2)
        u_r  = (u[2:] - u[:-2]) / (2.0 * dr)
        lap[1:-1] = u_rr + ((dim - 1.0) / r[1:-1]) * u_r
        lap[-1] = 0.0  # 远场 R_max > c*T_end + R0 尚未被波前触及，保持零边界
        return lap

    # 2. 二阶泰勒启动第一步 (精确匹配零初速度 u_t(r, 0) = 0)
    u_prev = u_curr.copy()
    u_curr = u_prev + 0.5 * ((c * dt) ** 2) * radial_laplacian(u_prev)

    # 3. 布置 r_probe = 2.0 处的虚拟麦克风，记录接收信号时间序列
    probe_idx = int(round(2.0 / dr))
    t_hist, probe_signal = [0.0, dt], [u_prev[probe_idx], u_curr[probe_idx]]
    snapshots = {0.0: u_prev.copy()}

    for step in range(2, Nt + 1):
        u_next = 2.0 * u_curr - u_prev + ((c * dt) ** 2) * radial_laplacian(u_curr)
        u_prev, u_curr = u_curr, u_next
        t_now = step * dt
        t_hist.append(t_now)
        probe_signal.append(u_curr[probe_idx])
        for t_target in (1.5, 2.5, 3.5):
            if abs(t_now - t_target) < 0.5 * dt:
                snapshots[t_target] = u_curr.copy()

    return r, np.array(t_hist), np.array(probe_signal), snapshots
```

研读上述算法在 `dim=3` 与 `dim=2` 下的输出数据，物理图景跃然纸上：在 `mode="huygens"` 下，`dim=3` 的探针信号在波包通过 $r = 2.0$ 后精准回归水平零线（误差在机器浮点双精度级），完美印证三维强惠更斯原理；而 `dim=2` 的代码仅仅把参数 `dim` 从 `3` 改成了 `2`，探针在经历正向主峰后立刻跌入负值深谷，随后拖出漫长的负尾迹渐近逼近式 $(7.27)$ 的 $-t^{-2}$ 曲线！而在 `mode="focusing"` 下，`dim=3` 的窄球壳初值（初幅仅 $1.0$）在 $t = 2.5$ 汇聚于球心 `r[0]` 时，振幅猛烈冲高至 `u[0] ≈ 16.7`（精确吻合理论放大倍数 $\approx R_0 / \text{width}$），直观再现三维聚焦奇点！

![图 7.5：奇维强惠更斯原理 vs 偶维涟漪尾迹的数值实验对比](./img/fig_7_5.png)

*图 7.5 三维空间与二维平面波动演化的保结构辛蛙跳数值对比实验（高斯初位移 $g(r)=e^{-r^2/\sigma^2},\ h=0$）。$(a)(c)$ 在三维空间（$n=3$）中，双极性球壳波扫过探针 $r_0=2.0$ 后，波壳内部与后续时间序列立即严格归零，验证强惠更斯原理；$(b)(d)$ 在二维平面（$n=2$）中，正向波峰后方整个圆盘塌陷为负值盆地，探针信号拖出漫长尾音并与式 `(7.27)` 解析渐近律 $-\sigma^2/(2c^2 t^2)$（黑色虚线）高度吻合，直观解释为何二维世界无法实现清晰无混响的声学通信。*

---

## 7.4 能量守恒与洛伦兹光锥因果性：无需精确解也能锁死传播速度

### 物理现场与几何发问：没有球面积分公式的非均匀世界，靠什么捍卫因果律？

在前三节中，我们借助 d'Alembert、Kirchhoff 与 Poisson 显式积分公式证明了波速不超过 $c$。然而，一位敏锐的物理学家会立刻提出质疑：地球内部的地震波穿过密度与弹性模量剧烈变化的地幔岩层（波速 $c = c(x)$ 处处不同），光纤与大气中的电磁波在渐变折射率介质中弯曲行进，音乐厅里的声波在奇形怪状的墙壁间多重反射，乃至广义相对论与粒子物理中的非线性波动方程 $\Box u + u^3 = 0$——在这些真实物理系统中，**旋转对称性彻底破缺，世上根本写不出任何类似 Kirchhoff 公式的显式解析解！**

难道一旦失去了显式球面积分公式，大自然就无法保证有限传播速度与因果律了吗？绝非如此！现代偏微分方程分析最核心的哲学转换正在于此：**摆脱对显式解公式的依赖，直接利用方程背后的诺特对称性（能量-动量局部守恒律）与洛伦兹特征锥几何，通过一个精妙绝伦的时空积分不等式锁死因果边界！**

### 局部能量-动量散度恒等式与腔体能量守恒

回到第 1 章 §1.4（诺特定理）：波动方程拉格朗日密度 $\mathcal{L} = \frac{1}{2}(\partial_t u)^2 - \frac{c^2}{2}|\nabla u|^2$ 不显含时间变量 $t$，具有时间平移不变性。其无穷小诺特对称生成元正是**时间导数乘子 $\partial_t u$**！将波动方程 $\partial_t^2 u - c^2 \Delta u = 0$ 两端同乘 $\partial_t u$，利用莱布尼茨乘积求导法则拆分空间散度项 $\partial_t u\,\Delta u = \nabla\cdot(\partial_t u\,\nabla u) - \nabla(\partial_t u)\cdot\nabla u = \nabla\cdot(\partial_t u\,\nabla u) - \frac{1}{2}\partial_t(|\nabla u|^2)$，我们在一行之内获得无耗散的**局部能量–动量守恒散度恒等式**：

$$
\partial_t \underbrace{\left( \frac{1}{2}(\partial_t u)^2 + \frac{c^2}{2}|\nabla u|^2 \right)}_{=: e(x,t)} + \nabla \cdot \underbrace{\big( -c^2 \partial_t u\,\nabla u \big)}_{=: \mathbf{S}(x,t)} = 0. \tag{7.28}
$$

**定义 7.2（局部能量密度、能流矢量与平顶截头后向光锥）**
1. 称标量场 $e(x, t) := \frac{1}{2}(\partial_t u)^2 + \frac{c^2}{2}|\nabla u|^2 \ge 0$ 为波场的**局部总能量密度**（动能密度加弹性应变势能密度），称空间向量场 $\mathbf{S}(x, t) := -c^2 \partial_t u\,\nabla u \in \mathbb{R}^n$ 为**能量通量密度矢量**（声学能流矢量，对应电磁学中的坡印廷矢量 $\mathbf{E}\times\mathbf{H}$）。于是式 $(7.28)$ 等价于 $(n+1)$ 维时空无散场方程 $\nabla_{x,t} \cdot (\mathbf{S}, e) = 0$。
2. 给定未来时空顶点 $(x_0, t_0) \in \mathbb{R}^n \times (0, \infty)$，称以 $(x_0, t_0)$ 为锥顶向过去张开的实心锥体 $\mathcal{K}(x_0, t_0) := \{ (x, t) \in \mathbb{R}^n \times [0, t_0] : |x - x_0| \le c(t_0 - t) \}$ 为**后向因果光锥（Backward Light Cone）**。任取截断时刻 $\tau \in (0, t_0)$，用水平等时面 $\{t = \tau\}$ 削去锥尖，所得几何台体称为**平顶截头后向光锥（Truncated Backward Light Cone）**：
   $$
   \mathcal{K}_\tau(x_0, t_0) := \Big\{ (x, t) \in \mathbb{R}^n \times [0, \tau] : |x - x_0| \le c(t_0 - t) \Big\}. \tag{7.29}
   $$

在对截头光锥积分之前，先看在固定柱形空间域 $\Omega \subset \mathbb{R}^n$（或全空间 $\mathbb{R}^n$）上对式 $(7.28)$ 积分的直接物理推论：

**命题 7.3（全空间与有界腔体的全局能量守恒及阻抗耗散律）** 设 $u \in C^2(\bar{\Omega} \times [0, \infty))$ 满足 $\partial_t^2 u - c^2 \Delta u = 0$，定义时刻 $t$ 的总机械能为 $E(t) := \int_\Omega \left(\frac{1}{2}(\partial_t u)^2 + \frac{c^2}{2}|\nabla u|^2\right) dx$。设 $\partial\Omega$ 光滑且单位外法向记为 $\boldsymbol{\nu}$：
1. 若 $\Omega = \mathbb{R}^n$ 且初值紧支，或 $\Omega$ 有界且满足保守边界条件——**固定边界** $u|_{\partial\Omega} = 0$（从而 $\partial_t u|_{\partial\Omega} = 0$）或**自由/刚性反射壁边界** $\nabla u \cdot \boldsymbol{\nu}|_{\partial\Omega} = 0$，则总能量永恒守恒：**$E(t) \equiv E(0)$**（$\forall t \ge 0$）。
2. 若腔壁铺设吸音多孔海绵，满足**声学阻抗耗散边界条件** $\partial_t u + \beta\,\nabla u \cdot \boldsymbol{\nu} = 0$（其中声阻尼系数 $\beta > 0$），则能量单调耗散：$\frac{d}{dt} E(t) = -\frac{c^2}{\beta}\int_{\partial\Omega} (\partial_t u)^2\,dS \le 0$。

**证明** 在 $\Omega$ 上对式 $(7.28)$ 积分并应用空间高斯散度定理：$\frac{d}{dt} E(t) = -\int_\Omega \nabla\cdot\mathbf{S}\,dx = c^2 \int_{\partial\Omega} \partial_t u (\nabla u \cdot \boldsymbol{\nu})\,dS$，代入各边界条件即证（对比第 6 章 §6.3 热方程内部处处耗散 $-\kappa\int|\nabla u|^2$，理想波动方程内部绝无耗散，唯有吸音边界才能抽走能量）。 $\blacksquare$

### 截头后向光锥上的散度定理：三行代数锁死因果铁律

现在迎来全章最辉煌的几何分析高潮：为什么信息绝不能从后向光锥 $\mathcal{K}(x_0, t_0)$ 的外部钻进锥内？因为只要我们在平顶截头光锥 $\mathcal{K}_\tau(x_0, t_0)$ 上对时空无散场 $(\mathbf{S}, e)$ 应用 $(n+1)$ 维高斯散度定理，就会惊喜地发现：**倾斜光锥侧面天然是一扇“只许能量向外逃逸、绝不许能量向内倒灌”的单向因果阀门！**

**定理 7.5（洛伦兹截头后向光锥能量不等式与有限传播速度定理）** 设 $u \in C^2(\mathbb{R}^n \times [0, T])$ 是齐次波动方程 $\partial_t^2 u - c^2 \Delta u = 0$ 的解（**无需对 $u$ 在无穷远 $|x|\to\infty$ 处的增长率作任何限制！**）。则对任意顶点 $(x_0, t_0) \in \mathbb{R}^n \times (0, T]$ 及任意中间时刻 $\tau \in (0, t_0)$，顶盖圆盘上的能量严格受控于底盘初始能量：

$$
\int_{B(x_0,\, c(t_0 - \tau))} e(x, \tau)\,dx \le \int_{B(x_0,\, c t_0)} e(x, 0)\,dx. \tag{7.30}
$$

特别地，若初值在底盘闭球上恒为零：$u(\cdot, 0) \equiv 0$ 且 $\partial_t u(\cdot, 0) \equiv 0$ 于 $B(x_0, c t_0)$ 内，则在**整个实心后向光锥 $\mathcal{K}(x_0, t_0)$ 内恒有 $u(x, t) \equiv 0$**！

**【证明几何策略】** 截头光锥 $\mathcal{K}_\tau(x_0, t_0)$ 的边界由上顶圆盘 $\mathcal{B}_\tau$、下底圆盘 $\mathcal{B}_0$ 与倾斜类光锥侧面 $\mathcal{M}_\tau$ 三块拼成。时空无散恒等式 $\nabla_{x,t}\cdot(\mathbf{S}, e) = 0$ 意味着穿过这三块边界的总净通量为零。只需算出锥侧面 $\mathcal{M}_\tau$ 的欧氏单位外法向 $\boldsymbol{\nu}_{x,t}$，将能流点积 $(\mathbf{S}, e)\cdot\boldsymbol{\nu}_{x,t}$ 配成完全平方和——其几何真身正是解沿光锥母线与球面切向的内蕴导数平方和，恒非负！

**证明** 截头光锥 $\mathcal{K}_\tau(x_0, t_0)$ 可由水平集函数 $\Phi(x, t) := |x - x_0| + ct - c t_0 \le 0$（配以 $0 \le t \le \tau$）刻画，其分片光滑边界 $\partial \mathcal{K}_\tau = \mathcal{B}_\tau \cup \mathcal{B}_0 \cup \mathcal{M}_\tau$ 在欧氏时空 $\mathbb{R}^{n+1}_{x,t}$ 中的单位外法向 $\boldsymbol{\nu}_{x,t} = (\boldsymbol{\nu}_x, \nu_t)$ 分别为：
- 在上顶盖 $\mathcal{B}_\tau = B(x_0, c(t_0 - \tau)) \times \{\tau\}$ 上，$\boldsymbol{\nu}_{x,t} = (\mathbf{0}, +1)$，外通量密度为 $(\mathbf{S}, e)\cdot(\mathbf{0}, 1) = +e(x, \tau)$；
- 在下底盘 $\mathcal{B}_0 = B(x_0, c t_0) \times \{0\}$ 上，$\boldsymbol{\nu}_{x,t} = (\mathbf{0}, -1)$，外通量密度为 $(\mathbf{S}, e)\cdot(\mathbf{0}, -1) = -e(x, 0)$；
- 在倾斜锥侧面 $\mathcal{M}_\tau = \{ (x, t) : 0 \le t \le \tau,\ |x - x_0| = c(t_0 - t) \}$ 上（因 $\tau < t_0$，故 $|x - x_0| \ge c(t_0 - \tau) > 0$，锥面处处光滑无顶点奇性！），记径向单位向量 $\boldsymbol{\omega}(x) := \frac{x - x_0}{|x - x_0|} \in S^{n-1}$，则时空梯度 $\nabla_{x,t}\Phi = (\boldsymbol{\omega}, c)$，单位外法向为：
  $$
  \boldsymbol{\nu}_{x,t} = \frac{\nabla_{x,t} \Phi}{|\nabla_{x,t} \Phi|} = \frac{1}{\sqrt{1 + c^2}}\big( \boldsymbol{\omega}(x),\ c \big). \tag{7.31}
  $$

在 $\mathcal{K}_\tau(x_0, t_0)$ 上对式 $(7.28)$ 应用 $(n+1)$ 维高斯散度定理：

$$
0 = \iint_{\mathcal{K}_\tau} \nabla_{x,t}\cdot(\mathbf{S}, e)\,dx\,dt = \int_{\mathcal{B}_\tau} e(x, \tau)\,dx - \int_{\mathcal{B}_0} e(x, 0)\,dx + \int_{\mathcal{M}_\tau} (\mathbf{S}, e) \cdot \boldsymbol{\nu}_{x,t}\,d\Sigma. \tag{7.32}
$$

我们来精算锥侧面被积通量 $(\mathbf{S}, e) \cdot \boldsymbol{\nu}_{x,t}$！将空间梯度正交分解为径向分量与球面切向分量 $\nabla u = (\boldsymbol{\omega}\cdot\nabla u)\boldsymbol{\omega} + \nabla_{\mathrm{tan}} u$（故 $|\nabla u|^2 = |\boldsymbol{\omega}\cdot\nabla u|^2 + |\nabla_{\mathrm{tan}} u|^2$），代入 $\mathbf{S} = -c^2 \partial_t u\,\nabla u$ 与 $e = \frac{1}{2}(\partial_t u)^2 + \frac{c^2}{2}|\nabla u|^2$：

$$
\begin{aligned}
(\mathbf{S}, e) \cdot \boldsymbol{\nu}_{x,t} &= \frac{1}{\sqrt{1 + c^2}} \left[ -c^2 \partial_t u\,(\boldsymbol{\omega}\cdot\nabla u) + \frac{c}{2}(\partial_t u)^2 + \frac{c^3}{2}|\nabla u|^2 \right] \\
&= \frac{c}{2\sqrt{1 + c^2}} \Big[ \big(\partial_t u - c\,\boldsymbol{\omega}\cdot\nabla u\big)^2 + c^2 |\nabla_{\mathrm{tan}} u|^2 \Big] \ge 0 !
\end{aligned} \tag{7.33}
$$

看！式 $(7.33)$ 连 Cauchy–Schwarz 不等式都不必借用，它居然分毫不差地配成了两个实平方项之和（注意沿后向光锥母线 $x(s) = x_0 + c(t_0 - s)\boldsymbol{\omega}$ 求方向导数恰好就是 $\frac{d}{ds}u(x(s), s) = \partial_t u - c\,\boldsymbol{\omega}\cdot\nabla u$，即侧面通量精确等于解在光锥超曲面上的内蕴切向能量）！将 $\int_{\mathcal{M}_\tau} (\mathbf{S}, e)\cdot\boldsymbol{\nu}_{x,t}\,d\Sigma \ge 0$ 代回式 $(7.32)$，立即证得核心不等式 $(7.30)$！

最后，若在底盘 $B(x_0, ct_0)$ 上 $u(\cdot, 0) = \partial_t u(\cdot, 0) = 0$，则底盘能量 $\int_{\mathcal{B}_0} e(x,0)\,dx = 0$。由式 $(7.30)$ 与 $e \ge 0$ 知，对一切 $\tau \in (0, t_0)$，在 $B(x_0, c(t_0 - \tau))$ 上恒有 $\partial_t u(x, \tau) = 0$ 且 $\nabla u(x, \tau) = \mathbf{0}$；再令 $\tau \to t_0^-$ 由连续性铺满整个锥体 $\mathcal{K}(x_0, t_0)$，故 $u$ 在连通锥体 $\mathcal{K}(x_0, t_0)$ 内时空梯度恒为零，结合底面 $u|_{t=0} = 0$ 得 $u \equiv 0$。 $\blacksquare$

> **【几何透视：三行推广至非均匀介质与击碎 Tychonoff 无穷远幽灵】**
> 1. **变波速非均匀介质的零成本推广**：设地震波方程为 $\partial_t^2 u - \nabla\cdot\big(c(x)^2 \nabla u\big) = 0$，其中岩石波速有上界 $0 < c(x) \le c_{\max}$。完全照搬定理 7.5，只需以**最大波速 $c_{\max}$** 张开截头光锥 $\Phi(x,t) = |x - x_0| + c_{\max}(t - t_0) \le 0$！此时锥侧面二次型化为 $\frac{1}{2\sqrt{1+c_{\max}^2}}\big[ c_{\max}(\partial_t u)^2 - 2c(x)^2 \partial_t u(\boldsymbol{\omega}\cdot\nabla u) + c_{\max} c(x)^2 |\nabla u|^2 \big]$，其判别式行列式满足 $A C - B^2 = \frac{1}{4}c(x)^2\big(c_{\max}^2 - c(x)^2\big) \ge 0$，侧面通量照样非负！无需任何解析解，瞬间锁死复杂介质的最大传播速度 $c_{\max}$！
> 2. **与热方程 Tychonoff 幽灵反例的震撼对比**：回想第 6 章 §6.4（Tychonoff 非唯一性反例），全空间热方程若不人为强加 $|u(x,t)| \le A e^{a|x|^2}$ 增长限制，无穷远处的超指数热流可以在零初值下瞬间窜入原点制造幽灵非零解！而从定理 7.5 立即得到下面的无条件唯一性推论——洛伦兹光锥本身就是一道不可逾越的绝对防火墙！

**推论 7.1（无无穷远增长限制的全局因果唯一性）** 全空间 Cauchy 问题 $\Box u = f(x, t)$，$u(x,0)=g(x)$，$\partial_t u(x,0)=h(x)$ 在整个 $C^2(\mathbb{R}^n \times [0, T])$ 函数类中至多只有一个解——哪怕候选解在 $|x| \to \infty$ 处以 $\exp(\exp(|x|^{100}))$ 的狂暴速度增长，也绝不可能破坏有限点 $(x_0, t_0)$ 处的唯一性！

![图 7.6：洛伦兹时空中的平顶截头后向光锥与因果能量单向阀门几何](./img/fig_7_6.png)

*图 7.6 平顶截头后向光锥 $\mathcal{K}_\tau(x_0, t_0)$ 上的高斯散度定理与单向因果阀门几何。能量–动量时空无散场 $(\mathbf{S}, e)$ 穿过上顶盖 $\mathcal{B}_\tau$、下底盘 $\mathcal{B}_0$ 与类光斜侧面 $\mathcal{M}_\tau$ 的净外通量之和为零；由于锥侧面与单位外法向 $\boldsymbol{\nu}_{x,t}$ 的点积恒配成内蕴切向导数的平方和 $\ge 0$，能量只能越过锥侧面向外散逸而绝无法从锥外倒灌入内，从而无需任何显式解公式便严格锁死顶盖能量 $\int_{\mathcal{B}_\tau} e \le \int_{\mathcal{B}_0} e$ 与最大传播速度 $c$。*

---

## 7.5 受迫波动、多普勒频移与超光速/超音速契伦科夫辐射锥

### 物理现场与几何发问：仰望星空的“历史拼图”与核反应堆水池里的幽蓝魅影

当我们夜晚抬头仰望猎户座与仙女座星系时，视网膜在同一瞬间接收到的星光，其实是天狼星 8.6 年前、参宿四 640 年前与仙女座星系 250 万年前发出的电磁辐射——我们的眼睛永远无法拍摄宇宙的“等时快照”，而只能沿着自身的**过去光锥表面**采集一张跨越百万年的时空斜切片！

更奇妙的是，当波源自身在介质中高速运动时：救护车迎面呼啸而来时警笛声尖锐高亢，擦肩而过的瞬间音调骤然低沉（**多普勒效应**）；而当超音速战机突破 1 马赫音障，或是核反应堆冷却水池中的高能 $\beta$ 衰变电子以超越水中光速 $c_n = c_0 / n_{\mathrm{ref}}$ 的速度穿行时，平滑的多普勒频移突然发生**几何拓扑相变**——池水深处绽放出令人敬畏的幽蓝色圆锥辉光（1934 年帕维尔·契伦科夫发现、1937 年弗兰克与塔姆用麦克斯韦推迟势完美解释，共获 1958 年诺贝尔物理学奖的**契伦科夫辐射 Cherenkov Radiation**）！这一切壮丽的物理图景，皆蕴藏在非齐次受迫波动方程的**推迟势（Retarded Potential）**积分核之中。

### Duhamel 半群叠加原理与推迟势公式

考察受外源 $f(x, t)$ 持续驱动的非齐次波动方程（由线性叠加原理，不妨设初始时刻处于零态，一般非零初值只需加上前几节的齐次解即可）：

$$
\begin{cases}
\Box u := \partial_t^2 u - c^2 \Delta u = f(x, t), & (x, t) \in \mathbb{R}^n \times (0, \infty), \\
u(x, 0) = 0, \quad \partial_t u(x, 0) = 0, & x \in \mathbb{R}^n.
\end{cases} \tag{7.34}
$$

如何把随时间连续注入的外力源密度 $f(x, t)$ 转化为我们已经掌握的齐次初值问题？法国数学物理学家杜阿梅尔（Jean-Marie Duhamel）洞察到第 6 章 §6.4 同样奏效的**冲量分解哲学**：将连续外力按历史时刻 $\tau \in [0, t]$ 切成无穷多个瞬时脉冲 $f(x, t) = \int_0^\infty f(x, \tau)\,\delta(t - \tau)\,d\tau$。在单一历史瞬间 $t = \tau$ 施加的瞬时冲量 $f(x, \tau)\delta(t - \tau)$ 来不及改变那一刻的位移（位移保持连续为零），却使速度场发生精确等于 $f(x, \tau)$ 的阶跃跳变！此后在剩余时间 $t - \tau > 0$ 内，这股脉冲完全按齐次波动方程的速度传播子 $S(t - \tau)[f(\cdot, \tau)]$ 自由演化。

**定理 7.6（Duhamel 原理与非齐次波动推迟势公式）** 设外源 $f \in C^2(\mathbb{R}^n \times [0, \infty))$，记 $S(\sigma)[h]$ 为齐次波动方程零初位移、初速度 $h$ 的解算子。则受迫初值问题 $(7.34)$ 的唯一经典解满足 **Duhamel 积分表示**：

$$
u(x, t) = \int_0^t S(t - \tau)\big[f(\cdot, \tau)\big](x)\,d\tau. \tag{7.35}
$$

将其代入 $n = 3, 1, 2$ 的显式速度传播子，分别得到截然不同的时空因果采样几何：

1. **三维推迟势公式（Retarded Potential，$n = 3$）**：
   $$
   u(x, t) = \frac{1}{4\pi c^2} \int_{B(x, ct)} \frac{f\big(y,\, t - |x - y|/c\big)}{|x - y|}\,dy. \tag{7.36}
   $$
   （若规定 $t < 0$ 时 $f(y, t) \equiv 0$，或考察自 $t = -\infty$ 永恒演化的辐射源，积分域可写为全空间 $\mathbb{R}^3$。）
2. **一维特征三角积分与二维实心后向光锥积分（$n = 1, 2$）**：
   $$
   \begin{aligned}
   u_{1\mathrm{D}}(x, t) &= \frac{1}{2c} \int_0^t \int_{x - c(t-\tau)}^{x + c(t-\tau)} f(y, \tau)\,dy\,d\tau, \\
   u_{2\mathrm{D}}(x, t) &= \frac{1}{2\pi c} \int_0^t \int_{B(x,\, c(t-\tau))} \frac{f(y, \tau)}{\sqrt{c^2(t - \tau)^2 - |x - y|^2}}\,dy\,d\tau.
   \end{aligned} \tag{7.37}
   $$

**证明** 先验证式 $(7.35)$：记 $w(x, t; \tau) := S(t - \tau)[f(\cdot, \tau)](x)$，满足 $w(x, \tau; \tau) = 0$ 与 $\partial_t w(x, \tau; \tau) = f(x, \tau)$。利用含参积分莱布尼茨求导法则对 $t$ 求导两次：
$\partial_t u(x, t) = \underbrace{w(x, t; t)}_{=0} + \int_0^t \partial_t w(x, t; \tau)\,d\tau$；再求一次导数立即弹出积分上限边界项：

$$
\partial_t^2 u(x, t) = \left.\partial_t w(x, t; \tau)\right|_{\tau = t} + \int_0^t \partial_t^2 w(x, t; \tau)\,d\tau = f(x, t) + c^2 \Delta \int_0^t w(x, t; \tau)\,d\tau = f(x, t) + c^2 \Delta u(x, t),
$$

且 $u(x,0) = \partial_t u(x,0) = 0$，由推论 7.1 即为唯一解。在 $n = 3$ 下，将定理 7.2 速度项 $S(t-\tau)[f(\cdot,\tau)](x) = \frac{1}{4\pi c^2 (t-\tau)}\int_{\partial B(x, c(t-\tau))} f(y, \tau)\,dS(y)$ 代入式 $(7.35)$，作径向距离换元 $r = c(t - \tau)$（故 $\tau = t - \frac{r}{c}$，$d\tau = -\frac{dr}{c}$，$\tau \in [0, t] \leftrightarrow r \in [0, ct]$），球壳层层堆叠恰好拼成实心球体积分 $dy = dS(y)\,dr$：

$$
u(x, t) = \int_0^{ct} \left( \frac{1}{4\pi c^2 (r/c)} \int_{\partial B(x, r)} f\Big(y, t - \frac{r}{c}\Big)\,dS(y) \right) \frac{dr}{c} = \frac{1}{4\pi c^2} \int_{B(x, ct)} \frac{f\big(y, t - |x - y|/c\big)}{|x - y|}\,dy,
$$

式 $(7.36)$ 得证！一维与二维直接代入式 $(7.9)$ 与式 $(7.26)$ 即得式 $(7.37)$。 $\blacksquare$

> **【物理洞察：从牛顿超距静电势到麦克斯韦–杰斐缅柯推迟场】**
> 凝视三维推迟势 $(7.36)$，物理学两大帝国在此无缝合拢：
> - 当外源不随时间变化 $f(y, t) \equiv f_0(y)$ 且等待波前扫过全场（$ct \to \infty$）后，推迟时间退化为常数，式 $(7.36)$ 瞬间还原为第 5 章 §5.3 泊松方程 $-\Delta u = \frac{1}{c^2}f_0$ 的**牛顿静电势** $\frac{1}{4\pi c^2}\int_{\mathbb{R}^3}\frac{f_0(y)}{|x-y|}\,dy$！
> - 在四维电磁学洛伦兹规范（参见第 1 章 §1.3）下，电磁标势与矢势满足 $\Box \varphi = \frac{c^2}{\varepsilon_0}\rho$、$\Box \mathbf{A} = \mu_0 c^2 \mathbf{J}$，代入式 $(7.36)$ 直接给出主宰一切天线辐射与天体物理的**推迟电磁势**——距离观测者 $|x-y|$ 处的电荷必须在**推迟时刻 $t_{\mathrm{ret}} := t - \frac{|x-y|}{c}$** 提前发出信号，才能以光速 $c$ 准点赶赴 $(x, t)$！而且唯独在三维空间中，式 $(7.36)$ 只对四维时空中的**三维空心过去光锥薄壳**采样；在一维与二维式 $(7.37)$ 中，积分却被迫塞满整个实心后向光锥内部！

![图 7.7：三维推迟势的时空过去光锥采样几何](./img/fig_7_7.png)

*图 7.7 三维推迟势（式 `(7.36)`）的过去光锥斜切片采样几何。在三维空间中，时刻 $t$ 抵达观测点 $x$ 的波场并非来自全空间的等时快照，而是沿着以 $(x,t)$ 为顶点的空心过去光锥薄壳 $\tau = t - |x-y|/c$ 斜向切割外源世界管 $\operatorname{supp} f(y,\tau)$：远端源元 $y_{\mathrm{far}}$ 必须在更古老的历史时刻 $t - r_2/c$ 提前辐射，方能与近端源元 $y_{\mathrm{near}}$ 在较近时刻 $t - r_1/c$ 发出的次波于同一瞬间汇聚在 $(x, t)$。*

### 运动点源大一统解析：从亚光速多普勒频移到超光速契伦科夫马赫锥

现在运用三维推迟势 $(7.36)$ 精确求解一个沿任意光滑轨迹 $\mathbf{r}_s(\tau) \in \mathbb{R}^3$（瞬时速度 $\mathbf{v}(\tau) = \dot{\mathbf{r}}_s(\tau)$）在全空间永恒运动的集中点源（将于第 10 章 §10.2 严格公理化的 Dirac $\delta$ 分布）：

$$
f(y, \tau) = q(\tau)\,\delta\big(y - \mathbf{r}_s(\tau)\big), \qquad \tau \in (-\infty, \infty). \tag{7.38}
$$

为了避开复杂的曲面几何拼凑，我们借用一维 $\delta$ 函数的优美恒等式 $f\big(y, t - \frac{|x-y|}{c}\big) = \int_{-\infty}^t f(y, \tau)\,\delta\big(\tau + \frac{|x-y|}{c} - t\big)\,d\tau$ 将推迟势 $(7.36)$ 改写为四维时空重积分，代入点源 $(7.38)$ 后**先对空间变量 $y \in \mathbb{R}^3$ 积分消去三维 $\delta\big(y - \mathbf{r}_s(\tau)\big)$**，瞬间化为一维历史时间积分：

$$
u(x, t) = \frac{1}{4\pi c^2} \int_{-\infty}^t \frac{q(\tau)}{|x - \mathbf{r}_s(\tau)|}\,\delta\Big( \underbrace{\tau + \frac{|x - \mathbf{r}_s(\tau)|}{c} - t}_{=: \Psi_{x,t}(\tau)} \Big)\,d\tau. \tag{7.39}
$$

请屏息凝视相位函数 $\Psi_{x,t}(\tau) = \tau + \frac{|\mathbf{R}(\tau)|}{c} - t$（其中推迟位移矢量 $\mathbf{R}(\tau) := x - \mathbf{r}_s(\tau)$，单位指向矢 $\widehat{\mathbf{R}}(\tau) := \frac{\mathbf{R}(\tau)}{|\mathbf{R}(\tau)|}$）：方程 $\Psi_{x,t}(\tau) = 0$ 的实根 $\tau_{\mathrm{ret}} < t$ 在几何上**精确对应点源世界线 $(\mathbf{r}_s(\tau), \tau)$ 与观测点 $(x, t)$ 后向光锥面的交点**！而根据复合 $\delta$ 函数换元法则 $\delta(\Psi(\tau)) = \sum_{\Psi(\tau_{\mathrm{ret}})=0} \frac{\delta(\tau - \tau_{\mathrm{ret}})}{|\Psi'(\tau_{\mathrm{ret}})|}$，一切物理奇观完全由导数雅可比因子 $\Psi'_{x,t}(\tau)$ 决定：

$$
\Psi'_{x,t}(\tau) = 1 + \frac{1}{c}\frac{d}{d\tau}\sqrt{|x - \mathbf{r}_s(\tau)|^2} = 1 - \frac{\mathbf{v}(\tau) \cdot \widehat{\mathbf{R}}(\tau)}{c} = 1 - \mathrm{Ma}(\tau)\cos\vartheta_{\mathrm{ret}}, \tag{7.40}
$$

其中 $\mathrm{Ma}(\tau) := \frac{|\mathbf{v}(\tau)|}{c}$ 为马赫数（或介质中的相对光速比），$\vartheta_{\mathrm{ret}}$ 为推迟时刻粒子运动方向 $\mathbf{v}(\tau_{\mathrm{ret}})$ 与辐射视线方向 $\widehat{\mathbf{R}}(\tau_{\mathrm{ret}})$ 的夹角！由此一举导出统摄亚音速/亚光速与超音速/超光速两大疆域的核心定理：

**定理 7.7（运动点源的 Liénard–Wiechert 推迟场、多普勒频移与契伦科夫辐射锥）** 设观测点 $x$ 不在点源轨迹当前位置上，则点源 $(7.38)$ 激发的三维波场精确表为全体推迟光锥交点的求和：

$$
u(x, t) = \frac{1}{4\pi c^2} \sum_{\tau_{\mathrm{ret}} < t:\ \Psi_{x,t}(\tau_{\mathrm{ret}}) = 0} \frac{q(\tau_{\mathrm{ret}})}{|\mathbf{R}(\tau_{\mathrm{ret}})|\,\Big|1 - \dfrac{\mathbf{v}(\tau_{\mathrm{ret}}) \cdot \widehat{\mathbf{R}}(\tau_{\mathrm{ret}})}{c}\Big|}. \tag{7.41}
$$

特别地，考察沿 $x_1$ 轴以恒定速度 $\mathbf{v} = (v, 0, 0)$ 匀速直线运动的点源 $\mathbf{r}_s(\tau) = (v\tau, 0, 0)$：

1. **亚光速 / 亚音速相区（$v < c$，即 $\mathrm{Ma} < 1$，类时世界线）**：
   - 因 $\left|\frac{\mathbf{v}\cdot\widehat{\mathbf{R}}}{c}\right| \le \frac{v}{c} < 1$，有 $\Psi'_{x,t}(\tau) \ge 1 - \frac{v}{c} > 0$ 严格单调递增且值域覆盖 $\mathbb{R}$，故对全空间每一点 $(x, t)$，世界线与后向光锥**有且仅有唯一横截交点 $\tau_{\mathrm{ret}}(x, t)$**，全空间波场处处光滑无激波（即电动力学著名的 **Liénard–Wiechert 势**）。
   - 若点源以固有角频率 $\omega_0$ 简谐振荡 $q(\tau) = q_0 e^{-i\omega_0 \tau}$，对隐函数恒等式 $\tau_{\mathrm{ret}}(x, t) + \frac{|\mathbf{R}(\tau_{\mathrm{ret}})|}{c} - t = 0$ 关于 $t$ 求偏导得 $\Psi'(\tau_{\mathrm{ret}})\,\partial_t \tau_{\mathrm{ret}} = 1$，故观测者接收到的瞬时角频率 $\omega_{\mathrm{obs}} := \omega_0 \partial_t \tau_{\mathrm{ret}}$ 严格服从**多普勒频移公式**：
     $$
     \omega_{\mathrm{obs}}(x, t) = \frac{\omega_0}{1 - \dfrac{v}{c}\cos\vartheta_{\mathrm{ret}}}. \tag{7.42}
     $$
     在迎面正前方（$\vartheta_{\mathrm{ret}} = 0$），波前被压缩，频率升高为 $\frac{\omega_0}{1 - v/c} > \omega_0$（**蓝移**，同时式 $(7.41)$ 分母变小产生前向聚束增亮）；在背离正后方（$\vartheta_{\mathrm{ret}} = \pi$），波前被拉稀，频率降低为 $\frac{\omega_0}{1 + v/c} < \omega_0$（**红移**）。

2. **超音速 / 介质超光速相区（$v > c$，即 $\mathrm{Ma} > 1$，类空世界线与契伦科夫锥）**：
   - 设稳态点源强度 $q(\tau) \equiv q_0$（无需自身振荡！如匀速飞行的子弹或水池中匀速穿行的电子，其中水中电磁相速度 $c = c_0 / n_{\mathrm{ref}} < v < c_0$ 丝毫不违背狭义相对论真空光速上限 $c_0$）。记随体柱坐标 $\xi_1 := x_1 - vt$，$r_\perp := \sqrt{x_2^2 + x_3^2}$。
   - 此时波场在粒子前方与锥外严格归零（**绝对静默区**），唯有在粒子后方半顶角为 $\theta_M := \arcsin(c/v)$ 的**马赫锥（Mach Cone）**内部，世界线两次刺穿后向光锥产生**两个相异的推迟发射根** $\tau_- < \tau_+ < t$，二者精确合成为显式解析锥场：
     $$
     u(x, t) = \begin{cases}
     \dfrac{q_0}{2\pi c \sqrt{c^2(x_1 - vt)^2 - (v^2 - c^2)(x_2^2 + x_3^2)}}, & \text{若 } x_1 - vt < 0 \text{ 且 } r_\perp < \dfrac{c}{\sqrt{v^2 - c^2}}|x_1 - vt|, \\[12pt]
     0, & \text{其余一切区域（静默区）},
     \end{cases} \tag{7.43}
     $$
     且相干辐射能量沿垂直于圆锥激波面的法向向外迸发，与粒子速度 $\mathbf{v}$ 的夹角 $\theta_C = \frac{\pi}{2} - \theta_M$ 满足著名的**契伦科夫辐射角公式**：
     $$
     \cos\theta_C = \frac{c}{v} = \frac{1}{\mathrm{Ma}} \quad \left(\text{在折射率 } n_{\mathrm{ref}} \text{ 介质中为 } \cos\theta_C = \frac{1}{n_{\mathrm{ref}}\beta},\ \beta = \frac{v}{c_0}\right). \tag{7.44}
     $$

**证明（超光速双根合成与二维波动降维奇迹）** 仅需推导情形 2 的核心式 $(7.43)$。令延迟时间 $s := t - \tau > 0$，则光锥相交方程 $|x - \mathbf{v}\tau|^2 = c^2(t - \tau)^2$ 在随体坐标 $\xi_1 = x_1 - vt$ 下化为关于 $s > 0$ 的一元二次方程：

$$
\Phi(s) := \frac{1}{2}\Big[ (\xi_1 + v s)^2 + r_\perp^2 - c^2 s^2 \Big] = \frac{1}{2}(v^2 - c^2)s^2 + v\xi_1 s + \frac{1}{2}(\xi_1^2 + r_\perp^2) = 0. \tag{7.45}
$$

当 $v > c$ 时，首项系数 $\frac{1}{2}(v^2 - c^2) > 0$ 且常数项 $\frac{1}{2}(\xi_1^2 + r_\perp^2) > 0$。若 $\xi_1 \ge 0$，三项全正，绝无正根 $s > 0$；若 $\xi_1 < 0$，方程存在两个正实根 $0 < s_- < s_+$ 当且仅当判别式严格为正：

$$
\Delta_{\mathrm{disc}} = v^2 \xi_1^2 - (v^2 - c^2)(\xi_1^2 + r_\perp^2) = c^2 \xi_1^2 - (v^2 - c^2) r_\perp^2 > 0 \Longleftrightarrow \frac{r_\perp}{-\xi_1} < \frac{c}{\sqrt{v^2 - c^2}} = \tan\theta_M,
$$

其中 $\sin\theta_M = \frac{c}{v}$。精算式 $(7.41)$ 在两个正根 $\tau_\pm = t - s_\pm$ 处的分母乘积：注意到 $|\mathbf{R}(\tau)| = c s$ 且 $\mathbf{v}\cdot\mathbf{R}(\tau) = v(x_1 - v\tau) = v(\xi_1 + vs)$，故

$$
|\mathbf{R}(\tau_\pm)|\,\big|\Psi'_{x,t}(\tau_\pm)\big| = c s_\pm \left| 1 - \frac{v(\xi_1 + v s_\pm)}{c^2 s_\pm} \right| = \frac{1}{c}\big| (v^2 - c^2)s_\pm + v\xi_1 \big| = \frac{1}{c}\big|\Phi'(s_\pm)\big|.
$$

而对二次多项式 $\Phi(s)$，求根公式直接给出两根处的导数模长**完全相等**：$|\Phi'(s_\pm)| = \sqrt{\Delta_{\mathrm{disc}}} = \sqrt{c^2\xi_1^2 - (v^2 - c^2)r_\perp^2}$！将两个推迟根的贡献相加（$\frac{1}{4\pi c^2}\cdot 2 \cdot \frac{c q_0}{\sqrt{\Delta_{\mathrm{disc}}}}$），分母消去因子 $2$，一字不差证得式 $(7.43)$！ $\blacksquare$

> **【几何透视：超音速锥场竟是伪装的二维波动 Poisson 基本解！】**
> 请再次端详式 $(7.43)$ 中那个熟悉的平方根分母 $\big(c^2(vt - x_1)^2 - (v^2 - c^2)r_\perp^2\big)^{-1/2}$，是不是与 §7.3 二维波动方程 Poisson 公式 $(7.26)$ 的核函数如出一辙？！这不是巧合！在随体坐标系 $(\xi_1, x_2, x_3)$ 中令行波 $u(x, t) = W(vt - x_1, x_2, x_3)$，代入三维波动算子 $\partial_t^2 - c^2\Delta$ 立得：
> $$
> (v^2 - c^2)\partial_{\tau_{\mathrm{eff}}}^2 W - c^2(\partial_{x_2}^2 + \partial_{x_3}^2) W = q_0 \delta(\tau_{\mathrm{eff}})\delta(x_2)\delta(x_3), \qquad \tau_{\mathrm{eff}} := vt - x_1 !
> $$
> 当 $v < c$ 时该定常方程是椭圆型（亚音速平滑势流，对照第 4 章 §4.2）；一旦跨过音障 $v > c$，首项变正，**空间滞后坐标 $\tau_{\mathrm{eff}} = vt - x_1$ 摇身一变成了等效时间坐标**，把三维定常运动方程精准变成了等效波速为 $c_{\mathrm{eff}} = \frac{c}{\sqrt{v^2 - c^2}} = \tan\theta_M$ 的**二维波动方程**！正因为二维波动违背强惠更斯原理，超音速战机马赫锥不仅在锥面上由于包络相切（$\Psi' = 0$，参见第 3 章 §3.5 焦散奇点）爆发出平方根倒数激波奇点，而且在整个马赫锥内部填满了非零尾迹！（而在真实可压缩大气中，锥面上的无穷大振幅会被非线性效应修正为第 14 章 §14.3 著名的锯齿状双响“N-波”音爆！）粒子物理学家更是反向利用式 $(7.44)$：在超级神冈中微子探测器与大型强子对撞机 RICH 探测器中，只要测出契伦科夫蓝光圆环的张角 $\theta_C$，就能一举反推出高能基本粒子的精确飞行速度 $v$！

![图 7.8：运动点源的波前几何相变——亚光速多普勒偏心球族 vs 超光速契伦科夫辐射马赫锥](./img/fig_7_8.png)

*图 7.8 运动点源推迟波前的几何相变：从亚光速多普勒效应到超光速契伦科夫辐射锥。$(a)$ 当 $v < c$ 时，粒子始终位于历史球面波内部，波前圆族互不相交，产生前向压缩蓝移与后向拉伸红移；$(b)$ 当粒子速度超越介质波速（$v = 1.5c$）时，粒子冲破历史波前，圆族相切包络出半顶角 $\theta_M = \arcsin(c/v)$ 的圆锥焦散激波面（相干辐射沿法向契伦科夫角 $\cos\theta_C = c/v$ 射出），锥前为绝对静默区，而锥内每一点 $P$ 同时接收到来自历史轨迹上两个不同推迟时刻 $\tau_\pm$ 的叠加信号，合成为式 `(7.43)` 的类二维波动尾迹场。*

---

## 本章小结：物理—几何—分析对照表

本章以洛伦兹因果光锥 $\mathcal{K}(x_0, t_0)$ 为大一统几何骨架，系统揭示了线性波动方程在不同空间维数、不同边界与运动外源下的全景图谱：

| 核心主题 | 物理原型与现象 | 核心几何结构 | 解析表示与分析性质 | 通往下游章节脉络 |
| :--- | :--- | :--- | :--- | :--- |
| **一维弦行波与反射** (`§7.1`) | 吉他拨弦（零尾音）vs 钢琴锤击弦（平台扩张）；固定端半波损失 vs 自由端振幅翻倍 | 特征网格 $\xi=x-ct,\ \eta=x+ct$；特征平行四边形对角和恒等式；跨边界奇偶镜像延拓 | d'Alembert 公式 $(7.9)$；无导数损失，初速积分升一阶光滑度；奇点沿特征线永恒传播 | 第 9 章驻波本征谱；第 14 章一维非线性激波特征交叉 |
| **三维与高维奇维波动** (`§7.2`) | 空气中清脆回声；体外冲击波碎石与声致发光球心聚焦 | 同心球面平均 $\mathrm{O}(n)$ 对称约化；径向脱壳映射至半无界一维弦 | Kirchhoff 公式 $(7.20)$；**聚焦导数损失** $\frac{n-1}{2}$ 阶（$C^k$ 失效，迫使引入 $H^1\times L^2$）；远场衰减 $t^{-(n-1)/2}$ | 第 11 章 Sobolev 能量空间；第 17 章非线性波 Strichartz 估计与散射 |
| **二维波动与维数之谜** (`§7.3`) | 池塘落石正向主波后紧随负凹陷尾迹；竖直长闪电滚雷轰鸣 | **Hadamard 柱面降维**：三维空心球壳与无穷长柱源交集投影为二维实心圆盘 | Poisson 公式 $(7.26)$；仅奇维 $n \ge 3$ 满足**强惠更斯原理**，偶维尾迹按 $t^{-1}$ 或 $-t^{-2}$ 幂律拖尾 | 第 8 章色散衰减 $t^{-n/2}$ 对比；第 10 章分数阶非局部傅里叶乘子 |
| **能量与光锥因果律** (`§7.4`) | 复杂非均匀地幔地震波传播上限；消声室声阻抗吸能边界 | 诺特时间平移乘子 $\partial_t u$；**平顶截头后向光锥 $\mathcal{K}_\tau$** 类光侧面切向平方和 $\ge 0$ | 能量散度律 $(7.28)$ 与截头锥不等式 $(7.30)$；无需无穷远增长界即锁死依赖域与唯一性 | 第 26 章微局部波前集 $\operatorname{WF}(u)$ 沿双特征光锥哈密顿流传播 |
| **推迟势与运动点源** (`§7.5`) | 星空跨年代光锥成像；警笛多普勒频移；核反应堆幽蓝契伦科夫辐射与战机音爆 | 过去光锥壳斜切源世界管；类时单交点 vs 类空双交点及球壳包络马赫锥焦散面 | 三维推迟势 $(7.36)$；Liénard–Wiechert 雅可比因子 $(1 - \frac{\mathbf{v}\cdot\widehat{\mathbf{R}}}{c})^{-1}$；契伦科夫角 $\cos\theta_C = c/v$ | 第 14 章 §14.3 超音速非线性 N-波音爆；第 30 章保辛蛙跳与 CFL 几何 |

---

## 精选分层习题

### 【第一梯度：物理建模与解析求解】

**习题 7.1（拨弦与击弦的能量分配及特征平行四边形重构）**
1. 设全无界均匀弦满足 $\partial_t^2 u - c^2 \partial_x^2 u = 0$，初值 $g, h \in C_c^\infty(\mathbb{R})$ 紧支于 $[-a, a]$。证明当 $t > a/c$（左右两列行波彻底分离）后，右行波与左行波各自携带的动能与弹性势能**严格相等**（动能与势能精确均分！），并给出总能量完全集中于右行波（即左行波恒为零 $G \equiv 0$）关于 $(g, h)$ 的充要条件。
2. 在第一象限 $x > 0,\ t > 0$ 考虑带非齐次移动驱动端的一维弦问题：$\partial_t^2 u - c^2 \partial_x^2 u = 0$，初值 $u(x,0)=0,\ \partial_t u(x,0)=0$，边界端受正弦摇晃 $u(0, t) = A \sin(\omega t)\ (t \ge 0)$。不借助延拓技巧，纯粹利用**引理 7.1（特征平行四边形恒等式）**或单向行波特征线追踪，求出全区域 $(x, t) \in (0, \infty)^2$ 上的精确分段表达式，并指出一阶导数弱间断沿哪条射线传播。

> **【思路提示】** (1) 将式 $(7.10)$ 的单向行波导数 $F'(\xi) = \frac{1}{2}g'(\xi) - \frac{1}{2c}h(\xi)$ 代入右行波区域的局部动能密度 $\frac{1}{2}c^2 (F')^2$ 与势能密度 $\frac{1}{2}c^2 (F')^2$，立见二者逐点相等；欲使左行波 $G'(\eta) = \frac{1}{2}g'(\eta) + \frac{1}{2c}h(\eta) \equiv 0$，当且仅当初速度精确匹配单向输运关系 $h(x) = -c g'(x)$。(2) 以第一象限对角特征线 $x = ct$ 为分界：在 $x > ct$ 区两条后向特征线均落回零初值轴故 $u \equiv 0$；在 $0 < x < ct$ 区，左后向特征线撞在纵轴点 $(0, t - x/c)$ 上，构造左顶点位于 $(0, t - x/c)$、下顶点与右顶点落在 $x > ct$ 静默区内的特征平行四边形，一行即得 $u(x, t) = A \sin\big(\omega(t - x/c)\big)\mathbf{1}_{x < ct}$。

**习题 7.2（三维球面爆炸波的N-波演化：正压强脉冲为何必然长出负压抽吸尾瓣？）**
在三维开放大气中，原点附近发生一次球对称等熵微爆炸：初始空气密度/超压增量在球内均匀压缩 $u(x, 0) = P_0 \mathbf{1}_{|x| < a}$（为避免阶跃不可微，亦可取光滑平顶球冠 $g(r) = P_0 e^{-r^2/a^2}$），初始径向速度为零 $\partial_t u(x, 0) = 0$。
1. 利用 §7.2 径向奇延拓约化 $\tilde{u}(r, t) := r u(r, t)$，写出高斯初值 $g(r) = P_0 e^{-r^2/a^2}$ 在任意 $(r, t) \in (0, \infty)^2$ 处的精确解析解 $u(r, t)$，并求球心极限 $u(0, t)$。
2. 证明一个惊人的声学普适定律：对**任意**非零紧支光滑非负超压初值 $g \in C_c^\infty(\mathbb{R}^3)$（$g \ge 0,\ g \not\equiv 0$）且 $h \equiv 0$，固定远场任意观测点 $x_0 \neq 0$，它接收到的声压时间序列 $t \mapsto u(x_0, t)$ 满足时间总积分为零：$\int_0^\infty u(x_0, t)\,dt = 0$！解释为什么三维爆炸冲击波正压前锋过后，**必定紧跟着一截低于大气压的负压稀疏抽吸区**（声学双极性 N-波）！

> **【思路提示】** (1) 令 $\psi(s) = s P_0 e^{-s^2/a^2}\ (s \in \mathbb{R})$，它天然是光滑奇函数，故 $r u(r, t) = \frac{1}{2}[\psi(r - ct) + \psi(r + ct)]$，除以 $r$ 即得精确解，令 $r\to 0^+$ 得 $u(0, t) = P_0(1 - \frac{2c^2 t^2}{a^2})e^{-c^2 t^2/a^2}$（可见在 $ct > a/\sqrt{2}$ 时球心立即反转为负压！）。(2) 直接对三维 Kirchhoff 公式第一行 $u(x_0, t) = \partial_t \big(t M_g(x_0; ct)\big)$ 从 $t = 0$ 到 $t = +\infty$ 积分！在 $t=0$ 处 $0 \cdot g(x_0) = 0$；当 $t > (|x_0| + R)/c$ 时由强惠更斯原理 $M_g(x_0; ct) = 0$，牛顿–莱布尼茨公式一行证出 $\int_0^\infty u(x_0, t)\,dt = 0$——非零函数积分为零，必有正有负！

**习题 7.3（相对论量子场论中的有质量 Klein–Gordon 方程：为什么电子物质波会破坏强惠更斯原理？）**
在三维空间 $\mathbb{R}^3$ 中，无质量光子满足达朗贝尔方程 $\Box u = 0$，而具有静质量 $m > 0$ 的相对论标量粒子满足 **Klein–Gordon 方程**（自然单位下记参数 $\mu = \frac{mc}{\hbar} > 0$）：

$$
\partial_t^2 u - c^2 \Delta u + c^2 \mu^2 u = 0, \qquad (x, t) \in \mathbb{R}^3 \times (0, \infty).
$$

利用 **Hadamard 升维/降维逆向技巧**：引入第四个虚拟空间坐标 $x_4 \in \mathbb{R}$，构造四维函数 $w(x_1, x_2, x_3, x_4, t) := \cos(\mu x_4)\,u(x_1, x_2, x_3, t)$。
1. 验证 $w$ 精确满足**四维无质量标准波动方程** $\big(\partial_t^2 - c^2(\Delta_3 + \partial_{x_4}^2)\big) w = 0$！
2. 先由五维奇维脱壳公式（命题 7.2，$n=5$）对 $x_5$ 柱面降维写出四维波动方程的速度传播核，再代入 $w$ 导出三维 Klein–Gordon 方程在 $u(\cdot,0)=0,\ \partial_t u(\cdot,0)=h(x)$ 下的精确解（含第一类零阶或一阶贝塞尔函数 $J_1$），由此从几何上解释：**为什么即使在三维空间中，一旦场获得了静质量 $\mu > 0$，强惠更斯原理便立刻失效并在光锥内部激发出振荡尾迹？**

> **【思路提示】** (1) 直接计算 $\partial_{x_4}^2 w = -\mu^2 w$ 代入即证。(2) 在四维空间中速度传播子为 $S_{4\mathrm{D}}(t)[\tilde{h}](\bar{x}) = \frac{1}{4\pi^2 c}\,\frac{1}{t}\partial_t \int_{B_4(\bar{x}, ct)} \frac{\tilde{h}(\bar{y})}{\sqrt{c^2 t^2 - |\bar{x}-\bar{y}|^2}}\,d\bar{y}$；令 $\bar{x} = (x, 0)$，$\tilde{h}(y, y_4) = \cos(\mu y_4) h(y)$，先对竖直弦段 $y_4 \in (-\sqrt{c^2 t^2 - r^2}, +\sqrt{c^2 t^2 - r^2})$（记 $R_* = \sqrt{c^2 t^2 - |x-y|^2}$）完成积分 $\int_{-R_*}^{R_*} \frac{\cos(\mu y_4)}{\sqrt{R_*^2 - y_4^2}}\,dy_4 = \pi J_0(\mu R_*)$！对 $t$ 求导时边界项给出三维光锥壳上的经典 Kirchhoff 主项 $\frac{t}{4\pi c^2 t^2}\int_{\partial B_3(x,ct)} h\,dS$，而内部 $J_0'(\mu R_*) = -J_1(\mu R_*)$ 则在**整个三维实心光锥球 $B_3(x, ct)$ 内**留下 $-\frac{\mu}{4\pi c}\int_{B_3(x,ct)} \frac{J_1(\mu\sqrt{c^2 t^2 - |x-y|^2})}{\sqrt{c^2 t^2 - |x-y|^2}} h(y)\,dy$ 振荡尾迹——质量项等价于粒子在额外维 $x_4$ 方向以波数 $\mu$ 振荡斜行，导致三维有效群速度低于光速 $c$！

---

### 【第二梯度：几何结构与先验估计证明】

**习题 7.4（阻尼电报方程的能量耗散与扩散标度奇异极限）**
考虑带摩擦阻尼的相对论热传导/有损传输线**电报方程（Telegrapher's Equation，对照第 4 章 §4.2）**：

$$
\tau_0 \partial_t^2 u + \partial_t u - \kappa \Delta u = 0, \qquad (x, t) \in \mathbb{R}^n \times (0, \infty),
$$

其中弛豫时间 $\tau_0 > 0$，扩散率 $\kappa > 0$。
1. 利用乘子 $\partial_t u$ 构造局部能量耗散恒等式，并在截头后向光锥上严格证明：对任意 $\tau_0 > 0$，该方程的扰动传播速度被严格锁死在有限值 $c(\tau_0) = \sqrt{\kappa / \tau_0}$ 以内。
2. 当微观碰撞弛豫时间 $\tau_0 \downarrow 0^+$ 时，光速上界 $c(\tau_0) = \sqrt{\kappa/\tau_0} \to +\infty$（洛伦兹光锥张角水平压扁为第 6 章的等时超平面！）。试用能量先验估计证明：固定光滑紧支初值 $u(x,0)=g(x),\ \partial_t u(x,0)=0$，解族 $u^{\tau_0}$ 在 $\tau_0 \downarrow 0^+$ 时于 $L^\infty([0, T]; L^2(\mathbb{R}^n))$ 中强收敛于标准热方程 $\partial_t v - \kappa \Delta v = 0\ (v|_{t=0}=g)$ 的解，并给出收敛阶 $O(\tau_0)$。

> **【思路提示】** (1) 两端乘 $\partial_t u$ 得 $\partial_t\big(\frac{\tau_0}{2}(\partial_t u)^2 + \frac{\kappa}{2}|\nabla u|^2\big) - \nabla\cdot(\kappa \partial_t u\nabla u) = -(\partial_t u)^2 \le 0$；与无阻尼波动方程相比，右端多出的负源项 $-(\partial_t u)^2 \le 0$ 使截头光锥体体积分变为有利符号，定理 7.5 的锥顶能量控制不等式 $(7.30)$ 照常成立！(2) 考察误差 $w := u^{\tau_0} - v$，代入验证 $w$ 满足非齐次电报方程 $\tau_0 \partial_t^2 w + \partial_t w - \kappa \Delta w = -\tau_0 \partial_t^2 v$，注意热方程光滑解满足 $\|\partial_t^2 v\|_{L^2} = \kappa^2 \|\Delta^2 g\|_{L^2}$ 一致有界，对 $w$ 用乘子 $w + \tau_0 \partial_t w$ 或直接能量积分加 Cauchy–Schwarz 不等式即可导出 $\|w(\cdot, t)\|_{L^2} \lesssim \tau_0$。

**习题 7.5（均功定理与大时间动能–势能渐近均分：膨胀乘子 $t\partial_t u + x\cdot\nabla u$ 初探）**
在三维空间 $\mathbb{R}^3$ 中，设 $u \in C^\infty(\mathbb{R}^3 \times [0, \infty))$ 是波动方程 $\partial_t^2 u - \Delta u = 0\ (c=1)$ 的紧支初值光滑解，记时刻 $t$ 的总动能 $K(t) := \frac{1}{2}\int_{\mathbb{R}^3} (\partial_t u)^2\,dx$，总势能 $P(t) := \frac{1}{2}\int_{\mathbb{R}^3} |\nabla u|^2\,dx$，已知 $K(t) + P(t) \equiv E_0$。
1. 验证拉格朗日差值积分恒等式：$\frac{d}{dt}\int_{\mathbb{R}^3} u\,\partial_t u\,dx = 2\big(K(t) - P(t)\big)$。
2. 设 $\operatorname{supp}(g, h) \subset B(0, R)$。结合强惠更斯原理（当 $t > R$ 时 $\operatorname{supp} u(\cdot, t)$ 落在球壳 $t - R \le |x| \le t + R$ 内）与径向导数控制（或直接利用 Kirchhoff 公式估值 $\|u(\cdot, t)\|_{L^2} \le C$），证明当 $t \to +\infty$ 时时间平均动能与势能严格相等；更进一步，证明对三维波动方程，当 $t > R$（内外行波在球心彻底分离）之后，**瞬时动能与瞬时势能根本不需要时间平均，而是精确恒等：$K(t) = P(t) = \frac{1}{2}E_0$（$\forall t \ge R$）**！

> **【思路提示】** 第 (1) 问分部积分 $\int u\,\partial_t^2 u\,dx = \int u\Delta u\,dx = -\int |\nabla u|^2\,dx$ 即得。第 (2) 问的“$t \ge R$ 后精确恒等”是一个令人拍案叫绝的三维几何奇迹：由一维习题 7.1，单向向外传播的行波满足动能等于势能；在三维下，利用球谐函数展开或 Radon 变换（将三维波映射为一族一维平面波 $\mathcal{R}u(s, \omega, t)$），对每个方向 $\omega \in S^2$，一维 Radon 投影满足一维波动方程且支集在 $[-R, R]$ 内，故当 $t \ge R$ 时正负行波彻底分开，Plancherel/Radon 等距公式直接推出三维全局 $K(t) \equiv P(t) = \frac{1}{2}E_0$！（试思考：在二维 $n=2$ 中由于存在尾迹，$K(t) = P(t)$ 只在 $t \to \infty$ 渐近成立而不在有限时刻精确成立！）

**习题 7.6（洛伦兹共形能量乘子 $K_0 = (c^2 t^2 + |x|^2)\partial_t + 2ct x\cdot\nabla$ 与振幅时间衰减的无公式证明）**
如果不允许使用 §7.2 的 Kirchhoff 球面公式（例如为后续第 17 章研究非线性波动方程 $\Box u + |u|^4 u = 0$ 做准备），如何仅靠**分部积分能量乘子法**证明三维解随时间衰减？设 $n = 3, c = 1$，$u$ 满足 $\partial_t^2 u - \Delta u = 0$ 且初值紧支。引入洛伦兹共形对称生成元（Morawetz 1961 共形向量场乘子）：

$$
\mathcal{M} u := (t^2 + |x|^2)\partial_t u + 2t(x \cdot \nabla u) + 2t u.
$$

1. 直接展开偏导数，验证精确散度守恒律 $\big(\partial_t^2 u - \Delta u\big)\mathcal{M}u = \partial_t Q_0(x, t) + \nabla \cdot \mathbf{Q}(x, t) = 0$，其中共形能量密度为：
   $$
   Q_0(x, t) = \frac{1}{2}(t^2 + |x|^2)\big((\partial_t u)^2 + |\nabla u|^2\big) + 2t\partial_t u\,(x\cdot\nabla u) + 2t u\,\partial_t u - u^2 + \nabla\cdot(t u^2 x - \cdots) \quad (\text{试配出使 } \int_{\mathbb{R}^3} Q_0\,dx \ge 0 \text{ 的精确守恒积分 } E_{\mathrm{conf}}(t) \equiv E_{\mathrm{conf}}(0)!).
   $$
2. 利用 Hardy 不等式 $\int_{\mathbb{R}^3} \frac{u^2}{|x|^2}\,dx \le 4\int_{\mathbb{R}^3} |\nabla u|^2\,dx$（或利用球面积分恒等式 $\int_{\mathbb{R}^3} \big(2t u\partial_t u - u^2\big)dx$ 与 $|x|\partial_r u + u$ 配方），将守恒共形能量化为非负平方和：
   $$
   E_{\mathrm{conf}}(t) = \int_{\mathbb{R}^3} \left[ \frac{1}{4}(t + r)^2 (\partial_t u + \partial_r u + \frac{u}{r})^2 + \frac{1}{4}(t - r)^2 (\partial_t u - \partial_r u - \frac{u}{r})^2 + \frac{1}{2}(t^2 + r^2)\big(|\nabla u|^2 - |\partial_r u|^2\big) \right] dx \equiv E_{\mathrm{conf}}(0),
   $$
   从而不写一行显式解，直接读出出射辐射方向导数及内部衰减率 $\|\nabla_{x,t} u\|_{L^2(B(0, t/2))} \lesssim t^{-1}$！

> **【思路提示】** 令 $v := r u$（其中 $r = |x|$），注意到径向导数满足 $\partial_r u + \frac{u}{r} = \frac{1}{r}\partial_r(r u) = \frac{1}{r}\partial_r v$，且体积元 $4\pi r^2 dr$ 恰好消去 $r^{-2}$！先把三维积分在球坐标下对 $v = r u$ 配出上式括号内的三个明显非负项，再对 $t$ 求导利用 $\partial_t^2 v - \partial_r^2 v - \frac{1}{r^2}\Delta_{S^2} v = 0$ 反推验证 $\frac{d}{dt}E_{\mathrm{conf}}(t) = 0$，计算将变得无比清爽透明！在深内部球 $r \le t/2$ 上，$(t+r)^2 \ge t^2$ 且 $(t-r)^2 \ge t^2/4$，两式相加立即锁死内部局部能量按 $O(t^{-2})$ 衰减！

---

### 【第三梯度：数值算法思想与计算探索】

**习题 7.7（冯·诺依曼傅里叶稳定性分析、CFL 因果极限与一维“魔法时间步”精确无色散奇迹）**
对一维波动方程 $\partial_t^2 u - c^2 \partial_x^2 u = 0$ 在均匀空间网格 $x_j = j\Delta x$、时间层 $t_m = m\Delta t$ 上实施二阶中心蛙跳离散，记 Courant 数为 $\lambda := \frac{c\Delta t}{\Delta x} > 0$：

$$
u_j^{m+1} - 2 u_j^m + u_j^{m-1} = \lambda^2 \big( u_{j+1}^m - 2 u_j^m + u_{j-1}^m \big).
$$

1. 代入离散平面波试探解 $u_j^m = \zeta^m e^{i k j \Delta x}$（其中无量纲波数 $\theta = k\Delta x \in [-\pi, \pi]$），求出特征增长因子二次方程 $\zeta^2 - 2\big(1 - 2\lambda^2\sin^2\frac{\theta}{2}\big)\zeta + 1 = 0$。证明：全体频率模长 $|\zeta_\pm(\theta)| = 1$（无指数爆破且无数值耗散）的**充要条件恰为 CFL 因果条件 $\lambda \le 1$**；并计算当 $\lambda = 1.05 > 1$ 时，最高频网格锯齿波 $\theta = \pi$ 每推进 20 步振幅被放大多少倍！
2. **数值色散与 $\lambda = 1$ 魔法步长**：当 $\lambda < 1$ 时，令 $\zeta_\pm = e^{\mp i \omega_{\mathrm{num}}\Delta t}$，导出数值相速度比 $\frac{c_{\mathrm{num}}(\theta)}{c} = \frac{2}{\lambda\theta}\arcsin\left(\lambda\sin\frac{\theta}{2}\right) < 1$（说明高频短波跑得比真实波速慢，会在方波边缘拖出虚假的数值振荡涟漪！）；反之证明当精确取**临界步长 $\lambda = 1$** 时，$c_{\mathrm{num}}(\theta) \equiv c$ 对一切波数恒成立，并从**引理 7.1（特征平行四边形恒等式）**给出两行几何解释！

> **【思路提示】** (1) 二次方程两根之积为 $1$，故 $|\zeta_+|=|\zeta_-|=1$ 当且仅当判别式 $\le 0$，即 $|1 - 2\lambda^2\sin^2\frac{\theta}{2}| \le 1$ 对一切 $\theta$ 成立，最苛刻点在 $\theta = \pi$（$\sin^2\frac{\pi}{2}=1$），要求 $1 - 2\lambda^2 \ge -1 \iff \lambda \le 1$！当 $\lambda = 1.05$ 时，$1 - 2(1.05)^2 = -1.205$，负实根 $|\zeta_-| \approx 1.205 + \sqrt{1.205^2 - 1} \approx 1.878$，仅 20 步就放大 $1.878^{20} \approx 2.9 \times 10^5$ 倍！(2) 当 $\lambda = 1$ 时，离散格式退化为 $u_j^{m+1} + u_j^{m-1} = u_{j+1}^m + u_{j-1}^m$——四个网格节点刚好构成斜率为 $\pm 1/c$ 的**精确特征菱形**，差分方程与连续 PDE 的特征平行四边形恒等式 $(7.7)$ 百分之百重合，截断误差恒等于零！

**习题 7.8（计算探索：复现二维平面摩尔斯电码混响灾难与三维高保真通信对比实验）**
基于 `§7.3` 计算实验室给出的 `simulate_radial_wave` 框架，改写为受原点声源驱动的非齐次径向求解器 $\partial_t^2 u - c^2\Delta_r u = S(t)\,w_\varepsilon(r)$（其中 $w_\varepsilon(r) = (\pi\varepsilon^2)^{-n/2} e^{-r^2/\varepsilon^2}$ 模拟原点微型扬声器，$c = 1.0,\ \varepsilon = 0.08$）。
1. 令声源依次发射代表摩尔斯电码字母 **"S"（三短点 `· · ·`）** 的三串分离高斯调制声波包：$S(t) = \sum_{m=1}^3 \exp\big(-((t - t_m)/\tau_p)^2\big)\sin(\omega_0 t)$，取 $t_1 = 0.6,\ t_2 = 1.4,\ t_3 = 2.2$，$\tau_p = 0.15$，载波频率 $\omega_0 = 25.0$。
2. 在二维（`dim=2`）与三维（`dim=3`）下分别记录距离 $r_0 = 2.0$ 处接收器的声波信号（或考察无载波纯正脉冲包络 $S_+(t) = \sum_{m=1}^3 \exp\big(-((t - t_m)/\tau_p)^2\big)$ 以观察基带直流偏移尾迹），定量计算两脉冲间隙中点时刻 $t_{\mathrm{gap}} = r_0/c + 1.0$ 处的残余尾迹信噪比（SNR），讨论在二维世界中为什么低频基带脉冲比高频交流调制波遭受更严重的尾迹拖尾干扰。

> **【思路提示】** 在时间推进步 `u_next = 2*u_curr - u_prev + (c*dt)**2 * radial_laplacian(u_curr) + (dt**2) * S(t_now) * w_eps` 中直接注入源项即可。观察无载波基带正脉冲 $S_+(t) > 0$：由二维推迟势式 $(7.37)$，由于被积函数恒正，每个脉冲留下的 $O(t^{-1})$ 正尾迹在后续脉冲间隙中不断线性累加抬高基线；而乘以高频交变载波 $\sin(\omega_0 t)$ 后，二维尾迹积分 $\int (c^2(t-\tau)^2 - r_0^2)^{-1/2} \sin(\omega_0\tau)\,d\tau$ 因正负快速相消使远期尾迹从 $O(t^{-1})$ 改善为更高阶衰减，但紧贴脉冲后缘的平方根奇点邻域仍存在不可消除的相位畸变与混响尾巴，而在三维 `dim=3` 中无论基带还是高频载波，间隙处残差均严格落回零线！
