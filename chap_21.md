# 第 21 章：自由边界问题——障碍弹性膜、冰水相变与 Caffarelli 吹胀几何

> **本章导读**：在前二十章的漫长旅途中，无论偏微分方程本身多么桀骜不驯——是第 14 章可压缩欧拉气体中横冲直撞的激波，还是第 20 章三维 Navier–Stokes 湍流里狂暴拉伸的涡管——方程所栖居的物理舞台 $\Omega \subset \mathbb{R}^n$ 始终是一块事先划定、边界已知的固定疆域。本章作为第五卷“自然界的宏观形态发生学”的压轴篇章，将带你踏入一类充满几何魔力的全新非线性宇宙：**自由边界问题（Free Boundary Problems）**。在这里，每个子区域内部的控制方程往往温和得令人惊讶——不过是最古典的拉普拉斯方程 $-\Delta u = 0$ 或线性热传导方程 $\partial_t T = \kappa \Delta T$；然而，**决定方程在哪里生效、在哪里失效的区域边界 $\Gamma$ 本身，却是一个与场量紧密耦合、事先完全未知的几何流形**！
>
> “线性算子 + 未知定义域 = 高度非线性的几何耦合”——这一看似悖论的组合催生了自然界与人类社会中最迷人的形态演化：绷紧在凹凸鹅卵石上方的弹性橡皮膜在何处悄然切离石面？北极冰川在暖流冲刷下以怎样的速度吞吐相变潜热向内消融？两块平行玻璃板间注入稀薄清水驱替粘稠原油时，为何原本光滑的圆形界面会突然失稳炸裂成绚丽的树枝状分形（Saffman–Taylor 粘性指进）？华尔街交易员手中的美式看跌期权又该在股价跌破哪条神秘曲线时果断提前行权？在本章后半程，我们将直面自由边界理论最深刻的两个分析灵魂之问：**解本身究竟能有多光滑？未知的自由边界又是否光滑？** 我们将亲眼见证障碍问题的解如何因曲率阶跃被永久钉死在 **$C^{1,1}$ 最优正则性天花板**之下，并追随 2023 年阿贝尔奖得主 Luis Caffarelli 出神入化的几何直觉，架起**二次吹胀（Quadratic Blow-up）放大镜**与 **Weiss / Almgren 单调频率泛函**，在无穷小尺度上将自由边界精确解剖为光滑实解析的半空间楔形与薄如蝉翼的奇异尖刺分层流形。

---

## 21.1 弹性膜与刚性障碍物：变分不等式、互补条件与美式期权对偶

### 21.1.1 物理现场与几何发问：当弹性薄膜撞上不可穿透的鹅卵石

设想在水平面上固定着一个刚性金属丝边框 $\partial\Omega$（其中 $\Omega \subset \mathbb{R}^n$ 为有界光滑开集，物理薄膜对应 $n=2$），边框高度指定为光滑函数 $g : \partial\Omega \to \mathbb{R}$。我们在金属框上绷紧一张均匀各向同性的弹性橡皮膜，用标量场 $u(x)$ 表示薄膜在点 $x \in \Omega$ 处的竖直挠度高度，并允许其承受分布向上的外力载荷 $f(x)$（例如重力场对应常负值 $f(x) = -\rho g_0$）。在小挠度线性近似下（对比第 22 章 §22.1 完整面积泛函 $\int_\Omega \sqrt{1+|\nabla u|^2}\,dx$ 的泰勒二阶展开），若下方空无一物，第 12 章 §12.1 的 Dirichlet 变分原理告诉我们：薄膜平衡态唯一极小化总势能泛函
$$\mathcal{E}(v) := \frac{1}{2}\int_\Omega |\nabla v(x)|^2\,dx - \int_\Omega f(x)v(x)\,dx,$$
其欧拉-拉格朗日方程正是全区域上的经典线性泊松方程 $-\Delta u = f$。

现在，我们在薄膜下方放置一块凸凹不平的**刚性不可穿透障碍物（Rigid Obstacle）**——例如一颗打磨光滑的鹅卵石，其上表面高度由已知函数 $\psi : \bar{\Omega} \to \mathbb{R}$ 给出。为使金属框边缘不与石头发生硬碰撞干涉，自然要求在边界上薄膜高于障碍物，即 $\psi(x) < g(x)$ 对一切 $x \in \partial\Omega$ 成立（若经过线性边值延拓扣除背景场，常可简化为齐次边界 $g \equiv 0$ 且 $\psi|_{\partial\Omega} < 0$）。由于刚性石头绝不允许橡皮膜向下刺穿自身，薄膜的所有物理容许构型都被单侧几何约束 $v(x) \ge \psi(x)$ 死死卡住！

一旦松手让橡皮膜自由弛豫到最低能量平衡态 $u(x)$，物理空间 $\Omega$ 立即自发分裂为两个截然不同的力学世界：
1. **接触集（Contact Set / Coincidence Set）** $\Lambda(u) := \{x \in \Omega : u(x) = \psi(x)\}$：在这里，薄膜紧紧贴合在鹅卵石背脊上，几何形状完全被石头表面 $\psi(x)$ 接管，石头向上托举薄膜提供正支撑压力；
2. **非接触集（Non-Contact Set）** $\Omega_+(u) := \{x \in \Omega : u(x) > \psi(x)\}$：在这里，薄膜悬空绷紧，完全感知不到下方石头的存在，内部张力与外力自由平衡；
3. **自由边界（Free Boundary）** $\Gamma(u) := \partial\Omega_+(u) \cap \Omega$：横亘在贴合区与悬空区之间的那条未知分界超曲面（在二维薄膜中是一条闭合或多连通平面曲线）。

这便引出了著名的**经典障碍问题（Classical Obstacle Problem）**的核心矛盾：在悬空区 $\Omega_+(u)$ 内，方程明明只是线性的 $-\Delta u = f$；但 $\Omega_+(u)$ 长成什么形状却取决于解 $u$ 本身何处撞上 $\psi$！由于两个满足 $u_1 \ge \psi$ 与 $u_2 \ge \psi$ 的解相加后满足 $u_1 + u_2 \ge 2\psi$，线性叠加原理瞬间土崩瓦解。我们该用怎样的数学语言，在不预先猜测自由边界 $\Gamma(u)$ 位置的前提下，一举锁死平衡态 $u$ 的存在性与唯一性？

### 21.1.2 闭凸集投影几何与椭圆变分不等式

破局的钥匙，在于跳出物理空间对分界线 $\Gamma(u)$ 的局部纠缠，直接升维到第 11 章建立的无穷维 Sobolev 能量空间 $H^1(\Omega)$ 中审视容许构型集的整体几何形状。

在无障碍泊松问题中，容许集 $g + H_0^1(\Omega)$ 是一个平坦的**仿射子空间**——站在极小点 $u$ 处，你可以朝任意测试方向 $\varphi \in H_0^1(\Omega)$ 既向前迈步（$u + \varepsilon\varphi$）又向后倒退（$u - \varepsilon\varphi$），迫使能量泛函的一阶方向导数双向归零 $\delta\mathcal{E}(u)[\varphi] = 0$。而在障碍问题中，容许构型集变为：
$$\mathcal{K} := \Big\{ v \in H^1(\Omega) : v - g \in H_0^1(\Omega),\ v(x) \ge \psi(x) \text{ a.e. } x \in \Omega \Big\}.$$
请注意 $\mathcal{K}$ 的几何身份：它不再是线性子空间，但它是 $H^1(\Omega)$ 中的一个**非空闭凸集（Closed Convex Set）**！
- **凸性（Convexity）**：任取两个不穿透石头的薄膜构型 $v_1, v_2 \in \mathcal{K}$ 及权重 $t \in [0, 1]$，凸组合 $(1-t)v_1 + t v_2 \ge (1-t)\psi + t\psi = \psi$ 依然处处高于石头，且边界保持为 $g$；
- **闭性（Closedness）**：若一列构型 $\{v_k\} \subset \mathcal{K}$ 在 $H^1(\Omega)$ 范数下强收敛于 $v$，由第 11 章 $L^2$ 收敛蕴含子列几乎处处逐点收敛的性质，不等式 $v_k(x) \ge \psi(x)$ a.e. 在极限下原封不动遗传给 $v(x) \ge \psi(x)$ a.e.；再结合第 12 章 §12.1 的 Mazur 引理，强闭凸集在弱拓扑下同样是**弱序列闭**的！

站在真实极小能量点 $u \in \mathcal{K}$ 处，虽然任意正负双向扰动可能一头撞进石头内部（违背容许性），但凸性赋予了我们一条畅通无阻的**单侧弦路径**：对任意给定的目标竞争构型 $v \in \mathcal{K}$ 及单侧步长 $t \in [0, 1]$，插值路径
$$u_t := (1 - t)u + t v = u + t(v - u)$$
全程留在闭凸集 $\mathcal{K}$ 内部！既然 $u = u_0$ 是 $\mathcal{E}$ 在 $\mathcal{K}$ 上的极小点，单变量光滑抛物线函数 $e(t) := \mathcal{E}(u + t(v - u))$ 在左端点 $t = 0$ 处的**右导数绝不可能为负**（否则沿弦向 $v$ 走一小步能量还能更低！）。直接展开计算该右导数：
$$0 \le \left.\frac{d}{dt}\right|_{t=0^+} \left[ \frac{1}{2}\int_\Omega |\nabla u + t\nabla(v - u)|^2\,dx - \int_\Omega f\big(u + t(v - u)\big)\,dx \right],$$
立即水落石出地生长出统治自由边界力学的核心方程——**椭圆变分不等式（Elliptic Variational Inequality）**：

$$\int_\Omega \nabla u \cdot \nabla(v - u)\,dx \ge \int_\Omega f(v - u)\,dx, \qquad \forall v \in \mathcal{K}. \tag{21.1}$$

> **【几何透视：无穷维空间中的钝角正交投影】**
> 让我们把外力设为 $f \equiv 0$、边界接地 $g \equiv 0$，并在 $H_0^1(\Omega)$ 上赋予纯梯度内积 $\langle w_1, w_2\rangle_{\dot{H}^1} := \int_\Omega \nabla w_1 \cdot \nabla w_2\,dx$（由第 11 章 §11.4 的 Poincaré 不等式，这正是 $H_0^1(\Omega)$ 上的完备 Hilbert 内积！）。此时极小化弹性膜能量
> $$u = \operatorname*{arg\,min}_{v \in \mathcal{K}} \frac{1}{2}\|v - 0\|_{\dot{H}^1}^2 \tag{21.2}$$
> 在几何上一字不差就是：**在无穷维欧氏几何空间 $(H_0^1(\Omega), \|\cdot\|_{\dot{H}^1})$ 中，寻找闭凸障碍体 $\mathcal{K}$ 上距离坐标原点 $0$（完全松弛的平坦零膜）最近的唯一投影点 $u = P_{\mathcal{K}}(0)$！**
> 而变分不等式 $(21.1)$ 改写为内积语言恰为：
> $$\langle 0 - u,\, v - u \rangle_{\dot{H}^1} \le 0, \qquad \forall v \in \mathcal{K}.$$
> 这正是中学立体几何再熟悉不过的**凸集最近投影钝角判据**：从投影落脚点 $u$ 指向外部源点 $0$ 的法向视线向量 $(0 - u)$，必须与从 $u$ 射向凸集内部任意一点 $v$ 的弦向量 $(v - u)$ 夹成**直角或钝角**！一旦出现锐角，沿该弦往凸集里微移一点就能离原点更近。全部看似神秘的非线性自由边界耦合，在能量空间里竟然还原成了如此纯粹的一记正交投影！

![图 21.1：Hilbert 空间闭凸集钝角投影与物理空间弹性膜包裹鹅卵石对照图](./img/fig_21_1.png)

*图 21.1 障碍问题的无穷维凸投影几何与三维物理互补图景。*(a) 在赋予 Dirichlet 内积的 Hilbert 空间 $H_0^1(\Omega)$ 中，极小化弹性膜势能等价于从自由松弛态 $0$ 向闭凸容许集 $\mathcal{K}$ 作最近点正交投影 $u = P_{\mathcal{K}}(0)$，钝角条件 $\langle 0 - u, v - u\rangle_{\dot{H}^1} \le 0$ 直接生成椭圆变分不等式 $(21.1)$。(b) 三维空间中弹性橡皮膜 $z = u(x)$ 仅贴合于鹅卵石向上凸起的正曲率山峰 $\Lambda(u)$（承受向上正支撑压力 $\mu = -\Delta\psi \ge 0$），在凹谷处自动凌空架桥跨过，并以光滑相切姿态沿未知自由边界 $\Gamma(u)$ 脱离石面。

下面我们将这一几何图像严格化为现代偏微分方程的基础定理。

**定义 21.1（障碍问题的变分弱解与自由边界划分）**
设 $\Omega \subset \mathbb{R}^n$ 为有界开集，$f \in H^{-1}(\Omega)$（特别地可取 $f \in L^2(\Omega)$），边值 $g \in H^1(\Omega)$，障碍函数 $\psi \in H^1(\Omega)$ 满足迹意义下 $(\psi - g)_+ \in H_0^1(\Omega)$（保证容许集 $\mathcal{K} := \{v \in H^1(\Omega) : v - g \in H_0^1(\Omega),\ v \ge \psi \text{ a.e.}\}$ 非空，例如当 $v = g + (\psi - g)_+ = \max(g, \psi) \in \mathcal{K}$）。若函数 $u \in \mathcal{K}$ 对一切 $v \in \mathcal{K}$ 满足变分不等式 $(21.1)$（其中右端一般情形写作对偶配对 $\langle f, v - u\rangle_{H^{-1}, H_0^1}$），则称 $u$ 为障碍问题的**变分弱解**。当 $u$ 与 $\psi$ 均为 $\Omega$ 内的连续函数时，定义开集 $\Omega_+(u) := \{x \in \Omega : u(x) > \psi(x)\}$ 为**非接触集**，相对闭集 $\Lambda(u) := \{x \in \Omega : u(x) = \psi(x)\}$ 为**接触集**，而 $\Gamma(u) := \partial\Omega_+(u) \cap \Omega$ 称为**自由边界**。

**定理 21.1（Lions–Stampacchia 闭凸集变分不等式适定性与 Perron 上调和包络刻画）**
在定义 21.1 的假设下：
1. **存在唯一性与等价极小性**：变分不等式 $(21.1)$ 存在**唯一**的弱解 $u \in \mathcal{K}$，且 $u$ 恰为严格凸能量泛函 $\mathcal{E}(v) = \frac{1}{2}\int_\Omega |\nabla v|^2\,dx - \langle f, v - g\rangle$ 在闭凸集 $\mathcal{K}$ 上的唯一全局极小点。
2. **单调比较原理与 $L^\infty$ 稳定性**：若 $(\psi_1, g_1, f_1)$ 与 $(\psi_2, g_2, f_2)$ 满足 $\psi_1 \le \psi_2$ a.e. 于 $\Omega$，$g_1 \le g_2$ 于 $\partial\Omega$（即 $(g_1 - g_2)_+ \in H_0^1(\Omega)$），且 $f_1 \le f_2$（在 $H^{-1}(\Omega)$ 正锥意义下，即对一切非负 $\varphi \in H_0^1(\Omega)$ 有 $\langle f_1 - f_2, \varphi\rangle \le 0$），则对应弱解必满足 $u_1 \le u_2$ a.e. 于 $\Omega$。进一步，当 $f_1 = f_2, g_1 = g_2$ 且 $\psi_1 - \psi_2 \in L^\infty(\Omega)$ 时，成立非扩张 $L^\infty$ 收缩界：
   $$\|u_1 - u_2\|_{L^\infty(\Omega)} \le \|\psi_1 - \psi_2\|_{L^\infty(\Omega)}.$$
3. **最小上调和包络（Perron 刻画）**：当 $f = 0$ 时，障碍解 $u$ 恰好是一切“高于障碍 $\psi$ 且边界高于 $g$ 的弱上调和函数（Weakly Superharmonic Functions）”的逐点最小下包络：
   $$u(x) = \inf\Big\{ w \in H^1(\Omega) : -\Delta w \ge 0 \text{ in } \mathcal{D}'(\Omega),\ w \ge \psi \text{ a.e. in } \Omega,\ w \ge g \text{ on } \partial\Omega \Big\}.$$

**【证明几何策略 / 标度直觉】**
本定理的三条结论分别揭示了障碍问题的三重几何面孔：（1）存在唯一性无需假设双线性型对称（一般非对称椭圆算子如带漂移风场的对流扩散障碍问题可由 Lions–Stampacchia 不动点压缩定理证明），在当前对称弹性膜情形下，直接借助第 12 章 Riesz 表示把线性载荷项吸收进内积中心，再用 Hilbert 空间**平行四边形恒等式**即可三行锁定唯一投影点；（2）比较原理利用了 Sobolev 空间对格运算 $\max(u_1, u_2)$ 与 $\min(u_1, u_2)$ 的封闭性（第 11 章 §11.1 截断链式法则 $\nabla v_+ = \mathbf{1}_{\{v>0\}}\nabla v$），将两膜交叉超出的鼓包削平互换作为合法的凸集测试探针；（3）最小上调和包络则赋予了橡皮膜最直观的物理建造法——拿无数张只允许向下凹弯（$-\Delta w \ge 0$）的天花板从上方压向鹅卵石，压到最低贴紧石面与边框的那一层极限包络就是真实弹性膜！若去掉 $\mathcal{K}$ 的凸性（例如改为要求 $|v| \ge 1$ 这种挖空球双连通非凸约束），一维弦从 $-1$ 连到 $-1$ 还是绕到 $+1$ 就会立刻打破唯一性。

**证明**：
**第一步（化归投影与存在唯一性）**：令 $\tilde{v} = v - g \in H_0^1(\Omega)$，并将有界线性泛函 $\tilde{\varphi} \mapsto \langle f, \tilde{\varphi}\rangle - \int_\Omega \nabla g \cdot \nabla\tilde{\varphi}\,dx$ 由 $H_0^1(\Omega)$ 上的 Riesz 表示定理唯一表示为某个自由无障碍平衡态 $\tilde{u}_{\text{free}} \in H_0^1(\Omega)$ 的内积 $\langle \tilde{u}_{\text{free}}, \tilde{\varphi}\rangle_{\dot{H}^1}$。记自由解 $u_{\text{free}} := g + \tilde{u}_{\text{free}}$（即无石头时的泊松弱解 $-\Delta u_{\text{free}} = f,\ u_{\text{free}}|_{\partial\Omega} = g$），配方可知对一切 $v \in \mathcal{K}$，能量泛函与自由解的距离平方仅差一个常数：
$$\mathcal{E}(v) = \frac{1}{2}\|v - u_{\text{free}}\|_{\dot{H}^1}^2 + C(f,g),$$
其中半范 $\|w\|_{\dot{H}^1} := \|\nabla w\|_{L^2(\Omega)}$ 在相差边界固定的差值 $v - u_{\text{free}} \in H_0^1(\Omega)$ 上为严格 Hilbert 范数。设 $d := \inf_{v \in \mathcal{K}} \|v - u_{\text{free}}\|_{\dot{H}^1} \ge 0$，取极小化序列 $\{v_k\} \subset \mathcal{K}$ 使 $\|v_k - u_{\text{free}}\|_{\dot{H}^1} \to d$。对 $v_k - u_{\text{free}}$ 与 $v_m - u_{\text{free}}$ 应用 Hilbert 空间**平行四边形法则**，并利用中点 $\frac{1}{2}(v_k + v_m) \in \mathcal{K}$（凸性！）必有 $\left\|\frac{v_k + v_m}{2} - u_{\text{free}}\right\|_{\dot{H}^1}^2 \ge d^2$：
$$\begin{aligned}
\|v_k - v_m\|_{\dot{H}^1}^2 &= 2\|v_k - u_{\text{free}}\|_{\dot{H}^1}^2 + 2\|v_m - u_{\text{free}}\|_{\dot{H}^1}^2 - 4\left\|\frac{v_k + v_m}{2} - u_{\text{free}}\right\|_{\dot{H}^1}^2 \\
&\le 2\|v_k - u_{\text{free}}\|_{\dot{H}^1}^2 + 2\|v_m - u_{\text{free}}\|_{\dot{H}^1}^2 - 4d^2 \xrightarrow{k,m \to \infty} 0.
\end{aligned}$$
故 $\{v_k\}$ 为 $H^1(\Omega)$ 中的强 Cauchy 列！由 $\mathcal{K}$ 的闭性，极限 $u = \lim_{k\to\infty} v_k \in \mathcal{K}$ 取得最小能量。若另有 $u_* \in \mathcal{K}$ 满足 $(21.1)$，将 $v = u_*$ 代入 $u$ 的不等式，将 $v = u$ 代入 $u_*$ 的不等式，两式相加即得 $-\|\nabla(u - u_*)\|_{L^2(\Omega)}^2 \ge 0$，结合 $u - u_* \in H_0^1(\Omega)$ 及 Poincaré 不等式立得 $u = u_*$ a.e.。反之，对任意 $v \in \mathcal{K}$，由展开恒等式 $\mathcal{E}(v) - \mathcal{E}(u) = \int_\Omega \nabla u \cdot \nabla(v - u)\,dx - \langle f, v - u\rangle + \frac{1}{2}\|\nabla(v - u)\|_{L^2}^2$ 可见 $(21.1)$ 与全局极小性完全等价。

**第二步（单调比较原理与 $L^\infty$ 非扩张界）**：记 $\zeta := (u_1 - u_2)_+ = \max(u_1 - u_2, 0)$。由 $(g_1 - g_2)_+ \in H_0^1(\Omega)$ 的边界假设可知 $\zeta \in H_0^1(\Omega)$ 且 $\zeta \ge 0$。构造两个精巧的测试构型：
- 对第一个障碍问题测试 $v_1 := u_1 - \zeta = \min(u_1, u_2)$：在 $\{u_1 \le u_2\}$ 上 $v_1 = u_1 \ge \psi_1$，在 $\{u_1 > u_2\}$ 上 $v_1 = u_2 \ge \psi_2 \ge \psi_1$，故 $v_1 \in \mathcal{K}_1$！代入 $u_1$ 的变分不等式 $(21.1)$（注意 $v_1 - u_1 = -\zeta$）得：
  $$-\int_\Omega \nabla u_1 \cdot \nabla\zeta\,dx \ge -\langle f_1, \zeta\rangle.$$
- 对第二个障碍问题测试 $v_2 := u_2 + \zeta = \max(u_1, u_2)$：显然 $v_2 \ge u_2 \ge \psi_2$，故 $v_2 \in \mathcal{K}_2$！代入 $u_2$ 的变分不等式（注意 $v_2 - u_2 = +\zeta$）得：
  $$\int_\Omega \nabla u_2 \cdot \nabla\zeta\,dx \ge \langle f_2, \zeta\rangle.$$
两式相加并利用 $f_1 \le f_2$ 及 $\zeta \ge 0$，立即得到：
$$-\int_\Omega |\nabla\zeta|^2\,dx = \int_\Omega \nabla(u_2 - u_1)\cdot\nabla\zeta\,dx \ge \langle f_2 - f_1, \zeta\rangle \ge 0 \implies \|\nabla\zeta\|_{L^2(\Omega)} = 0.$$
因 $\zeta \in H_0^1(\Omega)$，故 $\zeta = (u_1 - u_2)_+ = 0$ a.e.，即 $u_1 \le u_2$ a.e.！进一步，当 $f_1 = f_2, g_1 = g_2$ 时，记常数 $M := \|\psi_1 - \psi_2\|_{L^\infty(\Omega)}$，注意平移函数 $u_2 + M$ 恰好是对应于抬高障碍 $\psi_2 + M \ge \psi_1$、抬高边值 $g_2 + M \ge g_1$ 及相同外力 $f_2 = f_1$ 的障碍问题弱解！应用刚证出的比较原理立得 $u_1 \le u_2 + M$；交换下标同理得 $u_2 \le u_1 + M$，从而 $\|u_1 - u_2\|_{L^\infty(\Omega)} \le \|\psi_1 - \psi_2\|_{L^\infty(\Omega)}$。

**第三步（最小上调和包络）**：设 $f = 0$。对任意非负测试函数 $\varphi \in C_c^\infty(\Omega)\ (\varphi \ge 0)$，由于 $u + \varphi \ge u \ge \psi$ 属于 $\mathcal{K}$，代入 $(21.1)$ 立即得出 $\int_\Omega \nabla u \cdot \nabla\varphi\,dx \ge 0$，即 $-\Delta u \ge 0$ 在 $\mathcal{D}'(\Omega)$ 中成立，故 $u$ 本身就是一员合格的竞争上调和函数！反之，任取满足 $-\Delta w \ge 0$、$w \ge \psi$ 且边界 $w \ge g$ 的竞争函数 $w \in H^1(\Omega)$，则 $w$ 本身可以看作以自身为障碍（$\tilde{\psi} = w \ge \psi$）和边值（$\tilde{g} = w \ge g$）的平凡障碍解；在 $(21.1)$ 中直接仿照第二步取 $\zeta = (u - w)_+ \in H_0^1(\Omega) \ge 0$，将 $v = u - \zeta \in \mathcal{K}$ 代入 $u$ 的不等式并与弱上调和不等式 $\int_\Omega \nabla w \cdot \nabla\zeta\,dx \ge 0$ 相减，同样给出 $\|\nabla(u - w)_+\|_{L^2}^2 \le 0 \implies u \le w$ a.e.。证毕。 $\blacksquare$

### 21.1.3 欧拉-拉格朗日互补三联律与支撑反力测度

现在让我们揭开变分不等式 $(21.1)$ 在物理空间每一点处隐藏的局部偏微分方程真容。在定理 21.1 第三步中我们已经看到，哪怕在事先完全不知道自由边界在哪里的情况下，向容许集单向注入任意非负光滑鼓包 $\varphi \in C_c^\infty(\Omega), \varphi \ge 0$（令 $v = u + \varphi \in \mathcal{K}$），变分不等式 $(21.1)$ 总会给出：
$$\langle -\Delta u - f,\, \varphi \rangle_{\mathcal{D}', \mathcal{D}} = \int_\Omega \nabla u \cdot \nabla\varphi\,dx - \int_\Omega f\varphi\,dx \ge 0, \qquad \forall \varphi \in C_c^\infty(\Omega),\ \varphi \ge 0.$$
根据第 10 章广义函数理论中经典的 **Riesz–Schwartz 正分布表现定理**，任何在非负紧支光滑函数上恒取非负值的广义函数，绝不会是振荡奇异的高阶偶极子，而**必然唯一表现为一个正 Radon 测度（Positive Radon Measure）** $\mu \ge 0$：
$$\mu := -\Delta u - f \ge 0 \quad \text{in } \mathcal{M}_+(\Omega).$$
这一定理具有无可替代的物理通透感：**测度 $\mu$ 就是下方刚性鹅卵石对橡皮膜施加的向上分布支撑反力（Contact Reaction Force）！** 因为石头与橡皮膜之间没有涂抹胶水，石头只能向上托举薄膜（$\mu \ge 0$），绝不可能向下拉拽薄膜（$\mu < 0$ 被单侧变分彻底禁止！）。

那么，当薄膜离开石头悬空绷紧时，支撑反力测度 $\mu$ 会发生什么？设 $u$ 与 $\psi$ 均连续（第 13 章 De Giorgi–Nash–Moser 理论或 `§21.3` 正则性在温和假设下自动保证连续性），考察开集——**非接触区 $\Omega_+(u) = \{x \in \Omega : u(x) > \psi(x)\}$**。任取紧支于悬空区内部的光滑探针 $\varphi \in C_c^\infty(\Omega_+(u))$（此刻不再限制 $\varphi$ 的正负号！）。由于紧集 $\operatorname{supp}\varphi \subset \Omega_+(u)$ 上连续正函数 $u - \psi$ 有严格正最小值 $\delta_0 := \min_{\operatorname{supp}\varphi}(u - \psi) > 0$，只要选取实参数 $\varepsilon \in \mathbb{R}$ 足够小使得 $|\varepsilon| \|\varphi\|_{L^\infty} \le \delta_0$，无论 $\varepsilon$ 取正还是取负，扰动膜 $v = u + \varepsilon\varphi$ 在整个 $\Omega$ 上都严格保持 $v \ge \psi$（即双向留在 $\mathcal{K}$ 内！）。代入 $(21.1)$ 立得：
$$\varepsilon \left( \int_{\Omega_+(u)} \nabla u \cdot \nabla\varphi\,dx - \int_{\Omega_+(u)} f\varphi\,dx \right) \ge 0 \quad (\forall |\varepsilon| \ll 1) \implies -\Delta u - f = 0 \quad \text{in } \Omega_+(u)!$$
换言之，支撑反力测度 $\mu$ 的支集被完全囚禁在接触集 $\Lambda(u) = \{u = \psi\}$ 之上（$\operatorname{supp}\mu \subset \Lambda(u)$）！若进一步知道解具有二阶弱导数 $u \in W_{\mathrm{loc}}^{2,p}(\Omega)$（我们将在 `§21.3` 严格证明甚至 $u \in W_{\mathrm{loc}}^{2,\infty}(\Omega) = C_{\mathrm{loc}}^{1,1}(\Omega)$），则测度 $\mu$ 关于 Lebesgue 测度绝对连续，我们可以把整个障碍问题精炼为逐点几乎处处成立的**欧拉-拉格朗日互补三联律（Linear Complementarity Problem, LCP）**：

**定理 21.2（支撑反力 Radon 测度与欧拉-拉格朗日互补三联律）**
设 $u \in \mathcal{K} \cap C(\Omega)$ 为对应于 $\psi \in C(\Omega)$ 与 $f \in L_{\mathrm{loc}}^2(\Omega)$ 的障碍问题弱解，则分布 $\mu := -\Delta u - f$ 是支集落在接触集 $\Lambda(u)$ 内的正 Radon 测度；在开集 $\Omega_+(u) = \{u > \psi\}$ 内成立经典椭圆方程 $-\Delta u = f$。若进一步 $u, \psi \in W_{\mathrm{loc}}^{2,p}(\Omega)\ (1 \le p \le \infty)$，则在 $\Omega$ 内几乎处处成立**互补三联律**：
$$\begin{cases}
u(x) - \psi(x) \ge 0, & \text{a.e. } x \in \Omega \quad (\text{几何不穿透约束}), \\
-\Delta u(x) - f(x) \ge 0, & \text{a.e. } x \in \Omega \quad (\text{单向非负支撑压力}), \\
\big(u(x) - \psi(x)\big)\big(-\Delta u(x) - f(x)\big) = 0, & \text{a.e. } x \in \Omega \quad (\text{互补松弛律}),
\end{cases} \tag{21.3}$$
亦可紧凑地记作完全非线性逐点切换形式：$\min\big\{-\Delta u - f,\, u - \psi\big\} = 0$ a.e. 于 $\Omega$。特别地，在接触集 $\Lambda(u)$ 上几乎处处有 $D^2 u = D^2\psi$，故接触区内的支撑压力显式由障碍曲率决定：$p_{\text{supp}}(x) = -\Delta\psi(x) - f(x) \ge 0$ a.e. 于 $\Lambda(u)$。

> **【物理洞察：为什么橡皮膜只贴山脊，绝不贴山谷？】**
> 互补三联律 $(21.3)$ 的最后一条推论给出了一个一针见血的力学判据：设外力 $f \equiv 0$，既然在接触集 $\Lambda(u)$ 上几乎处处必有 $-\Delta\psi(x) \ge 0$，这意味着**无外力弹性膜只可能贴合在鹅卵石向上凸起（上调和区 $\Delta\psi \le 0$，如山峰与穹顶）的部位；而在鹅卵石向下凹陷的坑谷区 $\{x \in \Omega : \Delta\psi(x) > 0\}$ 中，薄膜 100% 必定凌空脱离石面架桥跨过（$\Lambda(u) \cap \{\Delta\psi > 0\}$ 测度为零）**！道理不言自明：若薄膜顺着凹坑向下弯曲贴底，薄膜表面张力产生的合力将指向凹坑上方，除非石头表面涂了强力胶水向下吸住薄膜，否则薄膜必然弹起绷直以缩减面积能量！

### 21.1.4 金融工程中的镜像双生：美式看跌期权与光滑粘贴原理

自由边界变分不等式的触角远远超出了固体力学。让我们把目光投向现代量化金融的核心舞台——**美式期权定价（American Option Pricing）**，见证一场跨越弹性力学与随机金融学的壮丽同构。

回想第 6 章 §6.4，标的股票价格 $S_t$ 在风险中性测度下服从几何布朗运动 $dS_t = r S_t\,dt + \sigma S_t\,dW_t$（其中 $r > 0$ 为无风险利率，$\sigma > 0$ 为波动率）。一份执行价为 $K > 0$、到期日为 $T$ 的**看跌期权（Put Option）**赋予持有人按固定价格 $K$ 卖出股票的权利，其即时内在行权收益（Payoff）为折线函数 $\Psi(S) := (K - S)_+ = \max(K - S, 0)$。
- 若它是**欧式看跌期权**，持有人被绑住双手，唯独在终点时刻 $t = T$ 才能行权，期权公允价值 $V_{\mathrm{Eur}}(S,t)$ 在整个时空带 $(0,\infty) \times [0,T)$ 上满足线性 Black–Scholes 偏微分方程 $\mathcal{L}_{\mathrm{BS}} V_{\mathrm{Eur}} := \partial_t V_{\mathrm{Eur}} + \frac{1}{2}\sigma^2 S^2 \partial_S^2 V_{\mathrm{Eur}} + r S \partial_S V_{\mathrm{Eur}} - r V_{\mathrm{Eur}} = 0$。有趣的是，当股价 $S$ 跌至极低值（$S \to 0^+$）时，欧式看跌期权价值渐近趋于贴现现值 $K e^{-r(T-t)} < K - S$——在股价极低区域，**欧式期权曲线竟然掉到了即时行权收益线 $\Psi(S) = K - S$ 的下方**！
- 若它是**美式看跌期权**，合约赋予持有人在 $[0, T]$ 内**任意时刻 $\tau$ 提前行权（Optimal Stopping）**的特权！一旦期权市价 $V(S,t)$ 敢跌破即时行权收益 $\Psi(S)$，套利者立刻在市场上买入期权并瞬间行权，秒赚无风险差价 $\Psi(S) - V(S,t) > 0$！因此无套利铁律强加了单侧障碍硬约束：**$V(S,t) \ge \Psi(S)$ 对一切 $(S,t)$ 恒成立**！

那么，持有人在任意时刻 $t < T$ 面临两难抉择（对比第 15 章 §15.1 Bellman 动态规划原理）：
1. **继续持有等待（Continuation Region $\Omega_+$）**：若当前 $V(S,t) > \Psi(S)$，提前行权等于白白扔掉溢价，最优策略是继续持有，此时经风险对冲后的投资组合价值增长率恰等于无风险利率，满足线性方程 $-\mathcal{L}_{\mathrm{BS}} V = 0$；
2. **立即提前行权（Stopping / Exercise Region $\Lambda$）**：当股价跌破某个未知的临界阈值——**最佳提前行权自由边界 $S = S^*(t)$**（$0 < S^*(t) \le K$）时，股票进一步下跌的空间已被地板 $S=0$ 封死，继续等待的波动率收益再也抵不过“立刻行权拿走现金 $K$ 存入银行每秒稳赚利息 $r K$”的时间收益！此时 $V(S,t) = K - S$，将 $V(S,t) = K - S$ 代入 Black–Scholes 算子，注意到 $\partial_t(K-S)=0,\ \partial_S^2(K-S)=0,\ \partial_S(K-S)=-1$，逐项核算立得
   $$-\mathcal{L}_{\mathrm{BS}}(K - S) = -\Big(0 + 0 + rS(-1) - r(K - S)\Big) = r K > 0!$$
   看！正利率 $r K > 0$ 在这里扮演的角色，与刚才鹅卵石向上的正曲率支撑力 $-\Delta\psi > 0$ 分毫不差！整套美式看跌期权价值 $V(S,t)$ 严格服从终端值**抛物型障碍变分不等式（Parabolic Obstacle Problem）**：

$$\begin{cases}
\min\Big\{ -\partial_t V - \dfrac{1}{2}\sigma^2 S^2 \partial_S^2 V - r S \partial_S V + r V,\; V(S,t) - (K - S)_+ \Big\} = 0, & S > 0,\ t \in [0, T), \\[6pt]
V(S, T) = (K - S)_+, & S > 0.
\end{cases} \tag{21.4}$$

实施第 6 章 §6.4 的经典对数股价与逆向剩余时间坐标变换：令 $x = \ln(S/K) \in \mathbb{R}$，无量纲逆向时间 $\tau = \frac{1}{2}\sigma^2(T - t) \in [0, \frac{1}{2}\sigma^2 T]$，记无量纲利率比 $q := \frac{2r}{\sigma^2} > 0$，并提取指数权重令 $V(S,t) = K e^{-\alpha x - \beta \tau} u(x,\tau)$，选取 $\alpha = \frac{1}{2}(q - 1)$ 与 $\beta = \frac{1}{4}(q + 1)^2$ 精确消去一阶对流项与零阶反应项，$(21.4)$ 瞬间化归为标准一维热算子驱动的**热流障碍互补系统**：
$$\min\Big\{ \partial_\tau u - \partial_x^2 u,\; u(x,\tau) - \psi(x,\tau) \Big\} = 0, \qquad \psi(x,\tau) := e^{\frac{1}{4}(q+1)^2\tau} \big(e^{\frac{1}{2}(q-1)x} - e^{\frac{1}{2}(q+1)x}\big)_+. \tag{21.5}$$

在最佳行权边界 $S = S^*(t)$ 处，除了价值连续衔接 $V(S^*(t), t) = K - S^*(t)$ 外，抛物障碍问题的空间梯度连续性（与 `§21.3` 弹性膜无折角切离同源！）直接导出了金融衍生品定价中最著名的自由边界法则——**光滑粘贴条件（Smooth Pasting / High-Contact Condition）**：
$$\frac{\partial V}{\partial S}\big(S^*(t)^+, t\big) = -1!$$
如果某位粗心的分析师猜测了一条次优行权边界 $\tilde{S}(t)$ 使得曲线在交接处出现斜率折角（例如右导数 $> -1$，说明紧挨着 $\tilde{S}(t)$ 右侧的价值曲线跌进了 $K-S$ 下方，违反无套利；若右导数 $< -1$，在折角处布朗运动微涨落经过凸折角时由第 29 章 §29.1 的 Itô–Tanaka 局部时公式将凭空产生正漂移，推迟一瞬间行权必严格提升期望收益！），唯独斜率精准切合 $-1$ 时，提前行权与继续等待才在无穷小边际上达成完美纳什均衡。

![图 21.2：美式看跌期权抛物障碍对偶——提前行权自由边界与光滑粘贴几何](./img/fig_21_2.png)

*图 21.2 美式看跌期权作为抛物型障碍问题的自由边界与光滑粘贴几何（$K=100, r=0.06, \sigma=0.25, T=1$）。*(a) 欧式看跌期权在低股价区跌破内在收益线 $(K-S)_+$，而美式看跌期权受提前行权无套利约束被托举在障碍线上方，并在临界股价 $S^*(0)$ 处满足一阶导数连续相切的光滑粘贴原理 $\partial_S V = -1$（内插放大镜对比展示了斜率不匹配引发的套利或次优损耗）。(b) 时空平面 $(t,S)$ 中的自由边界 $S = S^*(t)$ 将状态空间划分为立即行权接触区 $\Lambda$（正利率提供等效支撑压力 $rK > 0$）与持有等待调和区 $\Omega_+$。

### 21.1.5 保结构数值实现：算子分裂 ADMM 求解二维复合障碍弹性膜

在实际科学计算中（对应本章首个核心数值实验 `sec21_01_obstacle_membrane_admm.py`），我们如何在二维精细网格上高精度求解复杂刚性障碍物上方的弹性膜平衡态 $u(x,y)$，同时避免传统罚函数法因刚度参数 $1/\varepsilon \gg 1$ 引发的病态矩阵条件数灾难？

最优雅的现代保结构算法是**交替方向乘子法（ADMM, Alternating Direction Method of Multipliers）**。观察约束变分问题 $\min_{u \in H_0^1(\Omega)} \big\{ \frac{1}{2}\|\nabla u\|_{L^2}^2 - \langle f, u\rangle + I_{\{u \ge \psi\}}(u) \big\}$（其中指示泛函 $I_{\{z\ge\psi\}}(z)$ 在 $z\ge\psi$ 时为 $0$，否则为 $+\infty$）：它的困难在于梯度算子 $\nabla$ 在空间网格上**全局耦合但完全线性光滑**，而障碍硬约束 $z \ge \psi$ **严重非光滑但空间逐点解耦**！通过引入辅助分裂变量 $z = u$ 与缩放对偶乘子 $d$（对应拉格朗日支撑反力的积分累积），构造增广拉格朗日泛函 $\mathcal{L}_\rho(u, z, d) = \frac{1}{2}\|\nabla u\|_2^2 - \langle f, u\rangle + I_{\{z\ge\psi\}}(z) + \frac{\rho}{2}\|u - z + d\|_2^2 - \frac{\rho}{2}\|d\|_2^2$（$\rho > 0$ 为正常数惩罚步长，条件数温和固定为 $O(1 + (\rho h^2)^{-1})$），每次迭代分裂为三个疾如闪电的子步骤：
1. **全局线性调和平滑步（$u$-step）**：固定 $(z^k, d^k)$ 求解无约束正定常系数屏蔽泊松方程 $(-\Delta_h + \rho I) u^{k+1} = f + \rho(z^k - d^k)$。在正方形均匀网格零 Dirichlet 边界下，二维离散正弦变换（2D DST / FFT 谱对角化）令每一次全局椭圆求逆仅耗费 $O(N \log N)$ 次浮点运算，完全无需迭代求逆！
2. **逐点欧氏硬截断步（$z$-step）**：固定 $(u^{k+1}, d^k)$ 极小化逐点二次项，解析闭式解即单侧硬投影 $z^{k+1}(x_i, y_j) = \max\big(u^{k+1}(x_i, y_j) + d^k(x_i, y_j),\, \psi(x_i, y_j)\big)$；
3. **对偶支撑反力更新步（$d$-step）**：$d^{k+1} = d^k + u^{k+1} - z^{k+1}$。收敛时 $\rho d^\infty = -\Delta_h u^\infty - f \ge 0$ 自动高精度还原出障碍支撑压力场，零等值线 $\{z^\infty - \psi = \text{tol}\}$ 精确提取自由边界 $\Gamma$！

以下给出针对“双光滑球冠叠加星形平顶棱台”复合刚性障碍物的自包含核心求解代码：

```python
import numpy as np
from scipy.fft import dstn, idstn

def solve_obstacle_admm_2d(N=511, rho=25.0, max_iter=600, tol=1e-9):
    """用二维离散正弦谱对角化 ADMM 求解 [-1,1]^2 上的复合刚性障碍弹性膜问题"""
    L = 2.0
    h = L / (N + 1)
    x = np.linspace(-1.0 + h, 1.0 - h, N)
    X, Y = np.meshgrid(x, x, indexing='ij')

    # 构造复合刚性障碍物 psi(x,y): 双球冠 + 五角星形平滑棱台 (边界处 < 0)
    r1_sq = (X + 0.35)**2 + (Y + 0.20)**2
    r2_sq = (X - 0.38)**2 + (Y - 0.25)**2
    sphere1 = 0.65 - 2.2 * r1_sq
    sphere2 = 0.52 - 2.6 * r2_sq
    theta = np.arctan2(Y + 0.15, X - 0.25)
    rad_star = np.hypot(X - 0.25, Y + 0.15) / (0.28 + 0.07 * np.cos(5.0 * theta))
    star_mesa = 0.45 * np.tanh(6.0 * (1.0 - rad_star)) - 0.10
    psi = np.maximum.reduce([sphere1, sphere2, star_mesa, np.full_like(X, -0.5)])

    f_load = np.full_like(X, -0.8)  # 均匀向下微重力载荷

    # 预计算零 Dirichlet 边界五点离散拉普拉斯 -Delta_h 的精确正弦本征值
    k_idx = np.arange(1, N + 1)
    eig_1d = (4.0 / h**2) * np.sin(0.5 * np.pi * k_idx / (N + 1))**2
    denom_spec = eig_1d[:, None] + eig_1d[None, :] + rho  # (-Delta_h + rho*I) 谱符号

    u = np.maximum(psi, 0.0)
    z = u.copy()
    d = np.zeros_like(u)

    for it in range(max_iter):
        z_old = z.copy()
        # 1. u-步: 二维快速正弦变换精确求解 (-Delta_h + rho I) u = f + rho(z - d)
        rhs = f_load + rho * (z - d)
        u = idstn(dstn(rhs, type=1, norm='ortho') / denom_spec, type=1, norm='ortho')
        # 2. z-步: 逐点闭凸锥硬截断投影
        z = np.maximum(u + d, psi)
        # 3. d-步: 对偶支撑乘子累加与原始-对偶残差收敛判据
        r_prim = u - z
        d += r_prim
        if max(np.linalg.norm(r_prim), np.linalg.norm(rho * (z - z_old))) * h < tol:
            break

    # 计算五点差分拉普拉斯 Delta_h u 以验证跨自由边界的阶跃台地 (C^{1,1} 最优性)
    u_pad = np.pad(z, 1, mode='constant', constant_values=0.0)
    lap_u = (u_pad[2:, 1:-1] + u_pad[:-2, 1:-1] +
             u_pad[1:-1, 2:] + u_pad[1:-1, :-2] - 4.0 * z) / h**2
    contact_mask = (np.abs(z - psi) < 1e-7)
    return X, Y, z, psi, lap_u, contact_mask
```

![图 21.3：二维复合刚性障碍弹性膜 ADMM 数值解、自由边界提取与截面曲率阶跃验证](./img/fig_21_3.png)

*图 21.3 基于二维离散正弦谱对角化 ADMM 求解复合刚性障碍弹性膜（网格 $511\times 511$）。*(a)-(b) 弹性膜在微重力载荷 $f=-0.8$ 下包裹双球冠与五角星棱台复合障碍，自发形成三块互不连通的接触区 $\Lambda(u)$（珊瑚色）与光滑闭合自由边界 $\Gamma(u)$。(c) 沿斜截线 $L_{\mathrm{sec}}$ 的高精度剖面证实：薄膜高度 $u$ 与一阶斜率 $\partial_s u$ 跨自由边界光滑连续，而二阶拉普拉斯 $\Delta_h u$ 在悬空常值平台 $\Delta u = 0.8$ 与障碍曲率平台 $\Delta\psi = -8.8$ 之间发生陡峭的阶跃跳变，数值印证 $C^{1,1}$ 正则性天花板。

---

## 21.2 动态移动相界面：冰水融化 Stefan 潜热跳跃与 Hele–Shaw 粘性指进

### 21.2.1 物理现场与几何发问：温度钉死在零度的分界面为何还在移动？

在 `§21.1` 的橡皮膜障碍问题中，自由边界是能量极小化定格的静态平衡轮廓（即便在美式期权中加入了逆向时间，其演化也无需额外给定边界运动定律，而是由互补条件自发吸附）。然而在自然界更广阔的热力学相变与多相流疆域里，自由边界是一道承载着物理通量散度跳变、随时间真实推进的**动态物质界面（Moving Phase Interface）**。

让我们来到北冰洋夏日融冰的物理现场（1889 年奥地利物理学家 Josef Stefan 为解释极地海冰生长速率而创立的经典原型）：设固定容器 $\Omega \subset \mathbb{R}^n$ 内在时刻 $t > 0$ 被一道未知的光滑运动相界面 $\Gamma(t)$ 分割为液态水相 $\Omega_\ell(t) = \{x \in \Omega : T(x,t) > 0\}$ 与固态冰相 $\Omega_s(t) = \{x \in \Omega : T(x,t) < 0\}$，其中 $T(x,t)$ 为摄氏温度场（相变冰点归一化为 $T_m = 0$）。在纯水内部与纯冰内部，没有相变发生，温度场各自忠实服从第 6 章的线性傅里叶热扩散方程：
$$\begin{aligned}
c_\ell \frac{\partial T}{\partial t} &= \nabla\cdot(k_\ell \nabla T) \quad \text{in } \Omega_\ell(t) \quad (\text{液态水相},\ T > 0), \\
c_s \frac{\partial T}{\partial t} &= \nabla\cdot(k_s \nabla T) \quad \text{in } \Omega_s(t) \quad (\text{固态冰相},\ T < 0),
\end{aligned}$$
其中 $c_\ell, c_s > 0$ 为液固两相的体积热容（密度乘比热容 $\rho c_p$），$k_\ell, k_s > 0$ 为热导率（热扩散系数记为 $\kappa_\ell = k_\ell / c_\ell,\ \kappa_s = k_s / c_s$）。

一个初看令人困惑的几何问题摆在面前：如果在移动界面 $\Gamma(t)$ 上仅仅列出局部热动平衡温度条件 $T\big|_{\Gamma(t)} = 0$，对水相和冰相而言这已经补齐了各自的 Dirichlet 边值！但**由于界面 $\Gamma(t)$ 本身未知，少了一个决定界面如何移动的方程（或者说自由边界上可以而且必须同时施加两个边界条件！）**。如果照搬第 12 章 §12.2 非均质复合固体的自然界面条件“法向热通量连续 $k_\ell \nabla T_\ell \cdot \boldsymbol{\nu} = k_s \nabla T_s \cdot \boldsymbol{\nu}$”，暖水传向界面的热量将一分不少地穿入冰块内部，没有任何能量留下来撬开冰晶的氢键晶格——冰永远不会融化！

### 21.2.2 潜热能量收支导出 Stefan 法向速度条件与 $\sqrt{t}$ 自相似解

遵循全书约定，我们在运动相界面 $\Gamma(t)$ 上选定单位法向量 $\boldsymbol{\nu}$ **由液态水相 $\Omega_\ell(t)$ 指向固态冰相 $\Omega_s(t)$**，记界面沿 $\boldsymbol{\nu}$ 方向的法向推进速度为 $V_\nu(x,t) := \mathbf{V}_\Gamma(x,t) \cdot \boldsymbol{\nu}$（故 $V_\nu > 0$ 代表水吞噬冰的**融化过程**，$V_\nu < 0$ 代表冰侵入水的**结冰过程**）。

在界面某点附近截取一块底面微元面积为 $dS$、随时间步长 $dt$ 被移动界面刚刚扫过的薄扁柱状相变微元 $dV = dS \cdot (V_\nu\,dt)$。在这短短 $dt$ 时间内，体积为 $dV$ 的物质在恒定温度 $T = 0^\circ\mathrm{C}$ 下从固态冰晶转变为液态水！热力学第一定律告诉我们：要打断单位体积冰的分子晶格而不升高其温度，必须支付一笔高昂的“入场买路钱”——**单位体积相变潜热（Volumetric Latent Heat）$L > 0$**（对水冰相变而言，$L \approx 3.34 \times 10^8\,\mathrm{J/m^3}$，足足相当于把同体积液态水升温 $80\,\mathrm{K}$ 所需的显热！）。

这笔总计为 $dQ_{\text{latent}} = L V_\nu\,dS\,dt$ 的潜热账单由谁来买单？唯独只能由两侧傅里叶热通量 $\mathbf{q} = -k\nabla T$ 汇入界面薄层的净差额来支付！
- 从水相一侧（$\boldsymbol{\nu}$ 的后方负侧）沿 $\boldsymbol{\nu}$ 方向涌向界面的单位面积热功率为 $\mathbf{q}_\ell \cdot \boldsymbol{\nu} = -k_\ell \nabla T_\ell \cdot \boldsymbol{\nu}$（注意在暖水区 $T_\ell > 0$ 而界面 $T_\ell|_\Gamma = 0$，故沿指向冰的法向有 $\nabla T_\ell \cdot \boldsymbol{\nu} < 0$，输入热流 $-k_\ell \nabla T_\ell \cdot \boldsymbol{\nu} > 0$！）；
- 从界面继续沿 $\boldsymbol{\nu}$ 方向漏入过冷冰芯深处（$\boldsymbol{\nu}$ 的前方正侧）的单位面积热功率为 $\mathbf{q}_s \cdot \boldsymbol{\nu} = -k_s \nabla T_s \cdot \boldsymbol{\nu}$（若冰处于过冷态 $T_s < 0$，靠近界面升温至 $0$，仍有 $\nabla T_s \cdot \boldsymbol{\nu} < 0$，漏走热流 $-k_s \nabla T_s \cdot \boldsymbol{\nu} > 0$）。

令“流入界面的水侧热流 $-$ 漏入冰芯的固侧热流 $=$ 单位面积潜热消耗率 $L V_\nu$”，并记跨界面跳跃括号 $[F]_{\Gamma(t)} := F_\ell\big|_{\Gamma(t)} - F_s\big|_{\Gamma(t)}$（约定为液相侧极限减去固相侧极限），我们便从第一性原理导出了自由边界演化力学的奠基石——**经典双相 Stefan 条件（Stefan Condition）**：

$$L V_\nu = -k_\ell \frac{\partial T_\ell}{\partial \boldsymbol{\nu}} + k_s \frac{\partial T_s}{\partial \boldsymbol{\nu}} = -\big[ k \nabla T \cdot \boldsymbol{\nu} \big]_{\Gamma(t)}, \qquad T_\ell\big|_{\Gamma(t)} = T_s\big|_{\Gamma(t)} = 0. \tag{21.6}$$

特别地，当整块冰层初始已处于熔点临界态 $T_s(x,0) \equiv 0$ 时，由极值原理冰区内恒保持 $T_s \equiv 0$（无内部温度梯度），模型简化为经典的**单相 Stefan 融化问题（One-Phase Stefan Problem）**：水区 $\Omega_\ell(t) = \{T > 0\}$ 内部满足标准热扩散方程 $\partial_t T - \kappa_\ell \Delta T = 0$，而在向冰内推进的界面 $\Gamma(t)$ 上同时满足零温约束 $T = 0$ 与正法向速度驱动律 $L V_\nu = -k_\ell \partial_{\boldsymbol{\nu}} T > 0$！

**精确自相似标度解剖（Lamé–Clapeyron–Stefan 结冰/融化律）**：让我们在一维半无界空间 $x \in (0, \infty)$ 上亲手解出单相融化的精确解，看清非线性耦合如何改变扩散标度系数。设初始时刻 $x > 0$ 充满 $0^\circ\mathrm{C}$ 的冰（初始水层厚度 $s(0) = 0$），从 $t = 0$ 起在左边界 $x = 0$ 施加恒定高温热源 $T(0,t) = T_0 > 0$。水层占居动态扩张区间 $0 < x < s(t)$，满足：
$$\partial_t T = \kappa_\ell \partial_x^2 T \quad (0 < x < s(t)), \qquad T(0,t) = T_0,\quad T(s(t), t) = 0,\quad L \dot{s}(t) = -k_\ell \partial_x T(s(t)^-, t).$$
运用第 1 章 §1.5 与第 6 章 §6.1 的**抛物标度不变群**检验：作时空抛物伸缩 $(x, t) \mapsto (\lambda x, \lambda^2 t)$，保持边界常温 $T \mapsto T$ 不变！惊喜地发现，不仅内部热方程严格不变，连非线性的 Stefan 速度条件 $\lambda^{-1} L \dot{s} = -\lambda^{-1} k_\ell \partial_x T$ 两端都精准弹出同一个缩放因子 $\lambda^{-1}$！这铁板钉钉地宣告：**未知的融化锋面位置 $s(t)$ 必然严格正比于 $\sqrt{\kappa_\ell t}$**！

令无量纲自相似坐标 $\xi := \frac{x}{2\sqrt{\kappa_\ell t}}$，并设锋面对应常数自相似位置 $\xi = \beta > 0$，即 **$s(t) = 2\beta \sqrt{\kappa_\ell t}$**。在区间 $0 < \xi < \beta$ 上，热方程化为线性常微分方程 $\Theta''(\xi) + 2\xi \Theta'(\xi) = 0$（其中 $T(x,t) = \Theta(\xi)$），结合两端点 $\Theta(0) = T_0$ 与 $\Theta(\beta) = 0$ 积分即得高斯误差函数剖面：
$$T(x, t) = T_0 \left( 1 - \frac{\operatorname{erf}\big(x / (2\sqrt{\kappa_\ell t})\big)}{\operatorname{erf}(\beta)} \right), \qquad \operatorname{erf}(z) := \frac{2}{\sqrt{\pi}}\int_0^z e^{-\eta^2}\,d\eta.$$
将其代入右端点 Stefan 潜热跳跃条件 $L \cdot \frac{\beta\sqrt{\kappa_\ell}}{\sqrt{t}} = -k_\ell \cdot T_0 \frac{-2 e^{-\beta^2}}{\sqrt{\pi}\operatorname{erf}(\beta) \cdot 2\sqrt{\kappa_\ell t}}$（两侧 $t^{-1/2}$ 完美约消！），得到决定无量纲推进速率常数 $\beta > 0$ 的唯一超越特征方程：

$$\sqrt{\pi}\,\beta e^{\beta^2}\operatorname{erf}(\beta) = \mathrm{St} := \frac{c_\ell T_0}{L}! \tag{21.7}$$

这里无量纲参数 $\mathrm{St} = \frac{c_\ell T_0}{L}$ 正是传热学大名鼎鼎的 **Stefan 数**（液相显热容量与相变潜热之比）。由于函数 $g(\beta) = \sqrt{\pi}\beta e^{\beta^2}\operatorname{erf}(\beta)$ 在 $[0, \infty)$ 上从 $0$ 严格单调递增至 $+\infty$，对任意正温差 $T_0 > 0$ 必有唯一正解 $\beta > 0$。更美妙的是渐近极限：当潜热极大（$\mathrm{St} \ll 1$，例如北极近冰点海水慢速融冰）时，$\operatorname{erf}(\beta) \approx \frac{2}{\sqrt{\pi}}\beta$，$(21.7)$ 左端渐近为 $2\beta^2 \approx \mathrm{St} \implies \beta \approx \sqrt{\mathrm{St}/2}$，代回得 $s(t) \approx \sqrt{\frac{2 k_\ell T_0}{L}\,t}$——此时水层内的温度剖面几乎退化为连接 $T_0$ 与 $0$ 的**准稳态直线**（热容 $c_\ell$ 从首项中彻底隐退，所有热量直接穿过薄水层供给前线融冰！这恰好为我们稍后过渡到 Hele–Shaw 准稳态拉普拉斯流埋下了伏笔）。

### 21.2.3 无需追踪网格的拓扑魔法：热焓弱解与 Duvaut 障碍变换

在一维世界里，相界面只是一个点 $x = s(t)$；但在三维铸造凝固、冻土融沉或激光焊接的真实工业场景中，冰块在融化途中可能断裂成十几块互不相连的浮冰（拓扑分裂），热源深处也可能先一步融化出孤立的水泡（新相成核），甚至在含杂质合金中发育出固液共存的“糊状区（Mushy Zone）”。如果数值算法执着于用三角网格显式追踪参数化曲面 $\Gamma(t)$，一旦遭遇拓扑捏断或融合就会瞬间崩溃！

我们能否像第 14 章 §14.1 用积分守恒律弱解统摄双曲激波一样，把温度扩散与相变潜热融为一炉，写出一个在**固定背景空间 $\Omega \times (0,T)$ 上无需显式出现 $\Gamma(t)$ 的统一偏微分方程**？

答案是肯定的，而且物理意义直指热力学本质——用**单位体积总热焓（Volumetric Enthalpy）$e = H(T)$** 取代显热温度作为守恒密度！为书写整洁，借用 Kirchhoff 导热势变换 $\theta = \int_0^T k(\tilde{T})\,d\tilde{T}$ 可将两相分段常热导率归一化为 $1$（或直接保留分段常数 $c_\ell, c_s, k_\ell, k_s$）。观察单位体积物质从负温冰态升温跨过 $0^\circ\mathrm{C}$ 变为正温水态时所储存的总内能/热焓曲线（基准零点选在 $0^\circ\mathrm{C}$ 纯冰态）：
$$H(T) := \begin{cases}
c_s T, & T < 0 \quad (\text{固态冰相}), \\
[0, L], & T = 0 \quad (\text{固液共存相变跃迁台阶，含冰水质量比 }\chi \in [0,1]\text{ 时 } e = \chi L), \\
c_\ell T + L, & T > 0 \quad (\text{液态水相}).
\end{cases}$$
反之，温度 $T = \Phi(e)$ 是热焓 $e \in \mathbb{R}$ 的单调非减 Lipschitz 连续函数：当 $e \in [0, L]$（潜热吸收平台）时，无论往里注入多少能量，温度都死死钉在 $\Phi(e) \equiv 0$！此时，整个容器内的热能守恒定律 $\partial_t e + \nabla\cdot\mathbf{q} = 0$（配傅里叶定律 $\mathbf{q} = -k(T)\nabla T$）在全区域 $\Omega \times (0,T)$ 上一统江湖地写为退化非线性抛物守恒律：

$$\frac{\partial H(T)}{\partial t} = \nabla\cdot\big(k(T)\nabla T\big) \qquad \Big(\text{或以焓 } e \text{ 为主变量：}\ \partial_t e = \Delta \widetilde{\Phi}(e)\Big). \tag{21.8}$$

**定义 21.2（Stefan 相变问题的焓弱解）**
设 $\Omega \subset \mathbb{R}^n$ 为有界光滑区域，记导热势 $u = K(T) := k_\ell T_+ - k_s T_-$（其中 $T_\pm = \max(\pm T, 0)$），则多值热焓关系化为单调图 $e \in \widetilde{H}(u)$（当 $u < 0$ 时 $\widetilde{H}(u) = \frac{c_s}{k_s}u$；当 $u = 0$ 时 $\widetilde{H}(0) = [0, L]$；当 $u > 0$ 时 $\widetilde{H}(u) = \frac{c_\ell}{k_\ell}u + L$）。给定初始焓分布 $e_0 \in L^\infty(\Omega)$（对应初始状态，允许含糊状区）及齐次/已知边值（如绝热边界 $\nabla u \cdot \boldsymbol{\nu}|_{\partial\Omega} = 0$ 或固定边温），若存在二元组 $(e, u) \in L^\infty(\Omega_T) \times L^2(0,T; H^1(\Omega))$ 使得几乎处处 $e(x,t) \in \widetilde{H}(u(x,t))$，且对一切满足 $\varphi(\cdot, T) = 0$（及相应边界条件）的光滑检验函数 $\varphi \in C^\infty(\bar{\Omega} \times [0,T])$ 成立积分恒等式：
$$\int_0^T \int_\Omega \Big( e(x,t)\,\partial_t \varphi(x,t) - \nabla u(x,t) \cdot \nabla\varphi(x,t) \Big)\,dx\,dt + \int_\Omega e_0(x)\varphi(x,0)\,dx = 0,$$
则称 $(e, u)$ 为双相 Stefan 问题的**焓弱解（Enthalpy Weak Solution）**。

**定理 21.3（焓弱解与经典 Stefan 潜热跳跃条件的等价性及 Duvaut 障碍变换）**
1. **跨界面 Rankine–Hugoniot 还原**：设 $(e, u)$ 为定义 21.2 的焓弱解。若零等值面 $\Gamma(t) = \{x \in \Omega : T(x,t) = 0\}$ 为一张光滑演化的时空超曲面 $\Sigma = \bigcup_{t\in(0,T)} (\Gamma(t) \times \{t\}) \subset \Omega_T$，将 $\Omega_T$ 划分为水区 $\{T > 0\}$ 与冰区 $\{T < 0\}$，且 $T$ 在两侧直至 $\Sigma$ 均 $C^{2,1}$ 光滑连续（两侧在 $\Sigma$ 上均为 $0$），则 $(e, u)$ 为焓弱解**当且仅当** $T$ 在水区与冰区内部各自满足经典热方程，且在运动界面 $\Gamma(t)$ 上精确满足经典双相 Stefan 跳跃条件 $(21.6)$！
2. **$L^1$ 收缩唯一性（Kamenomostskaya–Oleinik 定理）**：焓弱解在 $L^\infty(\Omega_T)$ 框架下全局存在且唯一；对任意两组初始总热焓 $e_{0,1}, e_{0,2} \in L^\infty(\Omega)$（相同固定边温），对应焓弱解满足热力学 $L^1$ 非扩张单调收缩律 $\|e_1(\cdot, t) - e_2(\cdot, t)\|_{L^1(\Omega)} \le \|e_{0,1} - e_{0,2}\|_{L^1(\Omega)}$。
3. **Duvaut 时间积分变换化归障碍问题**：对于单相融化 Stefan 问题（初始 $t=0$ 时水区为 $\Omega_0 \subset \Omega$、冰区 $\Omega \setminus \Omega_0$ 温度恒为 $0$，归一化 $c_\ell = k_\ell = 1$），定义**冻结指数/累积热势（Freezing Index）**：
   $$w(x,t) := \int_0^t T(x, \tau)\,d\tau \ge 0, \qquad (x,t) \in \Omega \times [0, T].$$
   则非负函数 $w$ 在全时空柱体 $\Omega \times (0,T)$ 上满足**零障碍抛物变分不等式（互补系统）**：
   $$w \ge 0, \qquad \partial_t w - \Delta w - \tilde{f}(x) \ge 0, \qquad w\big(\partial_t w - \Delta w - \tilde{f}(x)\big) = 0,$$
   其中不随时间变化的等效源项为 $\tilde{f}(x) := T_0(x)\mathbf{1}_{\Omega_0}(x) - L\,\mathbf{1}_{\Omega \setminus \Omega_0}(x)$！特别地，在曾经融化的水区 $\{w(\cdot, t) > 0\}$ 内严格满足 $\Delta w - \partial_t w = L\,\mathbf{1}_{\Omega \setminus \Omega_0} - T_0 \mathbf{1}_{\Omega_0}$（在原冰区融化出的新水域内恰为 $\partial_t w - \Delta w = -L < 0$，对比椭圆障碍 $(21.15)$ 的 $\Delta w = +L$！）。

**【证明几何策略 / 标度直觉】**
定理第 1 部分的本质，是把 $(n+1)$ 维时空柱体 $\Omega_T$ 中的相界面世界叶（Worldsheet）$\Sigma$ 看作第 10 章 §10.2 与第 14 章 §14.1 中的**时空激波间断面**！在 $\Sigma$ 两侧，温度 $T$ 连续归零，但热焓密度 $e = H(T)$ 从冰侧的 $0^-$ 瞬间跃升至水侧的 $L^+$（跳跃幅值恰好是潜热 $L$！）。对时空散度算子 $\operatorname{div}_{x,t}(-k\nabla T,\, e) = 0$ 应用 $(n+1)$ 维时空高斯散度跳跃公式，时空单位法向的时间分量与空间分量之比 $-V_\nu$ 瞬间把焓阶跃 $L$ 与热流阶跃 $[k\nabla T \cdot \boldsymbol{\nu}]_\Gamma$ 焊接在一起！而第 3 部分 Georges Duvaut（1973）的时间积分变换更是神来之笔：原本 $e = T + L\mathbf{1}_{\{T>0\}}$ 含有不连续 Heaviside 阶跃，对时间积分一次后，$\int_0^t \partial_\tau e\,d\tau = e(x,t) - e(x,0)$ 直接吃掉了时间导数，将动态移动边界奇迹般锁进了 `§21.1` 的光滑 $C_{x}^{1,1}$ 障碍框架！

**证明（核心推导：第 1 部分与第 3 部分）**：
1. 设 $\Sigma \subset \Omega_T$ 为光滑运动界面，在局部可用水平集 $\Phi(x,t) = 0$ 表示（水区 $\Omega_\ell$ 对应 $\Phi < 0$，冰区 $\Omega_s$ 对应 $\Phi > 0$，从而空间单位法向 $\boldsymbol{\nu} = \frac{\nabla_x \Phi}{|\nabla_x \Phi|}$ 由水指向冰，运动学恒等式 $\partial_t \Phi + \mathbf{V}_\Gamma \cdot \nabla_x \Phi = 0$ 给出法向速度 $V_\nu = -\frac{\partial_t \Phi}{|\nabla_x \Phi|}$）。故 $\Sigma$ 在 $(x,t) \in \mathbb{R}^{n+1}$ 中由水区指向冰区的时空单位外法向量正比于 $(\nabla_x \Phi, \partial_t \Phi) = |\nabla_x \Phi|\,(\boldsymbol{\nu},\, -V_\nu)$！
   任取紧支于 $\Omega \times (0,T)$ 的光滑探针 $\varphi \in C_c^\infty(\Omega_T)$，将定义 21.2 的弱形式积分拆成水时空域 $\mathcal{Q}_\ell$ 与冰时空域 $\mathcal{Q}_s$ 两块，分别在平滑子区域上对时空散度执行经典分部积分（注意跨 $\Sigma$ 时 $\mathcal{Q}_\ell$ 的外法向沿 $(\boldsymbol{\nu}, -V_\nu)$，而 $\mathcal{Q}_s$ 的外法向相反，且在 $\Sigma$ 上 $e_\ell = L,\ e_s = 0$）：
   $$\begin{aligned}
   0 &= \iint_{\mathcal{Q}_\ell \cup \mathcal{Q}_s} \big(e\,\partial_t\varphi - k\nabla T \cdot \nabla\varphi\big)\,dx\,dt \\
   &= \iint_{\mathcal{Q}_\ell \cup \mathcal{Q}_s} \big(-\partial_t(c T) + \nabla\cdot(k\nabla T)\big)\varphi\,dx\,dt + \int_0^T \int_{\Gamma(t)} \Big[ (e_\ell - e_s)(-V_\nu) - (k_\ell \nabla T_\ell - k_s \nabla T_s)\cdot\boldsymbol{\nu} \Big]\varphi\,dS\,dt.
   \end{aligned}$$
   先取支集避开 $\Sigma$ 的 $\varphi$，立得水冰内部各自满足经典热方程；再取穿过 $\Sigma$ 的任意 $\varphi$，界面面积分归零迫使括号内恒等于零：$-L V_\nu - [k\nabla T\cdot\boldsymbol{\nu}]_{\Gamma(t)} = 0$，一字不差还原出经典双相 Stefan 条件 $(21.6)$！
2. 对于单相融化 Duvaut 变换，在焓弱解方程 $\partial_t\big(T + L\mathbf{1}_{\{T>0\}}\big) - \Delta T = 0$（注意冰区 $T \equiv 0$，初始时刻 $e(x,0) = T_0(x)\mathbf{1}_{\Omega_0}(x) + L\mathbf{1}_{\Omega_0}(x)$）两端对时间从 $0$ 积分到 $t$（交换空间弱拉普拉斯与时间积分）：
   $$\big(T(x,t) + L\mathbf{1}_{\{T(\cdot,t)>0\}}(x)\big) - \big(T_0(x) + L\big)\mathbf{1}_{\Omega_0}(x) - \Delta\left(\int_0^t T(x,\tau)\,d\tau\right) = 0.$$
   因单相融化中水区随时间单调扩张（一旦某点融化使 $T>0$，由强极值原理此后恒有 $T>0$，故 $\{w(\cdot,t) > 0\} = \{T(\cdot,t) > 0\} \supset \Omega_0$），且 $\partial_t w(x,t) = T(x,t) \ge 0$。将上式整理为关于 $w$ 的表达式：
   $$\partial_t w - \Delta w = T_0(x)\mathbf{1}_{\Omega_0}(x) - L\big(\mathbf{1}_{\{w(\cdot,t)>0\}}(x) - \mathbf{1}_{\Omega_0}(x)\big).$$
   在已融化区 $\{w > 0\}$ 上，$\mathbf{1}_{\{w>0\}} - \mathbf{1}_{\Omega_0} = \mathbf{1}_{\Omega \setminus \Omega_0}$，故 $\partial_t w - \Delta w = \tilde{f}(x)$；在未融化冰区 $\{w = 0\}$ 上，$w = \partial_t w = \Delta w = 0$，而 $-\tilde{f}(x) = L > 0$，故 $\partial_t w - \Delta w - \tilde{f}(x) = L \ge 0$！互补三联律严格成立。证毕。 $\blacksquare$

![图 21.4：双相 Stefan 跨界面热通量跳跃、热焓阶跃图 $H(T)$ 与自相似融化剖面](./img/fig_21_4.png)

*图 21.4 冰水相变 Stefan 问题的潜热跳跃机制、热焓弱解图与自相似解析解。*(a) 在温度恒为 $0^\circ\mathrm{C}$ 的移动相界面 $\Gamma(t)$ 上，液固两侧傅里叶热通量的净差额全数支付相变潜热 $L V_\nu = -[k\nabla T\cdot\boldsymbol{\nu}]_\Gamma$（与障碍问题一阶光滑相反，Stefan 温度场跨界面一阶法向导数必发生折角跳变）。(b) 多值热焓图 $e = H(T)$ 将界面潜热编码为 $T=0$ 处的竖直跳跃区间 $[0, L]$，实现无需网格追踪的全局守恒弱形式。(c) 不同 Stefan 数下的精确自相似融化温度剖面与 $\sqrt{t}$ 锋面扩张曲线，展示小 $\mathrm{St}$ 极限下温度场向准稳态直线的退化收敛。

### 21.2.4 窄缝 Hele–Shaw 流与 Saffman–Taylor 粘性指进线性失稳谱分析

现在，让我们对单相 Stefan 自由边界系统做一次微妙的极限变形与符号翻转，瞬间推开流体力学斑图生成学中最具视觉冲击力的大门——**Hele–Shaw 窄缝流与粘性指进（Viscous Fingering）**！

1898 年英国工程师 Henry Hele-Shaw 设计了一套精巧的桌面流体实验装置（**Hele–Shaw 槽**）：将两块平整光滑的平行玻璃板以极窄的间隙厚度 $b$（如 $b = 0.5\,\mathrm{mm}$，远小于水平特征尺度 $R \sim 10\,\mathrm{cm}$）面对面夹紧，板间充满高粘度甘油或重质原油（动力粘性系数为 $\mu_2 = \mu > 0$）。现在从中心小孔或左侧边缘注入几乎无粘性的低粘流体（如染色清水或空气，$\mu_1 \approx 0$，其内部压强可近似视为空间均匀函数 $p_0(t)$），推挤粘稠流体向外退让。

在粘稠油相占据的平面区域 $\Omega_{\text{oil}}(t) \subset \mathbb{R}^2$ 内，流体满足什么二维有效方程？将第 20 章的三维不可压缩粘性斯托克斯方程 $-\nabla_{x,y,z} p + \mu(\partial_x^2 + \partial_y^2 + \partial_z^2)\mathbf{u} = \mathbf{0}$ 在薄缝厚度 $z \in [-b/2, b/2]$ 上作尺度渐近（由于上下玻璃板施加无滑移固壁条件 $\mathbf{u}|_{z = \pm b/2} = \mathbf{0}$ 且 $b/R \ll 1$，竖直剪切导数 $\mu \partial_z^2 \mathbf{u}$ 压倒性地统治面内粘性项！），对 $z$ 积分两次得到经典的抛物线型泊肃叶（Poiseuille）速度剖面 $\mathbf{u}_\parallel(x,y,z,t) = -\frac{1}{2\mu}\big(\frac{b^2}{4} - z^2\big)\nabla_{x,y} p(x,y,t)$。再沿板间距 $z \in [-b/2, b/2]$ 取厚度平均，面内深度平均速度 $\mathbf{v}(x,y,t) := \frac{1}{b}\int_{-b/2}^{b/2} \mathbf{u}_\parallel\,dz$ 精确服从多孔介质渗流的**达西定律（Darcy's Law）**与不可压缩散度为零条件！联立界面处的**运动学无穿透条件**与考虑毛细弯月面效应的 **Young–Laplace 表面张力压差定律**，我们得到二维 **Hele–Shaw 自由边界系统**（设界面单位法向 $\boldsymbol{\nu}$ 由低粘空气/水相指向高粘油相）：

$$\begin{cases}
\mathbf{v} = -M \nabla p, \quad \operatorname{div}\mathbf{v} = 0 \implies \Delta p = 0, & \text{in } \Omega_{\text{oil}}(t), \\[4pt]
p\big|_{\Gamma(t)} = p_0(t) - \sigma \kappa_\Gamma, & \text{on } \Gamma(t) \quad (\text{毛细压降边界条件}), \\[4pt]
V_\nu = \mathbf{v}\cdot\boldsymbol{\nu} = -M \dfrac{\partial p}{\partial \boldsymbol{\nu}}, & \text{on } \Gamma(t) \quad (\text{法向达西速度条件}),
\end{cases} \tag{21.9}$$

其中 $M := \frac{b^2}{12\mu} > 0$ 称为流体**迁移率（Mobility）**，$\sigma \ge 0$ 为有效面内表面张力系数，$\kappa_\Gamma$ 为平面曲线 $\Gamma(t)$ 关于法向 $\boldsymbol{\nu}$ 的有向曲率（约定当低粘手指尖端凸向高粘油相内部时 $\kappa_\Gamma > 0$，根据毛细定律水侧压强 $p_0$ 比油侧界面压强高出 $\sigma\kappa_\Gamma$，故油侧边界值 $p|_\Gamma = p_0 - \sigma\kappa_\Gamma$ 降低！）。

请把 $(21.9)$（取零表面张力 $\sigma = 0$ 及参考气压 $p_0 = 0$）与单相 Stefan 问题 $(21.6)$ 并排对比：两者都是区域内部调和（准稳态 $\Delta p = 0$ vs $\partial_t T = \kappa\Delta T$）、界面场值为零（$p|_\Gamma = 0$ vs $T|_\Gamma = 0$）、法向速度正比于负法向导数（$V_\nu = -M\partial_{\boldsymbol{\nu}} p$ vs $L V_\nu = -k_\ell \partial_{\boldsymbol{\nu}} T$）！但请千万睁大眼睛看清楚**定义域在哪一侧，以及谁在推挤谁**！
- 在冰块受暖水加热融化（或**高粘油向回推挤低粘空气** / 从油井抽油使油区收缩）时，调和场 $T > 0$（或高压油区）位于推进方向的后方，前方的凸起一旦冒头就会被更强的温度梯度迅速削平——系统**绝对稳定**！
- 反之，在石油工业注水驱油或向甘油槽注射空气（**低粘稀薄流体以正速度 $U > 0$ 向前推挤高粘油相**）时，调和压强场位于前方的粘稠油相 $\Omega_{\text{oil}}(t)$ 内，且向远场低压出口递减（在油区内 $p < p_0$，即等效于**过冷液态水在 $T < 0$ 下结晶长出冰花雪花枝晶**！）——系统瞬间坠入狂暴的 **Saffman–Taylor 粘性指进失稳（1958）**！

> **【几何透视：流体力学里的“避雷针尖端聚焦放大器”】**
> 为什么“稀水推稠油”必然长出分形手指，而“稠油推稀水”却稳如泰山？回想第 5 章 §5.1 我们分析过的**静电避雷针尖端效应**！在粘稠油相内部，压强 $p$ 是调和函数 $\Delta p = 0$，等压线与流体速度流线正交，而自由界面 $\Gamma(t)$（忽略表面张力时 $p|_\Gamma = p_0$）就是一条等电势导体边界！
> 假设原本平直推进的油水界面偶然受到微观扰动，向粘稠油相内部凸出了一个小鼓包（指尖）。对于前方的油相调和场而言，这个向内刺入的指尖就是一个**凸向场域内部的避雷针尖端**！等压线在指尖前方被剧烈压缩变密，而在两侧凹槽里变得稀疏张开。根据达西速度公式 $V_\nu = -M\partial_{\boldsymbol{\nu}} p = M|\nabla p|$，**等压线越密的地方，压降梯度越大，粘稠油被排开得越快**！于是凸出的指尖一骑绝尘越跑越快，落后的凹槽几乎停滞不动——一个微米级的热涨落凸起被拉普拉斯调和场指数级放大，并不断在指尖前端再次劈裂（Tip Splitting），最终撕裂成绚丽的珊瑚树枝状分形图案！

让我们用透明严格的线性谱分析，精确算出每一根手指的指数生长率与表面张力的微观截断波长。

**定理 21.4（Hele–Shaw 流的 Saffman–Taylor 线性稳定性谱与表面张力紫外截断）**
考察二维无限窄缝中沿 $x$ 轴正方向以恒定速度 $U \in \mathbb{R}$ 平移的平直界面基态解：界面位于 $x = U t$，低粘流体（粘性 $\mu_1 \ge 0$，迁移率 $M_1 = \frac{b^2}{12\mu_1} \in (0, +\infty]$）位于左侧 $x < Ut$，高粘流体（粘性 $\mu_2 > 0$，迁移率 $M_2 = \frac{b^2}{12\mu_2}$）位于右侧 $x > Ut$（单相极限对应 $\mu_1 = 0, M_1 = +\infty, M_2 = M$）。对平直界面施加波数为 $k \in \mathbb{R} \setminus \{0\}$ 的横波微扰：
$$x_\Gamma(y, t) = U t + \varepsilon e^{\lambda(k) t} \cos(k y), \qquad |\varepsilon| \ll 1.$$
则无穷小扰动的线性化指数增长率（色散关系）精确由 **Saffman–Taylor–Chuoke 公式**给出：
$$\lambda(k) = \frac{\mu_2 - \mu_1}{\mu_2 + \mu_1}\, U |k| - \frac{b^2 \sigma}{12(\mu_1 + \mu_2)}\, |k|^3 \qquad \Big(\text{单相 }\mu_1 \to 0\text{ 极限：}\ \lambda(k) = U |k| - M \sigma |k|^3\Big). \tag{21.10}$$
由此揭示三重物理-分析机制：
1. **稳定与失稳判据**：当高粘流体推挤低粘流体（$(\mu_2 - \mu_1)U < 0$）时，对一切波数 $k \neq 0$ 恒有 $\lambda(k) < 0$，平直界面渐近指数稳定；当低粘流体推挤高粘流体（$(\mu_2 - \mu_1)U > 0$）时，长波段 $0 < |k| < k_c$ 恒有 $\lambda(k) > 0$，发生粘性指进失稳！
2. **零表面张力的紫外不适定灾难**：若忽略表面张力（$\sigma = 0$）且 $(\mu_2 - \mu_1)U > 0$，则 $\lambda(k) \propto |k| \to +\infty$（$|k| \to \infty$），初值问题在一切有限阶 Sobolev 空间 $H^s$ 中**Hadamard 强不适定**（等价于一阶伪微分后向热方程 $\partial_t \eta = c (-\Delta_y)^{1/2}\eta$）。
3. **表面张力短波截断与特征指宽选择**：当 $\sigma > 0$ 且 $(\mu_2 - \mu_1)U > 0$ 时，毛细曲率三阶色散耗散项压制一切高频短波 $|k| > k_c := \sqrt{\frac{12(\mu_2 - \mu_1)U}{b^2\sigma}}$，并唯一挑选出增长率最大的**最不稳定指进波长**：
   $$\ell_* = \frac{2\pi}{k_*} = 2\pi b \sqrt{\frac{\sigma}{4(\mu_2 - \mu_1)U}} \qquad \Big(\text{单相形式：}\ \ell_* = 2\pi\sqrt{\frac{3 M \sigma}{U}}\Big).$$

**【证明几何策略 / 标度直觉】**
为什么驱动失稳项正比于 $|k|$（一阶齐次），而表面张力稳定项恰好正比于 $|k|^3$（三阶齐次）？用傅里叶标度一眼就能看穿：在半平面 $x > Ut$ 中，沿 $y$ 方向以 $\cos(ky)$ 振荡的调和函数 $\Delta \tilde{p} = (\partial_x^2 - k^2)\tilde{p} = 0$ 在远场 $x \to +\infty$ 衰减的唯一物理分支是 $e^{-|k|(x - Ut)}\cos(ky)$！对它求一次法向导数 $-\partial_x$（即著名的 **Dirichlet-to-Neumann 算子**！）必然弹出因子 $+|k|$：
- 基态线性压降补偿项在界面微位移 $\eta$ 处产生的电势偏差正比于 $\eta$，经 Dirichlet-to-Neumann 算子映射为速度即乘以 $|k|$，给出 $+U|k|$；
- 表面张力压降 $-\sigma\kappa_\Gamma \approx +\sigma \partial_y^2 \eta$ 本身已经带了两阶切向导数 $-k^2\eta$，再经 Dirichlet-to-Neumann 算子乘以一次法向衰减率 $|k|$，整整齐齐凑出三次幂 $-|k|^3$！

**证明**：
移至以速度 $U$ 平移的运动参考系 $\tilde{x} := x - Ut$，微扰界面为 $\tilde{x} = \eta(y,t) := \varepsilon e^{\lambda t}\cos(ky)$。在基态（$\varepsilon = 0$）下，左右两相速度恒为 $(U, 0)$，由达西定律 $\mathbf{v}_j = -M_j \nabla p_j^{(0)}$（$j=1$ 对应 $\tilde{x} < 0$，$j=2$ 对应 $\tilde{x} > 0$）积分得基态压强剖面（设基态界面压强为零）：
$$p_1^{(0)}(\tilde{x}) = -\frac{U}{M_1}\tilde{x} \quad (\tilde{x} < 0), \qquad p_2^{(0)}(\tilde{x}) = -\frac{U}{M_2}\tilde{x} \quad (\tilde{x} > 0).$$
叠加 $O(\varepsilon)$ 调和压强微扰 $p_j(\tilde{x}, y, t) = p_j^{(0)}(\tilde{x}) + \varepsilon \hat{p}_j(\tilde{x}) e^{\lambda t}\cos(ky)$。由于 $\Delta p_j = 0 \implies \hat{p}_j''(\tilde{x}) - k^2 \hat{p}_j(\tilde{x}) = 0$，要求无穷远处 $|\tilde{x}| \to \infty$ 扰动有界衰减，必有：
$$\hat{p}_1(\tilde{x}) = A_1 e^{+|k|\tilde{x}} \quad (\tilde{x} < 0), \qquad \hat{p}_2(\tilde{x}) = A_2 e^{-|k|\tilde{x}} \quad (\tilde{x} > 0).$$
现在在扰动界面 $\tilde{x} = \eta(y,t)$ 上展开两个自由边界条件，保留至 $\varepsilon$ 的一阶线性项（注意单位法向 $\boldsymbol{\nu} = \frac{(1, -\partial_y\eta)}{\sqrt{1+|\partial_y\eta|^2}} = (1, 0) + O(\varepsilon)$，向右侧流体 2 凸起的平面曲率线性化为 $\kappa_\Gamma = -\frac{\partial_y^2\eta}{(1+|\partial_y\eta|^2)^{3/2}} = -\partial_y^2\eta + O(\varepsilon^3) = +\varepsilon k^2 e^{\lambda t}\cos(ky)$）：
1. **运动学法向速度连续条件**：界面自身绝对法向速度为 $V_\nu = U + \partial_t\eta + O(\varepsilon^2) = U + \varepsilon\lambda e^{\lambda t}\cos(ky)$，必须同时等于两侧流体在 $\tilde{x} = \eta$ 处的达西法向速度 $-M_j \partial_{\tilde{x}} p_j(\eta, y, t) = U - \varepsilon M_j \hat{p}_j'(0) e^{\lambda t}\cos(ky) + O(\varepsilon^2)$：
   $$\lambda = -M_1 |k| A_1 = +M_2 |k| A_2 \implies A_1 = -\frac{\lambda}{M_1 |k|}, \quad A_2 = +\frac{\lambda}{M_2 |k|}.$$
2. **毛细 Young–Laplace 压差条件**：$p_1(\eta, y, t) - p_2(\eta, y, t) = \sigma\kappa_\Gamma$。在 $\tilde{x} = 0$ 处对 $p_j^{(0)}(\eta) = -\frac{U}{M_j}\eta$ 作一阶泰勒展开代入：
   $$\left(-\frac{U}{M_1} + A_1\right) - \left(-\frac{U}{M_2} + A_2\right) = \sigma k^2.$$
将 $A_1, A_2$ 代入压差方程：
$$U\left(\frac{1}{M_2} - \frac{1}{M_1}\right) - \frac{\lambda}{|k|}\left(\frac{1}{M_1} + \frac{1}{M_2}\right) = \sigma k^2.$$
利用迁移率定义 $\frac{1}{M_j} = \frac{12\mu_j}{b^2}$ 解出 $\lambda$，两边乘以 $\frac{|k| b^2}{12(\mu_1 + \mu_2)}$，即得精确色散公式 $(21.10)$！最后在 $(\mu_2 - \mu_1)U > 0$ 且 $\sigma > 0$ 时，对三次函数 $g(\kappa) = c_1 \kappa - c_3 \kappa^3\ (\kappa = |k| > 0)$ 求导令 $g'(\kappa_*) = c_1 - 3c_3 \kappa_*^2 = 0$，即得临界截断波数 $k_c = \sqrt{c_1/c_3}$ 与最不稳定波数 $k_* = k_c / \sqrt{3}$，对应特征波长 $\ell_* = 2\pi / k_*$。证毕。 $\blacksquare$

### 21.2.5 计算实验原理：相场扩散界面法模拟径向 Hele–Shaw 树枝状粘性指进

当粘性手指从线性微小正弦纹波进入剧烈非线性演化阶段时，大振幅指尖的前端曲率变扁，局部有效毛细数增大，单根粗手指会在前端自发凹陷一分为二（**指尖劈裂 Tip Splitting**），而相邻手指之间较高的一根会屏蔽落后手指前方的压降梯度使其停止生长（**屏蔽竞争 Shielding**）。为了在固定欧拉网格上流畅捕捉多级分岔树枝而无需反复重构边界元网格（对应本章第二个计算交付物 `sec21_02_hele_shaw_viscous_fingering.py`），现代计算流体力学广泛采用**相场扩散界面模型（Phase-Field Cahn–Hilliard–Darcy Method）**！

其核心几何思想与第 18 章斑图相场法一脉相承：引入光滑序参量 $\phi(x,y,t) \in [-1, 1]$（$\phi = +1$ 代表注入的低粘水相，$\phi = -1$ 代表外围高粘油相，自由界面被厚度为 $\epsilon \ll 1$ 的光滑双曲正切过渡层包裹）。将可变迁移率插值为 $M(\phi) = \frac{1}{\mu(\phi)}$（其中粘性对比度 $\mu(\phi) = \frac{1+\phi}{2}\mu_1 + \frac{1-\phi}{2}\mu_2$，例如粘性比 $\mu_2/\mu_1 = 50$），中心小圆孔注入源设为平滑高斯体积源 $S_{\text{inj}}(x,y)$，求解耦合系统：
$$\begin{cases}
-\nabla\cdot\big(M(\phi)\nabla p\big) = S_{\text{inj}}(x,y), \qquad \mathbf{v} = -M(\phi)\nabla p, \\
\partial_t \phi + \mathbf{v}\cdot\nabla\phi = \gamma_{\text{mob}} \Delta\mu_{\text{chem}} + S_{\text{inj}}(x,y), \qquad \mu_{\text{chem}} = \epsilon^{-1}(\phi^3 - \phi) - \epsilon\Delta\phi,
\end{cases}$$
（在毛细表面张力弱对偶耦合下还可在达西动量中加入 Korteweg 毛细体力 $-\tilde{\sigma}\mu_{\text{chem}}\nabla\phi$；当渐近厚度 $\epsilon \to 0$ 时，匹配渐近展开严格收敛回带表面张力截断的经典尖锐界面 Hele–Shaw 方程 $(21.9)$！）。以下给出其核心伪谱-预处理共轭梯度（PCG）耦合步进代码逻辑：

```python
import numpy as np
from scipy.sparse.linalg import LinearOperator, cg

def step_hele_shaw_phase_field(phi, K2, Kx, Ky, S_inj, dt, eps=0.015,
                               mu1=0.02, mu2=1.0, gamma_ch=2e-4, sigma_cap=5e-3):
    """二维周期盒 [-pi, pi]^2 上径向注入 Hele-Shaw 粘性指进相场法单步演化核"""
    N = phi.shape[0]
    phi_hat = np.fft.fft2(phi)
    lap_phi = np.fft.ifft2(-K2 * phi_hat).real
    # 化学势 mu_chem = (phi^3 - phi)/eps - eps * Delta phi (编码等效表面张力)
    mu_chem = (phi**3 - phi) / eps - eps * lap_phi
    phi_x = np.fft.ifft2(1j * Kx * phi_hat).real
    phi_y = np.fft.ifft2(1j * Ky * phi_hat).real

    # 1. 变迁移率椭圆压强方程: -div(M(phi) grad p) = S_inj - div(M * sigma * mu_chem * grad phi)
    phi_clip = np.clip(phi, -1.0, 1.0)
    M = 1.0 / (0.5 * (1.0 + phi_clip) * mu1 + 0.5 * (1.0 - phi_clip) * mu2)
    cap_fx, cap_fy = M * sigma_cap * mu_chem * phi_x, M * sigma_cap * mu_chem * phi_y
    div_cap = np.fft.ifft2(1j * Kx * np.fft.fft2(cap_fx) + 1j * Ky * np.fft.fft2(cap_fy)).real
    rhs_p = S_inj - np.mean(S_inj) + div_cap  # 零均值相容性修正

    def apply_var_elliptic(p_flat):
        p_hat = np.fft.fft2(p_flat.reshape(N, N))
        px = np.fft.ifft2(1j * Kx * p_hat).real
        py = np.fft.ifft2(1j * Ky * p_hat).real
        div_Mp = np.fft.ifft2(1j * Kx * np.fft.fft2(M * px) + 1j * Ky * np.fft.fft2(M * py)).real
        return (-div_Mp + 1e-8 * p_flat.reshape(N, N)).ravel()

    p_sol, _ = cg(LinearOperator((N*N, N*N), matvec=apply_var_elliptic), rhs_p.ravel(), rtol=1e-6)
    p_hat = np.fft.fft2(p_sol.reshape(N, N))
    vx = -M * (np.fft.ifft2(1j * Kx * p_hat).real - sigma_cap * mu_chem * phi_x)
    vy = -M * (np.fft.ifft2(1j * Ky * p_hat).real - sigma_cap * mu_chem * phi_y)

    # 2. 半隐式傅里叶伪谱推进相场对流-四阶 Cahn-Hilliard 表面张力正则化方程
    adv_nl = -(vx * phi_x + vy * phi_y) + S_inj * (1.0 - phi_clip)
    nl_hat = np.fft.fft2(adv_nl) - gamma_ch * K2 * np.fft.fft2((phi**3 - phi) / eps)
    phi_new = np.fft.ifft2((phi_hat + dt * nl_hat) / (1.0 + dt * gamma_ch * eps * K2**2)).real
    return phi_new, p_sol.reshape(N, N), vx, vy
```

![图 21.5：Hele–Shaw 指尖等压线挤压机制、Saffman–Taylor 色散谱与径向树枝状粘性指进演化](./img/fig_21_5.png)

*图 21.5 Hele–Shaw 窄缝流的 Saffman–Taylor 粘性指进机制与径向树枝分形演化。(a) 线性色散关系 $(21.10)$ 揭示低粘推高粘（$U>0$）在无表面张力时遭遇全频段紫外失稳，而表面张力 $\sigma > 0$ 通过 $-M\sigma|k|^3$ 截断高频短波并选出主导指宽 $\ell_* = 2\pi/k_*$。(b) 物理机制：微凸指尖在前方调和油相中扮演“避雷针”密集挤压等压线，增大局部达西速度形成正反馈放大。(c) 二维相场模拟（粘性比 $\mu_2/\mu_1 = 50$）完整重现径向注入水泡从花瓣萌芽、指尖二分劈裂到长短枝屏蔽竞争的分形生长全过程。*

---

## 21.3 障碍问题的最优 $C^{1,1}$ 正则性：为什么薄膜绝不会折角离开障碍物，却在切离处曲率跳变？

### 21.3.1 椭圆自举阶梯的突然刹车：无穷阶光滑障碍上的正则性天花板

回望第 5 章 §5.5 与第 13 章 §13.1–§13.2，线性椭圆偏微分方程最令人陶醉的奇迹莫过于**内部自发磨光与自举阶梯（Bootstrap Ladder）**：对于无约束泊松方程 $-\Delta u = f$，只要源项 $f \in C^\infty(\Omega)$（乃至实解析 $C^\omega(\Omega)$），哪怕我们最初只在粗糙的有限能量空间 $H^1(\Omega)$ 里找到了弱解，差商能量估计与 Schauder 理论也会像自动扶梯一样把 $u$ 一路送上 $H^2 \to H^3 \to \cdots \to C^\infty(\Omega)$ 乃至实解析的云端！

现在，让我们向障碍问题发问：设下方刚性鹅卵石是一块用激光抛光到极致、由简单多项式给出的**实解析障碍物**（如 $\psi(x) = 1 - |x|^2 \in C^\omega(\Omega)$），外力完全为零 $f \equiv 0$，容器边界 $\partial\Omega$ 亦为完美圆球。绷在其上的唯一平衡态弹性橡皮膜 $u(x)$ 会属于 $C^\infty(\Omega)$ 吗？退一步讲，它至少能做到二阶连续可微 $u \in C^2(\Omega)$ 吗？

答案是一声震耳欲聋的“**不**”！在自由边界问题中，未知区域耦合为解的光滑性筑起了一道全宇宙不可逾越的硬天花板——**最优 $C^{1,1}$ 正则性（Optimal $C^{1,1}$ Regularity）**！
- **好消息（下限保证）**：橡皮膜绝不会以尖锐的折角（Kink）离开石头表面——它的一阶梯度 $\nabla u$ 在跨越自由边界 $\Gamma(u)$ 时不仅连续，而且局部 Lipschitz 连续（即 $\nabla u \in C_{\mathrm{loc}}^{0,1}(\Omega)$，二阶弱导数矩阵 $D^2 u \in L_{\mathrm{loc}}^\infty(\Omega)$ 本质有界）；
- **坏消息（上限封顶）**：在切离石面的自由边界 $\Gamma(u)$ 两侧，橡皮膜的二阶导数（曲率）**必然发生非零阶跃跳变**！因此哪怕输入数据实解析，非平凡障碍解也**永远跨不进 $C^2(\Omega)$ 的大门**，$C^{1,1}(\Omega) = W^{2,\infty}(\Omega)$ 正是物理定律允许的最高光滑等级！

### 21.3.2 一维精确解剖：为什么折角浪费能量，而曲率跳变不可避免？

为了在一分钟内彻底看穿“一阶必相切、二阶必跳变”的变分灵魂，让我们亲手解出 `outline.md` 指定的一维标杆模型：在对称区间 $\Omega = (-2, 2)$ 上，固定两端接地弦 $u(-2) = u(2) = 0$，下方放置光滑抛物线刚性障碍 $\psi(x) = 1 - x^2$，极小化弦拉伸 Dirichlet 能量 $\mathcal{E}(v) := \frac{1}{2}\int_{-2}^2 |v'(x)|^2\,dx$。

**命题 21.1（一维抛物线障碍极小能量弦的精确解与 $C^{1,1}$ 天花板）**
在闭凸集 $\mathcal{K} = \{v \in H_0^1((-2,2)) : v(x) \ge 1 - x^2\}$ 上极小化 $\mathcal{E}(v)$ 的唯一解由分片光滑偶函数给出：
$$u(x) = \begin{cases}
1 - x^2, & |x| \le x_*, \\[4pt]
(4 - 2\sqrt{3})(2 - |x|), & x_* < |x| \le 2,
\end{cases} \qquad \text{其中唯一切离自由边界点为 } x_* := 2 - \sqrt{3} \approx 0.2679.$$
该解满足 $u \in C^{1,1}([-2,2])$，在自由边界 $x = \pm x_*$ 处一阶导数严格连续相切 $u'(\pm x_*) = \mp(4 - 2\sqrt{3})$，但二阶导数发生幅值为 $2$ 的不连续阶跃跳变：
$$u''(x) = -2\,\mathbf{1}_{(-x_*, x_*)}(x) \in L^\infty((-2,2)) \setminus C^0([-2,2]), \qquad \text{故 } u \notin C^2([-2,2]).$$

**【证明几何策略 / 标度直觉】**
为什么极小能量弦在离开抛物线的瞬间绝不产生折角？让我们从**微观局部削角省能**与**宏观形状变分导数**两个视角双向夹击：
1. **微观削角几何**：假设某候选弦在离开点 $x_0 \in (0, 1)$ 处出现斜率跳变，左斜率为贴石斜率 $k_- = \psi'(x_0) = -2x_0$，右斜率为悬空直线斜率 $k_+$。首先，$k_+ < k_-$ 绝无可能，否则在 $x_0$ 右侧紧邻处弦立刻刺穿抛物线（$u(x) < \psi(x)$）违背容许性！其次，若 $k_+ > k_-$（形成一个开口向上的“V”字形凹折角），我们在微小区间 $[x_0 - \delta, x_0 + \delta]$（$0 < \delta \ll 1$）上把凹折角直接拉直成连接两端点 $u(x_0 - \delta)$ 与 $u(x_0 + \delta)$ 的短割线 $\tilde{u}(x)$！核验两个惊人事实：
   - **高度更高不碰石**：在 $x_0$ 处，割线中点高度为 $\frac{1}{2}\big[u(x_0-\delta) + u(x_0+\delta)\big] = \psi(x_0) + \frac{k_+ - k_-}{2}\delta - \frac{1}{2}\delta^2$。因为一阶正增益 $\frac{k_+ - k_-}{2}\delta > 0$ 在 $\delta \to 0^+$ 时严格统治二阶负余项 $-\frac{1}{2}\delta^2$，整段割线在 $[x_0-\delta, x_0+\delta]$ 上严格悬于抛物线之上，100% 合法！
   - **能量立省 $O(\delta)$**：由二次函数 $s \mapsto s^2$ 的严格凸性（Jensen 不等式），在长度 $2\delta$ 上用平均斜率 $\frac{k_- + k_+}{2}$ 替代左右折半斜率 $k_-, k_+$，立即节省梯度平方能：
     $$\mathcal{E}(u) - \mathcal{E}(\tilde{u}) = \frac{\delta}{4}(k_+ - k_-)^2 + O(\delta^2) > 0!$$
   只要有折角，拿熨斗把折角抹平一点点就能白赚正能量！因此真实平衡态在切离处必须一阶光滑相切 $k_+ = k_-$！
2. **二阶曲率为何必跳变**：在贴合区 $|x| < x_*$ 内，弦被死死摁在弯曲的鹅卵石上，曲率被迫等于石面曲率 $\psi''(x) = -2$；一旦跨过切点 $|x| > x_*$ 腾空而起，没有外力拉扯的一维弹性弦只能绷成笔直切线，曲率瞬间清零 $u''(x) = 0$！石头的曲率是 $-2$，直线的曲率是 $0$——两者在切离点迎头相撞，没有任何过渡缓冲区，二阶导数除了跳变别无选择！

**证明**：
由唯一性与问题偶对称性（若 $u(x)$ 为解，则 $u(-x)$ 亦为解，故 $u(-x) = u(x)$）及悬空区内 $u'' = 0$ 为仿射线段、贴合区连通包含顶点 $x = 0$，我们只需在单参数对称试验族 $\{u_\xi\}_{\xi \in [0, 1]}$ 中寻优：在 $[0, \xi]$ 上令 $u_\xi(x) = 1 - x^2$，在 $[\xi, 2]$ 上令 $u_\xi(x) = \frac{1 - \xi^2}{2 - \xi}(2 - x)$。

先检验容许性 $u_\xi \ge \psi$：在 $[\xi, 2]$ 上，直线 $u_\xi$ 位于严格凹函数 $\psi(x) = 1 - x^2$ 上方，**当且仅当**直线在左端点 $\xi$ 处的右斜率不低于抛物线切线斜率：
$$u_\xi'(\xi^+) = -\frac{1 - \xi^2}{2 - \xi} \ge -2\xi = \psi'(\xi) \iff \xi^2 - 4\xi + 1 \le 0 \iff \xi \in [2 - \sqrt{3},\, 1].$$
对任意合法参数 $\xi \in [2 - \sqrt{3}, 1]$，直接计算右半区间能量 $E_{\mathrm{half}}(\xi) := \frac{1}{2}\int_0^2 |u_\xi'(x)|^2\,dx$ 及其关于自由边界位置 $\xi$ 的形状变分导数：
$$\begin{aligned}
E_{\mathrm{half}}(\xi) &= \frac{1}{2}\int_0^\xi (-2x)^2\,dx + \frac{1}{2}\int_\xi^2 \left(-\frac{1 - \xi^2}{2 - \xi}\right)^2 dx = \frac{2}{3}\xi^3 + \frac{(1 - \xi^2)^2}{2(2 - \xi)}, \\
\frac{d E_{\mathrm{half}}}{d\xi}(\xi) &= 2\xi^2 + \frac{-4\xi(1-\xi^2)(2-\xi) + (1-\xi^2)^2}{2(2-\xi)^2} = \frac{1}{2}\left(2\xi - \frac{1 - \xi^2}{2 - \xi}\right)^2 = \frac{1}{2}\Big(u_\xi'(\xi^-) - u_\xi'(\xi^+)\Big)^2!
\end{aligned} \tag{21.11}$$
请凝视 $(21.11)$ 右端那个完美平方项：**自由边界位置移动的边际能量变化率，精确等于切离点两侧斜率跳变之差的平方的一半**！当 $\xi \in (2 - \sqrt{3}, 1]$ 时，$\frac{d E_{\mathrm{half}}}{d\xi}(\xi) = \frac{(\xi^2 - 4\xi + 1)^2}{2(2-\xi)^2} > 0$ 严格递增，故最小能量唯一在左端相切点 $\xi = x_* = 2 - \sqrt{3}$ 处达到！在 $x = x_*$ 处，由 $1 - x_*^2 = 4\sqrt{3} - 6$ 与 $2 - x_* = \sqrt{3}$ 算得悬空直线斜率幅值恰为 $\frac{1 - x_*^2}{2 - x_*} = 4 - 2\sqrt{3} = 2x_*$。直接代入验证可知该 $u$ 满足互补三联律 $(21.3)$，由定理 21.1 唯一性知其即为全局唯一弱解。证毕。 $\blacksquare$

![图 21.6：一维抛物线障碍精确解——折角削平省能几何、一阶相切斜率与二阶曲率阶跃三联图](./img/fig_21_6.png)

*图 21.6 一维抛物线障碍问题精确变分解与最优 $C^{1,1}$ 正则性天花板解剖。(a) 唯一极小能量弦 $u(x)$ 在对称切点 $\pm x_* = \pm(2-\sqrt{3})$ 处以相切姿态离开障碍物 $\psi(x)=1-x^2$；内插框直观揭示任何延迟切离产生的向上凹折角均可通过微割线削平在不触碰石面的前提下严格降低 Dirichlet 能量。(b) 一阶导数 $u'(x)$ 为全局连续的分段线性折线（$C^{0,1}$）。(c) 二阶导数 $u''(x)$ 在贴合曲率 $-2$ 与悬空零曲率 $0$ 之间发生阶跃跳变，宣告 $C^{1,1}$ 是障碍问题不可逾越的光滑度上限。*

### 21.3.3 跨越 Calderón–Zygmund 奇异积分鸿沟：高维最优 $C^{1,1}$ 正则性定理

在一维世界里，“$-\Delta u = -u'' \in L^\infty$”本身就已经等价于 $u \in C^{1,1}$！然而一旦踏入真实的高维空间 $n \ge 2$，一道令人胆寒的分析天堑骤然横亘在眼前！

回想第 13 章 §13.2 的核心警示：在二维及更高维空间中，**拉普拉斯有界 $\Delta u \in L^\infty(\Omega)$ 绝对推不出全二阶 Hessian 矩阵有界 $D^2 u \in L^\infty(\Omega)$**！例如在第 13 章构造的二维反例 $v(x_1, x_2) = (x_1^2 - x_2^2)\ln(-\ln|x|)$ 中，$\Delta v$ 在原点附近不仅有界甚至连续，但其纯二阶导数 $\partial_{x_1}^2 v$ 与 $-\partial_{x_2}^2 v$ 却在原点双双冲向 $\pm\infty$ 互相抵消！经典的 Calderón–Zygmund 奇异积分理论告诉我们，$\Delta u \in L^\infty(\Omega)$ 至多只能推出对一切有限指数 $1 < p < \infty$ 有 $u \in W_{\mathrm{loc}}^{2,p}(\Omega)$（进而由 Morrey 嵌入得 $u \in C_{\mathrm{loc}}^{1,\gamma}(\Omega),\ \forall \gamma \in (0,1)$），却在最关键的端点 $p = \infty$（$\gamma = 1$，即 $C^{1,1}$）处戛然而止！

在障碍问题中，由于跨过未知自由边界 $\Gamma(u)$ 时 $-\Delta u$ 恰恰经历从 $-\Delta\psi$ 到 $f$ 的**不连续阶跃跳变**（连 Hölder 连续性 $C^{0,\gamma}$ 都没有，Schauder 理论同样彻底失效！），为什么高维弹性膜偏偏不会在自由边界附近扭出对数发散的马鞍奇点，而能奇迹般锁定全部二阶混合导数 $\|D^2 u\|_{L^\infty} < \infty$（Frehse 1972；Brezis–Kinderlehrer 1974；Caffarelli 1998）？

答案藏在**单侧几何约束 $u \ge \psi$ 赋予接触点的上下调和平均值夹逼刚性**之中！下面我们结合**平滑弹簧罚函数逼近（Penalization Method）**与 **Caffarelli 二次脱离包络技巧**，给出这一现代非线性椭圆里程碑定理最透明、最完整的严格证明。

**引理 21.1（接触集二次脱离包络引理 / Quadratic Detachment Lemma）**
设 $B_R(x_0) \subset \mathbb{R}^n$，$\psi \in C^{1,1}(\overline{B_R(x_0)})$，记其二阶导数算子范数上界为 $M := \operatorname{ess\,sup}_{x \in B_R(x_0)} \|D^2\psi(x)\|_{\mathrm{op}} < \infty$。设函数 $u \in W^{2,p}(B_R(x_0)) \cap C^1(\overline{B_R(x_0)})\ (p > n)$ 满足单侧约束 $u \ge \psi$、双边拉普拉斯有界 $0 \le -\Delta u \le n M$ a.e. 于 $B_R(x_0)$，且中心点为接触点 $u(x_0) = \psi(x_0)$。记障碍在 $x_0$ 处的一阶切超平面为 $L_{x_0}(x) := \psi(x_0) + \nabla\psi(x_0)\cdot(x - x_0)$，则对一切半径 $r \in (0, R]$ 及一切 $x \in B_{r/2}(x_0)$，恒成立纯维度常数控制的**二次脱离夹逼估计**：
$$\big| u(x) - L_{x_0}(x) \big| \le 2^n M r^2, \qquad \text{从而} \quad 0 \le u(x) - \psi(x) \le \left(2^n + \frac{1}{2}\right) M r^2. \tag{21.14}$$

**证明**：
在球 $B_r(x_0)$ 内，由 Taylor 积分余项定理及 $\|D^2\psi\|_{\mathrm{op}} \le M$，障碍与切平面偏差满足 $|\psi(x) - L_{x_0}(x)| \le \frac{M}{2}|x - x_0|^2 \le \frac{M}{2}r^2$。构造非负平移辅助函数：
$$v(x) := u(x) - L_{x_0}(x) + \frac{M}{2}r^2, \qquad x \in B_r(x_0).$$
注意 $v$ 在 $B_r(x_0)$ 上同时具备两条黄金性质：
1. **非负上调和性控制球均值上界**：因 $u(x) \ge \psi(x) \ge L_{x_0}(x) - \frac{M}{2}r^2$，故在 $B_r(x_0)$ 内处处有 $v(x) \ge 0$！又因仿射函数 $\Delta L_{x_0} = 0$，故 $-\Delta v = -\Delta u \ge 0$ a.e.（$v$ 为上调和函数）。对 $v$ 应用第 5 章 §5.2 的**上调和球体平均值单调不等式**（球心值高于球均值！），并注意在接触中心 $u(x_0) = \psi(x_0) = L_{x_0}(x_0)$：
   $$\fint_{B_r(x_0)} v(y)\,dy \le v(x_0) = \frac{M}{2}r^2!$$
2. **抛物面补偿下调和性翻转逐点上界**：再叠加一个正曲率二次补偿项构造 $\tilde{v}(x) := v(x) + \frac{M}{2}|x - x_0|^2 \ge v(x) \ge 0$。计算其拉普拉斯，利用 $-\Delta u \le n M$ 及 $\Delta\big(\frac{1}{2}|x - x_0|^2\big) = n$，立得：
   $$\Delta \tilde{v}(x) = \Delta u(x) + n M \ge 0 \quad \text{a.e. in } B_r(x_0)!$$
   即 $\tilde{v}$ 在 $B_r(x_0)$ 内摇身变为**非负下调和函数**（点值低于球均值）！任取内球点 $x \in B_{r/2}(x_0)$，以 $x$ 为心、$r/2$ 为半径的小球满足 $B_{r/2}(x) \subset B_r(x_0)$ 且体积比 $|B_r(x_0)| / |B_{r/2}(x)| = 2^n$。由下调和球体平均值不等式结合第 1 步均值界，一行夹死逐点最大值：
   $$0 \le v(x) \le \tilde{v}(x) \le \fint_{B_{r/2}(x)} \tilde{v}(y)\,dy \le 2^n \fint_{B_r(x_0)} \left(v(y) + \frac{M}{2}r^2\right)dy \le 2^n \left(\frac{M}{2}r^2 + \frac{M}{2}r^2\right) = 2^n M r^2!$$
代回 $u(x) - L_{x_0}(x) = v(x) - \frac{M}{2}r^2 \in [-\frac{M}{2}r^2,\, (2^n - \frac{1}{2})M r^2]$，立即得出 $(21.14)$。证毕。 $\blacksquare$

握紧引理 21.1 这把利剑，高维最优 $C^{1,1}$ 正则性定理便如庖丁解牛般迎刃而解！

**定理 21.5（障碍问题的内部最优 $C^{1,1}$ 正则性定理）**
设 $\Omega \subset \mathbb{R}^n$ 为有界开集，障碍 $\psi \in C^{1,1}(\Omega)$，外力 $f \in C^{0,1}(\Omega)$，且 $u \in \mathcal{K}$ 为椭圆变分不等式 $(21.1)$ 的唯一弱解。则 $u$ 必属于局部最优空间 $C_{\mathrm{loc}}^{1,1}(\Omega) = W_{\mathrm{loc}}^{2,\infty}(\Omega)$！具体地，对任意紧子集 $\Omega' \Subset \Omega$（记边界安全距离 $\delta := \operatorname{dist}(\Omega', \partial\Omega) > 0$，并在包含 $\Omega'$ 的中转紧邻域 $\Omega'' := \{x \in \Omega : \operatorname{dist}(x, \Omega') < \delta/2\}$ 上度量范数），存在仅依赖于空间维数 $n$ 的普适常数 $C(n) > 0$，使得全二阶导数满足先验估计：
$$\|D^2 u\|_{L^\infty(\Omega')} \le C(n)\left( \frac{1}{\delta^2}\|u - \psi\|_{L^\infty(\Omega'')} + \|D^2\psi\|_{L^\infty(\Omega'')} + \Big(1 + \delta + \frac{1}{\delta}\Big)\|f\|_{C^{0,1}(\Omega'')} \right). \tag{21.13}$$

**【证明几何策略 / 标度直觉】**
证明分为完美衔接的三幕剧：
- **第一幕（消去外力源项）**：既然 $f \in C^{0,1}$ 是 Lipschitz 连续的（因而是 Hölder 连续 $C^{0,\gamma}$），我们先在局部球上解一个标准无约束泊松方程 $-\Delta\Phi = f$，由第 13 章 §13.2 的 Schauder 估计知 $\Phi \in C^{2,\gamma}$ 极其光滑！令 $\tilde{u} = u - \Phi,\ \tilde{\psi} = \psi - \Phi \in C^{1,1}$，外力 $f$ 瞬间人间蒸发，问题完全归结为齐次情形 $f \equiv 0$！
- **第二幕（微观弹簧床垫罚函数锁定 $\Delta u \in L^\infty$）**：为了把粗糙的 $H^1$ 弱解先抬升到引理 21.1 所需的 $W^{2,p} \cap C^1$ 台阶，我们在刚性石头表面铺一层刚度为 $1/\varepsilon$ 的光滑单向弹簧床垫——罚函数 $\beta_\varepsilon(u_\varepsilon - \psi)$（当薄膜高于石头时不施力 $\beta_\varepsilon = 0$；当薄膜微陷入石头 $s < 0$ 时向上猛推 $-\beta_\varepsilon(s) = -s/\varepsilon > 0$），求解光滑半线性椭圆方程：
  $$-\Delta u_\varepsilon + \beta_\varepsilon(u_\varepsilon - \psi) = 0. \tag{21.12}$$
  在陷入最深点 $x_{\min}$（$u_\varepsilon - \psi$ 局部极小点）应用经典二阶极值判据 $\Delta(u_\varepsilon - \psi)(x_{\min}) \ge 0$，一行代数直接锁死最大弹簧反力 $0 \le -\beta_\varepsilon \le n\|D^2\psi\|_{L^\infty}$（与弹簧硬度 $1/\varepsilon \to \infty$ 丝毫无涉！），从而由 Calderón–Zygmund 定理白赚 $W_{\mathrm{loc}}^{2,p}$ 与 $C_{\mathrm{loc}}^{1,\gamma}$ 强收敛！
- **第三幕（悬空球谐波重标度抵消 $d^2 / d^2 = 1$）**：任取悬空区内的点 $y \in \Omega_+(u)$，测量它到自由边界的距离 $d := \operatorname{dist}(y, \Lambda(u))$，取最近的自由边界接触点 $x_0 \in \Gamma(u)$（$|y - x_0| = d$）。一方面，在球 $B_d(y) \subset \Omega_+(u)$ 内，$u - L_{x_0}$ 是**纯正的调和函数**，第 5 章 §5.5 内部导数估计给出 $|D^2 u(y)| \le \frac{C_n}{d^2}\sup_{B_d(y)} |u - L_{x_0}|$（当靠近自由边界 $d \to 0$ 时分母 $d^{-2}$ 看似要爆炸！）；但另一方面，因为 $B_d(y) \subset B_{2d}(x_0)$，引理 21.1 刚刚证出分子在接触点 $x_0$ 周围恰好按 $O(d^2)$ 二次压扁！分子 $d^2$ 与分母 $d^2$ 当场约消得干干净净，$|D^2 u(y)| \le C(n) M$ 一致有界直至自由边界每一寸角落！

**证明**：
**第一步（局部化与消源化归）**：覆以半径为 $R_0 = \delta/4$ 的有限球族覆盖 $\Omega'$，不失一般性只需在同心球 $B_{4r_0}(z_0) \subset \Omega''$（$r_0 = \delta/16$）上证明中心球 $B_{r_0}(z_0)$ 上的 $D^2 u$ 界。在 $B_{4r_0}(z_0)$ 上取零边值泊松解 $-\Delta\Phi = f,\ \Phi|_{\partial B_{4r_0}(z_0)} = 0$。因 $f \in C^{0,1} \hookrightarrow C^{0, 1/2}$，由第 13 章 §13.2 内部 Schauder $C^{2,1/2}$ 估计知在 $B_{3r_0}(z_0)$ 上 $\|D^2\Phi\|_{L^\infty} + r_0^{-2}\|\Phi\|_{L^\infty}$ 由 $\|f\|_{C^{0,1}}$ 控制。将 $u, \psi$ 同时减去 $\Phi$ 后，新解在 $B_{3r_0}(z_0)$ 上满足外力恒为零（$\tilde{f} \equiv 0$）的障碍问题，故以下在 $B_{3r_0}(z_0)$ 上径设 $f \equiv 0$。进一步，通过标准帽子磨光核 $\psi_\eta = \psi * \rho_\eta \in C^\infty$ 逼近（保持 $\|D^2\psi_\eta\|_{L^\infty} \le \|D^2\psi\|_{L^\infty} =: M$，且由定理 21.1 稳定性 $u_\eta \to u$ 一致收敛），只需对光滑 $\psi \in C^\infty(\overline{B_{3r_0}})$ 导出仅依赖 $M$ 与 $\|u - \psi\|_{L^\infty}$ 的一致 $D^2 u$ 估计，最后令 $\eta \downarrow 0$ 利用弱星紧性闭环。

**第二步（平滑罚函数逼近导出 $0 \le -\Delta u \le n M$ 与 $W_{\mathrm{loc}}^{2,p}$ 正则性）**：在球 $B := B_{3r_0}(z_0)$ 上（利用 $u \in C(\bar{B})$，固定边界值为已知连续函数 $u|_{\partial B} \ge \psi|_{\partial B}$；若 $u|_{\partial B}$ 仅 $H^{1/2}$ 亦可先磨光边值），选取光滑单调递增凸罚函数 $\beta_\varepsilon \in C^\infty(\mathbb{R})$（$\varepsilon > 0$）：当 $s \ge 0$ 时 $\beta_\varepsilon(s) = 0$；当 $s \le -\varepsilon$ 时 $\beta_\varepsilon(s) = \frac{s + \varepsilon/2}{\varepsilon}$；在 $(-\varepsilon, 0)$ 内平滑过渡满足 $\beta_\varepsilon' \ge 0,\ \beta_\varepsilon'' \ge 0$（注意此时单向排斥力 $-\beta_\varepsilon(s) \ge 0$ 为非负单调递减凹函数！）。由第 12 章单调算子变分法（极小化严格凸光滑泛函 $\int_B \big[\frac{1}{2}|\nabla w|^2 + B_\varepsilon(w - \psi)\big]\,dx$，其中 $B_\varepsilon' = \beta_\varepsilon$）及第 13 章自举阶梯，半线性方程 $(21.12)$ $-\Delta u_\varepsilon + \beta_\varepsilon(u_\varepsilon - \psi) = 0\ (u_\varepsilon|_{\partial B} = u|_{\partial B})$ 存在唯一光滑解 $u_\varepsilon \in C^\infty(B) \cap C(\bar{B})$。

现在考察差函数 $w_\varepsilon := u_\varepsilon - \psi$ 在闭球 $\bar{B}$ 上的最小值点 $x_{\min} \in \bar{B}$：
- 若 $w_\varepsilon(x_{\min}) \ge 0$，则在全球 $\bar{B}$ 上 $w_\varepsilon \ge 0$，从而 $-\beta_\varepsilon(w_\varepsilon) \equiv 0$；
- 若 $w_\varepsilon(x_{\min}) < 0$，因边界上 $w_\varepsilon|_{\partial B} = (u - \psi)|_{\partial B} \ge 0$，最小值点**必然落在开球内部 $x_{\min} \in B$**！在内部极小点处，微积分极值条件给出 Hessian 半正定 $D^2 w_\varepsilon(x_{\min}) \ge 0 \implies \Delta u_\varepsilon(x_{\min}) \ge \Delta\psi(x_{\min}) \ge -n M$。因 $s \mapsto -\beta_\varepsilon(s)$ 单调不增，全球最大弹簧反力恰在 $x_{\min}$ 处达到：
  $$0 \le \max_{\bar{B}}\big(-\beta_\varepsilon(u_\varepsilon - \psi)\big) = -\beta_\varepsilon\big(w_\varepsilon(x_{\min})\big) = -\Delta u_\varepsilon(x_{\min}) \le -\Delta\psi(x_{\min}) \le n M!$$
故对一切 $\varepsilon > 0$，在 $B$ 上恒有 **$0 \le -\Delta u_\varepsilon \le n M$**！由第 13 章 §13.2 的 Calderón–Zygmund 内部 $W^{2,p}$ 估计，对任意 $p \in (n, \infty)$，$\{u_\varepsilon\}$ 在 $W^{2,p}(B_{5r_0/2}(z_0))$ 中一致有界，结合紧嵌入 $W^{2,p} \Subset C^{1,\gamma}$ 抽取子列令 $\varepsilon \downarrow 0$：在 $\{u_\varepsilon - \psi < -\delta_1\}$ 上 $-\beta_\varepsilon \to +\infty$ 与有界性矛盾，故极限 $\bar{u} \ge \psi$；对任意 $v \in \mathcal{K}_B$，将 $(21.12)$ 乘以 $v - u_\varepsilon$ 分部积分并利用单调性 $\beta_\varepsilon(w_\varepsilon)(v - u_\varepsilon) \le 0$（当 $w_\varepsilon \ge 0$ 时 $\beta_\varepsilon(w_\varepsilon) = 0$；当 $w_\varepsilon < 0 \le v - \psi$ 时 $\beta_\varepsilon(w_\varepsilon) \le 0$ 而 $v - u_\varepsilon = (v - \psi) - w_\varepsilon > 0$，故乘积恒非正！），移到右端即得 $\int_B \nabla u_\varepsilon \cdot \nabla(v - u_\varepsilon)\,dx = -\int_B \beta_\varepsilon(w_\varepsilon)(v - u_\varepsilon)\,dx \ge 0$，令 $\varepsilon \downarrow 0$ 证得 $\bar{u}$ 满足变分不等式，由唯一性 $\bar{u} = u \in W^{2,p}(B_{5r_0/2}(z_0)) \cap C^1(\overline{B_{2r_0}(z_0)})$ 且满足 $0 \le -\Delta u \le n M$ a.e.！

*(顺带一提：若对光滑罚方程 $(21.12)$ 沿任意单位方向 $\mathbf{e} \in \mathbb{S}^{n-1}$ 求两次导数，利用 $-\beta_\varepsilon'' \le 0$ 得出 $-\Delta(\partial_{\mathbf{e}\mathbf{e}}^2 u_\varepsilon - \partial_{\mathbf{e}\mathbf{e}}^2\psi) + \beta_\varepsilon'(w_\varepsilon)(\partial_{\mathbf{e}\mathbf{e}}^2 u_\varepsilon - \partial_{\mathbf{e}\mathbf{e}}^2\psi) = -\beta_\varepsilon''(w_\varepsilon)(\partial_{\mathbf{e}} w_\varepsilon)^2 + \Delta\partial_{\mathbf{e}\mathbf{e}}^2\psi$，配光滑截断乘子用极值原理亦可导出二阶导数单侧下界——这正是经典的 **Bernstein 二阶壁垒技巧**，可推广至完全非线性算子；而在当前拉普拉斯情形下，引理 21.1 给出了更直接无需四阶导数 $\Delta\partial_{\mathbf{e}\mathbf{e}}^2\psi$ 的精确估计！)*

**第三步（结合引理 21.1 完成全二阶导数 $L^\infty$ 封顶）**：考察中心球 $B_{r_0}(z_0)$：
1. 在接触集 $\Lambda(u) \cap B_{r_0}(z_0) = \{u = \psi\} \cap B_{r_0}(z_0)$ 上，因 $u - \psi \in W^{2,p}$ 在零水平集上几乎处处一阶与二阶弱导数均为零（Stampacchia 截断引理），故几乎处处有 $D^2 u = D^2\psi$，即 $\|D^2 u\|_{L^\infty(\Lambda \cap B_{r_0})} \le M$。
2. 任取悬空区内的点 $y \in \Omega_+(u) \cap B_{r_0}(z_0)$，记 $y$ 到接触集的距离为 $d := \operatorname{dist}(y, \Lambda(u)) > 0$：
   - **近自由边界情形（$d \le \frac{1}{4}r_0$）**：取最近的接触点 $x_0 \in \Lambda(u)$ 使 $|y - x_0| = d$。此时 $x_0 \in B_{5r_0/4}(z_0)$，故以 $x_0$ 为心、$r = 4d \le r_0$ 为半径的球完全落在安全区内：$B_{4d}(x_0) \subset B_{9r_0/4}(z_0)$！对接触点 $x_0$ 与半径 $r = 4d$ 应用引理 21.1 的 $(21.14)$，在包含悬空球 $B_d(y) \subset B_{2d}(x_0)$ 上成立：
     $$\sup_{x \in B_d(y)} \big|u(x) - L_{x_0}(x)\big| \le \sup_{x \in B_{2d}(x_0)} \big|u(x) - L_{x_0}(x)\big| \le 2^n M (4d)^2 = 16 \cdot 2^n M d^2.$$
     而在开球 $B_d(y) \subset \Omega_+(u)$ 内部，$\Delta u = 0$，故差值 $h(x) := u(x) - L_{x_0}(x)$ 为 $B_d(y)$ 上的**经典调和函数**！应用第 5 章 §5.5 的调和函数内部二阶导数球尺度估计：
     $$\big|D^2 u(y)\big| = \big|D^2 h(y)\big| \le \frac{C_2(n)}{d^2} \sup_{B_d(y)} |h| \le \frac{C_2(n)}{d^2} \cdot \big(16\cdot 2^n M d^2\big) = 16 \cdot 2^n C_2(n)\, M!$$
   - **远离自由边界情形（$d > \frac{1}{4}r_0$）**：此时整个固定半径球 $B_{r_0/4}(y) \subset \Omega_+(u)$ 完全悬空，故 $\tilde{h}(x) := u(x) - \big[\psi(y) + \nabla\psi(y)\cdot(x - y)\big]$ 在 $B_{r_0/4}(y)$ 上严格调和！在 $B_{r_0/4}(y)$ 上 $|\tilde{h}(x)| \le |u(x) - \psi(x)| + |\psi(x) - L_y(x)| \le \|u - \psi\|_{L^\infty} + \frac{M}{32}r_0^2$，再次应用半径 $r_0/4$ 的调和二阶导数估计立得 $|D^2 u(y)| = |D^2\tilde{h}(y)| \le \frac{16 C_2(n)}{r_0^2}\|u - \psi\|_{L^\infty} + \frac{C_2(n)}{2} M$。

合并悬空区与接触集估计，便证得 $D^2 u \in L^\infty(B_{r_0}(z_0))$（从而 $\nabla u \in W^{1,\infty} = C^{0,1}$，即 $u \in C_{\mathrm{loc}}^{1,1}(\Omega)$）以及精确估计 $(21.13)$。证毕。 $\blacksquare$

---

## 21.4 自由边界本身光滑吗？Caffarelli 吹胀几何与奇异点精细分层

### 21.4.1 几何发问与局部归一化：非退化曲率为何是自由边界光滑的生命线？

在 `§21.3` 攻克了解本身的最优 $C^{1,1}$ 正则性之后，我们终于来到了整座自由边界圣殿最险峻也最璀璨的主峰：**解 $u(x)$ 停止在 $C^{1,1}$ 了，但分隔接触集 $\Lambda(u)$ 与非接触集 $\Omega_+(u)$ 的那条自由边界 $\Gamma(u) = \partial\Omega_+(u) \cap \Omega$ 本身，是不是一张光滑的 $(n-1)$ 维超曲面？**

在莽撞下结论之前，先看一个令人脊背发凉的**退化病态反例**！
根据实分析经典的 **Whitney 延拓定理**，任意给定欧氏空间 $\Omega \subset \mathbb{R}^n$ 中一个奇形怪状的紧子集 $K \subset \Omega$——哪怕 $K$ 是豪斯多夫维数非整数的**康托尔分形尘埃（Cantor Dust）**或处处不可导的**科赫雪花曲线（Koch Snowflake）**——都存在一个无穷阶光滑的非正函数 $\psi \in C^\infty(\Omega)$，满足在 $K$ 上 $\psi(x) = 0$，而在 $\Omega \setminus K$ 上严格为负 $\psi(x) < 0$！现在考虑外力 $f \equiv 0$、边界值 $g \equiv 0$、以这个光滑函数 $\psi \le 0$ 为障碍物的弹性膜问题：显然平坦零函数 $u(x) \equiv 0$ 满足 $u \ge \psi$ 且 $-\Delta u = 0$，故 $u \equiv 0$ 就是唯一精确解！但请看它的接触集 $\Lambda(u) = \{u = \psi\} = \{\psi = 0\} = K$——**哪怕障碍物 $\psi \in C^\infty$ 无穷阶光滑，自由边界竟然可以长成全宇宙任意恶魔般的分形集**！

为什么会出现这种灾难？检视刚才那个反例在接触集 $K$ 上的受力情况：为了让光滑非正函数 $\psi \le 0$ 在分形集 $K$ 上取最大值 $0$，在 $K$ 的一切聚集点处不仅 $\nabla\psi = \mathbf{0}$，连二阶曲率 $-\Delta\psi$ 都退化为零！换言之，石头在接触边缘根本没有向上提供严格的支撑压力，薄膜只是“似碰非碰”地虚浮在平坦石面上，任何风吹草动都能画出任意分形图案。

因此，要让自由边界拥有真正的微分几何结构，物理与数学都要求鹅卵石在自由边界附近具有**严格正的向上有效支撑曲率（非退化条件 Non-degeneracy Hypothesis）**：
$$f_{\mathrm{eff}}(x) := -\Delta\psi(x) - f(x) \ge \lambda_0 > 0!$$
现在实施极其简洁的**高度差扣除变换**：记薄膜悬于障碍物上方的净离地间隙高度为
$$w(x) := u(x) - \psi(x) \ge 0.$$
由定理 21.5，若 $\psi \in C^2$（甚至实解析），则 $w \in C_{\mathrm{loc}}^{1,1}(\Omega)$；接触集化为零水平集 $\Lambda(w) = \{w = 0\}$（在其上自动有 $w = 0$ 且 $\nabla w = \mathbf{0}$！），悬空区为正水平集 $\Omega_+(w) = \{w > 0\}$，自由边界为 $\Gamma(w) = \partial\{w > 0\} \cap \Omega$。在悬空区 $\{w > 0\}$ 内，因 $-\Delta u = f$，净间隙 $w$ 满足 $\Delta w = \Delta u - \Delta\psi = -\Delta\psi - f = f_{\mathrm{eff}}(x) > 0$！为将 Caffarelli 吹胀几何的核心思想展现得清澈见底，我们在局部单位球 $B_1 \subset \mathbb{R}^n$ 内聚焦于常数有效曲率归一化模型 $f_{\mathrm{eff}}(x) \equiv 1$（对于一般光滑 $f_{\mathrm{eff}} \in C^{0,\gamma}$ 且 $f_{\mathrm{eff}}(x_0) > 0$，在小尺度放大 $x = x_0 + ry,\ r \to 0$ 下变系数 $f_{\mathrm{eff}}(x_0 + ry) \to f_{\mathrm{eff}}(x_0)$ 自动冻结为正常数，全部分析骨架一脉相承）：

$$\begin{cases}
w \in C^{1,1}(B_1), \quad w \ge 0 & \text{in } B_1, \\
\Delta w = 1 & \text{in } \Omega_+(w) := \{x \in B_1 : w(x) > 0\}, \\
w = 0,\ \nabla w = \mathbf{0} & \text{on } \Lambda(w) := \{x \in B_1 : w(x) = 0\},
\end{cases} \qquad \text{即 }\ \Delta w = \mathbf{1}_{\{w > 0\}} \text{ a.e. in } B_1! \tag{21.15}$$

### 21.4.2 Caffarelli 非退化引理与二次吹胀放大镜

站在一个自由边界点 $x_0 \in \Gamma(w)$ 上，我们想用高倍显微镜放大观察 $\Gamma(w)$ 在无穷小尺度 $r \downarrow 0$ 下的切锥轮廓。该选多少倍的纵向放大倍率？

一方面，既然 $w \in C^{1,1}(B_1)$（设 $\|D^2 w\|_{L^\infty(B_1)} \le C_0$），且在自由边界点 $x_0 \in \Gamma(w) \subset \Lambda(w)$ 处同时有 $w(x_0) = 0$ 与 $\nabla w(x_0) = \mathbf{0}$，沿径向积分两次立刻给出**二次增长上界**：
$$0 \le w(x) \le \frac{C_0}{2}|x - x_0|^2, \qquad \forall x \in B_r(x_0).$$
这提示我们：唯一有望看到非零极限图像的显微镜，是按**抛物/二次缩放律**定义 **Caffarelli 二次吹胀簇（Quadratic Blow-up Family）**：

$$w_{x_0, r}(y) := \frac{w(x_0 + r y)}{r^2}, \qquad y \in B_{1/r}(0)\quad (r > 0). \tag{21.17}$$

检验 $(21.17)$ 对控制方程 $(21.15)$ 的尺度对称性：链式法则给出 $\nabla_y w_{x_0, r}(y) = \frac{1}{r}\nabla_x w(x_0 + ry)$ 与 $D_y^2 w_{x_0, r}(y) = D_x^2 w(x_0 + ry)$！这意味着吹胀函数族 $\{w_{x_0, r}\}_{r > 0}$ 不仅**精确保持方程不变**（$\Delta_y w_{x_0, r} = \mathbf{1}_{\{w_{x_0, r} > 0\}}$），而且**精确保持最优 $C^{1,1}$ 半范一致有界**（$\|D_y^2 w_{x_0, r}\|_{L^\infty} = \|D_x^2 w\|_{L^\infty} \le C_0$，外加 $w_{x_0, r}(0) = 0,\ \nabla_y w_{x_0, r}(0) = \mathbf{0}$）！由 Arzelà–Ascoli 紧性定理，对任意趋于零的尺度序列 $r_k \downarrow 0$，必存在子列使 $w_{x_0, r_k}$ 在全空间 $\mathbb{R}^n$ 的任意紧子集上以 $C^{1,\gamma}_{\mathrm{loc}}(\mathbb{R}^n)$（及弱星 $W_{\mathrm{loc}}^{2,\infty}(\mathbb{R}^n)$）收敛到某个全局极限函数 $w_0 : \mathbb{R}^n \to [0, \infty)$！

**慢着！这里潜伏着一个致命陷阱**：万一真实间隙 $w(x)$ 在 $x_0$ 附近实际是以四次方 $O(r^4)$ 甚至无穷阶平坦 $e^{-1/r^2}$ 极其缓慢地脱离障碍物呢？如果真是那样，除以 $r^2$ 取极限 $r \downarrow 0$ 后，我们将得到恒等于零的废片 **$w_0(y) \equiv 0$**——显微镜镜头一片漆黑，自由边界信息彻底蒸发！

Luis Caffarelli（1977）用一段仅需六行、却堪称神迹的极值原理论证彻底击碎了这一担忧：**只要有效曲率 $\Delta w = 1 > 0$，薄膜在任何自由边界点周围的小球里，都绝不可能压得比标准球面对称抛物面 $\frac{1}{2n}r^2$ 更扁**！

**引理 21.2（Caffarelli 极值原理非退化引理 / Non-Degeneracy Lemma）**
设 $w$ 满足归一化局部障碍方程 $(21.15)$（一般地，在 $\Omega_+(w)$ 内满足 $\Delta w \ge \lambda_0 > 0$）。则对闭包 $\overline{\Omega_+(w)}$ 中的**每一个点** $\bar{x} \in \overline{\Omega_+(w)}$（特别地，对**每一个自由边界点** $x_0 \in \Gamma(w)$！）以及一切满足 $\overline{B_r(\bar{x})} \subset B_1$ 的小球半径 $r > 0$，恒成立精确的普适二次增长下界：
$$\sup_{\partial B_r(\bar{x})} w = \sup_{B_r(\bar{x})} w \ge \frac{1}{2n} r^2 \qquad \Big(\text{一般 }\Delta w \ge \lambda_0\text{ 情形下界为 }\frac{\lambda_0}{2n}r^2\Big). \tag{21.16}$$
由此保证：围绕任意 $x_0 \in \Gamma(w)$ 的任何吹胀极限 $w_0 = \lim_{r_k\downarrow 0} w_{x_0, r_k}$ 必为定义在全空间 $\mathbb{R}^n$ 上的**非平凡全局障碍解**（$\Delta w_0 = \mathbf{1}_{\{w_0 > 0\}}$ a.e. 于 $\mathbb{R}^n$），满足对一切 $R > 0$ 有 $\sup_{B_R(0)} w_0 \ge \frac{1}{2n}R^2 > 0$，且原点严格留在吹胀自由边界上：$0 \in \Gamma(w_0)$！

**证明**：
1. 先取严格位于悬空区内部的一点 $x_1 \in \Omega_+(w)$（故点值严格为正：**$w(x_1) > 0$**！），使 $\overline{B_r(x_1)} \subset B_1$。
2. 在开集 $U := \Omega_+(w) \cap B_r(x_1)$ 上构造减去标准径向二次抛物面的比较函数：
   $$h(x) := w(x) - \frac{1}{2n}|x - x_1|^2, \qquad x \in \bar{U}.$$
3. 在悬空开集 $U$ 内部，$\Delta w = 1$，而 $\Delta\big(\frac{1}{2n}|x - x_1|^2\big) = \frac{2n}{2n} = 1$，两者精确相消：**$\Delta h = 1 - 1 = 0$**（若一般情形 $\Delta w \ge \lambda_0$，则 $\Delta\big(w - \frac{\lambda_0}{2n}|x-x_1|^2\big) \ge 0$ 下调和）！
4. 由第 5 章 §5.2 调和（下调和）函数的弱极值原理，$h$ 在 $\bar{U}$ 上的最大值必在拓扑边界 $\partial U$ 上取到；而因 $x_1 \in U$，必有：
   $$\max_{\partial U} h \ge h(x_1) = w(x_1) - 0 > 0!$$
5. 现在审视 $\partial U$ 的两块组成部分 $\partial U \subset \big(\Gamma(w) \cap \overline{B_r(x_1)}\big) \cup \big(\overline{\Omega_+(w)} \cap \partial B_r(x_1)\big)$：
   - 在自由边界部分 $\Gamma(w) \cap \overline{B_r(x_1)}$ 上，因 $w = 0$，故 $h(x) = -\frac{1}{2n}|x - x_1|^2 \le 0$！这意味着**严格正的最大值绝无可能落在自由边界 $\Gamma(w)$ 上**！
   - 因此，在外球壳部分 $\partial B_r(x_1)$ 上必存在至少一点 $x_* \in \partial B_r(x_1)$ 使得 $h(x_*) > 0$，即：
     $$w(x_*) - \frac{1}{2n}|x_* - x_1|^2 = w(x_*) - \frac{1}{2n}r^2 > 0 \implies \sup_{\partial B_r(x_1)} w \ge w(x_*) > \frac{1}{2n}r^2!$$
6. 最后，任取自由边界点 $x_0 \in \Gamma(w) = \partial\Omega_+(w) \cap B_1$，根据闭包定义可选取一列内部悬空点 $x_m \in \Omega_+(w)$ 收敛于 $x_0$（$x_m \to x_0$）。由 $w$ 的一致连续性对 $\sup_{\partial B_r(x_m)} w > \frac{1}{2n}r^2$ 取极限 $m \to \infty$，立得 $\sup_{\partial B_r(x_0)} w \ge \frac{1}{2n}r^2$；再注意到在全球 $B_1$ 上 $\Delta w = \mathbf{1}_{\{w>0\}} \ge 0$（$w$ 全局下调和），故 $\sup_{B_r(x_0)} w = \sup_{\partial B_r(x_0)} w \ge \frac{1}{2n}r^2$。至于吹胀极限 $w_0 = \lim_{r_k\downarrow 0} w_{x_0, r_k}$：一方面对每个 $R > 0$，$\sup_{B_R(0)} w_0 = \lim_{r_k\downarrow 0} r_k^{-2}\sup_{B_{r_k R}(x_0)} w \ge \frac{1}{2n}R^2 > 0$ 保证在原点任意小邻域内都有 $\{w_0 > 0\}$ 的点，结合 $w_0(0) = 0$ 即得 $0 \in \Gamma(w_0)$；另一方面在开集 $\{w_0 > 0\}$ 内一致正性蕴含对充分大 $k$ 有 $w_{x_0, r_k} > 0 \implies \Delta w_{x_0, r_k} = 1$，分布极限保持 $\Delta w_0 = 1$ 于 $\{w_0 > 0\}$，在 $\{w_0 = 0\}$ 上几乎处处 $\Delta w_0 = 0$。证毕。 $\blacksquare$

![图 21.7：自由边界二次夹逼包络（上界与非退化下界）与 Caffarelli 二次吹胀放大镜几何图](./img/fig_21_7.png)

*图 21.7 自由边界附近的二次增长双向夹逼与 Caffarelli 二次吹胀显微几何。(a) 最优 $C^{1,1}$ 正则性从上方给出二次包络 $\frac{C_0}{2}r^2$，而极值原理非退化引理 21.2 从下方保证小球球壳峰值不低于 $\frac{1}{2n}r^2$，彻底排除四次或更高阶平坦退化。(b) 在恰当的抛物重标度放大镜 $w_{x_0, r}(y) = r^{-2}w(x_0+ry)$ 下，弯曲的局部自由边界随 $r \downarrow 0$ 逐级展平，非退化收敛于非平凡二次齐次吹胀切锥 $w_0(y)$。*

### 21.4.3 Weiss 单调能量公式与吹胀切锥的精确二分法

引理 21.2 保证了吹胀放大镜绝不黑屏，但接踵而至的第二个核心难题是：**当尺度 $r \to 0^+$ 时，吹胀极限 $w_0(y)$ 会不会长成极其复杂的弯曲波浪，甚至沿不同子列 $r_k \downarrow 0$ 变幻出截然不同的轮廓？**

在现代几何分析中（正如我们将在第 22 章极小曲面面积比单调公式、第 23 章 §23.4 平均曲率流 Huisken 高斯单调公式以及第 25 章 §25.4 Ricci 流 Perelman $\mathcal{W}$-熵单调公式中反复领略到的那样），制服多尺度混沌的终极神器永远是**单调性公式（Monotonicity Formula）**！1999 年，Georg Weiss 为障碍问题发现了一个结构精妙绝伦的尺度重整化能量泛函 $\mathcal{W}(r; w, x_0)$：它沿着放大半径 $r$ 的导数**恒等于球面上“偏离二次齐次性误差”的完全平方积分**！

**定理 21.6（Weiss 单调能量公式与吹胀极限二次齐次性）**
设 $w \in C^{1,1}(B_1)$ 为归一化局部障碍问题 $(21.15)$ 的解，$x_0 \in \Gamma(w)$ 为任意自由边界点（满足 $B_{r_0}(x_0) \subset B_1$）。对 $r \in (0, r_0)$，定义 **Weiss 修正能量泛函**：
$$\begin{aligned}
\mathcal{W}(r; w, x_0) &:= \frac{1}{r^{n+2}}\int_{B_r(x_0)} \left(\frac{1}{2}|\nabla w(x)|^2 + w(x)\right)dx - \frac{1}{r^{n+3}}\int_{\partial B_r(x_0)} w(x)^2\,dS(x) \\
&= \int_{B_1(0)} \left(\frac{1}{2}|\nabla w_{x_0, r}(y)|^2 + w_{x_0, r}(y)\right)dy - \int_{\partial B_1(0)} w_{x_0, r}(y)^2\,dS(y).
\end{aligned} \tag{21.18}$$
则函数 $r \mapsto \mathcal{W}(r; w, x_0)$ 在 $(0, r_0)$ 上绝对连续且**单调不减**，其精确径向导数恒等式为：
$$\begin{aligned}
\frac{d}{dr}\mathcal{W}(r; w, x_0) &= \frac{1}{r}\int_{\partial B_1(0)} \big|y \cdot \nabla w_{x_0, r}(y) - 2 w_{x_0, r}(y)\big|^2\,dS(y) \\
&= \frac{1}{r^{n+4}}\int_{\partial B_r(x_0)} \big|(x - x_0)\cdot\nabla w(x) - 2 w(x)\big|^2\,dS(x) \ge 0!
\end{aligned} \tag{21.19}$$
因此，单调极限（称为点 $x_0$ 处的 **Weiss 能量密度**）$\Theta(x_0) := \lim_{r \downarrow 0} \mathcal{W}(r; w, x_0) > -\infty$ 唯一存在，且围绕 $x_0$ 的**每一个吹胀极限 $w_0 : \mathbb{R}^n \to [0, \infty)$ 必然是全空间上的正二次齐次函数（2-Homogeneous Function）**：
$$w_0(\lambda y) = \lambda^2 w_0(y), \qquad \forall y \in \mathbb{R}^n,\ \forall \lambda > 0.$$

**【证明几何策略 / 标度直觉】**
为什么在自然体积重标度能量 $\int_{B_1} (\frac{1}{2}|\nabla w_r|^2 + w_r)\,dy$ 后面精准减去一倍单位球面平方积分 $\int_{\partial B_1} w_r^2\,dS$，就能让导数配成完美平方？这是**诺特标度对称生成元（Noether Scaling Generator）**的杰作！对二次重标度族 $w_r(y) = r^{-2} w(x_0 + ry)$ 关于尺度参数 $r$ 求导，链式法则算出的无穷小生成元恰为 $\partial_r w_r(y) = \frac{1}{r}\big(y\cdot\nabla w_r(y) - 2 w_r(y)\big)$——括号里正是衡量 $w_r$ 是否二次齐次的欧拉算子亏损 $\mathcal{D}_r := y\cdot\nabla w_r - 2 w_r$！对体积能量求导分部积分时，内部块因欧拉-拉格朗日互补律 $(-\Delta w_r + 1)\partial_r w_r = 0$ 奇迹般全军覆没，只剩下球面边界项 $\int_{\partial B_1} (\partial_{\boldsymbol{\nu}} w_r)(\partial_r w_r)\,dS$；而在单位球面上外法向恰好就是位置向量 $\boldsymbol{\nu} = y$，故 $\partial_{\boldsymbol{\nu}} w_r = \mathcal{D}_r + 2 w_r$，展开乘积瞬间拆出 $\frac{1}{r}\int_{\partial B_1} \mathcal{D}_r^2\,dS$ 加上全导数 $\frac{d}{dr}\int_{\partial B_1} w_r^2\,dS$！

**证明**：
为书写清爽，平移坐标设 $x_0 = 0 \in \Gamma(w)$，简记 $w_r(y) := w_{0,r}(y) = r^{-2}w(ry)$。由 $(21.18)$ 第二行换元等价式（$x = ry,\ dx = r^n dy,\ dS(x) = r^{n-1}dS(y),\ \nabla_x w(ry) = r \nabla_y w_r(y)$），注意到 $w \in C^{1,1}$ 保证 $r \mapsto w_r \in H^1(B_1)$ 局部 Lipschitz 连续，且径向尺度导数为：
$$\partial_r w_r(y) = \frac{d}{dr}\big(r^{-2} w(ry)\big) = r^{-2} y\cdot\nabla w(ry) - 2 r^{-3} w(ry) = \frac{1}{r}\Big(y\cdot\nabla w_r(y) - 2 w_r(y)\Big) =: \frac{1}{r}\mathcal{D}_r(y).$$
先对体积能量部分关于 $r$ 求导并在单位球 $B_1$ 上执行 Green 分部积分（单位球面外法向为 $\boldsymbol{\nu} = y$）：
$$\begin{aligned}
\frac{d}{dr}\int_{B_1}\left(\frac{1}{2}|\nabla w_r|^2 + w_r\right)dy &= \int_{B_1}\big(\nabla w_r \cdot \nabla(\partial_r w_r) + \partial_r w_r\big)\,dy \\
&= \int_{\partial B_1} (\partial_{\boldsymbol{\nu}} w_r)(\partial_r w_r)\,dS + \int_{B_1} \big(-\Delta w_r + 1\big)(\partial_r w_r)\,dy.
\end{aligned}$$
审视右端最后一个球体积分：在非接触开集 $\{w_r > 0\}$ 上，$\Delta w_r = 1$，故第一个因式 $-\Delta w_r + 1 = 0$；在接触闭集 $\{w_r = 0\}$ 上，$w_r = 0$ 且 $\nabla w_r = \mathbf{0}$，故第二个因式 $\partial_r w_r = \frac{1}{r}(y\cdot\nabla w_r - 2w_r) = 0$！因此被积函数在全球 $B_1$ 上恒等于零！
再将球面法向导数改写为 $\partial_{\boldsymbol{\nu}} w_r = y\cdot\nabla w_r = \mathcal{D}_r + 2 w_r$，代入球面积分：
$$\begin{aligned}
\int_{\partial B_1} (\partial_{\boldsymbol{\nu}} w_r)(\partial_r w_r)\,dS &= \int_{\partial B_1} (\mathcal{D}_r + 2 w_r)\frac{\mathcal{D}_r}{r}\,dS \\
&= \frac{1}{r}\int_{\partial B_1} |\mathcal{D}_r|^2\,dS + \int_{\partial B_1} 2 w_r(\partial_r w_r)\,dS = \frac{1}{r}\int_{\partial B_1} |\mathcal{D}_r|^2\,dS + \frac{d}{dr}\int_{\partial B_1} w_r^2\,dS.
\end{aligned}$$
将最后一项移至等号左侧，一字不差证得单调恒等式 $(21.19)$！

现在证明任何吹胀极限 $w_0 = \lim_{r_k\downarrow 0} w_{r_k}$（在 $C_{\mathrm{loc}}^{1,\gamma}(\mathbb{R}^n)$ 中收敛）必为二次齐次函数。因 $|w_r(y)| \le \frac{C_0}{2}|y|^2$ 且 $|\nabla w_r(y)| \le C_0 |y|$，$(21.18)$ 对一切 $r > 0$ 一致下有界：$\mathcal{W}(r; w, 0) \ge -C(n, C_0) > -\infty$，故单调极限 $\Theta(0) := \lim_{r\downarrow 0} \mathcal{W}(r; w, 0)$ 为有限实数。对任意尺度比 $\sigma > 0$，注意到复合重标度关系 $(w_{r_k})_\sigma(y) = \sigma^{-2} w_{r_k}(\sigma y) = w_{\sigma r_k}(y)$！将 $(21.19)$ 在区间 $[\sigma_1, \sigma_2]\ (0 < \sigma_1 < \sigma_2)$ 上对 $w_{r_k}$ 积分并令 $k \to \infty$：
$$\begin{aligned}
\int_{\sigma_1}^{\sigma_2} \frac{d\sigma}{\sigma}\int_{\partial B_1} \big|y\cdot\nabla (w_0)_\sigma(y) - 2 (w_0)_\sigma(y)\big|^2\,dS(y) &= \lim_{k\to\infty} \Big[\mathcal{W}(\sigma_2 r_k; w, 0) - \mathcal{W}(\sigma_1 r_k; w, 0)\Big] \\
&= \Theta(0) - \Theta(0) = 0!
\end{aligned}$$
由被积函数连续非负性，对一切 $\sigma > 0$ 与 $y \in \partial B_1$（进而由缩放遍及全空间 $z = \sigma y \in \mathbb{R}^n$）恒有 $z \cdot \nabla w_0(z) = 2 w_0(z)$！沿从原点出发的射线积分欧拉齐次微分方程 $\frac{d}{d\lambda}\big(\lambda^{-2} w_0(\lambda z)\big) = 0$，即证 $w_0(\lambda z) = \lambda^2 w_0(z)$。证毕。 $\blacksquare$

那么，定义在全空间 $\mathbb{R}^n$ 上、以原点为自由边界点（$0 \in \Gamma(w_0)$）、非负二次齐次的全局障碍解 $\Delta w_0 = \mathbf{1}_{\{w_0 > 0\}}$ 究竟长什么样？

Caffarelli（1977）首先确立了一条深刻的**吹胀凸性原理（Convexity of Blow-ups）**：尽管有限尺度下的净间隙 $w = u - \psi$ 在远离接触集处未必是凸函数，但在自由边界点 $x_0 \in \Gamma(w)$ 周围半径 $r$ 的微球内，Hessian 矩阵 $D^2 w$ 的最小特征值负部满足对数衰减估计 $\inf_{B_r(x_0)} \lambda_{\min}(D^2 w) \ge -\frac{C}{|\ln r|}$！因此一旦取完吹胀极限 $r \downarrow 0$，一切负曲率杂质尽数涤荡干净——**任何全局吹胀极限 $w_0 \in C_{\mathrm{loc}}^{1,1}(\mathbb{R}^n)$ 在整个 $\mathbb{R}^n$ 上必然是严格意义下的凸函数（$D^2 w_0 \ge 0$ a.e.）**！

一旦获知 $w_0 \ge 0$ 全局凸且二次齐次，全宇宙所有可能的微观自由边界切锥便在一瞬间坍缩为**非黑即白的精确二分法（Exact Blow-up Dichotomy）**，甚至连 Weiss 能量密度 $\Theta(x_0)$ 都呈现出犹如量子力学能级般的**精确 $1 : 2$ 离散量子化跳变**！

**定理 21.7（吹胀切锥精确二分法与能量量子化间隙定理）**
设 $w_0 \in C_{\mathrm{loc}}^{1,1}(\mathbb{R}^n)$ 为自由边界点 $x_0 \in \Gamma(w)$ 处的任意二次齐次凸吹胀极限（满足 $w_0 \ge 0,\ 0 \in \Gamma(w_0)$ 及 $\Delta w_0 = \mathbf{1}_{\{w_0 > 0\}}$ a.e. 于 $\mathbb{R}^n$），记单位球体积 $\omega_n := |B_1(0)|$。则 $w_0$ **有且仅有以下两种互斥的几何形态**，且由点 $x_0$ 处的 Weiss 能量密度 $\Theta(x_0) = \lim_{r\downarrow 0} \mathcal{W}(r; w, x_0)$ 唯一区分：

$$\text{要么 }\begin{cases}
w_0(y) = \dfrac{1}{2}(y \cdot \mathbf{e})_+^2\ (\mathbf{e} \in \mathbb{S}^{n-1}), \\[4pt]
\Theta(x_0) = \Theta_{\mathrm{reg}} := \dfrac{\omega_n}{8(n+2)};
\end{cases} \quad \text{要么 }\begin{cases}
w_0(y) = \dfrac{1}{2} y^\top A y\ (A^\top = A \ge 0,\ \operatorname{tr}A = 1), \\[4pt]
\Theta(x_0) = 2\Theta_{\mathrm{reg}} = \dfrac{\omega_n}{4(n+2)}!
\end{cases} \tag{21.20}$$

1. **第一类：正则自由边界点（Regular Point，$\Theta(x_0) = \Theta_{\mathrm{reg}}$）**：吹胀接触锥 $\Lambda(w_0) = \{y \in \mathbb{R}^n : y\cdot\mathbf{e} \le 0\}$ 恰好占据**整整一半欧氏空间**（接触集在 $x_0$ 处的渐近 Lebesgue 体积密度为 $\frac{1}{2}$），薄膜从平坦超平面 $\{y\cdot\mathbf{e} = 0\}$ 单侧呈半抛物楔形平滑切离！
2. **第二类：奇异自由边界点（Singular Point，$\Theta(x_0) = 2\Theta_{\mathrm{reg}}$）**：吹胀接触锥 $\Lambda(w_0) = \ker(A)$ 退化为一个维数 $k = \dim\ker(A) \in \{0, 1, \dots, n-1\}$ 的**低维线性子空间**（接触集在 $x_0$ 处的渐近 Lebesgue 体积密度骤降为 $0$！），薄膜从接触薄片或细针的**两侧同时对称向上翘起**成纯二次多项式！

**【证明几何策略 / 标度直觉】**
这个定理的证明是调和分析、谱几何与凸几何珠联璧合的典范！因为 $w_0 \ge 0$ 是凸函数且二次齐次，它的零水平集（吹胀接触集）$\Lambda(w_0) = \{w_0 = 0\}$ 必定是一个以原点为顶点的**闭凸锥**！对一个闭凸锥而言，拓扑上只有两种命运：
- **命运 A（内点为空 $\operatorname{int}\Lambda(w_0) = \emptyset$）**：凸集没有内点意味着它被压扁在某个超平面内部，**Lebesgue 测度为零**！于是 $\Delta w_0 = \mathbf{1}_{\{w_0 > 0\}} = 1$ 在**全空间 $\mathbb{R}^n$ 几乎处处成立**！减去 $\frac{1}{2n}|y|^2$ 后便是一个二阶导数全局有界的整空间调和函数，第 5 章 §5.5 的 **Liouville 定理**一锤定音迫使 $D^2 w_0 \equiv A$ 为常对称半正定矩阵！
- **命运 B（内点非空 $\operatorname{int}\Lambda(w_0) \neq \emptyset$）**：接触锥张开了一个实实在在的立体角开球 $B_\delta(\boldsymbol{\tau}_0) \subset \Lambda(w_0)$！此时对开球内任意方向 $\boldsymbol{\tau}$ 求方向导数 $-\partial_{\boldsymbol{\tau}} w_0$，凸性迫使它在悬空锥 $U$ 内**恒非负**、**一阶齐次**且**调和**，限制在单位球面区域 $D = U \cap \mathbb{S}^{n-1}$ 上恰为球面拉普拉斯 $-\Delta_{\mathbb{S}^{n-1}}$ 对应于特征值 $\lambda = n - 1$ 的**正 Dirichlet 本征函数**！召唤第 9 章 §9.2 **Courant 基态本征空间一维单重性定理**：既然整整一个 $n$ 维开球方向的偏导数都挤在同一个一维基态空间里，梯度 $\nabla w_0$ 的所有分量必定两两成常数比例，函数瞬间降维成单变量一维问题，唯一解出半空间楔形 $\frac{1}{2}(y\cdot\mathbf{e})_+^2$！

**证明**：
**第一步（分类闭凸接触锥 $\Lambda(w_0)$）**：因 $w_0 : \mathbb{R}^n \to [0, \infty)$ 为凸二次齐次函数，$\Lambda(w_0) = \{w_0 = 0\}$ 为闭凸锥。分两种情形讨论：

- **情形 1：$\operatorname{int}\Lambda(w_0) = \emptyset$**。任何内部为空的闭凸集必包含于某个 $(n-1)$ 维超平面中，故三维/高维体积 $|\Lambda(w_0)| = 0$。因此 $\Delta w_0 = \mathbf{1}_{\{w_0 > 0\}} = 1$ 在 $\mathcal{D}'(\mathbb{R}^n)$ 中成立（由 Weyl 引理，$w_0 - \frac{1}{2n}|y|^2$ 为 $\mathbb{R}^n$ 上的光滑调和函数）！对每个指标对 $(i,j)$，二阶偏导数 $\partial_{ij}^2 w_0$ 是全空间 $\mathbb{R}^n$ 上的**有界调和函数**（$\|\partial_{ij}^2 w_0\|_{L^\infty(\mathbb{R}^n)} \le C_0$）。由第 5 章 §5.5 的 **Liouville 定理**，$\partial_{ij}^2 w_0 \equiv A_{ij}$ 必为常数！结合 $w_0(0) = 0,\ \nabla w_0(0) = \mathbf{0}$、凸性 $D^2 w_0 \ge 0$ 及 $\Delta w_0 = \operatorname{tr}(A) = 1$，立得 $w_0(y) = \frac{1}{2}y^\top A y$（注：即便 $A > 0$ 严格正定使 $\Lambda(w_0) = \{0\}$ 仅含原点单点，因在二维及高维 $n \ge 2$ 中 $\{w_0 > 0\} = \mathbb{R}^n \setminus \{0\}$ 的拓扑边界仍为 $\{0\}$，故依然满足 $0 \in \Gamma(w_0)$，对应 $k = \dim\ker A = 0$ 的孤立针尖触点！）。

- **情形 2：$\operatorname{int}\Lambda(w_0) \neq \emptyset$**。此时存在单位向量 $\boldsymbol{\tau}_0$ 及开球 $B_\delta(\boldsymbol{\tau}_0) \subset \Lambda(w_0)\ (\delta > 0)$。任取 $\boldsymbol{\tau} \in B_\delta(\boldsymbol{\tau}_0)$ 及任意射线步长 $t > 0$，因锥性有 $t\boldsymbol{\tau} \in \Lambda(w_0) \implies w_0(t\boldsymbol{\tau}) = 0$。对凸函数 $w_0$ 在任意点 $y \in \mathbb{R}^n$ 写出支撑切平面不等式 $w_0(t\boldsymbol{\tau}) - w_0(y) \ge \nabla w_0(y)\cdot(t\boldsymbol{\tau} - y)$，利用欧拉齐次关系 $y\cdot\nabla w_0(y) = 2 w_0(y)$ 整理得：
  $$t\,\partial_{\boldsymbol{\tau}} w_0(y) \le w_0(y), \qquad \forall t > 0.$$
  两端同除以 $t$ 并令 $t \to +\infty$，立得在全空间 $\mathbb{R}^n$ 上恒有 **$v_{\boldsymbol{\tau}}(y) := -\partial_{\boldsymbol{\tau}} w_0(y) \ge 0$**！
  现在任取非空悬空集 $\Omega_+(w_0) = \{w_0 > 0\}$ 的一个连通分支 $U$（它也是开锥，记球面截口为连通开集 $D := U \cap \mathbb{S}^{n-1}$）。在开集 $U$ 内部，$\Delta w_0 \equiv 1$，故 $v_{\boldsymbol{\tau}} = -\partial_{\boldsymbol{\tau}} w_0$ 在 $U$ 内**严格调和**（$\Delta v_{\boldsymbol{\tau}} = 0$）、**一阶正齐次**（$v_{\boldsymbol{\tau}}(r\theta) = r\phi_{\boldsymbol{\tau}}(\theta)$），且在锥边界 $\partial U \subset \Lambda(w_0)$ 上因 $w_0 \in C^{1,1}$ 有 $v_{\boldsymbol{\tau}}|_{\partial U} = 0$！将拉普拉斯展开为球极坐标 $\Delta(r\phi_{\boldsymbol{\tau}}) = r^{-1}\big(\Delta_{\mathbb{S}^{n-1}}\phi_{\boldsymbol{\tau}} + (n-1)\phi_{\boldsymbol{\tau}}\big) = 0$，可知每个非零的 $\phi_{\boldsymbol{\tau}} \ge 0$ 都是连通球面域 $D$ 上算子 $-\Delta_{\mathbb{S}^{n-1}}$ 对应于特征值 $\lambda = n - 1$ 的**非负零边值本征函数**！
  根据第 9 章 §9.2 **Courant 节线域与基态单重性定理**，连通域上恒正的零边值本征函数只能属于一维基态特征空间 $\operatorname{span}\{\phi_*\}$！这意味着线性映射 $\boldsymbol{\tau} \mapsto \phi_{\boldsymbol{\tau}}|_D$ 在开球 $B_\delta(\boldsymbol{\tau}_0)$（张成整个 $\mathbb{R}^n$！）上的取值全部共线于同一个标量函数 $\phi_*$，即在开锥 $U$ 内存在常单位向量 $\mathbf{e} \in \mathbb{S}^{n-1}$ 使得 $\nabla w_0(y)$ 处处平行于 $\mathbf{e}$！沿正交于 $\mathbf{e}$ 的一切方向导数恒为零，故 $w_0|_U$ 仅依赖于一维投影坐标 $s = y\cdot\mathbf{e}$。结合 $w_0''(s) = \Delta w_0 = 1$ 及边界条件 $w_0 = w_0' = 0$，唯一解出 $U = \{y\cdot\mathbf{e} > 0\}$ 且 $w_0|_U = \frac{1}{2}(y\cdot\mathbf{e})^2$。最后，互补半空间 $\{y\cdot\mathbf{e} \le 0\}$ 内不可能再有其他悬空连通分支 $U'$（否则同样推出 $U' = \{y\cdot\mathbf{e} < 0\}$，导致 $\Lambda(w_0) = \{y\cdot\mathbf{e}=0\}$ 内点为空，矛盾！），故在整个 $\mathbb{R}^n$ 上 $w_0(y) = \frac{1}{2}(y\cdot\mathbf{e})_+^2$！

**第二步（计算离散量子化的 Weiss 能量密度）**：对任意二次齐次解 $w_0$（在 $\partial B_1$ 上 $\partial_{\boldsymbol{\nu}} w_0 = y\cdot\nabla w_0 = 2w_0$，在 $B_1$ 内 $w_0 \Delta w_0 = w_0 \mathbf{1}_{\{w_0>0\}} = w_0$），分部积分简化 $\mathcal{W}(1; w_0, 0)$：
$$\Theta(x_0) = \mathcal{W}(1; w_0, 0) = \left(\frac{1}{2}\int_{\partial B_1} w_0(2w_0)\,dS - \frac{1}{2}\int_{B_1} w_0\,dy\right) + \int_{B_1} w_0\,dy - \int_{\partial B_1} w_0^2\,dS = \frac{1}{2}\int_{B_1} w_0(y)\,dy!$$
利用单位球上二次单项式正交对称积分 $\int_{B_1} y_i y_j\,dy = \frac{\delta_{ij}}{n}\int_{B_1} |y|^2\,dy = \frac{\delta_{ij}}{n}\int_0^1 (n\omega_n r^{n-1})r^2\,dr = \frac{\omega_n}{n+2}\delta_{ij}$：
- 对第一类正则解 $w_0(y) = \frac{1}{2}y_1^2 \mathbf{1}_{\{y_1 > 0\}}$，半球积分恰为全球的 $\frac{1}{2}$：$\Theta_{\mathrm{reg}} = \frac{1}{2} \cdot \frac{1}{2} \cdot \frac{1}{2}\frac{\omega_n}{n+2} = \frac{\omega_n}{8(n+2)}$；
- 对第二类奇异解 $w_0(y) = \frac{1}{2}\sum_{i,j} A_{ij} y_i y_j\ (\operatorname{tr}A = 1)$：$\Theta_{\mathrm{sing}} = \frac{1}{4}\sum_{i,j} A_{ij}\frac{\omega_n}{n+2}\delta_{ij} = \frac{\operatorname{tr}A \cdot \omega_n}{4(n+2)} = \frac{\omega_n}{4(n+2)} = 2\Theta_{\mathrm{reg}}$！
证毕。 $\blacksquare$

### 21.4.4 从切锥回归真实曲面：Caffarelli 正则性定理与 Figalli–Serra 奇异集精细分层

定理 21.7 把无穷小显微镜下的世界清洗得一尘不染，但“在一点处吹胀极限是半平面”在几何上只意味着该点有切平面，还不足以排除自由边界在微观上像 $y_n = y_1^2 \sin(1/y_1)$ 那样无穷振荡！从无穷小切锥跨回宏观光滑曲面的最后一跃，凝聚了过去半个世纪自由边界分析最耀眼的智慧结晶。

我们先解释为什么奇异点集 $\Sigma(w) := \{x_0 \in \Gamma(w) : \Theta(x_0) = 2\Theta_{\mathrm{reg}}\}$ 在真实物理世界中**确实会非空出现**！设想两颗紧挨着的凸水滴或两块正在融化合并的浮冰（在椭圆障碍中，考虑二维平面上把弹性膜向下压向一块哑铃形或双峰鞍部障碍物，调节外框高度参数 $t$）：当边框很高时，接触集是两个互不相交的光滑椭圆斑块；当边框很低时，两个接触斑块融合成一个连通大斑块；根据拓扑连通性突变，在临界过渡参数 $t = t_c$ 处，两个光滑接触区的尖端必然在原点迎头相吻，形成一对形如 $y_2^2 \approx y_1^4$ 的**尖点（Cusp Singularity）**或连接细丝！1977 年 David Schaeffer 利用复平面全纯函数实部显式构造出了实解析障碍物产生尖点自由边界的精确解析解，证实奇异集 $\Sigma(w)$ 绝非数学家的臆想，而是接触集发生拓扑分裂与捏合时不可避免的物理奇点！

下面我们将正则点集 $\operatorname{Reg}(\Gamma) := \{x_0 \in \Gamma(w) : \Theta(x_0) = \Theta_{\mathrm{reg}}\}$ 的高阶光滑性定理，与奇异点集 $\Sigma(w)$ 的现代精细分层理论（从 Caffarelli 1998 到 2018 年菲尔兹奖得主 Alessio Figalli 与 Joaquim Serra 于 2019 年发表在 *Inventiones Mathematicae* 上的里程碑突破）融汇为本章压轴主定理：

**定理 21.8（Caffarelli 自由边界正则性定理与 Figalli–Serra 奇异集精细分层）**
设 $w \in C^{1,1}(B_1)$ 满足局部障碍方程 $\Delta w = f_{\mathrm{eff}}(x)\mathbf{1}_{\{w > 0\}}$，其中有效支撑力 $f_{\mathrm{eff}} \in C^{0,\gamma}(B_1)\ (\gamma \in (0,1))$ 且严格非退化 $f_{\mathrm{eff}} \ge \lambda_0 > 0$。则自由边界 $\Gamma(w) = \operatorname{Reg}(\Gamma) \sqcup \Sigma(w)$ 具有如下完整几何结构：

1. **正则部分的光滑与实解析自举（Caffarelli 1977；Kinderlehrer–Nirenberg 1977）**：
   正则点集 $\operatorname{Reg}(\Gamma)$ 是 $\Gamma(w)$ 中相对开的稠密主部（任何具有正接触密度 $\limsup_{r\downarrow 0} \frac{|\Lambda(w)\cap B_r(x_0)|}{|B_r(x_0)|} > 0$ 或局部包含内切球的点必属 $\operatorname{Reg}(\Gamma)$）。在每个 $x_0 \in \operatorname{Reg}(\Gamma)$ 的某个邻域 $B_\rho(x_0)$ 内，自由边界 $\Gamma(w) \cap B_\rho(x_0)$ 是一张 **$C^{1,\tilde{\gamma}}$ 光滑的 $(n-1)$ 维超曲面**（法向量连续旋转！）；进一步，若 $f_{\mathrm{eff}} \in C^{k,\gamma}$（或 $C^\infty$，或实解析 $C^\omega$），则 $\Gamma(w) \cap B_\rho(x_0)$ 自动攀升至 **$C^{k+1,\gamma}$**（或 **$C^\infty$ 无穷阶光滑**，或**实解析超曲面 $C^\omega$**）！

2. **奇异部分的切空间唯一性与流形分层（Caffarelli 1998；Monneau 2003；Figalli–Serra 2019）**：
   在每个奇异点 $x_0 \in \Sigma(w)$ 处（当 $f_{\mathrm{eff}}$ 足够光滑如 $f_{\mathrm{eff}} \equiv 1$ 或 $C^{1,1}$），二次吹胀极限 $p_{2, x_0}(y) = \frac{1}{2}y^\top A_{x_0} y$ **不依赖于子列选取而唯一存在**，且映射 $x_0 \mapsto A_{x_0}$ 连续。按接触核子空间的整数维数 $k := \dim\ker(A_{x_0}) \in \{0, 1, \dots, n-1\}$ 将奇异集精确分层为 $\Sigma(w) = \bigsqcup_{k=0}^{n-1} \Sigma_k$：
   - **经典 $C^1$ 覆盖（Caffarelli）**：每一层 $\Sigma_k$ 局部包含于一张 $k$ 维 $C^1$ 子流形之内（特别地，$\Sigma_0$ 由孤立点组成，在二维平面 $n=2$ 中奇异集仅含孤立点 $\Sigma_0$ 与一维 $C^1$ 尖点曲线段 $\Sigma_1$）；
   - **高阶可微突破（Figalli–Serra 2019，当 $f_{\mathrm{eff}} \equiv 1$ 或光滑时）**：在二维平面 $n=2$ 中，$\Sigma_1$ 局部是 **$C^{1,\gamma_*}$ 曲线**；在任意高维 $n \ge 3$ 中，最高维奇异薄片层 $\Sigma_{n-1}$ 除去一个 Hausdorff 维数至多为 $n - 3$ 的极小反常集外局部是 **$C^{1,1}$（乃至 $C^2$）光滑超曲面**，而对一切低维层 $\Sigma_k\ (1 \le k \le n-2)$，除去一个 Hausdorff 维数至多为 $k - 1$ 的反常子集外局部皆为 **$C^{1,\gamma}$ 光滑流形**！

**【核心几何机制解剖：平坦性单调锥改进、偏速端拉直变换与 Almgren 频率共振破局】**
为了让读者真正带走定理 21.8 背后三件足以受用终身的现代分析武器，我们用最凝练透明的几何图景拆解其三大核心引擎：

1. **为什么能量间隙直接保证 $\operatorname{Reg}(\Gamma)$ 相对开，且方向单调锥导出 $C^{1,\gamma}$？**
   首先，因每个固定半径 $r > 0$ 的泛函 $x \mapsto \mathcal{W}(r; w, x)$ 是连续函数，作为一族连续函数下确界的能量密度 $x_0 \mapsto \Theta(x_0) = \inf_{r>0} \mathcal{W}(r; w, x_0)$ 必然是**上半连续函数**！得益于定理 21.7 算出的离散量子化鸿沟（$\Theta_{\mathrm{reg}}$ 与 $2\Theta_{\mathrm{reg}}$ 之间隔着整整一倍 $\Theta_{\mathrm{reg}}$ 的禁带！），集合 $\operatorname{Reg}(\Gamma) = \{x_0 \in \Gamma(w) : \Theta(x_0) < \frac{3}{2}\Theta_{\mathrm{reg}}\}$ 作为上半连续函数开下水平集自动在 $\Gamma(w)$ 中**相对开**！
   其次，在正则点 $x_0 = 0$ 附近（设吹胀极限为 $w_0(y) = \frac{1}{2}(y_n)_+^2$），在充分小的尺度 $r_1$ 上，$w_{r_1}$ 在 $C^1$ 范数下极度贴近 $\frac{1}{2}(y_n)_+^2$。观察沿任何微微偏离法向 $\mathbf{e}_n$ 的宽张角圆锥方向 $\boldsymbol{\tau} \in \mathcal{C}_\theta(\mathbf{e}_n) := \{\boldsymbol{\tau}\cdot\mathbf{e}_n > \cos\theta\}$：在离界面稍远处 $y_n \ge \delta$，一阶导数 $\partial_{\boldsymbol{\tau}} w_{r_1}(y) \approx y_n(\boldsymbol{\tau}\cdot\mathbf{e}_n) > 0$ 严格为正；而在紧贴界面狭缝 $0 < y_n < \delta$ 内，虽然 $C^1$ 小误差可能捣乱，但因为 $\partial_{\boldsymbol{\tau}} w_{r_1}$ 在悬空区内调和（$\Delta \partial_{\boldsymbol{\tau}} w_{r_1} = 0$）且在接触集上为零，Caffarelli 运用精妙的极值比较（Harnack 链条）把远处的严格正性拉回界面根部，一举证出**在全微球内对圆锥 $\mathcal{C}_\theta(\mathbf{e}_n)$ 中所有方向恒有 $\partial_{\boldsymbol{\tau}} w_{r_1} \ge 0$**！在几何上，“一个函数沿整整一簇圆锥方向单调不减”立即锁死其零边界 $\Gamma(w)$ 是斜率不超过 $\cot\theta$ 的 **Lipschitz 连续函数图像**！再在二进收缩球链上应用边界 Harnack 原理将圆锥半顶角 $\theta_m \to \frac{\pi}{2}$ 按几何级数逐步撑平（**平坦性迭代改进 Improvement of Flatness**），法向量即获得 $C^{0,\gamma}$ Hölder 连续性，证出 $\Gamma(w) \in C^{1,\gamma}$！

2. **Kinderlehrer–Nirenberg 偏速端变换（Partial Hodograph Transform）：如何把未知自由边界熨成固定平面？**
   一旦获知 $\Gamma(w) \in C^{1,\gamma}$，为什么它能像坐火箭一样瞬间冲上 $C^\infty$ 与实解析 $C^\omega$？因为此刻在正则点附近 $\partial_{x_n} w \ge 0$，且沿法向进入悬空区时二阶导数 $\partial_{x_n}^2 w(0^+) = 1 > 0$ 严格非零！Kinderlehrer 与 Nirenberg（1977）施展了一招惊天动地的**自变量-因变量掉包计（偏速端变换）**：定义新坐标系
   $$\tilde{y}_1 = x_1,\ \dots,\ \tilde{y}_{n-1} = x_{n-1}, \qquad \tilde{y}_n := \frac{\partial w}{\partial x_n}(x)!$$
   算一下雅可比行列式：$\det\frac{\partial\tilde{y}}{\partial x} = \partial_{x_n}^2 w \approx 1 \neq 0$，由隐函数定理它是局部微分同胚！更绝的是：**原本弯曲未知的自由边界 $\Gamma(w)$ 上恰好恒有 $\partial_{x_n} w = 0$，因此在新坐标空间 $\tilde{y}$ 中，未知自由边界被分毫不差地熨平固定在了已知超平面 $\{\tilde{y}_n = 0\}$ 上**！而旧高度坐标 $v(\tilde{y}) := x_n$（或 Legendre 对偶势 $v^*(\tilde{y}) := x_n \tilde{y}_n - w(x)$）在**固定上半球** $\{\tilde{y}_n > 0\}$ 上满足一个完全非线性一致椭圆偏微分方程配斜导数/Dirichlet 固定边值！第 13 章固定区域椭圆自举阶梯全面复活，一路将 $v^*$（从而自由边界图像 $x_n = \partial_{\tilde{y}_n} v^*(\tilde{y}', 0)$）送入 $C^\infty$ 与实解析天堂！

3. **Almgren 单调频率函数与 Figalli–Serra 对奇异点高阶结构的征服**：
   在奇异点 $x_0 = 0 \in \Sigma_k$ 处，接触集瘪成了零测度薄片，单调方向圆锥彻底消失，速端变换也因双侧对称（$\partial_{x_n} w$ 跨界面变号但界面本身不再是单侧边界）失效。为了看清减去二次吹胀多项式 $p_2(x) = \frac{1}{2}x^\top A_0 x$ 后的高阶残差 $v(x) := w(x) - p_2(x)$ 究竟按 $r$ 的几次幂衰减（是 $r^3$？还是危险的对数慢衰减 $r^2 / |\ln r|$？），Figalli 与 Serra（2019）动用了 Frederick Almgren 为高维极小流形首创的**单调频率泛函（Almgren's Frequency Function）**：
   $$N(r; v) := \frac{r \displaystyle\int_{B_r(0)} |\nabla v(x)|^2\,dx}{\displaystyle\int_{\partial B_r(0)} v(x)^2\,dS(x)}. \tag{21.21}$$
   观察 $(21.21)$ 的几何物理直觉：如果 $v(x)$ 是一个 $\lambda$ 阶齐次调和多项式（在球面上 $x\cdot\nabla v = \lambda v$），分部积分立得分子 $\int_{B_r} |\nabla v|^2\,dx = \int_{\partial B_r} v(\partial_{\boldsymbol{\nu}} v)\,dS = \frac{\lambda}{r}\int_{\partial B_r} v^2\,dS$，从而 **$N(r; v) \equiv \lambda$ 精确读出函数的齐次阶数（“空间增长频率”）**！
   在奇异点处，由于 $\Delta v = \Delta w - 1 = -\mathbf{1}_{\{w = 0\}} \le 0$ 且在 $\{w = 0\}$ 上 $v = -p_2 \le 0$，乘积 $v \Delta v = (-p_2)(-1)\mathbf{1}_{\{w=0\}} = p_2 \mathbf{1}_{\{w=0\}} \ge 0$ 符号完美配合，使得修正后的 Almgren 频率 $r \mapsto N(r; v)$ 保持单调不减，极限频率 $\lambda_* := N(0^+; v) \ge 2$ 必存在！困扰学界二十年的最大拦路虎是可能出现 $\lambda_* = 2$ 的“反常共振点”（此时二次吹胀慢如对数收敛，阻碍 $C^{1,\gamma}$ 可微性）。Figalli 与 Serra 通过对频率泛函导数的精细定量误差控制结合 Federer 几何测度论维数约化（Dimension Reduction），严格证出：除掉一个维数至少再低一维（$\le k-1$，在顶层 $\Sigma_{n-1}$ 甚至低两维 $\le n-3$！）的稀疏反常集外，极限频率必然越过禁带跳升至 $\lambda_* \ge 2 + \gamma_n$（在 $\Sigma_{n-1}$ 主部甚至 $\lambda_* \ge 3$！），一举为自由边界奇异集绘制出堪比晶体解剖学的高阶光滑分层蓝图！

![图 21.8：吹胀切锥精确二分法、Weiss 能量量子化台阶与三维奇异集精细分层全景图](./img/fig_21_8.png)

*图 21.8 Caffarelli 吹胀切锥二分法、Weiss 能量量子化跃迁与三维自由边界奇异集分层图谱。(a1)-(a2) 无穷小二次吹胀极限仅有两种凸齐次归宿：占半球接触体积的单侧楔形正则解 vs 零体积低维接触核双侧翘起的全二次奇异解。(a3) 实测二维双峰接触合并临界态的 Weiss 修正能量随尺度 $r \downarrow 0$ 严格单调收敛，在正则点与奇异点之间呈现出精确 $1:2$（$\frac{\pi}{32}$ vs $\frac{\pi}{16}$）的离散量子化能级间隙。(b) 三维欧氏空间中自由边界 $\Gamma = \operatorname{Reg}(\Gamma) \sqcup \Sigma_2 \sqcup \Sigma_1 \sqcup \Sigma_0$ 的完整几何解剖与 Figalli–Serra 高阶可微分层结构。*

---

## 本章小结：物理—几何—分析对照表

自由边界问题向我们展示了偏微分方程宇宙中一种深邃的辩证美学：**算子局部线性与定义域全局未知的联姻，催生出最纯粹的几何非线性**。无论是弹性膜切离鹅卵石时“一阶相切无折角、二阶曲率必跳变”的 $C^{1,1}$ 最优天花板，还是冰水融化潜热跃迁与稀水驱稠油 Saffman–Taylor 树枝分形的稳定性两极分化，抑或 Caffarelli 吹胀显微镜下由 Weiss 能量量子化精确裁定的“光滑半空间楔形 vs 奇异二次薄片”二分法，背后都贯穿着变分凸投影、极值壁垒与标度单调性公式这三根铁打的几何脊梁。

下表系统凝练了本章四大核心自由边界原型的物理机制、几何图像与分析定理：

| 核心模型与代表方程 | 真实物理锚点 | 核心几何结构与标度特征 | 关键分析定理与正则性结论 |
| :--- | :--- | :--- | :--- |
| **经典椭圆障碍问题**<br>$\min\big\{-\Delta u - f,\, u - \psi\big\} = 0$<br>或 $\langle \nabla u, \nabla(v-u)\rangle \ge \langle f, v-u\rangle$ | 绷在刚性鹅卵石上的弹性橡皮膜；饱和土坝渗流自由浸润面 | $(H_0^1, \|\cdot\|_{\dot{H}^1})$ 闭凸集 $\mathcal{K}$ 上的钝角正交投影；所有上调和天花板的最小下包络；正支撑反力测度 $\mu \ge 0$ | **Lions–Stampacchia 适定性**（定理 21.1）；**最优内部 $C_{\mathrm{loc}}^{1,1}$ 正则性**（定理 21.5，二阶导数跨 $\Gamma$ 阶跃跳变，永不到 $C^2$） |
| **抛物障碍与最优停时**<br>$\min\big\{-\mathcal{L}_{\mathrm{BS}} V,\, V - (K-S)_+\big\} = 0$ | 金融美式看跌期权提前行权；单相融化 Stefan 问题的 Duvaut 冻结指数变换 | 时空持有等待区 $\Omega_+$ 与立即行权区 $\Lambda$ 的动态分割；边界处斜率等于 $-1$ 的**光滑粘贴**无套利切触几何 | 抛物变分不等式存在唯一性；空间 $C_x^{1,1}$ 与时间 $C_t^{0,1}$ 最优正则性；行权边界 $S^*(t)$ 单调光滑性 |
| **冰水相变 Stefan 问题**<br>$\partial_t H(T) = \nabla\cdot(k(T)\nabla T)$<br>$L V_\nu = -[k\nabla T \cdot \boldsymbol{\nu}]_\Gamma$ | 北极海冰融化与结冰；金属连铸凝固与激光熔池相变 | 时空激波世界叶上的潜热跃迁台阶 $H(0) = [0,L]$；抛物自相似推进律 $s(t) = 2\beta\sqrt{\kappa_\ell t}$ | **焓弱解跨界面等价性**与 $L^1$ 非扩张唯一性（定理 21.3）；Duvaut 时间积分精确化归抛物障碍问题 |
| **窄缝 Hele–Shaw 流**<br>$\Delta p = 0,\ p|_\Gamma = p_0 - \sigma\kappa_\Gamma$<br>$V_\nu = -M \partial_{\boldsymbol{\nu}} p$ | 平行玻璃板间注水驱油；多孔岩层粘性指进与过冷枝晶生长 | 凸向高粘油区的指尖扮演“避雷针”密集挤压等压线；毛细曲率在高频段截断紫外灾变挑选特征波长 $\ell_*$ | **Saffman–Taylor 色散谱** $\lambda(k) = U|k| - M\sigma |k|^3$（定理 21.4）：$\sigma=0$ 推挤时强不适定，$\sigma>0$ 时分岔出树枝状指进 |
| **Caffarelli 局部自由边界几何**<br>$\Delta w = \mathbf{1}_{\{w > 0\}}\ (w = u - \psi \ge 0)$ | 非退化正曲率支撑下的接触边缘微观轮廓与拓扑合并奇点 | 二次夹逼通道 $\frac{1}{2n}r^2 \le \sup_{B_r} w \le C r^2$；二次吹胀 $w_r(y) = \frac{w(x_0+ry)}{r^2}$；Weiss 能量量子化能级 $\Theta_{\mathrm{reg}}$ vs $2\Theta_{\mathrm{reg}}$ | **吹胀切锥精确二分法**（定理 21.7）；**Caffarelli 正则点 $C^{1,\gamma} \to C^\omega$ 实解析定理**与 **Figalli–Serra 奇异集分层定理**（定理 21.8） |

**全书脉络衔接**：本章既是第二卷（第 5、6、9 章调和极值、热扩散与本征谱单重性）、第三卷（第 10、12、13 章分布跳跃、变分直接法与椭圆正则性阶梯）和第四卷（第 14、15 章守恒律弱解与粘性探针）的综合试金石，更直接为即将开启的**第六卷《几何偏微分方程与几何流》**锻造了核心分析方法论——我们在 `§21.4` 磨砺的**重标度吹胀切锥分类**与**单调性公式**，将在第 22 章（极小曲面八维 Simons 奇异锥）、第 23 章（平均曲率流哑铃颈缩水平集粘性解与 Huisken 高斯单调性公式）、第 24 章（Monge–Ampère 椭球截面重整化）乃至第 25 章（Ricci 流 Perelman $\mathcal{W}$-熵单调不坍缩定理）中迎来更加波澜壮阔的升华；而在第 27 章 §27.3 中，我们还将重逢另一类由非线性退化扩散驱动的著名自由边界——多孔介质方程 $\partial_t \rho = \Delta(\rho^m)$ 的 Barenblatt 有限传播速度边缘及其 Wasserstein 最优传输梯度流几何！

---

## 精选分层习题

### 一、物理建模与解析求解

**习题 21.1（二维与三维球对称刚性障碍的自由边界精确解与曲率张量跳变分解）**
设空间区域为半径 $R = 2$ 的开球 $\Omega = B_2(0) \subset \mathbb{R}^n$（分别考察二维圆盘 $n = 2$ 与三维球体 $n = 3$），固定零边值 $u|_{\partial B_2} = 0$，无外力 $f \equiv 0$，刚性障碍物为旋转对称抛物面 $\psi(x) = 1 - |x|^2$。
1. 利用解的旋转对称性 $u(x) = U(|x|)$、径向调和通解（$n=2$ 时为 $A\ln r + B$，$n=3$ 时为 $A r^{-1} + B$）及自由边界球面 $|x| = r_* \in (0, 1)$ 处的一阶光滑相切条件，分别导出 $n = 2$ 时 $r_*$ 满足的超越方程与 $n = 3$ 时 $r_*$ 满足的三次代数方程，并证明在 $(0,1)$ 内各有唯一根（求其三位小数近似值，并与一维命题 21.1 的 $x_* = 2 - \sqrt{3} \approx 0.268$ 对比维数升高时接触球半径是变大还是变小，给出物理张力解释！）。
2. 在自由边界球面 $|x| = r_*$ 的内外两侧，分别计算 Hessian 矩阵 $D^2 u$ 沿径向法向的纯二阶导数 $\partial_{rr}^2 u$ 与沿球面切向的二阶主分量 $r^{-1}\partial_r u$，验证**切向二阶导数跨自由边界完全连续，唯独纯法向二阶导数发生幅值恰为 $-\Delta\psi(r_*) = 2n$ 的阶跃跳变**！

> **【思路提示】** 在 $0 \le r \le r_*$ 上 $U(r) = 1 - r^2$（故 $U(r_*) = 1 - r_*^2,\ U'(r_*) = -2r_*$）。当 $n=2$ 时，悬空环 $r_* < r \le 2$ 上 $U(r) = A\ln(r/2)$，匹配函数值与导数消去 $A$ 得 $2 r_*^2 \ln(2/r_*) = 1 - r_*^2$（数值解 $r_* \approx 0.450$）；当 $n=3$ 时，$U(r) = A(r^{-1} - 2^{-1})$，由 $-A r_*^{-2} = -2r_*$ 解得 $A = 2r_*^3$，代回 $A(r_*^{-1} - 1/2) = 1 - r_*^2$ 化简得三次代数方程 $r_*^3 - 3r_*^2 + 1 = 0$（在 $(0,1)$ 内唯一根 $r_* \approx 0.653$）！维数 $n$ 越高，球壳面积 $r^{n-1}$ 随半径膨胀越快，外围大半径处承担应变更轻松，迫使中心区域更紧地贴在障碍物上，故接触半径随维数递增：$0.268\,(n=1) < 0.450\,(n=2) < 0.653\,(n=3)$！最后由极坐标拉普拉斯分解 $\Delta u = \partial_{rr}^2 u + \frac{n-1}{r}\partial_r u$ 及 $U'(r)$ 的连续性立见切向分量 $r^{-1}U'(r)$ 连续，而 $\partial_{rr}^2 u$ 从 $-2$ 突跳至 $+2(n-1)$，跳变幅值恰为 $2n$。

**习题 21.2（永续美式看跌期权的解析封闭解与光滑粘贴无套利极值原理）**
在 `§21.1.4` 的美式看跌期权定价问题 $(21.4)$ 中，考虑永不到期的**永续美式看跌期权（Perpetual American Put，$T \to +\infty$）**，此时价值函数 $V(S)$ 与最佳提前行权边界 $S^* \in (0, K)$ 均与时间 $t$ 无关，满足稳态互补问题：
$$\min\left\{ -\frac{1}{2}\sigma^2 S^2 V''(S) - r S V'(S) + r V(S),\; V(S) - (K - S)_+ \right\} = 0, \qquad S > 0,$$
且无穷远渐近条件为 $\lim_{S\to +\infty} V(S) = 0$（股价极高时看跌权一文不值）。
1. 假设持有人人为选定某个固定行权阈值 $\tilde{S} \in (0, K)$（当 $S \le \tilde{S}$ 时立即行权获 $K - S$；当 $S > \tilde{S}$ 时满足齐次欧拉常微分方程且连续衔接 $V(\tilde{S}) = K - \tilde{S}$），显式求出参数化价值函数 $V(S; \tilde{S})$。
2. 分别从**买方最优控制视角**（对阈值 $\tilde{S}$ 求导最大化任意给定股价 $S > \tilde{S}$ 处的期权价值 $\frac{\partial V(S;\tilde{S})}{\partial\tilde{S}} = 0$）与**自由边界偏微分方程视角**（直接施加一阶光滑粘贴条件 $V'(S^*; S^*) = -1$）求解最佳阈值 $S^*$，证明两种视角严丝合缝给出同一个封闭精确解，并解释当波动率 $\sigma \to \infty$ 时为何 $S^* \to 0^+$！

> **【思路提示】** 齐次欧拉方程代入幂函数试探 $S^\lambda$ 得特征方程 $\frac{1}{2}\sigma^2 \lambda(\lambda - 1) + r\lambda - r = (\lambda - 1)\big(\frac{1}{2}\sigma^2\lambda + r\big) = 0$，两个根为 $\lambda_1 = 1$（无穷远发散舍去）与负根 $-\gamma := -\frac{2r}{\sigma^2} < 0$！故在 $S > \tilde{S}$ 上 $V(S; \tilde{S}) = (K - \tilde{S})\left(\frac{S}{\tilde{S}}\right)^{-\gamma}$。对 $\tilde{S}$ 求偏导令其为零：$\frac{\partial}{\partial\tilde{S}}\big[(K - \tilde{S})\tilde{S}^\gamma\big] = \tilde{S}^{\gamma - 1}\big[\gamma K - (\gamma + 1)\tilde{S}\big] = 0 \implies S^* = \frac{\gamma}{\gamma + 1}K = \frac{2r}{2r + \sigma^2}K$！另一方面计算右斜率 $\left.\frac{\partial V}{\partial S}\right|_{S=\tilde{S}^+} = -\gamma\frac{K - \tilde{S}}{\tilde{S}} = -1$ 同样解得 $S^* = \frac{\gamma}{\gamma + 1}K$！当波动率 $\sigma \to \infty$ 时，股票暴涨暴跌剧烈，下行虽有 $0$ 保底但等待反弹再跌的期权时间价值极大，持有人宁愿一直等到股价几乎归零（$S^* \to 0^+$）才肯行权。

**习题 21.3（径向圆盘注入 Hele–Shaw 流的 Paterson 花瓣分岔谱与动态尖端劈裂机制）**
考察二维无界 Hele–Shaw 槽中从坐标原点以恒定体积（面积）流量 $Q > 0$ 向高粘油相（迁移率 $M > 0$，表面张力 $\sigma > 0$）注入无粘水泡（内部参考压强 $p_0 = 0$）。
1. 验证轴对称扩张圆盘基态自由边界为 $r = R(t) := \sqrt{R_0^2 + \frac{Q}{\pi}t}$，外域 $r > R(t)$ 基态油相压强为 $p^{(0)}(r,t) = -\frac{Q}{2\pi M}\ln\left(\frac{r}{R(t)}\right) - \frac{\sigma}{R(t)}$。
2. 对圆形界面施加角向波数为 $m \in \mathbb{N}_+$ 的花瓣状微扰 $r_\Gamma(\theta, t) = R(t) + \varepsilon_m(t)\cos(m\theta)\ (|\varepsilon_m| \ll R)$，利用极坐标曲线曲率展开 $\kappa_\Gamma = \frac{1}{R} + \frac{m^2 - 1}{R^2}\varepsilon_m\cos(m\theta) + O(\varepsilon_m^2)$ 及外域衰减调和摄动 $A_m(t)(R/r)^m \cos(m\theta)$，严格推导出著名的 **Paterson（1981）径向指进生长率方程**：
   $$\frac{\dot{\varepsilon}_m}{\varepsilon_m} = \frac{m - 1}{R}\dot{R} - \frac{M\sigma\, m(m^2 - 1)}{R^3}, \qquad \text{从而相对形变率为}\quad \frac{d}{dt}\left(\ln\frac{\varepsilon_m}{R}\right) = \frac{m - 2}{R}\dot{R} - \frac{M\sigma\, m(m^2 - 1)}{R^3}.$$
3. 解释 $m = 1$（刚体平移模）与 $m = 2$（椭圆拉伸模，$\sigma = 0$ 时相对形变率为零）的几何对称含义，并证明随着气泡半径 $R(t)$ 不断增大，相对增长最快的主导花瓣数 $m_*(t)$ 按 $\propto \sqrt{R(t)}$ 持续攀升——由此从数学上解释图 21.5(c) 中为何气泡在向外扩张途中会源源不断地发生**指尖一分为二劈裂（Tip Splitting）**！

> **【思路提示】** 推导时切勿遗漏基态压强在扰动位置 $r = R + \varepsilon_m\cos(m\theta)$ 处对法向速度的一阶泰勒修正项 $-M \partial_r^2 p^{(0)}(R)\,\varepsilon_m\cos(m\theta)$！由于对数势 $\partial_r p^{(0)}(r) = -\frac{R\dot{R}}{M r}$ 的二阶径向导数为 $\partial_r^2 p^{(0)}(R) = +\frac{\dot{R}}{M R} \neq 0$（圆周几何发散稀释效应！），它恰好从 $m \frac{\dot{R}}{R}$ 中扣掉一倍 $\frac{\dot{R}}{R}$ 变成 $(m-1)\frac{\dot{R}}{R}$，使得 $m=1$ 时 $\dot{\varepsilon}_1 \equiv 0$！对于相对形变率，利用 $\dot{R} = \frac{Q}{2\pi R}$，最大化函数 $f(m) = \frac{Q}{2\pi R^2}(m - 2) - \frac{M\sigma}{R^3}(m^3 - m)$，当 $R$ 较大时令 $f'(m_*) \approx \frac{Q}{2\pi R^2} - \frac{3 M\sigma}{R^3} m_*^2 = 0$，立得最不稳定角向模态数 $m_*(t) \approx \sqrt{\frac{Q}{6\pi M\sigma}\,R(t)}$ 随 $\sqrt{R(t)}$ 增长：当圆周周长翻倍拉宽既有手指后，单根宽手指前端落入新的不稳定波段，被迫在指尖中央凹陷分裂出新一代次级枝杈！

---

### 二、几何结构与先验估计证明

**习题 21.4（薄障碍 Signorini 问题与最优 $C^{1, 1/2}$ 正则性降阶现象）**
在固体力学接触问题（如弹性体搁置在刚性桌面上，仅在边界超平面受单侧支撑，即 **Signorini 问题**）及分数阶拉普拉斯 $(-\Delta)^{1/2}$ 障碍问题中，障碍约束仅施加在余维一薄超平面 $\{x_n = 0\}$ 上。考虑二维单位圆盘 $B_1 \subset \mathbb{R}^2$ 上关于横轴偶对称 $u(x_1, -x_2) = u(x_1, x_2)$ 的**薄障碍问题（Thin Obstacle Problem）**：
$$\begin{cases}
\Delta u = 0, & \text{in } B_1 \setminus \{x_2 = 0\}, \\
u(x_1, 0) \ge 0,\quad -\partial_{x_2} u(x_1, 0^+) \ge 0,\quad u(x_1, 0)\,\partial_{x_2} u(x_1, 0^+) = 0, & x_1 \in (-1, 1).
\end{cases}$$
在极坐标 $x_1 = r\cos\theta,\ x_2 = r\sin\theta$（上半圆 $\theta \in [0, \pi]$，下半圆按偶对称 $u(r, -\theta) := u(r, \theta)$ 延拓）下，考察齐次调和函数：
$$u_*(r, \theta) := r^{3/2}\cos\left(\frac{3}{2}\theta\right), \qquad r \ge 0,\ \theta \in [0, \pi].$$
1. 逐项验证 $u_*$ 在上半圆盘内部严格调和，在右半实轴 $\theta = 0\ (x_1 > 0)$ 与左半实轴 $\theta = \pi\ (x_1 < 0)$ 上精确满足薄障碍互补三联律（指出哪半条轴是接触集、哪半条轴是非接触悬空集），并验证 $u_* \in H^1(B_1)$ 为薄障碍变分不等式弱解。
2. 计算 $u_*$ 在原点附近的导数增长率，证明 $u_* \in C^{1, 1/2}(\overline{B_1})$ 但 **$u_* \notin C^{1,\gamma}(B_1)$ 对一切 $\gamma > \frac{1}{2}$ 成立**！结合第 5 章 §5.1 的“半无限裂纹尖端 $r^{1/2}$ 奇点”解释为什么薄障碍问题的最优正则性天花板从实心障碍的 $C^{1,1}$ 跌落了整整半阶导数到 $C^{1, 1/2}$（Athanasopoulos–Caffarelli 2004 定理）！

> **【思路提示】** 在极坐标中 $\Delta\big(r^\mu \cos(\mu\theta)\big) = 0$。在正实轴 $\theta = 0$（$x_1 > 0$）上：$u_*(r, 0) = r^{3/2} > 0$，且法向导数 $\partial_{x_2} u_*(x_1, 0^+) = r^{-1}\partial_\theta u_*\big|_{\theta=0} = -\frac{3}{2}r^{1/2}\sin(0) = 0$（正负半圆偶延拓后跨正实轴光滑拼接，全调和无支撑力！）；在负实轴 $\theta = \pi$（$x_1 < 0$，薄接触集！）上：$u_*(r, \pi) = r^{3/2}\cos\frac{3\pi}{2} = 0$，且注意在 $\theta = \pi$ 处沿 $+x_2$ 方向微移对应极角 $\theta$ 减小（因 $x_2 = r\sin\theta$ 在 $\theta=\pi$ 处 $\frac{\partial x_2}{\partial\theta} = -r$），故 $\partial_{x_2} u_*(x_1, 0^+) = -\frac{1}{r}\partial_\theta u_*(r,\pi) = +\frac{3}{2}r^{1/2}\sin\frac{3\pi}{2} = -\frac{3}{2}|x_1|^{1/2} < 0$，即向上支撑通量 $-\partial_{x_2} u_*(x_1, 0^+) = +\frac{3}{2}|x_1|^{1/2} > 0$！互补条件全部严格成立！一阶导数行为如 $r^{1/2}$（对应一阶导数满足开缝混合边值问题：正实轴 Neumann $\partial_{x_2}(\partial_{x_1} u_*) = 0$、负实轴 Dirichlet $\partial_{x_1} u_* = 0$，恰为第 5 章 §5.1 开角 $2\pi$ 裂纹尖端的 $r^{1/2}$ 调和特征模！），故最优正则性锁死在 $C^{1, 1/2}$。

**习题 21.5（自由边界的球面多孔性与零测度估计——无需吹胀的直接几何证明）**
设 $w \in C^{1,1}(B_1)$ 满足局部非退化障碍方程 $\Delta w = \mathbf{1}_{\{w > 0\}}$，记 $\|D^2 w\|_{L^\infty(B_{3/4})} =: C_0 \ge \frac{1}{n}$。
1. **多孔性引理（Porosity of the Free Boundary）**：证明存在仅依赖于维数 $n$ 与 $C_0$ 的固定孔隙常数 $\delta = \delta(n, C_0) \in (0, \frac{1}{2})$，使得对任意自由边界点 $x_0 \in \Gamma(w) \cap B_{1/2}$ 及任意半径 $r \in (0, \frac{1}{4})$，在球 $B_r(x_0)$ 内部必能找到一个**完全悬空、不触碰接触集**的子球 $B_{\delta r}(y_0) \subset \Omega_+(w) \cap B_r(x_0)$！
2. 利用第 1 步的多孔性与实分析 **Lebesgue 密度点定理**，三行内严格证明自由边界的 $n$ 维体积必为零：$|\Gamma(w) \cap B_{1/2}| = 0$！（进阶挑战：证明其 Minkowski 维数与 Hausdorff 维数严格小于 $n$，即 $\dim_{\mathcal{H}}(\Gamma(w) \cap B_{1/2}) \le n - c(n, C_0) < n$）。

> **【思路提示】** 第 1 步是引理 21.2（非退化下界）与 $C^{1,1}$ 上界最精彩的几何二重奏！固定 $x_0 \in \Gamma(w) \cap B_{1/2}$，先在半半径球 $\overline{B_{r/2}(x_0)}$ 上应用非退化引理 21.2，取到球面点 $y_0 \in \partial B_{r/2}(x_0)$ 使 $w(y_0) \ge \frac{1}{2n}(r/2)^2 = \frac{1}{8n}r^2$。我们断言以 $y_0$ 为心的小球 $B_{\delta r}(y_0) \subset B_r(x_0)$ 在 $\delta$ 足够小时不可能碰到接触集 $\Lambda(w)$！反证：若存在接触点 $z \in \Lambda(w) \cap B_{\delta r}(y_0)$，则在 $z$ 处 $w(z) = 0, \nabla w(z) = \mathbf{0}$，由 $\|D^2 w\|_{L^\infty} \le C_0$ 从 $z$ 积分到 $y_0$ 得 $w(y_0) \le \frac{C_0}{2}|y_0 - z|^2 < \frac{C_0}{2}\delta^2 r^2$。只要选取 $\delta := \frac{1}{2\sqrt{n C_0}} \le \frac{1}{2}$，即得 $w(y_0) < \frac{1}{8n}r^2$，与非退化下界正面冲突！第 2 步：既然在每个 $x_0 \in \Gamma(w) \cap B_{1/2}$ 处都有 $|\Gamma(w) \cap B_r(x_0)| \le |B_r(x_0) \setminus B_{\delta r}(y_0)| = (1 - \delta^n)|B_r(x_0)|$，故 $\Gamma(w)$ 中**没有任何一个点具有 Lebesgue 密度 $1$**，由 Lebesgue 密度定理立即推出 $|\Gamma(w) \cap B_{1/2}| = 0$！

**习题 21.6（Almgren 单调频率泛函的精确导数推导与唯一延拓刚性）**
设 $v \in C^2(B_1)$ 为单位球 $B_1 \subset \mathbb{R}^n$ 上的非零经典调和函数 $\Delta v = 0$。对 $r \in (0, 1)$，记球面 $L^2$ 范数平方 $H(r) := \int_{\partial B_r(0)} v(x)^2\,dS(x)$，球体能量 $D(r) := \int_{B_r(0)} |\nabla v(x)|^2\,dx$，以及 $(21.21)$ 定义的 **Almgren 频率函数** $N(r) := \frac{r D(r)}{H(r)}$。
1. 将极坐标换元 $x = r\theta\ (\theta \in \mathbb{S}^{n-1})$ 应用于 $H(r) = r^{n-1}\int_{\mathbb{S}^{n-1}} v(r\theta)^2\,dS(\theta)$ 并结合 $\Delta v = 0$ 分部积分，证明一阶导数恒等式：
   $$H'(r) = \frac{n - 1}{r}H(r) + 2 D(r).$$
2. 对 $\Delta v = 0$ 乘以径向伸缩诺特生成元 $(x\cdot\nabla v)$ 在 $B_r(0)$ 上分部积分（即椭圆 **Rellich–Pohozaev 恒等式**！），证明能量导数恒等式：
   $$D'(r) = \frac{n - 2}{r}D(r) + 2\int_{\partial B_r(0)} \left(\frac{\partial v}{\partial\boldsymbol{\nu}}\right)^2 dS.$$
3. 计算对数导数 $\frac{N'(r)}{N(r)} = \frac{1}{r} + \frac{D'(r)}{D(r)} - \frac{H'(r)}{H(r)}$，利用 $D(r) = \int_{\partial B_r} v\,\partial_{\boldsymbol{\nu}} v\,dS$ 与球面 **Cauchy–Schwarz 不等式**严格证明 **$N'(r) \ge 0$**！由此导出调和函数的**强唯一延拓定理（Strong Unique Continuation）**：若调和函数 $v$ 在原点以无穷阶平坦速度消失（即对一切整数 $k > 0$ 有 $|v(x)| = O(|x|^k),\ x \to 0$），则必有 $v \equiv 0$！

> **【思路提示】** 第 2 步核心技巧是直接展开向量场散度恒等式 $\operatorname{div}\Big((x\cdot\nabla v)\nabla v - \frac{1}{2}|\nabla v|^2 x\Big) = (x\cdot\nabla v)\Delta v + |\nabla v|^2 - \frac{n}{2}|\nabla v|^2 = \frac{2 - n}{2}|\nabla v|^2$！在 $B_r(0)$ 上应用高斯散度定理（注意在 $\partial B_r$ 上 $x = r\boldsymbol{\nu}$，故 $x\cdot\nabla v = r\partial_{\boldsymbol{\nu}} v$，而 $D'(r) = \int_{\partial B_r} |\nabla v|^2\,dS$！），移项即得 $D'(r)$ 公式！第 3 步代入化简发现维度常数 $\frac{1}{r} + \frac{n-2}{r} - \frac{n-1}{r} = 0$ 奇迹般完全抵消，只剩：
> $$\frac{N'(r)}{N(r)} = 2\,\frac{\left(\int_{\partial B_r} (\partial_{\boldsymbol{\nu}} v)^2\,dS\right)\left(\int_{\partial B_r} v^2\,dS\right) - \left(\int_{\partial B_r} v\,\partial_{\boldsymbol{\nu}} v\,dS\right)^2}{D(r) H(r)} \ge 0!$$
> 等号成立当且仅当在球面上 $\partial_{\boldsymbol{\nu}} v$ 与 $v$ 线性相关，即 $v$ 为齐次调和多项式！进一步由 $\frac{d}{dr}\ln\left(\frac{H(r)}{r^{n-1}}\right) = \frac{2 N(r)}{r} \le \frac{2 N(R_0)}{r}\ (0 < r \le R_0)$ 积分即得三球面加倍增长下界 $H(r) \ge (r/R_0)^{n-1 + 2N(R_0)} H(R_0)$，彻底封死了非零调和函数以超多项式无穷阶速度趋于零的可能！

---

### 三、数值算法思想与计算探索

**习题 21.7（双相 Stefan 冰水相变的隐式热焓有限体积格式与非线性 Gauss–Seidel 收敛分析）**
考虑一维区间 $\Omega = (0, 1)$ 上的双相 Stefan 融化问题 $(21.8)$：设 $c_s = c_\ell = 1,\ k_s = k_\ell = 1$，潜热 $L = 2.0$，初始全区间为过冷冰块 $T(x, 0) = -0.5$（即初始焓 $e_0(x) = -0.5$），左端点加热 $T(0, t) = +1.0$，右端点绝热 $\partial_x T(1, t) = 0$。温度与热焓的单值分段线性关系为 $T = \Phi(e) := \min(e, 0) + \max(e - L, 0)$。
1. 在均匀空间网格 $x_i = i\Delta x$ 与时间步 $\Delta t$ 上，写出向后欧拉全隐式热焓守恒格式：
   $$e_i^{m+1} - \frac{\Delta t}{\Delta x^2}\Big(\Phi(e_{i+1}^{m+1}) - 2\Phi(e_i^{m+1}) + \Phi(e_{i-1}^{m+1})\Big) = e_i^m.$$
   证明在固定时间步 $m \to m+1$ 中，记离散负拉普拉斯对称正定矩阵为 $A_h$，求解向量 $\mathbf{e}^{m+1} = (e_1^{m+1}, \dots, e_N^{m+1})^\top$ 严格等价于极小化一致强凸、一阶导数 Lipschitz 连续的离散 $H^{-1}$ 标量能量泛函 $\widetilde{\mathcal{J}}(\mathbf{e}) := \frac{1}{2}(\mathbf{e} - \mathbf{e}^m)^\top A_h^{-1}(\mathbf{e} - \mathbf{e}^m) + \Delta t \sum_i \widehat{\Phi}(e_i)$（请写出 $\Phi$ 的凸原函数 $\widehat{\Phi}(e)$ 的显式分段二次表达式！）。
2. 编写一段 40 行以内的 Python 求解程序（利用逐点非线性 Gauss–Seidel 扫描或半光滑牛顿迭代在每步将残差压至 $10^{-11}$），绘制界面位置 $s_h(t)$ 曲线，讨论为何粗糙网格上直接读取零等值点会出现微小的“阶梯停顿平台（Grid Locking）”，并给出利用相变网格单元内焓分数 $\chi_i = e_i / L \in (0, 1)$ 进行亚网格线性重构消除阶梯伪影的方法！

> **【思路提示】** 记原函数 $\widehat{\Phi}(e) := \int_0^e \Phi(s)\,ds = \frac{1}{2}\min(e,0)^2 + \frac{1}{2}\max(e-L, 0)^2$（它是凸 $C^{1,1}$ 函数！）。注意直接对 $e$ 写二次差分不是对称梯度，绝妙技巧是作**离散对偶势或 $H^{-1}$ 逆矩阵范数极小化**：令离散拉普拉斯对称正定矩阵为 $A_h$（即 $(-\Delta_h)$），原方程改写为 $A_h^{-1}(\mathbf{e} - \mathbf{e}^m) + \Delta t\,\boldsymbol{\Phi}(\mathbf{e}) = \mathbf{0}$，这恰好是严格凸泛函 $\widetilde{\mathcal{J}}(\mathbf{e}) := \frac{1}{2}(\mathbf{e} - \mathbf{e}^m)^\top A_h^{-1}(\mathbf{e} - \mathbf{e}^m) + \Delta t \sum_i \widehat{\Phi}(e_i)$ 的精确欧拉-拉格朗日梯度为零条件！在逐点 Gauss–Seidel 迭代中，单变量标量方程 $e_i + 2\mu \Phi(e_i) = b_i\ (\mu = \Delta t / \Delta x^2 > 0)$ 的左端是斜率在 $1$ 与 $1 + 2\mu$ 之间切换的严格递增三段折线，无需任何导数搜索即可用三行 `if-elif-else` 分支**一步解析求逆**！当界面穿过第 $i$ 个控制体时，在 $e_i$ 从 $0$ 爬升到 $L$ 的若干时间步内 $T_i = \Phi(e_i) \equiv 0$ 纹丝不动导致粗网格阶梯平台；而单元融化体积分数恰为 $\chi_i = e_i / L$，故真实亚网格界面位置精确重构为 $s_h(t) = \big(\sum_{e_i \ge L} 1 + \sum_{0 < e_i < L} \frac{e_i}{L}\big)\Delta x$，光滑度瞬间提升一个量级！

**习题 21.8（基于 ADMM 高精网格数值探测 Weiss 能量量子化跃迁与拓扑合并奇点）**
修改 `§21.1.5` 给出的二维谱对角化 ADMM 障碍求解器 `solve_obstacle_admm_2d`（建议网格加密至 $N = 1023$，收敛容差设为 $10^{-11}$，外力设为 $f \equiv 0$），在正方形 $\Omega = (-1, 1)^2$ 上考察带双峰间距参数 $a \in [0.2, 0.6]$ 的四次光滑双峰刚性障碍物：
$$\psi_a(x, y) := 0.35 - 2.0\big(x^2 - a^2\big)^2 - 2.5 y^2.$$
1. 在 $a$ 从 $0.55$ 逐步减小至 $0.25$ 的参数扫描中，定位两个左右对称的卵圆形接触斑块在原点 $(0,0)$ 刚刚相切融合的临界分岔参数 $a_c$（精确至三位小数），观察此时自由边界在原点附近呈现的双侧尖点（或薄桥）形态。
2. 在临界态 $a = a_c$ 下，令净间隙 $w = u - \psi_{a_c}$，并在局部对坐标作有效曲率归一化（注意在原点处有效曲率常数为 $\lambda_0 := -\Delta\psi_{a_c}(0,0) = -8a_c^2 + 5.0 > 0$，故取重标度函数 $\tilde{w} = w / \lambda_0$ 使悬空区满足 $\Delta\tilde{w} \approx 1$）。分别围绕一个普通光滑外侧自由边界点 $x_{\mathrm{reg}} \in \operatorname{Reg}(\Gamma)$ 与中心合并奇异点 $x_{\mathrm{sing}} = (0,0) \in \Sigma(\Gamma)$，在半径序列 $r \in [6h, 0.25]$ 上数值积分计算二维 **Weiss 修正能量** $(21.18)$：
   $$\mathcal{W}(r; \tilde{w}, x_0) = \frac{1}{r^4}\int_{B_r(x_0)} \left(\frac{1}{2}|\nabla\tilde{w}|^2 + \tilde{w}\right)dx - \frac{1}{r^5}\int_{\partial B_r(x_0)} \tilde{w}^2\,ds.$$
   绘制两条 $\mathcal{W}(r)$ 随 $r \downarrow 0$ 的单调下降曲线，定量验证：在正则点处曲线收敛于理论基态能级 $\Theta_{\mathrm{reg}} = \frac{\pi}{32} \approx 0.09817$，而在中心拓扑合并奇异点处曲线精准停留在**双倍量子化能级** $2\Theta_{\mathrm{reg}} = \frac{\pi}{16} \approx 0.19635$！

> **【思路提示】** 注意在原点 $(0,0)$ 处，$\psi_a(0,0) = 0.35 - 2a^4$：当 $a = 0.55$ 时中心鞍谷极深（$\psi_a(0,0) \approx 0.167$），薄膜在左右双峰 $x = \pm 0.55$（峰值 $0.35$）之间直接凌空架桥跨过原点（$u(0,0) > \psi_a(0,0)$）；随着 $a$ 减小，鞍谷抬升，临界合并点 $a_c$ 恰由 $u_a(0,0) - \psi_a(0,0)$ 首次触零且左右接触区连通的阈值决定（二分搜索约在 $a_c \approx 0.39$ 附近，此时 $-\Delta\psi_{a_c}(0,0) = 5 - 8a_c^2 \approx 3.78 > 0$ 严格非退化！）。在均匀笛卡尔网格上高精度计算小圆盘积分 $\int_{B_r}$ 与圆周线积分 $\int_{\partial B_r}$ 时，切忌直接对锯齿状网格像素求和（会导致 $O(h/r)$ 几何面积抖动噪声掩盖单调性！），应当在极坐标 $(r_m, \theta_j)$ 高斯求积节点上对网格解 $\tilde{w}$ 及其中心差分梯度 $\nabla_h \tilde{w}$ 执行**双三次样条插值（`scipy.interpolate.RectBivariateSpline`）**，即可在屏幕上绘制出两条平滑单调、精确指向 $\frac{\pi}{32}$ 与 $\frac{\pi}{16}$ 的教科书级量子化分岔曲线！
