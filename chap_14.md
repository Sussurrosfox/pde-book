# 第 14 章：双曲守恒律与激波理论——从超音速音爆、水跃到欧拉气体动力学

作为第四卷“非线性波、激波物理与粘性解几何”的开篇之章，本章将正面破解我们在第 2 章 §2.4（特征投影折叠、梯度灾变与精确破裂时间公式）末尾留下的那个悬念已久的数学物理危机：在一阶非线性双曲方程中，哪怕初始场如丝绸般无穷阶光滑且紧支微小，只要波速依赖于波幅，走得快的波峰终究会追上前方走得慢的波谷。在精确有限的破裂时刻 $T_*$，三维图像空间中原本温顺的特征编织曲面轰然向底空间翻折成“S”形三值悬崖，空间导数 $|\partial_x u|$ 直冲无穷大，宣告经典光滑偏微分方程解的彻底死亡。

然而，当我们抬起头审视真实的物理宇宙——超音速战斗机刺破音障时空气密度并没有分裂成三个平行数值，高速公路急刹追尾后车流没有彼此穿透重叠，打开厨房水龙头冲击不锈钢水槽底盘时疾驰的薄水膜也没有因为斜率爆破而凭空蒸发。相反，大自然在光滑性崩溃的灰烬上展现出了惊心动魄的自洽秩序：场量在极薄的空间过渡层内自发浓缩为一道以精确速度推进的锐利跳跃锋面——**激波（Shock Wave）**。

究竟是什么力量在导数死去之后接管了物理场的演化命运？本章将用现代几何分析与连续介质物理相交融的语言，揭晓三大核心图景：

1. **积分守恒律的绝境重生与割线几何**：在第 1 章 §1.1（控制体通量平衡与连续介质假设）中，积分形式的质量、动量、能量守恒律原本是比偏微分方程更根本的物理母体。一旦放弃逐点求导的执念，将光滑偏导数通过分部积分转移到光滑检验探针上（分布弱解），跨间断面的时空高斯散度平衡便化身为优雅的 **Rankine–Hugoniot 跳跃条件**——激波速度不再是通量曲线的切线斜率，而是连接左右状态的**割线斜率**，并在几何上强制执行“削峰填谷面积严格相等”的 **Whitham 等面积法则**。
2. **热力学第二定律的因果裁决与凸包几何**：仅靠积分守恒律竟会放出无穷多组荒谬的“膨胀伪激波”（时间倒流的幽灵弱解）。唯有唤回微米级激波层内的分子粘性摩擦耗散（消失粘性极限 $\varepsilon\partial_x^2 u^\varepsilon$），热力学不可逆熵增才会化身 **Lax 特征因果熵锥**（左右特征线必须单向冲入激波湮灭）与 **Kružkov 绝对值熵簇 $|u-k|$**，锁死全局唯一的 $L^1$ 收缩半群；当通量函数出现非凸拐点（如油水两相多孔渗流）时，一幅橡皮筋上下凸包图即可秒解复杂的“稀疏波+接触激波”复合结构，并在大时间下将任意紧支扰动雕刻成超音速双响音爆的普适锯齿 **N-波**。
3. **多分量相空间纤维编织与高阶激波捕捉计算**：跃升至 $m \times m$ 严格双曲方程组（如可压缩气体欧拉方程组与浅水 Saint–Venant 方程组），特征场分化为产生激波/稀疏扇的**真非线性场**与产生等压等速密度跳变的**线性退化接触间断场**。在多维状态相空间中，稀疏波积分曲线与激波 Hugoniot 轨迹以二阶曲率吻合相切、横截编织出 Sod 激波管的三波星区精确解；而在波与波的无穷次碰撞散射中，**Glimm 二次波交互势**在有界变差空间 $BV$ 内实现了精妙的势能记账抵消，并与突破线性阶数屏障的 **Godunov / WENO 有限体积算法**共同铸就了当代航空航天计算流体力学的基石。

---

## 14.1 光滑性死亡后的积分重生：弱解、Rankine–Hugoniot 跳跃条件与等面积法则

### 14.1.1 物理现场与几何发问：厨房水槽里的圆形水跃与梯度灾变后的世界

无须仰望万米高空的超音速战机，任何人在自家厨房拧开水龙头，都能亲眼目睹一道货真价实的流体力学激波：当一股竖直水柱砸向平坦的水槽底盘并向四周径向铺开时，紧贴落水点周围是一圈薄如蝉翼、流速极快、表面晶莹平滑的浅水层（流速大于重力表面波速 $\sqrt{gh}$，即弗劳德数 $\mathrm{Fr} = v/\sqrt{gh} > 1$ 的**超临界流**）；然而在距离中心几厘米的某个精确半径处，水面毫无征兆地竖直隆起一道翻滚着微弱涡旋的环形水墙，水深瞬间暴涨数倍，流速骤然放缓为平缓深水层（$\mathrm{Fr} < 1$ 的**亚临界流**）。这道静立在厨房水槽中的环形悬崖，便是流体力学中著名的**水跃（Hydraulic Jump）**——它在数学上与超音速飞机机头前的弓形激波、钱塘江涌潮的排空水墙以及高速公路上的幽灵堵车锋面同属一个家族：双曲守恒律的运动（或驻定）间断解。

让我们回到一维空间 $\mathbb{R}$ 上的标量守恒律原型：

$$\partial_t u + \partial_x f(u) = 0, \qquad (x, t) \in \mathbb{R} \times (0, \infty) \tag{14.1}$$

其中 $u(x,t) \in \mathbb{R}$ 是守恒物理量的空间线密度（如气体密度、水深或车流密度），$f(u)$ 是光滑非线性通量函数，其导数 $\lambda(u) := f'(u)$ 给出振幅为 $u$ 的局部扰动的**特征传播速度**。

回顾第 2 章 §2.4（特征投影折叠、梯度灾变与精确破裂时间公式），只要 $u$ 保持 $C^1$ 光滑，链式法则允许我们将式（14.1）展开为拟线性平流形式 $\partial_t u + f'(u)\partial_x u = 0$。沿着特征直线 $x(t) = x_0 + f'(u_0(x_0))t$，场值 $u$ 恒定守恒，而空间斜率 $q(t) = \partial_x u(x(t), t)$ 满足非线性 Riccati 爆破方程 $\dot{q} = -f''(u_0) q^2$。一旦初始剖面存在压缩区使得 $\min_{x_0 \in \mathbb{R}} \big[f''(u_0(x_0)) u_0'(x_0)\big] < 0$，斜率必然在精确的有限破裂时刻

$$T_* = \frac{-1}{\min_{x_0 \in \mathbb{R}} \big[ f''(u_0(x_0))\, u_0'(x_0) \big]} < +\infty$$

发散至 $-\infty$。在 $t > T_*$ 之后，特征编织曲面在 $(x,t,u)$ 空间中折叠为三值海浪曲线。

这里立即浮现出两个触及偏微分方程灵魂的几何与物理发问：

1. **为什么物理定律容许导数死亡，却绝不容许积分失效？** 回溯第 1 章 §1.1，方程（14.1）并非大自然的原始公理，它的真正源头是对任意空间区间 $[x_1, x_2]$ 上的总质量执行的**积分通量平衡定律**：
   $$\frac{d}{dt} \int_{x_1}^{x_2} u(x,t)\,dx = f\big(u(x_1, t)\big) - f\big(u(x_2, t)\big) \tag{14.2}$$
   即使区间 $(x_1, x_2)$ 内部横亘着一道水深或气压发生有限跳跃的悬崖，$u(\cdot, t)$ 作为有界可积函数（$L^\infty$）其积分总质量依然定义得清清楚楚，两端边界 $x_1, x_2$ 流入流出的通量也毫不含糊！真正崩溃的只是从式（14.2）迈向式（14.1）时强加的“在区间内部将 $\frac{d}{dt}$ 搬进积分号并对 $f(u)$ 应用经典牛顿—莱布尼茨公式”的光滑性假定。
2. **警钟：一旦出现间断，非线性代数等价变换将彻底失效！** 以无粘 Burgers 方程 $\partial_t u + u\partial_x u = 0$ 为例。对于任何 $C^1$ 光滑解，在方程两侧同乘 $2u$，由链式法则立得
   $$\partial_t\left(\frac{1}{2}u^2\right) + \partial_x\left(\frac{1}{2}u^3\right) = 0 \quad \text{与} \quad \partial_t(u^2) + \partial_x\left(\frac{2}{3}u^3\right) = 0$$
   在经典光滑微积分的国度里，$\partial_t u + \partial_x\left(\frac{1}{2}u^2\right) = 0$ 与 $\partial_t(u^2) + \partial_x\left(\frac{2}{3}u^3\right) = 0$ 是完完全全等价的同一个方程。然而，正如第 10 章 §10.2（Schwartz 不可能定理）所揭示的，当 $u$ 包含阶跃间断时，$\partial_x u$ 含有 Dirac 脉冲 $\delta_{s(t)}$，它与不连续阶跃函数 $u$ 的逐点乘积 $u\,\partial_x u$ 在广义函数意义下是**病态模糊的**！只有写成严格散度形式 $\partial_t(\text{密度}) + \partial_x(\text{通量}) = 0$ 的方程才能推广至间断解，而且**选择谁放在时间导数 $\partial_t(\cdot)$ 内部，直接对应着选择哪条物理守恒律（动量守恒还是机械能守恒）在跨过激波时严格成立**——我们马上就会看到，这两条散度方程对同一个阶跃初值算出的激波传播速度截然不同！

### 14.1.2 分布弱解定义与跨激波曲线 Rankine–Hugoniot 割线斜率定理

为了在允许间断的函数空间 $L^\infty$ 中严格复活积分守恒律，我们借助第 10 章 §10.1（检验函数与分布空间）的探针测量思想：不再对粗糙场 $u$ 与 $\mathbf{f}(u)$ 强行求偏导，而是乘以紧支光滑检验函数 $\varphi \in C_c^\infty$ 并在整个开上半时空 $\mathbb{R}^n \times [0, \infty)$ 上执行一次分部积分，将时空导数干净利落地转嫁到光滑探针 $\varphi$ 身上。

考虑一般 $n$ 维空间标量守恒律的 Cauchy 初值问题：

$$\begin{cases} \partial_t u + \nabla \cdot \mathbf{f}(u) = 0, & (x, t) \in \mathbb{R}^n \times (0, \infty), \\ u(x, 0) = u_0(x), & x \in \mathbb{R}^n, \end{cases} \tag{14.3}$$

其中通量向量场 $\mathbf{f} = (f_1, \dots, f_n) \in C^1(\mathbb{R}; \mathbb{R}^n)$，初值 $u_0 \in L^\infty(\mathbb{R}^n)$。若假设 $u \in C^1(\mathbb{R}^n \times [0, \infty))$ 是经典解，任取紧支光滑检验函数 $\varphi \in C_c^\infty(\mathbb{R}^n \times [0, \infty))$（注意 $\varphi(x,0)$ 允许非零以捕捉初值迹！），将方程乘以 $\varphi$ 并在 $\mathbb{R}^n \times (0, \infty)$ 上分部积分，空间无穷远与大时间顶部的边界项因 $\varphi$ 紧支而全部归零，仅留下底面 $t = 0$ 的初值项。将这一最终积分恒等式提升为定义，便得到了现代双曲理论的基石：

**定义 14.1（标量守恒律的分布弱解）** 设 $u_0 \in L^\infty(\mathbb{R}^n)$。若可测有界函数 $u \in L^\infty(\mathbb{R}^n \times (0, \infty))$ 对任意光滑检验函数 $\varphi \in C_c^\infty(\mathbb{R}^n \times [0, \infty))$ 均满足积分恒等式：

$$\int_0^\infty \int_{\mathbb{R}^n} \big( u(x,t)\,\partial_t \varphi(x,t) + \mathbf{f}(u(x,t))\cdot \nabla \varphi(x,t) \big)\,dx\,dt + \int_{\mathbb{R}^n} u_0(x)\,\varphi(x,0)\,dx = 0, \tag{14.4}$$

则称 $u$ 为 Cauchy 问题（14.3）在全时空上的一个**分布弱解（Distributional Weak Solution）**。

弱解定义（14.4）在光滑区自动退化为经典偏微分方程，而在跨越光滑间断超曲面时，它究竟对左右极限状态施加了怎样刚性的几何代数约束？下面的核心定理给出了完整答案。

**定理 14.1（Rankine–Hugoniot 跳跃条件）** 设开集 $V \subset \mathbb{R}^n \times (0, \infty)$ 被一张 $C^1$ 光滑的 $n$ 维时空超曲面 $\Sigma$ 分割为互不相交的两个开子集 $V_-$ 与 $V_+$。设 $u \in L^\infty(\mathbb{R}^n \times (0, \infty))$ 在 $V_-$ 与 $V_+$ 内部各自属于 $C^1$ 类，且从 $V_\pm$ 两侧逼近 $\Sigma$ 上每一点 $(x,t) \in \Sigma$ 时分别存在连续单侧极限 $u_-(x,t)$ 与 $u_+(x,t)$。记从 $V_-$ 指向 $V_+$ 的单位时空外法向量为 $\boldsymbol{\nu}_{x,t} = (\tilde{\boldsymbol{\nu}}_x, \tilde{\nu}_t) \in \mathbb{R}^n \times \mathbb{R}\ (|\tilde{\boldsymbol{\nu}}_x|^2 + \tilde{\nu}_t^2 = 1)$，并记跨 $\Sigma$ 的跳跃算子为 $[w] := w_+ - w_-$。则 $u$ 在开集 $V$ 内满足分布弱解恒等式（14.4），**当且仅当**同时满足以下两条：
1. **片内经典守恒**：在光滑子区域 $V_-$ 与 $V_+$ 内部逐点成立经典偏微分方程 $\partial_t u + \nabla\cdot\mathbf{f}(u) = 0$；
2. **界面法向通量平衡**：在间断超曲面 $\Sigma$ 上处处成立广义跳跃方程
   $$\tilde{\nu}_t\,[u] + \tilde{\boldsymbol{\nu}}_x \cdot [\mathbf{f}(u)] = 0 \quad \text{于 } \Sigma \text{ 上。} \tag{14.5}$$

特别地：
- 在 $n$ 维空间中，若 $\Sigma$ 是以空间单位法向 $\boldsymbol{\nu}(x,t) \in \mathbb{S}^{n-1}$（由 $u_-$ 侧指向 $u_+$ 侧）及法向推进速率 $\sigma(x,t) \in \mathbb{R}$ 演化的运动波前，则时空法向正比于 $(\boldsymbol{\nu}, -\sigma)$，式（14.5）化为 $\sigma\,[u] = [\mathbf{f}(u)]\cdot\boldsymbol{\nu}$；
- 在**一维空间 $n = 1$** 中，设间断轨迹为光滑时空曲线 $\Sigma = \{ (x, t) : x = s(t) \}$，$V_- = \{ x < s(t) \}$ 为波后左侧区域，$V_+ = \{ x > s(t) \}$ 为波前右侧区域。当 $[u] = u_+ - u_- \neq 0$ 时，瞬时激波传播速度 $\dot{s}(t) = \frac{ds}{dt}$ 精确满足著名的 **Rankine–Hugoniot 公式**：
  $$\dot{s}(t) = \frac{f(u_+) - f(u_-)}{u_+ - u_-} = \frac{[f(u)]}{[u]}. \tag{14.6}$$

**【证明几何策略】** 检验函数 $\varphi \in C_c^\infty(V)$ 是可以任意移动和缩小的显微镜探针。当我们将探针支集完全塞进左半区 $V_-$ 或右半区 $V_+$（避开裂缝 $\Sigma$）时，$u$ 在支集内光滑，分部积分直接还原出片内经典方程；而当我们将探针支集骑跨在裂缝 $\Sigma$ 之上时，不能直接对整个 $V$ 用高斯散度定理，而必须将积分拆成 $V_-$ 与 $V_+$ 两块分别施用散度定理（或者直接援引第 10 章 §10.2 的跨曲面 Green–Gauss 分布跳跃公式）——此时两块光滑体积内部的积分因经典方程成立而双双归零，唯独裂缝 $\Sigma$ 两侧方向相反的边界法向面积分无法抵消，面对面碰撞凝结成式（14.5）！

**证明** 任取 $\varphi \in C_c^\infty(V)$（因 $V \subset \mathbb{R}^n \times (0,\infty)$ 不接触底面 $t=0$，定义式（14.4）中初值积分项为零）。将 $(n+1)$ 维时空向量场记作 $\mathbf{G}(u) := (\mathbf{f}(u), u) \in \mathbb{R}^n \times \mathbb{R}$，时空散度记作 $\operatorname{div}_{x,t}\mathbf{G}(u) = \nabla\cdot\mathbf{f}(u) + \partial_t u$。则弱解条件（14.4）即 $\iint_V \mathbf{G}(u)\cdot\nabla_{x,t}\varphi\,dx\,dt = 0$。

**第一步（避开间断面定位经典方程）**：任取完全支承于 $V_-$ 内部的检验函数 $\varphi \in C_c^\infty(V_-)$。因 $u \in C^1(V_-)$，直接应用高斯散度定理得
$$0 = \iint_{V_-} \mathbf{G}(u)\cdot\nabla_{x,t}\varphi\,dx\,dt = -\iint_{V_-} \big(\partial_t u + \nabla\cdot\mathbf{f}(u)\big)\varphi\,dx\,dt.$$
由 $\varphi \in C_c^\infty(V_-)$ 的任意性与基本变分引理，在 $V_-$ 内逐点有 $\partial_t u + \nabla\cdot\mathbf{f}(u) = 0$。同理在 $V_+$ 内亦逐点成立。

**第二步（骑跨间断面提取跳跃条件）**：现取一般 $\varphi \in C_c^\infty(V)$ 使其支集横跨 $\Sigma$。注意到对于 $V_-$ 而言，$\Sigma$ 上的外法向恰为 $+\boldsymbol{\nu}_{x,t} = (\tilde{\boldsymbol{\nu}}_x, \tilde{\nu}_t)$；而对于相邻区域 $V_+$ 而言，$\Sigma$ 上的外法向则反向为 $-\boldsymbol{\nu}_{x,t}$！将积分域 $V$ 拆分为 $V_- \cup V_+$（测度为零的超曲面 $\Sigma$ 不影响 Lebesgue 体积积分），分别在 $V_-$ 与 $V_+$ 上对光滑场 $\varphi\,\mathbf{G}(u)$ 应用时空高斯散度定理：
$$\begin{aligned}
0 &= \iint_{V_-} \mathbf{G}(u)\cdot\nabla_{x,t}\varphi\,dx\,dt + \iint_{V_+} \mathbf{G}(u)\cdot\nabla_{x,t}\varphi\,dx\,dt \\
&= -\iint_{V_-} \underbrace{\big(\partial_t u + \nabla\cdot\mathbf{f}(u)\big)}_{=0}\varphi\,dx\,dt + \int_\Sigma \big( u_- \tilde{\nu}_t + \mathbf{f}(u_-)\cdot\tilde{\boldsymbol{\nu}}_x \big)\varphi\,d\mathcal{H}^n \\
&\quad -\iint_{V_+} \underbrace{\big(\partial_t u + \nabla\cdot\mathbf{f}(u)\big)}_{=0}\varphi\,dx\,dt - \int_\Sigma \big( u_+ \tilde{\nu}_t + \mathbf{f}(u_+)\cdot\tilde{\boldsymbol{\nu}}_x \big)\varphi\,d\mathcal{H}^n \\
&= -\int_\Sigma \Big( \tilde{\nu}_t\,(u_+ - u_-) + \tilde{\boldsymbol{\nu}}_x\cdot\big(\mathbf{f}(u_+) - \mathbf{f}(u_-)\big) \Big)\varphi\,d\mathcal{H}^n,
\end{aligned}$$
其中 $d\mathcal{H}^n$ 为 $\Sigma$ 上的 $n$ 维诱导面积测度。由于 $\varphi|_\Sigma$ 可遍历 $\Sigma \cap V$ 上的任意紧支光滑函数且被积跳跃项连续，必在 $\Sigma$ 上处处有 $\tilde{\nu}_t[u] + \tilde{\boldsymbol{\nu}}_x\cdot[\mathbf{f}(u)] = 0$。反之，若性质 1 与性质 2 同时成立，逆向阅读上述等式链即知对一切 $\varphi \in C_c^\infty(V)$ 均有 $\iint_V \mathbf{G}(u)\cdot\nabla_{x,t}\varphi\,dx\,dt = 0$。

最后在一维情形 $n=1$ 下，曲线 $\Sigma : x - s(t) = 0$ 的梯度向量 $(1, -\dot{s}(t))$ 从左区 $V_-=\{x-s(t)<0\}$ 指向右区 $V_+=\{x-s(t)>0\}$，单位化后得 $(\tilde{\nu}_x, \tilde{\nu}_t) = \frac{(1, -\dot{s}(t))}{\sqrt{1 + \dot{s}(t)^2}}$。代入式（14.5）消去正分母，即得 $-\dot{s}(t)(u_+ - u_-) + \big(f(u_+) - f(u_-)\big) = 0$，整理即式（14.6）。$\blacksquare$

> **【物理洞察：随激波运动观察者的质量账本与守恒型选取的生死铁律】**
> 我们可以用一秒钟的物理心算直接读懂式（14.6）：站在以速度 $\dot{s}$ 向右推进的激波锋面上（随波运动参考系），左侧物质以相对速度 $(-\dot{s})$ 从锋面流出（携走固定坐标下的对流通量 $f(u_-)$），右侧物质以相对速度 $(-\dot{s})$ 向锋面迎面撞入；或者在静止实验室坐标系中，在微小时间 $\Delta t$ 内，激波向右扫过宽度为 $\Delta x = \dot{s}\Delta t$ 的窄条区间，将该窄条内的场量从原先的右态 $u_+$ 替换为左态 $u_-$，净增加的总质量为 $(u_- - u_+)\dot{s}\Delta t$，这必须严格等于同一时段内左端涌入通量减去右端流出通量 $\big(f(u_-) - f(u_+)\big)\Delta t$！两边同除以 $(u_- - u_+)\Delta t$，立刻得到 $\dot{s} = \frac{f(u_-) - f(u_+)}{u_- - u_+} = \frac{f(u_+) - f(u_-)}{u_+ - u_-}$（注意分子分母同乘 $-1$ 完全对称，无论用“右减左”还是“左减右”结果分毫不差！）。
>
> 现在回看 §14.1.1 的警示：对于阶跃初值 $u_- = 2,\ u_+ = 0$，标准 Burgers 守恒律 $\partial_t u + \partial_x(\frac{1}{2}u^2) = 0$ 给出的激波速度是 $\dot{s}_1 = \frac{\frac{1}{2}(0)^2 - \frac{1}{2}(2)^2}{0 - 2} = 1$；而形式上在光滑区等价的平方守恒律 $\partial_t(u^2) + \partial_x(\frac{2}{3}u^3) = 0$ 给出的激波速度却是 $\dot{s}_2 = \frac{\frac{2}{3}(0)^3 - \frac{2}{3}(2)^3}{0^2 - 2^2} = \frac{4}{3} \neq 1$！这就是为什么在真实气体动力学中，绝不能把非守恒对流速度方程 $\partial_t v + v\partial_x v + \frac{1}{\rho}\partial_x p = 0$ 或熵方程拿去做弱解积分，而**必须且只能对物理学中真正跨激波守恒的三大基本密度——质量密度 $\rho$、动量密度 $\rho v$ 与总能量密度 $E$——建立弱形式**！

> **【几何透视：通量图像上的切线斜率 vs 割线斜率】**
> 将通量函数绘制在平面坐标系 $(u, f(u))$ 上，式（14.6）呈现出一幅极其美妙的微分几何对比图景：
> - **无穷小连续波（声波 / 特征波）**：传播速度 $\lambda(u) = f'(u)$ 是曲线 $y = f(u)$ 在点 $(u, f(u))$ 处的**切线斜率**；
> - **有限振幅间断波（激波）**：传播速度 $\dot{s} = \frac{f(u_+) - f(u_-)}{u_+ - u_-}$ 是曲线 $y = f(u)$ 上连接左态点 $P_- = (u_-, f(u_-))$ 与右态点 $P_+ = (u_+, f(u_+))$ 的**割线（弦）斜率**！
>
> 根据微分中值定理，在区间 $(u_+, u_-)$ 内必存在介值 $\tilde{u}$ 使得 $\dot{s} = f'(\tilde{u})$。当激波强度趋于无穷小时（弱激波极限 $u_+ \to u_-$），割线连续退化为切线，$\dot{s} \to f'(u_-)$，激波速度无缝衔接至经典声速！特别地，对于二次抛物线通量 $f(u) = \frac{1}{2}u^2$（Burgers 方程），抛物线上任意两点间的割线斜率恒等于两端点切线斜率的算术平均：$\dot{s} = \frac{1}{2}(u_- + u_+)$！

![图 14.1：跨激波曲线的时空药盒散度平衡与通量割线斜率几何](./img/fig_14_1.png)

*图 14.1：跨激波超曲面的分布散度平衡与通量割线几何。(a) 在分裂开集 $V_- \cup V_+$ 上应用时空高斯散度定理，内部光滑积分归零，界面 $\Sigma$ 两侧反向法向通量浓缩出 Rankine–Hugoniot 跳跃律；(b) 在通量平面 $(u, f(u))$ 上，无穷小特征波速为切线斜率 $f'(u)$，而有限振幅激波速度 $\dot{s}$ 恰为连接左右状态点的割线斜率。*

### 14.1.3 Whitham 等面积削峰填谷法则：多值翻折曲面的积分手术

既然特征线在破裂时刻 $T_*$ 之后把初始光滑波形送成了一条向前倾倒翻折的“S”形三值曲线 $\Gamma_{\text{multi}}(t)$，我们能否不解偏微分方程，直接在任意时刻 $t > T_*$ 的多值几何曲线上“动一刀外科手术”，一眼定位出真实激波断崖 $x = s(t)$ 的精确位置？英国应用数学大师 G. B. Whitham 给出了一个令无数物理学家与工程师拍案叫绝的纯几何构造——**等面积削峰填谷法则（Whitham's Equal-Area Rule）**。

让我们先在最透明的无粘 Burgers 方程 $\partial_t u + \partial_x\left(\frac{1}{2}u^2\right) = 0$ 上严格证明这一几何奇迹，随后将其自然推广至一般严格凸守恒律。

**定理 14.2（Whitham 等面积割补法则）** 考虑无粘 Burgers 方程 $\partial_t u + \partial_x\left(\frac{1}{2}u^2\right) = 0$，设光滑初值 $u_0 \in C^1(\mathbb{R})$ 在 $t > T_*$ 时刻的特征参数曲线为
$$\Gamma_{\text{multi}}(t) := \Big\{ \big( X(\xi, t),\, U(\xi, t) \big) = \big( \xi + u_0(\xi) t,\, u_0(\xi) \big) : \xi \in \mathbb{R} \Big\}.$$
设在 $t > T_*$ 时，单值弱解仅含有一道位于 $x = s(t)$ 的激波，它将翻折曲线截断并连接了左支上某条特征线（出发脚点为 $\xi_-(t)$）与右支上某条特征线（出发脚点为 $\xi_+(t)$，且 $\xi_-(t) < \xi_+(t)$），即
$$s(t) = \xi_-(t) + u_0(\xi_-(t))\,t = \xi_+(t) + u_0(\xi_+(t))\,t, \qquad u_\pm(t) = u_0(\xi_\pm(t)). \tag{14.7}$$
则激波轨迹 $s(t)$ 在区间 $(T_*, T)$ 上处处满足 Rankine–Hugoniot 条件 $\dot{s}(t) = \frac{1}{2}\big(u_-(t) + u_+(t)\big)$ 且在 $T_*$ 处从尖点连续生长（$\xi_\pm(T_*) = \xi_*$），**当且仅当**竖直直线 $x = s(t)$ 截断多值翻折回环（对应参数区间 $\xi \in [\xi_-(t), \xi_+(t)]$）所削去的上半叶波峰前倾面积 $A_{\text{crest}}(t)$ 与填补的下半叶波谷凹陷面积 $A_{\text{trough}}(t)$ 严格相等，即有向环路面积积分为零：

$$\int_{\xi_-(t)}^{\xi_+(t)} \big( X(\xi, t) - s(t) \big)\,d u_0(\xi) = 0 \iff \int_{\xi_-(t)}^{\xi_+(t)} u_0(\xi)\,d\xi = \frac{1}{2}\big( u_0(\xi_-(t)) + u_0(\xi_+(t)) \big)\big(\xi_+(t) - \xi_-(t)\big). \tag{14.8}$$

**【证明几何策略】** 为什么竖直切一刀恰好遵循“削峰面积 = 填谷面积”？其物理底牌再朴素不过：**总质量守恒**！无论曲线翻折成多么扭曲的多值“S”形，参数映射 $\xi \mapsto (\xi + u_0(\xi)t,\, u_0(\xi))$ 对高度 $u$ 所围成的**有向黎曼—斯蒂尔杰斯面积**始终等于初始曲线下的真实总质量！用一根竖直断崖 $x = s(t)$ 切掉翻折回环后，要想让单值弱解与多值特征曲线拥有一模一样的总质量，竖直线右侧削掉的多余凸叶面积就必须一分不差地填进竖直线左侧缺失的凹叶面积之中！

**证明** 沿参数区间 $\xi \in [\xi_-(t), \xi_+(t)]$ 考察有向水平偏差积分 $I(t) := \int_{\xi_-(t)}^{\xi_+(t)} \big(X(\xi, t) - s(t)\big)\,u_0'(\xi)\,d\xi$（几何上，将 $u$ 视作纵坐标，$X(\xi,t) - s(t) > 0$ 的上半前倾叶贡献正面积 $+A_{\text{crest}}$，而 $X(\xi,t) - s(t) < 0$ 的下半回折叶贡献负面积 $-A_{\text{trough}}$，故 $I(t) = A_{\text{crest}}(t) - A_{\text{trough}}(t)$）。

代入 $X(\xi, t) = \xi + u_0(\xi) t$ 并对 $\xi$ 执行分部积分：
$$\begin{aligned}
I(t) &= \int_{\xi_-}^{\xi_+} (\xi - s)\,u_0'(\xi)\,d\xi + t \int_{\xi_-}^{\xi_+} u_0(\xi) u_0'(\xi)\,d\xi \\
&= \Big[ (\xi - s) u_0(\xi) \Big]_{\xi_-}^{\xi_+} - \int_{\xi_-}^{\xi_+} u_0(\xi)\,d\xi + \frac{t}{2}\big( u_+^2 - u_-^2 \big).
\end{aligned}$$
利用端点重合关系（14.7）：$\xi_+ - s = -u_+ t$ 以及 $\xi_- - s = -u_- t$，边界项化为
$$\Big[ (\xi - s) u_0(\xi) \Big]_{\xi_-}^{\xi_+} = -u_+^2 t + u_-^2 t = -t\big(u_+^2 - u_-^2\big).$$
将其代回上式，再注意到式（14.7）两式相减给出 $t(u_- - u_+) = \xi_+ - \xi_-$，故 $-\frac{t}{2}(u_+^2 - u_-^2) = \frac{t}{2}(u_- - u_+)(u_- + u_+) = \frac{1}{2}(u_- + u_+)(\xi_+ - \xi_-)$，于是精准得到恒等式：
$$I(t) = \frac{1}{2}\big(u_-(t) + u_+(t)\big)\big(\xi_+(t) - \xi_-(t)\big) - \int_{\xi_-(t)}^{\xi_+(t)} u_0(\xi)\,d\xi. \tag{14.9}$$
注意在破裂瞬间 $t = T_*$，左右脚点重合于尖点源 $\xi_-(T_*) = \xi_+(T_*) = \xi_*$，显然 $I(T_*) = 0$。现对 $I(t)$ 求关于时间 $t$ 的导数（利用 $\xi_\pm - s = -u_\pm t$ 消去端点导数项，或直接对定义式求导）：
$$\begin{aligned}
\frac{dI}{dt} &= \Big[ \big(\underbrace{X(\xi,t) - s(t)}_{=0 \text{ 于 }\xi=\xi_\pm}\big) u_0'(\xi)\,\dot{\xi} \Big]_{\xi_-}^{\xi_+} + \int_{\xi_-(t)}^{\xi_+(t)} \big( u_0(\xi) - \dot{s}(t) \big)\,u_0'(\xi)\,d\xi \\
&= \frac{1}{2}\big(u_+^2 - u_-^2\big) - \dot{s}(t)\,(u_+ - u_-) \\
&= (u_+ - u_-)\left[ \frac{1}{2}\big(u_+(t) + u_-(t)\big) - \dot{s}(t) \right]!
\end{aligned}$$
由于跨激波必有 $u_+(t) \neq u_-(t)$，上式一锤定音地表明：$\frac{dI}{dt} \equiv 0$（结合 $I(T_*) = 0$ 即 $I(t) \equiv 0$，等面积条件式（14.8）恒成立）**当且仅当** $\dot{s}(t) = \frac{1}{2}\big(u_-(t) + u_+(t)\big)$！$\blacksquare$

> **【延伸点拨：一般严格凸通量 $f''(u) > 0$ 下的等面积坐标】**
> 若通量 $f(u)$ 不是二次抛物线而是任意严格凸函数（如浅水波或等熵气体），在原平面 $(x, u)$ 上直接切竖直线不再保持面积相等吗？**完全保持！** 仔细审视上述证明：若我们不画 $(x, f'(u))$，而是依然在**真实守恒密度平面 $(x, u)$** 上考察曲线 $\Gamma_{\text{multi}}(t) = \{ (\xi + f'(u_0(\xi))t,\, u_0(\xi)) \}$，直接计算有向环路积分：
> $$\int_{\xi_-}^{\xi_+} \big(\xi + f'(u_0(\xi))t - s(t)\big)\,u_0'(\xi)\,d\xi = \Big[(\xi - s)u_0(\xi) + t f(u_0(\xi))\Big]_{\xi_-}^{\xi_+} - \int_{\xi_-}^{\xi_+} u_0(\xi)\,d\xi,$$
> 对时间 $t$ 求导同样立得 $\frac{d}{dt}\int_{\xi_-}^{\xi_+} (X - s)\,du_0 = \big(f(u_+) - f(u_-)\big) - \dot{s}(t)(u_+ - u_-)$！这意味着：**只要纵轴画的是真正的守恒量密度 $u$（而非波速 $c = f'(u)$），对于任何光滑通量 $f(u)$，Rankine–Hugoniot 跳跃条件在 $(x, u)$ 平面上都100%精确等价于多值曲线竖直截断的“削峰面积 = 填谷面积”！**（而在历史文献中，Whitham 常习惯用特征波速 $c = f'(u)$ 作纵轴以便让特征偏移写成线性的 $\xi + ct$，此时仅在弱激波近似 $f(u) \approx c_0 u + \frac{1}{2}\beta u^2$ 下在 $(x, c)$ 图上近似等面积；但在原守恒变量 $(x, u)$ 图上，等面积律是**零近似的精确数学定理**！）

让我们用等面积法则亲手算透一个经典的解析实例：**方波脉冲的激波追赶与抛物衰变**。设 Burgers 方程初值为紧支矩形脉冲：
$$u_0(x) = \begin{cases} 1, & 0 < x < 1, \\ 0, & x < 0 \text{ 或 } x > 1. \end{cases}$$
- 在后端 $x = 0$ 处，初值从 $0$ 向上跳至 $1$（加速拉开），特征线张开成线性稀疏斜坡 $u(x,t) = \frac{x}{t}\ (0 \le x \le t)$；
- 在前端 $x = 1$ 处，初值从 $1$ 陡降至 $0$（追尾压缩），在 $t = 0^+$ 瞬间形成一道激波！
  - **第一阶段（$0 < t \le 2$，平台尚未耗尽）**：激波左侧紧靠高度为 $1$ 的平台（$u_- = 1$），右侧为静止零态（$u_+ = 0$），故激波以恒定速度 $\dot{s} = \frac{1 + 0}{2} = \frac{1}{2}$ 匀速前进，$s(t) = 1 + \frac{1}{2}t$。注意后方稀疏波前缘以速度 $1$ 追赶，在 $t = 2$ 时刻恰好在 $x = 2$ 处追上激波，吞没整个顶部平台！
  - **第二阶段（$t > 2$，三角锯齿衰变）**：直接动用**等面积（总质量守恒）几何法则**！初始矩形总面积恒为 $\int_{\mathbb{R}} u_0(x)\,dx = 1 \times 1 = 1$。在 $t > 2$ 时，单值波形在 $[0, s(t)]$ 上是一个底边长为 $s(t)$、斜率为 $\frac{1}{t}$、右端峰值高度为 $u_-(t) = \frac{s(t)}{t}$ 的**直角三角形**！无需解微分方程，令直角三角形面积等于初始总质量 $1$：
    $$\frac{1}{2} \times \text{底 } s(t) \times \text{高 } \frac{s(t)}{t} = 1 \implies s(t) = \sqrt{2t}, \qquad u_{\max}(t) = \frac{s(t)}{t} = \sqrt{\frac{2}{t}} \quad (t \ge 2)!$$
    检验一下：$\dot{s}(t) = \frac{1}{\sqrt{2t}} = \frac{1}{2}\big(u_-(t) + 0\big)$，与 Rankine–Hugoniot 公式严丝合缝！激波被后方稀疏波追上后，传播速度发生减缓弯曲，波峰高度按 $t^{-1/2}$ 幂律衰减。

![图 14.2：Whitham 等面积削峰填谷几何法则与三维翻折曲面的激波截断](./img/fig_14_2.png)

*图 14.2：Whitham 等面积削峰填谷几何法则。(a) 三维图像空间中，光滑高斯初值在 $T_* = \sqrt{e/2}$ 后卷曲成的“S”形多值曲面被竖直激波面 $x = s(t)$ 截为单值断崖；(b) 在固定时刻 $t = 2.6$ 截面上，Rankine–Hugoniot 速度条件精确等价于削去的右侧波峰前倾面积 $A_{\text{crest}}$ 与填补的左侧波谷凹陷面积 $A_{\text{trough}}$ 严格相等。*

---

## 14.2 为什么弱解不唯一？膨胀伪激波危机、消失粘性极限与 Lax / Kružkov 熵条件

### 14.2.1 弱解的灾难性非唯一性：膨胀伪激波与时间反演佯谬

引入分布弱解定义（14.4）与 Rankine–Hugoniot 跳跃公式（14.6）之后，我们成功让解越过了梯度爆破时刻 $T_*$ 继续在全时间存活。然而，还没等数学家举杯庆祝，一场更加致命的危机便当头袭来：**放宽光滑性换来的存在性，竟是以彻底摧毁唯一性为代价的——同一个初值竟然可以冒出无穷多组截然不同的分布弱解！**

让我们解剖最典型的一维无粘 Burgers 方程膨胀黎曼问题（对应第 2 章 §2.3 红灯变绿灯瞬间：左方车辆倒退或慢行，右方车辆快行拉开）：

$$\partial_t u + \partial_x\left(\frac{1}{2}u^2\right) = 0, \qquad u_0(x) = \operatorname{sgn}(x) = \begin{cases} -1, & x < 0, \\ +1, & x > 0. \end{cases} \tag{14.10}$$

我们来检验以下几组候选函数在 $t > 0$ 时是否为满足定义 14.1 的合法分布弱解：

1. **候选解一（静止膨胀伪激波，Rarefaction / Expansion Shock）**：令场量永远冻结在初始阶跃上不动，即
   $$u_{\text{fake}}(x, t) = \begin{cases} -1, & x < 0, \\ +1, & x > 0. \end{cases}$$
   在 $x \neq 0$ 处 $u_{\text{fake}}$ 为常数，显然满足 $\partial_t u + u\partial_x u = 0$；在间断线 $x = s(t) \equiv 0$ 上，$u_- = -1,\ u_+ = +1$，代入 Rankine–Hugoniot 公式（14.6）算得：
   $$\dot{s} = \frac{\frac{1}{2}(+1)^2 - \frac{1}{2}(-1)^2}{(+1) - (-1)} = \frac{\frac{1}{2} - \frac{1}{2}}{2} = 0!$$
   分毫不差等于直线 $x = 0$ 的斜率！因此，定理 14.1 铁证如山地宣告：**$u_{\text{fake}}(x,t)$ 是百分之百严格的分布弱解**！然而在物理上它却荒唐透顶：左侧流体以速度 $-1$ 拼命向左逃离原点，右侧流体以速度 $+1$ 拼命向右逃离原点，中间原点处却没有变稀薄，仿佛有一台“无中生有造物机”源源不断地从虚空中吐出新物质向两侧对称喷射（仅就宏观净通量而言，左侧通量 $f(-1)=\frac{1}{2}$ 与右侧通量 $f(+1)=\frac{1}{2}$ 恰好收支相等，完美骗过了积分质量守恒账本！）。
2. **候选解二（连续中心稀疏波扇，Centered Rarefaction Fan）**：用从原点呈扇形散开的特征线簇 $x = \xi t\ (\xi \in [-1, 1])$ 连续填满真空楔形区：
   $$u_{\text{rare}}(x, t) = \begin{cases} -1, & x \le -t, \\ \dfrac{x}{t}, & -t < x < t, \\ +1, & x \ge t. \end{cases} \tag{14.11}$$
   此函数在 $t > 0$ 时全域连续且几乎处处光滑：在楔形内部 $\partial_t(x/t) + (x/t)\partial_x(x/t) = -\frac{x}{t^2} + \frac{x}{t^2} = 0$；在两条折角边界 $x = \pm t$ 上 $[u] = 0$，无需任何跳跃自动满足定理 14.1。这正是真实流体膨胀变稀薄的唯一物理演化！
3. **候选解无穷单参数族 $\{u_\alpha\}_{\alpha > 1}$（不可数无穷多组无界弱解！）**：这还不是最糟的！对**任意实参数 $\alpha > 1$**，令激波速度 $s_\alpha := \frac{\alpha + 1}{2} > 1$，构造四台阶分片常数函数：
   $$u_\alpha(x, t) = \begin{cases} -1, & x < -s_\alpha t, \\ -\alpha, & -s_\alpha t < x < 0, \\ +\alpha, & 0 < x < +s_\alpha t, \\ +1, & x > +s_\alpha t. \end{cases}$$
   逐一验算三条间断射线上的 Rankine–Hugoniot 条件：
   - 左射线 $x = -s_\alpha t$：$u_- = -1,\ u_+ = -\alpha \implies \frac{\frac{1}{2}(-\alpha)^2 - \frac{1}{2}(-1)^2}{-\alpha - (-1)} = \frac{\alpha^2 - 1}{2(1 - \alpha)} = -\frac{\alpha + 1}{2} = -s_\alpha$，严格吻合！
   - 中轴线 $x = 0$：$u_- = -\alpha,\ u_+ = +\alpha \implies \frac{\frac{1}{2}\alpha^2 - \frac{1}{2}(-\alpha)^2}{2\alpha} = 0$，严格吻合！
   - 右射线 $x = +s_\alpha t$：$u_- = +\alpha,\ u_+ = +1 \implies \frac{\frac{1}{2}(1)^2 - \frac{1}{2}\alpha^2}{1 - \alpha} = +\frac{\alpha + 1}{2} = +s_\alpha$，严格吻合！（注意左右两侧两道甚至都是合法的压缩激波，唯独中心 $x=0$ 藏着一道更猛烈的膨胀伪激波！）
   竟然对每一个实数 $\alpha \in (1, +\infty)$（乃至对 $\alpha \in (0, 1)$ 用两截小稀疏波夹一道中心膨胀伪激波），都能造出一个合法的分布弱解，且其 $L^\infty$ 振幅 $\alpha$ 可以冲上任意大的数值！

**病根诊断：时间箭头丢失了！** 审视无粘守恒律 $\partial_t u + \partial_x f(u) = 0$ 与弱解定义（14.4），如果做时空同时反演变换 $(x, t) \mapsto (-x, -t)$，方程与 Rankine–Hugoniot 割线公式 $\frac{(-dx)}{(-dt)} = \frac{[f(u)]}{[u]}$ **保持绝对不变**！把一道合法的压缩激波录成电影倒着播放，画面里就会出现一道“从陡峭悬崖无故崩塌裂开成两股背道而驰流体”的膨胀伪激波！在光滑阶段，流体力学是时间可逆的等熵过程；一旦特征线相撞形成激波，微观尺度上的分子剧烈碰撞已将宏观有序动能不可逆地耗散成了杂乱分子热运动能。丢掉了**热力学第二定律（单向时间箭头）**，单靠时间对称的质量/动量守恒，自然无法甄别谁是正演真解、谁是倒带幽灵！

### 14.2.2 物理救赎：消失粘性极限、微米激波层行波与凸熵不等式

怎样把被理想无粘假设抹去的微观热力学不可逆性请回偏微分方程？伟大的数学家与物理学家 Eberhard Hopf（1950）、Peter Lax（1954）与 Olga Oleinik（1957）指出了最直指物理本质的路径——**消失粘性法（Method of Vanishing Viscosity）**。

在真实大气中，超音速激波绝不是几何厚度严格为零的数学折线，而是一层厚度约为气体分子平均自由程量级（海平面空气中仅约 $\delta \sim 10^{-7}\,\mathrm{m}$，即 $0.1$ 微米！）的极薄过渡区。在平缓流动区，微小的分子运动粘度 $\varepsilon > 0$（第 6 章扩散系数！）乘以微弱的二阶导数 $\varepsilon \partial_x^2 u^\varepsilon$ 完全可以忽略不计；但唯独在这 $0.1$ 微米厚的激波层内部，场量在极短距离内发生剧烈跳变，$\partial_x^2 u^\varepsilon \sim O(\varepsilon^{-2})$ 放大了亿万倍，使得粘性扩散项 $\varepsilon \partial_x^2 u^\varepsilon \sim O(\varepsilon^{-1})$ 挺身而出，精准刹住了特征线的无限折叠，维持着整个激波层的动态平衡！

由此，我们声明：**唯有能作为带正粘性抛物正则化方程**

$$\partial_t u^\varepsilon + \partial_x f(u^\varepsilon) = \varepsilon \partial_x^2 u^\varepsilon \qquad (\varepsilon > 0 \text{，严禁 }\varepsilon < 0\text{！}) \tag{14.12}$$

**在粘性系数 $\varepsilon \downarrow 0$ 时的强极限（如 $L^1_{\text{loc}}$ 极限）而涌现出来的分布弱解 $u = \lim_{\varepsilon \downarrow 0} u^\varepsilon$，才是物理上唯一合法的真解！** 注意右端 $+\varepsilon \partial_x^2 u^\varepsilon\ (\varepsilon > 0)$ 在时间反演 $t \mapsto -t$ 下会变号成病态爆炸的逆向热方程（见第 6 章 §6.2），时间箭头由此被永久焊死！

下面我们分两步榨干消失粘性极限（14.12）留在无粘世界里的几何与分析遗产。

#### 第一步：放大镜下的微米激波层——粘性行波剖面判据（Viscous Shock Profile）

用尺度为 $\varepsilon$ 的显微镜聚焦于一道以速度 $s$ 匀速推进的孤立激波，寻找方程（14.12）连接远场左态 $u_-$ 与右态 $u_+\ (u_- \neq u_+)$ 的自相似行波解：
$$u^\varepsilon(x, t) = U(\xi), \qquad \xi := \frac{x - s t}{\varepsilon} \in (-\infty, +\infty), \qquad \lim_{\xi \to -\infty} U(\xi) = u_-, \quad \lim_{\xi \to +\infty} U(\xi) = u_+, \quad \lim_{\xi \to \pm\infty} U'(\xi) = 0.$$
代入式（14.12），注意 $\partial_t u^\varepsilon = -\frac{s}{\varepsilon}U'(\xi)$，$\partial_x f(u^\varepsilon) = \frac{1}{\varepsilon}\frac{d}{d\xi}f(U(\xi))$，$\varepsilon \partial_x^2 u^\varepsilon = \varepsilon \cdot \frac{1}{\varepsilon^2}U''(\xi) = \frac{1}{\varepsilon}U''(\xi)$。消去公因子 $\frac{1}{\varepsilon}$ 得常微分方程 $-s U' + \big(f(U)\big)' = U''$。从 $-\infty$ 积分至 $\xi$ 并利用左端渐近平坦边界条件 $U(-\infty) = u_-,\ U'(-\infty) = 0$，立即降为一阶自治动力系统：

$$U'(\xi) = f(U(\xi)) - f(u_-) - s\,\big(U(\xi) - u_-\big). \tag{14.13}$$

要使相直线 $\mathbb{R}$ 上存在一条从左平衡点 $u_-\ (\xi \to -\infty)$ 连续单调流向右平衡点 $u_+\ (\xi \to +\infty)$ 的**异宿轨道（Heteroclinic Orbit）**，必须且只需同时满足两条充要几何判据：
1. **右端亦为平衡点**：令 $\xi \to +\infty$，$0 = U'(+\infty) = f(u_+) - f(u_-) - s(u_+ - u_-)$，即 $s = \frac{f(u_+) - f(u_-)}{u_+ - u_-}$——Rankine–Hugoniot 公式在粘性层两端远场积分下自动重现！
2. **轨道区间内部无驻点且流向正确**：
   - 若 **$u_- > u_+$（下坡跃迁）**：当 $\xi$ 从 $-\infty$ 增至 $+\infty$ 时，$U(\xi)$ 必须从 $u_-$ 严格单调递减至 $u_+$，即在开区间 $u \in (u_+, u_-)$ 内必须处处有 $U' < 0 \iff f(u) < f(u_-) + s(u - u_-)$——**通量曲线 $y = f(u)$ 在 $(u_+, u_-)$ 内必须严格位于连接弦的下方**！
   - 若 **$u_- < u_+$（上坡跃迁）**：$U(\xi)$ 必须从 $u_-$ 严格单调递增至 $u_+$，即在开区间 $u \in (u_-, u_+)$ 内必须处处有 $U' > 0 \iff f(u) > f(u_-) + s(u - u_-)$——**通量曲线 $y = f(u)$ 在 $(u_-, u_+)$ 内必须严格位于连接弦的上方**！

拿无粘 Burgers 方程 $f(u) = \frac{1}{2}u^2$ 一试便知真伪：抛物线开口向上（严格凸 $f''(u) = 1 > 0$），在任意区间内图像永远严格位于弦的**下方**！
- 当 $u_- > u_+$ 时，式（14.13）化为 $U' = \frac{1}{2}(U - u_-)(U - u_+) < 0$，分离变量积分即得著名的 **Taylor 双曲正切粘性激波剖面**：
  $$u^\varepsilon(x, t) = \frac{u_- + u_+}{2} - \frac{u_- - u_+}{2}\tanh\left( \frac{(u_- - u_+)(x - st)}{4\varepsilon} \right) \xrightarrow{\varepsilon \downarrow 0} \begin{cases} u_-, & x < st, \\ u_+, & x > st, \end{cases} \tag{14.14}$$
  激波有效过渡层厚度为 $\delta_\varepsilon \sim \frac{4\varepsilon}{u_- - u_+}$（粘性越小、激波越强，过渡层越锋利！）；
- 反之，对于 §14.2.1 中的膨胀伪激波 $u_- = -1 < u_+ = +1\ (s = 0)$，式（14.13）变为 $U'(\xi) = \frac{1}{2}(U^2 - 1) < 0\ (\forall U \in (-1, 1))$——相流箭头竟然是**从 $+1$ 倒着流向 $-1$ 的**！根本不存在从 $-1$ 流向 $+1$ 的粘性过渡层，膨胀伪激波与无穷参数族 $\{u_\alpha\}$ 在分子粘性面前当场灰飞烟灭！

#### 第二步：无需解出显式粘性层的普适筛选器——凸熵与熵通量不等式

对于复杂的初值或一般的双曲方程组，我们不可能去逐一求解所有的局部行波 ODE。Lax 敏锐地发现：只需构造一族附加的凸函数（数学熵），跟踪它们在粘性消失极限下的**反常耗散残余**，就能直接在 $\varepsilon = 0$ 的弱解层面写下一条不含 $\varepsilon$ 的内蕴微分不等式！

**定义 14.2（凸熵—熵通量对，Entropy–Entropy Flux Pair）** 对于标量守恒律 $\partial_t u + \nabla\cdot\mathbf{f}(u) = 0$，若函数 $\eta \in C^2(\mathbb{R})$ 是凸函数（$\eta''(u) \ge 0$，若 $\eta''(u) > 0$ 则称严格凸），且向量函数 $\mathbf{q} = (q_1, \dots, q_n) \in C^1(\mathbb{R}; \mathbb{R}^n)$ 与 $\eta$ 满足一阶相容关系：

$$\mathbf{q}'(u) = \eta'(u)\,\mathbf{f}'(u), \qquad \forall u \in \mathbb{R}, \tag{14.15}$$

则称 $(\eta, \mathbf{q})$ 为该守恒律的一组**凸熵—熵通量对**。（在一维标量情形下，对任意凸函数 $\eta(u)$，直接积分 $q(u) := \int_{u_*}^u \eta'(\tau)f'(\tau)\,d\tau$ 总能无障碍地配出熵通量，故标量方程拥有**无穷多组独立凸熵**！注意符号惯例：偏微分方程数学文献中的凸函数 $\eta(u)$ 对应于物理学中的**自由能或负热力学熵 $-S$**，故物理熵增原理在数学上体现为凸熵 $\eta(u)$ 跨激波单调**耗散减少**！）

现在让我们见证消失粘性极限中的**反常耗散奇迹**。在粘性方程（14.12）$\partial_t u^\varepsilon + \partial_x f(u^\varepsilon) = \varepsilon \partial_x^2 u^\varepsilon$ 两侧同乘 $\eta'(u^\varepsilon)$。因为 $u^\varepsilon$ 对任意 $\varepsilon > 0$ 均是无穷阶光滑的经典抛物解（第 6 章 §6.2），链式法则完全合法：
- 左端利用式（14.15）合并为散度形式：$\eta'(u^\varepsilon)\partial_t u^\varepsilon + \eta'(u^\varepsilon)f'(u^\varepsilon)\partial_x u^\varepsilon = \partial_t \eta(u^\varepsilon) + \partial_x q(u^\varepsilon)$；
- 右端利用二阶求导恒等式 $\partial_x^2 \eta(u^\varepsilon) = \eta'(u^\varepsilon)\partial_x^2 u^\varepsilon + \eta''(u^\varepsilon)(\partial_x u^\varepsilon)^2$ 改写为：
  $$\partial_t \eta(u^\varepsilon) + \partial_x q(u^\varepsilon) = \varepsilon \partial_x^2 \eta(u^\varepsilon) - \varepsilon \eta''(u^\varepsilon)\big(\partial_x u^\varepsilon\big)^2. \tag{14.16}$$

审视式（14.16）右端的两项在 $\varepsilon \downarrow 0$ 时的迥异命运（假设 $\{u^\varepsilon\}$ 一致有界且在几乎处处及 $L^1_{\text{loc}}$ 中收敛于 $u$）：
1. 第一项 $\varepsilon \partial_x^2 \eta(u^\varepsilon)$：乘上任意非负光滑探针 $0 \le \varphi \in C_c^\infty(\mathbb{R}\times (0,\infty))$ 分部积分两次，变成 $\varepsilon \iint \eta(u^\varepsilon)\,\partial_x^2 \varphi\,dx\,dt$。因为 $\eta(u^\varepsilon)$ 一致有界而 $\partial_x^2 \varphi$ 固定光滑，当 $\varepsilon \downarrow 0$ 时它**精确趋于 $0$**！
2. 第二项 $-\varepsilon \eta''(u^\varepsilon)(\partial_x u^\varepsilon)^2$：由于 $\varepsilon > 0$ 且 $\eta'' \ge 0$，它**恒为非正数（$\le 0$）**！更令人震撼的是，把刚才算出的双曲正切激波剖面（14.14）代进去算一算：在宽度为 $O(\varepsilon)$ 的激波层内，$\partial_x u^\varepsilon \sim O(\varepsilon^{-1})$，故
   $$\int_{\mathbb{R}} \varepsilon \eta''(u^\varepsilon)(\partial_x u^\varepsilon)^2\,dx \;\asymp\; \varepsilon \cdot (\varepsilon^{-1})^2 \cdot \underbrace{\text{激波层宽度 } O(\varepsilon)}_{\text{三个 }\varepsilon\text{ 指数精确抵消！}} = O(1) > 0!$$
   哪怕分子粘性系数 $\varepsilon$ 缩小到 $10^{-100}$，激波会自动把自己压缩得更薄，使得粘性摩擦产热率丝毫不减，在 $\varepsilon \downarrow 0$ 极限下精准浓缩为支撑在激波曲线上的负奇异 Dirac 测度！（这一“粘性趋零而耗散永存”的深刻机制称为**反常耗散 Anomalous Dissipation**，它正是我们在第 20 章 §20.4 理解高雷诺数三维湍流 Kolmogorov 能量瀑布与 Onsager 猜想的一维精确缩影！）

因此，将式（14.16）乘以任意**非负**检验函数 $\varphi \in C_c^\infty(\mathbb{R}\times (0,\infty)),\ \varphi \ge 0$ 分部积分并令 $\varepsilon \downarrow 0$，丢弃非正耗散项后不等号方向锁定，导出无粘弱解必须服从的**分布凸熵不等式**：

$$\partial_t \eta(u) + \partial_x q(u) \le 0 \quad \text{于 }\mathcal{D}'\text{ 意义下，即 }\iint \big(\eta(u)\partial_t\varphi + q(u)\partial_x\varphi\big)\,dx\,dt \ge 0\ (\forall \varphi \ge 0). \tag{14.17}$$

![图 14.3：弱解非唯一性危机——膨胀伪激波 vs 物理稀疏波扇与微米粘性激波层剖面](./img/fig_14_3.png)

*图 14.3：弱解非唯一性危机与消失粘性熵筛选机制。(a) 膨胀伪激波虽满足质量守恒，但特征线背向逃离间断线，违背因果决定论；(b) 物理稀疏波扇通过连续特征线束平滑展开；(c) 压缩激波拥有唯一光滑粘性 $\tanh$ 过渡剖面，且当 $\varepsilon \downarrow 0$ 时粘性摩擦耗散率 $\varepsilon(\partial_x u^\varepsilon)^2$ 浓缩为总质量恒等于 $\frac{1}{12}|[u]|^3$ 的 Dirac 脉冲，铸就单向熵不等式 $\partial_t\eta + \partial_x q \le 0$。*

### 14.2.3 Lax 几何因果熵条件：特征线必须单向冲入激波湮灭

凸熵不等式（14.17）跨过一道光滑激波曲线 $x = s(t)$ 时给出了怎样的几何图像？完全仿照定理 14.1 的证明，将非负检验函数 $\varphi \ge 0$ 骑跨在 $x = s(t)$ 上分部积分，立即导出**跨激波熵跳跃不等式**：

$$-\dot{s}(t)\,\big(\eta(u_+) - \eta(u_-)\big) + \big(q(u_+) - q(u_-)\big) \le 0. \tag{14.18}$$

当通量函数 $f(u)$ 严格凸（如 Burgers 方程、交通流或凸声学波）时，下述定理将抽象的无穷族熵不等式、粘性剖面与时空特征线因果几何融合成了一块严丝合缝的水晶。

**定理 14.3（严格凸通量下的 Lax 几何熵等价定理）** 设通量函数 $f \in C^2(\mathbb{R})$ 严格凸，即处处有 $f''(u) > 0$。设分片光滑弱解 $u$ 沿曲线 $x = s(t)$ 发生非平凡跳跃（$u_- \neq u_+$，激波速度 $\dot{s} = \frac{f(u_+) - f(u_-)}{u_+ - u_-}$）。则以下四条陈述彼此完全等价：
1. 对**所有**凸熵—熵通量对 $(\eta, q)$ 均成立跨激波熵不等式（14.18）；
2. 存在**某一个**严格凸熵对 $(\eta_0, q_0)$（例如二次动能熵 $\eta_0(u) = \frac{1}{2}u^2$）成立熵不等式（14.18）；
3. 激波呈下坡压缩跃迁：**$u_- > u_+$**；
4. **Lax 特征因果熵条件（Lax Entropy Condition）**：左特征波速严格大于激波速度，激波速度严格大于右特征波速：
   $$f'(u_-) > \dot{s}(t) > f'(u_+). \tag{14.19}$$

此外，对任意严格凸熵 $\eta \in C^3$ 与 $f \in C^3$，跨弱激波（$|u_- - u_+|$ 较小）的单位时间熵耗散率满足**三阶立方渐近律**：

$$D_{\text{shock}}(u_-, u_+) := \big(q(u_+) - q(u_-)\big) - \dot{s}\,\big(\eta(u_+) - \eta(u_-)\big) = -\frac{1}{12} f''(u_-)\,\eta''(u_-)\,(u_- - u_+)^3 + O\big(|u_- - u_+|^4\big). \tag{14.20}$$

**证明** 先证 $3 \iff 4$：由 $f''(u) > 0$ 知 $f'(u)$ 严格单调递增，且对两端点 $u_- \neq u_+$，严格凸曲线的割线斜率 $\dot{s} = \frac{f(u_+) - f(u_-)}{u_+ - u_-}$ 必严格夹在两端点切线斜率 $f'(u_-)$ 与 $f'(u_+)$ 之间！因此，当 $u_- > u_+$ 时必有 $f'(u_-) > \dot{s} > f'(u_+)$；反之若 $u_- < u_+$ 则有 $f'(u_-) < \dot{s} < f'(u_+)$。故 $3 \iff 4$。

显然 $1 \implies 2$。下证 $3 \implies 1$ 及 $2 \implies 3$（并顺带证出三阶立方耗散公式 14.20）：固定 $u_-$，视右态 $v := u_+$ 为自变量，考察熵耗散函数
$$G(v) := \big(q(v) - q(u_-)\big) - \frac{f(v) - f(u_-)}{v - u_-}\big(\eta(v) - \eta(u_-)\big).$$
为避开分式求导的繁琐，转而考察乘积式或利用分部积分恒等式！注意到 $q(v) - q(u_-) = \int_{u_-}^v \eta'(\tau)f'(\tau)\,d\tau$，记割线速度 $S(v) := \frac{f(v) - f(u_-)}{v - u_-}$，则 $\int_{u_-}^v \big(f'(\tau) - S(v)\big)\,d\tau = f(v) - f(u_-) - S(v)(v - u_-) = 0$。于是我们可将 $G(v)$ 改写为绝妙的单重分部积分形式：
$$\begin{aligned}
G(v) &= \int_{u_-}^v \eta'(\tau)\,\big(f'(\tau) - S(v)\big)\,d\tau = \int_{u_-}^v \eta'(\tau)\,\frac{d}{d\tau}\Big[ f(\tau) - f(u_-) - S(v)(\tau - u_-) \Big]\,d\tau \\
&= \Big[ \eta'(\tau)\underbrace{\big(f(\tau) - f(u_-) - S(v)(\tau - u_-)\big)}_{=0 \text{ 于 }\tau = u_- \text{ 与 }\tau = v!} \Big]_{u_-}^v - \int_{u_-}^v \eta''(\tau)\,\Big( f(\tau) - f(u_-) - S(v)(\tau - u_-) \Big)\,d\tau \\
&= -\int_{u_-}^v \eta''(\tau)\,\Big( f(\tau) - f(u_-) - S(v)(\tau - u_-) \Big)\,d\tau! \tag{14.21}
\end{aligned}$$
请品味式（14.21）的几何透明性：因为 $f'' > 0$，对 $u_- \neq v$，弦偏差 $H(\tau) := f(\tau) - f(u_-) - S(v)(\tau - u_-)$ 在连接 $u_-$ 与 $v$ 的开区间内部**严格为负**（$H(\tau) < 0$）！
- 若 $u_- > v$（即 $u_- > u_+$，性质 3 成立），积分上限 $v$ 小于下限 $u_-$，翻转积分上下限添一个负号得：
  $$G(u_+) = +\int_{u_+}^{u_-} \underbrace{\eta''(\tau)}_{\ge 0} \cdot \underbrace{H(\tau)}_{< 0}\,d\tau \le 0,$$
  且只要 $\eta'' > 0$ 严格成立，必有 $G(u_+) < 0$！这同时证出了 $3 \implies 1$；反之若 $u_- < u_+$ 且取严格凸熵 $\eta_0$（$\eta_0'' > 0$），则 $G(u_+) = -\int_{u_-}^{u_+} \eta_0''(\tau) H(\tau)\,d\tau > 0$，违反式（14.18），故 $2 \implies 3$！
- 最后，当 $v \to u_-$ 时，二阶差商插值余项公式给出 $H(\tau) = \frac{1}{2}f''(u_-)(\tau - u_-)(\tau - v) + O(|u_- - v|^3)$。代入式（14.21）利用 Beta 积分 $\int_v^{u_-} (\tau - v)(u_- - \tau)\,d\tau = \frac{1}{6}(u_- - v)^3$，立得 $G(u_+) = -\frac{1}{12}f''(u_-)\eta''(u_-)(u_- - u_+)^3 + O(|u_- - u_+|^4)$，即式（14.20）！$\blacksquare$

> **【几何透视：Lax 特征因果锥与物理决定论】**
> 为什么不等式 $f'(u_-) > \dot{s}(t) > f'(u_+)$ 具有如此摄人心魄的几何美感？在时空平面 $(x, t)$（约定时间轴 $t$ 竖直向上，特征线方程 $\frac{dx}{dt} = f'(u)$，故速度越大相对于竖直轴越向右倾斜，斜率 $\frac{dt}{dx} = \frac{1}{f'(u)}$ 越平缓）中考察激波轨迹 $x = s(t)$ 两侧的特征直线：
> - 激波左侧的特征波跑得比激波更快（$f'(u_-) > \dot{s}$），随着时间向前推移，它们从后方一路狂奔**追上并一头撞入激波曲线**；
> - 激波右侧的特征波跑得比激波更慢（$f'(u_+) < \dot{s}$），随着时间向前推移，它们被迎面扑来的激波**追上并吞噬进激波曲线**！
>
> 换言之，在满足 Lax 熵条件的物理激波两侧，**特征线随着正向时间的流逝是双向单向“冲入（Impaling）”激波线并在此湮灭的**！顺着任何一条特征线向过去回溯（$t \downarrow 0$），每一根特征线都能确定无疑地追溯回初始轴 $t = 0$ 上的已知初值点——过去完全决定了未来，而在激波碰撞处，多余的初值信息随着微观熵增永久湮灭。反观膨胀伪激波（$f'(u_-) < \dot{s} < f'(u_+)$），特征线随着时间增长竟然**背靠背地从激波线上凭空向外发射**，向过去回溯时全部卡死在激波线上，与初始时刻 $t = 0$ 断绝了一切因果联系！Lax 熵条件本质上就是**双曲偏微分方程的因果决定论铁律**。
>
> 顺带留意式（14.20）的深远物理推论：跨激波的熵增不是与激波跳跃强度 $|[u]|$ 成正比，而是与跳跃强度的**三次方 $|[u]|^3$** 成正比！这就是为什么日常说话的声波乃至弱超音速波（$|[u]| \sim 10^{-3}$）跨过弱激波时熵增小至 $10^{-9}$ 量级，在工程气动设计中几乎可视作等熵流！

### 14.2.4 Kružkov 绝对值熵簇与 $L^1$ 收缩唯一性定理

定理 14.3 虽然精妙，但仍有两个局限：（1）它假定弱解是“分片光滑、仅含孤立激波曲线”的，而任意粗糙有界初值 $u_0 \in L^\infty(\mathbb{R}^n)$（如可测振荡函数或高维复杂波前）激发的弱解可能在稠密点集上产生无穷多道微弱间断；（2）它假定了 $n=1$ 且 $f'' > 0$。如何在任意空间维数 $n \ge 1$、任意非凸通量 $\mathbf{f} \in C^1(\mathbb{R}; \mathbb{R}^n)$ 及纯 $L^\infty$ 函数框架下一劳永逸地锁死全局存在唯一性？

1970 年，苏联数学家 Stanislav Kružkov 完成了这一不朽壮举。他的几何洞察简洁如手术刀：任意光滑凸函数 $\eta(u)$ 在有限区间上都可以表示为线性项加上非负权重积分 $\int |u - k|\,\eta''(k)\,dk$——也就是说，带折角的单参数**绝对值帐篷函数族 $\eta_k(u) = |u - k|\ (k \in \mathbb{R})$** 是张成整个凸函数锥的**极值生成元（Extreme Rays）**！用磨光核将 $|u - k|$ 光滑化代入式（14.15），其导数趋向符号函数 $\operatorname{sgn}(u - k)$，对应的熵通量恰为 $\mathbf{q}_k(u) = \operatorname{sgn}(u - k)\big(\mathbf{f}(u) - \mathbf{f}(k)\big)$（验证：当 $u > k$ 时导数为 $+\mathbf{f}'(u)$，当 $u < k$ 时导数为 $-\mathbf{f}'(u)$，在折角 $u = k$ 处两侧极限均为 $\mathbf{0}$，连续无跳变！）。

**定义 14.3（Kružkov 熵解，1970）** 设 $u_0 \in L^\infty(\mathbb{R}^n)$，$\mathbf{f} \in C^1(\mathbb{R}; \mathbb{R}^n)$。称有界可测函数 $u \in L^\infty(\mathbb{R}^n \times (0, \infty))$ 为高维标量守恒律 Cauchy 问题（14.3）的 **Kružkov 熵解**，如果对**任意实常数高度 $k \in \mathbb{R}$** 及**任意非负光滑检验函数** $0 \le \varphi \in C_c^\infty(\mathbb{R}^n \times [0, \infty))$，均成立积分熵不等式：

$$\int_0^\infty \int_{\mathbb{R}^n} \Big( |u(x,t) - k|\,\partial_t \varphi(x,t) + \operatorname{sgn}\big(u(x,t) - k\big)\big(\mathbf{f}(u(x,t)) - \mathbf{f}(k)\big)\cdot\nabla\varphi(x,t) \Big)\,dx\,dt + \int_{\mathbb{R}^n} |u_0(x) - k|\,\varphi(x,0)\,dx \ge 0, \tag{14.22}$$

其中规定 $\operatorname{sgn}(0) = 0$。

> **注记**：定义 14.3 竟然已经自动包含了分布弱解定义 14.1！事实上，令 $M := \|u\|_{L^\infty} + \|u_0\|_{L^\infty}$。先取常数 $k > M$，则处处有 $u - k < 0$，式（14.22）化为 $\iint \big((k - u)\partial_t\varphi - (\mathbf{f}(u) - \mathbf{f}(k))\cdot\nabla\varphi\big) + \int (k - u_0)\varphi(\cdot,0) \ge 0$；注意对常数项有 $\iint k\partial_t\varphi + \int k\varphi(\cdot,0) = 0$ 及 $\iint \mathbf{f}(k)\cdot\nabla\varphi = 0$，故得 $-\big(\text{弱解积分}\big) \ge 0$。再取常数 $k < -M$，处处有 $u - k > 0$，同理即得 $+\big(\text{弱解积分}\big) \ge 0$！正反夹逼对一切 $\varphi \ge 0$ 得等号，再把一般检验函数拆成正负部磨光即还原定义（14.4）！

下面我们给出现代非线性偏微分方程史上最著名的里程碑之一及其完全透明的几何证明。

**定理 14.4（Kružkov 截头因果锥 $L^1$ 收缩稳定性与全局唯一性定理）** 设 $\mathbf{f} \in C^1(\mathbb{R}; \mathbb{R}^n)$，且设 $u, v \in L^\infty(\mathbb{R}^n \times (0, T)) \cap C\big([0, T]; L^1_{\text{loc}}(\mathbb{R}^n)\big)$ 分别是对应于初值 $u_0, v_0 \in L^\infty(\mathbb{R}^n)$ 的 Kružkov 熵解（内部满足式 14.22 且在 $t \downarrow 0$ 时按 $L^1_{\text{loc}}$ 强收敛于初值）。记振幅上界 $M := \max\big(\|u\|_{L^\infty}, \|v\|_{L^\infty}\big)$，最大特征传播速率

$$L := \sup_{|\tau| \le M} |\mathbf{f}'(\tau)| < +\infty.$$

则对任意半径 $R > 0$ 及任意时刻 $t \in [0, T]$，在向过去张开的截头因果锥上恒有局部 $L^1$ 稳定界：

$$\int_{|x| \le R} |u(x,t) - v(x,t)|\,dx \le \int_{|x| \le R + L t} |u_0(x) - v_0(x)|\,dx. \tag{14.23}$$

特别地：
1. **唯一性与有限传播速度**：若 $u_0 = v_0$ 于球 $\{|x| \le R + Lt\}$ 上几乎处处成立，则 $u(\cdot, t) = v(\cdot, t)$ 于内球 $\{|x| \le R\}$ 上几乎处处成立；若全域 $u_0 = v_0$，则全域唯一 $u \equiv v$；
2. **全局 $L^1$ 收缩半群**：若 $u_0 - v_0 \in L^1(\mathbb{R}^n)$，令 $R \to +\infty$ 即得 $\|u(\cdot, t) - v(\cdot, t)\|_{L^1(\mathbb{R}^n)} \le \|u_0 - v_0\|_{L^1(\mathbb{R}^n)}$；
3. **保序比较原理与 $L^\infty$ 极值原理**：对截断熵 $(u - k)_+ = \frac{1}{2}\big(|u - k| + (u - k)\big)$ 同理可得 $\int_{|x|\le R} \big(u(x,t) - v(x,t)\big)_+\,dx \le \int_{|x|\le R+Lt} (u_0 - v_0)_+\,dx$，故 $u_0 \le v_0 \implies u \le v$，且 $\|u(\cdot, t)\|_{L^\infty} \le \|u_0\|_{L^\infty}$。

**【证明几何策略：双倍变量法的神来之笔与因果光锥截体】**
如果 $u$ 与 $v$ 都是光滑解，我们只需直接计算 $\partial_t |u - v| + \nabla\cdot\big[\operatorname{sgn}(u - v)(\mathbf{f}(u) - \mathbf{f}(v))\big] \le 0$ 并在第 7 章 §7.4 的平顶向后光锥截体 $\{ (x,\tau) : 0 \le \tau \le t,\ |x| \le R + L(t - \tau) \}$ 上积分即告完工！但现在的致命障碍是：**$u(x,t)$ 与 $v(x,t)$ 全都是含间断的 $L^\infty$ 函数**——在定义（14.22）中，$k$ 只能是常数，绝不允许直接把剧烈跳变的 $v(x,t)$ 塞进 $k$ 的位置（否则链式求导完全崩溃）！

Kružkov 发明的**双倍变量法（Doubling of Variables）**堪称二十世纪偏微分方程分析最伟大的技巧之一（它将在下一章第 15 章 §15.3 被 Crandall 与 Lions 移植为粘性解耦合弹簧罚函数！）：
- 把 $u$ 放在第一个独立时空副本 $(x, t) \in \mathbb{R}^n \times (0, T)$ 中，此时第二个时空副本 $(y, s) \in \mathbb{R}^n \times (0, T)$ 中的点值 **$k = v(y, s)$ 对 $(x, t)$ 而言是如假包换的常数**！故 $u(x,t)$ 对 $k = v(y,s)$ 合法满足 $(x,t)$-熵不等式；
- 对称地，固定 $(x,t)$，点值 **$k' = u(x, t)$ 对 $(y, s)$ 而言也是常数**！故 $v(y,s)$ 对 $k' = u(x,t)$ 合法满足 $(y,s)$-熵不等式；
- 用一根连接两个副本的窄带光滑磨光弹簧核 $\psi_\delta\left(\frac{x - y}{2}, \frac{t - s}{2}\right)$ 乘上宏观光锥截断函数 $\phi\left(\frac{x + y}{2}, \frac{t + s}{2}\right)$ 作为联合测试函数，把两条不等式直接相加！因为弹簧核关于差变量 $(x - y, t - s)$ 依赖，算子 $(\partial_t + \partial_s)$ 与 $(\nabla_x + \nabla_y)$ 作用在弹簧核 $\psi_\delta$ 上**恒等于零**！那些当 $\delta \downarrow 0$ 时原本会按 $\delta^{-1}$ 爆炸的奇异导数项在对称相加的瞬间灰飞烟灭，全部导数稳稳落回平滑的宏观光锥函数 $\phi$ 身上！

**证明** **第一步（双倍时空耦合与弹簧导数精确相消）**：任取宏观非负光滑检验函数 $0 \le \phi(\bar{x}, \bar{t}) \in C_c^\infty\big(\mathbb{R}^n \times (0, T)\big)$（暂先避开初值平面 $\bar{t}=0$）。取标准一维非负偶对称磨光核 $\rho_1 \in C_c^\infty((-1, 1)),\ \rho_1 \ge 0,\ \int_{\mathbb{R}}\rho_1 = 1$，令空间磨光核 $\rho_\delta(z) := \delta^{-n}\prod_{i=1}^n \rho_1(z_i / \delta)$，时间磨光核 $\theta_\delta(\tau) := \delta^{-1}\rho_1(\tau / \delta)$。对充分小的 $\delta > 0$，定义双倍时空检验函数：
$$\Phi_\delta(x, t, y, s) := \phi\left(\frac{x + y}{2}, \frac{t + s}{2}\right) \rho_\delta\left(\frac{x - y}{2}\right) \theta_\delta\left(\frac{t - s}{2}\right) \ge 0.$$
当 $\delta$ 充分小时，对任意固定的 $(y,s)$，$(x,t) \mapsto \Phi_\delta(x,t,y,s)$ 属于 $C_c^\infty(\mathbb{R}^n \times (0, T))$。
1. 在 $u(x,t)$ 的内部熵不等式（14.22）中取常数 $k = v(y,s)$、检验函数 $(x,t) \mapsto \Phi_\delta(x,t,y,s)$，再对 $(y,s) \in \mathbb{R}^n \times (0, T)$ 积分；
2. 在 $v(y,s)$ 的内部熵不等式（14.22）中取常数 $k' = u(x,t)$、检验函数 $(y,s) \mapsto \Phi_\delta(x,t,y,s)$，再对 $(x,t) \in \mathbb{R}^n \times (0, T)$ 积分。

注意熵对核心对称恒等式：$|v - u| = |u - v|$，且
$$\operatorname{sgn}(v - u)\big(\mathbf{f}(v) - \mathbf{f}(u)\big) = \big(-\operatorname{sgn}(u - v)\big)\big(-(\mathbf{f}(u) - \mathbf{f}(v))\big) = \operatorname{sgn}(u - v)\big(\mathbf{f}(u) - \mathbf{f}(v)\big) =: \mathbf{Q}(u, v)!$$
将上述两条四重积分不等式直接相加，利用 Fubini 定理合并被积项：
$$\iiiint_{(\mathbb{R}^n \times (0,T))^2} \Big\{ |u(x,t) - v(y,s)|\,(\partial_t + \partial_s)\Phi_\delta + \mathbf{Q}\big(u(x,t), v(y,s)\big) \cdot (\nabla_x + \nabla_y)\Phi_\delta \Big\}\,dx\,dt\,dy\,ds \ge 0. \tag{14.24}$$
见证奇迹的时刻到了——直接计算和导数算子 $(\partial_t + \partial_s)$ 与 $(\nabla_x + \nabla_y)$ 对乘积 $\Phi_\delta$ 的作用：因为 $(\partial_t + \partial_s)\left(\frac{t - s}{2}\right) = \frac{1}{2} - \frac{1}{2} = 0$，$(\nabla_x + \nabla_y)\left(\frac{x - y}{2}\right) = \mathbf{0}$，而 $(\partial_t + \partial_s)\left(\frac{t + s}{2}\right) = 1$，$(\nabla_x + \nabla_y)\left(\frac{x + y}{2}\right) = I_n$，所有落在尖锐核 $\rho_\delta, \theta_\delta$ 上的导数**精确为零**！即：
$$(\partial_t + \partial_s)\Phi_\delta = (\partial_{\bar{t}}\phi)\left(\frac{x+y}{2}, \frac{t+s}{2}\right) \rho_\delta\,\theta_\delta, \qquad (\nabla_x + \nabla_y)\Phi_\delta = (\nabla_{\bar{x}}\phi)\left(\frac{x+y}{2}, \frac{t+s}{2}\right) \rho_\delta\,\theta_\delta!$$

**第二步（令弹簧宽度 $\delta \downarrow 0$ 坍缩回对角时空流形）**：在式（14.24）中作变量替换 $\bar{x} = \frac{x+y}{2},\ z = \frac{x-y}{2},\ \bar{t} = \frac{t+s}{2},\ \tau = \frac{t-s}{2}$（雅可比行列式绝对值为 $2^{n+1}$，不影响不等号 $\ge 0$）。注意三角不等式与 $\mathbf{f}$ 的 Lipschitz 连续性给出 $|\mathbf{Q}(u, w_1) - \mathbf{Q}(u, w_2)| \le L |w_1 - w_2|$（因为对固定 $u$，$w \mapsto \operatorname{sgn}(u-w)(\mathbf{f}(u)-\mathbf{f}(w))$ 连续且分段导数模不超过 $L$！）。故被积函数关于 $u(x,t)$ 与 $v(y,s)$ 满足全局 $L^1$ 连续性估计，由 Lebesgue 微分定理（局部 $L^1$ 平均平移连续性 $\iint |v(\bar{x}-z, \bar{t}-\tau) - v(\bar{x}, \bar{t})|\rho_\delta(z)\theta_\delta(\tau)\,dz\,d\tau \to 0$），令 $\delta \downarrow 0$ 立即在单重时空上收获无比简洁的**差值 Kato 不等式**：

$$\int_0^T \int_{\mathbb{R}^n} \Big( |u(x,t) - v(x,t)|\,\partial_t \phi(x,t) + \mathbf{Q}\big(u(x,t), v(x,t)\big)\cdot\nabla\phi(x,t) \Big)\,dx\,dt \ge 0, \qquad \forall 0 \le \phi \in C_c^\infty(\mathbb{R}^n \times (0,T)). \tag{14.25}$$

**第三步（向后因果光锥截体积分锁死传播界）**：固定目标时刻 $t_1 \in (0, T)$ 与极小正时刻 $t_0 \in (0, t_1)$。仿照第 7 章 §7.4 的光锥截体能量法，取单调递减的光滑近似阶跃函数 $\chi_\epsilon(r) \in C^\infty(\mathbb{R})$，使得 $\chi_\epsilon(r) = 1\ (r \le 0)$，$\chi_\epsilon(r) = 0\ (r \ge \epsilon)$，且 $\chi_\epsilon'(r) \le 0$；再取时间区间 $[t_0, t_1]$ 的光滑门窗指示函数 $\alpha_\epsilon(t) \in C_c^\infty((0, T))$ 逼近 $\mathbf{1}_{[t_0, t_1]}(t)$（在 $t_0$ 附近上升 $\alpha_\epsilon' \ge 0$，在 $t_1$ 附近下降 $\alpha_\epsilon' \le 0$）。代入平滑光锥检验函数：
$$\phi_\epsilon(x, t) := \alpha_\epsilon(t)\,\chi_\epsilon\big( |x| - R - L(t_1 - t) \big) \ge 0.$$
在区间 $(t_0, t_1)$ 内部（$\alpha_\epsilon(t) = 1$），计算斜锥侧面上的两项之和（注意 $\chi_\epsilon' \le 0$，且在 $|u|, |v| \le M$ 时中值定理保证 $|\mathbf{Q}(u,v)| = |\mathbf{f}(u) - \mathbf{f}(v)| \le L |u - v|$！）：
$$\begin{aligned}
|u - v|\,\partial_t \chi_\epsilon + \mathbf{Q}(u, v)\cdot\nabla\chi_\epsilon &= \chi_\epsilon'\big(|x| - R - L(t_1 - t)\big)\,\left[ L\,|u - v| + \mathbf{Q}(u,v)\cdot\frac{x}{|x|} \right] \\
&\le \underbrace{\chi_\epsilon'}_{\le 0}\,\big( \underbrace{L|u - v| - |\mathbf{Q}(u,v)|}_{\ge 0} \big) \le 0!
\end{aligned}$$
斜锥侧面通量被最大特征速度 $L$ **压成非正数**！丢弃这一非正侧面项，将 $\phi_\epsilon$ 代入式（14.25），再由 $u, v \in C([0,T]; L^1_{\text{loc}})$ 依次令 $\epsilon \downarrow 0$ 与 $t_0 \downarrow 0$，顶盖 $t = t_1$（负冲激 $-\delta(t - t_1)$）与底盘 $t = 0$（正冲激 $+\delta(t)$）精确分离为：
$$-\int_{|x| \le R} |u(x, t_1) - v(x, t_1)|\,dx + \int_{|x| \le R + L t_1} |u_0(x) - v_0(x)|\,dx \ge 0,$$
移项即证毕核心不等式（14.23）！$\blacksquare$

![图 14.4：Lax 特征因果熵锥对比与 Kružkov 双倍变量截头光锥压缩几何](./img/fig_14_4.png)

*图 14.4：双曲标量守恒律的因果决定论与 $L^1$ 收缩几何。(a) Lax 熵条件要求左右两侧特征线随时间正向双双冲入激波轨迹消亡；(b) Kružkov 定理通过双倍变量弹簧核 $\rho_\delta(\frac{x-y}{2})\theta_\delta(\frac{t-s}{2})$ 消去间断求导奇性，并在斜率为最大波速 $L$ 的截头因果光锥上锁死局部 $L^1$ 收缩界（14.23）。*

---

## 14.3 标量非凸守恒律凸包几何与大时间 N-波衰变普适律

### 14.3.1 物理现场：水驱采油多孔渗流 Buckley–Leverett 方程与非凸拐点奇观

在 §14.2 的无粘 Burgers 方程与经典交通流模型中，通量函数 $f(u)$ 的二阶导数 $f''(u)$ 始终保持固定符号（严格凸或严格凹）。这使得任意阶跃初值的黎曼问题呈现出极其单纯的“非黑即白”二元分化：要么特征线全部相撞凝结成**单一纯激波**，要么特征线全部张开铺展成**单一连续稀疏波扇**。

然而，一旦走进真实的多相流体工程与材料力学世界，通量曲线往往带有**凹凸变号的拐点（Inflection Points，$f''(u_{\text{infl}}) = 0$）**，一种前所未见的奇异波结构随即破土而出！

最著名的工程原型源自石油工业中的**二次水驱采油（Waterflooding Oil Recovery）**。当地下砂岩储层中的天然地层压力衰竭后，工程师通过注水井以恒定总达西体积通量 $v_T > 0$ 向含油多孔岩石强行泵入高压水，驱赶孔隙中的原油流向采油井。设岩石孔隙度为常数 $\phi \in (0, 1)$，记 $u(x, t) \in [0, 1]$ 为孔隙空间中**水相的体积饱和度（Water Saturation）**，则油相体积饱和度为 $1 - u(x, t)$。忽略毛细管压力与重力分异，根据多相渗流达西定律（Darcy's Law），水相与油相各自的体积流速分别为 $v_w = -\frac{K k_{rw}(u)}{\mu_w}\partial_x p$ 与 $v_o = -\frac{K k_{ro}(u)}{\mu_o}\partial_x p$，其中 $\mu_w, \mu_o$ 为水、油动力粘度，$k_{rw}(u), k_{ro}(u)$ 为无量纲相对渗透率。

微观孔隙几何带来了一项强烈的非线性阻碍效应：当含水饱和度 $u$ 很低时，水滴被孤立困在狭窄孔喉中难以连通流动，故 $k_{rw}(u) \approx u^2$ 在 $u \downarrow 0$ 时以零斜率起步；同理当含水接近饱和（$u \uparrow 1$）时，残余油珠也被水膜包裹卡死，$k_{ro}(u) \approx (1 - u)^2$ 在 $u \uparrow 1$ 时亦以零斜率归零！联立不可压缩总流量守恒 $v_w + v_o = v_T$ 消去未知压强梯度 $-\partial_x p$，并将时间无量纲化为 $\tilde{t} = \frac{v_T}{\phi}t$（以下仍简记为 $t$），水相质量守恒律 $\phi\partial_t u + \partial_x v_w = 0$ 便化为石油工程奠基性的 **Buckley–Leverett 方程（1942）**：

$$\partial_t u + \partial_x f_{\text{BL}}(u) = 0, \qquad f_{\text{BL}}(u) := \frac{u^2}{u^2 + \mu_{\text{rel}}(1 - u)^2}, \quad u \in [0, 1], \tag{14.26}$$

其中无量纲参数 $\mu_{\text{rel}} := \frac{\mu_w}{\mu_o} > 0$ 是水油粘度比（由于地下稠油粘度通常高于水，典型值取 $\mu_{\text{rel}} \in [0.2, 0.5]$）。

审视分流函数 $y = f_{\text{BL}}(u)$ 在 $[0, 1]$ 上的几何形状：它在两端满足 $f_{\text{BL}}(0) = 0,\ f_{\text{BL}}(1) = 1$ 且水平相切 $f_{\text{BL}}'(0) = f_{\text{BL}}'(1) = 0$！因此曲线呈典型的**“S”形非凸图像**——在低含水区开口向上（$f_{\text{BL}}''(u) > 0$），跨过中间唯一拐点 $u_{\text{infl}}$ 后翻转为开口向下（$f_{\text{BL}}''(u) < 0$）。

现在考虑注水驱油黎曼问题：初始时刻储层充满纯油（$u_+ = 0,\ x > 0$），从 $x = 0$ 处注入纯水（$u_- = 1,\ x < 0$）。如果我们套用凸守恒律的老经验，立即陷入两难绝境：
- **尝试纯稀疏波？** 特征速度 $f_{\text{BL}}'(u)$ 在 $u=0$ 与 $u=1$ 两端均为 $0$，在中间拐点处取极大值！特征线绘制出的剖面在空间中向后回折成荒谬的**三值耳朵曲线**；
- **尝试从 $u_- = 1$ 直接跳到 $u_+ = 0$ 的单一纯激波？** 连接 $(0,0)$ 与 $(1,1)$ 的割线斜率为 $\dot{s} = 1$，但在高含水区曲线 $f_{\text{BL}}(u)$ 高高隆起于割线 $y = u$ 的**上方**，根据 §14.2.2 的粘性行波判据，从 $1$ 直接跳到 $0$ 根本不存在粘性过渡层，严重违背热力学熵增！

大自然究竟如何在纯水与纯油之间铺设驱替前锋？

### 14.3.2 Oleinik 弦熵条件与橡皮筋上下凸包几何：一图秒解任意标量黎曼问题

为了破解任意非凸通量 $f \in C^1(\mathbb{R})$ 的间断筛选与黎曼问题，我们先从 Kružkov 绝对值熵不等式（14.22）直接提取出跨任意间断 $(u_-, u_+)$ 的充要弦斜率判据。

**定理 14.5（Oleinik 弦熵条件与凸包/凹包黎曼精确解构造定理）** 设通量 $f \in C^1(\mathbb{R})$（允许含任意多个凹凸拐点）。
1. **（Oleinik 弦条件，1959）** 分片光滑弱解沿曲线 $x = s(t)$ 从左态 $u_-$ 跳跃至右态 $u_+\ (u_- \neq u_+)$ 满足全部 Kružkov 熵不等式（14.22），**当且仅当**对介于 $u_-$ 与 $u_+$ 之间的一切中间状态 $u$，连接左态与中间态的割线斜率恒不小于连接左态与右态的激波割线斜率：
   $$\frac{f(u) - f(u_-)}{u - u_-} \ge \dot{s}(t) = \frac{f(u_+) - f(u_-)}{u_+ - u_-}, \qquad \forall u \in \big(\min(u_-, u_+),\, \max(u_-, u_+)\big). \tag{14.27}$$
   其通量图像几何意义极其直观：
   - 当 **$u_- < u_+$（上坡阶跃）**时，$u - u_- > 0$，式（14.27）等价于 $f(u) \ge f(u_-) + \dot{s}(u - u_-)$——**通量曲线 $y = f(u)$ 在 $[u_-, u_+]$ 上必须处处位于连接弦之上（或重合）**；
   - 当 **$u_- > u_+$（下坡阶跃）**时，$u - u_- < 0$，乘负数翻转不等号知式（14.27）等价于 $f(u) \le f(u_-) + \dot{s}(u - u_-)$——**通量曲线 $y = f(u)$ 在 $[u_+, u_-]$ 上必须处处位于连接弦之下（或重合）**！
2. **（橡皮筋凸包/凹包黎曼求解器）** 给定任意黎曼初值 $u_0(x) = u_-\ (x < 0),\ u_0(x) = u_+\ (x > 0)$，定义单参数包络函数 $F_{\text{env}}$ 如下：
   - 若 **$u_- < u_+$**：取 $f$ 在闭区间 $[u_-, u_+]$ 上的**下凸包（Lower Convex Envelope）**
     $$f_{\smile}(u) := \sup\big\{ g(u) : g \text{ 为 } [u_-, u_+] \text{ 上的凸函数且 } g \le f \big\} \quad (\text{想象从图像下方绷紧一根橡皮筋！});$$
   - 若 **$u_- > u_+$**：取 $f$ 在闭区间 $[u_+, u_-]$ 上的**上凹包（Upper Concave Envelope）**
     $$f_{\frown}(u) := \inf\big\{ h(u) : h \text{ 为 } [u_+, u_-] \text{ 上的凹函数且 } h \ge f \big\} \quad (\text{想象从图像上方绷紧一根橡皮筋！}).$$
   记 $F_{\text{env}}$ 为上述对应包络（已知 $f \in C^1$ 时 $F_{\text{env}} \in C^{1,1}$，其导数 $F_{\text{env}}'(u)$ 在左态 $u_-$ 到右态 $u_+$ 的遍历方向上单调非减！），则全局唯一的自相似 Kružkov 熵解 $u(x, t) = W(x / t)$ 由单调斜率映射 $x / t = F_{\text{env}}'(u)$ 唯一确定：
   - 在橡皮筋紧贴原曲线 $F_{\text{env}}(u) = f(u)$ 的弯曲段上，输出**连续稀疏波扇** $\frac{x}{t} = f'(u)$；
   - 在橡皮筋悬空架桥越过波谷或波峰的**直线弦段 $[u_1, u_2]$** 上，$F_{\text{env}}'(u) \equiv \frac{f(u_2) - f(u_1)}{u_2 - u_1} =: s_{12}$ 为常数，输出一道位于 $x = s_{12} t$ 的**合法激波**；若直线弦段在一端与原曲线光滑相切（$s_{12} = f'(u_1)$ 或 $f'(u_2)$），该激波与相邻稀疏波无缝贴合，形成非凸守恒律独有的**复合波（Compound Wave / 接触激波）**！

**证明** （1）由 §14.2.3 跨间断熵跳跃不等式（14.18），Kružkov 熵簇 $\eta_k(u) = |u - k|,\ q_k(u) = \operatorname{sgn}(u - k)(f(u) - f(k))$ 要求对一切 $k \in \mathbb{R}$ 成立：
$$\operatorname{sgn}(u_+ - k)\big(f(u_+) - f(k)\big) - \operatorname{sgn}(u_- - k)\big(f(u_-) - f(k)\big) \le \dot{s}\,\big(|u_+ - k| - |u_- - k|\big).$$
当 $k$ 落在区间 $[\min(u_-, u_+), \max(u_-, u_+)]$ 外部时，$\operatorname{sgn}(u_+ - k) = \operatorname{sgn}(u_- - k) = \pm 1$，上式退化为 $\pm\big([f(u)] - \dot{s}[u]\big) \le 0$，即已成立的 Rankine–Hugoniot 等式。唯独当中间值 $k$ 严格介于 $u_-$ 与 $u_+$ 之间时：
- 若 $u_- < k < u_+$，则 $\operatorname{sgn}(u_+ - k) = +1,\ \operatorname{sgn}(u_- - k) = -1$，且 $|u_+ - k| - |u_- - k| = (u_+ - k) - (k - u_-) = u_+ + u_- - 2k$，故上式精准化为：
  $$f(u_+) + f(u_-) - 2f(k) \le \dot{s}\,(u_+ + u_- - 2k).$$
  利用 Rankine–Hugoniot 关系 $f(u_+) = f(u_-) + \dot{s}(u_+ - u_-)$ 代入左端消去 $f(u_+)$，立即得到
  $$2f(u_-) + \dot{s}(u_+ - u_-) - 2f(k) \le \dot{s}(u_+ + u_- - 2k) \iff -2\big(f(k) - f(u_-)\big) \le -2\dot{s}(k - u_-),$$
  两边同除以 $-2(k - u_-) < 0$，分毫不差得出 $\frac{f(k) - f(u_-)}{k - u_-} \ge \dot{s}$！
- 若 $u_+ < k < u_-$，同理 $\operatorname{sgn}(u_+ - k) = -1,\ \operatorname{sgn}(u_- - k) = +1$，右端 $|u_+ - k| - |u_- - k| = (k - u_+) - (u_- - k) = 2k - u_+ - u_-$，整理得 $2\big(f(k) - f(u_-)\big) \le 2\dot{s}(k - u_-)$；此时因 $k - u_- < 0$，同除以正数 $2$ 再除以负数 $(k - u_-)$ 翻转不等号，**依然得出完全相同的式（14.27）**！

（2）以 $u_- > u_+$（上凹包 $f_\frown$）为例（下凸包完全对称）。因 $f \in C^1([u_+, u_-])$，其上凹包 $f_\frown$ 连续可微且导数 $f_\frown'(u)$ 随着 $u$ 从 $u_-$ 递减至 $u_+$ 而单调递增（因 $f_\frown'' \le 0$）。在贴合集 $\{u : f_\frown(u) = f(u)\}$ 内部，$\xi = x/t = f'(u)$ 解出光滑稀疏波；在脱离集 $\{u : f_\frown(u) > f(u)\}$ 的每个连通开区间 $(a, b) \subset (u_+, u_-)$ 上，$f_\frown$ 必为连接 $(a, f(a))$ 与 $(b, f(b))$ 的直线弦，且在 $(a, b)$ 内处处有 $f(u) < f_\frown(u)$，由结论 1 知从左态 $b$ 跳至右态 $a$（注意 $b > a$ 沿 $u_- \to u_+$ 递减序排列！）精确满足 Oleinik 弦条件（14.27）！又因为不同弦段与贴合段上的速度 $\xi = f_\frown'(u)$ 按自左向右空间顺序严格非减排列，所有基本波互不追撞，拼接出全局唯一的 Kružkov 熵解。$\blacksquare$

现在用**定理 14.5 的上凹包橡皮筋法则（石油工程中亦称 Welge 切线构造法）**回头看 §14.3.1 的 Buckley–Leverett 水驱油问题（$u_- = 1 > u_+ = 0$）：
从上方用一根紧绷的橡皮筋罩住 $[0, 1]$ 上的“S”形曲线 $y = f_{\text{BL}}(u)$：
1. 从右态原点 $(0, 0)$ 出发，橡皮筋拉出一条斜率最大的**上切线**，在某个临界前缘含水饱和度 $u_* \in (0, 1)$ 处与曲线 $y = f_{\text{BL}}(u)$ 从上方光滑相切：
   $$f_{\text{BL}}'(u_*) = \frac{f_{\text{BL}}(u_*) - f_{\text{BL}}(0)}{u_* - 0} = \frac{f_{\text{BL}}(u_*)}{u_*} =: s_*; \tag{14.28}$$
2. 越过切点 $u_*$ 后，在区间 $[u_*, 1]$ 上曲线本身开口向下（$f_{\text{BL}}'' < 0$），橡皮筋严丝合缝紧贴曲线直至左态 $(1, 1)$！

让我们将式（14.26）代入切点方程（14.28），欣赏一段令人愉悦的精确代数化简：
$$f_{\text{BL}}'(u_*) = \frac{2\mu_{\text{rel}} u_*(1 - u_*)}{\big[u_*^2 + \mu_{\text{rel}}(1 - u_*)^2\big]^2} = \frac{u_*}{u_*^2 + \mu_{\text{rel}}(1 - u_*)^2} \implies 2\mu_{\text{rel}}(1 - u_*) = u_*^2 + \mu_{\text{rel}}(1 - u_*)^2.$$
展开右端 $u_*^2 + \mu_{\text{rel}} - 2\mu_{\text{rel}}u_* + \mu_{\text{rel}}u_*^2$，两侧的一次项 $-2\mu_{\text{rel}}u_*$ **奇迹般精确抵消**！瞬间解出前缘激波饱和度与无量纲推进速度的封闭解析解：

$$u_* = \sqrt{\frac{\mu_{\text{rel}}}{1 + \mu_{\text{rel}}}}, \qquad s_* = \frac{f_{\text{BL}}(u_*)}{u_*} = \frac{u_*}{2\mu_{\text{rel}}(1 - u_*)} = \frac{1}{2}\left(1 + \sqrt{1 + \frac{1}{\mu_{\text{rel}}}}\right). \tag{14.29}$$

例如取典型水油粘度比 **$\mu_{\text{rel}} = \frac{1}{3}$**，式（14.29）立得无比整洁的有理数精确解：**$u_* = \frac{1}{2},\ f_{\text{BL}}(u_*) = \frac{3}{4},\ s_* = \frac{3}{2}$**！
这一公式道破了采油工业一个价值千金的物理真相：注水驱油时，驱替前锋绝不会像活塞一样把孔隙里的油 100% 推干净，而是形成一道以速度 $s_* = 1.5$ 疾驰的**跳跃水墙（前缘接触激波，含水率瞬间从 $0$ 跃升至 $u_* = 50\%$）**，紧随水墙之后是一段含水率从 $50\%$ 缓慢爬升至 $100\%$ 的**连续稀疏波拖尾**！一旦前缘水墙抵达采油井（发生“见水突破”时仅采出了储层中 $\frac{1}{s_*} = \frac{2}{3}$ 的原油），井口就会开始源源不断产出油水混合物；而且原油越粘稠（$\mu_{\text{rel}}$ 越小），前缘高度 $u_*$ 越矮、水墙窜流速度 $s_*$ 越快，水驱采收率就越惨淡——这就是为什么三次采油工程必须向注入水中添加高分子聚合物增稠剂以提高 $\mu_{\text{rel}}$、抬升凸包切点 $u_*$！

### 14.3.3 计算实现原理 I：非凸凸包精确求解器与高阶迎风有限体积对撞

在数值求解非凸守恒律（对应全书大纲交付物 `code/ch14/sec14_03_buckley_leverett_convex_hull.py`）时，有两个极具启发性的算法核心：
1. **任意非凸黎曼问题的单调链凸包算法（Andrew's Monotone Chain）**：在离散采样点列 $\{(u_j, f(u_j))\}_{j=0}^N$ 上，仅需一个三行栈（Stack）循环检查叉积转向（判断相邻割线斜率是否保持单调），即可在 $O(N)$ 线性时间内自动绷出任意多拐点通量函数的精确下凸包 $f_\smile$ 或上凹包 $f_\frown$，无需人工求导找切点；
2. **为什么数值通量不能随便用 Roe 线性化，而必须采用忠实捕获熵凸包的 Godunov 或 Engquist–Osher 通量？** 对于非凸通量，简单的局部割线线性化极易在拐点附近卡进违背 Oleinik 弦条件的伪激波，而 **Godunov 精确极值通量**
   $$F_{\text{God}}(u_L, u_R) = \begin{cases} \min_{u \in [u_L, u_R]} f(u), & u_L \le u_R, \\ \max_{u \in [u_R, u_L]} f(u), & u_L > u_R, \end{cases} \tag{14.30}$$
   天生内置了凸包变分极值结构，配合带 Minmod 斜率限制器的二阶 MUSCL 有限体积重构，无需任何人工干预即可精确复现稀疏波紧贴接触激波的锋利复合剖面。

以下给出自包含的核心 Python 求解器代码片段，同时实现离散单调栈上凹包精确求解器与二阶 MUSCL–Godunov 有限体积演化：

```python
import numpy as np

def f_bl(u, mu=1.0 / 3.0):
    """Buckley-Leverett 非凸分流函数 (mu = mu_w / mu_o = 1/3 -> u* = 0.5, s* = 1.5)"""
    return u**2 / (u**2 + mu * (1.0 - u)**2)

def exact_riemann_convex_hull(u_L, u_R, xi_grid, flux_fn=f_bl, n_pts=4000):
    """用单调栈自动构造任意非凸通量的上凹包/下凸包并输出精确自相似解 u(x/t)"""
    u_samples = np.linspace(u_R, u_L, n_pts)  # 按空间右->左或左->右遍历
    f_samples = flux_fn(u_samples)
    hull = []  # 单调栈维护包络顶点索引 (当 u_L > u_R 时构造上凹包 f_hat)
    sgn = 1.0 if u_L > u_R else -1.0
    for k in range(n_pts):
        while len(hull) >= 2:
            i, j = hull[-2], hull[-1]
            # 叉积检验：保证割线斜率沿 u_R -> u_L 方向严格递减(上凹包)或递增
            cross = (u_samples[j] - u_samples[i]) * (f_samples[k] - f_samples[i]) - \
                    (f_samples[j] - f_samples[i]) * (u_samples[k] - u_samples[i])
            if sgn * cross >= 0.0:
                hull.pop()
            else:
                break
        hull.append(k)
    u_h, f_h = u_samples[hull], f_samples[hull]
    speeds = np.diff(f_h) / np.diff(u_h)  # 包络各微段斜率 (自右向左严格递减)
    idx = np.searchsorted(-speeds, -xi_grid, side="left")
    return u_h[np.clip(idx, 0, len(u_h) - 1)]

def solve_bl_muscl_godunov(nx=400, t_end=0.4, cfl=0.45):
    """二阶 MUSCL + Godunov 极值数值通量有限体积法求解水驱油复合波"""
    dx = 1.0 / nx
    x = (np.arange(nx) + 0.5) * dx
    u = np.where(x < 0.1, 1.0, 0.0)  # 初始注水阶跃位于 x_0 = 0.1
    u_tab = np.linspace(0.0, 1.0, 501)
    f_tab = f_bl(u_tab)

    def minmod(a, b):
        return 0.5 * (np.sign(a) + np.sign(b)) * np.minimum(np.abs(a), np.abs(b))

    def godunov_flux(uL, uR):
        flux = np.empty_like(uL)
        for m in range(len(uL)):
            lo, hi = (uL[m], uR[m]) if uL[m] <= uR[m] else (uR[m], uL[m])
            mask = (u_tab >= lo - 1e-12) & (u_tab <= hi + 1e-12)
            flux[m] = np.min(f_tab[mask]) if uL[m] <= uR[m] else np.max(f_tab[mask])
        return flux

    t = 0.0
    while t < t_end:
        dt = min(cfl * dx / 2.2, t_end - t)  # 最大特征波速上界 ~ 2.0
        for stage in range(2):               # 二阶强稳定 SSP-RK2 时间推进
            u_pad = np.pad(u, 2, mode="edge")
            slope = minmod(u_pad[2:-1] - u_pad[1:-2], u_pad[3:] - u_pad[2:-1])
            slope_L = minmod(u_pad[1:-2] - u_pad[:-3], u_pad[2:-1] - u_pad[1:-2])
            u_int_L = u_pad[1:-2] + 0.5 * slope_L  # 界面 i-1/2 左重构态
            u_int_R = u_pad[2:-1] - 0.5 * slope    # 界面 i-1/2 右重构态
            F = godunov_flux(u_int_L, u_int_R)
            u_rhs = -(F[1:] - F[:-1]) / dx
            if stage == 0:
                u_old = u.copy()
                u = u + dt * u_rhs
            else:
                u = 0.5 * u_old + 0.5 * (u + dt * u_rhs)
        t += dt
    return x, u
```

运行该实验代码可见：单调栈算法在毫秒间精准定位出 Welge 切点 $(u_*, f_{\text{BL}}(u_*)) = (0.5000, 0.7500)$ 及接触激波前缘位置 $x_{\text{front}} = 0.1 + 1.5 \times 0.4 = 0.7000$，而二阶 MUSCL–Godunov 有限体积解在完全不依赖解析切点公式的前提下，自动收敛于“光滑弯曲稀疏背脊 + 垂直跌落接触激波悬崖”的真实物理剖面！

![图 14.5：非凸通量的橡皮筋上下凸包几何与 Buckley–Leverett 驱油复合波演化](./img/fig_14_5.png)

*图 14.5：非凸守恒律的橡皮筋凸包/凹包几何与 Buckley–Leverett 两相驱油复合波数值实验。(a1)–(a2) 从通量曲线上方（$u_->u_+$）或下方（$u_-<u_+$）绷紧包络线，贴合弧段生成连续稀疏波，悬空直弦段生成满足 Oleinik 弦条件的激波，切点处自发涌现稀疏—激波无缝贴合的复合波；(b) 二阶 MUSCL–Godunov 有限体积格式精准捕获 $t=0.4$ 时刻水驱前缘接触激波（$u_*=0.5$）与后方稀疏拖尾，消除多值特征回折。*

### 14.3.4 Oleinik 单侧斜率衰减与超音速双响音爆（Sonic Boom）N-波普适吸引子

在结束标量守恒律理论之前，让我们欣赏一致严格凸守恒律（$f''(u) \ge \theta > 0$）在演化过程中涌现出的两大惊人全局正则性与渐近普适奇迹：**瞬时单侧斜率平滑化**与**超音速 N-波吸引子**。

在第 6 章热方程中，二阶粘性把任意粗糙初值双向磨成 $C^\infty$ 光滑函数；无粘双曲守恒律虽然允许向下的压缩跳跃激波（$\partial_x u = -\infty$），但向上的膨胀斜率却会因为“前面跑得快、后面跑得慢”而被特征线无情拉平！Olga Oleinik 证明了这一无需任何粘性的**纯非线性双曲磨光效应**：

**定理 14.6（Oleinik 单侧 Lipschitz 熵估计与瞬时 BV 正则化）** 设通量 $f \in C^2(\mathbb{R})$ 一致严格凸，即存在正常数 $\theta > 0$ 使得 $f''(u) \ge \theta > 0\ (\forall u \in \mathbb{R})$。则对**任意有界可测初值 $u_0 \in L^\infty(\mathbb{R})$**（哪怕 $u_0$ 是处处不连续的可测白噪声采样或康托尔魔鬼阶梯！），唯一 Kružkov 熵解 $u(x,t)$ 在任意正时刻 $t > 0$ 瞬间满足**单侧斜率上界（Oleinik One-Sided Inequality）**：

$$\frac{u(y, t) - u(x, t)}{y - x} \le \frac{1}{\theta\,t}, \qquad \forall y > x,\ t > 0 \quad \left(\text{分布意义下 }\partial_x u(\cdot, t) \le \frac{1}{\theta t}\right). \tag{14.31}$$

推论：对任意 $t > 0$，函数 $x \mapsto u(x,t) - \frac{x}{\theta t}$ 是**单调非增函数**！因此，$u(\cdot, t)$ 在 $t > 0$ 瞬间自动属于局部有界变差空间 $BV_{\text{loc}}(\mathbb{R})$，每一点左右极限均存在且满足 $u(x^-, t) \ge u(x^+, t)$，间断点集至多可数！

**【证明几何策略】** 在粘性正则化方程 $\partial_t u^\varepsilon + f'(u^\varepsilon)\partial_x u^\varepsilon = \varepsilon \partial_x^2 u^\varepsilon$ 中对 $x$ 求一次导数，空间斜率 $w^\varepsilon := \partial_x u^\varepsilon$ 所满足的方程里会出现一个正定二次阻尼汇 $+\theta (w^\varepsilon)^2$！不管初始正斜率 $w^\varepsilon(x,0)$ 高达 $+10^{100}$，Riccati 比较包络 $W(t) = \frac{1}{\theta t}$ 在 $t \downarrow 0$ 时从 $+\infty$ 降临，利用抛物极值原理一次性封死所有粘性系数 $\varepsilon > 0$ 下的正斜率天花板！

**证明** 先将初值 $u_0$ 用紧支核磨光为 $u_0^\varepsilon \in C^\infty \cap W^{2,\infty}$，考察粘性方程 $\partial_t u^\varepsilon + f'(u^\varepsilon)\partial_x u^\varepsilon = \varepsilon \partial_x^2 u^\varepsilon$ 的光滑解，并记斜率 $w^\varepsilon(x,t) := \partial_x u^\varepsilon(x,t)$。对方程关于 $x$ 求导得：
$$\partial_t w^\varepsilon + f'(u^\varepsilon)\,\partial_x w^\varepsilon + f''(u^\varepsilon)\,(w^\varepsilon)^2 = \varepsilon \partial_x^2 w^\varepsilon.$$
因为 $f''(u^\varepsilon) \ge \theta > 0$ 且 $(w^\varepsilon)^2 \ge 0$，故有微分不等式 $\partial_t w^\varepsilon + f'(u^\varepsilon)\partial_x w^\varepsilon + \theta (w^\varepsilon)^2 - \varepsilon \partial_x^2 w^\varepsilon \le 0$。现构造仅依赖时间的空间常数上栏函数 $W(t) := \frac{1}{\theta t}\ (t > 0)$。直接验算发现 $W(t)$ 精确满足等号：
$$\partial_t W + f'(u^\varepsilon)\underbrace{\partial_x W}_{=0} + \theta W^2 - \varepsilon\underbrace{\partial_x^2 W}_{=0} = -\frac{1}{\theta t^2} + \theta\left(\frac{1}{\theta t}\right)^2 = 0!$$
又因磨光初值斜率有界 $\|w^\varepsilon(\cdot, 0)\|_{L^\infty} < +\infty$，而当 $t \downarrow 0$ 时 $W(t) = \frac{1}{\theta t} \to +\infty$，故存在充分小的 $\delta > 0$ 使得 $w^\varepsilon(x, \delta) < W(\delta)$ 对一切 $x \in \mathbb{R}$ 成立。由抛物算子比较原理（第 6 章 §6.3），在一切 $t \ge \delta$ 上恒有 $w^\varepsilon(x,t) \le \frac{1}{\theta t}$。积分得 $u^\varepsilon(y,t) - u^\varepsilon(x,t) \le \frac{y - x}{\theta t}\ (\forall y > x)$，注意此界**完全独立于磨光尺度与粘性系数 $\varepsilon$**！令 $\varepsilon \downarrow 0$（甚至可以直接由此统一导出 Helly 紧性证明熵解存在性！），即得式（14.31）。$\blacksquare$

正是定理 14.6 的斜率天花板 $\frac{1}{\theta t}$，造就了航空声学中最震撼的现象之一——**超音速战机的双响音爆（Sonic Boom）**！

许多第一次在地面听到高空超音速飞机掠过的人都会惊讶：飞机明明只有一架，为什么传到耳朵里的音爆不是一声“轰！”，而是极其干脆、间隔约 $0.1\text{–}0.3$ 秒的**“砰——砰！”两声连环雷鸣**？

物理真相藏在马赫锥远场的渐近方程里：当战斗机以马赫数 $\mathrm{Ma} > 1$ 超音速飞行时，机身头部排开空气产生正超压（声速因绝热压缩升温而略微变快），机翼与机身中段膨胀减压，机尾空气合拢产生负低压（声速略微变慢）。在随马赫锥传播的推迟坐标系中，径向声压扰动无量纲化后精确服从凸守恒律 $\partial_t u + \partial_x f(u) = 0\ (f(0) = f'(0) = 0,\ f''(0) = \beta > 0)$！机身近场原本有着极其复杂的机头、座舱盖、进气道、机翼与尾翼造成的多峰锯齿压力波；但在向万米地面传播的漫长旅途中，跑得快的局部波峰不断追上并吞并前方的局部小激波，所有几何细节被非线性熵耗散吃得干干净净，最终全宇宙一切紧支波形都坍缩向同一个双激波普适吸引子——**锯齿状 N-波（N-Wave）**！

**定理 14.7（紧支扰动的 N-波大时间普适吸引子定理，Lax / Hopf）** 考虑无粘 Burgers 方程 $\partial_t u + \partial_x\left(\frac{1}{2}u^2\right) = 0$（对一般 $f(0)=f'(0)=0,\ f''(0)=\beta > 0$ 仅需将 $t$ 缩放为 $\beta t$），设初值 $u_0 \in L^\infty(\mathbb{R})$ 紧支于有界区间 $[a_0, b_0]$。定义原函数势 $U_0(x) := \int_{-\infty}^x u_0(y)\,dy$（连接第 15 章 §15.4 Hopf–Lax 势函数！）及两个非负几何不变量：

$$p := -\min_{x \in \mathbb{R}} \int_{-\infty}^x u_0(y)\,dy \ge 0, \qquad q := \max_{x \in \mathbb{R}} \int_x^{+\infty} u_0(y)\,dy \ge 0 \qquad \left(\text{注意 } q - p = \int_{\mathbb{R}} u_0(y)\,dy =: M\right). \tag{14.32}$$

定义参数为 $(p, q)$ 的自相似锯齿 **N-波剖面**：

$$N_{p,q}(x, t) := \begin{cases} \dfrac{x}{t}, & -\sqrt{2 p t} < x < +\sqrt{2 q t}, \\[6pt] 0, & x < -\sqrt{2 p t} \text{ 或 } x > +\sqrt{2 q t}. \end{cases} \tag{14.33}$$

则当 $t \to +\infty$ 时，无论初值 $u_0$ 在 $[a_0, b_0]$ 内部如何剧烈振荡，唯一熵解 $u(x, t)$ 必在 $L^1(\mathbb{R})$ 范数下渐近收敛于普适 N-波：

$$\lim_{t \to +\infty} \big\| u(\cdot, t) - N_{p,q}(\cdot, t) \big\|_{L^1(\mathbb{R})} = 0, \qquad \text{且峰值振幅按 }\; \|u(\cdot, t)\|_{L^\infty(\mathbb{R})} \sim \frac{\max(\sqrt{2p}, \sqrt{2q})}{\sqrt{t}} \propto t^{-1/2} \;\text{ 幂律衰减！} \tag{14.34}$$

> **【物理洞察：双响音爆与无粘激波反常能量阻尼】**
> 对着式（14.33）的几何形状（字母 `N` 的镜像斜杠：先从 $0$ 竖直下跳或从右向左看先竖直上跳至 $+\sqrt{2q/t}$，再沿斜率 $1/t$ 的直线斜坡平滑跌至 $-\sqrt{2p/t}$，最后竖直跳回 $0$），超音速双响音爆的一切奥秘豁然开朗：
> 1. **第一声“砰！”（机头首激波 $x_+(t) = +\sqrt{2qt}$）**：当马赫锥前缘扫过地面观测者耳膜时，大气压强在不到毫秒内从环境气压竖直跃升 $\Delta P_+ \propto +\sqrt{2q/t}$，鼓膜瞬间向内猛压，听见第一声惊雷；
> 2. **中间约 $0.2$ 秒的无声膨胀段**：压强沿着恰达 Oleinik 斜率上限 $\frac{1}{t}$ 的线性斜坡平稳下降至负压谷底（缓慢线性减压人耳听不见爆炸声！）；
> 3. **第二声“砰！”（机尾末激波 $x_-(t) = -\sqrt{2pt}$）**：过膨胀的负低压空气在尾部激波处瞬间竖直跳回正常大气压（$\Delta P_- \propto +\sqrt{2p/t}$），鼓膜瞬间回弹，听见紧挨着的第二声惊雷！（对于排开空气后又完美闭合的飞机偶极声源，净质量注入 $M = \int u_0\,dx = 0$，故 $p = q > 0$，前后两声爆炸响度几乎完全对称相等！）
> 4. **对比线性波的振幅守恒**：在一维线性输运方程 $\partial_t u + c\partial_x u = 0$ 中，$\|u(\cdot, t)\|_{L^\infty} \equiv \|u_0\|_{L^\infty}$ 且 $\|u(\cdot, t)\|_{L^2}$ 永恒不减；而在非线性无粘守恒律中，尽管偏微分方程里没有任何阻尼项，首尾两道激波却像两张贪婪的嘴，按定理 14.3 的三次方耗散率 $\frac{d}{dt}\frac{1}{2}\int u^2\,dx = -\frac{1}{12}\big([u]_+^3 + [u]_-^3\big) \sim -t^{-3/2}$ 持续吞噬声波能量，硬生生把波宽拉长至 $O(t^{1/2})$、把波幅压低至 $O(t^{-1/2})$，仅仅保留下首尾两个积分极值不变量 $(p, q)$ 作为初始波形留在宇宙大时间里的最后墓志铭！

![图 14.6：Oleinik 单侧斜率衰减与超音速战机双响音爆 N-波大时间普适吸引子](./img/fig_14_6.png)

*图 14.6：Oleinik 单侧斜率磨光效应与超音速音爆 N-波普适吸引子。(a) 战斗机（$\mathrm{Ma}=1.8$）近场复杂的多激波压力信号在向地面传播途中经同族激波追并，演化为前后对称的双响 N-波；(b)–(c) 紧支多峰初值 $u_0(x)$ 在重标度坐标 $(x/\sqrt{t}, \sqrt{t}\,u)$ 下精确坍缩至仅由积分不变量 $(p,q)$ 决定的锯齿 N-波，且双对数实测验证正斜率严格受制于 $1/t$、振幅与逼近误差按 $t^{-1/2}$ 幂律衰减。*

---

## 14.4 双曲守恒律方程组与气体动力学欧拉 Riemann 问题

### 14.4.1 严格双曲守恒律系统、真非线性场与线性退化接触间断

真实的流体、等离子体与弹性固体绝不止一个标量密度，而是质量、动量与能量彼此交织的多分量向量场。现在我们将视野从一维标量直线 $\mathbb{R}$ 升维至 $m$ 维开状态相空间 $\mathcal{O} \subset \mathbb{R}^m\ (m \ge 2)$，考察 **$m \times m$ 一维非线性守恒律方程组**：

$$\partial_t \mathbf{U} + \partial_x \mathbf{F}(\mathbf{U}) = \mathbf{0}, \qquad \mathbf{U}(x,t) = \begin{pmatrix} U_1(x,t) \\ \vdots \\ U_m(x,t) \end{pmatrix} \in \mathcal{O} \subset \mathbb{R}^m, \tag{14.35}$$

其中光滑通量映射 $\mathbf{F} \in C^2(\mathcal{O}; \mathbb{R}^m)$，其 $m \times m$ 雅可比矩阵记为 $\mathbf{A}(\mathbf{U}) := D\mathbf{F}(\mathbf{U}) = \left(\frac{\partial F_i}{\partial U_j}(\mathbf{U})\right)_{1 \le i,j \le m}$。在光滑区展开链式求导得拟线性方程组 $\partial_t \mathbf{U} + \mathbf{A}(\mathbf{U})\partial_x \mathbf{U} = \mathbf{0}$。

为什么不能把标量 Kružkov 理论直接照搬到向量方程组？因为状态空间 $\mathcal{O} \subset \mathbb{R}^m$ 发生了两大本质几何跃变：
1. **失去了标量全序与无穷多凸熵的奢侈**：在 $m \ge 2$ 时，凸熵相容方程 $\nabla q(\mathbf{U})^\top = \nabla\eta(\mathbf{U})^\top \mathbf{A}(\mathbf{U})$ 是一个由 $m$ 个一阶方程决定 $2$ 个未知标量 $(\eta, q)$ 的**超定偏微分方程组**（仅当矩阵 $D^2\eta(\mathbf{U})\,\mathbf{A}(\mathbf{U})$ 对称时可积，称为 Friedrichs–Lax 对称化条件）！对于三维气体欧拉方程组，大自然没有赐予无穷族 $|u - k|$，而仅仅赐予了**物理热力学负熵 $-\rho S$** 作为核心凸熵；
2. **多波系分裂与不同特征族之间的非线性耦合**：一个初始阶跃不再只激发一道波，而是同时向不同方向分裂出 $m$ 族传播速度各异的基本波！

1957 年，Peter Lax 发表了奠定现代双曲守恒律系统几何理论的里程碑论文，将矩阵本征结构与向量场方向导数完美结合，给出了两类基本物理波场的精确微分几何分类：

**定义 14.4（严格双曲系统、真非线性场与线性退化场，Lax 1957）**
1. 若对一切状态 $\mathbf{U} \in \mathcal{O}$，雅可比矩阵 $\mathbf{A}(\mathbf{U}) = D\mathbf{F}(\mathbf{U})$ 拥有 $m$ 个互异的实特征值：
   $$\lambda_1(\mathbf{U}) < \lambda_2(\mathbf{U}) < \cdots < \lambda_m(\mathbf{U}), \tag{14.36}$$
   则称方程组（14.35）在 $\mathcal{O}$ 上是**严格双曲的（Strictly Hyperbolic）**。记对应的光滑右特征向量场为 $\mathbf{r}_k(\mathbf{U}) \in \mathbb{R}^m\ (\mathbf{A}\mathbf{r}_k = \lambda_k \mathbf{r}_k)$，左特征行向量场为 $\mathbf{l}_k(\mathbf{U})^\top$，归一化使其满足双正交性 $\mathbf{l}_j(\mathbf{U})^\top \mathbf{r}_k(\mathbf{U}) = \delta_{jk}$。
2. 考察第 $k$ 个特征波速 $\lambda_k(\mathbf{U})$ 沿着其自身右特征向量场 $\mathbf{r}_k(\mathbf{U})$ 移动时的方向导数 $\nabla_{\mathbf{U}}\lambda_k(\mathbf{U}) \cdot \mathbf{r}_k(\mathbf{U})$：
   - **真非线性场（Genuinely Nonlinear Field）**：若在 $\mathcal{O}$ 上处处有
     $$\nabla_{\mathbf{U}}\lambda_k(\mathbf{U}) \cdot \mathbf{r}_k(\mathbf{U}) \neq 0, \tag{14.37}$$
     则称第 $k$ 特征场是**真非线性的**（此时总可通过正负缩放归一化 $\mathbf{r}_k(\mathbf{U})$ 使其恒满足 $\nabla_{\mathbf{U}}\lambda_k(\mathbf{U}) \cdot \mathbf{r}_k(\mathbf{U}) \equiv +1$）。
   - **线性退化场（Linearly Degenerate Field）**：若在 $\mathcal{O}$ 上恒有
     $$\nabla_{\mathbf{U}}\lambda_k(\mathbf{U}) \cdot \mathbf{r}_k(\mathbf{U}) \equiv 0, \tag{14.38}$$
     则称第 $k$ 特征场是**线性退化的**。

> **【几何透视：把标量凹凸性 $f''(u)$ 翻译为相空间流形上的李导数】**
> 初学者看到 $\nabla_{\mathbf{U}}\lambda_k \cdot \mathbf{r}_k$ 往往觉得抽象，其实它就是标量二阶导数 $f''(u)$ 在 $m$ 维相空间中的忠实化身！在 $m = 1$ 时，$\lambda_1(u) = f'(u)$，右特征向量取单位向量 $r_1(u) \equiv 1$，于是 $\nabla_u \lambda_1 \cdot r_1 = f''(u) \cdot 1 = f''(u)$！
> - 在**真非线性场**（$\nabla\lambda_k \cdot \mathbf{r}_k \equiv 1$）中，沿着状态空间的本征曲线前进时，特征波速 $\lambda_k$ 严格单调递增——若右态参数大于左态，波前跑得快、波后跑得慢，展开成扇形的**第 $k$ 族中心稀疏波（$k$-Rarefaction Wave）**；若右态参数小于左态，波后追撞波前，坍缩成满足 **Lax 第 $k$ 族激波熵条件**的压缩激波（$k$-Shock）：
>   $$\lambda_k(\mathbf{U}_-) > \dot{s} > \lambda_k(\mathbf{U}_+), \qquad \text{且其余族穿行无阻：}\; \lambda_{k-1}(\mathbf{U}_-) < \dot{s} < \lambda_{k+1}(\mathbf{U}_+). \tag{14.39}$$
>   让我们数一数式（14.39）中冲入激波线的特征线总数：左侧状态 $\mathbf{U}_-$ 有第 $k, k+1, \dots, m$ 族共 $(m - k + 1)$ 根特征线速度大于 $\dot{s}$，从左边追入激波；右侧状态 $\mathbf{U}_+$ 有第 $1, 2, \dots, k$ 族共 $k$ 根特征线速度小于 $\dot{s}$，从右边迎面撞入激波！两边合计恰有 **$(m - k + 1) + k = m + 1$ 根特征线冲入激波**（其余 $m - 1$ 根穿波而过），携带的 $(m+1)$ 个信息恰好严丝合缝决定跨激波的 $m$ 个跳跃关系与 $1$ 个未知激波轨迹速度 $\dot{s}(t)$！
> - 在**线性退化场**（$\nabla\lambda_k \cdot \mathbf{r}_k \equiv 0$）中，$\lambda_k$ 恰为向量场 $\mathbf{r}_k$ 的首次积分（沿整条本征积分曲线波速恒定不变！）。因此特征线既不张开成扇形，也不相撞耗散，而是保持**严格平行平移**，形成一道两侧特征线全部平行于间断轨迹的**接触间断（Contact Discontinuity）**：
>   $$\dot{s} = \lambda_k(\mathbf{U}_-) = \lambda_k(\mathbf{U}_+)! \tag{14.40}$$

### 14.4.2 相空间双曲线纤维几何：稀疏波积分曲线 $R_k$ 与激波 Hugoniot 轨迹 $S_k$ 的二阶吻合定理

在标量方程（$m=1$）中，状态空间只是一条实直线 $\mathbb{R}$，稀疏波和激波不管怎么跳都只能待在同一条直线上。但在 $m \ge 2$ 维相空间 $\mathcal{O} \subset \mathbb{R}^m$ 中，固定左侧锚点状态 $\mathbf{U}_0 \in \mathcal{O}$ 后，能通过第 $k$ 族连续稀疏波连接到 $\mathbf{U}_0$ 的右侧状态集合，与能通过第 $k$ 族间断激波连接到 $\mathbf{U}_0$ 的右侧状态集合，竟然是相空间中**两条不同的空间曲线**！

1. **第 $k$ 族稀疏波积分曲线 $R_k(\mathbf{U}_0)$（微分曲线）**：寻找中心自相似光滑解 $\mathbf{U}(x,t) = \mathbf{V}(x/t)$（令 $\xi = x/t$）。代入 $\partial_t\mathbf{U} + \mathbf{A}(\mathbf{U})\partial_x\mathbf{U} = \mathbf{0}$ 得 $\big(\mathbf{A}(\mathbf{V}) - \xi\mathbf{I}\big)\mathbf{V}'(\xi) = \mathbf{0}$！要使 $\mathbf{V}'(\xi) \neq \mathbf{0}$，必有 $\xi = \lambda_k(\mathbf{V}(\xi))$ 且切向量平行于 $\mathbf{r}_k(\mathbf{V}(\xi))$。对 $\xi = \lambda_k(\mathbf{V}(\xi))$ 两边关于 $\xi$ 求导：$1 = \nabla\lambda_k(\mathbf{V})\cdot\mathbf{V}'(\xi)$。在归一化 $\nabla\lambda_k\cdot\mathbf{r}_k \equiv 1$ 下，立即锁死常微分积分曲线：
   $$\frac{d\tilde{\mathbf{R}}_k}{d\tau}(\tau) = \mathbf{r}_k\big(\tilde{\mathbf{R}}_k(\tau)\big), \qquad \tilde{\mathbf{R}}_k(0) = \mathbf{U}_0, \qquad \text{其中合法正扇区要求 } \tau \ge 0 \implies \lambda_k\big(\tilde{\mathbf{R}}_k(\tau)\big) = \lambda_k(\mathbf{U}_0) + \tau \ge \lambda_k(\mathbf{U}_0)! \tag{14.41}$$
   注意：满足正交条件 $\nabla_{\mathbf{U}} w(\mathbf{U}) \cdot \mathbf{r}_k(\mathbf{U}) = 0$ 的任意光滑标量函数 $w(\mathbf{U})$ 沿着稀疏波曲线恒定守恒，称为**第 $k$ 族广义 Riemann 不变量（$k$-Riemann Invariants）**（在 $\mathbb{R}^m$ 中局部恰有 $m - 1$ 个函数独立的 $k$-Riemann 不变量，它们的公共等值面交集正是曲线 $R_k(\mathbf{U}_0)$！）。
2. **第 $k$ 族激波 Hugoniot 轨迹 $S_k(\mathbf{U}_0)$（代数曲线）**：对向量弱解逐分量应用定理 14.1，跨激波状态 $\mathbf{U}$ 必须满足向量 **Rankine–Hugoniot 代数方程组**：
   $$\mathbf{F}(\mathbf{U}) - \mathbf{F}(\mathbf{U}_0) = s\,(\mathbf{U} - \mathbf{U}_0) \quad (\text{消去标量参数 } s \in \mathbb{R} \text{ 后为 } m - 1 \text{ 个非线性代数方程！}). \tag{14.42}$$
   在锚点 $\mathbf{U}_0$ 的局部邻域内，隐函数定理证明满足式（14.42）的轨迹（称为 **Hugoniot 轨迹**）恰好分岔为穿过 $\mathbf{U}_0$ 的 $m$ 条光滑曲线分支 $\tilde{\mathbf{S}}_1(\tau), \dots, \tilde{\mathbf{S}}_m(\tau)$；而在真非线性场 $\nabla\lambda_k\cdot\mathbf{r}_k \equiv 1$ 下，Lax 激波熵条件（14.39）挑选出波速下降的负半支 **$\tau < 0$**！

一边是由常微分方程（14.41）积分出的微分布 $R_k^+(\mathbf{U}_0) = \{\tilde{\mathbf{R}}_k(\tau) : \tau \ge 0\}$，另一边是由代数跳跃方程（14.42）截出的激波半支 $S_k^-(\mathbf{U}_0) = \{\tilde{\mathbf{S}}_k(\tau) : \tau \le 0\}$——在拼合点 $\tau = 0\ (\mathbf{U}_0)$ 处，这两条出身迥异的半曲线能平滑拼接成一条光滑综合波曲线 $W_k(\mathbf{U}_0) = S_k^-(\mathbf{U}_0) \cup R_k^+(\mathbf{U}_0)$ 吗？下面的定理揭示了一个造化天成的几何巧合！

**定理 14.8（Lax 激波轨迹与稀疏波积分曲线的 $C^2$ 二阶曲率吻合定理）** 设严格双曲方程组（14.35）中 $\mathbf{F} \in C^3(\mathcal{O}; \mathbb{R}^m)$。
1. 若第 $k$ 特征场**真非线性**（归一化 $\nabla\lambda_k \cdot \mathbf{r}_k \equiv 1$），用弧长类正则参数 $\tau$ 参数化穿过 $\mathbf{U}_0$ 的稀疏波积分曲线 $\tilde{\mathbf{R}}_k(\tau)$ 与第 $k$ 支 Hugoniot 轨迹 $\tilde{\mathbf{S}}_k(\tau)$（使 $\tilde{\mathbf{R}}_k(0) = \tilde{\mathbf{S}}_k(0) = \mathbf{U}_0,\ \tilde{\mathbf{R}}_k'(0) = \tilde{\mathbf{S}}_k'(0) = \mathbf{r}_k(\mathbf{U}_0)$，且令参数精确对齐 $\lambda_k(\tilde{\mathbf{S}}_k(\tau)) - \lambda_k(\mathbf{U}_0) = \tau$），则在 $\tau = 0$ 处不仅一阶切向量相等，**二阶导数（空间曲率向量）也严格相等**，两条曲线直到三阶项才开始分道扬镳：
   $$\tilde{\mathbf{S}}_k(0) = \tilde{\mathbf{R}}_k(0) = \mathbf{U}_0, \quad \tilde{\mathbf{S}}_k'(0) = \tilde{\mathbf{R}}_k'(0) = \mathbf{r}_k(\mathbf{U}_0), \quad \tilde{\mathbf{S}}_k''(0) = \tilde{\mathbf{R}}_k''(0) = (D\mathbf{r}_k\cdot\mathbf{r}_k)(\mathbf{U}_0), \qquad \big|\tilde{\mathbf{S}}_k(\tau) - \tilde{\mathbf{R}}_k(\tau)\big| = O(|\tau|^3)! \tag{14.43}$$
   同时激波速度满足二阶算术平均近似：$s_k(\tau) = \lambda_k(\mathbf{U}_0) + \frac{1}{2}\tau + O(\tau^2) = \frac{1}{2}\big(\lambda_k(\mathbf{U}_0) + \lambda_k(\tilde{\mathbf{S}}_k(\tau))\big) + O(\tau^2)$。
2. 若第 $k$ 特征场**线性退化**（$\nabla\lambda_k\cdot\mathbf{r}_k \equiv 0$），则第 $k$ 支 Hugoniot 接触轨迹与积分曲线在全局局部邻域内**完全恒等重合**：$\tilde{\mathbf{S}}_k(\tau) \equiv \tilde{\mathbf{R}}_k(\tau)$，且传播速度恒为 $s_k(\tau) \equiv \lambda_k(\mathbf{U}_0)$！

**证明** 先看结论 2（一招制敌！）：设 $\nabla\lambda_k\cdot\mathbf{r}_k \equiv 0$，直接沿积分曲线 $\frac{d\tilde{\mathbf{R}}_k}{d\tau} = \mathbf{r}_k(\tilde{\mathbf{R}}_k(\tau))$ 计算通量微商：
$$\frac{d}{d\tau}\mathbf{F}\big(\tilde{\mathbf{R}}_k(\tau)\big) = \mathbf{A}\big(\tilde{\mathbf{R}}_k(\tau)\big)\,\mathbf{r}_k\big(\tilde{\mathbf{R}}_k(\tau)\big) = \lambda_k\big(\tilde{\mathbf{R}}_k(\tau)\big)\,\mathbf{r}_k\big(\tilde{\mathbf{R}}_k(\tau)\big) = \lambda_k(\mathbf{U}_0)\,\frac{d\tilde{\mathbf{R}}_k}{d\tau}(\tau)$$
（最后一步因 $\frac{d}{d\tau}\lambda_k(\tilde{\mathbf{R}}_k(\tau)) = \nabla\lambda_k\cdot\mathbf{r}_k \equiv 0$ 故 $\lambda_k \equiv \lambda_k(\mathbf{U}_0)$ 为常数！）。从 $0$ 积分至 $\tau$ 立即得到 $\mathbf{F}(\tilde{\mathbf{R}}_k(\tau)) - \mathbf{F}(\mathbf{U}_0) = \lambda_k(\mathbf{U}_0)\big(\tilde{\mathbf{R}}_k(\tau) - \mathbf{U}_0\big)$——整条积分曲线精确满足代数 Rankine–Hugoniot 方程（14.42）！

再证结论 1 的 $C^2$ 二阶密切：沿稀疏波曲线 $\tilde{\mathbf{R}}_k' = \mathbf{r}_k(\tilde{\mathbf{R}}_k)$ 求导一次即得 $\tilde{\mathbf{R}}_k''(0) = D\mathbf{r}_k(\mathbf{U}_0)\mathbf{r}_k(\mathbf{U}_0)$。另一方面，对代数跳跃关系 $\mathbf{F}(\tilde{\mathbf{S}}_k(\tau)) - \mathbf{F}(\mathbf{U}_0) = s(\tau)\big(\tilde{\mathbf{S}}_k(\tau) - \mathbf{U}_0\big)$ 关于 $\tau$ 连续求导三次并在 $\tau = 0$ 求值（简记 $\mathbf{A}_0 = \mathbf{A}(\mathbf{U}_0),\ \lambda_0 = \lambda_k(\mathbf{U}_0),\ \mathbf{r}_0 = \mathbf{r}_k(\mathbf{U}_0),\ \mathbf{S}' = \tilde{\mathbf{S}}_k'(0),\ \mathbf{S}'' = \tilde{\mathbf{S}}_k''(0)$）：
- **一阶导数（$\tau = 0$）**：$\mathbf{A}_0 \mathbf{S}' = s(0)\mathbf{S}'$，选取第 $k$ 本征方向得 $s(0) = \lambda_0,\ \mathbf{S}' = \mathbf{r}_0$；
- **二阶导数（$\tau = 0$）**：$D^2\mathbf{F}(\mathbf{U}_0)[\mathbf{r}_0, \mathbf{r}_0] + \mathbf{A}_0 \mathbf{S}'' = 2 s'(0)\mathbf{r}_0 + \lambda_0 \mathbf{S}''$，即
  $$D^2\mathbf{F}(\mathbf{U}_0)[\mathbf{r}_0, \mathbf{r}_0] + (\mathbf{A}_0 - \lambda_0\mathbf{I})\mathbf{S}'' = 2 s'(0)\mathbf{r}_0. \tag{14.44}$$
  现在将本征恒等式 $\mathbf{A}(\mathbf{U})\mathbf{r}_k(\mathbf{U}) = \lambda_k(\mathbf{U})\mathbf{r}_k(\mathbf{U})$ 沿方向 $\mathbf{r}_0$ 在 $\mathbf{U}_0$ 处求一次方向导数（注意 $D\mathbf{A}[\mathbf{r}_0]\mathbf{r}_0 = D^2\mathbf{F}[\mathbf{r}_0, \mathbf{r}_0]$ 且 $\nabla\lambda_k\cdot\mathbf{r}_k \equiv 1$！）：
  $$D^2\mathbf{F}(\mathbf{U}_0)[\mathbf{r}_0, \mathbf{r}_0] + (\mathbf{A}_0 - \lambda_0\mathbf{I})\big(D\mathbf{r}_k(\mathbf{U}_0)\mathbf{r}_0\big) = (\nabla\lambda_k\cdot\mathbf{r}_0)\mathbf{r}_0 = 1\cdot\mathbf{r}_0! \tag{14.45}$$
  将式（14.44）与式（14.45）两式相减消去海森张量 $D^2\mathbf{F}[\mathbf{r}_0, \mathbf{r}_0]$，顿觉豁然开朗：
  $$(\mathbf{A}_0 - \lambda_0\mathbf{I})\big( \mathbf{S}'' - D\mathbf{r}_k(\mathbf{U}_0)\mathbf{r}_0 \big) = \big(2s'(0) - 1\big)\mathbf{r}_0!$$
  左乘左特征向量 $\mathbf{l}_k(\mathbf{U}_0)^\top$（利用 $\mathbf{l}_k^\top(\mathbf{A}_0 - \lambda_0\mathbf{I}) = \mathbf{0}^\top$ 及 $\mathbf{l}_k^\top\mathbf{r}_0 = 1$），立即锁死 **$s'(0) = \frac{1}{2}$**！从而右端归零，$(\mathbf{A}_0 - \lambda_0\mathbf{I})\big(\mathbf{S}'' - \tilde{\mathbf{R}}_k''(0)\big) = \mathbf{0}$，说明差向量平行于 $\mathbf{r}_0$；再对对齐条件 $\lambda_k(\tilde{\mathbf{S}}_k(\tau)) = \lambda_0 + \tau$ 求二阶导数（与 $\lambda_k(\tilde{\mathbf{R}}_k(\tau)) = \lambda_0 + \tau$ 相减）得 $\nabla\lambda_k(\mathbf{U}_0)\cdot\big(\mathbf{S}'' - \tilde{\mathbf{R}}_k''(0)\big) = 0$，由于 $\nabla\lambda_k(\mathbf{U}_0)\cdot\mathbf{r}_0 = 1 \neq 0$，平行于 $\mathbf{r}_0$ 的分量亦必为零！故 **$\tilde{\mathbf{S}}_k''(0) = \tilde{\mathbf{R}}_k''(0)$**！$\blacksquare$

定理 14.8 的几何图像令人叹为观止：从状态 $\mathbf{U}_0$ 出发拼接而成的第 $k$ 族初等波曲线 $W_k(\mathbf{U}_0) = S_k^-(\mathbf{U}_0) \cup R_k^+(\mathbf{U}_0)$ 是一条**二阶光滑（$C^2$）的空间曲线**！因为 $m$ 条综合波曲线 $W_1, \dots, W_m$ 在切空间中张成一组完备基底 $\{\mathbf{r}_1(\mathbf{U}_0), \dots, \mathbf{r}_m(\mathbf{U}_0)\}$，根据反函数定理，只要左右初态 $|\mathbf{U}_R - \mathbf{U}_L|$ 充分接近，我们总能唯一找到一组波强参数 $(\tau_1, \dots, \tau_m)$，依次沿着第 $1$ 族波曲线走到中间态 $\mathbf{U}^{(1)}$，再沿着第 $2$ 族波曲线走到 $\mathbf{U}^{(2)}$，……，最后沿着第 $m$ 族波曲线精准抵达右态 $\mathbf{U}_R$（**Lax 小振幅黎曼问题存在唯一性定理**）！

### 14.4.3 可压缩理想气体一维欧拉方程组与 Sod 激波管相空间三波精确拼接

现在，让我们将上述全套几何武器投向物理学与航空航天工程的皇冠模型——**一维可压缩无粘理想气体欧拉方程组（1D Compressible Euler Equations）**（其从微观分子动理学 Boltzmann 方程零 Knudsen 数极限的严格涌现，将在第 28 章 §28.3 完整揭示）。

在截面积恒定的细长管道（激波管）中，气体状态由三个基本物理守恒密度组成：质量密度 $\rho(x,t) > 0$、动量密度 $m(x,t) = \rho v$（其中 $v$ 为宏观气流速度）以及单位体积总能量 $E(x,t) = \rho e + \frac{1}{2}\rho v^2$（比内能 $e$ 加宏观动能）。压力 $p$ 在单位时间内对随体截面做功 $p v$，构成能量通量中的压力功项。结合理想多方气体热力学状态方程 $p = (\gamma - 1)\rho e$（其中常数 **$\gamma = c_p / c_v > 1$ 为气体绝热比热指数**，双原子空气取 $\gamma = 1.4 = \frac{7}{5}$，单原子惰性气体取 $\gamma = \frac{5}{3}$；注意此处沿用气体动力学全球通用记号 $\gamma$，勿与函数空间 Hölder 指数混淆），三大积分守恒律写成 $3 \times 3$ 守恒律系统：

$$\partial_t \mathbf{U} + \partial_x \mathbf{F}(\mathbf{U}) = \mathbf{0}, \qquad \mathbf{U} = \begin{pmatrix} \rho \\ \rho v \\ E \end{pmatrix}, \qquad \mathbf{F}(\mathbf{U}) = \begin{pmatrix} \rho v \\ \rho v^2 + p \\ v(E + p) \end{pmatrix}, \qquad p = (\gamma - 1)\left(E - \frac{1}{2}\rho v^2\right). \tag{14.46}$$

#### 1. 本征结构与三大物理波族解剖

在光滑区切换至物理直观最透明的原始变量 $\mathbf{W} := (\rho, v, p)^\top$，利用热力学等熵关系，式（14.46）化为拟线性形式：
$$\partial_t \begin{pmatrix} \rho \\ v \\ p \end{pmatrix} + \underbrace{\begin{pmatrix} v & \rho & 0 \\ 0 & v & 1/\rho \\ 0 & \gamma p & v \end{pmatrix}}_{\widetilde{\mathbf{A}}(\mathbf{W})} \partial_x \begin{pmatrix} \rho \\ v \\ p \end{pmatrix} = \mathbf{0}. \tag{14.47}$$
定义局部绝热声速 **$c := \sqrt{\frac{\gamma p}{\rho}} > 0$**。一眼即可从 $3 \times 3$ 矩阵 $\widetilde{\mathbf{A}}(\mathbf{W})$ 读出三个互异实特征值与右特征向量：

$$\begin{aligned}
\lambda_1 = v - c, \qquad \tilde{\mathbf{r}}_1 &= \begin{pmatrix} \rho \\ -c \\ \gamma p \end{pmatrix} \quad \Longrightarrow \quad \nabla_{\mathbf{W}}\lambda_1 \cdot \tilde{\mathbf{r}}_1 = -\frac{\gamma + 1}{2} c \neq 0 \quad \textbf{（左行声学场：真非线性！）}, \\
\lambda_2 = v, \qquad\quad\;\; \tilde{\mathbf{r}}_2 &= \begin{pmatrix} 1 \\ 0 \\ 0 \end{pmatrix} \quad \Longrightarrow \quad \nabla_{\mathbf{W}}\lambda_2 \cdot \tilde{\mathbf{r}}_2 = (0, 1, 0)\cdot\begin{pmatrix} 1 \\ 0 \\ 0 \end{pmatrix} \equiv 0 \quad \textbf{（随流物质场：线性退化！）}, \\
\lambda_3 = v + c, \qquad \tilde{\mathbf{r}}_3 &= \begin{pmatrix} \rho \\ +c \\ \gamma p \end{pmatrix} \quad \Longrightarrow \quad \nabla_{\mathbf{W}}\lambda_3 \cdot \tilde{\mathbf{r}}_3 = +\frac{\gamma + 1}{2} c \neq 0 \quad \textbf{（右行声学场：真非线性！）}.
\end{aligned} \tag{14.48}$$

请凝视中间第 2 族本征向量 $\tilde{\mathbf{r}}_2 = (1, 0, 0)^\top$ 在 $(\rho, v, p)$ 坐标下的分量——速度变化分量为 $0$，压强变化分量为 $0$，**唯独密度变化分量为 $1$**！结合定理 14.8 的结论 2，这在物理上刻画了一幅绝妙的画面：
- **第 2 族波（接触间断 Contact Discontinuity）**：是一道以局部气流速度 $\dot{s}_2 = v_*$ 随波逐流的物质分界面。跨过这道界面，**两侧气体的流速 $v$ 与压强 $p$ 绝对连续相等**（$v_{*L} = v_{*R} = v_*,\ p_{*L} = p_{*R} = p_*$，否则压差会立即激发声波！），唯独**气体密度 $\rho$、绝对温度 $T \propto p/\rho$ 以及比熵 $S = c_v \ln(p / \rho^\gamma)$ 可以发生任意幅度跳跃**！就像一团滚烫稀薄的气体与一团冰冷稠密的气体肩并肩以相同速度、相同气压在管道中平移，没有分子热传导与扩散时，这道冷热交界崖壁永远不会自动抹平！
- **第 1、3 族波（声学稀疏波扇 vs 气体激波）**：
  - **等熵稀疏波分支（压降膨胀 $p \le p_0$）**：沿 $\tilde{\mathbf{r}}_1$（或 $\tilde{\mathbf{r}}_3$）积分 $\frac{dp}{d\rho} = \frac{\gamma p}{\rho} = c^2$，得泊松绝热等熵律 $p / \rho^\gamma = p_0 / \rho_0^\gamma$；再积分 $\frac{dv}{d\rho} = \mp \frac{c}{\rho}$ 得广义黎曼不变量 $v + \frac{2c}{\gamma - 1} = \text{const}$（1-稀疏波）与 $v - \frac{2c}{\gamma - 1} = \text{const}$（3-稀疏波）。将其改写为星区压强比 $\Pi := p / p_0 \in (0, 1]$ 的函数，波后速度精确为：
    $$v = v_0 \mp \frac{2 c_0}{\gamma - 1}\Big( \Pi^{\frac{\gamma - 1}{2\gamma}} - 1 \Big) \qquad (\text{上号对应 1-波，下号对应 3-波，}\Pi \le 1). \tag{14.49}$$
  - **Rankine–Hugoniot 激波分支（压升压缩 $p > p_0$）**：在式（14.46）上联立质量、动量、总能量三条代数跳跃方程消去激波速度 $s$，导出著名的 **Hugoniot 绝热压缩比公式**与流速跃变公式（$\Pi = p / p_0 > 1$）：
    $$\frac{\rho}{\rho_0} = \frac{(\gamma + 1)\Pi + (\gamma - 1)}{(\gamma - 1)\Pi + (\gamma + 1)}, \qquad v = v_0 \mp c_0\,(\Pi - 1)\sqrt{\frac{2 / \gamma}{(\gamma + 1)\Pi + (\gamma - 1)}} \qquad (\Pi > 1). \tag{14.50}$$

> **【物理彩蛋：核爆冲击波的 6 倍极限压缩壁垒】**
> 观察式（14.50）第一式的密度压缩比！在等温或等熵假想压缩下，只要压强 $\Pi = p/p_0 \to +\infty$，气体可以被无限压扁（$\rho/\rho_0 \to \infty$）。然而在真实强激波（如第 1 章 §1.5 Trinity 原子弹火球前锋，$\Pi \sim 10^6$）中，令 $\Pi \to +\infty$，式（14.50）给出一个铁打的渐近上限：
> $$\lim_{p / p_0 \to +\infty} \frac{\rho}{\rho_0} = \frac{\gamma + 1}{\gamma - 1} \quad \left(\text{对双原子空气 }\gamma = 1.4\text{，极限压缩比恒为 }\frac{2.4}{0.4} = 6\text{ 倍！}\right)$$
> 为什么哪怕用原子弹轰击空气，单道激波也最多只能把空气密度压缩到海平面密度的 $6$ 倍？因为强激波内部剧烈的不可逆熵增把绝大部分冲击动能直接转化成了气体分子的狂暴热运动内能（温度飙升至百万度！），暴涨的热压力死死顶住了体积的进一步坍缩！

#### 2. Sod 激波管问题与 $(p, v)$ 投影相平面上的横截相交奇迹

1978 年，Gary A. Sod 提出了检验一切可压缩流体求解器成色的标准试金石——**Sod 激波管黎曼问题（Sod Shock Tube）**：一根无限长绝热管在原点 $x = 0$ 处用一张薄金属隔膜分成左右两室，初始气体全部静止（$v_L = v_R = 0$），左室充入高压高密度气体 $(\rho_L, v_L, p_L) = (1.0, 0.0, 1.0)$，右室为低压稀薄气体 $(\rho_R, v_R, p_R) = (0.125, 0.0, 0.1)$（取 $\gamma = 1.4$）。在 $t = 0$ 瞬间刺破隔膜！

三维相空间 $(\rho, v, p)$ 里的四段状态 $\mathbf{W}_L \xrightarrow{1\text{-波}} \mathbf{W}_{*L} \xrightarrow{2\text{-接触间断}} \mathbf{W}_{*R} \xrightarrow{3\text{-波}} \mathbf{W}_R$ 看似有 $6$ 个未知中间星区参数，但我们刚才已经看穿：**中间第 2 族接触间断两侧的压强 $p_*$ 与流速 $v_*$ 完全相等！** 因此，把三维状态空间正交投影到二维**压强—速度相平面 $(p, v)$** 上，整个中间星区 $\mathbf{W}_{*L}$ 与 $\mathbf{W}_{*R}$ 瞬间坍缩为同一个二维交点 $(p_*, v_*)$！

合并式（14.49）与式（14.50），定义单变量波函数 $\phi(p; \rho_0, p_0)$（当 $p \le p_0$ 取等熵膨胀项，当 $p > p_0$ 取 Hugoniot 激波项）：
$$\phi(p; \rho_0, p_0) := \begin{cases} \dfrac{2 c_0}{\gamma - 1}\left[ \left(\dfrac{p}{p_0}\right)^{\frac{\gamma - 1}{2\gamma}} - 1 \right], & 0 \le p \le p_0, \\[10pt] (p - p_0)\sqrt{\dfrac{2}{\rho_0\big[(\gamma + 1)p + (\gamma - 1)p_0\big]}}, & p > p_0. \end{cases} \tag{14.51}$$
由定理 14.8，$\phi(\cdot; \rho_0, p_0)$ 在拼接点 $p = p_0$ 处 **$C^2$ 光滑**，且在 $[0, +\infty)$ 上严格单调递增（$\phi'(p) > 0$）、严格凹（$\phi''(p) < 0$），$\lim_{p\to\infty}\phi(p) = +\infty$！于是：
- 连接左态 $(p_L, v_L)$ 的 1-波曲线为严格单调**递减**曲线：$v = \Phi_L(p) := v_L - \phi(p; \rho_L, p_L)$；
- 连接右态 $(p_R, v_R)$ 的 3-波曲线为严格单调**递增**曲线：$v = \Phi_R(p) := v_R + \phi(p; \rho_R, p_R)$！

一条从左上向右下严格单调下降，另一条从左下向右上严格单调攀升——只要左右初速没有猛烈背向拉开以致撕裂出绝对真空（不发生空化条件：$v_R - v_L < \frac{2c_L}{\gamma - 1} + \frac{2c_R}{\gamma - 1}$），两条曲线在 $(p, v)$ 平面第一象限 $p > 0$ 内**必定存在且仅存在唯一一个横截交点 $(p_*, v_*)$**，满足标量超越方程：

$$F_{\text{star}}(p_*) := \phi(p_*; \rho_L, p_L) + \phi(p_*; \rho_R, p_R) + (v_R - v_L) = 0! \tag{14.52}$$

因为 $F_{\text{star}}(p)$ 严格单调递增且严格凹，用牛顿切线法迭代 $4\text{–}5$ 步即可将 $p_*$ 锁定至双精度机器零误差 $10^{-15}$！对 Sod 激波管初值，算得精确星区压强 **$p_* \approx 0.303130$**（恰满足 $p_R = 0.1 < p_* < p_L = 1.0$！）、星区流速 **$v_* \approx 0.927453$**。由于 $p_* < p_L$ 且 $p_* > p_R$，管道内同时绽放出三大经典物理波系：
1. **向左传播的 1-中心稀疏波扇**（波头速度 $v_L - c_L = -1.1832$，波尾速度 $v_* - c_{*L} \approx -0.0703$）：高压气体向低压区膨胀加速，密度等熵平滑下降至 $\rho_{*L} \approx 0.426319$；
2. **向右平移的 2-接触间断**（速度 $\dot{s}_2 = v_* \approx +0.9275$）：跨过此面压强恒为 $0.303130$、流速恒为 $0.927453$，但密度从膨胀冷气 $\rho_{*L} \approx 0.426319$ 竖直跳降至被激波加热的暖气 $\rho_{*R} \approx 0.265574$（内能 $e = \frac{p}{(\gamma-1)\rho}$ 则反向上跳！）；
3. **向右疾驰的 3-压缩激波**（速度 $\dot{s}_3 \approx +1.7522$）：横扫右侧静止低压气体，令压强、密度、流速、内能四场同步竖直跃升！

> **【跨模型一统：浅水圣维南方程组与水跃闭环】**
> 回望本章开篇 §14.1.1 厨房水槽里的圆形水跃与大坝决口洪水，在静水压强近似下，水深 $h(x,t) > 0$ 与水平平均流速 $\mathbf{v}(x,t)$ 服从二维**浅水圣维南方程组（Shallow-Water Saint–Venant System）**：
> $$\partial_t \begin{pmatrix} h \\ h v_1 \\ h v_2 \end{pmatrix} + \partial_{x_1}\begin{pmatrix} h v_1 \\ h v_1^2 + \frac{1}{2}g h^2 \\ h v_1 v_2 \end{pmatrix} + \partial_{x_2}\begin{pmatrix} h v_2 \\ h v_1 v_2 \\ h v_2^2 + \frac{1}{2}g h^2 \end{pmatrix} = \mathbf{0}, \tag{14.53}$$
> 其中 $g$ 为重力加速度。在一维截面上，令 $\rho \leftrightarrow h$、$p \leftrightarrow \frac{1}{2}g h^2$，浅水波方程组在数学上**逐字同构于绝热指数 $\gamma = 2$ 的等熵可压缩欧拉气体**（浅水重力声速 $c = \sqrt{gh}$，无量纲马赫数即弗劳德数 $\mathrm{Fr} = |\mathbf{v}|/\sqrt{gh}$）！厨房水龙头射出的高速薄水膜（$\mathrm{Fr}_- > 1$）撞上外围深水层产生驻定水跃（$\dot{s} = 0$），代入浅水 Rankine–Hugoniot 动量平衡即刻导出经典的 **Bélanger 共轭水深公式**：$\frac{h_+}{h_-} = \frac{1}{2}\big(\sqrt{1 + 8\,\mathrm{Fr}_-^2} - 1\big)$，水跃过程中损失的机械水头 $\Delta H = \frac{(h_+ - h_-)^3}{4 h_- h_+} > 0$（再次重逢定理 14.3 的三次方耗散律！）化作翻滚的水花漩涡与微弱温升——从厨房水槽的水跃到万米高空的超音速激波，共享着同一座双曲守恒律的几何宫殿！

![图 14.7：欧拉 Sod 激波管的 $(p, v)$ 相空间三波横截拼接网与时空波系结构](./img/fig_14_7.png)

*图 14.7：一维可压缩欧拉方程组 Sod 激波管的相空间求解几何与时空波系。(a) 利用中间第 2 族接触间断不改变压强与速度的性质，三维黎曼问题投影至 $(p, v)$ 平面后化归为单调递减 1-波曲线 $\Phi_L(p)$ 与单调递增 3-波曲线 $\Phi_R(p)$ 的唯一横截相交 $(p_*, v_*) \approx (0.303, 0.927)$（附沿 $\rho$ 轴的接触间断密度跳跃及等熵延拓 $C^2$ 二阶密切对比）；(b) 隔膜破裂后在 $(x, t)$ 时空平面上同时激发左行等熵 1-稀疏波扇、随流平行 2-接触间断与右行超音速 3-压缩激波。*

### 14.4.4 计算实现原理 II：突破 Godunov 线性屏障——Riemann 数值通量与五阶 WENO 有限体积法

当面对翼型跨音速绕流、超新星爆发或二维溃坝洪水绕柱撞击（对应本章第二项计算交付物 `code/ch14/sec14_04_euler_sod_shock_tube.py`）时，解析 Riemann 公式无法全局求解，必须诉诸高精度数值离散。然而，激波计算曾困扰早期计算数学家数十年，其间矗立着两座必须敬畏的理论丰碑：

1. **守恒离散铁律（Lax–Wendroff 定理，1960）**：若对非守恒形式（如 $u_i^{n+1} = u_i^n - \frac{\Delta t}{\Delta x}u_i^n(u_i^n - u_{i-1}^n)$）直接作差分，哪怕网格加密到无穷细，数值激波也会以**错误的传播速度**行进！唯有建立在网格单元积分平均值 $\bar{\mathbf{U}}_i^n = \frac{1}{\Delta x}\int_{x_{i-1/2}}^{x_{i+1/2}} \mathbf{U}(x, t_n)\,dx$ 与界面数值通量对消（Telescoping Sum）之上的**守恒型有限体积格式**
   $$\frac{d\bar{\mathbf{U}}_i}{dt} = -\frac{\widehat{\mathbf{F}}_{i+1/2} - \widehat{\mathbf{F}}_{i-1/2}}{\Delta x}, \tag{14.54}$$
   才能由 Lax–Wendroff 定理严格保证：一旦有界收敛，极限必满足精确的 Rankine–Hugoniot 跳跃条件！（详见第 30 章 §30.1 与本章习题 14.7）。
2. **Godunov 一阶线性屏障定理（1959）与 WENO 非线性自适应破局**：中心差分或二阶 Lax–Wendroff 格式在激波两侧会激发出剧烈的非物理伪振荡（甚至令气体密度或压强跌破零导致声速 $\sqrt{\gamma p/\rho}$ 开出虚数当场崩溃！）；而一阶迎风/Lax–Friedrichs 格式虽单调无振荡，数值人工粘性却把接触间断抹成了宽达数十个网格的稀泥。1959 年 Sergei Godunov 证明了一条冷酷的定理：**任何保单调（不产生新极值伪振荡）的线性数值格式，其精度最高只能达到一阶 $O(\Delta x)$！**
   现代计算流体力学如何绕过 Godunov 定理？答案就在“**非线性**”三个字——哪怕求解线性平流方程，也要让插值重构权重依赖于局部解的光滑程度！由刘旭东、Stanley Osher、舒其望（Chi-Wang Shu）与广硕（Guang-Shan Jiang, 1996）奠定的**五阶加权本质无振荡格式（WENO-5）**堪称这一哲学的巅峰杰作：为了重构单元右界面值 $u_{i+1/2}^-$，WENO-5 同时考察包含 $x_i$ 的三个三点候选子模板 $S_0 = \{i-2, i-1, i\},\ S_1 = \{i-1, i, i+1\},\ S_2 = \{i, i+1, i+2\}$，计算每个子模板上重构二次多项式的离散 $H^1 + H^2$ 振荡能量——**光滑度指示子（Smoothness Indicators）** $\beta_0, \beta_1, \beta_2$：
   $$\beta_0 = \frac{13}{12}(v_{i-2} - 2v_{i-1} + v_i)^2 + \frac{1}{4}(v_{i-2} - 4v_{i-1} + 3v_i)^2, \quad \omega_r = \frac{\alpha_r}{\alpha_0 + \alpha_1 + \alpha_2}, \quad \alpha_r = \frac{d_r}{(\epsilon_{\text{weno}} + \beta_r)^2}. \tag{14.55}$$
   在光滑流区，$\beta_0 \approx \beta_1 \approx \beta_2 = O(\Delta x^2)$，非线性权重 $\omega_r$ 自动退化为理想线性组合权重 $(d_0, d_1, d_2) = (\frac{1}{10}, \frac{6}{10}, \frac{3}{10})$，三个三阶子模板合并拼出惊人的**五阶精度 $O(\Delta x^5)$**；而一旦某个子模板横跨激波或接触间断，对应的 $\beta_r = O(1) \gg 0$，分母 $(\epsilon_{\text{weno}} + \beta_r)^2$ 瞬间将该跨间断模板的权重 $\omega_r$ 压至 $O(\Delta x^4) \approx 0$，自动切换至完全避开悬崖的光滑侧模板，既刀锋般锐利又毫无吉布斯振荡！

以下给出精炼自包含的一维欧拉方程组精确 Riemann 求解器与特征分裂五阶 WENO-5 有限体积核心算法片段：

```python
import numpy as np

GAMMA = 1.4

def exact_euler_sod_star(rhoL=1.0, vL=0.0, pL=1.0, rhoR=0.125, vR=0.0, pR=0.1):
    """牛顿迭代精确求解一维理想气体欧拉方程组星区压强 p_* 与流速 v_* (式 14.52)"""
    cL, cR = np.sqrt(GAMMA * pL / rhoL), np.sqrt(GAMMA * pR / rhoR)

    def wave_phi_and_deriv(p, rho0, p0, c0):
        if p <= p0:  # 等熵稀疏波分支
            pr = p / p0
            phi = 2.0 * c0 / (GAMMA - 1.0) * (pr**((GAMMA - 1.0) / (2.0 * GAMMA)) - 1.0)
            dphi = (1.0 / (rho0 * c0)) * pr**(-(GAMMA + 1.0) / (2.0 * GAMMA))
        else:        # Rankine-Hugoniot 激波分支
            A = 2.0 / ((GAMMA + 1.0) * rho0)
            B = (GAMMA - 1.0) / (GAMMA + 1.0) * p0
            sq = np.sqrt(A / (p + B))
            phi = (p - p0) * sq
            dphi = sq * (1.0 - 0.5 * (p - p0) / (p + B))
        return phi, dphi

    p = max(1e-6, 0.5 * (pL + pR))
    for _ in range(20):
        fL, dfL = wave_phi_and_deriv(p, rhoL, pL, cL)
        fR, dfR = wave_phi_and_deriv(p, rhoR, pR, cR)
        res = fL + fR + (vR - vL)
        p -= res / (dfL + dfR)
        if abs(res) < 1e-13:
            break
    v_star = 0.5 * (vL - fL + vR + fR)
    return p, v_star

def weno5_reconstruct_plus(f):
    """Jiang-Shu 五阶 WENO 正向通量重构 f_{i+1/2}^+ (输入含左右各 3 层幽灵网格)"""
    vmm, vm, v0, vp, vpp = f[:-4], f[1:-3], f[2:-2], f[3:-1], f[4:]
    p0 = (2.0 * vmm - 7.0 * vm + 11.0 * v0) / 6.0
    p1 = (-vm + 5.0 * v0 + 2.0 * vp) / 6.0
    p2 = (2.0 * v0 + 5.0 * vp - vpp) / 6.0
    b0 = 13.0 / 12.0 * (vmm - 2.0 * vm + v0)**2 + 0.25 * (vmm - 4.0 * vm + 3.0 * v0)**2
    b1 = 13.0 / 12.0 * (vm - 2.0 * v0 + vp)**2 + 0.25 * (vm - vp)**2
    b2 = 13.0 / 12.0 * (v0 - 2.0 * vp + vpp)**2 + 0.25 * (3.0 * v0 - 4.0 * vp + vpp)**2
    eps = 1e-6
    a0, a1, a2 = 0.1 / (eps + b0)**2, 0.6 / (eps + b1)**2, 0.3 / (eps + b2)**2
    asum = a0 + a1 + a2
    return (a0 * p0 + a1 * p1 + a2 * p2) / asum

def euler_weno5_rhs(U, dx):
    """Lax-Friedrichs 全局通量分裂 + WENO-5 重构计算一维欧拉方程组空间半离散右端项"""
    U_ext = np.pad(U, ((0, 0), (3, 3)), mode="edge")
    rho = U_ext[0]
    v = U_ext[1] / rho
    p = (GAMMA - 1.0) * (U_ext[2] - 0.5 * rho * v**2)
    c = np.sqrt(GAMMA * p / rho)
    alpha = np.max(np.abs(v) + c)  # 全局最大特征波速包络
    F = np.array([rho * v, rho * v**2 + p, v * (U_ext[2] + p)])
    Fp, Fm = 0.5 * (F + alpha * U_ext), 0.5 * (F - alpha * U_ext)
    # 正通量向右迎风重构，负通量镜像翻转向左迎风重构
    F_hat = np.array([
        weno5_reconstruct_plus(Fp[m, :-1]) + weno5_reconstruct_plus(Fm[m, :0:-1])[::-1]
        for m in range(3)
    ])
    return -(F_hat[:, 1:] - F_hat[:, :-1]) / dx
```

配以三阶强稳定 SSP Runge–Kutta 时间积分运行上述求解器，仅用 $N = 200$ 个网格单元即可清晰分辨 Sod 激波管的左稀疏扇两处折角、中段接触间断与右端陡峭激波；将该框架利用维数分裂或二维 HLLC 通量推广至二维浅水方程组（14.53），更可逼真重现大坝瞬间决口后高速浅水洪峰迎面撞击下游方形桥墩时，在柱前激起一道壮观的**脱离弓形水跃（Detached Bow Hydraulic Jump）**并在柱后交织出斜交叉反射激波菱形网！

![图 14.8：欧拉 Sod 激波管精确解与 WENO-5 四场对比及二维浅水溃坝绕方柱弓形水跃模拟](./img/fig_14_8.png)

*图 14.8：高阶激波捕捉有限体积数值实验。(a1)–(a4) Sod 激波管在 $t = 0.20$ 时的密度 $\rho$、流速 $v$、压强 $p$ 与比内能 $e$ 四场对比，五阶 WENO-5 格式（$N=200$）在不产生伪振荡的前提下高保真解析出四台阶密度场与三台阶压强场；(b1)–(b2) 二维浅水圣维南溃坝洪水绕方形柱体演化（$t=0.85$）的三维自由水面高程与局部弗劳德数 $\mathrm{Fr}$ 分布（白色实线为临界声速线 $\mathrm{Fr}=1.0$），再现了与超音速钝头体绕流同构的脱离弓形水跃、亚临界驻点泡、角点膨胀扇及尾迹交叉斜激波。*

---

## 14.5 波相互作用几何与有界变差（BV）空间 Glimm 格式视野

### 14.5.1 非线性波的碰撞炼金术：同族激波追赶合并与异族波穿透折射

在 §14.4 中，我们彻底征服了单个阶跃初值在原点瞬间绽放的局部黎曼问题（自相似单中心波扇）。然而，真实世界的任意初值 $\mathbf{U}_0(x)$ 可以看作无数个紧邻微小阶跃的连续拼接：在 $t = 0^+$ 瞬间从不同空间位置发射出的激波、稀疏波与接触间断，很快就会在 $t > 0$ 的时空舞台上迎头相撞或追尾交汇！非线性波碰撞之后究竟会发生什么？

让我们用前面建立的 Lax 熵锥与相空间 Hugoniot 几何，解剖两类最基本的非线性波碰撞“炼金术”：

#### 1. 同族激波的必然追赶与气体三波分裂奇观

设在同一真非线性特征场（如欧拉方程组的右行第 3 族声学场）中，左后方有一道连接 $(\mathbf{U}_L, \mathbf{U}_M)$ 的 3-激波（速度 $s_L$），右前方有一道连接 $(\mathbf{U}_M, \mathbf{U}_R)$ 的同族 3-激波（速度 $s_R$）。**后面这道激波一定会追上前面那道激波吗？**
无需任何计算，直接串联两条 Lax 激波因果熵不等式（14.39）关于中间公共状态 $\mathbf{U}_M$ 的一侧：

$$s_L > \lambda_k(\mathbf{U}_M) > s_R \quad \Longrightarrow \quad s_L > s_R! \tag{14.56}$$

左激波对于中间介质 $\mathbf{U}_M$ 是**超音速追击者**（$s_L > \lambda_k(\mathbf{U}_M)$），而右激波对于同一中间介质 $\mathbf{U}_M$ 却是**亚音速逃逸者**（$\lambda_k(\mathbf{U}_M) > s_R$）！因此，后方同族激波追上前方同族激波是热力学因果律注定的宿命！

然而，追尾合并的一刹那，标量方程与欧拉方程组展现出了截然不同的物理深度：
- **标量守恒律（$m = 1$）**：左态 $u_L > u_M > u_R$，两道激波合并后干脆利落地融合成**唯一一道从 $u_L$ 跳至 $u_R$ 的更强激波**（传播速度介于 $s_L$ 与 $s_R$ 之间），空间总变差 $|u_L - u_M| + |u_M - u_R| = u_L - u_R$ 保持不变（若与稀疏波相遇则正负抵消导致总变差严格减小！）；
- **可压缩欧拉气体（$m = 3$）的惊奇反弹**：当管道中两道同向右行的空气激波（波强分别为 $\epsilon_1, \epsilon_2 > 0$）追尾合并时，只产生一道透射右行激波够吗？**绝对不够！** 回忆定理 14.3 与定理 14.8：单道激波引起的比熵跃升正比于波强的三次方！原先分两次压缩空气累积的总熵增正比于 $\epsilon_1^3 + \epsilon_2^3$；而合并后形成的一道总强度约为 $\epsilon_1 + \epsilon_2$ 的大激波，其单次猛烈压缩产生的熵增却正比于
  $$(\epsilon_1 + \epsilon_2)^3 = \epsilon_1^3 + \epsilon_2^3 + \underbrace{3\epsilon_1\epsilon_2(\epsilon_1 + \epsilon_2)}_{> 0 \text{（三阶曲率分岔缺口！）}} > \epsilon_1^3 + \epsilon_2^3!$$
  合并后的单道 Hugoniot 曲线 $S_3(\mathbf{U}_L)$ 与两步折线 $S_3(\mathbf{U}_M) \circ S_3(\mathbf{U}_L)$ 在相空间中因三阶曲率偏离而无法闭合成单点！为了严丝合缝配平压强、流速与比熵差，大自然在两道右行激波碰撞点处瞬间分裂出**三道新波**：一道更强的**透射右行 3-激波**、一道记录新旧气体比熵落差的**随流 2-接触间断**，以及一道微弱但确凿无疑的**反射左行 1-稀疏波**（强度 $O(\epsilon_1\epsilon_2(\epsilon_1+\epsilon_2))$）！

#### 2. 异族波的迎头穿透与二次散射耦合界

当一道快速的右行第 $j$ 族波（强度记为 $\gamma_j^-$）追上或迎头撞上一道慢速的第 $k$ 族波（$j > k$，强度记为 $\gamma_k^-$）时，由于在无穷小振幅极限下线性特征波彼此正交独立穿透（$\mathbf{l}_i^\top \mathbf{r}_j = \delta_{ij}$），利用定理 14.8 的隐函数光滑分解对碰撞点黎曼问题作二阶泰勒展开，Lax 与 Glimm 证出了统治波散射的核心局部交互估计：碰撞后向四周散射出去的 $m$ 族出射波强度 $(\gamma_1^+, \dots, \gamma_m^+)$ 满足**双线性二次耦合界**：

$$|\gamma_j^+ - \gamma_j^-| + |\gamma_k^+ - \gamma_k^-| + \sum_{i \neq j, k} |\gamma_i^+| \;\le\; C_0\,|\gamma_j^-|\,|\gamma_k^-|! \tag{14.57}$$

物理图景一目了然：两道异族波迎头相撞后，主体部分各自穿透对方继续前行（仅产生正比于对方波强的轨迹相位偏移），同时在碰撞点激发出强度仅为**两者振幅乘积阶 $O(|\gamma_j^-|\,|\gamma_k^-|)$** 的微弱次生反射波！

### 14.5.2 有界变差空间 $BV(\mathbb{R})$、Glimm 随机网格格式与二次交互势抵消奇迹

现在我们站在了双曲守恒律方程组全局存在性理论的险峰之上。对于一般初值 $\mathbf{U}_0(x)$，我们应该在哪个函数空间里寻找全局弱解？

首先，第三卷第 11–13 章在椭圆与线性波动方程中大放异彩的 $L^2$ 型 **Sobolev 空间 $H^k(\mathbb{R})$ 在激波面前全军覆没**！因为一道普通的阶跃激波函数 $\operatorname{sgn}(x)$，其导数是 Dirac 测度 $\delta_0 \notin L^2$，甚至连临界分数阶空间 $H^{1/2}(\mathbb{R})$ 都进不去；反之，能容纳跳跃间断的最天然舞台，是允许一阶分布导数为有限有符号 Radon 测度的**有界变差函数空间（Space of Bounded Variation）**！

**定义 14.5（一维有界变差空间 $BV(\mathbb{R}; \mathbb{R}^m)$）** 称函数 $\mathbf{U} : \mathbb{R} \to \mathbb{R}^m$ 具有有界总变差，若其在所有有限空间分割点列 $-\infty < x_0 < x_1 < \cdots < x_N < +\infty$ 上的相邻跳跃绝对值之和一致有界：

$$\operatorname{TV}(\mathbf{U}) := \sup_{N \ge 1,\ x_0 < \cdots < x_N} \sum_{i=1}^N \big|\mathbf{U}(x_i) - \mathbf{U}(x_{i-1})\big| < +\infty. \tag{14.58}$$

记 $BV(\mathbb{R}; \mathbb{R}^m) := \{ \mathbf{U} \in L^\infty(\mathbb{R}; \mathbb{R}^m) : \operatorname{TV}(\mathbf{U}) < +\infty \}$（或要求无穷远归零属于 $L^1$）。根据经典的 **Helly 选择紧性定理**（恰如 Rellich–Kondrachov 紧嵌入在 $W^{1,1}$ 边界上的测度延拓！），任何满足 $\|\mathbf{U}^\Delta\|_{L^\infty} + \operatorname{TV}(\mathbf{U}^\Delta) \le C$ 一致有界的近似函数序列，必存在子列在 $L^1_{\text{loc}}(\mathbb{R})$ 中强收敛且处处逐点收敛于某个极限函数 $\mathbf{U} \in BV$！

然而，把式（14.57）放进 $BV$ 空间一看，一朵乌云瞬间笼罩头顶：在标量方程中，Kružkov $L^1$ 平移收缩性直接白送了 $\operatorname{TV}(u(\cdot, t)) \le \operatorname{TV}(u_0)$ 单调不增；但在 $m \times m$ 方程组中，式（14.57）警告我们——**每一次异族波碰撞或同族激波合并，都会凭空新添出 $+C_0 |\gamma_j^-|\,|\gamma_k^-|$ 的次生反射波，令线性总波强 $L(t) := \sum_\alpha |\gamma_\alpha| \asymp \operatorname{TV}(\mathbf{U}(\cdot, t))$ 向上增长！** 随着网格不断加密（$\Delta x, \Delta t \downarrow 0$），有限时间内会发生无穷多次波与波的连环碰撞反射，这些正增量的无穷级数会不会像复利滚雪球一样把总变差 $\operatorname{TV}(\mathbf{U}(\cdot, t))$ 引爆至 $+\infty$？！

1965 年，年仅 30 岁的 James Glimm 发表了震动数学界的旷世杰作，用两招神乎其技的构造一举制服了无穷次非线性波散射，创立了双曲守恒律方程组全局存在性的第一座里程碑：

**定理 14.9（Glimm 小总变差全局熵弱解存在性定理，1965）** 设严格双曲守恒律方程组（14.35）的每一个特征场均是真非线性或线性退化的。给定常平衡背景态 $\bar{\mathbf{U}} \in \mathcal{O}$，存在充分小的正常数 $\delta_0 > 0$ 与常数 $C > 0$，使得对**任意满足初始总变差充分小**

$$\operatorname{TV}(\mathbf{U}_0) < \delta_0 \tag{14.59}$$

的初值 $\mathbf{U}_0$（其中 $\lim_{x\to -\infty}\mathbf{U}_0(x) = \bar{\mathbf{U}}$），Cauchy 问题在**全时间 $t \in [0, +\infty)$** 上存在全局分布熵弱解 $\mathbf{U}(x, t)$，且其空间总变差在全宇宙时间里永远受初值线性控制，绝不爆破：

$$\sup_{t \ge 0} \operatorname{TV}\big(\mathbf{U}(\cdot, t)\big) + \sup_{x \in \mathbb{R},\ t \ge 0} |\mathbf{U}(x, t) - \bar{\mathbf{U}}| \;\le\; C\,\operatorname{TV}(\mathbf{U}_0), \qquad \big\|\mathbf{U}(\cdot, t) - \mathbf{U}(\cdot, s)\big\|_{L^1(\mathbb{R})} \le C'\,\operatorname{TV}(\mathbf{U}_0)\,|t - s|. \tag{14.60}$$

**【证明几何策略：随机采样不涂抹 + 二次交互势 $\mathcal{Q}$ 的“未来碰撞预提存款”魔术】**
Glimm 的证明蕴含着两个令人拍案叫绝的几何创见：

1. **第一招（随机选择步斩断人工扩散拆分）**：如果像普通有限体积法那样在每个时间步末把网格内的解取空间平均，一道接触间断或激波被平均成新台阶后，下一步又会向反方向分裂出无数虚假的数值次生小波，彻底搅乱真实波强统计！Glimm 反其道而行之：在交错空间网格 $x_i = i\Delta x$ 上精确解出互不相交（受 CFL 条件 $\frac{\lambda_{\max}\Delta t}{\Delta x} \le \frac{1}{2}$ 隔离）的局部黎曼扇后，不取平均值，而是在区间 $(-1, 1)$ 内预先抽取一列均匀遍历随机数 $\{\theta_n\}_{n=1}^\infty$，直接在采样点 $x_i + \theta_n \Delta x$ 处**点态抓取精确值作为下一时间层的分片常数**！这样每一道激波与接触间断永远保持零厚度锋利跳跃，且以概率 $1$（或对任意 equidistributed 拟随机序列如 van der Corput 二进制反转序列）在 $\Delta x \downarrow 0$ 时精确抵消采样漂移收敛于真弱解！
2. **第二招（Glimm 二次波交互势 $\mathcal{Q}$ 驯服非单调增长）**：为什么线性总波强 $L(t) = \sum_\alpha |\gamma_\alpha|$ 会偶尔上升？因为两道原本相向而行的波相遇撞出了火花！但请换一个视角思考：**这两道异族波在全时间里最多只能迎头相撞一次**——一旦它们穿过彼此背道而驰，它们这辈子就再也不会第二次相撞了！
   于是 Glimm 在任意类空网格折线 $J$（横截切割整个时空网格的折线）上，把所有尚未碰撞但未来注定要相撞的波对收集为**逼近波对集 $\mathcal{A}(J)$（Approaching Waves）**：若位于左侧的波 $\alpha$（属第 $j$ 族）与位于右侧的波 $\beta$（属第 $k$ 族）满足（i）**异族相向逼近** $j > k$，或（ii）**同族追尾压缩** $j = k$ 且两者中至少有一道是压缩激波（$\gamma_\alpha < 0$ 或 $\gamma_\beta < 0$），则记 $(\alpha, \beta) \in \mathcal{A}(J)$。由此定义**线性总波强 $L(J)$** 与**二次波交互势（Quadratic Wave Interaction Potential）$\mathcal{Q}(J)$**：

   $$L(J) := \sum_{\alpha \in J} |\gamma_\alpha|, \qquad \mathcal{Q}(J) := \sum_{(\alpha, \beta) \in \mathcal{A}(J)} |\gamma_\alpha|\,|\gamma_\beta| \;\le\; \big(L(J)\big)^2! \tag{14.61}$$

让我们亲眼见证当网格折线 $J_1$ 向上翻越仅仅一个基本菱形网格单元 $\Diamond$（其中左侧入射波簇 $\{\gamma_\alpha^-\}$ 与右侧入射波簇 $\{\gamma_\beta^-\}$ 交汇碰撞，产生出射波簇 $\{\gamma_i^+\}$）演变为新折线 $J_2$ 时，李雅普诺夫组合泛函 $\mathcal{F}(J) := L(J) + K_0\,\mathcal{Q}(J)$ 的惊天逆转：
- 定义这一个菱形内的碰撞总交互量为 $D(\Diamond) := \sum_{(\alpha, \beta) \in \mathcal{A}_{\Diamond}} |\gamma_\alpha^-|\,|\gamma_\beta^-|$（其中 $\mathcal{A}_\Diamond$ 为在菱形内交汇的逼近入射波对）。由精细二次散射界（14.57），线性总波强的增量至多为：
  $$L(J_2) - L(J_1) \;\le\; C_0\,D(\Diamond).$$
- 与此同时，考察二次交互势 $\mathcal{Q}$ 的变化！原本属于 $\mathcal{A}(J_1)$ 并在菱形 $\Diamond$ 内相撞的每一对逼近波 $(\alpha, \beta) \in \mathcal{A}_\Diamond$，穿过菱形顶盖 $J_2$ 后已经完成了历史性交错，**彻底退出了逼近波对名单**，从而使 $\mathcal{Q}$ **净减少一整份 $-D(\Diamond)$**！虽然菱形内新激发出的 $O(C_0 D(\Diamond))$ 微小次生波可能与菱形外部整条折线 $J_1$ 上其余旁观波（总强度不超过 $L(J_1)$！）结成新的潜在逼近对，但这部分新增交互势至多仅为 $C_0 D(\Diamond) \cdot L(J_1)$！因此：
  $$\mathcal{Q}(J_2) - \mathcal{Q}(J_1) \;\le\; -D(\Diamond) + C_0\,L(J_1)\,D(\Diamond) = -\big(1 - C_0 L(J_1)\big)\,D(\Diamond)! \tag{14.62}$$
- 现在，取固定大权重常数 **$K_0 := 2 C_0$**，考察 **Glimm 非线性总能量泛函 $\mathcal{F}(J) := L(J) + 2 C_0\,\mathcal{Q}(J)$**！只要初始总变差充分小使得归纳假设 $C_0 L(J_1) \le \frac{1}{2}$ 成立，式（14.62）即保证 $\mathcal{Q}(J_2) - \mathcal{Q}(J_1) \le -\frac{1}{2}D(\Diamond)$，两式加权相加瞬间得出：

  $$\mathcal{F}(J_2) - \mathcal{F}(J_1) = \big(L(J_2) - L(J_1)\big) + 2 C_0\,\big(\mathcal{Q}(J_2) - \mathcal{Q}(J_1)\big) \;\le\; C_0 D(\Diamond) + 2C_0\left(-\frac{1}{2}D(\Diamond)\right) = 0! \tag{14.63}$$

**$\mathcal{F}(J_2) \le \mathcal{F}(J_1)$——严格单调非增！** 每一次碰撞虽然让“现金账户”$L(J)$ 小涨了 $+C_0 D(\Diamond)$，却提前从“未来碰撞预提准备金账户”$2C_0 \mathcal{Q}(J)$ 里核销掉了至少两倍的 $-2C_0 \cdot \frac{1}{2}D(\Diamond)$！由归纳法，在初始时刻 $t = 0$，只要 $\operatorname{TV}(\mathbf{U}_0)$ 充分小，就有 $\mathcal{F}(J_0) = L(J_0) + 2C_0 \mathcal{Q}(J_0) \le L(J_0) + 2C_0 L(J_0)^2 \le \frac{1}{2C_0}$，从而在未来一切时刻的类空折线 $J$ 上永远保持 $L(J) \le \mathcal{F}(J) \le \mathcal{F}(J_0) \le 2 L(J_0)$！无穷次反射级联爆破的噩梦被一个二次泛函彻底封印！

> **【现代前沿鸟瞰：从一维圆满闭环到高维湍流深渊】**
> 沿着 Glimm 开辟的 $BV$ 道路，双曲守恒律方程组在随后四十年里迎来了一维理论的辉煌收官，同时也撞上了高维空间的惊涛骇浪：
> 1. **一维 $L^1$ 唯一性与消失粘性大一统**：Glimm 定理解决了存在性，却留下了“同一个小 $BV$ 初值是否具有唯一熵弱解”以及“真正的抛物粘性组 $\partial_t\mathbf{U}^\varepsilon + \partial_x\mathbf{F}(\mathbf{U}^\varepsilon) = \varepsilon\partial_x^2\mathbf{U}^\varepsilon$ 当 $\varepsilon \downarrow 0$ 时是否真的收敛（因为粘性涂抹破坏了局部黎曼解结构！）”两大世纪难题。1995–1999 年，Alberto Bressan 偕刘太平（Tai-Ping Liu）、杨彤（Tong Yang）构造精巧的局部波前追踪权泛函，成功证明了一维严格双曲系统熵弱解构成全局唯一的 **$L^1$ Lipschitz 连续标准黎曼半群（Standard Riemann Semigroup）**；2005 年，Stefano Bianchini 与 Alberto Bressan 在《数学年刊》（*Annals of Mathematics*）发表长篇巨著，借中心流形精细分解粘性行波交互，历史性地证出了全耦合粘性双曲方程组当 $\varepsilon \downarrow 0$ 时的全局 $BV$ 一致界与强收敛定理！
> 2. **高维空间（$n \ge 2$）的突变警钟**：一旦踏入二维与三维空间（如真实天空中的三维可压缩欧拉绕流），奇迹戛然而止！Jeffrey Rauch（1986）证明，在 $n \ge 2$ 维非线性双曲方程组中，除非流场满足苛刻的交换对易条件，**空间 $BV(\mathbb{R}^n)$ 范数在任意小初值下均会瞬间失控失效**（弯曲激波阵面的几何聚焦与马赫杆三波点 Mach Stem 激发出开尔文—亥姆霍兹滑移涡片！）。更震撼的是，Camillo De Lellis 与 László Székelyhidi Jr.（2010）运用**凸积分（Convex Integration）**方法证明：对于二维和三维可压缩等熵欧拉方程组，哪怕强行加上全部经典局部热力学熵不等式 $\partial_t \eta(\mathbf{U}) + \nabla\cdot\mathbf{q}(\mathbf{U}) \le 0$，依然存在**无穷多组从同一个光滑压缩初值分岔出去的病态振荡熵弱解**！高维激波、涡片与微尺度湍流的终极筛选准则，至今仍是二十一世纪数学物理最激动人心的未解新疆域（详见第 20 章 §20.5）。

![图 14.9：同族气体激波追赶合并三波分裂与 Glimm 随机菱形网格二次交互势抵消几何](./img/fig_14_9.png)

*图 14.9：非线性双曲方程组的波相互作用物理与 Glimm $BV$ 全局稳定几何。(a) 数值纹影图（$|\partial_x \rho|$）捕捉两道同向右行空气激波 $S_3^{(1)}, S_3^{(2)}$ 在 $P_c$ 处追尾合并瞬间，因三阶 Hugoniot 熵分岔而同时诞生透射强激波 $S_3^{\text{trans}}$、随流接触间断 $C_2$ 与反射稀疏波扇 $R_1^{\text{refl}}$；(b) Glimm 格式通过交错网格随机采样点 $x_i+\theta_n\Delta x$ 避免数值涂抹，并利用逼近波对穿过菱形 $\Diamond$ 时核销二次交互势 $\mathcal{Q}(J)$ 压制碰撞散射增量（$\Delta\mathcal{F} = \Delta L + 2C_0\Delta\mathcal{Q} \le 0$），确立全局 $BV$ 有界性。*

---

## 本章小结：物理—几何—分析对照表

本章见证了一阶非线性偏微分方程在越过特征折叠悬崖后的浴火重生。我们将本章贯穿始终的物理模型、几何图景与核心数学定理浓缩于下表：

| 核心议题 | 物理原型锚点 | 核心几何结构 | 严格分析载体与主定理 |
| :--- | :--- | :--- | :--- |
| **分布弱解与跳跃平衡** (`§14.1`) | 水槽圆形水跃、急刹追尾车流锋面 | 时空超曲面 $\Sigma$ 药盒散度对消；通量曲线 $y = f(u)$ 上的**连接弦割线斜率**；多值翻折回环竖直削峰填谷 $A_{\text{crest}} = A_{\text{trough}}$ | $L^\infty$ 探针分部积分（定义 14.1）；**Rankine–Hugoniot 公式** $\dot{s} = \frac{[f(u)]}{[u]}$（定理 14.1）；**Whitham 等面积法则**（定理 14.2） |
| **时间箭头与熵筛选唯一性** (`§14.2`) | $0.1\,\mu\mathrm{m}$ 空气激波层分子粘性摩擦产热；红绿灯膨胀车流 | 粘性相流异宿轨道单向连接；特征线**双向冲入激波线湮灭**的 Lax 因果熵锥；双倍时空对角坍缩与截头因果光锥 | 消失粘性反常耗散导出凸熵不等式 $\partial_t\eta + \partial_x q \le 0$；**Lax 熵条件** $f'(u_-) > \dot{s} > f'(u_+)$ 与三阶熵增 $|[u]|^3$（定理 14.3）；**Kružkov 绝对值熵 $|u-k|$ 全局 $L^1$ 收缩定理**（定理 14.4） |
| **非凸复合波与大时间渐近律** (`§14.3`) | 多孔砂岩水驱采油 Buckley–Leverett 渗流；超音速战机双响音爆 | 通量图像下方/上方紧绷橡皮筋（**下凸包 $f_\smile$ / 上凹包 $f_\frown$**）切线架桥；膨胀特征斜率上限 $\frac{1}{\theta t}$ 与锯齿三角吸引子 | **Oleinik 弦条件与凸包黎曼构造**（定理 14.5，水驱前缘精确解 $u_* = \sqrt{\frac{\mu}{1+\mu}}$）；**Oleinik 单侧 Lipschitz 磨光估计**（定理 14.6）；**普适 N-波 $t^{-1/2}$ 衰变律**（定理 14.7） |
| **双曲方程组与欧拉激波管** (`§14.4`) | 可压缩气体 Sod 激波管；二维浅水溃坝洪水绕柱水跃 | 真非线性场（$\nabla\lambda_k\cdot\mathbf{r}_k \neq 0$）vs 线性退化接触场（$\nabla\lambda_k\cdot\mathbf{r}_k \equiv 0$）；$R_k$ 与 $S_k$ 曲线 **$C^2$ 二阶密切**；$(p, v)$ 平面双单调横截交点 | **Lax 二阶曲率吻合定理**（定理 14.8）；理想气体欧拉三波星区精确拼接与核爆 $\frac{\gamma+1}{\gamma-1}=6$ 极限压缩比；守恒有限体积与五阶非线性自适应 **WENO-5** 格式 |
| **波碰撞散射与 $BV$ 全局理论** (`§14.5`) | 双激波追赶合并产生接触间断与反射稀疏波 | 交错网格随机采样零涂抹推进；类空折线翻越菱形单元核销逼近波对势能 $\Delta(L + 2C_0\mathcal{Q}) \le 0$ | 有界变差空间 $BV(\mathbb{R})$ Helly 紧性；**Glimm 小总变差全局弱解存在性定理**（定理 14.9）；Bressan $L^1$ 半群与高维凸积分非唯一性边界 |

**通往下游章节的桥梁**：
- 若将一维标量守恒律的解沿空间积分定义势函数 $v(x, t) := \int_{-\infty}^x u(y, t)\,dy$，则 $u = \partial_x v$ 的跳跃激波恰恰变成势函数 $v$ 的连续**不可微折角（Kink）**，而方程 $\partial_t u + \partial_x f(u) = 0$ 直接化归为下一章**第 15 章：Hamilton–Jacobi 方程与粘性解**的核心主角 $\partial_t v + f(\partial_x v) = 0$！Kružkov 熵解与 Crandall–Lions 探针粘性解由此建立起壮丽的微分—积分对偶；
- 令可压缩气体马赫数 $\mathrm{Ma} \to 0$（声速 $c \to \infty$），声波被推向无穷快平衡，可压缩欧拉方程组退化为**第 19 章不可压缩欧拉涡量测地线方程**与**第 20 章 Navier–Stokes 湍流方程**；而欧拉方程与 Navier–Stokes 方程本身如何从亿万刚球分子碰撞的微观动理学严格涌现，将在**第 28 章 §28.3（Boltzmann 流体极限）**揭晓；
- 本章的守恒有限体积离散哲学与时间因果序，还将在**第 30 章 §30.1（CFL 因果锥与修正方程）**及**第 31 章 §31.2（为什么朴素 PINNs 捕捉陡峭激波会因低频谱偏差惨败，以及如何用因果训练与神经算子破局）**中发挥决定性指导作用。

---

## 精选分层习题

### 一、物理建模与解析求解

**习题 14.1（非守恒代数变形的激波速度分歧与三角脉冲等面积衰变）**
（1）设 $u(x,t) > 0$ 在光滑区满足无粘 Burgers 方程 $\partial_t u + u\partial_x u = 0$。对任意正整数 $p \ge 1$，验证光滑解恒满足守恒形式 $\partial_t(u^p) + \partial_x\left(\frac{p}{p+1}u^{p+1}\right) = 0$。现给定黎曼阶跃初值 $u_0(x) = 2\ (x < 0),\ u_0(x) = 1\ (x > 0)$，求对应第 $p$ 种守恒形式的弱解激波速度 $\dot{s}_p$，并计算 $\lim_{p \to \infty} \dot{s}_p$，从几何割线角度解释为何不同守恒形式给出截然不同的激波运动。
（2）对标准 Burgers 方程 $\partial_t u + \partial_x(\frac{1}{2}u^2) = 0$，给定紧支对称三角帐篷初值 $u_0(x) = \max(0, 1 - |x|)$。求经典光滑解发生梯度爆破的精确时刻 $T_*$ 与爆破位置 $x_*$，并利用定理 14.2 的 Whitham 等面积法则（或特征线耦合 Rankine–Hugoniot ODE）求出一切 $t > T_*$ 时刻的精确熵解 $u(x,t)$ 与激波轨迹 $s(t)$。

> **【思路提示】** （1）令守恒变量为 $w = u^p$，通量为 $g(w) = \frac{p}{p+1}w^{(p+1)/p}$，由定理 14.1 得 $\dot{s}_p = \frac{p}{p+1}\frac{2^{p+1} - 1}{2^p - 1}$；当 $p=1$ 时 $\dot{s}_1 = \frac{3}{2}$，当 $p=2$ 时 $\dot{s}_2 = \frac{14}{9}$，当 $p \to \infty$ 时高次幂放大高振幅权重使 $\dot{s}_p \to 2 = u_-$。（2）右斜坡 $[-0, 1]$ 斜率为 $-1$，故所有右支特征线在 $T_* = 1,\ x_* = 1$ 处同时汇聚成激波！在 $t > 1$ 时，左斜坡 $[-1, 0]$ 张开为从 $x = -1$ 出发的线性稀疏斜坡 $u(x,t) = \frac{x + 1}{t + 1}$，总质量恒为 $\int_{-1}^1 u_0\,dx = 1$，令底宽 $(s(t) + 1)$、高 $\frac{s(t)+1}{t+1}$ 的直角三角形面积等于 $1$，立得 $s(t) = \sqrt{2(t + 1)} - 1\ (t \ge 1)$！

**习题 14.2（交通流红绿灯周期切换：稀疏扇与停车激波的追逐战）**
考虑第 2 章 §2.3 的 Lighthill–Whitham–Richards（LWR）高速公路单车道模型 $\partial_t \rho + \partial_x\big(\rho v_{\max}(1 - \rho / \rho_{\max})\big) = 0$。作无量纲变换 $u = 1 - 2\rho / \rho_{\max} \in [-1, 1]$（注意满载堵死 $\rho = \rho_{\max}$ 对应 $u = -1$，空路畅通 $\rho = 0$ 对应 $u = +1$）。设路口 $x = 0$ 处红灯早已积压了半无限长满载车队（$x < 0$ 处 $\rho = \rho_{\max}$，$x > 0$ 处无车 $\rho = 0$）。在 $t = 0$ 时刻绿灯亮起放行，持续时长 $T_g > 0$ 后在 $t = T_g$ 时刻红灯再次亮起（即在 $x = 0^-$ 处重新施加零通量堵死边界 $\rho(0^-, t) = \rho_{\max}$）。求 $t > T_g$ 后路口上游 $x < 0$ 处向上游倒退传播的二次排队停车激波轨迹 $x = s_{\text{back}}(t)$！

> **【思路提示】** 在绿灯期 $0 < t \le T_g$，车流密度展现为中心稀疏扇 $\rho(x,t) = \frac{\rho_{\max}}{2}\left(1 - \frac{x}{v_{\max} t}\right)\ (|x| \le v_{\max} t)$。在 $t = T_g$ 红灯落闸瞬间，$x = 0$ 左侧紧邻的新排队满载区（$\rho_- = \rho_{\max}$，通量 $0$）撞上正在通过路口的稀疏车流 $\rho_+(x,t) = \frac{\rho_{\max}}{2}\left(1 - \frac{x}{v_{\max} t}\right)$（向右看注意左右方向：$x < s_{\text{back}}(t)$ 为稀疏流，右侧 $s_{\text{back}}(t) < x < 0$ 为静止满载排队区 $\rho = \rho_{\max}$！）。代入通量 $f(\rho) = v_{\max}\rho(1 - \rho/\rho_{\max})$ 的 Rankine–Hugoniot 方程 $\dot{s}_{\text{back}}(t) = \frac{0 - f(\rho_-(s_{\text{back}}, t))}{\rho_{\max} - \rho_-(s_{\text{back}}, t)} = -v_{\max}\frac{\rho_-}{\rho_{\max}} = -\frac{v_{\max}}{2}\left(1 - \frac{s_{\text{back}}}{v_{\max} t}\right)$，此为一阶线性欧拉型 ODE $\dot{s}_{\text{back}} - \frac{s_{\text{back}}}{2t} = -\frac{v_{\max}}{2}$，配初值 $s_{\text{back}}(T_g) = 0$ 积分即得精确排队尾端轨迹 $s_{\text{back}}(t) = -v_{\max}\big(t - \sqrt{T_g t}\big)\ (t \ge T_g)$！

**习题 14.3（厨房水槽水跃的共轭水深与机械能水头损失定理）**
一维水平光滑渠道中的无粘浅水圣维南方程组为 $\partial_t h + \partial_x(h v) = 0$ 与 $\partial_t(h v) + \partial_x\big(h v^2 + \frac{1}{2}g h^2\big) = 0$，其中 $h(x,t) > 0$ 为水深，$v(x,t)$ 为流速，$g > 0$ 为重力加速度。
（1）证明在光滑流区，单位质量流体的机械能守恒律自动导出 $\partial_t E_{\text{sw}} + \partial_x Q_{\text{sw}} = 0$，其中凸能量密度 $E_{\text{sw}}(h, hv) := \frac{1}{2}h v^2 + \frac{1}{2}g h^2$，能量通量 $Q_{\text{sw}} := h v\left(\frac{1}{2}v^2 + g h\right)$。
（2）考察一道静止驻定水跃（$\dot{s} = 0$，$x < 0$ 上游状态 $(h_-, v_-)$ 满足 $v_- > 0$，$x > 0$ 下游状态 $(h_+, v_+)$）。利用质量与动量两条 Rankine–Hugoniot 条件导出上游弗劳德数 $\mathrm{Fr}_- := \frac{v_-}{\sqrt{g h_-}}$ 与水深比 $\frac{h_+}{h_-}$ 的 Bélanger 关系式；再将结果代入跨间断机械能通量差 $[Q_{\text{sw}}] = Q_{\text{sw}}(h_+, v_+) - Q_{\text{sw}}(h_-, v_-)$，严格证明：
$$[Q_{\text{sw}}] = -\frac{g\,q_0\,(h_+ - h_-)^3}{4 h_- h_+}, \qquad (q_0 := h_- v_- = h_+ v_+ > 0),$$
从而论证物理热力学能量耗散 $[Q_{\text{sw}}] < 0$ **当且仅当**水从薄而快的超临界流跳向厚而慢的亚临界流（$h_+ > h_- \iff \mathrm{Fr}_- > 1$）！

> **【思路提示】** （1）验证海森矩阵 $D^2_{(h, m)} E_{\text{sw}} = \begin{pmatrix} g + v^2/h & -v/h \\ -v/h & 1/h \end{pmatrix}$ 迹与行列式（$= g/h > 0$）全正，故 $E_{\text{sw}}$ 是守恒变量 $(h, m=hv)$ 的严格凸熵！（2）在 $\dot{s}=0$ 下，$h_- v_- = h_+ v_+ = q_0$ 且 $\frac{q_0^2}{h_-} + \frac{1}{2}g h_-^2 = \frac{q_0^2}{h_+} + \frac{1}{2}g h_+^2$。移项分解因式解出 $q_0^2 = \frac{1}{2}g h_- h_+(h_- + h_+)$，代入 $\mathrm{Fr}_-^2 = \frac{q_0^2}{g h_-^3} = \frac{1}{2}\frac{h_+}{h_-}\left(1 + \frac{h_+}{h_-}\right)$ 求正根即得 Bélanger 公式；再算 $[Q_{\text{sw}}] = q_0\left[\frac{q_0^2}{2}\left(\frac{1}{h_+^2} - \frac{1}{h_-^2}\right) + g(h_+ - h_-)\right]$，将 $q_0^2 = \frac{1}{2}g h_- h_+(h_- + h_+)$ 代入通分，立方因子 $-(h_+ - h_-)^3$ 水落石出！

---

### 二、几何结构与先验估计证明

**习题 14.4（Rankine–Hugoniot 条件对黎曼不变量与热力学熵的三阶保护效应）**
在定理 14.8 的严格双曲系统框架下（$\nabla\lambda_k\cdot\mathbf{r}_k \equiv 1$），设 $w(\mathbf{U})$ 是第 $k$ 族波的任意一个光滑广义黎曼不变量（即在 $\mathcal{O}$ 上恒满足 $\nabla_{\mathbf{U}} w(\mathbf{U}) \cdot \mathbf{r}_k(\mathbf{U}) \equiv 0$），且设 $(\eta(\mathbf{U}), q(\mathbf{U}))$ 是该方程组的一组严格凸熵—熵通量对（$D^2\eta > 0,\ \nabla q^\top = \nabla\eta^\top D\mathbf{F}$）。
（1）证明沿着从锚点 $\mathbf{U}_0$ 出发的第 $k$ 支激波 Hugoniot 曲线 $\tilde{\mathbf{S}}_k(\tau)\ (\tau \le 0)$，黎曼不变量的跃变量在 $\tau = 0$ 处一阶、二阶导数全为零：$w(\tilde{\mathbf{S}}_k(\tau)) - w(\mathbf{U}_0) = O(|\tau|^3)$。
（2）定义沿 Hugoniot 曲线的熵产生率 $E(\tau) := q(\tilde{\mathbf{S}}_k(\tau)) - q(\mathbf{U}_0) - s_k(\tau)\big(\eta(\tilde{\mathbf{S}}_k(\tau)) - \eta(\mathbf{U}_0)\big)$。对关系式 $\mathbf{F}(\tilde{\mathbf{S}}_k(\tau)) - \mathbf{F}(\mathbf{U}_0) = s_k(\tau)(\tilde{\mathbf{S}}_k(\tau) - \mathbf{U}_0)$ 求导左乘 $\nabla\eta(\tilde{\mathbf{S}}_k(\tau))^\top$，严格证明著名的 **Lax 三阶激波熵耗散公式**：
$$E(0) = E'(0) = E''(0) = 0, \qquad E'''(0) = \frac{1}{2}\,\mathbf{r}_k(\mathbf{U}_0)^\top D^2\eta(\mathbf{U}_0)\,\mathbf{r}_k(\mathbf{U}_0) > 0,$$
即对压缩激波 $\tau < 0$，必有 $E(\tau) = \frac{1}{12}(\mathbf{r}_k^\top D^2\eta\,\mathbf{r}_k)\,\tau^3 + O(|\tau|^4) < 0$！

> **【思路提示】** （1）沿稀疏波积分曲线 $\tilde{\mathbf{R}}_k(\tau)$ 恒有 $w(\tilde{\mathbf{R}}_k(\tau)) \equiv w(\mathbf{U}_0)$，结合定理 14.8 的 $|\tilde{\mathbf{S}}_k(\tau) - \tilde{\mathbf{R}}_k(\tau)| = O(|\tau|^3)$ 及 $w$ 的局部 Lipschitz 性，一行即证！（2）对 $E(\tau)$ 求导，利用 $\nabla q(\tilde{\mathbf{S}}_k)^\top \tilde{\mathbf{S}}_k' = \nabla\eta(\tilde{\mathbf{S}}_k)^\top \mathbf{A}(\tilde{\mathbf{S}}_k)\tilde{\mathbf{S}}_k'$ 与对 RH 方程求导所得 $\mathbf{A}(\tilde{\mathbf{S}}_k)\tilde{\mathbf{S}}_k' = s_k'(\tilde{\mathbf{S}}_k - \mathbf{U}_0) + s_k \tilde{\mathbf{S}}_k'$ 代入消去 $s_k \nabla\eta^\top \tilde{\mathbf{S}}_k'$，立得极简导数恒等式：$E'(\tau) = s_k'(\tau)\Big[ \nabla\eta(\tilde{\mathbf{S}}_k(\tau))^\top\big(\tilde{\mathbf{S}}_k(\tau) - \mathbf{U}_0\big) - \big(\eta(\tilde{\mathbf{S}}_k(\tau)) - \eta(\mathbf{U}_0)\big) \Big]$！方括号内正是凸函数 $\eta$ 在 $\tilde{\mathbf{S}}_k(\tau)$ 处对 $\mathbf{U}_0$ 的一阶泰勒余项 $\frac{1}{2}\tau^2 \mathbf{r}_k^\top D^2\eta\,\mathbf{r}_k + O(|\tau|^3)$，乘上定理 14.8 已证的 $s_k'(0) = \frac{1}{2}$，即得 $E'(\tau) = \frac{1}{4}(\mathbf{r}_k^\top D^2\eta\,\mathbf{r}_k)\tau^2 + O(|\tau|^3)$，积分即证！

**习题 14.5（Hopf–Lax–Oleinik 显式变分公式与第 15 章微分对偶预告）**
设一维通量 $f \in C^2(\mathbb{R})$ 一致严格凸（$f''(u) \ge \theta > 0$）且超线性增长，记其 Legendre–Fenchel 凸共轭函数为 $f^*(v) := \sup_{u \in \mathbb{R}}\big\{ u v - f(u) \big\}$（注意 $(f^*)' = (f')^{-1}$！）。给定 $u_0 \in L^\infty(\mathbb{R})$，令初始原函数 $U_0(y) := \int_0^y u_0(\xi)\,d\xi$，考察 Hopf–Lax 下包络函数（回顾第 3 章 §3.4）：
$$U(x, t) := \min_{y \in \mathbb{R}} \left\{ U_0(y) + t\,f^*\!\left(\frac{x - y}{t}\right) \right\}, \qquad (t > 0).$$
证明：（1）对每个固定的 $(x, t)$，使上式取极小值的最左脚点 $y_-(x,t)$ 与最右脚点 $y_+(x,t)$ 关于 $x$ 均单调非减（几何上对应向后广义特征线永不相交！）；（2）在 $y_-(x,t) = y_+(x,t) =: y_*(x,t)$ 的几乎处处可微点上，斜率函数 $u(x, t) := \partial_x U(x, t) = (f')^{-1}\!\left(\frac{x - y_*(x,t)}{t}\right)$ 满足 Oleinik 单侧斜率界（14.31）及守恒律 $\partial_t u + \partial_x f(u) = 0$，而在 $y_-(x,t) < y_+(x,t)$ 的极小值双解跳跃点处自发生成满足等面积律的激波！

> **【思路提示】** （1）任取 $x_1 < x_2$ 及对应的任意极小点 $y_1 \in \operatorname{argmin}(\cdot, x_1),\ y_2 \in \operatorname{argmin}(\cdot, x_2)$，若反设 $y_1 > y_2$，将两条极小不等式相加得 $f^*\!\left(\frac{x_1 - y_1}{t}\right) + f^*\!\left(\frac{x_2 - y_2}{t}\right) \le f^*\!\left(\frac{x_1 - y_2}{t}\right) + f^*\!\left(\frac{x_2 - y_1}{t}\right)$，这与严格凸函数 $f^*$（$(f^*)'' = 1/f'' > 0$）严格交叉凸性矛盾！故必有 $y_+(x_1, t) \le y_-(x_2, t)$！（2）由于 $y_*(x,t)$ 单调非减且 $(f')^{-1}$ 单调递增且 Lipschitz 常数为 $1/\theta$，对 $x_2 > x_1$ 有 $u(x_2,t) - u(x_1,t) \le \frac{1}{\theta}\left(\frac{x_2 - y_*(x_2)}{t} - \frac{x_1 - y_*(x_1)}{t}\right) \le \frac{x_2 - x_1}{\theta t}$！直接用此公式即可在一页纸内证出定理 14.7 的 N-波极限。

**习题 14.6（Kružkov 熵解时间 $L^1$ 连续模估计：空间 BV 如何转化为时间 Lipschitz？）**
设 $u$ 是满足定理 14.4 的高维标量守恒律 $\partial_t u + \nabla\cdot\mathbf{f}(u) = 0$ 的全局 Kružkov 熵解，初值 $u_0 \in L^\infty(\mathbb{R}^n) \cap BV(\mathbb{R}^n)$（即空间平移差商满足 $\sup_{|h|>0} \frac{\|u_0(\cdot + h) - u_0(\cdot)\|_{L^1(\mathbb{R}^n)}}{|h|} = |D u_0|(\mathbb{R}^n) < +\infty$）。
（1）利用方程的空间平移不变性与定理 14.4 的全局 $L^1$ 收缩性，证明对一切 $t > 0$ 空间总变差单调不增：$|D u(\cdot, t)|(\mathbb{R}^n) \le |D u_0|(\mathbb{R}^n)$。
（2）进一步结合磨光探针弱形式，证明解在时间上关于 $L^1$ 范数是全局 Lipschitz 连续的：
$$\big\| u(\cdot, t_2) - u(\cdot, t_1) \big\|_{L^1(\mathbb{R}^n)} \;\le\; L\,|D u_0|(\mathbb{R}^n)\,|t_2 - t_1|, \qquad \forall t_2 > t_1 \ge 0,$$
其中 $L = \sup_{|\tau| \le \|u_0\|_{L^\infty}} |\mathbf{f}'(\tau)|$。

> **【思路提示】** （1）固定空间平移向量 $h \in \mathbb{R}^n$，记 $v(x,t) := u(x + h, t)$，则 $v$ 是对应平移初值 $v_0(x) = u_0(x + h)$ 的 Kružkov 熵解！直接套用定理 14.4 得 $\|u(\cdot + h, t) - u(\cdot, t)\|_{L^1} \le \|u_0(\cdot + h) - u_0(\cdot)\|_{L^1}$，同除以 $|h|$ 取上确界即证 $BV$ 半范数收缩！（2）对任意检验函数 $\psi \in C_c^\infty(\mathbb{R}^n),\ \|\psi\|_{L^\infty} \le 1$，在弱形式中取分离变量检验函数 $\varphi(x,t) = \psi(x)\alpha_\epsilon(t)$ 得 $\left|\int_{\mathbb{R}^n} (u(x,t_2) - u(x,t_1))\psi(x)\,dx\right| = \left|\int_{t_1}^{t_2}\int_{\mathbb{R}^n} \mathbf{f}(u)\cdot\nabla\psi\,dx\,dt\right|$。利用 $|\mathbf{f}(u(x+h)) - \mathbf{f}(u(x))| \le L|u(x+h)-u(x)|$ 知分布散度 $|\nabla\cdot\mathbf{f}(u(\cdot, t))|(\mathbb{R}^n) \le L |Du(\cdot, t)|(\mathbb{R}^n) \le L |Du_0|(\mathbb{R}^n)$，对满足 $\|\psi\|_{L^\infty} \le 1$ 的 $\psi$ 取对偶上确界即证！

---

### 三、数值算法思想与计算探索

**习题 14.7（惨痛的数值陷阱：非守恒迎风差分的错误激波速度 vs Roe 跨音速膨胀伪激波）**
（1）考虑无粘 Burgers 方程 $\partial_t u + u\partial_x u = 0\ (u \ge 0)$，给定阶跃初值 $u_0(x) = 1\ (x < 0),\ u_0(x) = 0\ (x > 0)$（精确熵激波位置为 $x = \frac{1}{2}t$，速度 $\dot{s} = \frac{1}{2}$）。某初学者因为看到 $u \ge 0$ 特征方向朝右，便未写成散度通量差，而是直接写出看似最自然的**非守恒一阶迎风格式**：
$$u_i^{n+1} = u_i^n - \frac{\Delta t}{\Delta x}\,u_i^n\,\big(u_i^n - u_{i-1}^n\big).$$
请对初始离散序列 $u_i^0 = 1\ (i \le 0),\ u_i^0 = 0\ (i \ge 1)$ 手算 $n = 1, 2, 3$ 步的网格值！你将震惊地发现什么灾难？并编写 20 行 Python 脚本对比该格式与守恒型 Godunov 格式 $u_i^{n+1} = u_i^n - \frac{\Delta t}{\Delta x}\big(\frac{1}{2}(u_i^n)^2 - \frac{1}{2}(u_{i-1}^n)^2\big)$ 对初值 $u_0(x) = 2\ (x < 0),\ u_0(x) = 1\ (x > 0)$ 在加密网格 $\Delta x \to 0$ 时的数值激波传播速度！
（2）著名的 **Roe 近似黎曼数值通量**将界面通量定义为 $F_{\text{Roe}}(u_L, u_R) = \frac{1}{2}\big(f(u_L) + f(u_R)\big) - \frac{1}{2}|a(u_L, u_R)|(u_R - u_L)$，其中割线波速 $a(u_L, u_R) = \frac{f(u_R) - f(u_L)}{u_R - u_L}$。检验当将其应用于 §14.2.1 的跨音速膨胀初值 $u_L = -1,\ u_R = +1$（$f(u) = \frac{1}{2}u^2$）时，$F_{\text{Roe}}(-1, +1)$ 给出了什么结果？为什么它在数值计算中复辟了非物理膨胀伪激波？如何设计 Harten–Hyman 熵修正（Entropy Fix）消除这一病灶？

> **【思路提示】** （1）手算立见奇观：对一切 $i \le 0$，$u_i^0 - u_{i-1}^0 = 1 - 1 = 0 \implies u_i^1 = 1$；对一切 $i \ge 1$，乘子 $u_i^0 = 0 \implies u_i^1 = 0$！也就是说，非守恒格式算出的激波**永远死死钉在原地一动不动（$\dot{s}_{\text{num}} = 0 \neq \frac{1}{2}$）**，每一步都在白白吃掉流入的物质质量（总和 $\Delta x \sum_i u_i^n$ 不守恒）！对于 $u_L = 2, u_R = 1$，它也会收敛到介于 $(1, 3/2)$ 之间的错误速度！（2）对 $u_L = -1, u_R = +1$，割线波速 $a(-1, 1) = 0$，数值粘性项 $-\frac{1}{2}|a|(u_R - u_L)$ **不幸坍缩为零**，使得 $F_{\text{Roe}}(-1, +1) = \frac{1}{2} = f(-1) = f(+1)$，一动不动地锁死在膨胀伪激波上！在跨音速稀疏条件 $f'(u_L) < 0 < f'(u_R)$ 下将 $|a|$ 光滑抬高为抛物下界 $\max\big(|a|, \delta_{\text{ent}}\big)$（其中 $\delta_{\text{ent}} \sim \frac{1}{2}(f'(u_R) - f'(u_L))$）即可注入恰到好处的微粘性撕开伪激波！

**习题 14.8（编程综合探索：Woodward–Colella 双爆炸波对撞与三次采油聚合物段塞模拟）**
（1）基于 §14.3.3 的有限体积框架，模拟多孔介质**聚合物交替水驱段塞（Slug Injection）**：初始储层充满纯油 $u(x,0) = 0\ (x > 0)$，在入口 $x = 0$ 处在 $0 \le t \le 0.2$ 注入水相 $u = 1$，随后改注油或追踪有限水量脉冲初值 $u_0(x) = \mathbf{1}_{[0, 0.2]}(x)$ 在 Buckley–Leverett 方程（$\mu_{\text{rel}} = 1/3$）下的演化。观察后方回落波如何生成第二道非凸复合波并追赶前缘水墙导致饱和度峰值衰减。
（2）基于 §14.4.4 的五阶 WENO-5 + SSP-RK3 欧拉求解器，在固壁反射闭管 $[0, 1]$（两端施加镜像反射边界条件 $\rho_{-k} = \rho_{k-1},\ v_{-k} = -v_{k-1},\ p_{-k} = p_{k-1}$）上求解极端严苛的 **Woodward–Colella（1984）双强爆炸波对撞测试**：初值静止 $v \equiv 0,\ \rho \equiv 1$，压强分布为左爆炸室 $p = 1000\ (0 \le x < 0.1)$、中低压室 $p = 0.01\ (0.1 \le x \le 0.9)$、右爆炸室 $p = 100\ (0.9 < x \le 1.0)$（压强跨度高达五万倍 $10^5$！）。计算演化至 $t = 0.038$，观察并解读两道强激波迎头对撞穿透及多道接触间断与固壁反射激波反复交织的精细密度阶梯结构（注意：当强压比下局部通量分裂出现负压风险时，尝试将重构从守恒变量切换至局部特征变量 $\mathbf{l}_k^\top \mathbf{U}$ 或加入保正限制器 Positivity-Preserving Limiter！）。

> **【思路提示】** （1）脉冲前缘 $x = 0.2$ 为 $1 \to 0$ 阶跃（对应上凹包 $f_\frown$：连续稀疏扇紧贴前缘激波 $u_* = \sqrt{\frac{\mu_{\text{rel}}}{1+\mu_{\text{rel}}}} = 0.5$），脉冲后缘 $x = 0$ 为 $0 \to 1$ 阶跃（对应下凸包 $f_\smile$：由对称性 $1 - f_{\text{BL}}(u; \mu_{\text{rel}}) = f_{\text{BL}}(1-u; \mu_{\text{rel}}^{-1})$ 知切线从右端点 $(1,1)$ 引向低位切点 $u_{**} = 1 - (1 + \mu_{\text{rel}})^{-1/2} = 1 - \frac{\sqrt{3}}{2} \approx 0.134$，给出低饱和度稀疏段与高速后追激波 $u_{**} \to 1$！），后追波迅速赶上前缘水墙并发生非线性削峰消长。（2）在五万倍压差下，分量式 WENO-5 可能在强激波脚部产生 $O(10^{-3})$ 的微小压力下冲跌破 $p = 0.01$；在每个界面冻结 Roe 平均矩阵左特征向量 $\mathbf{L}_{i+1/2}$，对局部特征投影 $\mathbf{W}_{\text{char}} = \mathbf{L}_{i+1/2}\mathbf{F}^\pm$ 执行 `weno5_reconstruct_plus` 后再右乘 $\mathbf{R}_{i+1/2}$ 还原物理通量，即可干净利落地消除跨特征族的伪耦合振荡，稳健跑通 $t = 0.038$ 全程！
