# 第 4 章：高阶方程分类、主象征与特征锥的因果几何

在第 2 章与第 3 章中，我们见证了一阶偏微分方程惊人的几何统一性：无论是高速公路车流的输运压缩，还是阳光在水底汇聚出的焦散亮斑，其解曲面都是由射丛或余切丛中的特征曲线与接触特征带像织布机一样编织而成的。然而，一旦我们将第 1 章 §1.1 的通量守恒律与 §1.3 的物理本构关系结合（如傅里叶热传导律、胡克弹性定律、牛顿静电高斯定律），或者对 §1.4 的能量与作用量泛函求欧拉–拉格朗日变分，控制方程便立刻跃升为**二阶乃至高阶偏微分方程**。

翻开许多传统教材，二阶偏微分方程的开篇往往是一套令人窒息的代数教条：针对双变量方程 $A u_{xx} + B u_{xy} + C u_{yy} + \dots = 0$，机械地抛出判别式 $\mathcal{D} = B^2 - 4AC$，仿照高中解析几何圆锥曲线的名字，将 $\mathcal{D} < 0, \mathcal{D} = 0, \mathcal{D} > 0$ 分别贴上“椭圆型、抛物型、双曲型”的标签。这种纯代数的浅表视角不仅在面对三维以上时空或四阶弹性板方程时束手无策，更掩盖了一个震慑人心的核心物理之谜：**为什么仅仅改变一个二阶导数项前面的正负号，方程所描绘的物理世界就会发生从“瞬时全局平滑感知”（静电场）到“严守光锥因果沉默”（超音速激波与引力波），再到“时间之箭不可倒流”（热扩散）的根本性相变？**

作为第一卷的收官之章，本章将彻底砸碎“死背判别式”的代数枷锁。我们将回到物理波前向静止介质推进的第一现场，追问高阶导数的跳跃如何跨越光滑超曲面传播，从而在余切丛 $T^*\Omega$ 上自然接生出偏微分算子最核心的几何灵魂——**主象征（Principal Symbol）$\sigma_p(x,\xi)$**。站在余切丛主象征零点集的高度，椭圆无实特征面的解析刚性、双曲波法向锥与物理马赫锥的 Legendre 对偶、抛物退化等时面作为双曲弛豫光锥的压扁极限、跨音速飞机机翼上亚音速椭圆流与超音速双曲流在音速线上的尖点缝合、Hadamard 适定性的边界拓扑配对铁律，乃至复切向 Cauchy–Riemann 几何引发的 Hans Lewy 光滑无解惊雷，都将化作一幅严丝合缝的几何长卷。

---

## 4.1 什么是“特征超曲面”？弱间断波前与主象征的几何诞生

### 4.1.1 物理现场：静止空气中刚刚抵达的声波前锋

想象一间原本处于绝对死寂与均匀压强下的密闭大厅，空气速度势与声压扰动处处为零：$u(x,t) \equiv 0$。在 $t = 0$ 时刻，大厅中央的扬声器振膜从静止状态开始平滑加速运动（其位移在短时间内按 $O(t^2)$ 增长，初位移与初速度均为零，但初始加速度非零）。这一扰动以声速 $c$ 向四周激发出一个不断膨胀的球面声波前锋 $\Sigma \subset \mathbb{R}^3 \times \mathbb{R}$。

让我们用放大镜聚焦在时空超曲面 $\Sigma = \{\phi(x,t) = 0\}$（满足时空梯度 $\nabla_{x,t}\phi \neq 0$）两侧紧邻的两个流体微团上：
- 在波前尚未抵达的外侧区域 $\Omega_+ = \{\phi > 0\}$，空气对远处的振动毫不知情，物理场恒为零：$u^+ \equiv 0$；
- 在波前刚刚扫过的内侧区域 $\Omega_- = \{\phi < 0\}$，空气已被唤醒，$u^-(x,t)$ 为非零光滑函数。

在跨越波前超曲面 $\Sigma$ 的瞬间，物理场发生了什么？由于振膜没有发生瞬时位置断裂或无穷大冲量撞击，声势本身在 $\Sigma$ 两侧是连续拼接的（记跨界面跳跃为 $[u]_\Sigma := u^+|_{\Sigma} - u^-|_{\Sigma} = 0$），流体微团的一阶速度与密度扰动也是连续过渡的（$[\nabla_{x,t} u]_\Sigma = 0$）；**唯独流体微团的加速度与空间曲率——即二阶偏导数 $D^2 u$——在跨越 $\Sigma$ 时发生了从零到非零的有限阶跃跳变：$[D^2 u]_\Sigma \neq 0$！**

在连续介质力学与偏微分方程历史上，法国数学大师雅克·阿达马（Jacques Hadamard，1903）将这种“函数本身及直到 $(m-1)$ 阶导数均连续，唯独第 $m$ 阶导数跨越光滑超曲面 $\Sigma$ 发生有限跳跃”的物理界面，精确命名为 **$m$ 阶弱间断波前（Weak Discontinuity / Wavefront）**（以区别于第 2 章 §2.4 及第 14 章中函数值本身发生断裂的强间断“激波”）。

一个直击本质的几何发问随之浮现：**在给定物理定律（一个 $m$ 阶偏微分方程）的支配下，并不是时空里随便画一张光滑超曲面 $\Sigma$ 都有资格充当这样的物理波前！这张允许最高阶导数发生跳变的超曲面 $\Sigma = \{\phi(x) = 0\}$，其法向几何必须满足什么苛刻的约束？**

### 4.1.2 跨界面跳跃代数与坐标拉直：主象征的一步诞生

为了保持最大的几何普适性，暂设坐标 $x = (x_1, \dots, x_n) \in \Omega \subset \mathbb{R}^n$ 统一表示所有自变量（在纯空间静场问题中为 $n$ 维空间坐标，在演化问题中可直接将时间并入作第 $n$ 个坐标 $x_n = t$）。考虑一般的二阶线性（或拟线性）偏微分方程：

$$L u := \sum_{i,j=1}^n a_{ij}(x)\,\partial_{x_i x_j}^2 u + \sum_{i=1}^n b_i(x)\,\partial_{x_i} u + c(x)\,u = f(x), \tag{4.1}$$

其中系数矩阵 $a_{ij}(x) = a_{ji}(x)$（由于对 $C^2$ 函数混合偏导数对称 $\partial_{x_i x_j}^2 u = \partial_{x_j x_i}^2 u$，总可将 $a_{ij}$ 对称化为 $\frac{1}{2}(a_{ij}+a_{ji})$）以及低阶系数 $b_i, c$ 和源项 $f$ 均为 $\Omega$ 上的光滑（或连续）函数。

设光滑超曲面 $\Sigma = \{x \in \Omega : \phi(x) = 0\}$（$\nabla\phi(x) \neq 0$）将局部开邻域 $U$ 分割为 $U_+ = \{\phi > 0\}$ 与 $U_- = \{\phi < 0\}$，其单位法向量（指向 $U_+$ 一侧，严格遵照全书符号契约记为 $\boldsymbol{\nu}$）为 $\boldsymbol{\nu}(x) = \frac{\nabla\phi(x)}{|\nabla\phi(x)|}$。设分片光滑函数 $u \in C^1(U) \cap C^2(U_+ \cup \Sigma) \cap C^2(U_- \cup \Sigma)$ 在 $U_\pm$ 内分别古典满足 $L u = f$，且跨越 $\Sigma$ 携带真正的二阶弱间断 $[D^2 u]_\Sigma \neq 0$。

令人惊叹的是，$[u]_\Sigma = 0$ 与 $[\nabla u]_\Sigma = 0$ 这两个连续性条件，已经把二阶导数跳跃矩阵 $[\partial_{x_i x_j}^2 u]_\Sigma$ 的全部 $n(n+1)/2$ 个自由度锁死到了**唯一的一个标量自由度**上！

**引理 4.1（跨光滑超曲面弱间断的余法向秩一分解引理）**
*设 $\Sigma = \{\phi(x) = 0\}$ 为 $C^2$ 正则超曲面（$\nabla\phi \neq 0$）。若分片 $C^2$ 函数 $u$ 在 $U$ 上整体属于 $C^1(U)$，即 $[u]_\Sigma = 0$ 且 $[\nabla u]_\Sigma = 0$，则存在定义在 $\Sigma$ 上的唯一连续标量函数 $\kappa : \Sigma \to \mathbb{R}$（称为弱间断跳跃振幅），使得二阶偏导数矩阵跨越 $\Sigma$ 的跳跃恒取如下**秩一张量积**形式：*

$$[\partial_{x_i x_j}^2 u]_\Sigma(x) = \kappa(x)\,\partial_{x_i}\phi(x)\,\partial_{x_j}\phi(x), \qquad \forall x \in \Sigma,\ 1 \le i,j \le n. \tag{4.2}$$

*推广至 $m$ 阶情形：若 $u \in C^{m-1}(U)$ 且分片属于 $C^m(U_\pm \cup \Sigma)$，则对任意满足 $|\alpha| = m$ 的多重指标 $\alpha = (\alpha_1, \dots, \alpha_n)$，存在 $\Sigma$ 上的标量振幅 $\kappa(x)$ 使得：*

$$[\partial^\alpha u]_\Sigma(x) = \kappa(x)\,(\nabla\phi(x))^\alpha = \kappa(x)\,(\partial_{x_1}\phi)^{\alpha_1}\cdots (\partial_{x_n}\phi)^{\alpha_n}. \tag{4.3}$$

**【证明几何策略】** 为什么切向导数不会跳变，唯有纯法向导数才能跳变？因为如果一个量在超曲面 $\Sigma$ 两侧已经严丝合缝地粘合相等，那么沿着超曲面内部任何切向量 $\boldsymbol{\tau} \in T_x\Sigma$ 微分，比较的依然是 $\Sigma$ 内部的相邻点差商，差值的极限必然恒等于零！唯有垂直刺穿超曲面 $\Sigma$ 的余法向（Conormal）$\nabla\phi$ 方向，才会真正跨入两个独立的世界 $U_+$ 与 $U_-$。

**证明**：固定 $x_0 \in \Sigma$ 及下标 $i \in \{1,\dots,n\}$，考察一阶偏导数的跳跃函数 $g_i(x) := \partial_{x_i} u^+(x) - \partial_{x_i} u^-(x)$（由单侧边界光滑延拓定义在 $x_0$ 邻域内）。根据假设 $u \in C^1(U)$，$g_i$ 在水平集 $\Sigma = \{\phi(x) = 0\}$ 上恒等于零：$g_i|_{\Sigma} \equiv 0$。因此，对于 $\Sigma$ 在 $x_0$ 处的任意切向量 $\boldsymbol{\tau} \in T_{x_0}\Sigma$（即满足 $\boldsymbol{\tau} \cdot \nabla\phi(x_0) = 0$ 的向量），方向导数恒满足 $\boldsymbol{\tau} \cdot \nabla g_i(x_0) = 0$。

线性代数告诉我们：在欧氏空间 $\mathbb{R}^n$ 中，如果向量 $\nabla g_i(x_0)$ 正交于超平面 $T_{x_0}\Sigma = (\nabla\phi(x_0))^\perp$ 中的每一个切向量 $\boldsymbol{\tau}$，则 $\nabla g_i(x_0)$ 必然平行于法向量 $\nabla\phi(x_0)$！故存在实数 $\lambda_i(x_0) \in \mathbb{R}$，使得：

$$\nabla g_i(x_0) = \lambda_i(x_0)\,\nabla\phi(x_0) \iff [\partial_{x_j}\partial_{x_i} u]_\Sigma(x_0) = \lambda_i(x_0)\,\partial_{x_j}\phi(x_0), \quad \forall 1 \le j \le n.$$

再利用单侧 $C^2$ 函数的混合偏导数对称性 $[\partial_{x_j}\partial_{x_i} u]_\Sigma = [\partial_{x_i}\partial_{x_j} u]_\Sigma$，必有 $\lambda_i(x_0)\,\partial_{x_j}\phi(x_0) = \lambda_j(x_0)\,\partial_{x_i}\phi(x_0)$。因 $\nabla\phi(x_0) \neq 0$，至少存在某个分量 $\partial_{x_k}\phi(x_0) \neq 0$，令 $\kappa(x_0) := \lambda_k(x_0) / \partial_{x_k}\phi(x_0)$，立即解得 $\lambda_i(x_0) = \kappa(x_0)\,\partial_{x_i}\phi(x_0)$，代回即得式 $(4.2)$。对阶数 $m$ 作完全相同的归纳（对每个 $|\beta| = m-1$ 将上述推理应用于 $g_\beta = [\partial^\beta u]$），即证得一般高阶跳跃公式 $(4.3)$。$\blacksquare$

现在，见证奇迹的时刻到了！由于 $u^+$ 与 $u^-$ 在紧贴 $\Sigma$ 的两侧均满足原方程 $(4.1)$，我们将 $\Sigma$ 两侧的方程直接相减取跳跃 $[Lu]_\Sigma = [f]_\Sigma$。因为系数 $a_{ij}, b_i, c$ 与右端源项 $f$ 跨越 $\Sigma$ 连续，且 $[u]_\Sigma = 0, [\partial_{x_i} u]_\Sigma = 0$，方程中**所有低阶导数项与非齐次源项在相减时瞬间灰飞烟灭**！将秩一跳跃公式 $(4.2)$ 代入唯一幸存的二阶主部，立刻得到：

$$0 = [L u - f]_\Sigma(x) = \sum_{i,j=1}^n a_{ij}(x)\,[\partial_{x_i x_j}^2 u]_\Sigma(x) = \kappa(x) \sum_{i,j=1}^n a_{ij}(x)\,\partial_{x_i}\phi(x)\,\partial_{x_j}\phi(x)! \tag{4.4}$$

要想承载真正的波前弱间断（即 $\kappa(x) \neq 0$），超曲面水平集函数 $\phi(x)$ 就必须使后面的二次型因子精确归零！

我们还可以通过第二种互补视角——**局部拉直边界坐标法（Boundary Flattening）**——印证同一几何结构。在 $x_0 \in \Sigma$ 附近选取局部微分同胚 $y = \Psi(x) = (y_1, \dots, y_{n-1}, y_n)$，使得最后一个坐标恰好是水平集函数 $y_n = \phi(x)$，从而弯曲超曲面 $\Sigma$ 被拉直为平坦坐标超平面 $\{y_n = 0\}$，其中 $(y_1,\dots,y_{n-1}) = y'$ 为 $\Sigma$ 上的切向内蕴坐标。若我们在 $\Sigma$ 上给定经典二阶 Cauchy 初值 $(u|_{\Sigma}, \partial_{y_n} u|_{\Sigma})$，那么通过对初值关于切向坐标 $y'$ 求偏导，我们在 $\Sigma$ 上已经完全知道了所有纯切向二阶导数 $\partial_{y_a y_b}^2 u$（$1\le a,b \le n-1$）以及所有混合切-法二阶导数 $\partial_{y_a y_n}^2 u$。**唯一不能由初值直接读出的二阶导数，是纯法向二阶导数 $\partial_{y_n}^2 u$！**

利用链式法则 $\partial_{x_i} = \sum_{r=1}^n \frac{\partial y_r}{\partial x_i}\partial_{y_r}$ 将方程 $(4.1)$ 改写到拉直坐标 $y$ 下，挑出纯法向最高阶导数 $\partial_{y_n}^2 u$ 的系数，由于 $y_n = \phi(x)$，它分毫不差正是：

$$\left(\sum_{i,j=1}^n a_{ij}(x)\,\partial_{x_i}\phi(x)\,\partial_{x_j}\phi(x)\right) \partial_{y_n}^2 u + \text{（完全由 } u|_{\Sigma}, \partial_{y_n}u|_{\Sigma} \text{ 及其切向导数决定的已知项）} = f. \tag{4.5}$$

式 $(4.4)$ 与式 $(4.5)$ 像双面镜一样揭示了同一枚硬币的两面：
1. 当括号系数**非零**时，偏微分方程唯一锁死了纯法向导数 $\partial_{y_n}^2 u$ 的值，跨越 $\Sigma$ 绝无可能出现二阶导数跳变（波前无法驻留于 $\Sigma$），同时我们可以由初值无障碍地向 $\Sigma$ 外部逐阶递推；
2. 当括号系数**等于零**时，$\partial_{y_n}^2 u$ 从方程中脱钩自由（允许两侧取不同值从而承载弱间断波前！），但与此同时，式 $(4.5)$ 退化为初值 $(u|_\Sigma, \partial_{y_n}u|_\Sigma)$ 之间必须满足的一道内部相容性枷锁——我们在 $\Sigma$ 上再也不能随意指定 Cauchy 初值了！

![图 4.1：跨特征超曲面的弱间断波前与余法向跳跃秩一几何](./img/fig_4_1.png)

*图 4.1 跨特征超曲面的二阶弱间断波前与主象征的几何诞生。*(a) 物理声波前锋 $\Sigma = \{\phi(x)=0\}$ 侵入静止介质 $U_+$ 时，场量 $u$ 与一阶梯度 $\nabla u$ 连续相切拼接，唯独纯法向曲率发生秩一跳变 $[D^2 u]_\Sigma = \kappa\,\nabla\phi \otimes \nabla\phi$；(b) 局部拉直变换 $y_n = \phi(x)$ 显示切向与混合二阶导数被初值完全锁死，唯有当主象征 $\sigma_p(x,\nabla\phi)=0$ 时，纯法向导数 $\partial_{y_n}^2 u$ 从偏微分方程中脱钩自由，允许弱间断波前存在与传播。

### 4.1.3 一般高阶主象征定义、余切丛坐标不变性与高频波包探针

将上述发现推广到任意 $m$ 阶偏微分算子，便正式诞生了现代偏微分方程与微局部分析的基石概念。

**定义 4.1（高阶偏微分算子的主象征与特征超曲面）**
设 $\Omega \subset \mathbb{R}^n$ 为开集，考虑一般 $m$ 阶线性偏微分算子：

$$L = \sum_{|\alpha| \le m} a_\alpha(x)\,\partial^\alpha, \qquad a_\alpha \in C^\infty(\Omega;\,\mathbb{C})\ (\text{或实值函数}).$$

1. **实代数主象征（Principal Symbol）**：将最高阶（$|\alpha| = m$）偏导数算子 $\partial^\alpha$ 形式替换为余切动量变量 $\xi^\alpha = \xi_1^{\alpha_1}\cdots\xi_n^{\alpha_n}$，得到定义在余切丛 $T^*\Omega \simeq \Omega \times \mathbb{R}^n$ 上的关于纤维变量 $\xi$ 齐次 $m$ 次的多项式：
   $$\sigma_p(L)(x, \xi) := \sum_{|\alpha| = m} a_\alpha(x)\,\xi^\alpha, \qquad (x, \xi) \in T^*\Omega.$$
   *【与微局部分析符号契约的精确衔接】*：在第 26 章 §26.2 的傅里叶与拟微分算子演算中，我们采用带 $-i$ 的自伴微分记号 $D_{x_j} = \frac{1}{i}\partial_{x_j}$（使 $\mathcal{F}(D^\alpha u)(\xi) = \xi^\alpha \hat{u}(\xi)$）。由于 $\partial^\alpha = (i D)^\alpha = i^{|\alpha|} D^\alpha$，微局部约定下的主象征为 $\sigma_p^{\mathrm{mic}}(L)(x,\xi) = i^m \sigma_p(L)(x,\xi)$。例如对于二阶算子 $m = 2$，$i^2 = -1$，故正椭圆算子 $-\Delta = -\sum_{j=1}^n \partial_{x_j}^2 = +\sum_{j=1}^n D_{x_j}^2$ 的实代数主象征为 $-|\xi|^2$，而微局部主象征为 $+|\xi|^2 > 0$。两者仅相差非零常数因子 $i^m$，**它们在去零截面余切丛 $T^*\Omega \setminus 0 := \{(x,\xi)\in T^*\Omega : \xi \neq 0\}$ 上的零点集 100% 完全重合！** 本章在讨论实系数方程二次型时直接使用无虚数因子的 $\sigma_p(x,\xi) = \sum_{|\alpha|=m} a_\alpha(x)\xi^\alpha$，在涉及傅里叶高频测试与 §4.5 复算子时同步标明 $i^m$ 对应关系。
2. **特征集（Characteristic Variety）与特征超曲面**：称余切锥集
   $$\operatorname{Char}(L) := \left\{(x, \xi) \in T^*\Omega \setminus 0 : \sigma_p(L)(x, \xi) = 0\right\}$$
   为算子 $L$ 的**特征簇**。对于 $C^1$ 正则超曲面 $\Sigma = \{x \in \Omega : \phi(x) = 0\}$（$\nabla\phi \neq 0$），若在某点 $x_0 \in \Sigma$ 处余法向量 $\nabla\phi(x_0)$ 落在特征簇中，即
   $$\sigma_p(L)(x_0, \nabla\phi(x_0)) = 0 \quad \left(\text{由 } m \text{ 次齐次性等价于单位法向满足 } \sigma_p(L)(x_0, \boldsymbol{\nu}(x_0)) = 0\right), \tag{4.6}$$
   则称 $\Sigma$ 在 $x_0$ 处关于算子 $L$ 是**特征的**；若式 $(4.6)$ 对所有 $x \in \Sigma$ 成立，则称 $\Sigma$ 为 $L$ 的一张**特征超曲面（Characteristic Hypersurface）**（注意：式 $(4.6)$ 本身关于未知函数 $\phi$ 恰好是一个第 3 章研究过的**一阶 $m$ 次完全非线性偏微分方程**！）。反之，若处处有 $\sigma_p(L)(x, \nabla\phi(x)) \neq 0$，则称 $\Sigma$ 为**非特征超曲面**。

综合引理 4.1 的高阶推广 $(4.3)$ 与定义 4.1，我们立即将其凝练为如下基本定理：

**定理 4.1（弱间断波前传播障碍与主象征特征方程定理）**
*设 $L = \sum_{|\alpha|\le m} a_\alpha(x)\partial^\alpha$ 具有连续系数，光滑超曲面 $\Sigma = \{\phi(x) = 0\}$（$\nabla\phi \neq 0$）两侧分片 $C^m$ 且整体 $C^{m-1}$ 的经典解 $u$ 满足 $[Lu]_\Sigma = 0$。若 $u$ 在点 $x_0 \in \Sigma$ 处存在真正的 $m$ 阶导数跳跃（即某 $[\partial^\alpha u]_\Sigma(x_0) \neq 0, |\alpha|=m$），则 $\Sigma$ 在 $x_0$ 处必然是特征的：$\sigma_p(L)(x_0, \nabla\phi(x_0)) = 0$。换言之，非特征超曲面绝对禁止任何 $m$ 阶弱间断驻留（定理对最高阶系数仅依赖 $(x, u, \dots, \partial^{m-1}u)$ 的拟线性算子同样逐字成立，此时主象征依赖于当前解本身的状态值）。*

初学者常有一个疑问：**为什么我们把低阶导数项 $\sum_{|\alpha| \le m-1} a_\alpha(x)\partial^\alpha u$ 统统扔掉不看，唯独只用最高阶导数定义主象征？如果换一套弯曲坐标系，低阶项和最高阶项难道不会混在一起吗？** 下面的命题给出了令人拍案叫绝的双重回答——无论是流形微分几何的坐标变换，还是物理实验室的高频短波探测，唯有最高阶主象征拥有内蕴不变的几何身份！

**命题 4.1（主象征在余切丛 $T^*\Omega$ 上的内蕴坐标不变性与高频渐近提取）**
*设 $\Psi : \Omega \to \tilde{\Omega}$ 为光滑微分同胚，$y = \Psi(x)$，记推前算子 $(\tilde{L} v)(y) := L(v \circ \Psi)(\Psi^{-1}(y))$。则：*
1. *（余切丛函数不变性）算子的完整系数在弯曲坐标变换下会发生高低阶混杂，但其**主象征**严格按余切向量拉回映射 $(d\Psi_x)^* : T^*_{\Psi(x)}\tilde{\Omega} \to T^*_x\Omega$（即 $\xi_i = \sum_{k=1}^n \frac{\partial \Psi_k}{\partial x_i}(x)\eta_k$）作内蕴张量变换：*
   $$\sigma_p(\tilde{L})\bigl(\Psi(x), \eta\bigr) = \sigma_p(L)\bigl(x, (d\Psi_x)^*\eta\bigr), \qquad \forall (x,\eta) \in \Omega \times \mathbb{R}^n.$$
2. *（高频波包探针公式）对任意光滑实相位函数 $\phi \in C^\infty(\Omega;\mathbb{R})$、光滑振幅包络 $a \in C_c^\infty(\Omega)$ 及大频率参数 $\lambda \to +\infty$，将高频振荡波包 $u_\lambda(x) = e^{i\lambda \phi(x)} a(x)$ 代入 $L$，恒有精确渐近展开：*
   $$e^{-i\lambda\phi(x)} L\bigl(e^{i\lambda\phi} a\bigr)(x) = (i\lambda)^m \,\sigma_p(L)\bigl(x, \nabla\phi(x)\bigr)\,a(x) + O(\lambda^{m-1}) \quad (\lambda \to +\infty).$$

**证明**：只需注意先证第 2 条，第 1 条立刻不攻自破！对乘积 $e^{i\lambda\phi(x)} a(x)$ 应用高阶 Leibniz 求导法则：每当偏导数算子落到快速振荡指数因子 $e^{i\lambda\phi(x)}$ 上一次，就会吐出一个大参数因子 $i\lambda\,\partial_{x_j}\phi(x)$；而若落到慢变包络 $a(x)$ 上，或者对已经吐出的 $\partial_{x_j}\phi(x)$ 再求二次导数 $\partial_{x_k x_j}^2\phi(x)$，都不会增加 $\lambda$ 的幂次！因此，要凑齐 $\lambda$ 的最高次幂 $\lambda^m$，算子 $\partial^\alpha$（$|\alpha|=m$）中的全部 $m$ 次微分必须无一例外地全部作用在指数因子 $e^{i\lambda\phi}$ 上，从而给出唯一主项 $(i\lambda)^m (\nabla\phi)^\alpha a(x)$；所有低阶算子项（$|\alpha| \le m-1$）以及主部中至少有一次微分落在 $a(x)$ 或 $\nabla\phi(x)$ 上的交叉项，至多只含 $\lambda^{m-1}$，这便证出了第 2 条渐近公式。

现在看第 1 条：算子复合恒等式 $e^{-i\lambda\tilde{\phi}(y)} \tilde{L}(e^{i\lambda\tilde{\phi}}\tilde{a})(y)$（令 $\phi = \tilde{\phi}\circ\Psi, a = \tilde{a}\circ\Psi$）是一个与坐标系选择完全无关的标量数值恒等式！令 $\lambda \to +\infty$ 乘以 $(i\lambda)^{-m}$ 取极限，左边给出 $\sigma_p(\tilde{L})(\Psi(x), \nabla_y\tilde{\phi}(\Psi(x)))\,\tilde{a}(\Psi(x))$，右边给出 $\sigma_p(L)(x, \nabla_x(\tilde{\phi}\circ\Psi)(x))\,a(x)$。由链式法则 $\nabla_x(\tilde{\phi}\circ\Psi)(x) = (d\Psi_x)^* \nabla_y\tilde{\phi}(\Psi(x))$，对任意经过 $\Psi(x)$ 且在那里具有指定梯度 $\eta$ 的测试函数 $\tilde{\phi}$ 及满足 $a(x)=1$ 的截断函数消去振幅，即得 $\sigma_p(\tilde{L})(\Psi(x),\eta) = \sigma_p(L)(x, (d\Psi_x)^*\eta)$。$\blacksquare$

> **【物理洞察：为什么主象征掌管奇点，而低阶项只掌管振幅耗散与色散？】**
> 命题 4.1 的高频探针公式道破了偏微分方程分析的天机：根据傅里叶变换的对偶性，物理空间中的任何尖角、折痕、阶跃或弱间断奇点，在频率余切空间中都表现为 $|\xi| = \lambda \to \infty$ 的无穷高频尾巴。在 $\lambda \to \infty$ 的显微镜下，最高阶主部 $(i\lambda)^m \sigma_p(x,\nabla\phi)$ 比次高阶项 $\lambda^{m-1}$ 强大无穷多倍！因此，**波前朝哪个方向跑、方程属于什么几何类型，完全由主象征 $\sigma_p(x,\xi)$ 一言九鼎**；而低阶一阶导数项（$O(\lambda^{m-1})$ 传输方程项）只负责决定奇点在沿着特征光线奔跑途中振幅是衰减（如电报方程阻尼）还是放大（聚焦效应）！这正是第 3 章几何光学 WKB 近似以及第 26 章 Hörmander 微局部分析的灵魂起点。

---

## 4.2 椭圆、双曲、抛物与超双曲：余切空间二次型的几何肖像

### 4.2.1 物理锚点：从亚音速客机平滑推开空气到超音速战机的雷霆马赫锥

为了真切触摸主象征符号翻转如何颠覆物理因果结构，让我们飞上万米高空，考察以恒定速度 $\mathbf{U} = (U, 0, 0)$ 穿行于静止大气（定常声速为 $c$）中的飞行器。在随飞机固连的参考系中，无穷远来流以速度 $U$ 沿 $x_1$ 轴正方向吹过机身。对于小攻角薄机翼，无粘可压缩无旋气流的扰动速度势 $u(x_1, x_2, x_3)$（流速为 $\mathbf{v} = (U + \partial_{x_1}u, \partial_{x_2}u, \partial_{x_3}u)$）满足著名的**线性化可压缩势流方程（Prandtl–Glauert 方程）**：

$$(1 - \mathrm{Ma}^2)\,\partial_{x_1}^2 u + \partial_{x_2}^2 u + \partial_{x_3}^2 u = 0, \qquad \mathrm{Ma} := \frac{U}{c}, \tag{4.7}$$

其中无量纲参数 $\mathrm{Ma}$ 正是空气动力学中大名鼎鼎的**马赫数（Mach Number，流速与声速之比）**。

让我们写出式 $(4.7)$ 在余切空间 $T^*_x\mathbb{R}^3$ 中的主象征二次型：

$$\sigma_p(\xi) = (1 - \mathrm{Ma}^2)\,\xi_1^2 + \xi_2^2 + \xi_3^2.$$

仅仅调节油门改变飞机速度 $U$，使得马赫数 $\mathrm{Ma}$ 跨过临界值 $1$，天空中的声学世界便裂变为截然不同的两重天地：
- **亚音速巡航（$\mathrm{Ma} < 1$，如民航客机 $\mathrm{Ma} \approx 0.8$）**：系数 $1 - \mathrm{Ma}^2 > 0$，二次型 $\sigma_p(\xi)$ 严格正定！只要 $\xi \neq 0$，恒有 $\sigma_p(\xi) > 0$。根据定理 4.1，**三维空间中根本不存在任何实特征波前曲面！** 飞机发出的压力扰动跑得比飞机自身更快，早早通知了前方无穷远处的空气平稳让路，流场在机翼外处处实解析光滑，绝不会形成激波锥。
- **超音速突防（$\mathrm{Ma} > 1$，如战斗机 $\mathrm{Ma} = 2.0$）**：系数 $1 - \mathrm{Ma}^2 = -(\mathrm{Ma}^2 - 1) < 0$，主象征变为洛伦兹不定二次型 $\sigma_p(\xi) = \xi_2^2 + \xi_3^2 - (\mathrm{Ma}^2 - 1)\xi_1^2$！在余切空间中，零点集 $\sigma_p(\xi) = 0$ 突然张开为一顶实实在在的圆锥面 $\sqrt{\xi_2^2 + \xi_3^2} = \sqrt{\mathrm{Ma}^2 - 1}\,|\xi_1|$。反映到物理空间中，机头前方锥外的空气处于绝对的“因果盲区”（对飞机的逼近一无所知），直到一道半顶角为 $\mu = \arcsin(1/\mathrm{Ma}) = 30^\circ$ 的圆锥形波前——**马赫锥（Mach Cone）**——携带着音爆轰鸣瞬间扫过耳际！

### 4.2.2 基于余切二次型惯性指数的高维统一分类

有了式 $(4.7)$ 的物理洗礼，我们彻底抛弃双变量 $B^2 - 4AC$ 的局限，在任意维数流形或欧氏区域 $\Omega \subset \mathbb{R}^N$（这里用 $N$ 统一记总自变量个数：纯空间情形 $N = n$，含时演化情形 $N = n+1$，对应 $(x,t) \in \mathbb{R}^n \times \mathbb{R}$）上，对一般二阶偏微分算子

$$L u = \sum_{i,j=1}^N a_{ij}(x)\,\partial_{x_i x_j}^2 u + \sum_{i=1}^N b_i(x)\,\partial_{x_i} u + c(x)\,u$$

给出完全内蕴的几何分类。在固定点 $x \in \Omega$，实对称矩阵 $A(x) = (a_{ij}(x))_{N\times N}$ 在余切空间 $T^*_x\Omega \simeq \mathbb{R}^N$ 上诱导二次型 $\sigma_p(x,\xi) = \xi^\top A(x)\xi$。由线性代数 **Sylvester 惯性定理（Law of Inertia）**，无论在 $T^*_x\Omega$ 中如何选取线性基底（即根据命题 4.1 在底流形 $\Omega$ 上如何作光滑坐标变换！），$A(x)$ 的正特征值个数 $N_+$、负特征值个数 $N_-$ 与零特征值个数 $N_0$（满足 $N_+ + N_- + N_0 = N$）都是**绝对坐标不变量**。

**定义 4.2（二阶偏微分算子的余切二次型几何分类）**
设二阶算子 $L$ 在点 $x \in \Omega \subset \mathbb{R}^N$ 处的主象征对称矩阵 $A(x)$ 具有惯性三元组 $(N_+, N_-, N_0)$：
1. **椭圆型（Elliptic）**：矩阵非退化（$N_0 = 0$），且所有特征值严格同号，即惯性指数为 $(N, 0, 0)$ 或 $(0, N, 0)$。特别地，若在开集 $\Omega$ 上一致存在常数 $0 < \lambda \le \Lambda < \infty$，使得算子 $-\sum_{i,j=1}^n a_{ij}(x)\partial_{x_i x_j}^2 u$（或散度型 $-\nabla\cdot(A(x)\nabla u)$）满足
   $$\lambda\,|\xi|^2 \le \sum_{i,j=1}^n a_{ij}(x)\,\xi_i \xi_j \le \Lambda\,|\xi|^2, \qquad \forall x \in \Omega,\ \forall \xi \in \mathbb{R}^n,$$
   则称该算子在 $\Omega$ 上是**一致椭圆的（Uniformly Elliptic）**（如静电场负拉普拉斯算子 $-\Delta$）。
   - *余切零点集肖像*：实特征簇为空集 $\operatorname{Char}(L) = \emptyset$（$\sigma_p(x,\xi)=0 \iff \xi=0$），等值面 $\{\sigma_p(x,\xi) = \pm 1\}$ 是紧致的**椭球面（Ellipsoid）**——这正是“椭圆型”一词的真正高维几何起源！
2. **双曲型（Hyperbolic）**：矩阵非退化（$N_0 = 0$），且恰有一个特征值与其余 $N-1$ 个特征值异号，即惯性指数为 $(1, N-1, 0)$ 或 $(N-1, 1, 0)$。在 $(n+1)$ 维洛伦兹时空 $(x,t) \in \mathbb{R}^n \times \mathbb{R}$ 中，遵照全书东海岸号差约定 $(-, +, +, \dots, +)$，设时空洛伦兹度量为 $g = -c^2 dt^2 + \sum_{i,j=1}^n g_{ij}(x) dx^i dx^j$，其达朗贝尔波动算子 $\Box_g u = \partial_t^2 u - c^2 \Delta_g u$ 的主象征为
   $$\sigma_p(x,t;\,\xi,\tau) = \tau^2 - c^2 \sum_{i,j=1}^n g^{ij}(x)\,\xi_i \xi_j = -c^2\left(-\frac{\tau^2}{c^2} + |\xi|_{g^{-1}}^2\right),$$
   惯性指数恰为 $(1, n, 0)$（对应余切洛伦兹逆度量号差 $(-, +, \dots, +)$）。
   - *余切零点集肖像*：特征簇 $\{\tau^2 = c^2 |\xi|_{g^{-1}}^2\} \setminus \{0\}$ 张成一顶连接过去与未来的**双叶二次特征锥（Two-sheeted Characteristic Cone）**，非零等值面 $\{\sigma_p = \pm 1\}$ 则是单叶或双叶**双曲面（Hyperboloid）**！
3. **超双曲型（Ultrahyperbolic）**：矩阵非退化（$N_0 = 0$，必有维数 $N \ge 4$），且正负特征值个数均至少为 $2$：$\min(N_+, N_-) \ge 2$。最典型代表是 $\mathbb{R}^4$ 中的超双曲方程 $\partial_{x_1}^2 u + \partial_{x_2}^2 u - \partial_{x_3}^2 u - \partial_{x_4}^2 u = 0$（号差 $(+,+,-,-)$）。
   - *余切零点集肖像*：特征锥 $\{\xi_1^2 + \xi_2^2 = \xi_3^2 + \xi_4^2\} \setminus \{0\}$ 不再像洛伦兹光锥那样将余切空间分割出互不连通的“未来类时锥”与“过去类时锥”，而是连通的单叶锥面！因此它不具备单向因果时间演化结构，却在积分几何与医用三维 X 射线直线簇变换（Fritz John 定理，1938，见本章习题 4.4）中扮演着不可替代的几何主角。
4. **抛物退化型（Parabolic）**：主象征矩阵恰有一维零特征空间（$N_0 = 1$），其余 $N-1$ 个非零特征值严格同号（如 $(0, N-1, 1)$ 或 $(N-1, 0, 1)$），**且一阶导数项在零特征向量方向上的投影严格非零**！以傅里叶热传导方程 $L u = \partial_t u - \kappa \Delta u = 0$（$(x,t) \in \mathbb{R}^n \times \mathbb{R},\ \kappa > 0$）为例：时间最高只有一阶导数（二阶导数 $\partial_t^2 u$ 的系数为 $0$！），故二阶时空主象征为
   $$\sigma_p(\xi, \tau) = -\kappa\,|\xi|^2, \qquad (\xi, \tau) \in \mathbb{R}^n \times \mathbb{R}.$$
   - *余切零点集肖像*：二次型半负定退化，$\sigma_p(\xi,\tau) = 0 \iff \xi = 0$（对 $\tau$ 无任何限制），特征簇坍缩为一维时间频率轴 $\{(0, \tau) : \tau \neq 0\}$，而非零等值面（连同低阶一次项 $\tau - \kappa|\xi|^2 = 0$ 的全象征曲面）恰是一尊旋转**抛物面（Paraboloid）**！

### 4.2.3 双曲几何的核心对偶：余切波法向锥 vs 物理因果光线锥

在双曲型波动理论中，有一个极易令初学者混淆、一旦想通却终身受用的黄金几何结构——**余切空间中的特征波法向锥（Wave-Normal Cone）与切空间（物理时空）中的因果光线锥（Ray / Light Cone）并不是同一个锥，而是互为射影 Legendre 对偶的一对孪生圆锥！**

让我们在一般的对流各向异性声学介质中把这对圆锥算个清清楚楚。设背景流体以恒定速度向量 $\mathbf{U} \in \mathbb{R}^n$ 平流运动，声波在随体坐标系中满足各向异性声速张量（对称正定矩阵 $G^{-1} = (g^{ij})_{n\times n}$），将时间导数替换为物质随体导数 $D_t = \partial_t + \mathbf{U}\cdot\nabla$，得到运动介质声波方程：

$$(\partial_t + \mathbf{U}\cdot\nabla)^2 u - \sum_{i,j=1}^n g^{ij}\,\partial_{x_i x_j}^2 u = 0. \tag{4.8}$$

它的余切主象征为 $H(\xi, \tau) := \frac{1}{2}\sigma_p(\xi,\tau) = \frac{1}{2}(\tau + \mathbf{U}\cdot\xi)^2 - \frac{1}{2}\sum_{i,j=1}^n g^{ij}\xi_i\xi_j$。
- **在余切空间 $T^*_{(x,t)}M$ 中**：主象征零点集 $\mathcal{N}^* = \{(\xi, \tau) \neq 0 : (\tau + \mathbf{U}\cdot\xi)^2 = \sum g^{ij}\xi_i\xi_j\}$ 是**波法向锥**。其中每一点 $(\xi,\tau)$ 代表一列无穷小平面波 $e^{i(\xi\cdot x + \tau t)}$ 的时空余法向（固定 $\tau = -1$ 时，空间切片 $\{\xi : (1 - \mathbf{U}\cdot\xi)^2 = \xi^\top G^{-1}\xi\}$ 在晶体光学与地震学中称为**慢度曲面 Slowness Surface**，因为 $|\xi|$ 正比于相速度的倒数！）。
- **在物理切空间 $T_{(x,t)}M$ 中**：点脉冲源在原点 $(0,0)$ 爆发后，无穷多列沿不同方向 $\xi$ 传播的平面波前 $\{\xi\cdot dx + \tau\,dt = 0\}$（受约束 $\sigma_p(\xi,\tau)=0$）在物理时空中相切包络出的真实波壳是什么？回顾第 3 章 §3.1 的惠更斯包络与 §3.3 的双特征哈密顿流，能量与高频奇点的真实运动轨迹是由主象征 $H(\xi,\tau)$ 生成的**双特征光线（Bicharacteristic Rays）**：

$$\frac{dx^i}{ds} = \frac{\partial H}{\partial \xi_i} = (\tau + \mathbf{U}\cdot\xi) U^i - \sum_{j=1}^n g^{ij}\xi_j, \qquad \frac{dt}{ds} = \frac{\partial H}{\partial \tau} = \tau + \mathbf{U}\cdot\xi.$$

**定理 4.2（余切波法向锥与物理因果光线锥的射影对偶定理）**
*设双曲算子 $(4.8)$ 中 $G^{-1} = (g^{ij})$ 为对称正定矩阵，记其逆矩阵（物理空间黎曼度量）为 $G = (g_{ij}) = (G^{-1})^{-1}$。则：*
1. *余切波法向锥 $\mathcal{N}^* = \{(\xi,\tau)\neq 0 : (\tau + \mathbf{U}\cdot\xi)^2 = \xi^\top G^{-1}\xi\}$ 在哈密顿速度映射 $(\xi,\tau) \mapsto (\dot{x}, \dot{t}) = (\nabla_\xi H, \partial_\tau H)$ 下，精确投射为物理切空间 $T_{(x,t)}M$ 中的**因果光线锥（Causal Light Cone）**：*
   $$\mathcal{C} = \left\{(dx, dt) \neq 0 : (dx - \mathbf{U}\,dt)^\top G\,(dx - \mathbf{U}\,dt) = dt^2\right\}. \tag{4.9}$$
2. *两锥满足严格的**高斯极线正交对偶关系**：物理光线锥 $\mathcal{C}$ 的每一条母线 $(dx, dt)$ 恰好正交于余切波法向锥 $\mathcal{N}^*$ 在对应余法向 $(\xi,\tau)$ 处的切超平面，且本身满足零相位驻相条件 $\xi\cdot dx + \tau\,dt = 0$。*
3. *（定常马赫锥推论）对纯空间定常流（即令时间无关 $\tau = 0$，各向同性 $G = c^{-2}I_n$），式 $(4.8)$ 退化为 $(\mathbf{U}\cdot\nabla)^2 u - c^2\Delta u = 0$（即式 $(4.7)$）。当亚音速 $|\mathbf{U}| < c$ 时，$\tau=0$ 超平面与 $\mathcal{N}^*$ 仅交于原点，无实空间特征；当超音速 $|\mathbf{U}| > c$（$\mathrm{Ma} = |\mathbf{U}|/c > 1$）时，过去 $s > 0$ 各时刻发出的球面声波族 $|x - \mathbf{U}s|^2 = c^2 s^2$ 包络出半顶角为*
   $$\mu = \arcsin\left(\frac{c}{|\mathbf{U}|}\right) = \arcsin\left(\frac{1}{\mathrm{Ma}}\right) \tag{4.10}$$
   *的物理**马赫锥**，而余切空间波法向锥 $\xi_2^2 + \dots + \xi_n^2 = (\mathrm{Ma}^2 - 1)\xi_1^2$ 的半顶角恰为其互余角 $\theta^* = \frac{\pi}{2} - \mu = \arctan\sqrt{\mathrm{Ma}^2 - 1}$！*

**【证明几何策略】** 为什么余切空间里出现逆矩阵 $G^{-1}$（快轴方向椭圆短），到了物理空间就自动翻转为正矩阵 $G$（快轴方向光锥宽）？这正是第 3 章 §3.4 Legendre 变换凸对偶的齐次射影版本：平面波前集 $\{\xi\cdot dx + \tau dt = 0\}$ 关于参数 $(\xi,\tau) \in \mathcal{N}^*$ 求包络，即令微分 $d\xi\cdot dx + d\tau\,dt = 0$ 对 $\mathcal{N}^*$ 上一切切向量 $(d\xi, d\tau)$ 成立，拉格朗日乘子法直接表明切向量 $(dx, dt)$ 平行于 $\mathcal{N}^*$ 的梯度 $(\nabla_\xi H, \partial_\tau H)$！

**证明**：设 $(\xi, \tau) \in \mathcal{N}^*$ 且 $\dot{t} = \tau + \mathbf{U}\cdot\xi \neq 0$。由哈密顿光线速度表达式，消去动量 $\xi$：注意 $\dot{x} - \mathbf{U}\dot{t} = -G^{-1}\xi$，两边左乘逆矩阵 $G$ 即得 $\xi = -G(\dot{x} - \mathbf{U}\dot{t})$。将其代回波法向锥方程 $\dot{t}^2 = \xi^\top G^{-1}\xi$，立刻化简为：

$$\dot{t}^2 = (\dot{x} - \mathbf{U}\dot{t})^\top G\,G^{-1}\,G\,(\dot{x} - \mathbf{U}\dot{t}) = (\dot{x} - \mathbf{U}\dot{t})^\top G\,(\dot{x} - \mathbf{U}\dot{t}),$$

乘以 $ds^2$ 即得物理因果光锥方程 $(4.9)$！同时，由于 $H(\xi,\tau)$ 是关于 $(\xi,\tau)$ 的齐次二次函数，由欧拉齐次函数恒等式立即有：

$$\xi\cdot \dot{x} + \tau \dot{t} = \xi\cdot \nabla_\xi H + \tau\,\partial_\tau H = 2 H(\xi,\tau) = 0 \quad (\text{在 } \mathcal{N}^* \text{ 上}),$$

且对 $\mathcal{N}^*$ 上的任意无穷小切变分 $(d\xi, d\tau)$（满足 $\nabla_\xi H\cdot d\xi + \partial_\tau H\,d\tau = 0$），恒有 $\dot{x}\cdot d\xi + \dot{t}\,d\tau = 0$，证得第 2 条正交极线对偶性。

最后考察第 3 条定常超音速球面波包络：设飞行器位于原点，过去 $s > 0$ 秒前位于 $-\mathbf{U}s$（在流体静止系看，相当于飞机向右飞，或空气以 $+\mathbf{U} = (U,0,\dots,0)$ 向右吹送球面波 $|x - \mathbf{U}s|^2 = c^2 s^2$）。对单参数球面族 $F(x, s) := |x - \mathbf{U}s|^2 - c^2 s^2 = |x|^2 - 2 s (\mathbf{U}\cdot x) + (U^2 - c^2)s^2 = 0$ 关于历史时间参数 $s > 0$ 求包络条件 $\partial_s F = 0$：

$$-2(\mathbf{U}\cdot x) + 2(U^2 - c^2)s = 0 \implies s = \frac{U x_1}{U^2 - c^2}.$$

看！只有当超音速 $U > c$ 且在下风向 $x_1 > 0$ 时，历史参数 $s$ 才是正实数（若亚音速 $U < c$，后发出的小圆永远被先发出的大圆严格包裹在肚子里面，$\partial_s F = 0$ 无正实根，绝对不产生包络奇点！）。将 $s$ 代回 $F(x,s)=0$：

$$x_1^2 + x_\perp^2 - \frac{U^2 x_1^2}{U^2 - c^2} = 0 \iff x_\perp^2 = \frac{c^2}{U^2 - c^2} x_1^2 = \frac{1}{\mathrm{Ma}^2 - 1} x_1^2 \quad (x_1 > 0),$$

其中 $x_\perp^2 = x_2^2 + \dots + x_n^2$。该圆锥母线与主流轴 $x_1$ 的夹角 $\mu$ 满足 $\tan\mu = \frac{|x_\perp|}{x_1} = \frac{1}{\sqrt{\mathrm{Ma}^2 - 1}}$，即 $\sin\mu = \frac{1}{\mathrm{Ma}}$，而法向量 $\nabla\phi \propto \bigl(-\frac{1}{\sqrt{\mathrm{Ma}^2-1}}, \frac{x_\perp}{|x_\perp|}\bigr)$ 与轴夹角正切恰为 $\cot\mu = \sqrt{\mathrm{Ma}^2-1}$，两锥严格正交互余！$\blacksquare$

![图 4.2：余切波法向锥与物理因果光锥的对偶几何及亚/跨/超音速马赫锥形成](./img/fig_4_2.png)

*图 4.2 双曲算子的余切—切空间双锥对偶与运动点源马赫锥的形成机制。*(a) 余切空间中的波法向锥 $\mathcal{N}^* = \{\sigma_p = 0\}$ 与物理时空中的因果光线锥 $\mathcal{C}$ 通过哈密顿双特征映射构成极线正交对偶；(b)–(d) 随马赫数 $\mathrm{Ma} = U/c$ 从亚音速 ($0.6$) 跨越音速 ($1.0$) 进入超音速 ($2.0$)，定常势流主象征从正定椭球翻转为洛伦兹锥，历史球面波包络出半顶角 $\mu = \arcsin(1/\mathrm{Ma}) = 30^\circ$ 的锋利物理马赫锥。

### 4.2.4 抛物退化的物理真相：电报方程的有限波速光锥与 $\tau \downarrow 0$ 弛豫极限

现在让我们把目光转向最令人费解的第三类原型——**抛物型方程**。对于热方程 $\partial_t u - \kappa \Delta u = 0$，我们在定义 4.2 中算得其余切主象征为 $\sigma_p(\xi,\tau) = -\kappa|\xi|^2$。令 $\sigma_p(\nabla_x\phi, \partial_t\phi) = -\kappa|\nabla_x\phi|^2 = 0$，立即推出 $\nabla_x\phi \equiv 0$，即 $\phi = \phi(t)$！这意味着：**热方程在时空中唯一的特征超曲面，是水平等时切片 $\{t = t_0\}$！**

这幅退化几何图像瞬间解开了热传导理论中的两大经典悖论：
1. **为什么热方程具有“无限传播速度”？** 对比双曲波动方程中倾斜张开的光锥 $\{|x| = ct\}$，抛物方程的特征面是水平平躺的超平面 $\{t = 0\}$——就仿佛光锥的传播速度 $c \to +\infty$，把圆锥张角一直撑大到 $180^\circ$ 完全压扁贴在了初值平面上！在 $t = 0$ 原点点燃一根火柴，热量无需等待有限光锥抵达，在任意微小正时刻 $t > 0$ 已经瞬间扩散至全宇宙无穷远处（见第 6 章 §6.1 高斯热核 $\Gamma(x,t) = (4\pi\kappa t)^{-n/2} e^{-|x|^2/(4\kappa t)} > 0$）。
2. **为什么热传导具有单向时间不可逆性？** 既然主象征二次型在 $\tau$ 方向退化为零，低阶一阶导数 $\partial_t u$ 便在退化方向上夺取了绝对统治权！若将时间反演 $t \mapsto -t$，最高阶空间算子 $-\kappa\Delta u$ 保持不变，一阶项却变号为 $-\partial_t u - \kappa\Delta u = 0$，正耗散瞬间翻转为负粘性高频爆炸（详见第 6 章 §6.2 逆向热方程不适定性）。

在真实物理世界中，热量当然不可能跑得比光速还快！1867 年麦克斯韦（J. C. Maxwell）与 1948 年卡塔内奥（C. Cattaneo）一针见血地指出：经典傅里叶热传导律 $\mathbf{q} = -\kappa \nabla u$ 之所以导出抛物退化，是因为它偷偷假设“微观分子或晶格声子一旦感受到宏观温度梯度，热流矢量 $\mathbf{q}$ 会在**零弛豫时间**内瞬时建立平衡”。如果我们计入微观粒子两次碰撞之间的有限**热弛豫时间（Thermal Relaxation Time）$\tau > 0$**，将本构关系修正为**Maxwell–Cattaneo 延迟本构律**：

$$\tau\,\partial_t \mathbf{q}(x,t) + \mathbf{q}(x,t) = -\kappa\,\nabla u(x,t), \tag{4.11}$$

再与第 1 章 §1.1 绝对精确的能量守恒连续性方程 $\partial_t u + \nabla\cdot\mathbf{q} = 0$ 联立（对守恒律作用 $(1 + \tau\partial_t)$ 消去热流 $\mathbf{q}$），一个纯粹的**二阶双曲型偏微分方程——相对论热传导 / 电报方程（Telegrapher's Equation）**便跃然纸上：

$$\tau\,\partial_t^2 u + \partial_t u = \kappa\,\Delta u \iff \partial_t^2 u + \frac{1}{\tau}\,\partial_t u - \frac{\kappa}{\tau}\,\Delta u = 0! \tag{4.12}$$

（在十九世纪跨大西洋海底电缆工程中，开尔文勋爵与赫维赛德正是用完全相同的方程描述带电阻损耗与电感惯性的电报电压脉冲，故名“电报方程”！）

让我们仔细端详方程 $(4.12)$ 在固定宏观热扩散系数 $\kappa > 0$、令微观弛豫时间 $\tau \downarrow 0$ 时的奇异几何蜕变：

**命题 4.2（电报方程的光锥张开极限、波前指数淬灭与热核收敛）**
*对任意固定的 $\kappa > 0$ 与弛豫时间 $\tau > 0$，考察电报方程 $(4.12)$ 的初值问题 $u(x,0) = u_0(x),\ \partial_t u(x,0) = 0$（设 $u_0 \in \mathcal{S}(\mathbb{R}^n)$）：*
1. *（双曲因果光锥的压扁极限）当 $\tau > 0$ 时，方程 $(4.12)$ 严格双曲，主象征为 $\sigma_p^\tau(\xi,\tau_0) = \tau_0^2 - \frac{\kappa}{\tau}|\xi|^2$，对应有限热波速度 $c(\tau) := \sqrt{\frac{\kappa}{\tau}}$。从原点发出的未来因果光锥为 $|x| \le \sqrt{\frac{\kappa}{\tau}}\,t$（母线相对空间超平面的倾角为 $\alpha(\tau) = \arctan\sqrt{\frac{\tau}{\kappa}}$）。当 $\tau \downarrow 0$ 时，$c(\tau) \to +\infty$，$\alpha(\tau) \downarrow 0$，双曲光锥向两侧无限张开并几何坍缩为抛物等时超平面 $\{t = 0\}$！*
2. *（波前跳跃的超指数淬灭）在一维 $n=1$ 下，由单位点脉冲初值 $u_0(x) = \delta(x)$ 激发的基本解 $E_\tau(x,t)$ 严格支集在有限光锥 $[-c(\tau)t, c(\tau)t]$ 内，并在光锥边界 $x = \pm c(\tau)t$ 处携带幅度为 $\frac{1}{2}\,e^{-t/(2\tau)}\,\delta(x \mp c(\tau)t)$ 的奇异波前脉冲，内部光滑区为第一类修正贝塞尔函数 $I_0, I_1$ 构成的弥散尾迹。对任意固定宏观时刻 $t > 0$，当 $\tau \downarrow 0$ 时，奔向无穷远的波前尖峰按 $e^{-t/(2\tau)}$ **超指数瞬间熄灭**！*
3. *（全频谱一致收敛至高斯热核）对任意固定的 $t > 0$，电报方程解 $u^\tau(\cdot, t)$ 在 $H^s(\mathbb{R}^n)$（及一致范数 $L^\infty(\mathbb{R}^n)$）中按 $O(\tau)$ 速率收敛于经典抛物热方程 $\partial_t u = \kappa\Delta u,\ u(x,0)=u_0(x)$ 的解。*

**证明**：第 1 条由主象征定义直接读出。为证第 2 条与第 3 条，一方面可用经典的阻尼消去变换 $u(x,t) = e^{-t/(2\tau)} v(x,t)$：代入 $(4.12)$ 发现一阶时间导数精准抵消，$v$ 满足标准 Klein–Gordon 型波动方程 $\partial_t^2 v - \frac{\kappa}{\tau}\Delta v - \frac{1}{4\tau^2}v = 0$！在一维下，其最前端奇异传播部分与无质量弦波动方程 $\partial_t^2 w - c(\tau)^2\partial_x^2 w = 0$ 完全相同（因为 $-\frac{1}{4\tau^2}v$ 是零阶项，不改变主象征奇点！），故 $v$ 在 $x = \pm c(\tau)t$ 处保持振幅 $\frac{1}{2}\delta(x\mp c(\tau)t)$，乘回阻尼因子 $e^{-t/(2\tau)}$ 即证得波前脉冲按 $e^{-t/(2\tau)}$ 指数衰减（内部精确表达式可由 Riemann 函数算得，留作习题 4.2）。

另一方面，在空间傅里叶变换 $\hat{u}^\tau(\xi,t) = \int_{\mathbb{R}^n} e^{-ix\cdot\xi}u^\tau(x,t)\,dx$ 下，方程 $(4.12)$ 化为常微分方程 $\tau \ddot{\hat{u}}^\tau + \dot{\hat{u}}^\tau + \kappa|\xi|^2 \hat{u}^\tau = 0$，其特征二次方程 $\tau \lambda^2 + \lambda + \kappa|\xi|^2 = 0$ 的两根为：

$$\lambda_\pm^\tau(\xi) = \frac{-1 \pm \sqrt{1 - 4\tau\kappa|\xi|^2}}{2\tau}. \tag{4.13}$$

这组特征根把多尺度物理机制刻画得入木三分！将频谱划分为低频扩散区与高频波动区：
- 在**宏观低频区**（$4\tau\kappa|\xi|^2 < 1$，即波长大于声子平均自由程 $\ell \sim \sqrt{\kappa\tau}$），根号为实数，展开 $\sqrt{1 - 4\tau\kappa|\xi|^2} = 1 - 2\tau\kappa|\xi|^2 - 2\tau^2\kappa^2|\xi|^4 + O(\tau^3|\xi|^6)$，得到慢扩散模态 $\lambda_+^\tau(\xi) = -\kappa|\xi|^2 - \tau\kappa^2|\xi|^4 + O(\tau^2) \to -\kappa|\xi|^2$（精准重现热核乘子 $e^{-\kappa|\xi|^2 t}$！），而快弛豫模态 $\lambda_-^\tau(\xi) = -\frac{1}{\tau} + \kappa|\xi|^2 \to -\infty$ 以 $e^{-t/\tau}$ 瞬间衰减为零；
- 在**微观超高频区**（$4\tau\kappa|\xi|^2 > 1$），根号翻转为纯虚数 $\pm i\sqrt{4\tau\kappa|\xi|^2 - 1}$，实部恒为 $-\frac{1}{2\tau}$！这表明超高频波包确实以有限波速 $c(\tau) = \sqrt{\kappa/\tau}$ 振荡奔跑，但被阻尼包络 $e^{-t/(2\tau)}$ 一致压死。将初值条件 $\hat{u}^\tau(\xi,0)=\hat{u}_0(\xi),\ \dot{\hat{u}}^\tau(\xi,0)=0$ 确定的显式傅里叶解 $\hat{u}^\tau(\xi,t) = \frac{\lambda_-^\tau e^{\lambda_+^\tau t} - \lambda_+^\tau e^{\lambda_-^\tau t}}{\lambda_-^\tau - \lambda_+^\tau}\hat{u}_0(\xi)$ 与热方程解 $e^{-\kappa|\xi|^2 t}\hat{u}_0(\xi)$ 作差，在两个频段分别取初等指数界并应用 Plancherel 定理，即得 $\|u^\tau(\cdot,t) - e^{t\kappa\Delta}u_0\|_{H^s} \lesssim_{t,u_0} \tau$。$\blacksquare$

![图 4.3：电报方程双曲光锥在弛豫极限 τ ↓ 0 下向抛物等时超平面的几何坍缩与波前演化](./img/fig_4_3.png)

*图 4.3 从有限波速双曲电报方程 $\tau u_{tt} + u_t = \kappa u_{xx}$ 到无限波速抛物热方程的奇异几何极限。*(a) 固定宏观热扩散率 $\kappa=1$，随微观热弛豫时间 $\tau \downarrow 0$，有限热波光锥张角无限撑大并压扁坍缩为水平等时特征面 $\{t = \text{const}\}$；(b) 在 $t=1.0$ 时刻，双曲前锋波包随 $\tau$ 减小向外飞驰并受阻尼因子 $e^{-t/(2\tau)}$ 超指数淬灭，内部弥散尾迹平滑过渡并一致收敛于高斯热核曲线。

### 4.2.5 计算实验室 I：运动点源马赫锥包络与电报方程弛豫谱求解器

为了在计算机中忠实复现图 4.2 与图 4.3 揭示的物理几何相变，我们在算法设计上把握两个核心保结构要点：
1. **运动声源波场的精确推迟格林叠加**：与其在粗网格上直接差分带有移动奇异点源 $\delta(x - Ut, y)$ 的波动方程（极易引发网格数值色散伪影），我们直接离散第 7 章 §7.5 的推迟势物理机制——将飞行轨迹离散为历史脉冲序列 $s_k$，叠加带光滑高斯核宽度 $\sigma_0$ 的膨胀柱面波环，同时叠画精确历史波前圆 $|x - U s_k|^2 + y^2 = c^2 s_k^2$，从几何与全波场两重层面目睹 $\mathrm{Ma} = 0.6 \to 1.0 \to 2.0$ 的马赫锥涌现；
2. **电报方程跨尺度刚性（Stiffness）的精确傅里叶谱积分**：注意当 $\tau \ll 1$ 时，式 $(4.12)$ 中阻尼项 $\frac{1}{\tau}\partial_t u$ 与波速 $c(\tau) = \sqrt{\kappa/\tau}$ 均急剧增大，显式时间步进会遭遇极严苛的 $\Delta t \lesssim \tau$ 刚性步长限制！利用式 $(4.13)$ 的精确复特征根（同时无缝兼容实根过阻尼低频区 $1 - 4\tau\kappa\xi^2 > 0$ 与复根欠阻尼高频区 $1 - 4\tau\kappa\xi^2 < 0$），我们可以在任意固定时刻 $t > 0$ 对任意微小的 $\tau > 0$ 实现**无时间步长误差、机器精度级**的精确求解！

下面给出对应计算实验核心模块（`sec04_02_mach_cone_and_telegrapher.py` 算法内核）的自包含实现代码供读者研读：

```python
import numpy as np

def solve_telegrapher_exact_spectral(x, u0, t, kappa=1.0, tau=0.1):
    """
    利用精确傅里叶模态特征根求解一维周期域电报方程:
        tau * u_tt + u_t = kappa * u_xx,  u(x,0) = u0(x), u_t(x,0) = 0.
    完全免疫 tau -> 0+ 时的刚性时间步长限制，精确捕捉有限光锥波前与扩散过渡。
    """
    N = len(x)
    L = x[-1] - x[0] + (x[1] - x[0])
    xi = 2.0 * np.pi * np.fft.fftfreq(N, d=L / N)  # 严格匹配 exp(i*xi*x) 频率波数
    u0_hat = np.fft.fft(u0)

    if tau <= 0.0:
        # 抛物退化极限 tau = 0: 标准高斯热核傅里叶乘子
        return np.real(np.fft.ifft(np.exp(-kappa * (xi ** 2) * t) * u0_hat))

    # 复判别式平方根: 自动统一处理低频实根区(扩散模)与高频纯虚根区(阻尼行波模)
    disc = np.lib.scimath.sqrt(1.0 - 4.0 * tau * kappa * (xi ** 2))
    lam_plus = (-1.0 + disc) / (2.0 * tau)
    lam_minus = (-1.0 - disc) / (2.0 * tau)

    # 为避免判别式临界点 disc == 0 (即 |xi| = 1/sqrt(4*tau*kappa)) 除零，做稳定分支处理
    transfer = np.empty_like(disc, dtype=np.complex128)
    mask = np.abs(disc) > 1e-10
    transfer[mask] = (
        lam_minus[mask] * np.exp(lam_plus[mask] * t)
        - lam_plus[mask] * np.exp(lam_minus[mask] * t)
    ) / (lam_minus[mask] - lam_plus[mask])
    # 重根临界点处精确极限: (1 + t/(2*tau)) * exp(-t/(2*tau))
    transfer[~mask] = (1.0 + 0.5 * t / tau) * np.exp(-0.5 * t / tau)

    return np.real(np.fft.ifft(transfer * u0_hat))


def moving_source_wavecrests(mach, c=1.0, t_total=4.0, num_pulses=16):
    """
    生成移动点源 x_s(t) = (mach * c * t, 0) 在时刻 t_total 的历史膨胀声波圆族参数
    返回每个历史发射时刻 t_emit 对应的圆心坐标 (xc, 0) 与当前声波半径 R。
    """
    t_emit = np.linspace(0.0, t_total, num_pulses, endpoint=False)
    dt_elapsed = t_total - t_emit
    xc = mach * c * t_emit          # 历史发射时刻声源所在 x 位置
    radii = c * dt_elapsed          # 膨胀至今的声波球壳半径
    # 超音速时返回理论马赫半顶角 mu = arcsin(1 / Ma)
    mach_angle = np.arcsin(1.0 / mach) if mach >= 1.0 else None
    return xc, radii, mach_angle
```

---

## 4.3 二维标准型化简与跨音速混合型 Tricomi 方程

### 4.3.1 物理现场：冲破“音障”机翼上的椭圆—双曲混合流场

1947 年 10 月，人类航空史迎来惊心动魄的一页：试飞员查克·耶格尔驾驶贝尔 X-1 实验机首次突破 1 马赫“音障（Sound Barrier）”。为什么当飞行速度仅仅接近音速（自由来流马赫数 $\mathrm{Ma}_\infty \approx 0.85 \sim 0.98$）时，机翼会遭遇剧烈的气动抖振与阻力突增？

答案藏在一幅精妙绝伦的**空间变类型偏微分方程图景**之中！当亚音速气流流经弯曲凸起的机翼上表面时，流管截面积收缩迫使气流局部加速。于是，尽管飞机整体仍处于亚音速环境（无穷远处 $\mathrm{Ma} < 1$，流场受**椭圆型**方程支配），机翼背部上方却率先鼓起了一个局部超音速气泡区（$\mathrm{Ma}_{\mathrm{loc}} > 1$，流场瞬间切换为**双曲型**！）。分隔这两个世界的包络界面，正是局部流速恰好等于当地声速的**音速线（Sonic Line，$\mathrm{Ma}_{\mathrm{loc}} = 1$，抛物退化线）**。俄国力学大师恰普雷金（S. A. Chaplygin，1902）与意大利数学家特里科米（F. G. Tricomi，1923）发现：若对二维定常无旋可压缩气体动力学方程实施**速端变换（Hodograph Transformation）**——将流速大小 $q$ 与流动偏角 $\theta$ 反过来充当自变量，把流函数 $\psi(q,\theta)$ 充当未知函数——原本高度非线性的流体方程竟然精确化归为线性偏微分方程！在音速点 $q = c_*$ 附近作局部渐近展开（令 $y \propto 1 - q/c_*$ 度量亚音速程度，$x \propto \theta$ 度量流向偏角），便直接生长出了跨音速空气动力学的灵魂方程——**Euler–Tricomi 方程**：

$$y\,\partial_x^2 u + \partial_y^2 u = 0! \tag{4.14}$$

在解剖这尊跨界奇兽之前，让我们先运用 §4.1–§4.2 的余切主象征工具，一举打通二维二阶偏微分方程特征曲线网与局部标准型化简的几何脉络。

### 4.3.2 特征曲线坐标网、等温参数与高维黎曼曲率障碍

考虑平面开集 $\Omega \subset \mathbb{R}^2$ 上的一般二阶线性（或最高阶系数仅依赖 $(x,y)$ 的半线性）方程：

$$L u := A(x,y)\,u_{xx} + B(x,y)\,u_{xy} + C(x,y)\,u_{yy} + \text{低阶项} = 0, \tag{4.15}$$

其中光滑实系数满足 $|A| + |B| + |C| > 0$。对照定义 4.1（注意此处交叉项写为 $B u_{xy} = \frac{B}{2} u_{xy} + \frac{B}{2} u_{yx}$，故对称主象征矩阵为 $\begin{pmatrix} A & B/2 \\ B/2 & C \end{pmatrix}$，其行列式的 $-4$ 倍恰好就是传统教材中的代数判别式 $\mathcal{D}(x,y) := B(x,y)^2 - 4 A(x,y) C(x,y)$！），主象征特征方程 $\sigma_p(x,y;\,\phi_x, \phi_y) = 0$ 为：

$$A(x,y)\,\phi_x^2 + B(x,y)\,\phi_x \phi_y + C(x,y)\,\phi_y^2 = 0.$$

设曲线 $\Gamma = \{\phi(x,y) = \text{const}\}$ 为平面上的一条特征曲线，其切向量 $(dx, dy)$ 正交于梯度 $(\phi_x, \phi_y)$，即 $\phi_x\,dx + \phi_y\,dy = 0 \implies \frac{\phi_x}{\phi_y} = -\frac{dy}{dx}$。代入主象征零点条件消去 $(\phi_x, \phi_y)$，注意一次项自动翻转出一个关键的**负号**，得到**平面特征方向常微分方程**：

$$A(x,y)\,(dy)^2 - B(x,y)\,dx\,dy + C(x,y)\,(dx)^2 = 0 \iff \frac{dy}{dx} = \frac{B \pm \sqrt{B^2 - 4AC}}{2A} \quad (A \neq 0). \tag{4.16}$$

为什么二维二阶方程总能通过选取恰当的局部曲线坐标 $(\xi(x,y), \eta(x,y))$ 将最高阶主部化为极简标准型？根本无需死记冗长的链式法则二阶导数展开式——命题 4.1 的余切拉回公式已经替我们算好了一切！设光滑坐标变换 $\Psi(x,y) = (\xi(x,y), \eta(x,y))$ 的雅可比行列式 $\det D\Psi = \xi_x\eta_y - \xi_y\eta_x \neq 0$，在新坐标下方程化为 $\tilde{A}\,u_{\xi\xi} + \tilde{B}\,u_{\xi\eta} + \tilde{C}\,u_{\eta\eta} + \text{低阶项} = 0$。由命题 4.1，新系数矩阵无非是主象征二次型在新坐标梯度基底 $(\nabla\xi, \nabla\eta)$ 上的取值：

$$\tilde{A} = \sigma_p(\nabla\xi), \qquad \tilde{C} = \sigma_p(\nabla\eta), \qquad \tilde{B} = 2\mathcal{B}_p(\nabla\xi, \nabla\eta) := 2A\xi_x\eta_x + B(\xi_x\eta_y + \xi_y\eta_x) + 2C\xi_y\eta_y! \tag{4.17}$$

一眼望向式 $(4.17)$，三大标准型的几何构造水落石出：

**定理 4.3（二维二阶算子的特征曲线网与局部标准型化简定理）**
*设算子 $(4.15)$ 在点 $(x_0, y_0) \in \Omega$ 的邻域内保持单一几何类型（系数充分光滑）：*
1. *（双曲型：$\mathcal{D} = B^2 - 4AC > 0$）特征方程 $(4.16)$ 具有两个互异的光滑实根 $\lambda_+(x,y) \neq \lambda_-(x,y)$。由常微分方程局部流盒定理，分别积分两条横截实特征线族的首次积分 $\xi(x,y) = c_1$ 与 $\eta(x,y) = c_2$，它们在 $(x_0,y_0)$ 邻域内编织出一张光滑**双曲特征曲线坐标网**（$\xi_x\eta_y - \xi_y\eta_x \neq 0$）。因两族坐标线本身均为特征线，式 $(4.17)$ 立即给出 $\tilde{A} = \sigma_p(\nabla\xi) \equiv 0$ 且 $\tilde{C} = \sigma_p(\nabla\eta) \equiv 0$，而 $\tilde{B} \neq 0$，除以 $\tilde{B}$ 即得**第一双曲标准型**（再作 $45^\circ$ 旋转 $\alpha = \frac{\xi+\eta}{2}, \beta = \frac{\xi-\eta}{2}$ 即得弦振动第二标准型）：*
   $$u_{\xi\eta} + \text{低阶项} = 0 \quad \Longleftrightarrow \quad u_{\alpha\alpha} - u_{\beta\beta} + \text{低阶项} = 0.$$
2. *（抛物型：在开邻域内恒有 $\mathcal{D} = B^2 - 4AC \equiv 0$）此时二次型 $\sigma_p$ 在每点半定退化（不妨设 $A > 0$，则 $\sigma_p(p,q) = A\bigl(p + \frac{B}{2A}q\bigr)^2 \ge 0$）。积分唯一重根特征线族得到首次积分 $\xi(x,y) = c_1$，使得 $\tilde{A} = \sigma_p(\nabla\xi) \equiv 0$；再任取一个与之横截的独立光滑函数 $\eta(x,y)$（$\nabla\xi \nparallel \nabla\eta$）。由于半正定对称双线性型 $\mathcal{B}_p$ 满足 Cauchy–Schwarz 不等式 $|\mathcal{B}_p(\nabla\xi, \nabla\eta)|^2 \le \sigma_p(\nabla\xi)\,\sigma_p(\nabla\eta) = 0$，交叉系数 $\tilde{B} = 2\mathcal{B}_p(\nabla\xi,\nabla\eta)$ **自动恒等于零**！除以非零的 $\tilde{C} = \sigma_p(\nabla\eta)$ 即得**抛物标准型**：*
   $$u_{\eta\eta} + \text{低阶项} = 0.$$
3. *（椭圆型：$\mathcal{D} = B^2 - 4AC < 0$）平面上无任何实特征线。引入主象征逆矩阵诱导的二维黎曼度量 $g = \frac{1}{\sqrt{4AC - B^2}}\bigl(C\,dx^2 - B\,dx\,dy + A\,dy^2\bigr)$。寻找局部坐标 $(\alpha(x,y), \beta(x,y))$ 使 $\tilde{A} = \tilde{C} \neq 0$ 且 $\tilde{B} = 0$，在微分几何上完全等价于为二维曲面 $(\Omega, g)$ 寻找高斯**局部等温共形坐标（Isothermal Coordinates）**使 $g = e^{2\lambda(\alpha,\beta)}(d\alpha^2 + d\beta^2)$！记复坐标 $z = x + iy,\ w = \alpha + i\beta$，该共形条件化为一阶复线性 **Beltrami 拟共形映射方程**：*
   $$\partial_{\bar{z}} w = \mu(z)\,\partial_z w, \qquad |\mu(z)| < 1\ (\text{局部一致严格小于 } 1).$$
   *当 $A,B,C$ 实解析时可将特征方程复化由 §4.4 定理直接解出；当系数仅属于 Hölder 空间 $C^{0,\gamma}$（Korn–Lichtenstein 定理）乃至仅可测有界（Morrey–Bojarski 拟共形定理）时，局部同胚解依然存在，从而化为拉普拉斯**椭圆标准型**：*
   $$u_{\alpha\alpha} + u_{\beta\beta} + \text{低阶项} = 0.$$

> **【几何透视：为什么到了三维空间 $n \ge 3$，一般椭圆或双曲算子再也化不成常系数标准型了？】**
> 许多读者学完定理 4.3 后误以为三维变系数椭圆算子 $-\sum_{i,j=1}^3 a_{ij}(x)\partial_{x_i x_j}^2 u$ 也能通过弯曲坐标变换变成拉普拉斯算子 $-\Delta_y u + \text{低阶项}$。**绝无可能！** 让我们算一笔简单的自由度账：在 $n$ 维流形上，对称主象征矩阵 $a_{ij}(x)$（代表逆黎曼度量 $g^{ij}(x)$）拥有 $\frac{n(n+1)}{2}$ 个独立函数分量；而选取一套新坐标系 $y = \Psi(x)$ 加上方程整体乘一个非零共形因子 $e^{-2\lambda(x)}$，我们手里总共只有 $n + 1$ 个自由函数可供调配！
> - 当维数 $n = 2$ 时，$\frac{2\times 3}{2} = 3 = 2 + 1$，未知量与自由度完美持平——这正是“任何二维黎曼曲面局部必共形平坦”的奇迹；
> - 一旦踏入维数 $n \ge 3$，度量分量数 $\frac{n(n+1)}{2} > n + 1$（例如 $n=3$ 时 $6 > 4$，$n=4$ 时 $10 > 5$）！多出来的那部分绝对消不掉的几何刚性障碍，正是黎曼几何中的**曲率张量（三维 Cotton 张量与四维以上 Weyl 共形曲率张量）**！正因高维变系数方程无法靠换坐标偷懒化为常系数，现代 PDE 才必须发展出能量估计（第 7、12 章）与相空间拟微分算子（第 26 章）这两大重型武器。

### 4.3.3 跨音速 Euler–Tricomi 方程的半三次尖点特征网与混合边值拓扑

现在，让我们回到跨音速机翼方程——**Euler–Tricomi 方程** $y u_{xx} + u_{yy} = 0$（式 $(4.14)$）。这里 $A(x,y) = y,\ B(x,y) = 0,\ C(x,y) = 1$，判别式为 $\mathcal{D}(x,y) = -4y$。整个 $(x,y)$ 平面以**音速线 $y = 0$** 为界，呈现惊心动魄的三重几何景观：
1. **上半平面亚音速椭圆区（$y > 0$，$\mathcal{D} = -4y < 0$）**：无实特征线。引入等温变换 $\xi = x,\ \eta = \frac{2}{3} y^{3/2} > 0$，链式法则将方程化为轴对称广义势方程（Euler–Poisson–Darboux 椭圆型）：
   $$u_{\xi\xi} + u_{\eta\eta} + \frac{1}{3\eta}\,u_\eta = 0 \quad (\eta > 0).$$
   在此区域内，解如同静电场电势一样内部实解析且服从极值原理。
2. **水平音速线抛物退化层（$y = 0$，$\mathcal{D} = 0$）**：方程退化为 $u_{yy}(x,0) = 0$，主象征秩降为 $1$。
3. **下半平面超音速双曲区（$y < 0$，$\mathcal{D} = -4y > 0$）**：代入特征微分方程 $(4.16)$，得到 $y\,(dy)^2 + (dx)^2 = 0$，即：
   $$\frac{dx}{dy} = \pm \sqrt{-y} \qquad (y < 0).$$
   直接积分，立刻解出贯穿超音速区的两族实特征曲线——**半三次抛物线族（Semicubical Parabolas）**：
   $$\Gamma_+:\ \xi(x,y) := x - \frac{2}{3}(-y)^{3/2} = c_1, \qquad \Gamma_-:\ \eta(x,y) := x + \frac{2}{3}(-y)^{3/2} = c_2! \tag{4.18}$$

请凝视式 $(4.18)$ 在逼近音速线 $y \uparrow 0^-$ 时的几何奇观！由于 $\frac{dx}{dy} = \pm\sqrt{-y} \to 0$（即斜率 $\frac{dy}{dx} = \mp(-y)^{-1/2} \to \mp\infty$），从同一点 $(x_0, 0)$ 向下半平面发出的左行特征线 $\Gamma_+$ 与右行特征线 $\Gamma_-$，**全部以严格垂直于音速线（$90^\circ$ 正交）的姿态刺入 $y=0$，并在 $(x_0, 0)$ 处相切捏合成一个锋利的半三次尖点（Cusp）！**

这绝非代数巧合，而是精确的跨音速流体物理：当超音速微团向上减速趋近音速线（当地马赫数 $\mathrm{Ma}_{\mathrm{loc}} \downarrow 1$）时，由定理 4.2 的马赫角公式 $\mu = \arcsin(1/\mathrm{Ma}_{\mathrm{loc}}) \uparrow \frac{\pi}{2}$，左、右两翼马赫波阵面相对于主流方向的倾角双双张开至 $90^\circ$，最终在音速线上正面垂直汇合！在超音速区特征坐标 $(\xi, \eta)$ 下，Tricomi 方程化为含奇异声阻抗系数的双曲 Euler–Darboux 方程：

$$u_{\xi\eta} - \frac{1}{6(\eta - \xi)}\,(u_\xi - u_\eta) = 0 \qquad (\eta > \xi). \tag{4.19}$$

![图 4.4：跨音速机翼混合流物理图景与 Euler–Tricomi 方程的半三次尖点特征线网](./img/fig_4_4.png)

*图 4.4 跨音速飞行器的椭圆—双曲混合流场与 Euler–Tricomi 方程 $y u_{xx} + u_{yy} = 0$ 的特征几何。*(a) 超临界机翼背部的局部超音速双曲气泡镶嵌于亚音速椭圆流场之中；(b) 在速端平面上，上半平面无实特征线，下半平面两族半三次抛物特征线在音速线 $y=0$ 处垂直正交交汇形成半三次尖点，适定 Tricomi 混合问题仅允许在 $\sigma \cup \Gamma_{AC}$ 上赋边值而必须令出口特征边 $\Gamma_{BC}$ 保持自由。

更深刻的冲击出现在**边界条件的设置**上！倘若我们习惯性地把跨音速混合域 $\Omega$（设上半边界为连接 $A(-1,0)$ 与 $B(1,0)$ 的光滑椭圆弧 $\sigma \subset \{y>0\}$，下半边界由从 $A$ 出发的右行特征弧 $\Gamma_{AC}: x + 1 = \frac{2}{3}(-y)^{3/2}$ 与从 $B$ 出发的左行特征弧 $\Gamma_{BC}: 1 - x = \frac{2}{3}(-y)^{3/2}$ 在点 $C(0, -(3/2)^{2/3})$ 交汇围成）当成普通椭圆区域，在**全部闭合边界 $\sigma \cup \Gamma_{AC} \cup \Gamma_{BC}$ 上都强行指定 Dirichlet 边值 $u$**，会发生什么灾难？

答案是：**问题严重超定，光滑解根本不存在！** 原因就在双曲区的特征线因果传播：一旦给定了椭圆弧 $\sigma$ 和单侧入射特征弧 $\Gamma_{AC}$ 上的值，沿着双曲特征线网向右侧推进并经由音速线 $y=0$ 耦合反射后，出口特征弧 $\Gamma_{BC}$ 上的函数值已经被内部动力学**100% 唯一锁死**了！Tricomi（1923）严格证明：跨音速混合问题必须采用“**不完全开边界拓扑**”——仅在椭圆边界弧 $\sigma$ 与**其中一条**特征边界弧 $\Gamma_{AC}$ 上给定边值，而将另一条出口特征弧 $\Gamma_{BC}$ 彻底悬空自由（不设任何人为边界条件）！1956 年，女数学家莫拉维茨（Cathleen S. Morawetz）进一步利用精巧的 $(b u_x + c u_y)$ 能量乘子证明了一个震动航空工业界的定理：对于绕光滑翼型的全闭合跨音速无激波势流，边值问题在轮廓微扰下是不适定（超定）的——这从纯数学上雄辩地解释了：**为什么真实跨音速飞机一旦给机翼增加微小攻角或表面微小变形，光滑超音速气泡尾部就几乎必然崩裂出一道真实的压缩激波！**

### 4.3.4 计算实验室 II：Murman–Cole 类型自适应差分与跨音速混合求解器

在计算流体力学（CFD）史上，如何在同一张网格上数值求解像式 $(4.14)$ 这样“上半边椭圆、下半边双曲”的混合型方程，曾困扰了航空界整整二十年：如果全平面统一使用椭圆方程喜爱的二阶中心差分，在下半平面双曲区违背了马赫锥单向依赖域，迭代立刻发散振荡；如果全平面统一使用迎风差分，又破坏了上半平面椭圆区的各向同性双向耦合！

1971 年，Murman 与 Cole 提出了一项载入史册的保几何结构突破——**类型相关差分切换格式（Type-Dependent Differencing）**：在每一个网格点 $(x_i, y_j)$ 实时检测当地主象征判别式的符号！
- 在纵向 $y$ 方向上，全区域始终使用对称二阶中心差分 $\delta_{yy} u_{i,j} = \frac{u_{i,j+1} - 2u_{i,j} + u_{i,j-1}}{\Delta y^2}$；
- 在流向 $x$ 方向上，根据当地高度 $y_j$ 的正负（即当地处于亚音速还是超音速）**自动切换差分模板**：
  $$y_j\,(u_{xx})_{i,j} \approx \begin{cases} y_j\,\dfrac{u_{i+1,j} - 2u_{i,j} + u_{i-1,j}}{\Delta x^2}, & y_j \ge 0\ \text{（亚音速椭圆区：双向中心模板）}, \\[1.2ex] y_j\,\dfrac{u_{i,j} - 2u_{i-1,j} + u_{i-2,j}}{\Delta x^2}, & y_j < 0\ \text{（超音速双曲区：上游迎风后向模板！）}. \end{cases} \tag{4.20}$$

请注意式 $(4.20)$ 下半支的几何神来之笔：当主流从左向右（沿 $+x$ 方向）流动时，在 $y_j < 0$ 超音速区采用上游三点后向二阶差分 $(i, i-1, i-2)$，其数值依赖域完全包裹住了向左后方倾斜的物理过去马赫锥，同时下游出口边界 $x = x_{\max}$ 上的 $y < 0$ 段**天然不需要右边界条件**（矩阵行只依赖内部上游节点！），与 Tricomi 定理“出口特征边界悬空自由”的解析要求严丝合缝一致！

下面给出构建稀疏线性系统直接求解混合型 Euler–Tricomi 边值问题（对应 `sec04_03_tricomi_mixed_type.py` 核心模块）的精炼 Python 代码：

```python
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

def solve_tricomi_murman_cole(nx=121, ny=121, x_lim=(-1.5, 1.5), y_lim=(-1.0, 1.0)):
    """
    采用 Murman-Cole 类型自适应差分格式在矩形混合域求解 Euler-Tricomi 方程:
        y * u_xx + u_yy = 0
    边界拓扑配对:
      - 亚音速椭圆边界 (顶边 y=1, 底边 y=-1 入射段, 左边 x=x_min, 右边仅椭圆段 y>=0): Dirichlet 边值
      - 超音速双曲出口边界 (右边 x=x_max 且 y<0): 完全自由流出(无人工边值, 纯迎风内点格式闭合!)
    """
    x = np.linspace(x_lim[0], x_lim[1], nx)
    y = np.linspace(y_lim[0], y_lim[1], ny)
    dx, dy = x[1] - x[0], y[1] - y[0]
    N_tot = nx * ny
    rows, cols, vals = [], [], []
    rhs = np.zeros(N_tot)

    def idx(i, j):
        return j * nx + i

    for j in range(ny):
        yj = y[j]
        for i in range(nx):
            k = idx(i, j)
            # 1. 顶边 y=y_max (椭圆顶盖): 注入局部高斯扰动源模拟机翼厚度压力波
            if j == ny - 1:
                rows.append(k); cols.append(k); vals.append(1.0)
                rhs[k] = np.exp(-6.0 * (x[i] + 0.4) ** 2)
            # 2. 底边 y=y_min 或 左侧上游入射边界 i==0 (若 y<0 需给定 i=0,1 两列初值以启动二阶后向差分)
            elif j == 0 or i == 0 or (yj < 0.0 and i == 1):
                rows.append(k); cols.append(k); vals.append(1.0)
                # 在上游入射侧注入一束窄脉冲，观察其沿半三次抛物特征线弹射至音速线并折射!
                rhs[k] = 0.8 * np.exp(-25.0 * (yj + 0.6) ** 2) if i <= 1 else 0.0
            # 3. 右侧边界 i==nx-1 且处于亚音速椭圆区 y >= 0: 给定零远场电势/压力边值
            elif i == nx - 1 and yj >= 0.0:
                rows.append(k); cols.append(k); vals.append(1.0)
                rhs[k] = 0.0
            # 4. 内部节点 及 超音速自由流出右边界 (i==nx-1 且 yj < 0)
            else:
                # y 方向始终采用二阶中心差分: (u_{i,j+1} - 2 u_{i,j} + u_{i,j-1}) / dy^2
                rows.extend([k, k, k])
                cols.extend([idx(i, j + 1), k, idx(i, j - 1)])
                vals.extend([1.0 / dy**2, -2.0 / dy**2, 1.0 / dy**2])

                if yj >= 0.0:
                    # 亚音速椭圆区 (yj >= 0): x 方向对称中心差分
                    c_x = yj / (dx ** 2)
                    rows.extend([k, k, k])
                    cols.extend([idx(i + 1, j), k, idx(i - 1, j)])
                    vals.extend([c_x, -2.0 * c_x, c_x])
                else:
                    # 超音速双曲区 (yj < 0): x 方向上游三点迎风后向差分!
                    c_x = yj / (dx ** 2)
                    rows.extend([k, k, k])
                    cols.extend([k, idx(i - 1, j), idx(i - 2, j)])
                    vals.extend([c_x, -2.0 * c_x, c_x])

    A_mat = sp.csr_matrix((vals, (rows, cols)), shape=(N_tot, N_tot))
    u_sol = spla.spsolve(A_mat, rhs).reshape((ny, nx))
    return x, y, u_sol
```

![图 4.5：Tricomi 混合边值问题的类型自适应差分数值解](./img/fig_4_5.png)

*图 4.5 基于 Murman–Cole 类型自适应差分格式的 Euler–Tricomi 混合问题数值解。(a) 全场电势/流函数分布展现椭圆区（$y \ge 0$）的各向同性平滑衰减与双曲区（$y < 0$）严格沿半三次抛物特征轨线（白色点划线 $\Gamma_+^{\mathrm{beam}}, \Gamma_-^{\mathrm{refl}}$）传播、在音速线 $y=0$ 处尖点 $(x_*, 0)$ 反射并无伪影穿出右侧自由流出开边界的波束行为；(b) 椭圆区 ($y=+0.5$) 与双曲区 ($y=-0.5$) 水平切片波形对比。*

---

## 4.4 Cauchy–Kovalevskaya 定理与 Hadamard 适定性哲学

### 4.4.1 物理与工程悖论：为什么不能从海面重力场一步步向下推演海底矿藏？

在地球物理勘探与静电逆问题中，工程师们曾梦想过这样一种诱人的探测方案：科考船在平坦海面 $y = 0$ 上航行，利用高精度重力仪同时测出重力势 $u(x, 0) = f(x)$ 与铅垂重力加速度 $u_y(x, 0) = g(x)$。既然海水与无源岩层中的引力势严格满足二维拉普拉斯方程 $\Delta u = u_{xx} + u_{yy} = 0$，而水平面 $\{y = 0\}$ 关于拉普拉斯算子是**100% 标准的非特征超曲面**（主象征 $\sigma_p(0,1) = 1 \neq 0$！），我们难道不能像解波动方程 $\partial_t^2 u - \partial_x^2 u = 0$ 那样，把深度 $y > 0$ 当作“演化时间”，利用 $u_{yy} = -u_{xx}$ 一层一层向海底深处递推，直接算出地下任意深度处的引力场吗？

十九世纪中叶，柯西（A.-L. Cauchy）与俄国杰出女数学家索菲娅·柯瓦列夫斯卡娅（Sofia Kovalevskaya，1875）证明的一座宏伟丰碑，似乎为这个梦想盖上了“合法通行”的印章——只要数据是实解析的，局部解确实存在且唯一！然而，二十世纪初阿达马（J. Hadamard，1923）却用一行初等正弦函数击碎了这个幻梦：哪怕海面波浪给仪器带来幅度仅为 $10^{-15}$ 的高频微扰，向下推演不到几米深，计算结果就会发生 $e^{+ky}$ 级别的核爆式发散！

这两大定理的正面碰撞，催生了整个现代偏微分方程分析哲学的基石——**适定性（Well-Posedness）**。让我们先登上实解析世界的顶峰，再直面光滑与物理测量世界里的深渊。

### 4.4.2 非特征递推与优函数法：Cauchy–Kovalevskaya 定理的透明剖析

**定义 4.3（非特征超曲面与高阶 Cauchy 初值问题）**
设 $L$ 为 $\Omega \subset \mathbb{R}^n$ 上的 $m$ 阶偏微分算子，光滑超曲面 $\Sigma = \{\phi(x) = 0\}$（单位法向记为 $\boldsymbol{\nu} = \nabla\phi / |\nabla\phi|$）在点 $x_0 \in \Sigma$ 处满足**非特征条件**：

$$\sigma_p(L)(x_0, \boldsymbol{\nu}(x_0)) \neq 0.$$

在 $\Sigma$ 上给定 $m$ 个函数 $(\varphi_0, \varphi_1, \dots, \varphi_{m-1})$，要求在 $x_0$ 的某个开邻域 $U \subset \Omega$ 内寻找满足 $Lu = f$ 且在 $\Sigma \cap U$ 上匹配前 $(m-1)$ 阶法向导数

$$u|_{\Sigma} = \varphi_0, \quad \partial_{\boldsymbol{\nu}} u|_{\Sigma} = \varphi_1, \quad \dots, \quad \partial_{\boldsymbol{\nu}}^{m-1} u|_{\Sigma} = \varphi_{m-1} \tag{4.21}$$

的解 $u$，称为跨越非特征面 $\Sigma$ 的 **$m$ 阶 Cauchy 初值问题**。

**定理 4.4（Cauchy–Kovalevskaya 实解析局部存在唯一性定理）**
*设超曲面 $\Sigma \subset \mathbb{R}^n$ 在点 $x_0 \in \Sigma$ 附近是**实解析（Real Analytic，$C^\omega$）**的，且在 $x_0$ 处关于 $m$ 阶拟线性偏微分方程*

$$\sum_{|\alpha| = m} a_\alpha\bigl(x, u, \dots, \partial^{m-1} u\bigr)\,\partial^\alpha u = f\bigl(x, u, \dots, \partial^{m-1} u\bigr) \tag{4.22}$$

*满足非特征条件 $\sum_{|\alpha|=m} a_\alpha(x_0, \Phi_0)\,\boldsymbol{\nu}(x_0)^\alpha \neq 0$（其中 $\Phi_0$ 由初值 $(4.21)$ 在 $x_0$ 处唯一决定）。若所有系数 $a_\alpha$、右端函数 $f$ 以及 $\Sigma$ 上的 Cauchy 初值 $\varphi_0, \dots, \varphi_{m-1}$ 在各自自变量的相应点邻域内均为**实解析函数**，则在 $x_0$ 的某个充分小开球邻域 $B_\delta(x_0) \subset \mathbb{R}^n$ 内，Cauchy 问题 $(4.21)$–$(4.22)$ **存在唯一的实解析解** $u \in C^\omega(B_\delta(x_0))$！*

> **【警惕非特征假设失效的反例：柯瓦列夫斯卡娅的零收敛半径幂级数！】**
> 为什么定理 4.4 死死咬住“非特征条件 $\sigma_p(x_0, \boldsymbol{\nu}) \neq 0$”不放？柯瓦列夫斯卡娅本人在 1875 年的博士论文中给出了一个石破天惊的警示！考察一维热方程 $\partial_t u = \partial_x^2 u$，选择水平直线 $\Sigma = \{t = 0\}$ 作初值面。前面 §4.2 已知 $\{t=0\}$ 恰好是热方程的**特征线**（因为二阶项里没有 $\partial_t^2 u$，$\sigma_p(0,1) = 0$）！尽管如此，如果我们给定完全合法的实解析初值 $u(x, 0) = \frac{1}{1 - x} = \sum_{j=0}^\infty x^j$（在 $|x| < 1$ 内绝对收敛！），方程 $\partial_t u = \partial_x^2 u$ 依然允许我们算出原点处**所有阶时间导数**：
> $$\partial_t^k u(x, 0) = \partial_x^{2k}\left(\frac{1}{1-x}\right) = \frac{(2k)!}{(1 - x)^{2k+1}} \implies \partial_t^k u(0,0) = (2k)!\,!$$
> 于是我们毫不费力地写出了唯一的形式幂级数解：
> $$u_{\mathrm{formal}}(x, t) = \sum_{k=0}^\infty \frac{\partial_t^k u(x,0)}{k!}\,t^k = \sum_{k=0}^\infty \frac{(2k)!}{k!}\,\frac{t^k}{(1 - x)^{2k+1}}!$$
> 数一数阶乘比值：通项系数 $\frac{(2k)!}{k!} \sim 4^k k! \to +\infty$ 比任何指数函数增长都快！无论 $t \neq 0$ 多么微乎其微（哪怕 $t = 10^{-1000}$），这个级数都**发散得一塌糊涂（收敛半径严格等于 $0$）**！原因一目了然：每推一步一阶时间导数 $\partial_t$，右边就透支了**两阶**空间导数 $\partial_x^2$，导致阶乘阶数翻倍失控；唯有在**非特征面**上，$m$ 阶法向导数恰好同阶匹配 $m$ 阶切向导数，阶乘增长才能被收服！

**【定理 4.4 的证明几何策略：化归与柯西优函数屏障（Method of Majorants）】**
定理 4.4 的魅力在于它完全**不关心方程是椭圆、双曲还是超双曲**——只要非特征且实解析，统统一网打尽！其证明由三步精巧的几何降维与代数控制组成：

**第一步（解析拉直与一阶拟线性方程组化归）**：利用实解析微分同胚将 $\Sigma$ 拉直为 $\{x_n = 0\}$，$x_0 = 0$，记切向坐标为 $x' = (x_1, \dots, x_{n-1})$，再减去初值多项式使新未知函数在 $\{x_n=0\}$ 上初值全为零。由于非特征条件保证纯法向最高阶导数 $\partial_{x_n}^m u$ 的系数 $a_{(0,\dots,0,m)}$ 在原点非零，我们可以两边同除以该系数，将方程显式解出为 $\partial_{x_n}^m u = F(x', x_n, \{\partial^\beta u\}_{|\beta|\le m, \beta_n < m})$。接着，将所有阶数小于 $m$ 的偏导数打包定义为向量未知函数 $\mathbf{U} = (\partial^\beta u)_{|\beta| \le m-1} \in \mathbb{R}^M$（再把自变量 $x'$ 也并入作平凡分量以消除显式坐标依赖），高阶标量方程立即等价转化为齐次初值的一阶拟线性柯西标准方程组：

$$\partial_{x_n} \mathbf{U} = \sum_{j=1}^{n-1} B_j(\mathbf{U})\,\partial_{x_j}\mathbf{U} + \mathbf{c}(\mathbf{U}), \qquad \mathbf{U}(x', 0) = \mathbf{0}, \tag{4.23}$$

其中矩阵 $B_j(\mathbf{U})$ 与向量 $\mathbf{c}(\mathbf{U})$ 在 $\mathbf{U} = \mathbf{0}$ 邻域内实解析。在 $x_n = 0$ 处对式 $(4.23)$ 反复关于 $x_n$ 与 $x'$ 求偏导，由数学归纳法立知：**原点处所有阶偏导数 $\partial^\alpha \mathbf{U}(0)$ 均由 $B_j, \mathbf{c}$ 在零点的泰勒系数通过纯粹的加法与乘法（不含减法抵消！）唯一递推确定**——这直接锁死了实解析解的**唯一性**！

**第二步（优函数控制关系的传递性）**：若两个形式幂级数 $f(z) = \sum_\gamma f_\gamma z^\gamma$ 与 $F(z) = \sum_\gamma F_\gamma z^\gamma$（$F_\gamma \ge 0$）满足每一项系数模长被控制 $|f_\gamma| \le F_\gamma$，记为 $f \ll F$（称 $F$ 为 $f$ 的**优函数 Majorant**）。由于递推式 $(4.23)$ 计算高阶导数时只用到加法、乘法与求导，若实解析矩阵/向量的每个分量都被同一个正系数实解析标量函数 $\mathcal{M}(\mathbf{U})$ 优控（即 $B_{j,pq} \ll \mathcal{M},\ c_p \ll \mathcal{M}$），且标量优控问题

$$\partial_{x_n} V = \mathcal{M}(V, \dots, V)\left(M \sum_{j=1}^{n-1} \partial_{x_j} V + 1\right), \qquad V(x', 0) = 0$$

拥有收敛幂级数解 $V(x', x_n) = \sum_\alpha V_\alpha x^\alpha$（$V_\alpha \ge 0$），则由归纳单调性立得 $|\mathbf{U}_{p,\alpha}| \le V_\alpha$，从而原形式级数 $\mathbf{U}(x)$ 在 $V$ 的收敛域内**绝对一致收敛**，必为真实解析解！

**第三步（一维几何级数伞状屏障显式求解）**：因 $B_j, \mathbf{c}$ 在 $\mathbf{U}=\mathbf{0}$ 处实解析，由多复变 Cauchy 积分估计，存在常数 $C > 0, R > 0$，使得所有系数一致被几何级数优控：$\mathcal{M}(V,\dots,V) = \frac{C}{1 - M V / R}$。现在施展点睛之笔——寻找仅依赖加权单变量 $z := x_1 + \dots + x_{n-1} + \theta\,x_n$（待定大斜率参数 $\theta > 0$！）的一维行波优函数 $V(x', x_n) = w(z)$（注意由于要求 $V(x',0) \ge 0$ 优控零初值，只需 $w(0) = 0$ 且所有导数 $w^{(k)}(0) \ge 0$！）：代入将偏微分方程瞬间坍缩为一阶常微分方程：

$$\left(\theta - \frac{C M (n-1)}{1 - M w / R}\right) w'(z) = \frac{C}{1 - M w / R}!$$

只需取固定常数 $\theta > C M (n-1)$（例如 $\theta = 2 C M n$），在 $w = 0$ 处左边括号严格为正，分离变量立解得显式二次代数根：

$$w(z) = \frac{R}{M}\left(1 - \frac{C M(n-1)}{\theta} - \sqrt{\left(1 - \frac{C M(n-1)}{\theta}\right)^2 - \frac{2 C M}{\theta R}\,z}\right),$$

它在 $|z| < \delta_0$ 内显然是实解析的，且二项式展开每一项系数严格非负！故在菱形邻域 $|x_1| + \dots + |x_{n-1}| + \theta |x_n| < \delta_0$ 内，$\mathbf{U}(x)$ 实解析收敛，定理得证！$\blacksquare$

### 4.4.3 Hadamard 拉普拉斯 Cauchy 反例与边界拓扑配对铁律

既然 Cauchy–Kovalevskaya 定理如此普适优美，为什么我们在研究静电场和稳态流体时从不使用 Cauchy 初值问题，而非要改提闭合边界上的边值问题？1923 年，阿达马写下了下面这组简短得令人发指、却彻底改写数学史的方程：

在二维上半平面 $\mathbb{R} \times (0, +\infty)$ 上，考察拉普拉斯方程跨越非特征直线 $\{y = 0\}$ 的一族带波数参数 $k \in \mathbb{N}^+$（及光滑度指数 $p \ge 1$）的实解析 Cauchy 问题：

$$\begin{cases} u_{xx} + u_{yy} = 0, & x \in \mathbb{R},\ y > 0, \\[0.8ex] u(x, 0) = 0, \quad u_y(x, 0) = \dfrac{1}{k^p}\,\sin(kx). & \end{cases} \tag{4.24}$$

根据定理 4.4，对于每一个固定的正整数 $k$，初值 $0$ 与 $k^{-p}\sin(kx)$ 都是整实解析函数，故必有**唯一**的实解析解。利用分离变量法一秒钟就能写出这个唯一解：

$$u_k(x, y) = \frac{\sinh(ky)}{k^{p+1}}\,\sin(kx) = \frac{e^{ky} - e^{-ky}}{2\,k^{p+1}}\,\sin(kx)! \tag{4.25}$$

现在，让我们用物理学家的眼睛盯住式 $(4.24)$ 与式 $(4.25)$，看看当扰动频率 $k \to +\infty$ 时发生了怎样毛骨悚然的灾难：
1. **在初值边界 $y = 0$ 上**：初值振幅 $|u_y(x,0)| \le k^{-p} \to 0$。如果取 $p = 10$，那么不仅初值本身趋于零，甚至它的前 $9$ 阶导数也在全实轴上一致趋于零！若把振幅换成超多项式衰减的 $e^{-\sqrt{k}}\sin(kx)$，则当 $k \to \infty$ 时，初值在**无穷阶光滑空间 $C^\infty(\mathbb{R})$ 的每一阶范数下都一致收敛于绝对零初值 $(0, 0)$**（在任何物理实验仪器看来，这就是纯粹的背景热噪声，与零毫无区别！）；
2. **在区域内部任意微小的深度 $y > 0$ 处**（哪怕只往内部走一毫米 $y = 10^{-3}$！）：双曲正弦函数 $\sinh(ky) \sim \frac{1}{2}e^{ky}$ 以**指数速率疯狂爆炸**，彻底碾压分母上任何有限幂次 $k^{p+1}$ 乃至亚指数因子 $e^{-\sqrt{k}}$：
   $$\sup_{x \in \mathbb{R}} |u_k(x, y)| = \frac{\sinh(ky)}{k^{p+1}} \xrightarrow{k \to +\infty} +\infty!$$
   原本对应零初值的唯一精确解明明是 $u \equiv 0$，可初值仅仅混入了 $10^{-15}$ 的高频涟漪，内部解就在咫尺之遥飙升至无穷大！

不仅“连续依赖性”灰飞烟灭，我们用线性叠加原理把这些高频模态串起来，甚至能直接在 **$C^\infty$ 光滑世界里彻底摧毁局部解的存在性**：

**定理 4.5（Hadamard 椭圆 Cauchy 问题在 $C^\infty$ 拓扑下的失稳与局部无解定理）**
*存在无穷阶光滑实值函数 $g \in C^\infty(\mathbb{R})$，使得拉普拉斯 Cauchy 问题 $u_{xx} + u_{yy} = 0,\ u(x,0) = 0,\ u_y(x,0) = g(x)$ 在原点 $(0,0)$ 的**任何单侧开邻域** $B_\varepsilon(0) \cap \{y \ge 0\}$ 上都**不存在** $C^2$ 解（甚至不存在连到边界的分布解）！*

**证明**：取稀疏几何级数波数 $k_j = 4^j$（$j = 1,2,\dots$），令初值函数为

$$g(x) := \sum_{j=1}^\infty e^{-\sqrt{k_j}}\,\cos(k_j x) = \sum_{j=1}^\infty e^{-2^j}\,\cos(4^j x).$$

因对任意求导阶数 $m \ge 0$，$\sum_{j=1}^\infty (4^j)^m e^{-2^j} < \infty$ 在 $\mathbb{R}$ 上绝对一致收敛，故 $g \in C^\infty(\mathbb{R})$ 是极其完美的光滑函数（唯独不是实解析函数！）。假设在某半圆盘 $D_\varepsilon^+ = \{x^2 + y^2 < \varepsilon^2,\ y \ge 0\}$ 上存在解 $u \in C^2(D_\varepsilon^+)$。由对称反射延拓 $u(x, -y) := -u(x, y)$（注意在 $y=0$ 处 $u(x,0)=0$ 且 $u_{yy}(x,0) = -u_{xx}(x,0) = 0$，故奇延拓后的 $u$ 在整个开圆盘 $B_\varepsilon(0)$ 内属于 $C^2$ 且满足 $\Delta u = 0$！）。但如第 5 章 §5.5 将严格证明的那样，任何开圆盘内的调和函数**必然在圆盘内部实解析**！既然 $u(x,y)$ 在原点邻域内实解析，限制到直径线段 $(-\varepsilon, \varepsilon) \times \{0\}$ 上的法向导数 $g(x) = u_y(x,0)$ 也必须在 $x = 0$ 附近实解析！然而对 $g(x)$ 求 $2m$ 阶导数在 $x=0$ 取值：$|g^{(2m)}(0)| = \sum_{j=1}^\infty 4^{2mj} e^{-2^j} \ge 4^{2mj} e^{-2^j}$；对每个 $m$ 选 $j = m$，发现 $|g^{(2m)}(0)|^{1/(2m)} / (2m) \ge 4^m e^{-2^m/(2m)} / (2m) \to +\infty$（违背实解析函数导数 Cauchy 增长界 $|g^{(n)}(0)| \le C^n n!$），矛盾！故局部解根本不存在！$\blacksquare$

正是为了将这种数学上看似有解析级数、物理上却毫无预测价值的病态定解问题挡在门外，阿达马提出了统治现代偏微分方程百年的**适定性哲学**：

**定义 4.4（Hadamard 适定性三公理，Well-Posedness）**
给定物理模型导出的偏微分方程及定解边界条件，在选定的反映有限测量精度的自然函数空间对 $(\mathcal{X}_{\mathrm{data}}, \mathcal{Y}_{\mathrm{sol}})$（如 $C^k$、Hölder 空间 $C^{k,\gamma}$ 或 Sobolev 能量空间 $H^s$，而非苛刻的实解析空间 $C^\omega$！）中，称该定解问题是**适定的**，若同时满足：
1. **存在性（Existence）**：对 $\mathcal{X}_{\mathrm{data}}$ 中任意容许定解数据，在 $\mathcal{Y}_{\mathrm{sol}}$ 中至少存在一个解；
2. **唯一性（Uniqueness）**：该解在 $\mathcal{Y}_{\mathrm{sol}}$ 中是唯一的；
3. **连续依赖性 / 稳定性（Continuous Dependence）**：数据在 $\mathcal{X}_{\mathrm{data}}$ 拓扑下的微小扰动，仅引起解在 $\mathcal{Y}_{\mathrm{sol}}$ 拓扑下的微小变化（对于线性问题，等价于先验稳定性估计 $\|u\|_{\mathcal{Y}_{\mathrm{sol}}} \lesssim \|\text{data}\|_{\mathcal{X}_{\mathrm{data}}}$）。

违反上述任一条即称为**不适定问题（Ill-Posed Problem）**（如地球物理重力向下延拓、医学电阻抗成像与第 6 章 §6.2 图像逆向热去模糊，在现代计算科学中必须引入先验高频截断或 Tikhonov 变分正则化方能求解）。

> **【几何透视：为什么椭圆必须配“闭边界”，双曲必须配“类空开初值面”？】**
> 站在主象征与傅里叶平面波试探 $e^{i\xi x + \lambda y}$ 的高度，三类方程与定解边界拓扑的配对法则不再是死记硬背的教条，而是主象征根分布的必然宿命：
> - **椭圆算子**（$u_{xx} + u_{yy} = 0$）：特征根 $\lambda = \pm|\xi|$ 为**成对正负实根**！既有一支指数衰减模 $e^{-|\xi|y}$，必伴随着一支指数爆炸模 $e^{+|\xi|y}$。若只在单侧边界 $y=0$ 给两个 Cauchy 条件，两个条件合谋同时激活了 $e^{+|\xi|y}$，引发高频爆炸；**唯有把边界拆开围成一个闭合口袋 $\partial\Omega$**（例如在 $y=0$ 给一个条件，在无穷远或顶盖 $y=L$ 给另一个条件），两端边界才能各自驯服朝向另一端增长的指数模，令内部解温和受控！
> - **双曲算子**（$u_{tt} - c^2 u_{xx} = 0$）：特征根 $\lambda = \pm i c|\xi|$ 为**成对纯虚根**！模长 $|e^{\pm i c|\xi| t}| \equiv 1$ 永远有界振荡、绝不指数发散！因此，在**类空非特征开超曲面**（法向严格落在余切波法向锥内部，如 $\{t=0\}$）上同时给定两个 Cauchy 初值 $(u, u_t)$，过去光锥自动锁死紧支依赖域，能量完美守恒；反过来，若异想天开在闭合时空矩形盒 $\partial([0,\pi]\times[0,T])$ 四周给定波动方程的 Dirichlet 边值，声波在盒壁间来回无耗散反射产生小分母共振，反而变得极端不适定（见习题 4.5）！
> - **抛物算子**（$u_t - \kappa u_{xx} = 0$）：**单实根** $\lambda = -\kappa|\xi|^2 < 0$！正向推进 $t > 0$ 时 $e^{-\kappa|\xi|^2 t}$ 强力碾平高频，但因为关于时间只有一阶导数，在底盖 $\{t=0\}$ **只能给一个初值** $u(x,0)$，配上侧面空间边界 $\partial\Omega\times(0,T)$ 构成“无顶盖的过去抛物杯子” $\partial_p\Omega_T$，且严禁向过去 $t < 0$ 倒退！

![图 4.6：Hadamard 椭圆 Cauchy 反例的高频指数爆炸与适定边值拓扑配对图谱](./img/fig_4_6.png)

*图 4.6 Hadamard 椭圆 Cauchy 问题的高频指数雪崩与偏微分方程适定边值拓扑配对法则。(a) 尽管边界 $y=0$ 上的初始斜率扰动 $\frac{1}{k}\sin(kx)$ 随频率 $k$ 增大一致衰减趋零，拉普拉斯方程内部解 $\frac{\sinh(ky)}{k^2}\sin(kx)$ 却按 $e^{ky}/(2k^2)$ 灾难性爆炸（$k=10$ 峰值达 $9.04$），右侧对数增长曲线揭示高频模态失稳机制；(b) 由主象征特征根分布决定的椭圆（闭合边界 $\partial\Omega$）、双曲（类空开初值面 $\Sigma_0$ 与过去因果光锥 $D(x_0,t_0)$）、抛物（无顶盖过去柱面 $\partial_p\Omega_T$）三大适定定解边界配对图谱。*

---

## 4.5 光滑世界里的惊雷：Hans Lewy 无解线性方程与三维 CR 几何

### 4.5.1 百年幻觉的破灭：不加任何边界条件的线性方程也会局部无解吗？

行文至此，细心的读者或许已经在心里建立起了一幅让人安心的图景：诚然，Hadamard 反例表明，如果我们贪心地在椭圆方程上强加“错误的边界条件”（单侧 Cauchy 初值），光滑解可能会不存在；但倘若我们**根本不附加任何初值或边界条件**，仅仅在开集内部考察一个系数无穷光滑（甚至只是一次多项式！）的线性偏微分方程 $L u = f(x)$，并且只奢望在某一点周围芝麻大的一块微小邻域 $B_\varepsilon(x_0)$ 里找到**随便某一个**解 $u$——这总该无条件成立吧？

整整一个世纪里，全世界最顶尖的分析学家们对此深信不疑。更有两个强有力的定理似乎印证着这一信念：
1. 在实解析范畴内，Cauchy–Kovalevskaya 定理（定理 4.4）保证只要系数与 $f$ 实解析且主象征不全为零，局部实解析解永远存在；
2. 在广义函数与光滑函数范畴内，马尔格兰日（B. Malgrange）与埃伦普赖斯（L. Ehrenpreis）于 1954–1956 年刚刚独立证明了辉煌的 **Malgrange–Ehrenpreis 基本解定理**：对于**任意非零常系数线性偏微分算子** $P(\partial)$，皆存在基本解 $E \in \mathcal{D}'(\mathbb{R}^n)$ 使 $P(\partial) E = \delta_0$，从而对任意紧支光滑源项 $f \in C_c^\infty(\mathbb{R}^n)$（乃至任意 $f \in C^\infty(\mathbb{R}^n)$），方程 $P(\partial) u = f$ 在全空间上**恒有光滑解**！

人们顺理成章地猜测：把常系数稍微换成最温顺的一次线性多项式变系数，至少在局部小邻域里总能用冻结系数微扰法造出一个解吧？

1957 年，《数学年刊》（*Annals of Mathematics*）发表了德裔美国数学家汉斯·列维（Hans Lewy）一篇仅有短短 4 页的论文，如同晴空霹雳般震碎了整个二十世纪偏微分方程界的这一百年幻觉！Lewy 写下了三维欧氏空间 $\mathbb{R}^3_{x,y,t}$ 中一个外表平淡无奇的一阶复系数线性偏微分方程：

$$\mathcal{L} u := \left(\partial_x + i\,\partial_y - 2i(x + iy)\,\partial_t\right) u = f(x, y, t). \tag{4.26}$$

请看清这个算子的面貌：它的三个系数分别是常数 $1$、常数 $i$ 和最简单的一次多项式 $-2i(x+iy)$（处处整实解析！）；它的主象征 $\sigma_p(\mathcal{L})(x,y,t;\,\xi,\eta,\tau) = \xi + i\eta - 2i(x+iy)\tau$ 在每一点都不恒为零（无任何系数退化奇点！）；而且我们**不施加任何边界条件或初值条件**。然而 Lewy 证明：存在无穷多无穷阶光滑函数 $f \in C^\infty(\mathbb{R}^3)$，使得方程 $(4.26)$ 在 $\mathbb{R}^3$ 的**任何一个非空开子集 $U$ 上，连一个广义函数（分布）弱解 $u \in \mathcal{D}'(U)$ 都根本不存在**！

这一反例绝非某位代数学家闭门造车硬凑出来的病态怪胎。恰恰相反——正如庞加莱（H. Poincaré，1907）的多复变几何思想与后来微局部分析所揭示的那样——**Hans Lewy 算子 $\mathcal{L}$ 是四维复空间 $\mathbb{C}^2$ 中三维单位球面 $S^3$ 上最自然、最对称的几何算子！**

### 4.5.2 几何揭秘：三维球面 $S^3 \subset \mathbb{C}^2$、海森堡群与切向 CR 算子 $\bar{\partial}_b$

为了看清式 $(4.26)$ 从何而来，让我们回忆单复变函数论中的一个基本事实：在复平面 $\mathbb{C}$ 的单位圆盘 $D = \{|w| < 1\}$ 内，全纯函数 $F(w)$ 由圆盘内部的 Cauchy–Riemann 方程 $\partial_{\bar{w}} F = 0$ 刻画；限制到一维圆周边界 $S^1 = \partial D$ 上时，由于圆周只有实一维，切空间里装不下一维复子空间，圆周本身并不对单个边界函数施加局部微分方程（尽管它的正负傅里叶级数需要分离）。

**一旦进入二维复空间 $\mathbb{C}^2$（实四维空间！），几何维度发生了质的飞跃！** 考虑 $\mathbb{C}^2$ 中的单位四维开球 $B^4 := \{(w_1, w_2) \in \mathbb{C}^2 : |w_1|^2 + |w_2|^2 < 1\}$ 及其三维光滑球面边界 $S^3 = \partial B^4$。仿照把单位圆盘展平为上半平面的 Möbius 变换，我们实施多复变**凯莱双全纯变换（Cayley Biholomorphic Transform）**（挖去球面北极点 $(0,1)$）：

$$z_1 = \frac{w_1}{1 - w_2}, \qquad z_2 = i\,\frac{1 + w_2}{1 - w_2}. \tag{4.27}$$

一行初等复数代数立得恒等式：

$$\operatorname{Im} z_2 - |z_1|^2 = \frac{z_2 - \bar{z}_2}{2i} - \frac{|w_1|^2}{|1 - w_2|^2} = \frac{1 - |w_1|^2 - |w_2|^2}{|1 - w_2|^2}!$$

看！凯莱变换 $(4.27)$ 将四维单位开球 $B^4$ 双全纯等距地映射为 $\mathbb{C}^2$ 中的**西格尔上半空间（Siegel Upper Half-Space）**：

$$\mathcal{U} := \left\{(z_1, z_2) \in \mathbb{C}^2 : \operatorname{Im} z_2 > |z_1|^2\right\},$$

并将去北极点的三维球面 $S^3 \setminus \{(0,1)\}$ 精确压平为它的三维实超曲面边界：

$$M := \partial\mathcal{U} = \left\{(z_1, z_2) \in \mathbb{C}^2 : \operatorname{Im} z_2 = |z_1|^2\right\}! \tag{4.28}$$

现在，我们可以用三维实空间坐标 $(x, y, t) \in \mathbb{R}^3$ 对边界流形 $M$ 作全局光滑参数化：令 $z_1 = x + iy$，$\operatorname{Re} z_2 = t$，则边界方程 $\operatorname{Im} z_2 = |z_1|^2 = x^2 + y^2$ 唯一锁定了嵌入映射：

$$\Phi : \mathbb{R}^3_{x,y,t} \xrightarrow{\sim} M \subset \mathbb{C}^2, \qquad \Phi(x, y, t) = \bigl(x + iy,\ t + i(x^2 + y^2)\bigr).$$

让我们向大自然发问：**设 $F(z_1, z_2)$ 是西格尔半空间 $\mathcal{U}$ 内部的一个全纯函数（即同时满足 $\frac{\partial F}{\partial\bar{z}_1} = 0$ 与 $\frac{\partial F}{\partial\bar{z}_2} = 0$），且光滑延拓到三维边界 $M$ 上得到边界函数 $u(x,y,t) := F\bigl(x+iy,\ t + i(x^2+y^2)\bigr)$。那么边界函数 $u(x,y,t)$ 在三维流形 $M$ 内部必须自动满足什么偏微分方程？**

在三维流形 $M$ 的每一点处，实切空间 $T_p M$ 是三维的，它在环境空间 $\mathbb{C}^2$ 的复结构 $J$（乘以 $i$）作用下包含一个唯一的**二维最大复切平面（即一维复切子空间 $H_p M := T_p M \cap J(T_p M)$，称为 CR 接触平面）**！用链式法则直接在参数坐标 $(x,y,t)$ 下求导：注意到 $z_1 = x+iy,\ \bar{z}_1 = x-iy,\ z_2 = t + i(x^2+y^2),\ \bar{z}_2 = t - i(x^2+y^2)$，先作用复导数 $\partial_x + i\partial_y$：
- $(\partial_x + i\partial_y) z_1 = 1 + i(i) = 0$，而 $(\partial_x + i\partial_y)\bar{z}_1 = 1 + i(-i) = 2$；
- $(\partial_x + i\partial_y)(x^2 + y^2) = 2x + 2iy = 2(x + iy)$，故 $(\partial_x + i\partial_y) z_2 = 2i(x+iy)$，$(\partial_x + i\partial_y)\bar{z}_2 = -2i(x+iy)$；
- 再对 $t$ 求导：$\partial_t z_1 = \partial_t\bar{z}_1 = 0$，而 $\partial_t z_2 = 1,\ \partial_t\bar{z}_2 = 1$！

为了消去非反全纯导数项 $\frac{\partial F}{\partial z_2}$，只需用 $(\partial_x + i\partial_y) u$ 减去 $2i(x+iy)\partial_t u$！所有全纯导数项 $\frac{\partial F}{\partial z_1}, \frac{\partial F}{\partial z_2}$ 在相减瞬间**恒等归零**，留下黄金恒等式：

$$\left(\partial_x + i\partial_y - 2i(x + iy)\partial_t\right) u(x,y,t) = \left.\left(2\frac{\partial F}{\partial\bar{z}_1} - 4i z_1 \frac{\partial F}{\partial\bar{z}_2}\right)\right|_M! \tag{4.29}$$

真相大白！左边括号里的微分算子，一字不差正是 **Hans Lewy 算子 $\mathcal{L}$**！

**定义 4.5（切向 Cauchy–Riemann 算子 $\bar{\partial}_b$ 与三维海森堡接触群 $\mathbb{H}^1$）**
1. 称算子 $\bar{\partial}_b := \frac{1}{2}\mathcal{L} = \frac{1}{2}(\partial_x + i\partial_y) - i(x+iy)\partial_t$ 为西格尔半空间边界 $M \simeq S^3 \setminus \{\text{pt}\}$ 上的**切向 Cauchy–Riemann 算子（Tangential CR Operator）**。由式 $(4.29)$，$\mathcal{U}$ 内任意全纯函数 $F$ 的光滑边界值 $u = F|_M$ 必然是齐次 Lewy 方程的解：$\mathcal{L} u = 0$（称为 **CR 函数**）。
2. 将 $\mathcal{L} = X + i Y$ 拆分为实部与虚部两个实切向量场：
   $$X := \partial_x + 2y\,\partial_t, \qquad Y := \partial_y - 2x\,\partial_t.$$
   它们恰好张成第 3 章 §3.2 接触几何中的标准**接触分布** $\ker\theta$（其中接触 1-形式 $\theta = dt + 2(x\,dy - y\,dx)$ 满足最大不可积条件 $\theta \wedge d\theta = 4\,dx\wedge dy\wedge dt \neq 0$），其李括号交换子
   $$[X, Y] = X Y - Y X = -4\,\partial_t \notin \operatorname{span}\{X, Y\} \tag{4.30}$$
   精确刻画了三维球面 $S^3$ 的严格拟凸性（正定 Levi 形式）！同时，$\mathcal{U}$ 的全纯平移自同构群在 $\mathbb{R}^3$ 上诱导非交换**海森堡群（Heisenberg Group）$\mathbb{H}^1$** 乘法：
   $$(a, b, c) \star (x, y, t) := \bigl(a + x,\ b + y,\ c + t - 2(a y - b x)\bigr), \tag{4.31}$$
   向量场 $X, Y$ 与 Hans Lewy 算子 $\mathcal{L}$ 关于海森堡左平移 $L_p(q) := p \star q$ 是**严格左不变的**：$\mathcal{L}(u \circ L_p) = (\mathcal{L} u) \circ L_p$！

> **【几何透视：为什么切向 CR 身份注定了 $\mathcal{L} u = f$ 对一般光滑源项无解？】**
> 想通了 $\mathcal{L} = 2\bar{\partial}_b$ 是三维球面 $S^3$ 上的切向全纯边界算子，Lewy 无解之谜便不再神秘：齐次方程 $\mathcal{L}u = 0$ 的解不是普通的三维实函数，而是四维复球内部全纯函数限制在边界上的“全纯影子”（服从极其刚性的解析延拓法则）！当我们试图求解非齐次方程 $\mathcal{L} u = f$ 时，倘若源项 $f$ 沿着圆周旋转对称（例如只依赖竖直坐标 $f = f(t)$），对解沿着 $S^3$ 上的 Hopf 圆周纤维积分平均，就会把三维方程投影压缩成上半复平面上的标准二维 Cauchy–Riemann 方程，从而逼迫右端源项 $f(t)$ 本身也必须是某个全纯函数的实边界迹——**如果给定的 $f(t)$ 只光滑而不实解析，全纯刚性当场将解的存在性彻底封杀！**

![图 4.7：三维球面 S³ 到西格尔半空间边界海森堡群 H¹ 的 Cayley 投影与切向 CR 接触结构](./img/fig_4_7.png)

*图 4.7 Hans Lewy 无解线性方程背后的多复变 CR 接触几何与圆周平均 Schwarz 反射机制。(a) $\mathbb{C}^2$ 中单位三维球面 $S^3 = \partial B^4$ 经 Cayley 双全纯变换展平为西格尔半空间边界 $M = \{\operatorname{Im} z_2 = |z_1|^2\}$，Lewy 算子恰为其切向 Cauchy–Riemann 算子 $2\bar{\partial}_b$；(b) 三维海森堡群 $\mathbb{H}^1(x,y,t)$ 上螺旋扭转的最大不可积接触平面场 $\ker\theta$（$[X,Y] = -4\partial_t \neq 0$）；(c) 沿极角圆周积分 $V(r,t)$ 将三维方程折叠投影为上半复平面 $\zeta = t + i r^2$ 上的全纯函数 $H(\zeta)$，经 Schwarz 反射跨实轴延拓迫使光滑源项 $f(t)$ 必须实解析，从而导致一般 $C^\infty$ 源项处处局部无解。*

### 4.5.3 Hans Lewy 局部无解定理的完整透明证明

下面我们仅用十二行微积分与复变函数基本原理，完整呈现这一震撼二十世纪数学史的定理证明！

**引理 4.2（海森堡圆周调和平均与实轴源项强制实解析引理）**
*设实值函数 $f \in C^\infty(\mathbb{R};\,\mathbb{R})$ 仅依赖变量 $t$。若在点 $(0, 0, t_0) \in \mathbb{R}^3$ 的某个开邻域 $U$ 内，方程 $\mathcal{L} u = f(t)$ 存在一阶连续可微复值解 $u \in C^1(U)$，则函数 $f(t)$ 在 $t = t_0$ 的某个开区间邻域内**必然是实解析的（$f \in C^\omega$）**！*

**证明**：不妨平移 $t$ 坐标设 $t_0 = 0$，并取圆柱邻域 $\{r < \delta,\ |t| < \delta\} \subset U$。在 $(x,y)$ 平面引入极坐标 $x = r\cos\theta,\ y = r\sin\theta$（即 $x + iy = r e^{i\theta}$）。利用极坐标复导数恒等式 $\partial_x + i\partial_y = e^{i\theta}\bigl(\partial_r + \frac{i}{r}\partial_\theta\bigr)$，方程 $\mathcal{L} u = f(t)$ 化为：

$$e^{i\theta}\left(\partial_r u + \frac{i}{r}\,\partial_\theta u - 2i r\,\partial_t u\right) = f(t).$$

两边同乘 $r$ 后关于极角 $\theta \in [0, 2\pi]$ 积分！为此定义解在半径 $r$ 圆周上的一阶傅里叶角动量积分：

$$V(r, t) := \int_0^{2\pi} r\,e^{i\theta}\,u(r\cos\theta, r\sin\theta, t)\,d\theta \in C^1\bigl([0, \delta) \times (-\delta, \delta)\bigr).$$

对 $\frac{i}{r}\partial_\theta u$ 乘以 $r e^{i\theta}$ 后在周期圆周 $[0, 2\pi]$ 上分部积分（无边界项！）：

$$\int_0^{2\pi} i\,e^{i\theta}\,\partial_\theta u\,d\theta = -\int_0^{2\pi} i\,(i e^{i\theta})\,u\,d\theta = \int_0^{2\pi} e^{i\theta}\,u\,d\theta.$$

与第一项 $\int_0^{2\pi} r e^{i\theta}\partial_r u\,d\theta$ 合并，恰好凑成乘积求导 $\partial_r V(r,t)$！右端 $\int_0^{2\pi} r f(t)\,d\theta = 2\pi r f(t)$，故 $V(r,t)$ 满足精确降维方程：

$$\partial_r V(r,t) - 2i r\,\partial_t V(r,t) = 2\pi r\,f(t).$$

令抛物径向面积变量 $s := r^2 \in (0, \delta^2)$（从而 $\partial_r = 2r\,\partial_s$），两边约去公因子 $2r > 0$ 并乘以 $i$，整理得：

$$(\partial_t + i\,\partial_s) V(\sqrt{s}, t) = i\pi\,f(t)! \tag{4.32}$$

点睛一击来了！因为 $f(t)$ 是定义在 $(-\delta, \delta)$ 上的光滑**实值**函数，取它的实值原函数 $\psi(t) := \int_0^t f(\tau)\,d\tau$（满足 $\psi'(t) = f(t)$ 且 $\partial_s \psi(t) \equiv 0$！），在复平面 $\zeta = t + i s$ 的上半圆盘 $D_\delta^+ := \{\zeta = t + is : s > 0, |\zeta| < \delta_1\}$ 上构造辅助复函数：

$$H(t + is) := V(\sqrt{s}, t) - i\pi\,\psi(t).$$

一方面，在开上半圆盘 $s > 0$ 内，应用二维复 Cauchy–Riemann 算子 $2\partial_{\bar{\zeta}} = \partial_t + i\partial_s$：

$$2\,\frac{\partial H}{\partial\bar{\zeta}} = (\partial_t + i\partial_s) V - i\pi\,\psi'(t) = i\pi\,f(t) - i\pi\,f(t) = 0!$$

故 $H(\zeta)$ 在上半圆盘 $D_\delta^+$ 内**全纯**，且连续延拓到实直径边界 $s = 0$。另一方面，当 $s = r^2 \downarrow 0$ 时，由定义 $V(0, t) \equiv 0$，故在实轴段 $s = 0, |t| < \delta_1$ 上，$H(t + i0) = -i\pi\,\psi(t)$ 是**纯虚数**（即实部 $\operatorname{Re} H(t) \equiv 0$，等价于 $i H(\zeta)$ 在实轴上取实值）！由复分析经典的 **Schwarz 反射原理**，$H(\zeta)$ 跨过实轴全纯延拓为整个开圆盘 $\{|\zeta| < \delta_1\}$ 内的全纯函数！全纯函数限制在实轴段上必然实解析，故 $\psi(t) = \frac{i}{\pi} H(t)$ 及其导数 $f(t) = \psi'(t)$ 在 $t = 0$ 附近**必然实解析**！$\blacksquare$

有了引理 4.2 和海森堡群左平移对称性 $(4.31)$，升级到“全空间任何开集上连分布解都不存在”只需轻轻一推：

**定理 4.6（Hans Lewy 线性偏微分方程处处局部无解定理）**
*在 $C^\infty(\mathbb{R}^3)$（赋予标准 Fréchet 光滑收敛拓扑）中存在第二纲稠密子集（特别地，可显式构造光滑函数 $F \in C^\infty(\mathbb{R}^3)$），使得对 $\mathbb{R}^3$ 中的**任意非空开集** $U \subset \mathbb{R}^3$，Hans Lewy 方程 $\mathcal{L} u = F$ 在 $U$ 上既不存在 $C^1(U)$ 经典解，也**不存在广义函数弱解 $u \in \mathcal{D}'(U)$**！*

**证明**：
1. *单条直线上的无解性*：取实轴上经典的**处处不实解析光滑实函数**，例如 Weierstrass 型光滑函数 $f_0(t) := \sum_{k=1}^\infty e^{-\sqrt{k}}\cos(k t) \in C^\infty(\mathbb{R};\,\mathbb{R})$（如同定理 4.5 所证，它在任意点 $t_0 \in \mathbb{R}$ 处均不满足实解析导数界）。由引理 4.2，方程 $\mathcal{L} u = f_0(t)$ 在包含 $t$ 轴上任意一点 $(0,0,t_0)$ 的任何开集内均无 $C^1$ 解！
2. *利用海森堡左平移铺满全空间一切开集与升级至分布 $\mathcal{D}'(U)$*：先说明若在某开集 $U$（含 $(0,0,t_0)$）上存在分布弱解 $u \in \mathcal{D}'(U)$ 满足 $\mathcal{L} u = f_0(t)$，由于算子 $\mathcal{L}$ 的系数完全不含变量 $t$ 且关于旋转 $(x+iy) \mapsto e^{i\alpha}(x+iy)$ 协变（乘因子 $e^{-i\alpha}$），对 $u$ 关于时间 $t$ 与极角 $\theta$（或利用海森堡群中心卷积与切向磨光）与光滑核作正则化，式 $(4.32)$ 在一维分布意义下对圆周泛函 $V$ 依然成立；因椭圆算子 $\partial_{\bar{\zeta}}$ 具有内部与边界解析椭圆正则性（Weyl 引理），仍迫使 $f_0(t)$ 在 $t_0$ 附近实解析，产生同样矛盾！故 $\mathcal{L} u = f_0(t)$ 在穿过 $t$ 轴的任何开集 $U$ 上**无任何分布解 $u \in \mathcal{D}'(U)$**。
   现在，在平面 $\mathbb{R}^2$ 中取可数稠密点列 $\{p_m = (a_m, b_m)\}_{m=1}^\infty$。对每个 $m$，利用海森堡群逆左平移 $L_{(-a_m, -b_m, 0)}(x,y,t) = \bigl(x - a_m,\ y - b_m,\ t + 2(a_m y - b_m x)\bigr)$ 将 $f_0$ 拉回为光滑函数 $F_m(x,y,t) := f_0\bigl(t + 2(a_m y - b_m x)\bigr) \in C^\infty(\mathbb{R}^3)$。由于 $\mathcal{L}$ 左不变，方程 $\mathcal{L} u = F_m$ 在穿过竖直线 $\{x=a_m, y=b_m\}$ 的任何开球 $B$ 上无分布解！对每个有理球心与有理半径开球 $B_n$（可数族），若 $\mathcal{L} : \mathcal{D}'(B_n) \to C^\infty(\mathbb{R}^3)$ 的原像空间包含全部 $C^\infty(\mathbb{R}^3)$ 的某个开集就会与某条穿过 $B_n$ 的竖直线 $(a_m, b_m)$ 上的不可解性矛盾；由泛函分析 **Baire 纲定理（与开映射闭图像对偶）**，使 $\mathcal{L} u = F$ 在某个 $B_n$ 上有分布解的右端项 $F$ 仅构成 $C^\infty(\mathbb{R}^3)$ 中的第一纲稀疏集（亦可直接取快速衰减系数级数 $F = \sum_{m=1}^\infty c_m F_m$ 显式叠加构造），其补集稠密非空——其中任取一个 $F \in C^\infty(\mathbb{R}^3)$，在全空间每一寸非空开土地上皆无分布解！$\blacksquare$

### 4.5.4 通往现代微局部分析的灯塔：Hörmander 泊松括号可解性条件

Hans Lewy 1957 年的惊雷并非终点，而是点燃了一场波澜壮阔的数学革命！受此激励，瑞典数学巨匠拉尔斯·霍尔曼德（Lars Hörmander，1962 年菲尔兹奖得主）追问：**究竟是什么微局部相空间几何量，暗中决定了一般复系数偏微分算子 $P(x, D)$ 是否局部可解？**

将 Lewy 算子用微局部动量算子 $D_j = \frac{1}{i}\partial_j$ 写出：$-i\mathcal{L} = D_x + i D_y - 2i(x+iy)D_t$，其微局部主象征为复值函数

$$p(x,y,t;\,\xi,\eta,\tau) = \xi + i\eta - 2i(x + iy)\tau = (\xi + 2y\tau) + i(\eta - 2x\tau).$$

Hörmander 运用相空间波包试探（将违反先验估计 $|\langle f, \varphi\rangle| \le C\sum |\partial^\alpha(\mathcal{L}^*\varphi)|$ 转化为高频高斯波包构造）一针见血地证明了如下**Hörmander 主型算子局部可解性必要条件**：若算子 $P(x, D)$ 在开集 $\Omega$ 内局部可解，则在主象征零点集（特征簇）$p(x, \xi) = 0$ 上的每一点 $(x_0, \xi_0) \in T^*\Omega \setminus 0$ 处，主象征 $p$ 与其复共轭 $\bar{p}$ 的**经典哈密顿泊松括号（Poisson Bracket）**必须恒等于零（或者在 Nirenberg–Treves 推广下不能沿双特征线变号）：

$$\{p, \bar{p}\}(x_0, \xi_0) := \sum_{j=1}^n \left(\frac{\partial p}{\partial \xi_j}\frac{\partial \bar{p}}{\partial x_j} - \frac{\partial p}{\partial x_j}\frac{\partial \bar{p}}{\partial \xi_j}\right)(x_0, \xi_0) = 0 \qquad \forall (x_0, \xi_0) \in \operatorname{Char}(P)! \tag{4.33}$$

让我们把 Hans Lewy 算子的主象征 $p = (\xi + 2y\tau) + i(\eta - 2x\tau)$ 代入式 $(4.33)$ 验算一番：在原点 $x = y = 0$，取特征余切向量 $\xi = 0, \eta = 0, \tau \neq 0$，显然有 $p(0,0,0;\,0,0,\tau) = 0$（落在特征簇上！）。而计算泊松括号：

$$\{p, \bar{p}\} = \frac{\partial p}{\partial \xi}\frac{\partial \bar{p}}{\partial x} + \frac{\partial p}{\partial \eta}\frac{\partial \bar{p}}{\partial y} = 1\cdot (2i\tau) + i\cdot (2\tau) = 4i\tau \neq 0!$$

看！这个非零的微局部泊松括号 $4i\tau \neq 0$，分毫不差正是式 $(4.30)$ 中三维球面接触结构非退化 Levi 交换子 $[X, Y] = -4\partial_t$ 在余切相空间里的化身！正是这一深刻洞察，直接催生了第 26 章我们将系统研习的**拟微分算子、傅里叶积分算子与波前集（Wavefront Set）微局部分析大厦**。

---

## 本章小结：物理—几何—分析对照表

作为第一卷的总枢纽，本章用**余切丛主象征 $\sigma_p(x,\xi)$ 与特征锥几何**将纷繁复杂的偏微分方程世界锻造成了一座井然有序的殿堂。下表浓缩了各核心类型的物理原型、余切零点几何、因果特征结构、适定边值拓扑及通往后续各卷的桥梁：

| 算子几何类型 | 典型物理原型与代表方程 | 余切主象征 $\sigma_p(x,\xi)$ 与特征簇 $\operatorname{Char}(L)$ | 物理空间特征/因果几何 | 适定定解边界拓扑配对 | 核心定理与解锁下游章节 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **椭圆型**<br>（Elliptic） | 静电场、稳态热场、亚音速势流（$\mathrm{Ma}<1$）<br>$-\Delta u = f$ | 二次型严格定号（$N_0=0$，特征值同号）；实特征簇为空集 $\operatorname{Char}(L) = \emptyset$ | 无任何实特征波前曲面；内部弱间断禁止驻留，扰动瞬时全向耦合、强制光滑 | **完全闭合边界** $\partial\Omega$ 上给单一条件（Dirichlet 或外法向 Neumann $\partial_{\boldsymbol{\nu}} u$）；单侧 Cauchy 指数爆炸！ | Hadamard 反例（定理 4.5）、等温 Beltrami 标准型 $\to$ **第 5, 9, 12, 13, 22, 24 章** |
| **双曲型**<br>（Hyperbolic） | 声波、电磁波、引力波、超音速流（$\mathrm{Ma}>1$）<br>$\Box u = \partial_t^2 u - c^2\Delta u = 0$ | 洛伦兹号差 $(-,+,+,\dots,+)$；零点集构成**双叶对偶波法向锥** $\mathcal{N}^*$ | Legendre 对偶生成**物理因果光线锥 / 马赫锥** $\mathcal{C}$（半顶角 $\arcsin(1/\mathrm{Ma})$），有限传播速度 | **类空非特征开超曲面**上给完备 Cauchy 初值 $(u, \partial_t u)$；闭合时空盒边值共振不适定 | 对偶光锥定理（定理 4.2）、特征坐标网 $\to$ **第 7, 14, 17, 26 章** |
| **抛物退化型**<br>（Parabolic） | 傅里叶热扩散、布朗随机游走、期权定价<br>$\partial_t u - \kappa\Delta u = 0$ | 二次型半定退化（$N_0=1$）加非零一阶时间导数；特征簇坍缩为时间频率轴 $\xi=0$ | 特征面退化为**水平等时切片** $\{t=t_0\}$；双曲电报方程弛豫时间 $\tau\downarrow 0$ 时光锥张角压扁至 $180^\circ$ 的极限 | **无顶盖过去抛物边界** $\partial_p\Omega_T$（底面单一初值 + 侧面边值），严守正向时间箭头 | 电报弛豫收敛（命题 4.2）、Kovalevskaya 特征发散反例 $\to$ **第 6, 18, 23, 25, 27 章** |
| **跨音速混合型**<br>（Mixed Type） | 1 马赫音障超临界机翼绕流<br>Euler–Tricomi：$y u_{xx} + u_{yy} = 0$ | 判别式 $\mathcal{D}=-4y$ 跨音速线 $y=0$ 变号：$y>0$ 椭圆，$y=0$ 抛物，$y<0$ 双曲 | $y>0$ 无实特征线；$y<0$ 两族**半三次抛物特征线** $x\mp\frac{2}{3}(-y)^{3/2}=C$ 在音速线正交捏合成尖点 | **不完全开边界拓扑**：椭圆弧 $\sigma$ + 单侧入射特征弧 $\Gamma_+$ 给值，出口特征弧 $\Gamma_-$ 悬空自由！ | Tricomi 定理、Morawetz 激波失稳、Murman–Cole 迎风切换 $\to$ **第 14, 30 章** |
| **实解析非特征**<br>（Analytic Category） | 任意阶拟线性实解析方程配实解析非特征面 $\Sigma$ | $\sigma_p(x_0, \boldsymbol{\nu}(x_0)) \neq 0$（不分椭圆/双曲/超双曲） | 最高阶纯法向导数 $\partial_{\boldsymbol{\nu}}^m u$ 可解，全阶泰勒系数被一维几何级数伞状屏障控制 | 非特征解析面 $\Sigma$ 上给前 $m-1$ 阶法向导数（仅在 $C^\omega$ 局部成立，不可外推至 $C^\infty$！） | Cauchy–Kovalevskaya 优函数定理（定理 4.4） $\to$ **第 5, 19, 28 章解析正则性** |
| **复主型不可解**<br>（CR / Non-solvable） | $\mathbb{C}^2$ 中三维球面 $S^3$ 边界全纯迹<br>Lewy：$(\partial_x+i\partial_y-2i(x+iy)\partial_t)u=f$ | 复主象征零点处微局部泊松括号 $\{p,\bar{p}\} = 4i\tau \neq 0$（接触分布 Levi 括号非零） | 海森堡群 $\mathbb{H}^1$ 左不变切向 CR 算子 $2\bar{\partial}_b$，解被迫携带内部全纯延拓刚性 | **即使不加任何边界条件**，对稠密一般的 $f\in C^\infty(\mathbb{R}^3)$ 在任何开集上均无分布解！ | Hans Lewy 无解定理（定理 4.6）、Hörmander 括号条件 $\to$ **第 26 章微局部分析** |

至此，第一卷“物理本源、外微分与接触/因果几何”已圆满筑基。从下一章（第二卷第 5 章）开始，我们将逐一深入拉普拉斯方程、热方程、波动方程、色散薛定谔方程与拉普拉斯谱几何的腹地，把本章描绘的几何蓝图锻造为精确的解析公式与先验估计利器！

---

## 精选分层习题

### 【第一梯度：物理建模与解析求解】

**习题 4.1（各向异性晶体声学中的慢度椭球与物理群速度波前对偶）**
在正交各向异性弹性晶体或双折射光学介质中，标量极化波满足二维变波速波动方程 $\partial_t^2 u - c_1^2 \partial_{x_1}^2 u - c_2^2 \partial_{x_2}^2 u = 0$（其中两主轴波速不等：$0 < c_1 < c_2$）。
1. 写出该算子在余切空间 $T^*_{(x,t)}\mathbb{R}^3$ 中的主象征 $\sigma_p(\xi_1, \xi_2, \tau)$，并画出固定时间频率截面 $\tau = -1$ 上的**慢度曲线（波法向截面）** $\mathcal{S}^*$，标明其在 $\xi_1, \xi_2$ 轴上的半轴长；
2. 利用定理 4.2 的双特征光线映射（或对平面波族 $\xi_1 x_1 + \xi_2 x_2 - t = 0$ 在 $\mathcal{S}^*$ 上求惠更斯包络），求出原点在 $t = 0$ 发出的点脉冲在 $t = 1$ 时刻形成的**物理波前曲线** $\mathcal{W}$，证明波法向 $(\xi_1, \xi_2)$ 与物理光线方向 $(x_1, x_2)$ 在非主轴方向上**并不共线**，并验证两者的主轴长短关系恰好互逆（“余切空间窄的方向，物理光锥反而宽”！）。

> **【思路提示】** 在 $\tau = -1$ 截面上，慢度曲线方程为 $c_1^2 \xi_1^2 + c_2^2 \xi_2^2 = 1$，长半轴在慢速轴 $\xi_1$ 上（长 $1/c_1$），短半轴在快速轴 $\xi_2$ 上（长 $1/c_2$）。对 $\xi_1 x_1 + \xi_2 x_2 = 1$ 在约束 $c_1^2 \xi_1^2 + c_2^2 \xi_2^2 = 1$ 下用拉格朗日乘子法求包络，立即解得 $(x_1, x_2) = (c_1^2 \xi_1, c_2^2 \xi_2)$，代回得物理波前椭球 $\frac{x_1^2}{c_1^2} + \frac{x_2^2}{c_2^2} = 1$；由于 $c_1 \neq c_2$，向量 $(c_1^2\xi_1, c_2^2\xi_2)$ 与 $(\xi_1,\xi_2)$ 夹角非零（即第 3 章 §3.1 晶体光线偏离等相面法线现象）。

**习题 4.2（电报方程弱间断传输常微分方程与精确贝塞尔核的弛豫极限）**
考察一维电报方程 $(4.12)$：$\tau u_{tt} + u_t - \kappa u_{xx} = 0$（$\tau > 0, \kappa > 0$，记有限波速 $c = \sqrt{\kappa/\tau}$）。
1. 设光滑解或分片 $C^2$ 解跨越向右传播的特征直线 $\Sigma_+ : x - c t = 0$ 存在一阶导数阶跃跳跃（或二阶弱间断跳跃）：记沿波前的跳跃振幅为 $J(t) := [\partial_x u](ct, t)$（设 $[u]_{\Sigma_+} = 0$）。对切向全导数 $\frac{d}{dt}[u](ct,t) = 0$ 与 $\frac{d}{dt}[\partial_x u](ct,t)$ 结合跨界面跳跃方程 $[\tau u_{tt} + u_t - \kappa u_{xx}] = 0$，严格推导出跳跃振幅沿特征光线满足的一阶**传输衰减常微分方程** $\frac{dJ}{dt} + \frac{1}{2\tau} J(t) = 0$，从而直接证出指数淬灭因子 $e^{-t/(2\tau)}$！
2. 作指数代换 $u(x,t) = e^{-t/(2\tau)} v(x,t)$，验证当 $|x| < c t$ 时，自相似双曲距离变量 $s := \sqrt{c^2 t^2 - x^2}$ 将 $v$ 的方程化为零阶修正贝塞尔方程 $v_{ss} + \frac{1}{s}v_s - \frac{1}{4\kappa\tau}v = 0$，从而验证内部尾迹核 $E_\tau^{\mathrm{int}}(x,t) \propto e^{-t/(2\tau)} I_0\Bigl(\frac{\sqrt{c^2 t^2 - x^2}}{2\sqrt{\kappa\tau}}\Bigr)$ 在固定 $(x,t)$、令 $\tau \downarrow 0$ 时利用渐近式 $I_0(z) \sim \frac{e^z}{\sqrt{2\pi z}}$（$z \to +\infty$）逐点精确收敛于一维高斯热核 $\frac{1}{\sqrt{4\pi\kappa t}} e^{-x^2/(4\kappa t)}$！

> **【思路提示】** 第 1 问注意沿 $x = ct$ 求全导数：对任意分片光滑函数 $g$，$\frac{d}{dt}[g](ct,t) = c[g_x] + [g_t]$。先对 $g=u$ 用 $[u]=0$ 得 $[u_t] = -c[u_x] = -c J(t)$；再分别对 $g = u_x$ 和 $g = u_t$ 求全导数消去混合跳跃 $[u_{xt}]$，得到 $[u_{tt}] - c^2[u_{xx}] = -2c J'(t)$！乘以 $\tau$ 代入 $\tau[u_{tt}] + [u_t] - \kappa[u_{xx}] = 0$（注意 $\tau c^2 = \kappa$！）即消去全部二阶导数得 $-2c\tau J'(t) - c J(t) = 0$。第 2 问将 $\frac{\sqrt{\frac{\kappa}{\tau}t^2 - x^2}}{2\sqrt{\kappa\tau}} = \frac{t}{2\tau}\sqrt{1 - \frac{\tau x^2}{\kappa t^2}} = \frac{t}{2\tau} - \frac{x^2}{4\kappa t} + O(\tau)$ 代入 $e^{-t/(2\tau)} \frac{e^z}{\sqrt{2\pi z}}$，惊奇地目睹发散大指数 $+\frac{t}{2\tau}$ 与阻尼指数 $-\frac{t}{2\tau}$ 分毫不差抵消，恰好剩出高斯核 $-\frac{x^2}{4\kappa t}$！

**习题 4.3（广义跨音速方程的特征尖点幂律与双曲标准型）**
考虑带退化幂指数 $m > 0$ 的广义 Gellerstedt–Tricomi 混合型方程：$\operatorname{sgn}(y)\,|y|^m u_{xx} + u_{yy} = 0$，$(x,y) \in \mathbb{R}^2$。
1. 求出下半平面超音速区 $y < 0$ 内的两族实特征曲线显式方程，证明对任意 $m > 0$，特征曲线在抵达音速线 $y = 0$ 时均形成尖点，但唯有当 $m < 2$ 时两族特征线能在有限区间内到达音速线（而当退化过重 $m \ge 2$——如边界层退化方程 $y^2 u_{xx} - u_{yy} = 0$——特征线会怎样逼近 $y=0$？它的几何后果是什么？）；
2. 当 $m > 0$ 时，将 $y < 0$ 区化为双曲特征标准型 $u_{\xi\eta} - \frac{\beta}{\eta - \xi}(u_\xi - u_\eta) = 0$，求出奇异声阻抗常数 $\beta(m)$ 关于 $m$ 的显式表达式（验证 $m=1$ 时 $\beta(1) = \frac{1}{6}$）。

> **【思路提示】** 在 $y < 0$ 区特征微分方程为 $-(-y)^m (dy)^2 + (dx)^2 = 0 \implies dx = \pm (-y)^{m/2} dy$。当 $m > 0$ 时积分得 $x \mp \frac{2}{m+2}(-y)^{(m+2)/2} = C$，均以 $dx/dy \to 0$ 垂直正交刺入 $y=0$！（若改为另一种经典退化形式 $u_{xx} + \operatorname{sgn}(y)|y|^m u_{yy} = 0$，则在 $y<0$ 有 $dy/dx = \pm (-y)^{-m/2}$：当 $0 < m < 2$ 时特征线切向相切于音速线形成包络，而当 $m \ge 2$ 时积分 $\int (-y)^{-m/2}dy$ 发散，特征线渐近于 $y=0$ 永远无法触碰音速线，此时音速线本身蜕变为特征渐近线，称为 Keldysh 型退化，边界条件法则彻底改变！）。第 2 问直接用链式法则计算 $\partial_x = \partial_\xi + \partial_\eta$ 及 $(-y) = \bigl(\frac{m+2}{4}(\eta-\xi)\bigr)^{2/(m+2)}$，可得 $\beta(m) = \frac{m}{2(m+2)}$。

---

### 【第二梯度：几何结构与先验估计证明】

**习题 4.4（四维超双曲方程与 Ásgeirsson 球面平均值恒等式）**
考察 $\mathbb{R}^n_x \times \mathbb{R}^n_y = \mathbb{R}^{2n}$ 中的对称**超双曲型偏微分方程**（惯性指数 $(n, n, 0)$，当 $n \ge 2$ 时属于定义 4.2 第 3 类）：

$$\Delta_x u(x, y) = \Delta_y u(x, y), \qquad (x, y) \in \mathbb{R}^n \times \mathbb{R}^n.$$

1. 验证该算子的余切特征锥 $\{|\xi|^2 = |\eta|^2\} \setminus \{0\}$ 在 $n \ge 2$ 时是道路连通的（对比 $n=1$ 波动方程时 $\xi = \pm\eta$ 去掉原点后分为四个互不连通射线，或洛伦兹光锥分为未来锥与过去锥！）；
2. 设 $u \in C^2(\mathbb{R}^{2n})$ 为上述超双曲方程的解。固定任意中心 $(x_0, y_0) \in \mathbb{R}^{2n}$，对 $r > 0, s > 0$ 定义双重球面平均值函数：
   $$M(r, s) := \fint_{\partial B_n(x_0, r)} \fint_{\partial B_n(y_0, s)} u(x, y)\,dS(y)\,dS(x).$$
   借鉴一维波动方程与球面散度定理（预告第 5 章 §5.2 与第 7 章 §7.2 Euler–Poisson–Darboux 恒等式：$\bigl(\partial_r^2 + \frac{n-1}{r}\partial_r\bigr) M = \fint\fint \Delta_x u$），证明 $M(r, s)$ 关于 $(r, s)$ 满足对称偏微分方程，并结合初值对称性 $\partial_r M(0, s) = 0, \partial_s M(r, 0) = 0$ 推导出著名的 **Ásgeirsson 平均值定理（1937）**：$M(r, s) = M(s, r)$，特别地令 $s \downarrow 0$ 得到惊人结论：
   $$\fint_{\partial B_n(x_0, r)} u(x, y_0)\,dS(x) = \fint_{\partial B_n(y_0, r)} u(x_0, y)\,dS(y)!$$
   据此解释：为什么不能在超平面 $\{y_n = 0\}$ 的任意小局部圆盘上随意指定超双曲方程的 Cauchy 初值？（非局部几何刚性约束！）。

> **【思路提示】** 在 $n \ge 2$ 时单位球面 $S^{n-1}$ 连通，故 $\{|\xi|=|\eta|>0\} \simeq \mathbb{R}_+ \times S^{n-1} \times S^{n-1}$ 连通。第 2 问注意到 $M(r,s)$ 与对换函数 $\tilde{M}(r,s) := M(s,r)$ 满足完全相同的二维双曲奇异初值问题 $\bigl(\partial_r^2 + \frac{n-1}{r}\partial_r\bigr) W = \bigl(\partial_s^2 + \frac{n-1}{s}\partial_s\bigr) W$，且在奇异边界 $r=0$ 或 $s=0$ 具有相同的偶对称正则边值（或在区域 $\{r+s \le R, r\ge 0, s\ge 0\}$ 上乘以权因子 $r^{n-1}s^{n-1}(\partial_r - \partial_s)(M - \tilde{M})$ 积分作能量估计证得 $M \equiv \tilde{M}$！）。在 $y_0 = 0$ 处，若在薄柱体 $\{|x|\le R, |y|\le \varepsilon\}$（$\varepsilon \ll R$）上给定初值，半径 $r = R$ 的纯 $x$-球面平均竟然完全由半径 $R$ 的 $y$-球面决定——超出了薄柱体 $|y|\le\varepsilon$ 的范围，破坏了局部自由度！

**习题 4.5（双曲波动方程在闭合矩形边界上 Dirichlet 问题的灾难性不适定——Fritz John 反例）**
在 §4.4 中我们证明了椭圆方程不能配开初值面；本题反过来严格证明：**双曲波动方程绝对不能模仿椭圆方程在闭合时空边界上提 Dirichlet 边值问题！** 在二维时空矩形 $\Omega_\alpha = (0, \pi) \times (0, \alpha\pi)$（长宽比参数 $\alpha > 0$）上考察弦振动闭合边值问题：

$$\begin{cases} u_{tt} - u_{xx} = 0, & (x, t) \in (0, \pi) \times (0, \alpha\pi), \\ u(0, t) = u(\pi, t) = 0, & t \in [0, \alpha\pi], \\ u(x, 0) = 0, \quad u(x, \alpha\pi) = h(x), & x \in [0, \pi]. \end{cases}$$

1. 当 $\alpha = \frac{p}{q} \in \mathbb{Q}_+$ 为正有理数时，证明齐次边值问题（$h \equiv 0$）存在**无穷多线性无关的非零光滑本征解**（唯一性彻底崩溃！），且非齐次解存在的充要条件是 $h(x)$ 必须正交于无穷多个正弦谐波；
2. 当 $\alpha \notin \mathbb{Q}$ 为无理数时，证明 $C^2(\bar{\Omega}_\alpha)$ 解若存在则唯一，但通过选取**刘维尔超越无理数（Liouville Number）** $\alpha = \sum_{m=1}^\infty 10^{-m!}$，构造无穷光滑顶盖边值 $h \in C^\infty_0(0,\pi)$ 使得该问题**不存在任何 $L^2(\Omega_\alpha)$ 解**（小分母共振爆炸）！从特征线在矩形四壁间台球反射的几何角度给出直观解释。

> **【思路提示】** 正弦级数展开 $u(x,t) = \sum_{k=1}^\infty c_k \sin(kx)\sin(kt)$ 自动满足底边和左右侧边零值条件，顶边条件化为 $c_k \sin(k\alpha\pi) = \hat{h}_k$。第 1 问：当 $\alpha = p/q$ 时，对所有 $k = m q$（$m \in \mathbb{N}^+$）皆有 $\sin(m p\pi) = 0$！几何上，从底边发出的斜率 $\pm 1$ 特征光线在矩形四壁镜面反射 $2q$ 次后精准闭合成周期轨道，携带任意波形永不消散！第 2 问：对 Liouville 数 $\alpha$，取 $k_N = 10^{N!}$，则 $k_N \alpha$ 距离整数的误差为 $\sum_{m=N+1}^\infty 10^{N! - m!} \sim 10^{N! - (N+1)!} = 10^{-N\cdot N!}$，故分母 $|\sin(k_N\alpha\pi)| \lesssim 10^{-N\cdot N!}$ 超指数趋近于零！令 $\hat{h}_{k_N} = k_N^{-N} \in \ell^2$（保证 $h \in C^\infty$），解的傅里叶系数 $|c_{k_N}| \gtrsim k_N^{-N} 10^{N\cdot N!} \to +\infty$ 剧烈爆炸！

**习题 4.6（Mizohata 变系数复算子的奇偶分岔与 Hörmander 括号几何）**
考察平面 $\mathbb{R}^2_{x,y}$ 上由日本数学家沟畑茂（S. Mizohata，1962）提出的一族退化复线性算子（$k \in \mathbb{N}^+$ 为正整数）：

$$M_k u := (\partial_x + i x^k \partial_y) u = f(x, y).$$

1. 计算 $M_k$ 的微局部主象征 $p_k(x,y;\,\xi,\eta)$ 及其特征簇 $\operatorname{Char}(M_k)$，并计算沿特征射线移动时虚部系数或高阶叠代括号的行为：验证当 **$k$ 为偶数**（如 $k = 2$）时，复相位变换 $z = y - i\frac{x^{k+1}}{k+1}$ 在全平面左、右两侧保持单调虚部变化，利用二维 Cauchy–Riemann 基本解 $\frac{1}{\pi z}$ 证明 $M_{2m} u = f$ 对任意 $f \in C_c^\infty(\mathbb{R}^2)$ **局部可解**；
2. 反之，当 **$k$ 为奇数**（如 $k = 1$：Grushin–Mizohata 算子 $\partial_x + i x \partial_y$）时，验证在特征点 $x=0, \xi=0, \eta \neq 0$ 处 Hörmander 泊松括号 $\{p_1, \bar{p}_1\} = -2i\eta \neq 0$（对一般奇数 $k=2m-1$，虚部象征 $x^k \eta$ 在跨越 $x=0$ 时发生折返变号！）。利用偶次折叠变换 $s = \frac{x^{k+1}}{k+1} \ge 0$ 与复分析 Schwarz 反射 / Cauchy–Green 积分定理，严格证明：对原点任意对称开邻域 $B_r(0)$，只需取支集完全落在右半开圆盘 $B_r(0) \cap \{x > 0\}$ 内且满足 $\iint f\,dx\,dy \neq 0$ 的**任意非负紧支光滑鼓包函数** $f \in C_c^\infty\bigl(B_r(0) \cap \{x > 0\}\bigr)$，方程 $(\partial_x + i x^k \partial_y) u = f(x, y)$ 在 $B_r(0)$ 内**绝对不存在 $C^1$ 解**！

> **【思路提示】** 这是理解现代微局部可解性理论（Nirenberg–Treves 条件 $(\Psi)$：“沿实部双特征线虚部象征不能变号”）最晶莹剔透的二维几何模型！
> 1. 当 $k$ 为偶数时，$s(x) = \frac{x^{k+1}}{k+1}$ 是从 $\mathbb{R}$ 到 $\mathbb{R}$ 的严格单调同胚，令 $w = s + iy$，由链式法则 $ds = x^k dx$，原方程乘以 $x^{-k}$ 化为全平面非齐次 Cauchy–Riemann 方程 $2\partial_{\bar{w}} u = (\partial_s + i\partial_y) u = x^{-k} f$；由于雅可比行列式 $ds\,dy = x^k dx\,dy$ 恰好抵消奇异因子 $x^{-k}$，直接写出柯西卷积积分 $u(x,y) = \frac{1}{2\pi}\iint_{\mathbb{R}^2} \frac{f(\tilde{x}, \tilde{y})}{\bigl(\frac{x^{k+1}-\tilde{x}^{k+1}}{k+1}\bigr) + i(y - \tilde{y})}\,d\tilde{x}\,d\tilde{y}$ 即得经典解！
> 2. 当 $k$ 为奇数时，$k+1$ 为偶数，映射 $(x,y) \mapsto w = \frac{x^{k+1}}{k+1} + iy = s + iy$ 将左半平面 $x < 0$ 与右半平面 $x > 0$ **像合上书页一样双双折叠进同一个右半复平面 $\{s > 0\}$**！设 $B_r(0)$ 内存在 $C^1$ 解 $u$，记 $x_+ = ((k+1)s)^{1/(k+1)} > 0$，在 $\{s > 0\}$ 内比较正负两页之差 $W(s + iy) := u(x_+, y) - u(-x_+, y)$：
>    - 在左半圆盘 $x < 0$ 内因 $\operatorname{supp} f \subset \{x > 0\}$ 故 $f(-x_+, y) \equiv 0$，利用 $(-x_+)^k = -x_+^k$ 及链式法则 $\partial_s[u(-x_+,y)] = -x_+^{-k} u_x(-x_+,y)$ 立得 $2\partial_{\bar{w}} u_- = (\partial_s + i\partial_y) u_- = 0$（全纯！）；
>    - 在右半圆盘 $x > 0$ 内同理有 $2\partial_{\bar{w}} u_+ = x_+^{-k} f(x_+, y)$，它在紧支集像 $\tilde{K} = w(\operatorname{supp} f) \Subset \{s > 0\}$ 之外亦全纯！
>    - 在折痕边界 $\{s = 0\}$ 邻域内，$W = u_+ - u_-$ 全纯且在边界 $\{s = 0\}$ 上恒为零：$W(0 + iy) = u(+0, y) - u(-0, y) \equiv 0$！由 Schwarz 反射原理与全纯唯一延拓性，在环绕紧支集 $\tilde{K}$ 外围的一切连通区域上恒有 $W \equiv 0$！
>    - 取包围 $\tilde{K}$ 的光滑闭合围道 $\partial R \subset \{s > 0\} \setminus \tilde{K}$，应用复形式 Green–Stokes 定理（注意 $ds\,dy = x_+^k dx\,dy$ 完美约去 $x_+^{-k}$！）：
>      $$0 = \oint_{\partial R} W(w)\,dw = 2i \iint_R \partial_{\bar{w}} W\,ds\,dy = i \iint_{B_r(0)\cap\{x>0\}} f(x, y)\,dx\,dy \neq 0,$$
>      五步之内直接导出尖锐矛盾！

---

### 【第三梯度：数值算法思想与计算探索】

**习题 4.7（非线性跨音速小扰动方程的守恒型 Murman–Cole 格式与椭圆 Cauchy 正则化实验）**
1. **（跨音速激波自动捕获）**：真实跨音速机翼绕流满足非线性小扰动势方程 $\bigl(K - (\gamma + 1)\phi_x\bigr)\phi_{xx} + \phi_{yy} = 0$（写成第 1 章 §1.1 散度守恒形式为 $\partial_x\bigl(K\phi_x - \frac{\gamma+1}{2}\phi_x^2\bigr) + \partial_y(\phi_y) = 0$，其中局部有效判别函数 $A(\phi_x) := K - (\gamma+1)\phi_x$ 在亚音速区 $>0$、超音速区 $<0$）。受 §4.3.4 启发，说明如果仅对非守恒形式 $A(\phi_x)\phi_{xx}$ 机械套用式 $(4.20)$ 切换差分，在超音速气泡尾部跨越压缩激波（$A$ 由负变正！）时会破坏离散通量守恒导致错误的激波位置；试引入切换开关指示子 $\mu_{i,j} = 0\ (\text{若 } A_{i,j} \ge 0)$、$\mu_{i,j} = 1\ (\text{若 } A_{i,j} < 0)$，构造在音速线和激波点同时保证离散质量通量守恒的 **Murman 守恒四点混合格式**，并做冻结系数 von Neumann 傅里叶稳定性分析，证明上游迎风切换为何对双曲步进是无条件稳定的。
2. **（Hadamard 反例的数值雪崩与 Tikhonov 谱滤波探索）**：编写一段 Python 脚本，在矩形域 $[0, 2\pi] \times [0, 0.5]$ 上尝试用显式空间推进差分 $u_{i, j+1} = 2 u_{i,j} - u_{i, j-1} - \frac{\Delta y^2}{\Delta x^2}(u_{i+1,j} - 2u_{i,j} + u_{i-1,j})$ 求解拉普拉斯 Cauchy 问题 $u(x,0) = 0,\ u_y(x,0) = \sin(x)$（精确解为温和的 $\sinh(y)\sin(x)$），观察双精度浮点舍入误差 $10^{-16}$ 如何在不到 $30$ 个网格步内将数值解放大至 $10^{+10}$ 彻底摧毁波形；然后设计带正则化参数 $\varepsilon > 0$ 的**傅里叶准逆 / Tikhonov 滤波器** $\hat{u}_\varepsilon(\xi, y) = \frac{\sinh(|\xi|y)}{|\xi|\,(1 + \varepsilon e^{|\xi| Y_{\max}})}\widehat{u_y}(\xi, 0)$，测试在人为混入 $1\%$ 高斯白噪声时最优正则化参数 $\varepsilon$ 与深度分辨率的对数权衡极限。

> **【思路提示】** 第 1 问：记半网格通量 $F_{i+1/2, j} := K\frac{\phi_{i+1,j}-\phi_{i,j}}{\Delta x} - \frac{\gamma+1}{2}\bigl(\frac{\phi_{i+1,j}-\phi_{i,j}}{\Delta x}\bigr)^2$，中心通量散度为 $D_i F := \frac{F_{i+1/2,j} - F_{i-1/2,j}}{\Delta x}$。定义守恒切换算子为 $(1 - \mu_{i,j}) D_i F + \mu_{i-1, j} D_{i-1} F$！请对 $i$ 从 $1$ 到 $N$ 求伸缩和（Telescoping Sum）：注意在音速膨胀点（$\mu_{i-1}=0, \mu_i=1$）与激波压缩点（$\mu_{i-1}=1, \mu_i=0$，自动合成一个四点中心+迎风激波算子 $D_i F + D_{i-1} F$！）处，内部所有通量项逐项完全抵消，严格保证离散 Rankine–Hugoniot 跳跃条件！第 2 问：直接运行推进格式时，最高网格奈奎斯特频率 $\xi_{\max} = \pi/\Delta x$ 每步放大因子高达 $(1 + \frac{2\Delta y}{\Delta x})^2$ 左右，呈现教科书级的高频数值核爆；加入指数阻尼滤波器 $1 + \varepsilon e^{|\xi| Y_{\max}}$ 后，可将恢复误差控制在对数收敛阶 $O\bigl(1 / |\ln\delta|\bigr)$（椭圆逆问题著名的对数脆弱性极限！）。
