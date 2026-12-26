# 从双点核到源函数：四步短证明

## 核心关系：双强子碎裂函数与双点源密度核（1A）

在 [L1 的振幅匹配条件](#l1) 下，若无再散射的阈值参考基线 $\widetilde{D}_{1,(0)}^{h_1 h_2/i}(z;\mu)>0$，则

$$
\boxed{\begin{aligned}
&\widetilde{D}_1^{h_1 h_2/i}(z,\mathbf{k}^{\ast};\mu)
=\widetilde{D}_{1,(0)}^{h_1 h_2/i}(z;\mu)\\
&\quad\times\Big[\mathrm{Tr}_{\mathcal{H}_{\mathrm{rel}}}\!\Big(
\hat{\rho}_{12}^{h_1 h_2/i}(z,\mu;\Lambda_M)\,
|\Psi_{\mathbf{k}^{\ast}}^{(-)}\rangle\langle\Psi_{\mathbf{k}^{\ast}}^{(-)}|\Big)
+\text{归一化匹配余项}\Big].
\end{aligned}}
$$

$i$ 是碎裂的部分子，$h_1,h_2$ 是观测到的强子。$\mathbf{k}^{\ast}$ 和 $\mathbf{r}^{\ast}$ 上的星号表示强子对质心系，$\Psi_{\mathbf{k}^{\ast}}^{(-)}$ 是单位入射振幅的散射波，$\Psi_{\mathbf{k}^{\ast}}^{(-)\ast}$ 是它的复共轭。下标 $(0)$ 表示**无再散射的参考基线**，不等于简单地把含末态相互作用的碎裂函数取在 $\mathbf{k}^{\ast}=\mathbf{0}$。

按[原稿式 (2.1)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L270-L277)，上式的迹记号表示下列收敛的双点配对。以下省略固定的 $z,\mu,\Lambda_M$ 等自变量，不改变通道标记：

$$
\langle\Psi_{\mathbf{k}^{\ast}}^{(-)}|\hat{\rho}_{12}^{h_1 h_2/i}|\Psi_{\mathbf{k}^{\ast}}^{(-)}\rangle
=\iint d^3\mathbf{r}^{\ast}\,d^3\mathbf{r}'^{\ast}\,
\Psi_{\mathbf{k}^{\ast}}^{(-)\ast}(\mathbf{r}^{\ast})\,
\hat{\rho}_{12}^{h_1 h_2/i}(\mathbf{r}^{\ast},\mathbf{r}'^{\ast})\,
\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}'^{\ast}).
$$

**这里没有做对角近似。** 归一化指核的双积分为 1，不是要求算符的迹为 1。

### 从双点核到局域源函数（1B）

按[原稿式 (2.2)、(2.3)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L279-L292)，固定通道的源函数是双点核的零相对动量 Wigner 切片。此处 $\mathbf{r}^{\ast}$ 表示中点，$\mathbf{s}^{\ast}$ 表示两点之差：

$$
\mathcal{S}_{12}^{h_1 h_2/i}(\mathbf{r}^{\ast};z,\mu)
=\int d^3\mathbf{s}^{\ast}\,\hat{\rho}_{12}^{h_1 h_2/i}\!\left(
\mathbf{r}^{\ast}+\frac{\mathbf{s}^{\ast}}{2},\mathbf{r}^{\ast}-\frac{\mathbf{s}^{\ast}}{2};z,\mu\right).
$$

在中点–相对坐标差换元（雅可比绝对值为 1）下，若 $\hat{\rho}_{12}^{h_1 h_2/i}\in L^1(\mathbb{R}^6)$，则由 Fubini 定理与双积分归一化得 $\int d^3\mathbf{r}^{\ast}\,\mathcal{S}_{12}^{h_1 h_2/i}=1$（且当核厄米时 $\mathcal{S}_{12}^{h_1 h_2/i}$ 几乎处处为实数，但不一定非负）。[L0](#l0) 控制用中点处的波函数模平方代替两点乘积所产生的差。若这个差和归一化匹配余项的绝对值之和小于**碎裂密度与基线之比** $\widetilde{D}_1^{h_1 h_2/i}/\widetilde{D}_{1,(0)}^{h_1 h_2/i}$ 的允许绝对误差，就足以采用 Koonin–Pratt（KP）近似：

$$
\widetilde{D}_1^{h_1 h_2/i}(z,\mathbf{k}^{\ast};\mu)
\simeq \widetilde{D}_{1,(0)}^{h_1 h_2/i}(z;\mu)
\int d^3\mathbf{r}^{\ast}\,\mathcal{S}_{12}^{h_1 h_2/i}(\mathbf{r}^{\ast};z,\mu)\,
|\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}^{\ast})|^2.
$$

**记号按原稿。** [修订稿](https://github.com/Guns160/FF-SourceFunction/blob/08c0cd118028bc3e45f84fad41f2450445ab1d69/FINAL_PROOF_MANUSCRIPT.md)把式 (3) 列为输入。这里给出[振幅匹配的条件证明](matching.md)：在瞬时两体模型中推导它，另给一般过程的充分判据和[反例](examples.md#h)。QCD 是否满足判据、硬过程和共同演化仍须独立验证。

| 层级与[代码](ablate.py) | 要回答的问题 | 原稿对应位置 |
|---|---|---|
| [L0](#l0) `two_sites`、`plane`、`threshold` | 双点配对与 KP 积分相差多少？ | §2.4、§3.2 |
| [L1](#l1) `intensity`、`spectator_cut` | 振幅匹配何时成立，如何给出 1A？ | 式 (2.4)、(2.21)、(2.26)、(2.30)–(2.31) |
| [L2](#l2) `ratio` | 如何把各通道组合成截面比值？ | 式 (5.1)、(5.4)–(5.6) |
| [L3](#l3) `slopes` | 什么演化条件能让尺度依赖抵消？ | 式 (4.11)、(4.13)、(5.3)、(6.5) |

```text
双点核 + 波 ──→ L0 对角误差
振幅匹配 ──→ L1 核表示与匹配余项（也可直接给定）
核表示与匹配余项 + 硬过程 ──→ L2 截面比值
L2 的组合核 + L0 ──→ 截面的 KP 近似与三项误差
共同演化 ──→ L3 尺度抵消（独立分支）
```

在本目录用 Python 3.10+ 运行，无需第三方包。省略层号运行全部。每行给出原值、改动后的值和差值。

```bash
python3 -I ablate.py L2
```

## L0

**对角近似丢掉了什么？** 固定通道，按原稿 §2.4 改用中点 $\mathbf{r}$ 和差 $\mathbf{s}$，即 $\mathbf{r}^{\ast}=\mathbf{r}+\mathbf{s}/2$、$\mathbf{r}'^{\ast}=\mathbf{r}-\mathbf{s}/2$。换元的雅可比绝对值是 1。以 $C_{\mathrm{exact}}$ 表示 1A 中的双点配对，$C_{\mathrm{KP}}$ 表示 1B 中的积分，二者均不含匹配余项。将源函数定义代回，直接相减：

$$
\begin{aligned}
C_{\mathrm{exact}}-C_{\mathrm{KP}}
={}&\iint d^3\mathbf{r}\,d^3\mathbf{s}\,
\hat{\rho}_{12}^{h_1 h_2/i}(\mathbf{r}^{\ast},\mathbf{r}'^{\ast})\\
&\times\left[\Psi_{\mathbf{k}^{\ast}}^{(-)\ast}(\mathbf{r}^{\ast})\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}'^{\ast})
-|\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r})|^2\right].
\end{aligned}
$$

只要核本身及其分别乘上方括号中两项后的积分都绝对收敛（据此由 Fubini 定理可将 $C_{\mathrm{KP}}$ 写成与 $C_{\mathrm{exact}}$ 同域的双积分），**把绝对值移入积分就得到上界**。不需要正定性、厄米性或单位归一化；未归一化核也适用。厄米性保证源函数几乎处处为实数，半正定性却不保证它处处非负。这里控制的是全部对角误差，不只是原稿的相干修正。

**怎样得到二阶界？** 将方括号中的 $\mathbf{s}$ 换成 $t\mathbf{s}$，$0\le t\le1$。根据[原稿式 (2.27)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L496-L503)，波乘积在 $t=0$ 的一阶导数是 $-\mathrm{i}\sum_a s^a K^a(\mathbf{r},\mathbf{k}^{\ast})$，其中 $K^a=\operatorname{Im}(\Psi_{\mathbf{k}^{\ast}}^{(-)\ast}\partial_a\Psi_{\mathbf{k}^{\ast}}^{(-)})$ 在中点求值。对应的核矩为

$$
S_a^{(1)}(\mathbf{r})=-\mathrm{i}\int d^3\mathbf{s}\,s^a\,
\hat{\rho}_{12}^{h_1 h_2/i}(\mathbf{r}^{\ast},\mathbf{r}'^{\ast}).
$$

再设 $\hat{\rho}_{12}^{h_1 h_2/i}\in L^1(\mathbb{R}^6)$，波在有关线段 $\{\mathbf{r}\pm t\mathbf{s}/2 : 0\le t\le 1\}$ 上（对核几乎处处）二次连续可微，且以下在相应线段并集上取的上确界与绝对二阶矩有限。此时前段的三项绝对可积条件自动满足；由 $|\mathbf{s}|\le(1+|\mathbf{s}|^2)/2$ 与 $|K^a|\le\|\Psi_{\mathbf{k}^{\ast}}^{(-)}\|_\infty\|\nabla\Psi_{\mathbf{k}^{\ast}}^{(-)}\|_\infty$ 可知绝对一阶矩有限，从而 $S_a^{(1)}$ 几乎处处存在、可积且可由 Fubini 定理单独拆出。对 $f(t)=\Psi_{\mathbf{k}^{\ast}}^{(-)\ast}(\mathbf{r}+t\mathbf{s}/2)\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}-t\mathbf{s}/2)$ 两次求导得 $|f''(t)|\le\frac12(\|\Psi_{\mathbf{k}^{\ast}}^{(-)}\|_\infty\|\nabla^2\Psi_{\mathbf{k}^{\ast}}^{(-)}\|_\infty+\|\nabla\Psi_{\mathbf{k}^{\ast}}^{(-)}\|_\infty^2)|\mathbf{s}|^2$，泰勒积分余项 $\int_0^1(1-t)f''(t)\,dt$ 再给因子 $1/2$，故

$$
\begin{aligned}
&\left|C_{\mathrm{exact}}-C_{\mathrm{KP}}-\int d^3\mathbf{r}\sum_a K^a S_a^{(1)}\right|\\
&\quad\le\frac14\left(\|\Psi_{\mathbf{k}^{\ast}}^{(-)}\|_\infty\,\|\nabla^2\Psi_{\mathbf{k}^{\ast}}^{(-)}\|_\infty+\|\nabla\Psi_{\mathbf{k}^{\ast}}^{(-)}\|_\infty^2\right)
\iint d^3\mathbf{r}\,d^3\mathbf{s}\,|\mathbf{s}|^2\,|\hat{\rho}_{12}^{h_1 h_2/i}(\mathbf{r}^{\ast},\mathbf{r}'^{\ast})|.
\end{aligned}
$$

梯度取欧氏范数，二阶导数取复 Hessian 矩阵的算符（谱）范数。只需**积分后的一阶项为零**（即 $\int d^3\mathbf{r}\sum_a K^a S_a^{(1)}=0$，而不要求核关于 $\mathbf{s}$ 偶或 $S_a^{(1)}$ 处处为零）便得到修订稿式 (10)；关于 $\mathbf{s}$ 的偶性充分但不必要，而仅凭厄米性只能保证 $S_a^{(1)}$ 几乎处处为实数，不能保证其为零。先取绝对值则不能利用这一抵消。见[连续反例 A](examples.md#a)。奇异的 $1/r^{\ast}$ 波另见[反例 B](examples.md#b)。

## L1

**怎样推出振幅匹配？** 固定 $i,z,\mu,\Lambda_M$（此处 $\mu$ 为因子化标度）。在保正、保平移的正则化中，原稿式 (2.4) 的 $\mathcal{P}^{(i)}_{\beta\alpha}$ 表示完整的厄米半正定 Dirac 伴随或物理横向偏振收缩。以旁观者的光锥 $+$ 动量分数和横动量为共同标签，把正的、仅依赖外部对运动学的剩余权重开平方乘进振幅，就得到 $\widetilde{D}_1^{h_1 h_2/i}=\|\mathcal{M}_{X,\alpha}^{(i)}\|^2$。范数包含正权收缩及同一正的、$\sigma$ 有限的旁观者测度 $\sum_X$（并对零范数方向取商），不再重复计权。见[相空间换元](matching.md#1)；任意减除方案未必保正。

先看一个能证明的情形。给定 $t_1^{\ast},t_2^{\ast}\ge0$ 的双时生产顶点（允许负时刻时改为对全实轴积分并取 $|t|$），先产生的粒子自由传播到另一粒产生的时刻，随后只做两体散射。将探测平面波沿两体演化反推到较晚时刻 $t=\max(t_1^{\ast},t_2^{\ast})$，得到 $e^{\mathrm iM_h t}\langle\Psi_{\mathbf k^{\ast}}^{(-)}|$。合并早粒子自由传播相位后，把静质量相位 $e^{\mathrm i(M_1 t_1^{\ast}+M_2 t_2^{\ast})}$ 与去阈值自由传播算符 $\mathcal{U}_{\mathrm{free}}(\Delta t^{\ast})$（动量表象中为 $e^{-\mathrm i(\omega_{\mathrm{first}}(\mathbf q)-M_{\mathrm{first}})|\Delta t^{\ast}|}$）吸收到生产端。剩余时间相位为 $e^{\mathrm iut}$（$u=M_h-M_1-M_2$，此处的 $u$ 不是 L2 的卷积变量），外态协变归一化还留有阈值比因子（夸克/反夸克为 $1$，胶子为 $\sqrt{(M_1+M_2)/M_h}$）。将 $e^{\mathrm iut}$ 换成 $1$ 并在同一标签下取阈值生产输入，就得到原稿式 (2.26) 的 $\Gamma_{X,\alpha}^{\mathrm{ET}}$，因此

$$
\mathcal{M}_{X,\alpha}^{(i)}(P_1^{\ast},P_2^{\ast})
=\underbrace{\int d^3\mathbf{r}^{\ast}\,\Psi_{\mathbf{k}^{\ast}}^{(-)\ast}(\mathbf{r}^{\ast})\,
\Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf{r}^{\ast})}_{\text{保留振幅}}+\text{振幅余项}.
$$

**余项有多大？** 记约化质量 $\mu_{12}=M_1 M_2/(M_1+M_2)$（勿与因子化标度 $\mu$ 混淆），混合范数 $Y=L^2_X(L^1(d^3\mathbf{r}^{\ast}))$，$f(0;u)$ 与 $j(t;u)$ 分别为初始注入与剥去 $e^{\mathrm iut}$ 后的驱动/注入项（记号与细节见 [matching.md §2–§3](matching.md#2)）。由 $0\le u=\sum_{a=1}^2 k^{\ast2}/(E_a^{\ast}+M_a)\le k^{\ast2}/(2\mu_{12})$ 得相位差 $|e^{\mathrm iut}-1|\le\min(2,u|t|)\le k^{\ast2}|t|/(2\mu_{12})$，再乘 $\|\Psi_{\mathbf k^{\ast}}^{(-)}\|_\infty\|j(t;0)\|_Y$ 积分，并加上初值、驱动项及外态权重随 $u$ 的变化。在低动量窗口内，若 $\|\Psi_{\mathbf k^{\ast}}^{(-)}\|_\infty$ 一致有界、参考轮廓 $\Gamma_{X,\alpha}^{\mathrm{ET}}$ 与阈值向量 $f(0;0)+\int_0^\infty dt\,j(t;0)$ 一致（或差为 $\mathcal{O}(k^{\ast2})$）、传播后的驱动项在 $Y$ 中有有限一阶绝对时间矩 $\int_0^\infty t\,\|j(t;0)\|_Y\,dt<\infty$，且初值（若有）与驱动项（含外权）分别在 $Y$ 与 $L^1_t Y$ 中随 $u$ 为 Lipschitz 连续，就得到振幅余项的 $\mathcal{O}(k^{\ast2})$ 绝对界（不直接等于密度平方误差的阶数，见下文干涉项）。见[瞬时模型证明](matching.md#3)。若旁观者仍在作用，[有限时间判据](matching.md#2)要求另外控制场方程中的驱动项并核对阈值源。仅有低相对动量不够：[对照 G](examples.md#g)中每个旁观者的展开都成立，求和后的振幅余项却不趋零。

**振幅如何给出双点核？** 下文只用上式、独立的振幅余项界和同一个不依赖外部 $\mathbf k^{\ast}$ 的等时生产振幅。要求联合可测且

$$
\sum_X\left[\int d^3\mathbf{r}^{\ast}\,\|\Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf{r}^{\ast})\|
\bigl(1+|\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}^{\ast})|\bigr)\right]^2<\infty.
$$

这里积分内的范数只对固定 $X$ 的分量取由厄米半正定矩阵 $\mathcal{P}^{(i)}_{\beta\alpha}$ 诱导的正权范数（对其使用柯西–施瓦茨不等式得 $|\sum_{\alpha,\beta}\mathcal{P}^{(i)}_{\beta\alpha}\Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf{r}^{\ast})[\Gamma_{X,\beta}^{\mathrm{ET}}(\mathbf{r}'^{\ast})]^{\ast}|\le\|\Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf{r}^{\ast})\|\,\|\Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf{r}'^{\ast})\|$）。由于 $\sum_X$ 为正的 $\sigma$ 有限测度且空间 Lebesgue 测度 $\sigma$ 有限，先对非负控制函数 $\|\Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf{r}^{\ast})\|\bigl(1+|\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}^{\ast})|\bigr)\|\Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf{r}'^{\ast})\|\bigl(1+|\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}'^{\ast})|\bigr)$ 应用 Tonelli 定理，其三重积分恰等于上式有限值；由此许可 Fubini 定理交换积分，并得（核 $\mathcal{F}_i$ 几乎处处有定义且厄米）

$$
\begin{aligned}
\mathcal{F}_i(\mathbf{r}^{\ast},\mathbf{r}'^{\ast})&=\sum_X\sum_{\alpha,\beta}\mathcal{P}^{(i)}_{\beta\alpha}\,
\Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf{r}^{\ast})\,[\Gamma_{X,\beta}^{\mathrm{ET}}(\mathbf{r}'^{\ast})]^{\ast},\\
\|\text{保留振幅}\|^2&=\langle\Psi_{\mathbf{k}^{\ast}}^{(-)}|\mathcal{F}_i|\Psi_{\mathbf{k}^{\ast}}^{(-)}\rangle.
\end{aligned}
$$

**先估计，后归一化。** 通道的匹配余项是碎裂密度减去保留振幅的范数平方。展开平方并用柯西–施瓦茨不等式：

$$
\left|\widetilde{D}_1^{h_1 h_2/i}-\|\text{保留振幅}\|^2\right|
\le 2\|\text{保留振幅}\|\,\|\text{振幅余项}\|+\|\text{振幅余项}\|^2.
$$

到此不需要除法。按[原稿式 (2.30)–(2.31)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L545-L555)，先定义

$$
\begin{aligned}
F_i(\mathbf{r}^{\ast};z,\mu)&=\int d^3\mathbf{s}^{\ast}\,\mathcal{F}_i\!\left(\mathbf{r}^{\ast}+\frac{\mathbf{s}^{\ast}}{2},\mathbf{r}^{\ast}-\frac{\mathbf{s}^{\ast}}{2};z,\mu\right),\\
\widetilde{D}_{1,(0)}^{h_1 h_2/i}(z;\mu)&=\int d^3\mathbf{r}^{\ast}\,F_i(\mathbf{r}^{\ast};z,\mu)=\iint d^3\mathbf{r}^{\ast}\,d^3\mathbf{r}'^{\ast}\,\mathcal{F}_i(\mathbf{r}^{\ast},\mathbf{r}'^{\ast};z,\mu).
\end{aligned}
$$

由上述控制函数中在 $1+|\Psi_{\mathbf{k}^{\ast}}^{(-)}|$ 里取 $1$ 的部分（及中点–相对坐标差换元的单位雅可比）得 $\mathcal{F}_i\in L^1(\mathbb{R}^6)$、$F_i\in L^1(\mathbb{R}^3)$；再由 $\mathcal{F}_i$ 的厄米性得 $F_i$ 几乎处处为实数，而 Fubini 定理给出 $\widetilde{D}_{1,(0)}^{h_1 h_2/i}=\left\|\int d^3\mathbf{r}^{\ast}\,\Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf{r}^{\ast})\right\|^2\ge0$。只有在 $\widetilde{D}_{1,(0)}^{h_1 h_2/i}>0$ 时才写

$$
\hat{\rho}_{12}^{h_1 h_2/i}=\frac{\mathcal{F}_i}{\widetilde{D}_{1,(0)}^{h_1 h_2/i}},\qquad
\mathcal{S}_{12}^{h_1 h_2/i}=\frac{F_i}{\widetilde{D}_{1,(0)}^{h_1 h_2/i}}.
$$

将匹配余项也除以同一基线（记 $C_0=\langle\Psi_{\mathbf{k}^{\ast}}^{(-)}|\hat{\rho}_{12}^{h_1 h_2/i}|\Psi_{\mathbf{k}^{\ast}}^{(-)}\rangle$，于是 $\|\text{保留振幅}\|/\sqrt{\widetilde{D}_{1,(0)}^{h_1 h_2/i}}=\sqrt{C_0}$；若已知独立振幅余项界 $\|\text{振幅余项}\|\le d$，记 $\delta=d/\sqrt{\widetilde{D}_{1,(0)}^{h_1 h_2/i}}$），就得到开头 1A 的归一化匹配余项及其上界 $2\sqrt{C_0}\,\delta+\delta^2$。若 $\hat{\rho}_{12}^{h_1 h_2/i}$ 还满足中点权 $|\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r})|^2$ 下的绝对可积性（[L0](#l0) 的第三项条件，不被上面的端点控制函数自动蕴含），则再加上 L0 将绝对值移入积分所得的对角误差上界 $E_{\mathrm{diag}}$，便得到修订稿式 (9) 的总误差界 $|\widetilde{D}_1^{h_1 h_2/i}/\widetilde{D}_{1,(0)}^{h_1 h_2/i}-C_{\mathrm{KP}}|\le 2\sqrt{C_0}\,\delta+\delta^2+E_{\mathrm{diag}}$。

**干涉项不能随意删。** 令 $\epsilon_{\mathrm{femto}}=|\mathbf{k}^{\ast}|/\Lambda_{\mathrm{had}}$。取保留振幅为 $1/\epsilon_{\mathrm{femto}}$，振幅余项为 $\epsilon_{\mathrm{femto}}>0$。相对振幅误差为 $\epsilon_{\mathrm{femto}}^2$，产额差却为 $2+\epsilon_{\mathrm{femto}}^2$。见[对照 C](examples.md#c)。

## L2

**怎样从各通道得到截面比值？** 只需各通道的未归一化核表示和匹配余项，可由 L1 给出，也可独立提供。按[原稿 §5.1](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L958-L1012) 对 $i=q,\bar{q},g$ 求和，硬系数 $H_i$ 包含硬过程总归一化。假设

$$
\frac{d^4\sigma}{dz_h\,d^3\mathbf{k}^{\ast}}
=\sum_i H_i\otimes\widetilde{D}_1^{h_1 h_2/i}+\text{硬过程余项}.
$$

$z_h$ 是观测到的强子对动量分数。卷积在 $u\in[z_h,1]$ 上按 $du/u$ 积分，硬系数取 $H_i(z_h/u,Q/\mu,\alpha_s(\mu))$，碎裂函数取动量分数 $u$。分量核与组合核的无权和波加权配对须绝对收敛，波对所有通道和 $u$ 相同，卷积与空间配对可交换。

$$
\begin{aligned}
D(z_h,Q)&=\sum_i H_i\otimes\widetilde{D}_{1,(0)}^{h_1 h_2/i}\ne0,\qquad
N(\mathbf{r}^{\ast};z_h,Q)=\sum_i H_i\otimes F_i(\mathbf{r}^{\ast}),\\
\hat{\rho}_{12}(z_h,Q)&=\frac{\sum_i H_i\otimes\mathcal{F}_i}{D(z_h,Q)},\qquad
S_{12}(\mathbf{r}^{\ast};z_h,Q)=\frac{N(\mathbf{r}^{\ast};z_h,Q)}{D(z_h,Q)}.
\end{aligned}
$$

由于 $\int d^3\mathbf{r}^{\ast}\,N(\mathbf{r}^{\ast};z_h,Q)=D(z_h,Q)$，合并后的源积分为 1。

**分通道用 $\mathcal{S}_{12}^{h_1 h_2/i}$，合并后用 $S_{12}$。** 若每个通道都可归一化，分子中的 $F_i$ 可写成 $\widetilde{D}_{1,(0)}^{h_1 h_2/i}\mathcal{S}_{12}^{h_1 h_2/i}$；若有零基线通道，直接使用 $F_i$。

令 $C(\mathbf{k}^{\ast};z_h,Q)=\dfrac{1}{D(z_h,Q)}\dfrac{d^4\sigma}{dz_h\,d^3\mathbf{k}^{\ast}}$。代入 L1 的未归一化表示，得到双点配对加两项余项，尚未使用 KP。若组合核也满足 L0，利用原稿 §4.3 的 KP 算符 $\mathcal{K}[S_{12}]=\int d^3\mathbf{r}^{\ast}\,S_{12}(\mathbf{r}^{\ast})|\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}^{\ast})|^2$，有

$$
\begin{aligned}
C(\mathbf{k}^{\ast};z_h,Q)-\mathcal{K}[S_{12}]
={}&\frac{\text{硬过程余项}}{D(z_h,Q)}
+\frac{\sum_i H_i\otimes(\text{通道 }i\text{ 的匹配余项})}{D(z_h,Q)}\\
&+\underbrace{\langle\Psi_{\mathbf{k}^{\ast}}^{(-)}|\hat{\rho}_{12}|\Psi_{\mathbf{k}^{\ast}}^{(-)}\rangle-\mathcal{K}[S_{12}]}_{\text{合并后的对角误差}}.
\end{aligned}
$$

**手算。** 两个等权通道的等时生产振幅分别取 $(1,-1)$ 和 $(1,0)$。常数探针给出的基线分别为 0 和 1；两端波取 $(1,-1)$，双点配对分别为 4 和 1。无余项时 $C=5$，误删第一通道就只剩 1。若总基线为零，截面仍有定义，比值则无定义。$D(z_h,Q)$ 也不自动等于混合事件分母。

第二通道加振幅余项 $1/4$，硬过程余项取 $1/8$，则 $C=4+(1+1/4)^2+1/8=91/16$。中点波取 $\mathrm{i}$ 时，`L2` 前三行分别从该值扣除对角误差 $4$、匹配余项 $9/16$、硬过程余项 $1/8$。

**换成 KP 是否等于删掉第一通道？** 原例中两者碰巧都给 $27/16$。仅把中点波改成 $\mathrm{i}/2$，KP 给 $51/16$，删通道仍给 $27/16$。差额 $3/2$ 就是 KP 保留的第一通道贡献。见[对照 D](examples.md#d)。

## L3

**什么时候尺度依赖抵消？** 固定 $Q,\Lambda_M$ 和双点坐标。额外假设[原稿式 (4.11)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L887-L898) 的演化同时适用于双点核，且硬系数满足原稿式 (5.3)：

$$
\frac{d\mathcal{F}_i}{d\ln\mu^2}=\sum_j P_{ji}^{(T)}\otimes\mathcal{F}_j,\qquad
\frac{dH_j}{d\ln\mu^2}=-\sum_i H_i\otimes P_{ji}^{(T)}.
$$

$P_{ji}^{(T)}$ 表示母部分子 $i$ 到子部分子 $j$。卷积可结合并可用乘积法则时，

$$
\frac{d}{d\ln\mu^2}\sum_i H_i\otimes\mathcal{F}_i
=\sum_j\left(\frac{dH_j}{d\ln\mu^2}+\sum_iH_i\otimes P_{ji}^{(T)}\right)\otimes\mathcal{F}_j=0.
$$

上述抵消仅针对保留项，不含未匹配的余项，也不需要散射波或 KP 近似。若投影分别与微分、卷积可交换，$N$ 和 $D$ 也不随 $\mu$ 变，因而 $S_{12}=N/D$ 不变。用于波配对时还需波不随 $\mu$ 变。若仅核侧多出一项，抵消一般失效；但分子分母同比例变化时，归一化后的形状仍不变。见[对照 E 与矩演化](examples.md#e)。

这些条件足以推出相应结论，并不保证它们在 QCD 中成立。[附录](examples.md) 给出对照和反例，不代替动力学匹配。
