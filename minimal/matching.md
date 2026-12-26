# 振幅匹配：怎样证明式 (3)？

[回到 L1](README.md#l1) · [修订稿式 (3)–(4)](https://github.com/Guns160/FF-SourceFunction/blob/08c0cd118028bc3e45f84fad41f2450445ab1d69/FINAL_PROOF_MANUSCRIPT.md#L32-L78) · [原稿式 (2.4)–(2.14)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L303-L375) · [模型和反例](examples.md#f) · [符号核验](matching.wl)

**结论。** 在指定的两体动力学中可以证明。对一般碎裂过程，若能识别出态，可把一组充分条件写成对**有限时刻的场矩阵元及其时间尾**的估计，不必先假定末端只有两体散射。这个估计还没有从 QCD 得到。仅凭低相对动量和观测对的弹性，不能保证小余项。

要证明的是下面的式子，**同一个**等时生产振幅用于整个低动量窗口，而且在求出左端前就能给余项定界：

$$
\mathcal M_{X,\alpha}^{(i)}(P_1^{\ast},P_2^{\ast})
=\int d^3\mathbf r^{\ast}\,\Psi_{\mathbf k^{\ast}}^{(-)\ast}(\mathbf r^{\ast})\,
\Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf r^{\ast})+\text{振幅余项}.
$$

如 [L1](README.md#l1)，此式按正权表示写。修订稿的 $A_X$ 是加权后的碎裂振幅，$g_X$ 对应加权后的生产轮廓，$b_X$ 是全部振幅余项，不只是 $\delta\mathcal M_{X,\alpha}^{(3\text{-body})}$。下文固定 $i,z,\mu,\Lambda_M$，$0<z<1$，取可区分、稳定、无自旋的两粒子，无库仑力。用 $\hbar=c=1$，$k^{\ast}=|\mathbf k^{\ast}|$。只读模型内的证明可直接看[第三节](#3)。

## 1

### 从光锥割关联函数得到共同内积

先不吸收权重。原稿定义 $\mathcal M_{X,\alpha}^{(i)}={}_{\mathrm{out}}\langle P_1,P_2;X|\bar{\mathcal O}^{(i)}_\alpha(0)|0\rangle$。在保平移、保正的正则化中，若两侧插入互为相应的伴随，平移左侧插入并积分 $\xi^-$，得到 $\delta(k^+-P_h^+-P_X^+)$。这一步没有移走任何 Wilson 线。单侧振幅可带端点颜色指标，规范不变性应检查收缩后的对象。

原稿式 (2.4) 的 $\mathcal P^{(i)}_{\beta\alpha}$ 要按式 (1.5) 的完整双线性理解。对夸克，若左侧列为 $v$，则右侧行为 $v^\dagger\gamma^0$，迹为 $v^\dagger\gamma^0\gamma^+v=\sqrt2\|\Lambda_+v\|^2$，其中 $\Lambda_+=\gamma^-\gamma^+/2$。若直接用右侧行 $r^T=v^\dagger\gamma^0$，双线性为 $r^T(\gamma^+\gamma^0)r^{\ast}=\sum_{\alpha,\beta}r_\alpha(\gamma^+\gamma^0)_{\alpha\beta}r_\beta^{\ast}$（写成 $\sum_{\alpha,\beta}r_\beta^{\ast}\mathcal P^{(q)}_{\beta\alpha}r_\alpha$ 时为 $(\gamma^+\gamma^0)^T$，标准实 Dirac/Weyl 表示下即 $\gamma^+\gamma^0$）；反夸克按列、行顺序相应还原。胶子取物理横向偏振。不是把 $\gamma^+$ 当正矩阵。对零范数方向取商。以下假设末态求和确为正测度且正则化后各范数有限；不把它推广到任意 $\overline{\mathrm{MS}}$ 减除结果。

**共同空间可以显式构造。** 在质心系，每个有 $n\ge1$ 个在壳旁观者的扇区，取 $x_j=p_j^{\ast+}/P_X^{\ast+}$，$P_X^{\ast+}=(1-z)M_h/(\sqrt2 z)$ 为切口规定的值。则

$$
\begin{aligned}
&\delta\!\left(P_X^{\ast+}-\sum_j p_j^{\ast+}\right)
\prod_j\frac{dp_j^{\ast+}\,d^2\mathbf p_{jT}^{\ast}}{2(2\pi)^3 p_j^{\ast+}}\\
&\quad=\frac1{P_X^{\ast+}}\,\delta\!\left(1-\sum_j x_j\right)
\prod_j\frac{dx_j\,d^2\mathbf p_{jT}^{\ast}}{2(2\pi)^3 x_j}.
\end{aligned}
$$

右边除首因子外的测度与 $\mathbf k^{\ast}$ 无关；在开单纯形和横向空间上可数分块为有限测度，再对粒子数、种类和离散指标求和。这里不含零模或额外约束。比较不同动量时固定这些标签，不能用任意随动量变的旁观者酉变换重新对齐振幅。下文直接在质心系规定割量；若从另一系变换过来，须另要求调节与匹配保持纵向 boost 协变，或计入相应转换。不能只变相空间而不变好分量或场强的矩阵元。

把 $\widetilde C_i(z,\mathbf0)/(P_X^{\ast+})_0$ 放进 $\sum_X$ 的测度。按[原稿式 (1.15)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L167-L180)，剩余的**平方**权重是

$$
\frac{\widetilde C_i(z,\mathbf k^{\ast})/P_X^{\ast+}}{\widetilde C_i(z,\mathbf0)/(P_X^{\ast+})_0}
=\frac{M_1 M_2}{E_1^{\ast} E_2^{\ast}}
\begin{cases}1,& i=q,\bar q,\\(M_1+M_2)/M_h,&i=g.\end{cases}
$$

下文用 $w(u)$ 表示这个纯运动学比值的正平方根，$u=M_h-M_1-M_2$ 是能量增量，$w(0)=1$。这里只用 $u$ 作实变量，不是 L2 的卷积变量。由 $E_1^{\ast}=(M_h^2+M_1^2-M_2^2)/(2M_h)$ 以及交换粒子指标后的式子可知，$w$ 在阈值光滑，$w(u)-1=O(u)$。若有其他权重或随动量移动的截断，须另计入振幅。这样得到 $\widetilde D_1^{h_1h_2/i}=\|\mathcal M_{X,\alpha}^{(i)}\|^2$，但还没有得到源。

## 2

### 不先丢掉旁观者：有限时间的充分判据

**读法。** 第三节从生产顶点正向构造源。本节处理更难的情形：如果不能把旁观者关掉，能否不拟合任何出射动量，直接检查式 (3) 的误差？为此只在证明内部引入有限时间的测试向量和范数，不重新定义原稿的物理对象。

**为什么换起点？** 真空两体方程 (2.7) 不含 $X$，不能单独推出 (2.8)。例如先发生 $12$ 散射，再发生 $1a$ 散射，最后又发生 $12$ 散射。抽出末端纯 $12$ 梯子后，前两次仍在生产端，未必短程；若再算作独立三体余项就会重复。下面改用运动方程，保留所有不能由指定两体势描述的作用。

**从什么量算起？** 仅在证明内用 $f(t;u)$ 表示质心系有限时刻的相对坐标向量，$j(t;u)$ 表示它的驱动项。两者均带 $X,\alpha$ 指标，不是散射振幅或新增的源函数。下面给出一种可检验的场论构造和所需的极限条件。

取原稿 (2.6) 极点留数归一的插值场，空间傅里叶变换用 $e^{-\mathrm i\mathbf q\cdot\mathbf x}$。在每条腿上使用正能提取式

$$
e^{\mathrm i M_a t}\big(\omega_a(\mathbf q)+\mathrm i\partial_t\big)\Phi_a(t,\mathbf q),
\qquad \omega_a(\mathbf q)=\sqrt{M_a^2+\mathbf q^2}.
$$

在 ${}_{\mathrm{out}}\langle X|\cdots\bar{\mathcal O}^{(i)}_\alpha(0)|0\rangle$ 中依次插入这两条腿，取动量 $\mathbf q,-\mathbf q$（质心系总三动量已投到零），乘第一节的 $w(u)$，再按 $\int\frac{d^3\mathbf q}{(2\pi)^3}e^{\mathrm i\mathbf q\cdot\mathbf r^{\ast}}$ 作逆傅里叶变换（与第三节 $\langle\mathbf r^{\ast}|\mathbf q\rangle=e^{\mathrm i\mathbf q\cdot\mathbf r^{\ast}}$ 一致），即为 $f(t;u)$。用独立时间求导再取等时。对单位系数的正能平面波模 $e^{-\mathrm i\omega_a t}$，有 $e^{\mathrm iM_a t}(\omega_a+\mathrm i\partial_t)e^{-\mathrm i\omega_a t}=2\omega_a e^{-\mathrm i(\omega_a-M_a)t}$，与自由场算符 $\Phi_a(t,\mathbf q)$ 中 $a_{\mathbf q}/(2\omega_a)$ 的协变归一化相配（从而抽出 $a_{\mathbf q}e^{-\mathrm i(\omega_a-M_a)t}$）。先用波包、平滑调节及必要的谱滤波定义乘积；若滤波随时间变，其导数也计入。这里 $t$ 是两条腿共同的提取时刻，不是 $\Delta t^{\ast}$。

选定只作用在相对坐标上（对旁观者标签 $X$ 平凡，即 $H_{\mathrm{eff}}\otimes I_X$）的自伴、短程两体比较动力学 $H_{\mathrm{eff}}=H_0+V_{12}$。这里保留式 (2.14) 动能的完整色散 $H_0(\mathbf q)=\omega_1(\mathbf q)+\omega_2(\mathbf q)-M_1-M_2$，以便与精确在壳能量一致。若改用原稿最低阶非相对论模型，须在该模型中统一用 $E^{\ast}=k^{\ast2}/(2\mu_{12})$ 和相应传播子，不能只在无限时间相位里换色散。

$$
j(t;u)=(\partial_t+\mathrm i H_{\mathrm{eff}})f(t;u).
$$

这给出了**独立的插入算符**：$\partial_t+\mathrm i H_0$ 对乘积按两条腿分配，每次把一条提取式换为 $\mathrm i e^{\mathrm iM_a t}(\partial_t^2+\omega_a^2)\Phi_a$，再加 $\mathrm i V_{12} f$。这由乘积求导直接得到。若选时序格林函数定义，则还要保留接触项。选势固定后，这些量可在不使用目标在壳振幅的情况下定义。不能假定它们小；特别是 $\bar{\mathcal O}$ 内有未来指向的链，有限提取时刻不表示链已终止。

**判据。** 令 $Y=L^2_X(L^1(d^3\mathbf r^{\ast}))$，即先取空间绝对积分，再取第一节的正权范数。设：

- **出态识别。** 对每个独立的 $u\ge0$，当 $t\to+\infty$ 时，$e^{\mathrm iH_0 t} f(t;u)$ 在 $L^2_X(L^2_{\mathbf r^{\ast}})$ 中对任意 $\xi\in L^2_X$ 和紧支集测试波包 $\phi\in C_c(\mathbb R^3\setminus\{\mathbf 0\})$ 的弱极限给出上述两腿的出态矩阵元 $\mathcal M^{(i)}(\mathbf q;u)$。先让 $\mathbf q,u$ 独立，再施加切口 $\mathbf q=\mathbf k^{\ast}$、$u=H_0(\mathbf k^{\ast})=M_h-M_1-M_2$。要求切口按连续代表取值，或证明相应的波包极限。仅有几乎处处的等式不能限制到这张零测度曲面上。
- **动力学。** 原稿式 (2.13) 的 $\Omega_{(-)}=\lim_{T\to+\infty} e^{\mathrm i H_{\mathrm{eff}}T}e^{-\mathrm i H_0T}$（对 $X$ 平凡作用）在 $L^2_{\mathbf r^{\ast}}$ 的波包上强存在，并具有广义本征波表示 $(\Omega_{(-)}\psi)(\mathbf r^{\ast})=\int_K\frac{d^3\mathbf q}{(2\pi)^3}\Psi_{\mathbf q}^{(-)}(\mathbf r^{\ast})\psi(\mathbf q)$（$\psi\in C_c(K)$，其中 $K\subset\mathbb R^3\setminus\{\mathbf 0\}$ 紧致，$\Psi_{\mathbf q}^{(-)}$ 具有单位入射振幅）。$f$ 在 $L^2_X(L^2_{\mathbf r^{\ast}})$ 中满足上述受驱方程的 Bochner 积分形式，$f(0;u)\in L^2_X(L^2_{\mathbf r^{\ast}})\cap Y$，且 $j(\cdot;u)\in L^1([0,\infty);L^2_X(L^2_{\mathbf r^{\ast}}))\cap L^1([0,\infty);Y)$。各量联合可测。
- **取值与变化。** 对非零动量 $\mathbf q\in\mathbb R^3\setminus\{\mathbf 0\}$，$\mathbf q\mapsto\Psi_{\mathbf q}^{(-)}(\mathbf r^{\ast})$ 对几乎所有 $\mathbf r^{\ast}$ 连续（连同关于 $\mathbf r^{\ast}$ 的可测性自动蕴含关于 $(\mathbf q,\mathbf r^{\ast})$ 的联合可测性），且空间上确界在远离原点的每个紧子集 $K\subset\mathbb R^3\setminus\{\mathbf 0\}$ 上一致有界：$M_K:=\sup_{\mathbf q\in K}\|\Psi_{\mathbf q}^{(-)}\|_\infty<\infty$。$f(0;u),j(\cdot;u)$ 在 $Y,L^1([0,\infty);Y)$ 中随 $u\ge0$ 连续。为给出量化界，设下式左端不超过 $Lu$（$u\ge0$），其中 $L$ 由场矩阵元估计（可依赖所考察的动量窗口及参数族）；若只知连续，可保留左端本身。

$$
\|f(0;u)-f(0;0)\|_Y+\int_0^\infty\!dt\,\|j(t;u)-j(t;0)\|_Y\le Lu.
$$

**证明。** 在 $[0,T]$（$T>0$）上对 $\partial_t\bigl(e^{\mathrm iH_{\mathrm{eff}}t}f(t;u)\bigr)=e^{\mathrm iH_{\mathrm{eff}}t}j(t;u)$ 积分，得到

$$
e^{\mathrm i H_{\mathrm{eff}}T}f(T;u)=f(0;u)+\int_0^Tdt\,e^{\mathrm i H_{\mathrm{eff}}t}j(t;u).
$$

因为 $e^{\mathrm i H_{\mathrm{eff}}t}$ 在 $L^2_X(L^2_{\mathbf r^{\ast}})$ 上酉且 $j(\cdot;u)\in L^1([0,\infty);L^2_X(L^2_{\mathbf r^{\ast}}))$，右端随 $T\to+\infty$ 在 $L^2_X(L^2_{\mathbf r^{\ast}})$ 中强收敛到 $f(0;u)+\int_0^\infty dt\,e^{\mathrm i H_{\mathrm{eff}}t}j(t;u)$。任取 $\xi\in L^2_X$ 和 $\phi\in C_c(\mathbb R^3\setminus\{\mathbf 0\})$，记 $K=\operatorname{supp}\phi$、$\Omega_{(-),T}=e^{\mathrm i H_{\mathrm{eff}}T}e^{-\mathrm i H_0T}$，将上式与 $\xi\otimes(\Omega_{(-),T}\phi)$ 配对。左端由 $e^{\mathrm i H_{\mathrm{eff}}T}$ 的酉性化为 $\langle\xi\otimes\phi\mid e^{\mathrm i H_0T}f(T;u)\rangle$，在 $T\to+\infty$ 时由出态识别趋于 $\langle\xi\otimes\phi\mid\mathcal M^{(i)}(\cdot;u)\rangle$；右端两因子均强收敛，故趋于

$$
\langle\xi\otimes\Omega_{(-)}\phi\mid f(0;u)\rangle
+\int_0^\infty dt\,\langle\xi\otimes\Omega_{(-)}\phi\mid e^{\mathrm i H_{\mathrm{eff}}t}j(t;u)\rangle.
$$

由 $\Omega_{(-)}$ 的强极限定义得交织关系 $e^{-\mathrm i H_{\mathrm{eff}}t}\Omega_{(-)}=\Omega_{(-)}e^{-\mathrm i H_0t}$（因 $e^{-\mathrm i H_{\mathrm{eff}}t}\Omega_{(-),T}=\Omega_{(-),T-t}e^{-\mathrm i H_0t}$）。由于 $e^{-\mathrm i H_0t}\phi\in C_c(K)$ 保持支集与模长不变，代入广义本征波表示后，每个频率 $\mathbf q\in K$ 上出现的是相位 $e^{\mathrm i H_0(\mathbf q)t}$（在施加切口前**不是** $e^{\mathrm iut}$）。由 $\sigma$-有限性、$L^2_X$ 上的柯西–施瓦茨不等式以及 $Y=L^2_X(L^1(d^3\mathbf r^{\ast}))$ 的定义，全部被积函数的绝对值积分满足控制界

$$
\frac{M_K}{(2\pi)^3}\|\phi\|_{L^1(K)}\|\xi\|_{L^2_X}
\left(\|f(0;u)\|_Y+\int_0^\infty dt\,\|j(t;u)\|_Y\right)<\infty.
$$

由 Tonelli/Fubini 交换积分次序，记

$$
R_X(\mathbf q,u):=\left\langle\Psi_{\mathbf q}^{(-)}\left|\,
f_X(0;u)+\int_0^\infty dt\,e^{\mathrm i H_0(\mathbf q)t}j_X(t;u)\right.\right\rangle,
$$

其中及下文尖括号只积相对坐标 $\mathbf r^{\ast}$。于是对一切 $\xi\in L^2_X$ 和 $\phi\in C_c(\mathbb R^3\setminus\{\mathbf 0\})$ 都有 $\langle\xi\otimes\phi\mid\mathcal M^{(i)}(\cdot;u)\rangle=\int_K\frac{d^3\mathbf q}{(2\pi)^3}\phi^{\ast}(\mathbf q)\langle\xi\mid R_{\cdot}(\mathbf q,u)\rangle_{L^2_X}$。由 Minkowski 积分不等式，$\bigl\|\int_0^\infty dt\,|j_X(t;u)(\mathbf r^{\ast})|\bigr\|_Y\le\int_0^\infty dt\,\|j(t;u)\|_Y<\infty$，故对 $\nu$-几乎所有 $X$ 与几乎所有 $\mathbf r^{\ast}$ 有 $\int_0^\infty dt\,|j_X(t;u)(\mathbf r^{\ast})|<\infty$；结合 $\Psi_{\mathbf q}^{(-)}(\mathbf r^{\ast})$ 对几乎所有 $\mathbf r^{\ast}$ 的动量连续性与一致界 $M_K$（对任一收敛序列 $\mathbf q_n\to\mathbf q$，只需除去可数个零测集），先在 $(t,\mathbf r^{\ast})$ 上再在 $L^2_X$ 中用控制收敛（控制函数为 $M_K\bigl[|f_X(0;u)(\mathbf r^{\ast})|+\int_0^\infty dt\,|j_X(t;u)(\mathbf r^{\ast})|\bigr]$），便知 $\mathbf q\mapsto R_{\cdot}(\mathbf q,u)$ 是从 $\mathbb R^3\setminus\{\mathbf 0\}$ 到 $L^2_X$ 的连续映射，从而在每个紧集 $K$ 上属于 $L^2(K;L^2_X)$；另一方面 $\mathcal M^{(i)}(\cdot;u)\in L^2_X(L^2_{\mathbf r^{\ast}})$ 经 Plancherel 等同到动量空间测度 $d^3\mathbf q/(2\pi)^3$ 后在 $K$ 上也属于 $L^2(K;L^2_X)$。因此由 $L^2_X$ 值函数的 Lebesgue 微分定理（并取覆盖 $\mathbb R^3\setminus\{\mathbf 0\}$ 的可数个紧集），对 Lebesgue 几乎所有 $\mathbf q\in\mathbb R^3\setminus\{\mathbf 0\}$ 有 $\mathcal M_{\cdot,\alpha}^{(i)}(\mathbf q;u)=R_{\cdot}(\mathbf q,u)$（作为 $L^2_X$ 元素）。对 $\mathbf k^{\ast}\ne\mathbf 0$，在切口 $\mathbf q=\mathbf k^{\ast}$、$u=H_0(\mathbf k^{\ast})\ge0$ 上取该连续代表，$e^{\mathrm i H_0(\mathbf q)t}$ 化为 $e^{\mathrm iut}$，即得（作为 $L^2_X$ 中的等式）

$$
\mathcal M_{X,\alpha}^{(i)}(P_1^{\ast},P_2^{\ast})
=\left\langle\Psi_{\mathbf k^{\ast}}^{(-)}\left|\,f(0;u)+\int_0^\infty dt\,e^{\mathrm iut}j(t;u)\right.\right\rangle .
$$

（若动量连续性与局部一致界延拓到 $\mathbf q=\mathbf 0$，则该式在 $\mathbf k^{\ast}=\mathbf 0$、$u=0$ 处同样成立。）全过程没有把平面波当作 $L^2$ 向量。计算阈值向量

$$
f(0;0)+\int_0^\infty dt\,j(t;0).
$$

它不依赖外部 $\mathbf k^{\ast}$，且属于 $Y$，在波有界的窗口满足修订稿式 (3) 后的可积条件。**它是否恰为原稿式 (2.26) 的 $\Gamma^{\mathrm{ET}}$ 是另一个问题。** 若坚持指定的生产算符，另要求 $\Gamma^{\mathrm{ET}}\in Y$，并保留下面第一项。因 $h\mapsto\langle\Psi_{\mathbf k^{\ast}}^{(-)}|h\rangle$ 是从 $Y$ 到 $L^2_X$ 的有界线性映射，算符范数不超过 $\|\Psi_{\mathbf k^{\ast}}^{(-)}\|_\infty$（从而可与 $Y$ 中的 Bochner 积分交换），把被配对向量拆为

$$
\begin{aligned}
&f(0;u)+\int_0^\infty dt\,e^{\mathrm iut}j(t;u)-\Gamma^{\mathrm{ET}}\\
&\quad=\left[f(0;0)+\int_0^\infty dt\,j(t;0)-\Gamma^{\mathrm{ET}}\right]
+\bigl[f(0;u)-f(0;0)\bigr]\\
&\qquad+\int_0^\infty dt\,e^{\mathrm iut}\bigl[j(t;u)-j(t;0)\bigr]
+\int_0^\infty dt\,(e^{\mathrm iut}-1)j(t;0),
\end{aligned}
$$

再应用 Minkowski 积分不等式、$|e^{\mathrm iut}|=1$、$|e^{\mathrm iut}-1|\le\min(2,ut)$（$u,t\ge0$）与量化变化界 $\le Lu$，得到

$$
\begin{aligned}
\|\text{振幅余项}\|&\le\|\Psi_{\mathbf k^{\ast}}^{(-)}\|_\infty\Bigg[
\left\| f(0;0)+\int_0^\infty dt\,j(t;0)-\Gamma_{X,\alpha}^{\mathrm{ET}}\right\|_Y\\
&\qquad+Lu+\int_0^\infty dt\,\min(2,ut)\,\|j(t;0)\|_Y\Bigg],\\
0\le u&=\sum_{a=1}^2\frac{k^{\ast2}}{E_a^{\ast}+M_a}\le\frac{k^{\ast2}}{2\mu_{12}}.
\end{aligned}
$$

右端只需**独立计算的生产矩阵元、波和阈值匹配**，不含待估的物理振幅之差。若用阈值向量本身作匹配处方，第一项为零，但它可能含旁观者作用、依赖 $V_{12}$，不能据此宣称得到了原稿的短程两粒子不可约（2PI）算符。若波在原点奇异，可取几乎处处有限的可测空间权 $w(\mathbf r^{\ast})\ge1$ 并改用范数 $\|h\|_{Y_w}:=\bigl\|\int d^3\mathbf r^{\ast}\,w(\mathbf r^{\ast})|h_X(\mathbf r^{\ast})|\bigr\|_{L^2_X}$；因 $w\ge1$ 故 $Y_w\hookrightarrow Y$，将上述各处的波上界换为 $\|\Psi_{\mathbf q}^{(-)}/w\|_\infty$（并假设在每个紧集 $K$ 上一致有限）后全部交换与控制收敛照常成立，且 $1+|\Psi_{\mathbf k^{\ast}}^{(-)}|\le(1+\|\Psi_{\mathbf k^{\ast}}^{(-)}/w\|_\infty)w$，因此 $\Gamma^{\mathrm{ET}}\in Y_w$ 仍蕴含修订稿式 (3) 后的可积条件。

**只计算到有限时间也能用。** 若只得到 $0\le t\le T$（$T\ge0$）的场数据，可把 $\int_0^\infty dt\,e^{\mathrm iut}j(t;u)$ 拆成 $[0,T]$ 与 $[T,\infty)$ 两段，仅在 $[0,T]$ 上减去 $j(t;0)$ 并作同样的拆分，于是方括号中第一项的积分截到 $T$，其余两项的积分也截到 $T$，最后只另加 $\int_T^\infty dt\,\|j(t;u)\|_Y$（因 $|e^{\mathrm iut}|=1$），尾部不需要再加一次阈值贡献。尾界仍须另证。这样不必先知道完整的在壳解。

**同一出态不决定阈值向量。** 例如把 $f$ 改成 $f+\chi(t)h$，$\chi$ 光滑且紧支撑在正时间，$h,H_{\mathrm{eff}}h$ 属于两种空间。出态不变，因为带相位配对多出的是 $\partial_t[e^{\mathrm iut}\chi(t)\langle\Psi_{\mathbf k^{\ast}}^{(-)}|h\rangle]$ 的积分。阈值向量却多出 $\mathrm i H_{\mathrm{eff}}h\int\chi(t)dt$。因此第三节的注入模型与这里的场提取方案不能凭相同出态等同。若场谱分析能独立分出在自由绘景下仅弱趋零的部分，也可先扣除它，再对剩余向量用判据；此时初值、驱动和阈值比较项须一起重算。

**误差阶数。** 第一项为零时，波界一致有界、$L$ 有界、$\int t\|j(t;0)\|_Ydt$ 一致有限，才由此得到二阶绝对振幅界。若沿 $k^{\ast}a_0=c\ne0$ 波界增长为 $O(1/k^{\ast})$，其余条件一致，也只保证一阶。甚至只要有共同包络 $\|j(t;0)\|_Y\le h(t)$ 且 $\int(1+\sqrt{\Lambda_M t})h(t)dt<\infty$，就可用 $\min(2,ut)/k^{\ast}\le\sqrt{t/\mu_{12}}$ 和支配收敛得到 $o(1)$。这些都是振幅界，不能跳过 [L1 的干涉项](README.md#l1)。

**非弹性谱不必在实时间指数衰减。** 上面绝对可积的判据还可放宽。允许 $j$ 除可积部分外另含 $\int e^{-\mathrm i\lambda t}\,d\sigma_u(\lambda)$，其中谱测度在 $Y$ 和平方可积空间中总变差有限，支撑在 $|\lambda|\ge\Delta>0$，取 $0\le u<\Delta/2$。另要求 $f(T;u)$ 在平方可积空间一致有界且原来的弱出态识别成立。$\Delta$ 是**这个驱动项**的频率间隔，不能用真空质量隙或两体非弹性阈值直接代替。

证明时先以固定的 $\Omega_{(-)}$ 代替随 $T$ 的波算符：对任一测试波包，差值由波算符的强收敛和 $f(T;u)$ 的一致界控制。再将有限时间恒等式乘 $\varepsilon e^{-\varepsilon T}$ 对 $T\ge0$ 平均，$\varepsilon\downarrow0$ 时保留原弱极限。交换积分后每个频率的乘子是 $1/[\varepsilon+\mathrm i(\lambda-u)]$；先在能量小于 $\Delta/2$ 的波包上取极限，再取连续代表。因此只需在阈值向量中加入 $-\mathrm i\int d\sigma_0(\lambda)/\lambda$，并在上界的方括号中另加

$$
\frac{2}{\Delta}\|\sigma_u-\sigma_0\|_{\mathrm{TV},Y}
+\frac{2u}{\Delta^2}\|\sigma_0\|_{\mathrm{TV},Y}.
$$

这里 $\mathrm{TV}$ 表示总变差。第二项来自 $|1/(\lambda-u)-1/\lambda|\le2u/\Delta^2$。若谱测度在上述总变差下对 $u$ 为 Lipschitz 连续，这一部分也有二阶动量界。谱移到阈值、测度奇异或旁观者导致的无隙部分不能这样处理。

**一个可直接估计旁观者的例子。** 在独立的通道模型中，假设只在初始时刻注入，形成后只多一个强可测、有界自伴相互作用。它可混合共同空间内的 $X$，但作用后的相对坐标支撑在体积 $|B|$ 的区域中。设算符范数不超过可积函数 $v(t)$，则 $j$ 是该作用乘 $-\mathrm i f$。酉演化和空间柯西–施瓦茨给 $\|j(t;u)\|_Y\le |B|^{1/2} v(t)\|f(0;u)\|_{L^2_X(L^2)}$。若 $\Gamma^{\mathrm{ET}}=f(0;0)$，不吸收该作用，直接用 $\int v(t)dt$ 乘上前述因子和波界即可估计它的全部贡献，另计初值变化。此估计包含任意多次交错散射，却**不随小动量自动消失**。真实三体势未必满足这个支撑条件。

## 3

### 哪个模型能直接给出原稿式 (2.26)？

**独立的模型起点。** 在同一方案固定一个双时生产顶点 $\Gamma_{X,\alpha}^{(0)}$，不含随后要演化的末端纯两体梯子。假设两粒子产生前无该对，先产生的一粒在另一粒产生前自由传播，两者齐备后只受 $H_{\mathrm{eff}}$ 作用。允许两次产生相关，无需把顶点写成两个单粒子源之积。这是**瞬时、保粒子数模型**，不是由观测对低于非弹性阈值推得的结论。以下只复用第二节的受驱方程和散射理论，不把注入态认作由 QCD 场提取的态。

在 $\langle\mathbf r^{\ast}|\mathbf q\rangle=e^{\mathrm i\mathbf q\cdot\mathbf r^{\ast}}$ 的归一化下指定注入。采用 $d^3\mathbf q/(2\pi)^3$ 的相对动量积分，并将总三动量投影到零；其他与动量无关的归一化放入顶点。两条外腿从平面波转到协变态给 $2\sqrt{E_1^{\ast}E_2^{\ast}}$。将阈值常数 $2\sqrt{M_1M_2}$ 一次性纳入生产顶点，第一节的 $w(u)$ 还须乘 $\sqrt{E_1^{\ast}E_2^{\ast}/(M_1M_2)}$。两者乘积在夸克和反夸克通道为 1，在胶子通道为 $\sqrt{(M_1+M_2)/M_h}$。这是在壳后的标量，不能把依赖内部 $\mathbf q$ 的因子穿过 $V_{12}$。在这个模型中，式 (2.26) 的顶点按此方案理解。

**先看一次发射。** 取 $t_1^{\ast},t_2^{\ast}\ge0$，$t=\max(t_1^{\ast},t_2^{\ast})$，$\Delta t^{\ast}=t_1^{\ast}-t_2^{\ast}$。第一粒从早到晚的单体演化在动量表象乘 $e^{-\mathrm i\omega_{\mathrm{first}}(\mathbf q)|\Delta t^{\ast}|}$。晚时刻到探测时刻 $T$ 的演化为 $e^{-\mathrm i(H_{\mathrm{eff}}+M_1+M_2)(T-t)}$。投影到自由出态并取 $T\to\infty$，从波算符定义得 $e^{\mathrm iM_h t}\langle\Psi_{\mathbf k^{\ast}}^{(-)}|$。因而两段演化合起来给

$$
\begin{aligned}
&e^{\mathrm i M_h t-\mathrm i\omega_{\mathrm{first}}(\mathbf q)|\Delta t^{\ast}|}\\
&\quad=e^{\mathrm i(M_1t_1^{\ast}+M_2t_2^{\ast})}\,
e^{\mathrm iut}\,e^{-\mathrm i(\omega_{\mathrm{first}}(\mathbf q)-M_{\mathrm{first}})|\Delta t^{\ast}|}.
\end{aligned}
$$

两种发射顺序都成立。最后一项即式 (2.25) 的 $\mathcal U_{\mathrm{free}}$。把它从共轭波移到顶点上用的是核的**转置**（乘子关于 $\mathbf q$ 偶），不是取厄米共轭。用原稿坐标再看一遍：$M_h T^{\ast}=E_1^{\ast}t_1^{\ast}+E_2^{\ast}t_2^{\ast}$，加上式 (2.23) 的 $(E_{\mathrm{first}}^{\ast}-M_{\mathrm{first}})|\Delta t^{\ast}|$，恰好等于 $M_1t_1^{\ast}+M_2t_2^{\ast}+ut$。**不必分别估计重心漂移和相对时间相位。**

**再叠加发射。** 将每次注入按晚时刻 $t$ 分组。剥去 $e^{\mathrm iut}$ 后，把剩下的阈值载频、早粒子传播和生产顶点以及上述外权、旁观者拉回一起作为模型的注入项 $j(t;u)$。$f(0;u)$ 只计初始注入。要求满足第二节相应可积性和输入变化条件。对 $u=0$ 积分，用阈值重心坐标 $T_0^{\ast}=(M_1t_1^{\ast}+M_2t_2^{\ast})/(M_1+M_2)$，与 $\Delta t^{\ast}$ 换元的雅可比绝对值为 1。质心空间积分同样平移到阈值坐标，恰得[原稿式 (2.22)、(2.26)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L455-L494)：

$$
\begin{aligned}
f(0;0)+\int_0^\infty dt\,j(t;0)
&=\int d(\Delta t^{\ast})\,\mathcal U_{\mathrm{free}}(\Delta t^{\ast})
\widehat\Gamma_{X,\alpha}^{(0)}(\Delta t^{\ast},\mathbf r^{\ast};P_{h,0}^{\ast})\\
&=\Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf r^{\ast}).
\end{aligned}
$$

在初始时刻注入的部分计入初值而不重复积分。一般时间支撑也可直接对两次发射积分，把界中的 $t$ 换成 $|\max(t_1^{\ast},t_2^{\ast})|$。须对传播**后**的源验绝对收敛，不能把 $L^2$ 酉性当作空间 $L^1$ 界。

**可手算的充分例。** 若除上述外权外生产输入固定、全部注入都在 $0\le t\le\tau_s$，由 $|e^{\mathrm iut}-1|\le u t$，夸克和反夸克通道有

$$
\|\text{振幅余项}\|\le \|\Psi_{\mathbf k^{\ast}}^{(-)}\|_\infty
\frac{k^{\ast2}}{2\mu_{12}}\int_0^{\tau_s}dt\,t\,\|j(t;0)\|_Y .
$$

胶子通道另加 $\|\Psi_{\mathbf k^{\ast}}^{(-)}\|_\infty(1-\sqrt{(M_1+M_2)/M_h})\,\|\Gamma_{X,\alpha}^{\mathrm{ET}}\|_Y$ 即可，因为外权不超过 1，可先乘在相位误差上。右边各项量纲均为振幅。这样从演化推出修订稿式 (3)，没有假设式 (4) 的极点投影。夸克和反夸克通道只在 $t=0$ 注入时，振幅余项严格为零，$V_{12}$ 不必弱。即使两粒同时发射，若共同发射时刻不固定，仍要控制 $e^{\mathrm iut}$；见[反例 G](examples.md#g)。

**怎样不借助未知振幅给波定界？** 只为这一例，在整个模型中采用原稿最低阶非相对论色散 $E^{\ast}=k^{\ast2}/(2\mu_{12})$，固定加权注入。设实局域势支撑在半径 $R$ 的球内，$\mu_{12}R^2\|V_{12}\|_\infty<1$。自由 resolvent 的核模为 $\mu_{12}/(2\pi|\mathbf r-\mathbf y|)$，而球上 $1/|\mathbf r-\mathbf y|$ 的积分在球心最大，等于 $2\pi R^2$（球内为 $2\pi(R^2-|\mathbf r|^2/3)$，球外为 $4\pi R^3/(3|\mathbf r|)$）。故散射方程是收缩映射，波界至多为 $1/(1-\mu_{12}R^2\|V_{12}\|_\infty)$。

取同时发射、但共同发射时刻有指数分布的**振幅**注入 $j(t;0)=e^{-t/\tau_s}\Gamma_{X,\alpha}^{\mathrm{ET}}/\tau_s$，$t\ge0$，无初值，$\tau_s>0$，空间轮廓属于前述两种空间。直接积分给保留振幅乘 $1/(1-\mathrm i E^{\ast}\tau_s)$，从而

$$
\|\text{振幅余项}\|\le
\frac{E^{\ast}\tau_s}{\sqrt{1+(E^{\ast}\tau_s)^2}}\,
\frac{\|\Gamma_{X,\alpha}^{\mathrm{ET}}\|_Y}{1-\mu_{12}R^2\|V_{12}\|_\infty}.
$$

这是一条只含预先给定的势、生产输入与运动学的绝对界。收缩条件只是为了显式求界；不能拿它外推到幺正极限。

## 4

### 距离 QCD 结论还差什么？

- **出态和方案。** 需在有未来指向规范链、指定末态切口的碎裂算符上，证明出态提取、规范链极限和正则化或减除彼此兼容。颜色排序和 $\mathcal W_n^\dagger\mathcal W_n=1$ 不能移去夹在中间的测量投影。波包极限不自动给出固定动量的振幅范数界。
- **阈值源的身份。** 若坚持原稿 (2.28) 的 2PI 生产算符，需独立比较它与第二节阈值向量。仅由真空 Bethe–Salpeter 方程写出 $G_{12}$，再把 $G_{12}^{-1}G_{X,\alpha}^{(i)}$ 命名为顶点，不保证短程或正则。[例 F](examples.md#f) 展示了连瞬时核都可能要同时匹配势和源。
- **一致估计。** 需在共同旁观者范数中控制驱动项的时间尾和能量变化，包括三体作用、链附件、非弹性谱、负能极点、离壳与截断效应，或给能替代绝对矩的振荡估计。实时间谱隙不意味着指数衰减；内部 $\mathbf q^2/M_a^2$ 不等于外部 $k^{\ast2}/M_a^2$。[反例 H](examples.md#h) 表明单旁观者在固定 $z$ 的切口上尤其要单独检查。

这条路线不要求先把所有旁观者作用逐图消去，但也没有证明它们的总和在 QCD 中足够小。由此得到的是可检查的**充分条件**，不是普遍必要条件，也不是对角 KP 近似或共同演化的证明。

### 文献对照

- [Pitonyak 等，式 (1)–(5)、(14)–(16)、(S17)](https://arxiv.org/abs/2305.11995)：光锥割关联函数及数密度约定。本文沿原稿交换光锥正、负方向。
- [Collins，§§IX、XII 和附录 A](https://arxiv.org/abs/1904.10923)：波包、谱滤波及弱极限与强极限之别。不是对这里的无限规范链插入的证明。
- [Anchishkin、Heinz、Renk，式 (9)–(10)、(19)–(24)、(29)–(34)](https://arxiv.org/abs/nucl-th/9710051)：非相对论模型中的晚时投影与早粒子自由传播；文中采用独立发射。第三节改用指定的双时注入。
- [Liu 等，式 (4)–(20)](https://arxiv.org/abs/2609.19161) 与 [Smith、Blum，式 (6)–(12)](https://arxiv.org/abs/2602.02810)：环境分离、等时、在壳和对角近似是不同步骤。第二节的判据与下列反例是本文推导，并非这些文献给出的 QCD 定理。
