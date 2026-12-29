# 振幅匹配：怎样证明式 (3)？

[回到 L1](README.md#l1) · [修订稿式 (3)–(4)](../FINAL_PROOF_MANUSCRIPT.md#2-what-the-matching-must-supply) · [原稿式 (2.4)–(2.14)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L303-L375) · [模型和反例](examples.md#f) · [符号核验](matching.wl)

**结论。** 在指定的两体动力学中可以证明。对一般碎裂过程，若能识别出态，可把一组充分条件写成对**有限时刻的场矩阵元及其时间尾**的估计，不必先假定末端只有两体散射。这个估计还没有从 QCD 得到。仅凭低相对动量和观测对的弹性，不能保证小余项。

要证明的是下面的式子，**同一个**等时生产振幅用于整个低动量窗口，而且在求出左端前就能给余项定界：

$$
A_X(\mathbf k^{\ast})
=\int d^3\mathbf r^{\ast}\,\Psi_{\mathbf k^{\ast}}^{(-)\ast}(\mathbf r^{\ast})\,
\Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf r^{\ast})+\text{振幅余项}.
$$

如 [L1](README.md#l1)，此式按正权表示写。修订稿的 $A_X$ 是加权后的碎裂振幅，$g_X$ 对应加权后的生产轮廓，$b_X$ 是全部振幅余项，不只是 $\delta\mathcal M_{X,\alpha}^{(3\text{-body})}$。下文固定 $i,z,\mu,\Lambda_M$，$0<z<1$，取两种质量为正、可区分、稳定、无自旋的粒子，无库仑力，在首个非弹性阈值以下讨论。用 $\hbar=c=1$，$k^{\ast}=|\mathbf k^{\ast}|$。只读模型内的证明可直接看[第三节](#3)。

## 1

### 从光锥割关联函数得到共同内积

先不吸收权重。原稿定义 $\mathcal M_{X,\alpha}^{(i)}={}_{\mathrm{out}}\langle P_1,P_2;X|\bar{\mathcal O}^{(i)}_\alpha(0)|0\rangle$。在保平移、保正的正则化中，若两侧插入互为相应的伴随，平移左侧插入并积分 $\xi^-$，得到 $\delta(k^+-P_h^+-P_X^+)$。这一步没有移走任何 Wilson 线。单侧振幅可带端点颜色指标，规范不变性应检查收缩后的对象。

原稿式 (2.4) 的 $\mathcal P^{(i)}_{\beta\alpha}$ 要按式 (1.5) 的完整双线性理解。取 $(+---)$、$(\gamma^0)^\dagger=\gamma^0$ 和 $(\gamma^j)^\dagger=-\gamma^j$（空间指标），故 $(\gamma^+)^\dagger=\gamma^-$。对夸克，若左侧列为 $v$，则右侧行为 $v^\dagger\gamma^0$，迹为 $v^\dagger\gamma^0\gamma^+v=\sqrt2\|\Lambda_+v\|^2$，其中 $\Lambda_\pm=\gamma^\mp\gamma^\pm/2$。若直接用右侧行 $r^T=v^\dagger\gamma^0$，双线性为 $r^T(\gamma^+\gamma^0)r^{\ast}=\sum_{\alpha,\beta}r_\alpha(\gamma^+\gamma^0)_{\alpha\beta}r_\beta^{\ast}$（写成 $\sum_{\alpha,\beta}r_\beta^{\ast}\mathcal P^{(q)}_{\beta\alpha}r_\alpha$ 时为 $(\gamma^+\gamma^0)^T$，当 $\gamma^0,\gamma^3$ 为实矩阵时即 $\gamma^+\gamma^0$）。这是半正定矩阵 $\gamma^+\gamma^0=\sqrt2\Lambda_-$ 的转置，仍半正定。反夸克若以列为生产振幅，收缩矩阵为 $\gamma^0\gamma^+$。胶子取物理横向偏振。不是把 $\gamma^+$ 当正矩阵。对零范数方向取商。以下假设末态求和确为正测度且正则化后各范数有限；不把它推广到任意 $\overline{\mathrm{MS}}$ 减除结果。

**共同空间可以显式构造。** 在质心系，每个有 $n\ge1$ 个在壳旁观者的扇区，取 $x_j=p_j^{\ast+}/P_X^{\ast+}$，$P_X^{\ast+}=(1-z)M_h/(\sqrt2 z)$ 为切口规定的值。则

$$
\begin{aligned}
&\delta\!\left(P_X^{\ast+}-\sum_j p_j^{\ast+}\right)
\prod_j\frac{dp_j^{\ast+}\,d^2\mathbf p_{jT}^{\ast}}{2(2\pi)^3 p_j^{\ast+}}\\
&\quad=\frac1{P_X^{\ast+}}\,\delta\!\left(1-\sum_j x_j\right)
\prod_j\frac{dx_j\,d^2\mathbf p_{jT}^{\ast}}{2(2\pi)^3 x_j}.
\end{aligned}
$$

右边除首因子外的测度与 $\mathbf k^{\ast}$ 无关。$0<z<1$ 排除真空扇区；不含零模或额外约束时，单旁观者有 $x_1=1$，只余二维横向积分（见[例 H](examples.md#h)）。多旁观者在开单纯形上取 $x_j\ge1/m$ 并限制横动量到有限球，令 $m$ 和球半径逐次增大即可可数覆盖。计入全同旁观者的对称因子并对可数扇区求和，得到正的 $\sigma$ 有限测度；交换复振幅积分仍须另验主稿 M 的绝对可积条件。

比较不同动量时固定这些标签，不能用任意随动量变的旁观者酉变换重新对齐振幅。下文直接在质心系规定割量；若从另一系变换过来，须另要求调节与匹配保持纵向 boost 协变，或计入相应转换。不能只变相空间而不变好分量或场强的矩阵元。

把 $\widetilde C_i(z,\mathbf0)/(P_X^{\ast+})_0$ 放进 $\sum_X$ 的测度。按[原稿式 (1.15)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L167-L180)，剩余的**平方**权重是

$$
\frac{\widetilde C_i(z,\mathbf k^{\ast})/P_X^{\ast+}}{\widetilde C_i(z,\mathbf0)/(P_X^{\ast+})_0}
=\frac{M_1 M_2}{E_1^{\ast} E_2^{\ast}}
\begin{cases}1,& i=q,\bar q,\\(M_1+M_2)/M_h,&i=g.\end{cases}
$$

下文用 $w(u)$ 表示这个纯运动学比值的正平方根，$u=M_h-M_1-M_2$ 是能量增量，$w(0)=1$。这里只用 $u$ 作实变量，不是 L2 的卷积变量。由 $E_1^{\ast}-M_1=u(2M_2+u)/(2M_h)$ 和交换指标后的式子，正质量下有

$$
w(u)=1-\frac{M_1^2+M_2^2+\mathbf1_{i=g}M_1M_2}{2M_1M_2(M_1+M_2)}u+O(u^2).
$$

全文用 $\mathcal M$ 表示未加权的矩阵元，$A_X=w(u)\mathcal M_{X,\alpha}^{(i)}$ 表示加权振幅（省略分量指标）。于是 $\widetilde D_1^{h_1h_2/i}=\|A\|_X^2$。第二节在构造 $f$ 时已乘 $w$，在出态端不再乘一次。其他权重或移动截断须另计；换元本身还没有给出源。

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

在 ${}_{\mathrm{out}}\langle X|\cdots\bar{\mathcal O}^{(i)}_\alpha(0)|0\rangle$ 中依次插入这两条腿，取动量 $\mathbf q,-\mathbf q$，乘第一节的 $w(u)$，对 $\mathbf q$ 作逆傅里叶变换，即为 $f(t;u)$。用独立时间求导再取等时。单粒子正能模给 $2\omega_a e^{-\mathrm i(\omega_a-M_a)t}$，符合协变态归一化。先用波包、平滑调节及必要的谱滤波定义乘积；若滤波随时间变，其导数也计入。这里 $t$ 是两条腿共同的提取时刻，不是 $\Delta t^{\ast}$。

选定自伴、短程两体比较动力学 $H_{\mathrm{eff}}=H_0+V_{12}$。这里保留式 (2.14) 动能的完整色散 $H_0(\mathbf q)=\omega_1(\mathbf q)+\omega_2(\mathbf q)-M_1-M_2$，以便与精确在壳能量一致。若改用原稿最低阶非相对论模型，须在该模型中统一用 $E^{\ast}=k^{\ast2}/(2\mu_{12})$ 和相应传播子，不能只在无限时间相位里换色散。

$$
j(t;u)=(\partial_t+\mathrm i H_{\mathrm{eff}})f(t;u).
$$

这给出了**独立的插入算符**：$\partial_t+\mathrm i H_0$ 对乘积按两条腿分配，每次把一条提取式换为 $\mathrm i e^{\mathrm iM_a t}(\partial_t^2+\omega_a^2)\Phi_a$，再加 $\mathrm i V_{12} f$。这由乘积求导直接得到。若选时序格林函数定义，则还要保留接触项。选势固定后，这些量可在不使用目标在壳振幅的情况下定义。不能假定它们小；特别是 $\bar{\mathcal O}$ 内有未来指向的链，有限提取时刻不表示链已终止。

**判据。** 令 $Y=L^2_X(L^1(d^3\mathbf r^{\ast}))$，即先取空间绝对积分，再取第一节的正权范数。设：

- **出态识别。** 对每个独立的 $u$，$e^{\mathrm iH_0 t} f(t;u)$ 在波包下的弱极限给出上述两腿的**加权**出态矩阵元。先让 $\mathbf q,u$ 独立，再施加切口 $\mathbf q=\mathbf k^{\ast}$、$u=M_h-M_1-M_2$。要求切口按连续代表取值，或证明相应的波包极限。仅有几乎处处的等式不能限制到这张曲面上。
- **动力学。** 原稿式 (2.13) 的 $\Omega_{(-)}=\lim_{T\to\infty} e^{\mathrm i H_{\mathrm{eff}}T}e^{-\mathrm i H_0T}$ 在波包上强存在，有单位入射振幅的广义本征波 $\Psi_{\mathbf k^{\ast}}^{(-)}$。$f$ 在 $L^2_X(L^2_{\mathbf r^{\ast}})$ 中满足上述受驱方程的积分形式。$f(0;u)$ 属于该空间与 $Y$ 的交，$j$ 在两种范数下均对 $t\ge0$ 绝对可积。各量联合可测。
- **取值与变化。** 对非零动量，波对动量连续（几乎所有空间点），空间上确界在避开零点的每个紧动量集上一致有界；$f(0;u),j(\cdot;u)$ 在 $Y,L^1_t Y$ 中随 $u$ 连续。为给出量化界，设下式左端不超过 $Lu$，其中 $L$ 由场矩阵元估计；若只知连续，可保留左端本身。

$$
\|f(0;u)-f(0;0)\|_Y+\int_0^\infty\!dt\,\|j(t;u)-j(t;0)\|_Y\le Lu.
$$

**证明。** 对 $e^{\mathrm iH_{\mathrm{eff}}t}f(t;u)$ 积分，得到

$$
e^{\mathrm i H_{\mathrm{eff}}T}f(T;u)=f(0;u)+\int_0^Tdt\,e^{\mathrm i H_{\mathrm{eff}}t}j(t;u).
$$

**从波包到切口。** 固定 $u$，先不令它等于自由能。两体比较动力学对 $X$ 平凡作用。取旁观者测试向量 $\xi\in L^2_X$，动量波包 $\phi$ 光滑且支撑在避开零点的紧集 $K$ 上。记 $\Omega_T=e^{\mathrm iH_{\mathrm{eff}}T}e^{-\mathrm iH_0T}$。将上式与 $\xi\otimes\Omega_T\phi$ 配对，左端的公共酉演化消去，给出加权出态的弱极限；右端因 $j$ 在平方可积空间中时间绝对可积而强收敛。由 $\Omega_T\to\Omega_{(-)}$ 及交织关系 $e^{-\mathrm i H_{\mathrm{eff}}t}\Omega_{(-)}=\Omega_{(-)}e^{-\mathrm i H_0t}$，按 $d^3\mathbf q/(2\pi)^3$ 展开广义本征波，出态的波包配对等于下列函数的波包配对：

$$
R_X(\mathbf q;u)=\left\langle\Psi_{\mathbf q}^{(-)}\left|f_X(0;u)+\int_0^\infty dt\,e^{\mathrm i H_0(\mathbf q)t}j_X(t;u)\right.\right\rangle .
$$

设 $M_K=\sup_{\mathbf q\in K}\|\Psi_{\mathbf q}^{(-)}\|_\infty$。对空间、时间、动量和旁观者标签的绝对积分，由柯西–施瓦茨不等式可用

$$
\frac{M_K}{(2\pi)^3}\|\phi\|_{L^1(d^3\mathbf q)}\|\xi\|_2
\left(\|f(0;u)\|_Y+\int_0^\infty\|j(t;u)\|_Y\,dt\right)
$$

控制，故允许上述换序。对每个固定 $u$，先在空间和时间上用控制收敛，再用 $M_K\int d^3r^{\ast}(|f_X(0;u)|+\int dt\,|j_X(t;u)|)\in L^2_X$ 控制旁观者范数，得到 $R(\cdot;u)$ 在非零动量处的 $L^2_X$ 连续性。波包等式确定这个连续代表；**只有此时**才按出态识别假设令 $\mathbf q=\mathbf k^{\ast}$、$H_0(\mathbf k^{\ast})=u$，得

$$
A_X(\mathbf k^{\ast})
=\left\langle\Psi_{\mathbf k^{\ast}}^{(-)}\left|\,f(0;u)+\int_0^\infty dt\,e^{\mathrm iut}j(t;u)\right.\right\rangle .
$$

尖括号只积相对坐标。上式先对 $k^{\ast}>0$ 成立；延伸到零点需另验连续性和局部一致控制。即使没有这一步，也可独立计算阈值向量

$$
f(0;0)+\int_0^\infty dt\,j(t;0).
$$

它不依赖外部 $\mathbf k^{\ast}$，且属于 $Y$，在波有界的窗口满足修订稿式 (3) 后的可积条件。**它是否恰为原稿式 (2.26) 的 $\Gamma^{\mathrm{ET}}$ 是另一个问题。** 若坚持指定的生产算符，另要求该轮廓属于 $Y$，并保留下面第一项。由 $|e^{\mathrm iut}-1|\le\min(2,ut)$ 和三角不等式，得到

$$
\begin{aligned}
\|\text{振幅余项}\|&\le\|\Psi_{\mathbf k^{\ast}}^{(-)}\|_\infty\Bigg[
\left\| f(0;0)+\int_0^\infty dt\,j(t;0)-\Gamma_{X,\alpha}^{\mathrm{ET}}\right\|_Y\\
&\qquad+Lu+\int_0^\infty dt\,\min(2,ut)\,\|j(t;0)\|_Y\Bigg],\\
0\le u&=\sum_{a=1}^2\frac{k^{\ast2}}{E_a^{\ast}+M_a}\le\frac{k^{\ast2}}{2\mu_{12}}.
\end{aligned}
$$

右端只需**独立计算的生产矩阵元、波和阈值匹配**，不含待估的物理振幅之差。若用阈值向量本身作匹配处方，第一项为零，但它可能含旁观者作用、依赖 $V_{12}$，不能据此宣称得到了原稿的短程两粒子不可约（2PI）算符。若波在原点奇异，可在所有 $Y$ 范数中加入同一空间权 $\ge1$，将波的上界换成除以该权后的上界，另验可积性。

**只计算到有限时间也能用。** 若只得到 $0\le t\le T$ 的场数据，可把方括号中第一项的积分截到 $T$，把其余两项改成初值变化和驱动变化在 $[0,T]$ 的界、同区间的相位误差，最后只加 $\int_T^\infty\|j(t;u)\|_Ydt$。这是把精确振幅在 $T$ 处分开后再作比较，尾部不需要再加一次阈值贡献。尾界仍须另证。这样不必先知道完整的在壳解。

**同一出态不决定阈值向量。** 例如把 $f$ 改成 $f+\chi(t)h$，$\chi$ 光滑且紧支撑在正时间，$h,H_{\mathrm{eff}}h$ 属于两种空间。出态不变，因为带相位配对多出的是 $\partial_t[e^{\mathrm iut}\chi(t)\langle\Psi_{\mathbf k^{\ast}}^{(-)}|h\rangle]$ 的积分。阈值向量却多出 $\mathrm i H_{\mathrm{eff}}h\int\chi(t)dt$。因此第三节的注入模型与这里的场提取方案不能凭相同出态等同。若场谱分析能独立分出在自由绘景下仅弱趋零的部分，也可先扣除它，再对剩余向量用判据；此时初值、驱动和阈值比较项须一起重算。

**误差阶数。** 第一项为零时，波界一致有界、$L$ 有界、$\int t\|j(t;0)\|_Ydt$ 一致有限，才由此得到二阶绝对振幅界。若沿 $k^{\ast}a_0=c\ne0$ 波界增长为 $O(1/k^{\ast})$，其余条件一致，也只保证一阶。甚至只要有共同包络 $\|j(t;0)\|_Y\le h(t)$ 且 $\int(1+\sqrt{\Lambda_M t})h(t)dt<\infty$，就可用 $\min(2,ut)/k^{\ast}\le\sqrt{t/\mu_{12}}$ 和支配收敛得到 $o(1)$。这些都是振幅界，不能跳过 [L1 的干涉项](README.md#l1)。

**非弹性谱不必在实时间指数衰减。** 上面绝对可积的判据还可放宽。允许 $j$ 除可积部分外另含 $\int e^{-\mathrm i\lambda t}\,d\sigma_u(\lambda)$，其中谱测度在 $Y$ 和平方可积空间中总变差有限，支撑在 $|\lambda|\ge\Delta>0$，取 $0\le u<\Delta/2$。另要求 $f(T;u)$ 在平方可积空间一致有界且原来的弱出态识别成立。$\Delta$ 是**这个驱动项**的频率间隔，不能用真空质量隙或两体非弹性阈值直接代替。

证明时先以固定的 $\Omega_{(-)}$ 代替随 $T$ 的波算符：对任一测试波包，差值由波算符的强收敛和 $f(T;u)$ 的一致界控制。再将有限时间恒等式乘 $\varepsilon e^{-\varepsilon T}$ 对 $T\ge0$ 平均，$\varepsilon\downarrow0$ 时保留原弱极限。先固定谱测度的参数 $u$，选支撑在 $0<u'=H_0(\mathbf q)<\Delta/2$ 内的紧支集波包。对 $\varepsilon>0$，有限总变差与指数阻尼允许交换积分，每个频率的乘子是 $1/[\varepsilon+\mathrm i(\lambda-u')]$。由 $|\lambda-u'|\ge\Delta/2$ 和局部波界可在波包内取极限。取连续代表后才令 $u'=u$。因此只需在阈值向量中加入 $-\mathrm i\int d\sigma_0(\lambda)/\lambda$，并在上界的方括号中另加

$$
\frac{2}{\Delta}\|\sigma_u-\sigma_0\|_{\mathrm{TV},Y}
+\frac{2u}{\Delta^2}\|\sigma_0\|_{\mathrm{TV},Y}.
$$

这里 $\mathrm{TV}$ 表示总变差。第二项来自 $|1/(\lambda-u)-1/\lambda|\le2u/\Delta^2$。总变差连续足以使这项上界趋零，并非真实谱余项趋零的必要条件。若总变差随 $u$ 为 Lipschitz 连续，方括号中此项为 $O(u)$，绝对振幅仍须乘波界。谱移到阈值或旁观者导致的无隙部分须另估。

**一个可直接估计旁观者的例子。** 在独立的通道模型中，假设只在初始时刻注入，形成后只多一个强可测、有界自伴相互作用。它可混合共同空间内的 $X$，但作用后的相对坐标支撑在体积 $|B|$ 的区域中。设算符范数不超过可积函数 $v(t)$，则 $j$ 是该作用乘 $-\mathrm i f$。酉演化和空间柯西–施瓦茨给 $\|j(t;u)\|_Y\le |B|^{1/2} v(t)\|f(0;u)\|_{L^2_X(L^2)}$。若 $\Gamma^{\mathrm{ET}}=f(0;0)$，不吸收该作用，直接用 $\int v(t)dt$ 乘上前述因子和波界即可估计它的全部贡献，另计初值变化。此估计包含任意多次交错散射，却**不随小动量自动消失**。真实三体势未必满足这个支撑条件。

## 3

### 哪个模型能直接给出原稿式 (2.26)？

**独立的模型起点。** 在同一方案固定一个双时生产顶点 $\Gamma_{X,\alpha}^{(0)}$，不含随后要演化的末端纯两体梯子。假设两粒子产生前无该对，先产生的一粒在另一粒产生前自由传播，两者齐备后只受 $H_{\mathrm{eff}}$ 作用。允许两次产生相关，无需把顶点写成两个单粒子源之积。这是**瞬时、保粒子数模型**，不是由观测对低于非弹性阈值推得的结论。以下只复用第二节的受驱方程和散射理论，不把注入态认作由 QCD 场提取的态。

在 $\langle\mathbf r^{\ast}|\mathbf q\rangle=e^{\mathrm i\mathbf q\cdot\mathbf r^{\ast}}$ 的归一化下指定注入。采用 $d^3\mathbf q/(2\pi)^3$ 的相对动量积分，并将总三动量投影到零；其他与动量无关的归一化放入顶点。两条外腿从平面波转到协变态给 $2\sqrt{E_1^{\ast}E_2^{\ast}}$。将阈值常数 $2\sqrt{M_1M_2}$ 一次性纳入生产顶点，第一节的 $w(u)$ 还须乘 $\sqrt{E_1^{\ast}E_2^{\ast}/(M_1M_2)}$。把两者乘积记作 $\kappa_i(u)$：夸克和反夸克通道为 1，胶子通道为 $\sqrt{(M_1+M_2)/M_h}$。这是在壳后的标量，不能把依赖内部 $\mathbf q$ 的因子穿过 $V_{12}$。在这个模型中，式 (2.26) 的顶点按此方案理解。

**先看一次发射。** 取 $t_1^{\ast},t_2^{\ast}\ge0$，$t=\max(t_1^{\ast},t_2^{\ast})$，$\Delta t^{\ast}=t_1^{\ast}-t_2^{\ast}$。早发射的粒子（$\Delta t^{\ast}>0$ 时为粒子 2，$\Delta t^{\ast}<0$ 时为粒子 1）在两次发射之间自由传播，在动量表象乘 $e^{-\mathrm i\omega_{\mathrm{first}}(\mathbf q)|\Delta t^{\ast}|}$。晚时刻到探测时刻 $T$ 的演化为 $e^{-\mathrm i(H_{\mathrm{eff}}+M_1+M_2)(T-t)}$。投影到自由出态后，用第二节的波包极限与交织关系（记 $m=M_1+M_2$），

$$
\begin{aligned}
\langle\mathbf k^{\ast}|e^{\mathrm i(H_0+m)T}e^{-\mathrm i(H_{\mathrm{eff}}+m)(T-t)}
&=e^{\mathrm i m t}\langle\mathbf k^{\ast}|\Omega_T^\dagger e^{\mathrm i H_{\mathrm{eff}}t}\\
&\longrightarrow e^{\mathrm i(m+u)t}\langle\Psi_{\mathbf k^{\ast}}^{(-)}|.
\end{aligned}
$$

因而两段演化合起来给

$$
\begin{aligned}
&e^{\mathrm i M_h t-\mathrm i\omega_{\mathrm{first}}(\mathbf q)|\Delta t^{\ast}|}\\
&\quad=e^{\mathrm i(M_1t_1^{\ast}+M_2t_2^{\ast})}\,
e^{\mathrm iut}\,e^{-\mathrm i(\omega_{\mathrm{first}}(\mathbf q)-M_{\mathrm{first}})|\Delta t^{\ast}|}.
\end{aligned}
$$

两种发射顺序都成立。最后一项即式 (2.25) 的 $\mathcal U_{\mathrm{free}}$。把它从共轭波移到顶点上用的是核的**转置**（乘子关于 $\mathbf q$ 偶），不是取厄米共轭。用原稿坐标再看一遍：$M_h T^{\ast}=E_1^{\ast}t_1^{\ast}+E_2^{\ast}t_2^{\ast}$，加上式 (2.23) 的 $(E_{\mathrm{first}}^{\ast}-M_{\mathrm{first}})|\Delta t^{\ast}|$，恰好等于 $M_1t_1^{\ast}+M_2t_2^{\ast}+ut$。**不必分别估计重心漂移和相对时间相位。**

**再叠加发射。** 以下省略时间上的星号。先处理有普通密度的顶点。令 $\Gamma_{\rm reg}(t_1,t_2;u)$ 包含阈值归一化、固定旁观者标签的拉回和总三动量零投影（假设质心空间积分绝对收敛）。后者在改用阈值重心时只平移空间积分变量。剥去 $e^{\mathrm iut}$ 后记

$$
J(t_1,t_2;u)=\kappa_i(u)e^{\mathrm i(M_1t_1+M_2t_2)}
\mathcal U_{\mathrm{free}}(t_1-t_2)\Gamma_{\rm reg}(t_1,t_2;u).
$$

假设 $J$ 在两个发射时间上对 $Y$ 和 $L^2_X(L^2)$ 都绝对可积。按较晚时刻分组，常规部分来自 $t_1>t_2$ 和 $t_2>t_1$。同时发射的奇异部分**不属于二维时间密度**：另以 $J_{=}(t;u)\,dt$ 表示 $t_1=t_2=t>0$ 上含载频和外权的可积注入，原点脉冲记作 $J_{00}(u)$。两者均无早粒子传播。对这三类输入有

$$
f(0;u)=J_{00}(u),\qquad
j(t;u)=\int_0^t ds\,[J(t,s;u)+J(s,t;u)]+J_{=}(t;u),\quad t>0.
$$

要求 $J_{=}$ 在上述两种范数中时间绝对可积、$J_{00}$ 属于两空间的交，并对总初值和驱动项另验第二节所用的变化条件。在 $u=0$，常规部分由 Fubini 换序，取 $T_0^{\ast}=(M_1t_1+M_2t_2)/m$ 和 $\Delta t^{\ast}=t_1-t_2$，雅可比绝对值为 1。$\mathcal U_{\rm free}$ 只依赖时间差，可在 $L^2$ 中移出重心时间积分。按[原稿式 (2.22)、(2.26)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L455-L494)记所得常规顶点为 $\widehat\Gamma_{\rm reg}$，则

$$
\begin{aligned}
f(0;0)+\int_0^\infty dt\,j(t;0)
&=\int d(\Delta t^{\ast})\,\mathcal U_{\mathrm{free}}(\Delta t^{\ast})\widehat\Gamma_{\rm reg}(\Delta t^{\ast})\\
&\quad +\int_0^\infty J_{=}(t;0)\,dt+J_{00}(0)
=\Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf r^{\ast}).
\end{aligned}
$$

所以对角线和原点各计一次。第一项的空间 $L^1$ 控制来自传播**后**的假设，不能用 $L^2$ 酉性代替。即使两粒同时产生，若共同发射时刻不固定，仍要控制 $e^{\mathrm iut}$；见[反例 G](examples.md#g)。

**外权的阶数不是振幅的阶数。** 设除外权外，生产输入及旁观者拉回不随 $u$ 变化，且注入限于 $0\le t\le\tau_s$。这时 $f(0;u)=\kappa_i(u)f(0;0)$、$j(t;u)=\kappa_i(u)j(t;0)$。记 $a_X=\langle\Psi_{\mathbf k^{\ast}}^{(-)}|\Gamma_{X,\alpha}^{\mathrm{ET}}\rangle$，则

$$
\begin{aligned}
A_X-a_X&=(\kappa_i-1)a_X+\kappa_i\int_0^{\tau_s}(e^{\mathrm iut}-1)\langle\Psi_{\mathbf k^{\ast}}^{(-)}|j_X(t;0)\rangle\,dt,\\
\|A-a\|_X&\le (1-\kappa_i)\|a\|_X+\kappa_i\|\Psi_{\mathbf k^{\ast}}^{(-)}\|_\infty
\frac{k^{\ast2}}{2\mu_{12}}\int_0^{\tau_s}t\,\|j(t;0)\|_Y\,dt .
\end{aligned}
$$

这给出式 (3) 的模型判据，不需要假设式 (4) 的极点投影。对胶子，$1-\kappa_g=u/(M_h+\sqrt{mM_h})\le k^{\ast2}/(4\mu_{12}m)$。只有在相应配对和时间积分受一致控制时，才能由此推出二阶**绝对**振幅界；一致波界加有限的源范数与时间矩是一组充分条件。

仅在原点注入时，夸克和反夸克的余项严格为零，胶子则有 $A=\kappa_g a$。等质量下令 $x=k^{\ast}/M$，则 $\kappa_g=(1+x^2)^{-1/4}$。若阈值共振使 $x\|a\|_X\to C>0$，则 $\|A-a\|_X\sim Cx/4$，而 $\|A\|_X^2-\|a\|_X^2\to-C^2/2$。这说明相对二阶的外权变化可以留下有限的产额差，并不预设真实碎裂道存在这样的共振。

**怎样不借助未知振幅给波定界？** 只为这一例，在整个模型中采用原稿最低阶非相对论色散 $E^{\ast}=k^{\ast2}/(2\mu_{12})$，固定加权注入。设实局域势支撑在半径 $R$ 的球内，$\mu_{12}R^2\|V_{12}\|_\infty<1$。与[例 F](examples.md#f)一致，取 $G_0^{(-)}=(E^{\ast}-H_0-\mathrm i0)^{-1}$，坐标核为 $-\mu_{12}e^{-\mathrm ik^{\ast}|\mathbf r-\mathbf y|}/(2\pi|\mathbf r-\mathbf y|)$。其模为 $\mu_{12}/(2\pi|\mathbf r-\mathbf y|)$，而球上 $1/|\mathbf r-\mathbf y|$ 的积分在球心最大，等于 $2\pi R^2$（球内为 $2\pi(R^2-|\mathbf r|^2/3)$，球外为 $4\pi R^3/(3|\mathbf r|)$）。故散射方程是收缩映射，波界至多为 $1/(1-\mu_{12}R^2\|V_{12}\|_\infty)$。

在夸克或反夸克通道，取同时发射、但共同发射时刻有指数分布的**振幅**注入 $j(t;0)=e^{-t/\tau_s}\Gamma_{X,\alpha}^{\mathrm{ET}}/\tau_s$，$t\ge0$，无初值，$\tau_s>0$，空间轮廓属于前述两种空间。直接积分给保留振幅乘 $1/(1-\mathrm i E^{\ast}\tau_s)$，从而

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
