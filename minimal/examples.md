# 消融对照与推导细节

[四步短证明](README.md) · [可运行代码](ablate.py) · [原稿](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md) · [修订稿](https://github.com/Guns160/FF-SourceFunction/blob/08c0cd118028bc3e45f84fad41f2450445ab1d69/FINAL_PROOF_MANUSCRIPT.md)

[A 奇部与正性](#a) · [B 相干性与散射](#b) · [C 时间与旁观者](#c) · [D 零基线](#d) · [E 演化混合](#e)

[振幅证明](matching.md)的检验：[F 两个极点](#f) · [G 不一致的时间尾](#g) · [H 固定 z 的旁观者](#h)

B 复算原稿 §3.2 的高斯模型，联合极限按修订稿 §5.1。A、C、D、E 是精简版的对照，不是实验数据。代码中的参数名只用于指定算例。程序输出的差值均为**改动后减改动前**。

## A

### 同一源，为什么误差可以是一阶也可以是二阶？

对应 `L0` 的 `plane`。以高斯参数 $R$ 为长度单位，沿原稿 §2.4 用 $\mathbf{r}$、$\mathbf{s}$ 表示中点和两点之差。取[原稿 §3.2](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L680-L688) 的 $S_R(\mathbf{r})=(4\pi R^2)^{-3/2}\exp[-\mathbf{r}^2/(4R^2)]$，本例令 $R=1$。对固定通道取

$$
\hat{\rho}_{12}^{h_1 h_2/i}(\mathbf{r}^{\ast},\mathbf{r}'^{\ast})=
S_R(\mathbf{r}^{\ast})S_R(\mathbf{r}'^{\ast})\left[1+2r_1^{\ast}r_1^{\prime\ast}+\mathrm{i}(r_1^{\ast}-r_1^{\prime\ast})\right].
$$

下标 1 表示第一坐标。`beta` 是方括号内虚奇项的倍数，依次比较 1（如上）、0（去掉）和 2（加倍）。对任意实数 $\beta$，方括号恒等于 $(1+\mathrm{i}\beta r_1^{\ast})(1-\mathrm{i}\beta r_1^{\prime\ast})+(2-\beta^2)r_1^{\ast}r_1^{\prime\ast}$，对应基底 $(1,r_1^{\ast})$ 上的厄米系数矩阵 $\begin{pmatrix}1&-\mathrm{i}\beta\\ \mathrm{i}\beta&2\end{pmatrix}$（行列式为 $2-\beta^2$）。因 $S_R>0$ 且 $S_R,r_1^{\ast}S_R$ 在 $L^2(\mathbb{R}^3)$ 中线性无关，该核半正定当且仅当 $|\beta|\le\sqrt{2}$；故 $\beta=1,0$ 半正定，而 $\beta=2$ 不再半正定。三种核都厄米，且因奇项在对称高斯权下积分为零，双积分均为 1。

在两个高斯因子的乘积下，$\mathbf{r}$、$\mathbf{s}$ 独立，每个坐标的方差分别为 1 和 4（对应 $\mathbf{r}^{\ast}=\mathbf{r}+\mathbf{s}/2$、$\mathbf{r}^{\prime\ast}=\mathbf{r}-\mathbf{s}/2$）。用 $1+2r_1^{\ast}r_1^{\prime\ast}+\mathrm{i}\beta(r_1^{\ast}-r_1^{\prime\ast})=1+2r_1^2-s_1^2/2+\mathrm{i}\beta s_1$ 对 $\mathbf{s}$ 积分（$\mathbb{E}[s_1^2]=4$，$\mathbb{E}[s_1]=0$），虚奇项消失，三种核都给出

$$
\mathcal{S}_{12}^{h_1 h_2/i}(\mathbf{r})=(2r_1^2-1)\frac{e^{-\mathbf{r}^2/2}}{(2\pi)^{3/2}}.
$$

源在原点附近为负，说明核半正定不保证源处处非负。取自由平面波 $\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}^{\ast})=e^{\mathrm{i}\mathbf{k}^{\ast}\cdot\mathbf{r}^{\ast}}$，则 $C_{\mathrm{KP}}=1$。在双点配对 $\iint\Psi_{\mathbf{k}^{\ast}}^{(-)\ast}(\mathbf{r}^{\ast})\hat{\rho}(\mathbf{r}^{\ast},\mathbf{r}^{\prime\ast})\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}^{\prime\ast})\,d^3\mathbf{r}^{\ast}d^3\mathbf{r}^{\prime\ast}$ 中，按共轭波采用的傅里叶变换 $\int d^3\mathbf{r}^{\ast}\,e^{-\mathrm{i}\mathbf{k}^{\ast}\cdot\mathbf{r}^{\ast}}(\cdot)$ 计算，$S_R$ 和 $r_1^{\ast}S_R$ 的变换值分别为 $e^{-\mathbf{k}^{\ast 2}}$ 和 $-2\mathrm{i}k_1^{\ast}e^{-\mathbf{k}^{\ast 2}}$（此符号约定确定下方一阶项 $+4k_1^{\ast}$ 的正负）。代入双点配对，原例（$\beta=1$）和去奇部（$\beta=0$）的结果分别为

$$
\begin{aligned}
\text{保留奇部：}\quad C_{\mathrm{exact}}&=e^{-2\mathbf{k}^{\ast 2}}\bigl[1+8(k_1^{\ast})^2+4k_1^{\ast}\bigr],\\
\text{去掉奇部：}\quad C_{\mathrm{exact}}&=e^{-2\mathbf{k}^{\ast 2}}\bigl[1+8(k_1^{\ast})^2\bigr].
\end{aligned}
$$

- **只去奇部。** 沿第一轴（$k_2^{\ast}=k_3^{\ast}=0$）取 $k_1^{\ast}=0.01$，$C_{\mathrm{exact}}-C_{\mathrm{KP}}$ 从 $0.04059186$ 变成 $0.00059986$。沿第一轴展开的首项分别为 $4k_1^{\ast}$ 和 $6(k_1^{\ast})^2$，其中一阶项恰与 [L0](README.md#l0) 的 $\int d^3\mathbf{r}\sum_a K^a S_a^{(1)}=4\beta k_1^{\ast}$ 一致（此处 $K^a=k_a^{\ast}$，$S_1^{(1)}(\mathbf{r})=-\mathrm{i}(\mathrm{i}\beta)\mathbb{E}[s_1^2]\,e^{-\mathbf{r}^2/2}/(2\pi)^{3/2}=4\beta\,e^{-\mathbf{r}^2/2}/(2\pi)^{3/2}$）。对每个固定核，绝对二阶矩 $\iint d^3\mathbf{r}\,d^3\mathbf{s}\,|\mathbf{s}|^2|\hat{\rho}_{12}^{h_1 h_2/i}|$ 均有限且与动量无关，但 $\beta=1$ 时核关于 $\mathbf{s}$ 非偶、一阶奇部不抵消，故修订稿式 (10) 不适用。因此仅凭厄米性不能保证二阶界。
- **只转探针。** 保留奇部，改沿第二轴，$k_1^{\ast}=0$。误差为 $e^{-2\mathbf{k}^{\ast 2}}-1$。核仍非偶，但 $K^1=k_1^{\ast}=0$，一阶项因探针与奇部方向正交而消失。
- **只加倍奇部。** 固定 $k_1^{\ast}=-1/2$、其余分量为零，$C_{\mathrm{exact}}$ 从 $e^{-1/2}$ 变成 $-e^{-1/2}$。L0 的三角不等式仍成立（不依赖半正定性），但加倍后的核行列式 $2-\beta^2=-2<0$、不再半正定，负配对不能解释成振幅范数平方。

## B

### 固定小相干比不是动量误差率

对应 `L0` 的 `threshold`。改用[原稿式 (3.5)–(3.6b)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L680-L704) 的高斯族。$R_s=\sqrt{2}\,R$，$\ell_c=1/\Lambda_q$，$\eta=\ell_c/(2R_s)\in(0,1]$。两个位置按原稿 §3.2 记作 $\mathbf{r}',\mathbf{r}''$：

$$
\hat{\rho}_\eta(\mathbf{r}',\mathbf{r}'')=
S_R\!\left(\frac{\mathbf{r}'+\mathbf{r}''}{2}\right)
\left(\frac{\Lambda_q^2}{2\pi}\right)^{3/2}
\exp\!\left[-\frac{\Lambda_q^2}{2}(\mathbf{r}'-\mathbf{r}'')^2\right].
$$

$I_0(\eta)$ 是原稿式 (3.5) 中未归一化指数因子的双积分，尖括号表示按 $\hat{\rho}_\eta$ 取平均。两端对应坐标的相关系数为 $\rho_c=(1-\eta^2)/(1+\eta^2)\in[0,1)$。在零力程弹性模型的阈值，取固定有限非零实散射长度 $a_0$（对应 $f(k^{\ast})=(-1/a_0-\mathrm{i}k^{\ast})^{-1}$），$\Psi_{\mathbf{0}}^{(-)}(\mathbf{r}^{\ast})=1+f_0/r^{\ast}$，$f_0=f_0(0)=-a_0$。展开双点乘积得（$\eta=1$ 取连续极限）

$$
\begin{aligned}
C_\eta^{\mathrm{exact}}(0)&=1+2f_0\frac{I_1(\eta)}{I_0(\eta)}+f_0^2\frac{I_2(\eta)}{I_0(\eta)},\\
\frac{I_1(\eta)}{I_0(\eta)}&=\left\langle\frac1{r'}\right\rangle=\frac{1}{R_s}\sqrt{\frac{2}{\pi(1+\eta^2)}},\\
\frac{I_2(\eta)}{I_0(\eta)}&=\left\langle\frac1{r'r''}\right\rangle=\frac{2\arcsin\rho_c}{\pi R_s^2(1-\eta^2)}.
\end{aligned}
$$

**复算二次项。** 每个端点的单坐标标准差为 $\sigma=R_s\sqrt{1+\eta^2}$。对两个半径都用 $1/r'=\sqrt{2/\pi}\,\sigma^{-1}\int_0^\infty e^{-r'^2t^2/(2\sigma^2)}dt$，无量纲化后因被积函数非负，由 Tonelli 定理交换期望与 $(t,y)$ 积分。每对标准化坐标具有协方差矩阵 $\Sigma=\begin{pmatrix}1&\rho_c\\ \rho_c&1\end{pmatrix}$，其高斯积分给出 $[\det(I+\Sigma\,\mathrm{diag}(t^2,y^2))]^{-1/2}=[1+t^2+y^2+(1-\rho_c^2)t^2y^2]^{-1/2}$；三对独立坐标相乘得

$$
\begin{aligned}
R_s^2\frac{I_2(\eta)}{I_0(\eta)}
&=\frac{2}{\pi(1+\eta^2)}\int_0^\infty\!\int_0^\infty
\frac{dt\,dy}{[1+t^2+y^2+(1-\rho_c^2)t^2y^2]^{3/2}}\\
&=\frac{2}{\pi(1+\eta^2)}\int_0^1\frac{dx}{\sqrt{1-\rho_c^2 x^2}}.
\end{aligned}
$$

先积 $y$，再令 $t=x/\sqrt{1-x^2}$。最后一个积分为 $\arcsin(\rho_c)/\rho_c$，$\rho_c=0$ 时取 1。因此 $\eta=1$ 时 $I_2/I_0=1/(\pi R_s^2)$。代码用 $\arcsin\rho_c=2\arctan[(1-\eta)/(1+\eta)]$ 的等价形式并单独处理端点。

**只去相干性。** $\eta=0$ 指对角极限。保持源 $S_R$ 和 $f_0/R_s=1$，$\eta=0.01\to0$ 给出 $3.58305610\to3.59576912$。由于 $R_s I_1(\eta)/I_0(\eta)=\sqrt{2/\pi}\,[1-\eta^2/2+\mathcal{O}(\eta^4)]$，线性项完全来自 $I_2/I_0$；由原稿式 (3.6a,b)，固定 $f_0/R_s\ne0$ 且 $\eta\downarrow0$ 时（余项常数依赖 $f_0/R_s$），

$$
C_\eta^{\mathrm{exact}}(0)-C_{\mathrm{KP}}(\mathbf{0})
=-\frac{4}{\pi}\frac{f_0^2}{R_s^2}\eta+\mathcal{O}(\eta^2).
$$

固定非零散射长度时，对所有 $k^{\ast}\ge0$ 有 $|f(k^{\ast})|=(a_0^{-2}+k^{\ast 2})^{-1/2}\le|a_0|$，故 $|\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}^{\ast})|\le1+|a_0|/r^{\ast}$；控制函数 $(1+|a_0|/r')(1+|a_0|/r'')$ 在任意固定 $\eta\in(0,1]$ 的 $\hat{\rho}_\eta$ 下可积（对角极限 $\eta=0$ 下 $(1+|a_0|/r)^2$ 在 $S_R$ 下可积，因三维高斯满足 $\mathbb{E}[1/r^2]<\infty$）。由控制收敛定理，两项在阈值均连续。对充分小但固定的正 $\eta$，偏差不会随动量消失，哪怕散射很弱。

**只去末态相互作用。** 固定两个 KP 源的 $R_s$ 为 1 和 2（同一长度单位）。$f_0=1$ 时两者的阈值差为 $\sqrt{2/\pi}+3/4$；关掉散射后为 0。自由、可区分粒子的波函数模平方为 1，所有单位积分的 KP 源给出同样结果。这并不说明打开散射就能唯一反演。

**调谐极限不同。** 固定 $R_s>0$ 和非零实数 $c=k^{\ast}a_0$，令 $u=k^{\ast}R_s\downarrow0$，并取 $0<\eta=\eta(u)\le1$ 且 $\eta(u)\downarrow0$。此时每个 $k^{\ast}>0$ 处 $a_0=c/k^{\ast}$ 不再固定，必须使用完整有限动量波 $\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}^{\ast})=e^{\mathrm{i}\mathbf{k}^{\ast}\cdot\mathbf{r}^{\ast}}+f(k^{\ast})^{\ast}e^{-\mathrm{i}k^{\ast}r^{\ast}}/r^{\ast}$（$k^{\ast}|f(k^{\ast})|=|c|/\sqrt{1+c^2}$），不能把上面的阈值展开直接代入。由[修订稿 §5.1](https://github.com/Guns160/FF-SourceFunction/blob/08c0cd118028bc3e45f84fad41f2450445ab1d69/FINAL_PROOF_MANUSCRIPT.md#L185-L199) 的一致估计（固定 $c$ 时余项常数在 $0<u,\eta\le1$ 上一致），

$$
u^2\bigl[C_\eta^{\mathrm{exact}}(k^{\ast})-C_{\mathrm{KP}}(\mathbf{k}^{\ast})\bigr]
=-\frac{4}{\pi}\frac{c^2}{1+c^2}\eta
+\mathcal{O}\!\left(\eta^2+u^2\eta\right).
$$

仅对这个调谐族与**单独的对角误差**（不含匹配余项），对任意正目标 $T(u)\to0$，该误差为 $\mathcal{O}(T(u))$ 当且仅当 $\eta(u)=\mathcal{O}(u^2 T(u))$；特别地，它趋于零当且仅当 $\eta(u)=o(u^2)$。若改把 $\eta\in(0,1]$ 固定为正数，则修订稿式 (12) 给出 $u^2[C_\eta^{\mathrm{exact}}(k^{\ast})-C_{\mathrm{KP}}(\mathbf{k}^{\ast})]\to\frac{c^2}{1+c^2}[B_G(\eta)-1]<0$，其中 $B_G(\eta)=R_s^2 I_2(\eta)/I_0(\eta)$（因 $\arctan\eta$ 在 $(0,1)$ 上严格凹，$\frac{4}{\pi}\arctan\eta>\eta>\eta^2$，且 $B_G(1)=1/\pi<1$），未缩放误差按 $u^{-2}$ 发散。`threshold` 不计算此极限；有限动量积分见 [JointLimit.wl](https://github.com/Guns160/FF-SourceFunction/blob/08c0cd118028bc3e45f84fad41f2450445ab1d69/JointLimit.wl)。

## C

### 时间与旁观者的影响能直接相加吗？

对应 `L1` 的 `intensity`。固定同一个末态，令保留振幅为 1。取两条等权发射路径，自由传播已吸收到等时生产振幅中，只在第二条上加入[原稿式 (2.23)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L466-L473) 的第二个相位因子，记相位角 $\theta=(E_{\mathrm{first}}^{\ast}-M_{\mathrm{first}})|\Delta t^{\ast}|\in\mathbb{R}$。此例的旁观者余项只取[原稿式 (2.9)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L336-L340) 的三体振幅修正 $b=\delta\mathcal{M}_{X,\alpha}^{(3\text{-body})}$，数值设为 0 或 $1/4$。产额为

$$
\left|\frac{1+e^{\mathrm{i}\theta}}{2}
+\delta\mathcal{M}_{X,\alpha}^{(3\text{-body})}\right|^2.
$$

改写为 $|1+\delta_t+b|^2$（其中 $\delta_t=(e^{\mathrm{i}\theta}-1)/2$），由 $|e^{\mathrm{i}\theta}-1|=2|\sin(\theta/2)|\le|\theta|$ 和三角不等式得 $|\delta_t+b|\le|\theta|/2+|b|=:\delta$，再按修订稿式 (6) 得 $|\text{产额}-1|\le2\delta+\delta^2$。这里没有把三体修正当作一般匹配的全部误差。

| 相位角 | 无三体修正 | 三体振幅修正为 $1/4$ |
|---|---:|---:|
| $0$ | $1$ | $25/16$ |
| $\pi/2$ | $1/2$ | $13/16$ |

同行或同列比较才是单项消融。在 $\theta=\pi/2,b=1/4$ 处，两次差分 $13/16-25/16-1/2+1=2\operatorname{Re}(\delta_t^{\ast}b)=2(-1/2)(1/4)=-1/4$ 正是同时开启两项扰动与单独效应之和间的干涉交叉项。这里改变的是两条路径之间的相对相位，而非同时乘在总振幅上的整体相位（后者在取模平方时抵消）。若余项属于正交末态，就应加概率而非振幅。真实的时间投影和旁观者误差仍需独立估计。

## D

### 基线用在哪里？

对应 `two_sites` 与 `L2`。取单个末态的秩一核 $\mathcal{F}_i$，将两点的积分权重吸收到等时生产振幅 $g=(g_1,g_2)$ 中，于是 $\mathcal{F}_i(\mathbf{r}^{\ast},\mathbf{r}'^{\ast})=g_1 g_2^{\ast}$。用原稿 §2.4 的两端 $\mathbf{r}^{\ast},\mathbf{r}'^{\ast}$ 和中点 $\mathbf{r}=(\mathbf{r}^{\ast}+\mathbf{r}'^{\ast})/2$。在离散两点 KP 约化中，两个对角元位于 $(\mathbf{r}^{\ast},\mathbf{r}^{\ast})$ 和 $(\mathbf{r}'^{\ast},\mathbf{r}'^{\ast})$ 上、波权不变，两个互为共轭的非对角元共享中点 $\mathbf{r}$ 并合为 $2\operatorname{Re}[\mathcal{F}_i(\mathbf{r}^{\ast},\mathbf{r}'^{\ast})]|\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r})|^2$。未归一化的双点主项减去 $\mathcal{K}[F_i]$ 等于

$$
2\operatorname{Re}\!\left\{\mathcal{F}_i(\mathbf{r}^{\ast},\mathbf{r}'^{\ast})
\left[\Psi_{\mathbf{k}^{\ast}}^{(-)\ast}(\mathbf{r}^{\ast})\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}'^{\ast})
-|\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r})|^2\right]\right\}.
$$

将实部改为模即得 L0 的上界。`L2` 固定两端波值 $(\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}^{\ast}),\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}'^{\ast}))=(1,-1)$（故 $\Psi_{\mathbf{k}^{\ast}}^{(-)\ast}(\mathbf{r}^{\ast})\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r}'^{\ast})=-1$）。第一通道的等时生产振幅为 $(1,-1)$，基线为 $|1+(-1)|^2=0$，双点主项为 $|1\cdot 1+(-1)\cdot(-1)|^2=4$，KP 主项为 $2-2|\Psi_{\mathbf{k}^{\ast}}^{(-)}(\mathbf{r})|^2$。删掉第一通道则不管中点波值如何，贡献都为 0。

第二通道的等时生产振幅为 $(1,0)$，没有非对角项。保留振幅余项 $1/4$ 和硬过程余项 $1/8$，第二通道与硬过程余项共给 $(1+1/4)^2+1/8=27/16$。总基线 $D=1$。每一行从同一个完整值出发，分别做两种操作，不重新拟合余项。

| 中点波函数值 | 完整比值 $C$ | 只换 KP | 只删第一通道 | KP 减删通道 |
|---|---:|---:|---:|---:|
| $\mathrm{i}$（原平面波） | $91/16$ | $27/16$ | $27/16$ | $0$ |
| $\mathrm{i}/2$（非恒模探针） | $91/16$ | $51/16$ | $27/16$ | $3/2$ |

原例重合是因为中点波函数的模为 1，不是因为第一通道的基线为零。第二行只改中点模，作为离散核的回归对照，不假定它仍是自由平面波。若把 KP 错写成跳过零基线通道，第一行会通过，第二行会失败。

- **换方案。** 若等时生产振幅与散射波同时作酉变换且可移伴随，未归一化配对不变。常数探针不动时，$\widetilde{D}_{1,(0)}^{h_1 h_2/i}$ 可变：另取二分量振幅 $g=(1,1)$ 并施加酉变换 $U=\mathrm{diag}(1,-1)$（将第二分量反号，对应 [ThresholdAudit.lean](../ThresholdAudit.lean) 的离散例），基线从 4 变为 0。固定参考探针 $(1,1)$ 时，该通道不再满足修订稿式 (6)–(7) 的归一化写法。
- **小分母。** 仅 $D\ne0$ 不给一致误差界。分子有界且 $|D|$ 有正下界是充分条件；若分子同步趋零也可能有界。对于加号分布，例如按标准定义 $\int_0^1 f(x)(1-x)_+^{-1}dx=\int_0^1 [f(x)-f(1)](1-x)^{-1}dx$ 在 $z_h\in(0,1)$ 处作用于 $E_i$，有 $\int_{z_h}^1 \frac{du}{u}\frac{E_i(u)}{(1-z_h/u)_+}=\int_{z_h}^1 \frac{dx}{x}\frac{E_i(z_h/x)-xE_i(z_h)}{1-x}+E_i(z_h)\ln(1-z_h)$；卷积误差依赖 $E_i$ 在端点 $u=z_h$ 附近的差值正则性（以及 $|E_i(z_h)|$ 与远离 $z_h=1$ 的条件），不能只看点态误差大小。

## E

### 形状不变，能证明演化闭合吗？

对应 `L3` 的 `slopes`。把投影后的空间分布离散成两格（以两格之和模拟 $\int d^3\mathbf{r}^{\ast}$），以普通乘法模拟卷积。两个通道的硬系数为 $(H_1,H_2)=(1,2)$，投影为 $F_1=(1,1)$、$F_2=(1,2)$。按原稿 §5.1，$N=H_1F_1+H_2F_2=(3,5)$，$D=3+5=8$，$S_{12}=N/D=(3/8,5/8)$。

令 $P_{21}^{(T)}=1$、$P_{12}^{(T)}=2$，对角元为 0（$P_{ji}^{(T)}$ 按子部分子 $j$ 由母部分子 $i$ 产生约定）。这只是乘积法则的例子，不是实际劈裂函数。只比较同一初值处对 $\ln\mu^2$ 的导数。按 L3，基准导数分别是 $dF_1/d\ln\mu^2=P_{21}^{(T)}F_2=F_2$、$dF_2/d\ln\mu^2=P_{12}^{(T)}F_1=2F_1$ 以及 $(dH_1/d\ln\mu^2,dH_2/d\ln\mu^2)=(-H_2P_{12}^{(T)},-H_1P_{21}^{(T)})=(-4,-1)$。

| 相对于基准只改一处 | $dN/d\ln\mu^2$ | $dD/d\ln\mu^2$ | 首格 $dS_{12}/d\ln\mu^2$ |
|---|---|---:|---:|
| 不改 | $(0,0)$ | 0 | 0 |
| $dF_1/d\ln\mu^2$ 额外加 $F_2$ | $(1,2)$ | 3 | $-1/64$ |
| 冻结硬系数 | $(5,6)$ | 11 | $7/64$ |
| $dF_1/d\ln\mu^2$ 额外加 $N$ | $(3,5)$ | 8 | 0 |

最后一行的形状不变，但总基线在变。只看归一化曲线无法诊断是否有遗漏的混合。

**两个商法则。** 投影到 $F_i$、$\widetilde{D}_{1,(0)}^{h_1 h_2/i}$ 或 $M_i^{(2)}=\int d^3\mathbf{r}^{\ast}\,\mathbf{r}^{\ast 2}F_i(\mathbf{r}^{\ast})/6$ 时，须分别允许空间积分与尺度微分、与每项演化卷积交换。对普通积分可用差商支配与联合绝对可积性（其中二阶矩投影需双点核本身满足 $\iint d^3\mathbf{r}^{\ast}\,d^3\mathbf{s}^{\ast}\,\mathbf{r}^{\ast 2}|\mathcal{F}_i(\mathbf{r}^{\ast}+\mathbf{s}^{\ast}/2,\mathbf{r}^{\ast}-\mathbf{s}^{\ast}/2)|<\infty$，它强于 $\int d^3\mathbf{r}^{\ast}\,\mathbf{r}^{\ast 2}|F_i|<\infty$）；对分布须检查测试函数拓扑和端点。以下两式只用核侧演化。

1. **分通道源函数。** 对 $\mathcal{S}_{12}^{h_1 h_2/i}=F_i/\widetilde{D}_{1,(0)}^{h_1 h_2/i}$ 求导。若卷积支撑上各通道都可归一化，分子中出现[原稿式 (4.13)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L907-L914) 的差 $\mathcal{S}_{12}^{h_1 h_2/j}(\mathbf{r}^{\ast};u,\mu)-\mathcal{S}_{12}^{h_1 h_2/i}(\mathbf{r}^{\ast};z,\mu)$。若子通道基线为零，卷积内直接保留 $F_j$ 和 $\widetilde{D}_{1,(0)}^{h_1 h_2/j}$。母通道基线非零时仍可用商法则；母通道基线为零时，不能定义该通道的归一化源。
2. **二阶矩。** 按[原稿 §6.2](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L1112-L1125)，纯光子交换且仅取 Born 硬系数（约去分子分母共有的 $Q$ 依赖硬因子）时，$\mathcal{D}_0=\sum_{i=q,\bar q}e_i^2\widetilde{D}_{1,(0)}^{h_1 h_2/i}$、$\mathcal{M}^{(2)}=\sum_{i=q,\bar q}e_i^2 M_i^{(2)}$。固定 $z_h$ 和活跃物种，要求上述绝对二阶矩存在且相应交换成立、$\mathcal{D}_0\ne0$。在此近似下 $R_{\mathrm{eff}}^2=\mathcal{M}^{(2)}/\mathcal{D}_0$。沿 $\mu=Q$（$P_{ji}^{(T)}$ 取在 $\alpha_s(Q)$ 处，且外层仅对 $i=q,\bar q$ 求和而每个 $dM_i^{(2)}/d\ln Q^2$、$d\widetilde{D}_{1,(0)}^{h_1 h_2/i}/d\ln Q^2$ 内的子部分子 $j$ 仍遍取 $q,\bar q,g$）且无其他 $Q$ 依赖时，

$$
\frac{dR_{\mathrm{eff}}^2}{d\ln Q^2}=\frac{1}{\mathcal{D}_0}\left(
\frac{d\mathcal{M}^{(2)}}{d\ln Q^2}-R_{\mathrm{eff}}^2\frac{d\mathcal{D}_0}{d\ln Q^2}\right).
$$

对其他常数 Born 权重，同样对加权分子和分母求导；若权重随 $Q$ 变化，还需对权重求导。这与固定 $Q$ 改变 $\mu$ 是两个问题。带符号的矩不一定是几何半径平方。

## F

### 保留负能极点后还能分离两体波吗？

**可以，但须同时匹配势和源。** 这是从[原稿式 (2.7)–(2.11)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L324-L364) 出发的单通道模型，不是一般谱函数。设两粒可区分、等质量 $M$，旁观者不再相互作用，生产顶点两腿同时在零时刻注入。两条内部线取自由二次传播子，$\mathrm i K_{12}$ 是带光滑动量截断、与相对能量和总能量均无关的厄米积分核。令 $E=\sqrt{M^2+k^{\ast2}}$，$\omega=\sqrt{M^2+\mathbf q^2}$。

取上半平面两处极点 $q^0=E-\omega+\mathrm i0,-E-\omega+\mathrm i0$，得

$$
\begin{aligned}
&\int\frac{dq^0}{2\pi}\frac{\mathrm i}{(E+q^0)^2-\omega^2+\mathrm i0}
\frac{\mathrm i}{(E-q^0)^2-\omega^2+\mathrm i0}\\
&\quad=\frac{\mathrm i}{8 E\omega}\left(\frac1{E-\omega+\mathrm i0}+\frac1{E+\omega}\right)
=\frac{\mathrm i}{4\omega}\frac1{k^{\ast2}-\mathbf q^2+\mathrm i0}.
\end{aligned}
$$

最后一式按边界值理解。少取第二个极点，系数就不同。这里只用两个代数乘子 $W(\mathbf q)=(4\omega)^{-1/2}$、$R_0(\mathbf q)=(k^{\ast2}-\mathbf q^2+\mathrm i0)^{-1}$，$W$ 不是规范链。三维乘法用 $d^3\mathbf q/(2\pi)^3$。因为瞬时核与双时刻为零的生产顶点均不依赖相对能量，每个中间环都可用上式。于是原稿式 (2.7) 成为第一行。左右各乘 $W$，再乘 $\mathrm i/M$，就得到第二行：

$$
\begin{aligned}
T_{12}&=K_{12}+K_{12}\,\mathrm i W^2 R_0\, T_{12},\\
T_{\mathrm{NR}}&=V_{12}+V_{12} M R_0 T_{\mathrm{NR}},\qquad
T_{\mathrm{NR}}=\frac{\mathrm i}{M}W T_{12} W,\quad V_{12}=\frac{\mathrm i}{M} W K_{12} W.
\end{aligned}
$$

这正是三维 Lippmann–Schwinger 方程，因为 $(k^{\ast2}/M-H_0+\mathrm i0)^{-1}=M R_0$，$H_0=\mathbf q^2/M$。这里能量变量是对等质量在壳色散的重参数化，不是把第二节的实时间色散作近似。取边界值存在且解唯一的窗口，无须假定 Born 级数收敛。取 $\Gamma_{X,\alpha}^{(0)}$ 的空间动量轮廓为 Schwartz 函数。在只有一次生产插入、此后仅有同一两体核的模型中，无末态散射项和全部再散射项之和满足

$$
\begin{aligned}
&W(\mathbf k^{\ast})\langle\mathbf k^{\ast}|(1+T_{12}\,\mathrm i W^2 R_0)|\Gamma_{X,\alpha}^{(0)}\rangle\\
&=\langle\mathbf k^{\ast}|(1+T_{\mathrm{NR}}M R_0)W|\Gamma_{X,\alpha}^{(0)}\rangle
=\langle\Psi_{\mathbf k^{\ast}}^{(-)}|W|\Gamma_{X,\alpha}^{(0)}\rangle .
\end{aligned}
$$

**还原权重，不能少乘一次。** 固定[第一节](matching.md#1)质心系标签下未加权的 $\Gamma_{X,\alpha}^{(0)}$。匹配后等时生产振幅的动量表象是 $W\Gamma_{X,\alpha}^{(0)}/W(\mathbf0)$，并非原始顶点。未做权重变换时，上式已经是精确恒等式。计入全部运动学权后，振幅为保留振幅乘

$$
w(u)\frac{W(\mathbf0)}{W(\mathbf k^{\ast})}
=\begin{cases}\sqrt{M/E},&i=q,\bar q,\\ M/E,&i=g.\end{cases}
$$

所以余项范数正好是这个已知因子与 1 之差的绝对值乘保留振幅范数。无需知道完整碎裂振幅。若在双强子系固定 $P_h^+,z$，改为指定**该系**的未加权生产输入（含转到相对坐标的外部变换）不变，则 $P_X^+$ 和 $k^+$ 固定，按原稿 (1.15) 权重平方比为 $M/E$，相同推导中抵消 $W(\mathbf k^{\ast})/W(\mathbf0)$ 后余项严格为零。这是不同的输入条件，不能仅靠换系消除物理误差。

例如 $\mathrm iK_{12}$ 可取小的正系数乘一个光滑紧支撑函数的非零外积；径向积分的主值和在壳项在小动量窗口内有界，故分母可保持远离零。具体地，令径向形状 $h(q)$ 在零点附近为常数，把环积分分子 $q^2|W(q)h(q)|^2$ 减去在壳值后再除以 $k^{\ast2}-q^2$，商有界；减去的常数乘主值积分 $\ln[(\Lambda_M+k^{\ast})/(\Lambda_M-k^{\ast})]/(2k^{\ast})$，在阈值也有界。取有限个旁观者波包和光滑输入即可满足可积性。这里的三维非局域势是模型导出的，而不是假设两种波相同。

## G

### 每个旁观者都能展开，求和后也可以吗？

**不一定。** 取自由观测对，旁观者标签 $0<X<1$，测度 $dX$。取空间积分为 1 的高斯 $S_R$，两粒同时发射。令 $s=(M_h-M_1-M_2)/\Lambda_M$，$\tau=\Lambda_M t\ge0$。在阈值载频已吸收的单位下，给定与外部动量无关的注入

$$
S_R(\mathbf r^{\ast})\left[e^{-\tau}+\sqrt X(1-X\tau)e^{-X\tau}\right]d\tau .
$$

第二项逐个 $X$ 时间积分为零，每个 $X$ 都有有限的一阶绝对时间矩，且 $\int_0^\infty X(1-X\tau)^2e^{-2X\tau}d\tau=1/4$。但带上晚时刻相位 $e^{\mathrm i s\tau}$ 后，该项的时间积分为 $-\mathrm i s\sqrt X/(X-\mathrm i s)^2$。对 $s>0$，

$$
\int_0^b\frac{s^2 X}{(X^2+s^2)^2}\,dX=\frac{b^2}{2(b^2+s^2)}.
$$

取 $b=s<1$，这一小段的振幅范数是 $1/2$，还要乘趋于 1 的高斯傅里叶因子。这里选[注入模型](matching.md#3)的夸克通道，总外权为 1。注意第二项在 $s=0$ 截到时间 $T$ 的积分为 $T\sqrt X e^{-XT}$，其范数平方是 $[1-(1+2T)e^{-2T}]/4$，所以逐个标签积分为零不代表在共同空间中强收敛到零。第一项在这段的范数趋零。对任何满足修订稿式 (3) 可积条件的固定轮廓，自由波配对在 $0<X<s$ 上的范数至多为 $\big[\int_0^s(\int|\Gamma_{X,\alpha}^{\mathrm{ET}}|\,d^3\mathbf r^{\ast})^2dX\big]^{1/2}\to0$。故**固定物理标签下任何这样的轮廓，振幅余项范数的下极限至少为 $1/2$**。这不是只否定阈值泰勒展开。若另取随动量变化的旁观者基底，此段投影未必不变；下例直接用总范数。

## H

### 固定 z 时，一个旁观者的近阈值区域有几维？

考虑一个可解的三粒子末态：$h_1,h_2,h_a$ 可区分、质量均为 $M$，无自旋；$h_2$ 完全自由，只有 $h_1 h_a$ 发生短程弹性散射。因此**观测对 $12$ 的波就是平面波**。取原稿的固定 $z=2/3$、$\mathbf k^{\ast}=k^{\ast}\hat{\mathbf z}$，$E=\sqrt{M^2+k^{\ast2}}$。切口固定 $p_a^{\ast+}=E/\sqrt2$，故只剩 $d^2\mathbf p_{aT}^{\ast}/[2(2\pi)^3 p_a^{\ast+}]$。写 $p=|\mathbf p_{aT}^{\ast}|$，$v=k^{\ast}/E$，由在壳关系得

$$
\begin{aligned}
p_{az}^{\ast}&=(k^{\ast2}-p^2)/(2E),\qquad E_a^{\ast}=E-p_{az}^{\ast},\\
q^2&=\frac{(P_1^{\ast}+P_a^{\ast})^2-4M^2}{4}
=\frac{(1+v)p^2+(1-v)k^{\ast2}}4 .
\end{aligned}
$$

$q$ 是 $1a$ 子系统的相对动量，**不是** $k^{\ast}$。令 $1a$ 相对运动的 $s$ 波约化径向函数在原点满足 Neumann 条件，其余分波自由。这是零力程幺正极限的自伴实现，$q\cot\delta_0=0$，故 $f_{1a}(q)=\mathrm i/q$。可将相对动量平方的这个非负自伴扩张记作 $L$，以 $\sqrt{4(M^2+L)+\mathbf P_{1a}^2}$ 加自由 $h_2$ 能量作总能量，保留同样的内部本征波。一次性指定乘积态：内部为光滑紧支撑、非负、非零的径向轮廓 $h(r)$，支撑避开原点；外部为 $\mathbf P_{1a},\mathbf P_2$ 的光滑紧支撑波包，在所考察区域为正。这里 $\mathbf P_{1a}$ 表示 $1a$ 总三动量。整个构造不按探测动量调源，也没有三体力。该模型不是选定强子种类的 QCD 预言。

角积分后，平面波与共轭球面波恰好组合为

$$
\frac{\sin(qr)}{qr}+\frac{\mathrm i e^{\mathrm iqr}}{qr}
=\frac{\mathrm i\cos(qr)}{qr}.
$$

生产振幅因此为 $(4\pi\mathrm i/q)\int r h(r)\cos(qr)dr$ 乘光滑因子。余弦矩在零点严格为正，故小 $q$ 时振幅模的上下界均为正常数乘 $1/q$。这由指定的 $1a$ 源和散射态推出，不是任意往 $12$ 振幅里塞入奇性。其它正权因子在这个窗口内有正的上下界。对固定小横动量上限 $b>0$，奇异部分的积分为

$$
\int_{p<b}\frac{d^2\mathbf p_{aT}^{\ast}}{q^2}
=\frac{4\pi}{1+v}\ln\!\left(1+\frac{(1+v)b^2}{(1-v)k^{\ast2}}\right).
$$

当 $b=k^{\ast}$，它趋于 $4\pi\ln 2$ 而不是零；当 $b$ 固定，它按 $8\pi\ln(b/k^{\ast})$ 发散。对 $M=1,b=1/4$（同一动量单位），$k^{\ast}=10^{-2},10^{-3},10^{-4}$ 时分别为 $80.36656,138.65613,196.62258$。这些是无量纲相空间积分，不是碎裂函数的归一化数值。

**并非零力程伪影。** 也可把 $L$ 换成 $-\nabla^2-\pi^2\mathbf1_{r<R}/(4R^2)$，取源支撑在球外。该球阱正处首个 $s$ 波零能共振：零能约化解在内为 $\sin(\pi r/(2R))$，在外为常数 1，无节点。内解在边界的对数导数为 $\sqrt{q^2+\pi^2/(4R^2)}\cot(R\sqrt{q^2+\pi^2/(4R^2)})=-Rq^2/2+O(q^4)$。与外解匹配得 $q\cot(qR+\delta_0)=-Rq^2/2+O(q^4)$，所以 $\delta_0\to\pi/2$（模 $\pi$）。球外角平均为 $e^{\mathrm i\delta_0}\sin(qr+\delta_0)/(qr)$，仍有同一个非零的 $1/q$ 首项。

**消融：只解除共振。** 在零力程例中把 $1a$ 散射长度调回固定有限负值，仍用同一短程源。零力程振幅的模平方变为 $1/(q^2+1/a_{1a}^2)$，角积分后的生产振幅在零点有界。奇异因子的积分只须把对数内分母 $(1-v)k^{\ast2}$ 改成 $(1-v)k^{\ast2}+4/a_{1a}^2$；对固定 $b$ 不再发散，$b=k^{\ast}$ 时则为二阶。取 $M=1$、$b=k^{\ast}=0.01$，`L1` 的 `spectator_cut` 只把 $1/a_{1a}$ 从 0 改为 $-1$，该积分从 $8.74914716$ 变为 $0.000314147524$。这里回到有界并不证明所有剩余项都消失。

**不是只在一条射线上。** 在正的 $k^{\ast}$ 上以连续的在壳切口取值。若 $\mathbf k^{\ast}$ 也有横向分量，令 $\lambda=P_1^{\ast+}/p_a^{\ast+}=(E+k_z^{\ast})z/[2E(1-z)]$，对不变量配方得

$$
4q^2=\lambda\left|\mathbf p_{aT}^{\ast}-\frac{\mathbf k_T^{\ast}}{\lambda}\right|^2
+\frac{M^2(\lambda-1)^2}{\lambda}.
$$

取 $k_z^{\ast}>k^{\ast}/2$、$|z-2/3|<k^{\ast}/(20E)$、$0<k^{\ast}/E<1/4$，代入可得 $k^{\ast}/(5E)<\lambda-1<2k^{\ast}/E$。对充分小的动量，固定小圆盘内包含以移动中心为圆心、半径为 $b/2$ 的圆盘，故同样有对数增长。这样既覆盖固定 $z=2/3$ 的角锥，也排除了在这些正测度窗口中统一有界的配对加统一有界的余项。它不排除对几乎每个固定 $z$ 分别成立、但常数不一致的界。

相反，任何修订稿式 (3) 允许的固定 $12$ 源与平面波配对，范数都不超过 $\big[\sum_X(\int|\Gamma_{X,\alpha}^{\mathrm{ET}}|\,d^3\mathbf r^{\ast})^2\big]^{1/2}<\infty$。反三角不等式因此排除了**任何有界振幅余项**，即使随动量酉旋转旁观者也不能救回。阈值点本身不需要有有限密度；论证只用 $k^{\ast}>0$。若避开精确的共振、改变 $z$ 或对 $z$ 进行有限宽度平均，则要重新估计。本例反驳[原稿式 (2.21)](https://github.com/Guns160/FF-SourceFunction/blob/20a19a99cbb1b39e3b35bba8062383a2e668391a/FINAL_PROOF_MANUSCRIPT.md#L442-L451) 在**所有**固定 $z$ 直接用三维体积计数的做法，不是对真实碎裂矩阵元的反例。

---

在本目录运行独立回归检查（标准库），核对解析值、积分、归一化和导数：

```bash
python3 -I test_ablate.py
```
