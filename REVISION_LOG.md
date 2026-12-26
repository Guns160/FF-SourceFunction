# FF-SourceFunction 修订与复核记录

## 对照入口

- [修订稿](FINAL_PROOF_MANUSCRIPT.md) 和 [主张变更表](README.md)
- [原稿](archive-20a19a9/FINAL_PROOF_MANUSCRIPT.md)，基准提交 `20a19a99cbb1b39e3b35bba8062383a2e668391a`。归档的七份 Markdown 与该提交逐一按字节比对。原始脚本和既有审查意见不是新版证明的依据。

## 修订的边界

新版证明的是给定匹配输入后的数学推论，不把输入本身作为第一性原理结果。H 指硬过程卷积（含显式余项 $e_H$ 与端点减除/测试函数拓扑），M 指在 $\sigma$-有限正测度下的振幅表示与匹配误差控制，R 指假定各核具有共同演化（含可结合 Mellin 卷积、乘积法则、尺度无关波及投影与微分/卷积的交换）。式 (6) 需要 M 与 $B>0$，式 (9) 另需对角配对绝对可积 $\iint|w|\,|\Psi_{\mathbf k}(\mathbf r)|^2d^3r\,d^3s<\infty$（式 (10) 进一步需关于 $\mathbf s$ 的偶性、有限 $M_2^{(s)}$ 与梯度/Hessian 界）；式 (13) 需要 H、共同散射波、分量核及组合核在无权与 $|\Psi(\mathbf x)\Psi(\mathbf y)|$ 加权下的绝对可积性、配对可交换性与非零总基线 $D\ne0$（一致误差界另需控制 $1/|D|$，含加号分布时需控制端点差值）；式 (14) 是独立输入，不由 (13) 反演得到，式 (15)–(16) 另需相应交换条件与非零基线（式 (15) 需 $B_i(z)\ne0$ 及卷积支撑上的 $B_j(u)\ne0$；式 (16) 需绝对二阶矩、固定活跃物种、常数 Born 权重、$D_w\ne0$，且 $\mu=Q$ 上 $Q$ 依赖仅来自演化）。式 (12a) 仅处理固定实 $c\ne0$、$R_s>0$、$u=kR_s\downarrow0$ 且 $0<\eta(u)\le1$、$\eta(u)\downarrow0$ 的零力程高斯族的对角误差，而不是整个 QCD 匹配误差。

## 独立检查的复现

在工作区根目录运行 [ThresholdAudit.lean](ThresholdAudit.lean)：

```bash
lean +leanprover/lean4:v4.36.0 ThresholdAudit.lean
```

八个引理由 Lean 内核检查，`#print axioms` 不含 `sorryAx`。前六个检查离散反例（`fixedOffset`、`noAbsoluteBound`，含辅助代数恒等式 `squareIdentity`）、任意有限尺度分离因子下的中间动量存在性（`intermediateMomentum`）以及二分量配对的不变性与固定探针变化（`jointInvariant`、`fixedProbeChanges`）；另两个检查式 (6)、(9) 在整数上的不等式合并（`squaredErrorBound`、`combinedBound`）。它们不是复 Hilbert 空间积分、极限或 QCD 的完整形式化。相关解析证明见正文。

将 [ThresholdChecks.wl](ThresholdChecks.wl) 和 [JointLimit.wl](JointLimit.wl) 各自作为一个完整表达式交给 Wolfram Language 内核。使用 Wolfram 连接器对等价的完整表达式求值，未依赖本地 `wolframscript`。第一份给出 11 项布尔检查和若干诊断量：例如旧的 Dirac 等式 $\gamma^+=\sqrt2\Lambda_+^\dagger\Lambda_+$ 输出 `False` 是预期结果；包含 $\gamma^0$ 的等式（对应 Dirac 伴随双线性 $\gamma^0\gamma^+=\sqrt2\Lambda_+^\dagger\Lambda_+$）输出 `True`。需注意脚本自身的检查范围：第一份中 $k^2|f|^2$ 极限使用 `Assumptions->c>0`（同一极限 $c^2/(1+c^2)$ 对 §5 中任意实 $c\ne0$ 均成立）；$\arcsin[(1-x^2)/(1+x^2)]+2\arctan x$ 仅在 $(0,1)$ 上核验导数为零（常数 $\pi/2$ 需在 $x=0$ 处另行固定）；Dirac 块未单独断言 $(\gamma^+)^\dagger=\gamma^-$ 与 $\Lambda_+^2=\Lambda_+=\Lambda_+^\dagger$。第二份固定 $R_s=c=1$ 并要求 $0<\eta<1$（分母含 $q=1-\eta^2$）。另在 [minimal/matching.wl](minimal/matching.wl) 中，“spectral gap estimate”仅核验正半轴 $x\ge b>0$ 与严格 $0<u<b/2$ 的差值界（未覆盖 $\lambda\le-\Delta$、$u=0$ 及 $|1/(\lambda-u)|\le2/\Delta$），“finite-range potential bound”仅核验球内多项式 $2\pi(R^2-|\mathbf r|^2/3)$（未显式约束 $0<x\le b$，亦未核验球外 $4\pi R^3/(3|\mathbf r|)$ 与全局上界 $2\pi R^2$），“H: detuned”未核验反导数在 $p=0$ 处为零。数值积分不是对所有参数的证明。

### 联合极限的独立数值检验

第二份计算没有使用式 (12a) 的渐近展开。取 $R_s=c=1$，以 $u=kR_s$ 记无量纲动量，计算 $u^2(C_0-C_{\rm KP})/\eta$。混合项对一个高斯坐标条件化，然后做方向平均；球面波平方项先积两半径的相对角，再以两半径之和及绝对差除以 $\eta$ 为变量，解析积掉和变量，剩下带余误差函数的一维积分。使用有限的高斯积分区间和 50 位工作精度。

| $u$ | $\eta=u^4$ | $\eta=u^2$ | $\eta=u$ |
|---:|---:|---:|---:|
| 0.1 | −0.636566692 | −0.631351573 | −0.587200099 |
| 0.01 | −0.636619767 | −0.636569388 | −0.631622801 |
| 0.001 | −0.636619772 | −0.636619272 | −0.636119798 |

具体地，令 $p=1+\eta^2$、$q=1-\eta^2$，以 $x,y$ 表示两半径，令 $v=x+y$、$t=|x-y|/\eta$。角积分的两项指数分别为 $-v^2/8-t^2/8$ 和 $-v^2/(8\eta^2)-\eta^2t^2/8$，积分域为 $v\ge\eta t$。对 $v$ 积分后，球面波配对中乘在 $|\lambda|^2$ 前的系数为

$$
\frac{1}{q\sqrt{2\pi}}\int_0^\infty\!dt\,\cos(u\eta t)
\left[e^{-t^2/8}\operatorname{erfc}\left(\frac{\eta t}{\sqrt8}\right)
-\eta e^{-\eta^2t^2/8}\operatorname{erfc}\left(\frac{t}{\sqrt8}\right)\right].
$$

这里使用 $0<\eta<1$，KP 对应系数为 1。利用 $|\cos(u\eta t)|\le1$、第一项 $\operatorname{erfc}(\eta t/\sqrt8)\le1$ 以及第二项 $\operatorname{erfc}(t/\sqrt8)\le e^{-t^2/8}$ 与 $e^{-\eta^2t^2/8}\le1$（结合 $\frac{d}{dt}[-\operatorname{erfc}(t/\sqrt8)]=\frac{1}{\sqrt{2\pi}}e^{-t^2/8}$），可把球面系数在 $t>40$ 的截断误差界定为 $(1+\eta)\operatorname{erfc}(40/\sqrt8)/q$；对于混合项，由 $p-q^2/p=4\eta^2/(1+\eta^2)>0$ 得 $e^{-u^2(p-q^2/p)/2}\le1$，再结合 $|e^{-\mathrm iur}\operatorname{sinc}(uqr/p)|\le1$，单个径向积分在 $r>20$ 的尾部不超过 $\sqrt{2/(\pi p)}\,e^{-200/p}$（对角项取 $p=1$）。这些仅是截断界，不是离散求积或舍入误差的认证。在 $c=1$ 处 $|\lambda|^2=c^2/(1+c^2)=1/2$，故式 (12a) 给出表中三个缩放误差的理论极限 $-4|\lambda|^2/\pi=-2/\pi$。最后一行三者与极限的差均小于 $0.0006$；其中 $\eta=u=10^{-3}$ 一列偏高约 $5\times10^{-4}$，来自 $B_G(\eta)=1-4\eta/\pi+\eta^2+O(\eta^3)$ 在 $|\lambda|^2[B_G(\eta)-1]/\eta$ 中的次领头项 $+\eta/2$（另含 $O(\eta^2+u^2)$ 小项）。还原未缩放误差时，三列分别对应二次消失、非零常数和按 $1/u$ 增长；这三种行为来自解析估计而非样本拟合。

## 审查流程

每轮仅用一名全新上下文的只读子智能体。不给先前的审查意见或结论，要求独立寻找反例并指出行号与修复方式。有发现就中断本批，核实并改稿，再用新上下文从头复审。连续两次完整审查无新增问题才停止。下列摘要使用主稿 SHA-256 前 16 位标识版本。

- 第一轮 `8f20fba63390a3a4`：发现三处条件缺失，均已修复。§6 分开处理分量基线为零和总基线非零；§2.2 写全 Dirac 厄米性约定；§3 把消失的目标阶数限定为正数。另增加 §5.1 的一致估计，不再从固定相干比的极限推断联合极限。
- 第二轮 `171c3594700c64c9`：指出仅要求正测度不足以交换旁观者积分与位置积分；非可数集合上的计数测度可构造反例。现要求旁观者测度为 $\sigma$ 有限，给出可积控制函数并说明 Tonelli 和 Fubini 的应用。在 §6 对组合核及带权配对也补充绝对可积条件。该轮未发现 §5.1 推导错误。
- 第三轮 `2cc354d206929338`：发现 §7 的交换条件有歧义。新版 `c255cdb77157f9b0` 明确要求到 $F,B$ 和使用时到 $M$ 的线性空间投影，分别与尺度微分和每个演化卷积交换；对普通核给出联合绝对可积的充分条件，对分布核注明测试函数拓扑及端点减除。式 (15) 只在涉及的比值有定义时使用；不用比值时保留未归一化的演化式。

- 第四轮 `c255cdb77157f9b0`：审完主稿 §§1–8、说明文件和三份验证源码。独立核验雅可比、投影算符、误差界、高斯积分、端点、调谐与联合极限，并复核投影交换、尺度抵消与矩演化。未发现新的实质错误或循环论证。
- 第五轮 `c255cdb77157f9b0`：另一名独立审稿人从截面比值反查参考归一化、零基线、各项交换条件及 H、M、R 的依赖，核对全部公式（含 12a）、说明文件与验证源码。未发现新的实质问题。

**审查结论：** 前三轮共修正五处问题，后两轮对同一版本均无新增发现，达到停止标准。两轮均另用 Wolfram 核验关键公式；对三份验证源码是静态审阅，不能算作两次重跑。审查结论只针对修订稿明确假设下的推导，并非已证明这些假设在 QCD 中成立，也不是整篇论文的形式化认证。

定稿 SHA-256：`c255cdb77157f9b037029171b17e232edab44270113eeae53d60cd25c2608d33`。

### 第三轮反例为何有效

令 $h$ 为标准三维正态密度，$g_u(\mathbf s)=(1-u)^3h((1-u)\mathbf s)$，$0<z<u<1$。对每个 $u$，$\int g_u\,d^3s=1$ 且 $\int \partial_u g_u\,d^3s=0$，但在每个固定的 $\mathbf s$ 上，当 $u\uparrow1$ 时 $g_u(\mathbf s)\to0$，故 $\int_z^1 du\,\partial_u g_u(\mathbf s)=\lim_{b\uparrow1}g_b(\mathbf s)-g_z(\mathbf s)=-g_z(\mathbf s)$。因此

$$
\int_z^1 du\int d^3s\,\partial_u g_u=0,\qquad
\int d^3s\int_z^1 du\,\partial_u g_u=-1.
$$

这是式 (14) 中取常数核 $P(z/u)\equiv1$ 并取输入 $\mathcal F(u)=u\,\partial_u g_u(\mathbf s)$ 抵消 $du/u$ 后可出现的项。换元 $\mathbf t=(1-u)\mathbf s$ 得 $\|\partial_u g_u\|_1=\int |\mathbf t^2-3|h(\mathbf t)d^3t/(1-u)$，在上端 $u\uparrow1$ 处对数不可积；因带符号积分为零，将该常数写成 $2\int_0^{\sqrt3}4\pi r^2(3-r^2)h(r)\,dr$ 并用 $\frac{d}{dr}(r^3e^{-r^2/2})=r^2(3-r^2)e^{-r^2/2}$ 即得 $6\sqrt{6/\pi}\,e^{-3/2}$。若再乘非零因子 $d(\mathbf r)=(r^4-10r^2+15)h(\mathbf r)$，则其零阶和二阶空间矩在两个积分次序下均为零（因为 $\chi_3^2$ 分布的二、四、六阶矩分别为 $3,15,105$），但局部投影 $\Pi_F$ 仍由 $0$ 变为 $-d(\mathbf r)\not\equiv0$。Wolfram 核实了两个零矩、归一化、导数和逐点极限，并给出两个积分次序 $0$ 与 $-1$ 以及发散系数 $6\sqrt{6/\pi}\,e^{-3/2}$。可在 Wolfram Language 中用下式复查（最后一项利用带符号积分为零，将正部积分加倍；$d(\mathbf r)$ 的零矩可另行积分核验）：

```wolfram
Module[{r,u,z,b,h,g,coef},
 h[t_]:=Exp[-t^2/2]/(2 Pi)^(3/2);
 g[t_]:=(1-t)^3 h[(1-t)r];
 coef=FullSimplify[2 Integrate[4 Pi r^2 (3-r^2) h[r],{r,0,Sqrt[3]}]];
 {FullSimplify[D[g[u],u]-g[u] ((1-u)^2 r^2-3)/(1-u),0<u<1],
  Integrate[4 Pi r^2 D[g[u],u],{r,0,Infinity},Assumptions->0<u<1],
  Integrate[4 Pi r^2 (Limit[g[b],b->1]-g[z]),{r,0,Infinity},Assumptions->0<z<1],
  coef}]
```

这个例子说明为什么只检查分别存在或只检查低阶矩不够；它不是对满足新版交换条件的核的反例。
