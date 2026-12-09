# PST20｜完整物理副本、条件源方差与共同空间界面

2026-12-09。原始推导基线为 fec2cdf76673dd65e90b7c738928c70026acb23c；
本轮期间接入 ETD36-LER、ETD37，并在最终发表前接入 ETD38，
保留至 da43e85e6c456b289f5b06a260bd3ed579876578。

**本轮新增的重点，是完整三副本标准表示的物理谱对应，以及绝对值占有率
所丢失的正的条件源方差。** 两副本的精确谱对应、匹配锁定对照和部分
空间压缩与晚到的 ETD38 独立推导一致，已共同归档并撤去重复新增计数。
这给出了包括中性激发在内的具体研究对象。它没有给出对连续极限一致的
收缩常数；四维各向同性 SU(2) 物理质量间隙仍为 **OPEN**。

全部解析新结果为 **PROVED-DRAFT**。同团队分工复核、精确有限检验、
浮点连续 Haar 计算和外部独立审计分别记录，不相互替代。

本轮四条关联研究链实际进行了 21 次障碍—主文献—回攻过程。
最终严格去重保留 **14 次新增循环**：EX3–EX5、L1–L3/L5、
T1–T3、IC1–IC4。EX1、EX2、L4、T4、T5、IC5、IC6 计零。
本轮 20 次新增配额仍有 **6 次缺额**；PST20 中的数字表示目标配额，
不是最终新增数。第二次接入改变了此前 20 次的暂定计数，详见
[最终 ETD38 接入](FINAL-INTAKE-ETD38.md)。没有再生成替代事件填数。
前一轮 SMA20“20 次执行、16 次新增、短缺 4 次”的历史记录保持不变。

## 1. 现在可以精确覆盖全部非真空物理模态

固定有限空间格、真实 Wilson 作用、静态磁背景及全部电中心扇区，令
\[
A=M P_GK_\beta M,\qquad A\Omega=\lambda_0\Omega,\qquad
\pi(dU)=\Omega(U)^2dU .
\]
所有原始磁性面元保留在 \(M\) 中。积分一个完整 \(N\) 步物理薄层，
得到 \(A^N\) 的核 \(K_N\)，并使用真实 Perron 变换
\[
p_N(x,y)=\frac{K_N(x,y)}
{\lambda_0^N\Omega(x)\Omega(y)} .
\]
它定义可逆、正半定 Markov 算子 \(P_N\)。待控制的量是
\[
q_N=\|P_N|_{1^\perp}\|
=\left(\frac{\lambda_1}{\lambda_0}\right)^N .
\]
这里的 \(\lambda_1\) 包括中性激发及所有非平凡电中心扇区。

### 两个完整副本的符号

对两个有序副本，定义直接、交叉的实际薄层权重
\[
\alpha=p_N(x_1,y_1)p_N(x_2,y_2),\qquad
\gamma=p_N(x_1,y_2)p_N(x_2,y_1),
\]
\[
Q_N(x,y)=\frac{\alpha+\gamma}{2},\qquad
\xi_N(x,y)=\frac{\alpha-\gamma}{\alpha+\gamma}.
\]
正共同测度为
\(Q_N(x,y)\pi^{\otimes2}(dx)\pi^{\otimes2}(dy)\)；
它的两个边缘均严格等于 \(\pi^{\otimes2}\)。
有符号算子是
\[
T_N=(P_N\otimes P_N)\Pi_-,
\qquad \Pi_-=\frac{I-\mathrm{Swap}}2 .
\]
完整反对称基的特征值为
\((\lambda_i\lambda_j/\lambda_0^2)^N,\ i<j\)，因此
\[
\boxed{\|T_N\|=q_N.}
\]
这个等式没有遗漏中性激发，也没有引入稀有类别分母。
对任意中心化物理源，
\[
J_2f=\frac{f(x_1)-f(x_2)}{\sqrt2},\qquad
T_NJ_2f=J_2P_Nf,\qquad \|J_2f\|=\|f\| .
\]
源的完整 Gram 是实际 \(\operatorname{Cov}_{\pi}(f_a,f_b)\)。

完整核在每个端点上均已作 Gauss 投影，故后验对各副本独立的端点规范
变换不变。它避开 ETD27 原始链接交换的规范坐标伪锁定。
**新符号表示完整副本的关联方式；它不是把 ETD27 的磁性类别 \(m\)
重新命名。** Perron 因子只在后验比值中抵消，外层测度仍保留真实
\(\Omega^2\)。

完整证明：[EX1](signed_transport/EX1-EXTERIOR-SQUARE-PHYSICAL-MATCH.md)。

### 三副本必须保留二维方向

若对 \(r\ge3\) 只取全反对称表示，得到的范数为
\[
\|\Lambda^rP_N\|
=\left(\prod_{j=1}^{r-1}\frac{\lambda_j}{\lambda_0}\right)^N .
\]
这个乘积很小，仍可能与 \(\lambda_1/\lambda_0\) 接近一并存。

[EX4](signed_transport/EX4-STANDARD-REPLICA-PHYSICAL-ADMISSION.md)
改用 \(S_r\) 的标准表示
\[
V_r=\{v\in\mathbb R^r:\sum_i v_i=0\},
\qquad
J_rf=\frac1{\sqrt{r-1}}\sum_j
\left(e_j-\frac{\mathbf1}{r}\right)f(x_j).
\]
对完整薄层的实际排列后验取标准表示矩阵平均，得到
\[
\boxed{\|\mathcal T_N^{(r)}\|=q_N,\qquad r\ge2.}
\]
因此三个完整物理副本产生真正的二维矩阵通道。矩阵源空间、
规范不变性、真实归一化及全部物理谱的对应均已明确。

## 2. 后验趋于确定，仍可能存在固定物理谱隙

消除规范坐标依赖后，无符号占有率仍可能过强。
[EX2](signed_transport/EX2-GAPPED-POSTERIOR-SATURATION.md)
对完整 \(d\) 维 Ornstein–Uhlenbeck 算子给出精确对照：
\[
\|P_\rho|_{1^\perp}\|=\rho<1
\]
与维数无关，但其 **同一个、物理谱已匹配的** 副本后验满足
\[
\boxed{\mathbb E\xi^2
\ge1-(1-\rho^2)^{d/2}\longrightarrow1.}
\]
这通过两个实际关联密度的 Gaussian affinity 直接算出。
连续紧 SU(2)、U(1) 转子乘积和有限二态乘积也有相同现象；
这些是明确标注的对照模型，未被当作相互作用 Wilson 测度。

甚至对 Gaussian 对照的每个有限后验幂，最坏行的二阶后验及其输运
仍有本质上确界一。充分的无符号证书可以完全失效，而真实谱隙没有消失。
所以主要攻击目标应保留源的有符号变化，不能仅计数后验不锁定的薄带。

## 3. 被绝对值估计丢失的正项：条件源方差

设 \(D\) 是同一实际边缘下的可逆 Markov 核，
\(B(x,y)=D(x,y)R(x,y)\)，其中
\(\|R\|\le1\)、\(R(y,x)=R(x,y)^*\)。
完整桥积分后的响应及 CP 映射为
\[
R_m(x,y)=\frac{B^m(x,y)}{D^m(x,y)},\qquad
\mathcal C_m(X)(x)=
\int D^m(x,y)R_m(x,y)X(y)R_m(x,y)^*d\pi(y).
\]
[EX3](signed_transport/EX3-BLOCKED-CP-SOURCE-VARIANCE.md)
证明了精确的正差
\[
\mathcal C_m\mathcal C_n-\mathcal C_{m+n}\succeq_{\rm CP}0 .
\]
其差就是在真实桥条件下，路径输运矩阵相对于条件平均的方差。
先把完整桥积分完再平方，保留了逐步取平方时丢掉的干涉。

更关键的是，对完整源 \(F\)，
\[
\boxed{
\|F\|^2-\|B^mF\|^2
=\underbrace{\int F^*[I-\mathcal C_m(I)]F\,d\pi}_{\mathcal L_m(F)}
+\underbrace{\frac12\int\pi(dx)D^m(x,dy)D^m(x,dz)
\|R_m(x,y)F(y)-R_m(x,z)F(z)\|^2}_{\mathcal E_m(F)} .
}
\]
两个项都非负。有限源族的对应式为
\[
G_{\mathrm{propagated}}=G-L-E,\qquad L,E\succeq0 .
\]
不能把第二项先丢掉，再把得到的上界当作完整动力学。

对前述固定谱隙 Gaussian 对照，取一个真实的一次 Hermite 源，
\[
\mathcal L_1(J_2f)\longrightarrow0,\qquad
\mathcal E_1(J_2f)\longrightarrow1-\rho^2>0 .
\]
真实收缩可以几乎全部来自条件源方差。这明确指出下一阶段要估计的
正项，而非仅说“需要抵消”。

### 三副本的六个权重也有真实约束

[EX5](signed_transport/EX5-ACTUAL-PERMUTATION-DIRECTIONAL-LOSS.md)
保留六个实际排列权重，证明
\[
\mu_e\mu_{(123)}\mu_{(132)}
=\mu_{(12)}\mu_{(13)}\mu_{(23)} .
\]
任意六点矩阵混合不能自动冒充三个真实副本。
在标准二维表示中写 \(Ru=z_\mu u+w_\mu\bar u\)，则
\[
\|R\|=|z_\mu|+|w_\mu|,\qquad
\lambda_{\min}(I-RR^*)=1-(|z_\mu|+|w_\mu|)^2 .
\]
这是最坏方向的真实损失。一个确实来自正 PSD 转移核的控制例中，
\(\operatorname{tr}R=0\) 而 \(\|R\|\to1\)，所以标量迹不足以代替方向控制。

## 4. 从固定次数源，推进到整个真实低能物理空间

取
\[
E_\theta=1_{[\theta,1]}(A/\lambda_0).
\]
[L 链](source_occupation/README.md) 的五个估计均面对这个完整源空间，
包含全部电中心扇区。对于一个空间链接，四个空间 staple 的合场为
\(H_e\)，定义
\[
r_e=|H_e|-H_e\cdot u_e .
\]
它是给定外部构型后的条件超额。它不等于 staple Gram 失配。

### 真正的动力学算子先给出源逼近

令 \(A_J\) 只在指定链接的动力学中心保留表示 \(n\le J\)，再定义
\[
f_J=A_JA^{-1}f=M g_J,\qquad f\in\operatorname{Ran}E_\theta .
\]
ETD36 的真实 Perron 相对尾界给出
\[
\|f-f_J\|\le\varepsilon_J\|f\|,\qquad
\varepsilon_J=\theta^{-1}
2^{3/2-\Phi_\beta(J+1)},\quad
\Phi_\beta(n)=\frac{n(n+2)}{4\beta+n+2}.
\]
给定完整外部构型，\(g_J\) 才是合法的有限次数截面；所有外部系数及
交叉项保留。继承的连续 Haar 热矩估计于是给出
\[
\|1_{\{r_e\ge x\}}E_\theta\|^2
\le\min\{1,[\varepsilon_J+(1+\varepsilon_J)\sqrt{q_J(x)}]^2\},
\]
\[
q_J(x)=\exp[-x+C_J+C_J\log(x/C_J)],
\qquad C_J=4J+3,\quad x>C_J .
\]
取 \(x=\delta\beta,\ J=c\beta,\ 4c<\delta\)，可以获得指数小的界，
不支付总体积因子。它是整个低能谱空间的乘法限制范数。

### 五个返回的具体作用

| 结果 | 已支付的数学内容 | 仍不能推出的结论 |
|---|---|---|
| L1 | 指定链接条件超额的完整物理源尾界 | 相对 staple Gram 失配小 |
| L2 | 任意固定耦合链接块的真实作用改进事件；全部混合面元及增长次数常数 | 每个相关坏构型都存在有限块改进 |
| L3 | 真正私有颜色上的总次数热矩 \(4D+3b\)、共同动力学预算及联合占有率 | 把外部相关薄带当作独立样本 |
| L4（新增计零） | 指定链接的加权源导数及磁性力矩界；与 ETD38 SD1 合并归功 | 力矩小意味着曲率小或拓扑消失 |
| L5 | 自适应有限移动的实际磁性加权源比较，含明确尺度价格 | 无条件移除磁性或 Perron 乘子 |

其中 L4 给出
\[
\left\|\left(\nabla_e+\frac\beta2\nabla_eV\right)E_\theta\right\|
\le\frac4{\sqrt e\,\theta}\sqrt\beta,
\]
\[
\sup_{\|f\|=1,\ f\in\operatorname{Ran}E_\theta}
\int|\nabla_eV|^2|f|^2dU
\le\frac{64/(e\theta^2)+24}{\beta}.
\]
这是每个指定空间链接的结论。已知的体积平均能量估计仍另外保留；
二者的量词和用途不同。

## 5. 空间界面需要保留符号、边界电荷与共同近似

[IC 链](interface_compression/README.md) 继续处理实际空间算子范数。

**正算子不保证能写成正的两侧乘积和。** IC1 在完整 Wilson 算子上作
一个合法的局部表示压缩，得到
\[
\Pi A\Pi=c|\chi_1(U_p)\rangle\langle\chi_1(U_p)|,\qquad c>0 .
\]
跨越面元的两侧路径具有 Schmidt 维数四，部分转置存在负特征值。
因此完整算子的正乘积表示受到严格阻碍；其局部压缩至正可分锥的
算子范数距离为 \(c/6\)。这是真实的非阿贝尔表示结构，尚不是禁闭机制。

IC2 因而保留有符号、非交换因子。对
\(E=\sum_iL_i\otimes R_i\)，任意 \(Q>0\) 给出
\[
\|E\|^2\le
\left\|\sum_{ik}Q_{ik}L_iL_k^*\right\|
\left\|\sum_{kl}(Q^{-1})_{kl}R_k^*R_l\right\| .
\]
相应的有理矩阵不等式可以验证系数证书；但无限重数空间的实际范数
仍须支付，有限界面秩本身不提供收缩。

IC3 对互不交换的特征投影给出一个真正共同的正近似：
\[
0\le A-V^*C^*CV
\le4\sum_iV^*(I-P_i)V,\qquad
A=V^*V,\ C=P_m\cdots P_1 .
\]
它支付误差，却不能保证所有先前的界面秩约束同时保留。

[IC6](interface_compression/IC6-LAMINAR-COMMON-COMPRESSION.md)
随后对彼此嵌套或不相交的原始链接区域族 \(\mathcal F\) 完成修复。
晚到 ETD38 SC3 已有相同构造，故 IC6 最终新增计零；完整推导仍保留。
其部分 Casimir 投影两两交换；在全局 Gauss 单态上，
一个包含当前区域的祖先截断，可以使用相同阈值转写为补区域电荷截断。
因此，其余投影对每个指定分割都可放入某一侧的算子因子。
再对跨越至少一个分割的磁性面元并集统一作正多项式近似，得到
**同一个** 正算子 \(\widetilde A_{\mathcal F}\)，满足
\[
\frac{\|A-\widetilde A_{\mathcal F}\|}{\lambda_0(A)}
\le\sum_{C\in\mathcal F}\delta_C+2\eta,
\]
\[
\operatorname{OSR}_C(\widetilde A_{\mathcal F})
\le
\left[\sum_{\mathbf q\in I_C}\prod_{v\in W_C}(q_v+1)^2\right]
\prod_{p\text{ crosses }C}d_{D_p}^{\,4}
\quad(C\in\mathcal F).
\]
所有这些界面秩同时属于这一个算子，内部重数空间保持原样。
对一般交叠区域，这种保证仍不成立；提高到长物理时间也还需要支付新的预算。

IC4 证明另一个实际限制：保留一个四链接 Wilson 面元的全部作用，
在固定 \(\beta>0\) 下增加规定的外部表示电荷，消去外部自由指标的
平凡简并后，仍有
\[
\frac{\lambda_1(T_L)}{\lambda_0(T_L)}\longrightarrow1 .
\]
完整无限表示算子的 min–max 证明保留了所有尾项。
这是“局部归一化谱隙对任意边界电荷一致”的反例，未声称这些高电荷
在真实全局测度中常见。ETD37 的相对于全局真空的电荷抑制与此不矛盾。

IC5 的融合电荷截断核心与新收到的 ETD37 R2 重叠，因此新增事件计数
撤为零。其一侧凸成本、带表示维数的界面秩及精确计数作为补充保留，
不重复申报已完成的研究。

## 6. 物理时间的明确边界与完整连接模型校准

[T 链](physical_time/README.md) 区分三件事：动力学核的辅助时间、
真实各向异性完整作用的极限，以及各向同性目标的物理时间。

对任意有限链接数，\(t=N/(2\beta)\)、\(D=\sum_e(-\Delta_e)\)，
T2 得到不依赖链接数的全表示算子范数界
\[
\|K_\beta^N-e^{-tD}\|
\le
\frac{10}{3e\beta}
+\frac{25}{12e^2t\beta^2}
+\frac5{16e\beta^2}
+2e^{-2t\beta^2/7}.
\]
证明先加总 Casimir，再使用谱衰减，不逐链接累计误差。
T1 同时证明全表示的动力学生成元不可能统一下比较于二次 Casimir。

T3 在固定空间格上选择
\(\beta_t=(2\kappa h)^{-1},\ \beta_s=hv\)，保留所有磁性插入，
证明完整 \(A_h^N\) 到 \(e^{-t(\kappa D+V)}\) 的算子范数收敛，并支付
真实 Perron 归一化。其常数仍依赖空间体积；这不是各向同性连续极限。

T4、T5 进一步以完整连续 Haar 的 Hilbert–Schmidt 极限控制所有表示尾，
得到实际单方形与共用一条链接的双面模型：
\[
q_{\rm square}\longrightarrow17-12\sqrt2\approx0.0294373,
\]
\[
q_{\rm two\ faces}\longrightarrow
\frac{23-5\sqrt{21}}2\approx0.0435608 .
\]
双面中原始共享链接给出协方差
\[
\begin{pmatrix}4&1\\1&4\end{pmatrix}\otimes I_3 .
\]
删除该相关项会错过实际的较软模式。这两个完整高耦合算子极限与
晚到 ETD38 SC5/SC6 的证明重合，T4/T5 最终新增计零。之前已有的
有限耦合 theta 证书、图约化及 Gaussian 对角化同样不重复计数。
U(1) 对照同样收缩，因此这些固定图证书不识别四维禁闭。

## 7. 下一主攻不等式

见 [PHYSICAL-ADAPTER.md](PHYSICAL-ADAPTER.md) 的完整源测度核对。
选定固定物理能量 \(E_*>0\)，
\(\theta(a)=e^{-aE_*}\)，以及 \(N(a)a\to\tau>0\)。
下一主攻是在实际 \(\pi^{\otimes r}\) 下证明
\[
\boxed{
\mathcal L_N(J_rf)+\mathcal E_N(J_rf)
\ge\delta\|f\|_\pi^2,\qquad
f\in\operatorname{Ran}E_{\theta(a)}^\pi\cap1^\perp ,
}
\]
其中 \(0<\delta\le1\) 对所要求的细化路径一致。
高能补空间由谱演算精确支付，从而将得到
\[
\|P_N|_{1^\perp}\|
\le\max\{\sqrt{1-\delta},e^{-NaE_*}\}<1 .
\]
这条不等式目前 **OPEN**。本轮支付了实际副本谱对应、完整源的若干局部
估计和共同空间界面的部分结构；没有支付此非微扰的均匀正下界。

后续必须保留固定物理体积及时间、全源与全部扇区、空间延伸、真空及
连续场匹配。不得把微观交换次数、固定小图收缩或低阶迹当作物理质量。

## 8. 证据、去重与交接

- [事件账本](EVENT-LEDGER.json)：真实障碍、主文献读取、返回结果、
  继承部分及撤回的重叠计数。审查、修复、重跑、适配和同步均计零。
- [检查记录](CHECK-RECORD.md)与[四程序新目录重跑](REPLAY.json)：
  精确有限代数、连续积分及浮点物理图检查分开记录。
- [内部复核](REVIEW.md)：明确复核者、范围、发现及修复，不冒称外部模型。
- [并行成果接入](CONCURRENT-INTEGRATION.md)：保留 ETD36-LER 与 ETD37，
  不把其程序算成本轮执行。
- [最终 ETD38 接入与七项去重](FINAL-INTAKE-ETD38.md)：最终新增数为 14，
  不覆盖之前实际执行和重跑的历史记录。
- [来源](SOURCES.md)、[未完成输入](OPEN-INPUTS.md)、
  [文件校验](SHA256SUMS)。

未执行外部独立模型或人工审计、Lean 核验、目标四维格子的区间物理谱
认证，或完整相互作用 Wilson Gibbs 抽样。数值通过与解析草稿都没有被
升级为连续极限的证明。
