# 单臂 Wilson 比较与集体旋转的静态矩阵见证

审阅头 `3c85acf919d9da3eb99f232b8b5387fcf49ab72c`。有限空间盒、普通纯 SU(2) Wilson 时间真空中，COL-01 和 COL-03 的主要比较、指数和常数成立。这里新增一个只需中央片及其确定性位移就能读取的源矩阵二阶证书，并保留粗步放大的全空间见证成本。另定位了十月构造的同表裸系数增长合同。其时间真空与所选连续相的识别，以及跨截止的共同集体下界，仍需独立证明。

## 1. 冷审结论

**物理转移和辅助路径。** 在通常有限周期空间盒中，采用每基本面的权 \(\exp[\beta\operatorname{Re}\operatorname{tr}(U_p)/2]\)。概率 Haar 下辅助转移 \(T=MKM\)，\(M=\exp(\beta S_{\rm sp}/2)\)，\(K(x,y)=\exp(\beta\sum_e x_e\cdot y_e)\)。正性也直接来自各链路上 \(\exp(\beta x\cdot y)=\sum_{n\ge0}\beta^n\langle x^{\otimes n},y^{\otimes n}\rangle/n!\)。\(\beta>0\) 时积多项式稠密给出核为零，严格正连续积分核给出简单正 Perron 本征态 \(\psi\)。该空间是有限维紧配置空间，转移算子作用的函数空间一般无限维，\(-a^{-1}\log(T/\lambda_0)\) 可无界。\(\beta=0\) 时原比较仍适用，有限能量公式应限到投影支持或取正 \(\beta\) 的情形。

空间规范群 \(\mathcal G\) 同时作用在两片，\(T\) 与投影 \(\mathsf G=\int_{\mathcal G}U_g\,dg\) 交换，且 \(\psi\) 不变。原时间链接 Haar 在相邻片之间积分出 \(T\mathsf G\) 的核 \(\int T(x,g y)dg\)。对物理态，该转移即 \(T\) 的限制。普通周期时间迹是投影后的 \(\operatorname{Tr}[(T\mathsf G)^N]\)，可保留一处时间接缝做等价规范固定。普通真空用同一 \(\psi\) 取时间长度极限。令 \(\phi=M\psi\) 和 \(Z=K\phi\)，可从本征方程直接验证 \(\pi=\psi^2\)、\(\rho(x,y)=\phi(x)\phi(y)K(x,y)/\lambda_0\)、\(P_x(y)=K(x,y)\phi(y)/Z(x)\)。辅助路径的两个端点只受同时规范作用，其未投影的谱与原路径上未加规范条件的联合律均不能当作物理量。对各片规范不变插入，逐步条件均值与物理限制相同。热圈、扭曲扇区和选定无限体积相各需自身识别。[Lüscher 原预印本](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf)

**单臂与边际。** 可逆性给 \(\langle w,D_2w\rangle=E\operatorname{Var}(w(X)\mid Y)\)，其中 \(D_2=I-P^2\)。任取标准 Borel 中央标签 \(G(X)\)，全辅助空间满足 \(D_2\succeq L_G=I-Q^*Q\) 且 \(Qw=E[w(X)\mid G,Y]\)。正则条件律可选用共同的 \(q_x=dP_x/d\nu_G\)，其中 \(\nu_G=\mathcal L(Y\mid G)\)。正密度及 Fubini 给原 \(\kappa_G=\int q_x q_{x'}d\nu_G\) 的双端点式。这两端点给同一个 \(G\) 独立抽取。其固定其他中央链接的投影 \(I-\Pi_G\) 由 \(\pi\) 边际决定，三片局部热浴条件另有时间邻片及接缝。增加条件减少预计条件方差，可作下证据，二者一般不等。

单臂似然比的 \(y\) 振幅至多 \(2\beta d\)，\(d=\sum_e|x_e-x'_e|\)。若似然比 \(R\) 在 \([m,M]\) 且均值为 1，平方根弦给亲和度至少 \((1+\sqrt{mM})/(\sqrt m+\sqrt M)\ge \operatorname{sech}(\tfrac14\log(M/m))\)。Cauchy–Schwarz 再平方，故 \(\kappa_G\ge\operatorname{sech}^2(\beta d/2)\)。对单链路纤维 \(d\le2\)，系数确为 \(\operatorname{sech}^2\beta\)。共同上界只涉及纤维直径，体积以及真空波函数不进入该常数。二态电通道 \(P_x(y)\propto e^{\beta xy}\) 在非平凡本征方向给精确等号。\(\Pi_G\) 可能不保物理不变性，低能带式应读为 \(\|(I-\Pi_G) E_{\rm low}^{\rm phys}\|^2\) 及其辅助空间上的对偶 \(\|E_{\rm low}^{\rm phys}(I-\Pi_G)\|^2\)，把物理低能投影在辅助正交补上延拓为零。若选择规范稳定的标签，则可直接在物理空间读。

**粗步。** \(D_b\succeq k_r(D_2)\)，\(r=b/2\ge1\)，\(k_r(t)=rt/(1+(r-1)t)\)，由 \(x^{-r}\ge1+r(x^{-1}-1)\) 对 \(x\in(0,1]\) 及端点连续性。\(k_r\) 由正算子求逆顺序直接证明在正半轴算子单调。全空间比较可用函数演算后再压缩，或先在物理空间证明相应原始比较。有限源压缩一般不能置于函数演算内部。变量纤维直径时，系数乘子 \(c(G)\) 与 \(\Pi_G\) 交换才允许 \(k_r(c(G))(I-\Pi_G)\) 的形式。对每个单链路成立的界，无证据可以无损求和。

**集体旋转。** 沿 \(R_{tv}x=x\exp(tv)\)，每空间面的第二导数绝对值至多 \((\sum_{e\text{ occurrence}}|v_e|)^2\le4\sum_{e\text{ occurrence}}|v_e|^2\)。三维空间 Wilson 几何按出现次数每正向链接至多四次，因此 \(\beta S_{\rm sp}\) 的下曲率是 \(-16\beta\sum_e|v_e|^2\)。\(\log Z\) 的二阶导是非负条件协方差再加至少 \(-\beta\sum_e|v_e|^2\) 的电径向项。\(\log K\) 又至多支付同一项。故 \(\operatorname{Hess}_x\log\rho\succeq-18\beta I\)，对重复面或非标准格应按实际出现次数重算。对 \(c(v)=9\beta\sum_e|v_e|^2\)，对称两端几何平均满足 \(\sqrt{\rho_+\rho_-}\ge e^{-c(v)}\rho\)。这一步需要确定性独立旋转保证 Haar；可对独立方向平均，若要算子本身规范等变则按各终点顶点的共轭平均方向。\(\ell=\log(\rho_+/\rho_-)\) 的 \(E_\rho\cosh(\ell/2)\le e^{c(v)}\) 由两个移位密度分别积分为 1。\(\cosh-1\) 的 Markov 界只控制原 joint law 的概率。

谐均 \(h_v=2\rho_+\rho_-/(\rho_++\rho_-)\)。每点完成平方再分别以 Haar 换元，恰给 \(\tfrac14\int h_v|w(x_+)-w(x_-)|^2\le\langle w,D_2w\rangle\)。系数 \(1/4\)、预算 \(9\beta\|v\|_2^2\)、\(L^1\) 振幅系数 \(2e^{c(v)}\) 均成立。一般目标归一化只控制未移位的 \(L^2\)，不能用无源尾概率替代移位源矩。

## 2. 十月构造的同表增长率

固定 `yang-mills-group/OpenAI-YM-20261028` 的 `3456e5e75cf8d4cd558955a5c7638fba2d68f464`。`Family.beta N p` 是实际路径端点 `C.path.β N p N`。`Family.Makes` 提供 `C.path.Selected`，其中 `Running` 控制同一 \(\beta\) 与 `hatBeta` 的差为 \(o(\texttt{S.scale})\)，对 \(m\le N\) 及 \(p\) 一致。`RawAxis.zeroUp_bound` 消去固定截距，并以 `b0_normalizes` 给斜率 \(2b_0\)。`HierarchyBridge.regular` 取 \(m=N\)。`wilsonFamily C` 直接使用 `C.beta` 和 `C.S.denominator`，公开 \(a_N=\texttt{mesh N}=\texttt{C.S.a N}\)。`PublicWilson` 的作用是 \(1-\operatorname{Re}\operatorname{tr}/d_{\rm rep}\)，在基本二维表示与这里普通 Wilson 权仅差归一化常数。[同表端点](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L27) [Running](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L229) [bare 识别](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/WilsonBridge.lean#L20) [spacing](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L99) [regular](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/HierarchyBridge.lean#L16)

`Colors` 的单位内积为 \((-1/d_{\rm rep})\operatorname{Re}\operatorname{tr}(XY)\)。基本 \(2\times2\) SU(2) 的虚四元数 \(i,j,k\) 正交归一，括号为两倍叉积。每个基元的 \(\operatorname{ad}^2\) 迹是 \(-8\)，于是 `G.casimir` 为 \(8\)，`RawAxis` 的 \(2b_0=11/(3\pi^2)<1/2\)。因此在该构造的 `C.Makes` 与公开接口成立时，固定取 \(11/(3\pi^2)<c_0<1/2\)，可在所有足够细 \(N\) 和全部 \(p\) 用 \(\beta(N,p)\le c_0\log(1/a_N)\)。若同一物理时间步长取 \(b_N\sim h/a_N\) 且 \(h>0\)，则 \(b_N\operatorname{sech}^2\beta\to\infty\)。当 \(\beta=2.299188\) 时解析系数约 \(0.039474\)。换表示时应重新读取颜色内积和作用归一化。[Colors](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean) [RawAxis](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13) [公开作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L25)

`constructed` 的公开证明消费 `Nonperturbative.existence` 后给出上述前提。本次只做所列明的源文件定向核对，无 Lean 重放、全依赖或公理审计。公开同表有限观测来自普通四维周期 Wilson law，这项读取不会提供在各截止先取普通时间真空、在声明体积取极限以及抽取特定连续 character 三种操作的交换。得到相应普通真空的同表比较，与把它传入该构造选定的连续物理相，是两条合同。[constructed](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/Construction.lean#L15)

## 3. 定理。只用中央位移统计的矩阵下界

固定方向 \(v\)，记 \(x_\pm=R_{\pm v}x\)、\(B_vw=w(x_+)-w(x_-)\)、\(A_v(x)=(\pi(x_+)+\pi(x_-))/(2\pi(x))\)。这里 \(\pi\) 在密度式中是概率 Haar 的密度。由密度中点与对 \(y\) 的 Cauchy–Schwarz，

\[
\int h_v(x,y)dy
\ge 2e^{-2c(v)}\int \frac{\rho(x,y)^2}{\rho_+(x,y)+\rho_-(x,y)}dy
\ge e^{-2c(v)}\frac{\pi(x)}{A_v(x)}.
\]

因此取任一与样本独立的方向分布，满足其支撑上 \(c(v)\le C\)，记 \(\mu(dv,dx)=\omega(dv)\pi(dx)\)、\(A=A_v(x)\)、\(B=B_v\)、\(\gamma=e^{-2C}/4\)。中央辅助空间或其物理子空间上都有同一形式比较

\[
0\preceq K_{\rm stat}=\gamma B^*A^{-1}B\preceq E_v J_v\preceq D_2.
\]

这里 \(B^*A^{-1}B\) 指 \(E_\mu[A^{-1}|Bf|^2]\) 的有界形式，\(J_v\) 取 COL-03 的定义。有限盒正连续 \(\pi\) 使所有有限表上的普通位移矩存在。卷入体积的密度比上界未用于常数 \(\gamma\)。

令 \(W\) 为固定复目标表，\(\Delta=BW\) 取作行向量，定义

\[
M=E_\mu[\Delta^*\Delta],\qquad N=E_\mu[A\Delta^*\Delta],\qquad H_A=E_\mu[A^{-1}\Delta^*\Delta].
\]

联立 \(A^{-1/2}\Delta,A^{1/2}\Delta\) 的 Gram 有 \(\bigl(\begin{smallmatrix}H_A&M\\M&N\end{smallmatrix}\bigr)\succeq0\)。\(Nu=0\) 使 \(\Delta u=0\) 几乎处处，故广义 Schur 补给

\[
\boxed{\quad W^*D_2W\succeq\gamma H_A\succeq\gamma M N^\dagger M.\quad}
\]

最右边的分母可不用任何密度比读取。定义逐方向 \(d_{\pm2}(x)=W(R_{\pm2v}x)-W(x)\)，则分别换元得到

\[
N=\tfrac12 E_\mu[d_{+2}^*d_{+2}+d_{-2}^*d_{-2}].
\]

故 \(M,N\) 均是原中央真空边际上确定性位移的同一源读数。未知的 \(\psi,Z\) 密度比和邻片 likelihood 不进这一步。标量形式为 \(\langle w,D_2w\rangle\ge\gamma(E_\mu|Bw|^2)^2/E_\mu[A|Bw|^2]\)，分母为零时取零。归一化低能带上的 \(E_\mu|Bw|^2\le\sqrt{E_\mu[A|Bw|^2](1-e^{-2aE_*})/\gamma}\)。特别地，若倍角位移矩有共同有限上界，就得到未剪裁目标的 \(O(\sqrt a)\) 中央振幅上界。该推论的额外输入正是倍角源矩。

### 粗步见证须保留的成本

任取固定有限探针行表 \(\Xi(v,x)\)，令 \(N_\Xi=E_\mu[A\Xi^*\Xi]\)，\(F^*f=E_\mu[\Xi^* Bf]\)，\(S_\Xi=F^*F\)。加权 Cauchy–Schwarz 保证 \(F^*\) 有界，且 \(N_\Xi\) 的核被 \(F\) 湮灭。投影 \(A^{-1/2}Bf\) 到 \(A^{1/2}\Xi\) 列张成的空间给 \(K_{\rm stat}\succeq\gamma FN_\Xi^\dagger F^*\)。以全空间函数演算，或由物理空间中的 \(B\) 和物理伴随先构造同一见证，在 \(N_\Xi\) 的支撑作 resolvent 互换，

\[
\begin{aligned}
D_b&\succeq k_r(K_{\rm stat})
\succeq k_r(\gamma FN_\Xi^\dagger F^*)\\
&=r\gamma F\big[N_\Xi+(r-1)\gamma S_\Xi\big]^\dagger F^*,\qquad r=b/2.
\end{aligned}
\]

证明最后一式时令 \(U=\sqrt{\gamma}F N_\Xi^{-1/2}\) 并用 \(U^*(I+tUU^*)^{-1}=(I+tU^*U)^{-1}U^*\)。取 \(\Xi=BW\) 则 \(F^*W=M\)，得到

\[
\boxed{\quad W^*D_bW\succeq r\gamma M[N+(r-1)\gamma S_\Xi]^\dagger M.\quad}
\]

\(S_\Xi\) 的具体全辅助空间见证为

\[
(Fu)(x)=E_v\frac{\pi(R_{-v}x)\Xi(v,R_{-v}x)u-\pi(R_{+v}x)\Xi(v,R_{+v}x)u}{\pi(x)}.
\]

用物理伴随时加规范投影，所以辅助 \(S_\Xi\) 是物理成本的上界。对有确证的 \(S_\Xi\) 上界可直接换入括号。单靠上述合同只给 \(\gamma S_\Xi\preceq N_\Xi\)，这样代入将失去 \(r\) 的放大。把压缩后的 \(W^*K_{\rm stat}W\) 代进 \(k_r\) 同样得不到物理下界。取归一化向量等分 \(0,1\) 两个本征空间，\(r=2\) 时实际压缩为 \(1/2\)，而 \(k_2(1/2)=2/3\)。

**条件推论。** 设同源 Gram \(A_W=W^*W\)。在其支撑上若共同验证 \(N\preceq n_0 A_W\)、\(S_\Xi\preceq (s_0/b) A_W\)、\(M\succeq (m_0/\sqrt b) A_W\)，白化后可得 \(W^*D_bW\succeq [\gamma m_0^2/(2n_0+\gamma s_0)]A_W\)。这是足够的相对尺度条件。源覆盖、见证成本及去截止仍须另证。可用任意独立训练冻结的 \(\Xi\) 降低 \(S_\Xi\)，这时交叉矩阵保留为 \(F^*W\)。

### 源读数的条件合同

对真实传播源 \(W=(P^{n_i}g_i)\)，给定 \((v,X)\) 后，分别以 \(R_{+v}X,R_{-v}X\) 为完整中央起点重新按同一真空条件核 \(P\) 接未来。两组相互独立的世界读到 \(U^{(j)}_\pm=(g_i(X^{(j,\pm)}_{n_i}))\)，可对每组各自的分支共用多时刻。\(\Delta^{(j)}=U^{(j)}_+-U^{(j)}_-\)，然后

\[
M=E\operatorname{Herm}\big((\Delta^{(1)})^*\Delta^{(2)}\big).
\]

\(N\) 则在原 \(X\) 和 \(R_{\pm2v}X\) 上做相同读数并平均。原始未移位未来不可充当移位之后的未来。对固定原中央样本，真空条件分支与源的物理规范不变性应分别保留。独立重复在条件化之后才用于平方矩估计。若只取热圈，真实真空的重新条件核需要另行转移或校准。单纯知道未位移的中央边际和热圈段误差，未控制种到移位点再接一条未来的条件误差。\(S_\Xi\) 还需辅助比值、可控见证或其他上界，不能从 \(M,N\) 的统计波动消去。

## 4. 可选的稀有分箱与误差反例

**分箱谐均定理。** 固定 \(x,v\)，对 \(y\) 分箱 \(D_j\)。设 \(m_{\pm,j}=\int_{D_j}\rho(x_\pm,y)dy\)。若每箱的 \(\ell\) 振幅至多 \(2d_j\)，则对箱内分别归一化用亲和度弦界，再用 Cauchy–Schwarz 得

\[
\int h_v(x,y)dy\ge\sum_j\frac{2m_{+,j}m_{-,j}}{m_{+,j}+m_{-,j}}\operatorname{sech}^2(d_j/2).
\]

零质量项为零。分母是两个端点质量之和。随 \(y\) 变化的 \(\ell\) 仅是 \(\beta\sum_e(x_{+e}-x_{-e})\cdot y_e\)，其余 \(\pi/Z\) 因子只平移。可用这个已知电项分箱，以真正端点条件概率与中央端点密度为质量。端点条件概率各可写成以 \(P_x\) 为参考的正比值 \(E_{P_x}[\mathbf 1_{D_j}e^{\beta(x_\pm-x)\cdot Y}]/E_{P_x}[e^{\beta(x_\pm-x)\cdot Y}]\)。有理证书仍需对相应积分提供可靠误差。若这些质量尚无下端，静态矩阵法提供另一条可读合同。以三箱端点条件概率 \((1-\epsilon-\epsilon^2,\epsilon,\epsilon^2)\) 及其反序为例，中箱局部谐均就是 \(\epsilon\)（两端中央密度单位相等时）。整体亲和度平方至多 \(9\epsilon^2\)。稀有箱可以恢复一阶尺度。此节从前轮双端点分箱方法迁移至集体谐均，当前下界对每个固定 \(x,v\) 成立。[前轮稀有时间缝分箱](../../sol-exploration-0217/sol_crossdomain_bounds/REVIEW.md)

**源集中反例。** 有限环上的正密度可满足统一中点常数，同时归一化源的无权集体振幅保持常数量级，谐均位移损失趋零。取奇整数 \(m\ge3\)，令 \(n=(m^2-1)/2\)、\(L=n+1+m\)。环长 \(2L\)，令 \(j\) 是到主峰点 0 的环距离。未归一化密度 \(2^{s_j}\)，其中 \(s_j=n^2-j^2\) 当 \(j\le n+1\)，\(s_j=-(L-j)^2\) 当 \(j\ge n+1\)，两式在谷底相接。取 \(X,Y\) 独立同边际，使用左右一步环平移。由于 \(s_{j-1}+s_{j+1}-2s_j\ge-2\)，几何均值合同成立且 \(c=\log2\)。令 \(R=\{j\ge n+1\}\)，\(p=\pi(R)\)，取 \(w=(\mathbf 1_R-p)/\sqrt{p(1-p)}\)。差分仅在两侧的边缘四点，归一化以前其原边际无权振幅为 \(2(1+2^{-m^2})/Z_{\mathrm{ring}}\)，而 \(pZ_{\mathrm{ring}}=\sum_{|k|\le m}2^{-k^2}<3\)。因此 \(E_\pi|Bw|^2\ge2/3\)。谐均在这些中点至多按两端中小者的两倍计，给 \(J_v(w)\le4\cdot2^{-(m-1)^2}\)。源支持的差分事件在原边际概率趋零。此例的实际 \(D_2\) 在该中心化源上为 1，展示静态无权振幅和统一中点常数不足以为给定方向买到谐均可见度。它不涉及 Wilson 反例或质量判定。

**独立慢模对照。** 对二态正通道取 \(\lambda=1-b^{-2}\)，原静态方差为 1，单臂 \(D_2=1-\lambda^2\le2/b^2\)，粗步损失 \(1-\lambda^b\le1/b\)。因此真交换时标之外的静态源方差，无论源几何从单链路推广到集体，均不能自动给共同物理损失。

## 5. 核验与待证输入

[有理检查](check.py)复算了正可逆有限通道、规范投影玩具、非交换矩阵及广义逆、倍角换元、粗步逆式、稀有箱和稀有源集中。在 [results.json](results.json) 中共 2,404 项无失败。套件只验证有限代数合同。外部原文及十月固定版的实际阅读范围见 [SOURCES.json](SOURCES.json)。

**待检验命题。** 在同一普通真空的实际晚态表上，存在一族有共同 \(\beta\sum_e|v_e|^2\) 预算的方向和冻结见证，使 \(M,N,S_\Xi\) 达到第 3 节的相对量级或等价全谱形式。先做现有同源固定表上的矩阵诊断能淘汰某个方向族。走到物理质量还需要共同的扩盒去截止控制、相识别与物理谱覆盖。
