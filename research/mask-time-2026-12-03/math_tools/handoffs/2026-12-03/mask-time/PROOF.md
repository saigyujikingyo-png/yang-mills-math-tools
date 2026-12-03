# 中央掩码、任意时间消元和扩词正交余量

## 1　固定同一传播态

有限周期空间的普通 SU(2) Wilson 时间真空，空间周期至少四，横向为偶。沿用[原两词定义](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/k2-rectangle-mask-2026-12-03)及[相邻乘积扩词](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/k2-adjacent-product-2026-12-03)。\(h=a,\ J=(M+R)/64,\ y=P(Pv-J)\)。\(Q\) 是沿长边相邻磁面半迹的乘积差，只进得分词库，\(J\) 不变。取 \(x+y\) 偶的 \(z\) 向整列。\(W\) 固定其余空间链接和所有时间链接，\(X\) 是所选中央链接。给 \(W\) 后诸列独立。掩码 \(L\) 包含一个公平方向币和各边命中，给定 \(W\) 和方向后各边独立。记 \(\mathscr F\) 为全部原场，\(\mathscr B=\sigma(W,L,X_{\rm 未命中})\)。

\(S_t\) 是各词对该色全部选中边的原 Haar 得分和。先带符号求和，再做乘积。取
\[
 G=E S_0S_0^\top,\quad H=E S_0S_1^\top=H^\top,\quad j=E[yS_0].
\]
单边分部积分给 \(E[S_t\mid W,X]=0\) 对 \(t\ne0\) 成立，隔两片及以上的得分相互正交。真空中
\[
 j=\tfrac12 E[(F_2-J_1)(S^0+2S^-)+(-F_{-4}-J_{-1})(S^0+2S^+)] .
\]
正臂只配过去力，负臂只配未来力。有限圆按原两截面读取，需先支付真空替换预算。

令 \(\ell=\sum_t c_t^\top S_t,\ g=E[S_0\mid W,X]=\sum_{D\ne\varnothing}g_D\)。\(g_D\) 是给墙后的中央乘积正交分量。该分解只在给墙后使用，可对照 [Owen 的方差分解](https://arxiv.org/abs/1205.1774)。有 \(E[\ell\mid W,X]=c_0^\top g\)。支撑至少一边命中的概率为
\[
 h_D=1-\tfrac12\sum_{\sigma=\pm}\prod_{e\in D}(1-p_e^\sigma).
\]
若 \(E[Z\mid\mathscr F]=\ell,\ E[Z\mid\mathscr B]=0\)，则给定 \(W,X,L\) 的投影中，每个未命中支撑的分量为零。逐支撑用 Cauchy，余项对 \(\mathscr F\) 的投影为 \(\ell-c_0^\top g\)。最小成本由下式达到
\[
 Z_*=\ell+c_0^\top\sum_D({\bf1}_{L\cap D\ne\varnothing}/h_D-1)g_D,\qquad
 E Z_*^2=E\ell^2+c_0^\top\Gamma_*c_0,\quad
 \Gamma_*=E\sum_D(h_D^{-1}-1)g_Dg_D^\top .                                \tag{1}
\]
式中交集只读命中子集。对其他合法中央表示，记掩码噪声为向量 \(U\)，\(E[U\mid\mathscr F]=0\)。则 \(Z=\ell+c_0^\top U\) 的时间交叉成本完全保留，罚项仅为 \(\Gamma=E UU^\top\)。下文一律先消去原时间层，再加该罚项。不能将 \(G+\Gamma\) 放在每一层。

## 2　奇异矩阵与有限层数

取中央两边各 \(m\) 层，零延拓。原成本为
\[
 \sum_t c_t^\top Gc_t+2\sum_t c_t^\top Hc_{t+1}.
\]
任意有限组合非负给 \(G\pm2H\succeq0\)，故 \(\ker G\subset\ker H\)。只在 \(G\) 的正支撑上分解
\[
 G=U D U^\top,\qquad
 2D^{-1/2}U^\top H U D^{-1/2}=V\operatorname{diag}(\lambda)V^\top,\qquad
 B=UD^{1/2}V,\quad |\lambda|\le1 .
\]
设 \(\alpha=\sqrt{1-\lambda^2}\)，固定中央系数后的精确成本为 \(c_0^\top K_m c_0\)，其中
\[
 K_m=A_m+\Gamma,\qquad A_m=B\operatorname{diag}(a_m)B^\top,\qquad
 a_m=\begin{cases}
 \alpha/\tanh((m+1)\operatorname{arctanh}\alpha),&0<\alpha<1,\\
 1/(m+1),&\alpha=0,\\
 1,&\alpha=1.
 \end{cases}                                                               \tag{2}
\]
证明用模坐标 \(x_t=B^\top c_t\)。每一模满足 \(2x_k+\lambda(x_{k-1}+x_{k+1})=0\)，端点 \(x_{m+1}=0\)。两侧相同，置 \(r=-\lambda/(1+\alpha)\)，则 \(x_k/x_0=(r^k-r^{2m+2-k})/(1-r^{2m+2})\)。临界模取 \(r^k(1-k/(m+1))\)，零邻元模所有非中央项为零。将解代回成本只剩中央 \(1+\lambda x_1/x_0\)，即 (2)。中央为零时按线性延拓。故
\[
 A_\infty=B\operatorname{diag}(\alpha)B^\top .
\]
临界模取有限斜坡的极限，可无最优有限长度。正定时它等于 \((G-2H)\#(G+2H)\)。关于几何均值与低秩边界可对照[矩阵均值文献第 2 节](https://arxiv.org/pdf/1007.5494#page=3)。这里从原时间二次型直接取下确界。若 \(G-2H=\operatorname{diag}(1,0)\)，\(G+2H\) 为二阶全 1 阵，两模都临界，\(A_\infty=0\)。直接把第一矩阵的逆换成伪逆代入正定公式会给错误答案。

记 \(K=A_\infty+\Gamma\)。若 \(c^\top Kc=0\)，可使相应证人平方范数趋零，故 \(j^\top c=0\)。对真数据必有 \(j\in\operatorname{ran}K\)，证书上确界为
\[
 \mathcal V(K)=\sup_c(2c^\top j-c^\top Kc)=j^\top K^\dagger j .
\]
否则输入不相容，程序拒绝。对没有掩码的 \(A_\infty\)，同理只给原时间得分的投影。作为成本下界时可给掩码证书上限。不可把未掩码最优值直接加到原行。核查中对称成本相对秩阈值 \(10^{-11}\)，白化端点在 64 倍机器精度内视为临界。靠近阈值的输入应提高精度，并检查秩稳定性。工作区间的有理验证不依赖浮点伪逆。

## 3　扩词增加两份能力

令 \(O\) 为旧词，\(N\) 为新增词。先只允许旧词出现在所有时间层，成本为 \(K_0=A_\infty(G_{OO},H_{OO})+\Gamma_{OO}\)。再允许新词出现在非中央层，此时中央旧词成本为 \(K_{OO}\preceq K_0\)。最后释放中央新词。设
\[
 W_Q=\binom{-K_{OO}^\dagger K_{ON}}{I},\quad
 R=W_Q^\top K W_Q,\quad r=W_Q^\top j .
\]
正半定性给 \(\operatorname{ran}K_{ON}\subset\operatorname{ran}K_{OO}\)。故 \(W_Q\) 与旧中央块正交，\(R\succeq0,\ r\in\operatorname{ran}R\)。分块配方得
\[
 \boxed{\ \mathcal V(K)-j_O^\top K_0^\dagger j_O
 =j_O^\top(K_{OO}^\dagger-K_0^\dagger)j_O+r^\top R^\dagger r.\ }               \tag{3}
\]
第一项按两个变分空间嵌套非负，第二项只计新增中央响应。对重复词，两项可以同时为零。取 \(G=I_2,\ H_{12}=H_{21}=.3,\ H_{11}=H_{22}=0,\ \Gamma=0,\ j=(1,0)\)，第一项为 \(1/4\)，第二项为零。这个例子检出把全部提升记在中央新词名下的错误。若重分配方式因词库改变，要先保证两边使用同一嵌套构造。

**只有成本上下界时。** 假设单个新增词，\(0<K_-\preceq K\preceq K_+\)。记 \(M=(K_-^{-1}+K_+^{-1})/2,\ D=(K_-^{-1}-K_+^{-1})/2\)。\(K^{-1}\) 恰可写为 \(M+D^{1/2}T D^{1/2}\)，\(T\) 为对称收缩。在 \(D\) 的值域上归一即可，包括奇异的 \(D\)。新增坐标为 \(e\)，则 \(R=1/(e^\top K^{-1}e)\)，\(r=j^\top K^{-1}e/(e^\top K^{-1}e)\)。求根
\[
 (j-be)^\top M e\ \pm\ \sqrt{(j-be)^\top D(j-be)\ e^\top D e}=0
\]
得到遍历整个矩阵区间时 \(r\) 的两个极值。因为对称正交反射能把任一单位向量送到另一单位向量，故双线性项的两个端点均能达到。分母有正下界，两个极值函数严格递减。实际 Wilson 成本可以只占此矩阵区间的一部分。分别围出的 \(R\) 与 \(r\) 用于外包增益，不能要求它们同时达到极值。

## 4　共币、双中心与单边控制的组合

对单个中央组合写 \(A_e\)，\(\rho_e=(p_e^++p_e^-)/2,\ d_e=(p_e^+-p_e^-)/(p_e^++p_e^-)\)。共享方向币的噪声 \(U_c=\sum_e(I_e/\rho_e-1)A_e\) 的成本是
\[
 E\sum_e(\rho_e^{-1}-1-d_e^2)A_e^2+E(\sum_e d_e A_e)^2 .
\]
后一平方包括全部异边。给除选中中央链接外的原场 \(\mathscr Y\)，六钉条件热浴独立。把单中心项按 \(\rho_e\) 重权，双中心项则先将两端贡献相加后按 \(h_{ef}\) 重权，记噪声 \(U_Y\)，成本 \(\Gamma_Y\)。它和 (1) 使用不同的条件信息。

**从归档读出整墙罚项的下界。** 沿用[双边切向估计](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/k2-adjacent-product-2026-12-03)的记号，对每个支撑 \(ef\)，给墙后以 \((u-\bar u)^\top A(v-\bar v)\) 作试词。令 \(C,C'\) 为两坐标协方差，\(D,D'\) 为切平面投影的条件均值。分部积分给成本 \(K_b=C\otimes C'\)，配对算子 \(L_b=D\otimes C'+C\otimes D'\)。因
\(L_bK_b^{-1}L_b-4D\otimes D'=(D\otimes C'-C\otimes D')K_b^{-1}(D\otimes C'-C\otimes D')\succeq0\)，
双中心成本至少为相应混合导数切向平方的 \(4/V\) 倍。**先逐墙乘非负的 \(1/h_{ef}-1\)**，再平均得到
\[
 L_{\rm pair}=T_{\rm hit}-T_{\rm raw}\preceq\Gamma_* .
\]
两项来自同一被积函数，磁面单边词对应的行列为零。一般两个下界不能这样相减。

**可实现的改进。** 给定 \(\mathscr C\) 固定除该色 \(t=\pm1\) 空间链接外的原场。置 \(D_e=A_e-E[A_e\mid\mathscr C]\)，\(\Delta=E(\sum_e D_e)^2\)。邻边条件独立，各 \(D_e\) 彼此正交。共享币噪声可另投影掉
\[
 W_c=\sum_e(I_e/\rho_e-1)D_e,\qquad
 B=E W_c W_c^\top=\Delta_{\rm coin}-\Delta,\quad
 \Delta_{\rm coin}=E\sum_e E[D_eD_e^\top\mid\mathscr C]/\rho_e .
\]
上式用向量版 \(A_e\)。\(W_c=U_c-E[U_c\mid\mathscr C,L]\)，它对原场及 \(\mathscr B\) 条件均值均为零。直接修正 \(U_c\) 得 \(\Gamma_c-B\)。

现只抽取单边词集合 \(I\)，本次数值用 \(I=\{M\}\)。给 \(\mathscr Y,L\) 后，\(W_{c,I}\) 仍是中央单坐标函数之和，因为相邻层单边热浴的场只通过本列中央边变化。\(U_c-U_Y\) 只有双中心项，故 \(E[U_YW_{c,I}^\top]=B_{\bullet I}\)。投影消去 \(W_{c,I}\) 得新罚项
\[
 \boxed{\quad L_{\rm pair}\preceq\Gamma_*\preceq
 \Gamma_{\rm mix}=\Gamma_Y-B_{\bullet I}B_{II}^\dagger B_{I\bullet}
 \preceq\Gamma_Y.\quad}                                                       \tag{4}
\]
只取单边子块避免重复结算。所有修正保留整份原场均值，均可接到 (2)。双边词的相同操作需要额外的交叉读数。公平号对照里新控制严格节省 \(5/48\)。

## 5　邻片积分后重新消元

给 \(W\) 及所有偶层选中空间边，奇层各选中链接独立。记这个条件投影为 \(\Pi\)。对 \(S_{2t}\)，\(\Pi S_{2t}\) 正是移去相邻两层的条件均值。对 \(S_{2t+1}\)，\(\Pi S_{2t+1}=0\)。保持原掩码噪声 \(U\) 不变，证人取 \(\sum c_t^\top\Pi S_{2t}+c_0^\top U\)。非中央条件均值、中央 \(g\) 和响应 \(j\) 保持，因为投影信息包含 \(W,X\)。原场与掩码噪声仍正交。

记 \(D=G-\Delta,\ C=E[(I-\Pi)S_0((I-\Pi)S_2)^\top]\)。时间反射使 \(C\) 对称。奇层条件独立使残差只在共用奇层时配对。因此偶层投影得分的相邻成本是 \(-C\)，更远为零。正确消元为 \(A_\infty(D,-C)+\Gamma\)。残差 Gram 自身满足 \(\Delta\pm2C\succeq0\)。若 \(\Delta\preceq rD,\ r<1\)，则在 \(D\) 支撑上 \(F=D^{-1/2}\Delta D^{-1/2},\ X=2D^{-1/2}CD^{-1/2}\) 有 \(-F\preceq X\preceq F\)。写 \(X=F^{1/2}TF^{1/2}\)，\(T\) 是对称收缩，得 \(X^2\preceq rF\)，所以
\[
 D-\frac{r}{1+\sqrt{1-r^2}}\Delta
 \ \preceq\ A_\infty(D,-C)\ \preceq D .                                     \tag{5}
\]
由此只需归档里的 \(\Delta\) 即可包住所有剩余时间层。精确点值还需要共用奇层的 \(C\)。

可逆公平号链一步相关 \(3/5\)，令 \(S_t=X_t-(15/34)(X_{t-1}+X_{t+1})\)。有 \(G=8/17,\ H=-60/289,\ \Delta=900/4913,\ C=450/4913\)。投影前后全时间成本同为 \(64/289\)。若从旧最优值减去 \(\Delta\) 会重复计费。若将 \(G\) 换成 \(D\) 却沿用 \(H\)，甚至会出现不定矩阵。
