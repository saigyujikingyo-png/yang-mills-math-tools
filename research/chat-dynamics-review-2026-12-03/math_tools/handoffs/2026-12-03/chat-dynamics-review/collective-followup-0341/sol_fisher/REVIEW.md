# 原 Wilson 真空的规范方向得分控制与有限散度证书

在有限空间盒的普通时间真空中，**可以沿规范轨道改变完整得分，同时逐点保留它的中央条件均值**。对一组原 Wilson 集体场，条件 Fisher 的规范块给出显式的矩阵降价。上一轮矩形余因子场可用单臂均值和活动边端点的相邻星，在每个固定正耦合上严格降低整张成本矩阵。只用局部 Wilson 作用的另一实现，在明确的小耦合区间还有与盒大小无关的降价下端。加权散度的高 Haar 模另有一个全方向显式右逆试场，有限盒的其余要求可以写成有限低模残差。共同物理尺度上的低模响应仍需估计。

## 1. Fisher、完整成本与 Bernstein 核对

以 [COL-01](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3c85acf919d9da3eb99f232b8b5387fcf49ab72c/research/frontier-method-distillation-2026-12-03/collective-dynamics-0315/ONE-ARM.md) 的正时间规范转移作有限盒代表。中央片为 \(M=(S^3)^{\mathcal E}\)，Haar 为 \(dx\)，\(T=M_{\rm sp}KM_{\rm sp}\)，\(K(x,y)=e^{\beta\sum_e x_e\cdot y_e}\)，\(M_{\rm sp}=e^{\beta S_{\rm sp}/2}\)。归一正 Perron 向量 \(\psi\) 给出 \(\pi=\psi^2 dx\) 及条件臂 \(P_x\)。以下物理结论取规范不变态，并沿用原普通时间 Wilson 真空的转移识别。局域环与基本面使用无周期折叠的原几何。

沿 \(x\) 的测地线，速度 \(A\) 的电力为 \(F_A=\beta\sum_e A_e\cdot Y_e\)，加速度为 \(-|A_e|^2x_e\)。设 \(\Gamma_x(A,B)=\operatorname{Cov}_{P_x}(F_A,F_B)\)。Perron 方程 \(\psi=M_{\rm sp}Z/\lambda_0\) 给

\[
\operatorname{Hess}(-\log\pi)=H_0-2\Gamma,\qquad
H_0=-\beta\operatorname{Hess}S_{\rm sp}
      +2\beta\,\operatorname{diag}_e E_{P_x}(x_e\cdot Y_e)I_e .
\]

空间每面二阶导的绝对值至多 \((\sum_{e\in p}|A_e|)^2\)，每边四张空间面，故 \(H_0\preceq18\beta I\)。给定相邻两片后，中央作用为 \(\beta S_{\rm sp}+\beta\sum_e x_e\cdot(Y_{-,e}+Y_{+,e})\)，负 Hessian 上端同为 \(18\beta I\)。

设 \(\mathscr D A=-\operatorname{div}_\pi A\)。光滑中央场 \(A\) 的完整得分 \(S_A=-\operatorname{div}_{\rho(\cdot\mid Y_-,Y_+)} A\) 在固定两邻片的条件律下中心化。给定 \(X=x\) 时两臂独立，所以 \(Y_A=E[S_A\mid X]=\mathscr D A\) 及

\[
\begin{aligned}
C(A,B)&=E[S_A S_B]
 =\langle \mathscr D A,\mathscr D B\rangle_\pi+2E_\pi\Gamma_x(A,B),\\
C(A,A)&=E_\pi\big[\operatorname{tr}((\nabla A)^2)+(2I+H_0)(A,A)\big].
\end{aligned}
\tag{1}
\]

第二行可固定邻片对加权散度平方分部积分。把 \(-A^i\nabla_i\operatorname{div}_\mu A\) 中的二阶导换成 \(-A^i\nabla_j\nabla_i A^j\) 时得到 \(+\operatorname{Ric}(A,A)\)。再作加权积分分部时，权的一阶项消去，留下 \((\nabla_j A^i)(\nabla_i A^j)+\operatorname{Hess}(-\log\mu)(A,A)\)。在 \(\pi\) 上算 \(\|\mathscr D A\|^2\) 同样成立，其中 Hessian 的 \(-2\Gamma\) 与第一行的 \(+2\Gamma\) 恰好抵消。令 \(m_\beta=18\beta+2\) 与 \(Q_\beta(A)=E_\pi[\|\nabla A\|_{\rm HS}^2+m_\beta|A|^2]\)。若二形式范数按 \(i<j\) 求和，则

\[
Q_\beta(A)-C(A,A)
 =E_\pi\big[\|d(A^\flat)\|^2+(18\beta I-H_0)(A,A)\big]\ge0.
\tag{2}
\]

式 (1) 和 (2) 对每个列组合成立，故都是全矩阵比较。固定右不变方向 \(X_v\) 的 Haar 散度为零，流为逐链接测地线，带 \(g^2\) 的分部积分给
\(\int g^2 X_v^2\log\pi=-\|g X_v\log\pi+X_vg\|^2+\|X_vg\|^2\)。
与 \(\operatorname{Hess}(-\log\pi)=H_0-2\Gamma\) 合并即得上游的
\(E_\pi[g^2\Gamma(X_v,X_v)]\le9\beta\|v\|^2\|g\|^2+\frac12\|X_vg\|^2\)。
对任意集体方向，\(\langle A,\nabla Pf\rangle_\pi=E_\pi\operatorname{Cov}_{P_x}(f,F_A)\) 再由条件和全局 Cauchy–Schwarz 给
\(2P B_\beta P\preceq I-P^2\)。
以上先按实函数写，复列取 Hermitian 极化。在 \(\beta=0\) 时 \(P\) 在非真空上为零，使用 \(P^{-1}\) 的有限 \(H\) 能带公式限于正谱。

[WEIGHTED-BERNSTEIN](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3c85acf919d9da3eb99f232b8b5387fcf49ab72c/research/frontier-method-distillation-2026-12-03/dynamics-perimeter-bernstein-1204/WEIGHTED-BERNSTEIN.md) 的单链接常数通过以下重算。角谐波阶 \(l\) 的一元权为 \((1-x^2)^{l+1/2}e^{rx}\)，电倾斜的额外乘法项为 \(+rlx\)。径向首一正交基的次首项系数满足 \(b_{n+1}=b_n-\alpha_n\)，\(|b_n|\le n\)。对称三对角矩阵的上邻项为 \(rn\sqrt{h_{n+1}/h_n}\)，对角项为 \(n(n+2l+2)+r[-b_n+n\alpha_n]\)，而首一极小化给 \(h_{n+1}\le h_n\)。对角定价与 \(rlx\le rl\) 合并，得到 \(D(D+2)+4rD\)。条件冲突图的中央空间边度数至多 12，色内给定外部为原独立倾斜球，\(r_e\le6\beta\)。张量总次数预算给 \(D(D+2)+24\beta D\)。单色释放的条件方差被整中央释放支配，再作颜色平均，产生至多 13 的因子。Haar 正交运动标架的连接系数反对称，平方求和额外贡献 \(2\|\nabla f\|^2\)，与 Bochner 的 Ricci 项衔接为上游的 \(18\beta\) 额外项。

整中央创新的两墙比较有直接证明。令 \(z=(I+P^2)^{-1}Pw\)，取 \(z(X_{-1})+z(X_1)\) 作投影的一维试向量。原外部域包含两壁，故对 \(w(X_0)\) 的外部投影平方至少 \(2\langle w,P^2(I+P^2)^{-1}w\rangle\)，整中央创新至多 \((I-P^2)/(I+P^2)\)。此处的条件域和 \(\pi\) 都是同一原真空。[COMMON-TRUNK](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3c85acf919d9da3eb99f232b8b5387fcf49ab72c/research/frontier-method-distillation-2026-12-03/dynamics-perimeter-bernstein-1204/COMMON-TRUNK.md) 的低带单链接读法及共享基本表示约束与此相容。应用 Bernstein 时仍须为原波函数支付真实的微观总次数或近似误差。

## 2. 沿规范轨道控制完整得分

记 \(\mathcal G=SU(2)^{\mathcal V}\)。取李代数单位四元数度量。每边从 \(s(e)\) 到 \(t(e)\)，规范作用及其无穷小算子为

\[
(gx)_e=g_{s(e)}x_e g_{t(e)}^{-1},\qquad
(\mathcal K_x\eta)_e=\eta_{s(e)}x_e-x_e\eta_{t(e)}.
\tag{3}
\]

若 \(\eta(gx)=\operatorname{Ad}_g\eta(x)\)，则 \(Z(x)=\mathcal K_x\eta(x)\) 光滑时为规范协变的轨道切场，且

\[
\operatorname{div}_{dx}Z=0,\qquad \mathscr D Z=0 .
\tag{4}
\]

逐点证明可写 \(Z=\sum_{v,a}\eta_v^a K_{va}\)，其中 \(K_{va}\) 是规范作用的 Haar 保持基本场，各自的 Haar 散度为零。协变性给 \(K_{va}\eta_v=[t_a,\eta_v]\)，其在 \(t_a\) 上的系数为零，因为内积在伴随作用下不变。故 \(\sum_{v,a}K_{va}\eta_v^a=0\)。\(\pi\) 规范不变，又有 \(Z\log\pi=0\)。对于直接给出的任意光滑规范协变轨道切场，也可用 \(\operatorname{div}_\pi Z\) 为规范不变函数且与全部光滑规范不变函数配对为零来证明 (4)。固定邻片后的中央作用仍含时向力，\(S_Z\) 可有非零方差。

\(K(gx,gy)=K(x,y)\)，\(M_{\rm sp},\psi\) 规范不变，故 \(P_{gx}=g_\# P_x\) 与
\(\Gamma_{gx}(g_*A,g_*B)=\Gamma_x(A,B)\)。同时
\(\mathcal K_{gx}\operatorname{Ad}_g=g_*\mathcal K_x\)。
对任意有限规范协变场表 \(A\)，每个 \(x\) 上设

\[
D_x=\mathcal K_x^*\Gamma_x\mathcal K_x,\qquad
J_x=\mathcal K_x^*\Gamma_x A(x),\qquad
R_{x,\epsilon}=(D_x+\epsilon I)^{-1},\qquad
A_\epsilon=A-\mathcal K_x R_{x,\epsilon}J_x,\quad \epsilon>0.
\]

正则逆在轨道秩变化处也光滑，协变性随矩阵共轭保持。由 (4) 得到 \(Y_{A_\epsilon}=Y_A\) 逐点成立。因此原场的中央 \(G=E[Y_A^*Y_A]\)、任意真实目标 \(W\) 的响应 \(Y_A^*W\) 及其旧面条件版本都保持。完整成本的精确改进为

\[
\boxed{C_A-C_{A_\epsilon}
=2E_\pi\!\left[J_x^*(R_{x,\epsilon}+\epsilon R_{x,\epsilon}^{\,2})J_x\right]\succeq0.}
\tag{5}
\]

因为 \(J_x\) 在 \(D_x\) 的值域内，\(\epsilon\downarrow0\) 时右端单调趋向 \(2E_\pi[J_x^*D_x^\dagger J_x]\)。这是条件 Fisher 度量下逐点轨道最小成本的下确界。每个正 \(\epsilon\) 都已有合法光滑场。极限本身的光滑性需要另证。对于 \(\beta>0\)，\(P_x\) 具有满支撑光滑正密度，非零切向 \(A\) 给非恒定的 \(F_A\)，故 \(\Gamma_x\) 正定。此时 \(\ker D_x=\ker\mathcal K_x\)。例如所有链接为单位元时，共同站点旋转属于核。\(\beta=0\) 时 \(\Gamma=0\)。

对具有完整三片时间支架的得分，原 [两频定理](../../creative-0026/conditional_response/REVIEW.md#3-两频配对给更紧的物理成本) 的价格 \(M_b=G+(C-G)/b\) 随 (5) 减少，\(b\ge2\)。轨道场消去中央片的所有规范不变量，因而保留原矩形 \(a_i=JV_i\) 的旧基本面切向性和中央响应。若旧域还钉住活动边外的中央链接，轨道场可能改变这些链接，原旧域的完整条件零均值需改按实际支撑核对。正则逆版本可以读整个片。窄观察带的可读性、端点控制的新相邻时间成本和 \(\epsilon\) 相关导数预算各自仍需验证。

### 用真实单臂均值执行规范控制

写 \(m(x)=E_{P_x}[Y]\)，并把 (3) 中的 \(\mathcal K\) 按同一公式线性延伸到环境四元数。为在 \(y\) 上分部积分，固定 \(x,\eta,A(x)\)。令 \(X_\eta^Y\) 沿 \(y\) 作同一固定无穷小规范变换。臂的边界因子 \(M_{\rm sp}(y)\psi(y)\) 规范不变，且该生成元在 Haar 下保散度。生成元在每个环境四元数上的作用是反对称线性算子，故

\[
X_\eta^Y\log P_x(Y)=-F_{\mathcal K_x\eta}(x,Y),\qquad
E_{P_x}F_{\mathcal K_x\eta}=0.
\]
对 \(F_A\) 再分部一次，得到规范方向的协方差恒等式
\[
\Gamma_x(A,\mathcal K_x\eta)=E_{P_x}[X_\eta^Y F_A]
                         =\beta\langle A,\mathcal K_{m(x)}\eta\rangle,\qquad
J_x=\beta\mathcal K_{m(x)}^*A,\quad D_x=\beta\mathcal K_{m(x)}^*\mathcal K_x.
\tag{6}
\]

因此式 (5) 只需真实单臂的逐边条件均值。\(D_x\) 站点矩阵元在两个站点无共同边时精确为零。由于 \(|m_e|\le1\) 且站点度数至多六，\(\|\mathcal K_m\|^2,\|\mathcal K_x\|^2\le12\)，故 \(0\preceq D_x\preceq12\beta I\)。当 \(\beta>0\) 时，可直接使用固定步的显式场
\[
\widetilde A=A-\frac{1}{12\beta}\mathcal K_x J_x,\qquad
\boxed{C_A-C_{\widetilde A}\succeq
                 \frac{1}{6\beta}E_\pi[J_x^*J_x].}
\tag{7}
\]
展开轨道控制后的 \(\Gamma\) 二次型即可得式 (7)，其中下降的一次项为 \(4tJ_x^*J_x\)，二次项至多 \(24\beta t^2J_x^*J_x\)，\(t=1/(12\beta)\)。该更新保持 \(Y\) 并避免矩阵求逆。\(J_x\) 的非零站点只在 \(A\) 的几何支撑的端点上，因而 \(\widetilde A\) 的切向支撑只扩相邻星。在未固定时间规范的原律中，邻片链接须沿原时键运回中央片的站点标架再取均值。真实 \(m(x)\) 仍给定整片，原来的空间条件读取限制须另外处理。

跨全表核查式 (7) 只需在真实 \(\pi\) 下估计 \(E[J^*J]\)。给定同一 \(X\) 独立生成两个真实单臂，将 \(Y_e\) 代入式 (6) 的线性 \(J\) 公式。两份结果的 Hermitian 交叉 Gram 对 \(E[J^*J]\) 无偏。用同一臂的自平方会加上条件噪声。有限样本下界仍须付真实条件臂生成和误差认证。

若只有光滑规范协变的候选 \(\widehat J\)，以 \(\widehat J\) 替换式 (7) 场定义中的 \(J\) 仍保留 \(Y\)。同一矩阵配方给
\[
C_A-C_{\widetilde A(\widehat J)}\succeq\frac{1}{6\beta}
 E_\pi[J^*J-(\widehat J-J)^*(\widehat J-J)].
\]
因此可以先冻结一个候选控制，再在真实单臂上认证联合误差。固定 \(X\) 的两份独立单臂交叉也能无偏读取该误差 Gram。

### 原 Wilson 匹配余因子场的严格下降

对任何固定 \(\beta>0\)，若 \(A\) 支撑在匹配上，则对于活动边 \(e\)，其起点在 \(J_x\) 中只含这条 \(A_e\) 的贡献，等于 \(\beta\operatorname{Im}(A_e\overline{m_e})\)。若 \(g_e(x)=x_e\cdot m_e(x)\neq0\)，该贡献为零强制 \(A_e=0\)。原因是 \(A_e\overline{m_e}\) 为实数时 \(A_e\) 平行 \(m_e\)，而 \(A_e\perp x_e\)。

在固定其余 \(x_f\) 时，取 \(x_e=q\) 或 \(-q\)，令 \(T_q=q\cdot Y_e\)。臂条件律是同一满支撑正基底的 \(\pm\beta T_q\) 倾斜，故
\[
g_e(q)+g_e(-q)
   = E_{+\beta}T_q-E_{-\beta}T_q
   =\int_{-\beta}^{\beta}\operatorname{Var}_{r}(T_q)\,dr>0.
\]
有限片的 \(g_e\) 是解析函数，因为 \(m_e\) 是紧域指数核的积分之比，分母严格正。它的非零集稠密且开。有限活动边同时满足 \(g_e\neq0\) 的开集与余因子联合 \(J\neq0\) 的开集相交。在交集上，任意非零列组合 \(A_c\) 有至少一个非零活动分量，因此 \(J_xc\neq0\)。\(\pi\) 严格正，所以 \(E[J^*J]\) 正定。式 (5) 与 (7) 均在**每个固定正耦合**下严格降低原余因子表的全矩阵成本。该论证给有限盒的严格性，统一量级还需边际均值或协方差的定量下端。

### 只用原局部作用的显式小耦合下端

上一轮 [矩形余因子几何](../../sol-exploration-0217/sol_fibre_operators/REVIEW.md) 的活动边为同一高度起点的平行 \(z\) 边，在中央图上构成匹配。对任意支撑于该匹配的规范协变场 \(A\)，取 \(Z=\mathcal K_x\mathcal K_x^*A\)。由每个活动端点只有一条活动边、四元数左右乘为等距以及站点度数至多六，得到

\[
|\mathcal K_x^*A|^2=2|A|^2,\qquad
\langle A,Z\rangle=2|A|^2,\qquad |Z|^2\le24|A|^2 .
\tag{8}
\]

记 \(S\) 为全部与活动边端点相邻的中央空间边。它包含 \(A,Z\) 的切向支撑，大小不随空间盒变化。为控制 \(P_x\) 下的 \(Y_S\) 边际，再给定时二片以及时一片的 \(S\) 外。\(Y_S\) 的原 Wilson 条件密度相对于乘积 Haar 介于 \(E_\beta^{-1}\) 与 \(E_\beta\)，其中 \(E_\beta=e^{12\beta|S|}\)。因为至多 \(6|S|\) 张基本面触 \(S\)，其半迹在 \([-1,1]\)。对所固定的变量积分保留密度区间。对任意 \(F(Y_S)\) 先比较 \(E|F-c|^2\)，再对常数 \(c\) 取最小值。在 Haar 下四元数坐标协方差为 \(I/4\)，故逐 \(x\) 有

\[
\frac{1}{4E_\beta} I \preceq \Gamma_x|_S/\beta^2 \preceq \frac{E_\beta}{4}I,\qquad \beta>0.
\tag{9}
\]

若 \(E_\beta-1\le1/\sqrt{24}\)，式 (8) 和 (9) 给
\(\Gamma(A,Z)\ge\beta^2|A|^2/4\) 与 \(\Gamma(Z,Z)\le 6\beta^2E_\beta |A|^2\)。
取 \(s=(24E_\beta)^{-1}\)，由式 (1) 对每个列组合得

\[
C_A-C_{A-sZ}\succeq
\frac{\beta^2 s}{2}E_\pi[A^*A].
\tag{10}
\]

一个便于核查的有理版本为 \(0<\beta\le1/(96|S|)\) 与固定 \(s=7/192\)。此时 \(E_\beta\le8/7\) 且 \(24(E_\beta-1)^2<1\)，式 (10) 仍成立。对原 \(a_i=JV_i\)，联合 Jacobian 的非零开集使所有非零常系数的场组合在同一开集非零，\(E_\pi[A^*A]\) 正定。故该区间内完整成本矩阵严格下降。该计算只用原 Wilson 的局部条件律与固定星邻域，给出的耦合区间很小。

对原固定余因子表，式 (7) 可直接检验一般耦合上的降价。对原 \(C\)、早先相对 \(\mathbb E[J^2]\) 的价格和新降价，应比较各自合法的全矩阵证书。式 (10) 的下降量依赖旧场范数，当前没有对晚态同源 Gram 的共同相对下界。

### 正可逆的有限模型与轨道退化

在两个 \(SU(2)\) 自环上取纯电转移，磁作用取零，单站点作共同共轭。有限盒 Perron 向量恒定，\(\pi\) 为 Haar，\(P\) 对称、正 Markov 且核严格正。正性来自 \(e^{\beta x\cdot y}\) 的幂级数，每项是对称张量内积核。令 \(w=x_0\) 为第一环实部，\(A=\nabla w+Z\)，以 \(\eta=\operatorname{Im}x\) 生成 \(Z=(0,[\operatorname{Im}x,y])\)。\(\Gamma=\gamma I\)，\(\gamma=\beta E_{P_x}[x\cdot Y]\) 对 \(\beta>0\) 为正，因为倾斜对 Haar 的偶分布偏向正坐标。这里 \(\nabla w\) 与全部轨道方向正交，\(E|Z|^2=3/2\)，\(\mathscr D A=3w\)。所以校正前后 \(G=9/4\)，\(C\) 从 \(9/4+(9/2)\gamma\) 下降到 \(9/4+(3/2)\gamma\)。两个环的虚部共线时，对应旋转轴留在 \(\ker D_x\)。该模型给可精确检查的退化和成本。原 Wilson 固定场的严格下降由式 (7) 证明。

## 3. 散度 inf-sup、压缩与有限残差

取加权 \(H^1\) 规范协变场空间 \(\mathcal K_\beta\)，内积为 \(Q_\beta\) 的极化。由式 (1)–(2)，\(\mathscr D:\mathcal K_\beta\to\mathcal H_{\rm phys}\) 为收缩，\(B_\beta=\mathscr D\mathscr D^*\) 为正收缩。若 \(B_\beta w=0\)，则 \(w\) 对所有规范协变光滑场的加权散度正交。先规范平均任意测试场，配对由 \(w\) 的规范不变性保持。因此 \(w\) 的分布梯度为零，连通片上 \(w\) 为常数。这里的场伴随以 \(Q_\beta\) 为内积。在 \(L^2\) 向量场写法中，对应
\(\mathcal L_0=m_\beta I+\nabla_\pi^*\nabla\) 以及 \(B_\beta=\mathscr D\mathcal L_0^{-1}\nabla\)。

完整得分的离时条件中心化令 \(Y_A\) 与 \(I-P\) 的核正交，并使得闭逆二次型可从光滑场延拓。以两频价格 \(C\preceq Q_\beta\) 做算子配方，得到原物理比较

\[
D_b=I-P^b\succeq F_b,\qquad
F_b=b\,B_\beta[I+(b-1)B_\beta]^{-1}
   =b\,\mathscr D[\mathcal L_0+(b-1)\nabla\mathscr D]^{-1}\nabla .
\tag{11}
\]

等号是场端 Schur 计算，可在有界 \(\mathcal K_\beta\) 表示中先证，再译回闭形式。对原有限表 \(W\)，令 \(M_1=W^*B_\beta W,M_2=W^*B_\beta^2 W\)。将变分试向量限于 \(B_\beta^{1/2}W\) 的列空间，得到安全的压缩

\[
W^*F_b W\succeq b M_1[M_1+(b-1)M_2]^\dagger M_1 .
\tag{12}
\]

在 \(b=3\)，归一 \(w=(1,1)/\sqrt2\)，\(B=\operatorname{diag}(1/4,3/4)\) 时，真压缩为 \(7/10\)，先压缩再应用分式给 \(3/4\)，式 (12) 给 \(2/3\)。跨模态权重对实际下界有影响。若在同源有限表上同时证 \(b M_1\succeq kW^*W\) 与 \(M_2\preceq(\sigma/b)M_1\)，式 (12) 给 \(W^*D_bW\succeq k[1+(1-1/b)\sigma]^{-1}W^*W\)。

对光滑实际目标 \(W\)，求有限光滑场表 \(A\)，写 \(\mathcal L_b=\mathcal L_0+(b-1)\nabla\mathscr D\) 与 \(r=\nabla W-\mathcal L_b A\)。所有配对取同一实际 \(\pi\)。用 \(r\) 的 \(L^2_\pi\) Gram 有严格有限双边证书

\[
\begin{aligned}
L&=b\,[W^*\mathscr D A+(\mathscr D A)^*W-A^*\mathcal L_b A],\\
0&\preceq W^*F_bW-L=b\,r^*\mathcal L_b^{-1}r
                  \preceq (b/m_\beta)\,r^*r .
\end{aligned}
\tag{13}
\]

\(Q_\beta\) 及 \((b-1)\|\mathscr D A\|^2\) 给正质量 \(m_\beta\)，故无需另给 Poincaré。有限 Galerkin 最大化联合响应式 \(L\)，驻点使 \(A^*r=0\)。有限表求解只需 Gram，残差上端需真正验证。\(\mathcal L_bA\) 读到边际漂移及其导数，可从一臂条件均值和 \(\Gamma\) 重建。也可只用 \(L\) 作物理下证书，保留残差上端未付。

## 4. 有限盒的全方向右逆判据

该构造用 Haar 的显式谱控制无限多个高模，把其余精度要求集中在有限低模。令 \(U:w\mapsto\psi w\) 为从 \(L^2(\pi)\) 到 \(L^2(dx)\) 的幺正映射，\(Q_\psi\) 为 \(dx\) 下投影到 \(\psi^\perp\)。设 \(L_H=-\Delta_{dx}\) 为 Haar 标量 Laplacian，\(k=\|\nabla\log\psi\|_\infty\)。Perron 方程和每边空间四面、电臂一项给 \(k\le3\beta\sqrt{|\mathcal E|}\)。在 Haar 谱 \([\Lambda,\infty)\)、\(\Lambda>0\) 上，对任意规范不变 \(u_H\) 取

\[
a=\nabla L_H^{-1}u_H,\qquad A_H=\psi^{-1}a,\qquad
U\mathscr D A_H=u_H-\langle a,\nabla\log\psi\rangle.
\tag{14}
\]

梯度和 Haar Laplacian 与规范作用相容。Haar Bochner 恒等式给
\(\|a\|\le\|u_H\|/\sqrt\Lambda\)、\(\|\nabla a\|\le\|u_H\|\)。
\(U\mathscr D A_H\in\psi^\perp\)，所以它对 \(Q_\psi u_H\) 的残差至多 \(k\|u_H\|/\sqrt\Lambda\)。场的 \(Q_\beta\) 范数至多
\(K_H\|u_H\|\)，\(K_H^2=(1+k/\sqrt\Lambda)^2+m_\beta/\Lambda\)。

在 Haar 有限低模规范不变正交基上，验证一个线性场表 \(A_L\)，使
\(\|U\mathscr D A_L-Q_\psi u_L\|\le\epsilon_L\|u_L\|\) 且
\(Q_\beta(A_L)^{1/2}\le K_L\|u_L\|\)。
两个条件都是有限矩阵谱界。对 \(u=\psi w\in\psi^\perp\) 拆 Haar 低高模并相加场表，得到到恒等算子的残差上端
\(\eta=(\epsilon_L^2+k^2/\Lambda)^{1/2}\) 和场代价 \((K_L^2+K_H^2)^{1/2}\)。若 \(\eta<1\)，Neumann 级数修正成正交真空外的全方向右逆，因此

\[
B_\beta|_{\mathbf 1^\perp}\succeq
     \frac{(1-\eta)^2}{K_L^2+K_H^2}\,I .
\tag{15}
\]

这里 Haar 的尺度通过单位 \(S^3\) Laplacian 特征值 \(n(n+2)\) 显式确定，规范投影取子空间。总体右逆仍依赖低模场表实际通过残差与代价。\(k\) 可随链接数平方根增长，控制高模误差可能需要 \(\Lambda\) 至少随 \(\beta^2|\mathcal E|\) 增长。低模表规模及 \(K_L\) 的连续物理尺度仍然是核心障碍。

上曲率单独控制的局限可在紧群上验证。取 \(S^3\) 的共轭不变测度 \(d\pi_t\propto e^{t x_0^2}dx\)，\(\operatorname{Hess}(-\log\pi_t)\preceq2t I\)。取固定奇函数 \(w(x)\)，在 \(|x_0|\ge1/2\) 为两侧符号，导数只支撑于 \(|x_0|<1/2\)。比较 \(|x_0|\ge3/4\) 的 Haar 正测度区域，得到 \(E_{\pi_t}|\nabla w|^2=O(e^{-5t/16})\)，同时 \(E_{\pi_t}w^2\to1\)。由 \(Q_t\ge(18t+2)\|A\|^2\)，该 \(w\) 的 \(B_t\) Rayleigh 商至多 \(O(e^{-5t/16}/(18t+2))\)。这个几何反例检验从上 Hessian 到统一散度下端的推理。

## 5. 复算与未决物理输入

[check.py](check.py) 以有理算术复核正则 Schur 降价及退化块、单臂规范 Ward 符号与显式步、SU(2) 规范协变与纯电 Haar 矩、原 Wilson 小耦合价格常数、场端 Schur 残差、压缩反例和近右逆判据。[results.json](results.json) 保留精确分数。[SOURCES.json](SOURCES.json) 逐项记录阅读范围。复算未运行 Wilson 生产链、真空极限或 Lean。

现有证明适用于同一有限盒普通时间真空的规范不变空间。给特定原晚态实际测到的规范均值控制、目标响应和同源 Gram、规定窄观察带的保持性，以及固定 \(h=ba\) 的共同 \(B_\beta\gtrsim b^{-1}\) 下端仍待建立。轨道降价改进同一物理响应的完整得分价格。它本身不给响应新的下端。
