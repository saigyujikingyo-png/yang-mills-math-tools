# 用有限高斯分箱比较原 Wilson 一步损失和物理时距

## 1. 结论与适用空间

普通 SU(2) Wilson 有限空间，正电耦合 \(\beta\)，任意有限磁耦合。先在这张格上取时间真空。令 \(P\) 为真空归一转移，作用在空间片的规范不变 \(L^2(\pi)\)，\(0\le P\le I\)。记 \(M\) 为空间正向链接数，\(D=4M\)。取一对平衡相邻片 X,Y，按真实时间链接搬到共同标架并作共同 Haar 规范旋转，记旋转后的变量为 \(\tilde X,\tilde Y\)。在[正高斯半步](mixed_gaussian_midpoint.md)上读
\[
 G=\sqrt\beta(\tilde X+\tilde Y)+N,\qquad N\sim N(0,I_D).
\]
给定 G，两个端片条件独立同律。规范不变函数 f 可以从任何标架读取。三片拼接时，每一步的共同 Haar 旋转和高斯噪声须分别独立，不能把带色坐标的传播算入物理谱。

每个坐标将 \([-R,R]\) 切成宽度至多 w 的区间，外侧两条半直线各保留一个标签。令 B 为整个直积标签，\(A f=E[f(X)\mid B]\)，\(Q=A^*A\)。则 Q 是正、自伴、保常量的有限秩 Markov 算子。对所有 f 同时成立
\[
 \boxed{0\le P-Q\le\epsilon(I-P)},\qquad
 \epsilon=\tfrac12\left\{\exp\big[\beta M w^2+
       2D e^{4\beta-(R-2\sqrt\beta)^2/2}\big]-1\right\},\quad R>2\sqrt\beta . \tag{1}
\]
这里的误差单位是同一 f 的一步损失。取整数 \(m>2\)，\(w\le1/\sqrt{m\beta M}\)，
\(R\ge2\sqrt\beta+\sqrt{8\beta+2\log(2Dm)}\)，就有 \(\epsilon\le1/(m-2)\)。用到了 \(e^u\le1/(1-u)\) 于 \(0\le u<1\)。格距和传播阶不另入常数，标签数仍随空间体积快速增长。

## 2. 为什么尾箱也可按损失计费

设潜变量 \(Z=(\tilde X,\tilde Y)\)，\(U=(f(X)+f(Y))/2\)。记 \(m_f(G)=E[U\mid G]=E[f(X)\mid G]\)。由条件独立
\[
 \langle f,(P-Q)f\rangle=E\operatorname{Var}(m_f(G)\mid B),\qquad
 \operatorname{Var}(U\mid G)=\tfrac14 E[|f(X)-f(Y)|^2\mid G].              \tag{2}
\]
先固定标签 b。令 \(k_z(g)\) 为 \(G\mid Z=z,B=b\) 的密度，\(\lambda\) 为 \(Z\mid B=b\) 的律，\(p=\int k_z\,d\lambda\)。若箱内任意两条件密度的亲和度平方至少 \(1/(1+c_b)\)，则
\[
 E[\operatorname{Var}(U\mid G)\mid b]
 =\tfrac12\iint |U(z)-U(z')|^2\left(\int k_z k_{z'}/p\right)d\lambda(z)d\lambda(z')
 \ge \operatorname{Var}(U\mid b)/(1+c_b).
\]
内括号用 Cauchy 和 \(\int p=1\)。全方差分解与 (2) 给
\[
 \langle f,(P-Q)f\rangle\le \tfrac14 E\!\left[|f(X)-f(Y)|^2 E(c_B\mid Z)\right].   \tag{3}
\]
这个式子保留加权坏箱。先拿掉极端观测再按 \(\|f\|^2\) 付绝对误差，会丢掉慢态所需的尺度。任意粗合并可重算 (3)，任意进一步细分则由条件投影单调性直接继承原界。

在区间 I 上记 \(\psi_I(t)=\log\int_I e^{tu-u^2/2}du\)。二阶导数是截断正态方差。有限箱至多 \(w^2/4\)，右半线截断为 \(1+a r-r^2\le1\)，其中 a 为标准化截点，\(r=E[N\mid N>a]\ge\max(a,0)\)。左尾同理。若二阶导数上端为 v，两个均值参数 t,s 的条件密度满足
\[
 -2\log\operatorname{Aff}=\psi_I(t)+\psi_I(s)-2\psi_I((t+s)/2)
 \le v(t-s)^2/4 .
\]
给定 Z 各坐标独立，均值向量差平方至多 \(16\beta M\)，单坐标至多 \(16\beta\)。故 b 有 j 个尾坐标时可取 \(1+c_b=\exp(\beta M w^2+4\beta j)\)。逐坐标付尾概率 \(p_*\le2e^{-(R-2\sqrt\beta)^2/2}\)，有
\(E[1+c_B\mid Z]\le e^{\beta M w^2}(1+p_*(e^{4\beta}-1))^D\le1+2\epsilon\)。
由于 \(E|f(X)-f(Y)|^2=2\langle f,(I-P)f\rangle\)，得 (1)。对复值函数用绝对平方。

## 3. 一个三片矩阵与任意多个时间步

写 \(d_b=\Pr(B=b)>0,\ D_B=\operatorname{diag}(d_b)\)，K 是相邻两步标签的联合概率矩阵。给定共用中央片，两次标签独立同律。故
\[
 R_1=AA^*=D_B^{-1}K,\qquad
 \langle f,Q^n g\rangle=b_f^* R_1^{n-1}D_B^{-1}b_g,\quad
 b_f(b)=E[f(X){\bf1}_{B=b}],\quad n\ge1 .                              \tag{4}
\]
K 可只用三张原片，以每坐标正态分布函数之差的乘积积分给定场的标签概率，再对两步分别做规范平均。这里的 R 连续相乘定义一条辅助链。真实标签序列一般有记忆。对原步的 \(L^2_0\) 谱隙 \(\delta_P\)，记标签链去常量后的隙为 \(\delta_R\)。非零谱相同与 (1) 给
\[
 \frac{\delta_R}{1+\epsilon}\le\delta_P\le\delta_R,\qquad
 \sup_{n\ge1}\|P^n-Q^n\|\le\frac{\epsilon}{\sqrt{1+\epsilon}} .             \tag{5}
\]
第二式令 \(E=P-Q\)，用 \(E\le\epsilon(I-P)\) 和 \(E\le\epsilon(I-Q)/(1+\epsilon)\)。
在 \(\sum_{j=0}^{n-1}P^j E Q^{n-1-j}\) 的双线性配对上先对 E 作 Cauchy，再对 j 作 Cauchy。任一正收缩 S 有 \(\sum_{j<n}S^{2j}(I-S)\le\sum_{j<n}S^{2j}(I-S^2)=I-S^{2n}\)。整个论证不交换 P、Q。四个有理对照均在第 16 步出现 \(P^{16}-Q^{16}\) 的严格负主子式，直接逐幂沿用序关系会错。

## 4. 更紧的物理读法

两个标签之间保留 \(n-1\) 个真实时间步。定义 \(R_n=A P^{n-1} A^*\)，即两次标签的联合律按首标签的概率归一。它与 \(L_n=P^{(n-1)/2} Q P^{(n-1)/2}\) 具有相同的非零谱。由 (1)
\[
 0\le P^n-L_n\le\epsilon P^{n-1}(I-P)\le(\epsilon/n)I.                    \tag{6}
\]
末步是 \(n x^{n-1}(1-x)\le1-x^n\)。在同一有限真空，令 \(p=\|P\|_{L^2_0}\)，\(\ell_n=\|R_n\|_{L^2_0}\)，有
\[
 p^{n-1}[p-\epsilon(1-p)]_+\le\ell_n\le p^n,\qquad
 1-p\ge(1-\ell_n)/(n+\epsilon).                                         \tag{7}
\]
取 P 的近顶向量即可。令 \(n a\to h>0\)。若沿实际格族在同一真空有 \(\ell_n\le1-\eta\)，且 \(\limsup a\epsilon\le c<\infty\)，则有限格物理隙下极限至少 \(\eta/(h+c)\)。若 \(a\epsilon\to0\)，由 (6) 还可得 \(-\log(1-\eta)/h\)。有限盒全谱条件可能被相间慢模破坏。要传到指定真空仍须在同一相上匹配中心化反射配对。也可直接检验
\(D_B R_n-d d^\top\preceq(1-\eta)(D_B-dd^\top)\)，无需选择每个词的方向。

**只追指定源。** n 为 \(2k+1\) 时，\(b_{P^kf}\) 是同源与 k 步后标签的原场配对。对 \(C_j=\langle f,P^j f\rangle\)
\[
 0\le C_{2k+1}-\sum_b|b_{P^kf}(b)|^2/d_b
       \le\epsilon(C_{2k}-C_{2k+1})\le\epsilon C_0/(2k+1).               \tag{8}
\]
在固定正物理时距上，只要输入范数一致有界且 \(a\epsilon\to0\)，这个平方和与原配对有同一极限。若使用一个正缓冲使输入范数有界，要从缓冲后的同一截面定义 k。因 \(e^{-sH}\) 在每个有界低能窗上有正下界，固定物理缓冲不改变低能支撑。每个物理时距先按指定真空的细化、扩盒次序匹配，最后才令物理时距趋无穷。在可数稠密中心化词上，若能把 (8) 的**完整**平方和极限上控为 \(C_f e^{-mt}\) 且有共同 \(m>0\)，正谱给出同一开低能窗空。删标签只给下端。若各词的 \(\pi\) 属混合，须另处理去各相常量与指定相的提取。

**当前可测的必要条件。** 对同一中心化 f 与同一规范处理，单次或多次粗合并后的标签预测都不超过完整读数。故发现一个违例可以排除给定的有限时距预算。要反推谱隙，必须对被省略的箱作统一上控。标签极多，(7) 的动力学谱界和 (8) 的真实长距上端仍开放。任意固定数量标签若无此误差契约可能假报隙，取二态转移的非平凡本征值趋一，合并全部标签会始终给出平凡预测。

## 5. 第 265 阶段的热圆有另一条有限压缩

本节直接使用普通 \(2k\) 层 Wilson 热圆，\(k\ge2\)，各向同性，空间周期至少四。无真空化。将两张相隔 k 步的完整空间片分别按原链接分箱，每个箱是单边球面胞格的直积，每个单边胞格的欧氏弦直径至多 r。共同采用同一套标号。令 J 是两片标签的联合概率矩阵，\(S_{ij}=\sqrt{J_{ij}}\) 逐项开方，\(\hat p=\mathrm{Tr}[(SS^\top)^2]\)。在 \(3\beta r^2<1\) 下有
\[
 \boxed{\quad e^{-2M\beta^2r^2/(1-3\beta r^2)}\,\hat p
        \ \le\ \frac{Z_{4k}}{Z_{2k}^2}\ \le\ \hat p .\quad}              \tag{9}
\]
更一般，四份切片中每份都采用相同的各边直径 \(r_e\) 时，分子 \(M r^2\) 换成 \(\sum_e r_e^2\)，分母 r 仍取最大值。

证明。令 j 为两片联合 Haar 密度。两份副本交换一端前后的密度分别为 \(j(x,y)j(x',y')\)、\(j(x,y')j(x',y)\)。由[原交换式](mixed_paired_spatial_affinity.md)，亲和度是原纯度。按四个箱分解亲和度，每项为粗权的几何均值乘箱内条件亲和度。省去后者得上端。下端只须在每个非空四箱内估计条件亲和度。

固定两副本除四张空间片外的全部链接，包括时间键。交换前后箱内分布各为下列密度的混合
\[
  \nu_b(du)\ \propto\ {\bf1}_{\rm 箱}\,\exp\{S_{\rm mag}(u)+\sum_i b_i\cdot u_i\}\,du,
 \qquad |b_i|\le 2\beta.
\]
每个空间链接恰有两个电钉，且无电面同时含两张切片。磁作用相同。混合权可不同，按任意耦合用逐点 Cauchy 即知亲和度至少为各分量下端。因而只需比较 b 与 b' 两个外场。

沿 \(b+t(b'-b)\) 插值。给定其余边，改变 j 边导致 i 的对数条件密度比振幅至多 \(\beta r_i r_j\)（仅共空间面时），由四元数双线性和正交乘法。对数似然比振幅为 a 的两个概率律，其总变差至多 \(\tanh(a/4)\le a/4\)。例如将似然比限制在两端点，以均值一优化即可。每边最多十二个邻居，故影响矩阵行列和均至多 \(\theta=3\beta r^2<1\)。

给出所用的方差比较。令 \(N=4M\)，K 是箱内均匀随机选一边做条件重抽的算子。单边振幅向量记为 \(\partial g\)。通过对其余边相同、只在一边不同的两状态耦合，有
\(\|\partial Kg\|_\infty\le(1-(1-\theta)/N)\|\partial g\|_\infty\)。
因此对任意中心化有界 g，\(\|K^l g\|_2\le N(1-(1-\theta)/N)^l\|\partial g\|_\infty\)。K 是正交投影的平均，用谱定理和有界函数稠密性得到
\[
 (1-\theta)\operatorname{Var}(g)\le\sum_i E\operatorname{Var}_i(g).
\]
这里的高温条件只在狭小的箱内使用，未对原未分箱的 Wilson 动力学假定混合。

令 \(W=\sum_i(b_i'-b_i)\cdot u_i\)，每项振幅至多 \(4\beta r_i\)。沿全段的对数配分二阶导数为 \(\operatorname{Var}(W)\le16\beta^2\sum_e r_e^2/(1-\theta)\)，已合并四片。弦中点缺口至多此数的八分之一，而缺口恰为负对数亲和度。得到 (9)。即使不使用小箱内混合，逐边揭示时每个条件密度本身的对数振幅至多 \(6\beta r_i\)，两律的似然比振幅至多 \(12\beta r_i\)。条件亲和度至少 \(1/\cosh(3\beta r_i)\)，给备用下端 \(e^{-18\beta^2\sum_e r_e^2}\hat p\)。

**可反驳的目标。** 对数误差预算 \(\delta>0\)，只需 \(r^2\le\delta/(2M\beta^2+3\beta\delta)\)。第 265 阶段的 \(12^3\times6\) 若取 \(\delta=1/1000\)，要求 \(\hat p\ge0.94636\,e^{1/1000}\) 即可过旧纯度目标。若某个更粗的真实直方图已使 \(\hat p<0.94636\)，就可直接排除这个有限盒目标。没有从 24 个根估计完整联合直方图。稀疏表的空格不能按概率为零处理。该式只控制离散化，采样、扩盒和物理动力学仍需证明。
