# 第 267 轮　一条横底、两条横底与整墙信息的共同投影

2026-12-28，式号 FRG。[单底推导 S1–24](math_tools/handoffs/2026-12-15/physical-ribbon267/Single.md) · [多钉森林](math_tools/handoffs/2026-12-15/physical-ribbon267/FOREST.md) · [单路对照](math_tools/handoffs/2026-12-15/physical-ribbon267/PATH.md) · [固定底反射检验](math_tools/handoffs/2026-12-15/physical-ribbon267/RP.md) · [来源与复算](math_tools/handoffs/2026-12-15/physical-ribbon267/INPUT.md)

**主结论。** 一堵整墙是固定 \(x\) 处绕满 \(t,y,z\) 的全部切向原键。沿普通全尾有界支，只给一条完整横底，或给两条分离的完整横底。在这些记录下读两堵整墙的条件信息密度。先在每一固定宽度的真圆上取物理星限，再放开全部有限信息门槛，最后缩宽。高分概率随横周变化恰有一份共同的带标记热迹。标记是横向热空间上一只支集投影，依赖底的时间布局。没有预设它与热流对易。

* [S13–17](math_tools/handoffs/2026-12-15/physical-ribbon267/Single.md) 的投影构造适用于任意有限条底。沿 [GLR1–3](math_tools/handoffs/2026-12-15/physical-gallery266/README.md) 另加正峰与全首簇信号消失时，单底在任意固定横周有严格正的逃逸下端。[EC31](math_tools/handoffs/2026-12-15/physical-gap208/README.md) 的入口取 \(h\ge2\)，[STR46](math_tools/handoffs/2026-12-15/physical-strain242/README.md) 取两底和一条开时间臂。这里一条底即可，墙绕满时间圆这一点要保留。
* 至少两底时任选相邻两时刻，间隔任意固定 \(0<h<s\)。不加正峰或信号条件，低分质量至多为 [LZG4–10](math_tools/handoffs/2026-12-15/physical-lozenge265/README.md) **单列活动组**的首部热权。两个以上不交正列合成一列时，整个组都要进入高分下端。FRG12–17 给按热核纤维求出的更细量。
* 在 GLR 合取下，一底和任意有限多底允许同轮混用，底时刻、各底间距、横位置任取固定有限菜单。对菜单取下确界仍有严格正下端。见 FRG18–24。未知这批高分是否足以覆盖横向每一个首分量。
* 若只给稀疏原键表，短回路的分布成为一项必要条件。若对典型已给两底直接套用逐底反射正性，则存在模一检验，其期望趋于 \(-1\)。这两项只用了各自指明的 Wilson 输入。

## 1　几何、测度和限序

同 [LZG1–3](math_tools/handoffs/2026-12-15/physical-lozenge265/README.md) 与 [RFL1–4](math_tools/handoffs/2026-12-15/physical-glide264/README.md)。普通各向同性四维基本表示 \(SU(2)\) Wilson 作用，正向原键概率 Haar，反向键取逆，每张正面取 \(1-\operatorname{ReTr}U_p/2\) 一次，作用乘同一 \(\beta\)。积分真实时间键，保留 Gauss 全迹、整数重数、通量和动量。沿同一裸史、指定相与共同四体积扣除，假定普通全尾 S1 有界支，标准空间 \(4,8,32\) 单位热长的热概率 \(p_j\) 满足 \(X=(\sum_j p_j^2)^{-1}=O(1)\) 和 \(X\sum_j p_j(Xp_j-1)^2=O(1)\)。额外 GLR 合取只在明列处使用。量长单位 \(2^j u_0\)，取
\[
 (t,x,y,z)=(s,L,8,32),\qquad
 \mathcal Z=\operatorname{Tr}T_s^L=\operatorname{Tr}S_L^s,\quad
 B_d=e^{-\alpha_s d}S_d^s,\quad Z_L^x=e^{-\alpha_s L}\mathcal Z .
 \tag{FRG1}
\]
\(T\) 沿 \(t\) 传递，\(S\) 沿 \(x\) 传递，\(\alpha_s\) 是横向单位步首根的对数。正热空间上 \(B_d=e^{-dH}\)，\(H\ge0\)。[单底稿](math_tools/handoffs/2026-12-15/physical-ribbon267/Single.md) 用 \(T\) 表横周。

先给定有限正长菜单、全部正隙与相容整步，每个充分晚外盒内取充分细原格，再增物理层。用 \(*\) 表这一共同保尾提取，可用超滤。每个固定正长有谱尾界，不假定长度趋零时有统一迹上端。方盒先用两边相同的实际步列。时间圆上取固定有限个不同底时刻 \(\mathcal T\)。在横段 \(I\) 内读这些时刻的所有空间键 \(W\)，含沿横段的 \(x\) 键，交线全给 \(W\)。两端整墙私部记 \(U,V\)，任选一处严格内部的整墙私部 \(Z\)。在真实原圆下记
\[
 B(I)=i(U:V\mid W),\qquad
 J(I)=i(Z:U,V\mid W),\qquad
 i(A:B\mid C)=\log\frac{dP(A,B\mid C)}{d(P(A\mid C)P(B\mid C))}.
 \tag{FRG2}
\]
\(B_d\) 有下标，\(B(I)\) 是分数。高分质量指 \(\lim_{M\to\infty}\lim_*P(i>M)\)。任意固定有限批可在同一底上取交、并、补，分别令每个有限门槛放开。等价地先对这批实分数在扩展实轴上取联合弱限并只取连续门槛。真分数有 \(\Pr(i<-v)\le e^{-v}\)。由此事件只在限后比较。

## 2　每套底一个投影，所有横周复用

[单底稿 §6–7](math_tools/handoffs/2026-12-15/physical-ribbon267/Single.md) 适用于 FRG2 的任一有限 \(\mathcal T\)。写 \(I_-,I_+\) 为中央墙两旁。在分数比较中 \(\preceq_{\rm t}\) 表左减右的正尾紧。对严格内段 \(I'\Subset I\) 有
\[
 B(I)\preceq_{\rm t}B(I'),\qquad
 B(I)\preceq_{\rm t}J(I)\preceq_{\rm t}B(I_-)+B(I_+).
 \tag{FRG3}
\]
确实 S13–14 的三个完整交线 \(a,c,d\) 各换成一组交线，\(F,G\) 各换成左右各自全部横底。给完整竖墙后，相邻两实段各自独立积分。绕行项仍按 [EC4–5](math_tools/handoffs/2026-12-15/physical-gap208/README.md) 的两道正空程计费。全程没有给跨窗以外的额外观测。

令 \(h_L(b)\) 为两墙在宽 \(b\) 的高分质量。按严格包含非增，写 \(h_L(0+)\) 为右极限。取长度 \(2b<L\) 的严格外段压住两个子段的交，则
\[
 h_L(b)\le q(J(I))\le h_L(|I_-|)+h_L(|I_+|)-h_L(2b).
 \tag{FRG4}
\]
实际格长按相容菜单取。若相差一步，用固定正长内外段夹逼。两墙和三墙的高分事件在缩宽极限的对称差概率为零。

在横热空间上，此布局有唯一的正交投影 \(P_{\mathcal T}\)，满足 \(0\le P_{\mathcal T}v\le v\) 对 \(v\ge0\) 成立，且
\[
              Z_L^x h_L(0+)=\operatorname{Tr}(P_{\mathcal T} B_L).
 \tag{FRG5}
\]
唯一性指下述局部插入的强极限。单靠各长迹不识别简并块。证明取中央墙对两端墙的检验。分子由给定 \(W,U,V\) 后的原场积分确定，与横段外的周长无关。分母用一张含所需各周的有限菜单等权混合。真分数的改变有常数上界和指数负尾。横向开核逐点介于零与 \(B_b\) 之间，在星限正热空间先取弱限。在实向量格上分正负即能放开高门槛。缩宽聚点按函数序介于零与恒等之间。两处相距 \(d\) 的同布局窄框都包含于宽 \(2d\) 的外框。先在正间隔内缩宽再送 \(d\downarrow0\)，按 FRG3 两处高分的交质量至少为单处极限。故
\[
 \operatorname{Tr}(P_{\mathcal T}^2 B_L)\ge
                   \operatorname{Tr}(P_{\mathcal T} B_L).
\]
函数序和正负分解给自伴正收缩，横热步单射，故为投影。若聚点未先取自伴，可先选等半对称框。错位和非等分读数按 FRG3–4 回到同一事件。不同菜单或子列以两只框交叉同算，得两聚点之差乘 \(B_{L/2}\) 的二范为零。强收敛见 S17 后。此步只要求普通正热步和保尾。

不同布局的这些投影自动对易。因为对 \(0\le v=P_{\mathcal T}v\)，有 \(0\le P_{\mathcal U}v\le v\)，再施 \(I-P_{\mathcal T}\) 即得。固定 \(x\) 合并诸布局为 \(Q_x=\prod_{\mathcal T\text{ 在 }x}P_{\mathcal T}\)。沿横周相继距离为 \(d_x\)，则
\[
 \lim_{\rm 缩宽}\lim_{M\to\infty}\lim_*P(\text{全部指定分数}>M)
       =\frac{\operatorname{Tr}\prod_x(Q_x B_{d_x})}{Z_L^x}.          \tag{FRG6}
\]
先把同址各底组沿横轴错开至多 \(\eta>0\)。每只与自己原位置的对称差按 FRG3 在极限上至多 \(2(h_L(0+)-h_L(4\eta))\)，这里每次只用同一种底。异址按真实核相乘，留一个正隙用迹范热尾，其它正隙用有限热批。最后 \(\eta\downarrow0\)。时间平移同一布局时由 [PSM9](math_tools/handoffs/2026-12-15/physical-prism258/README.md) 和 [RFL36](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 的热列平移连续性取共轭。FRG6 不声称给不同条数的底得到相同投影。

## 3　单底时的低分质量

只给一个时刻的整条横底，时间圆首尾相合。令 \(X\) 为该时刻的整个空间片，\(u=\sqrt{p(X)}\)，在极限热空间为
\[
 u=\mathcal Z^{-1/2}\Big(\sum_j a_j^s|\phi_j|^2\Big)^{1/2},
 \qquad T_1^L\phi_j=a_j\phi_j.                                      \tag{FRG7}
\]
有限欧氏范数可由格运算逼近，余项用迹尾。两处相隔正距的小框在 \(X\) 上给两条窗，给两道中央墙后底片两条私段的**密度**分离。由 S4–8，若 \(0\le f\le u\)，用 \(f/u\) 标记低分事件，两次低分同时出现的质量上端为 \(\|R_L f\|_2\)。这里 \(R_L=\mathcal R_L\) 是 [PVT43](math_tools/handoffs/2026-12-15/physical-pivot263/README.md) 的缩窗极限，由 RFL1 识别。门槛先放开后缩宽。

还可直接保留一次平方。对 S6 记号，用
\[
 E_\omega\sqrt{\bar U}\ \ge\ \sqrt G-(C/n)^{1/4},\quad
 0\le E_\omega D_n\le u .
\]
在星限，\(D=E_\omega D_n\) 属于相应的条件有限秩闭包。确实 S7 的逼近项可再独立平均 \(m\) 份，二范均方误差至多 \(1/m\)，秩至多 \(m N(n,\delta)\)。于是由 [GRT29](math_tools/handoffs/2026-12-15/physical-grating262/README.md) 和 \(A_{b,12}D=D\) 得 \(\|D\|^2\le\langle D,u\rangle\le\|D\|\|A_{b,12}u\|\)。逐 \(n\) 和网精度取限，低分同时出现的概率至多为 \(\|A_{b,12}u\|^2\)。令两框都在正距下缩宽，再使距离趋零。由 FRG6 和 \(I-P_{\mathcal T}\) 幂等，
\[
 Z_L^x\,\Pr_{\rm lim}(\text{单底低分})=
 \operatorname{Tr}((I-P_{\mathcal T})B_L)
       \le Z_L^x\|R_L u\|^2 .                                      \tag{FRG8}
\]
这里低分是未逃到正无穷，分母按各自方向归一。S5 的加权式另保留在指定理想上逐个使用的能力。

## 4　全底联合密度开根，合并组不贡献低分

固定 \(n\ge2\) 个底时刻，循环间距 \(h_j>0\)，和为 \(s\)。在横周 \(L\) 的不同点各取一个宽度趋零的小框。各有两端整墙和一堵中央整墙，读同一套底时刻。用 \(\mathbf X=(X_1,\ldots,X_n)\) 记全部底的**整片**，下标循环。只为证明引入整片，实际分数始终只给本框内的 \(W\)。在实格定义
\[
 p(\mathbf X)=\mathcal Z^{-1}\prod_j T_{h_j}^L(X_j,X_{j+1}),
 \qquad u_{\bf h}=\sqrt{p(\mathbf X)} .
 \tag{FRG9}
\]
凡涉及实格的指数、迹和时间都用实际整步。两处的 \(Z'=(Z_1,Z_2),Q'=((U_1,V_1),(U_2,V_2))\) 联合考虑，\(\pi=\pi_1\otimes\pi_2\) 是按两套局部底选的参考。写 \(R_z=dP(Z'=z\mid\mathbf X)/d\pi(z)\)。给两条完整中央墙，两段矩形的内部可分开积分。各个窗口的固定量、参考、交线和角权均为控制。于是 \(p R_z\) 在所有底的左私段一组与所有底的右私段一组之间是非负的积。给 \(\mathbf X,Q'\) 后各框内又独立，中央墙的真分子只读本框的两端及局部底。故
\[
 J_1+J_2=\log R_{Z'}+i(Z':Q'\mid\mathbf X)
 \tag{FRG10}
\]
对真分母成立，换参考就同时换左边的分母。两处低分 \(J_i\le M\) 可转为 \(R_{Z'}\le C=e^{2M+v}\)，另付概率 \(e^{-v}\)。

### 4.1　整组根密度属于哪一只空间

令 \(\mathcal H_L\) 是正热列的实空间。则
\[
 u_{\bf h}\in \bigoplus_i H_i^{\otimes n}
                    \subset\mathcal H_L^{\otimes n}.             \tag{FRG11}
\]
右边按实格乘积的二范极限嵌入，\(H_i\) 是 [LZG3](math_tools/handoffs/2026-12-15/physical-lozenge265/README.md) 的不交理想。为证明此式，每个 \(T_{h_j}^L\) 在二范内截热根，再在每个 \(H_i\) 内用一组不交非负单位列的张成空间同时逼近有限批根。可以这样取列。以所需诸列绝对值平方和的根为底，按各自与底的比在有限维球面上取细网，把各箱指标乘回底。所用箱可由向量格运算逼近，在网界避开底平方的原子即可。不同理想的箱不交，有限批可在实格上将重叠误差截去。用这组列作两端正交压缩，同一理想外的系数置零。因热核保正，所有矩阵元非负。该逼近可使各核的二范误差趋零。

压缩后各步用相同分箱。两个循环乘积的差的一范用逐边望远镜控制，每项至多为这条边的核差二范乘余边二范之积。确实先对各核逐点取绝对值再用循环 Schatten，\(n=2\) 就是 Cauchy。故开根后二范误差也趋零。每个压缩后的路径上相邻列只可取同一理想，每个顶点有两份同一非负箱向量，开根正好还原一份。即得 FRG11。单时刻用 FRG7，不对对角作二范迹估计。

### 4.2　低分的极限支撑

记 \(\mathcal D_{\bf h}\) 为所有满足下式的向量，序按二范极限空间理解，
\[
     0\le D\le u_{\bf h},\qquad
                   D\in(R_L\mathcal H_L)^{\otimes n}.               \tag{FRG12}
\]
若 \(q\) 是同址的低分极限质量，存在一只 \(D\in\mathcal D_{\bf h}\) 使
\[
 q\le\langle u_{\bf h},D\rangle,\qquad
 q\le\|R_L^{\otimes n}u_{\bf h}\|^2 .                              \tag{FRG13}
\]
第一式还可加非负有界端点权，以对应的热张量为试向量。此处所需的是逐点序，不能把核序换成二次型序。

证明时先取两处低分，位置相距固定正值。按 S4–7 及 FRG8 的独立再平均，为每个固定宽度、门槛及精度取 \(D_b\) 在给所有窗的合片有限秩闭包内，满足 \(0\le D_b\le u_{\bf h}\)，两处低分质量至多 \(\langle u_{\bf h},D_b\rangle\) 加任意小误差。可先将两处的有限门槛与 \(v\) 取足够大，再选经验次数和网距。定义序本身来自精确的经验根平均。没有对网近似取正部后宣称秩不变。

投到 FRG11 的物理张量空间取弱聚点。该空间是闭向量格，故投影保持非负。确实投影非负向量时其像取绝对值使距离不增，唯一性即证。张量空间的向量格性由上述共同不交分箱的稠密性给出。于是弱聚点仍介于零与 \(u_{\bf h}\) 之间。给齐所有底的局部窗，合片秩投影在物理张量上的作用为各片的乘积，依 [GRT32](math_tools/handoffs/2026-12-15/physical-grating262/README.md) 逐份迭代。由 [PVT43](math_tools/handoffs/2026-12-15/physical-pivot263/README.md) 在每个固定物理试张量上强趋 \(R_L^{\otimes n}\)。因此聚点满足 FRG12。与 \(u_{\bf h}\) 配对并用 \(D\le u_{\bf h}\) 可得
\[
 \|D\|^2\le\langle u_{\bf h},D\rangle
   \le\|R_L^{\otimes n}u_{\bf h}\|\ \|D\|.
\]
最后将两处的间距送零，用 FRG6 得到同址低分极限。可再取一次弱聚点，仍在 FRG12 内。这里没有由弱收敛推出范数收敛。

### 4.3　按纤维取最大的允许核

上一步的弱极限看不到所有平方质量。以下补上这个问题。在每个 \(H_i\) 用 \(\xi_i\) 作单位，记为概率空间 \(L^2(\mu_i)\)，其中原向量按 \(\xi_i\) 相除。可取可分模型。具体取被 \(\xi_i\) 的常数倍控制的可数稠密列，逐格截断后以 \(\xi_i^2\) 的权读各个有界比的有限维分布，用其共同极限作底。所有有限个比的连续函数乘单位向量属于同一闭向量格，因为可由分段仿射格函数逼近。这样得到满的 \(L^2\)。同法，含单位向量的闭向量子格恰为其可数稠密列生成的子代数上的 \(L^2\)，故正交投影就是条件期望。可按各因子的可数坐标作通常的条件分布。等价地，条件本质下确界用有理阈值的条件概率定义。

在 \(H_i\) 中写 \(T_h^L=a_i^h p_h^i\)，核相对 \(\mu_i\)。此处 \(a_i\) 指该理想的最高单位热根。\(p_h^i\) 保非负、保常数、对称。FRG11 中循环权在这套表示里正好是 \(a_i^s\prod_j p_{h_j}^i/\mathcal Z\)。由 FRG12，\(D\) 也只在全列同一 \(i\) 上有支撑。固定除一腿以外的理想编号全为 \(i\)，沿这一腿取任意配对。因 \(n\ge2\)，所得向量同时属于 \(H_i\) 与 \(\operatorname{ran}R_L\)。按 LZG8–10，若 \(i\) 被杀或在大小大于一的合并块中，则交集为零。后一情形只需对交集向量用 \(\|v\|^2=w_i\|v\|^2\)。

只留下单列活动块的集合 \(\mathcal I_1\)。在 \(i\in\mathcal I_1\) 上，\(R_L\) 是含 \(\xi_i\) 的格投影，记对应因子为 \(\mathcal F_i\)。于是 FRG12 中有最大向量
\[
 M_i^2=\frac{a_i^s}{\mathcal Z}\,
    \mathop{\rm ess\,inf}\Big(\prod_{j=1}^n p_{h_j}^i(x_j,x_{j+1})
                  \ \Big|\ \mathcal F_i^{\otimes n}\Big),
 \qquad M_i=0\quad(i\notin\mathcal I_1).                          \tag{FRG14}
\]
规定第一式只用于 \(i\in\mathcal I_1\)，\(M_i\ge0\)。单底时也可取 \(M\) 为在 \(R_L\) 像中被 \(u\) 支配的最大非负向量。一般存在性可在该闭格中取范数最大化列的逐步有限最大值，按单调性这列在二范收敛，向量再与任何候选取最大不得增大范数。

**保留平方的理由。** 在每个固定窗口下，条件有限秩闭包是闭向量格。对于给记录后的秩 \(N\) 向量写成 \(\sum_{j\le N}a_j(x)b_j(y)\)，记录略去，取 \(b_j\) 正交归一，允许无用列置零。对单位方向 \(a/|a|\) 取有限网，以网点代入绝对值。每一格是一项乘积，误差二范至多网距乘原范数。因而闭包对绝对值、有限最大和最小封闭。[PVT45](math_tools/handoffs/2026-12-15/physical-pivot263/README.md) 和张量乘积又保证每个固定窗的合片闭包都含 \(M\)。故
\[
      D_b\vee M\le u_{\bf h},\qquad
      \lim_{\rm 缩宽}\|(D_b-M)_+\|_2^2=0 .                        \tag{FRG15}
\]
确实把 \(D_b\vee M\) 代入 FRG12 的弱聚点论证。其物理压缩的每个聚点都不小于 \(M\)，又被 \(u_{\bf h}\) 支配，只能等于 \(M\)。所求平方至多为 \(\langle u_{\bf h},D_b\vee M-M\rangle\)，即趋零。对原格的经验平均，\(D_b\ge u_{\bf h}(\sqrt G-(C/n_{\rm samp})^{1/4})\)，其中 \(G=P(R_{Z'}\le C\mid\mathbf X)\)。据此两处低分概率至多为 \((\|D_b\|+(C/n_{\rm samp})^{1/4})^2+e^{-v}\)。每个固定宽度先选任意小误差，星限后缩宽，最后使两处距离趋零。于是
\[
                 q\le\|M\|^2\le\|R_L^{\otimes n}u_{\bf h}\|^2 .
 \tag{FRG16}
\]
这里没有把整个超积空间识别成可分张量积。只需测试物理张量 \(u_{\bf h}\) 的配对。

令 \(R_{\rm one}\) 只保留单列活动块的 \(R_L\) 部分。记 \(\bar p_h^i\) 为 \(p_h^i\) 在两因子上的条件期望。由有条件的几何平均不超过算术平均，
\[
 \boxed{\quad
 q\le\|M\|^2\le
 \frac{\sum_{i\in\mathcal I_1} a_i^s\int
           \prod_j\bar p_{h_j}^i\,d\mu_i^{\otimes n}}{\mathcal Z}
  =\frac{\operatorname{Tr}(R_{\rm one} T_s^L)}{\mathcal Z}.
 \quad}                                                           \tag{FRG17}
\]
在每组因子值下，若乘积本质下确界非零，取对数再求条件均值。各对数正部由对应核控制，负部由乘积下界与其余正部控制。逐因子应用 Jensen。下确界为零时不必取对数。最后一式用 \(R_{\rm one}\) 与全部热步对易。该式没有 \(n\) 倍热迹损失。分母永远是原长 \(s\)。单底不适用排掉合并组的步骤，此时用 FRG8 或 FRG16。

### 4.4　任取一臂的另一证明

可把整个循环乘积的下确界换成只用两时刻的表。选相邻的两底 \(X,Y\)，距离 \(h\)，写 \(K=T_h^L\)、\(K'=T_{s-h}^L\)。分别读两处中央墙在开时间臂 \((0,h)\) 的私部。给全部底片后，此两处的条件律恰为只给 \(X,Y\) 的开臂律，参考则为给所有局部窗选的参考的这两个边缘之积。由 FRG10 的密度比投影，开臂两处联合比 \(R^{\rm op}\) 满足
\[
 \Pr\{J_1,J_2\le M,\ R^{\rm op}> e^{2M+v}\}\le e^{-v}.
\]
确实原律相对先取原底片和外端墙再按参考抽中央墙的律，在低分集上至多 \(e^{2M}\)。所用投影保留全部底片，删去外端墙和中央墙的余臂。

固定其余 \(n-2\) 张片 \(z\)。参考此时随 \(z\) 变化。对 \(K R^{\rm op}\) 按 [GLR30–31](math_tools/handoffs/2026-12-15/physical-gallery266/README.md) 造 \(D_z\)。该引理所用的辅助底是由 \(K^2\) 构造，费用按未归一的 \(\|K\|_2\) 恢复。\(0\le D_z\le K\)，截断误差不超过 \(\sqrt{C/H_0}\|K\|_2\)（\(H_0>0\) 为截断参数）。开臂根概率的归一权仍为真循环乘积。要避免把随 \(z\) 变化的 \(D_z\) 直接与 \(K'\) 配对，留出回程两端的固定正隙。\(n>2\) 时回程核可写成
\[
 U_z(X,Y)=T_{h_n}^L(z_{n-2},X)\,
               \prod_{j=3}^{n-1} T_{h_j}^L(z_{j-2},z_{j-1})\,
                T_{h_2}^L(Y,z_1),\qquad \int U_z\,dz=K'.
\]
有
\[
 \int\|U_z\|_2\,dz\le\|T_{h_n}^L\|_2\|T_{h_2}^L\|_2
        \big\|T_{\sum_{j=3}^{n-1}h_j}^L\big\|_{\rm op},
\]
空乘积及零时按恒等。中段插入两端的行二范函数便得。可把每个端核按有限不交非负箱逼近，误差按同一式把对应核换成误差核的二范，故 \(U_z\) 在这个积分范数下有有限张物理试张量的一致近似。\(n=2\) 直接用 \(U=K'\)。

对每一对非负单位箱试向量 \(a,b\)，
\[
 \limsup_{\rm 缩宽}\limsup_*\sup_z\langle a,D_z b\rangle
      \le \langle a, D^{\max} b\rangle .
\]
因为可逐格挑近最优 \(z\)，固定截断时 GLR31 在给 \(Y\) 和全部窗口的分离秩上允许一致逼近。GLR28 的乘子论证与 PVT43 使任何缩宽后的物理压缩弱聚点 \(D\) 满足 \(R_L D=D\)、\(0\le D\le K\)（函数序）。若为逐宽放开门槛及截断，则仅在每个固定宽上使用相应的闭包。试张量有限，逐格可取非负箱向量的非负组合来逼近 \(U_z\)，故可将这一上端对 \(z\) 积分。最大核 \(D^{\max}\) 由 FRG14 同理得到。合并及全杀组为零。在每个单列活动块，核为
\[
 a_i^h\mathop{\rm ess\,inf}_{x\mid\mathcal F_i}p_h^i(x,y).
\]
从而低分上端亦可取 \(\langle D^{\max},K'\rangle/\mathcal Z\le\operatorname{Tr}(R_{\rm one}T_s^L)/\mathcal Z\)。逐点序只与非负核配对。这个证明只在误差项支付短臂二范，该项随截断消失。若直接对主项用 \(\|K\|_2\|K'\|_2\)，则会引入不必要的其它时长热迹。

## 5　同一正峰分支上的所有时刻表

本节加上 [GLR1–3、19](math_tools/handoffs/2026-12-15/physical-gallery266/README.md) 的同史 [DAP10](math_tools/handoffs/2026-12-15/physical-aperture199/README.md) 正峰、每个横首分量满足 [BU28](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 的单片开窗信号消失。先取 \(s=4\)。在横空间令 \(\Pi\) 为全部 \(r\) 条首列生成的序理想之和，有
\[
 \mathcal R_4\Pi=0,\qquad B_L\xi_i=\xi_i\ (1\le i\le r),\qquad
 m=\operatorname{Tr}(\Pi B_4)\ge r.
 \tag{FRG18}
\]
方盒取相同两边。沿普通时间也有这一组被杀理想。用 S9 的单片标记 \(h\) 选出它们。所有这些标记在不同时刻可用同一份。由不交理想支撑及 FRG7，在原格上以 \(h\) 乘任一正热列强实现 \(\Pi\)，两时刻的标记乘积均值与单用一个的均值相同，二范差趋零。见 S21 后。若有多底，用其中任一片的 \(h\) 给两处低事件加权，FRG11 及 FRG12 令其联合上端为零。确实在 S6 后将试向量换成 \(h u_{\bf h}\)。其物理极限是 \((\Pi\otimes I^{\otimes n-1})u_{\bf h}\)，按所在腿置换，故与 FRG12 正交。对同一套底取任意多处平移，用 S10 后送位置数至无穷，单处低事件也在此标记上消失。对一底用 S8–10。这样在方盒上每份固定有限菜单的同时高分概率至少为 \(m/Z_4^x\)，无须预设两个方向的标记相交。

对每个至少两底的布局还有更强的横向结论。由 FRG17 及 [RFL18](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 的换轴，
\[
 \begin{split}
 \operatorname{Tr}((I-P_{\mathcal T}) B_L)
   &\le e^{-\alpha_4 L}\operatorname{Tr}(R_L T_4^L)
     = \operatorname{Tr}(R_4 B_L)
     \le\operatorname{Tr}((I-\Pi)B_L),\\
             P_{\mathcal T}\Pi&=\Pi\qquad (|\mathcal T|\ge2).
 \end{split}                                                      \tag{FRG19}
\]
首行后送横长 \(L\to\infty\)。右侧趋零，左侧至少是 \(\sum_{i\le r}\|(I-P_{\mathcal T})\xi_i\|^2\)。投影是支集乘子，故包含整个理想。与 [STR §6](math_tools/handoffs/2026-12-15/physical-strain242/README.md) 对两底开臂的更早固定宽下端相容。本证允许任意多底同用，对各套底分别固定正间隔。只给一底没有 FRG17 这一步。

### 5.1　同一批原样本，不对概率连乘

令
\[
 \mathcal P=\bigwedge_{\varnothing\ne\mathcal T,\ |\mathcal T|<\infty}
                     P_{\mathcal T} .                              \tag{FRG20}
\]
在可分热空间中只需可数个布局的交。这里取同一公共星限，可同一时间下先选定菜单，再用共同子列。若允许同一时间的多种整步逼近，交仅用于能共同实现的菜单，分别以固定底时刻到原格层的同一规则读取。令 \(H_{\mathcal P}\) 为 \(H\) 的闭型在 \(\operatorname{ran}\mathcal P\cap\operatorname{Dom} H^{1/2}\) 的限制，在这部分的 Hilbert 闭包上取热迹。则
\[
 \boxed{\quad
 \inf_{\text{非空固定有限菜单}}\Pr_{\rm lim}(\text{全部高分})
       =\frac{\operatorname{Tr} e^{-L H_{\mathcal P}}}{Z_L^x},
 \qquad \operatorname{Tr} e^{-4H_{\mathcal P}}\ge m .
 \quad}                                                           \tag{FRG21}
\]
在方盒按上述加权标记先保各张有限菜单。固定等分横网，令每个网点的有限布局表递增到实现交投影的表。强极限与正余段热尾给 FRG6 的每一只 \(Q_x\) 换成 \(\mathcal P\)。再将等分横网加密，以 [SEC13–15](math_tools/handoffs/2026-12-15/physical-sectors238/README.md) 和 S20 用 \((n/L)(I-B_{L/n})\) 的限制型从下逼近，得第二式。对任意横周，先沿有理比例网加密，每加一处条件只会减小联合概率，由实际事件保证方向。任意固定有限横位置用热迹连续逼近，再对越来越密的等分网取下确界得第一式。这里每个实格检验只用有限次插入，未对随细化增长的无限网取并。

记 \(y_j=e^{-4w_j}\)，其中 \(w_j\) 为 \(H\) 的升序能量。由 S18–20，
\[
  \operatorname{Tr} e^{-L H_{\mathcal P}}\ge
 \begin{cases}
 m,& L\le4,\\
 \displaystyle\sum_j\min(y_j,z)^{L/4},& L>4,
 \end{cases}
 \qquad \sum_j\min(y_j,z)=m,\quad 0<z\le1.                          \tag{FRG22}
\]
若交只取至少两底的布局，用 FRG19 得更强的整份 \(\operatorname{Tr}(\Pi B_L)\) 下端。对包括一底的所有菜单，
\[
 \lim_{L\to\infty}\inf_{\rm 菜单}\Pr_{\rm lim}(\text{全部高分})
   =\frac{\#\{i\le r:P_{\{0\}}\xi_i=\xi_i\}}r .                   \tag{FRG23}
\]
限制型零能空间恰是全表零能空间与交投影的像之交。横首列不交而平移固定，所有多底均由 FRG19 保住这些列。对一底取全部平移，首列无论在哪个时刻测试都给同一答案。因此若要将单底结论提到全部横首理想，剩下的精确检验是
\[
 \boxed{\quad
       \lim_{L\to\infty}\operatorname{Tr}((I-P_{\{0\}}) B_L)=0.
       \quad}                                                      \tag{FRG24}
\]
也可改成每条首列上的单项消失。该式尚未付。若已知 \(R_4=0\)，则对一切横周由 RFL18 与正热步单射得 \(R_L=0\)，再由 FRG8 得单底 \(P_{\{0\}}=I\)。

## 6　真实单面权给的两个局部检验

* [F1–6](math_tools/handoffs/2026-12-15/physical-ribbon267/FOREST.md) 允许公共记录图有任意多钉点。若两实段的两道空程各有固定子弧离开所有长度 \(O_Q((1+\beta)\log^2 k)\) 的记录内短环，则给记录后条件信息上尾紧，逐记录开根的分离秩可在平均下任意逼近。任意森林自动满足。沿原史 \(\beta=O(\log k)\)，\(k\) 为每单位格数。证明先删非钉叶与长二度链，再对余图作内球计数。[P1–6](math_tools/handoffs/2026-12-15/physical-ribbon267/PATH.md) 给出多面耦合的反例，虽同用 \(SU(2)\) 原键与两轴正热步，单路即可失效。反例未实现正峰和基本单面权。
* [R1–7](math_tools/handoffs/2026-12-15/physical-ribbon267/RP.md) 在原格上给出逐底反射检验。用固定正宽内带可以达到 \(-1+C\exp(-c k^3/(1+\beta))\) 的上端，例外底质量至多 \(C\exp(-ck^3)\)。在常数格宽带可将 \(k^3\) 换成 \(k^2\)。检验可以看过底后选择。原未钉圆中同时反射底与私变量的正性不受影响。

## 7　范围

投影与热迹的比较为条件定理，未得完整横底的物理上界。该底密布短环，F4 不适用。第 4 节仅依赖同一正热结构，不能排除紧致 \(U(1)\)、三色 Maxwell、Banks–Zaks 或带热边界的共形候选。删链额外使用真实单面乘子，阿贝尔群也可有长链卷积衰减，尚缺有区分力的全底控制。自由纵模 \(E=2\pi/x\) 在 \(x=Y\) 有 \(YE=2\pi\)，固定 \(Y\) 再送 \(x\to\infty\) 则为零。本文的固定正长星限先于增横长，未把单个方盒的谱当作纵向统一谱。各边随物理层放大，未用固定短边 \(Z_c=1/T_c\) 附近的三维 Ising 临界读数作统一输入。未证明原四维指定相正质量隙。
