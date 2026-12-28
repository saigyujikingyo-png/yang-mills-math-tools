# 第 254 轮　两轴反射迫使首簇交换与相接读数的共同分块

2026-12-28。式号 ILC。[输入与审计](math_tools/handoffs/2026-12-15/physical-interlace254/INPUT.md) · [半墙与极分解 FC](math_tools/handoffs/2026-12-15/physical-fibercut248/README.md) · [分离带 STC](math_tools/handoffs/2026-12-15/physical-stretch252/README.md) · [相接读数 STN](math_tools/handoffs/2026-12-15/physical-stencil253/README.md) · [有限复算](math_tools/handoffs/2026-12-15/physical-interlace254/check.py) · [标量证明](math_tools/handoffs/2026-12-15/physical-interlace254/Audit.lean)

第 253 轮把宽时间带之差压到了两道窄缝上。这里保留切口两侧**所有矩阵阶的正性**。把同一粗组内所有横轴近首列作为一份有限空间，不再为每条反射奇线各取一次极分解。得到三个结论。

* 这个空间可赋予有限维复 \(C^*\) 代数结构。正锥和全部矩阵正锥由原半墙的正半定性决定。基向量仍是原来的不交列，反射给伴随。乘法取决于所选正单位。构造不用逐格一致有界的逆 Perron 核。
* 把一条时间闭半圈与另一半圈两端各短于一的部分相接。允许各方任意联合读数、共用交线、在各格用不同的 Hilbert 单位球作内积。**按这批相接读数的均值把粗组细分，每一类必须是整批简单矩阵块的直和。** 同一块上这些读数的均值都相同。两个真端同时给出的任意联合函数不一定有低成本的内积表示。

* **原几何中的第二道反射排除所有非交换块。** 半周平移在首簇上平凡，故反乘法的时间反射同时保二阶正性。正锥给出第二份正交基，和原列的换基矩阵决定更细的强制等均值组。每个连通分量还满足反射与中心不动点的有向比较。这项限制也约束反射偶分裂，仍允许交换代数中的反射奇线。

## 1　原物理输入与矩阵阶

沿 [BU3–8](math_tools/handoffs/2026-12-15/physical-bulk201/README.md)、FC1–9、[ALS1](math_tools/handoffs/2026-12-15/physical-aliastight249/README.md) 和 STC1。同一四维各向同性基本表示 \(SU(2)\) Wilson 裸史，正键概率 Haar，反向取逆，正面各一次 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。保留时间键、点规、Gauss 普通全迹、所有重数、共同体积扣除及指定相。用 \(u_j=2^ju_0\) 量长，\((t,x,y,z)=(4,T,8,32)\)，每单位 \(k\) 格。普通 S1 有界支指标准空间 \((4,8,32)\) 单位热长整表的 \(X=1/\sum p_i^2=O(1)\)、\(X\sum_i p_i(Xp_i-1)^2=O(1)\)。每批有限几何、菜单和严格余量先定，在同一晚外盒及其充分细格上取原限，随后升物理层，称星限。固定正形状热迹有界。以下取共同保尾超滤，等价地可对本稿所需的可数菜单对角提取。上端若要一致，可先按反例选定最坏读数再细化。矩阵阶或横向重复增大在后。主定理不用 BU28 或正峰。

固定 \(t=0,2\) 两张镜面，沿 \(x\) 切墙。写原墙为 \((s,a,b)\)，\(s\) 是两条交线上的切向键，\(a,b\) 是按时间反射对齐的两个私半墙。一个墙向量就是可测核场 \(A_s(a,b)\)，二范数平方是逐 \(s\) 的 Hilbert–Schmidt 范数平方积分。复共轭记 \(\mathfrak c\)，壁反射记 \(\theta\)，伴随为 \(*=\theta\mathfrak c\)。对固定矩阵阶 \(n\) 取 \(n\) 阶块核场，正性意为逐 \(s\) 的算子正半定。该锥关于实 Hermitian 内积自对偶。积分都在原格使用相同的底测度。

归首的一单位横传递 \(S\) 是自伴收缩。由 [FC3](math_tools/handoffs/2026-12-15/physical-fibercut248/README.md) 的原面分解，
\[
     (SA)_s=\int M_c A_{s'} M_c^*\,dc_{\rm int}\,ds' .           \tag{ILC1}
\]
给定两镜面的完整共同记录 \(c\)，\(M_c\) 为半矩形积分。所有纯切面权只收一半、交面收四分之一。故 \(S\) 保持任意矩阵阶的正性。前 \(r\) 个根趋一，其余的算子范数在星上限不超过 \(\eta<1\)。不交实非负单位列 \(\xi_i\) 张成的投影 \(P\) 与这 \(r\) 个真根的正交投影之差在算子范下趋零。极限壁反射为对合置换 \(\theta i=\sigma i\)。令
\[
 V=\operatorname{span}_{\mathbb C}\{e_i:1\le i\le r\},\qquad
 J(e_i)=\xi_i,\qquad e_i^*=e_{\sigma i}.
\]
\(J\) 取在当前格，逐项等距。可把 \(J\) 换成
\(j(v)=(J(v)+J(v^*)^*)/2\)，只差消失的二范数，此后代表严格保伴随和实结构。定义
\[
 C_n=\{v=v^*\in M_n(V):
          \lim_* \|(j_n(v))_-\|_2=0\}.                           \tag{ILC2}
\]
负部是算子负部。正交投影本身没有假定对原格保正。

## 2　从长矩形到全部矩阵正锥

以下内积对第二槽线性，矩阵层用未归一矩阵迹。记 \(P_n=1_{M_n}\otimes P\)。对每个固定整数 \(l\ge1\)
\[
 \limsup_*\|S_n^l-P_n\|_{2\to2}\le\eta^l,\qquad S_n=1_{M_n}\otimes S.        \tag{ILC3}
\]
所以对逐格任意正块核 \(W\) 且 \(\limsup_*\|W\|_2<\infty\)，
\[
 \lim_* j_n^\dagger W\in C_n .                                               \tag{ILC4}
\]
先投 \(S_n^l\)，再令 \(l\) 增大即可。匕首指 Hilbert 伴随，星号指块核伴随。系数极限只在固定有限维空间中取。

这些闭凸锥保量级间的标量矩阵压缩，且自对偶。事实上 \(j_n(v)\) 对任意 Hermitian \(v\) 的正负部各自离首簇 \(o(1)\)。记 \(D=I-S_n\)，两部彼此正交且交叉 \(S_n\) 型非负，故
\[
 \langle j_n(v),D j_n(v)\rangle\ \ge\
 \sum_{\pm}\langle(j_n(v))_\pm,D(j_n(v))_\pm\rangle .                         \tag{ILC5}
\]
左侧消失，右边每项通过簇外间隔控制离簇距离。由此得 \(v=v_+-v_-\)，其中 \(v_\pm\in C_n\) 正交。锥内两元内积非负。与全锥内积非负者跟自己的负部配对即知负部为零。特别地，锥是尖的并张成 Hermitian 空间。

### 2.1　共同分母

每层在 \(C_n\) 的单位球取可数稠密子集，另将 \(V_{\rm sa}\) 的一个实基也放进第一层。将这些 Hermitian 测试和它们的逐项复共轭成对排列为 \(v^\nu\)，阶 \(n_\nu\)，都可先缩到二范数一以下。选各对相同的严格正权，满足 \(\sum_\nu n_\nu h_\nu<\infty\)。在每格取
\[
 b_k=\sum_\nu h_\nu\sum_{i\le n_\nu}|j_{n_\nu}(v^\nu)|_{ii},\qquad
 b=\lim_* j^\dagger b_k .                                                    \tag{ILC6}
\]
绝对值在取对角块之前。二范数下一致收敛，\(b_k\) 实且正。由 ILC5 和一致尾界 \(\|b_k-j(b)\|_2\to0\)。每一固定测试满足
\[
 0\le(j_{n_\nu}(v^\nu))_\pm\le |j_{n_\nu}(v^\nu)|
       \le (n_\nu/h_\nu) I_{n_\nu}\otimes b_k.                               \tag{ILC7}
\]
最后一步来自正块矩阵的块 Cauchy 不等式。于是 \(b\) 支配一组实基，是序单位。

令 \(\mathcal M\) 为各格、各交线纤维上支于 \({\rm supp}\,b_k\) 的一致有界可测算子场之积，单位是各支撑投影。分母只在支撑上按型取。由 ILC7 的基部分，存在唯一保伴随的复线性提升 \(L:V\to\mathcal M\) 满足
\[
 j(v)_k=b_k^{1/2} L(v)_k b_k^{1/2}.                                          \tag{ILC8}
\]
对 Hermitian 基先在 \(b_k^{1/2}\) 的像上下降相应的有界型，再延拓。可测性也可用加 \(\epsilon I\) 后取弱极限。这个提升此时只知有界，先不宣称它保正。

### 2.2　压到可见支撑

在二范数空间（左右都限于上述支撑）的 Hilbert 超积上写 \(\Omega=[b_k]\)。\(\mathcal M\) 有相互对易的左右乘法 \(\mathcal L,\mathcal R\)。取 \(p\) 为闭包 \(\overline{\Omega\mathcal M}\) 的正交投影，它同右乘对易。用
\[
 \mathcal N=p\,\mathcal R(\mathcal M)'\,p,\quad
 \iota(v)=p\mathcal L(L(v))p,\qquad
 \langle v,\mathcal D(X)\rangle=\langle\Omega L(v),X\Omega\rangle
 \quad(X\in\mathcal N).                                                     \tag{ILC9}
\]
这里 \(\mathcal D\) 只是本节的系数映射。右乘的次序很重要。对 \(v,w\in V\)，右式代入 \(\iota(w)\) 等于
\(\lim_*\int{\rm Tr}\, b_k L(v)_k^* b_k L(w)_k=\langle v,w\rangle\)。
故 \(\mathcal D\iota=I\)，且 \(\mathcal D(p)=b\)。

\(\iota\) 在每层保正。对 \(v\in C_n\) 及一致有界 \(Y_i\in\mathcal M\)，测试向量 \((b_kY_i)_{i\le n}\) 的型是 \(j_n(v)\) 和正块核
\((b_k^{1/2}Y_iY_j^*b_k^{1/2})_{ij}\) 的配对。后者二范数有界，负误差趋零。用稠密性即得正性。同一测试代入 \(j(b)-b_k\) 得 \(\iota(b)=p\)。

反向 \(\mathcal D\) 在每层也保正。此处只需在 ILC6 中那组稠密的正测试 \(v\in C_n\) 上证明。由 ILC7 可写 \(L_n(v)=W^+-W^-\)，其中 \(W^\pm\) 是 \(j_n(v)_\pm\) 分别用共同分母提升得到的一致有界**正**块矩阵。负部即使没有算子范数小量，仍有
\[
 \sum_{ij}\|b_k W^-_{ij}\|_2^2
 \le\|W^-\|_\infty\sum_i\int{\rm Tr}\, b_k^2 W^-_{ii}
 \le\|W^-\|_\infty\sqrt n\,\|b_k\|_2\,\|j_n(v)_-\|_2=o(1).                    \tag{ILC10}
\]
故与正 \(X\in M_n(\mathcal N)\) 的配对仅留
\[
 \sum_{ij}\langle\Omega W^+_{ij},X_{ij}\Omega\rangle
 =\sum_{ij}\langle\Omega,X_{ij}\mathcal R(W^+_{ji})\Omega\rangle\ \ge0 .     \tag{ILC11}
\]
右乘是反表示，故须转置块指标。把两个正矩阵置于两份独立的 \(\mathbb C^n\) 指标上，算子项对易，积仍正，取向量 \(\sum_i e_i\otimes e_i\otimes\Omega\) 即是上式。由自对偶与稠密性证毕。这里若仅给首层挑分母，ILC10 的矩阵负部未必受控。

### 2.3　取得有限矩阵代数

\(\mathcal E=\iota\mathcal D\) 为保单位完全正投影。在 \(\iota(V)\) 取乘积 \(a\circ b=\mathcal E(ab)\)。这是 Choi–Effros 投影定理在此处的用法。为核对方向，给出乘积论证。对像中的 \(a\)，
\(D=\mathcal E(a^*a)-a^*a\ge0\)，且 \(\mathcal E(D)=0\)。由 \(D^2\le\|D\|D\) 和完全正 Schwarz，\(\mathcal E(Dx)=\mathcal E(xD)=0\)。极化得
\[
 \mathcal E(\mathcal E(ab)c)=\mathcal E(abc)=\mathcal E(a\mathcal E(bc)).       \tag{ILC12}
\]
故乘积结合。原算子范数下 \(\|\mathcal E(a^*a)\|=\|a\|^2\) 由 Schwarz 和压缩性双夹。每个矩阵阶同理，其正性由单位与范数判定，因而恰好恢复 ILC2 的全部锥。实共轭在整个构造中保持，给出反线性乘法自同构。以下把 \(V\) 写成有限维复 \(C^*\) 代数
\[
                        V\simeq\bigoplus_\alpha M_{d_\alpha}(\mathbb C),
             \qquad \sum_\alpha d_\alpha^2=r .                              \tag{ILC13}
\]
这个同构保持全部矩阵序。没有断言原列坐标的 Hilbert 内积等于各块标准迹内积。

## 3　半矩形插入给出的乘法限制

横向取固定整数长度，两头用同一近首列 \(\xi_i\) 封住并按原质量归一，得 [BU4](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 的 \(q_i\)。可以延长空段把所需记录包进去。令 \(U,V'\) 为对齐的两条闭时间半圈，在共同的两面上允许两方都读。设 \(f,g\) 是取值于同一实 Hilbert 单位球的两只强可测词，可随格而变。取共同极限并在列空间上定义
\[
 m_i(f,g)=\lim_* E_{q_i}\langle f(U),g(V')\rangle,\qquad
 T_{fg}e_i=m_i(f,g)e_i .                                                     \tag{ILC14}
\]
共轭词可分解为实部与虚部。对有限菜单 \((f_a)\)，有
\[
 v\mapsto [T_{f_a f_b}v]_{ab}\quad\hbox{完全正}.                            \tag{ILC15}
\]
事实上在 ILC1 的每个半核中插入 \(f_a\) 的第 \(d\) 坐标，记所得为 \(M_{a,d,c}\)。把左右两半放回，得到
\(\sum_d\int M_{a,d,c} A M_{b,d,c}^*\,dc\)，按 \(a,b\) 组成单个正块映射，含共享记录的积分只做一次。每一项合计后的逐核绝对值不超过无插入的整矩形核，所以在二范数上的算子范数至多一。固定格上一般 Hilbert 读数可按两臂的有限个边缘律作二范数逼近。以 \(j_n(v)\) 的正部输入，由 ILC4 投出。非对角列系数由无插入时的非负 \(\langle\xi_i,S^l\xi_j\rangle=o(1)\) 控制，对角分母趋一。故极限就是 ILC15。特别 \(T_{fg}(v^*)=T_{gf}(v)^*\)。只说每个 \(T_{ff}\) 单独保正不能替代这里的联合结论。

令 \(B\) 是由真开半圈内严格留余量的全部有限横窗测试定义的粗组。由 [CRS5–6](math_tools/handoffs/2026-12-15/physical-creases249/README.md) 或远窗重复，把属于某一 \(B\) 的判决写成一侧读数，两臂按同一规则。两侧错率都可任小，因 [ALS1](math_tools/handoffs/2026-12-15/physical-aliastight249/README.md) 与 [FC8–10](math_tools/handoffs/2026-12-15/physical-fibercut248/README.md) 给 \(\sigma B=B\)。先对每批固定读数过原限，再使错率下降，得到
\[
 \Pi_B e_i=\mathbf1_{i\in B}e_i,\qquad
 0\le_{\rm cp}\Pi_B\le_{\rm cp}I ,                                          \tag{ILC16}
\]
第二个序来自其余粗组之和。有限矩阵代数上 \(0\le T\le I\)（正映射序）已迫使 \(T\) 是乘中央正收缩。任一简单块的秩一投影 \(P_0\) 满足 \(0\le T(P_0)\le P_0\)，其像在同一条射线上。于每一正交基求和，\(T(1_\alpha)\) 在所有基中对角，故在该块为同一标量。故 ILC16 均为乘中央投影，粗组恰由整块组成。

### 3.1　接触时的精确结论

给定同一粗组 \(B\)，取一只满足
\[
                         m_i(f,f)=c_B\quad(i\in B)                          \tag{ILC17}
\]
的实词。另一只 \(g\) 可任意。先给出直接证明将在下文用到的两项对称。由两臂交换和时间半周平移（列上平凡），臂内反读 \(\mathcal R_t\) 满足
\[
 m_i(\mathcal R_t f,\mathcal R_t g)=m_i(g,f)=m_{\sigma i}(f,g).
\]
反读不动对角。这里不必假定单列反射正。

为方便对照，由 [STN38–41](math_tools/handoffs/2026-12-15/physical-stencil253/README.md) 也有 \(m_i(f,g)=m_i(g,f)\) 于此组。其关键是以两批各 \(n\) 个远横窗，一批做一个从 \(f\) 换成 \(g\) 的槽，另一批以臂内反读的 \(\mathcal R_t f\) 和 \(\mathcal R_t g\) 做相同替换，取两批平均的差，再用从闭半臂内部来的粗组筛选。写 \(v_i=m_i(f,g),w_i=m_i(g,f),b_i=m_i(g,g)\)。正性给
\[
 c_B^{2n-2}\sum_{i\in B}\left[-(v_i-w_i)^2+
             \tfrac2n(c_B b_i-v_iw_i)\right]\ge0 .
\]
\(c_B\ne0\) 后送 \(n\)，等于零则取 \(n=1\)。向量词用带公共坐标指标的内积版远窗张量测试，见 STN42。也可在下文几何条件下直接引用 STN42。

取 \(B\) 内任一简单块的任意秩一投影 \(P_0\)。由 ILC15，
\[
 \begin{pmatrix}
 c_B P_0&T_{fg}(P_0)\\ T_{gf}(P_0)&T_{gg}(P_0)
 \end{pmatrix}\ge0.                                                         \tag{ILC18}
\]
用左上核空间试向量，右上项像包含于 \(P_0\) 的像。把 \(f,g\) 同时换成臂内反读，左上不动，右上变成原右上的伴随，所以伴随后也一样。这一步只用反读对称，因而可以独立于上段 STN41 使用。所以右上是 \(P_0\) 的标量倍，若 \(c_B=0\) 则为零。再次用所有正交基求和，得
\[
              T_{fg}|_{M_{d_\alpha}}=z_\alpha(f,g)\,I_{M_{d_\alpha}}
               \quad(\alpha\subset B).                                     \tag{ILC19}
\]
这里块是线性子空间，\(I_{M_d}\) 是恒等映射。结论排除了在同一块内按不同态取不同的实数，强于单独的反号相等式。

若 \(f\) 在其臂上只读 \([0,a]\cup[2-b,2]\)，其中 \(0\le a,b<1\)，则 \(f(U),f(V')\) 的内积是两条相隔正距、各宽严格小于二的时间带的有界联合测试。STC1 给出 ILC17。于是可固定同一对镜面，联合所有这种 \(f,g\)，无须把 \(g\) 的支架压到开半圈内。允许只在镜面上读。若单独用一只平移过的切法，先把其读数搬回原镜面，时间平移在列上平凡。没有把两种不同切法的高秩联合测量换成乘积。

在 \(B\) 内按所有这类标量的相等关系划分原列，记细类为 \(D\)。这相当于对角映射族的联合特征空间，有限 \(r\) 下每对不同类只须取一个区分读数。由 ILC19，
\[
 \boxed{\displaystyle
      V_D=\bigoplus_{i\in D}\mathbb C e_i
          =\bigoplus_{\alpha\in\mathcal A_D}M_{d_\alpha},\qquad
      |D|=\sum_{\alpha\in\mathcal A_D}d_\alpha^2 .}                          \tag{ILC20}
\]
因 \(T_{fg}\) 的标量全实且保伴随，\(D\) 也同时保实结构和反射。

### 3.2　反射计数与直接判别

由 \(\theta=*\mathfrak c\) 是复线性反乘法对合，每一对互换的简单块对迹贡献零。一个自守块上它为 \(A\mapsto U A^\top U^*\)，\(U\) 酉。可由矩阵单位直接见到，先复合转置得到自同构，把对角单位的像换回标准基，再把非对角单位上的相位由对角酉消去。平方为一强制 \(U^\top=\epsilon U,\ \epsilon=\pm1\)。负号只在偶阶发生。算矩阵单位的对角系数和得 \({\rm tr}\,\theta=\epsilon d\)。故
\[
 \#\{i\in D:\sigma i=i\}=\sum_{\alpha\ {\rm 自守}\ \in\mathcal A_D}
                   \epsilon_\alpha d_\alpha,\qquad
 \dim V_D^{\theta=-1}=\tfrac12\left(|D|-
                    \sum_{\alpha\ {\rm 自守}\ \in\mathcal A_D}\epsilon_\alpha d_\alpha\right).
                                                                            \tag{ILC21}
\]
特别，若相接测试已经逐列区分，则代数必交换，\(\sigma\) 恒等。反过来若保有非交换简单块，至少四列在同一粗组内对所有这类测试不可分。**仅有反射奇列不能推出非交换块**，两份交换代数被共轭交换就能产生一条奇线。仅有计数且允许任意多个一维块时也没有新的统一 \(r\) 上端。

## 4　第二面镜子排除所有非交换块

ILC21 尚未用到一个决定性几何条件。为区分两件事，这里把它最后放回。在 \(4k\) 时间圆上作反射
\(\rho:t\mapsto 2-t\)（物理单位）。它**各自保留两半臂**，交换两道交线。它与 \(\theta:t\mapsto-t\) 对易，在反射对齐后对两私臂的操作相同，即读序反转，反向键取逆。故在每张原格上
\[
  (\rho A)_{s_0,s_2}=W A_{s_2,s_0} W^*,                                      \tag{ILC22}
\]
\(W\) 是上述保概率 Haar 变换的实酉。固定切面时此变换也可在纤维间理解。由 ILC22，\(\rho\) 保所有矩阵阶的正性，块指标在这里**不作转置**。又 \(\rho\theta\) 是半周平移。由 ALS1 它在有限首簇上趋于恒等。因此
\[
 \|\rho j_n(v)-j_n(({\rm id}_n\otimes\theta)v)\|_2=o_*(1).
\]
由 ILC2 得 \(\theta\) 在 \(V\) 上完全正。另一方面它是保星的反乘法双射。若 ILC13 中有一个 \(d\ge2\) 的简单块，在其中选二阶矩阵单位 \(E_{ij}\)，则
\[
 [E_{ij}]_{i,j=1}^2\ge0,\qquad
 [\theta E_{ij}]_{i,j=1}^2
 \ \simeq\ [E_{ji}]_{i,j=1}^2 .                                              \tag{ILC23}
\]
即使该块被送去另一个块也一样，后者在 \((e_1\otimes e_2-e_2\otimes e_1)/\sqrt2\) 上的型为 \(-1\)。与二阶正性矛盾。**故原布局上有**
\[
                      \boxed{V\simeq\mathbb C^r .}                          \tag{ILC24}
\]
这一步来自原层反射和真平移，抽象的半墙完全正算子未必给出它。

### 4.1　同时对角的两份基

ILC24 的正锥是 \(r\) 条射线张成的单纯锥。由 ILC5 的自对偶性，不同射线正交。具体地，归一射线的对偶基也是该锥的极射线，且第 \(a\) 根对偶基只和第 \(a\) 根原基配对非零，故只能是第 \(a\) 根本身。写 \(h_\alpha\) 为二范数一的射线，\(U_{i\alpha}=\langle e_i,h_\alpha\rangle\) 酉。时间反射及复共轭在这些射线上诱导同一个置换 \(\zeta\)，可能含二循环。于是
\[
 U_{\sigma i,\alpha}=\overline{U_{i\alpha}}=U_{i,\zeta\alpha},\qquad
 Q_{\alpha\beta}(f,g)=\sum_i \overline{U_{i\alpha}}U_{i\beta}\,m_i(f,g).
                                                                              \tag{ILC25}
\]
由 ILC15，**每一有序对** \((\alpha,\beta)\) 各自给一只半臂正型 \(Q_{\alpha\beta}\)。这不是把 \(m_i\) 逐列当作正型。取任意菜单，只须输入 \(h_\beta\)，再用 \(h_\alpha\) 读出即可。特别对任意实词 \(f\)，矩阵 \(U^*\operatorname{diag}(m_i(f,f))U\) 逐元实非负，且
\[
 |Q_{\alpha\beta}(f,g)|^2
      \le Q_{\alpha\beta}(f,f) Q_{\alpha\beta}(g,g).                         \tag{ILC26}
\]
这一次同一对的付款覆盖整个菜单，原子不依测试或横宽临时选取。

用 \(U_{i\alpha}\ne0\) 作为两份基之间的边，记二部连通分量为 \(D_0\)。每一分量在两边有相同点数（酉阵分块），且含于一个 \(B\)。若 \(m_i(f,f)\) 在每个 \(D_0\) 内为常数，则对任意 \(g\)，ILC26 的右端在 \(\alpha\ne\beta\) 时为零。因此 \(T_{fg}\) 在两份基中同时对角，沿每条边其两个本征值相等。得到比 ILC20 更细的结论
\[
     \boxed{\quad i,j\in D_0\ \Longrightarrow\
          m_i(f,g)=m_j(f,g)\quad\text{对所有上述 } f \text{ 及任意 }g .\quad}       \tag{ILC27}
\]
\(D_0\) 在 \(\sigma\) 下逐组不变，由 ILC25 每个 \(i\) 都与 \(\sigma i\) 共用所有邻点。它不依赖分母和乘法的选取，因为 ILC2 锥已固定。对多个时间位置的单项相接测试可先平移回同一对镜面。ILC27 的连通分量始终相同。

### 4.2　反射与中心的逐组约束

用 [FC22](math_tools/handoffs/2026-12-15/physical-fibercut248/README.md) 的时间中心翻层 \(U_c\)，首列上是与 \(\sigma\) 对易的置换 \(\tau\)。在点规不变墙核上 \(U_c A=J_c A=A J_c\)，\(J_c\) 为私半墙的酉对合。在原格对近首列可先投回真簇，以消失的二范数改动保证点规不变。故
\[
 \tfrac12(I\pm U_c)A=p_\pm A p_\pm,\qquad p_\pm=\tfrac12(I\pm J_c).             \tag{ILC28}
\]
两张映射均保全部矩阵正锥，相加为恒等。按 ILC16 的投影论证，\(U_c\) 在 \(h_\alpha\) 上分别为符号 \(\epsilon_\alpha=\pm1\)。即
\(U_{\tau i,\alpha}=\epsilon_\alpha U_{i\alpha}\)。特别 \(\tau\) 也逐个保持 \(D_0\)，且每个 \(D_0\) 都含有中心正原子（原列同号和）。记 \(F_D(\pi)\) 为 \(D=D_0\) 内置换 \(\pi\) 的不动点数。在两份基取迹有
\[
 \#\{\alpha\in D:\epsilon_\alpha=-1\}=(|D|-F_D(\tau))/2,\qquad
 \boxed{\ \#\{\alpha\in D:\zeta\alpha=\alpha,\ \epsilon_\alpha=-1\}
                =(F_D(\sigma)-F_D(\sigma\tau))/2\ge0.\ }                  \tag{ILC29}
\]
故不光整组，两基的每一连通分量都要满足这个有向不等式。若 \(\sigma=\tau\) 在某分量上成立，则两者在该分量均恒等。若一对换位上 \(\sigma i=\tau i\ne i\)，同一分量内必须至少还有两个 \(\sigma\) 固定、\(\tau\) 非固定的原列。所有这些列在 ILC27 的测试中一起失去区分。

ILC24 不推出 \(\zeta\) 恒等。以三点离散傅里叶矩阵为 \(U\)，\(\sigma\) 与 \(\zeta\) 都是否定置换，\(\tau=I\)，全部点连通。ILC25–29 的代数条件可与反射奇线并存。这个对照没有四维原场。

## 5　适用边界

本轮削掉的是原横轴有限首簇内的非交换矩阵块，并把相接测量的必要条件下推到 ILC27–29。没有给出整墙条件核的低秩，也没有判定两份基是否只相差置换。一个正锥的原子是正半定核，不必逐元非负，不能把原子解释成可抽样的单个原场。原列则逐元非负，不必是正半定核。这个区分在上述三点表上已存在。

* 紧致 \(U(1)\) 或三色 Maxwell 的短距对照不破坏这里的反射几何。方盒 \(x=Y\) 时纵模 \(YE=2\pi\) 与固定 \(Y\) 后 \(x\to\infty\) 时的零极限不同。本文不从单盒热谱推出纵向间隔。
* 四维共形例（伴随 Banks–Zaks、热边界 \(\mathcal N=4\)）如果满足相应正性和首簇假设，同样要满足这些矩阵限制。因此没有单独排除共形窗口。
* 固定 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界几何不在四轴同比升层的取法之中。

无新增生产样本，无统一物理低温上端，未推出指定相正隙。独立标量检查、非交换转置反例和本轮三件附稿详见[审计](math_tools/handoffs/2026-12-15/physical-interlace254/INPUT.md)。
