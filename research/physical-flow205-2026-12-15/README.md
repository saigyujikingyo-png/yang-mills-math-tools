# 第 205 轮　沿原补弧传播的两侧电面力

2026-12-26。接 [JM](math_tools/handoffs/2026-12-15/physical-joint204/README.md)、[NS](math_tools/handoffs/2026-12-15/physical-score204/README.md)、[DG](math_tools/handoffs/2026-12-15/physical-global204/README.md)。[同批分工](math_tools/handoffs/2026-12-15/physical-flow205/INPUT.md)　[短时补口 NF](math_tools/handoffs/2026-12-15/physical-flux205/README.md)　[长段重排 ES](math_tools/handoffs/2026-12-15/physical-seam205/README.md)　[联合谱 DA](math_tools/handoffs/2026-12-15/physical-array205/README.md)。

**可直接检验的量。** 在时间零钉住整片，保留其余全部真场和时间键。只在两头各取第一层电面切向力。用原补弧上的条件一形式热流，将一头的导数传到另一头，求有符号迹并对辅助时间积分。结果恰是热列在原片上的完整梯度费用。可以在积分开头减掉任意一个固定倍数的 \(N^2/\log N\) 中足够小的一段，剩下的配对也可用一份低频滤波给出，舍去误差比格距的任何给定幂还小。两个程序均无须逐口解原片预解式。

这里给出三个不同的反向检验。

1. 只需按过去真时间键对齐的**一侧**电面力自相关。若固定管长下，条件居中后 \(N\) 倍低频自相关总和的期望有有限上包，即使上包对管长任意增长，也能选一列事前正宽，保住原片单位系数下的热编号。谱滤波可用固定的高次预解式，时钟为 \(N^2\)，不需覆盖所有短辅助时间。
2. 两侧按一形式热流直接交乘可免去条件均值与两份独立补弧。试验只收跨整条补弧的有符号响应。正失配对这些响应给定量下端。可在每个构形的任意试方向上使用传播界。
3. 对单片单位系数动力学，另可按 NF6–15 只补一个随机口，去掉 JM18 的二矩假设。对真全场同步更新，DA15–19 给固定小圆上的必要条件。ES3、ES18 给一根很短的贴片墙如何承担整条长管信息的检验。

**限制。** 本轮推导把要证的上端转成可测的量。没有在原 Wilson 提取上证明所需上端，也没有把辅助扩散的谱当作原物理谱。

## 1　两头都在，钉住一张片

沿 [JM §1](math_tools/handoffs/2026-12-15/physical-joint204/README.md) 的同一 \(SU(2)\) 四维各向同性基本表示 Wilson 史，正向边概率 Haar、单位三球度量，正面半迹一次，点规、整数重数、通量、真时间键、Gauss 迹均保留。普通 S1、标准热秩有界和普通压力正峰同列。按 \(u_m=2^mu_0\) 量长，普通周期 \((t,x,y,z)=(4,T,8,32)\)，\(N\) 为时间整圈格数。每个有限 \(T\) 先定有限物理菜单、正宽、余量和精度，先读充分晚原外盒及各自充分细格的二重限，再增物理层，最后增 \(T\)。\(o_*(1)\) 按固定菜单读至层限。以下有限格公式仅需 \(8\mid N\) 且各轴有足够格步，所有平移和时间分割用真整步。调用 EA 与硬编号时另加换轴首分量的单片消失。

时间首根归一一步为 \(S\)，\(K_j=\operatorname{Tr}S^j,\ K=K_N\)，\(U=X_0,\ Y=X_{N/2}\) 为两张完整的对径片。令
\[
 d_N(u)^2=S^N(u,u),\quad \pi(du)=d_N(u)^2du/K,\qquad
 F(u)(y)=\frac{\sqrt K\,S^{N/2}(u,y)}{d_N(u)d_N(y)} .
 \tag{FL1}
\]
\(F^2\) 是 \(Y\mid U\) 对 \(\pi\) 的密度。将相邻空间片用真时间键沿两个方向搬至 \(U\) 标架，邻片边分别变为三边乘积 \(V_{\pm,e}\)。在欧氏四元数中以 \(P_u\) 表球切投影。定义
\[
 X_{\pm,e}=\sqrt\beta P_{U_e} V_{\pm,e},\qquad
 C_\pm=X_\pm-E[X_\pm\mid U],\qquad
 C_{\pm,v}=\langle v,C_\pm\rangle.
 \tag{FL2}
\]
测试方向 \(v\) 为固定 \(U\) 下的任意实单位切向量，允许依赖完整 \(U\)，不读补弧。将 \(C_\pm\) 看作从切空间到条件 \(L^2\) 的算子。给 \(U,Y\) 后两条半圆真臂反向同律、相互独立，\(d_U\log F/\sqrt\beta\) 正好是 \(C_+\) 给 \(Y\) 后的预测。原因是微分分子时的半磁力与 \(d_N\) 导数的磁力相消。于是 [NF17–18](math_tools/handoffs/2026-12-15/physical-flux205/README.md) 给逐 \(U\) 式
\[
 \boxed{\quad M(U)=\beta^{-1}d_U F^*d_U F
    =C_+^* C_- = C_+^* P_Y C_+ \succeq0 .\quad}                   \tag{FL3}
\]
这里 \(P_Y\) 在给定 \(U\) 的条件底上再给 \(Y\)。没有把 \(C_+\) 的自方差当作交叉。

固定 \(U\) 后对其余**全部原边**取 \(D=\beta^{-1/2}d\)，
\(H=D^*D\)，一形式算子记 \(H_1\)。作用和 \(V=-\sum_p\Re P_p\)。保留条件底作伴随。[WF4、10](math_tools/handoffs/2026-12-15/physical-forms162/README.md)、[DG5](math_tools/handoffs/2026-12-15/physical-global204/README.md) 的分部给
\[
 H_1D=DH,\qquad
 H_1=DD^*+\beta^{-1}d_1^*d_1
    =\beta^{-1}(\nabla^*\nabla+2I)+\operatorname{Hess} V.
 \tag{FL4}
\]
\(d_1\) 是未缩放的外微分。有限格底紧致、连通、光滑且严格正，常数外 \(H\) 首根正。对精确一形式只用其非零谱，无需断言 \(H_1\) 在全部方向一致可逆。逐项求谱或对热流分部，
\[
 \boxed{\quad
 v^\top M(U)v
    =\int_0^\infty
      \langle D X_{+,v},e^{-t H_1}D X_{-,v}\rangle\,dt .
 \quad}                                                            \tag{FL5}
\]
内积包括补弧真条件平均。谱积分绝对收敛可先将两种自配对 Cauchy，积分分别是两个有限方差。式中不需计算 \(\bar X\)。辅助热流针对整个补弧，不是就一个电核作条件处理。每个正 \(t\) 的交叉不预设符号。

## 2　真实补弧上的有限传播估计

以活动原边为图顶点，异边共面则相邻。所有导数均在条件底上求。写
\(H_1=L+B\)，\(L\) 为逐边三维槽的对角压缩，故 \(L\ge0\)，无需磁权点态凸。共面 Hessian 异槽块的范数至多一，最大度十八，故 \(B\) 有限程一且 \(\|B\|\le18\)。重复共面时按重数。令 \(\mathcal S_\pm\) 为两头电面力导数的支撑。逐条三边路分别微分，等距左右乘，单根时间键在一头最多出现在六条路径中。因此
\[
 \|D X_{\pm,v}\|^2\le 18 |v|^2,\qquad
 \operatorname{dist}(\mathcal S_+,\mathcal S_-)\ge N-2 .
 \tag{FL6}
\]
第二式按起点时间层 \(0,\ldots,N-1\) 编号。第一头只读 0 的时间键和 1 的空间边，末头只读 \(N-1\) 的空间边和时间键。原 0 的空间边固定，跨缝面不再给两个活动槽连接 \(N-1\) 与 0。邻槽时间号至多差一。到 \(Y\) 的所有动边也至少隔 \(N/2-1\) 步。

给定一形式 \(a\) 及其支撑 \(\mathcal A\)，设 \(\mathcal B\) 与之至少隔 \(j\ge1\) 步，\(\mathbf 1_{\mathcal B}\) 按槽截断。下列论证不截断作用或场。对 \(u(\tau)=\cos(\tau\sqrt{H_1})a\)，
\[
 u(\tau)=\cos(\tau\sqrt L)a-
   \int_0^\tau \frac{\sin((\tau-r)\sqrt L)}{\sqrt L}\,B u(r)\,dr .
 \tag{FL7}
\]
取 \(\tau\ge0\)，负时反射。零根处按连续值。一阶积分核范数至多 \(\tau-r\)，每次 \(B\) 最多跨一边。迭代 \(j\) 次之前的项在 \(\mathcal B\) 上严格为零。末项用 \(\|u(r)\|\le\|a\|\)，逐个积分得
\[
 \|\mathbf 1_{\mathcal B}\cos(\tau\sqrt{H_1})a\|\le
     \frac{18^j|\tau|^{2j}}{(2j)!}\,\|a\|.
 \tag{FL8}
\]
这是有界扰动波方程的强连续积分式，可先对算子域初值求解再稠密延拓。对角部分即使在每个槽上仍读全场，也不改变槽支撑。把 \(a\) 换成初速度，\(u(0)=0\)，同法有
\[
 \begin{split}
 b(\tau)&=\frac{\sin(\tau\sqrt{H_1})}{\sqrt{H_1}}a,\\
 \|\mathbf 1_{\mathcal B} b(\tau)\|&\le
      18^j|\tau|^{2j+1}\|a\|/(2j+1)!,\\
 \|\mathbf 1_{\mathcal B}\sqrt L b(\tau)\|&\le
      18^j|\tau|^{2j}\|a\|/(2j)! .
 \end{split}                                                       \tag{FL9}
\]
末式只在最外侧将正弦核的范数界换成一，其余迭代同前。由 \(\|D^*v\|^2\le\langle v,H_1v\rangle\) 和 \(\mathbf 1_{\mathcal B}\) 与 \(L\) 交换，
\[
  \|D^*\mathbf 1_{\mathcal B}b(\tau)\|
    \le (1+\sqrt{18}|\tau|)\,2^{-2j}\|a\|
          \quad (|\tau|\le j/16).                               \tag{FL10}
\]
确实 \((2j)!\ge(2j/e)^{2j}\)，且 \(e\sqrt{18}/32<1/2\)。截断一形式可进型域，因有界的异槽扰动不改变型域。该论证没有任何沿场传播的全局 Lipschitz 常数。

## 3　用中片的条件投影消掉快成分

令 \(j=N/2-1\)，仍取给定 \(U\) 的条件底。只对一头作估计。记 \(C=C_{+,v},\ a=D X_{+,v}\)。由交织或对非零谱逐根计算，
\[
 (1-\cos(\tau\sqrt H))C
 =D^*\int_0^{|\tau|} b(r)\,dr,\qquad
 P_Y D^*\mathbf1_{Y^c}=0 .                                        \tag{FL11}
\]
末式按积分中每个型域一形式解释，先以只读 \(Y\) 的光滑函数配对，再稠密延拓。槽截断只留中片的空间边，时间键不留。FL6、10 给
\[
 \|P_Y(1-\cos(\tau\sqrt H))C\|\le
     \sqrt{18}|\tau|(1+\sqrt{18}|\tau|)4^{-j}|v|
          \qquad(|\tau|\le j/16).
 \tag{FL12}
\]
这一步免去了整个力的 \(L^2\) 上端，包括可能随裸参数增长的部分。

取任意偶数 \(m\ge2\)。平均 \(m\) 个独立均匀 \([-j/(16m),j/(16m)]\) 之和的波，所得谱滤波为
\[
 w_m(\lambda)=
 \left(\frac{\sin b}{b}\right)^m,\quad b=\frac{j\sqrt\lambda}{16m},
 \qquad 0\le w_m^2\le\min(1,b^{-2m}) .
 \tag{FL13}
\]
零处取一。下文 \(C_\pm\) 仍指算子，误差 \(\eta_N=\sqrt{18}(j/16)(1+\sqrt{18}j/16)4^{-j}\)。直接三角不等式得
\[
 \boxed{\quad
 \sqrt{v^\top M v}\le
     \|w_m(H)C_{+,v}\|+\eta_N |v|,\qquad
 M\preceq2C_+^* w_m(H)^2 C_++2\eta_N^2 I .
 \quad}                                                           \tag{FL14}
\]
给 \(U\) 后的几何、槽、测试方向与全部系数都保留。可把 \(+\) 换为 \(-\)。固定 \(m\) 时 \(w_m(\lambda)^2\le c_m(1+N^2\lambda)^{-m}\)，例如 \(c_m=(1+(64m)^2)^m\) 足够。右侧的高次预解式是条件标量热流在 Gamma 时间的均值。对 \(X_+\) 用两份独立条件根作差再乘 \(1/2\) 可消去均值，各根内部沿同一个条件热流。直接删去居中会引入守恒常数。

还可选择真正的硬窗。对任意固定 \(d>0\)，取偶数
\(m=2\lceil(d+4)\log N\rceil,\ R_d=(128 m)^2\)。
当 \(N^2\lambda>R_d\) 时 \(b\ge2\)。用 \(\|D C\|^2\le18|v|^2\) 而不用 \(\|C\|\)，得到
\[
 \begin{split}
  &C_+^* w_m(H)^2 C_+\preceq
    C_+^*\mathbf1_{(0,R_d]}(N^2H)C_+
        +18\,\frac{N^2}{R_d}\,4^{-m} I,\\
  & M\preceq2\sum_{0< N^2\lambda_i\le R_d}
                b_i b_i^*+ O_d(N^{-d}) I,\quad
       b_i=E[X_+\varphi_i\mid U].
 \end{split}                                                       \tag{FL15}
\]
\(\varphi_i\) 是给 \(U\) 后全部剩余时空上 \(H\) 的正谱正交单位实函数，包括全重数。\(b_i\) 仅在此式指电面力响应。窗和不依赖重根内的选基。硬窗宽度为 \(O_d(\log^2 N)\) 倍扩散尺度。缩成固定倍需要额外输入。固定阶软窗则可免这项对数。

## 4　两侧有符号读法

给两支力配以任意 \(v,w\)，对 \(|\tau|\le (N-2)/16\)，有
\[
 \begin{split}
 &\langle C_{+,v},(1-\cos(\tau\sqrt H))C_{-,w}\rangle\\
 &\quad=\int_0^{|\tau|}
  \left\langle D X_{+,v},\frac{\sin(r\sqrt{H_1})}{\sqrt{H_1}}D X_{-,w}\right\rangle dr,
 \qquad |\text{右端}|\le9|\tau|^2\,4^{-(N-2)}|v|\,|w|.
 \end{split}                                                       \tag{FL16}
\]
由 FL9 可知，估计同样不含裸参数。故对任意上述 \(m\)，
\[
 \|M-C_+^*w_m(H)^2 C_-\|_{\rm op}\le 9(N/16)^2\,4^{-(N-2)} .
 \tag{FL17}
\]
这里是两次卷积，支撑半径 \(2j/16\) 正好不超过许可范围。由 FL15 的尾项和 Cauchy 还可以把滤波交叉局限在同一低窗，但窗内仍保留 \(w_m^2\)。两量不能分别硬截至一再相减。时间镜面保持 \(U\)，反射交换 \(C_+,C_-\) 且与 \(H\) 对易。故交叉正好是偶源 \((C_++C_-)/\sqrt2\) 与奇源 \((C_+-C_-)/\sqrt2\) 两份滤波自配之差的一半，偶源要去常数。交叉不是逐特征值的正权。

若不想计算恒定分量，直接用 FL5。在 \(0<t\le N^2/(B\log N)\) 时将 \(e^{-tH_1}\) 写成方差 \(2t\) 的高斯波平均。FL8 及尾概率给被积双线性型的算子范数上界
\[
 18\{4^{-(N-2)}+2\exp[-(N-2)^2/(1024t)]\}.
 \tag{FL18}
\]
因此给任意 \(d>0\)，取 \(B=4096(d+10)\)，从该起点到无穷大的积分代替 FL5，算子误差 \(O_d(N^{-d-6})\)。即使乘 \(N\) 再按 \(O(T N^3)\) 个切方向求迹也只损 \(O_d(TN^{-d})\)。取不同 \(d\) 时起点随之改。结论没有把 \(N^2/\log N\) 换成固定比例 \(N^2\)，也不允许按每个辅助时间舍去负项。

## 5　有限热列降到算子范数

有一个较省的选择。固定 \(T\) 时不需要对越来越多的切向槽作迹。沿 [SL18](math_tools/handoffs/2026-12-15/physical-slit203/README.md) 取
\[
 I=\{i:-N\log z_i\le 2\log R+2T\},\qquad
 R=K_{N/2}/K,\quad Z=F_I,\quad l=|I|\le K R^2e^{2T},\quad
 E\|F-Z\|^2\le e^{-T}.                                              \tag{FL19}
\]
列补零。实正交热基 \(\psi_i(y)=\sqrt K\,\phi_i(y)/d_N(y)\) 中 \(\phi_i\) 以 Haar 归一。给 \(U=u\) 后，
\[
  \zeta_{i,u}(y)=\psi_i(y)/F(u)(y),\quad
  E[\zeta_{i,u}\zeta_{j,u}\mid u]=\delta_{ij},\qquad
  \beta^{-1/2} d Z_i(v)=E[\zeta_{i,u}(Y)\, C_{+,v}\mid u].
 \tag{FL20}
\]
这是因为 \(d F(v)=\sqrt\beta F P_Y C_{+,v}\)，且条件密度为 \(F^2\)。给 \(u\) 正交，无需 \(\zeta\) 逐点有界。记 \(\Sigma_l(B)\) 为非负矩阵前 \(l\) 个特征值和，缺补零。对
\(B_m=C_+^*w_m(H)^2 C_+\)，有
\[
 \begin{split}
 \mathcal E_T&=(N/\beta) E_\pi\|d Z\|_{\rm HS}^2
       \le N E_\pi\Sigma_l(M)\le l N E_\pi\|M\|_{\rm op},\\
 \mathcal E_T&\le 2N E_\pi \Sigma_l(B_m)+2lN\eta_N^2.
 \end{split}                                                        \tag{FL21}
\]
首式由输出维数及 \(0\preceq\beta^{-1} d Z^* d Z\preceq M\)，或直接用 FL20。**先按原热谱截列才取 \(N\) 倍能量。** 这一步没有给截断尾的梯度作小量，也不将 \(l\) 移入一个需对 \(T\) 一致的有界常数。

\(G\) 为初片的一条预定缺口，沿长轴 \(x\) 宽 \(0<g\le T/8\)。含口边栏占比 \(a_G\le(g+O(N^{-1}))/T\)。余片 \(A\) 完整保留。令
\(L_G=(N/\beta)d_G^*d_G\) 按**初片边缘** \(\pi\) 取伴随。由全重根截断在平移下的等变性、未给余片前的平移对称，
\[
 \langle Z,L_G Z\rangle\le a_G\mathcal E_T,\qquad
 D_s(G)=2\langle F,(1-e^{-sL_G})F\rangle
   \le 4e^{-T}+4s a_G\mathcal E_T .                                  \tag{FL22}
\]
\(L_G\) 只用来写二次型，谱上的 \(1-e^{-x}\le x\) 和三角不等式已足够。对任意 \(0<\epsilon<1\)，若 \(D_s(G)\ge\epsilon\)，则
\[
 N E_\pi\|B_m\|_{\rm op}\ge
       \frac{\epsilon-4e^{-T}}{8 s a_G l}-N\eta_N^2 .
 \tag{FL23}
\]
硬窗 FL15 可替换 \(B_m\)，另扣 \(18N^3 4^{-m}/R_d\)。即使滤波阶数任取大固定值，或硬窗仅看对数平方倍扩散尺度，每口持续正损失都要求一份按口宽倒数增长的力响应。若用 \(\Sigma_l\) 就免除右侧的 \(l\) 分母。

### 5.1　单片原速度的两种验收方式

只在此处再假定 [EA](math_tools/handoffs/2026-12-15/physical-arms204/README.md) 和 [JM5](math_tools/handoffs/2026-12-15/physical-joint204/README.md) 的开段消失。给 \(A=a\)，记真实口内算子在 \([0,t]\) 的根数为 \(r_a(t)\)，含常数根。也可只计保持余片的点规不变子空间。设 \(r\) 为换轴首簇数。用 JM5 在一张距离 \(d\le e^{-2T}/T\) 的真近片上作用，换回初片只付 \(C\sqrt{Td}+o_*(1)\)。对一份给 \(A\) 的秩 \(n\) 投影，捕获的 \(Z\) 平方均值至多为前 \(rn\) 个降序热权和加误差。确实每份次律 \(\sigma_j\) 都可取其列二阶矩的前 \(n\) 维，合并至至多 \(rn\) 维，次律之和不超过 \(\pi\)。在 \(r_a(t)\le n\) 时，将 \(Z\) 的低窗投影写成至多 \(n\) 项标量函数乘列向量，取这些列向量的张成空间。高窗平方质量按 FL22 除以 \(t>0\) 付。因此
\[
 \boxed{\quad
 \Pr\{r_A(t)\le n\}\le
 \sum_{i\le rn}p_i^\downarrow + a_G\mathcal E_T/t
                   + C e^{-cT}+o_*(1).
 \quad}                                                             \tag{FL24}
\]
给 \(n>0\)，首项至多 \((rn e^{-\mathcal R_\theta})^{\theta/(1+\theta)}\)，
\(\mathcal R_\theta=-\theta^{-1}\log\sum p_i^{1+\theta}\)。因此本节只需下列输入之一在预定的无界 \(T\) 列上成立，每个量均先按该 \(T\) 读原极限的共同上包。
\[
 \begin{array}{ll}
 \text{双侧}&\limsup_* N E_\pi\|M\|_{\rm op}<\infty ,\\
 \text{单侧}&\limsup_* N E_\pi\|C_+^*(1+N^2 H)^{-m}C_+\|_{\rm op}<\infty
                  \quad\text{某个固定偶数 }m\ge2,\\
 \text{硬窗}&\limsup_* N E_\pi\|\sum_{0<N^2\lambda_i\le R_d}b_i b_i^*\|_{\rm op}
                          <\infty\quad\text{某个固定 }d>2 .
 \end{array}                                                        \tag{FL25}
\]
有一个成立即得 \(\limsup_*\mathcal E_T<\infty\)。对任意预定正列 \(s=s(T), t=t(T)\)，可先选正物理宽 \(g(T)\) 使 \(a_G\mathcal E_T(s+t^{-1})=o(1)+o_*(1)\)。在 JM6 的慢对角上取 \(n=\lfloor\exp(\mathcal R_\theta-2w/\theta)\rfloor\)。FL24 说明典型余片上仅 \([0,t]\) 即容纳 \(\exp((h_*-o(1))T)\) 个方向，\(h_*=A(4)-4A'_+(4)\) 沿用 NG59–61 的记号。还可令 \(m_0^2D_s(G)=o(1)+o_*(1)\)，用 JM6–10 同一指数钟编号，交叉赢家失率的均值至多 \(C m_0\sqrt{D_s(G)}\)。选一张事前表，同时给出
\[
 \log M_{\rm lab}=(h_*+o(1))T,\quad
 \operatorname{TV}({\cal L}(A,I(U)),{\cal L}(A)\otimes{\rm Unif}_{M_{\rm lab}})=o(1),
 \quad\Pr(I(U_s)\ne I(U))=o(1) .                                    \tag{FL26}
\]
这里先用矩阵 \(M\) 控制截列能量，后用**完整** \(F\) 选号，\(I(U)\) 为硬编号，和截列指标集 \(I\) 区分。\(U_s\) 从初片真平衡沿 \(L_G\) 演化，单位系数。结论只对事前选定的更新。适应性选择漏读位置的静态保护仍用 JM7，不附加对每个已知余片的条件能量上端。

**逆向分支。** 若想排除每个预定正宽上的这批单位系数慢模，可先给某些宽的低窗计数上端，使 FL24 左端有固定正下端。对每个这样的宽，FL21、24 就把它转为对同一条件补弧低谱力的下端。若保护断言在每个无界子列上都失败，则 FL25 的每个有限上包方案都必须失败。光有辅助小根不能推出失配，还需它们与边界电面力配对。

## 6　力的负阶范数与可构造的测试

FL25 的单侧方案有一个只需**一次**条件散度的充分条件，不用逐方向求条件谱。仍在给 \(U\) 的真实补弧上。取任意线性列 \(Wv\) 值为该补弧的一形式，逐列在 \(D^*\) 的域。令 \(B=C_+-D^*W\)。用 \(D\) 的极分解或对 \(H\) 的谱逐项计算，得
\[
 \begin{split}
 \langle C_{+,v},(1+N^2H)^{-1}C_{+,v}\rangle
 &=\inf_{\omega}
       \{\|C_{+,v}-D^*\omega\|^2+N^{-2}\|\omega\|^2\},\\
 \mathsf L_N&=N E_\pi\|B^*B+N^{-2}W^*W\|_{\rm op}.
 \end{split}                                                      \tag{FL27}
\]
极小取 \(\omega=N^2 D(1+N^2 H)^{-1} C_{+,v}\)，同一解线性地处理所有方向。故 \(\limsup_*\mathsf L_N<\infty\) 足以进入 FL25，允许先给 \(U\) 选整列 \(W\)。有量纲地说，\(\|W\|_{\rm op}^2\) 收 \(O_T(N)\)，残差平方收 \(O_T(1/N)\) 即够。若只用近似居中，因 \(D^*W\) 在每个 \(U\) 上均值零，按任意 \(U\) 可读预测扣 \(X_+\) 仍给同一上界。误差的大数计数须在**同一个**条件根上作矩阵比较。FL27 不是 FL25 的必要条件，前者更重视高频。

另一种证书让剩余源再作一次散度。给 \(m=2\)，取任意补弧标量列 \(Z_1\in\operatorname{Dom}H\)，用
\[
 \| (1+N^2 H)^{-1} C_{+,v}\|
 \le\|(C_+-H Z_1)v\|+N^{-2}\|Z_1 v\| .                            \tag{FL28}
\]
此处对应的平方预算为 \(O_T(1/N)\) 和 \(O_T(N^3)\)。FL27–28 只需证书代回原测度时的上端。它们不要求证书本身逼近谱逆，也未证明有给定复杂度的普适证书。

### 6.1　自由场的正检验及紧群的反向检验

取非零横振子，时间作用为
\(\beta\sum_i[(x_{i+1}-x_i)^2+\mu^2 x_i^2]/2\)。固定 \(x_0\)，剩下的 \(N-1\) 个点精度除去 \(\beta\) 后为
\(A=\operatorname{tridiag}(-1,2+\mu^2,-1)\)。\(C_+\) 对应 \(\sqrt\beta\) 倍居中的 \(x_1\)，\(C_-\) 对应 \(x_{N-1}\)。这是 FL3–5 的平直版本。记 \(\cosh\nu=1+\mu^2/2,\ \lambda_k=\mu^2+4\sin^2(k\pi/(2N))\)。则
\[
 \begin{split}
 M&=(A^{-1})_{1,N-1}=\sinh\nu/\sinh(N\nu)\le N^{-1},\\
 N\langle C_+,(1+N^2H)^{-m}C_+\rangle
  &=2\sum_{k=1}^{N-1}\frac{\sin^2(k\pi/N)}
                   {\lambda_k(1+N^2\lambda_k)^m}
   \le 2\sum_{k=1}^\infty(1+N^2\mu^2+4k^2)^{-m}.
 \end{split}                                                       \tag{FL29}
\]
第一行可用二阶差分的两端解，第二行用正弦正交基。零质量只取固定端的极限。相应 FL27 可显式取 \(\omega=A^{-1} e_1\) 作常向量场，每个分量为 \(\sinh((N-i)\nu)/\sinh(N\nu)\)，残差严格为零，费用 \(\le N\)（未乘 \(N^{-2}\)）。多横模取正交直和即可。三色 Maxwell 去掉平坦零模后，空间频率按最短整数指标 \(p\) 取，\(N^2\mu^2\gtrsim(p_x/T)^2+p_y^2+p_z^2\)。对 \(m>2\) 上界再按空间模式求和为 \(O(T)\)，因一维 \(p_x\) 和可按 \(T\) 倍积分上代，其余三指标按壳求和。\(m=1\) 的算子范数已有界，迹估计却不由这项求和给出。若硬窗 \(R_d\) 增长，单侧硬截取可能留下随 \(\log N\) 增多的贡献，FL25 中三种方案不作等价主张。

再看 [NG29–52](math_tools/handoffs/2026-12-15/physical-native203/README.md) 的固定双峰势、单位四元数链。两头都只有一根邻点，固定初点后对应 FL6 的路径更短。单点势只入对角槽，图距离和有界异槽估计仍成立。NG52 对**第二个单独的热坐标**已有 \(N\beta^{-1}E|d Z_2|^2\to\infty\)。FL20、14、15 遂给
\[
       N E\|M\|_{\rm op}\to\infty,\qquad
       N E\|B_m\|_{\rm op}\to\infty
                                                                    \tag{FL30}
\]
并且硬窗中同样发散。尺度 \(N\asymp e^{\Gamma\beta}/\beta\) 与固定势都沿原例。这是对自动上端的反例，保住正传递、光滑紧变量和局部有界 Hessian，没保四向原 Wilson 作用或换轴开段消失。

### 6.2　三把反查和物理断点

* 紧致 \(U(1)\) 也可有传播估计，需另计绕数与零模。三色 Maxwell 已通过 FL29。方盒 \(x=Y_{\rm box}\) 第一波的 \(Y_{\rm box}E=2\pi\) 与先细化再固定 \(Y_{\rm box}\) 拉长 \(x\) 得零并不矛盾。FL25 即使通过也还要结合消失支和对慢根的**反向**限制，才可能排除该支。
* 带物质的 Banks–Zaks 与热边界 \(\mathcal N=4\) 均未验证有 FL6 的原作用与条件槽支撑。仅靠几何或 FL29 的尺度不能排除共形热谱。将费米子积分后的行列式径直当作有限程异槽会丢失路径。
* 固定物理解禁闭临界点 \(Z_c\) 在 \(u_m\) 单位下趋零。此处只在 \(4u_m\) 真热长的共同提取内作条件检验，不主张越过临界短圆的统一不等式。裸扩散时间的单位不决定物理质量。
* 前进处在于把 JM18 所涉的未知量分开了。NF6–15 在附一次补口时不再要得分二矩，FL15–25 则把无需补口的单片问题转到钉住初片的补弧低谱和电面力上。原 Wilson 史能否避免 FL30 那样的逃逸仍未证。

## 7　交叉复核与复算范围

* 对 [NF4–15](math_tools/handoffs/2026-12-15/physical-flux205/README.md) 独核。\(A_i\) 的伴随含全部四维外场，口可乘只因给定共同外场后互不共面。给谱点 \(\lambda\)，\(\sum_i\lambda_i b_i^2\) 可用 \(\lambda_i/(1+t\lambda_i)^2\le1/(4t)\) 乘 \(k(1-h)^{2k}\) 控制，后者至多 \(1/(2h)\)。补口删掉时一口的高频不再受控。将新点的整片流换成旧点的流或沿高斯读数重加权会改变 NF10。JM 的原 \(B\) 流保留时，多付一份 \(\sqrt d\)。这与 FL5 分别是单片和补弧的分部。
* 对 [ES3–6、13、20a](math_tools/handoffs/2026-12-15/physical-seam205/README.md) 独核。在真时间 0、2 的两片之间，重排第二片只在开段内做。固定切面的公共边 \(E\)，两根权交叉后，左端与右端合用的匹配只给 HS 收缩，不直接给算子范数收缩。把单个换接圈长度 \(k\) 保留为 \(4k\) 才能用真迹。两段半移时先用两个 \((Y,R)\) 边缘的最小值作底，成对使用 \(u\ge-2\log b\) 再 Jensen，得到 \([D(4)-D(8)/2-o(1)]T\) 的短墙条件信息下端。这里看到了真实段内场。短墙贴着第二片，**下端本身可能来自短距信息**，不能只从四道墙总面积小推出矛盾。
* 对 [DA13–19](math_tools/handoffs/2026-12-15/physical-array205/README.md) 独核。给共同外场后各竖段张量积，在同一联合谱点 \(z=\prod z_i\) 上有 \(z^2\sum_i(1-z_i)\le z(1-z)\le1-z\)，由 \(\prod z_i^{-1}\ge1+\sum(1-z_i)\)，零根单独成立。须先对每列共同平滑，再分摊短距方差。DA15 对全场单竖段给固定圆检验，FL22 对单片边缘给单位速度检验，二者的条件底不同。
* 与 [JM6–10](math_tools/handoffs/2026-12-15/physical-joint204/README.md) 交叉检查，硬号熵率的应用要同时取 \(m_0(T\Lambda)^{1/4}\to0\) 或本稿 \(m_0\sqrt{D_s(G)}\to0\)。条件 \(T\Lambda=o(1)\) 足以事前降慢 \(m_0\)，没有固定速度的声称。

复算用同目录 `python3 -IB check.py --lean`。702 个有限双臂条件根检查 FL3、20 的两种算法及数值微分。全部 702 例把自方差当成交叉时迹都变大。60 个反射分块高斯桥检查 360 次波、240 次滤波与 240 次残差最小二乘。另有 245 项正弦谱和及 5481 项有理数检查。Lean 4.32 仅核 31 条标量与有限和，不承担连续群算子域、原限或热谱论证。[外部复查](math_tools/handoffs/2026-12-15/physical-flow205/WATCH.md) 同步 GitHub 的六条 Chat 侧 Astra Pro 公开分支，头与第 200 轮相同。各稿均无四维生产采样，不改三座封存底库。未证明质量隙。
