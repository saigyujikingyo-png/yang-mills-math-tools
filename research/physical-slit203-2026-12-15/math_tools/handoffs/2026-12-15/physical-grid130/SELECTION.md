# 第 130 轮补充　选中编号的条件律和长网格的联合信息

沿用[本轮 GG1–25](README.md) 的原历史、普通 S1、完整 Gauss 热表、共同四体积减法及峰心分支。以下都是这些前提下的条件推论。每层先定有限的物理布局和辅助时长，按相容整步加细、扩外盒，再沿物理层取列。所用密度和条件概率都在真实有限原格上计算。对数用自然底。

* **看完场再挑子网格。** 把选出的编号真正放进条件后，先按选中大小归一再按编号平均，GG22 的每格室下端仍成立。若再报其它内容，GS3–5 给出应扣的信息量。
* **峰圆的长网格。** 在同一段 \([0,T/4]\) 内放 \(N_B\asymp L^{5/3}\) 个格室。两份错位子律上的共同下端给峰圆自身的联合条件互信息至少 \((\delta/2-o(1))N_BL\)。GS25–27 再沿整圈排四段，合计 \(4N_B\) 个格室，系数不变。这里保留预定间隔，未把所有原边都加入条件。
* **高权开段。** 对长度 \(o(T)\) 的开段，按 [CT9–11](../physical-cut127/README.md) 选出的同一批态可用每格室 \(1/2-o(1)\) 的系数。对长度 \(\theta T\) 的开段，GS18–20 给出同态路径上的同时成功概率，GS23–24 按全部返回路径的平均占用时间加强互信息下端。此时也能取 \(\asymp L^{5/3}\) 个格室。

## 1　选择编号也放进条件

### 1.1　选前、选后两份条件密度

令 \(\mathcal A\) 是含 \(N\) 个格室的网格，\(\mathbf Y=(Y_a)_{a\in\mathcal A}\) 保留各格室的原场。\(W_a,E_a,M_a\) 分别为两面短墙、两张时间端片及中片。下标 \(A\) 表示子集内所有格室的联合，粗体 \(\mathbf W,\mathbf E,\mathbf M\) 表示当前整份网格的联合。按 GG1 处理交线和横跨区间的边。记
\[
 B_A=(W_A,Y_{A^c}),\quad K_A=\prod_{a\in A} K_{W_a}(M_a\mid E_a),
 \quad \chi_A=i_H(M_A:E_A\mid B_A).
\]
其中 \(i_H(M:E\mid B)=\log[H(M\mid E,B)/H(M\mid B)]\)。先令 \(H\) 为任一满足 [GG16](README.md) 的网格概率律，故
\[
 H(M_A\mid E_A,B_A)=K_A.
 \tag{GS1}
\]
这包括普通短圆 \(\rho\)、峰圆 \(\mu\) 和两端权在格室以外的 [CV11](../physical-cover126/README.md) 开段律。两份错位筛选后的律不预设 GS1。

从整份 \(\mathbf Y\) 作任意有限值随机报告 \(S\)，可另外使用独立随机数。每个正概率值 \(s\) 指定非空集合 \(A_s\) 和汇总
\[
 V_s=(W_{A_s},F_s(B_{A_s})),\qquad
 p_s=H(S=s)>0,\qquad H_s=\mathcal L_H(\mathbf Y\mid S=s).
\]
只报编号时可以取 \(S=A\)。允许 \(S\) 记录更多内容。汇总均可取标准 Borel 值可测函数。每个 \(s\) 上暂省略 \(A_s\) 下标，写 \(B=B_{A_s},\,M=M_{A_s},\,E=E_{A_s}\)，并置
\[
 j_s=\log\frac{H_s(M\mid B)}{H(M\mid B)},\qquad d_s=E_{H_s}j_s,\qquad
 \ell_s=i_{H_s}(M:E\mid V_s).
\]
在 \(H_s\) 真样本上有
\[
 \ell_s-\chi_{A_s}
 =\log\frac{H_s(M\mid E,V_s)}{K_{A_s}}
      +i_{H_s}(M:B\mid V_s)-j_s .
 \tag{GS2}
\]
这是插入 \(H_s(M\mid B)\) 后的恒等式。第一项和第二项各自在 \(H_s\) 下有非负均值和至多 \(e^{-v}\) 的 \(-v\) 以下负尾。第一项用 \(K_{A_s}\) 给 \(E,V_s\) 后归一，未对 \(H_s\) 假定真桥。相对熵链式给
\[
 0\le d_s\le D(H_s\Vert H)\le\log(1/p_s),\qquad
 \sum_s p_s d_s\le I_H(S:\mathbf Y).
 \tag{GS3}
\]
最后一个上端允许随机报告。若对每个 \(s\) 选中概率 \(H(S=s\mid\mathbf Y)\) 已由 \(B_{A_s}\) 确定，则 \(d_s=0\)。这里可以给出网格内其它格室的任意汇总，没有给出格室之间的空隙。

### 1.2　每格室下端和点态损失

预定一族非空集合 \(\mathcal D\) 包含所有可能的 \(A_s\)。对 \(\tau\ge0\) 置
\[
 G_H(\tau,\mathcal D)=
     \{\chi_A\ge |A|\tau\ \text{对每个 }A\in\mathcal D\}.
\]
记 \(I_s=I_{H_s}(M_{A_s}:E_{A_s}\mid V_s)\)。则
\[
 \boxed{\quad
 \sum_s p_s\frac{I_s+d_s}{|A_s|}
 \ \ge\ \tau H(G_H(\tau,\mathcal D))-\log(2N)-1 .
 \quad} \tag{GS4}
\]
确实，在 \(H\) 下
\[
 \Pr\left\{\max_{A\in\mathcal D}\frac{(-\chi_A)_+}{|A|}>v\right\}
 \le \sum_{j=1}^N\binom Nj e^{-jv}=(1+e^{-v})^N-1 .
\]
当 \(v\ge\log(2N)\) 时右端至多 \(2Ne^{-v}\)，积分给 GS4 所扣的负部。先在 GS2 按 \(H_s\) 取期望，再按 \(p_s/|A_s|\) 求和即可。集合大小可变，GS4 左端是**各条件互信息和费用之和先除各自大小**后的平均。

当 \(S=A\) 只报编号时，按大小分组，
\[
 \sum_s p_s d_s/|A_s|
  \le \operatorname{Ent}(|A_S|)+\sum_{j=1}^N\Pr(|A_S|=j)\log\binom Nj/j
  \le 2\log N.
\]
所以取 GG19 的 \(\tau=L/2-4\sqrt L\) 和全部非空集合，GS4 除以 \(L\) 后，单报编号的 \(\sum_s p_s I_s/(|A_s|L)\) 在 [GG15–22](README.md) 的每个保留态上至少 \(1/2-o(1)\)，在 \(\rho\) 上至少 \(\delta/2-o(1)\)。只报固定大小的掩码时，左端就是把编号加入条件后的互信息除以该大小和 \(L\)。

另取任意非负实数 \(c_s\)，满足 \(\sum_s e^{-c_s}\le1\)。对 \(v>0\)，按实际抽到的 \(S\) 有
\[
 \boxed{\quad
 \Pr_{H,S}\{\ell_S<\chi_{A_S}-c_S-2v\}\le 2e^{-v}.
 \quad} \tag{GS5}
\]
分子项 \(\log[H_s(M\mid E,V_s)/K_{A_s}]\) 在 \(H_s\) 下收一次负尾，按 \(p_s\) 平均。对分母，在未筛选的 \(H\) 下有
\[
 E_H\frac{H_s(M\mid V_s)}{H(M\mid B_{A_s})}\le1 .
\]
给 \(B_{A_s}\) 后对 \(M\) 积分即得，条件零集上也选归一密度版本。该比值超过 \(e^{c_s+v}\) 且实际选到 \(s\) 的概率至多 \(e^{-c_s-v}\)。对所有 \(s\) 求和证毕。只报编号可用 \(c_s=\log N+\log\binom N{|A_s|}\)。若同一集合还可附报 \(D_A\) 种消息，就另加 \(\log D_A\)。取 \(v=\sqrt L\)，当 \(\log N=O(\log L)\) 时，单报编号的每格室损失为 \(o(L)\)。

**额外侧报确实要收费。** 一格室，无墙，\(E\) 在 \(q\) 个字母上均匀，\(M\) 以概率 \(1-1/q\) 复制 \(E\)，否则独立均匀。表严格正，\(I_H(M:E)\ge (1-1/q)\log q-\log 2\)。当 \(M=E\) 时 \(\chi=\log(q-1+1/q)\)，概率为 \(1-1/q+1/q^2\)。取此 \(\chi\) 为阈值，GS4 右端为 \(\log q-O(1)\)。若报 \(S=M\)，则 \(I_s=0,\ d_s=\log q\)。因此 GS4 中信息费用的系数一不能统一调小。这只反查有限概率步骤。

## 2　给短圆自己的号，控制一整份网格的失败概率

### 2.1　几何和两份权重

取 [GG1–2](README.md) 的空间 \((4,8,32)\)，\(F(T)=2X,\ L=\log X,\ c\ge c_*>0,\ T\asymp L\)。峰圆律为 \(\mu\)，平台判别为 \(D,C\)，
\[
 Q=\mu|_{\{D=1,C=0\}},\quad Q'=\mu|_{\{D=0,C=1\}},\quad
 \delta=\mu(D\ne C),\quad \mathcal P=\mu(\cdot\mid D=1).
\]
两份子律不归一。在
\[
 [0,T/4]\times\mathcal S,\qquad
 \mathcal S=[0,2+2\sigma]\times\mathbb T_8\times\mathbb T_{32}
\]
内使用 [CV7](../physical-cover126/README.md) 的整份投影比较，\(\sigma>0\) 固定充分小。两份子律各乘二后质量为 \(\delta+O(X^{-\xi})\)，投影一范数差 \(O(X^{-\xi})\)，且 \(2Q\le(1+O(X^{-\xi}))\mathcal P\)。下文的固定 \(\xi>0\) 可逐处缩小。

取时间周长一的普通圆 \(\rho\)。读号 \(U,J_0\) 分别用 \([1/2,3/4]\)、\([0,1/4]\) 的两张端片，取 GG1 指定的同型 W1 版本。令
\[
 p_u=\rho(U=u),\qquad q_u=(2Q)(U=u),\qquad P_u=\rho(\cdot\mid U=u).
\]
\(\sum q_u=\delta+O(X^{-\xi})\)，且 \(\sum(q_u-p_u)_+=O(X^{-\xi})\)。\(m_0=X+O(1)\) 是号码数，\(p\) 到均匀律的 TV 是 \(O(X^{-\xi})\)。\(p_u=0\) 时取 \(P_u=\rho\)，这些行的 \(q\) 总质量只需付一次负幂。

仍取 \(h=K L^{-1/3}\)，固定 \(K\) 充分大，\(n=\lfloor 1/(16h)\rfloor,\ m=\lfloor\sigma/(4h)\rfloor,\ N=2nm\)。在 \([0,1/4]\) 的第 \(\ell\) 行取时间左端 \(4(\ell-1)h\)。两列空间左端分别为 \(4(j-1)h,\ 2+4(j-1)h\)，\(1\le j\le m\)。每个格室的时空宽度均为 \(2h\)，另两轴全长，\(\mathcal A\) 表示这一份短网格。沿用相同的实际格步余量及半移对齐。以下**重选**名单阈值
\[
 a_L=\log(2+L),\qquad z=L/a_L,\qquad b_z=L/2-3z .
\]
对 \(a\in\mathcal A\)，定义
\[
 Z_{u,a}=\log\frac{K_{\{a\}}}{P_u(M_a\mid W_a)},\qquad
 f_{u,a}=P_u\{Z_{u,a}<L/2-5z\},\qquad t_u=\sum_{a\in\mathcal A} f_{u,a}.
\]
读号 \(U\) 在所有开内部以外，\(P_u\) 自己仍满足 GS1。下文用到
\[
 \boxed{\quad
 \sum_u q_u\min(1,t_u)\le C a_L L^{-1/3}.
 \quad} \tag{GS6}
\]

### 2.2　先选一份与号无关的预测

在 [GG6–9](README.md) 取唯一预测 \(\Psi_a=\rho(M_a\mid W_a)\)，两列同型。其证明对上面的 \(z\) 仍成立。确实 \(\log(nm^2)=O(\log L)=o(z)\)，[CX80](../physical-cone126/FAMILIES.md) 中 \(\min(z/4,\beta L/8)=z/4\) 终成立。故 GG6 的 \(D_L=O(a_L^2/L)\)，其中 \(nL^{-4/3}=O(1/L)\)。GG8 的 \(k_0\asymp L\) 与阈值无关，GG9 给
\[
 \sum_u q_u P_u\left\{\exists a:\quad
        \log\frac{K_{\{a\}}}{\rho(M_a\mid W_a)}<b_z\right\}
       \le C a_L L^{-1/3}.
 \tag{GS7}
\]
没有把 \(m_0\) 份依赖 \(u\) 的预测一起送进 GG6。

### 2.3　以后验名单改用行内分母

对 \(p_u>0\)，在 \(P_u\) 样本上，
\[
 \log\frac{P_u(M_a\mid W_a)}{\rho(M_a\mid W_a)}
   =\log\frac{\rho(U=u\mid M_a,W_a)}{p_u}
       -\log\frac{\rho(U=u\mid W_a)}{p_u}.
 \tag{GS8}
\]
第二项的对数低于 \(-z\) 的并集在 \(\sum p_u\delta_u\otimes P_u\) 下至多 \(Ne^{-z}\)，对整个并集改用 \(q\) 另付 \(O(X^{-\xi})\)。第一项超过 \(z\) 的号码中，先去掉 \(p_u<1/(2m_0)\) 的轻号，总 \(q\) 质量 \(O(X^{-\xi})\)。每格室其余号码至多 \(2m_0e^{-z}\) 个。合并后的名单由 \([0,1/4]\times\mathcal S\) 内的一份记录决定，大小至多 \(2Nm_0e^{-z}\le m_0 e^{-z/2}\)。

在 \(2Q\) 上先用 [P24](../physical-wall120/README.md) 及 [CX26 后的单栏加宽](../physical-cone126/README.md) 估计 \(J_0\) 命中该名单的质量。按 P24 证明中 §5.1 的读号一致性，改为 \(U\) 另付负幂。最后按 [GG23](README.md) 把这一次命中事件转到 \(\sum q_u\delta_u\otimes (P_u)_{\mathbf Y}\)，总费用为
\[
 C\frac{\log(2+z)}{1+z}+O(L^{-1/2})+O(X^{-\xi}).
\]
这与 GS7 合并，给 \(\sum q_u P_u\{\exists a: Z_{u,a}<L/2-5z\}\le C a_L L^{-1/3}\)。最后用 [GG11](README.md) 第一行，只把这一个并集换到行内格室积律，按 \(q\) 平均仍只付负幂。积律内其概率为
\[
 1-\prod_a(1-f_{u,a})\ge1-e^{-t_u}\ge (1-e^{-1})\min(1,t_u),
\]
即得 GS6。\(q\) 只参与加权，上式的独立性仅用于理想积律。

## 3　在峰圆上读 \(B\) 份短网格

### 3.1　合用一份带号的支配

取 \(1\le B\le\lfloor(T/4-1)/2\rfloor\)。把第 \(j\) 份短网格沿时间右移 \(2j\)，可以保留 GG2 的外带 \([-1/16,5/16]+2j\)。各带和读号带的间隔超过一。令 \(\mathcal A_B=\{1,\ldots,B\}\times\mathcal A,\ N_B=BN\)，此后 \(\mathbf Y\) 指全体 \(N_B\) 个格室的联合。这里的 \(B\) 计时间副本，GS1 中 \(B_A\) 始终指外部条件资料。

定义
\[
 J=\sum_u p_u\delta_u\otimes
       \left(\bigotimes_{a\in\mathcal A}(P_u)_{Y_a}\right)^{\otimes B},
 \qquad \gamma=(2Q)_{U,\mathbf Y}\wedge J .
\]
\(\wedge\) 取较小密度。由 GG2 和 GG11，平台律 \(\mathcal P\) 在这些资料上到 \(J\) 的 TV 至多 \(O(X^{-\xi})\)，因 \(B=O(L)\) 可吸收于固定负幂。于是
\[
 \gamma(1)\ge\delta-O(X^{-\xi}),\qquad
 \gamma_U\le q,\qquad \gamma\le J .
 \tag{GS9}
\]
整份网格的真错位子律无需给号独立，也不把 \(U\) 带到 \(Q'\)。

在 \(\gamma\) 上删掉 \(t_u>a_L^2L^{-1/3}\) 的行。由 GS6 和 \(\gamma_U\le q\) 损失 \(O(1/a_L)\)。以 \(Z_{u,ja}\) 表示 GS6 对应位置的平移读数，令
\[
 \mathcal E=\{(j,a):Z_{u,ja}<L/2-5z\},\qquad
 r_B=B a_L^3 L^{-1/3}.
\]
在余下行上直接按 \(J\) 上控，\(E_J(|\mathcal E|\mid U=u)=Bt_u\)，故 \(\gamma\) 中 \(|\mathcal E|>r_B\) 的总质量至多 \(O(1/a_L)\)。若 \(B a_L^2L^{-1/3}=o(1)\)，可直接用 \(Bt_u\) 上控至少一处失败的概率，把 \(r_B\) 改成零，损失 \(o(1)\)。另由 \(P_u\) 的真桥和信息密度负尾，
\[
 J\{\exists(j,a):Z_{u,ja}<-z\}\le N_B e^{-z}.
 \tag{GS10}
\]

### 3.2　只比较预定的联合预测

每个非空 \(A\subseteq\mathcal A_B\) 可事先指定 \(V_A=(W_A,F_A(B_A))\)，其中 \(B_A=(W_A,Y_{A^c})\)。可另指定归一预测密度 \(\Psi_A(M_A\mid V_A)\)。允许每个 \(A\) 同取固定有界数目的方案。给 \(U,V_A\) 后在 \(J\) 中 \(M_A\) 的真预测是
\(\Phi_{u,A}=\prod_{(j,a)\in A}P_u(M_{ja}\mid W_{ja})\)。
故 \(E_J(\Psi_A/\Phi_{U,A})\le1\)。用 [GG20](README.md) 的分级求并，
\[
 J\{\exists A:\Psi_A/\Phi_{U,A}>e^{|A|z}\}
   \le C\big[(1+e^{-z})^{N_B}-1\big]=o(1).
 \tag{GS11}
\]
在 GS9–11 的好集内，把 \(A\) 上的 \(Z_{u,ja}\) 求和。所得事件可在消去 \(U\) 后写成
\[
 \boxed{\quad
 \exists\,\mathcal E\subseteq\mathcal A_B,\quad |\mathcal E|\le r_B,\qquad
 \forall A\ne\varnothing,\quad
 \log\frac{K_A}{\Psi_A(M_A\mid V_A)}
  \ge |A|(L/2-6z)-\tfrac L2|A\cap\mathcal E| .
 \quad} \tag{GS12}
\]
确实一个失败位置从 \(L/2-5z\) 降到 \(-z\)，只损 \(L/2-4z\)。\(\mathcal E\) 取存在量词，预定的预测不能读 \(U\)。零预测处左端取正无穷。GS12 的事件只读公共矩形，因此在 \(\lambda_+=(2Q)_{\mathbf Y}\) 下失败质量为 \(o(1)\)，按 CV7 在 \(\lambda_-=(2Q')_{\mathbf Y}\) 下也为 \(o(1)\)。使用所写的 \(r_B\) 时，失败质量为 \(O(1/a_L)\)。同一次可包括下文各律的真预测。

### 3.3　峰圆及两份错位条件律

在 GS12 取 \(\Psi_A=\mu(M_A\mid V_A)\)。由 GS1，左端正是 \(i_\mu(M_A:E_A\mid V_A)\)。取 \(\nu_\pm=\lambda_\pm/\lambda_\pm(1)\) 时，若质量为零则对应的未归一断言平凡。取 \(\Psi_A=\nu_\pm(M_A\mid V_A)\)，再在各自的 \(\nu_\pm\) 下收
\[
 \Pr_{\nu_\pm}\left\{\exists A:
   \log\frac{\nu_\pm(M_A\mid E_A,V_A)}{K_A}<-|A|z\right\}
    \le (1+e^{-z})^{N_B}-1 .
\]
给 \(E_A,V_A\) 后 \(K_A\) 归一，故即使筛选改变真分子也有此界。于是对每份 \(\lambda_\pm\)，其自身 \(\nu_\pm\) 的信息密度满足 GS12 的右端再减 \(|A|z\)，例外未归一质量 \(o(1)\)。若 \(\liminf\delta>0\)，这给各自归一概率趋一。

设 \(B\asymp L\)。取 \(\mathcal D_B=\{A:|A|\ge L^{2/3}a_L^4\}\)，则 \(r_B/|A|=O(1/a_L)\) 在这族上一致成立。由两份 \(\lambda_\pm\) 对同一份峰圆分数的下端，
\[
 \boxed{\begin{aligned}
 \mu\{D\ne C,\ \forall A\in\mathcal D_B:\quad
   i_\mu(M_A:E_A\mid V_A)\ge(1/2-O(1/a_L))|A|L\}
       &=\delta-o(1),\\
 I_\mu(\mathbf M:\mathbf E\mid\mathbf W)
       &\ge(\delta/2-o(1))N_BL,\qquad N_BL\asymp L^{8/3}.
 \end{aligned}} \tag{GS13}
\]
第一行只加两份各乘二子律的**半数**质量。第二行用整份分数负部均值至多一。两份归一错位律的整网格下端在 \(\liminf\delta>0\) 时各为 \((1/2-o(1))N_BL\)。对峰圆自身还可先用 \(V_A=B_A\) 证明第一行，再用 GS4–5 把实际选中的编号入条件。对很小的子集，GS12 只保证躲开少量例外格室时有对应的下端。

### 3.4　长度小于峰尺度的高权开段

取任意预定 \(b=o(T)\)，令 \(2B+1\le b\)，仍按 §3.1 布局。写 \(H_i^b\) 为长 \(b\) 的原开段律投到这些格室的结果。对所有所需长度，定义都用 [CV11](../physical-cover126/README.md) 的公式，在整段的两端以 \(f_i(x_0),f_i(x_b)\) 加权，内部保留真桥，除以 \(\langle f_i,S_b f_i\rangle\)。共同移位在分子分母相消。由 [CT9–11](../physical-cut127/README.md) 在同一段上投影，
\[
 0\le\alpha_i\le\pi_i,\qquad
 \sum_i\alpha_i=\delta+o(1),\qquad
 \left\|\lambda_- -\sum_i\alpha_i H_i^b\right\|_1=o(1).
 \tag{GS14}
\]
沿进一步子列使各 \(\alpha_i\) 收敛，保留 \(\mathcal I=\{i:\lim\alpha_i>0\}\)。它们的 \(\pi\) 总权至少 \(\delta-o(1)\)。CT11 用整片支撑识别 \(\alpha_i\)，故换检测时不必另挑一组权重。这里只用 \(Q'\) 一侧的开段近似，CT9 的辅助读号无需与 §2 的 \(U\) 联合观测。

对所有 \(i\) 同时在 GS12 取 \(\Psi_A=H_i^b(M_A\mid V_A)\)。事件仍只在网格上判断，先按 \(\lambda_-\) 丢 \(o(1)\)，再按 GS14 换一次整份测度。对每个保留态，由 GS1 得
\[
 \begin{split}
 H_i^b\{\exists\mathcal E,\ |\mathcal E|\le r_B,\ \forall A\ne\varnothing:\quad
 i_{H_i^b}(M_A:E_A\mid V_A)
  \ge |A|(L/2-6z)-\tfrac L2|A\cap\mathcal E|\}=1-o(1).
 \end{split} \tag{GS15}
\]
取 \(B=o(L^{1/3}/a_L^2)\) 时可用 \(\mathcal E=\varnothing\)。一般地 \(r_B/N_B=O(a_L^3/L)\)。本式的失败概率没有给定速度，下面用到多段时只控制失败段的比例。

## 4　固定比例开段中的同态路径

### 4.1　空段上的替换和两次分母

保留 [C15–17](../physical-coexist118/README.md) 的子列。\(f_i\ge0\) 为非负正交单位向量，\(r\) 有界，记
\[
 \widehat S_s=e^{-cs}S_s,\quad
 d_i(s)=\langle f_i,\widehat S_s f_i\rangle,\qquad
 P(t)=V_*\operatorname{diag}(e^{-t\beta_j})V_*^\top,\quad
 D_i(t)=P(t)_{ii},\quad \pi_i=D_i(1)/\operatorname{tr}P(1).
\]
这里 \(d_i(s)\) 用实际时长，区别于 GS3 的信息费用。\(V_*\) 正交，\(P(t)\) 逐项非负，\(0\le\beta_j\le\beta_*\)。

固定 \(0<\theta\le1\)。在长 \(\theta T\) 的 CV11 开段，两端仍用同一 \(f_i\)。固定整数 \(k\ge1\)，等分为 \(2k\) 段，每段长 \(b=tT,\ t=\theta/(2k)\)。第 \(1,3,\ldots,2k-1\) 段各放 §3 的网格，取 \(B=\lfloor (b-2)/4\rfloor\)，其余 \(k\) 段不读。必要时先把总步数调为 \(2k\) 的倍数，再按限序逼近所需比例。此处 \(H_i^b\) 只表示单段的 CV11 网格边缘，尚未对固定 \(k\) 使用 GS15。令 \(H_i^{\theta T}\) 表示大开段在全部 \(kN_B\) 格室上的真实边缘。记 \(o_k(1)\) 为固定 \(k\) 后沿物理列趋零的量。

对每条空段，写 \(G_t=\sum_{l,j}P(t)_{lj} f_l\otimes f_j\)，有
\[
 \left\|\,|\widehat S_b-G_t|\,\right\|_{\rm op}=o_k(1),
 \qquad d_i(b)\longrightarrow D_i(t),\quad
 d_i(\theta T)\longrightarrow D_i(\theta)>0 .
 \tag{GS16}
\]
最内层绝对值逐核值取。确实按 C5–7、C17 的通过核和失败核分开，可直接用 C5 的通过集 \(\{S_b\le 2 S_1\}\)。通过核归零后逐点由 \(2 e^{-cb} S_1\) 支配，算子范数趋零。失败核归零后到 \(G_t\) 的 Hilbert–Schmidt 误差趋零，取逐点绝对值不改该范数。两条分母极限也可直接用 [GG3](README.md) 的谱向量近似。这里未要求整个 \(\widehat S_b\) 有有界的 Hilbert–Schmidt 范数。

只在空段换入 \(G_t\)。对任一联合网格事件，望远镜展开中每项先取核值绝对值，积分时以整段无标记核上控读数段。其余各段的算子范数均至多一，开链两端是单位向量，故未归一误差至多 \(k\left\|\,|\widehat S_b-G_t|\,\right\|_{\rm op}\)。除以 \(d_i(\theta T)\) 后仍为 \(o_k(1)\)。在所得非负展开中只留每条空段两端都是 \(i\) 的项。每条空段付 \(D_i(t)\)，每条读数段的原场积分付 \(d_i(b)\)，再除大开段的分母。因此对每个网格事件 \(A_0\) 一致有
\[
 \begin{aligned}
 H_i^{\theta T}(A_0)
 &\ge \frac{D_i(t)^k d_i(b)^k}{d_i(\theta T)}
                      (H_i^b)^{\otimes k}(A_0)-o_k(1)\\
 &\ge w_{i,k}(\theta)(H_i^b)^{\otimes k}(A_0)-o_k(1),\qquad
 w_{i,k}(\theta)=\frac{D_i(\theta/(2k))^{2k}}{D_i(\theta)} .
 \end{aligned} \tag{GS17}
\]
最后一条空段与右端 \(f_i\) 配对，正交性给因子一。开链这里计 \(2k\) 个短因子，和 GG4 的闭合环计数不同。

### 4.2　先确定增长足够慢的段数

令 \(\bar\beta_i=\sum_j |(V_*)_{ij}|^2\beta_j\)。由 \(D_i(0)=1\) 及其在零点的导数，
\[
 w_{i,k}(\theta)\longrightarrow
 \omega_i(\theta)=\frac{e^{-\theta\bar\beta_i}}{D_i(\theta)},
 \qquad e^{-\theta\beta_*}\le\omega_i(\theta)\le1 .
 \tag{GS18}
\]
上端也由 Jensen 得到。若第 \(i\) 行只含同一 \(\beta\) 的分量，则 \(\omega_i=1\)，特别包含 \(r=1\) 的情形。一般有 \(1-\omega_i(\theta)=O(\theta^2)\) 当 \(\theta\downarrow0\)，由分子分母在零点的一阶展开相同可见。

沿物理层先选确定的 \(k\to\infty\)，使 GS17 和下文 GS21 在全部有限个 \(i\) 上的误差趋零，并使 \(k=o(T)\)。例如对每个固定 \(k\) 取足够晚的层起点，使此后两项误差均至多 \(1/k\) 且 \(T\ge k^2\)，逐段使用该 \(k\)。所需前缀均可提前列入。现在 \(b\to\infty,\ b=o(T)\)，才对这个已经选好的单段调用 GS14–15。按其中的 \(\alpha_i\) 选 \(\mathcal I\)，它与空段替换时对所有 \(i\) 一致的选择相容。没有将 GS15 中无速度的 \(o(1)\) 乘以 \(k\)。

### 4.3　允许少量读数段失败

置 \(N_*=kN_B\asymp L^{5/3}\)，\(P_*=(H_i^b)^{\otimes k}\)，\(i\in\mathcal I\)。第 \(j\) 段的网格记 \(\mathcal A^{(j)}\)。对 \(A\subseteq\bigcup_j\mathcal A^{(j)}\)，令 \(A_j=A\cap\mathcal A^{(j)}\)。在单段的 GS15 取最细条件 \((W_{A_j},Y_{\mathcal A^{(j)}\setminus A_j})\)。空集合的分数记为零。在 \(P_*\) 下失败段比例的期望趋零，故可选 \(\epsilon_L\downarrow0\)，使除 \(o(1)\) 概率外失败段比例至多 \(\epsilon_L\)。又在每一段自己的真律上按信息密度负尾，
\[
 P_*\{\text{存在某段某非空子集，其分数低于 }-|A_j|z\}
 \le k\big[(1+e^{-z})^{N_B}-1\big]=o(1).
\]
把失败段的全部格室和成功段的例外格室合入 \(\mathcal E\)，则 \(|\mathcal E|\le e_L N_*\)，其中 \(e_L=\epsilon_L+r_B/N_B=o(1)\)。给 \(B_A=(W_A,Y_{A^c})\) 后，\(P_*\) 的 \(M_A\) 预测恰是各段最细条件下的预测之积。由 GS1 对分子相乘，分数逐段相加，即在 \(P_*\) 上以概率 \(1-o(1)\) 同时有
\[
 \forall A\ne\varnothing,\quad
 \log\frac{K_A}{P_*(M_A\mid B_A)}
 \ge |A|(L/2-6z)-\tfrac L2 |A\cap\mathcal E| .
\]
对失败段，右端该段的贡献为 \(-6z|A_j|\)，所收负尾已足够。

在 \(P_*\) 下给 \(B_A\) 后，以 \(H_i^{\theta T}(M_A\mid V_A)\) 为另一份归一预测，\(V_A=(W_A,F_A(B_A))\) 可利用其它所有读数段的格室。条件预测比的均值至多一，按 GS11 再扣 \(|A|z\)。最后才用 GS17 把**这个事件**转回大开段，后者有自己的真分子 \(K_A\)。因此
\[
 \boxed{\begin{aligned}
 &H_i^{\theta T}\{\,\exists\mathcal E,\ |\mathcal E|\le e_L N_*,\quad
    \forall A\ne\varnothing:\quad\\
 &\qquad i_{H_i^{\theta T}}(M_A:E_A\mid V_A)
 \ge |A|(L/2-7z)-\tfrac L2 |A\cap\mathcal E|\,\}
 \ \ge\ \omega_i(\theta)-o(1).
 \end{aligned}} \tag{GS19}
\]
特别对每个固定 \(\kappa>0\)，所有 \(|A|\ge\kappa N_*\) 的下端都是 \((1/2-o(1))|A|L\)，成立于同一事件。用整网格信息密度的负部均值至多一，
\[
 \boxed{\quad
 I_{H_i^{\theta T}}(\mathbf M:\mathbf E\mid\mathbf W)
 \ge\big(\omega_i(\theta)/2-o(1)\big)N_* L,\qquad
 \sum_{i\in\mathcal I}\pi_i\ge\delta-o(1).
 \quad} \tag{GS20}
\]
未给出固定 \(\theta\) 下所有高权态的成功概率趋一，也未把补足开段的空隙加入读数。即使 \(\theta=1\)，两端仍是 \(f_i\) 加权开段。

### 4.4　按所有返回路径的占用时间再求一次下端

这里端态 \(i\) 可在全部 \(r\) 态中任选。对两个态 \(a,d\) 定义
\[
 d_{ad}(b)=\langle f_a,\widehat S_b f_d\rangle,\qquad
 H_{ad}^b=\text{读数段以 }f_a,f_d\text{ 作左右端权的归一网格律}.
\]
当 \(a=d\) 时就是 \(d_a(b),H_a^b\)。若分母为零，相应项原系数为零，可用任一同态读数段律补全。只要分母为正，GS1 的内部桥对不同端权也成立。对每条路径 \(\mathbf a=(a_0,\ldots,a_{2k}),\ a_0=a_{2k}=i\) 定义
\[
 w_i(\mathbf a)=\frac{\prod_{\ell=1}^{2k}P(t)_{a_{\ell-1},a_\ell}}{D_i(\theta)},
 \qquad R_{\mathbf a}=\bigotimes_{j=1}^k H^b_{a_{2j-2},a_{2j-1}}.
\]
由半群性权重和为一。对每个固定 \(k\)，有
\[
 {\rm TV}\left(H_i^{\theta T},\ \sum_{\mathbf a}w_i(\mathbf a)R_{\mathbf a}\right)
      =o_k(1).
 \tag{GS21}
\]
确实在 GS17 留下全部非负项，初得的系数是
\[
 \frac{\prod_{j=1}^k d_{a_{2j-2},a_{2j-1}}(b)\,
                    P(t)_{a_{2j-1},a_{2j}}}{d_i(\theta T)}.
\]
由 GS16 和正交性，\(d_{ad}(b)\to P(t)_{ad}\)。固定 \(k\) 时路径数有限，系数的一范数差趋零。这里只改系数，\(R_{\mathbf a}\) 始终使用当前原格上的开段律。按 §4.2 选 \(k\) 后，GS21 仍有 \(o(1)\) 误差。

称 \(a_{2j-2}=a_{2j-1}\in\mathcal I\) 的读数段为计入的段，记它们占 \(k\) 段的比例为 \(g(\mathbf a)\)。取整网格的分数
\[
 Z_i=\log\frac{K_{\rm all}}{H_i^{\theta T}(\mathbf M\mid\mathbf W)},\qquad
 T_i=\min\{1,\max(0,Z_i/(N_*L))\}.
\]
这里 \(K_{\rm all}\) 表示全部格室的内桥积，条件零集取归一密度版本。对任一路径，在 \(R_{\mathbf a}\) 下以概率 \(1-o(1)\) 有
\[
                  T_i\ \ge\ g(\mathbf a)/2-o(1).
 \tag{GS22}
\]
误差对路径一致。确实只在计入的段用 GS15，这些段中失败的段数除以 \(k\) 的期望至多是有限个保留态中的最大失败概率。未计入及失败各段只需各自整段真分数的负尾，按全部 \(k\) 段收 \(k e^{-N_Bz}\)。其余每段给 \(N_B(L/2-6z)-Lr_B/2\)。在 \(R_{\mathbf a}\) 中分子和给墙的分母都是逐段相乘，最后把分母换到 \(H_i^{\theta T}\) 再付一次 \(N_*z\)，失败概率至多 \(e^{-N_*z}\)。全程无需从观测中认出路径，也没有按路径数求并。

对 \(T_i\in[0,1]\) 先按 GS21 求平均，再在真实 \(H_i^{\theta T}\) 下用 \(Z_i\) 的负部均值至多一。令
\[
 \tau_i(\theta)=\int_0^1
    \frac{\sum_{a\in\mathcal I}P(s\theta)_{ia}P((1-s)\theta)_{ai}}{D_i(\theta)}
    \,ds .
\]
则每个 \(1\le i\le r\) 都有
\[
 \boxed{\quad
 \frac{I_{H_i^{\theta T}}(\mathbf M:\mathbf E\mid\mathbf W)}{N_* L}
       \ \ge\ \tau_i(\theta)/2-o(1).
 \quad} \tag{GS23}
\]
确实
\[
 \sum_{\mathbf a} w_i(\mathbf a)g(\mathbf a)
   =\frac1{kD_i(\theta)}
       \sum_{j=1}^k\sum_{a\in\mathcal I}
       P((2j-2)t)_{ia}D_a(t)P((2k-2j+1)t)_{ai}
   \longrightarrow \tau_i(\theta).
\]
这是连续函数的黎曼和，\(D_a(t)\to1\)。若 \(i\in\mathcal I\)，全同路径已贡献 \(w_{i,k}(\theta)\)，故 \(\tau_i(\theta)\ge\omega_i(\theta)\)。若 \(\mathcal I\) 含全部态，则每个 \(\tau_i(\theta)=1\)。

特别在 \(\theta=1\)，由 \(P(1-s)P(s)=P(1)\) 得 \(\sum_i\pi_i\tau_i(1)=\sum_{a\in\mathcal I}\pi_a\)。故
\[
 \boxed{\quad
 \sum_{i=1}^r\pi_i
      I_{H_i^T}(\mathbf M:\mathbf E\mid\mathbf W)
 \ \ge\ (\delta/2-o(1))N_* L.
 \quad} \tag{GS24}
\]
左侧是先给端态再平均。它对同一个网格成立，未将互信息直接穿过总变差极限。

## 5　峰圆沿整圈放四份长网格

### 5.1　四个固定空隙给出的乘积上端

回到峰圆 \(\mu\)。把时间圆四等分，每份先读长 \(v=T/4-2\) 的开段，末尾空两单位。取
\[
 B=\lfloor(T/4-3)/2\rfloor,\qquad
 N_\circ=4N_B,\qquad \mathcal A_\circ=\bigsqcup_{l=1}^4 \mathcal A_B^{(l)} .
\]
各段都以本段左端为原点按 §3.1 排列，\(2B+1\le v\)。在 [C2–3](../physical-coexist118/README.md) 的同一原格归一化下令
\[
 g(x)=\left(\int S_1(x,y)^2\,dy\right)^{1/2},\quad
 Z_g=\langle g,S_v g\rangle.
\]
写 \(R_l\) 为第 \(l\) 段原律两端以 \(g,g\) 加权、除以 \(Z_g\) 后的网格边缘，\(R=\bigotimes_l R_l\)。Cauchy 给 \(S_2(x,y)\le g(x)g(y)\)。逐条空隙作这次替换，读数段都保留原场及真桥。于是有测度序
\[
 \boxed{\quad
 \mu_{\mathbf Y}\le \frac{Z_g^4}{F(T)}R\le X^4 R .
 \quad} \tag{GS25}
\]
确实 \(\|g\|_2^2=F(2)=X,\ Z_g\le e^{cv}X\)，而 \(F(T)\ge e^{cT}\)。这里 \(\mathbf Y\) 记整圈网格，\(X,c\) 用有限格自己的数值。四等分及单位时长先作相容整步调整。

### 5.2　先逐段收例外，再一次比较整圈分母

对 \(A\subseteq\mathcal A_\circ\)，令 \(A_l=A\cap\mathcal A_B^{(l)}\)。每段在 GS12 取其内部最细条件并用预测
\[
 \Phi_{l,A_l}=R_l(M_{A_l}\mid W_{A_l},Y_{\mathcal A_B^{(l)}\setminus A_l}).
\]
空子集取一。在两份错位子律上，四段的 GS12 均成立，例外总质量 \(O(1/a_L)\)。这是因为每段只用自己的事件，按 [P2 后的平移一致性](../physical-wall120/README.md) 将 \(D\) 换回原点只付负幂，\(C\) 对时间平移严格不变。只对四次失败求并，未将 CV7 延长到整圈。

现在 \(\Phi_A=\prod_l\Phi_{l,A_l}\) 正是 \(R\) 给 \(B_A=(W_A,Y_{A^c})\) 的联合分母。对每个非空 \(A\) 预定 \(V_A=(W_A,F_A(B_A))\) 和预测 \(\Psi_A(M_A\mid V_A)\)。在 \(R\) 下 \(E_R(\Psi_A/\Phi_A)\le1\)。按 GS25，
\[
 \mu\{\exists A\ne\varnothing:\ \Psi_A/\Phi_A>X^4 e^{|A|z}\}
  \ \le\ (1+e^{-z})^{N_\circ}-1=o(1).
\]
这也上控 \(Q,Q'\) 上的失败质量。将四段的例外集合并，得到在每份 \(2Q,2Q'\) 上除 \(O(1/a_L)\) 质量外，同时有
\[
 \boxed{\begin{aligned}
 &\exists\mathcal E\subseteq\mathcal A_\circ,\quad |\mathcal E|\le4r_B,\quad
   \forall A\ne\varnothing:\\
 &\qquad
 \log\frac{K_A}{\Psi_A(M_A\mid V_A)}
  \ge |A|(L/2-7z)-\tfrac L2 |A\cap\mathcal E|-4L .
 \end{aligned}} \tag{GS26}
\]
故对所有 \(|A|\ge L^{2/3}a_L^4\) 可用 \((1/2-O(1/a_L))|A|L\) 的共同下端。每个 \(A\) 仍可取有界数目的预定方案。取峰圆自己的预测，按 GS1、GS13 的两份质量合并和负尾积分，
\[
 \boxed{\quad
 I_\mu(\mathbf M:\mathbf E\mid\mathbf W)
       \ge(\delta/2-o(1))N_\circ L,\qquad N_\circ\asymp L^{5/3}.
 \quad} \tag{GS27}
\]
若取各自归一错位律为预测，按 §3.3 对各自分子再扣 \(|A|z\)，故 \(\liminf\delta>0\) 时各自整圈网格的系数至少 \(1/2-o(1)\)。对峰圆自身也可在 GS26 先用最细条件，再应用 GS4–5。整圈各段间虽有 \(X^4\) 的支配系数，分数只需一次 \(4L\) 的加性费用。

## 6　可检验的反向上端

* 对任一预定 \(0<\theta\le1\)，若存在 \(\epsilon>0\)，使 GS20 的左端除以 \(N_*L\) 在每个态都至多 \(\omega_i(\theta)/2-\epsilon\)，即排除该峰支上的持续正错位。也可在 GS19 取最细条件后用 GS4，在固定正比例以上的集合中自适应挑选并给出选中编号。此时按各自大小归一再平均，另报消息要收 GS3 的费用。
* 对 \(\theta=1\)，由 GS24 只需将开段互信息的端态加权平均上控为 \(o(L^{8/3})\)。这条检验无需先识别 \(\mathcal I\)。
* 对 GS13 或 GS27 的峰圆，联合条件互信息 \(o(L^{8/3})\) 已足够。也可只查 [CT24–25](../physical-cut127/README.md) 的给墙有符号秩。以 GS13 为例，对所有格室的两半原核之积作可测实核逼近，秩满足 \(\log(d+1)\le(1/2-\epsilon)N_BL\)，\(D_V\) 仍按 CT24 后的真实分母计算。则 \(E_\mu\min(1,D_V)\ge\delta-o(1)\)。确实在 \(D_V\le1\) 时，该稿的可测基给归一预测 \(\Psi\)，使归一化逼近核的绝对值至多 \(4d\Psi\)。直接在 GS12 使用这份 \(\Psi\)，再在 \(\mu\) 的真桥上积分，低秩部分至多付 \(4d\exp[-(1/2-o(1))N_BL]\)。整圈按 GS26 用 \(N_\circ\) 代 \(N_B\)。大开段同理在 GS19 的换分母步骤使用 \(\Psi\)，下端换为 \(\omega_i(\theta)-o(1)\)，格室数用 \(N_*\)。
* 以上都是必要条件。裸热迹的秩没有给出同时固定这些短墙后的秩上端。有限表的成功也未提供原 Wilson 动力学的相反上端，不能据此推出 \(\delta\to0\) 或四维质量隙。

## 7　复算

从项目根运行 [select_grid.py](select_grid.py)

    python3 -I -B math_tools/handoffs/2026-12-15/physical-grid130/select_grid.py

脚本只用标准库，确定性整数和有理数运算，仅读写内存并打印计数。原有 GG 复算仍见 [check.py](check.py)。

* GS1–5 共 60 张选后表、11,904 个正权表项。6,720 项的真分子改变，其中 3,646 项的 \(H_s(M\mid B)\) 也改变。覆盖零选择概率、带噪选择、三种外部汇总和按大小分配的报告费用。另取 7 种字母数核对 \(S=M\) 的例子。改报 \(1_{\{M=0\}}\)，在 \(q=64\) 时有一个表项真的落入 GS5 的降分事件。
* GS8 逐项核对 512 个 Bayes 比，三个阈值合计 112 个高后验命中和 48 个低后验命中。GS6、9 另对 16 组重复网格作失败次数卷积，64 个行例都让选后失败均值升高，8 组的两项费用之和严格小于一。
* GS11–13 共 42 张表、21,504 个表项。按各自参考律计分母、分子超阈并集，各有 1,664、1,312 个样本命中。4,008 项同时通过局部负尾和两次联合比较，逐项核查扣除例外后的分数下端。
* GS16–18 用秩一至四的非负半群核对 30 项同态权重和 220 个读数词，198 项严格超过所留路径的贡献。GS21–24 穷举 5,274 条返回路径、294 组端态与保留集组合，其中 174 组比只计全同路径的下端严格增加。90 组端态加权表分别核查读数段两端同态与只看其左端的占用比例。有限 \(k\) 下两者通常不同，前者的加权平均为 \(\sum_{a\in\mathcal I}D_a(t)D_a(\theta-t)/\operatorname{tr}P(\theta)\)，这里端态按 \(D_i(\theta)/\operatorname{tr}P(\theta)\) 加权。
* GS25–27 取两个有限正核、三种读数段长，逐项穷举 20,451 个八端点配置。空隙核的逐点乘积上端有 20,160 项严格不等。六张表在积律下的预测比均值都等于一，切回整圆后都严格大于一且不超过 GS25 的系数。

有限表只反查概率恒等式、尾界和路径计数。GS7 的名单估计、GS16 的核极限以及原场 DLR 分解依赖文中列出的上游条件。
