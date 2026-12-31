# 一次变号的强度是调平热指数矩阵的非对角元

沿用 [SS1–9](ORBITS.md) 与 [SS10–20](JUMP.md)。本页从头至尾用原普通圆分母。把 \(O(1)\) 的误差写在**所有编号的绝对值和**上。逐号只证 \(O(1)\) 在这里没有用。固定分点后再细化，最后沿同一普通 S1 无界列。用 \(i\) 标原号，\(\mathcal X\) 为方圆迹。对余项记 \(D_i=O_{\ell^p}(1)\) 表示 \(\sum_i|D_i|^p=O(1)\)。

## 一　实际观测的两种读法

任取 SS15 的固定等距 \(n\ge4\) 窗。定义
\[
 h_i=\mathcal X P(A_0=i)-1,\qquad
 a_{ig}=\mathcal X\mu_g\{N_g=1,A_0=i\}\quad(gi\ne i).
 \tag{SS21}
\]
固定号的对角元定为 \(a_{ig}=h_i\)。先不假定不同 \(g\) 对相同一对号给同一数。由 SS16–18，
\[
 \mathcal X\mu_g(A_0=i)={\bf1}_{gi=i}+a_{ig}+O_{\ell^1}(1).
 \tag{SS22}
\]
\(h_i=O_{\ell^2}(1)\) 来自 O2，与原号的改变在总质量上只付 \(O(1/X)\)。

另一读法甚至只需比较两个先验。记 \(Y_H\) 为 SS3 的商号。对 \(g\in H\)，
\[
                  \mu_g\{Y_H\ne\pi_H(HA_0)\}=O(1/X).
 \tag{SS23}
\]
证明。取两块不相交的正宽带，每块内放一张重复窗和一份 \(Y_H\)。\(Y_H\) 可用带宽内的两个严格分开的时点读，由 SS4 的证明和 SS12 的换距。每块内两种号的比较在普通圆上有 SS7。两处同时错由 SS11 支付。在扭转圆上 \(HA\) 沿各窗相同到 SS16 的误差，另一对 \(Y_H\) 沿 \(Q_H\) 相同到 \(O(1/X)\)，按 \(\mu_g\le h d_H Q_H\) 仍成立。故一个块中错而另一块中对也只付 \(O(1/X)\)。这一论证允许把第一张 \(Y_H\) 放在原间隔 \(1/4\)。窗布局如有需要可加两张辅助窗，SS16 的并集只涉及有限个固定正间距。这里 \(HA\) 沿路在提升标架中取，\(Y_H\) 对逐片作用不变。

对每个 \(H\) 轨道 \(o\)，取一个代表 \(i\)，记 \(H_i^0=\{g\in H:gi=i\}\)。以 \(q_{H,j}=Q_H(Y_H=j)\) 记新先验。所有 \(\mu_g\) 在全圈同时作用 \(H\) 下不变。用 SS22–23 对 \(i\in o\) 求和，再对 \(g\in H\) 取平均，得
\[
 \mathcal X d_H q_{H,\pi_H(o)}
  =1+h_i+\frac1{|H_i^0|}\sum_{\substack{g\in H\\gi\ne i}}a_{ig}
       +O_{\ell^1(o)}(1).
 \tag{SS24}
\]
多重原像只涉及常数个号，左侧按 B11 每号 \(O(1)\)，右侧质量也由 SS23 和该上端支付。没有对小 \(\tau_g\) 单独归一。特别取 \(H=\{0,g\}\)，在二点轨道上，商先验与普通单号先验之差乘**各自的真实迹**，即读出一次变号强度到全表可和误差。不能用 \(1/\#Y_H\) 代替 \(q_{H,j}\)。

## 二　用窗距差消掉报告核本身的一阶误差

在 \(\Pi\) 内以 \(\log W_1\) 为 \(\Lambda\)，补空间取零。对任一固定正长度 \(v\) 有
\[
 W_v=\Pi+v\Lambda+R_v,\qquad
 \|R_v\|_{\rm tr}+\|\Lambda\|_{\rm HS}^2=O_v(1).
 \tag{SS25}
\]
这是 [B1、B22](../physical-bands140/README.md) 的同一窗内 Taylor 与窗外热尾。\(v=0\) 不用 SS25。取 SS13 的 \(P_i=f_i\otimes f_i\)，异常号用 \(f_i=0\)，正常号 \(f_{gi}=C_g f_i\)。令 \(V e_i=f_i\)。则
\[
 \|V\|\le C,\quad
 \|VV^*-\Pi\|_{\rm HS}^2+\|(I-\Pi)V\|_{\rm HS}^2
                  +\|V^*V-I\|_{\rm HS}^2\le C.
 \tag{SS26}
\]
第一项由 B3 的 \(\sum H_{i,1/4}^2\) 换成 \(\sum P_i\) 得到。换时将差分别写成 \(H_i(H_i-P_i)\)、\((H_i-P_i)P_i\)，用 SS13 的行算子范数以及 \(P_i\preceq4H_i^2\)。第二项用 B2 的 \({\cal R}\) 与 SS13。最后一项展开平方，和第一项的差为 \(-2\operatorname{Tr}((I-\Pi)VV^*)+\#F-\operatorname{rank}\Pi\)。异常号只增加常数。

**结论。** 对全部 \(g\) 同时有
\[
       \boxed{\quad a_{ig}=\langle f_i,\Lambda f_{gi}\rangle
                            +O_{\ell^1(i)}(1).\quad}
 \tag{SS27}
\]
固定号部分已有 B22。为明确使用的是哪一号，把 B22 的四分段证明用于筛后的 \(F\)，其 B2 的 \(1+{\cal E}\) 仍有界。把报告从 \(F\) 换成 \(A_0\) 在普通圆上的总误率为 \(O(1/X)\)。

现在只求和于 \(gi\ne i\)。每张报告窗长 \(v<1/n\)，其受限核 \(J_i\) 满足 \(\sum_i\|J_i-P_i\|_{\rm HS}^2=O(1)\)，由 SS19 前的整窗比较。对 \(j=1,2\) 置 \(b_j=1-j/n-v,\ t_j=j/n-v\)。在同一提升圆上
\[
 B_{ij}=\mathcal X\mu_g(A_0=i,A_j=i)
    =\operatorname{Tr}(J_i W_{t_j}J_i W_{b_j} C_g),\qquad
 B_{i1}-B_{i2}=\frac1n a_{ig}+O_{\ell^1}(1).
 \tag{SS28}
\]
末式是 SS16–17。只做一张窗时，\(J_i-P_i\) 的一阶项可能和所求同量级。

把两个迹相减，先换后段，再换前段。每项都有一个差核 \(D=W_a-W_b\)，其 HS 范数有界。因此差中两个 \(J_i\) 可一同换为 \(P_i\)，费用 \(O_{\ell^1}(1)\)。具体地，对两个误差用算子范数乘两份 HS，对单个误差用
\[
 \sum_i\|J_i-P_i\|_{\rm HS}\,
            (\|D f_i\|+\|D f_{gi}\|)\le C\|D\|_{\rm HS}.
 \tag{SS29}
\]
这是把 \(P_i\) 展为两列后的 Cauchy，利用 \(D\) 与 \(C_g\) 对易。由 SS26，\(\langle f_i,W_a f_i\rangle=1+O_{\ell^2}(1)\)，而 \(\langle f_i,W_b f_{gi}\rangle=O_{\ell^2}(1)\) 在移动号上成立。于是
\[
 \begin{split}
 B_{i1}-B_{i2}
  &=\langle f_i,(W_{b_1}-W_{b_2})f_{gi}\rangle+O_{\ell^1}(1)\\
  &=n^{-1}\langle f_i,\Lambda f_{gi}\rangle+O_{\ell^1}(1).
 \end{split}\tag{SS30}
\]
后一行因 SS25，且 \(\sum_i|\langle f_i,R f_{gi}\rangle|\le\|V\|^2\|R\|_{\rm tr}\)。合并即得 SS27。不需要报告核自伴。由此同一对号若可用不同中心元交换，强度之差只付 \(O_{\ell^1}(1)\)。改变固定留空比例、窗数和重复规则，只要 SS16–19 仍成立，也只付此误差。

## 三　每个轨道的八项实检验

给 \(G\) 轨道 \(o=Gi\) 及稳定子 \(S_o\)。在每个非零陪集 \(\bar g\in G/S_o\) 中将 \(a_{ig}\) 平均为 \(a_o(\bar g)\ge0\)，并取 \(a_o(0)=h_i\)。\(G\) 整体平移使这些数不依赖代表 \(i\)。对 \(\alpha\in S_o^\perp\) 写
\[
       y_{o\alpha}=\sum_{\bar g\in G/S_o}
             (-1)^{\alpha\cdot g}a_o(\bar g),\qquad
       v_{o\alpha}=|o|^{-1/2}\sum_{\bar g\in G/S_o}
             (-1)^{\alpha\cdot g} f_{gi}.
 \tag{SS31}
\]
由 SS27 的极化与群作用，
\[
 \begin{split}
 \sum_{o,\alpha}|y_{o\alpha}-\langle v_{o\alpha},\Lambda v_{o\alpha}\rangle|
   &\le C,\qquad \sum_{o,\alpha} y_{o\alpha}^2\le C,\\
 \sum_{o,\alpha}(y_{o\alpha}-c)_+&\le C,\qquad
 \left|\sum_{o:\alpha\in S_o^\perp}y_{o\alpha}\right|\le C
                  \quad(\alpha\in\widehat G).
 \end{split}                                                     \tag{SS32}
\]
第一行用 \(\|V^*\Lambda V\|_{\rm HS}=O(1)\) 和局部正交 Fourier 矩阵。第二行首式不要求 \(c\sqrt X\) 有界。记 \(w=\langle v,\Lambda v\rangle,\ t=\|v\|^2\)。若 \(w>c\ge0\)，则 \(w\le ct\) 且 \(w-c\le w|t-1|\)。用 SS26 给 \(\sum(t-1)^2=O(1)\) 即可。末式用相应电角色的正投影 \(E_\alpha\)，该角色上的对角元相加为 \(\operatorname{Tr}(E_\alpha\Lambda VV^*)\)。把 \(VV^*\) 换成 \(\Pi\) 付 \(O(1)\)，再用 [PE2–5](../physical-pressure137/README.md) 的分扇区一次和。这里 PE 的公共体积减法与本文调平只差 \(O(X^{-1})\)，因两者在同两时长的普通迹都为 \(X+O(1)\)。**末式用了原换轴和沿全部前缀的逆推。** 若只给 B1 就只能保证各角色相加的一次和。

由于 \(a_o(\bar g)\ge0\) 对所有非零陪集成立，最大者是 \(y_{o0}\)。因此
\[
 \begin{gathered}
 0\le y_{o0}-h_i=\sum_{\bar g\ne0}a_o(\bar g),\quad
 \sum_o\Big(h_i+\sum_{\bar g\ne0}a_o(\bar g)-c\Big)_+=O(1),\\
 \sum_{o:\alpha\in S_o^\perp}\ \sum_{\alpha\cdot g=1}
       a_o(\bar g)
    =-\tfrac12\sum_{o:\alpha\notin S_o^\perp}y_{o0}+O(1).
 \end{gathered}                                                   \tag{SS33}
\]
末式从零角色减去 \(\alpha\) 角色。若没有多少遗漏轨道，就没有多少交换余量。这里 \(\alpha\cdot g=1\) 的和只计**不同陪集**。

对 \(g\ne0\)，O3 与 PE5 给 \(n_g=\#\{i:gi=i\}=X-8m+O(1)=\mathcal X\tau_g+O(1)\)。于是
\[
 \begin{split}
 \mathcal X d_g^\circ
 &=\sum_{i:gi\ne i} a_{ig}+O(1)
   =-\sum_{i:gi=i} h_i+O(1)
   = \sum_{i:gi\ne i} h_i+O(1),\\
 -C\le \mathcal X d_g^\circ
 &\le C\left(1+\min\{\sqrt{n_g},\sqrt{\#F-n_g},
                                      c(\#F-n_g)\}\right).
 \end{split}                                                       \tag{SS34}
\]
平方根由两侧分别作 Cauchy。最后一项由 SS32–33 的逐轨道容量或 SS27 对角元直接给出。尤其 \(\#F-n_g=O(1)\)、\(n_g=O(1)\) 或 \(cm=O(1)\) 都使一次变号也只剩 \(O(1/X)\)。对一般的中间层，下一页的例子解释为何要保留它。

还有一个更严格的联合限制。令 \(D=\sum_{g\ne0}\mathcal X d_g^\circ\)，\(r_o=|o|\)。因每条非零陪集在一轨道上的重数为 \(r_o|S_o|=8\)，
\[
 D=8\sum_o(y_{o0}-h_i)+O(1)=-8\sum_o h_i+O(1).
 \tag{SS35}
\]
右侧最后一式按每轨道一次求和。

设 \(\bar r=(\sum_o r_o^2)/(\sum_o r_o)\)。利用 \(\sum_o r_oh_i=O(1)\)，又可把平均基线换成任意固定正数。再将 SS35 的首尾式用 \(h_i=y_{o0}-(y_{o0}-h_i)\) 代回，得
\[
 \begin{split}
 D&\le C\left(1+\min_{r=1,2,4,8}
             \sqrt{\#\{o:r_o\ne r\}}\right),\\
 \sum_o r_o(y_{o0}-h_i)
  &=\sum_o(r_o-1)y_{o0}+O(1)
   \le c\sum_o(r_o-1)+O(1).
 \end{split}                                                       \tag{SS36}
\]
第一式使用 \(-\sum_o h_i=\sum_o(r_o/r-1)h_i+O(1)\)，没有用分母可能为零的相对误差。也可对实基线最优化，取上面的 \(\bar r\)。第二式中的每个 \(y_{o0}-h_i\) 均为非负。

**这给概率上的检验。** 如果某一个轨道大小以外的轨道只有 \(O(1)\) 个，则任意非零缝的一次变号全被压到 \(O(1/X)\)。即使是全部二点或全部四点轨道也适用。相反，若一次变号质量乘 \(X\) 发散，必有至少两种轨道大小，其数目各自至少为这个发散量平方的常数倍。把 SS18 在固定正补长的任何一段上投影，此时一般有
\[
 \left\|\mu_g|_Z-(P\,{\bf1}_{gA_0=A_0})|_Z\right\|_{\rm var}
                 =d_g^\circ+O(1/X).
 \tag{SS37}
\]
上端用 SS18 与非负余量，下端只取常数函数。若 \(Z\) 占满所给真段，可将 \(A_0\) 仍放在段内，段外安置两张很短的固定备用窗。改报告只在普通律比较。更一般地，\((P\,{\bf1}_{gA_0=A_0})|_Z-\mu_g|_Z\) 的**正部质量**始终 \(O(1/X)\)。未将整段结论搬到没有固定空隙的全圆。
