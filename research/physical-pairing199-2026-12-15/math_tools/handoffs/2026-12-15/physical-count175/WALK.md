# 从物理传递到辅助扩散的整条路径

2026-12-17。沿 [PC1、PC2](COUNT.md) 的同史工作方盒，记 \(\ell=\log X,\ v_0=XL^2\ell\)。本篇不用增长中的短时热迹，也不加 [S133.5](../physical-spectral133/README.md) 的谱集中条件。

## 1　结论

设 \(U_v\) 为平稳的真实辅助扩散，生成元 \(-H_0\)，\(A\) 为 [EC4](../physical-echo174/SETUP.md) 的原硬号。给任意固定 \(\epsilon>0,\ C_0<\infty\)，存在事前确定的无向图 \(\mathcal L\) 及常数 \(D=D_{\epsilon,C_0}<\infty\)，满足
\[
 \begin{split}
 &\max_j\deg_\mathcal L(j)\le D(1+Xc^2)^2,\\
 &\sup_{0\le v\le C_0 v_0}\Pr\{
        {\rm dist}_\mathcal L(A(U_0),A(U_v))>D\}<\epsilon .
 \end{split} \tag{PC61}
\]
图在原号集上，允许孤点，不同连通分量间距离无穷。结论对充分大的层成立。每个初号的去向表至多有
\((1+D(1+Xc^2)^2)^{\lceil D\rceil}\) 项。特别地，\(c=O(X^{-1/2})\) 时，达到任意固定精度只须有界项。图可对整段时长共用。第二行的概率对每个时刻分别取，不主张不连续的硬号全过程都不越界。

证明要防两种失效。一种是路径经过一批几乎不占平衡质量的中间号，借这些号通往任意去向。另一种是所有号都暂时失去确认。只用原号的端点谱序不能直接排除这两件事。

## 2　各列先分级，再选一次删号线

用 [EC5–9](../physical-echo174/SETUP.md) 的几何，固定 \(m=256,\ N=2\)，每个成功组由四胞组成。此处 \(s=16\sigma,\ \sigma=\lfloor L/(128m)\rfloor/L\)，比 PC3 的几何更短。把 EC8 的 \(R_j\) 改名为 \(b_j^{(0)}\)，只把 \(R_j\) 用于
\[
 M_j=H_j^4=\theta_j f_j f_j^*+R_j,\qquad D_j=W_s-M_j.
\]
先在 \(b_j^{(0)}\le b_*\) 上取主向量，\(b_*>0\) 是充分小的固定数。沿用 [PC52](RECOVER.md) 的证明，主根存在，因为 \(X_c\Pr(B_0=j)\ge 3/4-o(1)-O(b_*)\)，无主根时 \(\operatorname{Tr}M_j=O(b_*^2)\)。这里比较 \(X_c\Pr(B_0=j)\) 使用 EC8 内的 \(X d_j\)。在这批号上取
\[
 b_j=b_j^{(0)}+\|(W_{1/2}-I) f_j\|^2
\]
其余取 \(b_j=b_j^{(0)}\)。这些量满足
\[
 \begin{split}
 &\sum_j b_j\le C,\quad
 \Phi\Phi^*\preceq C P_0 W_{2\sigma},\quad
 \theta_j=1+O(\sqrt{b_j}),\quad \operatorname{Tr}R_j\le C b_j^2,\\
 &\|(W_g-I) f_j\|\le C_g\sqrt{b_j},\qquad
        \|D_j f_j\|\le C\sqrt{b_j}.
 \end{split}\tag{PC62}
\]
\(\Phi\) 是所留 \(f_j\) 组成的列阵，后两项用于所涉的固定正长和邻近实际格步。第一项用 EC9 和带正热权的二差，最后一行按 EC18 的有界差商。所有常数与下文的阈值无关。

记 \(R=1+Xc^2\)。若 \(R>\sqrt X\)，直接取完全图已得 PC61。以下设 \(R\le\sqrt X\)。给任意 \(\zeta>0\)，可取常数 \(T_\zeta\ge1\) 和
\(R\le T\le T_\zeta R\)，使
\[
 J=\{j:b_j\le T/X\},\qquad H=|[M]\setminus J|,\qquad
                  HT/X\le\zeta .
 \tag{PC63}
\]
具体在 \(T\in[R,T_\zeta R]\) 以 \(dT/T\) 平均，分子积分至多 \(\sum b_j\)，取 \(\log T_\zeta>C/\zeta\) 即可。**必须容许 \(T\) 依层而变**。固定一个倍率只给 \(HT/X=O(1)\)。限序为先定 \(\zeta,T_\zeta\)，再在每层用原数据选一次 \(T\)，从此固定。以下 \(o(1)\) 允许依赖 \(T_\zeta\)。用 \(C\) 的主项常数不依赖它。


## 3　漏报后的每一条臂

对所有 \(j\in J\) 定义列阵
\[
 Z=(W_s-I)\Phi,\qquad Y=(D_j f_j)=Z-\Phi\,{\rm diag}(\theta_j-1),
 \qquad a=\sqrt{T/X}.
\]
这里 \(c\le a\)。由 PC62 有 \(\|Z\|_{\rm HS}\le C\)。对非负实向量 \(z\)，由 \(Yz\ge0,\ \Phi z\ge0\) 有
\(\langle \Phi z,(W_s-I)\Phi z\rangle\ge-Ca\|z\|^2\)。
取 \(B=e^{sc}I-W_s\succeq0\)，在 \(B^{1/2}\) 的平方范数中拆系数正负部，得到
\[
   \|\Phi^*B\Phi\|_{\rm op}\le Ca,\qquad
   \|Z\|_{\rm op}\le C\sqrt a,\qquad
   \|(W_s-I)Z\|_{\rm HS}^2\le Ca .
 \tag{PC64}
\]
第二式用 \(B^2\preceq C B\)。第三式直接按 [PC30–32](MARGIN.md) 留首端 \(\sigma\) 的空弧，把 \(\max|\theta_j-1|\) 改为 \(Ca\)。也可以只用 [PC45](RUNS.md) 的几何平均证明，其较弱的 \(O(\sqrt a)\) 平方上端已足。

再用两个由同一传递给出的余量。第一，令 \({\cal T}\) 为 \(H_k^2\) 叠成的列算子，\(k\) 取**全体**原号，包含删去者，零号不计。记
\(D_0=W_s-\sum_{k=1}^M H_k^4\)。
这是四胞未达一致的插入核，EC3 给 \(\|D_0\|_{\rm HS}\le C\)。第二，对任意 \(k\in J\) 固定，\(\sum_{l\ne k}M_l\le D_k\) 逐点成立。用 [PC6](COUNT.md) 的对径展开得
\[
 0\le \langle f_k,D_k f_k\rangle\le C b_k .
 \tag{PC65}
\]
这里错号迹 \(\le C X d_k\)，两次替换误差由 PC62 支付。特别
\(\sum_{j\in J,\ j\ne k}|\langle f_k,f_j\rangle|^2\le C b_k\)，
因 \(M_j\succeq\theta_jP_j\)。因而 \(\|\Phi^*\Phi-I\|_{\rm HS}\le C\)。

所需的臂列估计如下。宽 \(s\) 的源组报 \(j\)。先经固定正隙 \(g\)，再遇到一个**指定**位置的 \(D_j\)，其后至一个固定的空隙为止。记这一段沿向外方向作用到 \(f_j\) 得到的列阵为 \(Y_g=(D_jW_g f_j)_{j\in J}\)。有
\[
             Y_g=(1+g/s)Z+\Phi D+E,\qquad
             \|D\|_{\rm op}\le Ca,\quad \|E\|_{\rm HS}=o(1),
 \tag{PC66}
\]
其中 \(D\) 为对角阵。因为
\(D_jW_g f_j=W_{s+g} f_j-\theta_j f_j\langle f_j,W_g f_j\rangle-R_jW_g f_j\)。
首项用 PC45 和 PC64，投影项用 PC62，剩余平方和至多 \(C\sum b_j^4=o(1)\)。圆整误差 \(O(1/L)\) 也可直接留在实际 \(g\) 内。

让 \(D_*\) 为接下来一个固定正宽的带事件核，允许与源序号 \(h\) 有关，但须对列号 \(j\) 共用。其原概率至多 \(C(1+H)/X\)，故
\(\|D_*\|\le C,\ \|D_*\|_{\rm HS}\le C\sqrt{1+H}\)。
留出实际正空隙 \(t\) 后有
\[
 \boxed{\quad\|D_*^*W_t Y_g\|_{\rm HS}^2
    \le C\big[a^2(1+H)+a\sqrt{1+H}\big]+o(1)
          \le C(\zeta+\sqrt\zeta)+o(1).\quad}
 \tag{PC67}
\]
这里及下文 \(C\) 可随固定几何变化。证明的关键是从 PC64 得到
\[
           B\Phi\Phi^* B\preceq Ca B .
\]
这是对 \(B^{1/2}\Phi\) 的算子范数界左右再乘 \(B^{1/2}\)。在 PC66 中，\(\Phi D\) 及 \(Z\) 的 \((e^{sc}-1)\Phi\) 部分至多花 \(Ca^2(1+H)\)。余下的平方至多
\[
 Ca\,{\rm Tr}(D_*^* W_t B W_t D_*)
 \le C a\left[c(1+H)+
 \|W_{2t}-W_{2t+s}\|_{\rm HS}\|D_*D_*^*\|_{\rm HS}\right].
\]
第二项只用正宽 EC2 和 \(\|D_*D_*^*\|_{\rm HS}\le C\sqrt{1+H}\)。这里的 \(t\) 是物理传递长度。不能从 PC64 直接推出 \(\|Z\|\le Ca\)，也不需要此结论。

## 4　路径上一直有一个号得到确认

在每个最外壁内用 [EC12–14](../physical-echo174/BRIDGE.md) 的 \(w_{hj}\)，取 \(\gamma=1/4\)。记 \([r]_0^1=\min(1,\max(0,r))\)，用于任意实数。定义
\[
 z_{hj}=[5w_{hj}-3]_0^1,\quad
 F_j=[\sum_h z_{hj}-1]_0^1\ (j\in J),\qquad
 D=[3-4\max_{j\in J} F_j]_0^1.
 \tag{PC68}
\]
每组至多一个 \(z_{hj}>0\)，每次至多 \(m\) 个 \(F_j>0\)。\(w\) 和这些函数都连续且在型域内。连续性可先在 \(0<\theta<1\) 的热积分上用正分母和有界收敛，再积分 \(\theta\)。原硬号本身不必连续。称 \(z_{hj}=1\) 为一票。EC14 及有限并给
\[
     \Pr\{A\notin J\text{ 或 }F_A<1\}
          \le C H/X+O(X^{-3/4}) .
 \tag{PC69}
\]
并且 \(D^2\) 的均值至多同一上端。

在任意连续 24 组上读事件 \(\mathcal B\)，要求 \(J\) 内没有一个号得两票。则
\[
                   X_c\Pr(\mathcal B)\le C(1+H)+o(1).
 \tag{PC70}
\]
若实际 24 组的 \(B_l\) 没有全报同一保留号，用 EC4 和删号质量即可。若全报 \(j\in J\)，至少 23 组有 \(G_{lj}=J_{lj}{\bf1}_{w_{lj}<4/5}=1\)。由 EC3、8、14，
\[
 \|K_{G_{lj}}\|_{\rm HS}^2\le C T X^{-3/4}
                     \le C_\zeta X^{-1/4}.
\]
这些核都按最外壁的宽度计算。取固定 23 项，原圈迹用两个 Hilbert–Schmidt 范数及其余算子范数，至多 \(C_\zeta X^{-23/8}\)。对所有位置和 \(j\) 取并仍为 \(o(1)\)。同理，对固定 \(j\)，某一批 24 组都报 \(j\) 且最多一票的事件只付 \(C_\zeta X^{-23/8}\) 的未归一质量。不能对 24 个原概率直接相乘。

对单号，EC13 逐组给
\[
 v_0 E|{\cal D} F_j|^2\le C b_j+C_\zeta X^{-23/8},\qquad
         \sum_{j\in J}v_0 E|{\cal D}F_j|^2\le C+o(1).
 \tag{PC71}
\]
确实源 \(h\) 处微分只在其他组至多给 \(j\) 一票时出现，EC13 换入 \(J_{hj}\)。在右边 24 组，若有一组不报 \(j\)，错号由 \(X d_j\) 支付，否则用 PC70 证明的最后一句。其余组完全可舍去。

再对 \(D\) 微分。此时源 \(h\) 外每个保留号都至多一票。先以上界取所有可能激活的 \(F_j\) 的梯度平方和，再用 EC13，得到
\[
 \begin{split}
 v_0 E|{\cal D}D|^2
 &\le C X_c\sum_{h,j\in J}^{\prime}
   \Pr\{B_h=j,\ h\text{ 外无保留号得两票}\}\\
 &\le C(\sqrt\zeta+\zeta)+o(1).
 \end{split}\tag{PC72}
\]
撇号表示 \(h\) 遍历全部组，只有 \(j\) 限于 \(J\)。详细地，每侧第 1 至 24 组中都选一处不报 \(j\)，若任一侧选不到，先前的 \(C_\zeta X^{-23/8}\) 足够。再在两侧第 32 至 55 组分别要求 PC70 事件，舍去其余条件。取有限并。至此 **PC70 事件没有因 \(j\) 变化**。两侧读数都在源两边四分之一周内，余弧是半周。按 [EC21](../physical-echo174/PROPAGATION.md) 的真迹，先在源把 \(M_j\) 换成 \(\theta_j P_j\) 只花 \(C\sum_j b_j^2=o(1)\)。每条臂从源起依次经过空弧、一次 \(D_j\)、正长空弧、完整的 \(\mathcal B\) 事件、余弧。按 PC67 各自平方求和，上端是 \(C(\sqrt\zeta+\zeta)+o(1)\)。以 Cauchy 收半周即得最后一行。读取相反方向时只把核转置。选位置后的两条臂费用都没有乘上 \(T_\zeta\)。

## 5　沿辅助时间读相遇

对连续型域函数 \(f\) 及平稳路径，直接有
\[
 E\sup_{0\le v\le v_1}|f(U_v)|^2
       \le C(E f^2+v_1 E|{\cal D}f|^2).
 \tag{PC73}
\]
光滑函数用正、反两个鞅。正向在 \(f(U_v)-f(U_0)\) 补 \(\int_0^v H_0 f(U_t)\,dt\)，反向在同一段反序后补相同积分。相减时积分消失。两条全时段鞅末值二阶矩均为 \(2v_1 E|{\cal D}f|^2\)，由生成元平方公式及平稳可逆性给出。反向增量用两倍上确界，鞅最大二阶不等式即得 PC73。固定有限格，紧流形上分片坐标卷积可同时在一致范数和一阶平方型范数逼近，故连续型域函数也成立。

以下取 \(v_1=C_0v_0\)。由 PC69–73，整段路径中曾有 \(\max F_j\le1/2\) 的概率至多 \(C(1+C_0)\sqrt\zeta+o(1)\)。曾出现过 \(F_j>1/2\) 的不同号的个数，其期望至多 \(C(1+C_0)+o(1)\)。后者对各号直接求和。反复进出同一个号不增加此计数。

对 \(j\ne k\) 同在 \(J\)，置
\[
 Q_{jk}= X_c\sum_{h\ne l}\Pr(B_h=j,\ B_l=k),\qquad
 \mathcal A_{jk}=\{\exists v\in[0,v_1]:F_j(U_v),F_k(U_v)>1/2\}.
\]
同号排除，\(Q\) 对称非负。则
\[
 \Pr(\mathcal A_{jk})\le C(1+C_0)Q_{jk},\quad
           \sum_{k\ne j}Q_{jk}\le C b_j .
 \tag{PC74}
\]
在 PC73 用 \(F_j F_k\)。对 \(F_j\) 的源 \(h\) 微分时，\(F_k>0\) 迫使有另一组 \(l\ne h\) 满足 \(w_{lk}>3/5\)。先在 \(h\) 用 EC13 换入 \(J_{hj}\)，再在 \(l\) 用同式第二项换入 \(J_{lk}\)。静态平方用两组不同的 \(z>0\)，相同方法即可。最后用 EC8 的源错率。这一步只考虑能在同一原构形上同时发生的两组事件。

## 6　构图

需证有一张非负对称表 \(Q^0\) 满足
\[
 \sum_{j\ne k}|Q_{jk}-Q^0_{jk}|\le C T/X,\qquad
         \sum_{j\ne k}\sqrt{Q^0_{jk}}\le C\sqrt{X R}.
 \tag{PC75}
\]
第一式在真实两个插入中把 \(M_j,M_k\) 依次换成 \(\theta_jP_j,\theta_kP_k\)，按 [PC44](RUNS.md) 的逐行任意符号证明，花 \(C\sum_{j\in J} b_j^2\)。具体先换 \(j\)，固定 \(j\) 对 \(k\) 加任意符号，绝对值核受 \(W_s\) 逐点控制。再换 \(k\)，对已替换列加任意符号用 PC62 的 Bessel 界。主项取各位置
\(\theta_j\theta_k\langle f_j,W_g f_k\rangle\langle f_k,W_{g'} f_j\rangle\)
之和，逐项非负。

写 \(F=\sum_{j\in J} f_j\)，有 \(\|F\|^2\le CX\)。因 \(D_j\ge M_k\) 逐点且 \(f_j,f_k\ge0\)，
\[
 \sum_{j\ne k}\theta_k\langle f_k,f_j\rangle
 \le\sum_j\langle F,D_j f_j\rangle
 \le (e^{sc}-1)\|F\|^2+
       \|F\|\|\Phi\|\left(\sum_j|1-\theta_j|^2\right)^{1/2}
 \le C(cX+\sqrt X).
\]
对任一所用正隙 \(g\)，把 \(\langle F,W_g F\rangle\) 减去对角和。前者至多 \(e^{gc}\|F\|^2\)，后者至少 \(|J|-C\sqrt X\)，用 PC62。故非对角之和也是 \(O(cX+\sqrt X)\)。按几何平均不超过算术平均即得 PC75。

给小常数 \(\xi>0\)，保留 \(Q_{jk}\ge\xi/(XR)\) 为边。由 PC74，每行边数至多 \(C T R/\xi\le C T_\zeta R^2/\xi\)。所弃的 \(Q\) 总量用 \(\min(x,d)\) 的 Lipschitz 界及 \(\min(x,d)\le\sqrt{dx}\) 估计，至多 \(C\sqrt\xi+o(1)\)。PC74 说明经过任一弃边的概率也可任意小。

先定 \(\zeta,\xi\)，再对曾出现过的不同号数量用 Markov 取固定上限。除了总概率可任意小的事件，沿路始终有号过半，且路径见到的号不超这个上限，任意两个同时过半的号必由保留边相连。有限个相对开集 \(\{v:F_j(U_v)>1/2\}\) 覆盖连通区间，它们的非空成员交图连通。对任意事先指定的两端时刻，再按 PC69 各付一次硬号误差。这就证明了 PC61。没有将辅助号过程当成马尔可夫链，也未以两个时刻间的平均能量代替整段命中概率。
