# 固定码本的精确答案是逐样本截取

[平均预算](Ordinary.md) 允许极少数样本发较长的消息。若要求输出字母表大小至多 \(\exp(CL^2+o(L^2))\)，对同一物理列可保留整圈的样本波动。取
\[
 V_L=\sum_s b_s/L^2,\qquad
 B_\varphi(x,C)=\int_0^\infty\min\{C,xe^{-z}\}\,d\varphi(z) .
\]
\(b_s,Y_s\) 用 [IQ25](Budget.md)。\(\varphi\) 取 IQ24 三种非负不减函数。\(B_\varphi(v,C)\) 就是 IQ24 的 \(\mathcal L_\varphi(C)\)，对 \(x,C\) 都凹。给定首个样本（含摘要的随机性），写
\[
       \Delta_\omega(D)=\frac1{nL}\sum_j (I_j-I_j^D)_+ .
\]
正亏损也可换成两个分数分别截断后的正亏损。若 \(D\) 有上述硬码本上端，则
\[
 \boxed{\quad
 E_P[\Delta_\omega(D)-B_\varphi(V_L,C)]_+=o(1).
 \quad}                                                          \tag{IQ43}
\]
同时三种 \(\varphi\) 共用一份确定摘要可使正部换成绝对值，并把亏损改成**有符号**的 \(I_j-I_j^D\)。特别在 \(P\) 下，最小平均条件互信息等于
\[
       \frac{\mathcal H}L\int_0^\infty e^{-y}\varphi(y)dy
                     -E_P B_\varphi(V_L,C)+o(1) .                 \tag{IQ44}
\]
这里均按 \(nL\) 归一。若取未筛选 \(\mu\)，同时报空与非空旗和非空整号，用 IQ44 的分支下界，按 IQ42 的分支旗论证给出右边乘 \(\mu(E)\)。每处加条件旗影响至多 \(\log 2\)，给整号后用 IQ39–40。非空号占用仅 \(\log|K|=O(L)\)。在 \(C=0\) 的条件下仍允许 \(o(L^2)\) 个自然对数单位。

## 1　实得价与段长的联合极限

在 \(P\) 上令
\[
       Z_L(z)=L^{-2}\sum_s b_s{\bf1}_{Y_s\ge z}.
\]
对每个固定 \(z>0\)，
\[
       E_P|Z_L(z)-e^{-z}V_L|=o(1).                                \tag{IQ45}
\]
不假定 \(V_L\) 依概率收敛。记 \(k=\max(l,\lceil z/\lambda\rceil)\)，\(j\) 时位的有符号量为
\[
 T_j=\sum_i\frac{\ell_i}L
       \big({\bf1}_{A_{j,k}(i)}-u^{k-l}{\bf1}_{A_{j,l}(i)}\big).
\]
按 [SR5–7](../physical-relay290/Time.md)，\(E_PT_j^2=O(\lambda)\)。将圆按 \(m_0=\lceil L^{1/12}/\lambda\rceil\) 步分块，每块内保留到 \(j-1\) 弧末端的历史。预先向左扩一弧，向右扩 \(k\) 弧。给该块至 \(j\) 点的原历史 \(\mathcal F_j\)，有
\[
        E_P|E(T_j\mid\mathcal F_j)|\le C_z\eta+O_\infty .          \tag{IQ46}
\]
理由是对历史任意模长不超一的测试先用 SR5 将扩大的块换为端权 \(h\) 的开窗。对两种长度均可使用相同的左侧，左侧包含测试和对 \(a_{j-1}\ne i\) 的限制。右侧选在该项的末点，分别调用 SR5，各付 \(O(\eta)\)。左侧端向量绝对值受 \(U_{\rm 左长} h\) 支配。将 \(Q_i^k,Q_i^l\) 换为首项，所有余项的 HS 误差和 \(O_\infty\)。留下的两项只差 \(\rho_i^{k-l}\)，由 SR4 一致相差 \(O_\infty\)。公共因子的绝对和有界，由
\(\sum\kappa_i^2=O(1),\ \|\sum G_i\|=O(1)\) 及 Cauchy。这就给 IQ46，未对整圈的未来条件作预测。

块内将 \(T_j-E(T_j\mid\mathcal F_j)\) 按 \(j\bmod k\) 分列。同列的两项正交，因为前一项在下一项的过去已知。每块二范至多 \(C_z\sqrt{k m_0\lambda}\)。尾块照付，块间用三角。除以 \(L\sim n\lambda\) 后总误差
\[
        O_z\left(\sqrt{k/(m_0\lambda)}+\eta/\lambda\right)+o(1)=o(1).
\]
这里 \(q\) 固定，\(k=O_z(1/\lambda)=O_z(\log L)\)。\(u^{k-l}\to e^{-z}\) 即得 IQ45。IQ25 给一阶尾控制，因此
\[
 E_P\int_0^\infty |Z_L(z)-e^{-z}V_L|\,dz=o(1).                    \tag{IQ47}
\]
在紧区间用 \(E_P V_L=O(1)\)，在尾部逐段积分再用 IQ25 的后半。另由 [SR27](../physical-relay290/Clock.md) 和 [AR20](../physical-relay290/Halving.md)，
\[
      V_L=\frac{-\log P(J)}{L^2}+o_{L^1(P)}(1)
           =\frac{\overline{[I_{3/32}]_0^L}}L+o_{L^1(P)}(1).      \tag{IQ48}
\]
横线为整圈移位平均，\(I_{3/32}\) 是原环片短距信息密度。此处可替截断版本，由 AR13、AR5 及截断误差。IQ48 给出**未用隐号的读法**，也保证 \(V_L\) 一致可积。

## 2　逐样本的预算不能借到别的场上

用 IQ26 的 \(a_s\)。加强为
\[
 E_P\left(\sum_s a_s-\log|\mathcal D|\right)_+=o(L^2).           \tag{IQ49}
\]
证明时先将每个正部去掉。\(a_s\le [\iota_s]_++b'_s\)，其中 \(\iota_s=\log[P(J_s\mid D)/P(J_s)]\)，\(b'_s\) 是 IQ15 非负余项（星时零）。每个 \((-\iota_s)_+\) 均值至多一。实得求和满足
\[
 \sum_s\iota_s=\log\frac{P(J\mid D)}{P(J)}
        +\log\frac{P(J)}{\prod_sP(J_s)}
        +\log\frac{\prod_sP(J_s\mid D)}{P(J\mid D)}.
\]
末两项正部均值至多 \({\rm TC}_P(J)+1\) 和 1。第一项至多 \(-\log P(D)\)，超过 \(\log|\mathcal D|\) 的正部均值至多一。故 IQ49。全程只按 \(P\) 计费。

按 IQ13–15 的非负余项估计，IQ27 可先在一个样本上求和，再对上界两边之差取正部和期望，余项仍为 \(o(1)\)。故
\[
 \Delta_\omega(D)\le L^{-2}\sum_s a_s\varphi(Y_s)+o_{L^1}(1).
\]
这些 \(a_s\) 同时受 \(b_s\) 限制。逐水平积分，
\[
 L^{-2}\sum_s a_s\varphi(Y_s)
 \le\int_0^\infty\min\{L^{-2}\sum_s a_s,Z_L(z)\}\,d\varphi(z).
\]
在任一固定 \(z\) 区间以 IQ49 替换预算为 \(C\)，在尾部用 \(Z_L\) 控制。因 \(0\le\varphi'\le2\)，IQ47 给 IQ43。这一步也允许任意实得预算 \(-\log P(D)/L^2\) 直接替换 \(C\) 而不先取平均，只要求输出是离散的。

## 3　一个码本同时服务三个时距

沿真实起段，按 \(R_s\) 递减排序，同长按预定环上起点编号。给定本样本，把最长前缀收入表，直到再收一个会使 \(\sum b_s> CL^2\) 或已收完。未收完时不用跳过过贵项，余量至多 \(L\)。取 \(C=0\) 可全报空。报每个入选段的位置、长度、号，再加一对整数表示最后通过的长度和起点（允许专号表示都收或都不收）。不必给未报段的号或价格。首层位置长短至多 \(\exp(O(n\log n))\) 种；每层号形表在 IQ29 的乘积码下至少占 \(\exp(-CL^2-O(n))\) 概率，因此
\[
           \log|\mathcal D|\le CL^2+O(n\log n)=CL^2+o(L^2).
\]
若 \(C>0\) 并要求恰为 \(\log|\mathcal D|\le CL^2\)，把阈值减去足够的 \(O(n\log n)\) 后所得极限不变。若用共同的预选起点，破同长并不假定场可在环上自选原点。

逐 \(z\)，收入的 \(b_s\) 在 \(Y_s\ge z\) 处总和除 \(L^2\)，恰为 \(\min\{Z_L(z),L^{-2}\sum_{\rm 收入}b_s\}\)。与 \(\min\{Z_L(z),C\}\) 之差至多 \(1/L\)，因为若已收完则差为零。若先扣除严格码本的开销，和原 \(C\) 比较再加 \(O(n\log n/L^2)=o(1)\)。按 IQ47 在紧区间积分，再控尾部，故这一选择的加权收益与 \(B_\varphi(V_L,C)\) 差的绝对期望趋零。命中计数和 IQ30–31 沿用，选址由色序列确定。IQ43 的下端因此也取到。

为取到有符号等式，只需将 IQ34 的四类证明作两处改变。

* 另给最后一段的排序键。已知该键就能在外弧判别所有完整外段是否应报，无须知道被挖去的任一号。排序键本身可依全场，IQ37、IQ38 允许另给它，IQ39 中同号给定外部仍至多一份原色表。跨边界的段记位置与长度。
* 未报段可很长。凡未报中心段长大于 \(n/4\)，作为小概率事件处理。对任意固定 \(z\)，此时至少一侧相邻 \(\lfloor z/\lambda\rfloor\) 弧同色，故概率上极限至多 \(2e^{-z}\)，再送 \(z\to\infty\)。其余中央段至多 \(n/4\)，IQ36 的长补弧足够。若中心在已报段的首尾四弧且一侧通过一侧失败，沿 IQ38 的例外处理，不追加位置假设。

在最后的均值比较用 IQ43 替代 IQ24。令 \(S=(nL)^{-1}\sum_j(I_j-I_j^D)\)，\(B=B_\varphi(V_L,C)\)。四类估计给 \(E_PS\ge E_P B-o(1)\)，由 IQ43 及 \(S\le\Delta_\omega\) 得 \(E_P(S-B)_+=o(1)\)，故 \(E_P|S-B|=o(1)\)，不要求 \(E_PB\) 收敛。IQ44 和有符号达到随之成立。若改用平均预算，\(E_P B_\varphi(V_L,C)\le B_\varphi(E_P V_L,C)\)；当样本负担有宏观波动时，两个优化问题可能不同。未假定这种波动在 Wilson 峰列上实际存在。
