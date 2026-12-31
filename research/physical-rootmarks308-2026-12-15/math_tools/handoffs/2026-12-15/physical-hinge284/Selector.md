# 近处另有资料时，只付选择的条件信息和作用误差

沿 [批量估计](Batch.md) 的真实口径。这里区分两组控制。\(c_0\) 是 FJ1 所给的各层 \(V\) 与远段。\(c\) 是 [SKT6](../physical-socket261/README.md) 允许的完整控制，含 \(c_0\)，可另有近处未动键，在各活动层上端的独立点规下不变。只比较只读 \(c\) 的联合左乘表。全文先用固定格的概率，不向裸场的外部空间另外加入一只平衡假设。

令 \(\Lambda_c(dg)\) 为实际表，质量至多一。给 \(c,g\) 另抽一个近似表值 \(h\)，其条件分布任意。写 \(\Gamma_c(dg,dh)\) 为二者的联合次概率。补入一个各层均取恒等元的点，使它总质量为一，或保留单独的墓地号。下文的配对积分只取原质量，各个成本和概率按补足后的律计算。取 FJ9 的真实普通圆 \(P\)，在其墙上按 \(\Gamma_c\) 抽取，记总律为 \(\mathbb P\)。

每条正向横边 \(e=ij\) 定义四维正交矩阵和差
\[
 T_g y=g_i^{-1}y g_j,\qquad d_g=(T_g-I)V_e,\qquad N_g=\sum_e|d_g|^2 .
\]
矩阵和差均隐含边标。令
\[
 \begin{split}
 R_e&=T_g-T_h,\\
 Q(g,h)&=\sum_e\min\{\|R_e\|_{\rm op}^2,\
                   |R_eV_e|^2+|R_ed_{h^{-1}}|\},\\
 b(g)&=\beta E(g)=2\beta N_g,\qquad
 \mathcal I=I_{\mathbb P}(h;c\mid c_0).
 \end{split}                                                       \tag{HC1}
\]
所有层相加。墓地处差和费用取零。允许 \(\mathcal I=+\infty\)。对两只原正热窗内任意单位列 \(u,v\)，记次概率
\[
       d\nu=|u(q)v(S_gq)|\,dq\,d\Gamma_c(g,h)
\]
（去掉墓地）。由于 \(S_g\) 只改 \(a\)，对 \(dq\,\Gamma_c\) 换元保测度，Cauchy 给 \(\nu(1)\le1\)。存在与表无关的常数
\[
 \boxed{\displaystyle
          \int b(g)\,d\nu\le C\big(1+\mathcal I+\beta E_{\mathbb P} Q(g,h)\big).}
                                                                    \tag{HC2}
\]
这里 \(E_{\mathbb P}\) 表期望。特别，取下确界后若
\[
    \inf_{\Gamma_c}\{\mathcal I+\beta E_{\mathbb P}Q\}
                         = o_*(\beta^{2/3}),                       \tag{HC3}
\]
则 SKT6 的全表满足 [两词压缩和原列结论](README.md)。下确界只在耦合的第二坐标上取。可以先把原核上端点规平均，原配对中再选任意掩膜的次表均受同一估计，无需对每个掩膜重新证明 HC3。

## 1　使两端判决容忍误差

只在本节对一层求和。记 \(\delta=1/200,\ \kappa=\delta^2/50000\)。把 FJ6–8 的开事件中 \(\beta X_h>-1\) 换成 \(X_h>-\kappa N_h\)，仍用 \(Z(q,h)=2\beta N_h\mathbf1_A\)。FJ5 不变。在第二支上用
\[
          \mathbf1_{\{X_h>-\kappa N_h\}}
                       \le e^{\beta(X_h+\kappa N_h)/2}.
\]
在四向的根内使用 FA7 的反向转动，取步长 \(\delta/144\) 后仍有
\[
       \exp[-\beta N_h(\delta^2/6912-\kappa/2)]
\]
的上端，括号为正。故 \(Z\) 仍满足 FJ7–9，指数参数可减小。特别对任意只读 \(c_0\) 的联合表 \(\sigma_{c_0}(dh)\)，有
\[
 E_{P\sigma}\exp\!\left(\epsilon\sum_j Z(q_j,h_j)\right)\le C_*
                                                                    \tag{HC4}
\]
以及 \(h^{-1}\) 的同式。这里和下文 \(X_h=\sum_ed_h\cdot Y_e\) 没有加权，\(T_0,T_1\) 用 \(|d_h|^2/N_h\) 加权。采用 FJ §5 的较宽斜率时随其选用更小的 \(\delta\)。

**逐构形比较。** 有
\[
 b(g)\le4\left[Z(q,h)+Z(S_gq,h^{-1})\right]
                 +4(1+\kappa^{-2})\beta Q(g,h).                   \tag{HC5}
\]
证明如下。在 HC1 中逐边选实现较小值的一支，平局任选。总有
\[
 \sum_e|R_e V_e|^2\le Q,\quad N_g\le2N_h+2Q,\quad
 \sum_e|R_e d_{h^{-1}}|\le\sqrt{QN_h}+Q ,
\]
最后一式对选第一支的边用 Cauchy，另一些直接相加。若 \(Q\ge\kappa^2N_h\) 即得 HC5，含 \(N_h=0\)。否则 \(N_h>0\)。用 \(Y_e(S_g q)=T_g^{-1}Y_e(q)\)，得
\[
 \begin{split}
 X_h(q)+X_{h^{-1}}(S_gq)&=\sum_e (R_ed_{h^{-1}})\cdot Y_e,\\
 |T_0(S_gq,h^{-1})-T_1(q,h)|&\le 2\sqrt{Q/N_h},\\
 |T_1(S_gq,h^{-1})-T_0(q,h)|&\le 2\sqrt{Q/N_h}+4 Q/N_h .
 \end{split}                                                       \tag{HC6}
\]
确实两端的权逐边相同。第一处平均误差是 \(\sum |d_h|^2 R_e V_e\cdot Y_e/N_h\)。第二处用 \(R_e T_h^{-1}V_e\)，选第一支的边可直接用算子范，第二支分为 \(R_e V_e+R_e d_{h^{-1}}\)。用 \(|d_h|\le2\) 与 Cauchy 即得。源、目标两只 \(T_0\) 若有一只低于 \(\delta/2\) 即命中相应的 \(A\)。否则两只 \(T_1\) 都严格超过 \(\delta/3\)，且两只 \(X\) 之和大于 \(-2\kappa N_h\)，所以也至少一端命中。由 \(N_g\le4N_h\) 得 HC5。对各层加总即可。

## 2　两个边缘的费用只读一张普通圆

设 \(\sigma_{c_0}\) 为 \(\mathbb P\) 下 \(h\mid c_0\) 的正则条件律。与 \(\mathbb P\) 的 \((q,h)\) 边缘比较，有
\[
  D\big(\mathbb P_{q,h}\ \|\ P^{\rm wall}(dq)\sigma_{c_0}(dh)\big)
             =\mathcal I .
\]
因为给 \(c\) 后抽 \(g,h\) 不用其余墙键。HC4 及熵变分给
\[
 E_{\mathbb P}\sum_j Z(q_j,h_j)\le
                   (\mathcal I+\log C_*)/\epsilon                 \tag{HC7}
\]
并有逆表同式。
**联合指数矩。** 设 \(D(c,h)=d\Gamma_c^h/d\sigma_{c_0}\)，\(\Gamma_c^h\) 是补足后的第二边缘。一般情形在奇异部分置 \(D=+\infty\)，\(\Gamma_c^h\) 不充电的地方可任取正值。取
\(0<\alpha\le\min(\epsilon/8,1/[4(1+\kappa^{-2})])\)，则
\[
 \boxed{\displaystyle
   \int \frac{\exp(\alpha b(g)-\beta Q(g,h))}{D(c,h)}\,d\nu
                 \le \sqrt{H_1H_2}\, C_* .}                     \tag{HC7a}
\]
实际上允许任何 \(c_0\) 给出的参考概率。由 HC5，令 \(B=\sum_j Z(q_j,h_j)\)，\(B'=\sum_j Z((S_gq)_j,h_j^{-1})\)，则 \(\alpha b(g)-\beta Q\le\epsilon(B+B')/2\)。在 \(dq\,d\Gamma_c/D\) 上对 \(|u|e^{\epsilon B/2}\) 与 \(|v\circ S_g|e^{\epsilon B'/2}\) 用一次 Cauchy。源端先积去 \(g\)，剩余 \(h\) 测度受 \(\sigma_{c_0}\) 支配。目标端在积去 \(g\) **之前**换元 \(q\mapsto S_gq\)，它不改 \(c\)，也不改 \((g,h)\)，再积 \(g\)，剩余 \(h\) 测度同样受支配。两侧用 [BRC1](../physical-brace263/README.md) 和 HC4。这里 \(H_1,H_2\) 为热窗单位列模方由同一普通圆墙律支配的常数。

令 \(U=(\log D)_+\)。任意非负的 \(F(c,g,h)\) 在 \(S_g\) 下不变，所以
\[
  \int F\,d\nu\le\tfrac12(H_1+H_2) E_{\mathbb P}F .
\]
取条件边缘作参考时 \(E_{\mathbb P} U\le\mathcal I+1/e\)，由 \((-x\log x)_+\le1/e\) 即得。以 \(x\le e^x\) 代 HC7a 中 \(x=\alpha b-\beta Q-\log D\)，再取 \(F=U+\beta Q\)，即证 HC2。没有把目标端事件在源端律上付费，也不要求 KL 控制二阶矩。若有掩膜，在补足前的测度中取子测度，原证明的全部正积分仍上控它，\(D\) 仍用未删前的密度比。

## 3　少量高价异常和有限选单

实际上有不需有限 KL 的版本。对任意参考 \(\sigma_{c_0}\)，把不绝对连续部分的 \(U\) 置 \(+\infty\)。存在 \(c_1,c_2,C>0\) 使
\[
 \boxed{\displaystyle
 \nu\{b(g)>R\}
       \le C e^{-c_1R}
           + C\mathbb P\{U+\beta Q>c_2 R\}.}                     \tag{HC8}
\]
在 \(U+\beta Q\le \alpha R/2,\ b(g)>R\) 上直接用 HC7a，付 \(e^{-\alpha R/2}\) 乘原常数。在 \(U+\beta Q\) 超额事件上，利用它在两端同一，按上述平方和付原概率本身。故 \((U+\beta Q)/\beta^{2/3}\to0\) 依概率便足够。只要求同一个 BRC45 常数的一小固定比例也足够。

若 \(h\) 只从 \(c_0\) 指定的 \(M\) 张表中选取，参考表可按相同权重取它们的混合。具体是先用 \(c\) 选一号，再从其只读 \(c_0\) 的预定概率表抽 \(h\)，最后可按 \(c,h\) 任意抽 \(g\)。此时 \(U\le\log M\)。用墓地补齐时可另加一号。即使原表 \(g\) 对这份参考处处奇异，只要 \(\log(M+1)=o_*(\beta^{2/3})\)，且有一个这样的配对使 \(Q=o_{\mathbb P}(\beta^{-1/3})\)，仍能压成两词。确定选单是特例。逐层整体变号给 \(Q=0\)。逐边比较时只使 \(T_gV=T_hV\) 并不能一般保证 HC6 的第一行消失，HC1 特意保留了虚部测试方向的差。

## 4　只需知道近似表的覆盖概率

还可直接作一次积分，省去选取近似表和截断信息密度。对任何可由 \(c_0\) 选的参考概率 \(\sigma\) 和 \(t>0\)，令
\[
    \mathcal L_t(c_0,g)=-\log\int e^{-t\beta Q(g,h)}\,d\sigma_{c_0}(h).
\]
有限格上 \(Q\) 有统一有限上端，且 \(c_0\) 知道 \(V\)。固定 \(t=1\) 时
\[
 \int b(g)\,d\nu\le C(1+E_{\mathbb P}\mathcal L_1),\qquad
 \nu\{b(g)>R\}\le Ce^{-cR}+C\mathbb P\{\mathcal L_1>cR\}.          \tag{HC9}
\]
这里 \(\nu,\mathbb P\) 只用 \((q,g)\) 边缘。在墓地可令价格为零并把参考表的一半放在墓地号，至多增加 \(\log2\)。

证明。给 \(c,g\) 用密度 \(e^{\mathcal L_1-\beta Q}\) 抽 \(h\)。其对 \(\sigma\) 的 KL 加上平均 \(\beta Q\) 正好是 \(\mathcal L_1\)。先混合 \(g\) 再求 KL 只减，最优 \(c_0\) 参考正好给条件信息，故 HC2 给一次矩。反过来，任何耦合和任意参考表，平均条件 KL 加失真不低于同一参考表的 \(\mathcal L_1\)，但此处是保留 \(g\) 后对 \(h\mid c,g\) 求 KL，不能将 \(\inf E\mathcal L_1\) 和 HC3 的下确界认成相等。

对于尾，先把 \(g\) 限在 \(\mathcal L_1\le t\)，这时 \(h\) 边缘是质量至多一的核，密度逐点至多 \(e^t\)。并且 \(\Pr(\beta Q>2t\mid c,g)\le e^{-t}\)。在该部分直接用 HC5，若 \(\beta Q\le2t,\ b(g)>R,\ 8(1+\kappa^{-2})t\le R/2\)，则两头至少一只 \(B,B'\) 大于 \(R/16\)。HC4 给每端事件至多 \(C_*e^{t-\epsilon R/16}\) 的原律概率，付一次 Cauchy。取 \(t=cR\)，\(c\) 充分小，即得 HC9。这个证明对一列随 \(g\) 改变的好集合也有效。

特别，若真表几乎每次都能命中参考表中一小块，
\[
      \sigma_{c_0}\{h:\ \beta Q(g,h)\le r\}\ge e^{-s},
\]
则 \(\mathcal L_1\le r+s\)。只要该断言在原普通圆以概率趋一成立且 \(r+s=o_*(\beta^{2/3})\)，仍可用 HC9。这里可以只检验实测的单一门槛，毋须控制极端表的总期望。连续选轴和随机表不要求有离散码本。

**更直接的指数矩。** HC9 也可由下面的联合矩一次给出。取 \(0<\alpha\le\min(\epsilon/8,1/[4(1+\kappa^{-2})])\)，则
\[
 \boxed{\displaystyle
       \int\exp(\alpha b(g)-\mathcal L_1(c_0,g))\,d\nu
                          \le\sqrt{H_1H_2}\, C_* .}              \tag{HC10}
\]
按 HC5，逐 \(h\) 有 \(\alpha b(g)-\beta Q(g,h)\le \epsilon(B+B')/2\)。在 \(\nu\,\sigma(dh)\) 上积分，右侧指数的两个因子分别跟 \(|u|,|v|\) 作 Cauchy，**此处 \(h\) 完全由参考表独立抽**。源侧直接删去实际 \(g\) 的质量。目标侧先在 \(dq\) 中改为 \(S_gq\)，\(c,c_0\) 都不变，再删去实际 \(g\) 的质量。两侧各用 HC4 即证。以 \(x\le e^x\) 得一次矩，分 \(\mathcal L_1\le\alpha R/2\) 与其余两支得尾。与 HC8 相比，HC10 不需要取密度比，代价是把参考表对旋转自身的不确定性也计入了价格。
