# 一批局域词共用一个热谱选择器

下文沿用 [FILTER](FILTER.md) 和 [相传递](../phase-rank/TREE.md) 的记号和假设。分母一直是全迹。J 无须由热谱排名产生，必须是同一圆上与能量及空间平移对易的正压缩。允许非投影，用同一 J 做每张表。可先限定某个守恒扇区，此时允许集加上 $J\le\Pi$，下述迹和块也限制到该扇区，仍用全迹归一。

## 1　先在局域词标签上压缩

令 $\Pi_r$ 是标签空间任意 r 维投影，每个入端热向量用同一个投影。右乘时默写 $\Pi_r\otimes I$。由 Hilbert–Schmidt Cauchy 有
$$
 \sum_{X,Y}|\operatorname{Tr}F_X^*F_Y|^2
  =\sum_{X,Y}|\operatorname{Tr}\sqrt\gamma\, V_X^*V_Y|^2
  \le\sum_{X,Y}\|V_X^*V_Y\|_2^2=K,\qquad V_X=F_X\gamma^{-1/4}.
$$
滤子对所有标签相同，故 $\|B\Pi_r\sqrt{\widetilde J}\|_2^2\le\|F\Pi_r\|_2^2\le\sqrt{rK}$。定义 $B^\perp=B(I-\Pi_r)$。有
$$
 \boxed{\ \kappa^2\nu_{\tau,J}((-\infty,E])\le
  \sqrt{rK}+\|B^\perp\sqrt{\widetilde J}\|_2^2 .\ }                    \tag{6}
$$
这一版不需要三角投影常数。令 D 为 [原端片试词](FILTER.md)，M 为其标签 Gram。取 $J=1$，末项上端为
$$
 \big(\sqrt{\operatorname{Tr}(I-\Pi_r)M}+
      \|(B_{\rm raw}-D)(I-\Pi_r)\|_2+\delta\sqrt C\big)^2 .          \tag{7}
$$
可以直接测 $\|B_{\rm raw}(I-\Pi_r)\|_2^2$，只加逆向误差。若 r 比 $P^{2j+1}$ 少一个固定幂，第一项可由原四词估计支付。若用全部标签 r，第一项可能发散。报出前几个方向的正投影不够，还要上控余项。

**一个无需逐标签恢复的空间版。** 设标签为一个有限平移群、抽样均匀，取实物理词的全部平移。以任意 r 个字符为投影，用实词时可取共轭闭集 L。令 $c(z)$ 为两臂带符号和在标签相差 z 时的交乘对全体基点的平均，不含 $1/\sqrt{|G_{\rm tr}|}$ 的两份标签权。则
$$
 \|B_{\rm raw}(I-\Pi_r)\|_2^2
   =c(0)-\frac{1}{|G_{\rm tr}|}\sum_z c(z)\sum_{\chi\in L}\chi(z).
$$
由有限 Fourier 正交直接展开。实部取向相反时配对共轭字符。每臂先整体滤波，保留负号和全部混合时距。非周期的宏子盒只能按实际标签取正交表，不得偷换成整盒字符。式 (6) 适用于这类任意表。

## 2　输出费用在热谱各块的分配

记 $\mathcal E$ 为投到能量及全部空间平移共同本征块的压缩和，块内不再对角化。可额外要求中心对易，此时一起压缩。令 $W=B^\perp$，也可取 r 为零。定义
$$
 Z_W=\gamma^{-1/2}\mathcal E\left(\sum_X W_X^*W_X\right)\gamma^{-1/2},
 \qquad
 Z_{W,\theta}=\gamma^{-1/2}\mathcal E\left(
 \int_0^\infty\operatorname{Tr}_{X} f_\theta(H_s(W)^*H_s(W))\,ds
 \right)\gamma^{-1/2}.                                             \tag{8}
$$
$\operatorname{Tr}_{X}$ 只加标签对角块。热权为正的各块有限维，式 (8) 逐块解释，允许整体无界。按 $\gamma$ 可积。对所有允许的 J 有
$$
 \operatorname{Tr}\gamma J Z_W=\|W\sqrt{\widetilde J}\|_2^2,\qquad
 0\le\operatorname{Tr}\gamma J(Z_W-Z_{W,\theta})\le K/(3\theta).
                                                                    \tag{9}
$$
积分未截前每个共同块内两侧热因子恰有 $\int p/(p+s)^2 ds=1$。截去的部分是正算子，先取部分迹和块压缩，再用 $0\le J\le I$ 及 [FILTER (2)](FILTER.md) 的全迹误差。$V(I-\Pi_r)$ 的四次费用不增。没有用 $f_\theta$ 的算子单调性，亦未要求 J 与各费用矩阵对易。

**替代输入。** 任意有 $\|W-W'\|_2\le e$ 的试核，两个未截费用对同一 J 的迹平方根相差至多 e。可取 $W'=B_{\rm raw}(I-\Pi_r)$，或使用残差已付的 $D(I-\Pi_r)$。对 $D_X=U_XG$，未截费用直接为 $\mathcal E(\sum_X U_X^*U_X)$，不需要除以小热权，标签投影只需先重组 $U_X$。任意估计矩阵只在未截费用或已付 (9) 的情况下替换。一个标量迹近似不给出任意 J 上的算子误差。得到这些压缩块或其上界本身仍需要物理输入。

**旁观因子。** 当附加系统独立且 $A'_X=A_X\otimes T_S^w$，热权 $\gamma_S$ 记为 $q_a$，取同一标签投影。$W'_X=W_X\otimes\sqrt{\gamma_S}$。$H'_s$ 是 $H_{s/q_a}$ 的直和，积分变量变化给每块 $q_a$。在共同能量和动量基里，原矩阵对旁观指标已经对角。即使总能量共振，也不会新增非对角元。同一旁观指标内部的简并条件与原来恰同。因此
$$
 Z'_{W}=Z_W\otimes I,\qquad Z'_{W,\theta}=Z_{W,\theta}\otimes I.
$$
C、K、(6)–(9) 的全迹标量和下面的最优保留值都不变。若另加扇区限制，则需扇区也按 $\Pi\otimes I$ 延伸。联合电通量投影不必满足这一点。

## 3　共同选择的必要次序

给定有限批试验 $a=1,\dots,m$，各取一个块费用 $Z_a$，可以是 (8) 中任一种或上节有误差的替代。各个词用不同标签表及不同投影均可。对 $L>0$ 定义
$$
 \boxed{\quad
 B_{m,L}=\min_{\lambda_a\ge0,\ \sum\lambda_a=1}
   \operatorname{Tr}\gamma\big(I-L\sum_a\lambda_a Z_a\big)_+
  =\max_{J}\left[\operatorname{Tr}\gamma J-
                   L\max_a\operatorname{Tr}\gamma J Z_a\right].\quad} \tag{10}
$$
右边的负最大值先写成对概率向量的最小值，再用双线性极小极大定理。固定概率向量后逐块投到正谱即可。无限多块时正压缩的积空间紧，各迹尾由 $\operatorname{Tr}\gamma(I+\sum_a Z_a)<\infty$ 一致控制。也可先截有限块，误差按此支付。**在最坏混合上随意挑一个最优投影不一定是鞍点。** 取右侧的最优 J，或用任何候选 J 直接下控。仅需一个简单充分证书时可用 $\operatorname{Tr}\gamma(I-L\sum_a Z_a)_+$，其正谱投影同时支付每个费用。每块线性规划的对偶若仅给一组 $\lambda$，所得是 (10) 上端。

例如两个等权热态，费用为 $\operatorname{diag}(0,1)$、$\operatorname{diag}(1,0)$。分别选各能留一半。共同选择在 $L\ge2$ 的值为零。另一个例子在同一简并块取两个夹角 $\pi/4$ 的一维投影，权 $\gamma=I/2$。$L=2$ 时两项等权为最坏分配，(10) 恰为 $1/(2\sqrt2)$，逐项对角截断会漏掉块内的相干选择。见 [tests.py](tests.py)。

## 4　一次时间缓冲够用的条件推论

按[上游 TREE](../phase-rank/TREE.md)固定 j、$k=4^{(j-1)(j+2)/2}$，取各基础自伴词、每个有限深度模板所需的全部合格 k 叶子表。在原相空间的可数检验上依次列入这些试验。每个试验只需一个固定缓冲 $\tau>w$。取共同 $E>0$，每项 $\liminf\kappa>0$。令 $r_a K_a\to0$；若费用截过，另需 $K_a/\theta_a\to0$；若使用替代输入，需未截费用的范数误差趋零。对每个固定试验按原物理盒先细化再扩盒。所有小量在这个次序下都要实付。

若对每个有限 m 及 L 沿原提取有 $\limsup_P\limsup_a B_{m,L}\ge c>0$，其中下标 a 在此处指格距，则存在保留质量至少 c 的共同极限，单站相测度满足
$$
 0\le\nu_J\le {\bf1}_{\{\Delta_\xi\ge E/k\}}\,\nu .                   \tag{11}
$$

**证明。** 固定 m、L，右端最优 J 保留至少 $B_{m,L}$，每个费用至多 $1/L$。先在固定 P 沿细化抽取，保留第一批读数及同一 J 的全部固定测试子极限。再沿扩盒取极限。按 m、L 递增和有限交条件对这些可取极限作共同对角抽取，令损失趋零。等价做法是在第 n 次选充分大的 P 使前 n 个条件和 $B_{n,n}\ge c-1/n$ 的内上限成立，先在这一 P 下沿相容细化抽取再进入下一次。保留原混合表。由 (6)、(9) 和替代误差知每个固定测试的 $\nu_{\tau,J}((-\infty,E])\to0$。

对固定 $v>0,\epsilon>0$，将较晚的配对分三段。$\omega>E$ 至多 $e^{-vE}C_J(\tau)$，$-\epsilon\le\omega\le E$ 至多 $e^{v\epsilon}\nu_{\tau,J}((-\infty,E])$，$\omega<-\epsilon$ 用**未选**原反向配对至多 $e^{-(P-2\tau-v)\epsilon}C(\tau)$。最后一项对分离词消失。故得上游 TREE (4) 在极限中的结论。之后使用该文 (5) 的正谱、所有固定深度的树和可数覆盖，见[换站复核](AUDIT.md)。整个过程中同一组叶在同一表内共用 J。各次极限不把 $v$ 随 P 增大。

若只需要一个指定相，还需每个邻域确实有正质量，或由覆盖比较补足。若只在中性扇区使用本法并能使被丢弃的中性**绝对**热权趋零，则可配合 [AUDIT 的主控加强](AUDIT.md) 在其前提下覆盖全部原支撑相。只有 $c>0$ 时不能这样推。式 (10) 没有给出各向同性原运行的实际 c。
