# PA · 普通周期场按标记配对，一次有限样本检验

**PROVED-DRAFT / CONDITIONAL，统计充分条件。** [WT5](WINDOW.md) 中反向抽 $X\mid U$ 的代价对稀薄标签可能很高。以下检验完全省去按标记重抽 X。仍需 [CH2](../etd57-wilson-audit-20270102/CONDITIONAL.md) 的逐键条件抽样。只检验一只指定有限盒，未给出实际样本通过，也未给出跨加细的一致证明。

## PA1 · 取样约定

固定 [EH](ENTROPY.md) 的 Wilson 盒、同一个有限标记规则、字母总数 L、外层个数 N 和每轮符号数 $k\ge2$。可另用训练集选规则，随后冻结。两端用相同规则和各自独立的随机数。取 N 个独立真周期场，记录 $(X_i,Z_i,U_i,V_i)$，以 $(U_i,V_i)$ 填满 $L\times L$ 计数表，包括未出现的格。时间平移给 $t_X=t_Z$。

只看第一端标签序列 $U_1,\dots,U_N$，按原始顺序在各同标记组内两两配对，落单者留在总数 N 内。每对 $(X_i,X_{i'})$ 独立跑 CH2 **一路**。条件于两个端点，完整通过率是
$$
 \gamma a(X_i,X_{i'}),\qquad
 m=2(2j)^3+1,\quad \gamma=(1-1/k)^{m/2}.
$$
不能利用 Z、V、亲和度或耗时重新匹配。计成功总数 S，未决作失败。若每个成功都能与同一批预置独立随机流上的精确成功逐个对应，则停止可以自适应。有限热浴或近似硬币本身不满足此声明，须另给耦合误差。

## PA2 · 成功数的单侧偏差

记 $a_u=E[a(X,X')\mid U=U'=u]$，两份独立。令 $p_*=\gamma(1-t_X)=\gamma E a_U$。给定标签序列，每对使用不交样本，精确成功指标条件独立。对 $z>1$，设 $n_u$ 为出现次数，则
$$
 E[z^S\mid U_1,\ldots,U_N]
 \le\prod_u(1+(z-1)\gamma a_u)^{\lfloor n_u/2\rfloor}
 \le\prod_{i=1}^N \sqrt{1+(z-1)\gamma a_{U_i}}.
$$
独立性与平方根凹性给 $E z^S\le(1+(z-1)p_*)^{N/2}$。所以对固定 $p\ge p_*$、$x>p$，
$$
 \Pr(2S/N\ge x)\le e^{-N D_{\rm Ber}(x\Vert p)/2}
 \le \exp[-N(x-p)^2/(4x(1-p))].
$$
第一步按 z 优化 Markov 界，$x=1$ 取极限。第二步从 p 积分二阶导 $1/[u(1-u)]\ge1/[x(1-p)]$。这里并未把 S 假定成二项分布。奇数余项只能使单侧结果更保守。

取 $a=m/(2k)$，$p=(1-1/2048)/\sum_{i=0}^{12}a^i/i!$。因 $\gamma\le e^{-a}$，若 $t_X\ge1/2048$ 则 $p_*\le p$。观察 $x=2S/N$，检验
$$
 x>p,\qquad N(x-p)^2\ge28x(1-p).
$$
右尾阈值对 x 单调，故在此原假设下通过概率至多 $e^{-7}$。当 k 太小或标签太多，这个检验可能没有功效。不能把落单者丢掉再除以实际配对数。例如一个标签质量很大且内部完全一致，大量稀薄标签内亲和度近零，几乎只有前者能配成对。

## PA3 · 用同一批数据下界记录纯度

记 $\widehat r,r$ 为经验表与总体表，$\tau=1/16384$。按 [Csiszár–Shields 推论 2.1](https://www.renyi.hu/~csiszar/Publications/Information_Theory_and_Statistics%3A_A_Tutorial.pdf#page=19) 的类型计数，对每种表乘上与经验律的似然比即得概率上界 $e^{-ND(\widehat r\Vert r)}$，可能的表至多 $(N+1)^{L^2-1}$ 种。若
$$
 N\tau\ge 7+(L^2-1)\lceil\log_2(N+1)\rceil\,0.694,
$$
则 $D(\widehat r\Vert r)\le\tau$ 除去至多 $e^{-7}$ 的例外概率。这个方向允许观察零格。不可把 L 换成观察到的字母数。

若 $\widehat P=P(\widehat r)\ge0.993$，取 $R=\sqrt{\widehat r}$（逐项），$C=RR^*R/\widehat P^{3/4}$。其 Schatten $4/3$ 范数为 1，Hilbert–Schmidt 范数至多 1，沿 R 的分量 $\widehat P^{1/4}>0.99824$。在上式好事件上，$\langle R,\sqrt r\rangle\ge e^{-\tau/2}\ge1-\tau/2$。用正交补和 Schatten 对偶，
$$
 P_0^{1/4}\ge\langle C,\sqrt r\rangle
 \ge0.99824(1-\tau/2)-0.06\sqrt{\tau}>0.99^{1/4}.
$$
因此两关同时通过，误判 $P_1>0.97740$ 的频率学上界为 $2e^{-7}<0.002$，由 WT5 的 $t_X+t_Z\le1/1024$。这是对预先固定一次实验的错误通过概率控制，不能作事后置信概率解释。两关之间允许依赖。若整份数据与理想过程能以至多 $\epsilon$ 概率失配，错误上界再加 $\epsilon$。多盒、挑规则或多次查看须另作联合控制。

[paired.py](paired.py) 从标准输入读取严格整数 JSON。字段为偶时间 `j`、每轮符号数 `inner`、完整字母数 `labels`、第一端为行的方阵 `table`、精确或保守成功数 `successes`。N 为表中总数。对每个平方根用整数平方根向下取到 $10^{-12}$，四次迹在非负项上单调，阈值比较用有理数。脚本无法验证独立性、预注册、平衡、规范取法和条件硬币的真实性。自测里的两百万计数为构造的算术例，未跑两百万只 Wilson 盒。若只想判断全纯度，须同时比较直接 CH2 两路法的成本，本法未保证更快。
