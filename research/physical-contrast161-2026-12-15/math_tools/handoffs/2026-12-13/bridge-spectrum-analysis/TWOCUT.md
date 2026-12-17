# 不对易的投影可以只付一次漏权

在 [DECIMATE](DECIMATE.md) 的多尺度计算里，若能在原圆多读相邻两次投影，就可把重复遗漏与真正的传播损失分开。这一步无需空间群的特殊结构。先给独立的单层式，再叠层。这里 \(P\) 是正交投影，\(Y\) 才是正转移。

## 1. 两次投影的锐下端

\(n\ge2\) 为整数，\(Z=\operatorname{Tr}Y^n\in(0,\infty)\)。令
\[
 C=PYP,\quad S=\operatorname{Tr} P Y^n/Z,\qquad
 T=\operatorname{Tr} P Y P Y^{n-1}/Z .
\]
两个插入必须在**同一个未换层的圆**，分母相同。则
\[
 S^2\le T\le S,\qquad
 \boxed{\quad S(T/S)^{n-1}\ \le\ 
       \operatorname{Tr}(C^n)/Z\ \le\ T .\quad}                 \tag{T1}
\]
零 \(S\) 时下端定为零。只读一次可用 \(S^n\)。已知两次的改进来自 \(T\ge S^2\)。若 \(Y\) 与 \(P\) 对易，精确费用恰为 \(1-S\)，与 \(n\) 无关。若 \(Y\) 秩一，下端取等。若 \(P\) 秩一且 \(n>2\)，一般无等号。

在 \(Y\) 的谱基中，\(T=\sum_{ij}\lambda_i^{n-1}\lambda_j|P_{ij}|^2/Z\)。只取对角再用 Jensen 得 \(T\ge S^2\)，对称整理给
\[
 S-T=\frac1{2Z}\sum_{ij}
       (\lambda_i-\lambda_j)(\lambda_i^{n-1}-\lambda_j^{n-1})
                          |P_{ij}|^2\ge0.                    \tag{T2}
\]
这就是两个时刻读数的差。它不要求 \(P\) 为逐点非负核。

改到 \(P\) 像内 \(C\) 的本征基 \(u_i\)，令 \(d_i=\langle u_i,Yu_i\rangle\) 及 \(m_i(l)=\langle u_i,Y^lu_i\rangle\)。对 \(0\le j\le n-1\)，
\[
 A_j=Z^{-1}\sum_i d_i^j m_i(n-j)
    =Z^{-1}\operatorname{Tr}_{P} C^j (P Y^{n-j}P).
\]
每项是正矩乘一条几何列，Cauchy 给 \(A_j^2\le A_{j-1}A_{j+1}\)，包括总和。协方差非负给 \(d_i m_i(l-1)\le m_i(l)\)。故 \(A_j\) 非增，\(A_0=S,A_1=T,A_{n-1}=\operatorname{Tr}C^n/Z\)。用前两项的比例向后延拓得 (T1)。更多连续插入有
\[
 \frac{\operatorname{Tr}C^n}{Z}
       \ge A_j\left(\frac{A_j}{A_{j-1}}\right)^{n-1-j},
           \qquad 1\le j\le n-1.                             \tag{T3}
\]
迹有限时以上求和以单调收敛处理，零次幂作用为恒等。若有区间输入，(T3) 的分子用下端，分母用上端。比值超过一须先排除不相容的输入。\(S,T\) 有同一归一化不意味着两次独立测量可共用风险事件。

(T1) 在只知 \(S,T\) 时给出最优普遍下端。设 \(r=T/S\in[S,1]\)，用 \(Y^n\) 的两个正特征权 \(S/r\) 与 \(1-S/r\)，另添一根零特征。将第一根与零根旋转成投影直线，第一根在上面的投影平方为 \(r\)，第二根完全遗漏。三项恰为 \(S,T,Sr^{n-1}\)。正定限制下可由极限逼近。

## 2. 固定物理步长的一般量

令 \(Y=e^{-sH/n}\)，\(H\ge0,\ p_i=e^{-sE_i}/Z\)，以下假设含能量的和有限。定义
\[
 {\cal E}_s(P)=\tfrac12\sum_{i,j}(p_i-p_j)(E_j-E_i)|P_{ij}|^2.
\]
这是同一投影的双交换子配对的一半。以 \(p_i|P_{ij}|^2/S\) 为概率，\(T/S\) 是 \(\exp[-s(E_j-E_i)/n]\) 的均值。因而
\[
 \operatorname{Tr}C^n/Z\ge
  S\exp\!\left(-\frac{n-1}{n}\frac{s{\cal E}_s(P)}{S}\right).   \tag{T4}
\]
不必先定义无界的 \(H\)。只使用有限步 (T1) 时，若 \(S\ge s_0>0\)，\(S-T\le cS/n\)，\(n>c\)，已得 \(s_0(1-c/n)^{n-1}\)。在原格上可取整步 \(n\) 和邻步插入，再沿原提取传递。仅有固定格粗步的泄漏上端并不支付 \(S-T=O(1/n)\)。

例如 \(Y=\operatorname{diag}(1,0)\)，投影直线对首根的投影平方 \(1-\varepsilon\)。任意固定小 \(\varepsilon>0\) 会给 \((1-\varepsilon)^n\to0\)。另取 \(Y^n=\operatorname{diag}(1-\varepsilon,\varepsilon)\) 和首轴投影，遗漏同样的热质量却精确保留 \(1-\varepsilon\)。可见一次漏权不能替代相邻插入。本例是算子对照，不是 Wilson 反例。

## 3. 用纸面路径消去多尺度重复费

沿用 (D3) 的 \(C_j\)，增加 \(Y_J=T_0^{N/2^J}\)，\(Y_j=C_{j+1}^2,\ j<J\)，\(C_j=\Pi_jY_j\Pi_j\)，原转移改记 \(T_0\)。令 \(Z_j=\operatorname{Tr}C_j^{2^j}\)，\(Z_{J+1}=\operatorname{Tr}T_0^N\)。对每层取 \(Y=Y_j,n=2^j,P=\Pi_j\)。于是 (T1) 给 \(Z_j/Z_{j+1}\) 的下端，\(j=0\) 用 \(S\) 本身。最细层仍是真实原热圆，其余均是**前一轮已经压缩过的**矩阵。前者需要原作用，后者在给定压缩块后是有限计算。对每层分别取界再相乘，得到 (D3) 中可以替换 \(b\) 的新数。

若有些层缺双插入，可用相邻整段 \([k,j]\) 的 (D1)。在长度 \(2^j\) 的 \(Y_j\) 圆上令 \(s_{ji}=\operatorname{Tr}\Pi_i Y_j^{2^j}/Z_{j+1}\)。从 \(j\) 压到 \(k\) 后，周期内第 \(k\) 层重复 \(2^k\) 次，第 \(i>k\) 层出现 \(2^{i-1}\) 次，故费
\[
 e_{kj}=2^k(1-s_{jk})+\sum_{i=k+1}^j 2^{i-1}(1-s_{ji}).
\]
以 \([(1-e_{kj})/(1+e_{kj})]_+\) 作整段下端。对单层可用更强的 (T1)。以 \(B_{-1}=1\) 开始，\(B_j=\max_{k\le j}B_{k-1} b_{kj}\)。这是对所有连续分段的精确最优，不需要线性求解器。有测量输入时必须在同一联合误差事件内再作选择。对确定矩阵还可直接计算已知层的真实迹比。

若得到 \(b=B_J>0\)，则对普通全迹
\[
 K\le\frac{K_{\rm comp}}{b},\quad
 K_{\rm comp}=\frac{\operatorname{Tr} C_0}{\|C_0\|},\qquad
 p\ge b^2\frac{\operatorname{Tr}C_0^2}{(\operatorname{Tr}C_0)^2}.
\]
因此沿第 89 轮的指定表，\(K_{\rm comp}/b=O(m)\) 是可交付的充分输入。若能直接给原热圆投影质量 \(S\) 和秩 \(r\)，还应与平凡的 \(K\le r/S\) 取小。\(r\) 很大时，压缩有效秩和相邻两次插入才可能省下代价。本页没有假设 \(K\) 有界或用已知隙选择投影。

## 4. 精确检验

见 [Q8](Q8.md) 的真有限群与 [quaternion.py](quaternion.py)。低秩只使用短时间正向传播后的固定群函数。它们验证了 (T1) 与多层组合。不可直接将有限群结果搬给一般紧连通单群。

## 5. 有误差时直接送入主控的量

[gate.py](gate.py) 接受同一联合事件下的一行或多行确定包围。对当前层
\[
 a\le S\le b,\quad T\ge t,\quad S-T\le d .
\]
其中 \(0\le a\le b\le1,\ 0\le t\le b,\ 0\le d\le1\)。设 \(l=\max(a,t)\)。在 \(l\le u\le b\) 上，(T1) 所能保证的最小比例为
\[
 \min_u \max\{ u^n,\ t^{n-1}/u^{n-2},\
                      u[1-d/u]_+^{n-1}\}.
\]
第一和第三项非减，第二项非增。故取
\(u_*=\max(l,\min(b,\sqrt{t},t+d))\)
即可。零点按极限，\(n=1\) 只收一次插入。这个联合读法允许直接提交 **\(S-T\)** 的上端，避免将两个接近一的读数分别作差。在 \(u_*=\sqrt t\) 的内部情形结果为 \(t^{n/2}\)。所有幂用整数定点快速平方，步数只按 \(\log n\) 增长。无论精度够不够，输出只向安全方向取整。若正下端被舍成零，结果是未能认证。

`python3 -B gate.py example.json` 为**人造验算**。从粗到细每层必须使用该层压缩前的真分母。`Smin,Smax,Tmin,Dmax` 分别对应上文的 \(a,b,t,d\)。输入有理数一律写成整数或带引号的分数。输出中 `e15` 表示整数乘 \(10^{-15}\)。`linear89_numerical_test` 只检[第 89 轮显式 (1)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b28a1ef956a6e784145f0cd4689b4fbb8700b548/research/physical-elimination89-2026-12-13/math_tools/handoffs/2026-12-13/physical-seed89/LINEAR.md) 的数值不等式 \(m\ge2^{22}K\)。程序无法证明用户送来的是相应真实物理表。若 \(m\) 达标，仍须以该轮原假设得到逐相 \(\Delta\ge3/(2^{19}s)\)。

例如单层 \(n=10^6,\ S=4/5,\ S-T\le1/(20n)\)，可保留 \(>.75153049\)。只用 \(S^n\) 时下端靠近零。这一对照只示范计费的量级。输出不要求已有任一物理质量假设。
