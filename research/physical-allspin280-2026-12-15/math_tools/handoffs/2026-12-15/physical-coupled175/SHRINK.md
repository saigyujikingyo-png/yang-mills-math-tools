# 空间频率可随损失缩小

JX122–131。取 [JX30](LIFT.md) 的真实次数 \(m=m_A\) 和 \(v=m\)。使用实际短时作用差 [JX21](WORK.md)，\(a=L^{-2}\)。本节给出两个补充。一是允许把低动量的半径逐格缩小到由损失决定的量级。二是把 [JX120](TRIALS.md) 的剩余空间项也写成有限个原律随机续段的**事件频率**。

## 1　定量选取低动量半径

按 JX30、105、120 的首行分别取
\[
 J=1+\mathcal I_A,\quad 1+\bar{\mathcal I}_A,\quad
                   \text{或}\quad 1+\mathcal R_{A,B},\qquad
 \ell=1-\Gamma_m+C_1 e^{-c_1 V},\qquad
 S=[S_D-C_2/\sqrt X]_+ .
 \tag{JX122}
\]
\(P=1\) 可在 \(S\) 中改扣 \(C_2/X\)。对各选法有充分小的固定常数 \(c_2>0\)，在所有 \(0<\epsilon\le1\) 同时满足
\[
        \frac{c_2 S^2}{\ell}
          \le (1+\epsilon^{-2})J+\mathcal P_{A,\epsilon}.
 \tag{JX123}
\]
因此若 \(S>0,\ 4J\ell\le c_2 S^2\)，取
\[
 \boxed{\quad \epsilon_L^2=\frac{4J\ell}{c_2 S^2},
         \qquad
           \mathcal P_{A,\epsilon_L}
                     \ge\frac{c_2 S^2}{2\ell} .\quad}
 \tag{JX124}
\]
这是代入 JX123 并用 \(1+\epsilon^{-2}\le 2\epsilon^{-2}\)。若 \(\epsilon_L<2\sin(4\pi/L)\) 则整个频带为空，故此时假设不可能成立。沿端点前提 JX61，若 \(1-\Gamma_m\to0\)，而 \(J=O(1)\)，则原路径读数至少有 \(c/\ell\) 的逆频平方费用落在 \(0<\sqrt{\omega_\theta}\le C\sqrt\ell\) 内。更一般地只需 \(J\ell\to0\) 就得到半径趋零的结论。取半径以后没有更改试验的导数要求或任何上游常数。

另用 [JX65–66](FREQUENCIES.md)，若 \(q_*=2\sin(4\pi/L)\le\epsilon_L\)，必有某 \(q\in[q_*,\epsilon_L]\) 满足
\[
          \frac{F(q)}{q^2}
             \ge \frac{c_2 S^2}{2\ell(1+2\log(\epsilon_L/q_*))}.
 \tag{JX125}
\]
这是因为积分下端可从 \(q_*\) 开始，每段 \(F(q)\) 恒定，最大的比值在某个格频率达到。这里 \(q\) 是未缩放粗格频率，不能读作物理粒子质量。

## 2　实路径空间表的有限补读

[JX91](SCALAR.md) 给一只随机胞向量 \(Z_l^*\)。它在给定中间场 \(U\) 后由随机时刻、独立的两边扩散及一只新短段产生。按 JX91 置
\[
 W_l^*=K_*\Pi_\epsilon Z_l^*,\qquad
 E[W_l^*\mid U]=K_*\Pi_\epsilon C_l^a(U),\qquad
                  |W_l^*|^2\le C_P m\beta^4 L^{10}.
 \tag{JX126}
\]
为核对最后的逐次上端，每胞改变的面数有固定上界，故 \(|\Delta|\le C\beta\sqrt M\)。固定多项式 [JC17](../physical-current174/FILTER.md) 给全场 \(|z|\le C_P\beta\sqrt M\)，JX24 之前的逐场估计给 \(|d|\le C_P\beta\)。所以 \(|T^U|\le C_P\beta^2\sqrt M\)。又 \(\|K_*\Pi_\epsilon\|\le C L\)，\(|I|/(2a\sqrt m)\le\sqrt m L^2/2\)，即 JX126。该界不用场的典型性。

给定 \(U\in\Omega\)，对每个 \(l\) 条件独立地补读
\[
 k_l=\left\lceil m\beta^4 L^{10}
                        e^{(A+1)(r-l)^2}\right\rceil
 \tag{JX127}
\]
次，在同一 \(l\) 内取平均 \(\overline W_l\)。令 \(U\notin\Omega\) 时下式直接为零。定义
\[
 Z_\epsilon=\mathbf1_\Omega\sum_l e^{A(r-l)^2}|\overline W_l|^2,\qquad
          \mathcal P_{A,\epsilon}\le E Z_\epsilon
                                 \le \mathcal P_{A,\epsilon}+C_P .
 \tag{JX128}
\]
逐窗给定 \(U\) 后样本均值的二矩为真均值模方加单次方差除以 \(k_l\)。JX126 和 \(\sum_l e^{-(r-l)^2}\le C\) 即得。不同窗也可共用前若干次真实路径。JX127 是不需要条件回归的理论上端，可能多到无法实际抽完。

JX5 和 JX126 给 \(Z_\epsilon\le e^{C_P V+o(V)}\) 一致于 \(\epsilon\)。对充分晚的格可简单取 \(J_*=V^2\) 作二进指数上端，无需知道 \(C_P\)。令
\[
 D_\epsilon=\sum_{j=0}^{J_*} 2^j\Pr\{Z_\epsilon\ge 2^j\}.
 \qquad
       \mathcal P_{A,\epsilon}\le1+D_\epsilon,\qquad
       D_\epsilon\le2\mathcal P_{A,\epsilon}+C_P .
 \tag{JX129}
\]
对单个 \(z<2^{J_*}\)，有 \(z\le1+\sum_j2^j\mathbf1_{\{z\ge2^j\}}\le1+2z\)。代入即得。空间项无需假定条件协方差估计无误差。

## 3　同一原式的两张事件频率表

将 JX120 的空间项改用 JX129，
\[
 \boxed{\quad
 1-\Gamma_{m_A}\ \ge\
 \frac{c [S_D-C/\sqrt X]_+^2}
 {(1+\epsilon^{-2})(1+\sum_{n=n_0}^{n_*}e^{An}p_n(m_A))
         +\sum_{j=0}^{V^2}2^j\Pr\{Z_\epsilon\ge2^j\}}
                  -C e^{-cV}.
 \quad}
 \tag{JX130}
\]
除两端同窗真失配外，两张表分别读远处往返的末号预测和空间上有方向的作用差。各项都是原单份随机扩散及其有限条真实续段的事件概率。对 \(P=1\)，作用以外只需真号，逐胞作用差按原面的混合场求值。式中所有实际核步骤仍是 (29)。

沿 JX61 的端点前提，若 \(\ell\to0\) 且第一张表有界，则存在 \(\epsilon_L\le C\sqrt\ell\) 及 \(j_L\to\infty\)，对每个预定 \(\delta>0\) 可选得
\[
      2^{j_L}(1+j_L)^{1+\delta}
                   \Pr\{Z_{\epsilon_L}\ge2^{j_L}\}\ge c_\delta/\ell .
 \tag{JX131}
\]
由 JX124、129 有 \(D_{\epsilon_L}\ge c/\ell\)，取左边最大一档再用 \(\sum(1+j)^{-1-\delta}<\infty\)。每个固定档的表达式有固定上端，故 \(j_L\to\infty\)。若还要排除仅由补读误差造成的某个孤立大档，可在最大化以前先只留 \(\Pr\{Z_{\epsilon_L}\ge2^j\}\) 中同时满足真均值平方和至少 \(2^{j-2}\) 的部分。其余部分按三角不等式蕴含带权误差平方和至少 \(2^{j-2}\)，总二进和由 JX128 的方差计算至多 \(C_P\)。因此 JX131 同样成立。这一筛选只用于证明，测量 JX130 本身不用真均值。
