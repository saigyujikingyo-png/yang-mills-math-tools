# 费用必须跟着发生改号的段走

2026-12-17，TD102–111。沿 [TD85–101](LINES.md)。本页即使只假设 \(\mathcal L_m\to0\)，也能在同一条线、同一段上定位剩余障碍。最后再用 [PC61](../physical-count175/WALK.md) 的真组几何，把它定位到大量互不共号的去向。

## 1　可缩小的空间频带

给 \(0<r\le1\)，用固定足够小的 \(a_0>0\)，在**单份**上读
\[
 \begin{split}
 Z_r(X)&=e^{a_0 d(X)^2}
       \sum_{0<\omega_\theta\le r}
              \omega_\theta^{-1}|\widehat{a(W)}(\theta,X)|^2,\\
 C_r(I)&= |I|\int_I Z_r(X_v)\,dv .
 \end{split}\tag{TD102}
\]
\(d=\delta R\) 用 TD60，\(W\) 用当前线的符号。这个权只需一份原场的两根时间边公式，不含另一条线或任何多步转移概率。取 \(H_0'>0\) 为数值阈值。对 \(0<u\le1\)，有
\[
 \boxed{\begin{split}
 &E_\gamma\left|\bigcup_{\substack{I:\ B_I\ge\tau,\ R_a(I)\le K\\
                          |I|\le u,\ C_r(I)\le H_0'}} I\right|
 \le C_{a,K}\tau^{-1/2}
 \left[\mathcal L_m\{1+ H_0'+u^2/r\}+X^{-1}\right]^{1/4},\\
 &E_\gamma\left|\bigcup_{\substack{I:\ B_I\ge\tau,\ R_a(I)\le K\\ |I|\le u}} I\right|
 \le C_{a,K}\tau^{-1/2}
 \left[\mathcal L_m\{1+u^2 G_h\}+X^{-1}\right]^{1/4}.
 \end{split}}\tag{TD103}
\]
两式对随格变化的 \(r,u,H_0'\) 同时有效。仍可换成振幅分母。

**证明。** 用 TD96 的标记，保留输入强度。定义
\[
 b_*(X)=\int_0^1 s_I {\bf1}_{v\in I}\, j_v^{-1}\,dv,
 \quad \sum_l|\eta_{1,l}|\le C b_*(X_1)a_2(X_2),\quad
 \sum_l|\eta_{2,l}|\le C b_*(X_2)a_1(X_1).
 \tag{TD104}
\]
每次先按当前场逆流再看所选区间。两因子分离来自放掉 \(D_I\le D_J\) 的指示，第二项先用该条件换分母。两侧分别用自己的符号和选择。对任意单份非负场函数 \(\Psi\)，平稳起点换元及 Jensen 给
\[
 E b_*^2\Psi\le C E\sum_I s_I^2\int_I\Psi(X_v)\,dv,
                  \qquad b_*\le C u .
 \tag{TD105}
\]
在 TD75–83 中，除去 \(\mathscr G(W)\) 项的所有费用已有固定常数上端，不用 \(G_h\)。余下的项对每侧只需
\[
 C E b_*^2 e^{a_0 d^2}\mathscr G(W).
 \tag{TD106}
\]
因为另一份用 TD98。\(a_0\) 取 TD75 的 \(C'\varepsilon\) 或稍大且仍在允许范围。把高于 \(r\) 的项用 \(u^2/r\) 支付，所需 \(E e^{a_0 d^2}|a(W)|^2\le C\) 由 TD78 和 ZR39、40 的加权版。低频项由 TD105 至多
\(C E\sum_I s_I C_r(I)\le C H_0'\)。若不截频，则直接用 TD75 末行及 \(u^2\)，对符号取平均得到 \(C u^2(1+G_h)\)。指数小的截断仍可用 TD83 的原全表上端支付。把所得费用代入 TD99。可测选择用有理端点逼近，容许将 \(u,H_0'\) 放大二倍，TD102 对端点连续。这就证明 TD103。

**两个后果。** 若 \(\mathcal L_m\to0\)，取 \(u=\min(1,\beta^{3/4}/L)\)，由 TD21 第二式给出
\[
 E_\gamma\left|\bigcup_{\substack{B_I\ge\tau,\ R_a(I)\le K\\
                       |I|\le \beta^{3/4}/L}} I\right|\to0 .
 \tag{TD107}
\]
不需要 \((1+L^2\beta^{-3/2})\mathcal L_m\to0\)。更一般地，若同一批改号段已有固定总长度下端，可令
\(r=C_1\mathcal L_m,\ H_0'=c_1/\mathcal L_m,\ u=1\)，先取 \(C_1\) 足够大再取 \(c_1\) 足够小。沿亏损趋零支，有固定正量的段必须满足
\[
 |I|\int_I e^{a_0 d^2(X_v)}
  \sum_{0<\omega_\theta\le C_1\mathcal L_m}
      \frac{|\widehat{a(W)}(\theta,X_v)|^2}{\omega_\theta}\,dv
                  \ge c_1/\mathcal L_m .
 \tag{TD108}
\]
这里正量指并集的期望长度。若 \(\mathcal L_m=0\) 则直接在 TD103 第二行取 \(u=1\)。不能从另一些无改号的线上低频很大来满足 TD108。

## 2　同一批线上的有限去向

本节另外取 \(m=m_A\le C_0 v_0,\ R_c=O(1)\)。对固定符号的 TD85 线，任意连续型域函数 \(F\) 有
\[
 E\sup_{0\le v\le1}|F(X_v)|^2
 \le E F^2+C\sqrt m\, E |F|\,|W|\,|DF|.
 \tag{TD109}
\]
直接积分 \(F^2\) 的导数，再按 \(j_v\) 的上端换元。固定有限格可用均匀及一阶平方型同时逼近。对一批 \(F_i\)，第二项之和至多
\[
 C\sqrt{m\sum_i E|D F_i|^2}\cdot
                (E |W|^2\sum_i |F_i|^2)^{1/2}.
 \tag{TD110}
\]
\(\|W\|\le1\)。在 TD33 的 \(F_*\)、全体 \(F_j\)、TD35 的弃边 \(L_{jk}\) 上，逐场平方和均有固定上端，因为每组至多投给一个号。故全程失去确认的概率至多 \(C_{C_0}\zeta^{1/4}+o(1)\)，见过的号数期望有界，触及弃边的概率至多 \(C_{C_0}\xi^{1/4}+o(1)\)。现在 \(F_j(X_v)\) 连续，和 PC61 一样用过半开集覆盖。接回初号及一个独立均匀时刻的真号时用 TD33 和 \(j_v\)。因此 TD42 的有界去向关系以任意固定精度用于这两端。这里存在线路依赖符号，全部常数和预先选取的图都与符号无关。

假设 \(\mathcal L_m\to0\)。任给固定 \(a,K\)。有常数 \(c_1,c_2,c_3,\tau>0,\ C_1<\infty\)，在充分晚层上至少有 \(c_2 M\) 条两两不共号的有向边 \(j\to k\)，均满足
\[
 \begin{split}
 &\Pr_{\gamma,v}\{ A(X_0)=j,\ A(X_v)=k,\ \sigma_j\ne\sigma_k,\
 B_{[0,1]}\ge\tau,\\
 &\hspace{32mm}
 R_a([0,1])>K\quad\text{或在整线上成立 TD108}\}
                      \ \ge c_3/M .
 \end{split}\tag{TD111}
\]
末行的“或”仅连接该行两个条件。这里 \(v\) 独立均匀。TD89 先给 \(B_{[0,1]}\ge\tau\) 的正概率，TD103 在整线上按上段选常数，可使两个条件同时失败的概率任意小。若 \(\mathcal L_m=0\) 只取第一条件。对这些剩余线，均匀时刻与初符号不同的条件概率至少 \(\tau/4\)，由 \(B=4p(1-p)\) 直接得到。再用 TD110 的有界去向覆盖，至少保留固定质量。每边至多 \(p_j\le C/M\)，总边数不超过 \(C M\)，去掉质量小于 \(c_3/M\) 的边后仍有线性多条。关系度数有界，贪心取不交边即可。

TD111 读的是符号产生的流线。TD54 读的是保和核的真实转移。两类均受同一物理组图的约束，不能把两张表的边逐条认同，更不能把 TD111 当成真实核在相应边上的正流。
