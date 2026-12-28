# 条件作用增量需要相互抵消

2026-12-17，TD156–166。沿 [TD131](MATCH.md) 和 [TD147](ROUTES.md)，仍取 \(m=m_A\le C_0v_0,\ R_c=O(1)\)。本页不使用号内的平衡作用集中。它只读真实单份扩散在给定首末硬号后的条件分布。即使出发与到达各自有很宽的多峰，此条件律仍可能很窄。

## 1　有限个非零量级

记 \(\mathbf a=(j,l;k,r)\)，令 \(W_{\mathbf a}=w_{jk}w_{lr}\)，\(\pi_{\mathbf a}\) 用 TD131。对每个 \(w_{jk}>0\) 取测度
\[
    D_{jk}=\operatorname{Law}\big(Y(U_m)-Y(U_0)
                 \mid A(U_0)=j,\ A(U_m)=k\big) .
 \tag{TD156}
\]
零质量时任取，最后总乘 \(W_{\mathbf a}\)。对固定整数 \(q\ge1\) 和 \(C\ge1\)，定义
\[
 \begin{split}
 d_{q,C}(\mathbf a)=
   \inf_{s_1,\ldots,s_q>0}
        (D_{jk}*D_{lr})
         \{z: |z|\notin\bigcup_{i=1}^{q}[s_i,Cs_i]\}.
 \end{split}\tag{TD157}
\]
正尺度可依赖整条号路线，允许跨越任意多个量级。注意是两个**转移**的条件增量相加，起点和终点的总作用不能各自独立抽取。

对任意 \(\epsilon>0\)，充分晚时有有限 \(B_{\epsilon,q,C}\) 使
\[
 \boxed{\qquad
 \sum_{\mathbf a}
       [\,\pi_{\mathbf a}-B_{\epsilon,q,C} W_{\mathbf a}
                                     d_{q,C}(\mathbf a)\,]_+
                   \le\epsilon .
 \qquad}\tag{TD158}
\]
证明先固定每行任意一组尺度。令 \(p=\lceil C\rceil+2\)，对总作用 \(S_+\) 使用 \(p^q\) 色
\[
 \big(\lfloor S_+/s_i\rfloor\bmod p\big)_{i=1}^q .\tag{TD159}
\]
两个数若同色，在每只尺度上的差绝对值或小于 \(s_i\)，或大于 \((p-1)s_i\)，从而不在任一所列闭区间。真实核逐对保和，故首末必同色。每个颜色只要求起末各自落在对应集合，是 TD147 允许的矩形。用 \(\epsilon/p^q\) 的误差后对颜色相加，参考质量至多为 TD157 中所列概率乘 \(W_{\mathbf a}\)，因为在参考律上给定两份各自的首末号后两份仍独立。最后对各行分别逼近下确界即得 TD158。若用多个固定时刻，给每一段各一组颜色，各端时刻同时读入相邻段的颜色即可，参考概率必须保留同一单份路径的联合条件律。

由 TD158 和 TD2 的楔积上端，若对某组固定 \(q,C\) 有
\[
       \sum_{(j,l)\ne(k,r)}
          w_{jk}w_{lr}\,d_{q,C}(j,l;k,r)\longrightarrow0,
 \qquad\text{则}\qquad
                      \mathcal L_m\longrightarrow0 .
 \tag{TD160}
\]
反之，若 \(\mathcal L_m\ge\delta>0\)，则 TD144 上的至少
\(\kappa M^2\) 个真实异号对转移还可要求
\[
                        d_{q,C}(\mathbf a)\ge \kappa .
                        \tag{TD161}
\]
固定任意 \(q,C\) 再取常数 \(\kappa>0\)。证明先用 TD158 舍去 \(d_{q,C}<\kappa\) 的部分，至多损失 \(\epsilon+B_{\epsilon,q,C}\kappa\)，再用 TD144。TD161 只要求在有限组非零量级之外仍有质量。此质量可在零附近，也可散在越来越多的量级。不能把它一概算作零点附近的质量。

## 2　号内平衡很宽仍可作的配平检验

任取量 \(a_{jk}\in\mathbb R\) 和共同半宽 \(b>0\)，都可随层变。假设
\[
       \sum_{j,k}w_{jk}D_{jk}\{|z-a_{jk}|>b\}=o(1).
       \tag{TD162}
\]
可以取 \(a_{jj}=0\)，对反向用 \(-a_{jk}\)，如原条件允许。不需要中心是某个单号势的差。若 \(|a_{jk}+a_{lr}|>4b\)，参考律上除去两份偏窗事件，增量和的绝对值落在
\([|a_{jk}+a_{lr}|/2,3|a_{jk}+a_{lr}|/2]\)。故 TD158 取 \(q=1,C=3\) 给
\[
      \sum_{|a_{jk}+a_{lr}|>4b}\pi_{jl;kr}=o(1).
      \tag{TD163}
\]
若每一条单份转移仅集中于至多 \(q_0\) 个中心窗的并，且 TD162 的误差仍渐消，把上式改为所有中心两两和的绝对值均大于 \(4b\)，同证取 \(q=q_0^2\)。

例如，有向转移量存在有限个非零窄量级，非零中心避免两两抵消，且同号中心为零，则只有零附近转移仍能给固定下降。考虑可逆性时应始终把反向也计入。更具体，若沿子列 \(\mathcal L_m\ge\delta>0\)，则有 \(\eta M\) 条两两不共号的有向改号边、同一个数值 \(d\)，满足
\[
           w_{jk}\ge\eta/M,\qquad |a_{jk}-d|\le4b .
           \tag{TD164}
\]
确实取 TD144 的真转移先满足 TD163，交换两份使第一侧改号，固定另一侧 \(l,r\)，再按 TD56 的有界度数论证。这里的中心由条件增量给出。若 TD162 下宽 \(8b\) 的任一区间只能容纳 \(o(M)\) 条不交改号边，即使 \(\nu_j\) 在所有号上完全相同也有 \(\mathcal L_m\to0\)。

## 3　和正向下端合并

给 \(\eta>0\) 固定。若沿某子列
\[
       Q_y/(m d_*)\ge\eta,\qquad g_h+g_y\le C_\eta
       \tag{TD165}
\]
（见 [TD16、25](ENERGY.md)），则已得 \(\mathcal L_m\ge c_\eta\)。若 [TD103](PORTION.md) 或 [TD120](BANDS.md) 在某个固定阈值给出正量改号段且其右侧的亏损乘子有界，也有相同结论。故在本页的时长和偏移档，任一这些正向情形都强制 TD161 以及 [TD54](BARRIER.md) 的总和重叠。在另有 TD162 时，还强制 TD164。换言之，在给定孤立窄增量表、没有线性多条不交改号边配平的场合，若 \(g_h+g_y\) 有界，必有
\[
       Q_y/(m d_*)\longrightarrow0,\qquad
       E_\gamma[B_{[0,1]}{\bf1}_{R_a([0,1])\le K}]
                         \longrightarrow0 \quad(a,K\text{ 固定}).
       \tag{TD166}
\]
首式用 TD25，第二式用 TD88。这里检验的是同史 Wilson 真号能否同时出现几种现象。没有用附加的独立动力学假设来判定实际原史落在哪一支。
