# 第 328 稿的最低窗复核与可见横行

2026-12-31。依 [Omni](../physical-omni328/Omni.md)、[Difference](../physical-omni328/Difference.md)、[Edge](../physical-omni328/Edge.md) 的原史、峰列、普通长空间、三整数、归一、有限菜单和限序。保持 \(A>1\) 及 \(d_L\le A H\)。写
\[
 H=\log Y,\qquad W=Y\sqrt H,\qquad
 U_L(\delta)=\#\{i\in I_L:d_i-d_L\le\delta\},\qquad
 V_L(\delta)=\#\{k_i:i\in I_L,\ d_i-d_L\le\delta\}.
\]

## 一　原门槛和常数

原 (E8)–(E9) 无须修改。

1. 按 (E11) 先固定 \(\zeta=1/128\)。若 \(r\le1\)，就有 \(|\theta|\le\sqrt2R_0\) 于零点这一支。若只在移位后的点成立，因原点在 \([0,\pi/2]\)，晚层的短移位不能到 \(\pi\) 的邻域。两点间的 \(|r'|\) 至多 \(2(\sqrt2+\zeta)/R_0<4/R_0\)，短移位所付的 \(r\) 误差至多 \(1/32\)。这小于 (E12)、(E13) 各处留下的间距。
2. 准确次数为 \(2(m-1)+l(d-1)\le n/2\)。在 \(|z|\le1/n\) 用 \(l(d/n)^2\le d/(4n)=o(1)\) 得归一积分下端，尾部用 \(8^{-2l}\int|D_m|^4\ll 8^{-2l}/n\)。晚层 \(d\le16\pi/(\zeta R_0)\)，\(l\ge n/(8d)\)，故可取 \(c_2=\zeta\log(8)/(64\pi)\)，独立于 \(C_*\)。固定 \(c_2\sqrt{C_*/2}>A+5\) 后，(E10) 的尾账是 \(O(Y^{-5})\)。
3. 取 \(E>2A+C_*\log3+30\) 及 [Twist (16)](../physical-diaglaw326/Twist.md) 所需的 \(D\)，再取 \(R=D!\)。约分分母 \(d'>D\)，全部换基的最短边至少 \(Ds\)，较长边至少 \(\sqrt Y\)，因此可先指定 \(E\) 后放大 \(D\)。每一项矩乘 \(P_L^{-t}\le Y^{2As}\) 后再合计系数，费用至多 \(O(3^nY^{-(E-2A)s})=O(Y^{-30s})\)。没有把次数误用为 \(n^2\) 或把 \(s\) 作为固定常数。
4. 在 (D3) 下，\(h_0\ge2R\)，\(jh\le Q/16\)，起点数至少为总数四分之一。逐差分取整的损失正好至多 \(2^j\)，故 (D5) 可用。取 \(0<c_3\le1\) 充分小，\(C_D\ge64R(1+\sqrt{C_*})\)，\(C\ge(D^2 C_D)^2\)，便同时满足 \(j=1\) 和最小公倍数门槛。每模至少 \(q-1\) 个不交可用余类。异余类给不同真纵整数，同余类的计重不能直接换成不同整数。
5. 原 (E9) 在 \(1\le v\le H\) 的补段由 Omni (1) 给出。用 Omni (4) 时在 \(A+1\) 取截点，则 \(d\le A H\) 导致 \(d_*\le d+O_A(H/Y)\) 且有限，一时可和保证取到。含该份的横行满足 \(d_L\le d_*\)。插入 \(\delta=H/Y\) 得两阶 \(\sqrt Y\,H\) 与 \(\sqrt Y\)。

## 二　模数较少时的可见条件

保持 Edge 的 \(s=\sqrt{H/\delta},\ Q=Y/(D^2s),\ \mathcal Q=[Q/2,Q]\cap(1+R\mathbb Z)\)，\(0<\delta\le1/H\)。下文仅须有一张可用表含最低根。对 \(L\ne0\) 自动成立。对 \(L=0\)，只须某个最低根标记 \(k_*\) 不被 \(\operatorname{lcm}(\mathcal Q)\) 整除。记 \(M=\#\mathcal Q\)。各素数幂在等差数列内的额外命中次数至多 \(\lfloor(M-1)/p^a\rfloor\)，故
\[
 \log\operatorname{lcm}(\mathcal Q)\ge
 \log\left(\frac{\prod_{q\in\mathcal Q}q}{(M-1)!}\right)
 \ge M\log2\ge \gamma Q,\qquad \gamma=\frac{\log2}{3R}.
\]
最后两步只须 \(Q\ge 12R\)。尤其 \(0<|k_*|<e^{\gamma Q}\) 足够。Edge 用的上端 \(Y^2\) 给原全段，若 \(|k_*|\) 另有较好上端便可同步缩窗。其余的 (7)、(E10)–(E14) 与 \(Q\ge C_DH\) 无关。

### 固定差分阶，保留两个原下端

对每个固定整数 \(j\ge1\)，在上述可见条件下，
\[
 C_{A,j}H^{1+2/j}/Y^2\le\delta\le1/H
 \quad\Longrightarrow\quad
 U_L(\delta)\gg_{A,j}Y\sqrt{H\delta},\qquad
 V_L(\delta)\gg_{A,j}Y\sqrt{\delta/H}.                         \tag{A1}
\]
确实放大 \(C_{A,j}\) 使 \(Q\ge64jR(1+\sqrt{C_*})H^{1/j}\)。若各表 \(N(1/2)<c_3\sqrt{na}\)，则 \(1\le l_b\le\sqrt{C_*}H\)，(D5) 对全部阈值有统一下端 \((64e)^{-j}/8\)。取 \(c_3\) 充分小，照 (E12)–(E14) 积分矛盾。否则照 (E13)–(E14) 传播下端，每张表至少 \(c_{A,j}H\) 份。对任意固定 \(\epsilon>0\) 可取 \(j\ge2/\epsilon\)。在 \(L\ne0\) 的整段，(E9) 同步延至 \(v\le Y^2/(C_{A,j}H^{1+2/j})\)。

### 最小公倍数的增量作平均权

仍在可见条件下，还有
\[
 C_A H(\log H)^2/Y^2\le\delta\le1/H
 \quad\Longrightarrow\quad
 U_L(\delta)\gg_A \frac{Y\sqrt{H\delta}}{\log H},\qquad
 V_L(\delta)\gg_A Y\sqrt{\delta/H}.                             \tag{A2}
\]
下端处有 \(\gg_A H\) 份及 \(\gg_A\log H\) 个不同纵整数。给定 \(B\) 时，\(L=0\) 且有最低根 \(0<|k_*|\le H^B\) 也可用，只须将窗宽常数增加到依赖 \(B\)。

**证明。** 若 \(Q\ge64R(1+\sqrt{C_*})H\) 直接用上一段。余下 \(Q\ll_A H\)，并通过选择 (A2) 常数保证 \(Q\ge C'_A\log H\)。按升序对 \(q\in\mathcal Q\) 设
\[
 b_q=\log\frac{\operatorname{lcm}\{u\in\mathcal Q:u\le q\}}
                    {\operatorname{lcm}\{u\in\mathcal Q:u<q\}},
 \qquad B_*=\sum b_q\ge\gamma Q .
\]
空集的最小公倍数取一。任意子集 \(S\) 有 \(\sum_{q\in S}b_q\le\log\operatorname{lcm}(S)\)，因只沿子集求最小公倍数时每一步的增量只会增大。取任意 \(q_0\in\mathcal Q,\ 1\le l\le\sqrt{C_*}H\) 为整数，置 \(N=q_0l\) 及
\[
 J=\left\lfloor\frac{\gamma Q}{100\log H}\right\rfloor\ge1 .
\]
凡 \(\operatorname{dist}(N/q,\mathbb Z)\le J/Q\) 的模，均整除正整数 \(\prod_{r=-J}^J(N+r)\)。确实 \(J<Q/2\le N\)，且 \(q\le Q\)。这些模的总权至多
\[
 (2J+1)\log(N+J)\le 9J\log H< B_*/2
\]
于晚层一致成立，因 \(N+J\ll_A H^2\)。因此对同一个与 \(l\) 无关的分布有
\[
 \sum_q\frac{b_q}{B_*}\operatorname{dist}(l q_0/q,\mathbb Z)
             \ge \frac{J}{2Q}\gg_A \frac1{\log H}.
\]
将这个分布代入 Edge 第 4 节，反设门槛取 \(c_3\sqrt{na}/\log H\)，(E12)–(E14) 仍给矛盾。每张可用表均有 \(\gg_A H/\log H\) 份，因而同一模可用的不同余类数仍为 \(\gg_A Q\)。这给 (A2)。所有权均来自同一有限模菜单，不需要素数在等差数列中的分布。

## 三　用一时行总权控制重复整数

对所有横行和每个 \(0<\delta\le1/H\) 都有
\[
 V_L(\delta)\gg_A \frac{Y P_L}{G_L(1)} U_L(\delta).              \tag{A3}
\]
事实上 Omni (6) 在 \(s=t=1\) 取 \(q\asymp_A Y\)，可用表的总权至多 \(2G_L(1)/q+O(Y^{-E})\ll_A G_L(1)/Y\)，因为 \(G_L(1)\ge P_L\ge Y^{-A}\)。同一窗中的每份至少 \(P_Le^{-1}\)。对 \(L=0\)，[Full (F1)](../physical-subarc320/Full.md) 保证所有这些根有 \(0<|k|\le Y^2\)。每个这样的 \(k\) 均可在一时菜单中找到不整除它的模，模数允许随 \(k\) 改变。故每个整数的窗内份数至多 \(C_A G_L(1)/(Y P_L)\)，求和即证。

在 (E8) 或 (A1) 的适用处，把 (A3) 与已有下端同时使用得到
\[
 V_L(\delta)\gg_{A,j} Y\sqrt{\delta/H}
              \max\{1,\,YH P_L/G_L(1)\}.                       \tag{A4}
\]
若 \(G_L(1)\le BWP_L\)，特别是 \(d_L\le\log W+O(1)\)，则有 \(V_L(\delta)\gg_{A,j,B}Y\sqrt\delta\)。例如取 \(\delta=1/Y\) 得 \(\gg\sqrt Y\) 个不同整数，取 \(\delta=C H^3/Y^2\) 得 \(\gg H^{3/2}\) 个。这里额外的行条件不可从 \(d_L\le AH\) 单独读出。上述论证没有约束零标记平台内部的分裂，也未证明 Wilson 物理前件。

## 四　较宽的窗可再增加模数

在原 (E8) 的全段，包括 \(L=0\)，记
\[
 u=\sqrt{H\delta},\quad B_L=\frac{G_L(1)}{W P_L},\quad
 x=\frac{G_L(1)}{Y P_L u}=\frac{B_L}{\sqrt\delta}.
\]
则有
\[
 \boxed{\quad V_L(\delta)\gg_A
 \frac{Y\sqrt{H\delta}}
      {\min\{H,\ B_L\sqrt H,\ \log(e+B_L/\sqrt\delta)\}}.\quad}   \tag{A5}
\]
例如 \(B_L\le B\) 且 \(\delta=1/H\) 时有 \(V_L(\delta)\gg_{A,B}Y/\log H\)。这里最后一个分母来自缩小辅助热幂和逐余类的尾估计。

**证明。** 前两个分母由 (E8)、(A3) 给出。由 Omni (1) 在一时知 \(B_L\gg_A1\)，故 \(x\gg_A\sqrt H\)。取大固定常数 \(K_1\)，记 \(J=K_1\log(e+x)\)。若 \(J>H\)，由 (E8) 已得最后一个分母。设 \(J\le H\)，在 Edge 第二节改取
\[
 s=J/u\le H/u,\qquad a=s\delta=Ju/H\le1,\qquad
 n=2\lfloor C_*sH/2\rfloor,\qquad \sqrt{na}\asymp_{C_*}J.
\]
保留原来的 \(C_*,E,D,R\)。\(Q=Y/(D^2s)\) 只会增加，仍可用最小公倍数覆盖和 (D5) 中的 \(j=1\)。因 \(J\to\infty\)，卷积核次数和一阶矩估计不变。为支付新尾，依 Omni (10) 下的一时证明，在本次各模数上另取热时一，最短边至少 \(D\)，误差 \(O(Y^{-E})\)。故
\[
 \sum_{\mathcal E}\xi_i\le P_L^{-1}\sum_{\mathcal E}p_i
 \ll_A \frac{sG_L(1)}{Y P_L}+Y^{A-E}
 =Jx+O(Y^{A-E})
\]
其中末行的等号指右端主表达式。故尾费 \(O_A(e^{-cJ}(1+Jx))=o(1)\)，先取 \(K_1\) 使 \(cK_1>3\) 即可。用 (E12)–(E14) 时只需把尾的 \(O(Y^{-4})\) 换成 \(o(1)\)。一样得每个可用余类至少 \(c_A J\) 份，于是有 \(\gg_A Y/s=Y u/J\) 个不同整数。这给 (A5)。

在 (A1) 的窗内也可用同一证明，须保证新模数菜单仍有可用余类命中最低根。对 \(L\ne0\) 自动，对 \(L=0\) 可用第二节的显式充分条件 \(0<|k_*|<e^{\gamma Q_{\rm old}}\)，因新 \(Q\) 不小于旧值。原菜单中有某一模不整除 \(k_*\)，本身不能保证变更菜单后的可见条件。

## 五　到有界模数的计数

在第二节可见条件下，甚至可将门槛放至 \(\delta\ge C_A H/Y^2\)，代价是小 \(Q\) 处的计重下端改为
\[
 \boxed{\quad
 V_L(\delta)\gg_A Q,\qquad
 U_L(\delta)\gg_A \min\{\exp(c_A Q),\ QH/\log H\},\qquad
 Q=Y\sqrt{\delta/H}/D^2 .\quad}                                 \tag{A6}
\]
对 \(L\ne0\) 自动成立。对 \(L=0\)，此处以及 (A1)、(A2) 只要求某个可用余类在 \(\delta/8\) 内有一份，因这时对于全部 \(b\in[1/8,1/4]\) 仍有 \(l_b\ge1\)。[Transfer (T7)](Transfer.md) 给出这一点的又一个充分条件，即 \(\ell_i=0, d_i\le d_L+\delta/16\) 的根连同 \(k_i=0\) 者合计超过 \(K\) 份。

由 (A2) 仅须处理 \(12R\le Q\le C'_A\log H\)。下端通过放大窗宽常数保证。若各表
\[
 N(1/2)<\frac{c_4}{Q}\min\{H,e^{\gamma Q/2}\},
\]
参考表的整数 \(l_b\) 有 \(1\le q_0 l_b\le e^{\gamma Q/2}\)，取 \(c_4\le1\)。按第二节的 \(b_q/B_*\) 概率，至多一半模数整除 \(q_0l_b\)。其余模数处到整数距离至少 \(1/q\ge1/Q\)。故该距离平均至少 \(1/(2Q)\)，与 (E12)、(E14) 的阈值积分上端 \(O(c_4/Q)+O(Y^{-4})\) 矛盾，先固定 \(c_4\) 充分小。由 (E13)、(E14) 传播，每一张可用表均有正计数，同模合计 \(\gg_A\min\{H,e^{\gamma Q/2}\}\)。因 \(Q\le C'_A\log H\) 即得 (A6)。此论证没有把有限模数的最小公倍数当作随层无界。
