# 分层试量的相位估计与固定两份的比较时间

2026-12-17。TT51–62。沿 [BT1–11](../physical-bath171/PIN.md)，只取一份被测场。\(N=n-1\)，\(B=NV/256\)。对每层 \(j\) 保留原来的 \(s_j=Y-j\sqrt B,\ w_j=\exp[-B\psi(s_j/B)],\ Z_j\mu_j=w_j\rho\)，求和范围及所有固定参数也照 BT1–3。令
\[
 \alpha=1+\psi'(s_j/B),\quad \kappa=B^{-1}\psi''(s_j/B),\quad
 f_j=\alpha f,\quad M_j=\alpha M+\kappa ff^\top,\quad
 H_{1,j}=D_{\mu_j}^*D+M_j+2/\beta .
\]
\(3/4\le\alpha\le5/4,\ 0\le\kappa\le C/B\)，\(\kappa\) 支撑上 \(|f|\le C\sqrt B\)。令 \(h\) 是点规不变的任意有限列，\(\|h\|_\infty\le1\)，
\[
 \begin{gathered}
 H_j=D^*_{\mu_j}D,\qquad
 u=W_j=\sqrt t\,D e^{-H_j}(1+t H_j)^{-1}h,\qquad H=D u,\\
 a_\theta=M_0^{-1/2} f^\top P_\theta u,\qquad
 \mathcal B_t=\sum_j Z_j\langle h,e^{-H_j}R_t(H_j) h\rangle_{\mu_j},
 \qquad \epsilon=e^{-c V/\beta^{25}},\qquad P_*=\mathcal B_t+\epsilon .
 \end{gathered}
\]
本页范数包括 \(\sum_j Z_j E_{\mu_j}\)，相位、\(M_0\)、\(\omega_\theta\) 同 [TT21](PHASE.md)。保留**原力** \(f\) 定义 \(a_\theta\)。对 \(1\le t\le e^{C_0\sqrt\beta L^3}\)，任意固定 \(C_0\)，有
\[
 \boxed{\quad
 X_*=L^2\|a_0\|^2+\mathcal G_{\rm lay},\qquad
 \mathcal G_{\rm lay}=\sum_{\theta\ne0}\omega_\theta^{-1}\|a_\theta\|^2,
 \qquad
 X_*\le C L^2(d_*+t^{-1})P_*,
 \quad d_*=\beta^{-3/2} .
 \quad}                                                         \tag{TT51}
\]
这需要重新处理层力的长程部分。若只要 [TT36](CENTER.md)，无需本页。

## 1　异常截断与近距导数

由 BT5、谱定理、\(M_j\ge-C\) 得
\[
 \|u\|^2+\|H\|^2+t(\|H_{1,j}u\|^2+\|D H_{1,j}u\|^2)
                    \le C\mathcal B_t,\qquad
 \sum_j Z_j\mathfrak h_j(u)\le C\mathcal B_t/t .                 \tag{TT52}
\]
例如 \(\|H_{1,j}^{b/2}u\|^2\) 相对 \(\mathcal B_t\) 的单根系数是 \(x^b e^{-x}/(1+t x)\)，\(b=1,2,3\)。\(\|u\|_\infty\le C\sqrt t\) 逐层同 RT139 的最大原理，因曲率下端一致。对 TT19 的 \(\Xi\)，BT3 给 \(\sum w_j\le C\)。故 \((1-\Xi)u\) 与 \((D\Xi)u\) 的总平方均至多 \(e^{-cV/\beta^{24}}\)。用 \((1-\Xi)^2 u\) 测 \(H_{1,j}u\)，分部后吸收交叉项，得
\[
              \|(1-\Xi)H\|^2\le e^{-c' V/\beta^{24}} .            \tag{TT53}
\]
这些余项可乘任意固定次 \(t,V,\beta\) 后吸收到 \(\epsilon\)。这一步无需对极小 \(Z_j\) 单独作下端。

在 [TT3–8](WINDOW.md) 选两套空间截断都先以同位置的平方和开根作分母归一化。每套 \(\sum_A\xi_A(i)^2=1\)，\(\xi_A^+\) 在原来的一段只需有固定正下端。仍写 \(P_A=\chi_A\xi_A\)，\(P_A^+=\chi_A\xi_A^+\)。好边改成其可能用到的全部邻盒 \(a_A\le a\)，只增加固定倍的坏边。令 \(p=\sum P_A^2\) 或 \(\sum(P_A^+)^2\)，均为对角乘子，\(0\le p\le I\)，好边上等于一。TT19 对新坏边仍成立，\(\Xi\) 支撑上坏边数至多 \(C V/\beta^5\)。因此
\[
       \sqrt\kappa\, |(I-p)f|\le C\beta^{-2}
                          \quad\text{在 }\operatorname{supp}\Xi .
 \tag{TT54}
\]
逐场的全局粗界是常数。TT4 仍用于局部矩阵 \(\alpha M\)，其乘子是同场的实数，保留上下端。这里 \(\alpha\) 直接乘在矩阵势上，局部化时不对它求配置导数。

在 TT5 左边只保留局部矩阵势和粗 Laplace，右边原配对则有完整 \(H_{1,j}\)。把所有 \(A\) 合并后，须减去 \(\kappa\langle f^\top p u,f^\top u\rangle\)。这至多增加 \(C\kappa |(I-p)f|^2|u|^2\)，由完成平方。对 TT7 后的矩阵试验，行槽须减去
\(\kappa\langle f^\top pH p^{1/2},f^\top H p^{1/2}\rangle\)，列槽同理，仍按 TT54、53 处理。因此写 \(l=t^{-1/2}\)，TT6 的右端改为 \(C(l+r^{-2})P_*\)，包含列版本。没有把秩一项逐个盒取绝对值。

微分 \(H_{1,j}\) 时 TT7 的局部三槽项改为
\[
 \alpha Z(u)_{\bullet i}
   +\kappa f_i M u+\kappa(M e_i)(f^\top u)
   +\kappa f(Mu)_i+\kappa' f_i f(f^\top u),\qquad
             |\kappa'|\le C/B^2 .                              \tag{TT55}
\]
\(\kappa'\) 是对 \(Y\) 的导数。曲率余项仍至多 \(C\sqrt{P_*}/\beta\)，按 TT7 的同一球交换，力改为 \(\alpha f\)，对应 SH12 只需 \(\alpha\ge3/4\)。式中除第一、第三项外，按 \(|f|\le C\sqrt B\) 和 \(\|M\|_{\rm op}\le C\)，总二范至多 \(C\sqrt{P_*/B}\)。第三项虽是局部矩阵，但其系数读全场，用 \(|M|_{\rm HS}\le C\sqrt V\)，二范至多 \(C\|a_0\|/N\)。因此在 TT8 的配对里，所有近距源项共付
\(C(\beta^{-1/2}\sqrt{P_*}+\|a_0\|/N)\sqrt{\mathcal E}\)。
记 \(Y_*=\|a_0\|\)。其余项按 TT6–8 的逐项计算，得
\[
 \begin{split}
 \mathcal E&\le C[(\beta^{-1}+r^{-2}(l+r^{-2})
             +l\sqrt{l+r^{-2}})P_*+Y_*^2/N^2],\\
 \beta^{-1/2}\mathcal E&\le C[(d_*+t^{-1})P_*
                               +\beta^{-1/2}Y_*^2/N^2].
 \end{split}                                                     \tag{TT56}
\]
第二行用 \(r\asymp\beta^{1/4}\)、\(0<l\le1\)，例如 \(\beta^{-3/4}l\le(d_*+l^2)/2\)，\(\beta^{-1/2}l^{3/2}\le C(\beta^{-2}+l^2)\)。归一化后 TT8 对双好边求和不变，因为每个好指标的截断平方和为一。

## 2　先平均相位，再锚定导数

[WF24](../physical-forms162/README.md) 的单一最小频率不能直接沿用。取细格相位 \(P'_\nu\)（按正边起点），\(s=\lfloor\sqrt L\rfloor\)。有
\[
 \|{\bf1}_{d(i,i')\ge s}H_{ii'}\|^2
                \le C(t^{-1}+L^{-1}+\beta/L^2)\mathcal B_t .     \tag{TT57}
\]
证明在 WF23 的两个等式上把势换成 \(M_j\)。外微分仍是相位差乘 \(H\)。只要求 \(u\) 本身为精确梯度，调相后不投回梯度空间。局部势的变动至多 \(C|\nu|^2\|u\|^2\)，秩一项的变动上端用
\(C B^{-1}\|f^\top P'_\nu u\|^2\) 及负频版本，舍去未调相的非正项。在四轴整数频率绝对值都至多 \(q=\lceil 4L/s\rceil\) 的盒内平均。若有一个最短坐标差 \(d\ge s\)，其平均相位模至多
\(1/[(2q+1)|\sin(\pi d/L)|]\le L/[2(2q+1)d]\)，故差平方平均有固定下端。对秩一项先按全部频率 Parseval，和至多 \(C V\beta\|u\|^2\)，再除 \(B(2q+1)^4\)，至多 \(C\beta L^{-2}\mathcal B_t\)。用 TT52 即得 TT57。

回到粗格 \(P_\theta\)，令 \(w^*_0=L^2,\ w^*_\theta=\omega_\theta^{-1}\) 于非零频。对
\(z=f,b\)，将 \(H\) 分 TT57 的远近两块。近块按 RT141 和零频锚点，用 \(s^2\le L\) 与逐行 \(|z_i|\le C\beta\)，远块按 TT25 用 \(\Xi z\) 的大盒均方常数和 TT57，余下用 TT53。得到
\[
 M_0^{-1}\sum_\theta w^*_\theta \|H^\top P_\theta z\|^2
     +\sum_\theta w^*_\theta\|D(\Xi\overline{a_\theta})\|^2
             \le C(\beta^2 L+L^2/t)P_* .                        \tag{TT58}
\]
后一项用 \(D f=M\) 的固定算子上端，\(D\Xi\) 用 TT53 前的尾估计。对任意上述和的子集，特别零频一项，也可用这个非负上界。

## 3　秩一项在零频有符号

在 [TT11](ROTATE.md) 取 \(H_{1,j}\)，并用 \(\mu_j\) 作每次分部。左端变为 \(2\langle \phi,\alpha f^\top P u\rangle\)。右端最后一行的两个局部配对各多乘 \(\alpha\)，另添
\[
                     -\langle \phi,\kappa(f^\top u)(f^\top P b)\rangle .
 \tag{TT59}
\]
其余各项不变。具体地，\(\operatorname{tr}D\) 的分部给 \(\alpha f\)，而 TT12 左边原本就带 \(\alpha C f\)，恰好是新律的分部力。因此不会再添一份 \(D\alpha\)，\(\gamma\) 由 \(HG\) 给出也不乘 \(\alpha\)。

取 \(\phi=\Xi\overline{a_\theta}\)，酉归一方式同 TT26。先只取零频乘 \(L^2\)。TT59 非正，因为 \(f^\top b=f^\top R f\ge0\)。左端下界为 \((3/2)L^2 Y_*^2-O(\epsilon)\)。写 \(P_0^*=(d_*+t^{-1})P_*\)，TT58 给所有 \(D\phi\) 配对至多 \(C L^2 P_0^*\)，包括 \(C^\top P u\) 的项。其余局部项按 TT25、TT16–19 处理。双好 \(H\) 项由 TT8、17 及 \(\sum_s s e^{-cs/\beta^{1/4}}\le C\beta^{1/4}\)，平方费用至多 \(C L^2\beta^{-1/2}\mathcal E\)。故
\[
 L^2 Y_*^2\le C L^2 P_0^*
    +C L^2 Y_*\left(\sqrt{P_0^*}+\beta^{-1/4}Y_*/N\right),
 \qquad Y_*^2\le C' P_0^*.                                      \tag{TT60}
\]
最后只吸收趋零系数，对 \(N=1\) 亦可行。此步在取和前先单独保留了零频。

非零频 TT59 可用 TT60。令 \(z_x=\sum_{i:x(i)=x} f_i b_i\)。TT25 对 \(\Xi f\) 与 \(b\) 用大盒均方，逐场有
\(\Xi^2\sum_\theta w^*_\theta|\widehat z(\theta)|^2\le C L^2 V\)。
因此秩一项经酉归一后的平方费用至多
\(C L^2 V M_0 Y_*^2/B^2\le C L^2 P_0^*\)。
TT11 末行的相位差仍按 RT144 处理，\(\alpha\) 为同场标量。照 TT60 改用全部频率，得
\(X_*\le C L^2 P_0^*+ C\sqrt{X_*}L\sqrt{P_0^*}\)，即 TT51。

## 4　真实时间

对 \(v=h(U_1)\)，或 \(h\) 只读空间边时 \(v=Jh\)，原匹配核有
\[
 \boxed{\quad
 \mathcal D_k(v)\ge
   \frac{c\mathcal B_t}
   {1+k^{-1}\{t+(L^2/N)(1+t d_*)\}}-C\epsilon,
                         \quad k\ge1.\quad}                      \tag{TT61}
\]
在 BT8–11 用上面同一个 \(t\)，在 RT3 用实际整数 \(k\)，按 RT109 保留空间量。得到
\[
 \mathcal B_t\le C\sqrt{\mathcal D_k(v)}
        \sqrt{\mathcal B_t+(t/k)(\mathcal B_t+\mathcal G_{\rm lay}/N)
                  +(1+t)e^{-cB}}+C(1+\sqrt t)e^{-cB}.
\]
用 TT51，若 \(\mathcal B_t\le C\epsilon\) 则平凡，否则除去平方根即为 TT61。全程权仅在对偶试验出现。

固定两份的一个时间反向由 [RT104–107](../physical-return171/PATH.md) 给出。取 \(t=m_A\)，任意固定 \(R\)，则
\[
 \boxed{\quad k\ge m_A(1+L^2\beta^{-3/2})\quad\Longrightarrow\quad
 1-\Gamma_k\ge c_R\eta_{m_A,1}(R)-O_R(1/X)-C\epsilon .
 \quad}                                                         \tag{TT62}
\]
这里 \(m_A\gg L^2\)。左侧若趋零，给定原扩散首末改号，则整段 \(\sup_{s\le m_A}|Y_s-Y_0|/\sqrt V\) 必须依概率趋向无穷。因为 \(p(m_A)\ge1/4\)。这个结论在所列稍长的时间不再需要假定 \(\mathcal G_{\rm lay}\) 有界，但还需要改号路径的带内质量才能反推出一个固定正量。在 \(k=m_A\) 或 \(N=1\) 时不要忽略 TT61 的分母。

## 5　无层权的一般时长与原试量的相对界

同一计算仅取一个中心，令 \(w=1,\alpha=1,\kappa=0\)，即可回到原律。TT52–53、57–58、60 成立，秩一项全部为零。故在 \(1\le m\le e^{C_0\sqrt\beta L^3}\)，对点规不变的 \(h\)，
\[
  L^2\|a_0(W_m)\|^2+\mathcal G_0(W_m)
       \le C L^2(d_*+m^{-1})(Q_m+\epsilon).                      \tag{TT69}
\]
\(Q_m\) 用 TT31 的定义。相对 TT21，这里多保留小读数和 \(m<L^2\) 的信息。对 \(h(U_1)\) 或空间读数的 \(Jh\)，在 TT31 的证明取 \(s=0\)，保留 \(m\|\delta W_m\|^2+\mathcal N_0(W_m)\le C Q_m\)，得
\[
 \boxed{\quad
 \mathcal D_k(v)\ge
 \frac{c Q_m}
 {1+m d_*/N + k^{-1}[m+(L^2/N)(1+m d_*)]}-C\epsilon .
 \quad}                                                         \tag{TT70}
\]
与 TT61 不同，原律零动量在分母中额外付 \(m d_*/N\)。例如固定两份，\(m\le C_1\beta^{3/2}\)，\(k\ge m+L^2\)，则
\[
 \mathcal D_k(v)\ge c_{C_1}\,[p_h(m)-p_h(1)]-C\epsilon .          \tag{TT71}
\]
若读数还全平移不变，按 TT49 前的 DK34 可吸收首步项。原真号 \(m_A\gg L^2\)，并不处于这段较短的单份时间。式中 \(p_h(m)=\langle h,(1-e^{-mH_0})h\rangle\)，只比较同一组实列。
