# 从任意增长的绝对费用取一个局部读数

以下只在 [BRIDGE](../physical-roofaudit100/BRIDGE.md) 的同一张第二层 Wilson 实表上工作。保留原全群、Gauss、中心、整动量、正整数重数和统一的全无限体积减法。每个有限形状表、缝和时长在上游给定的先后次序下提取。移动尺度、次数、窗和历史上确界一律在取完实表后使用。

## 1　结论和局部半径

记 \(u_n=2^nu_0,\ S_*=(4,8,32),\ V_S=s_1s_2s_3\)，
\[
 \begin{split}
 a_n(S)&=u_n^4 V_S P(\infty,u_n S),\qquad b_n=a_n(1,1,1),\\
 Z_n(t;S)&=\sum_i e^{t\lambda_{ni}},\quad
 \lambda_{ni}=a_n(S)-w_{ni}(S),\qquad
 w_{ni}(S)=u_n E_i(u_nS)\ge0,\quad K_n(t;S)=e^{-ta_n(S)}Z_n(t;S),\\
 W_n(S)&=\min_{\mathbf m_i\notin(2\mathbb Z)^3} w_{ni}(S),\qquad
 W_n=W_n(1,1,1).
 \end{split}
\]
无奇标记取无穷。省略空间的 \(K_n(t)\) 在 \(S_*\) 读取。令
\[
 \begin{split}
 J_n&=\tfrac12\log[K_n(1)K_n(32)]-\log K_n(33/2),
 &X_n&=K_n(1)^2/K_n(2),\\
 d_n&=\log[K_n(1)/K_n(32)], & U_n&=1+X_n J_n .
 \end{split}
\]
本页只要求
\[
 d_n=O(1),\qquad b_n=O(1),\qquad \log U_n=o(n).                   \tag{1}
\]
特别地，\(d_n=O(1),\ J_n\to0\) 已足够。前两项中的第二项由 [FLAT §1](../physical-affinex103/FLAT.md) 得到，最后一项由其 (14) 及 \(X_n\le e^{d_n} K_n(1)\) 得到。单给 \(X_nJ_n=O(1)\) 也蕴含 (1)，见[面积审计 §1](../physical-areaaudit106/README.md)。

固定 \(0<p<1/8\)。每个旧层 \(i\) 只提供一个数 \(U_i\)，放在实位置 \(i+\log_{16} U_i\) 上，定义
\[
             B_n=\sup_{i\ge0} U_i\,16^{-p|n-i-\log_{16}U_i|}.
                                                                    \tag{2}
\]
它有限，\(B_n\ge U_n^{1-p}\ge1,\ B_{n+1}\le16^p B_n\)。若 \(U_n\le A(1+n)^\alpha,\ \alpha\ge0\)，则 \(B_n=O((1+n)^\alpha)\)，包括把幂换成 \(\log(2+n)\) 的情形。确实 \(i\le 2n\) 可直接取上端，其余项有指数尾。若 \(U_n=o(\log n)\)，同一分段给 \(B_n=o(\log n)\)。

**定理。** 在 (1) 下，若没有严格有限初值，则
\[
 \boxed{\quad W_n\le C B_n,\quad
 \min\!\left\{X_nJ_n,\;Z_n(4x;x,Y,Z)-Z_n(2x;2x,Y,Z)\right\}
                              \ \ge\ e^{-C' B_n}.\quad}           \tag{3}
\]
这里 \(x,Y,Z\) 可在任意预定正紧段变化，常数依赖实表、\(p\) 和该段。第一式的右边也可用于任意固定紧空间上的各个指定坐标的最低奇能量。上端并未假设 \(X_n\) 受控。特别地，若 \(U_n=o(\log n)\)，只需任一固定矩形差沿一列至多 \(n^{-c}\)（任意 \(c>0\)）即可得到严格初值。实表到原支撑相的步骤另见 [BRIDGE §3](../physical-roofaudit100/BRIDGE.md)。

关键是把估计次数分给一个**相对窄窗**。靠近零的整段即使有大量普通根，也只需一次多项式逼近。如此没有多余的 \(\log W\) 因子。

## 2　非均匀费用下的紧盒估计

记
\[
 A_n=\sup_{i\ge0}2^{-|i-n|}U_i,\quad
 \alpha_n=d_n/31,\quad h_n=e^{\alpha_n}K_n(1),\qquad
 \gamma_n=a_n(S_*)-\alpha_n .
\]
有 \(h_n\asymp X_n\)，因为 \(K_n(1)\le X_n\le e^{d_n}K_n(1)\)。由压强单调及固定早移，任意正紧空间上 \(a_n(S)\) 一致有界。由 [FLAT (9)](../physical-affinex103/FLAT.md) 对全部 \(1\le t\le32\) 有
\(Z_n(t;S_*)=h_ne^{t\gamma_n}+O(U_n)\)。[ANGLE (5)](../physical-affinex103/ANGLE.md) 给该空间时间一的非零标记热权 \(O(U_n)\)。故用 FLAT (13) 的六个半缝读数，有
\[
    h_ne^{t\gamma_n}-h_{n+1}e^{t\gamma_{n+1}/16}=O(U_n+U_{n+1})
                      \qquad(t=24,32).
\]
由第二式减第一式乘 \(e^{8\gamma_{n+1}/16}\)，在同一有界参数段上用指数函数的导数下端，再代回第一式，得到
\[
 |h_n-h_{n+1}|+
 |h_n\gamma_n-h_{n+1}\gamma_{n+1}/16|\le C(U_n+U_{n+1}).
\]
第一项与 (1) 先给 \(\log h_n=o(n)\)。向未来求和第二项，无末端误差，得 \(h_n|\gamma_n|\le C A_n\)。特别这里无需把 \(J_n\) 的相对上端沿相邻尺度连乘。

按[伸长稿 §2](../physical-additive106/README.md) 的 56 个形状闭包、固定宽度扩展和正紧盒插值，得到
\[
 |Z_n(t;S)-h_n|+\sum_i\lambda_{ni}^2 e^{t\lambda_{ni}}
      +\sum_{\mathbf m_i\ne0}e^{t\lambda_{ni}}\le C_I A_n
                       \qquad((t;S)\in I).                        \tag{4}
\]
逐步核对费用如下。固定层平移的 \(A_{n+j}\le2^{|j|}A_n\)，且 \(|h_{n+j}-h_n|\le C_j A_n\)。线性组合及原格方形比较直接保留 \(O_I(A_n)\)。三时长推到第四时长时 \(e^{s\lambda}\) 有固定上端，所用消去一次项的多项式仍受固定倍的 \(e^{s\lambda}(e^{s\lambda}-1)^2(e^{s\lambda}+2)\) 控制。逐轴凸插值只付固定常数。二阶中心差给第二项，第三项用[三角比较 (T9)](../physical-flataudit103/TRIANGLE.md) 对 \(Z_n(t)-2Z_n(3t/2)+Z_n(2t)\) 直接估计。

在 \(2^{-n}\le v\le1\) 的短时，用[短时核查 (3)–(4)](../physical-hotrisk106/README.md) 的逐轴伸长，在 \(2^{-k}\le v<2^{1-k}\) 用第 \(n-k\) 层。主常数的改变和底层费用均为 \(O(2^k A_n)\)，故
\[
 |Z_n(v;S)-h_n|\le C A_n e^{Cv^{-3}},\qquad
 \sum_i\lambda_{ni}^2 e^{v\lambda_{ni}}\le C A_n e^{C v^{-3}}
                     \quad(2^{1-n}\le v\le1).                    \tag{5}
\]
第一项在原下端即适用，第二项用 \(v/2,v,3v/2\)，多项式因子并入指数。所有短时只需固定紧空间。

## 3　为什么在 \(i+\log_{16} U_i\) 计数

以下固定紧空间 \(S\)。实支的双向比较、半缝换向及首指数的上端与[逐窗稿 (5)–(7)](../physical-mark107/README.md) 相同。若一处有奇根，则任意空间和尺度都有，且
\[
                 W_n(S)\le C_I16^n .                              \tag{6}
\]
这只用 \(b_n=O(1)\)、固定层首指数和沿保标记根的逐轴比较。空缺情形留给 §5。

**逐窗计数。** 设一列 \(n\to\infty\)，有 \(q=q_n\le W_n(S),\ B_n/q\to0\)。则对任何固定 \(0<a<b<1\)，
\[
      \#\{i: a q\le -\lambda_{ni}(S)\le b q\}=o(q).               \tag{7}
\]
形状允许在正紧盒内移动。此处所有小量都相对于 \(q\) 而言。

先证关于 \(A_m\) 的两个局部不等式。对 \(m\le n\) 写 \(Q=16^{m-n}q\)。将 \(i+\log_{16}U_i\le n\) 及 \(>n\) 两类分别代入 (2)，有
\[
 A_m\le
     [B_n(q/Q)^p]^{1/(1+p)}
     +[B_n(Q/q)^p]^{1/(1-p)} .                                    \tag{8}
\]
确实第一类有 \(U_i^{1+p}\le B_n16^{p(n-i)}\)，第二类有
\(U_i^{1-p}\le B_n16^{p(i-n)}\)。将 \(n-i=(n-m)+(m-i)\) 拆开，额外的 \(16^{p|m-i|/(1-p)}\) 可由 \(2^{-|m-i|}\) 支付，因为 \(p/(1-p)<1/4\)。特别地，对 \(1\le Q\le q\)，
\[
        A_m/q\le (B_n/q)^{1/(1+p)}
                       +(B_n/q)^{1/(1-p)} Q^{p/(1-p)} .            \tag{9}
\]
所以 \(A_n\) 仅按 \(q\) 的固定幂增长。在 \(Q\) 固定时总的 \(A_m=o(q)\)。选择 (2) 的实位置正是为了在 \(Q\) 固定时不损失增长幂。

从第 \(n\) 层向前。依照[逐窗稿 (14)–(16)](../physical-mark107/README.md)，在第 \(m\) 层 \(Q\) 充分大时，对每个固定内比例盒 \(c_0s_j\le v_j\le s_j\) 一致有
\[
       W_m(\mathbf v)\ge Q (V_{\mathbf v}/V_S)(1-C Q^{-1/4}).
\]
取左端 \(L Q^{-1/4}\)，由 (6) 可固定 \(L\) 使之不少于 \(2^{-m}\)。该端的首指数 \(O(Q^{3/4})\) 只依赖压强，逐步乘法损失按 \(Q^{-1/4}\) 求和。这一步没有 \(A_m\)。固定 \(0<t_+<\min_j s_j/8\) 和 \(b<d<1\)，用原三次半缝比较，在每个固定 \(0<t_-<t_+\) 上有
\[
 |Z_m(t;S)-Z_{m-1}(16t;S)|\le C A_m e^{-d Q t}
                             \quad(t_-\le t\le t_+).
\]
每次去缝均留一小份时长给 (4)，只对带标记部分付 \(A_m\)。在第二张表，\(\theta=-16\lambda_{m-1,i}\) 满足 \(\theta\ge-C\) 且
\[
 \sum_i\theta^2 e^{-\eta\theta}\le C_\eta A_m,\qquad
 \sum_i\theta^2 e^{-L Q^{-1/4}\theta}\le C A_m e^{C Q^{3/4}} .
\]
这里用 (4)、(5)、\(A_{m-1}\le2A_m\)。增大 \(L\) 可保持移动短端满足 (5)。

在[逐窗稿 (10)–(12)](../physical-mark107/README.md) 的平方二项式上，令 \(N_m(I)\) 计 \(-\lambda_{m,i}/Q\) 落入 \(I\) 的编号。相邻两层的 \(Q\) 差十六倍，所有时间节点均取同一个体积。把上列三个上端逐一代入该证明，得到
\[
 N_m(I)\le(1+C e^{-cQ^{7/8}}) N_{m-1}(I+[-Q^{-1/16},Q^{-1/16}])
                                +C A_m e^{-c Q^{7/8}} .            \tag{10}
\]
注意 \(A_m\) **只乘加项**。倍率来自窗内二项式总概率的下端。窗外三段和整表幂误差分别线性使用上述上端，\(Q^{3/4}\) 被 \(Q^{7/8}\) 吸收。\(I\) 及其扩张限制在 \((0,d)\) 的预定紧段。

起点 \(I=[a,b]\)，停在 \(Q\in[Q_*,16Q_*)\)，固定 \(Q_*\) 大到使两端所有外扩之和仍在该段内。由 (6) 也可保证停止时 \(m\ge1\)。所有倍率之积有统一上端。末层用 (4) 的平方权计数，至多 \(C A_m=o(q)\)。加项由 (9) 除以 \(q\) 后至多
\[
 C\big[(B_n/q)^{1/(1+p)}+(B_n/q)^{1/(1-p)}\big]
 \sum_{\substack{Q=16^{m-n}q\\Q\ge Q_*}}(1+Q^{p/(1-p)})e^{-cQ^{7/8}}
       =o(1).
\]
这证明了 (7)。不需要对 \(A_n\) 与 \(q\) 强加线性大小关系。

## 4　整段泰勒展开与伸长

在一列上固定 \(S=(1,Y,Z)\) 且 \(W=W_n(S),\ B_n/W\to0\)。以下证明
\[
                      W_n(2,Y,Z)\ge (1-o(1)) W .                   \tag{11}
\]
写 \(H_1(t;x,Y,Z)\) 为 \(Z_n\) 在第一根空间边作半周期平移的亏量。真实半缝的两种读法给
\[
 F(t)=Z_n(t;1/2,Y,Z)-Z_n(t/2;1,Y,Z)
      =H_1(1/2;t,Y,Z)-H_1(t/2;1,Y,Z).
\]
固定 \(0<\epsilon<1/10\)。由[正谱稿 §4](../physical-positive107/README.md) 的左端 \(\epsilon t\) 比较及 (4)，
\[
       \sup_{1-\epsilon\le t\le1}|F(t)|
          \le C_\epsilon A_n\exp[-(1-3\epsilon) W/2].
\]
两表频率分别是 \(\omega=-\lambda_{ni}(1/2,Y,Z)\) 和 \(-\lambda_{ni}(S)/2\)。
大于 \((1-2\epsilon)W/2\) 的合计在 \(1-\epsilon\le t\le2\) 上至多 \(C_\epsilon A_n e^{-(1-3\epsilon)W/2}\)，留 \(\epsilon^2\) 时间给 (4)，用
\((1-2\epsilon)(1-\epsilon-\epsilon^2)\ge1-3\epsilon\)。

对任意足够小的固定 \(\eta>0\)，区间
\[
                \eta W\le\omega\le(1-2\epsilon)W/2
\]
内两表共 \(o(W)\) 根。第二张表用 (7) 取 \(q=W\)。第一张表从 \(1/2\) 伸到 1，用固定充分小的左端得
\(W_n(1/2,Y,Z)\ge(1-\epsilon) W/2\) 对充分大的 \(W\) 成立，故在 (7) 取 \(q=(1-\epsilon)W/2\)。这两处的 \(a,b\) 都在 \((0,1)\) 严格内部。

给定任意固定小的 \(\delta>0\)，令 \(k=\lceil\delta W\rceil\)。在 \(-C\le\omega<\eta W\) 的整段，对 \(e^{-t\omega}\) 作 \(k\) 次泰勒，向两表求和再相减。对 \(t\in[1-\epsilon,2]\)，由 (4) 在时间一及 \(A_n=O(W^{1/(1-p)})\) 得
\[
 \sum_{\omega<\eta W}\omega^2\le C A_n e^{\eta W},\qquad
 \|\text{余项}\|_\infty\le
   C A_n e^{\eta W}\frac{2^{k+1}(C+\eta W)^{k-1}}{(k+1)!}.
\]
在正频段导数中的额外指数至多一，负频段只付固定常数。取 \(\eta\) 足够小使 \(\eta+\delta\log(3e\eta/\delta)<-2\)，则总余项小于 \(e^{-W}\)。允许常数项和一次项任意大。这里先定 \(\delta\)，再定 \(\eta\)，最后才取 \(W\) 极限。

对上述多项式加中段的实指数，按[正谱稿 §4.2](../physical-positive107/README.md) 取递推阶 \(D=k+1+o(W)\)。等距 \(L+1\) 个节点，\(L=\lceil(1+\epsilon)D/\epsilon\rceil\)，前 \(D\) 个都在 \([1-\epsilon,1]\)。递推的特征根在 \([0,1]\)，含 \(k+1\) 重根一，外推至 2 至多放大 \(D2^D\binom{L+D-1}{D-1}\le e^{C_\epsilon D}\)。故
\[
          \limsup W^{-1}\log |F(2)|
                    \le -(1-3\epsilon)/2+C_\epsilon\delta.
\]
先让 \(\delta\downarrow0\)，再让 \(\epsilon\downarrow0\)。于是 \(H_1(1/2;2,Y,Z)\le e^{-W/2+o(W)}\)。旁观轴用[正谱稿 §5](../physical-positive107/README.md) 的联合半缝，得 \(H_j(1/2;2,Y,Z)\le 2H_1(1/2;2,Y,Z)+H_j(1;1,Y,Z)\)。任一奇根至少贡献 \(2 e^{-w_i/2}\)，因为首指数非负且重数为整数。这证明 (11)。

## 5　闭合与原相

若 \(W_n\) 在一处无穷，所有形状同样没有奇根。三次半缝给
\(Z_n(t;S)=Z_n(t/8;2S)=Z_{n+1}(t/16;S)\)。送 \(t\to\infty\) 比较最大原指数，(1) 迫使 \(a_n(S)=0\)。于是 \(K_{n+1}(1;S)=K_n(16;S)\le K_n(1;S)\)。从立方伸长时首指数均零，可取任意大的固定宽比进入 [BRIDGE §1](../physical-roofaudit100/BRIDGE.md) 的有限初值。

假设全部 \(W_n\) 有限。在 \(Y,Z\in\{1,2\}\) 上，(11) 给共同阈值。充分晚且 \(W_n\ge C B_n\) 时把三轴逐次加倍，各至少保留 \(9/10\)，其中 \(C\) 已包括前两步可能的损失。最后乘二换时间单位，有
\[
       W_{n+1}\ge (729/500) W_n,\qquad
       B_{n+1}\le16^p B_n,\qquad 16^p<\sqrt2<729/500 .
\]
由此一旦启动就几何增长。

下面只用 \(\log(h_n+A_n)=o(n)\) 排除无初值时的几何增长。设 \(H_n=h_n+C A_n\)，\(C\) 固定足够大使 \(Z_n(1;1,1,1)\le H_n\)。如果无初值，在同一层逐轴伸长立方，其增量由该轴的首指数支付，得到
\[
       (M/65536)^{1/3}\le Z_n(1;M,M,M)
               \le H_n\exp[(M^3-1)b_n]\qquad (M\ge1).
\]
取 \(M=2^{17}H_n^3\) 得 \(b_n\ge c H_n^{-9}\)。另一方面三次半缝给
\[
 \left|Z_n(T;1,1,1)-Z_n(T/8;2,2,2)\right|
        \le C H_n \exp(CT-c W_n/T),\qquad T\ge16.                 \tag{12}
\]
证明同[面积审计 (J)–(K)](../physical-areaaudit106/README.md)。在长轴 \(U=T/2^j,\ j=0,1,2\) 的空间，先把两根旁观边送到立方，再把长边缩到一。或反向从立方作对应比较。固定左端 \(1/2\) 时奇能量至少 \(c W_n/T-C\)，由压强单调首指数至多 \(CT\)。预留半单位的时间读普通迹，换轴到长时间后以上端 \(C H_n e^{C T}\) 支付。另一缝本来就在紧空间。无需对移动空间假设 (4)。

取 \(T=W_n^{1/3}\)，几何增长使右端趋零。压强 [P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 给 \(a_n(2,2,2)/8\le3b_n/4\)。第二项至多 \(C H_n e^{3Tb_n/4}\)，第一项至少 \(e^{T b_n}\)。因 \(T b_n/\log(2H_n)\to\infty\)，矛盾。由此 \(W_n\le C B_n\)。立方置换后按有标记实支送到任意固定空间，每个坐标的最小奇能量都至多 \(C_I(1+W_n)\)。在 \(S_*\) 上 [ANGLE (5)](../physical-affinex103/ANGLE.md) 给 \(C X_n J_n\ge e^{-C_I(1+W_n)}\)，在 \((4x,Y,Z)\) 上[原格方形比较 (2)](../physical-extremal103/README.md) 用第一坐标奇的一项给同样的矩形差下端。得到 (3)。

若 (1) 已成立且 (3) 失效，则在同一张实表上已有严格初值，随后按[原相接口 §3](../physical-roofaudit100/BRIDGE.md) 取固定的 \(T_0>0,\ h\in\mathbb N_{>0}\)，回传
\(\mathcal D_{h-1}(T_0)<e^{-112h}\)，得到 \(g=16h/T_0>0\) 对上游覆盖的各指定支撑相共同成立。此处指数可以依赖原运行和群，未取跨群的下确界。

## 6　反向核查

* (7) 只在 \(q/B_n\to\infty\) 使用。\(Q\) 固定时，(8) 的两个幂都需要。若删去 \(i+\log_{16}U_i>n\) 的支，取 \(U_n=L\to\infty,\ U_j=1\ (j\ne n)\)，则 \(B_n=L^{1-p}\)，在 \(q=2L^{1-p}\) 时 (8) 第一项只有 \(O(L^{1-p})\)，压不住 \(A_n=L\)。这是对估计步骤的代数测试。
* 近零段的泰勒余量显式保留 \(A_n\)，所以不能由 (4) 把整条热秩误认为有界。一般 \(U_n\to\infty\) 时 (3) 不给固定宽窗里的奇根。
* 两个增长条件各有所用。\(d_n,b_n\) 用于紧形状的绝对误差及首指数。\(\log U_n=o(n)\) 同时保证 (2) 有限、(4) 的余项消失与 (12) 闭合。本文没有验证十月实际提取的这三项，也没有给出实际 \(D_n\) 的小量。
