# 宽管的一步协方差、高表示和热核比较

记号与范围见[首页](Higher.md)。下文只用 [Frame F1–4](Frame.md)、[Scales M1](Scales.md)、[Statistics S1、S3](Statistics.md) 的输入。这里重证更强的 S1 尾。没有把 [Rows R4](../physical-tube288/Rows.md) 中的小管余项代入大半宽。给记录的期望写成 \(E_o\)，外层 \(E\) 包括记录律。

## 1　S1 的例外可降为 \(C e^{-c\ell}\)

取单边长 \(\ell\ge\lfloor\beta\rfloor\)，两端共留 \(k=O(n)\) 步，活动步数 \(L=\ell-k\)。半宽 \(R=\lfloor n/32\rfloor\)。在 F1 的下片插值中，步长 \(s\) 的换序矩形最长边 \(v\le C s\)。固定相对矩形，沿全部活动步平移，写各副本为 \(H_a\)。按 [Fan P1、P8](../physical-perimeter287/Fan.md) 的确定改路，每个副本沿本管轴占厚度 \(O(\sqrt v)\)，本管轴是原矩形外的两坐标之一。分成 \(m\le C\sqrt s\) 组使组内支撑不交，跨周期时多分常数组。每组按 P8 的固定权抽项，用 [Twist S5](../physical-tube288/Twist.md) 的正交列及 Jensen，得
\[
 E\exp\!\left(c\beta\sum_{a\in G}|1-H_a|^2/s\right)\le e^{C|G|}.
\]
只用 P8 的几何和 S5 的有限圆结论。对组用 Hölder，指数左侧系数除 \(m\)，右侧为 \(e^{CL/m}\)。因此取固定充分大的 \(C_1\)，有
\[
 \Pr\left(\sum_a |1-H_a|^2>C_1 Ls^{3/2}/\beta\right)\le e^{-c_1 L}.
 \tag{H1}
\]
要点在于容许各档较宽的阈值。连同最粗层在内只需 \(n^{O(1)}\) 个相对矩形，且 \(L\gtrsim\beta\)。在其共同好集上以跨步均方根代替 F1 中的场范，递推变为
\[
 d_H\le C H^{3/4}/\sqrt\beta,\qquad
 d_{s/2}\le d_s/2+C s^{3/4}/\sqrt\beta,\qquad
 d_1\le C\beta^{-1/2}\sum_{s\ \text{二幂}}s^{-1/4}\le C'/\sqrt\beta.
\]
这里 \(H\asymp R\)，\(d_s\) 是先对每条相对网边取跨步均方根，再取网边上确界。若交换涉及两倍步长，常数加大即可。每列电面由 [Long LQ9](../physical-tube288/Long.md) 与单管条件 Jensen 同样有失败概率 \(Ce^{-cL}\)。于是 F1 中
\[
 A_a=G_{D_R}(0,0)^{-1}+W_a,\qquad
 \Pr\left(\sum_{a=1}^L W_a>C L/n\right)\le C e^{-cL}.
 \tag{H2}
\]
因 \(\sum\phi_i\phi_j\le CR\)，跨步均方 \(C/\beta\) 付 \(CR/\beta\le C'/n\)。无论这些辅助量能否由共同记录读出，均可在原场上先证估计，再取可读的结论事件。把 \(A_a\) 加大到至少 \(1/g\) 不改变 H2 的阶，实际 Dirichlet 单调性已给此下端。

设 \(\lambda_j=j(j+2)\)，\(A_{a,j}=E_o\pi_j(h_a)\)，\(h_a\) 为活动中心键，\(r_j=e^{-g\lambda_j/(2\beta)}\)，
\[
 B_j=(1+(g-C_2/n)\lambda_j/\beta)^{-1/2}.
\]
按 F3 和 \(r_j\le(1+\lambda_j/(\beta A_a))^{-1/2}\)，H2 好时，对所有 \(j\ge1\) 及删零步或任一步的指标集 \(T\)，
\[
       \prod_{a\in T}\max(r_j,\|A_{a,j}\|_{\rm op})\le B_j^{|T|}.
 \tag{H3}
\]
确实 \(|T|\in\{L,L-1\}\)，\(\sum_T W_a/|T|\le 2C/n\)，即可对 \(\log(1+\lambda_j/(\beta u))\) 用凸性。**以下好边取 H3 同时成立的记录事件**。条件核只读本步相邻面，故新事件失败概率至多 \(Ce^{-c\ell}\)。H3 中不删步的版本立即加强 S1。下文删一步供乘积望远镜使用。

## 2　由基本表示确定一步的二阶和三阶项

取一个活动步，先单独给该管外。令
\[
 m=E_oh,\quad a=|m|,\quad u=m/a\ (a>0),\quad
 h\bar u=t+x,\quad x\in\mathbb R^3.
\]
在 \(a=0\) 取 \(u=1\)。则 \(E_o t=a,\ E_o x=0\)。由 M1 和 F4 的证明，
\[
 E|1-a^2-3g/\beta|\le C/(\beta n),\qquad
 E|h-u|^4\le C/\beta^2.                                          \tag{H4}
\]
第二式用 F4 构造的外部估计 \(Z\) 满足 \(\|h-Z\|_4\le C/\sqrt\beta\)，条件 Jensen 给 \(\|h-m\|_4\le2\|h-Z\|_4\)，且 \(|h-u|\le2|h-m|\)。

取 F1 的三个方向场 \(L_i\)，其中心速度为 \(e_i h\)。记 \(S_i\) 为对数密度沿 \(L_i\) 的导数。给外后 \(u\) 固定。F1 及 Haar 分部给
\[
 E_o SS^{\mathsf T}\preceq\beta A I_3,\quad
 L_i x_j=t\delta_{ij}+(e_i\times x)_j,\qquad
 E_o S_i x_j=-a\delta_{ij}.
\]
由每个实方向的 Cauchy，
\[
 V=E_o xx^{\mathsf T}\succeq \frac{a^2}{\beta A}I_3,\qquad
 \operatorname{tr}V\le1-a^2.
\]
H4 及 \(E|A-1/g|\le C/n\) 给
\[
 E\|V-gI_3/\beta\|_{\rm op}\le C/(\beta n),\qquad
 E|D|^2\le C/(\beta n),\quad D=x+g S/\beta .                      \tag{H5}
\]
第一式将非负矩阵 \(V-a^2 I_3/(\beta A)\) 的范按迹上控。第二式直接展开，由
\(E[1-a^2-6g a/\beta+3g^2A/\beta]\)
上控。这里保留了交叉项的负号。

再用一次分部，
\[
 E_o x_i x_j x_k=(g/\beta)E_o L_i(x_jx_k)+E_o D_i x_jx_k .
\]
求外层绝对一矩时，\(E_o(t x_j)=E_o((t-1)x_j)\)，\(1-t=|h-u|^2/2\)，其余导数项为二次。故首项至多 \(C/\beta^2\)。第二项由 H4、H5 至多 \(C/(\beta^{3/2}\sqrt n)\)。此处需控制**给定外部后的三次矩**的一范。直接取三次绝对矩会丢失增长表示的范围。

写 \(J(x)=d\pi_j(x)\)，\(\|J(x)\|_{\rm op}\le j|x|\)。在 \(t\ge1/2\) 以 \(\arcsin |x|\) 展开，在余集用 \(|1-h\bar u|\ge1\)，得全局式
\[
 \pi_j(h\bar u)=I+J(x)+\tfrac12J(x)^2+
       \tfrac16\big[J(x)^3+|x|^2 J(x)\big]
             +O_{\rm op}(j^4|1-h\bar u|^4).
\]
指数 Taylor 余项用酉单参数群的四阶导数，常数不随 \(j\) 改变。因
\(\sum_i d\pi_j(e_i)^2=-\lambda_j I\)，对任意 \(j\ge1\)
\[
 E\|E_o\pi_j(h)-r_j\pi_j(u)\|_{\rm op}
    \le C\left(\frac{j^2}{\beta n}+\frac{j^4}{\beta^2}\right).       \tag{H6}
\]
三次误差的 \(j^3/(\beta^{3/2}\sqrt n)\) 由两项几何平均吸收。由分离性，H4–6 左侧所需的中心条件矩和 \(u\) 在给共同记录后不变。\(D\) 只在单管论证中使用。

## 3　长边和增长最高权

令 \(U_e\) 为沿原序把活动步换成对应 \(u\)、未活动步保留真键的单位积。逆读取共轭。写
\[
 A_{e,j}=E_o\pi_j(Y_e),\quad h_{e,j}=r_j^{\ell_e},\quad
 \delta=\tau/n,\quad \tau=b/\beta,\quad \ell_e/b=1+o(1).
\]
H3 好边上沿有序积作望远镜，每个误差的其余因子范积至多 \(B_j^{L-1}\)。以 H6 求一范，端段另付 \(C k j^2B_j^L/\beta\)。在坏边上用 [D1](../physical-tube288/Density.md)，记 \(B_j^0=(1+\lambda_j/(6\beta))^{-1/2}\)。故
\[
 E\|A_{e,j}-h_{e,j}\pi_j(U_e)\|_{\rm op}
 \le C(j^2\delta+j^4\tau/\beta) B_j^{L-1}
              +Ce^{-c\ell_e}[(B_j^0)^L+r_j^{\ell_e}].              \tag{H7}
\]
H3 只能做每个误差项的外部权上界，未以单步误差和给全部表示作并集。

对 \(j^2\delta\le C_0\)，有 \(j^4\tau/\beta\le C j^2\delta\)，且
\[
 B_j^{L-1}/h_{e,j}\le
    \exp C(j^2\delta+j^4\tau/\beta+j^2 n/\beta)\le C(C_0).
\]
记 \(R_{e,j}=\|A_{e,j}/h_{e,j}-\pi_j(U_e)\|_{\rm op}\)。好边上有界，坏边上 \(R_{e,j}\le 2e^{C j^2\tau}\) 仍可在任意固定阶吸收。得到
\[
              E R_{e,j}+E R_{e,j}^2\le C(C_0) j^2\delta .          \tag{H8}
\]
相应二范上端为 \(O(j\sqrt\delta)\)。

给外的未旋转密度为 \(p_e^o\)，令 \(p_e^U(y)=k_{g\ell_e/\beta}(U_e^{-1}y)\)，其中热核的第 \(j\) 个矩阵矩为 \(e^{-j(j+2)t/2}I\)。对任意固定导数阶 \(r\ge0\)，有
\[
 E\|p_e^o-p_e^U\|_{C^r}\le C_r w_e\delta,\qquad
 E\|p_e^o-p_e^U\|_{C^r}^2\le C_r w_e^2\delta .                      \tag{H9}
\]
反演每项付 \((j+1)^2 j^r\)，H7 中分出 \(C_r'\beta\) 步用 [CQ4](../physical-tube288/Cycles.md) 提供可和幂尾，余幂取 \(j=1\) 值至多 \(C_r w_e\)。在 H3 好集上两密度各自到常数一之差的 \(C^r\) 范也至多 \(C_r w_e\)。坏集用 D1 求和和 H2 概率。二矩即得。类似地，删去基本表示后两密度的非平凡余项在好集各至多 \(C_r w_e^{8/3}\)，因首个剩余 Casimir 为八。

## 4　有限支撑、环和整图

由 H8 及 [S3](Statistics.md)，对任意一个粗方环 \(f\) 有 \(E|1-U_f|^2\le C\delta\)。确实给记录后四个基边独立，在局部好集用 H8 望远镜，坏集吸收 \(\rho_f^{-1}\)。若闭路 \(c\) 由 \(q<m_*=\min_\alpha m_\alpha\) 步组成，提升后按轴排序，每次交换靠一只共轭方环，至多 \(q^2\) 次。故
\[
 E|1-U_c|^2\le Cq^4\delta .
\]
对无重边的这种闭路，若 \(q j^2\delta\le C_0\)，好集上 H8 之前的范积至多 \(e^{Cqj^2\delta}\)，坏集概率至多 \(Cq e^{-cb}\)，可支付 \(e^{Cqj^2\tau}\)。由
\(0\le1-\chi_j(U)/(j+1)\le j^2|1-U|^2/2\)，取
\(Z_{c,j}=E_o[\chi_j(Y_c)/(j+1)]/\rho_c^{\lambda_j/3}-1\)，得
\[
                   E|Z_{c,j}|+E|Z_{c,j}|^2\le C(C_0)q^4j^2\delta .
 \tag{H10}
\]
尤其固定长度时，\(j^2\tau=o(\sqrt\beta)\) 允许 \(j\) 增长。单个可提升长方形取 \(q=4\)，可用 \((X+Y)/n\) 替代 \(\delta\)，不需要整图，且两轴的长度无须同阶。此时四边各用本边的 H7、H8，\(E|1-U_f|^2\) 直接由 [T6](Thick.md) 获得。

固定有限支撑上每边一次使用一个固定不可约表示矩阵的规范不变多线性收缩 \(F\)，归一后与 \(F(\mathbf1)\) 的条件误差一阶绝对矩及二矩均为 \(O_F(\delta)\)。先在支撑各分支沿树消去 \(U_e\)，余边为长度有界的闭路。全一处的每个一阶偏导都是共同共轭不变的线性泛函，因而为零，余下二次费用由上式支付。重边须先分解张量。比如两方环只共用一条边 \(a\)，外环为 \(c\)，则
\[
 E B_f B_{f'}=\frac{\rho_c}{4}(1+O(\delta))
             +\frac{3\rho_c w_a^{8/3}}4(1+O(\delta)).
\]
这是标量与最高权二两个分量的分别估计，未声称总误差小于第二项。

令 \(H\) 为各边独立热核后再作全顶点独立 Haar 旋转所得的律。把 H9 的二矩和 H10 前的方环估计代入 [AuditWindow288/Heat §4](Heat.md)，得到
\[
 E\{D(P^o\Vert H)+D(H\Vert P^o)\}
       \le C I\delta+C N(C_1 w)^{2m_*}.                            \tag{H11}
\]
逐项替换如下。固定历史边集、再取记录二范。每个含当前边的连通无叶支撑 \(S\) 有 \(q\ge4\) 边。其框架积分在两模型之间的上确界差的记录二范至多
\[
 C^q q^3[(\sqrt\delta+\mathbf1_{q\ge m_*})\prod_{a\in S}w_a
                      +q_0^q e^{-c b}],\qquad q_0=C e^{-c'\tau}.
\]
在支撑各边好时由 H9 逐边替换，若 \(q<m_*\)，再沿树消去中心，所有余边以至多 \(q^2\) 只方环交换。坏时用 D1 与单支撑并集。配分比删掉相邻边后逐根添回，至多 \(\Delta(q+1)\) 条，每步密度由 CQ1 在 \([1/2,3/2]\)。若 \(X_e\) 为两模型当前条件密度之差在任意固定历史边集上的一致范的记录二范之上确界，\(X=\sup_e X_e\)，则这个配分比差至多 \(q C^q X\)。数连通支撑后
\[
 X_e\le C[\sqrt\delta(\sum_{f\ni e}\rho_f+w^5)+(C_1 w)^{m_*}
                             +e^{-c b}+w^4 X].
\]
取最大吸收，再代回、平方求和，利用 \(I\ge cN w_-^8\)，得 H11。单网格 \(N=O(m_*^d)\) 时绕周期项趋零。若热核不加中心扭转，绕一次的基本环在原场期望为零，在热核模型中为 \(\rho_c\)，故通常不能删掉这一项。
