# 按端部各档的长度计费

本页是独立于 [J4–5](Bridge.md) 谱比较的加强。只改变估计内部用的管宽，\(F\)、两种端部、真实桥长、观测网格均不变。它给出 [README T1、T6](Thick.md) 所用的不带 \(J^2\) 的误差。用 \(n,R,\kappa,z_l\) 表 [Inputs](Inputs.md) 的量。常数可依赖固定的 \(A\)。

## 1　同一条管上的模长亏损总和

用半宽 \(R=\lfloor n/32\rfloor\) 放开长 \(L=\lceil A\beta\rceil\) 的全段。各步条件均值平方记 \(Z_j\)，\(z=z_1^2\)。下面把 I1 加强到
\[
 E|Z_j-z|\le C/(\beta n),\qquad
 E\big||C_l^R|^2-z_l^2\big|\le C l/(\beta n)
                 \quad(0\le l\le A\beta).                         \tag{M1}
\]
要点是除任意指定负幂概率外，
\[
                           \sum_{j=1}^L(1-Z_j)\le C .              \tag{M2}
\]
为证明 M2，按 [Frame F4](Frame.md) 在一张横片取从根到横向距离 \(D\asymp n\) 的平均连接路 \(P\)，\(D>R+1\)。所有纵步用同一几何的平移。记 \(P_j,P_{j+1}\) 为相邻片的两份读数，\(h_j\) 为中心键，\(v_j\) 为远端纵键。连接路长度 \(O(n)\)，无重边，占用平方和 \(O(1)\)，且 \(\|1-|P_j|\|_p\le C_p\sqrt{n/\beta}\) 对任意固定阶 \(p\)。所以除 \(O_A(\beta^{-4})\) 的概率外，所有 \(|P_j|\ge1/2\)，提高固定阶可取任意负幂。

考虑 \(D_j=P_jv_j-h_jP_{j+1}\)。每一项恰是 [Twist S5](../physical-tube288/Twist.md) 的一步平均路测试。不同步的归一占用列在 \((j,e)\) 行上正交，即使相邻步共用整张片。故
\[
            E\exp(c\beta\textstyle\sum_j |D_j|^2)\le e^{C L}.
\]
对整管共同外部作条件 Jensen 并取足够大常数，得
\(\Pr(E_o\sum_j |D_j|^2>C' L/\beta)\le e^{-c'L}\)。在上述分母好集上，所有 \(P_j,v_j\) 均在共同外部，
\(1-Z_j\le E_o|h_j-P_jv_jP_{j+1}^{-1}|^2\le4E_o|D_j|^2\)，证 M2。

由 I1 在长度 \(L\) 的下端，\(E\prod_j Z_j\ge z^L-C/n\)。F2 给 \(E(Z_j-z)_+\le C/(\beta n)\)。写 \(a_j=(1-Z_j/z)_+\)，截断每个 \(Z_j\) 到 \(z\) 的总损失至多 \(C/n\)，故
\[
 E[1-\prod_j(1-a_j)]\le C/n,\qquad
 1-\prod_j(1-a_j)\ge\frac{\sum_j a_j}{1+\sum_j a_j}.
\]
由于 \(a_j\le1-Z_j\)，M2 使 \(E\sum_j a_j\le C/n+O(L\beta^{-4})\)。各步的核只依赖本步的两横片和该步外圈纵键，所以沿纵向在原律中同分布，包括首末步。除以 \(L\) 给 M1 第一式。乘法望远镜给第二式。这里正是 [P4](Spread.md) 的二次余项在大宽度下需要另作的处理。

对任意 \(1\le r'\le R\) 及 \(l\le A\beta\)，F2 给较窄管的正部，负部用嵌套投影 \(E|C_l^{r'}|^2\ge E|C_l^R|^2\)。故
\[
 \begin{split}
 E\big||C_l^{r'}|-z_l\big|&\le C l/(\beta r'),\\
 \|M_l^{r'}-M_l^R\|_2&\le C\sqrt{l/(\beta r')}.                    \tag{M3}
 \end{split}
\]
第二式先用两投影之差的平方期望等于范平方之差，再用
\(\|C_l^{r'}-z_l M_l^{r'}\|_2^2\le E\big||C_l^{r'}|-z_l\big|\)
以及 \(z_l\ge c_A\)。不需求条件均值的倒数矩。M3 只比较一根固定直段，由原场上的两种单管投影得到。

## 2　中等矩形的短锚

取 \(\beta^{3/4}\le s\le\beta\)，记 \(m\) 为不超过 \(\sqrt s\) 的最大奇数，\(R_s=\lfloor m/32\rfloor\)。若 \(a,d\asymp s\)，则
\[
                  E\Re H(d,a)\ge z_{2(a+d)}-C\sqrt s/\beta.        \tag{M4}
\]
这是 [Frame](Frame.md) 和 [Spread](Spread.md) 的小尺度重计。详细列出需要改动的误差，以免将 \(d\asymp\beta\) 的常数拿到 \(s/\beta\to0\) 的场合。

1. 在 F6 的两点问题中，距离 \(D\le C m\)，端路 \(S\) 长 \(O(m)\) 且有界次转弯。两点电流路平均 \(F\) 的 \(1-U,\ \|F-S\|_2^2\) 均至多 \(Cm/\beta\)，由 F5。对 \(D\ge8\)，原 A9 求导给 \(2\beta V\le(3+C/\sqrt\beta+Cm/\beta)(2g+C/D)\)。取幂长度 \(d\asymp s\)，保留 \(d/\beta\) 因子。A10 的正部上端为 \(Cd/(\beta D)\)，两次二次型比较后
\[
          |Q_S(d)-z_d^2|\le C[m+s/(1+D)]/\beta .
\]
\(D<8\) 时用固定横封口与常数次 Local L2 及 \(\|1-H\|_2^2=2(1-E\Re H)\)，距离为零也包括在内。二维偏移平均的 \(1/(1+D)\) 为 \(O(1/m)\)。F2 在整管和留白管的上端为 \(C(d/m+m)/\beta\)。A11–12 的投影计算因而给 \(E|C'_d|^2=z_d^2+O(\sqrt s/\beta)\) 和 \(\|F_m-C'_d\|_2^2\le C\sqrt s/\beta\)，其中 \(C'_d\) 采用半宽 \(R_s\) 的短端留白方案。
2. 末端取二幂档 \(T=m2^j\in(s^{3/4}/2,s^{3/4}]\)。对每档 \(t=m,2m,\ldots,T\)，P2–5 的证明仍适用，因为 \(m\gtrsim\beta^{3/8}>\lceil\beta^{1/3}\rceil\)，且 \(t\le\beta^{3/4}\)。P6 的小档末和保留为 \(C\beta^{1/6}/\sqrt\beta\)，于是 P6 及 P7 的右端可写为 \(C(t^{1/3}+\beta^{1/6})/\sqrt\beta\)。这里没有再用 \(t\ge\sqrt\beta\)。确实 P8 的原平均残差每条段为 \(O(\sqrt{R_t^{\rm small}/\beta})\)，其中 \(R_t^{\rm small}\asymp t^{1/3}\) 是 Spread 的小半宽，逐档加和仍至多 \(C t^{1/3}/\sqrt\beta\)，归一化损失 \(Ct/\beta\) 也被吸收。最后一次用 \(m\) 作端盒时，初始费用 \(C\sqrt{m/\beta}\le C T^{1/3}/\sqrt\beta\)。
3. F8 的证明对当前 \(d\asymp s\le C\beta\) 仍给同一上端。外盒延拓只需 \(c_\beta^{-O(d)}\le C\)，每端进深 \(O(T)=o(d)\)，中间拥塞保留 \(d/t^2\)。故 P9 的费用为
\[
         C[(t^{1/3}+\beta^{1/6})/\sqrt\beta+\sqrt{d/(\beta t)}].
\]
这里平移方向的二阶余项仍只在 \(t\le\beta^{3/4}\) 使用。P9 中待移两管的相距为 \(d\)，宽度 \(O(t^{1/3})\)，分离有余。档和的二范为
\[
 \frac C{\sqrt\beta}\big(\sqrt m+T^{1/3}
                    +\sqrt{d/m}+(1+\log\beta)\beta^{1/6}\big)
               \le C'\frac{s^{1/4}}{\sqrt\beta}.
\]
最后用了 \(s^{1/4}\ge\beta^{3/16}\)，吸收对数有余量。于是最终片内试函数满足 \(\|F-C'_d\|_2^2\le C\sqrt s/\beta,\ U\ge c>0\)。
4. F8 最后的系数误差 \(O(1/m+m/\beta+d/T^2)\le C/\sqrt s\)，在正传递中只乘 \(a/\beta\)。故 \(Q_F(a)\ge z_a^2 U-C\sqrt s/\beta\)。另轴的两个留白管用 F2，其正部损失 \(C(a/m+m)/\beta\)。和上述投影平方差代入 A10，给 M4。

这里第 2 步只调用原 [Audit C2](Audit.md) 的小管版本及 [Spread](Spread.md) 的逐段证明。记号 \(R_s\) 只用于当前大尺度，P2–9 内部的 \(R_t^{\rm small}\) 一直为 \(O(t^{1/3})\)。M4 没有使用本稿的长桥外推。

## 3　各档的误差可求和

对端部的进深档 \(n\le s\le\beta\) 取
\[
    r_s=\begin{cases}
       \lfloor m_s/32\rfloor,\ m_s\text{ 为不超过 }s^{1/3}\text{ 的最大奇数},
                              &s\le\beta^{3/4},\\
       R_s,                   &s>\beta^{3/4}.
          \end{cases}
 \qquad
             b_s=\sqrt{s/(\beta r_s)}.
\]
则任意两边 \(\le C s\) 的矩形满足
\[
            \|1-M^R(\square)\|_2\le C b_s,\qquad
 \sum_{\rm 端部档} b_s\le C/\sqrt n,\quad
 \sum_{\rm 端部档}\left(\frac{r_s}\beta+\frac{s}{\beta r_s}\right)
                                              \le C/n .           \tag{M5}
\]
先在 \(r_s\) 表内做。小尺度用 P3，大尺度用 M4 和 [Inputs I2](Inputs.md) 的同一留白论证，留白为 \(O(r_s)\)，活动段模长误差用 M3。短轴照 P3 补足再消去。最后用 M3 将四条边换成同一 \(R\) 表。权和按二幂档求和，分别以 \(s^{1/3}/\sqrt\beta\) 和 \(s^{1/4}/\sqrt\beta\) 的最大项控制。

改计 [Bridge J3](Bridge.md) 的含 \(D\) 锚。初始盒和第一次更新仍全留，费用 \(O(\sqrt{n/\beta})\)。其余端档各用 \(r_s\) 管和 \(4r_s+8\) 的留白，中央真轴与中间半段仍用 \(R\) 管。沿相邻档的切点间距为 \(\gtrsim s\)，比分属的两个管宽之和大，纵向管的活动步不越自身纵坐标。故分离不变。模长误差及留白权的总损失由 M3、M5 为 \(O(1/n)\)。活动段换到统一 \(M^R\) 表，留白段由 I1 换到同表，二范和为 \(O(1/\sqrt n)\)。在两端各自从小到大把已有排序路与新档合并，此时累计进深和横位移均为 \(O(s)\)，故每档只需有界次 M5。最后两端与真轴和中间常数段用 I2。单位闭路二范仍为 \(O(1/\sqrt n)\)。含 \(D\) 的三只短锚误差都变为 \(O(1/n)\)。

在 [Pairs K1–3](Pairs.md) 中，端档改用阈值 \(4r_s+10\)，留步 \(4r_s+8\)。I4 的指数预算对各活动步 \(j\) 可变半宽 \(r_j\le R\) 改写为
\[
        C D/\beta+C\sum_{j\ {\rm 活动}}1/(\beta r_j).
\]
确实 F1 的余项有 \(\|W_j\|_p\le Cp r_j/\beta\le Cp/r_j\)，照 I4 用 Minkowski 并积分即可。端档未相碰时留步总价 \(O(\sum_s r_s/\beta)\)，相碰概率 \(O(r_s/s)\)，相碰留步总价的均值也为 \(O(\sum_s r_s/\beta)\)。这份随机价逐样本有界，故指数矩为 \(1+O(1/n)\)。由 M5 得
\[
 U\le1+C(K+1)/n,\qquad E|F|^4\le1+C(K+1)/n.
\]
K4–6 和 L1 只需常数上端，维持原证明。J4–5 中 \(\int v^2\,d\mu=O(1/n)\)，因此 \(q_{DD}(K)\ge1-C(K+1)/n\)。[README T3–6](Thick.md) 和 [Statistics S3](Statistics.md) 随即去掉 \(J^2\)。这一加强没有改变本稿两个极限窗的端点，只去掉端部计费的对数。
