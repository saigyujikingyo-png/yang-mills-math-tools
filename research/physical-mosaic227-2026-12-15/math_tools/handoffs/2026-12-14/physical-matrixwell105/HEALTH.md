# 原行系数与健康域的统一版本

本页把[总稿 (M2)](README.md)写成便于直接回传的形式。所有权用概率 Haar。
参数为 \(n=(\log H)^{A+o(1)}\)，\(A>0\) 固定，
\(\beta/H\to c>0,\ T/(n\beta^{1/3})\in [\tau_-,\tau_+]\Subset(0,\infty)\)。
中间层 \(y=2+\log b_m\) 满足 \(y^C=(\log\beta)^{o(1)}\) 对每个固定 \(C\) 成立。
时间缝可作任意整格空间平移。

## 1　逐字取原系数

令 \(a=\mathrm{clip.direct}\)，六种正面方向为 \({\cal I}=\{(i,j):i<j\}\)。
行 \(r\in{\cal I}\) 的第 \(\ell\) 个原槽是实系数 \(\xi_{r\ell}\)、搬运字 \(v_{r\ell}\)
和正面方向 \(I_{r\ell}\)。记 \(s\) 遍历全部 \(384=4!\,2^4\) 个带符号置换。
在起点 \(x\) 读经过 \(s\) 变换的字，沿途群乘积为 \(U_x(sv)\)，末点读经过同样变换的四步小面，
其群乘积为 \(P_{x,s,r\ell}\)。用原颜色
\(\mathscr C(g)=\operatorname{projectColor}((g-g^{-1})/2)\)
和弦距 \(q(g)^2=2-2\,\Re\operatorname{Tr}(g)/\mathrm{repDim}\)。
精确的无掩膜权为
\[
\begin{split}
 {\cal L}_{s,r,x}(U)
    &=\sum_{\ell:\ |v_{r\ell}|+4\le W}\xi_{r\ell}
            \operatorname{Ad}U_x(sv_{r\ell})\,\mathscr C(P_{x,s,r\ell}),\\
 {\mathscr W}(U)
    &=\exp\!\left[-\frac{\beta}{2}\left(
       a\sum_{p} q(U_p)^2+
       \frac{1}{384}\sum_s\sum_x\sum_{r\in{\cal I}}\|{\cal L}_{s,r,x}(U)\|^2
                                     \right)\right].
\end{split}                                                       \tag{H1}
\]
这里 \(\beta\) 是该层的实际强度，\(W=\lceil(1+\log x_m)^6\rceil\) 或保留全部槽。
每行先求和后平方，再平均全部通道。直接项在每通道内都遍历全部正面，
反向或换首点不改变 \(q\)，所以 (H1) 的直接项只出现一次。
矩形上先转各个字和面，再搬到起点，避免将不同边长之间的置换当成格上的自同构。
原定义见
[Gauge/Colors 173](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L173)、
[RG/PathActions 的 eval、metric_zero 和 inChannels](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/PathActions.lean#L38-L244)
及 [Space/Index 的 flip](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Space/Index.lean#L23-L36)。

给出 (M3) 可直接使用的符号。对槽面 \((i,j)\)，若
\(s e_i=t_i e_u,\ s e_j=t_j e_v,\ t_i,t_j\in\{-1,1\}\)，令
\[
   I'=(\min(u,v),\max(u,v)),\quad
   \sigma=t_i t_j\operatorname{sgn}(v-u),\quad
   z=s\,\operatorname{stop}(v_{r\ell})
        -{\bf1}_{t_i<0}e_u-{\bf1}_{t_j<0}e_v .
\]
\(\operatorname{stop}\) 从零起步，负向步使用反向边。
\(z\) 是小面改为两正方向后的基点，\(\sigma\) 是其定向。
设
\[
 [L_s(p)]_{r,J}=\sum_{\ell:\,I'=J}\xi_{r\ell}\sigma e^{ip\cdot z},\qquad
        M(p)=aI_6+\frac{1}{384}\sum_s L_s(p)^\dagger L_s(p).          \tag{H2}
\]
在平坦背景只剩上述位移和定向。非平坦场一直按 (H1) 的真实字求值。
未截断时，设 \(L(0)_{r,I}=\sum_{\ell:I_{r\ell}=I}\xi_{r\ell}\)，
原 metric_zero 就是 \(a I+L(0)^\dagger L(0)=I\)。
每个 \(L_s(0)\) 只在列上多一个带符号置换，所以 \(M(0)=I\)。
直接下端 \(a\ge y^{-C}\) 及原指数矩给总稿 §2 的符号条件。
截去 \(W\) 以后的系数绝对和至多 \(C_m e^{-\sigma_m W}\)，
\(\sigma_m^{-1},C_m\le C y\)，故在 \(\beta ST\) 乘数后仍小于任意 \(\beta^{-N}\)。
这在整个场空间成立，因各槽的范数都不超过二。
因此 (H1)、(M3) 可以同时或各自取未截断原行，所有误差小于任意 \(\beta^{-N}\)。
特别 (M3) 的 \(\int f_M\) 是对上述矩阵计算的时间积分，
不能把非零频率也换成 \(M(0)\)。

## 2　对数幂健康域和任意夹在中间的截断

令 \(\mathcal D_P=\{\max_p q(U_p)\le\epsilon(\log\beta)^P\}\)。
对每个固定 \(P>1/2\)、每个固定 \(N>0\)，有
\[
 \boxed{\displaystyle
 e^{-T B_{n,\beta}}\int_{\mathcal D_P^c}\!{\mathscr W}\,dU
                         =O_{P,N}(\beta^{-N}).}                    \tag{H3}
\]
它的证明使用快变量和慢变量在各自球内的**上端**，不把
(M2) 的 \(o(1)\) 余项当成任意负幂。

先用 [FAR (F1)、(F2)](FAR.md)，两项都小于任意负幂。
在剩下部分用 [SLICE (S3)–(S7)](SLICE.md) 的逐场上界。
给定 \(x,k,b\) 的快高斯记为 \(\nu_x\)，(S5) 产生的因子至多
\(e^{T\mathcal P\|v\|_\infty}\)。其二阶矩一致有界，故任何快事件 \(E\) 的费用至多
\(C\,\nu_x(E)^{1/2}\)。其余上端按 [SLOW (Q3)、(Q4)](SLOW.md)
为自由慢链乘
\[
           C\exp[-{\cal V}_\delta(w)/2+\beta^{-\gamma/2}R] .
\]
大 \(R\) 用 [LIMIT (L1)](LIMIT.md)，在 (Q3) 的整个范围内
\(R>(\log\beta)^2\) 的费用为 \(O(e^{-c(\log\beta)^2})\)。

留在 \(R\le(\log\beta)^2\)。择 \(1/2<P'<P\)。
自由桥每步的均值至多 \(C\delta(\log\beta)^2\)，方差至多 \(C\delta\)。
所以 \(\|\nabla w\|_\infty>\sqrt\delta\,(\log\beta)^{P'}\) 的费用至多
\[
            C T(\log\beta)^{2d}\exp[-c(\log\beta)^{2P'}].
\]
起点体积已经计入，余下的慢指数上端有界。
按 (Q2)，在未扔部分有
\[
   \|e\|_\infty\le y^C\delta^{3/2}(\log\beta)^{P'}
        =o(\epsilon(\log\beta)^P),\qquad
   \|c\|_\infty\le C y^C\delta^2(\log\beta)^4=o(\epsilon).
\]
快高斯下，除加权费用比任意负幂小的事件，
\(\|v\|_\infty\le\epsilon\mathcal P\) 且
\[
   \|L_{x,k,b}^{\rm dir}v\|_\infty
              \le C y^C\epsilon(\log\beta)^{P'}
                    =o(\epsilon(\log\beta)^P).
\]
第一式用 (S4) 的逆算子界再乘 \((\log\beta)^{P'}\) 做并集。
第二式用 \(L^{\rm dir}A^{-1}(L^{\rm dir})^\dagger\preceq y^C I\)
逐面作同样估计。\(O(TS)\) 个坐标、平方根损失以及起点体积仍能被
\(\exp[-c(\log\beta)^{2P'}]\) 支付。
直接面 Taylor 余项逐面至多 \(\epsilon^2\mathcal P=o(\epsilon)\)。
合计所有直接面都在 \(\mathcal D_P\) 中，证 (H3)。

因而只要 \(0\le\chi\le1,\ \chi=1\) 于 \(\mathcal D_P\)，
可以是依赖全部场的任意可测截断，统一有
\[
 e^{-T B_{n,\beta}}\int\chi\,{\mathscr W}\,dU
                         =\operatorname{Tr}e^{-\tau{\bf H}}+o(1).
                                                                  \tag{H4}
\]
尤其允许 \({\bf1}_{\mathcal D_P}\le\chi\le{\bf1}_{\mathcal D_{P_+}}\)
的任意两阈值夹取，\(P_+\ge P\) 可在 \(A\) 后任意固定。
对任意模不超过一的插入量，截断与无截断之间的**绝对差**
在相同归一后仍是 (H3) 的任意负幂。
若另一非负权在整个场空间被
\(e^{\pm o(1)}\,{\bf1}_{\mathcal D_{P_\pm}}{\mathscr W}\)
从上下两向夹住，其中下阈值仍大于 \(1/2\)，(H4) 原样成立。
在同一显式权的非负分解中，各分量的被截质量亦至多 (H3)。
仅在健康域内知道某份原有效权的公式，不能单独控制其域外积分。

特别地，令 \(P_1>P_0>1/2\) 都固定。
先截全部面到 \(\mathcal D_{P_1}\)，再对每隔 \(n\) 格、宽 \(n/4\) 的带内面使用 \(P_0\) 阈值。
这份指示函数夹在 \({\bf1}_{\mathcal D_{P_0}}\) 与 \({\bf1}_{\mathcal D_{P_1}}\) 之间。
跨界面归属用任一固定约定均可，带数随 \(T/n\) 增长不另付代价。

## 3　保留时间格数后的误差

只对 (H1) 的精确权及 \(0\le\chi\le1,\ \chi=1\) 于 \(\mathcal D_P\)，
(H4) 的加性误差还可取
\[
           O\!\left(\beta^{-1/6+o(1)}\right).                      \tag{H5}
\]
仍用实际的 \(\tau=T/(n\beta^{1/3})\) 和 (H2)、(M3)。
这里给出误差账。上文取 \(1/2<P'<\min(1,P)\)，将快慢变量同时限于
\(R\le(\log\beta)^2\)、给定的增量和高斯球内。
对格积分的域外费用上文已估，均比任意负幂小。
反过来，对由自由桥、\(e^{-{\cal V}_\delta}\) 和条件高斯生成的这些变量，
同一组上端保证落在 (S1) 的唯一逆区。
在此域 \(\beta\sum q^2\le C TS y^C(\log\beta)^{2P'}\)，
由 \(P'<1\) 自动满足 (F2) 的补集。故可在两边用同一域比较。

其上 \(r_x\le\delta\mathcal P,\ \|\nabla w\|_2\le\mathcal P,\ \|v\|_\infty\le\epsilon\mathcal P\)。
(S3)、(S6) 的费用为 \(O(\mathcal P\beta^{-1/3})\)，
(S5) 的费用为 \(O(\mathcal P T\epsilon)=O(\mathcal P\beta^{-1/6})\)。
(S7) 和慢卷积行列式的别名可积任意固定阶导数。
(Q1) 中由
\(\beta S\|e\|^2\le T\mathcal P,\ \beta S\|c\|^2\le\mathcal P\)，
费用至多 \(\mathcal P(T r_x^2+\sqrt{T}r_x+r_x)\le\mathcal P\beta^{-1/6}\)。
又由 (Q2)，
\(\delta\sum_j|Q_j-w_j|\le\delta\sqrt T\,\mathcal P\)，
球内势能 Lipschitz 常数为 \(\mathcal P\)，换势能也至多 \(\mathcal P\beta^{-1/6}\)。
这些估计在减去 (M3) 后均可积分，起点体积和有界自由核只损失 \(\mathcal P\)。

最后用同一连续偏差桥耦合，网格内最大振幅
\(\le C\sqrt\delta\log\beta\) 之外的概率为 \(O(T e^{-c(\log\beta)^2})\)，
由布朗反射界和网格并集得到。连续桥球外用 (L1) 的连续版，
离散近似只在 \(R\le(\log\beta)^2\) 内用。
若连续路径超过该球而网格仍在球内，除开大振幅事件，
网格最大值至少为 \((\log\beta)^2/2\)，再用 (L1)。
球内的势能 Riemann 和误差为 \(O(\mathcal P\sqrt\delta)\)。
合计证 (H5)。若外部还夹有 \(e^{\pm o(1)}\) 的指数误差，
或把实际 \(\tau\) 改成它的极限，另计相应精度。

## 4　容许小正幂的时间缩短

在
\[
                \beta^{-1/1000}\le\tau\le C
\]
上，(H3) 仍成立，(H4) 可改为统一的**相对式**
\[
 \frac{e^{-T B_{n,\beta}}\int\chi\,{\mathscr W}\,dU}
             {\operatorname{Tr}e^{-\tau{\bf H}}}
          =1+O\!\left(\beta^{-1/6+o(1)}\,\tau^{-2}\right).          \tag{H6}
\]
取 \(0<\tau\le1\) 验算即可。此节的 \(\mathcal P\) 仍只取总稿所列量，
不把 \(\tau^{-1}\) 藏进来。

* \(T\) 仍有固定正幂下端。FAR 的归一损失里
  \(\mathcal P(1+T(s+\beta^{-1/24}/s))=o(T\beta^{-\gamma}/n)\) 不变。
  SLICE 中所有 \(T\) 上端只用 \(T\le1/\delta\)，(S7) 中时间别名仍有任意固定阶精度。
  (Q3) 的差分平方和还可取 \(\tau\mathcal P\)，故 (Q4) 不变。
* (L1) 的证明对 \(L\ge C'/\tau,\ \delta L\le c_0\) 给
  \(C\tau^{-d/2}L^d e^{-c\tau L}\)。确实大偏差概率为 \(C e^{-cL^2/\tau}\)，
  早段可放 \(c\tau L\) 个完整块，自由核只多 \(\tau^{-d/2}\)。
  因 \(\beta^{-\gamma/2}=o(\tau)\)，(Q4) 的正余项仍可吸收。
  取 \(L_{\rm rad}=\tau^{-1}(\log\beta)^2\)，可删去更大半径至 (Q3) 上端，
  费用小于任意负幂。连续桥同样。
* 在剩下球内，桥每步均值至多 \(C\delta\tau^{-2}(\log\beta)^2\)，
  小于 \(\sqrt\delta\)。空间常值面的上端为
  \(C y^C\delta^2\tau^{-2}(\log\beta)^4=o(\epsilon)\)。
  §2 的健康域证明照用，起点与自由核的多项式损失仍可由高斯尾支付。
* §3 的共同域上，
  \(r_x\le\mathcal P\delta/\tau,\ \beta S\|c\|^2\le\mathcal P\tau^{-3}\)。
  (S3)、(S6) 的损失至多 \(\mathcal P\delta/\tau\)。
  (Q1) 中的误差至多
  \[
       \mathcal P\left(\delta/\tau+\sqrt\delta/\tau^2+\delta/\tau^4\right)
          \le\mathcal P\sqrt\delta/\tau^2 .
  \]
  而 \(\delta\sum|Q-w|\le\mathcal P\sqrt\delta\,\tau\)，
  球内势能 Lipschitz 常数至多 \(\mathcal P\tau^{-3}\)。
  最后的桥内 Riemann 和同样乘一个时间总长 \(\tau\)。
  乘权前的总指数误差于是至多 \(\mathcal P\beta^{-1/6}\tau^{-2}\)。
  将两侧在同一好域直接按指数夹住，得到相对误差，不另乘起点体积。
  好域外是任意负幂的绝对误差，因 \(\operatorname{Tr}e^{-\tau{\bf H}}\ge e^{-C\lambda_0}\)
  同样可吸收。

因此 [HOT (T1)](HOT.md) 的 \(D=3\) 有限部分也适用于 (H6)
内任意 \(\tau\to0\) 的序列，括号内的绝对误差只另乘
\(O(1+\log(1/\tau))\)。此加强只在给定中间格上成立，真实原格若要使用
这一整段区间，还须相应时长上统一精度的回传。
