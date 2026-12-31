# 保留任意高概率输入后的空间计数

[SPARSE (40)](SPARSE.md) 的正系数方法能消掉相反的能量权。
若只想用短时 \(t\) 和中心 \(R\)，还要排除一种可能，
即所用的大乘积完全来自初端稀有的热态。
下面构造一个模有共同上端、同时没有低次项的检验。
空间相容性沿用 (39)。对每个给定的 \(R\) 先取原细化。

## 1　任意删行

取 \(0<g_0<g_1<g\) 及同一支撑相在 \((0,g_0)\) 的正窗。
用 (34) 及 SPARSE 的次数和位置约定，令
\(u_x=(\theta V_x)\tau_{r e_0}V_x,\ |u_x|\le1,\
\mathbb E u_x\ge c=c_1 e^{-g_0 r}>0,\ c\le1\)。
\(r\) 固定但可预先取大。\(D_0=5m^2,\ M=m^3\)。

在热谱上取指标集 \(S\)，可含部分简并方向。令
\(\nu_v(i)=e^{-v E_i}/Z_R(v)\)，在空的对向长弧插入与转移可交换的
投影 \(P_S\)，所取的线性泛函记为 \(\mathbb E_S\)，分母仍为 \(Z_R(R)\)。
对任意支撑在原来宽 \(b=2w+r<R/2\) 的时间带内的实读数 \(f\)，有
\[
     |\mathbb E_S f-\mathbb E f|
                         \le\sqrt{\nu_R(S^c)}\,\|f\|_\infty .        \tag{52}
\]
确实，用带核 \(B_f\)，把补项写成 \(P_{S^c}e^{-RH/2}\)
与 \(e^{-(R/2-b)H}B_f\) 的迹配对。后者平方和至多
\(Z_R(R)\|f\|_\infty^2\)，由同一原格圆的两份带插入取模直接得到。
这个论证不要求 \(\mathbb E_S\) 是概率。另一方面，(35) 的逐表公式给
\[
      \mathbb E_S\prod_{x\in I}u_x
        ={1\over Z_R(R)}\sum_{i\in S,j} e^{-(R-2w)E_i}
                                      |B_I(i,j)|^2e^{-r\omega_{ij}}\ge0 .
\]

## 2　有界的高次检验

取整数 \(L\) 充分大且 \(L(D_0+1)/M\le c/16\)。依次从仍可选的点中
均匀取一点，删除它和全部邻点，共选 \(L\) 次。
在给定原构形和点后，独立抽取符号 \(\sigma_i=\pm1\)，均值为 \(u_{x_i}\)。
若全网平均 \(\bar u\ge c/2\)，每步抽点前的符号条件均值至少
\(c/2-c/8=3c/8\)，因为被删除的点数不超过 \(cM/16\)。
由有界差的条件 Hoeffding 估计，
\[
  f(\sigma)={\bf1}_{\{\sum_{i=1}^L\sigma_i\ge cL/4\}},\qquad
  \mathbb E f\ge {c\over2}(1-e^{-c^2L/128}).
\]
这里 \(\mathbb P(\bar u\ge c/2)\ge c/2\)，只用真实圆的单词均值。
均匀公平符号下此事件的概率至多 \(e^{-c^2L/32}\)。

记 \(\widehat f_I\) 为按均匀测度归一的 Walsh 系数，
\(\theta_0=c^2/(2^{14}\log(e/c))\)。每个系数模至多 \(e^{-c^2L/32}\)，且
\(\theta_0\log(e/\theta_0)<c^2/64\)。故删掉所有次数小于
\(\theta_0 L\) 的项，所删多项式的上确界至多
\((1+L)e^{-c^2L/64}\)。对留下的多项式，在给定原场下积分全部抽点和符号，
得同带读数 \(G\)。充分大 \(L\) 时
\[
 \|G\|_\infty\le2,\qquad
 \mathbb E G\ge c/4,\qquad
 \operatorname{Re}\mathbb E_S G\ge c/8
                    \quad\text{若 }\nu_R(S^c)\le(c/16)^2 .         \tag{53}
\]

对任意预定的 \(k\) 个抽点时标，取得某个有序表的概率至多 \((2/M)^k\)，
这是逐次条件上端。按 Parseval，
\(\sum_{|I|=k}|\widehat f_I|\le\sqrt{\binom Lk}\le(e/\theta_0)^{k/2}\)
当 \(k\ge\theta_0 L\)。
于是某个整数 \(\theta_0 L\le k\le L\) 满足
\[
 \boxed{\quad
 \sum_{I\ {\rm 相容有序}\ k\ {\rm 表}}\mathbb E_S\prod_{x\in I}u_x
                  \ge M^k\left({\sqrt{\theta_0/e}\over4}\right)^k
                  \ge M^k e^{-k g_1 r} .\quad}                    \tag{54}
\]
否则按逐表非负性，(53) 左端至多 \(\sum_{k\ge\theta_0L}2^{-k}<c/8\)。
最后一式在预选 \(r\) 足够大时成立，因为根号项的负对数为
\(g_0 r+O(1+\log r)\)。这里必须保留二范数带来的平方根。
选择 \(S\) 之后才选 \(k\)，(43) 同时适用于所有这些表。

## 3　只用初端和短端

固定足够小的 \(a_0>0\)，取
\(L=\lfloor a_0\min(m,M e^{-g_1t})\rfloor\)，
例如 \(a_0=\min(c/256,e^{-6})\)。令 \(2r\le t\le R\)。
写 \(\alpha_i=\sqrt{\nu_t(i)/\nu_R(i)}\)。当 \(L\) 充分大时
\[
 \boxed{\qquad
 \nu_R\{\log(\nu_R/\nu_t)>2\theta_0 L\}>(c/16)^2 .\qquad}          \tag{55}
\]
反设不然，取大括号的补集为 \(S\)。按 (54) 选 \(k\)，记 \(n=M^k\)。
用 Hölder 将 (54) 的 \(r\) 换成 \(t/2\)，总质量用 \(\sum\kappa\le n\)。
由 [ROW (37)](ROW.md) 和 (43)
\[
  e^{-\theta_0 L} n e^{-kg_1t/2}
  \ \le\ \sum_{i,j}\kappa_{ij}\alpha_i e^{-t\omega_{ij}/2}
  \ =\ \operatorname{Tr}(Q\sqrt{\nu_t})/\sqrt{Z_R(R)}
  \ \le\ 2\sqrt{n\, k!}.
\]
然而 \(M e^{-g_1t}\ge e^6 k\) 且 \(k\ge\theta_0 L\)，矛盾。
此处 \(Q\) 不删任何跃迁。

令
\[
  D_+(t)=D(\nu_R\Vert\nu_t)=S_R(t)-S_R(R)+(R-t)S_R'(R).
\]
(55) 对 \(\alpha_i^2-1-\log\alpha_i^2\) 积分给
\(D_+(t)\ge(c/16)^2(2\theta_0 L-1)\)。
因此 (45) 的整个范围可只用 \(D_+\)。
\(0<t<2r\) 用 \(D_+\) 的单调性。
在 [EXTREMES §2](EXTREMES.md) 的小信号范围则用 \(D_+\ge H_2\)。
合并得对任意固定 \(0<\epsilon<1\)，在同一存在低窗的假设下
\[
 D_+(t)\ \ge c_{g,\epsilon}
        \min\{R^{1-\epsilon},R^3 e^{-gt}\}\min\{1,(R-t)^2\},
                    \qquad 0<t\le R.                               \tag{56}
\]
确实，空间网格指数可另选 \(\epsilon'>0\) 足够小，
使 \(1-\epsilon'>1-\epsilon\) 且
\(3\epsilon'<(2+\epsilon)(g-g_1)/g\)。
在 \(t=(2+\epsilon)\log R/g\) 两项已满足所需比较，往两边分别用单调性
及 \(e^{(g-g_1)t}\) 的余量。若 \(M e^{-g_1 t}\) 不超过固定常数，
\(t\) 至少是正倍数的 \(\log R\)，(51) 的证明可吸收对数及相应固定常数。

这一论证没有将 \(\nu_R\) 及 \(\nu_t\) 的近似相同逐态假设为输入。
(55) 只给正概率，未给趋于一。
