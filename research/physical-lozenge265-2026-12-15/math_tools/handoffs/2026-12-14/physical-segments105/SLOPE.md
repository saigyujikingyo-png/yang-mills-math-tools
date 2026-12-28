# 小空间真空压强的真导数

写 \(H=\log(1/u),\ \ell=\log H,\ B_{\mathbf a}(H)=b_{\mathbf a}(e^{-H})\)，
\(b_{\mathbf a}\) 用 [PRESSURE (25)](PRESSURE.md) 的四体积减法。
在 (25) 的输入外使用 [第 104 轮的实参响应](../physical-firstaudit104/README.md)
(F8)–(F10) 在原群的版本、[增长时长](../physical-matrixaudit105/LONG_PLUS.md)
的 (G1)–(G8)，以及真实小空间的最低簇结论
[(A1)](../physical-segaudit105/COMPONENTS.md)、[(78)](../physical-irfork105/COLD.md)。
在这些输入下，对预定的正有理空间形状有
\[
  \boxed{\quad B_{\mathbf a}'(H)=
  \frac{\lambda_0(\mathbf a)}{3 c_G^{1/3}} H^{-4/3}
                       +o(H^{-4/3}) .\quad}                       \tag{38}
\]
因而对所有充分小的 \(u\)，
\(b_{\mathbf a}(u)-b_{\mathbf a}(2u)\sim
 (\log2)\lambda_0(\mathbf a) H^{-4/3}/(3c_G^{1/3})>0\)。
所有群用同一个幂。下文先对固定的邻近尺度作差，
再用[最低簇的斜率估计](ROOTS.md)证明真正的导数。
只要加倍差时，无需 ROOTS 及其外部实根定理。

## 1　时间选在矩阵尺度与电分裂尺度之间

令 \(s\in[-1,1]\) 表示 \(H\) 的增量，以下令
\[
       k_0=\lceil H^{1/3}\rceil,\quad p=\lceil\ell^2\rceil,\quad
       k=k_0p,\quad T=n k,\quad \beta=\beta'_m(H+s),\quad
       \tau=k\beta^{-1/3}\asymp\ell^2 .
\]
\(n,m,N\) 如 [BANDS](BANDS.md)，\(H\) 固定后再取 \(N\) 充分大。
保持两形状 \(\mathbf a,2\mathbf a\) 的原历史、全部整格、
路径与阈值不动。各形状的真空归一物理迹在这个时间有
\[
              K_{e^{-H-s}}(k)=\nu+\epsilon_\infty ,              \tag{39}
\]
由 (A1)、(24) 中的下一根严格间隔及 \(K(k_0)=O(1)\)。
这里 \(\nu\) 是矩阵模型的最低能重数，有限盒的**精确**零根
可以少于 \(\nu\)。按 (18) 取普通缝，
\(K_N(k)\ge1\)，故 \(\log K_N(k)=k\log e_0+\log{\cal Z}_k+\epsilon_\infty\)。
只在有限个 \(s\) 和 \(k\) 上选 \(N\) 的共同下界。
对 \(\mathbf a\) 和 \(2\mathbf a\) 取系数 \(1,-1/8\)，
由 (26) 与 (39) 得到
\[
 \begin{split}
 Q(H+s)&= B_{\mathbf a}(H+s)- B_{\mathbf a}(H+s-\log2)/16,\\
 Q(H+s)&= L_{n,N}
   +\frac1k\sum_{\mathbf b=\mathbf a,2\mathbf a}
     \epsilon_{\mathbf b}\big[\log I_{\mathbf b,N}(s)-\log\nu\big]
                          +\epsilon_\infty ,\\
 I_{\mathbf b,N}(s)&=e^{-T B_{n,\beta}(\mathbf b)}
                                {\cal Z}_{k}(\mathbf b; H+s).
 \end{split}                                                       \tag{40}
\]
第二行允许先给定误差 \(H^{-M}\) 再取 \(N\)。
\(L_{n,N}\) 用不截字的 (M3) 定义，所以在 \(s\) 上是常数。
\(\beta\) 由实际单步给出，根据 [RETURN (59) 前的原群核对](../physical-bend104/RETURN.md)
与 (F8)–(F10) 在同一个实邻域有
\(\beta=c_G H(1+o(1)),\quad \beta'=c_G+o(1)\)；
各层无旗正则项在半径 \(c H^{1-1/32}\) 的裸参数盘内，
每个锚点的绝对和至多 \(C H^{-11/10}\)。固定 \(s\) 后的
\(\limsup_N\) 上端一致。这里取原 \(m\) 层而非更细的 \(j\) 层。
其准入与盘宽见 [FIVE](../physical-returnaudit104/FIVE.md) 的同层处理。
所有 \(\epsilon_\infty\) 与 \(o(1)\) 都沿所写的限序使用。

## 2　先把对场不光滑的部分按原坐标单付

在 (40) 的积分中，保留固定面阈值及全部局部项。
令 \(I^0\) 去掉无旗正则部分 \(R_{\rm reg}\)。
取对数后的差 \(\log I-\log I^0\) 的导数满足
\[
       \sup_{|s|\le1}\left|(\log I-\log I^0)'\right|
                    =o(kH^{-4/3}) .                              \tag{41}
\]
确实 \(T n^3=H^{1/3+o(1)}\)，在固定原场坐标下
\[
       \|R_{\rm reg}\|_\infty\le H^{1/3-11/10+o(1)},\qquad
       \|\partial_s R_{\rm reg}\|_\infty\le
                         H^{1/3-11/10-1+1/32+o(1)}.
\]
后式用 Cauchy。局部项截断用固定支集及长度，旗和掩膜在健康域均恒定。
对剩下的对数权 \(\partial_s\) 求导，除标量外逐场至多
\(H^{1/3-1+o(1)}\)。因为每个弦平方至多 \(H^{-1}\ell^{O(1)}\)，
各字系数及各固定阶字长矩均为 \(H^{o(1)}\)，三、四次和 loop 无更大代价。
加 \(R_{\rm reg}\) 后期望之差至多逐场导数上端乘
\(e^{2\|R_{\rm reg}\|_\infty}-1\)，合计得 (41)。
该估计避免正则活动对场变量的可微性要求。

## 3　一起伸缩快、慢坐标

下面构造正函数 \(I^*(s)\) 使
\[
 \sup_{|s|\le1}|\log I^0-\log I^*|=\epsilon_\infty,\qquad
 \partial_s\log I^*=
       \frac{\beta'}{\beta}\tau\,[\,\lambda_0(\mathbf b)/3+o(1)\,] .
                                                                    \tag{42}
\]
在 [SLICE (S1)](../physical-matrixwell105/SLICE.md) 的真实坐标中，
把时层中三根常值向量 \(x\) 及快坐标 \(v=(z,A)\) 同乘
\[
                c=(\beta(s)/\beta(0))^{-1/2}.
\]
点规变及余下的 \(K_f\) 变量均不变。
欧氏坐标每步维数 \(3DS\)，\(S=n^3\prod b_i\)。
故 \(c^{3DST}\) 与 (M3) 中 \(\log(2\pi/\beta)\) 的变化精确相消。
无需微分 \(K_f\) 的分支代表。\(c\) 在下文出现于导数时先视作
自由的正比例变量，记 \(\mathfrak d=\beta\partial_\beta\)
（即坐标被乘以 \(c\)，\(\mathfrak d c=-c/2\)）。

给出具体的固定积分域。用带下标零的记号表示 \(s=0\) 的坐标和参数，
\(w=m(U)^{1/2}x/\delta,\ \delta=(n\beta^{1/3})^{-1}\)。
在 \(s=0\) 的坐标上取
\[
 \|w_0\|_\infty\le\ell^b,\quad
 \|\nabla w_0\|_\infty\le\sqrt{\delta_0}\ell^b,\quad
 \|v_0\|_\infty\le\beta(0)^{-1/2}\ell^{b'} .
\]
此处零指整条路径，不是时间零点。\(b,b'\) 为充分大的固定数。
按 [LONG_PLUS §5](../physical-matrixaudit105/LONG_PLUS.md) 的好段与快高斯上端，
不满足这些条件的相对质量为 \(\epsilon_\infty\)。
具体地，先在 (G5)–(G7) 用 \(K=(\log\beta)^b/4\)
及固定 \(1/2<P'<1\)，全段均好给出前两界，(S4)、(S5) 的高斯尾
给出第三界。对 \(|s|\le1\)，\(w_s/w_0\) 的比例为
\((\beta(s)/\beta(0))^{-1/6}\)，对应两个增量阈值的比例也有界。
所以同一个放大的固定域包括每个 \(s\) 的这些好域。
反向在该固定域由 (Q2) 与路径的有限阶导数，
\(x=O(\delta\ell^{C'}), \ \nabla x=O(\delta^{3/2}\ell^{C'})\)，
直接面弦距至多 \(H^{-1/2}\ell^{C''}\)。
可以先选 \(b,b'\)，后使 \(P_0>C''+1\)，再依 BANDS 依次选
\(D,P_2,P_1\)。\(b,b'\) 用 (G5) 的任意充分大阈值，
不随 \(P_0,P_1\) 增加。所有构形都在 (S1) 的唯一逆域内且
\(\chi=1\)。以上相对质量估计对其余三、四次和 loop 仍成立，
因为全健康域上其绝对总和为 \(H^{-1/6+o(1)}\)。
用该固定域的精确积分定义 \(I^*\)。这一换域仅比较值，不比较导数。

在固定域内，保留原行的截断系数。若 \(m(0)\ne1\)，先用
[SLOW §1](../physical-matrixwell105/SLOW.md) 的统一零点校正，
在逐场对数及下文固定一阶导数中均只产生 \(\epsilon_\infty\)。
(35) 中的三、四次和 loop 在 \(\mathfrak d\) 下仍至多
\(H^{-1/6+o(1)}\)。理由是这些项来自
[PathActions 的 Slot、Atom](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/PathActions.lean#L39-L145)，
无掩膜的乘积逐因子伸缩。空间常值的直接面距离及其伸缩导数至多
\(O(\ell^{C'}(\|x\|_\infty^2+\|\nabla x\|_\infty+\|v\|_\infty))\)，
即 \(H^{-1/2+o(1)}\)，延长搬运字只付长度矩。
Haar 的 (S3) 对数余项及其导数至多
\(\mathcal P(T\|x\|_\infty^2+\|v\|_2^2)=H^{-1/3+o(1)}\)，
因为其逐片一阶项为零，二阶导在稍大图内有同一上界。

### 3.1　快二次项的期望

令 \(A_x=A_{x,k,0}\) 为 (S4) 的 Gram 阵，扭转变量仍是 \(k_j\) 的乘积，
此处该稿的 \(k\) 与时长整数无关。真实快二次项为 \(\frac\beta2 v^*A_x v\)。
除去该项和零阶项 \(\frac\beta2\|R_0(x)\|^2\) 后，
(S5) 的对数余量与它的 \(\mathfrak d\) 导数均为 \(H^{-1/6+o(1)}\)。
可直接对 \(v\) 展开。线性项逐 \(x\) 为零。二阶漏项含
\(R_0(x)\) 或其伸缩导数，两者的逐槽上端均为 \(H^{-1/2+o(1)}\)，
三阶及以上项含三个 \(v\)，伸缩求导不破坏这个零阶数。
乘 \(\beta\) 后合计 \(Tn^3\) 个起点即得。固定阶 Taylor 余式求导只需
多一阶局部群运算，至多多花一个固定字长矩。

快二次项本身的伸缩导数为 \(\frac\beta2 v^*(\mathfrak d A_x)v\)。
在固定球上模至多
\(C\beta\|v\|_2^2\mathcal P\|x\|_\infty=H^{o(1)}\)，
不直接当作小量。给定慢场及群参数，精确条件律与球内
\(\mathcal N(0,\beta^{-1}A_x^{-1})\) 的密度比在 \(1+O(H^{-1/6+o(1)})\) 内。
这是因为 (S3) 中快变量以外的项不影响该比，余下因素已有逐场小量。
球外高斯积分及其固定次矩按选定的 \(b'\) 是 \(\epsilon_\infty\)。
故实期望差为 \(o(1)\)。高斯期望本身为
\[
 \tfrac12\operatorname{Tr}(A_x^{-1}\mathfrak d A_x)
                      =O(\mathcal P(r_x+T r_x^2))=o(1),
      \qquad r_x=\|x\|_\infty.
\]
这里使用 (S6) **证明中**沿射线的一阶原点估计与整段二阶导数上界，
没有对行列式的函数值误差直接求导。

### 3.2　慢项只留下四次势能

保留 \(e=\nabla x,\ c_{\rm mag}=([x_i,x_j])_{i<j}\)。
(Q1) 的逐项估计同样适用于 \(\mathfrak d\)。
具体而言，将 \(x\) 乘 \(\lambda\) 之后，
电项先保留 \(\lambda L_e e+\lambda^2 B(x,e)\)，
磁项先保留 \(\lambda^2 L_c c_{\rm mag}\)。
电项剩余为 \(O_2(\mathcal P r_x^2\|e\|_2)\)，
磁项剩余为 \(O_2(\mathcal P r_x\|c_{\rm mag}\|_2)\)，
在 \(1/2\le\lambda\le2\) 上求一次 \(\lambda\) 导数仍成立。
前者由基点相减后对增量积分，后者由小群交换子的双积分中
显式保留括号。空间翻转的奇次抵消对所有 \(\lambda\) 成立。
磁滤波的误差是四次齐次，动能滤波不依赖 \(\beta\)。
固定域上 \(r_x\le H^{-1/3+o(1)}\)，
\(\beta S\|e\|_2^2\le H^{1/3+o(1)}\)，
\(\beta S\|c_{\rm mag}\|_2^2\le H^{o(1)}\)，
所以 (Q1) 余项及伸缩导数乘公共因子后至多 \(H^{-1/6+o(1)}\)。
主项中动能在本次伸缩下严格不变。
磁项 \(\tfrac{\beta S}2\|c_{\rm mag}\|^2\) 正比于 \(\beta^{-1}\)，
用 (Q2) 换成 \({\cal V}_\delta(w)\) 只差 \(H^{-1/6+o(1)}\)。
两式均为同一次伸缩下的四次齐次项。故
\[
                   \mathfrak d\log I^*
       =\mathbb E_* {\cal V}_\delta(w)+o(1).
\]
快高斯积分后此期望可换成精确自由离散慢桥在权
\(e^{-{\cal V}_\delta}\) 下的期望，限制在固定域的慢部分并保留每份
\(K_f\) 的一次概率投影。
确实 (S3)、(S5)、(S6)、(Q1) 及其上各项在域上对数差为
\(H^{-1/6+o(1)}\)，势能逐场为 \(H^{o(1)}\)。(S7) 与慢滤波的
行列式余项可在 \(T\asymp H^{1/3+o(1)}\) 取任意负幂精度，
因为原符号在非零空间频率的导数及零空间动能符号的固定阶导数
都只需 \(\mathcal P\)。所有共同常数在期望中消去。

### 3.3　不依赖真空能的先验微分

设 \(Z(a)\) 为上一步慢桥的积分，改用 \(e^{-a{\cal V}_\delta(w)}\)，
\(1/2<a<2\)。积分域保留为同一个慢域。作
\(w'=a^{1/6}w,\ \delta'=a^{1/3}\delta\)，
自由核及所有 \(dw_j\) 的归一逐项抵消，势能系数变一。
慢域只改变常数阈值，因 (G5)–(G8) 的好域包含和坏域界，
\[
             \tau^{-1}\log Z(a)\longrightarrow
                      -a^{1/3}\lambda_0(\mathbf b).
\]
任一固定 \(a\) 的极限在 \(|s|\le1\) 上一致。对实凸函数
\(\tau^{-1}\log Z(a)\) 用 \(1\pm\varepsilon\) 的斜率夹逼其在一处的导数，
再令 \(\varepsilon\downarrow0\)，得
\(\mathbb E_*{\cal V}_\delta(w)/\tau\to\lambda_0(\mathbf b)/3\)。
这就证明了 (42)。此处的 \(\log Z(a)\) 只含自由桥底，
没有任意添加随 \(a\) 变化的常数。

## 4　结算

(40)–(42) 在 \(s=0,-\log2\) 作差，因
\(\lambda_0(2\mathbf a)=\lambda_0(\mathbf a)/2\)，给
\[
 Q(H)-Q(H-\log2)=
   \tfrac{15}{16}\frac{\lambda_0(\mathbf a)\log 2}
                {3c_G^{1/3}H^{4/3}}+o(H^{-4/3}).                 \tag{43}
\]
如 (28) 迭代至 \(H/2\)，得到本页开头的加倍结论。
同理，(40) 里去掉 \(\epsilon_\infty\)、以 \(I^*\) 代 \(I^0\)
且保留 \(\log I-\log I^0\) 的函数，具有一致的斜率
\(\tfrac{15}{16}\lambda_0(\mathbf a)/(3 c_G^{1/3}H^{4/3})+o(H^{-4/3})\)。
按 [ROOTS](ROOTS.md) 选一个固定幂的小步来读出真实 \(Q'\)，之后仍需
\(16^{-j}\) 的同一迭代，才得到 (38)。
