# 只用两只有限普通盒，所需长宽比按对数增长

这是本轮在原裸作用上的直接判据。采用 [DISK](DISK.md) 的同一张表。
取 \(X\to\infty,\ Y=\log X\)，每个 \(X\) 固定一个 \(L=L(X)>1\)，只要求
\[
                            L/\log X\longrightarrow\infty .
\]
例如取 \(m=\lceil(\log X\cdot\log\log X)^{1/4}\rceil,\ L=m^4\)。
在整段 \(0\le x\le X\) 只用这一对形状，写
\[
 \begin{split}
 h&=(\log L)/4,\quad
 R(x)=\frac{\log Z(Lu,u,u,u)-F(x+h)}{L-1},\\
 Q(X)&=\sup_{0\le s\le X}\int_0^s R(x)\,dx,\qquad u=u_0e^x.
 \end{split}
\]
\(R\) 保留符号。下列任一项都给出原指定支撑相的共同正隙，
\[
 \boxed{\quad
 \begin{array}{ll}
 \text{甲}&\displaystyle\liminf_{X\to\infty}Q(X)/\log X\le .27029 ,\\[3pt]
 \text{乙}&\displaystyle Q(X)\le(c+o(1))\log X,\quad c<3/4,\quad
      \int_0^X R_+(x)\min(1,R_+(x))\,dx=o(\log X)
                     \quad\text{沿同一列}.
 \end{array}\quad}                                                \tag{B1}
\]
\(Q(X)\) 可以用 \(\int_0^X R_+\) 上控。
旧的[有限盒 (75)–(77)](../physical-pressure91/FINITE.md) 用
\(L\gg X\) 逐点恢复 \(b\) 后在整段积分。这里允许 \(L\gg\log X\)
（本文 \(\gg\) 在这两处表示比值趋于无穷），不声称能在整段按该精度恢复 \(b\)。
对较大 \(L\) 和额外的稀疏假设，旧方法配合 [MIXED](MIXED.md) 仍有更高的乙类门槛。
若只用固定 \(L\)，[COST (16)](../physical-pressure91/COST.md) 仍可用，其归一化门槛为
\((1-\log L/(L-1))/4\)。

## 1　同体积差与超出常数的热能

假定没有共同正隙，沿一列 \(Q(X)=O(Y)\)。
令
\[
 p_L=\tfrac14-\tfrac{h}{L-1},\quad
 W_L(x)=F(x)/4-\tfrac1{L-1}\int_0^h F(x+t)\,dt,\quad
 D_L(x)=M(x)-\frac{\log K(x)-\log K_L(x)}{L-1}.
\]
\(W_L,D_L\) 为 [BALANCE (3)](../physical-pressure91/BALANCE.md) 的
\(W_L,\Phi_L\) 分别除以 \(L-1\)。直接有
\[
   W_L'=R-D_L,\quad 0\le W_L\le F/4,\quad
   0\le D_L\le M\le D_L+F/(L-1),\quad D_L\ge D_\ell
          \quad(1<\ell\le L).                                    \tag{B2}
\]
单调性由热对数的凸性得到。故
\(\int_0^X D_L\le Q(X)+F(0)/4=O(Y)\)。
由 [BALANCE (5)](../physical-pressure91/BALANCE.md) 的比较，
\[
                  F(x)\le C Y\qquad(0\le x\le X/2).             \tag{B3}
\]
核对一致性时，常数强迫取 \((Q(X)+F(0)/4)/p_L\)，\(p_L\to1/4\)；
在 \([X,X+h]\) 用表上的 \(F(s)\le C e^{2s}\le C e^{4s-2X}\)。
此上端的 \(C\) 与 \(L\) 无关，后一个指数函数恰满足齐次积分式。
因积分算子在常数上的系数 \(4h/(L-1)<1\)，正部最大值比较给出 (B3)。

设 \(B=C Y/(L-1)=o(1)\)，在 \([0,X/2]\) 有
\[
         \int(M-B)_+\le C'Y,\qquad
         \int(b-C_1B)_+\le C'Y .                                 \tag{B4}
\]
第二式用 [LINEAR (L3)](LINEAR.md) 取 \(\eta=1/2\)。
长度三的热能积分至多 \(3B+\int_{x-3}^x(M-B)_+\)，
初段单独支付，几何卷积核可积。这里没有从 \(D_L\) 直接推出 \(\int b=O(Y)\)。

## 2　热能小的区段

以下给出一个只在热能与邻近压力小时使用的可微量，做法与
[第 91 轮 RATIO](../physical-entropy91/RATIO.md) 相通。
固定任一 \(c>2\)，存在固定 \(\tau,\delta_0\in(0,1)\)、固定 \(\ell>1\)
和一个依赖普通能谱的函数 \(N(x)\)，满足
\[
 \begin{split}
 |N(x)-F(x)|&\le C_c(M(x)+b(x)),\\
                   N'(x)&\le cD_L(x)                              \tag{B5}
 \end{split}
\]
第二行只需在 \(M(x)+b(x)+b(x+\log\tau)\le\delta_0,\ L\ge\ell\)
的点几乎处处使用。

**证明。** 在空间三根轴上逐一用
[横轴 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md)，左端为 \(\tau\)，
两轴无穷的线性项照原式扣去。加上热时长的单位变化，有
\[
        -w_i'\le(3/(1-\tau)-1)w_i+C_\tau b(x+\log\tau).
\]
每根轴的补偿 \(g(1)\) 至多 \(\tau^{-3}b(x+\log\tau)\)，
且 \(g\) 非减凹，故 \(g'(1+)\le g(1)/(1-\tau)\)。
沿同时伸缩方向的有序根微分和半时间迹求和可照
[KINETIC 第 1 节](../physical-pressure91/KINETIC.md)。

固定一个小数 \(a>0\)，置
\[
 f(w)=\int_w^\infty e^{-s}(1-a/s)_+\,ds,\qquad
           N=\log \left[\sum_i f(w_i)/f(0)\right].
\]
\(f(0)\uparrow1\) 当 \(a\downarrow0\)，且
\(f(0)e^{-w}\le f(w)\le e^{-w}\)。
函数 \(e^w f(w)\) 在 \(w\ge0\) 上导数绝对值至多 1，
所以 \(0\le N-\log K\le M/f(0)\)，得到第一行。
第二行只需热平均中 \(w_i\ge a\) 的部分，因为
\[
 N'\le
 \frac{3/(1-\tau)-1+C_\tau b(x+\log\tau)/a}{f(0)}
          \,{\mathbb E}_1[w_i{\bf1}_{w_i\ge a}].
\]
这里 \({\mathbb E}_1\) 用 \(e^{-w_i}/K\)。
令 \(d=\ell-1\)，则
\[
 \begin{split}
 e^{d D_\ell}-1
 &= {\mathbb E}_1[e^{-d(w_i-M)}-1+d(w_i-M)]\\
 &\ge d\,[1-M/a-1/(da)]\,
          {\mathbb E}_1[w_i{\bf1}_{w_i\ge a}].
 \end{split}
\]
又 \(D_\ell\le M\)，左边至多 \(d e^{dM}D_\ell\)。
先选 \(\tau,a\) 充分小，再选 \(d\) 充分大，最后取 \(\delta_0\) 充分小，
就得到任给 \(c>2\) 的 (B5)。

## 3　选择分段和控制端点

固定 \(h_0>10+|\log\tau|+|\log\min v|\)，其中 \(v\) 取 [TESTS 第 1 节](TESTS.md)
的阶梯。在整数 \(0\le j<\lfloor X/3\rfloor\) 上令
\[
                   A_j=\int_{j-h_0}^{j+1+h_0}(b+M).
\]
负坐标处只用同表固定初段。由 (B4) 和固定重叠度，
\(\sum_j(A_j-C_2B)_+\le C_3Y\)。
取 \(t_X=\max(\sqrt B,1/Y)\)，对
\(t_X\le\delta\le\sqrt{t_X}\) 按 \(d\delta/\delta\) 平均，
得到某个 \(\delta\) 使
\[
 \mathcal B=\{j:A_j>\delta\},\qquad
        \delta\#\mathcal B=o(Y),\qquad \sum_{j\in\mathcal B} A_j=O(Y).
                                                                    \tag{B6}
\]
具体地，平均前的分子
\(\int_{t_X}^{\sqrt{t_X}}\#\{A_j>s\}\,ds\le C_3Y\)，分母趋于无穷。

把 \([j,j+1]\) 称为相应的单位段。
在 \(j\notin\mathcal B\) 的段上，包括两个端点，有
\[
      b(x)+b(x+\log\tau)+M(x)\le C\delta,\qquad
      |H(x)/\alpha-F(x)|\le C\delta .                              \tag{B7}
\]
此处 \(H\) 取 [DISK 第 3 节](DISK.md) 的固定阶梯。
对 \(b\) 用向后长度一的积分上端。对 \(M\) 用
\(d M\le W\)（此处 \(d=1-r\)），而
\(W=G(r,x)-F(x)+d b(x)\)。
由 [伸盒](../physical-seed89/THREE.md) 有
\(G(r,x)\le F(x+\log r)+(r^{-3}-1)b(x+\log r)\)，
且 \(F'=4(b-M)\)。这也控制 \(H\) 中的 \(W\) 和 \(L_b\)。
因此 (B5) 在所有这些段上可用。

还需一个对累积端点误差的估计。若 \(s\) 遍历上述两类单位段切换的整数端点，
并允许再添至多两个任意端点，则
\[
            \sum_s |W_L(s)-p_LF(s)|=o(Y).                         \tag{B8}
\]
当 \(h\le X/8\) 时，每个误差至多
\(\frac{4h}{L-1}\int_s^{s+h}(M+b)\)。
这些段重叠度至多 \(h+4\)。
由 (B4) 及 (B6)，总误差至多
\[
       C\frac{h}{L-1}\big[(h+4)Y+hB(2\#\mathcal B+2)\big]=o(Y).
\]
当 \(h>X/8\) 时，由
\(0\le F(s+t)\le F(s)+6 e^{2t} b(s)\)（[KINETIC 第 1 节](../physical-pressure91/KINETIC.md)）
和 (B3)，每个误差至多 \(C Y(h/L+1/\sqrt L)\)，即使按 \(X+2\)
个端点支付也是 \(o(Y)\)。

## 4　两个导数界的拼接

选一段最长的连续 \(j\notin\mathcal B\) 区段。因 \(\delta\ge1/Y\)，
其长度至少 \(X^{1-o(1)}\)。在该段上 \(\int\Phi_\ell\le C_\ell Y\)
由 (B2) 得到。由 [COST (19)](../physical-pressure91/COST.md) 和 (B3)，
无共同隙时该段上有一点 \(s\le X/3\) 满足
\[
                              F(s)\ge(1-o(1))Y.                   \tag{B9}
\]

对 \(j\in\mathcal B\) 的段用 \(P_1=H/\alpha\)，由 (D4) 有
\(P_1'\le q b\)。精确恒等式
\[
               R=(L b+\log K_L-F(x+h))/(L-1)
\]
及 \(0\le\log K_L\le F(x)\) 给
\[
 \int_{\bigcup_{j\in\mathcal B}[j,j+1]} |R-b|=o(Y).              \tag{B10}
\]
确实在这些段上
\(|R-b|\le C[B+b/\sqrt L]\) 由 (B3) 和上面的 \(F(x+h)\) 界得到，
再用 (B6) 即可。

对其余段取 \(p\in(4/3,q]\) 固定，设
\[
   c_L=p/(1-p\,p_L),\qquad
               P_0=\frac{N+c_L W_L}{1+c_Lp_L}.
\]
因 \(p_L\to1/4\)，\(c_L\) 最终大于某个固定 \(c>2\) 且有界。
用该 \(c\) 从第 2 节开始选择参数。由 (B2)、(B5)，
\(P_0'\le p R\)。
在每次切换的端点，\(P_0,P_1\) 都与 \(F\) 相差
\(O(\delta)+O(|W_L-p_L F|)\)，由 (B5)、(B7) 得到。
初点若用 \(P_1\)，其值是固定常数；终点 \(s\) 取 \(P_0\)。
将从 0 到 \(s\) 的各段分别积分后相加，
全部切换误差由 (B6)、(B8) 合计为 \(o(Y)\)。由 (B10)，
\[
       F(s)\le p\int_0^s R
              +(q-p)\!\int_{[0,s]\cap\bigcup_{j\in\mathcal B}[j,j+1]} R
              +o(Y).
\]
取 \(p=q\) 和 (B9) 得到 \(Q(X)\ge(q^{-1}-o(1))Y\)，由 (T1) 证明甲。
在乙中，第二项的积分上端为 \(o(Y)\)。
事实上该集合长度至多 \(\#\mathcal B\)，若只用 \(R_+\) 的稀疏条件，
需在 (B6) 中**同时**让 \(\delta\) 下降足够慢。具体操作是把原来的
\(t_X\) 放大至
\[
  \max\left(t_X,\sqrt{Y^{-1}\int_0^X R_+\min(1,R_+)}\right)=o(1).
\]
仍有 (B6)–(B10)。在 \(R_+\le\delta\) 上支付 \(\delta\#\mathcal B=o(Y)\)，
其余支付 \(\delta^{-1}\int R_+\min(1,R_+)=o(Y)\)。
令 \(p\downarrow4/3\)，得到 \(Q(X)\ge(3/4-o(1))Y\)，证明乙。

## 5　原格读取

若 \(L=m^4\)，同一裸参数上取
\((m^4n,n,n,n)\) 和 \((mn,mn,mn,mn)\)。四体积完全相同，所有共同体积项相消。
固定 \(X,m\) 后先按原提取得到同一张普通实表，随后沿 \(X\) 增长。
在已有[尺度律](../physical-renorm91/SCALING.md)及
[热端锚点 (46)–(48)](../physical-pressure91/GAUGE.md) 的前提下，也可固定原参考盒，
把 \(R(x)\) 写成 \((j_m^+-\mathcal T_m(x))/(m^4-1)\)。
这样只读两盒的总面期望差。上文没有把 \(m\) 的增长同细化格距共同取极限，
也没有把正裸位移的热端锚点外推为负位移的冷端上端。

## 6　同一空间的三个热时长，不需要原函数上确界

同样假设 \(L=L(X),\ L/\log X\to\infty\)。可只测
[POWER (P1)](POWER.md) 的 \(\mathcal D_L\)，或测 (B2) 的 \(D_L\)。
令 \(T_L(X)=\int_0^X D_L\)。
以下任一项给出共同正隙，
\[
 \begin{array}{ll}
 \displaystyle\liminf_{X\to\infty} T_L(X)/\log X\le .02029 ,\\[3pt]
 \displaystyle T_L(X)\le(c+o(1))\log X,\quad c<1/2,\quad
       \int_0^X D_L\min(1,D_L)=o(\log X)
                                \quad\text{沿同一列}.
 \end{array}                                                       \tag{B11}
\]
两行各处均可将 \(D_L\) 换成更大的 \(\mathcal D_L\)。
这些检验只用非负量，输入中不包含 \(F\) 的上端。

**证明。** 写 \(\kappa=q^{-1}-1/4\)。由 (D4) 与 (V2) 的证明，
\[
      P=H/\beta-F/4\ge c' F,\qquad P'\le M, \qquad
           c'=\min(\kappa,\delta_{\rm V}/\beta)>0,
\]
其中 \(\delta_{\rm V}\) 取 [VARIANCE](VARIANCE.md) 的固定常数。
沿 \(T_L(X)\le C_4Y\) 的一列，先证明 \(F\le C_5 Y\) 在 \([0,X]\)。
选固定 \(c' C_5>C_4+1\)。若不成立，令 \(T\) 为首次达到
\(F=C_5Y\) 的点。在 \([0,T]\) 上取 \(B=C_5Y/(L-1)=o(1)\)。
由 (B2) 有 \(M\le D_L+B\)，因而 (B4) 对 \([0,T]\) 成立。
取 \(c=3\) 使用 (B5)–(B7)，只分那些右侧扩大 \(h_0\) 后仍在 \(T\)
以前的单位段，剩余末段长度至多 \(h_0+1\)，整段并入 \(\mathcal B\)。

在 \(\mathcal B\) 上用 \(P'\le D_L+B\)，其余用
\((\kappa N)'\le3\kappa D_L\le D_L\)。切换时两量与 \(\kappa F\)
的差均为 \(O(\delta)\)，由 (B5)、(B7) 成立。终点按 \(P\) 取值。
于是
\[
             c'C_5Y\le P(T)\le C_4Y+B(\#\mathcal B+h_0+1)+o(Y)
                                   \le C_4 Y+o(Y),
\]
矛盾。这里 \(B=o(\delta)\) 由选择 \(t_X\) 得到。
若整段长度不足 \(h_0+1\)，直接对 \(P\) 积分即可。

因此可以在 \([0,X/3]\) 重用 (B4)–(B7) 和 (B9)。
上述两量拼到 (B9) 的 \(s\)，得
\(\kappa(1-o(1))Y\le\kappa N(s)\le T_L(X)+o(Y)\)，证明第一行。
第二行取任意 \(c_1>2\) 代替 3。
在 (B6) 中令 \(t_X\) 再至少为
\((Y^{-1}\int_0^X D_L\min(1,D_L))^{1/2}\)。
在 \(\mathcal B\) 上的 \(\int D_L=o(Y)\)，同第 4 节末尾；
于是 \(\kappa(1-o(1))Y\le c_1\kappa T_L(X)+o(Y)\)。
令 \(c_1\downarrow2\)，证毕。
