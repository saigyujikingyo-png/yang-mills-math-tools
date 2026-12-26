# 对尺度先积分，压力平均值本身有严格余量

沿用[截断热根](../physical-seed89/CLIPPED.md)与
[同一实表的压力变量](../physical-superlinear90/SCALE.md)。
记 \(U=u_0 e^x,\ b(x)=U^4P(\infty,U,U,U),\ I(X)=\int_0^X b(x)\,dx\)。
以下结论不要求压力超出 \(3/(4x)\) 的正部积分小。
若一张相容第二层表满足
\[
 \boxed{\quad b(x)=O(1/x),\qquad
        \liminf_{X\to\infty}\frac{I(X)}{\log X}
                          <\frac34+10^{-17},\quad}                 \tag{P1}
\]
则原提取的所有指定支撑相有共同正隙。
尚未由实际的 Wilson 轨道推出这个上端。

证明采用[四次分轴插值](../physical-superlinear90/CURVATURE.md)的思路。
这里只需要某个非负的平均曲率，允许它随终点 \(X\) 改变。
以下用十进制写出的有限小数均按有理数读取。

## 1　平均及异常区间

反设没有共同正隙。取 \(\varepsilon=10^{-17}\)，沿
\(I(X)\le(3/4+\varepsilon)\log X\) 的一列。
写 \(K(x)=\mathscr Z(U;U^3),\ F(x)=\log K(x)+b(x)\)，
\(w_i(x)=U E_i(U^3)\)，\(M(x)=\sum_i w_i e^{-w_i}/K(x)\)。
由[上轮 (83)–(84)](../physical-seed89/CLIPPED.md)
\[
 \log x-O(1)\le F(x)\le\tfrac43 I(x)+O(1).
\]
取 \(\rho=x^{-1/5}\)，
\(W=\sum_i e^{-(w_i-\rho)_+}\)，
\(d=((2+C_0\rho)KM-W')/W\)，
\(\Delta=\log(W/K)\in[0,\rho]\)。由[真实热根的导数 (90)](../physical-seed89/ENDPOINT.md)
与[同一四轴配分导数](../physical-seed89/CROSSING.md)，几乎处处有
\[
 \begin{split}
 Wd&\ge\sum_{w_i>\rho} e^{-w_i}|w_i'+2w_i|,\qquad d\ge0,\\
 F'&=4(b-M),\\
 (2\log W+F)'&=4b-2d+O(\rho M),\\
 6M&=4b+d-(b-\Delta)'+O(\rho M).
 \end{split}                                                       \tag{P2}
\]
\(\int_1^\infty\rho M<\infty\) 因 \(\int_1^X M=O(\log X)\)。
从足够大的固定起点到 \(X+2\)，上式积分给
\[
   \int d\le2\varepsilon\log X+O(1),\qquad
   \int M\le(1/2+\varepsilon)\log X+O(1).                         \tag{P3}
\]
确实 \(2\log W+F\ge3\log x-O(1)\)。延长两单位的 \(I\)
只加 \(O(1/X)\)，不要求 \(M,d\) 在该小段已有点态界。

令
\[
 \begin{split}
 J(x)&=\int_{x-1}^{x+1/4}d(v)\,dv,\\
 L(x)&=b(x-1)+\int_{x-1}^{x+1/4}(b(v)+M(v))\,dv .
 \end{split}
\]
由 (P2) 末式积分，把 \(O(\rho M)\) 吸收到左边，得到
\(L(x)\le J(x)+o(1)\)。这里 \(b=O(1/x),\ 0\le\Delta\le\rho\)
已足够。取 \(\gamma=10^{-30}\)，\(x_0\) 固定且足够大，
保留
\[
 \mathcal E=\{x\in[x_0,X]:J(x)\le\gamma\},\qquad
 \mathcal B=[x_0,X]\setminus\mathcal E.
\]
可令 \(\mathcal E\) 上 \(L\le2\gamma\)。由 Fubini，
\[
 \begin{split}
 \int_{x_0}^X J&\le 2.5\varepsilon\log X+O(1),\qquad
 \int_{x_0}^X L\le3\log X,\\
 |\mathcal B|&\le(2.5\varepsilon\log X+O(1))/\gamma,\qquad
 \int_{\mathcal B} L\le (2.5\varepsilon+o(1))\log X.              \tag{P4}
 \end{split}
\]
最后一式先固定 \(\gamma\)，在 \(\mathcal B\) 上对
\(L\le J+o(1)\) 积分。即使 \(\varepsilon/\gamma\) 很大，
\(|\mathcal B|/\log X\) 仍有固定上端。

## 2　局部矩形的热权与曲率

记 \(\mathcal F(\mathbf l)=(\prod l_i)P(\mathbf l)\)，
\[
 G_X(l)=\frac1{\log X}\int_{\mathcal E}
     [\mathcal F(Ul_1,\ldots,Ul_4)-F(x)]\,dx .
\]
对 \(0\le s\le.01\)，有
\[
        |G_X(e^s\mathbf1)-s|\le 12\varepsilon+o(1).              \tag{P5}
\]
全段积分是 \(\int_0^s(F(X+v)-F(x_0+v))\,dv\) 除以 \(\log X\)。
由第 1 节在 \(X+v\) 的上下端，
\(F(X+v)/\log X\in[1-o(1),1+4\varepsilon/3+o(1)]\)。
丢掉的积分由 \(|F(x+s)-F(x)|\le4L(x)\) 和 (P4) 支付。

以下 \(l=(t,\mathbf x)\in[e^{-1},e^{1/4}]^4\)，
\(z_i=t U E_i(U\mathbf x)\)，\(K_l=\sum_i e^{-z_i}\)。
逐轴用真空首指数上控 \(\mathcal F\) 的上行增量。
从最小等边盒到 \(l\)，再从 \(l\) 到最大等边盒，全部压强均以
\(P(\infty,Ue^{-1},Ue^{-1},Ue^{-1})\) 上控。
每段乘上该次体积差，再对改变的边求和。故任一方向比较的上行费用至多
\(e^5 b(x-1)\)，相同上端也控制 \(t U B(U\mathbf x)\)。
由 (P2) 的 \(F'\) 得
\[
 |\mathcal F(Ul)-F(x)|\le150L(x),\qquad
 |\log K_l-\log K(x)|\le301L(x).
\]
对 \(x\in\mathcal E\) 即有 \(|K_l/K(x)-1|\le310L(x)\)。
若 \((t/2,\mathbf x)\) 也在所述区间里，
\[
   \frac1{K(x)}\sum_i(e^{-z_i/2}-e^{-z_i})\le620 L(x).
\]
特别地，对于下面使用的 \(l\in[1,1.0075]^4\) 和
\(l=e^s\mathbf1,\ -.004\le s\le.012\) 均成立。于是
\[
 \widetilde M(x,l)=\frac1{K(x)}\sum_i z_i e^{-z_i}\le1240L(x),
 \qquad
 \widetilde Q(x,l)=\frac1{K(x)}\sum_i z_i^2e^{-z_i}\le4960L(x).      \tag{P6}
\]
用了 \(z^j/(e^{z/2}-1)\le2^j j!\) 对 \(j=1,2\) 的版本。
第一轴二阶导正好给热方差，
\[
 \left| t^2\partial_{tt}\mathcal F(Ul)-\widetilde Q(x,l) \right|
   \le10^7 L(x)^2 .                                               \tag{P7}
\]
确切地，二阶矩乘 \(K(x)/K_l\)，减去一阶矩乘同一因子后的平方。
在 \(\mathcal E\) 积分再除 \(\log X\)，(P7) 的费用至多
\(6\cdot10^7\gamma\)。每个有限 \(X\) 上可对积分按热谱求导，
使用正紧盒的更短热时长控制。

## 3　量纲相同的有序根

取 \(l\in[1,1.0075]^4,\ V=x_1x_2x_3\)，
\(s_0=\frac12\log(V/t)\)，则
\[
           s_-:=-.004\le s_0\le s_+:=.012 .
\]
略写 \(w_s=w_i(x+s)\)，\(w_*=w_i(x+s_0)\)，\(z=z_i\)。
由[双向角度比较](../../2026-12-12/physical-thermal85/ROOTS.md)
逐轴使用左端 \(U x^{-1/8}\)，其加性误差满足
\(U g(Ux^{-1/8})=O(x^{-5/8})\)，由 \(b=O(1/x)\) 及压强单调。
每根乘性比率是新旧边较大比乘 \(1+o(1)\)。因此对有序编号有
\[
 (1-o(1))e^{2s_-}w_{s_-}-o(1)
           \le (V/t)z\le (1+o(1))e^{2s_+} w_{s_+}+o(1).           \tag{P8}
\]
其理由是逐轴伸长时能量乘空间体积几乎不减。
所有加性及相对误差均随 \(x\to\infty\) 一致，允许重根和交叉。

设 \(\delta=10^{-20}\)，\(f(z)=z^2e^{-z}\)。
当 \(z,w_*\) 同大于 100 或同小于 \(\delta\) 时，
直接丢二者的 \(f\) 项。按 (P6) 前的半时长费用，
这些项在 \(\mathcal E\) 上积分、逐点除 \(K(x)\)、再除 \(\log X\)
的总损失小于 \(10^{-13}\)。具体上端为
\[
    2\cdot620\cdot3\,(2\cdot100^2 e^{-50}+2\delta).
\]
其余编号中 \(z,w_s\) 在整个 \(s\in[s_-,s_+]\) 上均在
\([\delta/2,107]\) 中，两两比值至多 1.07。
事实上粗双向比率至多 \(e^{4\cdot.016}(1+o(1))<1.07\)，
且所留两对象中至少一个 \(\ge\delta\)，至少一个 \(\le100\)，
故统一加性误差最终可吸收。

在 \(z\) 与 \(w_*\) 间任取 \(v\)，则
\(w_s-v\le7\)。若 \(v\le100\)，用 \(w_s\le1.07v\)，
若 \(v>100\) 用 \(w_s\le107\)。于是
\[
        |f'(v)|\le(2\cdot107+107^2)e^7e^{-w_s}
                                    \le2\cdot10^7 e^{-w_s}.
\]
由 (P8) 和 \(e^{2s_0}=V/t\)，
\[
 |f(z)-f(w_*)|
    \le4\cdot10^7\int_{s_-}^{s_+}
          e^{-w_s}|w_i'(x+s)+2w_s|\,ds+o(1).                    \tag{P9}
\]
先比较 \(e^{2s}w_s\) 的总变差，再用中值定理即可。
每个保留编号的 \(o(1)\) 可合计，因为保留数除 \(K(x)\)
至多 \(C_\delta L(x)\)，由 (P6) 在 \(w_*\) 的正紧窗上得到。
所以其归一积分为 \(o(1)\)，不出现 \(X/\log X\) 倍的损失。

所有保留项最终有 \(w_s>\rho(x+s)\)，
\(W(x+s)/K(x)\le2\) 在 \(\mathcal E\) 上一致。
故用 (P2)、(P3) 对 (P9) 求和再积分，右端首项费用至多
\[
         8\cdot10^7\cdot .016\cdot2\varepsilon+o(1)
                       \le 2.56\cdot10^6\varepsilon+o(1).
\]

## 4　移动积分区间与五阶差分

设
\[
   Q(x)=\frac{\sum_i w_i(x)^2 e^{-w_i(x)}}{K(x)},\qquad
   q_X=\frac1{\log X}\int_{\mathcal E} Q(x)\,dx\ge0 .
\]
把 (P9) 中 \(w_*\) 那一端的分母换成 \(K(x+s_0)\)，
由 (P6) 和 \(K(x+s_0)/K(x)=1+O(L(x))\)，积分费用至多
\(6\cdot10^7\gamma\)。在 \(\mathcal E\cup(\mathcal E+s_0)\) 上
\(Q\le10000\gamma\)，因为两端都可用对应好点的 (P6)，再改分母。
两集合的对称差长度至多 \(2|\mathcal B|+2|s_0|\)，故把
\(\mathcal E+s_0\) 换回 \(\mathcal E\) 的费用至多
\(5\cdot10^4\varepsilon+o(1)\)。这一步没有要求平移后仍在好集合里。

合并 (P7)–(P9)，
\[
  \sup_{l\in[1,1.0075]^4}
   \big|t^2\partial_{tt}G_X(l)-q_X\big|
   \le 2.61\cdot10^6\varepsilon+10^{-13}
                      +12\cdot10^7\gamma+o(1)<5\cdot10^{-11}.      \tag{P10}
\]
四根坐标分别成立。因此
\(G_X(l)+q_X\sum_{i=1}^4\log l_i\) 的每根纯二阶导数绝对值
小于 \(5\cdot10^{-11}\)。逐轴线性插值在确界范数收缩，
总误差至多 \(4(.0075)^2(5\cdot10^{-11})/8\)。
等边线上，插值结果是次数不超过四的多项式。
由 (P5)，在 \(1\le r\le1.0075\) 上它与
\((1+4q_X)\log r\) 的误差最终小于 \(2\cdot10^{-15}\)。

用 \(r_j=1+.0015j,\ 0\le j\le5\)。
五阶差分消去该多项式，误差至多 \(32\cdot2\cdot10^{-15}\)。
另一方面 \(q_X\ge0\)，对五阶导数作五重积分给下端
\[
             \frac{24(.0015)^5}{(1.0075)^5}>1.7\cdot10^{-13}.
\]
矛盾。这里无需单点压力接近临界系数，也未把 \(q_X\) 认作一个预设极限。
