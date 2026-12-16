# 不指定压力的衰减速度

沿用 [AVERAGE](AVERAGE.md) 的一张相容第二层表、\(b,I,F,K,M\)。
取 \(\varepsilon=10^{-17}\)，令 \(c_*=\tfrac34+\varepsilon\)。
本页给出下列充分条件。真实运行的上端仍待证。

* 若
  \[
       b(x)\longrightarrow0,\qquad
       \liminf_{X\to\infty}\frac{I(X)}{1+\log K(X)}<c_* ,         \tag{E1}
  \]
  则每个指定支撑相有共同正隙。
* 只用压力也可以。若 \(b\) 在任一有限点为零，
  [上轮 (21)](../physical-seed89/THREE.md) 立即给出结论。
  否则当 \(b(x)\to0\) 时设
  \[
   B(v)=\sup_{y\ge v} b(y),\qquad
   A(X)=\max\left\{\log\frac1{B(X-\log2)},\
                  \frac{1.0001}3\log\frac1{b(X)}\right\}.
  \]
  如 \(\liminf I(X)/A(X)<c_*\)，同一结论成立。第二项使用
  [本轮一次幂上端](POWER.md)，删去它可不依赖该上端。
* 特别地，\(b(x)\le x^{-1+o(1)}\) 且
  \(\liminf I(X)/\log X<c_*\) 即够。允许任意固定次的对数修正。
  更一般地，对固定 \(p>0\)，\(b(x)\le x^{-p+o(1)}\)
  与 \(\liminf I(X)/\log X<p c_*\) 也够。

## 1　证明 (E1)

反设没有共同正隙。由 (21)，\(bK^3>2^{-70}\)，故
\(Y=\log K(X)\to\infty\)。沿 (E1) 取
\(I(X)\le c_* Y\) 的一列，以下所有误差按该列计算。

令
\[
           \rho(x)=\max\{x^{-1},B(x/2)^{1/5}\}.
\]
这是趋于零的正不增函数，且在充分大的正紧区间局部 Lipschitz。
事实上 \(b\) 局部 Lipschitz，\(B\) 向右移动时若有下降，
在移过的那一小段上就能读到原上确界，下降量受 \(b\) 在该段的
Lipschitz 常数控制。这里已排除 \(B=0\)。
充分大时 \(x+\log\rho(x)\ge x/2\)，故
\[
       \rho^{-3} b(x+\log\rho)\le \rho^2.
\]
在[热根 (86)](../physical-seed89/CLIPPED.md) 里取 \(\alpha=\rho\)。
当 \(w_i>\rho\)，得到 \(-w_i'\le(2+C\rho)w_i\)。
因 \(\rho'\le0\) 几乎处处，
[导数缺额 (90)](../physical-seed89/ENDPOINT.md) 的同一逐项证明
给 [AVERAGE](AVERAGE.md) 的 (P2)，现在用新的 \(\rho\)。
各处只需截断前后的比值在 \([1,e^\rho]\) 内。
更换有序根及重根处仍可用局部 Lipschitz 性几乎处处求导。

从某个固定的足够大起点 \(x_0\) 到 \(X\)，
\(F'=4(b-M)\) 给
\[
             \int M\le(1/2+\varepsilon)Y+O(1),\qquad
             \int\rho M=o(Y).
\]
后式先截去固定初段，再令该段的右端趋于无穷。
利用 \(2\log W(X)+F(X)\ge3Y\)，由 (P2) 得
\[
                  \int_{x_0}^X d\le 2\varepsilon Y+o(Y).          \tag{E2}
\]
在任何 \(x_0\le u\le X\) 上也可将上限改为 \(u\)，用 \(d\ge0\)
和 \(2\log W(u)+F(u)\ge3F(u)-2b(u)\) 得一致上端
\[
                F(u)\le\tfrac43 I(X)+o(Y).
\]
在 \(X-3\le u\le X\)，由 \(F'\le4b\) 和 \(b\to0\)，
\(F(u)\ge F(X)-o(1)\)。故
\[
 \sup_{X-3\le u\le X}
   \operatorname{dist}\big(F(u)/Y,\ [1,1+4\varepsilon/3]\big)=o(1). \tag{E3}
\]

在 (P4)–(P10) 的好坏集合与尺度平均中，把中心区间换成
\([x_0+2,X-2]\)，分母 \(\log X\) 换成 \(Y\)。
这里给出逐项核对。

1. \(L\le J+o(1)\) 只用 \(b,\rho\to0\) 和 (P2)。
   \(\int J\le(2.5\varepsilon+o(1))Y\)，
   \(\int L\le3Y\)，因为 \(J,L\) 中的区间全部落在 \([x_0,X]\)。
   坏集合上的 \(\int L\le(2.5\varepsilon+o(1))Y\)，
   仍先固定 \(\gamma=10^{-30}\)。
2. (P5) 的整段差为对 \(F(X-2+v)-F(x_0+2+v)\)
   在 \(0\le v\le s\) 上积分再除 \(Y\)。
   由 (E3) 得原来的对角误差 \(12\varepsilon+o(1)\)。
   这里没有用 \(K\) 在 \(X\) 之后的下端。
3. (P6)–(P7) 的局部上端只用 \(b(x-1)\) 与 \(L(x)\)，完全保留。
   在 (P8) 改用左端 \(U\rho(x)\)，真空费用
   \(U g(U\rho)=O(\rho^{-3}b(x+\log\rho))=O(\rho^2)=o(1)\)，
   固定形状比率的乘性误差为 \(1+O(\rho)\)。
4. (P9) 中保留编号数除 \(K(x)\) 仍为 \(O_\delta(L(x))\)。
   其误差积分除 \(Y\) 后趋零，因 \(\int L\le3Y\)。
   变差总费用改用 (E2)。平均集合平移与 (P10) 只用
   \(|\mathcal B|\le(2.5\varepsilon+o(1))Y/\gamma\) 和 \(\int L\le3Y\)。
   所有数值余量不变。

同一五阶差分下端仍超过误差，得矛盾。

## 2　用压力给出归一化分母下端

仍反设没有共同正隙。由[整数穿越 (79)–(81)](../physical-seed89/CROSSING.md)，
对固定 \(X\) 和几乎所有 \(x\ge X\)，
\[
               (\log K)'(x)\le100B(X-\log2)-4M(x).
\]
取 \(k=\lceil K(X)\rceil\)。从 \(X\) 往后终须向上穿过
\([k+1/4,k+3/4]\)，在这段内 \(KM\ge3/16\)。
若 \(k+1\le3/(400B(X-\log2))\)，导数几乎处处非正，
与穿越矛盾。故 \(K(X)>3/(400B(X-\log2))-2\)。

独立地，在[上轮伸盒预算 (20)](../physical-seed89/THREE.md)
取 \(m=b(X)^{-1/3}\to\infty\)，在 \(U=u_0e^X\) 时长、
空间 \((mU)^3\) 的普通迹至多 \(eK(X)\)。
若缺少共同正隙，由 [POWER](POWER.md) 必有 \(eK(X)>m^{1.0001}\)。
因此
\[
                         \log K(X)\ge A(X)-O(1).
\]
令 \(A(X)\to\infty\)，压力形式便归于 (E1)。
最后 \(b(x)\le x^{-p+o(1)}\) 给
\(\log(1/B(X-\log2))\ge(p-o(1))\log X\)，得所述推论。

同一行伸盒取 \(m=b(X)^{-1/3}\) 时，
若使用[九项滤子与其复核](SQRT.md)，
压力形式里的系数 \(1.0001/3\) 可改为 \(1.06/3\)。
这是另一种依赖选择，(E1) 本身不使用这种放大。
