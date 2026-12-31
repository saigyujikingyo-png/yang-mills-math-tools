# 信息量能否在原时距直接生成两张片

分析侧从 [TWOARMS](../physical-order95/TWOARMS.md) 反向构造了两倍时距的非负乘积表。
在一般正转移模型中，这个二倍有实际作用。下面的估计容许一个固定的、甚至很大的总变差误差。
分布合成的背景见 [Yu 和 Tan 的共同信息工作](https://arxiv.org/abs/1709.02168)。
此处给出有限样本证明，用于相关强度随体积趋零的序列。

## 1　逐边重合律

取 \(M\) 个独立公平符号，在热长 \(R\) 上每个符号有正转移核
\(\frac12(1+e^{-gt}xy)\)。两片间距 \(b\) 的联合律相对两份均匀积的密度是
\[
 \prod_{i=1}^M(1+\theta x_i y_i),\qquad
 \theta=\frac{e^{-gb}+e^{-g(R-b)}}{1+e^{-gR}} .
\]
记这个真律为 \(P\)，
\(\phi(t)=[(1+t)\log(1+t)+(1-t)\log(1-t)]/2\)。
令 \(Q=\sum_{j=1}^r w_j Q^X_j\otimes Q^Y_j\) 为任意概率混合，
\(\varepsilon={\rm TV}(P,Q)<1,\ c=-\log(1-\varepsilon)\)。则
\[
 \boxed{\displaystyle
 \log r\ \ge\
  2M\phi\!\left(\sqrt{[\theta-2\sqrt{2c/M}]_+}\right)
 -M\phi(\theta)-c-\operatorname{atanh}(\theta)\sqrt{2Mc}.}             \tag{18}
\]
两个条件分布可以不同，每个分布允许任意的片内相关。

取 \(H=(P\wedge Q)/(1-\varepsilon)\)，给每个 \((X,Y)\) 按 \(Q\)
的后验加上分量指标 \(J\)。则
\(D(H\|P),D(H\|Q)\le c\)，后者对提升后的三元组仍成立。
由 \(Q\) 的条件独立，逐个条件分布的相对熵分解给 \(I_H(X:Y\mid J)\le c\)。
写 \(B_i=(J,X_{<i},Y_{<i})\)。
展开 \(H(X,Y\mid J)\) 并对两栏各自增加条件可得
\(\sum_i I_H(X_i:Y_i\mid B_i)\le c\)。以下熵与均值一律在重合律下。
若 \(a_i=E[X_i\mid B_i],\ d_i=E[Y_i\mid B_i]\)，Pinsker 与 Cauchy 给
\[
 \sum_i E(a_i d_i)\ge E\sum_iX_iY_i-\sqrt{2Mc}\ge M\theta-2\sqrt{2Mc}.
\]
末步和对应的上端由真律下独立的 \(X_iY_i\) 用 Hoeffding 及熵变分得到。
函数 \(u\mapsto\phi(\sqrt u)=\sum_{k\ge1}u^k/[2k(2k-1)]\) 在 \([0,1]\)
递增凸。以 \(2a_i d_i\le a_i^2+d_i^2\) 得
\[
 H(X,Y\mid J)\le2M\log2-\sum_i E[\phi(a_i)+\phi(d_i)]
 \le2M\log2-2M\phi\!\left(\sqrt{[\theta-2\sqrt{2c/M}]_+}\right).
\]
另一方面 \(\log(1+\theta X_iY_i)\) 对 \(X_iY_i\) 是仿射的，斜率为
\(\operatorname{atanh}\theta\)。由 \(D(H\|P)\le c\)，
\[
 H(X,Y)\ge 2M\log2-M\phi(\theta)-\operatorname{atanh}(\theta)\sqrt{2Mc}-c .
\]
最后用 \(\log r\ge I_H(J:X,Y)\)。

## 2　正生成的上端也达到首项

令隐藏向量 \(Z\) 为 \(M\) 个独立公平号，给定后两张片独立同律，各坐标条件均值
\(\sqrt\theta Z_i\)。写 \(Q_Z\) 为条件联合律。
它的平均正是 \(P\)。取 \(r\) 份独立的 \(Z\) 并用其均匀混合，
\(i=\log(Q_Z(X,Y)/P(X,Y))\)，则任意 \(v\) 有
\[
 E\,{\rm TV}\left(r^{-1}\sum Q_Z,P\right)
       \le \Pr(i>v)+\tfrac12\sqrt{e^v/r}.                            \tag{19}
\]
这里概率取原联合。将相对密度在 \(i>v\) 的部分留作正尾，剩下部分
逐点二阶矩不超过 \(e^v\) 倍的均值，积分后即得。

\(Ei=M[2\phi(\sqrt\theta)-\phi(\theta)]\)。
当 \(\theta\le1/4\)，每个对数贡献去除常数后由
\(2\operatorname{atanh}\sqrt\theta+\operatorname{atanh}\theta\le4\sqrt\theta\)
控制，方差至多 \(16M\theta\)。因此取 \(v=Ei+(M\theta)^{2/3}\)、
\(r=\lceil e^{v+(M\theta)^{2/3}}\rceil\) 即可。结合 (18)，
若 \(\theta\to0,\ M\theta^2\to\infty\)，任意固定 \(0<\varepsilon<1\) 的
最小非负归一化乘积项数满足
\[
                \log r_{\varepsilon}=(1+o(1))M\theta.                \tag{20}
\]
所需上端允许两边同分布和等权，且近似误差可取趋零。

## 3　时距、带符号表与辅助振幅

真律的信息均值为 \(M\phi(\theta)\)，方差为
\(M(1-\theta^2)\operatorname{atanh}^2\theta\)。在 (20) 的范围内，
真信息密度除 \(M\theta^2\) 依概率趋 \(1/2\)。
取 \(M=R^3,\ b=C\log R+O(1),\ 0<gC<3/2\)，时间可用整数步。
若 \(1\le a<2\)，在时距 \(ab+O(1)\) 有
\[
    \log r_\varepsilon=R^{3-agC+o(1)}\quad(agC<3/2).
\]
所以从 \(b\) 的信息幂次 \(3-2gC\) 直接控制同幂次的非负生成，
普遍用 \(a<2\) 都失败，取 \(gC<3/(2a)\) 即可。
在 \(gC<3/4\) 时 \(a=2\) 给同一幂次。后段超出此范围时
\(M\theta_{2b}^2\) 可能趋零，不能对其误用 (20)。

在原时距允许有符号表就可恢复信息幂次。相对均匀积的核按集合 \(A\) 的项为
\(\theta^{|A|}\prod_{i\in A}x_i\prod_{i\in A}y_i\)。
留到 \(k=\lceil 4M\theta^2\rceil\) 的余项二范平方至多
\[
     \sum_{j>k}(M\theta^2)^j/j!\le\sum_{j>k}(e/4)^j=o(1).
\]
故一范也趋零。逐点平方根相应的频级质量为二项分布，
参数 \((1-\sqrt{1-\theta^2})/2\le\theta^2\)。
同样截断给振幅二范误差趋零，两种秩都至多
\(\sum_{j\le k}{M\choose j}\)，对数 \(O(M\theta^2\log(e/\theta))\)。

相反，在真信息超过 \(M\theta^2/4\) 的事件上真概率趋一，
每个固定 \(x\) 的截面均匀概率至多 \(e^{-M\theta^2/4}\)。
按 [RANK §1–2](../physical-order95/RANK.md) 即使允许局部辅助指标，
两种秩的对数也都至少 \(c_0 M\theta^2\)，这里要求误差趋零。
也可直接在有符号表的单位 \(L^1\) 基上逐列积分，得到事件质量至多
\(r e^{-M\theta^2/4}\|q\|_1\)。该论证中以 \(y\) 固定的截面同样成立。
于是三类秩的幂次在这一族中严格分离为 \(3-gC\) 和 \(3-2gC\)。

这是严格正的可逆时间核，具有逐空间格点平移对称。没有引入四维各向同性
Wilson 作用，不能据此排除利用真正空间耦合改善时距的方案。
一个直接的设计选择是在原时距保留可相消的振幅，在较长时距才要求概率生成。
