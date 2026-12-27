# 一个固定空间盒上的外幂种子

这里把 [EXTERIOR](EXTERIOR.md) 的大量横截面收回同一空间盒。只需在原第 265 阶段的几何取 \(h=k+1\) 个时长，**不要求这个盒的真空权超过一半**。\(k\) 是一个固定的正整数。这里证明的阈值很小，未在四维连续轨迹检出。

## 1　输入与结论

在 [ANGLE](ANGLE.md) 的连续形状表上固定 \(s>0\)，空间三边都是 \(T=2s\)。取
\[
    \delta=e_{h}(a),\qquad
    a_i=\frac{\exp(-sE_i)}{\sum_j\exp(-sE_j)},\qquad
    H=-\log\sum_i a_i^2.
\]
记 \(D,C_k,d_0\) 如 [MOMENTS](MOMENTS.md) 和 [FIVE (59)](FIVE.md)。先取 \(B=2D,\ P_*=(2B-1)^3\)。有
\[
  \boxed{\quad
  M(T)\le \delta^{1/P_*}\exp(hHP_*)/h! .\quad}                  \tag{66}
\]
尤其只需
\[
     0\le\delta\le d_0,\qquad
     \delta\le (4k)^{-hP_*^2}(2C_k)^{-P_*}                     \tag{67}
\]
就有 \(C_k M(T)\le1/2\)，给 \(e_p(t)\) 指数下端 \(\log 2/(2DT)\)。用实际 \(H\) 和 \(h!\) 可直接检验 (66)，无需损失为 (67)。\(k=1\) 仍使用[第 83 轮 (1661)](../physical-shape83/SIDE.md) 的有效单根常数。

## 2　同一盒向外延伸

以下将长度单位改为 \(T\)。以**该单位立方本身**作体积压强减法，
\[
       F(u,x,y,z)=\log Z(Tu,Tx,Ty,Tz)-uxyz\log Z(T^4).
\]
因此 \(F(1,1,1,1)=0,\ F(1/2,1,1,1)=H/2\)。所有谱表的概率不变。对 \(x,y,z\ge1\)，记 \(V=xyz,\ \Pi=(2x-1)(2y-1)(2z-1)\)。有
\[
 F(1/2,x,y,z)\le HV/2,\qquad
           0\ge F(1,x,y,z)\ge-H(\Pi-V).                          \tag{68}
\]
上端来自压强逐轴单调。下端从单位立方把一根长度从 1 拉到 \(x\)，用 \(1/2,1,x\) 三点对数凸性。若余下已展开的轴乘积为 \(V_0\)，对应的伸长因子为 \(\Pi_0\)，则旧下端乘 \(2x-1\)，再减 \(H(x-1)V_0\)，恰为新下端。

沿第一轴取单位时间的谱对数 \(\lambda_j(x,y,z)\)，包含上面的体积减法。记 \(\Lambda_h=\sum_{j=1}^{h}\lambda_j\)。若秩小于 \(h\)，沿各轴据 [ANGLE (6)](ANGLE.md) 的有序根论证秩保持不变，直接有 \(M(T)=0\)。否则
\[
  \Lambda_h(1,1,1)\le 2\log\delta+hH ,
\]
因为最高 \(h\) 项的乘积也参与外幂求和。

对任一待伸长轴 \(x\)，固定另外两根 \(y,z\ge1\)。在 \(u\ge1/2\) 上，
\(\lambda_1(u,y,z)\le F(1,u,y,z)\le Hyz/2\)。其中 \([1/2,1]\) 由凸性，\([1,\infty)\) 由压强单调。令 \(G=Hyz/2\)。[ANGLE (3)–(6)](ANGLE.md) 逐字适用，只须有这样的首指数共同上端。具体地，沿真实热时间的幂 \(\eta n\) 取迹，其横向延拓绝对值被同实部的迹支配；本页的体积减法在横轴是实线性指数，不破坏这个上端。根的比较以 \(G+\varepsilon\) 作起点再令 \(\varepsilon\downarrow0\)，得
\[
 \lambda_j(x,y,z)\le
           \frac{\lambda_j(1,y,z)}{2x-1}
                     +(1-(2x-1)^{-1})G.
\]
依次伸长各轴，每次 \(G\le HV/2\)，所以
\[
     \Lambda_h(x,y,z)
       \le(2\log\delta+hH)/\Pi + (1-1/\Pi)hHV/2 .
\]
在时长 1 中拿出一半，对任一 \(h\) 元组用顶值，余下一半用幂和，
\[
 \begin{split}
 \log(h!\,\delta(T;xT,yT,zT))
 &\le \Lambda_h(x,y,z)/2 +h F(1/2,x,y,z)-hF(1,x,y,z)\\
 &\le \frac{\log\delta}{\Pi}+
      hH\left[\Pi-V+\frac V2+\frac{1}{2\Pi}
                              +\frac V4(1-1/\Pi)\right]\\
 &\le \frac{\log\delta}{\Pi}+hH\Pi .                              \tag{69}
 \end{split}
\]
最后一行只用 \(V(\Pi+1)\ge2\)。取 \(1\le x,y,z\le B\) 得到 (66)。在 (67) 中 \(H\le\log(4k)\) 由 (46) 得到。

## 3　实际量词

(66) 只在同一实形状极限中使用，不能对任一给定裸格假定横向有全纯谱。只要对沿原提取无界的一列 \(R\)，每盒任意细的同一原耦合，空间三边 \(2s\)、时长 \(s,2s,\ldots,hs\) 的普通圆给 (67)，且 \(s\to s_*>0\)，则 [SCALES](../physical-audit84/SCALES.md) 给一张共同聚点。沿这些矩形 [EXTERIOR (44)](EXTERIOR.md) 连续。由 [COOL (13)](COOL.md) 和 [CONE (7)](../physical-cone83/CONE.md)，相同提取中每个支撑相的隙均至少 \(\log 2/(4D s_*)\)。

例如 \(k=2\) 的输入恰是
\[
 \delta=\big(1-3Z(2s)/Z(s)^2+2Z(3s)/Z(s)^3\big)/6
\]
的上端。三个圆完全共用空间盒和时间真空的谱。单独给 \(Z(2s)/Z(s)^2\) 一项并不确定这三个编号的互异率。精确等重的两个首态可使 \(\delta=0\) 且二次纯度为 \(1/2\)。若额外态的权为正，仍须支付它们的累计费用。
