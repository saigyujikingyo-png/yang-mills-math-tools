# 多尺度薄片的最优空间表

接 [CT13–16、24–28](MESH.md)。取非空核心的正起点集 \(C_+\)，允许它在两张片上的形状任意。下面的距离、差分和矩阵只在四维**格点**上，不碰原场角变量。\(V=L^4,\ D=-\Delta_{\rm lat}\) 是未归一图 Laplace，\(D^+\) 取常数正交补上的逆。格点向量内积用和，\(\mu\in\mathcal P(C_+)\) 表示支撑在 \(C_+\) 的概率向量。

## 1　不用先猜管的分法

定义
\[
 \mathcal R=L^2\min_{\mu\in\mathcal P(C_+)}\langle\mu,D^+\mu\rangle,
 \qquad
 \mathcal R_s= V\min_{\mu\in\mathcal P(C_+)}
        \langle\mu,(I+18sD)^{-1}\mu\rangle-1 .
\]
则
\[
 \boxed{\quad
 \sup_{h|_{C_+}=0}\frac{\bar h^2}{J_s(h)}
       =\frac{\mathcal R_s}{1+\mathcal R_s},\qquad
 \frac{\mathcal R}{18X+1/16}\le\mathcal R_s\le\frac{\mathcal R}{18X}
                  \quad(s=XL^2).
 \quad}                                                            \tag{CT31}
\]
左端的非零表比例不计零表。令 \(M=I+18sD\)。在 \(C_+\) 外解 \(Mh=1\)，在 \(C_+\) 上令 \(h=0\)。最大值原理给 \(0\le h\le1\)。在 \(M\) 内积下，此表是常一到指定零值空间的正交投影。令 \(\nu=M(1-h)\)，它只在 \(C_+\) 上非零，在那里每项至少一。对任意 \(\mu\) 有 \(\langle\mu,M^{-1}\nu\rangle=1\)，且 \(\langle\nu,M^{-1}\nu\rangle=\sum\nu\)。Cauchy 取等于 \(\mu=\nu/\sum\nu\)，即证首式。第二式分离常数项，非零频率满足 \(L^2\lambda(D)\ge16\)，逐频率比较后再取最小。对于有理 \(s\)，一份有理线性方程即可评估精确商。

没有网时直接对 CT16 用 CT31。有网时，要在 \(\mathcal R\ll X\) 的情况下保持 \(\bar h\) 有正下端又能把 CT27–28 的 \(|h|\) 控在一。可改取 \(\bar h=1,\ h|_{C_+}=0\) 中使 \(\langle h,Dh\rangle\) 最小的表 \(h_0\)。有
\[
 L^{-2}\langle h_0,Dh_0\rangle=\mathcal R^{-1},\qquad
 \overline{|h_0-1|^2}\le 1/(16\mathcal R).
 \tag{CT32}
\]
事实上 \(D h_0\) 在自由点为正常数，正号由与 \(h_0\) 内积得出。最大值原理给 \(h_0\ge0\)。故 \(D h_0=\alpha(V^{-1}{\bf1}-\mu)\)，\(\alpha=\langle h_0,D h_0\rangle,\ \mu\in\mathcal P(C_+)\)。对任意试概率 \(\mu'\)，\(1=\langle V^{-1}{\bf1}-\mu',h_0\rangle\)，用 \(D,D^+\) 作 Cauchy，刚才的 \(\mu\) 取等。第二式是格点 Poincaré。取 \(h=\min(1,h_0)\)，则 \(\bar h\ge1-(16\mathcal R)^{-1/2}\)，且 \(J_s(h)\le1+18X/\mathcal R\)。

由此，若 \(\mathcal R\to\infty\) 且按 \(|h|\le1\) 计的 \(B_s=o(1)\)，[CT25](MESH.md) 和 [CT26](MESH.md) 的真号结论成立，具体为
\[
 \boxed{\quad
 X\|Q_{\mathcal G}f_z\|^2\ge c\min(X,\mathcal R),\qquad
 X\ell_{\mathcal G}\ge c\min(X,\mathcal R).
 \quad}                                                            \tag{CT33}
\]
第一式在正失配支同一批 \(\Omega(X)\) 维单位方向上。第二式要求 \(p_*\) 有正下端。只在有网时要求 \(B_s\) 的界。还可按 [CT8](TREE.md) 再加任意满足相对围长的自适应连接，令 \(\Delta=o(1/X)\)。这最后一步对 \(f_z\) 用投影正交，对硬号用 CT26 的同一比较，或直接用 CT10 的 \(O(1/X)\) 误差。

## 2　精确商的多尺度判别

\(r\) 遍历 \(1,2,4,\ldots\le L\)，\(x,y\) 按同一份 \(\mu\) 独立抽，距离取最大环距。则有绝对常数比较
\[
 \boxed{\quad 1+\mathcal R\asymp
       \min_{\mu\in\mathcal P(C_+)}
          \sum_r\frac{L^2}{r^2}\Pr_{\mu\otimes\mu}(d(x,y)\le r).\quad} \tag{CT34}
\]
这里不能对不同半径分别选最优测度来声称等价。

证明令 \(b_r\) 为四维 \(\{0,\ldots,r-1\}^4\) 的均匀测度，\(a_r=b_r*\check b_r\)，\(\check b(x)=b(-x)\)。对频率 \(k\) 取最短代表，\(\kappa=\max_j|k_j|\)。用无归一 Fourier 和。几何和给 \(|\widehat b_r(k)|\le\min(1,L/(2r\kappa))\) 于 \(\kappa>0\)，当 \(r\kappa\le L/4\) 时有固定正下界。故
\[
 \sum_r \frac{r^2}{L^2}|\widehat b_r(k)|^4
 \asymp\begin{cases}
       1 & k=0,\\
       1/\kappa^2 & k\ne0 .
       \end{cases}
\]
\(\kappa>L/4\) 的下端用 \(r=1\)。由 \(L^2\lambda_k(D)\asymp\kappa^2\)，Parseval 得
\(\sum_r L^2r^2\|a_r*\mu\|_{\ell^2}^2\asymp1+L^2\langle\mu,D^+\mu\rangle\)。

再按空间算同一平方。\(a_r*a_r\) 只在 \(d\le2r\) 内可能非零，至多 \(C/r^4\)，在 \(d\le r/4\) 内至少 \(c/r^4\)。后者可在各轴取中间位移绝对值至多 \(r/4\) 的项，两个三角核都至少是常数乘 \(1/r\)。小于四的半径保留原点项即可。重排二幂半径只差固定档，超过上端的费用为常数，原和里由零频已经付了固定正数。于是得到 CT34。

无需解方程的充分方法如下。若 \(C_+\) 可被 \(N_r\) 只半径 \(r\) 的四维盒覆盖，把交叠处任意划给一只盒，则相距 \(\le2r\) 的概率至少 \(1/N_r\)。所以
\[
  1+\mathcal R\ \ge\ c\sum_{r\le L/4}\frac{L^2}{r^2 N_r}.             \tag{CT35}
\]
例如在固定时间片上，若只把 \(x_1\) 坐标限制到一组可由 \(n_r\) 个半径 \(r\) 区间覆盖的位置，另外两轴绕满，则 \(N_r\le C n_r (L/r)^2\)，右端可取 \(c'\sum 1/n_r\)。不同档共用一份空间试验，不把同一笔梯度费用在每档重复使用。

## 3　超过对数条数，且任何单次管覆盖都不够

令 \(D_0=\lfloor\log_2 L\rfloor,\ m_j=6+\lceil 2^j/j\rceil,\ S_j=\sum_{i=1}^j m_i,\ S_0=0\)，\(J\) 为 \(S_J\le D_0\) 的最大整数。在 \(x_1\) 圆上放
\[
              x_1=\sum_{j=1}^J b_j\,2^{D_0-1-S_{j-1}},
                   \qquad b_j\in\{0,1\}.
\]
对每个位置，在两张片上给全部 \(x_2,x_3\) 平面，亦允许先将每张面扩至任意固定 \((\log L)^a\) 半宽的满带。由 \(S_J\asymp2^J/J,\ S_{J+1}=O(S_J)\) 有
\[
        2^J\asymp \log L\,\log\log L,\qquad
           1+\mathcal R\asymp 1+\log J .                           \tag{CT36}
\]
确实在 \(r=2^{D_0-l},\ S_{j-1}<l\le S_j\) 的整段中，首 \(j\) 位相同的一簇宽度至多 \(r\)。取 \(j<J\) 时还可吞掉上述多对数厚度，因为 \(D_0-S_{J-1}\ge m_J\)。故 CT35 给 \(\sum_{j<J}m_j/2^j\gtrsim\log J\)。反过来取均匀的位串、一张时间片及均匀的两条自由坐标，只读带中心。不同前 \(j\) 位的簇首最短间距至少 \(2^{D_0-1-S_{j-1}}\)，其尾宽至多该间距的 \(1/32\)（较粗分叉只会隔得更开）。半径 \(r\) 的任一区间至多碰常数簇，概率至多 \(C2^{-j}\)。故该档的 CT34 项至多 \(C2^{-j}\)。\(S_J\) 之后的余档至多 \(m_{J+1}\) 个，每档至多 \(C2^{-J}\)，故反向也成立。

更一般地，上述中心测度给任意宽 \(w\) 的二维坐标管的质量至多 \(C/(1+\log(L/w))\)。若约束 \(x_1\)，用刚才各档 \(2^{-j}\) 的估计及 \(l\le S_j\le C2^j\)，余档同理。若未约束 \(x_1\)，至少约束一条均匀自由坐标，直接用 \(Cw/L\)。于是任一异宽管覆盖都必须有 \(\sum_i1/(1+\log(L/w_i))\ge c\)。单独应用 CT24 的管和判据无法使费用消失。CT33 却给发散的 \(X\) 倍可见亏损。加 [CT27](MESH.md) 的近临界全片立方网时，先把各带扩到网面，厚度仍是固定多对数，CT27 第二项允许这里的 \(n=O(\log L\,\log\log L)\)。这给出一类同时有交片、稠密长线、短圈核心和多尺度位置的联合读数。

**反查。** 对两张满片，取一张片上的均匀三维点，CT34 的每档至多 \(C r/L\)，故 \(\mathcal R=O(1)\)。CT31 在 \(s=XL^2\) 只剩 \(O(1/X)\) 的量级。这一方法本身不与 (55) 矛盾，原史仍须另证全片的反向下端。

