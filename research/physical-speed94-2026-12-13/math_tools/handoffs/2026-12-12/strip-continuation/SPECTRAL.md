# 同一圆的谱亲和度与空间行的真实费用

## 1　一次谱跃迁

采用 [CIRCLE](CIRCLE.md) 同一转移。令 \(T e_i=e^{-a E_i} e_i\)，\(E_i\) 为格上物理能量，只计正转移谱，热权 \(\nu_u(i)=e^{-u E_i-S(u)}\)，\(\nu=\nu_R\)。取宽 \(w\) 的有界真插入 \(B\)，按与自由传播相同的最大特征值归一。设
\[
 p=R/w\ge4,\quad L=R-2w,\quad \alpha=L/R,\quad
 \|B\|_p^p\le Z_R=e^{S(R)} .
\]
对 \(p\) 为偶整数这由圆上的 \(B,B^*\) 交替、逐点模至多一和真实热迹给出。若宽度不整除 \(R\)，可按 [STRIP §5](STRIP.md) 在两侧等放正传播，取二的幂 \(p\) 使补宽固定有界且每个余隙足够长。补宽后必须用该**补过的同一插入**定义下文的 \(w,L,c\)，并重算窗质量。等长补宽 \(\delta\) 在跃迁权上乘 \(e^{-\delta(E_j-E_i)}\)，可控。若原转移有核，严格正的两侧空幂会去掉该核，不能把零本征值当作有限能量。

在 \(\epsilon\le\omega=E_j-E_i\le g\)，\(0<\epsilon\le g\) 上定义
\[
 c_{ij}=e^{-LE_i}|B_{ji}|^2/Z_R,\qquad
 c'_{ij}=e^{-L\omega} c_{ij},\qquad q=\sum_{ij}c_{ij}.
\]
其他边取零。任意 \(u_i\ge0\) 有
\[
 \sum c_{ij} u_i^\alpha\le (E_\nu u)^\alpha,\qquad
 \sum c'_{ij} u_j^\alpha\le (E_\nu u)^\alpha .                      \tag{30}
\]
左式将 \(c\) 逐 \(i\) 相加，得到上端
\(\nu_i^\alpha(\|B e_i\|^p/Z_R)^{1-\alpha}\)，再用 Hölder 和
\(\sum\|Be_i\|^p\le\operatorname{Tr}(B^*B)^{p/2}\)。右式用 \(B^*\)。非正交源不妨碍这两端的**逐列**比较。

对 \(0<t\le R\)，写 \(s=R-t,\ f_i=\sqrt{\nu_t(i)/\nu(i)}\)，
\[
 H^2=E_\nu(1-f)^2=2-2\frac{Z((t+R)/2)}{\sqrt{Z(t)Z(R)}} .
\]
两时长的半圆为真正整格时，\(H^2\) 也是两对径片密度 \(K_{t/2}^2/Z(t), K_{R/2}^2/Z(R)\) 的平方根差积分，因为严格正核的平方根可直接取正。热谱表达对同一转移的所有正实幂成立。主控的点态抵消
\[
 1-e^{-s\omega/2}=(1-f_i)+e^{-s\omega/2}(f_j-1)
\]
对 \(c\) 取 \(2\alpha\) 范数，用 \(e^{-\alpha s\omega}c=e^{\alpha t\omega}c'\)，得
\[
 H\ \ge\ (1-e^{-s\epsilon/2})q^{1/(2\alpha)}/(1+e^{tg/2}).          \tag{31}
\]
\(t>R\) 时用 \(1-e^{s\omega/2}=(1-f_j)+e^{s\omega/2}(f_i-1)\) 得
\(H\ge(1-e^{-|s|\epsilon/2})q^{1/(2\alpha)}/(e^{Rg/2}+1)\)。
将差换成 \((E_j-m)-(E_i-m)\)，\(m=E_\nu E\)，得
\(\sqrt{S''(R)}\ge \epsilon q^{1/(2\alpha)}/(1+e^{Rg/2})\)。
由凸性，
\(-2\log(1-H^2/2)=S(t)+S(R)-2S((t+R)/2)\le J_R(t)\) 对 \(0<t\le R\) 成立。物理结论仍须先取得指定低窗的真 \(q>0\) 以及反向热端上界。

## 2　全空间表与重叠

令 \(\kappa_{ij}=\sum_{x=1}^M c^x_{ij}\)，插入可以不同，但必须在同一热谱、相同宽度和共同窗中计算。令 \(\kappa'_{ij}=e^{-L\omega}\kappa_{ij}\)。可删去任意边，也可对每把插入逐边乘 \([0,1]\) 权，同一权用于正反两表。定义
\[
 Q=\sum\kappa_{ij},\quad N_i=\frac{\sum_j\kappa_{ij}}{\nu_i},
 \qquad D_j=\frac{\sum_i\kappa'_{ij}}{\nu_j}.
\]
\(D_j\) 计反向行的合计，含跨位置重叠，\(\nu_i\) 包含全部重数。取 \(a_{ij}=e^{-s\omega/2}\)，对任一有限支撑有符号系数表 \(h\)，令
\[
 d_i=\sum_j h_{ij}-\sum_j a_{ji} h_{ji},\qquad
      \left(\sum(1-a_{ij})h_{ij}\right)^2
          \le H^2\sum_i d_i^2/\nu_i.                               \tag{32}
\]
这由逐边恒等式和一次加权 Cauchy 得到。任意有向边表的左侧除以 \(H^2\) 对应于同一 \(f\) 的线性泛函。右边所有交叉项均可保留。取任意有限边子表时，对 \(h\) 优化所得下端恰为
\[
      1-\sum_C
       \frac{(\sum_{i\in C}\sqrt{\nu_i\nu_t(i)})^2}{\nu_t(C)} .       \tag{33}
\]
\(C\) 按去方向后的连通分量，包含孤立点。证明是将 \(\sqrt\nu\) 正交投影到散度列 \(d/\sqrt\nu\) 的空间。其正交补恰由各分量上 \(\sqrt{\nu_t}\) 的限制张成。可数谱用有限列闭包作同一论证。若全连通，则 (33) 为 \(1-(1-H^2/2)^2\)。只要 \(\nu\) 未知，(33) 本身不能从连接性给出数值下端。

取 \(h=\kappa\ge0\)。由 (30) 的对偶，
\(\|N\|_{2,\nu}\le\|N\|_{1/(1-\alpha),\nu}\le M\)。另一半逐 \(j\) 用 Cauchy 得
\[
 \begin{split}
 \sum_j(\sum_i a_{ij}\kappa_{ij})^2/\nu_j
       &\le e^{(t-2w)_+g}\sum_{ij}\kappa_{ij}D_j,\\
 H^2&\ge
 \frac{(1-e^{-s\epsilon/2})^2Q^2}
 {M^2+e^{(t-2w)_+g} Q\,K},\qquad
 K=\frac1Q\sum_{ij}\kappa_{ij}D_j .                                \tag{34}
 \end{split}
\]
用的是两项非负时 \((A-B)^2\le A^2+B^2\)。分数只在 \(Q>0\) 时使用。若 \(Q\ge cM,\ K\le C\)，(34) 给 \(s\ge1\) 上 \(H^2\gtrsim \min(1,M e^{-tg})\)。\(K\) 是由**真正的上行权**抽到输出后，该点的全部反向占用。适用的是保住足够总权的子表。最坏方向或逐单模通过都不足以支持该断言。

## 3　反例

令 \(M=R^3\) 个空间位置各有一个独立公平号，翻转能 \(\delta=e^{-R^2}\)。另有一个所有位置共享的公平号，翻转能 \(g_0>0\)。每个因子的时间核为 \(\Pi+e^{-E t}(I-\Pi)\)，\(\Pi\) 平均两号。乘积核逐项严格正、自伴，有唯一真空。令 \(F_i\) 是位置 \(i\) 的号乘公共号。逐空间平移协变，等时 \(M\) 个读数为联合独立公平号，满足整表次高斯。任何两个不同时刻的空间 Gram 也为标量乘单位阵，由各位置的独立翻号对称即知。

取 \(B_i=K_{w/2} F_i K_{w/2}\)，故 \(|B_i|\le K_w\) 逐核成立。在字符基中此乘子同时翻转对应两位。取共同窗 \([g_0/2,3g_0/2]\)，它只要求起点的公共位未激发。正向单位置载荷为
\(c_{ij}/\nu_i=e^{-w\omega}\)，反向单位置载荷为 \(c'_{ij}/\nu_j=e^{w\omega}\)。故 \(Q\asymp M,\ D_j\asymp M\) 在全部输出上成立，\(K\asymp M\)。实际
\[
 S(t)=M\log(1+e^{-\delta t})+\log(1+e^{-g_0t}),\qquad
 0\le H^2\le J_R(t)\le M\delta^2 R^2/4+2e^{-g_0t}.
\]
这里 \(t\le R\)。慢位的界用二阶导不超过 \(\delta^2/4\)。故位置数和各自的正响应不能代替 (34) 的占用上端。此例的公共号是非局域自由度，并不满足四维各向同性 Wilson 作用。
