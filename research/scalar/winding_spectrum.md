# 直绕线对 Wilson 真空低能谱的投影

取空间三维周期格，在每一条直的绕线选一个基点，记某一切片的 \(M=3L^2\) 个群矩阵为 \(H\)。\(m\) 是这 \(M\) 个矩阵的 Haar 概率乘积。令 \(X_t\) 是时刻 \(t\) 的完整空间切片。先取有限空间、无限欧氏时间的平稳真空。若 \(\Omega>0\) 是有限空间 Wilson 转移矩阵 \(T\) 的归一化真空，则 \(P=\Omega^{-1}(T/\lambda_0)\Omega\) 是 \(L^2(\pi)\) 中可逆的 Markov 算子，\(\pi=\Omega^2\,dU\)，且 \(0\le P\le I\)。以下算子均在**去掉常数的复 Hilbert 空间**上，\(\Pi f=\mathbf E_\pi[f\mid H]\)，\(Q=I-\Pi\)。含常数时 \(\|P^n\Pi\|=1\)。这项转移构造用到有限格的反射正性。[Lüscher 的转移矩阵](https://bib-pubdb1.desy.de/record/396349?ln=en) · [Osterwalder–Seiler](https://doi.org/10.1016/0003-4916(78)90039-8) · [公开构造的 Wilson 律和复插入](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L20-L47)

## 从条件律到算子范数

设给定该层更新链接的完整外部 \(\mathcal Y\) 后，\(H\) 的条件密度 \(w_y=d\mathbb P(H\in\cdot\mid\mathcal Y=y)/dm\) 满足 \(1-\eta\le w_y\le1+\eta\)，\(0\le\eta<1\)。记 \(\kappa\) 为 \(H\) 与 \(\mathcal Y\) 的最大相关系数，即两侧复中心化单位向量协方差绝对值的上确界。则
\[
                       \kappa\le\eta .                                      \tag{1}
\]
证明时固定 \(h\)，写 \(w=w_Y(h)\)，\(p=\mathbf E w\)，\(c=(\mathbf E w^{-1})^{-1}\)。对任意 \(\mathcal Y\)-可测且 \(\mathbf E g=0\) 的复函数，
\[
 \frac{|\mathbf E(gw)|^2}{p}
 =\frac{|\mathbf E[g(w-c)]|^2}{p}
 \le \mathbf E(|g|^2w)\left(1-\frac1{p\,\mathbf E(w^{-1})}\right)
 \le\eta^2\mathbf E(|g|^2w).
\]
末步由 \(w+(1-\eta^2)/w\le2\) 取期望，再用算术几何均值不等式。对 \(h\) 积分并取伴随即得 (1)。均匀二值变量的两条行密度 \(1\pm\eta h\) 取等号。已知 \(\sup_y\chi^2(w_y\,dm\|p\,dm)\le b\) 时，直接对 \(\mathbf E[f(H)\mid Y=y]\) 用 Cauchy–Schwarz 给 \(\kappa^2\le b\)，下文可代入二者中较小的界。[Rényi 的最大相关系数](https://static.renyi.hu/renyi_cikkek/1959_on_measures_of_dependence.pdf)

外部包含每个整片 \(X_n,\ n\ne0\)。故
\[
 \|P^n\Pi\|\le\kappa \quad(n\ge1),\qquad
 \|\Pi P^n\Pi\|\le\kappa^2\quad(n\ge2).                                  \tag{2}
\]
后者用 \(0\le P^n\le P^2\) 及 \(\|\Pi P^2\Pi\|=\|P\Pi\|^2\)。如果只做一层更新，且同一外部同时包含 \(X_{-n},X_n\)，用测试函数 \(g(X_{-n})+g(X_n)\) 还得
\[
 \left\langle f,\frac{2P^{2n}}{I+P^{2n}}f\right\rangle
       \le\kappa^2\|f\|^2\quad(f\in\operatorname{ran}\Pi).                 \tag{3}
\]
测试函数的范数平方是 \(2\langle g,(I+P^{2n})g\rangle\)，与 \(f(H_0)\) 的内积是 \(2\langle P^nf,g\rangle\)。对 \(g\) 取上确界即得。这给出单层假设下的低谱质量界 \(\|\mathbf1_{[z,1]}(P)\Pi\|^2\le\kappa^2(1+z^{-2})/2\)，\(0<z\le1\)。

## 相邻切片可以同时更新

Wilson 作用只含基本方格。令 \(s(x)=(x_1+x_2+x_3)\bmod L\) 取 \(0,\ldots,L-1\) 的代表元。当 \(6\nmid L\) 时暂略所有 \(s(x)=L-1\) 起始的边，给保留的空间正向边 \((x,\mu)\) 赋色
\[
              c(x,\mu)=s(x)+2\mu\pmod {6},
              \qquad \mu=0,1,2 .
\]
同一空间面上的边起点分属 \(s,s+1\bmod L\) 两组。组内是不同方向，因子 \(2\mu\) 区分两色。两组均保留时颜色奇偶相反。每根线经过 \(s=0,\ldots,L-1\) 各一次，删去末项只发生在 \(6\nmid L\) 的情形，因此每种颜色至少出现 \(\lfloor L/6\rfloor\) 次。取此数目的选边，便可在各层使用同一个单线混合上界。每时间面只连接相邻时刻同一空间边的副本。在相邻的两个切片分别选色 0、1，任一 Wilson 面至多含一条入选边。对更多切片交替取这两色，奇数时间周期可在末端取第三色。

给定所有入选边的共同外部 \(Y\)，Wilson 密度按入选边分解，各层的 \(H_t\) 因此条件独立。每层入选边的条件律与单独更新时相同，各层相对同一外部的最大相关系数至多为其单层统一界 \(\kappa\)。由条件均值的协方差可得任意两个异时绕线观测的协方差上界 \(\kappa^2\|f\|_\pi\|g\|_\pi\)。特别是
\[
 \boxed{\quad \|\Pi P^n\Pi\|\le\kappa^2\ (n\ge1),\qquad
             \|P^s\Pi\|\le\kappa\ (s\ge\tfrac12),\qquad
             \|\mathbf1_{[z,1]}(P)\Pi\|^2\le\min(1,\kappa^2/z).\quad}       \tag{4}
\]
第一式取 \(n=1\) 即足以按谱演算推出其余式。在 \(\ell\) 个不同时间层，对各个 Haar 中心的复函数还得 \(\left|\mathbf E\prod_t f_t(H_t)\right|\le\eta^\ell\prod_t\|f_t\|_{L^2(m)}\)，因为每个条件均值是 \(\int f_t(w_{t,Y}-1)\,dm\)。这里的 \(\ell\) 计数插入层数。

若 \(P=e^{-a\mathsf H}\)，则物理能 \(E\le E_*\) 上的谱质量至多为 \(\min(1,\kappa^2 e^{aE_*})\|f\|^2\)，适用于任意同时切片、已减真空均值的 \(f(H)\)。当 \(L/\beta\gg\log L\) 的单线估计给出 \(\kappa\to0\)，且 \(aE_*\) 有界时，此投影一致趋零。归一化时间滤波 \(P^kf/\|P^kf\|\) 可能放大微小的低能尾。

## 压缩谱与方差常数

置 \(A=P^n,\ n\ge1\)，\(\gamma=\|\Pi A\Pi\|\)。错色给 \(\gamma\le\kappa^2\)。令 \(B=A^{1/2}QA^{1/2}\)，则 \(0\le B\le A\)，\(\|A-B\|=\|\Pi A\Pi\|=\gamma\)，而 \(B\) 和 \(QAQ|_{\operatorname{ran} Q}\) 是 \(D^*D,DD^*\) 的一对，\(D=QA^{1/2}\)。两者的非零谱相同。有限空间紧转移的本征值依降序、按重数排列，必要时补零，则
\[
       0\le p_j^n-\lambda_j(QP^nQ|_Q)\le\gamma,\qquad p_j=\lambda_j(P).
                                                                        \tag{5}
\]
还有相对下界 \(\lambda_j(QP^nQ|_Q)\ge p_j^n(1-\min(1,\kappa^2/p_j))\)，\(p_j>0\)。在 \(P\) 的前 \(j\) 维谱子空间中 \(A^{1/2}x\) 仍属于该空间，用 (4) 控制 \(\|\Pi A^{1/2}x\|^2\) 再作极小极大。对一般有界真空转移，两谱各补入 0 后 Hausdorff 距离至多 \(\gamma\)。

原空间的算子差也可控制。对单位向量 \(u\in\operatorname{ran}\Pi\)，取 \(b=\langle u,Au\rangle\in[0,\gamma]\)。由 (2)，\(\|QAu\|\le\sqrt{\kappa^2-b^2}\)。按 \(\Pi,Q\) 分块估计 Rayleigh 商，得
\[
 \|A-QAQ\|\le \frac{b_*+\sqrt{4\kappa^2-3b_*^2}}{2}
 \le\frac{2\kappa}{\sqrt3},\qquad b_*=\min(\gamma,\kappa/\sqrt3).
\]
这里仅 (5) 的谱位置误差为二次量。若已经证明所有 \(q\in\operatorname{ran}Q\) 满足 \(\|q\|^2\le C_Q\langle q,(I-P^n)q\rangle\)，则全部中心函数的 Poincaré 隙至少为 \((C_Q^{-1}-\gamma)_+\)。当 \(C_Q^{-1}>\gamma\) 时，物理谱隙下界是 \(-\log(1-C_Q^{-1}+\gamma)/(na)\)，取对数零的情形按极限理解。在固定物理时间 \(na\) 比较，本式只需控制该时间的二次误差。

另一常见输入是所有中心 \(f\) 的残余方差界 \(\|Qf\|^2\le C\langle f,(I-P^n)f\rangle\)。则任取 \(0<z<1\)，全部中心空间的 Poincaré 隙至少为
\[
            \min\big\{1-z^n,\ (1-\min(1,\kappa^2/z))/C\big\}.
\]
在 \(P\ge z\) 的谱子空间由 (4) 估计 \(\|Qf\|^2\)，在其正交补直接用谱定理。两种推论所需的 \(Q\) 上一致动力学估计都是独立输入。

## 可复算的慢谱核

取平稳对称二态隐藏链 \(S_t\)，一步核为 \((1+r ss')/2\)，\(0<r<1\)。在 SU(2) Haar 乘积上令 \(h(H)=\operatorname{sign}(\operatorname{ReTr}H_1)\)，其两值各占一半。给定隐藏轨道，各层独立取密度 \(1+\alpha S_t h(H_t)\)，\(0<\alpha<1\)。全切片为 \((S_t,H_t)\)，真空联合律为 \(\pi(ds,dH)=(1+\alpha s h(H))\,dm(H)/2\)，可逆转移相对 \(\pi\) 的核是 \(1+r ss'\)。给定同层 \(S_t\) 和全部异时状态，绕线条件密度仍在 \(1\pm\alpha\) 内。中心空间上的转移为 \(P=r|S\rangle\langle S|\)，且 \(\langle h,S\rangle=\alpha,\ \Pi S=\alpha h\)。于是
\[
 \mu_h=\alpha^2\delta_r+(1-\alpha^2)\delta_0,\qquad
 \lambda_{\max}(P^n)-\lambda_{\max}(QP^nQ|_Q)=\alpha^2r^n. 
\]
核处处严格正。令 \(r\uparrow1\)，(4)–(5) 在谱顶的 \(\kappa^2\) 常数可任意接近等号。

若要求算子本身每个本征值严格正，取简化的四状态 \(s,h=\pm1,\ \pi(s,h)=(1+\alpha sh)/4\)。令 \(u=(h-\alpha s)/\sqrt{1-\alpha^2}\)，则 \(1,s,u,su\) 正交归一。在此基底指定本征值 \(1,r,\varepsilon,\varepsilon\)。相对 \(\pi\) 的核为 \(1+r ss'+\varepsilon uu'(1+ss')\)，最后一项的相对扰动至多 \(\delta=2\varepsilon(1+\alpha)/((1-\alpha)(1-r))\)。给定两邻居和 \(s\)，中间的 \(h\) 权重乘上两条边的扰动，归一化后与旧密度的比值介于 \(((1-\delta)/(1+\delta))^2\) 与其倒数之间。预给 \(0<\alpha<\eta\)，取 \(\varepsilon>0\) 充分小就保留 \(1\pm\eta\) 同时使全部本征值严格正，\(h\) 在任意慢的 \(r\) 处仍有权重 \(\alpha^2\)。

还可取独立平稳隐藏自旋 \(S_{j,t}\)，各自本征值 \(r_j=1-2^{-j}\)。用 Haar 发射密度 \(1+\alpha h(H_t)\sum_{j\ge1}2^{-j}S_{j,t}\)。隐藏空间的有限 Walsh 乘积构成正交基，每个非常数基元本征值严格小于 1。发射残差由一步转移消去，因此常数是真空的唯一不变态，且 \(n\ge1\) 时
\[
   \langle h,P^nh\rangle=\alpha^2\sum_{j\ge1}4^{-j}(1-2^{-j})^n
                            \asymp\alpha^2 n^{-2}.
\]
对 \(j\ge\lceil\log_2 n\rceil+1\) 用 \((1-2^{-j})^n\ge1/2\) 给下界。上界在 \(j=\lfloor\log_2 n\rfloor\) 处分拆，其左侧用 \((1-2^{-j})^n\le e^{-n2^{-j}}\) 后求和。三个模型检验的是由条件混合推断时间谱的逻辑。Wilson 作用的额外动力学能否排除这些谱尾仍须证明。[着色、四状态真空核与幂律自检](winding_spectrum.py)

## 截面、对称性与极限

每条直线一次选一个基点。平移整个截面可以重做同一估计。把同一根线的多个基点同时纳入联合矩阵律会产生严格的共轭关系，其迹完全相等。任意统一有界的少数平移线性组合可用三角不等式估计绝对误差，归一化的投影误差还取决于该线性组合的范数。基点改变对单条迹没有影响。基点规范变换作用为各矩阵的共轭，故 \(\sigma(H)\) 对切片规范群稳定，\(\Pi\) 与规范投影交换。若截面破坏空间平移或立方对称，在既定动量或立方表示中使用 (5) 需要该投影保持所选扇区。公式 (1)–(4) 的单向量估计直接适用于扇区中属于 \(\operatorname{ran}\Pi\) 的观测。

有限时间周期的 Wilson 律是迹态。在固定空间先取无限时间极限，有限格正核的 Perron 真空给出上述平稳过程。逐边条件估计若对所有外部统一，则对柱函数的联合上下测度界可传给此极限，继而按单调类扩至完整外部；这一步无需随空间大小一致的谱隙。再令空间体积或物理尺度变化时，(4) 控制的是这一列归一化的绕线观测。穿过整个空间周期的直线并无固定的局域支持，向指定连续纯相或其局域可观测量传递投影仍需要另证观测与极限的对应。
