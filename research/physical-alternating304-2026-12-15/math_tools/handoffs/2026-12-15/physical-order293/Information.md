# 决定次序需要多少关于原场的信息

沿 [AS1–4](Steer.md) 的任一固定横距、同一份原 Wilson 场，\(k/\beta\to c\in(0,\infty)\)。以下两种问题分别给出普适必要界和随机码本的精确答案。\(c\) 是本页的步数比，\(d_*=\sqrt{\det C}\)。对数用自然底。

## 1　任意报告、自适应选择和确定码本

给原场 \(U\) 后以任意随机规则选 \(\sigma\)。记 \(I=I(U;\sigma)\)，则
\[
 E\,{\rm dist}(G_\sigma,W)\le C_{h,h',c}
                [\sqrt{I/k}+n^{-1/3}].                            \tag{IF1}
\]
若有事先独立于原场的共享随机数，则可先固定共享随机数，再在右端用条件互信息。特别地，预存 \(M\) 条路时，即使看完场和目标再选，
\[
 E\max_{\sigma\ {\rm 在表中}} {\rm dist}(G_\sigma,W)
     \le C_{h,h',c}[\sqrt{\log(M)/k}+n^{-1/3}].
\]
故 \(\log M=o(k)\) 时整个表缩到中点。把 \(W\) 本身看成均匀群元并不能改变这个相对量。

**分组计费。** 此处改取 \(b=\lfloor n^{2/3}\rfloor\)。沿纵向取不重叠连续 \(b\) 步，余段按 \(O(b/\beta)\) 收费。记 \(B_j\) 为包住第 \(j\) 段的边长 \(O(b)\) 四维盒，\(U_j\) 为其原边。按纵向周期距离把这些盒分为有界种颜色，同色中心相距至少 \(1024 b\)。可用有界度图的贪心着色，包含首尾相邻。由 [D1](../physical-regulator291/Log.md) 取 \(R\in[32b,64b]\) 的二幂，同色此前各盒 \(U_{<j}\) 都在允许的外部，故
\[
        I(U_j;U_{<j})\le C.
\]
同色链式给
\[
 \sum_{j\text{ 同色}} I(U_j;\sigma)
 \le\sum_j [I(U_j;U_{<j})+I(U_j;\sigma\mid U_{<j})]
 \le C\#\{j\text{ 同色}\}+ I.                                   \tag{IF2}
\]
这里只在一色内求和，最后有限次相加。允许 \(\sigma\) 读全部颜色。

**与高斯表比较。** 每块另按 AS3 的耦合，缓冲改回 \(R\asymp n\)，由 \(U_j\) 生成含规变和高斯变量的参考样本 \(Y_j\)。生成时给定 \(U_j\) 后不再读 \(\sigma\)。不同块不要求在重叠处拼成一份场。令 \(\sigma^{(j)}\) 为该块符号，
\[
           I_j=I(Y_j;\sigma^{(j)})\le I(U_j;\sigma),\qquad
           I_j\le b\log 2 .
\]
以 AS3 中的 \(V_a=X_{a,1}\times X_{a,2}\) 记高斯样本的线性化叉乘。对于任意固定号序及 \(0\le t\le t_0(h,h')\)，
\[
 \log E\exp\{t|\textstyle\sum_{a\in j}\sigma_a V_a|\}
                          \le\log8+C b t^2 .                     \tag{IF3}
\]
模长由三个坐标绝对值和上控，枚举八种线性方向。每个方向得到中心二次型，其高斯协方差算子由 AS3 的可和交叉上端控制，二次型矩阵逐位分块且范数有界。白化后至多 \(6b\) 个有界本征值 \(\lambda_i\)，和为零。用 \(-\log(1-x)-x\le x^2\) 对 \(|x|\le1/2\) 即证。

以独立乘积为参考，熵变分、\(I_j\le b\log2\) 和 IF3 得
\(E|\sum\sigma_a V_a|\le C\sqrt{b(1+I_j)}\)。
转回每块实际有序位移时，AS3 的坏耦合及小角损失与选择无关，因为都由绝对和控制，且在块首重置的公共旋转不改模。AS4 另付 \(C b^2/\beta^2\)。故
\[
 E\,{\rm dist}(G_\sigma,W)\le
 \frac C\beta \sum_j\left(\sqrt{b(1+I_j)}+
                    b^2/n+b^5/\sqrt\beta+b^2/\beta\right)
                    +C b/\beta .
\]
对首项应用 Cauchy 与 IF2，即得 IF1。

## 2　均匀随机号序在同一张场上的大偏差

令
\[
 F(\theta)=\int_0^\infty e^{-s}\log\cosh(\theta s)\,ds,\qquad
 J(q)=\sup_{\theta\ge0}\{\theta q-F(\theta)\}\quad(q\ge0).
\]
\(F'(0)=0,\ F''(0)=2\)，严格凸，导数增至一。由
\(F(\theta)=\theta-\log2+\int e^{-s}\log(1+e^{-2\theta s})ds\)
得 \(J(1)=\log2,\ J(q)=+\infty\) 当 \(q>1\)，且 \(J\) 在 \([0,1]\) 连续严格增。近零 \(J(q)=q^2/4+o(q^2)\)。

给定 \(U\) 后从全部 \(2^k\) 张表等概率抽一张，记 \(\mu_U\) 为 \(G_\sigma W^{-1}\) 的条件律。对三球中固定闭集 \(F_0\) 及开集 \(O\)，有
\[
 \begin{split}
 \limsup k^{-1}\log\mu_U(F_0)
    &\le-\inf_{x\in F_0}J({\rm dist}(1,x)/(cd_*)),\\
 \liminf k^{-1}\log\mu_U(O)
    &\ge-\inf_{x\in O}J({\rm dist}(1,x)/(cd_*)).
 \end{split}                                                     \tag{IF4}
\]
这是依原场概率的单边断言。给定任一严格余量，违反该边的原场概率趋零。右端为负无穷时对每个有限负门槛理解。两边用的号序在给场前服从均匀乘积。

**闭集上界。** 取 AS2 的块长 \(b\)，\(y_a=\beta\zeta_a/d_*\)。
给定原场每个满块的归一对数矩函数为
\[
       F_j(v)=b^{-1}\sum_{a\in j}\log\cosh(v\cdot y_a).
\]
对每个固定 \(R\)，由 AS3（取有限半径网再用 Lipschitz）有
\[
 E\frac bk\sum_j\sup_{|v|\le R}|F_j(v)-F(|v|)|=o(1).
                                                                    \tag{IF5}
\]
因对整球方向同时比较，原前缀可任意旋转。AS4 的全段误差与余段总角长同时为 \(o_{\Pr}(1)\)，且不依赖符号。设 \(s_0={\rm dist}(1,F_0)\)。若落在闭集内，则
\[
    \frac{d_*}\beta\sum_j\left|\sum_{a\in j}\sigma_a y_a\right|
                                      \ge s_0-o_{\Pr}(1).
\]
取固定网使每个方向至少保留 \(1-\epsilon\) 的内积，每个块各自选一个网点。枚举总数的对数为 \(O_\epsilon(k/b)=o(k)\)。指数 Markov 和 IF5 给任一固定 \(\theta\) 的上端
\(F(\theta)-\theta(1-\epsilon)s_0/(cd_*)+o_{\Pr}(1)\)。
令余量下行、再取最优即可。空集约定自明。

**开集下界。** 任取 \(x=\exp(cd_*q v)\in O\)，其中 \(|v|=1\)，\(0\le q<1,\ cd_*q\le\pi\)。边界 \(q=1\) 的点由开性和连续性逼近。取 \(F'(\theta)=q\)，给场后各位独立，概率比相对公平币为
\[
       \frac{\exp(\theta\sigma_a v\cdot y_a)}
                  {\cosh(\theta v\cdot y_a)} .
\]
每块的平均位移期望为 \(\nabla F_j(\theta v)\)。由凸函数在三个坐标上的左右差商和 IF5，
\[
             \frac bk\sum_j|\nabla F_j(\theta v)-qv|
                        \ \longrightarrow\ 0
\]
依原场概率成立。先固定差商步长再趋零。块内中心涨落的条件平方和不超过 \(\sum_{a\in j}|y_a|^2\)，故按块取模、按 \(k\) 归一后平均损失 \(O(b^{-1/2})\)。AS4 和双不变距离给有序积在这份倾斜律下趋 \(x\)。对数似然比的条件方差至多 \(\theta^2\sum |y_a|^2\)，其除以 \(k\) 后的均值由 IF5 和梯度收敛趋 \(J(q)\)。对 \(O\) 中对数比不超过 \(k(J(q)+\epsilon)\) 的点换回公平律，证明 IF4。这里全部条件收敛都对原场依概率成立。

## 3　随机保存和最省相对熵的半径

先独立于 \(U\) 抽取 \(M\) 张均匀号序，允许重复，或均匀不放回。若
\((\log M)/k\to R\in[0,\log2]\)，则该表上的全部 \(G_\sigma W^{-1}\) 在双向 Hausdorff 距离下依概率趋于
\[
           \mathbb B\big(cd_* J^{-1}(R)\big).                    \tag{IF6}
\]
大于半径的闭集用 IF4 和并界。严格小于半径的每个固定开邻域用 IF4 和漏掉概率 \(\le\exp(-M\mu_U(O))\)。对内缩球取有限网再趋边界。\(R=0\) 只需上端。由有界性，存在同样收敛的确定性码本。对小时率 \(R\downarrow0\)，先送原场极限再降 \(R\)，未饱和半径为 \(2cd_*\sqrt R(1+o(1))\)。

若目标为 \(x\)，距离 \(s<cd_*,\ s\le\pi\)，只收取给场后选串的条件律相对**全部公平号序**的 KL，则使 \(G_\sigma W^{-1}\) 依概率趋 \(x\) 的最小渐近每步平均费用恰为 \(J(s/(cd_*))\)。上端用 IF4 下界中的倾斜，单位步 KL 在 \([0,\log2]\)，期望也收敛。下端对 \(x\) 的任一闭邻域作二元数据处理，按原场中 IF4 上界成立的部分积分，再缩邻域。边界 \(s=cd_*\le\pi\) 由 AS1 取最近词，上端 \(\log2\)，下端不变。

最后这份 KL 含选择后的边缘偏置。它等于 \(I(U;\sigma)+D(\mathcal L(\sigma)\Vert{\rm 公平表})\)。因此 IF6 是均匀随机码本的精确值，不能由此把同一常数赋给全部预置码本。任意表的普适界见 IF1。
