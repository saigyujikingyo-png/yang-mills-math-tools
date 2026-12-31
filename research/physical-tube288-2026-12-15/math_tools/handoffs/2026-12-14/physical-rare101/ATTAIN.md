# 一条边的可用事件和两种反向不等式

本页以 [TILT (R10)](TILT.md) 与 [REPORT (R13)–(R15)](REPORT.md) 为输入。
所有极限取 [README](README.md) 的列。给定的高斯倾斜 \(H\) 可按下面两个目标分别选择。

## 1　先抽报告，再抽边事件

对每个报告值 \(\lambda\) 取原未改权律 \(P\) 在 \(\{\Lambda=\lambda\}\) 上的限制，
按同一报告坐标保留 \(U,V',X,Y\)，所得**次概率**记作 \(p_\lambda\)。
它在 \(X,Y\) 上的投影至多 \(P_b\)。记
\[
 G_\lambda=\bigotimes_{\rm 成功胞}G,\quad
 \mathcal G_\lambda=G_\lambda K_\lambda^-K_\lambda^+,\qquad
 L_\lambda=D(H_\lambda\Vert G_\lambda),\quad L_*=\sum_{\rm 全胞} d_c .
\]
对次概率仍用 \(D(q\Vert p)=E_q\log(dq/dp)\)。
按数据处理、(R10) 和 (R13)
\[
 E_\Lambda D(q_\Lambda\Vert p_\Lambda)
       \le D(Q\Vert P)+H_Q(\Lambda)\le L_*+o(\mathcal N).
\]
\(0\le L_\Lambda\le L_*=O(\mathcal N)\)，(R4) 和每胞多项式上界给
\(E_Q(L_*-L_\Lambda)=o(\mathcal N)\)。先由 (R15) 和这个期望界取概率 \(1-o(1)\) 的报告集，
使两项均为 \(o(\mathcal N)\)。在其中取 \(D(q_\lambda\Vert p_\lambda)\) 最小的一份。
此项非负，故固定的这份报告满足
\[
 D(q_\lambda\Vert\mathcal R_\lambda)=o(\mathcal N),\qquad
 D(q_\lambda\Vert p_\lambda)\le L_\lambda+o(\mathcal N).
                                                                  \tag{R16}
\]
以下都用这一份报告。对每个固定 \(\varepsilon>0\)，存在同一条边的可测事件 \(E\)，使
\[
 \mathcal R_\lambda(E)\ge e^{-o_\varepsilon(\mathcal N)},\qquad
 \begin{cases}
 p_\lambda\ge e^{-L_\lambda-2\varepsilon\mathcal N}\mathcal R_\lambda,\\
 p_\lambda\ge e^{-3\varepsilon\mathcal N}\mathcal G_\lambda
 \end{cases}
                       \quad\text{在 }E\text{ 上}.                 \tag{R17}
\]

**高斯尾的统一估计。** 两个同均值高斯 \(\mu,\nu\) 的相对协方差特征值
\(0<a_i\le2\) 时，在 \(\mu\) 下
\[
 \log(d\mu/d\nu)-D(\mu\Vert\nu)
       \ \overset{\rm law}=\ \tfrac12\sum_i(a_i-1)(Z_i^2-1),\qquad
 D(\mu\Vert\nu)=\tfrac12\sum_i(a_i-1-\log a_i).
                                                                  \tag{R18}
\]
\(Z_i\) 独立标准正态。故 \(|\theta|\le1/2\) 时，中心化矩母函数对数
\(\le C\theta^2 D(\mu\Vert\nu)\)，因为
\((a-1)^2\le C(a-1-\log a)\) 对 \(0<a\le2\) 成立。
若散度为 \(O(\mathcal N)\)，则任一固定 \(\varepsilon\mathcal N\) 级正负尾均为
\(O(e^{-c_\varepsilon\mathcal N})\)。这避免按全部原始模态数而丢失指数。

**证明 (R17)。** 先在 \(q_\lambda\) 中取
\(\log(dq_\lambda/dp_\lambda)\le L_\lambda+\varepsilon\mathcal N\)。
因负部均值至多 \(1/e\)，由 (R16) 和 Markov，该事件有正的概率下端，依赖 \(\varepsilon\)。
再交上
\[
 \log(dq_\lambda/d\mathcal R_\lambda)\ge-\varepsilon\mathcal N,\qquad
 \log(dH_\lambda/dG_\lambda)\ge L_\lambda-\varepsilon\mathcal N .
\]
第一项的坏概率至多 \(e^{-\varepsilon\mathcal N}\)。
第二项由 (R18) 在 \(\mathcal R_\lambda\) 下的指数尾和 (R16) 的二元 KL 投影，
在 \(q_\lambda\) 下的坏概率为 \(o(1)\)。取共同支配测度下 \(q_\lambda\) 密度为正的部分，
所得交集即为 \(E\)。两条点态比较直接相乘，且
\[
  q_\lambda(E)\log(1/\mathcal R_\lambda(E))
       \le D(q_\lambda\Vert\mathcal R_\lambda)+\log2=o(\mathcal N).
\]
因 \(q_\lambda(E)\) 有正下端，这给 (R17)。
这里没有从小 KL 推出参考律对真律的一致下界。

## 2　非负混合的指数小抽样误差

对 (R1)，取 [GAUSSIAN §1](../physical-costaudit100/GAUSSIAN.md) 的 \(H\)
及其种子 \(C\)。按该页 (C5) 选 \(\eta=\tanh v\)，\(\rho\ge c_D\) 时取 \(\eta=0\)。
以 \(\mathcal R_\lambda\) 为目标，附上这些条件高斯种子，记联合律为 \(R\)，
边读数 \(S=(U,V',X,Y)\)。补核只读本侧标准变量。
给种子后，令 \(M_C=R_{S|C}\)，令 \(J_C\) 为 \(M_C\) 的两侧条件边缘之积。
由 (C1) 的等号构造，
\[
 \begin{aligned}
  E_R\log(dM_C/d\mathcal R_\lambda)&=W_\lambda\le W_\eta\mathcal N+o(\mathcal N),\\
  E_R\log(dM_C/dJ_C)&=L_\lambda\le E_\eta\mathcal N+o(\mathcal N).
 \end{aligned}
\]
\(W_\lambda\) 为成功胞对应 \(w_\eta(r)\) 之和。
两行对数都与补端核无关。首行比较种子和读数的联合高斯与分块边缘积，
白化后相对协方差至多二倍单位阵。次行给种子后消去平移，
比较条件高斯与其两侧边缘积，同样适用 (R18)。
所以两行超过各自期望加 \(\varepsilon\mathcal N\) 的概率都至多 \(O(e^{-c_\varepsilon\mathcal N})\)。

取 \(n=\lceil\exp(W_\lambda+2\varepsilon\mathcal N)\rceil\)
份独立种子 \(C_j\)。令 \(M'\) 为等权混合 \(n^{-1}\sum M_{C_j}\)，
每一项删掉次行似然超限的部分。存在一份字典使
\[
 \|M'-\mathcal R_\lambda\|_1=O(e^{-c'_\varepsilon\mathcal N}),\qquad
 M'\le e^{L_\lambda+\varepsilon\mathcal N}\,
                                n^{-1}\textstyle\sum_j J_{C_j}.     \tag{R19}
\]
确实，删去的期望质量为指数小。估计未删混合的一范误差时，
先在首行阈值 \(W_\lambda+\varepsilon\mathcal N\) 截断。
尾的平均质量及期望损失各至多第一条尾概率。
对留下的密度在 \(\mathcal R_\lambda\) 下积分方差，上端为
\(n^{-1}\exp(W_\lambda+\varepsilon\mathcal N)\)，再用 Cauchy 即得。

在 (R17) 的 \(E\) 上取 \(M'\) 与 \(\mathcal R_\lambda\) 的公共部分，
质量至少 \(e^{-o_\varepsilon(\mathcal N)}\)，因 (R19) 的误差为指数小。
乘 \(e^{-L_\lambda-2\varepsilon\mathcal N}\)，再投影到 \(X,Y\)，
即得真原片与至多 \(n\) 项非负乘积混合的公共次概率。
若 \(n>k\)，分成 \(\lceil n/k\rceil\) 组，每组归一。用
\(\min(p,\sum_j q_j)\le\sum_j\min(p,q_j)\)
可选到公共质量至少为原来的 \(1/\lceil n/k\rceil\) 的一组。
因 \(W_\eta\le\rho\)，这一笔至多损失 \((2\varepsilon+o(1))\mathcal N\) 的对数。
令 \(\varepsilon\downarrow0\) 得负对数上极限 \(\le E_\eta=\mathcal E_D(\rho)\)。
与 (C13) 合并即得 (R1)。

## 3　一次边事件传到两种循环配对

对 (R2)，令 \(\Gamma_0,\Gamma_1\) 为成功胞的 \(G_\lambda\) 按两种配对形成的积，
令 \(H_*=\sqrt{\Gamma_0\Gamma_1}/Z\)，
\(Z=\int\sqrt{\Gamma_0\Gamma_1}=e^{-S_*}\)，
\(S_*=\sum_{\rm 成功模} f_p(r_\nu)\le(s_{D,p}+o(1))\mathcal N\)。
用 \(H_*\) 的一条边边缘作 (R7) 的 \(H_\lambda\)。
逐胞高斯的构造预先固定，删去失败胞和取边缘可交换。
沿偶环的反射和旋转，全部有向的左右边缘相同。
每个左、右顶点分别独立加 \(K^-_\lambda,K^+_\lambda\)，
相应的整环律记 \(\widehat H_*,\widehat\Gamma_\alpha\)。
现在 \(\widehat H_*\) 的每条边都有 (R17) 的 \(\mathcal R_\lambda\) 边缘。

令 \(E_{\rm all}\) 要求每条边都满足同一个 \(E\)。则
\[
       \widehat H_*(E_{\rm all})
             \ge \big[\mathcal R_\lambda(E)\big]^{2p}
             \ge e^{-o_\varepsilon(\mathcal N)}.                  \tag{R20}
\]
证明取两侧底 \(du\,K^-_\lambda(dx|u),dv\,K^+_\lambda(dy|v)\)，
\(A=\sqrt{G_\lambda(u,v)}\) 是 Hilbert–Schmidt 核，\(A_E={\bf1}_E A\)。
偶环未归一积分别为 \(Z=\|A\|_{2p}^{2p}\)
和 \(Z\widehat H_*(E_{\rm all})=\|A_E\|_{2p}^{2p}\)。
只插入一条 \(A_E\) 时，Schatten Hölder 给
\(Z\mathcal R_\lambda(E)\le\|A_E\|_{2p}\|A\|_{2p}^{2p-1}\)，得证。
允许 \(K^\pm\) 奇异，核的二范仍由概率核归一给出。
这里依赖重复的是同一条可用边条件，并没有将两个分别小 KL 的配对律直接相交。

由交换两套配对的反射，
\(D(H_*\Vert\Gamma_\alpha)=S_*\) 对两者都成立。
相对协方差至多二，补核不改似然比。由 (R18)，
\(\log(d\widehat H_*/d\widehat\Gamma_\alpha)\le S_*+\varepsilon\mathcal N\)
同时对两者成立的补集概率为 \(O(e^{-c_\varepsilon\mathcal N})\)。
与 (R20) 相交仍剩 \(e^{-o_\varepsilon(\mathcal N)}\) 的质量。
其上用 (R17) 第二行于每套配对各 \(p\) 条边，
\[
   p_\lambda^{(\alpha)}
       \ge e^{-3p\varepsilon\mathcal N}\widehat\Gamma_\alpha
       \ge e^{-S_*-(3p+1)\varepsilon\mathcal N}\widehat H_* .
\]
每套 \(p_\lambda^{(\alpha)}\) 投影后都由相应原片配对真律支配。
因此投影公共次概率、再令 \(\varepsilon\downarrow0\) 即得负对数上端。
合并 (C18) 得 (R2)。不同循环独立取公共次概率的乘积即可。
没有主张副本数随格增长时的余项一致。
