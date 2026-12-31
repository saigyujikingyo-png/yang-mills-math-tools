# 整层的可生成近似与相对熵

取 [LAW (11)](LAW.md) 的紧连通半单群和周期条件。
本页的结论同时控制全部原时间键。没有给出随格点数一致的总变差小量。

## 1　从两份重抽到单份

\(Q=R(q)\)，\(R=\operatorname{Ad}\)，对每点以 \(\widehat Q_x\)
为 \(E_*Q_x\) 在紧群 \(R(G)\) 上的一个最近点，按固定可测法处理平手。
选定其任一提升 \(\hat q_x\)。在 \(\bar G=G/Z(G)\) 的几乎处处开测地注入域上取
\[
        u_x=\sqrt\beta\,\log_{\bar G}(q_x\hat q_x^{-1}) .
\]
若 \(J\) 为指数坐标中的未归一体积密度，则 \(J(0)=1,\ J\le1\)，
因为指数微分左搬回后为正交矩阵的平均。
以 Haar 为底，割点集可忽略。也可直接在单位元有界切空间球内按最短对数选原像，
用 Sard 定理去除临界值，在正则值邻域取全部局部逆，按长度及固定坐标择一。
最近原像的同长歧义只在零测集，因为各支距离平方的梯度为对应末速度的两倍。
这也说明选择不需指定全局连续规范。

在 [COUPLE](COUPLE.md) 的耦合下
\[
      \sup_x E|u_x-W_x|^2\longrightarrow0,\qquad
      W=G_t d_X^* z .                                                \tag{20}
\]
证明按每个点进行。独立重抽差的 \(\epsilon^{-2}|Q-Q'|^2\) 一致可积，
故 \(\epsilon^{-2}|Q-E_*Q|^2\) 及 \(\epsilon^{-2}|Q-\widehat Q|^2\)
也一致可积。紧嵌入 \(R(\bar G)\) 附近投影的法向偏差
\(|\widehat Q-E_*Q|\le C E_*|Q-\widehat Q|^2\)，由切向一阶条件和二次余量。
所以此偏差除以 \(\epsilon\) 在均方下趋零。
由 (11)，
\[
 \epsilon^{-1}(Q'-Q)=\mathrm{ad}(W'-W)\,\widehat Q+o_{L^2}(1).
\]
对撇号一份积分，得
\(\epsilon^{-1}(Q-\widehat Q)=\mathrm{ad}(W)\widehat Q+o_{L^2}(1)\)，
在注入域内反演，域外的固定小邻域补集用一致可积，便得 (20)。

## 2　单根中心信息与全表的差

写 \(c=|Z(G)|\)，\(\sigma_x\in Z(G)\) 由
\(q_x=\sigma_x\exp(\epsilon u_x)\hat q_x\) 定义。
共同中心平移是给定 \(X,Y\) 后时间层的严格对称，故
\(\Pr_*(\sigma_x=z\mid u)=1/c\)。
但给完整 \(u\) 后中心表的剩余熵每点趋零，不能支付 \(V\log c\)。
在空间生成树上，给 \(u,X,Y\)，由电面中最接近单位的中心选择
\(\sigma_x\sigma_y^{-1}\)。真 \(P_e\) 在单位元足够小的固定邻域内时，
选择严格正确。由面尾界及二元错误位编码，存在 \(c_0>0\) 使
\[
 \log c\le H(\sigma\mid u,X,Y)
       \le\log c+C V e^{-c_0\beta}.                                 \tag{21}
\]
这里用 \(\log c=0\) 时按平凡情况处理。逐条件熵一律先在同一给定片内计算后取期望。
没有将整树无误差当作高概率事件。

指数坐标的 \(-\log J\) 亦须计费。令 \(\eta=1/J\)，
相对 \(\bar G\) 概率 Haar 有 \(\int\eta\le C\)，
因为积分拉回后只留一个有界切空间域。逐点原条件密度相对 Haar 上端
\(C\beta^{D/2}\)，见 [ENTROPY](ENTROPY.md) §2，域外
\(A=\{|\epsilon u_x|>r\}\) 的概率 \(p=O_r(\epsilon^2)\)。
于是 \(E[1_A\log\eta]\le p\log(C\beta^{D/2}/p)=o(1)\)，
小球内由连续性和依概率收敛得 \(E|\log J|\to0\)。

对固定两片正密度，逐根坐标换元给精确式
\[
 h_*(q)=h_{\rm Leb,*}(u)+H_*(\sigma\mid u)
    + E_*\sum_x\log J(\epsilon u_x)
    + V\left(D\log\epsilon-\log\mathcal V_G\right).
\]
这里每个中心分支都按 \(\mathcal V_G\) 计，若从商群计算，
必须另把条件密度从 \(\mathcal V_{\bar G}\) 转为 \(\mathcal V_G\)。
由 (17)、(21)，在外层 \(L^1\) 中
\[
 V^{-1}h_{\rm Leb,*}(u)\ \longrightarrow\
             \tfrac D2\big(\log(2\pi e)-b_3\big).                   \tag{22}
\]

## 3　可抽取的整张近似表

给定两片，用 \(H=d_X^*d_X\)，\(j\) 为任意满足 \(1\ll j\le L^2\) 的整数。
取 \(C_j=G_j=\frac1{12}\sum_{i<j}(I-H/12)^i\)，抽一份**独立于原时间键**
的条件高斯 \(N(0,C_j)\)。则
\[
 \boxed{\quad V^{-1} E\,D_{\rm KL}
          \big(\operatorname{Law}_*(u)\,\Vert\,N(0,C_j)\big)
                     \longrightarrow0 .\quad}                     \tag{23}
\]
\(C_j\) 的谱在 \([1/12,j/12]\) 内。这一截断保留所有方向。

先验算对数行列式。写 \(b=1-\lambda/12\)。
对 \(0\le\lambda\le12\)，
\[
 0\le \log C_j(\lambda)-\log C_l(\lambda)
  \le\sum_{i=l}^{j-1}b^{\lfloor i/2\rfloor}\,{2\over i},\qquad
                        1\le l\le j .
\]
利用 \(\log(1+x)\le x\)，分母 \(\sum_{h<i}b^h\)
以前一半项下控即可。故按自由回返的 \(Ci^{-3/2}\) 上端，
归一迹的尾不超过 \(Cl^{-3/2}\)。固定 \(l\) 时
\(\log C_l(H)\) 可在全谱上用多项式一致逼近。
各固定闭路在 \(X\) 上趋平，因而
\(\frac1V\log\det C_j\to-D b_3\) 在 \(L^1\) 中成立。

二次项因 \(\|C_j^{-1}\|\le12\)，可由 (20) 换成 \(W\)。
在谱上 \(0\le C_j^{-1}-H\le12/j\)，
\(W\) 的条件协方差为 \(G_t H G_t\)，逐点二矩有界。故
\[
 V^{-1}E_*\langle W,C_j^{-1}W\rangle
  =V^{-1}\operatorname{Tr}(1-K_X^t)^2+O(1/j)=D+o(1),
\]
仍用自由回返控制。正态密度的交叉熵减 (22) 即 (23)。
同一高斯还给 (20) 意义的均方近似。将 \(G_t H G_t\) 与 \(C_j\)
按共同本征基耦合，逐谱平方根差平方至多
\(C_{\max(j,t)}-C_{\min(j,t)}+G_t K_X^t\)，
逐点迹由自由核界为 \(O(1/\sqrt{\min(j,t)})\)。

最后按 (21) 的树规则生成中心元，第一根均匀，每个边预测给
\(1-e^{-c_0\beta/2}\) 的质量，其余给均匀底。由真实误码率，
原中心表对这一条件试律的交叉熵至多 \(\log c+O(V e^{-c_0\beta/2})\)。
高斯落在对数坐标域外时，以固定平移回原群或直接取指数，规则自行延拓。
由数据处理，生成的整层群值律也满足 (23) 的每点相对熵结论。
这个结论允许后验均值 \(\widehat Q_x\) 作为参数，尚未给它的快速算法。
