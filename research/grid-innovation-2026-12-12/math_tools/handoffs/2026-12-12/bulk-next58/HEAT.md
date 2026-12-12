# 真粗边上的独立热扩散、后验与任意阶导数

采用 [SKELETON §1](SKELETON.md) 的四维直边乘积 \(Q\)，原场律 \(\mu\)，其推前粗律 \(\nu\)。本页第 1–4 节只要求 \(s\ge4\)，格轴周期足够容纳各方向至少三段，且 \(\beta/\log(1/a)\to c_G>0\)。不要求粗作用仍是 Wilson 形式。以 \(P_t\) 表示**全体粗边**同时独立的单位三球热半群，生成元为逐边 \(\tfrac12\Delta\) 之和。每边的热核是以单位元为起点的中心概率核 \(k_t\)，参照概率 Haar。

固定 \(p>0\)。置
\[
                  \tau=c_p s/(2\beta),\qquad \epsilon=o_R(a^p).
\]
有一个扩充原概率空间的事件 \(G\) 和残余粗律 \(\rho\)，满足
\[
 \begin{split}
 &P(G^c\mid\text{全部原边})\le\epsilon,\\
 &\nu_G:=\operatorname{Law}(Q\mid G)=\rho P_\tau,\qquad
      1-\epsilon\le\frac{d\nu_G}{d\nu}\le (1-\epsilon)^{-1}.
 \end{split}                                                       \tag{38}
\]
故总变差距离也至多 \(\epsilon\)。事件 \(G\) 只用于构造扩充律，残余变量不是预先假设的独立粗场。

取 \(M=E_\mu[F\mid Q]\)，\(\delta=\|F-M(Q)\|_{2,\mu}\)。有
\[
 \boxed{\quad
 \mathcal D_\tau(M):=
       \int\big(P_\tau |M|^2-|P_\tau M|^2\big)\,d\rho
       \le (1-\epsilon)^{-1}
              \left(\delta+C\sqrt{E_\mu\|D_{\mathcal J}F\|^2}\right)^2 .
 \quad}                                                           \tag{39}
\]
\(\mathcal J\) 是每条粗直边删去首、末根后其余小边的并集，导数为原单位三球梯度。对所有正整数 \(k\)，用 \(D^k\) 表示全部粗边左旋生成元的**有序** \(k\) 次导数，范数取所有有序指标的平方和，则
\[
      \sum_{k\ge1}\frac{\tau^k}{k!}\int \|D^k P_\tau M\|^2\,d\rho
                                  \le \mathcal D_\tau(M).             \tag{40}
\]
全体方向和全阶数使用同一费用。第 4 节给出返回原粗律的可逆操作。

## 1　同时独立的小边与统一方差界

给定 \(\mathcal E\)，即除 \(\mathcal J\) 外的全体原边。任何一张单位面至多含 \(\mathcal J\) 中一条边。两条同向平行边须在某个横方向相隔一格，而骨架直线在该方向的不同位置相隔至少 \(s\)。不同向的两条边若共面必在顶点相接，骨架上这种交点只能是粗顶点，邻接的首末根已经删去。

所以在 \(\mathcal E\) 下选中的小边独立，每条的四元数 \(q\) 有密度
\[
                    Z_\kappa^{-1} e^{\kappa u\cdot q},
                  \qquad |u|=1,\quad 0\le\kappa\le6\beta .           \tag{41}
\]
每条边只接触六个面，且每一面在四元数上是常数减一个单位线性泛函，得到该上端。

(41) 的 Poincaré 常数有绝对上界。取极轴 \(u\)，角度 \(\theta\) 的密度正比于 \(w(\theta)=\sin^2\theta\,e^{\kappa\cos\theta}\)，横向为均匀二球。\(w\) 先增后减，峰点 \(\theta_0\) 满足 \(2\cos\theta_0=\kappa\sin^2\theta_0\)。从峰点沿两侧积分，用 Cauchy 和各侧单调性得
\[
       \int|f(\theta)-f(\theta_0)|^2w(\theta)d\theta
                              \le\pi^2\int|f'(\theta)|^2w(\theta)d\theta .
\]
均匀二球的方差由独立两点差平方的一半表示，沿最短测地线积分时长度至多 \(\pi\)，插值点因旋转对称仍均匀，故也有绝对常数的梯度界。三球梯度中横向系数为 \(\sin^{-2}\theta\ge1\)，分解方差并在各小边上张量化即得
\[
                  E\operatorname{Var}(F\mid\mathcal E)
                           \le C E_\mu\|D_{\mathcal J} F\|^2 .       \tag{42}
\]

## 2　热钟在逐个固定方向下的下尾

对 \(0<\kappa\le6\beta\) 取 \(t=1/\kappa\)。令 \(B_v\) 为从 \(u\) 出发的四维标准 Brownian 运动，\(0\le v\le t\)。给定 \(|B_t|=1\) 后，\(B_t\) 的方向密度恰为 (41)，由 Euclidean 高斯密度直接得到。给定整个半径过程后，端点方向的条件律为从 \(u\) 出发的三球热核，随机时长
\[
                            T=\int_0^t |B_v|^{-2}dv.                \tag{43}
\]

说明 (43) 及零概率端点的条件化。四维 Brownian 从非零点出发几乎必然不碰零，由 \(|x|^{-2}\) 的调和性在同心环域上停时即可。取半径过程 \(R\) 和独立的三球 Brownian \(Z\) 从 \(u\) 出发。极坐标生成元
\(\tfrac12(\partial_r^2+3r^{-1}\partial_r+r^{-2}\Delta_{S^3})\)
表明 \(R_v Z_{\int_0^v R_w^{-2}dw}\) 为四维 Brownian。也可对四个坐标及其两两乘积用此生成元验证连续鞅及单位二次变差，先在环域内停止再放开。因而给定半径路径得到 (43)。条件 \(|B_t|=r>0\) 可先以密度正比 \(e^{\kappa r u\cdot q}\) 选方向 \(q\)，再取从 \(u\) 到 \(r q\) 的四维 Brownian 桥。对任一固定 \(r>0\)，该桥几乎必然不碰零，在 \(t\) 前每个紧子区间上由绝对连续性得到，终点本身也不为零。故桥的半径最小值为正。沿连续变化的 \(r\) 用同一个中心桥，测试有界连续的钟函数和端点函数时可用支配收敛。前述条件恒等式因此从几乎处处的 \(r\) 延到指定的 \(r=1\)。

关键在于下一条界允许再固定**方向**。对所有 \(q\in S^3\)，
\[
               P(T<c_p/\beta\mid B_t=q)
                        \le 16\exp[-\beta/(128c_p)] .                \tag{44}
\]
事实上给定 \(B_t=q\) 后，路径为范数至多一的线性插值加
\(\sqrt t\) 倍单位时长的标准中心四维桥。若 \(T<c_p/\beta\)，则
\(\sup_v |B_v|>\sqrt{t\beta/c_p}\)。因 \(t\ge1/(6\beta)\)，取 \(c_p\le1/96\) 可令该阈值至少为 4。于是标准中心桥范数的上确界超过 \(\tfrac12\sqrt{\beta/c_p}\)。用 \(W_x-xW_1\) 表示中心桥，范数上确界至多 \(2\sup_x|W_x|\)。逐个实坐标用反射原理及高斯尾即得 (44)。当 \(\kappa=0\) 时直接置 \(T=\infty\)，用 \(k_\infty\) 表示 Haar 律。

因此可在给定**原小边值** \(q\) 后，独立抽取一条上述完整端点桥，只保留时钟。这样得到的联合律恰好是先按径向端点为一的条件法抽取时钟，再给定时钟抽热核方向的联合律。后一个表述中时钟给定后方向服从热核。前一个表述用于逐场付清失效概率。这两种条件化各用在不同的步骤。

## 3　分出确定热时间

给定 \(\mathcal E\)，在每个选中小边上按第 2 节扩充时钟，记 \(G\) 为所有时钟均至少 \(c_p/\beta\)。因为 \(|\mathcal J|\le4L^4\)，由 (44) 取 \(c_p\) 足够小可使
\[
             P(G^c\mid\text{全部原边})
                       \le 64 L^4 e^{-\beta/(128c_p)}
                       =:\epsilon=o_R(a^p).
\]
给定 \(\mathcal E\) 和全部时钟，各条粗边乘积独立，中心为首末根实边和中间各 \(u\) 按原序相乘的结果。其热时间为这条粗边上时钟的总和 \(T_e\)。这是因为三球作为单位四元数群具有双不变度量，热核与固定群元乘法在卷积下对易，热时间可相加。

在 \(G\) 上 \(T_e\ge(s-2)c_p/\beta\ge\tau\)。先从各中心跑热时间 \(T_e-\tau\)，得到残余粗变量 \(R_0\)，再由各自独立的热时间 \(\tau\) 得 \(Q\)。若 \(T_e=\infty\)，先取 Haar，再跑有限时间。若原场已经给出，则用该分解的条件后验补抽 \(R_0\)，保留原 \(Q\) 不动。记 \(\rho=\operatorname{Law}(R_0\mid G)\)，于是 \(\nu_G=\rho P_\tau\)。写
\(w(q)=P(G\mid Q=q)\)，则 \(1-\epsilon\le w\le1\)，
\(d\nu_G/d\nu=w/P(G)\)，得到 (38)。

按条件方差分解，给定 \(\mathcal E\) 后再加入所有时钟及 \(R_0\) 不增加期望条件方差。在 \(G^c\) 上可把 \(R_0\) 设为固定值。因此
\[
 \begin{split}
    P(G)\mathcal D_\tau(M)
       &\le E\operatorname{Var}(M(Q)\mid\mathcal E)\\
       &\le \left(\delta+\sqrt{E\operatorname{Var}(F\mid\mathcal E)}\right)^2.
 \end{split}
\]
最后一行用 \(I-E[\cdot\mid\mathcal E]\) 的二范数收缩。结合 (42) 即得 (39)。这个比较没有因全空间选中小边的数量而放大导数费用。

## 4　后验和原粗律上的可逆更新

记 \(K_\tau(r,q)=\prod_e k_\tau(r_e^{-1}q_e)\)。条件于 \(G,Q=q\)，残余变量恰有后验
\[
                   \Pi_q(dr)=
             \frac{K_\tau(r,q)\rho(dr)}
                  {\int K_\tau(v,q)\rho(dv)} .                     \tag{45}
\]
给定 \(q\) 先依 (45) 抽 \(r\)，再由 \(r\) 独立跑各边时间 \(\tau\)，得新粗场。这个算子
\[
           \mathcal B f(q)=\int P_\tau f(r)\,\Pi_q(dr)
\]
是 \(\nu_G\) 上的正半定可逆 Markov 收缩，因为两份新旧粗场给定 \(r\) 独立同分布。等价地 \(\mathcal B=P_\tau^*P_\tau\)，这里 \(P_\tau\) 从 \(L^2(\nu_G)\) 映到 \(L^2(\rho)\)。于是
\[
    \langle M,(I-\mathcal B)M\rangle_{\nu_G}=\mathcal D_\tau(M),
     \qquad \|M-\mathcal B M\|_{2,\nu}^2
                            \le (1-\epsilon)^{-1}\mathcal D_\tau(M).
\]
若要求更新**精确保留原粗律**，取
\[
              \mathcal B_0 f(q)=w(q)\mathcal B f(q)+(1-w(q))f(q).
\]
因为 \(w\nu=P(G)\nu_G\)，该核对 \(\nu\) 可逆且正半定，并有
\[
         \langle M,(I-\mathcal B_0)M\rangle_{\nu}
                                      =P(G)\mathcal D_\tau(M).       \tag{46}
\]
因此 \(\|F-\mathcal B_0 M(Q)\|_{2,\mu}^2\le\delta^2+P(G)\mathcal D_\tau(M)\)，用一次原粗场的正交性即可。式 (45) 没有把残余先验直接当作给定原粗场后的分布。

## 5　任意阶导数及两缝费用

三球热半群与左旋生成元逐个对易。对 \(0\le v<\tau\) 定义
\[
                   H_k(v)=P_v\|D^k P_{\tau-v}M\|^2 ,
                  \qquad D^0 f=f .
\]
由生成元乘法公式 \(H'_k(v)=H_{k+1}(v)\)。这里每次对所有有序导数取平方和，不需交换两个不对易的左旋。各阶均非负，故对任一有限 \(N\)，
\[
           \sum_{k=0}^{N}\frac{v^k}{k!}\|D^kP_\tau M\|^2
                          \le H_0(v)\le P_\tau |M|^2 .
\]
最后一项用 Jensen。取 \(v\uparrow\tau\)，积分并令 \(N\to\infty\) 得 (40)。有界可测 \(M\) 足够，因为中间的热时间严格为正。对任意 \(0\le\theta<1\)，也可以把式 (40) 左端的 \(\rho,\tau\) 同时换为 \(\rho P_{\theta\tau},(1-\theta)\tau\)。右端仍用原 \(\mathcal D_\tau\)，由条件方差分解得到。

对 [SKELETON (30)](SKELETON.md) 中的 \(F\) 或截断中心化版本，记原两缝预测的差预算为 \(\Delta=C_0-C_b\)。由 [BLOCK (2)–(4)](../coherent-tube/BLOCK.md)，在**所有原边**上有
\[
                    E_\mu\|D F\|^2\le C\beta\Delta/b^2 .            \tag{47}
\]
确实，每个相邻片输入 \(X+Y\) 的导数映射有绝对算子范数上界。其每条空间边在一个输入位置出现，每条时间键只作用在有界个入、出边上。乘法的左右旋转为等距映射。每条原边只在至多两项平滑读数出现，故对和先用二项平方界，再用逐项噪声 Bessel 及 \(\sum_jD_j\le\Delta/4\)。这里计入了时间键，未把它们先设为一后略去。

设 \(M_{\rm bd}\) 是 [SKELETON (30)](SKELETON.md) 的有界读数上界。现在用 (39) 得
\[
 \boxed{\quad
     \mathcal D_\tau(M)\le
          C\frac{n_s^2+\beta}{b^2}\Delta+M_{\rm bd}^2o_R(a^p).
 \quad}                                                           \tag{48}
\]
结合 (31)、(40)，若 \(\Delta=O_R(ba)\) 且 \(\beta^2s^{29}=o(b)\)，则
\[
      \frac{s}{\beta}\int\|DP_\tau M\|^2d\rho=o_R(a),
        \qquad E[|M(Q)-P_\tau M(R_0)|^2\mid G]=o_R(a).
\]
式 (40) 同时给出所有高阶方向的总费用。这里第一条的积分测度为残余律 \(\rho\)，并无全维密度比结论把它替成 \(\nu\)。原粗律上的精确更新是 (46)。没有用这些小更新费用推出 \(M\) 的方差消失。
