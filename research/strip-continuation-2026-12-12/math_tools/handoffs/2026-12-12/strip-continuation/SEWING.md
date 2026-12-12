# 两处真实删片与任意配重的方向位

设普通 Wilson 时间周长 \(R=2na\)，\(n\ge2\)。两条等长臂按站点反射配成一对。只在第一条臂的内部选连续片 \(A,B,C\) 及其完整两排时间键。以 \(\mathcal E\) 表示原作用价格的和，权为 \(e^{-\beta\mathcal E}\)。令
\[
 O=\exp\{\beta(\mathcal E_{AB}+\mathcal E_{BC}
             +\mathcal M_B-\mathcal E^{(2)}_{AC})\}.
\]
最后一项用每个顶点原来的两条时间键按路径相乘，保持取向。\(B\) 上空间磁面全部删去。若另有每步正规化常数，必须同样调整。下文的归一交叉比自动消去该常数。两种耦合时逐项用对应参数。

## 1　两臂 Hessian

乘入 \(O\) 后，\(B\) 上没有其他剩余作用项。整片空间 Haar 积分为一，每个顶点的两根时间键化为其乘积和一个自由 Haar，乘积仍为 Haar。故在两个固定端片下，原 \(n\) 步核换成同一作用的 \(n-1\) 步核。所有其余作用原样，端片磁面半权两次合回整权。两条臂的删除可独立实施。记
\[
 Z_{\lambda\mu}=Z_R E_R[O^\lambda(\Theta O)^\mu],
 \quad
 \mathcal L=S(R-2a)+S(R)-2S(R-a).
\]
此处也可用裸 \(\mathcal Z\) 替换所有 \(Z\)，并在有每步常数时将 \(O\) 按该常数配准。四个角分别对应两次、一次或没有删除。于是
\[
 \frac{\operatorname{Cov}_R(O,\Theta O)}{(E_R O)^2}
        =e^{\mathcal L}-1,\qquad
 \mathcal L=\int_0^1\!\int_0^1
     \operatorname{Cov}_{\lambda\mu}(\log O,\Theta\log O)
                                            \,d\lambda\,d\mu .      \tag{37}
\]
第二式来自 \(\partial_{\lambda\mu}\log Z\)。只有对角线上的非负性由原反射直接保证。

记相应的单臂核为 \(K_\lambda\)，归一为 \(v_\lambda=K_\lambda/\|K_\lambda\|_{HS}\)。在有限格 \(O\) 有界且正，有
\[
 \|v'_\lambda\|_{HS}^2=\operatorname{Cov}_{\lambda\lambda}
            (\log O,\Theta\log O),\qquad
 \arccos e^{-\mathcal L/2}\le
    B_*=\int_0^1\|v'_\lambda\|_{HS}\,d\lambda .                        \tag{38}
\]
首式将导数分解成沿 \(v_\lambda\) 和正交方向，使用 \(Z_{\lambda\mu}\) 与 Hilbert–Schmidt 内积相同的归一。次式用单位球面长度。所有情况下 \(2(1-e^{-\mathcal L/2})\le B_*^2\)。只有 \(B_*<\pi/2\) 时才能从余弦推出 \(\mathcal L\le-2\log\cos B_*\)。尤其 \(\lambda\) 固定时，不能只取同地点的方差替代全体空间面的有符号交乘。

## 2　单次混合与上界

允许先把所有可用的内片位置作预定凸组合 \(O_*=\sum p_iO_i\)，其中 \(O_i\) 各删一片，不能同时删多片。端点核相同，故仍给同一四角。取任意正权 \(r\)，一次抽样用
\[
  dQ_r\propto(1+rO_*)(1+r\Theta O_*)\,dP_R,\qquad
  u=\frac{rO_*}{1+rO_*}.
\]
给原场后两标签分别独立取一的概率为 \(u,\Theta u\)，记其联合表为 \(\pi\)。由四角核
\[
 e^{\mathcal L}=\frac{\pi_{00}\pi_{11}}{\pi_{01}^2}
       =1+\frac{\operatorname{Cov}_{Q_r}(u,\Theta u)}{\pi_{01}^2},
 \qquad
 \pi_{01}=E_{Q_r}[(1-u)\Theta u] .                                   \tag{39}
\]
对任意 \(r\) 都成立。若 \(\pi_{00}=\pi_{11}\)，则
\(\operatorname{Cov}(2(2u-1),2(2\Theta u-1))=4(1-e^{-\mathcal L/2})/(1+e^{-\mathcal L/2})\)。平衡取值依赖配分，数值未调好时应按 (39) 计。

令 \(E\) 为两条臂的共同完整端片。则
\[
   \operatorname{Cov}_{Q_r}(u,\Theta u)
          =\operatorname{Var}_{Q_r}(E[u\mid E])
          \le\operatorname{Var}_{Q_r}(E[u\mid D]),                    \tag{40}
\]
其中 \(D\) 是同臂内包住全部可删位置的两张内片，所有改动作在这对内片之间。给定 \(D\) 后，\(u\) 与 \(E\) 条件独立。若 \(D\) 跨 \(m\) 步，给定 \(D=(x,y)\) 的条件均值恰为
\[
     \frac{r\,K_{(m-1)a}(x,y)}
          {K_{ma}(x,y)+r K_{(m-1)a}(x,y)}
\]
按与 \(O\) 同样的步归一使用。上界可由真条件平稳根分两支，各作固定保条件律的更新后相乘得到。给 \(D\) 和根两支独立且使用相同更新规则，乘积期望超过真均值平方的量等于条件更新均值在根下的方差。减去无条件均值平方时需独立交乘或联合包围。只有单个根随意起步时不提供该上界。低估 \(\pi_{01}\) 使上端保守，所用下端仍须严格正。

## 3　不靠一阶微分的分层

令 \(E=E_0,E_1,\ldots,E_k=D\) 为同一条臂内逐渐缩短的嵌套切片对，每一对都包含全部可删位置，记 \(u_j=E[u\mid E_j]\)。墙对本身不是嵌套的 \(\sigma\) 代数，但在给定 \(E_{j+1}\) 后 \(u\) 与此前的墙联合条件独立，因此
\[
 \operatorname{Cov}_{Q_r}(u,\Theta u)
    =\operatorname{Var}_{Q_r}(u_k)
          -\sum_{j<k} E_{Q_r}(u_{j+1}-u_j)^2 .                       \tag{41}
\]
每个扣项可下控。任取两墙及其间区域的可测函数 \(g_j\)，若 \(E[g_j\mid E_j]=0\)，且给 \(E_{j+1}\) 后 \(g_j,u\) 条件独立，则
\[
 E(u_{j+1}-u_j)^2 \ge 2E[u g_j]-E g_j^2 .
\]
不同层使用同一臂、同一 \(Q_r\) 并各自给定外墙校正。对不精确中心化，需从右边再扣 \(2E[u_jg_j]\)，它可以用外墙真条件根的独立分枝估计。多层费用逐层相加前不能把同一个新增区域重复计算。该上端直接以有界标签的条件方差表示，不保证在细化中缩小到 \(a^2\) 量级。

[sewing.py](sewing.py) 用非平移对称的单步核和两层双端候选，检查真删片、连续权速度、四角比值、两次向内移动的双片方差分解。它检验传递核代数，未在生产格抽取新的场。同中心步长比较及保留完整交叉的校正见 [UPPER](UPPER.md)。
