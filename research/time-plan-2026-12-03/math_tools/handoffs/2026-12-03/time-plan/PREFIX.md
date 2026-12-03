# 线性时间预测读到哪一段指数率

## 1　首次越过已读前缀

按上游 [PREDICT](../propagated-cut/PREDICT.md)，$c_j=\int_{[0,1)}x^j\,d\mu$，
$M=\int(1+x)/(1-x)\,d\mu<\infty$，$m=\int(1-x)/(1+x)\,d\mu>0$。$C_{ij}=c_{|i-j|}$ 是整数轴平稳 Gram。由上游的 Stieltjes 分式论证，$K=C^{-1}$ 具有 $K_{0i}=-a_i$，$a_i=\int t^{i-1}d\sigma(t)$，$i\ge1$，$\sigma\ge0$。记 $B=\sup\operatorname{supp}\mu$，$b=\sup\operatorname{supp}\sigma\le B$。无质量时上确界取零。这里的 K 与条件热浴无关。

$n>k\ge0$，只线性读 $1,\dots,k$ 的同一源，0 与 n 的剩余交叉记 $F_{n,k}$。令 $L=(-\infty,0]$，$R=[k+1,\infty)$，$S=L\cup R$。对集合 A 记 $G_A=(K_{AA})^{-1}$。Schur 补给 $F_{n,k}=G_S(0,n)$。$N=I-mK$ 逐项非负，行和 $1-m/M$。由 $G_A=m\sum_{\ell\ge0}(N_{AA})^\ell$，有 $0\le G_A(i,j)\le c_{|i-j|}$，对角至少 m，行列和至多 M。放大已读集合会降低剩余交叉。

分解第一次从左跳到右的路径，或直接乘块矩阵，
\[
 F_{n,k}=\sum_{i\le0,\ j\ge k+1}G_L(0,i)a_{j-i}G_S(j,n).            \tag{1}
\]
尤其 $k=n-1$ 时拿到全表偏自协方差的逐项比较
\[
                m^2 a_n\le\gamma_n=F_{n,n-1}\le M^2a_n.           \tag{2}
\]
无需在 $b=1$ 和 $b<1$ 分开控制外部块。

## 2　任意时间覆盖率

置 $h=n-k-1$。只取 (1) 的 $i=0,j=k+1$，并用 $G_S\ge G_R$。从 $k+1$ 起步的 N 路径，若越出 R，首次出界位置到 n 的距离至少 h。其后 Green 至多 $c_h$，而能出界的总权至多第一步的生存率 $1-m/M$。故 $G_R(k+1,n)\ge(m/M)c_h$。上端用 $a_{j-i}\le a_{k+1}b^{j-k-1}$，取 $0^0=1$。于是
\[
 \frac{m^2}{M}a_{k+1}c_h\le F_{n,k}
 \le M a_{k+1}\sum_{j\ge0}b^j c_{|h-j|}
 \le M^2 a_{k+1}.                                                   \tag{3}
\]
若 $0<b\le B<1$，中间和至多 $c_0 B^h[h+1/(1-bB)]$。$B=1$ 时直接用最右端。由正矩根极限，若 $k/n\to\theta\in[0,1]$ 且 $b>0$，则
\[
                 \boxed{F_{n,k}^{1/n}\ \to\ b^\theta B^{1-\theta}}. \tag{4}
\]
$k$ 或 h 有界时相应正因子的 n 次根按 1。$b=0$ 时 $a_{j\ge2}=0$，只要读第一格即 $F_{n,k}=0$，$k=0$ 仍为 $c_n$。例如单点谱 $\delta_{4/5}$。指数跳变不能直接解释为真实谱底改善。

更强的情形是 $b=B>0$。不必指定读取次序或比例，任取中间时刻子集，由路径单调性夹在 $\gamma_n,c_n$ 间，根极限一律 B。在上游非孤立谱顶条件下即如此。$b<B$ 时同一结果定量展示漏报孤立顶的风险。两点对照 $\mu=(\delta_0+\delta_{4/5})/2$ 有 $b=1/2$，$B=4/5$，实际 $k/n\to1/2$ 时为 $\sqrt{2/5}$。这是线性偏自协方差，不能替代物理投影分母。

## 3　只付前缀和末端两段时距

读 $1,\ldots,k$，令 $A_{ij}=c_{|i-j|}, d_i=c_i,f_i=c_{n-i}$。精确解 $z=A^{-1}f$ 逐项非负，因边缘精度为非对角非正的 Schur 补，回归系数为对应行取负并除对角。由 $Az=f$ 得 $0\le z_i\le f_i/c_0$。对任意固定实向量 u，$l=d-Au$，精确式 $F_{n,k}=c_n-u^Tf-l^Tz$ 给
\[
 c_n-u^Tf-\sum_i(f_i/c_0)[l_i]_+
 \le F_{n,k}\le c_n-u^Tf+\sum_i(f_i/c_0)[-l_i]_+.                   \tag{5}
\]
右端也上控全表 $\gamma_n$，左端通常不能下控它。若 $k=n-1$，两端都适用。给每个矩联合区间，按 u 的符号计算 $u^Tf$、$Au$ 的上下端，在非负费用中用 $f_i$ 上端及正 $c_0$ 下端。短距拟合误差只乘真实长距项。只需 $0,\dots,k$ 和 $n-k,\dots,n$，不必支付中部矩。无须把各区间假设为独立。真实端点未测时不可作正号宣称。

背景阅读为 [Inoue 的 AR/MA 表示](https://arxiv.org/abs/math/0702648)，只借用偏自相关与过往预测的提问方式。这里的正核和 (1)–(5) 由上述时距正矩推导。
