# 同一热臂的两次读数

## 1　去掉未知归一

在一张普通空间片取全 Gauss 空间的复化。设 \(G\ne0\) 为正的迹类算子，
\(\lambda_i\) 为 \(G/\operatorname{Tr}G\) 的全体本征值，包含重数。
在 Wilson 有限格上可以取任意共同比例的 \(s\) 臂。记
\[
 K=1/\max_i\lambda_i,\qquad p=\sum_i\lambda_i^2,\qquad 1/K^2\le p\le1/K .
\]
取 \(r\ge2\) 份独立复白噪声 \(z_j\)，每坐标实虚部方差各为 \(1/2\)。
\(R^*R=G\)，\(Rz_j\) 以均方收敛定义，故无需在无限维空间假定有协方差为恒等的高斯概率测度。令
\[
 X_j=\|Rz_j\|^2,\quad b_j=X_j/\sum_\ell X_\ell,\qquad
 H_r={r+1\over r-1}\left(r\sum_j b_j^2-1\right),\quad
 \Gamma_r=\mathbb E H_r .                                             \tag{1}
\]
单次 \(0\le H_r\le r+1\)。以下为精确总体界
\[
 { (1+1/r)p\over(1+2\sqrt p/r)^2}\ \le\ \Gamma_r\ \le\
 { (r+1)p\over r+p},\qquad
 K\le {r+1-\Gamma_r\over r\Gamma_r}.                                  \tag{2}
\]
右侧两个不等式对任何非零本征值全部相等的有限秩投影均取等。
特别地，取
\[
 D={X_1-X_2\over X_1+X_2},\qquad \Gamma_2=3\mathbb ED^2,\qquad
 \mathbb ED^2\ge{1\over 2M+1}\ \Longrightarrow\ K\le M .               \tag{3}
\]
大于等于号的方向很重要。平坦高秩谱的两次读数通常彼此接近。
应用时可在第 91 轮共同表上取 \(M=m^{71/60}\) 和充分大的 \(m=T/s\)。
相容提取中应先在每张原有限格上用 (2)，再让同一形状的尺度收敛。
该检验还没有给出满足 (3) 的实际物理形状。

## 2　倾斜后的谱

证明中将热迹归一为 1。在本征基令
\(w_i=\sum_j|z_{ij}|^2/r\)，它们独立且为形状、率均为 \(r\) 的 Gamma 变量。
条件于所有 \(w_i\)，各行模方比例独立，且在 \(r\) 维概率单纯形上均匀。
各自的平方和均值为 \(2/(r+1)\)。交叉两行的内积均值为 \(1/r\)。
因此
\[
 W=\sum_i\lambda_i w_i,\qquad
 \mathbb E[H_r\mid w]=\sum_i(\lambda_iw_i/W)^2 .
\]
对白噪声的任意有限组旋转使用本征基是合法的，推广到可数谱可用截断和有界收敛。
令
\[
 L(t)=\mathbb E e^{-tW}=\prod_i (1+t\lambda_i/r)^{-r},
 \quad x_i={\lambda_i\over1+t\lambda_i/r},\quad
 p_t={\sum_i x_i^2\over(\sum_i x_i)^2}.
\]
微分两次给 \(L''=L[(\sum x_i)^2+\sum x_i^2/r]\)。
\(\int_0^\infty t L''(t)\,dt=1\)，直接对 \(W>0\) 先积分即可。
同样用非负积分得到
\[
 \Gamma_r=(1+1/r)\int_0^\infty tL(t)\sum_i x_i^2\,dt
 =\int_0^\infty{(r+1)p_t\over r+p_t}\ tL''(t)\,dt .                    \tag{4}
\]
按 \(\lambda_i\) 降序排列，\(x_i\) 同序，非零项中
\(x_i/\lambda_i\) 单增。前任意多项归一质量不超过原前缀，故 \(p_t\le p\)。
也可直接微分 \(p_t\) 用 \((\sum x_i^2)^2\le(\sum x_i)(\sum x_i^3)\)。
下端用 \(L(t)\ge e^{-t}\)，\(x_i\ge\lambda_i/(1+t\sqrt p/r)\)，
再以密度 \(te^{-t}\) 及均值 2 对凸函数用 Jensen。得到 (2)。

## 3　相对精度

两探针的相对误差可按绝对常数付。写 \(U=(X_1-X_2)/2\)。
复高斯模方为单位指数，四阶累积量为 6。故
\[
 \mathbb E U^4=\mathbb E(W-1)^4
   ={3\over4}\left(p^2+\sum_i\lambda_i^4\right)\le{3p^2\over2}.
\]
在 \(W\ge1/2\) 上 \(D^4\le16 U^4\)，余处付 \(16(W-1)^4\)。
于是
\[
  \mathbb E D^4\le48p^2,\quad
  \mathbb E D^2\ge p/8,\quad
  \operatorname{Var}(D^2)\le3071(\mathbb ED^2)^2 .                    \tag{5}
\]
这是对精确二次型的重复次数估计。一次二次型的计算代价仍可随边数指数增长。
若用 Monte Carlo，需另加抽样置信限和原物理输入误差。无偏估计两个 \(X_j\)
再直接取比值通常有偏。无相对控制的正则化分母也不能代用。

## 4　非白噪声核查

若把 \(d\) 维白噪声换成向量 \(\sqrt d\,e_I\)，其中 \(I\) 均匀，
其二阶矩仍为恒等。取在该基对角的均匀 \(k\) 维投影，\(d=2k\)，补空间给正小根。
两探针中恰有一个落在该投影的概率为 \(1/2\)，根比趋零时 \(\mathbb ED^2\to1/2\)，
而 \(K\to k\)。可再作任意小的严格正核扰动。同一二阶矩不足以推出 (2)。

## 5　任意偶次及较紧的批次估计

上面 (5) 可不切分母而改善。设 \(k\ge1\)，\(h_k(a)\) 为完全齐次对称多项式。
\(r=2\) 时
\[
 \mathbb E[e^{-tW+zU}]=L(t)\prod_i(1-z^2 x_i^2/4)^{-1}.
\]
取 \(z^{2k}\) 系数和 \(W^{-2k}\) 的积分，
改用 [PHASES](PHASES.md) 第 2 节中 \(r=2,n=2k\) 的概率测度，得
\[
 \mathbb E D^{2k}
 = \int {(2k)!\over 4^k}\,
 {h_k((\alpha_i^2)_i)\over B_{2k}(\alpha)}
 {t^{2k-1}L^{(2k)}(t)\over(2k-1)!}\,dt
 \ \le\ {(2k)!\over 4^k}p^k.                                         \tag{5a}
\]
此处 \(B_{2k}\ge1\)，且 \(h_k(\alpha^2)\le(\sum_i\alpha_i^2)^k\le p^k\)。
\(k=2\) 给 \(3p^2/2\)，从而 (5) 的相对方差上端可改成
\(6(1+\sqrt p)^4-1\le95\)。当 \(p\to0\) 时 5 是一致极限上端，
取 \(\lambda_1=\epsilon\)，其余总质量均分给
\(\lceil\epsilon^{-4}\rceil\) 个根时可逼近。确实 \(U/\epsilon\)
在 \(L^4\) 中趋于两个单位指数之差的一半，\(W\to1\) 依概率成立。
(5a) 取 \(k=3\) 给四次矩一致可积，所以二、四矩均趋于对应的 Laplace 矩。
若 \(\Gamma=3\mathbb ED^2\) 已知，上端还可交 (2) 的反解。
