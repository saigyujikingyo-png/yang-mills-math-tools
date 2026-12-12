# 速度行列式的对角块只有常数量级

对 [OUTPUT (2)](../spatial-pressure68/OUTPUT.md) 允许一个额外的选择。在扭转 Fourier 坐标中，把共轭动量 \(p,-p\) 视为同一组，按 \(\kappa_p\) 从小到大排列。不同组的并列按任意确定次序打破。每个三元组的总权一，给排列最靠后的组，只在同组内各位置平分。颜色和方向不参与排序。

具体地令 \(P(\xi)=\mathcal T(\xi,\xi,\xi)\)，以 \(\omega(p;q,r)\) 为上述位置权，令
\[
     \langle h,v\rangle=\sum_{p+q+r=0}
                      3\omega(p;q,r)\mathcal T_{pqr}(h_p,\xi_q,\xi_r).
\]
仍有 \(\xi\cdot v=P\)，\(v\) 为实速度，扭转平移等变，无均值且散度为零。所有第 68 轮估计只用这些性质、权的有界性及被选频率的长度最大。特别是 [WICK (6)](../spatial-pressure68/WICK.md) 对新速度成立。实基上 \(A=Dv(\xi)\) 是块下三角，组维数有共同上端。令 \(A_0\) 为保留对角块所得矩阵。

若输出为 \(p\)，同一组输入只有 \(p,-p\)。第一种要求另一输入为零，没有该频率。第二种要求另一输入为 \(2p\ne0\)，且 \(\kappa_{2p}\le\kappa_p\)。若每个 \(|p_i|<2\pi/3\)，则每个非零分量满足 \(|1-e^{2ip_i}|>|1-e^{ip_i}|\)，不可能。因此 \(\kappa_p\ge\sqrt3\)。由 [OUTPUT (1)](../spatial-pressure68/OUTPUT.md) 得
\[
 E\|A_0\|_{\rm HS}^2\le\frac C N
         \sum_{p:\,2p\ne0,\ 2p\ {\rm 可用}}\kappa_{2p}^{-2}\le C.    \tag{7}
\]
取模四个方向各至多有两个二次原像，色重数固定，非零频率倒平方之和为 \(O(N)\)。此证明允许 \(p=-p\)，这时本组没有贡献。由 Gaussian 矩估计，(7) 在任一固定矩下都成立。

在[可逆域](CONTIGUITY.md)上
\[
  |\log\det(I+\tau A)|=|\log\det(I+\tau A_0)|
            \le 2\tau^2\|A_0\|_{\rm HS}^2 ,
\]
因为 \(\operatorname{Tr}A_0=0,\ \|\tau A_0\|<1/2\)。故整个速度行列式对随机指数中的贡献趋于零，特别是 \(\tau^2\operatorname{Tr}A^2\) 项也趋于零。这里不改变第 68 轮的实空间规范行列式。后者仍必须按真实体积密度计算。
