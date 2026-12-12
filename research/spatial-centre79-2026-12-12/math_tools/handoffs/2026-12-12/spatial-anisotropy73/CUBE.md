# 立方首簇的真实分裂

本页取基本 \(SU(2)\) 和三条等周期 \(L\)，\(\alpha=(4/\beta)^{1/3}\)，
\(\kappa=\alpha/(2^{2/3}L)\)。先固定 \(L\ge4\)，也可沿 \(L=\beta^{o(1)}\)。
用第 72 轮 [PHYSICAL (20)](../spatial-shape72/PHYSICAL.md) 的 \(e_0,e_T,m_0,m_T,D_L\)。

## 1　两个立方表示

签名置换群 \(O_h\) 同时作用在原格、根图和三列慢变量上。选坐标反射的交点为根，反向边按一条正向边的逆元读。在 \(E'\) 的指数坐标中这只是平移后作线性符号变换，保持横向、去均值的空间和 \(\psi\)。根图的酉密度亦不变。中心平凡扇区在群作用下不变，所有井的平凡特征标铺法可交换。故真谱簇投影作用到慢波的首阶嵌入上给群等变映射。由 [REDUCE (12)](../spatial-shape72/REDUCE.md) 的真谱标架证明，该映射在充分大 \(\beta\) 时可逆到所选的五维真簇，故代表类型无变化。

在对称无迹矩阵上，\(W\mapsto R W R^\top\) 给出实二维对角无迹表示 \({\rm E}\) 和三维非对角表示 \({\rm T}_2\)。前者是三位置换的零和表示。后者在符号子群上分成三个互异的一维特征，轴置换作用传递。两个空间都不可约且不等价。因此原中性转移在首个五维簇上**恰有两条可能的谱值**，重数分别为二和三。两者都偶。以下按 \(\gamma\in\{\mathrm E,\mathrm T_2\}\) 记格能差 \(\delta_\gamma=\log(\lambda_{0,1}/\lambda_{\gamma,1})\)，此处下标 \(\gamma\) 是表示名。

## 2　三阶给定顺序

写 \(x=2^{-1/3}Y\)，用单位叉积模型，\(Q_{\rm c}=q/2\)。
在 [SPLIT (7)](SPLIT.md) 中 \(-|\nabla Q|^2/24=-|\nabla Q_{\rm c}|^2/6\)。另外两项的和在归一向量 \(w\) 的期望为
\[
 A(w)=\frac16\sum_i\left\{
       \|Y_i\times\nabla_i w\|^2-
      \int |Y_i|^2 (Y_i\cdot\nabla_i Q_{\rm c})\,|w|^2\right\}.
\]
若 \(w\) 是 \(h\) 本征态，它等于
\[
                  A(w)=\frac{15}{4}-\tfrac12\sum_i
                                      \|Y_i\cdot\nabla_i w\|^2.      \tag{13}
\]
证明按实向量场 \(V_i(Y)=|Y_i|^2Y_i\) 取反对称导数
\(V\cdot\nabla+\operatorname{div}V/2\)。与 \(h\) 的对易子期望为零，故
\[
 \langle V\cdot\nabla Q_{\rm c}\rangle_w
   =\sum_i\int (|Y_i|^2|\nabla_i w|^2+2|Y_i\cdot\nabla_i w|^2)
      -\tfrac14\langle\Delta\operatorname{div}V\rangle_w .
\]
这里 \(\Delta\operatorname{div}V=90\)，取叉乘模方即得 (13)。

记 \(A_0,A_{\mathrm E},A_{\mathrm T_2}\) 是基态和两张量表示上的真期望，由立方对称均依表示取定值。用 [RESPONSE (9)–(12)](RESPONSE.md) 的 \(b,p\)，有
\[
\begin{split}
 L\delta_\gamma
    &=\alpha d_1+\alpha^2 d_2(L)+\alpha^3 d_{3,\gamma}(L)
                  +O((1+L)^C\alpha^4),\\
 d_1&=e_T-e_0,\qquad d_2(L)=-2(D_L/L)(m_T-m_0),\\
 d_{3,\gamma}(L)&=-4(D_L/L)^2(p_T-p_0)
           +\frac{A_\gamma-A_0-(b_T-b_0)/6}{4L^2}.
\end{split}                                                         \tag{14}
\]
确实 \(L\kappa^3=\alpha^3/(4L^2)\)，且
\({\cal V}_L=-8D_L 2^{-2/3} r^2\)。因此慢回返在 (8) 为 \(-16 D_L^2 p\)。它是整个自旋表示上的标量，时间切分的梯度平方也是如此。余下的 \(c_L\) 在减真空后严格消失。

[整数张量计算](../small-numeric73/README.md) 直接得到
\[
  1.100327<A_{\mathrm T_2}-A_{\mathrm E}<1.100337,
 \quad
 \boxed{\quad \delta_{\mathrm T_2}-\delta_{\mathrm E}
   =\kappa^3(A_{\mathrm T_2}-A_{\mathrm E})
                          +O((1+L)^C\kappa^4)>0.\quad}              \tag{15}
\]
因此原中心中性首隙恰为 \(\delta_{\rm E}\)，重数二。前五个激发仍为一簇，与其上、下簇各有正的 \(\kappa\) 阶隔离。这个分裂在乘 \(L\) 的无量纲能量中属于 \(\alpha^3/L^2\) 的有限格修正。

当 \(L\to\infty\) 时，(14) 的两种三阶系数趋于同一数
\[
    -4\mathscr D(1,1)^2(p_T-p_0)\ \in\ (-0.1532184,-0.1527866).
                                                                     \tag{16}
\]
这一步先对有限格的系数取极限。沿本页的联合限序也可减去真 \(d_1,d_2(L)\) 再除 \(\alpha^3\) 得同一极限。不能把 \(d_2(L)\) 随意改成 \(d_2(\infty)\)，因二阶系数自身存在有限格修正。
