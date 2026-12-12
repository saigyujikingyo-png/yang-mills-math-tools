# \(SU(N)\) 的最近中心距离、迹和四次根矩

取 \(N\ge2\)。用任意固定忠实酉表示的归一实迹内积，可再乘正数。在基本表示的实对角角坐标上，
\[
     |\mathrm i\operatorname{diag}x|^2
                    =\lambda\sum_{a=1}^N x_a^2,
       \qquad \sum_a x_a=0,\qquad \lambda>0 .
\]
全页 \(\operatorname{Tr}\) 读**未归一的基本表示**迹。记
\[
 \begin{split}
    J&=\frac{\mathrm i}{N}\operatorname{diag}(1,\ldots,1,1-N),\qquad
      b=|J|=\sqrt{\lambda(N-1)/N},\\
    Q&=C_{\rm ad} b^2=2(N-1),\quad C_{\rm ad}=2N/\lambda,\qquad
    u_z(g)=\operatorname{dist}(g,z)/b,\\
    s(g)&=\min\left(\pi,\min_{z\in Z(SU(N))}u_z(g)\right).
 \end{split}                                                       \tag{B1}
\]
最近中心的选择允许并列。由 [第 77 轮 RESULT 第 1 节](../small-coulomb77/RESULT.md)，任意不同两中心距离至少 \(2\pi b\)，故
\[
          u_z+u_{z'}\ge2\pi \quad(z\ne z').                         \tag{B2}
\]
特别是半径 \(\pi b\) 的中心开球两两不交。

## 1　中心球内光滑性

取 \(x\) 是 \(z^{-1}g\) 的闭室实角，按降序排列，和为零，最大跨度至多 \(2\pi\)。由 [第 79 轮 CONE (A1)](../small-coulomb79/CONE.md)，该角给最短对数。因此
\[
  \sum_a x_a^2=\frac{N-1}N u_z(g)^2,\qquad
       \max_{a,b'}|x_a-x_{b'}|\le \sqrt{2(N-1)/N}\ u_z(g).          \tag{B3}
\]
取足够小的固定 \(\varepsilon_0>0\)，使
\(\sqrt2(\pi+2\varepsilon_0)<2\pi\)。当 \(u_z(g)<\pi+2\varepsilon_0\) 时，有唯一最短矩阵对数。事实上任意最短对数都满足上式的严格跨度界，其谱排序后必为同一闭室坐标。重合本征值因无整圈跨度，只能在该空间上取同一对数值。最短对数因此唯一。指数微分可逆，因为其根块的非零因子为
\((e^{\mathrm i(x_a-x_{b'})}-1)/(\mathrm i(x_a-x_{b'}))\)，在零处连续取一。由局部逆和唯一性，最短对数光滑。其前两阶导数在 \(u_z\le\pi+\varepsilon_0\) 上一致有界，来自紧性。故在 \(0<u_z\le\pi+\varepsilon_0\) 上，
\[
               |\nabla u_z|=1/b,\qquad
                   \|\nabla^2 u_z\|\le C/u_z.                      \tag{B4}
\]
第二式来自范数复合。第一式由测地距离的 Lipschitz 上端和沿径向最短测地的导数达到该上端得到。此正则性不要求基本表示谱简单。

## 2　球外的迹上端

有如下对所有 \(N\) 一致的阈值
\[
    \boxed{\qquad \min_z u_z(g)\ge\pi
                   \ \Longrightarrow\ |\operatorname{Tr}g|\le N-2.
           \qquad}                                                  \tag{B5}
\]
证明逆否命题。若 \(|\operatorname{Tr}g|>N-2\)，以 \(\varphi=\arg\operatorname{Tr}g\) 旋去迹相位，所得本征角 \(y_a\in[-\pi,\pi]\) 满足
\[
             \sum_a\sin^2(y_a/2)=(N-|\operatorname{Tr}g|)/2<1 .
\]
记 \(P y=y-\bar y{\bf1}\) 为去均值投影。由于
\(z=e^{\mathrm i(\varphi+\bar y)}I\) 的行列式为一，\(P y\) 是 \(z^{-1}g\) 的一份无迹角提升。只须证明
\[
                 |P y|_2^2<\pi^2 (N-1)/N .                        \tag{B6}
\]
若所有 \(|y_a|\le\pi/2\)，用
\(|y_a|\le(\pi/\sqrt2)|\sin(y_a/2)|\) 得 \(|y|_2^2<\pi^2/2\)，足够。否则沿第一坐标取
\(|y_1|=\pi-a,\ 0<a<\pi/2\)。余下向量 \(y'\) 满足
\(\sum_{i>1}\sin^2(y_i/2)<\sin^2(a/2)\)，因而 \(|y_i|<a\)。利用 \(\sin(v/2)/v\) 在 \(0<v\le\pi\) 上递减，得 \(|y'|_2<a\)。若 \(N=2\)，则 \(|P y|^2=(y_1-y_2)^2/2<\pi^2/2\)。当 \(N\ge3\)，展开投影，并取
\(|\sum_{i>1}y_i|\le\sqrt{N-1}|y'|_2\)，得
\[
   |P y|_2^2<
    \frac{N-1}N(\pi-a)^2+
         \frac{2\sqrt{N-1}}{N}a(\pi-a)+a^2 .
\]
右边是凸二次式，其在 \(a=0\) 的值正是所需上端，在 \(a=\pi/2\) 的值也不超过该上端，因为 \(2N-3\ge2\sqrt{N-1}\)。这证明 (B6) 及 (B5)。

常数可达。取 \(g=\exp(\pi J)\)，它到单位和 \(\exp(2\pi J)\) 的距离都是 \(\pi b\)，其余中心由 (B2) 也不会更近。此时 \(|\operatorname{Tr}g|=N-2\)。

## 3　球内的四次矩

对任意和为零的实数 \(x_1,\ldots,x_N\)，有
\[
    \sum_a x_a^4\ \le\
      \left(\frac{N}{N-1}-\frac3N\right)
                               \left(\sum_a x_a^2\right)^2 .        \tag{B7}
\]
按齐次性令 \(\sum x_a^2=1\)。在紧约束面取最大值。两个约束梯度独立，故存在 \(\alpha,\gamma\) 使每个坐标都是
\(p(u)=4u^3-2\alpha u-\gamma\) 的实根，且在约束切空间上
\(\sum_a p'(x_a)v_a^2\le0\)。
若有三个不同值 \(a<b'<c\)，则 \(p'(a),p'(c)>0\)。任一外值若出现两次，就能在相同的两坐标放入速度 \(1,-1\) 违反二次条件。因此外值各仅一次，中间值出现 \(N-2\) 次。由三次式无二次项以及原无迹条件，得
\(a+b'+c=0\) 与 \(a+(N-2)b'+c=0\)。
若 \(N>3\)，则 \(b'=0\)，四次和为 \(1/2\)。若 \(N=3\)，由
\((x_1x_2+x_2x_3+x_3x_1)^2=\sum_{i<j}x_i^2x_j^2\) 得四次和也等于 \(1/2\)。两者都不超过 (B7)。若只有两个不同值，重数为 \(j,N-j\)，则由两约束直接解得四次和为
\(N/(j(N-j))-3/N\)。最大值在 \(j=1,N-1\)，证毕。

取 \(t=u_z(g)\le\pi\)，\(x\) 为 (B3) 的最短角，令 \(v_{ab'}=|x_a-x_{b'}|\)，下式按全部有序异指标求和。由 (B7)，
\[
 \boxed{\quad
 \begin{split}
            \sum v_{ab'}^2&=2N\sum x_a^2=Q t^2,\\
            \sum v_{ab'}^4&=2N\sum x_a^4+6\left(\sum x_a^2\right)^2
                                \le Q t^4 .
 \end{split}\quad}                                                  \tag{B8}
\]
沿中心直线两式都取等。这里使用实提升的差，不能在四次展开前把各个差独立折到 \([-\pi,\pi]\)。
