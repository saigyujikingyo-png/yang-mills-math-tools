# 一只普通热圆，三个较近时长

本页用 [CUBE](CUBE.md)、[BLOCKS](BLOCKS.md) 与 [RECORD](RECORD.md) 的同一组实表前提。原作用公式另用 [LOCAL](LOCAL.md) 的裸位移尺度律。设 \(x=\log(u/u_0)\)，时间单位取 \(u/2\)，空间 \(u^3\)，
\[
       Z_t=Z(tu/2;u^3),\quad X=Z_1^2/Z_2,\quad
       Q=\frac{Z_{3/2}^2}{Z_1 Z_2},\quad
       \delta=1-Q,\qquad U=X\delta .
\]
这是 [GRID](GRID.md) 所用的同一种三时长量，**时间单位有变化**。现在最长的时间就是立方空间边长。\(Q\) 是严格正且不超过一的标量，与 (11) 中的 Casimir 矩阵分开。只要一只短圆的两张对径片的完整联合律就能读出 \(X,Q\)。

以下三种条件中任取一项，都足以推出同一原历史全部指定支撑相的共同正隙。
\[
\boxed{\begin{gathered}
    \limsup_{x\to\infty}\int_x^{x+\log2}U<2^{-66},\\
    \liminf_{Y\to\infty}\frac{\log Y}{Y}\int_0^Y U<2^{-151},\\
    \liminf_{Y\to\infty}\frac1{\log\log Y}\int_0^Y \delta
        < c_1,\qquad c_1=\frac1{2895\log30}>\frac1{10000}.
\end{gathered}}                                                   \tag{65}
\]
第三项不用 \(X\)，每单位对数长度付费至多 1。第 4 节有不加 \(X\) 权且可保留正负相消的单星原作用版本。各条件均未在冷端实测或证明。

## 1　相对误差怎样控制真空以上的尾

取 [CUBE (2)](CUBE.md) 的
\(k=K_1/K_2,\ w_i=e^{-\omega_i},\ y_i=k w_i,\ p_i=y_i/X\)，
写 \(D=Z_1Z_3/Z_2^2-1,\ g=XD\)。则
\[
    \mathbb E_p y=1,\quad
    \mathbb E_p\sqrt y=\sqrt Q,\quad
    D=\operatorname{Var}_p y,\quad
    \delta=\operatorname{Var}_p\sqrt y,\qquad
    \sum_i y_i(1-\sqrt{y_i})^2=2X(1-\sqrt Q)\le2U.                 \tag{66}
\]
真空项给 \(k(\sqrt k-\sqrt Q)^2\le U\)，因此
\(1\le\sqrt k\le1+\sqrt U\) 且 \(k-1\le2\sqrt U\)。
在 \([0,\sqrt k]\) 上平方的 Lipschitz 常数是 \(2\sqrt k\)。用双独立样本的方差公式，得
\[
 \begin{split}
     g&\le4kU\le4(1+2\sqrt U)U,\qquad g\le8U\ \text{当 }8U\le1,\\
     b&\le1764\log(1+\sqrt g)
       \le3528\log(1+\sqrt{2U})\le1764\sqrt{8U}.
 \end{split}                                                       \tag{67}
\]
第二行先用 (1)，再用
\(1+2(1+\sqrt U)\sqrt U\le(1+\sqrt{2U})^2\)。
这里小量只用于第一行右端的线性换算，控制全段压强无需先知道例外点的 \(U\) 上端。

## 2　每次取得新热秩的代价

记 \(M(Y)=\max_{0\le x\le Y}X(x)\)。只用实表形状比较便有
\[
      \int_0^Y\delta\ge c_1\log\log(3+M(Y))-O(1),\qquad
      \int_0^Y U=O(Y)\ \Longrightarrow\ M(Y)=O(Y\log Y).           \tag{68}
\]
第二项也可只在一列趋于无穷的 \(Y\) 上使用。若无共同正隙，则
\[
                     \int_0^Y\delta\ge c_1\log\log Y-O(1).         \tag{69}
\]

为证 (68)，在首次到达 \(M\) 之前照 [RECORD §1](RECORD.md) 取 \(M\) 大于初段热秩并用 (60)。置
\[
     f(y)=\int_0^y(1-\sqrt z)_+^2\,dz,\quad r=M^{-15},\qquad
     L_M=\sum_i(f(y_i)-f(r))_+ .
\]
当 \(y\le1\) 时 \(f=y-\tfrac43 y^{3/2}+y^2/2\)，其余时 \(f=1/6\)。
前者比 \((2y-y^2)/6\) 大 \(\tfrac23y(1-\sqrt y)^2\)，后者大 \((1-y)^2/6\)。
按 (61) 同样截尾，结合 (66) 得
\[
        X/6-M^{31/40}\le L_M\le X,\qquad
        L_M'\le 386(\log M)\,U
\]
几乎处处。\(y_i>r\) 的编号至多 \(M/r\)，故积分中不出现无限和微分的问题。从首次到达 \(M/30\) 到首次到达 \(M\)，
\[
         \int\delta\ge\frac{2/15-M^{-9/40}}{386\log M}.
\]
对 \(M=30^j\) 求和即得首条。取实际 \(M=M(Y)\) 并从 0 积分到它的首次到达处，若 \(M\) 充分大，
\[
          M/6-M^{31/40}-X(0)\le386\log M\int_0^Y U .
\]
用 \(M/\log M\) 在 \(M>e\) 的单调性得第二条。若无共同正隙，[RECORD §3](RECORD.md) 与 (67) 给 \(\delta\ge c X^{-7}\) 有固定 \(c>0\)，只需分 \(U\le1\) 与 \(U>1\)。在 \(M(Y)<Y^{1/14}\) 时积分至少 \(c\sqrt Y\)，其余情形用 (68) 即得 (69)。

## 3　有限区间只需读较近的三时长

把 [AVERAGE](AVERAGE.md) 与 [BLOCKS §2–4](BLOCKS.md) 的输入 \(g\) 换成
\(g_*=8U\)。先检查所有需要点态控制的地方。

* 估计过去压强时用 (67) 的最后一项。选择 \(x_0\) 与相距一倍的好点时，现在按 \(g_*\) 选。选中的点全有 \(g_*\le1\)，故该处 \(g\le g_*\)，原文的有序根分离、前部个数 \(m\)、尾部熵、好点配分估计照旧。
* 其余各点在前部 \(\omega_i<1/5,\ y_i>1/2\)。函数 \(z^4\) 在 \([0,1]\) 上的导数至多 4，所以
\[
  \sum_{i\le m}(w_i^2-k^{-2})^2
    \le \frac{16}{k}\sum_{i\le m}(\sqrt{y_i}-1)^2
    \le64U\le8g_* .
\]
  由此恢复时间加倍后的前部熵上端。尾部只从过去的好点估计。
* 后面的立方压强积分、共用体积减法、方形比较和有限段收缩只使用上述结论。最终由同一体积减法后的三份配分直接读真正的 \(g\) 与 \(X\)，仍使用 (1)、(6) 伸到原相接口。

因此 (43) 给 (65) 首项。有限版本可用
\[
   \int_I U\le2^{-135},\quad |I|\ge4096\log(2m),\qquad
   m=\#\{i:\omega_i(x)<1/5\},\quad x\in[\inf I+2,\sup I].          \tag{70}
\]
先在 \(|I|\ge8\) 的区间数 \(m\)，所得值与所选点无关。(70) 仍给 [BLOCKS §4](BLOCKS.md) 的显式共同下端。在 (65) 第二项所给的前缀上按 (68) 有 \(M(Y)=O(Y\log Y)\)。分割出至少 \(Y/(2^{15}\log Y)\) 个互不重叠的长 \(2^{14}\log Y\) 区间，至少其一满足 \(\int U<2^{-136}\)。在该段选一个好点，用 (36) 得 \(m=O(Y\log Y)\)。该段遂满足 (70)。第三项已经由 (69) 给出。

## 4　原局部作用的有符号检验

在 [LOCAL §1](LOCAL.md) 的短圆上取 \(A(y,z)=\sqrt{p_1(y,z)}\)。以下 \(A^j\) 为算子乘积，核的除法逐点作。取 \(t=3/2\)，有
\[
 \begin{split}
       X&=1/\operatorname{Tr}A^4,\qquad
       Q=X(\operatorname{Tr}A^3)^2,\qquad
       R=R_{3/2}=\frac{A^2}{A\operatorname{Tr}A^3}-1,\qquad
       Q\|R\|^2=\delta,\\
       C&=\langle R,\Psi\rangle
         =c_G nV(\mathbb E_{3/2}L-\mathbb E_1 L),\qquad
       H_{3/2}=\log(X/Q),\quad H_{3/2}'=-3C .
 \end{split}                                                       \tag{71}
\]
其中 \(\Psi\) 由短臂中央的单顶点条件均值给出。按 (11) 可换成同一星形邻域上的力。只有一个正 Casimir 且无平凡分量时，\(C\) 是 (12) 中短圆减较长圆的力平方差乘正因子。反过来用面作用时则取较长圆减短圆。两者都逐格消掉首根导数。

固定 \(\theta>0\)。在原格裸参数 \(B_{N,p}-c_Gx\) 上定义
\[
       B^{(3/2)}_\theta(Y)=\lim_{\rm orig}\sup_{0\le z\le Y}
            \int_0^z(\theta\delta_{\rm raw}-3C_{\rm raw})\,dx .
\]
若无共同正隙，则
\[
 \boxed{\qquad
 B^{(3/2)}_\theta(Y)\ge
       \log Y+(\theta c_1-1)\log\log Y-O_\theta(1).
 \qquad}                                                           \tag{72}
\]
特别是沿一列 \(Y\to\infty\) 有 \(B^{(3/2)}_{10000}(Y)\le\log Y+O(1)\) 即够。只有正上端时可改用
\[
    B^{(3/2)}_\theta(Y)
       \le\underline{\lim}\int_0^Y
       \left\|\sqrt{\theta Q}\,R-\frac{3\Psi}{2\sqrt{\theta Q}}\right\|^2 dx .
\]
确实展开后是 \(\theta\delta-3C+9I/(4\theta Q)\)，其中 \(I\) 按 (10) 由分离的反射面作用读出。此处不把一个中心化单点的接触方差当成 \(I\)。

证明 (72)。由 (71) 与固定紧段联合收敛，原函数一致收敛，如 [RESPONSE (53)](RESPONSE.md)。实表上令
\(L_0=H_{3/2}(0)+B^{(3/2)}_\theta(Y)\)，\(T(x)=\int_0^x\delta\)，则
\[
       \log X(x)+\theta T(x)\le H_{3/2}(x)+\theta T(x)\le L_0,
       \qquad \int_0^Y U\le e^{L_0}/\theta .
\]
只需考察 \(L_0<2\log Y\)。此时在 \(X\le\sqrt Y\) 处，\(U\) 的积分至多 \(2\sqrt Y\log Y/\theta\)。在 \(X>\sqrt Y\) 处按 (68) 已有 \(T(x)\ge c_1\log\log Y-O(1)\)，故其积分至多
\(C_\theta e^{L_0}(\log Y)^{-\theta c_1}\)，这里直接积分 \(e^{L_0-\theta T}\,dT\)。按 (65) 第二项的逆否，全部积分在充分大 \(Y\) 至少为 \(2^{-152}Y/\log Y\)。比较即得 (72)。

## 5　只用分离协方差的检验

不要求 \(C\) 有固定符号。定义
\[
     A_0=\int_0^Y\delta,\quad
     J_0=\underline{\lim}\int_0^Y I_{\rm raw}/Q_{\rm raw},\quad
     v=3\sqrt{A_0J_0},\qquad
     \Phi(v)=
     \begin{cases}
       2\big[1+(v-1)e^v\big]/v^2,&v>0,\\
       1,&v=0 .
     \end{cases}
\]
这里 \(I_{\rm raw}\) 是 [单顶点或空间平均 (10)](LOCAL.md)，也可先正交投影到包含 \(R_{3/2}\) 的时间子空间。下式只在 \(J_0<\infty\) 时有实质内容。
\[
              \int_0^Y U\le\frac{X(0)}{Q(0)}\,A_0\Phi(v).          \tag{73}
\]
证明。在有限格上用 (71)，有
\[
   H_{3/2}(x)-H_{3/2}(0)\le3\sqrt{
       \left(\int_0^x\delta\right)
       \left(\int_0^Y I/Q\right)}.
\]
左端和第一项积分在固定 \(Y\) 有真极限，右端第二项可取原下极限。实表上
\(X\le e^{H_{3/2}}\)。按 \(s=\int_0^x\delta\) 积分，
\(\int_0^{A_0}\exp(3\sqrt{J_0 s})\,ds=A_0\Phi(v)\)，得 (73)。
也可以在实表直接采用 \(J_0=\int_0^Y C^2/\delta\)，将 \(C\) 依 (17) 读出。这使用物理热熵导数，未把原格作用的平方取极限。

特别地，若无共同正隙而在某列 \(Y\to\infty\) 有 \(A_0=O(\log Y)\)，则该列上必有
\[
                3\sqrt{A_0J_0}\ge\log Y-\log\log Y-O(1).           \tag{74}
\]
确实 \(\Phi(v)\le e^v\)，由 (65) 第二项的逆否先得
\(v\ge\log Y-2\log\log Y-O(1)\)，再用 \(\Phi(v)\le2e^v/v\) 得 (74)。
故在同一列上 \(A_0=O(\log Y)\) 且
\(\liminf A_0 J_0/(\log Y)^2<1/9\) 已够。此处 \(A_0\) 允许比 (65) 第三项增长更快，另外付出一项真实的原作用协方差。只有固定形状的两片和其间的原局部面参与。

**范围。** [PROJECTION (22)](PROJECTION.md) 在热端给 \(h C\to d_G/6\)，是符合上述方向的实际非阿贝尔响应。这个极限没有提供 (72) 或 (74) 所需的冷端上界。若 \(X,Q\) 沿尺度为常数且 \(Q<1\)，则 \(C=0\)，有符号费用为 \(\theta(1-Q)Y\)，\(A_0=(1-Q)Y\)。仅有局部响应的模上端还不能通过检验。
