# 有界长宽比下全部平坦分支的形状势

本页延伸 [SHAPE (G23)–(G28)](../spatial-joint80/SHAPE.md) 的傅里叶公式到 [POTENTIAL (1504)](POTENTIAL.md) 的全部共同伴随本征方向。可允许三根轴圈在原群中没有共同极大环面。

令 \(L_i=M r_i\) 为整数，\(0<r_-\le r_i\le r_+<\infty\)，\(R=r_1r_2r_3\)，\(M\to\infty\)。可取 \(M=m=\min_i L_i\)。写
\[
  \varphi_\nu(x)=(\theta_{\nu i}+\lambda_\nu(x_i))_i
              \pmod {2\pi},\qquad
  \delta_A(x)^2=\sum_\nu\operatorname{dist}
                        (\varphi_\nu(x),2\pi\mathbb Z^3)^2 .
\]
取 \(k\in\mathbb Z^3\setminus\{0\}\)，记 \(v=(r_i k_i)_i,\ H(v)=\sum_i v_i^4/|v|^4\)。用每一份分支实际的全部相位定义
\[
 \begin{split}
 W_{0,A,r}(x)&=\frac{R}{\pi^2}
    \sum_{\nu,k\ne0}\frac{1-\cos(k\cdot\varphi_\nu(x))}{|v|^4},\\
 W_{2,A,r}(x)&=\frac{4R}{\pi^2}
    \sum_{\nu,k\ne0}
       \frac{(2H(v)-1)(1-\cos(k\cdot\varphi_\nu(x)))}{|v|^6}.
 \end{split}                                                       \tag{1529}
\]
下标 \(k\ne0\) 仅排除整数三元组的零向量，\(\nu\) 包括所有重数，也包括 \(\lambda_\nu=0,\ \theta_\nu\ne0\) 的色方向。这里 \(R\) 是形状体积，未归一成一。各式共同共轭及中心平移不变，因为三轴伴随矩阵的联合相位表只受一次共同置换。

## 1　离散频率的展开

对上述紧形状集，统一有
\[
 \begin{split}
 M D_A(x)&=W_{0,A,r}(x)+M^{-2}W_{2,A,r}(x)+R_{M,A,r}(x),\\
 |R_{M,A,r}(x)|&\le C M^{-4}\delta_A(x)^2,\qquad
           \|R_{M,A,r}\|_{C^2_x}\le C M^{-4}.
 \end{split}                                                       \tag{1530}
\]
由 [上轮形状公式 (G25)](../spatial-joint80/SHAPE.md)，每个非零整数 \(b\) 的实际三维格频率的傅里叶系数为
\[
 -\widehat\Omega(b)
       =\frac1{\pi^2|b|^4}
          +\frac{4(2H(b)-1)}{\pi^2|b|^6}+O(|b|^{-8}).
\]
该式只处理标量 \(\Omega\)。原点处
\(\Omega(p)=|p|-(|p|^4+\sum_i p_i^4)/(24|p|)+O(|p|^5)\)；
以 \(\widehat{|p|^{-1}}=1/(2\pi^2|b|^2)\) 的欧氏公式和四阶微分即得前两项，余项的二进环带分部积分见该页。按 (1504) 逐色网格求和，绝对收敛，非零保留频为 \(b=Mv\)，乘 \(MV=M^4R\) 正好为 (1529) 和余项。后者逐项被 \(C M^{-4}(1-\cos(k\cdot\varphi_\nu))/|k|^8\) 控制。用 \(1-\cos z\le z^2/2\) 或对 \(x\) 微分至多两次求和可得 (1530)。

## 2　符号及两端界

对固定紧形状集有
\[
            W_{0,A,r}\asymp \delta_A,\qquad
               W_{2,A,r}\asymp \delta_A^2.                         \tag{1531}
\]
第一条可对每个色方向单独验证。取最短三角向量 \(y\) 代表该相位。对上界用 \(1-\cos(k\cdot y)\le C\min(1,|k|^2|y|^2)\)，按 \(|k|\) 与 \(|y|^{-1}\) 切开。下界在 \(|y|\) 足够小时保留 \(1\le |k|\le |y|^{-1}\)，用 \(1-\cos(k\cdot y)\ge c(k\cdot y)^2\)，再把 \(|v|^4\) 以 \(C|k|^4\) 上控。立方对称性使交叉项相消，得到至少
\(c|y|^2\sum_{1\le |k|\le |y|^{-1}} |k|^{-2}\ge c'|y|\)。
离零点有固定距离时取三根单位频即可。各色相加、利用色数固定得结论。

第二条上端见 (1529) 的绝对值求和。下端要先按方向重组，因为 \(2H(v)-1\) 可以为负。具体对一个标量相位 \(y\) 将三轴角按固定顺序逐个由零改为 \(y_i\)，其它两角 \(\vartheta_j\) 取已经改过的值或零。取
\[
 q=\left(t,\left((2\pi b_j+\vartheta_j)/r_j\right)_{j\ne i}\right),
      \qquad \int_*=\sum_{(b_j)_{j\ne i}\in\mathbb Z^2}
                       \int_{\mathbb R}\frac{dt}{2\pi}.
\]
在这一步对 \(W_2\) 的精确贡献是
\[
     \frac{r_i}{12}\sum_{n\ge1}(1-\cos(n y_i))
       \int_* \frac{|q|^4+\sum_{\ell=1}^3 q_\ell^4}{|q|}
                                             e^{-n r_i|q|}.        \tag{1532}
\]
在 \(q=0\) 处定义被积函数为零。该式为 (G28) 的单色式。为明确任意常相位的适用性，在有理形状上用 [AXIS (3)](../spatial-flux76/AXIS.md) 的逐行行列式，另外两轴的动量可各自加此前的 \(\vartheta_j/L_j\)。用
\(\log|1-z e^{\mathrm i y}|^2-\log|1-z|^2
=2\sum_{n\ge1}z^n(1-\cos(n y))/n\)，改变时间动量变量为 \(t/M\)，即得该步对 \(M D\) 的贡献
\[
  2\sum_{n\ge1}\frac{1-\cos(n y_i)}n
       \int_{*,M}e^{-n r_i M\Omega(q/M)},
\]
其中三个 \(q\) 坐标均取在 \([-\pi M,\pi M)\)。这不要求中间投入的单色相位来自任何真实群元。因 \(c|q|\le M\Omega(q/M)\le |q|\) 且
\(\big||q|-M\Omega(q/M)\big|\le C|q|^3/M^2\)，先取主极限，再将差乘 \(M^2\)，含 \(1/n\) 后的绝对值受 \(C|q|^3e^{-cn|q|}\) 控制，格域外遗漏的项也满足此界。其积分求和有限，故 (1507) 和本页的三次展开给 (1532)。对照 (1530) 得三步总和正是 (1529) 的该色第二项。两边随正形状连续，故对全部形状成立。仅留 \(n=1\)、另外两轴最短代表和 \(1\le t\le2\)，便给 \(c(1-\cos y_i)\) 的下端。三轴与所有色求和即得 (1531)。

## 3　参数变化与零点

对任意固定阶 \(j\ge0\)，在正紧形状集上
\[
 |\partial_r^j W_{0,A,r}(x)|\le C_j\delta_A(x),\qquad
 |\partial_r^j W_{2,A,r}(x)|\le C_j\delta_A(x)^2,\qquad
            \|\partial_r^j W_{2,A,r}\|_{C^2_x}\le C_j .
                                                                    \tag{1533}
\]
形状导数只微分有界比例齐次乘子，不改变其 \(|k|\) 阶数，故逐项绝对求和可得。两项共同零点恰为三圈全部在中心的点，位于单位分支。若 \(\mathcal C_A\) 是其它分支，则 \(\delta_A\) 有固定正下端，因联合相位全零等价于三份伴随均为单位。由此 (1530) 的修正符号在每个非中心点均严格为正，对全部这些点同时成立，只需 \(M\) 足够大。
