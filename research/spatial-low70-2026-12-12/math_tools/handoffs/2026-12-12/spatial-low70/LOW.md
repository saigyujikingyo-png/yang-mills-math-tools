# 把有限个低频输入从涨落中分离

四维普通 Wilson 作用。设四条偶周期介于 \(m,Am\) 之间，\(m\) 是二幂，先固定 \(A\ge2\)，\(m\tau\) 落在给定正紧区间，\(\tau=\beta^{-1/2}\)。设 \(\mathcal E\) 是[固定截面](../spatial-pressure68/ASPECT.md)中已去常值的全部实横向空间，\(R=\iota_{\mathcal E}D_b^{-1/2}\)，\(D_b\) 是面作用的真实高模 Hessian。此处 \(b\) 表低模常边，仍按该页 (A2) 取 \(|b_i|<d_a/l_i,\ m^2 f_b<\epsilon_A\)，另允许将 \(m^2 f_b\) 的上限缩至趋零。记 \(N=\prod_i l_i\)。本页常数可依赖这些固定的比例、图和截频常数。

用第 69 轮的 [ORDER](../spatial-third69/ORDER.md)、[FLUCTUATIONS](../spatial-third69/FLUCTUATIONS.md)，保留 \(P=-V_3(R\xi),\ U=J_2(R\xi)-V_4(R\xi),\ A_v=Dv\) 和
\[
        Q=U+\nabla P\cdot v-\tfrac12 |v|^2
                                -\tfrac12\operatorname{Tr} A_v^2 .
\]
取大常数 \(B\) 固定，以 \(L,H\) 表 \(0<\kappa<B/m,\ \kappa\ge B/m\) 两个投影，\(0\) 不在 \(\mathcal E\)。对 \(\xi=x+\eta\) 固定 \(x=Lx\)，只在 \(H\) 上取标准实 Gaussian \(\eta\)。记 \(D=|x|\le m^{11/20}\)。低频维数对 \(m\) 有固定上端。任意 \(D\) 下，条件试分布的速度选择为
\[
           u=u_x(\eta)=v(x+\eta)-v(x),\qquad
                     T_x\eta=\eta+\tau u.                          \tag{1}
\]
有高频输入时输出频率至少为 \(B/m\)，故 \(Hu=u\)。高低边界不分割共轭组。沿用原表使
\[
      P(x+\eta)-\eta\cdot u=P(x)+\eta\cdot v(x).
                                                                    \tag{2}
\]
特别地，删掉两个输入都低的速度项有显式剩余，不能在配对中再删一次。

## 1　Wick 正规次的低腿

用 \(\|\cdot\|_{p,H}\) 表 \(\eta\) 下的 \(L^p\) 范数。所有 \(p\ge2\) 固定。把量在 \(x=0\) 的值写作 \(Q(\eta)\)。则
\[
 \begin{split}
 \|Q(x+\eta)-Q(\eta)\|_{p,H}
       &\le C_p\big[m\sqrt{\log(2m)}(D+D^2)+D^3+D^4\big],\\
 \|\nabla_H(Q(x+\eta)-Q(\eta))\|_{p,H}
       &\le C_p\big[m\sqrt{\log(2m)}(D+D^2)+D^3\big].              \tag{3}
 \end{split}
\]
范数在全实空间取，内积与迹包含所有颜色和方向。先把 \(Q\) 按未条件化的全空间写成常值、二次和四次正规项。正交分块后每个原 Wick 单项式拆为低与高 Wick 单项式的乘积。差中有至少一个低位置，低次数 \(j\) 的差多项式上端为 \(C_j\sum_{i=1}^j D^i\)。对每种 \(j\) 只需算固定低指标后余下的高指标系数二范数。高 Wick 多项式及其梯度的固定阶矩由该范数乘只依次数与矩阶的常数控制，由 Gaussian 配对或有限阶超压缩即得。梯度自动去掉纯低部分。二次项由[二次系数界 (7)](../spatial-pressure68/WICK.md)至多 \(C m\)，以下只核四次项。

令 \(a_i=\kappa_{p_i}\)，\(k=\kappa_{p_1+p_2}\)，\(\sum p_i=0\)。除系数的共同 \(N^{-1}\) 外，四次作用给 \(\prod a_i^{-1}\)。速度项按 [第 69 轮 (13a)](../spatial-third69/FLUCTUATIONS.md) 有上端
\[
        \frac{\max(k,a_1,a_2)}{k a_1a_2}
                         \frac{1_{a_3,a_4\le k}}{a_3 a_4} .
\]
不可用的内部动量取零。低动量的倒频率至多 \(C m\)。固定三或四条低腿时，全部动量为 \(O(1/m)\)，余下一腿如有则被确定。两种系数在乘 \(N^{-1}\) 后均为 \(O(1)\)。

固定两条低腿时，四次作用由 \(\sum a^{-4}\le CN\log(2m)\) 及 Cauchy 得二范数上端 \(C\sqrt{\log(2m)}\)。速度项若固定前两腿，其余两腿受最大频率约束，只有固定个选项。若固定后两腿，则 \(k\le2B/m\)，余下两腿的平方和用
\[
    N^{-1}\!\sum_{p_1+p_2=p}
       \frac{\max(k,a_1,a_2)^2}{k^2 a_1^2a_2^2}\le C k^{-2}
\]
得二范数上端 \(C m\)。若各固定一条腿，\(k\le 4B/m\) 先按全部低处理，其余 \(k\) 的两条可变腿与 \(k\) 同量级，系数在 \(N^{-1}\) 前至多 \(C m^2/k^2\)，又得 \(C\sqrt{\log(2m)}\)。

固定一条低腿时，四次作用的其余三条倒频率平方按 Young 不等式得归一卷积有界。速度项若固定前一组的一条腿，前一组至多 \(C m/k\)，后一组按最大频率归一平方和 \(O(1)\)。若固定后一组的一条腿，该组至多 \(C m/k\)，前一组归一平方和 \(O(k^{-2})\)。这里当 \(k\le 2B/m\) 时可用 \(k\ge c/m\) 直接核对 \(C m/k\)。最后对 \(k\) 的归一和至多花 \(C\log(2m)\)。故单低腿二范数至多 \(C m\sqrt{\log(2m)}\)。以上估计在对称化前对所有排列成立。合并即 (3)。

## 2　与完整表的关系

用
\[
       Q_x=U(x+\eta)+\nabla P(x+\eta)\cdot u-\tfrac12 |u|^2
                         -\tfrac12\operatorname{Tr}(D_H u)^2 ,
\]
其中最后是矩阵平方的迹。差的非行列式部分为
\[
            -\nabla P(x+\eta)\cdot v(x)
                    +v(x+\eta)\cdot v(x)-|v(x)|^2/2 .
\]
\(v(x)\) 只占 \(\kappa\le2B/m\)，范数至多 \(C D^2\)。按 [OUTPUT (1)](../spatial-pressure68/OUTPUT.md) 固定一个这些频率的输出，\(\nabla P(\eta)\) 二范数至多 \(C m\)。其单低输入项在另一输入上也仅涉及固定个 \(O(1/m)\) 频率，系数 \(O(1)\)。\(v\) 满足相同或更好上端。于是该差为 \(O_p(mD^2+D^3+D^4)\)，其高梯度为 \(O_p(mD^2+D^3)\)。这里及下文 \(O_p\) 指固定 \(L^p\) 上端。行列式的低对角块只看两共轭频率到同组的三元组，按 [ORDER (7)](../spatial-third69/ORDER.md) 必有 \(\kappa\ge\sqrt3\)，所以没有低对角块贡献。

记 \(E Q\) 为**全空间** Gaussian 期望。由 (3) 及上述差，有
\[
 \begin{split}
   \tau^2(Q_x-EQ)&=\tau^2(Q(\eta)-EQ)+o_{L^p}(1+D^2),\\
   \tau^2\|\nabla_H Q_x\|_{p,H}&\le C_p+o(1+D).                    \tag{4}
 \end{split}
\]
统一的 \(o\) 表除以所列因子后的上确界趋零。\(x=0\) 时的界也可直接用全空间 Wick 范数。在有限个坐标取零的评价泛函对有界次数的多项式是有界的，范数可依赖 \(B\)。若再给 \(x\) 独立标准实 Gaussian 律，则 (3) 的右侧可整项作矩估计，因为 (3) 本身不要求截断 \(D\)。因此 \(N^{-1/2}(Q(\eta)-E Q)\) 与原表有同一个中心极限定律。这个比较同时保留了有限体积公共均值 \(E Q\)。
