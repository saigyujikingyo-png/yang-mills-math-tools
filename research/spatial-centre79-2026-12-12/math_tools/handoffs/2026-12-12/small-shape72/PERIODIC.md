# 三轴交换角的整个周期势与局部四阶导数

用 [AXIS (1049)](AXIS.md) 的标量 \(f\)，按固定轴次序写三个周期为 \(n,n/a,n/b\)，并假设 \(A^{-1}\le a,b\le A\)，其中 \(A\ge1\) 任意固定。对 \(\nu\in\mathbb Z^3\) 设 \(d_\nu=(\nu_1,\nu_2/a,\nu_3/b)\)，并取
\[
 \begin{split}
   W_n(t)&=n\sum_{p\ne0}[f(p+t/n)-f(p)],\\
   \mathscr V(t)&=\frac1{\pi^2ab}\sum_{\nu\ne0}
           \frac{1-\cos(d_\nu\cdot t)}{|d_\nu|^4},\qquad
          W(t)=\mathscr V(t)-|t| ,
                 \qquad t\in\mathbb R^3 .
 \end{split}                                                        \tag{1067}
\]
全体平移后的频率和差，若包含 \(p=0\) 项，乘 \(n\) 后在整个角空间以 \(O_A(n^{-2})\) 一致逼近 \(\mathscr V\)。扣除零块后有更强的局部结论。定义
\[
 \begin{split}
    P_3(t)&=-\frac1{24}\left(|t|^3+\sum_\alpha t_\alpha^4/|t|\right),
                     \qquad P_3(0)=0,\\
    K_6(x)&=\frac4{\pi^2 |x|^6}
                  \left(1-2\frac{\sum_\alpha x_\alpha^4}{|x|^4}\right),
                      \qquad x\ne0,\\
    W_2(t)&=\frac1{ab}\sum_{\nu\ne0}
             K_6(d_\nu)[\cos(d_\nu\cdot t)-1]-P_3(t).
 \end{split}
\]
在 \(|t|\le c_A\) 上 \(W,W_2\) 均光滑，且
\[
        \boxed{\quad
       \|W_n-W-n^{-2} W_2\|_{C^4(|t|\le c_A)}\le C_A n^{-4}.
        \quad}                                                      \tag{1068}
\]
两函数在该球内的每个固定阶导数上端只依赖 \(A\) 和阶数。所有求和都按完整三维实重数。对于同时交换的常边 \(q_i\)，把 \(t_\alpha/n\) 取为 \(-{\rm i}\operatorname{ad}q_\alpha\) 的联合特征角，按颜色求和即可。这种写法不需要选基本 Weyl 室。在 \(|t|\) 有界的更大区域也有函数值余项 \(O_A(n^{-4})\)，常数依有界区域，越过其他周期格点时不主张 \(C^4\) 界。

## 1　标量符号的远 Fourier 系数

按 \(\widehat f(m)=(2\pi)^{-3}\int_{[-\pi,\pi]^3}f(p)e^{-{\rm i}m\cdot p}dp\) 归一。对 \(|m|\ge1\)，
\[
           \widehat f(m)
                =-\frac1{\pi^2|m|^4}+K_6(m)+O(|m|^{-8}).           \tag{1069}
\]
为验证，在原点附近令 \(r=|p|\)，有 \(f(p)=r+P_3(p)+E(p)\)，且对任意固定多指标 \(\alpha\)，
\(|\partial^\alpha E(p)|\le C_\alpha r^{5-|\alpha|}\)。
在 \(p=r\theta,\ |\theta|=1\) 下，由 \(u(r\theta)/r^2\) 关于 \(r\) 是光滑偶函数、在零等于一，直接对正平方根和反双曲正弦展开。角导数在整单位球面有界，转回笛卡尔坐标每阶至多失 \(r^{-1}\)。在局部切断后，对 \(E\) 作半径 \(\delta\) 的二进环分割。每环的 Fourier 系数至多
\(C_N\delta^8(1+|m|\delta)^{-N}\)，来自体积、函数大小与 \(N\) 次分部积分。取 \(N>8\) 求和得 \(O(|m|^{-8})\)。远离零的部分光滑，任意阶衰减。

剩下两项可用同一径向光滑切断 \(\chi\)，在零附近等于一，支在基本盒内部。以同样 \((2\pi)^{-3}\) 归一，\(\chi(p)/|p|\) 在连续频率 \(x\) 上的 Fourier 变换等于
\[
       \frac1{2\pi^2 |x|}\int_0^\infty\chi(r)\sin(|x|r)\,dr
          =\frac1{2\pi^2 |x|^2}+O_N(|x|^{-N}) .
\]
余项及任意固定阶导数都快速衰减，因为第一次分部积分后仅余支在远离零处的光滑导数。故 \(\chi r\) 的主变换为作用 \(-\Delta_x\) 后的 \(-1/(\pi^2 |x|^4)\)。而 \(\chi P_3\) 对应
\[
      -\frac1{24}\left(\Delta_x^2+\sum_\alpha\partial_{x_\alpha}^4\right)
                  \frac{1}{2\pi^2 |x|^2}=K_6(x).
\]
这也给连续 \(x\ne0\) 处的符号和快速余项。合并得 (1069)。

## 2　周期采样及尖点的局部消去

因为 (1069) 绝对可和，有限轴向求和可交换到 Fourier 系数上，每轴仅保留频率为对应周期倍数者。\(n d_\nu\) 是整数向量，且 \(V=n^3/(ab)\)。故
\[
       n\sum_p[f(p+t/n)-f(p)]
          =\frac{n^4}{ab}\sum_{\nu\ne0}
              \widehat f(n d_\nu)\,[\cos(d_\nu\cdot t)-1].          \tag{1070}
\]
代入 (1069)，余项在至多四阶 \(t\) 导数后仍受
\(C_A n^{-4}\sum_{\nu\ne0}|\nu|^{-4}\) 控制。以
\(n f(t/n)=|t|+n^{-2}P_3(t)+O_A(n^{-4}|t|^5)\)
扣掉普通零块，余项至多四阶导数的大小由上一节给出，四阶导数也可连续延到零。

还需说明 \(W,W_2\) 在零点本身的正则性，不能直接对 (1067) 逐项求四阶导。取支架在周期盒 \((-\pi,\pi)\times(-\pi a,\pi a)\times(-\pi b,\pi b)\) 内的固定径向光滑 \(\chi\)，在 \(|t|\le2c_A\) 等于一。这个周期盒上的 \(\chi(t)|t|\) 和 \(\chi P_3\) 的 Fourier 系数，在 \(d_\nu\ne0\) 处分别是
\(-1/(\pi^2 ab |d_\nu|^4)\) 和 \(K_6(d_\nu)/(ab)\) 加任意阶快速衰减的余项，正是第一节的连续变换。所差余项可逐阶绝对求和，常数在比例紧集内一致。因此从两份周期级数分别减去这两个局部项后均光滑，在小球内就是 \(W,W_2\)，加减常数不影响正则性。由此得 (1068)。

特别在第一个方向上，把 [ASPECT (1058)](ASPECT.md) 与 (1068) 相比可得
\[
       -\tfrac12\partial_1^2 W(0)=\mathscr D(a,b),\qquad
        \tfrac12\partial_1^2 W_2(0)=\mathscr K(a,b).
                                                                    \tag{1071}
\]
先对正有理比例沿共同整数倍比较两个趋近阶次，再用正实比例的连续性。该连续性对形状积分由指数控制给出，对光滑余项由局部切断后的快速衰减一致给出。同理
\(-\partial_2^2 W(0)/2=a^{-1}\mathscr D(1/a,b/a)\)，
\(-\partial_3^2 W(0)/2=b^{-1}\mathscr D(1/b,a/b)\)。

## 3　四次系数的约束

在零附近按逐坐标反射写
\[
   W(t)=-\sum_i d_i t_i^2
            +\sum_i A_i t_i^4+\sum_{i<j} A_{ij}t_i^2t_j^2+O_A(|t|^6).
\]
有
\[
            24\sum_i A_i+8\sum_{i<j} A_{ij}=\frac1{\pi^2 ab}.
                                                                    \tag{1072}
\]
确实在周期分布意义下，
\(\Delta^2\mathscr V=1/(\pi^2 ab)-8\pi\delta_0\)。
这是 (1067) 与周期点质量的 Fourier 系数直接比较，因为周期盒体积为 \((2\pi)^3ab\)。在小球内 \(\Delta |t|=2/|t|,\ \Delta (1/|t|)=-4\pi\delta_0\)，由避开零点分部积分再在小球面取通量可证。于是 \(\Delta^2 W=1/(\pi^2 ab)\) 在原点附近处处成立。取零点即证 (1072)。立方盒 \(A_i=A,\ A_{ij}=B\) 时为 \(72A+24B=1/\pi^2\)。此处 \(B\) 表示混合四次系数，积分中的 \(B(v)\) 仍按 [AXIS](AXIS.md) 表示双曲函数。
