# 临界长度上原体积项的四次密度

取 [LINEAR](LINEAR.md) 的高模、试分布、图和截断域 \(\mathcal U\)，\(N\asymp m^4\)，\(m\tau\le c_0\)，\(m\to\infty\)。允许 \(m\) 为裸参数平方根的固定小正倍数。使用 [ORDER](../spatial-third69/ORDER.md) 的速度，或 [OUTPUT](../spatial-pressure68/OUTPUT.md) 的同长并列腿平分。令
\[
 B_J(\xi)=j_b(\tau Z+\tau^2Y)-\tau^2 J_2(Z),\qquad
       Z=R\xi,\quad Y=Rv(\xi),\quad \xi\sim\gamma .
\]
\(j_b\) 是 [VOLUME (29)](../variance62/VOLUME.md) 的规范行列式与指数 Haar 的相对对数体积，\(J_2=J_{b,2}\)。令 \(D_3,D_4\) 如 [CHAOS](CHAOS.md)，常数 \(c_J\) 如 [DENSITY](DENSITY.md)。对任意固定 \(p\ge2\) 有
\[
 \boxed{\begin{split}
    \|1_{\mathcal U}(B_J-\tau^4 E_\gamma D_4)\|_{L^p_\gamma}
       +\|1_{\mathcal U}\nabla_\xi B_J\|_{L^p_\gamma}
              &\le C_{a,p}\,\tau^3\sqrt N\,\log(2m)=o(1),\\
        \tau^4 E_\gamma D_4 &= N\tau^4 c_J+o(1).
 \end{split}}                                                       \tag{G12}
\]
期望用完整 Gaussian。梯度只作用于实际函数，未对截断指示微分。\(c_J\) 的收缩级数绝对收敛，不依赖背景、图和固定的长宽比。本页的第二行用定性收敛。[RATE (G13)](RATE.md) 另给随格的定量比较，允许第一行直接将 \(\tau^4 E_\gamma D_4\) 换成 \(N\tau^4 c_J\)。

## 1　三次以下的迹和局部 Haar 项

写 \(j^{\le3}(X)\) 为全部边 Haar 项与对数行列式前三个迹。其 Taylor 多项式取到物理边次数四，包括一次项，它在 \(E\) 上为零。由 [CHAOS §1](CHAOS.md) 的系数和及每个局部因子的解析性，余项 \(R_5(X)\) 在小球有
\[
           |R_5(X)|\le C_a\|X\|_5^5,\qquad
       |R_5'(X)[d]|\le C_a\|X\|_8^4\|d\|_2 .
\]
逐项 Taylor 时至多涉及三处位置，局部余项由 \(C_a(\sum|X_{e_i}|)^5\) 上控，导数余项是四次幂乘 \(\sum |d_{e_i}|\)。对各绝对系数用 Hölder 和单位置边缘界即可。由 \(Z,Y\) 的逐点固定阶矩及 \(\|\partial_\xi y\|\le C_a m\tau\) 在 \(\mathcal U\) 上成立，函数和梯度在该域的 \(L^p\) 上端分别为
\[
                   C_{a,p}N\tau^5,\qquad
                   C_{a,p} m\sqrt N\,\tau^5 .
\]
在余下多项式中代入 \(y=\tau Z+\tau^2Y\)，所有 \(\tau^5\) 起的项仍为固定次 Gaussian 多项式，各单项的 \(L^p\) 至多 \(C_{a,p} N\tau^5\)，由固定根的绝对系数和与逐点矩得到。梯度 \(L^p\) 由固定次的正规次估计不超过同一上端的固定倍数。到 \(\tau^4\) 的部分恰为
\[
        \tau^2 J_2(Z)+\tau^3 D_3
             +\tau^4\big(D_4+\tfrac14\operatorname{Tr} M^4\big),
                      \qquad M=L_1(Z).
\]
这里加回的四次迹在下一节单列。特别地混合项中没有把 \(Y\) 当成独立 Gaussian。

## 2　第四个迹及以后

记 \(L=L(y),\ B=\tau M\)。在 \(\mathcal U\) 上 \(\|L\|\le1/2\)。首个要保留的迹为 \(-\operatorname{Tr}L^4/4\)。由迹的循环性，望远镜每项在一份 \(L-B\) 之外有三份连续的 \(L^j B^{3-j}\)，其中必有同类相邻两份。故
\[
 |\operatorname{Tr}(L^4-B^4)|
     \le 4\|L-B\|_{\rm HS}(\|L\|+\|B\|)
                    \big(\|L^2\|_{\rm HS}+\|B^2\|_{\rm HS}\big).
\]
更高阶级数绝对值之和至多 \(2\|L^2\|_{\rm HS}^2\|L\|\)。均由 [LINEAR (G4)](LINEAR.md) 和 Hölder 给 \(C_{a,p}N\tau^5\ell\) 的 \(L^p\) 上端。

对四阶起的全部实际迹微分，循环性抵消分母，每个方向一份微分因子。对 \(\xi\) 的任意单位方向，绝对值之和至多
\[
       2 C_a m\tau\,\|L^2\|_{\rm HS}\|L\|
\]
由 [LINEAR (G5)](LINEAR.md)。对 \(\operatorname{Tr} B^4\) 也有 \(4 C_a m\tau\,\|B^2\|_{\rm HS}\|B\|\) 的上端，因 \(\|L_1(Rh)\|_{\rm HS}\le C_a m\) 对单位向量成立。梯度差的 \(L^p\) 因而至多 \(C_{a,p}m\sqrt N\,\tau^4\ell\)。

合并得到
\[
 \begin{split}
 \|1_{\mathcal U}(B_J-\tau^3D_3-\tau^4D_4)\|_{L^p_\gamma}
                       &\le C_{a,p}N\tau^5\ell,\\
 \|1_{\mathcal U}\nabla_\xi(B_J-\tau^3D_3-\tau^4D_4)\|_{L^p_\gamma}
                       &\le C_{a,p}(N\tau^5+m\sqrt N\,\tau^4\ell).
 \end{split}
\]
由 [CHAOS (G7)](CHAOS.md)，完整 Gaussian 的三次项奇对称且 \(\tau^3D_3\) 的 \(L^p\) 至多 \(C_{a,p}\tau^3\sqrt{N\ell}\)。四次项的中心化部分至多 \(C_{a,p}\tau^4m\sqrt N\,\ell\)，梯度同阶。因 \(m\tau\) 与 \(\sqrt N\,\tau^2\) 有界，以上总额至多 \(C_{a,p}\tau^3\sqrt N\,\ell\)。最后用 [DENSITY (G8)](DENSITY.md) 给 (G12) 第二行。

## 3　实际常值列的处理

在 [LOW (F3)](../current-audit67/LOW.md) 的每张固定图上，真实低模列是
\(\operatorname{Ad}(e^y)J_b|_{E_0}\)，简化列是 \(J_y|_{E_0}\)。先把 \(J_b|_{E_0}\) 从真实列提出，它保持共同中心化子，行列式为 \(1+O_a(m^{-1})\)，在相对零点的对数中精确消去。把两方阵首列组右乘同一个 \(\Lambda^{-1}\)，记简化矩阵 \(P(y)\)，两者的剩余差为 \(\mathcal E(y)\)。其支架仅在 \(4k\) 个常值列上。因常值正交基的每个分量都有 \(N^{-1/2}\)，有
\[
 \|\mathcal E(y)\|\le C_a N^{-1/2}\|y\|_2,\qquad
          \|\mathcal E'(y)[d]\|\le C_a N^{-1/2}\|d\|_2 .
\]
\(P(y)^{-1}\) 在小球内一致有界，由 [GAUGE §2](../variance62/GAUGE.md)，或 [ASPECT §1](../spatial-pressure68/ASPECT.md) 的归一后可逆性。\(\|P'(y)[d]\|\le C_a\|d\|_2\)，因为首列组的变化只读相邻边，\(\Lambda^{-1}\) 的逐行二范数一致有界，其余列是逐边系数。故相对零点的对数差
\(r(y)=\log|\det(I+P(y)^{-1}\mathcal E(y))|\)
满足
\[
 |r(y)|\le C_a N^{-1/2}\|y\|_2,\qquad
 |r'(y)[d]|\le C_a N^{-1/2}(1+\|y\|_2)\|d\|_2 .
\]
确实可把行列式和对数微分都缩到最后 \(4k\) 列，扰动由小四次范数控制。于是试分布下
\[
      \|1_{\mathcal U} r(y)\|_{L^p_\gamma}\le C_{a,p}\tau,\qquad
      \|1_{\mathcal U}\nabla_\xi r(y)\|_{L^p_\gamma}
                 \le C_{a,p}m\tau(N^{-1/2}+\tau).
\]
特别地实际相对体积也可减去原简化二次项而保留同一常数和 \(o(1)\) 误差。若在变换以前的高模积分中处理列比，原截断高模概率由 [STEIN (35)–(37)](../variance62/STEIN.md) 的方差界及平移得到逐坐标矩，故 \(E_{\mu_b}\|y\|_2\le C_a\tau\sqrt N\)。此处只需小球强凸性和 \(m\tau\) 足够小。实际末列对该积分的乘法修正亦为 \(1+O_a(m^{-1}+\tau)\)。这比用 \(\|y\|_4\) 控制比值更强，因为临界尺度的四次范数通常只保持有界。
