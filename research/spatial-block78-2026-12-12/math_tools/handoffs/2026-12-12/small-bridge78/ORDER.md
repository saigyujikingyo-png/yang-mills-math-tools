# 原群慢能量严格大于半单中心化子的慢能量

本页是连续三矩阵算子的独立比较。记
\[
 H_{\mathfrak l}
 =-\tfrac12(\Delta_X+\Delta_Y+\Delta_Z)
   +\tfrac12\big(|[X,Y]|^2+|[X,Z]|^2+|[Y,Z]|^2\big),\qquad
 E_{\mathfrak l}=\inf\sigma H_{\mathfrak l}
\]
在 \(\mathfrak l^3\) 的全标量空间上。度量均由同一固定紧简单李代数 \(\mathfrak g\) 限制而来，\(\mathfrak l=0\) 时记 \(E_{\mathfrak l}=0\)。使用 [CENTRALIZER (G1)–(G2)](CENTRALIZER.md) 的非零 \(a\)，其伴随本征值为 \(0,\pm2\pi\mathrm i\)，
\(\mathfrak h=\ker\operatorname{ad}a,\ \mathfrak k=[\mathfrak h,\mathfrak h],\
 q_z=\dim\mathfrak g-\dim\mathfrak h=C_{\rm ad}|a|^2/(4\pi^2)\)。
记
\[
 e_D=\inf_{\substack{v\in H^1_0(0,\infty)\\\|v\|_2=1}}
   \int_0^\infty\big(\tfrac12|v'|^2+t|v|^2\big)\,dt .
\]
则
\[
 \boxed{\qquad E_{\mathfrak g}-E_{\mathfrak k}
                         \ \ge\ e_D\, (C_{\rm ad} q_z)^{1/3}>0 .\qquad}
                                                                    \tag{D1}
\]
直接用 \(\int_0^1|v|^2\le \tfrac12\int_0^1|v'|^2\) 和 \(t\ge1\) 于余段即有 \(e_D\ge1\)。

证明只将 \(X\) 变到中心化子内。对此变换保留径向动能。剩下 \(Y,Z\) 的半单常边交换子有一个外部偏置，对 \(Z\) 的半单分量作一次 Fourier 变换即可去掉。

## 1　选一部分正根

设 \(\mathfrak p=\mathfrak h^\perp\)，\(\mathfrak p^+\subset\mathfrak p_{\mathbb C}\) 是 \(\operatorname{ad}a\) 的 \(2\pi\mathrm i\) 本征空间。若 \(A\in\mathfrak h\)，其伴随作用与 \(\operatorname{ad}a\) 对易，故 \(\mathfrak p^+\) 保持不变。定义
\[
 L_A=-\mathrm i\,\operatorname{ad}A|_{\mathfrak p^+},\qquad
 \Omega=\{A\in\mathfrak h:L_A>0\},\qquad
 \delta(A)=\det L_A .
\]
\(L_A\) 自伴，\(\delta\) 为实多项式，\(\Omega\) 是包含 \(a\) 的开凸锥，边界上 \(\delta=0\)。取包含 \(a\) 的同一极大环面代数 \(\mathfrak t\subset\mathfrak h\subset\mathfrak g\)。选择正根系使
\[
 \mathcal R_{\mathfrak g}^+
   = \mathcal R_{\mathfrak h}^+\ \sqcup\
            \{\alpha:\alpha(a)=2\pi\}.
\]
可将 \(a\) 在 \(\mathfrak t\) 中向一个充分近的正则点扰动后取其正根系。写 \(d_{\mathfrak l}\) 为相应正根的线性函数乘积。在 \(\mathfrak t\) 上
\[
                 d_{\mathfrak g}=d_{\mathfrak h}\,\delta .
\]
相对于所选度量，存在仅依群、所取中心化子和度量的 \(C>0\)，对非负可测 \(F\) 有
\[
   \int_{\mathfrak g}F(X)\,dX
      =C\int_G dg\int_\Omega \delta(A)^2 F(\operatorname{Ad}_g A)\,dA ,
 \qquad               \Delta_{\mathfrak h}\delta=0 .                 \tag{D2}
\]
这里 \(dg\) 是概率 Haar，\(\Delta_{\mathfrak h}\) 是欧氏 Laplace 算子。

核对这两式。先对 \(F\) 作伴随平均。紧代数 \(\mathfrak l=\mathfrak g,\mathfrak h\) 上的共轭不变积分在 \(\mathfrak t\) 上的密度均为常数乘 \(d_{\mathfrak l}^2\)。确实正则点处，沿根实二维平面的轨道微分为该根值乘正交旋转，故体积倍率为根值平方。正则轨道与 \(\mathfrak t\) 的交点为 Weyl 轨道，重数固定，奇异点构成零测集。此处 \(\mathfrak h\) 只用其连通伴随作用。由于 \(\Omega\cap\mathfrak t\) 在正则点上是非空的若干个整 Weyl 腔，且全群的伴随平均在所有腔的积分相同，将 \(d_{\mathfrak h}^2\delta^2\) 合并为 \(d_{\mathfrak g}^2\) 即得积分式。

每个 \(d_{\mathfrak l}\) 都在 \(\mathfrak t\) 上调和。其 Laplace 算子作用结果仍为 Weyl 反不变量，故若非零必须被所有正根乘积整除，这与次数下降二矛盾。对 \(\mathfrak h\) 上的不变光滑函数 \(\delta\)，梯度在正则环面点属于 \(\mathfrak t\)。沿环面用上面的积分密度分部积分，得
\[
 (\Delta_{\mathfrak h}\delta)|_{\mathfrak t}
   =d_{\mathfrak h}^{-2}\operatorname{div}_{\mathfrak t}
                       (d_{\mathfrak h}^2\nabla_{\mathfrak t}\delta)
   = d_{\mathfrak h}^{-1}\Delta_{\mathfrak t}(d_{\mathfrak h}\delta)=0
\]
在 \(d_{\mathfrak h}\ne0\) 处成立。多项式连续性与伴随不变性给 (D2) 的第二式。

在 \(\Omega\) 上另有
\[
 t=\langle A,a\rangle/|a|>0,\qquad
 \operatorname{Tr}_{\mathfrak p}|\operatorname{ad}A|
     = 2\operatorname{Tr} L_A
     = \sqrt{C_{\rm ad}\, q_z}\, t .                                  \tag{D3}
\]
第一重等号中的实重数由共轭本征空间给出。后一重由
\(\sum_{\alpha}\alpha(a)\alpha(A)=C_{\rm ad}\langle a,A\rangle
=4\pi\operatorname{Tr} L_A\) 在 \(\mathfrak t\) 上成立，再经 \(\mathfrak h\) 的伴随作用推广。

## 2　把 \(X\) 的动能压到 \(\mathfrak h\)

取全空间紧支光滑测试 \(f(X,Y,Z)\)，在 (D2) 中对 \(Y,Z\) 同时作正交变量变换。固定 \(g\) 并记
\[
 F(A,Y,Z)=f(\operatorname{Ad}_g A,\operatorname{Ad}_g Y,\operatorname{Ad}_g Z),
 \qquad u(A,Y,Z)=1_\Omega(A)\delta(A)F(A,Y,Z).
\]
在积分表达中，\(X\) 的梯度平方至少为 \(|\nabla_A F|^2\)，因为此时仅保留固定 \(g\) 下 \(\operatorname{Ad}_g\mathfrak h\) 方向。相应体积的平方根可精确吸收，
\[
          \int_\Omega\delta^2|\nabla_A F|^2\,dA
                        =\int_{\mathfrak h}|\nabla_A u|^2\,dA .       \tag{D4}
\]
确实 \(1_\Omega\delta\) 因边界值零而局部 Lipschitz。展开右端，额外两项之和是
\(\int_\Omega\nabla\delta\cdot\nabla(\delta |F|^2)\)，为零。可把 \(1_\Omega\delta |F|^2\) 作紧支 \(H^1\) 测试，用 (D2) 直接分部积分。这样得到的是零延拓的全空间导数。\(Y,Z\) 的动能和势均以 \(u\) 直接写出。至此未要求 \(f\) 预先具有规范不变性。

正交分解 \(\mathfrak g=\mathfrak k\oplus\mathfrak z(\mathfrak h)\oplus\mathfrak p\)，对应分量以角标 \(k,c,p\) 表示。因为 \(A\in\mathfrak h\)，
\[
 \begin{split}
 |[A,Y]|^2&=|[A_k,Y_k]|^2+|[A,Y_p]|^2,\\
 |[A,Z]|^2&=|[A_k,Z_k]|^2+|[A,Z_p]|^2,\\
 |[Y,Z]|^2&\ge |[Y_k,Z_k]+B|^2,\qquad B=P_{\mathfrak k}[Y_p,Z_p] .
 \end{split}
\]
其中 \([\mathfrak h,\mathfrak p]\subset\mathfrak p\)，故无其他项进入半单投影。先用 \(Y_p,Z_p\) 的全部动能与两份对应二次势。对固定 \(A\) 按 \(|\operatorname{ad}A|_{\mathfrak p}\) 的实正交本征基逐个作谐振子配方，每份给一半的频率迹，两份合得 (D3) 的 \(\sqrt{C_{\rm ad}q_z}\,t\)。这时余下的 \(B\) 仍原样依赖 \(Y_p,Z_p\)。

令 \(t\) 的动能配这份线性势。因 \(a\in\mathfrak z(\mathfrak h)\)，它与 \(A_k\) 的动能正交。由 (D4) 的零延拓和 \(\Omega\subset\{t>0\}\)，对几乎所有其余坐标，\(u\) 沿 \(t\) 属于 \(H^1_0(0,\infty)\)。伸缩给出 \(e_D(C_{\rm ad}q_z)^{1/3}\|u\|^2\) 的贡献。其余未用的中心动能均非负。

## 3　只剩一张有偏置的面

固定 \(Y_p,Z_p\) 和其他非半单变量。对 \(A_k,Y_k,Z_k\) 的余下三份动能和三张面，只须证明对任意常向量 \(B\in\mathfrak k\) 有
\[
 -\tfrac12(\Delta_X+\Delta_Y+\Delta_Z)+
     \tfrac12\big(|[X,Y]|^2+|[X,Z]|^2+|[Y,Z]+B|^2\big)
                    \ \succeq\ E_{\mathfrak k}                     \tag{D5}
\]
作为 \(\mathfrak k^3\) 上的型不等式。这里 \(X,Y,Z\) 暂代三份半单变量，按 (D4) 允许将 \(A_k\) 在截面外零延拓。

将 \(Z\) 作酉 Fourier 变换，记对偶变量为 \(\zeta\)，变换后的波为 \(v\)。两张含 \(Z\) 的面分别变为以下两个向量的平方范数，
\[
           \mathrm i\,\operatorname{ad}X\,\nabla_\zeta v,\qquad
           \mathrm i\,\operatorname{ad}Y\,\nabla_\zeta v+Bv .
\]
对于每个实一阶方向导数 \(D\) 和实数 \(b\)，
\[
                  \big|D(|v|)\big|\ \le\ |(\mathrm i D+b)v|
\]
几乎处处成立，在 \(v\ne0\) 处取与 \(v/|v|\) 配对后的虚部即可。零点可用弱链式法则。对上两项逐分量应用，再对 \(X,Y\) 导数取模。其余 \(|\zeta|^2\) 和 \(|[X,Y]|^2\) 乘法项不变。于是带偏置的型不小于无偏置的 Fourier 型在 \(|v|\) 上的值。逆变换后得到 (D5)。先在紧支光滑函数上证明，再按型闭包延拓。本步只需消掉一张面的偏置。多面情形可按 [OFFSET §1](OFFSET.md) 依次处理。

因此每个固定 \(g\) 下，变换后的总能量至少为
\((E_{\mathfrak k}+ e_D(C_{\rm ad}q_z)^{1/3})\|u\|^2\)。对 \(g\) 积分，(D2) 的共同常数在范数和能量两边相同，证明 (D1)。

## 4　一般真子代数的慢能量密度严格较小

设 \(\mathfrak g\) 为紧简单李代数，\(\mathfrak k\subset\mathfrak g\) 任一非零紧子代数，沿用限制内积，本节另记 \(d_{\mathfrak l}=\dim\mathfrak l\)。若 \(\mathfrak k\) 含中心，\(E_{\mathfrak k}\) 取全空间谱底，等于半单部分的谱底，因为中心是自由动能。第 3 节的去偏置证明不依赖代数半单。则
\[
 \boxed{\qquad
        \frac{E_{\mathfrak k}}{d_{\mathfrak k}}
                \le \frac{E_{\mathfrak g}}{d_{\mathfrak g}} .
 \qquad}                                                           \tag{D6}
\]
证明。记 \(P\) 为 \(\mathfrak k\) 的正交投影。对 \(X_i=x_i+p_i\) 分解，\(x_i=PX_i\)。固定三个 \(p_i\)，有
\(P[X_i,X_j]=[x_i,x_j]+P[p_i,p_j]\)。确实 \([\mathfrak k,\mathfrak k^\perp]\subset\mathfrak k^\perp\)。先将 (D5) 扩大到所有三张面各有一个独立常偏置的情形。对 \(x_3\) 作 Fourier 变换，在第 13 和 23 面同时用上述取模估计，留下第 12 面的乘法项。逆变换后改对 \(x_2\) 作 Fourier 变换，取模消掉第 12 面的偏置，第 23 面的导数项仍可取模。这样连续两次取模并逆变换得到一个同范数的波，其无偏置能量不大于原波的带偏置能量。每次比较均先在紧支光滑函数上做，按型闭包即得谱底下界。故 Fubini 给
\[
 \tfrac12\sum_i\|P\nabla_{X_i} f\|_2^2+
       \tfrac12\sum_{i<j}\|P[X_i,X_j] f\|_2^2
                  \ \ge\ E_{\mathfrak k}\|f\|_2^2 .
\]
对 \(\operatorname{Ad}_g\mathfrak k\) 逐个应用后取 Haar 平均。平均投影为
\((d_{\mathfrak k}/d_{\mathfrak g})I\)，因为它自伴，各本征空间均是理想。故动能和势能同时乘这个比例，得到 (D6)。特别地 \(SU(N)\) 到 \(SU(N-1)\) 时
\(E_{\mathfrak g}-E_{\mathfrak k}\ge (2N-1)E_{\mathfrak g}/(N^2-1)\)，仍用同一度量。此界与 (D1) 各自有效，可取较强者。

对真子代数，(D6) 实为严格不等式。若 \(\mathfrak k\) 阿贝尔，则 \(E_{\mathfrak k}=0<E_{\mathfrak g}\)。若中心和半单部分均非零，先对其半单部分用 (D6)，再用 \(E_{\mathfrak g}>0\) 即可。若 \(\mathfrak k\) 半单且假设等号，取 \(\mathfrak g\) 的正基态 \(f\)。其伴随不变性使上面取平均前每个共轭投影都已取等。\(f\) 严格正且 Schwartz，见 [QUARTIC 首段](QUARTIC.md)。把 \(f\) 限在各个固定 \(p\) 上，纤维的能量差是连续非负函数，积分为零，故处处为零。

可选 \(p_1=0,\ p_2,p_3\in\mathfrak k^\perp\) 使 \(B=P[p_2,p_3]\ne0\)，否则内积不变性会给 \([\mathfrak k,\mathfrak k^\perp]=0\)，与 \(\mathfrak g\) 简单矛盾。此时只剩第 \(23\) 面有偏置。对第 \(3\) 个变量作 Fourier 变换，得到光滑波 \(v\)。在 \(x_1=x_2=\zeta_3=0\) 处其值是正函数的积分，严格为正。在这个点，去偏置前该面给 \(|Bv|^2>0\)，去掉后给零，因为 \(\operatorname{ad}x_2=0\)。在邻域内仍严格，其他项均不增，故纤维不可能取等。
