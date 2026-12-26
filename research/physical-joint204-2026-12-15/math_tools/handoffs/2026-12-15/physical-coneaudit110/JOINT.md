# 固定两个旁观整数的薄层，及纵向速度趋于一时的局部极限

此页只用矩形接口，不用[有理商格加强](LATTICES.md)。固定 [K56](../physical-cone110/SHELL.md) 的正紧盒 \(I\)。记 \(h\in\mathbb Z^2\) 为两根旁观标记，\(k_h=2\pi h/(Y,Z)\)，\(P=2\pi m/x>0,\ D=E-P\)，定义
\[
                Q=E^2-P^2-|k_h|^2\ge0 .
\]
与[两个尺度](SHELL.md)中的 \(R^2\) 不同，\(Q\) 扣除了全部三维动量。

**结论。** 若无严格初值，对任意固定 \(0<\alpha<\beta<\infty,\ H<\infty\)，存在 \(0<\delta<1\) 和 \(M_0\)，对所有 \(T\ge M\ge M_0,\ |k_h|\le H M\) 及每个指定的 \(h\) 都有
\[
 \boxed{\quad
 \#\{i:h_i=h,\ \alpha T\le P_i\le\beta T,\
                     \delta M^2\le Q_i\le M^2\}
       \ \asymp_{I,\alpha,\beta,H}\ T^2 M^2 .
 \quad}                                                     \tag{B1}
\]
上端也覆盖 \(0\le Q\le M^2\)。在两个尺度极端分离时，还可识别下文 (B8) 的乘积测度。纵向仍取区间。未断言在这个薄层内每个指定的纵整数具有相同数量的根。

## 一　普通表两个角的积分界

写 \(F_\theta(t;X)=G^{(0,\theta)}(t;X,Y,Z)\)，\(F_h^{\,\wedge}\) 是两角 Fourier 系数，\(\theta\in\mathbb T^2\)。固定 \(X\ge x_{\min}>0,\ 0<t\le t_0(I)\)。令 \(r_j\) 为二维格
\[
                 (t,\theta_j S_j),\quad(0,S_j),
           \qquad S_j=Y,Z
\]
的最短非零向量长，\(\mathcal R=\max_j r_j/t\)。有 \(t\le r_j\le C_I\sqrt t\)。上端可在 \(1,\ldots,\lceil t^{-1/2}\rceil\) 中用一维抽屉原理选择 \(k\)，使 \(\|k\theta_j\|\le C\sqrt t\)。最短向量必原始，补成整基并用 [K49](../physical-cone110/EXACT.md) 将其转成空间边 \(r_j\)，热时间为 \(u=t S_j/r_j\ge c_I r_j\)。另一旁观缝保留在两列，先让它有理。由 [K15](../physical-cone110/TILTED.md) 证明中的两次 W46，读数由有限个普通矩形值控制，时间和纵长只各增大一至五倍，平移分母不进常数。最短边至少 \(c_I r_j\)，四体积为 \(O_I(tX)\)。用逐轴二次界及二进层移得
\[
 |F_\theta(t;X)|\le C_I[X^2t^2 r_j^{-8}+1+|\log r_j|].
\]
对数项可吸收，因 \(r_j\le C_I\sqrt t\) 且 \(X\ge x_{\min}\)。两种选择取小并用原矩形角连续性，得到
\[
 \frac{|F_\theta(t;X)|}{X^2}\le C_I t^{-6}\mathcal R^{-8},
 \qquad
 |\{\mathcal R\le U\}|\le C_I t^2 U^4\quad(U\ge1).            \tag{B2}
\]
第二式只须在 \(U\lesssim t^{-1/2}\) 证明，此时每个角需有 \(1\le k\le U\) 使 \(\|k\theta_j\|\le C_I tU\)。单角并集测度 \(O_I(tU^2)\)，两坐标独立。故分二进档积分，得到 \( |F_h^{\,\wedge}(t;X)|\le C_I X^2 t^{-4}\)，包括 \(h=0\)。

还需要把 \(X\) 放回紧盒内的 \(x\)。沿 \(X\) 切开时 \(F_\theta(t;X)\) 是普通正谱的剩余。设 \(A_\theta(t)\) 为其长轴平方系数。由 [W62、W67](../../2026-12-14/physical-winding108/TILT.md)，对固定正紧段有 \(F_\theta-X^2A_\theta=O_I(t^{-5})\)，且在 \(X=x_{\min}\) 有
\[
        0\le\partial_X^2F_\theta-2A_\theta\le C_I t^{-4}.
\]
后二阶差随 \(X\) 非增，故对 \(X\ge x_{\min}\) 仍成立。前一估计用稍大紧段和余项的凸性控制 \(x_{\min}\) 处一阶导数为 \(O_I(t^{-5})\)。积分两次得 \(F_\theta/X^2-A_\theta=O_I(t^{-5})\) 在整条长轴上一致。与 (B2) 联用，\(F_\theta(t;X)/X^2-F_\theta(t;x)/x^2\) 的模至多
\(C_I t^{-6}\min(t,\mathcal R^{-8})\)。在 \(\mathcal R=t^{-1/8}\) 分割并分档，积分至多 \(C_I t^{-6}t^{5/2}\)。于是
\[
 \left|\frac{F_h^{\,\wedge}(t;X)}{X^2}
             -\frac{F_h^{\,\wedge}(t;x)}{x^2}\right|
                   \le C_I t^{-7/2} .                         \tag{B3}
\]
在本节只需 W62、W67 对固定实时间及所有有理缝的统一界，转回原矩形后再用角连续性。

## 二　复平移换轴保留旁观角

对 \(s\ge1,\ \gamma=(s+s^{-1})/2,\ \lambda=(s-s^{-1})/2\)，置
\[
 B_{s,h}(t,x)=\sum_{m_i>0,\ h_i=h}e^{-t(\gamma D_i+P_i/s)} .
\]
本节证明同时对全部 \(h\) 的估计
\[
 \boxed{\quad
 B_{s,h}(t,x)=\frac{s^2}{4}F_h^{\,\wedge}(t;x)
       +O_I\left(s^2t^{-4}(\sqrt t+s^{-2})\right).
 \quad}                                                     \tag{B4}
\]
上端不使用无严格初值。

先对固定有理 \(\theta\)，把 [K58](../physical-cone110/SHELL.md) 左边加上旁观时间缝 \(\theta\)。转动后该缝完全落在新的纵向空间列上，给
\[
 G^{(-i\lambda t/x,\theta)}(\gamma t;x,Y,Z)
          =P_{\theta}(\gamma x,t;-i\lambda x,0),               \tag{B5}
\]
这里右边按 K14 用实际纵向位移。实位移 \(b\) 时，令 \(r=\sqrt{u^2+b^2}\)，在热时间和纵向两行左乘
\[
              r^{-1}\begin{pmatrix}-b&u\\u&b\end{pmatrix}.
\]
此正交矩阵行列式为负，用 K49 及一行的坐标反射。新空间向量就是旧时间列 \((u,b,\theta (Y,Z))\) 的像，纵长为 \(r\)，新时间列由旧纯 \(x\) 产生，热时间 \(xu/r\)，实际纵移 \(xb/r\)。沿 \(b=-iv,\ |v|<u\) 连续延拓的证明与 K58 相同。右侧用 K18 的系数一、K54 的有理空间斜缝版及固定分母的二进投影，时间、空间在实小盒的两个单变量界由张量 Chebyshev 插值给联合全纯。此处复邻域允许依赖 \(\theta\)，只在获得实参数恒等式之后才取统一上端。

写 \(B_s^{[\theta]}(v,t)\) 为右侧倾斜空间的正纵频率和，时间参数 \(v\)，纵长 \(t\)，使用其真实纯纵频率。记 \(N_\theta(v;t)\) 为该空间的普通非零纵频热权。无缝的右端普通读数恰为 \(F_\theta(t;v)\)，沿 \(t\) 重读即可。我们先证
\[
 N_\theta(t;t)\le C_I t^{-4},\qquad
 B_s^{[\theta]}(t,t)\le C_I s^2t^{-4}.                         \tag{B6}
\]
第一式由 W46 及 \(F_\theta(t;jt)\) 在 \(1\le j\le5\) 的界得到。两条短边同阶时，普通矩形及其非零标记热权由二进层移、逐轴二次界及三角比较给 \(O_I(t^{-4})\)。固定实旁观时间缝至多再付两倍普通非零标记热权。证第二式，先看无倾斜的 \(B_s(t,t)\)。用 [A6 的证明](SHELL.md) 于时间 \(t/2\)、纵长 \(t\)。换轴差两项的普通值分别有 \(O_I((1+\gamma^2)t^{-4})\) 界，因为把四边同乘 \(\asymp1/t\) 后两根短边中只有一根可能伸到 \(O(\gamma)\)。非零纵频的纠正项由 \(O_I(t^{-4})\) 控制。配对因子中的 \(x/u-u/x=3/2\) 固定，同一二进求和给 \(B_s(t/2,t)\le C_I s^2t^{-4}\)。时间单调即得 \(B_s(t,t)\) 上端。现在用 (B5) 于 \(x=t\)，左边普通值、零频与逆向项以及正频绝对和均至多 \(C_I s^2t^{-4}\)。右侧无缝 \(F_\theta(t;\gamma t)\) 也有此界，逆向及普通非零项由第一式控制，遂得 (B6)。

对 \(x\in I\) 及 \(t<x\) 取 \(s'=\max(1,st/x)\)。因 \(x/s\ge t/s'\) 且 \(x\gamma(s)\ge t\gamma(s')\)，各倾斜根的 \(D\ge0\) 给
\[
 B_s^{[\theta]}(x,t)\le B_{s'}^{[\theta]}(t,t)
                         \le C_I(1+s^2t^2)t^{-4}.
\]
右侧逆向及减掉普通非零纵频的费用由 \(N_\theta(t;t)\) 控制。因此 (B5) 左侧与 \(F_\theta(t;\gamma x)\) 之差的模至多 \(C_I(1+s^2t^2)t^{-4}\)。这两项都在原矩形上对 \(\theta\) 连续，故界从有理角传至全角，不必断言扭转后的空间表自身对无理倾斜可读。

取两角 Fourier 系数，左侧除 \(B_{s,h}\) 外还有纵零频和逆向和。其和至多为 \(F_h^{\,\wedge}(\gamma t;x)\)，因为逆向的权逐项减小，正向普通项均非负。下端在 \(h\ne0\) 时为零；在 \(h=0\) 时，完整三维零频的剩余沿热时间 \(v\) 凸，时间一处的值和斜率在紧空间盒一致有界，故至少 \(-C_I(1+v)\)。于是这部分的绝对值至多 \(C_I[t^{-4}+1+(\gamma t)^2]\)，小时间用 (B2)，其余用普通界和非零标记热权。再用 (B3) 于 \(X=\gamma x\)，及 \(\gamma^2=s^2/4+O(1)\)，即得 (B4)。

## 三　普通表精确旁观标记的极限

取 \(M\to\infty\)，允许空间、聚点及 \(h\) 随之变化。提取 \(S\to(x,Y,Z)\)、\(k_h/M\to\kappa\)、每个固定整数整除 \(h\) 的事件最终稳定，以及 \(M^{-6}C_G(r/M)\to C_*(r)\)。以下公式中的 \(x,Y,Z\) 为极限。设 \(\mathcal D\) 为最终同时整除 \(h\) 两分量的正整数集合。令 \(\omega_{\rm prim}\) 为 [J2–J4](../../2026-12-14/physical-drift109/JOINT.md) 的原始质量平方测度，\(S_l\) 表示 \(a\mapsto l^2a\) 的推前，置
\[
       \Omega=\sum_{l\in\mathcal D}l^{-4}S_l\omega_{\rm prim}.
\]
由 J4，\(c b\le\Omega([0,b))\le\Omega([0,b])\le C b\) 对 \(b>0\) 成立。对每个 \(r>0\)，
\[
 M^{-4}F_h^{\,\wedge}(r/M;x)
 \ \longrightarrow\
 (2\pi)^2 x^2YZ
 \int 2\int_{\mathbb R}(e_p+1/r)e^{-r e_p}\,dp\,d\Omega(a),
 \qquad e_p=\sqrt{p^2+|\kappa|^2+a}.                            \tag{B7}
\]
证明为沿纵整数求和。先将能量限于 \(E\ge1\)。在 \(h=0\) 时，三维零标记的低端余项在 \(0<t\le1\) 有界，因为其二阶导数是二阶零原子及 \(E<1\) 的加权热和，均由时间一处的界控制，再于时间一固定值及一阶导数。非零标记的低能窗由短时热权统一控制。此截断只付 \(O_I(1)\)。

写 \(p=2\pi m/(Mx)\)。在有界 \(p\) 段，J3 的热版本给单个 \((m,h)\) 的热和除以 \(M^3\) 后的主项，等于 \((2\pi)^3 xYZ\) 乘上式被积函数对
\(\sum_{l\mid m,\ l\mid h}l^{-3}S_l\omega_{\rm prim}\) 的积分。误差在该段一致，否则选一个违反的 \(m\) 子列使 \(p\) 收敛及整除事件稳定，用 J3–J4 即矛盾。每个 \(l\) 的项绝对值乘 \(l^{-3}\) 后是 \(O_r(l^{-5})\)，由 J4 的线性质量界。先截有限 \(l\)，纵向 Riemann 和多出 \(x/(2\pi)\) 及整除密度 \(1/l\)，得 \(l^{-4}\)。最后 \(|p|\) 大的尾部用 K42 留半时间和 (B2) 的 \(O_I(M^4)\) 上端控制。由此得 (B7)。

## 四　薄层极限是乘积测度

再设 \(T/M\to\infty\)。对每个根令 \(u=P/T,\ v=TD/M^2\)。则在 \(u>0,\ q\ge0\) 局部弱收敛
\[
 \boxed{\quad
 \frac1{T^2 M^2}\sum_{m_i>0,\ h_i=h}
       \delta_{(P_i/T,\, Q_i/M^2)}
   \ \longrightarrow\
           2(2\pi)^2x^2YZ\,u\,du\,d\Omega(q).
 \quad}                                                      \tag{B8}
\]
归一化中只有两次 \(M\) 幂，因为两个旁观标记都精确固定。

先对 \((u,v)\) 作双 Laplace 变换。给定 \(A,B>0\)，取 \(r=\sqrt{2AB},\ t=r/M,\ s=rT/(AM)\)。则
\[
    t(\gamma D+P/s)=Au+\left(B+A M^2/(2T^2)\right)v .
\]
由 (B4) 及 (B7)，变换的极限为
\[
 (2\pi)^2x^2YZ\,\frac{r^2}{4A^2}
      \int 2\int_{\mathbb R}(e_p+1/r)e^{-r e_p}\,dp\,d\Omega(q),
 \qquad e_p=\sqrt{p^2+|\kappa|^2+q}.
\]
多出的 \(A M^2/(2T^2)\) 可用 \(B\pm\epsilon\) 两次单调夹逼消去，极限对 \(B>0\) 连续。令 \(z=|\kappa|^2+q\)。由 \(u=r(e_p+p)/(2A)\) 换元及 \(\int \partial_p(p e^{-r e_p})dp=0\)，
\[
 \begin{split}
 \int_0^\infty u\,e^{-Au-Bz/(2u)}\,du
    &=\frac{r^2}{4A^2}\int_{\mathbb R}
                  (e_p+p^2/e_p)e^{-r e_p}\,dp\\
    &=\frac{r^2}{4A^2}\int_{\mathbb R}
                  (e_p+1/r)e^{-r e_p}\,dp .
 \end{split}
\]
第一步去掉奇项。\(z=0\) 可由极限或直接积分处理。于是 \((u,v)\) 的极限是 \(2(2\pi)^2 x^2YZ\,u\,du\,d\Omega(q)\) 在 \(v=(|\kappa|^2+q)/(2u)\) 下的推前。乘固定正热因子后质量有界，半时间控制无穷端，变换唯一性由 \(e^{-u},e^{-v}\) 上多项式稠密性得到。回到 \(q\) 时
\[
          Q/M^2=2uv+(M/T)^2v^2-|k_h/M|^2.
\]
在 \(u\) 远离零且 \(Q/M^2\) 有界的窗中，\(v\) 一致有界，故得到 (B8)。

**独立归一核验。** 在[连续谱模型 (72)–(73)](../../2026-12-14/physical-cusp108/MODELS.md)中，\(C(t)=2\zeta(8)t^{-6}\)。按 [J7 的 Lebesgue 归一](../../2026-12-14/physical-drift109/JOINT.md)，\(\omega_{\rm prim}(dq)=dq/(384\pi)\)。故 (B8) 给出
\[
             \frac{\pi x^2 Y Z}{48}
               \sum_{l\in\mathcal D} l^{-6}\,u\,du\,dq .
\]
从模型原式直接算也相同。单个 \((m,h)\) 的密度是
\(\pi^2 xYZ\,\sigma_{-5}(m,h)(3E^2-P^2-|k_h|^2)dE/24\)。换 \(q=Q/M^2\)，有 \(dE=M^2dq/(2E)\)。在 \(u\) 离开零、\(q\) 有界的紧窗上，\(T/M\to\infty\) 时
\((3E^2-P^2-|k_h|^2)/(2E)=T(u+o(1))\)。纵向求和给 \(Tx/(2\pi)\,du\)，而 \(\sigma_{-5}\) 取平均后多出 \(1/l\)。除以 \(T^2M^2\) 即得上式。该模型缺少整数离散性，只校验幂次与常数。

## 五　从极限到统一开闭窗

在 \(T/M\to\infty\) 的序列上，用 (B8) 于 \(\alpha<u<\beta\)。由 \(\Omega([0,1))\ge c,\ \Omega([0,\delta])\le C\delta\)，取固定小 \(\delta>0\)，则 \(\delta<q<1\) 有一致正质量。闭窗上端同理，无需假定 \(\Omega\) 在正点无原子。

在 \(T/M\to L\in[1,\infty)\) 的序列上，直接用 [J3–J5](../../2026-12-14/physical-drift109/JOINT.md)。每个纵整数的 \(p=P/M\in[\alpha T/M,\beta T/M]\) 在紧段，\(w=\sqrt{p^2+|k_h/M|^2}\)。能量阈值 \(E/M=\sqrt{w^2+b}\) 对应 \(Q/M^2=b\)。在子列极限，开窗 \(Q/M^2<1\) 的质量至少 \(2c\sqrt{w^2+1}\)，闭内窗 \(Q/M^2\le\delta\) 的质量至多 \(2C\delta\sqrt{w^2+\delta}\)，用 J5 及 J4；这里省略共同的 \((2\pi)^3xYZ\)。取相同或更小的 \(\delta\)，相减得一致下端。各纵整数的上下端按 \(M^3\sqrt{w^2+1}\) 计，在此区间与 \(M^2T\) 同阶，系数只依赖 \(I,\alpha,\beta,H\)。对整数的一致性仍用挑出单个反例整数后取子列。纵整数共有 \(\asymp T\) 个，故得 (B1)。任意违反统一结论的 \(M\to\infty\) 序列都能再取上述两类之一，证明完成。

**使用边界。** 固定足够大的 \(M\) 后，(B1) 对每个 \(|k_h|\le HM\) 仍成立，纵向区间可预先任取固定正比例段。\(M_0\) 可依赖该段，故未得到宽度随 \(T\) 收缩的纵向局部结论。把 \(h\) 在 \(|k_h|\le M\) 上相加，得带真实三维动量扣除的 \(\asymp T^2M^4\) 计数。若进一步限制在原物理层，仍须先固定 \(S,h,T,M\)，给 \(Q\) 的两端留严格余量，再按 K62 取足够大层号。
