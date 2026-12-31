# 热压衰减率由二次体积项给出

本页只需普通表，仍假设 [PLATEAU (66)](../physical-scale88/PLATEAU.md)。取 \(k\) 为普通平台重数，\(m\) 为首个非平台极限。设 \(e_P(t)\) 为共同体积减法后的无限空间对数配分除空间体积，定义
\[
              \alpha_j=\inf\operatorname{supp}D_j,
       \qquad \inf\varnothing=+\infty
\]
（分布由 [VOLUME (42)](VOLUME.md) 定义）。则
\[
 \boxed{\qquad
       \gamma=\lim_{t\to\infty}-\frac{\log e_P(t)}t
                 =\frac{\alpha_{2r}}{2r}\quad(r=1,2,\ldots),
       \qquad \gamma\in[m/2,m].\qquad}                          \tag{45}
\]
任意 \(j\ge1\) 有 \(\alpha_j\ge j\gamma\)；若 \(m<2\gamma\)，则 \(\alpha_1=m\)。若 \(m=\infty\)，全部非恒定系数均为空，按无穷指数解释。没有把 \(\gamma\) 认作可见粒子质量。

## 一　先用下极限

第 85 轮 [FROZEN (B1)](../../2026-12-12/physical-thermal85/FROZEN.md) 已有
\(m/2\le\liminf\le\limsup\le m\)。若 \(m<\infty\)，暂记下极限为 \(\gamma>0\)。对任意 \(U<j\gamma\)，取 \(\epsilon>0\) 使 \(U<j(\gamma-\epsilon)\)。在体积 \(V=R^3\) 的立方体，取 \(t=\log V/(\gamma-\epsilon)\)，则 \(Ve_P(t)=o(1)\)。该稿 (B5) 给出时长 \(t\) 的整迹有界，所以 \(U\) 以下的根数为 \(O(V^{U/(\gamma-\epsilon)})\)。配任意光滑测试，(42) 的 \(j\) 次及以后都只能为零，得 \(\alpha_j\ge j\gamma\)。以后若 \(D_j\) 在 \(j\gamma\) 附近非零，在开区间 \((-\infty,(j+1)\gamma)\) 它就是正测度，因高次均已消失，对非负测试除以 \(V^j\) 取极限即可。若 \(m<2\gamma\)，用首个非平台极限及 (44)，首项起点只能为 \(m\)。

## 二　取偶数阶体积差分

固定偶数 \(n\ge2\)。令 \(R=e^{\delta t},\ V=R^3\)，其中 \(0<\delta<\gamma/24\) 足够小。对一批长方体令
\[
 L(t)=\sum_{q=0}^n(-1)^{n-q}{n\choose q}
                     \widehat\mu(t;(q+1)R,R,R) .
\]
交换时间与第一空间轴。以 \((t,R,R)\) 为空间，写
\(s_i=R[B(t,R,R)-E_i(t,R,R)]\)。这里
\[
      0\le s_1-Ve_P(t)\le C e^{-cR}
\]
由 [FROZEN (B4)](../../2026-12-12/physical-thermal85/FROZEN.md) 成立。各固定 \(q\) 在原方向去掉真空指数因子产生的误差为 \(O(e^{-c'R})\)，因为空间三轴成固定比例，(61) 控制 \(B\)，且原迹有界。后者也可直接由换轴后的 \(s_1=o(1)\) 和 [WIDE (T139)](../physical-twist88/WIDE.md) 得到。该式还给 \(i>k\) 时 \(E_i\ge\eta>0\)，短一段的迹有界，故该尾在时长 \(R\) 一致指数小。

在 \(q=0\)，由原平台 \(k\) 根及 \(B\ge0\) 有
\[
     \sum_{i=1}^k e^{s_i}\ge k-O(e^{-c'R}),
     \qquad
     \max_{i\le k}|s_i|\le C_k s_1+O(e^{-c'R}).
\]
从而
\[
 \begin{aligned}
    L(t)&=\sum_{i=1}^k e^{s_i}(e^{s_i}-1)^n+O(e^{-c'R}),\\
 e_P(t)^n-O(e^{-c''R})&\le L(t)/V^n
                     \le C_n e_P(t)^n+O(e^{-c''R}) .             \tag{46}
 \end{aligned}
\]
关键是偶次时没有低根之间的抵消。

## 三　同一读数由固定的分布给出

取光滑截断 \(0\le\zeta\le1\)，在 \([0,U]\) 为一，支撑在 \((-1,U+1)\)，\(U>4(n+2)\gamma\)。舍去 \(E>U\) 的误差至多 \(e^{-tU/2}\) 乘以较短时长 \(t/2\) 的有界热迹。此处在每个 \(q\) 仍可用前段的换轴，因 \(Ve_P(t/2)=o(1)\)。把 \(f_t=\zeta(E)e^{-tE}\) 配入 (42)。其固定阶导数至多 \(C_j(1+t)^j e^t\)，选充分大的固定余量幂 \(N\) 即可。对 \(j>n\)，支撑下端给
\[
 V^{j-n}|\langle D_j,f_t\rangle|
 \ \le\ C_\epsilon (1+t)^{d_\epsilon}
          \exp\{[3\delta(j-n)-j\gamma+\epsilon]t\}.
\]
只需有限项。差分消掉 \(n\) 次以下全部项，得
\[
      \frac{L(t)}{V^n}= n!\langle D_n,f_t\rangle+
                            O(e^{-(n+1/2)\gamma t}).              \tag{47}
\]
若 \(\alpha_n>n\gamma\)，右侧在全列上有更快的指数，和 (46) 及下极限的定义矛盾。故 \(\alpha_n=n\gamma\)。已证 \(D_n\) 在此点附近为正测度，任意小右邻域连同起点均有正质量，较远部分由支撑付更大的指数。因此 (47) 给 \(L/V^n\) 的负对数除以 \(t\) 趋于 \(n\gamma\)。再用 (46) 即为 (45)。这个推导不要求有热压渐近级数。

## 四　能窗的精确幂

当 \(m<\infty\) 时，对任意偶数 \(n\ge2\) 和
\(n\gamma<U<(n+1)\gamma\)，第 \(k\) 根以后的累计数在全部固定紧比例长方体上为
\[
                             \Theta_U(V^n).                      \tag{48}
\]
上端用在窗上为一、支撑在 \((-\infty,(n+1)\gamma)\) 的非负光滑测试；下端用 \(n\gamma\) 邻域的正测度。在 \((m,2\gamma)\) 若非空，幂为一。若 \(k=1\)，Newton 递推直接给 \(D_j=D_1^{*j}/j!\)，此时 \(\gamma=m\)。在任一 \(jm<E_0<E_1<(j+1)m\) 上，\(D_1^{*j}\) 的全部能量都来自各自 \(<2m\) 的因子。\(D_1\) 在 \((m,2m)\) 由 (44) 及高项消失可知是每个开区间都带正质量的正测度。故这里取任一非空开子窗也有精确幂 \(V^j\)。单重时此结论使 (26) 里的对数损失和每粒子只计一维的损失均消失。
