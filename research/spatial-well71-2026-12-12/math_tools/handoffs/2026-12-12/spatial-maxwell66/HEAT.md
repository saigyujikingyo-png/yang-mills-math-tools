# 原 Wilson 热碰撞熵的对数改进

固定紧连通矩阵群及其忠实酉表示，采用[第62轮](../variance62/README.md)的谱归一。令 \(h=\log(2+\beta)\)，取
\[
             m_*=\max\{2^j: 2^j\le c_G\sqrt{\beta/h}\}.
\]
常数 \(c_G>0\) 足够小。若三个空间周期 \(L_i\ge2m_*\)，体积 \(V=\prod L_i\)，则对充分大的 \(\beta\) 和任意 \(t\ge m_*\) 有
\[
 \boxed{\quad
    0\le S(t)=\log\operatorname{Tr}T^t\le S_2(t)
          \le C_G V\beta^{-3/2} h^{5/2},\qquad
    S_2(t)=2S(t)-S(2t).
       \quad}                                                       \tag{45}
\]
\(t\) 用格步计，\(T\) 除以真空首值，保留 Gauss 投影及全部中心扇区。低于 \(m_*\) 的区间可逐尺度取 \(C_G V h/t^3\)，\(t\ge4\)。纯谱上端也适用于实数幂。

相较于 [BOOTSTRAP (94)](../variance62/BOOTSTRAP.md) 中的 \(h^{23/2}\)，改进在于 (11) 只留下两个顶点，(35) 只对其平方和付期望，(42) 在同一原背景用尺度平方和控制选规路径。(45) 的高模积分沿用第62轮。以下逐项写出所需的替换，以免对超出原声明区间的估计直接套用。

## 1　辅助四维环面的尺度核查

四个偶周期在 \([m,2m]\) 内，\(m\) 为足够大的二次幂，\(m\le m_*\)。此节 \(N\) 表示四维点数，\(\ell=\log(2m)\)，\(\tau=\beta^{-1/2}\)。需要
\[
 \log Z^{\rm raw}_\beta =
 N\left(3a_G-\tfrac{3d}2\log\beta-d I_\infty+
                   c_G^{(1)}/\beta\right)+O_G(h).                   \tag{46}
\]
使用[WICK](../variance62/WICK.md)的 \(a_G,I_\infty,c_G^{(1)}\)。本页的实维数 \(d\) 对应该文的 \(g\)。

* [TRANSPORT](TRANSPORT.md) 和 [SHELLS](SHELLS.md) 代替 [RESOLVENT (53)–(62)](../variance62/RESOLVENT.md) 和 [MULTISCALE (63)–(68)](../variance62/MULTISCALE.md)。在概率至少 \(1/2\) 的集合上进入有限图内部，\(\|y\|_4\le\delta_a/2,\ m\max_i|b_i|\le d_a/2\)。全程 \(m^2/\beta\le c_G^2/h\)，不需要预先知道任何较短周期的热熵。
* [FOURIER (8)–(16)](../variance62/FOURIER.md) 只涉及格形状、固定图、扭转和低模半径。[GAUGE (19)–(22)](../variance62/GAUGE.md) 的上端只需这份内部覆盖和归一化微分可逆性，下端只需平凡图的小球单射。后者取极小低模体积，\(m\le\sqrt\beta\) 仍成立。[VOLUME (23)–(30)](../variance62/VOLUME.md) 低模和实际磁 Hessian 的费用 \(O_G(N/(\beta m^2))\) 一致有界。
* [STEIN (32)–(36)](../variance62/STEIN.md) 的凸性只需 \(C_a(\delta_a+\delta_a^2+m^2/\beta)\le1/2\)。不使用其较粗的 (31) 或 (39) 余项。在 [MOMENTS (70)](../variance62/MOMENTS.md) 把边界尾上端换成
\[
        \mu_s\{\|Z\|_4>\delta_a/(2\tau)\}
                  \le C_a N\exp[-c_a/(\tau^2m^2)] .                 \tag{47}
\]
确实 (35) 的方差证明只使用一致 Hessian 下端及凸域。将 \(\mu_s\) 再乘 \(e^{t f}\) 后归一，对任意实线性 \(f(\xi)=u\cdot\xi\) 仍满足同一方差界，因为势的 Hessian 不变。对 \(t\) 积分两次得到
\(\log E_s e^{t(f-E_sf)}\le t^2\|u\|^2\)。
未加倾斜时每个高模坐标均值由扭转平移不变性为零。\(Z=R\xi\) 每个坐标的系数二范数一致有界，见该文 (71) 前的对角估计。若四次范数过界，至少一个坐标大于 \(c_a/(\tau m)\)。并集即为 (47)。故通过先缩小 \(c_G\)，可使边界尾小于任意**预定**的 \(\beta^{-A}\)。这里只需在固定有限个分部积分前选一次 \(A\)，球内各被积项和导数的固定多项式界与原证明相同。所有固定阶矩及最大值 \(O_{a,p}(\ell)\) 的界均保持。
* [MOMENTS (71)–(76)](../variance62/MOMENTS.md) 依靠上述方差、逐点矩和核衰减，[TAYLOR (77)–(81)](../variance62/TAYLOR.md) 与 [PARITY (82)–(87)](../variance62/PARITY.md) 据此作奇次抵消。[SHAPE (88)–(89)](../variance62/SHAPE.md) 对背景的一次变分是与 \(\beta\) 无关的 Fourier 比较。把 (90) 的最后一项按本尺度保留为
\[
           C_a\left(\frac{N\ell^2}{m^2\beta}
               +\frac{N\ell^3}{\beta^2}+\beta^{-2}\right)
                         \le C'_a h.                                \tag{48}
\]
这里两项均允许达到 \(O(h)\)，分别由 \(m^2 h^2/\beta\) 和 \(m^4 h^3/\beta^2\) 控制。不能要求它们都为固定常数。共同的 \(N c_G^{(1)}/\beta\) 仍保留。
* 由 [WICK (42)–(45)](../variance62/WICK.md) 的行列式和有限图求和，额外对数至多 \(O_G(h)\)。由此得到 (46)。在上述引用中，不依赖旧的 \(m/4\) 热圆输入，也没有交换固定格和无限体积的极限。

## 2　热周期相消

分别取 \((m,2m,2m,2m)\) 和 \((2m,2m,2m,2m)\)，在同一裸参数的两倍前者对数减后者中，(46) 整个共同主项相消。故
\[
                   S_2(m;2m,2m,2m)\le C_G h .
\]
取 \(m=m_*\)。沿一条空间轴从 \(2m\) 延至 \(X\ge2m\) 时，用[原换轴恒等式](../variance62/PRESSURE.md) (49)。在另外两轴长度保持不变时，以被改轴作转移时间，另一个周期为 \(m,2m\) 时的 \(2m\) 步热概率分别记 \(z,w\)。精确比为
\[
  e^{-S_2(m;X)}
    =\frac{\sum_i w_i^{X/(2m)}}{(\sum_i z_i^{X/(2m)})^2}
                        e^{-X S_2(m;2m)/(2m)} .
\]
更有用的写法把 \(w_i\) 换成 \(m\) 步概率 \(\tilde w_i\)，于是分子乘右端最后的指数恰为 \(\sum_i\tilde w_i^{X/m}\)。分母至多一，Jensen 给
\[
       S_2(m;X)\le (X/m-1)S_2(m;2m).
\]
上式对另外两轴任何已给的周期都成立。用三次，再用正谱保证 \(S_2(t)\) 单调不增，得 (45)。同样代入 (30)，若 \(N\ge2w,\ w\ge m_*\)，完整空间片的互信息 \(I_N(w)\) 也至多 \(2C_G V\beta^{-3/2}h^{5/2}\)。

## 3　缺口

对固定物理盒 \(R\)，沿给定的 \(\beta\asymp_G\log(1/a_{\rm lat})\)，上端仍有
\[
 C_G(R/a_{\rm lat})^3[\log(1/a_{\rm lat})]^{-3/2}
                         [\log\log(1/a_{\rm lat})]^{5/2}.
\]
即使固定 \(R\) 也不能以此界控制细化后的总量。故这项改进还未支付[三圆条件](../relative-pressure61/README.md)或[空间扩盒的纯度起点](../spatial-record64/UNIFORM.md)。
