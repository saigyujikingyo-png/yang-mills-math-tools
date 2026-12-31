# 任意固定阶的剪切和时间混合导数

2026-12-31，独立核查稿。沿用 [#316 Mirror](../physical-shearroot316/Mirror.md)、
[End](../physical-shearroot316/End.md)、
[Mixed](../physical-shearroot316/Mixed.md)
的同史条件、共减法、M6 和 E3。本稿以 Mirror 的有限格比较及其原格取限为输入。紧截面是普通单位截面，
\(h=h_n,\ H=2+h,\ 0\le a=\max_i\lambda_i\le C\)，
\(A=(1,b),\ C=(b,1),\ F(b,t)=Z(A,t(C-A))\)。每个固定导数阶数可有自己的起始物理层。

**结论。** 任给非负整数 \(i,j\) 及 \(\delta,\epsilon>0\)，在充分晚层，对全部整数 \(N\ge5\) 有
\[
  \left|\partial_b^i\partial_t^j(F-h)(0,N)\right|
       \le C_{i,j,\delta,\epsilon}
                  H^\delta e^{(a+\epsilon)N}.                    \tag{R1}
\]
\(\delta,\epsilon\) 彼此独立。故在任何预先固定的 \(\log H\le C_*N\) 范围，指数的任意小余量可吸收 \(H^\delta\)。无需紧截面的标记隙，亦无需对 \(q\) 个旋转的极点作相消。对一般层，R1 本身没有把 \(H\) 完全除掉。

## 1　任意固定实导数的粗上界

用 [#310 Pressure L1–4](../physical-longangle310/Pressure.md)、
[Axis A3–5](../physical-longangle310/Axis.md)、
[Shear L11](../physical-longangle310/Shear.md)
和 [#312 Tilt (5)](../physical-angleshift312/Tilt.md)。写
\[
 F(b,t)-h=\sum_{l\in\mathbb Z} B_l^\circ(U,V)e^{-\pi i l/t},
 \qquad U=1+b,\quad V=2t(1-b).
\]
这里 \(B_l^\circ\) 是斜切口的热振幅，仅在零标记扣平台。对固定 \(R\ge1\)，充分晚层有
\[
 \max_{m+n\le R}|\partial_b^m\partial_t^n(F-h)(b,t)|
                 \le C_R e^{C_R t}
 \quad (t\ge 7/2,\ |b|\le b_0).                               \tag{R2}
\]
\(b_0\) 先固定为充分小的常数。只用 \(U\) 有固定正下端、\(V\ge1\) 的情形。

为核 L11 的反向使用，令 \(S\ge1\) 是斜空间长边，\(q=\lceil S/\tau\rceil\)，\(s_0=S/q\)。对固定足够小的 \(\tau>0\)，L2 给
\[
 D^{-v/q}(s_0(1+v),S)
   =Z^{\phi(v)}(s_0/2,S(1+v)),\qquad
 \phi(v)=\frac{1}{2q(1+v)}-\frac1q .
\]
在 \(0\le v\le 1/4\) 两边先减 \(h\)，再乘
\(e^{-s_0(1+v)A_D(S)}\)，其中 \(A_D\) 是斜截面的首指数。
左边非零标记根的系数为
\(e^{-s_0(1+v)w_r},\ w_r=A_D(S)-\mu_r^D(S)\ge0\)。
左边零标记扣平台的余项可用总迹扣平台减非零和。A4 的割线、半时非零和及 L1 给其上确界加总变差至多 \(e^{C_\tau S}\)。
右边普通总迹扣平台由 A3 及沿长轴的割线控制。普通每个非零标记的振幅随 \(S(1+v)\) 变化，L4 加 Cauchy 后，上确界及变差的总和亦至多 \(e^{C_\tau S}\)。也可用 A3、半时与 SECOND (9) 的实支估计。实缝相位不计入这些振幅的变差。

乘 \((1-4v)e^{2\pi i l v/q}\) 积分取实部，\(l\ne0\)。左边其余非零标记各根非负，因截断后线性权乘非增指数延零为非增凸函数，余弦变换非负。同标记一根至少贡献 \(e^{-9s_0w_r/8}/16\)。左边零标记余项及右边全部项的模合计至多
\(e^{C_\tau S}(q/|l|)^{1/2}\)。确实右边标记 \(m\) 若 \(|m|<|l|\)，总相位的一阶导单调且模至少 \(|l|/(2q)\)；若 \(|m|\ge |l|\)，二阶导模至少 \(64|l|/(125q)\)。只用一、二阶振荡积分界与平凡上端取小。于是
\[
 \log(2+|l|)\le C_\tau S+\tfrac94\tau w_r
          \le C'_\tau S+3\tau(d_r^D)_+ .
\]
后式用 L1。此处斜口是左边，右边的普通短时是 \(s_0/2\)。起始层须容纳这个短时和所需的固定外扩及半时。\(S\) 有界时 L4 的固定紧段版或 SECOND (9) 同样适用。

取 \(P=2R+4\)，先取固定 \(\tau\) 使 \(9P\tau/4<\inf U/2\)，下确界对略宽实矩形取。每个非零标记乘 \((1+|l|)^P\) 后，用 A4 的剩余正热时非零和及 \(A_D(S)\le C S\)，得到
\[
 |B_l^\circ(U,V)|\le e^{C_R t}(1+|l|)^{-P}.
\]
零标记由 A4 的总迹扣平台和非零和控制。另一方面，由 #312 (5) 在 \((U,V/t)\) 的固定略小复盘上，每个振幅任一实单位方向的 \(2R\) 阶导数都至多 \(C_R e^{C_R t}\)，这里坐标中的 \(t\) 是局部基点的尺度。用 \(2R\) 个等距点 Taylor 插值，步长 \(c_R(1+|l|)^{-P/(2R)}\)，得到至多 \(R\) 阶的各方向导数至多
\(C_R e^{C_R t}(1+|l|)^{-P/2}\)。极化后取混合导数，代入 \(U,V\) 只付有界链式因子。实相位至多补 \(R\) 次标记幂，余下 \((1+|l|)^{-2}\) 可和，证 R2。未沿复 \(t\) 对角因子求和。R2 的指数常数可以随 \(R\) 增长。

## 2　同时控制分母和扣平台后的分子

令 \(f(r)=r^2(1-r)\)，\(s=5,6,7\)，\(|w|\le1/4\)。对系数采用 M10 的二项展开。记
\[
 T_{s,m}(b,w)=\sum_{\nu=0}^m(-1)^\nu {m\choose\nu}
                   (F-h)(b,s+2m+\nu-w).
\]
使用 \(T_{0,m}(b,0)\) 时总有 \(m\ge2\)。在小 \(\zeta\) 盘定义
\[
 D=\exp\Big(-\sum_{m\ge2}T_{0,m}(b,0)\zeta^m/m\Big),\qquad
 C_s=D\sum_{m\ge0}\zeta^m T_{s,m}=B_s-hD.                     \tag{R3}
\]
\(D\) 不依赖 \(w\)。二项式在 \(m\ge1\) 消掉平台。R2 和级数乘积表明，对 \(P=D,C_s\) 的第 \(m\) 个系数 \(p_m\)，在固定实矩形上
\[
   \|p_m\|_{C^{i+j+1}}\le A^{m+1},                             \tag{R4}
\]
其中 \(A\) 可依赖目标阶数，与 \(H\) 无关。没有把 \(B_s\) 本身的纯 \(b\) 导数按此上控。

暂取任意 \(0<\eta\le b_0\)，记
\[
 K(\eta)=1+\sup_{b\in\mathbb Q,\ |b|\le\eta}
                                \sum_l |f(r_l(b))|^2.
\]
在有理 \(|b|\le\eta\) 用 E3、M7、E5 的二差恒等式得到
\(\sum|r_l|^2\le C H,\ |r_l|\le C,\ K(\eta)\le C(1+\eta h)\)。
对有理 \(w\)，M6 给 \(D=\prod E_2(\zeta f_l)\)，其中 \(E_2(x)=(1-x)e^x,\ f_l=f(r_l)\)。
对 \(C_s\) 先留两项再求尾，
\[
 C_s=D(T_{s,0}+\zeta T_{s,1})+
  \zeta^2\sum_l r_l^s\gamma_l(w) f_l^2 e^{\zeta f_l}
                       \prod_{k\ne l} E_2(\zeta f_k).
\]
前两项的系数由 R2 以共同常数上控。尾和只用
\(\sup_l |r_l|^{s-w}\le C\) 和 \(\sum|f_l|^2\le K(\eta)\)，
完全省掉了 \(\sum|r_l|^{s-w}\) 的平台损失。在任意预定半径 \(L\ge1\) 上，用
\(\log|E_2(x)|\le C|x|^2\)
得 \(|D|+|C_s|\le e^{C_L K(\eta)}\)。用 Cauchy 后由实系数连续性扩到整个窄矩形，得
\[
       |p_m(b,w)|\le e^{C_L K(\eta)} L^{-m},
       \quad |b|\le\eta,\quad |w|\le1/4.                       \tag{R5}
\]

对 \(0\le u\le i,\ 0\le v\le j\)，在 \((0,w)\)，\(|w|\le1/8\) 取 \(u\) 次和 \(v\) 次前差，步长分别 \(c\eta e^{-Bm}, c e^{-Bm}\)。\(c>0\) 小到全部取值点在 R5 内。差商是 \(\partial_b^u\partial_w^v p_m\) 在 \(u+v\) 个独立小区间上的平移平均。由 R4 的下一阶导控制平均与中心之差，故
\[
 |\partial_b^u\partial_w^v p_m(0,w)|
 \le e^{C_L K(\eta)}\eta^{-u} e^{(u+v)Bm}L^{-m}+C A^{m+1}e^{-Bm}.
\]
零阶只用第一项。给定 \(L_1\ge1\)，先取 \(e^B>2A L_1\)，再取 \(L>2L_1e^{(i+j)B}\)，与 R4 取小即得
\[
 |\partial_b^u\partial_w^v p_m(0,w)|
 \le\min\{A^{m+1},e^{C_{L_1} K(\eta)}\eta^{-u} L_1^{-m}\}.                  \tag{R6}
\]
给 \(R_0\ge1\) 和任意 \(0<\theta<1\)，再取 \(L_1\) 使 \(R_0 A^{1-\theta}L_1^{-\theta}<1/2\)。用两界的 \(1-\theta,\theta\) 次幂之积并求和，得整函数
\[
 P_{uv}(w,\zeta)=
   \sum_{m\ge0}\partial_b^u\partial_w^v p_m(0,w)\zeta^m,
 \qquad \sup_{|w|\le1/8,\ |\zeta|\le R_0}|P_{uv}|\le e^{C_{R_0,\theta} K(\eta)}\eta^{-u\theta}.
                                                               \tag{R7}
\]
这里只把零点处的有限阶导数延拓到任意 \(\zeta\)。不需要 \(b\ne0\) 时同一个大盘上的全纯族，更不需逐根取导。

## 3　换元后的分母在整个内盘不为零

式 M12 的代换为 \(\zeta=z^3/(z-1)\)，
\((c_0,c_1,c_2)=(1,z,-z^2/(z-1))\)。有恒等式
\[
   1-\zeta f(r)=(1-zr)\sum_{\nu=0}^2 c_\nu r^\nu.
\]
小 \(z\) 上由 M6 及连续性，在取导前有
\[
 \sum_{N\ge5}(F-h)(b,N-w)z^{N-5}
       =\frac{\sum_{\nu=0}^2 c_\nu C_{5+\nu}(b,w,\zeta)}{D(b,\zeta)} .
                                                               \tag{R8}
\]
扣平台后的精确等式利用 \(\sum c_\nu=1/(1-z)\)，即上面的恒等式取 \(r=1\)。小圆处按 R2、R4 作实导数合法。


在普通点 \(b=0\) 每份 \(r=e^\lambda\in(0,e^a]\)。本滤子的额外零点可直接定位。写
\[
 1-\zeta f(r)=\frac{(1-rz)Q_r(z)}{1-z},
 \qquad Q_r(z)=1-(1-r)z-r(1-r)z^2.                              \tag{R9}
\]
若 \(0<r\le1\)，则在 \(|z|\le1\) 有
\(|Q_r(z)-1|\le(1-r)(1+r)=1-r^2<1\)。若 \(r>1\)，
\(Q_r=1+(r-1)z+r(r-1)z^2\) 的判别式为 \(-(r-1)(3r+1)<0\)，两个根的模均为 \(1/\sqrt{r(r-1)}>1/r\)。因此 \(1-\zeta f(r)\) 在 \(|z|<e^{-a}\) 上永不为零。

取 \(\kappa=e^{-\epsilon}<1\)，\(|z|\le\kappa e^{-a}\)，则 \(|rz|\le\kappa\)。当 \(r\le1\) 时 \(|Q_r|\ge1-\kappa\)；当 \(r>1\) 时由两只归一线性因子 \(|Q_r|\ge(1-\kappa)^2\)。于是
\[
 |1-\zeta f(r)|\ge(1-\kappa)^3/2.
\]
在此闭盘 \(|\zeta|\le R_0=(1-\kappa)^{-1}\)，\(|c_\nu|\le C_\epsilon\)。由 E5 在零斜率给出的统一平方和，\(|\zeta f(r_l)|>1/2\) 的项数一致有限，且每项的指数因子模有统一正下端。余项用 \(\log|E_2(x)|\ge-C|x|^2\) 于 \(|x|\le1/2\) 和 E5，得到
\[
     \inf_{|z|\le e^{-a-\epsilon}}|D(0,\zeta(z))|\ge c_\epsilon>0.
                                                               \tag{R10}
\]
这一步只用原点的正谱。无需再选避开根模的圆。

## 4　高阶商公式

记
\[
 G_{uv}(w,z)=\sum_{N\ge5}(-1)^v\partial_b^u\partial_t^v
                         (F-h)(0,N-w)z^{N-5}.
\]
由 R8 在小圆处的实导数，
\[
 D_{00}(w,\zeta)G_{uv}(w,z)
   =\sum_{\nu=0}^2 c_\nu (C_{5+\nu})_{uv}(w,\zeta)
       -\sum_{l=1}^u {u\choose l}D_{l0}(w,\zeta)G_{u-l,v}(w,z).
                                                               \tag{R11}
\]
下标为 R7 的实导数，\(0\le u\le i,0\le v\le j\)。只对 \(b\) 求 Leibniz 和，因 \(D\) 不依赖 \(w\)。无需 \(D_b=0\)。

R7、R10 和 R11 按 \(u\) 从零到 \(i\) 归纳给出 \(G_{uv}\) 在 \(|z|<e^{-a}\) 的全纯延拓，且
\[
        \sup_{|z|\le e^{-a-\epsilon}}|G_{uv}(w,z)|
               \le e^{C_{i,j,\theta,\epsilon} K(\eta)}\eta^{-u\theta}.
\]
归纳时每个乘积里两项的导数阶数相加仍为 \(u\)，所以 \(\eta\) 的幂直接相加。对第 \(N-5\) 个系数作 Cauchy，令 \(w=0\)，有
\[
 |\partial_b^i\partial_t^j(F-h)(0,N)|
 \le \eta^{-i\theta}
       \exp\left((a+\epsilon)N+C_{i,j,\theta,\epsilon}K(\eta)\right).
                                                               \tag{R12}
\]
取 \(\eta=c_0/H\)，此时 \(K(\eta)\le C\)，再取 \(i\theta\le\delta\) 即得 R1。所有大半径均先于层号固定。对 \(t=N-w, |w|\le1/8\) 的同式也已得到。若将 R5 改在 \(|w|\le3/4\) 上做，差商中心可取 \(|w|\le1/2\)，因为 \(5-3/4>7/2\)。故能覆盖所有充分大实 \(t\)。

对 \(i=0\) 可直接去掉 \(H\)。普通式为 \(F(0,t)=\sum e^{t\lambda_l-2\pi i k_l^{\rm short}t}\)。非零标记用 #310 A1 的紧段版及半时吸收 \(|\lambda_l|^j\)，余时付 \(e^{at}\)。无缝普通总迹 \(Z(t,1)-h\) 的一时值和割线有界，二阶及以上各固定阶由一时附近的 \(\lambda_l^2\) 权和半时吸收上端得 \(C_j e^{at}\)。前两阶积分后至多再有二次多项式。整时且 \(j=0\) 的所有奇数 \(i\) 项由反射恒为零。

## 5　无平台结论所需的小倾角控制

R12 的额外损失只来自小区间宽度和该段内的滤子平方和。任给 \(0<B<\infty\)，若 \(K(e^{-BN})=o(N)\)或在某固定正宽度上 \(K\) 一致有界，则可在这批时间上得到 \(C_\epsilon e^{(a+\epsilon)N}\) 的无平台结论。确实 R12 先用 \(\epsilon/3\)，再选 \(i B\theta<\epsilon/3\)，最后取足够大时间。临界量可用依赖固定参数的足够小正倍数 \(cN\) 代替 \(o(N)\)。

还可只要求任一固定偶数 \(p\ge2\) 的
\[
 K_p(\eta)=1+\sup_{|b|\le\eta,\ b\in\mathbb Q}\sum_l |f(r_l(b))|^p
\]
有相同上端。保持 \(f(r)=r^2(1-r)\) 和换元不动，行列式改为 \(\prod E_p(\zeta f_l)\)，其中 \(E_p(x)=(1-x)\exp(\sum_{d=1}^{p-1}x^d/d)\)，其对数级数从 \(m=p\) 开始，分子最初保留 \(0\le m<p\) 的有限和。余项带 \(\zeta^p f_l^p\)，删去线性因子后保留的指数因子在固定盘一致有界。R4–12 均适用，因 \(b=0\) 时 \(\sum|f_l|^p\le C_p\)。另由
\[
 \sum|f_l|^p=\Re\sum f_l^p+2\sum(\Im f_l^{p/2})^2
       \le C_p+C_p\sum |r_l|^{2p-2}(\Im r_l)^2
\]
可改用 Mixed 中的 \(I_p\)。首项由 R2 的有限二项相消控制，第二项用 \(f^{p/2}=r^p(1-r)^{p/2}\) 和 M7。

因此若有固定 \(i,j\ge0,\epsilon>0\) 对应的无平台上端失效，则沿反例子列对每个预定 \(B>0\) 及上述 \(p\)，任意充分晚的反例都存在某个有理
\(0<|b|\le e^{-BN}\)
使 \(\sum|f_l|^p\ge c_{B,p,i,j,\epsilon}N\)。又必有 \(\log H/N\to\infty\)。[有限谱对照](Boundary.md) 说明，单用现有的标量比较，即使所有有变化的深根都携带原点的非零紧标记，仍不足以排除这种情形。

## 6　复算

在本目录运行 `python3 -IB roughcheck.py`。用有理数核了 4,836 组 R9–10 的复圆下端，660 组 R2 的 Taylor 插值和 219 组 R6 的前差公式。另以四份根和形式幂级数核对 3,402 个 R8、R11 的系数，覆盖 \(b\) 零至八阶、\(w\) 零至六阶、\(z\) 零至十七阶，含根碰撞、非零 \(D_b\) 和大平台。形式振幅可独立取给定 \(w\) 导数，因为恒等式对振幅线性。有限核对不验证无穷谱、同史前件或原格取限。
