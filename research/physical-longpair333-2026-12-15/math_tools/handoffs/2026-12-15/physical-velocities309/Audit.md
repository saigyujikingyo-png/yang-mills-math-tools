# V1–36 的独立核查

2026-12-30。以下均沿 [Speed361](Velocity.md) 的记号。复核使用 [#307](../physical-axialband307/README.md) 与 [#308](../physical-rootmarks308/MarksMain.md) 所列同史前件。新推论另见[主稿](Signal.md)。这里没有重新证明上游物理输入。

## 1　有限截断、余类与锐常数

在 [V1–6a](Strip.md) 中，令 \(\Gamma=\gamma H\)，\(\tau=\Pr(|P|\ge H)\)，所用概率先条件化到 \(k\equiv r\pmod Q\)。条件化前该余类质量为 \(1/Q+O(e^{-\sigma T})\)。只有 \(Q\mid p,\ p>Q\) 时，\(1/p+j/Q\) 才自动是分母至多 \(p\) 的非平凡节点。V4 的选择保证这两点。\(\gamma T/Q\ge\Gamma\) 足以取 \(N\asymp_B\Gamma\) 个所需节点。排序后
\[
 \prod_{j\ne i}\left|\tanh\frac{\pi(s_i-s_j)}{4\gamma}\right|^{-1}
 \le\frac{(C_B N)^{N-1}}{(i-1)!(N-i)!}.
\]
故先取 \(N/\Gamma\) 小，再取 \(\Gamma\) 充分大，统一指数误差可吸收。截断后的有限余弦和满足
\[
 |E[\mathbf 1_{|P|<H}\cos(zP)]|\le E\cosh(\gamma\min(|P|,H))=M
 \quad(|\Im z|\le\gamma).
\]
这里只用 \(|\cos(u+iv)|^2=\cos^2 u+\sinh^2 v\) 及非负概率。未对称化的指数和用 \(2M\)。截断首先删去整条尾，再在估计中付 \(\tau\le2M e^{-\Gamma}\)，不能把每一尾项的相位改成 \(\pm sH\) 后继续用原节点。

V3 的 \(D\to0\) 情形可用 \(D/\gamma=(2/\pi)\log(1/\Lambda)\to\infty\) 与 \(DH\to\infty\)。对任一候选有界子列，V5 给尺度化律的紧性，及截断后下半连续的二阶矩比较。\(\Gamma\) 有界的子列用 \(p=Q\lfloor T/(DvQ)\rfloor\) 须取固定 \(v>1\)，这时 \(D=d-o(1)\) 且 \(T/Q\to\infty\)，故最终合法。\(\Gamma\to\infty\) 时 V4 的指数系数发散。极限特征函数在 \(|v|\ge1\) 消失。对 \(f(j/n)\) 作非负三角多项式分解，第一系数实部上端为 \(\cos(\pi/(n+1))\)，给 \(EY^2\ge\pi^2\)。近取等时与第一特征向量的距离趋零，因为第二特征值的差是 \(\asymp n^{-2}\)。这也适用于未对称律。临界 \(\gamma=\pi d/(2\log H)\) 时 \(D/\gamma=(2/\pi)\log(1/\gamma)\)，故 V6 的常数确为 \(\pi^4/8\)。

## 2　匹配分布与有限例

[V7–15](Example.md) 的实轴自相关对应非负测度。对余类 \(r\) 用周期 \(S=T/Q\) 和偏移 \(r/Q\)，各像项的相位为 \(e^{-2\pi i n r/Q}\)。当 \(S\ge H\gg d\) 时中心 \(g\) 的像不重叠，故条件化以后 V8 不另乘 \(Q\)。V10 中平方根的实部条件可由
\(\sinh(\pi\varepsilon/4)\le\varepsilon\sinh(\pi/4)<2\varepsilon\)
核对。移线只施于全纯的 \(f\)，实截断 \(g\) 的跳跃在 V8 中用至多 \(e^{\Gamma/2}N_\alpha(f-g)\) 的范数另付。两条边线和实线比较后，
\[
 M-1\le 2\sinh^2(\pi\varepsilon/4)+O(\varepsilon^{5/2}),
 \qquad 2y=D-(2\gamma/\pi)\log4 .
\]
故极限上端为 \(\pi^2/2\)，没有多出因子四。第二支 \(q>e^{-\pi}\) 只需量级。V14 的 \(\sqrt T\) 归一化来自 \(K\) 的差分随机游走，卷积后的每一 Fourier 质量至多为原质量的固定倍数。下取整并移余数到零保反射且只增实余弦和，差至多 \(O(T^2/\mathcal N)\)。在 V15 的余类截断矩中可支付 \(O(Q T^2 e^{VT}/\mathcal N)\) 的误差，原因是 \(b_E>V\)。

以下两种用法均越过了例子的适用范围。

* V7 逐个 \((T,H,\gamma)\) 构造。V15 缩窄 \(d\) 后可施加任意给定的正速度上限，代价是节点指数率依赖这份上限及缩窄量。它没有同时在原 \(d\)、原节点指数率与该速度上限下取得 V3 的常数。
* 单个负能级 \(\mu=-b_ET\) 的整数副本可独立通过 CH1 和 I1 型上端。确实 \(|k|\le VT^2/(2\pi)\) 直接给 CH1，\(\ell=0\) 及 \(O(T^2)\) 种标记直接给 \(H\le2\log T+O(1)\) 和全部 \(0<\alpha<1\) 的相应 Rényi 上端。这不提供四维换轴和同史的能级接续，也不可用来否定这些物理前提下可能有更强结论。

## 3　窗口与计重

[V16–27](Windows.md) 的第三组只给 \(\mu\le-B_n L+C_m T^{1-\alpha}\)。惩罚距离至多 \(4J\log T\)，因为近段最大质量仍有多项式下端。原峰和倾斜律之间的条件比较用
\[
 \frac{dp_1}{dp_x}=\frac{Z(T,x)}{Z(T,1)}e^{(1-x)\mu},
 \qquad d\#=Z(T,x)e^{-x\mu}\,dp_x.
\]
因此带内相对偏置 \(M-1\) 只付最大最小比 \(e^{-2(1-x)H}\)。未条件化概率没有这个优惠。

在核的两尺度估计中，近区每宽 \(H/4\) 格可先用 V22，再以误差 \(O(QHe^{-\sigma T})\) 的角色投影给 V25。V26 的远区另用 \(T e^{-\kappa J}\) 支付。欲保 V19 的锐常数，先取 \(w=H\sqrt{\gamma+1/H}\) 及平均过的同一对端点。\(w/H\to0\)，\(w/(\gamma H+\log H)\to\infty\)。V27 仅给 \(1+o(1)\) 的相对分母控制，应用在 \(\cosh-1\) 上才足够。若只对 \(\cosh\) 作总变差比较，误差可以大于其超出一的部分。

## 4　节点密度与 V36

[V28–33](Speed.md) 先按 \(n=aq-jp\) 计原始向量。在 \(b\mid(a,p)\) 层应求解 \((a/b)q-j(p/b)=n/b\)，因 \((j,q)=1\) 这给 \(p/b\) 一条模 \(q\) 余类。包含 \(q=1,j=0\)。容斥误差逐 \(n\) 为 \(O(\tau(n))\)，无须假定 \((n,q)=1\)。V31 的粗界中
\[
 \tfrac14+\tfrac19+\tfrac1{25}+\tfrac1{49}+\tfrac1{14}<\tfrac12
\]
且 \(J=2\) 确为等号。V33 的 Jensen 零点下端是 \(2(1-\epsilon)\varrho TR\)，增长上端为 \(2VTR/\pi\)。先扣掉插值误差再计零点。上下半平面的比较函数分别是 \(e^{iVTz}F(z)\)、\(e^{-iVTz}F(z)\)，实轴上模至多一。沿 \([d+4r,d+R_*]\) 的线性负上端，Poisson 积分给 \(-cT|\Im z|\log(R_*/4r)\)，按所述顺序选常数可越过 \(d\)。

V36 在 \(\mathcal B_0\) 上先用非负筛选 \(F_T\)，分母 \(m_0\ge c_m/T\)。若筛后律的 \(|k|\ge vT^2\) 尾大于 \(e^{-\lambda T}\)，原权至少为 \(m_0e^{-\lambda T}\)，同一批计重至少为
\[
 Z(T,1)e^{d_0T/2}m_0e^{-\lambda T}\ge X e^{cT}.
\]
若尾至多 \(e^{-\lambda T}\)，V30 给固定宽 \(\Delta\) 的实段 \([d-\Delta,d]\) 上模至多 \(e^{-cT}\)。以 \(H=T\) 再截一次动量，用 V4 的圆盘评估，得到
\[
 \log M\ge c\gamma_* T e^{-\pi(d-\Delta)/(2\gamma_*)}
             =c' T^{\Delta/d}/\log T .
\]
若 \(\log M\ge\gamma_*T/4\) 早已足够。撤筛只利用 \(F_T\le1\) 与 \(\cosh\ge0\)，乘回 \(m_0\) 的对数损失为 \(O_m(\log T)\)。两支可重叠。\(v\) 和 \(\lambda\) 先固定，\(c,\beta\) 允许依赖二者。\(A\) 必须是当前这个筛选律已证的一份上端。在同一几何取得更大的 \(A'\) 时，原 \(A\) 的临界偏置由 S33 已可直接给幂次下端。

V34–35 另需对固定比例深窗支付 V26 的泄漏。先取 \(\lambda<\kappa'/16\) 并留余量，再取晚层使 \(\gamma_*<\kappa'/16\)。该处 V35 是 \(p_x\) 的条件结论。直接撤回 \(p_1\) 会丢掉 \(2(1-x)H\) 的对数。以上未发现推翻 V36 的量词错误，也没有把 V36 用作已排除任一分支的证据。
