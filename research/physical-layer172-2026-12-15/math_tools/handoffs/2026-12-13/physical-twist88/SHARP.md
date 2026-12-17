# 面积指数正好是任意宽度的渐近能量下界

由 [T150](TENSION-AUDIT.md) 令
\[
  e_a(x;y,z)=E_{(a,0,0),1}(x,y,z)=\min_{u,v}E_{(a,u,v),1}(x,y,z).
\]
能量均以普通首根为零，空列取无穷。对每个固定 \(y,z>0\) 有极限
\[
               \sigma_a(y,z)=\lim_{x\to\infty}\frac{e_a(x;y,z)}x ,
                                                                    \tag{T151}
\]
且一旦该块不空，该极限有限。这一事实仅需实际通量形状表。另加 [WIDE](WIDE.md) 的前提且 \(a\notin\mathcal U\)，则
\[
 \boxed{\quad
 \begin{aligned}
 \Sigma_a
 &=\lim_{S\to\infty}\inf_{x,y,z\ge S}\frac{e_a(x;y,z)}{x}\\
 &=\lim_{S\to\infty}\inf_{y,z\ge S}\frac{e_a(S;y,z)}S\\
 &=\lim_{S\to\infty}\inf_{y,z\ge S}\sigma_a(y,z)\in(0,\infty].
 \end{aligned}\quad}                                             \tag{T152}
\]
这里 \(\Sigma_a\) 取 [RATE (79)](../physical-flux88/RATE.md)。横向周期允许极不相称。公式比较下确界，不断言每个比例均有同一极限。

## 1　每个通量块的有序根角度

不要求 \(a\) 禁用。固定任一通量块 \(w\)，任一空间边 \(x\)，另两根为 \(y,z\)。沿用 [WIDE](WIDE.md) 的 \(b(y,z),B\)，置
\(g(x)=B(x,y,z)-b(y,z)x\)。则在 [ANGLE (2)](../../2026-12-12/physical-cooling85/ANGLE.md) 中用
\(\lambda_j(x)=g(x)-E_{w,j}(x,y,z)\) 仍有
\[
 \frac{x-r}{X-r}\,[g(r)-\lambda_j(x)]
     \le g(r)-\lambda_j(X)
     \le\frac{X-r}{x-r}\,[g(r)-\lambda_j(x)] \qquad(0<r<x<X).
                                                                    \tag{T153}
\]
每块非零热谱的秩对所有有限正实形状恒定，含秩零及无限秩。

说明如何修改该处解析证明。设 \(u>0\)，在 \(\Re\zeta>0\) 令
\[
   Z_n(\zeta)=e^{-nu b\zeta}N(w;nu,\zeta,y,z).
\]
由 (57) 得到 \(N\) 在 \(\zeta\) 上的延拓。换轴的各项是复时间的真实正谱和，各自用其实部的值作模上端。保留 \(w_1\) 后三角不等式正是 (T150) 的右端，故
\[
 |Z_n(\zeta)|\le e^{-nu b\Re\zeta}\,N(w_1,0,0;nu,\Re\zeta,y,z)
 \le e^{-nu b\Re\zeta}\,Z_{\mathrm{ord}}(nu,\Re\zeta,y,z).
\]
最后一式用 (28)。实几何 \(Z_n\) 仍是正整数谱幂和，实轴上 \(\det(1-s e^{u\lambda})\) 的第 \(m\) 系数模受 \(Z_1^m/m!\) 控制。复紧集用右边的普通迹及逐项 \(E\ge0\) 得 \(|Z_n|\le C e^{(n-1)u g(\Re\zeta)}\)。因此 [ANGLE](../../2026-12-12/physical-cooling85/ANGLE.md) 的矩形调和测度证明原样把行列式延为 \(s\) 的整函数，非零倒根满足 \(|\mu|\le e^{u g(\Re\zeta)}\)。该处角度、积分及秩延拓只用这个上端与实轴谱，允许块的首项严格低于上端。对其余空间轴用保定向置换引回即可。特别不能把换轴后的带相位和当成正谱直接用实几何的半平面估计。

固定 \(r>0\)，由 (T153) 右半，
\([g(r)-\lambda_j(X)]/(X-r)\) 随 \(X>r\) 非增且非负。因 \(g(X)\le g(r)\)，每个存在的 \(E_{w,j}(X)/X\) 都有非负有限极限，得到 (T151)。在 \(w=(a,0,0)\) 还有相反一面的单调性。由 [T143](WIDE.md) 的 \(P\) 先把 \(x\) 放大，再按 \(t\to\infty\) 只取首项，得
\[
    x\longmapsto \frac{e_a(x;y,z)-g(x)}x
           \quad\text{非减},\qquad
   \frac{e_a(x;y,z)-g(x)}x\ \le\ \sigma_a(y,z)\
        \le \frac{e_a(x;y,z)+g(r)-g(x)}{x-r}.                    \tag{T154}
\]
有限非空时，这给出了用两只有限几何估计长绕圈极限的方法。特别 \(g(r)\) 不能随意设为零。

## 2　从宽度 \(L S^2\) 的输入推至所有形状

记
\[
  G(S)=\inf_{x,y,z\ge S} e_a(x;y,z)/x,\qquad
  f_L(S)=-S^{-2}\log\!\sup_{S\le y,z\le L S^2} P(S,S;y,z).
\]
其中 \(P\) 如 [WIDE](WIDE.md)。\(G(S)\) 非减。对每个固定 \(L\ge1\)，(T145)–(T148) 有如下定量版本，
\[
                  G(S)\ge\min\{ f_L(S),\eta L/16\}-C/S^2 .
                                                                    \tag{T155}
\]
为核系数，在第一个加倍中改为 \(U(X)=LX^2\)。归一误差 (T144) 只多至多固定的多项式系数。尾误差 \(e^{-\eta U/2}\) 除以新面积 \(4X^2\)，截断值为 \(\eta L/8\)。任取 \(X\le x<2X\) 就能在 \(t=x\) 用到 \(y,z\le Lx^2/4\)。第二个加倍中改取 \(U_j=L t_j x/4\)。有 \(t_{j+1}\le U_j/2\) 当 \(S\ge16\)，(T147) 仅多与 \(L\) 相关的定系数。新面积 \(t_{j+1}x\) 给截断值 \(\eta L/16\)。两组对数损失之和至多
\([\log(2C_2)/3+\log(2C_3)]/S^2\)，一切足够大阈值可依赖 \(L\)。这里 \(L\) 先固定，禁止令 \(L\) 在同一次无限迭代中增长。

对 [RATE (79)](../physical-flux88/RATE.md) 的任一充分小固定 \(\alpha>0\)，\(L S^2\le e^{\alpha S}\) 最终成立，\(P\le M\)，故
\[
  \liminf_{S\to\infty} f_L(S)\ge\Sigma_a .
\]
于是在 (T155) 先送 \(S\to\infty\)，再令 \(L\to\infty\)，得到
\[
           \lim_{S\to\infty}G(S)\ge\Sigma_a .                    \tag{T156}
\]

## 3　反向夹逼与同一批横向长度

若 \(\Sigma_a=+\infty\)，(T156) 和 (T151) 已给出全部结论。否则固定 \(0<\epsilon<1\)，在 (79) 用足够小的 \(\alpha>0\)，同时满足
\(\alpha<\epsilon\alpha_0\)，\(\alpha_0\) 取 [TENSION (71)](../physical-flux88/TENSION.md) 的指数宽度常数。另须满足下述 \(g\) 估计要求。选 \(y,z\in[S,e^{\alpha S}]\)，使 \(M(S,S;y,z)\) 达到上确界，因实形状连续且紧。令 \(x=S\)。由 (71)，
\(M(\epsilon S,S;y,z)\le1\)。同一时向的整数正谱即给
\[
  M(S,S;y,z)
    \le e^{-(1-\epsilon)S(e_a(S;y,z)-B(S,y,z))}
                   M(\epsilon S,S;y,z).
\]
由压强单调和 [PLATEAU (61)](../physical-scale88/PLATEAU.md)，
\(0\le B(\epsilon S,y,z)\le yz\,B(\epsilon S,\epsilon S,\epsilon S)/(\epsilon S)^2\)。
对固定 \(\epsilon\)，可再减小 \(\alpha\) 使此量指数小。\(B(S,y,z)\) 与 \(g(\epsilon S)\) 也指数小，前者用同一估计或压强单调再乘 \(\epsilon^{-1}\)。[RATE](../physical-flux88/RATE.md) 允许如此选取 \(\alpha\)，其极限不变。因此在**同一批** \(y,z\) 上
\[
 \limsup_{S\to\infty}e_a(S;y,z)/S\le\frac{\Sigma_a}{1-\epsilon},
 \qquad
 \limsup_{S\to\infty}\sigma_a(y,z)\le\frac{\Sigma_a}{(1-\epsilon)^2}.
\]
第二步用 (T154) 且 \(r=\epsilon S\)。对横向长度取下确界再令 \(\epsilon\downarrow0\)，与 (T156) 合并即得 (T152)。

## 4　只在二次宽度上求上确界

有限 \(\Sigma_a\) 时，取任一固定 \(L\) 使 \(\eta L/16>\Sigma_a\)。(T155)、(T152) 与 \(\liminf f_L\ge\Sigma_a\) 迫使
\[
                          \lim_{S\to\infty} f_L(S)=\Sigma_a.     \tag{T157}
\]
可用 \(M\) 代 \(P\)，因为 \(S^2 b(y,z)\le S B(S,y,z)\) 在此多项式宽度一致指数小。用 (T150) 可再用单块 \(N(a,0,0)\) 代 \(M\)，两者只差固定乘法界。若 \(\Sigma_a=+\infty\) 则任何固定 \(L>0\) 已有同一极限。第 3 节于是可在 \(y,z\le L S^2\) 内取近极值。没有证明该下确界在 \(y=z=S\) 上也能取得。

这些公式辨认的是实际电磁表的最低绕圈代价。与普通谱相交仍须查 \(w\in(A\oplus A^\perp)^3\)。即使相交，局域场在该块上是否有矩阵元仍由 [LINK](LINK.md)、[SPECTRAL](SPECTRAL.md) 的普通热权判别。

## 5　横向对数时长的统一热迹

对每个 \(0<\sigma<\Sigma_a\) 存在 \(S_\sigma,\delta_\sigma>0\)，使
\[
 \boxed{\quad
 H(t,x;y,z)\le e^{-\sigma tx}
 \quad\text{若}\quad
   t,x,y,z\ge S_\sigma,\quad \max(y,z)\le e^{\delta_\sigma t}.
       \quad}                                                     \tag{T158}
\]
这里 \(H=e^{-tB(x,y,z)}M_a\)，\(x\) 无上端。横向宽度以**时长**计，允许 \(x\) 或 \(y\) 固定在门槛附近、另一个横向周期随时长指数增长。允许 \(\Sigma_a=\infty\) 时任选固定 \(\sigma\)。本式把 [WIDE (T149)](WIDE.md) 所需的线性宽度时长减至对数时长。使用了普通真空归一，不能在所有这些长方体上直接改为 \(M_a\)。

先证普通表及各 \(Z_{L'}\) 有某个 \(A<\infty\)，使
\[
 \exp S_{\ell_1,\ell_2,\ell_3}^{L'}(s)\le 2 k_{L'}
 \quad\text{当}\quad
   s\ge A(1+\log W),\quad W=\max_i\ell_i,\quad \min_i\ell_i\ge S_0 .
                                                                  \tag{T159}
\]
普通表取自己的 \(k_0\)。由 [T139](WIDE.md)，各截面第 \(k+1\) 根都有统一隙 \(\eta_0\)。令三轴从共同的 \(S_0\) 出发，每步同时变为
\(\min(\ell_i,2^j S_0)\)。初始热时长 \(s_0=S_0/8\)。由紧比例尾界，放大 \(S_0\) 后整迹 \(\le2k\)。若第 \(j\) 步在 \(s_j=s_0+ja_0\) 时有同一界，下一步只伸长尚未封顶的轴。每根被伸长的旧轴长为 \(2^jS_0\)，改变量至多加倍。选 \(a_0\) 使
\(e^{-\eta_0 a_0}(2k)^{27}\le k\)，再选 \(S_0\) 使 \(s_j\le 2^{j-1}S_0\) 对全体 \(j\) 成立。故 [矩形 (X2)](../../2026-12-12/physical-thermal85/RECTANGLES.md) 每次至多将对数迹乘 3，封顶的轴无需比 \(s_j\) 长。在下一个截面，时长 \(s_j\) 的迹至多 \((2k)^{27}\)，再增加 \(a_0\) 后尾至多 \(k\)，首 \(k\) 项也至多 \(k\)。迭代至所有轴封顶即得 (T159)。

取 \(\sigma<\sigma_1<\sigma_2<\Sigma_a\)。提高门槛，由 (T152) 使 \(e_a(x;y,z)\ge\sigma_2 x\) 一致。对 \(x\le t\)，置 \(W=\max(x,y,z)\)，\(s=A(1+\log W)\)。由 (28)、(T159) 及逐项降温，
\[
 H(t,x;y,z)\le 2k_0(c^2+c^4)e^{-\sigma_2 x(t-s)}
                 \qquad(t\ge s).
\]
取足够小的 \(\delta_\sigma>0\) 及足够大 \(S_\sigma\)，则 \(s/t\) 一致足够小，右端至多 \(e^{-\sigma_1 tx}\)。此步也包括 \(x=t\)。

对 \(x\ge t\)，在 \(x=t\) 由 \(H\) 改为 \(P\) 时多出的对数为
\[
 t g(t)=t^2 yz[p(\infty,t,y,z)-p(\infty,\infty,y,z)].
\]
若 \(y,z\le t\)，由 (T138) 是 \(O(e^{-ct})\)。若 \(y\le t\le z\)，由固定一根周期 (B4) 至多 \(C(z/t)e^{-ct}\)，互换 \(y,z\) 亦然。若 \(y,z\ge t\)，由立方 (61) 至多 \(C(yz/t)e^{-ct}\)。再减小 \(\delta_\sigma\)，三种情形的损失都指数小。故 \(P(t,t;y,z)\le e^{-\sigma t^2}\)。用 (T143) 即有
\(H(t,x;y,z)\le P(t,x;y,z)\le P(t,t;y,z)^{x/t}\)，完成 (T158)。

反过来若这样的 (T158) 对某一 \(\sigma\) 成立，任意固定大 \(x,y,z\) 总可取充分长 \(t\)，逐项比较就给 \(e_a(x;y,z)\ge\sigma x\)。故这些可取指数的上确界也恰为 \(\Sigma_a\)。

## 6　最坏横宽可以在有限尺度上逼近

当 \(\Sigma_a<\infty\) 时，固定 \(L\) 使 \(\eta L/16>\Sigma_a\)。对所有充分大的 \(S\)，存在**同一对** \(S\le y_S,z_S\le LS^2\)，使
\[
 \boxed{\quad
 G(S)\le \min\{e_a(S;y_S,z_S)/S,\ \sigma_a(y_S,z_S)\}
 \ \le\ \max\{e_a(S;y_S,z_S)/S,\ \sigma_a(y_S,z_S)\}
 \ \le\ G(S)+C_L\frac{\log S}{S}.
 \quad}                                                         \tag{T160}
\]
这是逼近 \(G(S)\) 的误差，未给 \(G(S)\to\Sigma_a\) 本身的速度。

取达到 \(f_L(S)\) 中最大值的横向对。由 (T155) 及 \(G(S)\le\Sigma_a\)，充分大时 \(f_L(S)\le G(S)+C/S^2\)。取 \(r=B_0\log S\)，\(B_0\) 为足够大的常数，使 (T159) 在 \(S,y_S,z_S\) 和时间 \(r\) 成立，并使 \(g(r)\le S^{-3}\)。后者由
\[
  0\le g(r)\le B(r,y_S,z_S)
          \le \frac{y_S z_S}{r^2} B(r,r,r)\le C L^2 S^4 e^{-cr}
\]
得到。按需再增加 \(B_0\)。由 (28)、(T159)，\(H(r,S;y_S,z_S)\le C_0\)。于是
\[
 e^{-S^2 f_L(S)}=P(S,S;y_S,z_S)
 \le C_0\exp\!\big[Sg(S)-(S-r)e_a(S;y_S,z_S)\big].
\]
因 \(0\le g(S)\le g(r)\)，取对数除以 \(S(S-r)\) 后第一项上端为 \(G(S)+O_L((\log S)/S)\)。再用 (T154) 的右半且取同一 \(r\) 得第二项上端。下端来自 \(G(S)\) 定义和取极限。这一比较始终保留两根横轴的自由选择。
