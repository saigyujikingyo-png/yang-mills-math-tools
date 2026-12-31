# 同一纵整数在两种纵长上的直接比较

沿用 [N1–N5](../physical-thin111/README.md) 的原表、聚点、正紧盒、提取和全部限序。这里不使用额外商格接口。加无严格初值，(N2) 可把 \(T^2/M^3=O(1)\) 放宽至
\[
                   M/T^{5/8}\longrightarrow\infty .                 \tag{A1}
\]
所传出的测度、共同除数、\(|k_h|\le HM\) 和 \(P/T\to p>0\) 不变。存在充分大的固定 \(C_0\)，(N1) 在 \(M\ge C_0 T^{5/8}\) 成立。下文先证 (A1)，末尾给固定常数的量词。凡 \(M\ge T^{2/3}\) 已由 [N44–N47](../physical-thin111/ENDPOINT.md) 处理，以下取
\[
 T^{5/8}\le M\le T^{2/3},\qquad R=T/M,\qquad N=T^2M^2,\qquad
 Z_*=2^{\lfloor(\log_2T)/16\rfloor}.
\]
\(Z_*\) 与旁观长度 \(Z\) 无关。这里的比较只在原物理层极限已经完成的表上做。直到 §5 末识别主弧之前，所有估计仅用上端。

## 1　保留精确标记的正比较

对 \(1\le z\le Z_*\) 取
\[
 X=zx,\quad T_z=T/z,\quad R_z=R/z,\quad P_z=P/z,\quad p_T=P/T,
\qquad D_z=\frac{T_z(E(X)-P_z)}{M^2},\quad
 U_z=p_T+\frac{D_z}{2R_z^2}.
\]
始终固定同一 \(m>0,h\)，按序号配对。[K52](../physical-cone110/EXCESS.md) 给 \(D_{z'}\le D_z\) 于 \(z'\ge z\)。记
\[
 H_z(a)=\frac1{TM^2}\sum_i e^{-aD_{z,i}},\qquad
 k(r)=\pi^{-1/2}e^{-r^2},\qquad \mathcal H_z(b)=\int k(r) H_z(be^r)\,dr .
\]
有
\[
 H_z(a)\le C\max(1,a^{-1})\quad(R_z^{-2}\le a),\qquad
 H_z(a)\le C\max(1,a^{-3})\quad(a>0).                            \tag{A2}
\]
第二式照 [N43](../physical-thin111/SMOOTH.md) 直接配到 \(X'=Rx\)，因 \(p_T\) 在固定正紧段。第一式只需 \(a\le1\)，配到 \(X'=\sqrt a\,Rx\ge X\)。此时
\(aD_z\ge\sqrt a\,E(X')/M-p_T\)，用 [N31](../physical-thin111/LONG.md) 于 \(\sqrt a/M\)，除过 \(TM^2\) 正得 \(O(a^{-1})\)。所有常数独立于 \(z\)。

用 (N5) 的 \(X,T_z,M\) 参数记 \(\mathcal Z^{(z)}\)，让
\[
 f_z^{[b]}(\alpha)=\frac1N\int k(r)
       \mathcal Z^{(z)}_{\alpha,h}(1,1/(2R_z^2)+b e^r)\,dr,\qquad
 I_z(b)=T\int_{\mathbb T}f_z^{[b]}(\alpha)e(-m\alpha)\,d\alpha .
\]
这里 \(N\) 和积分外的 \(T\) 都不换。精确反演及 \(U_z\) 的公式给
\[
 I_z(b)=e^{-p_T}\int k(r)H_z(b e^r+R_z^{-2})\,dr .
\]
下文 \(b\) 为固定正常数或 \(b=z_0^2 M^2/T^{3/2}\)，其中 \(z_0\le z\le2z_0\)。两者都有 \(bR_z^2\gtrsim\sqrt T\)。于是
\[
       |I_z(b)-e^{-p_T}\mathcal H_z(b)|
            \lesssim R_z^{-2} b^{-2}+O_A(T^{-A}) .                  \tag{A3}
\]
固定常数 \(b\) 时隐常数可依赖它。确实在 \(|r|\le (\log T)/100\)，以 \(1-e^{-u}\le u\) 和 (A2) 作用于 \(be^r/2\)，再积分 \(k(r)e^{-2r}\)。余段用第二个 (A2)，高斯尾可支付任意固定幂。以后 \(O_A(T^{-A})\) 对每个固定 \(A>0\) 成立。

## 2　第一条射线的误差单独估计

对每个 \(\alpha\)，取 [N13](../physical-thin111/INVERSION.md) 的最小分母有理数，\(y=xT(\alpha-a/d),\ L=\sqrt{1+y^2},\ w=dL\lesssim\sqrt T,\ \phi=\arctan y\)。由于 \(XT_z=xT\)，这些量与 \(z\) 无关。按 [N44](../physical-thin111/ENDPOINT.md) 平移对数积分，令 \(\rho=e^r\)，
\[
 s^2=1+2b\rho R_z^2/L,\quad
 u=xz/w,\quad v=szw/T,\quad
 W=\frac{xz}{2d}(s e^{i\phi}+s^{-1}e^{-i\phi}),\quad
 \sigma=\Re W,\quad uv/s=xz^2/T .
\]
对 \(|r|\le(\log T)/100\)，\(v\lesssim z/\sqrt T+\sqrt{b\rho T}/M=o(1)\)。设
\[
 B_z(\rho)=\mathbf1_{d\mid h}\frac1N F^{\,\wedge}_{h/d}(v;W)
\]
为 [N8](../physical-thin111/ROTATION.md) 去掉时间缝后的普通项。这里 \(F_\theta(v;W)\) 沿 \(W\) 作复时间，帽子取两个旁观角。令 \(P_C(q)=(1+q+q^{-1})^C\)。在上述段内有
\[
 \begin{split}
 |B_z(\rho)|&\lesssim
       (b\rho)^{-1}d^{-6}L^{-3}+M^{-2}z^{-4},\\
 \left|\frac{\mathcal Z^{(z)}_{\alpha,h}(1,1/(2R_z^2)+b\rho e^{i\phi})}N
                   -B_z(\rho)\right|
       &\lesssim M^{-2}z^{-2}
                    + b^2\rho^2 z^{-6}(w/M)^6.                     \tag{A4}
 \end{split}
\]
第一式用 (N6)。其第二项实际至多
\[
                  C\,M^{-2}z^{-4}(w/\sqrt T)^8 s^{-4} .            \tag{A5}
\]

核对第二式时须重新追踪变长的 \(X\)。若 \(v\le u\)，[N9](../physical-thin111/ROTATION.md) 前两段的费用为 \(O(s^2/(u^2v^2))\)。第一段收缩倍率 \(r_0^2=u/(sv)\)，收缩后旁观边与 \(v\) 的比为 \(\asymp\sqrt T/z\)，加性对数由 \(T^2/z^4\) 支付，因为 \(v\gtrsim1/T\)。第二段的 \(B6\) 只在短两边均为 \(v\) 时使用。归一后费用为 \(O(M^{-2}z^{-4})\)。

若 \(v\ge u\)，用 [N37–N38](../physical-thin111/PROJECTION.md) 的投影，在取模前先减 \(I_0 F_c(v;W)\)。沿用该页的 \(K_0,A_c,H_c\)，三角不等式给
\[
 |\mathcal P_c-I_0F_c(v;W)|
       \le |H_c|+I_0(|F_c(v;\sigma)|+2A_c).
\]
这里没有保留大项 \(|F_c(v;W)|\)。后两种费用对 \(c\) 积分后由
\(C[s^2/(u^2v^2)+v^2\sigma^{-6}]\) 支付，因为
\(\sigma^2 v^{-4}\lesssim s^2/(u^2v^2)\) 于 \(u\le v\le1\)。
对 \(H_c\) 再换轴，(N9) 前两段仍用 \(uv/s=xz^2/T\)，现在短边为 \(u\gtrsim1/T\)。网格上 \(u=xz/(dL)\)，单坐标满足 \(\|l\theta\|\lesssim uK,\ 1\le l\le K\) 的比例至多
\(C K^2 z/d\)，两坐标上端 \(C K^4 z^2/d^2\)。按 \(K^{-8}\) 分档，得到
\[
 |H_c|\lesssim s^2/(u^2v^2)+s^2v^2 z^2/(d^2u^6).
\]
新增的网格倍率 \(z^2\) 不能略去。末项除过 \(N\) 为
\[
 \frac{s^4w^8}{x^6 z^2d^2T^4 M^2}
 \lesssim M^{-2}z^{-2}+b^2\rho^2 z^{-6}(w/M)^6
\]
因为 \(w=dL\)。如 (N37) 先对有理旁观角证明，由原矩形及普通项的连续性积分。至此得到 (A4)。

移路与去掉高斯尾无需把原 (N11) 的紧盒常数套到 \(X\) 上。确实全带内两个实热系数至少为 \(1,1/(2R_z^2)\)，故全部非零标记由实时间 \(1/T_z\) 的普通非零热权上控，按 W46、矩形界和二进层移是 \(T\) 的固定幂。三维零频的剩余在该实时间的值、斜率和二阶导数也有多项式界，由普通值、非零热权和中心差得到。沿复时间线段用二阶导数实部上端，至多再乘 \((1+e^{2r})\) 和 \(T\) 的固定幂。这既消去水平带的竖端，又使截尾费用为 \(O_A(T^{-A})\)，即使乘了全圆的 \(T\) 亦然。主项 \(F_\theta\) 若延至截尾段，同样由普通矩形逐轴界、去缝和 (N6) 的线段证明得到 \(T,\rho,\rho^{-1}\) 的固定幂。

## 3　换变量让短边相同

定义
\[
 \mathfrak B_z(\alpha;b)=
       \int_{\mathbb R} k(r+i\phi)B_z(e^r)\,dr,\qquad
 \mathcal B_z(b)=T\int_{\mathbb T}e(-m\alpha)\mathfrak B_z(\alpha;b)\,d\alpha .
\]
由 (A4) 及 \(w\lesssim\sqrt T\)，
\[
 |I_z(b)-\mathcal B_z(b)|\lesssim
       \frac T{M^2z^2}+\frac{b^2T^4}{M^6z^6}+O_A(T^{-A}).           \tag{A6}
\]
以下比较 \(1\le z_1\le z_2\le Z_*\) 的两个普通项，\(b\) 同时适合两端。将
\[
 q=\rho+\eta_z,\qquad \eta_z=\frac{z^2 L}{2bR^2},\qquad
 \xi=\sqrt{2bR^2 q/L}.
\]
则
\[
 v=\xi w/T,\quad W_z=\frac{x}{2d}(\xi e^{i\phi}+z^2\xi^{-1}e^{-i\phi}),
 \quad d\rho\,\frac{k(\log\rho+i\phi)}{\rho}=dq\,K_\phi(q-\eta_z).
\]
\(K_\phi(t)=k(\log t+i\phi)/t\) 在 \(t\le0\) 取零。它和一阶导数在零及无穷处快于任意幂衰减，常数对 \(|\phi|<\pi/2\) 一致。这里 \(\xi=sz\)，故 **\(v\) 与 \(z\) 无关**，全部几何变化留在 \(W_z\) 内。两端 \(\eta_z\lesssim1\)，因为 \(L\lesssim\sqrt T\) 及 \(b R_{z_2}^2\gtrsim\sqrt T\)。

还需要由 (N6) 得到
\[
 \int_{\mathbb T^2}|\partial_W F_\theta(v;W)|\,d\theta
   \lesssim |W|v^{-4}+v^2(\Re W)^{-7}.                             \tag{A7}
\]
在有理角上令 \(L_0=2|W|\)。从 \(L_0\) 到 \(W\) 沿线段积分 \(F''\)，用 \(|F''(w)|\le F''(\Re w)\) 和 \(|W-L_0|/(L_0-\Re W)\le3\)，得上端
\(4|F'(L_0)|+3|F'(\Re W)|\)。两点用实凸割线、(N6) 实轴版和角连续性即得。粗用半径 \(\Re W/2\) 的 Cauchy 界会在第一项多付一个 \(L\)。

写 \(\Delta=z_2^2/(bR^2)\)。对 \(q\ge\eta_{z_1}\) 先付
\(K_\phi(q-\eta_{z_2})-K_\phi(q-\eta_{z_1})\) 乘第一端普通值。核差至多
\(C_D\,\Delta L (1+q+q^{-1})^{-D}\) 对任意固定 \(D\) 成立，因为平移有统一上界。对 \(q\ge\eta_{z_2}\) 再付第二端核乘两普通值之差。线段上
\[
 \Re W\asymp \xi/(dL),\quad |W|\lesssim\xi/d,\quad
 |W_{z_2}-W_{z_1}|\lesssim(\xi/d)\,\Delta L/q .
\]
由 (A7)，与 (A4) 第一式及 (A5) 的上端比较，第一项多付 \(C\Delta L/q\)，第二项多付 \(C\Delta L^2/q\)。这里将 (A4) 第一式中的 \(\rho\) 换成 \(q\)，因为固定的短边恰为 \(\sqrt{2bR^2q/L}\,w/T\)。可截在 \(q\le T^{1/100}\) 保证 \(v\le v_*\)，其外由 §2 末的多项式界消去。于是
\[
 |\mathfrak B_{z_2}-\mathfrak B_{z_1}|
 \lesssim \Delta\,[ b^{-1}d^{-6}L^{-2}+M^{-2} z_1^{-4} L^2]
             + O_A(T^{-A}).
\]
积分时 \(T\,d\alpha=dy/x\)，每个 \(d\) 至多 \(d\) 个分子，\(|y|\lesssim\sqrt T/d\)。第一项可和，第二项用
\(\sum_{d\le\sqrt T}d(\sqrt T/d)^3=O(T^{3/2})\)。故
\[
 |\mathcal B_{z_2}(b)-\mathcal B_{z_1}(b)|
 \lesssim \frac{z_2^2}{b^2 R^2}
              +\frac{z_2^2}{b R^2}\frac{T^{3/2}}{M^2z_1^4}
              +O_A(T^{-A}).                                       \tag{A8}
\]

## 4　对倍增段求和

令 \(z_1=z,\ z_2=2z,\ b=b_z=z^2M^2/T^{3/2}\)，其中 \(z\) 为 \(1,2,\ldots,Z_*/2\) 的二次幂。此时 \(b_zR_z^2=\sqrt T,\ b_z\le T^{-1/24}\)。由 (A3)、(A6)、(A8) 和正比较，
\[
 0\le\frac{\mathcal H_{2z}(b_z)-\mathcal H_z(b_z)}{b_z}
 \ \lesssim
 \frac T{M^2z^2 b_z}+\frac{b_z T^4}{M^6 z^6}
 +\frac{z^2}{R^2 b_z^3}+\frac{T^{3/2}}{M^2z^2 R^2 b_z^2}
 =O\!\left(\frac{T^{5/2}}{M^4 z^4}\right).                         \tag{A9}
\]
四项依次有 \(z^{-4}, z^{-4}, z^{-4}, z^{-6}\)。任给固定 \(a>0\)，充分大时 \(b_z e\le a\)，对 \(0\le t'\le t\) 有
\[
 e^{-at'}-e^{-at}
   \le \frac{C_a}{b_z}\int_{-1}^1 k(r)
                 (e^{-b_z e^r t'}-e^{-b_z e^r t})\,dr.
\]
把两边写为在 \([t',t]\) 积分负导数即可。以 \(t'=D_{2z}, t=D_z\) 求和，未用的核段非负。几何求和得到
\[
        0\le H_{Z_*}(a)-H_1(a)\lesssim_a T^{5/2}/M^4 .             \tag{A10}
\]
这个比较在有限 \(T,M\) 上完成，没有把质量极限用于随序列漂移的热时间。

## 5　仅在固定热参数识别主弧

在 \(z=Z_*\)，对任意固定 \(b>0\)，(A6) 两项至多
\(O_b(T^{-1/4}+T^{1/4-6/16})=o(1)\)。(A3) 的误差也趋零。由 (A8) 取 \(z_1=1,z_2=Z_*\)，误差至多
\(O_b(Z_*^2/R^2+Z_*^2/\sqrt T)=o(1)\)。故只须识别 \(\mathcal B_1(b)\) 的极限。

(A4) 的第一式在原长度给可积上端 \(C_b d^{-6}L^{-3}\) 加 \(O(M^{-2})\)，后者全圆费用 \(O(T/M^2)=o(1)\)。在固定角盒上 (A4) 的第二式为 \(o(1)\)，所以由 [N18–N20](../physical-thin111/INVERSION.md) 和原形状的 (N11) 得原主弧在 \(B=be^r\) 上的高斯平均。按 [N21](../physical-thin111/INVERSION.md) 的分母重排，得
\[
 \lim\mathcal H_{Z_*}(b)=2(2\pi)^3 Vp
      \int_{\mathbb R} k(r)
         \int e^{-b e^r(|\kappa|^2+q)/(2p)}\,d\Omega_{\rm joint}(q)\,dr.
\]
这里才使用无严格初值的 B7、J3–J4。同一证明对任意固定 \(n\) 的 \(k_n(r)=\sqrt{n/\pi}\,e^{-nr^2}\) 成立，固定 \(n\) 时移路常数可随 \(n\) 增大。先送序列到极限，后令 \(n\to\infty\)，由 (A2) 及半时间微分上端去掉平均。由 (A10) 和 (A1)，\(H_1(a)\) 对每个固定 \(a>0\) 有同一未平滑极限。按 (N21) 后的 \(Q/M^2\) 恒等式及 Laplace 唯一性得到 (N2)。

按 [WINDOWS §3–§4](../physical-thin111/WINDOWS.md) 取统一开窗下端和闭窗上端。若对任意大的固定 \(C_0\) 都无法取到 (N1) 的统一常数，先固定由 J4 的内开窗下端给出的足够小的 \(\delta,c>0\)，选 \(M/T^{5/8}\to\infty,\ M\to\infty\) 的违反列。\(R\) 有界时用 J3–J5，\(R\to\infty\) 时用上面的极限，均矛盾。上端亦可直接用 N33。原层只按 N26 固定各窗并外放端点，未使形状、层号和频率联动。

(A10) 在 \(M=cT^{5/8}\) 只给常数级费用，还不能推出这条线的弱极限，也不能给任意小的固定 \(c>0\) 的下端。任意大 \(T/M\) 的逐整数双侧律仍未由本论证得到。
