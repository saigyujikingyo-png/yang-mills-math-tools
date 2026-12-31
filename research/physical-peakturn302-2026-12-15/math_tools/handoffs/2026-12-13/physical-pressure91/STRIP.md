# 不对称带的单边斜率，把压力亏量提高到积分的五分之二次幂

沿用 [KINETIC](KINETIC.md) 的真实普通谱、
\(b(x)=u^4P(\infty,u,u,u), F(x)=\log Z(u,u,u,u), u=u_0e^x\)、
\(M=\sum_i w_i e^{-w_i}/\sum_i e^{-w_i}\)，并记
\[
    I(X)=\int_0^X b,\qquad J(X)=\int_0^X M,\qquad
    p(x)=b(x-\log2),\qquad q(x)=u^4P(\infty,\infty,u,u).
\]
本页 \(J\) 指平均热能的积分。不同于 [BALANCE](BALANCE.md) 的长盒读数。

**无条件上端。** 在一张相容第二层实表上，取 \(0<\eta<1\)。任意 \(h-l\ge2\) 有
\[
 \boxed{\quad
 \int_l^h b\le \eta\int_{l-3}^l b
          +C_\eta\, D(1+D)^{3/2},\qquad
              D=\int_{l-1}^h M .\quad}                             \tag{61}
\]
尤其可取 \(l=h-2\)，此时左边至少为 \(b(h)/4\)。
因此只要长度三的热能积分有界，真实的长时 \(b\) 就有界。
这些热能积分趋零也足以使 \(b\to0\)，见第 4 节。
在 \(I(X)\to\infty\) 时还有
\[
 \boxed{\quad J(X)\ge I(X)^{2/5}/16000,\qquad
       F(X)\le F(0)+4I(X)-I(X)^{2/5}/4000
                \quad(X\text{ 充分大}).\quad}                     \tag{62}
\]
右端的次幂余项可以送回长时压力本身。若
\[
              \boxed{\quad
  \int_1^\infty \exp[-4I(X)+I(X)^{2/5}/5000]\,dX=\infty ,
                               \quad}                              \tag{63}
\]
则全部指定支撑相有共同正隙。无须 \(b\to0\)，也无须任何点态先验。
例如 \(\liminf_{X\to\infty}(4I(X)-\log X)/(\log X)^{2/5}\le0\) 足够。
若接受 [WINDOW](WINDOW.md) 的第二项，仍可使用该文较强的首项系数 \(0.7622\)。
本页未从原 Wilson 作用验证 (63)。

## 1　不对称割线的单边估计

用一个固定 \(u\) 作单位，先把其余两根空间边设为 1。记
\[
 B(y)=u^4 yP(\infty,uy,u,u),\quad
 \lambda_i(y)=B(y)-uE_i(uy,u,u).
\]
这里 \(B\) 包含两根边都送到无穷后的线性项 \(q y\)。
\(B\) 凸，\(B(y)-qy\) 非增。对 \(a=1/2,\ 0<d\le1/4\)，设
\[
 s_-=(B(1)-B(1-a))/a,\quad s_+=(B(1+d)-B(1))/d,\qquad
 S=(a s_-+d s_+)/(a+d).
\]
令 \(L\) 为连接 \(1-a,1+d\) 的实仿射割线，斜率即 \(S\)，则
\(L(1)-B(1)=ad(s_+-s_-)/(a+d)\)。
有单边导数界
\[
  \lambda_i'(1)
 \le S+\frac{\pi}{(a+d)\sin(\pi d/(a+d))}
              [B(1)-\lambda_i(1)+L(1)-B(1)] .                     \tag{64}
\]
在有序分支的碰撞处可用上右差商。这是 [横轴 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md)
的竖带版本。为避免把普通能级看成单值复函数，下面列出证明。

在 \(1-a<\Re z<1+d\) 对横轴作复化，普通迹扣去 \(L(z)\) 的热指数。
沿交换后的时间方向，它在任意正时为全纯函数，在时间 \(n\tau,\ n\ge1\)，
其模至多为实部处扣去 \(L\) 后的普通正迹。由 \(B\le L\)，该模在竖带的任一闭子带上有与 \(n\) 无关的上端。
按 ROOTS 第 2 节用 \(n\tau\) 的幂和组成行列式，系数的实轴阶乘界沿有限矩形延拓，
得到任一带内点的非零倒根 \(\alpha\) 均满足 \(|\alpha|\le1\)。
对 \(\rho>0\) 考察
\(\sup_\alpha|\arg(1-e^{-\tau\rho}\alpha)|\)，连同零值取上确界。
ROOTS 第 3 节的有限根群分解说明它次调和，实轴上为零，其余处至多 \(\pi/2\)。

带内映射
\[
 \zeta=\tan\left(\frac{\pi(z-1+a)}{2(a+d)}\right)
\]
把竖带单叶映到右半平面，实轴映到正实轴，上半带映到第一象限。
故次调和量在上半带至多为 \(\arg\zeta\)。在象限的零、无穷两个端点
可加 \(\epsilon\Re(\sqrt\zeta+1/\sqrt\zeta)\) 后放开，竖边对应的虚轴上只用全局的 \(\pi/2\)。
在正实轴上
\[
 \frac{\zeta'(y)}{\zeta(y)}=
        \frac{\pi}{(a+d)\sin(\pi(y-1+a)/(a+d))}.
\]
沿虚方向求导，得
\(\log(1-\exp[\tau(\lambda_i(y)-L(y)-\rho)])\) 的导数绝对值
至多为这个系数。先按 ROOTS 第 4 节作有序根积分，令 \(\tau\downarrow0,\rho\downarrow0\)，
再取右差商，即得 (64)。此序避开了多重根处分支选择。
实分支缺失时按无限能处理，不进入导数求和。

写 \(v=\pi d/(a+d)\)。因 \(v\le\pi/3\)，
\(1\le v/\sin v\le2,\ v/\sin v-1\le v^2/4\le10d^2\)。
(64) 的右侧恰等于
\[
 s_++\frac{v}{d\sin v}(B(1)-\lambda_i(1))
  +\frac a{a+d}\left(\frac v{\sin v}-1\right)(s_+-s_-).
\]
此处两端的割线损失抵消到 \(O(d^2)\)。因
\(s_+\le q\le b\le16p,\ s_-\ge-2B(1/2)\ge-16p\)，得
\[
                  \lambda_i'(1)\le q+2w_i/d+320 d^2p.             \tag{65}
\]
其余两根边接近 1 时使用对应割线，右端在它们趋向 1 时收敛。
沿空间三边逐根取右差商，再加上热时长同比增加，得
\[
 (b-w_i)'\le b-w_i+3q+6w_i/d+960d^2p .
\]
逐根取差商用的是 (64) 在整条相邻轴段的积分形式，系数由连续性一致逼近。
没有要求 \(P\) 在立方对角线附近对每个变量联合可微。

## 2　热平均与一个截断的一阶矩

令 \(A=4b-b'\)，用 \(e^{-w_i}/K\) 作概率，记平均为 \(\langle\cdot\rangle\)。
由 [立方导数](../physical-seed89/CROSSING.md) 和该页对 \(b'\) 的估计，
\[
 0\le A\le160 p,\qquad
 r_i=A+w_i',\quad
 \langle r_i\rangle=4M,\qquad
 r_i\ge3(b-q)-6w_i/d-960d^2 p .                                    \tag{66}
\]
例如 \(A\ge0\) 直接来自 \(u^{-4}b\) 非增。
给定 \(T\ge1\)，记 \(f(w)=\min(w,T)\)，\(D_T=\langle f\rangle\)。
在截点取 \(f'=0\) 即可，因绝对连续函数在等值集上几乎处处导数为零。
取导数得
\[
 D_T'=-A\langle f'\rangle+
                \langle(f'-f+D_T)r_i\rangle .
\]
交换求和与求导可用实根局部 Lipschitz 及半时间迹，见 [KINETIC 第 1 节](KINETIC.md)。
由 \(\langle f'\rangle\ge1-M/T,\ |f'-f+D_T|\le2T\)，并且
\(\langle|r_i|\rangle=4M+2\langle(r_i)_-\rangle\)，得到
\[
 \boxed{\quad
 A\le AM/T-D_T'+(32T/d)M+3840T d^2p .
 \quad}                                                           \tag{67}
\]
另有单点结论
\[
             3(b-q)\le 4M+6M/d+960d^2p
                 \le C(M+p^{1/3}M^{2/3})                         \tag{68}
\]
其中最后一步指将 \(d\) 优化后，可取 \(d=\min(1/4,(M/p)^{1/3})\)，
零值取极限。这项只控制增加第三条有限边的压力差。

## 3　长区间及绝对常数

由 [KINETIC (53)](KINETIC.md)，在 \(h-l\ge2\) 时
\[
    \int_l^h A=4\int_l^h b+b(l)-b(h)
               \ge\tfrac8{27}\int_l^h b.
\]
若 \(I(X)\to\infty\)，则在 \(X\) 充分大时
\(\sup_{[0,X]}p\le5I(X)\)，因为 \(b\le F(0)+4I\) 且左侧固定初段有限。
还有 \(\int_0^X p\le2I(X)\)。
在 (67) 上取 \(T=10^5(1+J(X)),\ d=10^{-3}/\sqrt T\)，整段保持不变。
积分后用 \(0\le D_T\le T\) 得
\[
  \tfrac8{27}I
    \le 800IJ/T+T+32000T^{3/2}J+0.00768 I
    \le .01568 I+T+32000T^{3/2}J .
\]
所以
\(I\le4(T+32000T^{3/2}J)\le10^{13}(1+J)^{5/2}\)。
这先说明 \(J\to\infty\)。再在 (67) 取
\(T=4320 J,\ d=1/(20000\sqrt J)\)，用
\(\sup p\le (4+o(1))I,\ \int p\le(1+o(1))I\)，得
\[
 \left(\tfrac8{27}-\tfrac{640}{4320}
            -\frac{3840\cdot4320}{20000^2}-o(1)\right) I
    \le (32\cdot4320\cdot20000+o(1)) J^{5/2}.
\]
左端系数大于 \(0.1\)，于是 \(I\le3\cdot10^{10}J^{5/2}\)，
且 \(3\cdot10^{10}<16000^{5/2}\)。代入 \(F=F(0)+4I-4J\)，得到 (62)。

## 4　局部版

取 \(l_*\in[l-1,l]\) 使 \(M(l_*)\le D\)。
在 \([l_*,h]\) 的任一点 \(v\)，由 \(e^{-4x}b(x)\) 非增，
\[
 p(v)\le5\int_{v-\log2-1}^{v-\log2} b
             \le5\int_{l-3}^h b .
\]
故 \(\int_{l_*}^h p\le\int_{l-3}^h b\)。
把 (67) 积分，左端用 \(8/27\) 的下端，
右侧用 \(D_T(l_*)\le D\) 和 \(-D_T(h)\le0\)，得到
\[
 \tfrac8{27}\int_l^h b
 \le(800 D/T+3840T d^2)\int_{l-3}^h b +D+(32T/d)D .
\]
取 \(T=10^5(1+D)/\eta,\ d=10^{-3}\sqrt{\eta/T}\) 后吸收，得到 (61)。

若充分大的 \(s\) 上 \(\int_{s-3}^s M\le B\)，设 \(a_j=\int_{2j}^{2j+2} b\)。
取 \(\eta=1/8\)，则 \(a_j\le(a_{j-1}+a_{j-2})/8+C_B\)，递推即得一致有界。
当该热能积分趋零时，余项趋零，取上极限得到 \(a_j\to0\)。
任意 \(s\) 的 \(b(s)\) 可由前两单位的积分控制。这证明第 1 段的点态结论。
特别对实际原表，再用 [短周期 (T2)](../physical-renorm91/THERMODYNAMICS.md) 在 \(x<0\) 上的 \(b\) 有界性，反推可以不留初值。
任意 \(0<r<1\) 有
\[
 b(x)\le C_r\sum_{k\ge0}r^k[D(x-2k)+D(x-2k)^{5/2}],
 \qquad D(v)=\int_{v-3}^v M .
\]
对末端为 \(x,x-2,\ldots\) 的两单位段，在 (61) 取 \(\eta=r^2/3\)；
递推系数满足 \(c_0=1,\ c_1=\eta,\ c_k=\eta(c_{k-1}+c_{k-2})\le r^k\)。
早端两项趋零，最后用 (53)。例如 \(D(x)=O(e^{\alpha x})\)，\(\alpha>0\)，
给 \(b(x)=O(e^{5\alpha x/2})\)；若 \(\alpha<4/5\)，便改进了 \(O(e^{2x})\) 的幂。
这里 \(D\) 在负半轴的有界也可由 (T1) 的一阶导公式得到。
这些额外的 \(D\) 增长或衰减假设尚未证实。

## 5　发散积分

假设没有共同正隙。若 \(I\) 有界，立刻与 [KINETIC (52a)](KINETIC.md) 矛盾。
故可用 (62)。令 \(f(I)=\exp(-4I+I^{2/5}/5000)\)，则
\[
 \int_0^\infty (1+I) f(I)e^F M\,dx
  = e^{F(0)}\int_0^\infty(1+I)e^{I^{2/5}/5000-4J}\,dJ <\infty ,
\]
因为 \(I^{2/5}/5000\le 3.2J\)，且 \(1+I\le C(1+J)^{5/2}\) 在尾段成立。
同 [KINETIC 第 5 节](KINETIC.md)，将 \(2^j\le1+I<2^{j+1}\)
各级切成长度 \(T_j=C_0(1+F(0)+4\cdot2^{j+1})\) 的满段和最后一残段。
每一满段有 \(\int e^F M\ge\delta_0\)。
\(f\) 在 \(I\ge1\) 时递减，同级中除第一段外，每段的
\(\int f(I)\) 至多为 \(T_j/(2^j\delta_0)\) 倍的前一满段
\(\int(1+I)f(I)e^F M\)。
每级首段的界 \(T_j f(2^j-1)\) 对 \(j\ge1\) 可求和，初段有限。
于是 \(\int_1^\infty f(I)\) 有限，与 (63) 矛盾。
最后若 \(4I(X)\le\log X+o((\log X)^{2/5})\) 沿子列成立，
则 \(Xf(I(X))\to\infty\)，可直接用单调性检验。

