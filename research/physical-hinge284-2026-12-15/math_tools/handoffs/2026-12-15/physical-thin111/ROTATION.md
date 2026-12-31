# 实空间换轴与复热参数

沿用[本轮记号](README.md)。本页只需上端，所有隐常数均可依赖 \(I\)。令
\[
 R=T/M\ge1,\quad N=T^2M^2,\qquad
 U_i=\frac{E_i+P_i}{2T},\qquad D_i=\frac{T(E_i-P_i)}{M^2}.
\]
此处 \(D_i\) 已除以薄壳的能量尺度。K42 给 \(U_i,D_i\ge0\)。写 \(e(a)=\exp(2\pi i a)\)。对 \(\Re A,\Re B>0\)，记
\[
 \mathcal Z_{\alpha,h}(A,B)
   =\sum_{h_i=h}^{\rm rem} e(\alpha m_i)\exp(-A U_i-BD_i).
 \tag{N5}
\]
上标表示对完整剩余表取两根旁观角的 Fourier 系数。具体地，原热时间为 \(A/(2T)+BT/M^2\)，沿纵向加位移
\(x\alpha-i(BT/M^2-A/(2T))\)。\(m=h=0\) 项始终使用原表的零系数。只在这一项保留共同减法、仿射项和二阶零原子。其余频率均为正整数重数的热和。上式对两个热参数全纯，因 K42 给出严格内条带，零频用 K5。

## 1　斜缝的复时间读数

写 \(F_\theta(v;X)=G^{(0,\theta)}(v;X,Y,Z)\)。下文把 \(X\) 当作时间。固定足够小的 \(v_*>0\)，有
\[
 \int_{\mathbb T^2}|F_\theta(v;W)|\,d\theta
 \ \lesssim\ |W|^2v^{-4}+v^2(\Re W)^{-6}
       \quad (0<v\le v_*,\ \Re W>0).
 \tag{N6}
\]
特别注意第二项和 \(|W|\)、\(\Re W\) 的区别。以下涉及有理空间斜缝时先在每个固定有理角证明。左侧 \(F_\theta\) 在实 \(X\) 对所有实角连续。其沿 \(X\) 的复延拓也连续于角。事实上在有理角上，普通时间二阶导数是非负谱的 Laplace 变换，实紧段的割线和中心差给统一局部复界。沿逼近角用正规族和实轴唯一性即得。下面无需构造无理斜缝的正转移。

先令 \(W=X>0\)。沿用 [B2](../physical-coneaudit110/JOINT.md) 的最短向量 \(r_j\)，置 \(\mathcal R=\max_j r_j/v\)。有
\[
 1\le\mathcal R\lesssim v^{-1/2},\qquad
 |\{\mathcal R\le L\}|\lesssim v^2 L^4\quad(L\ge1).
\]
按 B2 的实旋转取较大的 \(r_j\)。新时间 \(vS_j/r_j\gtrsim r_j\)，两个旁观方向中有一根是未扭的 \(X\)。逐次去缝时，K15 证明所需的两次 W46 只将相应时间或纵长增大至多五倍。普通矩形的最短边至少为 \(c\min(X,v\mathcal R)\)，四体积与 \(vX\) 同阶。逐轴二次界和二进层移给
\[
 |F_\theta(v;X)|\lesssim
   X^2 v^{-6}\mathcal R^{-8}+v^2X^{-6}.
\]
加性对数可吸收。若 \(X\ge v\mathcal R\)，第一项至少为 \(c v^{-1}\)，反向时第二项至少为 \(c v^{-1}\)，且可支付 \(X\) 更小时的对数。分档积分即得 (N6) 的实轴版。这一步不要求 \(X\) 有固定正下端。

复化时对任一有理 \(\theta\) 写 \(f(X)=F_\theta(v;X)\)。在 \(L=2|W|\) 作二阶积分余项，用
\(|f''(w)|\le f''(\Re w)\)。沿 \(L\) 到 \(W\) 的线段有
\[
 |f(W)-f(L)-(W-L) f'(L)|
 \le \frac{|W-L|^2}{(L-\Re W)^2}
        \big[f(\Re W)-f(L)+(L-\Re W) f'(L)\big].
\]
前面系数至多九，\(L|f'(L)|\) 用 \(L/2,L,2L\) 的凸割线支付。将实轴上端在这四个实点相加即得 (N6)。若仅需逐角粗界，任取 \(0<u\le C_I,\ v\ge u,\ S\ge1,\ \Re W\asymp S u,\ |W|\lesssim S u\)，同一证明用普通矩形去缝给
\[
                 |F_\theta(v;W)|\lesssim S^2 v^2 u^{-6}.
 \tag{N7}
\]
这里 \(v\) 任意大也成立。最短边至少为 \(c_Iu\)，体积至多 \(C_I S u v\)。

## 2　真实有理中心和相反辐角

令 \(A=1,\ B=b_*+z,\ b_*=1/(2R^2)\)。对每个最简 \(a/d\) 写
\[
 \alpha=a/d+y/(xT),\quad L=(1+y^2)^{1/2},\quad
 w=dL,\quad \phi=\arctan y .
\]
原角偏差完全吸收到两个热参数中，变成
\[
 A'=1-i y,\qquad B'=(1+i y)/(2R^2)+z .
\]
在射线 \(z=\rho e^{i\phi}\), \(\rho>0\)，两者的辐角相反。定义
\[
 s=(1+2R^2\rho/L)^{1/2},\quad \zeta=s e^{i\phi},
 \quad t=s L/T,\qquad
 \gamma=(\zeta+\zeta^{-1})/2,\quad \lambda=(\zeta-\zeta^{-1})/2 .
\]
此时 \(t\) 实正，原热时间和纵向位移分别为 \(\gamma t,\ xa/d-i\lambda t\)。令
\[
 u=x/(dL),\qquad v=dt=sw/T,\qquad W=\gamma x/d.
\]
有 \(uv/s=x/T,\ \Re W=\gamma_s u,\ |W|\le\gamma_s x/d\)，其中 \(\gamma_s=(s+s^{-1})/2,\ \lambda_s=(s-s^{-1})/2\)。

取整数 \(b,\ell\) 使 \(ab+d\ell=1\)。对固定有理旁观角 \(\beta\)，按 [K14](../physical-cone110/TILTED.md) 用实际位移，得到
\[
 G^{(a/d-i\lambda t/x,\,\beta)}(\gamma t;x,Y,Z)
    =P_{d\beta}(W,v;\ b t-i\lambda x/d,\ b\beta).
 \tag{N8}
\]
证明先在旧时间 \(\tau>0\) 和实纵向偏差 \(r\) 作。旧两列为
\(e_0=(\tau,xa/d+r,\beta(Y,Z)),\ e_1=(0,x,0)\)。
新空间列 \(d e_0-a e_1\)，新时间列 \(b e_0+\ell e_1\)，换基行列式的模为一。将 \((\tau,r)\) 正交转到正空间轴，令 \(t'=\sqrt{\tau^2+r^2}\)。新空间纵长为 \(dt'\)，时间及纵移为 \(x\tau/(dt'),\ bt'+xr/(dt')\)，两根旁观列上的缝恰为 \(d\beta,b\beta\)。这只用 [K49](../physical-cone110/EXACT.md) 的实二维旋转及坐标反射。

在 \(\tau\) 固定时沿 \(r=-i\eta,\ |\eta|<\tau\) 延拓。正如 [B5](../physical-coneaudit110/JOINT.md) 和 [K58](../physical-cone110/SHELL.md)，路径上新的纵长和时间仍实正、虚移严格在锥内。固定有理分母下 K54 的二进差级数同时适用于余缝，实平移比例 \(b/d\) 只增加模一因子。时间和空间单变量复界在每个路径点的小紧盒一致，张量 Chebyshev 展开给联合延拓。于是先得实 \(\zeta=s\) 时的式子。现在保持 \(t>0\) 不动，在 \(\Re\zeta>0\) 延拓 \(\zeta\)。两侧空间都仍实正，\(\Re\gamma>|\Re\lambda|\)，故 K42 和有理斜缝上的 K18 系数一确保两侧全纯。由唯一性得 (N8)。没有把复矩阵当作实格换基，也没有在分母上要求统一的初始延拓半径。

## 3　换轴后有缝项的统一误差

在 \(u\le C_I,\ uv/s=x/T\) 下，若 \(v\le v_*\) 或 \(v\ge u\)，则
\[
 \left|P_{d\beta}(W,v;\ b t-i\lambda x/d,b\beta)
                  -F_{d\beta}(v;W)\right|
 \ \lesssim\ \frac{s^2}{u^2v^2}\max(1,v/u)^4 .
 \tag{N9}
\]
常数与 \(b,d,\beta\) 无关。普通右端是沿 \(X\) 读的无时间缝剩余。设 \(c=d\beta\)，\(p'\) 为倾斜空间中的真实纯纵频率。差中 \(p'\ne0\) 的部分按绝对值至多
\[
        2\sum_{p'\ne0}\exp[-u(\gamma_s E-\lambda_s |p'|)] .
\]
此处用 \(\Re\lambda=\lambda_s/L\)，且 \(E\ge|p'|\)。\(p'=0\) 时余缝 \(b\beta\) 仍可能非平凡，费用至多该有限平移的非平凡角色在时间 \(\gamma_s u\) 的两倍热权。恒等角色上所有共同减法都消掉。用 W46 时，可先对纯纵圆群取分母阶乘递增的一列循环群，再单独对 \(b\beta\) 作一次。固定形状的非零纯纵频率最终被前者检出，单调穷尽和 [W65](../../2026-12-14/physical-winding108/TILT.md) 的有限角色配对可逐个有限群使用。

分三个范围证明。

1. \(v\le u/s\)。所有单项先用时间 \(u/s\) 的普通非平凡角色热权控制。将两根旁观长度各除以 \(r=\sqrt{u/(sv)}\)，时间除以 \(r^2\) 变为 \(v\)。按 W65 每步保留所选有限群角色，能量至多各乘 \(r\)，故旧非平凡热权不超过新值。这里照 W63 的证明先固定形状及有限群，在原层有间隙的非平凡角色上传至聚点，最后才使用形状无加项的倍率式。新旁观边与 \(v\) 的比至少 \(c_I/(rv)\asymp\sqrt T\)。在时间 \(v,2v,\ldots,5v\) 由 W46、去缝、逐轴二次及二进层移给
\[
             O_I(v^{-4}r^{-4}+1+|\log v|)
                  =O_I(s^2/(u^2v^2)).
\]
最后用 \(u\le C_I,\ s\ge1\)。这是长时间时消去 \(v^{-4}\) 固定误差的关键。

2. \(u/s<v\le u\)，这里只需 \(v\le v_*\)。置 \(s'=sv/u\ge1\)。则 \(u/s=v/s'\)，\(u\gamma_s\ge v\gamma_{s'}\)。逐项用 \(E-|p'|\ge0\)，转到 \((s',v,v)\)，[B6](../physical-coneaudit110/JOINT.md) 给 \(O_I((s')^2v^{-4})\)。反向频率按全体空间反向的对称性相同。零纵频非平凡角色在时间至少 \(v\)，直接用 W46 得 \(O_I(v^{-4})\)。

3. \(v\ge u\)。上面的实正向和按 B5 用
\[
   P_c(\gamma_s u,v;-i\lambda_s u,0)
       = G^{(-i\lambda_s v/u,c)}(\gamma_s v;u,Y,Z)
\]
控制。左侧抽出正向和的代价至多普通 \(F_c(v;\gamma_s u)\) 的模及非零纵频普通热权的常数倍，均由 (N7) 与 W46 给 \(O_I(s^2v^2 u^{-6})\)，包括零纵频非平凡角色。右侧普通实缝项按同一最短边估计。额外非零纵频热权由无斜缝的 \(B_s(v,u)\le B_s(u,u)\lesssim s^2 u^{-4}\) 支付，用 B6。若 \(u\) 离零则最后一式用紧段上的 K60。因为 \(v\ge u\)，这也在所需上端内。

三段合并即得 (N9)。特别在 \(v\gg u\) 没有使用 \(v\le u\) 才有的改进。上述 \(v>v_*\) 只在 \(v\ge u\) 部分需要。

## 4　两个可用于积分的射线上端

记 \(P_C(\rho)=(1+\rho+\rho^{-1})^C\)。若 \(v\le v_*\)，取两旁观角 Fourier 系数，由 (N6)、(N8)、(N9) 有
\[
 \frac{|\mathcal Z_{\alpha,h}(1,b_*+\rho e^{i\phi})|}{N}
 \lesssim P_C(\rho)\left[
    d^{-6} L^{-3}
    + M^{-2}\left(1+\frac{w^2}{T}
                    +\frac{w^2}{M\sqrt L}\right)^4\right].
 \tag{N10}
\]
事实上普通项只在 \(d\mid h\) 时留下 \(F^{\,\wedge}_{h/d}(v;W)\)。第一项由
\[
 |W|^2v^{-4}/N\lesssim R^2/(s^2d^6L^4)
                         \le (2\rho)^{-1}d^{-6}L^{-3}
\]
得到。第二个普通上端 \(v^2(\Re W)^{-6}\) 由 (N9) 右侧吸收。其归一化分别用 \(s^2/(u^2 v^2 N)=x^{-2}M^{-2}\) 及 \(v/u=sw^2/(xT)\)。先对每个有理 \(\beta\) 用一致差界，再由原矩形和普通表的角连续性积分。若 \(v\ge u\) 且 \(L\) 有固定上界，则 (N7) 和 (N9) 给 (N10) 中仅有第二项的上端，无须 \(v\le v_*\)。

还有完全不换轴的上端，对 \(\Re z\ge0\) 有
\[
 \frac{|\mathcal Z_{\alpha,h}(1,b_*+z)|}{N}
     \lesssim 1+|z|^2+\min(1,b_*+\Re z)^{-1}.
 \tag{N11}
\]
令 \(b'=\min(1,b_*+\Re z)\)。正频率用 \(A=1,B=b'\) 的正和，令 \(s'=\sqrt{2b'}R\ge1,\ t'=\sqrt{2b'}/M\) 用 B4 和 B2 得 \(O(N/b')\)。负频率不超过正频率，因反射及 \(b'\ge b_*\)。纵零频的 \(E\ge1\) 部分用 B2 和截尾在实热时间 \(\ge b'T/M^2\) 上控，至多 \(C[1+(M^2/(b'T))^4]\lesssim N/b'\)。三维零频 \(E<1\) 的剩余包括低能堆积、仿射及二阶项，时间一处值和一阶导数统一有界，二阶导数在整右半平面有界。沿线段积分只付 \(O(1+|1/(2T)+(b_*+z)T/M^2|^2)\)。其他非零标记低端由紧盒热权控制。由此得 (N11)。上述小时间估计以 \(M\) 充分大为准。

下两页在 \(v\) 可能超过 \(v_*\) 时会明确使用 (N7) 或 (N11)。这些读数全在固定各个参数并取完原聚点之后进行。
