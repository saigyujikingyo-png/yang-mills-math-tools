# 两种允许倍率不同的公共部分

[ATTAIN](ATTAIN.md) 的取事件和字典证明可以分别保留两个密度倍率。
以下给出完整区域，因而也能使用不等先验。
仍用 [README](README.md) 的同一列 \(P_b,\mathcal N\)，
\(\log k/\mathcal N\to\rho\ge0\)。记 \(\mathcal Q_k\) 为两栏至多 \(k\) 项非负乘积混合。
若存在 \(Q_k\in\mathcal Q_k\) 和概率 \(\nu\) 使
\[
        \nu\le e^{(d+o(1))\mathcal N}P_b,\qquad
        \nu\le e^{(i+o(1))\mathcal N}Q_k,                            \tag{R21}
\]
称 \((d,i)\) 可达。两个倍率均相对完整原片，\(\nu,Q_k\) 可随格变动。

取 \(x=\operatorname{atanh}r,\ g(a)=\log\cosh a\)。
令 \(z\in[0,\infty]\) 满足 \(\langle(x-z)_+\rangle=\min(\rho,c_D)\)，\(m=\min(x,z)\)。
对每个固定 \(\tau>0\) 令
\[
 h_\tau(\rho)=\left\langle\min_{0\le a\le m}\{\tau g(a)+g(m-a)\}\right\rangle .
\]
则有
\[
 \boxed{\quad(d,i)\text{ 可达}
 \quad\Longleftrightarrow\quad
 d,i\ge0,\quad \tau d+i\ge h_\tau(\rho)\quad(\forall\,\tau>0).\quad}    \tag{R22}
\]

## 1　任一原片律的支撑线

先取 \(0\le\rho<c_D\)。给 \(m>0\)，极小值唯一，在
\(\tanh(m-a)=\tau\tanh a\) 处，记为 \(a_\tau(m)\)，零点取零。
\(a_\tau(m),m-a_\tau(m)\) 均非减，斜率在 \([0,1]\)。
这由隐微分直接得到，故 \(g(a_\tau(m)),g(m-a_\tau(m))\) 的模态和
仍适用 [MODES (16)](../physical-seam100/MODES.md)。
记
\[
 s=\tanh(z-a_\tau(z)),\quad\lambda=\tau/s,\qquad
 d_\tau=\langle g(a_\tau(m))\rangle,\qquad i_\tau=\langle g(m-a_\tau(m))\rangle.
\]
当 \(z=\infty\) 时 \(s=\min(1,\tau)\)，按单调极限定义。
由 [DUAL (D1)–(D3)](../physical-repeataudit100/DUAL.md) 有
\[
 s\Psi_{s,\lambda}=s\rho+h_\tau(\rho),\qquad
 \tau D(L_{XY}\Vert P_b)+I_L(X:Y\mid J)+sI_L(J:X,Y)
      \ge [h_\tau(\rho)+s\rho-o(1)]\mathcal N.                       \tag{R23}
\]
核对第一式时，在
\(s\phi_s(u)+\tau g(x-u)\) 中取 \(u=x-a_\tau(m)\)。
若 \(x\le z\)，则 \(\tanh u=\tau\tanh(x-u)\le s\)；
若 \(x>z\)，则 \(\tau\tanh(x-u)=s\) 且
\(u-\operatorname{atanh}s=x-z\)。两段的极小值都是
\(\tau g(a_\tau(m))+g(m-a_\tau(m))+s(x-z)_+\)。

给 (R21) 的 \(\nu\) 接 \(Q_k\) 的分量后验 \(J\)，
则 \(I_\nu(J:X,Y)\le\log k\)，
\(I_\nu(X:Y|J)\le D(\nu\Vert Q_k)\)，后者由给 \(J\) 的乘积参考及熵链。
故 (R23) 给全部必要条件。若 \(\rho\ge c_D\)，右端 \(h_\tau\) 为零。

## 2　每个边界点的真原片构造

固定 \(\tau\)，写 \(a=a_\tau(m)\)，\(u=x-a\)，\(v=m-a\)。
逐模取中心高斯 \(H\)，和差坐标方差为
\[
 h_+=(1-\tanh a)(1+r),\qquad h_-=(1+\tanh a)(1-r).
\]
其相关为 \(\tanh u\)，对 \(G_r\) 的 KL 为 \(g(a)\)。
留差方向方差不变，取和方向条件方差 \(h_-e^{2v}\)，
再在和方向加方差 \(h_+-h_-e^{2v}\) 的独立共同高斯种子。
因 \(h_+/h_-=e^{2u}\)，共同信息恰为 \(u-v=x-m\)，
给种子的条件互信息恰为 \(g(v)\)。
相对方差 \(1\mp\tanh a\) 在 \([1-r,2]\)，故适用
[TILT (R7)](TILT.md)、[REPORT (R15)](REPORT.md) 和 [ATTAIN (R17)](ATTAIN.md)。
在 (R19) 将条件密度倍率的 \(L_\lambda\) 改为成功胞的 \(\sum g(v)\)；
(R18) 的指数尾证明不变。另一倍率 \(L_\lambda=\sum g(a)\) 仍用于 (R17)。
字典抽样所需的共同信息是 \(\sum(x-m)\)，至多 \(\rho\mathcal N+o(\mathcal N)\)。

因此在 (R17) 的事件上，删后字典混合与 \(\mathcal R_\lambda\) 的公共部分
有质量 \(e^{-o_\varepsilon(\mathcal N)}\)，并分别由
\(e^{(d_\tau+2\varepsilon+o(1))\mathcal N}p_\lambda\)
和 \(e^{(i_\tau+\varepsilon+o(1))\mathcal N}\) 倍的乘积字典支配。
若字典过长，将公共部分按**未删乘积字典的组后验**拆分，
取质量最大的一组，仍由原第一份测度支配，第二份只需本组归一混合。
组数的对数至多 \((2\varepsilon+o(1))\mathcal N\)。
将取到的次概率归一，投影至原片，最后令 \(\varepsilon\) 沿慢序列趋零，
得到 (R21) 的 \((d_\tau,i_\tau)\)。

同一证明也可直接取 \(a=0\) 或 \(a=m\)，得
\((0,\langle g(m)\rangle)\) 和 \((\langle g(m)\rangle,0)\)。
随 \(\tau\) 从零增至无穷，\(d_\tau\) 从 \(\langle g(m)\rangle\)
连续下降到零，\(i_\tau\) 连续上升，按 \(g(x)\) 支配收敛。
若 \(0<d<\langle g(m)\rangle\)，取 \(d_\tau=d\)，必要条件给 \(i\ge i_\tau\)。
若 \(d=0\)，让 \(\tau\to\infty\)，得 \(i\ge\langle g(m)\rangle\)，
因为 \(h_\tau\ge i_\tau\)。其余点直接用上述端点。
\(\rho\ge c_D\) 时用 \(m=0\)，同时得到两笔零指数。
这证毕 (R22)。特别 \(\tau=1\) 时 \(a=m/2\)，两笔均为 \(\mathcal E_D(\rho)\)。

**原片上的 (D3) 也取等。** 对任意预定 \(0<s_0\le1,\ \lambda_0>0\)，
在原片上对联合律和共同变量取下确界，
\[
 \lim\frac{1}{\mathcal N}\inf_L
 \big[I_L(J:X,Y)+s_0^{-1}I_L(X:Y|J)+\lambda_0 D(L_{XY}\Vert P_b)\big]
                     =\Psi_{s_0,\lambda_0}.
\]
下端即 (D3)。上端令 \(\tau=s_0\lambda_0\)。
若 \(s_0<1,\lambda_0>1\)，取
\(z=\operatorname{atanh}s_0+\operatorname{atanh}(1/\lambda_0)\)；
否则取 \(z=\infty\)。第一种情形的 (R23) 用 \(s=s_0\)，
第二种情形的逐模最优 \(u=x-a_\tau(x)\) 总满足
\(\tanh u\le s_0\)，故两种情形均有
\(s_0\Psi_{s_0,\lambda_0}=s_0\langle(x-z)_+\rangle+\tau d_\tau+i_\tau\)。
选择该共同速率，按 (R21) 取字典后验即得上端。
因此允许连续标号时的支撑直线可以用有限标号逼近到首项。

## 3　两项可直接使用的极限

对 \(0<\theta<1,\ q\in\mathbb R\) 固定，
\[
 \begin{aligned}
 \lim\frac{-1}{\mathcal N}\log\sup_{Q\in\mathcal Q_k}
              \int (dP_b)^{1-\theta}(dQ)^\theta
       &= \theta h_{(1-\theta)/\theta}(\rho),\\
 \lim\frac{-1}{\mathcal N}\log\sup_{Q\in\mathcal Q_k}
              \int\min(dP_b,e^{q\mathcal N}dQ)
       &= \sup_{\tau>0}\frac{h_\tau(\rho)-q}{1+\tau}.
 \end{aligned}                                                     \tag{R24}
\]
首行取任一共同支配底。固定 \(Q\) 的负对数等于对任意 \(\nu\)
最小化 \((1-\theta)D(\nu\Vert P_b)+\theta D(\nu\Vert Q)\)，由归一几何平均得到。
接 \(Q\) 后验用 (R23) 即给下端，(R22) 的对应点给上端。
次行若该积分为 \(e^{-E\mathcal N}\)，把被积公共次概率归一，
(R21) 两笔分别是 \(E,E+q\)，再用 (R23)。
反过来右端的数值 \(E_*\) 至少为 \(\max(0,-q)\)，
用 \(\tau\downarrow0,\ \tau\to\infty\) 和 \(h_\tau\ge0\) 即可。
故 \((E_*,E_*+q)\) 满足 (R22) 并给所求公共部分。
若 \(\rho\ge c_D\)，上述两处下端直接用积分分别至多 \(1\)
和 \(\min(1,e^{q\mathcal N})\)，与 \(h_\tau=0\) 一致。

## 4　最优公共部分的三条信息密度

设 \(0\le\rho<c_D\)。任意达到 (R21) 边界点 \((d_\tau,i_\tau)\) 的律，
给 \(\nu\) 接相应字典后验 \(J\)。则以下三项除以 \(\mathcal N\)
在此联合律下分别收敛到 \(d_\tau,i_\tau,\rho\)，每个固定正偏差量的双侧尾均指数小，
并有一范收敛，
\[
 \log\frac{d\nu_{XY}}{dP_b},\qquad
 \log\frac{d\nu_{XY|J}}{d\nu_{X|J}d\nu_{Y|J}},\qquad
 \log\frac{d\nu_{JXY}}{d\nu_J\,d\nu_{XY}}.                            \tag{R25}
\]
的确，对于任一次序列上概率至少 \(e^{-o(\mathcal N)}\) 的事件，
条件律仍满足 (R21) 的第一笔。第二笔在带标号的联合表上也成立，
因为原先接的是字典后验，取条件只再付事件负对数。
故条件律的三项 KL 或信息各有相同上端，(R23) 系数严格正，迫使三项同时取等。
条件下用旧密度比或条件律自己的密度比算期望，相差至多事件负对数的固定倍，
把联合和各边缘的对数比逐一展开、用 KL 投影即可。
若 (R25) 有某个固定偏差尾的负对数没有正的线性下界，
沿相应子列对此尾条件化即矛盾。各对数比的负部期望至多 \(1/e\)，加上均值收敛得一范收敛。
特别，对任何 (R1) 中公共质量达到最优指数的字典，把其最大公共部分归一，
即满足 \(\tau=1\) 的本结论。这也给 (C7) 对应支撑线的有限标号取等律。

在临界速率 \(\rho=c_D\) 时，若 (R21) 中 \(d=i=0\)，
仍有 (R25) 的三个极限 \(0,0,c_D\) 和相同尾结论。
在事件负对数为 \(o(\mathcal N)\) 的任一条件律中，前两项继续为 \(o(\mathcal N)\)。
对固定的 \(s>0,\lambda>0\) 用 (D3)，取下极限后先让 \(\lambda\to\infty\)
再让 \(s\downarrow0\)，给第三项下端 \(c_D\)。其余证明同上。

## 5　短格步分支

为使本页不受 \(b\ge y_N^{2P}\) 限制，余下列可直接用 \(j=N,t=b\)，
只取原片，宽度零，无需 (R5)；(R6) 左端为零。
\(1\le b<y_N^{2P}\)，仍取 \(T\asymp b y_N^\alpha\)，\(h\) 同 TILT §1；
\(h\gg b^3 T y_N^{C_0+1}\)。
用 [SHORT (47)](../physical-seam100/SHORT.md) 及
[BRIDGE (22)](../../2026-12-13/physical-source98/BRIDGE.md) 的原格单片谱，
仅需 \(T/b,h/b\to\infty\)，不需要低频近似中 \(t\ge y^P\) 的条件。
(R12) 的传递估计取 \(M_l=I,\ \kappa=\min(\rho,1)\)，见
[DUAL §四](../physical-repeataudit100/DUAL.md)。
原格没有气体，条件 Taylor 比较直接成立；(R4) 仅需顶层单面。
其余证明原样适用。固定 \(b\) 时所有 \(\langle\cdot\rangle,c_D\)
换为同一格点版本。
