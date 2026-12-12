# 一般群的常值扭转轨道与反例

[CORE (B34)–(B36)](CORE.md) 对 \(SU(N)\) 成立。以下给出同一结论直接换成任意单连通紧简单群时的反例，最小例子是 \(Sp(2)=\operatorname{Spin}(5)\)。反例使用固定的 \(16\times4\times4\) 空间和真实 Wilson 价。即使令 \(nh\to(5/4)T\)，扭转迹也比 \(n\) 倍真分裂大一个指数因子。

## 1　常值轨道给真实路径下端

固定空间周期和任一固定忠实酉表示。\(B_h\) 取 [TRANSFER (1002)](../small-flat71/TRANSFER.md) 的全边转移，电归一在每边只取一次。令 \(\lambda_0\) 为首值，\(\Lambda=e^{-F_0}\)，用
\(\lambda_0/\Lambda\to1\)，见 [REDUCE (12)](../spatial-shape72/REDUCE.md)。
指定轴 \(i\) 上有一个中心元 \(z\)，且
\[
      \chi_i(z)\ne1,\qquad
      g\in G,\qquad z g\ \text{与}\ g\ \text{共轭}.
\]
令 \(\theta_\alpha\) 为 \(\operatorname{Ad}_g\) 在复化李代数上的全部本征角，按复重数计，置
\[
       \mathcal U_i(g)=\sum_\alpha\Phi_i(\theta_\alpha).
\]
其中零角无贡献。若 \(nh\to u\in(0,\infty)\)，则 [TWIST (12)](../spatial-clock77/TWIST.md) 的物理扭转积分满足
\[
     \boxed{\quad
       \limsup_{h\downarrow0}
                   -h\log\frac{Z_\chi(B_h)}{Z_0(B_h)}
                               \ \le\ u\,\mathcal U_i(g).
     \quad}                                                         \tag{B38}
\]

**真高斯极限。** 在第 \(i\) 轴同一条周期接缝上，每条过缝边取值 \(g\)，其他边取一，得到平坦表 \(A\)。记 \(D=3V\dim G\)，\(C_A\) 为完整磁面弦在 \(A\) 的右平凡化微分。对固定 \(R\) 和
\(\xi,\eta\in\mathbb R^D,\ |\xi|,|\eta|\le R\)，以 \(X=e^{h\xi}A,\ Y=e^{h\eta}A\) 表示两端。在两端各乘概率 Haar 的坐标密度平方根后，核一致趋于
\[
  K_A(\xi,\eta)=(2\pi)^{-D/2}
        \exp\left[-\frac{|\xi-\eta|^2}{2}
                       -\frac{\|C_A\xi\|^2+\|C_A\eta\|^2}{4}\right].
                                                                    \tag{B39}
\]
确实电价二次首项是 \(|\xi-\eta|^2/2\)，端点磁价各有一半。每边 Haar 密度为 \(j_G h^{\dim G}(1+o_R(1))\)，电分母为 \(j_G(2\pi h^2)^{\dim G/2}(1+o(1))\)，给出所示常数。

在全空间上，(B39) 的范数为
\[
     \exp[-\tfrac12\operatorname{Tr}\omega(C_A^*C_A)]
                                    =\Lambda e^{-\mathcal U_i(g)}.  \tag{B40}
\]
对正本征值 \(a\)，一维核用正高斯 \(\exp(-\sqrt{a+a^2/4}\,x^2/2)\) 配方，得到本征值 \(\exp(-\omega(a)/2)\)，同一正函数的 Schur 检验给上端。对零值是范数一的普通高斯卷积，可取日益宽的归一盒函数逼近。从而可用非负、有界、紧支函数逼近整个范数。核里保留全部规方向，零向不另收体积常数。为核对第二个等号，三个协变平移在 \(A\) 上对易。每个颜色和动量块中，\(C_A\) 是向量
\((e^{\mathrm i(p_j+\delta_{ij}\theta_\alpha/L_i)}-1)_{j=1}^3\)
的外乘，平方的本征值为零及该向量长度平方两份。向量为零时三份都是零。复化不改变实频率迹，故两份相同频率恰好抵消前面的二分之一，得 (B40)。

**末缝和 Gauss 投影。** 固定任意 \(\varepsilon>0\)，由 (B39)–(B40) 先选足够大的固定 \(R\)，再取 \(h\) 充分小。在
\(D_h=\{\operatorname{dist}(X,A)\le Rh\}\)
上有非负单位向量 \(f_h\)，满足
\[
   \|f_h\|_\infty\le C_R h^{-D/2},\qquad
     \langle f_h,B_h f_h\rangle\ge
                    \Lambda\exp(-\mathcal U_i(g)-\varepsilon).
\]
这里将固定紧支近极值函数按上述酉换元搬回即可。真 Wilson 核为半正定，因电因子的实迹内积为 Gram 核，取指数由幂级数和逐点乘积保持半正定，端点磁乘子作双侧共轭。故 \(B_D=1_{D_h}B_h1_{D_h}\) 也半正定。由逐点非负及谱测度 Jensen，
\[
  \langle 1_{D_h},B_D^{\,n-1}1_{D_h}\rangle
       \ \ge\ C_R^{-2}h^D
                         \langle f_h,B_h f_h\rangle^{n-1}.         \tag{B41}
\]

在 \(Z_\chi\) 的非负路径积分中只取指定轴乘 \(z\) 的那一缝，记为 \(\xi_z\)，其系数严格正。因 \(zg\) 和 \(g\) 共轭，存在固定的常站点规变 \(k\) 使 \(k\cdot(\xi_z A)=A\)。对末缝积分中的全体站点规变，限制在 \(k\) 的半径 \(h\) 邻域，概率至少 \(c h^{V\dim G}\)。对 \(X_1,X_n\in D_h\)，这时末步
\(B_h(X_n,k'\cdot(\xi_z X_1))\)
至少 \(e^{-C_R}\)，因两端距同一平坦表至多 \(C_R h\)，电分母不超过一。必要时把中心和规变同时取逆。前 \(n-1\) 步由 (B41) 下控。由全表二步迹及 \(\|B_h\|=\lambda_0\)，有
\(Z_0(B_h)\le\lambda_0^{n-2}\exp(O_L(1+|\log h|))\)。
固定 \(R\) 后，所有体积因子只付 \(O_{L,R}(h(1+|\log h|))\) 的作用。取极限再令 \(\varepsilon\) 下降到零，得 (B38)。该下端保留原末缝积分，不需要整条路径在规商上有一个无奇性的坐标图。

## 2　长轴系数和一个显式有限盒

取被检测轴长度 \(m\)，横向两轴均为四。定义
\[
      F(t)=\frac{t(2\pi-t)}{2\pi},\qquad 0\le t\le2\pi .
\]
则
\[
 \boxed{\quad
  (1-e^{-\pi m})F(t)\le m\Phi_i(t)
         \le(1+13/m^2+15\pi m e^{-m})F(t).
 \quad}                                                            \tag{B42}
\]
证明用 [SHAPE (P3)](../small-coulomb76/SHAPE.md) 的正 Fourier 和。对每个谐波 \(j\ge1\)，令 \(a=mj\)。横向零模的辅助角积分去掉 \(1/\pi\) 后为
\(\int_0^\pi e^{-a r(x)}dx\)，其中
\(r(x)=2\operatorname{arsinh}(\sin(x/2))\)。
在此段有
\[
    c x\le r(x)\le x,\qquad
                0\le x-r(x)\le x^3/12,\qquad c=\sqrt2/\pi .
\]
前者用 \(\sin(x/2)\ge x/\pi\) 和 \(\operatorname{arsinh} y\ge y/\sqrt2\) 于 \(0\le y\le1\)。后者分别用 \(\sin y,\operatorname{arsinh} y\ge y-y^3/6\)。故积分至少为 \((1-e^{-\pi a})/a\)，至多为
\[
     \frac1a+\frac a{12}\int_0^\infty x^3e^{-acx}dx
                   =\frac1a+\frac{\pi^4}{8a^3}
                   \le\frac1a+\frac{13}{a^3}.
\]
其余十五个横向模的 Laplace 本征值均至少为二，故色散至少为 \(\operatorname{arcosh}2>1\)，各积分至多 \(\pi e^{-a}\)。将每个 \(1/a\) 项代入正和，恰得
\[
        \frac2\pi\sum_{j=1}^\infty\frac{1-\cos(jt)}{j^2}
                                      =F(t).
\]
该等式也可逐次分部积分求右端的 Fourier 系数。各谐波的相对误差在 \(a\ge m\ge4\) 上由首项控制，证得 (B42)。当 \(m\ge16\) 时由 \(e>2,\ \pi<22/7\) 得
\[
             \tfrac{15}{16} F\ \le\ m\Phi_i
                         \le\ \tfrac{17}{16} F .                   \tag{B43}
\]

对一个非平凡中心步，令其标记为 \(J\)，\(b=|J|\)，\(Q=C_{\rm ad}b^2\)。用 [SLOPES (A8)](../small-coulomb79/SLOPES.md) 的直路零能作用 \(S\) 和时间 \(T\)，即以 \(l=\sqrt V b/m=4b/\sqrt m\) 及 \(U=Q\Phi_i\) 代入 (B9)。由 (B42)，
\[
 \begin{split}
       S&=\frac{2b\pi^{5/2}\sqrt Q}{m}(1+O(m^{-2})),\\
       T&=\frac{4b\pi^{3/2}}{\sqrt Q}(1+O(m^{-2})),\qquad
       \frac ST=\frac{Q\pi}{2m}(1+O(m^{-2})).
 \end{split}                                                       \tag{B44}
\]
确实 \(\int_0^{2\pi}\sqrt{t(2\pi-t)}dt=\pi^3/2\)，倒根积分为 \(\pi\)。特别 \(m\ge16\) 时 (B43) 对分子取下端、分母取上端，给 \(S/T\ge(15/16)Q F(\pi)/m\)。以下先选一个这样的固定盒，再令 \(h\downarrow0\)，不必交换两个极限。

## 3　辛群与奇正交群的单连通覆盖

选 \(G=Sp(r)\)，即保持四元数 Hermitian 型的紧群，\(r\ge2\) 为偶数。取任一固定忠实表示，如复 \(2r\) 维基本表示。中心为 \(\{1,-1\}\)，只令第 \(i\) 轴特征非平凡。按 [ORBITS](../small-bridge79/ORBITS.md) 的 \(C_r\) 坐标，根为
\(\pm2e_a,\ \pm e_a\pm e_b\ (a<b)\)，
\(J=(1/2,\ldots,1/2)\)。故 \(Q=2r+r(r-1)=r(r+1)\)。取
\[
             g=\operatorname{diag}_{\mathbb H}
                               (I_{r/2},-I_{r/2}).
\]
互换两块将 \(g\) 共轭到 \(-g\)。伴随角中只有跨块的四种符号根给 \(\pi\)，故
\[
   \mathcal U_i(g)=r^2\Phi_i(\pi),\qquad
       \frac S{T\mathcal U_i(g)}
           \ge \frac{15(r+1)}{17 r}\quad(m\ge16),\qquad
       \lim_{m\to\infty}\frac S{T\mathcal U_i(g)}=1+\frac1r .        \tag{B45}
\]
对 \(r=2,\ m=16\)，该下端为 \(45/34>5/4\)。群的等距坐标随表示而变，弧元在 \(S/T\) 中消去。

具体取 \(n=\lceil5T/(4h)\rceil\)。只有一个非单位中心元且只检测该轴，所以 [RETURN (A27)](../small-coulomb79/RETURN.md) 给
\(\liminf -h\log(n\delta_\chi)\ge S\)，其中
\(\delta_\chi=-\log(\lambda_\chi/\lambda_0)\)。结合 (B38)，得到
\[
  \boxed{\quad
  \liminf_{h\downarrow0}h\log
       \left(\frac{Z_\chi(B_h)/Z_0(B_h)}{n\delta_\chi}\right)
      \ \ge\ S-\tfrac54 T\mathcal U_i(g)
      \ \ge\ S/18>0 .
  \quad}                                                            \tag{B46}
\]
在 \(Sp(2)\) 中，\(g\) 到最近中心的距离除以 \(b\) 为 \(\sqrt2\pi\)，却有 \(\mathcal U_i(g)=4\Phi_i(\pi)<6\Phi_i(\pi)\)。于是 (B10) 的径向下端在此处已经失效，(B46) 进一步说明相应读出时间的物理结论本身失效。

同样，对 \(G=\operatorname{Spin}(2r+1),\ r\ge2\)，在 \(B_r\) 坐标中取 \(J=e_1,\ Q=4r-2\)。根为 \(\pm e_a,\ \pm e_a\pm e_b\)。令 \(g\) 的角为 \((\pi,\ldots,\pi)\)。第一角反号是 Weyl 变换，使角差为 \(-2\pi e_1\)，即乘非单位中心元。只有短根给非零角，故
\[
       \mathcal U_i(g)=2r\,\Phi_i(\pi),\qquad
               \lim_{m\to\infty}\frac S{T\mathcal U_i(g)}
                                             =2-\frac1r .          \tag{B47}
\]
固定 \(m\ge16\) 的下端为 \((15/17)(2-1/r)\ge45/34\)，所以 (B46) 也成立。这里要使用覆盖群的忠实表示。更一般地，任取 \(1<c<2\)，先选 \(r\) 使 \(2-1/r>c\)，再取充分大的固定 \(m\)，则 \(nh\to cT\) 仍有严格的指数分离。故在所有单连通紧简单群上，单用一个统一的小于二的倍数乘直路时间不能保证恢复扭转迹的相对精度。本文不声称倍数二充分。
