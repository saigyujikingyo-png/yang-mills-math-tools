# 盒内平滑截断的两种力方向

本页沿用 [GAUGE](GAUGE.md) 的小 Coulomb 框架，锚点 \(z\) 取所求的中心边或中心面基点，\(W_z=I\)。原周期格、作用与方向均按 [SHELL](../bulk-soft59/SHELL.md)。盒半宽 \(C_J R\) 对所选固定整数 \(J\) 足够大，所有改变的边及接触面均严格在盒内。\(a\) 为框架边距上端，\(aR\log^2(2R)\ll1\)。在 \(\Omega_a\) 中作确定性估计，\(\ell=\log(2R)\)。延零时再乘 [GAUGE (167)](GAUGE.md) 的截断。

## 1　标量势、精确的误差形式和修正

以下 \(G=(-\Delta)^{-1}\) 是无限格标量 Green 核，逐分量使用，所有支撑不绕周期。令 \(\chi_j\) 是以 \(z\) 为中心的确定光滑截断，在半宽 \((2+4j)R\) 内为一，半宽 \((3+4j)R\) 外为零，差分按 \(R\) 缩放。取 Lie 代数单位颜色 \(T\)。按两种需要，设置 \(t=2\) 或 \(3\)，这里 \(t\) 表核的衰减幂。
\[
 \begin{array}{ll}
 t=2:& H^0=\chi_0 G e_{z,\rm edge} T,\qquad X=\langle T,A_{z,\rm edge}\rangle ,\\[2mm]
 t=3:& H^0=\chi_0 G d^* e_{z,\rm face} T,\qquad X=\langle T,F_{z,\rm face}\rangle .
 \end{array}                                                       \tag{171}
\]
\(H^0\) 是一上链。后者的 \(X\) 为目标原面在原框架的固定实坐标，因为 \(W_z=I\)。以下 \(z\) 在核中可省略边或面方向。

对任意盒内 Lie 值一上链 \(K\)，定义
\[
       \mathcal B(K)_f=(dK)_f
                -\sum_{e\in f}\epsilon_{fe}\operatorname{Ad}_{V_{\rm pre}} K_e .
\]
前缀与方向按 [SHELL §4](../bulk-soft59/SHELL.md)，反向边前缀含该反向边本身。\(\epsilon_{fe}\) 是旋度符号。令
\[
   H^{j+1}=\chi_{j+1}G d^* \mathcal B(H^j)\quad (0\le j<J),\qquad
   H^{\rm tot}=\sum_{j=0}^J H^j,\qquad
           y_e=\operatorname{Ad}_{W_x^{-1}} H^{\rm tot}_e,\quad Y=(y_e)_e .
                                                                    \tag{172}
\]
最后的 \(Y\) 以原正边的左乘方向表示。对标量作用的变分可把框架固定在当前点，有精确等式
\[
  YS=\langle dH^0,F\rangle
       -\sum_{j=0}^{J-1}\langle\mathcal B(H^j)-dH^{j+1},F\rangle
       -\langle\mathcal B(H^J),F\rangle.                            \tag{173}
\]
系数的场依赖尚未求导，下一节单独计算。支撑附近的原面全在盒内，因此 (173) 没有漏去接触盒外的作用项。

## 2　次数和截断费用

写 \(\rho=aR\)，\(U_s(x)=(1+|x|_\infty)^{-s}\)，所有常数可依 \(J\)。有
\[
 \begin{split}
 |H^0_e|&\le C U_t(e-z),\qquad
                   |(dH^0)_f|\le C U_{t+1}(f-z),\\
 |H^j_e|&\le C_J\rho^j U_t(e-z),\qquad
             |\mathcal B(H^j)_f|\le C_J a\rho^j U_t(f-z),\\
 |H^j_e|&\le C_J a\rho^{j-1} U_{t-1}(e-z),\qquad
 |(dH^j)_f|\le C_J a\rho^{j-1}\ell U_t(f-z)\quad(j\ge1).
 \end{split}                                                       \tag{174}
\]
第一行由 [shell_flux](../../../../scalar/shell_flux.md) 的 Fourier 核界。前缀旋转与一之差至多 \(Ca\)。卷积核 \(Gd^*\) 为 \(O(U_3)\)，其一阶差分为 \(O(U_4)\)。在固定倍 \(R\) 盒内 \(U_3*U_t\le C U_{t-1}\)，\(U_4*U_t\le C\ell U_t\)，按两奇点附近及其余二进环求和。以 (172) 递推得 (174)，其中截断差分多出的 \(R^{-1}U_{t-1}\) 也被 \(C U_t\) 控制。

因为 \(d^*d Gd^*=d^*\)，
\[
 \left\|d^*(\mathcal B(H^j)-dH^{j+1})\right\|_{\ell^1}
                                 \le C_J a\rho^j R^{3-t}.         \tag{175}
\]
左侧只在截断 \(\chi_{j+1}\) 的过渡环及有界格数的邻域可能非零。该环距 \(\mathcal B(H^j)\) 支撑至少 \(cR\)，该源一范数至多 \(C_J a\rho^j R^{4-t}\)。在此环，\(G d^*\) 及其一、二阶差分的核至多 \(CR^{-3},CR^{-4},CR^{-5}\)，截断作用后仍保持这三个阶。故逐点上端为 \(C_J a\rho^j R^{-1-t}\)，求和得 (175)。

由精确面元展开 \(|F_f-(dA)_f|\le C a^2,\ |F_f|\le Ca\)。在 (173) 的中间各项，对 \(dA\) 用 (175)，对余项用 (174) 的一范数。单项上端为
\[
           C_J a^2\rho^j R^{3-t}
                       + C_J a^3\rho^j\ell R^{4-t}.
\]
最后未再修正的一项上端为 \(C_J a^2\rho^J R^{4-t}\)。首项的 \(F-dA\) 部分上端 \(C a^2\ell R^{3-t}\)。以下取 \(J\) 使 \(R\rho^J\le C\)。由这些估计得
\[
                 |YS-\langle dH^0,dA\rangle|
                               \le C_J a^2\ell R^{3-t}.           \tag{176}
\]

对 \(t=2\)，因 \(d_0^* A=0\) 且 \(H^0\) 严格支撑于盒内，
\[
 \langle dH^0,dA\rangle=\langle-\Delta H^0,A\rangle=X+\langle b,A\rangle ,
 \qquad |b_e|\le C R^{-4},\quad |\nabla b_e|\le C R^{-5}.           \tag{177}
\]
\(b\) 支撑于距 \(z\) 约 \(R\) 的过渡环。该式在自由盒中将 \(d_0d_0^*\) 加回不改变配对，随后可用内部标量 Laplace。若轴向直段上 \(A\) 的所有部分和至多 \(s_0\)，沿边方向 Abel 求和给 \(|\langle b,A\rangle|\le C s_0/R\)。确实 \(O(R^3)\) 条线的端值加总变差各为 \(O(R^{-4})\)。

对 \(t=3\)，由截断的二阶差分，[SHELL (108)](../bulk-soft59/SHELL.md) 给
\(\|d^*(e_{z,\rm face}T-dH^0)\|_1\le C/R\)。故
\[
                       |X-YS|\le C_J(a/R+a^2\ell).                 \tag{178}
\]
这里连主面自身的 \(F-dA\) 余量也已计入。未使用自由盒投影的壁上方向。

## 3　方向导数和散度

对全部原边颜色 \(i\) 取坐标导数，\(T_i\) 为 [GAUGE (165)](GAUGE.md) 的相应搬运色。以下估计是确定性的，
\[
 \begin{split}
       |\operatorname{div}Y|&\le C_J a R^{4-t},\\
       |YX|&\le C_J \qquad(t=2),\\
       \|y\|_{\ell^2}&\le C_J,\qquad
       \|Dy\|_{\rm HS}\le C_J\sqrt{\ell}\qquad(t=3).
 \end{split}                                                       \tag{179}
\]
给出逐项证明。写 \(K=U_3{\bf1}_{|\cdot|\le C_JR}\)，有限偏移与有限种取向不再逐次标出。用 (165)–(166)，有
\[
   |\partial_i V_e|\le C M_i(e),\qquad
        M_i(e)=K(e-i)+a K(z-i),\qquad
           |\xi_{i,x}|\le C[K(x-i)+K(z-i)].
\]
这里 \(a U_2\le C K\) 在所用盒内成立。特别对 \(t=2\)，
\[
     |YX|\le C_J\sum_i U_2(i-z)[K(z-i)+a K(z-i)]\le C_J.
\]

先冻结输入 \(H^j\) 本身只对 \(\mathcal B\) 的框架前缀求导，所得记作 \(B_i^j=(\partial_i^{(V)}\mathcal B)(H^j)\)。有
\[
 \begin{split}
  |B_i^j(f)|&\le C_J \rho^j U_t(f-z) M_i(f),\\
  |\langle T_i,B_i^j(f)\rangle|
      &\le C_J a\rho^j U_t(f-z)
                 [U_2(f-i)+K(z-i)] .                              \tag{180}
 \end{split}
\]
这是 (166) 对前缀的结论。主项为与 \(T_i\) 的交换子，和 \(T_i\) 的内积精确为零，输入颜色任意。对总导数的其余部分使用
\(\partial_i \mathcal B(H^j)=B_i^j+\mathcal B(\partial_i H^j)\)。
由于 \(H^0\) 为常量，展开 (172) 可得
\[
        |\partial_i H^j_e|
         \le C_J\sum_{d=1}^j a^{d-1}
               \sum_f K^{*d}(e-f) U_t(f-z) M_i(f).                \tag{181}
\]
其中 \(d\) 是被求导前缀到输出之间的 Green 核个数。每个未求导的 \(\mathcal B\) 付 \(Ca\)，(180) 的 \(\rho\) 因子已放宽为一。有限次卷积可以把固定格数偏移并入 \(K\) 的常数和截断半径。

对 (181) 取 \(i\) 的二范数，\(\sum_i M_i(f)^2\le C\)，
\(K*U_t\le C U_{t-1}\)，\(K*U_{t-1}\le C R U_{t-1}\) 在 \(t=3\) 时成立，故对该情形
\[
              \left(\sum_i|\partial_i H^j_e|^2\right)^{1/2}
                           \le C_J U_2(e-z).
\]
恢复 \(y_e\) 还须加 \(-[\xi_{i,x},H_e^{\rm tot}]\) 的旋转项，其对 \(i\) 的二范数至多 \(C_J U_3(e-z)\)。再对 \(e\) 取二范数，得 (179) 末行。

对散度，按原边左乘的正交基展开，有
\[
   \operatorname{div}Y=
        \sum_i\big\langle T_i,\partial_i H^{\rm tot}_{e(i)}
                           -[\xi_{i,s_i},H^{\rm tot}_{e(i)}]\big\rangle .
\]
\(e(i)\) 为该导数的原边。交换子首项由 (165) 抵消，余量求和至多 \(C_J a R^{4-t}\)。在 \(\partial_i H^j_{e(i)}\) 中，若 \(d=1\)，求导的是最后一个 \(\mathcal B\)，其余映射只有确定的标量核与截断，故可用 (180) 的第二行。对每个 \(f\)，
\(\sum_i K(i-f)[U_2(f-i)+K(z-i)]\le C\)，得到 \(C_J a R^{4-t}\)。若 \(d\ge2\)，直接用 (181)。此时
\[
    \sum_i K^{*d}(i-f)M_i(f)
        \le C \|K^{*(d+1)}\|_\infty\le C_J R^{d-2}.
\]
最后一界来自 \(\|K^{*3}\|_\infty\le C\) 和 \(\|K\|_1\le C_J R\)。于是 \(a^{d-1}R^{d-2}\le a\)，得到 (179) 第一行。由此，同色抵消只需用于最后一层和原输出框架自身，内部各层可取绝对值。

## 4　中心面接触项

在 \(t=3\) 时，按 [PROJECTION (160)](PROJECTION.md) 的冻结二阶导数定义，有
\[
 \left|2YX-\mathcal H_Y-\tfrac12\right|
            \le C_J\big(R^{-4}+a^2\ell+aR^{-3}\big).               \tag{182}
\]
写 \(H^{\rm tot}=H^0+D\)。由 (174)，\(|D_e|\le C_J a U_2(e-z)\)，故 \(\|D\|_2\le C_J a\sqrt\ell\)。在 \(X\) 处的颜色是原固定颜色，故计算 \(YX\) 可冻结当前框架，无目标框架旋转项。

先在当前 \(V\) 与单位连接之间作比较。对主方向 \(H^0\) 的所有分量均为同一 \(T\) 的实倍数。[RECTANGLE (130)](../bulk-soft59/RECTANGLE.md) 的逐面计算对本页 \(\max|V-I|\le a\) 给
\[
 |Y^0X-\langle e_z T,dH^0\rangle|\le Ca^2,\qquad
 |\mathcal H_{Y^0}-\|dH^0\|_2^2|\le C a^2\|H^0\|_2^2 .
\]
\(e_z\) 指主面。包含 \(D\) 的一次导数误差至多 \(C a\max_{e\in z}|D_e|\)，二阶交叉项的误差至多
\(C a\|H^0\|_2\|D\|_2\)，二阶纯 \(D\) 项按 \(C\|D\|_2^2\) 控制，均由固定面矩阵乘积的有界导数得到。在单位连接，线性交叉为
\[
      2\langle d^*(e_z T-dH^0),D\rangle ,
\]
其支撑距 \(z\) 至少 \(cR\)，一范数 \(O(R^{-1})\) 配 \(O(aR^{-2})\) 给 \(O(aR^{-3})\)。纯主项由无限格投影对角及截断能量平方误差给
\(2\langle e_zT,dH^0\rangle-\|dH^0\|_2^2=1/2+O(R^{-4})\)，见 [SHELL (108)](../bulk-soft59/SHELL.md)。合并即得 (182)。
