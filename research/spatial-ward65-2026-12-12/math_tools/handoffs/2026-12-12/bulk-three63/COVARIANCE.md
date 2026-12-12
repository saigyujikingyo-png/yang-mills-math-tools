# 原场固定墙切片的单点协方差

取 [第 62 轮实际日历](../bulk-two62/CALENDAR.md) 的同一 Run，群、Haar、原 Wilson 律及局部规范沿用 [bulk-two62](../bulk-two62/README.md)。令 \(\beta\) 为原 Wilson 参数，\(\ell=\log(2+\beta)\)。本页只用原律。取四维原盒
\(D=\{1,\ldots,S\}^4\)，\(D^+=\{0,\ldots,S+1\}^4\)，
\(1\ll S\le \sqrt\beta\,\ell^{-6}\)。\(I_D\) 为至少一端在 \(D\) 内的全部原正边。给定其余的原边 \(\omega\)，固定外壳框架。内点 Lie 代数零延拓的前差分记 \(d_0\)，对 \(I_D\) 的边变化在墙上取零，面差分记 \(d\)。用
\[
 {\cal H}=\ker d_0^*,\qquad {\cal D}=d^*d|_{\cal H},\qquad
    K=\iota_{\cal H}{\cal D}^{-1}\iota_{\cal H}^*
\]
表示横截面以及它在全边上的零背景 Green 矩阵。此页 \(K\) 是矩阵，后文卷积次数会另用字母。

## 1　可用的外墙

用 [DIRICHLET (258)–(264)](../bulk-loop61/DIRICHLET.md)、[WALL (271)–(272)](../bulk-loop61/WALL.md)。设外壳小规参数 \(\alpha_0=C_0\ell^2/\sqrt\beta\)，取
\[
                     a=C_*\alpha_0\log(2+S)
                                \le C\ell^3/\sqrt\beta .
\]
若存在使外壳边小于 \(\alpha_0\) 的框架，用原有限维可测选取。称一份填写有裕度，若它在该框架下通过内点规范写成 \(U_e=e^{A_e}\)，
\(A\in{\cal H},\ \max_{e\in I_D}|A_e|<a/2\)。原外边上的小对数保持固定。由 [LOG (205)](../bulk-loop61/LOG.md) 与上述切片的确定性保证，取常数足够大，整盒无裕度概率至多 \(Ce^{-c\ell^2}\)。令外墙合格表示框架存在，且给定外边后无裕度的条件概率至多 \(e^{-c\ell^2/2}\)。Markov 给不合格墙的边缘概率至多 \(Ce^{-c\ell^2/2}\)。每次只对一个原盒作此判断。

在合格墙上，将真实条件律限制到整个 \(\max|A_e|<a\) 切片并归一，仍有
\[
       \mu\{\max|A_e|\ge a/2\}\le Ce^{-c'\ell^2},\qquad
    d\mu(A)\propto e^{-\Phi(A)}\,dA,\quad
             \Phi=\beta\mathscr S_\omega(e^A)-j(A),                 \tag{391}
\]
其中 \(\mathscr S_\omega\) 为所有含动边的原面作用，\(j\) 是 [DIRICHLET (261)](../bulk-loop61/DIRICHLET.md) 中单边 Haar 对数密度之和与 \(\log\det N(A)\) 之和。原条件概率积分对内点规范不变函数由此代表精确计算，也可按此代表抽所有后续轨道核。所有常数以下对每个合格墙统一。由 (264)，在整个闭切片 \(\Phi''\succeq\beta{\cal D}/2\)，故有
\[
   \operatorname{Var}_\mu f
        \le \frac{2}{\beta} E_\mu
          \left[\sup_{\substack{X\in{\cal H}\\\|dX\|_2\le1}}
                     |D_X f|^2\right] .                            \tag{392}
\]
可先沿 \({\cal D}^{1/2}\) 线性变坐标，再用 [ENTROPY (265)](../bulk-loop61/ENTROPY.md) 在凸域上的小参数展开。

## 2　单列的核界

写 \(U_j(x)=(1+|x|)^{-j}\)。标量核 \(K\) 在各颜色上按恒等延拓。对一个单位边坐标 \(e\)，令 \(Y=K e\)，允许在该边取任意单位颜色。则
\[
  |Y_f|\le C U_2(f-e),\quad |\nabla Y_f|\le C U_3(f-e),\qquad
      \|Y\|_2\le C\sqrt\ell,\qquad
            \|\nabla Y\|_{4/3}\le C\ell^{3/4}.                      \tag{393}
\]
\(\nabla\) 只计 [DIRICHLET (258)](../bulk-loop61/DIRICHLET.md) 中的差分。特别在纵向两端不计越墙差，横向保留到墙上零值的差。对每个 \(X\in{\cal H}\)，
\[
       \|\nabla X\|_2=\|dX\|_2,\quad
       \|X\|_4+S^{-1}\|X\|_2\le C\|dX\|_2 .
\]
验证时把 \(i\) 向边按中点坐标沿 \(i\) 方向在 \(0,S+1\) 偶反射，其余三个方向奇反射，延至边长 \(2(S+1)\) 的环面。每个正边恰有 \(2^4\) 个带号拷贝，墙上切向零值与奇反射相容。顶点各方向奇反射。前差分把这种顶点映到上述边空间，散度按相反方向相容，Hodge 二次型由 (258) 延拓成固定倍的周期差分平方和。所有边分量均无零模。四次范数由周期标量 Sobolev 和 (258) 得出，可用 [variance61 HODGE (9)](../variance61/HODGE.md)。在周期上，去掉梯度的逆算子乘子为
\[
    \lambda(\theta)^{-1}I-
                      D(\theta)D(\theta)^*/\lambda(\theta)^2,
 \quad D_j(\theta)=e^{i\theta_j}-1,\quad
                  \lambda(\theta)=\sum_j|D_j(\theta)|^2 .
\]
按边基点坐标使用，固定半步或一步的移位不影响估计。由 [PROJECTION §1](../bulk-box60/PROJECTION.md) 的二进壳估计，阶数 \(-2\) 及再作一次差分的核分别为 \(C U_2,C U_3\)。具体在 \(|\theta|\asymp h\) 壳，\(h\gtrsim 1/S\)，差分前后为 \(C_M h^{2+k}(1+h|x|)^{-M},\ k=0,1\)，加上周期像同阶的和，除原像外总计 \(O(S^{-2-k})\)。反射像的距离不小于原距离减固定常数。回到半周期盒取带号和即证 (393)。在横向墙上取邻差时，反射和在墙上的值为零，故同样的差分界成立。

## 3　换元项与混合二次变分

对未投影的单边变量，有
\[
          \max_e|\partial_e j(A)|\le C a,\qquad
                         |j''(A)[V,X]|\le C\|V\|_2\|X\|_2 .        \tag{394}
\]
第二项见 (262) 与极化。第一项对单边密度由取逆对称性。对行列式，置
\(G=(d_0^*d_0)^{-1}d_0^*\)，\(P(A)\) 如 (261)，\(B=P(A)-d_0\)，则其微分为
\[
              \operatorname{Tr}\big((I+G B)^{-1}G\,\partial_e P(A)\big).
\]
\(B\) 每行只在两端顶点有 \(O(a)\) 的系数，\(|G_{x f}|\le C U_3(x-f)\) 由 (259)。四维 \(\sum_z U_3(x-z)U_3(z-y)\le C U_2(x-y)\) 可分两端半距和其余倍距壳直接求和。在本盒 \(U_2\le C S U_3\)。故 Neumann 级数给
\[
    |((I+GB)^{-1}G)_{xf}|\le C U_3(x-f),\qquad
    |((I+GB)^{-1}G-G)_{xf}|\le C a U_2(x-f).
\]
首个扰动使用一次卷积的 \(U_2\)，后续项依 \(C a S<1/2\) 求和。\(\partial_e P\) 只读该边及两端点，系数与零点之差 \(O(a)\)。零点微分的迹为零，因为各颜色项是 Lie 括号的迹，或由共同共轭及半单性。只需上述近对角值即得 (394)。

取 \(Y=Ke\)，\(X\in{\cal H}\)。作用的混合误差满足
\[
 \begin{split}
  &\big|\mathscr S_\omega''(A)[Y,X]-\langle dY,dX\rangle\big|\\
  &\qquad\le C a\big(\|\nabla Y\|_{4/3}\|X\|_4
                                  +\|Y\|_2\|\nabla X\|_2\big)
                        +C a^2\|Y\|_2\|X\|_2 .                     \tag{395}
 \end{split}
\]
此处作用以边对数为坐标。四次及以上项由每面固定支撑直接给末项。三次项是
\(\tfrac12\sum_p\langle(dA)_p,\sum_{\nu<\mu}[A_{p,\nu},A_{p,\mu}]\rangle\)，
含符号的四条边沿面次序排列。这由 (263) 前的有序乘积及 Hermitian 与反 Hermitian 的正交性得到。混合变分中若差分已落在 \(Y\) 或 \(X\) 上，直接用 Hölder。若差分落在 \(A\)，先将括号中偏移到对侧的边值换回面基点，误差含一份 \(X\) 或 \(Y\) 的横差，且 \(|dA|\le Ca\)。留下的括号仅有
\([Y_i,X_j],[X_i,Y_j]\) 的固定倍数。对 \(dA\) 分部求和，将差分移到括号的两因子之一。面基点在 \(D\) 以外时，括号至少有一条切向边，其变分为零。越过 \(i\) 墙时，\(j\) 分量在墙上为零，故内侧乘积可用 \(i\) 分量的内侧值乘 \(j\) 分量的到墙横差估计，毋须 \(i\) 分量的纵向越界差。另一方向同理。按差分位置分别取 \(4/3,4\) 或 \(2,2\) 的 Hölder，即 (395)。

## 4　单点协方差的局部变化

令 \(\bar A=E_\mu A\)。对任意两个单位单边坐标含颜色，有
\[
 \boxed{\qquad
       |\beta\,\operatorname{Cov}_\mu(A_e,A_f)-K_{ef}|
                                   \le C a\ell .
 \qquad}                                                           \tag{396}
\]
证明写
\(R_e=\beta^{-1}D_Y\Phi-A_e,\ Y=Ke\)。
由于 \(Y\in{\cal H}\)，对任意 \(X\in{\cal H}\) 有
\(\langle dY,dX\rangle=X_e\)。由 (393)–(395)
\[
       |D_X R_e|\le
          C(a\ell+a^2S\sqrt\ell+\beta^{-1} S\sqrt\ell)\|dX\|_2
                                  \le C' a\ell\|dX\|_2 .
\]
故 (392) 给
\(\operatorname{Var} R_e\le C a^2\ell^2/\beta\)，
\(\operatorname{Var} A_f\le C/\beta\)。对 \(A_f-\bar A_f\) 沿 \(Y\) 在 (391) 分部积分，有
\[
       \beta E_\mu[(A_e+R_e)(A_f-\bar A_f)]
                              =K_{fe}+O(e^{-c''\ell^2}).
\]
严格地可乘所有单边的平滑球截断之积，模在 \(a/2\) 内为一，在 \(3a/4\) 外为零。有限盒的边数、截断导数、\(Y\) 及 \(\Phi'\) 至多固定 \(\beta\) 幂。由 (391) 被删去的项和截断导数项乘回这些幂后仍有上述上端。用 Cauchy 即证 (396)。同样沿任一确定方向 \(X\in{\cal H}\) 对常数分部积分，
\[
                  |E_\mu D_X\Phi|
                      \le C e^{-c''\ell^2}\|X\|_2 .                \tag{397}
\]
这里的 (396) 比仅按 (264) 取全盒相对误差多省去一份盒长。它对任意两根边均成立，但未宣称整个高维密度接近高斯。
