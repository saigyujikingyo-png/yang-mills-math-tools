# 全能量处的正、负谱配对

沿用 [FOLD (B22)–(B23)](FOLD.md) 的 \(\mathcal B,\ell_0,E\)。令 \(T=\mathcal B/\ell_0\)。保留物理 Gauss 投影及中心扇区。在未标记 Wilson 核之外，允许 [CENSOR 第 1 节](../spatial-centre79/CENSOR.md) 的同度量比较核，包括局部提升支的停用和 [FOLD](FOLD.md) 所述大步标记。正核一词仅表示逐点非负。\(O_*(h^a)\) 允许乘 \(L,1+|\log h|\) 的固定多项式。

取不同的两个中心特征 \(\chi_0,\chi_1\)，置
\(\chi=\chi_1/\chi_0\)，按 [SUPPORT (B15)](SUPPORT.md) 选 \(i_*\)。独立固定符号 \(\epsilon=\pm1\)，将两扇区中 \(\epsilon T\) 的**正值**分开按非增次序列为 \(p_j,q_j\)，自 \(j=0\) 起，有限尾补零，全零对略去。置 \(w_j=-\log\max(p_j,q_j)\)。则
\[
 \boxed{\qquad
       |p_j-q_j|\le
        \exp\left(\frac{-S_*(E+w_j)+O_*(h^{7/10})}{h}\right).
 \qquad}                                                           \tag{B24}
\]
符号 \(\epsilon=-1\) 使局部停用后的负谱也能逐对处理。当 \(L\) 的增长快于任意对数幂时，不能仅因负谱是 \(O_*(h^{49/25})\) 就断言它小于 \(e^{-\max U_*}\)。

## 1　整张谱子空间的加权质量

\(T\) 的范数等于一，因为逐点非负的实对称核在取绝对值时控制任意二次型的模，且最大值可由平凡物理扇区达到。后一点亦可将非负首向量对紧群作用平均。令
\(W_*=1+\max_i\max U_i\)。只须处理 \(0\le w=w_j\le W_*\)，再高时 (B24) 右端可取至少一。

固定 \(i\in{\cal I}_\chi\)，令 \(\phi=a(s_X)\) 为 (B20) 在该轴的权，\(\mathcal A=\{\phi>0\}\)。对 \(\epsilon T\) 的归一特征向量 \(f\) 及其特征值 \(\lambda\ge e^{-w}\)，设 \(F=e^{\phi/h}f\)。在全边表示中 \(T\) 本身与 Gauss 投影对易，故物理特征方程仍为全边方程。取实部得到
\[
 \lambda\|F\|^2
  =\epsilon\operatorname{Re}\langle F,
                 e^{\phi/h}T e^{-\phi/h}F\rangle
  \le \langle |F|,\,K |F|\rangle,\qquad
       K(X,Y)=T(X,Y)\cosh((\phi(X)-\phi(Y))/h).
\]
由 (B23)，\(\|1_{\mathcal A}K1_{\mathcal A}\|\le e^{-w-c h^{7/10}}\)。其余项只用
\(\|1_{\mathcal A^c}F\|\le1\) 及 \(\|K\|\le e^{O_*(1)}\)，后者由 (B22) 证明中的全域行界。写 \(y=\|1_{\mathcal A}F\|\)，得
\[
    c' h^{7/10}e^{-w} y^2\le e^{O_*(1)}(1+2y).
\]
因 \(w\le W_*\le 1+CV\)，可得 \(\|F\|\le e^{O_*(1)}\)。

全表二步迹 \(\|T\|_{\rm HS}^2\le\exp(O_*(1))\)，由原电归一 \(z\asymp h^{\dim G}\)、非负价格、标记后仍有正比例的余价和 \(\ell_0\ge e^{-CV}\) 即得。在此处及下文，全表迹上控投影后两步迹。阈值以上的谱子空间维数因此至多
\(e^{2w}\|T\|_{\rm HS}^2\le e^{O_*(1)}\)。由 Cauchy，对任一该子空间单位向量都有
\[
                      \|e^{\phi/h} f\|\le e^{O_*(1)} .             \tag{B25}
\]
各轴独立应用此界，不要求多个权的乘积也有相同控制。

## 2　相位跳变和极小极大

用 (B16) 选取每轴使 \(\bar u_z\) 最小的中心 \(z_i(X)\)，即使最小值超过 \(\pi\) 也照选。当并列时，在并列者中按
\(z^{-1}\operatorname{Tr}g_0(X)\) 的实部和虚部排序选最大者，\(z\) 读作单位复数。迹非零时这些数两两不同。迹为零在全表 Haar 下为零测，因为基圈为 Haar 元且迹模平方为不恒零的解析函数。故所得函数规范不变，几乎处处满足
\(z_i(\xi X)=\xi_i z_i(X)\)，其中 \(\xi\in Z(SU(N))^3\) 按中心缝作用。

若 \(z_i(X)=A\ne B=z_i(Y)\)，由 (B2) 逐圈求和，
\(\bar u_B(X)\ge\pi\)，\(\bar u_A(Y)\ge\pi\)。故由 Lipschitz 性有
\[
  s_X,s_Y\ge\pi-P\operatorname{dist}(X,Y),\qquad
  \phi(X)+\phi(Y)\ge 2a(\pi)-P\operatorname{dist}(X,Y).             \tag{B26}
\]
此结论不要求两端磁场小。

从第 \(j\) 值较大的一侧取前 \(j+1\) 维谱子空间。乘以
\(D(X)=\prod_{i\in{\cal I}_\chi}\overline{\chi_i(z_i(X))}\)
或其共轭把它等距地送到另一扇区，方向按 [RETURN 第 2 节](../small-coulomb79/RETURN.md) 的特征约定。一个单位向量的 Rayleigh 商变化的绝对值至多
\[
       2\sum_{i\in{\cal I}_\chi}
          \iint_{z_i(X)\ne z_i(Y)}
              T(X,Y)|f(X)||f(Y)|\,dX\,dY .
\]
分别用该轴的 (B25) 及 (B26)。核
\(T(X,Y)e^{P\operatorname{dist}(X,Y)/h}\)
由电价吸收距离后，行列和都至多 \(e^{O_*(1)}\)。故每项至多
\(e^{O_*(1)}e^{-2a(\pi)/h}\)。
用 (B21)、(B15)，再用极小极大，得 (B24)。若扣完误差的下端仍为正，另一侧一定也有至少 \(j+1\) 个正值。若为非正，补零约定已经给出 (B24)。相同论证适用于 \(-T\)，因全过程只在取绝对值后使用核的逐点非负。

## 3　任意格步的正扭转上端

取 \(\chi_0=1,\ \chi_1=\chi\ne1\)。用 [TWIST (12)](../spatial-clock77/TWIST.md) 在整数 \(n\ge2\) 处的真实路径积分
\[
 Z_\chi(\mathcal B)=\operatorname{Tr}
 \left(\big[P_{\bf1}-(P_\chi+P_{\bar\chi})/2\big]\Pi\mathcal B^n\right),
 \qquad Z_0(\mathcal B)=\operatorname{Tr}(P_{\bf1}\Pi\mathcal B^n).
\]
这里 \(P_\chi\) 是中心特征投影，\(\Pi\) 是站点 Gauss 投影。末缝系数 \(1-\operatorname{Re}\chi(\xi)\ge0\)，故 \(Z_\chi\ge0\)。实核给共轭扇区等谱，于是 \(Z_\chi/\ell_0^n\) 等于两扇区的归一迹差。对正、负两表分别按 (B24) 配对，负表另乘 \((-1)^n\)。令
\[
        I_\chi(u)=\min_{q\ge E}\{S_*(q)+(q-E)u\}.
\]
则
\[
 \boxed{\qquad
 0\le Z_\chi(\mathcal B)/\ell_0^n
         \le n\exp\left(\frac{-I_\chi(nh)+O_*(h^{7/10})}{h}\right).
 \qquad}                                                           \tag{B27}
\]
事实上 \(w_j\le W_*\) 的总项数至多 \(e^{O_*(1)}\)，且
\[
  |p_j^n-q_j^n|\le n e^{-(n-1)w_j}|p_j-q_j|
       \le n e^{W_*}\exp\left(\frac{-I_\chi(nh)+O_*(h^{7/10})}{h}\right).
\]
其余项用二步迹乘 \(e^{-(n-2)W_*}\)，并以 \(q=\max U_*\) 得 \(I_\chi(u)\le u W_*\)。这证明 (B27)，余项与 \(n\) 无关。对未标记的真实 Wilson 核，谱非负给 \(Z_0\ge\ell_0^n\)，故同一上端控制 \(Z_\chi/Z_0\)。对于一般停用核或标记核，这一步只使用分母 \(\ell_0^n\)。

由 (B14)，\(S_*(q)\) 对 \(q\) 凸，在 \(nh\ge T_*(E)\) 时有 \(I_\chi(nh)=S_*(E)\)。此处仍为作用上端所需的实能量 \(E\)。要在分裂本身的相对精度上使用接近 \(T_*(0)\) 的时间，还要用 [CORE](CORE.md) 补回半单中心化子真空。
