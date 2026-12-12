# 全部固定比例下的正交代表

在 [AXIAL (956)](AXIAL.md) 偶周期上，给任意 \(D>0\)，每张图取充分小正数 \(d_a\) 后按 [LIFT (964)](LIFT.md) 取有限名单。令 \(\epsilon=\tau\sqrt{m\ell}\)，\(f_b^2=\sum_{i<j}|I-P_{ij}(e^b)|^2\)，每种方向在一个格点计一次。对任意固定 \(B>0\)，除去原 Wilson 概率至多 \(\beta^{-D}\)，连接在名单中的某张图上经实际周期规变并提出 \(a_i\) 缝后有
\[
 \boxed{\begin{gathered}
     \widetilde U_i(x)=e^{y_i(x)} e^{b_i},\qquad
          b_i\in\mathfrak h,\quad l_i|b_i|\le d_a/2,\quad
          m^2 f_b\le C_a\epsilon,\\
     y\in E,\quad \|y\|_{8,\mathrm{av}}\le C_a\tau,\quad
          m\|\mathbf1_{0<\kappa<B/m}y\|_\infty\le C_{a,B}\epsilon,\\
      \mathcal A_{1/2}(y)\le C_a\epsilon,\qquad
                               \|y\|_\infty\le C_a\tau\sqrt\ell .
 \end{gathered}}                                                    \tag{967}
\]
常数还允许依漏失幂。\(B\) 可在前两行中除低频界外的所有常数选完后任取。其实低频界可用 \(C_a(1+B)^5\epsilon\)。图内可逆性和体积计算只需前两行，末行可在积分前丢弃。

## 1　不沿长路径延拓的规范方程

取 (964)–(966) 的 \(b^0,z\)。令顶点 \(k\in W\)，常值 \(c\in\mathfrak h^4\)，写 \(b=b^0+c\)。新顶点规变为 \(e^{k_x}\)，按提升取 \(w=x+\hat i\)。记 \(u=G_{b^0}k\)，逐边定义
\[
 \begin{split}
 y_i(x)
  &=\log\big(e^{k_x}e^{z_i(x)} e^{b_i^0}e^{-k_w} e^{-b_i^0-c_i}\big)\\
  &=\log\big(e^{k_x}e^{z_i(x)}e^{-k_x+u_i(x)} e^{b_i^0}e^{-b_i^0-c_i}\big)\\
  &=z_i(x)+u_i(x)-J_{b_i^0}c_i+R_i(x),\\
 J_d&=\int_0^1 e^{t\operatorname{ad}d}\,dt .
 \end{split}                                                        \tag{968}
\]
所有对数在单位附近取。对固定的 \(k_x,b_i^0\) 将第二行在 \(z,u,c=0\) 展开，得
\[
 R_i=(\operatorname{Ad}e^{k_x}-I)z_i+(J_{k_x}-I)u_i+\mathcal E_i,\qquad
    |\mathcal E_i|\le C(|z_i|+|u_i|+|c_i|)^2 .
\]
\(u\) 的导数是 \(e^{k_x}D\exp_{-k_x}\)，\(c\) 的导数是 \(-e^{b_i^0}D\exp_{-b_i^0}\)，故 \(J\) 的方向相同。余项对 \(z,u,c\) 的一阶导数相应降一阶，对 \(k_x\) 的导数保持二阶。\(J_{b_i^0}\) 保持 \(\mathfrak h\) 且可逆。

以 \(r=\|k\|_{1/2}+m|c|\) 计。记 \(\mathcal A=\mathcal A_{1/2}\)。在半径 \(r_*\) 的小球上，
\[
 \begin{split}
    \mathcal A(R)&\le C_a\ell(\epsilon+r_*)^2,\\
    \mathcal A(R-R')&\le C_a\ell(\epsilon+r_*)
                         (\|k-k'\|_{1/2}+m|c-c'|).                 \tag{969}
 \end{split}
\]
确实，由 [AXIAL (958)](AXIAL.md) 得 \(\mathcal A(u)\le C_a r_*\)，两个系数 \(\operatorname{Ad}e^k-I,J_k-I\) 的顶点半阶范数至多 \(C r_*\)，其差亦由相应 \(k\) 的差控制。这只用有限维光滑映射在小球的有界二阶导数。用 (958) 乘法得两项所需估计。二阶余项用 \(\mathcal A(\mathcal E)\le C_A m\|\mathcal E\|_\infty\) 和
\(\|z\|_\infty+\|u\|_\infty+|c|\le C_a(\epsilon+r_*)/\sqrt m\) 即可，差的估计同理。这里保留 \(k_x\) 为系数，若把 \(k_x,k_w\) 分别作二次余项会多出 \(m\)。

要求 \(G_0^* y=0,\ \pi_0y=0\) 等价于
\[
            k=-H_{b^0}(z+R),\qquad c=J_{b^0}^{-1}\pi_0(z+R).          \tag{970}
\]
这是因为 \(G_{b^0}k\) 无常值分量，而 \(G_0^*\) 消去常值。按 (958)、(959) 和 (969)，右端在 \(r_*=C'_a\epsilon\) 的闭球上为自映射且 Lipschitz 常数小于 \(1/2\)，先取足够大 \(C'_a\) 再用 \(\epsilon\ell=o(1)\)。不动点给实际周期规变和 \(\mathcal A(y)\le C_a\epsilon\)。由 (961) 得低频界。由 \(l_i|c_i|\le C_a\epsilon\)、(964) 及小常值下 \(|I-P_{ij}(e^b)|\le C|[b_i,b_j]|\)，得到 (967) 首行。

## 2　四维八次范数

本步利用 (962) 第二行，不能从 (967) 的逐点界直接去掉 \(\sqrt\ell\)。对二次幂 \(s\) 令 \(F_{ij,s}\) 为 \(y\) 沿提升中边长 \(s\) 方形的有向和。由 [SHELLS §1](../spatial-maxwell66/SHELLS.md) 的 Fourier 反演，有一组分频 \(y=\sum_s y_s\) 满足
\[
       \|y_s\|_{8,\mathrm{av}}\le
                    C_a s^{-1}\sum_{i<j}\|F_{ij,s}\|_{8,\mathrm{av}},
                \qquad 1\le s\le s_*:=2^{\lfloor\log_2m\rfloor}.       \tag{971}
\]
详言之，低通 \(\chi(p)\) 在 \(|p|\le1/2\) 为一、在 \(|p|\ge1\) 为零。取顶频 \(1-\chi(2p)\)，中间层 \(\chi(sp)-\chi(2sp)\)，底层 \(\chi(s_*p)\) 并光滑切去无非零动量的 \(|p|\le c_a/(2m)\) 邻域，过渡完成于 \(c_a/m\)。因 \(s_*\ge m/2\) 且比例固定，底层非零支撑满足 \(|p|\asymp_a 1/s_*\)。在第 \(s\) 层，方形符号等于
\(\prod_{h=i,j}(\sum_{n=0}^{s-1}e^{inp_h})\)
乘 \(y\) 的格旋度符号。两个因子模皆至少 \(c s\)，旋度在横向表上以 \(\kappa^{-1}\) 反演。因此反演乘子及第 \(j\) 阶导数至多 \(C_{a,j}s^{j-1}\)，支撑体积 \(O(s^{-4})\)。分部积分后核至多 \(C_{a,L}s^{-5}(1+|x|/s)^{-L}\)，扭转周期求和保留 \(\ell^1\) 上端 \(C_a/s\)，得到 (971)。该推导只要求 \(y\in E\)，没有要求小四次范数。

若 \(s\le\sqrt m\)，逐因子展开方形积，反向时先交换逆因子的次序。常值 \(b\) 的一次项消去，真实方形积减单位的一次项为 \(F_{ij,s}\)。二次余项由沿路各指数范数之和的平方控制，故
\[
    \|F_{ij,s}\|_{8,\mathrm{av}}\le
       \|D_{ij,s}\|_{8,\mathrm{av}}+C_a s^2(\tau\sqrt\ell+m^{-1})^2 .
\]
真实矩形可随起点被不同共轭，弦长保持。若 \(s>\sqrt m\)，直接沿四条轴用 (957)，得
\(\|F_{ij,s}\|_\infty\le C_a\epsilon\sqrt{s/m}\)。
将两段分别代入 (971)，由二进级数与 (962) 得
\[
 \begin{split}
   \|y\|_{8,\mathrm{av}}
      &\le C_a\left(\tau+
                \sqrt m\,(\tau\sqrt\ell+m^{-1})^2
                         +\epsilon m^{-3/4}\right)\\
      &= C_a\tau+o_{a,K}(\tau).
 \end{split}                                                        \tag{972}
\]
这里只对各层取三角不等式。短段的真实空间平均和长段的确定性轴和相互补足，避免在全部层上迭代含 \(m\tau\) 的二次不等式。由此完成 (967)。

## 3　使用范围

固定 \(A,K_\pm\) 时可取足够大的有限 \(B\)，再让 \(m\) 增加。比如 \(\delta_m=m^{-1/3}\) 最终严格大于 \(C_{a,B}\epsilon\)。把积分域放宽为
\[
  \|y\|_8<C_* N^{1/8}\tau,\qquad
                m\|\mathbf1_{0<\kappa<B/m}y\|_\infty<\delta_m         \tag{973}
\]
即覆盖 (967) 全部代表，只需先取 \(C_*\) 大于有限名单中八次范数的各常数。证明不要求在 (973) 每一点上有控制良好的轴和。未声称 \(A,K_+\) 同时随 \(m\) 任意增长时仍有同一组图和半径。旧小四次球的实际漏失见 [上一轮 (955)](../bulk-nine69/COVER.md)。
