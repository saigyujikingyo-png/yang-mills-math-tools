# 不对易旋转在真实 Wilson 电层中的二阶表示

本页用[二维经典 \(O(n)\) 稿的旋转换元](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/build/sections/rotation.tex#L126-L186)
作为出发点。把位点旋转改成端片上的协变旋转，直接保留真实电核。
式 (E1)、(E2)、(E5) 可在磁权存在时用。(E3)–(E4) 只给独立电通道的价格。
[FLAT](FLAT.md) 在可算的平坦背景上求出最小价格，并给二维与三维的差别。

## 1　协变换元

在任意定向简单图上用紧连通矩阵群 \(G\)、归一实迹 \(p\)
和 [MAGNETIC](MAGNETIC.md) 的度量。固定一片空间链接 \(U\)，另一片记作 \(Y\)。
允许钉住一部分时间键 \(g_x\)，余下的按 Haar 积分。写
\[
 K(U,Y)=\int\prod_{e=(x,y)}
    k(U_e g_yY_e^{-1}g_x^{-1})\,dg,\quad
        k(Z)=e^{\beta p(Z)}/\int e^{\beta p}.
\]
所有时间键都积分时就是单层 Wilson 电核，未乘两端磁半权。
钉边只供单独对照，钉住的值也可任意。以 \(K_U(A)=K((e^{A_e}U_e)_e,Y)\)
取平凡扰动处的实导数。记 \(T_e=\operatorname{Ad}_{U_e}\)。
位点势 \(F,G'\) 在钉点取零。定义
\[
 (\partial F)_e=T_eF_y-F_x,\qquad
 \mathcal A(F,G')_e=\tfrac12([F_x,T_eG'_y]+[G'_x,T_e F_y]).
\]
用 \(g_x^{\rm old}=e^{-F_x}g_x^{\rm new}\) 得
\(K_U(\partial F)=K_U(B)\)，
\(e^{B_e}=e^{F_x}e^{T_eF_y-F_x}e^{-T_e F_y}\)。
按二阶相乘有 \(B_e=\tfrac12[F_x,T_e F_y]+O(|F|^3)\)。因此
\[
 DK_U[\partial F]=0,\qquad
 \boxed{\quad DK_U[\mathcal A(F,G')]=D^2K_U[\partial F,\partial G'].\quad} \tag{E1}
\]
没有把非平坦的 \(U_e\) 替换成单位。用同一方向两次再极化即可。
对一张对称实位点矩阵 \(H=\sum_i\lambda_i F_iF_i^*\)，令
\[
 \mathcal A H=\sum_i\lambda_i\mathcal A(F_i,F_i),\qquad
 B=\partial H\partial^*.
\]
向量 \(a=\mathcal A H+\partial f\) 的响应为 \(D^2K_U:B\)。
所有系数可按起点片预选，在求导时固定。
由于 \(\mathcal A H\) 只读矩阵在每条边上的两个非对角块，
图无重边、无钉且李代数为半单时，任意边源都能表示。
具体地用支撑在两个端点的 \(F,G'\) 造单边括号，再作线性组合。
阿贝尔李代数上只能覆盖纯梯度。

## 2　逐个给定两端的约束

令 \(s=D\log K_U\) 在边空间表示。
以 \(Z_e=U_e g_yY_e^{-1}g_x^{-1}\)，
\(S_e(h)=\beta p(h Z_e)\) 为未积分得分，
\(J_e(h,h)=\beta p(h^2 Z_e)\) 为对数密度二阶导数。
这里对一般矩阵 \(p\) 仍表示归一实迹。给 \(U,Y\) 按真实有权时间键积分，记期望 \(E_g\)。
对任意实位点势 \(F\)，由 (E1)
\[
 \langle s,\mathcal A(F,F)\rangle
    =E_g\left[\left(\sum_e S_e((\partial F)_e)\right)^2
                          +\sum_e J_e((\partial F)_e,(\partial F)_e)\right]
    \ge -\beta\|\partial F\|^2 .                                  \tag{E2}
\]
因 \(h^2\) 半负定且 \(Z_e\) 酉，\(|p(h^2 Z_e)|\le\|h\|^2\)。
故每个真实电层的两个端点给
\(\partial^*s=0,\ \beta\partial^*\partial+\mathcal A^*s\succeq0\)。
这是可直接检验的**矩阵**约束。它是单侧的，
不能给任意不定 \(H\) 直接乘矩阵后取迹保持方向。
\(s\) 是只对电因子求导，另有磁力时不可把整个对数梯度代入。

## 3　无磁倾斜时的平方价格

固定 \(U\)，先按 Haar 取未钉的 \(g\)，再让 \(Z_e\) 独立按单边 \(k\) 取值，反解 \(Y_e\)。
\(Y\) 的归一密度为 \(K(U,Y)\)。在此联合律下
\[
  \int K(U,Y)\big(D_a\log K_U\big)^2\,dY
    \le E\langle B, SS^*+\operatorname{diag}J\rangle^2
    \le 2D\beta^2\|B\|_{\rm HS}^2,\qquad D=\dim G.                 \tag{E3}
\]
第一步按 (E1) 条件投影。每边 \(ES_e=0\)，\(E(S_eS_e^*+J_e)=0\)。
不同无序边对的非对角项相互正交，也与任一对角项正交。
归一卷积的二次导数给 \(E S_e(h)^2=-E J_e(h,h)\le\beta\|h\|^2\)。
故非对角总量至多 \(2\beta^2\sum_{e\ne f}\|B_{ef}\|_{\rm HS}^2\)。
对单位方向记 \(s_0=S_e(h),j_0=J_e(h,h)\)。
沿左不变 Haar 微分在 \(s_0^3\) 上分部，
\(E s_0^4=-3E s_0^2 j_0\le3\beta^2\)，
故 \(E(s_0^2+j_0)^2=E j_0^2+E s_0^4/3\le2\beta^2\)。
对 \(B_{ee}\) 取正交谱分解，用迹范数平方至多 \(D\) 倍 Hilbert–Schmidt 平方。

**基本 \(SU(2)\) 的精确未投影价。** 写 \(q=I_2(\beta)/I_1(\beta)\)，
\(a_2=\beta q,\ a_4=\beta^2-4a_2\)。
\[
 E\langle B, SS^*+\operatorname{diag}J\rangle^2=
 2a_2^2\sum_{e\ne f}\|B_{ef}\|_{\rm HS}^2
 +\sum_e\left[2a_4\|B_{ee}\|_{\rm HS}^2+a_2(\operatorname{tr}B_{ee})^2\right]. \tag{E4}
\]
\(S_e\) 为旋转对称三向量，\(J_e=jI\)，\(j=-\beta p(Z_e)\)。
单坐标有 \(E s_0^2=a_2\)，
\(E s_0^4=3a_4,\ E j s_0^2=-a_4\)。
确实，沿同一方向 \(D j=-s_0\)，在 \(j s_0\) 上分部得
\(E j^2=a_4+a_2\)，而 \(E j^2=\beta^2-3a_2\)。
四阶旋转矩极化给 (E4)。
所以 (E3) 中的 \(2D\beta^2\) 可换为
\(\max(2a_2^2,2\beta^2-5a_2)\)。

## 4　保留原同圆磁权和补弧

给定真实 \(U\)。把其它全部原权对 \(Y\) 的依赖记作 \(b_U(Y)\)，
可以包括未动的长补弧和两端磁权。只改变本层电因子，保持 \(b_U\) 固定。
令 \(Q(dY)\propto K(U,Y)b_U(Y)\,dY\)，并将 \(g\) 按原条件律补回，得 \(\widetilde Q\)。
给 \(a\) 的**任何**同源表示 \(a=\partial f+\mathcal A H\)，均有
\[
 \begin{split}
 Z_H&=\langle\partial H\partial^*,SS^*+\operatorname{diag}J\rangle ,\\
 E_{\widetilde Q}[Z_H\mid Y]&=D_a\log K_U,\qquad
 E_{\widetilde Q}[\langle S,a\rangle\mid Y]=D_a\log K_U,\\
 I_Q(a)&=\operatorname{Var}_Q(D_a\log K_U)
            \le\inf\operatorname{Var}_{\widetilde Q}
                \left(c_0\langle S,a\rangle+\sum_i c_i Z_{H_i}\right),
       \quad c_0+\sum_i c_i=1 .                                   \tag{E5}
 \end{split}
\]
这里 \(I_Q(a)\) 为只动这一层后重新归一的 Fisher 信息。
每个 \(H_i\) 都表示同一 \(a\)，可加任意真实条件均值为零的项。
将每个候选先减掉同一条件期望，右侧精确等于左端加剩余项的最小均方。
全交叉必须保留。给 \(U\) 后才优化时，需逐个 \(U\) 选可测系数。
一个更容易直接支付的上端用 \(\inf E_{\widetilde Q}(\cdots)^2\)，
不需要单独估计给 \(U\) 后的均值。
对多把输入可逐个保持线性，最优投影的费用用联合 Gram 和广义逆。
若另有 \(b_U\) 本身的方向变化，还需把该方向得分加到每一项并保留交乘。

(E5) 是由真实原链接计算的入口。此处 \(Z_e\) 的分布通常已经相关，
(E3)–(E4) 最后一项使用的独立性不成立。
若能按同一真实条件耦合证明残余交叉代价的上界，才可以把 (E1) 的廉价表示
用于物理读数。没有把未付的整片费用压成逐边乘积。
