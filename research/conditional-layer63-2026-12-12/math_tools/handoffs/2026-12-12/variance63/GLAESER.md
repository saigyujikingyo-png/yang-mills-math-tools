# 两条带只错开两格步时的二次精度

本页使用[原圆的两带布局](../conditional-layer63/LAYOUT.md)及[平衡割线 (7)–(8)](../conditional-layer63/BOUND.md)。在这里所有时间均为物理单位，\(w,b,c,v\) 是正格距 \(a\) 的整数倍，
\[
     c=b+h,\qquad h>0,\qquad R=2w+b+c,\qquad
        \tau=2w+h,\qquad T=\tau+4v<R .
\]
令 \(h\le v\)。于是 \(b>2v\)。记 \(H_3,H_4\) 为原长 \(R\) 圆上两种带布局的三端片和四端片 Hellinger 距离，
\(J_R(R-T)=F(R-T)+F(R+T)-2F(R)\) 用相同空间、耦合和投影。则
\[
 \boxed{\qquad
 \frac{H_3^2}{h^2}\le\frac{H_4^2}{h^2}
     \le\frac{11}{v^2}\left(\exp[J_R(R-T)/2]-1\right) .
 \qquad}                                                          \tag{142}
\]
若 \(w,v\) 固定物理值，取 \(h=2a\) 时右侧没有发散的格距负幂。它比直接取 \(J_R(2b)\) 多需左右各 \(4v\) 的比较余量。粗于 \(h\) 的角度上界本身不推出 (142)。以下证明在有限格完成。

## 1　非负格点函数的二次估计

给定 \(g_i\ge0\) 在 \(i=b-v,b-v+a,\ldots,c+v\)。令
\(\nabla_a g_i=(g_{i+a}-g_i)/a\)，仅在所需点均存在处取差分。记
\[
 \delta=(g_c-g_b)/h,\quad M_2=\max_i|\nabla_a^2g_i|,\quad
       e=(g_b+g_c)/2-\sqrt{g_b g_c}.
\]
则有
\[
            0\le 2e\le h^2
                 \max\{M_2,|\delta|/(v+h/2)\}.                    \tag{143}
\]
实数序列可反向，故取 \(\delta\ge0\)。当 \(\delta=0\) 显然。若 \(t\in a\mathbb Z\cap[0,v]\)，比较 \([b-t,b]\) 与 \([b,c]\) 的平均一阶差，两段上的格点起点平均距离为 \((t+h)/2\)，故
\[
    g_b\ge t\delta-\tfrac12t(t+h) M_2,\qquad
    g_b+g_c\ge 2y\delta-(y^2-h^2/4)M_2,\quad y=t+h/2 .
\]
第一式还用到 \(g_{b-t}\ge0\)。若 \(M_2>0\) 且 \(\delta/M_2\le h/2\)，取 \(t=0\) 即得 \(g_b+g_c\ge\delta^2/M_2\)。若
\(h/2\le\delta/M_2\le v+h/2\)，取 \(y\) 为最靠近 \(\delta/M_2\) 的可用点，误差至多 \(a/2\le h/2\)，配平方后仍有该式。其余情况含 \(M_2=0\)，取 \(t=v\)，得 \(g_b+g_c\ge(v+h/2)\delta\)。最后用
\[
  2e=\frac{h^2\delta^2}{(\sqrt{g_b}+\sqrt{g_c})^2}
                     \le\frac{h^2\delta^2}{g_b+g_c}.
\]
这一步控制乘法中的平方根，不要求 \(g_i\) 有一致正下端。

## 2　所有差分使用同一能量中心

记 \(K_t=e^{-tH}\) 为归一转移的核，\(Z(t)=\operatorname{Tr}e^{-tH}\)，只在正谱上写能量。令
\[
 m=\frac{\log Z(R-T)-\log Z(R+T)}{2T},
 \quad C_t=e^{mt}K_t,\quad
 Z_*=e^{mR} Z(R),\quad
       g_i=C_i/\sqrt{Z_*},\quad \varepsilon=e^{J_R(R-T)/2}-1 .
\]
这里 \(g_i\) 在两端片的乘积 Haar 上作为实核向量。由热谱分布 \(\nu_R\) 与 \(x=E-m\) 得
\(E_{\nu_R} e^{T x}=E_{\nu_R}e^{-T x}=1+\varepsilon\)。
在第 1 节的整步区间，对 \(j=1,2,3\) 及一切合法起点
\[
 \begin{split}
 \|\nabla_a^j g_i\|_2^2
   &=E_{\nu_R}e^{(R-2i)x}
                        |(e^{-a x}-1)/a|^{2j}\\
   &\le E_{\nu_R}|x|^{2j}e^{(\tau+2v)|x|}
      \le \frac{c_j}{v^{2j}}\varepsilon,\qquad
              (c_1,c_2,c_3)=(1/2,3/4,9/2).
 \end{split}                                                       \tag{144}
\]
确实 \(R-2i\le\tau+2v\) 且 \(R-2(i+ja)\ge-(\tau+2v)\)。对 \(z=v|x|>0\)，用 \(T/v\ge4\) 得
\[
   \frac{z^{2j} e^{(\tau+2v)|x|}}{\cosh(Tx)-1}
       =\frac{2 z^{2j}e^{-2z}}{(1-e^{-T|x|})^2}
                 \le\frac12\left(\frac{z^j}{\sinh z}\right)^2.
\]
分别用 \(\sinh z\ge z,\ \sinh z\ge2z^2/\sqrt6,\ \sinh z\ge z^3/3\)。后两项由 \(z+z^3/6\) 及 \(z+z^3/6+z^5/120\) 的算几平均得到。零点用连续性。

从任一可用起点出发，对 \(q_i^2=(\nabla_a^2g_i)^2\) 取望远镜，逐点用
\(\max_i q_i^2\le q_{\rm first}^2+\sum_i|q_{i+a}-q_i||q_{i+a}+q_i|\)。
积分、Cauchy 及 (144) 给
\[
 \|M_2\|_2^2
     \le \frac{\varepsilon}{v^4}
         \left[c_2+2\frac{h+2v}{v}\sqrt{c_2c_3}\right].
\]
又 \(\delta\) 是一阶差的平均，故 \(\|\delta\|_2^2\le c_1\varepsilon/v^2\)。将 (143) 作用于逐点非负的核，得到
\[
  \|e\|_2\le \frac{h^2}{2v^2}
      \sqrt{c_1+c_2+6\sqrt{c_2c_3}}\sqrt{\varepsilon}.              \tag{145}
\]

## 3　回到四片的交叉

为明确归一，置
\[
 A=g_b,\quad B=g_c,\quad u=(A+B)/2,\quad d=A-B,\quad
 M=\sqrt{AB},\quad W=C_w\otimes C_w,\quad D=(W-I)u .
\]
此处 \(M\) 是逐点几何均值，\(e=u-M\)。对两种布局的真实核积分，
\(\langle A,WB\rangle=1\)，\(H_4^2=2-2\langle M,WM\rangle\)。对[原式 (8)](../conditional-layer63/BOUND.md) 保留 \(e\) 到最后，
\[
 \begin{split}
 H_4^2
 &=4\langle e,Wu\rangle-2\langle e,We\rangle
                         -\tfrac12\langle d,Wd\rangle\\
 &\le \|d\|_2^2+4\|e\|_2\|D\|_2 .
 \end{split}
\]
这里只用 \(W\succeq0\) 和 \(4ue\le d^2\)。两核为同一转移的幂，故
\[
 \|D\|_2^2
   =4 E_{\nu_R}\sinh^2(w x)\cosh^2(hx/2)
   \le 2 E_{\nu_R}[\cosh(\tau x)-1]\le 2(\tau/T)^2\varepsilon .
\]
再用 \(d=-h\delta\)、(145)，得到
\[
 H_4^2\le\frac{h^2}{v^2}\varepsilon
       \left[\frac12+2\sqrt2\,\frac{\tau}{T}
               \sqrt{\frac54+6\sqrt{27/8}}\right].
\]
方括号小于 11，三片边缘由数据处理即得 (142)。比较的右端经同一中心的割线平衡，常简并与线性项均已扣除。这里没有给出 \(J_R(R-T)\) 本身的物理上端。

