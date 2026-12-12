# 固定体积下的形状常数与严格极小

用 [PAIR (1164)](PAIR.md) 的 \(\mathcal E_\alpha\)，其中 \(\alpha_i=L_i/L,\ L=\max_i L_i\)。本页另记
\[
  M=V^{1/3},\qquad s_i=L_i/M,\quad \prod_i s_i=1,\qquad
  \vartheta(t)=\sum_{k\in\mathbb Z}e^{-\pi t k^2},\quad
  \Theta_s(t)=\prod_i\vartheta(t/s_i^2).
\]
本页 \(s_i\) 专指正比例，不用作正弦。设 \(\gamma\) 为 Euler 常数，定义
\[
\begin{split}
 P_1&=Z_0=\langle D^{-1}\rangle_4,\qquad
 P_2=\lim_{m\downarrow0}
        \left[\langle (D+m^2)^{-2}\rangle_4+\frac{\log(m^2)}{16\pi^2}\right],\\
 \mathcal S(s)&=-\frac23+
       \int_1^\infty\left[t^{1/2}(\Theta_s(t)-1)
                 +t^{-1}(\Theta_{1/s}(t)-1)\right]dt .
\end{split}                                                        \tag{1167}
\]
\(1/s\) 为逐轴倒数。\(P_1,P_2\) 按 [Lüscher–Weisz (B.1)–(B.4)](https://arxiv.org/pdf/hep-lat/9505011#page=29) 归一。两份积分在任何正比例紧集上与各阶形状导数一起指数收敛。则
\[
 \boxed{\qquad
   \mathcal E_\alpha=P_2+
       \frac{\gamma-\log(4\pi)+\mathcal S(s)+2\log(M/L)}{16\pi^2}.
 \qquad}                                                           \tag{1168}
\]
等价地以几何平均周期 \(M\) 扣对数，在全部三对上
\[
 W_{ij}=\frac{11C}{24\pi^2}\log M+\mathcal W(s)+O_{A,G,\rho}(L^{-2}),
 \qquad
 \mathcal W(s)=\frac{R_\rho}4+C\left[
    \frac{5P_1}{36}-\frac1{16}+\frac{11P_2}3+
      \frac{11(\gamma-\log(4\pi)+\mathcal S(s))}{48\pi^2}\right].
                                                                    \tag{1169}
\]
这里 \(W_{ij}\) 的定义始终先提净完全对称伴随四次迹。

## 1　以相同质量作连续扣除

写 \(F_m(p)=-g'(u+m^2)\)，其三维环面积分为 \(\langle(D+m^2)^{-2}\rangle_4\)。在 \(\mathbb R^3\) 中用
\[
     B_m(p)=\frac1{2\sqrt\pi}\int_1^\infty
                         \tau^{1/2}e^{-\tau(|p|^2+m^2)}\,d\tau .
\]
令 \(\mathscr P B_m\) 表 \(2\pi\) 周期化，所有非零像在原点附近光滑且一致指数求和。小球内有
\[
 B_m(p)=\frac14(|p|^2+m^2)^{-3/2}+O(1),\quad
 F_m(p)-\mathscr P B_m(p)=O((|p|^2+m^2)^{-1/2}).
\]
第二式由 \(u=|p|^2+O(|p|^4)\) 和 \(-g'(a)=1/(4a^{3/2})+O(a^{-1/2})\)。大球外无奇性。故差在 \(m\downarrow0\) 可积收敛。在 \(m=0\) 差的前三阶导数由 \(C_j|p|^{-1-j}\) 控制。对连续扣除项先作三维 Gaussian 积分给
\[
  \langle\mathscr P B_m\rangle_3
   =\frac1{16\pi^2}\int_1^\infty e^{-\tau m^2}\,\frac{d\tau}{\tau}
   =\frac{-\log m^2-\gamma+o(1)}{16\pi^2}.
\]
末式也可对 \(\int_{m^2}^\infty e^{-t}\log t\,dt\) 分部积分，由 \(\Gamma'(1)=-\gamma\) 得出。因此 \(P_2\) 存在，且
\[
   \langle F_0-\mathscr P B_0\rangle_3=P_2+\frac{\gamma}{16\pi^2}.
\]
由 [第 73 轮 ANGULAR (1135)](../small-shape73/ANGULAR.md) 的可积部分，差的去零格和除 \(V\) 与此值相差 \(O_A(L^{-2})\)。

## 2　取回非零整数动量

周期化的 \(B_0\) 在删去整个普通零模后求和，和下式只相差原点的非零周期像之和除 \(V\)，为 \(O(V^{-1})\)。在右侧用 \(t=4\pi\tau/M^2\)，有
\[
 \frac1V\sum_{k\in\mathbb Z^3\setminus0}
          B_0(2\pi(k_i/L_i)_i)
       =\frac1{16\pi^2}\int_{4\pi/M^2}^\infty
                               t^{1/2}(\Theta_s(t)-1)\,dt.
\]
Poisson 公式为 \(\Theta_s(t)=t^{-3/2}\Theta_{1/s}(1/t)\)，使用了 \(\prod_i s_i=1\)。积分从 1 处分开，小端提出 \(t^{-1}\) 后再反演，得到
\[
  \int_{4\pi/M^2}^\infty t^{1/2}(\Theta_s-1)\,dt
       =2\log M-\log(4\pi)+\mathcal S(s)+O_A(M^{-3}).
\]
小端的 \(-t^{1/2}\) 给 \(-2/3\)，反演后的尾为指数小。与上一节的积分合并并减 \(\log L/(8\pi^2)\)，即得 (1168) 和 (1169)。若要把 (1168) 看成全部实形状上的恒等式，可先对正有理比例沿整倍数取极限，再用 (1136) 的形状连续性延拓。

## 3　唯一极小和曲率

令 \(y_i=\log s_i\)，\(\sum_i y_i=0\)。则
\[
 \boxed{\quad
  y\longmapsto \mathcal S(e^y)\text{ 在该平面上处处具有正定 Hessian},
    \qquad
  \mathcal S(s)-\mathcal S(1,1,1)\asymp_A\sum_i(\log s_i)^2
       \quad(\max_i s_i/\min_i s_i\le A).
 \quad}                                                           \tag{1170}
\]
因此以几何平均边长扣除对数的 \(\mathcal W\) 在全部长方体中唯一由立方取得最小值。这只比较 (1159) 的共同系数。完全对称四次势和慢模回返仍依赖形状，不能据此给整个谱隙判极小。

为证，设 \(\phi(r)=\log\vartheta(e^r)\)。Poisson 公式给 \(\phi(r)=-r/2+\phi(-r)\)。在 \(r\ge0\) 处，置 \(a=\pi e^r\)，对 \(n\in\mathbb Z\) 赋概率比例 \(e^{-a n^2}\)，\(X=n^2\)。
\[
   \phi''(r)=a^2\operatorname{Var}X-a\mathbb E X
      \ \ge\ a\mathbb E X\,[a(1-\mathbb E X)-1]>0 .
\]
这里 \(X^2\ge X\)，且 \(0<\mathbb E X\le2\sum_{n\ge1}n^2 20^{-n}<1/2\)。故对全部 \(r\) 均有正二阶导。对每个固定 \(t>0\)，
\(\log\Theta_s(t)=\sum_i\phi(\log t-2y_i)\) 和反比例那份的 Hessian 都正定。指数化后仍然正定，按 (1167) 的两份正权积分即可。由置换对称性，\(y=0\) 为约束驻点，紧集上的 Hessian 上下端给出 (1170)。特别，若 \(\sum_i v_i=0\)，在立方处有显式二阶导
\[
 \frac{d^2}{dr^2}\mathcal S(e^{rv})\Big|_{r=0}
    =4|v|^2\int_1^\infty (t^{1/2}+t^{-1})
          \vartheta(t)^3\phi''(\log t)\,dt>0 \quad(v\ne0).
\]
