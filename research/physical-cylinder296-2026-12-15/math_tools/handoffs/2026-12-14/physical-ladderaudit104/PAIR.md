# 两只短圆的首指数比较

沿用 [原 PAIR](../physical-ladder104/PAIR.md) 与 [本卷 (A3)](README.md) 的定义。固定任意两根旁观轴 \(Y,Z\)。设
\[
 \eta^2=\max(U_4,U_8),\qquad A_4=g(4),\qquad G=g(8).
\]
对任意固定 \(0<d<1/2\)，记
\[
        \omega_d=\frac2\pi\arccos(1-d/2),\qquad
        0<r<\frac{\omega_d}{2(1+\omega_d)} .
\]
则 \(\eta\) 充分小时
\[
 \boxed{\quad A_4\le C\eta,\qquad
        G\le d\max\{A_4,\eta^{1/(1-r)}\}.\quad}                     \tag{B1}
\]
常数和起效阈值可以依赖 \(d,r\)，对旁观轴、热秩和间距一致。例如
\[
 G\le \tfrac1{32}\max\{A_4,\eta^{20/19}\},
 \qquad G\le \tfrac1{60}\max\{A_4,\eta^{1000/963}\}.
\]
第二个界保留原误差幂。又可对 \(0<\eta\) 取 \(L_0=\log(1/\eta)\)，得到
\[
              G\le C\eta\left(\frac{\log L_0}{L_0}\right)^2 .
                                                                    \tag{B2}
\]
特别是 \(A_4\ge c\eta\) 时，\(G/A_4=O_c((\log L_0/L_0)^2)\)。若 \(A_4\) 可以远小于 \(\eta\)，以上未证明其比值一致趋零。\(A_4=0\) 时由压力比较直接得 \(G=0\)。

## 1　补齐任意固定个二幂列

两处拟合分别给 \(m_a,b_a,\sigma_a=g(a)-2\log b_a\)，\(a=4,8\)。由 [本卷 §1](README.md) 的单截面证明，面积减法后每个固定时间 \(t\ge1\) 的迹为
\(e^{t\sigma_a}[m_a+O_t(\eta^2)]\)。保留半移也一样。普通换轴使用 \(8\times4\) 和 \(4\times8\)，带半移换轴使用 \(4\times4\) 和 \(2\times8\)。取对数，后式乘二减前式，得到
\[
 |\log(m_4/m_8)|\le C\eta^2(1/m_4+1/m_8).
\]
先得比值位于 \([1/2,2]\)，于是 \(|m_4-m_8|=O(\eta^2)<1\)。写共同值 \(m\)。代回得 \(m|\sigma_4-\sigma_8/2|\le C\eta^2\)。因 \(G\le A_4/2,\ 1\le b_a\le1+\eta\)，得 \(A_4\le C\eta\)。这也处理 \(\eta=0\)。

在以下固定二幂列上，用 \(\eta\) 代替 (A4) 的 \(\epsilon\)。令 \(R_x(t)=\sum_i e^{t(g(x)-E_i(x))}\)。刚才的两列已给
\[
 R_x(t)=e^{t x\sigma_4/4}[m+O_t(\eta^2)],\quad x=4,8.
\]
由 (A6)，半移亏量 \(D_4^{(2)}(v)=O_v(\eta^2)\) 对每个固定 \(v\ge4\) 成立。因非负逐项加热，\(D_x^{(2)}(v)\le 2[D_4^{(2)}(v)/2]^{x/4}\) 于 \(x\ge4\)。若已有上式的 \(x\) 列，则
\[
 R_{2x}(v/2)= R_x(v)-D_x^{(2)}(v)+D_{v/2}^{(2)}(2x)
            =e^{v x\sigma_4/4}[m+O_{x,v}(\eta^2)]
                      \qquad(v\ge8).
\]
末项也从 \(D_4^{(2)}(2x)\) 加热。三点识别给每个固定二幂倍数 \(x\) 在时间 4 的真实尾界、共同斜率、前部计数及全零标记。这一步甚至不需动用跨空间的根比较。于是对任何固定二幂 \(q\)，在 \(T=4,8\) 上都有 (A4)–(A6)，只需 \(v\ge v_*=4q\)。下文的 \(D\) 均用这个 \(q\)。

## 2　拉普拉斯积分在一条直线上的上端

设 \(A\ge A_4,\ L=\log(1/A)\to\infty,\ \eta\le A^{1-r}\)，其中 \(0\le r<1/2\)。给任意固定 \(S>2\)，有
\[
 \Psi(z)=A\int_{v_*}^{\infty}e^{-Azv}D_8(v)\,dv,\qquad
 \sup_{\Re z=S}|\Psi(z)|\le \exp\{(4r-1+o(1))L\}.                 \tag{B3}
\]
取 \(0<c<1-2r\)，使 \((S-1)c>1-2r\)。在 \(v_*\le v\le c L/A\)，(A6) 给
\(D_4(v)\le C A^{2-2r} v^2 e^{Av}\)。可直接用 (A8) 的 \(p=2r+c\)。更精确地，(A9) 成立后，按其证明对 \(Q\asymp v\) 再用一次 (A7)，得
\[
                M_4(v)\le C[D_4(v)/v+ A^{10}]
\]
在这个区间去掉下方固定紧段后成立。可在反演时跳过所有 \(4k<v_*\) 的层。起步的固定紧段用 \(M_4\le D_4/c_q\)，加大常数即可覆盖。现在
\[
 D_8(v)\le D_4(v)M_4(v)
       \le C\{ A^{4-4r}v^3 e^{2Av}+A^{10}D_4(v)\}.
\]
代入积分，换 \(y=Av\) 得所需上端。余下 \(v>cL/A\) 时直接用 \(M_4(v)\le e^{4g(v)}\le e^{4A}\)。该段至多 \(C(1+L^2)e^{[2r-(S-1)c]L}\)。所有常数可依赖固定的 \(q,c,S\)，没有用到完整迹的大小。

## 3　只在直线上积分的检验

取 \(T=8\) 的两列，记
\[
   \lambda_i=\mu_i/A,\quad \theta_i=\nu_i/A,\quad
   a=m^{-1}\sum_{i\le m}\theta_i,\quad y=G/A,\quad H=y/q^2 .
\]
于是 \(0\le y\le1/2,\ \lambda_1=y,\ \theta_i\le H,\ a\le H\)。定义
\[
 F(z)=\frac2\pi\arccos\!\left(1-\frac{z-H}{S-H}\right),\quad
 W(z)=\frac{e^{z-H}}{(S+1-z)^6}
       \frac{(z-a)^2}{1+a^2}\,[1+\cosh(\beta L F(z))].
\]
\(F\) 在切去 \((-\infty,H]\) 的左半平面 \(\Re z\le S\) 取主支。由 \(\Re\cos(u+iv)=\cos u\cosh v\)，有 \(0\le\Re F\le1\)，边界直线上等于 1。切口两沿互为相反的纯虚值，\(H\) 处是平方根支，故 \(\cosh(\beta L F)\) 延拓过整条切口。实轴 \(x<S\) 上 \(W\ge0\)，且在 \(x\le H\) 上方括号介于 0 和 2。直线上
\[
                   |W(S+it)|\le C e^{\beta L}(1+|t|)^{-4}.
\]
这里 \(a\) 可以任意负，除以 \(1+a^2\) 保持一致性。直接有
\[
 \frac{1}{2\pi i}\int_{S-i\infty}^{S+i\infty}
                W(z)e^{A v_* z}\Psi(z)\,dz
   =\sum_i W(\lambda_i)-\sum_i\chi_i W(\theta_i).                    \tag{B4}
\]
确实先在直线上把 \(e^{A v_* z}\Psi(z)\) 展成分母 \(z-\lambda_i,z-\theta_i\) 的两列，各自分子为 \(e^{A v_*\lambda_i},e^{A v_*\theta_i}\)。正时间迹有限且分母绝对值至少 \(S-1/2\)，可先固定表逐项积分。对每项左闭合，\(W\) 在左半平面有一致的四次有理衰减乘 \(C e^{\beta L}e^{\Re z}\)，大半圆消失。该换序只需有限性，(B3) 才用到对表一致的界。

在 \(\theta\) 列前部用 (A4) 和均值最小化平方偏差，尾部用
\(\theta_i-H\le-E_i(8q)/(qA)\) 及时间 4 的真实尾界。于是
\[
 \sum_i W(\theta_i)\le C\eta^2/A^2 .
\]
对 \(0<y\le1/2,\ a\le y/q^2\)，有 \((y-a)^2/(1+a^2)\ge c_q y^2\)。第一列只留一项，得到
\[
    c_q y^2 e^{\beta L F(y)}
       \le C\eta^2/A^2+\exp\{(4r-1+\beta+o(1))L\}.                \tag{B5}
\]

## 4　选参数

对于 (B1)，取 \(A=\max(A_4,\eta^{1/(1-r)})\)。若 \(y\ge d\)，则
\[
 F(y)\ge \frac2\pi\arccos\!\left(1-\frac{d(1-q^{-2})}{S}\right).
\]
先取 \(2r/\omega_d<\beta<1-2r\)。再固定充分大二幂 \(q\) 与充分接近 2 的 \(S>2\)，使 \(\beta F(y)>2r\) 有固定余量。(B5) 矛盾。具体数值的严格比较见 [check.py](check.py)。

对于 (B2)，可取 \(A=C_0\eta\)，\(C_0\ge1\) 足够大，\(r=0,\ S=3,\ q=2,\ \beta=1/2\)。此时 \(F(y)\ge c\sqrt y\)，故 \(y^2 e^{c' L\sqrt y}\le C\)。若 \(y\ge(C_1\log L/L)^2\)，取 \(C_1\) 充分大即矛盾。全程只加热同一空间的真实编号和换轴，没有按 \(m=1\) 处理共同真空。
