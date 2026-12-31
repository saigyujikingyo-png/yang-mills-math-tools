# 末次翻转只读一个普通实角与有限个能量矩

沿 [F1–10](Moment.md) 的前件、限序与物理边界。这里把 [#312 累计式 (6)](../physical-angleshift312/Threshold.md) 先按频率门槛平滑积分，再只保留末次翻转的一道正弦。所需控制允许有指数多份根及很大的普通无缝迹。

## 1　高斯平均后的精确系数

沿 F4，\(L,u=L/q,S=2\kappa L,u'=\kappa u\)，取非负 \(h\in C_c^\infty((3/5,4/5))\)，积分为一。这里 \(h\) 是固定测试函数。对 \(K\ge e^{\delta'L}\)，本节在整段 \(B\in[3K/5,4K/5]\) **固定**
\[
 \sigma=\frac1{L\sqrt K},\qquad
 w=\frac{q}{2\pi\sigma K},\quad
 y_i=\frac{2\pi\sigma}q(B-l_i/2),\quad
 z_i=u'\sigma(d_i^G-vL),\qquad |v|\le V_0.
\]
这里 \(vL\) 用作统一能量分界，不随 \(B\) 移动。#312 (6) 的证明保持有效。具体地，\(L|z_i|=o(1)\) 于线性能窗，\(B L^2\sigma^2/q=O(1/L)\)，\(B L\sigma=o(L q/\sigma)\)，\(L^3\sigma=o(1/L)\)。其原口主值在移动载频时本就固定 \(\sigma\)。同一证明可把 \(\Delta\) 换为 \(Lq/(2\pi\sigma)\)，远项、短截面和侧边仍按任意预定的绝对精度删除。

记 \(d_i=d_i^G(S)\)，取足够大的固定 \(D\)，令
\[
 J=\{i:K\le l_i\le2K,\ |d_i|\le DL\},\qquad
 H(y,z)=\int_0^1 e^{b^2 z^2/2}\cos(bzy)\,db.
\]
在 #312 目标和中可用 \(J\) 代替原窗。新增的长向尾有 \(|y_i|>L\)，其高斯经非零总热权求和至多 \(e^{-cL^2}\)。低能下端来自 L12。需要扩大固定能量上窗时，先按半时热权选足够大的 \(D\)，遗漏任意指定指数精度仍可做到。

对 (6) 的实部乘 \(h(B/K)\,dB/K\) 积分。第一行的积分至少为 \(c W_F([K,\infty))-O(e^{-(A+1)L})\)。第二行的主项**精确**为
\[
 \frac{u' q}{\pi K} \sum_{i\in J}
 e^{-u'd_i}(d_i-vL)\sin(\pi l_i/q)\,
 \mathbb E\!\left[H(Y,z_i)h\!\left(\frac{l_i}{2K}+wY\right)\right],
                                                                  \tag{S1}
\]
\(Y\) 为标准正态。系数来自 \(dB=q\,dy_i/(2\pi\sigma)\)。代入高斯矩母函数，
\[
 \mathbb E[e^{rY}H(Y,z)]=e^{r^2/2}\frac{\sin(zr)}{zr}.
\]
因此任取固定整数 \(M\ge1\)，对 \(|z|\le1\) 有
\[
 \mathbb E[H(Y,z)h(b+wY)]
 =\sum_{r=0}^{M-1} w^{2r} h^{(2r)}(b)
     \sum_{m=0}^r
     \frac{(-1)^m z^{2m}}{2^{r-m}(r-m)!(2m+1)!}
       + O_{M,h}(w^{2M}).                                      \tag{S2}
\]
确实奇阶矩为零，\(|H|\le e^{1/2}\)，Taylor 到 \(2M-1\) 阶后取高斯绝对矩即得。S2 的常数项恰为一。若在逐标记相减之前删去 \(H-1\)，则一般没有这个精度。

## 2　普通端点的带符号检验

在 [F5](Moment.md) 先取 \(j=1\)，\(q_0=\lceil T/t\rceil\)，\(u_0=T/q_0\)。第一步只用 F4，第二步用 S1–2。第二步的参数为
\[
 L=S=2T,\qquad q=2q_0,\qquad u=u_0,\qquad s=u'=u_0/2.
\]
此处 \(s\) 专指输出热时间。第二步输出是普通口，物理位移为 \(S/(2q)=s\)。令
\[
 \begin{split}
 B_K&=\sum_{i\in J} e^{s\mu_i(2T)},\\
 B_{rm}(K,v)&=\left|\sum_{i\in J} e^{s\mu_i(2T)}
   (d_i/(2T)-v)^{2m+1}\sin(\pi l_i/(2q_0))
                h^{(2r)}(l_i/(2K))\right| .
 \end{split}
\]
这里 \(d_i=2b_ZT-\mu_i(2T)\)，\(l_i=k_i^Z(2T)\)。能量中心 \(v\) 可对每个 \(K\) 分别选取。按 S1–2，\(w^2\le CT^4/K\)，\(z_i^2=s^2 (d_i/(2T)-v)^2/K\)。两次恢复线性减法用 L3，源补时与 F5 相同。于是
\[
 \sum_{k_i(T)\ge K} e^{t\mu_i(T)}
 \le \frac{C_M T^4}{K^2}
  \left[\sum_{0\le m\le r<M}(T^4/K)^r K^{-m} B_{rm}(K,v)
               +(T^4/K)^M B_K\right]+e^{-A'T}.                 \tag{S3}
\]
绝对误差指数 \(A'\) 可先定，随之定 \(D\)。同一式适用于反射后的负尾。没有把有符号总和的误差改成相对误差。

**新门槛。** 取 \(0<\delta\le a\) 和固定 \(0<\rho<M\)。若每个二进尺度 \(K=2^l e^{\delta T}\le e^{B T}\) 都可选一个 \(|v|\le V_0\) 使
\[
 B_{rm}(K,v)\le C K^{-(\rho-r-m)} B_K
       \qquad (0\le m\le r,\ r+m<\rho),                          \tag{S4}
\]
就可把 F8 在 \(j=1\) 的充分条件改成
\[
             \limsup D_1/T < (2+\rho)\delta .                   \tag{S5}
\]
这里 \(B\) 先按源端 A1 取到足够大以删去 \(K>e^{BT}\)，再选 \(A'\) 足够大。\(\rho\) 固定，不要求随层增长。若 \(0<\rho<1\)，只检验一项 \(B_{00}\)，其余项和余项用绝对值即可。

具体地，S4 与 \(B_{rm}\le C_{rm} B_K\) 给出 S3 方括号至多 \(C T^{4M} K^{-\rho} B_K\)。各块乘 \((2K)^4\)，如 F6 求和，用输出 C5 得
\[
 \sum_{|k_i(T)|\ge e^{\delta T}} k_i^4 e^{t\mu_i(T)}
   \le C T^{10+4M}e^{-\rho\delta T} Z(2T,t/2)+O(e^{-T}).
\]
A1 的尾精度可增到任意预定固定值，取大于 \(\rho\delta+1\) 即可。F8 的插值再加 B1 给出 S5。若只问 \(x=t\)，可取 \(\lambda=1\)。当 \(t=2x\) 时，相应条件为
\[
    \limsup[H_\theta(p_x)-H_2(\pi_T)]/T < (2+\rho)\delta.
\]
例如先在指定正紧段取 \(t=x\)，普通半时迹和平台上端给某个已定有限 \(\limsup D_1/T\) 上界，按它选一次 \(\rho\) 即够。S4 只对固定数目的普通实角正弦矩和每个目标上的 \(O(T)\) 个尺度提要求，允许任意计重。尚无 S4 在原场的证明。按该检验只需压低特定的能量加权正弦和，知道正弦两种符号各有许多份不能直接推出所需抵消。

与 [F0](Moment.md) 不同，本页各个充分条件都需核实 S4。若用局部 Fourier 衰减作为输入，务必先核对角 \(1/(4q_0)\) 正落在 \(O(1/T)\) 的零角邻域内。仅有远离小分母有理角的衰减不能自动使用。
