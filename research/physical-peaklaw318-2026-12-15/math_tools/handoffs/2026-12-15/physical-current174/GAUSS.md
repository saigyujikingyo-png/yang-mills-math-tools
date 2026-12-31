# 原辅助扩散的端点作用与单份流线的梯度权

2026-12-17，JC81–96。沿 [JC1–10](INPUT.md)、[JC11–28](FILTER.md)、[JC29–35](MOVE.md)。本页给两条原律结果。第一条是真单份辅助扩散的条件全变差估计，允许保留两真号及完整中段。第二条是预解式梯度平方改权的原场估计。它们用不同的样本空间。两条都没有把任一单份扩散步加进 [JC3](INPUT.md)。

## 1　给定另一个时刻的完整原场

本页改用 \(Y_*=Y/\sqrt V=y/16\)。令 \(U_t\) 是平稳原单份扩散，半群 \(P_t=e^{-tH}\)，\(\mathcal L\) 表示律。以下全变差范数取所有模至多一的实 Borel 测试的上确界。\(G\) 为独立标准实高斯。对每个固定 \(s>0\)，令
\[
 d(t)=9\langle\lambda e^{-4t\lambda}\rangle_{\rm B},\qquad
 \sigma_s^2=2\int_0^s d(t)\,dt
          =\frac92\langle1-e^{-4s\lambda}\rangle_{\rm B}.
 \tag{JC81}
\]
有
\[
 \boxed{\quad
 \left\|\mathcal L(U_0,Y_*(U_s))-
       \mathcal L(U_0,(P_sY_*)(U_0)+\sigma_s G)\right\|_{\rm TV}
               \longrightarrow0 .
 \quad}                                                           \tag{JC82}
\]
即按 \(U_0\) 平均的条件全变差趋零，允许测试函数随格和整份 \(U_0\) 改变。可逆性允许交换两个端点。这里均值用实际 \(P_sY_*\)，未声称它接近某个确定中心。结论只需原律、SH34 及 JC14 的有限时热估计，不依赖普通 S1 或标签输入。

**先对平滑测试。** 写 \(y_t=P_tY_*\)。JC14、15、22 和 \(V/M=256\) 给
\[
 E_\rho\left||Dy_t|^2-d(t)\right|\longrightarrow0
      \quad(t\ge0\text{ 固定}),\qquad
               E_\rho|Dy_t|^2\le E_\rho|DY_*|^2\le C .
 \tag{JC83}
\]
\(t=0\) 直接用 [JC26](FILTER.md) 的 \(C(x)=1\)。对有界 \(\Phi(U,w)\) 在 \(w\) 上有统一二阶导数上端，固定参数 \(U\)，取
\(\Phi_t^U(w)=E_G\Phi(U,w+\sigma_{s-t}G)\)。
按链式法则，
\[
 \frac d{dt}P_t\big(\Phi_t^U(y_{s-t})\big)(U)
      =P_t\!\left((|Dy_{s-t}|^2-d(s-t))
                          (\Phi_t^U)''(y_{s-t})\right)(U).
 \tag{JC84}
\]
\(H=\delta D\) 是非负号约定，故 \(-H\) 作用于复合函数的二阶项为正。对 \(U\sim\rho\) 积分，首末差至多
\(\|\partial_w^2\Phi\|_\infty\int_0^s E||Dy_t|^2-d(t)|dt=o(1)\)。
边缘 \(U\) 与测试的依赖已用逐点模上端处理。JC83 给支配收敛，无需各时刻独立。

**从平滑到全变差。** 取任意模至多一的测试 \(\Phi\)，先乘 \(\mathbf1_{|w-Y_*(U)|\le R_0}\)。两种联合律上删去的费用至多 \(C_s/R_0^2\)，因
\[
 E|Y_*(U_s)-Y_*(U_0)|^2
   =2\langle Y_*,(1-P_s)Y_*\rangle\le 2s E|DY_*|^2 .
 \tag{JC85}
\]
另一个律用 Jensen 和高斯方差。令 \(\Phi^\epsilon\) 是截后测试沿 \(w\) 与光滑单位核卷积，核支撑于 \([-\epsilon,\epsilon]\)，\(0<\epsilon<1\)。在高斯律上换成 \(\Phi^\epsilon\) 的费用至多 \(C\epsilon/\sigma_s\)。在实际律上取
\[
 F_w(U)=\int_{-\infty}^{w}(\Phi-\Phi^\epsilon)(U,z)\,dz .
\]
它满足 \(|F_w|\le C\epsilon,\ |\partial_w F_w|\le2\)，且只在 \(|w-Y_*(U)|\le R_0+1\) 非零。下述计算可先取光滑测试及光滑截断。有限格乘积空间的有限正则 Borel 测度用连续紧支撑测试即可取总变差上确界，连续测试在紧集可光滑逼近，估计不含原测试的导数。

记 \(B_*=DY_*,\ Z_*'=\delta B_*=HY_*,\ c_*=|DY_*|^2\)。JC24、26 给 \(\|Z_*'\|_2\le C,\ \|c_*-72\|_1=o(1)\)。由时间反演及在真实 \(U_s\) 上分部，
\[
 \begin{split}
 72\,E[(\Phi-\Phi^\epsilon)(U_0,Y_*(U_s))]
   = E_\rho\!\left[
       Z_*'(P_sF_w) - B_*\cdot D(P_s F_w)\right]_{w=Y_*}
       +o(1).
 \end{split}                                                       \tag{JC86}
\]
第二个导数保持 \(w\) 固定。差值 \(c_*-72\) 只乘有界测试。第一项为 \(O(\epsilon)\)。**不能在看过场依赖的 \(w\) 后直接引用固定参数的热估计。** 由谱演算和 Fubini，
\[
 \begin{aligned}
 \int_{\mathbb R}\|D P_sF_w\|_2^2 dw
          &\le C s^{-1}(R_0+1)\epsilon^2,\\
 \int_{\mathbb R}\|D P_s\partial_w F_w\|_2^2 dw
          &\le C s^{-1}(R_0+1),\\
 E_\rho\sup_w |D P_s F_w|^2
          &\le C s^{-1}(R_0+1)\epsilon .
 \end{aligned}                                                     \tag{JC87}
\]
最后一式对 \(|D P_sF_w|^2\) 沿参数取一次原函数再 Cauchy。关键是支撑随 \(U\) 移动，但对每个场的长度有界。JC86 第二项至多 \(C_s\sqrt{(R_0+1)\epsilon}\)。先固定 \(R_0,\epsilon\) 对 \(\Phi^\epsilon\) 用 JC84，再送 \(\epsilon\downarrow0,\ R_0\uparrow\infty\)。得到 JC82。

## 2　两端、硬号和中段

令 \(m=m_A\)，\(s>0\) 固定，充分晚时 \(2s<m\)。定义
\(\mathcal H_s=(A(U_0),A(U_m),(U_t)_{s\le t\le m-s})\)。
取两只相互独立且独立于原过程的标准高斯 \(G_0,G_m\)。有
\[
 \boxed{\quad
 \left\|
 \mathcal L(\mathcal H_s,Y_*(U_0),Y_*(U_m))-
 \mathcal L(\mathcal H_s,y_s(U_s)+\sigma_s G_0,\,
                              y_s(U_{m-s})+\sigma_s G_m)
 \right\|_{\rm TV}\longrightarrow0 .
 \quad}                                                            \tag{JC88}
\]
先把两号改为 \(A(U_s),A(U_{m-s})\)，每边费用由 \(p_h(s)\le(1+s)p_h(1)\) 控制。条件于中段，外侧两端按从各自边界出发时长 \(s\) 的原扩散独立，前端用可逆性。两个条件核的积差按单项总变差之和收，边界按原律平均用 JC82。最后还原硬号，第二个律中也用同一平稳路径来耦合两号。故 JC88 可条件于任何由 \(\mathcal H_s\) 决定且概率有固定下端的事件，特别可条件于真首末失配。这里选定 \(s\) 后中段仍有长 \(m-2s\)，没有截掉固定比例的原时长。

由 JC83 及谱演算，
\[
 \limsup E|y_s(U_s)-y_s(U_0)|^2\le 2s\,d(s)\le C s^{-2}\quad(s\ge1).
 \tag{JC89}
\]
末端同理。两个同方差高斯的均值变化按 \(C|\Delta|/\sigma_s\) 控制全变差，\(\sigma_s^2\to 9/2\)。因此在 JC88 先取同史充分晚，再取 \(s\to\infty\)，可把两只均值改为 \(y_s(U_0),y_s(U_m)\)，方差同改为 \(9/2\)，全变差的迭代上极限仍为零。特别记 \(\Delta W_*=Y_*(U_m)-Y_*(U_0),\ \Delta_s=y_s(U_m)-y_s(U_0)\)，则
\[
 \lim_{s\to\infty}\limsup
 \left\|\mathcal L(\mathcal H_s,\Delta W_*)-
       \mathcal L(\mathcal H_s,\Delta_s+3G)\right\|_{\rm TV}=0 .
 \tag{JC90}
\]
这式用的是单份随机辅助扩散，区别于 JC46 的确定性流线。真失配条件下固定宽度 \(2a\) 的任何端点差区间概率上极限不超过 \(2\Phi_{\rm N}(a/3)-1\)，区间中心可以由中段和两号决定。这里 \(\Phi_{\rm N}\) 是标准正态分布函数。同样，若能在慢差上捕获固定质量窄带，则在原差上把带宽增加固定常数可保留固定正质量，反向也成立。这个结论本身不控制任何整段路径带内概率。

另有两条原律二阶结果，不从全变差换二阶矩。按谱演算、JC83 和支配收敛，对固定 \(s>0\)
\[
 \begin{split}
 \lim E|Y_*(U_s)-Y_*(U_0)|^2
       &=2\int_0^s d(t/2)\,dt
         =9\langle1-e^{-2s\lambda}\rangle_{\rm B},\\
 \liminf\ \frac{\beta^2\operatorname{Var}_\rho S}{V}
       &\ge 9/2 .
 \end{split}                                                       \tag{JC91}
\]
因 \(P_s\) 在去常数空间仍非负，第一行至多两倍同格比热，再送 \(s\to\infty\)。没有沿指定裸点对斜率误差求导，也没有得到所需上端。

## 3　另一种强烈改权也保留快波动

回到 JC5 的单份预解式速度，符号任意固定，令 \(d\mu=|W|^2d\rho\)。这是质量至多一的正测度，允许趋零。下文结论也适用于 \(\mu=\rho\)。取任意 JC11 允许的 \(P\)，令
\[
       a=c_0/v_0,\qquad r=y-a z,\qquad \sigma=c_0/\sqrt{v_0}.
\]
则对所有符号一致地
\[
 \boxed{\quad
 \left\| y_\#\mu-\mathcal N(0,\sigma^2)*r_\#\mu\right\|_{\rm TV}
                   \longrightarrow0 .
 \quad}                                                            \tag{JC92}
\]
这里先用粗胞归一 \(y=Y/\sqrt M\)。没有将 \(\mu\) 除以可能很小的质量。取 \(P=1-x/32\) 时 \(a=16/9\)，故 \(r=(Y-HY/18)/\sqrt M\)。这个恰好是直接换元可能退化的一档，JC36 要留出 \(\eta\)。

**证明。** 写 \(w=d\mu/d\rho\)。由 JC14、15、8、32，
\[
 E_\mu(|c-c_0|+|v-v_0|)=o(1),\quad
 \|D_B w\|_{1,\rho}\le 2\|W\|_2\|D_B W\|_2\le C_P/L ,
 \quad E_\mu z^2=v_0\mu(1)+o(1).
 \tag{JC93}
\]
常权时第二项直接为零。最后一式用 \(E_\mu z^2=E_\mu v+E_\rho z D_B w\)，交项由 JC35 和 JC32 为 \(O_P(1/L)\)。这反映出轨道速度的远距导数在弥散方向 \(B\) 上很小。浓度事件的坏集用 \(\|w\|_\infty\le Cm\) 与 JC2，故任意**固定**容差都可按 JC14 排去。

对光滑有界测试 \(F\) 及独立标准高斯 \(G\)，令 \(x_t=r+a(tz+\sqrt{v_0(1-t^2)}G)\)。在高斯和原场各作一次分部得到
\[
 \frac d{dt}E_{\mu,G} F(x_t)
   =a E_{\mu,G}\left[
       (c-a v+a t(v-v_0))F''(x_t)\right]
     +a E_{\rho,G}\!\left[(D_B w) F'(x_t)\right].
 \tag{JC94}
\]
因 \(c_0-a v_0=0\)，右边对一二阶导数有界的测试一致趋零。积分得平滑测试结论。升级到全变差时，任意有界光滑测试与其 \(\epsilon\) 卷积之差为一只原函数 \(H_\epsilon\) 的导数，\(\|H_\epsilon\|_\infty\le C\epsilon\)，可写为平均有向积分 \(\int_{x-h}^x F(t)dt\)。则
\[
 c_0 E_\mu H_\epsilon'(y)
   = E_\rho[(zw-D_B w)H_\epsilon(y)]+o(1)=O_P(\epsilon)+o(1).
 \tag{JC95}
\]
用 JC93，误差只乘 \(\|H_\epsilon'\|_\infty\le2\)。高斯端平滑误差同样为 \(O_P(\epsilon)\)。据此证得 JC92，整个过程对符号一致。

对 \(P=P_s\) 的乘子 \(e^{-s x}\)，或 [JC28](FILTER.md) 的 \(P_n\)，令参数 \(s\) 或 \(n\) 在同史极限**之后**增长。此时 \(c_0,v_0\to1152,\ a\to1\)。由 JC93 及高斯均值平移界，JC92 给
\[
 \lim_{s\to\infty}\limsup\ \sup_\sigma
 \left\| (Y_*)_\#\mu -
       \mathcal N(0,9/2)* (P_sY_*)_\#\mu\right\|_{\rm TV}=0 .
 \tag{JC96}
\]
上确界下标指原硬号符号，有限多项式档换用 \(P_n(H)\)。这条式只在每个单独时刻按 \(W^2\) 权读作用。它不把星号信号律视为这一权，也不把无界指数或沿线极大值从全变差中移出。
