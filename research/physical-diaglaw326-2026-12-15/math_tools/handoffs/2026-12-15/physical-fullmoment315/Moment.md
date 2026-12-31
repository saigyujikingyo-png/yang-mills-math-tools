# 远频热权的连续阈值积分和两向 Rényi 熵差

2026-12-30。沿 [#310 A1–5](../physical-longangle310/Axis.md)、[L1–8](../physical-longangle310/Pressure.md)、[L9–12](../physical-longangle310/Shear.md)、[#312 累计式 (6)](../physical-angleshift312/Threshold.md)、[#313 N9–14](../physical-plateau313/Angle.md) 和 [#314 B1](../physical-farangle314/Angle.md)、[C5](../physical-farangle314/Cut.md) 的同史实表。时间 \(x\)，空间 \((T,y,z)\)，三短边在预定正紧段，\(\log(2+h_n)\le C_*T\)。下文只用上述前件，特别保留 #107 的 \(X_nJ_n=O(1)\) 和短时输入。所有谱和都按副本计。

**原峰右侧。** 对 [A277.9](../physical-peakrelay277/README.md) 的晚峰，任取固定 \(X_+>1\)，先取 \(m\) 充分大，就有一致的
\[
 \boxed{\quad
     E_{p_x} k^2\le C T^3,\qquad
       1+C_0\frac{\log T}{T}\le x\le X_+,\qquad y=z=1.
 \quad}                                                        \tag{F0}
\]
这里没有另加 B14 的半时压强假设。原峰心 \(x=1\) 及一般盒的无条件端点尚未由此得到。

**远频完整矩。** 任取固定 \(\delta>0\)、正整数 \(j\)、\(R=2^j\)，热时 \(t\) 在指定正紧段。有
\[
 \boxed{\quad
 \sum_{|k_i|\ge e^{\delta T}} |k_i|^{2+2j} e^{t\mu_i(T)}
      \le C_{j,\delta}T^{6+4j} Z(RT,t/R).
 \quad}                                                       \tag{F1}
\]
[消失矩的全谱证明 G1](All.md) 还能直接撤去 F1 的频率截断，F7 同样成立于全部根。下文保留远频证明，便于逐窗检验带符号公式。两次翻转给出完整的 \(K^2\) 增益。按 [#312 Return (10)](../physical-angleshift312/Return.md) 只相加互斥小窗时每次付 \(T^3\)，这里直接积分高斯核，每次只付 \(T^2\)。

取 \(0<\delta\le a\)，\(a\) 为 B1 的截断率。设
\[
 p_x(i)=e^{x\mu_i(T)}/Z(T,x),\qquad
 \pi_T(l)=e^{T\lambda_l(x)}/Z(T,x),\qquad
 H_v(p)=\frac{\log\sum_i p(i)^v}{1-v}.
\]
\(\pi_T\) 是长轴作时间的普通谱。取固定 \(0<\theta<1\)，\(\lambda=(1-\theta)/(R-\theta)\)。则
\[
 \boxed{\quad E_{p_x}k^2
  \le C T^3+C T^{6+4j\lambda}
  \exp\{\lambda[(R-1)(H_\theta(p_x)-H_R(\pi_T))-2j\delta T]\}.
 \quad}                                                        \tag{F2}
\]
例如若存在固定 \(\theta\in(0,1)\) 使
\[
 H_\theta(p_x)-H_2(\pi_T)
       \le 2aT-\left(4+3\frac{2-\theta}{1-\theta}\right)\log T+O(1),
                                                                  \tag{F3}
\]
就有完整 \(E_{p_x} k^2\le CT^3\)。F3 只读 \(Z(T,x),Z(T,\theta x),Z(2T,x)\)，可取 \(\theta\) 接近一。即使没有 \(x/2\) 邻域的已知压强上端，也可直接检验。这个条件尚未从原历史推出。

另见 [带符号的单个普通角检验](Signed.md)，它保留最后一次翻转的正弦抵消。下文及[双向热迹对照](Model.md) 说明把全部相位删掉以后，热权、温度变化、整幂增益和两向普通热谱仍可能容许 \(T^6\)。

## 1　一次翻转

沿 #312 取普通和对角两口 \(F,G\)，\((F,G,\kappa)=(Z,D,1)\) 或 \((D,Z,1/2)\)。本节长边记 \(L\)，\(q\in\mathbb N,\ u=L/q\asymp1\)，另一口为 \(S=2\kappa L,\ u'=\kappa u\)。能量 \(d_i^F=b_F L-\mu_i^F(L)\)，两口线性减法满足 \(b_F Lu=b_G S u'\)。以 \(W_F(H)=\sum_{k_i^F\in H} e^{-u d_i^F}\) 记**未除分母**的热权，\(W_G\) 用 \(S,u'\)。只读正整数尾，负尾用同时反射。任意预定 \(A,\delta'>0\)，有
\[
 W_F([K,\infty))\le C\frac{L^2}K\ W_G([K,2K])+e^{-AL},
                     \qquad K\ge e^{\delta' L}.                 \tag{F4}
\]
证明取实 \(B\in[3K/5,4K/5]\)，\(\sigma=(L\sqrt B)^{-1},\ \Delta=Lq/(2\pi\sigma)\)。充分大时 \(B+\Delta\le K\)，\([2B-2\Delta,2B+2\Delta]\subset[K,2K]\)。#312 (6) 第一行实部至少为 \(c W_F([K,\infty))-O(e^{-(A+2)L})\)。确实正态累计权在该尾上至少 \(\Phi(L)\)，相对误差为 \(O(1/L)\)。第二行取能量分界参数零，用 \(d_i^G=O_A(L)\) 及 \(|H|\le2\)，保持高斯后得
\[
 W_F([K,\infty))
   \le C K^{-1/2}\!\sum_{K\le l_i\le 2K}
      e^{-u'd_i^G}\exp\!\left(-c\frac{(B-l_i/2)^2}{L^4K}\right)
                         +O(e^{-(A+2)L}).
\]
这里只对正的上端补齐目标窗。整段积分再除以 \(K/5\)。每项的高斯积分不超过 \(C L^2\sqrt K\)，即得 F4。系数的一个 \(L\) 来自 \(q\)，另一个来自能差。高斯有效宽度比 #312 为移线预留的硬窗小一个 \(L\)。

## 2　迭代和尾矩

令 \(L_0=T,\ q_0=\lceil T/t\rceil,\ u_0=T/q_0\)，每步沿 F4。于是 \(q_i=2^i q_0\)，终点 \(L_{2j}=RT,\ u_{2j}=u_0/R\)。固定 \(j\) 后取 \(\delta'=\delta/R\)，整批都可用 F4。用同一 \(K\)，前 \(2j-1\) 次把目标窗扩大到正尾，末次保留 \([K,2K]\)。因为 \(CL_i^2/K\to0\)，各步误差可先按任意大的精度处理。恢复共同线性项只乘 \(e^{O_j(T)}\)。再由 \(0\le t-u_0=O(1/T)\) 和源首指数 \(O(T)\) 补足源时刻。对任意 \(A'>0\) 得
\[
 \sum_{k_i\ge K} e^{t\mu_i(T)}
 \le C_j\frac{T^{4j}}{K^{2j}}
     \sum_{K\le k_i\le2K} e^{(u_0/R)\mu_i(RT)}
                  +e^{-A'T}.                                    \tag{F5}
\]
目标不逐根补时。负的深能级补时会改变上界方向。

取 \(K=2^l e^{\delta T}\)，先用 A1 的 \(4+2j\) 阶版删去源 \(|k|\ge e^{BT}\)，\(B\) 先取得充分大。余下至多 \(O_B(T)\) 块，正负分别乘 \((2K)^{2+2j}\) 再求和，预取 \(A'>(2+2j)B+3\)。每个目标整数只可能出现在两个块，故
\[
 \sum_{|k_i|\ge e^{\delta T}} |k_i|^{2+2j}e^{t\mu_i(T)}
 \le C_j T^{4j}\!
        \sum_{|k_i|\ge e^{\delta T}} k_i^2 e^{(u_0/R)\mu_i(RT)}+O(e^{-T}).
                                                                  \tag{F6}
\]
目标也满足平台增长条件。按 C5 及普通热迹对数割线 \(|\partial_s\log Z(RT,s)|\le C_j T\)，右侧至多 \(C_j T^{4j+6}Z(RT,t/R)\)。这证明 F1。特别在 \(j=1,t=2x\)，
\[
    \sum_{|k_i|\ge e^{\delta T}} (k_i^2 p_x(i))^2
           \le C T^{10}e^{-H_2(\pi_T)}.                            \tag{F7}
\]
这里左侧按每份根平方，绝不能先把同一整数合并再平方。

## 3　热时间的插值与反向检验

取正紧段内的 \(s,t\)，使 \(x=(1-\lambda)s+\lambda t,\ 0<\lambda\le1\)。对同一源长边、同一标记集合用 Hölder。\(s\) 端用原 C5，\(t\) 端用 F1，额外的 \(2j\lambda\) 次幂在尾内换成 \(e^{-2j\lambda\delta T}\)。记 \(L(T,x)=\log Z(T,x)\)，则
\[
 \begin{split}
 E_{p_x}[k^2;\ |k|\ge e^{\delta T}]
   &\le C_j T^{6+4j\lambda} e^{\lambda(D_j-2j\delta T)},\\
 D_j&=L(RT,t/R)-L(T,x)
       +\frac{1-\lambda}{\lambda}\,[L(T,s)-L(T,x)].
 \end{split}                                                       \tag{F8}
\]
当 \(\lambda=1\) 可直接用 F1。若 \(t=Rx,s=\theta x\)，则
\[
 (1-\theta)H_\theta(p_x)=L(T,\theta x)-\theta L(T,x),\quad
 (R-1)H_R(\pi_T)=R L(T,x)-L(RT,x).
\]
所以 \(D_j=(R-1)(H_\theta(p_x)-H_R(\pi_T))\)。在 \(|k|<e^{\delta T}\) 用 B1 第三行，即得 F2 和 F3。两个熵的方向相反，不能把 \(H_R(\pi_T)\) 当成 \(H_R(p_x)\)。

若 \(E k^2/T^3\to\infty\)，每个预定参数组均迫使
\[
 D_j-2jaT+(4j+3/\lambda)\log T\longrightarrow+\infty.              \tag{F9}
\]
尤其 \(2T\) 长边上只要 \(L(2T,x/2)-L(T,x)\le2aT-7\log T+O(1)\)，就可用 \(j=1,\lambda=1\) 闭合。令 \(A_n(v)\) 为 \((v,y,z)\) 作紧截面时沿长轴的首指数，\(g=\log(2+h_n)/T\)。[#313 R4](../physical-plateau313/Right.md) 与首根下端给
\[
 L(RT,v)/T=\max\{g,R A_n(v)\}+O_R(\log T/T).
\]
确实 \(h_n\ge 2C(1+RT)\) 时下端可留 \(h_n/2\)，其余情形只差对数。故一条不需要配分函数的充分检验为
\[
 \limsup\left[
 \max\{g,2A_n(x)\}-\max\{g,A_n(x)\}
 +\frac{\max\{g,A_n(\theta x)\}-\max\{g,A_n(x)\}}{1-\theta}
 \right]<2a.                                                  \tag{F10}
\]
在 A277.9 真峰 \(x=1\)，\(g=A_n(1)+o(1)\)，\(A_n(1)\sim 1/m\)，F10 简化为
\[
 \limsup\left[A_n(1)+
         \frac{[A_n(\theta)-A_n(1)]_+}{1-\theta}\right]<2a.
\]
特别若有固定 \(0<\theta<1\)，使所有这些晚峰上的 \(A_n(\theta)\) 随 \(m\to\infty\) 一致趋零，则先取 \(m\) 大再取晚峰可得完整矩。这里的 \(\theta\) 可以严格大于 \(1/2\)。截断率 \(a\) 先在 \(\log(2+h_n)\le T\) 与固定目标短边范围上选择，与 \(m\) 无关。逆向，若有 \(m\to\infty\) 的晚峰列使完整归一二阶矩除以 \(T^3\) 发散，每个固定 \(0<\theta<1\) 都必须满足 \(\liminf A_n(\theta)\ge 2a(1-\theta)\)。这给出整段的下端，仍容许压强在一附近以固定负斜率逼近零。

为免误读，F2 的 Rényi 参数 \(\theta\) 固定后再取晚层和大长边。不能把它直接换成 Shannon 熵。若斜率在 \(x\) 左侧集中于 \(o(1)\) 短段，固定 \(\theta\) 与事后让 \(\theta\uparrow1\) 读数可以不同。

## 4　晚峰上离一仅差对数除以长边的区间

在 \(x\in[1,X_+]\) 上统一选 B1 的截断率 \(a>0\)，先按 \(\log(2+h_n)\le T\) 选与 \(m\) 无关的常数。取 \(m\) 充分大再取晚峰，使 \(X_+ A_n(1)\le a\)。F8 用 \(j=1,\ t=2x,\ s=1,\ \lambda=(x-1)/(2x-1)\)，暂取 \(x>1\)。C5 只需在源 \(1\) 与目标 \(u_0/2=x+O(1/T)\) 两个热时使用。F1 与 Hölder 的常数均对 \(0<\lambda\le1\) 一致。

A277.9 给 \(Z(T,1)\le C h_n\)，R4 和平台发散给全段 \(Z(T,x)\ge h_n/2\)。长轴的谱与压强逐轴单调又给
\[
 Z(2T,x)\le e^{T A_n(x)} Z(T,x),\qquad
 A_n(x)\le x A_n(1)\le a .
\]
故 F8 的 **\(\lambda D_1\)** 满足 \(\lambda D_1\le \lambda aT+C\)。代回
\[
 E_{p_x}[k^2;\ |k|\ge e^{aT}]
       \le C T^6 e^{-\lambda(aT-4\log T)}.
\]
用 \(\lambda\ge (x-1)/(2X_+-1)\)，取 \(C_0=8(2X_+-1)/a\)，充分大时右端至多 \(CT^2\)。内段用 B1 即得 F0。该处 \(\lambda\) 随 \(T\) 变化仍合法，因为使用的是固定 \(s=1\) 上的热迹和固定正紧段上的 F1。这里没有用随 \(T\) 变化的高阶矩或增长的翻转次数。

一般盒上另有一项定位。对 \(0<\varepsilon<2a\)，在
\[
 |k_i|\ge e^{aT},\qquad -x\mu_i(T)\le 2\log|k_i|-T A_n(x)-\varepsilon T
\]
上，\(k_i^2 e^{x\mu_i}\le e^{-T A_n(x)-\varepsilon T}k_i^4 e^{2x\mu_i}\)。故 F1 在 \(j=1,t=2x\) 与长轴首根上端使该区对 \(E k^2\) 的贡献至多 \(CT^{10} e^{-\varepsilon T}\)。与 [B19](../physical-farangle314/Angle.md) 联用，剩余坏块可额外要求 \(-x\mu_i(T)>2\log|k_i|-T A_n(x)-\varepsilon T\)。若平台压过首根，该界比单份概率给出的 \(\log Z(T,x)\) 更小。

## 5　同史边界

四维各向同性纯基本表示 \(SU(2)\) Wilson，正边概率 Haar，反边取逆，每个正面一次 \(\exp[-\beta_{\rm W}(1-\operatorname{ReTr}U_p/2)]\)。保留真实时间键、平移、完整 Gauss 迹、整数重数、通量和指定支撑相。各行按实际四体积共同减法。先定每个有限物理菜单、热时、实形状的有理逼近、分母、谱窗和余量，在原外盒内沿同一提取取相容整步加细、扩盒。斜切保留两步、同奇偶层和半面正核。连续积分、解析延拓和有限群取尽只在同层实表上使用。\(j,\theta,\delta\) 及各个误差精度先定，原峰先固定充分大的 \(m\) 再取任意晚合格层，最后才对角增大 \(m\)。没有获证普通 S1、排除 A277.4、证明单尺度 32 或指定相共同正隙。

* 紧致 \(U(1)\) 保留平坦角与电磁通量。三色 Maxwell 纵模 \(E=2\pi/T\) 在 \(T=Y\) 时 \(YE=2\pi\)，固定 \(Y\) 后 \(T\to\infty\) 则趋零。上述界仍容许低纵模。
* Banks–Zaks 与热边界 \(\mathcal N=4\) 若同比紧形状热迹有界，就缺少原峰发散前件。含物质和自旋结构的斜切正性需另核。
* 三维 Ising 解禁闭临界路径固定 \(Z_c=1/T_c\) 后 \(Z_c/u_n\to0\)，没有三短边共处正紧段的同史伸缩。

复算见 [脚本](moment.py) 和 [记录](Checks.md)。有限计算只核代数、积分、幂次和对照，不验证原作用、无穷谱或物理极限。
