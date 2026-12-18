# 双向缩放所需的首次接触

## 结论

沿用[第 89 轮 LINEAR](../physical-seed89/LINEAR.md) 的全部前提。
在同一原提取的一张第二层相容实表上，
记普通真空归一的完整 Gauss 热迹 \(K(s,T)=\mathscr Z(s;T,T,T)\)，\(m=T/s\)。
对任意固定
\[
               \rho<\rho_*=\frac{3\pi}{\mathrm B(1/2,1/4)}
                         =1.79721\ldots
\]
有
\[
      \boxed{\quad m\ \text{充分大且有限},\quad K(s,T)\le m^\rho
                     \quad\Longrightarrow\quad\inf_\xi\Delta_\xi>0.\quad} \tag{R1}
\]
普通热纯度 \(K(2s,T)/K(s,T)^2\ge m^{-\rho}\) 也充分。
\(\xi\) 取原提取指定支撑相。本轮没有证明 Wilson 运行达到上端，未给出实际适用的起点。
本页用[第 91 轮动量窗](../physical-alias91/README.md)，
[TRIANGLE](TRIANGLE.md) 用实标记角度界和普通换轴。此路线不依赖 [CUBIC](CUBIC.md) 的复能级控制。

## 1　常数

较小的 \(\rho\) 可用更大的幂，故只需 \(1.79\le\rho<\rho_*\)。
以 \(T=1\) 为本次长度单位，输入 \(K\le m^{1+\delta}\)，\(0\le\delta\le\rho-1\)，
\(L=\log m\)。有常数 \(c_0>0\)，使原盒非零整数动量的能量至少 \(c_0mL\)。
取
\[
 p=\rho+\mu,\quad b_2=2-\rho-2\mu,\quad b_3=3-\rho-2\mu,\qquad
               \alpha_1=1,\quad \alpha_2=.99,\quad .3333<\alpha_3=\gamma<1/3 .
\]
记 \(r_j=\alpha_j/(1+\alpha_j)\)。
取 \(\mu>0\) 足够小、\(\gamma\) 足够接近 \(1/3\)，
对 \(j=2,3\) 各取 \(s_j>p/b_j>1\) 及 \(d_{\max,j}>1+s_j\)，满足
\[
 \begin{split}
     &d_{\max,j}<2s_j,\qquad b_j d_{\max,j}<4,\\
     &d-(d-1)A(r)>0\quad
           (1.1\le d\le d_{\max,j},\quad r_j\le r\le1/2),\qquad
                A(r)=\mathrm B(1/2,r)/\pi .                                \tag{R2}
 \end{split}
\]
确实 \(A\) 递减且 \(A(1/2)=1\)。在 \(\mu\downarrow0,\gamma\uparrow1/3\) 的极限，
末行只要求 \(\rho A(r_j)<j\)。
第三步正是 \(\rho<\rho_*\)，而第二步 \(r_2>.49\)，
\[
         A(.49)=\frac2\pi\int_0^{\pi/2}(\cos v)^{-.02}\,dv
                \le 1/.98
\]
由余弦弦线得出。严格余量允许上述选择。
(TRIANGLE) 对两套紧参数各给 \(a,H_0,\Delta\)，可同取最小的 \(a,\Delta\)，
再取共同足够大的 \(H_0\)。下文只需 \(H_0\) 固定且与 \(m\) 无关。

取 \(0<\varepsilon<\min(10^{-9},\mu/2000)\)，
\[
  R_*=m^\varepsilon,\quad \sigma=\varepsilon(1-3\gamma),\quad
             \theta=\sigma/10,\qquad B_j=m^{1+\delta+(j-1)\theta}.
\]
(TRIANGLE) 中选小 \(\eta>0\) 使 \(C_0\eta<\min(\theta/2,b_j\Delta/4)\)，
可用 \(C_0=100\)。这些常数固定后才选第 2 节的 \(D\)、\(A_2,A_3\) 和最终所需的 \(m\)。

## 2　时长函数

第 1 步允许一根空间边 \(X\in[1,m^{75\varepsilon}]\)，用时间 \(2X/m\)。
按 [POWER (26)–(28)](../physical-soft90/POWER.md)，有
\(\mathscr Z\le2B_1\) 和 \(t_1 H_1\ge b_1 L,\ b_1=\min(c_0/4,1/2)\)。
这里 \(H_j\) 表示 \(j\) 根可变边上至少一枚标记非零的能量下确界。
对 \(j=2,3\) 令空间可变边为 \(X_i=e^{w_i}\)，余边等于 1，\(v=\sum_i w_i\)，
\[
 v_{0,2}=15\varepsilon L,\quad v_{0,3}=3\varepsilon L,\qquad
     w_i\ge0,\quad v\le5v_{0,j},\quad |w_i-w_k|\le D.                       \tag{R3}
\]
取 \(f_j(0)=0\)。导数 \(f'_j(v)\) 在 \(0\le v\le v_{0,j}\) 上为 \(\alpha_j\)，
在 \([v_{0,j},2v_{0,j}]\) 线性增到 2，此后恒为 2。放
\[
 \mathcal L_j(w)=f_j(v)+\sum_{i<k}(w_i-w_k)^2/D,\quad
 t_j(w)=A_j e^{\mathcal L_j(w)}/m .
\]
目标为
\[
       \mathscr Z(t_j;\mathbf X)\le B_j,\qquad t_j H_j\ge b_j L.           \tag{R4}
\]
常数 \(D\) 取足够大，\(A_j\) 按顺序取大，均固定。
在 \(X_{\max}\le e^{2D}\) 或 \(v\ge 3v_{0,j}\) 时
\(A_j e^{\mathcal L_j}\ge 2 e^v\)，因为后一段 \(f_j(v)\ge v\)。
逐边用 [横轴角度定理 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md)
给普通迹至多 \((1+o(1))B_1<B_j\)。
事实上取左端 \(\tau=m^{-1/2}\)，从原盒改变至多三根边，所需倍率至多 \((1+o(1))e^v\)。
如 POWER，两个旁观边在这里的范围内，面积减法余项
\[
  g(x)=xYZ[P(\infty,x,Y,Z)-P(\infty,\infty,Y,Z)]
\]
有 \(0\le g(\tau)\le 3L,\ 0\le g(x)\le3L,\ |xg'_\pm(x)|\le6L\)
于 \(x\ge c_D\)，其中 \(c_D>0\) 可为任意预定常数。
只需 \(x/2\ge\tau\)，且逐边变形所需末时长为 \(o(\tau)\)。
上式对固定 \(c_D\) 以下不作主张。

在 (R4) 的时长上再乘一个共同实数 \(1\le A\le m^{100\varepsilon}\)。
取最大 \(A\) 时所有形状均有上述严格普通迹上端。
在整个范围
\[
 t=A t_j(w)=O_D(m^{-1+250\varepsilon}),\quad
              t\ge 1/m,\qquad q>m^{1-300\varepsilon}
               \quad\big(1/(32t)<q\le1/t\big).                             \tag{R5}
\]
因 \(B_j\le m^p,\ j(1-300\varepsilon)>p+b_j\)，傅里叶反演有严格余量。
上限中的 \(O_D\) 允许依赖已固定的全部常数。

## 3　先排除非零模标记

按 \(j=2,3\) 依次证明。上一步用 \(A=1\) 的 (R4)，以及第一步允许的 \(2B_1\)。
从 (R3) 删去一根可变边，余下的可变边已经在上一步范围内。
尤其 \(j=3\) 时余下两根边的对数和不超过 \(v_{0,2}\)，时长的体积幂恰为 \(\alpha_2\)。
所以其上一步时间 \(v'\) 满足
\[
        v'\le C_D A_{j-1} X_{\max}^{(j-1)\alpha_{j-1}}/m,\qquad A_1=2 .
\]
对任意一根可变边 \(X'\)，
\[
     \frac{X'/q}{v'}
       \ge c_D\frac{A_j}{A_{j-1}}
                  X_{\max}^{1+j\alpha_j-(j-1)\alpha_{j-1}}.                \tag{R6}
\]
两个次数分别为 \(1.98,\ 3\gamma-.98>0\)。此处 \(c_D,C_D\) 可逐式改变，均与 \(m\) 无关。
上一步的固定边从 1 改到 \(u=qt\in[1/32,1]\) 的角度倍率有固定上端。
故在新截面上，把 \(v'\) 乘固定常数后普通迹 \(\le3B_{j-1}\)，
旁观可变边中标记非零的能量 \(\ge c_D b_{j-1} L/v'\)。
由 (R6) 先取 \(A_j/A_{j-1}\) 足够大，即使时长只取 \(aX'/q\)，
该批热权亦为 \(O(m^{-100})\)。

现在逐式使用 [RESTART §2](../physical-barrier91/RESTART.md)。
沿 \(\mathbf l/q\) 的一个非零分量换轴，删去上述旁观标记后，
余下短边缝只依赖被选分量。让两个分量同时非零，得到一切非零角的值相差 \(O(m^{-100})\)，
且模至多 \(4B_{j-1}\)。该处的面积因子 \(e^{(X'/q)g(u)-t g(X')}\) 为 \(1+o(1)\)。
所以普通迹至多 \(B_j\) 时，每个非零余类的热权至多 \(2 B_j/q^j+O(m^{-100})<m^{-b_j}\)。
每个 \(t E_i\le3L\) 的真实指定非零标记可选择素数 \(q\) 不整除它，
因为 POWER (28) 给 \(\log(2+|\mathbf n_i|_\infty)=O(m^{225\varepsilon}L)\)，
候选素数的积的对数则至少为常数倍 \(m^{1-300\varepsilon}\)。
于是由真实整数重数得 \(t H_j\ge b_j L\)。
在普通迹等于 \(B_j\) 时，固定一枚素数，零余类份额 \(O(B_{j-1}/B_j+q^{-j})=o(1)\)，从而
\[
                    M_t=\langle t E_i\rangle_t\ge(b_j-o(1))L.              \tag{R7}
\]

## 4　从大系数向下取首次接触

若 \(A=1\) 时在某个形状达到或超过 \(B_j\)，
由紧性、连续性和时间单调性，有一个 \(A\in[1,m^{100\varepsilon})\)，
此时所有形状的普通迹均 \(\le B_j\)，某个形状等号。
在该接触盒固定最长可变边 \(X\)，其余两边记作 \(Y,Z\)。
由第 2 节 \(X>e^{2D},\ v<3v_{0,j}\)。
令
\[
       \beta'=\partial_{\log X}\mathcal L_j
        = f'_j(v)+(2/D)\sum_{k\ne X}(\log X-w_k)\ge\alpha_j .
\]
微缩 \(X\) 仍在 (R3) 内。固定时间 \(t\)，放
\(P(x)=e^{t g(xX)}\mathscr Z(t;xX,Y,Z)\)。
因接触给左差商非负，有
\[
       \beta'M_t-o(1)\le \frac{P'(1)}{P(1)}
        \le \min\left\{p L,\ \frac{X}{X-\tau}[M_t+t(g(\tau)-g(X))]\right\}. \tag{R8}
\]
左边由时间的导数 \(-M_t\) 和 \(tX g'_-(X)=o(1)\) 得到，
正时取导的连续性可用半时长的局部迹上端。
右边第一项用换轴正谱每项在 \(x=1\) 不超过整和 \(e^{o(1)}B_j<m^p\)。
第二项由 ROOTS (R2) 对每个 \(E_i+g(\tau)-g\) 作差商再求和，
也可在 \(x<1\) 直接用倍率 \((X-\tau)/(xX-\tau)\) 得到 \(P(x)\) 下端后取左差商。
故由 (R7) 有 \(\beta'\le1+o(1),\ M_t\le (pL+o(1))/\alpha_j\)。
若有 \(\log X-w_k\ge 3D/4\)，则 \(\beta'\ge\alpha_j+1.5\)，不可能。

令 \(\beta=\min(1,\beta')\)。故 \(\alpha_j\le\beta\le1\)，
且双向 \(|h|\le H_0+|\log a|+1\) 内的 \(\log X+h\) 仍在允许域内，
只需 \(D>8(H_0+|\log a|+1)\) 且 \(m\) 足够大。
\(\partial_{\log X}\mathcal L_j\) 的 Lipschitz 常数至多 \(2/v_{0,j}+4/D\)，
因此可先取大 \(D\)，再取大 \(m\)，使该固定段上的实际阈时间至多为
\[
                              t e^\eta e^{\beta h}.                       \tag{R9}
\]
在这整段上，实际阈时间的普通迹上端和能量下端均已由全域接触及第 3 节给出。
这正是先从大系数向下取接触的用途。

## 5　调用热时间平均

固定一枚 \(1/(32t)<q\le1/t\) 的素数。令 \(|\log U|\le H_0,\ t_U=t e^\eta U^\beta\)，
在空间 \((UxX,Y,Z)\) 上看 (T1) 的两列谱。
对 \(a\le x\le1\) 用 (R9)，时间 \(t_U x^\beta\) 的普通迹至多 \(B_j\)，
非零可变动量有 \(t_U x^\beta E_i\ge b_j L\)。逐项增加时间即得 (T2) 首行。
在同一空间换到时间 \(t_U\)，再用第 3 节的换轴论证，
\(u=qt_U\) 落在固定正紧段中，上一步角度倍率有固定上端。
每根可变边与原 \(X\) 的比值有固定正上下界，余下可变边仍在上一步域中。
因此 (R6) 只损失固定因子，在选 \(A_j/A_{j-1}\) 时一并吸收。
用正反 \(X\) 缝的平均作非零角共同值，
[SLIT (26)–(29)](../physical-barrier91/SLIT.md) 即给 (T2) 第二行。
这里所有 \(U,x\) 及全部积分共用同一枚 \(q\)。

普通换轴和带缝换轴给 (T1)，
\(\ell\nu_i=(UX/q)(g(u)-E_i(u,Y,Z))\)，
\(\sup_i\nu_i\le o(L^{-2}),\ \sum e^{a\ell\nu_i}\le4B_{j-1}\)。
又 \(P_U(1)\le e^{o(1)}B_j\)，所以 \(\lambda_i\le p/b_j\)。
在中心 \(U=1\)，Jensen 不等式和 (R8) 给
\(P_1(1)\ge B_j\exp[-(e^\eta-1)M_t]\ge B_j e^{-100\eta L}\)，
足够小的 \(\eta\) 即可。由此 (T3) 全部成立，且
\(|Q_1(x)|=O(B_j m^{-\theta})\) 在 \(1-1/\ell\le x\le1\) 成立。
[TRIANGLE §5](TRIANGLE.md) 的矛盾排除首次接触，完成 (R4)。

## 6　有限重启

三根边都取 \(R_*\)，此时 \(v=v_{0,3}\)，形状补偿恰为 0。恢复原单位，
\[
    T'=R_* T,\quad s'=A_3 R_*^{3\gamma}s,\quad
    m'=m^{1+\sigma}/A_3,\qquad K(s',T')\le m^{1+\delta+2\theta}.
\]
充分大时 \(m'\ge m^{1+\sigma/2}\)，
\((1+\sigma/2)(1+\delta-\theta)>1+\delta+2\theta\)。
下次用 \(\max(0,\delta-\theta)\)，至多 \(\lceil(\rho-1)/\theta\rceil\) 次降至零。
再一次得 \(K_{\rm end}\le m_{\rm end}/2^{23}\)。
同表上始终只用了有限多次重启。
按 [LINEAR (1)](../physical-seed89/LINEAR.md) 及
[原格低窗计数 (73)](../../2026-12-12/physical-cooling85/RANK.md)，
所有原指定支撑相有 \(\Delta_\xi\ge3/(2^{19}s_{\rm end})\)。
从实形状表到原相的量纲、极限次序和真空处理均与该传递相同。

## 7　只计低能编号的读法

设 \(N(E)\) 为原立方上 \(E_i\le E\) 的总重数，\(E>0\)。给任意同表的普通上端 \(K(s,T)\le K_0\)，令
\[
              M=\frac{TE}{sE+\log K_0+1}.
\]
若 \(M\) 充分大且 \(N(E)\le M^\rho-1\)，其中 \(1.79\le\rho<\rho_*\)，也有 (R1) 的结论。
确实取 \(s'=T/M\)，则
\[
         K(s',T)\le N(E)+e^{-(s'-s)E}K_0\le N(E)+e^{-1}.
\]
这个读法允许 \(\log K_0\le m^\delta\) 及 \(E=1/s\)，\(0<\delta<1\)，
但还需低能重数的条件。若无共同正隙，则每个这样的盒子都必须有
\(N(1/s)>(m/(m^\delta+2))^\rho-1\)。

若另取本轮 [两枚素数的动量窗](../physical-prime92/README.md) 为独立输入，
对任意固定 \(\rho_0<3\)，在 \(K_0=m^{\rho_0}\) 时
可取 \(sE=c\log m,\ 0<c<3-\rho_0\)。
此时 \(M\asymp m\)，上述 \(N(E)\) 全部属于**精确零动量**。
因此，在该短时上端下，缺少共同正隙将迫使每个固定 \(\rho<\rho_*\) 的
\(\gg_{\rho,\rho_0,c}m^\rho\) 份零动量编号位于此低窗中。
此处不需把其中某一份真正的零能标成非零质量。
