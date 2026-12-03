# 空间交替行和时间低能窗的乘积

沿用[原旋度推导](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/26d4ff55756347b0347bb65c7844e2a34440cc1f/research/propagated-inner-arms-2026-12-03/scalar/shear_odd_curl.md)及[有限圆 W2](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/26d4ff55756347b0347bb65c7844e2a34440cc1f/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/odd-curl/WILSON.md)。\(O=(\partial_3 T_{12}-\partial_2 T_{13})(\varphi)\)，光滑模板非负非零、各轴偶、半支架小于 \(h/4\)。空间步 L=2h，记 \(C(t,k)\) 为相对平移 \((th,kL)\) 的配对，\(H_t=C(t,0), K=-C(0,1)\)。t 在本页无量纲。\(G_t\) 为完整空间交替和，真空取 Abel 极限，有限偶圆取整圈各项一次。对 \(c_j=[y^j]T_m(1+2y)\)，\(D_m=T_m(3)=\sum c_j\)，置
\[
 A_{t,m}=H_t+\sum_{k=1}^m\frac{(-1)^k\sum_{j=k}^m c_j}{D_m}
   [C(t,k)+C(t,-k)] .
\]
此处 \(T_m\) 是第一类 Chebyshev 多项式。

## 补弧核的复核

沿空间轴量子化，设 \(2M\) 个单元绕满圆，厚度 \(w\le L\) 的反自伴插入 B。空间正转移与横向平移同时对角化，按 \(\lambda_i\ge\lambda_j\) 配对。置 \(N=2M-1,\ x=(\lambda_j/\lambda_i)^L\)。未平移权
\(|B_{ij}|^2\lambda_i^{NL-w}\lambda_j^{L-w}/Z\) 非负，对角按一半。取时间平移的相位差为 \(\omega t\)，格上只对允许的步长取相位。若两本征值都为零，则正的长弧幂使该项消失。左右对称的实平均满足
\[
 -C(t,k)=\int (x^{k-1}+x^{N-k})\cos(t\omega)\,d\nu,\quad
 K=\int(1+x^{N-1})d\nu,\quad 1\le k\le N.
\]
先对每个部分和 j 用有限等比和，再对 j 按 \(c_j/D_m\) 平均，得到
\[
 G_t^{\rm per}-A_{t,m}
 =2\int\frac{F_m(x)+x^N F_m(1/x)}{1+x}\cos(t\omega)\,d\nu,
 \quad F_m(x)=T_m(1-2x)/D_m.                                      \tag{W2}
\]
在 \(x=0\) 按多项式延拓，在 1 仍包含简并项。六单元圆 \(M=3,m=1,2\) 的 \(2K/D_m\) 误差界通过两个符号的 Bernstein 检查。不能直接扩展到所有 M。取 \(M=5,m=4,x=3/5\)，核相对于该上端的比值正好为 \(647881/397186>1\)。一个两态正转移 \(\operatorname{diag}(1,3/5)\) 和实反对称 B 的非零非对角元即可给这种权。可令横向平移平凡。它检验的是可由正谱推出的统一常数。

任意 \(1\le m<M\)，令
\[
 B_{N,m}=(1-m/N)^{N-m}(1+m/N)^{N+m},\quad
 \gamma_{m,M}=(3+B_{N,m})/(2D_m).
\]
令 \(s=\sqrt{1-x}\)。[Chebyshev 恒等式](https://dlmf.nist.gov/18.5#E1) 给
\[
 2x^N|T_m(1-2/x)|=(1-s)^{N-m}(1+s)^{N+m}+(1+s)^{N-m}(1-s)^{N+m}.
\]
首项在 \(s=m/N\) 最大，第二项至多 1。对 \(v=m/N\)，\(\log B_{N,m}/m\) 的导数为 \(-\log(1-v^2)/v^2\ge0\)。因此 \(B_{N,m}\le(27/16)^m\)。把分母 \((1+x)(1+x^{N-1})\) 下放至 1，得到 \(|G-A|\le2K\gamma_{m,M}\)。在 \(M=m+1,\ s=m/N\) 的单谱对照，指数底数 \(27/16\) 在补弧分子中不可统一降低。真空无补弧及上述六单元两行可用 \(\gamma=1/D_m\)。[有理复核](wrap.py)按多项式系数逐项检查 153 组完整周期。

## 共享源的误差

固定 \(p>0,t>1/2,0<q<1\)，实多项式 \(P(z)=\sum_i p_i z^i\)。定义
\[
 L(Y)=\sum_j [z^j]\{(1-z/q)P(z)^2\}\,Y_{t+jp},
 \qquad K_P=-\sum_{i,j}p_i p_j C((i-j)p,1).
\]
在真空，负的单步空间配对是正空间态对横向平移的自配。有限圆由上面同一正测度得到。故 \(K_P\) 是 \(|P(e^{ip\omega})|^2\) 对 K 的权积分。相位平移和实部保留，\(|P(z)^2|=|P(z)|^2\)，所以
\[
 \boxed{|L(G)-L(A)|\le2\gamma(1+1/q)K_P,\qquad 0\le K_P\le K\|P\|_1^2.}       \tag{P}
\]
\(K_P\) 的时间差可为零，但空间隔 L。主项的时间始终分离，不读任何 \(C(0,0)\)。[行编译器](row.py)的 upper 输出左端近似加该误差，lower 输出减误差。若各点另有一致绝对误差 e，主项至多再付 \((1+\sqrt2m)(1+1/q)\|P\|_1^2 e\)，源于空间权绝对和 \(1+4T_m'(3)/D_m\)。如 \(K_P\) 也近似，另付 \(2\gamma(1+1/q)\|P\|_1^2 e\)。[空弧硬窗](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/fef83a673692f5c154ba6bbdd2d527ec8f63d245/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window)须先验明相同的两条空弧与原分母。

有限时间圆上，完整空间交替和来自交替投影自配，时间反射偶，正谱项的时间比 \(z\) 可以大于 1。\(P=(1-z)R,\ \deg R=d\) 消掉等能差。反向 \(z\ge1\) 的有符号贡献非正。若仍有分离的余弧，取整数 \(s>2\)，其绝对值之和至多
\[
 \|R\|_1^2\frac{4(s-2)^{s-2}}{q s^s}
 G^{\rm per}_{t+(2d+1+s)p}.
\]
逐项以 \(|R(z)|\le z^d\|R\|_1\) 及 \(\max_{0\le y\le1}y^{s-2}(1-y)^2\) 即得。要据负号判前向超窗，必须加回这个上端或做更精确的补弧。有限圆的能量差不直接给真空质量。

## 时间区间可收缩，空间代价仍增长

在原稿壳分解与匹配前提下，真空 \(G_t=\int e^{-tE}d\mu(E)\) 是正混合，\(G_1<\infty\)，非零支撑底 \(a=\sqrt{(hm_2)^2+\pi^2/4}\)。时间以 h 为单位。取
\[
 d=4^r,\quad p=8^{-r},\quad t=1,\quad
 q=\lceil5d^3\,5^{-p}\rceil/(5d^3),\quad
 P=(1-z)T_d(2z/q-1),\quad m=3d .
\]
由整数幂比较即可向上舍入，不用浮点。主项的时间从 1 到 \(1+(2d+3)p\le6\)，随 r 收缩至 1。辅助 Gram 只测相距 L 的短时间差。

**判据。** 沿某个无界 r 子列，已匹配的 \(L(A)\) 有共同有限下界，当且仅当 \(a\ge\log5\)。下界取 0 也是单向充分条件。所有 r 行都需同一源、同一物理缩放，逐个固定 r 匹配后才增加 r。

证明。令 \(z=e^{-pE}\)。若 \(a\ge\log5\)，逐项 \(z\le q\)，于是 \(L(G)\ge0\)。若 \(a<\log5\)，取 \(0<E_1\le E\le E_2<\log5\) 的正质量紧区间。向上舍入误差为 \(o(p)\)，故区间内 \(z/q-1\ge cp\) 且 \(1-z\ge c'p\)。外侧 Chebyshev 增长使负项绝对值至少为 \(c''p^3\exp(c'''d\sqrt p)\to\infty\)。在 \(z\le q\) 上全部正部分至多 \(G_1\)。

最后 \(A_*=3+2\sqrt2,\ \|P\|_1=2T_d(1+2/q)\le10A_*^d\)。这里用系数交错和 \(\partial_u\operatorname{arcosh}(1+2e^u)<1\)，以及 \(dp\le1\)。即使用有限圆最坏补弧系数，(P) 也至多是常数乘 \(K[(27/16)^3/A_*]^d\)，底数小于 1。真空误差因此趋零。这里不需要假定有限圆完整空间投影先收敛到 Abel 和。用 \(A\) 的有限行先匹配即可。

同一真实应力的 Ward 比较另成立时，这个条件给 \(h\Delta\ge\sqrt{\log^2 5-\pi^2/4}/2>0.174\)。尚缺实际无界阶的公共下界。固定时间区间的代价是高阶交错系数与增长的空间宽度，不能靠普通精度的短距抽样直接读出。
