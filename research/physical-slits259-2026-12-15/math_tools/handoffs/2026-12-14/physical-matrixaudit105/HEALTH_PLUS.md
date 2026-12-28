# 把热迹比较推进到较短的圆

这是对 [HEALTH §4](../physical-matrixwell105/HEALTH.md) 的独立加强。沿用该文原行、直接项、实际 \(\beta\)、实际 \(B_{n,\beta}\) 及健康域条件，保留任意闭合平移。这里只讨论**给定中间格的显式积分**。记
\[
 \delta=(n\beta^{1/3})^{-1},\quad \tau=T\delta,\quad
 \Gamma=2+n+y+W+\log\beta,\quad \lambda=T^{-1/2}=\sqrt{\delta/\tau}.
\]
保留原行全体时，在 \(\Gamma\) 中用截到超多项式精度的字长 \(W=\lceil(1+\log x_m)^6\rceil\)。\(\mathcal P\) 仍指 \(C\Gamma^C\) 且可取不同固定幂。这里 \(\Gamma\) 至多是 \(\log\beta\) 的固定幂。

**结论。** 存在固定常数 \(B,C_1\)，对
\[
                 n\Gamma^B\le T\le C/\delta
\]
有 [HEALTH (H3)](../physical-matrixwell105/HEALTH.md) 的任意负幂绝对尾界，且对文中任意 \(0\le\chi\le1\)、\(\chi=1\) 于 \(\mathcal D_P\)、 \(P>1/2\)，有
\[
 \frac{e^{-T B_{n,\beta}}\int \chi\,\mathscr W\,dU}
      {\operatorname{Tr}e^{-\tau{\bf H}}}
             =1+O(\Gamma^{C_1}/\sqrt T).                        \tag{E1}
\]
\(B\) 可选到使右端误差乘 \(\log\beta\) 仍趋零。特别对任意固定 \(0<\zeta<1/3\)，在
\[
             \beta^{-1/3+\zeta}\le\tau\le C
\]
有统一相对误差 \(O(\beta^{-1/6+o(1)}\tau^{-1/2})\)。若只需后一结论，下文所有 \(\Gamma^{-p}\) 可改为 \(\beta^{-\gamma}\)，其中 \(0<\gamma<\min(\zeta,1/80)\)，无需选 \(B\)。

证明只用三项改动。保留 (S4) 给出的时间总长，单独截掉不典型的扭转端点，最后使用势能平方根和实际括号。以下详列幂次，避免把 \(\tau^{-1}\) 藏进 \(\mathcal P\)。

## 1　先取较大的中心图

固定 \(0<\tau\le C\)。以下可先按 \(\tau\le1\) 论证，余段已有 (H5)。把 [FAR](../physical-matrixwell105/FAR.md) 和 [SLICE](../physical-matrixwell105/SLICE.md) 中的中心判据改为 \(\rho(H)<d_0=\Gamma^{-p}\)，其中 \(p\) 为足够大固定数。保留 (F2) 与高时间频率界 \(s=\beta^{-1/80}\)。因 \(T\le C/\delta\)，原来的偏差盒、交换子、复酉近似上端仍成立。高频换元的对数代价
\[
       \mathcal P\{1+T(s+\beta^{-1/24}/s)\}
                    =o(Td_0/n)
\]
只需 \(B>p+C'\)，因为 \(\Gamma\) 为对数幂。即使 \(Ts<1\)，丢失的零频率也由 \(1\) 项支付，\(\log(1/s)\) 已含于 \(\mathcal P\)。(F4) 给出的损失至少 \(cTd_0/n\)，取 \(B>p+2\) 后远区质量小于任意 \(\beta^{-N}\)。圆长也大于任何本次要用的固定字长窗口。

(S1) 的逐片逆、唯一性和椭圆性只要求 \(\mathcal P d_0\) 足够小，取 \(p\) 充分大。所有出现的固定幂都由逆微分、至多固定阶的符号导数及字长矩给出，不依赖 \(p,B\)。例如可在半径 \(d_0^{1/2}\) 内先保证 (S1) 及 (S4) 的条件数上界。 (S7) 与慢卷积行列式的时间格别名只需二阶分部积分，对数误差即为 \(O(\mathcal P/T)\)。该精度已够用，不要求它在本区间小于任意 \(\beta\) 的负幂。

## 2　球外保留整个 \(\tau\) 因子

沿用 [SLOW](../physical-matrixwell105/SLOW.md) 的 \(Q,w,R\)。令 \(A_{\rm d}=\delta\sum V(w_j)\)，\(\eta=d_0^{1/4}\)。在 (S4) 上
\[
 \|\nabla w\|_2^2\le\mathcal P\tau,\qquad
 \delta R\le\mathcal P d_0,\qquad
 r_x\le\mathcal P\delta R .
\]
第一式来自 \(\beta S\delta^2=V_s/\delta\)，并使用 (S4) 右端为 \(T\mathcal P\)。(Q1) 的混合项用 Young 不等式，付 \(\eta\beta S\|c\|^2+\mathcal P\eta^{-1}T r_x^2\)。(Q2) 换势能的加性项至多 \(\mathcal P\eta^{-1}\delta R^2\|\nabla w\|_2^2\)。加上 (S3)、(S6) 后，快高斯上界仍单独保留 \(e^{T\mathcal P\|v\|_\infty}\)，其二阶矩有界。其余慢指数误差满足
\[
 \begin{split}
 |E|&\le o(1)+C\eta A_{\rm d}
       +\mathcal P(\delta R+\eta^{-1}\tau\delta R^2)\\
 &\le o(1)+C\eta A_{\rm d}+\theta_\beta\tau R,\qquad
 \theta_\beta\le\mathcal P(T^{-1}+d_0^{3/4}).
 \end{split}                                                     \tag{E2}
\]
\(r_x\|c\|^2\) 的相对项已用 \(\mathcal P d_0\le\eta\) 吸收。取 \(p\) 及随后 \(B\) 充分大，使 \(\theta_\beta(\log\beta)^2=o(1)\)。这一步避免了额外要求 \(\tau\gg\beta^{-\gamma/2}\)。

按 [LIMIT (L1)](../physical-matrixwell105/LIMIT.md) 原证明，若 \(L\ge C'/\tau,\ \delta L\le c_0\)，离散桥在 \(L\le R\le2L\) 上乘 \(e^{-A_{\rm d}/2}\) 后的质量至多
\[
                  C\tau^{-d/2}L^d e^{-c\tau L}.                  \tag{E3}
\]
每个完整块用 \(\lceil 1/(\delta L)\rceil\) 步，前段可放 \(c\tau L\) 块。偏差桥的例外概率 \(C e^{-cL^2/\tau}\) 更小。连续桥在任意这样的半径上同式成立且不需 \(\delta L\le c_0\)，可对每个固定 \(\tau,L\) 用更细网格取极限。由 (E2)，取
\[
                    L_*=\tau^{-1}(\log\beta)^2 .
\]
大于 \(L_*\) 的壳在原积分的必需区间内均满足 \(\delta R\le\mathcal P d_0\)，且由 (E3) 与 \(\theta_\beta=o(1)\) 给任意负幂尾。连续桥球外同样。这里没有把 (E3) 施于任意大的离散半径。

## 3　先删扭转漂移，再限真实括号

统一用连续桥 \(W\) 和格点 \(w_j=W(j\delta)\)，起点 \(a\)，终点 \(Oa\)，\(O=\operatorname{Ad}k\) 同时作用，底为 \(p_\tau(a,Oa)\,da\,dk\) 乘单位概率的偏差桥。记 \(A_{\rm c}=\int_0^\tau V(W(s))\,ds\)，\(A_{\rm d}\) 如上。连续和格上两边可取共同域 \(R\le L_*,\ \sup|W|\le 2L_*\)。连续一边删去的路径由 (E3) 的连续版控制。格上一边只需在格点之间补上自由条件桥，格点未越过 \(L_*\) 而连续桥越过 \(2L_*\) 的费用由桥尾控制。

起点体积和自由核最多损失 \(C L_*^d\tau^{-d/2}\)，它可以是 \(\beta\) 的固定正幂。以下删除的事件均有任意负幂的**绝对**费用，故能支付这项损失。格上一边在上述球内的 (E2) 只多有界因子及 \(e^{-A_{\rm d}/2}\)。取固定 \(1/2<P'<\min(P,1)\)，依次要求
\[
\begin{split}
 |Oa-a|&\le \sqrt\tau\log\beta,\\
 \sup_{s\le\tau}|W(s)-a|&\le C\sqrt\tau\log\beta,\\
 \sup_{j,\,0\le h\le\delta}|W(j\delta+h)-w_j|
                          &\le\sqrt\delta(\log\beta)^{P'} .
\end{split}                                                      \tag{E4}
\]
第一项直接由 \(p_\tau\) 的指数，第二项由偏差桥反射界。第三项的漂移至少比 \(\sqrt\delta\) 小一个 \((\log\beta)/\sqrt T\) 因子。把偏差桥写成 \(B_s-(s/\tau)B_\tau\)，先去掉 \(|B_\tau|>\sqrt\tau\log\beta\)，再对各步用反射界和并集即得。若只用球半径控制漂移，会丢失这个时间范围。

由括号的双线性和 \(L^2\) 范数的反三角不等式，
\[
 |\sqrt{A_{\rm d}}-\sqrt{A_{\rm c}}|
       \le C L_*\sqrt\tau\,\sqrt\delta(\log\beta)^{P'}
       \le\mathcal P\lambda.                                    \tag{E5}
\]
所以可在两边同时要求 \(A_{\rm d},A_{\rm c}\le(\log\beta)^2\)。若一个超过阈值，另一个的平方根也至少 \(\tfrac12\log\beta\)，用各自势能权支付。此后 (E5) 也给 \(|A_{\rm d}-A_{\rm c}|\le\mathcal P\lambda\)。

存在一个格点满足 \(|C(w_j)|\le C\tau^{-1/2}\log\beta\)，否则与 \(A_{\rm d}\) 上界矛盾。结合 (E4)，整个离散路径都有
\[
             \|C(w)\|_\infty\le\mathcal P\tau^{-1/2}.             \tag{E6}
\]
确实从该点到任一点，括号变化至多 \(C L_*\sqrt\tau\log\beta\)。由 \(N(1)=1\) 和 Fourier 系数一次绝对矩，(Q2) 还给
\[
 \|Q-w\|_\infty\le y^C\|\nabla w\|_\infty,\qquad
 \|Q-w\|_2\le y^C\|\nabla w\|_2\le\mathcal P\sqrt\tau .
\]
第一式对每个移位逐步望远镜，跨缝延拓仍等距。故 \(\|Q\|_\infty\le\mathcal P/\tau\) 且 \(\|C(Q)\|_\infty\le\mathcal P\tau^{-1/2}\)，后一式只多 \(\mathcal P L_*\sqrt\delta\le\mathcal P\tau^{-1/2}\)。同理
\[
 \left|\sqrt{{\cal V}_\delta(Q)}-\sqrt{A_{\rm d}}\right|
     \le\mathcal P L_*\sqrt\delta\,\|Q-w\|_2
     \le\mathcal P\lambda .                                     \tag{E7}
\]
两份势能本身之差也至多 \(\mathcal P\lambda\)。

## 4　回到实际格权及精度

上述域上
\[
 \begin{split}
 r_x&\le\mathcal P/T,\quad \beta S\|e\|^2\le\mathcal P T,\quad
                           \beta S\|c\|^2\le\mathcal P,\\
 \|e\|_\infty&\le y^C\delta^{3/2}(\log\beta)^{P'},\qquad
 \|c\|_\infty\le\mathcal P\delta^2\tau^{-1/2}
          =\epsilon\, n^{-3/2}\mathcal P/\sqrt T .
 \end{split}                                                     \tag{E8}
\]
\(\epsilon=\beta^{-1/2}\)。下行第一式中的损失只能用 \(y^C=(\log\beta)^{o(1)}\)，这由 \(N(U)\) 的固定阶系数矩保证。第二式用的是 (E6)，若把真实括号粗估为 \(\|Q\|_\infty^2\)，幂次会变坏。

对给定 \(x,k\) 的快高斯，按 (H3) 的证明保留
\(\|v\|_\infty\le\epsilon\mathcal P\) 和
\(\|L^{\rm dir}_{x,k,b}v\|_\infty\le C y^C\epsilon(\log\beta)^{P'}\)。两边删失均小于任意负幂，格上一边先用 (E2) 前保留的二阶矩。直接面余项 \(O(\epsilon^2\mathcal P)\)，故所有面均在 \(\mathcal D_P\) 内，这证明加强的 (H3)。反向由 \(P'<1\) 得 (F2) 的补集，且
\(\rho(H)\le C n(r_x+\|z\|_\infty)=o(d_0)\)，落在唯一的中心图。生成侧的条件高斯可先在 \(R\le L_*,\ r_x\le\mathcal P/T\) 内定义。超出有效图的球外连续桥已单独估计。

共同比较域上，(S3)、(S6) 给 \(\mathcal P/T\)，(S5) 给 \(T\epsilon\mathcal P\le\mathcal P/\sqrt T\)，因为 \(T^{3/2}\epsilon\le C n^{3/2}\)。由 (E8)，(Q1) 三项的总费用至多
\[
          \mathcal P(Tr_x^2+\sqrt T\,r_x+r_x)\le\mathcal P/\sqrt T .
\]
再用 (E5)、(E7) 以及 §1 的别名误差，直接逐场按 \(e^{\pm\mathcal P/\sqrt T}\) 夹住两边的权。共同底包括相同的点 Haar 和条件快高斯，无需另把起点体积乘入**相对**误差。好域外均是任意负幂的绝对费用，分母至少 \(e^{-C\lambda_0}>0\)，可统一吸收。

为明确常数的次序，所有固定导数、秩、图和误差的 \(\Gamma\) 幂先由上游有限次估计选出。由 (S1)、(S4) 和 (E2) 的小量要求取 \(p\) 充分大。最后取 \(B\) 充分大以满足 §1 的远区吸收、\(W=o(T)\)、(E4) 的漂移、(E8) 的中心图和截断要求，并使 \(\Gamma^{C_1+1}/\sqrt T=o(1)\)。所有这些要求只给 \(B\) 的有限个固定下端。证 (E1)。

**正向衔接。** 三维时 [HOT (T1)](../physical-matrixwell105/HOT.md) 的括号内常数也保持，因为 (E1) 相对误差乘 \(1+\log(1/\tau)\) 趋零。\(T/n\) 已可从足够大的固定对数幂起取值，因而与 [第 104 轮 §13](../physical-curvature104/README.md) 的增长区间在时长上有重叠。该事实只比较适用尺度。两个不同积分之间的回传仍需单独的密度或倍时长比证明。

## 5　与第 104 轮重叠时的前因子

令 \(r=T/n\)，取 \(\Gamma^B\le r=o(\beta^{1/3})\)，故 \(\tau=r/\beta^{1/3}\downarrow0\)。[HOT (T1)](../physical-matrixwell105/HOT.md) 与 (E1) 对三维给
\[
 \begin{split}
 e^{-TB_{n,\beta}}\int \chi\,\mathscr W\,dU
  ={}& A_G\,V_s^{3/2}\,\beta^{3/2} r^{-9/2}\\
    &{}\cdot\left[\tfrac14\log\beta+\kappa_G+1
             +\tfrac14\log V_s-\tfrac34\log r+o(1)\right] .
 \end{split}                                                      \tag{E9}
\]
此处 \(A_G,\kappa_G\) 是 [第 104 轮 §4、§12](../physical-curvature104/README.md) 的常数。确实 \(\operatorname{Ad}:G\to SO(3)\) 有 \(|F|\) 个原像，微分在旋转向量坐标下放大 \(\lambda\) 倍。故 \(\operatorname{vol}G=|F|8\pi^2\lambda^{-3}\)，于是
\[
 A_G=(2\pi)^{-9/2}\frac{N_F}{\operatorname{vol}G}
                     32\pi^6\lambda^{-6}
       =\frac{\nu_G}{4\sqrt{2\pi}\lambda^3}.
\]
代 \(s=(\lambda^2/V_s)^{1/3}r/\beta^{1/3}\) 到 (T1)，且
\(\kappa_G=(\gamma_{\rm E}+\log 2)/4-1-\tfrac12\log\lambda\)，即得 (E9)。\(D>3\) 时同理由 (T9) 得
\[
   e^{-TB_{n,\beta}}\int\chi\,\mathscr W\,dU
        \sim A'_G V_s^{D/2}\beta^{D/2} r^{-3D/2}.
\]

**精度边界。** \(\beta/(c_G H)\to1\) 可把 (E9) 括号内的 \(\log\beta\) 换成 \(\log(c_G H)\)，也足以在只有相对 \(o(1)\) 要求时替换前因子。但若括号内还要求加性 \(o(1)\)，前因子 \(\beta^{3/2}\) 改成 \((c_G H)^{3/2}\) 还需
\[
   \left|\beta/(c_G H)-1\right|\,\big[1+\log(1/\tau)\big]=o(1)
\]
或等效的独立消去。反例可取 \(\beta=c_G H(1+1/\log H)\) 和 \(r=H^{1/6}\)（按实际格数取最近整步）。原括号首项为 \(\tfrac18\log H+O(1)\)，错误替换会抹去 \(3/16\) 的常数修正。若只看对数热迹的 \(o(1)\) 或同层相同前因子的比值，精度要求相应不同。以上一律保持 \(B_{n,\beta}\) 在该层实际值。
