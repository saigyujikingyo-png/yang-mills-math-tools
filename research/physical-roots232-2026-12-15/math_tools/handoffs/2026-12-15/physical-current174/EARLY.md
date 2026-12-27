# 早期已出现信号时，只保留更低的空间频带

2026-12-17，JC97–104。用 [JC1–10](INPUT.md)、[JC46–64](LIFT.md) 及 [JC29](MOVE.md)。不改变首次时长 \(m=m_A\)，允许单份试验用另一个较短的辅助扩散时间。给出一种不用端点网的补充检验及适用限制。

## 1　两个时间在同一个下端中

固定 \(0<\sigma_0<1/4\)，在每格上任选事先给定的实数
\[
       L^2\le u\le m,\qquad p_h(u)\ge\sigma_0,\qquad \alpha=u/m .
 \tag{JC97}
\]
本页仅用 \(u\) 表这个辅助时长，物理长度仍按 JC2 之前的约定。总可取 \(u=m\)。按 JC5、6、7 中 \(m\) 换成 \(u\) 构造 \(W_u,q_u,\gamma_u,X_t^u,I_\gamma^u,\mathbb P_{*,u}\)。于是 \(E I_\gamma^u\ge\sigma_0/2-o(1)\)，星号密度有仅依赖 \(\sigma_0\) 的上端。记 \(\nu_{P,u}\) 是同一替换后的 JC49，\(\chi\) 为 JC36 用的第一份场截断。

固定 \(P\)。用 JC46 中只有零格动量的暂存和最小邻流
\[
 p(t)=\bar e\,[r_P(X_t^u)-l],\qquad
               J_t=K_* a^P(W_u)(X_t^u),\qquad r_P=R/\sqrt M .
 \tag{JC98}
\]
对允许的整数中心取
\[
 \begin{split}
 C^{(u)}_\gamma
  =\min_l\int_0^1 e^{C_*|r_P(X_t^u)-l|^2}
    \left[1+u|D_{W_u}\chi|^2+
       \alpha\big(\nu_{P,u}+\mathscr G(a^P(W_u))\big)\right]\!(X_t^u)\,dt .
 \end{split}                                                       \tag{JC99}
\]
括号中的场量均在 \(X_t^u\) 读取。存在固定常数，允许依赖 \(P,\sigma_0\)，使
\[
        1-\Gamma_m\ge c E_{*,u}[1/C^{(u)}_\gamma]
                                      -C/X-Ce^{-cV}.                \tag{JC100}
\]

**证明。** 在 JC54 中 \(\Pi p=0,\ \Pi B_t=0,\ \theta=1,\ d_l=0\)。JC55–56 的源等式带 \(u^{-1/2}\)，而 JC4 中所有真实末投影的系数仍为 \(m\)。取 \(\varphi=\lambda_\gamma\xi\)，允许任意有符号可测 \(\lambda_\gamma\)。若 \(A=E_U[\lambda_\gamma^2 C^{(u)}_\gamma]\)，JC58 的第一行上端至多 \(C A\)，因为主源只含 \(|q_u|,|\xi|,|\dot\xi|,|\dot\chi|\)，不含 \(J_t\)。输出总量截断的导数仍多 \(e^{-cV}\)，足以吸收 \(m\) 及 \(\alpha^{-1}\le m\)。第三行上端为 \(C A\langle w,Gw\rangle/\alpha\)。第二行仍付 \(C e^{-cV}\sqrt A\)。在 JC64 前求和时，刚好 \(\sqrt{u/\alpha}=\sqrt m\)。逐线选换元信号除 \(C^{(u)}_\gamma\) 作 \(\lambda_\gamma\)，再用 JC52 恢复原信号即得 JC100。这里不能把整个分母都乘以 \(\alpha\)，源项没有这种收益。

## 2　两种低频的交集

\(\Pi_\epsilon\) 同 [JC65](VALUES.md)，取 \(0<\epsilon\le1,\ 0<\mu\le1\)，允许两者随格变化。令 \(\Pi_\mu^H=\mathbf1_{[0,\mu]}(H)\)，对胞表逐分量作用，它和 \(\Pi_\epsilon,K_*\) 交换。令
\[
 Z_\gamma=\tfrac12\operatorname{osc}_{[0,1]}r_P(X_t^u),\qquad
 D_\gamma=\alpha\int_0^1
       |K_*\Pi_\epsilon\Pi_\mu^H a(W_u)(X_t^u)|^2dt .
 \tag{JC101}
\]
\(\Pi_\mu^H\) 为单份原标量辅助生成元的低频，区别于角向谱。令 \(\delta_0=\Pr_{*,u}\{Z_\gamma\le D,\ D_\gamma\le D^2\}\)。有
\[
 \boxed{\quad
 1-\Gamma_m\ge
 \frac{c\delta_0\,e^{-C(1+D^2)}}
      {1+D^2+\alpha\,\delta_0^{-1}(\epsilon^{-2}+\mu^{-1})}
       -C/X-Ce^{-cV}.
 \quad}                                                           \tag{JC102}
\]
同样零概率取零。事实上，[ZR39–40](../physical-zero173/WEIGHT.md) 给 \(E\mathscr G(D a(W_u))\le C\)。因此
\[
 \begin{aligned}
 E\,\mathscr G(a^P(W_u)-\Pi_\epsilon\Pi_\mu^H a(W_u))
 &\le C_P+C\,\epsilon^{-2} E|a(W_u)|^2+
                       C\,\mu^{-1}E\mathscr G(D a(W_u))\\
 &\le C_P(1+\epsilon^{-2}+\mu^{-1}) .
 \end{aligned}                                                       \tag{JC103}
\]
第一项用 JC29，后两项分别移走高格动量和高辅助标量谱。JC6 和星号密度上端把它转到原 \(dt\) 的期望。JC49 的一范有界，\(uE|D_{W_u}\chi|^2\le C e^{-cV}\)。在事件内删去总误差超过其平均固定倍除 \(\delta_0\) 的部分，余下至少一半质量。中心就近选轨道时间均值，如 JC79 所证，除体积指数小例外外 \(\|p\|_\infty\le 2D+1\)。代 JC99–100 即得 JC102。在把 \(\Pi_\mu^H\) 应用于可测类时，可任选一致 Borel 版本，JC6 保证对几乎处处轨道的积分无影响。

取 \(\epsilon^2=\mu=\alpha\)。若损失趋零，则 \(Z_\gamma^2+D_\gamma\) 必在星号律下依概率发散。特别只要 \(u/m\to0\) 而仍有固定的 \(p_h(u)\) 下端，空间上剩下的动量带和单份辅助谱带都收缩到零。对 \(u=m\) 可取任意固定小的两条带。这里不要求第一次四分之一失配以前必有 \(o(m)\) 的时长已有固定信号。

**只读零模的一档。** 由 [TT21](../physical-trace172/PHASE.md)，\(E\mathscr G(a(W_u))\le C L^2\beta^{-3/2}\)。该式允许的辅助上端 \(e^{C\sqrt\beta L^3}\) 对 \(u\le m_A\) 按 [RT83–95](../physical-return171/SMOOTH.md) 可用，且 \(b\) 点规不变。JC29 转给 \(a^P\)。因而若
\[
 p_h(u)\ge\sigma_0,\qquad
       u(1+L^2\beta^{-3/2})\le C m_A,\qquad
 \liminf\Pr_{*,u}\{Z_\gamma\le D\}>0
 \quad\Longrightarrow\quad
                 \liminf(1-\Gamma_{m_A})>0 .                         \tag{JC104}
\]
证明是对 JC99 中整个带 \(\alpha\) 的空间项作同样的 Markov 选线，未再用 JC101 的低谱。可独立使用此条件。它不主张原 \(m_A\) 前有满足前三项的 \(u\)。

## 3　反向见证及物理边界

* **零模假峰。** 只检查单份判据的逻辑。令输入仅有零模，原作用归一位置 \(y(t)=n\,w((t-1/2)e^{b n^2})\)，\(w\) 为支撑于 \([-1,1]\)、在 \([-1/2,1/2]\) 为一的固定光滑函数。设校正量 \(z(t)=y(t)\)，故 \(r_P=0\)。取 \(m\ge L^2 n^4 e^{4bn^2}\)，\(L\) 充分大可让 \(\log m=o(V)\)。则 \(a_0=\dot y/\sqrt m\) 一致为 \(O(1/L)\)，但原零模极差趋无穷，原 [ZR84](../physical-zero173/FREQUENCY.md) 的下端至少 \(e^{(C_3/4-b)n^2}\)，可取 \(0<b<C_3/4\)。校正读数的有向差全为零。这说明旧式的单一扣量门槛不能替代 JC68 的整族检验。这里只造了数表，未把它说成具有 JC12、14 的真实 Wilson 轨道。
* **面归胞。** 在 \(8^4\) 取 \(U_{x,1}=\exp(\boldsymbol i\pi x_0/2)\)，其他根恒一，所有 \(01\) 面为 \(\boldsymbol i\)。六面合力逐根为零。取 \(x=(4,0,0,0)\) 的正 1 根沿 \(\boldsymbol i\) 左乘，两张相关 \(01\) 面落在不同起点胞，按面起点归胞的两个一阶导数为 \(\pm\sqrt\beta\)，总平方 \(2\beta\)。同一根只替换一次，JC66 却无一阶变化。这是真实 Wilson 函数的逐场反查，不能据此推论 JC73 的平均上端失败。
* **单色与三色自由场。** 沿 [磁亲和](../physical-cross118/README.md)、[自由模检查](../physical-noether168/CHECKS.md)，紧致 \(U(1)\) 两个切面的唯一混合奇异值是面实部绝对值，可为零。JC57 回真实投影需要 \(S^3\) 的两个单位奇异值。\(v_i=\coth(\pi i/32)\) 时 Maxwell 磁亲和上端 \((4v_1v_3/(v_1+v_3)^2)^a\) 在 \(a=1,3\) 约为 \(0.7594,0.4379\)。横模 \(a_{\rm lat}E=2\operatorname{arsinh}\sin(\pi/N_x)\)，方盒 \(x=Y_{\rm phys}\) 加细给 \(Y_{\rm phys}E\to2\pi\)。固定横宽 \(x\) 延柱时 \(E\to2\pi/x\) 仍为正，随后放大横宽该值趋零。固定纵轴 \(Y_{\rm phys}\) 而放大横宽也有 \(Y_{\rm phys}E\to0\)。JC81 的固定辅助时间快波动本身在高斯场也存在。
* **等边伴随物质与热边界。** 两味伴随 Dirac 的形式两圈多项式 \(2-40z\) 在 \(1/20\) 消失。物质或热边界超对称理论会改变 \(f,\mathcal M\)、条件律和 JC21 的漂移。没有判定 Banks–Zaks 或其他共形窗口。\(1+3e^{-t/2}\) 有界且严格对数凸也不提供所需的横向极限。
* **固定物理 Ising 临界。** 固定 \(Z_c\) 时 \(Z_c/u_j\to0\)，固定 \(N_\tau\) 加细时 \(N_\tau a_{\rm lat}\to0\)，均区别于本轮同比四圆。JC104 没有跨热临界点的统一性。
* **紫外双模。** 单位实正弦、余弦在每点平方和为常数，中心化对角迹能同时消掉最低非零模和 \(k=\pi/2\) 的紫外模，后者辅助二次根 \(8\sin^2(k/2)=4\)。JC11 的 \(2\lambda\) 也属于辅助时钟。未把裸格衰减、动作滤波或固定厚度实验识别成物理传递能量。
