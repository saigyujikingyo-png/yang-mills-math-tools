# 按逐号校验分决定比较精度

2026-12-17。接 [CT1–2](../physical-contact176/INPUT.md)、[CT34–45](../physical-contact176/ISOLATE.md) 和 [CT56–60](../physical-contact176/VARIABLE.md)。本页只动选择哪个报告振幅，不改变原场、标签或时间。所有短时核在同一个真实格上。所有逐点不等式均对核的原概率版本使用。

## 1　预算给出的档位

普通 S1 无界支按原历史取限。四维基本表示 SU(2)，原两片号 \(A\) 共 \(M=X+O(1)\) 个，\(X=K_n(1)^2/K_n(2)\) 在空间 \(u_n(4,8,32)\) 取。原工作圆 \(La_{\rm lat}=16u_n\)，\(8\mid L\)。物理周长记一，\(\ell=\log X,\ c=O(1),\ W_t=e^{ct}T_t,\ X_c=\operatorname{Tr}W_1=X+O(1)\)。保留 CT1 的二差，EC4 的同一真标签，CT34 的内空隙与真短时正核。用 CT56 的 \(m=1024\) 个大组，16 段，\(n=8\)。给定 \(0<\delta<1\)，约定
\[
 r=\lceil K\ell/\delta\rceil,\qquad K=4096,\qquad
 b'=\lfloor\Delta L/r\rfloor/L,\qquad
 q\sim\Delta B/(512r),\qquad
 B=\lceil A_\delta\ell^{3/4}\rceil.
 \tag{FP1}
\]
\(K\) 只在 FP1 中表示常数。这里 \(\Delta\) 是 CT34 的段内长度，\(q\) 为取至 \(16/L\) 整倍的短组长度。先定 \(\delta,A_\delta\)，随后才取层限。按 CT34 读 \(r\) 个中心报告，报告时间半宽 \(w=o(L/\ell)\)。

先算 CT36、CT58 所用的总分 \(\tilde b_j\)，**暂不加虚票项**。把大组部分单列为 \(b_j\)。无主根的坏行按固定正数收费。沿 [B1、B12](../physical-bands140/README.md) 在实际热长 \(\gg\ell^{-1/3}\) 设同一短时包络。这里 \(q\asymp_\delta\ell^{-1/4}\)，故 CT58 给
\[
 \sum_j b_j\le C,\quad
 \sum_j\tilde b_j\le C\exp(C/q^3)\le e^{B/2}.
 \tag{FP2}
\]
末步用 \(q^{-3}\le C\ell^3/(\delta^3 B^3)\)，常数不依赖 \(A_\delta\)，取其充分大。下文也可直接假设 FP2 加 CT36 的逐号推论。增加一个极小的分数 \(e^{-\ell}\) 无必要。

先取 \(\tilde b_j\le e^{-B}\) 的行，对每行赋整数
\[
 s_j=\lfloor \min(\ell,-\log\tilde b_j)\rfloor,\qquad
 \epsilon_j^2=\delta s_j/\ell,\qquad B\le s_j\le\lfloor\ell\rfloor .
 \tag{FP3}
\]
零分按最高档。对每个 \(s<\lfloor\ell\rfloor\) 该档数目至多 \(e^{s+1+B/2}\)。最高档用 \(M\le 2e^\ell\)。故各档数目一律至多 \(C e^{3s/2}\)。

取 [EC12](../physical-echo174/BRIDGE.md) 的参数 \(\epsilon=e^{-s_j/2}/2\)，对各号单独造票 \(w_{hj}\)。在同一后验上各 \(\psi_j\) 都在 \((1/2,1]\) 才可能非零，故仍有 \(\sum_j w_{hj}\le1\)。现才加入虚票分
\[
 b'_j=\sum_h b_{2o/L}({\bf1}_{B_h\ne j,\, w_{hj}>3/5}).
\]
每组事件互斥，EC3 给 \(\sum_j b'_j\le C\)。再删除 \(b'_j>e^{-B}\) 的号，保留集记 \(J\)，不重排档位。由 FP2 和虚票总分
\[
                      M-|J|\le e^{3B/2}+C e^B .           \tag{FP4}
\]
先定档再校验可防止票的阈值和校验定义互相依赖。

## 2　条件于大组的一次比较

原报告记 \(C\)，\(\mu_j={\cal L}(C\mid A=j)\)，\(v_j=\sqrt{d\mu_j/d\nu}\)，\(\nu=\sum p_j\mu_j\)。距离取 \(h^2(P,Q)=2-2{\rm Aff}(P,Q)\)，无二分之一。大组之间读报告的弧律 \(\omega_j\) 按 CT21，在弧的两端放大组主向量 \(f_j\) 后归一。

FP2 后的每行可用共同阈值 \(e^{-B}\) 作 CT36–43 和 CT59–60，无须按档再换短组。具体取 \(\xi=e^{-B/2},\ \tau=e^{-B/4}\)，在短组失败核 \(D'_j\) 下截到 \(D'_j f'_j\le\tau f'_j,\ f'_j>0\) 的片集 \(\Omega_j\)。对支撑于其上、垂直于 \(f'_j\) 的向量，\(W_q\) 的 Rayleigh 商至多 \(2\tau\)。实际每步与短组用同一谱的幂，故
\[
 \frac{b'}q\log\frac1{2\tau}\longrightarrow 128,\qquad
               (2\tau)^{b'/q}<1/64.                      \tag{FP5}
\]
这一步只在谱上作凹插值，中心的倾斜报告核还必须逐元非负。CT40 在片集外乘 \(1/8\)，取修正算子主向量后得到单步概率表 \(\zeta_j\)。CT41、CT60 给
\[
 \sup_j h(\zeta_j,\mu_j)\le C e^{-B/8},\qquad
 \sup_j\omega_j\{N_j>0\}\le C r e^{-B/2},                 \tag{FP6}
\]
\(N_j\) 数 \(r+1\) 张分片有几张出了 \(\Omega_j\)。它从不交给判别器。对某一对 \(j,k\)，取
\(f=(d\zeta_k-d\zeta_j)/(d\zeta_k+d\zeta_j)\)，在两者皆零时置零。比较 \(r\) 次读数中 \(f\) 的均值与两期望中点。按 CT43–44，
\[
 \omega_j\{N_j=0,\ k\text{ 获胜}\}
       \le C\exp[-15r h^2(\zeta_j,\zeta_k)/4096].
 \tag{FP7}
\]
门外因子全部留在同一普通圆的两端，未制造 \(r\) 个独立场。

## 3　近距时优先给小档

写 \(d_{jk}=h(\zeta_j,\zeta_k)\)。**所有**配对共用同一段的 \(r\) 个报告。每对只给一个胜者。

* 若 \(d_{jk}\le\max(\epsilon_j,\epsilon_k)\)，给 \(s\) 较小者，同档取较小编号。
* 否则用 FP7 的检验，平手取较小编号。

令 \(l_j\) 为该号输掉的最大距离，无败局取零，取 \(l_j\) 最小的 \(k_*\)。固定真实行 \(j\)。如果它在大于 \(\epsilon_j\) 的距离输掉，第一种情形不可能，因为较大阈值只会属于较大的档。第二种情形对于每个 \(s_k=s\) 的对手须在大于 \(\max(\epsilon_j,\epsilon_k)\) 处犯错。故
\[
 \begin{split}
 \omega_j(l_j>\epsilon_j)
 &\le C r e^{-B/2}
   +C\sum_{s=B}^{\lfloor\ell\rfloor}
          e^{3s/2-15\max(s,s_j)}\\
 &\le C(r e^{-B/2}+e^{-13B}) .
 \end{split}                                               \tag{FP8}
\]
第一项只收一次。若 \(l_j\le\epsilon_j\)，则 \(l_{k_*}\le\epsilon_j\)，两者直接交手必有一败，故 \(d_{jk_*}\le\epsilon_j\)。FP6 和 \(\min\epsilon_j=\sqrt{\delta B/\ell}\) 给出
\[
 \sup_{j\in J}
 \omega_j\{\|v_{k_*}-v_j\|>2\epsilon_j\}
            \le C(r e^{-B/2}+e^{-13B}).                   \tag{FP9}
\]
同一规则不读真实档位。若一律以最小阈值判别，最大档的对手可有 \(O(X)\) 个，为求同一上端便需把 \(r\) 放大 \(\ell/B\) 倍。这里未丢掉小档在付梯度时所需的额外精度。

从 16 段各得一个向量。取覆盖至少 9 个输出的最小半径球，球心限于这 16 个向量，平手取第一，记其中心为 \(\widehat v\)。若任意 9 个在 \(2\epsilon_j\) 内接近同一 \(v_j\)，则球半径至多 \(4\epsilon_j\)，两个 9 元集有交，故
\[
                     \|\widehat v-v_j\|\le6\epsilon_j.   \tag{FP10}
\]
投票无需预知 \(\epsilon_j\)，不要求 16 段互相独立。
