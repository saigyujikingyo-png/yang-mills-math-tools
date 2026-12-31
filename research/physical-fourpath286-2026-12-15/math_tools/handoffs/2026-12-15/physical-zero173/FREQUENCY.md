# 给定一条流线后的两个一维问题

2026-12-17，ZR70–84。沿 [ZR53–69](LIFT.md)。\(T\) 仍为固定两份、固定同名整色的原核，\(m=m_A\)。第一节把整条流线的硬取舍换成可有正负的时间函数，给无额外假设的定量反向。第二节给暂存量和邻胞流的二次变分解，第三节区分两种费用。

## 1　允许沿线改变试验振幅

固定 [ZR42](MARK.md) 的同一短时 \(s\)，取 \(b_s=P_s b\)。对每个实符号和起点 \(U\)，记 \(\gamma\) 为 [ZR4](CURRENT.md) 的流线。保持 ZR53 的约束与 \(c_l=l\sqrt M\)，对任意实 \(\varphi\in H^1_0(0,1)\) 取
\[
 \begin{aligned}
 I_\gamma(\varphi)
  &=\int_0^1 j_t(\varphi q(X_t)-\dot\varphi)b_s(X_t)\,dt
    =\int_0^1\varphi j_t\,\frac d{dt}b_s(X_t)\,dt,\\
 A_\gamma(p,J,\varphi)
  &=\int_0^1 e^{C_3|p|^2}
       \left(|\dot\varphi|^2+|\varphi|^2(\nu(X_t)+|J_t|^2)\right)\,dt,\\
 \Xi_\gamma&=\sup_{l,p,J,\varphi}
         \frac{|I_\gamma(\varphi)|^2}{A_\gamma(p,J,\varphi)}\in[0,C].
 \end{aligned} \tag{ZR70}
\]
\(0/0=0\)。\(I\) 的第一式给统一上端，因为 \(|j_t|\le e^2,\ |q|\le2,\ |b_s|\le1,\ \nu\ge1\)。允许 \(\varphi\) 只读某个短子段，也可以在两段上取反号。对固定的 \(p,J\)，最后一个上确界是单区间正算子的预解型
\[
 \langle d,\mathcal L_{p,J}^{-1}d\rangle,\quad
 d(t)=j_t\frac d{dt}b_s(X_t),\qquad
 \mathcal L_{p,J}=-\partial_t(e^{C_3|p|^2}\partial_t)
                  + e^{C_3|p|^2}(\nu(X_t)+|J_t|^2)
 \tag{ZR71}
\]
并用 Dirichlet 端点。此式按弱二次型定义，\(A\) 为 \(H^1_0\) 上的等价范数平方，等价常数可依赖流线。固定格上 \(p\in H^1\) 有界，\(\nu\) 有界，\(J\in L^2\)，一维 \(\varphi\) 连续。故 Riesz 配方直接得 ZR71。

无条件有
\[
 \boxed{\quad
 \mathcal D_{m_A}(Jb)\ \ge\ c E_U\Xi_\gamma-C e^{-cV},\qquad
       1-\Gamma_{m_A}\ \ge\ c' E_{\sigma,U}\Xi_\gamma-C'e^{-c'V}.
 \quad} \tag{ZR72}
\]
特别，若 \(1-\Gamma_{m_A}\to0\)，则在原实符号和同一单份原律联合下，**所有**允许的时间试验最优值 \(\Xi_\gamma\) 依概率趋零。这里没有对原扩散的两个端点、整段极值或层权谱加条件。

**证明。** 允许每条线各选 \(l,p,J,\varphi\)，用 \(\varphi,\dot\varphi\) 代替 [ZR57](LIFT.md) 中的 \(\xi,\xi'\)。起点固定后仍按时间作一次弱分部，端点为零。令 \(A=E_\gamma A_\gamma\)。原 ZR62、65 的平方费用均改为 \(C A\)，不用加一。具体地，ZR64 的输入变为 \(\int_l e^{C|p|^2}|\varphi|^2|W|^2\)，源项变为 \(\int_l e^{C|p|^2}(|\dot\varphi|^2+|\varphi|^2(1+|B|^2))\)。ZR67 的时间积分用 \(|\varphi||B|\)，ZR69 改用 \(\int_l e^{C|r|^2}|\varphi|^2\)。时间 Cauchy 的另一因子始终至多 \(\int_0^1 1\,dt=1\)。所有截断余项仍为 \(Ce^{-cV}\sqrt A\)。去截断后将 \(P_s\) 移到 \(b\) 而不替回原 \(b\)，所以主项**恰是** \(E_\gamma I_\gamma(\varphi)\)，不再需要 \(p_b(1)\) 扣款。由 ZR60 和 SH5，
\[
 |E_\gamma I_\gamma(\varphi)|
   \le C\big(\sqrt{\mathcal D_m(Jb)}+e^{-cV}\big)
                         \sqrt{E_\gamma A_\gamma(p,J,\varphi)} .
 \tag{ZR73}
\]
对每个给定起点把已选的 \(\varphi\) 再乘 \(I_\gamma/A_\gamma\)，分母零取零。左右各出现同一 \(E_\gamma(I_\gamma^2/A_\gamma)\)，故得到逐线商的期望上界。

可测性可这样核对。对每个 \(p\) 取 \(J=K_*(a-\dot p/\sqrt m)\)，这是逐时最小欧氏范数邻边流。\(p\) 的胞均值已由 \(Y(X_t)-c_l\) 确定，零和部分可用有理折线在 \(H^1\) 逼近，\(\varphi\) 同理。\(H^1\) 收敛给一致收敛，\(J\) 在二范收敛，故 \(A,I\) 连续。对非零分母先在前 \(n\) 个试验上取最大，按最小标号决胜，最后单调收敛。上述缩放后的平方费用至多固定常数。这样得到第一式，第二式用 ZR3 和 [SH6](../physical-shell169/DUAL.md)。

**哪些流线真有信号。** 取原先的 \(\xi\)，令 \(I_\gamma=I_\gamma(\xi)\)，
\[
 E_{\sigma,U} I_\gamma
   = E_\sigma\langle b,P_{1+s} R_m(H)b\rangle
   \ge\tfrac12[p_h(m)-p_h(1+s)]\ge1/8-o(1).
 \tag{ZR74}
\]
第一步用 ZR5 及 \(\int\xi'=0\)，第二步用 \(R_m\ge(1-P_m)/2\)，最后 \(p_h(1+s)\le2p_h(1)\)。故 \(\mathbb P_*\) 按 \(I_\gamma^2/E I_\gamma^2\) 从联合原律改权时，密度有绝对上端。令
\[
 C_\gamma=\inf_{l,p,J}\int_0^1
          e^{C_3|p|^2}(\nu(X_t)+|J_t|^2)\,dt\ \ge1 .
 \tag{ZR75}
\]
由于固定的 \(\xi,\xi'\) 有界，ZR72 给
\[
  1-\Gamma_m\ge c E_*[1/C_\gamma]-Ce^{-cV},\qquad
  \mathbb P_*\{C_\gamma\le R\}\le C R(1-\Gamma_m+e^{-cV}).
 \tag{ZR76}
\]
可用正比例有信号的线得到固定下端。无需所有起点的费用紧，也不再需要一只预定的丢弃比例。若 \(\Xi_\gamma\to0\)，只得到一条必要障碍，未证明反向等价。

## 2　时间导数和格差分放在同一预解式内

令 \(a(t)=a(W)(X_t)\)。空间作酉 Fourier，时间用 \(\sqrt2\sin(k\pi t)\) 展开 \(a,J\)，用常数和 \(\sqrt2\cos(k\pi t)\) 展开 \(p\)。记格差分列 \(\delta_\theta=(1-e^{i\theta_\nu})_{\nu=0}^3,\ \omega_\theta=|\delta_\theta|^2,\ d_k=k\pi/\sqrt m\)。令 \(A_{\theta k}\) 为 \(a\) 的相应系数，\(k\ge1\)。沿 ZR53 所有约束，若暂让中心是任意实数，则
\[
 \boxed{\quad
 \min_{c,p,J}\int_0^1 (|p|^2+|J|^2)\,dt
   =\sum_{\theta,k\ge1}\frac{|A_{\theta k}|^2}{\omega_\theta+d_k^2},
 \quad
 p_{\theta k}=\frac{-d_k A_{\theta k}}{\omega_\theta+d_k^2},
 \quad J_{\theta k}=\frac{\delta_\theta A_{\theta k}}{\omega_\theta+d_k^2}.
 \quad} \tag{ZR77}
\]
和号中的 \(\theta\) 遍历所有格动量，含零。确实每项解
\(A_{\theta k}=-d_k p_{\theta k}+\delta_\theta^*J_{\theta k}\)，
这是余弦微分与格差分伴随的直接式。最小二范解沿该行的共轭转置，余项正交。常数时间槽全取零，对应 \(c=\int Y(X_t)dt\)。因 \(d_k^2 |p_{\theta k}|^2\le |A_{\theta k}|^2\)，所得 \(p\in H^1\) 符合要求。共轭对称给实解。取受限 \(l\) 时只须把 \(\widehat p(0)\) 的时间均值改为
\[
      \int_0^1 Y(X_t)\,dt/\sqrt M-l .
 \tag{ZR78}
\]
取最近的允许整数。由 ZR15，除 \(Ce^{-cV}\) 的起点和符号外，此槽平方不超过 \(1/4\)。

ZR77 是作用暂存和相邻输运的完整**二次**解，零格动量只收时间原函数而不收 \(m\) 倍的瞬时平方和。非零格动量亦获 \(d_k^2\)。代回 ZR75 时必须保留指数。一个直接的只读频率判据是令 \((p^*,J^*)\) 用 ZR77–78，取
\[
 d\mu(t)=(\nu(X_t)+|J_t^*|^2)\,dt,\qquad
 C_{\rm spec}=\sum_{j=0}^\infty
       \frac{C_3^j}{j!}\int |p^*|^{2j}\,d\mu .
 \tag{ZR79}
\]
正项收敛，\(C_\gamma\le C_{\rm spec}\)。若对固定 \(R\)，\(\mathbb P_*(C_{\rm spec}\le R)\) 有正下端，原两份在真 \(m_A\) 就有固定正损失。反过来若损失趋零，所有固定 \(R\) 下此事件概率趋零。用 \(d\mu\) 的尾函数也可核，
\[
 C_{\rm spec}=\mu[0,1]
       +C_3\int_0^\infty e^{C_3 z}\mu\{|p^*|^2>z\}\,dz .
 \tag{ZR80}
\]
故若在一批 \(\mathbb P_*\) 正质量线有 \(\mu[0,1]\le C,\ \mu\{|p^*|^2>z\}\le C e^{-(C_3+\epsilon)z}\)，就足够。这些测量不读第二份。用 ZR5、51、74 可见 \(E_*\int\nu(X_t)dt\le C\)，但没有把它当作与 \(p^*\) 独立。

另有更粗、可直接逐项求和的一档。令
\[
 D_\gamma=\sum_{\theta,k\ge1}
       \frac{\omega_\theta |A_{\theta k}|^2}{(\omega_\theta+d_k^2)^2},
 \quad
 S_\gamma^2=\sum_\theta\left(\sum_{k\ge1}
       \frac{d_k |A_{\theta k}|}{\omega_\theta+d_k^2}\right)^2 .
 \tag{ZR81}
\]
由余弦重建和 Parseval，最近允许整数只差 \(1/2\) 的线上，
\(C_{\rm spec}\le e^{C(1+S_\gamma^2)}(D_\gamma+\int\nu(X_t)dt)\)。故若 \(1-\Gamma_{m_A}\to0\)，则 \(S_\gamma^2+D_\gamma\to\infty\) 在 \(\mathbb P_*\) 下依概率成立。这只是后果，未用 \(S_\gamma^2\) 的上端代替 ZR79 的积分定义。

## 3　检验两端与门槛

* 设 \(m=L^3,\ k=\lceil L^{3/4}\rceil\)，在零格动量或一只最低非零实空间模上取唯一时间正弦系数
\[
 |A_{\theta k}|=d_k,\qquad \nu=1+|a|^2 .
 \tag{ZR82}
\]
此处按单位实模计二范。ZR77 的 \(p,J\) 在全段均有统一上端，ZR79 有界。但旧时空平方 \(|A|^2/(\omega_\theta+1/m)\) 在零动量按 \(L^{3/2}\)、在最低非零动量按 \(L^{1/2}\) 增长。对应的有向作用原函数很小。这个序列仅检验二次判据，未构造满足普通 S1 的原场。
* 另设只含零格动量，\(\widehat p(0)\) 必等于标量 \(z(t)\) 加常数，\(a_0=\dot z/\sqrt m\)。令 \(z\) 在长 \(n^{-2}\) 的段上等于 \(n\)，其余在总长 \(2n^{-2}\) 外为零，线性或光滑过渡。则
\[
 \int z^2\le 2,\qquad
 \inf_{c\in\mathbb R}\int_0^1 e^{C_3(z-c)^2}\,dt
                      \ge n^{-2}e^{C_3 n^2/4}\quad(n\ge2).
 \tag{ZR83}
\]
至少峰段、零段一处距 \(c\) 不小于 \(n/2\)。故不能由 ZR77 二次费用有界推出 ZR75 有界。若把整段宽度改为 \(e^{-2C_3 n^2}\) 并令 \(m\) 充分大使 \(|\dot z|/\sqrt m\le1\)，\(\nu=1+|a|^2\) 有界，取 \(c=0\) 的指数积分有界。可允许任意高而动力学权足够薄的峰。两例均只检查推断。
* 对任意 \(R\ge1\) 及有效轨道，零格动量强制
\[
 C_\gamma\ge\inf_{l\in\mathbb Z}
       \int_0^1 e^{C_3(Y(X_t)/\sqrt M-l)^2}\nu(X_t)\,dt .
 \tag{ZR84}
\]
确实 \(|p|^2\ge M^{-1}(\sum p_x)^2\)。所以若一条线在相距 \(R\sqrt M\) 的两段作用值各有 \(\nu dt\) 质量 \(\delta\)，其费用至少 \(\delta e^{C_3R^2/4}\)，其中两值可换为距离至少该数的两个集合。这个下端只针对 ZR75。ZR70 的 \(\varphi\) 仍可选择只测试一段。既没有从二次费用发散推回物理无隙，也未把反向充分判据当作原核的必要混合条件。
