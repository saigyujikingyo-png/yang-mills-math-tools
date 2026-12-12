# 一个有统一物理上端的原场读数

本页只用 [RUN](RUN.md) 的真实多尺度核和原平衡热浴。取偶数 \(\ell\ge4\)，四轴平移平均可用全细格，也可用更小的
\[
      {\cal I}=(\mathbb Z/R\mathbb Z)^4,\qquad
      g_{\cal I}(X)=R^{-2}(\tau_x\Phi(X))_{x\in{\cal I}},\qquad
      W_\ell(X)=g_{\cal I}(X)^{\otimes\ell}.                       \tag{716}
\]
以下默认用 (716)。若改用全细格，\(R^{-2}\) 相应改为 \(M^{-1/2}\)。\(\Pi_0\) 一直取**所有原细格平移**下不变的投影。设 \({\bf c}\) 为常数投影，\(V_\ell=V_{W_\ell}\)。用人工时间 \(T\)，定义单个标量
\[
 \boxed{\quad
 {\cal C}_\ell(T)
       = R^4\|H_{T/(2\ell)}(\Pi_0-{\bf c}) V_\ell\|_{\rm HS}^2 .
       \quad}                                                      \tag{717}
\]
这里把实际的热浴时间取 \(T/\ell\)，能量的线性次数因子由此抵消。若直接以实际热浴时间 \(s\) 为自变量，应读 \({\cal C}_\ell(\ell s)\)。

## 1　同一原律的统一上端和一条轨迹读法

对所有 \(T\ge0\)、所有偶数 \(\ell\ge4\)、所有足够大的 \(R\) 和相应充分细格，
\[
                         0\le{\cal C}_\ell(T)\le C .               \tag{718}
\]
常数不随原截止、体积、粗层数或张量次数增长。以单位格平移子群的零字符投影 \(\Pi_0^{\cal I}\) 代替 \(\Pi_0\) 只增加平方范数。再略去热浴和中心化，用 [MOMENTS (698)–(703)](MOMENTS.md) 的单位格版本，得 \(E\|\Pi_0^{\cal I}W_\ell\|^2\le C R^{-4}\)。同一证明给
\(\operatorname{Tr}(\rho_{W_\ell}^2)\le(C\ell/R)^{4\ell}\)。原场逐平移的平均无须在局部核上另假设独立。常数对 \(\ell\) 的一致性来自只对两个因子作四阶估计，其余因子以范数一控制。

令 \(X_0\sim\omega\)，让 \(X_s\) 按 (685) 在同一原格更新。另取 \(Y\sim\omega\) 独立。设
\[
 \begin{split}
 Z_z(X,X')&=R^{-4}\sum_{x\in{\cal I}}
          \langle \Phi(\tau_x X),\Phi(\tau_{x+z}X')\rangle_{\cal H},\\
 {\cal C}_\ell(T)
     &=R^4\operatorname{avg}_{z\in\mathbb T_a}
          \left\{E Z_z(X_0,X_{T/\ell})^\ell
                         -E Z_z(X_0,Y)^\ell\right\}.               \tag{719}
 \end{split}
\]
位移符号可随平移在函数上的定义同时取反。由 \(\Pi_0^2=\Pi_0\)、\(H_t^*=H_t\)、\(H_t{\bf c}={\bf c}\) 及 (716) 即得 (719)。第二项单独至多 \((C\ell/R)^{2\ell}\)，但若要观察很长时间的指数，保留两项相减才有正确零位。两个 \(\Phi\) 均用同一粗图、同一 \(y\) 积分变量分别求条件密度。只给末端值而省去沿途条件律，或把相交支撑的多个回拉替换成一张粗格的联合乘积，均会改变 (719)。

## 2　物理开窗必留下可见的真实热浴权

若某支撑相在 \(0<E<g_0\) 有谱，任取 \(\lambda_{g_2}<\lambda'<\lambda_{g_0}\)，使用 [RUN (691)](RUN.md) 的实际见证。存在 \(c_1,c_2>0\)，在全部偶数 \(4\le\ell\le c_2 R\) 上同时有
\[
  R^4\|{\bf1}_{(0,\lambda'\ell]}({\cal L})\Pi_0 V_\ell\|_{\rm HS}^2
                \ge c_1^\ell,\qquad
  {\cal C}_\ell(T)\ge c_1^\ell e^{-\lambda' T}
                                   \quad (T\ge0).                  \tag{720}
\]
用全细格位置表时这是 [TRACE (713)](TRACE.md)。这里核对 (716) 的位置较少版本。

在每个 \({\cal H}\) 因子都用 (688) 同一方向压缩。记 \(v_t=H_t G\) 为平衡原场上的实函数。先展开热浴平方和位置张量，沿 [TRACE (710)](TRACE.md) 作条件 Jensen，再对共同起点 \(X\) 作 Jensen。第二次使用原律平移不变性。即使相对位移 \(z\) 不在单位网格上，仍有
\[
 \begin{split}
 \|H_t\Pi_0 V_\ell\|_{\rm HS}^2
     &\ge\operatorname{avg}_{z\in\mathbb T_a}
             \big(E_{\omega}\,v_t\,\tau_z v_t\big)^\ell
       =\nu_t^{*\ell}(0),\\
  \nu_t(p)&=\|\Pi_p v_t\|^2,\qquad
       \sum_{|p|\le K}\nu_t(p)\ge b_* e^{-2\lambda_{g_2}t}.
 \end{split}                                                       \tag{721}
\]
其中 \(\Pi_p\) 逐原格字符取，频率环上作加法。因为 \(\nu_t\ge0\)，卷积在零处可只取 \(|p|\le K\) 的部分。该截断对取负封闭，充分细格无 Nyquist 边界。由余弦在 \(|z|\le1/(1+K)\) 内的下界和 \(\ell\) 偶，(721) 至少为
\(c_K R^{-4}(b_*/2)^\ell e^{-2\lambda_{g_2}\ell t}\)。
这就补齐 (709)。原文从 (709) 到 (713) 只需 (707) 对零位成立，已经由本页 (718) 的证明取得。因此 (720) 成立。这个论证从未以单位网格的零字符代替实际的零动量下端。

## 3　删去指定方向的统一判据

令 \(D_{a,R}\) 是任意正交投影，秩为 \(d_{a,R}\)。定 \(\ell\ge4\) 为偶数。此处先用便于复核的二阶迹版本。单位格位置表的加强版见 [GOOD (729)](GOOD.md)，允许 \(d_{a,R}=o(R^{4\ell-4})\)。二阶迹版本假定
\[
       \lim_{R\to\infty}\limsup_{a\to0}
               d_{a,R}\,R^{8-4\ell}=0 .                          \tag{722}
\]
将 (717) 的 \((\Pi_0-{\bf c})V_\ell\) 改成
\((I-D_{a,R})(\Pi_0-{\bf c})V_\ell\)，记为 \({\cal C}^{D}_\ell\)。由 (705)，删项在乘 \(R^4\) 以后的 Hilbert–Schmidt 平方至多
\(R^4\sqrt{d_{a,R}}(C\ell/R)^{2\ell}=o(1)\)。
所以低正谱投影的范数用三角不等式仍保住 (720) 的固定正下端。无须 \(D\) 与热浴、平移或均值对易。此处只删输入方向，不改变动力学生成元。若 \(D\) 不保均值，删去后重新中心化也保持结论。

于是对原构造每个支撑相都有
\[
 \boxed{\quad
  {\cal C}^{D}_\ell(T)\le \exp[-u T+o(T)]\quad\Longrightarrow\quad
                     \Delta_\xi\ge\sqrt{2u}.
        \quad}                                                     \tag{723}
\]
上端只需在无界人工时间列上，沿指定原提取的任意大物理盒、各盒任意细格可用。也可先对每个固定 \(T\) 沿指定限序取下极限，再取 \(T\to\infty\) 的无界子列。两者都由 (720) 的统一时间下端验证。给定任一 \(s<\infty\)，取偶数 \(\ell>(s+8)/4\) 且 \(\ell\ge4\)，便可略去 \(O(R^s)\) 维。若改按 (719) 的实际 \(s=T/\ell\) 报衰减率 \(e^{-v s+o(s)}\)，结论为 \(\Delta_\xi\ge\sqrt{2v/\ell}\)。

(718) 是在实际 Run 可证明的中间上端。它控制归一和体积，还没有正的时间指数。上端对角多项式和粗层的有限截断见 [FINITE](FINITE.md)。只用 (718) 代入 (723) 给 \(u=0\)。
