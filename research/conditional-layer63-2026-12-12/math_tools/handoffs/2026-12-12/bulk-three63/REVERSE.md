# 反向比较与同圆相减

沿用 [TWO (466)–(471)](TWO.md)。令
\[
 \begin{split}
      J&=J_R(t),\quad z=e^{-J/2},\quad
      H_z=\mathcal J(P_{bb},P_{cc}),\quad
      H_r=\mathcal J(P_{bc},P_{cb}),\\
      h_z&=e^{-H_z/2},\quad h_r=e^{-H_r/2}.
 \end{split}
\]
所有报告含相同分布的平移，各圆上用同一规则。在 \(\pi\) 下取期望，记 \(p,q,r,s'\) 为上面依次四种条件律对 \(\pi\) 的密度，避免用 \(s'\) 表示盒长。先不要求任何时间反向对称性。

## 1　同一时间带，两种乘积

在 (471) 的记号下，另两个分支满足
\[
 (1-v_0)r=(1+a)(1-b')-c_Y,\qquad
              (1-v_0)s'=(1-a)(1+b')-c_Y.
\]
因 \(1-v_0=z(1+v_0)\)，四个等式相乘相减给
\[
      (1+v_0)^2(pq-z^2 r s')=4c_Y .                                \tag{472}
\]
若直接报告两条完整时间带 \(\mathcal V_j\) 连同平移，则 \(c_Y=0\)，逐点有
\(\sqrt{pq}=z\sqrt{r s'}\)。于是
\[
                H_z^{\rm full}=J+H_r^{\rm full}.
\]
这也是 [RESPONSE](RESPONSE.md) 中同一四端核上两个交叉乘积的抵消。这里只在真实整步上比较，全部短带概率无需公共截面以外的真空归一。

若采用有限报告，根号差的平方至多为被开方数差的绝对值。由 (470) 和 (472)
\[
 \boxed{\quad
    |h_z-z h_r|\le C\sqrt{\lambda z},\qquad
 |H_z-H_r-J|\le 4\operatorname{arsinh}\!
        \left(C\sqrt\lambda\, e^{(H_z+H_r)/4}\right).
            \quad}                                                \tag{473}
\]
后式将前式除以 \(\sqrt{h_z z h_r}\) 再解双曲正弦。特别若两份报告代价都有共同有限上端，则 \(H_z-H_r=J+o_R(1)\)，这不需稍宽圆的有界性。实际上只要 \(\lambda e^{(H_z+H_r)/2}\to0\) 即可。这种四圆比较允许 \(m\varepsilon\) 趋向小的正数，只需满足 [SHIFT (436)](SHIFT.md) 和 \(\lambda\to0\)。若还用 [REPORT](REPORT.md) 的时间反向等变版本，第二笔费用只涉及周期 \(R\) 内相差 \(4j\varepsilon\) 的两个间隔。即使 \(H_r\) 有额外的贡献，在完整带里它也由上面的恒等式精确删除。

## 2　带宽缩小时的两圆等价

这次令 \((m+D)\varepsilon\to0\)。固定 \(0<\eta<t\)，设
\(2(2m+D)\varepsilon\le\eta/4\)，且 \(J_+=J_R(t-\eta)\) 所需热迹有限。在同一混合律上，对完整带的两标签后验 \(A,B\) 有
\[
 E(A-B)^2
      =\frac1m\sum_{j=m}^{2m-1}\{v_{j+D}+u_{j-D}-2v_0\}
      \le C (m+D)\varepsilon J_+/\eta .
\]
确实 \(E AB=v_0\)，由 (467) 得 \(u_{j-D}\le v_0\)，由 [BRIDGE (421)–(422)](BRIDGE.md) 两端内移 \((j+D)\varepsilon\) 得到余项。这里只把第一臂两端内移的总长度交给 (422)。从原缝经同一臂向内传播，两端传播核可按半群相加。

用 \((1-AB)^2-(1-A^2)(1-B^2)=(A-B)^2\)，有
\[
 0\le1-AB-\sqrt{(1-A^2)(1-B^2)}\le |A-B| .
\]
完整带的 (471) 给
\((1+v_0)h_z^{\rm full}=E\sqrt{(1-A^2)(1-B^2)}\)，而
\(1-EAB=(1+v_0)z\)。在完整带上实施任意相同的报告通道，只会提高亲和度。因此无需有限报告的精度条件也有
\[
 \boxed{\quad
       h_z\ \ge\ h_z^{\rm full}=z h_r^{\rm full}
                   \ \ge\ z-C\sqrt{(m+D)\varepsilon J_+/\eta}.
       \quad}                                                    \tag{474}
\]
同理 \(h_r\ge h_r^{\rm full}\)。若 \(J_+\) 在固定物理盒上有有限上端，则 \(J\le J_+\)，故 \(z\) 有正下端，任意两带读数的 \(H_z\le J+o_R(1)\) 且 \(H_r=o_R(1)\)。对 (466) 的有限报告，两侧合并得
\[
 \boxed{\qquad
 |J-H_z|
    \le C_{R,\eta,\sup J_+}
       \left(\sqrt\lambda+\sqrt{(m+D)\varepsilon/\eta}\right).
 \qquad}                                                        \tag{475}
\]
这只在充分细的格距上陈述。若稍宽圆对齐整步，\(J_+\) 有界可由该圆的有限报告费用有界和 (466) 推出。若其时间不对齐，可改用更宽、对齐且有界的圆，利用 \(J_R\) 对 \(t<R\) 单调不增。宽度 \(\eta\) 固定后，选 \(m=\lceil\varepsilon^{-1/2}\rceil\) 得右侧为
\(O_{R,\eta,\sup J_+}(\varepsilon^{1/4}(1+s^{5/2}\ell^3))\)。本式不声称先对空间体积一致。

两圆上端 (466) 与本页互补。若目标只有控制 \(J\)，在没有任何稍宽圆假设时仍可单用 (466)。低费用报告的存在与对其真实条件响应的定量估计是两项不同任务，后者尚未由此得到。
