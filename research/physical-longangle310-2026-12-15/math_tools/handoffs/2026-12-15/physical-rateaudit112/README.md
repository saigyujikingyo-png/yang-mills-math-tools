# 第 112 轮独核　等面积比较给出的两纵长误差

核对 [L14–L18](../physical-light112/RATE.md) 的结论和符号均成立。把两份普通余项先减掉**同一面积的方形读数**，再只比较相邻长度，可得到较强的估计。沿用原稿 [K42](../physical-cone110/EUCLIDEAN.md)、[K49](../physical-cone110/EXACT.md)、[K52](../physical-cone110/EXCESS.md)、[B5](../physical-coneaudit110/JOINT.md)、[N29–N31](../physical-thin111/LONG.md) 的全部原表、限序、共同减法、联合标记及带重数的有序根。在 \(X_nJ_n=O(1),\,b_n\to0\) 的剩余聚点上作比较。除最后的非零性说明外，无需无严格初值。

固定 \(x_*>0\)，旁观边 \(Y,Z\) 在正紧盒，\(A,B\) 在正紧段，记
\[
 u=2\pi m/S,\qquad P_m(z)=2\pi m/z,\qquad
 v_i(z)=\frac S{2z}\big(E_i(z)-P_m(z)\big),\qquad
 k_h=2\pi(h_1/Y,h_2/Z).
\]
每一项都取 \(m>0\) 和任意 \(h\in\mathbb Z^2\)，按 \((m,h)\) 内的次序给编号 \(i\)。则存在 \(c>0\)，对所有 \(x_*\le x\le X\le S\) 有
\[
 \boxed{\begin{split}
 \frac1{S^2}\sum_{m>0,h}\sum_{i:(m,h)}
 e^{c(|k_h|+u+v_i(X))}e^{-Au}
        \big(e^{-Bv_i(X)}-e^{-Bv_i(x)}\big)
 &\lesssim {\cal E}(x,X;S),\\
 {\cal E}(x,X;S)&=\frac{1}{\sqrt S\,x^{5/2}}+\frac{X^2}{S^2}.
 \end{split}}                                                     \tag{RA1}
\]
常数仅依赖固定紧段、\(x_*\) 和同一原表的上端，对聚点一致。此处的 \(S\) 是任意标记尺度。对 \(x\) 固定，这把 [L18](../physical-light112/RATE.md) 的整数例外上端换成 \(O(\sqrt S+X^2/S)\)。在 \(x/S^{1/5}\to\infty,\ X/\sqrt S\to0\) 时还得到每个 \(m\) 同时成立的结论，见 §4。§6 的 (RA12) 给两端靠近时的加强，§7 的 (RA14) 在固定起点、\(M/S^{1/8}\to\infty,\ XM/\sqrt S\to0\) 时给出质量平方尺度 \(M^2\) 上每个 \(m,h\) 的稳定性。

## 1　符号、角度和面积

设 \(p\le q\le2p,\ p\ge x_*,\ q\le S\)，\(0<r\le1\) 待选。置
\[
 Q=Sr/2,\qquad t=\sqrt{Ar},\qquad
 w=Q/t,\quad \tau_z=Q/z,\quad
 \gamma_z=w/z,\quad \ell_z=\sqrt{\gamma_z^2-1},\quad
 s_z=\gamma_z+\ell_z,\qquad z=p,q .
\]
先要求 \(w\ge2q\)。代入 [B5](../physical-coneaudit110/JOINT.md) 得
\[
 J_z(\theta)=G^{(-i\ell_z t/z,\theta)}(\tau_z;z,Y,Z)
            =P_\theta(w,t;-i\sqrt{w^2-z^2},0).
                                                               \tag{RA2}
\]
固定有理 \(\theta\) 时，两次右边的时间、空间和斜缝完全相同。斜缝在空间列，时间列没有旁观平移。在 [K17–K18](../physical-cone110/TILTED.md) 的真实纯纵频率上，无旁观时间缝的非零频率系数为正热权。可以先平均正负两次虚位移，原矩形沿纵轴反射而保留 \(\theta\)，故左边不变。右边每个非零频率给非负系数乘 \(\cosh(\xi\sqrt{w^2-z^2})\)，\(\xi\) 为真实频率。这里 \(\theta\) 分母可能改变 \(\xi\) 的间距，对比较无影响。零频的共同减法和其余项完全抵消。故 \(J_p-J_q\ge0\)。原矩形的虚位移与时间之比为 \(\ell_z/\gamma_z<1\)，按 K42 可在实旁观角绝对求和，去掉与角无关的全零项即够。因此由有理角延至全角，取归一 Haar 系数得到
\[
 |\widehat J_{p,h}-\widehat J_{q,h}|
              \le\widehat J_{p,0}-\widehat J_{q,0}.               \tag{RA3}
\]
这一步只给模的上端。例如 \(1-\cos(2\pi\theta_1)\ge0\)，它在 \(h=(1,0)\) 的系数是 \(-1/2\)。若右边的时间列也带旁观平移，不能在余相未处理时直接用上述正性。

正向部分的指数恰为
\[
 t(\gamma_z(E_i-P_m)+P_m/s_z)=r v_i(z)+A_z u,\qquad
 A_z=\frac{tS}{w+\sqrt{w^2-z^2}}=\frac{2A}{1+\sqrt{1-z^2/w^2}}.
\]
于是 \(0\le A_z-A\lesssim q^2/(S^2r)\)。两次物理时间 \(\tau_z\) 不同，面积 \(\tau_z z=Q\) 相同。

## 2　两份普通项的共同减法

设 \(\tau_z,z\) 都有固定正下端，记 \(C(Q)=G(\sqrt Q;\sqrt Q,Y,Z)\)。[N29](../physical-thin111/LONG.md) 给出
\[
 \begin{split}
 M(\tau_z;z)&\lesssim 1+(z/\tau_z)^2,\\
 |G(\tau_z;z)-C(Q)|&\lesssim
               1+(\tau_z/z)^2+(z/\tau_z)^2 .                     \tag{RA4}
 \end{split}
\]
这里 \(M\) 计全部三维非零标记的普通热权。第一式也可只用 [第 108 轮 (9)](../../2026-12-14/physical-cusp108/README.md)，把时间和纵长同时除以一个倍率，直到短的一边等于固定正下端。时间更长时再降低时间，空间更长时用普通三角比较及逐轴二次界。第二式令 \(a=\min(\tau_z,z)\)、\(b=\max(\tau_z,z)\)。在时间 \(a\) 加实纵移 \(\sqrt{Q-a^2}\)，按 K49 转到边长 \(\sqrt Q\) 的方形后去缝。两次费用至多 \(2M(a;b)+2M(\sqrt Q;\sqrt Q)\)，得所需上端。此处无需控制 \(C(Q)\) 自身的大小或收敛率。

记 \(F_{z,h}(A,r)=S^{-2}\sum_{m>0,i:(m,h)}e^{-Au-rv_i(z)}\)。从 \(J_z\) 去掉正向部分后，和普通零角读数相比只改变非零标记。纵零且 \(h\ne0\) 的系数模至多一，负纵向项进一步受抑制，正纵向项被删去。因此
\[
 \left|S^{-2}\big(\widehat J_{z,h}-\mathbf1_{h=0}C(Q)\big)
                      - F_{z,h}(A_z,r)\right|
 \lesssim
 S^{-2}+r^2p^{-4}+\frac{q^4}{S^4r^2}.                            \tag{RA5}
\]
全零项随同普通迹整体比较。试图用正热谱估计其中的共同常数或一次项并无依据。

当 \(S\sqrt r\ge q\) 时，[L17](../physical-light112/RATE.md) 的证明逐字适用。由 K52 把纵长改成 \(S\sqrt r\)，正向指数 \(Au/2+rv_i\) 除去 \(Au/4\) 后至少为 \(c_A\sqrt r\,E_i(S\sqrt r)\)，因为 \(u=\sqrt r\,P_m(S\sqrt r)\) 且 \(0\le P_m\le E_i\)。用 N31 于稍短的固定倍数 \(\sqrt r\)，每个 \((m,h)\) 至多 \(C S/r\)，再求和 \(\sum_{m>0}e^{-Au/4}\lesssim S\)。故
\[
 0\le F_{z,h}(A,r)-F_{z,h}(A_z,r)
   \lesssim \frac{q^2}{S^2r}F_{z,h}(A/2,r)
   \lesssim \frac{q^2}{S^2r^2}.                                 \tag{RA6}
\]
这项也支付 (RA5) 的第一项和末项，因为 \(q\ge x_*,\,q\le S,\,r\le1\)。

令 \(D_h=F_{q,h}(A,r)-F_{p,h}(A,r)\ge0\)，\(U=r^2p^{-4}+q^2/(S^2r^2)\)。由 (RA5)–(RA6)，
\(S^{-2}(\widehat J_{p,h}-\widehat J_{q,h})=-D_h+O(U)\)。
先取 \(h=0\)，左边非负，右边至多 \(O(U)\)。再用 (RA3)，得到每一行 \(0\le D_h\lesssim U\)。此处共同方形项在零行也已消掉。取 \(r\le B\)，按 K52 对区间 \([v_i(q),v_i(p)]\) 积分导数，
\[
 0\le F_{q,h}(A,B)-F_{p,h}(A,B)
      \le(B/r)D_h\lesssim \frac r{p^4}+\frac{p^2}{S^2r^3}.
                                                               \tag{RA7}
\]

## 3　选择尺度、拼接与旁观尾

取 \(r_0>0\) 不超过一及所用 \(B\) 紧段的下端，令
\[
                r=\min(r_0,p^{3/2}S^{-1/2}).
\]
先取 \(q\le\epsilon S\)，\(\epsilon>0\) 是充分小的固定数。在 \(r=r_0\) 时，\(w\ge2q,\ S\sqrt r\ge q\) 由 \(\epsilon\) 的选取保证，且 \(\tau_q\ge r_0/(2\epsilon)\)。另一段有 \(S\sqrt r/q\gtrsim S^{3/4}p^{-1/4}\gtrsim S^{1/2}\) 和 \(\tau_q\gtrsim\sqrt{Sp}\)，对充分大的 \(S\) 同样成立。于是 (RA7) 给
\[
 F_{q,h}(A,B)-F_{p,h}(A,B)
 \lesssim
 \begin{cases}
   S^{-1/2}p^{-5/2},&p^3\le r_0^2 S,\\
   p^2/S^2,&p^3\ge r_0^2 S .
 \end{cases}                                                    \tag{RA8}
\]
第二段用了 \(p^{-4}\le r_0^{-4}p^2/S^2\)。从 \(x\) 开始逐次加倍，最后截在 \(X\)。两段各是几何和，分别由首端和末端控制，没有对数损失。

剩下 \(X\ge\epsilon S\) 或有界 \(S\)，直接用 K52 伸到 \(S\)，此时 \(u=P_m(S),\,v_i(S)=(E_i(S)-P_m(S))/2\)。对全部 \(m>0,h\) 的热权，指数至少为 \(\min(A,B/2)E_i(S)\)，由 (RA4) 第一式除以 \(S^2\) 有一致上端，足以支付。这个步骤使用 \(X\le S\)；在前一段则使用更强的 \(X\le\epsilon S\)。单单 \(X\le S\) 不能保证 (RA2) 的 \(w\ge2q\)。

最后由 K42，
\[
 |k_h|^2\le 4u v_i(X)+4(X/S)^2v_i(X)^2,\qquad
 |k_h|\le u+3v_i(X).
\]
对 \(v_i(X)\le y\le v_i(x)\) 有
\[
 e^{c(|k_h|+u+v_i(X))}e^{-Au-By}
        \le e^{-c|k_h|}\,e^{-Au/2-By/2}
\]
只需 \(3c\le\inf A/2,\ 7c\le\inf B/2\)。积分后右边用半参数的逐行结果，乘 \(2e^{-c|k_h|}\) 即可。旁观正紧盒内 \(\sum_h e^{-c|k_h|}\lesssim 1\)，得 (RA1)。直接在小参数 \(r\) 上对 (RA6) 的一致界求和会遗漏这一步。

## 4　逐纵整数和实际计数

正项使 (RA1) 允许每个编号独立选择 \(x\le z_i,z_i'\le X\)，把括号换成
\(\left|e^{-Bv_i(z_i)}-e^{-Bv_i(z_i')}\right|\)。
还可把两端都换成 \(e^{-Bv}g_i(v)\) 后取差的绝对值，其中 \(\|g_i\|_\infty,\operatorname{Lip}(g_i)\le1\)。这是因为绝对导数至多 \((B+1)e^{-Bv}\)。按较小的共同 \(A,B\) 积分，也允许每个编号的 \(A,B\) 独立地取在指定紧段。于是固定 \(0<a<b\) 时，
\[
 \sup_{a\le u_m\le b}
 \frac1S\sum_h\sum_{i:(m,h)}
     |e^{-Bv_i(z_i)}-e^{-Bv_i(z_i')}|
           \lesssim \frac{\sqrt S}{x^{5/2}}+\frac{X^2}{S}.        \tag{RA9}
\]
若 \(x/S^{1/5}\to\infty\) 且 \(X/\sqrt S\to0\)，此式给出每个纵整数的一致 \(o(1)\)。例如 \(x=S^{1/3},\ X=2S^{1/3}\) 时为 \(O(S^{-1/3})\)。这里比较两端本身，尚未给出固定 \(x\) 的逐纵整数极限。

设 \(H,\eta>0\)。每个 \(a\le u_m\le b,\ v_i(X)\le H\) 且 \(v_i(x)-v_i(X)\ge\eta\) 的根，在 (RA1) 未归一的和中至少贡献 \(e^{-Ab-BH}(1-e^{-B\eta})\)。因此
\[
 \begin{split}
 \#\{\text{上述根，含全部 }h\}
    &\lesssim_{\!a,b,H}\frac{S^{3/2}x^{-5/2}+X^2}{1-e^{-B\eta}},\\
 \#\{m:\text{至少有 }\lambda S\text{ 个上述根}\}
    &\lesssim_{\!a,b,H}\frac{\sqrt S\,x^{-5/2}+X^2/S}
                             {\lambda(1-e^{-B\eta})},\qquad\lambda>0 .
 \end{split}                                                     \tag{RA10}
\]
各 \(m\) 按全部 \(h\) 合计。对固定起点和固定门槛，\(X\le S^{3/4}\) 均只需 \(O(\sqrt S)\) 个例外。计数同样适用于固定质量平方窗内的质量变化。令 \(a_i(z)=4uv_i(z)+4(z/S)^2v_i(z)^2\)，若 \(a_i(x),a_i(X)\le H_0\) 且 \(u\ge a\)，则 \(v_i(x)\le H_0/(4a)\)，
\[
 |a_i(X)-a_i(x)|\le4b(v_i(x)-v_i(X))+4(X/S)^2(H_0/(4a))^2.
\]
因此 \(X/S\to0\) 时任一固定正的质量变化门槛可换成 (RA10) 的固定门槛。以上各界均在取完聚点后使用，未主张原物理层与增长窗有共同的起始层号。

## 5　平方项的反向检验

当 [L6–L9](../physical-light112/MEASURE.md) 中某行 \(\omega_h\ne0\) 时，\(X^2/S^2\) 这一项的幂不能统一提高。先固定 \(x>0\) 和 \(b\ge2\)，令 \(X=S/b\)，写 \(w_b=\sqrt{u^2+a/b^2}\)。两式直接给出
\[
 \begin{split}
 &\lim_{S\to\infty}(F_{S/b,h}(A,B)-F_{x,h}(A,B))\\
 &=2\int d\omega_h(a)\int_0^\infty e^{-Au}
 \left[(w_b+2/(Bb^2))e^{-Ba/[2(w_b+u)]}-u e^{-Ba/(4u)}\right]du\\
 &\ge\frac4{Bb^2}\int d\omega_h(a)\int_0^\infty e^{-Au-Ba/(4u)}\,du>0 .
 \end{split}                                                     \tag{RA11}
\]
因为 \(w_b\ge u\)，保留连续能量段就够。积分由 (L7) 的指数尾支付，质量零原子也可保留。总和取 \(\omega=\sum_h\omega_h\) 同理，无严格初值时非零性可由 [K56](../physical-cone110/SHELL.md) 和 (L6) 得到。逐个 \(b\to\infty\) 选择充分大的 \(S\)，可以使 \(S^{-1/2}=o(b^{-2})\) 且左边的有限差至少为所示下端的一半。这反驳把 (RA1) 的平方项统一改成 \(o((X/S)^2)\) 的设想。固定起点的 \(S^{-1/2}\) 是否最优仍未判定。

## 6　两端很接近时的加强和导数

(RA1) 的右边还可换成
\[
 \boxed{\quad {\cal E}_\Delta(x,X;S)=
       \frac{x^{-5/2}-X^{-5/2}}{\sqrt S}+
       \frac{X^2-x^2}{S^2}.\quad}                                \tag{RA12}
\]
(RA9) 的上端与 (RA10) 的第二个分子均可换成 \(S{\cal E}_\Delta\)，(RA10) 的首个分子可换成 \(S^2{\cal E}_\Delta\)。

仍设 \(p\le q\le2p\)，记 \(\delta=\log(q/p)\)。先对 (RA5) 的余项**作差**。在普通矩形上，把时间 \(p\)、空间 \(Q/p\) 的时间列加实纵移 \(b=\sqrt{q^2-p^2}\)，转为空间长 \(q\) 后，热时间 \(Q/q\)，余移 \(b'=(Q/p)b/q\)。有
\[
 (b/p)^2=(b'/(Q/q))^2=e^{2\delta}-1\lesssim\delta.
\]
在任一普通时间 \(a\) 和空间 \(\ell\)，实移 \(d\) 的费用由反射、\(1-\cos y\le y^2/2\) 和 K42 给
\[
 |G^{(d/\ell,0)}(a;\ell)-G(a;\ell)|
     \lesssim (d/a)^2 M(a/2;\ell).
\]
因而 \(|G(\tau_q;q)-G(\tau_p;p)|\) 的上端为
\(C\delta[1+(Q/p^2)^2+(q^2/Q)^2]\)，两次去缝只用 (RA4) 第一式。

从 \(\widehat J_{z,h}-S^2F_{z,h}(A_z,r)\) 再减 \(\mathbf1_{h=0}G(\tau_z;z)\)，就只剩非零三维标记的两组和。第一组是指定 \(h,\ m\le0\) 的非零标记，第二组只在 \(h=0\) 时出现，取全部普通非零标记并加负号。各组单根指数为
\[
 Y_z=\tau_z\big(E_i(z)+\beta_z |P_m(z)|\big),\qquad
 \beta_z=\sqrt{1-z^2/w^2}\quad\text{或}\quad 0.
\]
用 [第 108 轮 (9) 的保联合标记比较](../../2026-12-14/physical-cusp108/README.md) 及 [K7](../physical-cone110/README.md) 得
\(e^{-\delta}E_i(p)\le E_i(q)\le e^\delta E_i(p)\)。在 \(z\le w/2\) 时，非零的 \(\beta_z\) 满足 \(0\le -z\beta_z'/\beta_z\le1/3\)。故
\[
 e^{-3\delta}Y_p\le Y_q\le Y_p,\qquad
 0\le e^{-Y_q}-e^{-Y_p}\lesssim\delta e^{-Y_q/2}.
\]
按 (RA4) 第一式在 \(q\) 端求和即可。这样 (RA5) 左边括号内的有号表达式取两端之差后，右边可再乘 \(\delta\)。

接下来在 (RA2) 的构造中用 \(A/2\) 代替 \(A\)，所得系数记为 \(\widetilde A_z\)。由显式公式，
\[
 A/2\le\widetilde A_p\le\widetilde A_q\le A,\qquad
 \widetilde A_q-\widetilde A_p\lesssim\delta\,q^2/(S^2r).
\]
先在两端都取 \(\widetilde A_p\)，只需在 \(q\) 端付一次系数差。按 (RA6) 同样的估计，这次费用至多 \(C\delta q^2/(S^2 r^2)\)。对共同系数照用 (RA3) 及非负性，再把共同系数增到 \(A\)，逐根非负差只会减小。由此 (RA7) 和 (RA8) 的右端均可再乘 \(\delta\)。单独把两个系数各自改成 \(A\) 会损失这个因子。

对 \(q\ge\epsilon S\) 或 \(S\) 有界的段，K52 给 \(v_i(q)\le v_i(p)\le e^{2\delta}v_i(q)\)，用半参数在 \(q\) 端求和只付 \(O(\delta)\)，此时 \(p^2/S^2\) 有固定正下端。于是每段费用都至多
\[
 C\delta\left(S^{-1/2}p^{-5/2}+p^2/S^2\right)
 \lesssim\int_p^q\left(S^{-1/2}z^{-5/2}+z^2/S^2\right)\frac{dz}z.
\]
拼接后同 §3 加指数权，即得 (RA12)。

在同一张表和固定 \(S\) 上，按 K52 每根 \(v_i(z)\) 局部 Lipschitz，故在几乎每个 \(x_*<z<S\) 所有编号同时可微。对 \(x=z,\ X=ze^\delta\) 用 (RA12)，除以 \(\delta\) 送至零。保留 \(a\le u_m\le b\) 的任一指定整数并用 Fatou，得到
\[
 \sup_{a\le u_m\le b}\frac1S
 \sum_h\sum_{i:(m,h)}e^{-Bv_i(z)}\big(-z\,v_i'(z)\big)
     \lesssim \sqrt S\,z^{-5/2}+z^2/S .                           \tag{RA13}
\]
此处 \(-zv_i'(z)\ge0\)。导数取同一有序编号的几乎处处值，未要求在交叉处可微。

## 7　固定起点、每个纵整数的增长质量窗

只改变测试尺度就能在固定 \(x\) 时得到每个纵向整数的稳定性。令
\[
 M\ge1,\quad x_*\le x\le X\le S/M,\qquad V_i(z)=v_i(z)/M^2 .
\]
对固定 \(0<a<b\)、\(B\) 在正紧段，存在 \(c>0\) 使
\[
 \boxed{\begin{split}
 &\sup_{\substack{a\le u_m\le b\\ h\in\mathbb Z^2}}
 \frac1{SM^2}\sum_{i:(m,h)}
    e^{c(|k_h|/M+V_i(X))}
       \big(e^{-B V_i(X)}-e^{-B V_i(x)}\big)\\
 &\qquad\lesssim
   \frac{\sqrt S}{M^4}\big(x^{-5/2}-X^{-5/2}\big)
       +\frac{M^2}{S}(X^2-x^2).
 \end{split}}                                                     \tag{RA14}
\]
若在 \(h\) 上取和，左侧归一化改成 \(1/(SM^4)\)，指数常数可略减。未把一行的上端直接套到全部 \(h\)。

先去掉指数权。对 \(p\le q\le 2p\) 置 \(\delta=\log(q/p)\)，先看 \(q\le\sqrt S/M\)，\(S\) 足够大。按 §6 用共同动量系数，取
\[
        r=\min(r_0/M^2,p^{3/2}S^{-1/2}),\qquad 0<r_0\le\min(1,\inf B).
\]
在第一项取到最小时，\(S\sqrt r/q\ge\sqrt{r_0 S}\)，且
\(\tau_q=Sr/(2q)\ge r_0\sqrt S/(2M)\ge r_0 x_*/2\)，所以 (RA4) 的常数仍固定。另一段已由 §3 核对。按 (RA5)–(RA7) 和 §6，先估计全体纵向整数在热参数 \(r\) 上的差，再用导数积分，换到热参数 \(B/M^2\) 至多付 \(B/(rM^2)\)。在 \(a\le u_m\le b\) 固定任一 \(m\)，去掉 \(e^{-Au}\)，归一化从 \(1/S^2\) 改成 \(1/(SM^2)\)，得到
\[
 \frac1{SM^2}\sum_{i:(m,h)}
 \big(e^{-B V_i(q)}-e^{-B V_i(p)}\big)
 \lesssim \delta\,\frac S{M^4}
          \left(\frac r{p^4}+\frac{p^2}{S^2 r^3}\right)
 \lesssim \delta\left(\frac{\sqrt S}{M^4p^{5/2}}+\frac{M^2p^2}S\right).
\]
末步在 \(r=r_0/M^2\) 时用 \(p^3\ge r_0^2 S/M^4\)。另一段括号内两项相等。

若 \(q\ge\sqrt S/M\) 或 \(S\) 有界，末式右边至少为固定倍数的 \(\delta\)。照 §6 用 K52 把热差上控为 \(C\delta e^{-BV_i(q)/2}\)。再配到 \(z'=S/M\ge q\)，此时 \(P_m(z')=M u_m\)，
\(V_i(z')=(E_i(z')-P_m(z'))/(2M)\)。因 \(u_m\) 有界，单行热权用 [N31](../physical-thin111/LONG.md) 于时间 \(c_B/M\) 给 \(O((S/M)M^3)=O(SM^2)\)。这一步无须 \(q\) 处的普通热时间有统一正下端。

如 §6 积分拼接。由 K42 及 \(XM/S\le1\) 得
\[
 |k_h|/M\le 2\sqrt{u V_i(X)}+2(XM/S)V_i(X)\le b+3V_i(X).
\]
按 §3 半时间处理指数权，并留出 \(e^{-c|k_h|/M}\)，可按 \(O(M^2)\) 求和，(RA14) 得证。

特别，若起点 \(x>0\) 固定、\(M/S^{1/8}\to\infty,\ XM/\sqrt S\to0\)，则左边一致趋零。任意指定的 \(m,h\) 中，满足 \(v_i(X)\le HM^2\)、\(v_i(x)-v_i(X)\ge\eta M^2\) 的根都是 \(o(SM^2)\)，\(H,\eta>0\) 固定。例如 \(M=S^{1/4}\) 且 \(X\) 固定时，比例至多 \(O(S^{-1/2})\)。由
\(a_i(z)/M^2=4u V_i(z)+4(zM/S)^2 V_i(z)^2\)，同样控制两端有界的归一质量平方窗内的固定幅度变化。此结论仍比较**两种纵长**，没有断言该范围已具备 [N2](../physical-thin111/README.md) 的极限测度或下端。

## 8　复算

在项目根用 Python 标准库执行，脚本不写文件。

~~~sh
python3 -B math_tools/handoffs/2026-12-15/physical-rateaudit112/check.py
~~~

核对有理参数的复移几何、有限角系数的反例、误差幂与几何求和、旁观尾和质量窗、近邻的实移与共用系数，以及平方项的非零校准。有限检验不承担 K49、B5、热迹极限或实际原表的证明。

