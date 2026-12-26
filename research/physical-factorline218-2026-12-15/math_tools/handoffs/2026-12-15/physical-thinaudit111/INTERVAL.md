# 只比较短区间反演用到的角段

在 [N3–N4](../physical-thin111/README.md) 的同一上游条件、原表、正紧盒、标记、提取和限序下，仍加无严格初值。令 \(J=T/W\)。有以下加强。

* 当 \(M\to\infty,\ R=T/M\to\infty,\ J\to\infty\) 且 \(J=o(M^{16/17})\)，(N4)、(N36) 仍成立。允许 \(R\) 任意快地增长。
* 对 \(T\ge M\to\infty,\ W\le c_0T/2,\ W/(T M^{-16/17})\to\infty\)，(N35) 仍成立。(N3) 可取 \(W\ge C_0 T M^{-16/17}\)，其中 \(C_0\) 是充分大的固定常数。上端直接用 N33，不需无严格初值。

用 [两纵长比较](DOUBLING.md) 的记号，特别 \(X=zx,\ T_z=T/z,\ p_m=2\pi m/(xT)\)，保持 \(N=T^2M^2\)。若 \(T/M^{8/5}\to0\)，由 (A1) 和 N43 逐个整数求和即可，详见 [N48](../physical-thin111/ENDPOINT.md) 对有界 \(T/M^{3/2}\) 的论证。若 \(J\le M^{6/7}\)，原 N4 已足够。任何其余反例列可再取
\[
 T\ge c M^{8/5},\qquad M^{6/7}\le J\le M^{16/17},\qquad
 K=\min(J,\sqrt T),\qquad Z_*=2^{\lfloor(\log_2 M)/10\rfloor}.
\]
下列估计先允许 \(J\le M^{16/17}\)，最后用小 \(o\)。这里的 \(Z_*\) 取本页新值。

## 1　局部角段的两个端点

取非负 Schwartz 函数 \(\psi\)，其 Fourier 变换支撑于固定 \([-C,C]\)。写
\[
 \mathcal L_z(a)=\frac1W\sum_{m>0}e^{-p_m}\,
       \psi((2\pi m/x-P_0)/W) H_{z,m}(a),\qquad
 \widetilde{\mathcal L}_z(b)=\int k(r)\mathcal L_z(b e^r)\,dr .
\]
\(H_{z,m}\) 是 (A2) 的单点热和。正权、标记和 \(\psi\) 的自变量都不随 \(z\) 变。对任意 \(m>0\)，
\[
 e^{-p_m} H_{z,m}(a)\lesssim e^{-p_m/2}
 \begin{cases}
   \max(1,a^{-1}),& a\ge 1/(2R_z^2),\\
   \max(1,a^{-3}),& a>0 .
 \end{cases}                                                     \tag{A11}
\]
第一行在 \(a\le1/2\) 时将 (A2) 的配对长改成 \(\sqrt{2a}Rx\)，在时间 \(\sqrt{a/2}/M\) 使用 N31，因此只损失 \(e^{p_m/2}\)。第二行先把 \(a\) 限在 \(1/2\) 以下再配到 \(Rx\)。\(\sum_m|\psi((2\pi m/x-P_0)/W)|\lesssim W\)，因为 \(W\to\infty\)。

记 \(I_z^\psi(b)\) 为 [N24](../physical-thin111/WINDOWS.md) 右侧以 \(f_z^{[b]}(y_0/(xT))\) 替换 \(f\) 的精确积分，\(y_0\) 表示原频率，\(|y_0|\le CJ\)。反演给
\[
 |I_z^\psi(b)-\widetilde{\mathcal L}_z(b)|
          \lesssim R_z^{-2} b^{-2}+O_A(M^{-A}) .                   \tag{A12}
\]
下文 \(b>0\) 固定，或在相邻两端 \(z,2z\) 同取
\[
               b=b_z=z^2 b_0,\qquad b_0=M^2 J^{-1/4}K^{-5/2}.
\]
有 \(M^{-10/17}\le b_0\lesssim M^{-3/14}\)，\(b_z\lesssim M^{-1/70}\)，
\(b_0R^2\ge K^{3/2}J^{-1/4}\gtrsim M^{6/5-4/17}\) 且 \(b_0R^2\gtrsim K\)。固定 \(b\) 时 \(R_z^2\gtrsim M\)。因此 (A3) 以 (A11) 和 \(|r|\le(\log M)/100\) 截尾同样给出 (A12) 的正向部分。完整反演中 \(m\le0\) 的去除费用如下。

**不限制 \(T\) 增长的尾界。** 对 \(\Re\omega>0,\ a=1/(2R_z^2)+\Re\omega\)，有
\[
 \frac{|\mathcal Z^{(z)}_{\alpha,h}(1,1/(2R_z^2)+\omega)|}{N}
       \lesssim 1+|\omega|^2+a^{-1}.                             \tag{A13}
\]
非零正纵频用 (A11) 并求 \(\sum_{m>0}e^{-p_m/2}=O(T)\)。负频用反射和 \(a\ge1/(2R_z^2)\)。零纵频按 [N11](../physical-thin111/ROTATION.md) 分离三维零频低端。实热时间 \(\tau\ge a T_z/M^2\)，短时高能和由 B2 得 \(O(X^2\tau^{-4})\)，其余实时间用 \(O(X^2)\)。具体在固定小正时间和其邻域，普通矩形值、非零标记热权和二阶中心差都是 \(O(X^2)\)，由逐轴二次及 W46。因而三维零频低端的值和斜率以及整个右半平面的二阶导数各有 \(O(X^2)\) 界，前两项指固定小正时间。分离高能和可用该时刻更早的中心差控制 \(E\ge1\) 的热权及一阶矩。三维零频扣除后的低端绝对值因而至多
\(C X^2[1+(T_z/M^2)^2(1+|\omega|^2)]\)，短时 B2 的有号值加上此低端上界足以支付正高能和。归一后 \(X^2\tau^{-4}/N\lesssim R_z^{-6}a^{-4}\lesssim a^{-1}\)，得到 (A13)。这些上端也控制各个被去掉部分的绝对费用。于实 \(b e^r\) 的高斯平均，乘 \(J\sup_{v\le-c_0J}|\psi(v)|\) 即为 \(O_A(M^{-A})\)，因为 \(J\ge M^{6/7}\)。这补足 (A12)。

## 2　角段上的普通项和余缝

在 \(\alpha=y_0/(xT)\) 上，若 \(J\le\sqrt T\)，直接取 \(a/d=0/1\)；否则取 (N13) 的第一有理中心。两种选择都给
\[
          y=xT(\alpha-a/d),\quad L=\sqrt{1+y^2},\quad w=dL\lesssim K .
\]
在 \(|r|\le (\log M)/100\) 时，\(v\lesssim zK/T+\sqrt{b\rho}\,K/M=o(1)\)，\(uv/s=xz^2/T\) 给 \(\sqrt T/z\to\infty\)。因此 (A4) 的全部估计适用，隐常数可依赖 \(C,c\)。高斯积分移路时 \(\Re\omega=b e^r/L\) 于射线上，(A13) 给 \(M,e^{|r|}\) 的固定幂，竖端及余尾如 (A12) 消去。

用 (A8) 的变量 \(q=\rho+z^2L/(2bR^2)\) 定义普通项，统一只保留 \(q\le M^{1/100}\)，此时仍有 \(v\le v_*\)。两端的平移量均为 \(O(1)\)，故遗漏的原积分在 \(\rho\gtrsim M^{1/100}\)，用 (A13) 付任意负幂。令 \(\mathcal B_z^\psi(b)\) 为该普通项替代 \(f_z^{[b]}\) 后的 (N24) 积分。由 (A4) 有
\[
 |I_z^\psi(b)-\mathcal B_z^\psi(b)|
 \lesssim \frac{J}{M^2 z^2}+\frac{b^2 J K^6}{M^6 z^6}+O_A(M^{-A}).  \tag{A14}
\]

普通项比较用 (A8) 前的逐角估计，但对 \(\Delta=z_2^2/(bR^2)\) 在 \(L>\Delta^{-1/2}\) 改用两端绝对值。具体，\(L\le\Delta^{-1/2}\) 上逐角费用至多
\(C(\Delta b^{-1}d^{-6} L^{-2}+M^{-2} z_1^{-4})\)。在另一段用 (A4) 第一行，主项的 \(dy_0\) 积分用
\[
        \sum_{d\ge1} d^{-5}\int_{L>\Delta^{-1/2}} L^{-3}\,dy
                          \lesssim \Delta .
\]
这沿各有理中心取 \(dy=dy_0\)，分子数至多常数倍 \(d\)。于是
\[
 |\mathcal B_{z_2}^\psi(b)-\mathcal B_{z_1}^\psi(b)|
       \lesssim \frac{z_2^2}{b^2 R^2}+\frac{J}{M^2 z_1^4}.         \tag{A15}
\]
该截断也可用于 (A8)，无需以整个角段的 \(L^2\) 最大值估计。

## 3　比较及复原

对 \(z,2z\) 用 (A12)、(A14)、(A15) 及正性。固定 \(a>0\)，用 (A9) 后的负导数比较，得
\[
 \begin{split}
 0\le\mathcal L_{2z}(a)-\mathcal L_z(a)
 &\lesssim_a z^{-4}\left[
   \frac{J}{M^2 b_0}+\frac{b_0 J K^6}{M^6}+\frac1{R^2 b_0^3}\right]+O_A(M^{-A})\\
 &\lesssim_a z^{-4}
       \frac{J^{5/4} K^{5/2}+J^{3/4} K^{7/2}}{M^4}+O_A(M^{-A}) .
 \end{split}                                                       \tag{A16}
\]
末项用 \(T\ge K^2\)。按二次幂求和，费用至多 \(O_a(J^{17/4}/M^4)+o(1)\)，在 \(J=o(M^{16/17})\) 上趋零。

在 \(z=Z_*\) 用固定 \(b\)。(A14) 第二项至多 \(O_b(M^{10/17-3/5})=o(1)\)，其余均消失。(A15) 可将普通项换回 \(z=1\)。原长上的 (A4) 第一式给 \(C_b d^{-6}L^{-3}\) 及总费用 \(O_b(J/M^2)\)；固定分母及固定 \(y\) 盒只遇到零角，因 \(J/T\to0\)。于是原角盒用 N20、N24 得 N25 的高斯平均。其余角段先截分母及 \(y\) 再去尾，第一项绝对可积，和 (A15) 相同。按 (A11) 及固定 \(n\) 的 \(k_n\) 去平滑，(A16) 给原 \(\mathcal L_1(a)\) 同一极限。这里 \(\mathcal L_1\) 使用权 \(e^{-p_m}\)，与 \(e^{-U_1}\) 的差由 (A11) 及固定 \(a\) 的半时间上端支付，为 \(O_a(R^{-2})\)。

按 [N48](../physical-thin111/ENDPOINT.md) 末段和 [WINDOWS §2–§4](../physical-thin111/WINDOWS.md) 扩充测试、复原质量平方及去端点即可得 (N4)。(N36) 和 (N35) 在 \(W/T\to0\) 时直接照 [LONG §4](../physical-thin111/LONG.md)。若 \(W/T\) 有正下界，则分成半宽在 \(T M^{-6/7}\) 与两倍之间的小段，用原 N35 已足够。固定 \(C_0\) 的 N3 若不能成立，取 \(C_0\to\infty\) 的反例列，则 \(J=o(M^{16/17})\)，有界 \(R\) 或 \(J\) 的情况仍由 J3–J5 或 B8 解决。所有回传仍只用原 N26 的限序。

## 4　保留两个尺度的实际值

仍取 \(M,R,J,W\to\infty\)。在 (A16) 第一行取两种 \(b_0\) 的较大者，即得 (N4)、(N36)、(N35) 的更细充分条件
\[
 \frac{J K^3+J^{3/4}K^{9/2}/\sqrt T}{M^4}\longrightarrow0,
 \qquad K=\min(J,\sqrt T).                                       \tag{A17}
\]
当 \(J\ge\sqrt T\)，因 \(J\le T\)，条件化为 \(J^3T^7=o(M^{16})\)。当 \(J\le\sqrt T\)，条件化为 \(J=o(M)\) 且 \(J^{21}=o(T^2 M^{16})\)。特别在 \(T\gtrsim M^{5/2}\) 时只需 \(J=o(M)\)。最坏的交界 \(T=J^2,\ J\asymp M^{16/17}\) 仍未给出一般的弱极限或零密度例外结论。

具体在 \(T\ge c M^{8/5},\ J\ge M^{6/7}\) 的待证部分改取
\[
 b_0=\max\left(\frac{M^2}{K^3},
             \frac{M^2}{J^{1/4}K^{3/2}\sqrt T}\right),\qquad
 Z_*=2^{\lfloor\log_2(b_0^{-1/4})\rfloor}.
\]
若 \(J\ge\sqrt T\)，(A17) 给 \(T^{17/2}=o(M^{16})\)，故 \(K\le M^{16/17}\) 且 \(J\le M^{32/17}\)。若 \(J\le\sqrt T\)，则 \(K=J\le M\)。因此 \(K\gtrsim M^{4/5}\)，\(M^{-1}\le b_0\lesssim M^{-3/14}\)，\(Z_*\le M^{1/4}\)，\(b_z\le\sqrt{b_0}\)，而 \(b_0 R^2\ge T^2/K^3\ge K\)。这些界足以逐项使用 (A11)–(A15)。特别在 \(J\le\sqrt T\) 时，选 \(d=1\) 给更好的
\(v\lesssim zJ/T+\sqrt{b\rho J}/M=o(1)\)
于共同截断上，所以不要求 \(J/M\) 按某个负幂衰减。\(J\ge\sqrt T\) 时的 \(K\) 上端仍同 §2。

在 (A16) 第一行内，首项至多 \(J K^3/M^4\)，中项是 (A17) 中两个正项的较大者，末项至多 \(J^{3/4}K^{9/2}/(M^4\sqrt T)\)。在末端用固定 \(b\)，(A14) 第二项至多 \(C_b (b_0 J K^6/M^6)\sqrt{b_0}=o(1)\)，第一项以及 (A15) 的 \(J/M^2\) 和 \(Z_*^2/R^2\) 都趋零，复原步骤照旧。
