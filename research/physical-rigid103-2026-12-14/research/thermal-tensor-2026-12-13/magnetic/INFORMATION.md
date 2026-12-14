# 两片的稳健信息量、允许负系数的秩和正生成

下端只用 [MAGNETIC](MAGNETIC.md)，不假设热谱展开。
上端先以同一原转移的热迹作有限格恒等比较，最后一节明确接第 62 轮的附加输入。
误差统一用概率的总变差 \(\sup_E |P(E)-Q(E)|\)，对总质量相同的有符号测度也沿用这个定义。
对数为自然对数。

## 1　同一事件上的两种价格

设 \(P\) 为真实两栏，\(P_A,P_B\) 为边缘，\(S=P_A\otimes P_B\)。
有一个矩形可测事件 \(E\)（对乘积 σ 代数可测，无需是单个矩形），满足
\[
              P(E)\ge 1-d,\qquad S(E)\le d .                      \tag{I1}
\]
给 \(\eta\in(0,1]\)，取 \(d<\eta/4\)。

**共同信息。** 对任一正生成器 \(Q(J,A,B)\)，
只要求 \(\mathrm{TV}(Q_{AB},P)\le1-\eta\)。允许连续标签，允许给标签后还有互信息。
用同一底 \(P_A,P_B\)，分别保留 \(Q\) 的边缘密度不超过 \(L=8/\eta\) 的地方，
删去边缘奇异部分。被删集合在 \(P\) 下质量至多 \(2/L\)，包括奇异集的 \(P\) 质量零。
在这两片剩余集合的积与 \(E\) 的交 \(E_*\) 上
\[
 Q_{AB}(E_*)\ge\eta-d-2/L\ge\eta/2,\quad
                (Q_A\otimes Q_B)(E_*)\le L^2d .
\]
二元相对熵与链式给
\[
 \boxed{\quad I_Q(J:A,B)+I_Q(A:B\mid J)\ge I_Q(A:B)
      \ge {\eta\over2}\log {1\over L^2d}-\log 2.\quad}             \tag{I2}
\]
右端为负时只用非负性。若 \(J\) 有限且给 \(J\) 后独立，
左端至多 \(\log|\mathcal J|\)。只要求接近真两栏，不假定代理有相同边缘。

**有符号秩。** 设质量为一的实测度 \(Q\) 为 \(q\) 个有限有符号乘积测度之和，
\(\mathrm{TV}(Q,P)\le1-\eta\)。把实总变差测度 \(|Q|\) 的两个边缘
各按 \(L=24/\eta\) 相对于 \(P_A,P_B\) 截断，奇异集不留。
因 \(\||Q|\|_1\le1+2(1-\eta)\le3\)，被删集合在 \(P\) 下质量至多 \(6/L\)。
于是与上式相同，\(Q(E_*)\ge\eta/2\)。
将 \(Q\) 限于保留矩形，得 \(Q'\)。它的**两个绝对边缘**都由 \(L P_A,L P_B\) 支配。
因此
\[
 \left|\int f(x)g(y)\,dQ'\right|
             \le L\|f\|_{L^2(P_A)}\|g\|_{L^2(P_B)}.
\]
这是对 \(|Q'|\) 作 Cauchy。对应算子秩至多 \(q\)。
确实在有界函数上任何 \(q+1\) 阶配对子式都为零，再以稠密性延拓。
它的 Hilbert–Schmidt 核 \(b\) 满足 \(\|b\|_2\le\sqrt q\,L\)。
以所有矩形指示函数对照，有 \(Q'=b S\)，没有假定原来的个别有符号因子绝对连续。
于是
\[
        \eta/2\le Q'(E)\le\sqrt{q d}\,L,\qquad
      \boxed{\qquad q\ge {\eta^2\over4 L^2 d}.\qquad}               \tag{I3}
\]
删掉两个矩形方向后才用二范数。直接假定小一范数误差给小二范数误差不成立。
式 (I3) 不要求符号分解的各项范数之和有任何上界。

对真实相隔 \(r\) 的两片，取 (M2) 的同圆好事件。
若两栏是同一圆上的 \(X,Y\)，用独立同律副本的 \(Z\) 即得 \(S\)。
每位置只留 (M4) 一位也可。故在 (M1) 下，任意固定 \(\eta>0\)，
(I2) 和 (I3) 分别给信息和对数秩的 \(\Omega_\eta(V/r^3)\) 下端。
这些局部结果允许先对每张片独立积分掉规范框架。

## 2　真实中间两片和共同生成的上端

本节在任意固定有限格，沿用普通同一转移 \(T\)，按正的首根取一，
核 \(T_j=T^j\) 连续非负且按算子半正定。记 \(K_j=\operatorname{Tr}T_j\)。
在一只 \(N\) 层真实圆上选 \(p\ge2\) 个不同时间点，按顺序分出的弧长为
\(l_1,\ldots,l_p>0\)，循环指标。令 \(h_i(x)=T_{l_i}(x,x)\)，
\(\nu_i(dx)\propto\sqrt{h_{i-1}(x)h_i(x)}\,d\lambda(x)\)，
\(\lambda\) 为同一原片底。对真实点联合律 \(\mu\) 有
\[
          \mu\le M\bigotimes_i\nu_i,\qquad
          M={\prod_i K_{l_i}\over K_N}.                           \tag{I4}
\]
逐臂 \(T_{l_i}(x,y)\le\sqrt{h_i(x)h_i(y)}\)，
再对每个 \(\nu_i\) 的分母作 Cauchy 即得。
这里每个热迹都按同一首根归一，公共指数完全消去。

取 \(p=2\)，立即有 \(I_P(A:B)\le\log(K_r K_{N-r}/K_N)\)。
取 \(p=4\)，在长短两段的中间各取一张真实片，合为 \(J\)，要求 \(r,N-r\ge2\)。
给定 \(J\) 后 \(A,B\) 独立，因两弧内部条件律为乘积。
将 \(\mu\) 相对于四份 \(\nu_i\) 的相对熵按 \(J\) 和其余两点分解给
\[
          I_\mu(J:A,B)\le\log M
      \le 4\log K_{\lfloor r/2\rfloor}\qquad(r\le N/2).            \tag{I5}
\]
没有将两个独立的小圆拼成中间片。

还有一次抽样上端。令 \(Q_j=\mu_{AB\mid J=j}\) 为正乘积律，
\(\nu=\nu_A\otimes\nu_B,\ \sigma=\nu_{J_1}\otimes\nu_{J_2}\)。
由 (I4)，\(dQ_j/d\nu\le M/(d\mu_J/d\sigma)(j)\)，在 \(\mu_J\) 几乎处处成立。
从而
\[
  E_{\mu_J}\left\|{dQ_J\over d\nu}\right\|_2^2\le M .
\]
取 \(n\) 份独立真 \(J\)，对条件律作等权平均。
其密度误差的期望平方范数至多 \(M/n\)，总变差均值至多 \(\sqrt{M/n}/2\)。
所以精度 \(\varepsilon>0\) 下存在正乘积近似
\[
                q_+\le\left\lceil M/(4\varepsilon^2)\right\rceil . \tag{I6}
\]
成本计乘积项数，每项真实桥积分仍要另付。不能把外链上相邻样本当成这里的独立 \(J\)。
对任意逐片观测，正分解和上端可一起推前。

## 3　同阶范围及连续极限的边界

本节再采用项目[第 62 轮 THIN (106)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12/math_tools/handoffs/2026-12-12/variance62/THIN.md)
的纸面结论和[原尺寸条件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12/math_tools/handoffs/2026-12-12/variance62/README.md)。
即取指定群和表示，所有空间周期至少 \(2m_*\)，
\(m_*\) 为不超过 \(c_G\sqrt\beta/\log(2+\beta)^{7/2}\) 的最大二次幂。
若 \(r\to\infty\) 且 \(r\le\beta^{1/8-\delta}\)，再满足 (M1)，则
\[
 \log K_j=(D\pi^2/45+o(1))V/j^3,\qquad j=r,\lfloor r/2\rfloor .
\]
于是对任意固定 \(0<\varepsilon<1\)，
\[
 \begin{array}{rl}
 I_P(A:B)&=\Theta(V/r^3),\\
 \inf_{\mathrm{TV}\le\varepsilon}
 [I_Q(J:A,B)+I_Q(A:B\mid J)]&=\Theta_\varepsilon(V/r^3),\\
 \log q_{\rm signed}(\varepsilon),\quad
 \log q_+(\varepsilon)&=\Theta_\varepsilon(V/r^3).
 \end{array}                                                        \tag{I7}
\]
第二行允许取平凡 \(J\)，另在要求条件独立时仍有同阶两端。
若 \(N/r\to\infty\)，用任意固定大倍数的 \(r\) 对长臂作单调比较，
(I5) 的首系数上端可取 \(16D\pi^2/45\)，两点的为 \(D\pi^2/45\)。
这里的 \(\Theta\) 没有声称首系数一致。
(I7) 也适用于保留同一实幅度或一位表的实验。
上游 (106) 没有在本包重证。移去该输入，(I1)–(I6) 和两种下端仍独立成立。

(M1) 的 \(r\) 是格步。主控第 97 轮希望在 \(b=C\log R_{\rm phys}\)
**物理距离**上使两种信息代价都低于空间体积阶。
本页在指定对数裸轨道上研究的是趋零的物理距离。
将 \(V/r^3\) 擅自替换成红外的 \((R_{\rm phys}/b)^3\) 没有依据。
这些结果对 \(U(1)\) 和 \(SU(2)\) 都有同样的阶，
可用来反查任何声称仅靠这样的体积幂次就已经看见非阿贝尔隙的推论。
