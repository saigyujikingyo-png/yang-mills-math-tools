# 每种中心变化都是正跳率

采用 [JOINT](JOINT.md) 的全局形式、尺寸和三轴距离 \(S\)。记 \({\cal Z}=Z(G)^3,\ m=|{\cal Z}|\)，原 Gauss 转移除首值后为 \(T\)，\(T_\chi\) 表中心特征限制。令
\[
   d_\chi=-\log(\lambda_\chi/\lambda_0),\qquad
   r_\eta=-\frac1m\sum_\chi\overline{\chi(\eta)}\,d_\chi
                                      \qquad(\eta\ne1).
\]
实核保证 \(r_\eta=r_{\eta^{-1}}\) 为实。这里 \(d_\chi\) 用格能，勿与配置的井距混淆。定义
\[
 Y_n(\eta)=m^{-1}\operatorname{Tr}(U_\eta T^n),\qquad
 p_n(\eta)=Y_n(\eta)/\operatorname{Tr}(T_1^n).
\]
\(U_\eta\) 是实际中心插入，采用角色或其共轭作 Fourier 约定都得同一实数。\(T_1\) 为平凡特征部分。整数 \(n\ge2\) 时各 \(Y_n\) 都非负。

**结论。** 在所有充分小 \(h\)，
\[
 \boxed{\qquad r_\eta>0,\qquad
        -h\log r_\eta=S(\eta)+O_*(h^{1/10})\qquad(\eta\ne1).\qquad}  \tag{G13}
\]
因此首谱的全部 \(d_\chi\) 恰是一个有限可逆连续时间 Markov 生成元的非负能量。它在 \(\zeta\) 处以率 \(r_\eta\) 跳到 \(\zeta\eta\)。称其从单位出发的时间 \(t\) 律为 \(\nu(t,\cdot)\)。令 \(P_*(L,1+|\log h|)\) 是足够大的固定多项式，\(n_*=\lceil P_* h^{-47/30}\rceil\)。存在 \(c>0\) 使
\[
 \begin{split}
  p_n(\eta)&=\nu(n,\eta)\big(1+O(e^{-c h^{-9/10}})\big),
                                         &&n\ge n_*,\\
  p_n(\eta)&=n r_\eta\big(1+O(e^{-c h^{-9/10}})\big),
                     &&\eta\ne1,\quad n_*\le n\le h^{-M}.
 \end{split}                                                        \tag{G14}
\]
\(M\) 为任一预先固定的数。第一式无时间上限，是逐项相对误差。它对任意非负中心标记也成立。若只测可逆转移的主谱，Fourier 反演
\[
           d_\chi=\sum_{\eta\ne1}(1-\operatorname{Re}\chi(\eta))r_\eta
                                                                    \tag{G15}
\]
是精确的。将有多个非单位分量的 \(\eta\) 从 (G15) 删除，会改变实际能量。

## 1　先把生成元的 Fourier 系数分开

由 [最短路](../small-bridge80/GEODESIC.md) 和 [严格三角](../small-bridge80/STRICT.md)，可取 \(a=1/P(L)>0\)，对所有 \(\eta,\xi\ne1\)
\[
     S(\eta)\ge20a,\qquad S(\eta)+S(\xi)\ge S(\eta\xi)+20a .
\]
用 [AGMON (G10)](AGMON.md) 的同一井，再以中心平移将各井识别到单位井。对 \(R(t)\) 引入独立参数
\[
           R_u(t)=R[1]\,(t)+\sum_{\eta\ne1}u_\eta R_\eta(t),\qquad
           |u_\eta|\le\exp[(S(\eta)-e_h)/h] ,
\]
其中 \(e_h=P_1(L,1+|\log h|)h^{1/10}\ll a\)，多项式选到足够大。在 \(|t-1|\le h^2\) 时总扰动范数 \(\le e^{-h^{-9/10}}\)。按 [MARKS §2](../small-bridge79/MARKS.md) 的标量 Schur 补，\(t\mapsto t-R_u(t)\) 在以 1 为中心、充分高次幂为半径的小盘内有唯一首根 \(t(u)\)。此处 \(R[1]\,(1)\) 的分离为 \(c\kappa\)，由平凡扇区谱隙及补空间配方，\(R[1]'(1)\preceq0\)。外部逆范数由 (G11) 控，导数按逆平方公式控制。于 \(u_\eta=\chi(\eta)-1\) 时 \(t(u)=e^{-d_\chi}\)，单群的首值接近由 [第 76 轮](../spatial-flux76/LONG.md) 保证。

对 \(-\log t(u)\)、\(t(u)^n,\ n\le h^{-M}\)，取首根盘半径 \(h^p,\ p>M+2\)，两函数模均 \(\le2\)。次数 \(k\) 的项有 Cauchy 上端
\(2e^{-(\sum S(\eta_l)-k e_h)/h}\)。替换到特征上后，能产生标号 \(\eta\ne1\) 需某子集乘积为 \(\eta\)。对子集内的因子先两两用严格三角，再合并；每个未用因子也至少付 \(20a\)。\(k\ge2\) 时余量至少 \(20a\lfloor k/2\rfloor-k e_h\)，可吸收 \((2m)^k\)。设 \(b_\eta=\partial_{u_\eta}t(0)\)，由 [MARKS](../small-bridge79/MARKS.md) 的非负首返块知 \(b_\eta\ge0\)。于是对 \(\eta\ne1\)
\[
 \begin{split}
  0\le b_\eta &\le 2e^{-(S(\eta)-e_h)/h},\\
  |r_\eta-b_\eta|+
   \left|\frac1m\sum_\chi\overline{\chi(\eta)}e^{-nd_\chi}-n b_\eta\right|
        &\le e^{-(S(\eta)+3a)/h}\qquad (2\le n\le h^{-M}).
 \end{split}                                                       \tag{G16}
\]
注意右侧的 \(S\) 按指定的整个三轴标号取。仅用最便宜的两个标号之和不能给这里的结论。

取 \(n_0=\lceil h^{-7/4}\rceil\)。各特征的非首谱绝对迹和至多 \(e^{-c n_0\kappa}\)，其中 \(n_0\kappa=h^{-13/12+o(1)}\)。它比 (G16) 的余量小。另一方面 [真实最短桥](../small-bridge80/LOWER.md) 给
\(Y_{n_0}(\eta)\ge e^{-(S(\eta)+O_*(h^{1/3}))/h}\)。
若需保留端点规变费用，只要桥误差为 \(O_*(h^{1/10})\) 即足。两向比较得 \(b_\eta>0\) 以及 (G13)，再用 \(d_1=0\) 的 Fourier 恒等式得 (G15)。这一步没有假定对数 Fourier 系数预先具有正性。

## 2　短一些的原圆和负谱

下述上端还用于 [比较两份作用](COMPARE.md)。允许把原核改成其大步标记核 \(B^+\)，用本身首值重新归一。标记见 [TWIST (14)](../spatial-clock77/TWIST.md)，即在 \(W_j>P_2(L,1+|\log h|)\) 时乘 \(\exp(W_j/8)\)，这里 \(W_j\) 为原电价和两半磁价除 \(h^2\)。由权的 \(P\)-Lipschitz 性，把阈值多项式先取大，使标记后两侧倾斜算子范数之差除真空首值后 \(\le h^{10}\)。确实可将权的对数吸收到 \(W_j/8+P\)，再留 \(W_j/4\) 用阈值，剩下 \(W_j/2\) 作行列和，费用 \(\le e^P\)。故 (G10)、(G11) 保持，非首谱按模仍 \(\le1-c\kappa\)。负谱按模至多 \(h^{10}\)。各特征的首值若先只知距一 \(O(h^{10})\)，则仍是 §1 的首根，因为 (G10) 及同一配方先将该距离改到指数小。具体在 \(t=1\) 对平凡首向量的各井分量乘相位，在外域作最优延拓，Rayleigh 损失至多有限个非对角块范数之和。整个过程同 [CENSOR §3](../spatial-centre79/CENSOR.md)。因此 (G16) 的上端也适用于标记后的系数，正下端不需要。

取 \(|t|=\exp(-c_0\kappa)\)，其中 \(c_0>0\) 足够小。\(t-T\) 在每个扇区都可逆，逆范数 \(\le C/\kappa\)，且圆内恰含所有非首值。(G11) 的余量比 \(\kappa\) 大，故 (G10) 在这条圆上保持。还可将首返直接项改取 Hilbert–Schmidt 范数，间接项和它的一次导数改取迹范数。如 (G12) 后所述，倾斜的全核 Hilbert–Schmidt 范数至多 \(e^{O_*(1)}\)。两块中间的逆用 (G11) 即可。设 \(H=T_{AA}\)，\(J=(t-R(t))^{-1}\)。对每个角色，在圆上用 [CONTOUR (H7)](../small-bridge79/CONTOUR.md)
\[
 \begin{split}
  f_T-f_{T_{BB}}
    &=\operatorname{Tr}_A[t^{-2}(R-H)+t^{-2}J R^2-JR'],\\
  f_D&=\operatorname{Tr}[t^{-2}D^2(t-D)^{-1}].
 \end{split}
\]
右边 \(R,H\) 按相对标号带上前述参数。平凡扇区的 \(J\) 是整份逆的 \(A\) 压缩，故 \(J_u\) 在多圆盘上全纯且有界于 \(2C/\kappa\)。整份正则迹上界为 \(e^{O_*(1)}\)。按 §1 的 Cauchy 估计，对非单位 \(\eta\) 的系数上端是 \(e^{-(S(\eta)-2e_h)/h}\)，必要时增大 \(P_1\)。沿圆乘 \(t^n\) 积分，\(n\ge2\)，给出非首值的迹差。\(T_{BB}\) 自身由 (G11) 与二步迹给余量 \(e^{O_*(1)-c n h^{1/5}/L}\)。于是
\[
 \left|Y_n(\eta)-\frac1m\sum_\chi\overline{\chi(\eta)}e^{-nd_\chi}\right|
 \le e^{-(S(\eta)-2e_h)/h-c_0 n\kappa}
                       + e^{O_*(1)-c n h^{1/5}/L}.                 \tag{G17}
\]
第一项的保留是把乘 \(n\) 的高谱费用从 \(S/h\) 降至 \(e_h/h\) 的原因。对单位缝直接用无 Fourier 的非首值迹上端 \(e^{O_*(1)-c n\kappa}\)。

## 3　从正跳率到任意长的真实扭转实验

取 \(P_*\) 足够大使 \(c_0 n_*\kappa\ge 10e_h/h\)，并使 (G13) 中的误差至多 \(e_h\)。此时 \(n_* h^{1/5}/L\gg\max S/h\)。对真核用 (G15)，\(\nu(n,\cdot)\) 为 (G17) 的主项。由 (G16) 和 (G13)，到 \(h^{-M}\) 的多项式时长可用 \(n r_\eta\) 作相对比较。更长时间对单位元由 Fourier 得 \(\nu(t,1)\ge 1/m\)。对每个 \(\eta\ne1\) 由卷积
\[
      \nu(n,\eta)\ge \nu(n_*,\eta)\nu(n-n_*,1)
                          \ge \nu(n_*,\eta)/m .
\]
因此 (G17) 在以后所有时间的误差仍小于主项的 \(O(e^{-c h^{-9/10}})\)。分母 \(1+O(e^{-c n\kappa})\) 不改变误差，得 (G14)。实谱时间 \(t\ge n_*\) 也可用相同结论。对 \(t\ge n_0\) 直接用无 Fourier 的尾和上端。\(n_*\le t<n_0\) 时可在正谱外沿负实轴割开，用 \(z^t\) 的主支积圆弧，沿负缝两岸还需另控。具体可在半径 \(\exp(-2h^{1/4})\) 与 \(\exp(-h^{1/4})\) 之间选内圆，与所有扇区谱的距离至少 \(e^{-O_*(1)}\)。这是二步迹对高于 \(1/2\) 的本征值个数的直接界。在所余环域沿负实轴割开，积 \(z^t\) 的主支乘同一正则迹，正谱本征值按重数取留数。外圆如上。内圆及未保留的正谱迹绝对值至多 \(e^{O_*(1)-t h^{1/4}}\)。在割线两岸 \(|z|\ge e^{-2h^{1/4}}>1-c h^{1/5}/L\)，仍有 (G11) 的逆界，整份逆因真核正半定而范数至多二。故同一参数估计给两岸的差积分上端 \(C e^{-(S(\eta)-2e_h)/h-c_0 t\kappa}\)，另加可忽略的外域余项。这就给实数时间的 (G14) 第一行。对有负谱的标记核只取整数时间。
