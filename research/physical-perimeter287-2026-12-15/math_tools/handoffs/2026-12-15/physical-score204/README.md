# 第 204 轮　原片流的得分、邻片噪声与条件慢模

2026-12-26，诺特路，式号 NS。接 [SL1–32](../physical-slit203/README.md)、[NG1–28](../physical-native203/README.md)、[DAP32–38](../physical-aperture199/README.md)。

* **何种失配会在两张邻片上重现。** 给整个初片逐边加一次球面噪声，外场强度取固定常数乘裸耦合。只给这份读数，把初片和远弧都积分，在对齐的两张邻片上用原三球度量。若宽 \(g\) 的单片口原速失配保持正值，有一部分读数对应的条件边缘中必须有 \(O(g)\) 的非常数根。更具体地，真实下一片热列在该低窗的平均非常数质量至少为 \(cT/(gN)\)，同一份单片预测的残差却只有 \(O(T/N)\)。只考查邻片的和也有条件方差门槛。见 NS8–20。这里的质量可以随细格消失。
* **自适应力只需看很粗的实读数。** 在补回时间键的真圆上，对齐的两侧电面给出一个线性源。先给原片，对源加独立高斯噪声，精度只取 \(C g\)（源以 \(\sqrt\beta\) 标准化）。SL25 必要的整项可以在固定相对误差内移到这份读数解释的协方差上。对任意随场转向的流，未解释部分都付同一个无维数上端。还有一项同时限定原片高频和外部低频的有符号检验。见 NS21–34。
* **方向熵会单独收点规成本。** 一份有界标量的真实 resolvent 梯度，在积 Haar 例上已可迫使有界总质量的 SL29 表示至少付出与边数成正比的信息。六种留边法可以免计局部换架，在原圆上仍保留跨口项。见 NS35–42。
* **有限区间协方差。** NS43–49 通过一次高斯读数恰好消去电面耦合，原速正失配迫使两侧共同解释的协方差累计至少达到 \(\log(1/g)-O(1)\)。NS51–53 检验对数的阶。

没有证明上述快混合或协方差上端在四维 Wilson 历史上成立。本篇不给物理正隙。

## 1　原史、输入和真相邻片

四维各向同性基本表示 \(SU(2)\) Wilson。正向边为概率 Haar，反向取逆，每正面一次实半迹，乘积单位三球。留真时间键、全 Gauss 正热迹、整数重数、动量、通量、共同四体积减法、原指定支撑相与同一裸史。按 [WN §1](../physical-window202/README.md) 取普通 S1，即标准空间 \(4,8,32\)、单位热长的 \(X_m\sum_i p_{mi}(X_mp_{mi}-1)^2=O(1)\)，\(X_m=1/\sum_i p_{mi}^2\) 有界，普通压力有正峰的共同提取。长度以 \(u_m=2^m u_0\) 计，工作圆 \((t,x,y,z)=(4,T,8,32)\)，时间整周 \(N\) 格。每批先选有限物理菜单和整步余量，在充分晚原外盒及其中充分细相容原格读原二重限，再增 \(m\)，最后增整数 \(T\)。\(o_*(1)\) 在固定菜单的前两种限消失。允许 \(T\) 依赖的任意小固定正物理长度。实际物理转移只用整格幂。以下有限格估计不需开窗消失。接回 SL3、NG9 等谱数时才用该条件和适用的口宽。

沿物理时间的首根归一正传递记 \(S\)，根 \(z_i\) 和实正交列 \(\phi_i\)。\(U=X_0\sim\pi\) 为初片。令
\[
 \begin{gathered}
 K_j=\operatorname{Tr} S^j,\quad K=K_N,\quad R=K_{N/2}/K,
 \quad \gamma T\le\log K\le CT,\qquad \log R\le CT,\\
 F_i(u)=z_i^{N/2}\phi_i(u)/\sqrt{S^N(u,u)},\quad
 I=\{i:-N\log z_i\le 2\log R+2T\},\quad j=|I|,\\
 Y=F_I(X_1),\quad B=E[Y\mid U],\quad
 \Sigma=\operatorname{Cov}(Y\mid U),\quad d=E\operatorname{Tr}\Sigma,
 \quad d\le12\delta_1\le C_0 T/N,
 \quad \delta_1=K_{N-1}/K-1 .                                      \tag{NS1}
 \end{gathered}
\]
投影补零。保留重根全空间，\(E\|F-B\|^2\le 12\delta_1+e^{-T}\)。\(d\) 是真下一片的条件方差，不能把谱截断尾 \(e^{-T}\) 加到 \(d\) 再乘 \(N\)。

沿 \(x\) 预定 \(q\) 处互不相交的删边集 \(G_i\)，记并为 \(G_*\)，跨口边归口。宽 \(g\) 时常取带空隙的同移族 \(q\asymp T/g\)，如 \(q=\lfloor T/(3g)\rfloor\)。\(s>0\) 固定，定义
\[
 L_i=(N/\beta)d_i^*d_i,\quad T_i=(1+s L_i)^{-1},\quad
 J_i=\sqrt{sN/\beta}\, d_iT_i B,\quad J=\sum_i J_i,\qquad
 \eta=q^{-1}\sum_i\langle B,(1-T_i)B\rangle.                       \tag{NS2}
\]
\(d_i\) 是口内微分，伴随按 \(\pi\) 取。各 \(J_i\) 在其余槽延零。内积含真底和输出列求和，矩阵范数不标注时为 HS。各次试验只动一个口，辅助时长按 \(sN\) 计，与全场 \(cN^2\) 和物理热长分开。谱定理和变分式给
\[
 \begin{split}
 q\eta&=\sum_i\inf_h\{E\|B-h\|^2+(sN/\beta) E\|d_i h\|^2\}
       =\sqrt{sN/\beta}\ E\langle d B,J\rangle,\\
 E\|J\|^2&\le q/4,\qquad
 \beta^{-1}E\|\delta_\pi J\|^2\le q^2/(sN).
 \end{split}                                                       \tag{NS3}
\]
确实每个极小元为 \(T_iB\)，残差为 \(\sqrt{sN/\beta}\,\delta_\pi J_i\)，流的平方用 \(x/(1+x)^2\le1/4\)。SL26 给
\[
 \left(q^{-1}\sum_i E\|F(U_s^{(i)})-F(U)\|^2\right)^{1/2}
       \le2\sqrt\eta+2\sqrt{12\delta_1+e^{-T}}.                     \tag{NS4}
\]
以下正失配总指此左边沿共同提取有固定正下端，故可取 \(\eta\ge\eta_0>0\)。

令 \(V_+,V_-\) 为经正反两组时间键平移到零时标架的完整相邻空间片。每个 \(V_{\pm,e}\) 是电面内和 \(U_e\) 同向的三边路径。时间键对整张邻片作点规变换，故 \(Y=F_I(V_+)\)。记 \(V=(V_+,V_-)\)，\(W=V_++V_-\) 是逐边四元数的欧氏和。积分掉其余真场后，
\[
 d\mathbf P(U,V)=c\,e^{\beta M(U)+\beta U\cdot W}\,
             b(V)\,dU\,dV,\qquad
 b(V)=e^{\beta[M(V_+)+M(V_-)]/2} S^{N-2}(V_+,V_-).                 \tag{NS5}
\]
\(M\) 为一张片上的空间面半迹和，\(c\) 吸收首根。对两张实片逐组换变量，Haar 和磁权不变。长弧的两端可独立点规转动，故时间键积分只给一。\(S^{N-2}\) 仍是原补弧。式中 \(N\ge4\)，所有有限格密度光滑严格正。

置 \(X=\sqrt\beta W\)，\(P_U\) 为欧氏槽到三球切槽的正交投影，\(J\) 也写成右乘 \(P_U\) 的欧氏矩阵。令
\[
 D=\operatorname{Cov}(Y,X\mid U),\quad C=\operatorname{Cov}(X\mid U),
 \quad d B=\sqrt\beta\,D P_U,\qquad
 Q_{\rm all}/\beta=P_U D^*(\Sigma+\epsilon I)^{-1} D P_U,
 \qquad \epsilon=1/(Nj).                                        \tag{NS6}
\]
微分 NS5 即证。\(P_U C P_U\) 恰为 NG3 的力矩阵。SL25 在这个坐标中是
\[
 a_0:=\| (\Sigma+\epsilon I)^{-1/2}D J^*\|_2
    =\sqrt{E\operatorname{tr}(J Q_{\rm all}J^*)/\beta}
    \ge \frac{q\eta}{\sqrt{s(Nd+1)}} .                           \tag{NS7}
\]
\(\|\cdot\|_2\) 指含真底的二范数。先用 \(E\operatorname{tr} DJ^*=q\eta/\sqrt{sN}\)，再对残差协方差白化作一次矩阵 Cauchy。\(J\) 的支撑自动取 SL17 的正确逆压缩所用的 \(Q_*\)。

## 2　固定精度观察初片，失配转为邻片慢模

### 2.1　一次静态读数

取 \(0<t\le 1/84\) 和 \(k=\beta/t\)。给 \(U\) 后在**所有初片边**上独立读一次 \(Z\)，每边相对概率 Haar 的密度为 \(c_k e^{k U_e\cdot Z_e}\)。读数给 \(U\) 后独立于真场其余部分。记
\[
 f(Z)=E[B\mid Z],\quad b_t(U)=E[f(Z)\mid U],\qquad
 m_t=E\operatorname{Tr}\operatorname{Var}(B\mid Z).
                                                                    \tag{NS8}
\]
以下向量方差不加 \(\operatorname{Tr}\) 时，若在标量等式中也指迹。沿单位切向 \(v\perp U_e\) 的读数得分为 \(k v\cdot Z_e\)。绕 \(U_e,v\) 张成的平面转动，归一分母恒定，二阶微分给 \(k^2 E[(v\cdot Z_e)^2\mid U]=k E[U_e\cdot Z_e\mid U]\le k\)。不同边得分条件独立。对每个标量输出作条件 Cauchy，再求和，可得
\[
 E\|B-b_t\|^2+\frac{t}{\beta} E\|d b_t\|^2\le m_t,\qquad
 m_t\ge\min\{1,qt/(sN)\}\,\eta .
                                                                    \tag{NS9}
\]
第一式的导数费用至多 \(E\operatorname{Var}(f(Z)\mid U)\)，与第一项之和正是 \(E\|B-f(Z)\|^2\)。第二式在 NS3 各口取同一个 \(b_t\)，梯度支撑不交。大固定 \(T\) 再细化，正失配要求 \(m_t\ge c qt/(sN)\)。这里无需高斯近似或任何分量消失。

另有可不读 \(B\) 的公式，
\[
 E\operatorname{Var}(Y\mid Z)=m_t+d,\qquad
 d\le E\|F_I(X_1)-F_I(U)\|^2 .
                                                                    \tag{NS10}
\]
第一式因给 \(U\) 后读数和 \(Y\) 条件独立。若固定 \(t\) 下 \(Nm_t/T\le b_T\)，直接将 NS9 的 \(b_t\) 用于 NG8–10。其与 \(F\) 的均方误差至多 \(2m_t+24\delta_1+2e^{-T}\)，平移等变，各同移口平均原速能量至多 \(T b_T/(qt)\)。同样可用于 NG14、NG61，不需另把 \(F\) 求导。

### 2.2　强外场的单片协方差

令 \(\rho_{z,V}\) 为给 \(Z=z,V\) 后 \(U\) 的真条件律。由 NS5，密度正比于
\(\exp\{\beta M(U)+U\cdot(kz+\beta W)\}\)。下式对**每个** \(z,V\) 成立，
\[
 \operatorname{Cov}_{\rho_{z,V}}(U)\preceq
       \frac{3}{k-42\beta}I\preceq\frac{6t}{\beta}I .               \tag{NS11}
\]

给出证明。任一边给全部其它边后，条件外场模长至少 \(b=k-6\beta\)，因四个磁面及两个电面各贡献至多 \(\beta\)。若球面外场为 \(a n\)，\(|n|=1\)，则 \(y=1-n\cdot x\) 在 \([0,2]\) 上的密度正比于 \(e^{-ay}\sqrt{y(2-y)}\)。与 \(e^{-ay}\sqrt y\) 在正半线的归一律比较，多出的因子单调不增，故 \(E y\le 3/(2a)\)。可用两个独立拷贝的反向协方差及分部直接核对。对单边弦距 Lipschitz 常数为 \(L_e(h)\) 的实词，
\[
 \operatorname{Var}_e h\le 3L_e(h)^2/b,\qquad
 \|\operatorname{Cov}_e(h,x)\|\le 3 L_e(h)/b .                     \tag{NS12}
\]
首式用 \(h(n)\) 作中心，次式逐单位向量用 Cauchy。

令 \(P_e\) 为该条件期望，\(a_{ef}\) 为两异边在空间面共现数，对角取零。每行和至多 12。改动 \(f\ne e\) 时，条件场的改变量至多 \(\beta a_{ef}\) 乘弦距。两场沿直线插值仍在 \(k z_e\) 的 \(6\beta\) 邻域。先改词再改场，对后者用 NS12 微分，
\[
 L_e(P_eh)=0,\quad L_f(P_eh)\le L_f(h)+(3\beta/b)a_{ef}L_e(h).
                                                                    \tag{NS13}
\]
共 \(n\) 根边，\(P=n^{-1}\sum P_e\)，对 \(L\) 取欧氏范数，用对称行和得
\(\|L(Ph)\|\le [1-(1-36\beta/b)/n]\|L(h)\|\)。
故固定格上 \(P^m h\) 一致趋向常数均值。分解 \(I-P\) 后逐边用 NS12 的方差式，
\[
 \operatorname{Var} h
    =\sum_{m\ge0}\langle h,(I-P)P^m h\rangle
    \le\frac3{bn}\sum_{m\ge0}\|L(h)\|\,\|L(P^m h)\|
    \le\frac3{b-36\beta}\|L(h)\|^2.                                \tag{NS14}
\]
取 \(h\) 为任意欧氏线性词即得 NS11。此处没有在全空间片无外场时主张收缩。

### 2.3　把慢方向落到对齐邻片

写 \(H_z(V)=E[B\mid Z=z,V]\)，\(v_z(V)=\operatorname{Var}(B\mid Z=z,V)\)，\(d_z=E[v_z\mid Z=z]\)，\(m_z=\operatorname{Var}(B\mid Z=z)\)。记 \(\sigma_z=\mathcal L(V\mid Z=z)\)。该律由 NS5 乘读数密度后**积分掉初片**并归一得到。\(H_z\) 只读 \(W\)。由 \(Y\) 可作预测、全方差及 NS11，
\[
 \begin{split}
 E d_Z&\le d,\quad E\|H_Z-Y\|^2=d-E d_Z,\qquad
 \operatorname{Var}_{\sigma_z} H_z=m_z-d_z,\\
 \nabla_W H_z&=\beta\operatorname{Cov}_{\rho_{z,V}}(B,U),
 \qquad \beta^{-1}\|d_V H_z\|^2\le
 2\beta^{-1}\|\nabla_W H_z\|^2\le12t\,v_z(V).
 \end{split}                                                       \tag{NS15}
\]
欧氏和 \(W\) 作为独立源求导，切向复合只付两份。给 \(z\) 后外场始终保留。直接用未对齐的空间片作和会破坏 NS5。

令 \(A_z=\beta^{-1}d_V^*d_V\) 取 \(\sigma_z\) 的单位三球型，在两张完整邻片上取伴随。\(P_z(u)={\bf1}_{(0,u]}(A_z)\)，只数非常数。因密度严格正光滑且底连通，常数根简单。由 NS15 的能量和窗外代价，
\[
 \begin{split}
 E\|P_Z(u) H_Z\|^2&\ge m_t-(1+12t/u)d,\\
 \|P_Z(u)Y\|_2&\ge \sqrt{[m_t-(1+12t/u)d]_+}-\sqrt d .
 \end{split}                                                       \tag{NS16}
\]
这是按 \(Z\) 条件底的直积分。正失配时 \(q\asymp T/g\)，\(s\) 固定，\(g\to0\)。取固定 \(t\) 或 \(t/(s g)\to\infty\)，每次先定 \(T,t\)，由 NS9、NS16 取足够大常数 \(C_1\)，有
\[
 E\|P_Z(C_1sT/q)Y\|^2\ge c_1 qt/(sN),\qquad
 \Pr\{\lambda_1(A_Z)\le C_1sT/q\}\ge c_1 qt/(sN).                 \tag{NS17}
\]
第二式用 \(\|Y\|\le1\)。若关心典型性，按质量 \(m_z\) 倾斜，则对任意 \(u>0\)
\[
 \frac{E[m_Z {\bf1}_{\{\lambda_1(A_Z)>u\}}]}{m_t}
       \le (1+12t/u)d/m_t\qquad(m_t>0).                           \tag{NS18}
\]
故 \(u/(s g)\to\infty\) 时这项失率趋零。NS17 不能改写成未倾斜下固定概率的结论。

还有一项只读邻片和的静态上端。令 \(c_z\) 为下式对欧氏光滑实函数 \(h\) 的最小常数，
\[
 \operatorname{Var}_{\sigma_z}h(W)
     \le c_z\beta^{-1} E_{\sigma_z}|\nabla_W h|^2,\qquad
 \mathcal P_t=\frac NT E[c_Z d_Z].
                                                                    \tag{NS19}
\]
按紧支撑内可数稠密族可取可测版本。由两片 Poincaré 及和映射可取 \(2/\lambda_1(A_z)\) 为上端。NS15 直接给
\[
 \frac{N m_t}T\le C_0+6t\mathcal P_t,\qquad
 \eta\le \frac{sT}{q}(C_0/t+6\mathcal P_t)\quad(qt\le sN).
                                                                    \tag{NS20}
\]
故固定 \(t\) 下只需 \(\mathcal P_t=o(q/T)\) 即可排除正失配。若有界则得到 NG9–10 的 \(O(g)\) 窗。也可只用 NS10 直接测 \(Nm_t/T\)。这两项均不需先求各口的流。若另有任意小固定正口宽的单片消失界，可先按每个 \(T\) 取共同内限上的有限上界再选 \(q(T)\) 足够大。所需读数、两片律和上述上界完全不依赖 \(q\)。不可随格数增长选 \(q\)。

## 3　只收费于低精度邻片读数

本节回到 NS5 的原底，不给 \(Z\)。固定 \(U\)，令 \(G\) 为独立欧氏标准高斯，另作一次读数
\[
 R_r=r X+\sqrt r\,G,\quad
 \widehat X_r=E[X\mid U,R_r],\quad \widehat Y_r=E[Y\mid U,R_r],
 \quad r>0.                                                       \tag{NS21}
\]
\(r\) 是整组邻片和的单位标准化精度，与热迹比 \(R\) 分开。后验只需在给 \(U\) 的真底上乘 \(\exp(R_r\cdot X-r\|X\|^2/2)\) 再归一。平方项包括两臂交叉，不能按各边等模删去。写 \(C_r,D_r,\Sigma_r\) 为给 \(U,R_r\) 后 NS6、NS1 对应的三个条件协方差。令
\[
 A_r=\operatorname{Cov}(\widehat Y_r,\widehat X_r\mid U),
 \quad M_r=\operatorname{Cov}(\widehat X_r\mid U),\quad
 S_r=\operatorname{Cov}(\widehat Y_r\mid U),\quad
 Q_r=P_U A_r^*(\Sigma+\epsilon I)^{-1} A_r P_U .                   \tag{NS22}
\]
这里 \(Q_r\) 已除去裸 \(\beta\)。\(Q_r\) 仍只有至多 \(j\) 秩。给 \(U\) 后的恒等式及矩阵序为
\[
 \begin{split}
 D-A_r&=E[D_r\mid U],\quad C-M_r=E[C_r\mid U],\quad
 \Sigma-S_r=E[\Sigma_r\mid U],\\
 (D-A_r)^*(\Sigma+\epsilon I)^{-1}(D-A_r)
   &\preceq C-M_r\preceq C(I+r C)^{-1}\preceq r^{-1} I,
 \qquad Q_r\preceq P_U M_r P_U .
 \end{split}                                                       \tag{NS23}
\]
先按总协方差分解，再用两份非负联合块的 Schur 补。线性最优预测的误差矩阵 \(C(I+rC)^{-1}\) 来自用 \(C(I+r C)^{-1}(R_r-r E[X\mid U])\) 预测中心化 \(X\)，不用 \(C\) 可逆。这里允许 \(J\) 的方向、范数和输出基同时随 \(U\) 改动。于是
\[
 \boxed{\quad
 \left|\sqrt{E\operatorname{tr} JQ_rJ^*}-a_0\right|
    \le\sqrt{q/(4r)},\qquad
 \sqrt{E\operatorname{tr} JQ_rJ^*}
    \ge\frac{q\eta}{\sqrt{s(Nd+1)}}-\sqrt{q/(4r)} .
 \quad}                                                          \tag{NS24}
\]
这是白化矩阵的二范三角，不声称 \(Q_r\preceq Q_{\rm all}/\beta\)。若 \(r=L sT/q\)，正失配时取大固定 \(L\) 就可使丢失占 NS7 下端的比例任意小，尽管 \(r\to0\)。对四元数和 \(W\) 的实际噪声标准差为 \((r\beta)^{-1/2}\)，比 \(\beta^{-1/2}\) 大 \(r^{-1/2}\) 倍。不能据此把全体裸坐标的总信息看成小量。

### 3.1　直接用真实后验重抽协方差

各式也可写成有限区间的正代价，
\[
 M_r=\int_0^r E[C_v^2\mid U]dv,\qquad
 S_r=\int_0^r E[D_v D_v^*\mid U]dv,\qquad
 A_r=\int_0^r E[D_v C_v\mid U]dv .                                \tag{NS25}
\]
给出微分核对。对任意两实词 \(a,b\)，用标准布朗密度 \(p_v(x)\) 作底，记
\(h_a(v,x)=E[a\exp(x\cdot X-v|X|^2/2)\mid U]\)。
每个 \(h_a\) 解反热方程 \(\partial_v h_a=-\Delta h_a/2\)。
按 \(p_v\) 分部，\(\int p_v h_a h_b/h_1\) 的导数等于
\(\int p_v h_1\,\nabla(h_a/h_1)\cdot\nabla(h_b/h_1)\)，两个梯度正是与 \(X\) 的后验协方差。固定格 \(X,Y\) 有界，紧正时段高斯尾控制各项，零时刻由有界收敛补上。逐坐标即得 NS25。每个 \(C_v\) 也等于两份真实后验独立拷贝之差的条件二阶矩除二。

保留符号求和，NS3、NS23 给
\[
 \left|\frac{q\eta}{\sqrt{sN}}-
       \int_0^r E\operatorname{tr}(D_v C_v J^*)\,dv\right|
     \le\sqrt{dq/(4r)}.                                            \tag{NS26}
\]
取 \(E\operatorname{tr}[(D-A_r)J^*]\) 作误差，用未加岭的联合协方差直接 Cauchy。故
\[
 \left(\frac NT\int_0^r E\|D_v\|^2dv\right)
 \left(\frac{sT}{q^2}\int_0^r E\|J C_v\|^2dv\right)
     \ge\left[\eta-\sqrt{\frac{sNd}{4rq}}\right]_+^2 .              \tag{NS27}
\]
第一括号至多 \(C_0\)。第二括号的未归一积分是 \(E\operatorname{tr}(J M_r J^*)\)，含全部跨口项。只要在 \(r/(s g)\to\infty\) 的一列上左边趋零，就有原速失配消失。取 \(r\to0\) 也可。反向，若 \(E\operatorname{tr} J C J^*\le C_2 q^2/(sT)\) 且失配保持正值，则在 \(r=L sT/q\) 时
\[
 E\operatorname{Var}(\widehat Y_r\mid U)\ge c_2 T/N .
                                                                    \tag{NS28}
\]
此项只看真下一片列在给初片以后还可由低精度邻片和解释的方差。只读一侧或删去 \(C_v\) 非对角块都没有 NS26 的等式。

### 3.2　同一流须在两种条件谱上分别集中

在 NS5 的联合空间上定义非负算子
\[
 \mathcal A=\beta^{-1}d_{G_*}^*d_{G_*}\quad(\text{固定 }V,U_{G_*^c}),
 \qquad
 \mathcal B=\beta^{-1}d_V^*d_V\quad(\text{固定 }U).
                                                                    \tag{NS29}
\]
两者均取真联合的条件伴随。它们与 NS2 的单片边缘、NS16 给读数后的邻片边缘不同。写
\[
 f=\beta^{-1/2}\delta_{\mathbf P}J
    =\beta^{-1/2}\delta_\pi J-J(X-E[X\mid U]),\qquad H=B-Y .
                                                                    \tag{NS30}
\]
由 NS5 第一式含两侧电面，磁面在相减时消去。因 \(Y\) 只读 \(V\)，有
\[
 \langle f,H\rangle=q\eta/\sqrt{sN},\quad
 \|H\|_2^2=d,\quad
 \|{\bf1}_{[0,a]}(\mathcal A) f\|_2^2\le aq/4,\quad
 \langle f,\mathcal B f\rangle\le q/2 .
                                                                    \tag{NS31}
\]
第三项把投影移给单位试词，再用第一种散度分部。末项对 \(V\) 求导，只动 \(X\)，切向和映射平方范数至多二。没有估 \(J\) 对 \(U\) 的二阶导。

令 \(P={\bf1}_{(a,\infty)}(\mathcal A)\)，\(L={\bf1}_{[0,b]}(\mathcal B)\)。给 \(U,V\) 后把高斯噪声平均一次，
\[
 K_r(U,V)=J(U)\big(E[\widehat X_r\mid U,V]-E[X\mid U]\big),\qquad
 \|f+K_r\|_2\le q/\sqrt{sN}+\sqrt{q/(4r)} .                       \tag{NS32}
\]
这是 NS3、NS23 和 Jensen。两种截断次序都给
\[
 \left|\frac{q\eta}{\sqrt{sN}}+
           \langle H,D'K_r\rangle\right|
 \le\sqrt d\left(\sqrt{aq/4}+\sqrt{q/(2b)}
                   +q/\sqrt{sN}+\sqrt{q/(4r)}\right),
 \qquad D'\in\{P L,L P\}.                                         \tag{NS33}
\]
例如 \(I-PL=(I-P)+P(I-L)\)。交换两个投影仍可分解，两式不要求交换律。因 \(P Y=0\)，在 \(PL\) 次序把 \(H\) 换成 \(PB\) 后 Cauchy，得
\[
 \boxed{\quad
 \frac NT\|PB\|_2^2\ \frac{sT}{q^2}\|PL K_r\|_2^2\ge\eta_0^2/4,
 \qquad \frac{sT}{q^2}\|LP K_r\|_2^2\ge\eta_0^2/(4C_0).
 \quad}                                                          \tag{NS34}
\]
适用条件为正失配、\(\eta\ge\eta_0\)，取 \(a=c q/(sT),\ b=L_0 sT/q,\ r=L_0 sT/q\)，\(c>0\) 足够小，\(L_0\) 固定充分大，再取后段格。确实归一误差至多
\(\sqrt{C_0}(\sqrt c/2+1/\sqrt{2L_0}+1/(2\sqrt{L_0}))+\sqrt d\)。
第一因子至多 \(C_0\)。故即使真对角力很大，若只集中在 \(\mathcal A\) 的低频或 \(\mathcal B\) 的高频，也不足以解释正失配。\(PL\) 的像未必同时位于两个谱窗，只断言两个指定次序上的检验。所有谱均可用相应真条件热流或有限格变分问题测定。

## 4　方向表示的点规成本

### 4.1　原标架下的无关成本

以下回到 SL28–30 的单位球方向和非负测度 \(W_U(d\theta)\)，质量均值 \(l>0\)，给余片 \(A_*=U_{G_*^c}\) 的质量倾斜及方向相对熵合记 \(\mathcal I\)。在左不变标架中按边的**终点**分组三维槽。保留不接触余片边的一批顶点 \(v\)，令 \(J_v\) 为对应槽，拼成 \(J_o\)，定义
\[
 b(U)=\max_v\|J_v\|^2,\qquad
 a(U)=\operatorname{tr}[(J_o J_o^*)^2],\qquad a/b=0\ \text{若 } b=0 .
                                                                    \tag{NS35}
\]
每个 \(J_i\) 来自点规不变的列和与点规交换的各口 resolvent，移动场后相应终点槽只受同一个伴随旋转。给 \(A_*\) 后内部各顶点仍可独立作概率 Haar 规变。对任意仅由余片预定的单位 \(\theta\) 有
\[
 E\left[\exp\left(\frac{\|J_o\theta_o\|^2}{8b}\right)\ \middle|\ A_*\right]\le4 .
                                                                    \tag{NS36}
\]
确实固定场后再作这组规变。\(J_o\theta_o/\sqrt b\) 为独立中心化向量和，每项模至多 \(\|\theta_v\|\)，故范数 \(Z\) 的均值至多一。逐个暴露旋转，对 \(Z\) 的 Doob 差，给过去后的值域长至多 \(2\|\theta_v\|\)。中心变量的对数矩母函数二阶导为倾斜方差，至多值域长平方的四分之一。积分两次再迭代给 \(\Pr\{Z>1+x\}\le e^{-x^2/2}\)。由 \(Z^2\le2+2(Z-1)_+^2\) 积分尾得 \(E e^{Z^2/8}\le 2e^{1/4}<4\)。\(b=0\) 时指数取零。

用 SL29 的同一参考底作熵不等式，再由 SL28 的压缩与 \(J_o^*J_o\) 配对，
\[
 \boxed{\qquad l(\mathcal I+\log4)\ge\tfrac18 E[a/b]
          \ge\tfrac1{8j} E[\|J_o\|^4/b].\qquad}                  \tag{NS37}
\]
此下端完全不含电面力。若能量平摊在许多内部顶点，单是报告点规坐标就可能超过 SL32 所需的费用。这里没有假定原场流已平摊。所有分母为 \(b=0\) 的比都按零计。

取具体反查。积 Haar 上选 \(n\) 张顶点互不相交的方环，\(p_k\) 为各自半迹，\(A=-\Delta\) 取整片积度量。设
\[
 h=n^{-1/2}\sum_k p_k,\qquad u=c\arctan h,\qquad B=(1+A)u,
 \qquad J=d(1+A)^{-1} B=du,\quad c=1/20 .
                                                                    \tag{NS38}
\]
\(\Delta h=-12h\)，\(\|dh\|^2=4n^{-1}\sum_k(1-p_k^2)\le4\)。
\(E h^2=1/4, E\|dh\|^2=3\)。由 \(12|h|/(1+h^2)\le6\) 及二阶导界 \(2\) 知 \(\|B\|_\infty\le c(\pi_{\rm c}/2+6+8)<1\)，\(\pi_{\rm c}\) 表圆周率。每顶点至多两个入槽，
\[
 b\le 2c^2/n,\qquad E\|J\|^2\ge c^2(3-4\Pr\{|h|>1\})/4\ge c^2/2,
 \qquad l(\mathcal I+\log4)\ge c^2 n/64 .                        \tag{NS39}
\]
最后一步用一行的 NS37 和 Jensen。此例检验一般的方向表示、点规和 resolvent 结构。它没有要求下一片预测关系，不能当作 Wilson 失配例。

### 4.2　六份条件表免计局部换架

按边方向 \(i=1,2,3\) 和下一循环坐标是否等于零分成六组。令 \(E_c\) 为第 \(c\) 组与 \(G_*\) 的交，\(A_c\) 给初片全部其余边，\(J_c\) 只留 \(E_c\) 各槽。左右两种矩阵配对给
\[
 J^*J\preceq6\sum_c J_c^*J_c,\qquad
 E\| (\Sigma+\epsilon I)^{-1/2}D J^*\|^2
  \le 6\sum_c E\| (\Sigma+\epsilon I)^{-1/2}D J_c^*\|^2 .         \tag{NS40}
\]
这是对六个向量的平方和估计，组内跨所有口。各组的补图连通，因其它两方向都保留，每个横截面内连通，且至少有一整条该方向的线保留。用补图一棵预定树，将所有头点标架搬到同一根。再取两个非树边闭路的四元数虚部在根处作 Gram–Schmidt 和叉积，得共同三维架。充分细格有两条这样的边。按补图 Haar 先固定树，再给两条非树边，两个虚部几乎处处不共线。真底绝对连续，零集可任定。这份标架只读 \(A_c\)，规变下按伴随等变。

对每组在这个标架中令非负测度 \(W_{c,U}\) 支配 \(J_c^*J_c\)，其质量均值为 \(l_c\)，按 SL29 用 \(A_c\) 定义 \(\mathcal I_c\)。可给方向附私币。对每个预定单位方向，给 \(A_c\) 后标架固定，沿左方向同时走 \(t/\sqrt\beta\) 的测地线体积不变。全作用沿该单位方向二阶导模至多 \(24\beta\)，故标准化全得分的条件矩母函数至多 \(e^{12t^2}\)。用两侧尾和条件 Jensen，
\[
 E[\exp(\theta^* Q_{\rm all}\theta/(192\beta))\mid A_c]\le5/3,
 \qquad
 \sum_c l_c(\mathcal I_c+\log(5/3))
   \ge\frac{q^2\eta^2}{1152s(Nd+1)} .                           \tag{NS41}
\]
第二式用 NS7、NS40，零组不计。给全部其它组后的固定标架及其构造无需付方向熵。若某组只需 \(m_c\) 个预定方向、质量逐场至多 \(b_c q\)，则该组左项至多
\[
 b_c q/e+l_c\log(5m_c/3).                                        \tag{NS42}
\]
确实质量倾斜费至多 \(l_c\log(b_c q/l_c)\)。取总质量 \(O(q)\)、固定 \(b_c\)，正失配仍要求某组 \(\log m_c\gtrsim 1/(sg)\)。代价来自组内未知场，NS37 的独立自由点规不能在连通补图下再次使用。给 \(A_c\) 以后还要同时说明该组所有口的交叉项。逐口编码后忽略交叉会丢掉 NS40 的尺度。

## 5　一次恰好消去电面耦合的读数

这里给出 NS20 以外的**有限区间协方差检验**。它不要求求解单片或邻片的谱。两侧各自有大方差仍不够，两块矩阵在同一方向上的交叠才计入上端。

保留 NS8 的独立球面读数 \(Z\)。任意先定 \(\lambda>0\)，例如 \(\lambda=t\)。用新的独立标准高斯 \(G\)，取
\[
 S_\lambda=\sqrt{\beta/\lambda}\ U+\sqrt{\lambda}\,X,\quad
 O_a=a S_\lambda+\sqrt a\,G,\quad
 \mathcal F_a=\sigma(Z,O_a),\qquad 0\le a\le1 .
                                                                    \tag{NS43}
\]
\(S_\lambda\) 只在本节表示读数源。只用各时刻的一时律，不要求共用同一 \(G\) 产生嵌套信息。NS5 给 \(U,V\) 的联合底乘读数似然后，多了 \(O_a\cdot S_\lambda-a\|S_\lambda\|^2/2\) 的指数。其混合项为 \(-a\beta U\cdot W\)，恰把原耦合改成 \((1-a)\beta U\cdot W\)。因此
\[
 U\perp V\mid\mathcal F_1,\qquad
 h(a):=E\operatorname{tr}\operatorname{Cov}(B,Y\mid\mathcal F_a),
 \quad h(0)=m_t,\quad h(1)=0 .                                   \tag{NS44}
\]
\(h(0)\) 用 \(B=E[Y\mid U,Z]\)。在终点 \(-\lambda\beta\|W\|^2/2\) 还在邻片侧。没有把正反两臂拆成独立样本。

对 \(D_0\in\{U,V\}\)，记 \(b_U=B, b_V=Y\)，令
\[
 \begin{split}
 C_{D_0}(a)&=\operatorname{Cov}\big(E[S_\lambda\mid\mathcal F_a,D_0]\mid
                                      \mathcal F_a\big),\\
 v_{D_0}(a)&=\operatorname{tr}\operatorname{Cov}(b_{D_0}\mid\mathcal F_a),
 \qquad D_{D_0}(a)=\operatorname{Cov}(b_{D_0},S_\lambda\mid\mathcal F_a),\\
 k(a)&=\|C_U(a)^{1/2} C_V(a)^{1/2}\|_{\rm op},\\
 \mathcal D_{t,\lambda}
 &=\int_0^1\frac{E[(v_U(a)+v_V(a))\, k(a)]}{E[v_U(a)+v_V(a)]}\,da .
 \end{split}                                                       \tag{NS45}
\]
下标 \(D_0\) 只作两端索引。每个 \(C_{D_0}\) 也可用 \(\operatorname{Cov}(S_\lambda\mid\mathcal F_a)\) 减再给相应端后的条件协方差均值。邻片侧计算 \(C_V\) 只需其和 \(W\)。分母为零时比取零。此处的权是真后验中的两份方差，权重本身可以很稀有。

对于每个固定 \(a\)，因为 \(b_{D_0}\) 是该端的函数，\(D_{D_0}\) 的第二个变量可换为该端对源的条件均值。先在 \(C_{D_0}\) 的像上白化再用联合协方差正性，
\[
 D_{D_0}=L_{D_0} C_{D_0}^{1/2},\quad \|L_{D_0}\|^2\le v_{D_0},\qquad
 2|\operatorname{tr}(D_U D_V^*)|\le(v_U+v_V)\,k .
                                                                    \tag{NS46}
\]
此处矩阵根可奇异。第二式是两个矩阵的 HS Cauchy，中间留两平方根的乘积。特别地，两块支撑正交时即使它们的迹都很大，右端仍为零。

给 \(Z\) 后按 NS25 的反热方程计算。有符号微分及独立于 \(a\) 的余量是
\[
 -h'(a)=E\operatorname{tr}(D_U D_V^*),\qquad
 E[v_U+v_V]=2h(a)+E\operatorname{Var}(B-Y\mid\mathcal F_a)
                       \le2h(a)+d .                              \tag{NS47}
\]
若 \(d=0\)，NS5 的严格正性使两端共用的 \(B=Y\) 恒定，\(\eta=0\)。以下 NS48–49 取 \(d>0\)，此时至少一端有非恒定列，正密度保证 \(E[v_U+v_V]>0\)。以 \(2h+d\) 作分母，NS46–47 给 \(-\partial_a\log(2h+d)\) 的上端为 NS45 被积量。无须 \(h\) 单调或全程为正。积分并用 NS9 得
\[
 \boxed{\quad
 \log(1+2m_t/d)\le\mathcal D_{t,\lambda},\qquad
 \eta\le \frac{sN d}{2qt}\big(e^{\mathcal D_{t,\lambda}}-1\big)
             \quad(qt\le sN).
 \quad}                                                            \tag{NS48}
\]
正失配时，对每个 \(\lambda>0\) 均有
\[
 \mathcal D_{t,\lambda}\ge
      \log\big(1+2\eta_0 qt/(C_0 sT)\big).
                                                                    \tag{NS49}
\]
取固定 \(s,t\) 和 \(q\asymp T/g\) 得 \(\log(1/g)-O(1)\)。用 \(g\asymp T^{-1/3}\) 时，只要一套读数的上包比 \((\log T)/3\) 低一个趋于无穷的量，就有原速失配消失。上包有界时 NS9、NS48 同样给出原速 \(O(g)\) 的窗口。若以 \(k(a)\) 对 \((Z,O_a)\) 的本质上确界作上端，则可以连 \(Y,B\) 都不读，代价是改用最坏读数。也可用 \(\sqrt{\operatorname{tr}(C_U C_V)}\)（先取乘积的迹再开方）替代算子范数。未证这些上端适用原史。

### 5.1　与原速谱数的接合

例如固定 \(t=1/84\)。将 \(Nm_t/T\) 的后段上端记为 \(b_T\)，可用 NS20 或 \(C_0(e^{\mathcal D_{t,\lambda}}-1)/2\) 估算。若 \(b_T\ge1\) 且 \(g b_T\to0\)，对同移口给单片消失和 SL3 后，在 NS9 用 \(b_t\) 作试列，取 \(u_T=\sqrt{g b_T}\)。与 NG8–9 同一低窗投影给
\[
 \Pr\{\dim{\bf1}_{[0,u_T]}(L_i\mid U_{G_i^c})\le n\}
 \le \sum_{k\le r_0 n}p_k^\downarrow
       +C\sqrt{g b_T}+Ce^{-cT}+o_*(1).
                                                                    \tag{NS50}
\]
\(r_0\) 为长轴首簇数，\(p_k=z_k^N/K\)。确实条件 Gram 投影由 \(F\) 换成 \(b_t\) 最多损失 \(2\|F-b_t\|_2\)，窗外质量至多平均能量除以 \(u_T\)。若 \(b_T\) 有界，可改用 \(u=C_\epsilon g\) 和固定失率 \(\epsilon\)。对开窗消失的适用口宽，结合 NG59–61 的右割线提取，可留 \(\exp(h_* T-o(T))\) 个根。NS4 或 NS9 与 NG14、NG71 接回同一原速单片硬标签。这里不从 NS17 的两片条件谱单独推出单片的根数。

在任意小固定正口宽都有 SL3 的版本下，若对无界 \(T\) 列只有逐 \(T\) 的有限 \(b_T\)，则在该列取 \(q(T)\gg T b_T\)，口宽为 \(T/(3q)\) 即可。此推论也可按存在性在共同提取上对角选口，先对每个 \(T\) 约定全部有理候选的逐一极限，不在任何单格上逐格缩口。若只采用 SL3 原定的 \(g\ge D T^{-1/3}\)，则仍需上文的相应增长上端。

### 5.2　为何对数不能直接换成比例

单独考查 NS43–48 的静态推理。取 \(0<t\le1/84, c=\sqrt{1-t^2}\)，两个符号 \(u,v\in\{\pm1\}\) 的联合概率正比于 \(e^{\beta t u v}\)。取四元数的三个欧氏正交单位向量，
\[
 U=c e_0+u t e_1,\qquad
 V_\pm=v e_1/2\pm\sqrt3\,e_2/2,\quad W=v e_1,\quad
 Y=v,\qquad B=u\tanh(\beta t).
                                                                    \tag{NS51}
\]
电面因子恰为 \(e^{\beta U\cdot W}\)。仍用 NS8 的连续球面读数 \(Z\)。设 \(p_\pm\) 是 \(u=\pm1\) 下的读数密度，\(d=\operatorname{sech}^2(\beta t)\)。由 Cauchy 及两密度的指数，
\[
 E\operatorname{Var}(u\mid Z)
  =\int\frac{2p_+ p_-}{p_++p_-}
  \ge\left(\int\sqrt{p_+p_-}\right)^2
  \ge e^{-2\beta t/(1+c)} .
                                                                    \tag{NS52}
\]
末步把场强从 \(\beta/t\) 改为 \(c\beta/t\)，积分之比下端为 \(e^{-\beta(1-c)/t}\)。取 \(\lambda=t\)，源去掉常数后沿 \(e_1\)，幅度至多 \(2\sqrt{\beta t}\)，两侧解释的方差均至多 \(4\beta t\)。于是
\[
 m_t/d\ge\sinh^2(\beta t) e^{-2\beta t/(1+c)},\qquad
 \log(1+2m_t/d)\le\mathcal D_{t,t}\le4\beta t .                    \tag{NS53}
\]
固定 \(t\) 令 \(\beta\to\infty\)，前者指数增长，后者恰为线性量级。这个例子只检验有限区间协方差的对数阶。它没有单片三球扩散、四维局域磁权或换轴谱条件。

## 6　旧式独核和外推边界

### 6.1　逐组核对

* SL1–6 的真迹输入沿 BU1–8，DAP35–36 用 \(K_{N-1}/K\)，凸性给 \(\delta_1\le e^{2\log R/N}-1\)。SL3 用同一秩投影移片，损失与秩无关。SL4 是给定余片后条件期望的伴随合成，SL5 的方差由可恢复的 \(F(X_1)\) 支付。高窗投影逐列求和再取平均得 SL6。该窗口是 \(O(T)\)。
* SL7–12 的 \(\bar H=E[H\mid U]+\Gamma\) 取正号。\(L\log p=J\)，分部给 \(E[J|s|^2]=-2E H(s,s)\)，故 Bochner 等式解出 Hessian 平方时混合项为 \(-E[J|s|^2]/2\)。联合四次矩用 \(d(d+2)\le3d^2\)，三角平方给 \(2\cdot9/2+2=11\)。SL12 的秩投影付 \(\sqrt j\)，未给自适应单位方向的常数上端。
* SL13–22 的协方差 Schur 补只压缩逆矩阵。保留全重根空间后 \(E_p z_i^{-N/2}=R\) 同时给 \(j\le KR^2 e^{2T}\) 及舍尾 \(e^{-T}\)。\(N j\epsilon=1\)，SL20 的两项均按固定菜单取内限。SL22 用 \(\log(X(T)/K)\ge cT-C\)，没有把低秩改速的根当作原速。SL23–26 由 NS1–7 及谱标量 \(1-e^{-x}\le2x/(1+x)\) 核对，SL25 的原分母用 \(Nd\le12N\delta_1\) 即得。SL27–32 的条件换底保留质量倾斜，尾积分常数为 \(1+2/(192/48-1)=5/3\)。NS35–42 说明其原标架的额外成本。
* NG6–10 先在未给余片的真底平移分配，再条件投影。NG11–13 里 \(d_A>e^b\) 的坏集按每份第二边缘 \(\le\pi\) 给 \(re^{-b}\)，另用 DAP8 付 \(e^{-b/2}\)。截幅水平平方 \(e^{\log K-3b}d_a\) 与条件二阶矩 \(\le2d_a\) 给支撑 \(2e^{-\log K+3b}\)。换为 \(Z\) 时平方误差的一范至多 \(2\sqrt{d_1}\)，删除坏纤维至多再付两倍。NG14 需要预定标签表。NG15–18 中全圆散度和边缘散度之差与纯初片函数正交，在同一个 \(F(U)-F(Y)\) 上只作一次 Cauchy 才有 \(q^2\)。
* NG19 阈值比 SL18 小 \(T\)，计数和尾分别用 \(e^{T/2}\) 与 \(e^{-T/2}\)。NG20 的固定方向在给余片后选，不能按口内实值重选。NG21 的权熵和 NG22–25 的有符号 Gram 保留同一真底，距 \(d_0\) 内至多 \(C(1+d_0/g)\) 个同宽口，所以除以 \(q^2/T\) 后只付平均对角乘 \(C(d_0+g)\)。NG26 的异球混合 Hessian 在无共面时为零，减去的是边缘散度配对。NG27 的对角 Ricci 为 \(+2I\)，故 NG28 吸收余项用的是 \(sT/q\to0\)。这些核对未发现改变上轮结论的错号或限序问题。

### 6.2　自由模型和限制

* 紧致 \(U(1)\) 的平坦角需保留绕数与磁通扇区，非零场强可在固定开窗有信号。三球的 \(3/b\) 估计及独立伴随换架不能逐字搬用。对三色 Maxwell 每个非零横振子单独取 \(\omega>0\)，作用为 \(\beta\sum[(x_{j+1}-x_j)^2+\omega^2 x_j^2]/2\)。令 \(\nu=2\operatorname{arsinh}(\omega/2)\)，\(p=2\sinh\nu\tanh(N\nu/2)\)。把无限线核 \(e^{-|j|\nu}/(2\sinh\nu)\) 按周期求和得 \(\beta\operatorname{Var}x_0=1/p\)。电面力协方差为 \(2+\omega^2-p\le2\)。以实高斯读数 \(Z=x_0+\sqrt{t/\beta}G\) 代替球面读数，给 \(Z\) 后对齐邻片的协方差为
\[
 \beta\operatorname{Cov}(V\mid Z)
    = R^{-1}+\frac{R^{-1}ee^*R^{-1}}{p+t^{-1}},\quad
 R^{-1}=\begin{pmatrix}
  \sinh((N-1)\nu)/\sinh(N\nu)&\sinh\nu/\sinh(N\nu)\\
  \sinh\nu/\sinh(N\nu)&\sinh((N-1)\nu)/\sinh(N\nu)
 \end{pmatrix},\qquad e=(1,1)^* .
                                                                    \tag{NS54}
\]
  第一块是固定零片后剩余 \(N-1\) 个振子的两端 Dirichlet 逆。用逆矩阵两端行解二阶递推核实。其行和至多一，故总协方差算子范数至多 \(1+2t\)。三色非零模直和相同，给定读数后真邻片的 \(\beta^{-1}\) 速率有下界 \(1/(1+2t)\)，可由白化独立高斯的 Hermite 展开得到。此处检查的是附加读数的条件谱。
* 物理纵向第一波 \(E=2a_{\rm lat}^{-1}\operatorname{arsinh}(\sin(\pi_{\rm c}a_{\rm lat}/x))\)。先连续限，方盒 \(x=Y\) 有 \(YE\to2\pi_{\rm c}\)，固定 \(Y\) 再增 \(x\) 则趋零。这里 \(Y\) 表盒边。正弦和余弦双模的同频不使梯度消失，裸格 \(O(1/\beta)\) 的平方质量换物理单位还需 \(a_{\rm lat}^{-2}\)。
* 等形状共形检验包括 Banks–Zaks 和热边界 \(\mathcal N=4\)，需各自核查物质、正热迹和换轴自旋边界，可能已有开窗信号。固定短边 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界点除以 \(u_m\) 后短边趋零。二者都不能按本稿的纯规范假设直接排除。NG29–57 的固定势链提示一步误差有界仍允许单片速率增快。以上未过 Scale114 的有限纵长 32 条件，未证明 Wilson 原场的原速快混合、全场滞后判别或物理正隙。

## 7　复算范围

在本目录运行 `python3 -IB check.py --lean`。需要 NumPy 和已有 Lean 4.32.0、Mathlib 缓存。脚本只读缓存，不联网，不做生产链采样。固定种子为 204093，有限格审计、浮点求积和解析证明分开。

| 公式 | 独立检查 |
|---|---|
| NS1–7 | 5,760 组有理标量。四元数群 \(Q_8\) 上单自环正传递，逐个枚举两组时间键，再按共轭对齐核对 144 组预测及得分微分。删去补臂有 72 组误差超过 \(10^{-6}\)。 |
| NS8–20 | 512 点三球高度求积，160 组不同阶球谐上的读数损失与梯度，80 组单边外场在两个邻边方向上的独立差分检验。多边作用的统一常数来自 NS12–14。 |
| NS21–28 | 24 组非高斯有限先验，包括秩亏协方差，二维独立高斯各 22 点、精度积分 14 点，分别计算观测前后协方差差值及平方、交叉积分。 |
| NS29–34 | 联合高斯模型的一阶多项式空间中，直接白化六维精度矩阵，两个口按各自条件方差解线性 resolvent。864 项截断检查，276 个投影对不交换，两种次序配对的最大差约 0.06783。 |
| NS35–42 | 用 \(Q_8\) 迹的三个取值精确合并 443 项有理概率，验证 NS39 所用矩界。27 种三维周期盒上的 162 个补图逐一检查连通及非树边数。\(Q_8\) 的矩只作有限代数复核，三球导数在正文计算。 |
| NS43–53 | 48 个双侧耦合高斯底，完整后验逆与两种条件 Schur 补互核，80 点复算有符号协方差积分和对数导数。二符号反查在 18 组参数上用连续球面读数，横向二球先精确积分，再对高度取 16,384 点求积。 |
| NS54 | 60 个周期振子分别对整圆、钉住一格、加读数后的精度求逆，与两端 Dirichlet 公式及三色直和比较。 |

[Lean 文件](Audit.lean) 核对 45 条实数、有限和及加性算子恒等式，逐条核对公理清单，仅允许 `propext`、`Classical.choice` 和 `Quot.sound`。未形式化条件概率、连续谱投影、规范积分和原史限序。所有输入沿用正文链接的原稿，本轮未增外部文献前提。
