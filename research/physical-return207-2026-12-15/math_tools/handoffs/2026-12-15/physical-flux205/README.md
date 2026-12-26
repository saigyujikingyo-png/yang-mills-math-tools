# 第 205 轮　稀疏重抽后只补一口，热列的多口差与电面力

2026-12-26，诺特路，式号 NF。接 [JM5–26](../physical-joint204/README.md)、[NS1–34](../physical-score204/README.md)、[NG1–28](../physical-native203/README.md)、[SL1–26](../physical-slit203/README.md)。

* **不设得分二矩上端。** 仍以小概率 \(h\) 在真实外部给定后独立标口重抽，再对一个事前均匀选出的测试口，给一次均值为 \(t\) 的指数时间的原条件扩散。只在这个口上读流。若原片 \(sN\) 正失配，新旧热列差与这个口的电面力差有指定符号的配对。可取 \(h,t,v\) 都趋零，\(v\) 是邻片电场的逐坐标精度。两种更新可以分开测。特别取 \(h\asymp g\) 时，只需重抽 \(O(T)\) 个口并补一口，\(t,v\) 为与细格无关的常数。见 NF6–15。
* **随机选一次尺度。** \(h\) 按倍数排成 \(n\asymp\log(1/g)\) 档，补口时间 \(t=a/h\)。取一档均匀随机实施，平均配对在 \(a=g/n^{3/2}\) 时已能以 \(o(1)\) 误差给出原片 resolvent 损失。只需固定正下端时，可降至 \(a=H g/n^2\)，\(H\) 为充分大的常数。取同一份后验，精度为最长的补口均时。对单一指定档没有这两个对数的改善。
* **直接查热列。** 一口的高频费用等于两向电面力的交叉协方差迹扣去有限时间热列损失。若这项费用不大，正失配强制高阶多口差，各阶都可由同一原条件重抽、不解原片 resolvent 地检验。还给出全热列的多口混合导数和电面条件累积量的等式，以及共同原片解的有符号交叉项为何逐对非负。见 NF16–33。

这些是有限原格估计和可否证的条件归约。首项没有单独断言 JM19 原试验在无二矩界下必有信号。尚未在 Wilson 峰列上排除正失配，也没有得到物理正隙。

## 1　原圆、限序和损失

四维基本表示 \(SU(2)\) 各向同性原 Wilson，正边概率 Haar、反向取逆，正面实半迹一次，片边用单位三球度量。留真时间键、Gauss 正热迹、整数重数、动量、通量、原支撑相、原裸史和共同四体积减法。沿 [WN §1](../physical-window202/README.md) 的普通全尾 S1，标准空间 \((4,8,32)\)、单位热长的 \(X_m=1/\sum p_{mi}^2\) 有界，\(X_m\sum p_{mi}(X_m p_{mi}-1)^2=O(1)\)，普通压力有正峰的同一提取。用 \(u_m=2^m u_0\) 作长度单位，工作圆 \((t_{\rm phys},x,y,z)=(4,T,8,32)\)，真时间周 \(N\) 步。每个 \(T\) 先定有限物理菜单、精度和整步余量，在充分晚外盒及其中充分细的相容原格读原二重限，再增层 \(m\)，最后增整数 \(T\)。\(o_*(1)\) 在每个固定菜单的前述内限和层限消失。物理时间只用整步。下文的 \(t\) 只记一次辅助扩散均时。

沿真时间首根归一传递 \(S\)，\(S\phi_j=z_j\phi_j\)，\(K_l=\operatorname{Tr}S^l,\ K=K_N,\ R=K_{N/2}/K\)。原圆为 \(\mathbf P\)，初片 \(U=X_0\) 的边缘 \(\pi(u)=d_N(u)^2/K,\ d_N(u)^2=S^N(u,u)\)。记
\[
 F_j(u)=z_j^{N/2}\phi_j(u)/d_N(u),\qquad
 Z=F_I(U),\quad Y=F_I(X_1),\quad f=Z-Y,\qquad
 d=E\|f\|^2\le12(K_{N-1}/K-1)\le C_0 T/N .                      \tag{NF1}
\]
用 [DAP32–36](../physical-aperture199/README.md)、JM2 的 \(\gamma T\le\log K\le CT,\ \log R\le CT\)。\(I\) 可用整列，也可用 SL18 的 \(-N\log z_j\le2\log R+2T\) 全重根截断，后者 \(E\|F-Z\|^2\le e^{-T}\)。所有有限格推导先做有限列。完整列在固定格上等距于平滑核 \(S^{N/2}(u,\cdot)/d_N(u)\) 的 Haar 二范空间列（取偶 \(N\)），或按非负平方和取极限。\(d\) 不加截断尾。本稿用当前的 \(Z\) 替代 JM11 的 \(B\) 作 resolvent 输入，最后一节给原输入的误差。

在一张片上沿 \(x\) 预定 \(q\) 个不交缺口 \(G_i\)，**无面同时读两口**。常用宽 \(g\) 的同移族，\(q=\lfloor T/(3g)\rfloor\)，跨界边归口，取整后有正余量。记 \(\delta=T/q\asymp g\)。\(\mathcal E\) 给除这 \(q\) 口以外全部真原边，含全部时间边，因而 \(Y\) 可读。给 \(\mathcal E\) 后各口成积，口内保留原磁相互作用。沿 \(G_i\) 的微分为 \(d_i\)，伴随注明真底。设
\[
 L_i=(N/\beta)d_{i,\pi}^*d_i,\quad T_i=(I+sL_i)^{-1},\qquad
 J_i=\sqrt{sN/\beta}\,d_iT_i Z,\quad
 \eta=q^{-1}\sum_i\langle Z,(I-T_i)Z\rangle,\qquad
 \sum_i\|J_i\|_2^2\le q/4.                                       \tag{NF2}
\]
\(s>0\) 固定，\(L_i\) 是先积分外场、原片只动一口的原速。\(J_i\) 在别口延零。内积含热列、全部槽和原底，矩阵用 HS 范数。令 \(D_s\) 为每口单独跑 \(e^{-s L_i}\) 后完整 \(F\) 的始末均方差再按口平均。由 \(x/(1+x)\le1-e^{-x}\le2x/(1+x)\) 及截断正交，
\[
                 2\eta\le D_s\le 4\eta+2e^{-T}.                    \tag{NF3}
\]
故所谓正失配可取 \(\eta\ge\eta_0>0\)。这些估计不要求单片消失。用 [EA9–12](../physical-arms204/README.md) 接回任意小正物理宽度的 SL3 和硬编号时才加换轴各首分量内的单片消失。\(g(T)\) 再小也在内限前固定。

## 2　一个口的短时补充如何替代二矩上端

令 \(V_\pm\) 用正反时间键搬到零片标架，\(X=\sqrt\beta(V_++V_-)\) 是 NS5 的四元数列，\(\bar X=E[X\mid U]\)。\(J_i\) 预投到 \(U\) 切槽。定义
\[
 A_i=\beta^{-1}d_{i,\mathbf P}^*d_i,\quad
 D_i=\beta^{-1/2}d_{i,\mathbf P}^*J_i
      =\sqrt{sN}\, A_i T_i Z=\frac{Z-T_i Z}{\sqrt{sN}}-C_i,\qquad
 C_i=J_i(X-\bar X).                                                \tag{NF4}
\]
\(A_i\) 给全外场和其它口后取原条件伴随。磁力在两种伴随相减时逐点消去，符号与 JM12 相同。因 \(d_iY=0\)，分部得
\[
   \frac{\sqrt{sN}}q\sum_i\langle f,D_i\rangle=\eta,\qquad
   \Pi_i D_i=0,\quad \Pi_i={\bf1}_{\{0\}}(A_i).
                                                                    \tag{NF5}
\]
\(\Pi_i\) 是给全部口外的重抽。给 \(\mathcal E\) 后的积律保证 \(A_i\) 强交换。具体地，在每条纤维上取各口的非负自伴谱并张量相乘，平均回 \(\mathbf P\)。常数根只在各自口内计，由连通和严格正密度简单。用 \(\lambda=(\lambda_i)\) 记联合谱变量，\(k=\#\{i:\lambda_i>0\}\)。记 \(\mu\) 为 \(f\) 的联合平方谱测度，质量 \(d\)。在 \(k>0\) 上可直接用 \(Z\)，因 \(Y\) 为 \(\mathcal E\) 可读。以后若附独立的高斯变量，把它也固定在 \(\mathcal E\) 外加的资料中。

事前等概率选一口 \(i\)。每口（含 \(i\)）以概率 \(h\in(0,1]\) 独立标出，标口按真条件完整重抽。另在第 \(i\) 口用 \(A_i\) 演化独立指数时间，均值 \(t>0\)。即
\[
 R_h=\prod_j((1-h)I+h\Pi_j),\qquad
 S_{t,i}=(I+tA_i)^{-1},\qquad
 R_h S_{t,i}\longleftrightarrow (1-h)^k/(1+t\lambda_i).
                                                                    \tag{NF6}
\]
被标口已完全重抽，若 \(i\) 被标，补充步可省去。两种步骤都固定全外场，均不是 \(L_i\) 的演化。允许独立预选有限多档 \((h,t)\)，用 \(P_i\) 表所选试验按档平均的转移，\(P_0\) 表只重抽的平均。乘子分别为 \(b_i(\lambda)\)、\(b_0(k)\)。定义
\[
 B_1=\sup_{\lambda\ge0}\sum_i\lambda_i b_i^2,\qquad
 B_2=\sup_{\lambda\ge0}\sum_i(b_i-b_0)^2,\qquad
 \rho=sNd/(4q)\le C_0s\delta/4 .
                                                                    \tag{NF7}
\]
两个上确界只看菜单。令余项 \(A_{\rm rem}=\sqrt{sN}\sum_i\langle f,P_iD_i\rangle/q\)。先移转移，再分部，再按所有口一次 Cauchy，
\[
 \boxed{\quad
 |A_{\rm rem}|^2\le\frac{sN}{4q}
       \sum_i\|A_i^{1/2}P_i f\|_2^2
   =\frac{sN}{4q}\int\sum_i\lambda_i b_i^2\,d\mu
   \le \rho B_1 .
 \quad}                                                          \tag{NF8}
\]
这一步直接用 \(J_i\) 的二范。JM18 的 \(M=q^{-1}\sum\|D_i\|_2^2\) 完全未出现。只有整口重抽时，取 \(k=1,\lambda_i\to\infty\) 得 \(B_1=\infty\)（\(h<1\)）。补充步正好压住这一类。

### 2.1　同一份低精度读数

另取标准独立高斯 \(G\)，一次给 \(O_v=vX+\sqrt v G\)，\(v>0\)。在每个实得端点上按 NS21–23 用
\[
 \widehat C_i=J_i\{E[X\mid U,O_v]-\bar X\},\qquad E_i=C_i-\widehat C_i,
 \qquad
 \sum_i\|E_i\|_2^2\le q/(4v),\quad
 \big\|\sum_i E_i\big\|_2^2\le q/(4v).
                                                                    \tag{NF9}
\]
给 \(U\) 后用 \(O_v/v\) 作 \(X\) 的试预测，分别左乘 \(J_i\) 和 \(\sum J_i\)，后者的 HS 平方恰逐口相加。给新片后再算后验。高斯与试验币独立，\(X\) 和高斯均不随更新改变。不能按读数改抽样律。

记 \(Z',\widehat C_i'\) 为同一测试口的同一次试验终点重新算出的量。期望含测试口和选档。由自伴性和 \(P_iY=Y\)，
\[
 \mathcal G=-\frac{\sqrt{sN}}2 E\langle Z-Z',\widehat C_i-\widehat C_i'\rangle
    =-\frac{\sqrt{sN}}q\sum_i\langle f,(I-P_i)\widehat C_i\rangle .
                                                                    \tag{NF10}
\]
以 NF4 换回 \(D_i\)，其中 \(Z-T_i Z\) 的误差至多 \(\sqrt d\)，因 \(0\le I-P_i\le I\) 且 \(\|Z-T_i Z\|_2\le1\)。噪声误差把 \(I-P_i\) 分为 \(I-P_0\) 和 \(P_0-P_i\)。前者用 NF9 的总和式，后者对所有 \(i\) 一次 Cauchy，用 \(\sum_i\|(P_0-P_i)f\|_2^2\le d B_2\)。得到
\[
 \boxed{\qquad
 |\eta-\mathcal G|\le \sqrt d+
     \sqrt\rho\left(\sqrt{B_1}+\frac{1+\sqrt{B_2}}{\sqrt v}\right).
 \qquad}                                                         \tag{NF11}
\]
直接给真 \(X\) 时删去噪声项。这里 \(\widehat C_i\) 必须跟随所测口。把它换成全口平均而仍只补一个随机口，NF8 的指标对齐就消失了。

一档时 \(\lambda/(1+t\lambda)^2\le1/(4t)\)，\(k(1-h)^{2k}\le1/(2h)\)，故
\[
       B_1\le(8ht)^{-1},\qquad B_2\le(2h)^{-1}.                     \tag{NF12}
\]
例如 \(h=\sqrt\delta,\ t=v=H\sqrt\delta\)，或 \(h=H\delta,\ t=v=1\)。\(H\) 取充分大常数时，对 \(\eta\ge\eta_0\)，充分大 \(T\) 后段必有 \(\mathcal G\ge\eta_0/2\)。若 \(ht/\delta,hv/\delta\to\infty\)，误差趋零。每次平均重抽 \(qh\) 口，另动至多一口。这里并不限制一口的裸边数。

### 2.2　平均多个尺度再用能量

令 \(h_l=2^l h_0\le1,\ l=0,\ldots,n-1\)，取 \(t_l=a/h_l\)，事前等概率选一档，所有档用相同 \(v\)。当 \(k\ge1\)，由 \((1-h)^k\le(1+kh)^{-1}\) 及把 \(kh_l\) 按是否超过一分组，
\[
 \sum_l\sqrt{k h_l}\,(1-h_l)^k
    \le\sum_l\min(\sqrt{k h_l},1/\sqrt{k h_l})
    \le 2/(1-1/\sqrt2)<8 .
                                                                    \tag{NF13}
\]
对 \(\lambda_i>0\)，\(\sqrt{\lambda_i} b_i\le 4/(n\sqrt{ka})\)，因为 \(\sqrt{\lambda_i}/(1+t_l\lambda_i)\le1/(2\sqrt{t_l})\)。且 \(0\le b_0-b_i\le b_0\le8/(n\sqrt{k h_0})\)。零根的差为零。于是
\[
 B_1\le16/(a n^2),\quad B_2\le64/(h_0 n^2),\quad
 |\eta-\mathcal G|\le\sqrt d+\sqrt\rho\left\{
      \frac4{n\sqrt a}+\frac1{\sqrt v}+\frac8{n\sqrt{h_0v}}\right\}.
                                                                    \tag{NF14}
\]
这是对一次随机选档后的**有符号平均**。若先逐档取绝对值再限制总误差，不得到 NF14。可以用
\[
 h_0=\delta^{2/3},\quad h_{n-1}\le\delta^{1/3}<2h_{n-1},
 \qquad v=a/h_0,\qquad
 a=\delta/n^{3/2}\quad\text{或}\quad a=H\delta/n^2 .
                                                                    \tag{NF15}
\]
前一选择误差为 \(O(n^{-1/4}+\delta^{1/3}n^{3/4})+o_*(1)\)，后一选择为 \(O(H^{-1/2})+o(1)+o_*(1)\)。后一式 \(H\) 足够大即能判别固定正失配。所有档 \(h,t,v\to0\)，但给定一个 \(T\) 时先定全部参数。给定 \(\mathcal G\) 时，NF3、11 同时给原速损失的双边界。小配对本身是可否证的充分条件。这里未证明原圆有此上端，也不以方差缺少统一控制的试验的小样本均值充当期望。

## 3　若只查 JM 的稀疏重抽，缺掉的究竟是哪一项

取一档 \(0<h<1\)，记 \(\mathcal G_0(h,v)\) 是 NF10 中只用 \(R_h\) 而不作补口的值。此时先对口取平均就是 JM 的 \(\widehat C\)。令
\[
 \begin{split}
 \alpha&=sN/q,\qquad
 \mathcal U_h(L)=\alpha\int (1-h)^{2k}
             \sum_i\lambda_i{\bf1}_{\{\lambda_i>L\}}\,d\mu,\\
 |\eta-\mathcal G_0(h,v)|
 &\le \sqrt d+\sqrt{\rho/v}+
        \sqrt{\rho L/(2h)+\mathcal U_h(L)/4}.
 \end{split}                                                     \tag{NF16}
\]
确实 NF8 的积分仍有意义，分开高低两段，低段用 \(k(1-h)^{2k}\le1/(2h)\)。高段是热列自身在该口的高频能量，先按真实其它口重抽衰减。与 \(M\) 无关。可从 \(F\) 的整列代替截断列给上界。

令 \(\mathcal G_1=\mathcal G-\mathcal G_0\)，它正好以 \(-\sqrt{sN}/q\) 乘 \(\sum_i\langle f,R_h(I-S_{t,i})\widehat C_i\rangle\)。因而有以下两种实测反向。

* 若 \(h/\delta\to\infty\)，精度满足 \(\delta/v\to0\)，在 \(L\to\infty,\ \delta L/h\to0\) 时 \(\mathcal U_h(L)\to0\)，则 JM 原稀疏重抽已够。若 \(\eta\ge\eta_0\) 而 \(\mathcal G_0=o(1)\)，这批阈值下 \(\liminf\mathcal U_h(L)\ge4\eta_0^2\)。这里允许 \(M\) 发散。仅用 \(h=1\) 当然不能做这个判别。
* 在 NF12 的 \(\delta/(ht),\delta/(hv)\to0\) 下，若同档 \(\mathcal G_0=o(1)\) 且 \(\eta\ge\eta_0\)，就有 \(\mathcal G_1\ge\eta_0-o(1)\)。在 NF15 第一种选择下相同结论用于平均。这要求补一口前后对原片有额外的相关响应。两个试验可以共用一次重抽，估值时要分别形成与起点的交叉差再相减，不能只取中点和终点两者的差相乘。

## 4　不解各口流的检验

以下取完整 \(Z=F(U),Y=F(X_1)\)。\(\eta,d,\mu\) 也按整列定义。仍取偶 \(N\)。各式在每个有限格上都只用当格真实积分。

### 4.1　同一张片两侧的电面力

用欧氏四元数槽，定义
\[
 X_\pm=\sqrt\beta\,P_U V_\pm,\qquad
 W_*=X_++X_-,\qquad L_*=X_{N/2}^{\rm sheet}.
                                                                    \tag{NF17}
\]
最后一项记真实对径片，和电面力 \(X_\pm\) 的符号分开。给 \(U,L_*\) 后两条实臂独立同律（其中一条反向）。在 \(L^2(\pi(dv))\) 的非负像中
\(F(u)(v)=S^{N/2}(u,v)/(\sqrt K\sqrt{\pi(u)\pi(v)})\)，平方给 \(L_*\mid U=u\) 的密度。因此由 [DAP29](../physical-aperture199/README.md) 的真实核微分，
\[
 \begin{split}
 \beta^{-1/2}d_U\log F(U)(v)
   &=E[X_+\mid U,L_*=v]-E[X_+\mid U],\\
 \beta^{-1}d_UF(U)^*d_UF(U)
   &=\operatorname{Cov}(X_+,X_-\mid U)\\
   &=\operatorname{Cov}(E[X_+\mid U,L_*]\mid U)\succeq0 .
 \end{split}                                                     \tag{NF18}
\]
第一式中每端的半磁权与归一分母抵消。第二式是作用于切槽的矩阵，未取输出迹前保留交叉。时间键已沿每条臂按真后验积分，不能由两根未经对齐的边直接代替。特别地
\[
 \begin{split}
 \mathcal W
 &=\alpha\int\sum_i\lambda_i\,d\mu
 =\frac{\alpha}{\beta}\sum_i E\|d_i F\|^2
 =\alpha\sum_i E\operatorname{tr}
          \operatorname{Cov}(X_{+,i},X_{-,i}\mid U),\qquad
 \eta\le \mathcal W .
 \end{split}                                                     \tag{NF19}
\]
末项直接用 \(1-T_i\le s L_i\)。这里只取不同口的各自槽。由交叉式算热列的梯度费用，不含同一侧的条件自方差。单独量 \(\mathcal W\) 仍可由极少量场付出。

对给定 \(t>0\)，令 \(U_{t,i}\) 为只给 \(i\) 作 NF6 补充步后的原片。置
\[
 \begin{split}
 r_i&=\lambda_i/(1+t\lambda_i),\qquad r_\Sigma=\sum_i r_i,\\
 \Psi(t)&=\mathcal W-\frac{\alpha}{2t}\sum_i E\|F(U)-F(U_{t,i})\|^2
       =\alpha\int\sum_i\frac{t\lambda_i^2}{1+t\lambda_i}\,d\mu
       \ge0 .
 \end{split}                                                      \tag{NF20}
\]
这是整个口在给真实外场后的频率费用。不会把 \(S_{t,i}\) 当作边缘算子 \(T_i\)。高于 \(1/t\) 的口内一阶能量总和乘 \(\alpha\) 至多为 \(2\Psi(t)\)。在 NF16 可取更便宜的有重抽权版本，按 \((1-h)^{2k}\) 在积分中加权。若不加权也有 \(\mathcal U_h(1/t)\le2\Psi(t)\)。

### 4.2　许多互不相同的口必须一起变化

可规定若干对口不得在一次混合差中共现。把每个口自身也列入它的禁用表，禁用关系对称，最大表长 \(b\ge1\)。例如要求每对口相隔大于 \(\ell>0\)，同移族有 \(b\le C(1+\ell/g)\)。本节与下节的 \(m\) 作阶数，和层号分开。下文的 \(\sum_{\rm ok}\) 取满足要求的**有序** \(m\) 元组。令
\[
 \begin{split}
 \Xi_m(t)&=\alpha\int\sum_{\rm ok}r_{i_1}\cdots r_{i_m}\,d\mu
  =\frac{\alpha}{t^m}\sum_{\rm ok}
       \big\langle F,\prod_{j=1}^m(I-S_{t,i_j})F\big\rangle,\\
 \Theta_m&=\sum_{\rm ok}
       \big\langle F,\prod_{j=1}^m(I-\Pi_{i_j})F\big\rangle,\qquad
 0\le\Xi_m(t)\le \alpha t^{-m}\Theta_m .
 \end{split}                                                      \tag{NF21}
\]
每一项都能用两套边的各个角点复算。给 \(\mathcal E\) 后从平衡开始，各选中口独立形成一对始末值，用其它口原值不动。以 \(F_D\) 记换成子集 \(D\) 的末值后算出的整列。对 \(S\) 取对应 \(S_{t,i_j}\) 或 \(\Pi_{i_j}\)，
\[
 \big\langle F,\prod_{j=1}^m(I-S_j)F\big\rangle
      =2^{-m} E\Big\|\sum_{D\subset[m]}(-1)^{|D|} F_D\Big\|^2 .
                                                                    \tag{NF22}
\]
平方展开后，两份取值不同的口按对称差出现。各对可逆，给定对称差恰有 \(2^m\) 种有序取法。整列内积也可用 \(S^N(u,u')/(d_N(u)d_N(u'))\) 直接读。角点必须共享同一批新边。

给 \(L>0\)，若 \(2b(m-1)\le t L\)，则
\[
 \boxed{\qquad
 \eta\le\mathcal W\le
       \Psi(t)+\alpha d L+(2/L)^{m-1}\Xi_m(t).
 \qquad}                                                          \tag{NF23}
\]
确实在 \(r_\Sigma\ge L\) 的每一点谱上，选好 \(j\le m-1\) 个口后，删除至多 \(jb\) 个口，能删去的 \(r\) 质量至多 \(jb/t\le L/2\)。于是所有可用的 \(m\) 元积之和至少 \(r_\Sigma(L/2)^{m-1}\)。在低侧直接收 \(Ld\)，最后用 NF20。

例如取 \(L=c/\delta,\ sC_0 c\le\eta_0/4\)。若正失配且 \(\Psi(t)\le\eta_0/4\)，则同时有
\[
 \Xi_m(t)\ge\frac{\eta_0}2
       \left(\frac{c}{2\delta}\right)^{m-1},\qquad
 \Theta_m\ge \frac{\eta_0 t}{2\alpha}
       \left(\frac{ct}{2\delta}\right)^{m-1}
 \quad\left(1\le m\le 1+\frac{ct}{2b\delta}\right).               \tag{NF24}
\]
固定小 \(t>0\)、只禁止重复时，至少查到 \(c't/g\) 阶。只要 \(\delta/t\to0\) 也可令 \(t\to0\)。要求相隔 \(\ell\) 的多口，阶数变为 \(1+c't/(g+\ell)\)。这是总量，有序组数可很大。\(\Theta_m\) 下端可因 \(1/N\) 而小。这里没有把 \(\Psi(t)\to0\) 当作固定原格的 \(t\downarrow0\) 自动推出的统一结论。NF23 估的是整列一阶能量，对有很高但权很小的谱会有损失。

### 4.3　多口导数中保留所有电面交叉

对不同口，只要无共面，分部积分可逐个做而不改变其它口的伴随。由 NF21 和 \(r_i\le\lambda_i\)，
\[
 \Xi_m(t)\le
 \frac{\alpha}{\beta^m}\sum_{\rm ok}
       E\|d_{i_1}\cdots d_{i_m} F\|^2
   =\alpha\int\sum_{\rm ok}\lambda_{i_1}\cdots\lambda_{i_m}\,d\mu .
                                                                    \tag{NF25}
\]
异球微分取张量积，不在同一根球边上重复。令 \(\kappa_B\) 是按非空指标子集 \(B\subset[m]\) 各取一个槽的联合条件累积量，单点为均值。具体用对数矩母函数对各槽一次微分。按真实 \(U,L_*\) 和真实 \(U\) 的两种底，令
\[
 \mathcal T_B=
    \kappa_B((X_{+,i_j})_{j\in B}\mid U,L_*)-
    \tfrac12\kappa_B((W_{*,i_j})_{j\in B}\mid U),\qquad
 \frac{1}{\beta^m} E\|d_{i_1}\cdots d_{i_m}F\|^2
    = E\left\|\sum_{\mathcal P}\bigotimes_{B\in\mathcal P}\mathcal T_B\right\|^2 .
                                                                    \tag{NF26}
\]
和取全体集合划分，输出槽按原顺序排回。半程核的初片磁权恰由整圈对角的平方根抵消。对各口独立沿测地线动一下，电面指数对不同口没有混合导。故归一列的对数混合导除以 \(\beta^{|B|/2}\) 就是 \(\mathcal T_B\)。再对指数微分，按划分求和，平方中的 \(F^2\) 正好把对径积底换为真两片底。二阶时尤其要留 \(\mathcal T_{\{1\}}\otimes\mathcal T_{\{2\}}\) 与 \(\mathcal T_{\{1,2\}}\) 的交叉。高阶的单一联合累积量没有 NF24 下端。

## 5　共同原片解消去混合导数的符号歧义

仍在这些口的并上，先积分真外场。对截断或整列 \(Z\) 取一个共同解
\[
 A_\pi=\beta^{-1}\sum_i d_{i,\pi}^*d_i,\qquad
 u=(I+\alpha A_\pi)^{-1} Z,\qquad
 \eta_*=\langle Z,Z-u\rangle\ge\eta,\qquad
 \alpha\sum_i\|A_i^{1/2}u\|_2^2\le1/4 .
                                                                    \tag{NF27}
\]
每个 NF2 的损失都是 \(\|Z-w_i\|_2^2+(sN/\beta)\|d_i w_i\|_2^2\) 的下确界。在平均中强制同一 \(w_i=w\) 得 NF27。共同解只给上端，不能由大的 \(\eta_*\) 倒推每一口的正失配。固定格上可按口外纤维解光滑有质量项的椭圆方程，见 NG15。

设 \(D_i^*=\sqrt{\alpha}A_i u\)，星号在本节只是共同解的标记。令 \(\mu_u\) 为 \(u\) 的联合平方谱测度，\(\Lambda=\sum_i\lambda_i\)。则
\[
 \begin{split}
 \eta_*&=\sqrt\alpha\,\langle f,\sum_iD_i^*\rangle,\qquad
 \|\sum_iD_i^*\|_2^2=\alpha\int\Lambda^2\,d\mu_u
        \ge \eta_*^2/(\alpha d),\\
 \langle D_i^*,D_j^*\rangle
  &=\alpha\int\lambda_i\lambda_j\,d\mu_u
   =\alpha\beta^{-2}E\|d_i d_j u\|^2\ge0\qquad (i\ne j).
 \end{split}                                                      \tag{NF28}
\]
第一式在 \(Z\) 上分部，用共同方程，\(Y\) 项为零。\(d=0\) 时 \(\eta_*=\eta=0\)。对角为 \(\alpha\|A_i u\|_2^2\)，未换成普通 Hessian。逐口分别求解时 NG26 是两份导数的乘积，符号并不确定。即使在本节，正号也只给全场散度，扣去边缘散度后的电力交叉仍可变号。

对相同禁用表令
\[
 B_{\rm near}=\alpha\int \sum_{i,j\ {\rm 禁用}}\lambda_i\lambda_j\,d\mu_u ,
 \qquad
 B_m=\alpha\int\sum_{\rm ok}\lambda_{i_1}\cdots\lambda_{i_m}\,d\mu_u
 =\frac{\alpha}{\beta^m}\sum_{\rm ok}E\|d_{i_1}\cdots d_{i_m}u\|^2 .
                                                                    \tag{NF29}
\]
为使几何常数明确，此处禁用按口中心在 \(x\) 圆上距离 \(\le\ell\) 判定。\(B_{\rm near}\) 用距离 \(\le2\ell\)，自身也计入。\(B_m\) 用距离 \(>\ell\)。只禁重复时取 \(\ell=0\)。任意 \(L>0,m\ge2\) 有
\[
 \boxed{\quad
 \eta_*^2\le\alpha d\left[
 L/4+4(m-1)B_{\rm near}
        +2^{m-1}L^{2-m}B_m\right].
 \quad}                                                          \tag{NF30}
\]
证明在每点谱上记距离 \(\le2\ell\) 的二次和为 \(p\)。当 \(\Lambda<L\)，用 \(\Lambda^2\le L\Lambda\) 再用 NF27。当 \(4(m-1)p\ge\Lambda^2\)，用中项。余下逐次选口，至多 \(m-1\) 个禁用邻域的并可不交分到这些中心，每份内任意两个中心距离至多 \(2\ell\)。各份 \(\lambda\) 质量平方和至多 \(p\)。故每步所删质量 \(\le\sqrt{(m-1)p}<\Lambda/2\)，全部可用 \(m\) 元积至少 \(\Lambda^m/2^{m-1}\)。在 \(\Lambda\ge L\) 上用末项。乘 \(\alpha\) 积分，接 NF28 即得。

取 \(L=c/\delta\)，选 \(c\) 使 \(sC_0 c/4\le\eta_0^2/4\)。若 \(\eta\ge\eta_0\)，凡 \(4s C_0\delta(m-1) B_{\rm near}\le\eta_0^2/4\) 都要求
\[
      B_m\ge\frac{\eta_0^2}{4s C_0\delta}
                  \left(\frac{c}{2\delta}\right)^{m-2}.
                                                                    \tag{NF31}
\]
因此可直接查近处二次项和任一阶的混合导数，二者不能同时太小。未给 \(B_{\rm near}\) 的原史上端。NF23 用 \(F\) 的一阶高频项及有限重抽，NF30 用共同解的二次项及异口导数，这两个条件不可互换。

### 5.1　一个只要求谱紧性的充分条件

在**整个原片**上取 \(H=(N/\beta)d_\pi^*d\)。令 \(\nu_F\) 是 \(F\) 在该算子上的平方谱测度，质量一。取同移口，令 \(a_G\) 为覆盖该口的整栏占全周比例，\(a_G\le(g+O(N^{-1}))/T\)。用平移等变性在未给余片前按栏分摊，试同一整片解 \(w=(I+s a_G H)^{-1}F\)，则对每一口
\[
 \langle F,(I-T_i)F\rangle
       \le\int\frac{s a_G x}{1+s a_G x}\,d\nu_F(x)
       \le s a_G R_0+\nu_F((R_0,\infty)).
                                                                    \tag{NF32}
\]
只在试词的梯度处用平移，对实际条件律没有按体积缩放。全谱权无需有界一阶矩。第一次不等式的右端也在 \(R_0=1/(s a_G)\) 给 \(\nu_F((R_0,\infty))/2\) 的上界。因而对任意 \(0<\varepsilon<1\)，若正失配，则
\[
 \nu_F((\varepsilon/(s a_G),\infty))\ge\eta_0-\varepsilon .
                                                                    \tag{NF33}
\]
若对无界 \(T\) 列能逐 \(T\) 取有限的 \(R_T\) 使后段上包尾质量 \(\le\epsilon_T\to0\)，则先定 \(g(T)>0\) 使 \(s g R_T/T\to0\)，即有单口原速失配消失。此条件允许一阶矩由小权的高频发散。可按每个固定 \(T\) 约定有理阈值和口宽的共同提取。无需逐裸格重选口。对这些口有 EA 的单片消失时，以 \(w\) 的平方误差和能量或直接按 \(I-T_i\) 的窗外费用，接 NG8–10、NG61、JM7–10。比如 \(\eta=o(1)\) 时取 \(u_T\to0,\ \eta/u_T\to0\)，则 \(L_i\) 在 \(u_T\) 以外的整列质量至多 \((1+s u_T)\eta/(s u_T)\)，同移口全部相同。结合 SL3 与 NG61，典型余片上可以保留 \(\exp(h_* T-o(T))\) 个方向。只据 NF32 未得 \(O(g)\) 窗。


## 6　反查与 JM 独核

### 6.1　NF14 的对数量级

对任何事前随机菜单，若 \(ht\le a\)，且所有 \(h\) 落在 \(n\) 个形如 \([H/2,H]\) 的区间内，\(1/(2q)\le H\le1/2\)，则
\[
                    B_1\ \ge\ \frac{1}{128 a n^2}.                 \tag{NF34}
\]
取质量至少 \(1/n\) 的一个区间，设 \(k=\lfloor1/(2H)\rfloor\)。于是 \(1/(4H)\le k\le q\)。在 \(k\) 个口各放一个根 \(\lambda_i=H/(2a)\)，其余为零。该区间内 \( (1-h)^k\ge1-kh\ge1/2,\ 1+t\lambda_i\le2\)，故活跃口 \(b_i\ge1/(4n)\)，代 NF7 即得。NF15 后段满足区间要求。这是 NF8 只保留联合乘子和 \(\sum\|J_i\|_2^2\) 时的障碍。没有证明每个菜单都在真实 Wilson 的热列上取到这个坏模。

另取独立公平二符号，每口 \(A_i=\lambda_i(I-\Pi_i)\)，\(f\) 取一个子集的符号积。上段任一联合谱点都能直接实现。若只有一个活跃口，\(\lambda=h^{-3}\) 而 \(t=h\to0\)，JM 纯重抽只删除 \(h\) 的比例，NF6 余量小于 \(h^2\)，二口以上的 NF22 差全零。若所有 \(q\) 口都活跃且等频，完整重抽的 \(\Theta_m=q(q-1)\cdots(q-m+1)\)（只禁重复）。所以把 NF20 的高频费用删掉、或把 NF24 的联合总量当作每个子集的下端都缺少依据。又如 NF32 的抽象谱在 \(j^3\) 处给 \(1/j\)，余下给零，一阶矩为 \(j^2\) 但 resolvent 损失至多 \(1/j\)。这些都是代数对照，不满足原传递假设的全部内容。

### 6.2　逐组独立核查

* **JM5–8。** EA10 先给同一个墙标记、把误差预算分给全部候选，再选一次移动。非零标记下将余片比较底换为当前完整片条件边缘的相应投影，至多另付一次边缘误差。于是每个私币值下按**最终未读口**分支的同一完整片算法给出 \(Q_{j,A}\)，而 \(\sigma_j\) 取移动后 \(V,J=j\) 的次概率，不随算法改变。取消条件后才将原律移回。零标记只付一次。NG62 的坏集按 \(\sum_j \sigma_j\le\pi\) 扣一次，各好集谱压缩的平方迹至多 \(e^{-k}\)。散号前碰撞率的 \(2^{m_0-1}\) 已由 \(M\) 支付。在每个固定 \(T\) 先让有限分割误差小到乘 \(M\) 后仍可忽略。故 JM7 的上确界可放在选表后。若把候选菜单也留给选表后任意扩大，就缺少同一 \(\sigma_j\) 的保证。
* **JM9–10。** 始末耦合须在表固定前预定，且保持原边缘。方差 \(8m_0/K\) 经阈值 \(e^{-\kappa T}\) 的 Chebyshev 和 \(e^{\kappa T}\) 个试验的并集至多付 \(8m_0 e^{3\kappa T}/K\)。与 JM7 的 Markov 选表相容。JM10 的熵率下端使用 \(m_0(T\Lambda)^{1/4}=o(1)\)，不能只由有常数上端的错误率推出。给定 \(A\) 时先对初片号用有限字母的熵连续性，再用 \(H(I(U)\mid I(U'),A)\le H(I(U)\mid I(U'))\) 和 Fano。
* **JM11–16。** 用 \(B=E[Y\mid U]\) 时，NF4、5 中第一项的 \(Z\) 换 \(B\)。若保留 \(f=Z-Y\) 做测试，NF5 的左端与对应 \(\eta_B\) 差至多 \(\sqrt d\)，因为 \(E[C_i\mid U]=0,\ \|Z-B\|_2\le\sqrt d\)。故 NF11、14、16 对原 JM 流也成立，只把裸误差 \(\sqrt d\) 改为 \(2\sqrt d\)，NF3 按 JM11 的三角式替换。重抽积投影在同一 \(\mathcal E\) 上取，每个子集内至多有 \(k\) 个非零 \(P_SD_i\)。JM16 的 \(k/q\) 因子必须在组内保留交叉后再取 Cauchy，不能当作 \(1/q\)。
* **JM17–21。** 乘子 \((1-h)^k\) 给的 \(k(1-h)^{2k}\le1/(2h)\) 在 \(h=1\) 的非空子集可取零。自伴和正收缩给 \(E\|C-C'\|^2\le2\|C\|_2^2\le2M_*/T\)，第二步要用给 \(U\) 后散度分解的正交。单给 \(M\) 的上端不足以分别给 JM21 两项的下端。用 \(h=H T M_0/q\) 时须对大于一的值另作完整重抽。JM19 的正号对应 NF10 的负号。
* **JM22–26。** 高斯是给已在真实底生成的 \(X\) 加读数。新旧量共用同一场和噪声，在每端给本端片重新求后验。用固定真二矩选币合法，依实得本次力选币一般丢失自伴。JM25 要 \(0<h<1\) 和 \(C_0'>0\)，JM26 的实系数先形成同一乘子再取绝对值，不能把各次误差当成独立方差。以上未见改变结论的错号或量词问题。

### 6.3　三类物理反向与尺度

* **阿贝尔及自由场。** 紧致 \(U(1)\) 要保留绕数、平坦角和磁通扇区。其电面反射也可有 NF18 一类的正交叉，不能单靠符号排除库仑支。三色 Maxwell 的任一非零横振子取 \(\nu=2\operatorname{arsinh}(\omega/2)\)，作用为 \(\beta\sum_j[(x_{j+1}-x_j)^2+\omega^2x_j^2]/2\)。固定 \(x_0\) 后，余 \(N-1\) 个格点的 Dirichlet 逆矩阵两端元给 \(\beta\operatorname{Cov}(x_1,x_{N-1}\mid x_0)=\sinh\nu/\sinh(N\nu)\le1/N\)。代入一维差分方程，左右解分别正比于 \(\sinh(j\nu),\sinh((N-j)\nu)\)，即可核对。此值只含去回交叉，和 NS54 的两个自方差之和相差很大。三色取直和。自由纵向第一波在方盒 \(x=Y_{\rm box}\) 的物理能量乘 \(Y_{\rm box}\) 趋于 \(2\pi\)，先连续再固定 \(Y_{\rm box}\) 拉长 \(x\) 则趋零。简并的正弦、余弦方向都应保留。
* **共形通道。** Banks–Zaks 与热边界 \(\mathcal N=4\) 可有固定形状热自由能及开窗信号。其物质、边界、正热迹和外场条件积需重查。NF8 的乘子论证本身没有红外相选择能力。
* **固定临界短边及紫外。** 三维 Ising 解禁闭临界若在固定物理短边 \(Z_c=1/T_c\)，除以 \(u_m\) 后趋零。NF1 工作圆始终为固定正短边。NG29–57 的固定势链说明真一步热列误差小仍可有加速的边缘更新。裸格 \(O(1/\beta)\) 平方量还须乘 \(a_{\rm lat}^{-2}\) 才到物理单位。NF6 的指数均时、原片 \(sN\)、四维全场 \(cN^2\) 和真热长分属不同过程。没有从中验证低温费用、全场长滞后判别或有限纵长 32 的物理门槛。

## 7　复算说明

同目录执行 `python3 -IB check.py --lean`。从项目根也可执行 `python3 -IB math_tools/handoffs/2026-12-15/physical-flux205/check.py --lean`。使用 Python 3、NumPy、项目既有 Lean 4.32.0 和 Mathlib 缓存。固定种子 205193。[脚本](check.py)只读、不联网，不跑生产链。连续求积均是浮点反查，原场证明在正文。

| 范围 | 复算内容 |
|---|---|
| NF6–16、34 | 648 组有理乘子，省略补口时 308 组越过 NF14 的第一上端。另按 54 组有理菜单检验各档区间的单阶反向。 |
| NF2–12 | 24 组二口、三口周期角的隐符号耦合，每口 23 或 29 点 Fourier 微分。对条件与边缘分别解加权方程，实空间重抽与谱乘子比较，36 或 56 点 Hermite 积分求高斯后验。连续得分式的最大二范离散残差低于 \(9\cdot10^{-11}\)。 |
| NF18、26 | 13 个各含三个单位四元数的配置，9 个参数组合。分别由双臂和归一化列的子集乘积法则计算 1,521 项，三阶若只留最高累积量，1,345 项误差超过 \(10^{-8}\)。有限非积配置只验传递与切向恒等式。 |
| NF20–31 | 32 个条件积二符号底，直接解共同与各口 resolvent，检查 1,080 组角点求和及 352 组阈值不等式。再检验 440 个满足分散条件的有序三元组总量。 |
| NF18 的自由对照 | 25 个周期振子分别求整圆的条件协方差与去掉零片后的逆矩阵，核对两端元。 |

[Lean 文件](Audit.lean)逐条读回 49 条有限和与实数推导的公理清单，只允许 `propext`、`Classical.choice`、`Quot.sound`。未形式化条件积分、谱分解、真实热迹、几何限序及物理结论。原始输入均为首段与正文链接的项目稿，本支未增外部文献前提。
