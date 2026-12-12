# 第 52 轮 · 三片条件隙、整圆传递与单片谱

**本轮给出一个有限尺度充分条件。** 在原 Wilson 时间圆上每隔 \(k\) 步保留一张完整空间片。固定两张外片，内部三片按原桥条件更新，每片速率取一。若所有外端的三片热浴隙至少为 \(1-s>1-1/\sqrt2\)，则

* 全圆热浴隙至少为 \(1-\sqrt2s\)。固定空间、时间圆任意长时，完整物理转移的次谱比 \(r\) 满足 \(2r^k/(1+r^{2k})\le\sqrt2 s\)。加上第 51 轮的误差后可直接检验空间式 (5)。
* 对原周期的分离场词，先用对径两片作条件预测，再投到单片，能得到以原反射平方为常数的指数上界。全热迹大小和裸词的普通等时方差都不进入这个界。
* 要把后一个上界传给原相，仍须排除单片完全漏读的低能子空间。下文给出只用原圆正二次型的判据，以及全钉端桥很强、单片仍漏读整个信号的反例。上述三片阈值及谱的可见性均未在连续标度的四维 Wilson 族上证明。

本轮沿用第 51 轮 [空间式 (5)](../../2026-12-10/charge-window/SPATIAL.md) 和 [热圆式 (8)](../../2026-12-10/charge-window/CIRCLE.md) 的量词。三片指三张可变的全空间片。桥含四个粗步、五张片。下文的局部性只沿时间方向，未把横截面缩成小空间图。

## 1. 从三个投影到完整转移

令 \(T\) 是普通周期空间盒的单步正自伴 Wilson 转移，保留 Gauss 平均及所有电中心扇区。对任意周期上相邻所留切片间的步数 \(k_i\)，完整圆律的密度正比于 \(\prod_i T^{k_i}(x_i,x_{i+1})\)。有限格上这些连续核严格正。第 \(i\) 个条件期望为 \(P_i=E[\cdot\mid (X_j)_{j\ne i}]\)，记 \(h_i=I-P_i\)，\(H=\sum_i h_i\)。非邻的 \(h_i\) 交换。\(H\) 的核为常数，因为联合律等价于乘积 Haar 律。固定任意两个外端后，内部 \(m\) 片上的同一定义给出 \(H_m\)，其核仍为常数。以 \(\gamma_m\) 表示所有这类桥上 \(H_m\) 的共同隙下界。局部隙假设按冻结的其余各片积分，给出全圆上每段和 \(L\) 的算子不等式 \(L^2\ge\gamma_m L\)。

### 三个投影的局部计算

Hughes 的 [预印本第 7–9 定理](https://hexagonmath.org/pdf/2612.00535v2#page=3) 在相距至少二的投影交换、圆长至少五的有限矩阵情形得到临界值 \(1-1/\sqrt2\)。[12 月 11 日作者版](https://doi.org/10.5281/zenodo.25095391)及 [Lean 的全圆命题](https://github.com/mathdiscoveries/optimal-frustration-free-gap-thresholds/blob/9f57b000bebbcda8adb14eb543a3a650cd6d61ae/FrustrationFreeGaps/FourSiteOptimal.lean#L565-L604) 可对照。原稿给出的全圆系数为 \((9-3\sqrt{16s^2+1})/8\)。以下重新分配每个三项式中的对角项，并给出独立推导。对 \(0\le s<1/\sqrt2\) 得到的系数 \(1-\sqrt2s\) 更大，比较时平方后只需 \(8(1-\sqrt2s)^2>0\)。计算适用于任意 Hilbert 空间上的正交投影。外部 Lean 核验不覆盖本轮改动。

取相邻三项，记 \(R=h_1+h_3,\ P=I-h_2\)，\(E_j\) 为 \(R\) 在 \(j=0,1,2\) 的谱投影。假设 \(L=R+h_2\) 满足 \(L^2\ge(1-s)L\)。在 \(\ker L\) 的正交补上有 \(R+sI\ge P\)。先设 \(s>0\)，合同后取范数，得到 \(P(R+sI)^{-1}P\le P\)。对 \(v\perp\ker L\) 写 \(z=Pv,\ y_j=\|E_j z\|^2\)，则
\[
 y_0\le c_1y_1+c_2y_2,\qquad
 c_j=\frac{s(s+j-1)}{(1-s)(s+j)}.                                  \tag{1}
\]
这一步保留了两端同时变化的 \(E_2\) 分量。

设 \(b=s/\sqrt2\)，\(u=(1+b-b^2)/(1+b)\)，\(\{A,B\}=AB+BA\)。有
\[
 M=\tfrac b2 R+b h_2+\tfrac12\{R,h_2\}+2h_1h_3\ \ge 0.            \tag{2}
\]
确实，令 \(d_j=b+bj/2+j^2\)，在二次型中加入零项 \(u(\|z\|^2-\operatorname{Re}\langle v,z\rangle)\)，即得
\[
 \langle v,Mv\rangle
 =\sum_{j=0}^2 d_j\left\|E_jv-\frac{b+j+u}{2d_j}E_jz\right\|^2
   +\sum_j r_j y_j,\qquad r_j=u-\frac{(b+j+u)^2}{4d_j}.
\]
这里 \(r_0=-(1-2b^2)^2/[4b(1+b)^2]\)，\(r_1+c_1r_0=0\)，以及
\[
 8(1+b)^2(2+b)(2+s)(r_2+c_2r_0)
 =14-4\sqrt2+(16+5\sqrt2)b+(16\sqrt2-8)b^2>0 .
\]
代入 (1) 即可。共同核被每项消去，\(s=0\) 时令 \(s\downarrow0\)。

粗圆长度至少五时，对所有三连项求和。每个相邻反对易子出现两次、每次系数 \(1/2\)，每个相距二的无序对恰出现一次，更远的乘积由交换性非负。因此
\[
 H^2\ge (1-\sqrt2s)H,\qquad \gamma_{\rm circ}\ge 1-\sqrt2s.       \tag{3}
\]
四片圆中相对的两片会被计两次，不能这样使用 (2)。

### 与旧三段桥和更长桥的关系

[原三段桥](../../../../scalar/bridge_recursion.md) 的 \(\rho\) 是给定两个外端后两个内片的最坏最大相关。其两片热浴隙为 \(1-\rho\)。若 \(\rho<1/2\)，则 \(\gamma_3\ge1-\sqrt2\rho\)，所以 (3) 保留旧阈值和 \(1-2\rho\) 的全圆界。可直接证明。对相邻两个投影 \(A,B\) 由两投影分解，在 \(\mathrm{ran}\,A,\mathrm{ran}\,B\) 去掉公共像后，两像夹角余弦不超过 \(\rho\)。这是 \(A+B\) 的非平凡二阶块本征值为 \(1\pm\cos\alpha\) 的结果，连续谱用谱分解同样成立。公共像对交叉项贡献非负。因此
\(\operatorname{Re}\langle Av,Bv\rangle\ge-\rho\|Av\|\|Bv\|\)。
三项相加只需三点路径邻接矩阵的最大本征值 \(\sqrt2\)。也可按 [Leake–Li 定理 3](https://arxiv.org/html/2611.05228v1#S1.SS2) 的高斯比较来读。反向蕴含失败，见下表。

对任意 \(m\ge2\) 和圆长至少 \(2m+1\)，[Gosset–Mozgunov 定理 3](https://arxiv.org/pdf/1512.00088v1#page=5) 的加权办法给出另一条可检条件
\[
 \gamma_{\rm circ}\ge
 \frac{5(m+1)(m+2)}{6(m-1)(m+3)}
 \left(\gamma_m-\frac{6}{(m+1)(m+2)}\right).                    \tag{4}
\]
此处给出适合连续片和不等步长的证明。令 \(w_j=j(m+1-j),1\le j\le m\)，窗外为零，\(S=\sum w_j\)，\(C_d=\sum_jw_jw_{j+d}\)。令 \(L_i=\sum_{j=1}^m h_{i+j}, U_i=\sum_jw_jh_{i+j}\)，\(Q_i\) 投到 \((\ker L_i)^\perp\)。由 \(Q_i U_i=U_i\)、\(\sum_i Q_i\le mH/\gamma_m\)，对全部窗口同时用 Cauchy–Schwarz，
\[
 \sum_i\|U_i v\|^2\ge \frac{\gamma_m S^2}{m}\langle v,Hv\rangle .
\]
正对称单峰窗可写成居中区间示性函数的非负和，因此 \(C_d\) 对 \(d\ge0\) 不增。展开左侧，邻项系数准确为 \(C_1\)，非邻项交换非负，得到上界 \(C_1\|Hv\|^2+(C_0-C_1)\langle v,Hv\rangle\)。代入 \(C_0-C_1=S=m(m+1)(m+2)/6,\ C_1=(m-1)(m+3)S/5\) 即得 (4)。在 \(m=3\) 时应优先使用 (3)。

### 固定空间的物理谱及式 (5)

取等步长 \(k\)。如果每个足够长的圆有共同的热浴隙 \(\gamma>0\)，则
\[
 \gamma\le \frac{(1-q)^2}{1+q^2},\qquad q=r^k,\qquad
 r=\lambda_1(T)/\lambda_0(T).                                    \tag{5}
\]
这里的 \(T\) 是未截断的物理转移。令 \(\Omega\) 为归一顶本征函数，\(f=\psi_1/\Omega\) 为次本征函数除以真空。正连续核及紧性确保固定格上 \(f\) 有界。长圆极限的平稳链中 \(f\) 中心化、方差一，\(j\) 步协方差为 \(q^{|j|}\)。先固定 \(D\)，用 \(\sum_{i=1}^D f(X_i)\) 作全圆试函数。每一片的条件方差可用预测器 \(q(f(X_{i-1})+f(X_{i+1}))/(1+q^2)\) 的均方误差上界。先让圆长趋无穷，条件均方误差每片至多 \((1-q^2)/(1+q^2)\)。再让 \(D\) 趋无穷，左端每片方差趋于 \((1+q)/(1-q)\)，得到 (5)。这里先取无限时间只为估计固定空间的谱，不用于认定原来的周期极限相。

取 \(\eta=\operatorname{arcosh}(1/(1-\gamma))\)，则 \(r\le e^{-\eta/k}\)。记第 51 轮的一步总荷误差为 \(\Delta\)，有理正级数的谱比误差为 \(\epsilon_{\rm rat}\)，可用 \(1-(wk)^b\) 的旧记号求值，其中字母只在该旧式中指代[逐因子参数](../../2026-12-10/charge-window/COST.md)。若
\[
 e^{-\eta/k}+\Delta+\epsilon_{\rm rat}<1-3/(8N),
\]
则有理型的次谱比严格低于第 51 轮阈值，按其变分论证存在满足原空间式 (5) 的有理试词及 \(a_*\)。这是存在性充分条件，没有列出指数维试词。\(k\) 可与欲验的步长 \(N\) 不同。原 Gauss 态和中心扇区在试函数中均未删去。

## 2. 热圆上的局域传播

本节保持真实有限时间圆。令 \(2M\ge6\) 为所留的片数，\(P_{\rm e},P_{\rm o}\) 分别为条件到偶片、奇片集合的正交投影。每一个都由同时更新相反颜色得到。记 \(\mathcal E(f)=\sum_i\|h_i f\|^2\)。在三片假设下，两色最大相关满足
\[
 \|P_{\rm o}P_{\rm e}\|_{\mathbf1^\perp}\le \rho_*,
 \qquad \rho_*^2=\max\left(2s^2,\frac{s(1+2s)}{2(2+s)}\right)<1.      \tag{6}
\]
当 \((\sqrt{13}-3)/4\le s<1/\sqrt2\) 时，\(\rho_*=\sqrt2s\)，和 (3)–(5) 的传播指数完全一致。

**证明。** 设 \(f\) 只读偶片，\(g=P_{\rm o}f\)。对奇片 \(i\)，固定其余奇片。在条件律下，把除 \(i-1,i+1\) 两端外的偶片积分，得函数 \(v\)。这些被积分的偶片各自只依赖已固定的奇片。故 \(v\) 只读两端，且可在三片条件律下减去均值。按 (1) 有 \(Pv=v\)，\(E_0v\) 是 \(g\) 减去同一条件均值。写 \(Y=y_1+y_2,\ p=y_2/Y\)。当 \(Y=0\) 时 \(h_i g=0\)。否则，将 \(E_0v\) 在 \(\mathrm{ran}\,P\) 中向 \(v\) 投影可得
\[
 \|h_i g\|^2\le y_0-\frac{y_0^2}{y_0+Y}
 \le Y\,\frac{c_1+(c_2-c_1)p}{1+c_1+(c_2-c_1)p}
 \le s^2y_1+\left(s^2+\frac{s(1-s^2)}{2+s}\right)y_2 .
\]
范数先取本条件律，最后一步用 \(p=0\) 处的凹函数切线。

给定所有奇片，偶片独立。将 \(f\) 按偶片变量作正交的乘积分解，记活跃子集 \(S\) 的分量为 \(f_S\)。上式的 \(y_1\) 平均后恰为 \(S=\{i-1\},\{i+1\}\) 的两个平方范数之和，\(y_2\) 对应 \(S=\{i-1,i+1\}\)。这是因为先积分了其余偶片，再在两端分别取常数或其正交补。求和时每个单点出现两次，每对至多一次，而 \(\mathcal E(f)=\sum_S |S|\|f_S\|^2\)。因而 \(\mathcal E(g)\le\rho_*^2\mathcal E(f)\)，其中第二个可用系数正是 \(\tfrac12(s^2+s(1-s^2)/(2+s))\)。两色交换同理。在偶片中心化子空间上 \(A=P_{\rm e}P_{\rm o}P_{\rm e}\) 正自伴，\(\mathcal E(A^nf)\le\rho_*^{4n}\mathcal E(f)\)。由 (3) 及 \(\mathcal E(f)\le2M\|f\|^2\) 取 \(n\) 次根，得 \(\|A\|\le\rho_*^2\)，即 (6)。此处的 \(2M\) 随取根消失。

若只有 (4) 的全圆下界 \(\gamma>0\)，也可取 \(\rho_*^2=2/(2+\gamma)\)。确实 \(h_i g=h_i(f_\varnothing)\) 的范数不超过前述两端非空分量之和的范数，因 \(h_i v=0\)。于是 \(\gamma\|g\|^2\le\mathcal E(g)\le2\sum_{S\ne\varnothing}\|f_S\|^2=2(\|f\|^2-\|g\|^2)\)，这里 \(f\) 已中心化。

### 用原反射平方控制单片预测

设 \(Y\) 是去均值的缓冲词，例如固定正物理时差的 \(F-\tau_hF\)。模板落在从第 0 到第 \(M\) 片的严格内部，与两端有正物理余量。所留时刻相差半周的两片在细格上也必须恰好对径。令 \(Y_j\) 是按第 \(j\) 片的细格时刻平移后的同一模板，\(0\le j<M\)，并记
\[
 J_j=E[Y_j\mid X_0,X_M],\qquad B_j=E[Y_j\mid X_0],\qquad
 G_j=E[Y_j\mid X_j,X_{M+j}].
\]
关于两张对径片的反射使两个半圆在给定这两片后条件独立且分布互为反射，因此
\[
 \|G_j\|^2=\|J_0\|^2=E[(\Theta Y)Y],\qquad B_j=E[G_j\mid X_0].      \tag{7}
\]
后一恒等式使用 \(X_0\) 在移后半圆外。\(J_j\) 参与原近墙的反射配对时需 \(Y_j\) 仍处于原正半圆内。式 (7) 没有把两片条件预测等同于单片预测。

取 \(d=\min(j,M-j)\)，\(m_0=\lfloor d/2\rfloor\)。对任意单片函数 \(f(X_0)\)，有
\(\langle f,A^nG_j\rangle=\langle f,G_j\rangle\) 当 \(2n\le d\)。因为左端第一个 \(P_{\rm e}\) 可去掉，每余一层只扩大读片集合一格。施加某层之前若支持仍不含 0，该层实际碰到的更新都不改变 \(f\)，利用自伴性可从配对中去掉这层。逐次用该事实，最后一层允许恰好碰到距离边界。于是可将 \(A^n\) 换为任何 \(m_0\) 次以内、在 1 取值 1 的多项式。用第一类 Chebyshev 多项式 \(T_{m_0}(2x/\rho_*^2-1)/T_{m_0}(2/\rho_*^2-1)\) 及 (6)，对单位 \(f\) 取上确界即得
\[
 \boxed{\quad\|B_j\|\le
 \operatorname{sech}\!\left(2m_0\,\operatorname{arcosh}(1/\rho_*)\right)
 \sqrt{E[(\Theta Y)Y]} .\quad}                                  \tag{8}
\]
\(\rho_*=0\) 可用右极限。投影与多项式的原方法见 [Anshu、Arad、Vidick](https://arxiv.org/pdf/1602.01210v3#page=3) 和[原四维热浴论证](../../../../scalar/replica_block_transfer.md)。这里仅对 \(G_j\) 使用普通 \(L^2\) 一致上界。未假设原始 \(Y\) 的等时方差收敛。

## 3. 只检验单片漏掉了什么

在实际周期族上先固定物理周期作格距极限，再按指定子列扩盒。可在每个半周取相同的分割并复制到另一半，粗间距趋于同一物理长度 \(\ell>0\)。例如物理周期为 \(R\) 时取 \(M\) 为 \(R/(2\ell)\) 的最近正整数，每半周用向上或向下取整的步数均分。所有出现的非等步长桥均须有共同的局部隙界。先固定任意整数 \(j\)，使其对应物理时距在两个极限后为 \(j\ell\)。要求原构造的实际局域词和其反射、时间平移都按这一分割收敛到同一张分离矩表。

令 \(\psi\) 是 \(Y\) 在混合极限的 OS 向量，\(\mathcal H\) 为其物理能量算子，\(D=e^{-\ell\mathcal H}\)。设 \(\psi_j=D^j\psi\)，\(H_{ij}=\langle\psi_i,\psi_j\rangle=\lim\langle J_i,J_j\rangle\)。\(H\) 在本节表示 Gram 矩阵。沿共同的对角子列可令 \(K_{ij}=\lim\langle B_i,B_j\rangle\) 对所有固定 \(i,j\) 存在，因为 \(0\le K\le H\) 在每个有限表成立。于是从 \(\mathcal C=\overline{\mathrm{span}}\{\psi_j:j\ge0\}\) 到一个 Hilbert 空间有收缩 \(B\)，使 \(K_{ij}=\langle B\psi_i,B\psi_j\rangle\)。无需预设不同格距的墙 Hilbert 空间已有共同嵌入。

设 \(g=\ell^{-1}\operatorname{arcosh}(1/\rho_*)\)。由 (8)，\(\|BD^j\psi\|\le C_\psi e^{-g j\ell}\)。于是
\[
                 B\,\mathbf1_{(0,g)}(\mathcal H)|_{\mathcal C}=0.    \tag{9}
\]
证明要允许有符号谱测度。对任意实或复的墙向量 \(w\)，令 \(\sigma(dx)=\langle w,B\,\mathbf1_{dx}(D)\psi\rangle\)，支撑在 \([0,1]\)。其矩为 \(O_w(e^{-g j\ell})\)，故 Cauchy 变换在无穷远的 Laurent 级数解析延拓到 \(|z|>e^{-g\ell}\)。上下半平面由唯一性与此延拓一致，跨实轴的跳跃在该段为零，按 Cauchy 变换反演，\(\sigma\) 在 \((e^{-g\ell},1]\) 上为零。等价地可将上下边值差与紧支撑光滑函数配对，使用 Poisson 逼近恒等。对全部 \(w\) 和 \(D\) 的多项式即得 (9)。

### 单个模板的闭包判据

定义 \(\mathcal Bv=(2^{-(j+1)/2}BD^jv)_{j\ge0}\)，其核在 \(\mathcal C\) 内对自伴 \(D\) 不变，因而约化。只要
\[
 \psi\in\overline{\mathrm{ran}\,\mathcal B^*}
 \quad\Longleftrightarrow\quad
 \|\Pi_{\ker\mathcal B}\psi\|^2=0,                                 \tag{10}
\]
则 (9) 就消去该模板的整个低正能窗。允许单片有核、允许奇异值趋零。这里要求单片连同所有平移不完全漏掉循环空间中的某个谱分量。如果只关心已指定的目标带，亦可把 (10) 左边的 \(\psi\) 换成它在该带的投影。

更具体地，令 \(K^+_{il}=\sum_{j\ge0}2^{-(j+1)}K_{i+j,l+j}\)，用下标 \(n\) 表示保留 \(0,\ldots,n\)，\(h_n=(H_{i0})_{i=0}^n\)。则
\[
 \boxed{\ \|\Pi_{\ker\mathcal B}\psi\|^2=
  \lim_{R'\uparrow\infty}\ \sup_n h_n^*(H_n+R'K_n^+)^\dagger h_n .\ } \tag{11}
\]
确实右边的有限式为 \(\sup_v (2\operatorname{Re}\langle\psi,v\rangle-\|v\|^2-R'\|\mathcal Bv\|^2)\)，其中 \(v\) 遍历前 \(n+1\) 个向量的张成。取遍后得到 \(\langle\psi,(I+R'\mathcal B^*\mathcal B)^{-1}\psi\rangle\)，再由谱定理即得。\(K^+\) 只取 \(j<J\) 的尾差按二次型介于零与 \(2^{-J}H\) 之间。有限 \(n\) 时可用任意原单片字典的投影 Gram 从下夹 \(K\)，从上夹同一有限惩罚式。跨格距时先提取固定各项的极限。仅先增大 \(R'\) 再增加 \(n\) 会漏掉闭包的核。也可不作逆矩阵，直接证对任意 \(\varepsilon>0\) 存在同一有限 \(R'\) 使
\[
 |\langle\psi,v\rangle|^2
 \le\varepsilon\big(\|v\|^2+R'\|\mathcal Bv\|^2\big)
\]
对全部有限平移组合成立。

另一个充分测试是存在无界的 \(j\) 列满足 \(K_{jj}\ge e^{-o(j)}H_{jj}\)。用 (8) 与正能谱下界即可排除 \(0<E<g\)，这一路不用求闭包。两条测试都无需强迫 \(K_{jj}/H_{jj}\to1\)。对逐相稠密局域词的时间差使用同一 \(g\)，时间差乘子在正能上不为零。经正谱和[相支撑的连续性检验](../../../../scalar/phase_support.md)才能传到指定相。若缺少这些相输入，只得到混合表及共同满测相上的结论。

## 4. 等号及反例

### 两个二态转移

以下 \(T\) 为对称正定且逐元严格正的二态核。\(m\) 个内片有 \(2^m\) 个构形，权为沿路径的 \(m+1\) 个核元素之积。取一片速率一，固定其余后，两个可能值 \(a,b\) 之间的 Dirichlet 权为 \(w_a w_b/(w_a+w_b)\)。

|转移|两内片的钉端相关|三内片隙|用途|
|---|---|---|---|
|\(\left(\begin{smallmatrix}2&1\\1&5\end{smallmatrix}\right)\)|外端 \(00\) 为 \(18/35>1/2\)|四对外端都严格大于 \(11/30\)|旧两片条件失败。取 \(s=19/30\)，(3)–(5) 给一步次谱比严格小于 \(5/8\)|
|\(\left(\begin{smallmatrix}17&1\\1&17\end{smallmatrix}\right)\)|每对外端皆为 \(c=72/145\)|\(1-\sqrt2c<3/10\)|通过临界值，未过 (4) 的三片门槛。全圆隙与 (6) 的最大相关分别恰为 \(1-2c,2c\)|

第一行用去常数后的七阶有理正定检验。第二行令自旋取 \(\pm1\)，直接算得单点条件均值为 \(c(\sigma_{i-1}+\sigma_{i+1})\)。三片的中心化线性自旋组合取权 \((1,\sqrt2,1)\) 给等号，圆上取全一权给隙的等号，两色自旋和给 (6) 的等号。程序还以 \((2,3,2)\) 给出严格低于 \(3/10\) 的有理见证。两例的六片圆用 \(8\times8\) 的两色联合权逐项检验能量及方差不等式。二十片圆用同一核插入时间差，逐次检验 (7)–(8) 以及单片范数严格小于双片范数。

### 单片完全漏读的热跃迁

在[已有反例](../../../../scalar/bridge_phase_transfer.md)的三态积族上可以直接算 (9) 的盲区。每个单元的正交能量基为 \(u_0=(1,1,1)/\sqrt3,\ u_1=(1,-1,0)/\sqrt2,\ u_2=(1,1,-2)/\sqrt6\)，能量为 \(0,1,1+\delta\)，\(0<\delta\le1\)。转移 \(T_t\) 是这三个能量的半群。取粗步长 5，则 \(|3T_5(x,y)-1|\le2e^{-5}\)。任意钉端桥的中间核相对常数在 \(1\pm2e^{-5}\) 之间，把联合律和两边缘之积相除得最大相关 \(\le8e^{-5}/(1-2e^{-5})^2<1/8\)。独立积时最大相关取单元的最大值，故三片条件也统一满足。

取 \(K\) 个信号及 \(K\) 个辅助单元。写 \(A=u_1u_2^*+u_2u_1^*\)，辅助量 \(X\) 为投到 \(u_1\) 上的计数，信号插入为 \(K^{-1/2}\sum A_i\)，再乘辅助插入 \(a(X)=\sqrt{(K+1)/(1+X)}\)。插入可用两相邻细格片间、两边各夹半步核再除裸核的实函数实现，归一不依赖物理周期 \(P\)。令 \(p=e^{-P}/Z,\ Z=\operatorname{Tr}T_P\)。热迹中 \(X\sim{\rm Bin}(K,p)\)，\(E a^2=[1-(1-p)^{K+1}]/p\)。按相同单元配对，时距 \(t\) 的完整热两点为
\[
 [1-(1-p)^{K+1}]\big(e^{-t\delta}+e^{-(P-t)\delta}\big).
\]
固定 \(P\) 先令 \(K\to\infty\)，再令 \(P\to\infty\)，正时缓冲 \(t\) 和时间差 \(h>0\) 给严格正的反射平方 \(e^{-2t\delta}(1-e^{-h\delta})^2\)。

另一方面，只给定第 0 片，单个信号的预测为
\[
 b_t(x)=\frac{(T_t A T_{P-t})(x,x)}{T_P(x,x)}
       =\frac{e^{-P}u_1(x)u_2(x)}{T_P(x,x)}
          \big(e^{-t\delta}+e^{-(P-t)\delta}\big).
\]
它中心化且 \(T_P(x,x)\ge1/3\)，故 \(\|b_t\|^2=O(p^2)\)。信号和除以 \(\sqrt K\) 后的二矩不增。辅助因子与能量对角，给定辅助单片后的值是以非负能量对角权作的平均，Jensen 使其二矩不超过 \(E a^2\le1/p\)。两者独立，故整个单片预测二矩 \(O(p)\)，作时间差仍然趋零。取独立的 \(\delta=2^{-j}\) 组并按原例加权，可使漏掉的正能趋零。该反例含增长的内部自由度，未给出四维 Wilson 反例。复算另取 \(T\) 的三个本征值 \(1,1/16,1/32\)，直接用有理数核验信号插入和二项补偿。

在有限 Gram 反例中取 \(D=\operatorname{diag}(1/4,1/2,3/4)\)，\(\psi=(1,1,1)\)。若单片泛函是 \((1,1,0)/2\)，(11) 的漏读质量为一。换成 \((1,1,1)/2\)，单次读数仍只有秩一，但全部平移已能区分三点，漏读为零。两把泛函的范数均不超过 \(\sqrt3/2\)，复算同时检查相应的 Gram 收缩。由 Vandermonde 可逆，前三个平移已足以测试核。只用零次多项式时两者都给零，第一种情形会漏报。

### 原周期磁权的 Fourier 符号

12 月 11 日的[有限转移原稿](https://github.com/cosmosgeek0/Yang-Mills/blob/5b327b8161b9b5776168e3705da874518bb8b85a/yang-mills-finite-transfer.tex#L294-L334)对一只孤立空间立方体表明，三条基本表示弦的重数块上两个正投影对应的电交叉元为 \(-\alpha^6 q^2(\alpha^2-r^2)/9\)，其中 \(\alpha,q,r=I_{2,3,4}(\beta_t)/I_1(\beta_t)\)。原稿对 \(\beta_t=4,\ \beta_s=10^{-5}\) 另用小磁扰动维持负号。该上端没有涵盖各向同性极限。

在本项目的 \(L^3\) 普通周期空间片上，直接测试式 (5) 的磁权因子 \(W\)。选一棵没有跨周期缝的树，将树边置一，弦构形按逐弦群乘法组成 \(SU(2)^d\)。\(X_0\) 全一，\(X_1\) 仅把第一方向的整张跨缝边置四元数 \(\mathbf i\)，\(X_2\) 仅把第二方向的整张跨缝边置 \(\mathbf j\)。三者各自平坦，而 \(X_1^{-1}X_2\) 在两缝交线的 \(L\) 张 \(12\) 面上给 \(-I\)，其余为 \(I\)。故
\[
 [W(X_a^{-1}X_b)/W(1)]_{a,b=0}^2=
 \begin{pmatrix}1&1&1\\1&1&t\\1&t&1\end{pmatrix},
 \quad \det=-(1-t)^2,\qquad t=e^{-2\beta L}<1 .
\]
逐面采用第 51 轮的 \(p_m(\beta(1+p))\) 时，\(t=p_m(2\beta)^{-L}<1\) 对每个 \(m\ge1\) 也成立。因此磁权在该树的逐弦群上不可能所有 Fourier 系数矩阵都半正定。否则 Peter–Weyl 正系数展开会使上述三点核半正定。对原指数权可先乘各表示的正热核乘子作平滑，再由一致收敛回到 \(W\)。对多项式权是有限展开。由于 \(W\) 同时共轭不变，系数在相应的重数代数中。这里排除的是磁权全体 Fourier 块的符号假设，没有证明某个负块留在总荷窗内，也没有否定空间二次型 \(H\) 或转移的算子正性。

## 5. 公开来源与本轮复算

2026 年 12 月 12 日 UTC 查阅。已在项目根运行 `python3 -B math_tools/tool.py feeds`。11 源均在 48 小时内。记录中的成功时间为 12 月 10 日 16:27:55–56（五个公司项目、SDPB、INSPIRE），12 月 11 日 22:10:34（核验组）、22:14:34（Gaugefields.jl）、22:15:34（两个 arXiv 源）。缓存跨公告合并候选。下列更新另用公开仓提交与原始公告核对，没有把缓存日期当作提交日期。

**官方成果。** 和[第 50 轮版本记录](../../2026-12-10/survey50/README.md)相比，[OpenAI 数学 231fff3d](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/history.md#L5-L18)、[Anthropic formal-math 6bb031d7](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/README.md#L1-L20)、[费马 6e837e75](https://github.com/anthropics/fermats-last-theorem/tree/6e837e75355538c7f80bab5b956861e86c4eacc2)、[DeepMind Superhuman cec5818b](https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/cohen_lenstra/README.md#L14-L34)、[AlphaProof Nexus 0647711a](https://github.com/google-deepmind/alphaproof-nexus-results/tree/0647711a71183c1ea492ad60860776617ce1ea88) 头提交未变。沿用原署名，四维球面稿出自 OpenAI 内部模型，Hilbert 空间算子反例由 Claude 内部研究模型发现、撰写和形式化并经研究人员核读，类群工作由 Cogentic 在 Carlo Pagano 指导下完成。所查 [OpenAI](https://openai.com/research/index/)、[Anthropic](https://www.anthropic.com/research)、[DeepMind](https://deepmind.google/blog/) 新近官方条目未给本题的连续谱下界。12 月 11 日 [formal-conjectures 的新提交](https://github.com/google-deepmind/formal-conjectures/blob/9c07ad104a66d835e6318480010d5c17f940adec/FormalConjectures/ErdosProblems/50.lean#L68-L82) 只给已知的几乎处处奇异性添加外部形式化链接，更强的逐点问题仍列为开放。此处按相同方式把局部已证代数、全族待证阈值、指定相识别分开，且在 (11) 故意试验交换极限。

[纯 YM 核验索引 319ecd52](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/README.md)、[提交表 923ac56b](https://github.com/yang-mills-group/submissions/tree/923ac56b962c3981c9068f0b47ef47eb6ae3e9d7)、[十月源码 3456e5e7](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 和[十一月源码 c1bb5a55](https://github.com/yang-mills-group/OpenAI-YM-20261104/tree/c1bb5a5566b2bad9d593980d470439f815895317) 的默认分支提交亦未变化。存在性评估没有验收质量隙。独立实现 [Gaugefields.jl](https://github.com/akio-tomiya/Gaugefields.jl/tree/556d63fde9e7cdd75d015dcb3a5f92117a6a5d6a) 未变，[SDPB](https://github.com/davidsd/sdpb/blob/c01a127e864cc65677761176d15722aaab4ca663/Changelog.md#L76) 比缓存 ce8bf66c 多三个提交，变更涉及 C++ 命名空间。本轮没有调用该求解器。

**独立原稿。** 按 GitHub 仓库名或描述查 `pushed:2026-12-10..2026-12-12`，检索词 `"Yang-Mills"`、`"Wilson" "lattice gauge"`、`"mass gap"` 分别返回 39、2、19 个仓，按仓全名去重共 46 个，含无关天体物理结果和派生仓。另定向查有限尺度原文。入选项除前述四点阈值和立方体负例外，有以下边界。

* [12 月 10 日一边加权曲率](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/c7a73ac5165725af37194a6f0df540f59b8e2c14/Wilson-Temporal-Pair-State-Weighted-2026-12-10.md#L5-L31)依赖[原二次压力假设](https://github.com/TORNADOG69/yang-mills-wilson-audit/blob/c7a73ac5165725af37194a6f0df540f59b8e2c14/Wilson-Quadratic-Pressure.md)。平稳时间真空、物理谱截止固定、\(L=4\cdot2^k\ge1+\log\beta,\ a\beta^2\) 有界。两时间面亏量之和 \(G\) 满足 \(0\le G\le B\)，六面总亏量 \(B\) 的态二矩可控即给倾斜条件二矩。普通条件律用 Gamma 比较。六条路径对齐时 \(\lim\mathrm{Var}(G)=(3/2)/9=1/6\)。这比任意正权的充分条件更针对低能态，未估算真空扣除的有符号插入。
* [12 月 11 日强耦合 Lean 命题](https://github.com/javadnoorb/yang-mills-lean/blob/5c4d08be752741289f680ae771cc052454559ed3/Lattice/LatticeSpectralGap.lean#L18-L25) 限定 \(0\le\beta\le\beta_0,\ c\beta_0<1\)，可作强耦合端的次谱比核对。[二维 dyadic RG 原稿](https://github.com/lluiseriksson/ym2d-dyadic-rg-lsi/blob/166fa6fe30c765249ffeb2fe8918f91ae035e99f/paper/ym2d_dyadic_rg_lsi.tex#L270-L300) 的矩形合并使用二维共享内边积分，换成四维时同一边属于六张面。[三维状态稿](https://github.com/altair-veyr/su2-3d-lattice-gap/blob/ca9b545bc574448e53d9cc6207b8933678f5ede1/nucleus-state/README.md#L108-L118) 保留统一热迹与联合小量问题。以上均未给 (8) 后的单片可见性。
* 直接查询 [INSPIRE](https://inspirehep.net/literature/3237355) 的项目原检索式，前 12 条编号与缓存一致。[math-ph](https://arxiv.org/list/math-ph/recent?show=2000)、[hep-lat](https://arxiv.org/list/hep-lat/recent?show=2000) 的 12 月 10 日公告共 28 和 4 行，已由第 50 轮筛过。11 日追加 39 和 12 行，交叉重复 2612.16341，合计新增 50 个题名，未逐篇全文核验。11 日两表按网页顺序取裸编号、换行隔开、无尾换行，SHA-256 分别为 `0912a9a3837354494b721380d8a2d81bf761b570b5f00e6ecc02720790da611e` 和 `071ef691167efa404529e3a36c655b01dce68295a9c6d67b71e3aaf9a09e3954`。
* [2612.17064v1](https://arxiv.org/pdf/2612.17064v1) 和 [2612.17294v1](https://arxiv.org/pdf/2612.17294v1) 要求量子码的纠错、局域激发或稳定子条件。四维环面码与本题的连续群 Wilson 转移几何不同。[2612.16889v1](https://arxiv.org/html/2612.16889v1) 为 \(2+1\) 维紧 \(U(1)\)，[2612.15713v1](https://arxiv.org/pdf/2612.15713v1) 有动力学物质且空间维数为二，[2612.14776v1](https://arxiv.org/pdf/2612.14776v1) 的转移来自稀疏随机矩阵。未将其数值或稳定性结论移入本题。

**复算入口。** 从项目根运行

~~~sh
python3 -B math_tools/handoffs/2026-12-12/sources52/check.py
~~~

需要 Python 3 和 SymPy，离线，不写文件。程序核验局部平方系数、2 至 20 片窗和、全部二态钉端、六片圆、二十片圆的反射与投影、热跃迁和闭包的有理数反例，以及 \(4^3,6^3\) 上三构形逐面乘积。外部 Lean 库的形式化状态按作者说明记录，本轮未重编。程序没有检验物理尺度三维空间盒的全桥隙或实际场词的 (10)。
