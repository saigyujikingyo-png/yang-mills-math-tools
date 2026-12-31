# 第 240 轮　真圆距离的首阶常数与单轴公共号的上下界

沿 [POS19–20](../physical-positive239/README.md) 和 [DEN18、DEN41](../physical-positive239/Dense.md) 的片方向与重叠约定。第一节适用原普通时间传递。第二至六节给出单轴对照，空间平移用真位置的循环置换，既可删任一列，也可在每张片漏去不同位置。核依赖整片及盒长，没有四维 Wilson 局域性、换轴正性或各轴共用的压强表。

**结论。** 真相邻平方距离的上端从 \(4\bar a\Delta\) 降至 \((2\bar a+o_*(1))\Delta\)，还可扣一个显式非负项。固定列数 \(q\) 和重叠 \(\eta\) 后，单凭单轴正性和该二阶矩，不能把公共号下界的 \(\tfrac12\log n\) 提成更大的固定系数。即便典型距离为 \(o_P(n^{-1/2})\)，也可能只多出 \(\tfrac12\log\log n+O_{q,\eta}(1)\)。

为列出精度，取整数 \(T\ge4\)，等距真片数 \(n\ge2\)，列数 \(q\ge2\)，\(D=n-1\)，\(0<\eta<1\)。令 \(R_\eta\) 为给定余片后允许用公共号混合、号内各列独立，整表与真律重叠至少 \(\eta\) 的最少号数。取
\[
  \ell_0(n)=1,\qquad \ell_1(n)=\log(e+n),\quad
  a=T^{-4},\qquad S_i=\sqrt{n\ell_i(n)/a},\quad
  M=2^T,\qquad F_i=\log M+\log S_i .
\]
下面两类角过程分别用 \(i=0,1\)。在离散部分取一个长为 \(T\) 的块，\(T\) 充分大时
\[
 \boxed{\quad F_i-C_\eta\ \le\
      \frac{\log R_\eta}{D(q-1)}
  \ \le\ F_i+C_\eta+C\log q.\quad}                                  \tag{RHO1}
\]
常数与横格、口宽、位置、\(n,T,q\) 无关。对任意固定 \(0<h\le1\)，有
\[
 F_i=\log Y_h+\tfrac12\log n+\tfrac12\log\ell_i(n)+O_h(1),
 \qquad Y_h=(Z_4^{1+h/4}/Z_{4+h})^{4/h}.                         \tag{RHO2}
\]
也可把 \(\log Y_h\) 换成热谱 Shannon 熵。固定 \(q,\eta,h\)，即便 \(\log n\asymp T\)，扣除热项后仍可确定 \(\log n\) 的系数。若 \(q\) 随 \(n\) 增长，需有 \(\log q=o(\log n)\) 才能从 RHO1 保证上界余量不改变主系数。若与 DEN41 的 \(\tfrac12\log(n/T)\) 比较，RHO2 还多出 \(\tfrac12\log T\) 和 \(\tfrac12\log\ell_i(n)\)。离散部分改取 \(T\) 个单位块时，实热长曲率为 \(\Theta(T)\)，典型小步与稀有大跳并存，RHO1 下端另扣 \(C_\eta T(1+\log n)/D\)，此时保留 \(\log M\)，不将其换为 \(\log Y_h+O_h(1)\)。

## 1　普通真圆的谱配对

在本节单独用 \(S\) 表首值归一的普通一步核，\(N=4k\)，\(K_k=\operatorname{Tr}S^N\)。令 \(V,p,v\) 分别为 POS19 的半圈向量、真片密度、单位方向，\(d(x,y)=\|v(x)-v(y)\|\)。\(S\) 保正，\(0\preceq S\preceq I\)。实正交基中令
\[
 z_a\in[0,1],\quad w_a=z_a^N/K_k,\quad
 B_{ab}=\sum_l|\langle\phi_a,M_{v_l}\phi_b\rangle|^2,
 \quad Q_a=\sum_b B_{ab}(1-z_b),\qquad A=E_w(1-z)=\bar a/k .       \tag{RHO3}
\]
\(a,b\) 在本节作谱标号。补齐零根以使 \(B\) 对称、行列和均为一，\(Q_a\in[0,1]\)。记 \(D_j=E d(X_0,X_{j/k})^2/2\)。真迹的两种次序配对给
\[
 D_j=\frac1{K_k}\sum_{z_a>z_b} B_{ab}
        (z_a^j-z_b^j)(z_a^{N-j}-z_b^{N-j})
 \le \min(j,N-j)D_1.                                            \tag{RHO4}
\]
确实 \(z_a^j-z_b^j\le jz_a^{j-1}(z_a-z_b)\)，且
\(z_a^{j-1}(z_a^{N-j}-z_b^{N-j})\le z_a^{N-1}-z_b^{N-1}\)。零根与正根的交叉项都在和中。非负迹和可先分别作可和展开。

用 \(u=\langle v(x),v(y)\rangle\)，底为 POS19 的原单片底 \(d\pi_k\)，设
\[
 L=\langle\sqrt p,(I-S)\sqrt p\rangle+
   \iint S(x,y)\sqrt{p(x)p(y)}(1-u)^2\,d\pi_k(x)d\pi_k(y)
 \ge0,\qquad
 \chi_2=E_w(1/z-1)^2.                                           \tag{RHO5}
\]
对 \(w\) 积分的分数只取正根。由
\(\sqrt{p(x)p(y)}u=S^N(x,y)/K_k\)，
\(1-E_w Q=\iint S\sqrt{p(x)p(y)}u^2\)，
\(1-A=\iint S\sqrt{p(x)p(y)}u\)，恰有 \(E_w Q=2A-L\)。
在真一步迹中保留回程的 \(N-1\) 次幂，得到
\[
 \begin{split}
 D_1 &= E_w[(Q-(1-z))/z]\\
     &\le A-L+\sqrt{(2A-L)\chi_2}.
 \end{split}                                                    \tag{RHO6}
\]
这里先扣掉不带 \(1/z\) 的均值，再用 \(1/z-1\ge0\)、\(E_w Q^2\le E_w Q\) 和 Cauchy。把回程预先换成 \(S^N\) 会丢掉首阶的一份 \(A\)。

令 \(E=-k\log z\)，\(b=1+\log(\operatorname{Tr}S^{2k}/K_k)\ge1\)。当 \(k\ge2b\)，
\[
 P_w(E>u)\le e^{b-1-2u},\qquad
 \chi_2\le k^{-2}E_w(E^2e^{2E/k})\le 10e\, b^2/k^2 .
\]
写 \(x=(E-b)_+\)，则 \(E\le b(1+x)\)，\(P(x>v)\le e^{-2v}\) 对 \(v\ge0\) 成立。\((1+x)^2e^x\) 的期望至多
\(1+\int_0^\infty (v^2+4v+3)e^{-v}dv=10\)。由 POS20 的 \(2\bar a\le b-1\)，对 \(\Delta=\min(j,N-j)/k\) 同时有
\[
 \boxed{\quad E d^2\le 2\Delta
     \left(\bar a-kL+\sqrt{10e}\, b^{3/2}/\sqrt{k}\right).\quad}    \tag{RHO7}
\]
RHO4–7 为有限格不等式。在原问题中先固定 \(T,n,q\)、时刻与缺口菜单以及检验所用的矩上界、平移分母，按 POS1 的原限序传限，之后才比较加密的菜单。此时 \(b=O(T)\)。总间距至多 4 的边集可将 DEN20 的 \(16\bar a\) 换为 \(8(\bar a-kL)+o_*(1)\)。无需对 \(kL\) 的极限作假设。

**RHO7 附记　直接配对的余量。** 沿用上面的热长参数 \(b\)，将第二个谱标号改写为 \(r\)。对 \(z_a>0\) 令
\[
 c_a=\sum_{z_r<z_a}B_{ar}(z_a-z_r)\,[1-(z_r/z_a)^N],
 \qquad c_a=0\quad(z_a=0).
\]
行和给 \(0\le c_a\le1\)。将 \(E_w Q-A=\sum_{a,r}w_a B_{ar}(z_a-z_r)\) 中的两种次序合并，得到
\[
 E_w c=E_w Q-A=A-L,\qquad 0\le kL\le\bar a .
\]
RHO4 在 \(j=1\) 对每一对根给出同一和式，不过权是 \(w_a/z_a\)，括号中幂为 \(N-1\)。增到 \(N\) 只会增大上端。令 \(\theta=1/(2k)\)，在次概率 \(c\,dw\) 上作 Hölder，得
\[
 D_1\le E_w(c/z)
      \le (E_w c)^{1-\theta}(E_w[c z^{-2k}])^\theta
      \le (A-L)^{1-\theta}e^{(b-1)\theta}.
\]
分数仍只积正根，\(E_w z^{-2k}=\operatorname{Tr}S^{2k}/K_k=e^{b-1}\)。再设 \(v=k(A-L)\in[0,(b-1)/2]\)。对全部 \(v\ge0\) 有 \(v^{1-\theta}\le v+2\theta/e\)，因为 \(0<v<1\) 时可对指数参数积分，\(v^{1-s}|\log v|\le2/e\) 对 \(0\le s\le1/2\) 成立。于是
\[
 kD_1\le (v+2\theta/e)\exp\!\big(\theta(\log k+b-1)\big)
        =\bar a-kL+O_T((1+\log k)/k).
\]
这给 RHO7 括号内更小的固定 \(T\) 余量，即使 \(A-L\) 趋零也适用。若 \(A=L\)，上面的幂界直接给 \(D_1=0\)。

**常数校准。** 单个圆周角取谱 \(a m^2\)，\(m\in\mathbb Z\)，这里 \(a>0\) 是扩散参数。令 \(w_m=e^{-4am^2}/Z_4\)。方向内积为 \(\sum_r w_r e^{ir(x-y)}\)，真距 \(t\) 的平均内积为
\(\sum_{m,r}w_mw_r e^{-ta((m+r)^2-m^2)}\)。在零处求导可由 \(0\le t\le1\) 的高斯多项式控制，交叉项消掉，故
\(\lim_{t\downarrow0}E d^2/t=2a\sum_m m^2w_m=2\lim_k\bar a\)。
这说明 RHO7 在一般正传递核类中的首阶因子取到。

### 1.1　把小步比例计入下界

在 DEN39–41 的真圆假设下，另用 \(B>b\ge1\) 表事前选定的两种距离尺度，用那里的两份同中心权 \((W_b+W_B)/400\)。两份权共享几何因子与 \(H_s\)，平移分母按较大的 \(B\) 事前选足。沿独立底从叶到根积分仍至多一。沿真圆取两份对数下界中较大的一个，在 \(b\) 的原下界外每边多得
\[
       g_e=\left[\log(B/b)-(B^2-b^2)d_e^2\right]_+.              \tag{RHO8}
\]
每边另付 \(\log2\)。故在 \(b=\sqrt{n/T}\) 的 DEN41 中可加
\(D^{-1}\sum_e g_e\) 的下分位点，分位例外取至多 \(\eta/8\)，其余尾界常数按剩余重叠调整。若有 \(\theta D\) 条边满足 \(d_e\le1/B\)，此项至少为 \(\theta[\log(B/b)-1]_+\)。控制单边不满足比例的期望后，Markov 一次即可，毋须相邻边独立。固定 \(T\) 时，典型步 \(d=O_P(n^{-\gamma})\) 且 \(\gamma>1/2\) 可令 \(B=n^{\gamma'}\)，\(1/2<\gamma'<\gamma\)，再让 \(\gamma'\) 趋近 \(\gamma\)。若仅 \(d=o_P(n^{-1/2})\)，可选 \(B/\sqrt n\) 缓慢发散，以下检验这种增益的量级。

### 1.2　按真实分数矩收费

给 \(0<\beta\le2\)，在 DEN39–41 的同一限序事前定 \(A_\beta>0,A_2\ge0\)，令
\[
 P\left\{\frac1D\sum_e d_e^\beta\le A_\beta,\
          \frac1D\sum_e d_e^2\le A_2\right\}\ge 1-\eta/8-o_*(1).
\]
这里取等距真片的前 \(D\) 条边。用 \(b=\max(1,A_\beta^{-1/\beta})\)，把 DEN36 的第一括号改为 \(1+b\alpha(y)e^{-(b d)^\beta}\)，第二括号沿 DEN40 取 \(H_s\)，在 \(4A_2\ge1\) 时直接去掉。平移分母 \(m_0\ge bY_{h,k}\) 按共同上端预定。由 DEN33 对尾函数 \(e^{-(bz)^\beta}\) 积分，
\[
 E_\pi[b\alpha e^{-(bd)^\beta}1_{\{d\le1/2\}}]
    \le b/m_0+10G_\beta P_x,\qquad
 G_\beta=\int_0^\infty e^{-u^\beta}du=\Gamma(1+1/\beta).
                                                                    \tag{RHO8a}
\]
去掉距离门槛可取 \(P_x=1\)。所以全权独立积分至多 \(C_\beta=19+170G_\beta\)，用了 \(H_sP_x\le16\)。真律上距离支出 \(\sum(bd_e)^\beta\le4D\)，因为 \(b>1\) 时至多 \(D\)，\(b=1\) 时 \(d\le2\)。热门槛失效的边至多 \(4A_2D\) 条。剩下的 \(-\log\max(\alpha,\delta)\) 和 \(\log(Y_{h,k}/H_s)\) 只用 DEN31、DEN40 的期望及同一次 Markov。沿用 DEN22 和 DEN14，得
\[
 \boxed{\quad
 \frac{\log R}{D(q-1)}
 \ge (1-4A_2)_+\log Y_h
       +\frac1\beta\log_+(1/A_\beta)-\log C_\beta-C_{\eta,r,h}.
 \quad}                                                           \tag{RHO8b}
\]
最后的常数与 \(\beta\) 无关。标记缺失、首次命中和各信息负尾的例外按剩余重叠分配。也可把两项 \(A\) 各取相应平均矩期望的确定上界的 \(16/\eta\) 倍，再加任意正余量。若真一步 \(E d=O(1/n)\)，取 \(\beta=1\) 即得至少 \(\log n-O_\eta(1)\) 的距离项。若 \(E d=O((n\log n)^{-1/2})\)，则这项至少为 \((\log n+\log\log n)/2-O_\eta(1)\)。这些是额外小矩输入的推论。RHO8–8b 的每次检验均先定 \(T,n,q\)、有限菜单、所用分位点或矩上界和相容平移分母，再取原限。有关 \(n\) 的概率阶指这样传限之后的加密，不让 \(n\) 与裸格细化同步。

## 2　单轴例的真实位置和热谱

取 \(J\ge q\) 个循环位置，每个位置有独立底
\((U_j,H_j)\in[0,1]\times G\)，\(U_j\) 均匀，\(H_j\) 取概率 Haar。写
\[
 G=\mathbb R/(2\pi\mathbb Z)\times (\mathbb Z/2)^T,\quad
 I=\arg\max_{0\le j<J} U_j,\qquad
 Y=\sum_j H_j+(2\pi I/J,0) .                                    \tag{RHO9}
\]
平手零测。位置循环置换使 \(Y\) 的角增加 \(2\pi/J\)。给尽所有 \(U\) 和除一处外的 \(H\)，\(Y\) 仍为 Haar。给定一切需要的分母，可以先取 \(J\) 为它们的倍数。

用下文的卷积半群密度 \(g_s\) 定义单轴正时间核
\[
        K_s(x,x')=g_s(Y(x')-Y(x)),\qquad s>0 .                    \tag{RHO10}
\]
它逐点严格正、实对称、算子半正定，按时间复合。\(f\mapsto f(Y)\) 等距，正时核在此像上有全部非零谱，在正交补上为零。故全空间在零时的强右极限是到此像的投影。在像内半群强连续至恒等。真实格步可取 \(s=1/k\)，真圆总时 4。任一片都是原乘积底。给各时刻 \(Y\) 后，各片按本身的条件底独立。删去任一整列后，所有余位置联合严格是跨片独立的原底。每一行的口可有不同位置，只要每列在各行占至少一个完整位置，且分割事前指定。余位置 \(Z\) 可以为空。

取 \(L\mid T\)，分成 \(T/L\) 个离散块，每块有 \(m=2^L\) 个状态。以速率 \(cL\) 重抽整块，\(c=(\log 2)/6\)。圆周角用两种谱
\[
 \begin{split}
   \psi_0(x)&=x,\qquad
   \psi_1(x)=\sum_{l\ge1}\frac{2^l}{l^2}(1-e^{-x2^{-l}}),\\
   p_s(u)&=\sum_{v\in\mathbb Z}e^{-s\psi_i(av^2)}e^{ivu},
     \quad P_s=p_s(0),\quad a=T^{-4},\\
   Z_s&=P_s\,[1+(m-1)e^{-scL}]^{T/L}.
 \end{split}                                                     \tag{RHO11}
\]
角密度相对 \(du/(2\pi)\)。不同因子独立，\(g_s\) 为这些概率密度的积。\(i=0\) 是圆周布朗运动。\(i=1\) 可按独立 Poisson 过程取
\[
  A_s=\sum_{l\ge1} 2^{-l}N_l(s),\qquad E N_l(s)=s2^l/l^2 .        \tag{RHO12}
\]
\(A_s\) 期望有限且 \(s>0\) 时几乎必然正，Laplace 变换为 \(e^{-s\psi_1}\)。先给 \(A_s\) 再包裹一份方差 \(2aA_s\) 的实正态，得到严格正的角密度。各组独立增量给半群。这个角过程由各层独立 Poisson 高斯跳跃相加得到，尾层方差总和趋零，无需连续扩散项。以下对 \(i=0\) 也写 \(A_s=s\)。

### 2.1　热迹、平移缝和热熵

对 \(x\ge0\) 有 \(c_0 x/\log(e+x)\le\psi_1(x)\le C x\)。上端逐项用 \(1-e^{-u}\le u\)，下端只求和 \(l\ge\max(1,\lceil\log_2 x\rceil)\)，用 \(1-e^{-u}\ge u/2\) 于 \([0,1]\)，零处直接取零。故对 \(0<s\le 4\)
\[
  P_s\le C\sqrt{\frac{\ell_i(1/s)}{as}},\qquad
  P_s\asymp a^{-1/2}\quad(1\le s\le8).                           \tag{RHO13}
\]
第一式中令 \(W=\sqrt{\ell_i(1/s)/(as)}\)。当 \(|v|/W=y\ge1\)，有
\(s\psi_i(av^2)\ge c_1 y\)。对 \(i=1\) 用
\(\log(e+y^2\ell_1(1/s)/s)\le C y\ell_1(1/s)\) 即可。求几何尾得上端。固定正时的下端保留 \(|v|\le a^{-1/2}\) 并用 \(\psi_i(x)\le Cx\)。这也证明 Fourier 级数绝对收敛。包裹高斯密度的期望逐点成立，因为给定时钟的 Fourier 系数非负，系数绝对和期望有限。

固定 \(1\le s\le8\)，任何非零有理平移 \(2\pi j/d\)，\(2\le d\le T\)，都满足
\[
          \operatorname{Tr}(K_s\tau^{Jj/d})/Z_s
                =p_s(2\pi j/d)/P_s\le C e^{-c_2T}.              \tag{RHO14}
\]
这里 \(d\mid J\)，\(\tau\) 表一个位置的置换。对 \(A_s\le T\)，方差至多 \(2aT\)，距最近周期点至少 \(2\pi/T\)。包裹高斯和至多 \(C(aA_s)^{-1/2}e^{-c_3/(aA_sT^2)}\)，把指数的一半吸收 \(A_s^{-1/2}\) 即得 \(C a^{-1/2}e^{-c_4T}\)。对 \(A_s>T\) 用 \(C(1+(aT)^{-1/2})\) 和 \(E e^{A_s}\le C\)，后者由 \(\sum_l2^l(e^{2^{-l}}-1)/l^2<\infty\) 得到。特别在偶数 \(J\) 上，半移给 \(\alpha^2=(1-p_4(\pi)/P_4)/2\)，在整张片上为常数。

若 \(L=T\)，单块有
\[
 1+(2^T-1)e^{-scT}=2^{(1-s/6)T}(1+O(2^{-T/6}))
       \quad (1\le s\le 5),\qquad 1+(2^T-1)e^{-8cT}=1+O(2^{-T/3}).
\]
所以 \(\log K=(T/3)\log2+2\log T+O(1)\)，
\(\log X=(2T/3)\log2+2\log T+O(1)\)，
\(\log Y_h=T\log2+2\log T+O_h(1)\)。\(Z_1\) 也有指数上端。热谱熵为
\(\log K+4E_w E\)，离散平均能量 \(cT(1-1/[1+(2^T-1)e^{-4cT}])\)，角平均能量由 \(P_2/P_4\) 一致控制。这就给出 RHO2，也给出 \(\log(Y_h/X)\) 的线性增长。本块在 4 附近的实热长曲率没有线性下界。

若 \(L=1\)，则 \(\log Z_s=\log P_s+T\log(1+e^{-sc})\)，第二项的二阶导在 \([1,8]\) 上夹在两个正常数乘 \(T\) 之间。角项导数由正热长比值控制。故满足 POS3 及 [NCH9–10](../physical-charge239/README.md) 的数值不等式。这里 \(\log M-\log Y_h\) 可为线性量。两种选择的热谱条件分开使用。

## 3　真小步和体积下界

用 \(t=4/n\)。以一列的相邻前 \(D\) 个增量和首点替代整列坐标，Haar 积不变。第 \(n\) 个增量由闭环固定为前 \(D\) 个之和的负值。令 \(y_e=Y_e-Y_{e-1}\)，相对全片独立底，真密度是
\[
 f=\frac{\prod_{e=1}^n g_t(y_e)}{Z_4},\qquad
    y_n=-\sum_{e=1}^{D} y_e .                                     \tag{RHO15}
\]
任意固定余片 \(Z\) 后，至少一份未给的 Haar 和使各行 \(Y\) 在独立底下仍是独立 Haar。因而条件真律仍用 RHO15，\(Z\) 的边缘不变。给尽所有 \(U\) 也一样，所以在真律下位置标记仍为跨行独立的原底。各列的角增量对公共号计数时还须处理标记位置，见第五节。

### 3.1　大跳和扩散

写 \(\rho(u)=\min_{j\in\mathbb Z}|u-2\pi j|\)。真单角增量相对未条件增量 \(p_t\) 的密度比为 \(p_{4-t}(-u)/P_4\le C\)，由 RHO13。于是
\[
  E\rho(u)^2\le C a t,\qquad
  E\rho(u)\le C\sqrt{a}\,E\sqrt{A_t}\le C/S_i .                  \tag{RHO16}
\]
对 \(i=1\) 证明末式，\(t\le1/2\) 取 \(r=\lfloor\log_2(1/t)\rfloor\)。前 \(r\) 层用 \(\sqrt{N_l}\le N_l\)，其余先合并再用 Jensen，给
\[
 E\sqrt{A_t}\le t\sum_{l\le r}2^{l/2}/l^2+
             \sqrt{t\sum_{l>r}l^{-2}}\le C\sqrt{t/r}.
\]
首和在 \(r/2\) 分开，分别至多 \(C 2^{r/4}\)、\(C2^{r/2}/r^2\)。较大 \(t\) 直接用 \(EA_t=O(t)\)。

在 RHO10，片方向的内积恰为 \(g_4(y_e)/Z_4\)。离散块不变时，
\[
 d^2=2(1-p_4(u)/P_4)\le C\rho(u)^2/a.                            \tag{RHO17}
\]
这是 \(1-\cos(vu)\le v^2\rho(u)^2/2\) 及
\(\sum v^2 e^{-4\psi_i(av^2)}\le C a^{-3/2}\) 的直接结果，后者同 RHO13 求尾。在 \(\rho\le\sqrt a\) 时保留 \(1/(2\sqrt a)\le|v|\le1/\sqrt a\)，同样有 \(d^2\ge c_6\rho^2/a\)。真角增量密度由 RHO13 至多 \(C S_i\)。结合 RHO16 得 \(P(S_i\rho\le u)\le C u\) 及 \(P(S_i\rho\ge u)\le C/u\) 对所有 \(u>0\) 成立。所以在离散不变部分，典型距离为 \(1/\sqrt{n\ell_i(n)}\) 量级，常数一致。固定 \(T\) 时 \(i=0\) 的 \(\rho/\sqrt{2at}\) 趋于标准半正态，因包裹概率趋零且回程密度比在缩放后有界并趋一。\(i=1\) 时 \(\sqrt n\,d\) 在这一部分依概率趋零。

每个离散块记 \(z=e^{-cLt}\)，\(K_L=1+(m-1)e^{-4cL}\)。真一边两端状态不同的概率为
\[
 u_L=\frac{(m-1)(1-z)(1-e^{-cL(4-t)})}{m K_L}
       \le \frac{cLt}{K_L}.                                     \tag{RHO18}
\]
这是前后两段的重抽核相乘，再对非零位移求和。\(L=1\) 时 \(u_L\asymp1/n\)，各块独立。\(n\ge T\) 时至少一块改变的概率为 \(\Theta(T/n)\)。改变使内积至多 \((1-e^{-4c})/(1+e^{-4c})<1\)。故这组真例同时有 \(E d^2\asymp T/n\) 和概率 \(\Theta(T/n)\) 的常量级跳变，角部分仍可为典型扩散或纯跳。固定 \(T\) 时，\(i=1\) 在整个真律下满足 \(d=o_P(n^{-1/2})\)。

**RHO7 扣项可有线性量。** 取 \(L=T\) 的单块，下文暂将 RHO5 的扣项记作 \(L_{\rm def}\)。令 \(r_T=(1-e^{-4cT})/K_T\)。在未条件的一格步中，单块不同的概率为 \((1-1/M)(1-e^{-cT/k})\)，此时 \(u\le r_T\)。由于 \(p=1\)，RHO5 的积分正是这个未条件格步的期望，故
\[
 \liminf_{k\to\infty}kL_{\rm def}
    \ge cT(1-1/M)(1-r_T)^2
    = cT(1-1/K_T)(1-r_T).
\]
最后一步用 \(1-r_T=M e^{-4cT}/K_T\)。与本块的热能量相减，剩余上端仅 \(O(T2^{-T/3})\)。角部分热能量有统一常数上端，所以 \(\limsup_k(\bar a-kL_{\rm def})=O(1)\)，尽管 \(\lim_k\bar a\asymp T\)。这一步区分了未条件格步与 RHO18 的真圆一步。

### 3.2　高概率集在独立底下的体积

以下 \(\lambda\) 表相关变量的概率 Haar 或积底。对 \(0<\delta<1\)，由 RHO16 和一次 Markov，圆周角总增量有事件
\[
 \mathcal A=\{\textstyle\sum_{e\le D}\rho(u_e)\le C D/(\delta S_i)\},
 \quad P(\mathcal A^c)\le\delta,\qquad
 \lambda(\mathcal A)\le(C_\delta/S_i)^D,
 \quad C_\delta=C'/\delta\ge1 .                                 \tag{RHO19}
\]
体积上端用 \(\int e^{-b\rho}d\lambda\le1/(\pi b)\)，取 \(b=\delta S_i/C\)，就得 \((eC/(\pi\delta S_i))^D\)。前 \(D\) 个增量在独立底上无闭环约束。

若 \(L=T\)，真圈全程无重抽的概率是 \(M e^{-4cT}/K_T\)。这是未条件单块从指定点出发无重抽的概率，除以回到该点的概率 \(K_T/M\)。它的余量为 \((1-e^{-4cT})/K_T\le2^{-T/3}\)。故充分大 \(T\) 时可以只留全部离散增量为零，失败概率至多 \(\delta\)，体积 \(M^{-D}\)。

对所有 \(L\mid T\)，前 \(D\) 个离散增量的比特 1 总数期望至多 \(D T u_L\le4cT L/K_L\le C T\)。保留不超过 \(C T/\delta\) 个 1，失败概率至多 \(\delta\)。体积上端为
\[
 M^{-D}\sum_{j\le CT/\delta}\binom{DT}{j}
       \le M^{-D} n^{CT/\delta}(1+1/n)^{DT}
       \le M^{-D}\exp[C_\delta T(1+\log n)] .                   \tag{RHO20}
\]
两个事件相交后，所得总体积上端记为 \(V\)，真概率至少 \(1-2\delta\)，对每个余片成立。

### 3.3　从体积到公共号下端

对给定余片的 \(R\) 个公共号混合，写 \(r_j\) 为其中一号第 \(j\) 列的概率密度，\(w\) 为该号权重。奇异部分与真律无公共质量，只保留各自的绝对连续部分，积分至多一即可。在 \(f\ge b>0\) 上，
\[
 \min(f,w\prod_j r_j)
 \le b^{-(q-1)/q} f w^{(q-1)/q}
          \prod_{j=1}^q\Big(\prod_{l\ne j}r_l\Big)^{1/q}.
\]
对真律用 Hölder，每个去列积的积分至多一，因为该边缘是独立底。再对混合号求和，\(\sum w^{(q-1)/q}\le R^{1/q}\)。取 \(b=\delta/V\)，体积事件内 \(f<b\) 的质量至多 \(\delta\)。由此
\[
 \int\min(dP,d\widetilde P)\le 3\delta+
       [R(V/\delta)^{q-1}]^{1/q},\qquad
 \log R_\eta\ge(q-1)\log(\delta/V)+q\log(\eta/2)                 \tag{RHO21}
\]
在 \(\delta=\eta/8\) 时成立。若余片底也允许变化，第二项乘二底密度的 \(1/q,1-1/q\) 次幂再积分，仍不增大。代 RHO19–20 得 RHO1 的下端及单位块版本。

## 4　把真闭合角路径写成产品混合，再抽有限个公共号

先给每列一整条角路径。以各列首点和前 \(D\) 个增量作坐标。首点始终独立均匀。用 \(x_j\) 表第 \(j\) 列的增量向量，目标密度为
\[
 F(x)=\frac{1}{P_4}\prod_{e=1}^n p_t\big(\sum_{j=1}^q x_{je}\big),
 \quad x_{jn}=-\sum_{e\le D}x_{je}.                              \tag{RHO22}
\]
这里暂且把各行的余片角与位置项吸收到列内。第 5 节给出不泄露列内位置的实现。

### 4.1　按总端点约束作精确拆分

令 \(s=t/q\)。取前 \(q-1\) 个角 \(w_j\)，补 \(w_q=-\sum_{j<q}w_j\)，以如下相对前 \(q-1\) 个 Haar 的密度抽取。给 \(w\) 后各列独立抽前 \(D\) 步 \(v_j\)，最后一步用于闭合总和。
\[
 d\nu(w)=\frac{\prod_{j=1}^q p_{4/q}(w_j)}{P_4}\,d\lambda^{q-1},
 \qquad
 h_{w_j}(v_j)=\frac{\prod_{e\le D}p_s(v_{je})\,
           p_s(w_j-\sum_{e\le D}v_{je})}{p_{4/q}(w_j)} .           \tag{RHO23}
\]
两式均由卷积正规化。再取独立 Haar 向量 \(u_j\in\mathbb T^D\) 对 \(j<q\)，补 \(u_q=-\sum_{j<q}u_j\)，令 \(x_j=v_j+u_j\)。给公共变量 \(\xi=(w,u)\)，各列独立，密度为 \(f_\xi(x)=\prod_j h_{w_j}(x_j-u_j)\)。

证明 \(E f_\xi=F\)。将 RHO23 相乘，\(p_{4/q}(w_j)\) 全消去。换回各列真实的第 \(n\) 个桥增量 \(v_{jn}=w_j-\sum_{e\le D}v_{je}\)，前 \(q-1\) 列的末步与端点之间是 Haar 平移，最后一列末步由全部增量和为零确定。按时间把每个 \(e\) 的 \(q\) 个增量相加，卷积得 \(p_s^{*q}=p_t\)，末步总和恰为前 \(D\) 个总和的负值。因此总增量的密度为 RHO22。在每个给定总增量纤维上，\(u\) 使前 \(q-1\) 列均匀，恰复原 RHO22 相对各列独立底的密度。这里每一列对外输出路径的闭合增量是 \(-\sum_{e\le D}x_{je}\)，无需把单个桥的末增量当作其输出。

### 4.2　消去桥分母及横向体积的幂

若直接把每个 \(p_{4/q}(w_j)\) 用全圆最小值替代，费用会随 \(T\) 急剧增大。下面先限端点再平均。由 \(4-4/q\ge2\) 及 RHO13，第 \(j\) 个端点的密度为
\(p_{4/q}(w_j)p_{4-4/q}(-w_j)/P_4\le C p_{4/q}(w_j)\)，故 \(E_\nu\rho(w_j)\le C\sqrt a\)。同 RHO19，
\[
 \mathcal B=\{\textstyle\sum_{j<q}\rho(w_j)\le C(q-1)\sqrt a/\delta\},
 \quad \nu(\mathcal B)\ge1-\delta,\qquad
 \lambda^{q-1}(\mathcal B)\le(C_\delta\sqrt a)^{q-1}.              \tag{RHO24}
\]
条件在 \(\mathcal B\) 后的期望写作 \(E_{\mathcal B}\)，\(F_{\mathcal B}=E_{\mathcal B} f_\xi\)。由 \(p_s\le P_s\) 及 RHO23，
\[
 \begin{split}
 E_{\mathcal B}\int f_\xi^2
 &\le E_{\mathcal B}\|f_\xi\|_\infty
 \le E_{\mathcal B}\frac{P_s^{nq}}{\prod_j p_{4/q}(w_j)}\\
 &=\frac{\lambda^{q-1}(\mathcal B) P_s^{nq}}
             {\nu(\mathcal B)P_4}
 \le \frac{(C_\delta\sqrt a)^{q-1}P_s^{nq}}{(1-\delta)P_4}
 =:V_2 .
 \end{split}                                                     \tag{RHO25}
\]
分母抵消发生在对端点的积分中。右端的 \(a^{(q-1)/2}/P_4\) 收回了 \(q\) 个首点的角尺度。

### 4.3　有限号与误差

独立抽 \(R_c\) 份 \(\xi\mid\mathcal B\)，取等权经验混合 \(\widehat F\)。按方差
\(E\int(\widehat F-F_{\mathcal B})^2\le V_2/R_c\)。
在 RHO19 的总增量事件 \(\mathcal A\) 上用 Cauchy，补集只收 \(F_{\mathcal B}(\mathcal A^c)\le\delta/(1-\delta)\)。又 \(\operatorname{TV}(F,F_{\mathcal B})\le\delta\)。因此
\[
 E\operatorname{TV}(F,\widehat F)
 \le\delta+\frac{\delta}{1-\delta}+
           \frac12\sqrt{(C_\delta/S_i)^D V_2/R_c}.
 \qquad
 R_c=\left\lceil \frac{(C_\delta/S_i)^D V_2}{4\delta^2}\right\rceil .
                                                                    \tag{RHO26}
\]
\(0<\delta\le1/8\) 时至少有一份确定表使 TV 至多 \(4\delta\)。这张表对所有位置及余片共用。

由 RHO13，\(P_4\ge c_5/\sqrt a\)，
\(P_s\le C S_i\sqrt{q\ell_i(nq)/\ell_i(n)}\le C q S_i\)。代 RHO26，利用
\(nq-D=D(q-1)+q\) 和 \(\sqrt a\, S_i=\sqrt{n\ell_i(n)}\)，
\[
 \begin{split}
 \log R_c\le{}&D(q-1)\log S_i+\tfrac q2\log(n\ell_i(n))
      +nq\log(Cq)\\
      &+(D+q-1)\log C_\delta + C+2\log(1/\delta).
 \end{split}                                                     \tag{RHO27}
\]
常数放大使右端足以涵盖取整。因 \(nq\le4D(q-1)\)，除以 \(D(q-1)\) 后首项外至多 \(C(1+\log q+\log(1/\delta))\)。全程无需 \(n\) 和 \(T\) 之间的增长限制。

离散部分可精确生成。把前 \(q-1\) 列的 \(D\) 个离散增量各自按 Haar 抽成公共号，末列独立抽真正离散总增量，再减前列的和。首点各自独立 Haar。生成 RHO15 的离散部分正好使用 \(M^{D(q-1)}\) 个号，无需把总离散路径再列为公共号。

## 5　真实循环置换不需要把位置号公开

RHO9 里有 \(J\) 个可能的最大标记位置。若每行都把完整位置列入公共号，会产生无界的 \(n\log J\) 费用。这里只指出最大值在哪一列，同时把各列标记的条件分布保持为积。

每行分成余片组 0 和列组 \(1,\ldots,q\)。令 \(b_j\) 为第 \(j\) 组内各 \(U^J\) 的最大值，空余片组取零。用半开二进区间，令 \(l\ge1\) 为首次使最高占用区间只含一个组最大值的层数。记该区间的从零起号为 \(k\)，赢家为 \(r\)，落在同一父区间内的其他组中最小编号为 \(s\)。在前一层至少两个组占最高区间，故 \(k\) 为奇数且 \(s\) 存在。给定 \((l,k,r,s)\) 的事件恰是以下逐组条件的交集，
\[
 \begin{array}{ll}
 b_r\in[k2^{-l},(k+1)2^{-l}),&
 b_s\in[(k-1)2^{-l},k2^{-l}),\\
 b_j<(k-1)2^{-l} & (j<s,\ j\ne r),\\
 b_j<k2^{-l} & (j>s,\ j\ne r).
 \end{array}                                                       \tag{RHO28}
\]
这些条件使本层唯一、父层有伴，同一父区间的两组在所有更粗层也同处最高区间。故不必另加早先各层已失败的限制。给定 \(Z\) 时组 0 条件为已知真假，其他组各自在原均匀底上按本组条件抽取。零质量矩形不用。

号长的尾界与位置数无关。设一行 \(J\) 个原均匀数最大和次大为 \(U_*,U_{**}\)。给定 \(U_*\)，其余数为 \([0,U_*]\) 上的独立均匀数，忽略最大位置即可。\(U_*^J\) 均匀且独立于 \((U_{**}/U_*)^J\)，后者的分布函数为 \(z^{(J-1)/J}\)。因此对 \(0<x\le1\)，
\[
 P(U_*^J-U_{**}^J<x)\le\int_0^1\min(1,x/u)du=x(1+\log(1/x)).
\]
若 \(l>m\)，则两个不同组的最大值同处一个长 \(2^{-m}\) 的区间，原最大和次大值取 \(J\) 次幂后的差也不超过该长度。故
\[
 P(l>m)\le2^{-m}(1+m\log2),\qquad
 E2^{l/2}\le C_*:=1+(\sqrt2-1)\sum_{m\ge0}2^{-m/2}(1+m\log2).
                                                                    \tag{RHO29}
\]
真律的 \(U\) 在各行独立，按 \(n\) 行取
\[
 L_0=\left\lceil 2\log_2(C_*^n/\delta)\right\rceil,\qquad
 P(\textstyle\sum l>L_0)\le\delta,\qquad
 R_u\le 1+4^{L_0}(q+1)^{2n}.                                    \tag{RHO30}
\]
这里长度正整数列总和至多 \(L_0\) 的选法至多 \(2^{L_0}\)，各 \(k\) 合计至多 \(2^{L_0}\) 种，再取每行的两组编号。把超长词合为一个号，给该号任意独立列。RHO30 控制在真余片底上平均的损失，没有声称对每份给定标记的余片都满足同一深度尾界。

**列内实现。** 给真余片 \(Z\)，按各个好词对应的 RHO28 条件概率抽词，余量给超长词。好词中先按独立条件底抽各列的 \(U\)。赢家在列内时，该列知道本组的最大位置，因而知道 RHO9 的整行角偏移。赢家在余片时，让第一列按已知位置承担该偏移。余片的全部 \(H\) 之和也交第一列承担。具体地，令 \(c_{ij}\in G\) 为第 \(i\) 行第 \(j\) 列承担的项，则
\[
 Y_i=\sum_{j=1}^q B_{ij},\qquad B_{ij}=c_{ij}+\sum_{x\in C_{ij}}H_x .
                                                                    \tag{RHO31}
\]
这里 \(C_{ij}\) 表这一格含的位置。每个 \(c_{ij}\) 只用余片、好词和本列的标记。给定所有标记及余片，独立底下每个 \(B_{ij}\) 独立 Haar。真底按其行和乘 RHO15，所得 \(B\) 的联合分布与给定的标记和余片值无关。先按第四节的角表和离散号生成各列 \(B\)，每格留一个位置，其余位置的 \(H\) 独立取 Haar，末位置用 RHO31 补齐。这是给定格内和的真条件分布。故每个好词分量内再给两个公共号，各列即独立。用同一条件填充不会放大 TV。

取 \(\delta=(1-\eta)/8\)。好词内角近似至多损失 \(4\delta\)，坏词至多损失 \(\delta\)，全表重叠至少 \(1-5\delta>\eta\)。由 RHO27、RHO30，
\[
 R_\eta\le R_u\,M^{D(q-1)}R_c,\qquad
 \frac{\log R_\eta}{D(q-1)}\le\log M+\log S_i+
              C(1+\log q+\log(1/(1-\eta))).                      \tag{RHO32}
\]
这完成 RHO1。与下端同用一张真圆和同一组原位置。大块例在固定 \(q,\eta\) 时，两种角过程的费用差为 \(\tfrac12\log\log(e+n)+O_{q,\eta}(1)\)。固定 \(\eta\) 而让 \(q\) 增长时，余量为 \(O_\eta(1+\log q)\)。据此确定 \(\log n\) 的主系数需 \(\log q=o(\log n)\)，进一步分辨 \(\log\log n\) 的次项系数需 \(\log q=o(\log\log n)\)。只给单轴正性、热迹、位移缝及删口独立，尚不能推出更大的固定对数系数。RHO14 是这只模型内的平移迹，和另一轴的真实传递迹之间没有设对应。

## 6　复算范围

在本目录运行 `python3 -IB check.py --lean`。标准库有理运算核对 RHO3–6 的谱配对、真圆增量、径向常数的有限群特例，RHO18–20 的重抽、Hamming 体积，以及 RHO23–26 在有限循环群上的条件桥分拆、去列积、端点分母、双抽样方差和限制集上的 TV。对 RHO12 的分层和只核有限有理比较。位置分区按 RHO28 的有限二进格作穷举。

[Audit.lean](Audit.lean) 以 Lean 4.32.0 和共用 Mathlib 缓存复核 34 个标量及有限和命题，开启警告即错误，并逐条查公理表。无限正核的极限、圆周角的 Poisson 时钟、条件测度和抽样存在性由正文处理。本模型未作 Wilson 作用的实现，未运行四维采样。
