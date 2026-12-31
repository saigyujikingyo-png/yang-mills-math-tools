# 横向分离项的未截断上端

沿 [BR3–4](Two.md)。本页另用 [#140 B1](../physical-bands140/README.md) 的短时上端及 [B277.4](../physical-peakrelay277/BRIDGES.md) 的两端硬划分。所有对数、KL 和稀有集合均先在一只实际格上计算。

## 1　峰前的辅助长圆

固定原立方空间，\(W_v\) 为短圆校准后的真转移，记 \(Z(v)=\operatorname{Tr}W_v\)，\(Z(1)=Z(2)=X\)，\(\|W_v\|=e^{cv}\)，\(0\le c\le C\)。取
\[
 \tau=\lfloor rL\rfloor,\qquad
 s=2^{\lceil\log_2(K L^{-1/3})\rceil}.
\]
固定 \(r>0\) 充分小，\(K\) 充分大。用 B1 及 [A277.10](../physical-peakrelay277/README.md) 的二阶余项
\(0\le Z(v)-X\le C v^2e^{cv}\)（\(v\ge3\)）。后者只用 \(Z(3)-X=O(1)\)，无须峰列。于是对所用原步
\[
 \sup_{s\le v\le 2\tau}|Z(v)-X|+e^{2c\tau}\le C X^{1/16},\qquad
 \sup_{s\le v,w\le\tau}\|W_v-W_w\|_{\rm HS}^2\le C X^{1/16}.   \tag{BR7}
\]
第二式展开成三只普通迹。将 \([0,\tau]\) 分成单位区间，在前 \(\tau-1\) 个区间中各取
\(t=n+4js,\ 0\le j<\lfloor a/(8s)\rfloor\)。
每处读 \(t,t+a,t+2a,t+3a\)，总计 \(k\asymp L^{4/3}\) 处。每张片向后附一个宽 \(s\) 的小带，另取 \([\tau-1,\tau-1+s]\) 作参考带。共 \(m=4k+1\) 条不交闭带，循环空隙至少 \(s\)。

### 带间总相关

在 \(\tau\) 圆上逐项复核 [W22–23](../physical-wide119/README.md)，不对增长圆长直接引用固定常数。令
\[
 Q_v(x,y)=W_v(x,y)W_{\tau-v}(x,y)/Z(\tau),\quad
 \mathcal L(v)=E_{Q_v}\log W_v(x,y),\quad s\le v\le\tau-s.
\]
由 BR7 和 HS Cauchy，\(\|Q_v-Q_w\|_1\le C X^{-15/32}\)。令 \(d(x)^2=e^{c\tau}W_s(x,x)\)。谱序及半程 Cauchy 给 \(R_v=W_v/(d\otimes d)\in(0,1]\)，且
\[
 E_{Q_v}R_v^{-1}=\langle d,W_{\tau-v}d\rangle/Z(\tau)
                       \le e^{2c\tau}Z(s)/Z(\tau)\le C X^{1/16}.
\]
两端边缘与 \(v\) 无关，所以 \(\mathcal L\) 的差可改用 \(\log R\) 计算。取 \(q=\min(Q_v,Q_w)\)，余质量 \(\delta\le C X^{-15/32}\)。两边各自余量上的绝对费用至多 \(\delta\log(CX^{1/16}/\delta)\)。在共同部分，
\[
 \int q\log(R_v/R_w)\le \int q(W_v/W_w-1)
                 \le\delta+Z(\tau+v-w)/Z(\tau)-1 .
\]
换向亦然，故 \(|\mathcal L(v)-\mathcal L(w)|\le C X^{-1/3}\)。按 W23 各带内路径权在密度比中相消，
\[
 \operatorname{TC}(\text{全部带})
       =(m-1)\log Z(\tau)+\sum_{j=1}^{m}
             [\mathcal L(g_j)-\mathcal L(\tau-s)]
       =(m-1)L+O(m X^{-1/3}),                                  \tag{BR8}
\]
其中 \(g_j\) 为循环空隙。没有在格距极限分别估计两只微分熵。

### 用同一固定的两端函数读任意两处

令 \(h_i\) 为 B277.4 的短圆两端划分，只保留 \(I_0\)，余值统一记空。这里不要求 W1 对 \(s^{-3}\asymp L\) 成立。给 \(s\le v\le\tau\)，
\[
 H_{v,i}=W_v\circ h_i,\qquad P_i=f_i\otimes f_i,\quad f_i\ge0,
 \quad\sum_{i\in I_0}\|H_{v,i}-P_i\|_{\rm HS}^2\le C X^{1/16}.       \tag{BR9}
\]
这由 BR7、划分互斥和 B277.4 得到。\(|I_0|=X+O(1)\)。取任意四张循环相邻间隔至少 \(s\) 的片，指定两两配对。两对各按 \(h\) 读号，其联合律与在 \(I_0\) 上均匀的对角律 TV 相差至多 \(C X^{-1/3}\)，允许两对交错。

证明时，对每个 \(i\) 只取四条相邻弧全报 \(i\) 且指定两对都报 \(i\) 的子质量。先在四点积分中保留指定的两个指标，将四个 \(H_{g,i}\) 逐一换成 \(P_i\)。每步对误差核逐点取绝对值，去掉两个指标，以它和另一核作 HS 配对，余两核用算子范数。由正核支配 \(\|H_{g,i}\|\le e^{cg}\)，另一核的 HS 平方和至多 \(Z(2g)\) 或 \(|I_0|\)。故未归一误差按号绝对值和至多
\(C e^{c\tau} X^{1/32}\sqrt X\le C X^{19/32}\)。
全换后是四张独立 \(f_i^2dx\)。两指定指标的丢失按号合计至多
\(2\sum_{i\in I_0}\|(1-h_i)P_i\|_{\rm HS}^2=O(1)\)，用原 \(v=1/4\) 的 B277.4。按 \(Z(\tau)\) 除后子质量已占满到所报误差，用正性补回。没有将 \(P_i\) 假设为相互正交。

以参考带两端的号为 \(J\)。其它各带两端以及每处 \(F_i\) 的两端都满足刚才的四点条件。由有限字母熵连续性和错判位编码，\(H(J)=L+O(LX^{-1/3})\)，且 \(H(J\mid F_i)\)、\(H(J\mid\text{第 }j\text{ 条非参考带})\) 均为 \(O(LX^{-1/3})\)。因 \(J\) 是参考带的函数，BR8 减去它和其它各带的互信息之和即为条件总相关。投影到所需原片，
\[
                  \Delta\le C m L X^{-1/3}.                      \tag{BR10}
\]

## 2　另一个方向的原幂上界

两条完整闭带宽 \(b_1,b_2\)，空隙 \(d_1,d_2>0\)，此处四数固定并且和为一。沿横向用共同四体积减法的真实转移 \(R_v\)，\(Z_x(v)=\operatorname{Tr}R_v\)。用 \(R_{d_i}(x,y)\le\sqrt{R_{d_i}(x,x)R_{d_i}(y,y)}\) 逐个割开两道空隙，归一两条带所得各自的正端权测度。完整联合律受这两份概率的积支配，乘数至多
\[
 M=\|R_{b_1}\|\,\|R_{b_2}\|\, Z_x(d_1) Z_x(d_2)/Z_x(1),
 \qquad \log M=O(L+\tau).                                      \tag{BR11}
\]
确实每一带质量用算子范数和两个对角平方根的二范数。由真实换轴，固定 \(v>0\) 时 \(Z_x(v)\) 是固定空间 \((v,1,1)\) 在时间 \(\tau\) 的热迹，按 A277.2 有 \(\log Z_x(v)\le L+O_v(1+\tau)\)，\(Z_x(1)\) 与 BR7 的 \(Z(\tau)\) 只差短圆校准因子 \(e^{O(\tau/X)}\)。每个正宽带的算子范数可用相应迹上控。只在真实补弧的共同底上作割开。

记辅助圆律为 \(\nu\)。BR11 对全部 \(U^k,V^k\) 一起给出 \(I_\nu(U^k:V^k)=O(L)\)。代入 BR4 和 BR10，由真实时间平移，
\[
                I_\nu(U:V\mid F)\le C L/k=O(L^{-1/3}).           \tag{BR12}
\]

## 3　换回短圆时的稀有端片

同一格距下令 \(g(F)\ge0\) 为给这两张端片后 \(U,V\) 的条件 KL。给 \(F\) 后三段真桥完全不依赖补弧，因此 \(g\) 对短圆和辅助圆是**同一函数**。两份 \(F\) 的边缘分别是
\(W_{3a}\circ W_{1-3a}/X\) 及 \(W_{3a}\circ W_{\tau-3a}/Z(\tau)\)。
由 BR7 和 HS Cauchy，TV 至多 \(C X^{-15/32}\)。令 \(B=\{d\mu_F/d\nu_F>2\}\)，则 \(p=\mu(B)\le2\operatorname{TV}(\mu_F,\nu_F)\)。

在短圆上，对 \(U,V\) 横切一次 BR11。再对 \(F,UV\) 沿时间切一次，分别装进从 \(3a\) 绕回 0 的闭带和 \([a,2a]\)，留两道宽 \(a\) 的原空隙。两次 \(\log M\) 都是 \(O(L)\)。条件在事件 \(B\) 后，任一联合边缘对其原支配积的倍数至多再乘 \(1/p\)，故这两个互信息各至多 \(O(L)+\log(1/p)\)。\(B\) 由 \(F\) 决定，链式法则给
\[
 \begin{aligned}
 E_\mu[1_B g(F)]
 &=p\,I_{\mu(\cdot\mid B)}(U:V\mid F)\\
 &\le p\,[I_{\mu(\cdot\mid B)}(U:V)
                  + I_{\mu(\cdot\mid B)}(F:UV)]
 \le p[CL+2\log(1/p)] .
 \end{aligned}
\]
零质量项按零取值。其余端片上 \(E_\mu[1_{B^c}g]\le2E_\nu g\)。联同 BR12 得 BR3。单凭 TV 小无法把无界 \(g\) 的期望换回短圆。
