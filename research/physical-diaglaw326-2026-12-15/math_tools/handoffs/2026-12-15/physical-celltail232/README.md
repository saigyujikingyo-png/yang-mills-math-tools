# 第 232 轮　精确缩放抽格的对数尾界已达最优量级

2026-12-27，CTL。[JLW27–29](../physical-jointlaw231/README.md) · [NFC9–11](../physical-fractcover231/README.md) · [复算](check.py) · [有限引理](Audit.lean)

固定列数 \(m\ge2\)。沿用 JLW27 的假设，真密度相对单列边缘积有正的上下界，可随实例变化。从真律 \(p\) 抽 \(n\) 个独立根，各列洗牌，在实得槽表上精确缩放至各轴各槽和一，再按 \(Q/n\) 抽一格。\(T_F\) 为给定该表时抽中值事件 \(F\) 的概率，\(\nu(F)=E T_F\)。则
\[
 \boxed{\quad \sup_{n,p,F:\ p(F)\le e^{-v}}\nu(F)\asymp_m v^{-1}
         \qquad(v\to\infty).\quad}                                      \tag{CTL1}
\]
上端为 JLW27 和二元 KL。§5 给出更小的双向常数，§6–7 证明两列达到此量级所需批量恰为线性量级。**下端只需两列、严格正的有限联合律和事先指定的一个格。** 令 \(k\ge32\) 为整数，下面构造满足
\[
 n=O(k\log k),\qquad p(F)\le 2^{-k},\qquad
 \Pr\left\{T_F>\frac{1}{1024(1+33k/16)},\quad
               \text{真样本无一落入 }F\right\}\longrightarrow1 .           \tag{CTL2}
\]
故不能有与批量及表大小无关的 \(C_m p(F)^{c_m}\) 上端，任意固定 \(c_m>0\) 都不行。因 \(\int (d\nu/dp)^{1+\epsilon}dp\ge\nu(F)^{1+\epsilon}p(F)^{-\epsilon}\)，任意固定阶 \(1+\epsilon>1\) 的 Rényi 散度也无统一上界。取 \(k=\lceil v/\log2\rceil\) 得 CTL1。增加独立列时，原槽表乘 \(n^{2-m}\) 即为新缩放，取同一事件的柱集即可。

## 1　按实得值合并槽

两列原权写成 \(\lambda_{xy}>0\)，\(p_{xy}=\lambda_{xy}/\Lambda\)，\(\Lambda=\sum\lambda_{xy}\)。用 \(h\) 或 \(\lambda\) 作核只相差单列乘子。记真样本各格计数为 \(N\)，将 \(Q\) 按值合并为 \(X\)。则
\[
 X_{xy}=u_x v_y\lambda_{xy},\qquad X\mathbf1=N\mathbf1,\quad
 X^\top\mathbf1=N^\top\mathbf1,\qquad
 D(X/n\Vert p)\le D(N/n\Vert p).                                  \tag{CTL3}
\]
因子是对应值的全部槽乘子之和。没出现的值取零，其余行列的交格均正。在出现的行列上将 \(\log(X/(np))\) 分成行项与列项，边缘相同使其对 \(N-X\) 求和为零，故两个散度之差正好是 \(D(N/n\Vert X/n)\)。洗牌及重值都不影响 CTL3。

## 2　把并联支路串成一个环

取
\[
 a=1/32,\quad w=2^{15}\lceil\log_2(k+1)\rceil,\quad
 n=(1+33k/16)w,\quad \rho=2^{-131072k}.
\]
外行 \(r_j\)、外列 \(s_j\) 按 \(j=0,\ldots,k\) 编号，外下标循环。对每层 \(1\le j\le k\)，另有 \(w\) 对私有行列 \(u_{ji},v_{ji}\)，\(1\le i\le w\)。所有值按标签区分。下表中大写表示真计数，小写表示拟合计数，支路下标 \(ji\) 略去。

| 格 | 位置 | 权 \(\lambda\) | 真计数 | 拟合计数 |
|---|---|---:|---|---|
| 桥 | \((r_{j+1},s_j)\), \(0\le j\le k\) | \(w\) | \(B_j\) | \(b_j\) |
| 左 | \((r_j,v_{ji})\) | \(a\) | \(L\) | \(l\) |
| 中 | \((u_{ji},v_{ji})\) | \(1\) | \(D\) | \(d\) |
| 右 | \((u_{ji},s_j)\) | \(a\) | \(R\) | \(r\) |
| 稀有格 \(F\) | \((r_0,s_0)\) | \(w2^{-k}\) | \(N_F\) | \(z\) |

前四类称普通格，权和正好是 \(n\)。其余未列位置均分总权 \(\rho\)，称补格。于是 \(\Lambda=n+w2^{-k}+\rho\)，\(T_F=z/n\)。每轴字母数 \(kw+k+1\)，\(\operatorname{osc}\log h=O(k)\)。

## 3　一个高概率事件

以下三个条件同时成立的概率趋一。\(\tau\) 表示补格的拟合总计数。
\[
\begin{aligned}
 &\text{全部真样本落在普通格},\qquad \tau\le w/4096,\\
 &B_j\ge3w/4\qquad(0\le j\le k),\\
 &H_j=\{i:L=R=0,\ D\ge1\},\qquad |H_j|\ge w/2,\qquad
 M_j=\sum_i\min(L,R)\le2a^2w\qquad(1\le j\le k).
\end{aligned}                                                     \tag{CTL4}
\]
**普通格条件律。** 真样本落在普通格外的概率至多 \(w2^{-k}+\rho\)。给定全部落在普通格，根仍独立，分布为 \(p^0_e=\lambda_e/n\)。记普通格数 \(s=3kw+k+1<2n\)。令
\[
 Y=\sum_e\frac{(N_e-\lambda_e)^2}{n\lambda_e}
   =\frac1n\sum_i\frac1{\lambda_{Z_i}}+
     \frac2n\sum_{i<j}\frac{1_{Z_i=Z_j}}{\lambda_{Z_i}}-1 ,
\]
其中 \(Z_i\) 是第 \(i\) 个根的格。每个二元项去掉系数后给定任一根的均值均为 \(1/n\)，二阶矩为 \(s/n^2\)。不同二元项两两不相关，且与全部一元项不相关。由 \(\lambda_e\ge1/32\) 得
\[
 EY=(s-1)/n<2,\qquad \operatorname{Var}Y\le1024/n+2(s-1)/n^2\le1028/n .
\]
故除去至多 \(1028/n\) 的条件概率，\(Y\le3\)。由 \(\log x\le x-1\)，
\(D(N/n\Vert p)\le Y+\log(\Lambda/n)<4\)。
按 CTL3 并只读补格指示，二元熵至多 \(\log 2\)，于是
\[
 \frac\tau n\,131072k\log2\le4+\log2<5,\qquad
 \frac\tau w\le\frac{5(1/k+33/16)}{65536}<\frac1{4096}.          \tag{CTL5}
\]
这一步使补格始终严格正，且无需对退化矩阵取缩放极限。

**各层计数。** 独立取均值 \(\lambda_e\) 的 Poisson 普通格计数，给定总和为 \(n\) 恰得上述条件律。总和的众数之一为 \(n\)，由 Markov 知落在 \([0,2n]\) 的概率至少一半，故去掉条件估失败概率后至多乘 \(4n+2\)。

在独立计数下，每层 \(|H_j|\) 为二项，命中率 \(e^{-1/16}(1-e^{-1})>9/16\)。对桥和 \(|H_j|\) 用 \(e^{-tX}\) 的 Markov 界，取 \(t=1/4,1/16\) 并用 \(1-e^{-t}\ge t-t^2/2\)，失败概率分别至多 \(e^{-w/32},e^{-w/512}\)。另有
\[
 E 2^{\min(L,R)}-1
 \le E[(2^L-1)1_{R>0}]=(e^a-1)(1-e^{-a})\le (32/31)a^2 .
\]
由 \(2\log2-32/31>1/4\) 得 \(\Pr(M_j>2a^2w)\le e^{-w/4096}\)。综上 CTL4 失败概率至多
\[
 w2^{-k}+\rho+1028/n+(4n+2)(3k+1)e^{-w/4096}=o(1).                \tag{CTL6}
\]

## 4　同一个稀有格迫使每层分流

现在只在 CTL4 上作确定性运算。令 \(t_x\) 是某一行或列上的补格拟合计数和。全体行、全体列各自的 \(t\) 之和都是 \(\tau\)。设
\[
 A_j=\sum_i(l-L),\qquad C_j=\sum_i(r-R),\qquad A_0=C_0=z.
\]
由私有列和行的边缘守恒，逐支路有
\[
 (l-L)+(d-D)=-t_v,\qquad
 (r-R)-(l-L)=t_v-t_u .                                           \tag{CTL7}
\]
外列、外行分别给出
\[
 b_j-B_j=-C_j-t_{s_j}=-A_{j+1}-t_{r_{j+1}}.
\]
从 \(C_0\) 起，交替走到 \(A_{j+1}\) 和 \(C_{j+1}\)，每个增量都是一批列的 \(t\) 减去一批行的 \(t\)，各前缀中同一行或列至多出现一次。因此
\[
 |A_j-z|,\ |C_j-z|\le\tau,\qquad b_j\ge B_j-z-2\tau.             \tag{CTL8}
\]

反设 \(z\le a^2w\)，则每条桥 \(b_j\ge w/2\)。任一支路有 \(l-L+t_v\ge-\min(L,R)\)，因为它既不小于 \(-L\)，由 CTL7 也不小于 \(-R\)。于是每一层
\[
 \sum_{i\in H_j}(l+t_v)
 \le A_j+\tau+M_j\le z+2\tau+M_j\le\tfrac72 a^2w .
\]
至少一条 \(H_j\) 内的支路满足 \(l+t_v\le7a^2<a/4\)。在此支路 \(r=l+t_v-t_u\le a/4\)，\(d=D-l-t_v\ge1/2\)。每层各选一条这样的支路，所有所选端点都有正计数。按 CTL3 的行列因子相消，得到
\[
 \boxed{\quad
 \frac{z}{w2^{-k}}\prod_{j=1}^k
       \frac{l_j r_j}{a^2d_j}
 =\prod_{j=0}^k\frac{b_j}w .\quad}                                \tag{CTL9}
\]
这里 \(r_j\) 在乘积中指所选的右格拟合计数。每个支路因子至多 \(1/8\)，桥因子至少 \(1/2\)，故 \(z\ge w2^{k-1}\)，矛盾。于是 \(z>a^2w\)，证明 CTL2。

支路中常见的是中格有样本、两边都空。要在这些支路上减小拟合流量，只有左右都采到的支路能用反向变化相抵，其总容量受 \(M_j\) 限制。因此每层都能挑出一条小乘积支路，沿环的相消把全部层的限制施加到同一个稀有格。

## 5　两向散度共用同一常数

任意固定 \(m\) 下还能直接压低 JLW27 的常数。令 \(P\) 为同槽的真后验表，\(L_O=D(P/n\Vert Q/n)\) 依赖所见表 \(O\)，令 \(T_f=\sum_v Q_v f(Y_v)/n\) 对任一事先指定的有界可测函数 \(f\) 定义。则
\[
 \boxed{\begin{aligned}
 E_O\exp\{n(L_O+T_f-\log E_p e^f)\}&\le e^{n c_{m,n}},\\
 D(p\Vert\nu)+D(\nu\Vert p)&\le E_O L_O+D(\nu\Vert p)\le c_{m,n},\\
 c_{m,n}&=\frac{m-1}n\log\frac{n^n}{n!}\le m-1.
 \end{aligned}}                                                   \tag{CTL10}
\]
第一式还给整表上尾。第二式先把 \(P/n,Q/n\) 同时推到实际值再用数据处理，另一半用 Jensen 并对 \(f\) 取上确界。\(f\) 不随实得表选择。

**变分和排列。** 以 \(\mu\) 为单列边缘积，\(h=dp/d\mu\)，如开头假设。记 \(K_v=h(Y_v)\)，\(K'_v=K_v e^{f(Y_v)}\)。对任意正表 \(A\) 定义
\[
 C(A)=\max_{R}\exp\sum_v R_v\log(A_v/R_v),\qquad
 \operatorname{per}(A)=\sum_\sigma\prod_i A_{i,\sigma_2(i),\ldots,\sigma_m(i)} .
\]
最大值在各轴各槽和一的非负表上取，零项按连续延拓。和式中 \(\sigma\) 逐列走遍所有排列。用 \(Q\) 的单槽乘子相消，有
\[
 \sum_v R_v\log(K_v/R_v)=\log C(K)-nD(R/n\Vert Q/n),\quad
 \operatorname{per}(K)=C(K)\operatorname{per}(Q),\quad
 C(K')/C(K)\ge e^{n T_f}.                                        \tag{CTL11}
\]
若各锚独立按 \(Q\) 抽其余槽，全体其余轴同时无重复的概率就是 \(r=\operatorname{per}(Q)\)。给定无重复后的整组排列律正是真后验。故对独立抽取的联合 KL 为 \(-\log r\)，再拆出各锚边缘散度得 \(-\log r\ge n L_O\)。实得整表相对独立槽底 \(\mu^{\otimes n}\) 的密度为 \(\operatorname{per}(K)/(n!)^{m-1}\)。

**逐槽归一。** 对任何相对于同一 \(\mu\) 的正概率密度 \(g\)，令 \(G_v=g(Y_v)\)。则
\[
 \int C(G)\,d\mu^{\otimes n}\le n^{(m-1)n}.                       \tag{CTL12}
\]
只用 [NFC5–6](../physical-fractcover231/README.md) 的整组边。每格置 \(w_v=n^{1-m}\)，沿固定次序读 \(mn\) 个槽。读一槽 \(x\) 时，对每个含它的格将 \(g\) 按该格的读取次序拆成条件密度，取本次因子 \(g_{vx}\)。按读前 \(w_v\) 对含该槽的因子作加权平均得 \(z_x\)，在这些格令 \(w_v\leftarrow w_vg_{vx}/z_x\)。每个 \(z_x\) 对本槽给定此前值的单列底积分为一，总权保持为 \(n\)。终值 \(w_v^*=n^{1-m}G_v/\prod_{x\in v}z_x\)，故对任一可行 \(R\)
\[
 \sum_v R_v\log(G_v/R_v)=(m-1)n\log n+\sum_x\log z_x
                                 -nD(R/n\Vert w^*/n).
\]
取最大后积分即得 CTL12，未要求 \(g\) 自己的边缘等于各原底。

令 \(g=h e^f/E_p e^f\)，用 \(C(tA)=t^n C(A)\)，得到
\[
 E_O\frac{C(K')}{r C(K)}
  =\frac1{(n!)^{m-1}}\int C(K')\,d\mu^{\otimes n}
  \le e^{n c_{m,n}}(E_p e^f)^n.                                 \tag{CTL13}
\]
与 CTL11 及 \(-\log r\ge nL_O\) 合用，即证 CTL10。全程没有使用多维永久式的统一正下界。

## 6　固定批量的幂次

设 \(\delta\) 是各轴各槽和一的非负表多面体各顶点中最小的正坐标。顶点有限，\(\delta>0\)。两列时 \(\delta=1\)，因支撑中有环就能作交替的双向小扰动，无环时从叶节点逐条剥离只能得到排列矩阵。对 \(p(F)\le e^{-v}\)、\(v>0\) 有
\[
 \boxed{\quad
 \nu(F)\le\frac{\delta(2e^{c_{m,n}}-1)}
                   {n(e^{\delta v/n}-1)} .\quad}                 \tag{CTL14}
\]
两列特别得到 \((2e-1)/[n(e^{v/n}-1)]\)。

逐表写 \(Q=E_\pi V\)，\(V\) 为随机顶点。令 \(W=\sum_{Y_u\in F}V_u\)，则 \(E_\pi W=n T_F\)，且 \(W\) 或为零或至少为 \(\delta\)。按 \(e^{vW/n}\) 倾斜 \(\pi\) 得 \(\pi'\)，置 \(R=E_{\pi'}V\)。用随机核 \(V\mapsto V/n\) 得 \(D(R/n\Vert Q/n)\le D(\pi'\Vert\pi)\)。在 CTL11 的变分式中取此 \(R\) 及 \(f=v1_F\)，由割线斜率递增得
\[
 \left(\frac{C(K')}{C(K)}\right)^{1/n}
  \ge E_\pi e^{vW/n}\ge1+\frac{n T_F}{\delta}(e^{\delta v/n}-1).
\]
再用 CTL13、\(r\le1\)、Jensen 及 \(E_p e^f\le2\)。只用逐表存在的分解，积分时不需要可测选取顶点分解。

**两列固定 \(n\) 的指数 \(1/n\) 不能再增。** 对 \(n\ge2\) 取 \(n\) 对角格权一，循环前移一格的 \(n\) 个位置除 \(F\) 权 \(\epsilon\) 外也全为一，其余各格权 \(e^{-1/\epsilon^2}\)。以概率 \(n!/\Lambda^n\) 真样本恰各取一个对角格，该概率在 \(\epsilon\downarrow0\) 时有正下界。此时 CTL3 与二元熵界给补格总拟合计数 \(\tau=O_n(\epsilon^2)\)，无补格时直接取零。由行列和，前移格的拟合数 \(x_i\) 两两相差至多 \(\tau\)，对角拟合数 \(y_i\ge1-x_i-\tau\)。单槽因子相消给 \(\prod_i x_i=\epsilon\prod_i y_i\)。若 \(x_F\le\epsilon^{1/n}/4\)，则充分小的 \(\epsilon\) 使各 \(x_i<\epsilon^{1/n}/2,\ y_i>1/2\)，矛盾。故 \(\nu(F)\gtrsim_n p(F)^{1/n}\)。\(n=1\) 时 \(\nu=p\)。

## 7　两列达到最坏量级只需线性批量

由 CTL14，两列若 \(n=o(v)\) 就有 \(\nu(F)=o(1/v)\)。下面把 CTL2 中的对数因子消去。仍是事前指定的单格，\(\operatorname{osc}\log h=O(k)\)，并且
\[
 n\asymp k,\qquad p(F)\le2^{-k},\qquad
 \Pr\{T_F>1/(5120k),\ N_F=0\}\longrightarrow1.                   \tag{CTL15}
\]
做法是允许极少数层不符合 CTL4，并用跨层格绕过。常数较大只为简化比较。

保持 §2 的行列、支路、\(F\) 及 \(a\)，改取固定 \(w=2^{30}\)，把首尾两桥 \(B_0,B_k\) 的权都改成 \(kw\)。新增以下跨层格
\[
   (r_{i+1},s_h)\quad(0\le i<h\le k),\qquad
   d=h-i,\quad \lambda_{ih}=2^{-d},\quad
   N_{ih}^{\to},X_{ih}^{\to}\ \text{为真、拟合计数}.
\]
把桥和支路合称原格。原格加跨层格的权和为
\(\Lambda_0=(65k/16-1)w+\sum_{i<h}2^{i-h}\)。
取 \(n=\lfloor\Lambda_0\rfloor\)，则 \(3kw<n<5kw\)。剩余补格均分 \(\rho=2^{-524288k}\)，\(\Lambda=\Lambda_0+w2^{-k}+\rho\)。以下 \(U_j,V_j\) 分别记跨过第 \(j\) 层的真、拟合计数和，即对 \(i<j\le h\) 求和。

**允许少量异常层。** 以趋一概率真样本只落在原格和跨层格。给此事件，先独立取均值 \(b\lambda_e\) 的 Poisson 计数，再给总数为 \(n\)，其中 \(b=n/\Lambda_0\in(0.99,1]\)。给总数前下列各项的合计失败概率为 \(O(1/k)\)。
\[
\begin{aligned}
 &B_0,B_k\ge3kw/4,\qquad \sum_j U_j\le4k,\qquad
 \sum_j M_j\le2a^2wk,\\
 &\#\{1\le j\le k:B_j<3w/4\ \text{或 } |H_j|<w/2\ \text{或 } M_j>2a^2w\}
       \le k/2048,\\
 &Y'=\sum_{\text{原格}}\frac{N_e^2}{b\lambda_e}
         +\sum_{i<h}[(N_{ih}^{\to})^2+dN_{ih}^{\to}]\le4n.
\end{aligned}                                                     \tag{CTL16}
\]
给各层指示求过均值后，逐项用方差界。两端桥的均值至少 \(0.99kw\)。\(\sum_j U_j\) 的均值至多 \(2k\)、方差至多 \(6k\)，用 \(\sum d2^{-d}=2,\ \sum d^2 2^{-d}=6\)。\(\sum M_j\) 的均值至多 \(a^2wk\)，方差 \(O(k)\)，因为 \(w\) 已固定。各层失败指示独立，均值至多 \(3e^{-w/4096}<1/4096\)，沿用 §3，其中桥的指数可放至 \(1/64\)，\(e^{-2ba}(1-e^{-b})>9/16\)。
对均值 \(u\) 的 Poisson 数 \(Z\)，\(Z^2/u\) 的均值、方差为 \(1+u,4u+6+1/u\)。跨层项的均值至多 \((2+d)2^{-d}\)，二阶矩至多 \(C(1+d^2)2^{-d}\)，直接展开四阶阶乘矩即可。故 \(E Y'\le n+(3kw+k+1)+4k<3n\)，\(\operatorname{Var}Y'=O(k)\)。

总数落在 \(n\pm2\sqrt n\) 的概率至少 \(3/4\)，众数 \(n\) 的概率至少 \(c/\sqrt n\)。条件化后 CTL16 仍以趋一概率成立。由 \(\log x\le x\) 得 \(D(N/n\Vert p)\le\log(\Lambda/n)+Y'/n<5\)，故按 CTL5 仍有 \(\tau\le w/4096\)。把 CTL16 第二行的层以及 \(U_j>a^2w/4\) 的层标坏，坏层数
\[
                 q\le k/2048+16k/(a^2 w)\le k/1024 .
\]

**跨层格的费用。** 在 CTL8 的前缀中，每条跨层格在起点进入、终点退出，因而
\[
 |A_j+V_j-U_j-z|,\quad |C_j+V_j-U_j-z|\le\tau,\qquad
 b_j\ge B_j-z-2\tau-U_j .                                       \tag{CTL17}
\]
确实在外列 \(s_j\) 方程中再减去终点恰为 \(j\) 的跨层净增量，在外行 \(r_{j+1}\) 方程中再减去起点恰为 \(j\) 的净增量。两式相减时正好留下相邻两次跨层和之差。首尾桥直接由 \(s_0,r_0\) 得 \(b_j\ge B_j-z-\tau\)。

仍反设 \(z\le a^2w\)。按 §4，每层有
\[
 V_j+\sum_{i\in H_j}(l+t_v)\le z+2\tau+M_j+U_j .
\]
故 \(\sum_j V_j\le4a^2wk\)。好层右侧至多 \((15/4)a^2w\)，可选 \(l+t_v\le(15/2)a^2<a/4\) 的支路。好层的桥及首尾桥均有 \(b_j/\lambda_{B_j}\ge1/2\)。

按序取首尾桥和全部好层的桥。相邻选中桥 \(i<h\) 之间，若 \(h=i+1\) 且 \(h\) 层好，走该支路，否则走跨层格 \((r_{i+1},s_h)\)。每个跨越区间 \((i,h]\) 至少含一个坏层，所跨长度不超过坏层数的两倍。总共至多 \(q\) 次跨越，总长度至多 \(2q\)。由 \(x\le 2^{2x}\) 对 \(x\ge0\) 成立，
\[
 \prod_{\text{选中跨层格}} X_{ih}^{\to}2^d
 \le 2^{30q+2\sum V_j/w+2q}\le 2^{40k/1024}.
\]
在 CTL9 中只保留所选的环。左侧至多
\(2^k 8^{-(k-2q)}2^{40k/1024}\)，右侧至少 \(2^{-k-1}\)，对 \(k\ge2\) 矛盾。故 \(z>w/1024\)，由 \(n<5kw\) 得 CTL15。这里证明了两列达到 CTL1 所需的批量量级，未确定最佳倍率。

## 8　补充　整表任意倾斜并保留锚间总相关

第 232 轮独立反核稿给出了下列整表倾斜式，其原证沿列拆条件 KL。这里改用 CTL12 的逐槽归一，同时容许检验函数依赖槽号。令 \(u\) 为 \([n]\) 上均匀概率，\(q_O=Q/n\)，\(P_O\) 表示乱序整表的真律。真排列按锚逐行记成 \(\sigma=(\sigma_i)_i\)，令
\[
 T_O=\sum_i H(\sigma_i\mid O=o)-H(\sigma\mid O=o)\ge0,\qquad
 -\log\operatorname{per}(Q)=nL_O+T_O .                            \tag{CTL18}
\]
这正是 CTL11 之后拆联合散度时剩下的总相关。\(T_O\) 表示熵差，和前文的事件读数 \(T_F\) 不同。

对任意依赖整表、各轴边缘均为 \(u\) 的概率表 \(r_O\) 及预定有界函数 \(f(s,z)\)，设
\(Z_s=E_p e^{f(s,Y)},\ \bar Z=n^{-m}\sum_s Z_s\)，\(f_O(s)=f(s,Y_s)\)。则
\[
 E_{P_O}\exp n\left[L_O+T_O/n+\langle r_O,f_O\rangle
               -D(r_O\Vert q_O)-\log\bar Z\right]\le e^{n c_{m,n}}. \tag{CTL19}
\]
确实令 \(K'_s=K_s e^{f_O(s)}\)，在 CTL12 给每格初权 \(n^{1-m}Z_s/\bar Z\)，仍总和 \(n\)。逐格拆的是该格自己的归一密度 \(h(y)e^{f(s,y)}/Z_s\)。终值恰为 \(n^{1-m}K'_s/(\bar Z\prod_{x\in s}z_x)\)，故 CTL13 右边的 \(E_p e^f\) 换成 \(\bar Z\) 即可。变分下端改代 \(R=nr_O\)，再用 CTL18。

任取 \(\chi\ll P_O\)，按 \(O\sim\chi,\ S\sim r_O,\ Z=Y_S\) 取样。对 CTL19 用一次整表熵变分，再对 \(f\) 取上确界，得
\[
 \boxed{\displaystyle
 D(\mathcal L_\chi(S,Z)\Vert u^{\otimes m}\otimes p)+E_\chi[L_O+T_O/n]
 \le c_{m,n}+\frac1nD(\chi\Vert P_O)+E_\chi D(r_O\Vert q_O).}     \tag{CTL20}
\]
取 \(r_O=q_O,\ \chi=P_O\)，即在 CTL10 第二式的中项再加 \(E T_O/n\)。同取 \(r_O=q_O\)，在 CTL19 用 \(f=\lambda 1_F\) 并优化 \(\lambda\ge0\)，得对 \(p(F)<s\le1\)
\[
 P_O\{T_F\ge s\}\le
     \exp\{-n[D_{\rm Ber}(s\Vert p(F))-c_{m,n}]\}.               \tag{CTL21}
\]
这些式子不保证给定某张实得表后，值律对真律有有限 KL。无原子真律下，给定表的抽格律只支撑在有限个点上。

## 9　范围与复算

CTL1 的下端是一般正表的反例。没有把该联合律嵌入普通 Wilson 原作用，也未排除特殊几何下的更强尾界。CTL14 的固定批量指数只在两列证明最优。全篇用精确缩放，近似表可另接 JLW28。前件为 JLW27 的模型、NFC5–6 的逐槽归一和第 232 轮反核稿对整表倾斜的独立推导。未接入生产采样。

在项目根运行

    python3 -IB math_tools/handoffs/2026-12-15/physical-celltail232/check.py --lean

去掉末参数只用 Python 标准库。带该参数时读取已有 VerifiedCore 中的 Mathlib 4.32.0，亦可用环境变量 `VERIFIED_CORE` 指定目录。脚本不下载或改写库。独立有限检查如下。

| 范围 | 本次核验 |
|---|---|
| CTL2–9 | 5,694 个有理计数样本，2,017 组增长族参数。36 张小正表、180 条支路、462 次环相消。固定批量环另验 21 张 |
| CTL10–14 | 3,504 个根序列，按重数合并为 666 张乱序值表，11,322 组全排列，5,154 次逐槽归一 |
| CTL15–17 | 16 张跨层正表、56 个前缀、576 次绕行相消及 2,048 组线性批量参数 |
| CTL18–21 的整表输入 | 912 张未排序表、21,152 组全排列、7,488 次带不同初权的逐槽归一、2,736 个可行抽格律、30 组倾斜联合 KL |
| [Audit.lean](Audit.lean) | 40 条有限引理，含支路选择、环矛盾、异常层费用、熵差和倾斜代数。警告即错，逐名核对公理仅允许 `propext`、`Classical.choice`、`Quot.sound` |

图检验将宽度缩小并放大补格权，以检查带泄漏的守恒与相消，增长族的概率结论由正文证明。多列固定批量测试可用 \(1/(mn)!\) 作 \(\delta\) 下界，因顶点正支撑列线性无关，可取至多 \(mn\) 阶的零一可逆方阵，用行列式展开及 Cramer 法则。小表缩放与对数用双精度，公差见程序。Lean 未形式化概率极限、条件律构造或完整的熵变分。
