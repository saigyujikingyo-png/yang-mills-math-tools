# 第 148 轮 P2　从原场分部积分到两条热圆的六面期望差

2026-12-16。式号 DF。沿用 [F1–4、F7–41、F43–95、F110–112](../physical-force146/README.md) 与 [U1–4、U27–35、U45–49、U53–59、U68–69、U80、U86–96](../physical-uniform147/README.md)。以下给出一份待独立核查的解析证明。第 2–9 节处理无源导数，第 10 节处理局部比热和两条热圆的统计比较，第 11 节列反测与物理对照，第 12 节另证带绕时角源的导数，第 13 节加强无源短圆，第 14 节把反测加到 Wilson 场上，第 15 节处理长圆的缩短裸区间和大室，第 16 节给复算入口。

## 1　原积分与结论

在四维各向同性基本表示 \(SU(2)\) Wilson 积分上，每根正边取概率 Haar，反向读逆，实部为基本半迹。除第 12 节的扩展外均无源。空间三周期 \(N_i\)，时间周期 \(R\ge2\)，时间两格时正边仍按起点区分。令
\[
 V=N_1N_2N_3,\qquad S=\sum_p(1-\operatorname{Re}U_p),\qquad
 p_R(s)=(RV)^{-1}\log\int e^{-sS}dU,\qquad A_R=-p_R'.
\]
每点有六张正向面，导数在整组格数固定时取。\(\infty\) 表同一空间普通转移首根给的真空，\(1/\infty=0\)。\(c_{\rm vac}\) 取 F18、F67 的同一常数。

**逐点六面期望和温度差。** 对 \(\beta\le s\le 2\beta\)，空间 \(N_i\ge2\lceil(2\beta)^3\rceil\)，任意固定 \(\delta>0\)，充分大 \(\beta\) 后，同时对全部整数 \(R\ge2\) 和真空，有
\[
 \boxed{\quad
 s\left|A_R(s)-\frac9{2s}-\frac{c_{\rm vac}}{s^2}\right|
  \le C_\delta\beta^\delta
       \left(\frac1{\beta^{3/4}R^2}+\frac1{\beta^{3/2}}\right).
 \quad}                                                          \tag{DF1}
\]
四轴热力学压强两侧斜率的负值也有真空档。因而任意固定 \(0<\gamma<3/8\) 有
\[
 \boxed{\quad
 \sup_{\beta\le s\le 2\beta,\ 2\le R\le\beta^\gamma,\ R'\ge R}
                 sR^4 |A_R(s)-A_{R'}(s)|\longrightarrow0 .
 \quad}                                                          \tag{DF2}
\]
\(R'\) 可任意长或为真空。也可把较长圆换成四轴热力学读数。推断 DF2 的两项分别是 \(C_\delta\beta^\delta R^2/\beta^{3/4}\) 和 \(C_\delta\beta^\delta R^4/\beta^{3/2}\)。这使 [U3](../physical-uniform147/README.md) 的 \(5/16\) 开端升到普通热迹 F56 的 \(3/8\) 开端。等价地，取 F1 的同一真空减法，
\[
     \sup_{2\le R\le\beta^\gamma}
       \left|\frac{sR^3}{V}\partial_s\log K(R)\right|=o(1).
\]
上式对 \(s\) 及空间格数仍一致。每个比较均为两只原圆各自的期望。未把小时间圆上的场逐点复制到大圆。

**进一步的统一误差。** 第 13 节 DF62 将 DF1 的右端改为 \(C_\delta\beta^\delta(\beta^{-1}R^{-2}+\beta^{-3/2})\)，和 F87 的压强值误差同阶。因而当 \(R\ge\beta^\eta\)，任意固定 \(\eta>0\)，已能逐点识别 \(s^{-2}\) 项，DF3 的 \(n\) 上端在 \(R\ge s^{1/4}\) 即可取。这项加强与带源 DF57 分开。

对 F1 的有界 Lipschitz 绕时角源，另有 DF57，在同一 \(3/8\) 开端上按 \(sR^4\) 放大后，带源与无源的六面期望差也趋零。此处求导固定角源。DF1–3 不依赖这项扩展。

**局部作用和比热。** 每点改按 U92 的四分之一格胞权。沿 \(R\gtrsim s^{3/8}\) 的指定历史，U95 的上端可以从 \(n\le s^{3/2-\eta}\) 提到
\[
                         n\le s^{3-\eta}\qquad(\eta>0) .          \tag{DF3}
\]
保留 U95 的相对边界、读边数和下端条件。还有在两只热圆上都扣同一个真空近似值的条件高斯极限，以及 U96 的未差分余项从 \(s^{-3/2+\delta}\) 到 \(s^{-3+\delta}\) 的加强。只用 U2 而不使用本页第 2–9 节时，也能取 \(n\le s^{5/2-\eta}\)，见第 10 节。

**长圆上的共同裸参数。** DF76–81 另允许在任意固定格数的区间 \(I\subset[\beta,2\beta]\) 内共同均匀抽一次 \(s\)。当 \(R\ge\beta^{3/8}\)，区间长度 \(w\ge\beta^{-1/2+\xi}\)，\(0<\xi<1/2\)，各扣整盒真均值后，满足边界与读数条件的任意大室都有条件高斯极限。比较共用空间的两圆，在 \(w=1\) 时，两份**未作平移**的格胞和可耦合到以趋一概率相等，格胞数可到 \(R_{\min}\beta^{13/8-\eta}\)，相邻两圆则可到 \(R_{\min}^2\beta^{13/8-\eta}\)。这些长圆结论依赖裸区间平均。第 14 节与 DF82 给出保留全部绕时角分布的积模型，展示特定裸历史以及平均窗口端点仍有障碍。

**新的步骤。** F9 的截面比较允许每盒 \(O(q\log s)\) 的对数误差。这个量不能直接求导。这里在**原场**上随机取一个截面代表，连同归一化一起求导。点规变化只剩 \(O(q)\) 维的迹。再给低边坐标加独立高斯噪声作一次读数，留下完整截面作条件积分。一次径向分部消去共同的二次涨落，第二次分部用较短尺度的逆消去三次涨落的大部分。剩余三次式有较小的中心梯度，可以和 F22 的推前相对熵相配。若第二次分部省去，单靠高斯耦合会在长圆回到 \(\beta^{-5/4}\) 的误差。

## 2　工作盒及任意周期上的标架

只需证明 \(R\ge s^{1/4}\) 的有限圆。较短圆用 U2，因其长圆误差在这个区间由第一项吸收。以下以当前 \(s\) 为 F 的基准参数，记
\[
 \epsilon=s^{-1/2},\quad b=s^\theta,\quad
 u=2^{\lfloor\log_2(s^{3/8} b^{-300})\rfloor},\quad
 \tau=u^{-1},\quad h=\epsilon b^{30},\quad d=\epsilon b^{42},
 \quad L=\lceil s^3\rceil .                                      \tag{DF4}
\]
\(\theta>0\) 为充分小固定数。符号 \(\lesssim_b\) 隐去一个固定幂的 \(b\) 和常数。这个幂与 \(\theta\) 无关，常数和起用点可依赖它。用到吸收处均有严格的 \(s\) 幂余量，最后按 \(\delta\) 缩小 \(\theta\)。标架筛选沿用 F 的显式 \(b\) 次幂，在本节单独交代。

空间三边分成顶点数 \([L,3L]\) 的段。\(R<2L\) 时保留整条时间圆，\(R\ge2L\) 时也分成这样的开段。所得一只工作盒 \(Q\) 的顶点数记为 \(M\)，正边数为 \(E\)，\(M\le C s^{12}\)，\(E=4M+O(M/L)\)。\(S_Q\) 只计完整留在盒内的面。令
\[
 v(t)=t^3\min(t,R),\qquad q=M/v(u)+M/L,\qquad
 J=1+\log s+u/R,\qquad e=\epsilon^3 J^2 .                         \tag{DF5}
\]
四开轴时仍可用这些上端。有 \(u\le\epsilon^{-3/4}\)，\(J\le C\epsilon^{-1/4}\)，\(q/M\lesssim_b\epsilon^3 J\)，\(q u^4/M\le C J\)，\(s/L\le C\epsilon^4\)。下文 \({\rm negl}\) 比 \(s\) 的任一固定负幂小，按单盒使用。

### 2.1　标架事件

在原圆的边缘律下，除 \({\rm negl}\) 概率，每只**给定的**工作盒都有 F 第 2.1 节的后续图所需标架，尺度 \(u\)，边误差 \(Ch\)。具体地，\(u\le R\) 时用提升开盒，\(u>R\) 时用 F51 的整圆标架，后者允许各小空间盒不同的常值缝元。以下补出把 F37 用到任意空间周期、任意长时间和真开壁的理由。仅对单盒取并，不要求全格同时合格。

从 \(s_0=2^{\lfloor0.24\log_2 s\rfloor}\) 依 F6 分级到 \(u\)，各级比在 \([b,b^3]\)。第 \(j\) 级的 \(D=32s_j\)，上一尺度 \(t=s_{j-1}\)。沿用 F37 的闭块事件 \(\mathcal B_j,\mathcal E_j,\mathcal A_j\)。在 \(s_j>R\) 的级别要求 F51，在 \(s_j\le R\) 的级别用开提升。若 \(D>R/2\)，上一层的条件沿整个时间圆检查。\(D\le R/2\) 时仅用该闭块。每一首次失败事件 \(\mathcal A_j\) 在空间各法向反射下不变，\(D\le R/2\) 时对时间也不变。

**先在原空间做反射。** 沿一根长度 \(N\) 的空间轴，已有 \(a\) 个相邻 \(D\) 块同时插入，\(aD\le \lfloor N/2\rfloor\)。在末端点片反射，把这些插入全部复制，概率满足
\[
                   P_a^2\le P_{2a}.
\]
偶数周期直接把半圆的两端磁权各放一半，作核的 Hilbert–Schmidt Cauchy。奇数周期取 \((N-1)/2\) 步的两半，另有对面一普通步 \(T\)。令事件紧贴点片反射面，额外的一步留在对面的空白端。用半圆核 \(K_1,K_2\) 的内积 \(\operatorname{Tr} K_1 T K_2^*\) 作同一 Cauchy，因 \(T\succeq0\)。空白半圆的平方就是原分母。镜面共用边上的指标重复无影响。每轴从一个块倍增到占轴长的 \(1/4\) 至 \(1/2\)，再换轴重复。三个方向合计 \(m_1m_2m_3\) 个块，原单块概率至多整铺概率的 \(1/(m_1m_2m_3)\) 次方。这一步避开把各空间长度先向下取整后逐轴比较压强的损失。

保留这个闭空间长方体 \(B\) 乘整条时间圆，\(|B|\) 计空间顶点。若 \(D\le R/2\)，为了分摊随后开壁的费用，**先在未开壁的原空间上用 F40**。取 \(m=2\lfloor R/(2D)\rfloor,\ T'=mD\)，则在空间反射后
\[
 P_{\rm all}\le
 \left(\frac{Z^{\rm all}_{T'}}{Z_R^{T'/R}}\right)^{1/m}.
                                                                    \tag{DF6}
\]
若 \(D>R/2\)，置 \(T'=R,m=1\)，同式是等式。分子仍只在 \(B\) 上有事件，故需要同时处理其空间补集。分块开壁后，分子与分母分别上、下比较到 \(B\) 和补集的自由空间壁积分，所费在括号内为 \(O(s |B| T'/L)\)。补集由有界个各边 \(\gtrsim L\) 的长方体组成（可把各坐标的余段整根保留）。时间缩短时，其每点压强差有上端
\[
             C\{R^{-4}+s^{-3/2+\xi}+s/L\},                       \tag{DF7}
\]
其中 \(\xi>0\) 可任意固定。确实开空间盒可与同大小周期盒比较，也可先将每轴开段复制有界次再封成周期，各次只付 \(Cs/L\)。由 F79、F87，\(T'\in[R/2,R]\)、\(R\ge s^{1/4}\)，得 DF7。时间未变时补集完全约去。式中 \(\xi\) 可取 \(\theta\)，且 \(D^4 R^{-4}\le1\) 在缩短时间时成立。

**整铺的内部费用。** 对 \(B\) 内的分子按 F 第 7.1–7.2 节切大盒，端点差一排的余块舍去。若 \(T'\ge 2L\)，时间也切成 \([L,3L]\) 的开段，内切位置取 \(D\) 的倍数。这时 \(D\le R/2\)，舍去切口两侧不完整的闭块，仍能保留相间的
\[
                     \asymp M/[D^3\min(D,R)]
\]
个块。任一长度 \(10t\) 的小盒仍能按 F 第 7.1 节跨共面合并标架。在四开轴的大盒上，F8、F10–16 的端点论证逐轴相同，F35 用无绕行的四维自由项，离真壁 \(t^2+2\) 层仍付 \(O(M(t^2+\log s)/L)\)。可把四壁补周期再作懒游走，长度 \(\le t^2\) 的路无绕行。F62 的有限传播比较也只多同阶真壁。体积上端 \(Cs^{12}\) 仍允许 F9 的 \(s^{-40}\) 球及 F29 任意幂余量。保留时间圆时用 F35 的零角上端。分母的自由空间盒可直接用 F79、F87 下端，按 DF7 前的复制论证。也可在空间各轴平铺任意多份，删去跨盒面，一步得到同一下端，毋须为分母另选图。

为核对 F37 的幂次，记 \(v_D=D^3\min(D,R)\)。在初始图 \(v_D b^{30}/s\le C b^{42}s^{-0.04}\)。在 \(t\le R\) 的后续图用 F68，
\[
 v_D b^{220}(s^{-3/2}+s^{-3}t^4+s^{-1}t^{-2})
 \le C b^{232}(u^4 s^{-3/2}+u^8 s^{-3}+u^2/s)=o(1).
\]
若 \(t\le R\) 而 \(T'<R\)，则 \(T'\ge D\gg t\)。若 \(t\le R\) 但 \(D>R/2\)，则 \(T'=R\)，在 F35 粗式取零角，保留同一 \(H_R(0)/R\)。

在 \(t>R\) 时只作空间反射。这里重新核对 F95 的内部误差，避免把 F 第 13 节为最终压强选择的时间门槛当成局部条件。\(R\ge s^{1/4}\)、\(u\le s^{3/8} b^{-300}\) 给
\[
 \begin{split}
 J_t=1+\log s+t/R&\lesssim s^{1/8},\qquad
       \epsilon^2 t^2 J_t\lesssim s^{-1/8},\\
 \epsilon^4 J_t^3&\lesssim s^{-13/8},\qquad
       \epsilon^6t^4\le s^{-3/2} b^{-1200}.
 \end{split}
\]
因此高坐标余项用 F72 即够。行列式用 F13 的添行法，额外的 \(\epsilon^2 d^4t^4\) 也已包括。二阶系数用 F 第 14.3 节 F93–94，取 \(\sigma=b^{25}s^{-1/4}\)，有 \(\sigma R\ge b^{25}\)，传播长度 \(\lceil b/\sigma\rceil=o(R)\)，\(q_t/M=1/(Rt^3)+1/L\lesssim\sigma^4\)，\(\sigma^2\gg h+d\)。故 F75–77 的质量比较、F93 的低秩分离及 F94 的点逆替换均适用，\(\Xi'=R^{-2}+\epsilon\lesssim\epsilon\)。合并的每点高坐标费用仍是 \(O(b^{220}s^{-3/2})\)，乘 \(v_D\le C b^{12}u^4\) 后为 \(o(1)\)。这里未要求 \(t/R\) 大于某个正幂。

各段的 \(v_D/v(t)\le C b^{12}\)，DF7、切壁、取整、图数与低维体积统一在每个保留块 \(O(b^{14})\) 内。跨到整圆的确定性小曲率标架用 F 第 13.1 节。其 \(r_2\) 两个候选均至少容纳 \(u\)，因 \(s^{1/4}\le R<u\) 时 \((sR)^{1/3},(s^3/R)^{1/7}\ge s^{3/8}\)。开提升用 F 第 11.2 节。

因而 F38–39 的二选一原样成立。在每只大盒固定图、低坐标和 F17 的无源高坐标律。若至少一半保留块的均值曲率平方超过 \(\epsilon^2 b^{38}\)，F36 保留的作用项给每块 \(c b^{38}\)。其余情形至少一半保留块各有一个带号边坐标偏离条件均值 \(\gtrsim\epsilon b^{19}\)，由 F17、F38 下的分离逆界和对选择取并也给 \(c b^{38}\)。当 \(s_j>R\) 用 F51 的不同原面估计，无须把时间覆盖的副本计入范数。若 \(s_j\le R\) 但 \(D>R/2\)，提升重数至多固定常数。代入 DF6，取回空间各次方根后单块失败概率 \(\le e^{-c b^{38}}\)。初始坏面用 F41。每块的递推只取多项式个子块的并，级数有依赖 \(\theta\) 的固定上端，证得所需单盒事件。

### 2.2　选曲率更小的中心

先按 F 第 2.1 节和 F51 记录局部过渡值，记录数至多 \(\exp(Cq\log s)\)。每份非空记录取一份真场 \(U'\)。同记录场经点规后距 \(U'\) 逐边至多 \(Ch\)。在 \(u\le R\) 时，时间帽宽可取 \(u\) 的小固定倍，支撑连同邻面提升到单一弧内。交片的不同提升分别计。在 \(u>R\) 时取纯空间帽，另记各时间缝元，按 F51 后的覆盖论证。各局部标架在相应邻域给一份平坦边场 \(V_i\)，距 \(U'\) 逐边至多 \(Ch\)。含整圆时 \(V_i\) 在原格上单值，由 F51 的端点条件得到，可以有任意时间绕行。

取有界交叠的非负帽 \(\eta_i\)，和为一，逐边差 \(\le C/u\)，支撑连同一层邻面仍在对应局部盒中。对正边 \(e=xy\)，令
\[
 U^0_e=\frac{\sum_i \eta_i(x)V_{i,e}}
             {|\sum_i\eta_i(x)V_{i,e}|}.
\]
不论正反向只定义一份，反向读逆。于是
\[
   \|U'-U^0\|_\infty\le Ch,\qquad
   \max_p |1-U_p^0|\le C(h/u+h^2),\qquad
                   \|B_0D_0\|\le C h/u.                          \tag{DF8}
\]
证明第二式，在每面四条边上把权统一到该面一点。权差的和为零，每条边变化至多 \(Ch/u\)。共同权下各边的四元数平均模长为 \(1+O(h^2)\)，因为参与的单位四元数两两差 \(O(h)\)。四边积的一阶展开与先对平坦四边积取平均只差 \(O(h^2)\)，反向取四元数共轭仍为实线性。后者恒为一。末式由 F10 第一行和 \(uh=o(1)\)。此处 \(B_0\) 为面差 \(F\) 的左速度导数，\(D_0\) 为点规生成元。若仅保留 \(O(h)\) 的面差，下面 DF23 对点规投影的能量估计会缺一份 \(u\)。

在每个 \(U^0\) 上取 F7 的 \(P,H,\mathcal S\)。具体地 \(P\) 是 \(\Delta_0=D_0^*D_0\) 上 \(\lambda\ge4\tau^2\) 的点正交列基，\(H=D_0P(P^*\Delta_0P)^{-1/2}\)，\(\mathcal S=\ker H^*\)。置
\[
  U(a)=\exp(a)U^0,\quad B(a)=W(a)^{-1}D_{U(a)},\quad
  N_a=H^*B(a)P,\qquad w(a)=\det W(a)\,|\det N_a|.
\]
\(W\) 为逐边指数在左速度 \(\dot U U^{-1}\) 下的导数。这里的 \(B(a)\) 是 F15 的 \(V_a\)，与面导数 \(B_U\) 区分。因 \(U^0\) 仍有 \(Ch\) 局部标架，F8 和其后的规变收缩给每个合格场一个内区代表
\[
                     a\in\mathcal S,\qquad \|a\|_\infty<d/8 .
\]
这里可将 F9 的 \(d/4\) 缩为 \(d/8\)，因 \(b^3 h=o(d)\)。全图取 \(\|a\|_\infty<d\)。\(B(a)=D_0+O(d)\)，\(\|N_a^{-1}\|\le u\)，\(p=3M-\dim P\le C q\)。第 3 节将这批图并到一份测度里。

## 3　截面重数的导数

本节保留 \(Q\) 的全部原边。点规群元记 \(g\)，群体积常数 \(\nu=2\pi^2\)，\(dg\) 为概率 Haar。对第 \(j\) 张图令 \(a=a_j(g,U)\) 为 \(g\cdot U\) 相对该中心的逐边主值对数。取光滑 \(0\le\chi(a)\le1\)，于 \(\|a\|_\infty\le d/6\) 取一，于 \(\|a\|_\infty\ge3d/4\) 取零，且
\[
                   |\partial_v\chi|\le C\|v\|_\infty/d .
\]
例如对边模的 \(2\lceil 4\log(4M)\rceil\) 范数再作光滑一元截断。选整数 \(k_0=\lceil C_0 q\log s\rceil\)，令
\[
 I_j(U)=\nu^M\int dg\ \delta_0(H^*a)\,|\det N_a|\,\chi(a)^{k_0},
 \quad I=\sum_j I_j,\quad \lambda=\exp(-C_1 q\log s).
                                                                    \tag{DF9}
\]
其中 \(\delta_0\) 是 \(\dim P\) 维的单位点质量。可用光滑逼近取极限，因在支撑的稍大邻域内 \(N_a\) 可逆，局部可把 \(H^*a\) 作为坐标。紧支撑和有限份坐标给光滑性。每份 \(I_j\) 均规不变。对非负规不变 \(\Phi\)，按原边先积分，有
\[
    \int \Phi(U) I_j(U)\,dU
      =\nu^{M-E}\int_{\mathcal S}\Phi(U(a))\,w(a)\,\chi(a)^{k_0}da .
                                                                    \tag{DF10}
\]
右边在本图支撑内取。以下还用 \(I_{\rm raw}\)，把每份截断换成 \(\|a\|_\infty<d\) 的指标后求和。

**重数和归一化。** 有
\[
    I_{\rm raw}\le e^{Cq\log s}\quad\hbox{处处},\qquad
    I\ge e^{-Cq\log s}\quad\hbox{在合格场上}.                       \tag{DF11}
\]
下端用 F9 的内区局部逆，固定 \(P^\perp\) 坐标在 \(s^{-45}\) 球，实际高维导数与 \(N_a\) 的行列式比有常数上端和下端。全小片上 \(\chi=1\)。只须支付 \(p\) 维体积。上端亦可用 [U45](../physical-uniform147/README.md) 的粗版本。对同图的规变按间距 \(\asymp u\) 的点网值分组，精度 \(d\)，图数与总组数至多 \(e^{Cq\log s}\)。对组内任一固定 \(g_0\)，写 \(g=\exp\psi\,g_0\)，则 \(\|\psi\|_\infty\le Cud,\ \|D_0\psi\|_\infty\le Cd\)，由相邻群元差和从网点沿路搬运。此二约束的凸交上，固定低点坐标，高点坐标到 \(H^*a\) 的导数右乘 \(N_0^{-1}\) 后距一 \(O(ud)\)。这是 F9 的 \(D_0 W_{\rm pt}=W_{{\rm pt},x}D_0+O(d)\)，\(W_{\rm pt}\) 为点指数的导数。故单射。点 Haar 雅可比乘 \(|\det N_a|\) 再除实际高维导数行列式，等于
\[
 \left|\det W_{\rm pt}\right|
       \big/
 \left|\det(N_a^{-1}H^*B(a) W_{\rm pt}P)\right|.
\]
在 \([P,P^\perp]\) 坐标先左乘以 \(I+P N_a^{-1} H^*B(a)P^\perp(P^\perp)^*\)，行列式为一，改后左上块恰为分母阵，整阵距一 \(O(ud)\)。比值是 \(p\) 维 Schur 补的绝对行列式，至多 \(C^p\)。低坐标体积至多 \(e^{Cp\log s}\)，证得 DF11。以下 \(C_1\) 取得比下端指数充分大，使合格场上 \(1-I/(I+\lambda)={\rm negl}\)。

**沿原边变化的导数。** 对任意原边左速度 \(v\)，逐场有
\[
  |\partial_v \log(I+\lambda)|
      \lesssim_b q\,\|v\|_\infty/d .                              \tag{DF12}
\]
先固定一张图，给点规变量加速度 \(z\)，在点群上为 \(\dot g=z g\)。边对数总速度为 \(v_a+B(a)z\)，其中 \(v_a=W^{-1}\operatorname{Ad}_{g_x}v\)。取 F8 的
\[
 \mathcal L=\chi_0(\Delta_0/\tau^2)\Delta_0^+D_0^*,\qquad
 z=-\mathcal L\{v_a+(B(a)-D_0)z\}.
\]
\(\chi_0\) 在 \([0,1]\) 为零，在 \([4,\infty)\) 为一，在中间光滑取 \([0,1]\) 内值。由 F8，
\[
 H^*(v_a+B(a)z)=0,\quad
 \tau\|z\|_\infty+\|D_0z\|_\infty+\|v_a+B(a)z\|_\infty
                   \le C b^3\|v\|_\infty.                         \tag{DF13}
\]
在二范中 \(\|\mathcal L\|\le u\)，两种范数的逆均由小扰动级数得到。用添加的点规方向分部，则求 \(I_j\) 的导数时可同时沿这两种速度求导，再加点群散度。因 DF13，点质量本身的导数为零。

令 \(\partial_g z\) 在点群速度 \(\xi g\) 中求，写 \(K=\partial_g z+\operatorname{ad}_z\)。固定 \(\xi\) 的右不变场与总速度交换后，取总速度在前的括号得到点速度 \(-K\xi\)。因总速度在整个邻域都保持 \(H^*a\)，所以沿总速度有
\[
 \dot N_a=-H^*B(a)K P,\qquad
 \frac{d}{dt}\log|\det N_a|+\operatorname{div}_g z
         =\operatorname{Tr}[(I-PN_a^{-1}H^*B(a))K].               \tag{DF14}
\]
后者用 \(\operatorname{Tr}\operatorname{ad}_z=0\)。括号内投影 \(\Pi_-\) 的秩为 \(p\)，范数有界，因 \(H^*B(a)P^\perp=O(d)\)。更重要的是，对其像中 \(\xi\)，\(H^*D_0\xi=O(d)\|\xi\|\)，而 \(D_0P^\perp\) 的范数至多 \(2\tau\)，故
\[
                  \|B(a)\xi\|\le C\tau\|\xi\|.
\]
在这样的 \(\xi\) 上微分 DF13 之前的方程。\(v_a\) 的导数二范至多 \(C\|v\|_\infty\|\xi\|\)，\(B(a)\) 的导数作用到 \(z\) 至多 \(C\|z\|_\infty\|B(a)\xi\|\)，由逐边局部性。于是 \(\|K\Pi_-\|\le C u b^3\|v\|_\infty\)。在迹内循环给 DF14 上端 \(C p u b^3\|v\|_\infty\)。若在所有方向上先取 \(\|\partial_g z\|\)，此处会多一份 \(u\)。

截断自身微分的绝对值求和至多
\[
  C k_0 b^3 \|v\|_\infty d^{-1}
           I^{1-1/k_0} I_{\rm raw}^{1/k_0}.
\]
这是对所有图和规变一起用 Hölder。除 \(I+\lambda\)，末两项贡献至多 \((I_{\rm raw}/\lambda)^{1/k_0}\le C\)，得 DF12。还得到一种适用于**选中图自身截断**的读法。若每个代表给一个可能依赖图和额外读数的截面方向 \(v_j\)，\(\|v_j\|_\infty\le d b^C\)，则
\[
  E_{\rm rep}\left|d\log(\chi^{k_0})[v_j]\right|\lesssim_b q .       \tag{DF15}
\]
这里 \(E_{\rm rep}\) 指先以原律乘 \(I/(I+\lambda)\) 再归一，后按 DF9 的贡献选图与规变。实际证明在原律逐场把分子绝对值按上一式求和，除 \(I+\lambda\)，再积分。总归一因子 \(1-{\rm negl}\) 由第 2 节和 DF11 保证。DF15 并未在固定图、固定读数下作同一断言。

## 4　原场边缘律与带噪声的低坐标

设工作盒外的边全积分掉。把纯外部权归一为概率，余下跨盒权的平均记为 \(r(U)\)。盒内边缘的未归一密度是 \(e^{-s S_Q}r\)。\(r\) 规不变，因为任何盒内点规可延拓到全场再对外边换元。逐边导数给
\[
  -CsM/L\le\log r\le0,\qquad
     |d\log r[v]|\le CsM \|v\|_\infty/L .                         \tag{DF16}
\]
把 \(I/(I+\lambda)\) 乘进该密度，所得积分记为 \(Z_{\rm rep}\)。对盒内作用的均值，这一步每点只改变 \({\rm negl}\)，因作用有固定的逐面上端。写
\[
 p^{\,Q}(s)=p_0(s)+c_{\rm vac}/s+
          {\bf1}_{Q\ {\rm 保留时间圆}}\,H_R(0)/R
\]
如 F2。由 DF11、DF16 和第 2.1 节分母的平铺论证，
\[
            \log Z_{\rm rep}\ge M p^{\,Q}(s)-C_b M e .             \tag{DF17}
\]
此处及下文 \(C_b\) 表至多 \(C b^C\)。用 F79、F87 时可取任意小的损失，例如 \(\xi=\theta\)。四开轴的平铺沿四轴一起做，最后使时间趋于无穷。

在图上令 \(T_1,T_2\) 是 F12 前的高低边列，即在 \(\mathcal S\) 上按 \(B_0\) 的右奇异值 \(\ge2\tau\) 和其余两组分开。令 \(T=[T_1,T_2]\)，\(l=\dim\mathcal S=3(E-M)+p\)，\(l_2=\dim T_2=O(q)\)。取 DF10 给出的代表 \(a\) 后，再读一次
\[
               z=T_2^*a+\epsilon u\,G_2,\qquad
                      G_2\sim N(0,I_{l_2})                       \tag{DF18}
\]
独立。若 \(l_2=0\) 按空读数。固定图 \(j\) 和实读数 \(z\)，条件密度在完整截面上正比于
\[
        e^{-s S_Q(a)}w(a)\,
        \frac{r(U(a))\chi(a)^{k_0}}{I(U(a))+\lambda}
               \exp[-\|T_2^*a-z\|^2/(2\epsilon^2u^2)].             \tag{DF19}
\]
未归一积分 \(Z_{j,z}\) 还乘 \(\nu^{M-E}(2\pi\epsilon^2 u^2)^{-l_2/2}\)。记 \(E_c\) 为条件期望，外层和全部变量的期望记 \(\mathbb E\)。对 \((j,z)\) 用离散熵加按图条件的微分熵，有
\[
 \log Z_{\rm rep}=\mathbb E\log Z_{j,z}+H(j,z),\qquad
 H(j,z)\le Cq\log s,\qquad
 \mathbb E \frac{\|T_2^*(a-E_c a)\|^2}{\epsilon^2 u^2}\le Cq .       \tag{DF20}
\]
熵上端因图数以及每坐标的二阶矩有多项式上端，逐个与一维高斯比较即得。卷积高斯核有界又给有限熵的下端。最后一式用条件均值误差至多直接取 \(z\) 的误差，DF18 给每个低坐标一份。若将 \(T_2^*a\) 精确固定，后面的第二次分部就会遇到硬边谱投影在最大范数下的损失。

以 \(a_*=E_c a\) 为中心，\(F_*=F(U(a_*))\) 用 F7 的两条对角路之差，\(S_Q=\|F\|^2/2\)。取
\[
 \begin{split}
  K^2 &= T^* W_*^* B_*^* B_* W_* T+
                \tau^2 T^*T_2T_2^*T,\qquad
  L_1=T K^{-1},\quad C=L_1 L_1^*,\\
  a&=a_*+\epsilon L_1 y,\qquad x=L_1 y .
 \end{split}
\]
\(K\) 为正根，\(B_*=B_{U(a_*)}\) 仍表示面导数。这里 \(L_1,C\) 已经包括带噪声的低坐标，F12 的纯高协方差另记为 \(C_{\rm hi}\)。\(E_c y=0,\ \|x\|_\infty\le 2 b^{42}\)。\(a_*\) 只作给定 \(j,z\) 的固定中心。未对它求导。

## 5　两份协方差及三次张量

### 5.1　完整截面和短逆

为避免与协方差 \(C\) 混淆，以下以 \(\lesssim\) 表固定常数上端。设 \(G_0=B_0^* B_0+D_0D_0^*\)，\(\mathcal A_0\) 同 F10，\(R_0=(\mathcal A_0+\tau^2)^{-1}\)。有
\[
 \|L_1\|\lesssim u,\quad C\preceq {\rm const}\, R_0,\quad
 \max_i C_{ii}\lesssim1,\quad \operatorname{Tr} C^2\lesssim MJ,\quad
 \|C-C_{\rm hi}\|_1\lesssim q u^2.                                 \tag{DF21}
\]
下标一为迹范数。确实在 \(T\) 坐标，\(B_0^*B_0\) 的压缩按两组分块，加低块 \(\tau^2\) 后控制 \(\tau^2 I\)。扰动 \(B_*W_*-B_0=O(d)\) 可吸收。又在 \(\mathcal S\) 上 \(\|D_0^* v\|\le 2\tau\|v\|\)，由 F10–12 得前四式。块逆差 \(C-C_{\rm hi}\) 非负，秩至多 \(l_2\)，范数 \(O(u^2)\)。同一 Schur 补还给 \(\det K\ge \tau^{l_2}\det K_{\rm hi}\)，因消去高块后的 Gram 低块仍含 \(\tau^2 I\)。由 F13、F35、F 第 11.1 节和 \(u^4\le\epsilon^{-3}\)，
\[
 \log(\det K/w(a_*))
 \ge M(3\int_\xi\omega-{\bf1}_{Q\ {\rm 保留时间圆}} H_R(0)/R)
                 -\tfrac1{32}s\|F_*\|^2-C_b M e .                 \tag{DF22}
\]
这里只取 F35 零角粗下端。F13 的新费用为 \(M\epsilon^2(d^2J+d^4u^4)\lesssim_b M e\)。\(q\log s\) 和真壁项也在此量内。F13 中系数 \(1/32\) 可在添行法中预先缩小。

为了使第二次分部的方向受逐边控制，取 \(\sigma=b^{25}\sqrt\epsilon\)，
\[
 P_0=I-D_0\mathcal L,\quad Q_m=(G_0+\sigma^2)^{-1},\quad
 C_s=P_0 Q_m P_0,\quad B_s=K T^* C_s T K,\quad W_s=I-B_s .
\]
本节 \(C_s\) 是短逆，与 F27 的压缩逆不同。\(\mathcal L\) 同 DF13。\(P_0\) 自伴、范数至多一、像含于 \(\mathcal S\)。以下是第二次分部所需的三种控制，
\[
 \boxed{\quad
 L_1 B_s L_1^*=C_s,\qquad
 \|C_s\|_{\infty\to\infty}\lesssim_b\epsilon^{-1},\quad
 0\preceq B_s\preceq {\rm const}\,I,\quad
 \|C-C_s\|_1\lesssim_b M\epsilon J .
 \quad}                                                          \tag{DF23}
\]
第一式由像空间。最大范数由 F8 与带质量逆得。具体地 \(G_0-\mathcal A_0\) 的块行绝对和 \(O(h)\) 由 F10，\((\mathcal A_0+\sigma^2)^{-1}\) 按标量步路支配，块行和 \(\le1/\sigma^2\)。\(h=o(\sigma^2)\) 允许逆差级数，\(P_0\) 的两次作用只乘 \(O(b^6)\)。

为得 \(B_s\) 算子界，直接比较能量
\[
 \|K T^* P_0 v\|
 \lesssim\|B_0 v\|+
             (\|B_0D_0\| u+d+\tau)\|v\|
 \lesssim \|(G_0+\sigma^2)^{1/2}v\|.
\]
末步用 DF8。代 \(v=Q_m^{1/2}w\) 即可。仅有 \(\|B_0D_0\|\lesssim h\) 时 \(hu/\sigma\) 可以很大，不能由最大范数或秩直接推出这一步。

为得迹范数，用 F26 的
\[
 \Pi=I-D_0(\Delta_0+\sigma^2)^{-1}D_0^*,\quad C_m=\Pi Q_m\Pi .
\]
其证明只需 \(q/\sigma^4\lesssim MJ,\ \sigma\ge\tau\)，及 F27 的三份 Schatten 界，给
\(\|C_{\rm hi}-C_m\|_1\lesssim M J(d+h+\sigma^2)\)。具体地将 \((B_*W_*T_1)^*(B_*W_*T_1)\) 回到中心用一阶矩阵的逆差及两份 HS 范数，付 \(M d\sqrt J\)。加质量、恢复低块再添 \(D_0D_0^*\) 的压缩付 \(M J\sigma^2+q/\sigma^2\)。F27 沿点规正交补去压缩付 \(M J h\)，正交投影换成 \(\Pi\) 的 HS 差至多 \({\rm const}\sqrt{q+M\sigma^4J}\)。同一上端也控制 \(P_0-\Pi\)，因为过渡带仅 \(O(q)\) 秩。乘 \(\|Q_m\|_{\rm HS}\lesssim\sqrt{MJ}\) 后结合 DF21 得 DF23。特别
\[
       \operatorname{Tr}(W_s^2 L_1^*L_1)\lesssim_b M\epsilon J .
                                                                    \tag{DF24}
\]
事实上 \(L_1 W_s L_1^*=C-C_s\)，左边是 \(\|L_1W_s\|_{\rm HS}^2\)。**此处不能仅凭带符号迹范数和 \(B_s\) 有界作结论。** 下面给出所用的单向分解。

在边空间令
\[
 C_a=T(K^2+\sigma^2 I)^{-1}T^*,\qquad
 C_g=T[T^*(G_0+\sigma^2)T]^{-1}T^*,\qquad
 C_p=P_{\mathcal S}Q_mP_{\mathcal S}.
\]
每一份在 \(y\) 坐标中的阵为 \(\mathcal B(X)=KT^*XTK\)。把 \(C\to C_a\to C_g\to C_p\to C_s\) 的各段分别估计 \(\|L_1\mathcal B(\Delta X)\|_{\rm HS}^2\)。四段均有 \(\|\mathcal B(\Delta X)\|\lesssim1\)，对 \(C_p\) 用 DF23 的能量证明，因硬截止的点逆二范仍 \(\le u\)。

* \(C-C_a\succeq0\)，迹至多 \(\sigma^2\operatorname{Tr} C^2\)。对正段 \(\mathcal B(\Delta X)^2\preceq {\rm const}\,\mathcal B(\Delta X)\)，故费用至多常数乘该迹。
* \(C_a\) 与 \(C_g\) 的逆二次型相对差为 \(O(d/\sigma+\tau^2/\sigma^2)\)。这是两组一阶矩阵差 \(O(d)\) 及两个低块各至多 \(4\tau^2\)。所以 \(\|\mathcal B(C_a-C_g)\|\lesssim d/\sigma+\tau^2/\sigma^2\)。平方乘 \(\operatorname{Tr}C\lesssim M\) 至多 \(C_b M\epsilon\)，因 \(u\asymp\epsilon^{-3/4}b^{-300}\)。
* \(C_p-C_g\succeq0\)，由压缩逆的变分公式。正段的迹由刚才 F27 那一步单独给出，至多 \({\rm const}\, M J h\)。
* \(C_s-C_p\) 秩 \(O(q)\)，费用 \(\lesssim q u^2\)，因为 \(\|L_1\|\lesssim u\)。

四份平方和乘四得 DF24。一般的 \(L_1 W L_1^*\) 在两侧都可能把同一个非对角块缩小，不能拿它的迹范数直接代替 \(\|L_1W\|_{\rm HS}^2\)，见第 11 节。

### 5.2　多项式及平坦归一

所有导数在 \(a_*\) 取。沿用 F18 的记法，把高斯维数换成 \(l\)，\(g\sim\gamma=N(0,I_l)\)，令
\[
 \begin{split}
 Q_F(y)&=\tfrac12\langle F_*,F''[x,x]\rangle,\qquad
 P_3(y)=S_Q^{(3)}[x^3]/6,\qquad
 J_4(y)=\tfrac12(\log w)''[x,x]-S_Q^{(4)}[x^4]/24,\\
 B(y)&=(\nabla P_3(y)-E_\gamma\nabla P_3(g))/3,\qquad
 J_3(y)=\|B(y)\|^2+\|B'(y)\|_{\rm HS}^2,\\
 c_Q&=M^{-1} E_\gamma(J_4+J_3/2),\qquad
             f=\|F_*\|/\sqrt M .
 \end{split}                                                       \tag{DF25}
\]
从现在起 \(B(y)\) 是三次式给出的中心化二次向量，点规导数仍按 DF9 前的边对数变量标记。两份需要的校准为
\[
       |c_Q-c_{\rm vac}|\lesssim_b\epsilon J^2,\qquad
                  |E_\gamma Q_F|/M\lesssim_b\sqrt{\epsilon J}\,f .
                                                                    \tag{DF26}
\]
给出与 F 第 11–14 节逐项对照。先用 \(C_{\rm hi}\)。当 \(R\ge u\) 时用 F62，保留时间圆与四开轴都能用 F 第 11.4 节的 \(\sigma=b^{25}\sqrt\epsilon\)，\(n=\lceil b/\sigma\rceil=o(\min(u,R))\)。当 \(s^{1/4}\le R<u\)，F 第 14.3 节的 \(\Xi'=R^{-2}+\epsilon\le2\epsilon\)。此处只需较粗的 DF26。直接从上面的 \(C_{\rm hi}\to C_m\) 迹界和 F32 的同面二边压缩就给三次张量费用 \(C_b M\epsilon J^2\)。四次项和体积二次项付 \(C_b M\epsilon J\)。点逆 \(Z_*\to Z_0\) 用 F26 的 \(d\sqrt{MJ}\) HS 差，\(Z_0\to Z_m\) 在 \(C_m\) 换好后用 F65–66。其迹范数差由 F73 逐段求和至多 \(C_b M\sigma^2 J\)，F63–64 仅需 \(1/\sigma\le R,\ h=o(\sigma^2)\)。\(Z_0\) 的列界可用 F 第 12.3 节的梯度行界。也可对 \(Z_0\) 用 \(\sqrt J\) 的列粗界，配 F66 在 DF26 内仍有余量。

用 F29 的多项式到传播距离 \(10n\)，按 F30 换到 \(80n\) 周期小盒，局部标架边误差 \(Ch\)。真壁费用每点至多 \(O((n/L)(1+\sigma^{-2}))\)。平坦参考用 F67，取参考周期 \(\asymp\min(u,R)\)。平方逆在小盒只损失对数。\(Q_F\) 只比较邻项，邻项平方和由有界条目与迹范数控制，平坦色共轭给 \(E_\gamma F''[x,x]\) 为实四元数，而 \(F_*\) 与两路之和垂直，故得第二式。最后把 \(C_{\rm hi}\) 改成 \(C\)，DF21 付 \(O(q u^2)\) 的迹范数。F32 三根收缩时另乘 \(O(J)\)，因同面二边的 \(R_0\otimes R_0\) 压缩行和由 F11 的平方逆对角控制。体积二次项只乘 F15 的二次型范数。故 DF26 在完整截面成立。

### 5.3　高斯配对和本节所需的导数矩

写 \(P_3(v)=t(v,v,v)\)，\(t_{ijk}\) 为全对称张量。缩掉两根得到的向量也写 \(t(v,w)\)。有 \(B(v)=t(v,v)-E_\gamma t(g,g)\)，\(B'(v)=2t(v,\cdot)\)。设 \(t_i=(t_{ijk})_{jk}\)，\(A=(\operatorname{Tr}t_it_j)_{ij}\)。有
\[
 \begin{gathered}
  \|B'(v)\|_{\rm HS}^2=4v^* A v,\qquad
        0\preceq A\preceq {\rm const}\, J L_1^*L_1,\qquad
            \operatorname{Tr}A^2\lesssim M J^3,\\
 |w^*B'(v)w|\lesssim \|L_1 v\|_\infty\|w\|\|L_1 w\|,\quad
 \|B'(v)\|\lesssim u\|L_1 v\|_\infty,\quad
 \|B'(v)\|_{\mathfrak S_3}^3\lesssim M J\|L_1 v\|_\infty^3.           \tag{DF27}
 \end{gathered}
\]
第一行由 DF21 和 F12 最后一项的同一正阵比较。第二行用 F16、F20。在 \(\mathcal S\) 上将 \(E_v\) 换成 \(\|K T^*v\|\)，则 \(\|B_0 v\|+\tau\|v\|+\|D_0^*v\|\lesssim\|K T^*v\|\)。F16 的分部求和、帽和真壁不变。三次奇异值和用第二行首式限制在 \(L_1\) 的奇异向量尾部，按正负根分别用极小极大原理，最后用 DF21。

记 \(z_3=B(g)\)，与低坐标读数 \(z\) 分开。为缩短式子，随机向量 \(v\) 写
\[
        [v]_2=(E\|v\|^2/M)^{1/2}
\]
表示在当前条件下的归一均方根，后文指明何处再对 \(j,z\) 平均。令 \(D\) 为任一给定条件下固定的对称阵，\(\|D\|\lesssim1\)。下列估计都对 \(D=I,B_s,W_s\) 一致，
\[
 \begin{split}
 E_\gamma z_3 z_3^*&=2A,\qquad E_\gamma J_3=3E_\gamma\|z_3\|^2,\quad
             [z_3]_2\lesssim\sqrt J,\quad [L_1 z_3]_2\lesssim J,\\
 [B'(g)D z_3]_2+[B'(Dg)z_3]_2+[\nabla J_4(g)]_2
                                       &\lesssim J^{3/2}.          \tag{DF28}
 \end{split}
\]
第一行是高斯配对。第二行补充 F58 的矩阵插入。以第一项为例，展开 \(g_k(g_a g_b-\delta_{ab})\) 成 Wick 三次式和两份线性项。三次张量中间插入 \(D\) 后，平方和除固定因子为 \(\operatorname{Tr}(A D A D)\le\|D\|^2\operatorname{Tr} A^2\)，对称化不增加，三次方差再乘 \(3!\)。线性系数是 \(4\sum_i t_i D t_i\)，夹在 \(\pm 4\|D\| A\) 之间，HS 平方受同阶控制。第二项的三次式在一条外腿上乘 \(D\)，未乘时平方和为 \(\operatorname{Tr}A^2\)，线性系数由全对称性仍为同一矩阵。\(J_4\) 的梯度按 F58，体积二次部分用 F15 和 \(\operatorname{Tr} C^2\)，局部四次式的三次梯度拆出局部线性投影，剩余 Wick 三次部分有四根跨面协方差，取两根条目上端，另两根平方求和由 DF21 控制。

还需在一个高斯高概率事件上同时有
\[
       \max_D\|L_1 Dg\|_\infty\lesssim b,\qquad
       \max_D\|L_1 D z_3\|_\infty\lesssim u b^3,\qquad
                      D\in\{I,B_s,W_s\}.                           \tag{DF29}
\]
\(L_1\) 每行二范有界。\(E_\gamma\|B'(g)\|^2\lesssim u^2\log s\) 由 DF27 和高斯行尾，故第二份的每一行方差至多 \(O(u^2\log s)\)，用中心二次式的方差等于平均梯度平方的一半。F21 后的中心高斯二次式指数尾和对多项式个坐标取并，给例外概率 \({\rm negl}\)。在该例外集上涉及的多项式可按任意固定矩及 Cauchy 付 \({\rm negl}\)。固定图和读数下 \(y\) 的支撑半径有统一多项式上端，不随读数大小变化。

## 6　条件熵的总上端

记 \(Y\) 的律为 DF19 中的 \(y\) 律，令
\[
  {\cal T}(y)=y+\epsilon B(y),\qquad
  D'=D_{\rm KL}({\cal T}_\#P_Y\Vert\gamma),\qquad
  a_D=\sqrt{D'/M}+\epsilon^{3/2}.
\]
\(D'\) 在每一图和读数上取。目标是
\[
             \boxed{\quad
  \mathbb E\{D'/M+\epsilon^{-2}f^2\}\lesssim_b e .
             \quad}                                               \tag{DF30}
\]
这里需在原代表的真实条件律下重做 F22。直接把 F17 给无源高坐标的偏差上端用于 DF19 并无依据。

### 6.1　耦合和比较

在 \(\|L_1y\|_\infty\le 3 b^{42}\) 的凸域上，DF27 给 \(\|\epsilon B'\|=o(1)\)。所以 \(\mathcal T\) 单射且逆 Lipschitz 常数至多二。沿用 F22 后的逐坐标高斯分位耦合，可令
\[
   E_c\|\mathcal T(Y)-g\|^2\le2D',\qquad
              g'=g-\epsilon z_3,\qquad \Delta=Y-g',\qquad v=Y-g .
\]
这个高斯耦合只需推前相对熵有限，不要求支撑凸。DF29 上 \(g'\) 在上述凸域内，且
\[
  \mathcal T(g')-g
        =-\epsilon^2 B'(g)z_3+\tfrac{\epsilon^3}2 B'(z_3)z_3 .
\]
故
\[
 \begin{split}
 [\Delta]_2&\lesssim_b a_D,\qquad
 [v]_2\lesssim_b a_D+\epsilon\sqrt J,\qquad
 [L_1v]_2\lesssim_b u a_D+\epsilon J,\\
 [B(Y)-z_3]_2&\lesssim_b
                u a_D+\epsilon J^{3/2}+\epsilon^2 u^2\sqrt J .
 \end{split}                                                       \tag{DF31}
\]
第一式的试点费用不超过 \(C_b(\epsilon^2J^{3/2}+\epsilon^3u^2\sqrt J)\)。若直接用 \(u^2\sqrt J\)，须在 \(a_D\) 中保留 \(\sqrt J\)。为得到上面无 \(\sqrt J\) 的写法，可用 \( [z_3]_2\lesssim_b 1 \)。确实 DF27 第二行首式按奇异值尾部比较得
\(\|B'(g)\|_{\rm HS}^2\lesssim\|L_1g\|_\infty^2\operatorname{Tr} C\)，再用 DF28 和高斯行尾。因此第一式实际费用至多 \(C_b(\epsilon^2J^{3/2}+\epsilon^3u^2)\lesssim_b\epsilon^{3/2}\)。中间两式用 \(v=\Delta-\epsilon z_3\)。末式先从 \(Y\) 到 \(g'\) 用 DF27，再对 \(g'\) 精确展开。各式的 \({\rm negl}\) 已吸收。

给出同时用于熵和稍后分部的多项式比较。对 \(D=I,B_s\)，记 \(P_D(y)=B(y)^*D B(y)\)。对 \(P=P_D,\ J_4,\ J_3\) 有
\[
 \begin{split}
 M^{-1}|E_c P(Y)-E_\gamma P(g)|\lesssim_b
 &\ J^{3/2}(a_D+\epsilon\sqrt J)
       +J(u a_D+\epsilon J)^2\\
 &+u(a_D+\epsilon\sqrt J)(u a_D+\epsilon J)
       +\epsilon^2 J^3+\epsilon^4 u^4 J .                         \tag{DF32}
 \end{split}
\]
对 \(J_4\) 用 DF28 的梯度和在边坐标上的二阶界 \(C_b\)。后者由 F15 和局部四次式得。对 \(\|B'(y)\|_{\rm HS}^2=4 y^* A y\)，用 \(\operatorname{Tr} A^2\) 及 \(A\preceq{\rm const}\, J L_1^*L_1\)。对 \(P_D\)，先写
\[
 P_D(Y)-P_D(g)=2 z_3^*D B'(g)v+
          2 z_3^*D t(v,v)+(B(Y)-z_3)^*D(B(Y)-z_3).
\]
首项用 DF28。中项是 \(v^* B'(D z_3)v\)，用 DF27、DF29 得 \(C_b u\|v\|\|L_1 v\|\)。末项用 DF31。即得 DF32。此外
\[
         M^{-1}|E_c Q_F(Y)|
                \lesssim_b f(\sqrt{\epsilon J}+u a_D+\epsilon J).
                                                                    \tag{DF33}
\]
用 DF26 后，二次差按局部系数 \(F_*\) 和 DF29 上两组边坐标最大范数直接估计。

### 6.2　用实际归一化比较熵

用 DF19 真实条件密度写 \(\log Z_{j,z}\) 为熵加平均对数未归一密度。散度和面积元均取截面正交坐标。暂将 \(\log r\)、\(k_0\log\chi\) 按非正去掉，\(-\log(I+\lambda)\le C_1 q\log s\)。读数核中心项 \(-\|T_2^*a_*-z\|^2/(2\epsilon^2u^2)\) 也非正，其线性项同所有线性项因 \(E_c Y=0\) 消失。读数的二次项与面差的 Gram 项精确合成 \(\|Y\|^2/2\)。对数体积用 F15，面作用到四次，得
\[
 \begin{split}
 \log Z_{j,z}\le {}&(M-E)\log\nu+
        \tfrac l2\log(2\pi/s)-\log[\det K/w(a_*)]
          -\tfrac12s\|F_*\|^2\\
 &-D_{\rm KL}(P_Y\Vert\gamma)-E_c Q_F
            -\epsilon E_c P_3+\epsilon^2 E_c J_4+C_b M e .
 \end{split}                                                       \tag{DF34}
\]
低读数归一和 \(l-9M=O(q)\) 的对数费用均为 \(O(q\log s)\)。在同一条件律用 \({\cal T}\) 换元，
\[
 -D_{\rm KL}(P_Y\Vert\gamma)-\epsilon E_c P_3
          =-D'+\tfrac{\epsilon^2}2 E_c J_3+O_b(M\epsilon^3 J).
                                                                    \tag{DF35}
\]
因为 \(y\cdot B(y)-P_3(y)\) 与 \(\operatorname{Tr}B'(y)\) 为线性式。对数行列式三阶余项按 DF27 的奇异值三次和估。DF35 的符号与 F22 相同。

将 DF32 乘 \(\epsilon^2\)，DF33 不乘。两者可合计上控为
\[
          \tfrac12 D'/M+\tfrac18\epsilon^{-2} f^2+C_b e .
\]
对 DF33 配方后余下 \(C_b\epsilon^2(\epsilon J+u^2 a_D^2+\epsilon^2 J^2)\)。DF32 的二次项系数不超过 \(C_b\epsilon^2 J u^2=o(1)\)。把一次项配平方，新增至多
\[
       C_b(\epsilon^4 J^3+\epsilon^6 u^2 J^4+
                            \epsilon^6 u^4 J)\lesssim_b e .
\]
无 \(a_D\) 的各项至多 \(C_b e\)。用 \(\epsilon u\sqrt J=o(1)\)、\(\epsilon^3u^4\le1\) 即可。于是 DF22、DF26、DF34–35 给
\[
 \log Z_{j,z}\le M p^{\,Q}(s)-
                    \tfrac14 s\|F_*\|^2-\tfrac12 D'+C_b M e .
\]
取期望，再用 DF17、DF20 得 DF30。在这个证明中每份 \(P_Y\) 都是原积分图和给定低读数下的真条件律，\(D'\) 为这些律各自的量。

以下 \([\,\cdot\,]_2\) 如不特别注明，连同 \(j,z\) 一起取均方根。DF30–32 给
\[
 \begin{split}
 (\mathbb E f^2)^{1/2}&\lesssim_b \epsilon\sqrt e,\qquad
 [\Delta]_2\lesssim_b\sqrt e,\qquad
 [L_1 v]_2\lesssim_b u\sqrt e+\epsilon J,\\
 [B(Y)-z_3]_2^2&\lesssim_b u^2 e+\epsilon^2 J^3+\epsilon^4u^4 J
                                               \lesssim_b\epsilon J^2,\\
 \frac{\epsilon^2}{M}
 \mathbb E|E_c P(Y)-E_\gamma P(g)|&\lesssim_b e
           \qquad (P=J_4,J_3,P_I,P_{B_s}).
 \end{split}                                                       \tag{DF36}
\]
特别 \(\epsilon^2[B(Y)-z_3]_2^2\lesssim_b e\)，并且 \(E_c z_3=0\)，故也可在 \(P_D(Y)\) 里以 \(B(Y)-E_c B(Y)\) 代替 \(B(Y)\)。

## 7　两次条件分部

在 DF19 的 \(y\) 坐标上写对数密度。去掉常数后为
\[
 -\|y\|^2/2+\ell\cdot y-Q_F(y)-\epsilon P_3(y)
               +\epsilon^2 J_4(y)+{\cal R}(y)
               +\log\frac{r\,\chi^{k_0}}{I+\lambda}.               \tag{DF37}
\]
\(\ell\) 可依赖图、读数及中心，不估计它。对任一 \(y\) 方向 \(v_0\) 满足 \(\|L_1 v_0\|_\infty\lesssim_b1\)，泰勒余项沿该方向的导数至多 \(C_b M\epsilon^3 J\)。逐面五阶余项直接成立，\(\log w\) 的三阶余项用 F15，混合方向用极化。此处在支撑上 \(\|x\|_\infty\le2b^{42}\)，所用线段都在原图内。

取两种方向
\[
        v_0=y,\qquad
        v_0=\epsilon B_s \widehat B(y),\qquad
        \widehat B(y)=B(y)-E_c B(Y).                               \tag{DF38}
\]
二者满足上述最大范数条件。第二个方向若把 \(B_s\) 换成一，并无该论证。确实在边变量上 \(t(y,y)=L_1^*\mathfrak t(x,x)\)，其中 \(\mathfrak t\) 是逐面三阶张量两腿的收缩，每一行只有有界个局部项。因此
\[
       \epsilon L_1 B_s\widehat B(y)=
       \epsilon C_s\{\mathfrak t(x,x)-E_c\mathfrak t(L_1Y,L_1Y)\}.
\]
用 DF23 的最大范数估计即可。实际边对数速度为 \(\epsilon L_1 v_0\)。DF12、DF15、DF16 使 DF37 最后一项沿这两种速度的导数绝对值在**总平均**下至多 \(C_b M e\)。截断零点直接对 \(\chi^{k_0}\) 微分。支撑在开图内部，无截面边界项。两个方向在各自条件下均值为零，所以 \(\ell\) 完全消失。

### 7.1　消去共同二次项

径向分部为 \(\mathbb E(\operatorname{div}v_0+d\log p[v_0])=0\)。用 DF37 和齐次次数，得
\[
   \mathbb E\|Y\|^2=l-2\mathbb E Q_F-3\epsilon\mathbb E P_3
                 +\epsilon^2\mathbb E\,dJ_4(Y)[Y]+O_b(M e)
\]
右端 \(l\) 若随图变化即取其平均。另一方面
\[
 s\,\mathbb E S_Q=
 \tfrac s2\mathbb E\|F_*\|^2+
 \tfrac12\mathbb E\|Y\|^2
 -\tfrac{\tau^2}2\mathbb E\|T_2^* L_1Y\|^2+
 \mathbb E Q_F+\epsilon\mathbb E P_3+
               \tfrac{\epsilon^2}{24}\mathbb E S_Q^{(4)}[x^4]
                 +O_b(M e).
\]
这里 \(x=L_1Y\)。读数项由 DF20，曲率项由 DF30。代入前式，\(Q_F\) 消失，体积二次与作用四次合并回 \(J_4\)，得到
\[
     s\,\mathbb E S_Q=\tfrac92 M+
                 \epsilon^2\mathbb E J_4-\tfrac\epsilon2\mathbb E P_3
                       +O_b(M e).                                \tag{DF39}
\]

### 7.2　用较短的逆消去三次项的一部分

令 \(W_s=I-B_s\)，由第二个方向分部，因 \(\operatorname{Tr}(B_s B'(y))\) 是线性式，条件均值为零，
\[
 \begin{split}
 \epsilon\mathbb E[Y^*B_s B(Y)]
    ={}&-3\epsilon^2\mathbb E[\widehat B(Y)^* B_s\widehat B(Y)]\\
       &-\epsilon\mathbb E\,dQ_F(Y)[B_s\widehat B(Y)]
              +\epsilon^3\mathbb E\,dJ_4(Y)[B_s\widehat B(Y)]
                  +O_b(M e).
 \end{split}                                                       \tag{DF40}
\]
三次项的导数给因子三。这里先减 \(E_c B(Y)\) 保证未知线性项不参与，保留面积元的二阶系数。

下面核对第二行的两项均可吸收。由 DF28、DF36，\([\widehat B(Y)]_2\lesssim_b\sqrt J\)。\(J_4\) 在边坐标中二阶导数范数 \(\lesssim_b1\)，于是
\[
 [\nabla J_4(Y)]_2\lesssim_b J^{3/2}+u(u\sqrt e+\epsilon J)
                                               \lesssim_b J^{3/2}.
\]
在高斯例外集上仍按 DF29 处理。因此导数项乘 \(\epsilon^3\) 后至多 \(C_b M\epsilon^3 J^2\)。

\(Q_F\) 的导数先将 \(\widehat B(Y)\) 改成 \(z_3\)。余下再把 \(Y\) 改成 \(g\)，所得高斯项为奇，均值零。前一步局部配对用 \(\|L_1 Y\|_\infty\lesssim_b1,\ \|L_1 B_s\|\lesssim u\)。后一步用 \(\|L_1 B_s z_3\|_\infty\lesssim_b u\)。两步合计除以 \(M\) 并乘 \(\epsilon\) 后，至多
\[
 C_b\epsilon u(\mathbb E f^2)^{1/2}
       \big([B(Y)-z_3]_2+[L_1 v]_2\big)
   \lesssim_b \epsilon^2 u \sqrt e\cdot\sqrt\epsilon\,J
   \lesssim_b e .
\]
用了 DF36 和 \(\epsilon u\le1\)。DF40 第一项也按 DF36 比较到高斯。故
\[
 \epsilon\mathbb E[Y^*B_s B(Y)]
          =-3\epsilon^2\mathbb E E_\gamma[z_3^* B_s z_3]
                     +O_b(M e).                                  \tag{DF41}
\]
第一次分部并未消去三次期望。第二次分部只处理了 \(B_s\) 加权的部分。仍要处理余下的 \(W_s\)。

## 8　剩余三次式的中心梯度

固定图与读数，写 \(W=W_s,\ P_W^o(y)=y^*W B(y)\)。它为三次加一次式，\(\|W\|\lesssim1\)。有
\[
 \boxed{\quad
 [\,\nabla P_W^o(g)-E_\gamma\nabla P_W^o(g)\,]_2
                                   \lesssim_b\sqrt{\epsilon}\,J .
 \quad}                                                          \tag{DF42}
\]
事实上 \(\nabla P_W^o(g)=W z_3+B'(g)Wg\)。第一项平方均值为 \(2\operatorname{Tr}(W^2 A)\)。第二项扣均值后，各坐标是中心二次式，平方均值之和至多 \(8\sum_i\|t_i W\|_{\rm HS}^2=8\operatorname{Tr}(W^2 A)\)。由 DF27、DF24 即得。这里扣均值对后面的耦合有用，未要求 \(\nabla P_W^o(g)\) 的均值也小。

试点 \(g'=g-\epsilon z_3\) 满足
\[
 [\nabla P_W^o(g')-\nabla P_W^o(g)]_2
       \lesssim_b\epsilon J^{3/2}+\epsilon^2 u^2\sqrt J
                                \lesssim_b\sqrt\epsilon\,J .
\]
展开第一阶得到 \(W B'(g)z_3,\ B'(g)W z_3,\ B'(Wg)z_3\)，用 DF28。二阶用 DF27、DF29。对 \(g'\to Y\) 的泰勒余量，在 DF29 上
\[
 |P_W^o(Y)-P_W^o(g')-\nabla P_W^o(g')\cdot\Delta|
                              \lesssim_b u\|\Delta\|^2 .
\]
展开后是 \(\Delta^* W B'(g')\Delta\)、\((g')^* W t(\Delta,\Delta)\) 和 \(\Delta^* W t(\Delta,\Delta)\)。中项用 \(B'(Wg')\)，另两项用 \(B'(g')\)、\(B'(\Delta)\)，均由 DF27 控制。注意 \(L_1\Delta\) 的最大范数由 \(L_1Y,L_1g'\) 控制，不需要 \(L_1 W\Delta\) 的最大范数。

在每个条件下 \(E_c\Delta=0\) 精确成立，故可以扣掉 DF42 中的梯度均值。用 DF36 并把泰勒式乘 \(\epsilon/M\)，总误差至多
\[
  C_b\{\epsilon\sqrt\epsilon\,J\sqrt e+\epsilon u e\}\lesssim_b e .
                                                                    \tag{DF43}
\]
在这里才取得比直接 Cauchy 多的耦合幂。若仅有 \([\nabla P_W^o(g)]_2=O_b(1)\)，在 \(J\lesssim_b1\) 也只会得到 \(\epsilon\sqrt e\asymp_b s^{-5/4}\)。

最后在全高斯下直接计算 \(P_W^o(g')\)。零次、二次期望为零，且
\[
 E_\gamma\nabla P_W^o(g)\cdot z_3
     =E_\gamma z_3^* W z_3+
              E_\gamma g^*W B'(g) z_3=3 E_\gamma z_3^*W z_3 .
\]
确实末项在 \(g_i g_l (z_3)_k\) 中配出 \(2t_{kil}\)，总和 \(4\operatorname{Tr}(WA)\)。三次余项乘外部的 \(\epsilon\) 后为 \(-\epsilon^4 E_\gamma z_3^*W t(z_3,z_3)\)。由 DF27，
\[
 |z_3^*W t(z_3,z_3)|
 \lesssim \|L_1 W z_3\|_\infty\,\|z_3\|\,\|L_1 z_3\|.
\]
故每点费用至多 \(C_b\epsilon^4 u J^{3/2}\lesssim_b e\)。结合 DF43，
\[
 \epsilon\mathbb E[Y^* W_s B(Y)]
          =-3\epsilon^2\mathbb E E_\gamma[z_3^* W_s z_3]
                       +O_b(M e).                                 \tag{DF44}
\]
三次项本身并没有假设为奇。只有辅助的无偏高斯 \(g\) 才能用上面的奇偶消项。

## 9　回到真实六面和

DF41 加 DF44，因 \(E_c Y=0\)，有
\[
 \epsilon\mathbb E P_3(Y)
      =-3\epsilon^2\mathbb E E_\gamma\|z_3\|^2+O_b(M e)
      =-\epsilon^2\mathbb E E_\gamma J_3+O_b(M e).
\]
将此式和 DF36 的 \(J_4\) 比较代入 DF39，得到
\[
 \frac{s}{M}\mathbb E S_Q
       =\frac92+\epsilon^2\mathbb E c_Q+O_b(e)
       =\frac92+\frac{c_{\rm vac}}s+O_b(e).                        \tag{DF45}
\]
DF26 给最后一步。因 DF10 是规不变观测的精确恒等式，乘 \(I/(I+\lambda)\) 只损失 \({\rm negl}\)，DF45 对原盒边缘成立。对大圆的所有工作盒按体积平均，跨盒每点至多 \(Cs/L\lesssim e\)，不对整格的坏事件取并。DF4–5 给
\[
 e\lesssim_b s^{-3/2}+s^{-3/4}R^{-2}.
\]
\(\theta\) 可以依赖最终任意小的损失 \(\delta\)，而所有 \(\lesssim_b\) 的幂均为有限次局部代数估计，与筛选级数无关。故有 DF1 的有限圆版本。向 \(R\to\infty\) 用 F80 后的固定横截面首根可微性与凸差商。四轴同时趋于无穷时，可在任意稍小裸区间积分 DF1 中两条斜率界，按 F112 取极限，再由一侧差商得相同两端。若在 \([\beta,2\beta]\) 端点需要外段，直接把基准 \(\beta\) 取为端点的固定小比例。四轴极限可任意增大格数。由此完成 DF1、DF2。

在固定空间、格距和裸参数上，若 \(R\to\infty,\ R\le\beta^\gamma,\ \gamma<3/8\)，F43 给 \(R^3\log K(R)/V\to\pi^2/15\)。DF2 在同一组圆上同时给这份无量纲量对 \(\log s\) 的偏导为 \(o(1)\)。偏导始终固定 \(V,R\)。没有对随 \(s\) 重选的格数求链式导数。

## 10　局部比热、条件高斯和两条热圆的耦合

### 10.1　只用斜率的局部上端

本节有独立入口。设整个固定格在 \(s'\in[7s/8,9s/8]\) 满足
\[
        s'|A_R(s')-A_*(s')|\le a_R,\qquad
          A_*(s')=\frac9{2s'}+\frac{c_{\rm vac}}{(s')^2}.
                                                                    \tag{DF46}
\]
可取下面两行中任一份，
\[
 a_R=C_\delta s^\delta
 \begin{cases}
     s^{-3/4} R^{-2}+s^{-5/4},&\text{只用 U2},\\
     s^{-3/4} R^{-2}+s^{-3/2},&\text{用 DF1}.
 \end{cases}                                                       \tag{DF47}
\]
稍扩裸区间没有扩大格数条件。具体地，在原来的 \(\beta\le s\le2\beta\) 下，扩区仍在 F79 允许的 \([\beta/2,3\beta]\) 内。U1、U28 的差商可在该段内取，距端点有固定比例余量。DF4 的工作盒长可改取 \(\lceil s^3\rceil\) 保持不变，其与 \((s')^3\) 可比，所有幂估计不变。第 2 节分母及补区的下上端仍用同一 F79。

令 \(S_c^\square=\frac14\sum_{p\subset c}(1-\operatorname{Re}U_p)\)，和为单位四胞的 24 张二维面之和。\(E S_c^\square=A_R\)。用 U92，可对至多支持于 \(n\) 胞的任意确定实系数 \(w\)，在 \(\sqrt n\,a_R\le c\) 时得到
\[
  \boxed{\quad
 \operatorname{Var}\left(s\sum_c w_c S_c^\square\right)
 \le\left(\frac92+C\{s^{-1}+(\sqrt n\,a_R)^{2/3}\}\right)\sum_c w_c^2 .
  \quad}                                                         \tag{DF48}
\]
\(c\) 为充分小绝对常数。只需 \(\|w\|_2=1\)。把该线性式记为 \(X\)。独立拷贝之差给 \(E e^{tX} E e^{-tX}\ge1+t^2\operatorname{Var}X\)。用 U92 的各胞 \(s(1\pm t w_c)\)，\(0<t\le1/8\)，得该乘积的对数至多
\[
 \sum_{w_c\ne0}
      \left[-\tfrac92\log(1-t^2w_c^2)+
                 C t^2 w_c^2/s + C t |w_c| a_R\right]
   \le \tfrac92 t^2+C(t^4+t^2/s+t\sqrt n\,a_R).
\]
最后的线性项来自将 DF46 对 \(s'\) 积分，各自从 \(s\) 积到两端。取 \(t=(\sqrt n\,a_R)^{1/3}\)，将指数展开到余项 \(O(t^4)\)，即可。若 \(a_R=0\) 直接送 \(t\downarrow0\)。U93 按各胞压强值比较时付 \(n e_R\)，此处按斜率只付 \(t\sqrt n\,a_R\)。

还有一个适用于任意 \(n\) 的形式。若 \(w\ne0\)，同一证明把 \(\sqrt n\) 换成 \(\|w\|_1/\|w\|_2\)。在这个量乘 \(a_R\) 超过小常数时，取 \(t=c' \|w\|_2/(a_R\|w\|_1)\) 给
\[
 \operatorname{Var}\left(s\sum_c w_c S_c^\square\right)
              \lesssim\|w\|_2^2+a_R^2\|w\|_1^2 .                  \tag{DF49}
\]
例如对固定大体积中一份权和为一的非负平均，未消去的共同涨落上端为 \(O(a_R^2)\)。不能据此将整盒比热逐点限制为固定常数。

### 10.2　条件极限可用同一个中心

取 U94 的确定格胞集 \(D\)，\(n=|D|\)，\(\zeta=|\partial D|/n\)。从起点集合删去距补集至多四的层得 \(D^\circ\)。外部给出所有起点不在 \(D^\circ\) 的正边，另可自适应读至多 \(q_0\) 根不同内边，全部记录包括顺序、停止时刻和独立种子，记 \(\mathscr T\)。对
\[
 \zeta+q_0/n\to0,\qquad n\log s/s\to\infty,\qquad
                              \sqrt n\,a_R\to0                    \tag{DF50}
\]
有下列结果。令
\[
    W_*=\frac{s}{\sqrt n}\left(\sum_{c\in D} S_c^\square-n A_*(s)\right),
        \qquad \nu_0(y)=\frac{e^{-y^2/9}}{3\sqrt\pi}.
\]
则
\[
 \begin{split}
  E W_*^2&\to9/2,\qquad E|E[W_*\mid\mathscr T]|^2\to0,\\
  D_{\rm KL}\!\left(P^{W_*,\mathscr T}
                 \,\middle\|\,\nu_0\otimes P^{\mathscr T}\right)&\to0,
     \qquad E\sup_y|f_{W_*\mid\mathscr T}(y)-\nu_0(y)|\to0 .
 \end{split}                                                       \tag{DF51}
\]
为说明所用 U95 的依赖，先扣真均值 \(A_R\)，把 U94 中的 \(\sqrt{n e_R}\) 换成 \(s^{-1}+(\sqrt n\,a_R)^{2/3}\)。U59、U68 的交项及分部平方只用内边投影、平移等变与表面大小，上端由 DF48 给出。其余误差为
\[
     O(\lambda_s(R)+\zeta+\sqrt{q_0/n}+n^{-1/2})
\]
如 U94，\(\lambda_s(R)=O(s^{-1/4})\)。外部记录的条件投影与余项正交，故两者平方均值都为 \(o(1)\)。U69、U86、U88 的条件密度和熵下端只需上述内边条件、\(n\log s/s\to\infty\) 及相对边界、读边比例趋零。按 U95 的条件平移和尺度变化得第一版极限。再把真均值换成 \(A_*\)，平移量至多 \(\sqrt n\,a_R=o(1)\)，二阶矩变化为 \(o(1)\)，条件微分熵不变，\(\nu_0'\) 有界。于是 DF51 成立。对 \(R\gtrsim s^{3/8}\) 选 \(\delta<\eta/2\)，给 DF3。若只用 U2，\(R\gtrsim s^{1/4}\) 即可取 \(n\le s^{5/2-\eta}\)。这些结论适用于满足所有条件的序列。

### 10.3　不同时间长度下的条件热浴

两只原圆取相同裸参数，各自取 \(n\) 胞，假设两者均满足 DF50。可先按**任意给定耦合**读取两份 \(\mathscr T_1,\mathscr T_2\) 的真边缘，再耦合两份余下的条件场，使
\[
 \begin{split}
  \Pr\left\{\sum_{c\in D_1} S_{1,c}^\square
                     =\sum_{c\in D_2} S_{2,c}^\square\right\}&\to1,\\
  \frac{s^2}{n}\,E\left|\sum_{c\in D_1} S_{1,c}^\square-
                         \sum_{c\in D_2} S_{2,c}^\square\right|^2&\to0 .
 \end{split}                                                       \tag{DF52}
\]
给定两份记录，设 DF51 中的两个实条件密度为 \(f_1,f_2\)。取共同部分 \(\min(f_1,f_2)dy\) 给对角线，其余两边的剩余部分独立配对并按余量归一。这是条件耦合，两个方向都保留本圆给定原记录的真条件律。再按取到的实值分别抽取其余边的条件律即可回到真场，有限乘积紧群和实记录有标准 Borel 条件分解。平均未匹配质量至多两边各自至 \(\nu_0\) 的平均 TV 之和，由 DF51 趋零。也可在有限区间用条件密度一致差，再用二次矩控尾。共同中心相同，实值相等就给原和相等。二式由每边的分布及二次矩同时收敛到高斯而来，先对 \(\min(y^2,K)\) 取限，再送 \(K\to\infty\)，得平方的一致可积。

即使外部耦合选为独立，结论也成立。这是条件重抽的存在性，按一维和作耦合，未给逐边同步更新法。两份记录未必有同一个值。若只观察这一份格胞和，不给外部标签，两种温度的真边缘在 TV 中趋同。DF52 没有把两条圆变成同一份原配置，也不给多项式格胞数以外的物理样本差界。

### 10.4　分离两点

按 U96 令 \(O_c=s(S_c^\square-A_R)\)，\(C_\mu(r,z)=E O_0 O_{r\hat\mu+z}\)，\(N\) 为该轴周期，\(z\) 是任意横移。任意固定 \(j\ge0,\ 2j+4\le r\le N/2\)，有
\[
      |\Delta_r^j C_\mu(r,z)|
             \le C_j r^{-j}(r^{-1}+a_R^2).                        \tag{DF53}
\]
U96 的同轴正谱给 \(C_\mu(i,0)\) 从 \(i=1\) 到半圈非负非增，横移绝对值受零横移控制。取 \(r\) 个连续胞，权 \(1/\sqrt r\)，由 DF49 有
\((r-1)C_\mu(r,0)\lesssim1+r a_R^2\)。其余差分按 U96 的两种本征根次序比较到 \(q=\lfloor r/2\rfloor\) 或 \(N-q\)，每次带 \(C_j r^{-j}\)。在 \(R\asymp r\asymp k,\ s\asymp\log k\) 时，\(k^j\) 乘左边的上端为 \(C_{\delta,j}(\log k)^{-3+\delta}\)，取 DF47 中 \(\delta/2\)。这里的 \(k^j\) 仍只乘分离方向差分。

## 11　反测及三类物理对照

### 11.1　两项有限代数反测

* DF24 需要逐段比较。取 \(L_1=\operatorname{diag}(u,1)\)，\(W=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\)。虽有 \(0\preceq I-W\preceq2I\)，\(\|L_1 W L_1^*\|_1=2u\)，但 \(\|L_1W\|_{\rm HS}^2=u^2+1\)。让 \(u\to\infty\)，两者的比无上端。此例只涉及矩阵推断。
* 仅在 DF39 前作径向分部时，不能把中心化后的奇次式按对称性抹去。令一维标准正态 \(g\)，\(z_3=g^2-1\)，\(g'=g-\epsilon z_3\)。则 \(E g'=0\)，但 \(E(g')^3=-6\epsilon-8\epsilon^3\)。其一次项正是 DF44 的 \(-3\epsilon E z_3^2\)。

### 11.2　有共同胞律和正热迹的长圆反测

本节检验从 DF48、DF51、DF53 和长圆压强误差直接推出指定热宽逐层四次幂增益的想法。与 [U85](../physical-uniform147/README.md) 的逐轴谱表相比，这里还在同一份四维配置上给出所有格胞作用、各胞任意非负耦合的 U92、真实局部条件密度及两点差分。每个 \(\beta\) 单独构造，隐藏变量跨越的横向格距随 \(\beta\) 增长。它只反驳这一组输入的充分性。

令 \(b_0=\lceil\sqrt\beta\rceil,\ B=b_0^3,\ N=b_0\lceil e^\beta/b_0\rceil\)，四轴 \(n_i\) 是 \(b_0\) 的倍数，均 \(\ge 4 b_0\)。\(N\) 是指定的一种长度，改 \(n_i\) 时保持模型参数 \(N\) 固定。每胞有一个实变量 \(y_c\in(0,1)\)，基准测度为
\(C y_c^{\alpha-1} e^{\kappa y_c}dy_c/\Gamma(\alpha)\)，
\(\alpha=9/2,\ \kappa=c_{\rm vac}/\alpha\)，\(C>0\) 取到 \(\log C=p_0(s)+\alpha\log s\)。此量依 F2 为常数。另对每根轴 \(i\)，在横向格距 \(b_0\) 的粗网每点 \(a\) 放一条长度 \(n_i\) 的独立二态链 \(\sigma_{i,a}(t)\in\{0,1\}\)。链的基准权重为
\[
        \prod_t P_{\sigma(t),\sigma(t+1)}
              \exp[(3/2+1/N)\sigma(t)],\qquad
 P=\begin{pmatrix}1&N^{-2}\\N^{-2}&1\end{pmatrix}.
\]
在横截面上取非负平滑分配 \(w_a^{(i)}(x)\)，满足
\[
   \sum_a w_a^{(i)}(x)=1,\qquad \sum_x w_a^{(i)}(x)=B .
\]
例如在每个横轴用 \(\phi(x/b_0-a)\) 的周期化，三轴相乘。取一个支撑在 \([-1,1]\)、内部严格正的光滑函数，除以其整数平移之和得到 \(\phi\)。平移求和为一，粗网点等价即得第二式。各方向的粗网原点可独立均匀错位 \(0,\ldots,b_0-1\) 格再混合，保证整格平移不变。用
\[
  S_c^{\rm ex}=y_c+\frac1{\beta B}\sum_{i=0}^3\sum_a
                   w_a^{(i)}(x_{\perp i})\sigma_{i,a}(x_i)
\]
作**同一个**非负格胞作用，乘权 \(\exp(-\sum_c s_c S_c^{\rm ex})\)。

令 \(p_y(s)\) 是一份 \(y\) 的对数积分，\(h=3/2+1/N-s/\beta\)，
\(T(h)=P^{1/2}\operatorname{diag}(1,e^h)P^{1/2}\)，根为 \(\lambda_+>\lambda_->0\)。统一 \(s\) 时每点压强为
\[
 p_{\bf n}(s)=p_y(s)+
          \sum_{i=0}^3\frac1{B n_i}
                         \log(\lambda_+^{n_i}+\lambda_-^{n_i}).
                                                                    \tag{DF54}
\]
每个 \(i\) 确有 \((\prod_{j\ne i}n_j)/B\) 条链，沿该轴取谱时，其余方向贡献是每步标量。各向正谱和时间首根都可实现。对于各胞任意给定 \(s_c\ge0\)，每条链第 \(t\) 步的场 \(h_t\) 等于把 \(s\) 换成 \(B^{-1}\sum_x w_a^{(i)}(x)s_{t,x}\)。对 \(\operatorname{Tr}\prod_t T(h_t)\) 用 Schatten Hölder，再用 \(\log\operatorname{Tr}T(h)^{n_i}\) 关于 \(h\) 的凸性作横向 Jensen。按 \(a,i\) 求和及按错位混合，得到
\[
           \log Z((s_c))\le\sum_c p_{\bf n}(s_c)
\]
即 U92。凸性来自原链上对非负权的有限指数和，未要求不同 \(h_t\) 的矩阵对易。

**保留的估计。** 在 \(s\in[\beta/2,3\beta]\)，截断指数尾给
\(p_y(s)=p_0(s)+c_{\rm vac}/s+O(s^{-2})\)，
\(s(-p_y'(s))=9/2+c_{\rm vac}/s+O(s^{-2})\)，
\(s^2p_y''(s)=9/2+O(s^{-1})\)。链的每点压强和乘 \(s\) 的一阶导数各为 \(O(1/B)\)，二阶导非负。因此有 U1 的下端和 DF1。全轴热力学差在 \(0\) 与 \(\sum_i \log 2/(B n_i)\) 之间，满足 F112 的长圆量级。在最短轴 \(\gtrsim\beta^{3/8}\) 时，扣掉 \(O(R^{-4})\) 的 F2 热项也有 F87 的误差量级。未复现更短圆的格色散或带源角分布。

对 \(n\) 胞，全部隐藏项在 \(s/\sqrt n\) 尺度下至多 \(C\sqrt n/B\)。\(n\le s^{3-\eta}\) 时为 \(o(1)\)。DF48 可直接由独立 \(y\) 的方差和这个确定性上端得到，也可用 U92。即使读者已知全部链、错位和外部 \(y\)，并自适应读 \(o(n)\) 根内部 \(y\)，DF51 仍成立。给出理由如下。

* 未读 \(y\) 仍为同一独立积律。已读变量减真均值后的和按读数顺序成鞅，乘 \(s/\sqrt n\) 后二次矩为 \(O(q_0/n)\)。\(y\) 真均值换成 \(A_*(s)\) 另付 \(O(\sqrt n/s^2)\)。
* 对余下 \(m=n-o(n)\) 份变量，先去掉 \(y<1\) 上端就是形状 \(m\alpha\)、率 \(s-\kappa\) 的 Gamma 和。按均值居中、乘 \(s/\sqrt n\) 后密度一致趋于 \(\nu_0\)。直接对 Gamma 密度用 Stirling 公式和 \(\log(1+t)\) 展开，在每个定长区间一致，外部用众数两侧单调再放大区间。每份截断改动的 \(L^1\) 为 \(O(e^{-c s})\)，保留另一份密度的上确界 \(O(s)\)，逐项换回卷积再缩放，密度差至多 \(O(n^{3/2} e^{-cs})\)。
* 结合已读部分的二次矩、隐藏项上界和 \(m/n\to1\)，有 DF51 的条件密度及二阶矩结论。平均条件熵下端用 U88 的 \(1+\rho\) 次幂论证，或用固定紧区间的一致收敛和一致密度上端控制负熵尾。再用高斯对数密度得到 KL 结论。故 DF52 也能成立。

DF53 同样保留。独立 \(y\) 对分离两点没有贡献。沿分离轴的链，其单点协方差有二根正谱，差分由 U96 的谱权估计或直接对 \((\lambda_-/\lambda_+)^r\) 和反向项求差得到 \(O_j(r^{-j})\)。跨越该轴的横向分配，在一个坐标求 \(j\) 阶差分上端为 \(O_j(b_0^{-j})\)，因逐次积分光滑导数。两点须用到同一条链，故只在 \(r\le2b_0+j\) 有贡献。错位条件下的单点均值不随错位改变。原格胞尺度 \(s^2/(\beta B)^2=O(B^{-2})\)，于是全部贡献至多 \(C_j B^{-2} r^{-j}\)。

**失效的推断。** 固定 \(s=3\beta/2\)，原四轴都取 \(N\)，再只把时间轴换成首根真空。令 \(r=\lambda_-/\lambda_+\)。有
\[
 \lambda_\pm=\tfrac12\{1+e^h\pm
                  \sqrt{(e^h-1)^2+4N^{-4}e^h}\}.
\]
在 \(h=1/N\) 时，\(\log r=-1/N+O(N^{-3})\)，\(\partial_h\log r=-1+O(N^{-2})\)。因此
\[
   B s\,|A_N-A_\infty|
       =\frac{s}{\beta}\frac{r^N}{1+r^N}
                                |\partial_h\log r|
           \longrightarrow\frac{3}{2(1+\exp 1)} .                 \tag{DF55}
\]
虽然 \(n=o(B^2)\) 的标准化局部和可按 DF52 以趋一概率完全匹配，单层 \(N^4\) 乘温度差仍发散。

**格胞数的端点。** 原三空间边仍取 \(N\)，只比较有限时间 \(N,2N\)。在两圆上都取横向边 \(b_0,b_0,b_0\)、时间长 \(B\) 的格胞长方体，\(n=B^2\asymp s^3\)，相对边界趋零。两份和都按 DF51 的 \(W_*\) 尺度读。因每胞同均值，
\[
 \big|E_N W_*-E_{2N}W_*\big|
        = B s\,|A_N-A_{2N}|
        \longrightarrow \frac32\left(\frac1{1+\exp 1}
                                    -\frac1{1+\exp 2}\right)>0.    \tag{DF56}
\]
两份 \(W_*\) 的二次矩有固定上端，因独立 \(y\) 的方差有界于该尺度，隐藏项也一致有界。由两概率 \(P,Q\) 的公共部分和 Cauchy，均值差平方至多 \(2\,\mathrm{TV}(P,Q)(E_P W_*^2+E_Q W_*^2)\)。故 TV 有正下端，不能把 DF52 推到这一端点。

还可去掉公共中心造成的平移。固定错位后，横向格胞长方体至多用到 \(4^3\) 条**时间链**，权
\(\pi_a=B^{-1}\sum_{x\in[0,b_0)^3}w_a^{(0)}(x)\)
非负且和一。它们对 \(W_*\) 的贡献为 \((s/\beta)\sum_a\pi_a B^{-1}\sum_{t<B}\sigma_{0,a}(t)\)。当时间 \(m=N\) 或 \(2N\)，链上非恒配置总权至多
\[
   \exp(2)\big[(1+N^{-2})^m+(1-N^{-2})^m-2\big]=O(N^{-2}).
\]
两条恒配置权为 \(1,\exp(m/N)\)。独立链和 \(\sum_a \pi_a^2\ge4^{-3}\) 使这份贡献的方差有固定正下端。读出错位和有关时间链在室外各一个时刻的值即可在均方意义下恢复该贡献，误差趋零。其余方向及 \(y\) 条件独立，条件期望不随这些时间链的值变动。故即使扣真均值，DF51 的外部条件均值平方也不能在这个模型的 \(n=B^2\) 端点趋零。

这个例子不具有固定作用的四维 Wilson 局部性，没有真群点规、F37 的小规范机制和 F2 的完整短圆行为。它给出的限制只针对上列已验证的输入。特别，不能据此断定原 Wilson 圆会在指定裸历史上出现同样的峰或端点障碍。

### 11.3　原历史、三类对照和待核查点

沿 [U 第 19.4 节](../physical-uniform147/README.md) 的限序，先定原相、有限物理前缀、几何、相容整步和所需观测，按原提取选择充分晚的外盒，再在各盒上取充分细的原格，最后才送层。各时间宽共享同一真空减法。每物理单位有 \(k\) 格，\(s\asymp\log k\)。DF2 的 \(R/k\to0\)，DF3 的 \(n/k^4\to0\)。即使 DF52 给出标准化样本误差的均方收敛，也未得到 \(k^4\) 乘六面期望差的原物理逐层上端。

| 对照 | 与本页结论的关系 |
|---|---|
| 紧 \(U(1)\) 与自由 Maxwell | 紧 \(U(1)\) 的整道时间缝可乘任意全局相位，单点绕时角均匀。点规维数、色收缩和 F44 不可照搬。三色两极化的自由 Maxwell 非零振子可以给 \(\pi^2/15\) 热系数。取纵向动量 \(2\pi/x\) 的横极化光子，方盒 \(x=Y\) 有 \(YE=2\pi\)，固定横宽 \(Y\) 再令 \(x\to\infty\) 则 \(YE=2\pi Y/x\to0\)。DF2 的裸斜率和 DF52 的局部共同随机量都不能区分两种极限，平坦角与通量还须另计。 |
| 四维共形 | Banks–Zaks 或热边界的 \(\mathcal N=4\) 还有物质作用和边界条件。F7–18 的条件截面、DF35 的三次项及 U92 的正转移要对实际权重重证。短轴四次热幂和斜率趋零不排除同比放大后非平凡的共形热表。 |
| 三维 Ising 型解禁闭 | 固定 \(R/k\to Z_c>0\) 才检验解禁闭临界宽度。DF1 在这样的长圆给每点 \(O_\delta(s^{-3/2+\delta})\) 误差，DF51 控制少量格胞的作用和，DF53 对分离差分有增益。三者均未确定中心相关、临界指数或跨 \(Z_c\) 的解析性。 |

本页没有推得原相的质量隙或无隙，仍缺真实冷端的慢谱控制、\(X_nJ_n=O(1)\)、\(b_n\to0\) 或对应单尺度 32。建议独立检查 DF6 的先后顺序，DF8 的接缝平坦运输，DF14 对低点方向的求导，DF21–24 的低块与短逆，DF32 的非对角插入，以及 DF42–44 中扣掉高斯梯度均值的合法性。若需要把 DF15 移入固定读数的上确界，或把 \(W_s\) 直接当成正算子，相关加强将得不到本页证明。

## 12　短圆上的有界绕时角源

本节只用 \(2\le R\le\beta^\gamma,\ 0<\gamma<3/8\)。将 F1 中的源函数写为 \(F_{\rm src}\)，以免和第 5 节的曲率记号重合。令
\[
 \Psi(U)=R^{-3}\sum_x F_{\rm src}(\phi_x),\qquad
   \phi_x=\arccos\operatorname{Re}\prod_{t=0}^{R-1}U_0(t,x),
 \qquad p_R[F_{\rm src}]=(RV)^{-1}\log\int e^{-sS+\Psi}\,dU.
\]
在 \(\|F_{\rm src}\|_\infty+\operatorname{Lip} F_{\rm src}\le B_0'\) 下，记 \(A_{R,F}=-\partial_s p_R[F_{\rm src}]\)。空间与裸区间同 DF1。对某个只依赖固定 \(\gamma,B_0'\) 的 \(c>0\)，有
\[
 \boxed{\quad
 sR^4|A_{R,F}-A_*(s)|
       +\frac{sR^3}{V}\left|\partial_s \log E_{R,s} e^\Psi\right|
       \lesssim_{\gamma,B_0'} s^{-c}.
 \quad}                                                          \tag{DF57}
\]
\(E_{R,s}\) 用无源原律。第二项等于 \(sR^4|A_R-A_{R,F}|\)，求导固定格数和 \(F_{\rm src}\)。因此也可把短圆带源期望与 DF2 允许的任意更长无源期望比较。不同角源在各自窗口内均匀，但未对 \(F_{\rm src}\) 求混合导数。

### 12.1　尺度和分母

按 F3、F56 的带源压强式取固定 \(\gamma<\gamma_1<3/8\) 的一个余量 \(c_1>0\)。选
\[
  0<\eta<\min(10^{-4},c_1/10,(3/8-\gamma_1)/10),\qquad
  u=2^{\lfloor\log_2(Rs^\eta)\rfloor},\qquad b=s^\theta ,
\]
最后取 \(0<\theta\) 充分小于 \(\eta\)。保留 DF4 的 \(\epsilon,h,d,L,\tau=1/u\)。始终有 \(R<u\)，保留整个时间圆，\(q=M/(Ru^3)+M/L,\ J=1+\log s+u/R\lesssim s^\eta\)。记
\[
 \begin{split}
 m_0&=
  \begin{cases}
        1,& R<s^{0.24},\\
        \epsilon+R^{-2},& R\ge s^{0.24},
  \end{cases}\\
 e_0&=q/M+\epsilon^2 m_0 J^2+\epsilon/R^3+s^{-c_1}/R^4,\\
 p^F&= p_0(s)+c_{\rm vac}/s+
    R^{-4}\max_\phi\{R^3 H_R(\phi)+F_{\rm src}(\phi)\}.
 \end{split}                                                       \tag{DF58}
\]
此处的 \(m_0\) 只是估计尺度。用 \(J\asymp s^\eta\)、\(u\asymp R s^\eta\)，
\[
 R^4 e_0\lesssim
   s^{-3\eta}+
   s^{-0.04+2\eta}+s^{-3/2+4\gamma+2\eta}
   +s^{-1+2\gamma+2\eta}+s^{-1/2+\gamma}+s^{-c_1}
    \lesssim s^{-3\eta},\qquad
 u^2 e_0\lesssim s^{-\eta}.
                                                                    \tag{DF59}
\]
另有 \(u\le\epsilon^{-3/4},\ J\lesssim\epsilon^{-1/4},\
 e_0\ge\epsilon^3 J^2\)。所有后续 \(C_b\) 只付有限固定幂。分母按 F3 在实际 \(s\) 取下端，开空间盒同样可按 DF17 的平铺证明。源沿完整时间列相加，删去跨空间盒面时未丢源。因此在单盒合格概率已证后，DF17 可取 \(p^F\) 和 \(C_b M e_0\)。

### 12.2　带源的真实小标架

说明怎样得到 DF8 所需的 \(Ch\) 标架。本节要用的是**带源**单盒事件。不能仅把无源的小坏概率乘整盒源权上端。

沿空间做第 2.1 节原周期反射，因每个空间点片的整个时间列都在同一片内，正源因子可各放半份在其两端。这里指指数因子为正，允许源函数变号。若 \(D\le R/2\)，空间反射后按 \(e^{2B_0' V/R^3}\) 付回全部源，再用无源 DF6。按空间块数相除只多 \(O_{B_0'}((D/R)^3)\)。若 \(D>R/2\)，只在空间开壁，空间补集源也约去。对保留空间体的分母用上一节平铺下端。分子按完整时间列留源。在上一层图半径为 \(d_t\) 时，图内任意场和 F17 无源条件均值场之间的角差至多 \(C R d_t\)，由三球双边不变距离及积的三角不等式。F35 的有角下端与均值场上的源合并正好给 \(p^F\) 的最大值上端。其线性曲率费用配到保留作用的一小部分，余下每点 \(O(\epsilon^2 R^{-4}\log^2 s)\)。这样在 F38 的两种分支中都仍能用无源 F17 计算各图的尾，新增每点费用为
\[
          O_{B_0'}(d_t/R^3+\epsilon^2 R^{-4}\log^2 s
                                      +s^{-c_1}R^{-4}).           \tag{DF60}
\]
这一步只比较同一图的场和它自己的均值场，没有用带源律满足强凸。分两档核对尺度。

1. \(R\ge s^{0.24}\)。从 F6 的 \(s_0\) 分级到本节的 \(u\)，仍有 \(u/s_0\gg b^3\)。\(t\le R\) 的后续图用 F68。\(t>R\) 时用 F72 的 \(\epsilon^3+\epsilon^4J^3+\epsilon^6u^4\lesssim\epsilon^3\) 和 F93 的 \(\Xi'=R^{-2}+\epsilon\)。其条件为 \(\epsilon^2u^2J\ll1\)、\(\sigma=b^{25}\max(R^{-1},\sqrt\epsilon)\)、\(\sigma R\ge b^{25}\)、\(\sigma^2\gg h+d\)、\(q_t/M\lesssim\sigma^4\)，均成立。F13 的 \(d^4u^4/s\) 也在 \(C_b\epsilon^3\) 内。乘 \(v_D\lesssim R u^3\)，费用至多 \(C_b(s^{-3/2+4\gamma+3\eta}+s^{-1+2\gamma+3\eta})=o(1)\)。后续图用 \(d_t=d\)，DF60 乘 \(v_D\) 至多 \(C_b(s^{-1/2+\gamma+3\eta}+s^{-1+3\eta}+s^{3\eta-c_1})=o(1)\)。初始图 \(t=s_0,\ d_t=\epsilon t b^{14}\)，需 DF60 时 \(R<2D\le64 b^3 s_0\)，故 \(R d_t\lesssim s^{-0.02}b^{17}\)。其余初始费用同第 2 节。
2. \(2\le R<s^{0.24}\)。只筛一次，\(D=32u\)，上一尺度取 \(t=u/2^{\lfloor2\log_2 b\rfloor}\)，于是 \(t\gg R\)，\(u\le s^{0.24+\eta}\)。初始图由 F41 和 F52 取整圆标架，\(d_t=\epsilon t b^{14}\)，面限 \(\epsilon b^5\)。这里 \(\epsilon t^2 b^{C}=o(1)\) 对所需固定幂成立。特别 \(d_t^2=o(\epsilon b^5),\ \epsilon b^5 d_t t^3=o(1)\)，\(d_t^2J+d_t^4 t^4=O(1)\)，所以 F 第 10.2.3 节粗高坐标上端适用，费用 \(O(M b^{24}/s)\)，恢复 \(c_{\rm vac}/s\) 也在其中。F35 这一步仍取有角版本。\(R D^3/s\lesssim s^{-0.04+3\eta}\)，DF60 乘 \(R D^3\) 至多 \(C_b(s^{-0.02+4\eta}+s^{-1+3\eta}+s^{3\eta-c_1})\)。均有严格余量。F38 的小曲率转 F51 用 F 第 13.1 节的初始同宽开提升及递归拼接，只需 \(b^6 D\epsilon b^{20}=o(1)\) 和起始层 \(b^{26}\min(D,s^{0.24})^{3/2}\epsilon=o(1)\)，此处也成立。

图数与截面费用仍按 \(v_D/v(t)\le C b^{12}\)，不乘 \(b\) 的未定大幂。F41 含实际角源，上一层失败并集仅在单盒内取。由此得与第 2 节相同的带源单盒结论。特别空间周期无整除要求。

### 12.3　分部和剩余项

在该盒上按 DF8–20 取代表与带噪声的低坐标。真实条件密度 DF19 多乘 \(e^\Psi\)。外边源只涉及外列，DF16 对其余跨壁因子仍成立。DF22 用 F35 的角下端，和 DF34 中的 \(\Psi\) 合并时照 DF60，半径为 \(d\)，得到共同的 \(M p^F\)。对真实代表 \(\Psi\) 沿 DF38 两个方向的导数绝对值都至多 \(C_b M\epsilon/R^3\)。这是因为一列有 \(R\) 根边，左速度至多 \(C_b\epsilon\)。可先在角变量作偶延拓、周期化和平滑，Lipschitz 常数和函数上界不增，光滑偶函数在两个端点可作群上光滑类函数。所有有限格积分再取一致逼近极限。因此没有要求角源在最大点唯一或可微。

给出 DF23–44 中原来用 \(\epsilon,\ u\asymp s^{3/8}b^{-300}\) 的几处替换，避免把 \(e_0\) 当成原来的 \(e\) 直接代入。

* 当 \(R\ge s^{0.24}\) 时取 \(\sigma^2=b^{50}m_0\)。DF23 的迹范数上端为 \(C_b M m_0 J\)，因为 \(q u^2/M\lesssim J/u^2\lesssim J m_0\)，传播长度仍 \(o(R)\)。DF24 中第二段的相对差要保留 \(\tau^2/\sigma^2\)，得
\[
  \operatorname{Tr}(W_s^2L_1^* L_1)/M
             \lesssim_b m_0 J+\tau^4/m_0^2 .                      \tag{DF61}
\]
  DF26 两端分别用 \(C_b m_0 J^2,\ C_b\sqrt{m_0 J}\,f\)，由相同迹比较、F65–67 和 \(R^{-2}\le m_0\)。当 \(R<s^{0.24}\) 时直接取 \(C_s=0,\ B_s=0,\ W_s=I\)，则 DF61 由 \(\operatorname{Tr} C\lesssim M\)。DF26 的新两端由 DF21、DF28 和 F15 的粗界即得，第二次分部方向恒零。
* DF27–32 的试点比较不变。DF33 首项的根号换成 \(\sqrt{m_0 J}\)，配方付 \(C_b\epsilon^2 m_0 J\)。DF34–36 的熵上端和 \(J_4,J_3,P_D\) 的比较都可取 \(e_0\)，因 \(\epsilon^3 J^2\le e_0\)。DF36 的第二行现在只用
\[
       [B(Y)-z_3]_2\lesssim_b u\sqrt{e_0}+\sqrt\epsilon\,J .
\]
  \(u^2 e_0=o(1)\) 有严格幂，故 \([\widehat B(Y)]_2\lesssim_b\sqrt J\)。上式平方乘 \(\epsilon^2\) 仍至多 \(C_b e_0\)。
* DF39–41 的 \(Q_F\) 项每点至多
  \(C_b\epsilon^2 u\sqrt{e_0}(u\sqrt{e_0}+\sqrt\epsilon\,J)\)。
  \(J_4\) 导数项至多 \(C_b\epsilon^3\sqrt J(J^{3/2}+u^2\sqrt{e_0})\)。二者均在 \(C_b e_0\) 内，由 \(u\le\epsilon^{-3/4}\)、\(e_0\ge\epsilon^3J^2\)。
* DF42 的平方上端由 DF61 改为 \(C_b(m_0 J^2+J\tau^4/m_0^2)\)。DF43 需要它乘 \(\epsilon^2\) 小于 \(C_b e_0\)。首项直接成立，次项因 \(m_0\ge\epsilon\)，\(J\tau^4\lesssim1/(Ru^3)\) 成立。试点梯度差和 DF44 的三次余项不变。

于是 DF45 对原带源律成立，误差 \(O_b(e_0)\)。DF59 以及最终 \(\theta\ll\eta\) 证明 DF57。此扩展没有把 DF48 的逐胞比较搬到带源律上。

DF57 仍处于第 11.3 节的短热宽。紧 \(U(1)\) 的缝相位对称和 Maxwell 方盒 \(YE=2\pi\)、固定横宽后 \(YE\to0\) 都未被这份角源导数判别。四维 Banks–Zaks 和热边界 \(\mathcal N=4\) 须另证含物质的带源压强和截面比较。固定 \(R/k\to Z_c>0\) 的三维 Ising 型解禁闭并不在 DF57 的范围内。这里也未把趋零的导数当成跨相解析性的证据。

## 13　进一步把全部无源误差降到压强值的量级

回到 DF1 的无源积分和量词。本节证明
\[
   \boxed{\quad
     s|A_R(s)-A_*(s)|
       \le C_\delta\beta^\delta
              \left(\frac1{\beta R^2}+\frac1{\beta^{3/2}}\right).
   \quad}                                                        \tag{DF62}
\]
改进在 \(R<s^{3/8}\) 一侧。高斯配对在单个协方差差上先保留正性，三次向量再保留奇偶抵消。DF62 不需要 DF57。相应地在 DF47 可取第三种
\[
                  a_R=C_\delta s^\delta(s^{-1}R^{-2}+s^{-3/2}).
                                                                    \tag{DF63}
\]
DF48–53 均保持。因此 DF50 的上端在全体 \(R\ge2\) 可用 \(n\le s^{-\eta}\min(s^2 R^4,s^3)\)，\(\eta>0\) 固定。仍须满足 DF50 其余条件。对 \(R=2\) 这里只给余项上端，没有识别它的实际二阶系数。

### 13.1　采用 F88 的最长标架

取 \(0<\theta<\min(10^{-10},\delta/10^8)\) 充分小，\(b=s^\theta\)。下文用 F 第 13.1 节时可令 \(\rho=2\cdot10^6\theta\)，满足 \(\theta<\rho/10^6\)。当 \(R\ge s^{3/8} b^{-2\cdot10^6}\)，DF1 已给所需上端，因第一项至多 \(s^{-3/2}b^{4\cdot10^6}\)，先在 DF1 使用最终损失的一半。余下整数 \(R\ge2\) 取
\[
 \begin{split}
 m&=\epsilon+R^{-2},\qquad e_1=\epsilon^2 m,\qquad
 u=2^{\lfloor\log_2[b^{-300}\min((sR)^{1/3},s^{1/2}R^{-1/3})]\rfloor},\\
 J&=1+\log s+u/R,\quad \tau=u^{-1},\qquad q=M/(Ru^3)+M/L.
 \end{split}                                                       \tag{DF64}
\]
此处 \(m\) 是标量误差尺度。时间完整保留。由两候选交于 \(R=s^{1/4}\)，得
\[
 \begin{gathered}
  u/R\gtrsim b^{500},\qquad J\asymp u/R,\qquad
    q/M\asymp b^{900} e_1,\qquad u\le s^{5/12} b^{-300},\\
  \epsilon^2 u^2 J\lesssim b^{-900},\quad
  \epsilon^2 J^3\lesssim b^{-900}m,\quad
  J/u\lesssim\sqrt m,\quad u^2\sqrt{e_1}\lesssim\sqrt J .
 \end{gathered}                                                     \tag{DF65}
\]
下文 \(C_b\) 仍可付固定幂。对需要吸收的 \(\epsilon^2u^2 J\) 项要核对具体幂，不能只用 \(O_b(1)\)。

**原标架。** 由 F88–95 和第 2.1 节的原空间反射，给定工作盒仍有相同好事件。下面列必要的变化。初始尺度 \(s_0=2^{\lfloor0.24\log_2s\rfloor}\)。\(R<s_0\) 时用 F52、F54 的整圆初始图，\(s_0\le R\) 时用开提升。每级仍有倍率 \([b,b^3]\)。对 \(D\le R/2\) 做 DF6 时在 DF7 中保留 \(s^{-1+\theta}R^{-2}\) 这项，乘 \(D^4\) 后至多 \(s^{-1+\theta}R^2=o(1)\)。\(t\le R\) 的后续图用 F68，因为 \(R\le s^{3/8}b^{-2\cdot10^6}\)。\(t>R\) 的后续图满足 F89，按 F95 用 \(O(b^{220}e_1)\)，乘 \(v_D\le C b^{12}Ru^3\) 后有 \(b^{-668}\) 余量。初始粗费仍由 \(b^{42}s^{-0.04}\) 控制。F51 的递归只用 \(b^{26} u\epsilon=o(1)\) 及起始开盒条件，见 F 第 14.4 节。因而第 2 节的任意周期论证适用。DF8 的平滑中心、DF9–21 的完整截面和低读数均保持。DF17 的 \(e\) 换成 \(e_1\)，直接用 F87。DF22 需以 F90 或 [U53–55](../physical-uniform147/README.md) 的压缩点逆行界替换 F14 的粗界，按 F 第 11.1 节添行后，额外只付 \(C M\epsilon^2d^2 J+O(Ms^{-9})\lesssim_b M e_1\)。此处不能再留 \(M\epsilon^2 d^4u^4\)。

**高斯常数。** 用 F93 的纯高定标。完整 \(C\) 恢复低块的迹费 \(q u^2/M\lesssim J/u^2\)，在三次张量多付 \(J\) 也只到 \(J^2/u^2\lesssim m\)。DF26 改为
\[
     |c_Q-c_{\rm vac}|\lesssim_b m,\qquad
                 M^{-1}|E_\gamma Q_F|\lesssim_b\sqrt m\, f .        \tag{DF66}
\]
这里 \(f=\|F_*\|/\sqrt M\)。若 \(R<b^{50}\) 只须 \(O_b(1)\) 和 \(O_b(f)\)，由 DF31 后的 \([z_3]_2\lesssim_b1\) 及局部条目上端即可。另由 F73，DF27 最后一项的 \(J\) 可换成 \(O(1+\log s)\)。确实对 \(L_1\) 奇异值，按逆平方 \(\asymp w^2,\ \tau\lesssim w\lesssim1\) 分段，个数 \(\lesssim M(w^4+w^3/R)\) 由 DF21 和 F73 得，每段乘 \(w^{-3}\) 至多 \(O(M)\)。点逆 \(Z_a\) 也有同一奇异值三次和上端，见 F 第 12.1 节。因此 DF34、DF35 及 DF37 的三阶余项只付 \(C_b M\epsilon^3\)，可取 \(C_b M e_1\)。

### 13.2　直接控制 \(\operatorname{Tr}(W_s^2 A)\)

\(R\ge b^{50}\) 时用 \(\sigma=b^{25}\sqrt m\)，\(B_s,W_s,C_s\) 按 DF23。保留最大范数与算子界，\(\sigma^2\gg h+d\)，\(\tau\le\sigma\)。本节以
\[
                        \operatorname{Tr}(W_s^2 A)\lesssim_b M m  \tag{DF67}
\]
代替先用 DF24 再乘 \(J\) 的做法。\(\operatorname{Tr}A\lesssim_b M\) 由 DF31 后的行尾论证。若 \(R<b^{50}\)，置 \(B_s=C_s=0,\ W_s=I\)，DF67 因 \(m\ge b^{-100}\) 成立。

按 DF24 后的分解，分别估计每一段 \(W=\mathcal B(\Delta X)\) 的 \(\|W A^{1/2}\|_{\rm HS}^2\)。所有段算子范数有界。任一 \(O(q)\) 秩段只付
\[
                O(q \|A\|)\lesssim q J u^2\lesssim M J^2/u^2
                                   \lesssim M m .
\]

* \(C\to C_a\)。矩阵 \(W=I-\mathcal B(C_a)\) 在零和一之间，故 \(\operatorname{Tr}(W^2 A)\le\operatorname{Tr}(WA)\)。后者正是用 DF25 的**边坐标**张量作 F32 的三根收缩，三根为 \(E_c'=C-C_a,C,C\)，不带 F32 的因子三。按 F75，\(E_c'\succeq0,\ E_c'\preceq C\preceq{\rm const}\,R_0,\ \operatorname{Tr}E_c'\lesssim M\sigma^2\log s\)。计数可用上一节的完整 \(K^2\)，不需高低链同时对角化。照 F76 把后两根增到常数倍 \(R_0\)，分 \(\mathcal A_0+\tau^2\) 的二进频带。若较大频率 \(w\ge\sigma\)，该根上控为 \(O(w^{-2})I\)，另一根的邻项至多 \(O(w^2+w/R)=O(w^2)\)。每组三根费用 \(\lesssim\operatorname{Tr}E_c'\)。若后两频率都小于 \(\sigma\)，把首根也放大到 \(R_0\) 后分带。最大频率 \(v\) 那条根给 \(O(v^{-2})I\)，其余两条频率 \(v_i\le\min(v,\sigma)\)，费用
  \(O(Mv^{-2}(v_1^2+v_1/R)(v_2^2+v_2/R))\lesssim M\sigma^2\)。
  所有放大均在同一两端张量的正张量积二次型内。按组求和得 \(O_b(M m)\)。
* \(C_a\to C_g\)。先只把 \(B_*W_*\) 回到 \(B_0\)，保留 \(\tau^2 T_2 T_2^*\) 的低边块和 \(\sigma^2 I\)。相对差 \(O(d/\sigma)\)，于是费用 \(\lesssim(d/\sigma)^2\operatorname{Tr}A\lesssim_b M m\)，用 \(\epsilon\le m\)。再将低边块改成 \(D_0 D_0^*\) 在 \(\mathcal S\) 上的压缩，这两份都是 \(O(q)\) 秩。后者因 \(D_0^* \mathcal S\) 落在低点谱。逆差的秩仍受控制。
* \(C_g\to C_p\)。此段差取正向。F27 中含 \(B_0 D_0\)，DF8 使正段迹上端改成 \(O(M J h/u)\)。按 \(A\preceq{\rm const}\,J L_1^*L_1\) 多乘一个 \(J\)，仍至多 \(O(M m)\)，因 \(h u=o(1)\)。
* \(C_p\to C_s\) 直接用秩。

合并即 DF67。这一步同时需要平滑中心和三根一起计数。

### 13.3　带矩阵插入的高斯配对

和 DF28 一样，对固定图和读数下的有界对称阵 \(D\)，有
\[
 \begin{split}
  [L_1D z_3]_2&\lesssim J,\qquad
      [B'(D z_3)z_3]_2\lesssim uJ^2,\qquad
      [\nabla J_4(g)]_2\lesssim\sqrt J ,\\
             |E_\gamma z_3^*D t(z_3,z_3)|&\lesssim M J^3 .
 \end{split}                                                       \tag{DF68}
\]
第三个上端由 DF28 的证明直接读出，梯度平方只用了 \(\operatorname{Tr} C^2\)。

写 \(C_D=L_1 D L_1^*\)，由 DF27、DF28 有
\[
   {\rm Cov}_\gamma(L_1 D z_3)\preceq{\rm const}\,J C_D^2,\qquad
      \operatorname{Tr} C_D^2\lesssim M J,\qquad
                  \sum_i ((C_D^2)_{ii})^2\lesssim M J^2 .
\]
最后一项需要对角上的平方。由 DF21，\(C_D=R_0^{1/2}U R_0^{1/2}\)，\(\|U\|\lesssim1\)。对实对角阵 \(a\)，
\[
 |\operatorname{Tr}(a C_D^2)|
 \le\|R_0^{1/2}aR_0^{1/2}\|_{\rm HS}\|U R_0 U\|_{\rm HS}
 \lesssim (\operatorname{Tr} a^2 R_0^2)^{1/2}\sqrt{M J}
 \lesssim\|a\|_{\rm HS}\sqrt M\,J .
\]
中步对 \(a_i a_j\) 用两份平方平均。取对偶即得。中心二次高斯式的四阶矩至多方差平方的 15 倍，见 F92。因此
\(\sum_i E_\gamma |(L_1 D z_3)_i|^4\lesssim M J^4\)。将 \(L_1 D z_3\) 和 \(L_1 z_3\) 在同面上相乘再左乘 \(L_1^*\)，即得第二个上端。

最后用 \(E_\gamma(z_3)_i(z_3)_j(z_3)_k=8\operatorname{Tr}(t_i t_j t_k)\)。代入 DF68 左端，除因子八外是两份张量
\[
        \sum_{i,l} D_{il}t_{ljk}t_{iab},\qquad
                         \sum_c t_{jbc}t_{kca}
\]
在 \(j,k,a,b\) 上的内积。各自平方和是 \(\operatorname{Tr}(A D A D)\) 和 \(\operatorname{Tr}A^2\)。用 DF27 得结论。这一步避免了在六次期望上付 \(u\)。

### 13.4　重做条件熵比较

将 DF31 中的 \(a_D\) 换成 \(\rho=\sqrt{D'/M}+\epsilon^2 J^{3/2}\)。DF68 的第二个界和 \(\epsilon u\sqrt J\lesssim1\) 给
\[
 [\Delta]_2\le 2\sqrt{2D'/M}+C_b\epsilon^2 J^{3/2},\qquad
 [B(Y)-z_3]_2\lesssim_b u\rho+\epsilon J^{3/2}.                    \tag{DF69}
\]
这里一次试点的三阶费用 \(\epsilon^3 u J^2\) 已被二阶吸收，逆 Lipschitz 常数仍至多二。DF31 的 \(v,L_1v\) 两项相应保持。DF32 中的三类 \(P\) 改成
\[
  M^{-1}|E_c P(Y)-E_\gamma P(g)|
       \lesssim_b J^{3/2}\rho+J u^2\rho^2+\epsilon^2 J^3.          \tag{DF70}
\]

事实上 \(v=\Delta-\epsilon z_3\)，梯度同 \(z_3\) 相乘全为奇式。\(J_4,\ \|B'\|_{\rm HS}^2\) 的二阶费用均至多 \(C_b J(u^2\rho^2+\epsilon^2 J^2)\)，见 DF32。对 \(P_D\)，DF32 分解中的 \(v^*B'(D z_3)v\) 展开为三份。双 \(\Delta\) 用 DF29 和 DF27 至多 \(C_b u^2 [\Delta]_2^2\)。混合项用 DF68 至多 \(C_b\epsilon u J^2\rho\)，被右端首项吸收。双 \(z_3\) 由 DF68 最后一个式子控制。末尾平方项直接用 DF69。这给出 DF70。

DF33 由 DF66 改成 \(C_b f(\sqrt m+u\rho+\epsilon J)\)。代回 DF34–35 后，DF70 乘 \(\epsilon^2\)，一次项配平方的附加费用 \(\epsilon^4J^3\lesssim e_1\)，DF33 配方余下的常数项 \(\epsilon^2m+\epsilon^4J^2\lesssim e_1\)。为明确吸收 \(D'/M\)，先在含 \(J^{3/2}\sqrt{D'/M}\) 的一次项用固定小常数配方。其余二次项的系数至多
\[
                   C b^{84}\epsilon^2 Ju^2=o(1).
\]
逐项看，DF69 的 \(\sqrt{D'/M}\) 系数有固定上端，\(Y\to g'\) 上的 \(B\) 差至多 \(C u b^{42}\|\Delta\|\)。局部四次的边 Hessian 至多 \(C b^{84}\)，\(\|B'\|_{\rm HS}^2\) 的二次系数由 DF27 自带 \(J\)，双 \(\Delta\) 的 DF29 只乘 \(C b^3\)。DF33 的两组边最大范数至多 \(C b^{42}\)，配方时平方。来自 \(\rho\) 的常数部分可另付 \(C_b\)。这样由 DF65 可作吸收。DF30 以 \(e_1\) 代 \(e\) 成立，DF36 的多项式比较也以 \(e_1\) 成立。

### 13.5　两次分部的末端

在包含图和读数的总平均下，
\[
  [\Delta]_2\lesssim_b\sqrt{e_1},\qquad
  [L_1 v]_2\lesssim_b u\sqrt{e_1},\qquad
  [B(Y)-z_3]_2\lesssim_b u\sqrt{e_1}+\epsilon J^{3/2}
                                          \lesssim_b\sqrt m.
\]
这里用了 \(\epsilon J\lesssim u\sqrt{e_1}\)。条件中心化的更换保持。DF37–39 照用。DF40 的 \(Q_F\) 余项除以 \(M\) 至多 \(C_b\epsilon^2 u\sqrt{e_1}\sqrt m\lesssim_b e_1\)。

对 \(J_4\) 导数先扣掉奇式 \(dJ_4(g)[B_s z_3]\)。由 DF68 和上式，
\[
 [L_1B_s\widehat B(Y)]_2
     \lesssim_b J+u^2\sqrt{e_1}+\epsilon u J^{3/2}\lesssim_b J .
\]
在 \(g\) 用梯度对向量差，在 \(g\to Y\) 用边 Hessian 对 \(L_1v\) 和 \(L_1 B_s\widehat B(Y)\)。故除以 \(M\) 并乘原有因子后误差至多
\[
        C_b\epsilon^3\big\{\sqrt J(u\sqrt{e_1}+\epsilon J^{3/2})
                                 +J u\sqrt{e_1}\big\}\lesssim_b e_1,
\]
用 \(J/u\lesssim\sqrt m,\ \epsilon^2u^2\lesssim1\) 和 DF65。得 DF41。

最后 DF42 的中心梯度由 DF67 给 \(O_b(\sqrt m)\)。试点梯度差按 DF28、DF68 至多 \(C_b(\epsilon J^{3/2}+\epsilon^2uJ^2)\lesssim_b\sqrt m\)，其中用了 \(B'(z_3) W z_3=B'(W z_3) z_3\)。DF43 费用变为 \(C_b(\epsilon\sqrt m\sqrt{e_1}+\epsilon u e_1)\lesssim_b e_1\)。DF44 的试点三次余项用 DF68，\(\epsilon^4 J^3\lesssim e_1\)。合并 DF66 及 DF45 后每点误差即 \(C_b e_1\)。选好 \(\theta\) 后得 DF62，重做 DF46 的积分即给 DF63。

这项加强保持第 11.3 节的三类对照。紧 \(U(1)\) 与 Maxwell 的方盒和固定横宽后取纵限仍须分开。四维共形控制仍可有非零热压强与消失的同类斜率。三维 Ising 型解禁闭在 \(R/k\to Z_c\) 的读数没有相应的 \(R^4\) 归一上端。DF62 没有给出原隙。

## 14　让反测保留全部短圆压强和绕时角律

第 11.2 节的显式模型在小 \(R\) 缺少 F2 热项。还可直接在同一只 Wilson 圆上附加一个独立因子，得到更窄的反测。其额外权依赖 \(\beta\)，以时间方向为特选轴，空间边取 \(b_0\) 的倍数，满足 DF1 的下端。这样**全部整数 \(R\ge2\)** 都可使用，\(R\) 本身无须整除。该反测沿用 Wilson 侧已经成立的结论，若对 DF1 或 DF62 暂持保留，可先只用 U2、U95、F3、F79、F87。

仍取第 11.2 节的 \(b_0,B,N\)。保留真实的 \(SU(2)\) 场，同时引入该节**仅时间方向**的二态链，链的基准场由 \(3/2+1/N\) 改为 \(3/2+d_0/N\)，其中 \(d_0\in\{-1,0,1\}\)，\(P\) 不变。无 \(y_c\)。以 \(a\) 表横向粗格点，给 \(c=(t,x)\) 取
\[
 \begin{split}
    S_c^{[d_0]}&=S_c^\square+
                   (\beta B)^{-1}\sum_a w_a^{(0)}(x)\sigma_a(t),\\
    p_R^{[d_0]}[F_{\rm src}]&=p_R[F_{\rm src}]+g_R^{[d_0]}(s),\\
    g_R^{[d_0]}(s)&=\frac1{BR}\log(\lambda_+^R+\lambda_-^R),
       \qquad h=3/2+d_0/N-s/\beta .
 \end{split}                                                       \tag{DF71}
\]
根按 DF54 的同一 \(T(h)\)，\(g_\infty=B^{-1}\log\lambda_+\)。不用角源时略去方括号内的源。对 \(s\) 求导时 \(\beta,b_0,B,N,d_0\) 全固定。原格点规只作用到 Wilson 因子。固定错位时普通时间转移正是 Wilson 转移和 \(V/B\) 个 \(T(h)\) 的张量积，取最大根相乘。均匀胞权下任一错位有完全相同的配分函数和压力，若要求平移不变可按第 11.2 节对错位作外部概率混合。以下的标量热迹均可以用一份固定错位的转移读出。

链的自由度也可以用相邻点约束表示。固定错位后，在每个 \((t,x)\) 存所有 \(w_a^{(0)}(x)>0\) 的比特，每点至多八个。在一张时间片内，相邻点都存同一 \(a\) 的地方约束比特相等。每个 \(a\) 的支撑是一只连通开立方体的格点集，因原光滑函数在内部正且 \(N_i\gg b_0\)，故每片每个 \(a\) 恰剩一个自由比特。在该立方体中心用一根时间边付 \(P\) 及基准场，DF71 的附加胞作用在各点直接读。这与原链逐配置等价。这里局部约束和系数随 \(\beta\) 和周期错位变化。没有得到一个固定平移不变的纯规范作用。

### 14.1　保留了哪些输入

在 \(s\in[\beta/2,3\beta]\) 上有
\[
 \begin{split}
   0\le g_R^{[d_0]}&\le C/B,\qquad
    0\le g_R^{[d_0]}-g_\infty^{[d_0]}\le(\log2)/(BR),\\
   0\le-s(g_R^{[d_0]})'&\le 3/B,\qquad
                     (g_R^{[d_0]})''\ge0 .                       \tag{DF72}
 \end{split}
\]
第一行用根的有界性及 \(\lambda_+\ge1\)，第二行按链占据数的均值和方差。由此逐项得到下列保留。

* U1 的单侧比热，U2、DF1、DF62 以及 F79 配 F87 的**绝对压强**余项全保持，因 \(B^{-1}\lesssim\beta^{-3/2}\)。对 \(2\le R\le\beta^\gamma,\ \gamma<3/8\)，\(R^4/B\lesssim\beta^{4\gamma-3/2}\)，故 F3 含源式、真空减法下的短圆主项、DF2 和 DF57 仍有各自的正幂误差。任意只读 Wilson 场的观测，包括整条格上的联合绕时角分布和其对 \(s\) 的导数，在源存在或为零时都**逐格完全相同**。
* U92 仍对任意同时升降的 \(s_c\ge0\) 成立，把 Wilson 的 U92 与 DF54 后单份时间链方向的 Schatten 和 Jensen 不等式相加即可。因此 DF48–49 也成立。DF53 单独对新增的协方差沿时间用两根谱，沿空间用光滑权差分和横向紧支撑，如第 11.2 节。独立性消去交叉项，错位没有均值贡献。
* DF50 中 \(\sqrt n\,a_R\to0\) 蕴含 \(\sqrt n/B\to0\)，故在 DF51 的尺度下，链项绝对值至多 \(C\sqrt n/B=o(1)\)。可先把全部链和错位加入读数，仍是 Wilson 侧允许的独立随机种子。对原条件和作已读的小平移，条件熵不变，二次矩改动为 \(o(1)\)，条件密度差新增至多 \(C\sqrt n/B\)。去掉额外读数只减少联合 KL，均方条件均值亦然，密度用条件混合。于是 DF51–52 保持。同一论证直接由 U95 获得其原窗口，此时扣各自的真均值，新增平移至多 \(C\sqrt n/B\)。

### 14.2　同时破坏真空差、两条有限圆差和整盒比热上端

取 \(s=3\beta/2\)，空间三边均 \(N\)。作用均值记 \(A_R^{[d_0]}=-\partial_s p_R^{[d_0]}\)。对 \(t=1,2\)，用 DF55 的根以及 \(h\mapsto-h\) 时两根同乘一个标量，得到
\[
 B s\big[(A_{tN}^{[d_0]}-A_\infty^{[d_0]})
                           -(A_{tN}-A_\infty)\big]
             \ \longrightarrow\ -d_0\,\frac{3}{2(1+e^t)} .        \tag{DF73}
\]
在 \(d_0=0\) 时左端严格为零。这里不假设 Wilson 差的大小或符号。令
\(a_t=3/[2(1+e^t)]\)，选择固定 \(0<c_0<(a_1-a_2)/4\)。三份 \(d_0\) 给出的放大真空差两两至少隔 \(a_1+o(1)\)，放大 \(N,2N\) 差两两至少隔 \(a_1-a_2+o(1)\)。每一种差至多排除一个 \(|\cdot|<c_0\) 的值。因此对每个充分大 \(\beta\) 至少有一个 \(d_0\) 同时满足
\[
   B s\min\big\{|A_N^{[d_0]}-A_\infty^{[d_0]}|,
                |A_N^{[d_0]}-A_{2N}^{[d_0]}|\big\}\ \ge\ c_0 .
                                                                    \tag{DF74}
\]
也可沿整数 \(\beta\) 取无穷子列使所选 \(d_0\) 不变。这两份结论都与 \(N\asymp e^\beta\) 下 \(N^4\) 放大的一致有界性冲突。用于选 \(d_0\) 的间距完全由链根给出。

对 \(R=N,2N\)，记一条链的平均占据为 \(\overline\sigma\)。非恒链权如 DF56 后为 \(O(N^{-2})\)，两份恒链权为 \(1,e^{t d_0}\)，故三种 \(d_0\) 一致有 \(\operatorname{Var}\overline\sigma\ge c>0\)。因此
\[
       s^2 (p_R^{[d_0]})''\ \ge\ s^2 (g_R^{[d_0]})''
        = (s/\beta)^2(R/B)\operatorname{Var}\overline\sigma
        \ \ge\ c R/B.                                             \tag{DF75}
\]
同一格胞数 \(n=B^2\) 的室外条件均值反测仍成立，给定错位和室外各一份所需链比特时，Wilson 项的条件均值为常数，沿第 11.2 节的方差下端即可。这里未给积模型在该端点的 TV 下端，DF56 用到的统一二次矩上端尚未从 Wilson 侧得到。

DF71–75 只检验这些数值输入和条件抽样结论。额外因子保留了温度转移的正性和所有 Wilson 场统计，改变了被求导的总作用。它依赖 \(\beta\)，有附加离散自由度及横向硬约束。未验证额外变量的全部空间反射正性，也没有让它们满足原积分的点规和分部恒等式。这份反测不能否定原 Wilson 冷端可能有更强的控制。对原隙仍沿第 11.3 节分开紧 \(U(1)\) 与 Maxwell 的方盒和固定横宽纵限、四维共形以及三维 Ising 解禁闭。

## 15　长圆上的短裸区间和大室条件耦合

这一节回到**原 Wilson 积分**，无源。将 U91 的整盒平均缩到可以随 \(\beta\) 趋零的裸区间，同时去掉室形限制，允许实际**未扣外部条件均值**的格胞和。两只热圆共用一次裸参数抽样。第 15.3 节另列共用同一真空中心所需的格胞数上端。长圆各式只需 DF1，无须 DF62 的短圆加强。

### 15.1　所有格胞权的最大协方差根

取固定有限格。任意确定实格胞权 \(v\) 都有
\[
 \boxed{\qquad
   \sup_{\sum_c v_c^2=1}
    \operatorname{Var}_s\!\left(s\sum_c v_c S_c^\square\right)
                  =s^2 p_R''(s).
 \qquad}                                                         \tag{DF76}
\]
确实 U92 沿 \(s_c=s(1+t v_c)\) 在 \(t=0\) 取到等号，两边都是局部光滑函数。将右端减左端作二阶导数给上端。常值单位向量由 \(S=\sum S_c^\square\) 给等号。这里没有支持大小限制。若要仅靠 DF46 在**指定**裸参数处控制右端，DF48 的支持限制仍然存在。

令 \(I=[s_-,s_+]\subset[\beta,2\beta]\) 是任意正长闭区间，\(w=s_+-s_-\)，\(\langle\cdot\rangle_I=w^{-1}\int_I(\cdot)\,ds\)。所有格数在 \(I\) 上固定，仍满足 DF1 的下端。对任意固定 \(\delta>0\)，有
\[
 \begin{split}
  \left\langle |s^2p_R''(s)-9/2|\right\rangle_I
   \le C_\delta\beta^\delta\left[
      \beta^{-1}+\beta^{-1/2}R^{-2}
                    +\frac{\beta^{-1/2}+R^{-2}}w\right].
 \end{split}                                                       \tag{DF77}
\]
用 U1 上控负部。令 \(p_*=p_0+c_{\rm vac}/s\)，\(d=p_R-p_*\)。对有符号的剩余部分直接用
\[
       \int_I s^2d''(s)\,ds
              =[s^2 d'(s)]_{s_-}^{s_+}-2\int_I s d'(s)\,ds .
\]
DF62 给 \(\sup_I s|d'|\lesssim_\delta\beta^\delta(\beta^{-1}R^{-2}+\beta^{-3/2})\)。显式曲率 \(s^2p_*''-9/2=2c_{\rm vac}/s\)。结合绝对值等于原量加两倍负部即得 DF77。只用 DF1 时末一项分子改成 \(\beta^{-1/2}+\beta^{1/4}R^{-2}\)。特别当 \(R\ge\beta^{3/8}\)，长圆档不变。

### 15.2　任意大室，先分别扣整盒真均值

考虑任一列 \(R\ge\beta^{3/8}\)，\(w\ge\beta^{-1/2+\xi}\)，\(0<\xi<1/2\) 固定。用 DF62 还可改成 \(R\ge\beta^{1/4}\)。室 \(D\) 和读边按 DF50，保留
\[
                  \zeta+q_0/n\to0,\qquad n\log\beta/\beta\to\infty .
\]
**没有 \(n\) 的额外上端。** 室、读数策略可依 \(s\) 可测变化，极限条件一致，室形在给定 \(s\) 后仍须预定。写
\[
          W_R=\frac{s}{\sqrt n}
                    \left(\sum_{c\in D}S_c^\square-nA_R(s)\right).
\]
则
\[
 \boxed{\quad
 \begin{split}
 \Big\langle
    |E_s W_R^2-9/2|+E_s|E_s[W_R\mid\mathscr T]|^2
    +D_{\rm KL}(P_s^{W_R,\mathscr T}\Vert\nu_0\otimes P_s^{\mathscr T})
       +E_s\sup_y|f_{W_R\mid\mathscr T,s}(y)-\nu_0(y)|
               \Big\rangle_I \longrightarrow0 .
 \end{split}
 \quad}                                                          \tag{DF78}
\]
整盒比热在 DF77 内先按一只固定格计算，未在该积分内再对不同时长取上确界。可对任意有界个固定格同时使用。

证明时在 U94 中以 DF76 代 U93。令 \(a_0=\sqrt{|D^\circ|/n}\)，取 U94 的 \(Z',V'\)。按 U59、U68 的交项计算，
\[
 \begin{split}
 & |E_s W_R^2-9/2|
      +E_s|W_R-a_0 Z'|^2
      +E_s|E_s[W_R\mid\mathscr T]|^2+E_s|V'|^2\\
 &\qquad\le C\{|s^2p_R''(s)-9/2|
           +\lambda_s(R)+\zeta+\sqrt{q_0/n}+n^{-1/2}\}.
 \end{split}
\]
实际上 \(E_s|W_R-a_0 Z'|^2=E_s W_R^2-9/2\) 加上右端除整盒比热外的误差，且左边这个平方就是外部条件期望的平方加 \(a_0^2 E_s|V'|^2\)。所以上界只需 DF76，另一边由非负得到。取 \(\delta<\xi\)，DF77 使上述各项的平均都趋零。按 U88，条件微分熵下端仍为 \(h(\nu_0)-o(1)\)，因为平均条件熵的下端在每个 \(s\) 成立，\(a_0\to1\)。代入 \(-\log\nu_0(y)=\log(3\sqrt\pi)+y^2/9\) 给联合 KL 的平均。密度差按 U95 的证明，用 \(U69,U86\) 的一致余项与条件高斯平移误差，再对 \(I\) 用 Cauchy。这给 DF78。尤其全体外部边对这一份作用和的互信息在 \(I\) 上平均趋零。

在两只给定热圆上取相同 \(n\)，满足上述条件。把 \(s\) 在同一 \(I\) 上均匀抽一次。给定 \(s\) 后，按 DF52 可为两份记录选任意可测耦合，再为余下的边选条件耦合。令 \(S_i^\square(D_i)=\sum_{c\in D_i}S_{i,c}^\square\)，有
\[
 \begin{split}
 \Pr\{S_1^\square(D_1)-S_2^\square(D_2)
                      =n(A_{R_1}(s)-A_{R_2}(s))\}&\to1,\\
 E\frac{s^2}{n}
 \left| S_1^\square(D_1)-S_2^\square(D_2)
                      -n(A_{R_1}(s)-A_{R_2}(s))\right|^2 &\to0 .
 \end{split}                                                       \tag{DF79}
\]
这里 \(E,\Pr\) 包括共同的 \(s\)。确实平均条件 TV 趋零，联合抽样后两个实值的边缘都收敛到同一高斯且二次矩收敛，故按 DF52 有平方一致可积。即使 \(n\asymp k^4\) 此式也适用，前提是两圆容得下这些室。右边保留的真实温度差仍未知。

### 15.3　共同真空中心和不作平移的两份作用和

令 \(R_0\ge\beta^{3/8}\) 为时长下限。用相同三维空间的普通首根当基准。对任何 \(0<w\le\beta\)，有
\[
 \boxed{\quad
 \left\langle\sup_{R\ge R_0}
        s^2|A_R(s)-A_\infty(s)|^2\right\rangle_I
  \le C_\delta\,\frac{\beta^{-13/8+\delta}}{R_0w}
                                        (1+w/\sqrt\beta).
 \quad}                                                          \tag{DF80}
\]
这一式先取所有长圆的上确界。也可以把 \(R_0\) 换成 U33 的最短边下限 \(\ge\beta^{3/8}\)，取 U33 全部允许的盒与同一 \(A_{\rm th}\) 比较。

证明按 U34，改用局部斜率长度。写 \(x=s/\beta\)，在 \(I/\beta\) 上对各压强统一减 \(p_*(\beta x)\)，加 \(b_\infty x^2/2\)，\(b_\infty=C(1+\log\beta)^2/\beta\)。U1 保证共同凸性，真空或四轴极限由凸极限。U33 或 F110 给相对基准的函数值差
\(D\le C_{\delta'}\beta^{-9/8+\delta'}/R_0\)，必要时按各盒减去与 \(x\) 无关的热常数。DF1 和基准两侧导数界使**该小区间内**所有斜率段都落在
\[
     b_\infty[s_-/\beta,s_+/\beta]+
               [-C_{\delta'}\beta^{-3/2+\delta'},
                            C_{\delta'}\beta^{-3/2+\delta'}] .
\]
其长至多 \(C_{\delta'}\beta^{-3/2+\delta'}(1+w/\sqrt\beta)\)。对每个允许斜率 \(z\) 用 F111 的子水平集论证，基准减 \(zx\) 在离最小值至多 \(2D\) 的两支总变差不超过 \(4D\)。直接在 \(I/\beta\) 内计算最小值即可。因此斜率差平方上确界的 \(x\) 积分至多 \(8D\) 乘刚得的总长度。换回 \(s\) 并除 \(w\)，缩小 \(\delta'\) 即得 DF80。真空下限按时间取时无需把很长的时间再截到最短空间轴。

在 DF78 的长圆条件下，两圆用同一三维空间，时长至少 \(R_0\)。再设某个固定 \(\eta>0\) 使
\[
                  n\le \beta^{-\eta}
                         \frac{ R_0 w\,\beta^{13/8}}
                                  {1+w/\sqrt\beta}.                \tag{DF81}
\]
则 DF78 可把两只 \(W_R\) 中的 \(A_R\) 同时换成同一个 \(A_\infty\)。这样 DF79 两行中的 \(n(A_{R_1}-A_{R_2})\) 都可换成零，重新按共同中心作条件耦合即可。确实 DF80 乘 \(n\) 后趋零，平移的平均平方趋零，仍不改变条件熵，密度差用平移的一次矩。以最短边为下限时同理用共同 \(A_{\rm th}\)，此时空间格也可不同。\(w=1\) 时上端可取常数倍 \(R_0\beta^{13/8-\eta}\)，全段上可取常数倍 \(R_0\beta^{17/8-\eta}\)。这在 \(R_0\asymp k,\ \beta\asymp\log k\) 时超过任何固定的 \(\beta\) 次幂。DF81 的共同中心是两只原积分共享的真空读数，无需知道其数值来表述两份和相等。

**时间长度只改少数几格。** 若两只时间圆共用同一空间，\(R_1,R_2\ge\beta^{3/8}\)，把 \(a=|1/R_1-1/R_2|\) 代替 DF80 的 \(1/R_0\)，仍能比较这两只固定热圆。确实 U80 的单轴证明只用 \(F(r/2)\le C_\delta\beta^{-9/8+\delta}\)，其中 \(F(r)=V^{-1}\log K(r)\)。这由 F110 前的正谱单调和 F56 的 \(j=\lfloor\beta^{3/8-\delta'}\rfloor\) 对所有 \(r\ge\beta^{3/8}\) 一致成立。故
\[
          |p_{R_1}(s)-p_{R_2}(s)|
                        \le C_\delta\beta^{-9/8+\delta} a .
\]
在 DF80 的局部斜率论证中用第一只圆当共同基准，不扣热常数。于是 DF81 中可把 \(R_0\) 换成 \(1/a\)，代价是把共同真空中心换成 \(A_{R_1}\)。当 \(a=0\) 直接用同一热均值。若 \(R_2=R_1+1,\ w=1\)，可取 \(n\) 到常数倍 \(R_1^2\beta^{13/8-\eta}\)，并且在两只给定热圆上耦合的仍是**没有减去任何期望的原格胞和**。多轴皆满足 U80 长度条件时，可改用 \(a=\sum_i|1/n_{1,i}-1/n_{2,i}|\) 得相同读法。

**只用 U2 的独立版本。** 若暂不采用 DF1 与 DF62，在 \(R\ge\beta^{3/8}\) 用 U2，DF77 的最后一项可写成 \(\beta^{-1/4}/w\)。因此 \(w\ge\beta^{-1/4+\xi}\) 时 DF78–79 仍成立。DF80 证明中的局部斜率长度可改为 \(C_\delta\beta^{-5/4+\delta}(1+w/\beta^{3/4})\)。相应地 DF81 的上端为
\[
        \beta^{-\eta}\frac{R_0 w\,\beta^{11/8}}{1+w/\beta^{3/4}},
\]
相邻两圆仍可将 \(R_0\) 换成 \(1/a\)。本段只用 U1–2、U33–34、U80、U88、U92、U94–95 及其上游，特别也允许 \(w=1\) 和物理长圆。

### 15.4　窗口端点的反测和物理读法

第 14 节取 \(d_0=0,\ R=N,\ s_0=3\beta/2\)。当 \(|s-s_0|\le\beta/N\)，有 \(|h|\le1/N\)，恒链权在固定的正常数间，非恒项总权仍 \(O(N^{-2})\)。于是 DF75 的 \(cN/B\) 下端在这一小段**处处成立**。若 \(I\) 以 \(s_0\) 为中心，\(2\beta/N\le w\le1\)，则
\[
   \left\langle |s^2(p_N^{[0]})''-9/2|\right\rangle_I
       \ \ge\ c\,\frac{\beta}{Bw}\asymp\frac{\beta^{-1/2}}{w}.
                                                                    \tag{DF82}
\]
整盒按真均值居中，DF78 的 KL 项也有相同下端。因为任意均值为零、方差 \(v\) 的一维律到 \(\nu_0\) 的 KL 至少
\((v/(9/2)-1-\log(v/(9/2)))/2\)，由同方差高斯熵最大或直接插入其密度得，\(v\) 大时下端 \(\gtrsim v\)。因此在 \(w\asymp\beta^{-1/2}\) 时，仅凭第 14 节保留的数值输入不能使这两项平均趋零。此例未否定纯 Wilson 改进，也未给窗口平均 TV 的同一下端。

DF78–81 都要把格数固定后在共同裸区间积分。接近给定历史的裸参数与该历史本身仍有区别。特别对 \(R_i/k\) 固定，DF81 的室在常用的 \(R_0\asymp k\) 下仍是物理零体积。DF79 的整块真实物理室容许 \(n\asymp k^4\)，需扣掉待求的温度差。这些结论按第 11.3 节还不能区分紧 \(U(1)\) 与 Maxwell 方盒和固定横宽的纵限，不能排除四维共形热表，亦未控制三维 Ising 解禁闭的中心模或导出原隙。

## 16　复算入口

在项目根执行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-difference148/check.py
~~~

[check.py](check.py) 只用 Python 3.9 以上标准库，输入均在文件内，无随机数、无网络、无文件写入。当前冷运行通过 **4,327 项检查**。其中幂次、奇偶反射、四元数归一后的弦距平方、点规导数、块逆与低秩反测、三次高斯配对、两态链的非均匀胞权和条件耦合用整数或有理数。DF55–56 的特征根近极限另用 100 位十进制核算，DF73–75 用 95 位十进制，解析限式分别依第 11.2、14.2 节。

* 取 \(u=\epsilon^{-3/4},\ J=\epsilon^{-j}\)，在 \(j=0,1/4\) 逐项核对 DF31–44 各个单项式的指数。固定乘积的指数随 \(j\) 仿射。这里去掉了 \(b\) 和对数损失，严格吸收由正文保留的余量保证。
* DF57–61 按两档和端点检查，DF62–70 以 \(s\) 为底，在 \(\log_s R=0,1/4,3/8\) 核对分段幂次。DF68 的六次配对独立按张量双和与高斯离散求积两种方法计算，核对两份张量的平方和及交叉项。
* DF8 用四个不同点规的有理单位四元数作一份平坦底，再与常值底按共同权和缓变权分别混合。逐边归一后先算实部平方，既检查上端也检查缓变权的一次误差不能一概删去。DF14 取两点和三份不同伴随旋转，点规高列由 \(3I/5,4I/5\) 上下拼成。未将它们用作谱估计。对数行列式导数为 \(-71624/13659\)，点群散度为 \(6935/4553\)，和为低维迹 \(-50819/13659\)。
* 三维全对称张量与不对易对称阵 \(W\) 取脚本中的有理值。每个高斯坐标用 \(0,\pm1,\pm2,\pm3\) 上的质量 \(7/18,1/4,1/20,1/180\) 代替，每个非零符号各取所列质量。到七阶矩精确，待核多项式最高六次。DF44 的 \(E_\gamma\nabla P_W^o(g)\cdot z_3=-1242/3757\)，\(E_\gamma z_3^* W t(z_3,z_3)=-627824/1085773\)，两项均非零。
* 对 \(N=2^{64}\) 的二态根代数，DF55 与 DF56 左端依次约 \(0.40341213205499268112,\ 0.22460774902181634721\)。此处仅按 \(N\) 检查根和斜率。DF73–75 对三种基准场和两种时长分别核对根的斜率、相互间距以及两份恒链给出的占据方差下端。反测家族对 \(b_0,B,N\) 的共同选取及两个限式另见正文。
* DF76 以有限二态链的配置直接算方差，核对协方差各行和及变号胞权。DF77–82 对不同长度、窗口幂和相邻两圆的倒数长度差检查幂次。

上述有限复算不验证任意体积的无穷量词，也不生成真实格场数据。DF1–2、DF57、DF62、DF77–81 的证明依赖本页解析估计和所引用的 F、U 结果。第 10 节和第 15.3 节末只用 U2 的版本以及第 11.2 节的反测均可独立于 DF1–2 检查。
