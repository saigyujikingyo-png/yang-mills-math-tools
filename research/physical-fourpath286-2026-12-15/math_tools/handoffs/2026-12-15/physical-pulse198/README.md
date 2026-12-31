# 第 198 轮　单段、两圈高斯读数与一张普通拼圆上的谱截幅

2026-12-20，诺特。式号 NPU。接 [第 198 轮问题](../physical-collar198/INPUT.md)、[LK1–14](../physical-link197/README.md)、[NFC9–11、76–87](../physical-facet197/README.md)。主试验只用原有限格及附加的独立高斯变量。

**一个检验。** 取长 \(10v\) 的预定单段。给段外两小截残墙，已足以在一只普通 \(8v\) 拼圆上只验一张表。还可以把这张表换成两圈相隔 \(v/2\) 的随机读数，只给一组公开的高斯读数。两圈都用对称高斯分解。给定公开值后，两个残段的原边已从局部核全部积掉。公开高斯的精度有代价，见 NPU13–17，不能把全部公开坐标也径直改成对称分解。

**谱结论。** 用普通拼圆未归一墙底，找总质量 \(M=cW^2\) 的一份子测度，只许在两张完整时间墙上改权，权在零与一之间。在同一份子测度、同一张条件振幅上，允许删去比例 \(Ce^{-c'U}\) 的平方质量。删后每个公共条件下的最大奇异值平方至多为**删前**该条件总质量的 \(\exp(-c''U^2)\) 倍。不需在七项中择一。若这份子测度不存在，便排除当前可辨支。NPU32–39 给等价到门槛余量的密度检验和有限表计算法。只要求普通未删表在指定秩以后有大平方尾，结论会弱得多。

**核上端。** 在两圈的真积分里，取内外两族源的交叉协方差，作用在外源的实际改变量上。沿外源插值并对内圈加一段高斯噪声，所得非负积分直接上控所需的似然费用。可用一张口径为 \(\exp(cU^2)\) 的候选表，积分不含裸格坐标数前因子。见 NPU44–55。第八节进一步把同一个普通圆上的条件互信息精确写成两族源的交叉协方差平方积分，无需选外源位移。另给只从外圈里侧积分的统一上端。第九节把待验外加场限到由同一份残墙生成、均方距单位元很小的一族。第十节分开检验真实外源的可区分数和固定外源的两圈相关。NPU119 给出同一份源下两种可译码数之积至少为 \(\exp(\ell-O(U))\)。尚未把四维 Wilson 的这些积分估小。二维正单面模型还说明，完全擦去残段可将 \(\gg U^2\) 的信息直接降为零。

## 一　同史试验与交叉复算

沿[同史输入](../physical-stride168/INPUT.md)。基本表示 \(SU(2)\)，正边概率 Haar，反边取逆，正向基本面各一次，实部为半迹。保留指定相、同一裸历史、共同四体积扣除和完整 Gauss 热迹，含全部动量、通量与整数重数。在 \(u_n(4,8,32)\)、\(u_n=2^n u_0\) 读首根归零的全迹 \(K_n\)。工作方圆 \(La_{\rm lat}=16u_n\)，每周记一。只用普通 S1 全尾下
\[
 dP\propto e^{\beta\sum_p\Re U_p}\prod_e dU_e,\quad
 X=K_n(1)^2/K_n(2)\longrightarrow\infty,\quad
 X\{K_n(1)K_n(3)/K_n(2)^2-1\}=O(1),\qquad 0<\beta=O(\log L).
 \tag{NPU1}
\]
每层先定有限菜单、精度、余量和公倍数，在足够晚的外盒、相容细偶格上复现。可取 \(L\ge X^4\)，投影中的热时只用真整格步。先加细、扩外盒，最后增长物理层。以下整步取整预留相应余量，不在任意裸格上要求实数宽度恰为整步。

\(I=F_t(Z_0,Z_{1/8})\) 是两张外片的号，\(p_i=P(I=i)\)，\(P_i=P(\cdot\mid I=i)\)。同一平坦中心 \(g\)、双厚内室 \(Y_0\) 和真实一次变号权 \(a_i=a_{gi}\) 依 LK2，先去小先验 \(p_i<c/X\) 及搭档、常数个异常列及搭档。室在两外片之间，\(t,x\) 两宽严格小于 \(1/16\)，绕满 \(y,z\)，标架和截口同移。固定 \(\delta>0\)，TV 按事件上确界。
\[
 \begin{gathered}
 S=\{i:gi\ne i,\ {\rm TV}(P_i^{Y_0},P_{gi}^{Y_0})\ge\delta\},\quad
 W=\sum_{i\in S}a_i\longrightarrow\infty,\quad U=\log W,\quad
 \sum_i a_i^2\le C,\\
 \pi_i=a_i{\bf1}_S/W,\qquad \Sigma=\sum_i\pi_iP_i,\qquad
 \left\|d\Sigma/dP\right\|_\infty\le C X/W .
 \end{gathered}\tag{NPU2}
\]
提及根时先抽 \(I\sim\pi\)，再取 \(P_I\) 真样本。末式用 \(p_i\) 下端和 \(\sup_i a_i\le C\)。已去常数个号的 \(O(1/W)\) 只用于有界概率比较。未用真号作共同预测。

取 LK3 的
\[
 r=\lfloor \kappa U\rfloor,\quad t=\delta r U/1024,\quad
 \ell=t/5,\quad v=H_1 U^{-1/3},\quad h=30v,\quad d=50v .
 \tag{NPU3}
\]
先取 \(\kappa\) 充分小，再取 \(H_1\) 充分大。也可取固定充分小正 \(v\)。各带在两张外片之间留固定正余量。宽 \(2d\)、高 \(h\) 的框绕满另外两周。\(D\) 为两张长时间墙，\(A\) 为两侧短端，\(V\) 是 \(x=0\) 的中截面。短端、中截面保留时间键，删已读角边。\(k_D(V\mid A)\) 为给周界后原作用的内核。每臂每墙删一段，半径可取 \(20v\) 至 \(30v\)，段变量 \(G_1,\ldots,G_4\) 按正 \(x\) 同向编号。删段包括跨口的 \(x\) 键，端层的 \(y,z\) 边可按 LK3 增减一格并计入段边，四处完全同形。写 \(C_*=(D,A)\setminus G\)，\(G=(G_j)_{1\le j\le4}\)。可给 [RC4](../physical-recurrence196/README.md) 的至多 \(r-1\) 份同号开口样本 \(H\)，各份给号后独立。每份只读宽严格小于 \(1/8\) 的时间窗，沿 \(x\) 各留固定正宽开口。

### 1.1　原来的两次换律

先独核 LK4。给 \(I,H,D_c,V\) 后独立重取两份余框，\(D_c\) 为删后靠中心的两条长墙。删后外弧 \(B_o\) 包含真实 \(A\)。\(K_j\) 记第 \(j\) 份的真内核对数，\(L_j\) 记只用 \(D_c,B_{o,j},H\) 的共同预测对数。若 \(K_j-L_j<t\) 两次都成立，则两条交叉不等式中至少一条成立。故失率 \(e\) 满足
\[
 e^2\le2\Pr\{K_1-L_2<t\}
 \le 2\Pr\{\imath_I((D_c,V):B_{o,2})>s\}+2e^s C e^{-c_0 U}.
 \tag{NPU4}
\]
第一次用 Jensen。第二次只把**第二份的外弧**换成同号独立边缘，密度比仅含共同取定的 \((D_c,V)\)。换后有一份完整原框加一份新开口记录，故用 RC4。未同时钉住 \(D\)。取小固定 \(\eta<\min(c_0/2,1/8)\)，\(s=\eta U\)。[ESP13、16](../physical-spine195/README.md) 中取 \(k=\lfloor e^{s/4}\rfloor\)、截断 \(e^{s/8}\)，\(C e^{C/v^3}\le e^{s/16}\)。其中四项为 \(O(e^{s/8-U}+e^{-s/8}+e^{-s/4}+e^{-3s/32})\)。两道实际空隙及共同时间窗满足假设，故 \(e\le Ce^{-cU}\)。

再核普通拼圆的墙权。取预定单段的中心时间为零点，在相对时刻 \(\pm 2v\) 放两张完整时间片 \(w=(S_-,S_+)\)，高 \(b=4v\)，与原号片有正余量。沿 NFC4、9–11，用共同调平的时间核 \(W_b(w)\)，未归一的普通 \(2b\) 圆墙底为 \(d\nu=W_b(w)^2\,dw\)。在这两片之间按原桥填场，以下附加的高斯变量也按同一规则填入。所得未归一测度记为 \(\mu\)。原 \(\Sigma\) 在这座桥上含墙的边缘记为 \(\lambda\)，暂不带 \(H\)。有
\[
 \begin{gathered}
 \mu(1)=\nu(1)=Z^{\rm th}_{2b},\qquad
 d\lambda=\rho(w)d\mu,\qquad \rho(w)=A_\kappa(w)/(W W_b(w)),\\
 \int\rho^2d\nu\le C_0/W^2,\qquad
 W E_\lambda a\le\sqrt{C_0}\left(\int [E_\mu(a\mid w)]^2d\nu\right)^{1/2}
 \quad(0\le a\le1).
 \end{gathered}\tag{NPU5}
\]
条件期望用各墙上的归一真桥。为核常数，取 \(\kappa_i=a_i{\bf1}_S/(p_i Z^{\rm th}_1)\)，则 \(\|\kappa\|_\infty=O(1)\)，\(\sum_i\kappa_i^2p_i Z^{\rm th}_1=O(1)\)。在两原号片之间的长核记 \(B_\kappa=W_{7/8}\kappa_I\)。把一个长核换成 \(W_{1/8}\) 后由原号积分得
\[
 \|B_\kappa\|_{\rm HS}^2
 \le \sum_i\kappa_i^2p_i Z^{\rm th}_1+
 \|\kappa\|_\infty\|B_\kappa\|_{\rm HS}\|W_{7/8}-W_{1/8}\|_{\rm HS}
 \le C+C\|B_\kappa\|_{\rm HS}.
 \tag{NPU6}
\]
差的常数用 NFC4 的固定正时。另两段外余弧只用算子范数，得 \(\|A_\kappa\|_{\rm HS}^2\le C_0\)，按墙次序必要时转置。NPU5 的第一等号按两座真桥拼接，分子含一次 \(\kappa_I\)。不以 \(Z^{\rm th}_{2b}\) 代替 \(W^2\)。

### 1.2　四圈的条件概率

在每段的 \((t,x)\) 投影向四方各扩大 \(v\) 形成矩形。四条边绕满 \(y,z\) 的全部切向原边记为圈。把中心长墙从段到左右圈壁的两截原边记为 \(R_j\)，它们属于 \(C_*\)，取圈和残段的公共边只算一次。具体可让圈侧壁中间 \(y,z\) 层归圈，\(R_j\) 含到该壁的 \(x\) 键，记圈为 \(B_j\)。公共边若原已在 \(C_*\) 中仍按已给处理。以下每个局部三元组内部只保留一个副本。给 \(C_*,B=(B_j)_j,H,V\) 后四个内部互不相交，\(I\) 与 \(V\) 都在外部，故
\[
 p_\Sigma(G\mid C_*,B,H,V)
       =\prod_{j=1}^4 k_j(G_j\mid B_j,R_j),\qquad
 p_\Sigma(V\mid C_*,G,H)=k_D(V\mid A).
 \tag{NPU7}
\]
四条闭边界的法向键都只在相邻一侧，基础面没有绕开切向边跨越边界。\(C_*\) 进入各圈内部的只有 \(R_j\)。第二式**不再给圈**。

以 \(p(V\mid C_*,H)\) 作 LK4 的共同预测。各处任选不读号的归一密度 \(q_j(G_j\mid R_j,H)\)。由 Bayes，
\[
 \begin{split}
 \sum_j\log(k_j/q_j)
 &=\log\frac{k_D(V\mid A)}{p(V\mid C_*,H)}
   +\log\frac{p(G\mid C_*,H)}{\prod_jq_j}
   +\log\frac{p(G\mid C_*,B,V,H)}{p(G\mid C_*,V,H)} .
 \end{split}\tag{NPU8}
\]
这里和以下用真律边缘，预测在零底上任填。真条件密度 \(p\) 对任一同条件归一 \(q\) 有 \(\Pr\{\log(p/q)<-s\}\le e^{-s}\)，直接积分 \(q/p\)。后二项各付 \(U\)，故和至少 \(t-2U>4\ell\)，例外 \(Ce^{-cU}\)。

四块都按同一预定标准读法。按 [RC28](../physical-recurrence196/README.md) 所用的 [NT7](../physical-transfer188/README.md) 先切上下两行，行内按 [NC36–39](../physical-corridor189/README.md) 分左右，最后按 [XD9](../physical-diagonal176/CUTS.md) 平移。各圈整块都放在高 \(2v\)、宽 \(12v+O(1/L)\) 的包络里，行间和列间空隙至少为 \(v\) 的固定倍数，行高除列间隔有界。故给号积比较的平均 TV 至多 \(C e^{C/v^3}W^{-\alpha_0}\) 加平移费 \(C/W\)，\(\alpha_0>0\) 固定。仅换四块边缘，已不再使用 \(V\)。辅助记录不随四块重抽。若 \(a(i,H)\) 是标准处给 \(i,H\) 后低于 \(\ell\) 的概率，用同一个 \(q\) 平移四次，得
\[
 E_{I,H} a(I,H)^4\le C e^{-cU},\qquad
 \boxed{\quad \Pr_\Sigma\left\{\log
       \frac{k_R(G\mid B)}{q(G\mid R,H)}<\ell\right\}\le C e^{-c'U}.\quad}
 \tag{NPU9}
\]
末式以下去掉下标 \(j\)，\(G\) 专指预定一段，\(B\) 为其圈，\(R\) 为两截残墙。先取条件四次幂再平均。不给号时四块可相关。特别地，取 \(q=p_\Sigma(G\mid R,H)\) 就是真条件信息密度的下端。若只验原边，NPU5、9 已足以使用第四节的单表检验，公开、输出、输入依次为 \(R,G,B\)。

## 二　把两截残墙从条件核中积掉

### 2.1　先核对拆面与尺度

本节使用 [FI2、93](../physical-field129/README.md) 的高斯桥和多面指数矩。把整块残墙 \(R\) 以外的原边记作 \(D'\)，包括 \(G,B\)。令 \(\mathcal P_R\) 为同时含 \(R,D'\) 边的面，\(m=|\mathcal P_R|\asymp vL^3\)。时间方向的邻面已给出这一阶下端。各混合面在环词中属于 \(R\) 的字母连续。确实，时间面至多有一条在中墙，空间面若不全在一边，只能在残墙的端处切开。调整一层端边时将整张 \(y,z\) 层划归同一侧。按环的原方向循环移位，取残墙路径积 \(\sigma_p\) 和补路径逆积 \(\tau_p\)，均视为单位四元数。于是
\[
 \Re U_p=\sigma_p(R)\cdot\tau_p(D'),\qquad
 \mathcal H_R=\frac{\beta}{2}\sum_{p\in\mathcal P_R}|\sigma_p-\tau_p|^2,\qquad
 \lambda\{\mathcal H_R>C_1m\}\le (CX/W)e^{-c m}\le Ce^{-c'U}.
 \tag{NPU10}
\]
后一项先在未给号的普通原圆对这组预定面用 FI93，取固定充分大 \(C_1\)，再用 NPU2。不能在给一张罕见的坏墙后调用 FI93。这里 \(m\gg\log X\)。

取 \(s>0\)，对每张混合面附加独立标准四维高斯 \(N_p\)，公开
\[
 Z_p=\sigma_p+s\tau_p+\sqrt{s/\beta}\,N_p,\qquad Z=(Z_p)_p .
 \tag{NPU11}
\]
\(Z/(1+s)\) 在对应面上恰是 FI2 中时间 \(s/(1+s)\) 的归一。下文这个 \(Z\) 只指公开读数，与 NPU2 的外片相区别。对标准差平方 \(s/\beta\) 的高斯密度 \(\varphi_{s/\beta}\)，逐面有
\[
 e^{\beta\sigma\cdot\tau}\varphi_{s/\beta}(z-\sigma-s\tau)
 =\varphi_{s/\beta}(z)
   \exp\left(-\frac{\beta(1+s^2)}{2s}
              +\frac{\beta}{s} z\cdot\sigma+\beta z\cdot\tau\right).
 \tag{NPU12}
\]
因此给 \(Z\) 后 \(R\) 与整个 \(D'\) 独立，包括外号的改权和其它外部资料。只需辅助资料在本根中不读 \(R\)，这里它们由号在另根生成。严格地，原边之外的 \(H\) 放在 \(D'\) 一边，原号也是该边的函数。剩余作用取全部不触及 \(R\) 的面，另加 \(\beta\sum_p z_p\cdot\tau_p\)。残墙内部的积分只乘一个 \(z\) 的函数，在剩余条件核中约掉。两路径有同一对端点，点规对 \(\sigma,\tau,z\) 施同一正交变换，噪声律不变。没有把非交换环词按字母重排。

### 2.2　公开噪声的实际收费

以后用没有 \(H\) 的 \(\lambda\) 叙述，若保留 \(H\)，本节和第三节的信息密度全加给它即可。取
\[
 s=\min\{1,\beta\}\min\{1,\ell/(16 C_1m)\},\qquad
 n_R=\bigotimes_p {\cal N}((1+s)\sigma_p,(s/\beta)\mathbf1_4).
 \tag{NPU13}
\]
给全部原边，真实高斯密度记 \(n_{R,D'}\)，则
\[
 \log\frac{n_{R,D'}(Z)}{n_R(Z)}
   = s\mathcal H_R+\sqrt{\beta s}\sum_p(\tau_p-\sigma_p)\cdot N_p.
 \tag{NPU14}
\]
这是均值 \(s\mathcal H_R\)、方差 \(2s\mathcal H_R\) 的正态量。好根上均值不超过 \(\ell/16\)。取标准正态尾 \(e^{-u^2/2}\)，右端超过 \(\ell/8\) 的概率不超过 \(e^{-\ell/64}\)，方差为零时直接成立。这里用真面价，比将每面弦距都计为二更省一项 \(\beta\)。

记 \(\imath\) 为真联合相对同条件下两边缘积的实得对数。NPU12 给链式
\[
 \begin{split}
 \imath(G:B\mid R)-\imath(G:B\mid Z)
 &=\imath(G:Z\mid R)-\imath(G:Z\mid R,B),\\
 \imath(G:Z\mid R)
 &=\log\frac{p(Z\mid G,R)}{n_{R,D'}(Z)}
   +\log\frac{n_{R,D'}(Z)}{n_R(Z)}
   +\log\frac{n_R(Z)}{p(Z\mid R)} .
 \end{split}\tag{NPU15}
\]
首行先把 \(R,Z\) 同给，按条件独立再去 \(R\)。次行首项按给全部原边的真噪声积分，末项按给 \(R\) 的真边缘积分，各自超过 \(U\) 至多 \(e^{-U}\)。首行负号项取负尾。合用 NPU9、10、14，
\[
 \boxed{\quad\Pr_\lambda\{\imath(G:B\mid Z)<7\ell/8-3U\}\le Ce^{-cU}.\quad}
 \tag{NPU16}
\]
这里没有用原根 TV 乘一个连续熵。特别地，NPU13 的公开读数精度随裸格变化。若令所有 \(s=1\)，NPU14 的均值估计只到 \(O(m)\)。

各面可用不同的预定 \(s_p>0\)。只要 \(\sum_p s_p\beta(1-\Re U_p)\le \ell/16\) 除指数小的根，上证原样适用。下面还有一项可以直接在真格上复算的较强口径。令 \(d_p=\beta(1-\Re U_p)\)，记降序为 \(d_{(j)}\)。对充分大固定 \(C_2\)，
\[
 \Pr_\lambda\{\exists j:\ d_{(j)}> C_2\log(e m/j)\}\le Ce^{-cU},
 \qquad
 C_2\sum_j s_{(j)}\log(e m/j)\le\ell/16
 \ \Longrightarrow\ \text{NPU16 成立}.
 \tag{NPU17}
\]
确实对 \(j\) 个面用 FI93 和 \(\binom mj\le(e m/j)^j\) 取并。取 \(C_2\) 足够大后每项至多 \(CX W^{-1}(em/j)^{-6j}\)，\(j\log(em/j)\) 单调增加，求和并用 \(m\gg L^2\) 即得。次式用两列重排。

还可给 \(\lfloor c_2\ell\rfloor\) 张**随机选定**的面全部取 \(s_p=1\)，其余取 NPU13 所定强度的一半。选择独立于原根、均匀无放回，名单也公开。由 NPU17 的首式，好根上 \(m^{-1}\sum_p e^{d_p/(2C_2)}\le2\sqrt e\)。每次再抽一张，条件指数矩不超过 \(4\sqrt e\)，因为总数 \(o(m)\)。连乘后取 \(c_2>0\) 充分小，所抽面价总和高于 \(\ell/32\) 只费 \(e^{-c\ell}\)。这给相同的 NPU16，概率包括所抽名单。没有按见到的原场自选大量坏面。


## 三　两圈的软观测与真局部核

### 3.1　两次精确分隔

在原段的 \((t,x)\) 投影外扩 \(u\)，绕满 \(y,z\)。取 \(u_1=v/4,\ u_2=3v/4\)。对已去 \(R\) 的边，两个端点均在闭矩形内即归里侧。按这条规则，三层依次是含 \(G\) 的内层、两圈间的中层和含 \(B,w\) 的外层。只在仍有字母跨层的面项上加高斯读数。

* 完整基本面若跨一圈，则有且只有一根里侧边。矩形按两坐标分开，取一格的四顶点可以全在内、沿一条边的两点在内、仅一个在内或全在外。只有第二种跨层。用里侧字母作 \(u\)，补路径逆积作 \(v'\)，相互作用写作 \(a u\cdot v'\)，\(a=\beta\)。
* 对 \(z_p\cdot\tau_p\) 的新项，唯一可能的跨层是原 \(tx\) 面在 \(t=0\) 的 \(x\) 边已归 \(R\)，该面跨过竖直切线。其余三根边中里侧的时间键只有一根。把 \(z_p/|z_p|\) 填回原来 \(\sigma_p\) 的位置，仍按环词取 \(u,v'\)，现在 \(a=\beta|z_p|\)。若 \(z_p=0\) 可取任意单位值。其余时间面不跨这一层，混合空间面在残墙的两端，离两圈都有正隙。
* 一个面至多跨一圈。两组混合面上未删的原边支撑相隔至少 \(v/2-O(1/L)\)。特别是内圈不读 \(B\) 的角边。第二项中所需 \(z_p\) 也取自对应圈的一格邻域。

对每一项用独立标准四维高斯 \(N\)，内圈的读数合称 \(x\)，外圈合称 \(y\)，一项的读数 \(l\) 满足
\[
 l=\sqrt a\,(u+v')+N,\qquad
 e^{a u\cdot v'}\varphi_1(l-\sqrt a\,(u+v'))
  =\varphi_1(l)e^{-a}\exp(\sqrt a\,l\cdot u)\exp(\sqrt a\,l\cdot v').
 \tag{NPU18}
\]
所有 \(a\) 只依公开值和已知常数。内外两组均取对称分解。附加读数以前，已对 NPU12 的 \(R\) 积分。把 NPU18 右端相乘，在给 \(Z\) 后的三层积分只剩
\[
      D_0(d\theta_0;x,Z)\ D_1(d\theta_1;x,y,Z)\
      D_2(d\theta_2;y,Z)\,dx\,dy .
 \tag{NPU19}
\]
高斯底和常数各归一侧，\(\theta_j\) 是各层的余边。\(G\) 在 \(\theta_0\) 中，\(B,w\) 在 \(\theta_2\) 中，外弧或其改权也全归最后一侧。故给 \(Z\) 有链 \(G-x-y-B\)，且给 \(y,Z\) 后 \(x\) 与 \(w\) 独立。对任一外部非负改权、原 \(\lambda\)、普通 \(\mu\)，**同一**密度核为
\[
            k_z(x\mid y)=p(x\mid y,Z=z,w)=p(x\mid y,Z=z).
 \tag{NPU20}
\]
只在相应条件底上写等号。生成 \(Z,x,y\) 时各取独立高斯，实际先抽 \(Z\)，再据 \(Z\) 选 \(a\)。零耦合项只是独立噪声。点规给 \(l\) 施相应的正交变换，所有式子保持。无需另向某一端随机挑一个独立的点规。

从链式直接得到
\[
 \imath(x:y\mid Z)-\imath(G:B\mid Z)
   =\imath(x:y\mid Z,G)+\imath(G:y\mid Z,B).
 \tag{NPU21}
\]
各取一次负尾，再取 \(\log[p_\lambda(x\mid Z)/q_Z(x)]\) 的负尾，NPU16 给对任一预定共同预测 \(q_Z\)
\[
 \boxed{\quad \lambda\left\{ \log\frac{k_Z(x\mid y)}{q_Z(x)}
                    <3\ell/4\right\}\le Ce^{-cU} .\quad}
 \tag{NPU22}
\]
只需 \(7\ell/8-6U\ge3\ell/4\)。有 \(H\) 时也可给 \(q_{Z,H}\)，\(k_Z\) 不变。以下普通表只需要没有 \(H\) 的版本。把预测选为某个由整层模型算出的函数，与让它读这一根的 \(I\) 或 \(w\) 是不同的操作。

### 3.2　只积到外圈为止

给定 \(z\)，在外圈用 NPU18，内圈暂不拆。其里侧所有原边合称 \(\theta\)。令 \(H_z(\theta)\) 是外圈各项 \(\sqrt a\,u\) 的拼接，\(F_z(\theta)\) 是内圈各项 \(\sqrt a\,(u+v')\) 的拼接。以 \(\mathfrak m_z\) 表外圈里侧未拆面项乘 Haar，删去只依 \(z\) 的正数。按无外圈读数的**里侧因子**定义它，不把实际外场的边缘放进来。定义
\[
 \begin{gathered}
 M_z(y)=\int e^{y\cdot H_z(\theta)}\,d\mathfrak m_z(\theta),\qquad
 \alpha_{z,y}(d\theta)=M_z(y)^{-1}e^{y\cdot H_z(\theta)}d\mathfrak m_z(\theta),\\
 \boxed{\qquad k_z(x\mid y)=
       \int \varphi_1(x-F_z(\theta))\,\alpha_{z,y}(d\theta).\qquad}
 \end{gathered}\tag{NPU23}
\]
\(\varphi_1\) 取相应维数。内圈读数积分为一，故可最后附加。对固定有限格和 \(z\)，\(\theta\) 空间紧，\(F_z,H_z\) 有界，核处处正。即使另给两张外墙，NPU23 都不需要把墙加入 \(\theta\) 重新求解。\(F_z\) 和 \(H_z\) 所用原边相隔 \(v/2-O(1/L)\)。公开值是沿原残墙的外加场，NPU23 中已经没有固定的残墙原边。

### 3.3　能否把所有公开坐标一起降到对称精度

下例检验 NPU12 单独能推出什么。取 \(n=\lceil u^2\rceil,\ m_0=\lceil 6u\rceil,\ \beta\ge2\)，\(u\to\infty\)。\(G\) 是 \(n\) 个公平独立号，\(B\) 以概率 \(1-e^{-u}\) 报 \(G\)，否则独立均匀。\(R\) 为另一些独立公平号，\(j\) 位重复读 \(m_0\) 次。在第 \(j,k\) 处取
\[
 \sigma_{jk}=(a,0,\beta^{-1/2}R_{jk},0),\quad
 \tau_{jk}=(a,\beta^{-1/2}G_j,0,0),\quad a=\sqrt{1-1/\beta}.
 \tag{NPU24}
\]
两者单位长，每处面价 \(\beta(1-\sigma\cdot\tau)=1\)，乘入 \(e^{\beta\sigma\cdot\tau}\) 为常数。给 \(R\) 的原信息至少 \(n\log2+\log(1-e^{-u})\) 除 \(e^{-u}\) 的概率。若各处取 \(s=1\)，读 \(Z\) 第二坐标乘 \(\sqrt\beta\)，就是每位 \(m_0\) 次单位噪声的报告。平均后取符号，整串错率至多 \(n e^{-m_0/2}\)。令解码值为 \(g_*(Z)\)，则
\[
 \Pr\{\imath(G:B\mid Z)>1\}
 \le\Pr\{-\log p(G\mid Z)>1\}
 \le \left(1+\frac{e^{-1}}{1-e^{-1}}\right)n e^{-m_0/2}.
 \tag{NPU25}
\]
给 \(Z\) 后分成猜错和猜对但后验小两项即可。此例为正表，满足逐项高斯分解、单位向量和小面价，未实现四维 Wilson 的面几何。它表明进一步增加噪声需要控制读数保留了哪些信息。第四节的普通拼圆结论只用已证明的 NPU13 或 NPU17。

## 四　一张普通拼圆上的谱截幅

### 4.1　保留同一份墙权

一般地，\(z\) 是公共资料，\(y\) 输入，\(x\) 输出，要求 NPU5、20、22。可用刚才的软表。若取原表，则依次用 \(R,B,G\)，按对应的 Haar 底，并在原圈的条件内保留所有角边约定。圈和墙之间的真分隔给 NPU20，NPU9 直接给 NPU22。两种表分别满足以下结论，**只验其中一种就够**。

令 \(M=c_* W^2\)，取固定 \(0<c_*\le1/(4C_0)\)。仅在 \(w\) 上选 \(0\le f\le1\)，满足 \(\int f d\nu=M\)。合格类记为 \(\mathcal A_M\)。存在**一份**这样的 \(f\)，使
\[
             dP_f=f(w)d\mu/M\le2\,d\lambda .
 \tag{NPU26}
\]
确实取 \(\widehat f=\min(1,2M\rho)\)，则
\[
 \int\widehat f\,d\nu\ \ge\
    2M[1-\int_{\rho>1/(2M)}\rho\,d\nu]
     \ge 2M(1-2M C_0/W^2)\ge M .
 \tag{NPU27}
\]
整体降到所需质量即得。构造用到一次真实外弧，检验只对全部可选 \(f\) 取下确界。这样避免假定存在一块墙集合使 \(\rho\) 逐点可与 \(W^{-2}\) 双向比较。给 \(w\) 的归一桥、噪声和给 \(z,y\) 的条件密度核均不变。特别是**对同一个 \(f\)**，NPU22 在 \(P_f\) 下对每个预定预测成立，常数至多乘二。这没有说一根样本能对所有预测同时成功。

写
\[
 \omega_f(z,y)\,dz\,dy=(f\mu)^{Z,y},\quad n_f(z)=\int\omega_f(z,y)\,dy,\quad
 A_{f,z}(x,y)=\sqrt{\omega_f(z,y) k_z(x\mid y)},\quad
 \bar k_{f,z}(x)=\frac{\int A_{f,z}(x,y)^2\,dy}{n_f(z)} .
 \tag{NPU28}
\]
零质量纤维略去。下面的秩、奇异值、算子范数均在 \(y\) 到 \(x\) 的这张表算，先按给定 \(z\) 的积分底定义，最后积回 \(z\)。有 \(\|A_{f,z}\|_{\rm HS}^2=n_f(z)\)，\(\int n_f=M\)。条件根 \(k_z\) 不随 \(f\) 更换。原表若用其它端边归属，在同一公共角边值下采用对应条件底。

给 \(\sigma\ge0\)，只留下 \(k_z(x\mid y)\ge e^\sigma\bar k_{f,z}(x)\) 的表元，所得非负振幅记 \(T_z\)。对每个 \(x\)，留下的 \(y\) 总权不超过 \(e^{-\sigma} n_f(z)\)。因此对任意 \(\|u\|_2=1\)，
\[
 \|T_z^*u\|_2^2
 \le\int\omega_f(z,y)\int_{\{k_z\ge e^\sigma\bar k_{f,z}\}}|u(x)|^2\,dx\,dy
 \le e^{-\sigma}n_f(z).
 \tag{NPU29}
\]
首个不等式只用真行归一和 Cauchy，末个在 \(\bar k=0\) 时把对应零行删掉。用 NPU26 的 \(f\) 及预测 \(q=\bar k_{f,z}\)，取 \(\sigma=3\ell/4\)，得
\[
 \boxed{\quad
 \int(\|A_{f,z}\|_{\rm HS}^2-\|T_z\|_{\rm HS}^2)\,dz\le Ce^{-cU} M,
 \qquad 0\le T_z\le A_{f,z},\qquad
 \|T_z\|_{\rm op}^2\le e^{-3\ell/4}n_f(z).
 \quad}\tag{NPU30}
\]
中间的不等式是逐表元。即使对每个 \(z\) 重新选秩 \(R_*\) 的输出空间，由 HS 三角和迹变分也有
\[
 \frac1M\int\sum_{j\le R_*}s_j(A_{f,z})^2\,dz
      \le\left(\sqrt{Ce^{-cU}}+\sqrt{R_* e^{-3\ell/4}}\right)^2.
 \tag{NPU31}
\]
例如 \(R_*\le e^{\ell/2}\)，右端仍指数小。因为 \(f\le1\)，\(\omega_f/\omega_1\le1\) 只乘在输入侧，将普通未裁表的任意秩近似乘同样的开根因子即可逼近 \(A_f\)。故普通表在此秩以后的平方尾至少为 \(M(1-C'e^{-c'U})\)。这一步才放弃逐行的截幅信息。


### 4.2　截幅与密度预算的双向比较

把 NPU30 写成单一可证伪的谱量。对每个 \(\sigma\ge0\)，定义
\[
 \mathcal P_\sigma(M)=
 \inf_{\substack{f\in\mathcal A_M,\ 0\le T_z\le A_{f,z}\\
                  \|T_z\|_{\rm op}^2\le e^{-\sigma} n_f(z)}}
       \left[1-M^{-1}\int\|T_z\|_{\rm HS}^2\,dz\right],
 \quad
 \mathcal D_\sigma(M)=\inf_{f\in\mathcal A_M}P_f\{k_Z< e^\sigma\bar k_{f,Z}\}.
 \tag{NPU32}
\]
函数都取可测者。无需对无限维截表存在极小元作假定。另一种算法对 \(q_z\) 取输出密度，预算 \(e^\tau\)，令
\[
 \begin{split}
 h_{\tau,q}(w)&= E_\mu\left[\int\min\{k_Z(x\mid y),e^\tau q_Z(x)\}\,dx
                                                  \ \middle|\ w\right],\\
 \mathcal B_\tau(M)&=\inf_{f\in\mathcal A_M}\sup_q
                   \frac1M\int f(w)h_{\tau,q}(w)\,d\nu(w).
 \end{split}\tag{NPU33}
\]
与 NFC76 的正部费用互补。先验的改变仅经 \(w\) 进入 \(\omega_f\)，公共资料始终是 \(Z\)。对 \(0\le\tau\le\sigma\)，
\[
 \boxed{\quad
 \mathcal B_\tau(M)\le\mathcal P_\sigma(M)+e^{(\tau-\sigma)/2},\qquad
 \mathcal P_\sigma(M)\le\mathcal D_\sigma(M)\le\mathcal B_\sigma(M).
 \quad}\tag{NPU34}
\]
次串前半用 NPU29，后半取 \(q_z=\bar k_{f,z}\)。首式直接按每个 \(z\) 算。记 \(A=A_{f,z}\)，\(\omega=\omega_f(z,\cdot)\)，\(T=T_z\)，\(n=n_f(z)\)，则
\[
 \begin{split}
 \int\min(A^2,e^\tau\omega q_z)
 &\le \int(A^2-T^2)+e^{\tau/2}\langle\sqrt{q_z},T\sqrt\omega\rangle\\
 &\le \int(A^2-T^2)+e^{(\tau-\sigma)/2} n .
 \end{split}\tag{NPU35}
\]
由 \(A^2-T^2\ge0\) 先分出这一项，余项用两非负数的最小值不超过几何均值。非负且逐表元支配的要求用在这里。对任意 \(f,T\) 先取 \(q\) 的上确界再取下确界。特别
\[
 \mathcal P_{3\ell/4}(M)\le Ce^{-cU},\qquad
 \mathcal B_{\ell/2}(M)\le Ce^{-c'U}.
 \tag{NPU36}
\]
因此例如能将第二量沿此支下控到 \(e^{-o(U)}\)，或能将第一量下控到固定正数，即可排支。阈值间只需相差一个充分大的 \(O(U)\) 就可比较到同一指数精度。这里 \(\mathcal P\) 越小，表示在保留几乎全部平方质量时可把谱根压得越小。

### 4.3　如何只用普通拼圆算出检验

NPU33 的下确界与上确界可以交换。用 \(h^\uparrow\) 记按未归一底 \(d\nu\) 从小到大的分位数。可取分数权切过原子，得
\[
 \boxed{\quad
 \mathcal B_\tau(M)=\sup_q \frac1M\int_0^M h_{\tau,q}^\uparrow(a)\,da
 =\frac1M\sup_{q,\,0\le b_0\le1}
          \left[M b_0-\int(b_0-h_{\tau,q})_+\,d\nu\right].
 \quad}\tag{NPU37}
\]
给出交换证明。有限格上 \(d\nu\) 有限，\(L^2(\nu)\) 可分。\(0\le f\le1,\int f=M\) 在弱拓扑下紧。也可在有界球上用可数正交基逐坐标取子列，Bessel 不等式给极限向量，有限和稠密给弱收敛，指示函数检验保留两个顺序界和质量，坐标度量在有界球上给同一拓扑。若某个 \(d_0\) 小于 NPU33，则对每个 \(f\) 有某个 \(q\) 使其归一积分大于 \(d_0\)。按开覆盖取有限张 \(q_j\)。这些积分向量的像是紧凸集，和闭正交盒 \((-\infty,d_0]^J\) 不交。取最近点连线分离，法向系数非负，归一后为概率 \(c_j\)。于是对每个 \(f\) 加权和仍大于 \(d_0\)。由于最小值对 \(q\) 凹，取一张 \(q=\sum c_j q_j\) 即可。反向是一般极小极大不等式。固定 \(q\) 把 \(f\) 放在最小的 \(h\) 上就得两式，\(b_0\) 取质量 \(M\) 的切点。特别只要找出**一份**输出预测使其最差 \(M\) 质量上的平均重合不够小，就能给上端。预测不见 \(w\)。

另一路从给定 \(f\) 求最优输出。对每个 \(z\) 令
\[
 L_{z,x}(a)=\frac{\int {\bf1}_{k_z(x\mid y)>a}\omega_f(z,y)\,dy}{n_f(z)},\qquad
 \sup_q\int f h_{\tau,q}\,d\nu
 =\int n_f(z)\min_{0\le\gamma\le1}
 \left[e^\tau\gamma+\int dx\int_0^\infty(L_{z,x}(a)-\gamma)_+\,da\right]dz .
 \tag{NPU38}
\]
逐 \(x\) 只可由零起用到 \(a=e^\tau q_z(x)\)。对任何 \(\gamma\) 上式是上端。因 \(L\) 递减，给每个 \(z\) 取同一 \(\gamma\) 使 \(L>\gamma\) 的体积不超过预算、\(L\ge\gamma\) 的体积不少于预算，在等号水平按每个 \(x\) 的可用长度作同一比例插值即取等。若 \(\gamma=0\)，填满正支撑后任补。正水平的体积至多 \(1/\gamma\)，因 \(L\) 的全积分为一。用有理水平下确界可测地选取。这次复核 NFC77 时保留了给 \(z\) 的逐行输入权。把这一根的 \(f(w)\) 数值作为额外信息传给预测，会改变问题。

同理可直接用前几根作较弱检验。给每个 \(z\) 选可测正收缩 \(P_z\)，迹至多整数 \(R_*\)，有
\[
 \begin{split}
 h_P(w)&= E_\mu[\langle\sqrt{k_Z(\cdot\mid y)},P_Z\sqrt{k_Z(\cdot\mid y)}\rangle\mid w],\\
 \inf_{f\in\mathcal A_M}\frac1M\int\sum_{j\le R_*}s_j(A_{f,z})^2dz
 &=\sup_P\frac1M\int_0^M h_P^\uparrow(a)\,da .
 \end{split}\tag{NPU39}
\]
给 \(f\) 后用正交基中 \(P_z\) 的对角权在零与一之间、和至多 \(R_*\)，取第一批向量投影可达。这一步也可用可数个有理向量组生成的投影取逐点近极大，有限维谱投影由迹范数连续性逼近，取首个合格编号。再用 NPU37 证明，有限混合仍是正收缩。交换以后不能擅自把正收缩类缩到投影类。

### 4.4　换成物理低窗的一份墙权

沿 [NFC44–45](../physical-facet197/README.md)，用三个切向格平移群的共同平均 \(P_{\rm mom}\)，\(\lambda_{\rm th}\) 为共同调平的热对数根。取
\[
 \Pi_*={\bf1}_{|\lambda_{\rm th}|\le W^{-1/2}} P_{\rm mom},\qquad
 d\nu_* =|\Pi_*(w)|^2dw,\qquad
 \Delta=\||\Pi_*|-W_b\|_{\rm HS}\le C\sqrt W .
 \tag{NPU40}
\]
\(H_1\) 同时按 NFC4 选够大。此处只改墙底，给 \(w\) 后的真桥、NPU11、18 和 NPU23 都不改。对 NPU26 选出的 \(f\)，用一次平方差和 Cauchy，
\[
 \int f\,|d\nu_*-d\nu|\le 2\sqrt M\,\Delta+\Delta^2
                \le C M W^{-1/2}.
 \tag{NPU41}
\]
故在新底下的 \(f\) 可再乘常数降到 \(M/2\)。每个预定的有界事件，归一概率最多增 \(C W^{-1/2}\)。对新底选择的预测也可在原底上作同一个函数。NPU29–38 对新底、质量 \(M/2\) 仍给 NPU30、36 的指数精度。若用带号的 \(\Pi_*\) 代替条件概率核，这个证明就不适用。

### 4.5　两处严格性

第一，用单一 \(w,z\)，总量 \(M\)，均匀输入 \(1,\ldots,N\)，以概率 \(1-\eta\) 输出共同空字，否则报输入。按置换平均可取各非空字预算相同，先给空字 \(1-\eta\)，再等分余款，因为空字每单位费用省一，非空字至多省 \(1/N\)。故
\[
 \mathcal B_\tau(M)=1-\left[\eta-\frac{e^\tau-1+\eta}{N}\right]_+ .
 \tag{NPU42}
\]
若固定 \(0<\eta<1\)，\(e^\tau=o(N)\)，NFC76、85 的两种费用都是 \(M\) 阶，NPU36 却失败。故保留几乎全质量的结论有实质差异。生成例子时 \(w\) 可另取任意独立变量，\(\nu\) 总量可大于 \(M\)。

第二，NPU31 也不能代替 NPU30。取素数 \(p\)，在 \(n=p^d\) 个点的仿射空间中均匀取一张超平面作 \(y\)，以 \(1-\epsilon\) 均匀报平面上一点，以 \(\epsilon=p^{-2}\) 报全空间均匀点。仍只用单一 \(w,z\)，总量一。给定行与均匀边缘的比至多 \(p\)。平方根振幅的输出 Gram 矩阵有等对角和等非对角，由仿射群的二重传递即知。在常数单位向量上及其正交补上的根依次为
\[
      \lambda_1=\frac{(\sqrt{p(1-\epsilon)+\epsilon}+
                           (p-1)\sqrt\epsilon)^2}{p^2},\qquad
      \lambda_2=\cdots=\lambda_n=\frac{1-\lambda_1}{n-1}.
 \tag{NPU43}
\]
前式直接对每一行求平方根之和，后式用迹一。以 \(u=\log p\) 为比较参数，\(d=\lceil u^2\rceil\)，秩 \(\lfloor e^{C u^2}\rfloor\) 的头部平方和仍 \(O(e^{-u})\)。然而 \(\mathcal B_\tau(1)=1\) 对所有 \(\tau\ge u\) 成立。由 NPU34，\(\sigma\gg u\) 时可作的算子谱截幅必丢掉几乎所有质量。这是严格正概率表的对照，两个小表都没有假定 Wilson 实现。


## 五　从内外两族源直接给核上端

以下都取 NPU18 的两圈。先给一个只涉及真条件核的门槛，再把要估的量写成交叉响应或耦合费用。式中 \(z\) 不再是原墙钉值，内积分只有 NPU23 的 \(\theta\)。

### 5.1　允许一组候选，不向预测透露输入

令 \(0<\alpha<1\)。对每个 \(z\) 取至多 \(J=\lfloor e^{\ell/8}\rfloor\) 张预定概率密度 \(q_{z,j}(x)\)。定义
\[
 D_\alpha(p\Vert q)=
    -\frac1{1-\alpha}\log\int p^\alpha q^{1-\alpha},\qquad
 L_z(y)=\min_{j\le J} D_\alpha(k_z(\cdot\mid y)\Vert q_{z,j}).
 \tag{NPU44}
\]
可以在测得 \(z,y\) 后挑费用最小的一张。取 \(\alpha=1-\eta_0/U\)，\(\eta_0>0\) 固定充分小。对任何一套这样的候选，
\[
 \boxed{\quad
          \lambda^{Z,y}\{L_Z(y)<\ell/3\}\le Ce^{-cU}.
       \quad}\tag{NPU45}
\]
确实把候选先按等权混合作 NPU22 的一张预测，达标处每个 \(\log(k_Z/q_{Z,j})\ge 3\ell/4-\log J\ge5\ell/8\)。在给 \(z,y\) 后，令 \(d(z,y)\) 为任一张未达 \(\ell/2\) 的联合失败概率，按 \(k_z(\cdot\mid y)\) 积分。若 NPU22 的指数为 \(c_0>0\)，则 \(d\le e^{-c_0 U/2}\) 除质量 \(Ce^{-c_0 U/2}\)。好行上按成功与失败分开，对失败部分用 Hölder，得到
\[
 e^{-(1-\alpha)D_\alpha(k_z\Vert q_{z,j})}
       \le e^{-(1-\alpha)\ell/2}+d(z,y)^\alpha
       \le 2e^{-(1-\alpha)\ell/2}.
 \tag{NPU46}
\]
末式取 \(\eta_0\sup(\ell/U^2)<c_0/4\) 及 \(U\) 充分大。扣除 \((\log2)/(1-\alpha)=O(U)\) 即得 NPU45。反向在任何给定行上
\[
 \Pr_{p}\{\log(p/q)<a\}\le
                       \exp[(1-\alpha)(a-D_\alpha(p\Vert q))].
 \tag{NPU47}
\]
所以针对指数小的失率，适当的 \(\alpha\) 可以保留平方对数的尺度。若固定 \(\alpha=1/2\)，NPU46 的第二项一般只能给 \(U\) 阶。这个近一选取可避免把高信息完全归给小概率离群值。

### 5.2　高斯读数的精确积分

给定 \(z\)，记 \(F=F_z\)。在 \(\theta\) 上先取两种概率 \(P_0,P_1\)，令 \(p_j(x)=\int\varphi_1(x-F)dP_j\)。可取 \(P_0=\alpha_{z,y}\)，\(P_1\) 任一按 \(z\) 预选的参考。对 \(0\le s'\le1\) 和 \(\xi\in\mathbb R^{\dim x}\)，记
\[
 \begin{gathered}
 H_j(s',\xi)=\int e^{\xi\cdot F-s'|F|^2/2}\,dP_j,\qquad
 m_j=\nabla_\xi\log H_j,\qquad \partial_{s'}H_j=-\tfrac12\Delta_\xi H_j,\\
 d\zeta_{s'}^\alpha(\xi)=
 \frac{\varphi_{s'}(\xi)H_0(s',\xi)^\alpha H_1(s',\xi)^{1-\alpha}\,d\xi}
      {\int\varphi_{s'} H_0^\alpha H_1^{1-\alpha}} .
 \end{gathered}\tag{NPU48}
\]
\(\varphi_{s'}\) 的协方差为 \(s'\mathbf1\)，在零处用点质量。\(m_j\) 是对应指数改权后的 \(F\) 均值。直接微分给
\[
 \boxed{\quad
 D_\alpha(p_0\Vert p_1)=
          \frac{\alpha}{2}\int_0^1\int|m_0-m_1|^2\,d\zeta_{s'}^\alpha\,ds'.
 \quad}\tag{NPU49}
\]
具体地，写 \(H=H_0^\alpha H_1^{1-\alpha}\)。则
\[
 (\partial_{s'}+\tfrac12\Delta)H
             =-\tfrac12\alpha(1-\alpha)H|m_0-m_1|^2 .
 \tag{NPU50}
\]
正向热方程给 \(\partial_{s'}\varphi_{s'}=\Delta\varphi_{s'}/2\)。分部积分后取 \(\int\varphi_{s'}H\) 的对数导数。起点积分为一，终点由 \(p_j=\varphi_1H_j(1,\cdot)\) 给出 NPU44。每个固定 \(z\) 和有限格上 \(F\) 有界，均值有界，被积函数除高斯以外至多按 \(\exp(C_z(1+|\xi|))\) 增长，边界项消失。令 \(\xi=\sqrt{s'}\,N\) 可直接送到零。这一步不需 \(C_z\) 对格距一致，也不把 \(s'\) 当物理热时。

### 5.3　只剩相隔两圈的混合响应

取 \(P_0=\alpha_{z,y}\)，\(P_1=\alpha_{z,y_0}\)，参考 \(y_0=y_j(z)\) 来自候选表。把 \(H_z(\theta)\) 专指 NPU23 的外源向量。对一条从 \(y_0\) 到 \(y\) 的分段光滑路 \(y_u\)，在原内积分上取
\[
 d\gamma_u(\theta)\ \propto\
  \exp\{\xi\cdot F_z-s'|F_z|^2/2+y_u\cdot H_z\}\,d\mathfrak m_z(\theta),
 \quad
 C_u={\rm Cov}_{\gamma_u}(F_z,H_z).
 \tag{NPU51}
\]
直接对归一积分求导得 \(m_0-m_1=\int_0^1 C_u\dot y_u\,du\)。各候选可在见到 \(y\) 后自行选路。于是
\[
 \boxed{\begin{aligned}
 D_\alpha(k_z(\cdot\mid y)\Vert k_z(\cdot\mid y_0))
 &=\frac{\alpha}{2}\int_0^1\!\!\int
           \left|\int_0^1 C_u\dot y_u\,du\right|^2d\zeta_{s'}^\alpha\,ds'\\
 &\le\frac{\alpha}{2}\int_0^1\!\!\int\!\int_0^1
          |C_u\dot y_u|^2\,du\,d\zeta_{s'}^\alpha\,ds'
          =:\mathcal R_z(y,y_0).
 \end{aligned}}\tag{NPU52}
\]
内源只出现在距外源至少 \(v/2-O(1/L)\) 的格上。外源若有共同标量因子，在协方差中完全消失。对第一行可保留不同插值位置之间的抵消，第二行是直接上控。这里没有 \(\dim x\) 或 \(\dim y\) 的额外乘数，向量平方本身仍包含所有方向。把给定 \(z\) 的改权 \(\mathfrak m_z\) 换成无残墙的普通自由边界会改变 \(C_u\)。

例如可以用更粗的上端。若有沿每条路的矩阵或端向量估计
\[
 |C_u\dot y_u|\le b_z(s',\xi,u,y,y_0),\qquad
 \mathcal R_z(y,y_0)\le\frac{\alpha}{2}
     \int_0^1\!\!\int\!\int_0^1 b_z^2\,du\,d\zeta_{s'}^\alpha\,ds',
 \tag{NPU53}
\]
则只需检验这个单一方向。直接用算子范数再乘 \(|y-y_0|\) 也合法，但这个长度随裸格坐标增长。此处没有证明任一交叉协方差自动可和。

### 5.4　另一个不用插值的核估计

对 NPU48 的任一 \(P_0,P_1\)，取 \(F\) 两个像概率的任意耦合 \(\Gamma\)，写两坐标为 \(f_0,f_1\)。几何均值凹性和高斯配方给
\[
 \begin{split}
 D_\alpha(p_0\Vert p_1)
 &\le -\frac1{1-\alpha}
       \log\int e^{-\alpha(1-\alpha)|f_0-f_1|^2/2}\,d\Gamma\\
 &\le \frac{\alpha}{2}\int|f_0-f_1|^2\,d\Gamma .
 \end{split}\tag{NPU54}
\]
确实对每个 \(x\)，将两个高斯密度的 \(\alpha,1-\alpha\) 次幂相乘再对 \(\Gamma\) 积分，Hölder 给 \(p_0^\alpha p_1^{1-\alpha}\) 为上端。对 \(x\) 积分后是首行对数内的量。次行 Jensen。若可让约定平方距离不超过 \(\ell/3\) 的耦合质量为 \(a>0\)，首行至多 \(\alpha\ell/6+\log(1/a)/(1-\alpha)\)。特别在 NPU45 的好行上，**每个**这样的耦合都须满足
\[
       \Gamma\{|f_0-f_1|^2\le\ell/3\}\le e^{-(1-\alpha)\ell/6}.
 \tag{NPU55}
\]
若不同候选的 \(F\) 像概率可以由一个共同低维坐标生成，仍然要在完整的 \(F\) 像上算距离。此式不要求两个原场独立重抽，能用同一组高频噪声作耦合。

### 5.5　把上端直接用于普通圆

取 \(D_j^+(z,y)\) 为 NPU52、53、54 的任一可测上端，可逐候选选取。记
\[
 E_+=\{\min_jD_j^+(Z,y)<\ell/3\},\qquad
 a_+(w)=\Pr_\mu(E_+\mid w).
 \tag{NPU56}
\]
若候选在给 \(z\) 后才选，仍须在读 \(y\) 以前固定整套参考。NPU26、45 在同一份 \(f\) 上给
\[
 \frac1M\int_0^M a_+^\uparrow(u)\,du\le Ce^{-cU},
 \qquad
 \nu\{w:a_+(w)\le e^{-cU/2}\}\ge M(1-C e^{-cU/2}).
 \tag{NPU57}
\]
后一式先在 \(P_f\) 下用 Markov，再用 \(f\le1\)。因此若能在最差的 \(M\) 质量上让某一张候选表的平均覆盖率至少 \(e^{-o(U)}\)，即可排除当前支。也可从相反一侧直接用
\[
 \int \min\{\ell/3,\ \min_j D_j^+(Z,y)\}\,d\mu
                \ \ge\ (\ell/3)\,M(1-Ce^{-cU}).
 \tag{NPU58}
\]
这一步用同一个 \(f\)，不必将普通圆先除以其可能很大的总迹。若只在 \(\mu\) 归一后的多数行上给出上端、例外质量仍能覆盖 \(M\)，就未必足够。

还可不用概率底，对紧致内场逐行筛选。NPU13 下，NPU11 的逐坐标高斯尾和给
\[
       \lambda\{\max_p|Z_p|>3\}\le C m e^{-c\beta/s}\le Ce^{-c'U}.
 \tag{NPU59}
\]
因为 \(|\sigma+s\tau|\le2,\ \beta/s\gtrsim m/\ell\)，而 \(m\gg L^2\)，\(U=O(\log L)\)。若能对每个 \(\max_p|z_p|\le3\) 预选上述张数的参考，在全部 \(y\) 上使某一上端 \(<\ell/3\)，就与 NPU45、59 矛盾。给 \(y\) 也可先限在显式球内。NPU18 的每个外源分量均值长度至多 \(2\sqrt{3\beta}\)，对 \(O(m)\) 组四维高斯取并，把每组半径定成 \(2\sqrt{3\beta}+C\sqrt{\log L}\) 即可。这个一致条件只需真内核，不需另外比较各号后验。NPU57 的平均口径则容许坏行。


## 六　固定物理隙与改用较粗的公开读数

### 6.1　段缩而距离不缩

可以让 \(G\) 缩到 \(10v\)，同时让两圈间距保留为固定物理比例。取
\[
 v\le b_1\le b_{\max},\qquad d=50 b_1,\quad h=30 b_1,\quad
 |x_{\rm 段心}|=25 b_1,\qquad u_1=b_1/4,\quad u_2=3b_1/4 .
 \tag{NPU60}
\]
\(b_{\max}\) 固定充分小。原圈外扩宽度用 \(b_1\)，完整墙在相对时间 \(\pm2b_1\)，普通拼圆高 \(8b_1\)。段长仍 \(10v\)。逐步核对缩放。NPU4 要用的两道隙各长 \(10v\) 减端边改动，ESP13、16 正允许时间宽与隙长之比增长。NPU9 的 TV 比较则按整圈的高 \(2b_1\)、宽 \(10v+2b_1+O(1/L)\)、列间隔至少 \(30b_1\) 来做，故仍有固定指数。NPU5 只换两墙物理距离，NPU10 的 \(m\asymp b_1 L^3\)，与 NPU13 的相对精度相应调整。内外两圈在距段端各 \(b_1/4\) 和 \(3b_1/4\) 处穿过残墙，和 NPU18 的分类相同。于是 NPU22–59 的全部判据适用。若在同一带上平移段心或更换段长，给定一对完整时间墙的 \(A_\kappa,\rho\) 均不变，NPU26 的同一个 \(f\) 适用于每处预定布局。比较的是各自的边缘表，不必假定重叠布局在给墙后独立。

### 6.2　把加粗的损失分给两组远端读数

取 NPU13 的 \(0<s<1\) 和 \(Z^0=Z\)。将混合面按沿 \(x\) 离段投影的距离分为两组，在 \(b_1/2\) 以内的一组记为 \(A_0\)，其余为 \(A_1\)。端层归属最多改变一格。下文 \(A_0,A_1\) 是面集，与原框短端无关。各组另附条件独立的标准高斯读数
\[
 T_j=\sqrt{\beta(1-s)}\,(\tau_p)_{p\in A_j}+N^{(j)},\qquad
 Z^{j+1}_{A_j}=Z^j_{A_j}+\sqrt{(1-s)/\beta}\,T_j,\quad j=0,1 .
 \tag{NPU61}
\]
其它分量保持。给原场后，\(Z^2\) 正是全部用 \(s_p=1\) 的读数。由 NPU12，给 \(Z^j,T_j\) 的 \(D'\) 条件律恰等于给 \(Z^{j+1}\) 的条件律。事实上乘入 \(T_j\) 的条件密度只添加 \(\sqrt{\beta(1-s)}T_j\cdot\tau_{A_j}\) 和常数，\(|\tau_p|^2=1\)。这也解释了为何不必再给早先读数。故逐根有
\[
 \begin{split}
 \imath(G:B\mid Z^0)-\imath(G:B\mid Z^2)
 &=\imath(B:T_0\mid Z^0)-\imath(B:T_0\mid G,Z^0)\\
 &\quad+\imath(G:T_1\mid Z^1)-\imath(G:T_1\mid B,Z^1).
 \end{split}\tag{NPU62}
\]
正号项的有源两栏都相隔至少 \(b_1/2-O(1/L)\)。第一个 \(T_0\) 看靠段的补路径，另一栏只看圈。第二个 \(T_1\) 看靠圈的补路径，另一栏只看段。原 \(R\) 均没有再作硬条件。负号项只用负尾。

具体给出可复算的充分条件。记
\[
 Y_0'=B,\quad Y_1'=G,\qquad
 P_j^+=p(T_j\mid Y_j',Z^j,w),\qquad
 Q_j=q_j(T_j\mid Z^j),\qquad \alpha_+=1+1/U .
 \tag{NPU63}
\]
\(Q_j\) 可选普通圆上的相应边缘，也可选任一给定条件下的有界中心、单位噪声高斯混合。给足完整两墙 \(w\) 后，NPU5 的改权消失，故 \(P_j^+\) 用同一个普通桥内的条件积分，在两底上相同。墙与每组补路径仍隔至少 \(b_1-O(1/L)\)。这里第二项只给 \(G,Z^1\) 时，\(B\) 未给，不能免费把分子换成普通圆边缘。NPU48–50 对 \(\alpha_+>1\) 仍成立，\(H_1\) 的倒数至多按 \(\exp(C_z(1+|\xi|))\) 增长。可用这些式子估 \(D_{\alpha_+}(P_j^+\Vert Q_j)\)。另有上端
\[
 D_{\alpha_+}(P_j^+\Vert Q_j)
 \le\frac1{\alpha_+-1}\log
       \int e^{\alpha_+(\alpha_+-1)|f_0-f_1|^2/2}\,d\Gamma .
 \tag{NPU64}
\]
这里 \(f_0,f_1\) 是两种高斯均值，\(\Gamma\) 是任一耦合。证明按每个 \(x\) 以第二种密度给耦合改权，对 \(u^{\alpha_+}\) 用 Jensen，再作高斯配方。正指数不能沿用 NPU54 的平方均值上端。

令 \(\mathcal E\) 表两项之一的上述散度或预选上端超过 \(\ell/32\)。在低行上由指数矩，
\[
 P_j^+\{\log(P_j^+/Q_j)>\ell/16\}
      \le e^{-(\alpha_+-1)\ell/32}.
 \tag{NPU65}
\]
逐正号项写成 \(\log(P_j^+/Q_j)\) 加上 \(\log[p(T_j\mid Y_j',Z^j)/P_j^+]\) 和 \(\log[Q_j/p(T_j\mid Z^j)]\)。后两项各用一次 \(U\) 和 \(e^{-U}\) 的负尾。预测始终不见 \(w\)。用 NPU16、62、65，再用 NPU18–21 在给 \(Z^2\) 的场上另取两圈读数 \(x',y'\)，对任何 \(q\) 得
\[
 \boxed{\quad
 \lambda\left\{\log[k_{Z^2}(x'\mid y')/q_{Z^2}(x')]<\ell/2\right\}
 \le Ce^{-cU}
    +\frac{\sqrt{C_0}}{W}
       \left(\int\Pr_\mu(\mathcal E\mid w)^2d\nu\right)^{1/2}.
 \quad}\tag{NPU66}
\]
所有 \(Z^0,T_0,T_1\) 的收费先于新两圈读数，历次公开值没有交给新的预测。两项 \(\ell/16\) 及所有 \(O(U)\) 的总扣除后尚有 \(\ell/2\)，最后用 NPU5。若末项也指数小，可以把第四节的门槛统一缩小后用全对称读数。未证该附加条件。NPU24–25 说明仅凭分解恒等式和小面价去掉这笔响应费有风险。

## 七　正单面有限群的反查

### 7.1　去掉两截残墙的损失可以是全额

在二维格上取有限群 \(\Gamma\)，阶 \(Q\)，均匀 Haar。单面用 [NFC53–57](../physical-facet197/README.md)
\[
 w_\epsilon(U)=1-\rho_0+Q\rho_0{\bf1}_{U=1},
       \qquad \rho_0=1-\epsilon,\quad 0<\epsilon<1 .
 \tag{NPU67}
\]
可按不同因子作积。\(B\) 为矩形边界，\(G\) 是一条内水平弦的中段，左右至少各余一键 \(R\)。三段使用原边。外部任意条件或非负改权只需不动这只盘内的点规和内部作用，特别可取由远片共轭类读出的号。

**删去 \(R\)。** 给 \(B\) 后 \(G\) 的每个顶点都严格在盘内，可对给定的两套段边值依次解顶点规变将一套送到另一套。故 \(G\) 是积 Haar，和 \(B\) 独立。**只给 \(R\)。** 此时仍可把 \(G\) 两端点规分别沿已给左右残墙传到各自的圈端点，令每根已给残边保持不变，圈未给。只要外部条件允许在这些端点作规变，\(G\mid R\) 仍为积 Haar。以下普通圆和远号改权均满足这一点。

给 \(B,R\)，记 \(g\) 为 \(G\) 的有序积。由给定上下边界及 \(R\) 解平坦关系，分别要求 \(g=g_+,g_-\)。上、下两块面数为 \(n_+,n_-\)，\(\rho_\pm=\rho_0^{n_\pm}\)。按真 Haar，核为
\[
 \boxed{\quad
 k_R(G\mid B)=
 \frac{(1-\rho_++Q\rho_+{\bf1}_{g=g_+})(1-\rho_-+Q\rho_-{\bf1}_{g=g_-})}
 {1-\rho_+\rho_-+Q\rho_+\rho_-{\bf1}_{g_+=g_-}},\qquad
                \imath(G:B\mid R)=\log k_R(G\mid B).
 \quad}\tag{NPU68}
\]
把自由横边逐列卷积，或先把每条纵列规到只余一个积。常数与平坦点质量的混合在卷积时只乘平坦系数，故两块各给分子的一项。再积 \(g\) 得分母。其余段内分解只用 Haar。全平坦时给 \(B,R\) 恰定 \(g\)，于是信息为 \(\log Q\)，而去 \(R\) 时始终是零。即使只把 \(R\) 中一根键留空，也可在该处断开规变，段积重新均匀。这个论证处理二维的开弦。四维整截面的原边含有回路，不能照搬端点处自由规变的结论。

### 7.2　同一只普通拼圆的谱检验也会分开

沿 NFC62–65，令 \(N=p(f)\) 是分拆数，取两组
\[
 \begin{gathered}
 \Gamma_1=S_f\times C_2,\quad Q_1=2f!,\qquad
 \Gamma_2=\langle a,b\mid a^{2N-3}=b^2=1,\ bab=a^{-1}\rangle\times C_2,
                     \quad Q_2=8N-12,\\
     \rho_{\rm first}^{\mathcal A}=e^{-1/N^3},\qquad
     \rho_{\rm second}^{\mathcal A}=e^{-2/\sqrt N}.
 \end{gathered}\tag{NPU69}
\]
\(\mathcal A\) 是原圆面数。两个第一因子类数同为 \(N\)。将一片用点规化到有序积的共轭类，一条扫过面积份额 \(\xi\) 的真热弧在每个因子上为 \(P_{\rm const}+(\rho^{\mathcal A})^\xi(1-P_{\rm const})\)。因此两轴全部热表以及二元中心交换在物理空间上同时酉等价。按 NFC64 的**全部移动号**一次权 \(W_{\rm all}\sim2\sqrt N\)，令 \(u=\log W_{\rm all}\)。此处的室可辨集为空，\(W_{\rm all}\) 不作 NPU2 的 \(W\)。

普通拼圆面数为原来的有界倍，取未归一质量 \(Z_{\rm circ}\)，则 \(Z_{\rm circ}=2N+O(\sqrt N)\)。各面同时取平坦项的未归一贡献为 \(2N(1-O(N^{-1/2}))\)，其余项非负，故普通概率在平坦事件上的质量至少 \(1-O(N^{-1/2})\)。在该事件上，NPU68 逐因子给 \(k_R\ge Q_i\,(\rho_+\rho_-)_{\rm first}(\rho_+\rho_-)_{\rm second}\)，因为每个分母至多为该因子群阶。取 \(0<M\le Z_{\rm circ}\)，用常数 \(f=M/Z_{\rm circ}\) 及普通输出边缘 \(\bar k=1\)。于是对任意固定 \(d_0>0\)，充分大 \(f\) 在第一模型有
\[
        \mathcal P_{d_0u^2}(M)\le\mathcal D_{d_0u^2}(M)
                         \le O(N^{-1/2}).
 \tag{NPU70}
\]
这里 \(f\) 表示对称群的参数时与上文函数 \(f(w)\) 区分。只需 \(\log N\le3\sqrt f\) 和 \(\log(f!)\gtrsim f\log f\)，见 [NS37](../physical-slit194/README.md)。第二模型的每个核只看 \(g\)，按均匀 Haar 恒不超过 \(Q_2\)。所以对每一个墙权 \(f(w)\)，用共同输出 \(q_R=1\) 即得
\[
 \mathcal B_{\log Q_2}(M)=1,\qquad
          \mathcal P_{d_0u^2}(M)\ge1-\sqrt{Q_2}\,e^{-d_0u^2/2}.
 \tag{NPU71}
\]
在第一模型若去 \(R\)，未给 \(R\) 的真核就是一，NPU71 也同样成立，右端的 \(Q_2\) 改成一。两组严格正有限群模型给的是**原表** \(z=R,y=B,x=G\) 上的结论。这既不反驳 NPU16 的含噪保留，也未假定四维 \(SU(2)\) 的有源几何能由两轴抽象热谱决定。

## 八　两圈同时加噪，得到交叉协方差平方的精确费用

NPU52 用一个外源位移。对普通拼圆的整张表可以免去这个因子，而且不必重建每个输出密度。先给一个有限维恒等式，再区分两种可计算的核。第一种只用普通拼圆，第二种只积到外圈，允许外部任意改权。

### 8.1　双参数恒等式

在任意概率底上取有界实向量 \(F,J\)，不要求独立。令 \(x=F+N,\ y=J+N'\)，两份噪声标准高斯，彼此及与底独立。引入 \(0\le s,t'\le1\) 的辅助读数和生成函数
\[
 \begin{gathered}
 \xi=sF+\sqrt s\,N,\qquad \eta=t'J+\sqrt{t'}\,N',\\
 H(s,t',\xi,\eta)=E\exp\{\xi\cdot F-s|F|^2/2+\eta\cdot J-t'|J|^2/2\},\\
 d\zeta=\varphi_s(\xi)\varphi_{t'}(\eta)H\,d\xi\,d\eta,\qquad
 L(s,t')=\int\log H\,d\zeta .
 \end{gathered}\tag{NPU72}
\]
\(s,t'\) 为零的坐标取点质量。这里的 \(H\) 只在本小节表生成函数。\(d\zeta\) 恰是相应两份读数的联合律。零参数时令对应向量也为零，积分掉另一读数得到相应边缘。故
\[
 I(x:y)=L(1,1)-L(1,0)-L(0,1)+L(0,0).
 \tag{NPU73}
\]
在 \(\xi\) 方向令 \(D_s=\partial_s+\Delta_\xi/2\)，在 \(\eta\) 方向令 \(D_{t'}=\partial_{t'}+\Delta_\eta/2\)。两者都消掉 \(H\)。逐个高斯变量分部积分如 NPU50，得到
\[
 D_s(H\log H)=|\nabla_\xi H|^2/(2H),\qquad
  \partial_s L=\tfrac12\int|\nabla_\xi\log H|^2\,d\zeta .
 \tag{NPU74}
\]
令 \(A=\partial_{\xi_i}H\)。有 \(D_{t'}A=0\)，由乘积和商的微分法则
\[
 D_{t'}(A^2/H)=
       |\nabla_\eta A|^2/H-2A\nabla_\eta A\cdot\nabla_\eta H/H^2+
       A^2|\nabla_\eta H|^2/H^3
       =H|\nabla_\eta(A/H)|^2 .
 \tag{NPU75}
\]
混合导数 \(\partial_{\eta_j}\partial_{\xi_i}\log H\) 是给两读数后 \(F_i,J_j\) 的协方差。由 NPU73–75，
\[
 \boxed{\quad
 I(x:y)=\frac12\int_0^1\!\!\int_0^1
 E\!\left[\left\|{\rm Cov}(F,J\mid \xi,\eta)\right\|_{\rm HS}^2\right]ds\,dt' .
 \quad}\tag{NPU76}
\]
先在正参数小方框上做两次微积分，再送下端到零。固定有限格、给定公共资料时，\(F,J\) 有界，所有一、二阶对数导数有界，\(H\) 与其倒数至多按读数长度的指数增长。NPU73 的极限由 NPU72 的固定噪声表示和控制收敛给出。这里的期望包括实际读数，不能在一次未经改权的协方差上直接作平方。

有分组顺序的版本也成立。将 \(F,J\) 分别分组为 \(F_p,J_q\)，令每组的时间 \(s_p(r),t_q(r')\) 各沿 \([0,1]\) 从零连续、分段光滑、单调增到一。一组可以在别的组读完之后才开始。给定 \(r,r'\) 的全份相应读数记为 \(\mathcal O\)，有
\[
 I(x:y)=\frac12\int_0^1\!\!\int_0^1
     \sum_{p,q}\dot s_p(r)\dot t_q(r')
     E\|{\rm Cov}(F_p,J_q\mid\mathcal O)\|_{\rm HS}^2\,dr\,dr'.
 \tag{NPU77}
\]
把 NPU74 的各方向分别按链式取导，再用 NPU75 即可。为避开零参数的整段，先把每条时间路换成 \(\epsilon+(1-\epsilon)s_p\) 及另一侧同式，积分后由有界性取极限。两侧选择不同的顺序不改变全积分。只取其中几个响应项通常只给互信息的下端。

### 8.2　普通拼圆直接验收，不需要挑外源

在 \(\mu/\mu(1)\) 下先给 \(Z=z\)，其余场用 NPU12 积掉残墙后的真底。内圈的 \(F=F_z\)，外圈同样取**两侧之和** \(J=J_z=(\sqrt a\,(u+v'))_{\rm 外圈}\)，包括未定外边。此时读数噪声正符合 NPU72。写 \(\mathcal I(z)\) 为 NPU76 右侧。给 \(\xi,\eta\) 的场积分可以直接用原面权表示。譬如在内圈，原来 \(a u\cdot v'\) 在指数中变为
\[
 a u\cdot v'+\xi_p\cdot\sqrt a\,(u+v')-s a|u+v'|^2/2
      =(1-s)a u\cdot v'+\sqrt a\,\xi_p\cdot(u+v')-s a .
 \tag{NPU78}
\]
外圈用 \(t'\) 同式。原面的混合耦合只减不反号。内外混合面没有重叠，故两个替换可同时实施。NPU23 的 \(H_z=\sqrt a\,u\) 只含外圈里侧，在本款不能以它替 \(J_z\)。

用 \(q_z=p_\mu(x\mid z)\) 这一张普通输出作预测。由 NPU20，
\[
 \mathcal I(z)=\int D_{\rm KL}\big(k_z(\cdot\mid y)\Vert q_z\big)\,p_\mu(dy\mid z).
 \tag{NPU79}
\]
NPU45 对一张预测成立，且 \(D_{\rm KL}\ge D_\alpha\)，后者由对 \(\exp[-(1-\alpha)\log(p/q)]\) 用 Jensen 得到。在 \((z,y)\) 的合格行上，散度至少 \(\ell/3\)，由 NPU26，合格行在 \(\mu\) 下的未归一质量至少为 \(M(1-Ce^{-cU})\)。对每个 \(z\)，\(\mathcal I(z)\) 以及 \(\ell/3\) 都不小于该条件的合格行概率乘 \(\ell/3\)。因此
\[
 \boxed{\quad
 \int\min\{\ell/3,\mathcal I(z)\}\,d\mu^Z(z)
                 \ge (\ell/3)M(1-Ce^{-cU}).
 \quad}\tag{NPU80}
\]
一个充分上端是将普通拼圆的 NPU76 积分对 \(d\mu^Z\) 积回，得到 \(o(W^2 U^2)\)。无需给各墙选 \(f\)。若改用给定墙权 \(f\) 的底，须将 NPU76 的后验全按该底重算。对 NPU26 那一份 \(f\)，以 \(P_f\) 的输出预测重用 NPU22，得到
\[
 P_f^Z\left\{ I_{P_f}(x:y\mid Z=z)<\ell/2\right\}\le Ce^{-cU}.
 \tag{NPU81}
\]
这里先按 \(Z\) 用 Markov 使低于 \(3\ell/4\) 的条件失率指数小。任一条件信息密度的负部期望至多一，因负尾至多 \(e^{-v}\)。故好 \(z\) 上条件均值至少 \((3\ell/4)(1-Ce^{-cU})-1\)。NPU81 对 \(\lambda\) 同样成立。它没有声称 NPU80 中归一后的普通圆典型 \(z\) 都满足 NPU81。

### 8.3　只积到外圈，外场缩成紧集上的源

在外圈每一项取外侧的 \(d_p=\sqrt a\,v'\)，拼成 \(d\)，此处不表示 NPU3 的框半长。所有可能值都落在
\[
        \mathcal K_z=\prod_{p\in{\rm 外圈}}\sqrt{a_p}\,S^3 .
 \tag{NPU82}
\]
允许把实际不能同时实现的边值也列入这个紧集，用来做上端。给 \(z,d\)，未读外圈高斯以前，交界项正是 \(d\cdot H_z\)。故不论外场如何改权，内场取 \(\alpha_{z,d}\)，且
\[
     x=F_z+N,\qquad y-d=H_z+N',\qquad
     p(x\mid z,d)=k_z(x\mid d),\qquad p(x\mid y,z,d)=k_z(x\mid y).
 \tag{NPU83}
\]
末式用 \(|H_z|^2=\sum a_p\) 固定，故 \(y-d\) 的高斯似然乘 \(e^{d\cdot H_z}\) 后，只余 \(e^{y\cdot H_z}\) 随内场改变。新加的 \(d\) 作为给定量只用于分析，未交给公共预测器。

令 \(\mathcal V_z(d)=I(x:y\mid z,d)\)。它是 NPU76 在 \(F_z,H_z\) 和底 \(\alpha_{z,d}\) 上的值。给 \(z,d\) 后的两份辅助读数记为 \(\xi,\eta\)，第二份作用于 \(y-d\) 的无噪声均值。写 \(C(s',\xi,u)\) 为 NPU51 中外源取 \(u\) 的协方差。则
\[
 \boxed{\quad
  \mathcal V_z(d)=\tfrac12\int_0^1\!\!\int_0^1
              E_{\alpha_{z,d},N,N'}\|C(s',\xi,d+\eta)\|_{\rm HS}^2\,ds'\,dt' .
 \quad}\tag{NPU84}
\]
因为 \(-t'|H_z|^2/2\) 不随内场变化，内后验正好是 NPU51。这里用的是里侧 \(H_z\)，没有任何未读外场。另一项用一个参考 \(d_0\in\mathcal K_z\)。NPU49 取 \(\alpha\uparrow1\) 给
\[
 \begin{split}
 \mathcal L_z(d,d_0)&=D_{\rm KL}(k_z(\cdot\mid d)\Vert k_z(\cdot\mid d_0))\\
 &=\frac12\int_0^1E_{\alpha_{z,d},N}
     \left|\int_0^1 C(s',\xi,d_0+r(d-d_0))(d-d_0)\,dr\right|^2ds'.
 \end{split}\tag{NPU85}
\]
核是有界中心高斯混合，密度比对数至多线性增长，NPU48 的均值有界，故取极限合法。两项使用同一族混合响应。

由 NPU83，对任意输出密度 \(q_z\) 有
\[
 \begin{split}
 E\left[\left.\log\frac{k_z(x\mid y)}{q_z(x)}\right|z,d\right]
     &=\mathcal V_z(d)+D_{\rm KL}(k_z(\cdot\mid d)\Vert q_z),\\
 I(x:y\mid z)&=E[\mathcal V_z(d)\mid z]+I(x:d\mid z).
 \end{split}\tag{NPU86}
\]
第一式插入 \(k_z(x\mid d)\) 即得，正无穷时也可用非负 KL 分解。第二式取本试验输出边缘。对于至多 \(e^{\ell/8}\) 张预定参考 \(d_j(z)\)，同样有
\[
 \boxed{\quad
 \lambda^{Z,d}\{\mathcal V_Z(d)+\min_j\mathcal L_Z(d,d_j(Z))<\ell/2\}
                                                        \le Ce^{-cU} .
 \quad}\tag{NPU87}
\]
如 NPU46，先作一张等权预测，故所有参考在同一根上同时达 \(5\ell/8\) 除指数小。现在按 \(z,d\) 而非 \(z,y\) 作 Markov。每张参考在给 \(z,d,y\) 后仍有至多一的负部期望，因为 NPU83 最后一式。再用 NPU86 即得。NPU57 的最差 \(M\) 质量比较也可用于这个覆盖事件。与 NPU52 的原判据相比，\(d\) 局限在已知紧集，新增的 \(\mathcal V\) 用交叉协方差平方直接计算，外高斯无界位移不再进方向因子。

### 8.4　局部核给任意外场的最佳统一上端

固定 \(z\)。令 \(\tau\) 是 \(\mathcal K_z\) 上任意概率，\(k_\tau=\int k_z(\cdot\mid d)d\tau(d)\)。那么
\[
 \boxed{\begin{split}
 \mathcal C(z)&=\max_\tau\int
   [\mathcal V_z(d)+D_{\rm KL}(k_z(\cdot\mid d)\Vert k_\tau)]\,d\tau(d)\\
 &=\inf_q\sup_{d\in\mathcal K_z}
   [\mathcal V_z(d)+D_{\rm KL}(k_z(\cdot\mid d)\Vert q)] .
 \end{split}}\tag{NPU88}
\]
第一行按 NPU83 生成场时恰是以 \(d\sim\tau\) 生成的 \(I(x:y\mid z)\)。若仅允许物理上可实现的 \(d\) 和外场，取大集合仍给上端。证明时，\(k_z(\cdot\mid d)\) 连续依赖 \(d\)，密度夹在同一个标准高斯乘 \(e^{\pm C_z(1+|x|)}\) 之间。NPU84、85 给 \(\mathcal V_z(d),\mathcal L_z(d,d_0)\) 连续。第一行泛函对紧集上概率的弱拓扑连续，由紧性取到极大 \(\tau_*\)。也可把紧集按直径趋零的嵌套有限划分逐次取收敛子列，由一致连续性恢复所有连续函数的积分。换 \(k_\tau\) 为 \(q\) 后积分多 \(D_{\rm KL}(k_\tau\Vert q)\)，故第二行不小于第一行。沿 \((1-h)\tau_*+h\delta_d\) 在零处求右导数，得到
\[
         \mathcal V_z(d)+D_{\rm KL}(k_z(\cdot\mid d)\Vert k_{\tau_*})
                                                   -\mathcal C(z)\le0 .
 \tag{NPU89}
\]
微分时输出密度的导数积分为零，共同高斯界给支配。取 \(q=k_{\tau_*}\) 即得反向。用一份固定的单位球面乘积坐标乘 \(\sqrt{a_p}\)，在可数稠密集上取有理有限分布，NPU88 首行的上确界不变，故 \(\mathcal C(z)\) 可测。结合 NPU59、81，
\[
 \boxed{\qquad
 \lambda^Z\{\mathcal C(Z)<\ell/2\}\le Ce^{-cU},\qquad
        \sup_{\max_p|z_p|\le3}\mathcal C(z)\ge\ell/2 .
 \qquad}\tag{NPU90}
\]
这给只用内场的统一条件。例如对所有有界 \(z\) 能给出一份参考 \(d_0\)，使 \(\sup_{d\in\mathcal K_z}(\mathcal V_z(d)+\mathcal L_z(d,d_0))<\ell/2\)，就已足够。对这一句逐个 \(z\) 存在即可。若只控制 NPU84 而允许不同外源的 \(k_z\) 彼此分离，NPU86 的第二项仍可能很大。

## 九　把局部上端限到真残墙生成的单位源

NPU90 的一致检验用了 \(|z_p|\le3\) 的整球。若目标是直接在内场上控 NPU88，实际可以只处理真残墙生成的单位四元数，而且有一项只用原面价的规变估计。这不需要把 NPU13 的公开读数再加粗。

### 9.1　零公开噪声与规变不变量

直接给原 \(R\)。对每个混合面置 \(z^R_p=\sigma_p(R)\)，则给 \(R\) 后剩余作用恰为 NPU12 后的作用，所有 \(a_p=\beta\)。直接从 NPU9 做 NPU18–21，这次公共资料取 \(R\)，得到
\[
 \Pr_\lambda\{\imath(x:y\mid R)<\ell-2U\}\le Ce^{-cU},\qquad
              \lambda^R\{\mathcal C(z^R)<3\ell/4\}\le Ce^{-c'U}.
 \tag{NPU91}
\]
第二式按 NPU81 先对 \(R\) 用 Markov。充分晚 \(\ell-2U\ge7\ell/8\)，失率指数小的那些条件下，扣至多一的负部期望后仍有 \(3\ell/4\)，再用 NPU83、88。此处 \(\mathcal C\) 只需知道 \(z^R\)，各混合面上的外加场都是单位长。把 \(Z=\sigma(R)\) 当作零噪声的连续条件时可能没有 Lebesgue 密度，NPU91 直接按给 \(R\) 的核证明。

记 \(R^g_e=g_vR_eg_w^{-1}\) 对正边 \(e=(v,w)\)。点规在残墙顶点任取，延到外面任补。路径只在两个端点余共同正交变换。给 \(z^R\) 作这一变换，NPU23 的内场可换元，\(F_z,H_z\) 各按自己的端点正交旋转，NPU82 的整个候选集同样双射，故
\[
 \mathcal C(z^{R^g})=\mathcal C(z^R),\qquad
 2\sum_{e\in R}|1-R_e^g|^2\le\sum_{p\in\mathcal P_R}|1-z^{R^g}_p|^2
                 \le18\sum_{e\in R}|1-R_e^g|^2 .
 \tag{NPU92}
\]
前一界每根边取两个时间邻面，后一界每条路径至多三键，每键至多六面。这里只比较确定的局部核，不声称依原场挑出的 \(g\) 保持抽样律。

### 9.2　从残墙本身的面价选规

把残墙两端交点的 \(y,z\) 边归圈，段含端点和跨口键。于是 \(R\) 在每边是一条三维条带及圈端的悬边。悬边可单独在叶顶点规为一，不涉及带内面。记
\[
 P_R=\sum_{\text{面全部在 }R}|1-U_p|^2,\qquad
 Q_R=\min_g\sum_{e\in R}|1-R^g_e|^2.
 \qquad
 \boxed{\quad cP_R\le Q_R\le C(m/k^2+k^2 P_R).\quad}
 \tag{NPU93}
\]
这里 \(m=|\mathcal P_R|\) 与条带边数可比。\(k\ge2\) 整数，取 \(10k\) 小于最短带边格数。首式按每面四边的三角和 Cauchy 求和。次式给任意场，拼接用 [LA38–41](../physical-lace183/README.md) 的局部规平均思路，这里给一份只需三维条带面价的证明。

各方向按 \(k\) 到 \(2k\) 格点分成段，乘积成核心盒。每盒向各侧扩 \(k\) 格，遇条带外沿截住。扩盒边长至多 \(4k\)，每点只在常数个扩盒内。取一扩盒 \(D\)，第三坐标记 \(z_3\)，其层数 \(n_3\)。选一层 \(z_*\) 使此层 \(xy\) 面价和不超过全盒该类面价和除以 \(n_3\)。先把第三方向的边规为一，在基层把全部 \(y\) 边规为一，在该层第一行把 \(x\) 边规为一。这是一棵树。所得局部规 \(g^D\) 满足
\[
 \sum_{e\subset D}|g_v^D R_e-g_w^D|^2
                    \le C k^2\sum_{p\subset D}|1-U_p|^2 .
 \tag{NPU94}
\]
确实对一根 \(x\) 或 \(y\) 边沿第三方向走到所选层，相邻差长就是相应竖面的弦距。沿各列作 Cauchy 再按层求和，至多 \(n_3^2\) 倍竖面平方和。基层的 \(x\) 边沿 \(y\) 走到第一行，同理付 \(n_y^2\) 倍该层 \(xy\) 面价。把这一项重复 \(n_3\) 次用所选层的平均抵消，不额外损失一维。

对每个盒取 \(\chi_D(v)=(1-\operatorname{dist}_\infty(v,D_{\rm core})/k)_+\)，各盒另取独立单位 Haar 四元数 \(q_D\)。令
\[
 S_v=\sum_D\chi_D(v)q_D g_v^D,\qquad
 g_v=S_v/|S_v|,\qquad E|S_v|^{-2}\le4 .
 \tag{NPU95}
\]
给其余项，至少有一项系数为一，故只需估 \(E|q+a|^{-2}\)。若 \(|a|\le1/2\) 或 \(|a|\ge2\) 直接成立。中间范围，取极轴朝 \(-a\)，分母至少 \(1-\cos\theta\)。Haar 角底与 \(\sin^2\theta\,d\theta\) 成正比，约掉后 \(1+\cos\theta\) 的积分给上端二。零分母只在零测集。

逐边先用归一映射的差，再用有限重叠和帽函数的相邻差，
\[
 |g_vR_e-g_w|^2\le
   \frac{4|S_vR_e-S_w|^2}{|S_v|^2}
 \le\frac C{|S_v|^2}\left(k^{-2}+
       \sum_{D\supset e}|g_v^D R_e-g_w^D|^2\right).
 \tag{NPU96}
\]
若一个端点的帽正，另一端仍在扩盒内。分子上端已与 \(q_D\) 无关。逐边平均求和用 NPU94–95，便有一份规达到 NPU93。这个证明不要求在不同盒的重叠上事先挑定相同的中心符号。

令 \(B_\beta=1+\beta\)。FI93 在原普通圆对条带内面应用，再按 NPU2 换权。取 \(k=\max(2,\lceil B_\beta^{1/4}\rceil)\)，因 \(\beta=O(\log L)\) 可满足 NPU93 的几何。小 \(\beta\) 也可用每面四的上端。得到
\[
 \lambda\left\{ P_R>Cm/B_\beta\ \text{或}\ Q_R>Cm/\sqrt{B_\beta}\right\}
                     \le Ce^{-cU}.
 \tag{NPU97}
\]

### 9.3　真实一次权接近平方根尺度时再缩小

如果使用 LA35–41 的无源小盒输入，另有加强。只在 \(P\) 的原圆先用它，记 \(B=B_\beta\)。给原场和每个小盒的辅助规后，先对 LA38 的拼接高斯平均。由 LA40–41，存在非负 \(U_e',V_e'\)，使
\[
 Q_R\le C\sum_{e\in R}(U_e'+V_e'),\qquad
 E_P e^{c B U_e'}\le C,\qquad E_P V_e'\le C B^{-49/32}\log^{C}(2+B).
 \tag{NPU98}
\]
\(E_P\) 在这里也平均各盒辅助量。具体地取 LA35 的高斯部分平方在覆盖该边的常数个盒求和，再加帽差平方作 \(U_e'\)，余项平方和作 \(V_e'\)。高斯部分在给各自局部图后每个实分量的方差由 LA36 对角界至多 \(C\beta^{-1}\)，统一小指数的高斯积分和有限次 Hölder 就给中式，盒间不用独立。帽差平方为 \(O(\beta^{-19/16})\)。LA35 中 \(t=\beta^{1/16}\)，故 \(t^{-49/2}\) 在此为 \(\beta^{-49/32}\)。LA41 对拼接高斯平均后的逐边平方上端为 \(C(U_e'+V_e')\)，而 \(Q_R\) 不超过任一整场规在残墙上的费用。这里的补场是同一普通根，未对固定号调用无源盒结论。只需 \(\beta\) 足够大时的 LA 输入，有界范围另用确定上端并放大常数。

设 \(D_*=1+X/W^2\)。对 \(U_e'\) 的边平均先用指数凸性，对 \(V_e'\) 用 Markov。再用
\[
 \int (d\Sigma/dP)^2dP=\sum_{i\in S}\pi_i^2/p_i\le C X/W^2,\qquad
 \lambda\{Q_R/m>d\}^2\le C D_*
     \left[e^{-c B d}+\frac{B^{-49/32}\log^C(2+B)}{d}\right].
 \tag{NPU99}
\]
第一式用到号在原来两片上可读。第二式对只看原根的 \(Q_R\) 事件用 Cauchy。因此令
\[
 \Psi=\min\left\{\sqrt B,\ 1+\log D_*+
              D_* B^{-17/32}\log^{C}(2+B)\right\},\qquad
             \lambda\{Q_R/m>C'\Psi/B\}\le1/4
 \tag{NPU100}
\]
在 \(C'\) 足够大时成立。第一档由 NPU97，第二档将 \(d=C'\Psi/B\) 代入 NPU99。若 \(D_*\le\sqrt B\)，可用 \(C(1+\log D_*)\) 代替 \(\Psi\)。不使用 LA 输入时以下恒可单取 \(\Psi=\sqrt B\)。

还有下端。预选条带内部 \(\gtrsim m\) 张相隔至少三格的切向面，每张留一根边。给其余场，这些边条件独立，因为不共面，外号和改权均不读它们。每根密度为 \(e^{\kappa\Re U}\) 的归一平移，\(\kappa\le6\beta\)，峰值至多 \(CB^{3/2}\)，可在半径 \(B^{-1/2}\) 的球上积分得出。面距一小于 \(c_1B^{-1/2}\) 的条件概率至多 \(Cc_1^3\)，取到 \(1/16\) 以下。若所选数为 \(n\)，至少一半落入小球的概率至多 \(2^n(1/16)^{n/2}\)。由 NPU93，
\[
                 \lambda\{Q_R<c m/B\}\le Ce^{-cm}.
 \tag{NPU101}
\]
合用 NPU91、92、97、100、101，在充分晚每层**至少有一份确定的条带场** \(R^\circ\) 使
\[
 \boxed{\begin{gathered}
 z_p^\circ=\sigma_p(R^\circ),\qquad |z_p^\circ|=1,\qquad
        \mathcal C(z^\circ)\ge 3\ell/4,\\
 P_{R^\circ}\le Cm/B,\qquad
          \frac cB\le\frac1m\sum_p |1-z_p^\circ|^2\le C\Psi/B .
 \end{gathered}}\tag{NPU102}
\]
选 \(Q_R\) 的极小规，逐根用 NPU92。因 NPU100 只需常数正质量，没把这个结论写成指数精度的典型最优规。如果 \(X/W^2\) 有界，输出源均方距的两端同为 \(1/B\) 阶。NPU102 将统一核估计的范围限得更小。总面数 \(m\) 和局部耦合 \(\beta\) 仍在，均方小不能直接将 \(z^\circ\) 逐点替换成一。这里不再固定原端点读测试，从条件容量比较中去掉点规也没有声称对原开弦直接抹去残墙。


### 9.4　整盒估高斯总量可去掉 \(\log D_*\)

还可直接用无源小盒的 [LA35–37](../physical-lace183/README.md) 证明更小的范围。回到 NPU93–96 的三维条带拼接，悬边仍单独处理。令 \(B=1+\beta\) 充分大，\(k=\lceil \sqrt B\rceil\)。每个扩盒 \(D\) 嵌在一份四维开盒内，边长至多 \(5k\)，小于 LA34 允许的长度。无需沿第四方向同时估一大批边。在**普通原圆**每盒加该处的辅助量，取局部规 \(g^D\)。对扩盒内三维条带边可以写
\[
 g_v^D R_e (g_w^D)^{-1}-1=G^D_e+E^D_e,\qquad
 E_P|E^D_e|^2\le C B^{-2}\log^{C}(2+B).
 \tag{NPU103}
\]
\(G^D\) 在给局部图及其读数后为中心高斯，仍服从 LA36。说明为何 NPU103 的余项强于直接代入 LA35。保留 LA37 的工作盒、随机移位、耦合和条件均值场 \(U_*\)，只是将场 \(U_*\) 的角点树重取在这份 \(5k\) 以内的小盒中。任一边的树回路按坐标先后交换一步与各段，至多用 \(Ck\) 张预定面。用逐面均方 \(CB^{-3}\log^C(2+B)\) 和 Cauchy，树规后的均值场距一均方至多 \(Ck^2B^{-3}\log^C(2+B)\)。实际线性坐标换成高斯的均方费用为 LA37 第一式 \(CB^{-2}\log^C(2+B)\)，对指数映射用有界一阶导数。高斯处按均值坐标展开，二阶余项均方由对角方差给 \(CB^{-2}\)。左右乘只由给定图与其读数决定，故一次项恰是同一 LA36 意义的高斯。三者相加给 NPU103。各盒可给同一原场后按本盒的条件律补辅助量。没有要求不同开盒的高斯联合为高斯。

把 \(G^D\) 限在条带边所有实分量。设其条件协方差为 \(K_D\)，相应 LA36 上控阵为 \(A_D\)，则
\[
 0\preceq K_D\preceq A_D,\qquad
 {\rm Tr}\,K_D\le Ck^3/B,\qquad
 \|K_D\|_{\rm op}\le\|A_D\|_{\rm op}\le Ck/B .
 \tag{NPU104}
\]
前一序用 LA36 的秩一测试。最后只对 \(A_D\) 按行求绝对和。半径 \(j\) 的三维格壳至多有 \(C(1+j)^2\) 个分量，每项至多 \(CB^{-1}(1+j)^{-2}\)。没有对 \(K_D\) 本身作逐项支配。

令 \(T_D=k^{-3}\sum_{e\subset D}|G^D_e|^2\)，\(V_D=k^{-3}\sum_{e\subset D}|E^D_e|^2\)，横线记对盒的等权平均。设 \(\lambda_j\) 为 \(K_D\) 各本征值。取固定充分小 \(c_0>0\)，高斯积分给
\[
 \begin{split}
 \log E\big[\exp(c_0 B k^2 T_D)\mid\text{局部图及读数}\big]
   &=-\tfrac12\sum_j\log(1-2c_0B\lambda_j/k)\le C k^2,\\
 E_P\exp(c_0 B k^2\overline T)&\le e^{Ck^2},\qquad
 E_P\overline V\le C B^{-2}\log^C(2+B).
 \end{split}\tag{NPU105}
\]
第一式用 \(2c_0B\lambda_j/k\le1/2\) 及迹界，第二式仅用凸性，第三式用 NPU103。不逐盒取并，故盒数再大也不付对数。

在 NPU96 中以新规代替树规，先平均独立左乘 \(q_D\)。扩盒数 \(\asymp m/k^3\)，得到 \(Q_R/m\le C(k^{-2}+\overline T+\overline V)\)。于是对所有 \(x\ge1\)，
\[
 \boxed{\quad
 \lambda\{Q_R/m>C_0 x/B\}^2
   \le C D_*\left(e^{-c Bx}+\frac{\log^C(2+B)}{B x}\right).
 \quad}\tag{NPU106}
\]
这里先在普通根上用 NPU105，\(C_0\) 取到能吸收 \(e^{Ck^2}\)。再按 NPU99 的第一式把只依原场的事件换权。可用确定上端补齐有界的 \(B\)。这给 NPU102 中 \(\Psi\) 的加强版
\[
 \boxed{\qquad
         \Psi_{\rm box}=\min\{\sqrt B,\ 1+D_*B^{-1}\log^C(2+B)\}.
 \qquad}\tag{NPU107}
\]
第二档将门槛再乘充分大的常数，因 \(Bx\) 至少为常数倍 \(B+D_*\)，两项连同前因子都可压到 \(1/32\) 以下。第一档仍用 NPU97。特别是任一固定 \(\epsilon>0\) 下 \(D_*\le B^{1-\epsilon}\) 已足以得到 NPU102 的两端均为 \(1/B\) 阶。若只照录 LA35 的较粗余项而不重取树规，NPU105 后一项用 \(B^{-49/32}\log^C(2+B)\)，同法也能把 NPU100 中的 \(\log D_*\) 去掉。所有加强均明确依赖无源小盒输入，未假定任意给号或加源工作盒享有同一估计。


## 十　把真外源与固定外源的两圈相关分开

NPU88 是平均费用，可能受少量极大值影响。以下还给同一局部核的逐消息结论。取 NPU102 的源，允许 NPU107 的加强。可以同时要求在这份真残墙下
\[
 \Pr\!\left\{\log[k(x\mid y)/q(x)]<3\ell/4\
   \text{或}\ \max_p|y_p|>2\sqrt\beta+C\sqrt{\log L}\right\}
       \le \varepsilon^8,\qquad \varepsilon=e^{-c_3 U}.
 \tag{NPU108}
\]
这是 NPU91 按 \(R\) 作 Markov 后同 NPU100 等取交，\(c_3>0\) 充分小。此处 \(k=k_{z^\circ}\)，\(q=p_\lambda(x\mid R)\)，都在同一份选规后的坐标。真残墙的外部改权只影响外源分布。按 NPU82–83，令 \(\tau\) 为该条件下真实外源 \(d\) 的分布，\(h_d\) 为给 \(d\) 的 \(y\) 分布，记
\[
        p_d(x)=k(x\mid d)=\int k(x\mid y)\,dh_d(y),\qquad
        q(x)=\int p_d(x)\,d\tau(d).
 \tag{NPU109}
\]
这里没有要求真实外号的改权本身规不变。先选原条件，再用固定规变把该条件下的读数和外源一道送过去。逐组球界直接用 NPU18 的高斯尾。

固定 \(N=\lfloor e^{\ell/4}\rfloor\)。对任意 \(\varepsilon\le a_0\le1/16\)，下列两种情形至少发生一种。所有译码区都在同一个内读数 \(x\) 空间。

1. 有 \(N\) 份可实现的真外源 \(d_j\) 和两两不交的译码区 \(D_j\)，使
\[
             p_{d_j}(D_j)\ge1-4a_0 \qquad (1\le j\le N).
 \tag{NPU110}
\]
2. 有一份可实现的外源 \(d\)、一个公共输出事件 \(E\)、同在 NPU108 球内的 \(N\) 份 \(y_j\) 及两两不交的 \(D_j\subset E\)，使
\[
 \begin{gathered}
     p_d(E)\ge a_0/2,\qquad
     k(E\mid y_j)\ge a_0/8,\qquad k(D_j\mid y_j,E)\ge1-\varepsilon,\\
     \mathcal V_{z^\circ}(d)\ge a_0\ell/8 .
 \end{gathered}\tag{NPU111}
\]
第二种解码只在 \(E\) 内承诺正确率，列出了每个消息通过这道筛的概率。外源没有随消息更换。

证明中用如下直接抽样。给一族输出密度 \(r_j\) 和随机选择一行的概率 \(\omega\)，以 \(\bar r\) 为混合输出。独立抽 \(2N\) 行，行 \(j\) 的接收区取 \(r_j\ge e^{\ell/3}\bar r\) 且无其它行达标处。可舍去 \(\bar r=0\) 的空底。在给实际输出 \(x\) 后，每个另抽的行越过阈值的概率至多 \(e^{-\ell/3}\)。故预期平均错率至多
\[
      \Pr_{\omega,r}\{\log(r_j/\bar r)<\ell/3\}
                                 +2N e^{-\ell/3}.
 \tag{NPU112}
\]
取一次不超过此上端的抽样，删去较差的一半，最大错率至多两倍上端。若从 \(\omega\) 限在质量至少 \(3/4\) 的行中抽，阈值仍用原 \(\bar r\)，两项上端各至多乘 \(4/3\)。这一步抽出的行只要错率小于 \(1/2\)，必两两不同。

置 \(E_d=\{p_d<e^{\ell/3}q\}\)。若 \(\int p_d(E_d)d\tau\le a_0\)，对 \(p_d,\tau\) 用 NPU112 即得 NPU110。否则令 \(b_d\) 为 NPU108 中给 \(d\) 的失率。因 \(p_d(E_d)\ge a_0/2\) 的各 \(d\) 合计仍有至少 \(a_0/2\) 的事件质量，可以找一份实际 \(d\) 使
\[
       p=p_d(E_d)\ge a_0/2,\qquad b_d/p\le 4\varepsilon^8/a_0 .
 \tag{NPU113}
\]
令 \(E=E_d\)。给 \(d,E\) 后的行概率是 \(k(E\mid y)dh_d(y)/p\)。该条件下对 NPU108 合格根，
\[
 \log\frac{k(x\mid y,E)}{p_d(x\mid E)}
   =\log\frac{k(x\mid y)}{q(x)}-\log\frac{p_d(x)}{q(x)}
                          +\log\frac{p}{k(E\mid y)}
   \ge (3/4-1/3)\ell+\log p\ge\ell/3 .
 \tag{NPU114}
\]
最后用 \(a_0\ge\varepsilon\)。在此行概率中，\(k(E\mid y)<p/4\) 的质量至多 \(1/4\)。按 NPU112 的限制版抽其余行，把球外也计为错，最大错率至多 \((8/3)(4\varepsilon^8/a_0+2Ne^{-\ell/3})\le\varepsilon\)。各行均在球内。再用 \(E\) 是 \(x\) 的函数和信息负部期望至多一，
\[
 \mathcal V_{z^\circ}(d)
 \ge p I(x:y\mid d,{\bf1}_E=1)
 \ge p\big[(1-4\varepsilon^8/a_0)\ell/3-1\big]\ge a_0\ell/8 .
 \tag{NPU115}
\]
这里均在同一 \(z^\circ\) 下，未用外源的高斯位移作有界原场。两种情况的选择只在 NPU109 的真分布上作，检验上端时可将外源扩大到 NPU82。

**直接检验。** 若能逐源把 NPU84 控到 \(o(\ell)\)，令 \(a_0=\varepsilon+9\sup_d\mathcal V_{z^\circ}(d)/\ell\)，充分晚就只能是 NPU110，且最大错率趋零。此时只需上控可区分的紧集外源个数。比如给所有允许的 \(z^\circ\) 找到少于 \(N\) 份参考 \(d_i\)，满足
\[
    \sup_{d\in\mathcal K_{z^\circ}}\min_i \mathcal L_{z^\circ}(d,d_i)
                                                    \le 1/8 .
 \tag{NPU116}
\]
则两个译码消息必共用一个参考。每个消息对自己的译码区与参考的概率差至多 \(1/4\)，因将 KL 在该区和补集上用 Jensen 压为二点 KL，后二点函数按第一概率的二阶导至少四，最低值为零。参考不能在两块不交的区域都给超过一半的质量。故 NPU116 配上上述 NPU84 上端即可排支。也可不用固定常数半径，若参考数至多 \(e^{\theta\ell}\)，\(\theta<1/4\)，NPU110 的某个消息对其指定参考必须付至少 \((1-4a_0)(1/4-\theta)\ell-O(1)\) 的 KL，因为同一参考盖住的译码区概率和至多一。后一断言把每份消息分给最近参考，按抽屉原理取分到最多消息的一份，再在这组中取参考概率最小的译码区。二点 KL 至少为真成功概率乘参考概率的负对数再减去 \(\log 2\)。两条都是对同一外圈里侧积分作的估计，目前没有在指定 Wilson 历史上给出这种覆盖。

**保留总门槛。** 两边不必取相同的消息数，且能收回上文为便读损失的常数。在 NPU108 中保留 NPU91 的 \(T=\ell-2U\) 代替 \(3\ell/4\)，选同一份源时直接按这个更高的门槛剔除坏条件。固定 \(a_0\) 如上。任取正整数 \(N_1,N_2\)，记
\[
       s_i=\log(2N_i)+4\log(1/\varepsilon),\qquad
       s_1+s_2+\log(2/\varepsilon)\le T .
 \tag{NPU117}
\]
则 NPU110 对 \(N_1\) 成立，或 NPU111 对 \(N_2\) 成立，其中 NPU111 最后一项改为
\[
            \mathcal V_{z^\circ}(d)
                 \ge p[(1-4\varepsilon^8/a_0)s_2-1] .
 \tag{NPU118}
\]
确实在 \(E_d\) 的定义和第一份抽样中用 \(s_1\)，NPU114 末端至少为 \(T-s_1-\log(2/\varepsilon)\ge s_2\)。两处竞争行的费用都为 \(\varepsilon^4\)，故所列最大错率保持。其余只要将 NPU115 的 \(\ell/3\) 换成 \(s_2\)。

令 \(M_1\) 是 NPU110 的最大消息数，\(M_2\) 是只要求 NPU111 首行和球界的最大消息数，允许为无穷。两者都在这一份 \(z^\circ\) 上取，第二者可自选固定外源与公共事件。二者至少为一。有限时以 \(N_i=M_i+1\) 代入，NPU117 必失败。由 \(2(M_i+1)\le4M_i\)，得
\[
         \boxed{\quad
         \log M_1+\log M_2>\ell-2U-9\log(1/\varepsilon)-\log32 .
         \quad}\tag{NPU119}
\]
这是一份源、一个内场对两种最大可译码数乘积的必要条件。\(a_0\) 取固定小常数时有固定的过筛率下端，取 \(\varepsilon\) 时第一类消息的最大错率也指数小。没有将第二类消息误作通过外场直接控制的输入。

## 十一　物理反查与尚缺输入

沿 [PE §12](../physical-pressure137/README.md)、[NC42](../physical-corridor189/README.md)、[NE 附录戊](../physical-elbow192/README.md) 与 [NFC §10](../physical-facet197/README.md) 使用相同标尺。

* 紧致 \(U(1)\) 的固定物理盒逐次取 \(\beta=B_0\log(1/a_{\rm lat})\)，\(B_0>8\)，保留磁分量。令 \(v_j=\coth(\pi j/32)\)，一色或三独立色 \(c=1,3\) 的 \(\limsup K(2)/\sqrt{K(1)K(3)}\le [4v_1v_3/(v_1+v_3)^2]^c<1\)。平坦角多不能给 NPU1 的三时条件。NPU18 单面的高斯配方本身也适用于单位复数。
* 自由三色 Maxwell 留整数电磁通量，先逐形状连续化。热长 \(\rho x\)、空间 \((x,Y,Z_{\rm box})\)。固定 \(Z_{\rm box}\) 而 \(x=Y\to\infty\)，通量因子按 \([x/(j\rho Z_{\rm box})]^3\) 增长，其三时比为 \(64/27\)。两横长固定仅延长 \(x\)，热秩有界。去谐和后，横光子模在 \(n=Y/a_{\rm lat},N_x=x/a_{\rm lat}\) 下有 \(YE_\gamma=2n\operatorname{arsinh}\sin(\pi/N_x)\)。方盒趋 \(2\pi\)，反动量对 \(4\pi<32\)，NC42 方盒预测率至多 \(2/3\)。固定横长且 \(N_x/n\to\infty\) 时能量趋零，该预测率趋一。两种限序不能相互替换。
* 等边共形窗口若归零后的普通正热表有有限极限，\(X\) 有界。两味伴随 Dirac 的形式两圈因子 \(2-40u\) 在 \(1/20\) 消失不够确立 Banks–Zaks 相。热 \(\mathcal N=4\) 还要检查物质权、平坦方向和反周期自旋结构的换轴。周期超迹不提供 NPU5 的正底。两种不同正根 \(a,b\) 及重数 \(p,q\) 给三时差 \(pqab(a-b)^2\)。
* 三维 Ising 型解禁闭临界几何固定 \(Z_c=1/T_c\)，则 \(Z_c/u_n\to0\)。若固定裸格热层数，\(N_\tau a_{\rm lat}\to0\)。均不在 NPU1 的四边同比限序。开链 \((\tanh\beta)^j>0\) 亦可趋零。
* UV 对照下 \(\beta\asymp\log L\)，\(4\sin^2(\pi/L)\ll1/\beta\)，恢复物理平方单位还需 \(a_{\rm lat}^{-2}\)。正余弦对的逐点平方和不分最低频与 \(k=\pi/2\) 的 \(8\sin^2(k/2)=4\)。两时间 \(g(t)=a e^{-vt}+b e^{-wt}\) 给 \(gg''-(g')^2=ab(v-w)^2e^{-(v+w)t}\)。保留共同 Gram、两时间、同色保和、\(d\chi\)、有序色括号及全部混合项。NPU48、72 的高斯参数、NPU11 的加噪强度与物理传递时间分开计。

**结论边界。** NPU30、34、36 给普通一张表上的必要条件。NPU52、54、57–59 可按行估计，NPU76–80 直接把一只普通圆上的互信息化为间隔两圈交叉协方差的平方积分，NPU84–90 只需外圈以内的核，NPU102、107 限制其测试源，NPU110、111、119 分开给两种可译码结论及总门槛。公开软化仍需较高精度，NPU66 为更粗读数另列费用。没有证明任何一套候选在指定历史上覆盖足够的真行，也没有得到排除本支所需的协方差或普通谱上端。固定号、不可辨变号和零动量近零根仍须另查。未过单尺度 32，未证指定相物理正隙。没有改冻结底座、既有稿或快照，未开新生产链。

## 十二　离线复算

在本目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[check.py](./check.py) 复算有限概率表、面分隔、正单面群模型和高斯响应。[Audit.lean](./Audit.lean) 用已缓存的 Lean 4.32.0 与 Mathlib，只检查注明的标量、有限和及分解步骤，逐条验公理并将警告作错。连续条件、可测选择、谱积分、极限和物理几何依正文。

复算包含 107,520 个四圈 Bayes 表元、271,296 个基本面、57,600 个公开高斯后验格与 69,120 个分组加粗后验格。单表检验另算 180 次有理极小极大及分位数对照，560 次逐条件输入加权阈值。三个有限群的半盘积分共 35,328 项。NPU49–54 的 120 组三重求积与直接积分之差低于 \(2\times10^{-13}\)，NPU76–90 的双参数、固定外源及通道分解在本批小表上误差均低于 \(2\times10^{-13}\)。还检验 750 份三维开盒树、38,400 条拼接边、20 份协方差序和 40,960 次小码本抽取。这些是合成有限表、确定格几何与数值积分，未对 Wilson 历史另取生产样本。

Lean 共 146 条，逐条检查仅用标准公理。NPU103–107 只形式化余项缩放、三维壳层、行列上界及尾式的代数步骤。NPU108–119 只形式化阈值、筛选、解码和二点概率的标量推论。局部图耦合、真实规变、条件高斯积分和连续译码抽样仍依正文及所引本地原稿。
