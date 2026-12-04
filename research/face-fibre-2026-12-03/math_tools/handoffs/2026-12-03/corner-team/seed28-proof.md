# 第 28 轮证明　原 Wilson 表的同系数捕获指数衰减

固定[原真空次序](../diagonal-table/WILSON.md)。四维普通各向同性纯 SU(2) Wilson，固定有限 \(\beta\ge2\)，先在每个偶空间盒取时间真空，再让三个空间周期都趋于无穷，取任一局域聚点。先在这同一态上证明下文各式，最后才放大表长。以下没有交换格距、表长与体积极限。

取 yz 面半迹 B，令 \(F=B-1\) 或 \(F=B-1+(T_{12}(B)-1)/44\)。时间与 x 的正转移为 P、S，沿片 x 平移为 U。任取 \(h,a,b\ge1,\ D\ge0\) 整数，置
\[
 v_h=(U^h-U^{-h})F,\quad Wp=p(P)v_h,\quad
 Lp=\tfrac12\sum_j p_j(U^{j+h}-U^{-j-h})F .
\]
在 \(D,D+a,\ldots,D+da\) 的时间表上取任一实 Ritz 方向，即
\(\langle Wr,(P^b-\lambda)Wp\rangle=0\) 对表内全部 r 成立。特别可取向前 b 步损失最小的那一个。记
\[
 k=d+1,\quad p(z)=z^D q(z^a),\quad q(w)=\prod_{i=1}^d(w-r_i),\qquad
 R=\sum_i r_i,\quad \ell=\lfloor R/4096\rfloor .
\]
第 3 节证明可取上述首一归一，\(0<r_i<1\)。记 \(A[p]=\|Wp\|^2,\ J[p]=\|Lp\|^2,\ H[p]=\langle Wp,Lp\rangle\)。
取[磁面费用](seed26-explore.md)的 \(A_0,\gamma,\rho\) 和[整线费用](seed27-explore.md)的 N。为统一取前稿第 3 节全耦合常数，基本面对应 \(A_0=5/2,\gamma=1/36,\rho=1/2870,N=319/4\)，十二次对应 \(A_0=235/22,\gamma=1/15246,\rho=\gamma/(N-\gamma)\)，N 用整线稿 §2 的显式有限和。

**结论。** 即使不知指定源是否有隙，仍有
\[
 \boxed{\quad {\cal C}(p)=\frac{H[p]^2}{A[p]J[p]}
       \le \frac{8N}{\gamma}\,4^{-\ell},\qquad
 R\ge 2n c^{1/n}\rho^{2a}-1,\quad c=\frac{\gamma^2}{4A_0^4} .\quad}       \tag{1}
\]
这里 \(a=1\) 时 \(n=d\)，否则 \(n=d-1\)，根和下端仅在 \(n\ge1\) 时使用。故固定步长 a，捕获有随 k 指数衰减的上界，统一于 D、h、b、\(\beta\) 及聚点。常数极保守。对任何阶数的旧半墙校正仍指数下降，见第 4 节。第 2 节给出空间半径只增 \(16a\ell\) 以内、原配对至少保留一半的显式改选。改选所得是相对节省，未证明改选后有统一正份额。第 5 节对真正一步损失趋零的向量排除了整条 x 线上同一面的全部改选。

## 1　由普通轴收缩缩小斜谱支撑

用[斜轴正规表示](seed26-sources.md)和[扇形配对](../radial-contrast/SECTOR.md)。有 \(|z|\le1\) 上的正测度 \(\nu\)，总质量 \(\|F\|^2\)，\(C(i,j)=\int z^i\bar z^j\,d\nu\) 对 \(i,j\ge0\) 成立。置 \(u_h=1-\bar z^{2h}\)。对任意实多项式 p、r，
\[
 \langle Wp,Lr\rangle=\Re\int p(z)\overline{r(z)}u_h\,d\nu,\quad
 H[p]=\int |p(z)|^2\Re u_h\,d\nu,\quad |u_h|\le\sqrt2\Re u_h.
\]
取 \(p=(1-z^a)^m\)。因 \(0\le P^a\le1\)，有 \(\|Wp\|\le\|v_h\|\)，而 \(\|Lp\|\le2^m\|F\|\)。由 Cauchy 及正测度的矩上端，
\[
                     |1-z^a|\le\sqrt2\qquad (\Re u_h\,d\nu)\text{ 几乎处处}.       \tag{2}
\]
确实若某个 \(2+\epsilon\) 以上有 \(|1-z^a|^2\) 的正质量，将与 \(H[p]\le 2^m\|v_h\|\|F\|\) 矛盾。零权处原复乘子也为零。可数个 a 可同时取满测集。这里只用这一个圆盘。

对任意实多项式 r，按系数平方和记 \(|r|_2^2\)。[整线稿 §2 的 (2)、(4)](seed27-explore.md)给
\[
       \frac{\gamma}{2\beta^2}|r|_2^2\le J[r]\le\frac{N}{2\beta^2}|r|_2^2 .       \tag{3}
\]
因为 \(Lr\) 的正负位置互异，合成系数平方和为 \(|r|_2^2/2\)，两侧常数精确抵消。下端也可直接用私边方差。上端用逐相中心化后的 \(m=0\) 式，未对未中心化的常数方向作整线估计。

## 2　一个有限多项式既减成本又保留原配对

定义 \(f_0=1\)，当 \(\ell\ge1\) 时令
\[
 u=((1-w)/2)^8,\qquad
 f_\ell(w)=(1-u)^\ell\sum_{j=0}^{\ell-1}{\ell-1+j\choose j}u^j,
                 \qquad \widetilde p(z)=p(z)f_\ell(z^a).
\]
多项式 \(f_\ell\) 的次数至多 \(8(2\ell-1)\)。将上式的 u 与 \(1-u\) 交换后相加恒为一。事实上和减一在 0 和 1 各有至少 \(\ell\) 重零，次数不足 \(2\ell\)。和式中的系数总和为 \({2\ell-1\choose\ell}<4^\ell\)。由 (2) 有 \(|u|\le1/16\)，故
\[
 |1-f_\ell(w)|\le(17/64)^\ell,\qquad
         \langle Wp,L\widetilde p\rangle\ge H[p]/2 .                   \tag{4}
\]
后式用了 \(|u_h|\le\sqrt2\Re u_h\)。这个乘子也可作用于任意 p，配对下端对整表同时有效。

在单位圆上 \(|u|\le1\)，用八次差分得 \(|1-u|\le4|1+w|\)，所以 \(|f_\ell(w)|\le(16|1+w|)^\ell\)。写 \(w=-e^{i\theta}\)，\(-\pi\le\theta\le\pi\)，\(y=|1+w|^2,\ V(\theta)=|q(w)|^2\)。逐根有
\[
 |w-r_i|^2=(1+r_i)^2-r_i y,\quad
 y(\theta/2)\le y(\theta)/2,\quad
 V(\theta)\le V(\theta/2)\exp(-Ry/8).
\]
最后一步对每个因子把半角值减去 \(r_i(y-y(\theta/2))\)，半角值至多 4。代入 Parseval，角度减半使积分至多付 2，\(\sup_{y\ge0} y^\ell e^{-Ry/8}=(8\ell/(eR))^\ell\)。因此对 \(\ell\ge1\)
\[
 \frac{|\widetilde p|_2^2}{|p|_2^2}
       \le 2\left(\frac{2048\ell}{eR}\right)^\ell
       \le 2\cdot4^{-\ell},\qquad
 \boxed{\quad\frac{J[\widetilde p]}{J[p]}
                \le \frac{2N}{\gamma}\,4^{-\ell} .\quad}               \tag{5}
\]
\(e>2\) 足够。步长与首距不改变系数范数。取 \(\ell=0\) 时末式仍成立。由 (4)、(5) 和普通 Cauchy 即得 (1) 首项。反向读，改选后捕获至少为原捕获的 \(\gamma 4^\ell/(8N)\) 倍。实际小表可直接算 (3) 左右的真实 J，亦可取任意正整数 \(\ell\) 用 (4) 与 (5) 第一项。这是一条有理系数的空间卷积，不要求预先知道未知谱密度。只要有 R 下端就能预选同一阶数。新词半径不超过 \(h+D+ad+16a\ell\)。

## 3　为什么真实最慢方向一定有足够多的正根

令 \(\mu\) 为 \(v_h\) 的 P 谱。由[反向一步与正交多项式](seed26-explore.md)式 (1)，对任意次数不超过 j 的多项式 g 有
\[
 \int |g(s)|^2d\mu\ \ge\
 \int (1-s)|g(s)|^2d\mu
 \ \ge\ \frac{\gamma^4(1-\rho^4)}{2A_0^6\beta^2}\rho^{4j}|g|_2^2,\qquad
 \|\mu\|\le 2A_0^2/\beta^2.                                           \tag{6}
\]
原稿中用的横距取 \(2h\)，整体平移不影响范数。式 (6) 保证无限多个内部支撑点。Ritz 值 \(0<\lambda<1\)，取 \(t=\lambda^{1/b}\)，\(x=s^a\)。由本征方程，
\[
 (x-t^a)q(x)\ \text{正交于次数至多 d 的多项式，权为}\quad
 d\eta=s^{2D}\frac{\sum_{j=0}^{b-1}s^{b-1-j}t^j}
                         {\sum_{j=0}^{a-1}s^{a-1-j}t^j}\,d\mu .
\]
在 x 上取推前。于是 \(\deg q=d\)，否则上式与自身正交。首一化后，\((x-t^a)q(x)\) 是 \(d+1\) 次正交多项式，所有根简单且在 \((0,1)\)。可用全部内部变号点的乘积检验。它的根是乘 x 压缩至次数至多 d 的谱，因为每个根处除以线性因子即给一个压缩本征向量。故 \(R+t^a\) 等于压缩迹。

若 \(a=1\)，此权相对 \(\mu\) 的乘子非减。否则将压缩再限制到 \(x\) 乘次数至多 \(d-1\) 的子空间，迹只减小。此时权变成 \(s^{2a}d\eta\)，相对 \(\mu\) 的乘子也非减，因为分母除以 \(s^{2a}\) 后逐项递减，分子乘 \(s^{2D}\) 后逐项非减。对每个固定多项式，按其模平方加权，递增倾斜使 x 均值不降。由最小最大原理，所余压缩的每个有序根均不低于直接用 \(\mu\)、次数至多 n 的根。因此只需下控后者的迹。

记 \(\pi_j(x)\) 为 \(\mu\) 推前下首一正交多项式，\(b_j=\|\pi_j\|/\|\pi_{j-1}\|\) 用该推前范数。这就是乘 x 三对角矩阵的正副对角元，按次数正交及比较首项即得。对其非负压缩用交替 \(\pm1\) 向量，故迹至少 \(2\sum_{j=1}^n b_j\)。再由 (6) 用于首一 \(\pi_n(s^a)\)，及 \(\rho<1/2\)，
\[
 \prod_{j=1}^n b_j=\|\pi_n\|/\|\pi_0\|\ge c\rho^{2an},\qquad
 R\ge 2n c^{1/n}\rho^{2a}-1 .
\]
最后一步取算术平均不小于几何平均并用 \(t^a\le1\)。这也证明 (1) 的第二项。任一 Ritz 向量均可用，未把所有一般时间方向都当作有正根。若 a 随表长增长，这个下端不必增长。

## 4　有限阶半墙误差也趋零，固定旧表可照扣

用[旧半墙记号](seed27-proof.md) \(Q=(I-\theta_x)/2,\ \mathcal P=E[\cdot\mid\mathcal A]\)，其中 \(\mathcal A\) 为时零闭负 x 半墙，\(B_0=Q\mathcal P Q\) 在奇空间上满足 \(0\le B_0\le1/2\)。令
\[
 Z_m=(I-\mathcal P)\sum_{i=0}^{m}B_0^i,\quad
 g=Lp,\quad M_\pm=U^{\pm(h+D)}q(U^{\pm a})F,\quad
 \epsilon_k=\frac{A_0\sqrt{k}}{\sqrt{2\gamma}}e^{-R/2} .
\]
\(m\ge0\) 或无穷。 \(g=(M_+-M_-)/2\)，\(M_-\) 已在旧半墙上，故
\[
 (B_0-\tfrac12)g=\tfrac12 Q\mathcal P M_+,\qquad
 \|\mathcal P M_+\|\le\|S^{h+D}q(S^a)F\|\le A_0/\beta .
\]
第一处范数比较先将条件域放到整个四维格的闭负 x 半侧，再用[普通轴整墙定理](seed19-sources.md)在 \(x=0\) 整片上条件化。末步逐根用 \(|s^a-r_i|\le1\)。另一方面
\[
      \sqrt{k}|p|_2\ge |q(-1)|=\prod_i(1+r_i)\ge e^{R/2}.
\]
用 (3) 即得 \(\|(B_0-1/2)g\|\le\epsilon_k\|g\|\)。因 \(s^j\) 在 \([0,1/2]\) 上导数至多 \(j2^{1-j}\le1\)，有
\[
 \|(QZ_m-(1-2^{-m-1}))g\|\le\epsilon_k\|g\|,\qquad
 \tfrac12 I\preceq Z_m^*Z_m\preceq 2I .
\]
故对任意 m，包括 421，原同系数校正词的捕获至多
\[
                     2\big(\sqrt{{\cal C}(p)}+\epsilon_k\big)^2.       \tag{7}
\]
此式的上端没有与表长无关的截断余项。精确校正下，原词和改选词各自的捕获都介于未校正值的一半与原值之间。改选词的一般有限校正下端为
\(\frac12[\sqrt{{\cal C}(p)J[p]/(4J[\widetilde p])}-2^{-m-1}]_+^2\)，直接用 (4) 得出。

**再扣固定旧表。** 设 \(\Pi_0\) 为固定有限个 \(Z_{b_j}P^{i_j}v_h\) 的投影，h 固定，删去相关列。对每个 \(y=P^iv_h\)，由 (2) 得
\[
 |\langle y,g\rangle|
       \le 2\|F\|^2\,|q(-1)| e^{-R/32} .
\]
确实 \(w=z^a\) 在带权支撑上满足 \(|1+w|\ge2-\sqrt2>1/2\)，而 \(|w-r|^2\le(1+r)^2-r|1+w|^2\)，逐根比较即可。另有 \(Z_j^* Z_m=\psi(B_0)\)，其中
\(\psi(s)=(1-s^{j+1})(1-s^{m+1})/(1-s)\) 在 \([0,1/2]\) 上模至多 2、导数模至多 8。因此
\[
 |\langle Z_j y,Z_mg\rangle|
 \le2|\langle y,g\rangle|+8\|y\|\epsilon_k\|g\|.
\]
用固定旧 Gram 的正下端及 (3)，得 \(\|\Pi_0 Z_mg\|/\|g\|=O(\sqrt{k}e^{-R/32})\)，统一于新 m。对原两把同一 \(Z_{421}\) 的旧表，下端也可直接由 (6) 和 \(Z_{421}^*Z_{421}\succeq I/2\) 取出。故 \((I-\Pi_0)Z_mg\) 的范数最终至少为 \(\|g\|/2\)，其与任一单位目标的配对改变至多上述投影范数。对原 Ritz 目标的新增捕获仍指数趋零。此结论只约束新增项，旧表自身的收益另计。若另在旧表盲空间重新极小化，须重验根条件。

## 5　当真实一步损失趋零，整条 x 线也不够

记 \(\mathcal L\) 为 \(F^\circ=F-E[F\mid\mathcal I]\) 全部 x 平移的闭线性包。依[零能表示](../mirror-state/SPECTRUM.md)逐相中心化。取任意单位向量 w，\(\varepsilon=\langle w,(1-P)w\rangle\)。对任意 \(\lambda>0\)，
\[
 \boxed{\qquad
 \|\Pi_{\mathcal L}w\|^2
 \le\frac N\gamma(\varepsilon+\lambda)\log(1+1/\lambda).
 \qquad}                                                            \tag{8}
\]
对任一有限线组合 g，由[整线稿 (2)、(4)](seed27-explore.md)有
\(\langle g,P^j g\rangle\le N\|g\|^2/[\gamma(j+1)]\)，由闭包延拓。展开 \((1+\lambda-P)^{-1}\) 并求和，得 (8) 所需的逆权上端。对 w、g 作加权 Cauchy 即证。取 \(\lambda=\varepsilon>0\) 得 \(O(\varepsilon\log(1/\varepsilon))\)。对于 x 奇目标，任意平移、跨 h 的面差、整个自适应再配系数一起都受此限，精确校正的奇表也不例外。这里不假设 Wilson 中这类向量必然存在。

**任意共同有限校正阶，固定态下也消失。** 写 \(\mathcal L_-=Q\mathcal L\)。映射 \((B_0-1/2)|_{\mathcal L_-}\) 紧。事实上奇表由 \((U^j-U^{-j})F^\circ/2,\ j\ge1\) 合成，(3) 给双向有界的系数坐标。上面 \(M_+\) 的半墙估计给出各像平方和至多 \(\sum_{j\ge1}\|S^jF^\circ\|^2/4\)。该和有限，因为沿 x 的二点 \(c_i=\langle F^\circ,S^iF^\circ\rangle\ge0\)，取长度 L 的归一同号连续段，用整线稿 (4) 的 \(m=0\) 得
\[
 c_0+2\sum_{i=1}^{L-1}(1-i/L)c_i\le N/\beta^2 .
\]
故紧性成立。每个 \(K_m=(B_0^{m+1}-2^{-m-1})|_{\mathcal L_-}\) 都紧，且 \(\|K_m\|\to0\)。若固定该态，单位 x 奇 \(w_j\) 的一步损失趋零，则 \(w_j\rightharpoonup0\)，因为任一弱聚点都在零能空间，而逐相反射不变性使零能全为偶。于是 \(\sup_m\|K_m^*w_j\|\to0\)。结合 (8)、\(QZ_m=I-B_0^{m+1}\) 与 \(Z_m^*Z_m\succeq I/2\)，得到
\[
                 \sup_{m\ge0}\|\Pi_{Z_m\mathcal L_-}w_j\|^2\to0 .
\]
这里每张整表用同一 m，未把所有 m 的试词合并后再投影。紧性这一步没有给出跨态统一速率。

## 6　可复核范围

第 2 节的卷积增加有限的空间面距，校正仍需真实半墙条件期望。第 5 节要求进一步扩展试词的内部结构或其他位置方向。这里对物理连续极限、全三维平移、非线性局域词及质量下端均无结论。固定一张表时，未校正的配对、Gram 与 Ritz 数据为局域有限矩及其连续函数，故在充分大时间真空柱可保留任意固定严格余量。校正上端所用整张无限 x 墙与无限表的紧性没有经这一步转移到有限柱。

从项目根运行[有理复算](seed28-proof.py)，标准库，无输出文件。

    python3 -B math_tools/handoffs/2026-12-03/corner-team/seed28-proof.py

核验多项式恒等式、系数范数、半角界、带权压缩迹及截断乘子。数值对照只验代数，不替代原态反射与局域极限。
