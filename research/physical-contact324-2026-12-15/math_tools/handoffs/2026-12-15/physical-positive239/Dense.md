# 第 239 轮补充　整段不换号与多列条件信息

沿 [POS1–45](README.md) 同一合取及限序。\(m\) 表标签数，\(q\) 表缺口位置数，\(n\) 表时间片数。三者可任意大，均在固定 \(T\) 时先定。对普通原圆，第一节取不同稳定时长，可容许任意大的预定标签数。第二节把整段不变转换为一个二维表上的公共信息下端。没有给定正时距后无限加大标签数。

## 1　按半移奇方向的实际相位发号

在真实普通时间圆用 POS19 的片方向 \(n(x)\)。取二幂 \(m\ge2\)，横向周期可按它整分。令 \(\tau\) 为 \(1/m\) 周格平移，\(U\) 为对应正交作用，满足 \(n(\tau x)=U n(x)\)、\(U^m=I\)。写 \(P_-=(I-U^{m/2})/2\)，由 [EA35](../physical-arms204/README.md)
\[
      P_X\{\|P_- n(x)\|<1/2\}\le C e^{-cT}+o_*(1) .
 \tag{DEN1}
\]
这里 \(X\) 作真片变量，\(X(T)\) 才指热秩。此式也直接来自实际半移缝的非负积分和 QA29。没有对有符号热核点值作正性假设。

### 1.1　选哪一个余类

把 \(U\) 复化，保留奇数余类投影 \(P_l\)，按 \(U P_l=e^{2\pi i l/m}P_l\) 排列。对实单位 \(v\)，令
\[
 a_l(v)=\|P_l v\|^2,\qquad r_l(v)=\sum_{j\le l,\ j\text{ 奇}} a_j(v),
 \qquad A(v)=\sum_l a_l(v)=\|P_-v\|^2 .
\]
用一个均匀种子 \(\sigma\in[0,1]\)，区间长度 \(a_l/A\) 依次分配给 \(l\)。给每个 \(l\) 独立抽一个圆对称的复线性高斯形式 \(G_l\)，约定 \(E|G_l(z)|^2=\|z\|^2\)，再抽一个均匀角偏移。把 \(G_l(P_l v)\) 的相位从该偏移起均分 \(m\) 弧，读弧号乘 \(l^{-1}\bmod m\)，即为 \(L(v)\)。相位取零点、平手和 \(A=0\) 处作任意固定延拓。形式只需在可分空间上按 POS21 取可测版本。没有要求每一份复高斯都给出有界线性泛函。

对几乎每份冻结种子及真片几乎处处的 \(A>0\) 输入，都有
\[
                L(Uv)=L(v)+1\bmod m .
 \tag{DEN2}
\]
因为所选区间不变，入选坐标几乎处处非零，且奇数 \(l\) 对二幂模数可逆。包括 \(m=2\) 的实特征方向，用独立复系数仍成立。由平移不变性，真片标签与均匀号的 TV 至多 DEN1 的坏率。

### 1.2　平滑取号，只为估计整段稳定概率

选 \(0<\delta<1/8\)。把 \(s_l(v)=r_l(v)/\max(A(v),1/8)\) 作为区间右端，左端用前一个 \(s\)，首个左端取零。令 \(c_0(v)\) 在 \(A\le1/8\) 为零，在 \(A\ge1/4\) 为一，中间线性。对区间 \(l\) 的两端，取从 \(\sigma\) 到较近端的内距，区间外取零，除以 \(\delta/m\) 截在一，得 \(c_l\)。只在 \(A>1/8\) 可能有贡献，这时区间总长恰为一。

对 \(z=P_l v\ne0\) 取
\[
       \zeta_l=G_l(z)/\|z\| .
\]
在复平面上，用同一偏移分扇区，令 \(b_{li}\) 为第 \(i\) 个标签对应扇区到其补集的内距除以 \(\delta/m\)，截在一。它仅在该扇区内部为正。用
\[
  \psi_i(v)=c_0(v)\sum_l c_l(v)b_{li}(\zeta_l),\qquad
  F_i(w)=w\psi_i(w/\|w\|) .
 \tag{DEN3}
\]
零输入取零，\(c_l=0\) 时不用求 \(\zeta_l\)。每个输入至多有一项，且只能在真实标签支撑上。对 \(A\ge1/4\)，在区间端点附近损失概率至多 \(2\delta\)，标准复正态到 \(m\) 条扇区边界距离小于 \(\delta/m\) 的概率至多 \(C\delta\)，由并集与一维高斯有界密度即得。故
\[
 E_{\rm seed}\sum_i\|1_{\{L=i\}}v-F_i(v)\|^2
       \le1_{\{A<1/4\}}+C\delta\quad(\|v\|=1).
 \tag{DEN4}
\]

**均方导数。** 对任意两点 \(w,w'\)，
\[
       E_{\rm seed}\|\mathbf F(w)-\mathbf F(w')\|^2
                \le C(1+m^2/\delta)\|w-w'\|^2 .
 \tag{DEN5}
\]
在这两点张成的实平面上逐段微分即可。每个 \(l\) 只涉及至多两个复向量上的随机线性形式。在单位方向 \(v\) 的速度 \(\dot v\) 下，所有 \(s_l\) 的导数模至多 \(C\|\dot v\|\)。在每个区间的端点层，\(c_l\) 的导数至多 \(Cm\|\dot v\|/\delta\)，所有端点层的 \(\sigma\) 总概率至多 \(2\delta\)。故这一项的均方至多 \(Cm^2\|\dot v\|^2/\delta\)，\(c_0\) 项也受此界。

对扇区一项，令 \(v_l=P_l v/\|P_l v\|\)。速度可写为 \(i a v_l+z'\)，其中 \(a\) 为实数，\(z'\perp_\mathbb C v_l\)，且
\(a^2+\|z'\|^2\le\|P_l\dot v\|^2/\|P_l v\|^2\)。故给 \(\zeta_l\) 后
\[
 E(|\dot\zeta_l|^2\mid\zeta_l)
       \le (1+|\zeta_l|^2)\|P_l\dot v\|^2/\|P_l v\|^2 .
\]
扇区边界层的 \(1+|\zeta_l|^2\) 加权概率仍至多 \(C\delta\)，把每条边延为直线，分别积法向和切向即可。再用 \(\sigma\) 独立，区间 \(l\) 被选概率至多 \(8\|P_l v\|^2\)，**恰消掉小坐标的分母**。投影正交给
\[
       E\sum_i|\dot\psi_i|^2\le C m^2\|\dot v\|^2/\delta .
\]
正齐次乘子沿两点线段的径向项另加绝对常数，积分后用 Cauchy 得 DEN5。这里可以先沿有限平面线段去掉 \(P_l v=0\) 的点，若投影沿整段为零就略过该项。在孤立零点两侧，\(c_l\) 不大于区间长度乘 \(m/\delta\)，两段连续接上。每个非零子段按有限个线性投影和距离函数作局部绝对连续延拓，按积分均方界取端点极限。原点由正齐次性接上。

套 POS26–28 的同一真实热迹，在原格长 \(j/k\to h(T)>0\) 上得到（下式用 \(h=j/k\) 写有限格界）
\[
 E_{\rm seed}s
  \le C\left(P_X\{A<1/4\}+\delta+
           (1+m^2/\delta) h\bar a\right).
 \tag{DEN6}
\]
取 \(\delta=m\sqrt{hT}\)，超出允许范围时直接用概率一。令 \(\mathcal R\) 为 POS44 的所有跨片报告。则
\[
 E_{\rm seed}\left(s+\sup_{\mathcal R}
 d_{\mathcal R}\right)
     \le C\left(e^{-cT}+m\sqrt{hT}\right)+o_*(1).
 \tag{DEN7}
\]
这里 \(d_{\mathcal R}\) 为报告与原时刻标签的联合相对报告边缘乘均匀标签的 TV，上确界仍取可测共同上包。

为证最后一式，像 POS44 一样在稳定段内给另一张整片 \(Y\)，其时刻避开已定有限菜单。由 EA6，给 \(J=\nu\ne0\) 的 \(Y\) 边缘按任一 \(\tau^i\) 平移仍不变至任意小的加权 TV 误差。平移的是同一 \(x\) 墙标记的真实位置，不在移后新抽标记。具体地，设 \(\mu_\nu=P(J=\nu,Y\in\cdot)\)，\(J_i\) 用同一份标记在平移 \(i\) 后的墙上取值。按总变差范数有
\[
 \sum_{\nu\ne0}\big\|\mu_\nu-m^{-1}\sum_{i<m}(\tau^i)_*\mu_\nu\big\|_{\rm var}
    \le(2/m)\sum_{i<m}P(J\ne J_i)=o_*(1).
\]
每份 \(\mu_\nu\) 均由 \(P_Y\) 支配，DEN2 的共同零集足够。有限 \(m\) 个误差可事先同时压小。故由 DEN2，给非零标记的标签律与均匀的加权 TV 和至多真坏率加可忽略误差。用 POS43–44，零标记只收 \(1-p\)，最后从 \(Y\) 移回。这个版本只需半移缝、EA 开窗消失及真实时间正性，不另用 NCH 里的实热长曲率。

**时长选择。** 任意大的有限二幂 \(m=m(T)\) 都可先定，随后给 \(h=o(1/(m^2 T))\)。标签数因而可以远大于 \(X(T)\)，但不能让 \(h\) 固定不动。反过来，给 \(h\) 时可从 POS37、POS42 和 DEN7 选有利者。POS37 的做法对指数多号通常能保留长得多的真实时间。

## 2　同一批实片的条件双总相关

取普通圆上 \(n\ge2\) 个互异的固定物理时刻。每个时刻取 \(q\ge2\) 个不相交的横向正宽缺口，未读的原键按同一个位置编号上下合成一列 \(C_j\)，所有余片合记 \(Z\)。各时刻的口可有不同位置，条件是删去任一整列后每一张片上都漏一段正宽的完整横口，含跨口原键。若口相邻，可各自先内缩至互不接触的正宽子口。各列和余片按行预先分割原键，不随场选。\(P\) 为真实 \(n\) 张片联合，\(Q=\pi^{\otimes n}\) 为同一单片概率律的独立积。此处 \(\pi\) 指 \(p(x)d\pi_k(x)\)。\(P_{-j}\) 包含 \(Z\) 和除 \(C_j\) 外的所有列。给 \(Z\) 后各列内部可含任意相关。

### 2.1　所有列共同的次概率

用 POS44 的微移法，存在 \(P^\circ\le P\)，
\[
      \|P^\circ\|\ge p-o_*(1),\qquad
      P^\circ_{-j}\le(2r)^{n-1}Q_{-j}\quad(1\le j\le q).
 \tag{DEN8}
\]
这里只对充分大 \(T\) 写 \(2r\)。确实，每个非零标记的有限格概率 \(a_\nu=P(J=\nu)\ge1/(2r)\)，微移后用各整片条件边缘之积。每一片比 \(\pi\) 至多 \(1/a_\nu\)，留第一张片不估计，按 \(a_\nu\) 加回，得到密度上端 \((2r)^{n-1}\)。微移后先保留共同的非零标记次概率。对每一列的投影，给定投影后削去超过这个上端的正差，代价最多是该列的比较误差。即把当前次概率 \(M\) 乘上 \(\min(1,(2r)^{n-1}dQ_{-j}/dM_{-j})\) 的投影拉回。这里两密度对同一 Haar 底相除，分母为零处取保留系数一。依次削不会增加前面各项。移回原时只动未条件律，取原律与微移律的公共部分再按微移次概率的比例保留即可。整个表的 TV 移回误差可预先给定，故 \(q\) 次削量的和可忽略。标记缺失只扣一次。

有限原格使用逐键 Haar 密度，两个底都严格正。沿 \(P^\circ\) 的期望表示未归一积分，各信息密度仍取真概率。对概率律 \(R=P,Q\)，记
\[
 {\cal D}_R=\log\frac{\prod_j r(C_j\mid Z,C_{-j})}{r(C_1,\ldots,C_q\mid Z)},\qquad
 I=\log(dP/dQ),\quad I_0=\log(dP_Z/dQ_Z),\quad
 I_j=\log(dP_{-j}/dQ_{-j}).
\]
此处条件内 \(C_{-j}\) 仅指其余列。逐项相除有
\[
           {\cal D}_P={\cal D}_Q+(q-1)I+I_0-\sum_j I_j .
 \tag{DEN9}
\]
沿 \(P\) 对 \(I_0\) 用普通负尾。沿 \(P^\circ\)，由 DEN8 得 \(E_{P^\circ} e^{I_j}\le(2r)^{n-1}\)，故算术几何平均给
\[
 P^\circ\{\textstyle\sum_j I_j>q[(n-1)\log(2r)+a]\}\le e^{-a}.
 \tag{DEN10}
\]
\({\cal D}_Q\) 等于单片双总相关密度相加。各片边缘在 \(P,Q\) 上相同。按 [PA15](../physical-path213/README.md) 展开每片的 \(q-1\) 个条件信息密度，各自对相反指数的期望至多一，Hölder 给
\[
             E_P\exp(-{\cal D}_Q/[n(q-1)])\le1 .
 \tag{DEN11}
\]
这是在两个不同底之间转移负尾的地方，未把双总相关密度当作逐点非负。

### 2.2　稳定段内的线性系数

取相同一份确定表，\(v\) 为真片号到均匀的 TV，\(s\) 为整段改号概率，\(n\) 张片全在这段。考察事件，全部片同号且该号的真边缘概率至多 \(2/m\)。真律下概率至少 \(1-s-2v\)，独立底下至多 \((2/m)^{n-1}\)，故
\[
        P\{I<(n-1)\log(m/2)-a\}\le s+2v+e^{-a}.
 \tag{DEN12}
\]
合并得到对一切 \(a>0\)
\[
 \begin{split}
 B={}&(n-1)[(q-1)\log(m/2)-q\log(2r)]-[n(q-1)+2q]a,\\
 P({\cal D}_P<B)&\le1-p+s+2v+4e^{-a}+o_*(1).
 \end{split}                                                       \tag{DEN13}
\]
右边无 \(n,q\) 系数。若给 \(Z\) 后用 \(R\) 个公共号混合，给每号后各列独立，所得概率律 \(\widetilde P\) 与真实联合的重叠上端为
\[
 \int\min(dP,d\widetilde P)\le
  P({\cal D}_P<B)+(R e^{-B})^{1/q}.
 \tag{DEN14}
\]
这就是 [PA17](../physical-path213/README.md) 在固定 \(Z\) 上的 Hölder 界。若连 \(Z\) 的底也改了，可对底的 \(1/q,1-1/q\) 次幂作同一 Hölder。奇异分量先把各个底相加再取密度。故对任意固定重叠 \(\eta>0\)，在 POS34、POS39 或 DEN7 的小失率版本上，\(T\) 充分大，取 \(a=\log(16/\eta)\)，有
\[
      \log R\ge (n-1)(q-1)\big[\log m-C_{\eta,r}\big].
 \tag{DEN15}
\]
常数与两种数目和位置无关。各个 \(T\) 可给任意有限 \(n,q\)，任意窄的预定正宽。不对全部随原格细化一起增大的 \(n,q\) 声称同一裸格起点。

**系数检验。** 用 \(n\times q\) 个模 \(m\) 字母，限制每行和都相同，再在此集合上取均匀。任一去列后的表完全均匀，共同标签为行和。相对各行独立底有 \(I=(n-1)\log m\)，\({\cal D}_P=(q-1)(n-1)\log m\)。给前 \(q-1\) 列各自相对首行的所有差作公共号，其余一列的各行差由和约束确定。给号后各列独立，且只需 \(m^{(n-1)(q-1)}\) 个号。这个有限表不含原 Wilson 几何。

## 3　整圈等距加密，每个间隔另收一笔

现取 \(n\ge2\) 张绕满时间 \(4\) 的等距片。可取 \(n\) 为相容二幂，格点间隔另有一个格的取整变化也无碍。取有限整数 \(b\ge2\)，用同一份 \(n(x)\) 作为普通真片方向。令 \(\alpha(x)=\|P_-n(x)\|,\ {\cal G}=\{\alpha\ge1/2\}\)。对两点记
\[
 d(x,y)=\|n(x)-n(y)\|,\qquad
 C_b(x,y)=1_{\{y\in{\cal G}\}}\min(b,1/d(x,y)).
\]
零距离按 \(b\) 截断。由 DEN1 的二幂平移分离（对每个 \(b\) 事先选定所有需要的二进分母），任意中心都有
\[
 \pi\{y\in{\cal G}:d(x,y)<z\}\le6z,\quad z\ge1/b,\qquad
 \sup_x\int C_b(x,y)^\lambda\,d\pi(y)\le1+\frac{6\lambda}{1-\lambda}
      =:M_\lambda,\quad0<\lambda<1 .
 \tag{DEN16}
\]
第一式取不超过 \(1/(3z)\) 的最大二幂，\(z\ge1/6\) 直接用概率一。投影位置必须在实际相容格上可以平移。令
\(W(x,y)=\max(1,C_b(x,y))\)。同样的尾积分界适用于 \(W^\lambda\)，因只积分 1 以上。对 \(X_i\) 表各片，有
\[
 E_Q \prod_{i=1}^{n-1} W(X_{i-1},X_i)^\lambda
       \le M_\lambda^{n-1}.
 \tag{DEN17}
\]
从右端起逐一积分即可，未把共享端点的事件当成独立。要留更小的对数损失，也可直接对下述截断取 \(\lambda=1\) 得 \(M_1=1+6\log b\)。


**真圆平方距离。** 任意 \(1\le j<N\) 有
\[
 \begin{split}
 E_P\, d(X_0,X_{j/k})^2
 &\le 4\left(1-\operatorname{Tr}S^{N+j}/K_k\right)
 \le 4j\bar a/k .
 \end{split}                                                     \tag{DEN18}
\]
用真 \(n(x)\) 坐标乘子 \(M_l\)，
\(E\langle n(X_0),n(X_{j/k})\rangle=\sum_l\operatorname{Tr}(M_l S^j M_l S^{N-j})/K_k\)。
逐项把 \(S^{N-j}\) 换成 \(S^N\) 取下界，所得是
\(\sum_{l,a}\langle n_l V_a,S^j n_l V_a\rangle\)，并非 \(\sum_l\langle V_l,S^j V_l\rangle\)。但 \(v\mapsto v\otimes v/\|v\|\) 是正齐次、\(\sqrt2\)-Lipschitz。设两向量长度 \(r,s\) 及夹角余弦 \(u\)，则
\[
 2(r^2+s^2-2rsu)-(r^2+s^2-2rsu^2)=(r-s)^2+2rs(1-u)^2 .
\]
用 POS9 在 \(j\) 步上作比较即可。末式逐根用 \(1-z^j\le j(1-z)\)，无需短距的迹斜率外插。它在所有 \(j\) 同时成立，取大距离时可换用反向。

### 3.1　用距离高斯权消去对数损失

取 \(b\ge2\)，\(W_b(x,y)=1_{\{y\in\mathcal G\}}b\exp(-b^2d(x,y)^2)+1_{\{y\notin\mathcal G\}}\)。由 DEN16 对 \(z\ge1/b\) 积分，对更小球用 \(6/b\)，得
\[
 \sup_x E_\pi W_b(x,\cdot)
      \le 1+6+12\int_1^\infty u^2 e^{-u^2}\,du\le 13.
 \tag{DEN19}
\]
末积分不超过 \(\sqrt\pi/4<1/2\)。对 \(Q\) 逐步从末端消去，\(\prod_{i=1}^{n-1} W_b(X_{i-1},X_i)/13\)（每个因子均除 13）期望至多一。沿 \(P\) 取对数，DEN18 给
\[
 E_P\sum_{i=1}^{n-1}\Bigl(b^2d(X_{i-1},X_i)^2
            +1_{\{X_i\notin\mathcal G\}}\log b\Bigr)
     \le 16 b^2\bar a+(n-1)\epsilon_T\log b,\qquad
 \epsilon_T=\pi(\mathcal G^c).
 \tag{DEN20}
\]
该步只需相邻时间差总和不大于 4。以 \(\chi\in(0,1)\) 作一次 Markov，另由 \(E_P[e^{-I}\prod_i(W_b/13)]\le1\) 作负尾，得例外质量 \(\le\chi+e^{-a}\) 之外
\[
   I\ge L_b=(n-1)\log(b/13)
           -[16b^2\bar a+(n-1)\epsilon_T\log b]/\chi-a .
 \tag{DEN21}
\]
因此 DEN13 可换为
\[
 \begin{split}
 B_b &=(q-1)L_b-q(n-1)\log(2r)
                -[n(q-1)+q+1]a,\\
 P(\mathcal D_P<B_b)&\le 1-p+\chi+4e^{-a}+o_*(1).
 \end{split}                                                      \tag{DEN22}
\]
沿用实际固定重叠 \(\eta\)，取 \(\chi=\eta/8,\ a=\log(16/\eta)\)，代 DEN14。取 \(b\asymp\sqrt{n/T}\)（\(n\ge4T\)），有
\[
 \boxed{\qquad
   \frac{\log R}{(q-1)(n-1)}
    \ \ge\ \tfrac12(1-C_\eta e^{-cT})\log(n/T)-C_{\eta,r}.
 \qquad}                                                        \tag{DEN23}
\]
各 \(n\) 事前选 \(b\) 及所有平移精度，可在传限时吸收 \(o_*(1)\log b\)。常数与 \(n,q\) 无关。就此可先固定充分大的 \(T\)，再按任意多的有限等距真片检验，\(n\log n\) 的开销不能被逐片固定上端吸收。这一加强不要求一只号码绕满整圆都不改变。

### 3.2　另有对 \(T\) 线性的大项

由 POS20 的谱协方差算子范数，独立片满足
\[
       \sup_x\pi\{d(x,Y)\le1\}\le4/K_k ,
       \qquad \langle n(x),n(y)\rangle=1-d(x,y)^2/2 .
 \tag{DEN24}
\]
把 DEN19 的权改为 \(K_k\)（在 \(d\le1\) 上）和一（在其余处），分母取五。用 \(1_{\{d>1\}}\le d^2\)，可改取
\[
       L_*=(n-1)\log(K_k/5)-16\bar a\log K_k/\chi-a .
 \tag{DEN25}
\]
代 DEN22 得另一条，若 \(n\ge4T\)
\[
 \frac{\log R}{(q-1)(n-1)}
       \ge \big(1-C_\eta T/n\big)\log K-C_{\eta,r}.
 \tag{DEN26}
\]
到这一步，两条下界只能取大。下一节把这两份收益合并。若 \(n\) 不大但全部片落在很短弧内，DEN15 用实际有效热秩更强。

## 4　相乘的真圆检验，同时收热权和加密项

结论先写在前。取 \(B\) 为 POS35 保留根，\(\epsilon\) 为丢弃的真热概率，定义
\[
 \Gamma=\left(\sum_{i\in B} w_i^2\right)^{-1},\qquad
 \epsilon\le1/2.
\]
取 \(n\ge 4T\)。在 DEN15 同一限序，\(T\) 充分大时有
\[
 \boxed{\displaystyle
 \frac{\log R}{(q-1)(n-1)}\ \ge\
   \left[1-C_\eta\left(\frac Tn+\epsilon\right)\right]\log\Gamma
       +\frac12\log(n/T)-C_{\eta,r}.
 }                                                              \tag{DEN27}
\]
式中 \(\Gamma,\epsilon\) 可用原格值加传限误差，或先给有利的共同上下界。全谱直接得到 \(\Gamma=X_k\)。选 POS38 的 \(h>0\) 和 \(A=(8/h)\log T\)，有
\[
     \epsilon\le T^{-2}+o_*(1),\qquad
     \log\Gamma\ge\log Y_h-(8/h)\log T .                          \tag{DEN28}
\]
在 [NCH9–10](../physical-charge239/README.md) 的实热长条件下 \(\log Y_h\ge\log X+c_3 T\)。对 \(n\ge T^2\)，每个自由矩形的费用下端达到
\(\log Y_h+\tfrac12\log(n/T)-O_{\eta,r,h}(\log T)\)。这里“自由矩形”表示以首行首列为基准的 \((n-1)(q-1)\) 个数组位置，只计总和。没有宣称各个格子独立。

### 4.1　整圆首次进入小半移差的概率

记半移算子为 \(U\)，此处 \(U^2=I\)。令 \(j=k\)，\(h_s(x)=\sqrt{S^s(x,x)}\)（下标 \(s\) 计格步）。对 \(0<\delta<1/2\)，在普通真实圆上有
\[
 P\!\left\{\min_{0\le i\le j}\alpha(X_i)<\delta\right\}
 \le \frac{\operatorname{Tr}(S^N U)}{K_k}
       +2\delta\frac{\operatorname{Tr} S^{N-2j}}{K_k}.            \tag{DEN29}
\]
为缩短式子，这一节 \(X_i\) 下标表示第 \(i\) 个原格步，末尾再换回选定片表。设 \(F_i(x,dy)\) 为从 \(x\) 至 \(y\) 走 \(i\) 步且第 \(i\) 步首次命中 \(\{\alpha<\delta\}\) 的正路径核，含两端乘子。\(i=0\) 时为乘子乘点质量。逐路径有
\[
       \sum_{i=0}^j F_i S^{j-i}\le S^j .                         \tag{DEN30}
\]
命中于 \(y\) 时，用 \(S^{N/2}(y,\cdot)\) 与 \(S^{N/2-i}(x,\cdot)\) 分解回程，
\[
 |S^{N-i}(y,x)-S^{N-i}(y,U x)|
      \le 2\delta h_N(y)h_{N-2i}(x).
\]
带半移项按 DEN30 至多收整个带缝迹，因 \(S^{N-i}=S^{j-i}S^{N-j}\)。又 \(h_N\le S^{j-i}h_{N-2j}\)，因为先对核列取三角不等式得 \(h_N\le S^{j-i}h_{N-2(j-i)}\)，再用 \(0\le S\le I\) 的对角谱展开。对 \(x\) 同理 \(h_{N-2i}\le h_{N-2j}\)。因而误差和除去 \(2\delta\) 至多
\[
 \langle h_{N-2j},S^j h_{N-2j}\rangle
       \le \|h_{N-2j}\|^2=\operatorname{Tr}S^{N-2j}.
\]
以上积分底一律是 \(\pi_k\) 的原 Haar 底。由 POS3、QA28–29，取 \(\delta=e^{-C_0T}\) 且 \(C_0\) 充分大，分四段即给
\[
 \begin{split}
 P\{\text{整圈有一原格步 }\alpha<\delta\}
        &\le C e^{-cT}+o_*(1),\\
 E_\pi[-\log\max(\alpha,\delta)]
        &\le \log 2+C_0 T\,\pi(\mathcal G^c)=O(1).
 \end{split}                                                      \tag{DEN31}
\]
第一式没有时间片数因子。它不要求在形成连续极限后还存在连续路径。

### 4.2　两种球的相对体积

在任意能整分横格周的二幂 \(M\) 上令 \(R_0\) 表 \(1/M\) 周平移的正交作用，故 \(R_0^{M/2}=U\)。对单位向量 \(v=n(y)\)，中心 \(n(x)\)，写
\[
       A_z=\{i\in\mathbb Z/M:\|R_0^i v-n(x)\|\le z\}.
\]
对每个 \(z>0\) 有
\[
        \alpha(y)|A_z|\le1+10z|A_{1/2}|\qquad(0<z\le1/2).
 \tag{DEN32}
\]
若 \(|A_z|\le1\) 或 \(10z\ge\alpha(y)\) 已成立。其余情形取两个不同命中位置之差 \(l\)。沿步长 \(l\) 行走，\(D_i=\|R_0^iv-v\|\) 每步变动至多 \(2z\)。由二幂群，这条路从零走到 \(M/2\)，在那里 \(D=2\alpha\)。从零开始，每次取首次超过上一记录 \(2z\) 的位置。每次记录增量在 \((2z,4z]\) 内，故至少可取到第
\(\lfloor(\alpha/2-z)/(4z)\rfloor\) 个记录，所取记录值均不超过 \(\alpha/2-z\)。把 \(A_z\) 分别平移这些记录位置，得到 \(A_{1/2}\) 内互不相交的集合。相交会使两记录的距离之差至多 \(2z\)。含起点的份数至少 \(\alpha/(10z)\)，证毕。

对 \(v\) 的真片律按轨道平均，记 \(P_x=\pi\{y:d(x,y)\le1/2\}\)。上式给
\[
 E_\pi[\alpha(y)1_{\{d\le z,\ d\le1/2\}}]\le M^{-1}+10zP_x
           \qquad(z>0),
 \tag{DEN33}
\]
大于 \(1/2\) 时用截断点的界。对全部距离另有
\(E_\pi[\alpha(y)1_{\{d\le z\}}]\le M^{-1}+10z\)。以 \(2b^2 z e^{-b^2z^2}dz\) 积分，得
\[
   E_\pi[b\alpha(y)e^{-b^2d^2}1_{\{d\le1/2\}}]
          \le b/M+5\sqrt\pi\, P_x .                              \tag{DEN34}
\]
去掉距离限制时，把 \(P_x\) 换成一即可。这个相对估计不要求热权在低空间动量上集中。

### 4.3　热权校准与换底

令 \(P_B\) 为保留方向上的正交投影，定义
\[
 \begin{split}
   t(x)&=\|P_B n(x)\|^2,\qquad
   c(x)=E_\pi\langle P_B n(x),P_B n(Y)\rangle^2,\\
   H(x)&=\frac{\Gamma}{\max(1,\Gamma c(x))}.
 \end{split}
\]
由 POS19–20 有
\[
 E_\pi(1-t)=\epsilon,\quad E_\pi c=\Gamma^{-1},\quad
 E_\pi\log(\Gamma/H)\le1,\qquad 1\le H\le\Gamma .
 \tag{DEN35}
\]
对 \(t(x)\ge3/4,\ d(x,y)\le1/2\)，内积至少为 \(t(x)-\sqrt{t(x)}\,d\ge1/4\)，故 \(P_x\le16c(x)\)。保留方向不用逐根平移不变，DEN32–34 在整个 \(n\) 上作。取 \(M\ge b\Gamma\) 的足够大相容二幂，可在传限前指定。确实对每个固定 \(T\)，POS3 的上端与 \(\epsilon\le1/2\) 使 \(\Gamma\) 有限且可取共同上端。由谱尾
\(\sum_{E_i>D} w_i\le e^{-3D}\operatorname{Tr}S^k/K_k\) 取 \(D=O(T)\)，再按 \(E_i\le D\) 上的项数 \(\le e^D\operatorname{Tr}S^k\) 用 Cauchy，便有 \(\log\Gamma\le C T\)。

用逐对权
\[
    W(x,y)=(1+b\alpha(y)e^{-b^2d^2})
      \big[1+(H(x)-1)1_{\{t(x)\ge3/4,\ d\le1/2\}}\big] .
\]
由 DEN34–35，
\[
    \sup_x E_\pi W(x,Y)
        \le 1+1+5\sqrt\pi +1+16(1+5\sqrt\pi) < 200 .              \tag{DEN36}
\]
注意 \(H(x)c(x)\le1\)。取 \(W/200\) 沿链换底。整圈不触 DEN31 坏事时，
\[
 \log W\ge\log(b\Gamma)-b^2d^2+\log\max(\alpha(y),\delta)
     -\log(\Gamma/H(x))
     -\big[1_{\{t(x)<3/4\}}+4d^2\big]\log\Gamma .
 \tag{DEN37}
\]
用一次 Markov 控制全部非负支出，按 \(P\) 各片均取 \(\pi\) 的事实，可在 DEN22 代入
\[
 \begin{split}
 L_{\rm all}={}&(n-1)\log(b\Gamma/200)-a\\
 &-\chi^{-1}\big[(n-1)(C+4\epsilon\log\Gamma)
                   +16\bar a(b^2+4\log\Gamma)\big].
 \end{split}                                                     \tag{DEN38}
\]
例外质量仅另加 DEN31 第一行。按 DEN23 选 \(a,\chi,b\)，在固定重叠 \(\eta\) 下得 DEN27。控制的是条件双总相关的高概率下端。未把 \(Q\) 行积、真实给定余片的概率和人为混合的条件底相混。

### 4.4　不削去任何方向的局部分位点

对每个固定 \(h>0\) 还可在 DEN28 省掉 \(O_h(\log T)\) 的阈值费。令 \(s=h/4\)，
\[
 \Gamma_s=\left(\sum_i w_i^{1+s}\right)^{-1/s}=Y_{h,k},\qquad
 c_s(x)=\sum_i w_i^s|n_i(x)|^2,\qquad
 B_x=\{i:w_i^s\le4 c_s(x)\}.
 \tag{DEN39}
\]
取普通谱基，\(E_\pi c_s=\Gamma_s^{-s}\)。对每个中心都有
\(\|P_{B_x}n(x)\|^2\ge3/4\)。固定中心后独立积另一端，完全照 DEN35 的内积估计，有
\[
 P_x\le16\sum_{i\in B_x}w_i|n_i(x)|^2
             \le16(4c_s(x))^{1/s}.
\]
选 \(H_s(x)=\min(\Gamma_s,16/P_x)\)，空球时取 \(\Gamma_s\)。就有
\[
 H_s P_x\le16,\qquad E_\pi\log(\Gamma_s/H_s)
       \le s^{-1}E_\pi\log(1+4\Gamma_s^s c_s)
       \le s^{-1}\log5 .                                        \tag{DEN40}
\]
这是对固定中心作小球上端时才按它来选 \(B_x\)。核和实际距离一直用全部方向。DEN36 用 \(H_s\) 且去掉 \(t(x)\) 的门槛，仍有上端 200。DEN37–38 换成 \(\Gamma_s\)，去掉 \(4\epsilon\log\Gamma\) 并将常数加上 \(s^{-1}\log 5\)，得
\[
 \boxed{\displaystyle
 \frac{\log R}{(q-1)(n-1)}
    \ \ge\ (1-C_\eta T/n)\log Y_h
               +\tfrac12\log(n/T)-C_{\eta,r,h}.
 }                                                               \tag{DEN41}
\]
\(\log Y_{h,k}\le C_h T\) 可用 \(Z_{4+h,k}\ge1\) 直接看出，平移分母可在固定 \(T,h\) 先定。实数热长按普通谱幂定义。没有把 \(h\downarrow0\) 后的常数当成一致上端。

**不同间距。** 更一般地，从 \(n\) 个时刻中预定一棵有根生成树，各条边从父到子，记圆上短距为 \(\Delta_e>0\)。令 \(b_e=\max(1,(T\Delta_e)^{-1/2})\)。只在 \(1-C_\eta T\Delta_e>0\) 的边使用 DEN36 的第二个括号。其余边只用第一个括号。沿 \(Q\) 由叶向根逐次积分。由 DEN18 和 \(d^2\le4\) 得 \(E_P b_e^2d_e^2=O(1)\)。所有边的非负支出只作同一次 Markov。DEN31 用同一个整圈事件，DEN8 用同一次削量。故
\[
 \frac{\log R}{q-1}\ge
  \sum_e\left\{(1-C_\eta T\Delta_e)_+\log Y_h
       +\tfrac12\log_+\frac{1}{T\Delta_e}-C_{\eta,r,h}\right\}.
 \tag{DEN42}
\]
对不含热权项的边，距离高斯因子的近球上端照常按 DEN34 计。全式每个时刻均来自同一张普通圆，先定这棵有限树，才取原限。
