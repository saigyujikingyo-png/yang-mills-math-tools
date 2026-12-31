# 首轮保留的号和真实全零动量方向

承接 [主稿 §1](README.md)。这个证明只用同史的真热谱、正整步和已有分组，没有使用条件热浴的谱。目的有二。第一是使 WS2 的费用只到常数倍 \(1/X\)。第二是说明 WS9 中保留下来的**同一批编号**在原 Gauss 空间中能有怎样的局部插入。

## 1　首轮允许一颗大于 \(1/X\) 的星

记 \(T=16,\ s=2a\)，\(W_t\) 为真实转移，\(W_0=I\)，\(Z= {\rm Tr}\,W_T=X+O(1)\)，原指数为 \(\lambda\)。取
\[
 P={\bf1}_{\{\lambda\ge-1\}}E_{\rm tr},\quad
 P_R={\bf1}_{\{\lambda\ge-R\}}\quad(R\ge1),\qquad
 N_R={\rm rank}(P_R-P).
\]
投影在完整 Gauss 空间取，延零到正交补，\(P_R\) **保留全部动量**。由 [CP2](../physical-compression129/README.md)、[CU33–36](../physical-cuts130/README.md)，对固定正紧时长有
\[
 \begin{split}
 &{\rm rank}\,P=X+O(1),\quad \sum_P\lambda^2+
      \left|\sum_P\lambda\right|+\|W_t-P\|_{\rm HS}^2+
      \|W_t\|_{\rm op}\le C,\\
 &N_R\le C\exp[C(1+R)^{3/4}]
             \qquad(1\le R=O((1+\log X)^{4/3})).
 \end{split}                                                       \tag{WT1}
\]
后一式取 \(t=c_0(1+R)^{-1/4}\) 用 CU36 的 \({\rm Tr}(1-P)W_t\) 乘 \(e^{tR}\)。\(R\) 固定时直接用 \(N_R=O_R(1)\)。所有真实沿带插入均取同一四体积减法。

在 \(\widehat W_t=E_{\rm tr}W_t\) 上先做 [W13、W16–18、W9](../physical-wide119/README.md) 的第一轮，\(R\) 在那里的余投影记号取 \(P\)。这里 \(T\) 长不同只需把一圈换成单位时间，按 WT1 保持同一 \(P\)。固定能阈值若随重标改变，差的秩 \(O(1)\) 并入 W4 证明的删根项即可。也可按 [L17–24](../physical-long120/README.md) 固定几何取同一首轮。W13 的 \(D_0=\sqrt{\log X}\) 只用真整步正性，给 \(\mathcal T(P)=o(X)\)。

具体取单片乘法分割 \(M_i\) 使 \(J_i=P M_iP\) 迹一，\(\sum_i\|J_i\|_{\rm HS}^2\ge {\rm rank}\,P-o(X)\)。令 \(V=\widehat W_s\)，
\[
 y_i(x,y)=\frac{(V M_i V)(x,y)}{(V^2)(x,y)},\qquad
 G_i=V\circ y_i .
\]
圆圈是核逐点相乘。这里用长 \(2s\) 的桥算一个两端函数，实际报告两片距离仍为 \(s\)。各 \(y_i\) 合为概率，W18 给 \(\sum_i\|G_i-J_i\|_{\rm HS}^2+\mathcal E_{\rm W4}(y)\le C\)。后一个能量是 W4 的两条邻弧差平方乘半个热迹。用 W9 按各 \(J_i\) 的谱选 \(q_i\in\{4/5,9/10\}\)，若 \(y_i>q_i\) 则报 \(i\)，其余报星，称这次读数为 \(A^0\)。W9 已给包括星号的邻弧费用 \(O(1)\)。而
\[
 \int V(x,y)^2{\bf1}_{\{A^0=*\}}\,dxdy
 \le 10\left(\|V\|_{\rm HS}^2-\sum_i\|G_i\|_{\rm HS}^2\right)=o(X).
\]
因未接收时 \(\sum_i y_i^2\le9/10\)，最后只用了 WT1 和 \(O(\sqrt X)\) 的平方差费用。用平均后的核使得读法在两端各自的规变和平移下不变。

回到原核。对所有字母含星号，写 \(H_i=W_s\circ{\bf1}_{\{A^0=i\}}\)，\(\widehat H_i=V\circ{\bf1}_{\{A^0=i\}}\)。有
\(\sum\|H_i-\widehat H_i\|_{\rm HS}^2=\|W_s-V\|_{\rm HS}^2=O(1)\)。
在平均核用 W4 得 \(\sum_i\|\widehat H_i(1-P)\|_{\rm HS}^2=O(1)\)，换回后在原核用 W4 的反向再用 W6，得任意两平移的总错率 \(O(1/X)\)。用 \(\|W_s-W_{T-s}\|_{\rm HS}^2\le C\) 比较点态平方权和真圆权，星号质量为 \(o(1)\)。

记 \(B_i={\bf1}_{(1/2,\infty)}(H_i)\)，\(r_i={\rm rank}\,B_i\)，\(q_i^0=\Pr(A^0=i)\)。由 W10–11 的投影和交叉项，
\[
 \sum_i\big[\|H_i-B_i\|_{\rm HS}^2+
      (\sqrt{Zq_i^0}-\sqrt{r_i})^2+{\rm Tr}(1-P)B_i\big]
       +\sum_{i\ne j}{\rm Tr}(B_iB_j)\le C .                      \tag{WT2}
\]
对于非星号 \(\|H_i\|_{\rm HS}\le \frac54(1+\|G_i-J_i\|_{\rm HS})+\|H_i-\widehat H_i\|_{\rm HS}\)。因 \(5/4<\sqrt2\)，所有 \(r_i\ge2\) 的非星号总秩为 \(O(1)\)。秩零的总质量 \(O(1/X)\)。再删掉秩一中 \(|\sqrt{Zq_i^0}-1|>X^{-1/4}\) 的号，至多 \(O(\sqrt X)\) 个。并入星号后留下 \(X-o(X)\) 个非星号，每个概率一致为 \((1+o(1))/X\)。

对留下的各 \(B_i=b_i\otimes b_i\)，可取实 \(b_i\ge0\)，因为对逐点非负的对称核，取绝对值不降最大 Rayleigh 商，且大于 \(1/2\) 的根只有一个。设 \(D\) 为 \(b_i\) 列。由 WT2，
\(\|D^*D-I\|_{\rm HS}^2+\|(1-P)D\|_{\rm HS}^2\le C\)。如有必要再删 \(O(1)\) 列使列数不超 \({\rm rank}\,P\)。确实 \(\|D^*PD-I\|_{\rm HS}\le C\)，零奇异值数有界。在 \(P\) 内对 \(PD\) 极分解并补零奇异值，得正交单位列 \(v_i\)。用 \(|1-s|\le|1-s^2|\) 于奇异值 \(s\ge0\)，有
\[
 \boxed{\quad
 \sum_i\big[\|v_i-b_i\|_2^2+\|H_i-v_i\otimes v_i\|_{\rm HS}^2
                  +\|\lambda v_i\|_2^2\big]\le C .
 \quad}                                                          \tag{WT3}
\]
最后一项直接用 WT1。所有后续删号都保留这套列。与 [CU34](../physical-cuts130/README.md) 的区别在于这里允许丢失 \(o(X)\) 个编号，获得常数级平方和。

### 1.1　回到主稿同一份 \(U\)

令 \(A^1\) 是以上合并后的号。把中心 0、8 的两个读数连同两个 \(U\) 分别装入分离整带。在 [CP7](../physical-compression129/README.md) 的按 \(U\) 条件积下，两份 \(A^1\) 仍以 \(1-O(H/X)\) 的概率相等，\(H=C(1+\log X)^C\)。故有确定性映射 \(\phi\) 使 \(\Pr(A^1\ne\phi(U))\le C H/X\)。非星号的概率和 \(U\) 的先验都一致为 \((1+o(1))/X\)。所以 \(\phi\) 的非星目标中原像个数不为一的至多 \(O(H)\) 个，比较两分布的一范即可。删掉它们，把其余编号改写为唯一原像。由互斥性，
\[
 \sum_{i\ {\rm 保留}}
       \Pr\big(\{A^1=i\}\mathbin\triangle\{U=i\}\big)\le C H/X .
                                                                    \tag{WT4}
\]
这里 \(A^1\) 已按唯一原像重编号。再删掉上式中单项大于 \(X^{-3/2}\) 的号，至多 \(CH\sqrt X=o(X)\) 个。最终非星表记为 \(\mathcal G\)，读数记作 \(A_t\)，给其余 \(U\) 字母补零。把号并为星不会提高任意两次读数的错率。于是 [WS1](README.md) 成立。最后这次删除只为下节的逐号行律精度，WS1 本身无需它。

## 2　逐列任择带核，正性控制漏入其它真热方向的总量

取任意固定 \(b_0<T/4\)。各 \(i\in\mathcal G\) 独立选 \(0\le b_i'\le b_0\) 的实际格步时长和一个实带核 \(K_i\)，只要求对每个函数 \(u\) 都有
\[
          |K_i u|\le W_{b_i'}|u| .
\]
例如读该带全部边的 \(|F_i|\le1\) 的插入 \(G_{F_i}\) 可用。零宽是直接乘法，单片即使没有规变平均也可先在全原片上作乘法。用 \(z_i=K_i v_i\)，\(Z_c\) 为这些列。则
\[
 \boxed{\qquad
   \|Z_c\|_{\rm op}\le C,\qquad
   \sum_{i\in\mathcal G}\|(P_R-v_i\otimes v_i)z_i\|^2
                    \le C(1+N_R).
 \qquad}                                                         \tag{WT5}
\]
证明如下。\(w_i=W_{b_i'}|v_i|\) 逐点支配 \(|z_i|\)。由 WT3，\(\||v_i|-v_i\|\le2\|v_i-b_i\|\) 和
\(\|(W_{b_i'}-I)v_i\|\le C\|\lambda v_i\|\) 给 \(\sum_i\|w_i-v_i\|^2\le C\)。各 \(w_i\) 合成的列算子范数有上界，对任意系数逐点取模就给出 \(Z_c\) 的上端。特别
\[
 \sum_i\|(P_R-W_s)z_i\|^2
      \le\|P_R-W_s\|_{\rm HS}^2\|Z_c\|_{\rm op}^2\le C(1+N_R).
\]
另一项用**剩余的真非负核**，有
\[
 \begin{split}
 \sum_i\|(W_s-H_i)z_i\|^2
  &\le\sum_i\|(W_s-H_i) w_i\|^2\\
  &\le C\sum_i\left(\|w_i-v_i\|^2+
              \|(W_s-I)v_i\|^2+\|(H_i-v_i\otimes v_i)v_i\|^2\right)
       \le C .
 \end{split}                                                       \tag{WT6}
\]
第一步由 \(W_s-H_i\ge0\) **逐点**，第二步用其范数至多 \(\|W_s\|_{\rm op}\)。最后 \(H_i-v_i\otimes v_i\) 直接用 WT3。整个证明可令每列的时长、核及其符号都不同，故 WT5 各列的上确界可在和内。WT6 若直接把 \(H_i\) 换成秩一投影将失去逐点符号。

### 2.1　对角标量就是原号条件律，误差按列平方和计

对一条任意位置、宽至多 \(b_0\) 的时间带读 \(|F|\le1\)。\(G_F\) 用这条带从左端到右端的原插入核。令 \(\nu_i(F)=E_\rho(F\mid U=i)\)，\(U\) 始终在原中心 0。则
\[
 \boxed{\qquad
 \sum_{i\in\mathcal G}\sup_{F,\ b,\ \text{位置}}
     \|P_R G_F v_i-\nu_i(F)v_i\|^2\le C(1+N_R).
 \qquad}                                                         \tag{WT7}
\]
上确界在有限格完成。证明只需给对角系数 \(\alpha_i(F)=\langle v_i,G_F v_i\rangle\) 与 \(\nu_i(F)\) 的平方差之和一个常数上端。

先在 \(c,c+T/2\) 读两份 \(A\)，两号带间各有长 \(\ell=T/2-s\) 的空段。只考虑 \(F\) 在第一段中，核按右先左后相乘，前后分别留 \(d_2,d_1\ge0\)，\(d_1+b+d_2=\ell\)。有限个预定 \(c\) 就能覆盖所有位置，因为 \(b_0<\ell\)。按时间次序可写
\[
 Z E_\rho[{\bf1}_{A_c=i}{\bf1}_{A_{c+T/2}=i}F]
       ={\rm Tr}(H_i W_{d_1}G_F W_{d_2} H_i W_\ell) .              \tag{WT8}
\]
读数靠端时 \(W_0=I\)，端点 Haar 只积分一次。把两个 \(H_i\) 依次换成 \(v_i\otimes v_i\)，每次用两个 Hilbert–Schmidt 因子和其余核的算子范数。误差至多 \(C\|H_i-v_i\otimes v_i\|_{\rm HS}\)。再在 \(v_i\) 上去掉空弧，误差至多 \(C\|\lambda v_i\|\)。于是到 \(\alpha_i(F)\) 的误差平方和至多常数，位置和时长可逐列选。

去掉第二个号的误差按各列绝对值求和至多 \(Z\Pr(A_c\ne A_{c+T/2})\le C\)。第一个号移回 0 同样。因 \(c\) 只有固定有限种，可先各自求和。换回 \(U\) 用 WT4 后的单项上端，每列付 \(Z X^{-3/2}=O(X^{-1/2})\)。最后 \(\sum_{\mathcal G}(Zp_i-1)^2=O(1)\)，这是 WT2 与同一单项上端的结果。由 \(|F|\le1\)，左边遂换为 \(\nu_i(F)\)，总平方费用仍为常数。合 WT5 得 WT7。不需要把只含一个 \(H_i\) 的迹用 \(\|W_d\|_{\rm HS}=O(\sqrt X)\) 估计。

## 3　与整圆带试验的同一份系数

记 \(\mathcal D(x)=\sum_{i\in\mathcal G}x_i(v_i\otimes v_i)\)，则 \(\|\mathcal D(x)\|_{\rm HS}=\|x\|_2\)。在 [WS9](README.md) 保留的系数空间上，再与 \(\mathbb R^{\mathcal G}\) 取交，只损失 \(o(X)\) 维。设 \(x\) 为其中单位向量，\(Y\) 的时间宽 \(8a\le b_0\)，任意位置的盒读数 \(|F|\le1\)，则
\[
 \frac1{\sqrt X}|{\rm Tr}(\mathcal D(x)G_F)|
       \le\sqrt\eta+O(\delta)+o(1),\qquad
 \frac1{\sqrt X}\left\|P_R G_F\mathcal D(x)-
       \sum_i x_i\nu_i(F)(v_i\otimes v_i)\right\|_1
       \le C\sqrt{\frac{1+N_R}{X}} .                              \tag{WT9}
\]
第一式由 WT7 固定 \(R=1\) 的对角差和 \(\langle Jx,F\rangle=\sum_i x_i\sqrt{p_i}\nu_i(F)\)。统一换 \(p_i\) 只花 \(o(1)\)，而 \(Jx\) 在全部平移盒上的投影范数至多 \(\sqrt\eta+2\delta/32\)，见 WS11 后。第二式将每个秩一项的迹范数直接求和再用 Cauchy。这里 \(\|\cdot\|_1\) 为迹范数。对同一 \(F\)，WS7 的近乎局部正交有了真实热插入的对应读法。第一式是按 \(\sqrt X\) 归一的有符号迹，对稀疏 \(x\) 可能很弱，不能由它推任意两列的行律接近。

若要求系数只用 \(\|\lambda v_i\|=o(1)\) 的列，可按 WT3 再删 \(o(X)\) 列。还可将全部 \(v_i\) 的窄窗投影误差平方和上控为 \(C/\omega^2\)，前提是窗为 \(|\lambda|\le\omega\)。这和已经在真窗内的向量不同，下一节单独处理后者。尤其当首指数趋向正数时，原指数近零并不等于真空归零后的激发能趋零。

## 4　名单失手时的真窄窗子空间

这里沿用 [CU9–13、CU41–47](../physical-cuts130/README.md)，另用三位平坦中心。令 \(\Pi\) 为其平均。固定 \(\zeta>0\)，\(\mathcal Y\) 为各边至多 \(X^{-1/2-\zeta}\) 的小盒，保留其全部原边。在首层 \(Y\) 内放 CU9 的根盒，取那里的 \(k=0\)。估计器的目标行在 \(\mathcal Y\) 上，根盒只是读数来源。给 \(U=i\) 的 \(\mathcal Y\) 律仍记 \(\nu_i\)。以下任意固定的 \(p>0\)，若 \(1-s_{r-1}(Y)\ge p\)，\(r\ge2\) 可变，则有互不相交的 \(r\) 元号组 \(D\subseteq\mathcal G\)，合计至少 \(c_p X\) 个号，满足
\[
 \begin{split}
 &\max_{i,j\in D} {\rm TV}(\nu_i,\nu_j)\le C_p H/X,\qquad
 \max_{i\in D}\{\|\lambda v_i\|^2+\|v_i-b_i\|^2\}\le C_p/X,\\
 &\max_{i\in D}\sup_{|F(\mathcal Y)|\le1}
       \|P_R G_F v_i-\nu_i(F)v_i\|^2\le C_p(1+N_R)/X .
 \end{split}                                                       \tag{WT10}
\]
确实先由 WT3、WT7 删去总质量至多 \(p/8+o(1)\) 的异常号。按 CU12，以误差门槛 \(C_pH/X\) 估计行律，失败概率取小于 \(p/8\)。在估计器可选的有限行表中任取中心，反复抽出同一门槛球内的 \(r\) 个未用好号。若抽出的号总质量小于 \(p/2\)，按估计器所指向的球报告其余至多 \(r-1\) 号，漏率小于 \(p\)，矛盾。放大直径常数即得第一式。原号的所需窄宽可依固定几何先行选取，CU1 的换号也允许将已定宽带与更窄带作 \(O(H/X)\) 的互译。

取组内任一 \(\nu_i\) 作 \(\sigma_D\)，\(V_D\) 为 \(v_i\) 的等距列。先只投到中心中性。令 \(\mathcal W_D\) 为 \(\Pi V_D\) 中奇异值至少 \(1/4\) 的左像。因 \(b_i\ge0\) 而每个中心变换保正，\(\|\Pi v_i\|^2\ge1/8-O_p(X^{-1/2})\)，保留奇异值的平方和至少 \((1/16-o(1))r\)，个数至少 \((1/15-o(1))r\)。不同组投后未必正交。由于 \(\sum_D{\bf1}_{\mathcal W_D}\preceq16\sum_D\Pi V_D V_D^*\Pi\preceq16 I\)，联合张成维数至少 \(c'_p X\)。取子空间后仍可用相同的投影和上端。

在 \(\mathcal Y\) 之外选每个平坦中心截口，故在 Gauss 空间压缩后插入与中心交换。WT10 的逐列平方和控制非对角误差，组内标量差只取最大值。每个单位左像有范数至多四的原像。若直接与真窄窗取交，
\(\mathcal V_D=\mathcal W_D\cap\operatorname{ran}{\bf1}_{\{|\lambda|\le\omega\}}\)，有
\[
 \boxed{\begin{split}
 \dim\mathcal V_D &\ge (1/15-o(1))r-C/\omega^2,\\
 \sup_{|F(\mathcal Y)|\le1}
  \|(P_R G_F-\sigma_D(F)I){\bf1}_{\mathcal V_D}\|_{\rm op}
     &\le C_p\left[\sqrt{r(1+N_R)/X}+H/X\right].
 \end{split}}                                                     \tag{WT11}
\]
维数项用 \(\mathcal W_D\subseteq P\) 和 WT1。每组都要付一次 \(C/\omega^2\)，所以 \(r\omega^2\to\infty\) 时各组联合张成维数仍为线性阶。取 \(\omega=K/\sqrt r\) 并令 \(K\) 为足够大的固定常数也可保住线性阶，因组数至多 \(M/r\)。这是在输入端实际取交，输出仍保留 \(P_R\) 的所有动量。

**小组。** 当 \(r\) 固定，上述取交可能空。改在取左像之前用 \(\Pi{\bf1}_{|\lambda|\le\omega}V_D\)，假定 \(X\omega^2\to\infty\)。每列额外平方损失 \(O_p(1/(X\omega^2))\) 使同样的维数比例和联合张成下端成立。WT11 的第二行改为
\[
 C_p\left[\sqrt{r(1+N_R+\omega^{-2})/X}+H/X\right] .              \tag{WT12}
\]
这次用 WT10 估窄窗外各列的范数平方，合并成算子上端。取 \(r=16\) 即保证每组至少两个中性方向，不用假定秩二中心值趋满。若 [WS14](README.md) 第二行的环带计数对每个固定倍数均为 \(o(X)\)，则 \(s_{15}(Y)\to0\)，能直接用此例。\(R\) 固定时，\(\omega\) 可任意慢地降到零，WT12 的主上端为 \(O_p(1/(\omega\sqrt X))\)。其下标 \(p\) 表示常数对固定漏率下端的依赖。

**大组。** 在同样的环带计数假设下，有某个 \(r\to\infty,\ r=o(X)\) 可取 \(p=1/2\)，由 WS8 使 \((r-1)\kappa_Y\to0\) 即可。以 \(R\) 固定，WT11 同时给 \(\omega=K/\sqrt r\) 和 \(O_p(\sqrt{r/X})\) 的误差。没有从 \(s_1(Y)\to0\) 指定 \(r=X^\alpha\)。若另有所有 \(o(X)\) 名单都漏掉固定正质量的输入，可取 \(r=\lfloor X/z_X\rfloor\)，\(z_X\to\infty,\ z_X=o(X)\) 任意。于是对任意慢增的 \(z_X\) 有一组维数 \(\gtrsim X/z_X\)，原指数窗宽 \(O(\sqrt{z_X/X})\)，固定输出窗上最大误差 \(O(z_X^{-1/2})\)。[NW15](../physical-network129/README.md) 的峰错位分支就是这种额外输入的一例，须在其本身的短圆和指定正错位子列上使用。对该固定矩形，真转移稿 §1–2 的常数按实际 \(T\)、短号宽度和截面重选，根盒放在该文交区内。\(s_{r-1}\) 的漏率来自其子律支撑的名单上端，详见 [CU48–50](../physical-cuts130/README.md)。这里没有从方盒结论直接改换背景或时间边。

WT11–12 的小盒是 \(\mathcal Y\)，比 WS7 中固定比例的 \(Y\) 小。没有把多列同时压成同一标量的结论擅自放大到固定比例的盒。WT7 可在整条时带上单列使用，但各列的标量通常不同。按 [CU51–56](../physical-cuts130/README.md) 的有限域反例，仅凭正核、整带互译及局部条件独立，整批低能向量在小盒上恰为标量也可能发生。仍须在基本表示的原 Wilson 历史证明能与以上必要精度相冲突的下端。

## 5　插入后留一段实际空弧，可在完整输出空间比较

取固定正时长 \(t_0,T_1\)，按兼容整步。对每列分别选 \(k\) 个满足 WT7 的插入及空弧，令 \(B_j=W_{t_j}G_{F_j}\)，\(t_j\ge t_0\)，且 \(\sum_{j=1}^k(t_j+b_j')\le T_1\)。标量 \(\nu_i(F_j)\) 各自取同一普通圆实际位置的第 \(i\) 号条件均值。则
\[
 \boxed{\quad
  \sum_{i\in\mathcal G}
  \sup\left\|B_k\cdots B_1v_i-
          \Big(\prod_{j=1}^k\nu_i(F_j)\Big)v_i\right\|^2
                       \le C_{t_0,T_1} k^2 .
 \quad}                                                           \tag{WT13}
\]
这里输出没有谱投影。若要作真实多带解读，各插入按物理次序放置在同一圆上，空弧也按此定位。上式直接比较传递后的向量，不声称这些条件概率精确独立。

先取 \(k=1,t_1=t_0\)。WT5 的列算子范数与 \(\|W_{t_0}-P\|_{\rm HS}^2\le C_{t_0}\) 把 WT7 的 \(P_1\) 先换为 \(P\)，再换为 \(W_{t_0}\)。第一步直接左投 \(P\) 即可。多余空弧 \(W_{t_1-t_0}\) 的算子范数有界，作用在 \(v_i\) 上与恒等的差至多 \(C_{T_1}\|\lambda v_i\|\)，按 WT3 求和。于是单段的上确界可以在各列内取，空弧长度也可变。多段从输入端逐次换成标量。每项剩余连乘逐点受总时长的正核支配，算子范数至多 \(C_{T_1}\)。用 Cauchy 和单段界得 WT13。同一固定总长下 \(k\le T_1/t_0\)，这里没有对趋零的空隙给出统一常数。
