# 等分窗的命中数和最长空窗

沿 [LNR §1](../physical-lantern271/README.md) 的同一普通 Wilson 圆、正峰、横首参考 \(i\)、BU28、全尾 S1 有界支和两轴正热提取。式号 LCV。这里只用 [LNC1–12](../physical-lantern271/Capacity.md) 中 \(F=I\) 的结果。普通时间圆长四。先固定所有有限布局和相容整步，在晚外盒各取充分细格，再升层取同一保尾星限。本文的加密、缩宽和窗口数极限全在相应星限之后。

在位置 \(y\) 要求整圈通过，在位置 \(x\) 将时间圆等分成 \(n\) 个窗，记失败的窗数为 \(N_n\)。若同一热理想内整圈既能通过又能失败，则**平均失败窗数与恰好一窗失败的质量之积有严格正下界**，见 LCV12。即使平均失败窗数无界，仍可用这个检验。另一个检验只问非空的失败集能否装进一条很短的弧，见 LCV18。

## 1　固定两根读线

记 \(P=P_4^0\)，\(J=L_{\rm circ}\)。每只 \(L_U\) 是支集投影，\(J\le L_U\le P\)。固定横周 \(T>0\) 和两位置 \(x,y\)，令 \(s=x-y\bmod T\in(0,T)\)。在横热空间的乘法表示中，对有界乘子 \(M\) 置
\[
 \nu(M)=\frac{\operatorname{Tr}(M B_s J B_{T-s})}{Z_T^x},
 \qquad
 \nu_0(M)=\frac{\operatorname{Tr}(M P B_T)}{Z_T^x}.
                                                               \tag{LCV1}
\]
两者都是有限测度。确实取函数表示的底测度 \(\rho\)，用 \(j(z)\) 表示 \(J\) 的示性函数。两段正热核均为二范核，故第一式的密度是
\[
 \frac1{Z_T^x}\int B_s(z,w)j(w)B_{T-s}(w,z)\,d\rho(w).
\]
它非负可积。把 \(J\) 换成 \(P\) 即得第二式，因为 \(P\) 约化热步。故 \(0\le\nu\le\nu_0\)，\(\nu(I)=\operatorname{Tr}(J B_T)/Z_T^x\le1\)，\(\nu(I-P)=0\)。这是核的比较，无需 \(J\) 与热步对易。时间平移约化 \(B_s,J,P\)，所以两测度都保持时间平移。以下 \(\mathbb E_\nu\) 指积分，始终不除总质量。若总质量为零，\(J=0\) 由热迹忠实性得到，所有检验都按零读。

取 [LNC9–10](../physical-lantern271/Capacity.md) 第二行的两个域，在共同的 Hilbert 闭包上置
\[
 A=H_T[\mathcal U_y],\qquad C=H_T[\mathcal U_{xy}],\qquad K=K_T .
\]
小域是大域的型闭子空间，二型在那里一致。对长 \(h\) 的任一窗 \(U\) 写
\[
 \begin{split}
 d(h)&=\nu(I-L_U)
     =K^{-1}\operatorname{Tr}\big(e^{-4A}-e^{-hC}e^{-(4-h)A}\big),\\
 g(h)&=d(4)-d(4-h)
     =K^{-1}\operatorname{Tr}\big(e^{-(4-h)C}e^{-hA}-e^{-4C}\big).
 \end{split}                                                    \tag{LCV2}
\]
取 \(d(0)=g(0)=0\)。由 LNC3 及 \(\nu(I-P)=0\)，\(d(0+)=0\)。LNC12 取两侧留段各为一，再配剩余长度 \(2-h\) 的小域热步，给 \(g(h)=o(h)\)。在 \(h=4\) 时，\(d(4)\) 正是 \(J\) 和其补经两段正热核配对的质量。由 [JRT3 前的逐理想严格正性](../physical-alcove269/Rate.md)，
\[
 d(4)>0\quad\Longleftrightarrow\quad
 \text{某只热理想上 }J\text{ 既非零也非恒等}.                       \tag{LCV3}
\]
下文简称这一情形为分裂。若无分裂，\(\nu(I-J)=0\) 已使全部失败质量为零。

记 \(A,C\) 的正交归一本征列为 \(u_a,v_c\)，能量为 \(\mu_a,\lambda_c\)，\(p_{ac}=|\langle u_a,v_c\rangle|^2\)。各重数分别计，简写 \(\mu=\mu_a,\lambda=\lambda_c\)。行和、列和均为一，且 \(\sum_a\mu_a p_{ac}=\lambda_c\)，因为 \(v_c\) 在大域内有同一型值。无需 \(v_c\in\operatorname{Dom}A\)。在 \(0<h<4\) 上正热尾给实解析性及
\[
 -d''(h)=K^{-1}\sum_{a,c}p_{ac}(\lambda-\mu)^2
                 e^{-(4-h)\mu-h\lambda}.                        \tag{LCV4}
\]
分裂时右边处处严格正，否则只在等能量间有重叠，LCV2 给 \(d(4)=0\)。由凹性和 \(g(h)=o(h)\) 有 \(d'(4-)=0\)。因而分裂时 \(d'(h)>0\) 于整个开区间，特别 \(d'(2)\ge g(2)/2>0\)。

## 2　预解式把加限制和开洞联系起来

对 \(0<h\le2\) 设
\[
 \begin{split}
 R_h&=(I+hA)^{-1}-(I+hC)^{-1}\succeq0,\\
 r_h&=K^{-1}\operatorname{Tr}(e^{-4A}R_h),\qquad
 w_h=K^{-1}\operatorname{Tr}(e^{-4C}R_h),\\
 t_h&=(Kh)^{-1}\operatorname{Tr}(e^{-2A}R_h e^{-2C}).
 \end{split}                                                    \tag{LCV5}
\]
这里用二次型序。给定 \(f\)，预解式的二次型值是
\(2\Re\langle f,v\rangle-\|v\|^2-h\mathfrak h_T(v)\)
在相应型域内的上确界，故有此序。对 \(R_h^{1/2}e^{-2A}, R_h^{1/2}e^{-2C}\) 作二范 Cauchy，再展开交叉项，
\[
 r_h w_h\ge h^2|t_h|^2,\qquad
 t_h=\frac1K\sum_{a,c}p_{ac}e^{-2(\mu+\lambda)}
              \frac{\lambda-\mu}{(1+h\mu)(1+h\lambda)} .         \tag{LCV6}
\]
置
\[
 M_A=K^{-1}\operatorname{Tr}(Ae^{-2A}),\qquad
 M_{AC}=K^{-1}\sum_{a,c}p_{ac}e^{-2(\mu+\lambda)}(\mu+\lambda)^2.
\]
两者由正热尾有限。用 \(1-[(1+h\mu)(1+h\lambda)]^{-1}\le h(\mu+\lambda)\)，得
\[
 |t_h-d'(2)|\le hM_{AC},\qquad 0\le r_h\le d(h)+hM_A .            \tag{LCV7}
\]
后一式先以 \(I-e^{-hC}\) 控制 \(R_h\)，因为 \((1+z)^{-1}\ge e^{-z}\) 于 \(z\ge0\)。与 \(d(h)\) 的差至多为 \(K^{-1}\operatorname{Tr}(e^{-(4-h)A}-e^{-4A})\le hM_A\)。

另一个方向不需余项，
\[
                         0\le w_h\le 2g(h).                     \tag{LCV8}
\]
逐个 \(c\) 展开，令 \(z=h(\mu-\lambda)\)。利用 \(\sum_a p_{ac}z=0\) 消去一次项，\(w_h,g(h)\) 在权 \(K^{-1}e^{-4\lambda}p_{ac}\) 下分别求和的非负项为
\[
 \frac{z^2}{(1+h\lambda)^2(1+h\mu)},\qquad e^{-z}-1+z .
\]
当 \(z\le0\) 时第二项至少为 \(z^2/2\)。当 \(z\ge0\) 时第一项至多为 \(z^2/(1+z)\)，而
\(e^{-z}-1+z=\int_0^z(1-e^{-u})\,du\ge\int_0^z u/(1+z)\,du\)。
这就证明 LCV8。消去一次项只用小域本征列的大域型值，反方向的一阶矩允许无穷。

合并得有限窗估计及两端的差商下界
\[
 \boxed{\begin{split}
  2[d(h)+hM_A]g(h)&\ge h^2[d'(2)-hM_{AC}]_+^2,\\
  \liminf_{h\downarrow0}\frac{d(h)g(h)}{h^2}&\ge \tfrac12 d'(2)^2 .
 \end{split}}                                                   \tag{LCV9}
\]
第二式用 \(g(h)/h\to0\) 消去 \(M_A\)。特别在分裂时，尽管 \(g(h)=o(h)\)，仍有 \(g(h)/h^2\to\infty\)。同一预解式证明也适用于 LNC10 第一行的域对，那里 \(d(4)=0\) 的含义为 \(J=P\)。

## 3　等分与只中一窗

令 \(n\ge2,\ h=4/n,\ I_k=[kh,(k+1)h]\) 按圆周取弧。各乘子在共同底上取值，记
\[
 N_n=\sum_{k=0}^{n-1}(I-L_{I_k}),\qquad
 \mathbb E_\nu N_n=n d(h),\qquad \nu(N_n=1)=n g(h).               \tag{LCV10}
\]
最后一式用 LNC8。除第 \(k\) 窗外全部通过的投影是补弧长 \(4-h\) 的 \(L\)，再减 \(J\) 恰只在第 \(k\) 窗失败。各项不交，移位后质量相同。无需独立性，闭窗公共端点按 LNC8 处理。

因此每个 \(n\) 都有
\[
 (\mathbb E_\nu N_n+4M_A)\nu(N_n=1)
        \ \ge\ 8[d'(2)-4M_{AC}/n]_+^2 .                         \tag{LCV11}
\]
由于 \(\nu(N_n=1)\to0\)，分裂时
\[
 \boxed{\displaystyle
 \liminf_{n\to\infty}\mathbb E_\nu N_n\,\nu(N_n=1)
   \ \ge\ 8d'(2)^2\ \ge\ \tfrac12\nu(N_2=1)^2>0 .}              \tag{LCV12}
\]
用到 \(\nu(N_2=1)=2g(2)\)。所以上述乘积沿一条子列趋零，等价于 \(J\) 在每只热理想上都取零或恒等。若分裂，\(\mathbb E_\nu N_n\to\infty\)，又由 \(d(0+)=0\) 有 \(\mathbb E_\nu N_n=o(n)\)，从而 \(n\nu(N_n=1)\to\infty\)。只需一对固定的正距读线。

若改用 \(\nu_0\)，LCV2 左侧的 \(d(h)\) 成为 \(\operatorname{Tr}((P-L_U)B_T)/Z_T^x\)。由 LNC10 第一行，将大、小域换为 \(\mathcal U_0,\mathcal U_x\) 后 LCV4–12 原样成立。此时乘积沿子列趋零等价于 \(J=P\)。

## 4　失败集的端点和孤立点

把时间圆写成 \(\mathbb S=\mathbb R/4\mathbb Z\)。选所有有理端点的正长真闭弧，取其支集投影的共同可测代表。删去一个零集后，所有这些弧上的包含和有限拼接关系同时成立。置
\[
 \mathcal K(\omega)=\mathbb S\setminus
   \bigcup_{\substack{I\ \text{有理闭弧}\\L_I(\omega)=1}}
                   \operatorname{int} I .                       \tag{LCV13}
\]
这是允许为空的随机闭集。对固定紧集，避开它的事件等价于它能被有限条通过弧的内部覆盖，故可测。命中开集也可用其中可数只紧子弧表示。对每个固定 \(t\)，取包含 \(t\) 于内部、长度趋零的有理闭弧，得 \(\nu(t\in\mathcal K)=0\)。点与样本的联合命中集可测，因为其补是可数个可测矩形之并。Fubini 给 \(|\mathcal K|=0\) 几乎处处。

对任一固定正窗 \(U\)，包括满圈，按 \(\nu\) 几乎处处有
\[
 L_U=1_{\{\mathcal K\cap U=\varnothing\}},\qquad
 J=1_{\{\mathcal K=\varnothing\}} .                              \tag{LCV14}
\]
确实 \(L_U=1\) 使内部的所有有理子弧通过，至多剩固定端点，刚才已排除。反向若 \(\mathcal K\) 避开闭窗，取有限内点覆盖，将该窗分成各自落在一只覆盖弧内的短段，按包含和 LNC8 得 \(L_U=1\)。对每份有限覆盖可预定一份这样的分割，故对给定 \(U\) 只需可数次取零集。整圈可在任一点起分。开窗与闭窗的判断相同。这里没有将所有实端点的零集同时删去。有限批固定窗的联合律随整体平移不变，因而 \(\mathcal K\) 的律平移不变。

**排除孤立点。** 固定 \(0<a<1\)，令 \(V=[-a,0],\ H=[0,h],\ W=[h,h+a]\)，其中 \(h>0,\ 2a+h<4\)。命中 \(H\) 而避开两侧的事件对应非负乘子 \(L_V L_W-L_{V\cup H\cup W}\)。先用 \(\nu_0\) 控制其质量。记 \(A_0=H_T[\mathcal U_0]\)，\(C_x=H_T[\mathcal U_x]\)。有
\[
 \begin{split}
 0&\le\nu(L_V L_W-L_{V\cup H\cup W})
       \le\nu_0(L_V L_W-L_{V\cup H\cup W})\\
 &=K^{-1}\operatorname{Tr}\!
 \left[e^{-aC_x}(e^{-hA_0}-e^{-hC_x})
                 e^{-aC_x}e^{-(4-2a-h)A_0}\right]=o(h).
 \end{split}                                                    \tag{LCV15}
\]
说明两只分离窗的迹。先将 \(V,W\) 放在横距 \(\delta>0\) 的两根读线上，横读为
\(\operatorname{Tr}(L_V B_\delta L_W B_{T-\delta})/Z_T^x\)。
沿 LNC5–8 的有限网、加密、缩宽次序，普通时间读为
\[
 K^{-1}\operatorname{Tr}\!
   \left[e^{-aC_x}e^{-hA_0}e^{-aC_{x+\delta}}e^{-(4-2a-h)A_0}\right].
\]
两窗之间都有正隙，限制热步在 \(P_T^0\) 内，故空程可用 \(A_0\)。在固定 \(h\) 先送 \(\delta\downarrow0\)。横读由强连续和正长回程得到 \(\nu_0(L_V L_W)\)，因为 \(P L_V=L_V\)。普通时间的第二只限制热步由真平移共轭，强趋第一只，余隙付迹范。连窗项直接用 LNC10 第一行。相减后 LNC12 对 \(A_0,C_x\) 给末项。这里只平移一只单线限制型。

取 \(h=4/n\)。若某个孤立点到其余点的圆距大于 \(2a\)，当 \(h<a\) 时，包含它的一格必命中且两边长 \(a\) 的窗都空。可同时避开所有等分端点的零集。平移并界和 LCV15 给该事件质量至多 \(n\,o(4/n)\to0\)。再令 \(a\) 取可数序列趋零，排除所有孤立点，单点集也已排除。因此非空时 \(\mathcal K\) 几乎处处是无孤立点的零测闭集。

## 5　最长空窗

对非空 \(\mathcal K\)，记补集的连通弧长为 \(\ell_j\)。几乎处处 \(\sum_j\ell_j=4\)，最大值存在，因为超过任一正门槛的弧只有有限条。令
\[
 W_*=4-\max_j\ell_j,\qquad
 p(h)=\nu(\mathcal K\ne\varnothing,\ W_*<h).
                                                               \tag{LCV16}
\]
\(\max_j\ell_j\) 也可按避开失败集的有理闭弧长度取上确界，故可测。\(W_*\) 是盖住全部失败点的最短闭弧长度。非空时 \(W_*=0\) 只可能是单点，已由 LCV15 排除。空集不计入 \(p\)。

平移平均一个长 \(u\) 的通过窗并减去整圈通过的质量。在补弧 \(j\) 内允许的起点总长为 \((\ell_j-u)_+\)，是否计端点不改长度。因此对 \(0<u<4\)，
\[
 d(4)-d(u)=\tfrac14\int_{\mathcal K\ne\varnothing}
                \sum_j(\ell_j-u)_+\,d\nu,\qquad
 4d'(u)=\int_{\mathcal K\ne\varnothing}\#\{j:\ell_j>u\}\,d\nu .
\]
右导数可进积分，因为长于 \(u\) 的弧至多 \(4/u\) 条。取左导数给同样的式子，只需把严格大于改为大于等于，导数附近可用 \(8/u\) 控制。故每个固定 \(u\in(0,4)\) 几乎处处都不是空弧的长度。取 \(u=4-h\)，当 \(0<h\le2\) 时至多一项为正，故
\[
 g(h)=\tfrac14\int_{\mathcal K\ne\varnothing}(h-W_*)_+\,d\nu,
 \qquad p(h)=4d'(4-h).                                         \tag{LCV17}
\]
后一式取左导数，包括 \(h=2\)。对 \(0<h<2\) 再用右导数可知没有原子，在分裂时密度 \(-4d''(4-h)\) 处处严格正。由 \(4g(h)\le h p(h)\) 及 LCV9，分裂时
\[
 \boxed{\displaystyle
  \liminf_{h\downarrow0}\frac{d(h)p(h)}h\ge 2d'(2)^2
               =\frac{p(2)^2}{8}>0,\qquad
  \lim_{h\downarrow0}\frac{p(h)}h=\infty .}                     \tag{LCV18}
\]
因此沿一列 \(h\downarrow0\) 只要 \(p(h)=O(h)\)，已能排除分裂。这项检验允许一般短窗的失败质量除以窗长无界。

## 6　有限复算和适用范围

以下两组可分开复算。只核有限等式与不等式。

* **窗口计数。** 在圆上枚举 \(\{0,1/2,\ldots,7/2\}\) 的全部 \(256\) 个子集，包含空集和单点集。各作均匀整圈平移，取 \(n=2,4,8,16,32\)。令 \(m=\operatorname{lcm}(8,n)\)，枚举 \(4(j+1/2)/m,\ 0\le j<m\) 的位移，等权。所有越过网点的位移都在小格端点上，故中点给精确积分。逐次计算占用格数、第零格被占及仅第零格被占三项。用有理数核 LCV10 和 LCV17 的首式，并以 \(\sum_j\min(\ell_j,4/n)/4\) 对照单窗命中率。空集两率均取零。共 \(1280\) 组相等。这里没有使用无孤立点结论。
* **预解式。** 取大矩阵 \(A=\operatorname{diag}(\mu)\)，\(\mu\) 取 \((0,1,4),(0,1,9),(0,4,16)\)。将 \((1,1,1),(3,2,1),(1,3,4)\) 各除自身之和得到 \(p\)，以 \(v_a=\sqrt{p_a}\) 张成小域，其唯一能量为 \(\lambda=\sum p_a\mu_a\)。小域热步及预解式都在补上置零。取 \(K=\sum e^{-4\mu_a}\)，\(h=2^{-k},\ 0\le k\le10\)。以 LCV2、5 直接求值，交叉项按 LCV6 求和。用十进制 60 位、绝对容差 \(10^{-50}\) 核 LCV6–8 及 LCV9 第一式，共 \(99\) 组通过。此处两域的二范闭包不同，有限正窗的预解比较仍成立，不能用这张表验证 \(d(0+)=0\) 或短窗极限。

这两组均未模拟四维原史。以上给出分裂必须满足的两端约束，尚未证明真实 Wilson 提取违反 LCV12 或 LCV18。
