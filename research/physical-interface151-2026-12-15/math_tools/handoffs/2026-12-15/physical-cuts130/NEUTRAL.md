# 第 130 轮补稿　中心分组的实际行数与中性热窗中的二维方向

在单位立方取 [G2](../physical-group120/README.md) 的秩二和秩四中心积分 \(A_n,B_n\)，记 \(\Delta=A_n-B_n\)。本文的报告和热窗都取在 [CU1–72](README.md) 的普通 \(16\) 立方上。令 \(h=X_n\to\infty,\ L=\log h\)，用 \(H=C(1+L)^C\) 吸收固定的对数幂。沿用 CU24 的误差
\[
 d_2=1+(h-A_n)_+,\quad d_4=1+(h-B_n)_+,\quad Q_2=\sqrt{d_2},\quad
 Q_4=1+\log(2+d_4)\left(\sqrt{d_2}+\sqrt{\log(2+d_4)}\right).
\]

**结论。** 若 \(\Delta\ge p h\)，\(p>0\) 固定，则对每个预先指定的输出窗和小盒，在普通、中心中性、三动量全零、原指数 \(|\lambda|\le 1/L\) 的真热窗中，存在一批二维子空间，合起来张成的维数至少 \(c_p h\)。对每一空间，在同一只 CU9 小盒中任选模至多一的原场读数，其插入到原指数 \(\lambda\ge-R\) 的**全部** Gauss 方向，与一项标量作用的算子范数差至多 \(h^{-1/2+o(1)}\)，其中 \(1\le R=o(L^{4/3})\)。读数可逐组选择。NT14 给出 \(\Delta\) 小于线性量级时的精度。

这里无需先证 \(A_n/h\to1\) 或盒内单猜失效。关键在于 CU70–71 的组数比中性热窗维数少了 \(\Delta/2\) 加上可控误差。用第二奇异值计算这一差，可以容许有些组在中心投影后只剩一个方向。下文也给出 CU20 好尺度上按真实号计数的分组行及整除修复。二维结论本身不等待好尺度。

## 1　同一原格、同一根轴、同一小盒

沿用 [CU §1](README.md) 的基本表示 \(SU(2)\) Wilson 历史、普通 S1 全尾、共同四体积减法、完整 Gauss 转移和真实整数格步。先定有限物理前缀，在同一批原格上先加细再扩原外盒，最后送物理层。扭迹取相容聚点。读数、条件律、号表、谱基和分组可依原格选。所有小量按此次序解读。离散截口、反射、正核和原场条件化只在真实格上使用。

固定一轴作时间，编号为 \(0\)，\(T=16\)。先按 CU8 选树的固定参数，再把根盒 \(C=C_0\) 缩小到符合 CU63 的空间余量。用 CU34 的同一枚 L15 号 \(U\) 读 \(0,s\) 两片，\(0<s<T/16\) 为足够小的固定间隔。取 \(k=0\) 的 CU9 小盒 \(Y\subset C\)，各边至多 \(c_0 2^{-j_0}\)，保留其中全部原边。特别地，对任意固定 \(\delta>0\)，在 CU8 用 \(\delta/2\) 即可容纳边长至多 \(h^{-1/2-\delta}\) 的小盒。时间支撑放在 \([s,s+b]\)，\(0\le b<T/8\)，允许 \(b\) 随层缩短。根盒可平移到容纳此支撑的位置。比较各背景的盒内律时，四个坐标截口都放在根盒外。

记 \(\rho\) 为普通圆原律，\(\nu_i=\mathcal L_\rho(Y\mid U=i)\)。CU9 的标准位置与 CU39 的插入位置取成同一处，故两式用的正是同一批 \(\nu_i\)。CU57–66 证明中半圆报告要放到另一位置时，连同目标标签一起平移，再按 CU1 换回，已含在 \(H\) 中。若已有另一处同型盒的行表，CU1 与原场平移不变性也给
\[
 \sum_i p_i\,{\rm TV}(\nu_i,\nu_i^{\rm shift})\le C H/h,\qquad
 \sum_i {\rm TV}(\nu_i,\nu_i^{\rm shift})\le C H ,
\]
第二式用 \(\min_i p_i\ge c/h\)。在不交组内改位置时，直径之和因而只多付 \(O(H)\)。

## 2　补明 CU63 在剪切段上怎样保持原报告

沿 [G20–22](../physical-group120/README.md) 的任一空间段，用 \(u,v,z\) 表示两条活动坐标和未动的第三轴。写带编号周期经该段的固定整数换基后为
\[
 p=(U_{\rm per}\zeta,\beta,0),\quad q=(0,V,0),\quad r=(0,0,W),
 \qquad 0\le\beta<V .
\]
这里 \(U_{\rm per}\) 是 G21 的正步距，\(\beta\) 是切向闭合位移。时间轴不动。斜段用原格的同奇偶子格及合法偶步。各段先选同一块可提升的原格支撑和稍大的实参数段，法向带长 \(a<\inf_\zeta U_{\rm per}\zeta\) 固定，内含全部反射复制的报告。只需 CU63 预先要求的固定窄支撑，复制增加的是第 0 轴长度。

在 \(p,q,r\) 基上取平坦电元 \(e=(e_p,e_q,e_r)\)。它在本段恒定。任一平坦代表在容纳报告的可收缩盒上是顶点差，延拓该顶点函数到全片即可让代表在支撑内恒为零。将它在每个时刻同时作用，空间边按代表变换，时间键不动。由作用不变和两端正宽空段的 Gauss 压缩，半圆插入 \(K_c\) 与中心作用对易。这也适用于不规不变的原报告。

把 \({\rm Tr}\,U_e(K_c^*K_c)^j\) 的电闭合放在第 0 轴没有报告的一个时间键层。代表换成另一张同周期的平坦表时，两表之差在空间商格上为顶点差 \(d\theta\)。只在该时间键层将顶点 \(x\) 对应的时间键乘 \((-1)^{\theta(x)}\)，正好给含该键层的时空基本面补上 \(d\theta\)。这次变量替换既不动报告，也不动 Haar 测度。

在提升格上取避开顶点的截口，记
\[
 m(u)=\left\lfloor\frac{u-u_*}{U_{\rm per}\zeta}\right\rfloor,\quad
 \ell(v)=\left\lfloor\frac{v-v_*}{V}\right\rfloor,\quad
 k(z)=\left\lfloor\frac{z-z_*}{W}\right\rfloor .
\]
用如下顶点函数的边差作新平坦表，值取模二，
\[
 F_\zeta(u,v,z)=e_p m(u)+e_q\ell(v-\beta m(u))+e_r k(z).
 \tag{NT1}
\]
沿 \(p,q,r\) 的增量分别为 \(e_p,e_q,e_r\)，所以边差确实下降到商格。在 \(m=0\) 的条带内，边差为 \(e_q\,d\ell+e_r\,dk\)，与 \(\zeta\) 无关。从 \(m=0\) 正向跨到 \(m=1\) 的边在终点切向坐标 \(v'\) 还要加
\[
                 e_p+e_q\{\ell(v'-\beta)-\ell(v')\}.                 \tag{NT2}
\]
反向边由同一张表给出。故沿 \(u\) 切开时，静态磁表、闭合补偿和切向位移均已固定。把 \(m=0\) 的共同内段留给报告，改变的只是余段长度。CU63 的复幂只放在该余段。这里用的是每个实整步的代换，未对复参数解释原格截口。幂和、总二差和计根仍用 CU63 的证明，尤其保留每个固定物理层的有限字母上端。

## 3　好尺度上按真实普通号计分组行

用 \(\mathcal U\) 记全部普通号，\(G\) 为 CU34 的保留号。在 [CU §9.4–9.6](README.md) 先只修复乘法关系和 \(G\) 的封闭性，得 \(G^\circ\subseteq G\)，删号总数 \(O(H)\)。所有需要随阈值报告临时删去的号都按该报告另计。这里的 \(G^\circ\) 固定不变，\(v_i\) 仍取 CU34 的原向量。

固定一个非零普通电元 \(g\)。令 \(J^0=\mathcal U\)，\(J^2=J_g\subseteq G^\circ\) 为修复后置换 \(\sigma_g\) 的固定点集，\(J^4=J_4\subseteq J_g\) 取 CU70 的子集。记 \(N^\eta\) 为 \(Y\) 的未归一原律，\(Q_0=0\)。由 CU67、70–71，
\[
 \begin{split}
 &\sup_{\operatorname{rank}\eta=r}
     \left\|N^\eta-\sum_{i\in J^r}\nu_i\right\|_1\le C(H+Q_r),
                        \qquad r=0,2,4,\\
 &G^\circ\setminus J_g=E\ \sqcup\ \bigsqcup_{O\in\mathscr O} O,
    \qquad |E|\le7,\quad |O|=8,\qquad
    J_g\setminus J_4=\bigsqcup_{D\in\mathscr D}D,\quad |D|=2,\\
 &\sum_{O\in\mathscr O}\delta_O\le CH,\qquad
   \sum_{D\in\mathscr D}\delta_D\le C(H+Q_4),\qquad
   \delta_B=\max_{i,j\in B}{\rm TV}(\nu_i,\nu_j).
 \end{split}                                                        \tag{NT3}
\]
一范取 \(|f|\le1\) 的实测试积分绝对值的上确界，TV 对概率律取其一半。常数测试及 G2、G23a 给
\[
 |G^\circ|=h+O(H),\qquad
 |J_g|=A_n+O(H+Q_2),\qquad |J_4|=B_n+O(H+Q_4).                     \tag{NT4}
\]
这些是某一固定轴、固定 \(g\) 的小盒边缘。CU61、69 的最优置换没有将不同轴或不同中心元的样本号等同。NT3 也没有把绕满的 \(U\) 与 \(Y\) 一起送到扭律中。

### 3.1　对一批嵌套盒用同一张子表

选定 CU20 的若干尺度 \(\ell\ge j_0\)，要求 \(\max_\ell(\ell-j_0)=o(h)\)。用同一原点的嵌套闭盒 \(Y_\ell\)，四边长 \(c_0 2^{-\ell}\)。在最大的一只上取 NT3，其余直接取边缘。此处 NT3 的估计器根盒始终取 \(C_0\)。CU20 的 \(q_\ell=\alpha_\ell+\epsilon_{\ell-j_0}\) 可另用自己的根盒 \(C_{\ell-j_0}\)。条件号和位置相同。以 \(\nu_i^\ell,N_\ell^\eta\) 表示相应边缘。

记 \(\chi_\ell\) 为盒内读法，\(\phi_\ell(i)\) 为该轴对 \(g_\ell(S)\) 的众数预测，\(\bar\mu_c^\ell\) 为普通元组组内模板。零质量组可任取一份概率律占位。置
\[
 e_{\ell i}=\nu_i^\ell\{\chi_\ell\ne\phi_\ell(i)\},\qquad
 t_{\ell i}={\rm TV}(\nu_i^\ell,\bar\mu_{\phi_\ell(i)}^\ell).
\]
CU20 第一行控制盒内与轴预测的错配，第二行先比较到 \(g_\ell(S)\) 的模板，再在预测失败时至多付一。用先验下端得到
\[
                       \sum_i(e_{\ell i}+t_{\ell i})\le C h q_\ell . \tag{NT5}
\]
对 \(s_c^r=\#\{i\in J^r:\phi_\ell(i)=c\}\) 有
\[
 \boxed{\quad
  \sum_c\left\|N_\ell^\eta(dy,\chi_\ell=c)-
                       s_c^r\,\bar\mu_c^\ell(dy)\right\|_1
            \le C(H+hq_\ell+Q_r),\qquad \operatorname{rank}\eta=r .
 \quad}                                                             \tag{NT6}
\]
确实，把 \(y\) 送到 \((y,\chi_\ell(y))\) 不增加 NT3 的一范差。对第 \(i\) 行将该指标改为 \(\phi_\ell(i)\)，再将行换成模板，两步共付 \(2(e_{\ell i}+t_{\ell i})\)。若另将 \(J^r\) 改为 \(\widetilde J^r\)，只需再付 \(|J^r\triangle\widetilde J^r|\)。这个结论只控制逐组绝对误差之和。若用来估计归一化单组条件律，需再与该组的真实质量比较。

### 3.2　整除和嵌套的同时修复

原始 \(s_c^r\) 未必逐组满足八与二的整除。先看一个尺度。只要 \(i,j\in B\) 且 \(\phi_\ell(i)\ne\phi_\ell(j)\)，在两行上比较事件 \(\{\chi_\ell=\phi_\ell(i)\}\) 就有
\[
                  1\le e_{\ell i}+e_{\ell j}+\delta_B .              \tag{NT7}
\]
从普通号表中略去 \(\mathcal U\setminus G^\circ\)、\(E\) 和跨组的整只八元组。保持 \(J_g\) 不动。对跨组的已删固定点对，将两号都放回 \(J_4\)。其余不变。这样每组的普通、秩二、秩四计数 \(k_c,r_c,b_c\) 均来自实号子集，且 \(k_c-r_c\in8\mathbb N_0,\ r_c-b_c\in2\mathbb N_0\)。因各组不交，按 NT7 各取一对见证，普通改动至多 \(C(H+hq_\ell)\)，秩四改动至多 \(C(H+hq_\ell+Q_4)\)。NT6 的精度保留。放回后仍有 \(\widetilde J^4\subseteq J_g\)，不对其它电元的固定性增加要求。

对一批预选尺度，设 \(q_*=\sum_\ell q_\ell=o(1)\)。在同一真实元组上要求各尺度都为 CU16 好号，且每个 \(\phi_\ell(U)=g_\ell(S)\)。失败概率至多 \(C q_*\)。对每个能出现于成功样本的 \(i\)，选一个成功元组作代表。余下至多 \(C h q_*\) 个 \(i\) 统一改用任一成功代表的整条预测。于是由 CU16，所得逐层分组在号表上精确嵌套。含有改过预测的号的八元组和点对直接按跨组处理，各只计一次。其它跨组块各选一个失败尺度用 NT7，按 NT5 求和，直径只在最大盒上计一次。用刚才的同一套删留办法，便有各层共用的三张嵌套子表。各层计数随分组作精确加和，NT6 中 \(q_\ell\) 换成 \(q_*\) 即可。该误差是逐尺度的上端，未将整批尺度的 NT6 左边再相加。

## 4　组数与真正中性热窗的维数差

以下只用 NT3 原有的组，不做 §3.2 的改动，也不要求有好尺度。沿 §1 的普通时间轴，\(\lambda\) 是共同减法下的原指数算子，\(E_{\rm tr}\) 为实际空间格平移平均，\(\Pi=2^{-3}\sum_g U_g\) 为三位平坦中心的平均。在完整 Gauss 空间取
\[
 P=E_{\rm tr}\mathbf1_{\{\lambda\ge-1\}},\quad
 P_R=\mathbf1_{\{\lambda\ge-R\}},\quad
 D_\omega=\Pi E_{\rm tr}\mathbf1_{\{|\lambda|\le\omega\}},
 \qquad 1\le R=O((1+L)^{4/3}),\quad 0<\omega\le1.                  \tag{NT8}
\]
延到 Gauss 空间外时投影取零，零热根不进入任何上述窗。真实空间平移只改变中心截口的代表，在 Gauss 空间中两者对易，并都与普通热转移对易。因此 \(D_\omega\le P\le P_R\) 是正交投影的包含。输出 \(P_R\) 不删非零动量。

[G19、G23a](../physical-group120/README.md) 给 \(P\) 中每个非零电角色的维数 \(m_n+O(1)\) 和 \(8m_n=h-A_n+O(Q_2)\)。这里从单位立方换到 \(16\) 立方的普通计数只付 \(O(1)\)，删非零动量也只付 \(O(1)\)。由 G3、CU34，
\[
 \begin{split}
 {\rm rank}(\Pi P)&=h-7m_n+O(1)=(h+7A_n)/8+O(Q_2),\\
 {\rm rank}(\Pi P)-{\rm rank}D_\omega
    &\le\omega^{-2}{\rm Tr}(P\lambda^2)\le C\omega^{-2}.
 \end{split}
\]
固定 CU34 的实正交单位向量 \(v_i\)，写 \(Q^\circ=\sum_{i\in G^\circ}v_i\otimes v_i\)。有 \(Q^\circ\le P\)，且 \({\rm rank}(P-Q^\circ)=O(H)\)。因此
\[
 \sum_{i\in G^\circ}\|D_\omega v_i\|^2
   ={\rm Tr}(D_\omega Q^\circ)
   \ge (h+7A_n)/8-C(H+Q_2+\omega^{-2}).                              \tag{NT9}
\]
这只用修复后的列在 \(P\) 中合计缺少的维数。单列不必为中心本征向量，亦不要求 \(Q^\circ\) 与 \(D_\omega\) 对易。

以 \(\mathscr C\) 记 \(G^\circ\) 的如下分割。取 NT3 的所有八元组、所有删去的点对，再将 \(J_4\) 与余集 \(E\) 各点单列。由 NT4，
\[
 \begin{split}
 \#\mathscr C&=(|G^\circ|-|J_g|-|E|)/8
                 +(|J_g|-|J_4|)/2+|J_4|+|E|\\
             &=(h+3A_n+4B_n)/8+O(H+Q_4).
 \end{split}                                                         \tag{NT10}
\]
对 \(B\in\mathscr C\)，令 \(V_B\) 由本组 \(v_i\) 作列，\(T_B=D_\omega V_B\)。写 \(w_B\) 为 \(T_B\) 第二奇异值的平方，单列时取零。所有奇异值至多一，列数至多八，故 \(\|T_B\|_{\rm HS}^2\le 1+7w_B\)。从 NT9 减去 NT10 得
\[
 \boxed{\qquad M:=\sum_{B\in\mathscr C}w_B
       \ \ge\ \Delta/14-C(H+Q_4+\omega^{-2}) .\qquad}                 \tag{NT11}
\]
特别地，\(M\) 可以来自八元组。只对 \(J_g\setminus J_4\) 的点对逐一作投影，不能得到这个下端。

## 5　同一批二维方向上的全部小盒测试

按 CU37–39 令 \(G_f\) 是 \([s,s+b]\) 内插入 \(f(Y)\) 的原转移核。\(b=0\) 时取乘法算子。以下用实读数，复读数分实虚只改常数。在每组 \(B\) 任取一行 \(\sigma_B=\nu_{i_B}\)，置
\[
 a_B^2=\sum_{i\in B}\sup_{|f|\le1}
       \|P_RG_fv_i-\nu_i(f)v_i\|^2,\qquad
 l_B^2=\sum_{i\in B}\|\lambda v_i\|^2,\qquad
 J_R=C H\exp[C(1+R)^{3/4}].
\]
CU39 的上确界在求和内，因而对这一批与测试无关的列有
\[
 \sum_B a_B^2\le J_R,\qquad
 \sum_B l_B^2\le C,\qquad
 \sum_B\delta_B\le C(H+Q_4).
\]
末项用 NT3，单点直径为零。先按列的平方和估计偏离各自标量的算子范数，再按对角乘法估计标量间的差，得
\(\|(P_RG_f-\sigma_B(f)I)V_B\|_{\rm op}\le a_B+2\delta_B\)。

记 \(L_f=P_R G_f-\sigma_B(f)I\)，这里的组 \(B\) 固定。在整个时间带上逐片施以同一空间平坦中心变换，截口取在 \(Y\) 外，报告及作用不变。两端压到 Gauss 空间后，改变截口只差点规变，故 \(P_R G_f P\) 与 \(\Pi\) 对易。零宽时同样对压缩乘法核成立。于是
\[
 \begin{split}
 L_f T_B&=\Pi L_f V_B-L_f(\Pi-D_\omega)V_B,\\
 \sup_{|f|\le1}\|L_f T_B\|_{\rm op}
     &\le a_B+2\delta_B+C\omega^{-1}l_B .
 \end{split}                                                         \tag{NT12}
\]
确实 \(V_B\) 已在零动量 \(P\) 内，\(\|(\Pi-D_\omega)V_B\|_{\rm op}\le\omega^{-1}l_B\)。插入核的算子范数由逐点 \(|G_f|\le W_b\) 或零宽乘法范数控制。NT12 中仅移动中心平均，始终没有将窄能窗穿过 \(G_f\)。

### 5.1　以第二奇异值付原像代价

设 \(M>0,\ \mathcal B=\sum_B\delta_B,\ \mathcal E=\sum_B(a_B^2+\omega^{-2}l_B^2)\)。先去掉 \(\delta_B>4\mathcal B/M\) 的组。因 \(w_B\le1\)，所去总权至多 \(M/4\)，其余组的直径平方和至多 \(4\mathcal B^2/M\)。再只保留 \(w_B>0\) 且满足
\[
 a_B^2+\omega^{-2}l_B^2+\delta_B^2
      \le 4w_B\left(\frac{\mathcal E}{M}+
                               \frac{4\mathcal B^2}{M^2}\right)        \tag{NT13}
\]
的组。按左侧之和，新增损失的权至多 \(M/4\)。若某个总费用为零，相应各项均为零，筛选仍成立。记保留组集为 \(\mathscr C_*\)，其总权至少 \(M/2\)。

每个保留组取 \(T_B\) 前两个左奇异向量张成的二维空间 \(\mathcal V_B\)，正交投影为 \(P_{\mathcal V_B}\)。其中每个单位向量有范数至多 \(w_B^{-1/2}\) 的原像。因此 NT12–13 给
\[
 \boxed{\begin{gathered}
   \mathcal V_B\subseteq{\rm ran}\,D_\omega,\qquad
   \dim\sum_{B\in\mathscr C_*}\mathcal V_B\ge M,\\
   \sup_{|f(Y)|\le1}
     \|(P_R G_f-\sigma_B(f)I)P_{\mathcal V_B}\|_{\rm op}
     \le C\left(\sqrt{\frac{J_R+\omega^{-2}}{M}}+
                       \frac{H+Q_4}{M}\right),\qquad B\in\mathscr C_* .
 \end{gathered}}                                                     \tag{NT14}
\]
维数一项来自
\[
 \sum_{B\in\mathscr C_*}w_B P_{\mathcal V_B}
    \preceq \sum_{B\in\mathscr C} T_B T_B^*
    =D_\omega Q^\circ D_\omega \preceq D_\omega .
\]
左端的迹至少 \(M\)，且算子范数至多一。各组在投影后可以不正交。NT14 未将逐组的标量作用合成整个张成空间上的单一标量作用。

### 5.2　尺度和弱点

若 \(\Delta>0,\ (H+Q_4+\omega^{-2})/\Delta\to0\)，NT11 给 \(M\ge(1/14-o(1))\Delta\)。NT14 右端因而至多
\[
            C\left(\sqrt{(J_R+\omega^{-2})/\Delta}
                              +(H+Q_4)/\Delta\right).
\]
对增长的 \(R\)，要使此上端趋零还需 \(J_R=o(\Delta)\)。特别若 \(\Delta\ge p h\)，取 \(\omega=1/L,\ 1\le R=o(L^{4/3})\)，由 \(Q_4=O(\sqrt h\log h)\) 和 \(J_R=h^{o(1)}\) 即得开头的精度。此处的二维方向属于普通转移。带电闭合和磁背景给的是 NT3 的行数及直径约束，未在有磁截面的谱上套用 CU39。

一个有限表示说明必须合计所有组。三位中心的七个非平凡实角色各给一条二点置换轨道，合计十四点。任一非零 \(g\) 固定其中三条轨道的六点。把这三对全删，另外八点合成一个八元组。投到中心平均后，每个删去的点对秩一，八元组却有秩四。反过来，若仅有一条八点正则轨道，整个八元组也只能投出一个方向。两例只核对投影计数。若 \(\Delta\) 被 NT11 的误差覆盖，或仅有普通号未读回，NT11 本身不给正下端。本文也未证明能在 Wilson 历史中找到违反 NT14 的局部插入。

## 6　有理数复算

在本目录运行

    python3 -I -B neutral.py

[脚本](neutral.py) 只用标准库、整数和有理数，输入固定。

* NT1–2 在普通轴和同奇偶斜轴上取 144 组周期、切向位移和电元，逐边核对 62,208 次，其中跨缝 3,456 次。另换一套截口，核对两张表相差的顶点函数。
* NT5–7 的有限表在两层嵌套支撑上核对 288 个分组一范上端，实际遇到 48 个跨组八元组、80 个跨组点对。删留后逐行检查整除和父子计数。
* NT9–13 使用正则、七种二点和单点轨道混合的 3,024 张表。若一个块从大小为 \(m\) 的轨道取了 \(k\ge1\) 列，中心平均在这些列上的压缩是逐项 \(1/m\) 的矩阵，唯一正根为 \(k/m\)。据此直接求各块的第二奇异值平方，核查 11,536 次有理权筛选，其中第一次删组发生 679 次，第二次实际损失正权发生 1,295 次。
* NT12、14 另用三对独立交换的六维例。窄投影 \(D\) 取到 \((1,1,0,0,0,0)\) 与 \((0,0,3,3,4,4)\) 的张成空间，原指数算子取 \(D-I\)，乘法读数在每一对上恒定。核对 2,048 次投影恒等式，其中第二个给定向量有 192 次漏到窄窗外。再以第一、第三个坐标列为输入，核对 256 次平方原像代价。

这些是几何、有限测度和线性代数的复算。它们不检验 S1、真实热迹的上游估计或物理层极限。
