# 附录 FSH　真实 Wilson 条件方差的分环带下界

**PROVED-DRAFT / CONDITIONAL。** 沿 [WS491–507](../wilson-vertex-2026-12-21/Wilson_Vertex_20261221.md) 的增长空间假设。下文构造对同一个响应 $h$ 的一组检测。每个检测恰好消去相应物理环带外的全部可测读数。联合收费时，左侧只用这些环带**并集**的一次条件方差。计算不把 Wilson 面当成独立随机变量。

## FSH.1　条件投影和散度 Gram 矩阵

用 [VE4–10](../wilson-vertex-2026-12-21/Vertex_equation.md) 的内区缓冲、坐标路径 $P_{y\leftarrow x}$、门 $a_x=\chi(j_x/m)^2q_x^6$。为免混淆，$W$ 在本附录表示 $W_0$，$M=M_m$，上标 $*$ 是颜色转置。对任意**全局**单位实偏振 $c\in\mathbb R^4$，置
$$
 h_{x,c}=\sum_i c_i h_{x,i},\quad
 A=M^{-1}E\sum_x a_x |h_x|^2,\quad A_c=M^{-1}E\sum_x a_x|h_{x,c}|^2.
$$
$A^{(2)},A_c^{(2)}$ 把 $a_x$ 换成 $a_x^2$。取固定 $0\le\chi\le1$，非零光滑，支撑于 $I=[u,v]\Subset(a,1)$ 内部。因（479），$A\ge(\int\chi)^2-o(1)$，又 $N/M=O(1)$。$R$ 是最大试验半径，取 $4R+20<W$，$R^3=o(W)$。文中 $U$ 表示（VE4）按半径 $R$ 的双门费用，$U_c$ 表示（VE10）的全内区投影费用。

以 $r_0\ge16$、$s_i=e^Lr_i$、$r_{i+1}=s_i$ 排列环带，取 $L\ge\log16$。只用 $s_i\le R$ 的完整环带，半径可非整数。用欧氏位移 $z=y-x$，空间取短路。对每根 $x$，第 $i$ 带 $S_{x,i}$ 是起点满足 $r_i\le |z|<s_i$ 的全部自由边。对任意非空指标子集 $B$，令 $\mathcal P_{x,B}$ 为给定 $\bigcup_{i\in B}S_{x,i}$ **外**全部原边时的条件期望。定义
$$
 \mathsf C_B(k,l)=\frac\beta M\sum_{x\in I}
 E\langle (1-\mathcal P_{x,B})h_{x,k},
           (1-\mathcal P_{x,B})h_{x,l}\rangle .
 \tag{FSH1}
$$
不同 $x$ 使用平移后的各自环带。$0\preceq\mathsf C_B\preceq\beta\mathsf B_I$。这里的 $B$ 可随规模改变，但不得读构型。

对每个 $i$ 取线性依赖 $w=(w_1,\dots,w_4)$ 的颜色矩阵核 $G_{i,j}(z;w)$，$j$ 表示输入轴。核在第 $i$ 带内支撑，不同带的非零输入边不共面。对正交颜色 $b_l$ 置
$$
 Z^{x,l}_{i;(y,j)}=a_x P_{y\leftarrow x}G_{i,j}(z;h_x)^*b_l,\qquad
 Y_{i;x,l}=\delta_\rho Z_i^{x,l}/\sqrt{\beta M},\qquad
 X_{x,l}=\sqrt{\beta/M}\,h_{x,c}\cdot b_l .
$$
内积对 $x\in I,l$ 和后验求和积分。由散度分部，$\mathcal P_{x,\{i\}}Y_{i;x,l}=0$。即使 $Z_i$ 系数依赖带外环境，这一结论仍然精确，因为带外测试对带内方向的导数为零。于是对任意实 $t_i$，写 $g_i=\langle X,Y_i\rangle$，$\mathsf D_{ik}=\langle Y_i,Y_k\rangle$，有
$$
 c^\top\mathsf C_B c\ \ge\ 
  2\sum_{i\in B}t_i g_i-\sum_{i,k\in B} t_i\mathsf D_{ik}t_k .
 \tag{FSH2}
$$
这是以并集条件残差减去 $\sum t_iY_i$ 后的非负平方。精确最优值为 $g_B^\top\mathsf D_B^\dagger g_B$，$g_B$ 必与核正交。未使用条件方差的错误可加性。

先给出收取误差的统一规则。所用各核满足 $\|G_i\|_{\ell^2}\le C s_i$，范数计全部线性系数。由 [VE8](../wilson-vertex-2026-12-21/Vertex_equation.md) 及各输入支撑不交，
$$
 \sum_{x,l}\left(\|\nabla\sum_i t_i Z_i^{x,l}\|^2+
             2\|\sum_i t_i Z_i^{x,l}\|^2\right)
 \le C\beta M W^{-2}\sum_i t_i^2 s_i^2 .
$$
确实每个输入系数对门和 $h$ 求导用（477），对路径求导付 $O(1+s_i)$ 的平方系数。构型联络保持物理边槽，故即使导数读别带，输出仍按带正交。加权 Bochner 恒等式为
$$
 \|\delta_\rho Z\|^2
 =\beta E\langle Z,K Z\rangle+2\|Z\|^2
 +E\sum_{e,f}\langle\nabla_e Z_f,(\nabla_f Z_e)^*\rangle_{\rm HS}.
$$
最后一项绝对值至多 $\|\nabla Z\|^2$。不同带的 $K$ 配对精确为零，带内运回根标架后由 VE.5 每局部块付 $C(1+s_i)/W^2$。令
$$
 D_i^0=\frac1M E\sum_{x,l}a_x^2
      \langle (G_{i,j}(\cdot;h_x)^* b_l)_j,
        K_0(G_{i,j}(\cdot;h_x)^* b_l)_j\rangle ,
$$
则有对所有系数同时成立的估计
$$
 \left|t^\top(\mathsf D-\operatorname{diag}D_i^0)t\right|
  \le C\sum_i t_i^2 s_i^3/W^2 .
 \tag{FSH3}
$$
$K_0$ 是普通格旋度平方。以上为 Gram 算子范意义的控制，不多付带数平方。

## FSH.2　全行核和真实响应的统一方向界

取径向帽 $\theta_i(z)$，$|z|\le 2r_i$ 处恒为 $L$，$4r_i\le |z|\le s_i/2$ 处为 $\log(s_i/|z|)$，$|z|\ge3s_i/4$ 为零。内过渡只截去 $\log(r_i/|z|)$，两端用固定光滑函数缩放。在物理轴 $j$ 令
$$
 D_{ja}(w)=c_a w_j+\delta_{ja}w_c-c_j w_a,\qquad
 F_{i,j}(z;w)=\frac{\theta_i(z)}{64\pi^2}C\left(\sum_a z_aD_{ja}(w)\right),
 \qquad G_{i,j}=2\Delta_0 F_{i,j},
 \tag{FSH4}
$$
$w_c=\sum c_i w_i$，$C(b)u=[u,b]$。核心的线性函数为格调和，故 $G_i$ 只在 $2r_i-1\le|z|\le 3s_i/4+1$ 非零。相邻带的实支撑确实不共面。$\|F_i\|_2\le C s_i^3$、$\|G_i\|_2\le C s_i$，常数独立于 $L$。第一式由 $\int_0^1 t^5\log^2(1/t)\,dt<\infty$，第二式由非零区 $|G_i|\le C/|z|$。测试中的 $h_{x,c}$ 与输入边不重合，无同边联络修正。

写 $V_{c,j}=\sum_k c_k V_{kj}$。由 [VS2–4](../wilson-vertex-2026-12-21/Vertex_symbol.md) 的补全顶角，
$\sum_z z_a V_{c,j}(z;w)=2 C(D_{ja}(w))$。半格相位不改变一阶矩，因为顶角零阶和为零。由（VE6）对 $F_i$ 分部，利用 $\|C(b)\|_{\rm HS}^2=8|b|^2$ 及 $\sum_{j,a}|D_{ja}|^2=2(|w|^2+|w_c|^2)$，得到
$$
 g_i=\frac{L}{2\pi^2}(A+A_c)+e_i,\qquad
 |e_i|\le C s_i^3(1+\sqrt U)/W .
 \tag{FSH5}
$$
这里 $g_i$ 的真实表达是 $M^{-1}E\sum_{x,y,j} a_x\langle(\sum_k c_k T_{(x,k),(y,j)})P_{y\leftarrow x},G_{i,j}(z;h_x)\rangle$。内核的原函数 $F_i$ 虽然触及中心，经两次格差分后测试场严格局限在第 $i$ 带。

还可精确计算真实平坦分母的首项，
$$
 D_i^0=\frac{L}{2\pi^2}(A^{(2)}-A_c^{(2)})+O(1).
 \tag{FSH6}
$$
事实上在主环，
$$
 G_{i,j}=\frac{C(\sum_a z_a D_{ja})}{8\pi^2|z|^2}
               +O(|w|\,|z|^{-3}).
$$
一阶格差分与主项的连续导数相差 $O(|w||z|^{-3})$，由中心差分余项或直接 Taylor 得到。全差分的平方主项为 $L\sum_{j,a}|D_{ja}|^2/(4\pi^2)$，因为 $\nabla(z/|z|^2)$ 是正交反射乘 $|z|^{-2}$。再减去余散度的平方。$D-c_0 I$ 为反对称矩阵，这里 $c_0=w_c$ 按每个颜色单独理解，因此仅 $w_c I$ 对余散度主项有贡献。$\operatorname{div}(z/|z|^2)=2/|z|^2$，扣去的恰为 $L|w_c|^2/\pi^2$。单位球面积 $2\pi^2$，颜色因子 8。内外过渡环的梯度均为 $O(|w|/|z|^2)$，每个环的费用 $O(|w|^2)$。主项误差及将格和换成积分的误差按 $|z|^{-5}$ 可和。故得（FSH6），其中 $O(1)$ 对 $L$、$c$ 和带数一致。

在（FSH2）取全部 $t_i=1$，有
$$
 \boxed{\quad
 c^\top\mathsf C_B c\ \ge \frac{|B|L}{2\pi^2}
  [2A+2A_c-A^{(2)}+A_c^{(2)}]
 -C|B|-C s_B^3(1+\sqrt U)/W ,
 \quad s_B=\max_{i\in B}s_i .
 \quad}\tag{FSH7}
$$
误差只用 $\sum_{i\in B}s_i^3\le C s_B^3$。即使选带不连续也一样。方括号至少 $A+2A_c$。例如可取 $L=\sqrt{\log R}$、$r_0=16$。若 $R^3(1+\sqrt U)/W=o(L)$，则对每个非空子集、每个方向一致，
$$
 \liminf \frac{\lambda_{\min}(\mathsf C_B)}{|B|L}
 \ge \frac{(v-u)^2}{2\pi^2}.
 \tag{FSH8}
$$
先取固定 $\chi$，再由内部逼近区间。要求 $U$ 的条件须在每个所用的有缓冲内区都成立。若只取全带，可放宽为 $R^3(1+\sqrt U)/W=o(\log R)$。例如（VJ2）在 $\log(2+\beta)=o(R)$ 且 $J_4(8R)=O(\log R)$ 的临界支上满足这些条件，$R^3=o(W)$ 即可。若 $I$ 是两臂的时间区间，按 [WS507](../wilson-vertex-2026-12-21/Wilson_Vertex_20261221.md) 的斜率假设应用时需在斜率远离零的子区间上判定费用。全带 $|B|L\sim\log R$，又 $\mathsf C_B\preceq\beta\mathsf B_I$，这在此附加条件下把（494）的 $1/(3\pi^2)$ 提高到 $1/(2\pi^2)$。

**同一类试探的上限。** 若 $A-A_c\ge d>0$，则 $A^{(2)}-A_c^{(2)}\ge d^2M/N$。在（FSH8）的条件下，（FSH3）、（FSH5）–（FSH6）对任意非空 $B$ 给出
$$
 \frac{g_B^\top\mathsf D_B^{-1}g_B}{|B|L}
 =\frac{(A+A_c)^2}{2\pi^2(A^{(2)}-A_c^{(2)})}+o(1).
 \tag{FSH9}
$$
这是取 $L\to\infty$，并且每带误差 $o(L)$ 的版本。证明只需把 $\mathsf D_B/L$ 与常数矩阵比较，其误差在算子范数下为 $o(1)$，再对 $g_B/L$ 用逐坐标一致的（FSH5）。因此对该方向，任何确定系数的线性重组都只能从这一族检测中提取对数阶的平方投影，不会得到对数平方。此界不约束其他测试或真实条件方差的上端。若 $A-A_c$ 退化，不得用此上限。

## FSH.3　只控制单个方向时

若只知（VE10）的 $U_c$，不能用全行测试。取 [VD10–15](../wilson-vertex-2026-12-21/Vertex_diagonal.md) 的正则参数 $0<\delta\le1$ 和紧支核，内外半径改为本附录的 $r_i,s_i$。具体地，$Q_t$ 中的对数在 $|z|\le2r_i$ 时取 $L$，$4r_i\le |z|\le s_i/2$ 时取 $\log(s_i/\sqrt{z^\top A_t^{-1}z})$，$|z|\ge3s_i/4$ 时取零。两端同样按尺度光滑过渡。置
$$
 F_i^\delta=\int_0^1(1-t)Q_t\,dt,\qquad
 G_{i,j}=c_j\,2\Delta_0 F_i^\delta,\qquad
 \overline\Lambda_\delta=M^{-1}E\sum_x a_x\Lambda_\delta(h_x).
$$
内核仍线性，故散度仍支撑在相应输入带。由（VD13）得到精确源配对，$g_i=L\overline\Lambda_\delta+O_\delta(s_i^3(1+\sqrt{U_c})/W)$。（VD14）的能量误差仍为 $O_\delta(1)$。内过渡的 $L$ 倍线性部分被 $\Delta_0$ 消去，其余部分经 $k$ 次差分至多 $C_{\delta,k}r_i^{1-k}$，故 $G$ 在此处的梯度平方和有界。主环和外环照（VD14）。由于 $K_{cc}\preceq B_{\delta,c}$ 且 $a_x^2\le a_x$，取 $t_i=1$ 得
$$
 c^\top\mathsf C_B c\ge |B|L\overline\Lambda_\delta
      -C_\delta |B|-C_\delta s_B^3(1+\sqrt{U_c})/W.
 \tag{FSH10}
$$
在 $P_c=\beta c^\top\mathsf B_I c=O(\log R)$ 的方向上，由（502）有 $U_c=O(\log R)$。故 $L=\sqrt{\log R}$、$R^3=o(W)$ 时，先取格子下极限，再让 $\delta\downarrow0$ 并逼近区间，
$$
 \liminf \frac{c^\top\mathsf C_B c}{|B|L}\ge
   \frac{(v-u)^2}{3\pi^2}.
 \tag{FSH11}
$$
这里没有对任意方向都假设 $P_c$ 小。总体响应很大的方向未必对局部重抽敏感。

## FSH.4　纯纵向测试与幂次二择

对有正质量的偏振，使用另一种核可得到幂次下界。仍用相同的双门 $U$，但不预设 $U=O(\log R)$。固定 $16\le r\le R/4$，只重抽 $r\le|y-x|\le2r$ 带内的输入边，按（FSH1）记矩阵 $\mathsf C_{[r,2r]}$。取标量光滑缩放帽 $\vartheta$，在 $|z|\le5r/4$ 为一，在 $|z|\ge7r/4$ 为零。令 $\eta_j(z)=\vartheta(z)-\vartheta(z+\widehat j)$，取单个检测
$$
 G_j(z;h_x)=\eta_j(z)C(h_{x,c}),\qquad
 g=\langle X,Y\rangle,\qquad D=\|Y\|^2.
$$
则一致有
$$
 \begin{aligned}
 |g-8 A_c|&\le C r^3\sqrt{A_c U}/W^2,\\
 D&\le C A_c r^4/W^4+
 C r^2[U+(W^4+r+1)A_c]/\beta,\\
 g^2&\le D\,c^\top\mathsf C_{[r,2r]}c.
 \end{aligned}\tag{FSH12}
$$

第一式直接来自 Ward。以 $\xi_y=\vartheta(y-x)P_{y\leftarrow x}b$ 作紧支顶点旋转，根的每个正向槽都有 $M_{(x,i)}\xi=b$。将 $D_A\xi$ 替换成 $\eta_j(z)P_{y\leftarrow x}b$，每条边的误差至多 $C r W^{-2}|b|$，因为根门内相邻两条坐标路径只需 $O(r)$ 次交换。误差可能包括帽内的边，故平方求和后再开根为 $C r^3 W^{-2}|b|$。只要 $a_x>0$，所需 $T$ 的双门均为一。以 $C(h_{x,c})$ 配对，取三色求和，Cauchy 即得。第三式由条件投影直接给出。

第二式的要点是去掉单面二次型估计中粗糙的 $O(W^{-2})$ 线性误差。固定 $x,l$，在从 $x$ 出发的坐标路径标架，所有输入速度都是同一颜色 $v=a_x C(h_{x,c})^* b_l$ 乘 $\eta_j$。单面有向边沿各自测地线扰动，乘积可写成
$\exp(t u_1)\cdots\exp(t u_4)P$，其中各 $u_i$ 为带符号的速度经面前缀传输，反向时包括该逆边。非零边所在面的各链路距单位元至多 $Cr/W^2$，故
$$
 |u_i-\varepsilon_i\eta_i v|\le C r W^{-2}|\eta_i||v|.
$$
这里 $\varepsilon_i=\pm1$ 表示有向面符号，$\eta_i$ 为该正向边上的取值。因离散梯度绕面和为零，$|\sum_i u_i|^2\le C r^2 W^{-4}|v|^2\sum_i\eta_i^2$。再因四个参考颜色共线，$\sum_{i<j}|[u_i,u_j]|\le C r W^{-2}|v|^2\sum_i\eta_i^2$。乘积的二阶导数为 $( (\sum_i u_i)^2+\sum_{i<j}[u_i,u_j] )P$，括号项取实部还需乘 $|\operatorname{Im}P|\le C/W^2$。于是该面总费用至多 $Cr^2W^{-4}|v|^2\sum_i\eta_i^2$。求和用 $\sum\eta_j(z)^2\le Cr^2$，得到（FSH12）的物理项。

在散度恒等式中，交叉构型导数仅对两槽都在输入带中的边求和。门导数范数至多 $C\chi_x^2 q_x^5 W^2$，平方可提取 $a_x$。路径导数平方至多 $Cr$。对 $h_{x,c}$ 的导数只需 $T$ 在输入带上的双门费用，因为根槽不在带内。再用 $\sum\eta^2\le Cr^2$ 及 Ricci 的有界性即得构型项。第三项 $g^2$ 使用散度在整带外的条件均值为零，未要求带内链路条件独立。

若 $A_c\ge d>0$，则由（FSH12）和 $W^{20}=o(\beta)$，有
$$
 \boxed{\qquad
 U\ge c_d\frac{W^4}{r^6}
 \quad\text{或}\quad
 c^\top\mathsf C_{[r,2r]}c\ge c_d\frac{W^4}{r^4}.
 \qquad}\tag{FSH13}
$$
确实若第一项不足，$g$ 保持正下界，$D\le C r^4/W^4$。选取门内质量最大的坐标方向，则 $A_c\ge A/4$。在 $\log(2+\beta)=o(R)$ 下，用 [VJ2](../wilson-vertex-2026-12-21/Vertex_strip.md) 将 $U$ 换成真实时间差矩上界，对每个固定 $r\ge16$ 得
$$
 \boxed{\quad
 e_4^\top\mathsf J_I(8R)e_4+
         \operatorname{tr}\mathsf C_{[r,2r]}\ge c_{r,I}W^4 .
 \quad}\tag{FSH14}
$$
选 VJ 的外区稍窄于 $I$，起点与边时间差至多一格，不影响该式。若时间费用只有 $O(\log R)$，真实带外观测就不能以 $o(MW^4/\beta)$ 的均方误差预测所有内区彩色响应。此处**条件方差有 $\beta$ 因子**，不能把（FSH14）解读为时间费用已经达到 $W^4$。缺少对完整环带条件方差的独立上界。该环带容许跨壳颜色旋转，单边热重抽的 Poincaré 估计不能直接用于整带。

以上证明沿用（491）、（474）、（477）及所指附录的条件。没有将增长四维盒用于固定空间，也没有消除超低谱支或证明物理隙。
