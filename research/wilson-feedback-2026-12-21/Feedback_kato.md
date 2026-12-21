# 附录 FK　保留起点时间的局部方程和全臂下界

采用 [FB](Feedback_balance.md) 的 $J,A_i,n_j,M=M_m,D=D_m,G,w$ 及 [WS491](../wilson-vertex-2026-12-21/Wilson_Vertex_20261221.md) 的增长格指定源条件。以 $\mathsf T=\min(\beta^{1/4},m,N_1,N_2,N_3)$，另假设
$$
 \log(2+\beta)=\mathsf T^{o(1)} .
$$
例如 $\mathsf T\ge\beta^\gamma$、$\gamma>0$ 足够。以下证明
$$
 \boxed{\quad
 \liminf\frac{\beta}{\log\mathsf T}
       \min_{\mathbf1^\top x=1}\mathscr S(x)>0 .
 \quad}\tag{FK1}
$$
不要求全臂最优权 $w$ 光滑，不要求 $A_i/m$ 逐点有界。常数不追求最优。短臂、真实后验、体积顺序和（474）保持不变。取 $0<8\eta<\lambda<1$ 并在（474）用半径 $L=\lfloor\mathsf T^\lambda\rfloor$，若已给某个 $\lambda$ 可减少 $\eta$。

由（FB5）只需估计 $w$。令 $\phi_e=\sum_{i\le j_e}w_i$，求和限于 $J$。只看 $\beta\mathscr S(w)\le\log\mathsf T$ 的格子，否则所求已有。由（FB2），
$$
 M^{-1}E\sum_{e,f} m^2(\phi_e-\phi_f)^2\|T_{ef}\|_{\rm HS}^2
 \le 2\log\mathsf T,\qquad T_{ef}=\nabla_f h_e .
 \tag{FK2}
$$

## FK.1　找到低密度且有响应的时间集合

以折叠时间 $j$ 计，$n$ 在定义域外延零。定义
$$
 \mathfrak M_r(t)=\sup_{I\ni t,\,|I|\ge r}
      \frac m{|I|}\sum_{j\in I}n_j
$$
其中 $I$ 是整数区间。将 $I$ 扩到包含 $t'$，即知 $\mathfrak M_r(t)\le (1+|t-t'|/r)\mathfrak M_r(t')$。令 $\rho_r^K(t)$ 在 $\mathfrak M_r\le K$ 时为一，在 $\ge2K$ 时为零，中间线性过渡。其一步差分至多 $C/r$。另有
$|\{\mathfrak M_1>K\}|\le 3m\sum n_j/K$，因可按长度递减贪心选不交见证区间，所选三倍区间覆盖全部。

取非负固定光滑帽 $0\le\eta_0\le1$ 支撑紧含于 $(a,1)$，积分正。选 $K$ 固定充分大，使对任意 $r\ge1$，$m^{-1}\sum_t\eta_0(t/m)\rho_r^K(t)\ge c_0>0$。给定有限正整数 $J_0$，用
$$
 W_j=\lfloor\mathsf T^{\eta/10^{j-1}}\rfloor,\qquad 1\le j\le J_0 .
$$
对任一 $W=W_j$，用 [WS475–479](../wilson-ward-2026-12-21/Wilson_Ward_20261221.md) 的门 $q_x$ 和 $\varepsilon=W^{-4}$，取 $\psi(t/m)=\eta_0(t/m)\rho_{W^8}^K(t)$，线性插值。则
$$
 M^{-1}E\sum_{x,i}\psi(j_x/m)^2 q_x^6 |h_{x,i}|^2\ge c_0^2-o(1) .
 \tag{FK3}
$$
这里 $j_x$ 是顶点的折叠层号。具体核对变化速率如下。用（475）中的最短路时间 $s_e$。在（474）作用受控的盒中 $|s_e-j_e|\le C W^5$，由活动半径之和即得。在（478）保留远端读数，舍去非负的 $\sigma$ 项。实际层差乘上 $m$ 后，过渡导数 $\psi$ 相对该面根的偏差至多 $C(1+W^5)(m^{-1}+W^{-8})=o(1)$。也就是说误差乘在 $s_e-s_f$ 上，仍按（476）保留原层差的界与带符号的三项合并，不能假设每面实际跳跃为一。输入层间隔和末端常值不变。其余误差仍为（478）–（479）的 $O(W^{10}/\beta)+o(1)$，例外盒付多项式乘 $e^{-c\beta}$。比较电面时取（477）的固定较宽帽，无须对 $\psi$ 求构型导数。支付的空间好根上 $q_x=1$，得到（FK3）。常数 $c_0$ 与 $J_0$ 无关，取定有限层数再放大格子。

置 $\chi(t)=\psi(t/m)\rho_W^{2K}(t)$，$\alpha_x=\chi(j_x)^2 q_x^6$。在（FK3）中改用 $\chi$ 的损失只在
$$
 \mathfrak M_{W^8}(t)\le 2K < \mathfrak M_W(t)
$$
的层出现。由于相邻半径满足 $W_{j+1}^8<W_j$，这些事件关于 $j$ 不交。按顶点时间加权的总损失至多 $N/M$。故先取足够大的固定 $J_0$，每格可选一层 $W$ 使
$$
 M^{-1}E\sum_{x,i}\alpha_x |h_{x,i}|^2\ge c_0^2/2 .
 \tag{FK4}
$$
在 $\chi$ 支撑上 $\mathfrak M_W\le4K$，且 $\chi$ 一步差分至多 $C/W$。以下 $\log\mathsf T=O(\log W)$，$\log\beta=o(W^p)$ 对每个固定 $p>0$ 成立。

在某一臂上将时间边朝内重定向，起点时间记 $t$，于是 $j_e=t$。对另一臂做相同处理。反向原边的取逆是等距变换，构型 Hessian 块的范数、水平性与源外方程保持。折叠层 $n_j$ 不变。可先在（FK3）只用其右侧实际付费的空间好根，这些根在两臂各自的朝内标架均有 $q_x=1$，因为（479）有 $4W$ 缓冲。故按朝内约定求和仍得到（FK4），取贡献较大的一臂，右侧改为 $c_0^2/4$。以下仅计此臂。

令 $u_t^2=M^{-1}E\sum_{x:\,x_4=t,i}\alpha_x |h_{x,i}|^2$。按（477）对 $\chi q^3 h$ 的物理平行性及反三角不等式，有
$$
 \sum_t u_t^2\le C,\qquad
 \sum_t|u_{t+1}-u_t|^2\le C/W^2 .
$$
（477）的乘子证明只用物理一步差分 $O(1/W)$、构型门导数及支撑余量，在此仍适用。把时间分成长度 $W$ 的不交块。每个触及 $\chi$ 支撑的块内，$\mathfrak M_1(t)>K'$ 的点至多 $C K W/K'$ 个，$K'\gg K$。确实长至少 $W$ 的见证区间可延至该块中某个支撑点而长度至多加倍，故不可能。短区间落在三倍块内，应用上述弱型估计即可。每块 $B$ 上由望远镜
$$
 W\max_B u_t^2\le C\sum_B u_t^2+CW^2\sum_{t,t+1\in B}|u_{t+1}-u_t|^2 .
$$
选定足够大的 $K'$ 后，保留的集合 $E_*=\{t:\mathfrak M_1(t)\le K'\}$ 满足
$$
 \sum_{t\in E_*}u_t^2\ge c_0^2/8 .
 \tag{FK5}
$$
**不能在（477）或（VE6）中直接微分 $E_*$ 的指示。** 下文一直到最后一次配对才使用该指示。
## FK.2　窄条上的两槽费用

取 $r=\lfloor W/100\rfloor$，$\ell=\lfloor W^{1/4}\rfloor$。在 $\chi$ 支撑的 $2W$ 时间邻域内 $\mathfrak M_W\le12K$。对位于此邻域、层差为 $s\ne0$ 的两根边，由（FB6）对两层间的 $|s|$ 个跳跃求和，必要时将其及前一层延至长度 $W$，得到
$$
 m|\phi_e-\phi_f|
 \ \ge\ \frac{c |s|^2}{\max(W,|s|+1)} .
 \tag{FK6}
$$
这一步只需一端在该邻域、另一端仍在同一臂内区。故 $|s|\ge\ell$ 的这部分无权费用 $M^{-1}E\sum\|T_{ef}\|^2$ 至多 $CW\log W$，因为 $(W/\ell^2)^2=O(W)$。

对 $\chi(t)\ne0$ 的根 $x$，用 [VE4](../wilson-vertex-2026-12-21/Vertex_equation.md) 的宽门 $Q_x$。以下需控制
$$
 U=M^{-1} E\sum_{\substack{x,y\text{ 在该臂},\,i,j\\
             {\rm dist}(x_4,\operatorname{supp}\chi)\le r+5,\ |y-x|_\infty\le 2r+6}}
    Q_x^4 Q_y^4\|T_{(x,i),(y,j)}\|^2 .
$$
则
$$
 \boxed{\quad U\le C W\log W .\quad}\tag{FK7}
$$
给出窄条证明以避免把单步宽度结论直接当成增长宽度。取 [VJ.3](../wilson-vertex-2026-12-21/Vertex_strip.md) 的 $\widetilde q_x$，在 $Q_x>0$ 时为一，非零时附近固定半径的面偏差 $|1-P|\le C W^{-2}$。取时间函数 $\eta(t)$ 在距 $\operatorname{supp}\chi$ 不超过 $W/4$ 处为一，距其超过 $W/2$ 时为零，线性相接。定义
$$
 \xi_{ef}=\eta(x_4)\eta(y_4)\widetilde q_x\widetilde q_y,\qquad
 w'_{ef}=\xi_{ef}^{\,p}\,\vartheta((x_4-y_4)/\ell),
$$
$\vartheta$ 在 $[-2,2]$ 为一、在 $[-3,3]$ 外为零，固定 Lipschitz。此处 $w'$ 仅为证明用门。令 $Z=w'T$，按物理格二次型有
$$
 \langle Z,\mathcal A Z+Z\mathcal A\rangle_{\rm lat}
 \ge c\ell^{-2}\|Z\|_{\rm lat}^2 .
$$
确实 $K+DD^*$ 在该支撑与协变全格 Laplacian 的型差为 $O(W^{-2})$ 乘平方范数。只保留第一槽时间方向，固定第二槽及第一槽空间坐标，支撑沿时间长至多 $6\ell+1$。沿线平移统一颜色，零边值望远镜给 $c/\ell^2$，足以吸收型差。

与 VJ4 同样，$\xi$ 的物理邻差和 $\beta^{-1/2}|d\xi|$ 至多 $C/W$。取 $p=\lfloor c_*W/\ell\rfloor$，$c_*>0$ 足够小。按 $\xi_\alpha\ge1/2$ 与否分段，对相邻边对 $\alpha,\alpha'$ 得
$$
 |(\xi_\alpha)^p-(\xi_{\alpha'})^p|^2+
 \beta^{-1}|d(\xi_\alpha^p)|^2
 \le \epsilon\ell^{-2}\xi_\alpha^{2p}+C_\epsilon e^{-c'W/\ell}.
$$
大值段用 $(1+C/W)^p=O(1)$，小值段用 $(1/2+C/W)^{p-1}$。乘上 $\vartheta$ 后右边首项相应换为 $\epsilon\ell^{-2}(w'_\alpha)^2$，并多出 $C\ell^{-2}$ 乘仅在 $|s|\ge\ell$ 的过渡指示。上述邻差仅在 $\eta$ 支撑的有界邻域计数。

在（VE2）中测试 $(w')^2T$，按 VJ.3 的对称分部，构型导数主项和曲率低阶项非负，$\epsilon$ 项被缺口吸收，指数余量至多 $C\beta e^{-c'W/\ell}M=o(M)$。源平方和至多 $CM$。结合（FK6）得
$$
 c\ell^{-2}\|Z\|^2
 \le C\sqrt M\|Z\|+ C\ell^{-2} MW\log W+o(M).
$$
因 $\ell^4\le W$，得到（FK7）。不需要对窄条外任一 $A_i$ 作逐点上界。

## FK.3　保留起点时间，再作标量比较

沿 [VE5](../wilson-vertex-2026-12-21/Vertex_equation.md) 和 [WS496](../wilson-vertex-2026-12-21/Wilson_Vertex_20261221.md) 定义 $M(t,z)$ 及 $B(t,z)$。这里 $M(t,z)$ 与归一化数 $M$ 用参数区分。具体为
$$
 \begin{aligned}
 M_{ij,k}(t,z)
  &=M^{-1}E\sum_{x:\,x_4=t}\alpha_x
        (T_{(x,i),(x+z,j)}P_{x+z\leftarrow x})\otimes h_{x,k},\\
 B_{ij,k}(t,z)
  &=M^{-1}E\sum_{x:\,x_4=t}\alpha_x
        \mathcal B_{ij}(z;h_x)\otimes h_{x,k}.
 \end{aligned}
$$
第一行的 $P$ 是固定坐标路径的颜色平移。两式在时间支撑外置零。$\mathcal B$ 用起点相位，$2\Delta_z\mathcal B=V$ 为平坦完成源。定义正算子
$$
 (\mathfrak L F)(t,z)
  =\sum_{k=1}^4\sum_{\delta=\pm1}
   \big[2F(t,z)-F(t+\delta\mathbf1_{k=4},z-\delta\widehat k)
                       -F(t,z+\delta\widehat k)\big].
$$
首先有
$$
 \left\|\sum_t |\mathfrak L(M-B)(t,z)|\right\|_{\ell^2_z(B_r)}
 \le C(1+\sqrt U)/W .
 \tag{FK8}
$$
这里和下文绝对值是对有限张量指标的欧氏范数。证明细列保留 $t$ 后的误差。对任意确定性三色测试 $F(t,z)$，设 $\sum_z\sup_t|F(t,z)|^2\le1$，位移支撑在 $B_r$。因内部规范不变性，先在三个自由颜色上联合做 Haar 投影，范数不增。用（VE2）的两槽方程与 $\alpha_x h_{x,k}$、测试和颜色运输的乘积配对。两槽的邻接项在平坦系数下分别使 $(t,z)$ 变成上式的两个平移参数，**不替换相邻时间的测试值**。起点移动时只替换搬回的 $\alpha_x h_{x,k}$，一步差分的平方和期望为 $O(M/W^2)$。每项误差均以 $\sup_t|F(t,z)|$ 控制。

* 坐标路径因端点移动一步所需换序数为 $O(1+r)$。由（VE5）附近的几何计算，平移系数误差至多 $C(1+r)/W^2$，求和后为 $C\sqrt U/W$。起点配对色的差分用上面的均方界，乘 $T$ 后也为 $C\sqrt U/W$。凡配对门或一步移位的门非零，所用近邻宽门均为一。
* 以 $\alpha_x T_{ef}$ 在所读位移上测（VE2），得到（VE7）左侧至多 $C(1+U)$，因为只作构型分部，时间帽的确定性变化不引起新导数。$\mathscr L/\beta$ 项一次分部后，测试系数的构型导数由（VE8）支付。具体地提取 $\chi q^3$ 后，余下平方和至多 $C[\|\nabla(\chi q^3 h)\|^2+(W^4+r+1)N]\le C\beta M/W^2$。所以误差 $C(1+\sqrt U)/W$。其余低阶系数为 $O(\beta^{-1}+m^{-2})$。
* 局部源只读固定邻域，替换链路及邻居标记合计误差 $O(1/W)$。所得平坦源为 $2\Delta_z B(t,z)$。要换成 $\mathfrak L B$，只需计配对二阶矩 $M^{-1} E\sum_{x:\,x_4=t}\alpha_x h_{x,i}\otimes h_{x,k}$ 的时间移位。其 $\ell^1_t$ 差分至多 $C/W$，因为可逐项搬运时间相邻的两个颜色，在联合 Haar 投影下使用 $\chi q^3 h$ 的一步差分与 Cauchy。乘上 $\mathcal B$ 的确定性线性系数后，$\ell^2_z$ 范数有界，远场按 $|z|^{-3}$ 衰减。

这些估计对全部测试取上确界正是（FK8）的混合范数。尤其没有把逐层上界乘上时间层数。
令 $a(z)=\sum_t |(M-B)(t,z)|$，$b(z)=\sum_t|\mathfrak L(M-B)(t,z)|$。向量的离散三角不等式在每一点给
$\mathfrak L|M-B|\le|\mathfrak L(M-B)|$。对 $t$ 求和，平移消失，得到
$$
 2\Delta_z a\le b,\qquad
 \|b\|_{2,B_r}\le C(1+\sqrt U)/W,\qquad
 \|a\|_{2,B_r}\le C(1+\sqrt U).
$$
末式对每个 $z$ 先对 $x$ 和后验作 Cauchy，求和用（FK7）。$B$ 项直接用平坦核平方可和。取四维正格 Laplacian 基本解 $G_0$，如 [VJ.4](../wilson-vertex-2026-12-21/Vertex_strip.md) 有 $|G_0(z)|\le C/(1+|z|)^2$ 且一阶差分为 $O((1+|z|)^{-3})$。其非负性也可将乘子先改为 $(\lambda+\Delta_z)^{-1}$ 的正随机游走级数，再令 $\lambda\downarrow0$ 用 Fourier 支配收敛。对 $|z_0|_\infty\le r/4$ 取以 $z_0$ 为中心的非负截断核 $\Psi$，乘半径 $r/2$ 的光滑帽。则 $\Delta\Psi=\delta_{z_0}+O(r^{-4})\mathbf1_{B_r}$，$\|\Psi\|_2\le C\sqrt{\log r}$。将它与上式分部即得
$$
 \boxed{\quad
 \sup_{|z|_\infty\le r/4} \sum_t |(M-B)(t,z)|
 \le C\left(r^{-2}(1+\sqrt U)+
            \sqrt{\log r}\,(1+\sqrt U)/W\right)
 \le C\frac{\log W}{\sqrt W}.
 \quad}\tag{FK9}
$$
此处仅在相对位移上使用四维 Green 函数。正因为先保留真实时间再用范数不等式，最后可以对任意起点时间子集使用同一结论。

## FK.4　对低密度根读出时间矩

取 $R_*=\lfloor W^{1/10}\rfloor$。在（FK9）中只对 $t\in E_*$ 求和，再与 $z_4^2\mathcal B_{ij}(z;\cdot)$ 的确定性线性系数配对，位移限于 $B_{R_*}$。总误差至多
$$
 C\frac{\log W}{\sqrt W}\sum_{|z|_\infty\le R_*}
            \frac{|z|^2}{(1+|z|)^3}
 \le C R_*^3\frac{\log W}{\sqrt W}=o(1).
$$
由（FK5）及 [VS7](../wilson-vertex-2026-12-21/Vertex_symbol.md) 的全轴对时间矩，
$$
 L_*=\frac1M E\sum_{x:\,x_4\in E_*}\alpha_x
 \sum_{i,j,\,z\in B_{R_*}}z_4^2
       \|\mathcal B_{ij}(z;h_x)\|^2\ \ge\ c\log W .
$$
有序起点与中点产生的差为有界项。用（FK9）得到 $L_*$ 中一份核可替换为 $T_{(x,i),(x+z,j)}P_{x+z\leftarrow x}$，误差 $o(1)$。此时 $x_4\in E_*$，对任何非零 $z_4$，在（FB6）只需取两层间的跳跃和前一层，故 $m|\phi_e-\phi_f|\ge c |z_4|/K'$。两槽均在同一臂的源外，$\alpha_x\le1$。由 Cauchy 和（FB2），
$$
 L_*\le C K'\sqrt{2\beta\mathscr S(w)}\sqrt{L_*}+o(1).
$$
于是 $\beta\mathscr S(w)\ge c\log W\ge c'\log\mathsf T$，证明（FK1）。$J_0$ 可以很大，故这里只给正系数，不能从这个论证读出（507）那样的显式系数。

所得为所有确定性折叠时间乘子的**共同**下界，特别允许逐格优化。它没有处理任意依赖构型的校正场，未放大到正比例的总预算，也没有将各个 $W_j$ 的对数费用叠加。跨尺度不交性只用于选一个尺度。
## FK.5　直接转给投影后的剩余

在上述证明中，$w$ 的唯一用途是用（FB6）控制任一子区间的累计跃迁。任意 $x_i\ge A_i^{-1}$ 亦满足同一估计。只需将（FK2）的输入改成 $\beta x^\top C x\le\log\mathsf T$，其中 $C$ 为（FB1）的外微分 Gram 矩阵。最终 Cauchy 直接使用 $x^\top C x$，无需 $\sum_i x_i=1$。于是
$$
 \liminf\frac{\beta}{\log\mathsf T}
       \inf_{x_i\ge A_i^{-1}}x^\top C x>0 .
 \tag{FK10}
$$
因 $C$ 的各项非负，下确界在 $x_i=A_i^{-1}$ 取到。特别对任何归一化正的对角投影量 $P_i$ 满足
$\operatorname{diag}(A-P)\succeq C$，有
$$
 \sum_i\left(P_i^{-1}-A_i^{-1}\right)
 \ge \sum_i\frac{A_i-P_i}{A_i^2}
 \ge c\,\frac{\log\mathsf T}{\beta}.
 \tag{FK11}
$$
这只用同一个后验和同一条臂内的外微分平方，无须假设投影后还有独立正余量。注意 $A_i$ 的单位是实际跳跃面型除以 $D$，投影量也要用同一单位。
