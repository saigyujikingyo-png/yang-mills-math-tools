# 附录 HC　有限温度怎样改变规范旋转容量

以下仅用 [HF](../wilson-filling-2026-12-21/Schur_Hessian.md) 的源外方程、（HF1）、（HF9）中的内部规范变换和真实积 Haar 上的 Wilson 密度。主结论是当 $m,\beta\to\infty$、$B$ 固定，只要有一条增长空间轴，（HF10）的**逐行规范旋转**即便完全优化，再按真实响应加权，所能强制的费用也为 $o(\beta N)$。这里 $N=\|h\|^2$。本结论没有给实际 Hessian 费用提供上界。它刻画这一组恒等式单独能说明多少。

## HC.1　先明确估计方向

取（HF8）的内区输出 $E_0$。用 $x_e$ 表示有向边起点，$n_e$ 是原格时间，距离 $r_{ef}$ 是起点间的最大坐标距离，周期轴用短路。考察 $B\ge1$ 的两组权

$$
 w^{\rm t}_{ef}=B^2+(n_e-n_f)^2,\qquad
 w^{\rm r}_{ef}=B^2+\min(r_{ef},m)^2 .
 \tag{HC1}
$$

两者均有 $E\sum_{e\in E_0,f}w_{ef}\|\nabla_f h_e\|^2\le C(B^2+1)\beta N$。无权部分用内区光滑截断和 $q_\sigma(h,\chi^2h)=0$，参见（HF5）之前的内区估计。时间权用（HF8）。径向权可这样补足空间项。把每一周期轴 $i$ 的坐标映到半径 $N_i/(2\pi)$ 的圆，连同原时间坐标得到 $F_e\in\mathbb R^7$，则 $|F_e-F_f|\asymp r_{ef}$。在（HF1）舍去远端信号项，对确定性乘子 $\chi(t_e)\exp(i k\cdot F_e/m)$ 的实、虚部分别使用并相加，再按标准高斯 $k$ 积分。这里 $\chi=1$ 于 $E_0$，$0\le\chi\le1$，支撑与源相隔固定比例距离。平方差的积分为

$$
 (\chi_e-\chi_f)^2+2\chi_e\chi_f(1-e^{-|F_e-F_f|^2/(2m^2)}).
$$

共面边上它至多 $C/m^2$，当 $e\in E_0$ 时至少 $c\min(r_{ef}/m,1)^2$。该高斯仅用于确定性测试的平均。

固定构型和根，$W_e=\operatorname{diag}_f(w_{ef})$，$D=D_A$，$M=(M_A)_e$，$J_h b=[b,h_e]$。内顶点色向量在端片取零。$D$ 单射，$M$ 满射。定义

$$
 G_e=D^*W_e^{-1}D,\qquad
 \Gamma_e^{-1}=MG_e^{-1}M^*,\qquad
 \mathcal P_e(w)=\inf_{T D=J_hM}\sum_f w_{ef}\|T_f\|_{\rm HS}^2
 =\operatorname{Tr}(J_h\Gamma_e^{-1}J_h^*).
 \tag{HC2}
$$

第二式等价于（HF9）的容量，最后等号由 $T_0=J_hMG_e^{-1}D^*W_e^{-1}$ 与所有满足 $T'D=0$ 的行加权正交得到。取 $\Gamma_e$ 的本征值 $0<\gamma_1\le\gamma_2\le\gamma_3$。由 $J_h^*J_h=4(|h_e|^2 I-h_e h_e^*)$，

$$
 \frac{4|h_e|^2}{\gamma_2}
 \le\mathcal P_e(w)\le \frac{8|h_e|^2}{\gamma_1},\qquad
 \sum_f w_{ef}\|\nabla_f h_e\|_{\rm HS}^2
 =\mathcal P_e(w)+\sum_f w_{ef}\|\nabla_f h_e-(T_0)_f\|_{\rm HS}^2 .
 \tag{HC3}
$$

故须控制的是逆容量。不同输出行的极小解未必拼成对称 Hessian。下文对 $\mathcal P_e$ 的上界允许任意一行使用全部内顶点规范旋转，也允许依赖构型的旋转。若将权拆成若干正子权且总和不超过 $w$，分别极小化再相加至多为 $\mathcal P_e(w)$，这是把同一个 $T_0$ 代入每一项的直接后果。

## HC.2　三张真实基本面的颜色约束

在每个内部点 $z$ 取从它出发的三个空间方格，沿有向坐标对 $(1,2),(-1,3),(-2,-3)$ 行走。三方格的边互异，周期至少四即可。把环运输按（HF9）顺序写成同基点单位四元数 $P_i$，记 $q_i=\operatorname{Im}P_i$，$i=1,2,3$。令

$$
 a_z=\min_{|v|=1}\sum_i |q_i\times v|^2 .
$$

沿环逐边累加并使用 $|(1-\operatorname{Ad}_{P_i})v|=2|q_i\times v|$，有

$$
 a_z |\xi_z|^2\le C\sum_{f\in\mathcal L_z}|(D\xi)_f|^2 ,
 \tag{HC4}
$$

其中 $\mathcal L_z$ 是三方格的边并集，反向边按正向计。为处理几乎共轴的情况，令 $n_j=q_j/|q_j|$，零点处任取固定单位向量，$s_j=\sum_{i\ne j}|q_i\times n_j|^2$。取 $|q_j|$ 最大的下标。对任意单位向量 $v$，两正交投影之差 $vv^* - n_j n_j^*$ 的算子范数为 $|v\times n_j|$，故

$$
 s_j\le 2\sum_{i\ne j}|q_i\times v|^2+4|q_j\times v|^2,
 \qquad a_z^{-1}\le4\sum_{j=1}^3 s_j^{-1}.
 \tag{HC5}
$$

全零情形右侧为无穷。此处只用最大下标证明逐点不等式，下步对全部三项积分，避免对随构型变化的最大下标求导。

**真实后验的 Hardy 估计。** 对任意输出 $e$，

$$
 E\frac{|h_e|^2}{a_z}\le C\left((1+\beta)E|h_e|^2
       +\sum_{f\in\mathcal L_z}E\|\nabla_f h_e\|_{\rm HS}^2\right).
 \tag{HC6}
$$

确实，固定 $j$，除另两面各选的一根边外，冻结其余链路。这两根变量到相应 $P_i$ 的映射是两个单位三球的等距变换，$n_j$ 固定。记 $s=s_j$。用 $\Delta=\operatorname{div}\nabla$ 在该乘积三球上有 $\Delta s=8-8s$，$|\nabla s|^2\le4s$，因为每个球上只用两个正交坐标的平方。取 $Z=\nabla s/(s+\varepsilon)$，则 $\operatorname{div}Z\ge4/(s+\varepsilon)-8$，$|Z|^2\le4/(s+\varepsilon)$。以 $u^2$ 积分并分部，吸收交叉项，得到

$$
 \int u^2/s\le 4\int u^2+\int|\nabla u|^2 .
$$

积分为未加权的 Haar 积分，先在 $\varepsilon>0$ 下操作后取单调极限。代入 $u=|h_e|\sqrt\rho$，其中 $\rho\propto e^{\beta W}$ 保持完整原后验。分部给出

$$
 \int|\nabla u|^2
 =\int\rho\left(|\nabla|h_e||^2-\tfrac\beta2(\Delta W)|h_e|^2
              -\tfrac{\beta^2}4 |\nabla W|^2|h_e|^2\right).
$$

此处只在选定的两根边求导，$|\Delta W|\le36$，因为每边至多六面，每个单边坐标的球面本征值为 3。用 $|\nabla|h_e||\le|\nabla h_e|$，零点可正则化，再积分其余链路即得（HC6）。此步没有把不同面当成独立 Wilson 样本。$a_z=0$ 是 Haar 零测集，由同一估计取单位测试也可见。

## HC.3　从一点到许多曲率锚点

先在过根起点的 $d$ 维坐标切片中工作。取整数 $R\ge 2$，只用到半径 $2R+2$ 的邻域，并要求该切片在所取轴上无绕行且与端片隔开两格以上。若切片只选空间轴，同一时间层的另外短轴可按周期使用。以 $W(r)$ 为非减、满足 $W(2r)\le4 W(r)$ 的上界，使切片中半径 $r$ 内的边及所用小环边的权不超过 $C W(1+r)$。取 $W(1)\ge B^2$。对应于时间权在纯空间切片上用 $W(r)=B^2$，对应径向权用 $W(r)=B^2+r^2$。定义

$$
 S_d(W,R)=\sum_{l=1}^{2R+2} W(l)l^{1-d}.
$$

对任一满足 $|M\xi|=1$ 的试探，记 $\mathcal E=\sum_f|(D\xi)_f|^2/w_{ef}$，$u(z)=|\xi_z|$。根两端的偏差使 $1\le u(x_e)+B\sqrt{\mathcal E}/2$。对任一 $1\le r\le R$，记 $A_r=\{z:r\le|z-x_e|_\infty<2r\}$ 为切片壳，均值用上横线表示，则

$$
 |u(x_e)-\overline u_{A_r}|^2
 \le C S_d(W,R)\,\mathcal E.
 \tag{HC7}
$$

可在格上直接证明。平移根至零，取 $z$ 在 $A_r$ 均匀，$n=|z|_\infty$。依次连接 $\lfloor l z/n\rfloor$ 和 $\lfloor (l+1)z/n\rfloor$，按固定顺序走各坐标，每次至多 $d$ 步。第 $l$ 段的所有点都在半径 $l$ 与 $l+1$ 之间，因为至少一个饱和坐标等于 $\pm l$ 或 $\pm(l+1)$。通过任意固定边的概率至多 $C(1+l)^{1-d}$。确实，给定 $n$、饱和坐标及符号，若该段经过指定边，则其余 $d-1$ 个终点坐标各有至多 $Cn/(l+1)$ 个可能值。计数再对 $n$ 求和并除以 $|A_r|\asymp r^d$ 即得。每条边只能在至多两个段号出现。以 $|u(z)-u(z')|\le |(D\xi)_{zz'}|$ 逐边求和，按通过概率加权，用 Cauchy 不等式。半径 $l$ 附近至多 $C(1+l)^{d-1}$ 条边，故加权通过概率平方和至多 $C S_d(W,R)$，证明（HC7）。

令 $\mathcal E_r$ 为接触 $A_r$ 所用三面边并集的部分费用，每根边只计一次。由（HC4）、每边重数有界及 Cauchy 不等式，

$$
 (\overline u_{A_r})^2
 \le C \frac{W(r)}{r^d}\,\overline{a^{-1}}_{A_r}\,\mathcal E_r .
$$

对 $r=1,2,4,\ldots\le R$ 给定确定性概率权 $p_r$。各 $\mathcal E_r$ 总和至多 $C\mathcal E$，因为单位环只跨有界个二进壳。对 $\sum_r p_r \overline u_{A_r}$ 再用一次 Cauchy 不等式，并用（HC7）控制与根之差，对所有 $|M\xi|=1$ 求极小即得

$$
 \boxed{\quad
 \gamma_1^{-1}\le C\left[
 S_d(W,R)+\sum_r p_r^2\frac{W(r)}{r^d}\,\overline{a^{-1}}_{A_r}
 \right].\quad}
 \tag{HC8}
$$

所有常数只用到格的维数和上述权比较。锚点和根不必统计独立。

## HC.4　按真实响应求和

令 $\mathcal R(w)=E\sum_{e\in E_0}|h_e|^2/\gamma_1(e,w)$。把（HC8）乘 $|h_e|^2$ 后用（HC6）。对于每个壳的导数项，逐输出求和前即可用全部输入的平方和控制，毋需计体积。由源外内区估计 $E\sum_{e\in E_0,f}\|\nabla_f h_e\|^2\le C\beta N$，取 $\beta\ge1$ 和 $p_r$ 正比于 $r^d/W(r)$，得到

$$
 \boxed{\quad
 \frac{E\sum_{e\in E_0}\mathcal P_e(w)}{\beta N}
 \le \frac{8\mathcal R(w)}{\beta N}
 \le C\left[
 \frac{S_d(W,R)}{\beta}+
 \left(\sum_{\substack{r=2^j\le R\\j\ge0}}\frac{r^d}{W(r)}\right)^{-1}
 \right].\quad}
 \tag{HC9}
$$

要求 $N>0$。$C$ 允许依赖固定内区的缓冲，与体积、$R,\beta,B$ 无关。对任意固定 $B$ 及至少一条增长空间轴，取可嵌入的 $R\to\infty$ 且 $R\le\beta^{1/3}$ 就足以使两种权的右侧趋零。下面列出更详细的量级。

**原时间权。** 只在 $k$ 条增长空间轴上走路径，$d=k$，$W=B^2$。此时（HC9）右边至多

$$
 CB^2\left[\frac{F_k(R)}{\beta}+\frac1{R^k}\right],
 \qquad (F_1,F_2,F_3)=(R,\log(2R),1).
 \tag{HC10}
$$

即便只有一条轴增长也成立。若三轴均能嵌入 $R\asymp\sqrt\beta$，则为 $O(B^2/\beta)$。

**径向权。** 取时间轴和 $k$ 条增长空间轴，$d=k+1$，$W(r)=B^2+r^2$。当 $R\ge 2B$ 时（HC9）的右边至多下表各式的常数倍。

| $d$ | 上界 |
|---|---|
| $1$ | $(B^2R+R^3)/\beta+B$ |
| $2$ | $(B^2\log(2R)+R^2)/\beta+1/\log(2R/B)$ |
| $3$ | $(B^2+R)/\beta+1/R$ |
| $4$ | $(B^2+\log(2R))/\beta+1/R^2$ |

$d=2$ 的衰减需要合并多个壳。只用最后一壳会损失对数。$d=4$ 时若能嵌入 $R\asymp\sqrt\beta$，则即使使用径向权，按真实响应计的可强制费用也至多为 $O((B^2+\log(2+\beta))/\beta)$ 倍的预算。局部颜色不共轴限制了低能规范旋转，因而降低了这种旋转所能强制的导数费用。$d=1$ 的表项没有给出衰减，不覆盖固定空间的排除问题。

若 $\beta N/(m^2D_m)$ 一致有界，则两种权下 $E\sum_{e\in E_0}\mathcal P_e(w)/(m^2D_m)\to0$，仍假设至少一条增长空间轴并先固定 $B$。这也覆盖（HF11）中另乘 $0\le C_e^2\le1$ 的情形。允许 $B$ 增长时应直接使用（HC9）并另核算（HF5）乘 $B^2$ 的误差。

## HC.5　无温度输入的对照

对原时间权，本身还有一项任意构型成立的上界。设 $V=\prod_iN_i$，令

$$
 G_3=\frac1V\sum_{k\ne0}\left(4\sum_{i=1}^3\sin^2(\pi k_i/N_i)\right)^{-1}
$$

按三个空间周期求离散频率和。在根起点层，$|\xi|$ 与该层平均值之差的平方在根点至多为 $B^2G_3\mathcal E$，这是对去常数后的 Fourier 级数用 Cauchy 不等式。层平均值沿纵向差分，由端片为零及 $|d|\xi||\le|D\xi|$ 得该均值平方至多 $C(m^3+B^2m)\mathcal E/V$。与（HC7）前的根偏差合并，

$$
 \gamma_1^{-1}\le C\left[B^2(1+G_3)+(m^3+B^2m)/V\right].
 \tag{HC11}
$$

当 $N_i\asymp m$ 时，按频率到零的格距分壳有 $G_3\le C$。这个障碍连严格平坦的构型也存在。相反，径向权在严格平坦背景和 $N_i\asymp m$ 下有临界对数。在局部平行标架中取半径 $L\asymp m$ 内的试探 $\xi(z)=b(1-\log(1\vee |z-x_e|_\infty)/\log L)_+$，盒在自由区且嵌入，$|b|=1$。它在根两端恒为 $b$，逐壳费用至多 $C/(l\log^2 L)$，故 $1/\gamma_1\ge c\log L$。反向在时间为零的端片上选半径 $c'm$ 的三维目标块，其空间中心与根对齐，按（HC7）同样的直线方法连向根。第 $l$ 段通过一根指定边的概率至多 $C(1+l)^{-3}$，因为纵向长度固定为根到端片的距离，三个空间终点坐标各有至多 $Cm/(l+1)$ 个选择。端片值为零，故 $1/\gamma_1\le C(B^2+\log m)$。这说明将时间权和径向权混作一个电阻模型会误判临界尺度。

以上没有用（463）下的极限平坦替代真实有限格。先把 $U$ 置成严格平坦再取增长尺度，会丢掉（HC6）产生的锚定效应。
