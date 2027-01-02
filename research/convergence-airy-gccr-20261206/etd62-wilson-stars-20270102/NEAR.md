# NR · 真实 Wilson 场上单个顶点的规范旋转迫使单侧高谱尾发散

**PROVED-DRAFT，实际 Wilson 律的下界。** 对 [EX2](../etd61-wilson-response-20270102/EXTEND.md) 本身给反向检验。偶周期 $L^3\times h$ 各边至少 4，四维各向同性纯 SU(2)，完整 Gauss 迹。$m=3L^3$，沿用 [SP](../etd61-wilson-response-20270102/SPACE.md) 的共同标架，$Y=x+y$，$z=tY+\sqrt t G$。$C=\operatorname{Cov}(Y|z)$。可取 $A=C$，也可取 $A=\Pi(C-J_z/2)\Pi$，含 SP3 的完整伪逆版本。固定 $0<a<b<1$ 和 $K\ge0$。存在 $u=u(a,b,K)>0$、$c_*>0$，当 $\beta$ 充分大、$a\beta\le t\le b\beta$ 时有
$$
 \boxed{E\|(tA-KI)_+\|_F^2\ \ge c_* m t^{-12}e^{-(12-u)t}.} \tag{NR}
$$
若 $L=4h$，$\beta\to\infty$ 且 $\limsup\beta/\log h\le B<\infty$，则对任意固定 $0<c<1$ 且 $4Bc\le1$，**EX2 的积分对每个固定 K 都发散**。仅其正部平方判据失败，真实的远端均方影响 $g(t)$ 没有得到下界。下界来自局部规范自由度，即使同一顶点的噪声对远端毫无帮助也会出现。

## NR1 · 六张时间面一并缺面

在空间顶点 o 选与之相接的六条键，记作星形邻域 S。令 $d_l=1-x_l\cdot y_l=1-\operatorname{ReTr}U_{p(l)}/2$，其中 $p(l)$ 是跨切口的时间面。记 $D=\sum_{l\in S}d_l$。则 $\sum_{l\in S}|Y_l|^2=24-2D$。对 $0\le q<1$，
$$
 E e^{q\beta D}\le(1-q)^{-9}. \tag{1}
$$
这里只读本切口的先验。依据 [Wilson 反射正性](https://arxiv.org/pdf/1607.07126#page=41) 和 [CR3](../etd58-wilson-information-20270102/CORNER.md) 的方法，沿时间过被选跨步的中面和相对的另一中面切开环。删掉 S 上六张面的权，**保留两条切口的其余穿越面**。给定横穿两条切口的所有时间键。它们的端点两两不同，可在一侧用顶点变换把这些时间键同时化为单位，片内 Haar 变量相应换元。两半内的作用成为镜像。每个未删穿越面给 $e^{\beta f(UV^{-1})}$ 的正定核，其中 $f=\operatorname{ReTr}/2$，可由实四元数内积的张量幂展开得到。每个删去位置插入 $\chi_{n_l}(UV^{-1})$，是相应表示矩阵元的 Gram 核。乘积仍为正定核，故缺面律下 $E_{\rm hole}\prod_{l\in S}\chi_{n_l}\ge0$。共享顶点不妨碍这一步。

由 [TH1](../etd58-wilson-information-20270102/THIN.md) 的 SU(2) 展开，$e^{s f}/D_H(s)$ 中各特征标系数 $n I_n(s)/I_1(s)$ 非负非减，$D_H(s)=\int e^{s f}dU$，零处取极限。紧参数区间绝对收敛。于是这六处一起从 0 恢复到 s 后配分除以 $D_H(s)^6$ 非减。比较 $s=(1-q)\beta$ 与 $\beta$，再在 $e^{-s}D_H(s)$ 的 Haar 积分中用密度正比于 $\sqrt{d(2-d)}$ 和代换 $d\mapsto (1-q)d$，即得 (1)。单张任意方向的面同理有指数 $-3/2$。**没有**用六个单面矩的独立乘积。

## NR2 · 不投影时可直接看到障碍

在 S 上任取共同顶点旋转，先将负向边及其读数作四元数共轭，全部转成从 o 出发。转向是实正交的。旋转 $q\in S^3$ 将 $Y_l$ 换成 $qY_l$，不动星外变量。先验不变，给定读数及这个共同旋转的轨道后，q 的密度正比于
$$
 e^{q\cdot\eta},\qquad \eta=\sum_{l\in S} z_l\overline{Y_l}.
$$
可先在原场上独立乘入 Haar q 再条件化，故允许从任一真实代表计算。记 $E_0=\{|z_S|\le1\}$，这里用 24 维欧氏范数。则 $|\eta|\le\sqrt{24}$，条件 Haar 密度至少 $e^{-2\sqrt{24}}$。在给定轨道下指定键 e 的任一固定单位分量方差至少 $e^{-2\sqrt{24}}|Y_e|^2/4$，由各常数的平方误差取下确界。

条件在原场上，星读数相对于 Lebesgue 的密度是
$$
 (2\pi t)^{-12}\exp\left[-12t+tD+\sum_{l\in S}z_l\cdot Y_l-\frac{|z_S|^2}{2t}\right]. \tag{2}
$$
故 $P(E_0)\gtrsim t^{-12}e^{-12t}$。令 $b'=(1+b)/2$，对任何原场与星外读数所定的坏事件 H，由 (1) 和 Hölder，
$$
 E[e^{tD}\mathbf1_H]\le (1-b')^{-9}P(H)^{1-b/b'}. \tag{3}
$$
取 $H=\{|Y_e|<1\}$，其概率由单面界指数小。由 (2)–(3)，$P(H|E_0)=o(1)$。从而 $E[C_{ee}|E_0]$ 的最小特征值有正下界。先对 z 条件化用全方差，再对**读数事件** $E_0$ 平均。对 $x\mapsto(x-K)_+^2$ 作 Jensen，沿每根键取一个坐标，将相应正交方向求和得
$$
 E\|(tC-KI)_+\|_F^2\gtrsim m t^{-10} e^{-12t}.
$$
该论证也给 EX3 每种固定半径的近场绝对行和超限平方和同阶下界。它没有声称共同轨道的条件方差能逐样本下界未给轨道时的方差。

## NR3 · 水平方向上的两根反向源

现取正向键 e 和与它共起点 o 的另一根不同轴正向键 f。令 r 从 e 的终点通向同一基本方形的对角点，s 从 f 的终点通向该点。r、s 都在 S 外。置
$$
 \widehat U=\frac{z_r}{|z_r|}\overline{\left(\frac{z_s}{|z_s|}\right)} .
$$
零读数可任意定。因四元数乘法次序，若 $x_e x_r=x_f x_s$，则 $x_r\bar x_s=\bar x_e x_f$。给定 $\varepsilon=1/500$，当下列任一项大于 $\varepsilon$ 时，定义坏事件 H 发生。
$$
 |Y_l-2x_l|\ (l=e,f,r,s),\qquad
 |x_e x_r-x_f x_s|,\qquad
 |z_l/t-Y_l|\ (l=r,s).
$$
H 在 o 的共同旋转下不变。前五个距离平方分别为时间面或空间面亏损的两倍。对末两项用四维高斯平方矩母函数 $E e^{|G_l|^2/4}=4$，其余用单面 (1)。于是 $P(H)\le C_1 e^{-a\varepsilon^2\beta/4}$。在 $H^c$ 上，归一化两根外键各损失至多 $2\varepsilon$，故
$$
 |\widehat U-\bar x_e x_f|\le5\varepsilon.
$$

固定纯虚单位四元数 i。在 (3) 右端令 $\rho=(1-b/b')a\varepsilon^2/4>0$，选
$$
 0<u\le\min\{1/20,\rho/12,1/[48(K+1)]\},\qquad \theta=ut.
$$
只考虑 $\theta\ge256$。下列 E 只由读数决定，中心只用星外读数。用 24 维半径 1 的球
$$
 E=\{|z_S-p|\le1\},\quad p_e=\theta,\quad p_f=\theta(-1+\mathrm i)\widehat U,\qquad p_l=0\ \ (l\ne e,f).
$$
在 $E\cap H^c$ 上
$$
 |\eta/\theta-2\mathrm i\bar x_e|
 \le \varepsilon+11\sqrt2\varepsilon+\sqrt{24}/\theta<1/10,\qquad
 |(z_e/|z_e|)\bar Y_e-2\bar x_e|\le\varepsilon+4/\theta<1/20.
$$
第一式使用 $\widehat U\bar x_f\simeq\bar x_e$，故合力方向与 e 上的径向读数近乎正交。单位向量 $r_e$ 仅在 e 上有非零分量 $z_e/|z_e|$。在条件旋转 q 下，$r_e\cdot Y=q\cdot[(z_e/|z_e|)\bar Y_e]$，方括号中的向量在 $\eta^\perp$ 的投影长度至少 1。

参照 [球面指数族二阶矩](https://www.mdpi.com/2075-1680/14/10/743)。这里可直接将 $D_H(|\eta|)$ 沿任一单位正交方向对数求两次导数，得 q 的横向方差 $D_H'(|\eta|)/(|\eta|D_H(|\eta|))$，与纵向协方差为零。$D_H'/D_H\to1$，由球冠之外的指数衰减即得。故对充分大的截止，给定轨道和 z 的径向条件方差至少 $1/(6\theta)$。这一步使用 $|\eta|\le2.1\theta$。

**控制罕见事件时须在真正的后验下平均。** 在 (2) 中，$|z_S|^2/(2t)\le2u\theta$，$|\sum z_l\cdot Y_l|\le(\sqrt3\theta+1)\sqrt{24}\le 9\theta$。对 $H^c$ 的积分先在 o 轮换 Haar，星外读数、p 和 D 均不变。由 $|\eta|\ge1.9\theta$，沿合力方向余弦至少 $3/4$ 的球冠给积分下界 $c_0 e^{1.4\theta}$，$c_0>0$ 固定。再用 $D\ge0$。对 H 用绝对上界及 (3)，得
$$
 P(E)\gtrsim t^{-12}e^{-12t+\theta},\qquad
 P(E\cap H)\lesssim t^{-12}e^{-12t+9\theta-\rho\beta}.
$$
故 $P(H|E)=o(1)$。这里是积分联合概率，未将给定 E 后的跨面先验当作原 Wilson 律。全方差给
$$
 E[t r_e^\top C r_e\mid E]\ge1/(12u).
$$

## NR4 · 完整 Ward 修正也不能消除该下界

$T_z^\top r_e=0$，因左右纯虚生成元都正交于键自身。换言之，$\Pi r_e=r_e$。令 $P_e$ 为投影到 e 之四维块。由键局部线性，
$$
 T_{r_e}=P_e T_z/|z_e|,\qquad
 r_e^\top J_z r_e=\|P_e T_z T_z^+\|_F^2/|z_e|^2
 \le3/|z_e|^2.
$$
投影乘积的算子范数至多 1，像位于三维切空间。SP3 的标量版及零版也满足上界。在 E 上 $|z_e|\ge\theta-1$，扣掉的 $t r_e^\top J_z r_e/2\le1/(24u)$。故 $E[t r_e^\top A r_e|E]\ge1/(24u)$。

对每个 z，各键的 $r_e$ 两两正交。先在各自的谱测度上作标量 Jensen，再对每一根键的 E 事件作条件 Jensen，得
$$
 E\|(tA-KI)_+\|_F^2
 \ge\sum_e E(t r_e^\top A r_e-K)_+^2
 \ge\sum_e P(E_e)(1/(24u)-K)^2 .
$$
此处 $E_e$ 是以 e 为指定键重新选择 f、r、s 的 E。无须星之间独立。得 (NR)。在 EX2 中取 $a=c$、$b=(1+c)/2$，只积 $v\in[c,c+1/\beta]$ 即有
$$
 \mathcal E_K(c,1/h)\gtrsim m\,\beta^{-13}e^{-(12-u)c\beta}.
$$
足以覆盖 $4Bc\le1$ 的等号情形。对 [WM 的条件调度](../etd59-wilson-thermal-20270102/WIND.md)，固定末层与几何比例，取 $B=2b_0,\ b_0=11/(3\pi^2)$，则 $c\le3\pi^2/88\simeq0.33646$ 已排除。若另证更紧的 $B=b_0$，则为 $c\le3\pi^2/44\simeq0.67293$。这不是判据失效的最佳边界。未处理超过该范围的 c，也不排除 SP3 中按响应方向加权的判据。

**含义。** 本例是给定其余形状后的共同局部旋转波动。实际远端记录在这种旋转下不变。不能从 $C$ 的大本征值推出 [SP3](../etd61-wilson-response-20270102/SPACE.md) 的响应矩阵有相应分量。后续应先剥离轨道条件内的噪声，或让估计保留真实响应方向，不能只扣观测源的三个切向自由度。有限几何、条件矩和双层 Jensen 检查见 [near.py](near.py)，不使用生产轨道。
