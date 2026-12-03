# 实际高度总和控制整个时间表

本页沿用[物理输入](../diagonal-table/PHYSICAL.md)。同一平面中心的零角词，固定一个共同的 x 导数阶 l≥1，$\alpha=2l$。每行先做规定的分离极限，最后才增长表。D、A 等记号仅限本页。$r_1,\ldots,r_k$ 是去重后的实际正高度，$S=\sum r_i$。同高不同词不多收费。所有高度大于各自的支架半径，$h>0$ 是同一物理时间步。

## 1　直接计算有限时间差

对任一允许的混合方向，上游壳分解给出每个质量及每个正平方根分量的 $p(E)=\sum c_i e^{-r_i E}$。分量的密度正比于 $(E^2-M^2)_+^{l-1/2}$。除以 $E^{\alpha-1}$ 后非减，故在 $E^{\alpha-1}|p|^2dE$ 上增加这项权不增 $e^{-hE}$ 的平均。各分量都证同一个界再积分，系数可以依赖 M。这一步保留不同词间的交叉，不把不同导数阶数混为一列。

标准标量表写成
\[
 C(t)_{ij}=\Gamma(\alpha)(r_i+r_j+t)^{-\alpha},\quad
 R=\mathrm{diag}(r_i),\quad D=C(0)-C(h),\quad J=\int_0^h C(t)\,dt .
\]
去重后 D 正定，因为不同指数线性无关且 $1-e^{-hE}>0$。逐项积分 $-(r_i+r_j+t)C'_{ij}=\alpha C_{ij}$ 得到
\[
 RD+DR=(\alpha-1)J+hC(h)\succeq\alpha h C(h).                 \tag{1}
\]
注意左边是有限差，$J$ 的下端用 $hC(h)$。用 $D^{-1}$ 取迹，若 $\lambda_i$ 是 $(C(h),C(0))$ 的广义根，则
\[
 \sum_i\frac{\lambda_i}{1-\lambda_i}\le\frac{2S}{\alpha h},\qquad
 \boxed{\quad A-B_h\succeq\frac{\alpha h}{2S+\alpha h} A.\quad}      \tag{2}
\]
右面 A 和 $B_h$ 为真实物理表，可奇异。理由是每个标量方向满足这个最坏比，按上节先倾斜再相加。左面计数只在标准标量表上用。实际上 $\operatorname{tr}(D^{-1}C(h))=[2S-(\alpha-1)\operatorname{tr}(D^{-1}J)]/h$ 可原样计算。若 $\alpha=1$ 则 (1) 直接用末项。

[原迹界](../diagonal-table/PHYSICAL.md)为 $1-(1+kh/(2S))^{-\alpha/k}$。$k>\alpha$ 时 (2) 较强，$k<\alpha$ 取旧式。最方便的有限表计算仍是对**实际高度**直接夹住 $C(h)$ 相对 $C(0)$ 的最大根。[验算程序](height.py)给出精确有理区间，可收同高输入并合并高度。对同一物理源已有两时距矩的情况，使用 $A_{ij}=D_v(r_i+r_j)$、$B_{ij}=D_v(r_i+r_j+h)$ 直接算。不同词时须输入完整交叉。程序也接收奇异矩阵对，先核 $0\preceq B\preceq A$。

## 2　总高度有界和无界各意味着什么

若 $S\le S_*$，(2) 对行数无上限的各表仍给共同正损失。例如 h=1、$\alpha=2$、高度 $1,1/2,1/4,\ldots$，损失至少 1/3。有限半径不变的扩表通常不满足这个条件。即使可以使用点源，固定无质量四维自由标量的一次 x 导数也有这个保证。因此该无限表可以漏掉低能。不能用其正号推出隙。

反方向有一个同源定理。取一个固定非零真空向量族 $v_r=e^{-rH}v$，允许 v 仅为分布源，$\|v_r\|^2=D_v(2r)<\infty$ 于 $r>0$，正谱底 m，去掉真空。各行的互异高度在 $(0,L]$ 内。假设 $D_v(2r)\le C_L r^{-a}$ 在零附近成立，a 可取非负整数。若逐行 $S\to\infty$，即使不嵌套，实际最小损失也满足
\[
 \boxed{\quad \inf_{0\ne w\in\mathrm{span}\{v_{r_i}\}}
     \frac{\langle w,(1-e^{-hH})w\rangle}{\|w\|^2}
          \ \longrightarrow\ 1-e^{-hm} .\quad}                      \tag{3}
\]
不使用零角或质量密度假设。对有固定缓冲的高度，可先把一个更小的共同缓冲吸入 v，从而取 $a=0$。若支架半径严格为正且仅有开缓冲，须在重设时间原点后重新核实增长和高度和。

**证明。** 固定任意 $u>L$。单位向量 f 正交于本行全部 $v_{r_i}$。$F(z)=\langle f,e^{-zH}v\rangle$ 在右半面解析，$|F(z)|^2\le D_v(2\Re z)$。在圆盘 $|z-u|<u$ 中，$|z|^2<2u\Re z$，故 $z^aF(z)$ 有界。设 $C_u=\sup_{0<r\le 2u}r^aD_v(2r)$。将圆盘缩为单位圆，除掉每个零点的有限 Blaschke 因子，再用最大模原理得
\[
 \mathrm{dist}(v_u,\mathrm{span}\{v_{r_i}\})
 \le (2/u)^{a/2}\sqrt{C_u}\prod_i(1-r_i/u)
 \le (2/u)^{a/2}\sqrt{C_u}\,e^{-S/u}.                              \tag{4}
\]
确实零点变为 $b_i=r_i/u-1$，因子 $(z-b_i)/(1-b_i z)$ 在单位圆上模一。在半径趋一的内圆上先除后估，毋需边界连续。取所有 f 的上确界即可。若 $r_i\ge\sigma>0$，另可用任一 $0<d<\sigma$ 和半径 $u-d$，得到 $\sqrt{D_v(2d)}\prod (u-r_i)/(u-d)$，不需要增长假设。

(4) 除以 $\|v_u\|$ 得误差上端 $\epsilon<1$ 时，取 $v_u$ 的正交投影并用 $0\le1-e^{-hH}\le1$，行最小损失至多
\[
 \frac{(\sqrt{1-D_v(2u+h)/D_v(2u)}+\epsilon)^2}{1-\epsilon^2}.          \tag{5}
\]
先令 S 无界，后令 u 无界。倾斜谱集中于 m，给 (3) 上端。下端由谱支撑直接成立。这个次序不要求取得随 u 增长的统一误差。固定 u 的从下估计若还要训练读取，应另付拟合成本，(4) 是子空间距离，不控制原系数。

因此对同一个有上述增长的无隙零角导数源，若每行高度至多 L，所有表的损失有共同正下端当且仅当各行 S 有界。S 不有界时抽逐行趋于无穷的子列即可。固定次数高阶导数不会除去这个障碍。对有真正正谱底的源，(3) 是提取式，不能反过来给尚未测到的左端指定正数。要传到全部相另需稠密源与支撑条件。

方法参照 [Fricain–Lefèvre 的 Müntz 空间与模型空间](https://pro.univ-lille.fr/fileadmin/user_upload/pages_pros/emmanuel_fricain/Muntz-model.pdf) 中的 Hardy 核和 Blaschke 条件。本页直接用圆盘零点乘积，允许实际正谱有任意重数，未把 Hardy 空间的完备性移给 Wilson。
