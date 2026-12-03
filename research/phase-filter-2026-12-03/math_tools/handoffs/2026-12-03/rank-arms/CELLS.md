# 单一几何的有限误差合同

本页只用 [OUTPUT](OUTPUT.md) 周期 P 的普通原圆，所有积分均在同一空间和裸参数。$G(x,y)=K_{P/2}(x,y)/\sqrt Z$ 非负，对径片密度 $J=G^2$（此处为逐点平方）。$F_X(y,x)=\sqrt{\pi_X}\,G(y,x)m_X(y,x)$，$m_X$ 是从 x 到 y 的真实半臂在指定位置读词 $O_X$ 的条件均值。记另一条反射臂上匹配的读数为 $O_X^-$。条件于两片，两个内部场独立，故
$$
 W_F=\|F\|_{\rm HS}^2=\sum_X\pi_X E\operatorname{Re}(\overline{O_X^-}O_X^+).
$$
同臂自乘会加入给定两片后的方差。多标签时这里每次读**同一 X**。用平均词的平方会丢掉交叉矩阵的对角迹。

## 1　有限标签与同圆可测余项

在原 Haar 片空间取有限分割，以归一化单元指示函数为基。两端用同一分割，$c=(a,b)$，$d_c=\Pr_J(c)$，$g_c=\sqrt{d_c}$，$\mu_{Xc}=E[O_X^+\mid c]$。固定表 $u_{Xc}$ 可由训练确定，定义实对称 $\widehat G=(g_c)$ 及 $\widehat F_X=(\sqrt{\pi_X}\,g_c u_{Xc})$。真表 $d$ 两端交换对称。$\widehat G$ 即使有负特征值也可用下式，它的平方 $\widehat G^2$ 为正半定。将这些矩阵在其余空间延零。

设同一胞格的 $\log J$ 振幅上端为 $b_c$。在此格，用条件 Haar 积分，真实根密度相对常数正根的比值 r 满足 $E r^2=1$，最大最小之比至多 $e^{b_c/2}$。由 $(r-\min r)(\max r-r)\ge0$ 得 $E r\ge\operatorname{sech}(b_c/4)$。因此可取
$$
 e_c^2=2(1-\operatorname{sech}(b_c/4))\le b_c^2/16,\qquad
 \|G-\widehat G\|_{\rm HS}\le e_G=\sqrt{\sum_c d_c e_c^2}.
$$
普通各向同性 Wilson、周期均至少四时，两个端片的空间键各出现于四张磁面和两张电面。逐边改变，单位四元数半迹是单位线性坐标，积分保持点态比上界。可取 $b_c=6\beta\sum_{e\text{ 在两端}}\operatorname{diam}_c(U_e)$。不要求为树规范。粗标签可直接用 $e_c^2\le2$。

加减 $G u_{Xc}$，得到
$$
 \|F-\widehat F\|_{\rm HS}
 \le e_F=
 \sqrt{\sum_X\pi_X E\operatorname{Re}
       [\overline{(O_X^--u_{Xc})}(O_X^+-u_{Xc})]}
 +\sqrt{\sum_{X,c}\pi_Xd_c |u_{Xc}|^2 e_c^2}.                        \tag{5}
$$
第一项根内是真条件均值的误差，固定表后无需对稀有组取倒数。取真均值时为 $W_F-\sum\pi_Xd_c|\mu_{Xc}|^2$。单帧可负，抽样均值不能未经预算截为零。若 $\widehat G,\widehat F$ 使用的是经验 d，须将表误差的 HS 范数另外相加。下节均用已包含这些费用的上端。固定有限格用越来越细的生成分割和真条件表时，两项都趋零。连续细化后的共同成本尚不清楚。

## 2　不切穿简并特征值

对任意实对称核 G，沿谱取 $D_s=G/(G^2+sI)$，$L_s=QG^2/(QG^2+sI)$。标量函数的 Lipschitz 常数分别至多 $1/s,\sqrt{Q/s}$。算子差由左右本征基之间的混合矩阵元逐项估计，故 HS 差也满足同一常数。负谱和零补均包括。用 $\|D_s\|\le1/(2\sqrt s)$，得
$$
 \|H_s-\widehat H_s\|_{\rm HS}\le
 e(s)=\frac{e_F}{2\sqrt s}+
       \frac{(1+\sqrt Q/2)\|\widehat F\|_{\rm HS}}s\,e_G .             \tag{6}
$$
先替换 F，再一次替换左因子，最后在每个块替换右因子。右因子的直和用算子范数，不额外乘标签数。$s'\ge s$ 时 $H_{s'}$ 由 $H_s$ 左右乘收缩算子得到。故区间 $[s,s']$ 在 (2) 的费用上端为
$$
 (s'-s)\min_k\left[
     \theta k+\left(\sqrt{\sum_{l>k}\sigma_l(\widehat H_s)^2}+e(s)\right)^2
 \right].                                                           \tag{7}
$$
还可用 $\|F\|_{\rm HS}^2/(4s)$ 作为被积量上端。采用核秩截止，有限矩阵有认证的秩 k 分解和实际剩余平方和即可，不要求奇异值间隔。

## 3　接近零时单独付费

$0<d<D$。去掉左收缩并逐列积分，(2) 在 $(0,d)$ 与 $(D,\infty)$ 的费用分别至多
$$
   \|F\sqrt d (G^2+dI)^{-1/2}\|_{\rm HS}^2,\qquad
   \|F\|_{\rm HS}^2/(1+D).
$$
F 的每块右乘相同因子。第二项用了 $0\le p_i\le1$。第一项的平方根可由
$$
  \|\widehat F\sqrt d (\widehat G^2+dI)^{-1/2}\|_{\rm HS}
        + e_F+\|\widehat F\|_{\rm HS}e_G/\sqrt d
$$
上控，理由仍是标量 Lipschitz。对实际正热权支撑，精确尾端随 $d\downarrow0$ 消失。**须按每个有限格实际控制末端**，先把 s 取零后利用 (6) 会发散。

这套估计没有更换周期，也不凭无谱隙地区的投影连续性。代价是表的大小以及 (6) 的 $\sqrt Q$。当 $P$ 大时，即使 $Q=e^{PE}$ 的平方根也很昂贵。[原六层回溯](WILSON.md)仅检验测量方式，未达到所需分辨率。
