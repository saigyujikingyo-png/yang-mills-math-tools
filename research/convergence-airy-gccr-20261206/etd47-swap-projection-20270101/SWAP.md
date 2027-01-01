# SG · 以开矩形交比替代四臂尾部和拟合秩

接 [AX 第 0 节及 AX1–4](../etd46-fixed-rectangle-20270101/RECTANGLE.md) 的普通各向同性四维 SU(2) Wilson 周期格。**PROVED-DRAFT** 为有限格推导，主门仍 **OPEN**。短圆和长圆必须使用同一局部读数，A0 仍是独立输入。以下 $d$ 记交比代价，盖板高度另记 $d_{\rm cap}$。**不需要**拟合 $Q_\sigma$、证明其秩、逐点支配或估计四臂联合尾 $H_0$。

## SG1 · 只优化一侧的亲和度

给定真实 $B$，令 $\nu_B$ 为外墙 $Y$ 的真边缘，$p_y(x)$ 为内墙 $X$ 给定 $B,Y=y$ 的归一化条件密度，相对同一概率 Haar。置
$$
 g_B=\int\sqrt{p_y}\,d\nu_B(y),\qquad h_B=\|g_B\|_2.
$$
$h_B$ 是两墙联合律与所有 $l_B\otimes\nu_B$ 的最大亲和度，最优 $l_B$ 密度为 $g_B^2/h_B^2$。在 AX 的马尔可夫分隔及 A0 下，
$$
 \boxed{\mathbb E_B h_B\le\varepsilon+\sqrt{C/K}.} \tag{SG1}
$$

证明。对真律和上述积律，以相同条件核分别从 $X$ 回抽 $U$、从 $Y$ 生成 $V$，然后都乘 AX1 的 $\tau(B,V)\in[0,1]$。此时仍保留 $B,X,Y,U,V$。因为两律的 $(B,Y,V)$ 边缘完全相同，亲和损失恰为
$$
 \mathbb E_{B,Y,V}\left[(1-\tau)\int\sqrt{p_Y(x)\,l_B(x)}\,dx\right]\le\varepsilon .
$$
遗忘 $B,X,Y$ 只增亲和度，对纤维用 Cauchy 即得。留下的两份子律分别受 $P_{UV}$ 和 $C q_U\otimes\pi_V$ 支配。第二份先在 $B$ 下分离再用 A0，与 AX1 相同。真对径片的平方根密度相对 $\pi^2$ 为 $M/\sqrt K$，$M$ 的算子范数为 1。故最后的亲和度至多 $\sqrt{C/K}\langle\sqrt{dq_U/d\pi},M\mathbf1\rangle\le\sqrt{C/K}$。若有奇异部分，只取绝对连续部分。得证。损失是 $\varepsilon$ 本身。

现在固定 **同一 B**，取两份条件独立的真实墙对。把两个外墙整组交换，交换前后亲和为
$$
 a_B=\iint \langle\sqrt{p_y},\sqrt{p_{y'}}\rangle^2\,d\nu_B(y)d\nu_B(y')
 \le h_B^2 .
$$
不等式来自单个内积介于 0 和 1。因而 $\mathbb E_B\sqrt{a_B}\le \varepsilon+\sqrt{C/K}$。若能直接核验长盒的条件交换，至此即可使用。若只能核验一个短圆，继续如下。

## SG2 · 用短圆上的单臂函数核验

记单臂端点 $s=(x,y)$，水平边和交线为 $\sigma$。对 $t=(x',y')$ 定义
$$
 D_\sigma(s,t)=\log\frac{M_\sigma(x,y)M_\sigma(x',y')}{M_\sigma(x,y')M_\sigma(x',y)} .
$$
两份使用同一 $\sigma$。$M_\sigma$ 是完整开积分，上下边不得换成未归一的额外试探载荷。四臂中每个端点各出现一次，左右真实载荷与归一因子消去，故
$$
 a_B=\mathbb E_{B}^{\otimes2}e^{-D/2}=\mathbb E_{B}^{\otimes2}\operatorname{sech}(D/2),
 \qquad D=\sum_{i=1}^4 D_{\sigma_i}(s_i,t_i).
$$
第二式将偶函数放到交换前后两律的平均下积分。在任意仅按 $|D|$ 限制的区域同样成立。这里的 $\mathbb E_{B}^{\otimes2}$ 表示给定 B 后的两次抽样。

对每个 $\sigma$ 选可测实向量 $v_\sigma(s)$ 和单位向量 $c_\sigma$，令 $\eta(s)=\langle c_\sigma,v_\sigma(s)\rangle\ge0$。用下列任一约束，全体臂用同一类
$$
 |\langle v_\sigma(s),v_\sigma(t)\rangle|\le
 e^{-D_\sigma(s,t)/2}
 \quad\text{或}\quad
 |\langle v_\sigma(s),v_\sigma(t)\rangle|\le
 \operatorname{sech}(2D_\sigma(s,t))^{1/4}.
$$
限制含对角故 $0\le\eta\le1$。第二种由 $\log\cosh$ 凸性使四项上界的乘积不超过 $\operatorname{sech}(D/2)$。第一种由指数乘法。把四臂向量作张量积，给定 B 后的平均向量模方至多 $a_B$。向 $\bigotimes_i c_{\sigma_i}$ 投影得
$$
 \mathbb E_{P_T}\prod_i\eta(s_i)\le\mathbb E_B\sqrt{a_B}.
$$
没有使用同一份样本内各臂的独立性。有限分箱只需核验一个包含 $c$ 的半正定 Gram 矩阵，约束必须覆盖每对箱内的所有允许积分值。可令未通过的端点向量为零。

用 AX3 对真圆两次反射得到左边至少 $(\mathbb E_T\eta)^4$。在 AX4 的短圆 $Q$ 上，任取 $\lambda\ge0$，由 $\mathbb E_Q W^2\le1/A_x$ 得
$$
 z=\left[\lambda-\sqrt{\mathbb E_Q(\lambda-\eta)_+^2/A_x}\right]_+\le\mathbb E_T\eta .
$$
允许取所有 $\lambda$ 的上确界。若 $z^4>\varepsilon$，
$$
 \boxed{K\le C/(z^4-\varepsilon)^2.}\tag{SG2}
$$
这是单臂读数和短圆换配亲和的检验。若每处 $\eta$ 有统一下界，则直接用该下界，无须 $A_x$。

## SG3 · 单边交比约束只在同色好集核查

取单臂局部好集 $G_\sigma$，分为至多 $m$ 类，同一类的任意两点只需 **单向** $D_\sigma(s,t)\le d$，$d\ge0$。跨类和坏集完全不作要求。令 $q=Q(G_\sigma)$（已对水平边平均），$z=[1-\sqrt{(1-q)/A_x}]_+$，若好集是全部直接取 $z=1$。有
$$
 \boxed{K\le\frac{C}{\big(z^4/(m^2\sqrt{\cosh(2d)})-\varepsilon\big)^2}}
 \quad\text{仅当括号严格为正。} \tag{SG3}
$$

证明。给定 B，两份都在四臂好集且四个颜色分别相同的概率，至少为单份四臂合格概率的平方除以 $m^4$，因为至多有 $m^4$ 种颜色串。此事件蕴含 $D\le4d$。在 $|D|\le4d$ 上先对整块使用交换偶函数恒等式，在 $D<-4d$ 上保留 $e^{-D/2}\ge1$。因此 $a_B\ge\operatorname{sech}(2d)\Pr_B^{\otimes2}(D\le4d)$。不要求合格事件本身在交换下保持！开平方、平均 B，反射和换圆作用到单臂好集指示函数，即得结论。

若 $d,m$ 固定，$q+A_x$ 一致超过 1，$C$ 有界，$\varepsilon$ 足够小，则排除该热迹逃逸支。更一般按 SG3 的实际分母核算。**反向诊断**是在逃逸支上若 $\varepsilon\to0$、$C$ 有界，则每个固定 $m,d$ 的合格单臂真长圆概率都趋零。按原限序，不能保持正质量的有限着色。此处并未证明弱耦合轨道上存在合适的类。若着色需随加细爆炸，只得到有限格界。

**原律回算。** 用 [AX7](../etd46-fixed-rectangle-20270101/CONTROL.md) 的 $\beta=1/14,n=128,T=64$、$d_{\rm cap}=1$，取全好单类。$d<3.48\cdot10^{-14}$，$\varepsilon<6.85\cdot10^{-14}$，$C=1$。由 $\log\cosh u\le u^2/2$ 推出 $1/\sqrt{\cosh(2d)}\ge 1-d^2$，得到
$$
 1\le K < 1+1.371\cdot 10^{-13}.
$$
这只重用 AX7 已有解析输入，未运行目标耦合的生产数据或 Lean。[swap_check.py](swap_check.py) 核对有限代数及向外价格。

**来源与去重。** SG1 从原 AX1 第一边缘失配和裁列费出发，核对 [van Erven–Harremoës 定理 1 的随机映射应用](https://arxiv.org/pdf/1206.2459#page=5) 与 [Hastings 等式 (5)](https://arxiv.org/pdf/1001.2335#page=2)，转为固定第二边缘的条件振幅与平方交换。SG2 从条件交换需要重抽长盒出发，参考 [Li–Zuiddam 所列的 Lovász 向量表示 (10)](https://arxiv.org/pdf/1810.00744#page=7) 作带权成对约束。SG3 沿用 AX4 的交换偶函数并比较 [Bennett 的双向重加权](https://www2.stat.duke.edu/~scs/Courses/Stat376/Papers/NormConstants/FreeEnergy/BennettJCompPhys1976.pdf#page=4)，仅算作 SG2 同项加强。上面所有推论独立重证。
