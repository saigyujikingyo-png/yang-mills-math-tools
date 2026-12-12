# 只读原圆的两种间距，怎样上控三圆配分差

这是从[第 83 轮 CONE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-cone83/CONE.md)提出的原场量出发的独立推论。前两节是有限转移定理，第四节才接项目的相与提取。以下不使用第 83 轮的换带上界去推二阶密度比。

## 1　一个原圆，两种相关算子

先用格步。真实紧群 Wilson 转移 $T$ 在整张片的概率 Haar 空间中自伴非负、迹类，含 Gauss 平均，核连续严格正。也允许满足这些条件的有限矩阵。记 $K_j=T^j$ 的核，$Z_j=\operatorname{Tr}T^j$。取偶数 $R$ 和 $1\le b\le R/2$，$t=2b$，$c=R-b$，$m=R/2$。用同一转移定义
$$
 J_R(t)=\log\frac{Z_{2b}Z_{2c}}{Z_R^2}.
$$
原时长 $R$ 的整片边缘和相距 $s$ 的两片联合密度为
$$
 D(x)=K_R(x,x),\quad \pi(x)=D(x)/Z_R,\quad
 p_s(x,y)=K_s(x,y)K_{R-s}(x,y)/Z_R .
$$
以下 $X_s$ **已经是** Pearson 的 $\chi^2$，没有再开方。令
$$
 X_s=\int\frac{p_s^2}{\pi(x)\pi(y)}-1,\qquad
 W_s(x,y)=\frac{p_s(x,y)}{\sqrt{\pi(x)\pi(y)}} .
$$
$W_s$ 是条件平均搬到 Haar 空间的核，$\|W_s\|_{\rm HS}^2=1+X_s$。记 $W=W_m$，$u=\sqrt\pi$。$W$ 正半定，$Wu=u$，由严格正性及紧性，首根单重，其余本征值都在 $[0,1)$。这里不假设与格距无关的分离。

**同圆上界。** 取任一保持片底测度且与 $T$ 对易的紧对称群 $\mathcal S$，可以只取恒等。记 $\rho_{\mathcal S}=\|W|_{\mathcal S\text{ 不变且 }\perp u}\|$，空子空间取零。则
$$
 \boxed{\quad
  1-e^{-J_R(t)}\le X_b,\qquad
  0\le J_R(t)\le \frac{X_b-X_m}{(1-\rho_{\mathcal S})^2}.
 \quad}                                                        \tag{1}
$$
特别地，$X_b<1$ 时 $J_R(t)\le-\log(1-X_b)$，不必另读对径。$X_m<1$ 时可在第二式用 $\rho_{\mathcal S}\le\sqrt{X_m}$。有上、下置信端点时，差值中 $X_m$ 取**下端**，按范数收费时取上端。三者要有共同的误差合同。

另设 $\lambda_j$ 为 $W$ 在上述不变、垂直空间的本征值，计重数。只对近一的根收费也有
$$
 \boxed{\quad J_R(t)\le \frac{X_b-X_m}{(1-\theta)^2}
       +2\sum_{\lambda_j>\theta}\log\frac{1-\theta}{1-\lambda_j},
       \qquad 0<\theta<1.\quad}                                  \tag{2}
$$
因而有限条近一根的损失可以只按其距离倒数的对数付。取 $\theta=1/2$，最后一项至多
$2\sum_{k\ge1}(\operatorname{Tr}_{\mathcal S}W^{2k}-1)/k$，用 $(1+\lambda_j)/2\le1$ 展开 $-\log(1-\lambda_j^2)$ 即得。

## 2　证明

核心是**改变同一向量对的夹角，同时固定中间算子的谱**。令 $\phi_i$ 为实正谱本征基，$\tau_i$ 为 $T$ 的本征值。取
$$
 a_s(x)=(\tau_i^{s/2}\phi_i(x))_i,\qquad
 U_s f=\int a_s(x)\otimes a_s(x)\,\frac{f(x)}{\sqrt{D(x)}}\,dx .
$$
内积 $\langle a_s(x),a_v(y)\rangle=K_{(s+v)/2}(x,y)$ 在此只需 $s=v$ 或 $s+v=R$。可用连续正核的 Mercer 展开，亦可在几乎处处的特征向量上做。每个固定格的 $D$ 有正最小值，$\|a_s(x)\|^2=K_s(x,x)$ 有上界，故 $U_s$ 是 Hilbert–Schmidt 算子。

置 $U=U_b,V=U_c,F=UV^*$。由乘积求迹与逐项平方得
$$
 V^*U=W,\quad U^*U(x,y)=K_b(x,y)^2/\sqrt{D(x)D(y)},\quad
 \|F\|_{\rm HS}^2=\operatorname{Tr}(U^*UV^*V)=1+X_b .
$$
特别地，对任意 $b$，压回单片后都得到同一个 $W$。$F$ 一般不自伴。两向量 $x=Uu,y=Vu$ 在张量基中为 $\operatorname{diag}(\tau_i^b)/\sqrt{Z_R}$ 和 $\operatorname{diag}(\tau_i^c)/\sqrt{Z_R}$。于是
$$
 Fx=x,\quad F^*y=y,\quad \langle x,y\rangle=1,\quad
 \|x\|^2\|y\|^2=e^{J_R(t)},\qquad
 \lim_{j\to\infty}F^j=|x\rangle\langle y| .                       \tag{3}
$$
最后一式用 $F^j=UW^{j-1}V^*$。若 $P_x$ 为正交投影至 $x$，则 $\|F-P_x\|_{\rm HS}^2=X_b$。用 $(F-P_x)^*y=y-P_xy$ 得 (1) 的第一式。

更精确地，
$$
 d:=X_b-X_m=\|F\|_{\rm HS}^2-\operatorname{Tr}F^2
            =\tfrac12\|F-F^*\|_{\rm HS}^2.                        \tag{4}
$$
任意上述空间对称在张量侧同时作用两腿，$U,V$ 交织之，$x,y$ 在共同不变空间内。限制到此空间后，(4) 的非负量至多 $d$。先在有限维取实 Schur 上三角形，第一列基取 $x/\|x\|$。非零对角元为 $1$ 和相应的 $\lambda_j$，因为 $UV^*$ 与 $V^*U$ 非零谱计代数重数相同。补零根，首根外第 $j$ 列的上三角非对角平方和记 $d_j$，则 $\sum_{j>1}d_j\le d$。

取左本征向量 $r=\|x\|y$，$r_1=1$。第 $j$ 列给出
$$
 (1-\lambda_j)r_j=\sum_{i<j}r_i F_{ij},\qquad
 \sum_{i\le j}|r_i|^2\le\left(1+\frac{d_j}{(1-\lambda_j)^2}\right)\sum_{i<j}|r_i|^2 .
$$
取积再取对数，左端是 $J_R(t)$。用 $\log(1+v)\le v$ 得 (1)。对 $\lambda_j>\theta$，把因子上控为 $(1+d_j/(1-\theta)^2)((1-\theta)/(1-\lambda_j))^2$ 即得 (2)。

在无限维的固定格，取单片不变空间上含 $u$、与 $W$ 对易且强趋于一的有限秩投影 $P_n$，补齐核的基。用 $UP_nV^*$ 在 $UP_n,VP_n$ 的像之和上计算。$x,y$ 不变，非零谱是所保留的 $W$ 谱，(4) 按 Hilbert–Schmidt 收敛传回，$\lambda_j>\theta$ 只有有限个。这避免了对一般紧非正规算子直接假设存在可数上三角本征基。

**对称性的边界。** 若不变片空间仅有常数，例如平移不变的有限群卷积，则 $\rho_{\mathcal S}=0$，直接有 $J_R(t)\le X_b-X_m$。同结论也适用于片作用可迁的对称群。一般 Wilson 空间平移对整片构型不具可迁性。即使去掉绕圈类型的第二根，也不能把两根差的分子改成两端各自去标签后的 $\chi^2$ 差。公平二态转移 $T=\Pi+\gamma(I-\Pi)$，$0<\gamma<1$，同时翻转两端保留转移，两片各自只读轨道却都恒定。此时 $2b\ne R$ 给 $J_R(t)>0$。

## 3　用原面权付未读的二阶误差

两片都按固定生成树定规，未钉弦数每片 $M=2V_{\rm space}+1$。对两端独立站点规变的不变性使密度只需在树边为一的截面求值，树路径积分均为概率一。空间周期至少四，原时间周期至少四。作用为每面 $\beta(1-\operatorname{ReTr}U_f/d_{\rm rep})$，弦长用归一化 Frobenius。把两片余弦分别按乘积格分箱，箱径至多 $\delta$，两片用同一分箱。记 $X_s^{\rm cell}$ 为完整两片联合箱表相对于其两边缘乘积的 Pearson 量。在每一对大箱内逐弦再揭实值。对弦 $i$ 记 $\delta_i$ 为该弦的最大箱径，
$$
 l_i=\beta\delta_i\left(4+
 \sum_{\substack{p\text{ 为空间面}\\ p\ni i}}
 \sum_{\substack{j\ne i,\ j\in p\\j\text{ 尚未揭示}}}\delta_j\right),
 \qquad \Omega=\tfrac14\sum_i l_i^2\le2M\beta^2\delta^2(2+6\delta)^2 .
$$
求和按共面出现次数，树边径取零。有
$$
 0\le X_s-X_s^{\rm cell}\le E_s:=(1+X_s^{\rm cell})(e^\Omega-1).  \tag{5}
$$

**证明。** $p=p_s,q=\pi\otimes\pi$。给定一对相同的箱标签和相同的已揭弦值，比较当前弦两个值 $z,z'$ 对 $p,q$ 条件密度的对数增量。积分掉余场时，每个增量都在相应整场增量的上下确界内，因为积分之比是按分母加权的比值平均。每律各有两张电面，按每张 $\beta\delta_i$ 计。每张空间面在两个律中系数相同，沿圈从当前弦切开，取向相反时用逆。两套未揭邻弦相差至多各自箱径，已揭弦相同。该面两个增量之差按归一迹 Cauchy 和逐因子替换至多 $\beta\delta_i\sum_j\delta_j$。故当前条件似然比 $r_i=p_i/q_i$ 的对数振幅不超过 $l_i$。

在 $q_i$ 下 $E r_i=1$。在正区间上端、下端比至多 $e^{l_i}$ 时，$E r_i^2\le\cosh^2(l_i/2)$。把 $(r_i-\mathrm{min})(r_i-\mathrm{max})\le0$ 取平均，再对最小值优化即可。用 $\cosh z\le e^{z^2/2}$，依次从末弦积分，得给定箱内总比值二矩至多 $e^\Omega$。按 $p(\mathrm{箱})^2/q(\mathrm{箱})$ 加总得上界，下界由条件 Jensen。这只换观测，没有把整个场律改成格点求积。

令 $W^{\rm cell}$ 是以边缘平方根归一的对径箱矩阵，$\rho^{\rm cell}$ 为除去平凡向量后的范数。把矩阵用正交归一的箱指示乘 $\sqrt\pi$ 嵌入单片空间即得 $W$ 的正交压缩，故算子误差不超过 Hilbert–Schmidt 误差 $\sqrt{E_m}$。因此在 $\rho^{\rm cell}+\sqrt{E_m}<1$ 时
$$
 J_R(t)\le
 \frac{X_b^{\rm cell}+E_b-X_m^{\rm cell}}
      {(1-\rho^{\rm cell}-\sqrt{E_m})^2}.                          \tag{6}
$$
如箱空间还保所用的群不变空间，可只在其中估范数。若 $X_b^{\rm cell}+E_b<1$，可直接用 (1) 首式。取 $12^3$、$\delta=1/7404$ 时两档 $e^\Omega-1$ 小于 $.002673,.003187$，乘数 $1+X_s^{\rm cell}$ 仍需给出。箱表的规模和稀有格估计尚未解决。

## 4　对照及物理目标

[程序](check.mjs) 的 oneCircle 在[三维 $\mathbb Z_2$ 原格](FINITE.md) $y=3$ 上取八组 $R,t$。例如 $R=12,t=4$，三圆直接算出 $J_R(t)\in(.08261965,.08261966)$。同一 $R$ 圆得 $X_b<.08670261,X_m<.00053405$，差项除以 $(1-\sqrt{X_m})^2$ 后小于 $.090294$。所有比较用整数作有向包围。格点模型仅作恒等式检查。

**一个需要排除的捷径。** $J_R(t)\le\log(1+X_b)$ 在严格正的自伴正定核上也可错。令 $E_k$ 为 $k$ 阶常数投影，$n=16,\ m'=10000,\ d=nm'$。取
$$
 T= \operatorname{diag}(10,6I_n\otimes E_{m'}+E_n\otimes I_{m'})
       +10^{-12}(I_{d+1}+{\bf1}{\bf1}^*).
$$
$R=12,t=2$ 时按原点、行、列的置换对称压缩到常数二维块与其余三种子空间。整数计算得 $e^J>97.65$、$1+X_b<43.20$。两条向量在 (3) 的夹角不能直接拿 $F$ 的平方范数作全尺度上界。

**反向压力测试。** 第一个状态权一，另 $n$ 个状态各有一步权 $1/n$，先取对角转移。固定 $2\le t<R$，则 $Z_j=1+n^{1-j}$，$J\to0$，而每个 $X_s=n$。对每个 $n$ 加足够小的正全一扰动，连续性同时保留 $J=o(1)$ 和 $X_s>n/2$。原圆互信息趋零仍可如此，因原圆边缘几乎全在第一点。这也说明[第 83 轮的换带](AUDIT83.md)不能仅用 KL 误差就转成 (5) 的二阶误差。

**如何接入正向。** 在[第 83 轮 (7)–(9)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-cone83/CONE.md)的相与物理提取前提下，把 $t$ 换成对齐的偶格步，$at\sim C\log(aR)$，此处 $R$ 仍为格步。若 (1)、(2)、(6) 任一有效上端是 $(aR)^{\delta+o(1)}$ 或更小，$\delta<3$，则每个支撑相的正谱下端至少 $(3-\delta)/C$。例如只须整片 $X_b$ 在这个布局上沿合格提取一致低于一，即可取 $\delta=0$。另一例是原差 $X_b-X_m$ 允许有次立方增长，而不变空间近一根的总对数成本也在该量级。仍要先在固定物理盒取任意深的细化，再扩大物理盒。尚未从四维大 $\beta$ 原作用付清这些上端。

[第 83 轮复核](AUDIT83.md) · [同长两片的另一检验](PROOF.md) · [入口](README.md)
