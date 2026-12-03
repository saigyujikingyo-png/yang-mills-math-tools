# 从三向矩形分离同一传播态的两笔损失

## 原源和角向分解

取周期空间 \(4^3\)、无限时间、普通各向同性 SU(2) Wilson 真空，\(\beta=2.299188,\ h=a\)。\(P\) 为归一的一步真空转移，\(0\le P\le I\)。每个词用半迹求和后除以空间体积的平方根。令 \((i,j,k)\) 循环取 \((x,y,z)\) 的三个方向，\(M_a=P_{ik}-P_{jk}\)，\(R_a=R_{ik}-R_{jk}\)，矩形沿共同的 \(k\) 方向走两步。取
\[
 F_t=E_{i-j}(t)-E_{i-j}(t+1)+(M_t-M_{t+2})/2,\quad
 v=E[F_0\mid X_0],\quad J=(M+R)/64,\quad y=P(Pv-J).
\]
其余下标 \(a\) 暂略。记 \(V=(M,R)^\top,\ G_s=\langle V,P^sV^\top\rangle,\ a_s=\langle V,P^s v\rangle,\ W_s=\langle v,P^sv\rangle,\ j=(1,1)^\top/64\)。定义
\[
 S=2j^\top(a_3-a_4)-j^\top(G_2-G_3)j-W_4/16,\qquad
 \mathcal E(f)=\langle f,(I-P)f\rangle .
\]
则
\[
 15W_4/16-W_5=S+\mathcal E(y),\qquad
 2\mathcal E(y)=\langle y,(I-P^2)y\rangle+\|(I-P)y\|^2 .
\]
全程保持这个 \(y\)。[原始两侧测量](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f91af355842c94eec07e84aeda52b12cea201a1b/research/propagated-inner-arms-2026-12-03/scalar/shear_column_wall.md)

三向均值 \(U=\sum_a R_a/3\) 在奇置换下变号。三个 \(M_a\) 和 \(v_a\) 各自求和为零。轴置换与 \(P\) 交换，故 \(U\) 的传播空间与 \(M,v,R^\circ=R-U\) 的传播空间正交。令 \(A_s=\langle U,P^s U\rangle\)。则
\[
 y=y^\circ-PU/64,\quad y^\circ=P(Pv-(M+R^\circ)/64),\quad
 \mathcal E(y)=\mathcal E(y^\circ)+(A_2-A_3)/4096 .
\]
最后一项恰好抵消原 \(S\) 中的交替成本。它单独为正不能推出剪切谱有隙。[几何例子与上一轮时间平方](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/62ad18a20da6da0beee6c55789f1b67ba8bbbcda/research/joint-omission-2026-12-03/math_tools/handoffs/2026-12-03/joint-field/PURITY_BRIDGE.md)

## 已冻结的时间试向量和可计算的上下两端

上一轮用 \(\phi=P(M/8-5R/128)\) 和 \(L=\langle\phi,(I-P)y\rangle-\|\phi\|^2/2\)。令 \(\Delta\) 为把 \(\phi\) 的交替分量替换为 \((I-P)y\) 的真实交替分量所增的下界。配方给
\[
 \Delta=(9A_2/8+3A_3/2+A_4/2)/4096 .
\]
若再把交替分量的整笔两步半能量付完，增益为
\[
 \boxed{\Gamma=\Delta+(A_2-A_4)/8192=(13A_2/8+3A_3/2)/4096 .}
\]
此时 \(S+L+\Gamma\) 除了完全校正交替分量，还保留原双重态的时间试向量。可另加双重态两步半能量的下界。对整个 \(y\) 的同一两步半能量见证不能重复相加。

记 \(c=A_1^-/A_0^+\)，本档 \(0<c<.011\)。同盒工作事件给 \(\operatorname{Tr}P^8-1<.43<.9^8\)，所以 \(U\) 的谱变量在 \([0,.9]\)。下表给出 \(f(x)-f(c)-f'(c)(x-c)\) 除以 \((x-c)^2\) 后的多项式。

| \(f(x)\) | 余因子 |
|---|---|
| \(x^2(3/2+x)^2/2\) | \(9/8+3(x+2c)/2+(x^2+2cx+3c^2)/2\) |
| \(x^2(13/8+3x/2)\) | \(13/8+3(x+2c)/2\) |
| \(x^2(1-x)\) | \(1-x-2c\) |
| \(x^2(1-x^2)\) | \(1-x^2-2cx-3c^2\) |

余因子均非负，切线斜率正、截距负，故各行积分下界为 \(A_0^+ f(c)\)。第三行给新时间配对
\[
 \langle PU,(I-P)y\rangle=-(A_2-A_3)/64\le -A_0^+ c^2(1-c)/64 .
\]
即使旧两个配对都为零，这个符号仍可读出。前两行在整个正半轴成立。

上端也可精算。若 \(A_2=0\) 结论直接成立，否则令 \(z=A_3/A_2\)。矩不等式给 \(A_2\le A_1^+z,\ A_4\ge A_2z^2\)。所以
\[
 \Gamma\le\min\left\{A_1^+z(13/8+3z/2)/4096,\
 \Delta^+\frac{13+12z}{(3+2z)^2}\right\}.
\]
首项递增，次项递减。交点由 \(A_1^+z(3/2+z)^2=8192\Delta^+\) 唯一确定，本次在约 .0758105。程序用有理二分取包围。仅在此标量矩松弛里，取 \(z\) 处质量 \(A_1^+/z\)，其余置零可饱和上端。这不要求 Wilson 核有零本征向量。

## 同一原波的场依赖下界

每个颜色 \(c\) 选一个方向和一种横向奇偶，整列以外的所有链接为墙 \(W\)，含所有时间链接。固定方向币 \(\sigma=\pm1\)，各列用条件独立命中率
\[
 p_e^\sigma=.2402907280+.019(|H^{sp}_{e,\sigma}|^2-1/64-10^{-9})_+ .
\]
邻层的四个空间钉只读墙。由[原整列核](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a7a1d9a86a3611207297e8a62792cb82b496a189/research/propagated-inner-arms-2026-12-03/scalar/shear_column_field.md)及[场强分段有理证书](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/masked-r0-response-2026-12-03)，\(p_e^\sigma\le 1-q_e^\sigma\)。给定墙后各列独立，条件方差的每一非空分量按至少一次命中的概率付费。因此
\[
 D_{p,c}(f)=E\operatorname{Var}(f\mid W,\sigma,I,X_{\rm unhit})
 \le D_c(f)\le \langle f,(I-P^2)f\rangle .
\]
这里 \(I\) 为整组命中币，\(D_c\) 用原场系数。方向币平均使用时间反射。文件 pins.json 重算两档概率，原场测量仅用第一档。

对中央空间链接 \(u_e\)，令 \(g_e\) 为未除 \(\sqrt{V_{\rm box}}\) 的 \(U\) 的线性系数，含所有六向矩形的正反切口，\(H_e\) 为六钉之和。取
\[
 S_e=\frac{3u_e\cdot g_e+\beta[(u_e\cdot g_e)(u_e\cdot H_e)-g_e\cdot H_e]}{\sqrt{V_{\rm box}}},
 \quad S_c=\sum_{e\in c}S_e,\quad Z_c=\sum_{e\in c} I_e S_e/p_e^\sigma .
\]
Haar 分部积分给定其他全部链接后 \(S_e\) 条件均值为零。命中时可再降条件到墙、币和未命中中央链接，即使 \(g_e\) 含有同色其他链接也成立。币的平均给
\[
 E[Z_c\mid\text{全部原链接}]=S_c,\quad
 C=\operatorname{avg}_c E\left[S_c^2+\sum_{e\in c} S_e^2
 \left(\frac1{2p_e^+}+\frac1{2p_e^-}-1\right)\right].
\]
保留 \(S_c^2\) 内的全部交叉项。记 \(b=\operatorname{avg}_c E[(PU) S_c]\)，\(r=\operatorname{avg}_c E[y_{a(c)}S_c]\)，其中 \(a(c)\) 的共同长方向与该色一致。用条件中心化和 Cauchy–Schwarz 有
\[
 D_{\rm sym}(y)=\operatorname{avg}_{c,a}D_c(y_a)
 \ \ge b^2/(4096C),\qquad
 D_{\rm match}(y)=\operatorname{avg}_c D_c(y_{a(c)})\ \ge r^2/C .
\]
前者等于固定原取向再对六色平均，后者等于固定匹配取向和对应颜色的值。两条只可取优。若交替两步能量已支付，匹配色应改用 \(r^\circ=r+b/64\) 下控 \(D_{\rm match}(y^\circ)\)。

## 独立的两臂与热圆

用 \(S^0,S^-,S^+\) 分别记静态和过去、未来力。正确的半边读数为
\[
 b=E\operatorname{avg}_c[U_1(S^0+2S^-)+U_{-1}(S^0+2S^+)]/2 .
\]
对 \(r\) 分别换成 \(F_2-J_1\) 和 \(-F_{-4}-J_{-1}\)。这是无限时间真空中的恒等式，利用给定中央片后两半边独立和反射。有限圆先估计上式右边的原局部乘积，再把它转为真空。固定每隔四步的完整空间截面，分开的内部块条件独立。原平衡场作第一份，各块各有随机流，后续热浴保持各自条件律。块内八个读数可以相关。响应仅把正臂乘过去力、负臂乘未来力。含两侧邻片的成本直接读原帧。若误用同一臂，中心化独立符号的零响应可以被误读为一。

十列和后续二十三列的支撑都不超过八步。对有界夹心观测 \(|O|\le K\)，逐点核支配给夹心算子范数至多 \(K\)。展开其余时间的热迹并保留归一分母，在 \(S_8<.43\) 上与真空的差至多 \(K(.43^{27}+.43^{28})\)。每个原量另留 \(10^{-10}\) 数值余量。每条空间边在六向差中最多出现十二次，三向取平均后 \(|g_e|\le4\)，故 \(|S_e|\le(3+6\beta)/2\)。工作区间使用独立外链均值和 Student 近似，未证明有限热化误差或浮点误差的一致上界。[分层测量原理](https://arxiv.org/abs/hep-lat/0108014)

## 新的中央片试词

将 \(D=3(R-U)-5M,\ w=D/10000\)。本节 \(D\) 是实切片词，和上节刷新方差 \(D_c\) 分开。写 \(d=(-5,3)^\top\) 并定义
\[
 H=d^\top(G_0-G_1)d-9(A_0-A_1),\qquad
 B=d^\top[a_2-a_3-(G_1-G_2)j]+3(A_1-A_2)/64 .
\]
这两项分别等于 \(\mathcal E(D)\) 和 \(\langle D,(I-P)y^\circ\rangle\)。由 \(\mathcal E(y^\circ-w)\ge0\) 得
\[
 \boxed{15W_4/16-W_5\ \ge\
  S+(A_2-A_3)/4096+2B/10000-H/10^8 .}
\]
这是对整笔双重态损失的一次配方，不能再加同一损失的旧投影。相对固定系数，单方向全体实数系数的最优改善是 \((B-H/10000)^2/H\)，\(H=0\) 时取零。用 \(T=2B/10000-H/10^8\) 和 \(H\) 的同一工作区间，可在不另选试词时包围 \(B=5000(T+H/10^8)\) 和 \(B-H/10000=5000(T-H/10^8)\)。上端只约束这个方向的可见份额。
