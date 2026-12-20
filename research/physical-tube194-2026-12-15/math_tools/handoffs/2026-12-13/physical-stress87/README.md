# 第 87 轮物理应力分线

**现状。** 在同一十月 Wilson 提取上，得到从单条剪切到四维标量正谱的精确变换、真实平移荷对任意固定局域场词的逐能带约束、无隙时必需的四阶矩和方差下界。**尚未证明实际混合剪切的谱底严格为正。** 这份材料没有使用数值模拟替代实际提取，没有另选相或裸耦合轨道。

## 可交给主线的结论

固定 [十月公开提交的 WilsonExistence](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L142-L157) 中同一运行、请求阶次和加细。取混合表或一个支撑相的 \(D=J_{11}-J_{22}\)，\(C(t)=\langle D(te_0)D(0)\rangle,\ H(t)=t^6 C(t)\)，\(m=\inf\operatorname{supp}d\omega_C\)。混合 \(m\) 给每相 \(\Delta_\xi\ge m/2\)，且 \(m=0\) 等价于没有共同正隙。这里不将逐相严格正值自动提升到统一正值。[第 86 轮的接口核查](AUDIT.md) 未发现会改变这项换算的错误。

### 最少只读一张正方形上的两个四点

[SQUARE (137)–(142)](SQUARE.md) 以 \(x_\pm=\pm R e_0\) 为一条边，取双槽 \(W_1=J_{12}^-D^+,\ W_2=J_{23}^-J_{13}^+\)。令 \(P_i=-S(W_i(0)W_i(2Re_1))\)，\(C_{ij,*}=S(J_{ij}(0)J_{ij}(e_0))\)。原表有
\[
   \mathcal P_R=\frac{P_1}{C_{12,*}C(1)}
         +\frac{P_2}{C_{23,*}C_{13,*}}>0,\qquad
   \sqrt2\,m\ \le\liminf\frac{-\log\mathcal P_R}{2R}
       \le\limsup\frac{-\log\mathcal P_R}{2R}\ \le15m .
\]
两项各自非负，对角、非对角两类原格校准分别相消。因此只要在任意无界子列有 \(\mathcal P_R\lesssim e^{-2aR},\ a>0\)，就有所有支撑相 \(\Delta_\xi\ge a/30\)。**不需要倍比或方差前提**。证明用旋转 Ward、横向反射、复角带与固定双槽的正能谱。尚未证明原正方形读数有这个指数率。

[RECTANGLE (128)–(136)、(143)](RECTANGLE.md) 还给出了无隙必需的矩形下界。取 \(R=2^k,\ n=k+\lceil\log_2(C(1)/C(2R))\rceil,\ r=R/n\)。没有共同隙时 \(r\to\infty\)，并且
\[
     \liminf \frac{5 R^8 C(r/2) C(1)^2\mathcal P(R,r)}
                         {n^6 C(2R)^2}
                    \ge (15/(8\pi^2))^2.
\]
这里 \(\mathcal P(R,r)\) 把正方形的副本平移距离改成 \(r\)。若已有二点的任意逆幂下界，可直接改用 \(n=k\)。对于 \(C(t)\sim A t^{-p},\ p>8\) 的假想无隙尾，(143) 之后的估计给出纯连通四点的严格幂次下界。

### 限定同空间点、同极化时的欧氏行

[POINTS (124)–(127)](POINTS.md) 是最终的同空间点版本。对 \(R=2^k\)，每阶取 \(O(\log k)\) 个尺度 \(r=R/2^j\)，每个尺度取 \(N=(k\lceil\log_2(k+2)\rceil)^3\) 个互异有理时距 \(t_i=r(1+i/N)\)。只在同一空间点读双槽 \(D(r)D(2r+t_i)\) 的反射 Gram。每个尺度只取一条预先指定的正组合 \(Z_{k,j}\)，按 \(C(1)[C(2r)+2^{-N}C(1)]\) 归一。系数全有理，无需空间积分和观测矩阵求逆。

取 \(Z_k=\max_j Z_{k,j}\)。有隙时 \(Z_k\to0\)。无隙时，只要 \(C(R)^2C(4R)/C(2R)^3\) 有任意有限上界，就必有 \(\liminf Z_k>0\)。[ROWS (119)–(123)](ROWS.md) 给出准确系数，[EUCLIDEAN (113)–(118)](EUCLIDEAN.md) 给出从真实局域平移荷和原有序时间轮廓到有限二次型的证明。四点行虽然为正，展开后系数仍会有符号和大消去，(126) 给出了足够的逐点精度。尚未验证原 Wilson 读数在无界阶列上趋零。

### 一条曲线和两个确切的数值门槛

令 \(\lambda_\pm=2\pm2\sqrt{2/3}\)，在同一 \(C\) 上取
\[
  W(t)=t^{-6}\left[H(t)-
       \frac12\sum_{\pm}\int_1^\infty H(tu)
                            \lambda_\pm u^{-1-\lambda_\pm}du\right].
\]
[LIFT (1)–(8)](LIFT.md) 和 [SPECTRUM (30)–(32)](SPECTRUM.md) 证明 \(W\) 有四维正标量谱，完整去掉纵向光锥，\(0<W<C,\ m_W=m,\ \int_1^\infty t^5 W(t)dt<\infty\)。该谱的奇异部分恰好是原静止自旋二谱奇异部分的四倍。固定有限次伸缩组成的零总权非平凡线性组合无法普遍保正。

* [EXPOSED (9)–(16)](EXPOSED.md) 给出单曲线三点判据。若沿二倍列最终有 \(C(t)^2 C(4t)\le64 C(2t)^3\)，则 \(m>0\)，(12) 给显式下界。只证明上极限至多 64 仍容许无隙。对 \(W\) 可以支付 (15) 所列的累计误差。
* [MASS (33)–(40)](MASS.md) 的 \(\mathcal V(t)\) 是在 \(W\) 的正标量壳概率下 \(t\sqrt s\) 的方差，由 (35) 直接从正时间曲线和导数得到。无隙时有任意大的 \(t\) 满足
\[
     \mathcal V(t)>V(6+1/\log t)+1/\log^2 t,\quad
      V(6)=4.482471765424\ldots,\qquad V'(6)=1.007404044053\ldots .
\]
  [COMPARISON (46)–(51)](COMPARISON.md) 将方差超过界的部分通过显式正卷积扣入质量下界。若无隙且 \(\limsup\mathcal V\le V(6)\)，[LONGITUDINAL (52)–(55)](LONGITUDINAL.md) 迫使全部归一应力二点连同各固定阶导数趋于单个纵向张量，所有附加联合逆矩均发散。这个二点极限不要求原理论含有局域自由标量。
* [CUMULATIVE (106)–(112)](CUMULATIVE.md) 将累计比较的正超额系数改为 1，并允许按 \(4/V(6)\) 抵扣低于门槛的部分。对所有时间窗的统一比较，这两个系数都有边界见证。特别若 \(e=[\mathcal V-V(6)]_+-(4/V(6))[V(6)-\mathcal V]_+\)，只须在长距有 \(\int_T^t e(s)ds/s\le\log\log t+\log\log\log t+O(1)\)，即能推出共同正隙。保留首个临界对数修正时见 (112)。

### 真正用到平移荷的限制

取 \(s\) 为质量平方，\(d\sigma\) 为真实静止 \(T_{12}\) 谱。令
\(S_N(h)=\int(1+\sqrt{s}/h)^{-N}d\sigma(s)\)。本段列出的界均作用于同一提取的原读数。

| 证明 | 已证内容与使用限制 |
|---|---|
| [CHARGE (56)–(68)](CHARGE.md) | 对空间双旋度用二次空间权实现时间荷，其真空谱只读自旋二，壳上无 \(1/s\) 损失。每个 \(d>2\) 有 \(H(dR)\lesssim R^{4+\epsilon}(R^2\sqrt{\sigma((0,M^2])}+e^{-RM})\)。若 \(H\) 慢变，每个 \(\delta>0\) 和充分小的 \(S\) 均有 \(\sigma((S^{3+\delta},S))\ge S^{6+\delta}\)。 |
| [ALLWORDS (81)–(88)](ALLWORDS.md) | 对任一固定原局域紧支撑光滑场词 \(A\)，\(\nu_A((h/2,h])\lesssim_{A,N,\epsilon} h^{-6-\epsilon} S_N(h)\)。证明用两次实 boost 合成空间荷、带偶次空间导数的实平均、左右楔在紧能带上的复快度拼接。若 \(\int s^{-2-\alpha}d\sigma<\infty\) 于低端且 \(\alpha>1\)，则每个 \(b<2\alpha-2\) 的正能逆矩有限。常数仍依赖词。 |
| [FOURTH (89)–(97)](FOURTH.md) | 若 \(C(t)^2 C(4t)/C(2t)^3\) 在长距有任意有限上界，则 \(R^8 C(4R)U_R\gtrsim e^{-12mR}\)。\(U_R\) 是同一实 Minkowski 剪切涂抹的归一四阶矩。无论有隙与否，\(\log U_R=o(R)\)。给定上述倍比界后，该乘积下极限为零与 \(m>0\) 等价。 |
| [SINGLE (98)–(101)](SINGLE.md) | 原混合表及各相都有 \(C(R)\lesssim R^{8+\epsilon}\mathfrak W_N(R)\)，其中 \(\mathfrak W_N\) 是 \(W\) 的显式正平均。若 \(\limsup\mathcal V<\infty\)，则 \(m>0\) 与 \(\liminf R^8 W(R)U_R=0\) 等价。这仅要求有限方差上极限，但要另控实际四点。 |

### 伸缩与同相原场

1. [TRACE (17)–(23)](TRACE.md) 从原平移和旋转壳算出伸缩公式。\(-t C'-8C\) 由挖球迹积分、两端内球角修正及外通量给出。自由标量核查有 \(B/C=-1\)，不能擅自删去内球项。外层先作球平均后，外通量在无穷远等于交叉谱的纵向原子乘三。
2. [DIFFERENCE (24)–(29)](DIFFERENCE.md) 利用带符号轴置换群中对角无迹表示在四级商的重数一，在两时距或两相间消去未知的内球系数。[STRONG (41)–(45)](STRONG.md) 用同一 Core 的双簇 OPE 加强到 OS 反射范数，给 \(O(r^{2-\epsilon})\) 的缓冲误差。任意固定 \(\kappa>0,\ r=e^{-\kappa t}\) 的两份紧球读数之差除以 \(t\) 趋于 \(m\)。检验仍需给出其实际大小或符号。
3. [GRAM (73)–(80)](GRAM.md) 沿用 [MUNTZ](../physical-shear86/MUNTZ.md) 的逆 Gram \(D_n\)。任意互异节点 \(t_i\in[l,u]\)，置 \(L_n=2\sum_i t_i\)。有 \(c=(\pi^2 C(2l)/5760)\lim L_n^6D_n\)，若 \(H\) 慢变还有 \(D_n\sim720 C(L_n)/C(2l)\)。对任一 \(p>0\)，\(\sum n^{p-1} D_n<\infty\) 等价于 \(\int_1^\infty t^{p-1} C(t)dt<\infty\)。这些是精确数据的极限，未经误差控制的矩阵求逆不提供可靠的数值证书。

## 反向对照

* [SEPARATION (69)–(72)](SEPARATION.md) 中三组正谱的整条 \(C\) 完全相同，但自旋二的额外逆矩指数依次为 \(\infty,4,0\)。第一组违反真实荷约束。后两组通过已列的数值约束，尚无高点实现。
* [SINGLE §3](SINGLE.md) 以质量平方 \(e^{-10^j}\) 和逆矩权 \(j^{-2}\) 给出单曲线层面已被排除的无隙例。即使改换迹与自旋二的分配，也无法保持该整条 \(C\) 并通过 (98)。
* [FLAT (102)–(105)](FLAT.md) 用二倍无穷乘积同时消掉幂矩及对数矩。两个正守恒张量谱的 \(m_D=m_2\) 分别等于 1 和 0，而全张量二点的任一固定阶导数之差在短距为 \(O(\exp[-c_\gamma\log^2(1/r)])\)。它们保留实际的两个紫外首项。单靠二点的所有渐近阶仍不能分辨这两个谱底。

## 复算

在项目根目录运行下列两条命令。第一条只用 Python 标准库，第二条另用 SciPy 和 mpmath。均不读提取数据、不写文件，不需要联网。

~~~bash
python3 -B math_tools/handoffs/2026-12-13/physical-stress87/check.py
python3 -B math_tools/handoffs/2026-12-13/physical-stress87/check.py --numeric
~~~

[rows.py](rows.py) 单独生成 [POINTS (127)](POINTS.md) 的有理系数。下列命令依次列出阶数对应的尺寸、首阶右上角条目和首阶完整上三角。后两项的精确分子分母用十六进制输出。上三角输出为 CSV，非对角项参与合并时取两倍实部。

~~~bash
python3 -B math_tools/handoffs/2026-12-13/physical-stress87/rows.py --k 2
python3 -B math_tools/handoffs/2026-12-13/physical-stress87/rows.py --k 1 --entry 1 8
python3 -B math_tools/handoffs/2026-12-13/physical-stress87/rows.py --k 1 --full
~~~

[check.py](check.py) 验证有理系数及严格不等式，包括 384 个带符号置换、24 方向四次球面积分、40 项 Abel 系数、12 套 Müntz 正交系、1,500 个自旋二收缩、125 个横向极化、16 阶有限乘积的幂矩与对数矩。数值部分另取单壳积分、楔区空间导数的振荡和正积分、临界对数模型及最高 96 阶 Gram。运行结果见 [CHECKS](CHECKS.md)。这些是纸面证明的独立复算，未把有限测试当成实际长距数据。来源、限制和外部文献的筛选见 [AUDIT](AUDIT.md)。

