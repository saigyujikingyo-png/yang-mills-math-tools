# 单片固定硬窗的局部充分条件

本稿沿用 [B1](../../2026-12-14/physical-bath109/CHAIN.md)、[B8–B9](../../2026-12-14/physical-bath109/ODD.md) 的普通原圆、单位首根、Gauss 空间和限序。给出一个只用原时间圆上短弧更新的检验。其上界在[一个可逆正转移模型](MODEL.md)里成立，尽管该模型所有保留所需对径相关的单片都违反 [CUT 的两个静态充分条件](../physical-cut111/CUT.md)。尚未从 Wilson 的局域性和 B8 单独推出这个检验。

## 1　换一个有界奇单片

时间格步 \(l=8d\)，\(T\) 为单位首根实对称保正且半正定的片转移，\(g\) 为预定空间半移，\(K(t)=\operatorname{Tr} T^t,\ K_-(t)=\operatorname{Tr}[(1-g)T^t/2]\)。设实 Gauss 奇根 \(\psi\) 满足 \(T\psi=\nu\psi,\ \|\psi\|_{L^2(dx)}=1,\ \nu>0\)。片边缘为 \(\pi(dx)=T^l(x,x)dx/K(l)\)。对任何实 Gauss 奇单片 \(f,\ |f|\le1\)，设 \(F_s=f(X_s)\)，置
\[
 \ell_\psi(f)=\int f\psi\, T^{l/2}|\psi|\,dx,\qquad
 d_\psi=\langle|\psi|,T^{l/2}|\psi|\rangle\in[\nu^{l/2},1].
\]
则
\[
 E F_s F_{s+l/2}
 \ \ge\ \frac{2\nu^{l/2}}{K(l)}
           \langle f\psi,T^{l/2} f\psi\rangle
 \ \ge\ \frac{2\nu^{l/2}\ell_\psi(f)^2}{K(l)d_\psi} .\tag{F1}
\]
前式留两种次序中同一奇根，后式在半正定二次型中用 Cauchy。因而保留 \(\ell_\psi(f)\ge r>0\) 是线性约束，允许在部分片上改变符号。取 \(f=\operatorname{sign}\psi\) 时 \(\ell_\psi(f)=d_\psi\)。

若改取空间平移的复字符根 \(\psi\) 且 \(\chi(g)=-1\)，可直接选 \(\phi=\psi/|\psi|\)，零点置零。在
\(\operatorname{Tr}(T^{l/2}M_{\bar\phi} T^{l/2} M_\phi)\)
的非负谱和中，留以 \(\bar\psi\) 为输入的奇到偶项、以 \(\psi\) 为输出的偶到奇项，二者不交且各为 \(\nu^{l/2}d_\psi\)。因此 \(\Re\phi,\Im\phi\) 至少一个有 \(E F_sF_{s+l/2}\ge\nu^l/K(l)\)。若 \(\chi^2\ne1\)，平移不变性使两者的对径相关相同。要让两者的动态费用也相同，还要更新表保留该平移。这个选择只用一个共轭动量对。也可在 (F1) 对实根限制 \(f\) 属于指定几个半移的联合实字符，取 \(\psi\) 属于同一字符即可。

下文只用 \(E F_s F_{s+l/2}\ge q>0\)。给定确定时间权 \(\beta_s\ge0,\ \sum_s\beta_s=1\)，写 \(Y=\sum_s\beta_s F_s\)。令
\[
 H=\sum_D c_D Q_D,\quad Q_D=I-E[\,\cdot\mid U_{D^c}],\quad
 m=\lfloor d/w\rfloor,\quad A=m^2 H,\quad
 \Pi_\Lambda=\mathbf1_{[0,\Lambda]}(A).
\]
每个块的起点时间在 \(w\) 个连续层内，相碰速率和按 B1 计。由[时间零频 (C1)–(C3)](../physical-cut111/README.md) 的参数条件，
\[
 \langle Y,e^{-\alpha A}Y\rangle\ge p,\qquad
 p=q^2/(64v),\quad v=\min(1,2K_-(l/4)/K(l)),\quad
 0<\alpha\le\alpha_* .\tag{F2}
\]
该证明使用符号的地方只有对径相关下界，其余步骤用半移奇性及 \(|f|\le1\)。单一时刻也可采用 [S1](../physical-arc110/SIGNS.md) 自己的 \(p,\alpha\)。实际 B8–B9 加无严格初值时，对充分晚的层与原格可选 \(\nu^l\ge c_0>0,\ K(l)\asymp X_j,\ K_-(\delta l)\le C_\delta\) 于固定短时 \(\delta>0\)。若 (F1) 的 \(r>0\) 固定，用 \(q=2\nu^{l/2}r^2/K(l)\)，同一套墙和常数给 \(p\ge c/X_j\) 及固定 \(\alpha>0\)。这里 B1 的相碰速率和有统一上界，每个物理层内 \(m\to\infty\)。

## 2　只演化墙内，按碰墙的块收费

取 \(a\) 在 \(\lceil l/16\rceil\) 至 \(\lfloor l/8\rfloor\) 中。记 \(I_{s,a}\) 为开弧 \((s-a,s+a)\) 的空间边和该弧全部跳的时间边，\(C_{s,a}\) 另含两端的空间片。记
\[
 \begin{split}
 B_{s,a}&=E[\,\cdot\mid I_{s,a}^c],\quad R_{s,a}=B_{s,a}F_s,\\
 A_{s,a}&=m^2\sum_{D\subset I_{s,a}} c_D Q_D,\quad
 V_{s,a}(u)=e^{-uA_{s,a}}F_s,\\
 \partial_{s,a}&=\{D:D\cap C_{s,a}\ne\varnothing,\ D\not\subset I_{s,a}\}.
 \end{split}
\]
原表的速率和整块保留，不把跨墙块切成两个重抽。基本面只碰相邻层，每一跳的时间边包含在该跳内。因此 \(V_{s,a}(u)\) 只读 \(C_{s,a}\)，\(R_{s,a}\) 只读端点。无需假定 \(A_{s,a}\) 在给定两端后遍历。以 \(\rho_{s,a}\) 为任意确定概率权，\(\sum_a\rho_{s,a}=\beta_s\)，写
\[
 \begin{split}
 \omega&=\max_D\sum_{s,a:D\in\partial_{s,a}}\rho_{s,a},\\
 \mathcal R_t(f)&=\sum_{s,a}\rho_{s,a}
             \|e^{-tA_{s,a}}(F_s-R_{s,a})\|_2^2,\\
 \mathcal J_t(f)&=\omega m^2\sum_{s,a}\rho_{s,a}
       \int_0^t\sum_{D\in\partial_{s,a}}c_D\|Q_D V_{s,a}(u)\|_2^2\,du,\\
 v_*&=\min\{1,2K_-(\lceil l/16\rceil)/K(l)\}.
 \end{split}\tag{F3}
\]
若没有块，取 \(\omega=0\)。对各 \(s\) 均匀选 \(N\) 个不同的半宽，有 \(\omega\le\min(1,2w/N)\)。确实一个碰墙块的起点时间包络必须包含两墙之一。若包络不碰墙，则它在开弧内或开弧外，无法既碰闭弧又有边不属于开弧。对各个 \(s\)，两种墙位分别至多 \(w\) 种。取全部允许的半宽后 \(\omega m^2=O(m)\)。

**有限格结论。** 对 \(0<t<\alpha/2\)，有
\[
 \boxed{\displaystyle
 \|\Pi_\Lambda Y\|_2^2
 \ \ge\ p-e^{-(\alpha-2t)\Lambda}
        \big(\sqrt{v_*+\mathcal R_t(f)}
                       +\sqrt{\mathcal J_t(f)/2}\big)^2 .}\tag{F4}
\]
实际的局部二次型还可更小。可将 \(\mathcal J_t\) 替换为
\[
  \mathcal J'_t=m^2\int_0^t \sum_D c_D
    \left\|\sum_{s,a:D\in\partial_{s,a}}\rho_{s,a} Q_D V_{s,a}(u)\right\|_2^2 du .
\]
此处 \(\mathcal J'_t\le\mathcal J_t\) 由带权 Cauchy。使用 \(\mathcal J_t\) 时不需要把相异墙位的随机变量拼在一起算。对单个碰墙块，\(Q_D V\) 仅多用该块及与它共面的外邻边。条件方差可用同一补场下两次独立重抽的差平方除二读取。

**证明。** 给定 \(Z\in L^2,\ \|Z\|_2=1\)，对 \(e^{-(t-u)A}V_{s,a}(u)\) 求导并在 \(0\le u\le t\) 积分。因不碰 \(C_{s,a}\) 的块在 \(V_{s,a}\) 上为零，得
\[
 \left\langle Z,\sum_{s,a}\rho_{s,a}V_{s,a}(t)-e^{-tA}Y\right\rangle
 =
 m^2\int_0^t\sum_D c_D
 \left\langle Q_De^{-(t-u)A}Z,\
 \sum_{s,a:D\in\partial_{s,a}}\rho_{s,a}Q_DV_{s,a}(u)\right\rangle du .
\]
右边至多为 \(\sqrt{\mathcal J'_t/2}\)，因为
\(\int_0^t\langle e^{-vA}Z,Ae^{-vA}Z\rangle\,dv=(1-\|e^{-tA}Z\|^2)/2\)。
另一方面 \(A_{s,a} B_{s,a}=0\)，由正交和 [S2](../physical-arc110/SIGNS.md) 得
\[
 \left\|\sum_{s,a}\rho_{s,a} V_{s,a}(t)\right\|^2
 \le\sum_{s,a}\rho_{s,a}\|V_{s,a}(t)\|^2
 =\sum_{s,a}\rho_{s,a}\|R_{s,a}\|^2+\mathcal R_t
 \le v_*+\mathcal R_t.
\]
这给原热浴在较早时刻 \(2t\) 的上界。把 (F2) 的谱和在 \(\Lambda\) 处分开，高端使用这一较早时刻，得到 (F4)。全程没有借用整圆与冻结弧的半群序。

## 3　怎样在原限序验收

在 B8–B9 加无严格初值的条件下，任取固定 \(r\in(0,\sqrt{c_0})\)，按第 1 节选好 \(\alpha\)，再固定 \(0<t<\alpha/2\)。若对选定轴、表、时间权及墙位权，可以在各层充分晚原格上选奇根和一个满足 (F1) 线性约束的读数，使
\[
 \boxed{\qquad \mathcal R_t(f)+\mathcal J_t(f)\le C/X_j ,\qquad}\tag{F5}
\]
则 (F4) 给某个与层无关的 \(\Lambda,c>0\)，满足 \(X_j\|\Pi_\Lambda Y\|^2\ge c\)。任意单一时刻适用。时间平移不变时取均匀时间权，可直接在零频中验收。实际选择半宽时可按每个物理层先对齐再加细，以稍短固定正时长夹住整数格步。先取原极限再送 \(j\) 增大。

反过来，若沿一列格使任一固定 \(\Lambda\) 的 \(X_j\sup_f\|\Pi_\Lambda Y\|^2\) 趋零，上确界取全体有界实 Gauss 奇单片，则沿该列 **每个** 固定 \(0<t<\alpha/2\) 都要求
\[
 X_j\inf_{\psi,f,\rho}(\mathcal R_t(f)+\mathcal J'_t(f))\longrightarrow\infty .
\]
这里相同的上游常数、\(\nu^l\ge c_0\)、\(\ell_\psi(f)\ge r\) 和 \(\sum_a\rho_{s,a}=\beta_s\) 全部保留。否则沿有界子列选近极小项，按 (F4) 固定一个足够大的窗即可矛盾。该结论说的是同一列同时消失。只给逐窗的原下极限时，可按递增整数窗取对角列。

**换观测的对偶验收。** 固定 \(\psi,\rho\)。将 (F3) 两项中的线性映射按权重平方根排成一列 \(S\)，以直和及时间 \(L^2\) 为值空间 \(\mathcal H\)，则 \(\|Sf\|^2=\mathcal R_t(f)+\mathcal J_t(f)\)。取定义域为片 \(L^2(\pi)\) 的实 Gauss 奇子空间，\(S^*\) 取回到该子空间的伴随。记 \(w_\psi=d(\psi T^{l/2}|\psi|\,dx)/d\pi\)。任意 \(B>0\) 均有
\[
 \sup_{\substack{f\ {\rm 实\,Gauss\,奇},\ |f|\le1\\ \|Sf\|\le B}}
       \ell_\psi(f)
   =\inf_{z\in\mathcal H}
       \left(\|w_\psi-S^*z\|_{L^1(\pi)}+B\|z\|_{\mathcal H}\right).\tag{F6}
\]
上端直接用 Hölder。下端把 \(f\mapsto\ell_\psi(f)\) 视为在图 \((f,Sf/B)\) 上的泛函，范数取两分量范数 \(L^\infty,\mathcal H\) 的最大值。Hahn–Banach 等范延拓，第二分量写成 \(Bz\)。在图上相减后第一分量必由 \(w_\psi-S^*z\) 表示，它的符号仍是允许的实 Gauss 奇读数，故范数恰为所写一阶矩。这也说明没有把一般 \(L^\infty\) 对偶都认作 \(L^1\)。给右侧 \(B=C/\sqrt{X_j}\) 时，若该下确界严格高于 \(r\)，便能选到 (F5) 的输入。也可将 \(S\) 中的碰墙分量改为 \(\mathcal J'_t\) 所用的联合映射。

**可省掉碰墙项的另一条充分条件。** 若能控制冻结弧在零附近的全部短时贡献，则
\[
 \begin{split}
 \langle Y,e^{-2tA}Y\rangle
 &\le C_t\langle Y,(I+A)^{-1}Y\rangle\\
 &\le C_t\sum_{s,a}\rho_{s,a}\langle F_s,(I+A_{s,a})^{-1}F_s\rangle\\
 &\le C_t\left(v_*+\int_0^\infty e^{-u}\mathcal R_{u/2}(f)\,du\right),
 \qquad C_t=\sup_{x\ge0}(1+x)e^{-2tx}.
 \end{split}\tag{F7}
\]
中间先用二次型凸性，再用 \(A\ge A_{s,a}\) 给出的预解式序。若积分为 \(O(1/X_j)\)，同样得到固定硬窗。该上界允许对有 (F2) 的更快块表沿用同一小表作比较，要求双方用相同的加速尺度。

[模型 §5](MODEL.md)证明即使对原指定单片，(F5) 也能在 (F7) 的整圆预解式和静态时间平均费用同时过大时成立。两种动态检验都涉及指定更新的局部估计。没有从 [B24 的共面二边隙](../../2026-12-14/physical-bath109/AUDIT.md) 得到 (F5)，也没有构造 Wilson 反例。

## 4　只读复算

从项目根执行以下命令，只用 Python 标准库，无文件写入。

~~~sh
python3 -B math_tools/handoffs/2026-12-15/physical-fixed112/check.py
~~~

复算包括循环墙位计数、非交换更新的离散 Duhamel 恒等式、(F6) 的有限例、模型的符号条件律、传递展开、吸收时间、(M3) 单段的重叠及能量和宏观尺度取值。有限检验不承担物理层极限。
