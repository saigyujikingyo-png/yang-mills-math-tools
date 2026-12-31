# 对径条件平均与原圆的时间零频

本页从 [#109 的同圆比较](../../2026-12-14/physical-bath109/CHAIN.md) 和 [#110 的一阶矩](../physical-arc110/SIGNS.md) 出发。只用原整圆热浴。结论包括单片的时间零频热流下端，以及任意足够短的固定比例两片的时间零频硬窗下端。单片的固定硬窗另见[静态条件和反查](CUT.md)。

## 1　有限格命题

沿用 [B1](../../2026-12-14/physical-bath109/CHAIN.md) 的 \(l=8d,\ w,\ m=\lfloor d/w\rfloor,\ b,\ H\)，以及 [S1](../physical-arc110/SIGNS.md) 的 \(T,K,K_-,g,\psi,\nu\)。假定块表保持所选空间半移。若还保持时间平移，时间零频和热浴谱窗可作联合投影。记
\[
 \begin{split}
 f&=\operatorname{sign}\psi,\qquad F_s=f(X_s),\qquad
 q=2\nu^l/K(l),\\
 G_\tau&=E[F_{\tau+2d}\mid X_\tau,X_{\tau+4d}],\qquad
 v=\min(1,2K_-(2d)/K(l)),\\
 R_s&=E[F_s\mid X_{s-a},X_{s+a}],\qquad
 v_a=\min(1,2K_-(a)/K(l)),\\
 Z_s&=F_s\,\mathbf1_{\{|R_s|>\zeta\}},\qquad \zeta=q/(8v).
 \end{split}                                                       \tag{C1}
\]
这里 \(1\le a\le d\) 为格步数。\(G_\tau,R_s\) 只读式中各自的两片，\(Z_s\) 读三片。各函数实、Gauss 不变、半移奇，模至多一。用横线表示在整个时间圆上的平移平均，例如 \(\bar F=l^{-1}\sum_s F_s\) 就是单片输入 \(F_0\) 在时间零频上的正交投影。

以下参数都可直接在有限格上选。取正整数 \(p,J\)，令
\[
 \begin{gathered}
 r=(2p+1)w\le a,\qquad
 \epsilon=\frac{4(a+r)+2J}{l}\le\frac q{16v},\\
 L=\log(16\sqrt{vv_a}/q),\qquad n=\lfloor p^2/L\rfloor,\qquad
 2n+1\ge16vv_a/q^2,\\
 D=\frac{b m^2}{2(2n+1)},\qquad
 \eta=\frac q{8v_a},\qquad
 \alpha_*=\frac{\eta q^2}{128Dv^2},\qquad
 \Lambda_*=\frac{64Dvv_a}{q^2\zeta},\qquad
 \Pi_\Lambda=\mathbf1_{[0,\Lambda/m^2]}(H).
 \end{gathered}                                                     \tag{C2}
\]
则有
\[
 \boxed{\begin{aligned}
 \langle\bar F,e^{-\alpha m^2H}\bar F\rangle&\ge\frac{q^2}{64v}
                                  &&(0\le\alpha\le\alpha_*),\\
 \min\{\|\Pi_\Lambda\bar R\|_2^2,\|\Pi_\Lambda\bar Z\|_2^2\}
                         &\ge\frac{q^2}{64v}&&(\Lambda\ge\Lambda_*).
 \end{aligned}}                                                     \tag{C3}
\]
第二行只检验 \(\bar R\) 时可删去 \(\Lambda_*\) 分母中的 \(\zeta\)。任一行都允许把相应横线换成**任意**确定的凸组合，包括只取一个时刻。特别地，第一行同时给所有非负时间权重，不用给时间零频的其它动量求和。

还有一个同圆试函数 \(U\)，实、Gauss 不变、半移奇，满足
\[
 \begin{split}
 |U|&\le1,\qquad \Pr(U\ne0)\le lv/(\eta J),\qquad
       \|U\|_2^2\le v,\qquad m^2\langle U,HU\rangle\le Dv,\\
 \min\{\langle F_s,U\rangle,\langle R_s,U\rangle\}&\ge q/4
             \quad\text{对每个 }s,\qquad \|U\|_2^2\ge q^2/(16v_a).
 \end{split}                                                       \tag{C4}
\]
表在时间平移下不变时，\(U\) 可取为严格时间平移不变。这里的同圆生成元一直是 \(H\)。证明出现的局部冻结和补项只用于构造试函数。

## 2　对径两片给出所有时刻的相关

关键是反向半圆的中点给出**同一个** \(G_\tau\)。两个半圆上给两端的条件分布经时间反射相同，内部条件独立。因此对任意 \(s\)，取不含 \(s\) 的那个开半圆的中点 \(z\)；若 \(s\) 本身是端点则任选一边。于是
\[
 \langle F_s,G_\tau\rangle=E F_s F_z\ge E F_0F_{4d}
                              =E G_\tau^2\ge q.                    \tag{C5}
\]
中间的不等号来自 \(\operatorname{Tr}(T^sM_fT^{l-s}M_f)\) 关于分隔格步在中点最小。展开后配对 \(i,j\) 和 \(j,i\)，用算术几何平均即可，包括分隔为零时的零根。末式用 [B6](../../2026-12-14/physical-bath109/ODD.md)。由 [S2](../physical-arc110/SIGNS.md) 同一证明，把两段半宽分别换成 \(2d,a\)，其余弧长为 \(l-4d,l-2a\)，有
\[
 E|G_\tau|\le v,\qquad E|R_s|\le v_a,\qquad q\le v\le v_a .
\]
因此 (C5) 有一个额外用途。对临近任一端点的少数时刻，舍掉该正相关至多需要按 \(v\) 收费。这一步不使用趋零物理时长上的 \(K_-\) 一致有界。

## 3　只在两端附近放墙

固定 \(\tau\)，在 \(\tau,\tau+4d\) 各自的两侧放分点，偏移为
\(iw,\ -(2p+1)\le i\le 2p+1\)。冻结偶数分点的空间片为 \(E\)，冻结奇数分点的空间片为 \(O\)，最外两端属于 \(O\)。以 \(\mathcal D_\tau\) 表示这两段闭区间的所有空间边加上段内各跳的时间边。各段包含左右端的空间边，不包含从右端出发的时间边。

每块最多遇到一张分点片。像 [B2](../../2026-12-14/physical-bath109/CHAIN.md) 那样，将每个块分到不触及本组冻结片的一组，补该组未冻结边的极小单边速率，记
\[
 B=R_E R_O R_E,\qquad A_0=(I+H_O/b)^{-1},\qquad
 z_\tau=B^nG_\tau,\qquad h_\tau=A_0 z_\tau .
\]
这些算子可随 \(\tau\) 改变。给定各组空间片就能切开各段，因为每一跳的时间边留在本跳内。\(R_E,R_O\) 恰为给各自冻结片的条件期望。\(z_\tau\) 只读 \(E\) 的片，\(A_0\) 保持 \(\mathcal D_\tau\) 可测性，因为 \(H_O\) 冻结所有最外端，即使一个块跨越某端，给定补集后的重抽也在端的两侧分解。[B2](../../2026-12-14/physical-bath109/CHAIN.md) 的交叉项估计和 [S4](../physical-arc110/SIGNS.md) 前的谱界给
\[
 \begin{split}
 \|h_\tau\|_\infty&\le1,\qquad \|h_\tau\|_1\le v,\qquad
 \|h_\tau\|_2^2\le v,\\
 \|h_\tau-z_\tau\|_2^2&\le v/(2n+1),\qquad
 m^2\langle h_\tau,Hh_\tau\rangle\le Dv .
 \end{split}                                                       \tag{C6}
\]
用到 \(G_\tau=R_EG_\tau\)，并在 \([0,1]\) 上用 \((1-x)x^{2n}\le(2n+1)^{-1}\)。

对一个时刻 \(s\)，若它到 \(\tau,\tau+4d\) 的循环距离都严格大于 \(a+r\)，称这对位置分开。此时对任意 \(\mathcal D_\tau\) 可测的 \(V\)，有 \(\langle F_s,V\rangle=\langle R_s,V\rangle\)，也可在两边都乘以 \(\mathbf1_{\{|R_s|>\zeta\}}\)。对任意次数不超过 \(p\) 的多项式 \(P\) 有
\[
 \langle R_s,P(B)G_\tau\rangle
                   =P(1)\langle F_s,G_\tau\rangle .                \tag{C7}
\]
确实，每次交替给定另一组片，读数各自至多向两边推进一个分点。共至多 \(2p\) 次有效交替。每次重抽时，当前所读的片仍在各段本次最外冻结片的严格内侧，故与外面的 \(F_s\) 条件独立。这给出各次的内积不变。对任意次数，所得函数总是 \(\mathcal D_\tau\) 可测，所以还可把左边的 \(F_s\) 换成 \(R_s\)。

将 \(x^n\) 按 [B4](../../2026-12-14/physical-bath109/CHAIN.md) 的二项式余弦平均展开。次数超过 \(p\) 的概率至多 \(2e^{-p^2/n}\)，每项与原内积之差至多 \(2\sqrt{vv_a}\)。结合 (C5)–(C7)，分开时
\[
 \langle F_s,h_\tau\rangle=\langle R_s,h_\tau\rangle
       \ge q-4\sqrt{vv_a}\,e^{-p^2/n}-\sqrt{vv_a/(2n+1)}
       \ge q/2 .
\]
同样 \(\langle Z_s,h_\tau\rangle\ge q/2-\zeta v=3q/8\)。未分开时，三种内积的绝对值都至多 \(v\)。对每个 \(s\) 未分开的 \(\tau\) 比例至多 \([4(a+r)+2]/l\le\epsilon\)，所以
\[
 \min\{\langle R_s,\bar h\rangle,\langle Z_s,\bar h\rangle\}
               \ge 3q/8-\epsilon(v+3q/8)\ge q/4 .                 \tag{C8}
\]
凸性给 \(\|\bar h\|^2\le v,\ m^2\langle\bar h,H\bar h\rangle\le Dv\)。任意凸组合的 \(R_s,Z_s\) 的平方范数分别至多 \(v_a,v_a/\zeta\)。因此将 \(\bar h\) 换成 \(\Pi_\Lambda\bar h\)，(C8) 最多损失 \(\sqrt{Dv v_a/(\Lambda\zeta)}\le q/8\)。用 Cauchy 即得 (C3) 第二行。

## 4　先作短区间平均，再截断

置
\[
 k_\tau=J^{-1}\sum_{i=0}^{J-1}h_{\tau+i},\qquad
 u_\tau=\operatorname{sign}(k_\tau)(|k_\tau|-\eta)_+,\qquad
 U=l^{-1}\sum_\tau u_\tau .
\]
对给定的 \(s\)，除至多 \(\epsilon l\) 个 \(\tau\) 外，全部 \(J\) 对都分开。这是把两个禁区各向一侧延长 \(J-1\) 格。此时 \(k_\tau,u_\tau\) 都不读 \((s-a,s+a)\) 的内部及该弧的时间边。因此
\[
 \langle F_s,u_\tau\rangle
 =\langle R_s,u_\tau\rangle\ge q/2-\eta v_a=3q/8 .
\]
其它 \(\tau\) 对 \(F_s\) 或 \(R_s\) 都最多损失 \(v\)。如 (C8) 得两种内积都至少为 \(q/4\)，对 \(R_s\) 用 Cauchy 给出 \(\|U\|^2\ge q^2/(16v_a)\)。各次平均和实数上的 \(1\)-Lipschitz 截断都保持 (C6) 的幅度、矩、能量上界。若 \(U\ne0\)，必有某个 \(|k_\tau|>\eta\)，从而 \(l^{-1}\sum_\tau|h_\tau|>\eta J/l\)。由一阶矩得 (C4)。这里若先截断各项再直接平均，支撑概率不能由同一个论证控制。当表时间平移不变时，各分组可按平移搬运，故 \(U\) 也平移不变。

对每个 \(u_\tau\) 有 \(\Pr(u_\tau\ne0)\le v/\eta\)。由 [S5](../physical-arc110/SIGNS.md)，取 \(P_t=e^{-tH},\ 2t=\alpha m^2\)，则
\[
  \|P_tU-U\|_1\le l^{-1}\sum_\tau\|P_tu_\tau-u_\tau\|_1
       \le v\sqrt{2\alpha D/\eta}\le q/8 .
\]
因此每个 \(s\) 都有 \(\langle P_tF_s,U\rangle\ge q/8\)。任取凸组合后再用 Cauchy 得 (C3) 第一行。

## 5　实表上的单侧验收

采用 [#109 B8–B9](../../2026-12-14/physical-bath109/ODD.md) 和 [#110 S6](../physical-arc110/SIGNS.md) 的全部上游条件、同一立方短圆与原限序。若 \(\sup_j Q_j<\infty\) 且无严格初值，每个预定空间轴在充分晚的层上都能选同一有限格上的奇根，使 \(q\ge c_0/X_j,\ v\le C_0/X_j\)。对 \(b\) 统一有界、每个物理层内 \(m\to\infty\) 的任一块表，固定
\(0<\delta<c_0/(256C_0)\)，取 \(a=\lfloor\delta l\rfloor,\ p=\lfloor a/(4w)\rfloor,\ J=a\)。有 \(v_a\le C_\delta/X_j\)，只用固定短时的奇热迹，取整处可再用略短时长的单调性。于是 (C2) 最终可行，\(D,\Lambda_*,1/\alpha_*\) 有仅依赖固定选择的统一上端。

写 \(Y\) 为 \(\bar F,\bar R,\bar Z\) 中任一种，每一项的上确界都可仅对实 Gauss 单片奇读数 \(|f|\le1\) 取，\(R,Z\) 按 (C1) 构造。在 \(Z\) 中可把 \(\zeta\) 固定为 \(c_0/(8C_0)\)，同时在 \(\Lambda_*\) 用该较小值。则存在 \(c>0\) 和固定 \(\alpha>0\)，使
\[
 \begin{split}
 \liminf_j X_j\,\underline{\lim}_{\rm orig}\,
    \sup_f\langle\bar F,e^{-\alpha m^2H}\bar F\rangle&\ge c,\\
 \inf_{0<\delta<c_0/(256C_0)}
 \lim_{\Lambda\to\infty}\liminf_j X_j\,\underline{\lim}_{\rm orig}\,
    \sup_f\|\Pi_\Lambda Y\|^2&\ge c\qquad(Y=\bar R,\bar Z).
 \end{split}                                                       \tag{C9}
\]
对每个固定 \(\delta\) 可直接用某个有限 \(\Lambda_\delta\)，同一 \(c\) 无需依赖 \(\delta\)。常数 \(\Lambda_\delta\) 可以随片距缩小而增大。先固定物理比例，再作原格提取。上式没有交换 \(\delta\downarrow0\) 与原格极限。若表时间平移不变，各项只看时间零频，第一行比 [S6](../physical-arc110/SIGNS.md) 少收其余全部时间动量。对同类表，(C4) 还给出时间平移不变、有界、支撑概率至多 \(C/X_j\)、平方范数至少 \(c/X_j\) 的奇试函数，且 \(m^2\langle U,HU\rangle\le C\|U\|^2\)。

任一必要下端的消失都足以逆否出严格初值，再由[原相接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md) 回到指定支撑相共同正隙。本页没有证明实际 Wilson 冷端上的消失。两片条件平均 \(R_s\) 不能无代价换回 \(F_s\)。有关单片硬窗的附加条件、可变窗和放宽模型见 [CUT.md](CUT.md)。只读复算在 [check.py](check.py)。
