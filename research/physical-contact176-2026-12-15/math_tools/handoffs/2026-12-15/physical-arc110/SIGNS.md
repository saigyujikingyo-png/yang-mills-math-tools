# 单片半移符号在原热浴下的有限时间相关

沿用 [重叠块 (B1)–(B5)](../../2026-12-14/physical-bath109/CHAIN.md) 和[奇符号 (B6)–(B9)](../../2026-12-14/physical-bath109/ODD.md)。先在一张普通有限格上做。格步周长 \(l=8d\)，\(g\) 为任一空间轴半周期平移，\(T\) 是片转移除以普通最大根，\(K(t)=\operatorname{Tr}T^t,\ K_-(t)=\operatorname{Tr}P_-T^t,\ P_\pm=(I\pm g)/2\)。\(H\) 是同一整圆 (B1) 的热浴生成元，块时间宽度至多 \(w\le d\)，\(m=\lfloor d/w\rfloor\)，相碰率和上界加一记 \(b\)。保留原速率。证明不增添宏观弧重抽。

选 \(T\) 的任一实归一半移奇本征函数 \(\psi\)，\(T\psi=\nu\psi,\ \nu>0\)。设
\[
 f=\operatorname{sign}\psi,\quad F=f(X_0),\quad
 G_i=E[f(X_{4di})\mid X_{4di-d},X_{4di+d}]\quad (i=0,1).
\]
零点取零。输入各为 Gauss 可测，且 \(f,G_i\) 半移奇。由原热核逐点非负及两边的内弧条件独立，
\[
 E G_0G_1=E F f(X_{4d})\ge q=\frac{2\nu^l}{K(l)}.
\]
本页给出只用一张中心片的原热浴自相关下端。取
\[
 v=\min\left\{1,\frac{2 K_-(d)}{K(l)}\right\},\qquad
 \eta=\frac q{8v},\quad L=\log(8v/q),\quad
 n=\lfloor (m-1)^2/L\rfloor .
\]
则在 \(2n+1\ge16(v/q)^2\) 时，
\[
 \boxed{\displaystyle
      \langle F,e^{-\alpha m^2 H} F\rangle
                 \ge {q^2\over256v}\,,\qquad
                0\le\alpha\le {\eta^4\over 16bL}.}                 \tag{S1}
\]
这是正时间平衡起点的单片自相关，允许任意有限格相关的符号和任意 \(X\) 大小。大时间 \(H\) 的热迹未被使用。

## 1　两端预测的绝对一阶矩

在片 Haar 空间记 \(T_\pm^s=P_\pm T^s\)，核意义下 \(0\le T_+^s(x,y)\le [T^s(x,y)+T^s(gx,y)]/2\)，右边实际等号，且 \(|T_-^s|\le T_+^s\)。二者算子范数均至多一。置 \(v_-(x)=\sqrt{T_-^d(x,x)}\)，正半定性给 \(|T_-^d(x,z)|\le v_-(x)v_-(z)\)。于是
\[
 \begin{split}
 J&=T^d M_f T^d=T_+^d M_f T_-^d+T_-^d M_f T_+^d,\\
 K(l) E|G_i|&=\iint T^{6d}(x,y)|J(x,y)|\,dx\,dy\\
 &\le2\langle v_-,T^{6d} T_+^d v_-\rangle
      \le 2K_-(d).
 \end{split}                                                     \tag{S2}
\]
第一行由乘 \(f\) 交换字符，第二行用给两端的真实分母 \(T^{2d}\)。这个估计也适用于所有 \(|f|\le1\) 的半移奇单片。故 \(q\le E G_i^2\le E|G_i|\le v\)。这里读的是更短时长，\(v\) 与原 (B7) 的二阶矩上端各自成立。

## 2　先在另一侧构造试函数

以下的分点选择沿用分析侧提出的两条外弧做法。在整个证明中，两段内部及其时间边
\[
 D=(-d,d)\ \cup\ (3d,5d)
\]
都不包含四张端空间片。\(D\) 表示两弧内部的空间边和两弧每一跳的时间边，包括起点在左端的时间边。给定四端后，内外独立，\(E[F\mid D^c]=G_0\)。

只在 \([d,3d]\) 与 \([5d,7d]\) 两条外弧各放 \(2m\) 个小区间，每段至少 \(w\) 格，两弧都包含端点。以奇数分点的空间片为一组 \(E\)，偶数分点的空间片为另一组 \(O\)。与 (B1) 一样把每个块分给一组未触及的墙，在各组未冻结部分补总速率至多 \(1/2\) 的单边更新，记分和为 \(H_E,H_O\)。补项只用来定义比较算子。任一块碰至多一张分点片。冻结空间片就能切断两端，时间边分别属于每一跳，故
\(R_E=\Pi_{\ker H_E}\)、\(R_O=\Pi_{\ker H_O}\)
仍是分别给定各自墙的条件期望。令
\[
 B=R_E R_O R_E,\quad A_0=(1+H_O/b)^{-1}.
\]
这里 \(H_O\) 冻结四端。即使一块同时读到弧内外，其给定补集的重抽也按四端分开。故 \(A_0\) 把 \(D^c\) 可测函数仍送到该子空间。

对次数 \(\le m-1\) 的多项式有
\[
             \langle G_0,P(B) R_E G_1\rangle=P(1) E G_0G_1.      \tag{S3}
\]
从 \(G_1\) 所在四分之一圈的两端出发，第一次给 \(E\) 后只读两条外弧上紧邻该圈的两个奇数分点。再交替给 \(O,E\) 时，每次最多向另两端各推进一个分点。共 \(2m-1\) 次。每次落在 \(O\) 时保留 \(G_0\)。落在 \(E\) 时，上一步所读的偶数墙仍未到达 \(G_0\) 的两端，给定 \(E\) 后它们与这两端条件独立。逐次用条件期望得到 (S3)。

设 \(z=B^nR_E G_1,\ h=A_0 z\)。两者均只读 \(D^c\)。二者都满足
\[
        \|h\|_\infty\le1,\qquad \|h\|_1\le v,\qquad \|h\|^2\le v
\]
及对 \(z\) 的同式，因为 \(B,A_0,R_E\) 是保平衡的马尔可夫算子。以 \(x=\cos^2(\theta/2)\) 作变量，\(x^n\) 是 \(\cos(J\theta)\) 的平均，\(2J\) 为 \(2n\) 个独立公平号之和。对 \(|J|\le m-1\) 的项用 (S3)，其余每项最多扣 \(2v\)。所以
\[
 \langle G_0,z\rangle\ge q-4v e^{-(m-1)^2/n}\ge q/2 .
\]
由 (B2) 与 \((1-x)x^{2n}\le1/(2n+1)\)，有
\[
 \langle F,h\rangle=\langle G_0,h\rangle\ge q/2-v/\sqrt{2n+1}\ge q/4,\qquad
       m^2\langle h,Hh\rangle\le 2 b L v .                         \tag{S4}
\]
确实 \(2n+1\ge16(v/q)^2\) 保证 \(m\ge2\) 且
\(m^2/(2n+1)\le4L\)。

## 3　用支撑概率控制整个热流的尾

取 \(u=\operatorname{sign}(h)(|h|-\eta)_+\)，\(A=\{|h|>\eta\}\)。
\[
 \Pr(A)\le v/\eta,\qquad
 \langle F,u\rangle=\langle G_0,u\rangle\ge q/4-\eta E|G_0|\ge q/8 .
\]
第二式必须先给 \(D^c\)，仅用 \(\|F\|_\infty\) 会多付一份与 \(X\) 无关的量。截断和再取绝对值均为实直线上的 \(1\)-Lipschitz 变换，所以
\[
       \mathcal E(|u|)\le\mathcal E(u)\le\mathcal E(h),
       \qquad \mathcal E(v')=\langle v',Hv'\rangle .
\]
写 \(P_t=e^{-tH}\)。对任一平方可积、支撑在 \(A\) 上的 \(u\)，平衡性和保正性给
\[
\begin{split}
 \|(P_t-I)u\|_1
 &\le\sqrt{\Pr(A)}\,\|(P_t-I)u\|_2+\int_{A^c} P_t|u|\\
 &=\sqrt{\Pr(A)}\,\|(P_t-I)u\|_2+\int_A(|u|-P_t|u|)\\
 &\le2\sqrt{\Pr(A)\,t\,\mathcal E(u)} .                            \tag{S5}
\end{split}
\]
用的是 \((1-e^{-x})^2\le x\)。在 \(t=\alpha m^2/2\) 时，末端至多
\(2v\sqrt{\alpha b L/\eta}\le v\eta/2=q/16\)，因 \(\eta\le1\)。于是
\(\langle P_t F,u\rangle\ge q/16\)。由 \(\|u\|^2\le v\) 和 Cauchy 得到 (S1)。

## 4　按真实限序得到的门槛

取等边空间 \(u_j^3\) 和普通时间 \(u_j/2\)，\(u_j=2^j u_0\)，在[第 109 轮 (B8)](../../2026-12-14/physical-bath109/ODD.md) 的同一相容历史中假设
\(\sup_j Q_j<\infty\)。若无严格初值，则对任一固定轴、任一 (B1) 族，\(b\) 有统一上端且每层 \(m\) 沿原格趋于无穷时，都有 \(c,\alpha_0>0\) 使得
\[
 \boxed{\displaystyle\liminf_{j\to\infty}
  X_j\ \underline{\lim}_{\rm orig}\,
       \sup_{\substack{|f|\le1,\ gf=-f\\ f\ \text{实 Gauss 单片}}}
       \langle f(X_0),e^{-\alpha_0 m^2 H} f(X_0)\rangle\ge c .}   \tag{S6}
\]
(B8) 的正紧时长上端也在 \(1/8\) 成立，来自[有标记热和 (3)](../../2026-12-14/physical-mark107/README.md)和同一立方版。故 \(q\ge c_1/X_j,\ v\le C_1/X_j\)，选择 \(\alpha_0\) 与层无关。极限先固定物理层再在每个充分大原盒上加细、沿原序扩盒。每个符号只读一片，允许随格改变，两个读数用同一个符号。按谱测度的 Jensen 不等式，
\[
 \langle F,e^{-\alpha m^2H}F\rangle\ge
  (q^2/(256v))^{\max(1,\alpha/\alpha_0)}
\]
对保证 (S1) 的同一批格和 \(\alpha\ge0\) 成立，可在变量 \(e^{-\alpha_0 m^2H}\) 的零点补足质量到一。若在一列层上对每个固定 \(\alpha>0\) 证得 (S6) 左边趋零，即有[严格初值和原相共同正隙](../../2026-12-14/physical-roofaudit100/BRIDGE.md)。

任一有限时下端 \(p\) 给 \(\|\mathbf1_{[0,\Lambda/m^2]}(H)F\|^2\ge p-e^{-\alpha\Lambda}\)。在 (S6) 中可取 \(\Lambda\asymp1+\log X_j\)。若要让 \(\Lambda\) 独立于 \(j\)，单靠这条换算还不够。也没有从局部共面二边隙推出 (S6) 的消失。

## 5　同样的符号在大网往返后

在 [ROUND (18)](../physical-wilson110/ROUND.md) 的基本 \(SU(2)\) 原格及任一合格网表上，记 \(P\) 为原网往返，\(D_1=I-P\)。用同页给定的 \(m,w\) 和整层短窗热浴 \(H_w\)，令 \(C_*\ge1\) 为 (18) 的常数。对 (S4) 的同一截断 \(u\)，
\[
 m^2\langle u,D_1 u\rangle\le 2C_*bLv+m^2\epsilon_a .
\]
这里不把坏场项除以 \(v\) 后作联合极限。固定物理层先加细，此时 \(q,v\) 有正下端，故在该层的充分晚原格上右端至多 \(4C_* bLv\)。对 \(n_0=\lfloor\tau m^2/2\rfloor\)，(S5) 以 \(P^{n_0}\) 代 \(P_t\)，并把 \(t\mathcal E(u)\) 换成 \(n_0\langle u,D_1u\rangle\)，仍成立。证明用 \(0\le P\le I\)、\((1-x^{n_0})^2\le n_0(1-x)\) 以及保正平衡。将 \(n_0\) 改为向上取整，充分细时仍有 \(n_0\le\tau m^2\)。因此固定 \(\tau>0\) 且 \(\tau\le\eta^4/(64C_* bL)\) 时，
\[
 \left\langle F,P^{\lfloor\tau m^2\rfloor}F\right\rangle
 \ \ge\ \|P^{n_0}F\|_2^2\ \ge\ q^2/(256v).                     \tag{S7}
\]
与 (S6) 一样可以取固定的 \(\tau_0>0\)，其余 \(0<\tau\le\tau_0\) 也成立。输入仍是一张中心片上的同一个有界符号。若需要**任何**固定 \(\tau>0\) 下都保留 \(1/X\) 量级，则 [ROUND (20)](../physical-wilson110/ROUND.md) 的两片条件平均仍有其独立用途。

分析侧另给出了外弧投影的预解式，在此也核对其适用域。取 \(N=2m-1\)，\(p(\cos^2\theta)=\sin(N\theta)/(N\sin\theta)\)，则 \(\deg p=m-1,\ |p|\le1,\ (1-x)p^2\le1/N^2\)。在 (S3) 代 \(z=p(B)R_EG_1\)，再用 (B2)，可取 \(\|h\|^2\le v,\ Q_Dh=0,\ \langle h,Hh\rangle\le bv/(2N^2)\) 及 \(\langle F,h\rangle\ge q-v/N\)，其中 \(Q_D=I-E[\cdot\mid D^c]\)。故
\[
 \left\langle F,(I+\alpha m^2H)^{-1}F\right\rangle
 \ge (q-v/N)_+^2/[v(1+\alpha b m^2/(2N^2))] .
\]
给 \(H'=H+\gamma Q_D,\ \gamma>0\) 及 \(\Pi'=\mathbf1_{[0,\Lambda/m^2]}(H')\)，先以 \(G_0\) 配对 \(h\)，再用
\(\|\Pi'(F-G_0)\|\le\|Q_D\Pi'\|\le\sqrt{\Lambda/(m^2\gamma)}\)，得到
\[
 \|\Pi'F\|\ge q/\sqrt v-\sqrt v(1+m\sqrt{b/(2\Lambda)})/N
                        -\sqrt{\Lambda/(m^2\gamma)} .
\]
所以在先固定 \(j\) 的限序内，新增宏观臂重抽后确可取与 \(j\) 无关的 \(\Lambda\)。算子序本身只比较预解式，不能用它倒推原 \(H\) 的同窗投影。
