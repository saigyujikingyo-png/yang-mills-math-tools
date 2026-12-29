# 第 275 轮　两次加密后没有移动的漏点

2026-12-29，式号 AGC。[斜带与原分母](math_tools/handoffs/2026-12-15/physical-gallerygate275/Slab.md) · [可数行与反演](math_tools/handoffs/2026-12-15/physical-gallerygate275/Rows.md) · [有限核验](math_tools/handoffs/2026-12-15/physical-gallerygate275/check.py) · [Lean 4](math_tools/handoffs/2026-12-15/physical-gallerygate275/Audit.lean) · [输入与边界](math_tools/handoffs/2026-12-15/physical-gallerygate275/INPUT.md)

在 [第 274 轮](math_tools/handoffs/2026-12-15/physical-canal274/README.md) 的假设下，**两套型域在每条正长闭弧上相同**。还可把 [第 273 轮](math_tools/handoffs/2026-12-15/physical-crossmesh273/Thin.md) 的单行局部检验直接接到稠密窗。证明不再要求额外的短时谱尾或对数能量上界。关键是用实际斜镜把一批纵向小窗与一批横向小窗放在同一条斜带。纵向通过时，每条出现横向失败的斜带都能收一个固定大于一的权重。

## 1　定理

同一原史、指定相传递，各向同性基本表示四维 \(SU(2)\) Wilson，正键概率 Haar，时间键全积，每正向面计一次，普通 Gauss 迹保留全部动量、扇区与重数。普通 S1 全尾有界支，在标准空间 \(4,8,32\) 的单位热概率上 \(X=(\sum p_j^2)^{-1}=O(1),\ X\sum p_j(Xp_j-1)^2=O(1)\)。沿用 [GLR](math_tools/handoffs/2026-12-15/physical-gallery266/README.md) 的正峰 DAP10 和横首 BU28。物理长度单位 \(2^j u_0\)。辅助盒 \((t,x,y,z)=(4,4,8,32)\)，前两轴同一实际格步数。每批有限布局、正余量和整步同定，晚外盒各取充分细原格，再升物理层取同一保热尾星限。下文网数、行数及窗宽的极限均在星限后。旁轴只在记号中省略。

记 \(\mathbb S=\mathbb R/4\mathbb Z,\ B_s=e^{-sH},\ Q=\operatorname{Dom}\sqrt H,\ K=\operatorname{Tr}B_4\)。沿 [LAC1–11](math_tools/handoffs/2026-12-15/physical-latticearc272/README.md) 取首部投影 \(R\)，所有 \(R\xi_j\ne0\) 的热理想之和投影 \(A\)，横零能参考 \(i\)。用 [XTH1–6](math_tools/handoffs/2026-12-15/physical-crossmesh273/Thin.md)、[CWL1–11](math_tools/handoffs/2026-12-15/physical-canal274/Wall.md) 的墙乘子。只在 \(RP\ne0,\ P=P_4^0\) 下陈述。这个条件在单底漏列时由 LAC9 给出。\(E_D\) 要求本行真开段内所有严格内置的单行乘子都取参考值 \(q_i\)，\(L_U\) 是稠密窗。对正长闭弧 \(U\)，含满圈，记
\[
\begin{split}
 E_U^{\rm loc}&=\bigvee_{\pi}\prod_{D\in\pi}E_{\operatorname{int}D},\qquad
 V(z)=\overline{\bigcup_{\delta>0}(Q\cap\operatorname{ran}E_{I_\delta(z)})}^{Q},\\
 D_U&=Q\cap\operatorname{ran}L_U,\qquad W_U=\bigcap_{z\in U}V(z),
 \qquad M_U=\operatorname{proj}\overline{W_U}^{\,2}.
\end{split}                                                        \tag{AGC1}
\]
\(I_\delta(z)\) 全宽 \(\delta\)，给 \(E\) 用开内部。分割有限、各段正长且短于一圈，切口可预设。型范数平方含二范平方和型能量。

**结论。** 同一活动部分上
\[
 \boxed{\quad AE_U^{\rm loc}=AL_U=AM_U,\qquad AD_U=AW_U.\quad}         \tag{AGC2}
\]
特别地，
\[
 \boxed{\quad A\overline{\bigcup_{\delta>0}D_{I_\delta(0)}}^{\,Q}
                =AV(0),\qquad
 AJ=A E_{\mathbb S}^{\rm loc}=A M_{\mathbb S},\quad J=L_{\mathbb S} .\quad}
                                                                        \tag{AGC3}
\]
活动部分的各列不必逐列属于首部像，最后一步用 [LZG4](math_tools/handoffs/2026-12-15/physical-lozenge265/README.md) 从首部过渡。这里没有把未分割的 \(E_U\) 换成 \(L_U\)，没有得到 \(AJ=AP\)。

## 2　为什么斜带能付费

先在普通原场上作，整圈没有首部插入。用 \(s=x-t,\ v=x+t\)。一条偶宽斜带的空核除去自身算子范数为 \(P_*\)，逐点非负，自伴正半定。令 \(C,D,D^*,F\) 分别为两向都通过、仅竖向通过、仅横向通过、都失败的同归一核。横向整批由竖向整批作带中线的实际反射。这给
\[
             P_*=C+D+D^*+F,\qquad C=C^*,\quad F=F^* .
\]
每份均逐核非负。无需单独的谱正性。则
\[
                   \boxed{\|C+\sqrt2 D\|_{\rm op}\le1.}             \tag{AGC4}
\]
对非负输入 \(f,g\)，记 \(r=\sqrt{f^2+g^2},\ h=f-g\)。对任意两状态的值 \(a,b=f(x),g(x)\) 及 \(c,d=f(y),g(y)\)，有
\[
 \max\{ad+bc,\ \sqrt2ad,\ \sqrt2bc,\ 0\}
             + (a-b)(c-d)/\sqrt2
 \le\sqrt{a^2+b^2}\sqrt{c^2+d^2}.                                  \tag{AGC5}
\]
前三个双线性式的矩阵分别是
\[
 \frac1{\sqrt2}\begin{pmatrix}1&\sqrt2-1\\\sqrt2-1&1\end{pmatrix},
 \quad
 \frac1{\sqrt2}\begin{pmatrix}1&1\\-1&1\end{pmatrix},
 \quad
 \frac1{\sqrt2}\begin{pmatrix}1&-1\\1&1\end{pmatrix}.
\]
后两只是正交矩阵，第一只是对称收缩。零项用 \(|a-b|\le\sqrt{a^2+b^2}\) 等。对应四只核逐项积分，转置后有
\[
 2\langle f,(C+\sqrt2 D)g\rangle
 \le \langle r,P_*r\rangle-2^{-1/2}\langle h,P_*h\rangle
 \le\|f\|^2+\|g\|^2.                                                \tag{AGC6}
\]
取非负单位输入即可，因为核保正。更小的非负权也可用。对一般这样的核，\(\sqrt2\) 已不能放大。取 \(P_*=vv^\top,\ v=(\sqrt p,\sqrt{1-p})\)，\(C\) 取对角，\(D\) 取严格上三角，\(F=0\)。令 \(T=C+zD\)，收缩要求
\[
  \det(I-T^*T)=p(1-p)((1+p)(2-p)-z^2)\ge0 .
                                                                    \tag{AGC7}
\]
让 \(p\downarrow0\) 即得。若删去谱正性，交换两点的空核、单向严格上三角的 \(D\) 已不容许任何 \(z>1\)。

多条互不重叠的斜带可以各用任意有限批，位置、窗宽和事件都可不同。每带只数一次。按[原格切法](math_tools/handoffs/2026-12-15/physical-gallerygate275/Slab.md)留下固定正宽的斜空程，\(N\) 为出现任一横向失败的带数，有
\[
     E_{\rm ordinary}\left[1_{\{\text{各带竖向全过}\}}
                    (\sqrt2)^N\right]\le C_0 .                       \tag{AGC8}
\]
常数不随批数、行数和斜带数增长。这是未重归一的期望。在带首部的局部律下只需失败数一致紧，见 AGT6–8。

## 3　从一条斜投影到原墙

[AGW1–9](math_tools/handoffs/2026-12-15/physical-gallerygate275/Rows.md) 同时用于 \(E\to L\) 与 \(L\to M\)。令 \(\mathcal K_y\) 是第 \(y\) 行上对应该对第一项的局部失败闭集。第二项在零行通过时，某个固定小高度内任一预设可数行表的所有命中 \((y,x)\)，其 \(x-y\) 只取有限多个值。反演只含水平行的结论给出 \(x+y\) 也只取有限多个值。因此任一预设序列的互异非零行趋近零行时，在紧内段中的命中必然最终消失。单行联合律的二范连续性排除零行命中。反向含入和型域部分见 AGW9 之后。

一个可直接用的版本是预设每段逐次二分。记 \(\pi_l\) 为第 \(l\) 层分割，满圈时先分成两段。对任意固定的活动向量 \(f\) 有
\[
 \Big\|\Big(L_U-\prod_{D\in\pi_l}E_{\operatorname{int}D}\Big)f\Big\|_2\longrightarrow0,
 \qquad
 \Big\|\Big(M_U-\prod_{D\in\pi_l}L_D\Big)f\Big\|_2=0.             \tag{AGC9}
\]
第一式用 XTH4 的避开闭集表示，有限开覆盖的 Lebesgue 数和固定切口零测。第二式用 LNC8。第一式对紧向量族一致，因各差有界。从这里得不到任意增长谱窗上的一致速度。尤其没有证明分割后 \(E\) 的型域按型范数逼近 \(D_U\)。

## 4　分支与边界

本轮排除有界全尾、指定首部可见这一支中，两次稠密加密后留下移动漏点或型域差的分支。第 273–274 轮的附加谱尾充分条件在这里可去掉。剩余问题包括不分段的窗口、不同热理想的首部压缩以及原低温动力学。这里的紧性不产生一个物理质量下界。

* 估计 AGC4 对紧致 \(U(1)\) 也适用。无质量三色 Maxwell 的纵向自由模在 \(x=Y\) 上 \(YE=2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 时 \(YE\to0\)。AGC2 没有交换两限或给出 \(Ye_*\ge32\)。
* 四维共形窗即使有对应的正带核，也不会被 AGC4 单独排除。没有用它推导 Banks–Zaks 或热边界超对称体系与基本 Wilson 的低温差异。
* 有限 \(Z=1/T_c\) 的三维 Ising 临界逃逸未排除。辅助 \(4,4,8,32\) 布局与原提取必须同史，本轮没有从固定格临界点推向指定相。

[复算与输入](math_tools/handoffs/2026-12-15/physical-gallerygate275/INPUT.md) 列出实际检验范围。一个先于任何长宽比缩放的反查是把真实接缝删掉。所测的每个偶周期，自旋配分都会变。
