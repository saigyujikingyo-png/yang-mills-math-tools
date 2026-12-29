# 第 274 轮　满圈零动量的一条检验向量

2026-12-29，式号 CNL。[同墙与跨轴](math_tools/handoffs/2026-12-15/physical-canal274/Wall.md) · [正势](math_tools/handoffs/2026-12-15/physical-canal274/Charge.md) · [短覆盖弧](math_tools/handoffs/2026-12-15/physical-canal274/Cover.md) · [复算](math_tools/handoffs/2026-12-15/physical-canal274/check.py) · [有限引理](math_tools/handoffs/2026-12-15/physical-canal274/Audit.lean) · [输入](math_tools/handoffs/2026-12-15/physical-canal274/INPUT.md)

**只查一个固定向量，就能代替整列窗宽上的谱尾检验。** 第 273 轮的两个型域若有差，既要求一条零动量向量有很重的限制热谱尾，也要求一条固定正本征列在放松约束后损失对数正则性。两个条件需同时满足一条乘积下界。还有一种完全用原型范数的检验，只要求用给定窗宽的通过向量逼近一次预解向量。以下均限于同一活动部分，尚未证明真实 Wilson 提取达到所需速率。

## 1　约定和结论

沿 [XMS1–3](math_tools/handoffs/2026-12-15/physical-crossmesh273/README.md) 和 [XMA1–4](math_tools/handoffs/2026-12-15/physical-crossmesh273/Axes.md)。同一原史，四维各向同性基本 \(SU(2)\) Wilson，正边概率 Haar，每正面一次，时间键全积，普通 Gauss 全迹，保留指定相传递。普通 S1 全尾有界支，在标准空间 \(4,8,32\) 的单位热概率上 \(X=(\sum p_j^2)^{-1}=O(1),\ X\sum p_j(Xp_j-1)^2=O(1)\)。另用 DAP10 正峰与横首 BU28。用 \(2^ju_0\) 作长度单位，辅助物理盒 \((4,4,8,32)\)，前两轴同一实际步列。每批先定有限个正宽、正隙及相容格步，沿共同晚外盒的充分细层，再升物理层取同一保热尾星限。加密、缩宽、取限制型、谱截尾均在其后。全文不从辅助扩散取物理隙。

\(\mathbb S=\mathbb R/4\mathbb Z\)，\(H\ge0,\ B_t=e^{-tH},\ K=\operatorname{Tr}B_4\)，\(Q=\operatorname{Dom}\sqrt H\)，\(\|f\|_Q^2=\|f\|^2+\|\sqrt H f\|^2\)。型闭子空间 \(Y\) 上取继承型的算子 \(H[Y]\)，热步 \(S_Y(t)\) 延零，在零时取支集投影。\(R\) 是首部正投影，\(A\) 是 \(R\) 可见的热理想之和。按所定横首参考 \(i\) 取单行 \(E_U\)、稠密窗 \(L_U\)、点极限 \(P=P^0_4\)、整圈 \(J=L_{\mathbb S}\)，假设 \(RP\ne0\)。记 \(\varphi_R(D)=\operatorname{Tr}(R D B_4)/K\)，\(\operatorname{Tr}_R D=\operatorname{Tr}(RD)\)。所有事件积分沿此质量，未给通过事件重新归一。\(I_\delta(x)\) 是中心 \(x\)、全宽 \(\delta\) 的闭弧。

\[
\begin{aligned}
 V_\delta(x)&=Q\cap\operatorname{ran}E_{I_\delta(x)},&
 V(x)&=\overline{\bigcup_\delta V_\delta(x)}^Q,\quad V=V(0),\\
 D_U&=Q\cap\operatorname{ran}L_U,&
 W_U&=\bigcap_{x\in U}V(x),\quad
 M_U=\operatorname{proj}\overline{W_U}^{\,2},\\
 C&=\overline{\bigcup_\delta D_{I_\delta(0)}}^Q,&
 s_b(\delta)&=K^{-1}\operatorname{Tr}_R
  \big(S_C(b)-S_{D_{I_\delta(0)}}(b)\big)B_{4-b}.
\end{aligned} \tag{CNL1}
\]
在活动部分 \(V\subset C\)，二者二范闭包都是 \(P\) 部分。\(U\) 限正长闭弧，允许满圈。所查的等式为
\[
          \mathcal E:\qquad AD_U=AW_U\quad\text{对每个 }U.
                                                               \tag{CNL2}
\]
按 XMA10–15，这也等价于 \(AV=AC\)。若不成立，每弧上两域都不可比。

在 \(R\) 内取原热能量和切向平移的共同正交单位基 \((\phi_j,\mu_j)\)。对一条弧 \(B\) 写
\[
\begin{aligned}
 \chi&=\Big(\sum_j e^{-3\mu_j}|\phi_j|^2\Big)^{1/2},
 & u&=(1+H[C])^{-1}P\chi,\\
 N_B(t)&=\|1_{(t,\infty)}(H[W_B])M_B\chi\|^2,&
 d(\delta)&=\operatorname{dist}_Q(u,D_{I_\delta(0)})^2 .
\end{aligned} \tag{CNL3}
\]
当 \(B=\mathbb S\) 时，\(M_B\chi\) 及其全部限制谱投影都在零动量内。满圈型域也平移不变。原热权构造 \(\chi\)，不需要预选任何一个原热本征列。

**定理。** 若 \(\mathcal E\) 失败，存在 \(H[V]\) 的固定非负单位本征向量 \(g\in RP\mathcal H\)，在 \(H[C]\) 的本征表 \((e_j,\nu_j)\) 中令
\[
 F_g(t)=1+\sum_j(1+\nu_j)|\langle e_j,g\rangle|^2
                  \log\min(2+\nu_j,t),\qquad t\ge2 .                \tag{CNL4}
\]
有 \(F_g(t)=o(\log t)\)，且下列三项均成立。
\[
\boxed{\begin{aligned}
 \liminf_{t\to\infty}F_g(t)\inf_{0<b\le4} s_b(1/t)/b&>0,\\
 \liminf_{t\to\infty}F_g(t)N_B(t)&>0
                           &&\text{每条固定正长弧 }B,\\
 \liminf_{t\to\infty}F_g(t)d(1/t)&>0 .
\end{aligned}}                                                       \tag{CNL5}
\]
从而 \(F_g(\infty)=\infty\)。[短覆盖弧](math_tools/handoffs/2026-12-15/physical-canal274/Cover.md) 还说明 CNL5 可把 \(F_g(t)\) 统一替换为
\[
 1+\varphi_R\big((M_{\mathbb S}-J)\log^+\min(t,1/W_*)\big),
                                                               \tag{CNL6}
\]
其中 \(W_*\) 是非空稠密窗失败集的最短覆盖弧长。空集项置零。

故只要对任一固定弧、特别是满圈有
\[
 \liminf_{t\to\infty}\log(t)N_B(t)<\infty
 \qquad\text{或}\qquad
 \liminf_{\delta\downarrow0}\log(1/\delta)d(\delta)<\infty ,
                                                               \tag{CNL7}
\]
就能判定 \(\mathcal E\)。也可只核 \(H[V]\) 每个非负本征列在 \(H[C]\) 的型能量有有限对数矩。以上均为充分条件，未断言相等后必有这些速率。

## 2　把局部能量下界做成全部窗长通用

即使不选本征列，只要在 [CHG2](math_tools/handoffs/2026-12-15/physical-canal274/Charge.md) 的任一支集上有一只非零正型泛函 \(p\) 消灭小域，就有
\[
 \boxed{\liminf_{t\to\infty}\Phi_t(p)\!
                   \inf_{0<b\le4} s_b(1/t)/b>0 .}               \tag{CNL8}
\]
其中 \(\Phi_t\) 为 CHG3。取水平真弧 \(U\)，内置短弧
\(D\Subset U'\Subset U''\Subset U\)，用 CHG1 的选择法。沿竖向从零到 \(b<4\)，保持零行实际读数在**起点**，令 \(\mathcal B_b\) 为 [CWL5](math_tools/handoffs/2026-12-15/physical-canal274/Wall.md) 的交事件。由 CWL6–9
\[
  \nu_R(1_{\mathcal B_b}\mu(D))\ \ge\ \mu_4(\mu(D))=c>0
                               \qquad(0<b<4).                  \tag{CNL9}
\]
左边用实际交事件，右边 \(\mu_4\) 是 CWL8 的满时回程泛函，不需要在没有空程的原格上安放首部。选同一可数表上的所有 \(y\in[0,b]\) 水平行，记
\[
 C_*=\overline{\bigcup_y(\mathcal K_{L,y}\cap U'')}.
\]
沿 [XMS11](math_tools/handoffs/2026-12-15/physical-crossmesh273/README.md) 逐个固定 \(x\in U'\) 增广横表可得
\[
  \int 1_{\mathcal B_b}|C_*^{+\delta}\cap U'|\,d\nu_R
                      \le |U'|s_b(4\delta).                     \tag{CNL10}
\]
确实通过竖窗 \(L^{\rm v}_{[0,b]}(x)\) 时，由 XTH6 及 LAC11，某一正宽的水平 \(L\) 窗在所有这些行同时通过。若 \(x\in C_*^{+\delta}\)，全宽 \(4\delta\) 仍不足以通过。交事件缩宽前后的质量差用 CWL7 和 XMS7。每次增广只需保留该固定 \(x\)，不会在不可数位置上同时删零集。

对 \(\mu\) 的选择法及支架同时用一个固定的小平移光滑核平均，平移范围使新支架在 \(U'\) 内，位置移动时仍按该行相应位置的失败集选择。再作从零出发的**单侧**时间平均，长 \(\ell=\min(b,\ell_0)\)。按 [XTH9–13](math_tools/handoffs/2026-12-15/physical-crossmesh273/Thin.md) 得到随机测度 \(\bar\mu\)，支在 \(C_*\cap U'\) 的固定紧内部。总质量函数在小平移及小热时的二范连续性，只由水平行律和同向两行律给出，与 \(b\) 无关。选平移范围和 \(\ell_0\in(0,1)\) 足够小，CNL9 的配对仍至少 \(c/2\)。时间平均可用每个 \(b\) 本身的可数网，先取均方极限再取共同子列，不需要所有 \(b\) 同时在一份样本上取极限。

记 \(v_k=\varphi_R(|\widehat\mu(k)|^2)\)。XTH12 的证明先把时间差的密度上控为 \(1/\ell\)，再在整圈积分，故
\[
   \int|\widehat{\bar\mu}(k)|^2\,d\nu_R
     \le \frac{C_3}{\ell}\left[
       \frac{v_k}{1+|k|}+e^{-c'|k|}+(1+|k|)^{-4}\right].         \tag{CNL11}
\]
常数与 \(b\) 无关。空间局部性由 CHG8 后的条件投影给出，所用事件均为 LAC8 可实现的稠密窗事件。无须在条件于 \(\mathcal B_b\) 后取得相同动量估计。

用支在 \((-\delta,\delta)\) 的单位光滑核卷积，得到密度。在 \(\mathcal B_b\) 上按 Cauchy 放大到支架长与密度平方积分之积。后者按 Parseval、CNL11 和 CHG1 上控。频率 \(k>1/\delta\) 时用 \(v_k\le1\) 及卷积核系数平方 \(O((k\delta)^{-2})\)，只多付常数。于是
\[
  c^2/4\le C_4\frac{s_b(4\delta)}{b}
                \big(1+\Phi_{1/\delta}(p)\big),\qquad 0<b<4.    \tag{CNL12}
\]
此处 \(b/\ell\le4/\ell_0\)。对每个固定 \(\delta\) 后送 \(b\uparrow4\)，用 CNL1 的正时迹连续性。正时限制热步迹范连续，原回程强趋恒等，故包括 \(b=4\)。再用 \(\Phi_{4t}(p)\le C_5\Phi_t(p)\) 及 \(\Phi_2(p)>0\)，即得 CNL8。特别 CHG4 的本征列给出 CNL5 第一行。

## 3　只用一条预先指定的列

按 [LSP22 及其首部版本](math_tools/handoffs/2026-12-15/physical-latticearc272/Spectrum.md)，\(\chi\) 非负、属于 \(RQ\)、切向平移不变。对 \(0<z\le1\) 有
\(0\le RB_{4-z}(x,y)\le\chi(x)\chi(y)\)
几乎处处。固定 \(b=|B|\in(0,4]\)，写 \(M=M_B,\ W=W_B\)。 [XMS14](math_tools/handoffs/2026-12-15/physical-crossmesh273/README.md) 给
\[
\begin{aligned}
 K s_b(\delta)
 &=\operatorname{Tr}_R\!\big(M(B_\delta-S_W(\delta)) B_{4-\delta}\big)\\
 &\le\langle M\chi,(B_\delta-S_W(\delta))\chi\rangle\\
 &\le\langle M\chi,(I-S_W(\delta))M\chi\rangle
               +\sqrt\delta\|\chi\|\|\sqrt H\chi\| .
\end{aligned}                                                       \tag{CNL13}
\]
第二行由非负核序，第三行用
\((1-e^{-\delta x})^2\le\delta x\) 及 \(S_W(\delta)=S_W(\delta)M\)。取 \(\delta=t^{-2}\)，限制谱在 \(t\) 以下的贡献至多 \(\|\chi\|^2/t\)，以上至多 \(N_B(t)\)。\(\Phi_{t^2}\le2\Phi_t\)，\(\Phi_t=o(\log t)\)，所以由 CNL8 得
\[
              \liminf_{t\to\infty}\Phi_t(p)N_B(t)>0 .           \tag{CNL14}
\]
这一步只取固定 \(b\)，没有把误差项除以任意小的 \(b\)。同样用 XMS16 可得 \(m_b(t)\) 代 \(N_B(t)\) 的版本，权为原热权。

最后直接比较 CNL1 两预解式。对 \(0<b\le1\) 以同一 \(\chi\) 控制 \(R B_{4-b}\)。在 \(R\) 像内的两热步差是正核差，配 \(\chi\) 后可把积分延至无穷。
\[
\begin{aligned}
 K\int_0^1 e^{-b}s_b(\delta)\,db
 &\le\langle\chi,\big((1+H[C])^{-1}P
                   -(1+H[D_{I_\delta(0)}])^{-1}L_{I_\delta(0)}\big)\chi\rangle\\
 &=d(\delta).
\end{aligned}                                                       \tag{CNL15}
\]
上面两预解式的投影用 XMA5、13。等号来自 \(u\) 到小型域的型正交投影。与 CNL8 及 \(\int_0^1 b e^{-b}db>0\) 合用即可把 CNL14 中的 \(N_B(t)\) 换成 \(d(1/t)\)。这证明 CNL5。

## 4　弱范数下已经可达

[CDN1–6](math_tools/handoffs/2026-12-15/physical-canal274/Dense.md) 不以两域不同为前提。置 \(G=H[C]\)，在活动部分取
\[
 w(x)=1+\sup_{t\ge2}\left(\inf_{0<b\le4}
                  \frac{s_b(1/t)}b\right)\log(2+\min(t,x)).
\]
则 \(1\le w(x)=o(\log(2+x))\)，且 \(AV\) 在 \(AP\) 上的
\(\operatorname{Dom}\sqrt{(1+G)/w(G)}\) 中按该谱范数稠密。若分母无界，这还没有给出 \(AC=AV\)。[CDN7](math_tools/handoffs/2026-12-15/physical-canal274/Dense.md) 的公平二元位模型展示丢失半个对数时会改变稠密性，它只有单向正热步。

## 5　限度

本轮把活动域差额压到满圈的一条指定零动量向量与一个对数型能量的乘积检验，另得有放松时的稠密性。尚无真实提取的 CNL7 上端。即使 \(\mathcal E\) 成立，也未从中得到 \(AP=AJ\) 或排除单行漏列。对照上，单向热尾及核序可见于交换群和三色自由场，未借此排除紧致 \(U(1)\)、共形窗口或有限热盒解禁闭临界情形。方盒没有替代固定 \(Y\) 后 \(x\to\infty\) 的纵向极限。未给出原 Wilson 的低温费用或全相正隙。下一问是能否借另一轴限制热步的定量交叉，进一步缩小 CDN1 的分母。

[复算说明和引用](math_tools/handoffs/2026-12-15/physical-canal274/INPUT.md)。连续正势、稠密性和两向换序为纸面论证。
