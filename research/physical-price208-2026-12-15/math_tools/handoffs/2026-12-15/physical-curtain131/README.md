# 第 131 轮　给定冷号后，原竖墙与空间平移不变报告的分离

一面竖墙可以露出全部墙内原边，包括真时间键，另两根空间轴可以绕满。给定冷号后，固定多面分开的墙与一个沿 \(x\) 平移不变的报告渐近独立。报告可读整圈，字母数可增长。在两道正时间空隙外，另一侧还可以给出两张完整片和整条外侧补弧。

这里的关键条件是**所给冷号的单片律与普通单片有正的共同质量**，见 WL0。它允许冷单片同时给普通稀有集正质量。两种时间宽的输入不同。

| 墙的时间宽 | 还需的空间分离输入 | 本页结论 |
|---|---|---|
| \(B_n\to0\) | [#130 KN9–12](../physical-rank130/NARROW.md) 已给出 | 在 WL0 的组上有 WL2、WL3。所有组的共同质量加权版 WL27 无需 [AC2](../physical-active130/README.md) 第二式 |
| 任意固定有界宽 | 另需 WL4。目标组的 AC2 第二式配合[同轮 SL9–11](../physical-slit131/README.md) 足够 | WL0 与 WL4 合用给 WL2、WL3。单有 WL0 时尚缺固定正时宽的 WL4 |

另见[多面墙补稿 WM1–11](MULTI.md)。它不预设正共同质量。在 \(B_n,v_n\to0\) 下，仅用 #130 即得有界熵不变报告的 WL2 和整组联合测试的紧正能窗消失。再接[同轮 FT 核分解](../physical-filter131/README.md)，若 \(B_n(1+\log h)\to0\)，则有 WL3，空间宽 \(v_n\to0\) 无需速率。若已有 WL0，两条外弧路线合用只需 \(B_n,v_n\to0\) 且 \(\min(B_n,v_n)\log h\to0\)。这最后一条合并结论允许再读有界熵的内段不变报告。WM9–11 另给无速率的条件上界。两侧空隙等长时，真内外段相对边缘积的小集条件等价于单独一对空隙端片的同一条件。若空隙至少为 \(s\)，真组内 \(K_{2s}(x,x)/q_a(x)\) 依概率有界即可独立得到外弧结论。

本页的证明直接控制外弧的可用信息和两条空隙的平移误差，不调用要求单片小集条件的 [CL35](../physical-cold130/README.md)。所有结论仍沿用下列原物理输入。

## 1　对象、结论与所用分离条件

### 1.1　同一个原场和同一套冷号

保留 [RK1–4](../physical-rank130/README.md) 的各向同性 Wilson 历史、基本表示 \(SU(2)\)、完整 Gauss 热表、同一四体积减法、普通 S1 全尾、真实空间平移及紧形状输入。空间三边 \(L_x,L_y,L_z\) 在固定正紧窗内。设
\[
 h=h_n\to\infty,\qquad L=\log h,\qquad
 W_t\psi_i=e^{t\lambda_i}\psi_i,\qquad c_n=\max_i\lambda_i\to c>0,
 \quad K_t=e^{-c_nt}W_t,\quad Z_t=\operatorname{Tr}W_t .
\]
这里 \(L\) 表示对数。\(W_t(d\omega),K_t(d\omega)\) 保留时间段内全部原场，两端含半磁权，片底测度为积概率 Haar。实际正整步核逐点非负，\(K_t\) 自伴、正半定且为收缩。零宽用同一片。绕 \(x\) 再切时也用这套原边和归一约定。格距记作 \(a_{\rm lat}\)。每层先定有限几何、辅助普通周期、读数数目和整除，在同一裸格相容加细、扩外盒，最后才沿物理层取列。有余量的连续长度用相容整数步逼近，所有微移都在实格上做。先固定的整数若要增大，只需逐次覆盖有限前缀。

用 \(Q=Q_T\) 表示未筛选的冷圆概率，
\[
 T\to\infty,\qquad h e^{-c_nT}\to0,\qquad
 q(x)=K_T(x,x)/\operatorname{Tr}K_T,\qquad f=\sqrt q.
\]
固定 \(r_0>0\)，令 \(\pi(x)=W_{2r_0}(x,x)/Z_{2r_0}\)。AC2 第一式 \(\|K_tf-f\|_2=o(1)\) 对固定正 \(t\) 由 [KN9 前的长弧估计](../physical-rank130/NARROW.md) 给出。用 KN1、KN7–9 的相容子列、共同分组 \(S(X_t)\) 和非负单位列 \(g_a\)，组数 \(d_0\) 有固定上端。冷号 \(S=S(X_0)\)，也可放在离所有墙的时间支撑有界的任一固定时刻。写
\[
 p_a=Q(S=a),\qquad Q_a=Q(\cdot\mid S=a).
\]
对每个正权组 \(\liminf p_a>0\)，记 \(q_a=1_{\{S=a\}}q/p_a\) 为时间零的真实条件单片密度。由 KN9，\(\|q_a-g_a^2\|_1=o(1)\)。WL2、WL3 先在以下组内陈述，
\[
  \gamma_{a,n}=\int\min(q_a,\pi)\,dx,\qquad
                     \liminf\gamma_{a,n}>0 .                      \tag{WL0}
\]
若只知 \(\gamma_{a,n}\) 有正的上极限，结论在共同质量有正下端的子列上使用。后面 WL27 给出不挑组的写法。TV 取概率差一范的一半。

目标组的 AC2 第二式指 \(\pi(A_n)\to0\Rightarrow q_a(A_n)\to0\)。由取似然比阈值一，若沿子列 \(\gamma_{a,n}\to0\)，则 \(A_n=\{q_a>\pi\}\) 在普通片下概率趋零、在该组下概率趋一。故目标组的 AC2 推出 WL0。全体 \(q\) 的 AC2 推出每个正权组的同一条件。反向在正转移与热迹一层已有反例，见[复算说明](TESTS.md)。

另以 \(J^\circ\) 表示 [R11–12](../physical-active130/RARE.md) 的平移不变普通单片号，类数 \(h+O(1)\)。它与 \(S\) 的取值范围不同。

### 1.2　墙阵列和可容许的字母数

固定 \(m\ge1\)。在时间 \([0,B_n]\) 内读 \(m\) 份原墙 \(Y_1,\ldots,Y_m\)，\(B_n\) 有固定上端 \(B\)。每份在 \(x\) 上支撑于宽至多 \(v_n\to0\) 的一条弧，各弧之间有固定正距，\(y,z\) 可绕满。按原边的实际两个端点计支撑。可扩成共同宽 \(v_n\) 的整条墙，必要时作有余量的整步调整。\(v_n=0\) 时只读同一 \(x\) 截面内的边，含沿原时间方向的边。墙也可以是这份原场的任意可测报告，取值空间用标准 Borel 空间。记 \(Y=(Y_1,\ldots,Y_m)\)。空间平移 \(R_u\) 后仍用原位置命名各边。

令 \(\Theta=\Theta(\omega)\) 是整只 \(Q_T\) 圆上任一预定有限报告，在每个实际 \(x\) 平移下不变。字母数 \(M\) 满足
\[
 H_n=(v_n+L^{-4/3})^{-1},\qquad
                      1+\log M=o(H_n).
 \tag{WL1}
\]
则在 WL0 及 §1.3 的条件下
\[
 \boxed{\quad
 {\rm TV}\left(\mathcal L_{Q_a}(Y,\Theta),\
      \bigotimes_{j=1}^m\mathcal L_{Q_a}(Y_j)\otimes\mathcal L_{Q_a}(\Theta)
         \right)=o(1).
 \quad} \tag{WL2}
\]
特别 \(v_n=o(1/\log h)\) 可用 \(M\le h^C\)，\(C\) 任意固定。精确墙可用 \(\log M=o((\log h)^{4/3})\)。例如 \(\Theta\) 可为 \(k_n\) 张完整时间片上的 \(J^\circ\) 串，只需 \(k_n L=o(H_n)\)。这些时刻可以在整个冷圆上任取，彼此可近至相邻格步。在精确墙的情形可取 \(k_n=o(L^{1/3})\)。

再要求 \(v_n=o(1/L)\)。取墙时间包络外的两时刻 \(t_-<0\le B_n<t_+\)，两侧未读空隙有固定正下端，先取总跨度有界。记 \(\mathcal O\) 为从 \(t_+\) 沿外侧回到 \(t_-\) 的全部原边，含两张完整端片。还有
\[
 \boxed{\quad
 {\rm TV}\left(\mathcal L_{Q_a}(Y,\mathcal O),\
      \bigotimes_{j=1}^m\mathcal L_{Q_a}(Y_j)\otimes\mathcal L_{Q_a}(\mathcal O)
         \right)=o(1).
 \quad} \tag{WL3}
\]
向外继续退远两片、少读外侧变量也成立。允许再保留一份满足 WL1 的内段平移不变报告，详见 §6。WL2 的有限字母条件也可换成可数报告的熵 \(H_{Q_a}(\Theta)=o(H_n)\)。对 WL3 加入的内段报告同样可用此熵条件。

### 1.3　固定正时间宽所需的额外输入

以下只在此处区分两种时间宽。

* **固定正上端 \(B\)。** 另取下述空间分离条件。对任意固定 \(d>0\) 及固定有限时间宽，一个 \(x\) 宽趋零的完整原墙 \(U\) 与一组原报告 \(V\) 可以同时读，只要其余报告都装在墙两侧各留 \(d\) 后的补弧内。在同一正权组内要求
  \[
   {\rm TV}\big(\mathcal L_{Q_a}(U,V),\
                \mathcal L_{Q_a}(U)\otimes\mathcal L_{Q_a}(V)\big)=o(1).
   \tag{WL4}
  \]
  只需各份在同一个有界时间包带内，允许交叠。\(V\) 的总包络可宽于半周。该条件用在一面墙与其余**整组**之间。单独的两两独立一般不够。若目标组满足 AC2 第二式，可按[同轮空间分离稿 §5](../physical-slit131/README.md) 的 SL9–11 使用。那里将 AC4–6 用到 \(g_a\) 时只需 \(g_a^2 dx\) 的小集条件，KN9 给其与 \(q_a\) 等价。其余组只在有限秩投影与非负交叉项中出现，不需它们的 AC2。另一条条件路线是[同轮动量差稿 SD1–7](../physical-slit131/SPARSE.md) 的 SD5。若对全部相关的墙读法列成立，则由该稿末段得 SL11，同样给出 WL4。这一路保留 WL0，免除整个目标组的 AC2，但 SD5 尚未由 RK1 推出。
* **\(B_n\to0\)。** 直接由 [KN9–12](../physical-rank130/NARROW.md) 得 WL4。两份时间包带可取同一宽 \(B_n\)，每个固定 \(d\) 最终都满足 [RK2](../physical-rank130/README.md)。第一份的两种宽都趋零。这个版本也给出先对 \(B_n\le b\) 取原限上端、再送 \(b\downarrow0\) 的一致结论，否则按失败列对角化即可。对固定 \(b>0\) 不能由此断言任意小 \(d\) 的 WL4。

另一个有条件的固定时宽入口是[同轮 FT24–27](../physical-filter131/README.md)。若目标组满足 FT24，接该稿 §7.3 明列的 SL8 和 KH5 固定时宽扩展，则 FT27 给出该组在 SL9 所需的两个方向。再按 SL10–11 得 WL4。这里保留 FT24 的独立误报门槛，单有 FT23 不够。

WL4 逐次将一面墙与其余报告分开，任意固定个数、两两 \(x\) 分离的墙在 \(Q_a\) 中就距自身边缘积 \(o(1)\)。在 §3、§5 这一步作用于包含许多次微移的**整条稍宽的墙**。所需宏观墙数与每墙内的微移数分开计。

## 2　共同部分已能固定组号，并给出同一段的共同质量

### 2.1　截短振幅、平移和读号

以下先沿原时间方向切片。记 [R11–12](../physical-active130/RARE.md) 的类为 \(D_l\)，\(1\le l\le m_0=h+O(1)\)，令
\[
 e_l=1_{D_l}\sqrt{\ell},\qquad
 \mu_l=e_l^2\,dx,\qquad
 \pi^\circ=m_0^{-1}\sum_l e_l^2,\qquad
 \Pi^\circ=\sum_l|e_l\rangle\langle e_l|,\qquad M_l=1_{D_l}.
\]
\(\ell(x)=P^\circ(x,x)\) 是普通硬谱投影的对角量。\(M_l\) 在算子式中作乘法。\(P^\circ\) 与 KN1 的有限秩 \(P_\circ\) 不同。各 \(e_l\) 对所有实际空间平移不变。固定正紧时距下
\[
 \|\pi^\circ-\pi\|_1=o(1),\qquad
       \|W_s-\Pi^\circ\|_{\rm HS}^2=o(h).                         \tag{WL5}
\]
对任意固定 \(C>0\) 只截短所需的一列，
\[
 v_a=\min(g_a,\sqrt{C\pi^\circ}),\qquad b_{al}=\langle v_a,e_l\rangle.
\]
由 [R14](../physical-active130/RARE.md)，
\[
 \|v_a-\Pi^\circ v_a\|_2=o_C(1),\qquad
 \left\|v_a^2dx-\sum_l b_{al}^2\mu_l\right\|_1=o_C(1),\qquad
             0\le b_{al}^2\le C/m_0.                              \tag{WL6}
\]
为核对替换 \(f\) 的条件，令 \(y=v_a-\Pi^\circ v_a\)。在每类独立取两片，截短差平方不超过原差乘截短差，故 \(\|y\|^2\le\langle g_a,y\rangle\)。且 \(|y|\le 2\sqrt{C\pi^\circ}\)。对小的固定 \(s>0\)，将 \(W_s\) 分为同号块 \(B_s=\sum_l M_l W_s M_l\) 及逐点非负余核。由 WL5 和每类上 \(y\) 的二范平方至多 \(4C/m_0\)，有
\[
 \big|\langle y,(B_s-\Pi^\circ)y\rangle\big|
     \le 4C\,\|B_s-\Pi^\circ\|_{\rm HS}/\sqrt{m_0}=o_{s,C}(1).
\]
对 \(\sqrt{\pi^\circ}\) 同理，余核在该列上的二次型至多 \(e^{c_ns}-1+o_s(1)\)。于是
\(\|K_s y\|^2\le\langle y,K_s y\rangle\le 4C(1-e^{-c_ns})+o_{s,C}(1)\)。
KN9 给 \(K_s g_a=g_a+o_2(1)\)。先过原限后送 \(s\downarrow0\)，得第一式。平方和逐类 Cauchy 得其余两式。对有界可变的 \(C\) 也一致成立。

取 \(C=1\)。由 WL6，\(\sup_u\|R_u v_a-v_a\|_2=o(1)\)。由 WL0，\(\|v_a\|^2=\gamma_{a,n}+o(1)\) 有正下端。故
\[
        \langle g_a,R_u g_a\rangle
        \ge \langle v_a,R_u v_a\rangle=\gamma_{a,n}+o(1)
\]
对所有实际平移一致。由 [KN8](../physical-rank130/NARROW.md)，\(R_u g_a\) 一致接近某一列 \(g_{a'}\)。这些列两两正交，因而只能是 \(a'=a\)。结合 \(\|1_{\{S=a\}} f-\sqrt{p_a}g_a\|_2=o(1)\) 与 \(q\) 的严格平移不变性，
\[
 \begin{split}
 \sup_u Q\big(\{S=a\}\mathbin{\triangle}R_u^{-1}\{S=a\}\big)&=o(1),\\
 \sup_u{\rm TV}\big((R_u)_*Q_a,Q_a\big)&=o(1).
 \end{split}                                                       \tag{WL7}
\]
第一行是 \(1_{\{S=a\}} f\) 与其平移之差的二范平方。第二行对**全圆场**成立，因为 \(Q\) 本身平移不变，除以 \(2p_a\) 即可。这里无需假定整列 \(g_a\) 接近 \(\Pi^\circ g_a\)。

顺带得到一个只在共同部分读冷号的公式。对每个固定 \(C>0\)，有确定映射 \(s_C\) 使
\[
      \int 1_{\{S\ne s_C(J^\circ)\}}\min(q,C\pi)\,dx=o_C(1).        \tag{WL8}
\]
在 \(S=a\) 上，先以 \(p_a\min(g_a^2,C\pi^\circ/p_a)\) 代替该密度，合计一范费用趋零。取子列使各组权收敛，趋零权组先丢。将 WL6 的截断常数取成 \(C/p_a\) 后，每一行都是 \(\mu_l\) 的加权和至一范 \(o_C(1)\)。在这张表中按 \(l\) 选权最大的组号即可，因为读完整片的最优成功质量只取决于 \(l\)，原来的 \(S(x)\) 已能以总质量减 \(o_C(1)\) 成功。逐格取最优表便去掉这次选列。若全体 \(q\) 另满足 AC2 第二式，先取原限再放大 \(C\)，可在整个 \(Q\) 上恢复 \(S\) 至错误 \(o(1)\)。一般只断言 WL8。

### 2.2　同一段上的公共子律

取固定 \(D>b>B\)，余量均为正。\(\mathsf P_D\) 表示时间长 \(D\) 的普通原圆，\(\xi_{a,b}\) 表示 \(\mathsf P_D\) 与 \(Q_a\) 在同一段 \([0,b]\) 全部原边上的逐点最小测度。令
\[
 \Gamma_b=\{J^\circ(X_0)=J^\circ(X_b)\},\qquad
 d\Lambda_l=e_l(X_0)W_b(d\omega)e_l(X_b).
\]
在 WL6 取 \(C=e^{c_nb}\)，有
\[
 \begin{aligned}
 (\mathsf P_D)_{[0,b]}&=m_0^{-1}\sum_l\Lambda_l+o_1(1),\\
 1_{\Gamma_b}v_a(X_0)K_b(d\omega)v_a(X_b)
                      &= e^{-c_nb}\sum_l b_{al}^2\Lambda_l+o_1(1).
 \end{aligned}                                                     \tag{WL9}
\]
第一行把普通补弧核 \(W_{D-b}\) 换成 \(\Pi^\circ\)，保留原桥，整段一范费用至多
\(\|W_b\|_{\rm HS}\|W_{D-b}-\Pi^\circ\|_{\rm HS}/Z_D=o(1)\)。
系数由 \(1/Z_D\) 改为 \(1/m_0\)。第二行两端换成 \(\Pi^\circ v_a\) 只付二范误差的两倍。同号限制只留下同类项。该行左边由 \(g_a K_b(d\omega)g_a\) 支配，后者依 KN9 距真实条件段律一范 \(o(1)\)。右边系数逐项至多 \(1/m_0\)。由 WL5，\(\sum_l|\Lambda_l(1)-1|=o(h)\)，逐项平方求和后用 Cauchy 即可。因此
\[
 \xi_{a,b}(1)\ \ge\ \int\min(\pi,e^{-c_nb}q_a)\,dx-o(1)
                        \ \ge\ e^{-c_nb}\gamma_{a,n}-o(1).        \tag{WL10}
\]
这里没有把整个 \(Q_a|_{\Gamma_b}\) 当成小集条件成立的子律。

第一处下界实际上取等至 \(o(1)\)。用 [CL17–18](../physical-cold130/README.md) 的 \(P_b\)，即 \(2b\) 圆的半圆律。两列同取 \(e^{-c_nb/2}P_\circ g_a\)，它们二范有界且谱能量有界。由 KN7，所得有号段律到 \(g_a K_b(d\omega)g_a\) 的一范差趋零，对角平方距 \(e^{-c_nb}q_a\) 的一范也趋零。由 CL14 与补弧 HS 比较，\(P_b\) 可换为 \((\mathsf P_D)_{[0,b]}\)，\(\pi_{2b}\) 可换为 \(\pi\)。后文只需 WL10 的下界。

## 3　固定多次平移把正共同质量转成墙上的小集条件

设 \(\mathcal V\) 是固定数目的 \(x\) 分离墙的整组原报告，宽度均趋零，时间包络仍为 \([0,B_n]\)。允许一面墙包住一批微移读数。对任意固定正整数 \(r\)，取 \(r\) 个沿 \(x\) 的平移，使所有复制品中全部墙两两留固定正距。可在小于原最短间距四分之一的弧上等分 \(r\) 份，单墙时用小于周长四分之一的弧，第一份用原位。留距可依 \(r\)。以 \(\mathcal V_j\) 记第 \(j\) 份，读法与坐标同时平移。

逐墙对其余整组应用 WL4，再用 WL7，
\[
 {\rm TV}\left(\mathcal L_{Q_a}(\mathcal V_1,\ldots,\mathcal V_r),
                \mathcal L_{Q_a}(\mathcal V)^{\otimes r}\right)=o_r(1).
                                                                    \tag{WL11}
\]
给任一可测事件 \(E\)，记 \(p=Q_a\{\mathcal V\in E\}\)。在共同子律上删去任一复制品命中的事件，普通圆用平移不变性和并集界，冷圆用 WL11，得
\[
  (1-p)^r \ge \xi_{a,b}(1)-r\mathsf P_D\{\mathcal V\in E\}-o_r(1).
                                                                    \tag{WL12}
\]
若普通概率趋零，右端在原限下有与 \(r\) 无关的正下端。先过原限再送 \(r\to\infty\)，得到
\[
 \boxed{\quad
 \mathsf P_D\{\mathcal V\in E\}=o(1)
       \quad\Longrightarrow\quad Q_a\{\mathcal V\in E\}=o(1).
 \quad}                                                           \tag{WL13}
\]
该结论只对固定多面墙的报告成立。不能把普通号、空隙资料或 \(\Gamma_b\) 添入 \(\mathcal V\)。这里用到任意固定 \(r\) 的 WL4。仅保有 \(B<d/2\) 的分离时，固定正时间宽 \(B\) 与随 \(r\) 变小的间距不再相容。对 \(B_n\to0\) 则没有这个问题。

## 4　普通圆上沿 \(x\) 微移，比较整张测试表

### 4.1　两套阵列和实际微移

取固定小 \(d>0\)，使最短间距至少 \(8d\)，\(L_x\ge 16d\)。另将整组墙平移 \(2d\) 得第二份，实际位移用相容步数。两份读同一时间区间。这样 \(2m\) 个位置两两分开，在普通圆沿 \(x\) 切开后也都有固定余隙。每个位置的墙从 \(x_j\) 起，宽 \(v=v_n\)，一并向右微移。任取 \(1+\log M\le D_n=o(H_n)\)，置
\[
 k=\left\lceil\sqrt{D_n H_n}\right\rceil,\qquad
 s=\sqrt{L^{-4/3}/k},\qquad u=2s+v,\qquad w=ku .
 \tag{WL14}
\]
按相容整步先取同一个 \(s\)，每次移 \(u\) 的实际步数。宽度 \(v\) 取共同实格宽，\(u,w\) 由相容步数相加，故没有额外的累计取整费。WL1 给
\[
 k\to\infty,\quad D_n=o(k),\qquad
 k(v+s+L^{-4/3})=o(1),\qquad sL^{4/3}\to\infty .
\]
例如只取 \(M\le h^C,\ v=o(1/L)\) 时，为任意给定误差还可用 [R15](../physical-active130/RARE.md) 的 \(s=L^{-7/6},\, k=\lceil A L\rceil\)，将 \(A\) 依误差选足够大。WL14 允许同一批样本检验每个固定误差。

每次读取前后各留 \(s\)，故位置 \(x_j\) 上全部 \(k\) 次读取装在从 \(x_j-s\) 起宽 \(w\) 的墙内。两份阵列各自第 \(i\) 次的 \(m\) 墙联合写成 \(Y_i^{(1)},Y_i^{(2)}\)，\(0\le i<k\)，其中 \(Y_i^{(1)}\) 是原整组 \(Y\) 平移 \(iu\) 后的读数。取任一预定子集 \(I\subseteq\{0,\ldots,k-1\}\)，\(N=|I|\ge\kappa k\)，\(\kappa>0\) 固定。它可以按谱选择，不能看样本再选。记两份选中读数为 \(U_j=(Y_i^{(j)})_{i\in I}\)。

给定任一标准 Borel 空间上的概率律 \(\nu(dz)\)，预定联合可测的 \(M\) 份测试 \(0\le F_{\alpha,z}(Y)\le1\)，均可随格改变。令
\[
 \widehat p_{\alpha,z}(U_j)=N^{-1}\sum_{i\in I} F_{\alpha,z}(Y_i^{(j)}),\qquad
 A_\epsilon(U_1,U_2)=
 \left\{z:\max_{\alpha\le M}
       |\widehat p_{\alpha,z}(U_1)-\widehat p_{\alpha,z}(U_2)|>2\epsilon\right\}.
\]
本节在固定时间长 \(D>b\) 的普通圆证明，对每个固定 \(0<\epsilon<1\) 存在 \(\lambda_\epsilon>0\) 使
\[
 \boxed{\quad \mathsf P_D\left\{\nu(A_\epsilon(U_1,U_2))>
                      e^{-\lambda_\epsilon N}\right\}=o(1).
        \quad}                                                    \tag{WL15}
\]
若 \(\nu\) 只有一个原子，得到同时控制 \(M\) 个测试的结论。若 \(z\) 取连续值，指数精度只放在 \(\nu\) 所量的集合上。外层普通圆概率只须趋零。

### 4.2　换轴后同号块的两个精度

按实际 \(x\) 切此普通圆，截面三边为 \(D,L_y,L_z\)。本节在核、谱、投影和类上都加波浪，区分于 §2 的时间号。记
\(\widetilde K_t=e^{-\tilde c_n t}\widetilde W_t\)，\(\tilde c_n\) 为该截面的首指数。只需 \(|\tilde c_n|\le C\)，由 RK1 的上端以及 \(Z_2/Z_1=1+O(h^{-1})\) 的换轴版本即得。此处不用目标冷截面的 \(c>0\) 下端。

在此截面用 [C2–6](../physical-label118/CIRCLE.md) 和 [R11–12、R16–17](../physical-active130/RARE.md)。此处还需 C2 的短时迹上端，沿用 [R §6.1](../physical-active130/RARE.md) 从 [CP2](../physical-compression129/README.md) 得 \(X_nJ_n=O(1)\) 的原输入。只用 RK1 的固定紧时距部分不能代替这一短时界。按 R §6.1，划谱窗用的校准指数与原 \(\tilde\lambda_i\) 相差共同的 \(\log(\widetilde Z_1/\widetilde Z_2)=O(1/h)\)，\(\widetilde Z_t=\operatorname{Tr}\widetilde W_t\)。实际路径积分始终用同一四体积减法。具体地，\(\widetilde P^\circ\) 为校准后指数至少 \(-1\) 且切向三动量全零的投影，\(\widetilde\Pi^\circ=\sum_l|\tilde e_l\rangle\langle\tilde e_l|\) 为非负类投影，\(\tilde M_l\) 是各类的示性乘法，类数 \(\tilde m_0=h+O(1)\)。固定正紧时距 \(d'\) 下
\[
 \|\widetilde W_{d'}-\widetilde\Pi^\circ\|_{\rm HS}=o(\sqrt h),\qquad
 \rho_l=\|(I-\widetilde P^\circ)\tilde e_l\|^2,\qquad
 \sum_l\rho_l\le C h L^{-4/3}.
 \tag{WL16}
\]
类号和列在原时间这一切向的实际平移下也不变。对 \(A_l=\tilde M_l\widetilde K_s\tilde M_l,\ B_l=\tilde M_l\widetilde K_v\tilde M_l\)，有
\[
 \begin{aligned}
 1-\langle\tilde e_l,A_l\tilde e_l\rangle&\le Cs+\rho_l,\qquad
 1-\langle\tilde e_l,B_l\tilde e_l\rangle\le Cv+\rho_l,\\
 \sup_{l\in\mathcal G}\|A_l-|\tilde e_l\rangle\langle\tilde e_l|\|_{\rm op}
    &\le C(s+L^{-1/3})+e^{-\delta_0 L^{4/3}s}=o(1),\qquad
 \#\mathcal G^c=o(h).
 \end{aligned} \tag{WL17}
\]
第一行只用硬谱窗内能量有界，\(v=0\) 取 \(B_l=\tilde M_l\)。第二行的 \(\delta_0>0\) 可取充分小的固定数。为核对时间选择，按 C2 的中间窗计数，在 \((\widetilde P^\circ)^\perp\) 中 \(\tilde\lambda_i\ge-\Delta,\ \Delta=2\delta_0 L^{4/3}\) 的根数至多
\[
 O(1)+C e^{v_0\Delta}v_0^{-2}\exp(C v_0^{-3})=O(h^{1/2}),
 \qquad v_0=B_0 L^{-1/3}.
\]
先取 \(B_0\) 大再取 \(\delta_0\) 小。这里需要换轴截面的短时迹，所用的固定截面和各层真实短时均列入 C2 的有限前缀。余下高能的收缩至多 \(e^{-\delta_0 L^{4/3}s}\)。中间窗收缩核和 \(\widetilde P^\circ-\widetilde\Pi^\circ\) 压到各类的块，HS 范数平方和依次至多 \(O(h^{1/2})\) 和 \(O(h L^{-4/3})\)。删去任一块 HS 范数超过 \(L^{-1/3}\) 的类，硬窗自身再付 \(O(s)\)，即得第二行。第一行控制全部步的存活，第二行只在固定误差的指数矩中使用。

### 4.3　在 \(2m\) 个位置保留同一个换轴类

按 \(x\) 循环次序，保留全部 \(2m\) 条宽 \(w\) 的墙。相邻之间的空弧长 \(d_j\) 有固定正下端。原场的未归一测度用
\[
 \prod_{j=1}^{2m}
     \widetilde W_w(d\omega_j)\,\widetilde W_{d_j}(y_j,x_{j+1}),
       \qquad x_{2m+1}=x_1
\]
表示，\(x_j,y_j\) 在这个积分中是第 \(j\) 段的两张端片构形。分母为 \(\operatorname{Tr}\widetilde W_{L_x}=h+O(1)\)。将每条长空弧换成 \(\widetilde\Pi^\circ\)。替换一项时先对误差核逐点取绝对值，再把其余读数积分掉。由 WL16 得该核 HS 范数为 \(o(\sqrt h)\)，余下开链至少还有一条空弧，其核 HS 范数 \(O(\sqrt h)\)，其余核用算子范数 \(O(1)\)。除以分母后总一范费用为 \(o(1)\)。因 \(2m\ge2\)，不需对宽 \(w\to0\) 的核取 HS 上端。

展开非负类投影，先只留各空弧同为 \(l\in\mathcal G\) 的项。再在每条读数段内部的 \(s,v,s\) 各切点都限于 \(l\) 类。记 \(\Xi_l\) 为单条读数段两端以 \(\tilde e_l\) 加权、用 \(\widetilde K\) 积分并作上述限制的原路径子律。其质量为
\[
  \Xi_l(1)=\langle\tilde e_l,(A_l B_l A_l)^k\tilde e_l\rangle
       \in[0,1],\qquad
  1-\Xi_l(1)\le C k(s+v+\rho_l).
 \tag{WL18}
\]
确实对正半定收缩 \(A,B\) 和单位向量 \(e\)，写 \(a=1-\langle e,Ae\rangle,\ b'=1-\langle e,Be\rangle\)，则
\[
 1-\langle e,ABA e\rangle
  =1-\|Ae\|^2+\|(I-B)^{1/2}Ae\|^2
  \le 2a+2b'+2\|(I-A)e\|^2\le4a+2b'.
\]
再用 \(I-(ABA)^k\preceq k(I-ABA)\)。这个论证允许两种长度交替，未要求 \(A,B\) 对易。

所留 \(2m\) 条读数段的测度为
\[
 \frac{e^{2m\tilde c_n w}}{\operatorname{Tr}\widetilde W_{L_x}}
             \sum_{l\in\mathcal G}\Xi_l^{\otimes 2m}.
\]
由 WL14、16–18，所留质量为 \(1-o(1)\)。展开后的全部项非负且总质量为 \(1+o(1)\)，故删去部分一范为 \(o(1)\)。整理系数，得
\[
 \left\|\mathcal L_{\mathsf P_D}(\omega_1,\ldots,\omega_{2m})
        -\tilde m_0^{-1}\sum_{l\in\mathcal G}\Xi_l^{\otimes 2m}
       \right\|_1=o(1).
 \tag{WL19}
\]
此处按原模板重排两份阵列。积号只分开不同的宏观墙，墙内仍是一条保留同号的路径。

### 4.4　每次测试允许合读 \(m\) 面厚墙

对 \(l\in\mathcal G\)，写
\[
 e=\tilde e_l^{\otimes m},\qquad A=A_l^{\otimes m},\qquad
 M_*=\tilde M_l^{\otimes m},\qquad
 \mathcal B(d\omega)=M_*\,\widetilde K_v^{\otimes m}(d\omega)\,M_* .
\]
两份阵列的测试模板完全相同。先固定 \(z\)，省去这个下标。令 \(p_{l\alpha}\) 为正测度 \(\langle e,\mathcal B(d\omega)e\rangle\) 归一后 \(F_\alpha\) 的均值。该测度的总质量至多一，若为零可取任意中心。\(v=0\) 时是原片测度 \((\tilde e_l^2dx)^{\otimes m}\)，核插入作乘法。一般 \(v>0\) 时，必须把实厚度内的原路径放进积分。

置 \(D_\theta=\int\exp(\theta(F_\alpha-p_{l\alpha}))\mathcal B(d\omega)\)，\(|\theta|\le1\)。逐点支配给 \(\|D_\theta\|_{\rm op}\le e^{|\theta|}\)。在 \(e\) 上积分，零一次矩及 Taylor 余项给
\(\langle e,D_\theta e\rangle\le 1+C\theta^2\)。由 WL17 的张量积展开，
\[
 \|A-|e\rangle\langle e|\|_{\rm op}=o(1),\qquad
 \|A D_\theta A\|_{\rm op}
    \le \langle e,D_\theta e\rangle+o(1)
    \le \exp(C\theta^2+o(1)).
 \tag{WL20}
\]
对固定 \(m\)，误差在 \(\alpha,l,\theta\) 上一致。即使测试不具有端点反射对称性，这里也只用了算子范数。在 \(\Xi_l^{\otimes m}\) 上只对 \(i\in I\) 的步骤插入指数权，得到按真实 \(x\) 步次序的乘积
\[
 \left\langle e,\left(\prod_{i=0}^{k-1}A D_{\theta 1_{\{i\in I\}}}A\right)e\right\rangle.
\]
未选中的步骤用 \(\|A D_0 A\|_{\rm op}\le1\)。其余 \(N\) 步用 WL20。对固定 \(0<\epsilon<1\)，取足够小的固定 \(|\theta|\asymp\epsilon\)，先选符号再用指数 Markov 界，得充分晚时
\[
 \Xi_l^{\otimes m}\{|\widehat p_{\alpha,z}-p_{l\alpha}|>\epsilon\}
                  \le 2 e^{-c_1 N\epsilon^2}.                     \tag{WL21}
\]
这是子律上的未归一估计。每步的 \(o(1)\) 在固定 \(\epsilon\) 下被负指数吸收。常数对 \(z\) 一致。两份阵列在同一 \(l\) 具有同一中心。**先在 WL19 右边的子律中**按至多 \(2M\) 项求并、按类平均，再积 \(\nu(dz)\)，得 \(\nu(A_\epsilon)\) 的积分至多 \(4M e^{-c_1 N\epsilon^2}\)。令 \(\lambda_\epsilon=c_1\epsilon^2/2\)，在该子律中用 Markov，最后按 WL19 回到真普通圆。WL15 左端至多 \(4M e^{-\lambda_\epsilon N}+o(1)\)。由 \(\log M=o(N)\) 即得结论。一范误差只在最后付一次，不能先除以指数小量。

## 5　允许按连续取值的报告选择测试

### 5.1　先比较两份独立经验表

回到 \(Q_a\)。令 \(U=U_1\)，边缘为 \(\mu\)。设 \(Z\) 是任一标准 Borel 报告，边缘为 \(\nu\)。在 WL15 里只取 \(M=1\)，记测试为 \(F_z(Y)\)，其经验均值为 \(\widehat p_z(U)\)。令 \(U'\) 独立于整对 \((U,Z)\)，服从 \(\mu\)。对固定 \(\epsilon>0\)，WL15 的事件只读 \(2m\) 面扩到宽 \(w=o(1)\) 的墙。由 WL13，其在冷组下也有 \(o(1)\) 概率。再按 WL4、WL7 将两套阵列换成独立同分布的两份第一阵列，得到
\[
 \begin{aligned}
 G&=\{(u,u'):\nu(A_\epsilon(u,u'))\le e^{-\lambda_\epsilon N}\},\\
 (\mu\otimes\mu)(G^c)&=o(1).
 \end{aligned}
\]
取 \(P=\mathcal L_{Q_a}(U,Z)\otimes\mu\) 和 \(R=\mu\otimes\nu\otimes\mu\)，按 \((U,Z,U')\) 排列。则 \(P(G^c)=o(1)\)。而事件
\(E=\{(U,U')\in G,\ Z\in A_\epsilon(U,U')\}\) 满足 \(R(E)\le e^{-\lambda_\epsilon N}\)。对二元事件作相对熵收缩，按自然对数有
\[
 \lambda_\epsilon N\,P(E)\le D(P\Vert R)+\log 2
                            = I_{Q_a}(U;Z)+\log 2.
\]
若 \(I_{Q_a}(U;Z)=o(k)\)，上述费用除以 \(N\ge\kappa k\) 后趋零。于是
\[
 \begin{aligned}
 &E_{Q_a}\left|\widehat p_Z(U)-m_Z\right|=o(1),\qquad
       m_z=E_{Q_a}F_z(Y).
 \end{aligned}                                                     \tag{WL22}
\]
确实 \(\sup_z|\int\widehat p_z\,d\mu-m_z|=o(1)\) 由 WL7 对平移费用取平均。给定 \((U,Z)\) 后对 \(U'\) 用 Jensen，左边至多
\(E_P|\widehat p_Z(U)-\widehat p_Z(U')|+o(1)\)，原限上端至多 \(2\epsilon\)，随后送 \(\epsilon\downarrow0\)。没有对 \(G^c\) 的概率要求速率，也没有将 TV 直接换成熵。

### 5.2　回到原位置的联合律

令 \(F_z(y)=1_A(y,z)\)，其中 \(A\) 是 \(\mathcal L_{Q_a}(Y,Z)-\mathcal L_{Q_a}(Y)\otimes\nu\) 的正 Hahn 集。选的是整份联合表的一个可测集合，不需对不可数个 \(z\) 分别选择。记
\[
 \delta_I=\max_{i\in I}{\rm TV}\big(\mathcal L_{Q_a}(Y_i^{(1)},Z),
                                      \mathcal L_{Q_a}(Y,Z)\big).
\]
在 WL22 的互信息条件下，
\[
 \begin{aligned}
 {\rm TV}\big(\mathcal L_{Q_a}(Y,Z),\mathcal L_{Q_a}(Y)\otimes\nu\big)
   &=E_{Q_a}[F_Z(Y)-m_Z]\\
   &\le\delta_I+ E_{Q_a}|\widehat p_Z(U)-m_Z|
    =\delta_I+o(1).
 \end{aligned}                                                     \tag{WL23}
\]
特别，\(Z=\Theta\) 时取全部 \(k\) 个微移。由 WL7 和 \(\Theta\) 的平移不变性，\(\delta_I=o(1)\)。取 \(D_n=1+\log M\)，则 \(I_{Q_a}(U;\Theta)\le\log M=o(k)\)。若 \(\Theta\) 可数，改取 \(D_n=1+H_{Q_a}(\Theta)\)，WL15 仍只用一列，互信息由熵上控。再由 WL4 将 \(Y\) 的边缘换成各墙边缘积，即得 WL2。

更一般地，WL23 只需对任一固定误差 \(\eta>0\)，能预定 \(|I|\ge\kappa_\eta k\) 使 \(\limsup\delta_I\le\eta\)，且该表上互信息为 \(o(k)\)。先固定 \(\eta\) 过原限，再送 \(\eta\downarrow0\)。报告 \(Z\) 可完全连续。

## 6　两张外片和整条外弧

### 6.1　四张真实片给出互信息上端

沿用 WL3 的空隙，先取总跨度有界。按余量选
\[
 t_-<u_0<0\le B_n<u_1<t_+ ,
\]
使四片 \(t_-,u_0,u_1,t_+\) 的三个相邻时距 \(s_-,b_0,s_+\) 都落在固定正紧窗。记内段原场为 \(\mathcal I=\omega_{[u_0,u_1]}\)，两张外片合记为 \(X=(X_{t_-},X_{t_+})\)，两张内端片合记为 \(X^0=(X_{u_0},X_{u_1})\)。内段包含所有微移读数及 \(S=S(X_0)\)。给定 \(X^0\) 后，内外两条原桥独立，所以 \(I_Q(\mathcal I;X)=I_Q(X^0;X)\)。令 \(s_{\rm out}=T-(t_+-t_-)\)，\(N(s)=\operatorname{Tr}K_s\)。由信息链式法则和 [#118 C1](../physical-label118/CIRCLE.md) 的四片总相关上端，
\[
 \begin{split}
 p_a I_{Q_a}(\mathcal I;X)&\le I_Q(\mathcal I;X)=I_Q(X^0;X)\\
 &\le \log\frac{N(s_-)N(b_0)N(s_+)N(s_{\rm out})}{N(T)}
       \le 3L+O(1).
 \end{split}
\]
第一步用 \(S\) 是内段函数，将各条件互信息按真组权相加。两对片间互信息至多四片相对各自边缘积的相对熵。末步在三短弧用 RK1 给 \(N(s)=O(h)\)，在外长弧用 RK3 及 \(h e^{-c_nT}\to0\) 给 \(N(s_{\rm out})=O(1)\)，而 \(N(T)\ge1\)。整个估计直接用于原真圆，未在熵中使用 KN9 的近似。

只计两道未读空隙还可把系数从三降到二，并直接在目标组中估计。对四个切点记真实条件单片密度为 \(q_{a,t}\)，\(f_t=\sqrt{q_{a,t}}\)，\(\pi_s=K_s(x,x)/N(s)\)。设
\(\mathcal C=\{(t_-,u_0,s_-),(u_1,t_+,s_+)\}\)。
则有有限格上端
\[
 \boxed{\begin{aligned}
 I_{Q_a}(\mathcal I;X)
  &= I_{Q_a}(\mathcal I;\mathcal O)\\
  &\le \log\frac{N(s_-)N(s_+)}{p_a N(T)}
    -\frac12\sum_{(t,t',s)\in\mathcal C}
      \big[D(q_{a,t}\Vert\pi_s)+D(q_{a,t'}\Vert\pi_s)\big]\\
  &\le 2L+O_a(1).
 \end{aligned}}                                                   \tag{WL24}
\]
首行因为 \(S=a\) 只筛内段，给 \(X\) 后的外桥保持不变。取两个非负参考子律
\[
   dR_{\rm in}=1_{\{S=a\}} f_{u_0}K_{b_0}(d\mathcal I)f_{u_1},\qquad
   dR_{\rm out}=f_{t_+}K_{s_{\rm out}}(d\mathcal O)f_{t_-}.
\]
各自质量由收缩至多一。真实条件联合律相对于其积的密度在真支撑上为
\[
 \frac{1}{p_a N(T)}
  \prod_{(t,t',s)\in\mathcal C}
         \frac{K_s(X_t,X_{t'})}{f_t(X_t)f_{t'}(X_{t'})}.
\]
在条件联合律下取对数期望，得到互信息加两边缘分别相对两子律的对数密度比期望。后二者先把参考子律归一，再加上其负对数质量，都非负。各空隙由半程 Cauchy 有
\(K_s(x,y)\le N(s)\sqrt{\pi_s(x)\pi_s(y)}\)。代入即得 WL24。只用正谱半幂作此 Cauchy，不要求非整格步的半幂逐点非负。这里的条件密度是各切点自己的真边缘，一般互不相同。

允许同时保留任一可数、沿 \(x\) 平移不变的内段报告 \(\Theta_{\rm in}=\Theta_{\rm in}(\mathcal I)\)，熵 \(H_{Q_a}(\Theta_{\rm in})=o(H_n)\)。不需这份报告时取常值。令
\[
 Z=(X,\Theta_{\rm in}),\qquad
 D_n=1+L+H_{Q_a}(\Theta_{\rm in}).
\]
由 \(v_n=o(1/L)\) 有 \(D_n=o(H_n)\)。WL14 取这个 \(D_n\)，WL15 取一列。任何所选的微移表 \(U\) 都是 \(\mathcal I\) 的函数。因此
\[
 I_{Q_a}(U;Z)\le I_{Q_a}(\mathcal I;X)+H_{Q_a}(\Theta_{\rm in})
              = O_a(D_n)=o(k).
\]

### 6.2　只移动内段，保持两张外片原位

两张完整外片本身不具备平移不变性。要用 WL23，固定任一 \(\eta>0\)，在 WL14 的实际微移中选出正比例的指标 \(I\)，使
\[
 \max_{i\in I,\ s\in\{s_-,s_+\}}
      \|K_s(R_{iu}-1)\|_{\rm tr}\le\eta ,\qquad
 |I|\ge\kappa_\eta k .                                            \tag{WL25}
\]
这里 \(R_{iu}\) 也表示单片 \(L^2\) 上的平移，\(iu\) 是整数 \(i\) 乘实格步长 \(u\)。在能量和平移的共同复正交基中，迹范数等于
\(\sum_j e^{-s E_j}|\chi_j(iu)-1|\)，\(E_j=c_n-\lambda_j\)，\(\chi_j\) 为 \(x\) 字符。零字符全部消去。取 \(s_0>0\) 为两空隙的共同下端。由 RK1，其余项在 \(E_j>M_0\) 的尾至多 \(C e^{-s_0 M_0/2}\)。固定 \(M_0\) 使之小于 \(\eta/2\)，剩余非零字符计重后至多固定 \(J_0\) 个。把 \(k\) 个点 \((\chi_j(iu))_j\) 放进至多 \(C_\eta\) 个小格中，每格每坐标的弦径至多 \(\eta/(2\max(1,J_0))\)。选点数最多的格，把其指标全部减去该格最小指标，所得仍在 \(0,\ldots,k-1\)，且相应字符同时接近一。这给 WL25，\(\kappa_\eta=1/C_\eta\)。空字符表直接留全部。这个选法包括 Nyquist，未假定紧能窗中的字符编号有界。反向平移有同一迹范数。

在 \([t_-,t_+]\) 上，KN9 使真实 \(Q_a\) 到下列正积分的一范距离为 \(o(1)\)，
\[
 g_a(x_-)K_{s_-}(x_-,y_0)\,
 K_{b_0}(d\mathcal I;y_0,y_1)\,
 K_{s_+}(y_1,x_+)g_a(x_+) .
\]
保留外片 \(x_-,x_+\) 和内段 \(\mathcal I\)。把内段实际积分变量连同 \(y_0,y_1\) 一起平移，内段正核与 \(\Theta_{\rm in}\) 都保持，墙读数改回原位。变动只落在两道空隙，一端各乘一个平移，两个符号相反。逐条替换时，差核逐元取模后的算子范数至多原差核的迹范数，按奇异向量分解即可。另一条实空隙核包括单端平移仍逐元非负、算子范数至多一。积掉内段原场后以两端单位列配对，故对任意模至多一的联合测试总费用至多 \(2\eta+o(1)\)。这证明 \(\delta_I\le\eta+o(1)\)（TV 为一范之半）。将 WL24–25 用入 WL23，再送 \(\eta\downarrow0\)，得到
\[
 {\rm TV}\left(\mathcal L_{Q_a}(Y,X,\Theta_{\rm in}),\,
       \bigotimes_{j=1}^m\mathcal L_{Q_a}(Y_j)\otimes
                        \mathcal L_{Q_a}(X,\Theta_{\rm in})\right)=o(1).
                                                                    \tag{WL26}
\]
最后在真实 \(Q\) 下给定两张外片，内外两条弧按原桥独立。\(S=a\) 只筛选内弧，外弧给定两端后的核保持不变。把这个**同一个**真实外弧核施于 WL26 两边即得 WL3，并允许同时保留 \(\Theta_{\rm in}\)。这里只对内段的平移不变报告作此加强。WL2 单独允许整圈任意平移不变报告。若最初的标记不在内段，但离墙时间支撑有界，先依 KN9 换到零时刻，最后按一范换回。若只有原标记下的熵上端，换号前先取 \(H_{Q_a}(\Theta_{\rm in})=o(r_n)\)，其中 \(r_n\to\infty,\ r_n=o(H_n)\)。将概率小于 \(e^{-r_n}\) 的字母合并，按 Markov 其总概率为 \(o(1)\)。先对至多 \(1+e^{r_n}\) 个字母的报告换号、证明、换回，再恢复小概率部分。这样无需在熵中直接使用 TV 近似。

## 7　按共同质量合计和反向检验

设 \(\Delta_{a,n}\in[0,1]\) 是 WL2 或 WL3 左端，零权组任选零值。用 WL1 的预定字母数，或要求每个正权子列上实际所用的熵满足 §5–6 的条件。任给固定 \(C>0\)，记
\[
   \sigma_{a,C}=\int_{\{S=a\}}\min(q,C\pi)\,dx .
\]
当 \(B_n\to0\)，不加 AC2 第二式，不预设任何一组的 WL0，就有
\[
 \boxed{\begin{aligned}
  \sum_a\sigma_{a,C}\Delta_{a,n}&=o_C(1),\\
  \sum_a p_a\Delta_{a,n}
                 &\le 1-\int\min(q,C\pi)\,dx+o_C(1).
 \end{aligned}}                                                    \tag{WL27}
\]
确实 \(\sigma_{a,C}\le p_a\)，且 \(\sigma_{a,C}\le\max(1,C)\gamma_{a,n}\)。若第一行失败，由组数有固定上端，可取一组和子列使 \(p_a,\gamma_{a,n},\Delta_{a,n}\) 都有正下端，与 WL2 或 WL3 矛盾。第二行用 \(0\le\Delta_{a,n}\le1\)。任意固定有界时间宽时，在所有上述正权且有正共同质量的子列另有 WL4，也得 WL27。此处按共同质量**加权组内原律的 TV**，没有把共同子律归一后重新假定各墙独立。

因此，短时墙若在某个正权组上沿一条子列保持固定正的分离误差，则同一子列上 \(\int\min(q_a,\pi)\to0\)，可用单片事件 \(\{q_a>\pi\}\) 以消失错误分开两源。取一面墙和未来完整片，WL3 也检验 [AP16–17](../physical-active130/PEAK.md) 的剩余表。该墙须满足本页的 \(v_n=o(1/L)\) 和相应时间宽条件，未来片离墙有固定正时间空隙。[WM7](MULTI.md) 另将一般收缩率的分离误差夹在同一冷类量的两个倍数之间。在两种宽度都仅知趋零时，仍未证明这个量总是消失。这里未证明普通 S1，也未从热迹推出单片小集条件、WL0 或四维正隙。

**复算。** 在项目根运行

    python3 -B math_tools/handoffs/2026-12-15/physical-curtain131/check.py

只用 Python 标准库，不联网，不写文件。有限算例、反向对照、上游原文接口和检查边界见[复算说明](TESTS.md)。
