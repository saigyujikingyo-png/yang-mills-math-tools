# 289　WC1–11 的两端、开槽和体积预算

独立核对 [Cap](Cap.md)、同目录 Arcs、Score、Series、Joint、Slot。沿用 Boxes 的原 Wilson 史、S1 有界支、两只固定正热窗、相容格和极限次序。\(L=\log k,\ \rho=\beta/L=O(1),\ \beta\to\infty,\ \ell=1+\log\beta,\ R\asymp\sqrt{\beta/\ell}\)。沿用 WC 的全局层距、同层四倍盒不交、下端控制、左乘次概率、整层中心校正、真实掩膜与 SKT6 的适用限制。以下位置表及深度的选择只读可固定的未动控制和表值。把整层转动在校正后记为 \(g\)。\(E_i\) 和 \(m_i\) 分别为四倍盒的下端能量与主角平方和。

**结论。** 空环存在时，未发现 WC1–11 的致命错误。\(H\) 无上限时，应说明环面上盒的局部坐标，或用下文的大 \(H\) 分支先收掉这类情形。下文 WC7 的共同中点总价对 WC3 足够，WC11 分支只需单盒上端。两端的几何标签相同，补齐的面表各自属于各自的场。

还可在 WC2、WC3 不变时，将 WC1 的两条同时换成一条
\[
                \rho\sum_i n_i^4\ \le C_0 H^2L\ell .                  \tag{CR1}
\]
仅计 \(\rho n_i^2>H^2\ell\) 的盒也够。预列至多 \(\exp(C_0HL)\) 套时，计数只需包括这些盒。未计的盒可在看完控制、表值后任意另选，保持全部盒之间原有的分隔。还有按实际 \(m_i\) 的版本，见 CR7。CR1–7 不依赖下文的 Jacobian 加强。

## 1　逐式核对

**两端。** 在 \(|u(q)v(S_gq)|\,dq\,\Lambda_c(dg)\) 上按各自墙条件补齐。对任一只读一端和表值的事件，在 Cauchy 的该端平方因子中用指示平方等于指示。另一因子按次概率和 Haar 左乘至多一。目标端先固定 \(c,g\) 作左乘，热窗列模方再用 ST4。若用校正前的列，先补原目标，随后对需要翻号的整层在全圆同时翻号。该操作固定 \(c,g_{\rm raw}\)，保持原圆及每张面弦平方。故每端均有 IA2 的 \(C\sqrt{P\Lambda(F)}\)，全程只开一次平方根。若是读接缝的直接掩膜，估计前丢掉它。SKT6 的规平均掩膜则须先吸收于原配对。普通圆本身不需对任意逐点左乘不变。

**实际尺寸。** 深盒 \(D\ge2^{16},\ D\le n,\ D\le R,\ n^2D^2\le L\)。两侧全圆检测区为 \(|x|\le100D+20, |t|\le20D+20\)，切向半边 \(4n+2\)，含面及邻边仍至多 \(C n^2D^2\)。IA5 的 \(r<8D\)，IA10 的 \(b<5s,\ r<8s\)。IS2 的帽档在 \(r(p)\le D/2+4\) 及邻点上至多 \(D\)，\(b<5D,\ a<2D\)。同层四倍盒外加两格只带固定重数，异层最小时间格距 \(40R+100\) 留有余量。活动边限半径 \(3n\)，所遇面仅外伸一步。原法向路保持切向坐标，固定未动控制后，内场导数分块。开槽换到 \(D'=D/256\) 后，\(100D'+20\le R+4\)，\(u_{8D'}<D/3\)。中点单侧只读槽内面。半径、位置、改层、深度合计至多 \(k^{O(1)}\) 种单盒。WC6 用 GP6 时，将单面按共同轴和半圈分成固定多批，每个批次保留正物理余程，重数有界，Hölder 合并。也可在 DX6 的相容条件下直接用其减权估计。先取任意高尾幂再付 IA2。

**任意大的 \(H\)。** 若只称方盒而没有假定四倍盒在某张局部坐标图内，\(H\) 可使 \(4n\) 超过环面短边。这时不能只从同层互不相交推得存在零环。可先在 \(H\ge\sqrt{\beta/\ell}\) 时用 WC2 得 \(E\le c/\beta\le\ell^{-4}\)（充分晚）。[RB8](../physical-fourpath286/Interpolation.md) 的下端好集给 \(\rho m\le C_p\beta E\le C_pc\)，直接用首墙和 IW8–10，坏下端按 IA2 或 SKT9。RB8 在此只用其原下端结论，与本页槽宽无关。在 \(H<\sqrt{\beta/\ell}\) 时，CR1 下所计盒有 \(n_i^2\le C H\sqrt{L\ell/\rho}\le C L\)，未计盒有 \(n_i^2\le H^2\ell/\rho\le L\)。四倍盒均有局部提升，空环逐行 Cauchy 给 \(m_i\le C n_i^2 E_i\)。若原已要求每只方盒带真正空环，原 WC 也可直接使用。另可用原 RB19 或 GS 的更小门槛收掉大 \(H\)，无需延展 RB8。

**确定项归一。** 写 \(a_i=\rho m_i/D_i^2,\ d_i=\rho E_i+\mu_i\)，略去下标。IA7 用权 \(\rho/\sigma\) 时，\(X_r\) 不变，\(K_r,M_r,W,J,\mathcal S,a,d\) 均除以 \(\sigma\)。IA5–6 依次用弧长和二幂壳的 \(a/s\) 可和卷积，均只带一次权。IA9 的尾费为 \(C\mu\)，故 \(W\le C(\mathcal S+\mu)\)。IA10 的两种路差平方分别受 \(C\mathcal S,C\gamma^2\mathcal S\) 控制。在原权下，跨档从 \(s\) 到 \(4s\) 有
\[
 \sum_{s\le D}\bar M_s+\sup_{s\le4D}\bar K_s
 \le C\{\rho E+\gamma^2\mathcal S+\gamma\sqrt{\mathcal S W}\}
 \le C b .                                                       \tag{CR2}
\]
原因是 \(a/r\le1/2\)，跨档比较减去至少 \(M_a/2\)，两条序列从 \(1,2\) 出发，首档用下端梯度及有限时面。双向 IA12 和 IA13 将梯度误差平方控制在 \(C b\)。\(s\le D/8\) 的各均值合计由 \(CJ\) 支付，余档固定只数按 CR2。吸收 \(\gamma\sqrt{\sigma W}\) 得 WC8 第一行。IS3 第一、三行右端为 \(C b\)，第二行为 \(C(W+b)\)。RB17 是逐面二次式。IS7–9 的相应 Cauchy 误差为 \(C\sqrt{\sigma b}\)，纯法向截断另有 \(C\sqrt{\sigma a}\)，非线性弧误差 \(C\gamma\mathcal S\le C\sqrt{\sigma b}\)。IS11 取 \(w=(|B-1|-2\gamma)_+\)，用 IA5 及角尾得到 IS12 的 \(C b\)，其中 \(\gamma^2 W\le C\gamma^2\sigma\)。IS10 乘法顺序为 \((\partial_Y B)_e B_h^{-1}\)。两个梯度同时右乘 \(Y_e^{-1}\) 后取虚部。Euler 配对用 \(\rho r^{-2}\langle A_r,A_r-X_r\rangle=K_r\)，余项由 CR2 与 IA5 加角尾支付。两臂同为正号，墙实面只计一份。故归一没有使用 \(\rho/\sigma=O(1)\)，也未缩放物理作用、概率、Jacobian 或密度指数。

**切向换位可再收紧。** 在 IS13 的第二个边界项，\(\nabla\chi\ne0\) 的两头均有 \(G_r=1\)。将 \(r^{-1}\) 配到 \(|B-G_r|\) 一侧，另一侧保留 \(r\)，得到
\[
 \frac{\rho}{n}\int_*\sum_{\nabla\chi\ne0}
 |\operatorname{Im} B_h|\,|(\partial_Y X)_e|
 \le \frac Cn\sqrt{\mathcal S}
       \left(\sum_{s\le D}s^2\bar K_s\right)^{1/2}
 \le C(D/n)\sqrt{\sigma b}.
\]
第一项用 \(A_r=0\) 以及同一估计换 \(\bar K_s\) 为 \(\bar M_s\)。只要 \(D\le n\)，WC8 第二行可写成
\[
     |\rho(S_{1,i}'-S_{0,i}')-2J_i|
               \le C\sqrt{\sigma_i(b_i+a_i)}.                    \tag{CR3}
\]
IS3、IS8、IS12 中含 \(\nabla\chi\) 的费用只用 \((s/n)^2\le C\)。其余确定步骤均无需 \(D/n\) 趋零。继续使用原 WC8 也能证明 CR1，因下文选的深度满足 \(D_i/n_i\le\sqrt{\rho/(H\ell)}=o(1)/\sqrt H\)。

**合计与密度。** 对原 WC4，三项系数确为 \(\rho n_i^2/R^2,\rho n_i^4/L,\rho H/\lambda^2\)，浅盒乘回的损失至多 \(2^{32}\)。WC5、7 给 \(\sum b_i\le C c/H+C\sqrt{cW}/H\)，Cauchy 在一阶项只乘一次 \((\sum\sigma_i)^{1/2}\)。若沿原式保留切向项，其和至多 \(C_p\lambda\sqrt W\)。WC9 的三个小常数可依 \(\xi,\lambda,c\) 顺序取定。固定控制、表值、未动键后，\(J\) 已经固定。坏配对至少有一端达到导数门槛 \(J/2\) 且二阶上端 \(C J\)。该单端事件按两个符号作固定小步长 \(|z|\) 的换元，密度增益至少 \(e^{|z|LJ/4}\)。把 Jacobian 损失压在 \(e^{|z|LJ/8}\) 以内，给单端概率 \(\le2e^{-|z|L\xi/8}\)。该端速度只使用本端原键。两端各付 IA2 后仍是固定正幂。不能把两份独立补齐的内部面当成同一场的面。

**共同开槽。** \(J<\xi\) 下，各盒 \(D_i'\) 所需的 \(\sum_{s\le4D_i'}\bar K_s\le CJ_i\) 是原权值。中点对全部单盒统一查 \(\Omega\)，无需重新选一套删失。\(256^2a_i\) 和根差 \(C\mu_i\) 仍计入 WC10。固定首末墙，由 \(U_-\) 先恢复首墙 \(a=g a_-\)，再恢复内部真逆。IW9 的一次积分消去负步 Jacobian，总次概率 Cauchy 后的平方只剩一份负步逆 Jacobian。IW8 含正步 Jacobian，换元后首墙为 \(g^2a_-\)，故 IW10。SKT35 只在保留首墙操作的右侧用原圆概率。SKT4–5 取 \(N=\lceil k^{3/4}\rceil,\ m_0=\lfloor k^{1/12}\rfloor,\ \eta_0=m_0^{-2}\)，费用为 \(\sqrt k/(N\eta_0)+m_0\eta_0+1/m_0+N(R+4)/k=O(k^{-1/12}+Rk^{-1/4})\)。总截断只做一次。

## 2　以更短的法向深度放宽几何条件

WC1 蕴含 CR1。对任一盒，\(\rho n_i^4/(H\ell)\) 既由第一条受 \(C L\) 控制，又因 \(\rho=O(1)\) 受 \(C n_i^4/H\) 控制。由 \(n_i^2\le C H L\) 及 \(R^2\asymp\beta/\ell\)，它还受 \(C n_i^2R^2\) 控制。逐项取最小再用 WC1 第二条即可。

现仅假定 CR1，先跳过 \(\rho n_i^2\le H^2\ell\) 的盒，它们的首墙总价 \(\sum\rho m_i\le C H^2\ell E\le Cc\)。在其余盒取
\[
 D_i=2^{\lfloor\log_2 \min\{R,\sqrt L/n_i,\ n_i\sqrt{\rho/(H\ell)}\}\rfloor},
 \qquad
 \sum_i n_i^2D_i^2\le\frac{\rho}{H\ell}\sum_i n_i^4\le C H L.       \tag{CR4}
\]
深浅门槛同 WC4。深度仅由几何及公共参数决定，不增加候选数。每盒仍满足 \(n_i^2D_i^2\le L,\ D_i\le n_i\)。令 \(f_i=\rho n_i^4/L\)。由空环及二幂取整，
\[
 a_i=\frac{\rho m_i}{D_i^2}
 \le C(\ell n_i^2/L+ f_i+H\ell)E_i
 \le C(H\ell+ f_i)E_i .
\]
末步可用 \(n_i^2/L\le C H\sqrt{\ell/\beta}\)。若 \(D_i<2^{16}\)，只在首墙付 \(\rho m_i\le2^{32}a_i\)。总和 \(\sum_i a_i\le C(H\ell+\sum_i f_i)E\le C c\)。这一项一般没有 \(c/H\) 上端，故不能原样代入 WC5。

取 \(\gamma_i=C'\sqrt{\ell E_i}\)，零能量盒跳过。AJ2 给 \(\mu_i\le C\rho n_i^2 E_i e^{-6\ell}\)，其中 \(\rho n_i^2\le C H\sqrt{\beta\ell}\)。于是
\[
 \sum_i d_i\le C c/H,\qquad \sum_i\gamma_i^2\le C c/H^2,\qquad
 \sum_i \sigma_i\le C_p H,\quad \max_i\sigma_i\le C_p .
\]
此后只计深盒。两道面价仍由 WC6–7 给出。关键是分开合计法向截断，
\[
 \begin{aligned}
 \sum_i\sqrt{\sigma_i a_i}
 &\le C\sqrt{H\ell}\sqrt{\textstyle\sum_i\sigma_i}\sqrt E
       +C\sqrt{\max_i\sigma_i}\sqrt{\textstyle\sum_i f_i}\sqrt E
 \le C_p\sqrt c .                                                  \tag{CR5}
 \end{aligned}
\]
第一项用整套上端，第二项只用单盒最大值。其余 \(\sum_i b_i\le C_p(c+\sqrt{c W})/H\)。由 WC8、CR3 得
\[
 \begin{aligned}
 W&\le C_p(J+c/H),\\
 |\rho(S_1'-S_0')-2J|&\le C_p(\sqrt c+c^{1/4}W^{1/4}),\\
 \rho\sup_{|z|\le1}|S_\tau''(z)|&\le C_p(W+c),\\
 \log |\det dF_z|&\ge-C|z|\sqrt c\,L.                              \tag{CR6}
 \end{aligned}
\]
末行仍由 IS16 和 CR4。取固定小 \(\xi\)，再取 \(c\) 足够小，\(J\ge\xi\) 上仍有一端的导数门槛及 \(C'_p J\) 二阶上端。\(J<\xi\) 时，WC10 只需 \(U_0\le C c\)，故 WC3 原样成立。若不使用 CR3，加上的 \(C_p\sqrt{\rho/\ell}\sqrt W\) 在充分晚格仍可吸收。

例如 \(\beta\asymp L,\ H=1,\ n_i=\lfloor L^\zeta\rfloor,\ 0<\zeta<1/4\) 时，单套可取 \(M\asymp L^{1-4\zeta}\ell\) 盒和 \(E\le c/\ell\)。原 WC1 第二条只能给 \(M=O(L^{1-4\zeta})\)。若一只后选盒有 \(n^4\gg L\ell/\rho\)，选 \(H=\max(1,\sqrt{\rho n^4/(L\ell)})\) 得 \(E\le c\min(\ell^{-1},L/(\rho n^4))\)。原 WC1 第一条需 \(H\gtrsim \rho n^4/(L\ell)\)。这些比较只涉及充分条件。若 \(H\) 由控制及表值在预先给定的二幂预算中选择，每级独立满足对应清单数，全部 WC6 失效上端按 \(\sum_{h\ge0}e^{-c_p 2^h L}\) 合计。单盒共同好集不变，导数测试给定控制后只用选中的一级。

## 3　直接使用实际角平方和

再给一个可依角大小改变深度的形式。先把 \(\rho n_i^2\le H^2\ell\) 的盒照前述分流，剩余盒令
\[
 \kappa_i=n_i\sqrt{\rho m_i/L},\qquad K=\sum_i\kappa_i,\qquad
              H^2\ell E+K^2\le c .                               \tag{CR7}
\]
此处要求四倍盒具有真正空环，大 \(H\) 仍可按第 1 节统一处理。\(n_i^2>L\) 的盒只付首墙，因为 \(\rho m_i\le\kappa_i^2\)，这些盒无需进入面价清单。零角盒跳过，若 \(K=0\) 则全部已完成。其余盒取
\[
 v_i=\min(1,H\kappa_i/K),\qquad
 D_i=2^{\lfloor\log_2 \min\{R,\sqrt{Lv_i}/n_i,n_i/\sqrt H\}\rfloor}.
\]
于是 \(\sum n_i^2D_i^2\le L\sum v_i\le H L,\ n_i^2D_i^2\le L\)。由 \(n_i^2\le L\)、空环、\(\rho=O(1)\)，
\[
 a_i\le C\{H\ell E_i+\kappa_i^2+(K/H)\kappa_i\}.
\]
其和为 \(O(c)\)。深盒的 \(\sum\sqrt{\sigma_i a_i}\) 中，第一项如 CR5，第二项按 \(\sqrt{\max\sigma_i}K\) 支付，第三项至多
\(C\sqrt{(K/H)\sum_i\sigma_i\sum_i\kappa_i}\le C_p K\)。
浅盒仍仅付 \(2^{32}a_i\)。\(\rho n_i^2\le\beta\) 保证原 \(\mu_i\) 估计。CR6 和 WC3 照用。

这里的清单必须包括实际选中的深盒与其深度。以下三类情形分别足够。

* 对这类完整清单有 \(\exp(C_0HL)\) 个预置候选。
* 有 \(\exp(C_0HL)\) 个预置容器，每只容器内的潜在深盒数 \(\le L^A\)，其中 \(A\) 固定。允许在内部任意选择这些盒和深度。因为 \(\ell/\rho=L(1+\log\beta)/\beta\ge c_B\log L\)（用 \(\beta\le B L\) 和单调性），被测试的每盒有 \(n_i^2>H^2\ell/\rho\ge c_B H^2\log L\)。故深盒数至多 \(C L/(H\log L)\)，每盒有 \(O(1+\log L)\) 种深度。将盒号和深度逐项编码，额外对数计数 \(O_A(L/H)\)。同理若实际盒数 \(O(H)\)，可全格任意后选。
* 不限制清单总数，用下节的信息误差，信息变量取**含深度**的清单。

CR1 推出 CR7 的数值界，因为 \(m_i\le C n_i^2E_i\)，\(K^2\le C(\rho\sum n_i^4/L)E\)。应用 CR1 时直接取 CR4，不需另行假定实际深度的编码条件。CR7 还允许把任何直接首墙总价 \(\le c\) 的分离盒先剔除。

## 4　选择误差无需 \(\log2\)

按 WC11 补齐空值，在同一个 \(P\Lambda\) 下，以 \(\mathcal F\) 表实际所查的几何清单，以 \(\mathcal R\) 表真实面弦平方表。记 \(Q\) 为联合律，\(Q_0\) 为两边缘的独立积。单端坏事件 \(B\) 在 \(Q_0\) 下的概率 \(r\le e^{-T}\)，\(T=c_pHL\) 可按任意固定大系数选取。令 \(q=Q(B)\)，二元 KL 给
\[
 I_{\rm sel}\ge q\log(q/r)+(1-q)\log((1-q)/(1-r))
             \ge q\{\log(q/r)-1\}.
\]
若 \(q\ge e^{-T/2}\) 且 \(T\ge4\)，则 \(q\le4 I_{\rm sel}/T\)。否则直接付 \(e^{-T/2}\)。分别对两个单端使用 IA2，故 WC11 的额外误差可取
\[
         C\sqrt{I_{\rm sel}/(c_p H L)}+C e^{-c_pHL/4}.             \tag{CR8}
\]
后一项可并入 WC3。也可直接按信息密度 \(\imath=\log(dQ/dQ_0)\) 截断，\(q\le Q\{\imath>u\}+e^{u-T}\)。这一步用单端下的整张真实面表，不把两端补成相同的内部场，亦不把场内的不同盒独立化。中点好集只查全部允许的单盒，对每次逆换元均使用同一个 \(\Omega\)。

## 5　IS16 和 IW7 的另一上端

在 IS2 的**原路径**和原帽均值上，给定不动键、控制及 \(g\)，单盒可用
\[
             |\log|\det dF_z||\le C z^2\gamma^2 n^2(1+\log D) ,
                         \qquad |z|\le1 .                         \tag{CR9}
\]
同样适用于 IW5 的内场映射，改用 \(D'\)。这个估计无需任何好场事件。各盒按原分块合计。以下给出证明。

用 \(\dot U_l U_l^{-1}=h_l\) 识别切向量，提出逐边等距旋转后微分为 \(I+zP\)，其中
\[
 P_{ll'}=B_l (dD_l)_{l'},\qquad B_l=\int_0^1{\rm Ad}_{\exp(-u zD_l)}\,du .
\]
此处 \(D_l\) 为实际冻结的速度。令 \(s_l\asymp\max(1,|p|)\) 为尾点半径档。除给定常速的首墙键外，
\(\|B_l\|\le1,\ \|B_l-I\|\le C|z|\gamma/s_l\)。
IS15 给块行范数和 \(\le C\gamma\)。角场 \(X_a\) 固定。IS2 在有效帽上 \(b\ge4s>j\)，时键自身不会被读到。若 \(l\) 是外向横键，末段倒读自身，前段也读自身只可能在 \(t=-a\)，这时两段相消，整路化成从 \(0\) 至 \(j\) 的直段。其它情形自身只出现一次，搬运后对自身的依赖为 \({\rm Ad}_{U_l}V\)，\(V\) 不依赖该键。于是 IS2 均值的对角微分是 \(h_l\mapsto[h_l,W]\) 的反对称矩阵。乘标量帽系数及截断后迹仍为零。IW5 额外乘径向映射 \(\psi\) 的对称微分，迹也为零。故
\[
     |\operatorname{tr}P|\le C|z|\gamma^2
                 \sum_l s_l^{-2}\le C|z|\gamma^2 n^2(1+\log D).
\]

将 \(P=T+N\)，\(T\) 只取 IS2 最后一段的路径微分，\(N\) 取前两段。可在消去重边前作此拆分。块行范数和分别 \(\le C\gamma\)。\(T\) 的每条依赖边都指向同一切向点和时间、相同臂上外向坐标不小于原坐标的横键。全由 \(T\) 构成的有向闭路只能是单个横键上的自环。因此对 \(m\ge2\)，
\[
  |\operatorname{tr}T^m|\le (C\gamma)^m\sum_l s_l^{-2}.
\]
对前两段，首段所在时间 \(-a\) 及次段所在横坐标 \(b\) 均有最大原子 \(C/s_l\)。再乘 \(|\eta_l|\le C/s_l\)，得
\[
        \|N_{ll'}\|\le C\gamma/s_l^2\le C'\gamma/s_{l'}^2
\]
（非零时 \(s_{l'}\le C s_l\)）。在 \(\operatorname{tr}P^m\) 的任何含 \(N\) 的词中循环移到末位，固定起始键 \(l'\)，沿前 \(m-1\) 步逐行求和，最后一块用 \(C'\gamma/s_{l'}^2\)。合计所有词得
\(
 |\operatorname{tr}P^m|\le (C''\gamma)^m\sum_l s_l^{-2}
\)。
\(\gamma\) 足够小时，迹对数级数绝对收敛，给出 CR9。首墙大角在 IW5 固定，未计入这个内场微分。CR9 保留了两次实际换元各自的 Jacobian，不能将任一因子直接省去。

## 6　按各盒实际半边减小对数能价

另有能量上端，要求有真正的局部空环。写
\[
 x_i=\rho n_i^2,\qquad h_i=\log(1+x_i/H),\qquad
 \mathcal D=\{i:n_i^2\le L,\ x_i>\max(H,H^2h_i)\}.
\]
本节 \(h_i\) 是每盒的对数权，与 IA1 的逐点角尾分开。对 \(n_i^2>L\) 的盒可先另付首墙。以下条件同样给 WC3，
\[
 \boxed{\quad
 H^2\sum_{n_i^2\le L}h_i E_i+
       \rho\sum_{n_i^2>L}m_i\le c,\qquad
 \sum_{i\in\mathcal D}\frac{\rho n_i^4}{h_i}\le C_0 H^2 L .
 \quad}                                                            \tag{CR10}
\]
表数上端仅计 \(\mathcal D\) 的几何，或另用 CR8。对 \(\mathcal D\) 以外的较小盒，若 \(x_i\le H\)，则 \(x_i\le2Hh_i\)，其余有 \(x_i\le H^2h_i\)。故由空环，直接首墙的合计代价 \(\le Cc\)。

在 \(\mathcal D\) 内 \(h_i\ge\log2\)。逐盒把 AJ2 的二维标量镜像 Fourier 截断改为
\[
 N_i=\lceil\sqrt{1+x_i/H}\rceil,\qquad
 \gamma_i=C'\sqrt{h_i E_i}.
\]
低频上端为 \(C(\sqrt{m_i}/n_i+\sqrt{(1+\log N_i)E_i})\le C''\sqrt{h_iE_i}\)。取 \(C'>2C''\) 后，逐点主角超过 \(\gamma_i\) 时高频模至少为角的一半。由 Plancherel，\(\mu_i\le C \rho n_i^2 E_i/N_i^2\le C H E_i\)。于是
\[
 \sum_{i\in\mathcal D}\gamma_i^2\le Cc/H^2,\qquad
 \sum_{i\in\mathcal D}(\rho E_i+\mu_i)\le Cc/H .
\]
取不超过
\(\min\{R,\sqrt L/n_i,n_i/\sqrt H,n_i\sqrt{\rho/(Hh_i)}\}\)
的最大二幂为 \(D_i\)。总面数仍 \(\le C H L\)。因 \(x_i\le\beta\)，对数的凹性给
\[
 \frac{\ell x_i}{\beta}\le C\,\frac{x_i}{\beta}\log(1+\beta)
      \le C\log(1+x_i)\le C H\log(1+x_i/H)=C H h_i .
\]
因此 \(R\) 分支、二幂取整和空环合给
\[
 a_i\le C(Hh_i+f_i)E_i,\quad f_i=\rho n_i^4/L,\qquad
 \sum_{\rm 深}\sqrt{\sigma_i a_i}
 \le C\left(\sqrt{H\sum_i\sigma_i}
          +\sqrt{\max_i\sigma_i\,\sum_{i\in\mathcal D} f_i/h_i}\right)
           \sqrt{\sum_{i\in\mathcal D}h_i E_i}
 \le C_p\sqrt c .                                                  \tag{CR11}
\]
这里先由 CR10 得 \(\sum a_i\le Cc\)，从而 WC7 仍给 \(\sum\sigma_i\le C_pH,\ \max_i\sigma_i\le C_p\)。浅盒仍只多 \(2^{32}\)。CR3、CR6、WC10 原样闭合。若想保留 WC8 的原换位误差，只需将 \(n_i/\sqrt H\) 换为 \(\lambda n_i/\sqrt H\)，按 WC9 的顺序选小常数。CR10 和 CR1 可逐配对择优。

特别地，单只任意后选方盒，\(n^2\le L\)，设 \(h=\log(1+\rho n^2)\)。在
\(\rho n^4\le C L h\) 上，\(E\le c/h\) 足够。若 \(\rho\asymp1,\ n=\lfloor\exp(\ell^\alpha)\rfloor,\ 0<\alpha<1\)，则 \(n^4=L^{o(1)}\)，容许 \(E\le c'\ell^{-\alpha}\)。这是单盒总能量的充分上端，在这一档比 WC2 放宽发散倍数。大角尾通过真实 \(\mu_i\) 支付，未假定每个角都小。

## 7　有限核对

从根目录执行以下命令。审计脚本只用 Python、NumPy 和标准库，不写文件。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-wallcap289/review.py
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-wallcap289/joint.py
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-wallcap289/cell.py
~~~

三条均通过。新脚本种子 289311，检查 92,775 个 CR4、CR7 分量，7,007 组二元 KL，440 个带权协变二次型及 48 份原帽路径微分。权从 \(10^{-12}\) 到 \(10^{18}\)，极小点、能量比例与 Euler 恒等式最大相对差 \(1.4\times10^{-15}\)。微分检查采用一条臂、一个切向点、\(D=4,8\) 的 IS2 局部模板，包括径向 \(\psi\) 与原角两种速度。最大对角块迹 \(2.01\times10^{-18}\)，中心差分最大差 \(1.4\times10^{-11}\)，对数行列式与前 16 项迹级数的最大差 \(1.08\times10^{-15}\)。这是小格上的导数核验，未把这些深度当作可用的深盒。上游 cell 的 IW8–10 积分保留 Jacobian 时残差 \(6.67\times10^{-16}\) 以内，省去后可到 \(0.0344\)。这些算例均未作 Wilson 抽样或 Lean 机证，不替代概率、密度及极限论证。

上述加强仍保留两窗和全局层距。没有证明在无几何、无信息上端时，任意近控表只凭 \(\ell E\) 小即可作同一替代。
