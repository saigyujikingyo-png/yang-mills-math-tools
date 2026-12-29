# 第 263 轮　双向延伸、真实热窗反例与非中心配对的隐藏代价

2026-12-28。式号 BRC。[RMP](../physical-ramp262/README.md) · [SKT](../physical-socket261/README.md) · [ROT](../physical-rotor260/README.md) · [DX6](../physical-defect159/README.md) · [P5–11](../physical-pair110/PRICE.md) · [NS4](../physical-polar218/README.md) · [复算](check.py) · [有限代数](Audit.lean)

**一般裸格档。** 设 \(L=\log k,\ b=\beta E\)。首要结论在 §8–11。

* **任意单层收缩**可将 RMP16 的 \(b\le c_p\beta^{1/3}\) 放宽到 \(b\le c_p\beta^{2/3}\)。在两条真横臂的横向、时向同时延伸，BRC45 将去掉输出窗的充分速率放宽到 \(E_{p_T}(1-J)=o_*(\beta^{2/3}/L)\)。BRC54 另允许 \((1+D/L)E^2\le\delta\)。多层按点隔距见 §10.5，任意密层仍用 BRC2。
* **真实单层反例** BRC29–44 给一族点规等变的保 Haar 左乘。\(E_{p_T}(1-J)\asymp1/\sqrt{\log\beta}\) 时，两头任意固定正热窗夹住的范数趋零。亏量降到 \(1/\log\beta\) 量级仍在每个 \(C\) 上有 \(A_C+B_C<1\)。本族的真实整墙及带对墙亲和度亏量均与 \(\min\{1,(\log\beta)E_{p_T}(1-J)\}\) 同阶。
* **真实密层反例** BRC56–61 用每隔一层的切向磁面选向。独立上端亏量 \(O(\beta^{-1/800})\) 时仍有至少一个 \(C\) 满足 \(A_C+B_C<1\)。两种反例均满足 SKT1，没有构造非中心元。

**两只矩阵。** 在 RMP 的真实普通圆上，保留两只墙内读数的向量差，得到 BRC7。矩阵只用两个正半定二次型相加，无需控制有符号交叉项。用 BRC3 的变长截取，只要 BRC8 中的梯度比较常数趋于无穷，且虚部平方项有固定正下端，就能处理所有 SKT6 收缩。更弱的组合门槛见 BRC9，单层另有 BRC55。未证明这些矩阵条件在原史上自动成立。

**另接 NS4 数值斜率。** 有两条直接适用于同一 Wilson 圆的结论，不要求任何条件协方差上界。两者均允许下端选边，均同时覆盖两两不相邻的 \(O(k)\) 层。

* 若每个 \(g_i\) 到两只中心中较近者的四元数弦距至多 \(10^{-3}\)，则除下端上趋零的同一例外，真实上端亲和度至多 \(e^{-c_0\beta N}\)，\(N\) 是各层内异号边总数。局部版 BRC19 还允许其余位置任意。因而有异号边的这部分在两个正热窗间可整份删除。每层号可以不同。
* 对任意 \(g\)，作 SKT7 的逐层中心校正。给同一可见上端 \(W\)，令 \(\chi\) 为 RMP §6 的一维隐藏报告的负对数亲和度。任一非中心矩阵元，除趋零的绝对质量，须有 \(c_1 D\le\chi\le C_1D\)，且 \(D>(\log k)/10\)。这消去了 RMP25 中由大损失面承担而 \(\chi\) 有界的分支。BRC28 给出实际条件判决的误差。

## 1　原史与热窗删失

取 RMP §1 的同一四维各向同性基本表示 \(SU(2)\) Wilson 圆。正键概率 Haar，反向取逆，正面各一次，面价 \(v_f=1-\Re U_f\)，权 \(e^{-\beta v_f}\)，\(\Re\) 是实半迹。保留时键、点规、普通全 Gauss 迹、动量通量全重数、指定相及共同四体积扣除。物理单位 \(u_j=2^j u_0\) 含 \(k\) 步，\((t,x,y,z)=(s,2T,8,32)\)。同一普通全尾 S1 有界支，固定有限物理菜单、正形状、热窗、相容整步与短时间带严格余量，在共同充分晚外盒及各盒自己的充分细格取原限，再增物理层，记 \(*\)。可为所用见证、热窗和可数前缀保尾细化。先有固定正横长，外部门槛增长在后。未用正峰或 BU28。第 1–3 节只需 \(\beta\to\infty,\ \beta=O(L),\ L=\log k\)。

沿 \(x\) 的单位传递为 \(X_s\)，一步 \(B=X_s^{1/k}\)，\(H=X_s^T,\ Z=\operatorname{Tr}H^2,\ \Pi=\mathbf1_{[\lambda,\infty)}(X_s)\)，\(\lambda>0\) 固定。沿用 SKT2、6 的 \(q=(c,a,\omega)\)。所改整层时键为 \(a\)，下端 \(y,z\) 键 \(V\) 包含于 \(c\)，上端 \(W\) 包含于 \(\omega\)。\(c\) 取原墙键且不受上端点规影响。给 \(c\) 后 \(a\) 的普通圆律恰为 Haar。两两不邻的整层可共用同一只保持非负的 Haar 二范收缩 \(K_c\)。其算子测度 \(d\pi_c(a,a')\) 推至 \(g=a'a^{-1}\) 得次概率 \(\Lambda_c\)。先作 SKT6 的上端点规平均，两头 Gauss 不变时可把原动作换成按 \(\Lambda_c\) 左乘。所有只读 \(c,a,a'\) 的零一掩膜均可先施加。

按 SKT7 取整层共用号 \(z_\ell\) 使总角平方最小，令 \(\theta_i=\arccos\Re(z_\ell g_i)\)，\(i,j\) 为带层号的二维切片点，\(e=(i,j)\) 只取正边。写
\[
 (\nabla_M v)_e=M_e v_j-v_iM_e,\qquad
 D=\beta\sum_i\theta_i^2,\quad G=D/L,\quad E=2\|\nabla_Vg\|^2,
 \quad H_g=\sum_i|\Im g_i|^2 .
\]
四元数范数取欧氏模。给 \(c,a\) 后 \(\omega\) 的密度为 \(p_a^\omega\)，再边缘化至 \(W\) 得 \(p_a^W\)。分别以 \(h\)、\(h^W\) 记两端条件律的亲和度。上端点规使两者只读 \(c,g\)，整圆上翻相应整层使两者均不受 \(z_\ell\) 影响。\(p_T(c)dc\) 为本圆真实下端边缘。

**复核 RMP29。** 对任意配对掩膜 \(A\) 和相应收缩 \(K_A\)，
\[
 \boxed{\quad
 \|\Pi K_A\Pi\|\le \lambda^{-2T} Z
 E_{p_T}\!\int_A h(c,g)\,d\pi_c
 \ \le\ \lambda^{-2T} Z E_{p_T}\!\int_A h^W(c,g)\,d\pi_c .
 \quad}                                                        \tag{BRC1}
\]
确实，热窗单位列 \(u=H H^{-1}u\) 逐点满足
\[
 |u(q)|^2\le\lambda^{-2T}\int H(q,w)^2dw
   =\lambda^{-2T} Zp_T(c)p_a^\omega(\omega).
\]
最后一步用 SKT19 的两条等长横臂。两列逐点相乘后沿 \(d\omega\,dc\,d\pi_c\) 积分给第一界，再按 \(W\) 固定用 Cauchy。对读入 \(\omega\) 的事件可保留第一步相应的有限测度界。非负近首列可先 Gauss 平均再投正热窗，任意事件下误差按收缩性为 \(o_*(1)\)，因为可以先取误差绝对值再去掉事件。这就是 RMP22，以下写 \(\mu_{il}\) 表 RMP17 的原列配对测度，\(s=4,\ l\notin\{i,\tau i\}\)。将 BRC1 用于 RMP16 的补集，坏下端单计一次，即为 RMP29 第一行。RMP28 的 \(1/8\) 来自 \(E=2\|\nabla_Vg\|^2\) 和 RMP27 的 \(1/4\)。这里无需假设 \(\pi_c\) 的行边缘是 Haar。

## 2　按角平方选横程

对固定 \(p>0\)，取充分小的同一常数 \(\delta>0\)。在 RMP16 原有小 \(\beta E\) 区外，可将截取扩大到以下并集
\[
 \boxed{\quad
 D\le L/10
 \quad\text{或}\quad
 \beta E\le c_p\beta^{1/3}
 \quad\text{或}\quad
 (1+G)^3\le\delta\beta,\quad(1+G)^2E\le\delta .
 \quad}                                                        \tag{BRC2}
\]
末项中两个不等式须同时成立。固定 \(G\) 上端的截取是它的特例。对按这个并集所截的 \(K^{\rm in}\)，有同一对原词 \(g_\pm\ge0,\ g_++g_-\le1\) 和
\[
  \|\Pi(K^{\rm in}-V_{g_+}-V_{g_-}\tau)\Pi\|=o_*(1),\qquad
                   \mu_{il}(\mathrm{in})=o_*(1).                 \tag{BRC3}
\]
也有 SKT1、28 的相应结论。原词总横宽 \(o(k)\)，所用时间带与 RMP16 相同。

前两项用 SKT8、RMP14。末项用 \(d=\lceil C_0(1+G)\rceil\) 步的 RMP7。RMP13 除以 \(L\) 后由 \(\beta=O(L)\) 及 \(1+\log d\le d\) 至多
\[
 C_p\{G/d+d(1+G)E+d^2(G/L+E)+d^2G/\beta+G/\sqrt\beta+\sqrt{GE}\}
 \le C_p/C_0+C_{p,C_0}(\delta+\sqrt\delta+\beta^{-1/6}).
\]
先定 \(C_0\)，后缩 \(\delta\)，可使 \(d\le d_*=\lceil\beta^{1/3}\rceil\)，充分晚右侧至多 \(1/2\)。好事件在 RMP5 预先查至 \(d_*\)，不按实得场另选尾常数。各分组按上述顺序去重，第三组再按 \(d\) 分开。每组在右边补空步至 \(d_*\)。使用 RMP15 时每组的 \(\mathbf1_{\Omega(1)}\) 放在各自的积分内。二次项先对整份次概率作 Cauchy，外推后二倍左乘仍按互斥分组共同保 Haar，故开核二阶上端仍为 \(\sqrt k\|B\|^{d_*}\)。一次项删失的右窗误差逐组按 SKT35 支付，共 \(O(d_* k^{-p/2})\)。首墙坏场用 SKT9。SKT4–5 的槽数仍取 \(\lceil k^{3/4}\rceil\)。这证明 BRC3，对任意细分掩膜一致。

## 3　两只正半定矩阵与两个尺度

采用 RMP §8–9 的源端标架 \(Y_e=a_i W_e a_j^{-1}\)，\(U_g y=(g_i^{-1}y_e g_j)_e\)，目标端在这套标架中的律为 \(U_g\) 推前。\(m,\Sigma\) 是 \(Y\) 给 \(c\) 后的均值、协方差。对每根 \(W_e\) 的四只墙内单位旁路之和 \(L_e\)，记
\[
 \mathcal T_e=(3/\beta)W_e-P_{W_e}L_e,\qquad
 P_w v=v-(w\cdot v)w .
\]
用和 \(Y\) 一样的标架搬回，给 \(c\) 后的均值、协方差记作 \(m^{\rm w},\Sigma^{\rm w}\)。选只依赖 \(c\) 的可测正权 \(w_e\)，使两只协方差均受 \(\operatorname{diag}_e(w_e I_4)\) 支配。可取共同的算子范上端。写 \(\|f\|_w^2=\sum_e |f_e|^2/w_e\)，
\[
       P=\|\nabla_m g\|_w,\qquad Q=\|\nabla_{V+m^{\rm w}}g\|_w .
\]
则
\[
 \boxed{\qquad
 hP\le2\sqrt{1-h^2},\qquad
 hQ\le2\sqrt{1-h^2}+\sqrt{P^2+E/2}.
 \qquad}                                                       \tag{BRC4}
\]

证明。给 \(c,a,a'\)，写 \(d\gamma_\omega=\sqrt{p_a^\omega p_{a'}^\omega}\,d\omega,\ \Delta=(U_g-I)V\)。\(\mathcal T^0,\mathcal T^1\) 表两端的场都搬入源端标架。因恰有一只穿面旁路改变，同一份 \(\omega\) 上有向量恒等式
\[
            \Delta+\mathcal T^1-\mathcal T^0
                    =((Y_e\cdot\Delta_e)Y_e)_e.                  \tag{BRC5}
\]
对源端任一向量读数 \(F\)，若其协方差受所选分边矩阵控制，则
\[
 \left\|\int(F-E_aF)\,d\gamma_\omega\right\|_w\le\sqrt{1-h^2}.
\]
沿任一对偶单位向量作 RMP27 的中心化 Cauchy 即得。目标端同理，因 \(U_g\) 分边正交。把它用于同一个 \(Y\) 读数给第一界。再用于 BRC5 左边，两只均值为 \(m^{\rm w},U_gm^{\rm w}\)。右边向量积分的加权范数平方由 Cauchy 至多为
\[
 E_a\sum_e (Y_e\cdot\Delta_e)^2/w_e
   \le\sum_e |((U_g-I)m)_e|^2/w_e+\sum_e|\Delta_e|^2
   =P^2+E/2.                                                   \tag{BRC6}
\]
均值项逐边用 \(|m_e\cdot\Delta_e|\le|((U_g^*-I)m)_e|=|((U_g-I)m)_e|\)。这一步没有把 BRC5 与某一固定向量内积后再控制其余方向。故得 BRC4，特别有
\[
             \boxed{\quad h^4(P^2+Q^2)\le20+E .\quad}             \tag{BRC7}
\]
只需将第二界平方，用两倍平方和及 \(h^2P^2\le4\)。任一方差权极不均匀也可照算。BRC6 的 \(E/2\) 还可用 \(\sum_e\|\Sigma_{ee}\|_{\rm op}|\Delta_e|^2/w_e\) 代替。

在每只 \(c\) 下，若有可测 \(\alpha,\nu\ge0\) 满足对所有四元数场 \(v\)
\[
 \|\nabla_m v\|_w^2+\|\nabla_{V+m^{\rm w}}v\|_w^2
     \ \ge\ \alpha\|\nabla_Vv\|^2+\nu\,(\beta/L)\sum_i|\Im v_i|^2 ,
                                                                 \tag{BRC8}
\]
且在 \(p_T(c)dc\) 下依概率有
\[
 \boxed{\quad
     \alpha\longrightarrow\infty,\qquad
     \alpha/\beta^{2/3}+\nu\sqrt\alpha\longrightarrow\infty ,
 \quad}                                                        \tag{BRC9}
\]
则 BRC3 的第一式对整份 \(K\) 成立，SKT1、28 同样适用。BRC8 是实对称矩阵比较，无需两个算子有同一个零空间。可逐个测试有理参数，矩阵读数仅用于删失上界。特别允许 \(\alpha\) 缓慢增长而 \(\nu\) 有固定正下端。

证明。固定 \(0<\varepsilon<1\)，在截取以外若 \(h\ge\varepsilon\)，BRC7–8 给
\[
       \alpha E/2+\nu(\beta/L)H_g\le (20+E)/\varepsilon^4.
\]
若 \(\alpha\) 大于只依赖 \(\varepsilon\) 的常数，则 \(E\le C_\varepsilon/\alpha\)。BRC2 第二项的补集给 \(\alpha\le C_\varepsilon'\beta^{2/3}\)。第三项的补集迫使 \(1+G\ge c_\varepsilon\sqrt\alpha\)，分别用 \((1+G)^3>\delta\beta\) 或 \((1+G)^2E>\delta\) 即见。逐层按 ROT13c 用实部阈值切号，再取角平方较小的号，得
\[
       D/\beta\le C\{H_g+E(H_g+E)\}.
\]
故 \((\beta/L)H_g\ge c'_\varepsilon\sqrt\alpha\) 对充分大的 \(\alpha\) 成立。于是 \(\nu\sqrt\alpha\le C''_\varepsilon\)。这与 BRC9 只在趋零的下端集合上相容。BRC1 先付该集合再令 \(\varepsilon\downarrow0\) 即得。在任意非中心元上，这也给出必要条件，除任意小的绝对质量，\(\alpha\) 有界或者两项之和有界，常数可依赖遗漏量。

**代数核对。** RMP33 的有符号量在 \(V+m^{\rm w}\) 的位移垂直于 \(V\) 的位移时可以为零，BRC4 仍测试其长度。若两端可见律相同，BRC5 给 \(h=1,\ P=0,\ Q^2\le E/2\)。后一结论还包含径向方差，不能凭 \(h=1\) 把该项抹掉。

## 4　给下端后同时控制稀疏的坏事件

第 4–7 节另用
\[
              \liminf\beta/L>3/(81/10)=10/27 .                 \tag{BRC10}
\]
在 NS4 逐固定物理层的 \(\beta=(11/(3\pi^2)+o(1))L\) 上成立，余量在每层可一样选。一般档 \(\beta=O(L)\) 不推出 BRC10。若改层总点数为 \(O(k^d)\)，分子 \(3\) 可换成 \(d\)，单层用 \(d=2\)。

对每根所改时键 \(a_i\)，记六条同向三键旁路为 \(p_{i,u}\)，\(u=\pm x,\pm y,\pm z\)。令
\[
 T_i=\sum_{u=\pm y,\pm z}a_i\cdot p_{i,u},\quad
 r_i=\Big|\sum_u p_{i,u}\Big|,\quad
 f_i=r_i-a_i\cdot\sum_u p_{i,u}.
\]
\(T_i\) 是本墙上该时键的四张时间面实半迹和，只读 \(c,a,W\)。\(f_i\ge0\) 为把这根键改成条件最大值时可省的面价。取以该键尾为中心、四轴格距至多 24 的盒内全部面为 \(\mathcal F_i\)，足以包含下文的每一份局部面集。这里宽度固定，只用于普通圆的误差估计。令
\[
       B_i=\{\textstyle\sum_{f\in\mathcal F_i}v_f>81/10\}
                     \ \cup\ \{f_i>1/200\}.                     \tag{BRC11}
\]
这些事件均上端点规不变。存在常数 \(b,t_0>0\) 和只读 \(c\) 的集合 \(\mathcal C\)，满足 \(p_T(\mathcal C^c)=O(k^{-b})\)。对每个 \(c\in\mathcal C\)，所有 \(a\) 和任意事前确定的 \(0\le u_i\le4\) 有
\[
 \boxed{\qquad E_{p_a}\exp\{t_0\beta\sum_i u_i\mathbf1_{B_i}\}
          \le \exp\{e^{-b\beta}\sum_i u_i\}.\qquad}             \tag{BRC12}
\]
\(p_a\) 为给 \(c,a\) 的全余场真实条件律。常数可缩小，事件也可换为受其支配的可见事件。

把点分成固定 \(J\) 色，使同色两个盒子间至少空一格，周期接头用有界度图贪心染色即可。先取同色任一指定的 \(n\) 点。对第一类事件同时发生，由 DX6 用 \(t=1-1/\beta\) 得
\[
      \Pr(\text{全部发生})\le
          [\beta^{3|\mathcal F_i|/2} e^{-(\beta-1)81/10}]^n .
\]
选小 \(\zeta>0\) 使 \((81/10-2\zeta)\beta\ge(3+\zeta)L\) 充分晚成立。按 \(c\) 条件概率超过 \(e^{-\zeta\beta n}\) 的事件作 Markov。再对所有颜色、所有 \(n\) 和所有所选位置取并，遗漏至多 \(J\sum_{n\ge1}(Ck^{-\zeta})^n\)。在余下的下端上每只同色子集都过关。对第二类，给齐这些时键外的原键，各时键条件独立。单根权正比于 \(e^{-\beta f_i}\)，归一积分至少 \(c'\beta^{-3/2}\)，由半径 \(\beta^{-1/2}\) 的三球帽及 \(r_i\le6\) 即得。所以同时发生的条件上端为 \((C'\beta^{3/2}e^{-\beta/200})^n\)，积分后对每个 \(c\) 有效。

两类联合事件均可在给 \(c\) 后再给任意 \(a\)，因为同时上端点规对 \(a\) 传递且不改事件。有限格严格正权给出一致的条件版本。对 \(B_i\) 同时发生按两类指派，任一指派有一类至少 \(n/2\) 点，至多 \(2^n\) 种指派。故所有同色指定子集同时坏的条件概率至多 \(e^{-b_0\beta n}\)，\(b_0>0\)。对一色展开指数的乘积，用
\(e^{Jt_0\beta u_i}-1\le u_i(e^{4Jt_0\beta}-1)/4\)，取 \(4Jt_0<b_0/2\)。再对 \(J\) 色用 Hölder 即得 BRC12。没有在给 \(c\) 以后把同色盒子称为独立。

### 4.1　四张墙内时间面有正的条件余量

有以下逐场蕴含
\[
                         B_i^c\ \Longrightarrow\ T_i>1/200 .     \tag{BRC13}
\]
使用 [P8–11](../physical-pair110/PRICE.md) 的单边 498 面估计，记
\(L_i'=\sum_{\{u,-u\}}(1+p_{i,u}\cdot p_{i,-u})\)，三对各一次。所需下端为
\[
       \sum_{498}v_f\ \ge\
           11.21-r_i-.326r_i^2+.191L_i'.                       \tag{BRC14}
\]
这里具体取 P11 的 \(A=0,\ j=T,\ z=0,\ \alpha=\cos(\pi/8)/2,\ v=1\)，从而 \(\nu=e=\beta_*=0\)。P11 的常数项、\(L_i'\) 系数和 \(r_i^2\) 扣款系数分别为 \(11.21705\ldots,.19115\ldots,.32585\ldots\)。[复算](check.py) 以有理区间核对。为说明适用范围，可先把时键改到单键条件最大点，中心六面之和变小到 \(6-r_i\)，旁路及外圈不变。P8 在 \(A=0\) 不用第二根边的驻值，P9 末平方直接去掉。用 P7 把 \(T\Delta\) 全给电面，P10 的修正系数为零。余下两个正配方给 P11，从未限制 \(r_i\) 的大小。原文 \(r_i\le.414\) 用于 P11 之后对另一数值门槛的比较，此处不用那一门槛。

若 \(T_i\le1/200\) 且 \(f_i\le1/200\)，则 \(r_i\le2.01\)。当 \(r_i\le1.9\)，BRC14 至少 \(8.13314\)。否则
\[
    |p_{i,x}+p_{i,-x}|\ge r_i-f_i-T_i>1.89,\qquad
    L_i'\ge\tfrac12|p_{i,x}+p_{i,-x}|^2>1.78 .
\]
此时 BRC14 至少 \(8.2229074\)。两种均与 BRC11 的好盒矛盾。注意只查面价而不查 \(f_i\) 会漏掉方向完全偏离最大值的时键。

## 5　只看上端 \(W\) 就能排除的三种局部图形

固定 \(c,a,a'\)，在源端记 \(B_e(a)=a_i^{-1}V_e a_j\)，两端在同一 \(W\) 上比较。称某正边被标记，如果
\[
      \tfrac12|B_e(a)+B_e(a')|
      =\tfrac12|V_e+(U_g V)_e|\le10^{-3}.                       \tag{BRC15}
\]
标记只读 \(c,g\)。令 \(\mathcal I(c,g)\) 是所有点 \(i\) 中，在同层以 \(i\) 为中心的二维格距八步内可以看到以下三种之一的点集。图形中的正边均要求两端在该范围内。其余边任意。

1. 某点相接的四边全部被标记。
2. 某相邻两点组成的集合的六条外边界边全部被标记。
3. 七条不同的标记边。

若 \(i\in\mathcal I\)，在同一个 \(W\) 上，源、目标各自任意补全其余原场，至少一端的 \(B_i\) 或相应小图形的中心坏事件须发生。第一种的 \(f\) 要查在图形中心，故在使用 BRC11 时明确将 \(B_i\) 扩为
\[
        B_i^+=B_i\ \cup\ \bigcup_{j:\,d(i,j)\le8}
                                  \{f_j>1/200\}.                 \tag{BRC16}
\]
BRC12 对 \(B_i^+\) 仍成立，缩小 \(b,t_0\) 即可。确实同色子集各指派一个失败点，仍在不同的盒内，可能指派数只乘固定常数的 \(n\) 次幂。

标记边的两个时间面损失平均至少 \(q=999/1000\)。第一种图形中四边实半迹和的两端平均至多 \(4/1000<1/200\)，用 BRC13 的 498 面子集，它们都在 \(\mathcal F_i\) 内。第三种图形，对每条标记边的 \(t,y\) 或 \(t,z\) 面，沿 \(\pm x\) 各取一个相邻基本立方。立方的其余五面经适当共轭和取逆，其乘积给该面；可按立方表面展开消去内部边。把外面价格按经过它的路径次数平分。两只 \(t,x\) 面各至多重复四次，另三只各用一次。沿五因子用弦三角及带权 Cauchy，得每条路径至少追加本面损失的 \(1/(4+4+3)=1/11\)。故两端平均总价至少 \(7q(1+2/11)>8.26\)。

### 5.1　六条边的单独费用

第二种图形同取十二只立方。六只中心面连同十二条五面路径的并集有 58 面。对每只旧面 \(f\) 取只含这一只旧面的所有基本立方。令 \(n_h\) 为新面 \(h\) 在所取立方的出现次数，将各个新面按 \(1/n_h\) 平分。每个这样的立方给旧面 \(f\) 的系数追加 \(1/\sum_{h\ne f} n_h\)，仍是带权 Cauchy。总面集为 320 面。每只旧面获得的权再按十二条原路径的使用次数平分。中心六面各自保留一份。原路径的权从小到大恰为

| 路径数 | 五个权 |
|---:|---|
| 8 | \(1/3,9/8,9/8,8/7,55/42\) |
| 4 | \(1/3,9/8,9/8,8/7,61/42\) |

[程序](check.py) 以四维整数顶点集构造立方并核每一面。对五权 \(w_i\)，令 \(m=(\sum1/w_i)^{-1},\ x_i=m/w_i\)，路径的端点损失为 \(v\)。用 [P5](../physical-pair110/PRICE.md)，
\[
    \sum_i w_i v_i\ge
        mv+\tfrac m6(1-\sum x_i^3)v^2
        \ge .1558v+.023v^2 .                                   \tag{BRC17}
\]
简证。令 \(s_j=\sum_{i\le j}x_i\)。取单位四元数部分积，减去参数 \(s_j\) 的端点弦插值。交叉项相消，剩余向量的模至少 \(s_j(1-s_j)v\)。将向量换成模后能量只减，再换成这个抛物线只减，因抛物线的带权负二阶差非负。代入求和即得第一界。顺序任意。每端用各自实得面，先取两端平均再用凸性，得到
\[
                 6q+12(.1558q+.023q^2)>8.137 .                   \tag{BRC18}
\]
所有额外面均在 \(\mathcal F_i\) 内。于是第二、三种图形至少一端违反面价上端。这里两端只共用首墙的 \(V,W\)，横向原键可完全不同。

### 5.2　真实亲和度和局部换号

给 \(c,a,W\)，记 \(b_i(a,W)\) 为没有任何隐藏原场补全能使 \((B_i^+)^c\) 成立的指示。可取紧集投影，事件可测。它受每份补全的 \(\mathbf1_{B_i^+}\) 支配。对任一 \(i\in\mathcal I\)，上面给出 \(b_i(a,W)+b_i(a',W)\ge1\)。把 BRC12 分别用于两端，取 \(u_i=1_{\mathcal I}\)，在 \(W\) 上加权 Cauchy。对 \(c\in\mathcal C\) 的所有配对，充分细格有
\[
 \boxed{\qquad
       h(c,g)\le h^W(c,g)\le
              \exp[-c_0\beta|\mathcal I(c,g)|],\qquad c_0>0 .
 \qquad}                                                       \tag{BRC19}
\]
确实左侧可先乘 \(e^{t_0\beta|\mathcal I|/2}\)，右侧期望由 \(e^{e^{-b\beta}|\mathcal I|}\) 控制。BRC1 因而允许对整份收缩统一丢弃 \(\mathcal I\ne\varnothing\) 的部分，误差至多 \(\lambda^{-2T}Z(e^{-c_0\beta}+O(k^{-b}))\)。

设某边周围十步内每点到所选中心号的弦距至多 \(10^{-3}\)，该边两端选号不同。异号边必满足 BRC15。画出全部异号边的二维对偶边，经过每个对偶点的数目为偶数，因每个小方形上换号偶数次。若含本边的连通部分至少有七条边，可从它开始连取七条，均在八步内。否则该部分是长四或六的简单环，因两条环至少需八边，局部无绕圈。方格上的四环围一点，六环围相邻两点，后者由两方向跨度之和至多三即得。两种恰给前两只图形。因此该边的端点属于 \(\mathcal I\)。若全层各点均在所选中心附近，有 \(|\mathcal I|\ge N/4\)。在非中心元上除趋零质量外，每条局部异号边十步内都得有一点离两中心均超过 \(10^{-3}\)。结论仍允许整层一致近号的连续小转动。

另一个只涉及 \(m\) 的后果是：在 \(\mathcal C\) 上，充分晚每点都有
\[
        \sum_{e\ni i} V_e\cdot m_e\ge1/250,\qquad
        \sum_{e\ni i}|m_e|^2\ge1/(4\cdot250^2).                 \tag{BRC20}
\]
取 BRC13 的真实条件均值并用 BRC12 的单点界即可。若给定每层一只号后，所有偏离该号的点在各层互不相邻，则
\(\|\nabla_m g\|^2\ge\sum_i|g_i-z_\ell|^2/(4\cdot250^2)\)。在 BRC2 外后者有固定正下端。故该类操作只需 \(\|\Sigma\|_{\rm op}\to0\) 依概率即可用 RMP27 删除，既不查 \(\Sigma^{\rm w}\) 也不用其余方向的梯度比较。

## 6　全余场的亲和度与整层角位移

先将目标时键逐层乘 SKT7 的 \(z_\ell\)，仍记作 \(a'\)，令
\[
        u_i=|a_i'-a_i|,\qquad A=\sum_i u_i^2,\qquad
                4D/\pi^2\le\beta A\le D .
\]
以下 \(h_{\rm all}=\int\sqrt{p_a p_{a'}}\) 是**校正后**给齐两份首墙时键的全余场亲和度，隐藏原键逐根对齐。对所有 \(c\in\mathcal C\) 及所有配对有
\[
 \boxed{\qquad
         e^{-5D/4}\ \le\ h_{\rm all}(c,g)\ \le\ e^{-\rho D}
         \qquad(\rho>0).
 \qquad}                                                       \tag{BRC21}
\]
不作校正时同证，但 \(D\) 要用未校正的总角平方乘 \(\beta\)。可见 \(W\) 和 \(\omega\) 的边缘仍允许上述中心校正。

### 6.1　增加两侧的相邻时键

作流的键 \(w_j\) 取两类。第一类是上端切向键 \(W_e\)。第二类是沿横向前后各一步、同一层同一二维点的时键 \(a_{i,\pm}\)。令 \(l_{i,\pm},l'_{i,\pm}\) 分别为从本墙下、上端沿该方向出发的横键，倒向取逆。这两类键所对应的单位系数分别为
\[
     V_j(a)=B_e(a),\qquad
     V_j(a)=l_{i,\pm}^{-1}a_i l'_{i,\pm}.
\]
改动的每张面恰有一个这样的动键，实半迹为 \(V_j(a)\cdot w_j\)。所有这些系数均不读任何动键。记
\[
   \Delta_j=V_j(a')-V_j(a),\qquad
   M=\sum_j |P_{w_j}\Delta_j|^2,\qquad
   U=\sum_i u_i^2(\mathbf1_{B_i(a)}+\mathbf1_{B_i(a')}) .
\]
这里 \(B_i(a)\) 为 BRC11 事件，和单面系数 \(B_e(a)\) 按下标区分。共同全余场上的两份面价均用各自的时键。由 \(|\Delta_e|\le u_i+u_{i'}\) 和两只横面上的 \(|\Delta_{i,\pm}|=u_i\)，有 \(\sum_j|\Delta_j|^2\le10 A\)。关键逐场式为
\[
              A\le C_* M+U,\qquad C_*=82\cdot128^{10}.          \tag{BRC22}
\]

取 \(\theta=1/128,\ \eta=\theta^5\)。对任何 \(u_i>0\) 且两端 \(B_i\) 均不发生的点，在同层四步范围内必有
\[
                      |P_{w_j}\Delta_j|\ge\eta u_i
\]
的一个面。范围包括一端在四步内的切向时间面和点在四步内的两侧横向时间面。反设全小于此值。每个 \(\Delta_j\ne0\) 的面的两端平均损失满足
\[
 1-\tfrac12 w_j\cdot(V_j(a)+V_j(a'))
                 \ \ge\ 1-|P_{w_j}\Delta_j|/|\Delta_j| ,        \tag{BRC23}
\]
因和向量垂直于差向量，长至多二。

从单点 \(i\) 起，每次若有外邻点的 \(u\) 至少为已有集合内最小 \(u\) 的 \(\theta\) 倍，就加入一个。在不能增加或已达五点时停止。已有 \(n\) 点时最小 \(u\) 至少为 \(\theta^{n-1}u_i\)。若达五点，十只不同横面的两端平均总价至少 \(10(1-\theta)>81/10\)。若停于二至四点，边界至少六条，因每个占用的行和列分别贡献至少两条，且行列数之和至少三。边界上的 \(|\Delta_j|\ge|u_l-u_{l'}|\ge(1-\theta)\theta^3 u_i\)。故至少四只横面和六只边界面，每只平均价至少 \(1-\theta\)，仍矛盾。若只停于一点，其四条切边的 \(|\Delta_j|\ge(1-\theta)u_i\)，BRC23 给两端 \(T_i\) 的平均至多 \(4\eta/(1-\theta)<1/200\)，与 BRC13 矛盾。每条边的两端各在至多 \(1+2\cdot4\cdot5=41\) 个四步菱形内。对点求和，坏点按 \(U\) 付费，即得 BRC22。

### 6.2　按动键切向得分作一次指数估计

给 \(c,a,a'\)，取 \(\dot w_j=P_{w_j}\Delta_j\) 的同时流。即使系数依赖未动键，也可先固定这些键再沿流换元。拉回 \(p_a\) 并乘 Jacobian，在零时的对数导数记 \(G_a\)。速度至多 \(|\Delta_j|\)，加速度至多 \(2|\Delta_j|^2\)，散度为 \(-3w_j\cdot\Delta_j\)。每面至多四根动键，对数权二阶导绝对值至多 \(5\beta\) 乘所含动键的 \(|\Delta_j|^2\) 之和。每键有六面，另付 Jacobian 的 \(3|\Delta_j|^2\)。故对所有实流时的总二阶上端为 \(330\beta A\)（\(\beta\ge1\)）。拉回积分仍为一，于是
\[
 E_{p_a}e^{tG_a}\le e^{165t^2\beta A},\qquad
 G_{a'}-G_a=\beta M,\qquad
 \int e^{t\beta M}\sqrt{p_a p_{a'}}\le e^{660t^2\beta A}.         \tag{BRC24}
\]
中式仅需对密度比求导，雅可比抵消。末式按两端施 Cauchy。本式对全余场，若先积掉相邻时键，该键的得分差便不能保留。

写 \(d\gamma_{\rm all}=\sqrt{p_a p_{a'}}\) 乘余场 Haar。对 \(4t\le t_0\)，由 BRC12 用权 \(u_i^2\)，两端一次 Cauchy 得
\(\int e^{2t\beta U}d\gamma_{\rm all}\le e^{e^{-b\beta}A}\)。
BRC22、24 再一次 Cauchy 给
\[
 e^{t\beta A}h_{\rm all}\le
       \exp\{1320 C_*^2 t^2\beta A+\tfrac12 e^{-b\beta}A\}.
\]
取固定 \(0<t\le\min(t_0/4,1/(5280C_*^2))\)，即得 BRC21 上界，可取 \(\rho=2t/\pi^2\)。下界对每个 \(c\) 成立。沿 SKT8 的主角流同时计两侧面，完整圆对数密度的二阶导绝对值至多 \(10D\)。给 \(c\) 后沿途时键的归一分母相同，因其边缘为 Haar。两端对数平均至少为中点减 \(10D/8\)，用中点概率积分即可。

## 7　可见大重叠时，隐藏标量必须强烈分离

令 \(Y=W\)，也可取 \(Y=\omega\)。给定 \(c,a,a'\)，写 \(d\gamma_Y=\sqrt{p_a^Yp_{a'}^Y}\,dY\)。条件于 \(Y\) 后其余原键的亲和度记 \(e^{-\chi_Y}\)。给 \(W\) 时就是 RMP20 的 \(\chi\)。两种选择都只需一维条件报告。具体为
\[
 \begin{aligned}
  \ell&=\log(p_{a'}/p_a)=
       \beta\sum_e(B_e(a')-B_e(a))\cdot W_e+s_R,\\
  s_R&=\beta\sum_i(a'_i-a_i)\cdot(p_{i,+x}+p_{i,-x}),\\
  r_Y&=E_{p_a}(e^\ell\mid Y)=p_{a'}^Y/p_a^Y,\qquad
  \chi_Y=\tfrac12\log r_Y-\log E_{p_a}(e^{\ell/2}\mid Y).
 \end{aligned}                                                  \tag{BRC25}
\]
在 \(W\) 已知时首行的可见项从 \(\chi_Y\) 中相消。这里用完整标量 \(s_R\)；RMP §7.2 进一步边缘化的 \(\chi_\partial\) 不由本论证得到同一下界。

BRC21 及条件分解给出第一个指数矩。对第二个，沿上述主角流在 \(0,1,2\) 和 \(-1,0,1\) 外推，用同一分母得到 \(E_{p_a}e^{2\ell},E_{p_a}e^{-\ell}\le e^{10D}\)。又由 Jensen
\(e^{2\chi_Y}\le r_Y E_{p_a}(e^{-\ell}\mid Y)\)。按 \(p_a^Y\) 对 \(r_Y\) 和后一条件期望的平方根施 Cauchy，得
\[
 \boxed{\qquad
   \int e^{\rho D-\chi_Y} d\gamma_Y\le1\quad(c\in\mathcal C),
   \qquad
   \int e^{\chi_Y-10D}d\gamma_Y\le1\quad(\text{任意 }c).
 \qquad}                                                       \tag{BRC26}
\]
第一界用的是**同一**下端好集上的所有配对，避免对 \(e^{\rho D}\) 乘一份与 \(D\) 无关的坏场误差。若用 BRC26 代替 RMP29 中 \(h^W\)，对 \(c\in\mathcal C\) 有
\[
            h^W \le e^{-\rho D/2}
                +\sqrt{P_a^W(\chi_W>\rho D/2)} .
\]
因此只需在一只普通参考圆上按 \(p_Tdc\,d\pi_c\) 检查 BRC2 外的后项趋零，即可把 BRC3 用于整份 \(K\)。对整墙 \(Y=\omega\) 可直接代 BRC1 第一界。

取 \(c_1=\rho/2\)。原列非中心配对除 \(o_*(1)\) 的绝对质量外同时满足
\[
 \boxed{\quad
  D>L/10,\qquad \beta E>c_p\beta^{1/3},\qquad \mathcal I=\varnothing,
        \qquad c_1D\le\chi_W,\chi_\omega\le 11D .\quad}           \tag{BRC27}
\]
确实先用 BRC3、19、BRC1 去掉前三项的违例以及 \(\mathcal C^c\)，再在 \(D>L/10\) 上用 BRC26 的两个尾界，分别至多 \(e^{-\rho D/2}, e^{-D}\)。RMP22 只转移有界事件，未放入指数权。BRC2 末项的补集也可同时要求。

**判决阈值可用实得面权比的零点。** 除上述同样意义的趋零质量，在两种 \(Y\) 下均有
\[
 \boxed{\quad
 P_a(\ell\ge-c_1 D\mid Y),\
 P_{a'}(\ell\le c_1 D\mid Y)
                      \ \le\ e^{-c_1 D/4}.
 \quad}                                                       \tag{BRC28}
\]
因为 \(\int e^{\pm(\log r_Y)/2}d\gamma_Y=1\)，可同时要求 \(|\log r_Y|\le c_1 D/2\)。给 \(Y\) 的两端分别有
\(E_a e^{\ell/2}=\sqrt{r_Y}e^{-\chi_Y}\) 及
\(E_{a'} e^{-\ell/2}=e^{-\chi_Y}/\sqrt{r_Y}\)。用 BRC27 和 Markov 即得。判决只额外读取两侧相接横面给出的一个实数。这里没有证明实际可见配对一定不能满足 BRC28。

## 8　原 Wilson 反例：独立上端的慢亏量不能去掉输出窗

本节只用一般档，回到 SKT6 **单层**，取 \(c=V\)。用 [NT44](../physical-torsion223/README.md) 对同朝向不同目标面的二阶估计。选
\[
 m=\left\lfloor \tfrac1{200}\log_2\beta\right\rfloor,\qquad
 R=2^m,\qquad r=\sqrt{\zeta/(\beta m)},\qquad
                \zeta_0\le\zeta\le\sqrt m                         \tag{BRC29}
\]
（\(\zeta_0>0\) 固定，充分细格）。将构造一只点规等变、保 Haar、逐 \(c\) 的左乘 \(K\)，满足
\[
 \begin{split}
  z(c)&=1,\quad D\asymp\zeta R^2/m=o(L),\qquad
              E_{p_T}(1-J)\asymp\zeta/m ,\\
  \zeta\to\infty&\quad\Longrightarrow\quad
                     \|\Pi K\Pi\|\longrightarrow0,\\
  \limsup_* \sup_{\substack{u\in\Pi\\\|u\|=1}}
            |\langle u,Ku\rangle|
     &\le (1+c_{\lambda,s,T}\zeta_0)^{-1/2}<1 .
 \end{split}                                                     \tag{BRC30}
\]
\(u\in\Pi\) 表 \(u\) 在窗的像内，空窗略去。因而在 \(s=4\) 的每个 \(C\)，取固定 \(\zeta>0\) 给 \(E(1-J)\asymp1/\log\beta\) 而 \(A_C+B_C<1\)。取 \(\zeta=\sqrt m\) 给 \(E(1-J)\asymp1/\sqrt{\log\beta}\) 而 \(A_C+B_C=0\)。这两种都保留 SKT1。后一只酉操作把原窗送出每个固定正热窗，输出作 Gauss 投影也没有改变。以下在普通圆单墙真边缘上推导。

### 8.1　下端选轴和位移

所改时层在 \(t=0\)。在 \(y,z\) 切片选一点 \(o\) 作原点，固定非负 \(C^2\) 函数 \(\phi\le1\) 支撑于 \([-1,1]^2\)，\(\int|\partial_y\phi|^2>0\)。例如取两坐标的 \((1-x^2)_+^3\) 之积。记 \(F_i=\phi(i/R)\)，用前差分 \(\partial_j\) 和二维正 Laplace \(\Delta_\perp\)。由差商和 Riemann 和，
\[
 \sum F_i^2\asymp R^2,\quad \sum_{j=y,z}\|\partial_jF\|_2^2=O(1),
  \quad c_R=\|\partial_y F\|_2^2\to\int|\partial_y\phi|^2>0,\quad
                       \|\Delta_\perp F\|_2^2=O(R^{-2}).          \tag{BRC31}
\]
有限支撑置于无绕坐标内。取从 \(o\) 先 \(y\) 后 \(z\) 到 \(i\) 的下端积 \(P_i\)。以 \(o\) 为起点取下端一张小方环，将其虚部单位化为 \(n\)。虚部为零的 Haar 零集取 \(K=I\) 并令下述标量读数为零。令
\[
           g_i=P_i^{-1}\exp(r F_i n)P_i,\qquad
              T_g q=(V,ga,\omega),\qquad Ku(q)=u(T_g q).          \tag{BRC32}
\]
支撑外 \(g_i=1\)。\(n\) 随 \(o\) 的点规共轭，故 \(g_i\) 随本点共轭；整个操作与点规对易。它不读任何上端场，逐 \(c\) 为 Haar 酉左乘。主角就是 \(rF_i\)，给出 BRC30 的 \(D\) 和 SKT7 的 \(\sigma=0\)，除上述零集。

对碰到支撑的 \(e=(i,j)\)，令 \(Q_e=P_iV_eP_j^{-1}\)。沿比较轴有
\[
 \frac{2r}{\pi}|F_i-F_j|
   \le |V_e g_j-g_i V_e|
   \le r|F_i-F_j|+2r|1-Q_e|.
\]
下界用球面距离至单位的反三角，再转弦距。上界用共同轴加上共轭轴的误差。路径长 \(O(R)\)，可用 \(O(R^2)\) 张面填充。由 DX6–7，
\[
  \|1-Q_e\|_{L^2(P)}\le CR^2/\sqrt\beta,\quad
  c\zeta/m\le \beta E,\quad
  E_{p_T}(\beta E)\le C(\zeta/m)(1+R^6/\beta).                  \tag{BRC33}
\]
中间下界在非零集上。用 ROT11 的同一只独立上端指标 \(J\) 即得 BRC30 第一行。下端平均取真实 \(p_T\)。

### 8.2　叠加不同时间长度的同朝向面

在 \(x=0\) 首墙，记 \(a_{t,i},V_{t,e}\) 为时键和切向键。令 \(P_{t,i}\) 是 \(P_i\) 后接同一位置从 \(0\) 到 \(t\) 的时键积，负时向取逆。只用正 \(y\) 边 \(e=(i,i+\widehat y)\)，定义
\[
 \begin{aligned}
 U_{t,e}&=V_{t,e}a_{t,i+\widehat y}V_{t+1,e}^{-1}a_{t,i}^{-1},
  \qquad G_{t,e}=\sqrt\beta\,\Im(P_{t,i} U_{t,e} P_{t,i}^{-1}),\\
 w_t&=\sum_{j=0}^{m-1}(1-|t|/2^j)_+,\qquad
 S(q)= n\cdot\sum_{t,i}w_t\,\partial_y F_i\,G_{t,e}.
 \end{aligned}                                                  \tag{BRC34}
\]
时间坐标以格步计，支撑 \(o(k)\) 且 \(w_0=m\)。这是点规不变的真实单墙读数。关键两式为
\[
 \boxed{\qquad
       E_{s,2T}|S|^2\le C m,\qquad
  \|S(T_gq)-S(q)-c_R\sqrt{\zeta m}\|_{L^2(P_{s,2T})}=o(1).
 \qquad}                                                       \tag{BRC35}
\]

**先证第一式。** 先用三维向量的模控内积，消去依赖 \(V\) 的单位轴 \(n\)。将确定系数 \(b_{t,e}=w_t\,\partial_yF_i\) 放在 \(\mathbb Z^4\) 的 \(y,t\) 二形式上，限于 \(x=0\)。\(\|b\|_1\le C R^2\)，因为 \(\sum_t w_t=\sum_{j<m}2^j\) 且 \(\sum_i|\partial_y F_i|\le CR\)。设 \(\mathcal D\) 为四维正 Laplace，\(d_1\) 为一形式到二形式的前差外导数，
\[
     H_0=I-\mathcal D/16,\quad n_0=\lfloor\beta^{1/10}\rfloor,\quad
     L_0=16^{-1}\sum_{h=0}^{n_0-1}H_0^h,\quad
     \mathcal P=\operatorname{proj}_{\overline{\operatorname{im}d_1}} .
\]
由 NT44 对每两张同向面逐分量使用估计，再三色求和，
\[
  E|S|^2\le3\langle b,d_1d_1^*L_0 b\rangle+
                                C\beta^{-1/40}\|b\|_1^2
      \le3\langle b,\mathcal P b\rangle+o(1).                    \tag{BRC36}
\]
这里 \(R^4\beta^{-1/40}\le\beta^{-1/200}\)。所用面的直径 \(O(R)=o(n_0)\)，同一普通圆各轴远长于 \(n_0\)。正反朝向全部一起调换不改二次型。共同根处三色点积不受换根影响；若将 NT44 的坐标路换成 BRC34 的路，闭路长度 \(O(n_0)\)，每项的二阶矩差由 DX7、Hölder 至多 \(C n_0^2/\sqrt\beta\)，已在误差内。没有在给定 \(n\) 后调用 NT44。末步由 \(d_1d_1^*L_0=\mathcal P(I-H_0^{n_0})\preceq\mathcal P\)，参见 DX13。

取归一 Fourier 积分，记 \(a_j=e^{ip_j}-1,\ \lambda_\perp=|a_y|^2+|a_z|^2,\ b_0=|a_t|^2+\lambda_\perp\)。在唯一的 \(y,t\) 分量上 \(\mathcal P\) 的对角为 \((|a_y|^2+|a_t|^2)/(|a_x|^2+b_0)\)，由 \(d_1d_1^*/\mathcal D\) 即得。因 \(b\) 只在 \(x=0\)，其 Fourier 变换与 \(p_x\) 无关。积分
\(\int (|a_x|^2+b_0)^{-1}dp_x/(2\pi)=1/\sqrt{b_0(b_0+4)}\) 后可按 \(\sqrt{b_0}/2\) 控制原对角。零频集合可略去。因此
\[
 \langle b,\mathcal P b\rangle
 \le C\left\{\|\partial_y F\|_2^2\int |a_t|\,|\widehat w|^2
       +\|w\|_2^2\int\lambda_\perp^{3/2}|\widehat F|^2\right\}
 \le C' m .                                                     \tag{BRC37}
\]
最后一积分由 Cauchy 和 BRC31 至多 \(C/R\)。对 \(w\) 中宽 \(2^j\) 的单项 \(w^{(j)}\)，有 \(\|w^{(j)}\|_2\le C2^{j/2},\ \|\partial_t w^{(j)}\|_2\le C2^{-j/2}\)。故 \(\|w\|_2^2\le CR\)。第一积分的两尺度交项把 \(|a_t|\) 付给较宽一项再用 Cauchy，至多 \(C2^{-|j-l|/2}\)，求和得 \(O(m)\)。这说明为何可以在同一张墙叠加 \(m\) 个不同时间长度。

**再证位移。** \(t<0\) 的路和面均不变。\(t>0\) 时 \(P_{t,i}\) 左乘 \(e^{rF_i n}\)，在 \(n\) 方向的投影逐项完全不变。\(t=0\) 时令 \(U=P_i U_{0,e}P_i^{-1}\)，\(j=i+\widehat y\)，则变后环为
\[
          e^{rF_j\operatorname{Ad}_{Q_e}n}\,U\,e^{-rF_i n}.
\]
虚部沿 \(n\) 的改变量与 \(r(F_j-F_i)\) 的差至多 \(C r(|1-Q_e|+|1-U|+r)\)，按单位四元数指数的一阶余项即得。用 \(w_0=m\)、BRC33 及 \(\sum|\partial_yF|\le CR\)，总二范误差至多
\(C\sqrt{\zeta m}\,R(R^2/\sqrt\beta+r)=o(1)\)，主项为 \(\sqrt\beta\,r m c_R\)。这就证明 BRC35。全程没有对改动后的律调用单面尾界。

### 8.3　两种输出后果

令 \(u\) 为正热窗单位列，\(\mu=|u|^2dq\)。BRC1 证明中的逐点上端使 \(\mu\le C_{\lambda,s,T}P_{s,2T}^{\rm wall}\)。令 \(\mu'=(T_g)_*\mu\)。由 BRC35，两律下 \(S\) 的均值差为 \(c_R\sqrt{\zeta m}+o(1)\)，两端标准差均至多 \(C_{\lambda,s,T}\sqrt m\)，后者在目标端先减去确定主项。由 RMP27 证明开头的标量中心化 Cauchy，
\[
    |\langle u,Ku\rangle|\le\int\sqrt{d\mu\,d\mu'}
             \le(1+c'_{\lambda,s,T}\zeta)^{-1/2}.                \tag{BRC38}
\]
这一步用 \(T_g\) 保 Haar；后一个上界可减小常数以对所有充分细格成立。若 \(\zeta\to\infty\)，在阈值 \(\frac12 c_R\sqrt{\zeta m}\) 两侧分别用 Chebyshev。对任意两只窗内单位列 \(u,v\)，\((T_g)_*(|u|^2dq)\) 在低侧的质量和 \(|v|^2dq\) 在高侧的质量都至多 \(C/\zeta\)。在两侧对内积用 Cauchy 得
\[
             \|\Pi K\Pi\|\le C_{\lambda,s,T}/\sqrt\zeta .
\]
同一证明把两列换成普通圆单墙律，得 \(E_{p_T}h(c,g)=O(\zeta^{-1/2})\)，因为 \(a\mid c\) 为 Haar。这里只对整墙亲和度断言，上端单独的 \(h^W\) 未用。两头不同固定正热窗取包含二者的窗即可。

在 \(s=4\) 将 \(\xi_i+\xi_{\tau i}\) 先投到包含近首簇的固定正窗并归一。二范损失消失，中心不动的列也可这样取。BRC2 第一项保证 SKT1，故 BRC38 左侧极限就是 \(A_C+B_C\)。取 \(\zeta\to\infty\) 则整只近首压缩为零。另取严格正的普通首列 \(\varphi\)，由唯一性它点规和中心不变。任一精确保权的中心混合均固定 \(\varphi\)，而 \(P_{\rm G}K\varphi=K\varphi\) 范数为一。故当 \(\zeta\to\infty\) 时二者的二范距离趋于 \(\sqrt2\)。这给出了真实下端平均下的反例。RMP1 的充分速率未受影响，本例没有确定最佳速率。

## 9　同族下界与实际中墙的对数量级

对 BRC32 全族放宽至 \(0<\zeta\le\sqrt m\)。记 \(h_0\) 为 SKT20 保留 \((\omega,u)\) 的亲和度，\(u\) 是距离 \(Tk\) 的对墙，取不翻中心的一支。则有固定正常数 \(c,C\)，
\[
 \boxed{\qquad e^{-C\zeta}\ \le\
  E_{p_T} h_0(c;a,ga)
        \ \le\ E_{p_T}h(c,g)\ \le\ (1+c\zeta)^{-1/2}.\qquad}     \tag{BRC39}
\]
中项可按 Haar 的 \(a\) 平均。右边是在普通圆单墙律上用 BRC38。即使 \(\zeta\to0\)，BRC35 位移误差除以 \(\sqrt{\zeta m}\) 一致趋零，方差仍然是 \(O(m)\)。中心化 Cauchy 给同一个常数，所用局部估计不随固定正 \(s,T\) 改变。中间一步是丢弃 \(u\)。以下证左边。

### 9.1　两条横臂上的角函数

对每条横臂以 \(j\ge0\) 表向外横距，以 \(t\in\mathbb Z\) 表时间。用原墙附近无绕坐标。在顶点上取
\[
 p(j,t)=\tfrac12+\pi^{-1}\arctan((t-1/2)/j)\quad(j>0),
       \qquad p(0,t)=\mathbf1_{\{t\ge1\}} .
\]
设 \(\psi(u)=\max(0,\min(1,2-2u))\)，\(\rho_e\) 是边中点至 \((0,1/2)\) 的距离。在这张半平面上定义反对称边量
\[
        \eta_e=\psi(\rho_e/R)\{p(e_+)-p(e_-)\}.
\]
在 \(j=0\) 两臂取同一份时边。沿正时间方向此处只有 \(t=0\) 那条边为 1，其余为零。横向边无须在 \(j=0\) 消失。两臂拼回后
\[
          \sum_e|\eta_e|^2\le C m,\qquad
          \sum_{f\parallel (x,t)}|(d\eta)_f|^2\le C/R^2.          \tag{BRC40}
\]
确实 \(|\eta_e|\le C/(1+\rho_e)\)，对整数半径厚一的环带求和即给第一式。任一面都在闭的单臂内，原差分绕面严格为零。只需在半径 \(R/2-O(1)\) 至 \(R+O(1)\) 的环带内减去同一面心截断值。每条边的截断误差与原差分各为 \(O(1/R)\)，得第二式。这里没有把截断放到取差分之前。

沿每个切向点 \(i\) 令 \(b_{e,i}=F_i\eta_e\)，切向边上令 \(b=0\)。在四维格上
\[
              \sum_l b_l^2\le C R^2m,\qquad
              \sum_f|(db)_f|^2\le C m.                           \tag{BRC41}
\]
其中 \(x,t\) 面付 \(\sum F_i^2\sum|d\eta|^2\)，其余面合付 \(\sum|\partial F|^2\sum|\eta|^2\)。两臂均在对墙前终止。

### 9.2　原变量上的三角换元

取原配置 \(U\)。在点 \(v=(j,t,i)\) 用 \(P_v\) 表先走 \(P_i\)，再在 \(t=0\) 沿所属横臂走至 \(j\)，最后走至 \(t\) 的原键积。只在所需小盒内取路。横边按离开原墙定向，时边按离开 \(t=0\) 定向。对 \(l=(v,v')\) 定义
\[
       U_l(s')=P_v^{-1}\exp(s' r b_l n)P_v U_l,
                     \qquad -1/2\le s'\le 1/2 .                  \tag{BRC42}
\]
切向键全不动，反向键用逆。所有 \(P_v,n\) 都取自 \(s'=0\)。依次排 \(t=0\) 的各横边、各点向外的正负时边、其余横边，前两组内部按向外距离排序。每次左乘只读不动的键和排在当前键之前的原键。这给每个 \(s'\) 一个三角可逆保积 Haar 换元。原墙上只有 \(a\) 改为 \(\exp(s' r F_i n_i)a_i\)，\(n_i=P_i^{-1}nP_i\)，对墙和 \(\omega\) 不动。对固定原墙和对墙，隐藏键上的变换同样保积 Haar。两端的 \(a_+=g a_-\) 恰是 BRC32。换元不需要满足参数的群律。

令 \(\mathcal L(U)=-\beta\sum_f v_f(U)\)。对任一碰到改动的面，转到两端原路径的标架，记 \(\widetilde U_l=P_vU_lP_{v'}^{-1}\)。DX7 和 \(O(R)\) 长度路的局部填充给 \(E|1-\widetilde U_l|\le C R^2/\sqrt\beta\)。该标架中面实半迹为四个 \(\exp(s'r b_l n)\widetilde U_l\) 或其逆的乘积的实部。二次求导后，把每个 \(\widetilde U_l\) 换成单位，总代价至多
\[
         C r^2\Big(\sum_{l\subset f}b_l^2\Big)
                    \sum_{l\subset f}|1-\widetilde U_l|.
\]
这是逐项望远镜和，导数因子模为 \(r|b_l|\)，二阶因子模为 \(r^2 b_l^2\)。换后所有指数严格对易，二阶导绝对值至多 \(r^2|(db)_f|^2\)。故由 BRC41，
\[
  E\sup_{|s'|\le1/2}\left|\frac{d^2}{d{s'}^2}\mathcal L(U(s'))\right|
    \le C\beta r^2(m+R^4 m/\sqrt\beta)\le C'\zeta .               \tag{BRC43}
\]
只在原普通圆取期望。

将 SKT20 的两只边缘密度写回原配置积分，在隐藏键上分别用 BRC42 的负半步和正半步换元，保留 \((c,a,\omega,u)\) 作为中点坐标。对隐藏键用 Cauchy，下端为
\[
 E\exp\!\left[
    \tfrac12\mathcal L(U(-1/2))+\tfrac12\mathcal L(U(1/2))
                                  -\mathcal L(U)\right].
\]
此处 \(p_T(c)\) 消去，\(a\mapsto a_-\) 给定 \(c\) 保 Haar，全圆归一常数与中点相同。用 Jensen 和 BRC43 即证 BRC39。

**结论只对本族。** 对所有 \(0<\zeta\le\sqrt m\)，
\[
 E_{p_T}(1-h_0)\asymp E_{p_T}(1-h)
         \asymp\min(1,\zeta)
         \asymp\min\{1,(\log\beta)E_{p_T}(1-J)\}.                 \tag{BRC44}
\]
若 \(\zeta\to0\)，由 SKT29 及点规对易，\(\|(K-I)\Pi\|\le C_{\lambda,s,T}\sqrt\zeta\)。反过来，对含严格正首列的固定窗，若 \(\zeta\) 不趋零，沿子列用 BRC38，该列与其像的距离有固定正下端；而任一精确保权的中心混合固定该列。这给同一族上去掉输出窗的充要速率。一般单层 \(K\) 的充分速率是否也只需 \(o(1/\log\beta)\) 仍未决。

## 10　一般单层及隔开多层，截取推进到 \(\beta^{2/3}\)

仍只需 \(\beta\to\infty,\ \beta=O(L)\)。回到 SKT6 的任意收缩。单层无附加要求，多层在本节要求相邻被选层的循环格距至少 \(2R+8\)。这里重新记
\[
        R=\lceil\beta^{1/3}\rceil,\quad b=\beta E,\qquad
                     d=R+4 .
\]
两条结论是
\[
 \boxed{\quad b\le c_p\beta^{2/3}\ \Longrightarrow\
        \text{可并入 BRC2–3 的截取},\qquad
   d_T+E_{p_T}(1-z)\le C_p\frac{L}{\beta^{2/3}} E_{p_T}(1-J)
                                  +O_p(k^{-p}).\quad}             \tag{BRC45}
\]
\(d_T\) 用 SKT29 的逐层号奇偶 \(\sigma\)。时间带每头增加 \(R+O(1)=o(k)\) 格，沿用严格余隙。相应地，RMP29 的单矩阵充分门槛可降为 \(\kappa_w/\beta^{1/3}\to\infty\) 依概率。这里允许单层 \(K_c\) 同时读取整条原控制带，所需隔开条件只指改动的层。

### 10.1　统一的十次矩与截角

用 RMP2、6 的好下端 \(\mathcal G\)、矩形块 \(Q\) 和逐层角上端 \(u_i\)，令 \(A_i=\log(z_\ell g_i)\)，\(|A_i|=\theta_i\)，奇点任取可测对数。以下取 \(b\le\beta^{2/3}\)。重述所用的块量与改进式，
\[
 \begin{aligned}
 &m_2(Q)=\sum_{i\in Q}\theta_i^2,\quad u_Q^2=m_2(Q)/L+E_Q,\quad
      u_i=\max_Q u_Q(1-\operatorname{dist}(i,Q)/n_0)_+,\qquad
      u_Q^+=\max_{i\in Q}u_i,\\
 &D\le C_p L b,\qquad
       \sum_Q (u_Q^+)^2+\sum_{e=(i,j)}|u_i-u_j|^2\le C_p E,\\
 &\sum_{i\in Q}\theta_i^{2a}\le C_{p,a}m_2(Q)u_Q^{2a-2}
                                  \qquad(1\le a\le5),\\
 &\beta\sum_{e=(i,j)} N_{0,e}^2\le C_p(b+E^3D),
                \qquad N_{0,e}=|A_i-\operatorname{Ad}_{V_e}A_j|.
 \end{aligned}                                                    \tag{BRC46}
\]
\(n_0=\lceil C_p\sqrt L\rceil\)，\(E_Q\) 只计块内。前两行由 RMP2、6。第三行由 SKT14 对 \(\theta^a\) 归纳。中位数的 \(2a\) 次方至多 \((2m_2/|Q|)^a\)，边差一范的平方至多 \(C_a E_Q\sum_Q\theta^{2a-2}\)，因 \(|\theta_i-\theta_j|\le C\sqrt{D_e}\)。第四行在两头角度均不超过 1 时用主对数 Lipschitz，其余边逐条付常数，每个超角点只碰四条。由第三行 \(a=4\) 及 \(\sup_Q u_Q^2\le C_p E\)，超角点数至多 \(C_p E^3 D/\beta\)。这个改进在 \(L/\beta\) 无上界时也适用。

在每只单臂上用 §9.1 的 \(\eta\)，每层时间平移至自己的原点。对半平面边 \(l\) 写 \(s_l=1+\rho_l\)，投影 \({\rm pr}_h\) 是到半径 \(h\) 的三维闭球。给每个切向点 \(i\)，用以下共轴向量代替 BRC42 中的 \(r b_l n\)，
\[
 B_{l,i}=\eta_l{\rm pr}_{u_i(R/s_l)^{1/4}}A_i
       \quad\text{但在原墙的接缝时边上直接取 }A_i .              \tag{BRC47}
\]
沿反向取负。原墙其它时边仍为零。记 \(M_{f,i}=\max_{l\subset f}|B_{l,i}|\)，只对 \(x,t\) 面 \(f\) 用此符号。对半径 \(s\) 至 \(2s\) 的二倍环带，\(s=1,2,4,\ldots\) 至 \(O(R)\)，有 \(O(s^2)\) 只边、面。半径统一加一，常数内相邻半径视为同一尺度。记 \(a_i^+=\theta_i\mathbf1_{\theta_i>u_iR^{1/4}}\)。有
\[
 \begin{aligned}
 &|B_{l,i}|,\ M_{f,i}\ \le
      C s^{-1}(R/s)^{1/4} u_i + C\mathbf1_{s\le4}a_i^+,
          \qquad \beta\sum_i(a_i^+)^2\le C_p D/R^2,\\
 &\beta\sum_{i,f\parallel(x,t)} |(dB)_{f,i}|^2\le C_p D/R^2,\\
 &\beta\sum_{l,e=(i,j)}
        |B_{l,i}-\operatorname{Ad}_{V_e} B_{l,j}|^2
       \le C_p\{(1+\log R)(b+E^3D)+R^{1/2} b\}. 
 \end{aligned}                                                    \tag{BRC48}
\]
零块按零读。第一行的例外项按 BRC46 的十次矩付。第二行用 \(s^{-1}\) 量级的原差分及其绕面为零。若 \(s\asymp R\)，截断与投影的相邻变化分别至多 \(C/s,C\theta_i/s\)，故绕面至多 \(C\theta_i/s^2\)。在其余内圈，只有 \(\theta_i\ge c u_i(R/s)^{1/4}\) 时投影才可能有变化，变化仍至多 \(C\theta_i/s\)，包括 \(s=O(1)\) 的接缝例外。故每点各内圈的面平方和至多
\[
 C\theta_i^2\sum_{s\ \mathrm{二倍},\ s\ge c'R(u_i/\theta_i)^4}s^{-2}
       \le C R^{-2}\theta_i^{10}/u_i^8 .
\]
用 BRC46 即得。第三行在接缝上直接付 \(N_{0,e}\)，其余用球投影不扩张且半径差至多 \(C(R/s)^{1/4}|u_i-u_j|\)，再乘 \(|\eta_l|\le C/s\) 后逐圈求和。

### 10.2　两向长条的同一好事件

在每个 \(i\) 单独从该层下端出发，先走 \(t=0\) 的横键再走时键，记原路径积为 \(P_{v,i}\)，\(v=(j,t)\)。这里没有 §8 的公共根。在点 \((v,i)\) 的标架里，每条原时键等于单位。记原横键和切向键在这套标架里的值为 \(X_{v,i}\) 和 \(Y_{v,e}\)，如
\(Y_{v,e}=P_{v,i}V_{v,e}P_{v,j'}^{-1}\)，\(e=(i,j')\)。
给每个 \(v\) 取 \(s_v=1+|j|+|t|\)。令好段 \(\Omega\) 要求在每层每块及 \(0\le j\le R+2,\ |t|\le R+2\) 的每个位置同时有
\[
 \begin{aligned}
  \beta\sum_{i\in Q}|1-X_{v,i}|^2+
  \beta\sum_{e=(i,j'),\,i\in Q}|Y_{v,e}-V_e|^2&\le C_p L s_v,\\
  \beta\sum_{i\in Q} v_{f,i}&\le C_p L .
 \end{aligned}                                                    \tag{BRC49}
\]
第二行逐种查该位置各朝向的面损失，含遇到活动边的所有面。可增大一圈检查范围至槽内；块跨界按始点算。对于 \(X\)，\(|1-X|\) 正是从 \(t=0\) 沿时向搬运该横键的弦差，因为在 \(t=0\) 它的标架值为一。对于 \(Y\) 先沿时向再沿横向拆成两条长条误差，长度分别为 \(|t|,j\)。RMP3 对两轴分别成立，交换轴后余段分母仍由同一固定正形状的[普通热迹 (3)](../../2026-12-14/physical-mark107/README.md)控制。每次只选同一横截面上的 \(O_p(L)\) 条事前指定的不同键，取 \(t_{\rm mgf}=1/2\)，第二行直接用 DX6。并界给
\(P_{s,2T}(\Omega^c)=O_p(k^{-p})\)。一条臂上读数只用本臂，双臂各计一次。所有标架、事件都先在未变的原场上定义。

### 10.3　变换与对数二阶导

把 BRC42 改为
\[
 U_{l,i}(r)=P_{v,i}^{-1}\exp(r B_{l,i})P_{v,i}\,U_{l,i} ,
             \qquad l=(v,v'),                                   \tag{BRC50}
\]
横边向外、时边离开 \(t=0\)，其余键不动。每层各用自己的局部坐标。隔距保证各自的活动边和所读标架互不干扰，一张面只遇一层的活动边。BRC42 的三角次序再次证明保 Haar，给定首墙后也对内部键成立。这里还要验证能在 \(r=1\) 重新起算。沿标架路径望远镜，变后
\[
          P_{v,i}(r)=
          \exp\!\left(r\sum_{l\in\text{该路径}} B_{l,i}\right)P_{v,i}.
\]
因为同一 \(i\) 的向量共轴，新的 \(P_{v,i}(r)\) 与原 \(P_{v,i}\) 对 \(B_{l,i}\) 的逆共轭相同。给定 \(c,g\)，\(\mathcal G\) 与所有角度和截取不随 \(r\) 变。故换元满足参数加法，\(\Omega(r_0)\) 可直接在变后原键上查 BRC49。

在 \(r_0\) 重新起算，设 \(\Omega(r_0)\) 成立，\(|r-r_0|\le1\)。用此时原标架。对两个活动边的切向面 \(l\times e\)，由 RMP11–12，面实半迹二阶导绝对值至多
\[
 C\big\{
    |B_{l,i}-\operatorname{Ad}_{V_e} B_{l,j'}|^2
       + |B_{l,i}|^2(|Y_{v,e}-V_e|^2+v_f)
      \big\}.                                                     \tag{BRC51}
\]
确实实际相差量为 \(|\operatorname{Ad}_{Y_{v,e}^{-1}}B_{l,i}-B_{l,j'}|\)，将 \(Y\) 换回 \(V\) 只付 \(2|B_{l,i}||Y-V|\)。共同方向选为两条活动边的向外方向即可，速度之一为零也适用。

对 \(x,t\) 面只有两条横键在原标架里可能不为一。由同点共轴及实部循环性，将四个运动指数合到两条横键之间，实半迹为
\[
         \Re(e^{u B'} X e^{u C'} X'^{-1}),\qquad u=r-r_0,
       \quad B'+C'=(dB)_{f,i},\quad |B'|,|C'|\le4M_{f,i}.
\]
绕面从正横键出发。把第二个指数越过 \(X\)，再按 RMP11–12，有二阶导绝对值至多
\[
        C\big\{ |(dB)_{f,i}|^2+
                  M_{f,i}^2\big(|1-X|^2+v_f\big)\big\}.           \tag{BRC52}
\]
这里速度至多 \(4\pi\)，只改变 RMP12 的数值常数。减项的配对是 \(B'\) 与 \(-\operatorname{Ad}_X C'\)。两种面都只用 \(r_0\) 处的原面损失。

乘 \(\beta\) 后求和。BRC51–52 右侧第一项由 BRC48 控制。对剩余项，首圈的 \(a_i^+\) 例外按所有弦差与面损失的确定上界支付 \(C_p D/R^2\)。其余每个二倍环带由 BRC49 及 BRC48 第一行支付
\[
       C_p s^2 s^{-2}(R/s)^{1/2} Ls\sum_Q (u_Q^+)^2
             \le C_p L E\sqrt{Rs}.
\]
各圈相加至多 \(C_p L R E\)。一臂 \(d\) 步原核密度记作 \(b^{[d]}\)，边界墙取半权。故
\[
 \begin{aligned}
  |\partial_r^2\log b^{[d]}(r)|
   &\le C_p\{D/R^2+(1+\log R)(b+E^3D)+R^{1/2}b+L R E\}\\
   &\le C'_p Lb/\beta^{2/3}. 
 \end{aligned}                                                    \tag{BRC53}
\]
末步用 \(E\le\beta^{-1/3}\)，\(D\le C_p L b\)，\(\beta=O(L)\)。不需要给定 \(V\) 后的长条条件尾。

### 10.4　原词和双臂

取 \(c_p\) 小，使 BRC45 截取内 BRC53 末项至多 \(L/2\)。在一臂用 \(r_0=1\)，以 \(0,1,2\) 外推。按 RMP15 取积分内指示 \(\mathbf1_{\Omega(1)}\)，BRC50 换元恰给
\(V_{F_\pm}^{[d]}=L_\pm V_{\mathbf1_\Omega}^{[d]}\)。虽然改动横键，它们在段中全部以概率 Haar 积分，首墙仅有指定 \(a\) 改动，末墙全不动。因此 RMP15 的二阶上端、SKT35 的右窗删失和 BRC3 的并集分组证明逐项保留，原有分组只需补空步至 \(d\)。\(\Omega\) 与标架支持的时间增量有严格带宽余量，\(d\lceil k^{3/4}\rceil=o(k)\)。得 BRC45 第一项。RMP28–29 中 \(E\) 的新下端是 \(c_p\beta^{-1/3}\)，给出所述矩阵门槛。

在两臂以 \(r_0=0\) 起算，保留 \(\Omega(0)\)。按 RMP18 在 \([-1/2,1/2]\) 取中点，给定 \(c\) 后用独立 Haar 的 \(a\)，两臂首墙只变一次。由于 BRC53，亲和度亏量在 \(b\le\beta^{2/3}\) 时至多按 \(\min(1,C_p Lb/\beta^{2/3})\) 加中点坏事件计。坏事件不读 \(g\)，在原圆按 \(\mathcal G\) 与 BRC49 支付。余下按一计，照 RMP19 及 SKT10 得 BRC45 第二项。故 \(E_{p_T}(1-J)=o_*(\beta^{2/3}/L)\) 足以去掉输出窗并给 \(A_C+B_C=1\)，比 RMP1 多出 \(\beta^{1/3}\)。BRC44 显示到必要量级之间仍有距离。

### 10.5　按点隔开、变半径与矩阵

实际可对两两不相邻的任意多层作配对掩膜。**在每个切向点 \(i\) 分别**列出 \(\theta_{\ell,i}\ne0\) 的层号，只要求该点的这些层相隔 \(2R+8\) 以上。不同点可以用不同层表。空位的整层号已在 BRC47 之前作中心校正。这样三角换元与重起算仍逐点成立，因每个活动标架只读本点的横键及时键，所选角与幅度只读不动的 \(c\) 和给定 \(g\)。每张 \(x,t\) 面仍只遇一层。若某张切向面两边由不同层改动，则各自所属层在另一端的角为零，故直接用二阶导粗界 \(2(|B_{l,i}|^2+|B_{l,j'}|^2)\)，两项分别是各自层在 BRC48 第三行中的平方差。若只有一边改动，另一端同层的 \(B\) 为零或本来就在同一层公式中。BRC49 仍在全部事前指定的层上同时查。BRC45 第一项对这种掩膜成立，第二项对几乎所有配对均如此的收缩成立；一般情形在第二项右端另加未保留的配对质量。

更一般地取
\[
  R'=\left\lceil C_0\sqrt{1+G}\right\rceil,\qquad
              (1+G) E^2\le\delta .                               \tag{BRC54}
\]
在 \(\mathcal G\) 内 \(G\le C_p b\)，故
\((1+G)^{3/2}\le C_p(1+\beta\sqrt\delta)\)，可预选 \(C_0\) 再缩 \(\delta\)，使 \(R'\le R\)。按每个 \(R'\) 分组，用上述按点隔距 \(2R'+8\)，这部分同样可并入 BRC2–3。确实 BRC53 第一行与 BRC46–52 全部证明只需 \(E\le1\)，将 \(R\) 换成 \(R'\)。除以 \(L\) 后，第一项至多 \(C_p/C_0^2\)。其余由 \(\beta=O(L)\)、\(E R'\le(C_0+1)\sqrt\delta\) 及 \(G\le (R'/C_0)^2\) 至多 \(C_{p,C_0}(\sqrt\delta+\delta^{3/2})\)，其中用 \((1+\log R')/R'=O(1)\)。先后定常数即可。BRC49 可以在最大范围同时查，逐组取自己所需的限制，各组补空步。坏段费用只增 \(O_p(R k^{-p/2})\)。

在 §10 开头的层距下，BRC9 由此可替换为
\[
   \boxed{\qquad \alpha\to\infty,\qquad
                    \alpha/\beta^{1/3}+\nu\alpha^2\to\infty
                    \quad\text{依概率} .\qquad}                  \tag{BRC55}
\]
沿 BRC9 证明，在余部 \(h\ge\varepsilon\)、\(\alpha\) 大时有 \(E\le C_\varepsilon/\alpha\)。BRC45 迫使 \(\alpha\le C'_\varepsilon\beta^{1/3}\)，BRC54 迫使 \(1+G\ge c_\varepsilon\alpha^2\)。ROT13c 遂给 \((\beta/L)H_g\ge c'_\varepsilon\alpha^2\)，代回 BRC7–8 即得。一般密层上可只对满足按点隔距的配对用这条判据。未达隔距也没有证明必有非中心元。

## 11　密层反例可把独立上端亏量降到负幂

对 SKT6 允许的两两不相邻多层，BRC44 的单层必要速率还不够。用一般档，另记
\[
 R=\lfloor\beta^{1/400}\rfloor,\qquad N=\lfloor\sqrt R\rfloor,\qquad
       M=\log R,\qquad r=(N\sqrt{\beta M})^{-1}.
\]
有一只点规等变、保 Haar 的多层 \(K\)，在每个固定普通圆上
\[
 \boxed{\qquad E_{p_T}(1-J)=O(N^{-1})=O(\beta^{-1/800}),
       \qquad E_{p_T} h(c,g)\le1-c_* ,\quad c_*>0 .\qquad}        \tag{BRC56}
\]
本节的 \(c_*\) 对各个固定 \(s,T\) 相同。这个反例用真实下端平均，每个时键的旋转只读自己那层下端的切向键。它还给 \(s=4\) 至少一个 \(C\) 上 \(A_C+B_C<1\)。指数只为方便留误差，未优化。

### 11.1　同向面四阶矩

在直径 \(O(R)\) 的无绕盒上，\(G_f\) 仍为搬到共同根的 \(\sqrt\beta\Im U_f\)，此段先只取一种固定颜色。对任意同朝向的四张面，允许重复，记 \(\mathcal P\) 如 BRC36。则
\[
 \begin{aligned}
 E G_f G_p&=\mathcal P_{fp}+O(\beta^{-1/40}),\\
 E G_f G_p G_q G_h
   &=\mathcal P_{fp}\mathcal P_{qh}
       +\mathcal P_{fq}\mathcal P_{ph}
       +\mathcal P_{fh}\mathcal P_{pq}+O(\beta^{-1/40}). 
 \end{aligned}                                                   \tag{BRC57}
\]
第一行从 NT44 换到投影只多 \(O(n_0^{-2})\)，\(n_0=\lfloor\beta^{1/10}\rfloor\)，因为余核 \(\mathcal P H_0^{n_0}\) 的每项由 Fourier 乘子模积分控制，\(\int H_0^{n_0}=O(n_0^{-2})\) 由 \(1-x\le e^{-x}\) 和格 Laplace 符号下端即得。

第二行重做 NT44 的两步。共同根固定不换颜色。在 \(f\) 处得到的 DX11 向量二范逼近搬回共同根仍是二范逼近，把支撑内各面搬法改为同一套，费用至多 \(C n_0^2/\sqrt\beta\) 乘 \(1+\|d_1w\|_1\)，其中 \(w=d_1^*L_0\mathbf e_f,\ \|w\|_1\le C n_0\)。所以乘上 \(G_pG_qG_h\) 取期望，二范误差仍为 \(O(\beta^{-1/40})\)，因为三因子乘积的二范由 DX7 的六阶矩控制。对 \(\langle G,d_1w\rangle\) 按 NT44 的方向场在积 Haar 分部。散度及对作用量导数的换路误差同样乘有界二范的三因子。对任一试面 \(p\)，方向导数与 \((d_1 w)_p\) 的差有二范 \(O(n_0^2\|w\|_1/\sqrt\beta)\)：导数落在四边上时用换路及面与一之差的二范，落在搬路上时用 \(C n_0\|w\|_1/\sqrt\beta\) 乘该面向量模。乘其余两因子按四阶矩支付。乘积求导三项分别给上式三种配对，剩下的二阶矩用第一行。这一论证没有把随机换根当作固定色保持不变。

故对同向面三向量的任意确定线性组合 \(Z_b=\sum b_fG_f\)，\(\|b\|_1\le C R^2\) 时，
\[
  E|Z_b|^2=3\langle b,\mathcal P b\rangle+o(1),\qquad
  E|Z_b|^4\le C\langle b,\mathcal P b\rangle^2+o(1).              \tag{BRC58}
\]
四阶先逐色再用 \(|v|^4\le3\sum v_i^4\)。误差 \(R^8\beta^{-1/40}=o(1)\)。

### 11.2　下端共同的低频部分

用 §8 的 \(F_i,P_i\)，各下端各自构造 \(P_i\)。在 \(\ell=0,2,\ldots,2N-2\) 取下端的 \(y,z\) 面。用该层的 \(P_i\) 搬到该层原点后作向量和 \(\sum_i F_i G_{\ell,i}^{yz}\)，记为 \(Z_\ell^{\rm loc}\)。仅为估计，再沿时向原点键积 \(J_\ell\) 将它搬到第零层，记 \(Z_\ell=\operatorname{Ad}_{J_\ell} Z_\ell^{\rm loc}\)。有
\[
       E|Z_\ell|^4\le C M^2,\quad E|Z_\ell|^2\le CM,\qquad
                   E Z_0\cdot Z_\ell\ge c M .                    \tag{BRC59}
\]
确实 BRC57 的二阶项三色合并给
\[
    3\int |\widehat F(p_y,p_z)|^2\lambda_\perp
       \int \frac{\cos(\ell p_t)}
          {|a_x|^2+|a_t|^2+\lambda_\perp}\,dp_xdp_t\,dp_ydp_z ,
\]
全部用归一积分。令 \(b_*=|a_x|^2+\lambda_\perp\)，时向积分恰为
\(e^{-|\ell|u}/\sqrt{b_*(b_*+4)}\)，\(\cosh u=1+b_*/2\)，可直接展开几何级数。各项非负。上端的横向积分至多 \(C(1+\log_+(1/\lambda_\perp))\)。在 \(\lambda_\perp\ge R^{-2}\) 用 BRC31，在其余处用 \(|\widehat F|\le C R^2\) 积分，合计 \(O(M)\)。下端只取 \(c_0/R\le|p_\perp|\le2c_0/R\)，其中 \(c_0>0\) 足够小，非负支撑给 \(|\widehat F|\ge cR^2\)。再取 \(R^{-1}\le p_x\le1/(4N)\)，指数有固定正下端，分母至多 \(C p_x\)，给出 \(c M\)。四阶用 BRC58。

### 11.3　同步小转动与整墙检验

取 \(c\) 为这些下端切向键。层 \(\ell\) 上左乘
\[
          g_{\ell,i}=P_{\ell,i}^{-1}
              \exp(r F_i Z_\ell^{\rm loc})P_{\ell,i}.            \tag{BRC60}
\]
未用跨层的 \(J_\ell\)。各自点规等变，逐 \(c\) 保 Haar。按 BRC33 的上界，逐层把 \(r\) 乘 \(|Z_\ell|\)，对换路项用 BRC59 与 DX7 的四阶矩。故
\[
       E_{p_T} b\le C\beta N r^2 M (1+R^6/\beta)=O(1/N),\qquad
       E_{p_T}D\le C R^2/N=o(L).
\]
ROT11 给 BRC56 第一项。按 SKT10–11 仍有 SKT1。

在首墙取 \(w_t=\psi(|t|/R)\)，\(\psi\) 如 §9，令 \(Y=\sum_{t,i}w_t\partial_y F_i\,G_{t,e}^{yt}\)，路径与 BRC34 完全相同。令 \(S=Z_0\cdot Y\)。单只宽 \(R\) 的窗在 BRC37 中只付常数，因 \(\|w\|_2=O(\sqrt R),\ \|\partial w\|_2=O(1/\sqrt R)\)。故 BRC58 给 \(E|Y|^4\le C\)，\(E S^2\le CM\)。同时
\[
  S(T_g q)-S(q)=
       c_R\sqrt\beta\,r \sum_\ell Z_0\cdot Z_\ell +o_{L^2}(1).   \tag{BRC61}
\]
核查误差时可全用粗界 \(\|Z_\ell\|_p\le C_p R^2\)，每个固定 \(p\) 由 DX7 即得。先只换每张面的搬路，路积差至多 \(r\sum_\ell|Z_\ell|\)。变后每张放大面向量在固定阶范数中至多 \(C_p(1+\sqrt\beta r R^2)\le C'_p R^2\)。乘 \(\sum|w_t\partial_y F_i|=O(R^2)\) 及 \(Z_0\) 后，在二范中共付 \(O(Nr R^8)\)。再用原搬路看面本身的改变，只在所选层出现，且 \(w_\ell=1\)。BRC35 的一阶展开用向量版，将面及邻边误差、由原搬路换到 \(J_\ell P_{\ell,i}\) 的误差各按 \(C_pR^2/\sqrt\beta\) 付，指数余项至多 \(Cr^2|Z_\ell|^2\)。乘 \(Z_0\) 后总二范误差至多 \(C N R\sqrt\beta R^2(r R^4/\sqrt\beta+r^2 R^4)\)。两项均趋零。余下的主项沿 \(Z_\ell\) 方向，给 BRC61。

由 BRC59、61，均值差至少 \(c\sqrt M\)，两端标准差至多 \(C\sqrt M\)，因为主项二范由两只四阶矩和求和控制。按 BRC38 的中心化 Cauchy 得 BRC56。又由 SKT21，
\[
           \operatorname{Tr}(K X_4^{2T})/Z
              =E_{p_T} h_0\le E_{p_T}h\le1-c_* .
\]
这里热迹取未校正的原操作。先取固定 \(T\) 的原限，再令 \(T\to\infty\)。按 SKT §1 所引 LFD1–3，首簇外有固定缺口，靠固定正热迹控制余项，故首簇平均对角至多 \(1-c_*\)。还要核实中心号。每层支撑至多 \((2R+1)^2=o(k^2)\) 点，即使支撑内的主角都取 \(\pi\)，SKT7 中整层正号的费用也严格小于负号，故每份配对都有 \(\sigma=0\)。用 SKT10–11、28，若 \(\tau i\ne i\)，则 \(R_{i,\tau i}=0\)。所以每个 \(i\in C\) 都有 \(R_{ii}=A_C+B_C\)，对中心固定列也成立。BRC56 的 \(c_*\) 由 NT44、DX7 的局部界而来，对各个固定 \(T\) 共用。因此 \(r_0^{-1}\sum_C |C|(A_C+B_C)\le1-c_*\)，其中 \(r_0\) 为首簇重数，至少一组 \(A_C+B_C<1\)。同一偶号信息连同迹差也能在含首簇的窗口排除精确保权中心混合。以上均未给非中心元的实例。

## 12　复算范围

在项目根执行

```bash
python3 -IB math_tools/handoffs/2026-12-15/physical-brace263/check.py --lean
```

本次复算 15 组均通过。Python 用 NumPy、确定种子和有理区间。Lean 4.32.0 用 Std，警告视为错误，41 条定理逐项核公理表，仅见 propext、Classical.choice、Quot.sound。

| 范围 | 有限复核 |
|---|---|
| BRC1–9 | 540 份热窗和掩膜，含非 Haar 行边缘。3,096 次变长测试，4,608 份向量矩 |
| BRC11–20 | 498 面用 P11 解析式复算常数。320 面按四个方向重建 48 条带权路径。414 个小连通集。12 个周期盒、241,920 张面与 967,680 个导数位置 |
| BRC21–28 | 4,800 份切投影，10,130 份稀疏子集矩，500 份有限报告，768 次流 Jacobian 与 288 次倾斜估计 |
| BRC29–55 | 18 份单墙换元，1,800 个 Fourier 符号，204 份尺度交项。角函数含截角的 1,789,040 个绕面差，双向变换复合及实半迹二阶导 16,848 份 |
| BRC56–61 | 150 组四阶配对系数与 2,160 份时向积分。四阶配对测试用匹配四阶矩的有限乘积律，Wilson 的分部误差见 §11.1 |

有限表和随机四元数用于核对公式。没有抽样估计真实圆的稀有事件，Lean 只覆盖所列证明中的有限有理代数，解析界、换元、谱极限与概率量词仍是正文证明。
