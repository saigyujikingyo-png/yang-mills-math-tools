# 第 270 轮　任意细分都给出同一套横向热步

2026-12-28，式号 MQR。[短框](math_tools/handoffs/2026-12-15/physical-marquetry270/Frame.md) · [镜面](math_tools/handoffs/2026-12-15/physical-marquetry270/Mirror.md) · [有限核查](math_tools/handoffs/2026-12-15/physical-marquetry270/check.py) · [Lean](math_tools/handoffs/2026-12-15/physical-marquetry270/Audit.lean) · [范围](math_tools/handoffs/2026-12-15/physical-marquetry270/INPUT.md)

先取一份普通 Wilson 圆。要压到参考横首分量的单行律时，整段一起验和逐段分别验之间有接缝损失。**把段任意细分，只要最大段长趋零，就有同一套紧热步。** 它的全部正时迹给普通时间下只查局部开段的限制热迹。这一局部限制可以和整段的限制不同。本轮将两者差额分成可逐个检查的等长镜像接缝，并另查一条活动列需要同时满足的短框条件。

## 1　采用的原提取

沿 [ALV1–3](math_tools/handoffs/2026-12-15/physical-alcove269/README.md) 同一四维各向同性基本表示 \(SU(2)\) Wilson 格。键上概率 Haar，面权 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)，真时间键全积，普通 Gauss 全迹，全部中心号、动量与重数保留。沿指定相、同一原史和共同体积扣除。普通全尾 S1 有界支在标准空间 \(4,8,32\) 有 \(X=1/\sum p_i^2=O(1),\ X\sum p_i(Xp_i-1)^2=O(1)\)，\(p_i\) 为单位热长的概率表。使用 [GLR](math_tools/handoffs/2026-12-15/physical-gallery266/README.md) 时另有正峰 DAP10 和横首列 BU28。固定任意横首列 \(i\)，不用预设它会漏出。量长单位 \(2^j u_0\)，固定 \((t,x,y,z)=(4,T,8,32)\)。每批有限布局及整格对齐先定，在各晚外盒先取充分细格，再升物理层，取共同保尾星限。分割、缩宽、热表截断的后置极限不能提到原格之前。

沿 \(x\) 归首为 \(B_b=e^{-bH}\) 作用在正热空间 \(\mathcal H_4\)，\(Z_T^x=\operatorname{Tr}B_T\)。沿 \(t\) 归首为 \(T_s=e^{-sH_T}\)，\(K_T=\operatorname{Tr}T_4\)。\(F_4,F_T\) 同取恒等或同取首部 \(R_4,R_T\)。两份归首分母各用各的。横弧 \(I\) 中仅读严格内置的原空间行，即固定 \(t\) 的 \(x,y,z\) 键，端部有正余量。\(E_I\) 为普通时间热空间中，全部这些单行读数的乘子压缩取横首参考 \(q_i\) 的共同本征投影。它是支集投影，与 \(F_T\) 对易。\(D_b\) 为长 \(b\) 的开段上，所有有限批不同时刻联合词、目标 \(Q_{i,b}=q_i^{\otimes n}\) 的最大支配核，见 ALV2。\(D_b\) 自伴、核非负，保持各横理想 \(H_j\)，与 \(R_4\) 和物理平移对易。由 ALV9，对 \(b,c>0\)
\[
          0\le D_{b+c}\le D_bD_c\le B_{b+c}.                         \tag{MQR1}
\]
所有核序均在正热空间的函数表示中按核逐点比较，不指二次型序。

## 2　细分上确界是一套真正的半群

记 \(\pi\) 为长 \(b\) 的任意有限分割，按顺序置 \(D_\pi=\prod_{J\in\pi}D_{|J|}\)。在精化偏序下
\[
               G_b=\sup_\pi D_\pi,\qquad
            D_b\le G_b\le B_b,\quad G_{b+c}=G_bG_c .                \tag{MQR2}
\]
先按 MQR1 单增。正时 \(B_b\) 是二范核。用 \(\sup_\pi\|D_\pi\|_{\rm HS}^2\) 的逼近列并取逐次共同加细，二范收敛，因为 \(0\le A\le C\) 时
\(\|C-A\|_{\rm HS}^2\le\|C\|_{\rm HS}^2-\|A\|_{\rm HS}^2\)。其余分割再与该列共细化，即得整个网的二范极限与核序上确界。反序分割给自伴，在 \(b\) 处切开的分割对 \(b+c\) 是共尾的，故得乘法。于是 \(G_b=G_{b/2}^2\) 二次型非负且为迹类。它保留全部上述对易与理想。还有
\[
  G_b=\exp(-b H^{\rm loc})\ \text{在一只闭理想 }\mathcal L\text{ 上},
  \qquad G_b=0\ \text{于其正交补},\qquad
  0\le\mathfrak h(v)\le\mathfrak h^{\rm loc}(v)
       \quad(v\in\operatorname{Dom}(\mathfrak h^{\rm loc}),\ v\ge0).
                                                                    \tag{MQR3}
\]
确实 \(G_b\) 自伴收缩。它们的核空间相同，由 \(G_{nb}=G_b^n\) 与任意正时的比较得出。\(G_1\) 正特征值上的任一有限维本征空间被全套保持，\(G_b\) 依 \(b\) 在二次型序单减，因乘以对易的非负收缩。有理时长用唯一正根，实数时长用单调性，就给出所列指数表。在 \(\mathcal L=(\ker G_1)^\perp\) 上零时强极限为恒等，全空间上为投影 \(J\)。由核序 \(0\le Jv\le v\) 对 \(v\ge0\)，故它是支集投影。最后一式用非负 \(v\) 比较 \(\langle v,(I-G_b)v\rangle/b\) 与 \(B_b\) 版本再送零。谱根从正时紧性读，包含可能的空表。后面会去掉对型值比较的符号限制。

对于任一实向量或复向量 \(v\in\mathcal L\)，取绝对值并用核序，
\[
 \begin{split}
 \langle v,(I-B_b)v\rangle
 &\le\langle v,(I-G_b)v\rangle
           +\langle |v|,(B_b-G_b)|v|\rangle\\
 &\le 2\langle v,(I-G_b)v\rangle .
 \end{split}                                                       \tag{MQR4}
\]
故型域包含关系及 \(\mathfrak h(v)\le2\mathfrak h^{\rm loc}(v)\) 无符号限制。系数一对有号向量未必可用。例如 \(B_b=\exp(b(P-I))\)，\(P\) 交换两点，\(D_b=e^{-b}I\)，满足 MQR1 且 \(G=D\)。反号向量给比二。这只检验核序所给常数。

## 3　与普通时间局部条件的精确等式

先留一道外隙，\(I=(0,b),\ T=b+g,\ g>0\)。在相同的普通时间热空间内，以型范数 \(\|v\|_{\rm form}^2=\|v\|^2+\mathfrak h_T(v)\) 记
\[
 \begin{split}
  \mathcal D_\pi(F)&=\operatorname{Dom}H_T^{1/2}
       \cap\operatorname{ran}\left(F_T\prod_{J\in\pi}E_J\right),\\
  \mathcal D_{I}^{\rm loc}(F)
    &=\overline{\bigcup_{\pi}\mathcal D_\pi(F)}^{\rm form} .
 \end{split}                                                       \tag{MQR5}
\]
同一分割的每只 \(E_J\) 查全部内置词。分割精化使型域增大，所取并是线性空间。写 \(H_T[\mathcal D]\) 为将原型限制到所给型闭域并在其二范闭包上取算子。空域的热迹为零。令 \(k(\mathcal D)=\operatorname{Tr}\exp(-4H_T[\mathcal D])\)。有
\[
  \boxed{
  \begin{aligned}
    \frac{\operatorname{Tr}(F_4D_\pi B_g)}{Z_T^x}
       &=\frac{k(\mathcal D_\pi(F))}{K_T},\\
    \frac{\operatorname{Tr}(F_4G_b B_g)}{Z_T^x}
       &=\frac{k(\mathcal D_{I}^{\rm loc}(F))}{K_T}.
  \end{aligned}}                                                   \tag{MQR6}
\]
有限式按 [JMS8–9](math_tools/handoffs/2026-12-15/physical-alcove269/Seam.md) 的分段菜单做。每一段先各内缩 \(\eta\)，两端加 \(B_\eta\) 空程。上端在全部普通时间网点放各段自身的经验帐篷再相乘。每只帐篷在本段独立参考下有趋一均值。有限段的按序核积在正隙下给出下限，故其横迹不大于分段限制迹。下端各段取最大核的达到词，普通时间在实得行前后同时加上全部段投影，按并界付各段失败。所有插入共用普通圆，在固定有限菜单下先过星限。各段乘子是对易支集投影。余隙缩零，横向用 ALV10，普通时间按型域单减到本分割。单减时，任意有界根批由原热紧性取强聚点，弱型闭性保留所有旧约束，最小最大值给逐根收敛。由原热尾控迹。这里没有要求零隙处整个联合词分解。

精化网的型域上升时，对极限域内每个有限维试空间取一组基，逐个按型范数逼近，再取共同精化，最小最大值得逐根上界。反向由包含。仍用原热尾过迹，配 MQR2 得第二式。

### 切口的平移

记普通时间热空间上沿 \(x\) 的平移为 \(U_\eta\)。对任一 \(v\) 在型域，\(U_\eta v\to v\) 按型范数成立。确实平移与 \(H_T^{1/2}\) 对易，两次用 [RFL36](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 强连续。每个实 \(w\) 满足
\[
        \|w_+\|_{\rm form}\le\|w\|_{\rm form},\qquad
        \|v-v\wedge U_\eta v\|_{\rm form}
                   \le\|v-U_\eta v\|_{\rm form}\longrightarrow0.     \tag{MQR7}
\]
第一式在 \(I-T_s\) 的二次型上由 \(w_+,w_-\) 不交以及 \(T_s\) 保正得到，再除以 \(s\) 送零。第二式取差的正部。\(F_T\) 的像是闭向量格，亦与平移对易。\(U_\eta\) 把 \(E_J\) 送到 \(E_{J+\eta}\)，因为单行目标在同一横首列下随区间平移。过原极限时一律以实际整步选取，测试词严格内置。

取一份分割 \(\pi\)，最短段长 \(l\)。令 \(0<\eta<l/3\)，对非负 \(v\in\mathcal D_\pi(F)\) 置 \(v_\eta=v\wedge U_\eta v\)。其支集既满足原各段约束，也满足全部右移段约束。凡长 \(<\eta\) 的子段，若不在某一原段内，必跨一条内切口，整个子段就落在前一段右移后的内部。因此
\[
 v_\eta\in \mathcal D_{\pi'}(F)
 \quad\text{只要 }\ \max_{J\in\pi'}|J|<\eta .                       \tag{MQR8}
\]
端点恰好相接不影响严格内置读数。平移后跨越了外端的部分不需任何额外条件。对实向量按正负部分做再相减，对复向量实虚分开。于是 MQR5 亦为下列空间的型闭包
\[
 \bigcup_{\eta>0}
 \left\{v\in\operatorname{Dom}H_T^{1/2}\cap\operatorname{ran}F_T:
    E_Jv=v\ \ \text{对每个 }J\subset I,\ |J|<\eta \right\}.         \tag{MQR9}
\]
这里统一的正局部尺度可以依近似向量改变。仅逐点给一族缩到零的检验，不等于此处量词。

### 不嵌套也可取极限

以 MQR7–8 逼近任一有限组试向量，再作最小最大值比较，给
\[
 \boxed{\begin{split}
  \lim_{|\pi|\to0} k(\mathcal D_\pi(F))&=k(\mathcal D_I^{\rm loc}(F)),\\
  \lim_{|\pi|\to0}\|D_\pi-G_b\|_{\rm HS}&=0,\qquad
       |\pi|=\max_{J\in\pi}|J|.
 \end{split}}                                                        \tag{MQR10}
\]
第二式只用第一式在 \(F=I_{\mathcal H}\) 的情形。差核 \(C_\pi=G_b-D_\pi\) 夹在零与 \(B_b\) 之间，由 MQR6 得 \(\operatorname{Tr}(C_\pi B_g)\to0\)。两只核均只在各理想内部取值。按 [JRT §1](math_tools/handoffs/2026-12-15/physical-alcove269/Rate.md)，\(B_g\) 在这些块内几乎处处正。用有限质量 \(B_b^2\) 为底，在 \(B_b>0\) 上写 \(h=C_\pi/B_b\in[0,1]\)、\(w=B_g/B_b>0\)。于是
\[
           \int h^2 B_b^2\le\int_{\{w\le v\}}B_b^2+
                            \operatorname{Tr}(C_\pi B_g)/v
                    \qquad(v>0).
\]
先送网密再送 \(v\downarrow0\)。这一步不要求任何裸格上的统一正下界。还可把 MQR10 的二范换成迹范。把分割按靠近中点的切点分成两段，若两段长度随网格而变，则需先核对下节的变长度收敛，不能直接代用定长结论。

## 4　变横长、无外隙及最短局部谱价

令 \(b_n\to b>0,\ |\pi_n|\to0\)，分割总长 \(b_n\)。则
\[
         \|D_{\pi_n}-G_b\|_{\rm HS}
              +\|D_{\pi_n}-G_b\|_{\rm tr}\longrightarrow0.        \tag{MQR11}
\]
取定 \(\eta>0\)，把各分割两侧各补 \((b+2\eta-b_n)/2\) 的空程，细切成最大段长也趋零的 \(D\) 段。由定长 MQR10 与 MQR1–2，若 \(D_{\pi_n}\) 取二范弱聚点 \(C\)，有
\[
            G_{b+2\eta}\le B_\eta C B_\eta,\qquad 0\le C\le G_b .
\]
这里 \(G_s\) 在 \(s>0\) 迹范连续，右边的上界来自 \(D_{\pi_n}\le G_{b_n}\)。送 \(\eta\downarrow0\) 得 \(C=G_b\)。二范由同一上界及弱收敛得到强收敛。现在可在最接近中点的切口断开，各自二范趋 \(G_{b/2}\)，乘积按迹范收敛。全程的变横长都是在各固定布局各自的星限之后，不作非标准格步的同步替换。

**消掉最后一道外隙。** 固定 \(T>0\)，沿完整空间圆分割。任何一份有限分割至少有两段时，MQR6 的第一式仍成立，把 \(g\) 置零，把 \(I\) 换成全周，把各段的 \(E\) 定义在相应真开段内。先各自缩进正宽，再用 ALV10 的二范收敛。因为至少两个因子，乘积按迹范收敛。普通时间型域单减到原分割。MQR7–9 在圆上原样成立。故
\[
       \boxed{\displaystyle
       \frac{\operatorname{Tr}(F_4 G_T)}{Z_T^x}
            =\frac{\operatorname{Tr}\exp(-4H_T[\mathcal D_{\rm circ}^{\rm loc}(F)])}
                   {K_T}.}                                      \tag{MQR12}
\]
\(\mathcal D_{\rm circ}^{\rm loc}\) 是 MQR9 在完整圆的型闭包，短段可跨原点。MQR12 没有把只读小段的条件当成读任意真开段，更没有合读满圈。单段直接去隙需另付可能的对角迹损失，此处用多段乘积极限绕过。

对各横理想记
\[
       \gamma_j=\inf\operatorname{spec}
          (H^{\rm loc}|_{\mathcal L\cap H_j}),\qquad
       \gamma_R=\min_{j:\,R_4\xi_j\ne0}\gamma_j ,
\]
空域取正无穷。首部约化 \(G_t\)。若 \(j\) 活动，则该理想中每条非零非负向量的首部像都非零，因为
\(\langle \xi_j,R_4v\rangle=w_j\langle\xi_j,v\rangle,\ w_j>0\)。
所以活动理想上的局部最高热根也出现在首部，取非负最高向量即可。反向用不活动理想全杀。有限下端由热紧性取得。在 [ALV11](math_tools/handoffs/2026-12-15/physical-alcove269/README.md) 的记号下，
\[
 \boxed{\displaystyle
 a_j\le\gamma_j
    =\lim_{h\downarrow0}-h^{-1}\log\|D_h|_{H_j}\|
    \le\lambda_j,\qquad
 \gamma_R=\lim_{T\to\infty}
    \frac{-1}{T}\log
    \frac{ k(\mathcal D_{\rm circ}^{\rm loc}(R))}{K_T}.}          \tag{MQR13}
\]
第一处等式取 \(n=\lfloor1/h\rfloor\)，用 MQR11 于 \(D_h^n\) 以及自伴给出的范数幂等式。其余由 \(D_b\le G_b\le B_b\) 与 MQR12，\(\log Z_T^x=O(1)\)。若相应热步为零，按扩展实数读。由 ALV12，漏列时有同一活动 \(j\) 满足
\[
          d_R\le a_j\le\gamma_j\le\lambda_j\le\Gamma,
          \qquad
          \mathfrak h^{\rm loc}(f)\le\lambda_j .                   \tag{MQR14}
\]
第二式用最优公共 \(f\)。因 \(G_b f\ge D_b f\ge e^{-b\lambda_j}f\)，先送 \(b\downarrow0\) 得 \(f\in\mathcal L\)，再取型值。反过来，只有局部限制型的低根还不够决定 \(\lambda_j\)。

### 可只检查等长镜像

精确定义 \(\Delta_s=D_s^2-D_{2s}\ge0\) 按核序。令 \(h_n=b/2^n\)。由 MQR11 及望远镜，
\[
 \boxed{\displaystyle
   G_b-D_b=\sum_{n\ge0}
       \sum_{k=0}^{2^n-1}
       (D_{h_{n+1}}^2)^k\Delta_{h_{n+1}}D_{h_n}^{\,2^n-1-k}.
 }                                                                \tag{MQR15}
\]
按层求和在二范下收敛，每项核非负。\(D_b\) 事先只知二范，故未声称此式从第零层即迹范收敛。对所有反向结论可保留任一正宽回程。若 \(G_b\ne D_b\)，某个 \(s=b/2^n,\ n\ge1\) 满足 \(\Delta_s\ne0\)。如仅查活动分量，在这些理想上亦逐个成立。若一切等长切口均无差，则 \(D_b=G_b\) 对所有 \(b\) 成立，从而任意有限细分均相等。由 [JMS3、10](math_tools/handoffs/2026-12-15/physical-alcove269/Seam.md)，每只非零等长差额都能作为普通时间两种限制热迹的严格差检出。

还有定量版本。取 \(F=I\) 或 \(R\)，\(g>0\)，由 MQR1、逐项核序、循环及 \(F_4\) 对易，
\[
 0\le \operatorname{Tr}\big(F_4(G_b-D_b)B_g\big)
 \le\sum_{n\ge0} 2^n\operatorname{Tr}
   \big(F_4 \Delta_{h_{n+1}}B_{b+g-h_n}\big) .                     \tag{MQR16}
\]
右边只用**同一周长** \(T=b+g\)。除以 \(Z_T^x\) 后每项按 JMS3 正好是两种限制热迹之差除 \(K_T\)。若希望小宽端尾可和，足够在这些等长切口上有 \(O(s^{1+\epsilon})\) 的迹差。较粗的有限多级仍须实查。不能以趋零一项直接丢掉无穷和。

## 5　单个正宽横段已经足够约束整只理想

**短段强极限。** MQR3 的支集投影满足
\[
                \operatorname*{s-lim}_{h\downarrow0}D_h=J,\qquad
                D_b=J D_b J\quad(b>0).                           \tag{MQR17}
\]
取任意弱算子聚点 \(W\)。由 \(0\le D_h\le G_h\)，有 \(0\le W\le J\)。固定长 \(b\) 的任一有限分割 \(\pi\)，若 \(h\) 短于它的第一段，则由 ALV9 有 \(D_\pi\le D_h B_{b-h}\)。先沿所取聚点送 \(h\) 到零，再加细 \(\pi\)，得 \(G_b\le W B_b\)。后送 \(b\downarrow0\) 得 \(J\le W\)。对 \(v\ge0\)，\(\|D_hv\|\le\|G_hv\|\to\|Jv\|\)，故弱收敛升为强收敛，所有向量按线性延拓。\(J\) 是支集投影，第二式直接由 \(0\le D_b\le G_b\) 得出。

固定 \(H_j\)，令 \(a=a_j,\ \xi=\xi_j\)。以下三种说法等价
\[
 \boxed{\begin{split}
 &\exists b>0:\ c_j(b)>0,\\
 &\gamma_j<\infty,\\
 &\lim_{b\downarrow0}c_j(b)=\|J\xi\|^2>0 .
 \end{split}}                                                      \tag{MQR18}
\]
第一处 \(c_j\) 是 ALV7，对所有不同时间联合词共用正下端。各等价由 \(D_b\le G_b\)、MQR17、首列在本理想内严格正而来。这里允许整段的 \(\lambda_j=+\infty\)。

### 换成显式小框界

只设 \(c_0=c_j(b_0)>0\)，以下在同一理想上归到它的首根。取
\[
 S_t=e^{at}B_t,\quad L_b=S_{b/2}e^{ab}D_b S_{b/2},\quad
 N=\lfloor b_0/(2b)\rfloor,\quad v=N^{-1}\sum_{r=0}^{N-1}L_b^r\xi,\quad
 u=S_{b/2}v .                                                     \tag{MQR19}
\]
\(0<b\le b_0/4\)。按 ALV9，\(0\le L_b\le S_{2b}\) 且
\(\langle\xi,L_b^r\xi\rangle\ge c_0\) 对 \(0\le r\le N\) 成立。确实在宽 \(b_0\) 内留 \(r\) 条长 \(2b\) 的段，每条仅查中央长 \(b\)，其余空程遇到首列的值为一。故 \(0\le v,u,\ \|v\|,\|u\|\le1,\ \langle\xi,u\rangle\ge c_0\)。两者均在普通时间平移下不动。由望远镜及核序
\[
 \begin{split}
 \langle v,(I-S_{2b})v\rangle
   &\le\langle v,(I-L_b)v\rangle
    =N^{-1}\langle v,\xi-L_b^N\xi\rangle\le 1/N,\\
 \mathfrak h(u)&\le a+1/(bN),\\
 e^{ab}\langle\xi,D_bu\rangle
     &=\langle\xi,L_bv\rangle\ge\langle\xi,u\rangle-(1-c_0)/N.
 \end{split}                                                       \tag{MQR20}
\]
第二行逐根用 \(s e^{-s}\le1-e^{-2s}\)，\(s=b(E-a)\)。无需 \(D_b\) 为二次型非负。

加 [MJF5–16](math_tools/handoffs/2026-12-15/physical-marquetry270/Frame.md) 的真实两轴输入，长 \(h\) 的开时间窗 \(U\)，\(\delta=\max(b,h)\) 充分小。以 MJF13 对 \(u\) 做相同比较，MJF14 的双反射事件 \(W\) 只用
\(\langle\xi,V_Wu\rangle\ge Q_{i,b}(W)\langle\xi,D_bu\rangle\)。
则
\[
 \boxed{\displaystyle c_j^i(b;U)\ge 1-\frac1{c_0}
   \left[\frac{1-c_0}N+
     \frac{C_j e^{ab}\sqrt{1+a+1/(bN)}}{\sqrt{\log(1/\delta)}}\right].}
                                                                    \tag{MQR21}
\]
MJF13 对范数至多一的向量直接按齐次性成立。由 \(bN\ge b_0/4\)，括号中的型值上端不随小宽变化。上述 \(N\) 在每个 \(b\) 固定后取，不进入原格的网密。按 MJF4，在 \(m=o(\sqrt{\log(1/\delta)})\) 个小时间窗上同时读任意有限行，最优相对下端仍趋一。

于是 [MJF17–18](math_tools/handoffs/2026-12-15/physical-marquetry270/Frame.md) 只需 MQR18。具体地，对任意固定有限组不同 \((x,t)\) 的 \(yz\) 交面，只读各自切向键，任意联合试词在本理想上的开核等于参考各面独立均值乘原热步。若各面均在同一 \(x\) 墙上，压缩就是该标量乘本理想上的恒等。允许试词逐原格选择。因此**出现一张交面联合表与参考有非消失差异，即强迫本理想上的全部正宽 \(D_b,G_b\) 都为零**。可用任意两根热向量间的非标量矩阵元反驳，无须测完整理想首列概率。

这个结论还没有把 \(J\) 认成整只理想投影。若 \(0<\|J\xi\|<1\)，MQR18 和 MQR21 一同要求总损失在有限批缩短时间窗上消失，却在整条时间圆留下 \(1-\|J\xi\|^2>0\)。所有读数都先固定后取星限。不能交换“每一固定批”的量词与覆盖全圆所需的窗口数。

## 6　可反驳的结论与边界

在活动理想上，除了按 MQR14 核对能量窗，现在可以先看 MQR18。如果任意一个正宽仍有正支配，则每个固定的交面检验都必须通过。若只看横首目标能否整段拼接，MQR15 把问题缩到两段等长的一次切口。[MJR5–10](math_tools/handoffs/2026-12-15/physical-marquetry270/Mirror.md) 再给一条必要检验。对于用 Hadamard 表隐藏信号的两半，若对径平方有固定正下端，反射后的同指标碰撞概率就须达到 \(d^{-1/2}\) 量级。在一个时刻先筛两半，则须过 MJR13 的所有张幂矩及 MJR15 的正块补全。支撑中的每一张表本身不必正半定。

本轮没有得到横首漏列必空，未证明单时刻的筛选自动给整条时间圆的限制迹。一个固定小区间的正支配也没有给整段指数的有限上端。MQR13 读的是局部热成本，ALV12 仍须用整段成本。

本轮沿真普通时间、横向和辅助方格作同格比较。辅助方格只用来估对径 Fourier 权，不能给固定 \(Y\)、纵长趋无穷时的正能量下端。核序和热迹方法本身不区分阿贝尔、三色 Maxwell 与共形模型，也未排除有限盒临界。这里没有向这些情形或向原四维作任何正隙、低温费用上端或刚度下降的外推。
