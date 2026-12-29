# 第 196 轮　两座真桥的局部交换、单臂热窗和补缝条件谱

2026-12-20，诺特。式号 NFD。接 [ESP3–5、48、59–71](../physical-spine195/README.md)、[NCX8、24–33、39–59](../physical-central195/README.md)、[NS3–12、34–40](../physical-slit194/README.md) 及 [TB5–15](../physical-tube194/README.md)。

**结果。** 给几乎完整的两张时间墙，左右各缺一处，缺处仍可给 NCX 的公开图。给完整墙再抽第二份真桥。每份中截面各自留下一份有限标签，只把余下坐标对调。两份真桥的交换损失有一个单臂上端。它只在横向物理热窗的 \(X+O(E)\) 个非负方向上逐个测一只介于零和二之间的数，合计记为 \(J\)。这里 \(E=\exp[O(1+h^{-3})]\)，取 \(E=o(W^2)\)。交换可以不与热核对易。

在 ESP 的内室可辨一次权无界支上，若有一套留标签的办法使 \(J=o(W^2)\)，则实际短端与补缝间，给其余墙和号后，两次条件期望合成的正收缩，前 \(N=\lfloor\exp(c_\delta U^2)\rfloor\) 根的平均必须趋一，\(U=\log W\)。没有高模尾费用，没有给出候选端表。这些方向能同时通过介于短端和缺缝之间的**所有整格切口**。每个区间上的条件联合表都要有相应的有符号秩，允许看公共条件后选最容易逼近的区间。反过来，若有任一这样的区间在正比例公共条件上能作便宜的逼近，则每套留标签方法在横向物理热窗上都要付 \(J\gtrsim W^2\)。定量式见 NFD35、39、43、47。

**不先查补缝谱的结果。** 第八节把一次权直接插在带外长弧，NFD20 分子中的 \(E\) 可整个去掉。再取两只分离同向臂，检验给本臂墙后的原积分。若各墙所用的有符号表或带辅助振幅的秩不超过 \(\exp(cU^2)\)，则要么在单臂的物理窗内漏掉至少 \(cW^2\) 的总量，要么两次插入后的范数达到 \(\exp(c'U^2)\)。逐点受真积分支配时只有第一种可能。这个结论不要求 \(J\) 小、补缝有谱亏损或 \(X\le\exp[O(U^2)]\)。进一步，NFD73–78 以整墙权只改外侧的列因子，得到**当前无界支上每张低秩表的单臂相对平方误差下端** \(cW^2\)，并给出只需加权奇异值尾和的排除判据。

普通轴热迹控制了换到这个物理热窗的误差。还未证明窗内的 \(J=o(W^2)\)，也未证明补缝谱的所需亏损。NS36 的平坦有限群在新谱不等式中可逐号取等。第七节另给保留相对中心位和不可把换序当作对易的反查。

## 一　历史、几何与同一根上的门槛

沿[共用输入](../physical-stride168/INPUT.md)。四维基本表示 \(SU(2)\) 纯 Wilson，正边概率 Haar，反边取逆，正向基本面一次，\(\Re\) 为半迹。同一裸历史、指定相、共同四体积扣除和完整 Gauss 热迹，保留实际动量、通量、重数。\(u_n=2^nu_0\)，\(K_n\) 在空间 \(u_n(4,8,32)\) 用首根归零，工作方圆四边各 \(La_{\rm lat}=16u_n\)，每周记一。只在普通 S1 全尾的如下子列上用物理输入，
\[
 dP=Z_P^{-1}e^{\beta\sum_p\Re U_p}\prod_e dU_e,\qquad
 X=K_n(1)^2/K_n(2)\to\infty,\qquad
 X\{K_n(1)K_n(3)/K_n(2)^2-1\}=O(1),\qquad \beta=O(\log L).
 \tag{NFD1}
\]
外号 \(i=F_t(Z_0,Z_{1/8})\) 读两张完整片，\(P_i=P(\cdot\mid i)\)。照 ESP2 用同一双厚室 \(Y\)、空间中心 \(g_c\)、一次变号权 \(a_i=a_{g_ci}\)，先删先验低于 \(c/X\) 的号及搭档。固定 \(0<\delta\le1\)，
\[
 S_\delta=\{i:g_ci\ne i,\ {\rm TV}(P_i^Y,P_{g_ci}^Y)\ge\delta\},\quad
 \sum_i a_i^2\le C,\quad W=\sum_{S_\delta}a_i\to\infty,\quad
 U=\log W,\quad\pi_i=a_i{\bf1}_{S_\delta}/W,\quad\Sigma=\sum_i\pi_iP_i .
 \tag{NFD2}
\]
TV 取事件上确界。未标明时先按 \(\pi\) 选号，再按 \(P_i\) 取根。若中心只翻 \(x\)，可将该缝置室外，本分支不出现。

在 ESP3 的允许窗内取时间带 \([t_0,t_0+h]\)，绕满 \(x,y,z\)，两张完整时间墙记为 \(\mathcal D\)。用 \(D_b\) 记两墙在 \(|x|\le b\) 上的切向边，\(X_b\) 为同带内 \(x=\pm b\) 的成对截面，\(V=X_0\) 只计一张。截面包括时间键，去掉时间墙已计的 \(y,z\) 角边。在下式取固定 \(0<d<e<d_0\)，\(e-d\) 及到外端均留固定正距，
\[
 A=X_d,\quad D=D_d,\quad H U^{-1/3}\le h\le2H U^{-1/3},
 \quad g\asymp h,\quad
 \Omega=(i,D_e,D^o,G^E),\quad \mathcal D=(D_e,D^o,E_{\rm slit}).
 \tag{NFD3}
\]
\(D^o\) 在 \(|x|\ge e+g\)，\(E_{\rm slit}\) 为缺的两臂、上下两墙四份原边，端面角边归已给部分。\(G^E\) 可为空，也可取 [NCX7–8](../physical-central195/README.md) 在四处的公开图。下文简记 \(B=E_{\rm slit}\)，\((\Omega,B)\) 给足整墙及号。还允许直接取 \(\Omega=(i,D_e)\)，此时 \(B\) 指完整延续。几何独立于原场，可取许多不同的 \(e\)，以下先对一处写。

各有限物理前缀先给菜单、公倍数、精度、余量，再在充分晚的原外盒取充分细的相容格，先加细、扩原外盒，最后增物理层。用 \(W\le C\sqrt X\) 外包有限菜单，可取 \(L\ge X^4\)，平移、反射、拼接和分点用真整步，按需要取偶步。所有核正性仅用于真步。固定大 \(H\)，使本文有限个 \(E=\exp[C(1+h^{-3})]\) 均可取 \(E\le W^{1/2}\)。在有限物理前缀加细时不把 \(X\) 写成裸格函数。

令 \(k_D(v\mid a)\) 为四壁给足的原积分。母式是
\[
 V-A-X_e-B\quad\text{在给 }\Omega\text{ 后成链},\qquad
 Z=\imath(V:A\mid\Omega)=\log\frac{k_D(V\mid A)}{p(V\mid\Omega)},\qquad
 \Pr\{Z<t_0'\}\le\epsilon_0 ,
 \quad t_0'=c_\delta U^2,\quad \epsilon_0=C_\delta U^{-1/3}.
 \tag{NFD4}
\]
这里及以下实得信息密度用自然对数。第一条由原面分隔，外端的两张须合读，\(i\) 只看时间带外。给完整墙后，带内也不依赖 \(i\)。第三条的推导先在半径 \(e\) 用 ESP4 的按号预测，取 \(b=1\) 和 \(q_{i,D_e}=P_i(V\mid D_e)\)。坏率 \(C_\delta(e+h)(h/U)^{1/4}=O(U^{-1/3})\)。把 \(D^o,G^E\) 加入条件时，取 [NCX16–17](../physical-central195/README.md) 的同一比较，\(h/g\) 有界，充分大固定 \(H\) 使新增失率至多 \(C e^{-c\sqrt U}\)。改变的分母是给 \(D_e,i\) 的 \(V\) 边缘，分子仍由 \(X_e,D_e\) 确定。最后用
\[
 \imath(V:A\mid\Omega)-\imath(V:X_e\mid\Omega)
       =\imath(V:A\mid\Omega,X_e),\qquad
 \Pr\{\imath(\cdot:\cdot\mid\cdot)<-s\}\le e^{-s}.
 \tag{NFD5}
\]
负尾用真分母的乘积积分。取 \(s=\sqrt U\)，缩小 \(c_\delta\) 即得 NFD4。允许把 \(U^2\) 换成 ESP5 的 \(rU\)，坏率相应使用其按号版及上面的两项误差。没有把共同预测的指数坏率用于按号实验。

## 二　只换中截面的一部分

记 \(c\) 为 \(x=0\) 处两墙的角边。对每个 \(c\) 预定一个可测分解，除零集外在原中截面 Haar 底上双向唯一，
\[
        v\ \longleftrightarrow\ (j,r),\qquad
        dv=\sum_{j=1}^M w_{c,j}\,\delta_j\,dr,\qquad
        w_{c,j}\ge0,\quad\sum_j w_{c,j}=1 .
 \tag{NFD6}
\]
\(dr\) 是同一概率底，零权项略去。也可用各 \(c\) 自己的底。该规则可以依几何和裸格，只读本处 \(c\) 和 \(v\)，不读 \(i\)、缺缝或短端。保留 \(j\) 叫作留标签。具体分解是输入，结果也适用于只有一个标签的原中截面。

给整墙独立取两份真桥，第一份可用原根，第二份反射前的读数加撇。记这条带和墙的联合律为 \(\nu\)。两份中截面和角边合为 \(C=(c,v,v')\)，反射后的第二份按原坐标反读。用以下对合及其拉回来表示只换余坐标，
\[
 \mathcal F(c,(j,r),(l,r'))=(c,(j,r'),(l,r)),\qquad
 P_\pm=(I\pm\mathcal F)/2 .
 \tag{NFD7}
\]
它保持 \(dC\)，故 \(P_\pm\) 正交投影。没有要求 \(\mathcal F\) 是 Wilson 作用的对称。这里也不用 NS6 的半移当作 \(\mathcal F\)。

**相对中心的一种选择。** 给定角边，在上下端同一根柱的端点各取两只带独占边的 \(yz\) 环积。两虚部几乎处处不平行，由给其余边后对积 Haar 的绝对连续性即得。正交化并叉积，取到 \(SU(2)\) 的可测提升 \(q_-,q_+\)。记该柱的时间积为 \(p(v)\)，在第一时间步把该片上的全部时间键乘 \(-1\) 记作 \(\tau\)。取
\[
       (-1)^j=\operatorname{sgn}\Re(q_-^{-1}p(v)q_+),\qquad
       r=\tau^j v,\qquad j=0,1 .
 \tag{NFD8}
\]
两号权各半，\(r\) 用正半部归一 Haar 底，零半迹是零测。固定端点的内部点规不改该积。改变墙代表或提升时，标架等变至各端一个符号，两个 \(j\) 只会共同翻转。实际交换在第一份给出 \(\tau^{j+l}v'\)，第二份给出 \(\tau^{j+l}v\)，故作用于原截面的规则与共同换规相容。带内沿整周同时作该中心变换保持墙及原作用。此处只留一个精确相对位，不把 NCX10 的近似稳定子结论用于所有曲率方向。若用 [DR7–8](../physical-relative194/README.md) 的壳位，要另证它能由本处坐标分解实现。

给 \(\Omega=\omega\)，记 \(p(da)\) 为 \(A\) 的真边缘。NFD6 的条件密度是
\[
 k_j(a,r)=w_{c,j}k_D(v_{j,r}\mid a),\qquad
 k(a,r)=\sum_j k_j(a,r),\qquad
 m(r)=\int k(a,r)p(da),\qquad Z_r=\log[k(A,r)/m(r)] .
 \tag{NFD9}
\]
这里 \(r\) 是实得余坐标。由 \(Z-Z_r\le-\log p(j\mid r,\omega)\)，若 \(N\ge1\) 为整数，
\[
 \log N+\log M+s\le t_0',\qquad
 \Pr\{Z_r<\log N\}\le\epsilon:=\epsilon_0+e^{-s}.
 \tag{NFD10}
\]
给 \(r,\omega\) 后小于 \(e^{-s}/M\) 的标签总质量至多 \(e^{-s}\)。可取 \(s=\sqrt U\)，\(\log M\le t_0'/3\) 时 \(N=\lfloor e^{t_0'/2}\rfloor\)。后面用到的截断可以在给 \(\Omega\) 后逐个确定。

## 三　整墙交换亲和度与补缝谱

### 3.1　给整墙后先积分，再交换

给整墙 \(\mathcal D\)，设 \(\mu_{\mathcal D}\) 为第一份 \((A,V)\) 的真律，\(p_{\mathcal D}\) 为其 \(A\) 边缘。在两份表上只作 NFD7，两个短端各留原处，取
\[
 Q(\mathcal D)=\int\sqrt{d(\mu_{\mathcal D}^{\otimes2})\,
                   d(\mathcal F_*\mu_{\mathcal D}^{\otimes2})},\qquad
 0\le Q\le1,\qquad \Delta=E_\Sigma[1-Q(\mathcal D)] .
 \tag{NFD11}
\]
这一步只比较已经积掉带内其它边的两张表。若先交换原边，裸面的代价一般不同。

在实 Hilbert 空间 \(L^2(dr\,dr')\) 上取向量
\[
 f_a(r,r')=\sum_j\sqrt{k_j(a,r)k_j(a,r')},\qquad
 0\le f_a(r,r')\le\sqrt{k(a,r)k(a,r')},\qquad
 Q(\mathcal D)=\left\|\int f_a\,p_{\mathcal D}(da)\right\|^2 .
 \tag{NFD12}
\]
逐标签展开平方即证。每个向量范数至多一。当没有标签时，两个向量的内积就是两行密度的亲和度平方。\(f_a\) 只用 \(A,D,c\)，不随补缝重新计算。

给 \(\omega\)，记 \(C_\omega:L^2(p)\to L^2(p_B)\) 为 \(u\mapsto E[u(A)\mid B,\omega]\)，并令
\[
 T_\omega=C_\omega^*C_\omega,\qquad
 1=\lambda_1\ge\lambda_2\ge\cdots\ge0,\qquad
 \Gamma_N(T_\omega)=N^{-1}\sum_{j=1}^N\lambda_j .
 \tag{NFD13}
\]
不足补零。两次条件期望都在原真表上。给 \(\omega,B\) 就有 \(p_{\mathcal D}\)。有限格上带内给整墙的 \(A\) 密度对 Haar 有严格正的上下界，可依格而变。混合后仍然如此，故 \(C_\omega\) 为 Hilbert–Schmidt 算子，即使用图条件分解得到奇异的 \(B\) 底也不妨碍。若 \(\Phi u=\int f_a u(a)p(da)\)，则
\[
 \|\Phi\|_{\rm HS}^2\le1,\qquad
 \|\Phi C_\omega^*\|_{\rm HS}^2=\operatorname{Tr}(T_\omega\Phi^*\Phi)
            =E[Q(\mathcal D)\mid\omega] .
 \tag{NFD14}
\]
这是向量条件均值的积分。式中的底始终是 \(p,p_B\)，未把 \(B\) 换为独立的 Haar 墙。

### 3.2　截掉低对数格，不付裸格尾

取 \(E_a=\{r:k(a,r)\ge N m(r)\}\)，真零边缘略去，令
\[
 f_a^0={\bf1}_{E_a\times E_a} f_a,\quad
 \Phi_0 u=\int f_a^0u(a)p(da),\quad K=\Phi_0^*\Phi_0,\qquad
 \epsilon_\omega=\Pr\{Z_r<\log N\mid\omega\}.
 \tag{NFD15}
\]
关键是同时截掉两坐标。记 \(K(a,b)=\langle f_a^0,f_b^0\rangle\)。NFD12 及 Cauchy 给
\[
 0\le K(a,b)\le
 \left(\int_{E_a}\sqrt{k(a,r)k(b,r)}\,dr\right)^2
 \le\int_{E_a} k(b,r)\,dr,\qquad
       \int K(a,b)p(db)\le\int_{E_a}m(r)\,dr\le N^{-1}.
 \tag{NFD16}
\]
对称性和 \(2|u(a)u(b)|\le |u(a)|^2+|u(b)|^2\) 给出算子上端。截掉的范数平方由 \(k(a,\cdot)^{\otimes2}\) 在两个坏坐标上的并集支付。因此
\[
 0\preceq K\preceq I/N,\quad \operatorname{Tr}K\le1,\qquad
 \|\Phi-\Phi_0\|_{\rm HS}^2
   =\|\Phi\|_{\rm HS}^2-\|\Phi_0\|_{\rm HS}^2\le2\epsilon_\omega,\qquad
 q_\omega:=\operatorname{Tr}(T_\omega K)\le\Gamma_N(T_\omega).
 \tag{NFD17}
\]
末式在 \(T_\omega\) 的谱基上逐个系数至多 \(1/N\)，总和至多一，把余根以上界 \(\lambda_N\) 代替即得。此处没有 \(T_\omega\) 的全迹。

记 \(\Delta_\omega=E[1-Q\mid\omega]\)，\(R=(I-T_\omega)^{1/2}\)。有
\[
 \begin{aligned}
 1-q_\omega
 &=1-\|\Phi_0\|_{\rm HS}^2+\|\Phi_0R\|_{\rm HS}^2\\
 &\le 1-\|\Phi\|_{\rm HS}^2+2\epsilon_\omega+
                       (\|\Phi R\|_{\rm HS}+\sqrt{2\epsilon_\omega})^2\\
 &\le \Delta_\omega+4\epsilon_\omega+
                   2\sqrt{2\epsilon_\omega\Delta_\omega}
 \le 2\Delta_\omega+6\epsilon_\omega .
 \end{aligned}                                                     \tag{NFD18}
\]
用到 \(1-\|\Phi\|^2_{\rm HS}+\|\Phi R\|_{\rm HS}^2=\Delta_\omega\)。这一步让稀有低对数样本只付线性费用。直接对未截向量和截后向量的两次均值作差会多出坏率的平方根。

## 四　用一只普通拼圆估整墙项

### 4.1　消去两份分母的准确墙底

记 \(\widehat P\) 为周长 \(2h,1,1,1\) 的普通圆，\(\nu_0\) 为把 \(\nu\) 第一根改按 \(P\) 抽的律。沿时间的共同扣除核记为 \(W_l\)，迹记为 \(Z_l\)。在两墙 \(u,v\) 上，
\[
 d\nu_0^{\mathcal D}=\frac{W_h(u,v)W_{1-h}(u,v)}{Z_1}du\,dv,\qquad
 d\widehat P^{\mathcal D}=\frac{W_h(u,v)^2}{Z_{2h}}du\,dv,\qquad
 \|W_{1-h}-W_h\|_{\rm HS}^2\le E,\quad Z_1,Z_{2h}=X+O(E).
 \tag{NFD19}
\]
按 [NS3–4](../physical-slit194/README.md) 和 [CX4](../physical-cone126/README.md)。给完整墙后的两份真桥相同。只有第二个墙底恰好消去两份条件归一。记
\(\widehat D=Z_{2h}E_{\widehat P}(1-Q)\)。则
\[
                       \Delta\le C\,\frac{\sqrt{\widehat D+E}}{W}.
 \tag{NFD20}
\]
事实上，先对 \(\sum_i a_i E_i(1-Q)\) 用 Cauchy，再用 \(0\le1-Q\le1\) 及保留先验 \(\ge c/X\)，得到上端 \(C\sqrt{X E_{\nu_0}(1-Q)}\)。对 NFD19 逐点用 \(2ab\le3a^2+(b-a)^2\) 即证。没有在稀有整墙上断言两个墙底之比有界。

沿拼圆的 \(x\) 轴记正自伴热核为 \(G_b\)，空间周长 \(2h,1,1\)。一个 \(x\) 片正是 \(C\)。在所需固定正时刻及其固定倍数上，按 NS6–8，
\[
 \begin{gathered}
 \operatorname{Tr}G_1=Z_{2h},\qquad \operatorname{Tr}G_b=X+O(E),\qquad
 \Pi={\bf1}_{\lambda\ge-1},\quad
 |\operatorname{rank}\Pi-X|+\|G_b-\Pi\|_{\rm HS}^2\le E,\\
 G_*=\sum_{\alpha=1}^{m_x} u_\alpha\otimes u_\alpha,\quad
 u_\alpha\ge0,\quad\|u_\alpha\|=1,\quad
 |m_x-X|+\|G_*-\Pi\|_{\rm HS}^2+
       \sum_{\alpha\ne\gamma}\langle u_\alpha,u_\gamma\rangle^2\le E .
 \end{gathered}                                                     \tag{NFD21}
\]
\(\lambda\) 为热根 \(e^{b\lambda}\) 的指数。\(G_*\) 的列用 NS8 的正横号。允许 \(E\) 的固定次幂，先在第一节选足 \(H\)。不需要 NS12 的逐一片识别，不设 \(X/W^2\) 的上端。

### 4.2　把一只臂拆成可积的平方差

从中心向右走长度 \(d\)，在这只臂上固定两墙的边 \(z\)，不重复计入端片的角边。令 \(M_z(C,D')\) 为正密度，积分这条 \(x\) 段其余边，端片作用各平分。这里 \(D'\) 是另一张**完整** \(x\) 片。于是
\[
 \int M_z(C,D')\,dz=G_d(C,D'),\qquad
 M_z(C,D')=m_z(c,v;d',a)\,m_z(c,v';d',a') ,
 \quad D'=(d',a,a').
 \tag{NFD22}
\]
底取各自未计原边的概率 Haar 积。两张时间墙的作用在两半桥间平分，角上既在时间墙又在 \(x\) 端片的面分成四份。体积扣除也对半。因为每张面只跨一个时间步和至多一个 \(x\) 步，固定墙后两个半带内部没有共同积分变量，故有此乘积。向左的臂按 \(x\) 方向反读，法向边取逆，仍用同一核和积分规则。这个表达式先在全格原边上做，给 \(z\) 后的 \(M_z\) 不作归一。

在下式 \(p=M_z(C,D')\)，\(q=M_z(\mathcal F C,D')\)。定义
\[
 \begin{aligned}
 S=P_+G_d,\quad A_-=P_-G_d,\qquad
 H_d(C,D')&=\int\sqrt{pq}\,dz,\\
 L_d(C,D')=(S-H_d)(C,D')&=\tfrac12\int(\sqrt p-\sqrt q)^2\,dz .
 \end{aligned}                                                     \tag{NFD23}
\]
\(A_-\) 是有符号核。这里和以下 \(L_d\) 是算子，不是格长。\(H_d,L_d,S\) 的值非负，均满足 \(P_+H_d=H_d\) 等左投影关系。只换一端余坐标时 \(H_d\) 未必自伴。逐点有
\[
       0\le L_d\le S,\qquad 0\le H_d\le S,\qquad
       |A_-|^2\le L_d(S+H_d)\le2 L_d S .
 \tag{NFD24}
\]
最后一行把 \(p-q\) 写为两个平方根和差之积，用 \(z\) 上的 Cauchy。这里只是核值不等式。没有把 \(H_d\le S\) 当作 Loewner 序。

**两臂拼回。** 给 \(\mathcal D\) 后，短端和中截面的两份联合密度正比于左臂 \(M_{z_-}\)、右臂 \(M_{z_+}\) 和外弧 \(M_{z_o}\) 的乘积。共同分母为 \(W_h(u,v)^2\)。作 NFD7 后外弧不变，两个内臂分别取原配与改配的几何平均。用 NFD19 的第二个底，依次积分 \(z_-,z_+,z_o\) 得
\[
 \boxed{\qquad
 Z_{2h}E_{\widehat P} Q
        =\operatorname{Tr}(H_d^*H_d G_{1-2d}),\qquad
 \widehat D=\operatorname{Tr} G_1-
                         \operatorname{Tr}(H_d^*H_d G_{1-2d}) .
 \qquad}                                                         \tag{NFD25}
\]
左右相同 \(C\) 被对调一次，取几何平均时已经积分每臂的私有边。若直接把两个原裸作用开方再积分，得到的量一般更小。外弧完全自由才能用 \(G_{1-2d}\)。给 \(\Omega\) 或 \(B\) 后并不主张这一迹等式。

### 4.3　只付单臂、只用物理窗

用实 Hilbert–Schmidt 内积，取
\[
      b_d=\langle L_d,S\rangle_{\rm HS}
          =\langle L_d,G_d\rangle_{\rm HS},\qquad
 0\le b_d\le\operatorname{Tr}G_{2d},\quad
 \|L_d\|_{\rm HS}^2\le b_d,\quad
 \|A_-\|_{\rm HS}^2\le2b_d .
 \tag{NFD26}
\]
后两式是 NFD24 逐点积分。左投影已足够。设 \(G_o=G_{1-2d}\)，由 NFD25，
\[
 \widehat D
 =\|P_-G_{1/2}\|_{\rm HS}^2+
             \operatorname{Tr}[(S^*S-H_d^*H_d)G_o],\qquad
 \|P_-G_{1/2}\|_{\rm HS}\le \sqrt{2b_d}+C\sqrt E .
 \tag{NFD27}
\]
第一项来自 \(G_d^*G_d-S^*S=G_dP_-G_d\)，迹循环接到 \(G_{1/2}\)。第二式先减加 \(P_-G_d\)，用 NFD21。这既包括真正交换奇方向，也包括留标签后不与热核对易的方向。

写 \(u_d=\langle L_d,G_{1-d}\rangle_{\rm HS}\)。展开第二项，逐点用非负核 \(G_o,H_d,L_d\)，得
\[
 \begin{aligned}
 0\le u_d
   &=\operatorname{Tr}(L_d^* S G_o)
      \ \le\ \operatorname{Tr}[(S^*S-H_d^*H_d)G_o]\ \le\ 2u_d ,\\
 |u_d-b_d|&\le C\sqrt{E b_d}.
 \end{aligned}                                                    \tag{NFD28}
\]
用的是 \(S^*S-H_d^*H_d=L_d^*S+H_d^*L_d\)。后一个迹可转置再循环换序，夹在零和前一个迹之间。由此
\[
 b_d-C\sqrt{E b_d}\ \le\ \widehat D\
       \le 4b_d+C\sqrt{E b_d}+CE,\qquad
 \left|b_d-\operatorname{Tr}(L_d^*\Pi)\right|\le\sqrt{E b_d}.
 \tag{NFD29}
\]
特别，固定墙交换的奇谱无需作为独立前提。只知 NS6 的半移奇谱小也不能消去 \(b_d\)。

还能把物理窗换成有限个非负单臂检验。用 NFD21 的同一批列，
\[
 j_\alpha=\langle u_\alpha,L_d u_\alpha\rangle\ge0,\qquad
 J=\sum_{\alpha=1}^{m_x}\min(2,j_\alpha),\qquad
 \left|b_d-\sum_\alpha j_\alpha\right|\le C\sqrt{E b_d}.
 \tag{NFD30}
\]
误差由 \(\|G_d-G_*\|_{\rm HS}\|L_d\|_{\rm HS}\) 给出。若一开始把 \(L_d\) 按 \(\sqrt X\) 计，这里会在很薄的一次权子列上失效。为核对截断，
\[
 \begin{aligned}
 2\sum_\alpha\|(I-\Pi)u_\alpha\|^2
  &=\|G_*-\Pi\|_{\rm HS}^2+m_x-\operatorname{rank}\Pi
            -\sum_{\alpha\ne\gamma}\langle u_\alpha,u_\gamma\rangle^2,\\
 \sum_\alpha\|(G_d-I)u_\alpha\|^2
  &\le 2\|G_*\|\,\|G_d-\Pi\|_{\rm HS}^2+
             2\sum_\alpha\|(I-\Pi)u_\alpha\|^2\le E .
 \end{aligned}                                                   \tag{NFD31}
\]
吸收固定常数后用 \(\|G_*\|\le1+\|G_*-\Pi\|_{\rm HS}\)。由于
\(j_\alpha\le\langle P_+u_\alpha,G_d u_\alpha\rangle
\le1+\|(G_d-I)u_\alpha\|\)，超过二的差可按后者误差的平方支付。于是
\[
        |b_d-J|\le C\sqrt{E b_d}+CE,\qquad
        J\le2m_x,\qquad b_d\le 2J+CE,\qquad J\le2b_d+CE .
 \tag{NFD32}
\]
每个 \(j_\alpha\) 只需在一条物理长度 \(d\) 的臂上，用端列 \(u_\alpha\) 积 NFD23 的非负平方差。允许换标签时，各次用同一批物理热列。另一个可以在原臂上检查的形式是
\[
 j_\alpha=\tfrac12\int u_\alpha(C)u_\alpha(D')
       \big(\sqrt{m_z(v,a)m_z(v',a')}-
             \sqrt{m_z(\tilde v,a)m_z(\tilde v',a')}\big)^2\,dz\,dC\,dD' .
 \tag{NFD33}
\]
角边略写，\((\tilde v,\tilde v')\) 是 NFD7 的改配。不要求对固定 \(z\) 识别横号。NFD20、29、32 合并得到
\[
                  \boxed{\quad\Delta\le
                      \min\{1,C\sqrt{J+E}/W\}.\quad}             \tag{NFD34}
\]
这个上端对所有预定有限分解用同一常数。分解若读了整墙的其它部分，NFD23 的左右单臂计算一般不再成立。

## 五　物理窗与真补缝谱的选择

令 \(\eta=2\Delta+6\epsilon\)，\(\eta_\omega=1-q_\omega\)。对 NFD10 的 \(N\)，有
\[
 \boxed{\quad
 E_\Omega[1-\Gamma_N(T_\omega)]\le E_\Omega\eta_\omega
       \le\eta\le C\,\frac{\sqrt{J+E}}W+6(\epsilon_0+e^{-s}).
 \quad}                                                         \tag{NFD35}
\]
右端没有裸顶点数，也没有对条件谱窗外的任何求和。反过来，对于任一分解和任一 \(N\)，令
\(\epsilon'=\Pr\{Z<\log N+\log M+s\}\)，则
\[
 \Pr\{Z\ge\log N+\log M+s\}
 \le 1-\tfrac16\left[
       E_\Omega(1-\Gamma_N)- C\sqrt{J+E}/W-6e^{-s}\right]_+ .
 \tag{NFD36}
\]
这是一个只问上尾的上端，证明是把 NFD10 用 \(\epsilon'+e^{-s}\) 重做。若能使 \(E_\Omega(1-\Gamma_N)\) 有固定正下端且 \(J=o(W^2)\)，就排掉 NFD2 无界支。\(X\) 可远大于 \(W^2\)，只估 \(J=o(X)\) 不够。

### 5.1　把两次条件期望写到给定缺口的位置

给 \(\omega\)，两张短端给 \(B=b\) 后的密度记为 \(p_b(a)\)，母边缘记 \(p(a)\)，均对短端 Haar 底。则
\[
 T_\omega(a,a')=\int\frac{p_b(a)p_b(a')}{p(a)p(a')}\,p_B(db).
 \tag{NFD37}
\]
这是相对于 \(p(da')\) 的核。给 \(b,\omega\) 后只用普通带内真桥，故 \(p_b\) 在 NFD22 的坐标里等于内弧与外弧的**单份**配分之积再按 \(a\) 归一。条件先验 \(p_B\) 仍有外号和完整原律的影响。不把 NFD25 的无权迹套入 NFD37，也不通过对 \(G_o\) 的行列重新分组来保持其秩。

只要 \(d<e\) 留固定正距，取任何真整步半径
\(d<r_1<\cdots<r_{m-1}\le e\)。置 \(x_0=A,\ x_j=X_{r_j}\ (0<j<m),\ x_m=B\)。给 \(\Omega\) 后仍是一条马尔可夫链。相同理由适用于在任一处额外留出的切口。若 \(0\le l<j\le m\)，写 \(C_{lj}\) 为从 \(x_l\) 向 \(x_j\) 的条件期望，\(T_{lj}=C_{lj}^*C_{lj}\)。则
\[
 C_\omega=C_{jm} C_{lj} C_{0l},\qquad
   1-\Gamma_N(T_{lj})\le1-\Gamma_N(T_\omega)\le\eta_\omega .
 \tag{NFD38}
\]
端点重合取恒等。左右两因子为收缩，按奇异值的有限秩逼近定义逐项比较。故在同一个公共条件上，所有这样的区间都接受同一个上端。即使是整格级别的切口也不用对位置数取并。

**有符号表。** 给 \(\omega\) 后，对每个区间的真联合律，允许用任意实或复、无需归一的可积乘积和逼近，秩 \(R_{lj}\)，一范误差 \(e_{lj}\)。也允许直接近似 \(p_b\) 并对真 \(p_B\) 平均行误差。这时
\[
 \boxed{\qquad
   E_\Omega\max_{l<j}(1-R_{lj}/N-e_{lj})_+\le\eta .
 \qquad}                                                       \tag{NFD39}
\]
证明令 \(F_l=E[f_A^0\mid x_l,\omega]\)，\(F_m=E[F_j\mid x_m,\omega]\) 逐点用条件期望版本。每个 \(F_l\) 范数至多一，任一单位向量 \(v\) 的均方投影由 NFD17 及 Jensen 给
\[
 E|\langle v,F_l\rangle|^2\le E|\langle v,f_A^0\rangle|^2\le1/N,
 \qquad E\|F_j\|^2\ge E\|F_m\|^2=q_\omega .                     \tag{NFD40}
\]
以上期望都给定 \(\omega\)。对近似表的左因子积分 \(F_l\)，所得至多 \(R_{lj}\) 个向量张成一个子空间，取投影 \(P\)，复数情形用复化空间。积分右侧变量的向量测度时，真表给 \(F_j\,dp_j\)，近似给在此空间内的向量测度，差的全变差质量至多 \(e_{lj}\)。零测处给 \(F_l\) 取零即可。故
\[
 E\|P F_j\|^2\le R_{lj}/N,\qquad
 E\|(1-P)F_j\|^2\le E\|(1-P)F_j\|\le e_{lj}.
 \tag{NFD41}
\]
结合 NFD40 逐条件得到 NFD39。这个证明用的是同一向量函数的均方投影上端。只把一范误差转成对稀有行的算子范数不成立。

### 5.2　同一批方向、各段亏损之和

当 \(0<\eta_\omega<1/4\)，从 \(T_\omega\) 的前 \(N\) 个方向取所有根至少 \(1-\sqrt{\eta_\omega}\) 者，个数 \(n\ge(1-\sqrt{\eta_\omega})N\)。记这些单位正交函数的列算子为 \(V_0\)，置 \(V_j=C_{0j}V_0\)，\(G_j'=V_j^*V_j\)。有
\[
 I=G_0'\succeq G_1'\succeq\cdots\succeq G_m'
       \succeq(1-\sqrt{\eta_\omega})I,\qquad
          \operatorname{Tr}(I-G_m')\le N\eta_\omega .
 \tag{NFD42}
\]
取零亏损时直接保留全部。对每一段用等距列 \(V_j(G_j')^{-1/2}\) 试验该段的前 \(n\) 根，由迹的变分、正阵次序及望远镜，
\[
 \boxed{\quad
 \sum_{j=0}^{m-1}\sum_{a=1}^n (1-\lambda_a(T_{j,j+1}))
 \le\sum_{j=0}^{m-1}\operatorname{Tr}[(G_j')^{-1}(G_j'-G_{j+1}')]
 \le\frac{N\eta_\omega}{1-\sqrt{\eta_\omega}} .
 \quad}                                                        \tag{NFD43}
\]
每个原方向的条件均值还满足同一鞅平方差恒等式。若 \(u\) 在所取空间中，\(u_j=E[u(x_0)\mid x_j,\omega]\)，则 \(E[u_j\mid x_{j+1},\ldots,x_m,\omega]=u_{j+1}\)，故
\[
  \sum_{j=0}^{m-1}E|u_j-u_{j+1}|^2
        =\|u\|^2-\|C_\omega u\|^2
        \le\sqrt{\eta_\omega}\,\|u\|^2 .
 \tag{NFD44}
\]
该空间由两端决定。任意重新细分都用相同的初始方向，允许只有一格的区间。

取 \(m=2l\)。整条条件链上记 \(P_e,P_o\) 为给偶、奇节点的条件期望，\(B'=P_eP_oP_e\) 限制于偶节点。给 \(\omega\) 后用 [TB6、8](../physical-tube194/README.md)，首末两点正是 \(A,B\)，
\[
 \frac1N\sum_{a=1}^N
     \min\{1,4l^2(1-\lambda_a(B'))\}\le4\eta_\omega .
 \tag{NFD45}
\]
的确 \(s_a(C_\omega)\le {\rm sech}(2l\,{\rm atanh}\sqrt{1-\lambda_a(B')})\)，零根取极限，平方亏损至少是左边被求和项的四分之一。TB6 只需给定后的马尔可夫性，末点可用相应的 \(B\) 条件底，整链密度有有限格的有界比。若 \(J=o(W^2)\)，取 \(l\) 为固定小常数乘 \(L\)，以概率趋一，原条件链有 \(N-o(N)\) 个根在 \(1-o(L^{-2})\) 以上。这里是在给 \(\Omega\) 后的真实重抽，未用候选端表的平均谱。它仍是辅助更新，不能认作物理热根。

### 5.3　局部补缝核的检验

在每条臂的缺口两侧各留一段正宽缓冲，内端到 \(A\) 仍有正距。令 \(Y'\) 为两臂共四张小矩形端片，\(D_{\rm buf}\) 为已给缓冲墙。给 \(\Omega\) 后有 \(A-Y'-B\)。给 \(B=b\) 时，端片的真律为
\[
 p_b^{Y'}(dy)=
   \frac{H_{D_{\rm buf},b}(y)\,m_\omega(dy)}
        {\int H_{D_{\rm buf},b}\,dm_\omega},\qquad
 H_{D_{\rm buf},b}=H^-_{D^-_{\rm buf},b^-}\,H^+_{D^+_{\rm buf},b^+}.
 \tag{NFD46}
\]
这里 \(H^\pm\) 是 [ESP62、65–67](../physical-spine195/README.md) 那样的单臂原积分。\(m_\omega\) 含小框以外的带内权，不看 \(b\)。带外原权只经整墙进入 \(p_B\)。四个端片与 \(A\) 不交，给它们后里面改变 \(b\) 不改外部。故 NFD39 的证明也可对 \(Y',B\) 单独用。

允许给 \(\omega\) 后预定 \(M'\) 个正核 \(J_a\)，并依 \(b\) 选行。若命中指 \(H_{D_{\rm buf},b}\) 离某一候选的 Hilbert 射影距离至多 \(z\)，则
\[
             \Pr\{\text{命中}\}\le \eta+M'e^z/N .
 \tag{NFD47}
\]
的确命中行 \(p_b^{Y'}\) 被用 \(J_a\) 归一的概率行乘 \(e^z\) 控制。对 \(F_{Y'}=E[f_A^0\mid Y',\omega]\)，以 \(p^{Y'}\) 为底，每一单位方向的二矩至多 \(1/N\)，故
\[
 \begin{aligned}
 \int_{\rm 命中}\|E[F_{Y'}\mid b,\omega]\|^2p_B(db)
 &\le\frac1N\int_{\rm 命中}\int
                 \frac{p_b^{Y'}(y)^2}{p^{Y'}(y)}\,dy\,p_B(db)
 \le \frac{M'e^z}N .
 \end{aligned}                                                   \tag{NFD48}
\]
第一步对每个 \(b\) 向其均值方向投影，第二步只上控一个 \(p_b^{Y'}\)，另一个按真 \(p_B\) 混回边缘。未命中部分至多是未命中概率，合计正是 \(q_\omega\)。与 ESP69 的原结论相比，NFD47 有额外的 \(J\) 费用。这里允许在看到全部公共条件后选两臂**联合**核，甚至只验收任意候选归一行对真行的支配。若能在命中行上以总误差 \(e'\) 得到这一支配，NFD48 右端可加 \(2e'\)。具体把每行截到包络，截留的次概率照旧用 NFD48，取向量均值的平方之差至多两倍漏量。

## 六　若补缝有亏损，整墙项出现在哪个物理窗

### 6.1　去掉所有非零格动量，缩到趋零指数

设 \(P_{\rm mom}\) 为拼圆 \(x\) 片上沿 \(t,y,z\) 三个方向的格平移同时平均。定义物理投影
\[
    P_{\rm thin}=P_{\rm mom}{\bf1}_{|\lambda|\le W^{-1/2}},\qquad
    n_*=\operatorname{rank}P_{\rm thin}.
 \tag{NFD49}
\]
这里 \(\lambda\) 始终按共同体积减法。不是先把这只薄圆另作首根归零。按[有限循环群 S1](../physical-slope119/README.md) 和 ESP8 的同史用法，对每一个切向一格平移 \(U_1\) 取 \(R=G_{d/2}\)，有
\[
 \operatorname{Tr}[(I-P_{\rm mom})G_d]\le E,\qquad
 |n_*-X|+\|G_d-P_{\rm thin}\|_{\rm HS}^2\le C E W=o(W^2).
 \tag{NFD50}
\]
首式的三时费用是 \(\operatorname{Tr}(G_d-2G_{3d/2}+G_{2d})\le E\)。一格亏量 \(D'=\operatorname{Tr}G_d-\Re\operatorname{Tr}(G_dU_1)\) 先在每个固定物理前缀消去，使 \(\sqrt{D'\operatorname{Tr}G_d}\le1\)。这只用普通矩形的原一格消混叠，\(2h\) 在该前缀有限菜单里是固定正数。三向非零权取并。窗内 \(\lambda\ge-1\) 时 \(e^{d\lambda}\ge e^{-d}\)，非零动量数至多 \(CE\)。NS7 的 \(\sum_\Pi\lambda^2\le E\) 使其余待删方向数至多 \(EW\)，用 NFD21 付 \(G_d-\Pi\) 即得。若只调用 NS6 的半移结论而不调用原一格输入，可把 \(P_{\rm mom}\) 换成半移偶投影，以下其余估计不变。

在这只实物理空间上令
\[
 R_{\rm thin}=\tfrac12 P_{\rm thin}(L_d+L_d^*)P_{\rm thin},\qquad
 |\operatorname{Tr}R_{\rm thin}-b_d|\le C\sqrt{b_d E W},
 \qquad \|R_{\rm thin}\|_{\rm HS}^2\le b_d .
 \tag{NFD51}
\]
用 NFD26 的范数和 NFD50。\(R_{\rm thin}\) 是交换损失核的对称压缩，可以有负根。若 \(b_d\ge c_1 W^2\)，固定 \(c_1>0\)，充分晚时其迹至少 \(b_d/2\)。取所有不低于 \(b_d/(4n_*)\) 的根，其和至少 \(b_d/4\)。Cauchy 给
\[
        \#\{\lambda_j(R_{\rm thin})\ge b_d/(4n_*)\}\ge b_d/16 .
 \tag{NFD52}
\]
换言之，有一片维数至少 \(b_d/16\) 的共同试验空间，在其每个向量 \(z\) 上
\(\langle z,L_d z\rangle\ge b_d\|z\|^2/(4n_*)\)。将交换和读数同时沿片平移，算子作平移共轭，这个空间不用重选。若更换标签分解，则一般须重选。

### 6.2　一个不经裸格秩上端的判据

假设沿同一子列，对某一处 NFD3 布局，满足下列任一项。所用 \(N\) 预定，\(\log N\le t_0'/2\)。

* 真补缝的 \(E_\Omega(1-\Gamma_N(T_\omega))\) 有固定正下端。等价地，沿某子列在固定正比例的公共条件上，前 \(N\) 个根有固定正比例离一有固定正距。
* 在上述链的一段上，可以在固定正比例的公共条件中使 \(R_{lj}/N+e_{lj}\le1-c_2\)。段可依公共条件选，\(c_2>0\) 固定。
* NFD47 的命中率有固定正下端，且 \(M'e^z=o(N)\)。

由 NFD35、39 或 47，在每套 \(\log M\le t_0'/3\) 的 NFD6 分解上，\(\Delta\) 都有固定正下端。由 NFD20、29 和 \(E=o(W^2)\) 推出 \(b_d\ge c_1W^2\)，常数可统一。因此
\[
 \boxed{\quad
 \dim\mathcal V\ge cW^2,\qquad
 \mathcal V\subset{\rm ran}\,P_{\rm thin},\qquad
 \langle z,L_d z\rangle\ge c\,W^2 X^{-1}\|z\|^2
                 \quad(z\in\mathcal V).
 \quad}                                                        \tag{NFD53}
\]
该结论对满足任一项的每个布局分别成立。\(W^2/X\) 可能很小。由同一估计，若有一套合法分解使
\(\operatorname{Tr}R_{\rm thin}=o(W^2)\)，则 \(b_d=o(W^2)\)，故 NFD35、39、43、45、47 中的误差可送零。这里 NFD51 若粗换成 \(C\sqrt{XEW}\)，便不足以这样反推。

若取多条缝，NFD11、23 中使用的 \(d,c,\mathcal F\) 和整墙不变，所有缝只需同一个 \(J\)。对各缝的 \(\eta_\omega\) 作平均，期望上端仍为 NFD35。预定 \(K\) 处时，期望最大值可给 \(K\eta\)，故在 \(K\eta\to0\) 时各处链上的全部区间均适用。没有把一条缝的逐条件比较冒充对所有不同条件底的同时比较。

## 七　反查与界限

### 7.1　保留 NS36 的全部共轭类放大

用 [NS34–37](../physical-slit194/README.md) 的二维平坦群，阶 \(q\)，固定纵号 \(i=[b]\)，记 \(c_b=|C(b)|\)。给 \(\Omega=(i,D_e)\)，局部墙弧严格短于整周，两端列积按墙递推。给一端即可读中列积 \(y\)。未给端时，沿弧作上墙点规的平行延拓使 \(y\) 均匀于全群。给完整墙时 \(y\) 在中央列对应中心化子的一个陪集上均匀。不同补墙可能使中心化子发生共轭，不能把所有这些陪集自动当作同一划分。

先看只给局部墙和纵号的**一般非阿贝尔情形**。把上下墙的剩余延续积在中列的同一坐标下记为 \(b_1,b_2\)，则 \(b_1y=yb_2\)。给局部墙和 \(i\) 后，\(b_1,b_2\) 是类 \(i\) 中独立均匀元。确实在每条未给原弧上，给延续积的填充数相同，兼容的每对积都给同样多的柱解。给 \(y\) 后 \(b_2\) 仍均匀，给 \(b_1,b_2\) 重抽 \(y'\) 等于 \(y\) 右乘一个均匀 \(C(b_2)\) 元。故在 \(y\) 上
\[
 T=\frac1{|i|}\sum_{a\in i} P_{C(a)},\qquad
    (P_H f)(y)=|H|^{-1}\sum_{z\in H}f(yz),\qquad
 \operatorname{Tr}T=q/c_b .
 \tag{NFD54}
\]
每个投影的秩 \(q/c_b\)。两短端给 \(y\) 后其余列内填充由内部规变均匀生成，不再读延续，因此非零谱全在此空间内。投影平均未必仍是投影。**尤其不能把 NFD54 的迹说成其秩。**

取 \(M=1\)，给 \(y\) 后中列其余坐标均匀。\(Z=\log q\)，\(N=q\)， \(f_a\) 只依赖 \(y\)，对不同 \(y\) 正交。故
\[
 K=q^{-1}I\ \text{于 }y\text{ 空间},\qquad
 q_\omega=Q(\mathcal D)=1/c_b=\Gamma_q(T),\qquad
             \epsilon_\omega=0.
 \tag{NFD55}
\]
若群中心大小为 \(z_0\)，每个中心陪集用同一预定办法分成一个代表及一枚中心标签。保留标签、交换余坐标。列内剩余原键用给积后独立均匀的参数，标签恰有 \(z_0\) 种。此时 \(f_a\) 只看中心陪集，余信息为 \(\log(q/z_0)\)。因 \(Z(\Gamma)\subset C(a)\)，NFD54 的像落在中心不变空间，
\[
         N=q/z_0,\qquad
         q_\omega=Q(\mathcal D)=z_0/c_b=\Gamma_N(T).
 \tag{NFD56}
\]
这也说明留位可改变交换上端。对 \(S_f\) 且 \(f\ge3\)，\(z_0=1\)，半移和固定墙交换的普通奇谱仍可同时为零，NFD55 的亲和度并不等于一。公开横号 \(J_x=[y(y')^{-1}]\) 后的 NS36 结论仍然成立。NFD11 的两份独立桥是在公开此号之前取的，未把公开后的联合律再次当成两份独立桥。对称群的 \(\log q\ge\tfrac f2\log(f/2)\)，类数对数不超过 \(3\sqrt f\)。不能用普通热号数代替补缝谱的有效维数。严格正扰动按 NS35 逐个有限格先取 \(\epsilon\downarrow0\)，平坦律正质量原子上的等式给相应极限。该群族不满足固定四维基本 \(SU(2)\) 和实际一次变号权的假设。

### 7.2　两个容易混淆的换序

令单个截面 \(v=(j,r)\in\{0,1\}^2\)，\(G=K\otimes K\) 作用于两份截面，\(K\) 为四阶正对角阵，按字典序对角为 \(1,2,3,5\)。对 \(v=00,v'=11\)，NFD7 把两者改为 \(01,10\)。原对角值为五，改配后为六，故 \(\mathcal F G\ne G\mathcal F\)。给 \(K\) 加小正数乘全一阵，正定和不对易均保留，核元严格正。此例只验投影步骤。另一方面，把 \(\mathcal F\) 取成完全交换，固定 \(z\) 的 \(M_z\) 确有两端同时交换对称，仍有
\[
 \int\sqrt{p q}\,dz\le
       \sqrt{\left(\int p\,dz\right)\left(\int q\,dz\right)}
\quad\text{且可严格小于。}                                    \tag{NFD57}
\]
例如两点 \(p=(1,9),q=(9,1)\)，左为六，右为十。这里用计数底。先平均再开方将漏掉内墙选择。这正是只查普通奇谱会漏掉的一项。

### 7.3　与前稿的交叉核

* NS3 给出的是逐点热核积，NS6 的周期基变换把 \((2h,0),(h,b)\) 换成 \((h,b),(0,2b)\)，绝对行列式一。半移连角边也换，NFD7 固定角边。NS7 的二差对一根 \(x\) 是 \(x(1-x)^2\)。NS8 的误差是未除 \(X\) 的平方和。NFD31 的交叉项带负号。NFD25 固定墙后两次分母才恰好被消去。
* NCX25 的加法拆分须在原中间截面上做。这里也保留 \(A\) 直到写完 NFD12，不能在只给 \(A\) 的分箱时仍认定分子是 \(k_D\)。NCX29 以两个秩之和的对数费用检验，NFD35 换成单臂物理窗和一张真补缝谱。NCX39–46 的正秩近似对每个主动层仍付裸顶点量级，未将该估计送入 NFD32。NCX55–59 先按全链成功重归一，这里只在振幅中截断，从未按实得高值重归一。
* ESP4 的按号第二行才供 NFD4，取 \(h\asymp U^{-1/3}\) 时 \((h/U)^{1/4}\asymp U^{-1/3}\)。ESP62 对两端交叉时外因子抵消，NFD46 只在给足端片后作相同的积分分隔。ESP64 显示两臂同时留缺口不推出任留一侧，故上文不把四段简化成单墙的一段。ESP65 的揭示顺序可自适应，NFD39 的选段只按公共条件，不借用该鞅扩大量词。ESP69–71 的小球试验保留其原前提和原结论。NFD47 只给目前谱分支上的另一种验法。
* TB6 的端点间需 \(2l\) 段，允许多项式到 \(l\) 次。TB15 的二行平均条件方差是 \(2\int k_1 k_2/(k_1+k_2)\)，与 NFD12 中两行亲和度的平方不同。NFD45 从真端的奇异值起步。对每个近似误差只在其自有真底上积分。

### 7.4　物理对照

沿 [PE §12](../physical-pressure137/README.md)、[NC42](../physical-corridor189/README.md)、[NE 附录戊](../physical-elbow192/README.md)。NFD12–18 的概率代数适用于这些对照中存在的正概率核。物理推论另需 NFD1–5、19、21。

* 紧致 \(U(1)\) 每个固定物理盒取 \(\beta=B_0\log(1/a_{\rm lat}),\ B_0>8\)，保留磁分量，\(v_j=\coth(\pi j/32)\)。一色、三独立色 \(a=1,3\) 的 \(\limsup K(2)/\sqrt{K(1)K(3)}\le[4v_1v_3/(v_1+v_3)^2]^a<1\)。即使平坦角使热秩增长，NFD1 也不成立。连续阿贝尔中心不能按 NFD8 的一位处理。
* 三色自由 Maxwell 保留整数电磁通量。取空间 \((x,Y_1,Z_1)\)、热长 \(\rho x\)，逐形状先连续化。固定 \(Z_1\)，再令 \(x=Y_1\to\infty\)，第 \(j\) 个热节点的通量因子按 \([x/(j\rho Z_1)]^3\) 增长，单此因子的三时比为 \(64/27\)，全比另乘振子比。固定 \(Y_1,Z_1\) 只延长 \(x\) 时热秩有界。去谐和横模取 \(n=Y_1/a_{\rm lat},\,N_x=x/a_{\rm lat}\)，\(8\mid n\)，\(Y_1 E_\gamma=2n\operatorname{arsinh}\sin(\pi/N_x)\)。同比方盒趋 \(2\pi\)，反向动量对 \(4\pi<32\)，NC42 的预测率至多 \(2/3\)。固定 \(Y_1\) 后令 \(x\to\infty\) 则归一能量趋零，预测率趋一。两种限序不同。
* 等边共形窗口若有有限的尺度不变正热表，\(X\) 有界。两档正根 \(u\ne v\) 及重数 \(p,q\) 给三时差至少 \(pquv(u-v)^2\)。两味伴随 Dirac 形式两圈因子 \(2-40u\) 在 \(1/20\) 消失不确立 Banks–Zaks 相。热 \(\mathcal N=4\) 另需检验平坦方向、普通正迹和换轴的反周期自旋结构。周期超迹不能用作 NFD19 的正墙底。
* 固定三维 Ising 解禁闭临界短边 \(Z_c=1/T_c\)，则 \(Z_c/u_n\to0\)，固定裸热层数时 \(N_\tau a_{\rm lat}\to0\)。这种短边不满足同比形状输入。开链相关 \((\tanh\beta)^j\) 逐项正仍可趋零。
* UV 取 \(\beta\asymp\log L\)。\(4\sin^2(\pi/L)\ll1/\beta\)，还原物理平方单位要乘 \(a_{\rm lat}^{-2}\)。正余弦对逐点平方和不能区分该低模与 \(k=\pi/2\) 的 \(8\sin^2(k/2)=4\)。两时同读 \(f(t)=a e^{-vt}+b e^{-wt}\) 有 \(ff''-(f')^2=ab(v-w)^2 e^{-(v+w)t}\)。保留共同 Gram、两时间、同色保和、\(d\chi\)、有序色括号及混合项。NFD49 的窗是普通真热核的指数窗，NFD45 是实际条件重抽的辅助谱窗，二者的格距单位和归一不能互换。

## 八　不用补缝谱，直接检验局部臂的可替换量

### 8.1　带外长弧的平方可积性

NFD20 有一个更强版本。写 \(p_i=P(i)\)，令 \(\kappa_i=a_i/(Z_1p_i)\) 于保留集，其余取零。沿从 \(t_0+h\) 到 \(t_0\) 的带外补弧遇到的读号墙依次是 \(1/8,0\)。记
\[
  B_\kappa(u,v)=\kappa_{F_t(v,u)}W_{7/8}(u,v),\qquad
  A_\kappa=W_{1/8-t_0-h}\,B_\kappa\,W_{t_0},\qquad
  \|B_\kappa\|_{\rm HS}+\|A_\kappa\|_{\rm HS}\le C .
  \tag{NFD58}
\]
算子核顺读，故下文与 \(W_h\) 内积时用 \(A_\kappa^*\)。事实上 \(\max\kappa_i\le C\)，固定正时长下 \(\|W_{7/8}-W_{1/8}\|_{\rm HS}\le C\)，两侧余弧的算子范数有界，均用同史普通 [G3](../physical-group120/README.md)。在 \(B_\kappa\) 的平方中只换一个热核，
\[
 \begin{aligned}
 \|B_\kappa\|_{\rm HS}^2
  &\le \int \kappa_{F_t(v,u)}^2 W_{7/8}(u,v)W_{1/8}(v,u)\,du\,dv
                          +C\|B_\kappa\|_{\rm HS}\\
  &=\sum_i \kappa_i^2 Z_1p_i+C\|B_\kappa\|_{\rm HS}
   \le C+C\|B_\kappa\|_{\rm HS}.
 \end{aligned}                                                    \tag{NFD59}
\]
这里没有给短时间 \(h\) 的核付费。凡 \(f\) 读两墙和两份真桥、不另读 \(i\)，记 \(\bar f\) 为给整墙的条件均值，有
\[
 \boxed{\quad W E_\nu f=\langle A_\kappa^*,W_h\bar f\rangle_{\rm HS},
 \qquad W|E_\nu f|\le C\|W_h\bar f\|_{\rm HS},\qquad
             W\Delta\le C\sqrt{\widehat D}.\quad}                \tag{NFD60}
\]
中式只需右端有限，非负函数也可先作单调截断。末式对 \(f=1-Q\) 用 \(f^2\le f\)。NFD20 仍可照原法使用。此处利用了号在两张固定时间片上的确切位置。若换成读带内的号，不能这样插入。

### 8.2　两臂同向摆放，保留全部四个切口

另取固定 \(r_0>0,\ d+r_0<D_*<d_0\)，沿 \(x\) 正向读两条臂
\[
 I_-=[-r_0-d,-r_0],\qquad I_+=[r_0,r_0+d],\qquad
 D_{\rm loc}=D_{D_*}.
 \tag{NFD61}
\]
两臂互为平移。这次条件只给 \(D_{\rm loc}\)，沿 \(\Sigma\) 抽一根而不公开号。给墙后令 \(x=X_{r_0},\ y=X_{r_0+d}\)，其真联合密度记为 \(p\)，边缘为 \(p_x,p_y\)。记 \(z_\pm\) 为各自上下两墙，现将各自两端的角边也列入参数。按 NFD22 略去角边，
\[
 \begin{gathered}
 p(x,y)=\alpha(x)m_{z_-}(y_-,x_-)\,m_{z_+}(x_+,y_+)\,\gamma(y),\\
 {\cal H}=\{p\ge e^t p_xp_y\},\qquad t=c_\delta U^2,\qquad
                     \Pr_\Sigma({\cal H}^c)\le Ce^{-cU}.
 \end{gathered}                                                   \tag{NFD62}
\]
\(\alpha\) 是中央段积分，\(\gamma\) 是外部原积分，含一次权和归一。ESP4 **第一行**用共同预测 \(\Sigma(V\mid D_{\rm loc})\)。给 \(D_{\rm loc}\) 后 \(V-x-y-X_{D_*}\) 成链。将 \(\imath(V:X_{D_*})\) 的左端换成 \(x\)，右端换成 \(y\)，各增加一项条件信息密度，逐次取 NFD5 的负尾，减小 \(c_\delta\) 即得。此处没有把给 \(i\) 的第二行改成指数坏率。

先选定下列一类，再对每个 \(z\) 预定该类可测表，允许依几何和格，不看臂外和号。两处用同一平移规则。

* 复有符号核 \(F_z(v,a)\) 的分离秩至多 \(R\)，读 \(n_z=|F_z|\)。
* 局部辅助振幅 \(\Psi_z(v,\xi;a,\eta)\) 的左右 Schmidt 秩至多 \(R\)，读 \(n_z=\|\Psi_z(v,\cdot\,;a,\cdot)\|^2\)。

秩计于读模或模方之前。分离因子在各自底上分别可积或平方可积。写
\[
 \rho_z=n_z/m_z,\qquad \chi_z=\min(1,\rho_z),\qquad
      \mu=E_\Sigma\chi_+,\qquad {\cal B}=E_\Sigma \rho_-\rho_+ .
 \tag{NFD63}
\]
不在低秩表中作截断。即使表有负元或相位，下面也读逐格模。要证
\[
 \boxed{\quad
  \mu^2\le Ce^{-cU}+R e^{-t/2}\sqrt{\cal B}.
 \quad}                                                          \tag{NFD64}
\]
若 \(0\le n_z\le m_z\)，末项可改成 \(R^2e^{-t}\)。若只知两处 \(E_\Sigma\rho_\pm^2\) 有界，则原式足够。

给 \(D_{\rm loc}\) 后，真表中两个 \(m\) 替换为 \(F\) 得秩至多 \(R^2\) 的表，逐格模为 \(q=p\rho_-\rho_+\)。振幅情形把两份 \(\Psi\) 作张量积，乘 \(\sqrt\alpha\sqrt\gamma\)，交换左臂两端及其辅助归属，秩也至多 \(R^2\)，逐格模方仍为 \(q\)。因两端原变量都保留，未在取模之前求和。下面不需要 \(q\) 归一。

对每行令 \(q_x=\int q(x,y)dy\)，\(\xi(x)=\int_{{\cal H}_x}q(x,y)dy/q_x\)，零行取零。按 [SH20–22](../physical-shield191/README.md)，取有符号行空间内一组单位一范基，使相对任一固定基的行列式模最大。换一行知每个系数模至多是该行的一范。于是 \(\xi\) 至多是各基行绝对值在行截面上的质量之和。振幅情形取右支撑的一组单位正交基，对每个左辅助值用 Cauchy 后积分，\(\xi\) 至多是各基向量在该截面上的平方质量之和。对每个有效 \(y\)，反向截面满足 \(\int_{{\cal H}^y}p_x\,dx\le e^{-t}\)，故
\[
 \begin{aligned}
  \int p_x\xi\,dx&\le R^2e^{-t},\\
  \int_{\cal H}p\chi_-\chi_+\,dx\,dy
   &\le\int\min(p_x,\xi q_x)\,dx
   \le\sqrt{\int p_x\xi\,dx\int q_x\,dx}.
 \end{aligned}                                                    \tag{NFD65}
\]
第二行先用 \(p\chi_-\chi_+\le\min(p,q)\)。若 \(n_z\le m_z\)，可直接用 \(\xi q_x\le\xi p_x\)。一般情形按真墙底平均并用 Jensen，坏集付 NFD62。

最后两臂的**全部本臂记录**有两道固定正隙，时间宽 \(h\)。在先给号、尚未给 \(D_{\rm loc}\) 时，用 NCX15 的 \(g=h\) 及大 \(H\) 于这两个记录，得到
\[
 \begin{aligned}
 |E_\Sigma\chi_-\chi_+ -\sum_i\pi_i E_i\chi_- E_i\chi_+|
                   &\le Ce^{-cU},\\
 \sum_i\pi_i|E_i\chi_--E_i\chi_+|&\le C/W,\qquad
 \mu^2\le E_\Sigma\chi_-\chi_++Ce^{-cU}.
 \end{aligned}                                                    \tag{NFD66}
\]
第二行首式由 [XD9](../physical-diagonal176/CUTS.md) 的整根偶平移，改号概率 \(C/X\)，再乘最大权比 \(CX/W\)。末式用 Jensen。因此 NFD64 成立。未对无界的 \(\rho\) 用变差，亦未要求给局部墙后独立。

### 8.3　把候选的过大质量也交给物理热核

令 \(K_{\rho\rho}(\mathcal D)\) 为 \(W_h\) 中只在上述两臂将 \(m_z\) 换成 \(n_z\) 的时间带积分，\(K_{11}=W_h\)。NFD60 给出
\[
 {\cal B}\le 1+C W^{-1}\|K_{\rho\rho}-W_h\|_{\rm HS}.
 \tag{NFD67}
\]
关键是先减真核，避免一次 \(X^{1/2}/W\)。还可全用单臂写上端。记 \(e_z=|m_z-n_z|\)，并令
\[
 \begin{gathered}
 B_e(C,D')=\int e_z(v,a)e_z(v',a')\,dz,\quad
 b_e=\operatorname{Tr}(B_e G_{1-d}),\\
 k_e^2=\operatorname{Tr}(B_eG_{2r_0}B_eG_{1-2r_0-2d}),\qquad
 \|K_{\rho\rho}-W_h\|_{\rm HS}\le 2\sqrt{b_e}+k_e .
 \end{gathered}                                                   \tag{NFD68}
\]
展开两个差。一次插入 \(e_z\) 的时间带核平方范数正是 \(b_e\)，两次插入时是 \(k_e^2\)，都由时间反射和 NFD22 拼成。读数方向相同，所以中间是另一个 \(B_e\)，不擅自转置。两道余弧均为固定正长。无界候选可先对非负误差单调取极限，费用无穷时上端为空。这里的读数只用指定的原积分和三个普通物理时长，不用候选的裸格算子范数。

对单臂定义
\[
 \begin{aligned}
 D_\chi(C,D')&=\int(1-\chi_z(v,a)) M_z(C,D')\,dz,\qquad
 b_\chi=\langle D_\chi,G_d\rangle_{\rm HS},\\
 0\le D_\chi&\le G_d,\quad \|D_\chi\|_{\rm HS}^2\le b_\chi,\qquad
 W^2(1-\mu)^2\le C\min\{b_e,\langle D_\chi,G_{1-d}\rangle_{\rm HS}\}.
 \end{aligned}                                                    \tag{NFD69}
\]
最后一式用 NFD60 于第一份桥的 \(1-\chi_+\)。条件均值乘 \(W_h\) 被一次插入 \(e_z\) 的核控制。另用平方不超过自身再反射，第二份桥不作替换。由此即使不要求 \(n_z\le m_z\)，只要 \(R\le e^{t/4}\)，都有
\[
 \boxed{\quad
 \text{或}\quad 2\sqrt{b_e}+k_e\ge W e^{t/4},\qquad
 \text{或}\quad
 \mu\le Ce^{-cU},\quad b_e\ge cW^2,\quad b_\chi\ge cW^2 .
 \quad}                                                          \tag{NFD70}
\]
确实第一项不成立时，NFD64、67–68 使 NFD64 右端指数小。再用 NFD69 及
\(|\langle D_\chi,G_{1-d}\rangle-b_\chi|\le C\sqrt{E b_\chi}\)。在逐点支配的情形，直接用 NFD65，无论第一项的大小都得到第二项。对只读墙的预定选择也是如此，逐墙选不同的低秩表无需为规则的数目付费。若只在部分墙上有低秩，则可在其余墙把表置零。

在第二种情形中，NFD30–32 的截断证明逐字适用于 \(D_\chi\)，因 \(D_\chi\le G_d\) 甚至不需 \(P_+\)。NFD51–53 的谱压缩也适用，故
\[
 \boxed{\begin{gathered}
 \sum_\alpha\min\{2,\langle u_\alpha,D_\chi u_\alpha\rangle\}
                          \ge cW^2,\qquad
 {\cal V}_\chi\subset{\rm ran}\,P_{\rm thin},\qquad
          \dim{\cal V}_\chi\ge cW^2,\\
 \langle z,D_\chi z\rangle\ge c\,W^2 X^{-1}\|z\|^2
                           \quad(z\in{\cal V}_\chi).
 \end{gathered}}                                                 \tag{NFD71}
\]
**这是不需补缝谱假设的物理下端。** 因而若能构造一套本臂表，满足上述秩限，且 \(b_e=o(W^2),\ k_e<\tfrac12 W e^{t/4}\)，即可排除当前分支。受真积分逐点支配时只验 \(b_e=o(W^2)\) 即足。秩总在给本臂墙后、开绝对值之前计算。不能把 \(G_d\) 的物理窗秩直接用作这个秩。NFD71 对每个规则分别给试验子空间，也没有声称不同规则的空间相同。

回到 NS36 的平坦群。给本臂两墙，左列积到右列积是一一置换，端内填充各自均匀。逐点支配迫使表只活在这些配对块上。不同块的行、列支撑均不交，每个非零块至少付一秩，振幅带本地辅助也相同。左列积给本臂墙和纵号后仍均匀，故 \(\mu\le R/q\)。这里取平坦支撑上的质量，零位按支配取零。非阿贝尔大群仍可在普通热号很少时需要很大的本臂秩。没有因 NFD71 就排除 NS36。


### 8.4　一次插入就够的相对平方误差

还有一条不用查 \(k_e\) 的办法。对任何只读本臂的非负函数 \(g_z(v,a)\)，定义
\[
 \begin{gathered}
 D[g]\,(C,D')=\int g_z(v,a) M_z(C,D')\,dz,\qquad
 {\cal T}(g)=\operatorname{Tr}\big(D[g]G_{1-d}\big)
       = Z_{2h} E_{\widehat P} g_+,\\
 b_+={\cal T}((\rho-1)_+^2),\qquad
 b_2={\cal T}((\rho-1)^2).
 \end{gathered}                                                   \tag{NFD72}
\]
\(g_+\) 指在右臂使用 \(g\)，\((\rho-1)_+\) 才指正部。两处臂的普通未归一读数由平移相等。对无界核，迹按上述非负原积分理解。

关键在于保留大框 \(D_{\rm loc}\) 和外侧端对 \(y\)。用整墙定义权重
\[
 \lambda(\mathcal D)=A_\kappa^*(\mathcal D)/W_h(\mathcal D),\qquad
 w=(1+W\lambda)^{-1},\qquad
 E_\Sigma(1/w)=1+\|A_\kappa\|_{\rm HS}^2\le C,\qquad
 E_\Sigma[w g_\pm]\le {\cal T}(g)/W^2 .
 \tag{NFD73}
\]
前式由 NFD60，末式用整墙密度 \(A_\kappa^*W_h/W\) 及 \(\lambda/(1+W\lambda)\le 1/W\)。按 \(\Sigma\) 给足整墙时第一份桥仍为真桥。这个不等式用在无界函数上，无需把两个墙底的比作逐点上控。

由 NFD62 同一原边分隔，给 \(D_{\rm loc},x,y\) 后 \(w\) 的均值只依赖 \(D_{\rm loc},y\)。记为 \(\bar w(y)\)。确实 \(D_{\rm loc}\) 已含外侧切口 \(y\) 之内的全部墙，未给整墙部分都在该切口以外，号也在框外。这使 \(q\bar w\) 只需在有符号表的列上乘 \(\bar w\)，或在振幅列上乘 \(\sqrt{\bar w}\)，原有的 \(R^2\) 上端不变。仍用原真表 \(p\) 和原事件 \({\cal H}\)，逐行用 NFD65 于 \(q\bar w\)。由 \(0<w\le1\)，
\[
 \begin{aligned}
 E_\Sigma[{\bf1}_{\cal H}w\chi_-\chi_+]
      &\le R e^{-t/2}\sqrt{E_\Sigma[w\rho_-\rho_+]},\\
 E_\Sigma[w\rho_-\rho_+]
      &\le\tfrac12 E_\Sigma[w(\rho_-^2+\rho_+^2)]
       \le 2+2b_+/W^2 .
 \end{aligned}                                                    \tag{NFD74}
\]
这里用了 \(\rho^2\le2+2(\rho-1)_+^2\)。用 NFD73 及 Cauchy 去掉第一行左侧的权重，平方损失至多常数，合并 NFD62、66 得
\[
 \boxed{\quad
    \big(\mu^2-Ce^{-cU}\big)_+^4
            \le C R^2 e^{-t}\big(1+b_+/W^2\big).
 \quad}                                                          \tag{NFD75}
\]
具体把 \({\bf1}_{\cal H}\chi_-\chi_+\) 写成乘 \(w^{1/2}\) 和 \(w^{-1/2}\) 的两项之积，第一项的平方用 \((\chi_-\chi_+)^2\le\chi_-\chi_+\)。给整墙后直接重做 NFD62 会丢掉共同实得门槛，故此处只给列乘权，未改高值事件。

于是同一个 \(R\le e^{t/4}\) 下，若 \(b_+\le W^2e^{t/4}\)，则 \(\mu\le Ce^{-cU}\)，NFD69、71 无需任何两次插入假设。若该上端不成立，则单臂正部本身已很大。又 \(W^2(1-\mu)^2\le C{\cal T}((1-\chi)^2)\)，用 NFD60 及给墙的 Jensen 即得。因此对**每张**上述替换表，无需附加条件，
\[
 \boxed{\quad
        b_2\ge c W^2,\qquad
        b_+\le W^2e^{t/4}\ \Longrightarrow\
          \text{NFD71 成立}.
 \quad}                                                          \tag{NFD76}
\]
平方误差在取模之后支付。若允许根据本臂墙在两类中择一，可把规则分别在另一类的选择集上置零。两套子规则的 \(b_+\) 都不增加，\(\mu\) 之和等于原 \(\mu\)。对两套子规则分别用 NFD75 后相加，再对原表用 NFD69 及本段的 Jensen 即得 NFD76。NFD70 的两次插入检验在某些稀有格上可以比 NFD76 的相对平方误差小，两种验法都保留。

### 8.5　一个只需单臂奇异值上端的充分判据

现把 \(z\) 和两端角边合写为 \(\zeta=(z,c,d')\)。所有积分用 NFD22 的原 Haar 底。置
\[
 L_\zeta(v,a)=\int m_\zeta(v',a')G_{1-d}((c,v,v'),(d',a,a'))\,dv'\,da',
 \qquad
 b_2=\int\frac{L_\zeta(v,a)}{m_\zeta(v,a)}
            |m_\zeta(v,a)-n_\zeta(v,a)|^2\,d\zeta\,dv\,da .
 \tag{NFD77}
\]
这是精确权，不另把 \(m_\zeta\) 当作归一行。对任一可测的正有限乘积包络 \(u_\zeta(v)h_\zeta'(a)\ge L_\zeta(v,a)/m_\zeta(v,a)\)，令 \(s_j(\zeta)\) 是
\(\sqrt{u_\zeta(v)}m_\zeta(v,a)\sqrt{h_\zeta'(a)}\) 在原两端 Haar 底上的降序奇异值。取该核逐墙平方可积。则
\[
 \boxed{\qquad
    \int\sum_{j>R}s_j(\zeta)^2\,d\zeta\ \ge\ c W^2,\qquad
                  1\le R\le e^{t/4}.
 \qquad}                                                        \tag{NFD78}
\]
保留前 \(R\) 项，再除去左右乘子，得允许的有符号表 \(F_\zeta\)。用 \(n_\zeta=|F_\zeta|\) 和 \(||F_\zeta|-m_\zeta|\le|F_\zeta-m_\zeta|\) 即证。固定格的原核严格正且连续，故 \(L_\zeta/m_\zeta\) 有正下端，乘子逐墙各有正本质下端，除后分离因子仍可积。可测选择也可避开重根，在两侧用可数稠密简单函数构成秩至多 \(R\) 的表，逐墙取第一张使平方误差在下确界加任意 \(\varepsilon>0\) 内的表，最后送 \(\varepsilon\) 到零。下确界等于奇异值平方尾，由有限秩投影的迹变分即可。

因而只要能对某套包络将该尾和上控到 \(o(W^2)\)，当前分支即被排除。也可直接对 NFD77 的非乘积权作逼近。这里未把整只裸格的奇异值个数当作上端，仍须真证带权尾估计。粗用 \(m_\zeta\) 的全格最小值会重引 UV 发散。NS36 平坦极限在配对块外有零核，NFD77 的除法只在严格正原格上使用，平坦模型用 §8.3 的块支撑检验。

**结论边界。** 已把整墙一项的上端换成仅在物理热窗读的单臂损失，并把补缝要求换成没有裸格谱尾的真条件收缩检验。单臂内积分仍是原 Wilson 积分。NFD70–78 给出单臂替换的必要损失，尚无满足反证条件的原 Wilson 替换。窗内逐列损失能否足够小，以及真补缝谱是否有一致亏损，都未由本稿解决。没有排除全部内室可辨无界支、其余普通无界支，也未证单尺度 32 或指定相物理正隙。

## 九　离线复算

在项目根和本目录分别运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-fold196/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[check.py](./check.py) 只用 Python 标准库和既有 Lean 4.32.0、Mathlib 缓存。有限表与群运算用整数或有理数，超越函数和少量特征值对照容许浮点舍入。[Audit.lean](./Audit.lean) 只核有限和及代数不等式，逐条检查公理并把警告当错。物理历史、连续核分解、谱截断和测度极限仍按正文与引用稿论证。程序不下载、不建库、不写生产数据。

本稿复算覆盖 NFD1–78、22 处相对链接和 132 条 Lean 有限命题。直接枚举 648 个给墙交换平方、72 个 Gram 门槛、1,560 个链区间、15,600 次有符号比较、24 个共轭类及 207 对补墙。另查 756 个保留四端及外列改权的门槛，含 378 个带辅助振幅的例子。24 只拼圆逐墙核对一次与两次插入，24 例均能查出误加转置。18 只带外号的圆另查 NFD58–60、73 的归一。有限表不代替 Wilson 物理估计。
