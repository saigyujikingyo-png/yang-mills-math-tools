# 第 161 轮　两条真实切口的差响应和一只长圆

2026-12-17，式号 SM。四维纯基本表示 \(SU(2)\)，单面 Wilson，概率 Haar。沿用 [RP1–4](../physical-response160/README.md)、[DX1–2、DX48](../physical-defect159/README.md)、[PL4–6](../physical-plane156/README.md) 的原格和真实闭合。

* 用 PL6 中接法不同的那只长圆作归一。得到只在**一只普通圆**上积分的非负量 \(\mathcal L\)，见 SM4、SM11–14。其全尾有界等价于 \(X_nJ_n=O(1)\)，不需预先比较两个时长的热秩。保留 RP 的连续换接时，普通圆上的非负量来自两段有符号条件响应先积分、再取差平方，逐场消掉共同自由能。
* 若上述读数有界，另在等长四条带上查一次两端接法不同的概率。给出平均时长 \(O(\log(n+2))\) 倍的选择。两读数的乘积记作 \(B_n\)。在同表上有 \( \log[K_n(1)/K_n(2)]\le C B_n^{1/4}\)。若 \(B_n\to0\)，则 \(b_{n+5}\le C' B_n^{1/4}\) 于充分晚的层成立，见 SM19–25。
* 另给带抽样前提的估计。每份只须读端口和一对带的次序。若能在给定**两对各自无序的端片**后独立重抽一对带的次序，给定常数倍精度只需 \(O(q^{-1}\log^2(e/q))\) 次独立调用，见 SM26–31。这里 \(q\) 是指定方向接法不同的概率。固定物理层时份数关于 \(V\) 的幂为零。在 \(X_nJ_n=O(1)\) 分支，\(q^{-1}\asymp X_n\)。这一条件抽样前提强于 RP38 所用的整场抽样，未给其真实耗时。
* **只从预定的两只普通圆出发。** SM32–39 用同一批四张片分别隐藏时长标记或配对，两个真实条件方差给出同阶的热费用判据。更短的一种充分条件见 SM40–49。只用两只时间 \(k\) 的普通圆，给定左端后求右端配对的条件亲和度。两个二阶量 \(\Xi\) 有界就能上控 \(XJ\)，另一份非负四次乘积 \(\Theta\to0\) 即可再上控 \(b_{n+5}\)。这两种版本均不需要四种接法的共同平衡起点。
* **未证明**所给四维运行满足这些读数上端，也没有由本页推出无条件质量隙。SM4 中有一个可很大的比值，SM15 改成两个有界均值之比时，仍须按第二个均值的量级做比较。

## 1　原限与上轮复核

沿 [第 100 轮的原表与逐相接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)、[第 102 轮 (2)、(4)–(5)](../../2026-12-14/physical-affine102/README.md) 和 [AC1–2](../physical-arc156/README.md)。\(u_n=2^nu_0\)。先固定任一有限物理前缀、全部辅助形状、误差和整步选择，在充分晚的同史参考外盒上按原轨道加细，再作共同外盒提取，合称 \({\rm orig}\)。最后才让 \(n\) 增长。每层取 \(4\mid k\) 步逼近 \(u_n\)，空间 \((4k,8k,32k)\)，\(V=1024k^3\)，\(\beta\asymp\log k\)。所有谱都用完整 Gauss 空间、全部中心扇区、平移标记及重数，共用同一全无限四体积减法。指定相和回传前提与所引原表相同。下文长时长的选择数随 \(n\) 变，每个有限前缀仍只用有限个形状。

**RP4 的复核。** 依 [DX6–14、DX23–30](../physical-defect159/README.md) 的矩与运色分部。RP20 对电分量先用 \(r_s^{-1/2}\) 共轭，磁分量直接用随机步。三根空间轴均回零付 \(M^{-3/2}\)，直运消去只取一根轴回零再开根付 \(M^{-1/4}\)。故 \(M=b^{2/13}\) 在 RP22 的两项同阶。RP27 中令 \(P=P_t\)，两个 Wick 缩并确为 \(P_{pq}(A^2)_{pq}\) 和 \(A_{pq}^2\)。远对须先按受动边分部取零。写 \(A=P-U,\ A^2=P-2U+W_2\)，在压缩后的迹下
\[
 -3[P][A]+\tfrac34([P][A^2]+[A]^2)
 \quad\longmapsto\quad
 -\tfrac32[P]^2+\tfrac34([P][W_2]+[U]^2).
\]
这里仅在取迹后化简，\([U]^2\preceq[U^2]\)。高段最坏幂 \(7/400+1/64-31/832<-3/800\)。低段 RP30 的符号来自 \(E D_0 f=E\mathcal V f\)，于是 \(2E\mathcal V H+E\mathcal V^2H\) 留下 \(-E Q_d\)。外圈和误差付 \(h_0^{-1}+h_0^{18}/\sqrt l\)。两段都先把 \(f_b-f_b'\) 积分再放进均值误差。RP33 比较的是两套相同标记数的律，主项逐参数抵消，两个剩余方差各用正性及积分上端。第一段只用端点和似然比。未见这几步的严重问题。

**RP12–16。** 对两张普通步中点，\(R_iR_j^*=T^{(i+j)/2-1}\)，所以两次不同的内积分子相同。起端两角相等，终端才有 \(\theta_-=0\)。用球面距离三角不等式，RP11 中 \(\tan\theta_-\le\tan\theta_+\)，故 RP12 第二项至多为四倍速度和的平方。RP14 的 \(R_a W R_a^*=T^{k-1}/\sqrt{Z_k}\)，\(\gamma^2=\operatorname{Tr}NWNW\) 也正确。RP15 只用 \(\|W\|_{\rm op}\le1\)。这两套加权平方没有直接的无权推论。

**RP37–42。** \(P_iD_i=0\) 给 RP35 的对偶上端，\(2\sup x e^{-2sx}=1/(es)\)。最慢的热浴误差 \(12/400-1/30=-1/300\)，乘 \(\log\beta\) 仍够。RP38 要共用同一随机参数，给定它后两场独立。每小段内随机参数的方差贡献至多为 \((|I|\int_I|\Delta'|/N_I)^2\)，用到了各子段的独立性。代入 RP40 确得该份数。RP41 先固定 \(n\) 再用慢增因子。RP42 在 \(v=0\) 的两导数极限为 \(-2,-4/15\)，全部有关单位向量的速度却趋零。下面全程保留对应的分母，也没有从 RP37 推出独立取样。

## 2　四条真实带和两条切口

原一步 \(T=vK_\beta v\) 含点规投影和两端各半磁权，\(Z_i=\operatorname{Tr}T^i\)。令
\[
 a=k/2,\qquad d=16k,\qquad h=a+d,\qquad
 X(t)=\frac{Z_{tk}^2}{Z_{2tk}},\quad X=X(1),\quad
 J=\tfrac12\log(Z_k Z_{32k})-\log Z_h .
 \tag{SM1}
\]
有限格只用所列整步。沿原限加下标 \(n\)。除同一截面的首根不影响 SM1。

两条从左到右的带各长 \(a,d\)，两条从右到左的带也各长 \(a,d\)。在每一端同号配同号记 \(+\)，短长交叉记 \(-\)。先只看整个端口一同改接的情形。对 [RP1](../physical-response160/README.md) 的任一共同标记核 \(C\)，设其有逐点非负分解 \(C=U U^*\)，下节给出实际构造。置
\[
 A=U^*T^{a-1}U,\quad D=U^*T^{d-1}U,\quad
 P=\operatorname{Tr}(A^2)\operatorname{Tr}(D^2),\quad
 Q=(\operatorname{Tr}AD)^2,\quad R=\operatorname{Tr}(A^2D^2).
 \tag{SM2}
\]
接法 \(++,+-,-+,--\) 的质量依次为 \(P,R,R,Q\)，直接顺着每只圆走一遍即可。特别 \(Q/P=r_J\) 恰为 RP1。中间窗只用 \(P\ge Q,R\)，前者是 Hilbert–Schmidt 的 Cauchy，后者用 \(\|AD\|_2\le\|A\|_2\|D\|_2\)。没有交换 \(A,D\)。**只在普通端**，去掉四个相同层因子后有
\[
 P=Z_kZ_{32k},\quad Q=Z_h^2,\quad R=Z_{2h},\qquad
 \boxed{\quad \mathcal L=\frac{P-Q}{R}=X(33/2)(e^{2J}-1).\quad}
 \tag{SM3}
\]
这保留了 [PL6](../physical-plane156/README.md) 的另两格，每份总时间 \(2h\)。也可从一开始就在普通端取 \(A=T^a,\ D=T^d\)，切在实际空间片。下节的连续路则切在标记步的中点。

### 2.1　只从一只圆取外部平均

左、右端的有序片对记为 \(x=(x_1,x_2), y=(y_1,y_2)\)，\(\pi\) 交换两个分量。令
\[
 \begin{aligned}
 f(x,y)&=A(x_1,y_1)D(x_2,y_2),\\
 F_1&=f(x,y),& F_2&=f(x,\pi y),&
 F_3&=f(\pi x,y),&F_4&=f(\pi x,\pi y),\\
 L_+&=F_1+F_4,& L_-&=F_2+F_3,& S&=L_++L_- .
 \end{aligned}
\]
只在本节以 \(L_\pm\) 表这两个和。四片积测度作底，所有 \(F_i\) 逐点正。按反向带的排列，
\(\int F_i^2=P,\ \int F_1F_4=\int F_2F_3=Q\)，其余四对积各为 \(R\)。定义
\[
 \boxed{\quad
 W(x,y)=\frac{(F_1-F_4)^2+(F_2-F_3)^2}{L_+L_-},\qquad
 \frac{P-Q}{R}= E_{F_1F_2/R}\, W .
 \quad} \tag{SM4}
\]
确实 \(W\) 在分别交换 \(x,y\) 下不变，\(F_1F_2\) 对两次交换及其复合作平均变成 \(L_+L_-/4\)。分子的积分是 \(4(P-Q)\)。普通端的底律就是周长 \(33k\) 的**单只普通圆**，四条弧依次长 \(a,a,d,d\)（允许循环改序或反向），不用先知道 \(P,Q,R\)。\(F_i\) 是已积分的开弧核，不能用一次开弧路径的裸权代替。SM4 的被积函数可很大，只有均值在固定物理层有与加细无关的上端。

### 2.2　把原来的两段响应放进同一组端片

用 [DX15–16](../physical-defect159/README.md) 的同一批盒与树路。把两端片规成 \(X',Y'\)，\(h\) 表各点的规作用，\(I_0\) 表仅在盒内边上各放单位四元数的一片。记
\[
 \varphi_r(u,z)=(2/\pi)e^{-|z-ru|^2},\qquad
 \int_{\mathbb R^4}\varphi_r(u,z)\varphi_r(v,z)\,dz
                  =e^{-r^2|u-v|^2/2}.
 \tag{SM5}
\]
每个 \(z\) 取四维 Lebesgue。第一组中点 \(z_e\) 用在所有空间边，第二组 \(w_e\) 只用在内边，两组固定不变。用下列同一张表取 \(U\)，其中 \(\zeta=(z,w)\)，
\[
 \begin{aligned}
 U(X,\zeta)&=v(X)\int dg
 \prod_{e}\varphi_r((gX')_e,z_e)
 \prod_{e\ {\rm 内}}\varphi_l((g I_0)_e,w_e),\\
 (r,l)&=(\sqrt B\sin\theta,\sqrt B\cos\theta),
      \quad 0\le\theta\le\pi/2,\quad B=\beta^{1/12},\\
 (r,l)&=(\sqrt b,0),\qquad \log B\le\log b\le\log\beta .
 \end{aligned}\tag{SM6}
\]
在两份 \(U\) 先积 \(\zeta\)，再用相对规 \(g^{-1}g'\)。第一组给 \(sB E_e\)，第二组给 \((1-s)B E^\circ_e\)，其中 \(s=\sin^2\theta\)。第二段恰给 \(bE_e\)。故 \(UU^*=C\) 是未除 \(c_b\) 的原标记核，第一段起端 \(U=v\otimes\psi\) 秩一，普通端 \(UU^*=c_\beta^{3V}T\)。两份树规可以各自消回点规。若需在普通场中补取中点，给定使用的相对规后另取共同 Haar 规，再按 SM5 两因子的乘积独立取各高斯中点即可。这里的中点位于被改动的步，和 RP8 固定普通步的中点有别。

以 \(\tau\) 分段表示 \(\theta,\log b\)。给定两个中点 \(\xi,\eta\)，在一条 \(j\) 带的实际积分 \(K_j(\xi,\eta)=(U^*T^{j-1}U)(\xi,\eta)\) 中，读两头各一份
\[
 G_\tau(X,\zeta,g)
  =2r'\sum_e [z_e\cdot(gX')_e-r]
    +2l'\sum_{e\ {\rm 内}}[w_e\cdot(g I_0)_e-l].
 \tag{SM7}
\]
撇号是分段导数。两头之和的条件均值记作 \(g_j(\xi,\eta)\)。由 SM5 逐项微分，\(g_j=\partial_\tau\log K_j\)。每个有限格、每组固定中点，紧群积分下导数有界，端点也无根号奇点。在给定 \((x,y)\) 后令
\[
 \begin{aligned}
 \delta_+(x,y)&=\int\big[
   (g_a-g_d)(x_1,y_1)-(g_a-g_d)(x_2,y_2)\big]\,d\tau,\\
 \delta_-(x,y)&=\delta_+(x,\pi y).
 \end{aligned}\tag{SM8}
\]
跨段积分按原方向相加。起端 \(K_a/K_d\) 与两中点无关，故在终端
\[
 \delta_+=\log(F_1/F_4),\qquad
 \delta_-=\log(F_2/F_3),\qquad
 W=\frac{L_+}{L_-}\tanh^2(\delta_+/2)
    +\frac{L_-}{L_+}\tanh^2(\delta_-/2).
 \tag{SM9}
\]
SM7 中的确定项在 SM8 逐参数相消。任一只依带长的乘法常数或两端分别乘同一片函数也消去。只对**同一组实际中点**做四个条件平均。不在中间窗各换一份外部平均。SM4、SM9 给 RP2 两段总差的上端
\[
 \boxed{\quad
 0\le \int\Delta_J\,d\lambda=2J
  =\log(1+\mathcal L/X(33/2))\le \log(1+\mathcal L).
 \quad} \tag{SM10}
\]
它控制两个有符号积分合并后的值，未控制 \(\int|\Delta_J|\) 或中途的最坏窗。用 SM8 时把同一参数处两种长度的响应相减，再在两条内臂相减，积分到终点，最后才作平方。若只想用普通端 SM4，直接用真实空间片亦可，无需生成中间窗。

## 3　为什么长圆给的分母够用

本节只用正谱和至少一份首根。将 \(T\) 除以首根，记其第 \(i\) 根的 \(k\) 次幂为 \(p_i\in[0,1]\)，首项 \(p_1=1\)。置 \(K(t)=\sum_i p_i^t\)，不和 SM7 的开弧核混用。令
\[
 r=K(2)/K(1),\quad r_{32}=K(33)/K(32),\quad
 u=1-r,\qquad
 \mathcal L=\frac{K(1)K(32)-K(33/2)^2}{K(33)} .
\]
对数凸性给 \(0<r\le r_{32}\le1\)，\(X(t)\) 随 \(t\) 非增。确实 \(2\log K(t)-\log K(2t)\) 的导数非正，导数只作正时间的谱计算。因此
\[
 \mathcal L=X\frac r{r_{32}}(1-e^{-2J}),\qquad
 e^{2J}-1\le\mathcal L\le 2XJ .
 \tag{SM11}
\]
还需控制时长一与 \(33/2\) 的热秩比。分子展开为
\[
 \mathcal L K(33)
  =\sum_{i<j}p_i p_j(p_i^{31/2}-p_j^{31/2})^2
 \ \ge\ \sum_i p_i(1-p_i^{31/2})^2
 \ \ge\ K(1)(1-r)^2 .
 \tag{SM12}
\]
最后一步用 \(1-p_i^{31/2}\ge1-p_i\)，按 \(p_i/K(1)\) 作 Jensen。由于 \(K(33)\le K(2)\)，有 \(u^2/r\le\mathcal L\)。解二次式，记 \(U(s)=1+s/2+\sqrt{s+s^2/4}\)，则
\[
 \boxed{\quad
 r^{-1}\le U(\mathcal L),\qquad
 \mathcal L\le 2XJ\le
  U(\mathcal L)(1+\mathcal L)\log(1+\mathcal L).
 \quad}\tag{SM13}
\]
末式由 SM11 及 \(v/(1-e^{-v})\) 非减，在 \(v=\log(1+\mathcal L)\) 代入。零点连续。特别 \(\mathcal L\downarrow0\) 时两端比趋一。

所有式子先在有限格成立。按同一 \({\rm orig}\) 对 SM3 取极限即定义 \(\mathcal L_n\)。只需普通正紧热迹存在、有限，固定物理层有 \(\lim_{\rm orig} E_R W=\mathcal L_n<\infty\)。没有把有限格随机变量的点态极限换入积分。由 SM13
\[
 \begin{aligned}
 \sup_{n\gg1}\mathcal L_n<\infty
   &\quad\Longleftrightarrow\quad X_nJ_n=O(1),\\
 \liminf_n\mathcal L_n=0
   &\quad\Longleftrightarrow\quad \liminf_n X_nJ_n=0 .
 \end{aligned}\tag{SM14}
\]
若两条同时成立，沿 [第 107 轮 §7，(32) 后](../../2026-12-14/physical-mark107/README.md) 的同表换轴、奇标记、移动窗和逐相前提，足以得严格有限初值和 \(\inf_\xi\Delta_\xi>0\)。若只用较早的上游，\(\limsup_n n\mathcal L_n<45/128\) 也由 SM10 和 [第 102 轮 (2)](../../2026-12-14/physical-affine102/README.md) 直接充分。

### 3.1　换成两份有界读数

在四种真实闭合上按原未归一质量共同求和。两对端片各擦掉顺序，记录为 \(\mathcal U\)，每对可取任意可测代表。等价地给每对再加公平随机顺序后，四片底密度为
\[
 \frac{S^2}{4(P+Q+2R)} .
\]
记此律为 \(\nu\)。因为左右交换下 \(\int F_i S=P+Q+2R\)，归一正确。给 \(\mathcal U\) 后，去程和回程各有一条短带和一条长带，短带选哪两片为端点有四种可能。两个方向**条件独立**，各按 \(F_i/S\) 选择，反向先按核对称性倒转。可先有序记录第一对带，另一对按两端接法排列，再把第一对的两个端口同时以各自公平位换名。给定四片后，得到的十六项权正是 \(F_iF_j\)。连续群的相等片是零测集，离散复算中仍保留换名的重数。

令 \(Y_L,Y_R\) 记录第一对带中短带在左、右端各选第一片或第二片，取值 \(+1,-1\)。第二对带同样记 \(\widetilde Y_L,\widetilde Y_R\)。两端接法为 \(\sigma_L=Y_L\widetilde Y_L,\ \sigma_R=Y_R\widetilde Y_R\)。记
\[
 \begin{aligned}
 \alpha=L_+/S,\ \alpha'=L_-/S,\qquad
 t_+&=(F_1-F_4)/L_+,\qquad t_-=(F_2-F_3)/L_-,\\
 m_L&=E[Y_L\mid\mathcal U]=\alpha t_++\alpha't_-,\\
 m_R&=E[Y_R\mid\mathcal U]=\alpha t_+-\alpha't_-,\\
 m=E_\nu m_L^2=E_\nu m_R^2
     &= E_\nu[\alpha^2 t_+^2+(\alpha')^2 t_-^2]
      =\frac{P-Q}{P+Q+2R},\\
 q=\Pr(\sigma_L=+1,\sigma_R=-1)
     &= E_\nu[\alpha\alpha']=\frac R{P+Q+2R},\qquad
 \boxed{\quad\mathcal L=m/q.\quad}
 \end{aligned}\tag{SM15}
\]
这里 \(\alpha'\) 指另一个概率，非导数。均值平方由两次条件独立抽取及左右端对称性得到。\(2\alpha\alpha'\) 是两次所选 \(Y_LY_R\) 不同的条件概率，两种不同接法积分后等重。第二行的 \(m_L^2\) 是**一个方向**的条件均值平方，若把两次选择的乘积再取条件均值平方，会变成四次方。

SM15 不需要对大比值 \(L_+/L_-\) 逐点作界。在 SM6–9 的同一标记步中点还有
\[
 \begin{aligned}
 H_* &= E_\nu\left[
   \alpha^2\min(1,\delta_+^2/4)
       +(\alpha')^2\min(1,\delta_-^2/4)\right],\\
 \mathcal L &\le H_*/q\le \mathcal L/\tanh^2(1).
 \end{aligned}\tag{SM16}
\]
因为 \(\tanh(1)\min(1,|x|)\le|\tanh x|\le\min(1,|x|)\)。这是对同一批真实条件差响应的充分阈值，允许很少的端片有很大响应，按各自的真实 \(\nu\) 计费。不应在 SM8 积分以前截断。固定层时 \(q\) 的原限严格正。沿 \(\mathcal L\le S_0<\infty\) 的任意表，由 SM3、11、13
\[
 q^{-1}=2+\mathcal L+2X(33/2)\asymp_{S_0} X .
 \tag{SM17}
\]
下界可用 \(X(33/2)/X=e^{-2J}r/r_{32}\ge 1/[(1+S_0)U(S_0)]\)。

**变分读法。** 用单向的真实带次序，任意平方可积的 \(\mathcal U\) 函数 \(f\) 满足
\[
  \sup_{E_\nu f^2>0}\frac{(E_\nu Y_L f)^2}{E_\nu f^2}=m .
 \tag{SM18}
\]
由条件平均及 Cauchy 即得，非零时取 \(f=m_L\)。所以只需一种布局下所有此类试函数的左边均被 \(Cq\) 压住。只看某一个猜测器的成绩不能给上端。SM15 与 [PL20](../physical-plane156/README.md) 相容，区别在于此处完整端口取同一种接法、标记核有非负分解，两张切面直接落在分解处，两个方向用同一后验，从而保有等号和另一格的归一。

## 4　同一端口读数给首指数的额外条件

本节在 \(\sup_{n\gg1}\mathcal L_n\le S_0<\infty\) 下工作。由 SM14，具备 [第 107 轮 (3)](../../2026-12-14/physical-mark107/README.md) 的热费用前提，仍保留该处的几何和真谱输入。其中 \(h_n\asymp X_n,\ |h_{n+1}-h_n|\le C\) 给 \(X_n\le C_0(n+1)\)。只在实表上用此增长上端。用 \(p_i=e^{-w_{ni}}\)，\(K(t)=K_n(t)=\sum_i p_i^t\)，沿用 \(r,u\)，另记 \(c_n=-\log r\)。这是本空间的热迹斜率读数，\(b_n=u_n^4P(\infty,u_n,u_n,u_n)\) 是单位立方首指数。

取 \(n\ge1\)，另作一次等长四条带试验。预先取 \(s>1\)，整数 \(M\) 的分布和长度为
\[
 \Pr\{M\ge j\}=j^{-s}\quad(1\le j\le n),\quad M\le n,\qquad
 t_M=1+\lceil M\log(n+2)\rceil .
 \tag{SM19}
\]
四条带各取 \(t_M k/2\) 步。先选 \(M\)，再在该形状上按四个闭合共同归一。用 SM3 的等长版本，两端接法不同的概率及乘积读数为
\[
 \boxed{\quad
 \rho_n=E_M\,\frac1{1+X_n(t_M)},\qquad
 B_n=\mathcal L_n\rho_n .
 \quad} \tag{SM20}
\]
这里 \(E M\le\sum_{j\ge1} j^{-s}<\infty\)。因此平均只用 \(O_s(\log(n+2))\) 倍的时长。最大的 \(M\) 仍为有限前缀预定。每次取裸极限之前已有全部形状，不对 \(n\) 使用一致裸误差。下面证
\[
 \boxed{\qquad c_n\le C B_n^{1/(s+2)} .\qquad}
 \tag{SM21}
\]
特别可以取 \(s=2\)。常数可依 \(S_0,s,C_0\)。不需要预设 \(X_n\) 趋于无穷。

### 4.1　证明

有一个绝对费用的集中式。令 \(J'=\tfrac12\log[K(1)K(3)]-\log K(2)\)，则 \(0\le J'\le J_n\)。对凸函数的中点弦差，保持左端 1，右端从 3 增至 32，导数是右端与中点斜率之差的一半，非负。于是
\[
 \begin{aligned}
 \sum_i p_i(p_i-r)^2
   &=K(1)r^2(e^{2J'}-1)
    \le X_n r^3(e^{2J_n}-1)\\
   &=r^2 r_{32} e^{2J_n}\mathcal L_n
    \le (1+S_0)\mathcal L_n .
 \end{aligned}\tag{SM22}
\]
与 [第 116 轮 S1 §2](../physical-spectra116/RECORDS.md) 的概率方差同源。保留右边 \(\mathcal L_n\) 对 SM21 有用。

若 \(u=0\) 已证。设 \(u>0\)。把 \(p_i>1-u/2\) 的项收进集合 \(\mathcal H\)，每项在 SM22 至少贡献 \(u^2/8\)，故 \(|\mathcal H|\le8(1+S_0)\mathcal L_n/u^2\)。对其余项，
\[
 \sum_{i\notin\mathcal H}p_i^{\,t_M}
 \le K(1)e^{-(t_M-1)u/2}\le C_0(n+1)(n+2)^{-Mu/2}.
\]
若 \(M\ge 2/u\) 则此和为常数阶。对 \(\mathcal H\) 内用 Cauchy，\(K(2t_M)\ge1\)，由 SM12 有 \(\mathcal L_n\ge u^2\)，所以
\[
 X_n(t_M)\le 2|\mathcal H|+2C_0^2
              \le C_1\mathcal L_n/u^2\qquad(M\ge 2/u).
 \tag{SM23}
\]
若 \(\lceil2/u\rceil\le n\)，可用的 \(M\) 总质量至少 \((u/3)^s\)。故 \(B_n\ge c u^{s+2}\)。否则 \(u<2/n\)，直接用 \(X_n(t_M)\le X_n\le C_0(n+1)\)，得到 \(B_n\ge c u^2/(n+1)\ge c' u^{s+2}\)。最后 \(c_n=-\log(1-u)\le u/r\)，用 SM13 即证 SM21。

### 4.2　回到原压强和指定相

若 \(B_n\to0\)，由对数凸且非增得
\[
  0\le 2J_n\le d_n=\log[K_n(1)/K_n(32)]
         \le31c_n\to0 .
 \tag{SM24}
\]
沿 [FLAT (11)–(12) 及其后](../../2026-12-14/physical-affinex103/FLAT.md) 的普通换轴、逐根比较和压强单调前提，先得标准空间首指数 \(a_n=O(1)\)，再有 \(a_n\le C(d_n+J_n)\) 和 \(b_{n+5}\le32^4 a_n/1024\)。所以
\[
 \boxed{\quad
 \sup_{n\gg1}\mathcal L_n<\infty,\quad B_n\to0
 \quad\Longrightarrow\quad
 X_nJ_n=O(1),\quad b_{n+5}\le C B_n^{1/(s+2)}\to0 .
 \quad}\tag{SM25}
\]
再沿 [第 115 轮 L1、L8](../physical-scaling115/CLOSE.md) 的复根比较、纵标记、全相接口等完整前提可得 \(\inf_\xi\Delta_\xi>0\)。反之在该套前提下，若原两项 \(X_nJ_n=O(1),\,b_n\to0\) 已验，L1 给 \(X_n\) 有界和 \(J_n\to0\)，故 SM25 左侧也成立。没有把 L1 的结论预先代入 SM22–23。仅有 SM14 第一行时，SM21 仍成立，未声称 \(B_n\) 随之趋零。

## 5　条件抽样能省哪一笔方差

先只问有限格的 \(\mathcal L\)。普通端可切在真实片上。本节额外假定两种独立平衡调用可用。

1. 从 SM15 的四种接法共同归一的律独立取整场，读两端接法与 \(\mathcal U\)。未给定接法时，需要正确的四个相对权。
2. 给已抽出的 \(\mathcal U\)，按一个方向的一对真带的联合条件律，独立重抽短带左端的次序 \(Y_L\)。只给无序端片，右端次序须连同带内场积分。若直接算得 \(m_L\)，也可据此产生该位。

第一项若只能从四种接法分别归一后取场，则仍缺相对概率。第二项若给定了有序的左右两端，则没有留下要估计的位。RP37 的薄带平衡协方差没有提供这两项。以下计调用数，不计产生一次独立平衡或一次条件独立重抽所需的边数和时间。

直接取 \(\sigma_L\in\{-1,1\}\)，均值 \(m\)，当 \(m\) 与 \(q\) 同阶且很小时，要把标准误差压到 \(q\) 阶，普通样本均值需 \(q^{-2}\) 阶。改为估 \(E_\nu m_L^2\)，可把有用的误差定为固定倍数及任意预定的加性余量。具体地，对 \(0<\epsilon\le1\)，存在非负估计 \(Z_*\)，以至少 \(0.95\) 的概率同时有
\[
 \mathcal L\le Z_*\le C(\mathcal L+\epsilon),\qquad
 E N_{\rm 调用}\le \frac{C}{\epsilon q}
                      \log^2\frac{e}{\epsilon q} .
 \tag{SM26}
\]
其中期望上端无须限于成功事件。它是常数倍证书，不作无偏或任意小乘性误差声明。

**先估稀有格。** 用第一种调用独立试至 \(N_0=256\) 次出现 \(+-\)，总次数记 \(T_0\)。置 \(\delta=\epsilon N_0/T_0\)。几何分布的均值、方差相加给
\[
 E T_0=N_0/q,\qquad
 E T_0^2\le (N_0^2+N_0)/q^2,\qquad
 \Pr\big\{\tfrac23\epsilon q\le\delta\le2\epsilon q\big\}\ge1-4/N_0 .
 \tag{SM27}
\]
用后续独立调用，以下给定 \(\delta\in(0,1]\)。

**按可能的均值平方分层。** 令 \(a_j=2^{-j}\)，\(j=0,\ldots,J_0\)，第一处 \(a_{J_0}\le\delta\) 即停。每次用新 \(\mathcal U\) 和其上的 \(l_j\) 个独立条件位，记
\[
 l_j=\lceil 8a_j^{-1}\log(64/\delta)\rceil,\quad
 I_j={\bf1}_{\{|\bar Y|\ge\sqrt{a_j}\}},\quad
 p_j=E I_j,\qquad A_*=\sum_j a_jp_j .
 \tag{SM28}
\]
给定 \(\mathcal U\) 后 \(\Pr\{|\bar Y-m_L|\ge\sqrt{a_j}/2\}\le\delta/32\)。例如把单个 \(\pm1\) 位的对数矩母函数求两次导数，得倾斜方差至多一，减去均值后积分并取指数上端即得 \(2e^{-l_ja_j/8}\)。若 \(v=m_L^2\le a_j/4\)，事件 \(I_j=1\) 只在该坏集中出现。剩下的尺度权和至多 \(8v\)。若 \(v\ge4\delta\)，最大的 \(a_j\le v/4\) 大于 \(v/8\)，该层除坏集外必报一。于是
\[
 (m-4\delta)/16\le A_*\le8m+\delta/16 .
 \tag{SM29}
\]
每层用 \(N_j=\lceil 128 a_j/\delta\rceil\) 个独立的 \(I_j\) 作样本平均，记加权和为 \(\widehat A\)。跨层独立给
\[
 \operatorname{Var}(\widehat A\mid\delta)\le \delta A_*/128,\qquad
 \Pr\{|\widehat A-A_*|>(A_*+\delta)/2\mid\delta\}\le1/128 .
 \tag{SM30}
\]
好事件上 \(m\le32\widehat A+20\delta,\ \widehat A\le12m+\delta\)。由 SM27 可取
\[
 Z_*=\epsilon(64\widehat A/\delta+40).
 \tag{SM31}
\]
两坏集的概率和小于 \(0.05\)，上端用 \(\delta\ge(2/3)\epsilon q\) 即得。给定 \(\delta\) 时后续调用数至多 \(C\delta^{-1}\log^2(e/\delta)\)。取期望时写 \(Y=qT_0/N_0\)，\(EY=1,\ EY^2\le1+1/N_0\)，再用 \((\log_+Y)^2\le C Y\)，即证 SM26。复制独立批次取中位数可压低单层误报，不能把有限个成功样本当成原限证书。

SM26 是给固定层的份数上端。它没有估计 \(B_n\) 所需的整条后尾，也不把一次抽样当作常数算力。即使只用第一类调用，估 \(m\) 到加性 \(\epsilon q\) 也可用 \(O((\epsilon q)^{-2})\) 份，先用 SM27 取尺度，再用独立的 \(\sigma_L\) 样本均值与方差至多一。与 RP38 所估的两种预置闭合各自的分部函数相比，这里增加了对接法共同平衡的要求。

## 6　只用两只普通圆，不给四个接法的共同抽样器

还可把两项上端都交给**预定闭合的普通圆**。本节固定在普通端，先从时间长 \(k\) 和 \(32k\) 的两只独立普通圆各取一对对径片，合并成先前的 \(x,y\)，律记 \(\mu\)，密度 \(F_1^2/P\)。可用真实空间片，也可如 SM6 在标记步补中点。以下全部随机变量先在有限格定义。

有两种抹去次序的方式。第一种忘记哪一对来自短圆，保留两端配对。第二种保留左端的有序片，忘记右端如何与左端配对。具体地，令
\[
 \tau_4(x,y)=(\pi x,\pi y),\qquad \tau_2(x,y)=(x,\pi y).
\]
对 \(i=4,2\)，记 \(\mathcal O_i=\{(x,y),\tau_i(x,y)\}\)，任取可测代表，用 \(Y_i=\pm1\) 记录真布局在两个候选中的次序。给 \(\mathcal O_i\) 后，按所选代表计算
\[
 \eta_i=E_\mu[Y_i\mid\mathcal O_i]
       =\frac{F_1^2-F_i^2}{F_1^2+F_i^2},\qquad
 M_4=E_\mu\eta_4^2,\quad D_2=E_\mu(1-\eta_2^2),\quad
 \boxed{\quad T_*=\frac{M_4}{D_2}.\quad}
 \tag{SM32}
\]
代表只改变条件均值的符号。第一项是已知两对来自不同时长时，预测哪一对较短所能解释的方差。第二项是两片怎样与已排序的左端配对的剩余条件方差，等于两次独立条件重抽结果不同的概率乘二。于是 \(T_*\le C\) 也可写成
\[
 \sup_f\frac{(E_\mu Y_4 f(\mathcal O_4))^2}{E_\mu[f(\mathcal O_4)^2]}
 \ \le\ C \inf_g E_\mu(Y_2-g(\mathcal O_2))^2 .
 \tag{SM33}
\]
左取所有二阶可积且分母正的 \(f\)，右取所有二阶可积的 \(g\)。两边各由条件平均达到，左项为零时可用任意合格函数。比较的是同一份四片律下两个不同的问题。

### 6.1　较长时间的热秩可以用配错的条件概率代替

对两个候选等权换名，直接积分给
\[
 E_\mu\sqrt{1-\eta_4^2}=Q/P,\qquad
 E_\mu\sqrt{1-\eta_2^2}=R/P=:H,\qquad
 1-Q/P\le M_4\le2(1-Q/P),\quad H^2\le D_2\le H .
 \tag{SM34}
\]
例如把 \(F_1^2\) 换成 \((F_1^2+F_i^2)/2\) 后开根项还原 \(F_1F_i\)。第一种观测的平方为 \(\tanh^2(\delta_+)\)，保留了 SM8 的逐场抵消。若只用 SM34 的 \(H^2\) 下端，在高热秩处会多付一个热秩。下面把它改为一次幂，
\[
 \boxed{\quad
 D_2\ge r^2 e^{-4J} H,\qquad
 \mathcal L\le T_*\le 2r^{-2}e^{4J}\mathcal L .
 \quad} \tag{SM35}
\]
因此有限格上 \(T_*\) 是 \(\mathcal L\) 的上端。在 \(\mathcal L\) 有界的任何列上两者相差至多固定因子，无须对单张片的密度比加一致上端。

证明用共同的正转移。以下只在此处将 \(A,D\) 分别除以 Hilbert–Schmidt 范数，故 \(\|A\|_2=\|D\|_2=1\)。它们是同一个转移的幂各自归一，在 SM6 的普通端用 \(U^*U\) 即可。写
\[
 \pi_A(z)=\int A(z,y)^2\,dy,\qquad
 \pi_D(z)=\int D(z,y)^2\,dy .
\]
独立取 \(x_1,x_2\) 服从 \(\pi_A,\pi_D\)。给定这两片，令 \(f(y)=A(x_1,y)/\sqrt{\pi_A(x_1)}\)，\(g(y)=D(x_2,y)/\sqrt{\pi_D(x_2)}\)。它们为正单位向量。置
\[
 w=\int fg,\qquad b_*=\frac{A(x_1,x_2)}
                              {\sqrt{\pi_A(x_1)\pi_D(x_2)}} .
\]
给两片后，右端两种配对密度为 \(f(y_1)^2g(y_2)^2\) 及其交换，故开根重叠是 \(w^2\)，\(E w^2=H\)。条件 Cauchy 给 \(D_2\ge E w^4\)。另一方面
\[
 E b_*^2=1,\quad E b_*=\langle\sqrt{\pi_A},A\sqrt{\pi_D}\rangle
      \le K(1)^{-1/2},\qquad
 E b_* w=\operatorname{Tr}(A^2D)=\frac{K(17)}{K(1)\sqrt{K(32)}} .
 \tag{SM36}
\]
最后一个时间是 \(2a+d=17k\)。第一项上界用 \(A\) 的最大根，已把原一步首根归一。由 Hölder
\[
 (E b_*w)^4\le(E w^4)(E b_*^{4/3})^3
                    \le (E w^4)(E b_*)^2 E b_*^2.
\]
因此 \(D_2/H\ge K(17)^4/[K(1)^2K(32)K(33)]\)。对数凸性给 \(K(17)/K(33/2)\ge\sqrt r\)，又 \(K(32)\ge K(33)\)，即得 SM35。这里利用了两只普通圆的共同热谱，未把该步移到不对易的中间窗。

### 6.2　等长试验只读重抽的异号率

为了不在长时预设首根相对权，另证一项只用非负核的估计
\[
 \boxed{\quad D_2\ \ge\
       \frac{H}{8\cosh(1)[1+\log(32/H)]} .\quad}
 \tag{SM37}
\]
沿用 SM36 的 \(f,g,w\)。给定 \(x_1,x_2\)，在密度 \(fg/w\) 下记 \(Z=\log(f/g)\)，有 \(E e^{\pm Z}=1/w\)。用该密度独立抽取两次，右端条件方差在两种配对的对称平均下为
\[
  w^2 E\,\frac1{\cosh(Z_1-Z_2)} .
\]
确实令 \(u_1=f(y_1)g(y_2),\,u_2=f(y_2)g(y_1)\)，乘密度后为 \(2u_1^2u_2^2/(u_1^2+u_2^2)\)。区间 \(|Z|\le\log(4/w)\) 至少含一半概率，切成至多 \(1+2\log(4/w)\) 段，每段长度至多一。两次落入同一段的概率至少为 \(1/[4(1+2\log(4/w))]\)，用每段概率的平方和。只保留 \(w^2\ge H/2\) 的 \(x_1,x_2\)，至少留下 \(H/2\) 的二阶矩，便得 SM37。

现设 \(T_n^*=\overline{\lim}_{\rm orig}T_*\)。对 SM19 取 \(s=3/2\)，把普通圆换成两只时间均为 \(t_M k\) 的普通圆，仍只忘记右端配对，读 \(D_2(t_M)\)。定义
\[
 B_n^*=\overline{\lim}_{\rm orig}\left[
                       T_*\, E_M D_2(t_M)\right] .
 \tag{SM38}
\]
这里同一有限前缀先取共同的原限，无须假设每个条件方差单独收敛。
\[
 \boxed{\quad
 \sup_{n\gg1}T_n^*<\infty\quad\Longleftrightarrow\quad X_nJ_n=O(1),
 \qquad
 \sup_{n\gg1}T_n^*<\infty\quad\Longrightarrow\quad
                c_n\le C(B_n^*)^{1/4}.
 \quad} \tag{SM39}
\]
首项由 SM13–14、SM35。等长时 \(H=1/X_n(t_M)\) 在原限成立。SM37 的下端至少为 \(c H^{5/4}\)，因为 \(0<H\le1\)。若 \(\lceil 2/u\rceil\le n\)，由 SM23 和 SM19，
\[
 B_n^*\ge c\mathcal L_n\,u^{3/2}
                 (u^2/\mathcal L_n)^{5/4}
          \ge c' u^4\quad(u>0).
\]
这一步只用 \(\mathcal L_n\) 的统一上端。否则 \(u<2/n\)，用 SM34 的 \(D_2\ge H^2\) 就有 \(B_n^*\gtrsim u^2/(n+1)^2\gtrsim u^4\)。照 SM21 结尾得证。故 \(T_n^*\) 有界且 \(B_n^*\to0\) 也给 SM25 的全部结论，此时 \(b_{n+5}\le C(B_n^*)^{1/4}\)。此版本连额外的一种时长也只用两只各自独立的普通圆，可读同一个配对问题的重抽异号率。

**抽样前提的变化。** 在 SM26–31 中用 \(\mu,\mathcal O_4,Y_4,M_4\) 代替 \(\nu,\mathcal U,Y_L,m\)，用抹去右端配对后两次独立条件抽取异号的事件代替 \(+-\)，其概率是 \(D_2/2\)。最后把 SM31 除二就给 \(T_*\) 的上端。只需两只普通圆的独立平衡起点和给 \(\mathcal O_2,\mathcal O_4\) 后的真条件重抽，无须在四种接法之间平衡。由 SM34–35 及 SM11，在 \(\mathcal L\) 有界时 \(D_2^{-1}\asymp X\)，同样得到固定层对加细一致的调用次数。两种条件重抽都涉及尚未固定的次序，独立抽取给定全部有序端片的桥，不能产生这种条件位。


## 7　只在短圆上做第二种配对试验

本节改用另一组**充分**上端。只需两只时间 \(k\) 的普通圆，左端有序、右端配对未知。将 SM34 的第二个开根量再对左端条件化，得到一个 \([0,1]\) 值函数。用它的二阶矩和四次乘积同时接到 \(XJ\) 与 \(b_n\)。条件化始终在给定左端后按普通律抽右端，成本未包括在 SM26 内。

### 7.1　条件配对的平方根

取一只普通短圆的对径片开根密度 \(A(x,y)=T^{k/2}(x,y)/\sqrt{Z_k}\)，边缘 \(\pi(x)=\int A(x,y)^2dy\)。本节一切片变量的外部积分都对独立的 \(\pi(x)dx\)，算子也在这个概率空间上。设
\[
 F(x,y)=\frac{A(x,y)}{\sqrt{\pi(x)\pi(y)}},\qquad
 W_0=F^2,\qquad
 G(x,y)=E_\mu\!\left[\sqrt{1-\eta_2^2}\mid x_1=x,x_2=y\right]
                  =W_0(x,y)^2 .
 \tag{SM40}
\]
第一处平方用算子复合，最后一处逐点平方。末式来自 SM36 的两份条件密度，\(w=W_0(x,y)\)。因 \(F(x,\cdot)\) 为非负单位向量，\(0\le W_0\le1\)，并有 \(W_0=\sqrt G\) 逐点成立。作为算子，\(W_0\) 酉等价于 \(T^k/Z_k\)，其非负根为 \(\lambda_i=p_i/K(1)\)，和为一。以下的 \(H,\ell,D,V_0\) 只在本节使用，
\[
 \begin{aligned}
 H&=E G=\operatorname{Tr} W_0^2=1/X,\qquad
 \ell(x)=E_y G(x,y),\\
 D&=E[G(1-G)],\qquad S_2=E(\ell-H)^2,\qquad
 \boxed{\quad \Xi=\frac{D}{H^2}+\frac{S_2}{H^3}.\quad}
 \end{aligned}\tag{SM41}
\]
两个加项均非负。第一项查条件配对的亲和度是否集中在两端，第二项查给一张片后平均亲和度的波动。若直接用谱，所需的 [第 116 轮 S1](../physical-spectra116/RECORDS.md) 费用恰为
\[
 V_0=\frac{\operatorname{Tr}W_0^3-H^2}{H^3}
     =\frac{E\sqrt{G_{12}G_{23}G_{31}}-H^2}{H^3}
     =X\sum_i\lambda_i(X\lambda_i-1)^2 .
 \tag{SM42}
\]
其中 \(G_{ij}=G(x_i,x_j)\)。三次热迹与 \(H^2\) 的差可能只有 \(H^3\) 量级。下式直接用 SM41 中的方差和非负读数上控这笔差。

### 7.2　从配对的两个二阶量上控热谱方差

把 \(G\) 也看成对称积分算子，设 \(E_0=W_0-G\)，核非负，\(\|E_0\|_2^2\le D\)，这里二范为 Hilbert–Schmidt 范数。用 SM40 的单位向量距离平方三角估计，
\[
 1-W_0(x,z)\le2[(1-W_0(x,y))+(1-W_0(y,z))].
 \tag{SM43}
\]
为控制算子范数，定义
\[
 \begin{aligned}
 d(x)&=\min(1,H/\ell(x)),\quad
 C_0(x,y)=d(x)G(x,y)d(y),\\
 R_0(x,y)&=W_0(x,y)-C_0(x,y),\qquad
 \boxed{\quad \Theta=E[R_{0,12} R_{0,23} R_{0,34} R_{0,41}]/H^4.\quad}
 \end{aligned}\tag{SM44}
\]
当 \(\ell=0\) 取 \(d=1\)，\(R_{0,ij}=R_0(x_i,x_j)\)。\(C_0\) 的行和至多 \(H\)，用 \(2|f(x)f(y)|\le |f(x)|^2+|f(y)|^2\) 得 \(\|C_0\|_{\rm op}\le H\)。又
\[
 \|G-C_0\|_2^2\le4 E[(1-d)^2\ell]\le4S_2/H,
 \quad \|G\|_{\rm op}\le H+2\sqrt{S_2/H}.
 \tag{SM45}
\]
因为 \(1-d(x)d(y)\le(1-d(x))+(1-d(y))\) 且 \(G^2\le G\) 逐点。四个因子均非负，但未断言 \(R_0\) 半正定。它自伴，四次迹上控算子范数四次方。

下面控制三次迹。先有 \(\operatorname{Tr}G^3\le E\ell^2=H^2+S_2\)，只把三角形的一边用一上控。又令 \(v(x)=E_y[G(x,y)(1-W_0(x,y))]\)，则 \(0\le v\le\ell,\ Ev\le D\)。由 SM43，
\[
 \operatorname{Tr}(G^2 E_0)
 \le 4E(v\ell),\qquad
 E(v\ell)\le HD+\sqrt{S_2\,E(v\ell)},\qquad E(v\ell)\le 2HD+S_2 .
 \tag{SM46}
\]
第一步在第三边用 \(E_0\le1-W_0\)，第二步用 \(v^2\le v\ell\)，最后解不等式。其余两项满足 \(|\operatorname{Tr}(G E_0^2)|\le\|G\|_{\rm op}D\)，\(|\operatorname{Tr} E_0^3|\le D^{3/2}\)。在迹中按循环性展开 \((G+E_0)^3\)，得到
\[
 \boxed{\quad
 0\le V_0\le 27\Xi+7\Xi^{3/2},\qquad
 0\le c=-\log r\le\log(1+\Theta^{1/4}) .
 \quad} \tag{SM47}
\]
确实三次迹减 \(H^2\) 至多
\(13S_2+27HD+6D\sqrt{S_2/H}+D^{3/2}\)。第二项结论用
\(\|W_0\|_{\rm op}/H=1/r\) 及
\(\|R_0\|_{\rm op}/H\le(\operatorname{Tr} R_0^4/H^4)^{1/4}=\Theta^{1/4}\)。SM45 还给 \(\Theta^{1/4}\le3\sqrt\Xi\)，故当 \(\Xi\) 有界时四次条件只要求排除相应的非消失部分。

不经 S1 转引也能回到 \(J\)。按 \(\lambda_i\) 取概率，令 \(Y_i=\lambda_i/H\)，则 \(EY=1\)，\(\operatorname{Var}Y=HV_0\)，而 \(Y_{\max}=1/r\ge1\)。只留一份首根，\(Y_{\max}(Y_{\max}-1)^2\le V_0\)。从而
\[
 e^{2J}-1=\frac{\operatorname{Var}(Y^{31/2})}{(E Y^{31/2})^2}
 \le (31/2)^2(1+\sqrt{V_0})^{29}HV_0 .
 \tag{SM48}
\]
分母用 Jensen，分子用 \(0\le Y\le1+\sqrt{V_0}\) 上的导数界。只取同一有限前缀的原上极限，置 \(\Xi_n^*=\overline{\lim}_{\rm orig}\Xi,\ \Theta_n^*=\overline{\lim}_{\rm orig}\Theta\)，就有
\[
 \boxed{\quad
 \sup_{n\gg1}\Xi_n^*<\infty,\quad\Theta_n^*\to0
 \ \Longrightarrow\
 X_nJ_n=O(1),\qquad b_{n+5}\le C(\Theta_n^*)^{1/4}\to0 .
 \quad} \tag{SM49}
\]
最后沿 SM24–25 的同样前提。只要求第一项时仍得 \(X_nJ_n=O(1)\)，没有断言它是必要条件。SM40–49 既不用未测的真空归一也不用随 \(n\) 增长的额外时长。所需条件亲和度本身仍是困难的物理量。

### 7.3　两项试验的区分

对只含静态标签的对角转移，\(\pi_i=\lambda_i,\ G(i,j)= {\bf1}_{i=j}\)，故 \(\Xi=V_0\)。若一份 \(p_1=1\)，另有 \(N\) 份固定 \(p=z<1\)，则 \(\Xi=O(1)\)，\(\Theta^{1/4}\ge1/r-1\to1/z-1>0\)。若偶数 \(N\) 份权分别以一半重数取 \(\lambda_i=(1\pm N^{-1/2})/N\)，有 \(\Xi=(1-1/N)/(1+1/N)^3\to1\)，但
\[
 \Theta=\sum_i\big[\lambda_i(1-d(i)^2)/H\big]^4=O(N^{-1}).
\]
两例都可在每个固定维数先加任意小的正全一矩阵到对角的一步上，再取正步数，使转移有严格正的逐点核。上式用的是该扰动趋零后的值。它们检查两项读数的区别，没有四轴同史和相回传输入。

## 8　反向检验和适用边界

### 8.1　为什么几种省略会失败

* **分母的热秩时长不可直接认作一。** 取一份首根 \(p_1=1\)，另有 \(N^2\) 份 \(p=N^{-1}\)，则 \(K(1)=N+1,\ K(2)=2,\ K(33)=1+o(1)\)。有 \(\mathcal L\sim N,\ X\sim N^2/2,\ J\sim(\log N)/2\)。这也表明 SM13 的大值上端在幂和对数上都有需要。若只知道有界或趋零，SM13 两个方向才给 SM14。
* **\(\mathcal L\) 有界不保证斜率消失。** 一份首根加 \(N\) 份固定 \(p=z\in(0,1)\)，有 \(\mathcal L=N z(1-z^{31/2})^2/(1+N z^{33})\) 有界而 \(r\to z\)。若 \(N=n\) 且固定 \(M>1/|\log z|\)，SM19 上的 \(K(t_M)\to1\)，故 \(\rho_n\) 有正下端。若只测任意固定时长，\(X(t)\to\infty\) 却使接法不同的概率趋零。此例只在正热谱层次检查，未构成同史的 Wilson 原表。
* **SM4 大比值没有一般二阶控制。** 取正对称矩阵 \(H_\epsilon=\left(\begin{smallmatrix}1&\epsilon\\ \epsilon&z\end{smallmatrix}\right)\)，固定 \(0<z<1,\ 0<\epsilon<\sqrt z\)。取 \(k=4\)，\(A=H_\epsilon^2,D=H_\epsilon^{64}\)，\(x=y=(1,2)\)（按两态编号）。\(F_1,F_4\) 分别趋于 \(z^{64},z^2\)，\(F_2,F_3=\Theta_z(\epsilon^2)\)。因此 \(W=\Theta_z(\epsilon^{-2})\)，该点在 \(F_1F_2/R\) 下有 \(\Theta_z(\epsilon^2)\) 质量。均值有界，二阶矩发散。只留某个固定上限内的 \(W\) 会损失非消失质量。SM15–16 的有界读数须换用所写的外部律。
* **中间窗不套用终端的可交换谱。** 两个不同的正单位向量 \(f,g\)，内积 \(c\in(0,1)\)，令 \(A=ff^*, D=gg^*\)，则 \(Q=c^4<R=c^2\)。SM4 与 SM15 的代数依旧成立，SM11–13 仅对共同普通转移的幂使用。

### 8.2　三个物理对照

* **紧 \(U(1)\) 的 Maxwell 支、三色自由 Maxwell。** 若保有纵轴 \(x\) 上 \(\pm1\) 的一对单横极化振子，\(E=2\pi/x,\ w=t_{\rm ph}E\)。几何级数给
  \[
  X_{\rm pair}(t)=\coth^2(tw/2),\quad
  J_{\rm pair}=\log\!\frac{(1-e^{-33w/2})^2}
                             {(1-e^{-w})(1-e^{-32w})},\qquad
  \mathcal L_{\rm pair}=\coth^2(33w/4)(e^{2J_{\rm pair}}-1).
  \]
  \(x=Y,\ t_{\rm ph}=Y/2\) 时 \(YE=2\pi,\ w=\pi\)，\(J_{\rm pair}\simeq0.04417544\)。固定 \(Y,Z,t_{\rm ph}\) 让 \(x\to\infty\)，有 \(YE\to0,\ X_{\rm pair}(1)\sim4/w^2,\ J_{\rm pair}\to\log(33^2/128)\)，\(\mathcal L_{\rm pair}\) 发散。若固定横宽但用 \(t_{\rm ph}=x/4\)，依然 \(YE\to0\)，却有 \(w=\pi/2\)，\(J_{\rm pair}\simeq0.23304185\)。一色有两份横极化，三色有六份，每个独立因子的 \(X\) 相乘、\(J\) 相加，\(\mathcal L\) 须按 SM3 重新算。固定形状、固定 \(w>0\) 的这几份振子单独就能给 \(\mathcal L>0\) 及长时 \(X(t)\to1\)。完整紧群的平坦角、零模和通量须另计，未假设它们有纯 \(SU(2)\) 的原限。
* **四维 Banks–Zaks 与热边界 \(\mathcal N=4\)。** 若在共形固定点、费米子时间反周期且零模处理相容时，同形放大给固定有限的无量纲热迹，并有不同指数，则严格对数凸性给固定正 \(\mathcal L\)。若另有有限首重数 \(g\)，长时 \(X(t)\to g\)，故 \(B_n\to\mathcal L/(1+g)>0\)。只用这些条件下的谱对照，未把纯规范正核分解用于含物质积分。
* **固定短边的三维 Ising 解禁闭临界。** 固定 \(Z=Z_c\) 且其余三边同比放大，若保有非平凡的临界热表，则可有 \(\mathcal L\) 严格离开零。固定 \(Y,Z_c\) 再先伸长 \(x\) 可能看到有限横宽隙。两种顺序都与本题四轴同比放大分开。本题的 \(b_n\) 回传依赖共同四维表。

## 9　离线复算

从项目根运行

~~~sh
python3 -B math_tools/handoffs/2026-12-15/physical-seam161/check.py
~~~

仅 Python 3 和 NumPy，离线、确定性，不写文件。四元数群小图用两顶点、三条平行边、28 个规轨道，电耦合 \(\beta\)，磁耦合特取 \(\beta/8\) 以保留可见的多个根。分别检查普通转移、四个固定中点构成的非对易小表、四种接法、两份条件次序的逐项求和及两段响应。另查 168 组正谱、60 份精确二项概率、SM32–37 的条件方差和 SM40–48 的对角分裂族及 96 份正核。小表只复算配对、归一、符号和误差方向，不能代替原四维连续群或无界物理层证明。未启动生产采样。
