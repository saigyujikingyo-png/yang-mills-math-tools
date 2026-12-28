# 第 130 轮　双列小窗的首次失败与同一批高权态的整网格检验

本页是[第 126 轮 CV1–25](../physical-cover126/README.md) 所取峰支上的**条件推论**。保留[同一原历史](../../2026-12-14/physical-mark107/README.md)、[普通 S1](../physical-spectra116/RECORDS.md)、完整 Gauss 热表、共同四体积减法、[P1–7、P14 前的加宽及 P24](../physical-wall120/README.md) 和 [C15–17](../physical-coexist118/README.md) 的子列。每个有限物理前缀先定布局，按相容整步加细、扩外盒，再沿物理层取列。原格误差可在该次序内逐前缀取小。以下每个 \(O(X^{-\xi})\) 中的固定正幂允许缩小。

[CT19–20](../physical-cut127/README.md) 已给出空间区间 \([0,\sigma]\) 内的整网格联合信息下界，其证明控制未达标的格室比例。本页重作双样分组，另证**原双列上所有小窗同时通过**的高概率结论。由此在每个保留态的同一份记录上，所有非空子网格都有按格室数计的信息下界，包括单只格室和事后挑出的稀疏子集。每个分数用对应预定子集的条件律。

## 1　结论和记录

空间为 \((4,8,32)\)，\(X\to\infty,\ L=\log X,\ c\ge c_*>0,\ F(T)=2X,\ T\asymp L\)。记峰圆原律为 \(\mu\)，两轴判别为 \(D,C\)，并用
\[
 Q=\mu|_{\{D=1,C=0\}},\qquad Q'=\mu|_{\{D=0,C=1\}},\qquad
 \delta=\mu(D\ne C),\qquad \mathcal P=\mu(\cdot\mid D=1).
\]
两份限制均不归一。由 CV7，\(2Q(1)=\delta+O(X^{-\xi})\)，\(2Q\le(1+O(X^{-\xi}))\mathcal P\)，另一侧同理。两份子律乘二后在
\[
 [0,T/4]\times\mathcal S,\qquad
 \mathcal S=[0,2+2\sigma]\times\mathbb T_8\times\mathbb T_{32}
\]
的联合边缘一范数差为 \(O(X^{-\xi})\)。取 \(\sigma>0\) 固定充分小。只在平台侧携带完整时间标签。

短圆 \(\rho\) 的时间周长为一。\(U\) 在 \([1/2,3/4]\) 的两端按 [W1、§2.1 和 §5.1](../physical-wide119/README.md) 读，预选对空间半移 \(x\mapsto x+2\) 严格不变的版本。\(J_0\) 在 \([0,1/4]\) 用同一读法。写
\[
 p_u=\rho(U=u),\quad q_u=(2Q)(U=u),\quad P_u=\rho(\,\cdot\mid U=u).
\]
\(q\) 只记峰圆的行质量。所有给 \(U\) 的预测概率均在真正的短圆上计算。TV 取概率差一范数之半。

按 [CX88–89](../physical-cone126/TUBES.md) 取
\[
 h=K L^{-1/3},\qquad n=\lfloor1/(16h)\rfloor,\quad
 m=\lfloor\sigma/(4h)\rfloor,\quad N=2nm,\qquad
 z=\sqrt L,\quad b_z=(L-6z)/2 .
\]
\(K\) 固定充分大，满足下述时间分隔和 CX67 的要求。第 \(\ell\) 行的时间段为 \([4(\ell-1)h,(4\ell-2)h]\)，两列各放 \(m\) 个空间段，左端为 \(4(j-1)h\) 和 \(2+4(j-1)h\)，宽 \(2h\)。相应格室记为 \(a=(\ell,\pm,j)\)，集合为 \(\mathcal A\)。保留另两轴的全部原边。对齐时可作有余量的整步调整，半移严格对齐。以 \(Y_a\) 表示整只格室的原场，\(W_a\) 是两面短竖墙，\(E_a\) 是两张时间端片，\(M_a\) 是中片。墙已给出的交线不重计，横跨区间的边按实际支撑保留。粗体指全部格室的联合。

令 \(R_i\) 为 [CV11](../physical-cover126/README.md) 的 \(\mathcal R_i^b\)，在平移后的固定带 \([-1/16,5/16]\) 上取 \(b=3/8\)，再按所需记录投影。原两端权为 \(f_i\)。这给整网格两端各留正余量。记 \(\widehat S_v=e^{-cv}S_v\) 为首根归零的时间核。C17 的有限状态数为 \(r\)，热权为 \(\pi_i=P(1)_{ii}/\operatorname{tr}P(1)\)。有一组态 \(\mathcal I\)，在这些态上一致有
\[
 \boxed{\begin{aligned}
 \sum_{i\in\mathcal I}\pi_i&\ge\delta-o(1),\\
 {\rm TV}\bigl((R_i)_{\mathbf M,\mathbf E},
                  (R_i)_{\mathbf M}\otimes(R_i)_{\mathbf E}\bigr)&=o(1),\\
 R_i\!\left\{\ \forall\varnothing\ne A\subseteq\mathcal A,\quad
 i_{R_i}(M_A:E_A\mid W_A)\ge |A|(L/2-4z)\right\}&=1-o(1),\\
 I_{R_i}(\mathbf M:\mathbf E\mid\mathbf W)&\ge(1/2-o(1))NL .
 \end{aligned}}                                                     \tag{GG1}
\]
这里 \(i_R\) 是点态对数密度比，\(I_R\) 是其期望。第二行的边缘是**真向量边缘**，不含给墙条件。第三行还可同时给 \(W_A\) 和网格内其它格室的全部记录 \(Y_{A^c}\)。把这两种读法中的条件律换成 \(\rho\) 的真实条件律后，相应联合成功事件在 \(\rho\) 下的概率至少 \(\delta-o(1)\)。没有断言短圆的无条件向量也趋于独立。若 \(\delta\to0\)，保留态集合可为空。

## 2　固定宽带、长窗分母和重复的次数

### 2.1　固定宽度也可用两带比较

在 \([0,T/4]\) 内把同型固定宽 \(b\) 的记录放 \(s=O(L)\) 份，均晚于参考读号 \(U\)，彼此及与读号至少相隔一个单位。可以给每份向右补足 \(1/4\) 宽。对 \(b=3/8\) 用上节的短圆位置，\(P_u^b\) 指该带给 \(U\) 的真条件律。则
\[
 {\rm TV}\left(\mathcal L_{\mathcal P}(U,Y^{(1)},\ldots,Y^{(s)}),
       \sum_u p_u\delta_u\otimes(P_u^b)^{\otimes s}\right)
       \le C X^{-\xi}.                                             \tag{GG2}
\]
\(Y^{(j)}\) 可读整带，或只取网格。更一般的固定 \(b\) 用足够长的固定普通参考圆，安放带和读号并保留两处固定正宽补弧，此时右侧用相应的行权与条件表。

为核对这一步，先按 P24 前 §5.1 将 \(\mathcal P\) 在 \([0,T/3]\) 的原场换到 \(T'=T/3+1\) 普通圆。此处只付一次负幂。比较一份记录和 \(U\) 的联合时，保留两个完整带，只改两条空弧。按 CV4，每次换核的绝对积分除去总迹后至多
\[
 C X^{-1}\|S_v-S_{v'}\|_{\rm HS}\|S_{\rm rest}\|_{\rm HS}
      \le C X^{-1}X^{3/8}\sqrt X=C X^{-1/8}.
\]
先缩后伸，余弧有固定正下端，总长至多 \(T'\)（层足够大），正规化误差 \(O(X^{-1/4})\)。本页两空弧都可改为 \(3/16\)。保留带内所有原边和真桥，不对带内场作缩时。

在 \(T'\) 圆上令 \(B_1\) 为含 \(U\) 及前 \(j-1\) 份记录的整带，\(B_2\) 为第 \(j\) 份的整带，必要时补宽至能读一份同型 W1 标签 \(U_j\)。用 [CR9–11](../physical-corner125/README.md) 在 CV4 后的长圆版本，两个端片时距的联合 TV 差为 \(O(X^{-1/8})\)。确实同一单片边缘的对角项相消，非共同质量 \(e\) 只付 \(e\log(Ce^{2cT'}/e)\)，共同部分用 \(F(T'+v-v')/F(T')-1+e\) 及反向同式。因此 \(I(B_1:B_2)\le L+O(LX^{-1/8})\)。只留两条读号带，改两空弧为 \(1/4\)，由刚才的比较和 W1，\(I(U:U_j)\ge L-O(LX^{-1/8})\)（有限字母熵连续性）。链式给
\[
 I(Y^{(<j)}:Y^{(j)}\mid U)\le I(B_1:B_2)-I(U:U_j)
                     \le C L X^{-1/8}.
\]
先在此圆内求和及用 Pinsker，再换每一真实条件边缘。条件表只按标签平均付费，由联合 TV 和标签边缘 TV 之和上控。共 \(O(L)\) 项仍为负幂，得 GG2。下节对增长的重复数只用 \((U,Y^{(j)},Y^{(j')})\) 的两两比较。

### 2.2　CV5 的同态质量与 CV12 的分母

记 \(\beta_*=\max_{j\le r}\beta_j\)，\(P(t)=V_*\operatorname{diag}(e^{-t\beta_j})V_*^\top\)。固定整数 \(d\ge2\)，固定 \(\eta>0,\ 2d\eta<1/5\)。在 CV5 的 \(d\) 个长 \(\eta T\) 窗各取一份 \(b\) 带。写 \(D_i(t)=P(t)_{ii}\)。对固定 \(\eta\)，
\[
 \langle f_i,\widehat S_{\eta T}f_i\rangle
           \longrightarrow D_i(\eta)\ge e^{-\eta\beta_*},\qquad
 \langle f_i,\widehat S_b f_i\rangle\longrightarrow1.              \tag{GG3}
\]
第一式一般要**随后**送 \(\eta\downarrow0\) 才趋一。在实际格步上，C17 的谱向量近似和归零算子收缩给
\[
 \sup_{0\le v\le \eta T}\|(\widehat S_v-I)f_i\|_2
                       \le1-e^{-\eta\beta_*}+o_\eta(1).
\]
把 \(b\) 带两侧的空段去掉时，任一事件的加权核由 \(\widehat S_b\) 逐点支配，故分子改变量不超过该上端的两倍。用 GG3 对分母再收一次，CV12 的 TV 可取 \(3(e^{\eta\beta_*}-1)+o_\eta(1)\)。

在 CV5 的非负有限环中，所有窗端同为 \(i\) 的质量主项为
\[
 w_i=\frac{D_i(1-(2d-1)\eta)D_i(\eta)^{2d-1}}{\operatorname{tr}P(1)}.
\]
一方面，非负矩阵半群展开的全部返回路径包含这项。另一方面 \(D_i(t)\) 是非负权的非增指数和。因此
\[
 \pi_i e^{-(2d-1)\eta\beta_*}\le w_i\le\pi_i,\qquad
 1-\sum_i w_i\le1-e^{-(2d-1)\eta\beta_*}.                         \tag{GG4}
\]
这是 \(d\) 窗 CV5 的丢量主项。替换成 \(b\) 带后，给 \(D=0\) 的真实联合与 \(\sum_i\pi_i R_i^{\otimes d}\) 的 TV 至多
\[
 \Delta_{d,\eta}+o_{d,\eta}(1),\qquad
 \Delta_{d,\eta}=1-e^{-(2d-1)\eta\beta_*}+3d(e^{\eta\beta_*}-1).
                                                                    \tag{GG5}
\]
这里沿用 CV5 对各空弧的 C17 替换。只取同态部分和目标混合的共同质量，故丢量只计一次。后文取 \(d=2k\) 时 GG4 的指数系数是 \(4k-1\)。此 \(k\) 先固定，不取下一节的 \(k_0\asymp L\)。

## 3　一次报告首次失败行号

每个 \((\ell,j)\) 预给最多 \(B\) 份概率密度 \(\Psi(M\mid W)\)。可依层、原格、位置和各个理论态，只读本窗的两墙。\(B\) 固定。两列用完全相同的表平移，允许把两列原先不同的表都放入同一个集合。令
\[
  Z_{a,\Psi}=\log\frac{K_{W_a}(M_a\mid E_a)}{\Psi(M_a\mid W_a)} .
\]
\(K\) 是 CX89 的原内桥。预测密度在真样本上为零时取正无穷。记 \(F_\ell^\pm\) 为本行本列有某个 \(j\)、某份预测使 \(Z_{a,\Psi}<b_z\)，并置
\[
 Y=1_{\{\exists\ell:\ F_\ell^-\cap F_\ell^+\}},\qquad
 B_{\rm bad}=\bigcup_{\ell,\pm} F_\ell^\pm .
\]

### 3.1　先在峰圆上计一次双失败

设 \(N_*=nm^2=O(L)\)。有
\[
 (2Q)(Y=1)\le C_B D_L,\qquad
 D_L=\frac{\log(2+z)}{1+z}+nL^{-4/3}
                      +N_*(e^{-z}+X^{-\xi}) .                   \tag{GG6}
\]
重新核对 [CX90–93](../physical-cone126/TUBES.md) 的**原 \(Q\)** 步骤。对每个 \((\ell,j,j')\) 去掉本行两列所选的两只窗内部，用 \(C_{\ell jj'}\) 表示两段剩余空间弧上的全部原场，包含四面短墙。令 \(\widehat J_\ell,\widehat J'_\ell\) 分别是该行完整中片、早端片的 [CX45](../physical-cone126/TWO_PLANES.md) 读号。按短圆真后验列出
\[
 \{u:\ \rho(\widehat J_\ell=u\mid C_{\ell jj'})>e^z/m_0\},
                   \qquad m_0=X+O(1).
\]
每份至多 \(m_0 e^{-z}\) 个号。两段可见弧各在同一固定大弧 \([0,2+\sigma]\)、\([2,4+\sigma]\) 加整格余量以内。每段两侧都有 \(2h\) 的缝，时间总宽 \(2h\)。[CX67](../physical-cone126/QUANTITATIVE.md) 取空间间距参数 \(h\)，\(a/g=2\)，由 CX79 得单对负幂误差。因 \(\log N_*=O(\log L)=o(z)\)，[CX80](../physical-cone126/FAMILIES.md) 对 \(J_0\) 在 \(Q\) 上统一控制所有名单，费用是 GG6 的首项加 \(O(N_*X^{-\xi})\)。不按窗对重复支付首项。

其余例外事件合在时间 \([0,1/4]\) 上。由 P24 前 §5.1 和 GG2 的换圆比较，\(2Q\) 在该段上受 \(\rho\) 支配至 \(O(X^{-\xi})\) 的加性误差。整段只比较一次。W1 的平移错配和 CX45 给所有行两读号同为 \(J_0\) 的例外至多 \(CnL^{-4/3}\)。对同一对窗，\(C=C_{\ell jj'}\) 与 \(M_{12}\) 可给出 \(\widehat J_\ell\)，与 \(E_{12}\) 可给出 \(\widehat J'_\ell\)。由 CX48
\[
 i_\rho(M_{12}:E_{12}\mid C)
 =-\log\rho(\widehat J_\ell\mid C)
  +\log\rho(\widehat J_\ell\mid C,E_{12})
  +i_\rho(M_{12}:E_{12}\mid C,\widehat J_\ell).
\]
同号时第二项低于 \(-z\) 的质量至多 \(e^{-z}\)，因猜号已由 \(C,E_{12}\) 确定。末项取同样负尾。名单未中给第一项至少 \(\log m_0-z\)，合得 \(L-4z\) 的下端。给 \(C,E_{12}\) 后，两个不交内部真桥精确相乘，故
\[
 Z_{1,\Psi_1}+Z_{2,\Psi_2}-i_\rho(M_{12}:E_{12}\mid C)
      =\log\frac{\rho(M_{12}\mid C)}
                         {\Psi_1(M_1\mid W_1)\Psi_2(M_2\mid W_2)} .
\]
分母给 \(C\) 后归一，负尾再收 \(e^{-z}\)。总负尾费用至多 \((2+B^2)N_*e^{-z}\)。两项和至少 \(L-5z>2b_z\) 排除双失败，得 GG6。这里未把 \(Q\) 的条件分布代入任何一个分子或分母。

### 3.2　平台上只用两两边缘

在 \([0,T/4]\) 取 \(k_0\asymp L\) 份 GG2 的固定宽带。令 \(Y_j\) 为相同双失败指示的平移，\(\bar Y=k_0^{-1}\sum_jY_j\)，\(h_u=P_u(Y=1)\)。按 [P2 后的平移一致性](../physical-wall120/README.md)，每次移动只对 \(D\) 付负幂，\(C\) 对时间平移不变，故
\[
 E_{2Q}\bar Y\le C_B D_L+O(X^{-\xi}) .
\]
此处按平均收费。以下 \(E_{2Q}\) 表示积分，不除以质量。

给 \(U=u\) 的理想重复中，两两独立已给
\[
 E[(h_u-\bar Y)^2\mid u]=h_u(1-h_u)/k_0 .
\]
本段暂写 \(h=h_u\)。当 \(h>0\) 时 \(h\le2y+(h-y)^2/h\)，所以该理想余项均值至多 \(1/k_0\)。\(h=0\) 时余项可取零。为只靠实际两两 TV 误差 \(\epsilon\le C X^{-\xi}\) 传递此式，取 \(0<\tau\le1\) 并用恒等式
\[
 2y+\tau+\frac{(h-y)^2}{h+\tau}-h
                         =\frac{(y+\tau)^2}{h+\tau}\ge0.          \tag{GG7}
\]
余项展开为 \(h^2/(h+\tau)-2h\bar Y/(h+\tau)+\bar Y^2/(h+\tau)\)。三项按单份和两份边缘与理想律比较，分别至多付 \(\epsilon,2\epsilon,\epsilon/\tau\)，因为所有平均系数之和各为一。对非负余项用 \(2Q\le(1+O(X^{-\xi}))\mathcal P\)。于是
\[
 \sum_u q_u h_u
    \le 2E_{2Q}\bar Y+\tau\,2Q(1)
       +(1+O(X^{-\xi}))(1/k_0+4\epsilon/\tau)
    \le C_B D_L+O(k_0^{-1}+X^{-\xi/2})                         \tag{GG8}
\]
取 \(\tau=X^{-\xi/2}\)。这一做法也适用于 CV21 的单个位置。若已有整份理想重复的 TV，可先取 \(2Q\) 与该理想律的共同子律，在其上直接用未正则化的余项。两种方法均未假设给错位事件后仍有独立性。

### 3.3　用一次碰撞把两列合起来

每列仅报 \(J^\pm=\min\{\ell:F_\ell^\pm\}\)，无失败报零。给 \(U\) 后空间半移使两报告同律，记 \(t_{u\ell}=P_u(J^-=\ell)\)，\(a_u=\sum_{\ell=1}^n t_{u\ell}\)。设两报告条件联合与其条件边缘积的 TV 为 \(d_u\)。两整列相距固定正宽，时间包络只占 \([0,1/4]\)，由 [CX31](../physical-cone126/EXTENSION.md) 得 \(\sum p_u d_u=O(X^{-\xi})\)。若用辅助 \(64\) 圆，先按 [CX24–25](../physical-cone126/README.md) 的 \(\phi\) 映回 \(J_0\)，反向众数错率由 \(H(U_{64}\mid\phi(U_{64}))\) 支付，再用 W1 对齐当前 \(U\)。联合 TV 控制改用自身条件边缘积的误差，至多另付两倍。由平台支配及标签边缘比较，对 \(0\le f\le1\) 有 \(\sum q_u f_u\le\sum p_u f_u+O(X^{-\xi})\)。

只比事件 \(\{J^-=J^+>0\}\) 一次。它包含在 \(\{Y=1\}\) 中，因此
\[
 a_u^2\le n\sum_{\ell=1}^n t_{u\ell}^2
        \le n(h_u+d_u),\qquad P_u(B_{\rm bad})\le2a_u .
\]
对 \(q\) 作 Cauchy 并用 GG8，
\[
 \boxed{\quad
 \sum_u q_u P_u(B_{\rm bad})
   \le C_B\sqrt{n(D_L+k_0^{-1}+X^{-\xi/2})}
   =O_B\!\left(L^{-1/12}\sqrt{\log(2+L)}\right)=o(1).
 \quad}                                                            \tag{GG9}
\]
这里 \(nL^{-4/3}=O(L^{-1})\)，\(n\log(2+z)/(1+z)=O(L^{-1/6}\log L)\)。关键是先收全部 \(nm^2\) 对的名单，再付行号碰撞的 \(n\)，两列的空间位置数没有再乘一遍。特别 \(\rho(B_{\rm bad}^c)\ge\delta-o(1)\)。GG9 是对 \(q\) 加权的**短圆**失败概率。

## 4　CV13 的双样分组与完整格室的交换

### 4.1　一次保留同一批列

固定 \(D_0\) 个可测检测 \(T_j\in[-1,1]\)，每个同时读两份完整网格，可以忽略第二份。表可以随原格和层改变，均在抽样前定好。令
\[
 m_j(u)=E_{P_u^{\otimes2}}T_j,\qquad
 n_j(i)=E_{R_i^{\otimes2}}T_j .
\]
有非负表 \(\Gamma\)，行和同时受 \(q,p\) 支配，列和受 \(\pi\) 支配，并且
\[
 \begin{aligned}
 \sum_{u,i}\Gamma(u,i)&\ge
     \delta-\Delta_{2k,\eta}-2D_0/(ks^2)-o_{k,\eta}(1),\\
 \Gamma(u,i)>0&\ \Longrightarrow\
       \max_{j\le D_0}|m_j(u)-n_j(i)|\le2s .
 \end{aligned}                                                   \tag{GG10}
\]
这里 \(s>0,\ k\ge1,\ 4k\eta<1/5\)。用 GG5 的 \(2k\) 窗，把同型固定带放在各窗中央。它们也满足 GG2。只对**互不重叠的 \(k\) 对**取经验均值。

具体地，记整列报告为 \(Z\)，两份理想律为 \(J_{U,Z}=\sum p_u\delta_u\otimes P_u^{\otimes 2k}\) 及 \(H_{i,Z}=\sum\pi_i\delta_i\otimes R_i^{\otimes 2k}\)，均取报告投影。置
\[
 \alpha=(2Q)_{U,Z}\wedge J_{U,Z},\qquad
 \beta=(2Q')_Z\wedge H_Z,\qquad \lambda=\alpha_Z\wedge\beta .
\]
各 \(\wedge\) 取共同底测度下的较小密度。由 CV7、GG2、GG5，\(\lambda(1)\ge\delta-\Delta_{2k,\eta}-o_{k,\eta}(1)\)。在 \(\lambda(dZ)\) 上按 \(\alpha(du\mid Z)H(di\mid Z)\) 补行列。补后两侧边缘分别受 \(J,H\) 支配，且行还受 \(q\) 支配。各侧每个检测的均值偏差超过 \(s\) 的质量至多 \(1/(ks^2)\)。删去两侧的并集便得 GG10。交换掩码和试验集合的选择不用由一份局部场识别态号。取固定小 \(s\)，再选大 \(k\) 和小 \(\eta\)，先做物理层极限，最后对 \(s\downarrow0\) 对角。这使误差全为 \(o(1)\)，未向 C17 索取随 \(L\) 变化的收敛速度。

### 4.2　短圆两种不同的乘积

在单位短圆上，
\[
 \begin{split}
 \sum_u p_u\,{\rm TV}\left((P_u)_{\mathbf Y},
                   \bigotimes_{a\in\mathcal A}(P_u)_{Y_a}\right)
       &\le C X^{-\xi},\\
 \sum_u p_u\,{\rm TV}\left((P_u)_{\mathbf M,\mathbf E},
                   (P_u)_{\mathbf M}\otimes(P_u)_{\mathbf E}\right)
       &\le C X^{-\xi}.
 \end{split}                                                     \tag{GG11}
\]
第一行先在时间上分开 \(n\) 个宽 \(2h\) 的行。可用 CV3 和 P24 前 §5.1 把含 \(U\) 的整个 \([0,3/4]\) 换回短圆，再由联合 TV 换成每个位置的真条件边缘。各行内用 CX67 分开 \(2m\) 只格室。固定一只与其余诸只比较，其余仍装在两侧留缝以外的一条补弧，时间总宽 \(2h\)，每处空间缝至少 \(2h\)。逐只取条件边缘再展开 TV，至多 \(O(N)\) 次负幂。标签比较与 §3.3 相同。第二行另作时间分层。把早、中、晚共 \(3n\) 张片分开，相邻片距至少 \(h\)，故可用 CV3。再把中片组和端片组分别换成自身联合边缘即可。两种比较均按 \(p\) 平均，未对每一标签给一致界。

### 4.3　只需两个检测族

在两份格室报告上，\(\mathsf S_A\) 交换第 \(a\in A\) 的全部原边。设
\[
 \varepsilon_i=\max_{A\subseteq\mathcal A}
     {\rm TV}\bigl((R_i)_{\mathbf Y}^{\otimes2},
                       \mathsf S_A (R_i)_{\mathbf Y}^{\otimes2}\bigr).
\]
每个 \(i\) 选一个最坏掩码 \(A_i\) 和一个实现正差的事件 \(B_i\)。用
\(T_i=1_{B_i}-1_{B_i}\circ\mathsf S_{A_i}\)，其 \(n_i(i)=\varepsilon_i\)。另对 \((\mathbf M,\mathbf E)^{\otimes2}\) 只交换整组 \(\mathbf M\)，每态同样取一个最优事件，记交换 TV 为 \(e_i'\)。投影第一副本即得
\[
 {\rm TV}\bigl((R_i)_{\mathbf M,\mathbf E},
                    (R_i)_{\mathbf M}\otimes(R_i)_{\mathbf E}\bigr)
                                      \le e_i'.                 \tag{GG12}
\]
这些交换只作用于报告空间。由 GG11，平台上的理想乘积对相应交换不变，故全部 \(2r\) 个检测的 \(\sum p_u|m_j(u)|\) 均为 \(O(X^{-\xi})\)。具体而言，若一份记录与相应积律的 TV 为 \(d\)，双份至多 \(2d\)，有界差函数的均值至多 \(4d\)。不按 \(2^N\) 个掩码求并。

### 4.4　从交换到某个乘积律

对每个态，无论最后是否保留，都可以在试验前定一份格室乘积概率 \(D^{(i)}=\bigotimes_a D_a^{(i)}\)，使
\[
 {\rm TV}\bigl((R_i)_{\mathbf Y},D^{(i)}\bigr)
                      \le\sqrt{2\varepsilon_i}.                 \tag{GG13}
\]
这里用 [Jacob Beckey、Fernando Granha Jeronimo 与 Pei Wu，An Optimal Analysis of the Product Test，arXiv:2607.21477v1，推论 1.2](https://arxiv.org/pdf/2607.21477v1#page=4) 的线性上端。原文对有限局部维数给出更精确的曲线。下面直接证明所需形式，也覆盖本页的可分 \(L^2\) 原边空间。[CT6–8](../physical-cut127/README.md) 中另一上端也足够得到趋零。

对 \((R_i)_{\mathbf Y}\) 相对于各格室底 Haar 积的密度开根，得单位向量 \(\psi\)。各格室边集不交。写
\[
 \omega(\psi)=\sup_{\|v_a\|_2=1}
          |\langle\psi,\bigotimes_a v_a\rangle|^2,\qquad
 {\rm PT}(\psi)=\left\|\prod_a\frac{I+\mathsf S_{\{a\}}}{2}
                                      \psi^{\otimes2}\right\|_2^2 .
\]
各射影可交换。展开成等权掩码平均，每项是交换前后双份律的亲和度，至少为共同质量。于是
\[
  1-\varepsilon_i\le{\rm PT}(\psi)\le(1+\omega(\psi))/2 .          \tag{GG14}
\]
为证右侧，单格室等号成立。沿第一格室取 Schmidt 展开
\(\psi=\sum_j\sqrt{\lambda_j}\,e_j\otimes v_j\)，\(\sum_j\lambda_j=1\)。第一格室对称投影后，按第一格室的双指标无序对正交分块。双指标相异 \(j<k\) 的分块平方范数为 \(\lambda_j\lambda_k\)，其余投影收缩。相同 \(j\) 的分块给出 \(\lambda_j^2{\rm PT}(v_j)\)。保留**全部**相同指标，归纳得
\[
 {\rm PT}(\psi)\le\sum_{j<k}\lambda_j\lambda_k+
                 \sum_j\lambda_j^2\frac{1+\omega(v_j)}2
      =\frac{1+\sum_j\lambda_j^2\omega(v_j)}2
      \le\frac{1+\omega(\psi)}2 ,
\]
因为 \(\lambda_j\omega(v_j)\le\omega(\psi)\)。可数展开按二范极限。有限个 Hilbert 单位球的弱紧性给出最优因子，配对函数在球积上由有限简单张量一致逼近，故弱连续。最优值为正，可把各因子归一并取绝对值，因为 \(\psi\ge0\)。以每因子的平方作局部密度，用 \({\rm TV}\le\sqrt{1-\operatorname{Aff}^2}\) 和亲和度平方 \(\operatorname{Aff}^2=\omega(\psi)\)，即得 GG13。

**为何不能用真格室边缘积。** 取 \(N=s^2\)，以 \(1/s\) 的概率全一，否则全零。每个掩码的交换 TV 至多 \(2/s\)，到全零乘积的 TV 为 \(1/s\)。自身边缘积给全零的概率为 \((1-1/s)^{s^2}\to0\)，真联合却给 \(1-1/s\to1\)。再混入 \(s^{-4}\) 的独立公平位即可严格正，结论不变。这个概率反例没有构造 Wilson 场。

## 5　真内桥和联合分母

### 5.1　先固定所有预测，再挑同一批态

用 GG13 中已选定的各局部因子作预测
\[
 \Psi_{i,a}(dm\mid w)=D_a^{(i)}(M_a\in dm\mid W_a=w).
\]
取局部边缘密度之比，墙边缘密度为零处用归一 Haar。对 \((\ell,j)\) 把所有 \(r\) 个态、两个空间位置的 \(\Psi_{i,a}\) 都按局部坐标放入两列共同的候选表。还可加入全部 \(R_i(M_a\mid W_a)\) 和短圆真局部预测。表长至多 \(4r+2\)。候选由理论律事先确定，不读端片。特别 GG9 适用于一个涵盖**整网格所有候选**的失败指示 \(1_{B_{\rm bad}}\)。

在 GG10 同一次放入 §4.3 的 \(2r\) 个检测、这一项失败指示，以及 §5.3 预先定义的短圆事件指示。总数 \(D_0=2r+2\)。若需合并 CV13 的其它固定有限检测，也同时加入。把 GG11–12 中平台均值绝对值偏大的行按 \(p\) 裁掉，把 \(P_u(B_{\rm bad})\) 偏大的行按 \(q\) 裁掉。GG9 与 Markov 使两个阈值都能趋零，合计只丢 \(o(1)\) 的 \(\Gamma\) 质量。按 GG10 的限序，余表每个正项的列均满足
\[
 \varepsilon_i+e'_i+R_i(B_{\rm bad})=o(1).                       \tag{GG15}
\]
取这些列为 \(\mathcal I\)。因列和受 \(\pi\) 支配，所需权重至少为 \(\delta-o(1)\)。因此 GG1 的前两行已经成立。若同时携带 CV2 的薄片中心检验，按 CV10 另删 \(q\) 上的坏行即可。这里保留的是同一张配对表，未把两份各占 \(\delta\) 的集合直接取交。

### 5.2　整网格一次换分母

给 \(\mathbf E,\mathbf W\) 后，在 \(R_i\) 和 \(\rho\) 下都精确有
\[
 \mathcal L(\mathbf M\mid\mathbf E,\mathbf W)
       =\bigotimes_a K_{W_a}(\cdot\mid E_a).                      \tag{GG16}
\]
给完各边界后，每只开内部与其余活动边由 Wilson 基本面分隔。所有格室之间留正空隙，\(f_i\) 只在整带的两个外端，故不改变内部桥。积分外部即得 GG16。只取任意子集并额外给出其它格室记录时同理。

设 \(e_i={\rm TV}((R_i)_{\mathbf Y},D^{(i)})=o(1)\)，\(\Psi_{i,\mathcal A}=\prod_a\Psi_{i,a}\)。投影到 \((\mathbf W,\mathbf M)\)，再把乘积律的墙边缘改为真墙边缘，给出
\[
 E_{(R_i)_{\mathbf W}}{\rm TV}\left(R_i(\mathbf M\mid\mathbf W),
                         \Psi_{i,\mathcal A}(\cdot\mid\mathbf W)\right)
                                                     \le2e_i .
\]
令 \(D_i^{\log}=\log[R_i(\mathbf M\mid\mathbf W)/
                       \Psi_{i,\mathcal A}(\mathbf M\mid\mathbf W)]\)。
对 \(v>0\)，正尾用真律与预测的正差，负尾用负差，故
\[
 R_i\{|D_i^{\log}|>v\}\le
       2e_i\left(\frac1{1-e^{-v}}+\frac1{e^v-1}\right).
                                                                    \tag{GG17}
\]
因此 \(D_i^{\log}=o_{R_i}(1)\)，包括预测密度为零的例外。在分母正的部分由 GG16 得
\(i_{R_i}(\mathbf M:\mathbf E\mid\mathbf W)=\sum_a Z_{a,\Psi_{i,a}}-D_i^{\log}\)。
取 \(v_L\downarrow0\) 使 \(\max_{i\in\mathcal I} e_i=o(v_L)\)，在 GG17 的好集使用恒等式，再用 GG15 即得
\[
 R_i\!\left\{i_{R_i}(\mathbf M:\mathbf E\mid\mathbf W)
                       \ge N b_z-v_L\right\}=1-o(1).                \tag{GG18}
\]
任何真实条件信息密度在 \(-v\) 以下的概率至多 \(e^{-v}\)，故负部均值至多一。取期望得 GG1 末行。这里没有将 TV 收敛直接换成相对熵收敛。

### 5.3　所有非空子网格一起比较

为每个 \(\varnothing\ne A\subseteq\mathcal A\) 取两种条件资料
\[
 V_A^0=W_A,\qquad V_A^1=(W_A,Y_{A^c}),\qquad
 \Psi_{i,A}=\prod_{a\in A}\Psi_{i,a}.
\]
对 \(H=R_i\) 或 \(\rho\) 定义事件
\[
 G_H=\left\{\ \forall A\ne\varnothing,\ j=0,1,\quad
       i_H(M_A:E_A\mid V_A^j)\ \ge\ |A|(L/2-4z)\right\}.          \tag{GG19}
\]
\(G_\rho\) 只用预定短圆表和报告，故可在 GG10 前定好。使用同一份 \(D^{(i)}\) 比较所有分母。其给 \(V_A^j\) 的 \(M_A\) 条件律都是 \(\Psi_{i,A}\)，所以
\[
 E_{D^{(i)}}\frac{H(M_A\mid V_A^j)}{\Psi_{i,A}(M_A\mid W_A)}
      \le1.
\]
确实，给定 \(V_A^j\) 后，左端的条件均值为真条件密度在 \(\Psi_{i,A}>0\) 上的积分。真条件密度在条件零集上也选概率密度版本。于是对两种 \(H\)、两种 \(j\)，比值至少一次超过 \(e^{|A|z}\) 的并集在 \(D^{(i)}\) 下的概率至多
\[
 4\sum_{s=1}^N\binom Ns e^{-sz}
           =4\big((1+e^{-z})^N-1\big)=o(1).                     \tag{GG20}
\]
把**整个并集**换回 \(R_i\) 只付一次 \(e_i\)。分母为零的点可统一列为坏点，它们在 \(D^{(i)}\) 下为零。由 GG15–16，各集合的分子都是真内桥之积，所有局部项同时至少 \(b_z\)，故
\[
 R_i(G_{R_i}\cap G_\rho)=1-o(1)\qquad(i\in\mathcal I).
\]
这给出 GG1 第三行。GG10 还有 \(G_\rho\) 这一检测，故余表每个正项的 \(P_u(G_\rho)=1-o(1)\)。按行和 \(\le p\) 求和，\(\rho(G_\rho)\ge\delta-o(1)\)。不必逐态累加不同的短圆例外。若仅在样本上事后选择 \(A\)，上述同时事件仍适用。再把所选编号作为额外条件会改变各密度比，未作这种替换。

### 5.4　只给网格内其余记录的任意汇总

取预定的 \(A\ne\varnothing\)，允许逐层、逐态改变。无论是 \(H=R_i\) 还是 \(H=\rho\)，只要 \(F_A\) 是 \(W_A,Y_{A^c}\) 的可测函数，GG16 都给出
\(M_A\perp Y_{A^c}\mid E_A,W_A,F_A\)。按两个次序展开 \(I_H(M_A:E_A,Y_{A^c}\mid W_A,F_A)\) 可得
\[
 \begin{aligned}
 I_H(M_A:E_A\mid W_A,F_A)
 &= I_H(M_A:Y_{A^c}\mid W_A,F_A)\\
 &\quad+ I_H(M_A:E_A\mid W_A,Y_{A^c}).
 \end{aligned}                                                       \tag{GG21}
\]
于是 GG19 加上真信息密度负部均值至多一，给出
\[
 \frac{I_H(M_A:E_A\mid W_A,F_A)}{|A|L}
       \ \ge\
       \begin{cases}
          1/2-o(1),& H=R_i,\ i\in\mathcal I,\\
          \delta/2-o(1),& H=\rho .
       \end{cases}                                                   \tag{GG22}
\]
误差对 \(A,F_A\) 一致。这里的任意汇总只在互信息层面断言，依赖 GG16 的真条件独立性。\(Y_{A^c}\) 只包括同一网格的其余格室，不含格室间的空隙或整个外部场。

### 5.5　从标签加权律回到两份真实错位子律

这里补充 GG9 与原 \(2Q\) 的区别。只对固定时间区间 \([0,1/4]\) 内的整网格，
\[
 {\rm TV}\left((2Q)_{U,\mathbf Y},\
     \sum_u q_u\delta_u\otimes (P_u)_{\mathbf Y}\right)
       \le C L^{-1/2}.                                            \tag{GG23}
\]
两侧质量相等，TV 仍取一范数之半。这是 [CT9](../physical-cut127/README.md) 平台侧在本布局中的定量式。取任意 \(0\le f(U,\mathbf Y)\le1\)，令 \(g(u)=E_{P_u}f(u,\mathbf Y)\)。按 §3.2 取 \(k_0\asymp L\) 份平移，具体可右移 \(2j\)，\(1\le j\le\lfloor(T/4-1)/2\rfloor\)。先将 \(f\) 的两项输入同时平移，按 P2 后的判别一致性只付 \(O(X^{-\xi})\)。再把平移后的读号换回 \(U\)，按 P24 前 §5.1 同样只付负幂。故以 \(\bar f=k_0^{-1}\sum_j f(U,\mathbf Y^{(j)})\) 替代 \(f\) 的 \(2Q\) 积分，误差仍为负幂。按 GG2 的两两边缘
\[
 E_{\mathcal P}|\bar f-g(U)|^2\le1/(4k_0)+O(X^{-\xi}).
\]
由平台支配，\(E_{2Q}|\bar f-g(U)|=O(L^{-1/2})\)。最后对 \(f\) 取上确界。这里不要求给错位标签后独立。

GG9、GG23 和 CV7 因而给两份实际子律上的 \(B_{\rm bad}\) 质量均为 \(O(L^{-1/12}\sqrt{\log(2+L)})\)。又因余表的行和受 \(q\) 支配且仅少 \(o(1)\) 质量，§5.3 的 \(P_u(G_\rho)\) 结论还给
\[
 (2Q)(G_\rho^c)+(2Q')(G_\rho^c)=o(1).                             \tag{GG24}
\]
两式的事件都只读公共矩形。

甚至可以给出错位子律**自身**的条件分数。取 \(\lambda=2Q\) 或 \(2Q'\) 在网格上的投影，\(\lambda(1)>0\) 时写 \(\nu=\lambda/\lambda(1)\)，零质量时下式左侧为零。则
\[
 \lambda\!\left\{\exists A\ne\varnothing,\ j=0,1,\quad
       i_\nu(M_A:E_A\mid V_A^j)< |A|(L/2-6z)\right\}=o(1).         \tag{GG25}
\]
在有限原格，短圆的原边密度严格正，\(\lambda\) 的这些投影对对应短圆投影绝对连续。定量上，\(\lambda\) 在网格上受 \(\rho\) 支配至 \(O(X^{-\xi})\) 的加性误差，第一侧由平台换圆，第二侧再用 CV7。给定 \(A,j\)，令 \(V=V_A^j\)。两分数之差是
\[
 i_\nu-i_\rho
   =\log\frac{\nu(M_A\mid E_A,V)}{\rho(M_A\mid E_A,V)}
     -\log\frac{\nu(M_A\mid V)}{\rho(M_A\mid V)} .
\]
第一项低于 \(-|A|z\) 的概率在 \(\nu\) 下至多 \(e^{-|A|z}\)。第二个对数高于 \(|A|z\) 的概率在 \(\rho\) 下至多 \(e^{-|A|z}\)。分别如 GG20 先求并，前者乘 \(\lambda(1)\)，后者整份用一次支配，再用 GG24。只在 \(\liminf\delta>0\) 时才由 GG25 推出这两份归一律各自的成功概率趋一。此步未在错位子律上假定 GG16，亦不把 GG12 的无条件 TV 结论移给错位混合。

**正向衔接和否证门槛。** 若每个高权态都能找到一份 GG22 允许的 \(A,F_A\)，使该比值低于 \(1/2\) 并留固定余量，即排除此列上的持续正错位。也可把 GG18 接入 [CT24–25](../physical-cut127/README.md) 的有符号低秩检验。仍须从原作用给出相反上端。本页没有证明普通 S1、排除其它峰支或推出四维质量隙。

## 6　复算

从项目根运行

    python3 -I -B math_tools/handoffs/2026-12-15/physical-grid130/check.py

只用 Python 标准库，输入在脚本内确定。全部核查采用整数和有理数，输出各组计数，不写文件。复算覆盖以下项目。

* 72 个 GG3–5 的同态权重，45 张首败表，含 5 个 \(n\) 因子取等例。33 组重复试验中有 4 组显式两两独立且联合不独立的对照。
* GG10 的 9 张共同质量表，每张穷举 256 份完整报告。另对 256 对打分作精确卷积，检验小于一的偏差上端。
* 72 个根密度张量的 1,080 个交换掩码，逐一核对投影、亲和度和 TV。另有 20 份严格正的真边缘积反例。
* 8 个有限真桥模型的 104 组子集和条件组合，共 260,896 个表项，包括 GG21 的链式比较。另对会改变条件桥的筛选检验 GG25，用 9 和 16 两个似然比阈值，共 44 组、15,136 个表项。阈值 9 时每种尺寸都有真实的分数下降事件。

有限表只核查概率步骤，不代替上游谱极限、原 Wilson 估计或渐近证明。外部乘积态检验的出处和使用范围见 §4.4。
