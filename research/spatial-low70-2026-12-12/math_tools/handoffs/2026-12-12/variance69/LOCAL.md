# 逐边谱的局部极限与投影损失

按 [CASIMIR (35)–(41)](CASIMIR.md) 的极限。任一固定空间边集 \(J\) 作为无限三维格中的模板，假设删去它后空间图仍连通。记 \(m=|J|\)，\(Q_J\) 为 (35) 的正定压缩。李代数用给定度量的 Lebesgue 体积，概率 Haar 在单位元指数坐标中的密度记为 \(j_G\)。仍用 \(h=\beta^{-d/2}\)。

## 1　固定联合标号的 Fourier 反演

取独立 Haar 元 \(H_e\)。在一条电缝的指定面上插入独立共轭的左移，记
\[
 \begin{split}
 F_\beta(\boldsymbol g)
 &=E_{{\rm W},H}\exp\left\{\beta\sum_{e\in J}
     [s(U_{p_e})-s(H_e g_e H_e^{-1}U_{p_e})]\right\}\\
 &=\sum_{\boldsymbol j}\nu_n(\boldsymbol j)
                  \prod_{e\in J}\chi_{j_e}(g_e)/d_{j_e}.
 \end{split}                                                       \tag{42}
\]
第二行按一缝卷积展开，逐个 \(H_e\) 用 Schur 引理即可，\(\nu_n\) 指 \(J\) 的联合边缘。若电面选反向，可把对应 \(g_e\) 取逆，同时按该取向记 (35)。本页固定每一边的卷积方向使 (42) 成立。

下列两个界对固定模板一致，\(C,c>0\) 可依赖模板，
\[
 \begin{split}
  0<F_\beta(\boldsymbol g)&\le C e^{-c\beta\sum_e s(g_e)},\\
  \nu_n(\boldsymbol j)&\le C h^m\prod_e d_{j_e}^2
                       e^{-c\sum_e\sqrt{\mathcal C_{j_e}/\beta}} .
 \end{split}                                                       \tag{43}
\]
事实上删边后每根都可用一条固定的余图路径重接。将上下两份路径与原边组成的圈填入有限个面，得 [TRANSFER (4)](TRANSFER.md) 的某个有限 \(A\)。取 \(\delta>0\) 充分小使 \((1+\delta)A/(1+A)<1\)，由 (3) 有
\(E_{\rm W}\exp[(1+\delta)\beta\sum_{e\in J}s(U_{p_e})]\le C\)。
弦距给 \(s(gU)\ge (\delta/2)s(g)-\delta s(U)\)，减小 \(\delta\) 至不超过 1 即可用。由此得第一式。

为得第二式，把 (42) 分子各带移位的 \(k_\beta\) 换成 [SIEVE (25)](SIEVE.md) 的 \(l_r\)，\(r=\beta^{-1/2}\)。新函数绝对值受第一式右端乘 \(e^{m\beta c(r)}\) 控制，后因子有界。Fourier 系数相应乘上 \(\prod_e a_{j_e}(r)\)。以 \(\prod_e\overline{\chi_{j_e}}/d_{j_e}\) 作 Haar 积分，取绝对值，用 (1)、(25) 即得 (43)。此估计对所有标号成立，没有令它们先固定。

对固定李向量 \(u_e\)，(39) 给
\[
 F_\beta(\exp(\boldsymbol u/\sqrt\beta))
 \ \longrightarrow\
 G_Q(\boldsymbol u)=E_H \exp\left[
    -\frac12\sum_{e,f}(Q_J)_{ef}
         \langle\operatorname{Ad}_{H_e}u_e,\operatorname{Ad}_{H_f}u_f\rangle
               \right].                                            \tag{44}
\]
因 \(H_e\) 独立，可先把各面分别送到共同根。位移项的一阶为
\(-\langle\operatorname{Ad}_{H_e}u_e,F_{p_e}\rangle\)，二阶为
\(-|u_e|^2/2+o_P(1)\)。在有界 \(u\) 上指数由固定常数乘
\(\exp(C\sum_e\sqrt{\beta s(U_{p_e})})\) 控制，(3) 给一致可积性。故可用局部曲率联合极限。用 (43) 在单位元小邻域缩放积分，补集指数小，得
\[
 { \nu_n(\boldsymbol j)\over h^m\prod_e d_{j_e}^2}
 =j_G^m\!\int_{\mathfrak g^m} G_Q(\boldsymbol u)
      \prod_{e\in J}
        {\overline{\chi_{j_e}(\exp(u_e/\sqrt\beta))}\over d_{j_e}}
              \,d\boldsymbol u+o(1).                               \tag{45}
\]
绝对误差对全部标号一致，因为归一角色有界于一。这里 \(G_Q\) 可积，由 \(Q_J>0\) 也可直接看出。若有限个固定模板彼此远移而各自删边后连通，仍可各用原绕路和同一常数，(44)–(45) 中的 \(Q\) 改为相应块对角阵。

全平凡标号时，独立正交旋转不改变高斯积分。因此
\[
 u_n(J)=(1+o(1))\,h^m
      \,[j_G(2\pi)^{d/2}]^m(\det Q_J)^{-d/2}.                        \tag{46}
\]
若 \(J\) 是森林，这也是 [CUT (8)](CUT.md) 的电表最大本征值。删边后不连通时，(43) 所用的绕路可能不存在，行列式也为零，不应照套 (46)。例如一个顶点的全部六根边虽成森林，但少一条 Gauss 方向。

## 2　基本 \(SU(2)\) 的径向质量函数

此时 \(d=3,\ j_G=1/(2\pi^2)\)。令 \(x_e=(j_e+1)/\sqrt\beta\)，取 \(\omega_e\) 为独立均匀单位三维方向。记
\[
 f_Q(x)=\frac{(4\pi)^m\prod_e x_e^2}
               {(2\pi)^{3m/2}(\det Q_J)^{3/2}}\,
 E_\omega\exp\left[-\tfrac12\sum_{e,f}
        (Q_J^{-1})_{ef} x_e x_f\langle\omega_e,\omega_f\rangle\right].
\]
则
\[
       \sup_{\boldsymbol j}\left|
        \beta^{m/2}\nu_n(\boldsymbol j)-f_Q(x)\right|\to0 .           \tag{47}
\]
在有界 \(x\) 上，(45) 中的归一角色为
\(\operatorname{sinc}(x_e |u_e|)\) 乘
\((|u_e|/\sqrt\beta)/\sin(|u_e|/\sqrt\beta)\)，在固定 \(u\) 的紧集上后一因子趋一。其余部分按 (43) 及角色绝对值控制。将 sinc 写成单位球方向的平面波均值，(44) 的正交旋转可吸收进这些方向，作欧氏高斯反演，得 \(f_Q\)。对无界的 \(x\) 用 (43) 后的指数尾即可。式 (47) 的一个网格点代表每轴宽度 \(1/\sqrt\beta\)，没有用半整数自旋作网格。单边有
\[
 \sqrt\beta\,\nu_n(j)=\frac4{\sqrt\pi}x^2e^{-x^2}+o(1),\qquad
  \|\rho^E_{\{e\},n}\|=(4/\sqrt\pi+o(1))\beta^{-3/2}.
\]

## 3　任意紧群的单边态

令 \(\kappa_G=j_G(4\pi)^{d/2}\)。电表在一根边上恰有两端独立左右规变不变性，故在 \(j\) 等型空间是标量 \(p_{j,\beta}=\nu_n(j)/d_j^2\)，重数 \(d_j^2\)。有
\[
 \sup_j\left|h^{-1}p_{j,\beta}-\kappa_G e^{-\mathcal C_j/\beta}\right|
       \to0,\qquad
 \left\|\rho^E_{\{e\},n}-
       \frac{e^{\Delta_G/\beta}}{\operatorname{Tr}e^{\Delta_G/\beta}}\right\|_1
       \to0.                                                       \tag{48}
\]
这里下标 1 是迹范数。说明其中的常数和频率一致性。在 (45) 用 \(Q_{ee}=1/2\)，积分归一后变为 \(Z\sim N(0,2I_d)\) 下的
\(E\operatorname{Tr}\exp(dj(Z)/\sqrt\beta)/d_j\) 的共轭。对 \(\mathcal C_j\le R^2\beta\)，可用 \(e^{R|Z|}\) 逐阶展开。奇次项为零，偶次 \(2k\) 用高斯配对，每个收缩有系数二。在乘积中把一对同指标移到一起时，归一生成元的交换子为 \(dj([X_a,X_b])/\beta\)，算子范数 \(O_R(\beta^{-1/2})\)。固定阶可逐对交换，每次相邻同指标求和得 \(-\mathcal C_j/\beta\)。主项故为
\(2^k(2k-1)!!(-\mathcal C_j/\beta)^k/(2k)!\)。求和得到所写指数，对该频带一致。外带用 (43) 令 \(R\to\infty\)。再用 [SIEVE (32)](SIEVE.md) 的秩上端及 (43)，可在迹范数中先去外带。得到
\(h\operatorname{Tr}e^{\Delta_G/\beta}\to1/\kappa_G\)，也得到 (48)。对有限个彼此远移的边，端点最终互异，在各根的左右作用下同时分块。用 (43)–(45) 的独立极限同法得各边热核的张量积，误差在迹范数中趋零。

这些式子还确定单边的各阶熵。对固定 \(a>0,\ a\ne1\)，
\[
  \operatorname{Tr}(\rho^E_{\{e\},n})^a
      =(1+o(1))(\kappa_G h)^{a-1}a^{-d/2}.
\]
\(a=1\) 的 von Neumann 熵为
\((d/2)\log\beta-\log\kappa_G+d/2+o(1)\)。
确实，在每个固定的有界频带，(36) 和 (48) 给
\[
 h\sum_{\sqrt{\mathcal C_j}\le R\sqrt\beta}d_j^2
       \ \longrightarrow\
      {E[e^{|Y_e|^2}\mathbf1_{\{|Y_e|\le R\}}]\over\kappa_G}
       ={\operatorname{vol}(\mathbb B^d_R)\over j_G(2\pi)^d}.        \tag{49}
\]
因此对 \(p_{j,\beta}/h\) 的幂函数和 \(x\log x\) 可按该极限密度积分。余带由 (32)、(43) 及 \(|x\log x|\le C_a x^a\) 在 \(0<x<1\) 对任意固定 \(0<a<1\) 成立而一致消失。得到两式。

## 4　任何给定常数倍的逐边维数都不足以保留整缝质量

对一根边和任意秩上限 \(D_\beta h\to A<\infty\)，有
\[
 \max_{\operatorname{rank}P\le D_\beta}
           \operatorname{Tr}P\rho^E_{\{e\},n}
   \ \longrightarrow\
          \Pr(|Y_e|\le R_A)<1,\qquad
  \operatorname{vol}(\mathbb B^d_{R_A})=A\,j_G(2\pi)^d .             \tag{50}
\]
这是用 (48) 将最大化转给单边热核，后者取最小 Casimir 起的谱子空间。(49) 以 \(R_A\pm\epsilon\) 两带夹逼后令 \(\epsilon\downarrow0\)，零秩比例时只需上端。由 \(Y_e\) 径向无原子，不必处理截止点的简并比例。

设在数目趋于无穷的一批不同链接上，各自选任意事先指定的正交投影 \(P_e\)，每个秩都不超过某一固定 \(A\beta^{d/2}\)。不同链接可用不同的基或不同的保留规则。则
\[
              \operatorname{Tr}\rho^E_n\prod_e P_e\to0 .             \tag{51}
\]
实际上这些投影彼此对易，可在真实电表态中同时测量。拒绝比例的均值由 (50) 有严格正下限，方差趋零，因为任意两根相隔趋于无穷的链接之二边约化态由 (48) 后的结论在迹范数中趋于乘积。这一误差对任意投影一致。固定距离内的边对只占趋零比例。于是同时通过的概率趋零。

特别地，直接保留每根边的所有 \(\sqrt{\mathcal C_j}\le C\sqrt\beta\) 标签，对于任意固定 \(C\) 也有 (51)。这比 [SIEVE (34)](SIEVE.md) 的 \(o(\sqrt\beta)\) 限制更强。由 (31)，即使先精确地把时间传播到 \(\ell\) 步，再在段端点使用这样的投影，所保留的普通热迹比仍趋零。只用总量限制、允许不同边互补时，(29)、(41) 给另一个尺度。这些判别不约束任意自适应的全局变基或扣去已知真空的相对量。
