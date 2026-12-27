# 若真能从受限图读出原号，极慢支必须再慢多少

本页不先选正失配支。[CT15](MESH.md) 的费用对测试时长 \(s\) 只有一次幂。用这一点把受限可读性换成一份更小的实谱上端，再在同一批原号上同时计原扩散和任意次序的逐边热浴。下面另证明一个不要求任何标签的低带条件熵不等式。

## 1　时间与同批方向

仍是 [CF1](../physical-clock160/README.md) 的实际 \(A,A'\)，不作轴置换。记 \(\iota_j=\mathbf1_{\{A=j\}},\ \mathsf A e_j=\iota_j/\sqrt{p_j}\)。设受限图记录 \(\mathcal G\) 满足
\[
      \ell_{\mathcal G}=\sum_j\|(1-\Pi_{\mathcal G})\iota_j\|^2
                                              \le C/X .             \tag{CT37}
\]
这是假设。若有任意从图恢复原号的算法，错号率至多 \(C/X\)，则由投影最优性有 CT37，常数至多加倍。若还有 CT1 的自适应后缀，按 CT10 可先去掉，只需 \(\varepsilon^2=O(1/X)\)。

取 [CT32](LAYERS.md) 的截断表，假定 \(\mathcal R\to\infty\)，或核心为空且 \(h=1,\ \mathcal R^{-1}=0\)。以 [CT13–14](MESH.md) 给出 \(B_{Z_*}(h)\) 的任一预定上端 \(b_*\)。设 \(D_*\ge1\) 满足
\[
                    D_*(\mathcal R^{-1}+b_*)\le C .
\]
固定图上每个 \(s\) 都用同一 \(h\)。对全部 \(s>0\)，
\[
 \boxed{\quad p_s=\Pr(A(U_s)\ne A(U_0))
             \le C\left(\frac1X+\frac{s}{Z_*D_*}\right).\quad}      \tag{CT38}
\]
证明用 CT26，将 \(Z_*\) 换成任意读出时间 \(s\)，而 (55) 的低带仍固定 \(H\le L^{-2}\)。ST2 中的乘子 \(1-e^{-sH}\) 对所有 \(s\) 都介于零一，谱与群投影正交的损失至多 \(C/X\) 不随时长增长。代入 \(\bar h\ge1/2,\ J_s(h)\le1+18s/(L^2\mathcal R)\) 和 \(B_s=(s/Z_*) B_{Z_*}\)，平方即得。此处 \(U_s\) 是原辅助扩散，未变动转移圆。若核心为空又没有网，则 CT37 直接与 CF1 矛盾。

例如仅有 [CT27](MESH.md) 的立方网，无核心，\(r=\lceil\alpha\beta\log L\rceil,\ \alpha>1/2\) 固定，则 \(b_*\le CX L^{1-2\alpha}/(\beta r)\)。若在这张网真能达到 CT37，则
\[
          p_s\le C\left(\frac1X+\frac{s}{\beta r\,L^{1+2\alpha}}\right).
\]
这是比 \(Z_*\) 增长一个格长幂次的检验。比方取 \(\alpha=1\)，要求在 \(s=o(\beta r L^3)\) 的每个时刻仍有 \(p_s\to0\)。相反，若某个这样的时刻读到固定正失配，CT37 即使在 \(p_*\to0\) 时也被排除。

取 \(t=L^2D_*\)，\(\Pi_{\mathscr G}\) 为全平移与点规平均。置
\[
 V_j=e^{-tH}\Pi_{\mathscr G}\iota_j,\qquad
 F e_j=V_j/\sqrt{p_j}.
\]
\(V\) 仍是单纯形中的向量。由 \(p_t=O(1/X)\)、CF1 和谱函数 \((1-e^{-x})^2,xe^{-2x}\le1-e^{-x}\)，有
\[
 \sum_j\big(\|V_j-\iota_j\|^2 +t\|\mathcal D V_j\|^2\big)\le C/X,
 \qquad
 \boxed{\ \|F-\mathsf A\|_{\rm HS}^2+t\|\mathcal D F\|_{\rm HS}^2\le C.\ }
 \tag{CT39}
\]
用 \(1-e^{-x}\gtrsim \mathbf1_{\{x>1\}}+x\mathbf1_{\{x\le1\}}\) 可将 \(e^{-tH}\) 换成 \(\mathbf1_{[0,1/t]}(H)\) 保留 CT39 的型界，后者不用来构造概率。对任意固定保留比例 \(0<\theta<1\)，合并 CT37、39 的误差 Gram 后删根，得同一 \(\lfloor\theta X\rfloor\) 维去常数子空间，归一化后
\[
               Z_*\|\mathcal D f\|^2\le C_\theta/D_*,
          \qquad \|(1-\Pi_{\mathcal G})f\|^2\le C_\theta/X .         \tag{CT40}
\]
确实删除质量平方根方向后归一映射误差为 \(O_\theta(X^{-1/2})\)，原硬号表是等距的。若 \(D_*\to\infty\)，还可以把保留比例缓慢升至一，获得 \(X-o(X)\) 维两项同时趋零。全片 N26 的可见亏损只会更小。CT40 是满足 CT37 时的必要上端。

## 2　原边条件熵的一项局部不等式

沿用 \(P_e=E_\rho[\cdot\mid U_{e^c}]\)，\(d_e(w)=E_\rho w\log(w/P_e w)\)。给单边外部后，令 \(a=\beta |s_e|\)，\(x\) 为单边在六钉单位方向上的坐标，\(s_e=0\) 时方向任取。写 \(\nu_a\propto e^{ax}\,dU\)。对球面上的实函数 \(\phi\) 有
\[
 \boxed{\quad
 \operatorname{Ent}_{\nu_a}(\phi^2)
 \le C\int\left(\frac1{1+a}+\mathbf1_{\{x\le1/2\}}\right)
                                  |\nabla\phi|^2d\nu_a .
 \quad}                                                            \tag{CT41}
\]
熵用未归一化的齐次版本。反向半球要保留高价。以下给出证明，避免将倾斜球隙直接当作同阶对数 Sobolev 常数。

**去常数。** 记 \(f=\phi-E\phi,\ v=Ef^2\)，期望取 \(\nu_a\)。有 \(\operatorname{Ent}(\phi^2)\le C(\operatorname{Ent}(f^2)+v)\)。可令 \(E\phi\ge0\)，\(v=0\) 平凡。对 \(m^2=E\phi^2\) 有 \(m-E\phi\le\sqrt v\)。实数上
\[
 z^2\log z^2-z^2+1
       \le C(z-1)^2(1+\log_+ (z-1)^2).
\]
在一附近用二阶 Taylor，在无穷远直接比较，其余紧区间取上界。取 \(z=\phi/m\)，乘 \(m^2\)，由 \(|\phi-m|^2\le2(f^2+v)\) 和 \(m^2\ge v\) 得上式所需积分界。用 \(r\log_+r\le r\log r+1/e,\ \log_+r\le r\) 处理 \(r=f^2/v\)。

**球冠。** 取光滑 \(\eta,\zeta\) 满足 \(\eta^2+\zeta^2=1\)，\(\eta\) 于 \(x\le1/4\) 的一个邻域为零，\(\zeta\) 于 \(x\ge1/2\) 的一个邻域为零，导数有固定上端。由熵的凸性和齐次性，
\(\operatorname{Ent}(f^2)\le\operatorname{Ent}((\eta f)^2)+\operatorname{Ent}((\zeta f)^2)\)。在 \(D=\{x\ge1/4\}\) 取归一条件律。加权 Ricci 为 \((2+ax)g\)，边界第二基本型按外法向非负。故对 \(b=\eta f\)，
\[
 \operatorname{Ent}_{\nu_a}(b^2)
 \le \frac{2}{2+a/4}\int |\nabla b|^2 d\nu_a+
                     \log(1/\nu_a(D))\int b^2d\nu_a .
\]
可用 Neumann 热流直接验证。令 \(u\) 从 \(b^2+\varepsilon\) 起按加权热方程走，熵导数为 \(-I=-\int u|\nabla\log u|^2\)。分部和 Bochner 给 \(I'\le-2(2+a/4)I\)，因为余下的内项为 \(-2\int u|\nabla^2\log u|^2\)，边项为 \(-2\int_{\partial D} u\,{\rm II}(\nabla\log u,\nabla\log u)\) 带同一边界权。积到平衡再送零。在整球去掉边界亦得 \(a=0\) 时的 Haar 版本。条件化代价 \(\log(1/\nu_a(D))\) 有绝对上端，因 \(a\ge0\)。

**反向区域。** 令 \(k=d\nu_a/dU,\ b=\zeta f\)。有精确共轭式
\[
 \int|\nabla(b\sqrt k)|^2dU
  =\int\left[|\nabla b|^2+
               \left(\frac{3ax}2-\frac{a^2(1-x^2)}4\right)b^2\right]d\nu_a .
\]
对 \(a\ge8,\ -1\le x\le1/2\)，括号中势系数至多 \(-3a/4\)，只查凸二次式的两个端点。因此 \(a\int b^2d\nu_a\le(4/3)\int|\nabla b|^2d\nu_a\)。对 \(b\sqrt k\) 用整球 Haar 熵界，再扣 \(\int b^2\log k\,d\nu_a\)，用 \(-\log k\le2a\) 得
\(\operatorname{Ent}_{\nu_a}(b^2)\le C\int|\nabla b|^2d\nu_a\)。合并时分界导数和条件化代价只花 \(Cv\)，由 [WF17 附近的单球隙](../physical-forms162/README.md) 有 \(v\le C(1+a)^{-1}\int|\nabla\phi|^2d\nu_a\)。若 \(a<8\)，用 \(k\) 与 Haar 的上下比和熵的下确界表示即可。由光滑逼近得到型域版。

## 3　低谱带上不损失 \(\beta\)

对任一实 Lipschitz 函数 \(\Phi\)、任一标量 \(v\)，取足够小的固定 \(\tau\)，有
\[
 \boxed{\quad
 \sum_e d_e\big(\Phi(v)^2\big)\le
 C\,\operatorname{Lip}(\Phi)^2
 \left(\|\mathcal D v\|^2+\beta
      \|\mathcal D\mathbf1_{(\tau,\infty)}(H)v\|^2\right).
 \quad}                                                           \tag{CT42}
\]
特别整个低带的有符号线性组合可以过任意共同 Lipschitz 阶跃。证明在 CT41 按外部积分。\(r=|s_e|>1,\ x>1/2\) 时第一项至多 \(1/\beta\)。否则若 \(z_e=r x\le6/5\)，[PF19](../physical-force163/README.md) 给两负方向。若 \(z_e>6/5\)，必 \(0<x\le1/2\)，故力 \(r\sqrt{1-x^2}\ge\sqrt3\, z_e>2\)。由 PF13，低带精确梯度在这些高价事件上的总平方至多原平方的 \(C e^{-c\sqrt\beta}\)。在 CT41 先用 \(|\nabla_e\Phi(v)|\le\operatorname{Lip}(\Phi)|\nabla_e v|\)，随后才拆低带和高带，前者吸收 \(\beta\)，后者按全价计。此处不要求 \(v\) 平移不变。单独一根边或者给任意外场后均未得到 \(O(1/\beta)\) 的对数 Sobolev 常数。

## 4　真起点的逐号存活

取 CT39 的热版本 \(V\)。令固定光滑阶跃 \(\Phi\) 在 \(x\le2/3\) 为零，\(x\ge3/4\) 为一，内部严格在零一间。\(w_j=\Phi(V_j)^2\)，闭支撑 \(S_j=\operatorname{supp}w_j\) 两两不交，余量为补号。高带项满足
\[
 \sum_j\beta\|\mathcal D\mathbf1_{(\tau,\infty)}(H)V_j\|^2
 \le C\beta e^{-\tau t}/t=o(1/(Xt)).
\]
因此 CT39、42 给
\[
 \sum_j\left\{\|V_j-\iota_j\|^2+
        t\Big[\|\mathcal D\sqrt{w_j}\|^2+\sum_e d_e(w_j)\Big]\right\}\le C/X.
\]
任意预定小比例删号后，同一批其余正号的每项大括号至多 \(C'/X^2\)。置 \(G_j=\{A=j,w_j=1\},\ \alpha_j=Ew_j,\ f_j=w_j/\alpha_j,\ \xi_j=f_j\rho\)。由阶跃的固定间隔，
\[
 \begin{aligned}
 &\rho(S_j\setminus G_j)+\rho(\{A=j\}\setminus G_j)\le C'/X^2,\quad
 \alpha_j\asymp\rho(G_j)\asymp\rho(S_j)\asymp1/X,\quad
 \xi_j(G_j)\ge1-C'/X,\\
 &D(\xi_j\Vert\rho)=\log X+O(1),\qquad
 \|\mathcal D\sqrt{f_j}\|^2+\sum_e d_e(f_j)\le C'/(Z_*D_*).
 \end{aligned}                                                     \tag{CT43}
\]
KL 下端用支撑，上端用密度。新的 \(w_j\) 与第 160 轮的表分别构造，CT43 不声称自动继承 CF3 的全盒条件熵。原假设来自同一批硬号，若需同一批编号可与 CF3 的保留号相交。

每个 \(f_j\) 平移不变，故每根原边 \(d_e(f_j)\le C'/(L^4 Z_*D_*)\)。考虑任意预定次序的原扩散总时长 \(s\) 及单边真热浴总根次 \(N\)。不共面的整批可用条件积一次实施，总根次照计。令 \(P_j(U)\) 是从 \(U\) 出发到所有指定观察时刻均在 \(S_j\) 的概率，允许连续监督扩散段。则
\[
 \boxed{\quad E_{\xi_j}[-\log P_j(U)]
       \le C'\,\frac{s+N/L^4}{Z_*D_*}.\quad}                       \tag{CT44}
\]
这是 [FO22–24](../physical-fisher159/README.md) 的反向递推。为明确归一，单次热浴用 \(E f\log P_e g\ge E f\log g-d_e(f)\)，原扩散用 \(\langle f,Hg/g\rangle\le\|\mathcal D\sqrt f\|^2\)，后式由 \(2u\cdot v-|v|^2\le|u|^2\) 逐边完成平方。每次乘 \(1_{S_j}\) 对 \(f_j\) 上的对数积分无损。由正正则化再取极限处理零端，连续监督用稠密时刻及支撑闭性。

若在上述某个号及固定正比例的真实 \(G_j\) 起点上，末端回到 \(S_j\) 的概率至多 \(C/X\)，那么
\[
                      s+N/L^4\ge c Z_*D_*\log X .
\]
这比普通 CF40 在同类动作上的门槛多出 \(D_*\)。未得到该运行量下的真正混合上界。对同时动相邻边的盒，必须另付真实盒费用。辅助时长和根次均不进入物理转移能量。


## 5　整色保和副本，直接扣换位

取[原 (29)](../physical-stride168/INPUT.md) 的 \(T=K_{\diamond,C_{\rm color}}\)，\(K=Q_0Q_1Q_2Q_3Q_2Q_1Q_0\)。\(C_{\rm color}\) 是一整色，和本稿核心 \(C\) 分开。\(P_{\diamond}\) 逐同名边保两根对应作用和，两个副本起点独立。置
\[
 b_{jk}=\frac{\iota_j\otimes\iota_k-\iota_k\otimes\iota_j}{\sqrt{2p_jp_k}},
 \qquad
 \Gamma_m={\binom M2}^{-1}\sum_{j<k}\langle b_{jk},T^m b_{jk}\rangle .
\]
这是原序留存扣去末号互换留存。[D1–3](../physical-dirac168/REPLICA.md) 已经给出一阶时间上端。还可把保持正值的时长检验送到 \(1/X\) 阈值，且完全无需查反对称扇区的统一根。对全部整数 \(m\ge0\)，
\[
 \boxed{\qquad
      \Gamma_m\ge e^{-C m/(Z_*D_*)}-C'/X .
 \qquad}                                                          \tag{CT45}
\]
在没有任何额外可读假设的**整张原双片**上，CT45 仍成立，取 \(D_*=1\)。此时直接用 (55) 和 ST2 得 \(p_{L^2}\le C/X\)，然后从 CT39 的热表起往下做。此结论不要求 CT37 的受限图存在。

证明令 \(c_{jk}\) 由 \(V_j,V_k\) 代换 \(b_{jk}\) 的两列，分母不动。实际这里用到比平方误差更强的总绝对差
\[
 \sum_j E|\iota_j-V_j|
 =2\left(1-\sum_j\langle\iota_j,e^{-tH}\Pi_{\mathscr G}\iota_j\rangle\right)
 \le 2p_t+2\|(1-\Pi_{\mathscr G})\iota\|^2
 \le C/X .                                                        \tag{CT46}
\]
因 \(\iota\) 逐场一热，\(V\) 逐场非负且和为一。对 \(c_{jk},b_{jk}\) 的 \(L^\infty\) 范数上界为 \(C X\)，而
\[
 \sum_{j,k}\|\iota_j\otimes\iota_k-V_j\otimes V_k\|_1
         \le 2\sum_j E|\iota_j-V_j|.
\]
故对任何保平衡的 Markov 核 \(P\)，逐对分别对一端用 \(L^1\)、另一端用 \(L^\infty\)，有
\[
 {\binom M2}^{-1}\sum_{j<k}
  |\langle b_{jk},P b_{jk}\rangle-\langle c_{jk},P c_{jk}\rangle|
 \le C/X .
\]
两个 \(X\) 正好由平均中的 \(M^2\) 支付。这个误差不随运行时间增长。尤其代 \(P=I\)，平滑反对称积的平均谱质量 \(a_0=1+O(1/X)\)。

令 \(G_{\rm hb}=\sum_e(1-P_e)\)。由 CT42、39，
\[
 \sum_j\langle V_j,G_{\rm hb}V_j\rangle\le C/(Xt).
\]
可用 \(d_e(V_j^2)\ge E\,\mathrm{Var}(V_j\mid U_{e^c})\)。条件归一到 \(E V_j^2=1\) 后，Jensen 给 \(E V_j^2\log V_j^2\ge-2\log E V_j\ge1-(E V_j)^2\)，零条件质量直接略过。也可直接用 [OD51](../physical-order166/README.md) 在低带与高带各一次。按 D2，
\(I-T\preceq10(G_{\rm hb}\otimes I+I\otimes G_{\rm hb})\)。
\(\|V_j\|^2\le p_j\)，每对按两项平方界后再平均，得到 \(c_{jk}\) 的平均 \(I-T\) 能量 \(a_1\le C/(Z_*D_*)\)。\(T\) 是正自伴收缩，合并谱测度上的 Jensen 给
\[
 {\binom M2}^{-1}\sum_{j<k}\langle c_{jk},T^m c_{jk}\rangle
      \ge a_0(1-a_1/a_0)^m .
\]
代回原硬号，吸收 \(a_0-1\) 和 \(L^1\) 误差即得 CT45。

因此若真正的扣换位 \(\Gamma_m\le C''/X\)，则 \(m\ge c Z_*D_*\log X\)。给 \(D_*=1\) 的整双片情形，这也是原 S1 无界支须通过的实测门槛。只知道任意一个常数时长上有正失配不够。CT45 给出了反向检验所需的下端，没有证明原 Wilson 上存在小于此预算的 \(\Gamma_m\) 上端。

