# 轴规与离散 Hodge 分解把原面大热窗推进到 η 小于 4/3

采用 [SHELL](SHELL.md)、[RECTANGLE](RECTANGLE.md) 和 [INTEGRATE](INTEGRATE.md) 的原周期格、原 Wilson 律、轴规及记号。矩形输入为 [PRODUCT (9)](../strip-tilt59/PRODUCT.md)。以下 \(R\) 仍是格步半径，固定物理周期。记 \(u\lesssim_* v\) 为允许固定幂的 \(\log(2+\beta)\) 费用。

## 1　结论与递推命题

任取固定 \(1/4\le\alpha<1/3\)，令 \(R=\lfloor\beta^\alpha\rfloor\)，外部 \(\mathcal E_p\) 仍是半宽 \(2R+4\) 盒之外的原信息。对每个固定紧连通矩阵群及其忠实酉表示，每个固定 \(1\le m<\infty\) 和每张原面 \(p\)，有
\[
 \left\|E[\beta s(U_p)\mid\mathcal E_p]-g/4\right\|_m
       +\left\|E[\beta F_p\otimes F_p\mid\mathcal E_p]
                                        -\tfrac12 I_g\right\|_m
                                       \lesssim_* R^{-2}.          \tag{145}
\]
第二项用下述共同的大树框架读取，颜色维数 \(g=\dim G\) 固定。若群半单，则对任一固定有限组表示，
\[
 \left\|E[\chi_\pi(U_p)\mid\mathcal E_p]-E\chi_\pi(U_p)\right\|_m
                                      \lesssim_* \beta^{-1}R^{-2}. \tag{146}
\]
因此在 [WILSON (20)](../grid-innovation/WILSON.md) 的原面图、热核与规范不变读数条件下，
\[
 \boxed{\quad 0\le\eta<4/3,\qquad Ne^{-4ct}\le\beta^{2+\eta}
   \ \Longrightarrow\
     \sup_{EF=0,\ |F|\le1}E|E[F\mid Y_t]|^2=o_R(1). \quad}           \tag{147}
\]
此处 \(o_R(1)\) 沿用 WILSON 中固定物理周期的记法。上述热时间只与观测所加噪声有关。

要归纳的命题是对每个固定颜色单位向量 \(T\)，存在固定倍数 \(H/R\) 使以 \(p\) 为中心取大树盒半宽 \(H\) 时
\[
        \|\sqrt\beta(F_{p,T}-Y_{p,T}S)\|_m\lesssim_* R^{-1}
                           \quad(1\le m<\infty).                   \tag{148}
\]
\(Y_{p,T}\) 仍用 [SHELL §2](SHELL.md) 的标量核，不对主方向作任何场依赖的重整。角距 \(H\) 可换成任意更大的固定倍 \(R\)，相应常数可变。[RECTANGLE §3](RECTANGLE.md) 已给 \(\alpha=1/4\)。

若已知 \(r=\lfloor\beta^\gamma\rfloor\) 的 (148)，其中
\[
      1/4\le\gamma<\alpha<1/3,\qquad
                  5\alpha-1\le 2\gamma,                           \tag{149}
\]
则以下证明 \(R\) 的 (148)。由 \(\alpha\ge1/4\)，(149) 蕴含
\[
       R^2w\le C r,\qquad R^3\le C r^2\sqrt\beta,\qquad
         w=\sqrt{R/\beta},\quad \theta=Rw,\quad \sigma=R/\sqrt\beta .
                                                                    \tag{150}
\]
从 \(\gamma_0=1/4\) 反复取 \(\gamma_{n+1}=(1+2\gamma_n)/5\) 即单调趋于 \(1/3\)，最后一步可缩短至所求的固定 \(\alpha\)。只需有限步，且 \(\theta\to0\) 为固定负幂。

## 2　小树的力近似与横向部分

对任一中央面 \(f\)，取已知小尺度的树，按 [INTEGRATE (132)](INTEGRATE.md) 写 \(\widetilde Y_{fa}\)。在大树的正交颜色基中，
\[
            F_{f,a}=\widetilde Y_{fa} S+\rho_{fa},\qquad
                   \|\rho_{fa}\|_m\lesssim_* (r\sqrt\beta)^{-1}.   \tag{151}
\]
这是把小树的**整个向量**余项逐点正交旋转，由 (148) 所有基向量的矩上界得到。没有把误差界微分。具体地，小树中对应颜色为
\(\operatorname{Ad}_{P'_f P_f^{-1}}T_a\)，插入小树原左乘系数刚好给 (132)。其随机性造成的散度已在 [INTEGRATE §2–4](INTEGRATE.md) 中计入。

取固定整数 \(J\) 稍后选定。以 \(p\) 为中心，取一串嵌套光滑格点截断 \(\chi_j\)，\(j=0,\ldots,J\)。可令 \(\chi_j\) 在半宽 \((4+4j)R\) 内为一，半宽 \((5+4j)R\) 外为零，各阶差分按 \(R\) 缩放。大树 \(H\) 取足够大的固定倍 \(R\)，使这些盒、参与面的小树和全部小半径方向支持都在中央，距大树边界至少 \(4R\)。定义
\[
 \phi_j=Gd_0^*(\chi_j A),\qquad
 C_j=\chi_j A-d_0\phi_j=d^*G d(\chi_j A).                          \tag{152}
\]
最后一式为无限格 Hodge 恒等式。按分量的 \(-\Delta=d_0d_0^*+d^*d\) 在一上链上成立，有限支撑输入下在 Fourier 侧消去非零频率即可，零频率单点不影响反演。[INTEGRATE (131),(135)](INTEGRATE.md) 给中央边上
\[
                  \|C_{j,e}\|_m\lesssim_*w,\qquad
                  \|\phi_{j,x}\|_m\lesssim_*\sigma .
\]
目标是较强的
\[
              \sup_{e\in\operatorname{supp}\chi_0+2}
                    \|C_{0,e}\|_m\lesssim_* R/(r\sqrt\beta),       \tag{153}
\]
\(+2\) 指加两格邻域。这里及下文先对每个确定的边取矩，后取上确界。

固定 \(j<J\)，在 \(\chi_j\) 支撑加两格处用 \(\varphi=\phi_{j+1}\)，将
\[
    V'_e=e^{\varphi_x}V_e e^{-\varphi_y},\qquad
    A'_e=\Pi(V'_e-I),\qquad F'_f=\operatorname{Ad}_{e^{\varphi_f}}F_f .
\]
在这个区域 \(\chi_{j+1}=1\)。故
\[
 \begin{split}
             V'_e-I&=C_{j+1,e}+\mathcal R_e,
                      &\|\mathcal R_e\|_m&\lesssim_* \sigma w,\\
                  A'_e&=C_{j+1,e}+E_e,
                      &\|E_e\|_m&\lesssim_* \sigma w,\\
                     F'_f&=(dA')_f+Q_f,
                      &|Q_f|&\le C\sum_{e\in f}|V'_e-I|^2 .         \tag{154}
 \end{split}
\]
为核对第一式，先有 \(|V-I-\Pi(V-I)|\le C|V-I|^2\)，由群在单位元的二阶展开及紧性得出。对 \(e^{\varphi_x}(V_e-I)e^{-\varphi_y}\) 只需付 \(C(|\varphi_x|+|\varphi_y|)|V_e-I|\)。另一项 \(e^{\varphi_x}e^{-\varphi_y}-I-(\varphi_x-\varphi_y)\) 的模至多
\(C(|\varphi_x|+|\varphi_y|)|\varphi_x-\varphi_y|\)，由两指数之差的积分公式得到。因此用 (135) 的**相邻点增量**，没有单独的 \(O(\sigma^2)\) 费用。末式只用四个酉矩阵的乘积展开。

令 \(D_{j,m}\) 为在 \(\operatorname{supp}\chi_j+2\) 上 \(\|C_{j,e}\|_m\) 的上确界。对 (152) 的卷积固定任一求值边 \(z\) 在该集合内。以下逐项估计。

1. \(d(\chi_j A)\) 写成按面基点取值的 \(\chi_j dA\) 加若干一阶差分 \(\nabla\chi_j\) 乘相邻 \(A_e\)。后者经 \(d^*G\) 的矩至多 \(C_m\sigma/R=C_m/\sqrt\beta\)。这是 [INTEGRATE §2](INTEGRATE.md) 证明 (135) 的同一 Abel 求和，核平移有界格数，截断及其变化多一个 \(R^{-1}\)。轴向求和总沿被乘的边方向作。
2. 在 \(\chi_j\) 支撑范围，\(dA=dC_{j+1}=F'-Q-dE\)。对 \(d^*G(\chi_j dE)\)，将差分移到核和截断上，费用至多 \(C\log(2R)\) 乘 \(\sup_e\|E_e\|_m\)。由 \(\sqrt\beta\,\sigma w=\theta\le1\)，此项 \(\lesssim_*\beta^{-1/2}\)。
3. 对 \(Q\) 项，由 (154) 及粗界 \(\|C_{j+1,e}\|_{2m}\lesssim_*w\)，上端为
\[
          C R\sup_{f:\chi_j(f)\ne0}\|Q_f\|_m
                      \lesssim_* \theta(D_{j+1,2m}+\sigma w).
\]
4. 对 \(d^*G(\chi_j F')\)，每个输出实坐标的权重正是 [INTEGRATE §1](INTEGRATE.md) 第一类，中心为 \(z\)。代入 (151)，余项费用 \(\lesssim_*R/(r\sqrt\beta)\)，力的费用由 (134) 至多 \(\beta^{-1/2}\) 乘对数幂。

相加得
\[
             D_{j,m}\lesssim_* R/(r\sqrt\beta)+\theta D_{j+1,2m}.
\]
取 \(J\) 使 \(\theta^J\sqrt R\le C\)，即 \(J(1-3\alpha)\ge\alpha\)。有限次展开，末项用 \(\|C_{J,e}\|_{2^Jm}\lesssim_*w\)。这便是 (153)。其中各次 \(\lesssim_*\) 隐含的对数幂有限，不需对随机算子作逆。

## 3　单行余项

回到主面 \(p\)，写 \(L_p=e_p-dh_{p,R}\)。由 [SHELL (113)](SHELL.md)，
\[
       F_{p,T}-Y_{p,T}S
        =\sum_f (L_p)_f\langle T,F_f\rangle
                               +\sum_{f,a} B_{pT,fa}F_{f,a}.       \tag{155}
\]
对第二项用小树展开 (151)。按 [INTEGRATE (134)](INTEGRATE.md) 第三类和 (138)，
\[
 \left\|\sqrt\beta\sum_{f,a}B_{pT,fa}F_{f,a}\right\|_m
             \lesssim_* R^{-1}+wR/r \lesssim_*R^{-1}.              \tag{156}
\]
同一上界对任一第二类权重也成立。

在第一项，按 (154) 这次用 \(\varphi_x=\phi_{0,x}-\phi_{0,p}\)。平移同一 Lie 代数常量不影响 \(d_0\varphi=d_0\phi_0\)，且 (135) 的点态矩上端仍有效。在 \(\operatorname{supp}L_p\) 的邻域中 \(\chi_0=1\)。用 \(F'\) 替代 \(F\) 的代价为第二类权重的 (156)，因为 \(|(L_p)_f|\le C U_4(f-p){\bf1}_{|f-p|\le 2R}\)。对余下的 \(F'=dC_0+dE+Q\)，依次有
\[
 \begin{split}
    \|\sqrt\beta\langle L_p,dC_0\rangle\|_m
      &=\|\sqrt\beta\langle d^*L_p,A\rangle\|_m\lesssim_*R^{-1},\\
    \|\sqrt\beta\langle L_p,dE\rangle\|_m
      &\lesssim_*\sqrt\beta\,\sigma w/R\le R^{-1},\\
    \|\sqrt\beta\langle L_p,Q\rangle\|_m
      &\lesssim_*\sqrt\beta\big(R/(r\sqrt\beta)+\sigma w\big)^2
                                \lesssim_* R^{-1}.
 \end{split}                                                       \tag{157}
\]
这里保留固定颜色收缩。第一式用 \(dC_0=dA\) 和 [RECTANGLE §3](RECTANGLE.md) 的 Abel 证明，该证明的 (128) 由 (131) 在此尺度给出。第二式用 \(\|d^*L_p\|_1\le C/R\)。第三式用 (153)、(154)、\(\|L_p\|_1\le C\log(2R)\) 及 (150)。这完成 (148) 的递推。

## 4　条件平方与复特征标的三阶项

按 [SHELL (111)](SHELL.md)、[RECTANGLE (130)](RECTANGLE.md)，(148) 给
\[
 \left\|E[\beta F_{p,T}^2\mid\mathcal E_p]-\tfrac12\right\|_m
                \lesssim_* R^{-4}+w^2+\beta^{-1}+R^{-2}
                \lesssim_* R^{-2}.
\]
条件分部积分只涉及原 \(Y_{p,T}\)，小树及其他方向的估计都是全场矩。极化给 (145) 的矩阵式。对作用有更准的全群界
\[
       0\le s(P)-\tfrac12|\Pi(P-I)|^2
                   =\tfrac12|(I-\Pi)(P-I)|^2\le C|P-I|^4 .
\]
用单面矩即可得到 (145) 的标量式。

复特征标的三阶项应单独处理。写 \(X=\sqrt\beta F_{p,T}\)，\(D=\sqrt\beta(F_{p,T}-Y_{p,T}S)\)。条件分部积分给
\[
 E[X\mid\mathcal E_p]=E[D\mid\mathcal E_p],\qquad
 E[X^3\mid\mathcal E_p]
    =E[X^2D+2X(Y_{p,T}F_{p,T})\mid\mathcal E_p].
\]
用 (148) 及 (130) 中 \(Y_{p,T}F_{p,T}\) 与确定常量的比较，得
\[
         \left\|E[(\sqrt\beta F_p)^{\otimes 3}\mid\mathcal E_p]\right\|_m
                                           \lesssim_* R^{-1}.      \tag{158}
\]
最后用了三次多项式极化。映射 \(P\mapsto\Pi(P-I)\) 在单位元的微分为恒等，故可作局部坐标。半单群的任意固定表示的特征标在单位元的一阶微分为零，用该坐标 Taylor 到三阶，余项可在全群按 \(C|P-I|^4\) 上控。特征标为共轭不变量，所以直接代入大框架 \(F_p\)。二阶项用 (145) 并中心化，三阶项用 (158)，余项用单面矩。总费用
\[
               \lesssim_* \beta^{-1}R^{-2}
                            +\beta^{-3/2}R^{-1}+\beta^{-2}
                          \lesssim_* \beta^{-1}R^{-2}.
\]
这便是 (146)，也涵盖多个简单因子。按 [WILSON §2–3](../grid-innovation/WILSON.md)，取 \(\eta<\xi<4\alpha\)，(146) 使远壳向量保留事件的补集概率趋零。盒着色数仍为 \(O(R^4)\)，其余交叉费用 \(O(e^{-8ct}N R^4)=o_R(1)\)。这完成 (147)。不涉及物理时间的衰减率。
