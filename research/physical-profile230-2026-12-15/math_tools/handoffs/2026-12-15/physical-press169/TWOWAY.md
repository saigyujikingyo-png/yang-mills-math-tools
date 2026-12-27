# 内外两号同时为真时，途中必须有双向不确定性

2026-12-17，EX87–95。这里用原两片作双向预测，最后的检验没有高斯噪声、谱滤波或待测梯度。底律及原序同 [WALL.md](WALL.md)，\(a=L/8,\ I_j={\bf1}_{A=j},\ I'_j={\bf1}_{A'=j}\) 读 \(\pm a,\pm3a\)。固定
\[
 1/8<\alpha_0<\alpha<\gamma<\gamma_0<3/8,\qquad
 {\cal K}=[\alpha L,\gamma L]\cap\mathbb Z,\qquad n=|{\cal K}|.
\]
把 \(b(t)=|t|_{\rm tor}\) 介于 \(\alpha_0 L,\gamma_0 L\) 的两段开环带重抽。更精确地，\({\cal C}\) 给出除两个端点都严格在开带内的边以外的全部原边，\(\Pi_{\cal C}\) 为条件期望。它读得到 \(A,A'\)。只用实际空间片的两个后验是
\[
       P_{k,j}=E[I_j\mid U_{-k},U_k],\qquad
       P'_{k,j}=E[I'_j\mid U_{-k},U_k].                           \tag{EX87}
\]
同一 \(k\) 上两份号给片后条件独立。真实的重抽是给 \({\cal C}\) 后再抽一份原场，使用相同的外部，不需要指定运行时间。

**结论。** 若 \(p_*\ge\delta>0\)，则存在固定 \(c,\eta>0\)，并有一批至少 \(cX\) 个原指标，每个指标同时满足
\[
 \begin{split}
 T_j(U)&={1\over n}\sum_{k\in{\cal K}}
        {\bf1}_{\eta\le P_{k,j},P'_{k,j}\le1-\eta},\\
 \Pr\{A=A'=j,\ T_j\ge c\}&\ge c\,p_j/X .                          \tag{EX88}
 \end{split}
\]
这里双不等号要求两个后验都在同一闭区间内。于是合并事件有 \(c'/X\) 的下端，也有 \(C_\eta/X\) 的上端。两份真实号必须相同，且是有上述两份不确定性的那个号。片位先定，阈值、比例及指标集可依赖于 \(\delta\) 和固定片位。还可要求在同一次真实重抽前后，一份只读这两份后验序列的平均标量有固定幅度变化，见 EX95。与 [EX65](PRESS.md)、[EX75](PLATEAU.md) 可保留共同系数空间。以下证明不靠微分平方对小概率事件的一致可积性。

## 1　双向桥的带权热公式

这里只用 [EX47、50](WALL.md) 的**平切**。空间边层 \(b(t)\)，时间边层为两端较小者，在 \(k,k+1\) 间插入高斯变量 \(Z\)。令
\(\pi_j=E[I_j\mid Z],\ \pi'_j=E[I'_j\mid Z]\)，把 \(k,\theta\) 视为已知。下文 \(E\) 还对均匀 \(k\in{\cal K},\theta\in(0,1)\) 和噪声积分。对任一非负有界 Borel 函数 \(g\)，有
\[
 \begin{aligned}
 {n\over\beta} E[g(\pi_j)|\nabla_Z\pi_j|^2]
      &\le C d_j \int_0^1 g(t)\,dt,\\
 {n\over\beta} E[I'_j\,g(\pi_j)|\nabla_Z\pi_j|^2]
      &\le C d_j \int_0^1 t\,g(t)\,dt,\\
 {n\over\beta} E[(1-I'_j)g(\pi_j)|\nabla_Z\pi_j|^2]
      &\le C d_j \int_0^1 (1-t)g(t)\,dt .
 \end{aligned}                                                   \tag{EX89}
\]
同样可交换两端及撇号。这里 \(d_j=E(I_j-I'_j)^2\)。若第二、三行左侧改为 \(I_j,1-I_j\)，右端不变，因给 \(Z\) 这两项的均值为 \(\pi_j,1-\pi_j\)。

核对 EX89。第一行用 EX50 于两片 \(i=\min{\cal K},\ o=1+\max{\cal K}\)。分别把 \(P_i,P_o\) 与 \(I_j\) 比较，铰链函数为一 Lipschitz，且
\[
 E|P_{k,j}-I_j|=2E[P_{k,j}(1-P_{k,j})]\le 2d_j .
\]
第二行在 EX50 的**外侧**积分直接乘 \(I'_j\)，相当于把外场密度限制在此事件上，不作归一。内侧预测不变，外侧热方程及各层端点的塔式仍成立。更明确地，给一层 \(Y_k\) 后，内场与这个权条件独立，所以先后两次 Jensen 的端点仍用原 \(P_{k,j}\)，以 \(I'_j\) 收费。对 \(R=P_{i,j},P_{o,j}\) 有 \(E I'_j R=E I'_j I_j\)。于是加权铰链差可以把 \((R-t)_+\) 换成 \((t-R)_+\)，其正端至多
\(t E I'_j(1-P_{i,j})\le t d_j\)。第三行直接用
\(E(1-I'_j)(P_{i,j}-t)_+\le(1-t) E(1-I'_j)I_j\)。
反向按 \(k\) 递减，\(\theta\) 换成 \(1-\theta\)，交换两弧即可。若改用逆路径，桥变量随之作正交共轭，梯度模不变。约束同侧号时须先取条件期望，不能把约束权塞入内热方程后还用旧的后验。

取 \(0<\varepsilon<1/4\)，定义递增函数
\[
 l=\log(1/(2\varepsilon)),\qquad
 \phi(t)=\int_0^t\frac{{\bf1}_{(\varepsilon,1/2)}(s)}{l\,s}\,ds .
\]
其值介于零一，\(\phi(1)=1\)。置
\[
 \begin{array}{lll}
 F_-(s,t)=\phi(s)\phi(t),&
    J_{j,-}=(1-I_j)(1-I'_j),&
    G_{j,-}=E_* F_-(\pi_j,\pi'_j),\\
 F_+(s,t)=-\phi(1-s)\phi(1-t),&
    J_{j,+}=I_j I'_j,&
    G_{j,+}=E_* F_+(\pi_j,\pi'_j).
 \end{array}
\]
这里 \(E_*\) 给 \(U\) 后积辅助变量。两函数都满足沿对角端点的增量为一。由 [EX49](WALL.md) 的同一 Jensen 和 \(E|I_j-\pi'_j|^2\le C d_j\)，得
\[
 \|G_{j,\pm}-F_\pm(0,0)-I_j\|^2\le C_\varepsilon d_j .
\]
最有用的是另一条上端
\[
 \boxed{\qquad
     \|(1-J_{j,\pm}){\cal D}G_{j,\pm}\|^2
                        \le C d_j/(n^2 l).
 \qquad}                                                         \tag{EX90}
\]
例如负号用 \(1-J_{j,-}\le I_j+I'_j\)。每个偏导平方由对应 \(\phi'\) 的平方上控，EX89 只收 \(\int_0^1 t|\phi'(t)|^2 dt=1/l\)。正号按 \(1-I_j+1-I'_j\) 及反向阈值同理。每根原边只参加有界多层的跨面，故对 \(k\) 的平均求梯度平方时另得 \(C/n\)，详见 EX53 后的入射估计。乘在平方里的事件是同一份原场的事件，与 \(k\) 和噪声无关。这里没有微分硬号。对固定 \(\varepsilon\) 的无权型域性另用 EX89 首行，故弱导数及 \(\theta\) 端点均合法。

## 2　乘子散度把通量还原成条件方差

令 \(h\) 为只依赖时间的预定实权，在两条 \([\alpha L,\gamma L]\) 径带稍加宽后为一，带外至 \(\alpha_0 L,\gamma_0 L\) 以前线性降至零。留若干格余量使 \(h=0\) 于 \({\cal C}\) 的全部边，空间边取整数时间值，时间边取两端均值。在支撑梯度的全部跨面边上 \(h=1\)。记 \(d_h\) 为整数时间权的逐步差平方平均，可取
\[
 L^2 d_h\longrightarrow
    d_\infty=2[(\alpha-\alpha_0)^{-1}+(\gamma_0-\gamma)^{-1}].
\]
令 \(v_j=v_{e_j}\) 为 [EX59](PRESS.md) 任一张表，\(m_j^v=\|v_j\|^2\)，
\[
 D_j^h=L{\cal D}^*_\rho(hv_j),\qquad \Pi_{\cal C}D_j^h=0,\qquad
 \|D_j^h\|^2\le \tfrac54 d_\infty m_j^v+o(1).                    \tag{EX91}
\]
最后一式如 [EX67](PRESS.md)。\(L^2\) 倍的首项为 \(O(X^{-1}+L^{-2})\)，时间面权差按 \(d_h,d_h/4,0\) 收，EX39–41 的 \(5/4\) 可直接用，外微分非负。此处使用未截的精确一形式，\(h\) 与场无关；本节没有在 \(\zeta v_j\) 上套 EX1。正交性由 \(h=0\) 于指定读边给出。

只用原场的试量和非负读数为
\[
     G^0_{j,\pm}=\frac1n\sum_{k\in{\cal K}}F_\pm(P_{k,j},P'_{k,j}),\qquad
     R_{j,\pm}=\frac X{p_j}
        \|J_{j,\pm}(1-\Pi_{\cal C})G^0_{j,\pm}\|^2 .
\]
对原 EX45 中 \(X d_j/p_j\le K_0\) 的每个号，均有
\[
 \boxed{\quad
 \sqrt{X/p_j}\ \langle D_j^h,J_{j,\pm}(1-\Pi_{\cal C})G^0_{j,\pm}\rangle
      = B_{jj}+ O\!\left(\sqrt{K_0/l}\right)
                      +o_{\varepsilon,K_0}(1).
 \quad}                                                          \tag{EX92}
\]
确实先不乘 \(J\)，以 \(G_{j,\pm}\) 配对。因 \(h=1\) 在对应导数支撑上，所得正是
\(\sqrt{Z_*/p_j}\langle {\cal D}^*_\rho v_j,G_{j,\pm}\rangle\)。
常数消失，替回 \(I_j\) 的代价至多 \(C_\varepsilon\sqrt{d_j/p_j}\)。再乘 \(J\)，去掉的配对以 EX90 收费，误差至多 \(C\sqrt{X d_j/(p_j l)}\)。交换分部时 \(J\) 只依赖 \({\cal C}\) 中的边，可以先取条件于这些边在其余变量上分部。无需 \(I_j\) 或 \(I'_j\) 自己在型域。

最后，给原两片 \(U_{\pm k}\) 后的预测到该层平桥，再到 \(U_{\pm(k+1)}\) 后的预测，依次损失平方范数。反向也成立。因此
\[
 \frac1n\sum_{k\in{\cal K}} E_{U,\theta,N}
       (|\pi_j-P_{k,j}|^2+|\pi'_j-P'_{k,j}|^2)
                      \le C d_j/n .
\]
反向的 \(P'_{k,j}\) 是较粗端，这里同样由条件独立得平方差公式。逐层求和只余首尾。于是 \(\|G_{j,\pm}-G^0_{j,\pm}\|^2\le C_\varepsilon d_j/n\)，在 EX91 上的配对代价至多 \(C_\varepsilon\sqrt{K_0/n}\)。投影掉 \({\cal C}\) 不改变配对。这一步用整段平方望远镜，不需要逐场近似。

## 3　同批号、整表和实际重抽

取 \(p_*\ge\delta\) 的正窗，按 [ST3–4](../physical-stride168/WINDOW.md) 有 \(\operatorname{tr}G_{a',b'}\ge cX,\ 0\preceq G_{a',b'}\preceq B\preceq b'{\rm Id}\)，撇号只为区分谱端和片位。先删除 \(G_{jj}\) 小于充分小固定常数 \(m_0\) 的坐标，再按 EX45 及 [EX73](PLATEAU.md) 删除费用过大的号。若另有预定的共同约束，须一并保留。具体地，先对已有的 \(c_0X\) 维好空间 \(S\) 用较小阈值，以 \(P_S\) 为其投影，可改筛 \((P_S G P_S)_{jj}\)，但这不自动保证原 \(B_{jj}\) 有下端。这里取更直接的做法。在 \(S\) 上有 \(G\ge c_1{\rm Id}\) 时，可将 EX92 的速度表换成 \(v_j=u_{P_S e_j}\)，相应右端改为 \((B P_S)_{jj}\)。这些对角元的和为 \({\rm tr}(P_S B)\ge c_0 c_1 X\)，各项绝对值至多 \(b'\)。删掉低于固定小常数的项及费用过大的项后，仍有 \(\Omega(X)\) 个好号，且所用全部速度都在 \(u(S)\)。[EX64–65](PRESS.md) 需要支撑在 \({\cal J}\) 的单位球时，可先取 \(S\subset{\cal J}\)，只在选择这批逐号标记时另选好号。若只联立 (56)、(60) 及 EX65、75，则直接对原 \(G_{jj}\) 及费用筛选，压缩后的 \(G\) 仍有正比例迹，阈值取子空间，再与 (56) 相交。于是这些结论可用支撑在同一批好号的共同系数空间。不能对任意先给的两个正比例维空间直接宣称交集维数仍为正比例。

对这些逐号测试，先选充分大的固定 \(l\)，再取充分晚的原列。EX92 右端均有固定正下端，故两项 \(R_{j,\pm}\) 都有统一正下端。还可用 Bessel，因为正负两个测试在 \(J_{j,\pm}\) 上互斥。对 EX59 第二张表，按原 \(p_j\) 求和，令
\[
    R_\pm=\sum_j p_j R_{j,\pm},\qquad
    D=\sum_j p_j\|D_j^h\|^2
         \le \tfrac54 d_\infty\kappa(p_*)+o(1).
\]
有整表版
\[
 \boxed{\qquad
  [p_*-C/\sqrt l-o_\varepsilon(1)]_+^2
       \left({1\over R_-}+{1\over R_+}\right)
         \le D ,
 \qquad}                                                         \tag{EX93}
\]
只在方括号严格正时读倒数，此时分母必非零。证明中 EX92 的三项误差都可按全表先加权，因 \(\sum p_j\sqrt{X d_j/p_j}\le(\sum X d_j)^{1/2}\)，不必让 \(K_0\) 进入常数。将正负两份柱向量分别视作列直和中的一根向量，投影内积按 \(p_j\) 加权，应用 Bessel 即得。特别地，任一真实掩码的 \(R_\pm\) 在先沿原序、后令 \(\varepsilon\downarrow0\) 时趋零，都会排除正失配。

**从方差到原场事件。** 只用正号。若 \(F_+\ne0\)，两份后验都小于 \(1-\varepsilon\)。在 \(J_{j,+}=1\) 上，可删去其中任一份小于 \(\eta<\varepsilon\) 的项，误差按单层概率为
\[
 \Pr(I_j=I'_j=1,\ P_{k,j}<\eta)
      = E[P_{k,j}P'_{k,j}{\bf1}_{P_{k,j}<\eta}]
      \le {\eta\over1-\eta}E[(1-P_{k,j})P'_{k,j}]
      \le 2\eta d_j .                                            \tag{EX94}
\]
另一份同理。设 \(G^1_{j,+}\) 为删后平均，\(|G^1_{j,+}|\le T_j\)。有 \(\|J_{j,+}(G^0_{j,+}-G^1_{j,+})\|^2\le4\eta d_j\)。因 \(J\) 对 \({\cal C}\) 可测，投影余项也至多此费用。对好号先固定充分小的 \(\eta\)，则 \(X\|J_{j,+}(1-\Pi_{\cal C})G^1_{j,+}\|^2/p_j\) 仍有正下端。另一方面 \(E J_{j,+}T_j\le C_\eta d_j\)，用 \(E[P_{k,j}(1-P_{k,j})]\le d_j\) 即可。

令 \(\widetilde U\) 是给 \({\cal C}\) 后的另一份条件独立根，\(\Delta G^1=G^1_{j,+}(U)-G^1_{j,+}(\widetilde U)\)。则 \(E J_{j,+}|\Delta G^1|^2\) 为上述掩码条件方差的两倍，且 \(E J_{j,+}|\Delta G^1|\le2C_\eta d_j\)。因 \(|\Delta G^1|\le1\)，将积分分在一个充分小的固定 \(c>0\) 上下即得
\[
 \boxed{\qquad
      \Pr(A=A'=j,\ |\Delta G^1|\ge c)\ \ge\ c\,p_j/X .
 \qquad}                                                         \tag{EX95}
\]
两根中至少一根有 \(T_j\ge c\)，由对称性缩小常数即为 EX88。上端由逐号 \(E J_{j,+}T_j\le C_\eta d_j\) 求和。故极少数裸步的瞬时不确定、只在异号时出现的不确定、或两侧后验从不同时进入中间段，都不能独自支撑这个正支。正序下 \(\eta,c\) 固定，可很小。这里没有逐项压低 EX95 的概率。[三带证明](TRIPLE.md) 将同一个带权热公式用于三份源，直接在原律上压低谱迹。
