# 第 262 轮　双臂中点与非中心配对必须付的费用

2026-12-28，式号 RMP。[SKT1–35](../physical-socket261/README.md) · [ROT10–13f](../physical-rotor260/README.md) · [DX6](../physical-defect159/README.md) · [USW37](../physical-uswitch257/README.md) · [复算](check.py) · [有限代数](Audit.lean)

在 SKT6 **先做上端点规平均**的单层或两两不相邻多层问题中，写
\[
        L=\log k,\qquad b=\beta E,\qquad D=\mathcal D,\qquad
        r_*=\beta^{1/3},\quad d=\lceil r_*\rceil .
\]
沿 SKT1–2 的同一原史与普通全尾 S1 有界支，\(\beta\to\infty,\ \beta=O(L)\)。横槽长度用原格步数，\(p>0\) 任意先定。得到以下结果。

1. **不要求 \(J\) 接近一。** 只截在 \(b\le c_p r_*\) 内的原收缩，有 SKT30 的正热窗原词逼近、SKT1 的中心锥压缩和 SKT28 的逐配对结论。对每一固定 \(A>0\)，还可并入 \(D\le A L,\ E\le\delta_{A,p}\) 的部分。
2. **要去掉输出热窗。** 给定一只真实普通参考圆，在 SKT29 取 \(j=\sigma\)，有
\[
 \boxed{\quad d_T+E_{p_T}(1-z)
       \le C_p(L/r_*)E_{p_T}(1-J)+O_p(k^{-p}).\quad}             \tag{RMP1}
\]
所以 \(E_{p_T}(1-J)=o_*(r_*/L)\) 足以在每个正热窗输入上作精确保权的中心混合逼近，输出保留 Gauss 投影，在四处有 \(A_C+B_C=1\)。
3. **真实上端的统一上界。** §8 的 RMP27–29 只需给 \(c\) 后 \(a_xW_ea_y^{-1}\) 的均值和协方差。一只有限实矩阵比较常数 \(\kappa_w(c)\) 同时约束全部收缩。若 \(\kappa_w/\beta^{2/3}\) 在真实下端边缘依概率趋于无穷，结论 1 适用于整份 \(K\)。§9.2 的 RMP33–34 再加一份同墙读数，允许这只矩阵单独失效。这两项都是可检查的充分条件，未证明它们自动满足。
4. **非中心配对的必要费用。** §6–7 只留本墙上端 \(W\)，并用一维的隐藏条件报告。若一只非中心元有正质量，则除任意小的绝对质量，必须满足下列二者之一。隐藏报告的负对数亲和度超过预定大常数，或者 \(E\) 有正下端且其固定比例压在可见或条件可见的大损失面附近。具体常数次序见 RMP25–26。§9 另在完整本墙给出 RMP30–32 的带符号抵消限制。没有从普通圆单面稀少推出适应下端选边后仍稀少。

§2 给带公共分母的长条面联合尾，§3 让块内大角度较早衰减。先把这两步换回 SKT34 的逐步估计和等速衰减，仍能得到候选的 \((\beta/\lceil\log(2+\beta)\rceil^2)^{1/4}\) 门槛，见 §5.3 的独立核查。

## 1　口径和下端好场

沿 [SKT §1、§3](../physical-socket261/README.md) 的四维各向同性基本表示 \(SU(2)\) Wilson 裸史，正键为概率 Haar，反向取逆，正面各一次，权 \(e^{-\beta(1-\Re U)}\)。\(\Re\) 是四元数实部，等于基本实半迹，\(|\cdot|\) 是四元数欧氏模。完整 Gauss 普通迹、动量通量、全部整数重数、指定相和共同四体积扣除均保留。物理单位 \(u_j=2^ju_0\) 有 \(k\) 格，形状 \((t,x,y,z)=(s,2T,8,32)\)。先定固定正形状、有限菜单、严格带宽余量和相容整步，在共同充分晚外盒及各盒自己的充分细格取原限，再升物理层，记 \(*\)。固定正热窗、见证及可数前缀可保尾细化。辅助横长及外部门槛增长放在后。不用正峰或 BU28。

沿 \(x\) 取单位传递 \(X_s\)，归一如 SKT2，\(B=X_s^{1/k}\) 是一步，\(H=X_s^T\)，\(Z=\operatorname{Tr}H^2\)，\(\Pi=\mathbf1_{[\lambda,\infty)}(X_s)\) 用固定 \(\lambda>0\)。\(T>0\) 固定，\(N=2Tk\) 取相容步数。所改时层固定在一条严格留隙的时间带内，允许 \(O(k)\) 层。墙变量 \(q=(c,a,\omega)\)，其中 \(a\) 为这批整层时键，\(c\) 含各层下端的 \(y,z\) 键 \(V\)，不含 \(a\) 和上端 \(W\)，也不受这些上端点规作用，其余墙键为 \(\omega\)。\(c\) 及读数支撑遵守 SKT6 的短带余量。

\(K_c\) 是概率 Haar 上任意保持函数非负的二范收缩，可随格改变。其算子测度为 \(\pi_c(da,da')\)，相对左乘 \(g=a'a^{-1}\) 的推前为 \(\Lambda_c\)，总质量 \(z(c)\le1\)。在 Gauss 两头先按 SKT6 换成左乘，再按 \(\Lambda_c\) 积分。可先在 \(c,a,a'\) 上加任意零一掩膜。普通圆中给定 \(c\) 后 \(a\) 为 Haar，\(c\) 的真实边缘记作 \(p_T(c)dc\)。原操作的 \(J(c)\) 仍按 SKT10 的**独立上端**定义。

每层按 SKT7 选一只共用中心号 \(z_\ell\)，令 \(h_x=z_\ell g_x=e^{A_x}\)，\(a_x^*=|A_x|\le\pi\)，\(\sigma\) 是负号层数的奇偶。\(x,y\) 作下标时是二维切片的点，层号省写。令
\[
  D=\beta\sum_x(a_x^*)^2,\quad
  D_e=\|V_eg_y-g_xV_e\|_F^2,\qquad E=\sum_e D_e,\quad
  N_{0,e}=|A_x-\operatorname{Ad}_{V_e}A_y|,\quad e=(x,y).
\]
正边及点的和遍及所改层。令 \(\mathcal G\) 为 ROT13b 的下端好事件，按 SKT14 的矩形块 \(Q\) 同时检查，块边长在 \(n_0=\lceil C_p\sqrt L\rceil\) 和 \(2n_0\) 间。常数选足，普通圆上 \(\Pr(\mathcal G^c)=O_p(k^{-p})\)。在 \(\mathcal G\) 上 \(E\le1\) 时
\[
 \begin{aligned}
        D&\le C_p L b,\\
 \beta\sum_e N_{0,e}^2
     &\le C\{b+DE\}\le C_p(b+L b^2/\beta).
 \end{aligned}                                                     \tag{RMP2}
\]
第一式是 ROT13b–c。第二式按同一实部切法，少数侧点数至多 \(C E(H_g+E)\)，\(H_g=\sum_x|\Im g_x|^2\le D/\beta\)。多数侧实部在校正后至少 \(-1/2\)，主对数共轭等变且 Lipschitz。少数侧相接边只按 \(2\pi\) 付，\(E\le1\) 使 \(\beta E^2\le b\)。切法所得总角平方和为 \(O_p(L)\)，每层都远小于点数。由两号的点角之和为 \(\pi\)，切法选中的号正是 SKT7 的唯一极小号。在奇点可任取可测对数。

## 2　横向长条面的联合指数上端

固定任意一段 \(1\le j\le Tk\)。记 \(P_{j,x}=l_{0,x}\cdots l_{j-1,x}\) 为从本墙起、沿所选横向的下端横键积，倒读先取逆。写
\[
       \widehat V_{j,e}=P_{j,x}V_{j,e}P_{j,y}^{-1},\qquad
       \Delta_{j,e}=\widehat V_{j,e}-V_{0,e}.
\]
对任一事前指定的不同边集 \(I\)，\(0\le t<1\)，有
\[
 \boxed{\quad
  E_{s,2T}\exp\!\left\{\frac{t\beta}{2j}
                         \sum_{e\in I}|\Delta_{j,e}|^2\right\}
     \le \rho_{N,j}(1-t)^{-2|I|},\qquad
  \rho_{N,j}=\frac{\|B\|^j\operatorname{Tr} B^{N-j}}{\operatorname{Tr}B^N}
              \le C_{s,T}.
 \quad}                                                           \tag{RMP3}
\]
\(I\) 可有共点边。分母按本圆实付。最后一界先以 \(\|B\|\) 归一，分母至少一，分子至多归首固定正热长的普通迹，见 [普通热迹 (3)](../../2026-12-14/physical-mark107/README.md)。这里只对**整圆**断言。

证明。用 [USW37](../physical-uswitch257/README.md) 的横向轴规，把该段每一步的横键置一。具体地，在段中第 \(i\) 堵墙各点用相应 \(P_i\) 换元，首墙不动，段外横键仍可独立换元，余段 \(B^{N-j}\) 在两头分别点规不变。该段每步变成同一核
\[
   C(q,v)=m(q)m(v)\exp[-\beta |q-v|^2/2],\qquad B=C P_{\rm G},
\]
其中 \(q,v\) 取**全墙**的四元数实坐标，\(m\) 含墙内半面权和公共标量的平方根。跨步面损失就是对应两键的弦距平方的一半。\(C\) 为紧正半定核，保持函数非负，与同时点规对易。最大根可取非负本征列，再作点规平均仍非零，故 \(\|C\|=\|B\|\)。

给定全墙实坐标向量 \(\theta\)，定义 \(C_\theta(q,v)=C(q,v)e^{\theta\cdot(v-q)}\)。取全墙坐标维度的实高斯 \(\xi\sim N(0,\beta I)\)，有
\[
 e^{-\beta |v-q|^2/2+\theta\cdot(v-q)}
   =e^{|\theta|^2/(2\beta)}
       E_\xi\,e^{i\xi\cdot(v-q)}e^{-i\xi\cdot\theta/\beta}.
\]
所以先对两端原键分别积分，再对高斯变量取模并作 Cauchy，得
\[
 |\langle f,C_\theta h\rangle|
     \le e^{|\theta|^2/(2\beta)}
        \langle f,C f\rangle^{1/2}\langle h,C h\rangle^{1/2}.      \tag{RMP4}
\]
高斯变量只用于核分解。把 \(\theta\) 限在 \(I\)，沿段望远镜，再对余段的正迹付费，
\[
 E_{s,2T}e^{\sum_{e\in I}\theta_e\cdot\Delta_{j,e}}
    =\frac{\operatorname{Tr}(C_\theta^j B^{N-j})}{\operatorname{Tr}B^N}
    \le \rho_{N,j} e^{j|\theta|^2/(2\beta)} .
\]
左边取沿初端标架的弦差，轴规后即为端点坐标之差。再以 \(4|I|\) 个独立方差 \(t\beta/j\) 的实高斯坐标平均 \(\theta\)，即得 RMP3。没有把适应 \(V\) 的方向放入 RMP4。

在 SKT33 的每个 \(j<d\) 和每一层每一块 \(Q\)，令好段 \(\Omega\) 同时要求
\[
 \begin{aligned}
 \beta\!\sum_{e=(x,y),\,x\in Q}|\Delta_{j,e}|^2&\le C_p jL
                                               &&(1\le j<d),\\
 \beta\!\sum_{e=(x,y),\,x\in Q}v^{\rm t}_{j,e}&\le C_p L
                                               &&(0\le j<d),\\
 v^{\rm t}_{j,e}
   &=1-\Re(V_{j,e}a_{j,y}W_{j,e}^{-1}a_{j,x}^{-1}).
 \end{aligned}                                                       \tag{RMP5}
\]
第一行用 RMP3，第二行用 DX6，两式均可取 \(t=1/2\)。每次只用 \(O_p(L)\) 张面或长条，先定块常数，再定阈值。\(d=O(L^{1/3})\) 及 \(O(k)\) 层时并界仍给 \(\Pr(\Omega^c)=O_p(k^{-p})\)。倒读同理。以下 \(\Omega(r_0)\) 表在换元参数 \(r_0\) 处查第二行，第一行始终不变。

## 3　大角度较早衰减的换元

### 3.1　分块定角度上端

记 \(m_2(Q)=\sum_{x\in Q}(a_x^*)^2\)，\(E_Q=\sum_{e\subset Q}D_e\) 只计块内边。每层分别取
\[
 u_Q^2=m_2(Q)/L+E_Q,\qquad
 u_x=\max_Q u_Q\,\big(1-\operatorname{dist}(x,Q)/n_0\big)_+,
 \qquad u_Q^+=\max_{x\in Q}u_x .
\]
距离在二维周期格上计算，\(x\in Q\) 时 \(u_x\ge u_Q\)。有
\[
 \begin{aligned}
 \sum_Q (u_Q^+)^2+\sum_{e=(x,y)}|u_x-u_y|^2
    &\le C_p\sum_Q u_Q^2\le C_p(D/(\beta L)+E),\\
 \sum_{x:u_x>0}(a_x^*)^4/u_x^2&\le C_p D/\beta .
 \end{aligned}                                                     \tag{RMP6}
\]
确实每块只碰到有界个扩张块。单只锥函数的边差至多 \(u_Q/n_0\)，只在 \(O(n_0^2)\) 条边上非零。最大值的边差平方受各项差平方和控制。这一步避免在块边界上跳变。对第二式，球面距离满足 \(|a_x^*-a_y^*|^2\le C D_e\)，包括对数奇点。将 SKT14 第一式用于 \((a^*)^2\)，中位数至多两倍均值，边差和用 Cauchy，得
\[
       \sum_{x\in Q}(a_x^*)^4
       \le C_p\big(m_2(Q)^2/L+m_2(Q)E_Q\big)
       = C_p m_2(Q) u_Q^2 .
\]
逐块除以 \(u_Q^2\) 即可，零块略去。

### 3.2　横向面

对纯虚四元数 \(A\)，写 \(P_R A\) 为半径 \(R\) 闭球的欧氏最近点。取
\[
 \begin{aligned}
  t_j&=j/d,\qquad F_{0,x}=A_x,\qquad
  F_{j,x}=(1-t_j)P_{u_x/\sqrt{t_j}} A_x\quad(1\le j\le d),\\
  A_{j,x}&=\operatorname{Ad}_{P_{j,x}^{-1}} F_{j,x},\qquad
  a_{j,x}(r)=e^{r A_{j,x}}a_{j,x}.
 \end{aligned}                                                       \tag{RMP7}
\]
\(P_R\) 只有一个半径下标，\(P_{j,x}\) 仍为横键积。末墙固定。与 SKT33 相同，改变的全部时键以外只需读 \(c,g\) 及横键。固定它们后各墙时键可同时作保 Haar 换元。

对 \(a=a_x^*,u=u_x>0\)，标量曲线 \(f(t)=(1-t)\min(a,u/\sqrt t)\)，\(f(0)=a\)，满足
\[
  \int_0^1 |f'(t)|^2dt
   \le 2a^2+\frac{u^2}2\int_{\min(1,u^2/a^2)}^1 t^{-3}dt
   \le 2a^2+a^4/(4u^2).
\]
\(a=0\) 直接取零。每个横步上用 Cauchy，含从 \(0\) 出发的第一步，结合 RMP6 得
\[
      \beta \sum_{j<d,x}|F_{j+1,x}-F_{j,x}|^2\le C_p D/d .         \tag{RMP8}
\]
同点各 \(F_{j,x}\) 共轴。沿横向时间面实部循环移动两个指数，剩下的指数速度恰为这只差的搬运。所以 RMP8 支付全部横向时间面对数权二阶导的绝对值之和。

**离散复核。** 写 \(q_*=d u^2,\ z_0=a,\ z_j=\min(a,\sqrt{q_*/j})\) 对 \(j\ge1\)。相邻 \(x=z_j,\ y=z_{j+1}\) 若严格下降，则 \(j x^2\le q_*=(j+1)y^2\)。由此 \(q_*(x^2-y^2)\le x^2y^2\)，故 \(q_*(x-y)\le x^3\)，
\(q_*(x-y)^2\le x^4-y^4\)。对 \((d-j)z_j\) 的步差平方拆两项，用此式望远镜，可将积分证明中 \(a^4/(4u^2)\) 改为 \(2a^4/u^2\) 得到同阶 RMP8。[有限证明](Audit.lean) 从这两条相邻约束推至任意段总和。

### 3.3　切向面

记 \(N_{j,e}=|A_{j,x}-\operatorname{Ad}_{V_{j,e}}A_{j,y}|\)。先用球投影的不扩张性及共轭等变性，再把两只切向键搬到边尾比较逆共轭。由 SKT34 的第一行，同样有
\[
  N_{j,e}\le N_{0,e}+t_j^{-1/2}|u_x-u_y|
                     +2t_j^{-1/2}u_x|\Delta_{j,e}|\qquad(j\ge1).  \tag{RMP9}
\]
对任意 \(d\ge1\)，在 \(\Omega(r_0)\) 和 \(\mathcal G\) 上，\(E\le1\) 时有
\[
 \begin{aligned}
 \beta\sum_{j<d,e}N_{j,e}^2
   &\le C_p\{d(b+DE)+d(1+\log d)(D/L+b)
                    +d^2(D+L b)/\beta\},\\
 \beta\sum_{j<d,e=(x,y)}|A_{j,x}|^2 v^{\rm t}_{j,e}(r_0)
   &\le C_p\{D/\sqrt\beta+\sqrt{L D E}
                    +d(1+\log d)(D+L b)/\beta\}.
 \end{aligned}                                                       \tag{RMP10}
\]
第一行对 RMP9 三项分别平方。前两项用 RMP2、6 和 \(\sum_{1\le j<d}1/t_j\le d(1+\log d)\)。第三项逐块用 RMP5 第一行，每个 \(j\) 只付 \(C_p d L\sum_Q (u_Q^+)^2\)，因为 \(j/t_j=d\)。第二行 \(j\ge1\) 直接用 \(|A_{j,x}|^2\le u_x^2/t_j\) 和 RMP5 第二行。\(j=0\) 必须另算。此时 \(v^2\le2v\)，每点发两条正边，故本项至多
\[
 C_p\sqrt{\beta L}\sum_Q\left(\sum_{x\in Q}(a_x^*)^4\right)^{1/2}
    \le C_p\big(D/\sqrt\beta+\sqrt{LDE}\big)
\]
其中用 RMP6 证明中的四次矩及块间 Cauchy。

对一张切向时间面，写 \(A=A_{j,x}\)，\(B'=\operatorname{Ad}_{V_{j,e}}A_{j,y}\)，\(D'=B'-A\)，\(n=|D'|\)，\(U(r)=e^{r B'}U(0)e^{-r A}\)。用实部循环性，
\[
 \frac{d^2}{dr^2}\Re U(r)
       =\Re\{(-n^2+D'A-AD')U(r)\}.                                \tag{RMP11}
\]
括号来自 \(-A(B'-A)+(B'-A)B'\)。交换子纯虚，模至多 \(2|A|n\)。把 \(U(r)=e^{(r-r_0)B'}U(r_0)e^{-(r-r_0)A}\) 的中项换成一，费用为 \(\sqrt{2v^{\rm t}(r_0)}\)。剩下的两指数积一阶导模为 \(n\)。故 \(|r-r_0|\le1\) 时
\[
  \left|\frac{d^2}{dr^2}\Re U(r)\right|
   \le n^2+2|A|n\big(\sqrt{2v^{\rm t}(r_0)}+n\big)
   \le (2+2\pi)n^2+2|A|^2 v^{\rm t}(r_0).                         \tag{RMP12}
\]
把单步核 SKT2 的原密度沿这段相乘记为 \(b^{[d]}(r)\)，同墙两份半权只合成一份。RMP8、10、12 相加，得到
\[
 \left|\partial_r^2\log b^{[d]}(r)\right|
 \le C_p\!\left\{\frac{D}{d}+d(b+DE)+d(1+\log d)(D/L+b)
        +\frac{d^2(D+L b)}{\beta}+\frac D{\sqrt\beta}+\sqrt{LDE}\right\}.
                                                                    \tag{RMP13}
\]
这一步对给定好段上全部首墙配对一致，事件中的时间面按各自的 \(r_0\) 检查。没有对换元后任意 \(r\) 的边缘声称原圆概率界。

**两种取法。** 对 \(b\le r_*\)，取 \(d=\lceil r_*\rceil\)，用 RMP2 及 \(d^2(1+\log d)=O(L)\)，\(d^2 b=O(\beta)\)，得
\[
          |\partial_r^2\log b^{[d]}(r)|\le C'_p L b/r_* .         \tag{RMP14}
\]
对 \(D\le A L\) 另取固定整数 \(d_A\) 先使 RMP13 首项至多 \(L/8\)。再取 \(0<\delta_{A,p}\le1\) 使 \(E\le\delta_{A,p}\) 时，RMP13 的全上端至多 \(L/2\)，适用于充分细格。确实除以 \(L\) 后其余上端至多
\(C_{A,p,d_A}(E+\sqrt E+L^{-1}+\beta^{-1/2})\)。好事件常数可事先按全部 \(j\le\lceil r_*\rceil\) 选，最后 \(d_A\le\lceil r_*\rceil\)，没有常数循环。

## 4　把两种截取放进同一段原场词

先只取 \(b\le c_p r_*\)，其中 \(0<c_p\le1\) 使 RMP14 至多 \(L/2\)，另删 \(\mathcal G^c\)。按奇偶分组，以 \(\Lambda_c\) 积分
\[
    F_\pm=\int_\pm\mathbf1_{\Omega(1)}
            \,\frac{b^{[d]}(1)}{b^{[d]}(0)}\,d\Lambda_c .
\]
**指示在积分内。** 首墙左乘记作 \(L_\pm\)，其余时键按 RMP7 换元，则
\[
  V_{F_\pm}^{[d]}=L_\pm V_{\mathbf1_\Omega}^{[d]},\qquad
  \|V_{(F_++F_-)^2}^{[d]}\|\le\sqrt k\,\|B\|^d .                 \tag{RMP15}
\]
第一式中首墙时间面也已变元。第二式先对次概率作 Cauchy，再取 \(r_0=1\) 于 \(0,1,2\) 作二阶差分，用
\(b^{[d]}(1)^2/b^{[d]}(0)\le\sqrt k\, b^{[d]}(2)\)。丢掉事件后外推到二的首墙左乘仍保 Haar。删失 \(V_{\mathbf1_{\Omega^c}}^{[d]}\Pi\) 在**未改动**的普通圆上用 SKT35，算子范数为 \(O_{p,\lambda,s,T}(k^{-p/2})\)。首墙 \(\mathcal G^c\) 在 SKT9 按真实控制边缘支付。

若并入 \(D\le A L,E\le\delta_{A,p}\)，只对新增的配对用 \(d_A\)，后接 \(d-d_A\) 个空步。两组按同一 \(\Lambda_c\) 上互斥的区域分割。二阶矩计算先对整份次概率作 Cauchy，外推后每个分组接满 \(d\) 步，合并的首墙外推仍为收缩，故第二式不变。第一式取两项之和，坏段分开用 SKT35，空步在热窗上有界。由 SKT4–5，\(n=\lceil k^{3/4}\rceil\) 槽，\(m=\lfloor k^{1/12}\rfloor,\eta=m^{-2}\)，对所截 \(K^{\rm in}\) 有一对非负原词，和至多一，
\[
 \|\Pi(K^{\rm in}-V_{G_+}-V_{G_-}\tau)\Pi\|
   \le C_{\lambda,s,T,p,A}
       \{k^{-1/12}+nd/k+k^{-p/2}\}=o_*(1).                        \tag{RMP16}
\]
横宽 \(nd=o(k)\)，时间带只多所需的固定格边界。两组好段均按相同时间带查，不读私带外的配对。SKT1、28 随即适用。特别在 \(s=4\)，对 \(l\notin\{i,\tau i\}\) 写
\[
 d\mu_{il}=\xi_i(c,a,\omega)\xi_l(c,a',\omega)\,dc\,d\pi_c\,d\omega
\]
用非负 Gauss 平均代表，积分后的 \((c,a,a')\) 边缘正是 SKT28 的 \(M_{il}dc\,d\pi_c\)。则
\[
 \mu_{il}\{ b\le c_p r_*\ \text{或}\ (D\le A L,\ E\le\delta_{A,p})\}
       =o_*(1).                                                     \tag{RMP17}
\]
原不交代表换成点规平均只付 \(o_*(1)\)，由收缩性即得。ROT12 的独立上端穿面重叠 \(w\) 因而可同时要求 \(w<e^{-c_0 c_p r_*}\)。RMP17 的 \(A\) 每次固定，不得把它直接取成随格增长。

## 5　两条真横臂的中点

### 5.1　三个共同的归一分母

按 SKT19–21，给 \(c,a\) 后 \((\omega,u)\) 的密度为 \(H(c,a,\omega;u)^2/(Zp_T(c))\)，\(u\) 为对墙。在给定一只配对 \(c,a_{\rm src},a_{\rm tar}\) 后，取 \(j=\sigma\)。把对墙中心先移到第二只本墙端。多层时同一奇偶的两种整层翻法之积是点规，故可用 SKT7 逐层校正。于两份本墙同时作任意上端点规，\(\omega\) 换元保 Haar，热核在本墙端点规不变。于是这只 \(h_\sigma\) 等于无翻号的两端
\[
                a_- =e^{-A/2}a,\qquad a_+=e^{A/2}a
\]
之间的亲和度。确实 \(a_+a_-^{-1}=h\)，任选中点 \(a\) 都给同一值。点规可逐上端独立选，这里需要所改层两两不相邻。先按 \(g\) 推出配对，再给中点独立概率 Haar，不要求原先的配对源边缘是 Haar。

取横周长 \(2T\) 的真实普通圆，\(d<Tk\)。从本墙往对墙的两条臂各取起首 \(d\) 步，倒读臂的横键取逆。对两条臂**同时**用 RMP7，首墙只改一次，左右各担一份半权。两臂内部其余时键按各自横键作保 Haar 换元，对墙、首墙的 \(\omega\) 和其它原键不动。在 \(c,a_\pm\) 下，全部其余原键条件密度拉回后记 \(p_\pm\)，给 \(c,a\) 时记 \(p_0\)。三只分母均为 \(Zp_T(c)\)，由 \(a\mid c\) 恰为 Haar。这里是在整圆上归一，两条开臂都没有单独归一。

在 \(\mathcal G,\ b\le r_*\) 上，若两条臂中点的 \(\Omega(0)\) 均成立，RMP14 在 \([-1/2,1/2]\) 逐臂给
\[
 \sqrt{p_-p_+}\ge p_0\, e^{-C_p L b/r_*}.                         \tag{RMP18}
\]
确实若一臂对数二阶导绝对值至多 \(M\)，其两端平均与中点之差至多 \(M/8\)。两只端律边缘化至 \((\omega,u)\) 后亲和度只增。故将右端在好段上积分即可给 \(h_\sigma\) 下端。按 \(p_T(c)dc\,d\Lambda_c(g)\,da\) 平均，首墙和两臂坏集的遗漏至多 \(O_p(k^{-p})\)。因为此时 \(a\) 是中点，坏集和中点全场密度均不读 \(g\)，且 \(z(c)\le1\)。

### 5.2　截断和正热窗输出

对 \(b\le r_*\) 的损失先按 \(\min(1,C_p L b/r_*)\) 收费，其他配对按一收费。充分晚 \(r_*\ge1,\ L/r_*\ge1\)，故
\[
 d_T\le E_{p_T}\int\min(1,C'_p L b/r_*)\,d\Lambda_c
                 +O_p(k^{-p})
      \le C'_p(L/r_*)E_{p_T}\int\min(1,b)d\Lambda_c+O_p(k^{-p}).
                                                                    \tag{RMP19}
\]
这里 \(C'_p\ge1\)，第二步分别看 \(b\le1\) 和 \(b>1\)。SKT10 及 \(1-z\le1-J\) 给 RMP1。没有用未截断的 \(E_{p_T}\int b\)。

若 RMP19 首项和 \(E_{p_T}(1-z)\) 均趋零，SKT29 及补足到恒等项的误差至多
\(\lambda^{-T}\sqrt Z\,(\sqrt{2d_T}+\sqrt{E_{p_T}(1-z)})\)。只保留输入热窗，输出施加 \(P_{\rm G}\)。若原收缩与点规对易，可略去 \(P_{\rm G}\)。对四处不交近首列先换成 Gauss 平均并投到包含整个簇的固定正热窗，二范损失消失。补后两只乘法系数非负和一，按原列不交及同组短带等律即得 \(A_C+B_C=1\)。若要传到其它固定圆，先对 RMP19 的**有界控制报告**及 \(1-z\) 用 [LCT23](../physical-contiguity242/README.md)，保持支撑及正余隙。无需跨形状保留幂速率。无速率的 \(E_{p_T}(1-J)\to0\) 本身仍未给这一结论。

### 5.3　等速版本的独立核查

若沿 SKT33 不截角，令 \(m=\lceil\log(2+\beta)\rceil,\ R=(\beta/m^2)^{1/4},\ d=\lceil R\rceil,\ b\le R\)。把 RMP5 首行换成每步横面损失 \(v_{j,e}\) 的 \(\beta\sum_{x\in Q}v_{j,e}\le C_p L\)，两类都用 DX6。对块内中位数 \(M\)，\(f=(a^*-M)_+\)，\(f^i\) 的中位数可取零。用 SKT14 和边差的 Cauchy 得
\[
  \big(\operatorname{avg}_Q f^{2i}\big)^{1/2}
    \le C i\sqrt{E_Q}\big(\operatorname{avg}_Q f^{2i-2}\big)^{1/2}.
\]
零次幂取一。迭代、取根、加回中位数，可得
\(\| (a^*)^2\|_{L^m(\operatorname{avg}_Q)}\le C_p(m_2(Q)/L+m^2 E_Q)\)。
两类面损失均在 \([0,2]\)，共轭指数均值范数至多
\(C_p\beta^{-1+1/m}\le C'_p/\beta\)，故每个 \(j\) 的加权面和
\(\beta\sum_{e=(x,y)}(a_x^*)^2(v_{j,e}+v^{\rm t}_{j,e}(r_0))\)
至多 \(C_p(D/\beta+L m^2 E)\le C'_p L b/R^4\)。SKT34 前两行加 RMP12 给出
\[
 C_p\{L b/d+d b+d L b^2/\beta+d^3 L b/R^4\}\le C'_p L b/R .
\]
因此等速候选的中点及外推也成立，外推时仍须将 \(\Omega(1)\) 放入积分。RMP14 用 RMP3 与截角替换了这里的横面逐步求和和高次矩。

## 6　只读真实上端和一维隐藏报告的上界

以下固定 \(s=4,\ T>0\)，仍用同一只完整普通圆，**不要求近保权**。可先把目标时键 \(a'\) 换成逐层校正的 \(z_\ell a'\)，下文条件律中的 \(a'\) 按这一约定。确实在整圆各横墙上同时翻相应整层时键，所有面权、首墙 \(c,W\) 和其它未改墙键均不动，因此两种目标的首墙余键边缘完全相同。\(D_e,\pi_c,\mu_{il}\) 仍按原配对计算。RMP20–25 也允许在给 \(c,a,a'\) 后事前任选一套整层号，不用 \(W\) 选择。RMP26 取 SKT7 的号，只读 \(c,g\)。这样精确中心配对可取 \(\chi=0\)。

给 \(c,a\) 后，所有其余原键分成同墙上端 \(W\) 和剩余 \(R\)，记原条件概率为
\(p_a(W,R)=p_a^W(W)p_a^{\rm hid}(R\mid W)\)，\(c\) 省写。给相同的 \(c\) 和同一只配对 \(a,a'\)，定义
\[
 \begin{aligned}
 d\gamma&=\sqrt{p_a^W p_{a'}^W}\,dW,\qquad
 e^{-\chi}=\int\sqrt{p_a^{\rm hid}p_{a'}^{\rm hid}}\,dR,\\
 d\nu&=e^\chi\sqrt{p_a^{\rm hid}p_{a'}^{\rm hid}}\,dR,\qquad
 d\Gamma=p_T(c)\,dc\,d\pi_c\,d\gamma .
 \end{aligned}
\]
\(\chi=\chi(c,a,a',W)\ge0\)，\(\nu\) 是给 \(W\) 后的概率。有限格正权使这些量均可按实际条件密度取可测版本。和 SKT18 一样，\(\chi\) 只需一维条件报告
\[
 s_R=\beta\sum_x(a'_x-a_x)\cdot d_x(R,c),\qquad
 \chi=\tfrac12\log E_{p_a^{\rm hid}} e^{s_R}
                      -\log E_{p_a^{\rm hid}}e^{s_R/2}.
\]
\(d_x\) 是两只横向时间面给该时键的四元数系数和。给定 \(W,c\) 后，其余穿面项都是常数，故两只隐藏密度之比为 \(e^{s_R}/E_{p_a^{\rm hid}}e^{s_R}\)。报告是一只标量，仍需其条件分布。

对每个 \(e\) 定义 \(A_e\) 为实际 \(W_e\) 相接的六张面中至少一张损失达到
\(u_0=\min(\epsilon_0^2/8,\epsilon_0/16)>0\)，其中 \(\epsilon_0\) 取自 ROT13e。写
\[
  F_a=\sum_e D_e\,P_a(A_e\mid c,a,W),\qquad
  F_{a'}=\sum_e D_e\,P_{a'}(A_e\mid c,a',W),\qquad \Phi=F_a+F_{a'} .
\]
分别按两个实场计算，\(F_a,F_{a'}\) 中的 \(D_e\) 都来自同一份配对。则有一个与 \(K\) 无关的常数 \(\rho>0\)，使
\[
 \boxed{\quad
 \int\exp\!\left\{\rho E+
       \rho\beta\big(E-e^\chi\sqrt{E\Phi}\big)_+-\chi\right\}\,d\Gamma
    \le E_{p_T}z\le1 .
 \quad}                                                            \tag{RMP20}
\]
第一项包括大弦。该界也对每个固定 \(c,a,a'\) 成立，换 \(d\Gamma\) 为 \(d\gamma\)，右端为一。

证明。沿 SKT13 写 \({\cal B}_e=\{|y_e/(6\beta)-B_e(a)|>\epsilon_0\}\)，其中 \(B_e(a)=a_x^{-1}V_e a_y\)，\(y_e\) 是给其它键后 \(W_e\) 的实际指数参数。置
\[
    U=E+\beta\sum_{e:\,D_e\le\epsilon_0,\,{\cal B}_e^c}D_e .
\]
先给 \(R\)，按 ROT13f 证明中的逐色条件积分及 Hölder，不作最后两次 Cauchy，就有
\[
           \int e^{\rho U}\sqrt{p_a(W,R)p_{a'}(W,R)}\,dW\,dR\le1. \tag{RMP21}
\]
确实同色不共面，每色的费用不读本色键，改变的参数差是 \(\beta(B_e(a')-B_e(a))\)。颜色数有固定上端。给 \(R\) 后的两只条件律各自归一，末后 \(R\) 边缘的亲和度至多一。

若 \(A_e\) 在源端不发生，六个单位系数均距实际 \(W_e\) 小于 \(\sqrt{2u_0}\)，其中一只是 \(B_e(a)\)，故 \({\cal B}_e\) 不发生。又因 \(D_e=2|B_e(a)-B_e(a')|^2\le8(v^{\rm t}_{0,e}(a)+v^{\rm t}_{0,e}(a'))\)，\(D_e>\epsilon_0\) 强迫至少一端 \(A_e\) 发生。令
\(J_0=\sum_{D_e>\epsilon_0\ {\rm 或}\ {\cal B}_e}D_e\)，则在 \(\nu\) 下
\[
 E_\nu J_0\le e^\chi\sqrt{E\Phi}.
\]
具体地，把 \(D_e>\epsilon_0\) 的边按两端可见时间面指派给损失大的一端，其余只指派给源端。每条边按 Cauchy 以指派端的条件坏概率平方根控制，再对边按 \(D_e\) 作 Cauchy。**每条边只指派一次**。由 \(U=E+\beta(E-J_0)\) 及 \(J_0\le E\)，对 RMP21 给 \(W\) 后用 Jensen 即得 RMP20。

### 6.1　从真实条件律到原列

对任意 \(c,a,a',W\) 的事件 \(S\)，有一致上端
\[
       \mu_{il}(S)\le C_T\Gamma(S)+o_*(1).
                                                                    \tag{RMP22}
\]
把两只 \(\xi\) 各投到包含近首簇的固定正热窗，积分误差按收缩性为 \(o_*(1)\)，即使事件读入 \(\omega\) 也可先对差取绝对值再去掉事件。任一投后列的点值绝对值平方至多
\(\lambda^{-2T}\int H(q,u)^2du=\lambda^{-2T} Z p_T(c)p_a^\omega(\omega)\)，其中 \(p_a^\omega\) 是同墙余键的真实条件密度。乘两项，在给定 \(W\) 后积去其余 \(\omega\)，Cauchy 即给 RMP22，\(C_T\) 可取 \(\lambda^{-2T}Z\) 的共同上端。这里只比较事件，未把无界指数乘进原列逼近误差。

## 7　非中心时的两项必要费用

先控制 \(D/L\)。普通真实全场上，令 \(\mathcal G_1\) 为 SKT13–15 的铺块好事件。每块保有固定比例的两环良好点，并且每块内 \({\cal B}_e\) 至多 \(C_pL/\beta\) 条。遗漏 \(O_p(k^{-p})\)，只读源端全场，不读 \(a'\)。对每个固定 \(B_0\ge1\)，在 \(\mathcal G_1\) 上
\[
     U\le B_0\quad\Longrightarrow\quad
     D\le A(B_0)L,\qquad A(B_0)=C_p B_0(1+B_0)^2 .                \tag{RMP23}
\]
证明时再删去 \(D_e>\epsilon_0\) 的边，合共至多 \(B_0/\epsilon_0\) 条。因 \(B_0\) 先固定、\(\beta,L\to\infty\)，删去碰到两类坏边的两环后，每块仍有固定比例好点。其余内边的 \(D_e\) 总和至多 \(B_0/\beta\)，所有边的总和至多 \(B_0\)。按 SKT14 的中位数证明及好点环下端，
\[
 H_g\le C_p\{(\beta+L)B_0/\beta+(L/\beta+B_0)B_0\}
       \le C'_p(L/\beta) B_0(1+B_0).
\]
按层用 ROT13c 再相加，\(|A|^2\le C|e^A-I|^2\) 对主角成立，SKT7 的角平方极小值只会更小，即得 RMP23。这里不再要求 \(U\) 小于一。

固定 \(C\ge0\)，在 \(\chi\le C\) 部分可用
\(d\gamma\le e^C\int\sqrt{p_a p_{a'}}\,dR\,dW\)。
对 \(\{D>A(B_0)L\ {\rm 或}\ E>B_0\}\) 用 RMP23 和 RMP21。源端坏集在整份联合亲和度下按 Cauchy 至多付
\((E_P \mathbf1_{\mathcal G_1^c}r_c(a))^{1/2}=O_p(k^{-p/4})\)，因为 SKT12 的行和 \(r_c\) 有 \(E_P r_c(a)^2\le1\)。不声称 \(\pi_c\) 的源端是 Haar。取 \(\delta=\delta_{A(B_0),p}\) 如 RMP17，在 \(l\notin\{i,\tau i\}\) 时得到
\[
 \mu_{il}\{\chi\le C,\ E\notin(\delta,B_0]\}
       \le C_T e^{C-\rho B_0}+o_*(1).                             \tag{RMP24}
\]
若 \(\chi\le C,\ E>\delta,\ \Phi\le e^{-2C}E/4\)，RMP20 的正部至少为 \(E/2\)，所以该项质量至多
\(C_T e^{C-\rho\beta\delta/2}+o_*(1)\)。合并得
\[
 \boxed{\quad
 \mu_{il}\big\{\chi\le C,\quad
       [ E\notin(\delta,B_0]\ {\rm 或}\ \Phi\le e^{-2C} E/4 ]\big\}
   \le C_T e^{C-\rho B_0}+o_*(1).
 \quad}                                                            \tag{RMP25}
\]
给定 \(C\) 和要求的绝对遗漏，先取 \(B_0\) 足够大，后定 \(\delta>0\)，最后取星限。RMP25 在这套次序下对所有 SKT6 收缩一致。

### 7.1　把判据再降到首墙配对上

写
\[
  r_e(c)=P_{4,2T}(A_e\mid c),\quad
  G(c,g)=\frac{\sum_eD_e r_e(c)}{E},\qquad
  H_C(c,a,a')=P_a^W\{\chi>C\mid c,a\},
\]
\(E=0\) 时 \(G=0\)。\(A_e\) 是原面损失的事件，故同时上端点规给 \(P(A_e\mid c,a)=r_e(c)\)，目标端相同。\(H_C\) 也只依赖 \(c,g\)，用同一点规在两只条件律及隐藏报告中同时换元即可。只需按实际条件律计算一维报告，\(G\) 用每只上端键周围的六个面。

任取 \(h_0,g_0>0\)。由 RMP25 和 Cauchy，
\[
 \boxed{\quad
 \begin{aligned}
 &\mu_{il}\{H_C\le h_0,\quad
          [ E\notin(\delta,B_0]\ {\rm 或}\ G\le g_0]\}\\
   &\le C_T\big(e^{C-\rho B_0}+\sqrt{h_0}
                      +2\sqrt{8e^{2C}g_0}\big)+o_*(1).
 \end{aligned}
 \quad}                                                            \tag{RMP26}
\]
确实按 \(d\gamma\) 积分，\(\chi>C\) 的质量至多 \(\sqrt{H_C}\)。在 \(\delta<E\le B_0\) 上若 \(\Phi>e^{-2C}E/4\)，至少一端 \(F>e^{-2C}E/8\)，在该端的 \(W\) 律下由 Markov 至多 \(8 e^{2C}G\)，转给 \(d\gamma\) 再开平方。RMP22 及 \(E_{p_T}z\le1\) 即得。

因此对任意 \(C\) 及任意小的绝对遗漏，可先选定 \(B_0,h_0,g_0,\delta\)，使非中心质量除这份遗漏外必须有 \(H_C>h_0\)，或者有 \(\delta<E\le B_0,\ G>g_0\)。可再要求 RMP17 的 \(b>c_p\beta^{1/3}\)。在第二种情形，至少 \(g_0/2\) 比例的 \(D_e\) 落在 \(r_e(c)>g_0/2\) 的边上，取 \(g_0<1\)。对每条事前指定的边，DX6 给
\[
        E_{p_T} r_e(c)\le 6\cdot 2^{3/2} e^{-\beta u_0/2}.
\]
若 \(H_C\) 的均值在 \(C\to\infty\) 后消失，且 \(G\) 的均值趋零，两者均按 \(p_T(c)dc\,d\pi_c\) 计算，RMP26 排除全部非中心元。应用时先固定遗漏、取大 \(C\) 控制 \(\chi>C\) 的**总** \(\Gamma\) 质量，再用 RMP25 和 \(G\) 的均值。单边尾界没有控制按 \(c\) 选取的梯度分布。没有证明这些新增费用自动消失，也没有证明原列组连通、\(|C|\le2\)、普通全尾分支的选择或杨–米尔斯质量隙。

### 7.2　隐藏报告可再压到相接的横面

还可在 RMP20、24–26 中把 \(\chi\) 换成下述**逐点不增**的 \(\chi_\partial\)，\(F_a,F_{a'},G\) 均不变。设 \(I=\{e:D_e>0\}\)，固定 \(c,a,a'\) 后它与 \(W,R\) 无关。在 \(R\) 中只保留
\[
 Y_\partial=\big(\omega\setminus W,\ (S_e^+,S_e^-)_{e\in I}\big).
\]
\(S_e^\pm\) 是 \(W_e\) 两侧 \(x,y\) 或 \(x,z\) 面给 \(W_e\) 的两个单位四元数系数，分别保留。给 \(c,W\) 后，两只隐藏条件律在 \(Y_\partial\) 上的亲和度记作 \(e^{-\chi_\partial}\)。边缘化给 \(0\le\chi_\partial\le\chi\)。可只在 §6 标量报告中把 \(e^{s_R}\) 换成 \(E_{p_a^{\rm hid}}(e^{s_R}\mid Y_\partial)\)，再按同一公式计算。这里先平均指数，再开平方。

证明。先给 \(Y_\partial,W_{I^c}\)。每一张碰到 \(W_I\) 的墙内面，给这些记录和 \(W_I,c,a\) 后完全确定。碰到 \(W_I\) 的横面只通过两只系数作用，系数不读 \(W_I\)。所以 \(W_I\) 的条件律与给齐全部隐藏键时相同，逐色积分仍给 RMP21，底改为 \((W,Y_\partial)\) 的联合律。对保留的报告用同一原 Haar 推前为底。两端有限格严格正权保证互相绝对连续。\(U\) 和 \(I\) 内各 \(A_e\) 在此报告上均可读，故 RMP20 的证明保持原费用。RMP23 中只需标记 \(I\) 内的坏边，\(I^c\) 内 \(D_e=0\) 的边均可按好边计算，坏数不会增加。因此 \(\mathcal G_1\) 的遗漏仍受同一源端全场坏事件支配。其余各步不变，RMP26 里的 \(H_C\) 换成 \(P_a^W\{\chi_\partial>C\mid c,a\}\)。同一报告纤维内的其余隐藏差异不再付费。

## 8　真实上端的统一矩阵上界

可以直接用上端**前两阶矩**做另一项检验。它不要求 \(H_C\) 小，允许对整份 SKT6 收缩同时取上界。这里可回到任一固定 \(s,T>0\) 的本圆。给 \(c\) 后，记
\[
        Y_e=a_x W_e a_y^{-1},\qquad m_e=E(Y_e\mid c),\qquad
        \Sigma=\operatorname{Cov}((Y_e)_e\mid c)
\]
为所有 \(4|I|\) 实坐标的条件均值和协方差，\(I\) 此处为所改层全部正边。由上端点规，给 \(c,a\) 后 \(Y\) 的律 \(P_c\) 对所有 \(a\) 相同。定义正交作用
\[
       (U_g y)_e=g_x^{-1}y_e g_y .
\]
在源端标架 \(Y\) 下，目标上端的律为 \((U_g)_*P_c\)。若逐层改中心号，\(U_g\) 不变。写 \(h^W(c,g)=\int d\gamma\)。对任意确定的正实数 \(w_e=w_e(c)\) 满足
\(\Sigma\preceq\operatorname{diag}_e(w_e I_4)\)，有
\[
 \boxed{\quad
      h^W(c,g)^2
      \le\left(1+\tfrac14\sum_{e=(x,y)}
                   \frac{|m_e g_y-g_xm_e|^2}{w_e}\right)^{-1}.
 \quad}                                                            \tag{RMP27}
\]
例如总可取 \(w_e=\|\Sigma\|_{\rm op}\)，有限格正密度使其为正。分边给不同上端可减轻少量大方差的影响。

证明。设两个概率密度平方根为 \(p,q\)，亲和度 \(h=\langle p,q\rangle\)。任意实读数 \(f\) 的均值为 \(u,v\)，标准差为 \(s,t\)。则
\[
  |u-v|h
  \le |\langle (u-f)p,q-hp\rangle|
      +|\langle p-hq,(f-v)q\rangle|
  \le(s+t)\sqrt{1-h^2}.
\]
因为两项内积相加恰为 \((u-v)h\)。取
\(f(y)=\sum_e (m_e-(U_gm)_e)\cdot y_e/w_e\)，均值差正是 RMP27 的和式，两只方差均不超过该和式，因分边标量二次型与 \(U_g\) 对易。和式为零时用 \(h\le1\)。也可在所有线性读数上直接优化
\((u-v)^2/(s+t)^2\)，无需先求分边方差上端。

### 8.1　一只与被试操作无关的下端矩阵

对任意四元数向量场 \(v=(v_x)\) 令
\[
       (\nabla_M v)_e=M_e v_y-v_x M_e,\qquad
       \kappa_w(c)=\inf_{\|\nabla_V v\|_2=1}
                             \sum_e |(\nabla_m v)_e|^2/w_e .
\]
这是两只实半正定矩阵的比较，等于使
\(\nabla_m^*\operatorname{diag}(w_e^{-1}I_4)\nabla_m
\succeq \kappa_w\nabla_V^*\nabla_V\)
成立的最大常数。可在稠密有理向量上取非零分母的比值下确界，因而可测。没有用两矩阵的零空间相同。应用到 \(v=g\)，有 \(\|\nabla_Vg\|_2^2=E/2\)。于是
\[
 \sup_{\{g:\ \beta E>c_p\beta^{1/3}\}}h^W(c,g)
 \le \left(1+\frac{c_p\kappa_w(c)}{8\beta^{2/3}}\right)^{-1/2}.
                                                                    \tag{RMP28}
\]
空集的上确界约定为零。上界对任意事前指定的可测权 \(w(c)\) 成立。

现在取 RMP16 的原词，哪怕 **\(K\) 整只都没有截取**，也有
\[
 \boxed{\quad
 \begin{aligned}
 \|\Pi(K-V_{G_+}-V_{G_-}\tau)\Pi\|
   &\le {\rm err}_{16}
       +\lambda^{-2T}Z E_{p_T}
          \int_{\rm out} h^W(c,g)\,d\Lambda_c(g)\\
   &\le {\rm err}_{16}
       +\lambda^{-2T}Z E_{p_T}
             \left(1+\frac{c_p\kappa_w(c)}{8\beta^{2/3}}\right)^{-1/2}.
 \end{aligned}
 \quad}                                                            \tag{RMP29}
\]
\({\rm out}\) 为 RMP16 所截区域的补集，首墙坏场费用已在 \({\rm err}_{16}\) 内。第一行只需对两只热窗单位列逐点用 RMP22 的证明，再对 \(\omega\) 积分。原收缩及其任意配对掩膜都用同一上端。若在真实边缘下
\(\kappa_w(c)/\beta^{2/3}\to\infty\) 依概率成立，则 SKT1、28 和双窗原词逼近对**所有** SKT6 操作成立。反之若非中心元严格为正，则在 \(s=4\) 的每一只固定参考圆上，除任意小的绝对质量，必须有
\(\kappa_w(c)\le C\beta^{2/3}\)。确实对补集直接用第一行和 RMP28，再令 \(C\) 增长。也可把 RMP27 中的和式本身限在固定大常数内。

这一步只在删失项估计中使用 \(m,\Sigma\)，原词不必读条件矩阵。若取共同方差上端，矩阵判据等价于
\(\beta^{2/3}\|\Sigma\|_{\rm op}/\kappa_{\mathbf1}\to0\) 依概率，零分母按无穷。DX6 虽能控制点上 \(E|Y_e-V_e|^2\)，尚未给出这对矩阵的相对下端。

## 9　上端键相接的横向面必须抵消切向位移

以下给一项不对 \(W\) 积去其余墙键的检验。先把 \(\omega\) **整份保留**，写
\(d\gamma_\omega=\sqrt{p_a^\omega p_{a'}^\omega}\,d\omega\)。给完整本墙后，\(W_e\) 相接的两只横向面给它的四元数单位系数之和记 \(S_e\)，
\(\bar S_e(q)=E(S_e\mid q)\)。这两张面是 \(x,y\) 或 \(x,z\) 面，随横向臂交换而互换。写
\[
 \begin{aligned}
   \Delta_e&=B_e(a')-B_e(a),\qquad P_w z=z-(w\cdot z)w,\\
   M&=\sum_e |P_{W_e}\Delta_e|^2,\qquad
   J_a=\sum_e P_{W_e}\Delta_e\cdot \bar S_e(c,a,\omega),\\
   R&=M-J_a+J_{a'} .
 \end{aligned}
\]
\(J_{a'}\) 用的是同一只 \(\Delta\)，两只 \(J_a,J_{a'}\) 与 ROT10 独立上端 \(J\) 无关。则有绝对常数 \(C_1\)，对每只固定配对及任意 \(v>0\)
\[
     \int_{\{|R|\ge v\}}d\gamma_\omega
           \le 2\exp\big(-\beta v^2/(C_1 E)\big)\qquad(E>0).       \tag{RMP30}
\]
这给出有方向的限制。非中心元除任意小的绝对质量外必须满足
\[
     |R|/E\le C/\sqrt{\beta E}\le C'\beta^{-1/6}.                 \tag{RMP31}
\]
此处用 RMP22 在整份 \(\omega\) 上的版本和 RMP17。单独检查某一张相邻面不含这种符号信息。

**证明。** 在每个 \(W_e\) 的三球上同时取流 \(\dot w=P_w\Delta_e\)，给 \(c,a,a'\) 后向量 \(\Delta_e\) 固定。其速度至多 \(|\Delta_e|\)，加速度至多 \(2|\Delta_e|^2\)，Haar 散度为 \(-3w\cdot\Delta_e\)，由切平面上取迹即得。将实际条件全场密度沿流拉回并乘上 Jacobian，记对数在零处的导数 \(G_a\)。每一时刻对数密度连同 Jacobian 的二阶导绝对值至多 \(C\beta E\)。确实每面至多四根动键，乘积的二阶项按各键 \(|\Delta_e|^2\) 求和，交项用两平方和，每键共六张面。Jacobian 的对数二阶导只付 \(3\sum_e|P_{W_e}\Delta_e|^2\)。这里 \(\beta\ge1,\sum_e|\Delta_e|^2=E/2\)。

任意实流时 \(t\) 的拉回总质量仍为一，故
\(E_{p_a}e^{tG_a}\le e^{C\beta E t^2/2}\)。条件于 \(\omega\) 取 Jensen，\(\bar G_a=E(G_a\mid c,a,\omega)\) 保留同一上端。对目标端用完全相同的流。在同一 \(\omega\) 上，所有不含改动时键的墙内项及散度相消。所改层不相邻使 \(W_e\) 恰有一只相接的改动穿面，故
\[
                 \bar G_{a'}-\bar G_a=\beta R .
\]
其它相接横向面的差保留在 \(J_{a'}-J_a\) 中。Cauchy 给
\(\int e^{t\beta R}d\gamma_\omega\le e^{2C\beta E t^2}\)，分别优化正负 \(t\) 得 RMP30。

### 9.1　去掉与两端共同的条件均值

以源端标架取 \(a=\mathbf1\)，在 \(c\) 下写
\[
 \begin{aligned}
   Z_e^{\rm x}&=P_{W_e}\bar S_e(c,\mathbf1,\omega),\quad
   m^{\rm x}=E(Z^{\rm x}\mid c,\mathbf1),\quad
   \Sigma^{\rm x}=\operatorname{Cov}(Z^{\rm x}\mid c,\mathbf1),\\
   D^\pm&=(U_{g^{\pm1}}-I)V,\qquad
   m_J=\langle D^++D^-,m^{\rm x}\rangle,\qquad
   Q_\pm=\langle D^\pm,\Sigma^{\rm x}D^\pm\rangle,\\
   v_c&=E^{-1}\sum_e D_e\,E(v^{\rm t}_{0,e}\mid c).
 \end{aligned}
\]
\(E>0\)。分别用源端和目标端的上端点规，\(J_a,-J_{a'}\) 在各自真实条件律下的均值之和恰为 \(m_J\)，方差为 \(Q_+,Q_-\)。因为同时规变把 \(W_e\) 与 \(S_e\) 作同一正交变换，源端把 \(\Delta\) 变成 \(D^+\)，目标端把 \(-\Delta\) 变成 \(D^-\)。即使每端的均值都大，其和仍可先精确写成
\[
  m_J=-\langle(U_g-I)V,(U_g-I)m^{\rm x}\rangle .
\]
这一式用 \(U_{g^{-1}}=U_g^*\)。

在 \(m_J\le E/8\) 时有
\[
   \int d\gamma_\omega
       \le 2e^{-c_1\beta E}
         +2\sqrt{8v_c}+\frac{16(\sqrt{Q_+}+\sqrt{Q_-})}{E}.       \tag{RMP32}
\]
证明。因 \(\Delta_e\) 与两只 \(B_e\) 的和正交，
\[
 (\Delta_e\cdot W_e)^2
    \le (D_e/2)\big(v^{\rm t}_{0,e}(a)+v^{\rm t}_{0,e}(a')\big).
\]
两端 \(D_e\) 加权时间面损失和若不超过 \(E/4\)，则 \(M\ge3E/8\)。否则至少一端超过 \(E/8\)，该端 Markov 及 Cauchy 给第二项。再删 \(|R|\ge E/8\)，用 RMP30 支付第一项。其余有 \(J_a-J_{a'}>E/4\)，两端各自减去均值后至少一端的正偏差超过 \(E/16\)。Chebyshev 再 Cauchy 得末项。RMP29 第一行可把 \(h^W\) 直接换成 \(\int d\gamma_\omega\)，所以 RMP32 也可用于真实热窗上界。以上未假定两只横臂的条件独立性延续到对墙被积去之后。

### 9.2　只读本墙的两只协方差和一只有符号矩阵

还有一条直接在本墙上使用的合并判据。给 \(c,a,\omega\)，记 \(L_e\) 为 \(W_e\) 相接的**四只墙内面**给该键的四元数单位系数和，包含 \(B_e(a)\)。定义只读墙内原键的向量
\[
   \mathcal T_e(q)=(3/\beta)W_e-P_{W_e}L_e,\quad
   m^{\rm w}=E(\mathcal T\mid c,a=\mathbf1),\quad
   \Sigma^{\rm w}=\operatorname{Cov}(\mathcal T\mid c,a=\mathbf1).
\]
对任意固定实方向用 §9 的流，拉回概率总质量的一阶导为零，得到 \(m^{\rm w}=m^{\rm x}\)。更具体地，对任意方向 \(d'\) 有
\(\bar G_a(d')=\beta\langle d',P_W\bar S-\mathcal T(q)\rangle\)。
\(\mathcal T_e\) 可直接按 \(Y_e=a_xW_ea_y^{-1}\) 同样变换，不需选定零测条件值。方差不必相同。以下使用
\[
 \lambda_0=\|\Sigma\|_{\rm op},\quad
 \lambda_1=\|\Sigma^{\rm w}\|_{\rm op},\quad
 D_0^2=E/2=\|\nabla_Vg\|^2,\quad h=\int d\gamma_\omega .
\]
对 \(E>0\) 置
\[
   K_0=\|\nabla_mg\|^2/D_0^2,\qquad
   A_0=\langle\nabla_Vg,\nabla_{V+m^{\rm w}}g\rangle/D_0^2.
\]
第一项检验条件上端均值的位移，第二项检验横向系数能否反向抵消。两项有**同一只**上端
\[
 \boxed{\quad
      h^2 K_0\le 4\lambda_0/D_0^2,\qquad
      h\,|A_0|\le K_0+\lambda_0+2\sqrt{\lambda_1}/D_0 .
 \quad}                                                            \tag{RMP33}
\]

第一式用 \(h\le h^W\) 和 RMP27。对第二式，在同一 \(\omega\) 上，\(L_e\) 只有一项改变，故
\[
   \langle\Delta,\mathcal T(c,a,\omega)-\mathcal T(c,a',\omega)\rangle=M .
\]
这一次是逐记录恒等式。左侧两项分别在各自的真实律下取有符号均值，和为 \(m_J\)，由 §9.1 的同一标架计算。按 RMP27 的中心化 Cauchy，得
\[
    \left|\int M\,d\gamma_\omega-hm_J\right|
           \le 2D_0\sqrt{\lambda_1}\sqrt{1-h^2}.
\]
另有 \(D_0^2-M=\sum_e(\Delta_e\cdot W_e)^2\) 非负。在源端标架，\(\Delta\) 变成 \(D^+\)。对均值部分逐边有
\[
 |D_e^+\cdot m_e|
     =|V_e\cdot((U_g^*-I)m)_e|
     \le |((U_g-I)m)_e|
\]
因为每条边上的左右乘法均为正交变换。这里 \(D_e^+\) 是 \(D^+\) 的分量。对方差部分用 \(\lambda_0\) 即可。故源端的 \(E(D_0^2-M)\le D_0^2(K_0+\lambda_0)\)，目标端换 \(U_g\) 为 \(U_g^*\) 有相同上端。Cauchy 给 \(d\gamma_\omega\) 上同一积分界。再用
\(D_0^2-m_J=\langle\nabla_V g,\nabla_{V+m^{\rm w}}g\rangle\)
即证。这里无需每条边的条件时间面损失均小。

定义 \(a_*(c)\) 为使下式对**任意四元数场** \(v\) 成立的最大常数，若不存在有限下界取 \(-\infty\)。
\[
 \|\nabla_m v\|^2+
       \langle\nabla_Vv,\nabla_{V+m^{\rm w}}v\rangle
       \ge a_*(c)\|\nabla_Vv\|^2 .
\]
这是用实对称部分的一次矩阵比较。取 \(v=g\)，按 RMP33 和 \(0\le h\le1\)，得
\[
 \boxed{\quad
 a_*(c)>0\ \Longrightarrow\
     h^3 \le
     \frac{8\lambda_0/D_0^2+\lambda_0+2\sqrt{\lambda_1}/D_0}{a_*(c)} .
 \quad}                                                            \tag{RMP34}
\]
因为 \(h^3(K_0+A_0)\le 2h^2K_0+\lambda_0+2\sqrt{\lambda_1}/D_0\)。亦可先对第二项选相反号，取两只下界中较大的一只。RMP29 的删失区上 \(D_0^2>c_p/(2\beta^{2/3})\)。因此若 \(a_*\) 依概率有固定正下端且
\(\beta^{2/3}(\lambda_0+\lambda_1)\to0\) 依概率，RMP29 对全体操作的误差就趋零。这个版本允许 \(\nabla_m\) 的下端单独失效。其前件全部是本墙的可测条件矩，未证明它们自动满足。

## 10　复算与适用边界

在本目录运行

    python3 -IB check.py --lean

[脚本](check.py) 使用本地 Python、NumPy 及已装 Lean 4.32.0。有限表和固定种子点值反查公式，未按 Wilson 律采样或拟合星限。浮点双侧容差通常各为 \(4\cdot10^{-11}\)，三球定积分的归一核对为 \(2\cdot10^{-10}\)，整盒作用差为 \(3\cdot10^{-9}\)，单侧余量逐项写在脚本中。

| 项目 | 复算 |
|---|---|
| RMP3–4 | \(Q_8\) 上两条共点边，64 个轴规全保留，200 条规变积、200 个线性倾斜、160 份平方指数矩 |
| RMP6–14、18 | 2,400 条标量衰减曲线，62,320 步。30 个双臂四维周期盒，3,600 处提前截角，74,880 次输运界，230,400 张横向时间面和 460,800 张切向时间面重算，552,960 次二阶导上端，60 份全作用差分 |
| RMP18–19 | 16 元群 \(\mathrm{Dic}_4\) 上 120 个中点配对，7,864,320 个双臂条目，3,840 份共同点规及中心比较。内场对齐后全部 120 份亲和度在边缘化时严格增加 |
| RMP20–26 | 384 份有限隐藏报告，41,280 条联合记录，8,256 个可见值，3,072 个阈值界。240 份压缩报告、1,760 处条件律核查。另有 39 只二值表使可见律相同而隐藏亲和度逐步下降 |
| RMP27–29、33–34 | \(Q_8\) 上三条共点边，80 份广义特征值计算，5,120 份协方差上端，其中 4,960 份有正位移。另有 2,480 份正位移的有符号矩阵比较 |
| RMP30–32 | 三球轴向流用 384 节点第二类 Chebyshev 求积，780 份 Jacobian 与条件指数矩，390 份两端指数矩界，24,960 处导数差。另作 1,900 次四元数标架与有符号均值核对 |

[Audit.lean](Audit.lean) 仅导入 Std。25 个有理数有限声明逐一核对依赖，只见 propext、Classical.choice、Quot.sound。包括 RMP4 的相位加权二范估计、RMP8 的离散衰减总和、RMP11–12 的非交换四元数恒等式和标量界、RMP18 的有限边缘化、RMP20–26 的分端费用与阈值转移、RMP27 的中心化亲和度界、RMP32 的事件分解及 RMP33–34 的径向积分与合并界。高斯积分、群上的微分和换元、真实条件概率、热迹和算子范以及星限均为纸面部分。

**物理边界。** 关键下端 RMP2 用两个 \(SU(2)\) 小环的共同中心化子。在紧致 \(U(1)\) 中，整层任意常相位的 \(E\) 都为零，不能只留两号。自由 Maxwell 纵向最低非零动量 \(2\pi/x\) 在拉长 \(x\) 时趋零，上述估计没有提供物理能量下端。含物质或热边界改变时真实单键条件参数和开核需另算。
