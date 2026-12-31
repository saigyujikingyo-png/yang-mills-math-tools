# 真实普通圆中可后选的尖峰

沿 [RC1–10](Radial.md)、[WA1–3](Wall.md) 的几何。单层，另取 \(\beta\asymp L=\log k,\ \ell=1+\log\beta,\ R\asymp\sqrt{\beta/\ell}\)。以下证明的是原圆概率和逐中点上界的限制。关于两窗配对质量的结论单列在末段。

## 1　三个量词

令 \(\kappa>0\) 任意固定，\(A=\kappa/\ell\)。存在一份只读许可墙键的确定左乘表和常数 \(\delta>0\)，使下列结论在真实 Wilson 普通圆上成立。所有 \(\asymp\) 的常数可与 \(\kappa\) 无关，充分细格起点可依赖它。

* 以 \(1-o(1)\) 的概率，表所选的 \(g\) 满足
\[
 E\asymp A^2/\ell,\qquad
 \mathcal A_R\asymp \beta\delta^2 A^2\ell^2,\qquad
 \mathcal W_R(\log g)\asymp A^2\ell^2 .                          \tag{SP1}
\]
这里 \(\mathcal W_R\) 见 [AS1](Spectrum.md)。这三式甚至可以只读过去墙来选址。\(\kappa\) 取大常数时，能在 \(E=o(1/\ell)\) 内超过 WA3 的任意给定常数门槛。RC10 的最大左端也在 \(\beta\delta^2 A^2\ell^2\) 阶，故固定小 \(\kappa\) 的尖峰可通过大常数的 RC10。
* 若同时允许读 \(t\ge2\) 的近处墙段，取 [AP1](Selection.md) 中全档共用的所选点集 \(F\)，仅有 \(o(L)\) 个点，但 \(X_F(W)\ge c\delta^2 L\) 的概率趋一，甚至给定控制后对所有接缝值成立。对每个固定二幂 \(S\) 最终均如此。因而 \(I(F;\mathcal R)\gtrsim L\)。不能把 AP1 的小常数界无代价地用到全片后选。
* 在 \(1-o(1)\) 的原圆中点上，一份**事前固定**的候选转动列表中至少有一个值，在 GS8 的插值及 WA2 的插值下均满足
\[
 2\log b(U)-\log b(M_-U)-\log b(M_+U)
                          \ \ge\ c_\delta L E\ell^3 .           \tag{SP2}
\]
这里取到下界的列表位置允许依赖全中点，未声称前两项只读墙的首个匹配位置必满足 SP2。本项排除了在相同两种延拓下通过缩小一个与表无关的高概率好集，把**同时对全部 \(g\)** 的 GS8 总幂改为 \(o(\ell^3)\)。

## 2　原键图案和出现概率

取
\[
 w=\lfloor\beta^{1/40}\rfloor,\quad N=\lfloor\beta^{1/20}\rfloor,
 \quad m_w=\log w,\quad \epsilon=\beta^{-1/5},\qquad
 s_*=2^{\lfloor(\log_2 w)/8\rfloor}.
\]
以 \(j\) 为有符号横距，\(r=\max(|j|,|t|),\ \rho=\|(y,z)\|_\infty\)。用 RC1 的
\[
 \alpha(r)=\frac{\delta}{w\sqrt{m_w}}
    [\min(\log(1+r),\log(w/(1+r)))]_+,\qquad
 \psi(i)=\min(1,(2-\rho/w)_+).
\]
取固定分段线性 Lipschitz 函数 \(f,h\) 值在 \([0,1]\)。\(f(0)=1\)，支撑在 \([-2,2]\)。\(h\) 支撑在 \([7,9]\)，在 \([8,8.25]\) 取一，在 \([8.75,9]\) 取零。定义原键 \(K\) 除 \(+y\) 外全一，
\[
 K_y(j,t,i)=\exp\left(I\big[\alpha(r)+(\delta/w) f(j/s_*)h(-t/s_*)\big]\psi(i)\right).
                                                               \tag{SP3}
\]
其中 \(I,J\) 为正交单位虚四元数。额外项只用于第二个反查，删去后其余两项不变。这里不在盒外指定 RC1 的 \(V\)。所需下端好性由原圆的统一好集保证。

全图案作用 \(\sum_f(1-\Re P_f(K))\le C\delta^2\)。原项按 RC2。新增项的法向一步差 \(O(\delta/(w s_*))\)，切向 \(O(\delta/w^2)\)，支撑 \(O(w^2s_*^2)\)。各项共轴，平方和控制全部面价。

在 \(j=t=0\) 放 \(M\asymp k^2/N^2\) 个切向中心，间距至少 \(20N\)。各自取四维半边长 \(6N\) 的盒，令内部变量为两端皆在盒内的正键。给所有盒外的剩余原键后，各盒内部条件独立，因为无面同时接触两盒。内盒用半边长 \(4N\)。定义 \(\mathcal H_i\) 为内盒全部原键逐根距平移后的 \(K\) 不超过 \(\epsilon\)。

令 \(\mathcal G_i\) 为内盒全体面弦距至多 \(\beta^{-1/3}\)。按 [DX6](../physical-defect159/README.md) 或 GP6 的单面尾，
\(\Pr(\mathcal G_i^c)\le C N^4 e^{-c\beta^{1/3}}=o(1)\) 一致。令 \(\mathcal E\) 表上述外部条件，用 Markov 得以 \(1-o(1)\) 的外部概率至少半数盒有 \(\Pr(\mathcal G_i\mid\mathcal E)\ge1/2\)。对每个此类盒，
\[
         \Pr(\mathcal H_i\mid\mathcal E)
                          \ge \exp[-(C\delta^2+o(1))\beta].     \tag{SP4}
\]
证明如下。

1. 在 \(\mathcal G_i\) 上，按固定轴次序走坐标树路规化，内盒每根键距一至多 \(C N^2\beta^{-1/3}=o(\epsilon)\)。树路与一格移动形成的闭路可由盒内 \(O(N^2)\) 张坐标面填出。内盒各顶点的独立点规不改已给外部，条件律不变。取独立 Haar 点规，每个点落在上述规化值半径 \(\epsilon/8\) 的球内，概率至少 \((c\epsilon^3)^{C N^4}=\exp[-o(\beta)]\)。输入先取条件原律再取点规，得内盒全键距一不超过 \(\epsilon\) 的条件概率至少 \(\frac12\exp[-o(\beta)]\)。
2. 对此邻域逐键左乘确定的 \(K\)，保内部 Haar。图案非平凡键及其入射面都在内盒。受影响的面弦距至多为图案弦距加 \(4\epsilon\)。作用增量至多 \(C\delta^2+C N^4\epsilon^2=C\delta^2+o(1)\)，得 SP4。

取 \(\delta>0\) 足够小使 \(C\delta^2\sup(\beta/L)<1/2\)。在上述多数盒条件下，失败概率至多 \(\exp[-M k^{-1/2-o(1)}/2]\)。因此
\[
                   \Pr(\text{存在 }i\text{ 满足 }\mathcal H_i)=1-o(1).
                                                               \tag{SP5}
\]
这里用了条件独立，未将未条件化的墙位置视为独立。

## 3　只读墙的选择和角谱

对每个盒取墙事件 \(\mathcal C_i\)，只查内盒 \(j=0\) 且两端时刻都在 \([-4N,0]\) 或都在 \([2,4N]\) 的原键距图案不超过 \(\epsilon\)。没有读接缝或上端点规所动的键。由 \(\mathcal H_i\subset\mathcal C_i\)，按事前次序取首个成功者的表以 \(1-o(1)\) 概率选到。若全失败取恒等。只做 SP1 时可删去 \([2,4N]\) 的全部要求。成功时在该中心置
\[
 g_i=\exp(J\theta_i),\qquad
 \theta_i=A\min(1,(\log(N/\max(1,\rho)))_+/\log(N/w)).
\]
校正号为正。沿各圈跨边求和得标量角差费用 \(\asymp A^2/\ell\)，下界由测地角反三角和弦距比较，上界另付 \(C A^2 N^2\epsilon^2=o(A^2/\ell)\)，因为下端 \(K=1\)。故 \(E\asymp A^2/\ell\)，同样有 \(\mathcal D(\log g)\asymp A^2/\ell\)。

为核对 AS1，写 \(B=\log g\)，\(T_0\) 为二维普通正格 Laplace。有
\[
 \|T B\|_2^2\le 2\|T_0 B\|_2^2+C\epsilon^2 A^2 N^2
          \le C A^2\{1/(\ell^2 w)+\epsilon^2 N^2\}.             \tag{SP6}
\]
确实，\(w<\rho<N\) 的非角点处二阶差 \(O(A/(\ell\rho^2))\)，每圈至多四个角点为 \(O(A/(\ell\rho))\)。两条截断圈整圈用后一界。卷积只读一格邻域。于是
\[
 \sum_{\lambda\ge w^{-1/2}}\lambda\|P_\lambda B\|^2
                         \le w^{1/2}\|TB\|^2=o(A^2/\ell).
\]
其余频率 \(h_R\asymp\ell,\ a_R\le C w^{-1/2}\ell^3=o(1)\)。由 \(\beta\asymp L\) 得 SP1 的谱结论。同时 \(\sum\theta_i^2\asymp A^2 N^2/\ell^2\)，下界看 \(N/3\le\rho\le N/2\)，上界按切向二分壳相加。它超过 AS3 允许的每个固定 \(D_0\) 尺度。

## 4　WA1 和 RC10 的两面估计

记 \(H_-\) 为过去墙时键积。对 \(r,q\le N\)，若至少一端有非零角，则所需路都在受控盒内，
\[
 |H_--1|\le r\epsilon,\qquad
 |Y_{-,r}(i)-1|\le q\epsilon+
         p_r\sum_{l<q}\psi(i+le_y),\quad
 p_r=\alpha(r)+(\delta/w)h(r/s_*).
\]
对 \(z\) 方向末项为零。对每个方向，比较主角的直路差后，用 \(\sum_i(\sum_{l<q}\psi(i+le_y))^2\le C q^2 w^2\)，得
\[
       \sum_i|\delta_d^qG_r(i)|^2
       \le C\{q^2 E+A^2(r^2+q^2)N^2\epsilon^2+A^2 q^2 w^2 p_r^2\}.
                                                               \tag{SP7}
\]
对 WA1 中 \(s\le N/20\) 求和，用
\(w^2\sum_s \max_{r\in I_s}p_r^2\le C\delta^2\ell^2\)。其余档只用 \(C A^2 N^2\) 上端和 \(\sum_{s>N/20}s^{-2}\le C/N^2\)。对 RC10，\(q\le N\) 时用 \(r\le q\) 和 \(w^2\sum_{r\le N}p_r^2/r\le C\delta^2\ell^2\)。\(q>N\) 时只付 \(C\beta A^2N^2\ell/q^2\)。两种总费最终都至多 \(C\beta\delta^2 A^2\ell^2\)。

对 WA1 取 \(w^{1/3}\le s\le w^{2/3}\) 的档。在 \(\rho\le w/2\)，两端角均为 \(A\)，过去切向图案积为 \(e^{Iq\alpha(r)}\)。故控制误差前差模为 \(2|\sin A\sin(q\alpha(r))|\asymp A q\delta\sqrt{m_w}/w\)。实际误差至多 \(C A(q+r)\epsilon\)，可吸收。内点数 \(\gtrsim w^2\)，档数 \(\gtrsim\ell\)，得 SP1 余式。对 RC10 取
\[
 q=\lfloor c_1 w/(\delta\sqrt{m_w})\rfloor,\quad
 d=\lfloor w^{3/4}\rfloor,\quad w^{1/4}\le r\le d ,
\]
\(c_1>0\) 固定小。此时 \(q\alpha(r)\) 在固定正区间且小于一，误差仍可吸收。取包含内点的块或有限块中贡献最大者，得同阶下端。

## 5　给定许可控制后所有接缝值都能强迫长条异常

使用第 3 节含未来短段的 \(\mathcal C_i\)，在所选盒取 \(F_s=\{\rho\le w/2\}\) 对所有档相同，失手取空。在 \(s=s_*\) 一档中固定 \(q\in J_s\) 和 \(i\in F_s\)。将两根未读时键之积记作 \(B_i=a_{0,i}a_{1,i}\)，无需知道它。\(W_r(i)\) 距 \(B_i\) 至多 \(C s\epsilon\)。令
\[
       R_r=\exp(Iq\alpha(r)),\qquad T_r=\exp(Iq\delta h(r/s)/w).
\]
实际 \(D_{r,q,y}(i)\) 与
\[
          |B_i-R_r T_r B_{i+qe_y} R_r^{-1}|
\]
相差至多 \(C s\epsilon\)。在 \(r/s\in[8,8.25]\) 和 \(r'/s\in[8.75,9]\) 两组之间，\(|R_r-R_{r'}|\le C q\delta/(w\sqrt{m_w})\)。将后式第二组的共轭同时换成第一组的 \(R_r\)，内项之差的模恰为 \(|e^{Iq\delta/w}-1|\)。故对每对 \(r,r'\)，
\[
       D_{r,q,y}(i)+D_{r',q,y}(i)
                                  \ge c q\delta/w .              \tag{SP8}
\]
这对 \(B_i,B_{i+qe_y}\) 的任意值成立。两组各有固定比例，按 \(r,q\) 平均、按 \(i\) 求和给 \(X_F(W)\ge c\delta^2\beta\)。对固定 \(S\)，\(\Gamma(F)\le Cw^2/S=o(L)\)。在 \(F\) 与记录的独立边缘乘积下用 AP1，上述事件概率至多 \(e^{-c'\delta^2 L}\)。将相对熵投影到事件指示，得 \(I(F;\mathcal R)\ge c''\delta^2 L\)。若需要 \(F_s\) 包含转动的全部支撑，可扩大为 \(\rho\le N\)，结论不变。原始点集大小增至 \(O(N^2)=o(L)\)。

## 6　原圆上同时对所有转动的中点估计

取 SP5 中某个**内盒全原键**成功的位置。所用转动是第 3 节对应的固定模板。在 RC5 的弧族上，图案的纯法向面全平，弧沿 \(+y\) 平移扫过的混合面也平，因为弧上半径不变且已离开附加突起。只计切向内点及其 \(q\) 步平移所需的点和面，在全部相关弧与最大半方框内，原面损失和
\[
                 S_{\rm mid}\le C w^{7/2}\epsilon^2=o(1).
\]
确实最大半径 \(w^{3/4}\)，法向面数及弧总边数均为 \(O(w^{3/2})\)，切向点 \(O(w^2)\)。所有这些面在开臂上皆为整权。

在任意一端延拓场，把弧积换回修改后的墙积。后者距 \(g_i^{\pm1}\) 至多 \(C r\epsilon\)，两头墙上 \(Y_\pm\) 距 \(e^{Iq\alpha(r)}\) 至多 \(q\epsilon\)。第 4 节 RC10 的 \(q,d,r\) 下，\((r+q)\epsilon=o(A)\)。RC6 的带及框填充原样给
\[
 c w^2 A^2\le C r q^2 S_r+C r^2 S_0 ,
\]
其中 \(S_0,S_r\) 只计上述有限位置。按 \(1/(r q^2)\) 求和，\(\sum_r r/q^2=o(1)\)，得两端分别至少 \(c_\delta A^2\ell^2\) 的面损失。两端减两倍中点，仍有同阶，因 \(A^2\ell^2=\kappa^2>0\) 固定。

**外部面不能按总面积扣除。** 用 RB17 的 \(M_f,N_f\) 和 \(Q_f(u)\)，原面环积为 \(W_f\)。由 \(|Q_f''|\le C(M_f N_f+N_f^2)\le C' M_f N_f\)、\(|Q_f(\pm1)-1|\le M_f\)，有
\[
 (v_{f,+}+v_{f,-}-2v_f)
   \ge -C M_f^2 v_f - C M_f N_f\sqrt{v_f}.                       \tag{SP9}
\]
展开实部，实轴项为 \((1-v_f)\sum_\pm(1-\Re Q_f(\pm1))\)，虚轴项用 \(|\Im(Q_f(1)+Q_f(-1))|\le C M_f N_f\)。这里 \(N_f\le2M_f\) 由 RB17 定义即得。

在 GS8 与 WA2 的共同原圆好集，记 \(Y=\beta\sum N_f^2,\ Z=\beta\sum M_f^2 v_f\)，可把半权计入。GS7、RB17 及 WA2 证明分别给
\[
         Y\le C_p L E\ell^3,\qquad Z\le C_p L E\ell^2 .
\]
前式中 WA2 用 SP1，常数可依 \(\delta\)。后式在 GS 路上是逐层、块、法向位置用 DX6 后把 \(\sum_s l_s^2=O(\ell^2)\) 加总，接缝角尾按 RB10。在 WA 路上由 WA10 得 \(C_p L E\ell\)。上述中间估计在 \(E\le c_p/\ell\) 成立，GS 原文的 \(E\le\ell^{-3}\) 在截角处只需要 \(C_*\sqrt\ell\,\sup u_i<1\)，本例满足。由 SP9 求和，外部负项不超过 \(C(Z+\sqrt{ZY})=O_p(L E\ell^{5/2})=o(L E\ell^3)\)。合入内盒即证 SP2。共同好集失效概率和 SP5 的失手概率都趋零。

## 7　边界

SP1 可使 WA3 失败且角能量远小于 \(\beta/\ell\) 对应的门槛。SP8 表明 LC2 或 AP1 不能自动用于任意选择的局部盒。SP2 严格针对逐中点的同时界。它们均未给出 \(\int |u(q)v(S_g q)|\,dq\) 的正下端。特别当 \(\kappa\) 足够大使 RC10 超过其删失常数时，同一批表值的两窗质量已有上端趋零。对小 \(\kappa\) 的 SP2 仍与 RB21 所需的小常数相容。没有据此否定不预选位置、只要求 \(E\le c/\ell\) 的两窗替换。
