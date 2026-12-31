# 仅用下端协变角谱的两窗截取

沿 [RB19–21](../physical-fourpath286/Bridge.md) 的四维基本表示 \(SU(2)\) Wilson 普通圆、S1 有界支、固定正热窗及严格短时间带。\(L=\log k,\ \beta\to\infty,\ \beta=O(L),\ \ell=1+\log\beta\)。取二幂 \(R\asymp\sqrt{\beta/\ell}\)，一层或全局循环格距至少 \(40R+100\) 的多层。所有和含全部改层。原配对掩膜和直接左乘的适用范围在 [核验页](Cross.md) 列明。

## 1　结论

按 SKT7 每层校正一只中心号，取整层的可测最短对数 \(A_i=\log(zg_i)\in\operatorname{Im}\mathbb H,\ |A_i|\le\pi\)。在下端用计数二范，置
\[
 \mathcal D(F)=\sum_{e=il}|F_i-\operatorname{Ad}_{V_e} F_l|^2
              =\langle F,T F\rangle,\qquad T=\nabla_V^*\nabla_V .
\]
各层直和，各二维正边一次。记 \(P_\lambda=\mathbf1_{\{\lambda\}}(T)\)，约定零频的对数截在 \(\log R\)。定义
\[
 h_R(\lambda)=1+\log_+\min(R,\lambda^{-1/2}),\quad
 a_R(\lambda)=\lambda h_R(\lambda)^3,\quad \rho=\beta/L,
 \qquad
 \mathcal W_R(A)=\sum_{\lambda}
       \frac{\rho\,a_R(\lambda)}{\rho+a_R(\lambda)}\|P_\lambda A\|_2^2 .
                                                               \tag{AS1}
\]
这里只计二维下端的协变 Laplace 谱。物理热窗仍是 \(X_s\) 的正窗。

对任意预定 \(p>0\)，有常数 \(c_p>0\)，给所有允许控制、次概率表及掩膜，在
\[
                           \mathcal W_R(A)\le c_p                \tag{AS2}
\]
上有 RB19 的非负两词结论。词和至多一，横宽 \((R+4)\lceil k^{3/4}\rceil\)，时间带两头各至多增加 \(20R+40\)，两窗算子范误差
\(O_p(k^{-1/12}+Rk^{-1/4}+k^{-p/2})\)。不需预列位置、读过去墙或另限角幅。各表各有其词，常数统一。可在原表上继续删质量，或按控制与 GS9、WA3 分档用不同延拓。

一个无需算谱的子类为固定任意 \(D_0<\infty\)，
\[
 E=2\sum_{e=il}|V_e g_l-g_i V_e|^2\le c_{p,D_0}/\ell,\qquad
 m=\sum_i |A_i|^2\le \exp(D_0\ell^{1/3}) .                       \tag{AS3}
\]
此处 \(m\) 可换为非单位元点数乘 \(\pi^2\)。式 AS3 允许观察全部许可控制后在全片或多层上任意选点。对任意 \(g\)，AS2 也直接覆盖原 SKT 的小总角平方截取的常数倍，因为 \(\mathcal W_R\le\rho m\)。这两式都未覆盖只限 \(E\le c_p/\ell\) 的全部配对。

## 2　任意线性场的分频

在 [RB8](../physical-fourpath286/Interpolation.md) 的下端好集上，每个纯虚场 \(F\) 都满足
\[
                    \|F\|_2^2\le C_p L\mathcal D(F).              \tag{AS4}
\]
在各个有限格对 \(g_i=\exp(t F_i)\) 用 RB8，取 \(t>0\) 充分小使整层号为正且能量落入 RB8 的范围。除以 \(\beta t^2\) 后令 \(t\downarrow0\)。好集与表无关，故同时成立。特别在好集上 \(T\) 无零本征值。

逐频完成平方给
\[
 \mathcal W_R(A)
   =\min_F\left(\rho\|A-F\|_2^2+\sum_\lambda a_R(\lambda)
                                                \|P_\lambda F\|_2^2\right).
                                                               \tag{AS5}
\]
取极小者 \(F=\rho(\rho+a_R(T))^{-1}A\)。令 \(H_n=8\cdot 2^n\)，\(N\) 为 \(H_N\ge\log_2 R\) 的首个指标。记 \(R_n=2^{H_n}\) 对 \(n<N\)，\(R_N=R\)。对 \(n<N\)，用 \(\lambda\ge 2^{-2H_n}\) 中尚未取用的全部频率作 \(F_n\)，余下给 \(F_N\)。记 \(e_n=\mathcal D(F_n)\)。于是
\[
 \sum_n H_n^3 e_n\le C\mathcal W_R(A),\qquad
 \|F_n\|_2^2\le R_n^2 e_n\ (n<N),\qquad
 \|F_N\|_2^2\le C_p L e_N .                                     \tag{AS6}
\]
确实第 \(n\) 带上 \(h_R(\lambda)\asymp H_n\)，首带常数固定，末带用 AS4。充分晚时 \(N\ge1,\ H_N\asymp\ell\)。

使用原 RB8 约 \(\sqrt L\) 见方的块。对 \(n<N\)，将 \(Q\) 扩大 \(C R_n\) 得 \(Q_n^*\)，常数固定并足以覆盖路径末点。设
\[
 U_{n,Q}^2 = R_n^{-2}\sum_{i\in Q_n^*}|F_n(i)|^2
               +\sum_{e\subset Q_n^*}|\nabla_V F_n|^2 .
\]
扩大块重叠次数有界，故 \(\sum_Q U_{n,Q}^2\le C_p e_n\)。对每个会读到的根点在其附近取 \(R_n\) 见方的块，镜像并对标量 \(|F_n|\) 作 RB9 的 Fourier 估计，频率直接取尽。由 \(|\,|F_n(i)|-|F_n(l)|\,|\le|\nabla_V F_n|\) 和二维 \(\sum_{0<|\nu|\le C R_n}|\nu|^{-2}\le C H_n\)，有
\[
               |F_n(i)|^2\le C H_n U_{n,Q}^2 .                  \tag{AS7}
\]
这里小块只用来算角幅，矩形好事件仍查原来的 \(Q\)。

对 \(F_N\) 用 RB8 的锥函数，块参数改为
\(u_Q^2=L^{-1}\sum_{i\in Q}|F_N(i)|^2+\sum_{e\subset Q}|\nabla_V F_N|^2\)。
取 \(U_{N,Q}\) 为相应扩大块的最大值，\(\sum_Q U_{N,Q}^2+\sum_{il}|u_i-u_l|^2\le C_p e_N\)。令 \(F_N^s(i)=\operatorname{pr}_{C_* l_s u_i}F_N(i)\)，\(l_s^2=1+\log_+(R/s)\)。由 RB9 的标量证明和投影不扩张，
\[
 \sum_i|F_N^s(i)-F_N(i)|^2\le C_p L e_N e^{-6l_s^2},\qquad
            \mathcal D(F_N^s)\le C_p l_s^2 e_N .                 \tag{AS8}
\]
不需对 \(F_N\) 求主对数，故没有角奇点。低于末带的各带一律令 \(F_n^s=F_n\)。所有被搬运的根角都满足 AS7 的上端，包括末带的 \(F_N^s\)。

## 3　共同速度与跨频求和

对各带分别用 [GS4–7](../physical-fourpath286/Stack.md) 及 [RB14–16](../physical-fourpath286/Interpolation.md) 的顶点平均与帽函数，底角为 \(F_n^s\)，半径为 \(R_n\)。记帽函数合成后、截断前的顶点场为 \(B_n\)。只用同一份原场。取
\[
 f(j,t)=\max(0,\min(1,\tfrac12+(t-1/2)/(2j+1))),\quad
 \chi_n(j)=[2-2j/R_n]_0^1,\quad
 B(v)=\sum_n\chi_n(j) B_n(v).
\]
在所有正法向边用 \(D_l=(df)_l B(v)\)，首墙接缝另用 \(D_l=A_i\)，切向边不动。变换是单次 \(U_l(u)=e^{uD_l}U_l\)。每带速度只读 RB16 允许的较早动键与未改键，故总速度仍按同一次序三角保 Haar。各带不用对先动过的场再求谱。末墙不动。

由 AS6–8 和 Cauchy 有
\[
 \sup_v |B(v)|\le C_p\sum_n\sqrt{H_n e_n}
       \le C_p\left(\sum H_n^{-2}\right)^{1/2}\sqrt{\mathcal W_R(A)} .
\]
在 AS2 上取得统一上端。实际接缝速度另有 \(\pi\) 上端。在每张面用同一个 \(B\) 作 RB17 的共同轴，标量系数取 \(df\)，绕面和为零。这样跨带非交换项均在 RB17 内。接缝例外只付
\[
 C\beta\sum_i |A_i-B(0,0,i)|^2
 \le C\beta\|A-F\|_2^2+C_p\beta L e_N e^{-6l_1^2}
 \le C_p L\mathcal W_R(A).                                       \tag{AS9}
\]
其中 \(B_n(0,0,i)=F_n^1(i)\)。以下估计所有壳 \(j\asymp s,\ |t|\le C s\) 及一格邻域的平方和，\(s=2^a\) 从一开始，首壳含 \(j=0\)。仅在有用支撑上估计。所需好集是原下端与 GS1–7、RB11–15、DX6 目标读数的交。半径只多 \(O(1+\log\ell)\) 种，直接取原并界的较大指数即可。

* 对不含截断差 \(\nabla\chi_n\) 的部分，在每个 \(s\le2R_n\) 的壳上，梯度项 \(\beta s^{-2}\sum|\nabla B_n|^2\) 与单面项 \(\beta s^{-2}\sum|B_n|^2v_f\) 的和至多
\[
 C_p L(1+a)H_n e_n
       +\mathbf1_{n=N} C_p \beta L e_N s^{-2}e^{-6 l_s^2}.       \tag{AS10}
\]
  在相邻档处指数项可放大固定常数。逐项看，GS6 的底片费用 \(\sum_Q J_Q\) 至多 \(C_p\beta H_n e_n\)，由 AS8 或未投影的 \(e_n\) 得到。路径矩形费由 AS7 代入 GS3–6，给 \(C_p L(1+a)H_n\sum_Q U_{n,Q}^2\)。换档底角仅末带有差，按 AS8 取当前及相邻档。DX6 单面费由同一 AS7 与每个 \(j,t,Q\) 的 \(\beta\sum_{i\in Q}v_f\le C_p L\) 得到。固定首档同理。末带指数项按 \(s\) 和至多 \(C_p\beta L e_N/R^2\le C_p L H_N^3 e_N\)。
* 截断梯度只在 \(s\asymp R_n\)。固定 \(j,t\)，顶点场对切向计数二范满足 \(\sum_i|B_n(j,t,i)|^2\le\|F_n\|_2^2\)。确实，按 RB14 的相对移动分布取 Jensen，每个固定移动对起点是平移，搬运等距，截角缩模，帽函数非负且和为一。于是 \(\beta s^{-2}\sum |B_n|^2|\nabla\chi_n|^2\) 在其支撑的总和至多 \(C\beta \|F_n\|_2^2/R_n^2\)。用 AS6 得非末带 \(C\beta e_n\)，末带 \(C_p\beta L e_N/R^2\)。各截断支撑有界重叠，最后两半径即使相近也无碍。

对 AS10 第一项先在固定壳作二范三角，再用
\[
 \sum_{a\ge0}(1+a)
     \left(\sum_{n:H_n+1\ge a}\sqrt{H_n e_n}\right)^2
                         \le C\sum_n H_n^3 e_n .                 \tag{AS11}
\]
将 \(a\) 按最小合格指标 \(r\) 分组，组内 \(\sum(1+a)\le C H_r^2\)。令 \(z_n=H_n^{3/2}\sqrt{e_n}\)，左侧至多 \(C\sum_r(\sum_{n\ge r}2^{r-n}z_n)^2\le4C\sum_n z_n^2\)，后一步可直接用带权 Cauchy。至此所有面费合计给出
\[
       \sup_{|u|\le1}|(\log b(u))''|\le C_p L\mathcal W_R(A).     \tag{AS12}
\]
取 \(c_p\) 足够小，用 RB21 的中点、负步逆变换、正步换元和 SKT4–5 的槽平均即证 AS2。所有谱参数只读下端与指定的 \(g\)。若与 WA3 合并，需把 WA1 的未改过去墙段补入控制。对只含 AS2 的表没有这项补充。

## 4　用真实能量和总角平方代替算谱

假设 \(E\le c_p/\ell\)。给定主角 \(\theta\) 和轴 \(n\)，取 \(Y_i=\min(\theta_i,\pi-\theta_i)n_i\)，两极取零。它在三球上全局 Lipschitz，因 \(\min(\theta,\pi-\theta)\le(\pi/2)\sin\theta\)，径向斜率模为一，且与共轭相容。故 \(\mathcal D(Y)\le C E\)。由 RB9 取 \(r=\ell\)，缩小 \(c_p\) 使 \(C_*\sqrt\ell\,\sup u_i<1\)，有
\[
 \|Y\|_2^2\le m,\qquad \rho\|A-Y\|_2^2\le C_p\beta E e^{-6\ell}.
\]
对任意 \(d\ge2\)，将 AS5 的候选 \(Y\) 按 \(\lambda=e^{-2d}\) 分开。高频 \(h_R\le1+d\)。低频上
\(\lambda h_R(\lambda)^3\le e^{-2d}(1+d)^3\)，因为 \(e^{-2u}(1+u)^3\) 在 \(u\ge2\) 递减。得到
\[
  \mathcal W_R(A)\le C_p\{\beta E e^{-6\ell}
                        +(1+d)^3(E+m e^{-2d})\}.                 \tag{AS13}
\]
取 \(d=(1+D_0)\ell^{1/3}\) 得 AS3。更一般地，若 \(E>0\)，可取 \(d=2+\tfrac12\log_+(m/E)\)。当 \(E=0\)，好下端与整层校正给 \(m=0\)。式 AS2 使用真实各频质量，混合频率时可比 AS13 更强。
