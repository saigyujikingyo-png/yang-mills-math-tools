# 宽 \(H\) 的实际负带内强制 \(|k|\ge cTH\)

沿 [主稿](Short.md) 的量词，先固定 \(m\)。用 [T1](Tilt.md) 同一提取，\(R=\eta_n T\)，\(W=\sqrt{T\log T}\)，\(s=A'_-(1)\)，\(b=A''_-(1)>0\)，
\[
      J_n=[Ts-2bR,Ts-bR],\quad
      x\in G_n,\qquad v=A_n'(x),\quad\delta=1-x.
\]
于是 \(\delta\in[\eta_n,2\eta_n]\)，\(I_n(x)=a_n-A_n(x)-\delta v=O_m(\eta_n^2)\)。以下可令 \(\eta_n\) 足够慢，特别 \(W=o(R^2/T)\)。先固定 [S8](Seams.md) 的核心，使 \(J_n/T\) 和小的固定外扩都在其内部。

## 1　先平滑再插值，最后恢复硬带

令 \(C_0\log T\le H\le c_0 R\)，其中 \(c_0>0\) 小而固定，\(C_0\) 充分大。设某中心 \(z\) 满足
\[
      [z-H,z+H]\subset J_n,\quad |z-Tv|\le C_m W,\qquad
      p_x\{|\mu-z|\le H/4,\ l=0\}\ge T^{-3}.                     \tag{S22}
\]
对每一组好点，\(H\ge C_m' W\) 时可取 \(z=Tv\)，用 [R11 前的 Markov 界](Cells.md) 和 R5 即可。较短窗可用该证明的宽一最大滑窗，中心移动 \(O_m(W)\)。两种取法都先令 \(Tv\) 离 \(J_n\) 的端点至少 \(H+C'_m W\)。

给定 \(\lambda>0\) 足够小，对同一硬带、所有 \(Q\le T/H\) 和每个余类 \(r\) 都有
\[
 p_x\{|\mu-z|\le H,\ l=0,\ k\equiv r\ (Q),\ |k|\ge cTH\}
                    \ \ge\ c T^{-3} e^{-\lambda H}/Q .          \tag{S23}
\]
常数可依赖 \(\lambda\)。还可得到以下分岔，\(V_*=10^{-9}\) 与 \(m,\lambda,H,T\) 无关。或者
\[
 p_x\{|\mu-z|\le H,\ l=0,\ |k|\ge V_*T^2\}
                       \ \ge\ c T^{-3}e^{-\lambda H},            \tag{S24}
\]
或者 S23 对全部 \(Q\le cH\) 也成立，并有 [S19](Angular.md) 的实角窗口。两个分支容许同时成立。

**证明。** 固定 \(0<\omega\le r_0/8\)，取 \(N=\lfloor\omega H/100\rfloor\)，记 \(K_H\) 为 \(\operatorname{sinc}^{2N}(\omega u/N)\) 在 \(\mathbb R\) 上积分归一的核。令
\[
          g_H=K_H*{\bf1}_{[-H/2,H/2]} .
\]
此核 Fourier 支撑在 \([-2\omega,2\omega]\)，故 \(\widehat g_H\) 一范 \(O(H)\)。在 \(|u|\ge H/4\) 有 \(\omega |u|/N\ge25\)，用 \((N/(\omega |u|))^{2N}\) 积分，且归一前在 \(|u|\le1\) 上有正下端，于是尾积分至多 \(e^{-\kappa H}\)。因此 \(0\le g_H\le1\)，内段 \(|u|\le H/4\) 上至少 \(1-e^{-\kappa H}\)，外段 \(|u|>H\) 上至多 \(e^{-\kappa H}\)。

在同一 \(x\) 取概率
\[
     d\nu = m_H^{-1}{\bf1}_{l=0}F_T(U)g_H(\mu-z)\,dp_x ,
          \qquad m_H\ge T^{-3}/2
\]
由 S22 得到。按 S9 作 Fourier 积分，S15 满足，频带仍可留 \(u_0=r_0/2\)，仅损失 \(O(H T^3)\) 倍。对 \(\nu\) 用 S16，及取 \(\lambda_0=\lambda\) 时的 S18–20。将 \(m_H\) 乘回，硬带外的贡献至多 \(e^{-\kappa H}\)。先使 \(\lambda<\kappa/2\)，再取 \(C_0\) 大，使后者小于 \(T^{-3}e^{-\lambda H}/(10T)\)。在硬带内以一代替两个筛选因子即得 S23–24。这里没有先把 \(g_H\) 截成硬区间再声称带宽不变。实角结论用于上述 \(\nu\)，也可只在硬带内保留同一筛选后再归一，差为 \(O(T^3 e^{-\kappa H})\)。

## 2　撤去倾斜，保留计数余量

对 S23 或 S24 的事件 \(\mathcal E\)（后者取 \(Q=1\)），
\[
 \begin{aligned}
 p_1(\mathcal E)&\ge
  \exp\{-T I_n(x)-\delta(H+C_m W)-\lambda H-O_m(\log T)\},\\
 \#\mathcal E&\ge\exp\{T a_n-Tv-T I_n(x)
                    -(1+\lambda)H-C'_m W-O_m(\log T)\}.
 \end{aligned} \tag{S25}
\]
第一式用 \(Z_x\ge e^{T A_n(x)},\ Z_1\le C_m e^{Ta_n}\) 及 \(e^{\delta\mu}\ge e^{\delta(Tv-H-C_m W)}\)。第二式用 \(e^{-x\mu}\ge e^{-x(Tv+H+C_m W)}\)。取 \(Tv\) 在 \(J_n\) 的中间一半。由 T1、\(s\le-B_*/m\) 和 \(|B_n-B_*|=o(\eta_n)\) 得
\[
        -Tv\ge B_n L+c_m R,\quad Ta_n=L+O_m(1),\quad
        T I_n(x)=O_m(R^2/T).
\]
缩小 \(c_0\) 保留线性余量后得到
\[
 \boxed{\quad
 p_1(\mathcal E)\ge e^{-C_m(R^2/T+H)},\qquad
           \#\mathcal E\ge X^{1+B_n}e^{c_m R}.
 \quad}                                                         \tag{S26}
\]
同一对下端还可放到一只宽至多 \(\eta_n\) 的格中，格可依赖 \(Q,r\)。按原热权选最大的格，损失 \(O(\log T)\) 的对数费用，仍按第一式撤回，再用 \(\mu\le Tv+H+C_mW\) 得第二式。不同 \(H\) 的批次不相加。

**数量。** 斜率像覆盖除 \(o(R)\) 的长度。取相隔 \(4H+C_m'W\) 的极大组，留出前述中心偏移，得到至少 \(c_mR/(H+W)\) 只两两不交的硬带。对每带 S23 的 \(Q,r\) 可共同使用。可选的两个尺度如下。

* \(H=R^2/T\) 时，约 \(T/R\) 只硬带上各有 \(|k|\ge c_m R^2=c_m\eta_n^2T^2\)。全部 \(Q\le T^2/R^2\) 和每个余类都能使用，原概率至少 \(e^{-C_mR^2/T}\)。若该带没有 S24 的大尾，分母范围还可达 \(c_m R^2/T\)。
* \(H=c_0 R\) 时，至少一只硬带上有 \(|k|\ge c_m TR=c_m\eta_n T^2\)，原概率至少 \(e^{-C_m R}\)，全部 \(Q\le T/(c_0R)\)。若该带没有 S24 的大尾，分母范围还可达 \(c_m R\)。

**固定的深负带。** 也可固定一只足够小的左段参数 \(\eta>0\)，取 \(R=\eta T\)。由 [Tilt344 证明 §1–2](Proof.md)，\(A'(1-\delta)=s-b\delta+O_m(\delta^2)\)，\(A_n'\to A'\) 在该左段的一侧导数意义下一致，\(I_n(x)=O_m(\eta^2)+o_n(1)\)。先固定足够小的 \(\eta\)，再取足够晚的层，仍可选中间一半和上述线性余量。取 \(H=\eta^2 T\) 则
\[
 \begin{aligned}
    \mathcal E\subset\{\mu\le-B_nL-c_mT,\ l=0,\ |k|\ge c_m T^2\},
    \qquad
 p_1(\mathcal E)\ge e^{-C_mT},\quad
 \#\mathcal E\ge X^{1+B_n} e^{c_mT}.
 \end{aligned} \tag{S27}
\]
其中 \(c_m,C_m\) 已吸收固定的 \(\eta\)。此处是另一种得到固定负带二次门槛的办法。仅需 R5、T1 固定段和 S8，不需要 S1 的 BMV 细化。事实上只求 S27 时，将 [原 R14](Large.md) 的左段固定也够。新增的是在收缩带中改进 \(H\) 依赖、实角窗口和对增长分母的分岔。

**能量上端能排除哪一支。** 本表的归首能量为 \(E=A_n(T)-\mu\)，沿长轴的实际动量为 \(P=2\pi k/T\)。若另有 \(E\ge v_* |P|\) 对本带内的两个精确横零根成立，且
\[
     A_n(T)/T-(z-H)/T<2\pi v_* V_*,
\]
则 S24 不可能，S20 给增长分母的结论。由 P3 可将 \(A_n(T)/T\) 上控为 \(q_0+(a_n-q_0)/T^2\)。单有 \(A_n(1)\sim1/m\) 不能控制 \(-z/T\) 达到所需大小。这里没有在增长截面上调用 [#110 K42](../physical-cone110/README.md)，它处在先令立方首指数趋零、再取剩余固定形状的另一限序。在 S27 中，若有独立上端 \(|P|=o_m(T)\)，或小到不足 S27 所需的尾计数，才直接矛盾。

## 3　不取慢子列时，预先给出 \(R\) 也可以

另用 [#302 A7](../physical-peakturn302/Multiply.md) 和 [L1](../physical-peakturn302/Negative.md)。对同一只原下穿峰，任意
\[
     C_m\sqrt{T\log T}\le R\le c_m T,\qquad
     C_m\log T\le H\le c_m'R
\]
都能在 \([-D_m T,-B_nL-c_m''R]\) 内选至少 \(c_m''R/(H+\sqrt{T\log T})\) 只互不交的半宽 \(H\) 带。对每带、全部 \(Q\le T/H,\ r\bmod Q\)，令
\[
       \mathcal E=\{|\mu-z|\le H,\ l=0,\ k\equiv r\ (Q),\
                                          |k|\ge c_m TH\}.
\]
有
\[
       \boxed{\qquad
         p_1(\mathcal E)\ge e^{-C_m R},\qquad
                \#\mathcal E\ge X^{1+B_n} e^{c_m R}.
              \qquad}                                            \tag{S28}
\]
每带也有 S24 与 S20 的同一分岔。这里 \(R\) 不需要等于前两节的 \(\eta_n T\)。代价是仅得到线性概率指数。特别可从 \(R\) 为 \(\sqrt{T\log T}\) 的固定大倍数开始使用。

令 \(s_1\in[R,2R]\)，\(x=1-s_1/T\)，\(Y=-\mu\)，\(B=B_n L\)。由 A7 和 \(Ta_n=L+O_m(1)\) 有
\[
   F(s_1)=\log Z(T,1-s_1/T)
                    \ge L+s_1 B/T+\gamma_m s_1^2/T-O_m(1).
\]
因此在 \(p_x\) 下，
\[
    P\{Y< B+\gamma_m R/2\}
        \le C_m e^{-\gamma_m s_1^2/(2T)}\le T^{-8}
\]
由用原 \(Z_1\) 反向估计即可。另一端 \(P\{Y>D_mT\}\le e^{-T}\) 由短时 \(Z(T,x-1/2)\) 支付。选 S8 核心时把这段和小的固定外扩一起包括在内。按 R5，两个横整数皆零在这段内至少有 \(c/T\) 质量。分成长度 \(H/2\) 的小窗，总有一只质量至少 \(T^{-3}\)，取中心 \(z\) 并放宽为 \(z\pm H\)。末窗较短时照取其中点。减小 \(c'_m\) 使放宽后的整个窗仍有 \(Y\ge B+\gamma_m R/4\)。S23 的证明只用 S22 中的核心位置及这份质量，故仍成立。撤回时用
\[
    \log\#\mathcal E\ge F(s_1)
               +(1-s_1/T)(B+\gamma_m R/4)-\lambda H-O(\log T).
\]
第一项的 \(s_1 B/T\) 与第二项内的负项正好相消，取 \(c'_m\) 小使 \(\lambda H\) 不盖过余量。原热概率下端直接用 \(F(s_1)\ge L-O_m(1)\) 及 \(Y\le C_m T\)。因此 S28 成立。

**可以选多少只不交带。** 由 L1，每个单位 \(\mu\) 窗在上面固定负带内的 \(p_x\) 质量至多 \(C_m/\sqrt T\)。删去 \(Y\) 均值两侧 \(c_m\sqrt T\) 后仍有固定质量，故在整段上
\[
                   F''(s_1)=\operatorname{Var}_{p_x}(Y)/T^2
                                            \ge c_m/T .           \tag{S29}
\]
若两个参数 \(s_1<s_2\) 选出的放宽窗相交，其内小窗都在一只长 \(4H\) 的区间里，记相应 \(Y\) 区间为 \(I\)。在两端 \(I\) 的概率都至少 \(T^{-3}\)。设 \(s_*=(s_1+s_2)/2,\ \Delta=s_2-s_1\)，从中点未归一热权在 \(I\) 上分别乘 \(e^{\mp\Delta Y/(2T)}\)，得
\[
  c_m\Delta^2/T \le F(s_1)+F(s_2)-2F(s_*)
              \le 2H\Delta/T+6\log T .                           \tag{S30}
\]
左侧缩小常数用了 S29，右侧先将两个端点的总热权分别用 \(T^3\) 倍的 \(I\) 热权上控，再用中点总热权。于是 \(\Delta\le C_m(H+\sqrt{T\log T})\)。在参数段取间隔更大的等距网格，若段长不足一步即取一个，得到所称数量。各带可依赖 \(R,H\)，每带余类不需要重新选中心。

一个不需要 S18 的简写是，对每个 \(Q\le c_m T/\log T\) 把 S23 中的插值阶数改为 \(N\asymp \min(H,T/Q)\)，得到同带同概率及计重下端、门槛 \(c_m T\min(H,T/Q)\)。确实 §1 取 \(H'=\min(H,T/Q)\) 用于 [S16](Angular.md)，实际平滑窗仍为 \(H\)，窗外误差保持 \(e^{-\kappa H}\)。此版的门槛随 \(Q\) 降低。
