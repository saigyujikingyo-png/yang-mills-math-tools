# 有限色局部热浴的两种低谱

以下限于 [RUN](RUN.md) 第二种实际更新，因而 \(P\) 在四个方向每步都传播至多 \(C_*a\)。取 (688)、(691) 的同一有界探针和 \(\lambda=\lambda_{g_2}<\lambda_{g_0}\)。使用
\[
              \|{\cal P}_K{\bf1}_{(0,\lambda]}({\cal L})G\|^2
                                   \ge b_* .                      \tag{745}
\]
给定任意 \(\delta_0\in(0,\lambda)\)，每个大盒细格至少满足以下一项。
\[
 \begin{array}{ll}
 \text{近零部分} &
     \|{\cal P}_K{\bf1}_{(0,\delta_0)}({\cal L})G\|^2\ge b_*/2,\\
 \text{正区间部分} &
     \|{\cal P}_K{\bf1}_{[\delta_0,\lambda]}({\cal L})G\|^2\ge b_*/2 .
 \end{array}                                                       \tag{746}
\]
两项可重叠，随盒和截止可变。前一项直接用 [TRACE](TRACE.md) 的 \(\nu=4\)，将输入阈值换成 \(\delta_0\)。后一项将给 \(\nu=1\)，不需先假设任何热浴谱隙。

## 1　用有限传播把正区间信号放进一份条件残量

若 \(\sigma\) 是 [RUN (690)](RUN.md) 的固定平移平均宽度，可以用 \(\bar G\) 代替 (745) 的 \(G\)。以下为避免混用投影，直接对 \(G\) 操作。令
\[
                   q(u)=e^{-u}(1-e^{-u}),\quad
                  \zeta=\min_{\delta_0\le u\le\lambda}q(u)>0 .
\]
\(q(0)=0\)，而且 \(q({\cal L})G=H_1G-H_2G\) 幅度至多二。对任意固定 \(\epsilon>0\)，有实多项式 \(Q_a\) 满足
\[
   Q_a(0)=0,\qquad \deg Q_a\le C_\epsilon/a,\qquad
   \max_{0\le x\le1}
            |Q_a(x)-q(2x/a^2)|\le\epsilon .                       \tag{747}
\]
直接证明如下。对 \(s=1,2\)，令 \(N_s\) 为均值 \(s/a^2\) 的 Poisson 变量，\(Z_s\) 为 \(N_s\) 步简单对称行走之和。若 \(1-2x=\cos\theta\)，则
\[
             e^{-2sx/a^2}=E\cos(Z_s\theta)
                      =E T_{|Z_s|}(1-2x).
\]
将 \(|Z_s|>m\) 的项换成一，误差至多 \(2s/(a^2m^2)\)，在 \(x=0\) 为零。取 \(m=\lceil\sqrt{6/\epsilon}/a\rceil\)，两份相减得 (747)。这里没有对整条 Markov 路径用原始跳数截断，后者一般需要 \(O(a^{-2})\) 步。

以包含 \(G\) 支撑且外扩 \(C_*(m+5)a\) 的四维原盒为 \({\cal B}\)，再给一圈常数格余量。盒外条件投影记作 \(R_{\rm out}\)。[RUN §1](RUN.md) 的有限传播和保条件积分给
\[
                 R_{\rm out} Q_a(I-P)G=0 .                        \tag{748}
\]
确实 \(P^jG\) 与任何一个盒外有界函数的内积，在 \(0\le j\le m\) 均等于原内积。逐步更新时只需触及已扩张的支撑旁的边，盒外函数不读被重抽的边。选定每一步的日程后作此核验，再平均。最后用 \(Q_a(0)=0\)。此论证不要求 \(P\) 和 \(R_{\rm out}\) 对易。

设 \(f\) 为 \(Q_a(I-P)G\) 在实区间 \([-2,2]\) 上的度量投影。令
\[
      J=\tfrac14(f-R_{\rm out}f),\qquad |J|\le1,\qquad
      \|J-\tfrac14 q({\cal L})G\|_2\le\epsilon/2 .                 \tag{749}
\]
因 \(q({\cal L})G\) 在该区间，裁剪误差相对于它不增加，而 (747)–(748) 给
\(\|R_{\rm out}q({\cal L})G\|_2\le\epsilon\)。这就证明 (749)。\(f\) 由盒内原边读取。\(R_{\rm out} f\) 仅依相邻边界，因给完整盒外以后，内部原作用只含内边和与之共面的边。故 \(J\) 对盒外条件均值为零，其支撑在固定物理盒及边界。由 (746) 第二项及 \({\cal P}_K\) 与 \({\cal L}\) 对易，取 \(\epsilon\) 足够小有
\[
          \boxed{\quad
          \|{\cal P}_K{\bf1}_{[\delta_0,\lambda]}({\cal L})J\|_2
                       \ge \tfrac18\zeta\sqrt{b_*/2}>0 .
                   \quad}                                         \tag{750}
\]
整个构造平移协变，盒大小与误差依赖 \(\delta_0,b_*,\lambda\)，不依 \(a,R\)。不能在未支付盒大小的情况下令 \(\delta_0\) 随 \(R\) 趋零。

## 2　轨迹迹的四维体积幂

(749) 给 [MOMENTS (706)](MOMENTS.md) 的真实条件中心化，(750) 给 [TRACE (708)](TRACE.md) 的正权。因此正区间分支中，\(4\le\ell\le c R^4\) 的偶数上都有
\[
         1+\dim D\,{\bf1}_{(0,\lambda'\ell]}({\cal L})
               \ge R^{-2b_D}\left(\frac{c R^4}{\ell}\right)^\ell ,
             \qquad \lambda'>\lambda .                            \tag{751}
\]
\(D=I\) 或 \(\Pi_0\)，\(b_D=0\) 或 \(4\)。\(c\) 可随固定的动力学窗变化。由 [SWEEP (741)](SWEEP.md)，对任意固定 \(\lambda''>\lambda\)，选 \(\lambda'\) 在两者之间，此分支有
\[
           \log{\cal Z}_{D}(n)
                    \ge c R^4 e^{-\lambda''{\cal T}}
                               -2b_D\log R-C .                    \tag{752}
\]
同时在近零分支，对任意 \(\delta_1>\delta_0\)，上端为 \(\delta_1\) 的 (741) 保证
\[
           \log{\cal Z}_{D}(n)
                    \ge c R e^{-\delta_1{\cal T}/4}
                              -2b_D\log R-C .                     \tag{753}
\]
可以统一取两式右端的较小者，**不能**对同一份信号把两式相加。

因此对 [SWEEP (737)](SWEEP.md) 的真实紧热浴轨迹，若 \({\cal T}=\kappa a^2 n\sim C_0\log R\)，
\[
 \boxed{\quad
 \liminf_{R\to\infty}\liminf_{a\to0}
     \frac{\log(1+\log{\cal Z}_{D}(n))}{\log R}
       \le\delta<1
 \quad\Longrightarrow\quad
       \Delta_\xi\ \ge\sqrt{\,2(4-\delta)/C_0\,}.
       \quad}                                                      \tag{754}
\]
若某支撑相有更低正能窗，取 \(\lambda_{g_2}<\lambda''<(4-\delta)/C_0\)，再取 \(0<\delta_0<\delta_1<4(1-\delta)/C_0\) 且 \(\delta_0<\lambda_{g_2}\)。两式独立地给出严格超过 \(\delta\) 的增长幂，均可吸收对数余项。若能额外保证 (746) 第二项以某个固定 \(\delta_0\) 沿所需全部提取成立，(754) 可放到 \(\delta<4\)。在没有此输入时，(753) 的第一幂限制仍在。

## 3　只控制局部试词的热浴互信息

(749) 的条件独立超额也可作用于任意一个平衡 Markov 终点 \(Y\)，即使终点不与起点、不同盒或不同方向独立。取固定间距网格中 \(N_0\asymp R^4\) 个互不共面的盒，令 \(J_i\) 为相应平移。对每个确定向量 \(t\) 由 (706) 的证明有 \(\log E e^{\sum t_iJ_i}\le\|t\|^2/2\)。对条件后验使用相对熵的变分下端，选 \(t_i=E[J_i\mid Y]\)，得
\[
                    I(X_0;Y)\ \ge\
                     \tfrac12\sum_i\|E[J_i\mid Y]\|_2^2 .          \tag{755}
\]
这也可由对有界线性指数的 Jensen 直接推出。每个 \(J_i\) 在原场上只依赖固定物理盒及一圈原边。需要正时间信号时，(750) 和原更新的谱下端给 (755) 的右边。见 [INFORMATION](INFORMATION.md) 的统一时标版本。
