# 真实热浴末端的 Shannon 信息

取 [SWEEP](SWEEP.md) 的 \(D_m\) 链，\(X_0\sim\omega\)，\(X_n\) 为其 \(n\) 次更新末态，\({\cal T}=\kappa a^2 n\)。可观测 \(Y=X_n\)，也可只观测
\(Y=\tau_Z X_n\)，其中 \(Z\) 为与其余量独立的均匀全细格平移。后者只留零总动量。记
\[
        {\cal I}_D(n)=I(X_0;Y),\qquad
        0\le {\cal I}_D(n)\le\log {\cal Z}_D(n).                  \tag{756}
\]
下标 \(D=I,\Pi_0\) 与 [SWEEP (739)](SWEEP.md) 一致。上端由对真实二端概率比的对数作 Jensen。反向不以 \(\chi^2\) 支付 Shannon 下端。以下证明 [BAND (754)](BAND.md) 可用更弱的 \({\cal I}_D\) 上端。

## 1　单行的任意线性指数矩

令 \(G\) 是 [RUN (688)](RUN.md) 的实有界探针，\(G_i\) 是其中一条坐标轴上相隔至少 \(D_0\) 的平移，整条行跨度小于 \(R/2\)。对每个实系数表 \(t\)，
\[
                 \log E\exp\left(\sum_i t_i G_i\right)
                                    \le C\sum_i t_i^2 .             \tag{757}
\]
这里 \(G\) 可用 (686) 的任一单位内部方向。其单轴差抽出以前也有幅度一。先设 \(\|t\|_\infty\le t_*\)，\(t_*\) 为待定小常数。给原场后取相互独立的 \(\pm1\) 符号，条件均值为 \(G_i\)。由 Jensen，左端的指数至多
\[
       \prod_i\cosh t_i
        \sum_{A\subseteq\{1,\ldots,N\}} E\prod_{i\in A}G_i\,
                                      \prod_{i\in A}\tanh t_i .
\]
单点项因均值零消失。对 \(|A|\ge2\) 用 [ROUND (696)](ROUND.md)，按轴位置递增排序。以
\(\omega(r)=(1+r)^{-8}\)，每个最近邻权至多为相邻左右两权之和，行外端取零。逐点展开为选择左或右缝。保留被选缝各一次，便得到若干互不交错、各至少两点的递增路径。每份路径表的指派至多 \(2^{|A|}\) 种，因为先知道全部路径就知道 \(A\)。将重复权以一控制，\(|\tanh t|\le|t|\)。整份非负上端可再放宽为所有递增路径权和的指数。确实互异路径的无序组在该指数展开中已经按排列次数出现，其他项非负。

若按轴排序后的原位置为 \(s_i\)，全部长度 \(r\ge2\) 的路径权和至多
\[
 (2C)^r\sum_{i_1<\cdots<i_r}
        \prod_{\alpha=1}^r |t_{i_\alpha}|
        \prod_{\alpha<r}\omega(s_{i_{\alpha+1}}-s_{i_\alpha})
  \ \le\ C_1^r t_*^{r-2}\sum_i t_i^2 .
\]
最后 \(r-2\) 个系数以 \(t_*\) 控制，逐个对权求和，首两系数用 \(2|uv|\le u^2+v^2\) 和可和权。选 \(C_1t_*<1/2\) 便得 (757)，另有 \(\sum\log\cosh t_i\le\sum t_i^2/2\)。若某些 \(|t_i|>t_*\) 则先把这些项以 \(\sum |t_i|\le t_*^{-1}\sum t_i^2\) 支付，余下应用已证版本。删点后的行仍有足够间距。

正区间部分可用 [BAND (749)](BAND.md) 的 \(J\) 及 \(N\asymp R^4\) 个互不碰面的盒，(757) 由真实条件独立即得。无论哪种版本，若使用同一个平稳 Markov 算子 \(A\) 得到 \(A G_i\) 或 \(A J_i\)，(757) 保持，因对任意系数先合并，再以 Jensen 和平稳性估计。此处不要求 \(A\) 又保持原来的空间支撑。

## 2　有限动量和有限精度的平移补报

取 \(F=G\) 或 \(J\)，假设
\[
           \|{\cal P}_K{\bf1}_{(0,\lambda]}({\cal L})F\|^2
                         \ge b>0,\qquad |F|\le1 .
\]
给定 \(\lambda'>\lambda\)，可固定 \(s>0\) 使 \(V=H_s F\)，\(v={\cal P}_K V\) 满足
\[
          \|v\|^2\ge b e^{-2s\lambda},\qquad
                    \langle v,{\cal L}v\rangle\le\lambda'\|v\|^2 .
                                                                    \tag{758}
\]
证明先在 \(\lambda,\lambda'\) 间取 \(\lambda_1\)。低于 \(\lambda_1\) 的能量期望由 \(\lambda_1\) 支付，其余以 \(\sup_{x\ge\lambda_1} x e^{-2sx}\) 支付。后者除以 \(b e^{-2s\lambda}\) 趋零。由 [SWEEP (738)](SWEEP.md) 与 \(0\preceq S\preceq I\)，在充分细格上
\[
        \|{\cal P}_K D_m^n V\|^2
           =\langle v,S^n v\rangle
        \ge \|v\|^2(1-\kappa a^2\lambda')^n
        \ge b' e^{-\lambda''{\cal T}},\qquad \lambda''>\lambda'.    \tag{759}
\]
中间在 \(S\) 的 \(v\) 谱概率上用 \(x^n\) 的凸性。该做法只需二次型比较，避免把 \(P\) 的某份低谱投影误当成 \(S\) 的低谱投影。

若末端做了平移，取固定 \(h>0\) 为足够小的嵌套粗格距，\(4Kh\le1\)，\(R/h,h/a\) 均为整数。等价地生成平移
\[
      Z=C+U-U',\qquad
      C\ \text{均匀于 }(h\mathbb Z/R\mathbb Z)^4,\quad
      U,U'\ \text{独立均匀于 }[0,h)^4\cap\mathbb T_a .              \tag{760}
\]
三者相互独立。因为 \(U-U'\) 模 \(h\) 均匀，\(Z\) 确实是全原格均匀元。补报 \(C\) 只付 \(4\log(R/h)\)。去掉这份粗移后，残移的平均算子 \(A_h\) 的乘子为
\(|E e^{ipU}|^2\ge0\)，在 \(|p|\le K\) 时至少 \(1/2\)。这里使用两份独立小移的差以免高频产生负号。若一开始没有随机移，取 \(C=0,\ A_h=I\)，费用为零。

## 3　后验均值的能量

给定任何 \(Y\)，若有场函数 \(V_i\) 满足 (757)，则
\[
       I(X_0;Y)\ge\frac1{4C}\sum_i
                      \|E[V_i(X_0)\mid Y]\|_2^2 .
\]
这是对给定 \(Y\) 的后验相对于 \(\omega\) 使用指数试函数，取 \(t_i=E[V_i\mid Y]/(2C)\)。为自足，对任一后验 \(\rho\ll\omega\)，Jensen 给
\(\int f\,d\rho-D(\rho\Vert\omega)\le\log\int e^f d\omega\)，再平均即可。若不绝对连续，下端平凡。

取相同 \(V=H_s F\) 的 \(N\) 个平移。应用于 \((Y,C)\)，各条件均值的范数为 \(\|A_h D_m^n V\|_2\)，因为原场平稳可逆，补报的粗移可消去且残移核自伴。因此 (759) 和 (760) 给
\[
  \boxed{\quad
        {\cal I}_D(n)\ge c N e^{-\lambda''{\cal T}}
                          -4{\bf1}_{D=\Pi_0}\log(R/h) .
         \quad}                                                    \tag{761}
\]
只在证明中补报，不改变被检验的二端律。一般的隐平移若直接报告全原步号会多付 \(4\log(1/a)\)，在这里不允许。时间 \(s\) 只用于后验测试，真实 \(D_m\) 的轨迹长度始终为 \(n\)。

在 [BAND (746)](BAND.md) 的近零部分，取 \(F=G\)、一行 \(N\asymp R\) 的平移，以任意固定 \(\lambda''>\delta_0\) 使用 (761)。在正区间部分，取 \(F=J,\ N\asymp R^4\)，任意固定 \(\lambda''>\lambda_{g_2}\)。于是对局部更新，
\[
 \boxed{\quad
 {\cal T}\sim C_0\log R,\qquad
 \liminf_{R\to\infty}\liminf_{a\to0}
       \frac{\log(1+{\cal I}_D(n))}{\log R}
       \le\delta<1
   \quad\Longrightarrow\quad
            \Delta_\xi\ge \sqrt{\,2(4-\delta)/C_0\,}.
        \quad}                                                     \tag{762}
\]
只需近零阈值满足 \(\delta_0<(1-\delta)/C_0\)，并在二者间取余量。该判据与 (754) 的质量系数一致，但检验量不大于 (754) 的检验量。对完整片更新只用单行 (761)，同一假设给 \(\sqrt{2(1-\delta)/C_0}\)。完整片的全轨迹迹判据 (742) 更强，因其使用了任意高张量次。两者的上端要求不同。

若用原连续热浴，以 \(Y=\tau_Z X_{{\cal T}/2}\) 代替 \(D_m\) 轨迹，取 \(s=0\)，则条件均值为 \(A_h H_{{\cal T}/2}F\) 的平移。(759) 可直接由 (745)、(750) 得到，相同 (761)、(762) 成立。原连续路径的二端信息可能因原子部分而无限。[真实粗输出](RECORD.md) 给出在同一 Run 上总有物理有限上端的版本。
