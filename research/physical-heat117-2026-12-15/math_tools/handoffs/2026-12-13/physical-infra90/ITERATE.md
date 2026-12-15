# 每一轮将热熵上端的幂次乘以四分之三

沿用 [MIRROR](MIRROR.md)。本页只缩一根轴。保留三根真实原空间轴长度 \(R=R_p\)。对 \(v\) 足够大，记
\[
  t=t_v=4/d_v,\qquad
  K_v=\limsup_{N\to\infty}\limsup_{p\to\infty}
           {t_v^3 H_{N,p}(t_v)\over R_p^3}.
\]
固定 \(u\ge0\)，\(x_i=b_i+u,\ y_i=1+\log x_i\)。在指定中心 \(u=0\)。在 [REBASE](REBASE.md) 的应用中只要求每个充分大的 \(N\) 上充分大的 \(p\) 合格。以下常数不依赖 \(v,u\)。

**目标与初始界。** 有固定 \(C,P\)，
\[
          K_v\le C y_v^P,\qquad p_h(t_v)\le t_v^{-4} K_v .       \tag{I4}
\]
先用 [UV (U1)–(U4)](../../2026-12-12/physical-axis84/UV.md) 的原单轴上界 \(K_v\le C x_v^{P_0}\)。\(u>0\) 时它的统一性见 REBASE。只在这一步和高层局部替换引用旧的粗幂次。对固定 \(v\)，由 \(t_{v+1}\le t/2\) 和热熵单调性，在充分大的 \(N\) 继而充分大的 \(p\) 上，
\[
   t^3 H(t/2)/R^3\le L_v^3(1+K_{v+1})=:\mathcal K,\qquad
                       \mathcal K\le C x_v^{P_0+1}.              \tag{I5}
\]
这里及后面的充分大条件允许依赖固定 \(h,v\)。最后一界提高 \(v\) 的统一下端即可。

## 1　将中间层与高层放在一个尺度选取里

记 \(D_j=d_{j-1}/d_v\)，\(j>v\)。令 \(m\) 为首个
\[
       d_m/d_v\ge y_v^B(1+\mathcal K)^{1/4}.                    \tag{I6}
\]
\(B\) 为充分大的固定整数。因 \(L_i\le \log b_i\) 和 \(x_i-x_v=c_G\log(d_i/d_v)\)，首达条件给
\[
 x_m=x_v+O_B(\log x_v),\qquad
 d_m/d_v\le C y_v^{B+1}(1+\mathcal K)^{1/4}.                    \tag{I7}
\]
具体地，上一步未达，故 \(x_m\le x_v+C_B\log x_v+C\log\log x_m\)，可先得 \(x_m\le2x_v\)。\(D_j/y_j^B\) 以后递增。以 \(B\) 超过 [M3](MIRROR.md) 所需次数至少二次，即对 \(j>m\) 均保证 (M3)。

在 \(j>m\) 中，把 \(D_j\le x_j^Q\) 的层称为中段，余下称为高段。\(Q\) 是足够大的固定数。\(D_j/x_j^Q\) 递增，故两段各自连续。高段用 [AREA (V1)](../../2026-12-12/physical-axis84/AREA.md)，记其散度系数为 \(C x_j^A\)。中段用 [SPARSITY (S1)](SPARSITY.md)，取 \(F>4Q+20\)。后者的局部读取半径只用 \(y_j\) 的固定次幂。令
\[
  g_j=\begin{cases}
         \lceil y_j^D\rceil &\text{中段},\\
         \lceil x_j^{300}\rceil &\text{高段},
       \end{cases}\qquad
       w_i=\sum_{j=i+1}^N g_j/d_{j-1}.
\]
\(D\) 足以容纳 S1 的全部宽度和原锥。选 \(Q>\max(1000,8A+100,300+(P_0+1)/4+10)\)，还可为旧稿固定几何幂加大。再选 \(B>4D+100\) 并满足 (M3)。这些选择不循环，\(F\) 仅增加 SPARSITY 中的罚重和证明用填充盒，不增局部半径的次数。

令
\[
   l(j)=\max\{l:d_l^2\le d_v d_{j-1}\},\qquad
   \lambda_j=1/d_{l(j)}.
\]
则 \(l(j)\ge v\)，
\[
       D_j^{1/2}\le \lambda_j d_{j-1}
           \le y_j D_j^{1/2},\qquad
       \lambda_j/t\le y_j/(4\sqrt{D_j}).                          \tag{I8}
\]
这是在几何平均尺度上取整。\(l(j)\) 不减，各值至多连续出现两次，因为两次放大阈值用的 \(L_{j-1}L_j\ge L_{l(j)}^2\)。第一次出现取 \(r_j=\lambda_j\)，重复一次取 \(\lambda_j/5\)。由 \(L_i\to\infty\)，\(r_{j+1}\le r_j/5\)。\(t/(2\lambda_j),R/(2\lambda_j)\) 都是偶整数，且 \(2\lambda_j\le t/16\)。大 \(v\) 后出现的各 \(l(j)\) 可统一避开小 \(L\)。

核对两段交界的宽度。\(x_{j+1}/x_j\) 和 \(y_{j+1}/y_j\) 一致趋于一，\(L_i\ge3\)，所以每段的宽度尾各自至多常数乘首项。若高段首层为 \(q\)，则
\[
   \sum_{j\ge q}g_j/d_{j-1}\le C x_q^{300}/d_{q-1}.
\]
相对 \(\lambda_q\) 至多 \(C x_q^{300-Q/2}\)，相对任何此前的 \(\lambda_j\) 更小。乘以 \(d_m\) 则至多
\(C y_v^{B+1} x_v^{(P_0+1)/4}x_q^{300-Q}=o(1)\)。
中段尾相对 \(\lambda_j\) 至多 \(C y_j^D/\sqrt{D_j}=o(1)\)。由此 \(d_m w_m\le C y_m^D\)，且所有 \(w_{j-1}=o(r_j)\)。顶层读锥另加 \(C(J_j+1)/d_{j-1}\) 也保留余量。高段的 \(d_{j-1}\gg x_j^{300}\)、\(\lambda_j d_{j-1}\gg x_j^{301}\) 及以后所有 \(x_N^{63}\ll\lambda_j d_N\) 均由 (I8) 和相邻倍率给出。这些正是使用旧气体修补及其顶层例外计数所需的几何量。

## 2　按带收费

按 [B6–B9](../../2026-12-12/physical-axis84/RECURSION.md) 选 \(B_N(c)\) 为完整空间片、\(B_j(c)\) 为半宽 \(w_j\) 的实际原边带、\(C_j(c)=B_{j-1}(c)\)。两端 \(Y\) 为距中心约 \(r_j/2\) 的两条 \(B_j\) 带，按 \(j\) 层取整。长圆上可同时安放 \(R/(2\lambda_j)\) 个复制，覆盖全部空间。中段在 [OVERLAP](OVERLAP.md) 的滑窗内使用 (S1)，仅丢掉接缝附近的固定条复制。分摊 (O1) 及误差，再除以 \(R^3\)，得
\[
 R^{-3} I_{P_t}(B_j:Y\mid C_j)
    \le C {\lambda_j\over t}
         \left[{H(t)\over R^3}+t d_j^4 x_j^{-F}\right]+o_R(1).
                                                                    \tag{I9}
\]
高段另取原 [B1](../../2026-12-12/physical-axis84/BRIDGE.md) 的延拓，用 (V1) 代替 (S1)，右侧改成
\[
      C {\lambda_j\over t}
         \left[x_j^A{H(t)\over R^3}+t e^{-c x_j^2}\right] .       \tag{I10}
\]
两式回到的是同一短圆同一带。上确界涉及的中心都能平移到本步原子格点，始终按原嵌入作平移。

由 (I8)，
\[
   \sum_{j>m}3^{j-m-1} {\lambda_j\over t}
           (1+\mathbf1_{\rm 高段}x_j^A)=o_{v\to\infty}(1).       \tag{I11}
\]
例如统一用 \(C y_j D_j^{-3/8}\) 上控未乘 3 的项，高段用 \(A/Q\le1/8\)。\(D_{j+1}/D_j=L_{j-1}\to\infty\)，故几何求和由首项控制。乘 \(t^3\) 后，中段 (I9) 方括号的末项为
\((t d_j)^4 x_j^{-F}\le C y_j^4 x_j^{4Q-F}\)，高段相应项也有界。

回忆链式不等式。原 Wilson 场给定两张端片后内外条件独立。把端片从第 \(N\) 层逐层换回第 \(j\) 层，每次转移条件时至多另付该层两端各一次信息；两条远端带相隔足够远，条件比较的另一侧始终落在读锥以外。准确地按 (B9)，若第 \(j\) 步费用为 \(E_j\)，总和至多 \(\sum_{j>m}3^{j-m-1} E_j\)。\(C_j\) 只须与 \(B_j\) 一起读入，毋须独立由 \(B_j\) 生成。以时间 0 和 \(t/4\) 的两片应用[单圆熵 (2)](../../2026-12-12/physical-cone83/ENTROPY.md)，\(H(t)\le 2I(X_0:X_{t/4})\)。在第 \(m\) 层停止，按 (B10) 的独立输出噪声上界，
\[
 I(B_m(0):X_{t/4})\le C (R d_m)^3(1+d_m w_m)\log(2+x_m).
\]
选择 \(N>m\) 即可。全部 \(o_R(1)\) 是在固定 \(N\) 的有限求和中，先让 \(R\to\infty\) 消去。按 (I11) 吸收 (I9)、(I10) 中含 \(H(t)\) 的项，再取 \(N\) 的上极限，并代入 (I6)–(I7)，得
\[
      1+K_v\le C y_v^{C'}(1+\mathcal K)^{3/4}
              \le C y_v^{C''}(1+K_{v+1})^{3/4}.                 \tag{I12}
\]
指数 \(3/4\) 来自 (M2) 的**四维**格密度和停止带只需的**三维**体积。若给坏胞每点只分摊三维熵密度，这里不会有小于一的幂次。

## 3　迭代与原无限空间热压

取 (I12) 的对数，权 \(q=3/4\)。由 \(x_{i+1}-x_i\le c_G\log\log x_i\) 得
\(x_{v+k}\le C x_v(1+k)^2\)，例如先对平方根取差。于是
\[
 q^k\log(1+K_{v+k})\longrightarrow0,\qquad
 \sum_{k=0}^\infty q^k \log y_{v+k}\le C+4\log y_v .
\]
第一式用初始粗上端。由此得到 (I4) 第一条。对各实际裸格按 [X3](../../2026-12-12/physical-thermal85/RECTANGLES.md)，
\[
       t\, p_{N,p,h}(t)\le {H_{N,p}(t)\over(R-t)^3}
                       \qquad (R>t),
\]
左侧按该格的无限空间密度差计。先取原 \(p\to\infty\) 上极限，再取 \(N\to\infty\)，左侧是真正联合极限 \(tp_h(t)\)。确实可沿每个 \(N\) 选充分大的 \(p\) 逼近内层上极限，[THERMAL](THERMAL.md) 的联合唯一性保证所需换序。得 (I4) 第二条。证明未把熵本身的双重上极限与原细化提取互换。

任意 \(0<s\le1\)，取不低于固定起点且 \(t_v\le s\) 的首层。\(s/t_v\le C y_v\)，\(x_v\le C(1+u+\log(1/s))\)；固定起点的倍率仅增大常数。用 \(p_h(s)\le p_h(t_v)\)，把取整损失吸收进 \(y_v\) 的固定次幂，得到 [README](README.md) 的 (R0) 和在准入前提下的 (R+)。
