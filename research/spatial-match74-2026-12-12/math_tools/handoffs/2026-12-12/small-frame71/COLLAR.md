# 不同中心井、图外跃迁与切分误差

沿用 [FRAME](FRAME.md)。写 \(\mathcal O_a(t)\) 为 (S4) 在 \(D_t\) 上的像，\(0<t\le 2\rho\)，\(\rho=c_0/\sqrt{\mathcal R}\)。采用原空间边的乘积弦距 \(d_2(U,U')=\|U-U'\|_2\)。下面均在原 Hilbert 空间计算，限制到物理态也成立。设 \(L_{\max}=\max_i L_i\)。

## 1　真实边距

任意 \(a\ne a'\) 的两个不同中心三元组有
\[
 \operatorname{dist}(\mathcal O_a(2\rho),\mathcal O_{a'}(2\rho))
                   \ge c_G\sqrt V/L_{\max}.                      \tag{S18}
\]
若中心平凡，便无此项。取有 \(a_i\ne a'_i\) 的轴，写 \(P_i(x;U)\) 为自 \(x\) 绕一圈的原链接积。对 \(U=F_a(g,y)\)，逐边改成 \(a_e\) 后，圈积成为中心 \(a_i\)，与根处共轭无关。逐因子望远镜并对起点平均有
\[
    \frac1V\sum_x |P_i(x;U)-a_i|
          \le \frac{L_i}{\sqrt V}\|y\|_2 .
\]
同理比较两份原场，右端换为 \(L_i d_2(U,U')/\sqrt V\)。中心是有限群，两个不同元素距离有固定正下端。用 (S3) 后的 \(L_i/\sqrt V\le C\sqrt{\mathcal R}\) 并预先选小 \(c_0\)，得到 (S18)。

单图内对 \(0<t<s\le2\rho\)，
\[
         \operatorname{dist}(\mathcal O_a(t),\mathcal O_a(s)^c)
                                           \ge c_G(s-t).          \tag{S19}
\]
若第二点还在图内，结论由 (S5) 得到，这一估计对闭球内各端点同样适用。一般情形，若两点弦距小于固定的单边对数半径，取每边的对数短路相连，路径全长不超过 \(C_Gd_2(U,U')\)。图开且参数闭球紧，第一次离开 \(\mathcal O_a(s)\) 时在半径 \(s\) 的像上。用 (S5) 估计这段路径即得 (S19)。若初始弦距已超过单边对数半径，缩小固定常数即可。

## 2　穿越代价

若两个规范不变集合 \(D_1,D_2\) 的距离至少 \(s>0\)，则
\[
      \|1_{D_1} K_\beta 1_{D_2}\|
         \le \min\{1,(z_{\beta/2}/z_\beta)^M e^{-\beta s^2/4}\}
         \le \min\{1,C_G^V e^{-\beta s^2/4}\}.                    \tag{S20}
\]
对行和列均把指数的一半取出，余下一半依概率 Haar 各边正好积成 \(z_{\beta/2}\)，再作 Schur 估计。单边比值有界，由 [ELECTRIC (S13)](ELECTRIC.md) 及有界参数上的连续性。磁半权至多 1，且集合与顶点平均对易，故 \(T_\beta\) 也满足同一上端。(S18) 给 \(C_G^V e^{-c_G\beta V/L_{\max}^2}\)，(S19) 给 \(C_G^V e^{-c_G\beta(s-t)^2}\)。特别在固定空间尺寸、不同中心之间，直接一步跃迁按 \(\beta\) 指数小。这里不控制许多步通过井外通道的总跃迁。

## 3　平滑切分

若实值正规切分 \((\chi_j)_j\) 满足
\(\sum_j\chi_j^2=1\)、各 \(\chi_j\) 规范不变，并有
\(\sum_j|\chi_j(U)-\chi_j(U')|^2\le C_\chi^2 d_2(U,U')^2\)，则
\[
   \left\|T_\beta-\sum_j\chi_j T_\beta\chi_j\right\|
             \le C_G C_\chi^2 V/\beta.                           \tag{S21}
\]
事实上先对 \(K_\beta\) 计算，差核是正核乘
\(\frac12\sum_j(\chi_j(U)-\chi_j(U'))^2\)。
各行 \(d_2^2\) 的积分为 \(2M\int_G s(g)e^{-\beta s(g)}dg/z_\beta\)，至多 \(C_G V/\beta\)，例如用 \(u e^{-u}\le C e^{-u/2}\) 和 (S20) 的单边比。再由对称性与投影得到 (S21)。

例如给 \(0<t<s\le2\rho\)，取 \(\theta\) 在半径 \(t\) 以内为 0，至 \(s\) 线性升到 \(\pi/2\)。对应中心函数为 \(\chi_a=\cos(\theta(\|y\|_2))\) 在 \(\mathcal O_a(s)\) 内的值，外部补零。另取井外函数在每个井内为 \(\sin\theta\)，其余处为 1。由 (S18) 不同井的内域不交，(S5)、(S19) 给 \(C_\chi\le C_G/(s-t)\)。共同共轭保持范数，故可直接用于原转移。此切分在固定格 \(s-t\gg\beta^{-1/3}\) 时，误差为 \(o(\beta^{-1/3})\)。
