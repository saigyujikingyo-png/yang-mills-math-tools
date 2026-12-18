# 只在中间尺度各检验一个偶数矩

ED36–54。沿 [ED1–20](BOARD.md)、[ED21–35](TRANSFER.md)。以下的“有界”均指沿同一提取有共同上端。裸格取 \(8\mid L\)，并假设 \(\beta\to\infty,\ \beta=O(\log L)\)。当使用第 84 轮时，另需 ED29–31 的原历史。以下 \(A\ge1\) 可随输入上端增大为固定数。

## 1　用 DA1 在最后一级结算

取 ED4 的 \(B\) 还满足 \(B\ge128\log(2+L)\)。假定 \(H\) 大到 DA1 对 \(H^4\) 和 \(L^4\) 在整个相对参数段 \([-1/8,1/8]\) 都可用。例如 \(H\ge2\lceil(4\beta)^3\rceil\) 足够。以 ED32 的 \(\epsilon_\beta\) 取一致上端并使其趋于零。对 \(h=H,L\)，斜率积分给
\[
 D_h(t)\le C_D(t^2+\epsilon_\beta |t|),\qquad |t|\le1/8 .
 \tag{ED36}
\]
若 \(\lambda\ge\epsilon_\beta\) 立即得到 ED25。以下取 \(\lambda<\epsilon_\beta\)。置
\[
 j_*=\min\{j:u_j\ge\epsilon_\beta\},\qquad
 \epsilon_\beta\le u_{j_*}<4\epsilon_\beta .
 \tag{ED37}
\]
**ED5 只需在 \(j< j_*\) 取用。** 由 ED36 替代末层的确定上端后仍有 ED25。以下给出细节，避免把高能端误作任意幅度的高斯尾。

写 \(u_*=u_{j_*},\ v_*=v_{j_*}\)。对任意 \(0<\theta\le1/8\)、任意符号 \(\sigma\)，任取第 \(j_*\) 层块集 \(\mathcal D\)，由 [U92](../physical-uniform147/README.md) 直接得
\[
 E_{H,\beta}\exp\Big[\theta v_*
               \sum_{C\in\mathcal D}\sigma(z_C-a_H)\Big]
   \le \exp\big[|\mathcal D|v_*D_H(-\sigma\theta)\big].
 \tag{ED38}
\]
这里 \(\mathcal D\) 确定，层与块都在 \(H^4\) 内。逐单位格胞赋相对倾斜 \(-\sigma\theta\)，不用小盒 DA1。由 \(e^{x_+}\le1+e^x\) 展开所有块的乘积，再用 ED38，得
\[
 \log E_{H,\beta} e^{\theta v_*\sum_{C\in\mathcal P_{j_*}}
                           (\sigma(z_C-a_H)-3A u_*)_+}
 \le \frac{H^4}{v_*}\,
         \exp\!\left[v_*\{C_D(\theta^2+\epsilon_\beta\theta)
                              -3A u_*\theta\}\right].
 \tag{ED39}
\]
取 \(A\ge 2C_D+1\)。若 \(u_* /(48A)\le\theta\le u_* /(12A)\)，则
\(C_D(\theta+\epsilon_\beta)\le A u_*\)，所以右侧至多
\((H^4/v_*)e^{-B/24}\)。

当 \(\lambda\le|t|\le u_* /(12A)\)，按 ED15 选 \(i\le j_*\)，只用 \(j=i,\ldots,j_*-1\) 的权，余权 \(w_*=4^{-(j_*-i)}\) 给末层的正部和。这次 ED14 右边须加该正部和乘 \(v_*\)。末层的有效倾斜为
\[
 \theta=|t|/w_*=|t|\,u_*/u_i
          \in [u_* /(48A),u_* /(12A)] .
 \tag{ED40}
\]
因此 ED16 的误差只需改成 \(e^{-B/24}\le\lambda^2\)。若 \(|t|\ge u_* /(12A)\)，直接在原 \(L\) 上用 ED36，因 \(\epsilon_\beta\le12A|t|\)。至此得到全部 ED25。特别若 \(j_*=1\) 或第一个 \(t\) 区间为空，证明无需对空区间另作假定。提高 \(A\) 时 ED5 阈值放宽。

## 2　与原格压强等价的矩条件

取
\[
 \mathcal J=\{j: u_j<\epsilon_\beta\},\quad
 M_L=\sup_{\lambda\le |t|\le1/16}\Delta_L(t)/t^2,\qquad
 M_\infty=\sup_{\lambda\le |t|\le1/16}\Delta_\infty(t)/t^2 .
 \tag{ED41}
\]
沿 ED4、36 及本页的 \(B\) 条件，以下三项等价。最大值在空集上取零。
\[
 \boxed{\qquad
 M_L=O(1)
 \quad\Longleftrightarrow\quad \max_{j\in\mathcal J}Q_{h_j}(B)=O(1)
 \quad\Longleftrightarrow\quad \max_{j\in\mathcal J}R_{h_j}=O(1).
 \qquad}                                                       \tag{ED42}
\]
从左向右用 ED26、28。反过来，分位有界就给 ED5，偶数矩有界也给 ED5，再用 ED37–40。任何一项趋于无穷时，其余两项同时趋于无穷，由任意有界子列的同一证明即可。大盒 ED25 等价于 [SF39](../physical-shift174/BLOCKS.md) 在同一 \(\lambda\)、\(t_0=1/16\) 上有共同常数。正向用凸割线，小于 \(\lambda\) 的部分不付常数余量，反向对两个符号相加即可。

再有 ED30 且 \(\mathcal E_{\lfloor L/2\rfloor}=O(\lambda^2)\) 时，
\[
                  M_\infty=O(1)\quad\Longleftrightarrow\quad M_L=O(1).
 \tag{ED43}
\]
用 ED24 的第二、三行，取 \(h=L,\ r=L/2,\ l=\infty\)。在 \(|t|>1/256\) 处，直接用 DA1 的积分及极限，故 16 倍的延伸不改上端。ED35 另给在指定窗口上的无倍率误差。热力学差只取值，不选相共存时的某一支导数。

**如何否证。** 例如取 \(B\) 如 ED31，\(\delta=L^{-1/2}\beta^{-1}\)，令 \(H\) 为不小于 \(2B^{1/4}\delta^{-1/2}\) 的最小二次幂。则 \(\lambda\in(\delta/4,\delta]\)，
\[
 2 B^{1/4}\epsilon_\beta^{-1/2}<h_j\le H
                <4 B^{1/4}L^{1/4}\sqrt\beta
             \quad(j\in\mathcal J),\qquad
 h_j^4<256 B L\beta^2,\qquad 2p=2\lceil64 B\rceil .
 \tag{ED44}
\]
\(H\ll k\) 及所需的 \(H\) 下端沿原限序成立。故只须在 \(O(\log L)\) 只普通周期方盒上检验各一个真裸点偶数矩。体积至多 \(L^{1+o(1)}\)，矩阶是固定次对数。这里是有限积分的个数与维度界。计算一个高阶矩的工作量不由此保证为多项式。在极小尾概率水平上，少量样本未见异常不能给出证明。

## 3　一个原零动量检验及其反向

在 [SF16–25](../physical-shift174/CROSSING.md) 的上游下，取 \(m=m_A,\ N=n-1\) 为奇数，\(M=V/256\) 是粗胞数，\(v_0\) 是 \(Y/\sqrt M\) 沿原线的平均速度平方除以 \(m\)，\(C_{\rm sp}\) 是空间流的均方。定义
\[
 t_N=\sqrt{N/V},\qquad
 H_N=\frac{V\Delta_L(t_N)}{N}
    =-\frac2N\log\int\sqrt{d\rho_{L,\beta(1+t_N)}
                                      \,d\rho_{L,\beta(1-t_N)}} .
 \tag{ED45}
\]
末项按共同 Haar 密度取几何均值，等式为原积分直接相除。若
\[
 N\ge c_0(1+C_{\rm sp}+\log(2+m v_0)),\quad
 t_N\le1/16,\quad H_N=O(1),
 \quad\text{则}\quad 1-\Gamma_m^{(N+1)}\ge c_1>0 .
 \tag{ED46}
\]
实取 \(y=Y/\sqrt M\)，将 SF31 的两个倾斜矩相加后除二，恰为 \(N H_N/2\)。在该式的中心 \(c_0'\) 取半径 \(b\sqrt N\) 得
\[
 \Pr_{L,\beta}\{|y-c_0'|\ge b\sqrt N\}
                \le 2\exp[N(H_N/2-b/16)] .
 \tag{ED47}
\]
固定 \(b\) 足够大，由 SF22 在长度 \(4b\sqrt N\) 的格间留出至少一半，排除 \(8b\sqrt N\) 行程的固定比例，接 SF18 即得。\(N\) 有界时也可选固定大 \(b\)。这一项只用一对实际 \(t_N\)，故不要求 ED25 的全段上界。若 \(m v_0=0\)，直接用零行程。

逆否有更易定位的体积结论。在 ED46 的前两项下，若 \(1-\Gamma_m^{(N+1)}\to0\)，则 \(H_N\to\infty\)。这时对任意一批 \(h\le L\) 且
\[
 \sup_h\frac{F_h(\beta)-F_L(\beta)}{t_N^2}\le C
\]
的较小盒，都有
\[
 \inf_h\frac{\Delta_h(t_N)}{t_N^2}
           \ge H_N-2C\ \longrightarrow\ \infty .
 \tag{ED48}
\]
这是 ED24 第二行。故所有这些小盒上的两端裸参数律的亲和度均至多
\(\exp[-(H_N-2C)h^4t_N^2/2]\)。在 \(h\le k\) 的区域，\(h^4\ge C K_k/t_N^2\) 即足够。若 \(t_N\to0\) 且 \(\mathcal E_{L/2}=O(t_N^2)\)，ED24 第三行还要求 \(\Delta_\infty(16t_N)/t_N^2\to\infty\)。对 \(t_N\ge L^{-4/5+\eta}\) 可由 ED35 原样取 \(t_N\)。所有比较都沿同一原耦合或以它为中心指定倾斜，不由别的裸点存在代替。

## 4　副本数和真正剩下的范围

令 \(d_*=\beta^{-3/2}\)。沿 [SF1–45](../physical-shift174/README.md) 的上游，若 ED42 任意一项有界，则
\[
 N\ge C\left(L^{4/3} d_*^{2/3}
                        +V\lambda^2+\log(2+m_A)\right)
       \ \Longrightarrow\ 1-\Gamma_{m_A}^{(N+1)}\ge c>0 .
 \tag{ED49}
\]
只需将 ED42 送入 SF39，随后用 SF45。若不采用 SF44 的截频精估，SF43 把首项换为 \(L^{4/3}\)。在 ED44 档连 SF40–45 都可省去。由 SF17 的 \(C_{\rm sp}+L^2 v_0\le C L^2 d_*\)，ED25 在 \(t_N\ge\lambda\) 及其余小半段的凸割线已给 ED46，故
\[
 \boxed{\quad N\ge C\big(L^3/\beta^2+\log(2+m_A)\big)
       \ \Longrightarrow\ 1-\Gamma_{m_A}^{(N+1)}\ge c>0 .
       \quad}                                                   \tag{ED50}
\]
当 \(N/V\) 较大时改以 \(t=\lambda\) 或 \(t=1/16\) 在 SF31 取半径 \(b\sqrt N\)，也可直接在 \(t=1/16\) 用 ED25 及 \(\log m=o(V)\) 处理 \(t_N>1/16\)。后一项 \(\log m_A\) 保留原时刻。若另取 [NR96](../physical-normal174/RETURN.md)，这项至多 \(L^3\beta^{-0.509+o(1)}\)。这里只压低漂移费，未压低时长上端。

更一般，给定 \(0<\gamma<2\)，取 \(\delta=L^{-\gamma}\)，仍以 ED44 相同的二次幂舍入方法定 \(H\)。当 \(H\le k\) 时，
\[
 \max h_j^4<256 B L^{2\gamma},\qquad
 V\lambda^2\le L^{4-2\gamma}.
 \tag{ED51}
\]
对任一固定 \(\gamma<2\)，沿本稿的限序最终都有 \(H\le k\)。例如 \(\gamma=2/3\) 时测试体积 \(L^{4/3+o(1)}\)，漂移费 \(L^{8/3}\)。\(\gamma=3/2\) 时测试体积 \(L^{3+o(1)}\)，漂移费 \(L\)，在 ED49 内已低于首项。不同选择的矩条件覆盖不同的盒，未把较短的表自动延长。

反过来，在 ED44 档若
\[
 N\gtrsim L^3/\beta^2+\log(2+m_A),\qquad
                1-\Gamma_{m_A}^{(N+1)}\to0 ,
 \tag{ED52}
\]
则 \(t_N\to0\)，否则 DA1 和 SF31 在固定小倾斜上已排除该支。必要时对 \(N\ge cV\) 的子列取充分大的 \(b\sqrt N\) 使 ED47 型的右端指数小于 \(-c' V\)。在余下序列上 ED46–48 均适用。由 ED25、ED42 及 ED50 的逆否，
\[
 \boxed{\quad
 M_L,\ M_\infty,\ \max_{j\in\mathcal J} R_{h_j},\
       \max_{j\in\mathcal J} Q_{h_j}(B)
                           \longrightarrow\infty .
 \quad}                                                        \tag{ED53}
\]
利用 ED48 还可缩短表。令 \(H'\) 为不小于 \(2 B^{1/4}t_N^{-1/2}\) 的最小二次幂，若 \(H'\) 小于 DA1 最小几何则先用 DA1 在 \(L\) 上的 ED36。实际上 \(H_N\to\infty\) 要求 \(t_N=o(\epsilon_\beta)\)，但未必使 \(H'\gtrsim\beta^3\)。为避免整除或几何丢失，取 \(H'\) 至少为不小于 \(2\lceil(4\beta)^3\rceil\) 的最小二次幂。则
\[
 (H')^4\le C\big(B/t_N^2+\beta^{12}\big),\qquad
 \lambda'=4\sqrt B/(H')^2\le t_N,\qquad
                 \max_{j\in\mathcal J'} R_{h'_j}\to\infty .
 \tag{ED54}
\]
ED31 同一 \(B\) 够用，\(H'\ll k\) 来自 ED52。对这份新表 \(M_L\ge H_N\)，再用 ED42 即得。实际首次失配越晚，这个必要条件所查的最大体积可以越小。
