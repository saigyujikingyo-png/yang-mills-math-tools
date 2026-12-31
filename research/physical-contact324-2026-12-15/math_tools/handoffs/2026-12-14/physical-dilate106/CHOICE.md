# 在一组有理时长中选一处热能波动较小的点

固定 \(p\)，令 \(Q\) 为大正整数，\(q\in[Q,2Q]\) 为满足
\(q\equiv1\bmod p\) 的整数。令
\(\tau=Q/q,\ T_0=px/Q,\ B_i=T_0 E_i\ge0\)。先在普通空间选定 \(m>0\) 和 \(E\)，
要求该标记上至少有一根能量不超过 \(E\)。记
\[
 H=1+T_0E+Q^3(1+\log Q)^A,\quad
 L=D_0\left(\sqrt H+H/Q\right),\qquad
 h_i=\operatorname{sech}\frac{2\pi p(m_i-m)}{QL}.                     \tag{3}
\]
\(A\ge0\) 为[短时上端](../../2026-12-12/physical-axis84/UV.md)允许的固定对数幂。
\(D_0\) 是稍后取够大的常数。重要的是，\(h_i\) 不依赖待选的 \(q\)。
令
\[
 F(\tau)=\log\sum_i h_i e^{-\tau B_i}.
\]
取正紧空间盒。对 \(1/4\le\tau\le3/2\)，
\(-2H\le F(\tau)\le C H\)。下端只取一根，故宽窗内的低能或多重态无需另外剔除。
直接微分可得 \(F'=-\mathbb E_\tau B_i,\ F''=\operatorname{Var}_\tau B_i\)。
在 \([3/8,5/4]\) 上 \(|F'|\le C_1H\)，二阶导数的总质量至多 \(2C_1H\)。
以下常数可依赖盒和 \(p\)，均与 \(D_0\) 无关。

## 1　选点

存在上列 \(q\)，对所有 \(|v|\le 1/16\) 同时有
\[
      0\le F(\tau+v)-F(\tau)-vF'(\tau)
         \le C_2H(v^2+|v|/Q).                                     \tag{4}
\]
给出取整细节。把 \(F''\) 限于 \([3/8,5/4]\)，作为直线上的非负测度 \(\mu\)。
在 \([2/3,3/4]\) 中找一点 \(s\) 使
\(\mu[s-\eta,s+\eta]\le C_3 H\eta\) 对每个 \(\eta>0\) 成立。
否则用反例的开区间盖住该段，取有限子盖，再依半径从大到小保留不交的区间。
被删去的都在某个保留区间的三倍内，故原段长度至多
\(6\mu(\mathbb R)/(C_3H)\)。取 \(C_3>144C_1\) 矛盾。这里 \(\mu\) 没有原子。
取 \(Q/s\) 最近的 \(1\bmod p\) 整数 \(q\)，当 \(Q\) 充分大有 \(|s-\tau|\le C_p/Q\)。
在 \(\tau\) 到 \(\tau+v\) 间积分两次即得 (4)。

## 2　带内集中

此后只用选中的 \(q\)，写
\[
 b_i=\tau B_i,\quad b_*=-\tau F'(\tau),\quad
 z_i=b_i-b_*,\quad d=\tau L,\quad \omega_i=2\pi p(m-m_i)/q.
\]
则 \(h_i=\operatorname{sech}(\omega_i/d)\)，且 \(b_*\le C_1H\)。
记 \(\mathbb E_*\) 的权重为 \(h_i e^{-b_i-F(\tau)}\)。由 (4)，
\[
              \mathbb E_* e^{v z_i}\le
            \exp[C_2H(v^2+|v|/Q)]\qquad(|v|\le1/16).                \tag{5}
\]
逐根并不要求 \(|z_i|\le d\)。常数 \(D_0\) 增大时，(5) 仍有同一上端，
但所选的 \(q\) 和平均值可变。取 \(v_0=(\sqrt H+H/Q)^{-1}\)，便有
\(\mathbb E_*e^{v_0|z_i|}\le 2e^{2C_2}\)。
正负热端同时使用，排除了仅以一侧熵或能量平均来替代波动估计的做法。
