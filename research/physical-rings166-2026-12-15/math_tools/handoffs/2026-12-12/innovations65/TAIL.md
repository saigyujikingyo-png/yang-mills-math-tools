# 任意稀疏原面和面积阶上尾

## 1　单边两档耦合进入多层迹

对给定正维紧连通矩阵群和忠实酉表示，写 \(K^{\rm el}_b\) 为**未归一**卷积核
\(\exp(-b|I-g|^2/2)\)。由 [TILT (3)](../neutral-growth/TILT.md) 及 [CASIMIR (1)–(3)](../neutral-growth/CASIMIR.md)，有充分小的固定 \(\theta\in(0,1)\) 和 \(C_G\)，使
\[
      0\preceq K^{\rm el}_{\theta\beta}
                       \preceq C_G K^{\rm el}_\beta .                \tag{J1}
\]
这里 \(\beta\ge1/\theta\)，直接在 (3) 取其小耦合为 \(\theta\beta\)，大倍率为 \(1/\theta\)，再放弃额外的荷衰减。对有界 \(\beta\) 可将每个面 \(s_p\le2\) 直接用于下面 (J2)。注意 (J1) 是正算子序，逐点序恰好相反。

令 \(\mathcal P\) 为任意一组**不同**几何基本面。则同一真实圆上
\[
      \boxed{\quad E\exp\left(c_G\beta\sum_{p\in\mathcal P}s_p\right)
                      \le C_G^{|\mathcal P|},\qquad
                      c_G=(1-\theta)/3 .\quad}                       \tag{J2}
\]
特别地，右端没有每面 \(\log\beta\) 损失，也不要求矩形支撑。

先假设全为同一轴的电面。将这些面价格改为 \(\theta\beta\)，在第 \(j\) 步对应 \(n_j\) 张。其一步转移 \(T_j\) 经张量积、同一 Gauss 投影和同一磁半权左右夹乘，满足
\(0\preceq T_j\preceq C_G^{n_j}T\)。令时间格步数为 \(L\)。即使各 \(T_j\) 不交换，先按极小极大原理比较特征值，再用 Schatten Hölder 得
\[
     \operatorname{Tr}\prod_{j=1}^L T_j
        \le\prod_j\|T_j\|_{S_L}
        \le C_G^{\sum n_j}\operatorname{Tr}T^L .
\]
这给同一轴时指数系数 \(1-\theta\)。一般情形选择三轴，每个面至少含其中一轴，按一条所含轴分成三组，按原律用三项 Hölder 即得 (J2)。这个步骤沿用 [REPLICA (H3)](../innovations64/REPLICA.md) 的多层处理，修改之处是常核删面改成 (J1) 的有限比例降耦合。

一个后果是对任意确定的 \(N\) 张原面和 \(u>0\)，
\[
   \Pr\left\{\sum_{p=1}^N (\beta s_p)^2>C_G(N+u^2)\right\}
                             \le C_G e^{-u}.                       \tag{J3}
\]
令 \(X_{(j)}\) 为 \(\beta s_p\) 的第 \(j\) 大值。用 (J2) 并合所有 \(j\) 元子集，以至多 \(e^{-u-j}\) 的概率损失可令
\(c_G X_{(j)}\le\log(e C_G N/j)+1+u/j\)。对所有 \(j\) 并合，平方后求和。用
\(\sum_{j=1}^N\log^2(eN/j)\le C N\) 和 \(\sum j^{-2}\le2\) 即得 (J3)。

## 2　真半单轨道的上尾均值

在 [SMALL](SMALL.md) 的原格、切口和半单假设下，存在常数 \(C_G,s_G>0\)，使任意固定 \(p>0\) 都有
\[
  \boxed{\quad
  E\left(\operatorname{tr} C_s-
             C_G M s/\beta^2\right)_+
     \le (M s/\beta^2)\, o_R(a^p),\qquad 0\le s\le s_G .
       \quad}                                                       \tag{J4}
\]
因此 (A5) 的 \(L_\delta(s)\) 在 \(\delta\ge a^p\) 时也至多为 \(C'_G M s/\beta^2\)。这是面积阶，仍有 \(M\)。固定盒时可同时覆盖多项式个确定的切口和精度值；(J4) 本身对 \(s\) 是一致的期望上端，无须对连续观测路径取最大值。

**证明。** 写 \(\Delta_e=m_e(O(W),Y_s)-m_e(O(W^0),Y_s)\)。由条件方差最小性质和凸性，只须在真实原场及独立噪声上控制
\(\sum_e \beta^2|\Delta_e|^2/s\) 超过 \(C_G M\) 的正部均值。取 \(s>0\)，
\(r=\lceil\log^2(1/a)\rceil\)，固定盒上 \(r+1<L\)。在 (D9) 的加权条件和中，把 \(n\ge r\) 的分支另列。其每边总 \(L^2\) 范数由 \(|D_e|\le4\)、(D3) 和连通分支计数给
\(C_G\sqrt{s}\,2^{-r+1}\)，缩小 \(s_G\) 即可。对两段使用 \(|a+b|^2\le2(|a|^2+|b|^2)\)，长段代价已比任意 \(a^p\) 小。

短段的每边向量为 \(d_e=\sum_{n<r,J}p_JD_e\)。需要一个给定原场后只依赖距 \(e\) 至多 \(r+1\) 格噪声的上端。实际 \(p_J\) 可能依赖全图，不能直接把不同边的 \(d_e\) 当成局部函数。对其范数取下面两个上端的较小者 \(B_e\)。

1. 孤边用 (D8)。其余各确定分支用 (D7) 乘 (D3) 的 \(n\) 项乘积，再对全部短分支求和。
2. 孤边不利用小面，直接用 \(C_G|Y_e|\)。这是零场均值相同和孤边倾斜均值的导数有界给出的。非孤边必有与目标相接的活边，按 (D3) 和 \(|D_e|\le4\)，加上 \(40\sum_{f\sim e}|Y_f|\) 即够。

置 \(Z_e=\beta^2 B_e^2/s\)，记原场为 \(\omega\)。第一种上端给
\[
      \sum_e E[Z_e\mid\omega]
               \le C_G\sum_{n<r}2^{-n}
                    \sum_{p:\ {\rm dist}(p,\text{切口})\le C(n+1)}
                      (\beta s_p)^2 .                               \tag{J5}
\]
为看清计数，先对每个 \(e\) 取条件 \(L^2\)。大小 \(n\) 的分支用 (D9) 的同一计算，但把 \(\beta S_J\) 留在原场而不取期望。每张填充面在距 \(e\) 至多 \(C(n+1)\) 的格球内，所选分支的填充面重数和及系数至多为 \(C(n+1)^5\)。连通分支数至多 \(C^{n+1}\)，给定场的噪声系数为 \((C_G\sqrt s)^n/\sqrt s\)（\(n\ge1\)）。可缩小 \(s_G\)，使对每个 \(e\) 的条件平方根上端至多
\(C_G\sum_{n<r}4^{-n}\sum_{p:\,{\rm dist}(p,e)\le C(n+1)}\beta s_p\)，其中 \(n=0\) 包含孤边。每个格球至多 \(C(n+1)^4\) 张面，每张面至多被同一尺度的 \(C(n+1)^4\) 个目标格球使用。平方、Cauchy 和求和后几何因子吸收这些多项式，即得 (J5)。右边每一内和的面数至多 \(C M(n+1)^4\)。用 (J3) 并取 \(u=\sqrt M\)，除概率 \(C_G r e^{-\sqrt M}\) 外，(J5) 至多 \(C'_G M\)。

第二种上端给
\[
          Z_e\le C_G\beta^2\sum_{f=e\ {\rm 或}\ f\sim e}
                                  (2+|\xi_f|)^2,\qquad
              \xi_f=(Y_f-sW_f)/\sqrt s .
\]
因此将 \(Z_e\) 截到 \(H=C_G\beta^2 r^2\)，丢弃部分的总均值为 \(M o_R(a^p)\)，对任意固定 \(p\) 成立。给定原场，截断变量在格球不交时独立，可按至多 \(K=C(r+1)^4\) 色分组。各色用 Hoeffding，若总和超过其条件均值 \(M\) 以上，至少一色超过 \(M/K\)。条件例外概率至多
\(K\exp[-2M/(K^2H^2)]\)。因 \(M\asymp_R a^{-3}\)、\(K,H\) 至多为对数幂，将两类例外概率乘回最大总值 \(MH\) 仍只花 \(M o_R(a^p)\)。这给 (J4)。

**对接精度积分。** 对 \(\delta\ge a^p\)，在 (A5) 中取阈值 \(C_G M s/\beta^2\)，并对 (J4) 使用比 \(p\) 更高的固定幂。于是
\[
      \int_0^\sigma L_\delta(s)\,ds\le C'_G M\sigma^2/\beta^2
                    \qquad(0\le\sigma\le s_G).
\]
故可从 \(\sigma=O(\beta/\sqrt M)\) 才开始检验剩余的算子上尾，只损失有界的指数费用。即使对固定小 \(\sigma\)，(E1) 也表明平均迹本身可有 \(M\) 倍增长。余下精度和集体最坏方向仍待控制。
