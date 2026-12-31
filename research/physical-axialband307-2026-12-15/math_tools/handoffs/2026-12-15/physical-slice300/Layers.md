# 按段长分别限制实得信息

沿[研究稿首页](Slices.md)的同一条历史与峰列。记全原场为 \(\mathcal X\)，\(\mu=\mu_T,\ P=\mu(\cdot\mid E)\)，\(E\) 是细网空号。信息密度 \(i_P\) 使用 \(P\) 的真边缘。分数 \(I_j=i_\mu(A_j:B_j), I_j^D=i_\mu(A_j:B_j\mid D)\) 仍使用未筛选真边缘。令 \(b=L^2\)，\(\precsim\) 表示左减右的正部在 \(P\) 下均值为 \(o(b)\)，\(\simeq\) 表示两向都成立。所有条件化都在相容整步有限格。真信息密度的负部尾至多 \(e^{-t}\)，以下不对连续原边使用微分熵。

## 1　任意子字的单样本不等式

用 [IQ25、IQ27](../physical-regulator291/Budget.md) 和 [IQ43–49](../physical-regulator291/Fixed.md) 的记号。\(J_s\ne *\) 表示从 \(s\) 开始一条长度 \(R_s\ge l\) 的极大保留同色段，\(Y_s=\lambda R_s,\ b_s=\min(L,-\log p_{J_s})\)，星位取零。\(l\ge12\) 为固定四倍数，\(q\) 固定。令
\[
 V_L=\frac1b\sum_s b_s,\qquad Z_L(z)=\frac1b\sum_s b_s{\bf1}_{Y_s\ge z}.
\]
在 \(P\) 下，令 \(F=(F_s)\) 是任意二值掩码，\(W_s=J_s\) 于 \(F_s=1\)，其余报星。掩码可依赖首样本、摘要和重抽的随机性。对任何摘要 \(D\) 取
\[
 a_s(D)=[b_s+\log P(J_s\mid D)]_+\quad(J_s\ne *),\qquad a_s(D)=0\quad(J_s=*).
\]
有
\[
 -\log P(W)\simeq \sum_s F_s b_s,\qquad
 \boxed{\quad \sum_s F_s a_s(D)\precsim i_P(W:D).\quad}            \tag{SI1}
\]
余量对掩码和摘要一致，包括二者使用同一场的情形。

取单号比较分布 \(q_i=e^{-\ell_i}/6\)，星位给余量，按 [SR27](../physical-relay290/Clock.md) 它是概率且星位至少 \(1/2\)。上截自信息时用 \(q^{\otimes n}\)，多付 \(n\log6+1=o(b)\)。对补掩码字 \(W'\) 同样成立。因 \((W,W')\) 决定 \(J\)，有
\[
 -\log P(J)\le-\log P(W,W')\le-\log P(W)-\log P(W')+i_P(W:W')_-.
\]
用 IQ48 即得首式的反向。每个时位的 \([-\log P(J_s\mid D)-\ell_{J_s}]_+\) 在非星处均值至多 \(\log6+1\)，由 \(q_i/P(J_s=i\mid D)\) 条件均值至多一。因此左边正部内的截零可先撤去。给 \(D\)，对非星位的条件边缘作乘积，所有可能的 \(W\) 上的乘积之和至多 \(2^n\)，每个非星位置集至多一。故
\[
 \sum_{s:W_s\ne *}\log P(J_s\mid D)
 \precsim \log P(W\mid D)+n\log 2 .
\]
代入即得 SI1。这一步不能只用整字 \(I_P(J:D)\) 的均值代替每个子字的实得费。

## 2　可读区域、总码本、补报码本

用 \(W(z)\) 表 \(F_s={\bf1}_{Y_s\ge z}\) 的子字。设若干预定原记录 \(O_v\) 对上述任意掩码字 \(W\) 满足
\[
 \left\langle i_P(W:O_v)\right\rangle_v
       \precsim \rho\,[-\log P(W)] + b\,Q_0,\qquad 0\le\rho\le1,\quad Q_0\ge0.     \tag{SI2}
\]
尖括号为同一份场上按指定几何平均。\(Q_0\) 可随场和重抽变化，须共用于各 \(z\)。下页给出实际空间带和挖去一只格室时的 \(\rho,Q_0\)。

每个 \(v\) 允许在 \(O_v\) 外另给离散报告 \(M_v\)。它可读全场，给 \(O_v\) 后至多 \(\exp(q_0 b+o(b))\) 个可能值。摘要 \(D_v\) 由 \((O_v,M_v)\) 经任意核生成，核的其余随机性给定这两者后与场独立。最终码本另限 \(\log|\mathcal D_v|\le C b+o(b)\)。忽略某个上限时把相应参数置为 \(+\infty\)。令 \(Q=q_0+Q_0,\ t_z=V_Le^{-z},\ \bar a_s=\langle a_s(D_v)\rangle_v\)。有
\[
 \boxed{\qquad \sum_s(\bar a_s-\rho b_s)_+\precsim b Q,\qquad
                 \sum_s\bar a_s\precsim b C .\qquad}           \tag{SI2a}
\]
两式同时约束同一份样本的全部起段。证明时就取
\(F_s={\bf1}_{\bar a_s>\rho b_s}\)。把 \(O_v,M_v\) 加到 SI1 右边后，上端只付条件信息密度的负部。\(M_v\) 的增量至多 \(-\log P(M_v\mid O_v)\)，超过码本对数的正部均值至多一。因掩码可能看到 \(D_v\) 的私币，最后一项不能直接抹去。按链式
\[
 i_P(W:D_v\mid O_v,M_v)
 \precsim i_P(\mathcal X,W:D_v\mid O_v,M_v)
 =i_P(W:D_v\mid O_v,M_v,\mathcal X)
 \le-\log P(W\mid O_v,M_v,\mathcal X).
\]
给全场后 \(W\) 至多 \(2^n\) 种，末项均值至多 \(n\log2=o(b)\)。现在对 SI1 平均并用 SI2 和 SI1 首式，得第一项。第二项直接取全一掩码，右边至多 \(-\log P(D_v)\)。若有与场独立的公开币，可在条件中先加该币，对 SI2 的额外费用按上面给全场后至多 \(2^n\) 种的同一证明处理。

对 \(Y_s\ge z\) 的集合使用 SI2a，有
\[
 E_P\int_0^\infty
 \left[\left\langle b^{-1}\sum_{Y_s\ge z}a_s(D_v)\right\rangle_v
      -\min\{C,t_z,\rho t_z+Q\}\right]_+ dz=o(1).                 \tag{SI3}
\]
确实 \(a_s\le b_s\)，故先用 \(Z_L(z)\) 代替 \(t_z\) 时三种上端同时成立，误差正部可用与 \(z\) 无关的一项控制。按 IQ45、IQ47，在紧区间 \(Z_L(z)\) 可在一范中换为 \(t_z\)，尾部用 \(Z_L(z)\) 的一阶尾上端，得 SI3。

定义
\[
 \begin{split}
 B_\varphi(x,c)&=\int_0^\infty \min\{c,xe^{-z}\}\,d\varphi(z),\\
 F_\varphi&=\int_0^\infty e^{-z}d\varphi(z),\\
 K_\varphi(x;\rho,C,Q)&=\int_0^\infty
           \min\{C,xe^{-z},\rho xe^{-z}+Q\}\,d\varphi(z).
 \end{split}
\]
\(\varphi(y)\) 取 \(y,(y-h)_+,2(y-h)_+-(y-2h)_+\)，依次对应 \(3/32\)、\(car\to h>0\) 单向、双向。\(F_\varphi\) 依次为 \(1,e^{-h},2e^{-h}-e^{-2h}\)。[IQ27、IQ43 的逐样本证明](../physical-regulator291/Fixed.md) 逐样本只需上控 \(\sum_s\varphi(Y_s)a_s/b\)。因 \(0\le\varphi'\le2\)，SI3 给出
\[
 \boxed{\quad
 E_P\left[\left\langle\frac1{nL}\sum_j (I_j-I_j^{D_v})_+
           \right\rangle_v-K_\varphi(V_L;\rho,C,Q)\right]_+=o(1).
 \quad}\tag{SI4}
\]
允许两项先各截入 \([0,L]\)。奇异条件联合处按 IQ12 的约定。原分数的时均除 \(L\) 在 \(P\) 下一范距 \(F_\varphi V_L\) 为 \(o(1)\)，由 IQ12 的有效段判号、IQ27 的计数及 IQ47。未截断也成立。普通条件互信息因而满足
\[
 \frac1{nL}\sum_j\langle I_P(A_j:B_j\mid D_v)\rangle_v
 \ \ge\ F_\varphi E_PV_L-E_P K_\varphi(V_L;\rho,C,Q)-o(1).       \tag{SI5}
\]
按 [IQ34](../physical-regulator291/Ordinary.md) 的筛选后验比较，每点改分母只付 \(O(1)\)。换成 \(I_\mu\) 则将右侧乘 \(\mu(E)\)，由分支旗熵和非空支的非负性。这里只给必要界。

当 \(E_P V_L\to v\)，对 \(K\) 凹性使用 Jensen 可将其期望上界改成 \(K_\varphi(v;\rho,C,E_PQ)+o(1)\)。若仅限制 \(\langle I_P(J:D_v)\rangle_v/b\le C+o(1)\)，仍有这个均值版。因 \(W(z)\) 由 \(J\) 和 \(n\) 个比特确定，每个 \(z\) 上先对 SI1 取期望，付 \(n\log2\)。其余两种上端亦分别取期望，最后按 \(z\) 积分。此时不能把 \(C\) 硬塞回 SI4。

## 3　显式形式与严格收紧

对 \(0<\rho<1\)，
\[
 K_\varphi(x;\rho,C,Q)=
 \begin{cases}
 B_\varphi(x,C),&Q\ge(1-\rho)C,\\
 B_\varphi(\rho x,C-Q)+B_\varphi((1-\rho)x,Q),&Q<(1-\rho)C .
 \end{cases}                                                     \tag{SI6}
\]
第二支将 \(t=xe^{-z}\) 按 \(Q/(1-\rho)\le (C-Q)/\rho\) 切成三段即可逐点核对。端点参数直接用积分式。特别
\[
 K_\varphi(x;\rho,C,0)=B_\varphi(\rho x,C),\qquad
 K_\varphi(x;\rho,\infty,Q)=\rho x F_\varphi+B_\varphi((1-\rho)x,Q).
\]
固定时距、\(0<C\le\rho x\) 时，第一式比无限制全场码本 \(B_\varphi(x,C)\) 恰少 \(C\log(1/\rho)\)。例如 \(x=1,\rho=1/2,C=1/4\) 时，整圈为 \(0.59657\ldots\)，仅用半宽带仍有总码本约束时至多 \(0.42328\ldots\)。单独使用半宽的上限和整圈码本的上限再取小，只会给 \(0.5\)。

硬码本约束下，欲在 SI5 中使归一互信息趋零，设 \(h=0\) 表固定间距，则必有
\[
 E_P(e^{-h}V_L-C)_+ + E_P((1-\rho)e^{-h}V_L-Q)_+\longrightarrow0.    \tag{SI7}
\]
理由是 SI6 或积分式在两根阈值以下有严格正差。若某处超额至少 \(\delta>0\)，在 \(h\) 右侧一段固定正长区间内仍至少 \(\delta/2\)，因为 \(V_L\le 1+o_{L^1}(1)\) 可先截到一，三种 \(\varphi\) 在这段都有正斜率。用一致可积性即可。双向主项虽大，全部擦除的阈值与单向相同。
