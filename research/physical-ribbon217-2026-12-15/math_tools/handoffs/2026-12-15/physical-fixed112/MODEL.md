# 静态单片条件失效而局部检验通过的圆

这是[单片固定硬窗](README.md)的正向对照。改动 [CUT §3](../physical-cut111/CUT.md) 的速率，并实际指定同一个圆上的局部条件更新。每张片是一对变量 \((q,\sigma)\)，\(q\in\{A_i,B_i:1\le i\le N\},\ \sigma=\pm1\)。半移由翻转 \(\sigma\) 模拟，所有片函数均可读。它有时间最近邻作用、严格正转移、唯一单位首根和一张空间表上的 B8 数量级。未赋予 Wilson 的群、空间局域性或换轴关系。

## 1　两个静态条件对所有候选读数同时失效

取 \(N\ge2,\ \tau=(1+\log N)^3\)。计数底测度下的对称连续时间链，其正生成元记作 \(L\)。

* 在 \(A\) 内以速率 \(\tau\) 均匀重抽下标，独立以速率一均匀重抽符号。
* 在 \(B\) 内以速率 \(\tau\) 均匀重抽符号。
* \(A_i,B_i\) 之间以速率一切换，均匀重抽符号。

\(l=8m,\ h=1/l,\ T=e^{-hL}\)，普通圆的权重为各跳 \(T\) 核的循环积除以 \(K(l)=\operatorname{Tr}e^{-L}\)。先固定 \(N\) 再送 \(l\to\infty\)。链不可约，所有正时间核逐点严格正。记 \(P\) 为下标总平均，\(U_h=P+e^{-\tau h}(I-P)\)。在符号偶、奇的正交归一基上，转移分别为
\[
 M(h)=\exp\!\left[-h\begin{pmatrix}I+\tau(I-P)&-I\\-I&I\end{pmatrix}\right],
 \qquad
 N_o(h)=\begin{pmatrix}e^{-2h}U_h&0\\0&e^{-(1+\tau)h}I\end{pmatrix}.
\]
偶侧中，下标常向量的能量为 \(0,2\)，去常数方向的能量为
\[
 \lambda=1-\theta,\qquad 1+\tau+\theta,\qquad
 \theta=\frac{2}{\sqrt{\tau^2+4}+\tau},
\]
各有 \(N-1\) 份，对小根的两类向量比例为 \((\theta,1)\)。奇侧唯一低根 \(\psi=\sigma1_A/\sqrt{2N}\) 能量二。对每个固定 \(s>0\) 有
\[
 K(sl)=N e^{-s\lambda}+O_s(1),\quad
 K_-(sl)=e^{-2s}+(N-1)e^{-(2+\tau)s}+N e^{-(1+\tau)s},\quad
 X=\frac{K(l)^2}{K(2l)}=N+O(1),\qquad
 Q=X\left[\frac{K(l)K(3l)}{K(2l)^2}-1\right]=O(1).
\]
幂在非整数时由半群定义。还满足 \(K_-(sl)\le C\exp(C/\sqrt{s})\) 于 \(0<s\le1\)，用 \(\sup_{u\ge0}(u-su^3)=2/(3\sqrt{3s})\)。取 \(N=j+2\) 时普通热秩只有线性增长。

令 \(D(x)=e^{-L}(x,x)\)，\(P_\lambda\) 为偶小根的秩 \(N-1\) 投影，\(P_f\) 为去掉 \(\psi\) 后的奇投影。若 \(|f|\le1\) 为任意实奇函数，且 \(K(l)E F_0 F_{l/2}\ge c>0\)，则
\[
 K(l)E F_0 F_{l/2}\le2e^{-1}\|f\psi\|^2+4N e^{-(1+\tau)/2},
 \qquad \frac1N\sum_i f(A_i,+)^2\ge c'>0
\]
于充分大 \(N\) 成立。由
\[
 D(A_i,\pm)\ge e^{-\lambda}P_\lambda(A_i^\pm,A_i^\pm)
   = e^{-\lambda}\frac{(1-1/N)\theta^2}{2(1+\theta^2)}
\]
得 \(\sum_x D(x)f(x)^2\ge c''N/\tau^2\)，且 \(\sum_x\psi(x)^4/D(x)=O(\tau^2/N)\)。故选片集来压二矩，同时保留一份固定奇根质量的方式失效。

时间零频的静态费用也发散。令 \(\bar F=l^{-1}\sum_s F_s\)，在 \(K(l)\|\bar F\|^2\) 的谱展开中，只取 \(0\le s/l\le1/\tau\) 时短臂的快奇根与长臂的偶小根。每一项的指数权重至少为 \(e^{-1-(2+\tau)/\tau}\)，计入的时长比例至少 \(1/\tau\)。因此
\[
 K(l)\|\bar F\|^2
 \ge\frac{c_1}{\tau}\|P_f M_f P_\lambda\|_{\rm HS}^2
 =\frac{c_1}{\tau}
   [\operatorname{Tr}(P_\lambda M_f^2 P_\lambda)-\|P_\lambda M_f\psi\|^2]
 \ge c_2 N/\tau^3\longrightarrow\infty .
\]
这里 \(M_f\) 是乘法，最后一项 \(\|P_\lambda M_f\psi\|^2\le1\)。这是对所有保留上述对径相关的有界奇读数的同时下界，允许 \(f\) 随 \(l,N\) 变化。

## 2　同一圈上的更新和一条长 \(A\) 段的概率

现在取单片 \(f=\operatorname{sign}\psi=\sigma1_A\)，原表在每个时刻只重抽一位 \(\sigma_i\)，保持全部 \(q\) 和其余符号，速率一，生成元记作 \(H\)。块的起点宽度一，邻接只跨一跳。第 4 节会补上正速率的 \(q\) 更新。下标 \(i\) 在本节以下表示时间点，\(q_i\) 含类与下标。给定全部 \(q\) 后，令
\[
 r_i=\frac{N_o(h)(q_i,q_{i+1})}{M(h)(q_i,q_{i+1})}\in[0,1),\qquad
 T((q_i,\sigma_i),(q_{i+1},\sigma_{i+1}))
     =\frac{M(h)(q_i,q_{i+1})}{2}(1+r_i\sigma_i\sigma_{i+1}).
\]
两类切换时 \(r_i=0\)。符号求和后 \(q\) 的环权为 \((1+\prod_i r_i)\prod_i M(h)(q_i,q_{i+1})/K(l)\)。

令 \(E_R\) 表示从时刻零出发，顺向或逆向至少一边连续 \(R\) 跳的 \(R+1\) 个片全在 \(A\)。用 \(P_A\) 表示类别 \(A\) 上的坐标投影。由 \(M\) 是半正定收缩、\(1+\prod_i r_i\le2\)，
\[
 \Pr(E_R)\le\frac{4}{K(l)}
      \operatorname{Tr}[(P_A M(h)P_A)^R M(h)^{l-R}]
 \le \frac{4}{K(l)}\operatorname{Tr}[(P_A M(h)P_A)^R].
\]
若 \(R=\lfloor \delta_N l\rfloor\)，固定 \(N,\ 0<\delta_N<1/16\)，最后的迹趋于
\[
 e^{-\delta_N}\big[1+(N-1)e^{-\tau\delta_N}\big].\tag{M1}
\]
的确限制在 \(A\) 的矩阵为 \(I-h(I+\tau(I-P))+O_N(h^2)\)。稍后使 \(\delta_N\asymp_t1/\log N\)，则右侧有与 \(N\) 无关的上端。于是 \(\limsup_{l\to\infty}\Pr(E_R)\le C_t/X\)。

对任一 \(A\) 到 \(A\) 的跳，固定 \(N\) 时
\[
 r_i=e^{-h}(1+O_N(h^2)),\qquad
                 1/(2l)\le1-r_i\le2/l\tag{M2}
\]
于充分大 \(l\) 成立。这里需要检查不同下标的分母。由矩阵展开
\(M(h)_{AA}=e^{-h}U_h+\tfrac12h^2 I+O_N(h^3)\)。
不同下标时 \(U_h(i,j)=\tau h/N+O_N(h^2)\)，二阶对角修正为零，故相对余项仍是二阶。未在 \(N,l\) 联合增长的区域假定这一展开一致。

## 3　短段的吸收时间与冻结弧的热流

给定 \(q\)，各点的条件均值在符号上为线性函数。对每条边设
\[
 c_i=\frac{2r_i}{1-r_i^2},\qquad d_i=\frac{1+r_i^2}{1-r_i^2},
 \qquad b_i=d_{i-1}+d_i.
\]
则
\[
 E[\sigma_i\mid q,\sigma_{k\ne i}]
  =\frac{c_{i-1}\sigma_{i-1}+c_i\sigma_{i+1}}{b_i}.
\]
两系数非负、和至多一。因而在只重抽墙内符号时，\(V_{0,a}(u)=e^{-uA_{0,a}}F_0\) 为 \(1_{\{q_0\in A\}}\) 乘各 \(\sigma_i\) 的非负线性组合，系数和至多一。系数为从零出发在时间 \(m^2 u\) 的一维连续时间随机游走次概率。每点按速率一响铃，以上述两系数向左右移动，余下概率终止，遇两墙则停在该处。这个表示由有限矩阵的指数展开直接得到。跨越 \(A,B\) 的边不能通过。

在 \(E_R^c\) 上，若 \(q_0\in A,\ R<a\)，该游走在 \(n\le2R-1\) 个点的 \(A\) 段内，两侧出边 \(r=0\)。由 (M2)，段内 \(c_i\ge l/4,\ d_i\le2l\)，两端外边 \(c=0,\ d=1\)。把段编号为 \(1,\ldots,n\)，记 \(z_i\) 为未加速的平均终止时间。内点可沿正概率路径到端点终止，因此期望有限。置 \(\gamma_i=b_i-c_{i-1}-c_i\ge0\)，端点处至少为一。相邻电流满足
\[
 \gamma_i z_i+c_{i-1}(z_i-z_{i-1})+c_i(z_i-z_{i+1})=b_i .
\]
零电导项直接省略。总和给 \(\sum\gamma_i z_i=\sum b_i\le4ln\)，故 \(z_1\le4ln\)。前缀求和给 \(|c_i(z_i-z_{i+1})|\le4ln\)，所以 \(\max_i z_i\le4ln+16n^2\le20ln\)。时长 \(40ln\) 后的存活率至多 \(1/2\)，按 Markov 性迭代得到
\[
 |V_{0,a}(t)|\,1_{E_R^c}
    \le 2\exp[-(\log 2)m^2 t/(40ln)]
    \le 2\exp[-c_* t l/R],\qquad c_*=(\log 2)/5120
\]
在 \(q_0\in A\) 上成立，\(q_0\notin A\) 时左式为零。取固定 \(t>0\)，再取
\(\delta_N=\min(1/32,c_* t/(2\log N))\)。上式至多 \(2N^{-2}\)，(M1) 的括号有界，因为 \(\tau\delta_N/\log N\to\infty\)。故所有允许的 \(a\) 同时满足
\[
 \|V_{0,a}(t)\|^2\le\Pr(E_R)+4N^{-4},\qquad
 \limsup_{l\to\infty}\mathcal R_t(f)\le C_t/X .
\]
这里利用了冻结投影与其正交补的分解。任一固定 \(t>0\) 都可用，允许最后选 (F2) 要求的很小的正时间。

## 4　碰墙项和遍历的版本

对一面墙 \(i=\pm a\)，只有 \(q_0\in A\) 且从零到该墙全在 \(A\) 时，\(V_{0,a}(u)\) 中的 \(\sigma_i\) 系数才可能非零。此时系数至多一，事件包含于 \(E_R\)，靠内一条边的 \(r\) 满足 (M2)。环上给定 \(q\) 的相邻符号相关为 \((r_i+\prod_{k\ne i}r_k)/(1+\prod_k r_k)\ge r_i\)。用靠内近邻 \(\sigma_{i'}\) 预测 \(\sigma_i\)，得
\[
 E[\operatorname{Var}(\sigma_i\mid q,\sigma_{k\ne i})\mid q]
    \le E[(\sigma_i-\sigma_{i'})^2\mid q]\le4/l
\]
于该事件上。故 \(\|Q_{\sigma_i} V_{0,a}(u)\|^2\le4\Pr(E_R)/l\)。取区间 \([\lceil l/16\rceil,l/8]\) 内全部半宽等权，\(\omega\le32/l\)，有
\[
       \mathcal J_t(f)\le (32/l)(l^2/64)t(8/l)\Pr(E_R)
                       \le 4t\,\Pr(E_R).
\]
由平移可对任意时间权重使用同一证明。这就核对了 [F5](README.md) 的两项。于是单片和时间零频都在某一固定硬窗有 \(c/X\) 的平方投影。

若希望全链不可约，在每个时间点另添正速率 \(l^{-4}\) 的 \(q_i\) 条件重抽。所有坐标条件概率为正，故链不可约。原圆及每个冻结弧的加速生成元所加项的算子范数至多 \(m^2 l^{-3}=1/(64l)\)。由 Duhamel 与收缩性，同一弧的 \(V(u)\) 在 \(0\le u\le t\) 至多改变 \(t/(64l)\) 的二范数。于是 (F3) 的 \(\mathcal R_t\) 至多增加 \(o_l(1)\)。碰墙的旧块用 \((a+b)^2\le2a^2+2b^2\)，新块用速率 \(l^{-4}\)，总计 \(\mathcal J_t^{\rm new}\le2\mathcal J_t^{\rm old}+O_t(l^{-1})\)。先固定 \(N\) 取原极限，(F5) 仍成立。本例未处理所有变量均以速率一更新的情形。

## 5　连整圆预解式对所有合格单片也都过大

仍取任一 \(|f|\le1\) 的奇单片，满足第 1 节 \(K(l)E F_0F_{l/2}\ge c>0\)，写 \(a_i=f(A_i,+)\)。令 \(Y\) 为任一确定时间凸组合。以下在有无 \(l^{-4}\) 补项的两种表上都成立。与上节的 \(R\) 分开，此处取 \(k_0=\lfloor l/(8\tau)\rfloor\)。事件 \(\Omega\) 要求全圈的下标固定为同一个 \(i\)，仅有一段连续的 \(k\) 个时间点为 \(A_i\)，其余全为 \(B_i\)，其中 \(k_0\le k\le2k_0\)。令 \(p=\Pr(\Omega)\)，则
\[
 p\ge c_3/\tau
\]
于每个固定 \(N\) 的充分大 \(l\) 成立。确实对下标、段首和长度有 \(Nl(k_0+1)\) 种不交选择。偶链在各自类内不响铃给自返权至少 \(e^{-(1+\tau)h},e^{-h}\)，一次切换且无其余响铃给跨类权至少 \(h e^{-(1+\tau)h}\)。两条切换边使 \(\prod r_i=0\)，故每种选择的概率下端为 \(h^2e^{-1-\tau(k+1)h}/K(l)\)。乘上选择数即可。

记 \(D_A\) 为此段时间点。取
\[
 Z=1_\Omega\,\frac{a_i}{l}\sum_{s\in D_A}\sigma_s
\]
在事件外置零。此读数时间平移不变。给定 \(q\) 后，\(A,B\) 两段符号独立、均值为零。同一 \(A\) 段的两点相关至少 \((1-2/l)^{2k_0}\ge1/2\)，用 (M2) 及沿段的边相关之积。下标在给定 \(\Omega,k\) 后均匀。由第 1 节的 \(\sum_i a_i^2/N\ge c'\) 得
\[
 \langle Y,Z\rangle=\langle\bar F,Z\rangle=\|Z\|^2
                    \asymp p/\tau^2 .
\]
对段内每一点，可用段内相邻点预测其符号，平均条件方差至多 \(4/l\)，这里 \(k_0\ge2\)。段外符号不影响 \(Z\)。故 \(A=m^2H\) 满足
\[
 \langle Z,AZ\rangle\le \frac{m^2}{l^2}\,p(2k_0)\frac4l
                      +\frac{\|Z\|^2}{64l}\le C p/\tau .
\]
最后一项允许标签也重抽。由带 \(I+A\) 权的 Cauchy，
\[
 \boxed{\displaystyle
 \langle Y,(I+A)^{-1}Y\rangle
 \ge\frac{\|Z\|^4}{\|Z\|^2+\langle Z,AZ\rangle}
 \ge c_4 p/\tau^3\ge c_5/\tau^4 .}\tag{M3}
\]
所以乘 \(X\) 后趋于无穷。这个下端同时针对所有保留对径下界的有界奇读数和所有时间凸组合。即使可以直接测整圆预解式，也不能靠 [F7](README.md) 的上界在本例拿到 \(1/X\) 量级。第 3–4 节的固定正时间方法仍能给原符号的固定硬窗。
