# 双端量子记忆、逐次通信与真记录重叠

输入为 [SG12](Generate.md) 的未筛选真记录律 \(\mathcal P\)。一对完整盒和逐桥的每对记录都计分，中间一次公开资料不计分。每个计分步以此前的全部公开记录 \(h\) 为条件，真联合 \(p_h\) 与两真边缘给出 \(D_h=\log[p_h/(p_{h,A}p_{h,B})]\)，令 \(D_*=\sum D_h\)。此页的有限格比较也适用于一般的同类顺序记录。

## 1　模型与结论

双端初始纯态 \(\psi=\sum_j\sqrt{\lambda_j}\,u_j\otimes v_j\) 采用 Schmidt 分解。记
\[
 \|\psi\|_\pi=\sum_j\sqrt{\lambda_j},\qquad
 B_\psi=\|\psi\|_\pi^2\le\operatorname{rank}_{\rm Sch}(\psi).
\]
允许双方保存本地量子记忆至结束，本地纯辅助态、私币、本地等距变换及对既有公开记录的共同访问免费。采用有限维、有限步，可用标准 Borel 记录和连续测量。依历史的算子取可测版本。

* 每一对记录最后由两端各作一次局部仪器，同时给出 \(a,b\)，再共同公开。私有测量环境可留在本端。未登记的本地记录不自动公开。
* 单次不计分的公开资料可用乘积仪器 \(M_z=A_z\otimes B_z\) 产生，满足 \(\int M_z^*M_z\,dz=1\)。这包括一端产生资料并公开，或只依公开历史任意抽取资料。若双方共持同一经典编号，一端也可依该号和全部公开历史任意抽取。此处只有公开的 \(z\) 能作为共同输出，无额外免费共享的隐藏子编号。
* 在每次登记前允许任意方向的预定若干次通信。每传送一次维数为 \(m\) 的寄存器计 \(\log m\)，经典消息也能按此计。槽数、方向及维数可由此前公开记录决定。私有变量控制的可变长或可变方向协议可先补成这样的槽位。两次登记之间的内部测量可在本地记下结果、延后读出。双方不得在计分对登记前免费看到对方的当前分量。

令 \(\Lambda\) 为整条记录实际所用的上述费用之和，\(\mathcal Q\) 为输出律。存在与 SG12 无编号模型相符的顺序律 \(\mathcal R\)，各计分对给公开历史后独立，使
\[
 e^{-\Lambda}\,d\mathcal Q\le B_\psi\,d\mathcal R .
 \tag{Q1}
\]
由此有
\[
 \begin{split}
 \int e^{(D_*-\Lambda)/2}\sqrt{d\mathcal P\,d\mathcal Q}
     &\le\sqrt{B_\psi},\\
 M\{D_*-\Lambda\ge t\}
     &\le e^{-t/2}\sqrt{B_\psi},\qquad 0\le M\le\mathcal P,\mathcal Q .
 \end{split}\tag{Q2}
\]
特别地，若 \(\Lambda\le C\)，SG15 的 \(\log\mathcal B\) 可换为 \(C+\log B_\psi\)。对有符号叠加的**概率律** \(\mathcal Q=\sum_z a_z\mathcal Q_z\)，若各协议费有同一逐记录上界 \(\Lambda\)，Q2 中用 \(\sum_z\sqrt{|a_z|}\|\psi_z\|_\pi\) 替换 \(\sqrt{B_\psi}\)。不同支的固定通信上界 \(C_z\) 可改计在各求和项的因子 \(e^{C_z/2}\) 中，左侧去掉 \(\Lambda\)。

对单个正协议，若 \(M\) 的质量为 \(0<\alpha\le1\)，还有平均费用界
\[
 \boxed{\quad
 \int D_*\,dM\le H(\lambda)+E_{\mathcal Q}\Lambda
       +h_2(\alpha)+\alpha\log(1/\alpha) .
 \quad}\tag{Q3}
\]
这里 \(H(\lambda)=-\sum\lambda_j\log\lambda_j\)，\(h_2\) 是自然对数的二元熵。Q3 允许同一经典种子跨桥复用且只按其熵计费。给定混态时可取任何分配给双方的纯化，再令协议忽略辅助系统。所有界都对这种纯化成立。未假设任意预共享纠缠免费。

## 2　从纯态逐步构造无编号律

把未归一纯态向量 \(\xi\) 写成系数矩阵，则 \(\|\xi\|_\pi\) 是核范数，即奇异值之和。它等于所有分解 \(\xi=\sum x_j\otimes y_j\) 的 \(\sum\|x_j\|\|y_j\|\) 下确界。上界取 Schmidt 分解，下界用把两组 Schmidt 基相配的范数一双线性型。特别有 \(\|\xi\|_2\le\|\xi\|_\pi\)。每个公开前史按其密度保留未归一纯态，私有的多个 Kraus 分量可正交存入本端环境。终端密度即该向量的二范数平方。

**传输。** 将 \(m\) 维因子从左移到右时，在该因子的正交基上写 \(u_j=\sum_{\ell=1}^m u_{j\ell}\otimes e_\ell\)。若 \(\xi=\sum s_j u_j\otimes v_j\)，则新切分下
\[
 \|\xi\|_{\pi,{\rm new}}\le\sum_j s_j\sum_\ell\|u_{j\ell}\|
 \le\sqrt m\sum_j s_j .
\]
反向相同。本地等距变换不改此范数。

**计分。** 对当前态作 Schmidt 分解，记 \(W=\sum s_j\)。两端仪器的密度算子满足 \(\int A_a^*A_a\,da=1\)、\(\int B_b^*B_b\,db=1\)。取概率密度
\[
 r_A(a)=W^{-1}\sum_j s_j\|A_a u_j\|^2,\qquad
 r_B(b)=W^{-1}\sum_j s_j\|B_b v_j\|^2 .
\]
零态上可任取。则
\[
 \|(A_a\otimes B_b)\xi\|_\pi
 \le\sum_j s_j\|A_a u_j\|\|B_b v_j\|
 \le W\sqrt{r_A(a)r_B(b)} .
\]
这两份密度只依赖已公开前史。矩阵平方根给出同样的权，无须选择可测的简并本征基。

**不计分。** 由 Minkowski 和仪器完备性，
\[
 \left(\int\|M_z\xi\|_\pi^2dz\right)^{1/2}
 \le\sum_j s_j\left(\int\|A_zu_j\|^2\|B_zv_j\|^2dz\right)^{1/2}=W .
\]
令 \(r_Z\) 正比于 \(\|M_z\xi\|_\pi^2\)。每次所得平方范数至多为先前平方范数乘本步 \(r\)，再乘通信维数之积。沿历史相乘即 Q1。连续仪器可逐步取支配测度，例如有限维仪器效应的迹测度，最后的不等式为测度不等式。共同部分以外的奇异输出不会增加亲和度。按 SG12 对 \(\mathcal R\) 从后往前作 Cauchy，得到 Q2。有符号版用平方根次可加。

## 3　平均成本，无需独立的量子信息不等式

对任一顺序律 \(Q\)，记 \(\mathcal I(Q)\) 为所有计分步的 \(I_Q(A:B\mid h)\) 之和。先证
\[
 \mathcal I(\mathcal Q)\le H(\lambda)+E_{\mathcal Q}\Lambda .
 \tag{Q4}
\]
用协议的 \(N\) 个独立副本顺序运行，比较目标取 \(\mathcal Q^{\otimes N}\)。Q2 对此目标仍成立。事实上每个计分步的条件律都受上节某个乘积密度的有限倍支配，所以对自己的两边缘之积绝对连续。每个信息密度负部均值至多一。

在 \(\psi^{\otimes N}\) 的 Schmidt 展开中只保留 \(-\log(\lambda_{j_1}\cdots\lambda_{j_N})\le N(H(\lambda)+\epsilon)\) 的项并归一。由大数律，丢失的平方范数趋零，保留秩至多 \(e^{N(H+\epsilon)}\)。替换初态后输出到目标的 TV 趋零。确实所有分支的线性映射保持积分平方范数，对两份末态范数平方之差作 Cauchy，所得一范距离至多初态二范距离的两倍。

若 Q4 失败且右侧有限，取充分小的 \(\epsilon>0\)。在目标下，\(N\) 份对应的 \(D_*-\Lambda\) 总和以趋一概率大于 \(N(H+2\epsilon)\)，由大数律，正部无穷时先上截断。用 Q2 比较截秩协议，该事件上的重叠至多 \(e^{-N\epsilon/2}\)，矛盾。这些副本仅用于证明固定有限格的成本界。

最后令 \(R=M/\alpha\)。固定前史后写 \(r,p\) 为 \(R,\mathcal P\) 的该步条件密度。计分步有
\[
 E_r D_h=I_r(A:B)+D(r_A\Vert p_A)+D(r_B\Vert p_B)-D(r\Vert p)
       \le I_r(A:B)+D(r\Vert p) .
\]
条件 KL 求和至多 \(D(R\Vert\mathcal P)\le\log(1/\alpha)\)。在 \(\mathcal Q\) 下另置一位 \(E\)，给记录后以 \(dM/d\mathcal Q\) 的概率报一。则给 \(E=1\) 的记录律为 \(R\)。每个计分步由展开有
\[
 I(A:B\mid h,E)-I(A:B\mid h)
   =I(E:AB\mid h)-I(E:A\mid h)-I(E:B\mid h).
\]
第一项沿前史求和至多 \(H(E)=h_2(\alpha)\)，因不计分步的增量非负。故 \(\alpha\mathcal I(R)\le\mathcal I(\mathcal Q)+h_2(\alpha)\)，与 Q4 合并得 Q3。

## 4　对真桥的含义和两个边界例

若真下端为 \(D_*\ge A-o_{\Pr}(A)\)，\(A\to\infty\)，且 \(M\) 覆盖该支的固定正质量，则 Q2 强制任何固定通信上界 \(C\) 满足 \(C+\log B_\psi\ge(1-o(1))A\)。Q3 在同一重叠的高分部分给 \(H(\lambda)+E_{\mathcal Q}\Lambda\ge(\alpha-o(1))A\)。可先把 \(M\) 限制在 \(D_*\ge(1-\epsilon)A\) 上再送 \(\epsilon\downarrow0\)。单位短圆用 SG14–15 的 \(A=L\) 或盒弱时 \(A=kL\)。[同史长圆](Long.md) 盒弱时可取 \(A=KL\)。

1. 令 \(N=r m^2\)，真律在 \(N\) 个对角点均匀。共享 \(r\) 个等权编号，每个编号分配互不相交的 \(m\) 个字母，双方在各自收到的同号组里独立均匀抽取。高分为 \(D_*=\log N\)，重叠恰 \(1/m=\sqrt{r/N}\)。所以 Q2 的指数与秩因子同时可达。
2. 仍用 \(N\) 个对角点，经概率 \(\alpha\) 共享均匀编号，其余输出一个额外固定字母。重叠为 \(\alpha\)，初态可取两份同号的相干叠加，\(H(\lambda)=h_2(\alpha)+\alpha\log N\)。故平均预算与固定最坏预算的系数不同。若未登记的共同私币免费，一次共同抽样就能生成任意有限联合表，以上限制随之失效。

两个边界例只检验信息论步骤。量子记忆是生成协议的资源，未把它与物理转移的低能维数直接相等。
