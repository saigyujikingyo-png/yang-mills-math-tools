# 有限阶矩只需有限总颜色次数

本节给出另一条独立加强。对 [P2、P7](../physical-perimeter287/Fan.md) **去掉** [O1、O4](../physical-perimeter287/Ordinary.md) 的全部体积、周期比和耦合增长假设。只保留各矩形能按该证明放入原格的几何条件，例如 \(N_{\min}\ge4\max b_i\)。条件于管外的热核定理也可单用 [L1–2](Local.md)，不需本节。

## 1　带端点的矩

取四维普通原圆，\(N\ge2\) 为所选轴周期，\(P\) 为整层点规平均，\(T\) 为保留磁半权的未投影转移，\(Z=\operatorname{Tr}PT^N\)。余弧至少留一步，用开段轴规读数。令 \(\Phi_l\) 是第 \(l\) 步的确定实平均路径线性组合，\(f_l\) 为其 Gaussian 无偏延拓。路径每根无向边至多读一次。对各时刻的端点站址取并，记大小为 \(r\)，闭路只需标明基点。所有路长至多 \(A\beta\)，\(\beta\ge8\)。由 [GP1–3](../physical-fourpath286/Gaussian.md) 及 \(c_\beta^{-A\beta}\le C_A\)，可用
\[
 S_l=\sum_e\Big(\sum_{P'\ni e}|\theta_{l,P'}|\Big)^2,\qquad
 \operatorname{Lip}(f_l)^2\le C_A S_l,\qquad
                   S=\sum_l S_l .
\]
系数已含平均权重，模为四元数欧氏范。空步各量为零。记
\[
 G=\sum_{l=0}^{N-2}\big(\Phi_l(X_l)-\Phi_l(X_{l+1})\big).
\]
沿真实开段时间规对原层作比较。对任意整数 \(q\ge1\) 有
\[
                  \|G\|_{2q}\le C_A e^{C r/q}\sqrt{q S/\beta}.       \tag{CP1}
\]
不需要 \(r\) 在细化时有界。证明同时使用一次真实点规投影和另加的平滑算子，保留同一普通圆分母。

## 2　把真实差换成同均值的随机差

给定原场后各步独立抽标准实高斯 \(\xi_l\)，记
\[
 W_l(X,Y)=\tfrac12\big(\Phi_l(X)-\Phi_l(Y)
                 -f_l(Y+\xi_l/\sqrt\beta)+f_l(X+\xi_l/\sqrt\beta)\big).
\]
它的条件均值为原差，故 \(E|G|^{2q}\le E|\sum W_l|^{2q}\)。设
\(C_l(z)(X,Y)=T(X,Y)E_{\xi_l}\exp(zW_l(X,Y))\)，\(z\in\mathbb C\)。这是整核。用标准高斯特征
\(v_X(\zeta)=w(X)\exp(\sqrt\beta X\cdot\zeta-\beta |X|^2)\)，其中 \(w\) 是半磁权。以
\(d_X=\Phi_l(X)-f_l(\zeta/\sqrt\beta-X)\) 记实函数。令两算子按第一个变量 \(\zeta\) 输出，列为
\[
        A_z(\zeta,X)=v_X e^{\bar z d_X/2},\qquad
        B_z(\zeta,X)=v_X e^{-z d_X/2}.
\]
按 \(v_Xv_Y\) 改权，\(\zeta/\sqrt\beta=X+Y+\xi_l/\sqrt\beta\)，故 \(C_l(z)=A_z^*B_z\)。同侧绝对值可取 \(\Re z\)，此时指数中的 \(d_X+d_Y\) 给定两端后均值恰为零，Gaussian 指数界给
\[
            |A_z^*A_z|,\ |B_z^*B_z|
                 \ \le_{\rm pt}\ e^{C_A |z|^2 S_l/\beta}\, T .       \tag{CP2}
\]
竖线为核逐点绝对值。所有高斯算子在每一有限格、有限参数下 Hilbert–Schmidt，整性可先在紧圆盘上用有界路径延拓支配。

## 3　次数截断

记 \(\mathscr R\) 为这些端点站址的集合。点规的表示以 \(\boldsymbol j=(j_x)\) 标记，每点 \(SU(2)\) 取 \(\operatorname{Sym}^{j_x}\mathbb C^2\)。令 \(B\) 为 \(\mathscr R\) 外次数为零、内总次数 \(\sum_x j_x\le4q\) 的正交投影。***这一步没有要求 \(B\) 的积分核非负。*** 由点规等变，路径及其延拓均在两端各带一个基本表示，闭路在同一点计两次。底高斯旋转不变，旋转 \(X,Y\) 时在 \(W_l\) 中可同时旋转 \(\xi_l\)。于是 \(C_l\) 的 \(z^j\) 项在两端共同点规作用下张成的表示只含总次数至多 \(2j\) 的类型，\(\mathscr R\) 外全不变。详细说，先固定这一项的 \(j\) 个路因子，每因子按 \(h_x(\cdot)h_y^{-1}\) 变换。积再积分噪声仍是各 \(h\) 的至多 \(2j\) 次矩阵元多项式。逆基本表示与基本表示同型，\(u\) 份基本表示张量积不含次数大于 \(u\) 的类型。作用于总次数 \(d\) 的函数时输出在次数 \(\le d+2j\) 内，这是对共同作用下的算子和输入向量作等变双线性配对。

因此下列两个整函数在零处的 \(2q\) 阶及以下系数相同，
\[
 H(z)=E e^{z\sum W_l}
    =Z^{-1}\operatorname{Tr}\left(P\prod_{l=0}^{N-1}C_l(z)\right),
 \qquad
 \widetilde H(z)=Z^{-1}\operatorname{Tr}
       \left(P\prod_{l=0}^{N-1} B C_l(z) B\right).                 \tag{CP3}
\]
最后一步 \(C_{N-1}=T\)。从迹内的 \(P\) 出发，任一相应项的所有中间函数都在 \(B\) 的像中。可以在不变子空间的任一正交基上逐项核实，再用迹范数收敛。这里没有把整个指数乘子当作有限次数多项式。

## 4　非负平滑和真实热迹

令 \(D\) 在 \(\mathscr R\) 外作 Haar 平均，在内部每点按球面 Poisson 密度
\[
 p_a(h)=\frac{1-a^2}{(1-2a\Re h+a^2)^2}
       =\sum_{j\ge0}(j+1)a^j\chi_j(h),\qquad a=e^{-1/N}
\]
独立平均。等式由 \(\sum_{j\ge0}a^j\chi_j=(1-2a\Re h+a^2)^{-1}\) 对 \(a\) 作 \(1+a\partial_a\) 得到。故 \(D\) 自伴、保正，与 \(T\) 对易。内点每个次数的乘子为 \(a^j\)，于是存在自伴 \(L\) 与 \(D\) 对易且
\[
 B=DL,\qquad \|L\|\le e^{4q/N},\qquad
                \operatorname{Tr}(T^N D^{2N})\le C^r Z.            \tag{CP4}
\]
末式沿点规作闭迹平均，内点的密度为 \(p_{e^{-2}}\le C\)，外点全 Haar，每个扭转迹均为普通非负核的正权积分。等号左边始终只放一圈 \(N\) 步。

写 \(\|\cdot\|_p\) 为 Schatten 范数。由 CP2，沿 \(N\) 步乘积取绝对值，保留所有 \(D\) 的非负平均，得到
\[
 \|A_z B\|_{2N}^{2N}
 \le e^{8q}\operatorname{Tr}[(D A_z^*A_z D)^N]
 \le e^{8q+C_A N |z|^2 S_l/\beta}\operatorname{Tr}(T^N D^{2N}).
\]
右侧算子 \(B_z B\) 同理。先对 \(BC_l(z)B\) 两半用 Hölder，再对 CP3 的整圈用 Hölder，\(P\) 取算子范数一，得
\[
             |\widetilde H(z)|
       \le C^r e^{8q+C_A|z|^2 S/\beta}.                           \tag{CP5}
\]
由 CP3 在 \(2q\) 次的相等，取 \(|z|=\sqrt{q\beta/S}\) 作 Cauchy，配 \((2q)!\le(2q)^{2q}\) 得 CP1。零 \(S\) 另取半径趋无穷即可。

## 5　多检验的使用

固定 \(d\) 只 [P6](../physical-perimeter287/Fan.md) 检验，先限同一轴开弧，扫过的全盒两两不交。令 \(G_i\) 为各自四元数差，按 P6 的 \(\sigma_i\) 归一。对 \(\sum_i\langle u_i,G_i\rangle/\sigma_i\)，有 \(r\le2d,\ S\le\sum |u_i|^2\)，因每步每边最多用于一只检验。沿 \(\mathbb R^{4d}\) 的半径一球面取半网，至多 \(5^{4d}\) 点。对 \(q=\lceil d+v\rceil\) 逐点用 CP1 的 Markov，阈值放大固定倍数后合并得
\[
 \Pr\{\beta\sum_i |G_i|^2/\sigma_i^2>C_A(d+v)\}\le e^{-v}
                  \qquad(v\ge0).                                  \tag{CP6}
\]
积分即 P7。不同轴先分四组，段长不超过周期四分之一时按起点再分常数组，段的两端均能在开弧内，组间 Hölder。再按 P8 作凸平均即 P2，随后 P3–5 仍成立。长边 \(b>\beta/40\) 时单项直接支付 \(160\)；小 \(\beta\) 无需用无偏延拓。这里只去掉与 \(\beta\) 比较的周期条件，所有几何嵌入及重复边限制仍在。代入 [LD1](../physical-perimeter287/Law.md) 和 [B1](../physical-perimeter287/Batch.md) 时用相应原命题的其余前提，不把任意共面的边视作独立。
