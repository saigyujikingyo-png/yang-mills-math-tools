# 没有四次矩时的反对称试验

仍用 [SEAM (1)](SEAM.md) 的普通三片与 [QUANTUM §1](QUANTUM.md) 的真实半时间键。此页有两处不同。第一处允许电核只用**一份**特征。第二处区分逐 \(x\) 的几何均值和不读远片的真电缝边缘。后一种下可直接给所有有界局部反自伴算子的联合二次型上端。

## 1　给定远片，先修正一次读数

在一个固定格上令 \(q=\langle v_X,v_{X'}\rangle\)，每一空间边取实特征再取张量积，\(\|v_X\|=1\)。例如将 [QUANTUM (17)](QUANTUM.md) 的指数中 \(\beta/4\) 改成 \(\beta\)，去掉四重张量幂。相应的整片映射仍记 \(W\)。对互不共边的局部块取任意有界实反自伴算子 \(A_i\)，可随 \(l,x\) 变化。在该块上用
\[
      r_i(X,X')=\frac{\langle v_{X,i},A_i v_{X',i}\rangle}
                              {q_i(X_i,X'_i)}.
\]
不对 \(q_i\) 作小分母截断。给定 \(x\) 的正反条件概率记为 \(\mu,\mu^\top\)，取无截断的 \(\eta=\sqrt{\mu\mu^\top}\)，在共同参照密度中定义
\[
 d=\frac{2(\mu\mu^\top)^{1/4}}{\sqrt\mu+\sqrt{\mu^\top}},
 \quad z=W h,\quad h(y)=\sqrt{\frac{K_l(x,y)K_c(y,x)}{Z_R\pi(x)}},
 \quad C_i=\int r_i^2\,d\eta+\|A_i z\|^2 .
\]
这里 \(d\) 是对称函数，\(0\le d\le1\)，\(d\eta\) 指按测度 \(\eta\) 积分。算子 \(A_i\) 在其余因子上补恒等。则
\[
 \boxed{\quad
 \sum_i\frac{|E_\mu[d\,r_i]|^2}{C_i}
          \le H_l(x)^2,\qquad
 \sum_{l,i} E_\pi \frac{|E_\mu[d\,r_i]|^2}{C_i}
                   \le \tfrac12 J_R(t)+o_{R,J_*}(1).\quad}        \tag{29}
\]
零分母对应项取零。第一个式子逐有限格成立，第二个使用 [ARC (3)](../arc-pressure62/ARC.md) 的余量和固定盒限序。

证明用一个符号。由 \(\eta\) 的同向量积分，\(i\ne j\) 时恰有
\[
       \int r_i r_j\,d\eta=\langle z,A_iA_j z\rangle
                              =-\langle A_i z,A_j z\rangle.
\]
因此对所有实数列 \(b_i\)，
\[
         \int\left(\sum b_i r_i\right)^2d\eta
             =\sum b_i^2 C_i-\Big\|\sum b_i A_i z\Big\|^2 .        \tag{30}
\]
又令 \(s=(\sqrt\mu-\sqrt{\mu^\top})/(\mu\mu^\top)^{1/4}\)，反对称性给
\(E_\mu[d\,r_i]=\int s r_i\,d\eta\) 及
\(\int s^2d\eta=H_l(x)^2\)。对 (30) 用 Cauchy 并优化 \(b_i\)，得到 (29)。这个修正因子在两种条件概率很不对称的样本上可能很小。一般没有从 (29) 直接删去它的依据。

取 \(q=\kappa^2\)，令每块 \(v_{X,i}=s_{X,i}^{\otimes2}\)，其中单份的内积是 \(\kappa\)。若 \(A_i\) 只作用于第一份，则 \(r_i^2\) 的插入正好是 \(A_i\otimes A_i\)，从而 \(C_i\le2\|A_i\|^2\|z\|^2\le2\|A_i\|^2\)。同样结论适用于四份。四份的 [QUANTUM (20)](QUANTUM.md) 给出无需修正且能按 \(x\) 取迹范数的版本。

## 2　不给远片，真电缝的矩阵不等式

若所有 \(A_i\) 固定且不看 \(x\)，将 \(x\) 积掉。记
\[
        \Xi=W K_{R-a}^{1/2}/\sqrt{Z_R},\qquad \|\Xi\|_{\rm HS}=1 .
\]
这里的平方根用正谱。电缝真概率为
\(K_a(y,y')K_{R-a}(y',y)/Z_R\) 连同同一半键。对任意实 \(b_i\) 恰有
\[
 \boxed{\quad E\left(\sum b_i r_i\right)^2
    =\sum b_i^2\big(E r_i^2+\|A_i\Xi\|_{\rm HS}^2\big)
                    -\Big\|\sum b_i A_i\Xi\Big\|_{\rm HS}^2.\quad} \tag{31}
\]
证明将 (30) 中的向量外积换成正迹类算子 \(\Xi\Xi^*\)。不需要 \(K_{R-a}^{1/2}\) 有逐点正核。特别在两份特征时 \(E r_i^2\le\|A_i\|^2\)，从而每个空间块收缩只需二。这个结论允许不连通块和高度相关的磁场。若各系数 \(b_i\) 改读远片，外弧不再是 (31) 中的同一正算子。

还可在同一真实 \(R\) 圆上将 \(r=\sum b_i r_i\) 逐步平移。记 \(N=R/a\)，\(B=W^*(\sum b_i A_i)W\)，它是实反自伴核。\(1\le k<N\) 时，
\[
 E[r(0)r(ka)]=\operatorname{Tr}(B T^{k-1}B T^{N-k-1})/Z_R
    =-\big\|T^{(k-1)/2}B T^{(N-k-1)/2}\big\|_{\rm HS}^2/Z_R .
\]
零次幂用恒等。由整圈和的方差非负，对任意一段 \(I\) 的不同步及实数列 \(c_j\) 得
\[
 \begin{split}
   \sum_{k=1}^{N-1}|E[r(0)r(ka)]|&\le E r^2,\\
   E\left|\sum_{j\in I} c_j r(ja)\right|^2
         &\le 2\left(\sum_{j\in I}c_j^2\right) E r^2 .             \tag{32}
 \end{split}
\]
第二行直接用 \(2|c_i c_j|\le c_i^2+c_j^2\)。若所有 \(c_j\) 同号，系数二可换成一。由 (31)–(32)，所有块收缩及单位物理长度内的电缝和 \(\sqrt a\sum_{j,i}b_i r_i(ja)\) 有 \(2\sum b_i^2\) 的方差上界，无斜环条件。这个读数的支撑是物理厚带。这里的 \(r_i\) 是反对称插入，任意厚带没有这一符号。

## 3　两份特征，带远片符号仍可不修正

继续用两份特征，固定每个 \(l,i\) 的反自伴收缩 \(A_i\) 只作用于第一份。允许远片选符号。令
\[
                       s_{li}=E_\pi |E_{\omega_l}[r_i\mid x]|.
\]
则在固定盒及 \(J_R(t)\le J_*\) 下
\[
                  \sum_{l,i} s_{li}^2\le\tfrac54 J_R(t)+o_{R,J_*,M_0}(1).
                                                                        \tag{33}
\]
与 [QUANTUM (20)](QUANTUM.md) 相比，平方移到远片平均外，算子方向也不能逐 \(x\) 自由选择。好处是两份的 \(\kappa\) 比四份更小，可以读出较大的非对角系数。

确实，[QUANTUM (21)](QUANTUM.md) 的张量积只需两份。对 \(p(z)=1+2z+2z^2\)，有
\((\log p)''=4(1-p)/p^2\ge-1\)，故 \(\log p(z)\ge2z-z^2/2\)。取
\(\lambda_i=(2/5)s_{li}\operatorname{sgn} E_{\omega_l}[r_i\mid x]\)。
二次项由 (31) 后的 \(E r_i^2\le1\) 计算。一次项从好集补回真律时，由 [SEAM (3)](SEAM.md) 及 Cauchy 总误差至多
\[
            C_{R,J_*}\sum_{l,i}a s_{li}
             \le C_{R,J_*,M_0}\sqrt a\left(\sum_{l,i}s_{li}^2\right)^{1/2}.
\]
所以 \((2/5)\sum s_{li}^2\le J/2+o_R(1)+O_R(\sqrt{a\sum s_{li}^2})\)。解一次二次不等式给 (33)。不必假设两份时四次矩有统一上端。

## 4　远处允许何种正测量

第 1 节还允许把远片替换为如下增广，说明正性要求确切在哪里。令 \(w\ge0\) 为整步，\(w>0\) 时有一族非负行 \(e_z(x)\)，满足
\[
        K_w(x,x')=\int e_z(x)e_z(x')\,d\sigma(z).
\]
\(z\) 是辅助结果，不要求只有有限种。令 \(l+c+a+w=R\)，用 \(K_l e_z\) 与 \(K_c e_z\) 作电缝两端的正臂。总概率中对 \(z\) 按 \(d\sigma\) 积分、分母为 \(Z_R\)。例如 \(e_z=K_{w/2}(z,\cdot)\) 给普通中片，要求 \(w/2\) 为整数格步。一次真实电缝的非负高斯半特征也给 \(w=a\) 的这种分解。

若 \(\min(2l+w,2c+w)\ge t+2\)，且 \(2v+w\le R\)，则 [SEAM (3)](SEAM.md) 和 (29)、(33) 仍成立。为核验，把 \(e_z\) 改成 \(e^{mw/2}e_z\)，配 \(C_l,C_c\)，两臂各自除以 \(\sqrt{e^{mR}Z_R}\)。第 \(l\) 臂的 Hilbert–Schmidt 平方是 \(e^{L_R(2l+w)}\)，两臂的总内积仍给真实配分。ARC 的 Glaeser 包络还需 \(l,c\) 自身离零有固定正余量，在这里另取 \(u,R-w-v\ge1\)。ARC (6) 中的线性项仍为 \(\operatorname{Tr}C_{R-a}/(e^{mR}Z_R)-1\)。故 (3) 由同一望远镜得到，逐 \(z\) 的 (30) 及积分掉 \(z\) 的 (31) 不变。连续结果空间只用非负核分解及 Fubini，零质量结果忽略。

一般真实宽带的单个结果给两条**不同的**正行，不能直接作为上式的非负平方分解。测试任一自称能这样读取的有界带词 \(U\)，必要条件是插入核 \(B\) 对称且 \(-K_w\preceq B\preceq K_w\)，这是对每行的外积取系数 \(|U(z)|\le1\) 的结果。仅有逐点 \(|B(x,y)|\le K_w(x,y)\) 并不保证这个算子序。
