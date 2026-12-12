# 只检验共同长度内的热浴，允许扩散级收缩

本页对原紧矩阵群成立，无需电核的无限可分性。时间单位仍是格步。相同的 \(x,y,l_\pm,w_*,\sigma,Z_j\) 和 \(r_j\) 见 [双臂定义](PAIR.md) 第 1 节，只用其整数点。借鉴[原四维热浴](../../../../scalar/replica_block_transfer.md)和[两色加速式 (8)](../sources52/README.md)。这里直接上控布局的后验平方，允许每层的条件场和算子随过去的无序记录变化。

## 1　积分掉未知长度和余臂

取 \(w_*\le u<v<l_-\)，条件资料 \(H\) 可只取 \(x,y\)，也可取 \(x,y,\{Z_j\}\)，其中 \(j\le u\)。只保留等长的有序对
\(\mathcal Z=(Z_u,\ldots,Z_v)\)，积分掉其余变量，**包括 \(\sigma\)**。此条件律记为 \(\Pi\)。它在每一时刻同时交换两臂的对合 \(S\) 下不变。有如下最近邻表示
\[
  \Pi(d\mathcal Z)\propto g_{u,H}(dZ_u)
       \prod_{i=u}^{v-1}\{K_a(z_i,z_{i+1})K_a(z'_i,z'_{i+1})dZ_{i+1}\}
                 f_v(Z_v).                                         \tag{D1}
\]
\(f_v\) 正比于
\(K_{a(l_--v)}(z_v,y)K_{a(l_+-v)}(z'_v,y)\) 加交换项。\(g_{u,H}\) 是从 \(x\) 同时走 \(u\) 步的双核，或者从无序双片 \(\{Z_j\}\) 两种次序等权走 \(u-j\) 步的双核。取 \(j=u\) 时是两个点的均分。写
\[
       D_t(H)=E[r_t^2\mid H],\qquad
       \langle r_u,r_v\rangle_{\Pi}=D_u(H).
\]
两端 \(r_u,r_v\) 都是对合奇函数，只各读一个端点。最后一式来自鞅正交。

给 \(\mathcal Z\) 编号，在固定奇时刻后按条件律刷新所有偶时刻，反过来亦然。两核作为条件期望记为 \(P_0,P_1\)。由 (D1) 同色各双片在固定异色后独立，端点用真实的 \(g_{u,H},f_v\)。令
\[
 A=\tfrac12(P_0+P_1),\qquad
 \gamma=1-\|A\|_{\mathrm{odd}} .
\]
\(A\) 正自伴、保 \(\Pi\)、与 \(S\) 交换。奇子空间可再限制为各整片规范不变的闭子空间，只要取用的核保持它。对固定格的 \(0\le\gamma\le1\)，有
\[
 \boxed{\quad D_u(H)\le
          \operatorname{sech}^2\!\left(2(v-u)
                              \operatorname{artanh}\sqrt\gamma\right)
                                    D_v(H).\quad}                    \tag{D2}
\]
当 \(\gamma=1\) 取右极限。更一般地，可以用满足下节有限传播性质的正自伴核，\(v-u\) 换成容许的多项式次数。

## 2　检验只用到起端奇子空间

若 \(F\) 只读 \(Z_u,\ldots,Z_i,\ i<v\)，则 \(AF\) 只读到 \(i+1\)，且
\(\langle r_v,AF\rangle=\langle r_v,F\rangle\)。确实，更新同色时可略去不触 \(F\) 的刷新，它们在给异色后独立。留下的刷新均不动 \(Z_v\)，用自伴性即得。故对实多项式 \(p(1)=1,\deg p\le v-u\)，
\[
              D_u(H)=\langle r_v,p(A)r_u\rangle .                  \tag{D3}
\]
取
\[
 p(t)=\frac{T_{v-u}(2t/(1-\gamma)-1)}
                {T_{v-u}(2/(1-\gamma)-1)}
\]
并用 Cauchy 和谱定理得到 (D2)，其中 \(\operatorname{arcosh}[(1+\gamma)/(1-\gamma)]=2\operatorname{artanh}\sqrt\gamma\)。若改用其他条件核，只须每次至多扩张一层、对未触远端的测试保持与 \(r_v\) 的内积。若每次扩张至多 \(d_0\ge1\) 层，可取次数 \(\lfloor(v-u)/d_0\rfloor\)。需要使用的核在整个检验中相同。

还有无全局谱隙输入的版本。取 \(0<\delta<1\)，定义
\[
 \epsilon_\Pi(\delta)=
   \sup_{\substack{F=F(Z_u)\text{ 为奇函数}\\\|F\|_2=1}}
                           \|\mathbf1_{(1-\delta,1]}(A)F\|_2^2 .
\]
若子空间为零，约定上确界为零。只对 \(Z_u\) 可读的奇测试取上确界。用上式的多项式，把 \(\gamma\) 换成 \(\delta\)。在 \([1-\delta,1]\) 它的模至多一。因此
\[
 \begin{split}
  D_u(H)&\le B_\Pi D_v(H),\\
  B_\Pi&=\epsilon_\Pi(\delta)
       +(1-\epsilon_\Pi(\delta))
         \operatorname{sech}^2\!\left(2(v-u)
                              \operatorname{artanh}\sqrt\delta\right).
 \end{split}                                                       \tag{D4}
\]
也可直接用任一 (D3) 中多项式的 \(\|p(A)\|^2\)，定义域限于起端奇测试，且可与一取最小。具体只需起端投影夹住的 \(p(A)^2\) 的算子范数。若直接把 \(\sigma\) 与端片同时保留为冻结坐标，则该奇布局号本身给本征值一，会丧失 (D2) 的作用。

## 3　物理尺度与依赖过去的分块

只给 \(x,y\) 时取 \(u=w_*,v=l_--1\)。若 \(\gamma\ge c a^2\)，则 (D2) 在 \(D_v(H)\le1\) 下给
\[
      D_3\le E_{x,y}D_u(H)\le
         4\exp[-4\sqrt c\,a(v-u)] .
\]
在 \(w,d\) 固定且 \(R\to\infty\) 时，[三片式 (6)](../conditional-layer63/LAYOUT.md) 给逐相隙下端 \(2\sqrt c\)。更一般地，把右端保持在 \(x,y\) 的真实均值内即可。这个判据仅要求**交换奇**子空间上的扩散尺度，不要求把其它几何上的已有热浴估计搬过来。

取多段 \(u_i<v_i\le u_{i+1}\)，在段 \(i\) 可给
\(H_i=(x,y,\{Z_{j_i}\})\)，其中 \(j_i\le u_i\) 且 \(j_i\) 非减。用 (D2) 或 (D4) 的系数 \(B_i(H_i)\)。则
\[
                         D_3\le E\prod_i B_i(H_i).                 \tag{D5}
\]
第一段从 \(w_*\) 或更晚开始。证明只要注意以前各系数的乘积关于双臂交换为偶、可测于 \(\mathcal F_{j_i}\)，故给 \(H_i\) 后与当前段条件独立。段间空白由带已知非负过去权的后验平方均值不减跨过。证毕。还可取过去的全部无序资料，此时直接条件化即可。

若 \(j_i=u_i\)，起端只剩一对已知片的未知次序，这可能导致几乎冻结的取向。取 \(j_i<u_i\) 可留物理缓冲再积分掉中间场。无论如何，(D2)–(D5) 尚需原条件律的收缩估计。特别是只对给定布局号、给定有序过去的两条独立桥证隙，无法据此推出给未知号混合律的奇谱界。
