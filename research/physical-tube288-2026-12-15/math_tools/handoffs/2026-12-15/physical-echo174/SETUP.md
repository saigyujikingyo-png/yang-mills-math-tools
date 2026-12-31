# 一组原格上的短读数和相同的先验

2026-12-17，EC1–9。下文的热迹属于普通物理传递。辅助时间另记为 \(v\)。

## 1　工作圆

沿[原历史](../../2026-12-12/physical-rg83/INPUT.md)、[普通 S1](../physical-spectra116/RECORDS.md)和[共同输入](../physical-stride168/INPUT.md)。在空间 \(u_n(4,8,32)\) 读首根归零热迹 \(K_n\)，\(u_n=2^nu_0\)。沿
\[
 X=K_n(1)^2/K_n(2)\longrightarrow\infty,\qquad
 X\left[K_n(1)K_n(3)/K_n(2)^2-1\right]=O(1)
\]
的原无界支，后式是原尾假设。实际工作圆的四边 \(La_{\rm lat}=16u_n\)，\(8\mid L\)。保持基本 \(SU(2)\) 单位三球、正边概率 Haar、每正向面一次、逆向取逆、实部半迹，
\[
 S=\sum_p(1-\operatorname{Re}P_p),\quad
 \rho=e^{-\beta S}/Z,\quad {\cal D}=\beta^{-1/2}d,\quad
 H_0={\cal D}^*_\rho{\cal D},\qquad Z_*=XL^2,\quad \ell=\log X .
 \tag{EC1}
\]
保留原实表、完整 Gauss 空间、实际整步、标记与重数、共同体积减法及指定支撑相。先定有限物理前缀、几何和精度，在充分晚参考外盒中取充分细的相容格，再扩原外盒，最后增长物理层。常数允许依赖事先固定的带数和幂次。一次只用有限种固定正宽，可以先固定 \(X\) 再让 \(L\) 足够大。没有沿任意裸格对角取限。

按 [W2](../physical-wide119/README.md) 和 [B1](../physical-bands140/README.md)，在工作圆把整周归一为一，对首根归零的传递 \(T_t\) 取 \(W_t=e^{ct}T_t,\ c=\log(\operatorname{Tr}T_1/\operatorname{Tr}T_2)\)。记 \(\|\cdot\|_{\mathrm{HS}}\) 为 Hilbert–Schmidt 范数。以下所用的各个固定正长、或其充分近的实际整步上有
\[
 X_c=\operatorname{Tr}W_1=X+O(1),\quad
 \operatorname{Tr}W_t=X+O(1),\quad
 \|W_t\|_{\rm op}+\|W_t-W_{t'}\|_{\mathrm{HS}}\le C .
 \tag{EC2}
\]
非零根写作 \(e^{t\lambda}\)，\(\lambda\le C\)。用到的长度至多二。空间整格平移平均记 \(P_0\)，与传递对易。由 [#107 (3)](../../2026-12-14/physical-mark107/README.md) 在给定正时长上非零动量的热迹 \(O(1)\)，所以
\(Z_0(t)=\operatorname{Tr}(P_0W_t)=X+O(1)\)。
\(P_0\) 只在最后的上端使用，原圆概率始终用全迹。

闭带上 \(0\le Y\le1\) 的核是 \(K_Y=W_t\circ E[Y\mid\text{两端空间片}]\)，含带内的时间键，\(\circ\) 为逐点乘法。带间空弧插入 \(W_g\)，循环取迹后除以 \(X_c\)。全由原作用在端片条件下分解而来。\(0\le K_Y\le W_t\) 逐点成立，从而 \(\|K_Y\|_{\rm op}\le C\)。记
\[
 b_t(Y)=\iint (W_t-W_{1-t})^2 E[Y\mid\text{两端片}].
\]
以原片测度积分。逐点 \(W_t^2\le2W_tW_{1-t}+(W_t-W_{1-t})^2\) 和一次 Cauchy 分别给
\[
 \|K_Y\|_{\mathrm{HS}}^2\le 2X_c E_\rho Y+b_t(Y),\qquad
 \|K_Y\|_{\mathrm{HS}}^2\le X_c E_\rho Y+C\sqrt{b_t(Y)}
 \quad(X_c E_\rho Y\le C).
 \tag{EC3}
\]
第二式先写 \(U=\int W_t^2 E[Y\mid\text{两端片}]\)，则 \(U\le X_c E Y+\sqrt{U b_t(Y)}\)。同带分割的 \(b_t\) 总和至多常数。

若事件只看正宽 \(z\) 的闭弧，圆的余弧由 \(g\) 改为 \(g'\)，在两种余长都有固定正距、所涉热长落在 EC2 的条件下，原圆概率 \(O(1/X)\) 仍为 \(O(1/X)\)。确实
\[
 \int W_z(\sqrt{W_g}-\sqrt{W_{g'}})^2
 \le \|W_g-W_{g'}\|_{\mathrm{HS}}^2
   +\|W_z-W_{g'}\|_{\mathrm{HS}}\|W_g-W_{g'}\|_{\mathrm{HS}} .
\]
先把 \(W_z\) 换成 \(W_{g'}\)，余项用 \((\sqrt a-\sqrt b)^2\le |a-b|\)。对该事件插入后用两项平方和上界即可。这是 [CP3](../physical-compression129/README.md) 在原格的用法。

## 2　主号和短号

原 [B11、B12](../physical-bands140/README.md)、[FO1](../physical-fisher159/README.md) 给对称、点规不变的 \(a\)。令
\[
 A=a(U_{-L/8},U_{L/8}),\quad A'=A\circ\tau_{L/2},\quad I_j={\bf1}_{A=j},
 \qquad
 p_j=E I_j\in[3/(4M),5/(4M)],\quad M=X+O(1).
 \tag{EC4}
\]
任一固定正距且至多四分之一圈的两片用同一 \(a\)，与 \(A\) 的错率至多 \(C/X\)。\(A\) 与均匀全格平移的平均错率也至多 \(C/X\)。仅抽空间平移仍有此界，因可再插一个均匀全格平移作中介。

固定整数 \(m\) 为四的倍数、\(N\ge2\)。具体下限在[传播估计](PROPAGATION.md)给出。取中心与长度
\[
 t_h=\lfloor hL/m\rfloor,\quad 0\le h<m,\quad
 b=\lfloor L/(64mN)\rfloor,\quad \sigma=b/L,\quad
 d=4\sigma,\quad s=2Nd .
 \tag{EC5}
\]
每个长 \(4b\) 步的胞只在第 \(b,3b\) 步读原 \(a\)，将这两片同时作全部空间平移，按票数最多取号，同票取小。所得函数 \(a^\sharp\) 仍对称，只读两片，逐场空间平移不变。因每份票对 \(A\) 的平均错误为 \(O(1/X)\)，众数错率同阶。此处不要求 \(A\) 本身逐场平移不变。

在 \(t_h\) 两边各放 \(N\) 个首尾连续的胞。全部 \(2N\) 个胞同报 \(j\) 时令 \(B_h=j\)，否则令 \(B_h=0\)。记 \(J_{hj}={\bf1}_{B_h=j}\)，只对 \(j\ge1\) 求和。仍有 \(\Pr(B_h\ne A)\le C/X\)。记
\[
 H_j=W_\sigma (W_{2\sigma}\circ{\bf1}_{a^\sharp=j})W_\sigma,\quad
 \sum_j H_j=W_d,\qquad K_{J_{hj}}=H_j^{2N}\quad(\text{宽 }s).
 \tag{EC6}
\]
\(H_j\) 对称、逐点非负，允许负特征值。其偶幂兼具算子半正性。它与空间平移对易。由 EC3、短号边缘 \(\le C/X\) 得 \(\|H_j\|_{\mathrm{HS}}\le C\)。另有
\[
              \sum_j\|H_j^2-H_j\|_{\mathrm{HS}}^2\le C .
 \tag{EC7}
\]
事实上 \(k=2,3,4\) 时，长 \(kd\) 的圆上连续 \(k\) 份胞同号的未归一质量为 \(\sum_j\operatorname{Tr} H_j^k\)。从首读片到末读片的弧长 \(kd-2\sigma\)，新余弧 \(2\sigma>0\)。EC3 后的换弧界把原工作圆上错率 \(O(1/X)\) 转过去，故三个同号质量均为 \(X+O(1)\)。取系数 \(1,-2,1\) 得 EC7。

## 3　预先删去的号

切口半径 \(k=i,\ldots,o-1\)，
\(i=\lceil L/(6m)\rceil,\ o=\lfloor L/(4m)\rfloor,\ n=o-i\asymp L\)。
每组连续胞半宽 \(4Nb=sL/2\le L/(16m)\)，全在切口内。最外壁宽 \(z=2o/L\)。各组外壁带之间有固定正隙。置 \(d_j\) 为 \(I_j,{\bf1}_{A'=j},J_{0j},\ldots,J_{m-1,j}\) 两两差的均方和。首胞号为 \(C_h\)。把各 \(h\) 的 \(E|{\bf1}_{C_h=j}-I_j|^2\) 也加进 \(d_j\)。固定 \(0<\eta<1\)，取
\[
 \begin{split}
 R_j={}&X d_j+\|H_j^2-H_j\|_{\mathrm{HS}}^2+
 b_d({\bf1}_{C_0=j})+\sum_h b_z(J_{hj}),\\
 J_*={}&\{j:R_j\le X^{-\eta}\}.
 \end{split}
 \tag{EC8}
\]
第一处 \(b_d\) 按首胞自身两端算，其余 \(b_z\) 按各组最外壁算。由 EC3、EC7，\(\sum_jR_j\le C\)，只删 \(O(X^\eta)\) 个号。

在 \(J_*\) 上每个 \(H_j\) 的特征值要么绝对值 \(\le2X^{-\eta/2}\)，要么距一 \(\le2X^{-\eta/2}\)。后一类至多一个，因为 EC3 第二式给
\(\|H_j\|_{\mathrm{HS}}^2\le5/4+o(1)\)。
若有此根，记其值为 \(\nu_j\)，单位实向量为 \(f_j\)，投影为 \(P_j\)。由逐点非负，换成绝对值不会降低 Rayleigh 商，故可取 \(f_j\ge0\)。简单性及平移对易给 \(P_0 f_j=f_j\)。没有此根时置 \(P_j=0\)。于是
\[
 \|H_j^N(I-P_j)\|_{\mathrm{HS}}^2\le C_N X^{-\eta(N-1)},\qquad
           \sum_{j\in J_*} P_j\preceq C\,P_0W_{2\sigma}.
 \tag{EC9}
\]
后式按二次型理解。先用 \(P_j\preceq 4H_j^2\)。令 \(G_j=W_{2\sigma}\circ{\bf1}_{a^\sharp=j}\)。对任意实 \(v\)，
\(\sum_j\|G_j v\|^2\le\|W_{2\sigma}|v|\|^2\le C\|v\|^2\)，
用的是逐点非负。代 \(v=W_\sigma P_0 u\)，再在每个 \(G_j\) 左乘有界的 \(W_\sigma\) 即得。此步没有把逐点支配误换为算子序。
